/** @file crosslinks.hpp
 * @brief Material-pair records, quantization, and engine-independent initial/PDE crosslink selection.
 */
#ifndef CROSSLINKS_HPP
#define CROSSLINKS_HPP

#include <vector>
#include <array>
#include <functional>
#include <random>
#include "Vec3.hpp"

/** @brief Authoritative physical settings for one enabled unordered material pair. */
struct CrosslinkParameters {
    int material_a;  ///< Zero-based first fiber type; material_a <= material_b.
    int material_b;  ///< Zero-based second fiber type.
    double initial_density;  ///< Bonds per bead of A, or per combined A+B beads for unlike materials.
    double stiffness;  ///< Physical spring stiffness; LAMMPS harmonic K is half this value.
    double max_distance;  ///< Maximum separation at formation.
    double rest_length_step;  ///< Positive spacing of quantized equilibrium lengths.
};

/** @brief Registry entry referring to parameters, without copying physical coefficients. */
struct CrosslinkType {
    int parameter_index;  ///< Index in ECMParameters::crosslink_parameters.
    int rest_length_bin;  ///< Zero-based bin; nominal length is (bin + 1) times the spacing.
};

/** @brief One crosslink; endpoints index C++ bead records, independently of LAMMPS storage. */
struct Crosslink {
    int bead_a;  ///< Zero-based first bead index.
    int bead_b;  ///< Zero-based second bead index.
    int crosslink_type_index;  ///< Zero-based index in the shared CrosslinkType registry.
};

/**
 * @brief Count the positive quantized lengths not exceeding a pair cutoff.
 * @param parameters Validated material-pair settings.
 * @return Number of available bins; throws for an unsupported table size or precision.
 */
int crosslink_bin_count(const CrosslinkParameters &parameters);

/**
 * @brief Calculate an equilibrium length from its authoritative spacing.
 * @param parameters Validated material-pair settings.
 * @param bin Zero-based valid rest-length bin.
 * @return Equilibrium length rounded to nine decimal places.
 */
double crosslink_rest_length(const CrosslinkParameters &parameters, int bin);

/**
 * @brief Find an enabled unordered material pair.
 * @param parameters Material-pair table.
 * @param material_a First zero-based fiber type.
 * @param material_b Second zero-based fiber type.
 * @return Table index, or -1 when the pair is disabled.
 */
int find_crosslink_parameters(const std::vector<CrosslinkParameters> &parameters, int material_a, int material_b);

/**
 * @brief Select the closest available quantized length for a material pair.
 * @param parameters Authoritative pair settings.
 * @param types Shared registry, ordered by pair and increasing rest-length bin.
 * @param parameter_index Enabled pair's table index.
 * @param distance Separation at formation.
 * @return Registry index; midpoint ties choose the larger rest length.
 */
int quantized_crosslink_type(const std::vector<CrosslinkParameters> &parameters,
                            const std::vector<CrosslinkType> &types,
                            int parameter_index, double distance);

/** @brief Select pair-specific density targets with weighted sampling and one shared degree cap. */
class CrosslinkDensityDistributor {
public:
    /**
     * @brief Borrow the settings and type registry for one initialization.
     * @param parameters Authoritative pair settings, which must outlive the distributor.
     * @param types Shared type registry, which must outlive the distributor.
     * @param max_per_bead Total endpoint cap across all material pairs.
     * @param seed Seed restarted for each selection.
     */
    CrosslinkDensityDistributor(const std::vector<CrosslinkParameters> &parameters,
                                const std::vector<CrosslinkType> &types,
                                int max_per_bead, unsigned seed);

    /**
     * @brief Select every pair's rounded density target using exponential random keys.
     * @param positions Initial coordinates indexed by bead index.
     * @param materials Zero-based fiber type for each bead; same length as positions.
     * @return Crosslinks meeting all targets, or throws if greedy selection cannot meet them.
     * @note Same-fiber and already fiber-bonded pairs remain eligible, preserving initialization rules.
     * @note A global weighted ordering avoids processing material pairs in table-row priority order.
     */
    std::vector<Crosslink> select_bonds(const std::vector<Vec3> &positions,
                                      const std::vector<int> &materials) const;
private:
    const std::vector<CrosslinkParameters> &parameters_;  ///< Borrowed authoritative settings.
    const std::vector<CrosslinkType> &types_;  ///< Borrowed registry.
    int max_per_bead_;  ///< Shared total endpoint cap.
    unsigned seed_;  ///< Initialization random seed.
};
struct ECMParameters;
struct ECMNetworkView;

/**
 * @brief Read a concentration at a physical 2D grid cell.
 *
 * The callback must return a finite, nonnegative value and remain valid for the duration of the selection call. Coordinates may be negative, the caller decides how to handle this.
 */
using ConcentrationSampler2D = std::function<double(int x, int y)>;

/**
 * @brief Choose initial and PDE-driven crosslinks without accessing LAMMPS or owning network state.
 * @note Parameters and topology are borrowed per call; only the PDE RNG and a position scratch buffer persist.
 */
class CrosslinkModel {
public:
    /** @brief Fill a reusable position buffer in C++ bead order while the simulation is paused. */
    using PositionReader = std::function<void(std::vector<Vec3> &)>;

    /**
     * @brief Start the independent persistent PDE random stream.
     * @param seed Parameter-file seed; this random stream is independent of geometry generation.
     */
    explicit CrosslinkModel(unsigned seed) : pdeRng(seed), deletionRng(seed ^ 0x9e3779b9u) {}

    /**
     * @brief Select all initial material-pair density targets.
     * @param params Authoritative physical and sampling settings.
     * @param network Borrowed initial network and registered crosslink types.
     * @return Initial crosslinks; does not modify the supplied network.
     */
    std::vector<Crosslink> select_initial_crosslinks(
        const ECMParameters &params,
        const ECMNetworkView &network) const;

    /**
     * @brief Validate a planar field and select new crosslinks from current bead positions.
     * @param concentrations Nonnegative finite LOX values indexed [x][y] over the extended grid.
     * @param mdTimePerCycle MD time represented by this coupling call.
     * @param params Authoritative settings; sizez must equal 1.
     * @param network Borrowed membership, topology, and crosslink registry.
     * @param read_positions Callback supplying positions by bead index after validation; no engine dependency.
     * @return Accepted crosslinks in insertion order, without modifying engine or network.
     * @note Advances the PDE RNG only during sampling; keeps the original N/2 trial and rejection rules.
     */
    std::vector<Crosslink> select_PDE_crosslinks(
        const ConcentrationSampler2D &concentrations,
        double mdTimePerCycle,
        const ECMParameters &params,
        const ECMNetworkView &network,
        const PositionReader &read_positions);

    /**
     * @brief Validate a volumetric field and select new crosslinks.
     * @param concentrations Nonnegative finite LOX values indexed [x][y][z].
     * @param mdTimePerCycle MD time represented by this coupling call.
     * @param params Authoritative settings; sizez must exceed 1.
     * @param network Borrowed membership, topology, and crosslink registry.
     * @param read_positions Callback supplying a paused snapshot by bead index.
     * @return Accepted crosslinks, using the same rules as the planar overload.
     */
    std::vector<Crosslink> select_PDE_crosslinks(
        const std::vector<std::vector<std::vector<double>>> &concentrations,
        double mdTimePerCycle,
        const ECMParameters &params,
        const ECMNetworkView &network,
        const PositionReader &read_positions);
    
    std::vector<Crosslink> select_PDE_crosslinks_to_delete(
        const ConcentrationSampler2D &concentrations,
        double mdTimePerCycle,
        const ECMParameters &params,
        const ECMNetworkView &network,
        const PositionReader &read_positions);
    
    std::vector<Crosslink> select_PDE_crosslinks_to_delete(
        const std::vector<std::vector<std::vector<double>>> &concentrations,
        double mdTimePerCycle,
        const ECMParameters &params,
        const ECMNetworkView &network,
        const PositionReader &read_positions);
    
private:
    /**
     * @brief Run the common hash-based neighbor search and stochastic acceptance loop.
     * @param concentration Accessor for an already validated field at integer cell coordinates.
     * @param mdTimePerCycle MD duration used in the probability equation.
     * @param params Authoritative cutoff, rate, cap, and quantization settings.
     * @param network Read-only network view.
     * @param read_positions Callback filling the reusable scratch buffer after early-exit checks.
     * @return Accepted bonds; the caller commits them and records only successful insertions.
     */
    std::vector<Crosslink> sample_pde_crosslinks(
        const std::function<double(int, int, int)> &concentration,
        double mdTimePerCycle,
        const ECMParameters &params,
        const ECMNetworkView &network,
        const PositionReader &read_positions);

    std::mt19937 pdeRng;  ///< Persistent PDE stream, advanced identically to the original ECM sampler.
    std::mt19937 deletionRng;
    
    std::vector<Vec3> live_positions;  ///< Reused paused snapshot; never authoritative network state.
};
#endif

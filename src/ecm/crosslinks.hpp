/** @file crosslinks.hpp
 * @brief Runtime crosslink selection from live bead positions and PDE concentrations.
 */
#ifndef CROSSLINKS_HPP
#define CROSSLINKS_HPP

#include <functional>
#include <random>
#include <vector>

#include "Vec3.hpp"
#include "crosslink_types.hpp"

struct SimulationParameters;
struct ECMNetworkView;

/**
 * @brief Read a concentration at a physical 2D grid cell.
 *
 * The callback must return a finite, nonnegative value and remain valid for the duration of the selection call. Coordinates may be negative, the caller decides how to handle this.
 */
using ConcentrationSampler2D = std::function<double(int x, int y)>;

/**
 * @brief Select PDE-driven crosslink additions and deletions without accessing LAMMPS or owning network state.
 * @note Parameters and topology are borrowed per call; independent RNGs for addition and deletion and a position scratch buffer persist.
 */
class CrosslinkModel {
public:
    /** @brief Fill a reusable position buffer in C++ bead order while the simulation is paused. */
    using PositionReader = std::function<void(std::vector<Vec3> &)>;

    /**
     * @brief Seed the independent persistent formation and deletion random streams.
     * @param seed Parameter-file seed; the streams are independent of geometry generation.
     */
    explicit CrosslinkModel(unsigned seed) : pdeRng(seed), deletionRng(seed ^ 0x9e3779b9u) {}

    /**
     * @brief Validate a planar field and select new crosslinks from current bead positions.
     * @param concentrations Callback supplying finite, nonnegative LOX values at physical grid coordinates.
     * @param mdTimePerCycle MD time represented by this coupling call.
     * @param par Authoritative settings; sizez must equal 1.
     * @param network Borrowed membership, topology, and crosslink registry.
     * @param read_positions Callback supplying positions by bead index after validation; no engine dependency.
     * @return Accepted crosslinks in insertion order, without modifying engine or network.
     * @note Advances the PDE RNG only during sampling; keeps the original N/2 trial and rejection rules.
     */
    std::vector<Crosslink> SelectPDECrosslinks(
        const ConcentrationSampler2D &concentrations,
        double mdTimePerCycle,
        const SimulationParameters &par,
        const ECMNetworkView &network,
        const PositionReader &read_positions);

    /**
     * @brief Validate a volumetric field and select new crosslinks.
     * @param concentrations Nonnegative finite LOX values indexed [x][y][z].
     * @param mdTimePerCycle MD time represented by this coupling call.
     * @param par Authoritative settings; sizez must exceed 1.
     * @param network Borrowed membership, topology, and crosslink registry.
     * @param read_positions Callback supplying a paused snapshot by bead index.
     * @return Accepted crosslinks, using the same rules as the planar overload.
     */
    std::vector<Crosslink> SelectPDECrosslinks(
        const std::vector<std::vector<std::vector<double>>> &concentrations,
        double mdTimePerCycle,
        const SimulationParameters &par,
        const ECMNetworkView &network,
        const PositionReader &read_positions);
    
    /**
     * @brief Select crosslinks to remove using a planar MMP field.
     * @param concentrations Callback supplying finite, nonnegative MMP values by grid coordinate.
     * @param mdTimePerCycle MD time represented by this coupling call.
     * @param par Simulation settings and deletion parameters for a planar network.
     * @param network Borrowed crosslink records and type registry.
     * @param read_positions Callback supplying a paused snapshot by bead index.
     * @return Selected crosslinks in traversal order.
     */
    std::vector<Crosslink> SelectPDECrosslinksToDelete(
        const ConcentrationSampler2D &concentrations,
        double mdTimePerCycle,
        const SimulationParameters &par,
        const ECMNetworkView &network,
        const PositionReader &read_positions);
    
    /**
     * @brief Select crosslinks to remove using a volumetric MMP field.
     * @param concentrations Finite, nonnegative MMP values indexed [x][y][z].
     * @param mdTimePerCycle MD time represented by this coupling call.
     * @param par Simulation settings and deletion parameters for a volumetric network.
     * @param network Borrowed crosslink records and type registry.
     * @param read_positions Callback supplying a paused snapshot by bead index.
     * @return Selected crosslinks in traversal order.
     */
    std::vector<Crosslink> SelectPDECrosslinksToDelete(
        const std::vector<std::vector<std::vector<double>>> &concentrations,
        double mdTimePerCycle,
        const SimulationParameters &par,
        const ECMNetworkView &network,
        const PositionReader &read_positions);
    
private:
    /**
     * @brief Run the common hash-based neighbor search and stochastic acceptance loop.
     * @param concentration Accessor for an already validated field at integer cell coordinates.
     * @param mdTimePerCycle MD duration used in the probability equation.
     * @param par Authoritative cutoff, rate, cap, and quantization settings.
     * @param network Read-only network view.
     * @param read_positions Callback filling the reusable scratch buffer after early-exit checks.
     * @return Accepted bonds; the caller commits them and records only successful insertions.
     */
    std::vector<Crosslink> SamplePDECrosslinks(
        const std::function<double(int, int, int)> &concentration,
        double mdTimePerCycle,
        const SimulationParameters &par,
        const ECMNetworkView &network,
        const PositionReader &read_positions);

    std::mt19937 pdeRng;  ///< Persistent PDE stream, advanced identically to the original ECM sampler.
    std::mt19937 deletionRng;  ///< Persistent MMP deletion stream.
    
    std::vector<Vec3> live_positions;  ///< Reused paused snapshot; never authoritative network state.
};
#endif

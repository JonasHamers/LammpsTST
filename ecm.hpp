/**
 * @brief ECM network ownership and coordination of mechanics and crosslink formation.
 * @file ecm.hpp
 */
#ifndef ECM_HPP
#define ECM_HPP

#include <array>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <unordered_map>
#include <random>

#include "Vec3.hpp"
#include "crosslinks.hpp"
#include "adhesions.hpp"
#include "ecm_types.hpp"
#include "lammps_engine.hpp"

/**
 * @brief Own a fiber network and coordinate the LammpsEngine and CrosslinkModel.
 * @note Owns a unique engine adapter and model; instances cannot be copied.
 * @note Public initial_bead_positions stores reference geometry; the model reads paused live positions through the engine.
 */
class ECM {
public:
    ECMParameters params;  ///< Loaded input and derived network parameters.

    /**
     * @brief Load parameters, build initial topology, and open the LAMMPS simulation.
     * @param params_file Path to indexed fiber settings, shared settings, and a crosslink pair table.
     * @note Overwrites params.data_file; construction throws on loading, sampling, or setup failure.
     */
    explicit ECM(const std::string &params_file);

    /**
     * @brief Release the owned LAMMPS instance.
     * @note Takes no parameters; destruction returns no value.
     */
    ~ECM() = default;

    /**
     * @brief Disable copying of the owned simulation.
     * @note The unnamed source argument cannot be copied.
     */
    ECM(const ECM &) = delete;
    /**
     * @brief Disable copy assignment of the owned simulation.
     * @note The unnamed source argument cannot be assigned; this operator is deleted.
     */
    ECM &operator=(const ECM &) = delete;

    /**
     * @brief Configure mechanics, optionally settle with Brownian dynamics, then minimize.
     * @param brownian Whether to enable Brownian integration before settling and for later MD.
     * @param settling_steps Number of settling steps when Brownian dynamics is enabled.
     * @return No value; writes the existing relaxed_fibers.lammpstrj reference.
     * @note Call once after construction; false preserves the minimization-only workflow.
     */
    void prepare_simulation(bool brownian, int settling_steps = 1000);

    /**
     * @brief Advance the owned simulation while retaining its configured integrator and RNG state.
     * @param steps Number of MD steps.
     * @return No value; production scheduling remains the caller's responsibility.
     */
    void run_steps(int steps);

    /**
     * @brief Start production timestep numbering at zero.
     * @return No value; takes no arguments and does not reseed either random stream.
     */
    void reset_timestep();

    /**
     * @brief Save current positions and topology through the engine adapter.
     * @param path Output LAMMPS data-file path.
     * @return No value; coefficients are omitted as before.
     */
    void write_snapshot(const std::string &path);

    /**
     * @brief Query the current live bead count.
     * @return Atom count from the owned engine; takes no arguments.
     */
    double bead_count() const;

    /**
     * @brief Insert a prepared crosslink into LAMMPS and append its C++ record.
     * @param crosslink Validated C++ bead indices and a registered material-pair/bin type.
     * @return No value.
     * @note Call between completed run/minimize commands; this primitive does not validate endpoints.
     * @note Storage is reserved before insertion; LAMMPS failures propagate.
     */
    void create_crosslink(Crosslink crosslink);
    
    /**
     * @brief Commit an accepted batch and append records after each successful engine insertion.
     * @param accepted Crosslinks in selection order.
     * @return No value; successful earlier insertions remain if a later command fails.
     */
    void create_crosslinks(const std::vector<Crosslink> &accepted);
    
    /**
     * @brief Remove selected crosslinks from LAMMPS and the ECM records
     * @param selected Crosslink records identifying the bonds to remove
     * @return No value.
     * @note Call only between completed simulation steps.
     */
    void delete_crosslinks(const std::vector<Crosslink> &selected);

    /**
     * @brief Attempt concentration-dependent crosslinks in a planar network.
     * @param concentrations Finite nonnegative LOX values indexed [x][y] over the extended unit-cell grid.
     * @param mdTimePerCycle Elapsed MD time, timestep multiplied by steps per cycle.
     * @return No value.
     * @note Uses params.crosslink_formation_rate_constant, supplied by the parameter file.
     * @note Samples floor(in-domain beads / 2) trials using live positions, including frozen beads.
     * @note Cell lookup uses floor(position); call between completed LAMMPS commands.
     * @note Partial successful insertions remain if a later insertion fails.
     */
    void create_PDE_crosslinks(
        const ConcentrationSampler2D &concentrations,
        double mdTimePerCycle);

    /**
     * @brief Attempt concentration-dependent crosslinks in a volumetric network.
     * @param concentrations Finite nonnegative LOX values indexed [x][y][z] over the extended unit-cell grid.
     * @param mdTimePerCycle Elapsed MD time for one coupling cycle.
     * @return No value.
     * @note Uses params.crosslink_formation_rate_constant and the same sampling rules as the 2D overload; the test driver selects the overload from sizez.
     */
    void create_PDE_crosslinks(
        const std::vector<std::vector<std::vector<double>>> &concentrations,
        double mdTimePerCycle);

    /**
     * @brief Select updates without changing the network.
     * @note Commit or discard the returned records before changing topology or advancing MD.
     */
    std::vector<Crosslink> select_PDE_crosslinks_to_create(
        const ConcentrationSampler2D &concentrations,
        double mdTimePerCycle);
    std::vector<Crosslink> select_PDE_crosslinks_to_create(
        const std::vector<std::vector<std::vector<double>>> &concentrations,
        double mdTimePerCycle);
    std::vector<Crosslink> select_PDE_crosslinks_to_delete(
        const ConcentrationSampler2D &concentrations,
        double mdTimePerCycle);
    std::vector<Crosslink> select_PDE_crosslinks_to_delete(
        const std::vector<std::vector<std::vector<double>>> &concentrations,
        double mdTimePerCycle);

    /** @brief Select and remove crosslinks using the planar MMP field. */
    void delete_PDE_crosslinks(
        const ConcentrationSampler2D &concentrations,
        double mdTimePerCycle);

    /** @brief Select and remove crosslinks using the volumetric MMP field. */
    void delete_PDE_crosslinks(
        const std::vector<std::vector<std::vector<double>>> &concentrations,
        double mdTimePerCycle);
    
    std::vector<std::size_t> select_adhesion_candidates(const std::function<bool(int, int)> &in_adhesion_zone, std::size_t requested);
    
    void make_adhesions(const std::vector<std::size_t> &bead_indices);
    std::size_t create_adhesions(const std::function<bool(int, int)> &in_adhesion_zone, std::size_t requested);
    
    void move_adhesions(const std::vector<std::size_t> &bead_indices, const std::vector<Vec3> &new_positions);
    void release_adhesions(const std::vector<std::size_t> &bead_indices);
    
    void visit_selected_bead_positions(
        const std::vector<std::size_t> &bead_indices,
        const std::function<void(std::size_t, const double *)> &visit) const;

    std::size_t bead_index_from_id(int atom_id) const;

    std::vector<int> bead_lammps_ids;  ///< Stable one-based engine IDs indexed by C++ bead index.
    std::vector<Vec3> initial_bead_positions;  ///< Initial coordinates; not synchronized after MD integration.
    std::vector<int> bead_fiber_indices;  ///< Zero-based individual fiber index for each bead.
    std::vector<int> fiber_type_indices;  ///< Zero-based material index for each individual fiber.
    std::vector<unsigned char> bead_is_frozen;  ///< Whether each bead is frozen by boundary policy.
    std::vector<unsigned char> bead_is_adhesion; ///< Whether each bead is an adhesion bead.

    std::vector<std::array<int, 2>> fiber_stretching_pairs;  ///< Consecutive stretching pairs stored as zero-based C++ bead indices.
    std::vector<Crosslink> crosslinks;  ///< Crosslink records synchronized after successful ECM-managed insertions/deletions.
    std::vector<std::array<int, 3>> fiber_bending_triplets;  ///< Consecutive bending triplets stored as zero-based C++ bead indices.

    std::vector<CrosslinkType> crosslink_types;  ///< Registry referencing pair settings and quantized bins.

    /**
     * @brief Resolve a bead's material through its individual fiber.
     * @param bead_index Zero-based C++ bead index, independent of engine storage order.
     * @return Zero-based material parameter index.
     */
    int bead_fiber_type(int bead_index) const {
        return fiber_type_indices.at(bead_fiber_indices.at(bead_index));
    }

    Vec3 box;  ///< Extended lengths; planar data files instead use z bounds [-0.5, 0.5].

private:    
    /**
     * @brief Borrow network arrays without copying or transferring ownership.
     * @return Read-only references valid during a synchronous engine/model operation.
     * @note Takes no arguments; the returned view must not outlive this ECM.
     */
    ECMNetworkView network_view() const;

    std::unordered_map<int, std::size_t> bead_index_by_id;
    LammpsEngine engine;  ///< Sole engine owner; its destructor closes the simulation.
    std::unique_ptr<CrosslinkModel> crosslink_model;  ///< Owns the PDE RNG and scratch positions only.
    std::unique_ptr<AdhesionModel> adhesion_model; ///< Owns the adhesions RNG. 

    /**
     * @brief Parse settings and derive extended geometry and bond parameters.
     * @param path Readable key = value parameter-file path.
     * @return No value.
     * @note Throws on missing settings, noncontiguous fiber types, unknown keys, or invalid material properties.
     */
    void load_ecm_parameters(const std::string &path);

    /**
     * @brief Classify a generated bead using the configured boundary policy.
     * @param pos Coordinate in the extended simulation box.
     * @return True when the bead belongs to a frozen boundary strip.
     */
    bool bead_is_in_edge(const Vec3 &pos);

    /**
     * @brief Generate straight fibers and consecutive stretching/bending topology.
     * @return No value.
     * @note Uses params; creates initial geometry without overlap rejection.
     */
    void build_ecm();
    
    /**
     * @brief Generate fibers in a two-dimensional space.
     * @param type gives the parameters of the requested fiber.
     * @param rng forwards the random sampler.
     * @return Bead positions of the fibers.
     */
    std::vector<Vec3> sample_fiber2D(const FiberTypeParameters &type, std::mt19937 &rng);
    
    /**
     * @brief Generate fibers in a three-dimensional space with optional forbidden volume implementation.
     * @param type gives the parameters of the requested fiber.
     * @param rng forwards the random sampler.
     * @param excluded_volume ensures that no bead can be placed in a spot that is home to a CPM cell.
     * @return Bead positons of the fibers.
     * @note Does not take into consideration that excluded volume means increased overall density of fibers.
     */
    using ExcludedVolume = std::vector<std::vector<std::vector<bool>>>;
    std::vector<Vec3> sample_fiber3D(const FiberTypeParameters &type, std::mt19937 &rng, const ExcludedVolume *excluded_volume = nullptr);

    /**
     * @brief Register material-pair bins and select each pair's initial density target.
     * @return No value.
     * @note Uses params and initial coordinates; types are needed even when initial density is zero.
     */
    void create_initial_crosslinks();
};

#endif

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
#include "../parameters/simulation_parameters.hpp"

struct CellECMInteractions;

/**
 * @brief Own the fiber network and coordinate the engine, crosslink model, and adhesion model.
 * @note Owns a unique engine adapter and model; instances cannot be copied.
 * @note Public initial_bead_positions stores reference geometry; the model reads paused live positions through the engine.
 */
class ECM {
public:
    const SimulationParameters &par;  ///< Shared simulation parameters.

    /**
     * @brief Validate the parsed settings, build topology, and open LAMMPS.
     * @param settings Shared settings that outlive the ECM and stay fixed during a run.
     */
    explicit ECM(const SimulationParameters &settings);
    ECM(const SimulationParameters &&) = delete;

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
    void PrepareSimulation(bool brownian, int settling_steps = 1000);

    /**
     * @brief Advance the owned simulation while retaining its configured integrator and RNG state.
     * @param steps Number of MD steps.
     * @return No value; production scheduling remains the caller's responsibility.
     */
    void RunSteps(int steps);

    /**
     * @brief Start production timestep numbering at zero.
     * @return No value; takes no arguments and does not reseed either random stream.
     */
    void ResetTimestep();

    /**
     * @brief Save current positions and topology through the engine adapter.
     * @param path Output LAMMPS data-file path.
     * @return No value; coefficients are omitted as before.
     */
    void WriteSnapshot(const std::string &path);

    /**
     * @brief Query the current live bead count.
     * @return Atom count from the owned engine; takes no arguments.
     */
    double BeadCount() const;

    /**
     * @brief Insert a prepared crosslink into LAMMPS and append its C++ record.
     * @param crosslink Validated C++ bead indices and a registered material-pair/bin type.
     * @return No value.
     * @note Call between completed run/minimize commands; this primitive does not validate endpoints.
     * @note Storage is reserved before insertion; LAMMPS failures propagate.
     */
    void CreateCrosslink(Crosslink crosslink);
    
    /**
     * @brief Commit an accepted batch and append records after each successful engine insertion.
     * @param accepted Crosslinks in selection order.
     * @return No value; successful earlier insertions remain if a later command fails.
     */
    void CreateCrosslinks(const std::vector<Crosslink> &accepted);
    
    /**
     * @brief Remove selected crosslinks from LAMMPS and the ECM records
     * @param selected Crosslink records identifying the bonds to remove
     * @return No value.
     * @note Call only between completed simulation steps.
     */
    void DeleteCrosslinks(const std::vector<Crosslink> &selected);

    /**
     * @brief Attempt concentration-dependent crosslinks in a planar network.
     * @param concentrations Callback supplying finite, nonnegative LOX values at physical grid coordinates.
     * @param mdTimePerCycle Elapsed MD time, timestep multiplied by steps per cycle.
     * @return No value.
     * @note Uses par.ecm.crosslink_formation_rate_constant, supplied by the parameter file.
     * @note Samples floor(in-domain beads / 2) trials using live positions, including frozen beads.
     * @note Cell lookup uses floor(position); call between completed LAMMPS commands.
     * @note Partial successful insertions remain if a later insertion fails.
     */
    void CreatePDECrosslinks(
        const ConcentrationSampler2D &concentrations,
        double mdTimePerCycle);

    /**
     * @brief Attempt concentration-dependent crosslinks in a volumetric network.
     * @param concentrations Finite nonnegative LOX values indexed [x][y][z] over the extended unit-cell grid.
     * @param mdTimePerCycle Elapsed MD time for one coupling cycle.
     * @return No value.
     * @note Uses par.ecm.crosslink_formation_rate_constant and the same sampling rules as the 2D overload; the test driver selects the overload from sizez.
     */
    void CreatePDECrosslinks(
        const std::vector<std::vector<std::vector<double>>> &concentrations,
        double mdTimePerCycle);

    /**
     * @brief Select crosslink additions using the planar LOX field.
     * @param concentrations Callback supplying finite, nonnegative LOX values.
     * @param mdTimePerCycle MD duration represented by the sampling call.
     * @return Candidate crosslinks in insertion order. Use them before changing the network.
     */
    std::vector<Crosslink> SelectPDECrosslinksToCreate(
        const ConcentrationSampler2D &concentrations,
        double mdTimePerCycle);

    /**
     * @brief Select crosslink additions using the volumetric LOX field.
     * @param concentrations Finite, nonnegative LOX values indexed [x][y][z].
     * @param mdTimePerCycle MD duration represented by the sampling call.
     * @return Candidate crosslinks in insertion order. Use them before changing the network.
     */
    std::vector<Crosslink> SelectPDECrosslinksToCreate(
        const std::vector<std::vector<std::vector<double>>> &concentrations,
        double mdTimePerCycle);

    /**
     * @brief Select crosslink removals using the planar MMP field.
     * @param concentrations Callback supplying finite, nonnegative MMP values.
     * @param mdTimePerCycle MD duration represented by the sampling call.
     * @return Crosslinks selected for removal. Use them before changing the network.
     */
    std::vector<Crosslink> SelectPDECrosslinksToDelete(
        const ConcentrationSampler2D &concentrations,
        double mdTimePerCycle);

    /**
     * @brief Select crosslink removals using the volumetric MMP field.
     * @param concentrations Finite, nonnegative MMP values indexed [x][y][z].
     * @param mdTimePerCycle MD duration represented by the sampling call.
     * @return Crosslinks selected for removal. Use them before changing the network.
     */
    std::vector<Crosslink> SelectPDECrosslinksToDelete(
        const std::vector<std::vector<std::vector<double>>> &concentrations,
        double mdTimePerCycle);

    /**
     * @brief Select and remove crosslinks using the planar MMP field.
     * @param concentrations Callback supplying finite, nonnegative MMP values.
     * @param mdTimePerCycle MD duration represented by the sampling call.
     */
    void DeletePDECrosslinks(
        const ConcentrationSampler2D &concentrations,
        double mdTimePerCycle);

    /**
     * @brief Select and remove crosslinks using the volumetric MMP field.
     * @param concentrations Finite, nonnegative MMP values indexed [x][y][z].
     * @param mdTimePerCycle MD duration represented by the sampling call.
     */
    void DeletePDECrosslinks(
        const std::vector<std::vector<std::vector<double>>> &concentrations,
        double mdTimePerCycle);

    /**
     * @brief Select and apply crosslink additions and removals from the planar PDE fields.
     * @param lox Callback supplying finite, nonnegative LOX concentrations for formation.
     * @param mmp Callback supplying finite, nonnegative MMP concentrations for deletion.
     * @param mdTimePerCycle MD time represented by this coupling call.
     * @note Both batches are selected before mutation. Removals are applied before additions.
     */
    void RemodelCrosslinks(
        const ConcentrationSampler2D &lox, const ConcentrationSampler2D &mmp, double mdTimePerCycle);

    /**
     * @brief Create the configured number of initial adhesions where eligible beads are available.
     * @param in_adhesion_zone Callback testing integer CPM pixel coordinates.
     * @return Number of adhesions created.
     * @throws std::invalid_argument If the configured initial count is negative.
     * @note Call after the ECM has settled and before the first CPM timestep.
     */
    std::size_t CreateInitialAdhesions(const std::function<bool(int, int)> &in_adhesion_zone);

    /**
     * @brief Create new adhesions from the CPM extension zone.
     * @param in_adhesion_zone Callback testing whether a CPM pixel was extended into.
     * @param requested Maximum number of adhesions to create.
     * @return Number of adhesions created.
     */
    std::size_t CreateExtensionAdhesions(
        const std::function<bool(int, int)> &in_adhesion_zone, std::size_t requested);

    /**
     * @brief Apply recorded CPM adhesion moves followed by releases.
     * @param interactions Batch supplying stable LAMMPS atom IDs and planar target positions.
     * @throws std::invalid_argument If move IDs and target positions differ in count.
     * @throws std::out_of_range If an atom ID in the batch is unknown.
     * @note Atom IDs in both lists are resolved before applying either change.
     */
    void ApplyAdhesionMovesAndReleases(const CellECMInteractions &interactions);

    /**
     * @brief Visit the live positions of selected beads while LAMMPS is paused.
     * @param bead_indices Zero-based C++ bead indices to visit in order.
     * @param visit Callback receiving the bead index and its XYZ array, valid during the callback.
     */
    void VisitSelectedBeadPositions(
        const std::vector<std::size_t> &bead_indices,
        const std::function<void(std::size_t, const double *)> &visit) const;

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
    int BeadFiberType(int bead_index) const {
        return fiber_type_indices.at(bead_fiber_indices.at(bead_index));
    }

    /** @brief Access the derived geometry for the lifetime of this ECM. */
    const ECMGeometry &Geometry() const { return geometry_; }

private:
    ECMGeometry geometry_;

    /**
     * @brief Choose eligible beads and mark the selection as adhesions.
     * @param in_adhesion_zone Callback testing integer CPM pixel coordinates.
     * @param requested Maximum number to select.
     * @return Number of successfully selected and committed beads.
     */
    std::size_t CreateAdhesionsInZone(
        const std::function<bool(int, int)> &in_adhesion_zone, std::size_t requested);

    /**
     * @brief Mark free beads as adhesions in LAMMPS and in the ECM records.
     * @param bead_indices Zero-based C++ indices of the selected beads.
     */
    void MakeAdhesions(const std::vector<std::size_t> &bead_indices);

    /**
     * @brief Move existing adhesion beads to their new positions.
     * @param bead_indices Zero-based C++ indices of existing adhesions.
     * @param new_positions Target coordinates in the same order as the indices.
     */
    void MoveAdhesions(const std::vector<std::size_t> &bead_indices, const std::vector<Vec3> &new_positions);

    /**
     * @brief Release adhesion beads and clear their ECM adhesion flags.
     * @param bead_indices Zero-based C++ indices of existing adhesions.
     */
    void ReleaseAdhesions(const std::vector<std::size_t> &bead_indices);

    /**
     * @brief Resolve a stable LAMMPS atom ID into a bead index.
     * @param atom_id One-based LAMMPS atom ID.
     * @return Zero-based C++ bead index.
     * @throws std::out_of_range If the atom ID is unknown.
     */
    std::size_t BeadIndexFromId(int atom_id) const;

    /**
     * @brief Borrow network arrays without copying or transferring ownership.
     * @return Read-only references valid during a synchronous engine/model operation.
     * @note Takes no arguments; the returned view must not outlive this ECM.
     */
    ECMNetworkView NetworkView() const;

    std::unordered_map<int, std::size_t> bead_index_by_id;
    LammpsEngine engine;  ///< Sole engine owner; its destructor closes the simulation.
    std::unique_ptr<CrosslinkModel> crosslink_model;  ///< Owns the PDE RNG and scratch positions only.
    std::unique_ptr<AdhesionModel> adhesion_model; ///< Owns the adhesions RNG. 

    /** @brief Validate material properties and derive extended geometry. */
    void ValidateAndDeriveParameters();

    /**
     * @brief Classify a generated bead using the configured boundary policy.
     * @param pos Coordinate in the extended simulation box.
     * @return True when the bead belongs to a frozen boundary strip.
     */
    bool BeadIsInEdge(const Vec3 &pos);

    /**
     * @brief Generate straight fibers and consecutive stretching/bending topology.
     * @return No value.
     * @note Uses par; creates initial geometry without overlap rejection.
     */
    void BuildECM();
    
    /**
     * @brief Generate fibers in a two-dimensional space.
     * @param type gives the parameters of the requested fiber.
     * @param rng forwards the random sampler.
     * @return Bead positions of the fibers.
     */
    std::vector<Vec3> SampleFiber2D(const FiberTypeParameters &type, std::mt19937 &rng);
    
    /** @brief Grid cells excluded from fiber placement when marked true. */
    using ExcludedVolume = std::vector<std::vector<std::vector<bool>>>;

    /**
     * @brief Sample bead positions for a fiber in three dimensions.
     * @param type Geometry parameters of the fiber to sample.
     * @param rng Random number generator used for position and direction.
     * @param excluded_volume Optional grid of blocked CPM cell positions.
     * @return Bead positions of the sampled fiber.
     * @note Excluded volume does not adjust the number of fibers placed.
     */
    std::vector<Vec3> SampleFiber3D(const FiberTypeParameters &type, std::mt19937 &rng, const ExcludedVolume *excluded_volume = nullptr);

    /**
     * @brief Register material-pair bins and select each pair's initial density target.
     * @return No value.
     * @note Uses par and initial coordinates; types are needed even when initial density is zero.
     */
    void CreateInitialCrosslinks();
};

#endif

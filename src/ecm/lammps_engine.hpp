/** @file lammps_engine.hpp
 * @brief Typed serial LAMMPS adapter; raw engine handles and commands stay private.
 */
#ifndef LAMMPS_ENGINE_HPP
#define LAMMPS_ENGINE_HPP

#include <functional>
#include <string>
#include <vector>
#include "ecm_types.hpp"

struct SimulationParameters;

/**
 * @brief Own the simulation engine and translate ECM operations into LAMMPS commands.
 * @note Settings and topology are borrowed; the engine owns its internal MD state and coefficients.
 */
class LammpsEngine {
public:
    /** @brief Construct a closed engine; Initialize() opens it after ECM builds the network. */
    LammpsEngine() = default;
    /** @brief Close the owned engine, if initialized; takes no arguments and returns no value. */
    ~LammpsEngine();
    /** @brief Disable copying; the unnamed source owns a unique simulation handle. */
    LammpsEngine(const LammpsEngine &) = delete;
    /** @brief Disable assignment; the unnamed source cannot share its owned simulation handle. */
    LammpsEngine &operator=(const LammpsEngine &) = delete;

    /**
     * @brief Write the initial data file and initialize the serial simulation.
     * @param par Authoritative domain, file, and topology-capacity settings.
     * @param network Read-only initial geometry and topology.
     * @return True on success, false for output/open failure; command errors throw.
     */
    bool Initialize(const SimulationParameters &par, const ECMNetworkView &network);

    /**
     * @brief Configure groups, harmonic coefficients, boundary freezing, and planar constraints.
     * @param par Authoritative material mechanics and dimensionality.
     * @param types Pair/bin registry for crosslink coefficients.
     * @return No value; preserves the existing command and coefficient order.
     */
    void ConfigureMechanics(const SimulationParameters &par, const std::vector<CrosslinkType> &types);

    /**
     * @brief Enable the uniform-noise Brownian integrator on mobile beads.
     * @param par Timestep, thermal energy, seed, and drag settings.
     * @return No value; throws when the installed engine lacks the BROWNIAN package.
     */
    void ConfigureBrownian(const SimulationParameters &par);

    /**
     * @brief Advance the simulation by the requested number of integration steps.
     * @param steps Nonnegative MD step count; zero performs an engine setup/evaluation.
     * @return No value.
     */
    void RunSteps(int steps);

    /**
     * @brief Minimize with the existing CG policy and thermodynamic output interval.
     * @return No value; uses energy tolerance 1e-4, force tolerance 1e-6 and the original limits.
     * @note Takes no arguments; preserves the original 10000-iteration/100000-evaluation limits.
     */
    void Minimize();

    /**
     * @brief Write the minimized custom trajectory using a run-0 dump.
     * @param path Output trajectory path, overwritten by LAMMPS.
     * @return No value.
     */
    void WriteRelaxedReference(const std::string &path);

    /**
     * @brief Reset production time without reseeding the Brownian random stream.
     * @return No value; takes no arguments and resets the timestep to zero.
     */
    void ResetTimestep();

    /**
     * @brief Save the live geometry and topology without coefficient sections.
     * @param path Snapshot data-file path.
     * @return No value; keeps the original labels and numeric topology format.
     */
    void WriteSnapshot(const std::string &path);

    /**
     * @brief Resolve stable atom IDs into a reusable paused position buffer.
     * @param ids One-based engine atom IDs indexed by C++ bead index.
     * @param positions Output buffer resized to ids.size(); capacity is reused.
     * @param planar Whether to return z=0 as in the original planar sampler.
     * @return No value; throws for missing/nonlocal IDs or unsupported ID representation.
     */
    void ReadPositions(const std::vector<int> &ids, std::vector<Vec3> &positions, bool planar) const;
    
    /**
     * @brief Visit the live coordinates of every mapped bead while the engine is paused.
     * @param ids One-based atom IDs ordered by C++ bead index.
     * @param visit Callback receiving the bead index and an XYZ array valid during the call.
     */
    void VisitPositions(
        const std::vector<int> &ids,
        const std::function<void(std::size_t, const double *)> &visit) const;

    /**
     * @brief Insert an ordered batch and rebuild special neighbors only on the last bond.
     * @param accepted Validated C++ endpoint indices and registered crosslink types.
     * @param ids Stable engine IDs indexed by bead index.
     * @param fiber_type_count Offset of the crosslink registry in LAMMPS bond-type numbering.
     * @param on_insert Callback recording each successful insertion; ECM reserves storage beforehand.
     * @return No value; repairs special neighbors for a successful partial batch before throwing.
     */
    void AddBonds(const std::vector<Crosslink> &accepted, const std::vector<int> &ids, std::size_t fiber_type_count, const std::function<void(const Crosslink &)> &on_insert);

    /**
     * @brief Remove an ordered batch of existing crosslinks.
     * @param selected Existing crosslink records identifying the bonds to remove.
     * @param ids Stable LAMMPS atom IDs indexed by C++ bead index.
     * @param fiber_type_count Offset of crosslink types in LAMMPS bond numbering.
     * @param on_remove Callback invoked after each successful bond removal.
     * @return No value.
     * @note Call only between completed simulation commands.
     */
    void RemoveBonds(const std::vector<Crosslink> &selected, const std::vector<int> &ids, std::size_t fiber_type_count, const std::function<void(const Crosslink&)> &on_remove);
    
    /**
     * @brief Add atoms to the adhesion group and remove them from Brownian integration.
     * @param atom_ids Stable one-based atom IDs.
     */
    void AddAdhesionBeads(const std::vector<int> &atom_ids);
    
    /**
     * @brief Write the supplied coordinates to the specified adhesion atoms.
     * @param atom_ids Stable one-based atom IDs.
     * @param new_positions Target coordinates in the same order as the atom IDs.
     */
    void MoveAdhesionBeads(const std::vector<int> &atom_ids, const std::vector<Vec3> &new_positions);
    /**
     * @brief Release atoms from the adhesion group and rebuild the mobile group.
     * @param atom_ids Stable one-based atom IDs of the released adhesions.
     */
    void RemoveAdhesionBeads(const std::vector<int> &atom_ids);
    
    /**
     * @brief Visit coordinates for a subset of beads in C++ bead index order as supplied.
     * @param ids One-based atom IDs ordered by C++ bead index.
     * @param bead_indices Subset of bead indices to visit in the given order.
     * @param visit Callback receiving the bead index and an XYZ array valid during the call.
     */
    void VisitSelectedPositions(
        const std::vector<int> &ids,
        const std::vector<std::size_t> &bead_indices,
        const std::function<void(std::size_t, const double *)> &visit) const;

    /**
     * @brief Query the number of atoms currently owned by the serial engine.
     * @return Engine atom count; takes no arguments.
     */
    double AtomCount() const;

private:
    /**
     * @brief Execute one command and translate LAMMPS errors into C++ exceptions.
     * @param command Complete engine command.
     * @return No value; requires an initialized handle.
     */
    void ExecuteCommand(const std::string &command);

    /**
     * @brief Export initial molecular data using the existing labels and ID mapping.
     * @param par Authoritative settings.
     * @param network Borrowed initial state.
     * @return True when all output succeeds, otherwise false.
     */
    bool WriteInitialData(const SimulationParameters &par, const ECMNetworkView &network);

    bool warned_slow_bond_deletion = false;  ///< Avoid repeating the same fallback notice every cycle.
    void *lmp = nullptr;  ///< Sole owned serial LAMMPS handle; never exposed to ECM or the driver.
};
#endif

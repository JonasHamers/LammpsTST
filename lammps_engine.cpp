/** @file lammps_engine.cpp
 * @brief Engine lifetime, data export, mechanical setup, live positions, and batched topology updates.
 */
#include "lammps_engine.hpp"
#include "lammps_bond_deletion.hpp"
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <sstream>
#include <lammps/library.h>

/**
 * @brief Export initial molecular data using the existing labels and ID mapping.
 * @param par Authoritative settings.
 * @param network Borrowed initial state.
 * @return True when all output succeeds, otherwise false.
 */
bool LammpsEngine::write_initial_data(const SimulationParameters &par, const ECMNetworkView &network) {
    const auto &initial_bead_positions = network.initial_bead_positions;
    const auto &bead_lammps_ids = network.bead_lammps_ids;
    const auto &bead_fiber_indices = network.bead_fiber_indices;
    const auto &bead_is_frozen = network.bead_is_frozen;
    const auto &fiber_stretching_pairs = network.fiber_stretching_pairs;
    const auto &fiber_bending_triplets = network.fiber_bending_triplets;
    const auto &crosslinks = network.crosslinks;
    const auto &crosslink_types = network.crosslink_types;
    // Open the configured output and emit atom/topology counts and orthogonal bounds.
    std::ofstream out(par.ecm.data_file);
    if (!out)
        return false;

    out << std::setprecision(15);

    out << "LAMMPS data file: " << network.geometry.fiber_count << " fibers, "
        << par.ecm.fiber_type_parameters.size() << " fiber types\n\n";
    out << initial_bead_positions.size() << " atoms\n";
    out << (fiber_stretching_pairs.size() + crosslinks.size()) << " bonds\n";
    out << fiber_bending_triplets.size() << " angles\n\n";
    out << "2 atom types\n";
    out << (par.ecm.fiber_type_parameters.size() + crosslink_types.size()) << " bond types\n";
    out << par.ecm.fiber_type_parameters.size() << " angle types\n\n";
    
    const double extension = network.geometry.edge_extension;
    
    out << -extension << " " << par.domain.sizex + extension << " xlo xhi\n";
    out << -extension << " " << par.domain.sizey + extension << " ylo yhi\n";

    // Keep planar beads at z = 0; extend the z domain only in 3D.
    if (par.domain.sizez == 1.0)
        out << "-0.5 0.5 zlo zhi\n\n";
    else
        out << -extension << " " << par.domain.sizez + extension << " zlo zhi\n\n";

    // Persist material labels so plots can distinguish every fiber type from crosslinks.
    out << "Bond Type Labels\n\n";
    for (std::size_t i = 0; i < par.ecm.fiber_type_parameters.size(); ++i)
        out << (i + 1) << " fiber_" << (i + 1) << "\n";
    for (std::size_t i = 0; i < crosslink_types.size(); ++i) {
        const auto &type = crosslink_types[i];
        const auto &pair = par.ecm.crosslink_parameters[type.parameter_index];
        out << (par.ecm.fiber_type_parameters.size() + i + 1) << " cross_"
            << (pair.material_a + 1) << "_" << (pair.material_b + 1) << "_"
            << type.rest_length_bin << "\n";
    }
    out << "\nAngle Type Labels\n\n";
    for (std::size_t i = 0; i < par.ecm.fiber_type_parameters.size(); ++i)
        out << (i + 1) << " fiber_" << (i + 1) << "\n";
    out << "\n";

    // Write masses and initial molecular atom records.
    out << "Masses\n\n";
    out << "1 " << par.ecm.bead_mass << "\n";
    out << "2 " << par.ecm.bead_mass << "\n\n";

    // Convert zero-based bead/fiber IDs to positive LAMMPS IDs.
    out << "Atoms # molecular\n\n";
    for (std::size_t i = 0; i < initial_bead_positions.size(); ++i) {
        const Vec3 &p = initial_bead_positions[i];
        out << bead_lammps_ids[i] << " " << (bead_fiber_indices[i] + 1) << " " << (bead_is_frozen[i] ? 1 : 2)
            << " " << p.x << " " << p.y << " " << p.z << "\n";
    }

    // Fiber material types occupy the first IDs; quantized crosslink types follow.
    out << "\nBonds\n\n";
    int bond_id = 1;
    for (std::size_t i = 0; i < fiber_stretching_pairs.size(); ++i)
        out << bond_id++ << " " << (network.bead_fiber_type(fiber_stretching_pairs[i][0]) + 1) << " "
            << bead_lammps_ids.at(fiber_stretching_pairs[i][0]) << " " << bead_lammps_ids.at(fiber_stretching_pairs[i][1]) << "\n";
    for (const auto &x : crosslinks) out << bond_id++ << " " << (par.ecm.fiber_type_parameters.size() + 1 + x.crosslink_type_index) << " " << bead_lammps_ids.at(x.bead_a) << " " << bead_lammps_ids.at(x.bead_b) << "\n";

    // Each triplet uses its fiber material’s independently configured bending mechanics.
    out << "\nAngles\n\n";
    for (std::size_t i = 0; i < fiber_bending_triplets.size(); ++i) out << (i + 1) << " " << (network.bead_fiber_type(fiber_bending_triplets[i][0]) + 1) << " " << bead_lammps_ids.at(fiber_bending_triplets[i][0]) << " " << bead_lammps_ids.at(fiber_bending_triplets[i][1]) << " " << bead_lammps_ids.at(fiber_bending_triplets[i][2]) << "\n";

    return static_cast<bool>(out);
}

/**
 * @brief Execute one command and translate LAMMPS errors into C++ exceptions.
 * @param command Complete engine command.
 * @return No value; requires an initialized handle.
 */
void LammpsEngine::command(const std::string &command) {
    lammps_command(lmp, command.c_str());
    if (!lammps_has_error(lmp))
        return;

    // Translate the engine error into a C++ exception.
    char buffer[512] = {};
    lammps_get_last_error_message(lmp, buffer, sizeof(buffer));
    throw std::runtime_error("LAMMPS error after '" + command + "': " + buffer);
}

/**
 * @brief Write the initial data file and initialize the serial simulation.
 * @param par Authoritative domain, file, and topology-capacity settings.
 * @param network Read-only initial geometry and topology.
 * @return True on success, false for output/open failure; command errors throw.
 */
bool LammpsEngine::initialize(const SimulationParameters &par, const ECMNetworkView &network) {
    const auto &bead_lammps_ids = network.bead_lammps_ids;
    const auto &bead_is_frozen = network.bead_is_frozen;
    // Persist the generated network before opening the simulation engine.
    if (!write_initial_data(par, network)) {
        std::fprintf(stderr, "error: cannot write %s\n", par.ecm.data_file.c_str());
        return false;
    }

    const long frozen = std::count(bead_is_frozen.begin(), bead_is_frozen.end(), 1);

    // Open a serial instance; this adapter becomes its owner.
    lmp = lammps_open_no_mpi(0, nullptr, nullptr);
    if (!lmp) {
        std::fprintf(stderr, "error: cannot initialize LAMMPS\n");
        return false;
    }

    const bool is_2d = par.domain.sizez == 1.0;

    try {
        // Set units, atom mapping, and dimensional boundary conditions.
        command("units lj");
        command("atom_style molecular");
        command("atom_modify map yes");
        if (is_2d) command("dimension 2");
        command(is_2d ? "boundary f f p" : "boundary f f f");

        // Reserve additional bond and special-neighbor capacity before dynamic insertion.
        const double degree = 2.0 + std::max(0, par.ecm.crosslink_max_per_bead);
        const int extra_special = static_cast<int>(std::min(
            bead_lammps_ids.empty() ? 0.0 : static_cast<double>(bead_lammps_ids.size() - 1),
            degree + degree * (degree - 1) + degree * (degree - 1) * (degree - 1)));
        command("read_data " + par.ecm.data_file +
                           " extra/bond/per/atom " + std::to_string(std::max(0, par.ecm.crosslink_max_per_bead)) +
                           " extra/special/per/atom " + std::to_string(extra_special));

        std::printf("initial conditions verified: %g beads in %s (%ld frozen boundary beads)\n",
                    lammps_get_natoms(lmp), par.ecm.data_file.c_str(), frozen);
    } catch (...) {

        // Release partial setup because construction failure bypasses the destructor.
        lammps_close(lmp);
        lmp = nullptr;
        throw;
    }

    return true;
}

/** @brief Close the owned engine, if initialized; takes no arguments and returns no value. */
LammpsEngine::~LammpsEngine() {
    if (lmp) {
        lammps_close(lmp);
    }
}

/**
 * @brief Configure groups, harmonic coefficients, boundary freezing, and planar constraints.
 * @param par Authoritative material mechanics and dimensionality.
 * @param types Pair/bin registry for crosslink coefficients.
 * @return No value; preserves the existing command and coefficient order.
 */
void LammpsEngine::configure_mechanics(const SimulationParameters &par, const std::vector<CrosslinkType> &types) {
    const bool is_2d = par.domain.sizez == 1;
    command("log fibers.log");
    command("group mobile type 2");
    command("group boundary_beads type 1");
    command("group adhesion_beads empty");

    // Read fiber mechanics from the authoritative material records.
    command("bond_style harmonic");
    command("angle_style harmonic");
    for (std::size_t i = 0; i < par.ecm.fiber_type_parameters.size(); ++i) {
        const auto &fiber = par.ecm.fiber_type_parameters[i];
        command("bond_coeff " + std::to_string(i + 1) + " " +
            std::to_string(0.5 * fiber.stretching_stiffness) + " " +
            std::to_string(fiber.stretching_rest_length));
        command("angle_coeff " + std::to_string(i + 1) + " " +
            std::to_string(0.5 * fiber.bending_stiffness) + " " +
            std::to_string(fiber.bending_rest_angle));
    }

    // Registry entries reference pair/bin identities; coefficients are calculated on demand.
    for (std::size_t i = 0; i < types.size(); ++i) {
        const auto &type = types[i];
        const auto &pair = par.ecm.crosslink_parameters[type.parameter_index];
        const auto lammpsType = par.ecm.fiber_type_parameters.size() + i + 1;
        command("bond_coeff " + std::to_string(lammpsType) + " " +
            std::to_string(0.5 * pair.stiffness) + " " +
            std::to_string(crosslink_rest_length(pair, type.rest_length_bin)));
    }

    // Keep frozen beads fixed during minimization and constrain planar forces.
    command("fix freeze boundary_beads setforce 0.0 0.0 0.0");
    if (is_2d)
        command("fix 2d mobile enforce2d");
}

/**
 * @brief Enable the uniform-noise Brownian integrator on mobile beads.
 * @param par Timestep, thermal energy, seed, and drag settings.
 * @return No value; throws when the installed engine lacks the BROWNIAN package.
 */
void LammpsEngine::configure_brownian(const SimulationParameters &par) {
    if (!lammps_has_style(lmp, "fix", "brownian"))
        throw std::runtime_error("LAMMPS must be built with the BROWNIAN package");
    command("timestep " + std::to_string(par.ecm.md_timestep));
    command(
        "fix integrate mobile brownian " + std::to_string(par.ecm.md_thermal_energy) + " " +
        std::to_string(par.ecm.seed) + " gamma_t " +
        std::to_string(par.ecm.md_drag_coefficient) + " rng uniform");
}

/**
 * @brief Advance the simulation by the requested number of integration steps.
 * @param steps Nonnegative MD step count; zero performs an engine setup/evaluation.
 * @return No value.
 */
void LammpsEngine::run_steps(int steps) {
    command("run " + std::to_string(steps));
}

/**
 * @brief Minimize with the existing CG policy and thermodynamic output interval.
 * @return No value; uses energy tolerance 1e-4, force tolerance 1e-6 and the original limits.
 * @note Takes no arguments; preserves the original 10000-iteration/100000-evaluation limits.
 */
void LammpsEngine::minimize() {
    // Preserve the original tolerance values and argument order.
    command("thermo 100");
    command("min_style cg");
    command("minimize " + std::to_string(1.0e-4) + " " + std::to_string(1.0e-6) + " 10000 100000");
}

/**
 * @brief Write the minimized custom trajectory using a run-0 dump.
 * @param path Output trajectory path, overwritten by LAMMPS.
 * @return No value.
 */
void LammpsEngine::write_relaxed_reference(const std::string &path) {
    command("dump relaxed all custom 1 " + path + " id mol type x y z");
    run_steps(0);
    command("undump relaxed");
}

/**
 * @brief Reset production time without reseeding the Brownian random stream.
 * @return No value; takes no arguments and resets the timestep to zero.
 */
void LammpsEngine::reset_timestep() {
    command("reset_timestep 0");
}

/**
 * @brief Save the live geometry and topology without coefficient sections.
 * @param path Snapshot data-file path.
 * @return No value; keeps the original labels and numeric topology format.
 */
void LammpsEngine::write_snapshot(const std::string &path) {
    command("write_data \"" + path + "\" nocoeff");
}

/**
 * @brief Resolve stable atom IDs into a reusable paused position buffer.
 * @param ids One-based engine atom IDs indexed by C++ bead index.
 * @param positions Output buffer resized to ids.size(); capacity is reused.
 * @param planar Whether to return z=0 as in the original planar sampler.
 * @return No value; throws for missing/nonlocal IDs or unsupported ID representation.
 */
void LammpsEngine::read_positions(const std::vector<int> &ids, std::vector<Vec3> &positions, bool planar) const {
    // Resolve each stable ID independently of the engine's current atom storage ordering.
    const int nlocal = lammps_extract_setting(lmp, "nlocal");
    if (nlocal < 0 || static_cast<std::size_t>(nlocal) != ids.size())
        throw std::runtime_error("PDE sampling requires all beads to be locally owned");
    const int tagBytes = lammps_extract_setting(lmp, "tagint");
    if (tagBytes != sizeof(int) && tagBytes != sizeof(std::int64_t))
        throw std::runtime_error("Unsupported LAMMPS atom ID size");
    auto **current = static_cast<double **>(lammps_extract_atom(lmp, "x"));
    if (!current) throw std::runtime_error("Cannot read PDE bead positions");

    positions.resize(ids.size());
    for (std::size_t bead_index = 0; bead_index < ids.size(); ++bead_index) {
        const int atom_id = ids[bead_index];
        const std::int64_t wide_atom_id = atom_id;
        const int storage_index = lammps_map_atom(lmp, tagBytes == sizeof(int)
            ? static_cast<const void *>(&atom_id) : static_cast<const void *>(&wide_atom_id));
        if (storage_index < 0 || storage_index >= nlocal)
            throw std::runtime_error("Cannot find locally owned PDE bead");
        positions[bead_index] = {current[storage_index][0], current[storage_index][1],
                                planar ? 0.0 : current[storage_index][2]};
    }
}

/**
 * @brief Insert an ordered batch and rebuild special neighbors only on the last bond.
 * @param accepted Validated C++ endpoint indices and registered crosslink types.
 * @param ids Stable engine IDs indexed by bead index.
 * @param fiber_type_count Offset of the crosslink registry in LAMMPS bond-type numbering.
 * @param on_insert Callback recording each successful insertion; ECM reserves storage beforehand.
 * @return No value; repairs special neighbors for a successful partial batch before throwing.
 */
void LammpsEngine::add_bonds(const std::vector<Crosslink> &accepted, const std::vector<int> &ids,
                            std::size_t fiber_type_count,
                            const std::function<void(const Crosslink &)> &on_insert) {
    std::size_t inserted = 0;
    try {
        for (std::size_t i = 0; i < accepted.size(); ++i) {
            const auto &bond = accepted[i];
            const int type = static_cast<int>(fiber_type_count) + bond.crosslink_type_index + 1;
            command("create_bonds single/bond " + std::to_string(type) + " " +
                std::to_string(ids.at(bond.bead_a)) + " " + std::to_string(ids.at(bond.bead_b)) +
                (i + 1 == accepted.size() ? " special yes" : " special no"));
            ++inserted;
            on_insert(bond);
        }
    } catch (...) {
        // stats changes no bonds; repair the successful partial batch before returning control.
        if (inserted > 0) command("delete_bonds all stats special");
        throw;
    }
}

/**
 * @brief Remove existing crosslinks and report each successful removal.
 * @param selected Existing crosslink records identifying the bonds to remove.
 * @param ids Stable LAMMPS atom IDs indexed by C++ bead index.
 * @param fiber_type_count Offset of crosslink types in LAMMPS bond numbering.
 * @param on_remove Callback invoked after each successful bond removal.
 * @return No value.
 */
void LammpsEngine::remove_bonds(const std::vector<Crosslink> &selected, const std::vector<int> &ids, std::size_t fiber_type_count, const std::function<void(const Crosslink &)> &on_remove) {
    if (selected.empty()) return;

    std::vector<LammpsBondToDelete> bonds;
    bonds.reserve(selected.size());
    for (const Crosslink &bond : selected) {
        bonds.push_back({ids.at(bond.bead_a), ids.at(bond.bead_b),
                         static_cast<int>(fiber_type_count) + bond.crosslink_type_index + 1});
    }
    std::string fallback_reason;
    if (delete_lammps_bonds_bulk(lmp, bonds, [this](const std::string &text) { command(text); }, fallback_reason)) {
        for (const Crosslink &bond : selected) on_remove(bond);
        return;
    }

    if (!warned_slow_bond_deletion) {
        std::fprintf(stderr, "LAMMPS crosslink deletion: using slower per-bond fallback because %s.\n",
                     fallback_reason.c_str());
        warned_slow_bond_deletion = true;
    }
    // Fall back to the original per-bond commands for unsupported layouts.
    std::size_t removed = 0;
    try {
        for (const Crosslink &bond : selected) {
            const int bond_type = static_cast<int>(fiber_type_count) + bond.crosslink_type_index + 1;

            command("group ecm_crosslink_delete id " + std::to_string(ids.at(bond.bead_a)) + " " + std::to_string(ids.at(bond.bead_b)));
            command("delete_bonds ecm_crosslink_delete bond " + std::to_string(bond_type) + " remove");
            ++removed;
            on_remove(bond);
            command("group ecm_crosslink_delete delete");
        }
    } catch (...) {
        // Repair special neighbors after any successfully removed bonds.
        if (removed > 0) command("delete_bonds all stats special");
        throw;
    }

    if (removed > 0) command("delete_bonds all stats special");
}

/**
 * @brief Query the number of atoms currently owned by the serial engine.
 * @return Engine atom count; takes no arguments.
 */
double LammpsEngine::atom_count() const {
    return lammps_get_natoms(lmp);
}

void LammpsEngine::visit_positions(
    const std::vector<int> &ids,
    const std::function<void(std::size_t, const double *)> &visit) const {

    const int nlocal = lammps_extract_setting(lmp, "nlocal");
    if (nlocal < 0 || static_cast<std::size_t>(nlocal) != ids.size())
        throw std::runtime_error("Position access requires all beads to be locally owned");

    const int tag_bytes = lammps_extract_setting(lmp, "tagint");
    if (tag_bytes != sizeof(int) && tag_bytes != sizeof(std::int64_t))
        throw std::runtime_error("Unsupported LAMMPS atom ID size");

    auto **positions = static_cast<double **>(lammps_extract_atom(lmp, "x"));
    if (!positions)
        throw std::runtime_error("Cannot access LAMMPS bead positions");

    for (std::size_t bead_index = 0; bead_index < ids.size(); ++bead_index) {
        const int atom_id = ids[bead_index];
        const std::int64_t wide_atom_id = atom_id;

        const int storage_index = lammps_map_atom(
            lmp,
            tag_bytes == sizeof(int)
                ? static_cast<const void *>(&atom_id)
                : static_cast<const void *>(&wide_atom_id));

        if (storage_index < 0 || storage_index >= nlocal)
            throw std::runtime_error("Cannot find locally owned bead");

        visit(bead_index, positions[storage_index]);
    }
}

void LammpsEngine::add_adhesion_beads(const std::vector<int> &atom_ids) {
    if (atom_ids.empty()) {
        return;
    }
    
    std::ostringstream group_command;
    group_command << "group adhesion_beads id";
    
    for (int atom_id : atom_ids) {
        group_command << " " << atom_id;
    }
    
    command(group_command.str());
    
    command("group mobile clear");
    command("group mobile subtract all boundary_beads adhesion_beads");
}

void LammpsEngine::move_adhesion_beads(
    const std::vector<int> &atom_ids,
    const std::vector<Vec3> &new_positions) {

    if (atom_ids.size() != new_positions.size())
        throw std::invalid_argument("Adhesion IDs and positions must have equal sizes");

    const int nlocal = lammps_extract_setting(lmp, "nlocal");
    const int tag_bytes = lammps_extract_setting(lmp, "tagint");

    if (nlocal < 0 ||
        (tag_bytes != sizeof(int) && tag_bytes != sizeof(std::int64_t)))
        throw std::runtime_error("Cannot resolve LAMMPS atom IDs");

    auto **positions = static_cast<double **>(lammps_extract_atom(lmp, "x"));
    if (!positions)
        throw std::runtime_error("Cannot access LAMMPS bead positions");

    // Validate the entire batch before changing any positions.
    std::vector<int> storage_indices;
    storage_indices.reserve(atom_ids.size());

    for (std::size_t i = 0; i < atom_ids.size(); ++i) {
        if (!std::isfinite(new_positions[i].x) ||
            !std::isfinite(new_positions[i].y))
            throw std::invalid_argument("Adhesion position must be finite");

        const int atom_id = atom_ids[i];
        const std::int64_t wide_atom_id = atom_id;

        const int storage_index = lammps_map_atom(
            lmp,
            tag_bytes == sizeof(int)
                ? static_cast<const void *>(&atom_id)
                : static_cast<const void *>(&wide_atom_id));

        if (storage_index < 0 || storage_index >= nlocal)
            throw std::runtime_error("Cannot find locally owned adhesion bead");

        storage_indices.push_back(storage_index);
    }

    // Apply the requests in order; later moves of the same bead win.
    for (std::size_t i = 0; i < storage_indices.size(); ++i) {
        positions[storage_indices[i]][0] = new_positions[i].x;
        positions[storage_indices[i]][1] = new_positions[i].y;
    }
}

void LammpsEngine::remove_adhesion_beads(const std::vector<int> &atom_ids) {
    if (atom_ids.empty())
        return;

    std::ostringstream group_command;
    group_command << "group adhesion_release id";

    for (int atom_id : atom_ids)
        group_command << " " << atom_id;

    command(group_command.str());

    // Save adhesions that are not being released.
    command("group adhesion_remaining subtract adhesion_beads adhesion_release");

    // Replace the adhesion group with that saved set.
    command("group adhesion_beads clear");
    command("group adhesion_beads union adhesion_remaining");

    // Rebuild the mobile group, including the released beads.
    command("group mobile clear");
    command("group mobile subtract all boundary_beads adhesion_beads");

    command("group adhesion_remaining delete");
    command("group adhesion_release delete");
}

void LammpsEngine::visit_selected_positions(
    const std::vector<int> &ids,
    const std::vector<std::size_t> &bead_indices,
    const std::function<void(std::size_t, const double *)> &visit) const {

    const int nlocal = lammps_extract_setting(lmp, "nlocal");
    const int tag_bytes = lammps_extract_setting(lmp, "tagint");

    if (nlocal < 0 ||
        (tag_bytes != sizeof(int) && tag_bytes != sizeof(std::int64_t)))
        throw std::runtime_error("Cannot resolve LAMMPS atom IDs");

    auto **positions = static_cast<double **>(lammps_extract_atom(lmp, "x"));
    if (!positions)
        throw std::runtime_error("Cannot access LAMMPS bead positions");

    for (std::size_t bead_index : bead_indices) {
        const int atom_id = ids.at(bead_index);
        const std::int64_t wide_atom_id = atom_id;

        const int storage_index = lammps_map_atom(
            lmp,
            tag_bytes == sizeof(int)
                ? static_cast<const void *>(&atom_id)
                : static_cast<const void *>(&wide_atom_id));

        if (storage_index < 0 || storage_index >= nlocal)
            throw std::runtime_error("Cannot find locally owned bead");

        visit(bead_index, positions[storage_index]);
    }
}

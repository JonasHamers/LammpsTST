/// Generate straight fibers, sample crosslinks, and load the initial ECM in LAMMPS.
///
/// Parameter files supply geometry and spring settings. This implementation
/// derives bead spacing and boundary regions, writes molecular topology, and
/// owns the LAMMPS handle used later by the simulation driver.
#include "ecm.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <map>
#include <fstream>
#include <iomanip>
#include <random>
#include <stdexcept>
#include <vector>

#include <lammps/library.h>

namespace {

/// Remove surrounding whitespace from a parameter name or value.
std::string trim(const std::string &s) {
    const auto first = s.find_first_not_of(" \t\r\n");
    if (first == std::string::npos)
        return "";

    const auto last = s.find_last_not_of(" \t\r\n");

    return s.substr(first, last - first + 1);
}

}  // namespace

/// Read key/value settings and derive geometry, mass, and ordered bond types.
///
/// Ignore # comments and lines without '='. Throw on unreadable input, unknown
/// keys, numeric conversion failures, or incomplete/noncontiguous bond types.
/// Other required settings and numeric ranges must be supplied by the caller.
void ECM::load_ecm_parameters(const std::string &path) {
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error("Cannot open " + path);
    }

    std::map<int, std::array<std::string, 3>> bond_raw;
    std::string line;
    while (std::getline(in, line)) {
        // Strip inline comments before splitting each key/value setting.
        const auto hash = line.find('#');
        if (hash != std::string::npos)
            line = line.substr(0, hash);

        const auto eq = line.find('=');
        if (eq == std::string::npos)
            continue;

        const std::string key = trim(line.substr(0, eq));
        const std::string value = trim(line.substr(eq + 1));

        // Collect bondN_* fields together so parameter-file order does not matter.
        const bool is_bond_key = key.rfind("bond", 0) == 0 && key.size() > 4 &&
                                 std::isdigit(static_cast<unsigned char>(key[4]));
        if (is_bond_key) {
            const auto underscore = key.find('_', 4);
            if (underscore == std::string::npos) throw std::runtime_error("unknown parameter: " + key);

            const int idx = std::stoi(key.substr(4, underscore - 4));
            if (idx < 1) throw std::runtime_error("unknown parameter: " + key);

            const std::string field = key.substr(underscore + 1);
            auto &raw = bond_raw[idx];
            if (field == "name") raw[0] = value;
            else if (field == "k_spring") raw[1] = value;
            else if (field == "rest_length") raw[2] = value;
            else throw std::runtime_error("unknown parameter: " + key);
        }
        else if (key == "n_fibers")
            params.n_fibers = std::stoi(value);
        else if (key == "n_beads_per_fiber")
            params.n_beads_per_fiber = std::stoi(value);
        else if (key == "fiber_length")
            params.fiber_length = std::stod(value);
        else if (key == "sizex")
            params.sizex = std::stoi(value);
        else if (key == "sizey")
            params.sizey = std::stoi(value);
        else if (key == "sizez")
            params.sizez = std::stoi(value);
        else if (key == "seed")
            params.seed = std::stoul(value);
        else if (key == "data_file")
            params.data_file = value;
        else if (key == "crosslink_density")
            params.crosslink_density = std::stod(value);
        else if (key == "max_crosslinks_bead")
            params.max_crosslinks_bead = std::stoi(value);
        else if (key == "max_crosslink_r")
            params.max_crosslink_r = std::stod(value);
        else if (key == "crosslink_quant_step")
            params.crosslink_quant_step = std::stod(value);
        else if (key == "crosslink_bin_size")
            params.crosslink_bin_size = std::stod(value);
        else
            throw std::runtime_error("unknown parameter: " + key);
    }

    // Extend the interior by one fiber length to hold frozen boundary beads.
    params.edge_extension = params.fiber_length;
    params.sizex_extended = params.sizex + 2 * params.edge_extension;
    params.sizey_extended = params.sizey + 2 * params.edge_extension;
    if (params.sizez != 1.0)
        params.sizez_extended = params.sizez + 2 * params.edge_extension;
    else
        params.sizez_extended = 1.0;

    params.bead_spacing = params.fiber_length / (params.n_beads_per_fiber - 1);
    params.mass = 1.0;

    if (bond_raw.empty())
        throw std::runtime_error("params file must define at least bond1_name and bond1_k_spring");

    // LAMMPS bond type IDs must form a contiguous sequence starting at one.
    int expected = 1;
    for (const auto &entry : bond_raw) {
        const int idx = entry.first;
        const std::array<std::string, 3> &raw = entry.second;
        if (idx != expected)
            throw std::runtime_error("bond type indices must be 1,2,3,...: missing bond" + std::to_string(expected));
        if (raw[0].empty() || raw[1].empty())
            throw std::runtime_error("bond" + std::to_string(idx) + " needs a name and a k_spring");

        BondType bt;
        bt.name = raw[0];
        bt.k_spring = std::stod(raw[1]);
        bt.rest_length = raw[2].empty() ? params.bead_spacing : std::stod(raw[2]);
        bond_types.push_back(bt);
        ++expected;
    }

    // Set simulation box size
    box = {static_cast<double>(params.sizex_extended),
           static_cast<double>(params.sizey_extended),
           static_cast<double>(params.sizez_extended)};
}

/// Return whether pos is outside the inclusive mobile interior.
///
/// Compare against the extended box inset by one fiber length. Ignore z for a
/// planar network; a bead exactly on an interior limit remains mobile.
bool ECM::bead_is_in_edge(const Vec3 &pos) {
    const double extension = params.edge_extension;
    const double x_min = extension;
    const double y_min = extension;
    const double z_min = extension;
    const double x_max = params.sizex_extended - extension;
    const double y_max = params.sizey_extended - extension;
    const double z_max = params.sizez_extended - extension;

    // The planar case ignores z when classifying frozen boundary beads.
    if (params.sizez != 1.0)
        return pos.x < x_min || pos.x > x_max ||
               pos.y < y_min || pos.y > y_max ||
               pos.z < z_min || pos.z > z_max;
    else
        return pos.x < x_min || pos.x > x_max ||
               pos.y < y_min || pos.y > y_max;
}

/// Populate bead arrays and consecutive fiber bonds and bending triplets.
///
/// Use params.seed to sample each fiber's first bead in the mobile interior
/// and a uniform planar or spherical direction. Extend by bead_spacing without
/// overlap checks or wrapping. Bead IDs and fiber indices are zero-based.
void ECM::build_ecm() {
    const double spacing = params.bead_spacing;
    const double extension = params.edge_extension;

    std::mt19937 rng(params.seed);
    std::uniform_real_distribution<double> x_dist(extension, params.sizex_extended - extension);
    std::uniform_real_distribution<double> y_dist(extension, params.sizey_extended - extension);
    std::uniform_real_distribution<double> z_dist(0.0, 1.0);
    if (params.sizez != 1.0) {
        z_dist = std::uniform_real_distribution<double>(extension, params.sizez_extended - extension);
    }
    std::uniform_real_distribution<double> angle_dist(0.0, 2.0 * M_PI);
    std::uniform_real_distribution<double> cos_theta_dist(-1.0, 1.0);

    bead_ids.reserve(params.n_fibers * params.n_beads_per_fiber);
    bead_positions.reserve(params.n_fibers * params.n_beads_per_fiber);
    fiber_of_bead.reserve(params.n_fibers * params.n_beads_per_fiber);
    bead_type.reserve(params.n_fibers * params.n_beads_per_fiber);

    // Each fiber starts at a sampled interior position and extends along one direction.
    for (int f = 0; f < params.n_fibers; f++) {
        // Determine the starting position
        const double start_x = x_dist(rng);
        const double start_y = y_dist(rng);
        const double start_z = params.sizez == 1.0 ? 0.0 : z_dist(rng);
        const double phi = angle_dist(rng);

        // Determine the fiber direction
        double direction_x, direction_y, direction_z;
        if (params.sizez != 1.0) {
            // Uniform cos(theta) avoids clustering directions near the poles.
            const double cos_theta = cos_theta_dist(rng);
            const double sin_theta = std::sqrt(1.0 - cos_theta * cos_theta);

            direction_x = sin_theta * std::cos(phi);
            direction_y = sin_theta * std::sin(phi);
            direction_z = cos_theta;
        }
        else {
            direction_x = std::cos(phi);
            direction_y = std::sin(phi);
            direction_z = 0.0;
        }

        // Determine the bead locations and save these
        for (int b = 0; b < params.n_beads_per_fiber; b++) {
            const double offset = b * spacing;
            const Vec3 pos = {start_x + offset * direction_x,
                              start_y + offset * direction_y,
                              start_z + offset * direction_z};

            bead_ids.push_back(f * params.n_beads_per_fiber + b);
            bead_positions.push_back(pos);
            fiber_of_bead.push_back(f);
            bead_type.push_back(bead_is_in_edge(pos) ? 1 : 2);
        }
    }

    // Create and save all the bonds
    // Warning: this only works using this method iff the initialisation
    // of bead_ids is conserved.
    for (int f = 0; f < params.n_fibers; f++) {
        const int base = f * params.n_beads_per_fiber;
        for (int b = 0; b + 1 < params.n_beads_per_fiber; b++) {
            straight_bonds.push_back({base + b, base + b + 1});
        }
        for (int b = 0; b + 2 < params.n_beads_per_fiber; b++) {
            angular_bonds.push_back({base + b, base + b + 1, base + b + 2});
        }
    }
}

/// Sample initial bead pairs and append their quantized harmonic bond types.
///
/// Propagate sampling failures to the caller. Each rest-length type has spring
/// constant 1.0; output assigns crosslinks type_index + 2, assuming the configured
/// fiber bond occupies the single preceding type.
void ECM::create_initial_crosslinks() {CrosslinkDensityDistributor distributor(params.crosslink_density, params.max_crosslinks_bead, params.max_crosslink_r, params.crosslink_quant_step, params.seed);
    
    // Select all the bonds and save them to the ecm class
    crosslinks = distributor.select_bonds(bead_positions);

    // Each quantized rest length needs its own LAMMPS harmonic bond type.
    // Add these to the ecm class
    for (std::size_t i = 0; i < distributor.possible_r0().size(); ++i)
        bond_types.push_back({"cross_" + std::to_string(i), 1.0, distributor.possible_r0()[i]});
}

/// Overwrite params.data_file with molecular atoms, bonds, angles, and box bounds.
///
/// Use bead type 1 for frozen boundary beads and type 2 for mobile beads. Molecule
/// IDs are fiber indices + 1. Return false if opening or writing the stream fails;
/// force coefficients are configured separately by the simulation driver.
bool ECM::write_initial_data_file() {
    std::ofstream out(params.data_file);
    if (!out)
        return false;

    out << std::setprecision(15);

    out << "LAMMPS data file: " << params.n_fibers << " fibers of "
        << params.n_beads_per_fiber << " beads\n\n";
    out << bead_positions.size() << " atoms\n";
    out << (straight_bonds.size() + crosslinks.size()) << " bonds\n";
    out << angular_bonds.size() << " angles\n\n";
    out << "2 atom types\n";
    out << bond_types.size() << " bond types\n";
    out << "1 angle types\n\n";
    out << "0.0 " << box.x << " xlo xhi\n";
    out << "0.0 " << box.y << " ylo yhi\n";
    // LAMMPS requires the 2D z bounds to straddle zero.
    if (params.sizez == 1.0)
        out << "-0.5 0.5 zlo zhi\n\n";
    else
        out << "0.0 " << box.z << " zlo zhi\n\n";

    out << "Masses\n\n";
    out << "1 " << params.mass << "\n";
    out << "2 " << params.mass << "\n\n";

    // Convert zero-based bead IDs to positive LAMMPS atom IDs only on output.
    // Molecular atom records contain atom ID, fiber ID, bead type, and coordinates.
    out << "Atoms # molecular\n\n";
    for (std::size_t i = 0; i < bead_positions.size(); ++i) {
        const Vec3 &p = bead_positions[i];
        out << (bead_ids[i] + 1) << " " << (fiber_of_bead[i] + 1) << " " << bead_type[i]
            << " " << p.x << " " << p.y << " " << p.z << "\n";
    }

    // Fiber bonds use type 1; crosslink type indices are offset to start at type 2.
    out << "\nBonds\n\n";
    int bond_id = 1;
    for (const auto &b : straight_bonds) out << bond_id++ << " 1 " << (b[0] + 1) << " " << (b[1] + 1) << "\n";
    for (const auto &x : crosslinks) out << bond_id++ << " " << (2 + x.type_index) << " " << (x.bead_a + 1) << " " << (x.bead_b + 1) << "\n";

    out << "\nAngles\n\n";
    for (std::size_t i = 0; i < angular_bonds.size(); ++i) out << (i + 1) << " 1 " << (angular_bonds[i][0] + 1) << " " << (angular_bonds[i][1] + 1) << " " << (angular_bonds[i][2] + 1) << "\n";

    return static_cast<bool>(out);
}

/// Execute cmd on the live LAMMPS handle or throw its reported error.
///
/// Include the command and LAMMPS error message in the exception. Call only after
/// the owned handle has been initialized successfully.
void ECM::run_lammps_command(const std::string &cmd) {
    lammps_command(lmp, cmd.c_str());
    if (!lammps_has_error(lmp))
        return;

    char buffer[512] = {};
    lammps_get_last_error_message(lmp, buffer, sizeof(buffer));
    throw std::runtime_error("LAMMPS error after '" + cmd + "': " + buffer);
}

/// Write the initial data file and open a serial LAMMPS instance to read it.
///
/// Configure LJ units and molecular atoms, using fixed spatial boundaries and
/// periodic z for 2D. Return false on file or handle creation failure. If a
/// command throws, close the handle before propagating the exception.
bool ECM::setup_lammps_from_data_file() {
    if (!write_initial_data_file()) {
        std::fprintf(stderr, "error: cannot write %s\n", params.data_file.c_str());
        return false;
    }

    const long frozen = std::count(bead_type.begin(), bead_type.end(), 1);

    lmp = lammps_open_no_mpi(0, nullptr, nullptr);
    if (!lmp) {
        std::fprintf(stderr, "error: cannot initialize LAMMPS\n");
        return false;
    }

    const bool is_2d = params.sizez == 1.0;

    try {
        run_lammps_command("units lj");
        run_lammps_command("atom_style molecular");
        run_lammps_command("atom_modify map yes");
        if (is_2d) run_lammps_command("dimension 2");
        run_lammps_command(is_2d ? "boundary f f p" : "boundary f f f");
        run_lammps_command("read_data " + params.data_file);

        std::printf("initial conditions verified: %g beads in %s (%ld frozen boundary beads)\n",
                    lammps_get_natoms(lmp), params.data_file.c_str(), frozen);
    } catch (...) {
        // The ECM destructor does not run if construction fails.
        lammps_close(lmp);
        lmp = nullptr;
        throw;
    }

    return true;
}

/// Close the owned LAMMPS instance if initialization supplied a handle.
ECM::~ECM() {
    if (lmp)
        lammps_close(lmp);
}

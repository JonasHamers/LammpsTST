// ecm.cpp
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

std::string trim(const std::string &s) {
    const auto first = s.find_first_not_of(" \t\r\n");
    if (first == std::string::npos)
        return "";
    const auto last = s.find_last_not_of(" \t\r\n");
    return s.substr(first, last - first + 1);
}

}

void ECM::load_ecm_parameters(const std::string &path) {
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error("Cannot open " + path);
    }
    
    std::map<int, std::array<std::string, 3>> bond_raw;
    std::string line;
    while (std::getline(in, line)) {
        const auto hash = line.find('#');
        if (hash != std::string::npos) line = line.substr(0, hash);   // strip comments
        const auto eq = line.find('=');
        if (eq == std::string::npos) continue;                        // blank lines
        const std::string key   = trim(line.substr(0, eq));
        const std::string value = trim(line.substr(eq + 1));

        const bool is_bond_key = key.rfind("bond", 0) == 0 && key.size() > 4 && std::isdigit(static_cast<unsigned char>(key[4]));
        if (is_bond_key) {
            const auto underscore = key.find('_', 4);
            if (underscore == std::string::npos) throw std::runtime_error("unknown parameter: " + key);
            const int idx = std::stoi(key.substr(4, underscore - 4));
            if (idx < 1) throw std::runtime_error("unknown parameter: " + key);
            const std::string field = key.substr(underscore + 1);
            auto &raw = bond_raw[idx];
            if      (field == "name")        raw[0] = value;
            else if (field == "k_spring")    raw[1] = value;
            else if (field == "rest_length") raw[2] = value;
            else throw std::runtime_error("unknown parameter: " + key);
        }
        else if (key == "n_fibers") params.n_fibers = std::stoi(value);
        else if (key == "n_beads_per_fiber") params.n_beads_per_fiber = std::stoi(value);
        else if (key == "fiber_length") params.fiber_length = std::stod(value);
        else if (key == "sizex") params.sizex = std::stoi(value);
        else if (key == "sizey") params.sizey = std::stoi(value);
        else if (key == "sizez") params.sizez = std::stoi(value);
        else if (key == "seed") params.seed = std::stoul(value);
        else if (key == "data_file") params.data_file = value;
        else if (key == "crosslink_density") params.crosslink_density = std::stod(value);
        else if (key == "max_crosslinks_bead") params.max_crosslinks_bead = std::stoi(value);
        else if (key == "max_crosslink_r") params.max_crosslink_r = std::stod(value);
        else if (key == "crosslink_quant_step") params.crosslink_quant_step = std::stod(value);
        else if (key == "crosslink_bin_size") params.crosslink_bin_size = std::stod(value);
        else throw std::runtime_error("unknown parameter: " + key);
    }
    
    params.edge_extension = params.fiber_length;
    params.sizex_extended = params.sizex + 2*params.edge_extension;
    params.sizey_extended = params.sizey + 2*params.edge_extension;
    if (params.sizez != 1.0) params.sizez_extended = params.sizez + 2*params.edge_extension;
    else params.sizez_extended = 1.0;
    
    params.bead_spacing = params.fiber_length / (params.n_beads_per_fiber - 1);
    params.mass = 1.0;
    
    if (bond_raw.empty())
        throw std::runtime_error("params file must define at least bond1_name and bond1_k_spring");
    int expected = 1;
    for (const auto &entry : bond_raw) {
        const int idx = entry.first;
        const std::array<std::string, 3> &raw = entry.second;
        if (idx != expected)
            throw std::runtime_error("bond type indices must be 1,2,3,...: missing bond" +
                                     std::to_string(expected));
        if (raw[0].empty() || raw[1].empty())
            throw std::runtime_error("bond" + std::to_string(idx) +
                                     " needs a name and a k_spring");
        BondType bt;
        bt.name = raw[0];
        bt.k_spring = std::stod(raw[1]);
        bt.rest_length = raw[2].empty() ? params.bead_spacing : std::stod(raw[2]);
        bond_types.push_back(bt);
        ++expected;
    }
    
    box = {static_cast<double>(params.sizex_extended),
           static_cast<double>(params.sizey_extended),
           static_cast<double>(params.sizez_extended)};
}

bool ECM::bead_is_in_edge(const Vec3 &pos) {
    const double extension = params.edge_extension;
    const double x_min = extension;
    const double y_min = extension;
    const double z_min = extension;
    const double x_max = params.sizex_extended - extension;
    const double y_max = params.sizey_extended - extension;
    const double z_max = params.sizez_extended - extension;
    
    if (params.sizez != 1.0) return pos.x < x_min || pos.x > x_max || pos.y < y_min || pos.y > y_max || pos.z < z_min || pos.z > z_max;
    else return pos.x < x_min || pos.x > x_max || pos.y < y_min || pos.y > y_max;
}

void ECM::build_ecm() {
    const double spacing = params.bead_spacing;
    const double extension = params.edge_extension;
    
    std::mt19937 rng(params.seed);
    std::uniform_real_distribution<double> x_dist(extension, params.sizex_extended - extension);
    std::uniform_real_distribution<double> y_dist(extension, params.sizey_extended - extension);
    std::uniform_real_distribution<double> z_dist(0.0, 1.0);
    if (params.sizez != 1.0)
        z_dist = std::uniform_real_distribution<double>(extension, params.sizez_extended - extension);
    std::uniform_real_distribution<double> angle_dist(0.0, 2.0 * M_PI);
    std::uniform_real_distribution<double> cos_theta_dist(-1.0, 1.0);
    
    bead_ids.reserve(params.n_fibers * params.n_beads_per_fiber);
    bead_positions.reserve(params.n_fibers * params.n_beads_per_fiber);
    fiber_of_bead.reserve(params.n_fibers * params.n_beads_per_fiber);
    bead_type.reserve(params.n_fibers * params.n_beads_per_fiber);
    
    for (int f = 0; f < params.n_fibers; f++) {
        const double center_x = x_dist(rng);
        const double center_y = y_dist(rng);
        const double center_z = params.sizez == 1.0 ? 0.5 : z_dist(rng);
        const double phi = angle_dist(rng);

        
        double direction_x, direction_y, direction_z;
        if (params.sizez != 1.0) {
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
        
        for (int b = 0; b < params.n_beads_per_fiber; b++) {
            const double offset = b * spacing;
            const Vec3 pos = {center_x + offset * direction_x,
                              center_y + offset * direction_y,
                              center_z + offset * direction_z};
            
            bead_ids.push_back(f * params.n_beads_per_fiber + b + 1);
            bead_positions.push_back(pos);
            fiber_of_bead.push_back(f);
            bead_type.push_back(bead_is_in_edge(pos) ? 1 : 2);
        }
    }
    
    for (int f = 0; f < params.n_fibers; f++) {
        const int base = f * params.n_beads_per_fiber;
        for (int b = 0; b + 1 < params.n_beads_per_fiber; b++) {
            straight_bonds.push_back({base + b + 1, base + b + 2});
        }
        for (int b = 0; b + 2 < params.n_beads_per_fiber; b++) {
            angular_bonds.push_back({base + b + 1, base + b + 2, base + b + 3});
        }
    }
}

void ECM::create_initial_crosslinks() {
    CrosslinkDensityDistributor distributor(params.crosslink_density, params.max_crosslinks_bead, params.max_crosslink_r, params.crosslink_quant_step, params.seed);
    crosslinks = distributor.select_bonds(bead_positions);

    for (std::size_t i = 0; i < distributor.possible_r0().size(); ++i)
        bond_types.push_back({"cross_" + std::to_string(i), 1.0, distributor.possible_r0()[i]});
}

bool ECM::write_initial_data_file() {
    std::ofstream out(params.data_file);
    if (!out)
        return false;

    out << std::setprecision(15);

    out << "LAMMPS data file: " << params.n_fibers << " fibers of "
        << params.n_beads_per_fiber << " beads\n\n";
    out << bead_positions.size() << " atoms\n";
    out << straight_bonds.size() << " bonds\n";
    out << crosslinks.size() << " crosslinks\n";
    out << angular_bonds.size() << " angles\n\n";
    out << "2 atom types\n";
    out << bond_types.size() << " bond types\n";
    out << "1 angle types\n\n";
    out << "0.0 " << box.x << " xlo xhi\n";
    out << "0.0 " << box.y << " ylo yhi\n";
    out << "0.0 " << box.z << " zlo zhi\n\n";

    out << "Masses\n\n";
    out << "1 " << params.mass << "\n";
    out << "2 " << params.mass << "\n\n";

    out << "Atoms # molecular\n\n";
    for (std::size_t i = 0; i < bead_positions.size(); ++i) {
        const Vec3 &p = bead_positions[i];
        out << bead_ids[i] << " " << (fiber_of_bead[i] + 1) << " " << bead_type[i]
            << " " << p.x << " " << p.y << " " << p.z << "\n";
    }

    out << "\nBonds\n\n";
    int bond_id = 1;
    for (const auto &b : straight_bonds)
        out << bond_id++ << " 1 " << b[0] << " " << b[1] << "\n";
    for (const auto &x : crosslinks)
        out << bond_id++ << " " << (2 + x.type_index) << " " << x.bead_a << " " << x.bead_b << "\n";

    out << "\nAngles\n\n";
    for (std::size_t i = 0; i < angular_bonds.size(); ++i)
        out << (i + 1) << " 1 " << angular_bonds[i][0] << " " << angular_bonds[i][1]
            << " " << angular_bonds[i][2] << "\n";

    return static_cast<bool>(out);
}

bool ECM::run_lammps_command(const std::string &cmd)
{
    lammps_command(lmp, cmd.c_str());
    if (!lammps_has_error(lmp))
        return true;

    char buffer[512];
    lammps_get_last_error_message(lmp, buffer, sizeof(buffer));
    std::fprintf(stderr, "LAMMPS error after '%s': %s\n", cmd.c_str(), buffer);
    return false;
}

bool ECM::setup_lammps_from_data_file()
{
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

    bool ok = true;
    ok = ok && run_lammps_command("units lj");
    ok = ok && run_lammps_command("atom_style molecular");
    ok = ok && run_lammps_command("atom_modify map yes");
    if (is_2d)
        ok = ok && run_lammps_command("dimension 2");
    ok = ok && run_lammps_command(is_2d ? "boundary f f p" : "boundary f f f");
    ok = ok && run_lammps_command("read_data " + params.data_file);

    if (ok) {
        std::printf("initial conditions verified: %g beads in %s (%ld frozen boundary beads)\n",
                    lammps_get_natoms(lmp), params.data_file.c_str(), frozen);
    } else {
        lammps_close(lmp);
        lmp = nullptr;
    }
    return ok;
}

ECM::~ECM()
{
    if (lmp)
        lammps_close(lmp);
}

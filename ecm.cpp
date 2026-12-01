// ecm.cpp
#include "ecm.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <random>
#include <stdexcept>
#include <vector>

#include <lammps/library.h>

namespace {

std::string trim(const std::string &s)
{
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
    
    std::string line;
    while (std::getline(in, line)) {
        const auto hash = line.find('#');
        if (hash != std::string::npos) line = line.substr(0, hash);   // strip comments
        const auto eq = line.find('=');
        if (eq == std::string::npos) continue;                        // blank lines
        const std::string key   = trim(line.substr(0, eq));
        const std::string value = trim(line.substr(eq + 1));

        if      (key == "n_fibers")             params.n_fibers = std::stoi(value);
        else if (key == "n_beads_per_fiber")    params.n_beads_per_fiber = std::stoi(value);
        else if (key == "fiber_length")         params.fiber_length = std::stod(value);
        else if (key == "sizex")                params.sizex = std::stoi(value);
        else if (key == "sizey")                params.sizey = std::stoi(value);
        else if (key == "sizez")                params.sizez = std::stoi(value);
        else if (key == "seed")                 params.seed = std::stoul(value);
        else if (key == "data_file")            params.data_file = value;
        else throw std::runtime_error("unknown parameter: " + key);
    }
    
    params.edge_extension = params.fiber_length;
    params.sizex_extended = params.sizex + 2*params.edge_extension;
    params.sizey_extended = params.sizey + 2*params.edge_extension;
    if (params.sizez != 1.0) params.sizez_extended = params.sizez + 2*params.edge_extension;
    else params.sizez_extended = 1.0;
    
    params.bead_spacing = params.fiber_length / (params.n_beads_per_fiber - 1);
    params.mass = 1.0;
    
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

/** @file ecm.cpp
 * @brief Parameter loading, network construction, and coordination of engine/model operations.
 */
#include "ecm.hpp"
#include "crosslink_types.hpp"
#include "initial_crosslinks.hpp"
#include "../adhesions/cell_ecm_interactions.hpp"
#include <tuple>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <fstream>
#include <iomanip>
#include <random>
#include <stdexcept>
#include <vector>



void ECM::ValidateAndDeriveParameters() {
    par.ValidateECM();

    if (par.ecm.fiber_type_parameters.empty())
        throw std::invalid_argument("Define at least one complete fiber1_* type");

    geometry_.fiber_count = 0;
    double longestFiber = 0.0;
    long long totalBeads = 0;
    long long totalBonds = 0;
    long long totalAngles = 0;
    for (std::size_t material = 0; material < par.ecm.fiber_type_parameters.size(); ++material) {
        const auto &type = par.ecm.fiber_type_parameters[material];
        if (type.count < 0 || type.beads_per_fiber < 2 ||
            !std::isfinite(type.length) || type.length <= 0 ||
            !std::isfinite(type.stretching_stiffness) || type.stretching_stiffness < 0 ||
            !std::isfinite(type.stretching_rest_length) || type.stretching_rest_length <= 0 ||
            !std::isfinite(type.bending_stiffness) || type.bending_stiffness < 0 ||
            !std::isfinite(type.bending_rest_angle) || type.bending_rest_angle <= 0 || type.bending_rest_angle > 180)
            throw std::invalid_argument("Invalid geometry or mechanics for fiber" + std::to_string(material + 1));

        totalBeads += static_cast<long long>(type.count) * type.beads_per_fiber;
        totalBonds += static_cast<long long>(type.count) * (type.beads_per_fiber - 1);
        totalAngles += static_cast<long long>(type.count) * (type.beads_per_fiber - 2);
        if (totalBeads > std::numeric_limits<int>::max() ||
            totalBonds > std::numeric_limits<int>::max() || totalAngles > std::numeric_limits<int>::max())
            throw std::invalid_argument("Fiber topology exceeds supported integer IDs");
        geometry_.fiber_count += type.count;
        longestFiber = std::max(longestFiber, type.length);
    }
    if (geometry_.fiber_count == 0)
        throw std::invalid_argument("At least one fiber must be requested");

    // Validate material-pair rows before registering any LAMMPS interaction types.
    std::set<std::array<int, 2>> enabledPairs;
    long long registrySize = par.ecm.fiber_type_parameters.size();
    for (const auto &pair : par.ecm.crosslink_parameters) {
        if (pair.material_a < 0 || pair.material_a > pair.material_b || pair.material_b >= static_cast<int>(par.ecm.fiber_type_parameters.size()) ||
            !std::isfinite(pair.initial_density) || pair.initial_density < 0 ||
            !std::isfinite(pair.stiffness) || pair.stiffness < 0 ||
            !std::isfinite(pair.max_distance) || pair.max_distance <= 0 ||
            !std::isfinite(pair.max_distance * pair.max_distance) || pair.max_distance * pair.max_distance == 0 ||
            !std::isfinite(pair.rest_length_step) || pair.rest_length_step <= 0 ||
            pair.rest_length_step > pair.max_distance)
            throw std::invalid_argument("Invalid crosslink material pair, density, stiffness, cutoff, or spacing");
        if (!enabledPairs.insert({pair.material_a, pair.material_b}).second)
            throw std::invalid_argument("Duplicate unordered crosslink material pair");
        registrySize += CrosslinkBinCount(pair);
        if (registrySize > std::numeric_limits<int>::max())
            throw std::invalid_argument("Too many LAMMPS bond types");
    }

    const auto &domain = par.domain;
    const bool planar = domain.sizez == 1;
    auto &geometry = geometry_;
    if (planar && domain.midfield > 1.0) {
        geometry.active_lower.x = std::max(1, midfield_border_width(domain.sizex, domain.midfield));
        geometry.active_lower.y = std::max(1, midfield_border_width(domain.sizey, domain.midfield));
    }
    geometry.active_upper = {domain.sizex - geometry.active_lower.x,
                             domain.sizey - geometry.active_lower.y,
                             static_cast<double>(domain.sizez)};
    if (geometry.active_lower.x >= geometry.active_upper.x ||
        geometry.active_lower.y >= geometry.active_upper.y)
        throw std::invalid_argument("midfield must leave a nonempty active CPM domain");

    geometry.box_lower = {geometry.active_lower.x - longestFiber,
                          geometry.active_lower.y - longestFiber,
                          planar ? -0.5 : -longestFiber};
    geometry.box_upper = {geometry.active_upper.x + longestFiber,
                          geometry.active_upper.y + longestFiber,
                          planar ? 0.5 : domain.sizez + longestFiber};

    // Unit-cell grid indices use integer coordinates even for fractional box edges.
    const auto grid_extent = [](double lower, double upper, int &origin) {
        const double first = std::floor(lower);
        const double past_last = std::ceil(upper);
        const double extent = past_last - first;
        if (first < std::numeric_limits<int>::min() || past_last > std::numeric_limits<int>::max() ||
            extent > std::numeric_limits<int>::max())
            throw std::invalid_argument("Extended domain exceeds supported grid dimensions");
        origin = static_cast<int>(first);
        return static_cast<int>(extent);
    };
    geometry.sizex_extended = grid_extent(geometry.box_lower.x, geometry.box_upper.x, geometry.grid_origin[0]);
    geometry.sizey_extended = grid_extent(geometry.box_lower.y, geometry.box_upper.y, geometry.grid_origin[1]);
    geometry.sizez_extended = planar ? 1 :
        grid_extent(geometry.box_lower.z, geometry.box_upper.z, geometry.grid_origin[2]);
}

bool ECM::BeadIsInEdge(const Vec3 &pos) {
    const auto &lower = geometry_.active_lower;
    const auto &upper = geometry_.active_upper;

    const bool below = pos.y < lower.y;
    const bool above = pos.y >= upper.y;
    if (!par.ecm.boundary_fix_all)
        return (par.ecm.boundary_fix_bottom && below) ||
               (par.ecm.boundary_fix_top && above);

    return below || above || pos.x < lower.x || pos.x >= upper.x ||
           (par.domain.sizez != 1 && (pos.z < lower.z || pos.z >= upper.z));
}

std::vector<Vec3> ECM::SampleFiber2D(const FiberTypeParameters &type, std::mt19937 &rng) {
    const auto &lower = geometry_.active_lower;
    const auto &upper = geometry_.active_upper;
    std::uniform_real_distribution<double> x_dist(lower.x, upper.x);
    std::uniform_real_distribution<double> y_dist(lower.y, upper.y);
    std::uniform_real_distribution<double> angle_dist(0.0, 2.0 * M_PI);

    const double spacing = type.length / (type.beads_per_fiber - 1);
    const double start_x = x_dist(rng);
    const double start_y = y_dist(rng);
    const double phi = angle_dist(rng);
    const double direction_x = std::cos(phi);
    const double direction_y = std::sin(phi);

    std::vector<Vec3> fiber_bead_positions;
    
    // Find the bead positions for each bead in the fiber
    for (int b = 0; b < type.beads_per_fiber; b++) {
        const double offset = b * spacing;
        const Vec3 bead_pos = {start_x + offset * direction_x,
                               start_y + offset * direction_y,
                               0.0};
        fiber_bead_positions.push_back(bead_pos);
    }
    
    return fiber_bead_positions;
}

using ExcludedVolume = std::vector<std::vector<std::vector<bool>>>;
std::vector<Vec3> ECM::SampleFiber3D(const FiberTypeParameters &type, std::mt19937 &rng, const ExcludedVolume *excluded_volume) {
    const auto is_excluded = [excluded_volume](int x, int y, int z) {
        return excluded_volume != nullptr && (*excluded_volume)[x][y][z];
    };
    
    // Prepare the independent geometry distributions
    std::uniform_real_distribution<double> x_dist(0.0, par.domain.sizex);
    std::uniform_real_distribution<double> y_dist(0.0, par.domain.sizey);
    std::uniform_real_distribution<double> z_dist(0.0, par.domain.sizez);
    std::uniform_real_distribution<double> angle_dist(0.0, 2.0 * M_PI);
    std::uniform_real_distribution<double> cos_theta_dist(-1.0, 1.0);
    
    // Return vector
    std::vector<Vec3> fiber_bead_positions;
    
    // Bead spacing
    const double spacing = type.length / (type.beads_per_fiber - 1);
    
    // Draw random starting point and direction
    bool found_starting_pos = false;
    bool found_direction = false;
    
    double start_x, start_y, start_z;
    double phi, cos_theta;
    double direction_x, direction_y, direction_z;
    
    // Find a correct starting point
    while (!found_starting_pos) {
        start_x = x_dist(rng);
        start_y = y_dist(rng);
        start_z = z_dist(rng);
        
        const int x_int = static_cast<int>(std::floor(start_x));
        const int y_int = static_cast<int>(std::floor(start_y));
        const int z_int = static_cast<int>(std::floor(start_z));
        
        if (!is_excluded(x_int, y_int, z_int)) {
            found_starting_pos = true;
        }
    }
    
    // Find a correct direction and save the bead locations
    while (!found_direction) {
        fiber_bead_positions.clear();
        
        phi = angle_dist(rng);
        cos_theta = cos_theta_dist(rng);
        const double sin_theta = std::sqrt(1.0 - cos_theta * cos_theta);
        
        direction_x = sin_theta * std::cos(phi);
        direction_y = sin_theta * std::sin(phi);
        direction_z = cos_theta;
        
        // Find the bead positions for each bead in the fiber
        for (int b = 0; b < type.beads_per_fiber; b++) {
            const double offset = b * spacing;
            const Vec3 bead_pos = {start_x + offset * direction_x,
                                   start_y + offset * direction_y,
                                   start_z + offset * direction_z};
            
            // Check the eligibility of the bead position
            const int x_int = static_cast<int>(std::floor(bead_pos.x));
            const int y_int = static_cast<int>(std::floor(bead_pos.y));
            const int z_int = static_cast<int>(std::floor(bead_pos.z));
            
            if (is_excluded(x_int, y_int, z_int)) {
                break;
            }
            
            fiber_bead_positions.push_back(bead_pos);
        }
        
        if (fiber_bead_positions.size() == static_cast<std::size_t>(type.beads_per_fiber)) {
            found_direction = true;
        }
    }
    
    return fiber_bead_positions;
}

void ECM::BuildECM() {
    // Prepare independent geometry distributions for the selected dimension.
    std::mt19937 rng(par.ecm.seed);

    // Reserve parallel arrays whose entries share zero-based bead indices.
    std::size_t totalBeads = 0;
    for (const auto &type : par.ecm.fiber_type_parameters)
        totalBeads += static_cast<std::size_t>(type.count) * type.beads_per_fiber;
    bead_lammps_ids.reserve(totalBeads);
    initial_bead_positions.reserve(totalBeads);
    bead_fiber_indices.reserve(totalBeads);
    fiber_type_indices.reserve(geometry_.fiber_count);
    bead_is_frozen.reserve(totalBeads);
    bead_is_adhesion.reserve(totalBeads);

    int fiber = 0;
    for (std::size_t typeIndex = 0; typeIndex < par.ecm.fiber_type_parameters.size(); ++typeIndex) {
        const auto &type = par.ecm.fiber_type_parameters[typeIndex];
        
        // Sample a fiber origin and orientation, then place equally spaced beads.
        for (int f = 0; f < type.count; ++f, ++fiber) {
            fiber_type_indices.push_back(static_cast<int>(typeIndex));
            
            std::vector<Vec3> fiber_bead_positions;
            if (par.domain.sizez != 1.0) {
                fiber_bead_positions = SampleFiber3D(type, rng);
            }
            else {
                fiber_bead_positions = SampleFiber2D(type, rng);
            }

            const int base = static_cast<int>(initial_bead_positions.size());
            // Append initial coordinates, fiber membership, and frozen/mobile classification.
            for (int b = 0; b < type.beads_per_fiber; b++) {
                bead_lammps_ids.push_back(base + b + 1);
                initial_bead_positions.push_back(fiber_bead_positions[b]);
                bead_fiber_indices.push_back(fiber);
                bead_is_frozen.push_back(BeadIsInEdge(fiber_bead_positions[b]));
                bead_is_adhesion.push_back(false);
            }
            // Assign stretching and bending types independently of frozen/mobile atom types.
            for (int b = 0; b + 1 < type.beads_per_fiber; ++b) {
                fiber_stretching_pairs.push_back({base + b, base + b + 1});
            }
            for (int b = 0; b + 2 < type.beads_per_fiber; ++b) {
                fiber_bending_triplets.push_back({base + b, base + b + 1, base + b + 2});
            }
        }
    }
}

ECM::ECM(const SimulationParameters &settings) : par(settings) {
    ValidateAndDeriveParameters();
    crosslink_model = std::make_unique<CrosslinkModel>(par.ecm.seed);
    adhesion_model = std::make_unique<AdhesionModel>(par.ecm.seed);
    BuildECM();
    bead_index_by_id.reserve(bead_lammps_ids.size());
    for (std::size_t i = 0; i < bead_lammps_ids.size(); ++i)
        bead_index_by_id.emplace(bead_lammps_ids[i], i);
    CreateInitialCrosslinks();
    if (!engine.Initialize(par, NetworkView()))
        throw std::runtime_error("LAMMPS setup failed");
}

ECMNetworkView ECM::NetworkView() const {
    return {bead_lammps_ids, initial_bead_positions, bead_fiber_indices, fiber_type_indices,
            bead_is_frozen, fiber_stretching_pairs, fiber_bending_triplets,
            crosslinks, crosslink_types, geometry_};
}

void ECM::CreateInitialCrosslinks() {
    // Registry entries reference pair/bin identities; coefficients are never duplicated.
    for (std::size_t pair = 0; pair < par.ecm.crosslink_parameters.size(); ++pair)
        for (int bin = 0; bin < CrosslinkBinCount(par.ecm.crosslink_parameters[pair]); ++bin)
            crosslink_types.push_back({static_cast<int>(pair), bin});
    crosslinks = SelectInitialCrosslinks(par, NetworkView());
}

void ECM::PrepareSimulation(bool brownian, int settling_steps) {
    engine.ConfigureMechanics(par, crosslink_types);
    if (brownian) {
        engine.ConfigureBrownian(par);
        engine.RunSteps(settling_steps);
    }
    engine.Minimize();
    engine.WriteRelaxedReference("relaxed_fibers.lammpstrj");
}

void ECM::RunSteps(int steps) {
    engine.RunSteps(steps);
}

void ECM::ResetTimestep() {
    engine.ResetTimestep();
}

void ECM::WriteSnapshot(const std::string &path) {
    engine.WriteSnapshot(path);
}

double ECM::BeadCount() const {
    return engine.AtomCount();
}

void ECM::CreateCrosslink(Crosslink crosslink) {
    CreateCrosslinks({crosslink});
}

void ECM::CreateCrosslinks(const std::vector<Crosslink> &accepted) {
    if (accepted.empty()) return;
    crosslinks.reserve(crosslinks.size() + accepted.size());
    engine.AddBonds(accepted, bead_lammps_ids, par.ecm.fiber_type_parameters.size(),
        [this](const Crosslink &bond) { crosslinks.push_back(bond); });
}

void ECM::CreatePDECrosslinks(const ConcentrationSampler2D &concentrations,
                               double mdTimePerCycle) {
    CreateCrosslinks(SelectPDECrosslinksToCreate(concentrations, mdTimePerCycle));
}

void ECM::CreatePDECrosslinks(const std::vector<std::vector<std::vector<double>>> &concentrations,
                               double mdTimePerCycle) {
    CreateCrosslinks(SelectPDECrosslinksToCreate(concentrations, mdTimePerCycle));
}

std::vector<Crosslink> ECM::SelectPDECrosslinksToCreate(
    const ConcentrationSampler2D &concentrations, double mdTimePerCycle) {
    return crosslink_model->SelectPDECrosslinks(
        concentrations, mdTimePerCycle, par, NetworkView(),
        [this](std::vector<Vec3> &positions) {
            engine.ReadPositions(bead_lammps_ids, positions, true);
        });
}

std::vector<Crosslink> ECM::SelectPDECrosslinksToCreate(
    const std::vector<std::vector<std::vector<double>>> &concentrations, double mdTimePerCycle) {
    return crosslink_model->SelectPDECrosslinks(
        concentrations, mdTimePerCycle, par, NetworkView(),
        [this](std::vector<Vec3> &positions) {
            engine.ReadPositions(bead_lammps_ids, positions, false);
        });
}

std::vector<Crosslink> ECM::SelectPDECrosslinksToDelete(
    const ConcentrationSampler2D &concentrations, double mdTimePerCycle) {
    return crosslink_model->SelectPDECrosslinksToDelete(
        concentrations, mdTimePerCycle, par, NetworkView(),
        [this](std::vector<Vec3> &positions) {
            engine.ReadPositions(bead_lammps_ids, positions, true);
        });
}

std::vector<Crosslink> ECM::SelectPDECrosslinksToDelete(
    const std::vector<std::vector<std::vector<double>>> &concentrations, double mdTimePerCycle) {
    return crosslink_model->SelectPDECrosslinksToDelete(
        concentrations, mdTimePerCycle, par, NetworkView(),
        [this](std::vector<Vec3> &positions) {
            engine.ReadPositions(bead_lammps_ids, positions, false);
        });
}

void ECM::DeletePDECrosslinks(const ConcentrationSampler2D &concentrations, double mdTimePerCycle) {
    
    DeleteCrosslinks(SelectPDECrosslinksToDelete(concentrations, mdTimePerCycle));
}

void ECM::DeletePDECrosslinks(const std::vector<std::vector<std::vector<double>>> &concentrations, double mdTimePerCycle) {
    
    DeleteCrosslinks(SelectPDECrosslinksToDelete(concentrations, mdTimePerCycle));
}

void ECM::DeleteCrosslinks(const std::vector<Crosslink> &selected) {
    if (selected.empty()) {
        return;
    }
    
    // Validate the entire batch before LAMMPS changes any bonds.
    const auto key = [](const Crosslink &bond) {
        return std::make_tuple(std::min(bond.bead_a, bond.bead_b),
                               std::max(bond.bead_a, bond.bead_b),
                               bond.crosslink_type_index);
    };
    std::map<std::tuple<int, int, int>, int> available;
    for (const auto &bond : crosslinks) ++available[key(bond)];
    for (const auto &bond : selected) {
        auto match = available.find(key(bond));
        if (match == available.end() || match->second != 1)
            throw std::invalid_argument("Selected crosslink is missing or duplicated in ECM");
        match->second = 0;
    }

    // Keep the deletion list stable while modifying the network records.
    const std::vector<Crosslink> to_remove = selected;
    
    engine.RemoveBonds(to_remove, bead_lammps_ids, par.ecm.fiber_type_parameters.size(),
        [this](const Crosslink &removed) {
            // Find the matching endpoints and registered crosslink type.
            const auto match = std::find_if(crosslinks.begin(), crosslinks.end(),
                    [&](const Crosslink &stored) {
                        const bool same_endpoints =
                (stored.bead_a == removed.bead_a &&
                 stored.bead_b == removed.bead_b) ||
                (stored.bead_a == removed.bead_b &&
                 stored.bead_b == removed.bead_a);
                
                return same_endpoints && stored.crosslink_type_index == removed.crosslink_type_index;
            });
        
        if (match == crosslinks.end()) {
            throw std::logic_error("Removed crosslink has no matching ECM record");
        }
        // The engine has removed this bond successfully.
        crosslinks.erase(match);
    });
}

void ECM::RemodelCrosslinks(
    const ConcentrationSampler2D &lox, const ConcentrationSampler2D &mmp, double mdTimePerCycle) {
    // Select both batches against the same network before applying either change.
    const auto to_create = SelectPDECrosslinksToCreate(lox, mdTimePerCycle);
    const auto to_delete = SelectPDECrosslinksToDelete(mmp, mdTimePerCycle);
    DeleteCrosslinks(to_delete);
    CreateCrosslinks(to_create);
}

std::size_t ECM::CreateInitialAdhesions(const std::function<bool(int, int)> &in_adhesion_zone) {
    if (par.adhesions.num_initial_adhesions < 0)
        throw std::invalid_argument("num_initial_adhesions must be nonnegative");

    return CreateAdhesionsInZone(in_adhesion_zone, par.adhesions.num_initial_adhesions);
}

std::size_t ECM::CreateExtensionAdhesions(
    const std::function<bool(int, int)> &in_adhesion_zone, std::size_t requested) {
    return CreateAdhesionsInZone(in_adhesion_zone, requested);
}

void ECM::ApplyAdhesionMovesAndReleases(const CellECMInteractions &interactions) {
    const auto &moves = interactions.move_adhesion_particles;
    if (moves.par_id.size() != moves.new_pos.size())
        throw std::invalid_argument("Adhesion move IDs and positions do not match");

    // Resolve both sets of atom IDs before changing the engine.
    std::vector<std::size_t> moved_indices;
    std::vector<Vec3> new_positions;
    moved_indices.reserve(moves.par_id.size());
    new_positions.reserve(moves.new_pos.size());
    for (std::size_t i = 0; i < moves.par_id.size(); ++i) {
        moved_indices.push_back(BeadIndexFromId(moves.par_id[i]));
        new_positions.push_back(Vec3{moves.new_pos[i].x, moves.new_pos[i].y, 0.0});
    }

    std::vector<std::size_t> released_indices;
    released_indices.reserve(interactions.remove_adhesion_particles.par_id.size());
    for (int id : interactions.remove_adhesion_particles.par_id)
        released_indices.push_back(BeadIndexFromId(id));

    MoveAdhesions(moved_indices, new_positions);
    ReleaseAdhesions(released_indices);
}

void ECM::MakeAdhesions(const std::vector<std::size_t> &bead_indices) {
    std::vector<int> atom_ids;
    atom_ids.reserve(bead_indices.size());
    
    for (std::size_t bead_index : bead_indices) {
        if (bead_index >= bead_lammps_ids.size()) {
            throw std::out_of_range("Invalid adhesion bead index");
        }
        if (bead_is_frozen[bead_index] || bead_is_adhesion[bead_index]) {
            throw std::invalid_argument("Adhesion bead must be free");
        }
        
        atom_ids.push_back(bead_lammps_ids[bead_index]);
    }
    
    engine.AddAdhesionBeads(atom_ids);
    
    for (std::size_t bead_index : bead_indices) {
        bead_is_adhesion[bead_index] = true;
    }
}

std::size_t ECM::CreateAdhesionsInZone(const std::function<bool(int, int)> &in_adhesion_zone, std::size_t requested) {
    
    auto selected = adhesion_model->SelectCandidates(
        engine, bead_lammps_ids, bead_is_frozen, bead_is_adhesion, in_adhesion_zone, requested);
    MakeAdhesions(selected);
    return selected.size();
}

void ECM::MoveAdhesions(
    const std::vector<std::size_t> &bead_indices,
    const std::vector<Vec3> &new_positions) {

    if (bead_indices.size() != new_positions.size())
        throw std::invalid_argument("Adhesion indices and positions must have equal sizes");

    std::vector<int> atom_ids;
    atom_ids.reserve(bead_indices.size());

    for (std::size_t bead_index : bead_indices) {
        if (bead_index >= bead_lammps_ids.size())
            throw std::out_of_range("Invalid adhesion bead index");

        if (!bead_is_adhesion[bead_index])
            throw std::invalid_argument("Cannot move a bead that is not an adhesion");

        atom_ids.push_back(bead_lammps_ids[bead_index]);
    }

    engine.MoveAdhesionBeads(atom_ids, new_positions);
}

void ECM::ReleaseAdhesions(
    const std::vector<std::size_t> &bead_indices) {

    std::vector<int> atom_ids;
    atom_ids.reserve(bead_indices.size());

    for (std::size_t bead_index : bead_indices) {
        if (bead_index >= bead_lammps_ids.size())
            throw std::out_of_range("Invalid adhesion bead index");

        if (!bead_is_adhesion[bead_index])
            throw std::invalid_argument("Cannot release a bead that is not an adhesion");

        atom_ids.push_back(bead_lammps_ids[bead_index]);
    }

    engine.RemoveAdhesionBeads(atom_ids);

    for (std::size_t bead_index : bead_indices)
        bead_is_adhesion[bead_index] = false;
}

std::size_t ECM::BeadIndexFromId(int atom_id) const {
    return bead_index_by_id.at(atom_id);
}

void ECM::VisitSelectedBeadPositions(
    const std::vector<std::size_t> &bead_indices,
    const std::function<void(std::size_t, const double *)> &visit) const {

    engine.VisitSelectedPositions(bead_lammps_ids, bead_indices, visit);
}

/** @file ecm.cpp
 * @brief Parameter loading, network construction, and coordination of engine/model operations.
 */
#include "ecm.hpp"
#include <map>
#include <tuple>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <map>
#include <limits>
#include <set>
#include <sstream>
#include <fstream>
#include <iomanip>
#include <random>
#include <stdexcept>
#include <vector>



namespace {

/**
 * @brief Remove leading and trailing whitespace from a parameter token.
 * @param s Text containing a parameter name or value.
 * @return Trimmed text, or an empty string when the input contains only whitespace.
 */
std::string trim(const std::string &s) {
    const auto first = s.find_first_not_of(" \t\r\n");
    if (first == std::string::npos)
        return "";

    const auto last = s.find_last_not_of(" \t\r\n");

    return s.substr(first, last - first + 1);
}

}

/**
 * @brief Load indexed fiber materials and global geometry, crosslink, and Brownian settings.
 * @param path Readable key = value parameter file.
 * @return No value.
 * @note Crosslink settings are required; missing keys throw before geometry generation.
 * @note Validates required geometry and all seven fields per type before allocating topology.
 */
void ECM::load_ecm_parameters(const std::string &path) {
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("Cannot open " + path);

    // Keep indexed type fields together and track required global keys.
    std::map<int, std::map<std::string, std::string>> fiberRaw;
    std::set<std::string> providedKeys;
    std::string line;
    bool inCrosslinks = false;
    bool foundCrosslinks = false;
    while (std::getline(in, line)) {
        const auto hash = line.find('#');
        if (hash != std::string::npos) line = line.substr(0, hash);
        line = trim(line);
        if (line.empty()) continue;
        if (line == "[crosslinks]") {
            if (inCrosslinks || foundCrosslinks) throw std::invalid_argument("Duplicate [crosslinks] table");
            inCrosslinks = foundCrosslinks = true;
            continue;
        }
        if (line == "[/crosslinks]") {
            if (!inCrosslinks) throw std::invalid_argument("Unexpected [/crosslinks]");
            inCrosslinks = false;
            continue;
        }
        if (inCrosslinks) {
            CrosslinkParameters pair{};
            std::istringstream row(line);
            std::string extra;
            if (!(row >> pair.material_a >> pair.material_b >> pair.initial_density >>
                  pair.stiffness >> pair.max_distance >> pair.rest_length_step) || row >> extra)
                throw std::invalid_argument("Expected crosslink row: material_a material_b initial_density stiffness max_distance rest_length_step");
            --pair.material_a;
            --pair.material_b;
            if (pair.material_a > pair.material_b) std::swap(pair.material_a, pair.material_b);
            params.crosslink_parameters.push_back(pair);
            continue;
        }
        const auto eq = line.find('=');
        if (eq == std::string::npos) throw std::invalid_argument("Expected key = value or table row: " + line);
        const std::string key = trim(line.substr(0, eq));
        const std::string value = trim(line.substr(eq + 1));
        providedKeys.insert(key);

        // Accept exactly the seven approved fields for each positive fiberN index.
        if (key.rfind("fiber", 0) == 0) {
            const auto underscore = key.find('_', 5);
            const std::string indexText = key.substr(5, underscore == std::string::npos ? underscore : underscore - 5);
            if (underscore == std::string::npos || indexText.empty() ||
                !std::all_of(indexText.begin(), indexText.end(),
                    [](unsigned char c) { return std::isdigit(c); }))
                throw std::invalid_argument("Expected indexed fiberN_parameter, got: " + key);
            const int index = std::stoi(indexText);
            if (index < 1 || indexText != std::to_string(index))
                throw std::invalid_argument("Fiber indices must be positive canonical integers: " + key);
            const std::string field = key.substr(underscore + 1);
            const std::set<std::string> allowed{
                "count", "length", "beads_per_fiber", "stretching_stiffness",
                "stretching_rest_length", "bending_stiffness", "bending_rest_angle"
            };
            if (allowed.count(field) == 0)
                throw std::invalid_argument("Unknown fiber parameter: " + key);
            if (!fiberRaw[index].emplace(field, value).second)
                throw std::invalid_argument("Duplicate fiber parameter: " + key);
        }
        else if (key == "sizex") params.sizex = std::stoi(value);
        else if (key == "sizey") params.sizey = std::stoi(value);
        else if (key == "sizez") params.sizez = std::stoi(value);
        else if (key == "seed") params.seed = std::stoul(value);
        else if (key == "data_file") params.data_file = value;
        else if (key == "crosslink_formation_rate_constant") params.crosslink_formation_rate_constant = std::stod(value);
        else if (key == "md_timestep") params.md_timestep = std::stod(value);
        else if (key == "md_thermal_energy") params.md_thermal_energy = std::stod(value);
        else if (key == "md_drag_coefficient") params.md_drag_coefficient = std::stod(value);
        else if (key == "boundary_fix_all") params.boundary_fix_all = std::stoi(value) != 0;
        else if (key == "boundary_fix_bottom") params.boundary_fix_bottom = std::stoi(value) != 0;
        else if (key == "boundary_fix_top") params.boundary_fix_top = std::stoi(value) != 0;
        else if (key == "crosslink_max_per_bead") params.crosslink_max_per_bead = std::stoi(value);
        else if (key == "crosslink_bin_size") (void)std::stod(value); // Legacy input, unused.
        else throw std::invalid_argument("Unknown parameter: " + key);
    }

    if (inCrosslinks || !foundCrosslinks)
        throw std::invalid_argument("A closed [crosslinks] ... [/crosslinks] table is required (it may be empty)");
    for (const char *key : {"crosslink_max_per_bead", "crosslink_formation_rate_constant"}) {
        if (providedKeys.count(key) == 0)
            throw std::invalid_argument(std::string("Missing required crosslink parameter: ") + key);
    }
    if (params.crosslink_max_per_bead < 0 ||
        !std::isfinite(params.crosslink_formation_rate_constant) || params.crosslink_formation_rate_constant < 0 ||
        !std::isfinite(params.md_timestep) || params.md_timestep <= 0 ||
        !std::isfinite(params.md_thermal_energy) || params.md_thermal_energy < 0 ||
        !std::isfinite(params.md_drag_coefficient) || params.md_drag_coefficient <= 0)
        throw std::invalid_argument("Invalid crosslink cap/rate or Brownian settings");

    // Check geometry before deriving dimensions or allocating any topology.
    for (const char *key : {"sizex", "sizey", "sizez", "seed", "data_file"}) {
        if (providedKeys.count(key) == 0)
            throw std::invalid_argument(std::string("Missing required parameter: ") + key);
    }
    if (params.sizex <= 0 || params.sizey <= 0 || params.sizez <= 0 || params.data_file.empty())
        throw std::invalid_argument("Domain sizes and data_file must be nonempty and positive");
    if (fiberRaw.empty())
        throw std::invalid_argument("Define at least one complete fiber1_* type");

    const std::array<const char *, 7> requiredFiberFields{
        "count", "length", "beads_per_fiber", "stretching_stiffness",
        "stretching_rest_length", "bending_stiffness", "bending_rest_angle"
    };
    params.fiber_count = 0;
    double longestFiber = 0.0;
    long long totalBeads = 0;
    long long totalBonds = 0;
    long long totalAngles = 0;
    for (const auto &entry : fiberRaw) {
        const int index = entry.first;
        const auto &raw = entry.second;
        if (index != static_cast<int>(params.fiber_type_parameters.size() + 1))
            throw std::invalid_argument("Fiber type indices must be contiguous from fiber1");
        for (const char *field : requiredFiberFields) {
            if (raw.count(field) == 0)
                throw std::invalid_argument("Missing required parameter: fiber" + std::to_string(index) + "_" + field);
        }

        // Parse integer counts strictly; validate all seven material properties.
        /**
         * @brief Parse one integer-valued field of the current fiber type.
         * @param field Name of a required count field.
         * @return Integer value; throws when trailing characters remain.
         */
        const auto integer = [&](const char *field) {
            std::size_t consumed = 0;
            const int result = std::stoi(raw.at(field), &consumed);
            if (consumed != raw.at(field).size())
                throw std::invalid_argument("Fiber count and beads_per_fiber must be integers");
            return result;
        };
        FiberTypeParameters type{
            integer("count"), std::stod(raw.at("length")), integer("beads_per_fiber"),
            std::stod(raw.at("stretching_stiffness")), std::stod(raw.at("stretching_rest_length")),
            std::stod(raw.at("bending_stiffness")), std::stod(raw.at("bending_rest_angle"))
        };
        if (type.count < 0 || type.beads_per_fiber < 2 ||
            !std::isfinite(type.length) || type.length <= 0 ||
            !std::isfinite(type.stretching_stiffness) || type.stretching_stiffness < 0 ||
            !std::isfinite(type.stretching_rest_length) || type.stretching_rest_length <= 0 ||
            !std::isfinite(type.bending_stiffness) || type.bending_stiffness < 0 ||
            !std::isfinite(type.bending_rest_angle) || type.bending_rest_angle <= 0 || type.bending_rest_angle > 180)
            throw std::invalid_argument("Invalid geometry or mechanics for fiber" + std::to_string(index));

        totalBeads += static_cast<long long>(type.count) * type.beads_per_fiber;
        totalBonds += static_cast<long long>(type.count) * (type.beads_per_fiber - 1);
        totalAngles += static_cast<long long>(type.count) * (type.beads_per_fiber - 2);
        if (totalBeads > std::numeric_limits<int>::max() ||
            totalBonds > std::numeric_limits<int>::max() || totalAngles > std::numeric_limits<int>::max())
            throw std::invalid_argument("Fiber topology exceeds supported integer IDs");
        params.fiber_count += type.count;
        longestFiber = std::max(longestFiber, type.length);
        params.fiber_type_parameters.push_back(type);
    }
    if (params.fiber_count == 0)
        throw std::invalid_argument("At least one fiber must be requested");

    // Validate material-pair rows before registering any LAMMPS interaction types.
    std::set<std::array<int, 2>> enabledPairs;
    long long registrySize = params.fiber_type_parameters.size();
    for (const auto &pair : params.crosslink_parameters) {
        if (pair.material_a < 0 || pair.material_b >= static_cast<int>(params.fiber_type_parameters.size()) ||
            !std::isfinite(pair.initial_density) || pair.initial_density < 0 ||
            !std::isfinite(pair.stiffness) || pair.stiffness < 0 ||
            !std::isfinite(pair.max_distance) || pair.max_distance <= 0 ||
            !std::isfinite(pair.max_distance * pair.max_distance) || pair.max_distance * pair.max_distance == 0 ||
            !std::isfinite(pair.rest_length_step) || pair.rest_length_step <= 0 ||
            pair.rest_length_step > pair.max_distance)
            throw std::invalid_argument("Invalid crosslink material pair, density, stiffness, cutoff, or spacing");
        if (!enabledPairs.insert({pair.material_a, pair.material_b}).second)
            throw std::invalid_argument("Duplicate unordered crosslink material pair");
        registrySize += crosslink_bin_count(pair);
        if (registrySize > std::numeric_limits<int>::max())
            throw std::invalid_argument("Too many LAMMPS bond types");
    }

    // Extend by the longest contour length so every generated fiber fits initially.
    params.edge_extension = std::ceil(longestFiber);
    /**
     * @brief Add boundary strips to one interior dimension with an integer-range check.
     * @param interior Positive interior length in grid cells.
     * @return Extended length in grid cells.
     */
    const auto extended = [&](int interior) {
        const double length = interior + 2.0 * params.edge_extension;
        if (length > std::numeric_limits<int>::max())
            throw std::invalid_argument("Extended domain exceeds supported grid dimensions");
        return static_cast<int>(length);
    };
    params.sizex_extended = extended(params.sizex);
    params.sizey_extended = extended(params.sizey);
    params.sizez_extended = params.sizez == 1 ? 1 : extended(params.sizez);
    params.mass = 1.0;
    box = {static_cast<double>(params.sizex_extended),
           static_cast<double>(params.sizey_extended),
           static_cast<double>(params.sizez_extended)};
}

/**
 * @brief Decide whether a generated bead is fixed by the boundary policy.
 * @param pos Coordinate in the extended box.
 * @return True for a configured frozen strip, otherwise false.
 * @note When boundary_fix_all is false, only enabled top/bottom strips are tested.
 */
bool ECM::bead_is_in_edge(const Vec3 &pos) {
    const double x_min = 0.0;
    const double y_min = 0.0;
    const double z_min = 0.0;
    const double x_max = params.sizex;
    const double y_max = params.sizey;
    const double z_max = params.sizez;

    // Apply individual top/bottom flags or the full exterior-strip policy.
    if (!params.boundary_fix_all)
        return (params.boundary_fix_bottom && pos.y < y_min) ||
               (params.boundary_fix_top && pos.y > y_max);

    if (params.sizez != 1.0)
        return pos.x < x_min || pos.x > x_max ||
               pos.y < y_min || pos.y > y_max ||
               pos.z < z_min || pos.z > z_max;
    else
        return pos.x < x_min || pos.x > x_max ||
               pos.y < y_min || pos.y > y_max;
}

/**
 * @brief Sample fibers in a two-dimensional simulation space.
 * @return Vector of bead positions of the fiber.
 */
std::vector<Vec3> ECM::sample_fiber2D(const FiberTypeParameters &type, std::mt19937 &rng) {
    // Prepare the independent geometry distributions
    std::uniform_real_distribution<double> x_dist(0.0, params.sizex);
    std::uniform_real_distribution<double> y_dist(0.0, params.sizey);
    std::uniform_real_distribution<double> angle_dist(0.0, 2.0 * M_PI);
    
    // Bead spacing
    const double spacing = type.length / (type.beads_per_fiber - 1);
    
    // Draw random starting point and direction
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

/**
 * @brief Generate fibers in a three-dimensional space with optional forbidden volume implementation.
 * @param type gives the parameters of the requested fiber.
 * @param rng forwards the random sampler.
 * @return Bead positons of the fibers.
 * @note Does not take into consideration that excluded volume means increased overall density of fibers.
 */
using ExcludedVolume = std::vector<std::vector<std::vector<bool>>>;
std::vector<Vec3> ECM::sample_fiber3D(const FiberTypeParameters &type, std::mt19937 &rng, const ExcludedVolume *excluded_volume) {
    const auto is_excluded = [excluded_volume](int x, int y, int z) {
        return excluded_volume != nullptr && (*excluded_volume)[x][y][z];
    };
    
    // Prepare the independent geometry distributions
    std::uniform_real_distribution<double> x_dist(0.0, params.sizex);
    std::uniform_real_distribution<double> y_dist(0.0, params.sizey);
    std::uniform_real_distribution<double> z_dist(0.0, params.sizez);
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

/**
 * @brief Generate initial bead arrays, stretching bonds, and bending triplets.
 * @return No value.
 * @note C++ bead/fiber indices are zero-based; bead_lammps_ids contains stable one-based engine IDs.
 */
void ECM::build_ecm() {
    // Prepare independent geometry distributions for the selected dimension.
    std::mt19937 rng(params.seed);

    // Reserve parallel arrays whose entries share zero-based bead indices.
    std::size_t totalBeads = 0;
    for (const auto &type : params.fiber_type_parameters)
        totalBeads += static_cast<std::size_t>(type.count) * type.beads_per_fiber;
    bead_lammps_ids.reserve(totalBeads);
    initial_bead_positions.reserve(totalBeads);
    bead_fiber_indices.reserve(totalBeads);
    fiber_type_indices.reserve(params.fiber_count);
    bead_is_frozen.reserve(totalBeads);
    bead_is_adhesion.reserve(totalBeads);

    int fiber = 0;
    for (std::size_t typeIndex = 0; typeIndex < params.fiber_type_parameters.size(); ++typeIndex) {
        const auto &type = params.fiber_type_parameters[typeIndex];
        
        // Sample a fiber origin and orientation, then place equally spaced beads.
        for (int f = 0; f < type.count; ++f, ++fiber) {
            fiber_type_indices.push_back(static_cast<int>(typeIndex));
            
            std::vector<Vec3> fiber_bead_positions;
            if (params.sizez != 1.0) {
                fiber_bead_positions = sample_fiber3D(type, rng);
            }
            else {
                fiber_bead_positions = sample_fiber2D(type, rng);
            }

            const int base = static_cast<int>(initial_bead_positions.size());
            // Append initial coordinates, fiber membership, and frozen/mobile classification.
            for (int b = 0; b < type.beads_per_fiber; b++) {
                bead_lammps_ids.push_back(base + b + 1);
                initial_bead_positions.push_back(fiber_bead_positions[b]);
                bead_fiber_indices.push_back(fiber);
                bead_is_frozen.push_back(bead_is_in_edge(fiber_bead_positions[b]));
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

/**
 * @brief Load parameters, build initial topology, and open the LAMMPS simulation.
 * @param params_file Path to indexed fiber settings, shared settings, and a crosslink pair table.
 * @note Overwrites params.data_file; construction throws on loading, sampling, or setup failure.
 */
ECM::ECM(const std::string &params_file) {
    // All physical settings remain in params; model and engine borrow them as needed.
    load_ecm_parameters(params_file);
    crosslink_model = std::make_unique<CrosslinkModel>(params.seed);
    adhesion_model = std::make_unique<AdhesionModel>(params.seed);
    build_ecm();
    bead_index_by_id.reserve(bead_lammps_ids.size());
    for (std::size_t i = 0; i < bead_lammps_ids.size(); ++i)
        bead_index_by_id.emplace(bead_lammps_ids[i], i);
    create_initial_crosslinks();
    if (!engine.initialize(params, network_view()))
        throw std::runtime_error("LAMMPS setup failed");
}

/**
 * @brief Borrow network arrays without copying or transferring ownership.
 * @return Read-only references valid during a synchronous engine/model operation.
 * @note Takes no arguments; the returned view must not outlive this ECM.
 */
ECMNetworkView ECM::network_view() const {
    return {bead_lammps_ids, initial_bead_positions, bead_fiber_indices, fiber_type_indices,
            bead_is_frozen, fiber_stretching_pairs, fiber_bending_triplets,
            crosslinks, crosslink_types, box};
}

/**
 * @brief Register material-pair bins and select each pair's initial density target.
 * @return No value.
 * @note Uses params and initial coordinates; types are needed even when initial density is zero.
 */
void ECM::create_initial_crosslinks() {
    // Registry entries reference pair/bin identities; coefficients are never duplicated.
    for (std::size_t pair = 0; pair < params.crosslink_parameters.size(); ++pair)
        for (int bin = 0; bin < crosslink_bin_count(params.crosslink_parameters[pair]); ++bin)
            crosslink_types.push_back({static_cast<int>(pair), bin});
    crosslinks = crosslink_model->select_initial_crosslinks(params, network_view());
}

/**
 * @brief Configure mechanics, optionally settle with Brownian dynamics, then minimize.
 * @param brownian Whether to enable Brownian integration before settling and for later MD.
 * @param settling_steps Number of settling steps when Brownian dynamics is enabled.
 * @return No value; writes the existing relaxed_fibers.lammpstrj reference.
 * @note Call once after construction; false preserves the minimization-only workflow.
 */
void ECM::prepare_simulation(bool brownian, int settling_steps) {
    engine.configure_mechanics(params, crosslink_types);
    if (brownian) {
        engine.configure_brownian(params);
        engine.run_steps(settling_steps);
    }
    engine.minimize();
    engine.write_relaxed_reference("relaxed_fibers.lammpstrj");
}

/**
 * @brief Advance the owned simulation while retaining its configured integrator and RNG state.
 * @param steps Number of MD steps.
 * @return No value; production scheduling remains the caller's responsibility.
 */
void ECM::run_steps(int steps) {
    engine.run_steps(steps);
}

/**
 * @brief Start production timestep numbering at zero.
 * @return No value; takes no arguments and does not reseed either random stream.
 */
void ECM::reset_timestep() {
    engine.reset_timestep();
}

/**
 * @brief Save current positions and topology through the engine adapter.
 * @param path Output LAMMPS data-file path.
 * @return No value; coefficients are omitted as before.
 */
void ECM::write_snapshot(const std::string &path) {
    engine.write_snapshot(path);
}

/**
 * @brief Query the current live bead count.
 * @return Atom count from the owned engine; takes no arguments.
 */
double ECM::bead_count() const {
    return engine.atom_count();
}

/**
 * @brief Insert a prepared crosslink into LAMMPS and append its C++ record.
 * @param crosslink Validated C++ bead indices and a registered material-pair/bin type.
 * @return No value.
 * @note Call between completed run/minimize commands; this primitive does not validate endpoints.
 * @note Storage is reserved before insertion; LAMMPS failures propagate.
 */
void ECM::create_crosslink(Crosslink crosslink) {
    create_crosslinks({crosslink});
}

/**
 * @brief Commit an accepted batch and append records after each successful engine insertion.
 * @param accepted Crosslinks in selection order.
 * @return No value; successful earlier insertions remain if a later command fails.
 */
void ECM::create_crosslinks(const std::vector<Crosslink> &accepted) {
    if (accepted.empty()) return;
    crosslinks.reserve(crosslinks.size() + accepted.size());
    engine.add_bonds(accepted, bead_lammps_ids, params.fiber_type_parameters.size(),
        [this](const Crosslink &bond) { crosslinks.push_back(bond); });
}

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
void ECM::create_PDE_crosslinks(const ConcentrationSampler2D &concentrations,
                               double mdTimePerCycle) {
    create_crosslinks(select_PDE_crosslinks_to_create(concentrations, mdTimePerCycle));
}

/**
 * @brief Attempt concentration-dependent crosslinks in a volumetric network.
 * @param concentrations Finite nonnegative LOX values indexed [x][y][z] over the extended unit-cell grid.
 * @param mdTimePerCycle Elapsed MD time for one coupling cycle.
 * @return No value.
 * @note Uses params.crosslink_formation_rate_constant and the same sampling rules as the 2D overload; the test driver selects the overload from sizez.
 */
void ECM::create_PDE_crosslinks(const std::vector<std::vector<std::vector<double>>> &concentrations,
                               double mdTimePerCycle) {
    create_crosslinks(select_PDE_crosslinks_to_create(concentrations, mdTimePerCycle));
}

std::vector<Crosslink> ECM::select_PDE_crosslinks_to_create(
    const ConcentrationSampler2D &concentrations, double mdTimePerCycle) {
    return crosslink_model->select_PDE_crosslinks(
        concentrations, mdTimePerCycle, params, network_view(),
        [this](std::vector<Vec3> &positions) {
            engine.read_positions(bead_lammps_ids, positions, true);
        });
}

std::vector<Crosslink> ECM::select_PDE_crosslinks_to_create(
    const std::vector<std::vector<std::vector<double>>> &concentrations, double mdTimePerCycle) {
    return crosslink_model->select_PDE_crosslinks(
        concentrations, mdTimePerCycle, params, network_view(),
        [this](std::vector<Vec3> &positions) {
            engine.read_positions(bead_lammps_ids, positions, false);
        });
}

std::vector<Crosslink> ECM::select_PDE_crosslinks_to_delete(
    const ConcentrationSampler2D &concentrations, double mdTimePerCycle) {
    return crosslink_model->select_PDE_crosslinks_to_delete(
        concentrations, mdTimePerCycle, params, network_view(),
        [this](std::vector<Vec3> &positions) {
            engine.read_positions(bead_lammps_ids, positions, true);
        });
}

std::vector<Crosslink> ECM::select_PDE_crosslinks_to_delete(
    const std::vector<std::vector<std::vector<double>>> &concentrations, double mdTimePerCycle) {
    return crosslink_model->select_PDE_crosslinks_to_delete(
        concentrations, mdTimePerCycle, params, network_view(),
        [this](std::vector<Vec3> &positions) {
            engine.read_positions(bead_lammps_ids, positions, false);
        });
}

void ECM::delete_PDE_crosslinks(const ConcentrationSampler2D &concentrations, double mdTimePerCycle) {
    
    delete_crosslinks(select_PDE_crosslinks_to_delete(concentrations, mdTimePerCycle));
}

void ECM::delete_PDE_crosslinks(const std::vector<std::vector<std::vector<double>>> &concentrations, double mdTimePerCycle) {
    
    delete_crosslinks(select_PDE_crosslinks_to_delete(concentrations, mdTimePerCycle));
}

/**
 * @brief Remove selected crosslinks from LAMMPS and the ECM records.
 * @param selected Unique crosslink records copied from the current network.
 * @return No value; successful earlier removals remain if a later one fails.
 * @note Call only between completed simulation commands.
 */
void ECM::delete_crosslinks(const std::vector<Crosslink> &selected) {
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
    
    engine.remove_bonds(to_remove, bead_lammps_ids, params.fiber_type_parameters.size(),
        [this](const Crosslink &removed) {
            // Find the matching endpoints and reigstered crosslink type.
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
        // The engine has removed this bond succesfully.
        crosslinks.erase(match);
    });
}

std::vector<std::size_t> ECM::select_adhesion_candidates(const std::function<bool(int, int)> &in_adhesion_zone, std::size_t requested) {
    
    return adhesion_model->select_candidates(engine, bead_lammps_ids, bead_is_frozen, bead_is_adhesion, in_adhesion_zone, requested);
}

void ECM::make_adhesions(const std::vector<std::size_t> &bead_indices) {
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
    
    engine.add_adhesion_beads(atom_ids);
    
    for (std::size_t bead_index : bead_indices) {
        bead_is_adhesion[bead_index] = true;
    }
}

std::size_t ECM::create_adhesions(const std::function<bool(int, int)> &in_adhesion_zone, std::size_t requested) {
    
    auto selected = select_adhesion_candidates(in_adhesion_zone, requested);
    make_adhesions(selected);
    return selected.size();
}

void ECM::move_adhesions(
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

    engine.move_adhesion_beads(atom_ids, new_positions);
}

void ECM::release_adhesions(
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

    engine.remove_adhesion_beads(atom_ids);

    for (std::size_t bead_index : bead_indices)
        bead_is_adhesion[bead_index] = false;
}

std::size_t ECM::bead_index_from_id(int atom_id) const {
    return bead_index_by_id.at(atom_id);
}

void ECM::visit_selected_bead_positions(
    const std::vector<std::size_t> &bead_indices,
    const std::function<void(std::size_t, const double *)> &visit) const {

    engine.visit_selected_positions(bead_lammps_ids, bead_indices, visit);
}

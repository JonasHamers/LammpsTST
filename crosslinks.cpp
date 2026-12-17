/** @file crosslinks.cpp
 * @brief Engine-independent quantization, weighted initialization, and PDE crosslink selection.
 */
#include "crosslinks.hpp"
#include "ecm_types.hpp"
#include <set>
#include <unordered_map>
#include <unordered_set>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <random>
#include <stdexcept>
#include <string>

/**
 * @brief Count the positive quantized lengths not exceeding a pair cutoff.
 * @param parameters Validated material-pair settings.
 * @return Number of available bins; throws for an unsupported table size or precision.
 */
int crosslink_bin_count(const CrosslinkParameters &parameters) {
    // Tolerance retains a mathematically integral ratio despite binary rounding.
    const double ratio = parameters.max_distance / parameters.rest_length_step;
    const double count = std::floor(ratio + 1e-12);
    if (!std::isfinite(count) || count < 1 || count > std::numeric_limits<int>::max() ||
        crosslink_rest_length(parameters, 0) <= 0)
        throw std::invalid_argument("Unsupported crosslink rest-length table size or precision");
    return static_cast<int>(count);
}

/**
 * @brief Calculate an equilibrium length from its authoritative spacing.
 * @param parameters Validated material-pair settings.
 * @param bin Zero-based valid rest-length bin.
 * @return Equilibrium length rounded to nine decimal places.
 */
double crosslink_rest_length(const CrosslinkParameters &parameters, int bin) {
    return std::round((bin + 1.0) * parameters.rest_length_step * 1e9) / 1e9;
}

/**
 * @brief Find an enabled unordered material pair.
 * @param parameters Material-pair table.
 * @param material_a First zero-based fiber type.
 * @param material_b Second zero-based fiber type.
 * @return Table index, or -1 when the pair is disabled.
 */
int find_crosslink_parameters(const std::vector<CrosslinkParameters> &parameters, int material_a, int material_b) {
    if (material_a > material_b) std::swap(material_a, material_b);
    for (std::size_t i = 0; i < parameters.size(); ++i)
        if (parameters[i].material_a == material_a && parameters[i].material_b == material_b)
            return static_cast<int>(i);
    return -1;
}

/**
 * @brief Select the closest available quantized length for a material pair.
 * @param parameters Authoritative pair settings.
 * @param types Shared registry, ordered by pair and increasing rest-length bin.
 * @param parameter_index Enabled pair's table index.
 * @param distance Separation at formation.
 * @return Registry index; midpoint ties choose the larger rest length.
 */
int quantized_crosslink_type(const std::vector<CrosslinkParameters> &parameters,
                            const std::vector<CrosslinkType> &types,
                            int parameter_index, double distance) {
    const auto &p = parameters.at(parameter_index);
    const int count = crosslink_bin_count(p);
    const double rounded = std::round(distance / p.rest_length_step);
    const int bin = static_cast<int>(std::clamp(rounded, 1.0, static_cast<double>(count))) - 1;
    // The registry holds references only; no stiffness or rest-length copies are required.
    for (std::size_t i = 0; i < types.size(); ++i)
        if (types[i].parameter_index == parameter_index && types[i].rest_length_bin == bin)
            return static_cast<int>(i);
    throw std::runtime_error("Missing material-pair crosslink type");
}

/**
 * @brief Borrow the settings and type registry for one initialization.
 * @param parameters Authoritative pair settings, which must outlive the distributor.
 * @param types Shared type registry, which must outlive the distributor.
 * @param max_per_bead Total endpoint cap across all material pairs.
 * @param seed Seed restarted for each selection.
 */
CrosslinkDensityDistributor::CrosslinkDensityDistributor(
    const std::vector<CrosslinkParameters> &parameters,
    const std::vector<CrosslinkType> &types, int max_per_bead, unsigned seed)
    : parameters_(parameters), types_(types), max_per_bead_(max_per_bead), seed_(seed) {}

/**
 * @brief Select every pair's rounded density target using exponential random keys.
 * @param positions Initial coordinates indexed by bead index.
 * @param materials Zero-based fiber type for each bead; same length as positions.
 * @return Crosslinks meeting all targets, or throws if greedy selection cannot meet them.
 * @note Same-fiber and already fiber-bonded pairs remain eligible, preserving initialization rules.
 * @note A global weighted ordering avoids processing material pairs in table-row priority order.
 */
std::vector<Crosslink> CrosslinkDensityDistributor::select_bonds(
    const std::vector<Vec3> &positions, const std::vector<int> &materials) const {
    if (positions.size() != materials.size())
        throw std::invalid_argument("Bead coordinates and material membership differ in size");

    // Count each material once, then calculate independent requested targets.
    std::map<int, std::size_t> counts;
    for (int material : materials) ++counts[material];
    std::vector<int> remaining;
    bool anyTarget = false;
    for (const auto &p : parameters_) {
        const auto beads = counts[p.material_a] + (p.material_a == p.material_b ? 0 : counts[p.material_b]);
        const double target = p.initial_density * beads;
        if (!std::isfinite(target) || target > std::numeric_limits<int>::max())
            throw std::invalid_argument("Initial crosslink target exceeds supported counts");
        remaining.push_back(static_cast<int>(std::llround(target)));
        anyTarget = anyTarget || remaining.back() != 0;
    }
    if (!anyTarget) return {};

    struct Candidate {
        int a, b, pair;
        double distance, key;
    };
    std::vector<Candidate> candidates;
    std::mt19937 rng(seed_);
    std::uniform_real_distribution<double> uniform(0.0, 1.0);

    // Enumerate only enabled material pairs with nonzero targets and within their own cutoffs.
    for (std::size_t a = 0; a < positions.size(); ++a) {
        for (std::size_t b = a + 1; b < positions.size(); ++b) {
            const int pair = find_crosslink_parameters(parameters_, materials[a], materials[b]);
            if (pair < 0 || remaining[pair] == 0) continue;
            const auto &p = parameters_[pair];
            const double dx = positions[a].x - positions[b].x;
            const double dy = positions[a].y - positions[b].y;
            const double dz = positions[a].z - positions[b].z;
            const double squared = dx * dx + dy * dy + dz * dz;
            if (squared > p.max_distance * p.max_distance) continue;
            const double distance = std::sqrt(squared);
            const double weight = (2.0 / p.max_distance) * std::max(0.0, 1.0 - distance / p.max_distance);
            const double u = uniform(rng);
            const double key = weight > 0 && u > 0 ? -std::log(u) / weight
                                                   : std::numeric_limits<double>::infinity();
            candidates.push_back({static_cast<int>(a), static_cast<int>(b), pair, distance, key});
        }
    }
    std::sort(candidates.begin(), candidates.end(),
              [](const Candidate &a, const Candidate &b) { return a.key < b.key; });

    // A common degree count enforces the cap across all pair-specific quotas.
    std::vector<int> degree(positions.size(), 0);
    std::vector<Crosslink> selected;
    for (const auto &c : candidates) {
        if (remaining[c.pair] == 0 || degree[c.a] >= max_per_bead_ || degree[c.b] >= max_per_bead_) continue;
        selected.push_back({c.a, c.b, quantized_crosslink_type(parameters_, types_, c.pair, c.distance)});
        ++degree[c.a];
        ++degree[c.b];
        --remaining[c.pair];
    }
    for (std::size_t i = 0; i < remaining.size(); ++i) {
        if (remaining[i] == 0) continue;
        const auto &p = parameters_[i];
        throw std::runtime_error("Cannot attain initial crosslink density for materials " +
            std::to_string(p.material_a + 1) + "-" + std::to_string(p.material_b + 1) +
            ": " + std::to_string(remaining[i]) +
            " bonds missing after candidate/degree filtering; lower density or increase cutoff/cap");
    }
    return selected;
}

/**
 * @brief Adapt the network membership to the existing weighted initial sampler.
 * @param par Authoritative settings.
 * @param network Borrowed initial geometry and topology.
 * @return Requested initial crosslinks without changing the network.
 */
std::vector<Crosslink> CrosslinkModel::select_initial_crosslinks(
    const SimulationParameters &par, const ECMNetworkView &network) const {
    std::vector<int> materials;
    materials.reserve(network.bead_lammps_ids.size());
    for (std::size_t bead = 0; bead < network.bead_lammps_ids.size(); ++bead)
        materials.push_back(network.bead_fiber_type(static_cast<int>(bead)));
    CrosslinkDensityDistributor distributor(par.ecm.crosslink_parameters, network.crosslink_types,
                                            par.ecm.crosslink_max_per_bead, par.ecm.seed);
    return distributor.select_bonds(network.initial_bead_positions, materials);
}

/**
 * @brief Validate a 2D LOX field and attempt stochastic crosslink formation.
 * @param concentrations Finite nonnegative values indexed [x][y] over the extended unit-cell grid.
 * @param mdTimePerCycle MD duration represented by one coupling cycle.
 * @return Accepted crosslinks in the original sampling order; no network modifications.
 * @param par Authoritative settings.
 * @param network Borrowed network records.
 * @param read_positions Callback supplying current positions after validation.
 * @note Invalid fields throw before sampling or reading positions.
 */
std::vector<Crosslink> CrosslinkModel::select_PDE_crosslinks(
    const ConcentrationSampler2D &concentrations,
    double mdTimePerCycle,
    const SimulationParameters &par,
    const ECMNetworkView &network,
    const PositionReader &read_positions) {

    if (par.domain.sizez != 1 ||
        network.geometry.sizex_extended <= 0 ||
        network.geometry.sizey_extended <= 0 ||
        !concentrations) {
        throw std::invalid_argument("A valid 2D concentration sampler is required");
    }

    const int extension = static_cast<int>(network.geometry.edge_extension);

    // The common sampler supplies extended-array indices. Convert them to
    // physical grid coordinates before asking the caller for a concentration.
    const auto sample = [&](int x, int y, int) {
        const double value = concentrations(x - extension, y - extension);
        if (!std::isfinite(value) || value < 0.0) {
            throw std::invalid_argument(
                "Sampled PDE concentrations must be finite and nonnegative");
        }
        return value;
    };

    return sample_pde_crosslinks(sample, mdTimePerCycle, par, network, read_positions);
}

/**
 * @brief Validate a 3D LOX field and attempt stochastic crosslink formation.
 * @param concentrations Finite nonnegative values indexed [x][y][z] over the extended unit-cell grid.
 * @param mdTimePerCycle MD duration represented by one coupling cycle.
 * @return Accepted crosslinks in the original sampling order; no network modifications.
 * @param par Authoritative settings.
 * @param network Borrowed network records.
 * @param read_positions Callback supplying current positions after validation.
 * @note Requires volumetric geometry; invalid fields throw before sampling.
 */
std::vector<Crosslink> CrosslinkModel::select_PDE_crosslinks(
    const std::vector<std::vector<std::vector<double>>> &concentrations, double mdTimePerCycle,
    const SimulationParameters &par, const ECMNetworkView &network, const PositionReader &read_positions) {

    // Check volumetric geometry and all three field extents.
    if (par.domain.sizez <= 1 || network.geometry.sizex_extended <= 0 || network.geometry.sizey_extended <= 0 || network.geometry.sizez_extended <= 0 || concentrations.size() != static_cast<std::size_t>(network.geometry.sizex_extended)) {
        throw std::invalid_argument("3D PDE field must match the volumetric extended box dimensions");
    }

    // Validate each plane, column, and concentration before sampling.
    for (const auto &plane : concentrations) {
        if (plane.size() != static_cast<std::size_t>(network.geometry.sizey_extended)) {
            throw std::invalid_argument("3D PDE field must have shape [sizex_extended][sizey_extended][sizez_extended]");
        }
        for (const auto &column : plane) {
            if (column.size() != static_cast<std::size_t>(network.geometry.sizez_extended)) {
                throw std::invalid_argument("3D PDE field must have shape [sizex_extended][sizey_extended][sizez_extended]");
            }
            for (double value : column) {
                if (!std::isfinite(value) || value < 0.0) {
                    throw std::invalid_argument("PDE concentrations must be finite and nonnegative");
                }
            }
        }
    }

    return sample_pde_crosslinks([&](int x, int y, int z) { return concentrations[x][y][z]; }, mdTimePerCycle, par, network, read_positions);
}

std::vector<Crosslink> CrosslinkModel::select_PDE_crosslinks_to_delete(
    const ConcentrationSampler2D &concentrations,
    double mdTimePerCycle,
    const SimulationParameters &par,
    const ECMNetworkView &network,
    const PositionReader &read_positions) {
    
    if (!std::isfinite(mdTimePerCycle) || mdTimePerCycle < 0.0) {
        throw std::invalid_argument("MD time per cycle must be finite and nonnegative");
    }
    
    if (par.domain.sizez != 1 ||
           network.geometry.sizex_extended <= 0 ||
           network.geometry.sizey_extended <= 0 ||
           !concentrations) {
           throw std::invalid_argument("A valid 2D concentration sampler is required");
    }

    std::vector<Vec3> positions;
    read_positions(positions);

    std::vector<Crosslink> selected;
    std::uniform_real_distribution<double> uniform(0.0, 1.0);

    for (const Crosslink &crosslink : network.crosslinks) {
        const Vec3 &pos_a = positions.at(crosslink.bead_a);
        const Vec3 &pos_b = positions.at(crosslink.bead_b);
        
        if (!std::isfinite(pos_a.x) || !std::isfinite(pos_a.y) ||
            !std::isfinite(pos_a.z) || !std::isfinite(pos_b.x) ||
            !std::isfinite(pos_b.y) || !std::isfinite(pos_b.z)) {
            throw std::runtime_error("Nonfinite live bead position");
        }
        
        const double midpoint_x = pos_a.x / 2.0 + pos_b.x / 2.0;
        const double midpoint_y = pos_a.y / 2.0 + pos_b.y / 2.0;

        const double field_x = midpoint_x + network.geometry.edge_extension;
        const double field_y = midpoint_y + network.geometry.edge_extension;

        if (field_x < 0.0 || field_x >= network.geometry.sizex_extended ||
            field_y < 0.0 || field_y >= network.geometry.sizey_extended) {
            continue;
        }

        const int x = static_cast<int>(std::floor(midpoint_x));
        const int y = static_cast<int>(std::floor(midpoint_y));

        const double dx = pos_a.x - pos_b.x;
        const double dy = pos_a.y - pos_b.y;
        const double r = std::sqrt(dx * dx + dy * dy);
        
        const double mmp = concentrations(x, y);
        if (!std::isfinite(mmp) || mmp < 0.0) {
            throw std::invalid_argument("Sampled PDE concentrations must be finite and nonnegative.");
        }
        
        const CrosslinkType &type = network.crosslink_types.at(crosslink.crosslink_type_index);
        const CrosslinkParameters &pair = par.ecm.crosslink_parameters.at(type.parameter_index);
        const double r0 = crosslink_rest_length(pair, type.rest_length_bin);
        
        const double Xmin = 0.0;
        const double Xmax = 1.0;
        const double epsilon = 0.5 * (std::pow(r - r0, 2) - 1.0);

        double degradation_probability;
        if (epsilon <= 0.028) {
            degradation_probability =
                (Xmin + (Xmax - Xmin) /
                 (1.0 + std::pow(10.0, 200.0 * (epsilon - 0.017))))
                * mmp * mdTimePerCycle;
        } else {
            degradation_probability =
                (Xmin + (Xmax - Xmin) /
                 (1.0 + std::pow(10.0, 200.0 * (0.039 - epsilon))))
                * mmp * mdTimePerCycle;
        }
        
        if (uniform(deletionRng) < degradation_probability) {
            selected.push_back(crosslink);
        }
    }

    return selected;
}

std::vector<Crosslink> CrosslinkModel::select_PDE_crosslinks_to_delete(
    const std::vector<std::vector<std::vector<double>>> &concentrations,
    double mdTimePerCycle,
    const SimulationParameters &par,
    const ECMNetworkView &network,
    const PositionReader &read_positions) {
    
    if (!std::isfinite(mdTimePerCycle) || mdTimePerCycle < 0.0) {
        throw std::invalid_argument("MD time per cycle must be finite and nonnegative");
    }
    
    if (par.domain.sizez <= 1 ||
        network.geometry.sizex_extended <= 0 ||
        network.geometry.sizey_extended <= 0 ||
        network.geometry.sizez_extended <= 0 ||
        concentrations.size() != static_cast<std::size_t>(network.geometry.sizex_extended)) {
        throw std::invalid_argument("3D PDE field must match the volumetric extended box dimensions");
    }

    for (const auto &plane : concentrations) {
        if (plane.size() != static_cast<std::size_t>(network.geometry.sizey_extended)) {
            throw std::invalid_argument("3D PDE field must match the extended box dimensions");
        }

        for (const auto &column : plane) {
            if (column.size() != static_cast<std::size_t>(network.geometry.sizez_extended)) {
                throw std::invalid_argument("3D PDE field must match the extended box dimensions");
            }

            for (double value : column) {
                if (!std::isfinite(value) || value < 0.0) {
                    throw std::invalid_argument("PDE concentrations must be finite and nonnegative");
                }
            }
        }
    }
    
    std::vector<Vec3> positions;
    read_positions(positions);

    std::vector<Crosslink> selected;
    std::uniform_real_distribution<double> uniform(0.0, 1.0);

    for (const Crosslink &crosslink : network.crosslinks) {
        const Vec3 &pos_a = positions.at(crosslink.bead_a);
        const Vec3 &pos_b = positions.at(crosslink.bead_b);
        
        if (!std::isfinite(pos_a.x) || !std::isfinite(pos_a.y) ||
            !std::isfinite(pos_a.z) || !std::isfinite(pos_b.x) ||
            !std::isfinite(pos_b.y) || !std::isfinite(pos_b.z)) {
            throw std::runtime_error("Nonfinite live bead position");
        }

        const double midpoint_x = pos_a.x / 2.0 + pos_b.x / 2.0;
        const double midpoint_y = pos_a.y / 2.0 + pos_b.y / 2.0;
        const double midpoint_z = pos_a.z / 2.0 + pos_b.z / 2.0;

        const double field_x = midpoint_x + network.geometry.edge_extension;
        const double field_y = midpoint_y + network.geometry.edge_extension;
        const double field_z = midpoint_z + network.geometry.edge_extension;

        if (field_x < 0.0 || field_x >= network.geometry.sizex_extended ||
            field_y < 0.0 || field_y >= network.geometry.sizey_extended ||
            field_z < 0.0 || field_z >= network.geometry.sizez_extended) {
            continue;
        }

        const int x = static_cast<int>(std::floor(field_x));
        const int y = static_cast<int>(std::floor(field_y));
        const int z = static_cast<int>(std::floor(field_z));

        const double dx = pos_a.x - pos_b.x;
        const double dy = pos_a.y - pos_b.y;
        const double dz = pos_a.z - pos_b.z;
        const double r = std::sqrt(dx * dx + dy * dy + dz * dz);

        const double mmp = concentrations[x][y][z];
        
        const CrosslinkType &type = network.crosslink_types.at(crosslink.crosslink_type_index);
        const CrosslinkParameters &pair = par.ecm.crosslink_parameters.at(type.parameter_index);
        const double r0 = crosslink_rest_length(pair, type.rest_length_bin);
        
        const double Xmin = 0.0;
        const double Xmax = 1.0;
        const double epsilon = 0.5 * (std::pow(r - r0, 2) - 1.0);

        double degradation_probability;
        if (epsilon <= 0.028) {
            degradation_probability =
                (Xmin + (Xmax - Xmin) /
                 (1.0 + std::pow(10.0, 200.0 * (epsilon - 0.017))))
                * mmp * mdTimePerCycle;
        } else {
            degradation_probability =
                (Xmin + (Xmax - Xmin) /
                 (1.0 + std::pow(10.0, 200.0 * (0.039 - epsilon))))
                * mmp * mdTimePerCycle;
        }
        
        if (uniform(deletionRng) < degradation_probability) {
            selected.push_back(crosslink);
        }
    }

    return selected;
}

/**
 * @brief Select live nearby bead pairs without modifying engine or network topology.
 * @param concentration Validated unit-cell LOX accessor taking integer x, y, z indices.
 * @param mdTimePerCycle Elapsed MD time for acceptance probabilities.
 * @param par Authoritative physical settings and global formation rate.
 * @param network Borrowed network topology and membership.
 * @param read_positions Callback supplying a paused snapshot in C++ bead order.
 * @return Accepted crosslinks in the original sampling order; no network modifications.
 * @note Makes floor(in-domain beads / 2) trials; includes frozen beads and permits nonadjacent same-fiber pairs.
 * @note Updates local degree and occupancy caches immediately after accepting each candidate.
 */
std::vector<Crosslink> CrosslinkModel::sample_pde_crosslinks(
    const std::function<double(int, int, int)> &concentration, double mdTimePerCycle,
    const SimulationParameters &par, const ECMNetworkView &network, const PositionReader &read_positions) {
    const double kappaLinking = par.ecm.crosslink_formation_rate_constant;
    const auto &bead_lammps_ids = network.bead_lammps_ids;
    const auto &fiber_stretching_pairs = network.fiber_stretching_pairs;
    const auto &crosslinks = network.crosslinks;
    const auto &crosslink_types = network.crosslink_types;
    // Prepare the distance cutoff and check time/rate/bin-index ranges.
    double radius = 0.0;
    for (const auto &pair : par.ecm.crosslink_parameters) radius = std::max(radius, pair.max_distance);
    if (par.ecm.crosslink_parameters.empty()) return {};
    const bool planar = par.domain.sizez == 1;
    const int largestDimension = std::max({network.geometry.sizex_extended, network.geometry.sizey_extended, network.geometry.sizez_extended});

    if (!std::isfinite(mdTimePerCycle) || mdTimePerCycle < 0.0 ||
        !std::isfinite(kappaLinking) || kappaLinking < 0.0 ||
        !std::isfinite(radius) || radius <= 0.0 ||
        !std::isfinite(radius * radius) || radius * radius == 0.0 ||
        largestDimension / radius >= std::numeric_limits<int>::max() - 1.0) {
        throw std::invalid_argument("Invalid PDE crosslink time, rate, or cutoff");
    }

    if (mdTimePerCycle == 0.0 || kappaLinking == 0.0 || par.ecm.crosslink_max_per_bead <= 0 || bead_lammps_ids.size() < 2) return {};
    if (bead_lammps_ids.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::runtime_error("Too many beads for PDE sampling");

    read_positions(live_positions);
    // Bin in-domain beads and cache their field values using floor(position).
    using Cell = std::array<int, 3>;
    struct Bead {
        int bead_index;
        Vec3 position;
        Cell cell;
        double pde;
    };

    std::vector<Bead> boxBeads;
    /** @brief Hash a full cell coordinate; equality still compares all three coordinates. */
    struct CellHash {
        /**
         * @brief Combine the three coordinates into a spatial-bin lookup hash.
         * @param cell Integer bin coordinates, including negative neighboring-bin queries.
         * @return Hash value; collisions are resolved by full-key equality.
         */
        std::size_t operator()(const Cell &cell) const {
            std::size_t seed = 0;
            for (int coordinate : cell)
                seed ^= std::hash<int>{}(coordinate) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
            return seed;
        }
    };
    std::unordered_map<Cell, std::vector<std::size_t>, CellHash> bins;
    // Keep bead insertion order within each bin; hash-table iteration is never used for sampling.
    bins.reserve(bead_lammps_ids.size());
    boxBeads.reserve(bead_lammps_ids.size());

    // Map stable one-based atom IDs to engine storage; ignore beads outside the field.
    for (std::size_t bead_index = 0; bead_index < bead_lammps_ids.size(); ++bead_index) {

        const Vec3 local = live_positions.at(bead_index);
        if (!std::isfinite(local.x) || !std::isfinite(local.y) || !std::isfinite(local.z)) {
            throw std::runtime_error("Nonfinite live bead position");
        }

        const double field_x = local.x + network.geometry.edge_extension;
        const double field_y = local.y + network.geometry.edge_extension;
        const double field_z = planar ? 0.0 : local.z + network.geometry.edge_extension;

        if (field_x < 0.0 || field_x >= network.geometry.sizex_extended ||
            field_y < 0.0 || field_y >= network.geometry.sizey_extended ||
            (!planar && (field_z < 0.0 || field_z >= network.geometry.sizez_extended))) {
            continue;
        }

        // Use nonnegative box-relative coordinates for spatial bins and field indices.
        const Cell cell{
            static_cast<int>(field_x / radius),
            static_cast<int>(field_y / radius),
            planar ? 0 : static_cast<int>(field_z / radius)
        };
        const double pde = concentration(
            static_cast<int>(std::floor(field_x)),
            static_cast<int>(std::floor(field_y)),
            planar ? 0 : static_cast<int>(std::floor(field_z))
        );

        bins[cell].push_back(boxBeads.size());
        boxBeads.push_back({static_cast<int>(bead_index), local, cell, pde});
    }
    if (boxBeads.size() < 2) return {};

    /**
     * @brief Canonicalize a bead pair for duplicate detection.
     * @param a First zero-based C++ bead index.
     * @param b Second zero-based C++ bead index.
     * @return Two IDs sorted in ascending order.
     */
    const auto pairKey = [](int a, int b) { return std::array<int, 2>{std::min(a, b), std::max(a, b)}; };
    /** @brief Hash an already canonicalized pair of C++ bead indices. */
    struct PairHash {
        /**
         * @brief Combine the two endpoint indices for occupied-pair membership checks.
         * @param pair Endpoint indices sorted by pairKey().
         * @return Hash value; equality still compares both endpoint indices.
         */
        std::size_t operator()(const std::array<int, 2> &pair) const {
            const std::size_t seed = std::hash<int>{}(pair[0]);
            return seed ^ (std::hash<int>{}(pair[1]) + 0x9e3779b9 + (seed << 6) + (seed >> 2));
        }
    };
    std::unordered_set<std::array<int, 2>, PairHash> occupied;
    occupied.reserve(fiber_stretching_pairs.size() + crosslinks.size() + bead_lammps_ids.size() / 2);
    std::vector<int> degree(bead_lammps_ids.size(), 0);
    for (const auto &bond : fiber_stretching_pairs) occupied.insert(pairKey(bond[0], bond[1]));
    for (const auto &bond : crosslinks) {
        occupied.insert(pairKey(bond.bead_a, bond.bead_b));
        ++degree.at(bond.bead_a);
        ++degree.at(bond.bead_b);
    }

    // Prepare uniform bead, neighbor, and acceptance draws for this batch.
    std::uniform_int_distribution<std::size_t> first(0, boxBeads.size() - 1);
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    std::vector<std::pair<std::size_t, double>> neighbors;
    std::vector<Crosslink> accepted;

    // Attempt N/2 pairs, drawing the first bead with replacement.
    for (std::size_t trial = 0; trial < boxBeads.size() / 2; ++trial) {
        const Bead &a = boxBeads[first(pdeRng)];
        if (degree[a.bead_index] >= par.ecm.crosslink_max_per_bead) continue;

        // Search the adjacent 9 planar or 27 volumetric bins for distinct nearby beads.
        neighbors.clear();

        for (int dx = -1; dx <= 1; ++dx) {
            for (int dy = -1; dy <= 1; ++dy) {
                for (int dz = planar ? 0 : -1; dz <= (planar ? 0 : 1); ++dz) {
                    const auto bin = bins.find({a.cell[0] + dx, a.cell[1] + dy, a.cell[2] + dz});
                    if (bin == bins.end()) continue;

                    for (std::size_t index : bin->second) {
                        const Vec3 &b = boxBeads[index].position;
                        const double x = a.position.x - b.x;
                        const double y = a.position.y - b.y;
                        const double z = a.position.z - b.z;
                        const double squared = x * x + y * y + z * z;
                        const int pairIndex = find_crosslink_parameters(par.ecm.crosslink_parameters,
                            network.bead_fiber_type(a.bead_index), network.bead_fiber_type(boxBeads[index].bead_index));
                        if (pairIndex < 0) continue;
                        const double cutoff = par.ecm.crosslink_parameters[pairIndex].max_distance;
                        if (squared > 0.0 && squared <= cutoff * cutoff)
                            neighbors.emplace_back(index, std::sqrt(squared));
                    }
                }
            }
        }

        // Disabled material pairs and out-of-cutoff neighbors were excluded before this draw.
        if (neighbors.empty()) continue;

        std::uniform_int_distribution<std::size_t> second(0, neighbors.size() - 1);
        const auto candidate = neighbors[second(pdeRng)];
        const Bead &b = boxBeads[candidate.first];
        const auto key = pairKey(a.bead_index, b.bead_index);
        if (occupied.count(key) || degree[b.bead_index] >= par.ecm.crosslink_max_per_bead) continue;

        // Combine mean LOX and the linearly decreasing distance factor.
        const double averagePDE = 0.5 * a.pde + 0.5 * b.pde;
        const int pairIndex = find_crosslink_parameters(par.ecm.crosslink_parameters,
            network.bead_fiber_type(a.bead_index), network.bead_fiber_type(b.bead_index));
        const auto &pair = par.ecm.crosslink_parameters.at(pairIndex);
        const double g = (2.0 / pair.max_distance) *
                         std::max(0.0, 1.0 - candidate.second / pair.max_distance);

        if (averagePDE == 0.0 || g == 0.0) continue;

        // Use expm1 for stable evaluation of 1 - exp(-rate * duration).
        const double probability = -std::expm1(-kappaLinking * averagePDE * g * mdTimePerCycle);
        if (uniform(pdeRng) >= probability) continue;

        // Initialization and PDE formation share the same pair-specific quantization.
        const int typeIndex = quantized_crosslink_type(par.ecm.crosslink_parameters,
                                                       crosslink_types, pairIndex, candidate.second);
        accepted.push_back({a.bead_index, b.bead_index, typeIndex});

        // Update both endpoint counts immediately to constrain the next trial.
        occupied.insert(key);
        ++degree[a.bead_index];
        ++degree[b.bead_index];
    }
    // The coordinator commits this batch; selection never changes engine topology.
    return accepted;
}


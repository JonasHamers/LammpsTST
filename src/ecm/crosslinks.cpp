// Runtime selection of crosslinks to add or remove.
#include "crosslinks.hpp"
#include "ecm_types.hpp"
#include "../parameters/simulation_parameters.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>

std::vector<Crosslink> CrosslinkModel::SelectPDECrosslinks(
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

    const auto &origin = network.geometry.grid_origin;

    // The common sampler supplies extended-array indices. Convert them to
    // physical grid coordinates before asking the caller for a concentration.
    const auto sample = [&](int x, int y, int) {
        const double value = concentrations(x + origin[0], y + origin[1]);
        if (!std::isfinite(value) || value < 0.0) {
            throw std::invalid_argument(
                "Sampled PDE concentrations must be finite and nonnegative");
        }
        return value;
    };

    return SamplePDECrosslinks(sample, mdTimePerCycle, par, network, read_positions);
}

std::vector<Crosslink> CrosslinkModel::SelectPDECrosslinks(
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

    return SamplePDECrosslinks([&](int x, int y, int z) { return concentrations[x][y][z]; }, mdTimePerCycle, par, network, read_positions);
}

std::vector<Crosslink> CrosslinkModel::SelectPDECrosslinksToDelete(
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

    // Traverse existing crosslinks in network order to preserve the deletion draw sequence.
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

        const double field_x = midpoint_x - network.geometry.grid_origin[0];
        const double field_y = midpoint_y - network.geometry.grid_origin[1];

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
        const double r0 = CrosslinkRestLength(pair, type.rest_length_bin);
        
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

std::vector<Crosslink> CrosslinkModel::SelectPDECrosslinksToDelete(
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

    // Traverse existing crosslinks in network order to preserve the deletion draw sequence.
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

        const double field_x = midpoint_x - network.geometry.grid_origin[0];
        const double field_y = midpoint_y - network.geometry.grid_origin[1];
        const double field_z = midpoint_z - network.geometry.grid_origin[2];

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
        const double r0 = CrosslinkRestLength(pair, type.rest_length_bin);
        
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

std::vector<Crosslink> CrosslinkModel::SamplePDECrosslinks(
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

        const double field_x = local.x - network.geometry.grid_origin[0];
        const double field_y = local.y - network.geometry.grid_origin[1];
        const double field_z = planar ? 0.0 : local.z - network.geometry.grid_origin[2];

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
                        const int pairIndex = FindCrosslinkParameters(par.ecm.crosslink_parameters,
                            network.BeadFiberType(a.bead_index), network.BeadFiberType(boxBeads[index].bead_index));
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
        const int pairIndex = FindCrosslinkParameters(par.ecm.crosslink_parameters,
            network.BeadFiberType(a.bead_index), network.BeadFiberType(b.bead_index));
        const auto &pair = par.ecm.crosslink_parameters.at(pairIndex);
        const double g = (2.0 / pair.max_distance) *
                         std::max(0.0, 1.0 - candidate.second / pair.max_distance);

        if (averagePDE == 0.0 || g == 0.0) continue;

        // Use expm1 for stable evaluation of 1 - exp(-rate * duration).
        const double probability = -std::expm1(-kappaLinking * averagePDE * g * mdTimePerCycle);
        if (uniform(pdeRng) >= probability) continue;

        // Initialization and PDE formation share the same pair-specific quantization.
        const int typeIndex = QuantizedCrosslinkType(par.ecm.crosslink_parameters,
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


// Weighted initial crosslink placement from the reference network geometry.
#include "initial_crosslinks.hpp"
#include "ecm_types.hpp"
#include "../parameters/simulation_parameters.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <random>
#include <stdexcept>
#include <string>

namespace {

/** @brief Select pair-specific density targets with weighted sampling and one shared degree cap. */
class CrosslinkDensityDistributor {
public:
    CrosslinkDensityDistributor(const std::vector<CrosslinkParameters> &parameters,
                                const std::vector<CrosslinkType> &types,
                                int max_per_bead, unsigned seed);

    std::vector<Crosslink> SelectBonds(const std::vector<Vec3> &positions,
                                      const std::vector<int> &materials) const;
private:
    const std::vector<CrosslinkParameters> &parameters_;  ///< Borrowed authoritative settings.
    const std::vector<CrosslinkType> &types_;  ///< Borrowed registry.
    int max_per_bead_;  ///< Shared total endpoint cap.
    unsigned seed_;  ///< Initialization random seed.
};

CrosslinkDensityDistributor::CrosslinkDensityDistributor(
    const std::vector<CrosslinkParameters> &parameters,
    const std::vector<CrosslinkType> &types, int max_per_bead, unsigned seed)
    : parameters_(parameters), types_(types), max_per_bead_(max_per_bead), seed_(seed) {}

std::vector<Crosslink> CrosslinkDensityDistributor::SelectBonds(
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
            const int pair = FindCrosslinkParameters(parameters_, materials[a], materials[b]);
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
        selected.push_back({c.a, c.b, QuantizedCrosslinkType(parameters_, types_, c.pair, c.distance)});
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

}  // namespace

std::vector<Crosslink> SelectInitialCrosslinks(
    const SimulationParameters &par, const ECMNetworkView &network) {
    std::vector<int> materials;
    materials.reserve(network.bead_lammps_ids.size());
    for (std::size_t bead = 0; bead < network.bead_lammps_ids.size(); ++bead)
        materials.push_back(network.BeadFiberType(static_cast<int>(bead)));
    CrosslinkDensityDistributor distributor(par.ecm.crosslink_parameters, network.crosslink_types,
                                            par.ecm.crosslink_max_per_bead, par.ecm.seed);
    return distributor.SelectBonds(network.initial_bead_positions, materials);
}

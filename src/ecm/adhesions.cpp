#include "adhesions.hpp"
#include "lammps_engine.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <algorithm>

std::vector<std::size_t> AdhesionModel::FindCandidates(
    const LammpsEngine &engine,
    const std::vector<int> &bead_lammps_ids,
    const std::vector<unsigned char> &bead_is_frozen,
    const std::vector<unsigned char> &bead_is_adhesion,
    const std::function<bool(int, int)> &in_adhesion_zone) const {

    std::vector<std::size_t> candidates;

    // Check eligibility using each bead's live LAMMPS position.
    engine.VisitPositions(bead_lammps_ids, [&](std::size_t bead_index, const double *position) {
            if (bead_is_frozen[bead_index] || bead_is_adhesion[bead_index])
                return;

            // Use floor to map the live x and y coordinates to a CPM pixel.
            const double x = std::floor(position[0]);
            const double y = std::floor(position[1]);

            const double min_pixel = std::numeric_limits<int>::min();
            const double max_pixel = std::numeric_limits<int>::max();

            // Reject nonfinite or out-of-range values before converting to int.
            if (!std::isfinite(x) || !std::isfinite(y) ||
                x < min_pixel || x > max_pixel ||
                y < min_pixel || y > max_pixel) {
                throw std::runtime_error("Invalid bead position for CPM pixel lookup");
            }

            if (in_adhesion_zone(static_cast<int>(x), static_cast<int>(y)))
                candidates.push_back(bead_index);
        });

    return candidates;
}

std::vector<std::size_t> AdhesionModel::SelectCandidates(
    const LammpsEngine &engine,
    const std::vector<int> &bead_lammps_ids,
    const std::vector<unsigned char> &bead_is_frozen,
    const std::vector<unsigned char> &bead_is_adhesion,
    const std::function<bool(int, int)> &in_adhesion_zone, std::size_t requested) {
    
    auto candidates = FindCandidates(engine, bead_lammps_ids, bead_is_frozen, bead_is_adhesion, in_adhesion_zone);
    
    // Shuffle before truncating so each eligible bead has an equal chance of selection.
    std::shuffle(candidates.begin(), candidates.end(), rng_);
    
    if (candidates.size() > requested) {
        candidates.resize(requested);
    }
    
    return candidates;
}

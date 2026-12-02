/// Define distance-weighted crosslink sampling for a list of bead positions.
///
/// Selected endpoints use zero-based bead IDs. Rest lengths are quantized
/// into a shared table so each length can be assigned a harmonic bond type.
#ifndef CROSSLINK_HPP
#define CROSSLINK_HPP

#include <vector>

#include "Vec3.hpp"

/// A selected bead pair with zero-based bead IDs and a quantized rest length.
struct Crosslink {
    int bead_a;  ///< Zero-based ID of the first endpoint.
    int bead_b;  ///< Zero-based ID of the second endpoint.
    int type_index;  ///< Zero-based index into possible_r0().
    double r0;  ///< Rest length from possible_r0()[type_index].
};

/// Samples nearby bead pairs with distance weights and a per-bead degree limit.
class CrosslinkDensityDistributor {
public:
    /// Configure sampling and build the table of positive quantized rest lengths.
    ///
    /// density is the requested number of crosslinks per bead, not a pair
    /// probability. max_r is the distance cutoff; max_crosslinks_bead caps each
    /// endpoint's degree. seed restarts the random sequence on each selection.
    /// Throw if quant_step is outside (0, max_r]. Other inputs are not validated.
    CrosslinkDensityDistributor(
        double density,
        int max_crosslinks_bead,
        double max_r,
        double quant_step,
        unsigned seed
    );

    /// Return round(density * bead count) distinct unordered bead pairs.
    ///
    /// Positions and returned bead IDs share the same zero-based indices. Sample
    /// all pairs within max_r, including pairs on the same fiber, without
    /// periodic wrapping or excluding existing bonds. Throw if the candidate
    /// count or greedy degree-limited selection cannot meet the requested count.
    std::vector<Crosslink> select_bonds(const std::vector<Vec3> &bead_positions) const;

    /// Return the borrowed rest-length table indexed by Crosslink::type_index.
    ///
    /// Entries are positive multiples of quant_step, rounded to nine decimal
    /// places. The reference remains valid for this distributor's lifetime.
    const std::vector<double> &possible_r0() const {
        return possible_r0_;
    }

private:
    /// Evaluate the linearly decreasing distance weight within the cutoff.
    double crosslink_r_dist(double r) const;

    /// Round a distance to a nonzero rest length and return its zero-based index.
    ///
    /// Callers must ensure rounding stays within possible_r0(); the result is
    /// not clamped to the table's upper bound.
    int quantized_type_index(double r) const;

    double density_;
    int max_crosslinks_bead_;
    double max_r_;
    double quant_step_;
    int digits_;
    unsigned seed_;
    std::vector<double> possible_r0_;
};

#endif

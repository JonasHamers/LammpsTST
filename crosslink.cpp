//  crosslink.cpp
#include "crosslink.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>

// Constructor
CrosslinkDensityDistributor::CrosslinkDensityDistributor(double density, int max_crosslinks_bead, double max_r, double quant_step, unsigned seed) : density_(density), max_crosslinks_bead_(max_crosslinks_bead), max_r_(max_r), quant_step_(quant_step), seed_(seed) {
    
    if (quant_step_ <= 0.0 || quant_step_ > max_r_)
        throw std::runtime_error("crosslink_quant_step must be in (0, max_crosslink_r]");

    digits_ = 0;
    double d = quant_step_;
    while (d < 1.0 - 1e-9 && digits_ < 9) {
        d *= 10.0;
        ++digits_;
    }

    const int n_types = static_cast<int>(max_r_ / quant_step_);
    const double scale = std::pow(10.0, digits_);
    for (int i = 1; i <= n_types; ++i)
        possible_r0_.push_back(std::round(i * quant_step_ * scale) / scale);
}

double CrosslinkDensityDistributor::crosslink_r_dist(double r) const {
    return -(2.0 / (max_r_ * max_r_)) * r + 2.0 / max_r_;
}

int CrosslinkDensityDistributor::quantized_type_index(double r) const {
    double r0 = std::round(r / quant_step_) * quant_step_;
    const double scale = std::pow(10.0, digits_);
    r0 = std::round(r0 * scale) / scale;
    r0 = std::max(r0, quant_step_);
    return static_cast<int>(std::llround(r0 / quant_step_)) - 1;
}

std::vector<Crosslink> CrosslinkDensityDistributor::select_bonds(
    const std::vector<Vec3> &bead_positions) const {
    const int n_beads = static_cast<int>(bead_positions.size());
    const int n_crosslinks = static_cast<int>(std::llround(density_ * n_beads));

    std::mt19937 rng(seed_);
    std::uniform_real_distribution<double> uniform(0.0, 1.0);

    struct Candidate {
        int a, b;
        double dist;
        double key;
    };

    std::vector<Candidate> candidates;
    const double max_r2 = max_r_ * max_r_;
    for (int i = 0; i < n_beads; ++i) {
        for (int j = i + 1; j < n_beads; ++j) {
            const double dx = bead_positions[i].x - bead_positions[j].x;
            const double dy = bead_positions[i].y - bead_positions[j].y;
            const double dz = bead_positions[i].z - bead_positions[j].z;
            const double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 > max_r2)
                continue;
            Candidate c;
            c.a = i;
            c.b = j;
            c.dist = std::sqrt(d2);
            const double w = crosslink_r_dist(c.dist);
            c.key = w > 0.0 ? -std::log(uniform(rng)) / w
                            : std::numeric_limits<double>::infinity();
            candidates.push_back(c);
        }
    }

    if (n_crosslinks > static_cast<int>(candidates.size()))
        throw std::runtime_error(
            "The desired crosslink density cannot be attained using max_crosslink_r. "
            "Decrease crosslink_density or increase max_crosslink_r.");

    std::sort(candidates.begin(), candidates.end(),
              [](const Candidate &p, const Candidate &q) { return p.key < q.key; });

    std::vector<Crosslink> selected;
    std::vector<int> per_bead(n_beads, 0);
    std::size_t pos = 0;

    for (int n = 0; n < n_crosslinks; ++n) {
        while (pos < candidates.size() &&
               (per_bead[candidates[pos].a] >= max_crosslinks_bead_ ||
                per_bead[candidates[pos].b] >= max_crosslinks_bead_))
            ++pos;
        if (candidates.size() - pos < static_cast<std::size_t>(n_crosslinks - n))
            throw std::runtime_error(
                "The desired crosslink density cannot be attained using max_crosslinks_bead. "
                "Decrease crosslink_density or increase max_crosslinks_bead/max_crosslink_r.");

        const Candidate &c = candidates[pos++];
        ++per_bead[c.a];
        ++per_bead[c.b];

        Crosslink x;
        x.bead_a = c.a + 1;
        x.bead_b = c.b + 1;
        x.type_index = quantized_type_index(c.dist);
        x.r0 = possible_r0_[x.type_index];
        selected.push_back(x);
    }

    return selected;
}


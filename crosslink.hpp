//  crosslink.hpp
#ifndef CROSSLINK_HPP
#define CROSSLINK_HPP

#include <vector>

#include "Vec3.hpp"

struct Crosslink {
    int bead_a;
    int bead_b;
    int type_index;
    double r0;
};

class CrosslinkDensityDistributor {
public:
    CrosslinkDensityDistributor(double density, int max_crosslinks_bead, double max_r, double quant_step, unsigned seed);

    std::vector<Crosslink> select_bonds(const std::vector<Vec3> &bead_positions) const;
    const std::vector<double> &possible_r0() const { return possible_r0_; }

private:
    double crosslink_r_dist(double r) const;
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

#ifndef INITIAL_CONDITIONS_HPP
#define INITIAL_CONDITIONS_HPP

#include <string>

struct FiberParameters {
    int fibers = 1000;
    int beads_per_fiber = 9;
    double fiber_length = 50.0;
    double placement_region = 200.0;
    double box_extension = 25.0;
    double box_thickness = 1.0;
    double mass = 1.0;
    unsigned seed = 20240501;
    std::string data_file = "fibers.data";
};

inline double bead_spacing(const FiberParameters &params)
{
    return params.fiber_length / (params.beads_per_fiber - 1);
}

bool create_initial_conditions(const FiberParameters &params);

#endif

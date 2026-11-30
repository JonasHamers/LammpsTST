#ifndef INITIAL_CONDITIONS_HPP
#define INITIAL_CONDITIONS_HPP

#include <string>

struct FiberParameters {
    int fibers = 1000;
    int beads_per_fiber = 9;
    double bond_length = 1.0;
    double jitter = 0.05;
    double mass = 1.0;
    unsigned seed = 20240501;
    std::string data_file = "fibers.data";
};

bool create_initial_conditions(const FiberParameters &params);

#endif

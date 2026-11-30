#ifndef FIBERS_HPP
#define FIBERS_HPP

#include <array>
#include <string>
#include <vector>

struct Vec3 {
    double x, y, z;
};

struct FiberSystem {
    int fibers = 0;
    int beads_per_fiber = 0;
    Vec3 box = {0.0, 0.0, 0.0};
    std::vector<Vec3> positions;
    std::vector<int> molecule;
    std::vector<std::array<int, 2>> bonds;
    std::vector<std::array<int, 3>> angles;
};

FiberSystem make_fiber_system(int fibers, int beads_per_fiber, double bond_length,
                              double jitter, unsigned seed);

bool write_lammps_data(const std::string &path, const FiberSystem &system,
                       double mass);

#endif

#include "fibers.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <random>

namespace {

int fibers_per_dimension(int fibers)
{
    return static_cast<int>(std::ceil(std::cbrt(static_cast<double>(fibers))));
}

Vec3 fiber_origin(int fiber, int per_dim, double cell, double fiber_length)
{
    const int ix = fiber % per_dim;
    const int iy = (fiber / per_dim) % per_dim;
    const int iz = fiber / (per_dim * per_dim);
    const double x = ix * cell + 0.5 * (cell - fiber_length);
    const double y = (iy + 0.5) * cell;
    const double z = (iz + 0.5) * cell;
    return {x, y, z};
}

}  // namespace

FiberSystem make_fiber_system(int fibers, int beads_per_fiber, double bond_length,
                              double jitter, unsigned seed)
{
    FiberSystem system;
    system.fibers = fibers;
    system.beads_per_fiber = beads_per_fiber;

    const int per_dim = fibers_per_dimension(fibers);
    const double fiber_length = (beads_per_fiber - 1) * bond_length;
    const double cell = fiber_length + 3.0;
    system.box = {per_dim * cell, per_dim * cell, per_dim * cell};

    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> jitter_dist(-jitter, jitter);

    const int n_beads = fibers * beads_per_fiber;
    system.positions.reserve(n_beads);
    system.molecule.reserve(n_beads);

    for (int f = 0; f < fibers; ++f) {
        const Vec3 origin = fiber_origin(f, per_dim, cell, fiber_length);
        for (int b = 0; b < beads_per_fiber; ++b) {
            Vec3 p = origin;
            p.x += b * bond_length + jitter_dist(rng);
            p.y += jitter_dist(rng);
            p.z += jitter_dist(rng);
            system.positions.push_back(p);
            system.molecule.push_back(f + 1);
        }
    }

    for (int f = 0; f < fibers; ++f) {
        const int base = f * beads_per_fiber;
        for (int b = 0; b + 1 < beads_per_fiber; ++b)
            system.bonds.push_back({base + b + 1, base + b + 2});
        for (int b = 0; b + 2 < beads_per_fiber; ++b)
            system.angles.push_back({base + b + 1, base + b + 2, base + b + 3});
    }

    return system;
}

bool write_lammps_data(const std::string &path, const FiberSystem &system, double mass)
{
    std::ofstream out(path);
    if (!out)
        return false;

    out << "LAMMPS data file: " << system.fibers << " fibers of "
        << system.beads_per_fiber << " beads\n\n";
    out << system.positions.size() << " atoms\n";
    out << system.bonds.size() << " bonds\n";
    out << system.angles.size() << " angles\n\n";
    out << "1 atom types\n";
    out << "1 bond types\n";
    out << "1 angle types\n\n";
    out << "0.0 " << system.box.x << " xlo xhi\n";
    out << "0.0 " << system.box.y << " ylo yhi\n";
    out << "0.0 " << system.box.z << " zlo zhi\n\n";

    out << "Masses\n\n";
    out << "1 " << mass << "\n\n";

    out << "Atoms # molecular\n\n";
    for (std::size_t i = 0; i < system.positions.size(); ++i) {
        const Vec3 &p = system.positions[i];
        out << (i + 1) << " " << system.molecule[i] << " 1 "
            << p.x << " " << p.y << " " << p.z << "\n";
    }

    out << "\nBonds\n\n";
    for (std::size_t i = 0; i < system.bonds.size(); ++i)
        out << (i + 1) << " 1 " << system.bonds[i][0] << " " << system.bonds[i][1] << "\n";

    out << "\nAngles\n\n";
    for (std::size_t i = 0; i < system.angles.size(); ++i)
        out << (i + 1) << " 1 " << system.angles[i][0] << " " << system.angles[i][1]
            << " " << system.angles[i][2] << "\n";

    return static_cast<bool>(out);
}

int main(int argc, char **argv)
{
    constexpr int kFibers = 1000;
    constexpr int kBeadsPerFiber = 9;
    constexpr double kBondLength = 1.0;
    constexpr double kJitter = 0.05;
    constexpr double kMass = 1.0;
    constexpr unsigned kSeed = 20240501;

    const std::string output = argc > 1 ? argv[1] : "fibers.data";

    FiberSystem system = make_fiber_system(kFibers, kBeadsPerFiber, kBondLength, kJitter, kSeed);

    if (!write_lammps_data(output, system, kMass)) {
        std::fprintf(stderr, "error: cannot write %s\n", output.c_str());
        return 1;
    }

    std::printf("wrote %s: %d fibers, %d beads, %zu bonds, %zu angles, box %.2f\n",
                output.c_str(), system.fibers, system.fibers * system.beads_per_fiber,
                system.bonds.size(), system.angles.size(), system.box.x);
    return 0;
}

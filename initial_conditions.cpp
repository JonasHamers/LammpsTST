#include "initial_conditions.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <random>
#include <vector>

#include <lammps/lammps.h>

namespace {

struct Vec3 {
    double x, y, z;
};

struct FiberSystem {
    std::vector<Vec3> positions;
    std::vector<int> molecule;
    std::vector<std::array<int, 2>> bonds;
    std::vector<std::array<int, 3>> angles;
    Vec3 box = {0.0, 0.0, 0.0};
};

int fibers_per_dimension(int fibers)
{
    return static_cast<int>(std::ceil(std::cbrt(static_cast<double>(fibers))));
}

FiberSystem build_fiber_system(const FiberParameters &params)
{
    FiberSystem system;
    const int per_dim = fibers_per_dimension(params.fibers);
    const double fiber_length = (params.beads_per_fiber - 1) * params.bond_length;
    const double cell = fiber_length + 3.0;
    system.box = {per_dim * cell, per_dim * cell, per_dim * cell};

    std::mt19937 rng(params.seed);
    std::uniform_real_distribution<double> jitter_dist(-params.jitter, params.jitter);

    system.positions.reserve(params.fibers * params.beads_per_fiber);
    system.molecule.reserve(params.fibers * params.beads_per_fiber);

    for (int f = 0; f < params.fibers; ++f) {
        const int ix = f % per_dim;
        const int iy = (f / per_dim) % per_dim;
        const int iz = f / (per_dim * per_dim);
        const double x0 = ix * cell + 0.5 * (cell - fiber_length);
        const double y0 = (iy + 0.5) * cell;
        const double z0 = (iz + 0.5) * cell;

        for (int b = 0; b < params.beads_per_fiber; ++b) {
            system.positions.push_back({x0 + b * params.bond_length + jitter_dist(rng),
                                        y0 + jitter_dist(rng), z0 + jitter_dist(rng)});
            system.molecule.push_back(f + 1);
        }
    }

    for (int f = 0; f < params.fibers; ++f) {
        const int base = f * params.beads_per_fiber;
        for (int b = 0; b + 1 < params.beads_per_fiber; ++b)
            system.bonds.push_back({base + b + 1, base + b + 2});
        for (int b = 0; b + 2 < params.beads_per_fiber; ++b)
            system.angles.push_back({base + b + 1, base + b + 2, base + b + 3});
    }

    return system;
}

bool write_data_file(const FiberParameters &params, const FiberSystem &system)
{
    std::ofstream out(params.data_file);
    if (!out)
        return false;

    out << "LAMMPS data file: " << params.fibers << " fibers of "
        << params.beads_per_fiber << " beads\n\n";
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
    out << "1 " << params.mass << "\n\n";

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

}  // namespace

bool create_initial_conditions(const FiberParameters &params)
{
    const FiberSystem system = build_fiber_system(params);

    if (!write_data_file(params, system)) {
        std::fprintf(stderr, "error: cannot write %s\n", params.data_file.c_str());
        return false;
    }

    void *lmp = lammps_open_no_mpi(0, nullptr, nullptr);
    if (!lmp) {
        std::fprintf(stderr, "error: cannot initialize LAMMPS\n");
        return false;
    }

    lammps_command(lmp, ("read_data " + params.data_file).c_str());

    bool ok = true;
    if (lammps_has_error(lmp)) {
        char buffer[512];
        lammps_get_last_error_message(lmp, buffer, sizeof(buffer));
        std::fprintf(stderr, "LAMMPS error reading %s: %s\n", params.data_file.c_str(), buffer);
        ok = false;
    } else {
        std::printf("initial conditions verified: %g atoms in %s\n",
                    lammps_get_natoms(lmp), params.data_file.c_str());
    }

    lammps_close(lmp);
    return ok;
}

int main()
{
    FiberParameters params;
    return create_initial_conditions(params) ? 0 : 1;
}

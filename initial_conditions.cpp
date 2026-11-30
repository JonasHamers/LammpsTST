#include "initial_conditions.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <random>
#include <vector>

#include <lammps/library.h>

namespace {

struct Vec3 {
    double x, y, z;
};

struct FiberSystem {
    std::vector<Vec3> bead_positions;
    std::vector<int> fiber_of_bead;
    std::vector<int> bead_type;
    std::vector<std::array<int, 2>> bonds;
    std::vector<std::array<int, 3>> angles;
    Vec3 box = {0.0, 0.0, 0.0};
};

bool bead_is_in_edge_ring(const Vec3 &p, const FiberParameters &params)
{
    const double frame_min = params.box_extension;
    const double frame_max = params.box_extension + params.placement_region;
    return p.x < frame_min || p.x > frame_max || p.y < frame_min || p.y > frame_max;
}

FiberSystem build_fiber_system(const FiberParameters &params)
{
    FiberSystem system;
    const double spacing = bead_spacing(params);
    const double box = params.placement_region + 2.0 * params.box_extension;
    system.box = {box, box, params.box_thickness};

    std::mt19937 rng(params.seed);
    std::uniform_real_distribution<double> center_dist(params.box_extension,
                                                       params.box_extension +
                                                           params.placement_region);
    std::uniform_real_distribution<double> angle_dist(0.0, 2.0 * M_PI);

    const int middle_bead = params.beads_per_fiber / 2;

    system.bead_positions.reserve(params.fibers * params.beads_per_fiber);
    system.fiber_of_bead.reserve(params.fibers * params.beads_per_fiber);
    system.bead_type.reserve(params.fibers * params.beads_per_fiber);

    for (int f = 0; f < params.fibers; ++f) {
        const double center_x = center_dist(rng);
        const double center_y = center_dist(rng);
        const double angle = angle_dist(rng);
        const double direction_x = std::cos(angle);
        const double direction_y = std::sin(angle);

        for (int b = 0; b < params.beads_per_fiber; ++b) {
            const double offset = (b - middle_bead) * spacing;
            const Vec3 p = {center_x + offset * direction_x,
                            center_y + offset * direction_y,
                            0.0};
            system.bead_positions.push_back(p);
            system.fiber_of_bead.push_back(f + 1);
            system.bead_type.push_back(bead_is_in_edge_ring(p, params) ? 2 : 1);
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

    out << std::setprecision(15);

    out << "LAMMPS data file: " << params.fibers << " fibers of "
        << params.beads_per_fiber << " beads\n\n";
    out << system.bead_positions.size() << " atoms\n";
    out << system.bonds.size() << " bonds\n";
    out << system.angles.size() << " angles\n\n";
    out << "2 atom types\n";
    out << "1 bond types\n";
    out << "1 angle types\n\n";
    out << "0.0 " << system.box.x << " xlo xhi\n";
    out << "0.0 " << system.box.y << " ylo yhi\n";
    out << -0.5 * system.box.z << " " << 0.5 * system.box.z << " zlo zhi\n\n";

    out << "Masses\n\n";
    out << "1 " << params.mass << "\n";
    out << "2 " << params.mass << "\n\n";

    out << "Atoms # molecular\n\n";
    for (std::size_t i = 0; i < system.bead_positions.size(); ++i) {
        const Vec3 &p = system.bead_positions[i];
        out << (i + 1) << " " << system.fiber_of_bead[i] << " " << system.bead_type[i]
            << " " << p.x << " " << p.y << " " << p.z << "\n";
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

namespace {

bool run_lammps_command(void *lmp, const std::string &cmd)
{
    lammps_command(lmp, cmd.c_str());
    if (!lammps_has_error(lmp))
        return true;

    char buffer[512];
    lammps_get_last_error_message(lmp, buffer, sizeof(buffer));
    std::fprintf(stderr, "LAMMPS error after '%s': %s\n", cmd.c_str(), buffer);
    return false;
}

}  // namespace

bool create_initial_conditions(const FiberParameters &params)
{
    const FiberSystem system = build_fiber_system(params);

    if (!write_data_file(params, system)) {
        std::fprintf(stderr, "error: cannot write %s\n", params.data_file.c_str());
        return false;
    }

    const long frozen = std::count(system.bead_type.begin(), system.bead_type.end(), 2);

    void *lmp = lammps_open_no_mpi(0, nullptr, nullptr);
    if (!lmp) {
        std::fprintf(stderr, "error: cannot initialize LAMMPS\n");
        return false;
    }

    bool ok = true;
    ok = ok && run_lammps_command(lmp, "units lj");
    ok = ok && run_lammps_command(lmp, "atom_style molecular");
    ok = ok && run_lammps_command(lmp, "atom_modify map yes");
    ok = ok && run_lammps_command(lmp, "boundary f f p");
    ok = ok && run_lammps_command(lmp, "read_data " + params.data_file);

    if (ok) {
        std::printf("initial conditions verified: %g beads in %s (%ld frozen boundary beads)\n",
                    lammps_get_natoms(lmp), params.data_file.c_str(), frozen);
    }

    lammps_close(lmp);
    return ok;
}

int main()
{
    FiberParameters params;
    return create_initial_conditions(params) ? 0 : 1;
}

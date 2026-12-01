#include <cstdio>
#include <string>

#include <lammps/library.h>
#include "initial_conditions.hpp"

namespace {

constexpr double kSpring = 10.0;
constexpr double kAngleSpring = 10.0;
constexpr double kTheta0Deg = 180.0;

constexpr double kMinForceTol = 1.0e-4;
constexpr double kMinEnergyTol = 1.0e-6;
constexpr int kMinIterations = 10000;
constexpr int kMinEvaluations = 100000;
constexpr int kThermoEvery = 100;

bool run_command(void *lmp, const std::string &cmd)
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

int main(int argc, char **argv)
{
    const FiberParameters fiber_params;
    const std::string data_file = fiber_params.data_file;
    const double spacing = fiber_params.bead_spacing();

    void *lmp = lammps_open_no_mpi(argc, argv, nullptr);
    if (!lmp) {
        std::fprintf(stderr, "error: cannot initialize LAMMPS\n");
        return 1;
    }

    bool ok = true;
    ok = ok && run_command(lmp, "dimension 2");
    ok = ok && run_command(lmp, "units lj");
    ok = ok && run_command(lmp, "atom_style molecular");
    ok = ok && run_command(lmp, "atom_modify map yes");
    ok = ok && run_command(lmp, "boundary f f p");
    ok = ok && run_command(lmp, "log fibers.log");
    ok = ok && run_command(lmp, "read_data " + data_file);

    ok = ok && run_command(lmp, "group mobile type 1");
    ok = ok && run_command(lmp, "group boundary_beads type 2");

    ok = ok && run_command(lmp, "bond_style harmonic");
    ok = ok && run_command(lmp, "bond_coeff 1 " + std::to_string(0.5 * kSpring) + " " +
                                 std::to_string(spacing));
    ok = ok && run_command(lmp, "angle_style harmonic");
    ok = ok && run_command(lmp, "angle_coeff 1 " + std::to_string(kAngleSpring) + " " +
                                 std::to_string(kTheta0Deg));

    ok = ok && run_command(lmp, "fix freeze boundary_beads setforce 0.0 0.0 0.0");
    ok = ok && run_command(lmp, "fix 2d mobile enforce2d");

    ok = ok && run_command(lmp, "thermo " + std::to_string(kThermoEvery));
    ok = ok && run_command(lmp, "min_style cg");
    ok = ok && run_command(lmp, "minimize " + std::to_string(kMinForceTol) + " " +
                                 std::to_string(kMinEnergyTol) + " " +
                                 std::to_string(kMinIterations) + " " +
                                 std::to_string(kMinEvaluations));

    ok = ok && run_command(lmp, "dump relaxed all custom 1 relaxed_fibers.lammpstrj id mol type x y z");
    ok = ok && run_command(lmp, "run 0");

    if (ok)
        std::printf("done: %g beads\n", lammps_get_natoms(lmp));

    lammps_close(lmp);
    return ok ? 0 : 1;
}

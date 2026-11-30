#include <cstdio>
#include <string>

#include <lammps/lammps.h>
#include "initial_conditions.hpp"

namespace {

constexpr double kSpring = 10.0;
constexpr double kAngleSpring = 10.0;
constexpr double kTheta0Deg = 180.0;

constexpr double kEpsilon = 1.0;
constexpr double kSigma = 1.0;
constexpr double kLjCut = 1.12246;

constexpr double kTemperature = 1.0;
constexpr double kDamping = 1.0;
constexpr double kTimestep = 0.005;
constexpr int kRunSteps = 10000;
constexpr int kDumpEvery = 1000;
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
    const double spacing = bead_spacing(fiber_params);

    void *lmp = lammps_open_no_mpi(argc, argv, nullptr);
    if (!lmp) {
        std::fprintf(stderr, "error: cannot initialize LAMMPS\n");
        return 1;
    }

    bool ok = true;
    ok = ok && run_command(lmp, "units lj");
    ok = ok && run_command(lmp, "atom_style molecular");
    ok = ok && run_command(lmp, "atom_modify map yes");
    ok = ok && run_command(lmp, "boundary p p f");
    ok = ok && run_command(lmp, "log fibers.log");
    ok = ok && run_command(lmp, "read_data " + data_file);

    ok = ok && run_command(lmp, "special_bonds lj 0.0 1.0 1.0");
    ok = ok && run_command(lmp, "pair_style lj/cut " + std::to_string(kLjCut));
    ok = ok && run_command(lmp, "pair_coeff * * " + std::to_string(kEpsilon) + " " +
                                 std::to_string(kSigma));
    ok = ok && run_command(lmp, "bond_style harmonic");
    ok = ok && run_command(lmp, "bond_coeff 1 " + std::to_string(0.5 * kSpring) + " " +
                                 std::to_string(spacing));
    ok = ok && run_command(lmp, "angle_style harmonic");
    ok = ok && run_command(lmp, "angle_coeff 1 " + std::to_string(kAngleSpring) + " " +
                                 std::to_string(kTheta0Deg));

    ok = ok && run_command(lmp, "neighbor 0.3 bin");
    ok = ok && run_command(lmp, "neigh_modify every 1 delay 0 check yes");

    ok = ok && run_command(lmp, "minimize 1.0e-4 1.0e-6 1000 10000");

    ok = ok && run_command(lmp, "fix integrator all nve");
    ok = ok && run_command(lmp, "fix thermostat all langevin " +
                                    std::to_string(kTemperature) + " " +
                                    std::to_string(kTemperature) + " " +
                                    std::to_string(kDamping) + " 48279");
    ok = ok && run_command(lmp, "fix 2d all enforce2d");
    ok = ok && run_command(lmp, "velocity all create " + std::to_string(kTemperature) +
                                    " 12345 mom yes rot no dist gaussian");
    ok = ok && run_command(lmp, "timestep " + std::to_string(kTimestep));
    ok = ok && run_command(lmp, "thermo " + std::to_string(kThermoEvery));
    ok = ok && run_command(lmp, "dump trajectory all custom " + std::to_string(kDumpEvery) +
                                    " fibers.lammpstrj id mol type x y z");
    ok = ok && run_command(lmp, "run " + std::to_string(kRunSteps));

    if (ok)
        std::printf("done: %g beads\n", lammps_get_natoms(lmp));

    lammps_close(lmp);
    return ok ? 0 : 1;
}

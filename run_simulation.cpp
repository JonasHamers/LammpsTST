/// Build an ECM, minimize its elastic energy, and export the relaxed frame.
///
/// Usage:
///     ./run_fibers
///     ./run_fibers other_params.txt
///
/// Requires the LAMMPS library and a valid parameter file (params.txt by default).
/// Write the initial state to the configured data_file, simulation output to
/// fibers.log, and the relaxed frame to relaxed_fibers.lammpstrj in the working
/// directory. These output files may be overwritten.
#include <cstdio>
#include <stdexcept>
#include <string>

#include <lammps/library.h>
#include "ecm.hpp"

namespace {

// Harmonic bending coefficient and equilibrium angle in degrees.
constexpr double kAngleSpring = 10.0;
constexpr double kTheta0Deg = 180.0;

// Values passed as the first and second LAMMPS minimize arguments, respectively.
constexpr double kMinForceTol = 1.0e-4;
constexpr double kMinEnergyTol = 1.0e-6;
// Stop at the iteration/evaluation limits; report thermodynamics every 100 steps.
constexpr int kMinIterations = 10000;
constexpr int kMinEvaluations = 100000;
constexpr int kThermoEvery = 100;

}  // namespace

/// Build the network from an optional parameter path, then minimize and export it.
///
/// Freeze boundary beads, configure harmonic bonds and angles, and relax using
/// conjugate gradients. Return zero on completion, or print an exception message
/// and return one on failure. Minimization may finish at its configured limits.
int main(int argc, char **argv) {
    const char *params_path = argc > 1 ? argv[1] : "params.txt";

    try {
        ECM ecm(params_path);
        void *lmp = ecm.lammps();
        const bool is_2d = ecm.params.sizez == 1.0;

        ecm.run_lammps_command("log fibers.log");
        ecm.run_lammps_command("group mobile type 2");
        ecm.run_lammps_command("group boundary_beads type 1");

        // LAMMPS includes the factor of two in harmonic bond forces, so K = k/2.
        ecm.run_lammps_command("bond_style harmonic");
        for (std::size_t i = 0; i < ecm.bond_types.size(); ++i) {
            const BondType &bt = ecm.bond_types[i];
            ecm.run_lammps_command(
                "bond_coeff " + std::to_string(i + 1) + " " +
                std::to_string(0.5 * bt.k_spring) + " " + std::to_string(bt.rest_length)
            );
        }

        // A straight triplet has an equilibrium bending angle of 180 degrees.
        ecm.run_lammps_command("angle_style harmonic");
        ecm.run_lammps_command("angle_coeff 1 " + std::to_string(kAngleSpring) + " " + std::to_string(kTheta0Deg));

        // Hold the surrounding beads fixed while allowing the interior to relax.
        ecm.run_lammps_command("fix freeze boundary_beads setforce 0.0 0.0 0.0");
        if (is_2d)
            ecm.run_lammps_command("fix 2d mobile enforce2d");

        // Minimize the initial elastic energy without introducing thermal motion.
        ecm.run_lammps_command("thermo " + std::to_string(kThermoEvery));
        ecm.run_lammps_command("min_style cg");
        ecm.run_lammps_command(
            "minimize " + std::to_string(kMinForceTol) + " " +
            std::to_string(kMinEnergyTol) + " " + std::to_string(kMinIterations) + " " +
            std::to_string(kMinEvaluations)
        );

        // run 0 writes the relaxed frame without advancing the simulation.
        ecm.run_lammps_command("dump relaxed all custom 1 relaxed_fibers.lammpstrj id mol type x y z");
        ecm.run_lammps_command("run 0");

        std::printf("done: %g beads\n", lammps_get_natoms(lmp));

        return 0;

    } catch (const std::exception &e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
}

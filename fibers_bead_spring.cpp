#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <string>
#include <vector>

#include <lammps/lammps.h>

namespace {

constexpr int kFibers = 1000;
constexpr int kBeadsPerFiber = 9;

constexpr double kBondLength = 1.0;
constexpr double kSpring = 10.0;
constexpr double kAngleSpring = 10.0;
constexpr double kTheta0Deg = 180.0;

constexpr double kMass = 1.0;
constexpr double kEpsilon = 1.0;
constexpr double kSigma = 1.0;
constexpr double kLjCut = 1.12246;

constexpr double kTemperature = 1.0;
constexpr double kDamping = 1.0;
constexpr double kTimestep = 0.005;
constexpr int kRunSteps = 10000;
constexpr int kDumpEvery = 1000;
constexpr int kThermoEvery = 100;

constexpr int kFibersPerDim = 10;
constexpr double kCell = 11.0;
constexpr double kJitter = 0.05;

void check_lammps_error(void *lmp, const std::string &cmd)
{
  if (lammps_has_error(lmp)) {
    char buffer[512];
    lammps_get_last_error_message(lmp, buffer, sizeof(buffer));
    std::fprintf(stderr, "LAMMPS error after command '%s': %s\n", cmd.c_str(), buffer);
    std::exit(1);
  }
}

void run_command(void *lmp, const std::string &cmd)
{
  lammps_command(lmp, cmd.c_str());
  check_lammps_error(lmp, cmd);
}

void write_data_file(const std::string &path)
{
  const int natoms = kFibers * kBeadsPerFiber;
  const int nbonds = kFibers * (kBeadsPerFiber - 1);
  const int nangles = kFibers * (kBeadsPerFiber - 2);
  const double box = kFibersPerDim * kCell;

  std::mt19937 rng(20240501);
  std::uniform_real_distribution<double> jitter(-kJitter, kJitter);

  std::ofstream out(path);
  if (!out) {
    std::fprintf(stderr, "cannot open %s for writing\n", path.c_str());
    std::exit(1);
  }

  out << "LAMMPS data file: " << kFibers << " fibers of " << kBeadsPerFiber
      << " beads\n\n";
  out << natoms << " atoms\n";
  out << nbonds << " bonds\n";
  out << nangles << " angles\n\n";
  out << "1 atom types\n";
  out << "1 bond types\n";
  out << "1 angle types\n\n";
  out << "0.0 " << box << " xlo xhi\n";
  out << "0.0 " << box << " ylo yhi\n";
  out << "0.0 " << box << " zlo zhi\n\n";

  out << "Masses\n\n";
  out << "1 " << kMass << "\n\n";

  out << "Atoms # molecular\n\n";
  for (int f = 0; f < kFibers; ++f) {
    const int ix = f % kFibersPerDim;
    const int iy = (f / kFibersPerDim) % kFibersPerDim;
    const int iz = f / (kFibersPerDim * kFibersPerDim);
    const double fiber_len = (kBeadsPerFiber - 1) * kBondLength;
    const double x0 = ix * kCell + 0.5 * (kCell - fiber_len);
    const double y0 = (iy + 0.5) * kCell;
    const double z0 = (iz + 0.5) * kCell;

    for (int b = 0; b < kBeadsPerFiber; ++b) {
      const int id = f * kBeadsPerFiber + b + 1;
      const double x = x0 + b * kBondLength + jitter(rng);
      const double y = y0 + jitter(rng);
      const double z = z0 + jitter(rng);
      out << id << " " << (f + 1) << " 1 " << x << " " << y << " " << z << "\n";
    }
  }

  out << "\nBonds\n\n";
  for (int f = 0; f < kFibers; ++f) {
    const int base = f * kBeadsPerFiber;
    for (int b = 0; b + 1 < kBeadsPerFiber; ++b) {
      out << (f * (kBeadsPerFiber - 1) + b + 1) << " 1 "
          << (base + b + 1) << " " << (base + b + 2) << "\n";
    }
  }

  out << "\nAngles\n\n";
  for (int f = 0; f < kFibers; ++f) {
    const int base = f * kBeadsPerFiber;
    for (int b = 0; b + 2 < kBeadsPerFiber; ++b) {
      out << (f * (kBeadsPerFiber - 2) + b + 1) << " 1 "
          << (base + b + 1) << " " << (base + b + 2) << " "
          << (base + b + 3) << "\n";
    }
  }

  if (!out) {
    std::fprintf(stderr, "error while writing %s\n", path.c_str());
    std::exit(1);
  }
}

}  // namespace

int main(int argc, char **argv)
{
  const std::string data_file = "fibers.data";

  write_data_file(data_file);

  void *lmp = lammps_open_no_mpi(argc, argv, nullptr);
  if (!lmp) {
    std::fprintf(stderr, "failed to initialize LAMMPS\n");
    return 1;
  }

  run_command(lmp, "units lj");
  run_command(lmp, "atom_style molecular");
  run_command(lmp, "atom_modify map yes");
  run_command(lmp, "boundary p p p");
  run_command(lmp, "log fibers.log");
  run_command(lmp, "read_data " + data_file);

  run_command(lmp, "special_bonds lj 0.0 1.0 1.0");
  run_command(lmp, "pair_style lj/cut " + std::to_string(kLjCut));
  run_command(lmp, "pair_coeff * * " + std::to_string(kEpsilon) + " " +
                       std::to_string(kSigma));
  run_command(lmp, "bond_style harmonic");
  run_command(lmp, "bond_coeff 1 " + std::to_string(0.5 * kSpring) + " " +
                       std::to_string(kBondLength));
  run_command(lmp, "angle_style harmonic");
  run_command(lmp, "angle_coeff 1 " + std::to_string(kAngleSpring) + " " +
                       std::to_string(kTheta0Deg));

  run_command(lmp, "neighbor 0.3 bin");
  run_command(lmp, "neigh_modify every 1 delay 0 check yes");

  run_command(lmp, "minimize 1.0e-4 1.0e-6 1000 10000");

  run_command(lmp, "velocity all create " + std::to_string(kTemperature) +
                       " 12345 mom yes rot yes dist gaussian");
  run_command(lmp, "fix integrator all nve");
  run_command(lmp, "fix thermostat all langevin " +
                       std::to_string(kTemperature) + " " +
                       std::to_string(kTemperature) + " " +
                       std::to_string(kDamping) + " 48279");
  run_command(lmp, "timestep " + std::to_string(kTimestep));

  run_command(lmp, "thermo " + std::to_string(kThermoEvery));
  run_command(lmp, "dump trajectory all custom " + std::to_string(kDumpEvery) +
                       " fibers.lammpstrj id mol type x y z");
  run_command(lmp, "run " + std::to_string(kRunSteps));

  std::printf("done: %g atoms\n", lammps_get_natoms(lmp));

  lammps_close(lmp);
  return 0;
}

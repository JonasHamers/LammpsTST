# Bead-spring fibers — LAMMPS library programs

Two separate programs, both using the LAMMPS C library interface:

- `initial_conditions.hpp` / `initial_conditions.cpp` — creates the initial
  conditions: 1000 fibers x 9 beads (9000 beads), 8 hookean springs per fiber
  between subsequent beads, 7 angular springs per fiber over every triplet of
  subsequent beads with equilibrium angle pi (180 degrees). Writes
  `fibers.data` and loads it into a LAMMPS instance to verify it.
- `run_simulation.cpp` — runs the simulation: reads `fibers.data`, sets up the
  hookean springs (`bond_style harmonic` with `K = k_spring/2`, since LAMMPS'
  harmonic bond gives F = -2K(r - r0), so K = k_spring/2 yields
  F = -k_spring(r - r0)), angular springs (`angle_style harmonic`,
  `theta0 = 180` degrees), LJ excluded volume, minimization, then
  NVE + Langevin dynamics.

## Parameters

- Initial conditions (`FiberParameters` in `initial_conditions.hpp`): fiber
  count, beads per fiber, bond length, jitter, mass, seed, data file name.
- Simulation (constants at the top of `run_simulation.cpp`): spring constants
  `kSpring` / `kAngleSpring`, angle equilibrium `kTheta0Deg`, temperature,
  damping, timestep, run length.

## Build

Requires a LAMMPS library build (`make mode=shared` in the LAMMPS source tree,
with the MOLECULE package, which is in the default set).

```sh
make LAMMPS_DIR=/path/to/lammps-install
```

where `/path/to/lammps-install` contains `include/lammps/lammps.h` and
`lib/liblammps.so` (or adjust `LAMMPS_DIR` in the `Makefile`).

## Run

```sh
./create_fibers      # writes and verifies fibers.data
./run_fibers         # reads fibers.data, runs minimization + dynamics
```

Outputs: `fibers.data`, `fibers.log`, `fibers.lammpstrj` (trajectory every
1000 steps).

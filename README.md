# Bead-spring fibers — LAMMPS library programs

Two separate programs, both using the LAMMPS C library interface:

- `initial_conditions.hpp` / `initial_conditions.cpp` — creates the initial
  conditions: 1000 fibers of 9 beads each (9000 beads, total fiber length 50,
  bead spacing r0 = 50/8 = 6.25). The middle bead of each fiber is placed at a
  random spot in the middle 200x200 of the box, the other 8 beads are added in
  a straight line along a random in-plane direction with rest length r0, no
  jitter, no overlap checks. Beads landing in the outer 25-wide edge ring
  (outside the main frame) get bead type 2 (frozen boundary beads), all others
  type 1 (mobile). Writes `fibers.data` and loads it into a LAMMPS
  instance to verify it.
- `run_simulation.cpp` — runs the simulation: declares `dimension 2`, reads
  `fibers.data` with non-periodic fixed boundaries in x and y
  (`boundary f f p`; a 2d box must be periodic in z, with z-bounds straddling
  zero and beads at z = 0). Beads of type 2 (those in
  the outer 25-wide edge ring around the 200x200 main frame) are frozen
  (`fix setforce 0`, zero velocities, not time-integrated) and form the
  boundary condition. Beads of type 1 move under hookean springs
  (`bond_style harmonic` with `K = k_spring/2`, since LAMMPS' harmonic bond
  gives F = -2K(r - r0), so K = k_spring/2 yields F = -k_spring(r - r0)),
  angular springs (`angle_style harmonic`, `theta0 = 180` degrees), then
  relaxes the network by energy minimization. No initial velocities and no
  thermostat are used; `run 0` writes the relaxed configuration to
  `relaxed_fibers.lammpstrj`. The beads are kept in the z midplane via
  `fix enforce2d`. There are no pair interactions between beads for now,
  so initial overlaps are harmless (add e.g. `pair_style lj/cut` and
  `special_bonds lj 0.0 1.0 1.0` later if excluded volume is wanted).

## Parameters

- Initial conditions (`FiberParameters` in `initial_conditions.hpp`): fiber
  count, beads per fiber, fiber length, placement region (200), box extension
  (25, giving a 250x250x1 box), mass, seed, data file name. The bead spacing
  r0 follows as `fiber_length / (beads_per_fiber - 1)` via `bead_spacing()`.
- Simulation (constants at the top of `run_simulation.cpp`): spring constants
  `kSpring` / `kAngleSpring`, angle equilibrium `kTheta0Deg`, minimization
  tolerances.

## Build

Requires a LAMMPS library build (`make mode=shared` in the LAMMPS source tree,
with the MOLECULE package, which is in the default set).

```sh
make LAMMPS_DIR=/path/to/lammps-install
```

where `/path/to/lammps-install` contains `include/lammps/library.h` and a
LAMMPS library such as `lib/liblammps.dylib` / `liblammps_serial.dylib` (macOS,
e.g. from `brew install lammps`, use `LAMMPS_DIR=$(brew --prefix)`) or
`lib/liblammps.so` / `liblammps.a` (Linux). The Makefile auto-detects the
library file name; override with `LAMMPS_LIB=...` if needed.

## Run

```sh
./create_fibers      # writes and verifies fibers.data
./run_fibers         # reads fibers.data, runs minimization + dynamics
```

Outputs: `fibers.data`, `fibers.log`, `fibers.lammpstrj` (trajectory every
1000 steps).

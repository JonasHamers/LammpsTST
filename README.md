# Bead-spring fibers in LAMMPS (C++)

Creates 1000 fibers of 9 beads each (9000 beads) and runs LAMMPS dynamics
through the LAMMPS C library interface. Beads within a fiber are connected by
hookean springs, and every triplet of subsequent beads is held at an
equilibrium angle of pi (180 degrees, i.e. straight fibers).

## Model

- 1000 fibers x 9 beads = 9000 atoms, `atom_style molecular`, molecule id = fiber id.
- 8 hookean springs per fiber (`bond_style harmonic`). LAMMPS' harmonic bond is
  `E = K (r - r0)^2`, `F = -2 K (r - r0)`; to get a true hookean spring
  `F = -k_spring (r - r0)`, the code passes `K = k_spring / 2` with
  `r0 = bond_length = 1.0` (LJ units).
- 7 angular springs per fiber (`angle_style harmonic`), `theta0 = 180` degrees = pi,
  with the same angular constant `k_angle` for all triplets.
- Excluded-volume interactions via `pair_style lj/cut` with `special_bonds lj 0.0 1.0 1.0`
  (1-2 pairs excluded to avoid double counting the spring, 1-3 and 1-4 weighted fully).
- Fibers are placed on a 10x10x10 grid so the initial state has no overlaps,
  with small random jitter, then energy-minimized before NVE + Langevin dynamics.

## Tunable parameters

All constants are at the top of `fibers_bead_spring.cpp`:
`kFibers`, `kBeadsPerFiber`, `kBondLength`, `kSpring` (hookean spring constant),
`kAngleSpring`, `kTheta0Deg`, temperature, timestep, and run length.

## Build

Requires a LAMMPS library build (`make mode=shared` in the LAMMPS source tree,
at minimum with the MOLECULE package, which is in the default set).

```sh
cmake -B build -DLAMMPS_LIBRARY=/path/to/liblammps.so
cmake --build build
```

If LAMMPS headers are not in a default include path, add
`-DCMAKE_CXX_FLAGS=-I/path/to/lammps/src` (or `-I/path/to/lammps/include` for
newer layouts).

## Run

```sh
./build/fibers
```

Outputs:

- `fibers.data` - generated LAMMPS data file (atoms, bonds, angles)
- `fibers.log` - LAMMPS log
- `fibers.lammpstrj` - trajectory dump every 1000 steps

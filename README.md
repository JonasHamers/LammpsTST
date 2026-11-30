# Bead-spring fibers — initial configuration generator

Standalone C++ program that creates the initial situation for a bead-spring
fiber model and writes it as a LAMMPS data file. It has no LAMMPS dependency.

## Model

- 1000 fibers x 9 beads = 9000 beads, `atom_style molecular`, molecule id = fiber id.
- 8 hookean springs per fiber between subsequent beads.
- 7 angular springs per fiber over every triplet of subsequent beads, equilibrium
  angle pi (180 degrees, straight fibers).
- Fibers are placed on a cubic grid (no overlaps between fibers) with small
  random jitter to break symmetry, fiber direction along x.

## Files

- `fibers.hpp` — `Vec3`, `FiberSystem` and the generator interface.
- `fibers.cpp` — generator implementation plus `main`, which writes `fibers.data`.
- `in.fibers` — LAMMPS input script that reads `fibers.data` and runs the model:
  hookean springs as `bond_style harmonic` with `K = k_spring/2` (LAMMPS'
  harmonic bond gives F = -2K(r - r0), so K = k_spring/2 yields F = -k_spring(r - r0)),
  angular springs as `angle_style harmonic` with `theta0 = 180` degrees, LJ
  excluded volume, minimization, then NVE + Langevin dynamics.

## Build and run

```sh
g++ -O2 -std=c++17 fibers.cpp -o fibers
./fibers            # writes fibers.data
./fibers out.data   # or any other output path
```

All parameters (fiber count, beads per fiber, bond length, jitter, mass, seed)
are constants at the top of `main` in `fibers.cpp`.

## Run in LAMMPS

```sh
lmp -in in.fibers
```

The spring constants and run settings can be tuned in `in.fibers`
(`bond_coeff`, `angle_coeff`, temperature, timestep, run length).

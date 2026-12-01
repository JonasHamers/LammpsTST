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
  r0 follows as `fiber_length / (beads_per_fiber - 1)` via the `bead_spacing()`
  member function of `FiberParameters`.
- Simulation (constants at the top of `run_simulation.cpp`): spring constants
  `kSpring` / `kAngleSpring`, angle equilibrium `kTheta0Deg`, minimization
  tolerances.

## Build

Requires a LAMMPS library install with headers and a shared/static library
(macOS: `brew install lammps`; the MOLECULE package is included).

### From the terminal

```sh
make lammpsecm
```

The Makefile looks for LAMMPS in `/opt/homebrew` (Apple Silicon Homebrew) and
`/usr/local` by default, and auto-detects the library file name
(`liblammps.dylib` / `liblammps_serial.dylib` / `.so` / `.a`). For a custom
install, override the paths:

```sh
make lammpsecm LAMMPS_DIR=/path/to/lammps-install LAMMPS_LIB=/path/to/liblammps.dylib
```

### From Xcode

The single `CMakeLists.txt` in the repo root generates a native Xcode project
once; all generated files stay inside the disposable, git-ignored `build/`
folder:

```sh
cmake -B build -G Xcode
open build/lammpsecm.xcodeproj
```

Both executables appear as schemes (create_fibers, run_fibers); Cmd+B builds,
Cmd+R runs, and the working directory is the source folder. Never run cmake
without `-B build` (an in-source build scatters generated files into the repo;
delete `CMakeCache.txt`, `CMakeFiles/`, and `lammpsecm.xcodeproj` if that
happened).

## Run

```sh
./create_fibers      # writes and verifies fibers.data
./run_fibers         # reads fibers.data, relaxes the network by minimization
```

When building with CMake/Xcode, the binaries are in `build/create_fibers` and
`build/run_fibers`.

Outputs: `fibers.data`, `fibers.log`, `relaxed_fibers.lammpstrj` (relaxed
configuration).

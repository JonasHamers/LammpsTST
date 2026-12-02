# Bead-spring fibers — LAMMPS library program

A single program built on the LAMMPS C library interface:

- `ecm.hpp` / `ecm.cpp` — the `ECM` class: loads all system parameters from a
  `key = value` text file (`params.txt`, path given as the optional first
  command-line argument), builds the bead positions, bonds, and angles in
  memory (1000 fibers of 9 beads each, 9000 beads, total fiber length 50, bead
  spacing r0 = 50/8 = 6.25). Bead 0 of each fiber starts at a random spot in
  the box and the other 8 beads follow in a straight line along a random
  direction with rest length r0, no jitter, no overlap checks. Beads landing
  in the outer edge ring (a strip of width `fiber_length` around the box) get
  bead type 1 (frozen boundary beads), all others type 2 (mobile).
- `ecm.cpp` (private part) — writes the ECM state to a LAMMPS data file
  (`write_initial_data_file`, every bead gets its own unique atom id,
  molecule id = fiber), opens a LAMMPS instance, loads the data file, and
  verifies it (`setup_lammps_with_initial_state`). The ECM object owns the
  live LAMMPS instance for its whole lifetime.
- `run_simulation.cpp` — runs the simulation on the LAMMPS instance the `ECM`
  constructor already set up. Beads of type 1
  (those in the outer edge ring) are
  frozen (`fix setforce 0`, not time-integrated) and form the boundary
  condition. Beads of type 2 move under hookean springs
  (`bond_style harmonic` with `K = k_spring/2`, since LAMMPS' harmonic bond
  gives F = -2K(r - r0), so K = k_spring/2 yields F = -k_spring(r - r0),
  with the `bond1_*` values from `params.txt`),
  angular springs (`angle_style harmonic`, `theta0 = 180` degrees), then
  relaxes the network by energy minimization. No initial velocities and no
  thermostat are used; `run 0` writes the relaxed configuration to
  `relaxed_fibers.lammpstrj`. The beads are kept in the z midplane via
  `fix enforce2d`. There are no pair interactions between beads for now,
  so initial overlaps are harmless (add e.g. `pair_style lj/cut` and
  `special_bonds lj 0.0 1.0 1.0` later if excluded volume is wanted).

## Parameters

- All system parameters live in `params.txt` (`key = value`, `#` comments,
  unknown keys are an error) and are loaded by the `ECM` constructor:
  `n_fibers`, `n_beads_per_fiber`, `fiber_length`, `sizex`, `sizey`, `sizez`
  (`sizez = 1` means 2d), `seed`, `data_file`. Derived values (bead spacing r0
  = `fiber_length / (n_beads_per_fiber - 1)`, edge extension = `fiber_length`,
  extended box sizes, mass) are computed by the `ECM` class itself.
- Bond types are `BondType` members of the `ECM` class, loaded from
  `bond1_name` / `bond1_k_spring` / `bond1_rest_length` (optional, defaults to
  the bead spacing r0).
- Crosslinks are created by `create_initial_crosslinks()` using the
  `CrosslinkDensityDistributor` (`crosslink.hpp`/`crosslink.cpp`): it gathers
  all bead pairs within `max_crosslink_r`, weights them by the linearly
  distance-decaying probability `p(r) = -(2/max_r^2) r + 2/max_r`, samples
  `round(crosslink_density * n_beads)` pairs (weighted random, Algorithm
  A-Res), and enforces at most `max_crosslinks_bead` crosslinks per bead.
  Each quantized rest length (`crosslink_quant_step` steps up to
  `max_crosslink_r`) becomes its own LAMMPS bond type `cross_0`, `cross_1`,
  ... (types 2, 3, ...) appended to `bond_types` with k = 1.
- Simulation (constants at the top of `run_simulation.cpp`): angle spring
  constant `kAngleSpring`, angle equilibrium `kTheta0Deg`, minimization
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

The `run_fibers` scheme appears; Cmd+B builds,
Cmd+R runs, and the working directory is the source folder. Never run cmake
without `-B build` (an in-source build scatters generated files into the repo;
delete `CMakeCache.txt`, `CMakeFiles/`, and `lammpsecm.xcodeproj` if that
happened).

## Run

```sh
./run_fibers               # builds the ECM, relaxes the network by minimization
./run_fibers myparams.txt  # optional: alternative parameter file
```

When building with CMake/Xcode, the binary is in `build/run_fibers`.

Outputs: `fibers.data`, `fibers.log`, `relaxed_fibers.lammpstrj` (relaxed
configuration).

## Plot the initial and relaxed ECM

Install the plotting dependencies in a virtual environment:

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy matplotlib
python plot_ecm.py
```

Run the plotter from the source directory after the simulation finishes. It reads
`fibers.data` for the initial positions and bond topology, and the last frame of
`relaxed_fibers.lammpstrj` for the relaxed positions. Keep both files from the
same run; bond topology is assumed unchanged. The two panels share axis limits.
Fiber bonds are indianred; crosslinks are cyan with small black-edged endpoint
markers, matching the original ECM diagram. Duplicate bonds are removed before
drawing. Ordinary beads have no separate markers. The current simulation has
no adhesion particle type, so no fuchsia adhesion markers are drawn.
Networks with varying z coordinates use a 3D view.

To save without opening a window, or use different input files:

```sh
python plot_ecm.py --save ecm.png --no-show
python plot_ecm.py --data other.data --trajectory other.lammpstrj
```

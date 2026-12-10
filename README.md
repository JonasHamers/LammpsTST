# LAMMPS ECM fiber simulation

## Combined simulation on another machine

The combined CPM–PDE–ECM build uses the dependency sources in `tst-cpm-pde/vendor`; the original TST checkout is not required. Install a C++17 compiler, make, rsync, pkg-config, Qt development tools (including qmake), Python 3.8 or newer, and a compatible serial LAMMPS library with headers and pkg-config metadata. The bond-deletion implementation accesses LAMMPS internals and has been tested with LAMMPS 30 Sep 2026 Update 1; other versions need validation.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install numpy matplotlib
.venv/bin/python run_combined.py --mcs 100 --stride 10 linux_smoke
```

The first run builds the bundled dependencies and the simulation. Results and build logs are placed in `runs/linux_smoke/`. Omit `--live` on a headless server; plots are saved after the run. Use a new run name each time.

The qmake build detects `liblammps_serial` or `liblammps` through pkg-config. Select a compatible **serial** LAMMPS installation. If it is outside the pkg-config search path, set `PKG_CONFIG_PATH` to the directory containing its `.pc` file. Alternatively, set `LAMMPS_DIR` to the installation prefix, `LAMMPS_LIBDIR` to its library directory if not `LAMMPS_DIR/lib`, and `LAMMPS_LIBRARY` to the library name without `lib` or its extension (defaults to `lammps_serial`). The variables must be present in the environment when running the build or `run_combined.py`; ensure the shared library is also discoverable at runtime.


This project builds bead-spring fiber networks and owns a serial LAMMPS instance
through the C library interface. It provides two workflows: minimization of an
initial network, and a 2D or 3D Brownian test with a growing Gaussian LOX field that
drives new crosslinks.

## Files and responsibilities

| File | Responsibility |
|---|---|
| `ecm.hpp`, `ecm.cpp` | Own the network, load parameters, generate fibers, and coordinate mechanics and crosslink updates. |
| `lammps_engine.hpp`, `lammps_engine.cpp` | Own the serial LAMMPS handle; configure mechanics/integration, resolve live positions, export data, and commit batched bonds. |
| `crosslinks.hpp`, `crosslinks.cpp` | Engine-independent material-pair records, quantization, weighted initialization, and PDE-driven selection through `CrosslinkModel`. |
| `ecm_types.hpp` | Shared authoritative parameter records and `ECMNetworkView`, which borrows network arrays without copying them. |
| `Vec3.hpp` | Cartesian coordinate storage. |
| `run_simulation.cpp` | Select the experiment, request settling/minimization through ECM, generate the test field, and schedule coupling/output. |
| `run_pde_test.py` | Launch the test driver, relay timing messages, and render each completed cycle. |
| `plot_ecm.py` | Parse network output, draw bonds, and provide a standalone initial/minimized comparison. |
| `params_pde_test.txt` | Retained optional copy of the Brownian test settings; select with `--params`. |
| `params.txt` | Active configuration shared by the C++ driver and Python runner; `sizez` selects 2D or 3D. |
| `Makefile`, `CMakeLists.txt` | Alternative terminal and Xcode build routes. |

## Control flow and ownership

`run_simulation.cpp` chooses the parameter-file path, minimization-only or
Brownian-test workflow, settling duration, cycle count, Gaussian field, and
output paths. Physical material/Brownian values still come from the parameter
file. The driver calls ECM operations instead of constructing LAMMPS commands:

```cpp
ECM ecm(paramsPath);
ecm.prepare_simulation(true, 1000);
ecm.reset_timestep();
ecm.run_steps(100);
ecm.create_PDE_crosslinks(field, ecm.params.md_timestep * 100);
ecm.write_snapshot("frames/step_100.data");
```

ECM owns the network arrays and physical parameters, a `LammpsEngine`, and a
`CrosslinkModel`. The engine owns and closes the LAMMPS instance. All raw
library calls, engine command strings, ID-to-storage mapping, coefficient
conversion, data export, and batched special-neighbor rebuilds live in
`lammps_engine.cpp`. Raw engine handles and arbitrary commands are no longer
exposed by ECM.

The crosslink model borrows `ECMParameters` and an `ECMNetworkView`. It owns
only its persistent PDE random stream and a reusable paused-position buffer.
Its position-reader callback is supplied by ECM and delegates to the engine;
it is invoked after field validation and early-exit checks. The model returns
accepted bonds without changing ECM's topology. ECM reserves record storage,
asks the engine to insert the ordered batch, and records each bond only after
its successful insertion. Physical settings remain stored once.

`crosslinks.hpp/.cpp` replace `crosslink_distributor.hpp/.cpp`.
`CrosslinkDensityDistributor` remains the specialized weighted-initialization
helper within the broader crosslink module. The shared types header prevents
circular dependencies; neither crosslink selection nor the driver includes
LAMMPS headers. The Gaussian stays in the test driver so a coupled application
can supply another PDE field through the same ECM interface.

## Build

A C++17 compiler and an installed LAMMPS library with headers are required.
Harmonic molecular bonds/angles require the MOLECULE package; the Brownian test
also requires the BROWNIAN package.

From the project directory:

```sh
make lammpsecm
```

The Makefile searches `/opt/homebrew` and `/usr/local`. Override the installation
when needed:

```sh
make lammpsecm LAMMPS_DIR=/path/to/install LAMMPS_LIB=/path/to/liblammps.dylib
```

For Xcode, generate an out-of-source project:

```sh
cmake -B build -G Xcode
open build/lammpsecm.xcodeproj
```

Build the `run_fibers` target. CMake/Xcode places its executable in the build
tree; pass the actual executable path to the Python runner with `--binary`.
The CMake target loop is retained.

Install the plotting dependencies once:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install numpy matplotlib
```

## Run the Gaussian test in 2D or 3D

```sh
make lammpsecm
.venv/bin/python run_pde_test.py --cycles 100 --output brownian_test
```

The output directory must be new. The runner defaults to `params.txt`
and `run_fibers` beside the script. It accepts `--params`, `--binary`,
`--cycles`, and `--output`; omitted `--cycles` defaults to 100.

Set `sizez = 1` for the existing 2D field-overlay plots. A value greater than
1 selects a 3D Gaussian and 3D network plots with no field background. The
same command runs either case. Choose a new output directory when retrying
a failed run, for example `--output material_pair_test_3d_v2`.

To select the retained 2D example explicitly:

```sh
.venv/bin/python run_pde_test.py --params params_pde_test.txt --cycles 100 --output planar_test
```

The retained 2D example in `params_pde_test.txt` uses:

| Setting | Value |
|---|---|
| Fibers / beads per fiber | 1,000 / 9 |
| Fiber contour length / bead spacing | 50 / 6.25 |
| Interior / extended planar box | 200 × 200 / 300 × 300 |
| Initial crosslinks | 0 (`initial_density = 0` in the 1–1 pair row) |
| Crosslink cap / cutoff / rest-length spacing | 1 per bead / 3 / 0.3 |
| Fiber / crosslink physical stiffness | 200 / 200 |
| Physical bending stiffness / equilibrium angle | 200 / 180 degrees |
| Brownian timestep / thermal energy / drag | 0.01 / 0.01 / 10 |
| Seed | 12345678 |
| Anchoring | Bottom exterior strip fixed; top and sides mobile |

The mechanical and Brownian values follow the TST example discussed during
development. This is not a reproduction of the complete TST model: it retains
this project's geometry sampler and per-bead cap, and contains no cell
adhesions, traction, PDE solver, or implemented MMP degradation.

### Initialization and mechanics

The ECM constructor loads parameters, creates the crosslink model with the
same seed, generates straight fibers, selects initial crosslinks through the
model, and asks the engine adapter to write the initial data and load LAMMPS. Each fiber's first bead is sampled inside the
interior; subsequent beads follow its sampled direction at fixed spacing.
There are no overlap checks or nonbonded pair interactions.

Each material uses its own stretching bond type and bending angle type. Atom
classification is separate from material identity: bead type 1 is frozen according to the boundary flags; type 2 is mobile.
C++ bead indices and topology endpoints are zero-based. `bead_lammps_ids`
maps each bead index to its stable one-based engine ID. LAMMPS may reorder
storage; live coordinates are resolved with `lammps_map_atom()`, never by
treating a bead index as an engine storage index. Fiber membership is stored
in `bead_fiber_indices`, and `fiber_type_indices` stores each fiber's material.
`bead_fiber_type()` follows these two mappings.

Through ECM, the engine adapter reads harmonic stretching and bending settings directly from
`params.fiber_type_parameters`. Crosslink settings live in
`params.crosslink_parameters`; the `crosslink_types` registry contains only
pair indices and rest-length-bin indices. No separate `bond_types` or
`angle_types` coefficient copies are maintained. LAMMPS coefficients
are half the physical stiffnesses: `K = k / 2`. Planar beads remain at z = 0.
The engine integrates only mobile beads using `fix brownian`, with uniform noise,
temperature `md_thermal_energy`, and translational drag `md_drag_coefficient`. No NVE or separate
viscous fix is used alongside it.

Before production, the driver asks ECM to run 1,000 Brownian settling steps and then
conjugate-gradient minimization. The existing minimize command uses energy
tolerance 1e-4, force tolerance 1e-6, at most 10,000 iterations and 100,000
evaluations. The engine adapter preserves these tolerance values and their
argument order. Minimization can stop at
its limits; the fixed settling duration does not guarantee equilibrium.
ECM requests a minimized reference frame from the engine; the driver then
requests production time to be reset to zero.

### Gaussian coupling cycles

Each production cycle:

1. Runs exactly 100 Brownian integration steps.
2. Evaluates the LOX field and selects crosslinks to create.
3. Evaluates the MMP field and selects crosslinks to delete, without changing the network between selections.
4. Removes the selected old bonds and inserts the selected new bonds, with no MD steps between updates.
5. Writes the fields and resulting topology, then signals the Python renderer.

Both selections use the same pre-update network. Deletion frees endpoint capacity
only for the next cycle, and newly created bonds cannot be selected for deletion
until the next cycle. Updates are applied sequentially; if a LAMMPS command
fails, earlier successful changes may remain.

The two Gaussians have peaks at one eighth of the extended box width to either
side of its x midpoint: LOX on the left and MMP on the right. Their other
coordinates are centered. Their shared standard deviation is the smallest
active extended dimension divided by ten. Both peaks increase as
`cycle / cycles`, so changing the cycle count changes their growth rate.

Fields use `[x][y]` in 2D and `[x][y][z]` in 3D, sampled at unit-cell
centers. The driver reuses one field buffer for the two selections.

### PDE-driven crosslink algorithm

The 2D and 3D public overloads validate field dimensions and finite nonnegative
concentrations before calling the shared sampler. Field cells have width 1,
start at coordinate zero, and use `floor(position)` lookup without interpolation.
The upper domain boundary is excluded. Frozen beads inside the field are eligible.

For N in-domain beads, each call makes `floor(N / 2)` trials. It draws a first
bead uniformly with replacement, skips full endpoints, finds nearby beads using
spatial bins sized by the largest enabled cutoff, and draws one neighbor
uniformly. Spatial bins and occupied endpoint pairs use hash tables with
preallocated capacity. Neighbor traversal follows the explicit adjacent-cell
loops and bead insertion order within each bin; it never depends on hash-table
iteration order. Disabled material combinations and neighbors beyond their own
pair's cutoff are excluded before the neighbor draw. Existing fiber
bonds, existing crosslinks, and full second endpoints are rejected after that
neighbor draw. Nonadjacent beads on the same fiber remain eligible. Rejected
trials do not draw replacement neighbors.

For an eligible pair at separation r:

```text
mean_LOX = (C_a + C_b) / 2
r_max = max_distance for the endpoint material pair
g(r) = (2 / r_max) * (1 - r / r_max)
P = 1 - exp(-kappa * mean_LOX * g(r) * duration)
```

The driver uses `crosslink_formation_rate_constant` from the parameter file (currently 4) and
`duration = 100 * md_timestep`.
There is no extra probability multiplier. `expm1` evaluates the exponential
expression accurately for small probabilities. A uniform random value below P
accepts the pair. Zero concentration, duration, rate, or distance factor creates
no bonds.

The sampler selects the closest preallocated rest length for the endpoint
material pair and immediately updates local occupied-pair and endpoint-degree
caches. Accepted bonds are then committed in sampling order as one batch.
Intermediate LAMMPS `create_bonds` commands use `special no`; the final command
uses `special yes`, rebuilding 1–2, 1–3, and 1–4 special-neighbor lists once
before MD resumes. An empty batch performs no insertion or rebuild. This avoids
walking the full network once per accepted bond while preserving sampling,
acceptance probabilities, and endpoint caps.

The standalone `create_crosslink` method still rebuilds immediately. Both
paths append a record only after successful engine insertion. The batch reserves
record storage before inserting any bonds; if a later command fails, it attempts
to rebuild special neighbors for the successful partial batch before propagating
the error.

Call these methods on the simulation thread between completed MD/minimization
operations, after preparing the simulation through ECM:

```cpp
ecm.create_PDE_crosslinks(lox2d, dt * stepsPerCycle);
ecm.create_PDE_crosslinks(lox3d, dt * stepsPerCycle);
```

The Gaussian test driver selects the overload from `sizez`.
The owned engine is serial, not MPI-distributed. RNG state advances across
calls; results are not expected to match NumPy or another C++ library exactly.
Successful bonds remain if a later insertion fails.

### Initial crosslink selection

`CrosslinkDensityDistributor` calculates a separate target for every enabled
material pair:

- Same material A–A: `round(initial_density * N_A)`.
- Different materials A–B: `round(initial_density * (N_A + N_B))`.

Here N counts beads, not fibers, and density counts bonds per bead rather
than incident attachments per bead. Unlisted pairs are disabled.

The sampler enumerates nearby unordered pairs using each material pair's
cutoff and assigns exponential keys `-log(U) / weight`, with the same linearly
decreasing distance weight. It walks a common weighted ordering while meeting
each pair's quota and enforcing a shared total degree cap per bead. This avoids
giving table rows sequential priority. It reports the material pair and unmet
count if the candidate pool or greedy cap filtering prevents completion;
greedy failure is not proof that no other feasible selection exists.

As before, initialization has no individual-fiber or existing-fiber-bond
filter. PDE formation excludes occupied endpoint pairs, but allows nonadjacent
same-fiber beads. Material restrictions are separate from these rules.

Both algorithms use the same material-specific quantization: nearest positive
multiple of `rest_length_step`, clamped to the available bins up to
`floor(max_distance / rest_length_step)`. Midpoint ties round upward.
Lengths are rounded to nine decimal places. Nonintegral cutoff/spacing ratios
are supported, with separations near the cutoff clamped to the final bin.
Stiffness comes from the same material-pair row.

At zero initial density no pairs are enumerated, but registry entries are
still allocated for subsequent PDE formation.

### Output and timing

All files below are relative to the chosen output directory:

| Path | Contents |
|---|---|
| `png/step_100.png`, … | ECM over LOX minus MMP; 3D shows the central z slice at the box base. |
| `frames/step_100.data`, … | Live bead coordinates and topology after both updates. |
| `frames/step_100.field`, `frames/step_100.mmp.field`, … | 2D only: exact x-major LOX and MMP concentration arrays. |
| `frames/step_100.gaussian`, `frames/step_100.mmp.gaussian`, … | 3D only: analytic LOX and MMP field descriptions. |
| `frames/crosslinks.csv` | Step, created crosslinks, deleted crosslinks, and total crosslinks. |
| `fibers.data` | Initial state when the default data-file name is used. |
| `relaxed_fibers.lammpstrj` | Minimized reference positions. |
| `driver.log` | Complete subprocess output, including engine stage timings. |
| `fibers.log`, `log.lammps` | LAMMPS logs. |

The 2D renderer transposes [x][y] fields into image rows [y][x], with a lower-left
origin. Fiber bonds are indianred; crosslinks are cyan with endpoint markers.
Data files carry `Bond Type Labels` (`fiber_1`, `fiber_2`, … and `cross_A_B_bin`),
which the plotters use to distinguish fiber materials from crosslinks. Legacy
files without labels retain the original type-1-fiber convention.

Both renderers show LOX minus MMP on a fixed -1 to 1 scale. Zero retains the
original dark-purple viridis color; positive LOX uses viridis and negative MMP
uses light blue. The difference is a visualization: overlapping concentrations cancel,
while the simulation uses the two separate nonnegative fields. The 3D plot
reconstructs the central z-cell slice from the saved descriptions and draws it
at the box base; it does not display the full 3D concentration volume.

The C++ process reports each MD block and crosslink-call wall time plus driver
elapsed time. The Python process reports PNG rendering and total elapsed time.
Field construction and snapshot writing are outside the MD/crosslink timers.
Rendering can overlap subsequent driver cycles, so stage durations must not
be added to obtain total wall time. A full output pipe can delay the driver.

To save raw cycle snapshots without automatic rendering:

```sh
./run_fibers params.txt --pde-test 100 frames
```

## Other workflows

For construction and minimization without production Brownian cycles:

```sh
./run_fibers
./run_fibers myparams.txt
```

The first command reads the active `params.txt`. Without `--pde-test`, the driver only
constructs and minimizes the network. Both commands write the initial data,
logs, and minimized trajectory in the working directory.

To compare initial and minimized states:

```sh
.venv/bin/python plot_ecm.py --save ecm.png --no-show
.venv/bin/python plot_ecm.py --data other.data --trajectory other.lammpstrj
```

Use matching data and trajectory files with unchanged topology. This plotter
uses the initial data-file bonds for both panels, so it is not the appropriate
tool for visualizing growing topology. The PDE runner instead reads each
cycle's own data file.

## Parameters and remaining interfaces

Input files use `key = value` with optional `#` comments; unknown keys throw.
Geometry, crosslink, boundary, and Brownian settings are documented in
`ECMParameters` in `ecm_types.hpp`; each material is represented by
`FiberTypeParameters`. Crosslink settings/records are declared in `crosslinks.hpp`.

### Fiber material settings

Define consecutive `fiber1_*`, `fiber2_*`, … blocks, with all seven fields in
each block. For example, a single-material configuration is:

```text
fiber1_count                       = 1000
fiber1_length                      = 50.0
fiber1_beads_per_fiber              = 9
fiber1_stretching_stiffness         = 200.0
fiber1_stretching_rest_length       = 6.25
fiber1_bending_stiffness            = 200.0
fiber1_bending_rest_angle           = 180.0
```

For example, append this complete block to add a second material:

```text
fiber2_count                       = 100
fiber2_length                      = 20.0
fiber2_beads_per_fiber              = 5
fiber2_stretching_stiffness         = 100.0
fiber2_stretching_rest_length       = 5.0
fiber2_bending_stiffness            = 50.0
fiber2_bending_rest_angle           = 180.0
```

`count` is the number of fibers of that material; `beads_per_fiber` is the
number in each individual fiber. Counts can be zero, but at least one fiber
must be requested overall. Each fiber needs at least two beads and a positive
length/rest length. Stiffnesses are nonnegative physical constants, converted
to LAMMPS coefficients with `K = k / 2`. Bending angles are in degrees in
`(0, 180]`; 180 gives a straight equilibrium configuration.

Initial fibers are straight with spacing `length / (beads_per_fiber - 1)`.
The stretching rest length is supplied explicitly and can differ from this
spacing. A nonstraight bending rest angle likewise relaxes from a straight
initial configuration. These choices can create initial forces.

The boundary-strip width is the ceiling of the longest configured contour
length. Extended x/y dimensions add two such strips to `sizex`/`sizey`;
3D z does the same, while `sizez = 1` remains the 2D switch. Their names are
unchanged.

LAMMPS stretching bond types 1 through the number of fiber materials represent
those materials; quantized crosslink types follow them. Bending angle types
are indexed by material. Crosslinks use the enabled material-pair rows below.
Boundary mobility remains atom type 1 or 2.

Missing fields, gaps in material indices, unknown fields, and invalid material
properties are rejected before network generation. The old global
`fiber_count`, `fiber_length`, `beads_per_fiber`, `bend_k`, and `bondN_*`
input keys are replaced by the indexed scheme; custom files need migration.

`crosslink_bin_size` remains a parsed compatibility setting with no effect on
either sampler. PDE search-bin width is the largest enabled pair cutoff.
Public bead arrays hold initialization data; live coordinates must be read
from LAMMPS. Public topology records remain synchronized only when managed
through ECM's topology methods.

Both `delete_PDE_crosslinks` overloads select crosslinks for degradation
and the Gaussian test driver calls the appropriate overload. Exact bond deletion
is isolated in `lammps_bond_deletion.cpp`: it validates the complete batch,
marks the selected LAMMPS bond records, then asks LAMMPS to remove them and
rebuild special neighbors once. The existing per-bond command path is retained
for unsupported array layouts; the first fallback prints its specific reason
to standard error. Inconsistent or already-inactive topology is rejected rather
than retried.

This adapter writes internal LAMMPS bond-type arrays exposed by the library
interface; it does not modify or require rebuilding LAMMPS. The fast path is
restricted to serial, non-Kokkos instances and was tested with LAMMPS
30 Sep 2026 Update 1, using both Newton bond settings. Other LAMMPS versions
and configurations require verification. A failure during LAMMPS cleanup may
leave topology inconsistent and ends the run; it must not be retried.

Run the separate integration tests explicitly with `make test-lammps-delete`.
For CMake, build target `lammps_delete_tests`, then run
`ctest --test-dir build -C Debug --output-on-failure` (adjust the configuration
to match your build). Tests require a compatible serial LAMMPS installation.

## Source documentation

C++ files use Doxygen blocks with `@brief`, `@param`, `@return`, and `@note`
as applicable; constructors/destructors document their lifecycle instead of
a return value. Data members use Doxygen member descriptions.
Python modules and functions use NumPy-style docstrings suitable for Sphinx
with the Napoleon extension. Short comments identify the main processing
blocks in each implementation.

Only project-owned source, build, and parameter files are documented here;
third-party packages in `.venv` and generated build/output files are excluded.

### Material-pair crosslink settings

Each parameter file must contain one closed table, which may be empty to
disable all crosslink formation. This is the supplied default:

```text
crosslink_max_per_bead = 1
crosslink_formation_rate_constant = 4.0

[crosslinks]
# material_a  material_b  initial_density  stiffness  max_distance  rest_length_step
1             1           0.0              200.0      3.0           0.3
[/crosslinks]
```

For two materials, replace the table with, for example:

```text
[crosslinks]
# material_a  material_b  initial_density  stiffness  max_distance  rest_length_step
1             1           0.1              200.0      3.0           0.3
2             2           0.1              100.0      2.0           0.2
# Add this row only if links between different materials should also be allowed:
# 1           2           0.05             150.0      2.5           0.25
[/crosslinks]
```

Material numbers refer to `fiber1_*`, `fiber2_*`, etc.; the complete fiber
blocks must also be present. Each unordered pair may appear once: `1 2` and
`2 1` identify the same pair. Unlisted pairs cannot form either initial or
PDE-driven crosslinks. A listed pair with zero initial density is still
enabled for PDE formation.

| Column | Meaning |
|---|---|
| `material_a`, `material_b` | One-based endpoint fiber material numbers. |
| `initial_density` | Initial bonds per material bead for like pairs, or per combined material beads for unlike pairs. |
| `stiffness` | Nonnegative physical crosslink stiffness; LAMMPS uses half this value. |
| `max_distance` | Positive maximum bead separation at formation; also sets the distance probability weight. |
| `rest_length_step` | Positive quantization spacing, no greater than the pair cutoff. |

The endpoint cap and PDE rate remain global and required. The cap counts all
crosslink types attached to each bead. PDE trials remain N/2 per call over the
combined in-domain population; density quotas apply only to initialization.
Invalid rows, duplicate pairs, missing table delimiters, and unknown materials
are rejected before geometry generation.

Custom files must move the old `crosslink_initial_bonds_per_bead`,
`crosslink_stiffness`, `crosslink_max_distance`, and
`crosslink_rest_length_step` values into table rows. These old global keys
are rejected. `crosslink_bin_size` is optional legacy input and remains unused.

Both supplied files use the material-pair format; the active `params.txt`
can be edited independently from the retained 2D example.
The runner defaults to `params.txt`; `params_pde_test.txt` is selected only
with `--params`.

### Topology and coefficient storage

`initial_bead_positions` contains the reference geometry.
`fiber_stretching_pairs` stores two bead indices per stretching interaction;
`fiber_bending_triplets` stores three per bending interaction. Their LAMMPS
types are derived from material membership rather than stored in parallel
per-interaction type arrays. `bead_is_frozen` records mobility independently
of material identity.

`Crosslink` stores its two bead indices and one `crosslink_type_index`.
It stores no duplicate equilibrium length. Its registry entry identifies
the material-pair parameters and quantized bin, from which the coefficient,
rest length, and label are obtained. LAMMPS maintains its own engine
coefficients after configuration.

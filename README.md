# LAMMPS TST

This project integrates a LAMMPS bead-spring extracellular matrix (ECM) into
the Tissue Simulation Toolkit (TST). The combined model uses the TST cellular
Potts model, PDE solver, and adhesions. See [the TST documentation](README.rst)
for the original model targets and toolkit conventions.

## Build and run

The combined model requires a C++17 compiler, make, rsync, pkg-config, Qt
development tools (including qmake), and a compatible serial LAMMPS library
with headers. LAMMPS needs the MOLECULE and BROWNIAN packages. The root
Makefile builds MultiCellDS, XSDE, and libCellShape from the bundled sources
in `vendor/`. It stages the build copies in `lib/`, where TST expects its
dependencies.

```sh
make -j4 combined
./bin/adhesions_102026 data/LammpsTST.par
```

`make bin/adhesions_102026` builds the same model. The default `make` target
also builds the TST example models, which remain individually available
through targets such as `make bin/vessel` and `make bin/sorting`.

qmake checks pkg-config for `liblammps_serial` or `liblammps`. To use a serial
installation outside the default search path, set `PKG_CONFIG_PATH` or export
`LAMMPS_DIR`. Set `LAMMPS_LIBDIR` if the library is outside `LAMMPS_DIR/lib` and
`LAMMPS_LIBRARY` if its name differs from `lammps_serial`. Supply the library
name without `lib` or a file extension. The same settings apply to
`make test-lammps-delete`.

### Run with plotting

The Python launcher calls the same Make target and runs the model in a new
directory under `runs/`. It requires Python 3.8 or newer, NumPy, and Matplotlib.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install numpy matplotlib
.venv/bin/python run_combined.py --mcs 100 --stride 10 combined_example
```

The default configuration is [data/LammpsTST.par](data/LammpsTST.par).
Use `--params` for another parameter file and `--live` to display saved frames
during the run. The launcher writes the effective parameters, logs, raw
snapshots, plots, and summary graphs to the chosen run directory.

## Simulation structure

- `src/models/adhesions_102026.cpp` drives the combined simulation.
- `src/cellular_potts/dish.cpp` initializes the ECM from the shared parameters
  and coordinates ECM mechanics, adhesion updates, and PDE-driven remodeling.
- `src/ecm/` contains fiber sampling, crosslink selection, and the LAMMPS engine
  adapter. `src/adhesions/` contains the TST coupling code.
- `src/parameters/` reads and validates the shared configuration for CPM, PDE,
  adhesions, and ECM.

The combined model uses `sizez = 1`. The ECM code also contains the 3D fiber sampler.

## ECM parameters

Input files use `key = value` with optional `#` comments; unknown keys throw.
Geometry, crosslink, boundary, and Brownian settings are declared in
`src/parameters/simulation_parameters.hpp`; each material is represented by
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

The PDE covers the full `sizex` by `sizey` grid. In 2D, a `midfield`
greater than one restricts CPM cells and the mobile ECM to the same central
region. The LAMMPS box extends from that region by one contour length on each
side, using the longest configured fiber when there are multiple materials.
With `boundary_fix_all = 1`, beads outside the active region are frozen.
With only `boundary_fix_top` or `boundary_fix_bottom` enabled, the corresponding
strip starts at the same active edge.

For example, a 300 × 300 PDE grid with `midfield = 1.5` and `subfield = 1.5`
gives a 200 × 200 active CPM and ECM region. Length-50 fibers make the full
ECM box 300 × 300, so the PDE covers both frozen strips on each axis. A PDE
grid that only partially overlaps a strip provides zero concentration beyond
its own edge.

Fiber starts are sampled inside the active ECM region. Fibers can reach
into the frozen strips by up to their contour length. Changing the PDE size
while keeping the active region the same preserves the initial ECM geometry
relative to that region. In 3D, the ECM uses the full domain as its active
region.

LAMMPS stretching bond types 1 through the number of fiber materials represent
those materials; quantized crosslink types follow them. Bending angle types
are indexed by material. Crosslinks use the enabled material-pair rows below.
Boundary mobility remains atom type 1 or 2.

Missing fields, gaps in material indices, unknown fields, and invalid material
properties are rejected before network generation.

Public bead arrays hold initialization data; live coordinates must be read
from LAMMPS. Public topology records remain synchronized only when managed
through ECM's topology methods.

Exact bond deletion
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

### Material-pair crosslink settings

List enabled material pairs in the same `.par` file as the fiber types.
A pair takes four values in order: initial density, physical spring stiffness,
maximum formation distance, and rest-length step.

```ini
[extracellular matrix]
crosslink_max_per_bead = 1
crosslink_formation_rate_constant = 4.0
crosslink_pair_1_1 = 0.2, 200.0, 3.0, 0.3
```

Material IDs are one-based and refer to `fiber1_*`, `fiber2_*`, and so on.
Every listed material needs a complete fiber definition. A mixed pair can
be enabled with `crosslink_pair_1_2`. Each unordered pair may appear once,
since `1_2` and `2_1` refer to the same pair. Unlisted pairs cannot form
crosslinks. A listed pair with zero initial density can still form
PDE-driven crosslinks.

Initial density counts bonds per bead for like pairs or per combined material
beads for unlike pairs. LAMMPS uses half the supplied physical spring
stiffness. The maximum distance also determines the distance probability
weight, and the rest-length step must be positive and no greater than that
distance. The required global endpoint cap counts all crosslink types
attached to each bead. PDE trials remain N/2 per call over the combined
in-domain population, while density quotas apply only to initialization.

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

The model uses `crosslink_formation_rate_constant` and `ecm_remodeling_duration` from the parameter file.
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

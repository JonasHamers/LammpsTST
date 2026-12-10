> Historical note: This document describes the original CPM–PDE baseline. The project has since added CPM–PDE–ECM integration and adhesions; details below may not describe the current combined simulation.

# CPM–PDE baseline

This standalone CPU baseline uses `src/models/adhesions_102026.cpp` and disables ECM and adhesions. Chemical type 0 is MMP and type 1 is LOX. The sample parameters reproduce the original model settings, including a 200 × 200 grid and its `midfield = 2` central-cell restriction. The grid origin is (0, 0). This does not yet implement the future extended ECM coordinate mapping.

## Dependencies and build

Requires macOS developer tools, Qt with `qmake`, and `rsync`. TST's CPM code also requires CellShape, MultiCellDS, XSDE, and the bundled JSON header. The build script copies the first three dependency sources from `~/TST/lib` into `baseline-dependencies` and builds macOS libraries there; set `TST_ROOT` if TST is elsewhere. It does not modify TST. HOOMD-blue, Muscle3, and ymmsl are not used by this executable.

```sh
./build_baseline.sh
./bin/adhesions_102026 data/cpm_pde_baseline.par
```

Set `graphics = true` in a parameter file for Qt graphics. The executable currently requires generated cells, at least one PDE layer, CPU execution, and adhesions disabled. It prints a final sum for each PDE layer. The sample runs 1,000 CPM steps; initial PDE setup occurs at the relaxation step, followed by 15 reaction-diffusion iterations on subsequent steps, matching the original CPU schedule. The copied upstream code emits compiler warnings.

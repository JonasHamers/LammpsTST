> Historical note: This document describes the original CPM–PDE baseline. The project has since added CPM–PDE–ECM integration and adhesions; details below may not describe the current combined simulation.

# CPM–PDE baseline

This standalone CPU baseline uses `src/models/adhesions_102026.cpp` and disables ECM and adhesions. Chemical type 0 is MMP and type 1 is LOX. The sample parameters reproduce the original model settings, including a 200 × 200 grid and its `midfield = 2` central-cell restriction. The grid origin is (0, 0). This does not yet implement the future extended ECM coordinate mapping.

## Dependencies and build

Requires a C++ compiler, make, Qt with `qmake`, `pkg-config`, `rsync`, and a compatible serial LAMMPS installation. TST's CPM code also requires CellShape, MultiCellDS, XSDE, and the bundled JSON header. The build script copies the bundled dependency sources from `vendor` into `baseline-dependencies` and builds the libraries there. Set `LAMMPS_DIR`, `LAMMPS_LIBDIR`, and `LAMMPS_LIBRARY` for installations without a suitable pkg-config file. It does not modify TST. HOOMD-blue, Muscle3, and ymmsl are not used by this executable.

```sh
./build_baseline.sh
./bin/adhesions_102026 data/cpm_pde_baseline.par
```

Set `graphics = true` in a parameter file for Qt graphics. The executable currently requires generated cells, at least one PDE layer, CPU execution, and adhesions disabled. It prints a final sum for each PDE layer. The sample runs 1,000 CPM steps; initial PDE setup occurs at the relaxation step, followed by 15 reaction-diffusion iterations on subsequent steps, matching the original CPU schedule. The copied upstream code emits compiler warnings.

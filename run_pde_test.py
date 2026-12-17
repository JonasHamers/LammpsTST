#!/usr/bin/env python3
"""Run the 2D or 3D Brownian Gaussian-field experiment and save each cycle frame.

The C++ subprocess writes live network and concentration snapshots. This runner
logs its output, prints timings, and renders frame-ready messages into a separate
png directory. Rendering can overlap subsequent simulation cycles.
"""
import argparse
from pathlib import Path
import subprocess
from time import perf_counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm, colors
from matplotlib.lines import Line2D
import numpy as np

from plot_ecm import read_data, read_fiber_bond_types, _draw_ecm

# Preserve the original viridis zero and positive LOX colors; use light blue for MMP.
viridis = plt.get_cmap("viridis")
signed_concentrations = colors.ListedColormap(
    np.vstack((np.linspace(colors.to_rgba("#b5dfff"), viridis(0.0), 257)[:-1],
               viridis(np.linspace(0.0, 1.0, 257)))),
    name="lox_mmp",
)

def read_gaussian_slice(path, bounds):
    """Reconstruct a 3D Gaussian on the central z cell from its saved description."""
    values = {}
    for line in path.read_text().splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            values[key.strip()] = value.split()
    shape = tuple(int(value) for value in values["shape"])
    center = np.array([float(value) for value in values["center"]])
    sigma = float(values["sigma"][0])
    peak = float(values["peak"][0])
    expected_shape = tuple(int(span) for span in np.diff(bounds, axis=1)[:, 0])
    if (len(shape) != 3 or shape != expected_shape or center.shape != (3,) or
            not np.isfinite(center).all() or not np.isfinite(sigma) or sigma <= 0 or
            not np.isfinite(peak) or peak < 0):
        raise ValueError(f"Invalid Gaussian description: {path}")
    # Limit the surface resolution without loading a full three-dimensional field.
    x = np.arange(0, shape[0], max(1, (shape[0] + 149) // 150))
    y = np.arange(0, shape[1], max(1, (shape[1] + 149) // 150))
    z = shape[2] // 2 + 0.5
    gx = np.exp(-0.5 * ((x + 0.5 - center[0]) / sigma) ** 2)
    gy = np.exp(-0.5 * ((y + 0.5 - center[1]) / sigma) ** 2)
    gz = np.exp(-0.5 * ((z - center[2]) / sigma) ** 2)
    return x + 0.5, y + 0.5, peak * gx[:, None] * gy[None, :] * gz


def save_frame(directory, step, png_directory, dimensions=2):
    """Render LOX minus MMP with the planar network or as a 3D midplane slice.

    Parameters
    ----------
    directory : pathlib.Path
        Directory holding step_N.data and, for 2D, step_N.field files.
    step : int
        Production timestep identifying the matching snapshot files.
    png_directory : pathlib.Path
        Destination for step_N.png; created if necessary.
    dimensions : int, optional
        Simulation dimensionality: 2 (default) or 3, supplied by the driver.

    Returns
    -------
    None
        Saves a 200-dpi PNG and closes its Matplotlib figure.

    Raises
    ------
    OSError
        An input file cannot be read or an output cannot be written.
    ValueError
        The field shape/values or bond endpoint references are invalid.

    Notes
    -----
    Input concentrations use [x][y] indexing; the display transposes them to image rows [y][x].
    Colors show LOX minus MMP on a fixed -1 to 1 scale; overlapping fields cancel.
    In 3D, the field is sampled at the central z cell and shown at the base of the box.
    """
    # Load the matching topology and concentration files before preparing the axes.
    stem = directory / f"step_{step}"
    atoms, bonds, bounds = read_data(stem.with_suffix(".data"))
    fiber_bond_types = read_fiber_bond_types(stem.with_suffix(".data"))
    if dimensions not in (2, 3):
        raise ValueError("Frame dimensions must be 2 or 3")
    if dimensions == 2:
        lox = np.loadtxt(stem.with_suffix(".field"), ndmin=2)
        mmp = np.loadtxt(stem.with_suffix(".mmp.field"), ndmin=2)
        expected = tuple(int(span) for span in np.diff(bounds[:2], axis=1)[:, 0])
        if lox.shape != expected or mmp.shape != expected:
            raise ValueError("Field shape does not match the extended simulation box")
        if (not np.isfinite(lox).all() or not np.isfinite(mmp).all() or
                np.any(lox < 0) or np.any(mmp < 0)):
            raise ValueError("Invalid PDE concentrations")
        field = lox - mmp
    else:
        x_field, y_field, lox = read_gaussian_slice(stem.with_suffix(".gaussian"), bounds)
        x_mmp, y_mmp, mmp = read_gaussian_slice(stem.with_suffix(".mmp.gaussian"), bounds)
        if not np.array_equal(x_field, x_mmp) or not np.array_equal(y_field, y_mmp):
            raise ValueError("LOX and MMP field grids do not match")
        field = lox - mmp
    ids = sorted(atoms)
    index = {atom_id: row for row, atom_id in enumerate(ids)}
    positions = np.array([atoms[key][2:] for key in ids])
    if any(first not in index or second not in index for _, first, second in bonds):
        raise ValueError("Snapshot contains a bond with an unknown endpoint")

    # Overlay current bonds on the transposed unit-cell field and add labels.
    fig, ax = plt.subplots(figsize=(9, 8), layout="constrained",
                           subplot_kw={"projection": "3d"} if dimensions == 3 else {})
    try:
        if dimensions == 2:
            # Use lower-left origin so field cells align with simulation coordinates.
            image = ax.imshow(
                field.T, origin="lower", extent=(*bounds[0], *bounds[1]),
                interpolation="nearest", cmap=signed_concentrations, vmin=-1, vmax=1, zorder=0,
            )
            _draw_ecm(ax, positions, bonds, index, 2, fiber_bond_types)
            count = sum(bond_type not in fiber_bond_types for bond_type, _, _ in bonds)
            ax.set(title=f"ECM — MD step {step}, {count} crosslinks",
                   xlabel="x", ylabel="y", xlim=bounds[0], ylim=bounds[1])
            ax.set_aspect("equal", adjustable="box")
            fig.colorbar(image, ax=ax, label="LOX − MMP (− MMP, + LOX)")
        else:
            # Show the central z slice at the box base so the 3D network remains visible.
            grid_x, grid_y = np.meshgrid(x_field + bounds[0, 0],
                                         y_field + bounds[1, 0], indexing="ij")
            norm = colors.Normalize(vmin=-1, vmax=1)
            cmap = signed_concentrations
            ax.plot_surface(grid_x, grid_y, np.full_like(grid_x, bounds[2, 0]),
                            facecolors=cmap(norm(field)), rcount=150, ccount=150,
                            shade=False, linewidth=0, antialiased=False)
            image = cm.ScalarMappable(norm=norm, cmap=cmap)
            fig.colorbar(image, ax=ax, shrink=0.65,
                         label="LOX − MMP, central z slice (− MMP, + LOX)")
            _draw_ecm(ax, positions, bonds, index, 3, fiber_bond_types)
            count = sum(bond_type not in fiber_bond_types for bond_type, _, _ in bonds)
            ax.set(title=f"ECM — MD step {step}, {count} crosslinks",
                   xlabel="x", ylabel="y", zlabel="z",
                   xlim=bounds[0], ylim=bounds[1], zlim=bounds[2])
            ax.set_box_aspect(bounds[:, 1] - bounds[:, 0])
        ax.legend(handles=[
            Line2D([], [], color="indianred", label="Fiber bonds"),
            Line2D([], [], color="cyan", label="Crosslinks"),
        ], loc="upper right")
        # Save into the dedicated image folder and release the figure even on failure.
        png_directory.mkdir(parents=True, exist_ok=True)
        path = png_directory / f"step_{step}.png"
        fig.savefig(path, dpi=200)
        print(f"Saved {path}", flush=True)
    finally:
        plt.close(fig)

def main():
    """Launch the driver, handle frame messages, and report wall-clock timings.

    Returns
    -------
    None
        Returns after successful subprocess completion and rendering.

    Raises
    ------
    SystemExit
        Command-line arguments, input paths, or output-directory selection are invalid.
    RuntimeError
        The simulation subprocess returns a nonzero exit status.
    OSError
        The subprocess or its files cannot be opened.

    Notes
    -----
    Takes no parameters; reads binary, params, cycles, and output from the command line.
    An exception during processing terminates a still-running subprocess.
    """
    # Resolve project-default paths and validate command-line controls.
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=root / "run_fibers")
    parser.add_argument("--params", type=Path, default=root / "tst-cpm-pde/data/LammpsTST.par")
    parser.add_argument("--cycles", type=int, default=100,
                        help="Number of production cycles (default: 100)")
    parser.add_argument("--output", type=Path, default=Path("pde_test_output"),
                        help="New directory for all run outputs")
    args = parser.parse_args()
    if not 1 <= args.cycles <= 1000000:
        parser.error("--cycles must be from 1 to 1000000")
    # Require existing inputs and a new directory so separate runs remain distinct.
    binary, params, output = (p.resolve() for p in (args.binary, args.params, args.output))
    if not binary.is_file() or not params.is_file():
        parser.error("Build run_fibers first and supply an existing parameter file")
    if output.exists():
        parser.error("--output must be a new directory to keep runs separate")
    output.mkdir(parents=True)
    # Run from the output directory so the driver's relative files stay together.
    command = [str(binary), str(params), "--pde-test", str(args.cycles), "frames"]
    # Measure complete execution including initialization, subprocess work, and PNG rendering.
    run_start = perf_counter()
    with (output / "driver.log").open("w") as log:
        process = subprocess.Popen(command, cwd=output, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True, bufsize=1)
        try:
            # Log every engine line; relay timing messages and render completed snapshots.
            for line in process.stdout:
                log.write(line)
                log.flush()
                if line.startswith(("TIMING ", "LAMMPS crosslink deletion:")):
                    print(line.rstrip(), flush=True)
                elif line.startswith("PDE_FRAME "):
                    frame = line.split()
                    step = int(frame[1])
                    dimensions = int(frame[2]) if len(frame) > 2 else 2
                    png_start = perf_counter()
                    save_frame(output / "frames", step, output / "png", dimensions)
                    print(f"TIMING step {step}: PNG rendering = {perf_counter() - png_start:.6f} s; "
                          f"total elapsed = {perf_counter() - run_start:.6f} s", flush=True)
            # Wait for normal completion after all frame messages have been consumed.
            status = process.wait()
            if status:
                raise RuntimeError(f"Simulation exited with {status}; see {output / 'driver.log'}")
        finally:
            # Close the pipe and stop a subprocess left running by a processing error.
            process.stdout.close()
            if process.poll() is None:
                process.terminate()
                process.wait()
    # Report elapsed wall time separately from the overlapping stage durations.
    print(f"Total run time (including initialization and PNG rendering): "
          f"{perf_counter() - run_start:.6f} s", flush=True)
    print(f"Completed {args.cycles} production cycles. Counts: {output / 'frames/crosslinks.csv'}")

if __name__ == "__main__":
    main()

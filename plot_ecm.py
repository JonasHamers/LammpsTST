#!/usr/bin/env python3
"""Parse ECM output and compare the initial and minimized network states.

Run as a command-line plotter, or import the parsing and drawing helpers from
run_pde_test. NumPy and Matplotlib are required. The comparison view assumes
that the supplied initial topology also applies to the minimized frame.
"""
import argparse
from pathlib import Path

import numpy as np

def read_data(path):
    """Read molecular atom records, bonds, and orthogonal box bounds.

    Parameters
    ----------
    path : pathlib.Path
        LAMMPS data file containing Atoms and Bonds sections.

    Returns
    -------
    tuple[dict, list, numpy.ndarray]
        Atoms keyed by ID as (molecule, type, x, y, z), bonds as (type, first, second), and bounds of shape (3, 2).

    Raises
    ------
    OSError
        The file cannot be read.
    ValueError
        Required sections, counts, bounds, or atom identities are inconsistent.

    Notes
    -----
    Other sections are ignored. Endpoint IDs remain one-based, as stored by LAMMPS.
    """
    # Prepare records and expected section counts.
    atoms, bonds, bounds = {}, [], {}
    expected_atoms = None
    expected_bonds = None
    section = None

    # Stream records while tracking the current LAMMPS data-file section.
    with path.open() as stream:
        for raw in stream:
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue

            # Read header counts/bounds or records from the active section.
            fields = line.split()
            if fields[0].isalpha():
                section = fields[0]
                continue

            if len(fields) == 2 and fields[1] == "atoms":
                expected_atoms = int(fields[0])
            elif len(fields) == 2 and fields[1] == "bonds":
                expected_bonds = int(fields[0])
            elif len(fields) == 4 and fields[2] in ("xlo", "ylo", "zlo"):
                bounds[fields[2][0]] = tuple(map(float, fields[:2]))
            elif section == "Atoms":
                atom_id, molecule, atom_type = map(int, fields[:3])
                if atom_id in atoms:
                    raise ValueError(f"Duplicate atom ID {atom_id} in {path}")
                atoms[atom_id] = (molecule, atom_type, *map(float, fields[3:6]))
            elif section == "Bonds":
                _, bond_type, first, second = map(int, fields[:4])
                bonds.append((bond_type, first, second))

    # Check file completeness before returning data for plotting.
    if not atoms or len(atoms) != expected_atoms or len(bonds) != expected_bonds:
        raise ValueError(f"Missing or incomplete Atoms/Bonds sections in {path}")

    if set(bounds) != {"x", "y", "z"}:
        raise ValueError(f"Missing box bounds in {path}")

    return atoms, bonds, np.array([bounds[axis] for axis in "xyz"])

def read_fiber_bond_types(path):
    """Read the fiber material IDs from a LAMMPS bond-type label map.

    Parameters
    ----------
    path : pathlib.Path
        Initial or live LAMMPS data file with numeric topology IDs.

    Returns
    -------
    set[int]
        IDs labeled fiber_N. Legacy files without a map use fiber type 1.

    Raises
    ------
    OSError
        The file cannot be read.
    ValueError
        A label map exists but contains no fiber material labels.
    """
    # Label maps survive write_data, including snapshots without coefficients.
    labels = {}
    in_labels = False
    found_map = False
    with path.open() as stream:
        for raw in stream:
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue
            if line == "Bond Type Labels":
                found_map = in_labels = True
                continue
            if in_labels:
                fields = line.split()
                if not fields[0].isdigit():
                    break
                labels[int(fields[0])] = fields[1]
    if not found_map:
        return {1}
    fiber_types = {kind for kind, label in labels.items()
                   if label == "fiber" or label.startswith("fiber_")}
    if not fiber_types:
        raise ValueError(f"No fiber material labels in {path}")
    return fiber_types

def read_last_frame(path):
    """Read the last complete frame of an orthogonal LAMMPS trajectory.

    Parameters
    ----------
    path : pathlib.Path
        Text trajectory with id, mol, type, x, y, and z columns.

    Returns
    -------
    tuple[dict, numpy.ndarray, int]
        Atoms keyed by ID, xyz bounds of shape (3, 2), and the final timestep.

    Raises
    ------
    OSError
        The trajectory cannot be read.
    ValueError
        A frame is missing, incomplete, malformed, or uses unsupported box geometry.

    Notes
    -----
    Earlier frames are discarded as the input is streamed.
    """
    # Retain only the most recently completed trajectory frame.
    last = None

    with path.open() as stream:
        def require_line():
            """Read one mandatory line from the enclosing trajectory stream.

            Returns
            -------
            str
                The next input line with surrounding whitespace removed.

            Raises
            ------
            ValueError
                The stream ends before a required frame record.
            """
            line = stream.readline()
            if not line:
                raise ValueError(f"Incomplete trajectory frame in {path}")
            return line.strip()

        # Read each frame in header, bounds, and atom-record order.
        while True:
            header = stream.readline()
            if not header:
                break
            if not header.strip():
                continue
            if header.strip() != "ITEM: TIMESTEP":
                raise ValueError(f"Expected TIMESTEP header in {path}")

            timestep = int(require_line())
            if require_line() != "ITEM: NUMBER OF ATOMS":
                raise ValueError("Expected NUMBER OF ATOMS header")
            count = int(require_line())

            box_header = require_line()
            if not box_header.startswith("ITEM: BOX BOUNDS"):
                raise ValueError("Expected BOX BOUNDS header")
            if any(word in box_header.split() for word in ("xy", "xz", "yz", "abc")):
                raise ValueError("Only orthogonal simulation boxes are supported")
            bounds = np.array(
                [list(map(float, require_line().split())) for _ in range(3)]
            )
            if bounds.shape != (3, 2):
                raise ValueError("Expected three orthogonal box bounds")

            atom_header = require_line().split()
            if atom_header[:2] != ["ITEM:", "ATOMS"]:
                raise ValueError("Expected ATOMS header")

            # Resolve column positions from names rather than assuming dump order.
            columns = atom_header[2:]
            required = ("id", "mol", "type", "x", "y", "z")
            if not set(required).issubset(columns):
                raise ValueError("Trajectory must contain id mol type x y z columns")

            indices = [columns.index(name) for name in required]

            atoms = {}
            for _ in range(count):
                fields = require_line().split()
                values = [fields[index] for index in indices]
                atom_id, molecule, atom_type = map(int, values[:3])
                if atom_id in atoms:
                    raise ValueError(f"Duplicate atom ID {atom_id} in trajectory")
                atoms[atom_id] = (molecule, atom_type, *map(float, values[3:]))

            # Commit a frame only after every atom record has been parsed.
            last = atoms, bounds, timestep

    if last is None:
        raise ValueError(f"No trajectory frames in {path}")

    return last

def _draw_ecm(ax, positions, bonds, index, dimensions, fiber_bond_types=None):
    """Draw stretching bonds and marked crosslinks on an existing axes.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        A 2D or 3D axes matching dimensions.
    positions : numpy.ndarray
        Coordinate rows of shape (bead count, 3).
    bonds : iterable[tuple[int, int, int]]
        Bond type and one-based endpoint IDs.
    index : dict[int, int]
        Mapping from atom IDs to coordinate-row indices.
    dimensions : int
        Number of spatial coordinates to draw: 2 or 3.
    fiber_bond_types : set[int], optional
        Material bond IDs from read_fiber_bond_types; defaults to legacy type 1.

    Returns
    -------
    None
        The supplied axes is modified in place.

    Notes
    -----
    Repeated unordered pairs retain their last type. Non-fiber bond types are crosslinks.
    """
    if fiber_bond_types is None:
        fiber_bond_types = {1}
    # Collapse repeated unordered pairs before separating fibers and crosslinks.
    unique_bonds = {}
    for bond_type, first, second in bonds:
        unique_bonds[tuple(sorted((first, second)))] = bond_type

    for is_crosslink in (False, True):
        segments = [
            positions[[index[first], index[second]], :dimensions]
            for (first, second), bond_type in unique_bonds.items()
            if (bond_type not in fiber_bond_types) == is_crosslink
        ]
        if not segments:
            continue

        # Separate segments with NaNs so one plot call can draw many independent bonds.
        coordinates = np.full((len(segments), 3, dimensions), np.nan)
        coordinates[:, :2, :] = segments
        color = "cyan" if is_crosslink else "indianred"
        ax.plot(
            *coordinates.reshape(-1, dimensions).T,
            "-",
            color=color,
            alpha=1,
            linewidth=0.5,
            marker="." if is_crosslink else "",
            markersize=2 if is_crosslink else 1,
            markerfacecolor=color,
            markeredgecolor="k" if is_crosslink else "white",
            markeredgewidth=0.3 if is_crosslink else 0.2,
            zorder=3,
        )

def plot_comparison(initial, final, bonds, initial_bounds, final_bounds, timestep,
                    fiber_bond_types=None):
    """Create a two-panel comparison with shared spatial limits.

    Parameters
    ----------
    initial : dict
        Initial atoms keyed by ID with (molecule, type, x, y, z) records.
    final : dict
        Minimized atoms with the same IDs, molecule IDs, and types.
    bonds : iterable[tuple[int, int, int]]
        Topology applied to both panels; it must be unchanged between states.
    initial_bounds : numpy.ndarray
        Initial xyz bounds with shape (3, 2).
    final_bounds : numpy.ndarray
        Minimized xyz bounds with shape (3, 2).
    timestep : int
        Trajectory timestep displayed in the minimized-state title.
    fiber_bond_types : set[int], optional
        Material bond IDs from read_fiber_bond_types; defaults to legacy type 1.

    Returns
    -------
    matplotlib.figure.Figure
        Comparison figure; the caller owns saving, display, and closing.

    Raises
    ------
    ValueError
        Atom identities differ or a bond references an unknown atom.

    Notes
    -----
    Varying z coordinates select a 3D projection; otherwise both panels use equal-aspect 2D axes.
    """
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    # Validate matching identities and prepare a common coordinate indexing scheme.
    ids = sorted(initial)
    if set(initial) != set(final):
        raise ValueError("Initial and final atom IDs differ; use files from the same run")
    if any(initial[key][:2] != final[key][:2] for key in ids):
        raise ValueError("Molecule IDs or atom types differ between the two files")

    index = {atom_id: row for row, atom_id in enumerate(ids)}
    for _, first, second in bonds:
        if first not in index or second not in index:
            raise ValueError("A bond references an unknown atom ID")

    positions = [np.array([atoms[key][2:] for key in ids]) for atoms in (initial, final)]

    # Choose the projection from z variation and include both boxes and all positions.
    is_3d = any(np.ptp(points[:, 2]) > 1e-8 for points in positions)
    dimensions = 3 if is_3d else 2
    limits = np.column_stack(
        (
            np.minimum(initial_bounds[:, 0], final_bounds[:, 0]),
            np.maximum(initial_bounds[:, 1], final_bounds[:, 1]),
        )
    )
    for points in positions:
        limits[:, 0] = np.minimum(limits[:, 0], points.min(axis=0))
        limits[:, 1] = np.maximum(limits[:, 1], points.max(axis=0))

    # Draw both states at matching limits and add a shared topology legend.
    fig = plt.figure(figsize=(14, 7), layout="constrained")

    titles = ("Initial ECM", f"Relaxed ECM (step {timestep})")
    for panel, (points, title) in enumerate(zip(positions, titles), start=1):
        ax = fig.add_subplot(1, 2, panel, projection="3d" if is_3d else None)
        _draw_ecm(ax, points, bonds, index, dimensions, fiber_bond_types)
        ax.set(title=title, xlabel="x", ylabel="y", xlim=limits[0], ylim=limits[1])
        if is_3d:
            ax.set(zlabel="z", zlim=limits[2])
            ax.set_box_aspect(np.maximum(limits[:, 1] - limits[:, 0], 1e-8))
        else:
            ax.set_aspect("equal", adjustable="box")
        ax.grid(alpha=0.15)

    legend = [
        Line2D([], [], color="indianred", linewidth=0.5, label="Fiber bonds"),
        Line2D(
            [], [],
            color="cyan",
            linewidth=0.5,
            marker=".",
            markersize=2,
            markerfacecolor="cyan",
            markeredgecolor="k",
            markeredgewidth=0.3,
            label="Crosslinks",
        ),
    ]
    fig.legend(handles=legend, loc="outside lower center", ncol=2, frameon=False)

    return fig

def plot_combined(stem):
    """Plot synchronized CPM, PDE and ECM snapshots from a combined run."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D

    stem = Path(stem)
    atoms, bonds, bounds = read_data(stem.with_suffix(".data"))
    fiber_types = read_fiber_bond_types(stem.with_suffix(".data"))
    cells = np.loadtxt(stem.with_suffix(".cpm"), ndmin=2)
    mmp = np.loadtxt(stem.with_suffix(".mmp"), ndmin=2)
    lox = np.loadtxt(stem.with_suffix(".lox"), ndmin=2)
    if cells.shape != mmp.shape or cells.shape != lox.shape:
        raise ValueError("CPM and PDE snapshot dimensions do not match")
    if not np.isfinite(mmp).all() or not np.isfinite(lox).all():
        raise ValueError("PDE fields must contain finite values")
    ids = sorted(atoms)
    index = {atom_id: row for row, atom_id in enumerate(ids)}
    positions = np.array([atoms[key][2:] for key in ids])
    adhesion_file = stem.with_suffix(".adh")
    adhesion_ids = [int(line) for line in adhesion_file.read_text().splitlines() if line.strip()] if adhesion_file.exists() else []
    missing = [atom_id for atom_id in adhesion_ids if atom_id not in index]
    if missing:
        raise ValueError(f"Adhesion IDs missing from snapshot: {missing[:5]}")
    adhesion_positions = positions[[index[atom_id] for atom_id in adhesion_ids]]
    extent = (0, cells.shape[0], 0, cells.shape[1])
    fig, axes = plt.subplots(1, 2, figsize=(15, 7), layout="constrained")
    for ax, values, label in zip(axes, (mmp, lox), ("MMP", "LOX")):
        image = ax.imshow(values.T, origin="lower", extent=extent, cmap="viridis",
                          interpolation="nearest", zorder=0)
        fig.colorbar(image, ax=ax, label=label + " concentration", shrink=0.8)
        mask = np.ma.masked_where(cells.T <= 0, np.ones_like(cells.T))
        ax.imshow(mask, origin="lower", extent=extent, cmap="Greys", vmin=0,
                  vmax=1, alpha=0.35, interpolation="nearest", zorder=2)
        # Cell boundaries follow differences in the CPM identity lattice.
        from matplotlib.collections import LineCollection
        vertical = np.argwhere(cells[:-1, :] != cells[1:, :])
        horizontal = np.argwhere(cells[:, :-1] != cells[:, 1:])
        segments = [[(x + 1, y), (x + 1, y + 1)] for x, y in vertical
                    if cells[x, y] > 0 or cells[x + 1, y] > 0]
        segments += [[(x, y + 1), (x + 1, y + 1)] for x, y in horizontal
                     if cells[x, y] > 0 or cells[x, y + 1] > 0]
        ax.add_collection(LineCollection(segments, colors="white", linewidths=0.7, zorder=4))
        _draw_ecm(ax, positions, bonds, index, 2, fiber_types)
        if len(adhesion_positions):
            ax.scatter(adhesion_positions[:, 0], adhesion_positions[:, 1],
                       s=4, c="magenta", edgecolors="white", linewidths=0.3, zorder=6)
        ax.set(xlim=bounds[0], ylim=bounds[1], xlabel="x", ylabel="y", title=label)
        ax.set_aspect("equal", adjustable="box")
    fig.suptitle("CPM–PDE–ECM: " + stem.name.replace("step_", "MCS "))
    axes[0].legend(handles=[Patch(facecolor="gray", edgecolor="white", label="Cell"),
                            Patch(facecolor="indianred", label="Fiber"),
                            Patch(facecolor="cyan", label="Crosslink"),
                            Line2D([0], [0], marker="o", color="none", markerfacecolor="magenta",
                                   markeredgecolor="white", markersize=7, label="Adhesion")], loc="upper right")
    return fig


def main():
    """Parse command-line paths, create the comparison, and save or display it.

    Returns
    -------
    None
        Completes normally after closing the figure.

    Raises
    ------
    SystemExit
        Arguments are invalid or an input/rendering error is reported.

    Notes
    -----
    Arguments are read from the process command line; this function takes no parameters.
    """
    # Read plotting paths and optional save/display controls.
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--combined", type=Path, help="Combined snapshot stem, e.g. frames/step_100")
    parser.add_argument("--data", type=Path, default=Path("fibers.data"))
    parser.add_argument("--trajectory", type=Path, default=Path("relaxed_fibers.lammpstrj"))
    parser.add_argument("--save", type=Path, help="Save a figure, e.g. ecm.png or ecm.pdf")
    parser.add_argument(
        "--no-show",
        action="store_true",
        help="Render without opening a window (requires --save)",
    )

    args = parser.parse_args()

    if args.no_show and args.save is None:
        parser.error("--no-show requires --save")

    # Choose the headless backend before importing pyplot when display is disabled.
    if args.no_show:
        import matplotlib

        matplotlib.use("Agg")

    import matplotlib.pyplot as plt

    # Read matching input files, render, and release the figure.
    try:
        if args.combined:
            fig = plot_combined(args.combined)
        else:
            initial, bonds, initial_bounds = read_data(args.data)
            final, final_bounds, timestep = read_last_frame(args.trajectory)
            fig = plot_comparison(initial, final, bonds, initial_bounds, final_bounds, timestep,
                                  read_fiber_bond_types(args.data))

        if args.save:
            fig.savefig(args.save, dpi=200, bbox_inches="tight")
            print(f"Saved {args.save}")

        if not args.no_show:
            plt.show()

        plt.close(fig)
    except (OSError, ValueError, IndexError) as error:
        parser.exit(1, f"error: {error}\n")

if __name__ == "__main__":
    main()

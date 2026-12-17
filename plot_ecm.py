#!/usr/bin/env python3
"""Plot synchronized ECM, CPM, and PDE snapshots."""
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
    x_limits = (min(extent[0], bounds[0, 0]), max(extent[1], bounds[0, 1]))
    y_limits = (min(extent[2], bounds[1, 0]), max(extent[3], bounds[1, 1]))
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
        ax.set(xlim=x_limits, ylim=y_limits, xlabel="x", ylabel="y", title=label)
        ax.set_aspect("equal", adjustable="box")
    fig.suptitle("CPM–PDE–ECM: " + stem.name.replace("step_", "MCS "))
    axes[0].legend(handles=[Patch(facecolor="gray", edgecolor="white", label="Cell"),
                            Patch(facecolor="indianred", label="Fiber"),
                            Patch(facecolor="cyan", label="Crosslink"),
                            Line2D([0], [0], marker="o", color="none", markerfacecolor="magenta",
                                   markeredgecolor="white", markersize=7, label="Adhesion")], loc="upper right")
    return fig


def main():
    """Save or display a combined simulation frame."""
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--combined", type=Path, required=True, help="Combined snapshot stem, e.g. frames/step_100")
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
        fig = plot_combined(args.combined)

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

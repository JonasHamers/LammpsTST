#!/usr/bin/env python3
"""Compare the initial ECM data file with the last relaxed trajectory frame.

Usage:
    python3 plot_ecm.py
    python3 plot_ecm.py --save ecm.png --no-show
    python3 plot_ecm.py --data other.data --trajectory other.lammpstrj

Requires NumPy and Matplotlib. Bond topology is assumed unchanged during the run.
"""

import argparse
from pathlib import Path

import numpy as np


def read_data(path):
    """Return atoms keyed by ID, bond tuples, and xyz bounds from an ECM data file.

    Atom records contain (molecule, type, x, y, z); bond records contain
    (type, first ID, second ID). Reject missing or inconsistent sections.
    """
    atoms, bonds, bounds = {}, [], {}
    expected_atoms = None
    expected_bonds = None
    section = None

    with path.open() as stream:
        for raw in stream:
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue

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

    if not atoms or len(atoms) != expected_atoms or len(bonds) != expected_bonds:
        raise ValueError(f"Missing or incomplete Atoms/Bonds sections in {path}")

    if set(bounds) != {"x", "y", "z"}:
        raise ValueError(f"Missing box bounds in {path}")

    return atoms, bonds, np.array([bounds[axis] for axis in "xyz"])


def read_last_frame(path):
    """Return the final frame as (atoms by ID, xyz bounds, timestep).

    Stream the trajectory without retaining earlier frames. Require orthogonal
    box bounds and id/mol/type/x/y/z columns; reject incomplete frames.
    """
    last = None

    with path.open() as stream:
        def require_line():
            """Read one required frame line, raising ValueError at unexpected EOF."""
            line = stream.readline()
            if not line:
                raise ValueError(f"Incomplete trajectory frame in {path}")
            return line.strip()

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

            # Resolve column positions from the header rather than assuming dump order.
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

            # Replace the previous frame only after every atom record has been read.
            last = atoms, bounds, timestep

    if last is None:
        raise ValueError(f"No trajectory frames in {path}")

    return last


def _draw_ecm(ax, positions, bonds, index, dimensions):
    """Draw fiber bonds and crosslinks in two or three dimensions.

    positions uses row indices, while bond endpoints use atom IDs. index maps
    those IDs to rows. Repeated unordered pairs retain their last bond type.
    """
    # LAMMPS type 1 is a fiber; types 2+ are crosslinks.
    unique_bonds = {}
    for bond_type, first, second in bonds:
        unique_bonds[tuple(sorted((first, second)))] = bond_type

    for is_crosslink in (False, True):
        segments = [
            positions[[index[first], index[second]], :dimensions]
            for (first, second), bond_type in unique_bonds.items()
            if (bond_type > 1) == is_crosslink
        ]
        if not segments:
            continue

        # NaN separators prevent connections between independent bonds and
        # let Matplotlib draw thousands of bonds in a single plot call.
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


def plot_comparison(initial, final, bonds, initial_bounds, final_bounds, timestep):
    """Return a Matplotlib figure comparing matching initial and relaxed networks.

    Verify atom identities and topology, then use shared limits so both panels
    show displacement at the same scale. Varying z coordinates select a 3D view.
    """

    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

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

    # ECM uses a constant z plane for 2D and a larger z extent for 3D.
    is_3d = any(np.ptp(points[:, 2]) > 1e-8 for points in positions)
    dimensions = 3 if is_3d else 2
    # Include both simulation boxes and any positions outside their bounds.
    limits = np.column_stack(
        (
            np.minimum(initial_bounds[:, 0], final_bounds[:, 0]),
            np.maximum(initial_bounds[:, 1], final_bounds[:, 1]),
        )
    )
    for points in positions:
        limits[:, 0] = np.minimum(limits[:, 0], points.min(axis=0))
        limits[:, 1] = np.maximum(limits[:, 1], points.max(axis=0))

    fig = plt.figure(figsize=(14, 7), layout="constrained")

    titles = ("Initial ECM", f"Relaxed ECM (step {timestep})")
    for panel, (points, title) in enumerate(zip(positions, titles), start=1):
        ax = fig.add_subplot(1, 2, panel, projection="3d" if is_3d else None)
        _draw_ecm(ax, points, bonds, index, dimensions)
        ax.set(title=title, xlabel="x", ylabel="y", xlim=limits[0], ylim=limits[1])
        if is_3d:
            ax.set(zlabel="z", zlim=limits[2])
            ax.set_box_aspect(np.maximum(limits[:, 1] - limits[:, 0], 1e-8))
        else:
            ax.set_aspect("equal", adjustable="box")
        ax.grid(alpha=0.15)

    legend = [
        Line2D([], [], color="indianred", linewidth=0.5, label="Fiber bonds (type 1)"),
        Line2D(
            [], [],
            color="cyan",
            linewidth=0.5,
            marker=".",
            markersize=2,
            markerfacecolor="cyan",
            markeredgecolor="k",
            markeredgewidth=0.3,
            label="Crosslinks (types 2+)",
        ),
    ]
    fig.legend(handles=legend, loc="outside lower center", ncol=2, frameon=False)

    return fig


def main():
    """Parse input paths, render the comparison, and optionally save or display it."""
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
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

    if args.no_show:
        # Choose the noninteractive backend before importing pyplot.
        import matplotlib

        matplotlib.use("Agg")

    import matplotlib.pyplot as plt

    try:
        initial, bonds, initial_bounds = read_data(args.data)
        final, final_bounds, timestep = read_last_frame(args.trajectory)
        fig = plot_comparison(initial, final, bonds, initial_bounds, final_bounds, timestep)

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

#!/usr/bin/env python3
"""Plot each cell's area at the saved CPM snapshots of a combined run."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Run directory containing frames/")
    parser.add_argument("--output-dir", type=Path, help="Graph directory (default: RUN/graphs)")
    args = parser.parse_args()
    run = args.run.resolve()
    frames = sorted((run / "frames").glob("step_*.cpm"),
                    key=lambda path: int(path.stem.removeprefix("step_")))
    if not frames:
        parser.error(f"No CPM snapshots found in {run / 'frames'}")

    snapshots = []
    cell_ids = set()
    for frame in frames:
        grid = np.loadtxt(frame, dtype=int, ndmin=2)
        ids, counts = np.unique(grid[grid > 0], return_counts=True)
        areas = {int(cell_id): int(count) for cell_id, count in zip(ids, counts)}
        cell_ids.update(areas)
        snapshots.append((int(frame.stem.removeprefix("step_")), areas))

    output = args.output_dir or run / "graphs"
    output.mkdir(parents=True, exist_ok=True)
    ids = sorted(cell_ids)
    with (output / "cell_area.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["mcs"] + [f"cell_{cell_id}_area_pixels" for cell_id in ids])
        for step, areas in snapshots:
            writer.writerow([step] + [areas.get(cell_id, 0) for cell_id in ids])

    fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
    for cell_id in ids:
        ax.plot([step for step, _ in snapshots],
                [areas.get(cell_id, 0) for _, areas in snapshots],
                label=f"Cell {cell_id}")
    ax.set(xlabel="MCS", ylabel="Cell area (CPM pixels)",
           title="Cell area at saved snapshots")
    ax.grid(alpha=0.25)
    if ids:
        ax.legend()
    else:
        ax.text(0.5, 0.5, "No cells present in saved snapshots",
                ha="center", va="center", transform=ax.transAxes)
    path = output / "cell_area.png"
    fig.savefig(path, dpi=180)
    plt.close(fig)
    print(f"Saved {path}")


if __name__ == "__main__":
    main()

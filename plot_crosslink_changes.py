#!/usr/bin/env python3
"""Plot crosslink totals and observed changes between saved ECM snapshots."""
import argparse
from collections import Counter
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from plot_ecm import read_data, read_fiber_bond_types


def crosslinks(path):
    """Count crosslinks by unordered bead pair, including duplicate bonds."""
    _, bonds, _ = read_data(path)
    fiber_types = read_fiber_bond_types(path)
    return Counter(tuple(sorted((first, second))) for kind, first, second in bonds
                   if kind not in fiber_types)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Run directory containing frames/")
    parser.add_argument("--output-dir", type=Path, help="Graph directory (default: RUN/graphs)")
    args = parser.parse_args()
    run = args.run.resolve()
    frames = sorted((run / "frames").glob("step_*.data"),
                    key=lambda path: int(path.stem.removeprefix("step_")))
    if not frames:
        parser.error(f"No ECM snapshots found in {run / 'frames'}")
    output = args.output_dir or run / "graphs"
    output.mkdir(parents=True, exist_ok=True)

    initial = run / "fibers.data"
    previous = crosslinks(initial) if initial.is_file() else None
    previous_step = 0 if previous is not None else None
    totals = [(0, sum(previous.values()))] if previous is not None else []
    changes = []
    for frame in frames:
        step = int(frame.stem.removeprefix("step_"))
        current = crosslinks(frame)
        totals.append((step, sum(current.values())))
        if previous is not None:
            added = sum((current - previous).values())
            removed = sum((previous - current).values())
            changes.append((previous_step, step, added, removed))
        previous, previous_step = current, step

    with (output / "crosslink_totals.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(("mcs", "total_crosslinks"))
        writer.writerows(totals)
    with (output / "crosslink_changes.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(("start_mcs", "end_mcs", "observed_created_lower_bound", "observed_deleted_lower_bound"))
        writer.writerows(changes)

    fig, axes = plt.subplots(2, 1, figsize=(10, 8), sharex=True, layout="constrained")
    axes[0].plot(*zip(*totals), color="teal", linewidth=1.8)
    axes[0].set_ylabel("Total crosslinks")
    axes[0].set_title("Crosslink total at saved snapshots")
    if changes:
        end = [row[1] for row in changes]
        axes[1].plot(end, [row[2] for row in changes], label="Observed created", color="forestgreen")
        axes[1].plot(end, [row[3] for row in changes], label="Observed deleted", color="firebrick")
        axes[1].legend()
    axes[1].set(xlabel="MCS (end of snapshot interval)", ylabel="Crosslink change",
                title="Crosslink change between snapshots (lower bounds)")
    for ax in axes:
        ax.grid(alpha=0.25)
    path = output / "crosslink_changes.png"
    fig.savefig(path, dpi=180)
    plt.close(fig)
    print(f"Saved {path}")
    if previous_step is not None and not initial.is_file():
        print("No initial fibers.data found; changes start at the first saved snapshot.")


if __name__ == "__main__":
    main()

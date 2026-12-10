#!/usr/bin/env python3
"""Run and render the combined CPM–PDE–ECM simulation."""
import argparse
from datetime import datetime
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
TST = ROOT / "tst-cpm-pde"


def run_command(command, *, cwd, log):
    with log.open("w") as output:
        result = subprocess.run(command, cwd=cwd, stdout=output, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"Command failed (exit {result.returncode}); see {log}")


def run_simulation(command, *, cwd, log, viewer=None):
    with log.open("w") as output:
        with subprocess.Popen(command, cwd=cwd, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True, bufsize=1) as process:
            for line in process.stdout:
                output.write(line)
                if line.startswith("PROGRESS "):
                    output.flush()
                    print(line.rstrip(), flush=True)
                elif line.startswith("FRAME_READY ") and viewer is not None:
                    if viewer.poll() is None:
                        try:
                            viewer.stdin.write(line.split()[1] + "\n")
                            viewer.stdin.flush()
                        except (BrokenPipeError, OSError):
                            print("Live window closed; simulation continues.", flush=True)
                            viewer = None
                    else:
                        print("Live window closed; simulation continues. See live_plot.log for errors.", flush=True)
                        viewer = None
            result = process.wait()
    if result:
        raise RuntimeError(f"Simulation failed (exit {result}); see {log}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--params", type=Path, default=TST / "data/combined_run.par",
                        help="CPM parameter file (default: combined_run.par)")
    parser.add_argument("--mcs", type=int, help="Override the number of CPM steps")
    parser.add_argument("--live", action="store_true", help="Show each saved frame in a live window")
    parser.add_argument("--stride", type=int, help="Save and display a frame every N MCS")
    parser.add_argument("run_name", nargs="?", help="Name of the new directory inside runs/")
    args = parser.parse_args()
    if args.mcs is not None and args.mcs <= 0:
        parser.error("--mcs must be positive")
    if args.stride is not None and args.stride <= 0:
        parser.error("--stride must be positive")
    params = args.params.resolve()
    if not params.is_file():
        parser.error(f"Parameter file not found: {params}")
    python = ROOT / ".venv/bin/python"
    if not python.is_file():
        parser.error(f"Plotting Python not found: {python}; install the project's .venv first")
    run_name = args.run_name or datetime.now().strftime("%Y%m%d_%H%M%S")
    if run_name in ("", ".", "..") or Path(run_name).name != run_name:
        parser.error("run_name must be a single directory name")
    output = ROOT / "runs" / run_name
    try:
        output.mkdir(parents=True, exist_ok=False)
        # Preserve parameter-file-relative inputs when the effective file is copied.
        lines = params.read_text().splitlines()
        rewritten = []
        for line in lines:
            key, sep, value = line.partition("=")
            name = key.strip()
            if sep and name in ("Jtable", "colortable", "ecm_parameter_file"):
                path_value = value.split("#", 1)[0].strip()
                if path_value:
                    input_path = Path(path_value)
                    if not input_path.is_absolute():
                        input_path = (params.parent / input_path).resolve()
                    line = f"{name} = {input_path}"
            if sep and (name == "combined_output_dir" or
                        (name == "storage_stride" and args.stride is not None)):
                continue
            if sep and name == "mcs" and args.mcs is not None:
                line = f"mcs = {args.mcs}"
            rewritten.append(line)
        rewritten.append("combined_output_dir = frames")
        if args.stride is not None:
            rewritten.append(f"storage_stride = {args.stride}")
        effective = output / "parameters.par"
        effective.write_text("\n".join(rewritten) + "\n")
        print(f"Output: {output}", flush=True)
        print("Building combined simulation...", flush=True)
        libs = TST / "baseline-dependencies"
        archives = [libs / "libCellShape/libcellshape.a",
                    libs / "MultiCellDS/v1.0/v1.0.0/libMCDS/mcds_api/libmcds.a",
                    libs / "MultiCellDS/v1.0/v1.0.0/libMCDS/xsde/libxsde/xsde/libxsde.a"]
        if not all(path.is_file() for path in archives):
            run_command([str(TST / "build_baseline.sh")], cwd=TST, log=output / "build.log")
        else:
            run_command(["qmake", "adhesions_102026.pro", f"TST_LIB_DIR={libs}"],
                        cwd=TST / "src", log=output / "qmake.log")
            run_command(["make", "-j4"], cwd=TST / "src", log=output / "build.log")
        viewer = None
        if args.live:
            with (output / "live_plot.log").open("w") as live_log:
                viewer = subprocess.Popen(
                    [str(python), str(ROOT / "live_combined.py"), str(output / "frames")],
                    cwd=output, stdin=subprocess.PIPE, stdout=live_log,
                    stderr=subprocess.STDOUT, text=True, bufsize=1)
            print("Live window started; it updates when a snapshot is saved.", flush=True)
        print("Running simulation...", flush=True)
        try:
            run_simulation([str(TST / "bin/adhesions_102026"), str(effective)],
                           cwd=output, log=output / "simulation.log", viewer=viewer)
        finally:
            if viewer is not None and viewer.stdin is not None:
                try:
                    viewer.stdin.close()
                except BrokenPipeError:
                    pass
        frames = sorted((output / "frames").glob("step_*.data"),
                        key=lambda p: int(p.stem.removeprefix("step_")))
        if not frames:
            raise RuntimeError("The run produced no combined frames; check simulation.log and settings")
        images = output / "plots"
        images.mkdir()
        print(f"Rendering {len(frames)} frames...", flush=True)
        for frame in frames:
            run_command([str(python), str(ROOT / "plot_ecm.py"), "--combined",
                         str(frame.with_suffix("")), "--save", str(images / (frame.stem + ".png")),
                         "--no-show"], cwd=output, log=output / "plot.log")
        print("Plotting crosslink changes...", flush=True)
        run_command([str(python), str(ROOT / "plot_crosslink_changes.py"), str(output)],
                    cwd=output, log=output / "crosslink_plot.log")
        print("Plotting cell area...", flush=True)
        run_command([str(python), str(ROOT / "plot_cell_area.py"), str(output)],
                    cwd=output, log=output / "cell_area_plot.log")
        print(f"Finished. Plots: {images}; graphs: {output / 'graphs'}", flush=True)
    except (OSError, RuntimeError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

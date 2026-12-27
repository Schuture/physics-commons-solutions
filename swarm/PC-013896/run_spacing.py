#!/usr/bin/env python3
"""Regenerate the independent, small-sigma spacing checks, serially.

Start with a one-thread binary as described in solution.md. A separate
output directory is required so the distributed histories stay intact.
"""
import argparse
import os
from pathlib import Path
import subprocess
import time

SIZES = (9, 12, 15)
CHAINS = 12
N_WINDOWS = 2
STEPS = 16


def setup(n, j, pilot_depth=False):
    """Match L, thermalization time, measurement times and flow depth in bare units."""
    A = 18.0 / n
    if pilot_depth and n != 12:
        raise ValueError("The paired depth control uses only the pilot spacing")
    return dict(mode="bodeker", Ns=n, a_g2T=A/3, sigma_a=A/10, dt=.075/A,
                t_therm=60/A, t_meas=24/A, dt_meas=1.5/A,
                tau_cool=1.5 if pilot_depth else 1.6875/A**2,
                dtau_cool=.046875, cool_fast=0, tau_cal=0, n_confs=N_WINDOWS,
                n_simpson=1, imp_B=1, mode_E=1, seed=13896000 + 100*n + j)


def basename(n, j, pilot_depth=False):
    prefix = "pilot_depth_" if pilot_depth else ""
    return f"{prefix}N{n:02d}_chain{j:02d}"


def run_chain(binary, out, n, j, pilot_depth=False):
    stem = out / basename(n, j, pilot_depth)
    data, log = stem.with_suffix(".csv"), stem.with_suffix(".txt")
    if data.exists() and log.exists():
        print("Keeping existing", stem.name, flush=True)
        return
    args = setup(n, j, pilot_depth)
    start = time.monotonic()
    print(f"{time.asctime()}  Starting {stem.name}, seed {args['seed']}", flush=True)
    cmd = [str(binary)]
    for key, val in args.items():
        cmd += ["--" + key, str(val)]
    cmd += ["--out", str(data)]
    res = subprocess.run(cmd, check=True, text=True, stdout=subprocess.PIPE,
                         env=dict(os.environ, OMP_NUM_THREADS="1", OMP_DYNAMIC="FALSE"))
    lines = res.stdout.splitlines()
    if (not data.is_file() or "threads=1" not in lines[0] or
            len(data.read_text().splitlines()) != 2 + N_WINDOWS*(STEPS + 1)):
        raise RuntimeError(f"Incomplete data from {stem.name}")
    # Remove machine timings. All physical diagnostics remain in the log.
    log.write_text("\n".join(line for line in lines if not line.startswith("# wall_s=")) + "\n")
    print(f"{time.asctime()}  {stem.name} finished in {time.monotonic()-start:.1f}s", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--sizes", type=int, nargs="+", default=SIZES, choices=SIZES)
    parser.add_argument("--first", type=int, default=1)
    parser.add_argument("--last", type=int, default=CHAINS)
    parser.add_argument("--only-pilot-depth", action="store_true",
                        help="Repeat the A=1.5 measurements only at the original pilot depth")
    opt = parser.parse_args()
    if opt.output.resolve() == (Path(__file__).resolve().parent / "inputs" / "spacing"):
        raise ValueError("Choose an empty output directory separate from the archived inputs")
    opt.output.mkdir(exist_ok=True, parents=True)
    for j in range(opt.first, opt.last+1):
        if not opt.only_pilot_depth:
            for n in opt.sizes:
                run_chain(opt.binary.resolve(), opt.output, n, j)
        if 12 in opt.sizes:
            run_chain(opt.binary.resolve(), opt.output, 12, j, pilot_depth=True)


if __name__ == "__main__":
    main()

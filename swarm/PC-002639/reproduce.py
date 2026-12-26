"""Rebuild the tables, run tests and redraw the figures, serially."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

BASE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--with-sos",
        action="store_true",
        help="also rerun the slower, dimensionless lattice calculations",
    )
    args = parser.parse_args()
    env = os.environ.copy()
    for name in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "BLIS_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "NUMBA_NUM_THREADS",
    ):
        env[name] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    jobs = [
        "two_hop_dw.py",
        "velocity_audit.py",
        "nucleation_pathways.py",
        "crossover_phase_diagram.py",
        "spatial_checks.py",
        "verify.py",
        "make_figures.py",
    ]
    if args.with_sos:
        jobs.append("run_sos.py")
    for job in jobs:
        print(f"\nReproducing {job}", flush=True)
        subprocess.run([sys.executable, "-u", str(BASE / job)], cwd=BASE, check=True, env=env)
    print("All requested calculations and numerical checks passed.")


if __name__ == "__main__":
    main()

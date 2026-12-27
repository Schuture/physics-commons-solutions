#!/usr/bin/env python3
"""Run optional independent checks and numerical examples serially.
The proof is checked by verify.py. No optimizer is needed by verify.py.
"""

import argparse
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TESTS = [
    "geometry",
    "claims",
    "mass",
    "diagonal",
    "search/diagonal_tests",
    "search/green",
    "search/stability",
    "search/loggrid",
    "search/contact",
    "audit",
    "search/blocks",
    "search/gff",
    "search/wick_test",
    "search/tube",
    "search/endpoint",
    "search/zero_test",
    "search/perturb",
    "search/interpolate",
    "search/jets",
    "search/power",
    "search/center",
    "search/lightcone",
    "search/twist",
    "search/average",
    "search/abel",
    "search/finite_spin",
    "search/fermion",
    "search/mellin",
    "search/rigidity",
    "search/filter_pair",
    "search/crossed_family",
    "search/damped",
]


def run(test, write):
    env = dict(os.environ)
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[name] = "1"
    print("Running", test, flush=True)
    result = subprocess.run(
        [sys.executable, "-B", test + ".py"],
        cwd=HERE,
        env=env,
        stdout=subprocess.PIPE,
    )
    outfile = HERE / "output" / (Path(test).name + ".txt")
    if result.returncode:
        print(result.stdout.decode())
        result.check_returncode()
    if write:
        outfile.write_bytes(result.stdout)
    elif outfile.is_file() and outfile.read_bytes() != result.stdout:
        print("Text differs from reference. Numerical diagnostics can depend on the platform.")
        print(result.stdout.decode())
    print("Completed", test, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="refresh diagnostic logs in output/")
    args = parser.parse_args()
    for test in TESTS:
        run(test, args.write)
    print("All diagnostic scripts finished")

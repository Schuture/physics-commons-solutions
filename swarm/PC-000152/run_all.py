#!/usr/bin/env python3
"""
Master reproduction script for PC-000152:
Origin of the Higgs superpotential mass in weak-scale supersymmetry.

Single-command reproduction (strictly single-core):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-000152/run_all.py
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = [
    HERE / "analytical_theorem.py",
    HERE / "rge_2loop.py",
    HERE / "global_certification.py",
    HERE / "model_comparison.py",
]


def main():
    t0 = time.time()
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    for script in SCRIPTS:
        print("\n" + "=" * 76)
        print(f"RUNNING: {script.name}")
        print("=" * 76)
        ts = time.time()
        subprocess.run([sys.executable, str(script)], check=True, env=env)
        print(f"COMPLETED {script.name} in {time.time() - ts:.1f}s")
    print("\n" + "=" * 76)
    print(f"ALL MODULES PASSED AND REPRODUCED in {time.time() - t0:.1f}s")
    print("Outputs written to submission/PC-000152/data/")
    print("=" * 76)


if __name__ == "__main__":
    main()

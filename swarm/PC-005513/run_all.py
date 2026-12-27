"""
Master reproduction script for PC-005513.
Runs all three parts sequentially on <=2 CPU threads and checks all self-tests.

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 submission/PC-005513/run_all.py
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMBA_NUM_THREADS"] = "2"

import sys
import time
import subprocess

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

def main():
    t0 = time.time()
    steps = [
        ("Self-test data tables & baryonic potentials", "data_tables.py"),
        ("Part 1: 3D orbit-integrated Jeans-bias decomposition + Gaia DR3 cross-check", "part1_jeans_bias.py"),
        ("Part 2: Correlated-covariance outer-slope recalibration & Nov-Dec 2026 tension", "part2_covariance_slope.py"),
        ("Part 3: 6-profile joint disk + enclosed-mass halo-tracer Bayesian inference", "part3_halo_joint_fits.py"),
    ]
    for label, fname in steps:
        print(f"\n{'='*76}\nRUNNING: {label} ({fname})\n{'='*76}", flush=True)
        ts = time.time()
        subprocess.run([sys.executable, os.path.join(SCRIPT_DIR, fname)], check=True)
        print(f"FINISHED {fname} in {time.time() - ts:.1f}s", flush=True)
    print(f"\nALL PARTS COMPLETE in {time.time() - t0:.1f}s.")

if __name__ == "__main__":
    main()

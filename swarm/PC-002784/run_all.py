#!/usr/bin/env python3
"""
Master reproduction script for PC-002784:
  "Physical origin and intrinsicness of the scaling correlation between
   galactic dark-matter core radii and luminous scale lengths"

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py
"""
import os
import sys
import time
import subprocess


def main():
    t0 = time.time()
    here = os.path.dirname(os.path.abspath(__file__))
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    scripts = [
        "halo_models.py",
        "verify_self_checks.py",
        "fit_sparc.py",
        "analyze_intrinsic.py",
        "mock_injection.py",
        "mock_revision_checks.py",
    ]
    for s in scripts:
        print(f"\n{'=' * 72}\nRunning {s}\n{'=' * 72}", flush=True)
        cmd = [sys.executable, os.path.join(here, s)]
        subprocess.run(cmd, check=True, env=env)
    print(f"\nAll PC-002784 scripts completed successfully in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()

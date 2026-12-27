"""
Master one-command reproducible driver for PC-003221:
  Origin of the ~1 TeV spectral break in the Galactic cosmic-ray all-electron spectrum.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=2 \
      python3 submission/PC-003221/run_all.py

Runs:
  0. Offline cached data verification (CRDB v4.2 + CALET 2023 Table I 7-column systematics + H.E.S.S. 2024 + LHAASO 2025)
  1. Part I: Pure propagation break no-go bounds (escape-to-cooling, exact Jones-KN, two-zone PDE) + convergence
  2. Part II: Multi-experiment profile-likelihood comparison of source breaks/cutoffs + Thoudam (2024) benchmark + systematic sweep
  3. Part III: Exact KN 3D Green's function nearby-catalog bounds + N_MC<=40,000 Numba stochastic ensembles + convergence
"""
import os
import sys
import time

# Enforce <=2 threads even if caller omitted env vars
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from fetch_data import verify_cached
from part1_propagation import run_part1
from part2_source_models import run_part2
from part3_stochastic import run_part3


def main():
    t0 = time.time()
    print("=== Step 0: Verifying cached datasets ===")
    verify_cached()
    print(f"\n=== Step 1: Running Part I (t={time.time()-t0:.1f}s) ===")
    run_part1()
    print(f"\n=== Step 2: Running Part II (t={time.time()-t0:.1f}s) ===")
    run_part2()
    print(f"\n=== Step 3: Running Part III (t={time.time()-t0:.1f}s) ===")
    run_part3()
    print(f"\n=== ALL PARTS COMPLETE in {time.time()-t0:.1f}s ===")


if __name__ == "__main__":
    main()

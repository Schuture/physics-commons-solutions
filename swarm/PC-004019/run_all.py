#!/usr/bin/env python3
"""
Master deterministic offline reproduction entry point for PC-004019.
Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py
"""
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)

import frb_model
import run_analysis
import make_figures
import run_extended_checks


def main():
    t0 = time.time()
    print("\n================ STEP 1: MODEL MATHEMATICAL SELF-TESTS ================")
    frb_model.run_self_tests()

    print("\n================ STEP 2: FULL BAYESIAN ABLATION, HOLDOUT, SBC & CONVERGENCE ================")
    run_analysis.run_all_analysis()

    print("\n================ STEP 3: GENERATE SUMMARY FIGURES ================")
    make_figures.make_all_figures()

    print("\n================ STEP 4: INDEPENDENT ALGORITHMIC, n_d/GAMMA, & N=266 SCALING CHECKS ================")
    run_extended_checks.run_all_extended()
    print(f"\nALL PC-004019 STEPS COMPLETE in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()

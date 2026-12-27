#!/usr/bin/env python3
"""
Master reproduction entry point for PC-007595.
Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-007595/run_all.py
Pass --rebuild-tables to also recompute rn_greybody_table.npz and hdm_sm_kernels.npz from scratch.
"""
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)

import detector_models
import run_part1_schwarzschild
import run_part2_quasiextremal
import make_figures


def main():
    t0 = time.time()
    if "--rebuild-tables" in sys.argv:
        import build_tables
        build_tables.build_rn_greybody_table()
        build_tables.build_hdm_sm_kernels()

    print("\n================ STEP 1: DETECTOR CALIBRATION ================")
    detector_models.validate_detectors()

    print("\n================ STEP 2: PART I (4D SCHWARZSCHILD) ================")
    run_part1_schwarzschild.run_convergence_and_save()

    print("\n================ STEP 3: PART II (QUASI-EXTREMAL RN & 5D BULK) ================")
    run_part2_quasiextremal.run_part2()

    print("\n================ STEP 4: GENERATE FIGURES ================")
    make_figures.make_all_figures()
    print(f"\nALL STEPS COMPLETE in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Master Reproduction Runner for PC-003162
========================================
Reproduces all three stages of PC-003162 in one command (<= 2 CPU cores):
  - Stage 1: 2D (v, mu) Rosenbluth-Landau Coulomb + Ambipolar (J_||=0) + Exact
             Kennel (1966) Oblique/Parallel Whistler + Quasilinear Marginal-Stability
             Verification & Convergence up to (160, 128) (coulomb_whistler_fp.py)
  - Stage 3: Live NASA CDAWeb Wind (1 AU, N=25,768) + PSP (20-55 R_sun, N=46,457
             + 4,106 SPAN-E PAD scans) Observational Processing (validate_wind_psp.py)
  - Stage 2: Full Dimensionless Regime Diagram in (Kn_T, beta_{e||}, e Phi/T_e),
             Continuous Crossover Fit, Cattell+2022 ~28 R_sun 2x2 Factorial Ablation,
             and Quantitative Model-vs-Wind/PSP Validation (regime_diagram_and_28Rs.py)

Usage:
    OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 submission/PC-003162/run_all.py
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import sys
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import coulomb_whistler_fp
import validate_wind_psp
import regime_diagram_and_28Rs


def main():
    t0 = time.time()
    coulomb_whistler_fp.run_stage1_verification()
    validate_wind_psp.run_stage3_observations()
    regime_diagram_and_28Rs.run_stage2()
    print(f"\nALL PC-003162 STAGES COMPLETED SUCCESSFULLY in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()

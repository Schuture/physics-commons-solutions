#!/usr/bin/env python3
"""
Master Reproduction Script for PC-000484:
Microscopic Origin of 1/f Magnetic Flux Noise in Superconducting Circuits.

Exact command to reproduce all results, convergence tables, and limiting checks:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 reproduce_all.py
"""
import os, sys, time
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from nogo_bounds import run_nogo_bounds
from dft_o2_lattice import run_dft_lattice_and_diffusion
from verify_st_L48 import run_st_L48_check
from unified_multidecade import run_unified_multidecade

def main():
    t0 = time.time()
    out_dir = os.path.join(HERE, "data")
    os.makedirs(out_dir, exist_ok=True)
    print("=========================================================================")
    print(" PC-000484: Reproducing all analytical bounds, DFT O2/Al2O3 MC/paramagnon")
    print(" finite-size scaling (L=16..64), and exact 2^K multi-decade synthesis")
    print("=========================================================================")
    run_nogo_bounds(out_dir)
    d2 = run_dft_lattice_and_diffusion(out_dir)
    run_st_L48_check(out_dir)
    run_unified_multidecade(out_dir, dft_diffusion_json=d2)
    print(f"\nALL PC-000484 MODULES VERIFIED & COMPLETED IN {time.time() - t0:.1f} s.")

if __name__ == "__main__":
    main()

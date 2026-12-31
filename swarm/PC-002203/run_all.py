#!/usr/bin/env python3
"""
Single reproducible entry point for PC-002203:
"Mantle distribution of enriched and radiogenic-lead sources sampled by oceanic hotspots"

Reproduces:
  - Optional rebuild of `tomo_ulvz_compact.npz` from pinned public GitHub sources via
    `build_tomo_ulvz.py` if the bundled `.npz` file is absent.
  - Part 1 (`run_spatial_stats.py`): 100,000-rotation SO(3) convergence ladder, exact
    180-step latitude-preserving zonal shifts, 12 S-wave + 3 P-wave tomography models,
    Atlas of the Underworld slabs, sampling-controlled ULVZs, partial correlations, and
    Stracke et al. (2022) 4,549-sample OIB robustness.
  - Part 2 (`run_physical_model.py`): 5 exact analytical limits, dt=50..2.5 Myr convergence
    table, Model M2b regime map, nested 6-model Monte Carlo comparison, fair M1/M3 controls,
    matched-draw factorial decomposition separating melting vs. entrainment vs. transport vs.
    retention, and 5-seed (20,000-draw) matched-prior MTZ trapping ratio checks under both
    linear and log-uniform C_ent priors.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py
"""
import os, sys, subprocess, time

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

BASE_DIR = os.path.dirname(os.path.abspath(__file__))

def main():
    t0 = time.time()
    print("=" * 78)
    print("PC-002203 REPRODUCTION PIPELINE (Part 1: Spatial Stats + Part 2: Physical Model)")
    print("=" * 78)
    npz_path = os.path.join(BASE_DIR, "tomo_ulvz_compact.npz")
    if not os.path.isfile(npz_path):
        print("\n>>> tomo_ulvz_compact.npz not found; rebuilding via build_tomo_ulvz.py ...")
        subprocess.run([sys.executable, os.path.join(BASE_DIR, "build_tomo_ulvz.py")], check=True)
    for script in ["run_spatial_stats.py", "run_physical_model.py"]:
        path = os.path.join(BASE_DIR, script)
        print(f"\n>>> Running {script} ...")
        subprocess.run([sys.executable, path], check=True)
    print("\n" + "=" * 78)
    print(f"ALL ANALYSES COMPLETED SUCCESSFULLY in {time.time() - t0:.1f}s")
    print("=" * 78)

if __name__ == "__main__":
    main()

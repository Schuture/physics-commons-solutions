#!/usr/bin/env python3
"""
Single reproducible entry point for PC-002203:
"Mantle distribution of enriched and radiogenic-lead sources sampled by oceanic hotspots"

Reproduces all empirical spatial statistics (Part 1, including 100,000-rotation SO(3)
convergence ladder, 180-step latitude-preserving zonal shifts, 12 S-wave + 3 P-wave
tomography models, Atlas of the Underworld slabs, sampling-controlled ULVZs, and Stracke
et al. 2022 4,549-sample OIB robustness) AND all quantitative physical model discrimination
(Part 2, including 5 exact analytical limits, dt=50..2.5 Myr convergence table, Model M2b
regime map, and 4,000-draw deterministic Monte Carlo prior sensitivity across 6 nested models M1-M4).

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-002203/run_all.py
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
    for script in ["run_spatial_stats.py", "run_physical_model.py"]:
        path = os.path.join(BASE_DIR, script)
        print(f"\n>>> Running {script} ...")
        subprocess.run([sys.executable, path], check=True)
    print("\n" + "=" * 78)
    print(f"ALL ANALYSES COMPLETED SUCCESSFULLY in {time.time() - t0:.1f}s")
    print("=" * 78)

if __name__ == "__main__":
    main()

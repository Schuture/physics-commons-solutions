#!/usr/bin/env python3
"""
Master reproduction script for PC-003864.
Runs from compact verified unit-level datasets in submission/PC-003864/data/:
  1. Synthetic ground-truth, analytical-gradient, Jensen-bias, and unit-invariance checks
  2. Full 3D (d_min, c_min, N_min) x 6 fluctuation models across UK, France, US (ODIAC 1km + GRACED 0.1 deg)
  3. Two-term estimator-shift decomposition, smooth curvature test, and base LOCO cross-system prediction
  4. Granularity coarsening (UK LTLA, FR EPCI), methodological variants, bootstrap SEs, and 2x grid refinement
  5. Regime-robustness atlas, matched-weighting LOCO, cross-granularity & zero-shot micro transfer
  6. Publication figures

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-003864/reproduce_all.py [--skip-fine]
"""
import os, sys, subprocess, time

BASE = os.path.dirname(os.path.abspath(__file__))


def run_step(cmd, title):
    print(f"\n==================== {title} ====================", flush=True)
    t0 = time.time()
    subprocess.run(cmd, check=True)
    print(f"[DONE] {title} ({time.time() - t0:.1f}s)", flush=True)


if __name__ == "__main__":
    skip_fine = "--skip-fine" in sys.argv
    py = sys.executable
    run_step([py, os.path.join(BASE, "scaling_models.py")], "Step 1: Synthetic & Gradient Verification")
    run_step([py, os.path.join(BASE, "run_boundary_cube.py"), "all"], "Step 2: 3D Boundary Cubes (UK, FR, US)")
    run_step([py, os.path.join(BASE, "predictive_theory.py")], "Step 3: Two-Term Estimator Identity & Base LOCO")
    run_step([py, os.path.join(BASE, "run_robustness_and_convergence.py"), "gran"], "Step 4a: Granularity Coarsening (UK LTLA, FR EPCI)")
    run_step([py, os.path.join(BASE, "run_robustness_and_convergence.py"), "var"], "Step 4b: Methodological & Extraction Variants")
    run_step([py, os.path.join(BASE, "run_robustness_and_convergence.py"), "boot"], "Step 4c: Pairs & Spatial-Block Bootstrap CIs")
    if not skip_fine:
        run_step([py, os.path.join(BASE, "run_robustness_and_convergence.py"), "fine"], "Step 4d: 2x Finer Threshold-Grid Convergence")
    run_step([py, os.path.join(BASE, "cross_system_and_regimes.py")], "Step 5: 3D Regime Atlas & Matched Cross-System Prediction")
    run_step([py, os.path.join(BASE, "make_figures.py")], "Step 6: Figures")
    print("\nALL PC-003864 REPRODUCTION STEPS COMPLETED SUCCESSFULLY!")

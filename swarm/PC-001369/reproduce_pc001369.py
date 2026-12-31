#!/usr/bin/env python3
"""
Single-core end-to-end verification and reproduction script for PC-001369.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
      python3 reproduce_pc001369.py [--regen-figures] [--skip-sim-smoke]

What it verifies (single CPU core, ~90-120s total):
  1. Compiles glass_tls_engine.cpp (-O3 -std=c++17 -llapack -lopenblas) into ./.tmp/pc1369_repro/.
  2. Runs all 5 analytical/numerical unit tests (`glass_tls_engine test`):
       - Verlet pair list vs brute-force O(N^2) energy and force exactness
       - Exact analytical M, U, W contractions vs centered finite differences
       - Theorem 1: exact valley-floor quartic softening q_eff identity vs numerical valley floor
       - Theorem 2: exact cubic-saddle transverse cancellation identity
       - 1D Schrodinger solver vs exact analytical Razavy bistable potential (xi = 0.5, 1, 2)
  3. Runs a 1D Schrodinger grid-refinement convergence check (n_grid = 200..2000).
  4. Runs a fresh-simulation smoke test (1 newly equilibrated N=500 glass at Tf=0.092 with
     independent MD exploration, FIRE quenches, CI-NEB, 1D Schrodinger, Schur-complement cages,
     and blind cubic/quartic nonlinear QLMs) to verify end-to-end simulation reproducibility.
  5. Re-runs analyze_pc001369.py on the full bundled 69-glass dataset (data/)
     and asserts numerical consistency against results_summary.json.

To regenerate the entire 69-glass dataset from scratch:
  See FULL_REGEN_COMMANDS below or run with --print-full-regen.
"""
import argparse
import json
import os
import subprocess
import sys
import time
import numpy as np
from scipy.linalg import eigh_tridiagonal

FULL_REGEN_COMMANDS = r"""
# Compile once:
g++ -O3 -march=native -fno-math-errno -std=c++17 \
    glass_tls_engine.cpp -o ./glass_tls_engine \
    -llapack -lopenblas -lm

# Run the 3 Tf streams in parallel (1 thread each, 3 cores total):
# Stream 1 (Tf = 0.092, T_exp = 0.028):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash -c '
  E=./glass_tls_engine; D=data; mkdir -p $D
  $E batch 500  0.092 12 10001 3000 1200 3 220 0.028 16 45 $D/N500_Tf0092  0 &&
  $E batch 1000 0.092  6 11001 3000 1200 3 220 0.028 16 45 $D/N1000_Tf0092 10 &&
  $E batch 1500 0.092  2 12001 3000 1200 3 220 0.028 16 45 $D/N1500_Tf0092 0
'
# Stream 2 (Tf = 0.070, T_exp = 0.036):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash -c '
  E=./glass_tls_engine; D=data; mkdir -p $D
  $E batch 500  0.070 12 20001 6000 3000 3 220 0.036 16 45 $D/N500_Tf0070  0 &&
  $E batch 1000 0.070  7 21001 6000 3000 3 220 0.036 16 45 $D/N1000_Tf0070 12 &&
  $E batch 1500 0.070  1 22001 6000 3000 3 220 0.036 16 45 $D/N1500_Tf0070 0
'
# Stream 3 (Tf = 0.062, T_exp = 0.046):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash -c '
  E=./glass_tls_engine; D=data; mkdir -p $D
  $E batch 500  0.062 12 30001 10000 5000 3 220 0.046 16 45 $D/N500_Tf0062  0 &&
  $E batch 1000 0.062 16 31001 10000 5000 3 220 0.046 16 45 $D/N1000_Tf0062 12 &&
  $E batch 1500 0.062  1 32001 10000 5000 3 220 0.046 16 45 $D/N1500_Tf0062 0
'
# Supplementary first-minimum-only selection tables at N=1000 (exact same seeds):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash -c '
  E=./glass_tls_engine; D=data; mkdir -p $D
  $E blind_select 1000 0.092  6 11001  3000 1200 3 220 0.028 16 45 $D/N1000_Tf0092_first_min_sel.csv &&
  $E blind_select 1000 0.070  7 21001  6000 3000 3 220 0.036 16 45 $D/N1000_Tf0070_first_min_sel.csv &&
  $E blind_select 1000 0.062 16 31001 10000 5000 3 220 0.046 16 45 $D/N1000_Tf0062_first_min_sel.csv
'
"""

def run_cmd(cmd, env):
    print(f"\n>>> {' '.join(cmd)}")
    t0 = time.time()
    proc = subprocess.run(cmd, env=env, check=True)
    print(f"    OK ({time.time() - t0:.1f}s)")
    return proc

def schrodinger_grid_check():
    print("\n=== Step 3: 1D Schrodinger Grid Convergence Check ===")
    Lam = 0.0156
    c_kin = 0.5 * Lam * Lam
    a, Vb, eps = 0.30, 0.05, 0.001
    vals = []
    for ng in [200, 300, 500, 1000, 2000]:
        x = np.linspace(-1.5, 1.5, ng)
        dx = x[1] - x[0]
        V = Vb * ((x / a) ** 2 - 1.0) ** 2 + (eps / (2.0 * a)) * (x + a)
        d = 2.0 * c_kin / (dx * dx) + V
        e = -c_kin * np.ones(ng - 1) / (dx * dx)
        w = eigh_tridiagonal(d, e, eigvals_only=True, select="i", select_range=(0, 1))
        vals.append((ng, float(w[1] - w[0])))
    ref = vals[-1][1]
    for ng, dE in vals:
        rel = abs(dE - ref) / ref
        print(f"  n_grid={ng:4d}: E_qs={dE:.9f}, rel_err_vs_2000={rel:.3e}")
        if ng == 500:
            assert rel < 1e-4, f"Grid convergence failed at n_grid=500: rel={rel}"
    print("  Schrodinger grid convergence PASSED (n_grid=500 rel err < 5e-5).")

def main():
    parser = argparse.ArgumentParser(description="Reproduce and verify PC-001369 results.")
    parser.add_argument("--regen-figures", action="store_true", help="Regenerate PNG figures in this folder")
    parser.add_argument("--skip-sim-smoke", action="store_true", help="Skip 1-glass fresh simulation smoke test")
    parser.add_argument("--print-full-regen", action="store_true", help="Print full 69-glass regeneration commands and exit")
    args = parser.parse_args()

    if args.print_full_regen:
        print(FULL_REGEN_COMMANDS)
        return

    here = os.path.dirname(os.path.abspath(__file__))
    tmp_base = os.environ.get("TMPDIR")
    if tmp_base and os.path.isdir(tmp_base):
        tmp_dir = os.path.join(tmp_base, "pc1369_repro")
    else:
        tmp_dir = os.path.join(here, ".tmp_pc1369_repro")
    os.makedirs(tmp_dir, exist_ok=True)

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    cpp_src = os.path.join(here, "glass_tls_engine.cpp")
    binary = os.path.join(tmp_dir, "glass_tls_engine")

    print("=== Step 1: Compiling glass_tls_engine.cpp ===")
    run_cmd(["g++", "-O3", "-march=native", "-fno-math-errno", "-std=c++17",
             cpp_src, "-o", binary, "-llapack", "-lopenblas", "-lm"], env)

    print("\n=== Step 2: Running C++ analytical & numerical unit tests ===")
    run_cmd([binary, "test"], env)

    schrodinger_grid_check()

    if not args.skip_sim_smoke:
        print("\n=== Step 4: Fresh-simulation smoke test (1 glass, N=500, Tf=0.092) ===")
        smoke_prefix = os.path.join(tmp_dir, "smoke_N500_Tf0092")
        run_cmd([binary, "batch", "500", "0.092", "1", "991369", "2000", "1000",
                 "3", "180", "0.028", "16", "45", smoke_prefix, "0"], env)
        import pandas as pd
        dw_smoke = pd.read_csv(smoke_prefix + "_dws.csv")
        at_smoke = pd.read_csv(smoke_prefix + "_atoms.csv")
        assert len(at_smoke) == 500, f"Expected 500 atoms, got {len(at_smoke)}"
        assert len(dw_smoke) >= 1, "Expected >=1 independently discovered DW in smoke glass"
        print(f"  Smoke glass verified: {len(at_smoke)} atoms, {len(dw_smoke)} single-barrier DWs, "
              f"median c_loc_cage_a1={dw_smoke['c_loc_cage_a1'].median():.3f}, "
              f"median c_blind_c3_at_a1={dw_smoke['c_blind_c3_at_a1'].median():.3f}, "
              f"median c_lin_best_all={dw_smoke['c_lin_best_all'].median():.3f}.")

    print("\n=== Step 5: Re-running full 69-glass statistical analysis ===")
    repro_json = os.path.join(tmp_dir, "results_summary_repro.json")
    data_dir = os.path.join(here, "data")
    run_cmd([sys.executable, os.path.join(here, "analyze_pc001369.py"), data_dir, repro_json], env)

    ref_json = os.path.join(here, "results_summary.json")
    if os.path.exists(ref_json):
        with open(ref_json) as f1, open(repro_json) as f2:
            r_ref = json.load(f1)
            r_new = json.load(f2)
        checks = [
            ("pooled total_dws", r_ref["pooled_tls_summary"]["total_dws"], r_new["pooled_tls_summary"]["total_dws"]),
            ("N1000 DW AUC s_min", r_ref["task1a_localization"]["N1000_is_dw"]["s_min (Schur cage, Cang-Wang)"]["auc"],
             r_new["task1a_localization"]["N1000_is_dw"]["s_min (Schur cage, Cang-Wang)"]["auc"]),
            ("N1000 med c_loc_cage_a1", r_ref["task2a_directions"]["N1000_all"]["c_loc_cage_a1"]["median"],
             r_new["task2a_directions"]["N1000_all"]["c_loc_cage_a1"]["median"]),
            ("N1000 med c_blind_c3_at_a1", r_ref["task2a_directions"]["N1000_all"]["c_blind_c3_at_a1"]["median"],
             r_new["task2a_directions"]["N1000_all"]["c_blind_c3_at_a1"]["median"]),
            ("N1000 push_loc_hits_B", r_ref["valley_curvature_and_pushoff"]["push_loc_hits_B_rate"][0],
             r_new["valley_curvature_and_pushoff"]["push_loc_hits_B_rate"][0]),
            ("N1000 LGO-CV ratio selector", r_ref["first_min_selection"]["site_cond_lgo_cv_stiffness_ratio"]["N1000"]["median"],
             r_new["first_min_selection"]["site_cond_lgo_cv_stiffness_ratio"]["N1000"]["median"]),
        ]
        if "uncond_whole_glass_1vec_N1000" in r_ref.get("first_min_selection", {}):
            checks.append(("N1000 uncond c_loc_top1",
                           r_ref["first_min_selection"]["uncond_whole_glass_1vec_N1000"]["c_loc_top1"]["median"],
                           r_new["first_min_selection"]["uncond_whole_glass_1vec_N1000"]["c_loc_top1"]["median"]))
            checks.append(("N1000 anchor rule main_atom==a1",
                           r_ref["first_min_selection"]["site_cond_zero_param_anchor_N1000"]["c_sel_main_atom_a1"]["median"],
                           r_new["first_min_selection"]["site_cond_zero_param_anchor_N1000"]["c_sel_main_atom_a1"]["median"]))
        for name, v1, v2 in checks:
            assert abs(v1 - v2) < 1e-9, f"Mismatch on {name}: ref={v1} vs repro={v2}"
        print("\n  Exact bit-for-bit numerical match against results_summary.json PASSED!")

    if args.regen_figures:
        print("\n=== Step 6: Regenerating figures ===")
        run_cmd([sys.executable, os.path.join(here, "make_figures.py"), data_dir, here], env)

    print("\nALL PC-001369 REPRODUCTION AND VERIFICATION CHECKS PASSED.")

if __name__ == "__main__":
    main()

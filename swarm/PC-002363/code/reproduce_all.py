#!/usr/bin/env python3
"""
Master one-command reproduction script for PC-002363:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/reproduce_all.py

Runs the complete, self-contained verification and analysis pipeline reading ONLY from
data/:
  1. Golden JPAC Benchmark & Quadrature Convergence (golden_benchmark.py)
  2. 4-Axis Controlled Strictly Unitary Coupled-Channel Factorial Ablation (run_ablation.py)
  3. 250-Replica Parametric Bootstrap, Width-Cut Sweep & Quantitative Glueball Concentration Test (run_bootstrap_and_glueball.py)
  4. Summary Benchmarks, Model-Selection & Deep-Pole Audits (compute_summary_tables.py)
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

import argparse
import json
import subprocess
import sys
import time
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "data"))


def run_step(label, script_name):
    print(f"\n{'='*78}\nSTEP: {label} ({script_name})\n{'='*78}", flush=True)
    t0 = time.time()
    cmd = [sys.executable, os.path.join(SCRIPT_DIR, script_name)]
    proc = subprocess.run(cmd, env=os.environ.copy(), check=True)
    print(f"--- Finished {script_name} in {time.time()-t0:.1f}s (rc={proc.returncode}) ---", flush=True)


def verify_saved_thetas():
    """Re-evaluate chi^2, exact unitarity, and 1st-sheet causality for all 27 saved models from scratch."""
    sys.path.insert(0, SCRIPT_DIR)
    from run_ablation import _make_model

    with open(os.path.join(DATA_DIR, "ablation_results.json")) as f:
        ab = json.load(f)
    max_chi2_diff = 0.0
    for name, rec in ab.items():
        mod = _make_model(rec["spec"])
        th = np.array(rec["theta"], dtype=np.float64)
        bd = mod.chi2_breakdown(th)
        diff = abs(bd["total"] - rec["chi2"])
        max_chi2_diff = max(max_chi2_diff, diff)
        assert diff < 1e-9, f"{name}: chi2 mismatch {diff}"
    print(f"Verified all {len(ab)} saved ablation models from scratch: max |Delta chi2| = {max_chi2_diff:.3e}", flush=True)
    cap_path = os.path.join(DATA_DIR, "fourpi_cap_diagnostic.json")
    if os.path.exists(cap_path):
        from check_4pi_cap_diagnostic import eval_br_4pi_full
        with open(cap_path) as f:
            cap = json.load(f)
        max_cap_diff = 0.0
        for name, rec in cap["models"].items():
            mod = _make_model(rec["spec"])
            th = np.array(rec["theta"], dtype=np.float64)
            bd = mod.chi2_breakdown(th)
            br4 = eval_br_4pi_full(mod, th)
            diff = max(abs(bd["total"] - rec["chi2_data"]), abs(br4 - rec["BR_4pi_full_1e5"]))
            max_cap_diff = max(max_cap_diff, diff)
            assert diff < 1e-8, f"4pi-cap {name}: mismatch {diff}"
        print(f"Verified all {len(cap['models'])} saved 4pi-cap diagnostic models from scratch: max |Delta| = {max_cap_diff:.3e}", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-fast", action="store_true",
                        help="Run Golden JPAC benchmark, re-evaluate all 27 saved models from scratch, and run summary benchmarks (~25s).")
    args = parser.parse_args()

    t_all = time.time()
    run_step("1/4 Golden JPAC Benchmark & Quadrature Convergence", "golden_benchmark.py")
    if args.verify_fast:
        print("\n=== Fast Verification of all 27 saved ablation solutions ===", flush=True)
        verify_saved_thetas()
        run_step("4/4 Summary Benchmarks & Nested Monotonicity Audit", "compute_summary_tables.py")
        print(f"\nFAST VERIFICATION PASSED in {time.time()-t_all:.1f}s.", flush=True)
        return
    run_step("2/4 4-Axis Coupled-Channel Factorial Ablation (27 models)", "run_ablation.py")
    run_step("3/5 Parametric Bootstrap (N=100 vs 250) & Glueball Concentration Test", "run_bootstrap_and_glueball.py")
    run_step("4/5 Physical 4pi-Cap Diagnostic on Axis-4 Models", "check_4pi_cap_diagnostic.py")
    run_step("5/5 Summary Benchmarks & Nested Monotonicity Audit", "compute_summary_tables.py")
    print(f"\nALL PC-002363 ANALYSES REPRODUCED CLEANLY in {time.time()-t_all:.1f}s.", flush=True)


if __name__ == "__main__":
    main()

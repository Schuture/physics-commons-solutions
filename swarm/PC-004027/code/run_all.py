#!/usr/bin/env python3
"""
Single CLI reproduction entrypoint for PC-004027.
Runs all stages deterministically on 1 CPU thread:
  1. build_master_catalog.py  (or uses bundled compact pre-explosion archive if raw VizieR cache absent)
  2. run_precursor_rates.py   (Pillar 1: mock injection/recovery, hierarchical Bayes, 2D Poisson MCMC, convergence/sensitivity)
  3. run_physics_budget.py    (Pillar 2: audited precursor catalog & 4-mechanism physical budget evaluation)
  4. make_figures.py          (Summary diagnostic figures)

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-004027/code/run_all.py
"""

import argparse
import os
import subprocess
import sys
import time


def run_step(cmd: list, env: dict):
    print(f"\n>>> Running: {' '.join(cmd)}", flush=True)
    t0 = time.time()
    subprocess.run(cmd, env=env, check=True)
    print(f"<<< Completed in {time.time() - t0:.1f}s", flush=True)


def main():
    ap = argparse.ArgumentParser(description="Reproduce all PC-004027 results, tables, and figures.")
    ap.add_argument("--root", default=".", help="Workspace root directory")
    ap.add_argument("--refetch", action="store_true", help="Re-download raw catalogs from VizieR CfA")
    ap.add_argument("--n-inj", type=int, default=200, help="Baseline mock injections per SN per grid cell")
    ap.add_argument("--skip-build", action="store_true", help="Skip catalog build if unified_pre_lc.parquet already exists")
    args = ap.parse_args()

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    code_dir = os.path.join(args.root, "submission", "PC-004027", "code")
    sub_data = os.path.join(args.root, "submission", "PC-004027", "data")
    tmp_data = os.path.join(args.root, ".tmp", "PC-004027", "data")

    unified_lc = os.path.join(sub_data, "unified_pre_lc.parquet")
    has_raw = os.path.exists(os.path.join(tmp_data, "s21_table2.parquet")) and os.path.exists(os.path.join(tmp_data, "b23_table1.parquet"))

    if not args.skip_build and (args.refetch or has_raw or not os.path.exists(unified_lc)):
        cmd = [sys.executable, os.path.join(code_dir, "build_master_catalog.py"), "--root", args.root]
        if args.refetch:
            cmd.append("--refetch")
        run_step(cmd, env)
    else:
        print(f"[Info] Using bundled compact archive: {unified_lc}")

    run_step([sys.executable, os.path.join(code_dir, "run_precursor_rates.py"),
              "--root", args.root, "--n-inj", str(args.n_inj)], env)
    run_step([sys.executable, os.path.join(code_dir, "run_physics_budget.py"),
              "--root", args.root], env)
    run_step([sys.executable, os.path.join(code_dir, "make_figures.py"),
              "--root", args.root], env)
    print("\n=== ALL PC-004027 PIPELINE STAGES SUCCEEDED ===")


if __name__ == "__main__":
    main()

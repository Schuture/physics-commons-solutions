#!/usr/bin/env python3
"""
Single CLI reproduction entrypoint for PC-004027.
Runs all stages deterministically on 1 CPU thread:
  1. build_master_catalog.py  (or uses bundled compact pre-explosion archive if raw VizieR cache absent)
  2. vet_b23_diffimages.py    (ZTF difference-image vetting of SN 2019mge, SN 2019ewb, SN 2020ykb)
  3. run_precursor_rates.py   (Pillar 1: mock injection/recovery, hierarchical Bayes, 2D Poisson MCMC,
                               Strotjohann+21 Fig. 8 replication, B23 candidate limits, convergence/sensitivity)
  4. run_physics_budget.py    (Pillar 2: audited precursor catalog & independent first-principles 4-mechanism budgets)
  5. make_figures.py          (Summary diagnostic & difference-image vetting figures)

Usage (from workspace root or inside submission directory):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/run_all.py --skip-build --n-inj 200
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
    script_dir = os.path.dirname(os.path.abspath(__file__))
    default_base = os.path.dirname(script_dir)

    ap = argparse.ArgumentParser(description="Reproduce all PC-004027 results, tables, and figures.")
    ap.add_argument("--base-dir", default=default_base, help="Submission directory containing code/, data/, results/, figures/")
    ap.add_argument("--root", default=None, help="Optional legacy workspace root override")
    ap.add_argument("--refetch", action="store_true", help="Re-download raw catalogs from VizieR CfA")
    ap.add_argument("--refetch-diffimg", action="store_true", help="Re-download ZTF difference-image cutouts from IRSA IBE")
    ap.add_argument("--n-inj", type=int, default=200, help="Baseline mock injections per SN per grid cell")
    ap.add_argument("--skip-build", action="store_true", help="Skip catalog build if unified_pre_lc.parquet already exists")
    args = ap.parse_args()

    base_dir = args.base_dir
    if args.root is not None:
        cand = os.path.join(args.root, "submission")
        if os.path.isdir(os.path.join(cand, "code")):
            base_dir = cand

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    code_dir = os.path.join(base_dir, "code")
    sub_data = os.path.join(base_dir, "data")
    tmp_data = os.path.join(os.path.dirname(base_dir), ".tmp", "PC-004027", "data")

    unified_lc = os.path.join(sub_data, "unified_pre_lc.parquet")
    has_raw = os.path.exists(os.path.join(tmp_data, "s21_table2.parquet")) and os.path.exists(os.path.join(tmp_data, "b23_table1.parquet"))

    if not args.skip_build and (args.refetch or has_raw or not os.path.exists(unified_lc)):
        cmd = [sys.executable, os.path.join(code_dir, "build_master_catalog.py"), "--base-dir", base_dir]
        if args.refetch:
            cmd.append("--refetch")
        run_step(cmd, env)
    else:
        print(f"[Info] Using bundled compact archive: {unified_lc}")

    vet_cmd = [sys.executable, os.path.join(code_dir, "vet_b23_diffimages.py"), "--base-dir", base_dir]
    if args.refetch_diffimg:
        vet_cmd.append("--refetch")
    run_step(vet_cmd, env)

    run_step([sys.executable, os.path.join(code_dir, "run_precursor_rates.py"),
              "--base-dir", base_dir, "--n-inj", str(args.n_inj)], env)
    run_step([sys.executable, os.path.join(code_dir, "run_physics_budget.py"),
              "--base-dir", base_dir], env)
    run_step([sys.executable, os.path.join(code_dir, "make_figures.py"),
              "--base-dir", base_dir], env)
    print("\n=== ALL PC-004027 PIPELINE STAGES SUCCEEDED ===")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
run_all.py — Single-command end-to-end reproduction script for PC-009013.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 submission/PC-009013/run_all.py
"""
import os
import sys
import time
import subprocess

BASE_DIR = os.path.dirname(os.path.abspath(__file__))


def run_step(label, script, stdout_file=None):
    t0 = time.time()
    print(f"[run_all] Running {label} ({script})...", flush=True)
    cmd = [sys.executable, os.path.join(BASE_DIR, script)]
    env = os.environ.copy()
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env.setdefault(k, "1")
    if stdout_file:
        with open(os.path.join(BASE_DIR, stdout_file), "w") as fp:
            subprocess.run(cmd, check=True, stdout=fp, env=env)
    else:
        subprocess.run(cmd, check=True, env=env)
    print(f"[run_all] Finished {label} in {time.time() - t0:.1f}s.", flush=True)


if __name__ == "__main__":
    t_start = time.time()
    run_step("Step 1/3: Literature Benchmarks", "benchmarks.py", stdout_file="benchmarks_summary.json")
    run_step("Step 2/3: Mixture Inference, Channel P2 Closure, Discriminant Matrix & Convergence Audit", "mixture_inference.py")
    run_step("Step 3/3: Sensitivity Sweeps, Deduplicated Combined Bound & Figures", "sensitivity_and_plots.py")
    print(f"[run_all] All PC-009013 calculations and figures reproduced cleanly in {time.time() - t_start:.1f}s.")

#!/usr/bin/env python3
"""
Master 1-command reproduction driver for PC-003151.
Runs:
  1. part1_theorems_and_db5.py (exact sympy theorems + ITPA DB5.2.3 analysis)
  2. part2_coupled_transport.py (converged 1D coupled pedestal + stiff-core model)
  3. Generates compact summary tables in submission/PC-003151/results/
"""
import os
import subprocess
import sys
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def run_step(script_name):
    t0 = time.time()
    env = os.environ.copy()
    env.setdefault("OMP_NUM_THREADS", "2")
    env.setdefault("OPENBLAS_NUM_THREADS", "2")
    env.setdefault("MKL_NUM_THREADS", "2")
    cmd = [sys.executable, os.path.join(SCRIPT_DIR, script_name)]
    print(f"\n>>> Running {' '.join(cmd)}")
    subprocess.run(cmd, check=True, env=env)
    print(f">>> Finished {script_name} in {time.time() - t0:.2f}s")


def main():
    t_all = time.time()
    run_step("part1_theorems_and_db5.py")
    run_step("part2_coupled_transport.py")
    print(f"\n=== ALL PC-003151 REPRODUCTION STEPS PASSED in {time.time() - t_all:.2f}s ===")


if __name__ == "__main__":
    main()

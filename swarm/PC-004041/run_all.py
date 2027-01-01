#!/usr/bin/env python3
"""
End-to-end single-core reproduction script for PC-004041.
Runs:
  1. build_catalog.py          -> bh_nsc_dynamical_catalog.csv, sigma_star_catalog.csv, gsh20_host_sigma_catalog.csv
  2. censored_demographics.py  -> demographics_results.json
  3. coevolution_model.py      -> coevolution_results.json
  4. make_figures.py           -> fig1_demographics_censored.png, fig2_coevolution_channels.png
"""

import os
import subprocess
import sys
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def run_step(script):
    t0 = time.time()
    print(f"\n>>> Running {script} ...")
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["NUMEXPR_NUM_THREADS"] = "1"
    subprocess.run([sys.executable, os.path.join(SCRIPT_DIR, script)], check=True, env=env)
    print(f"<<< Finished {script} in {time.time() - t0:.1f}s")


def main():
    t_all = time.time()
    for s in ["build_catalog.py", "censored_demographics.py", "coevolution_model.py", "make_figures.py"]:
        run_step(s)
    print(f"\nALL PC-004041 SCRIPTS COMPLETED CLEANLY in {time.time() - t_all:.1f}s")


if __name__ == "__main__":
    main()

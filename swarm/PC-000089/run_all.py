#!/usr/bin/env python3
"""
End-to-end single-core reproduction pipeline for PC-000089:
  1. build_qg_catalog.py     -> jwst_highz_qg_catalog.csv, jwst_qg_number_densities.csv
  2. quenching_feasibility.py -> feasibility_results.json
  3. make_qg_figures.py       -> fig1_energetics_twoscale.png, fig2_abundance_frontier.png
"""

import os
import subprocess
import sys
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

def main():
    t0 = time.time()
    env = os.environ.copy()
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[k] = "1"
    for script in ("build_qg_catalog.py", "quenching_feasibility.py", "make_qg_figures.py"):
        path = os.path.join(SCRIPT_DIR, script)
        print(f"\n>>> Running {script} ...")
        subprocess.run([sys.executable, path], env=env, check=True)
    print(f"\n=== PC-000089 full pipeline completed cleanly in {time.time() - t0:.1f}s ===")

if __name__ == "__main__":
    main()

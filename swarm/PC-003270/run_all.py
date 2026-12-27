#!/usr/bin/env python3
"""
Single deterministic reproduction entrypoint for PC-003270:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 run_all.py
Runs synthetic/analytical validation followed by the full dual-database,
dual-timescale empirical and Bayesian analysis.
"""

import json
import os
import sys

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)

from validation_synthetic import run_validation
from analysis_geomag import run_analysis, RES_DIR
import make_figures


def main():
    os.makedirs(RES_DIR, exist_ok=True)
    print("[1/3] Running synthetic and analytical validation suite...")
    val = run_validation()
    with open(os.path.join(RES_DIR, "validation_synthetic.json"), "w") as f:
        json.dump(val, f, indent=2)
    assert val["all_passed"], f"Validation failed: {json.dumps(val, indent=2)}"
    print("      All 6 synthetic & analytical validation tests PASSED.")

    print("[2/3] Running full dual-database empirical & Bayesian analysis...")
    res = run_analysis()
    print(f"      Completed in {res['runtime_sec']:.2f} s.")

    print("[3/3] Generating summary figures...")
    make_figures.main()
    print(open(os.path.join(RES_DIR, "tables_report.txt")).read())


if __name__ == "__main__":
    main()

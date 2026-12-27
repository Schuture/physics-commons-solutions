#!/usr/bin/env python3
"""
Master offline reproduction pipeline for PC-007482:
"When does the elastic-energy balance explain polymer drag reduction at a wall?"

Runs Parts 1-4 strictly offline from submission/PC-007482/data/viedra_compiled.npz
and writes complete machine-readable outputs to submission/PC-007482/results_summary.json.

Usage:
  cd submission/PC-007482 && OMP_NUM_THREADS=1 python3 run_all.py
"""
import json
import os
import sys
import time

# Support running either from repo root or from submission/PC-007482/
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if os.getcwd() == SCRIPT_DIR:
    os.chdir(os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..")))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

from part1_onset_test import run_part1
from part2_dr_magnitude import run_part2
from part3_wall_normal_balance import run_part3
from part4_validation_convergence import run_part4


def main():
    t0 = time.time()
    print("=== PC-007482 OFFLINE ANALYSIS PIPELINE ===")
    with open("submission/PC-007482/data/viedra_compiled_meta.json") as f:
        meta = json.load(f)

    p1 = run_part1(verbose=True)
    print()
    p2 = run_part2(n_quad=400, verbose=True)
    print()
    p3 = run_part3(N_y=800, verbose=True)
    print()
    p4 = run_part4(p1, p2, p3, verbose=True)

    summary = dict(
        dataset_summary=dict(
            geometry=meta["geometry"],
            peo_mark_houwink=meta["peo_mark_houwink"],
            newtonian_calibration=meta["newtonian_calibration"],
            n_sweeps_peo=meta["n_sweeps_peo"],
            n_sweeps_paam=meta["n_sweeps_paam"],
            n_sweeps_total=meta["n_sweeps_total"],
            n_points_gpc_matched=p2["n_points"],
        ),
        part1_onset=p1,
        part2_dr_magnitude=p2,
        part3_wall_normal=p3,
        part4_validation=p4,
        runtime_seconds=round(time.time() - t0, 2),
    )

    out_path = "submission/PC-007482/results_summary.json"
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nWrote {out_path} in {summary['runtime_seconds']} s.")


if __name__ == "__main__":
    main()

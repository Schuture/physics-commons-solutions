#!/usr/bin/env python3
"""
Master Reproduction Runner for PC-001315
========================================
Reproduces all analytical theorem checks, PDE convergence/verification benchmarks,
3D divergence-free turbulence averaging, and 3D spherical-shell synthetic Stokes
(I, Q, U) polarization maps + IXPE 5-SNR benchmark in one command.

Usage:
    OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 run_all.py
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import sys
import time
import json
import csv

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import verify_theorems_sympy
import ssda_pde_solver
import turbulence_averaging
import synchrotron_reconciliation


def export_summary_csvs():
    """Export compact human-readable CSV tables from JSON outputs."""
    # 1. PDE convergence CSV
    with open(os.path.join(SCRIPT_DIR, "stage1_pde_verification.json")) as f:
        s1 = json.load(f)
    with open(os.path.join(SCRIPT_DIR, "table_pde_convergence.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["N", "P_surv_1mc", "rel_err_1mc", "P_surv_3mc", "rel_err_3mc", "q_at_3mc", "cons_err"])
        w.writeheader()
        w.writerows(s1["pde_convergence"])

    # 2. Turbulence averaging scan CSV (M_A0 = 40)
    with open(os.path.join(SCRIPT_DIR, "stage2_turbulence_averaging.json")) as f:
        s2 = json.load(f)
    with open(os.path.join(SCRIPT_DIR, "table_turbulence_injection_MA40.csv"), "w", newline="") as f:
        cols = ["theta0_deg", "deltaB_B0", "eta_dsa", "eta_rel_5mc", "frac_qperp60", "frac_qperp75", "area_qperp60", "eff_theta_deg", "eta_dsa_fixBrms"]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in s2["turbulence_scan_4500_MA40"]:
            w.writerow({k: r[k] for k in cols})

    # 3. IXPE 5-SNR parameter-range sensitivity test CSV
    with open(os.path.join(SCRIPT_DIR, "stage3_synchrotron_reconciliation.json")) as f:
        s3 = json.load(f)
    with open(os.path.join(SCRIPT_DIR, "table_ixpe_benchmark.csv"), "w", newline="") as f:
        cols = [
            "snr", "u_s_kms", "u_s_range_kms", "B2_uG", "B_low_range_uG", "eta_B_range",
            "R_sh_pc", "deltaB_B0", "MA0_eff", "chi_inf", "l_RMI_pc",
            "eta_dsa_shell", "eta_rel_5mc_shell", "frac_qperp60",
            "l_cool_eta1_pc", "model_Xray_Pi_r_eta1", "model_Xray_se_eta1", "consistent_with_zero_eta1",
            "l_cool_T1_min_pc", "l_cool_T1_mid_pc", "l_cool_T1_max_pc",
            "model_Xray_Pi_r_T1_min", "model_Xray_Pi_r_T1_mid", "model_Xray_Pi_r_T1_max",
            "model_Xray_sign_span", "model_Radio_Pi_r", "IXPE_obs_PD_pct", "IXPE_obs_orient"
        ]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in s3["ixpe_snr_benchmark"]:
            row_out = {k: r[k] for k in cols}
            for k in ("u_s_range_kms", "B_low_range_uG", "eta_B_range"):
                row_out[k] = f"{r[k][0]}-{r[k][1]}"
            w.writerow(row_out)
    print(f"Exported compact CSV tables to {SCRIPT_DIR}/table_*.csv")


def main():
    t0 = time.time()
    verify_theorems_sympy.run_symbolic_verification()
    ssda_pde_solver.run_verification_and_convergence()
    turbulence_averaging.run_stage2()
    synchrotron_reconciliation.run_stage3()
    export_summary_csvs()
    print(f"\nALL STAGES COMPLETED SUCCESSFULLY in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()

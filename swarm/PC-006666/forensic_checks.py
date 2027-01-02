#!/usr/bin/env python3
"""Forensic plasma-decomposition and sensitivity regressions for PC-006666.

Reproduces forensic_checks.json directly from data/psp_spectra_E01_E23_refit.csv.gz:
  - RAW_log_f1_on_plasma   : direct regression of spacecraft break frequency f_1 on plasma variables
  - k1_tot_rho_on_plasma   : angle-free k_{tot,1}*rho_i on plasma variables (separating T_p and T_e)
  - k1_tot_di_on_plasma    : angle-free k_{tot,1}*d_i on plasma variables
  - k1_perp_rho_Te_Tp      : k_{perp,1}*rho_i separating B_0, n_e, T_{p,perp}, T_e, V_rel, sin(theta_BV), r
  - k1_perp_rho_th30       : oblique subset theta_BV >= 30 deg
  - k1_perp_rho_th45       : strongly oblique subset theta_BV >= 45 deg
  - k1_tot_rho_on_aT       : Frisch-Waugh alpha_T decomposition on k_{tot,1}*rho_i
  - M3_on_sl23_beta05      : full-plasma controls on non-parametric slope-2.3 crossing (beta_i <= 0.5)
  - M2_on_f1_over_fci      : direct f_1 regression on proton gyrofrequency f_ci and core environment
  - M4_on_M3_full          : full plasma controls + alpha_T on McIntyre sp_LH < 0.5 (gamma = +0.1210 +/- 0.0215)
  - M4_on_M3_bandavg       : legacy signed band-average proxy comparison (gamma = +0.0652 +/- 0.0227)
  - M2_on_sh07w30          : minimum transition-range width 0.30 dex sensitivity check
  - M2_on_sh07_linear_sc   : linear |sigma_c| sensitivity check
"""

import os
import sys
import json
import argparse
import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

from analyze_pc006666 import add_derived_cols, run_reg


def build_forensic_frame(raw):
    df = add_derived_cols(raw)
    df["log_f1"] = np.log10(np.where(df["sh07_f1"] > 0, df["sh07_f1"], np.nan))
    df["log_B0"] = np.log10(np.where(df["B0_6m_nT"] > 0, df["B0_6m_nT"], np.nan))
    df["log_nQ"] = np.log10(np.where(df["n_qtn_cm3"] > 0, df["n_qtn_cm3"], np.nan))
    df["log_Tp"] = np.log10(np.where(df["Tp_perp_eV"] > 0, df["Tp_perp_eV"], np.nan))
    df["log_Te"] = np.log10(np.where(df["Te_eV"] > 0, df["Te_eV"], np.nan))
    df["log_k1_tot_rho"] = np.log10(
        np.where(df["sh07_f1"] > 0, 2.0 * np.pi * df["sh07_f1"] * df["rho_i_perp_km"] / df["V_rel_kms"], np.nan)
    )
    df["log_k1_tot_di"] = np.log10(
        np.where(df["sh07_f1"] > 0, 2.0 * np.pi * df["sh07_f1"] * df["d_i_km"] / df["V_rel_kms"], np.nan)
    )
    # Proton gyrofrequency f_ci = e B / (2 pi m_p) ~ 0.01522 Hz/nT
    df["log_fci"] = np.log10(np.where(df["B0_6m_nT"] > 0, 0.01522 * df["B0_6m_nT"], np.nan))
    df["log_w30"] = np.log10(np.where(df["sh07w30_k1_rho"] > 0, df["sh07w30_k1_rho"], np.nan))
    return df


def main():
    ap = argparse.ArgumentParser(description="Run forensic checks producing forensic_checks.json.")
    ap.add_argument(
        "--data",
        type=str,
        default=os.path.join(SCRIPT_DIR, "data", "psp_spectra_E01_E23_refit.csv.gz"),
    )
    ap.add_argument(
        "--out-json",
        type=str,
        default=os.path.join(SCRIPT_DIR, "forensic_checks.json"),
    )
    ap.add_argument("--boot-B", type=int, default=800)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    raw = pd.read_csv(args.data)
    df = build_forensic_frame(raw)

    qc_all = df[
        df["sh07_f1"].notna()
        & (df["sh07_aK"] <= df["sh07_aT"] + 0.1)
        & (df["sh07_rmse"] < 0.25)
        & (df["sh07_f1"] > 0.025)
        & (df["sh07_f2"] < 0.90 * df["f_max_snr"])
        & (df["sigma_c"].notna())
        & (df["abs_sc"] < 0.985)
    ].copy()
    qc_lowp = qc_all[qc_all["sp_lh_eff"] < 0.5].copy()
    qc_lowp_bandavg = qc_all[qc_all["sp_lh_band_avg"] < 0.5].copy()

    qc_w30 = df[
        df["sh07w30_f1"].notna()
        & (df["sh07w30_aK"] <= df["sh07w30_aT"] + 0.1)
        & (df["sigma_c"].notna())
        & (df["abs_sc"] < 0.985)
        & (df["sp_lh_eff"] < 0.5)
    ].copy()

    sl23_beta05 = df[
        (df["beta_i"] <= 0.5)
        & (df["sp_lh_eff"] < 0.5)
        & (df["abs_sc"] < 0.985)
    ].copy()

    specs = [
        ("RAW_log_f1_on_plasma", qc_lowp, "log_f1", ["log_1m_sc", "log_B0", "log_nQ", "log_Tp", "log_Te", "log_V", "log_sinth", "log_r"]),
        ("k1_tot_rho_on_plasma", qc_lowp, "log_k1_tot_rho", ["log_1m_sc", "log_beta", "log_Te", "log_Tp", "log_sinth", "log_r", "log_V"]),
        ("k1_tot_di_on_plasma", qc_lowp, "log_k1_tot_di", ["log_1m_sc", "log_beta", "log_Te", "log_Tp", "log_sinth", "log_r", "log_V"]),
        ("k1_perp_rho_Te_Tp", qc_lowp, "log_sh07_k1", ["log_1m_sc", "log_B0", "log_nQ", "log_Tp", "log_Te", "log_V", "log_sinth", "log_r"]),
        ("k1_perp_rho_th30", qc_lowp[qc_lowp["theta_bv_deg"] >= 30.0], "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("k1_perp_rho_th45", qc_lowp[qc_lowp["theta_bv_deg"] >= 45.0], "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("k1_tot_rho_on_aT", qc_lowp, "log_k1_tot_rho", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V", "sh07_aT"]),
        ("M3_on_sl23_beta05", sl23_beta05, "log_sl23_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V", "log_tau", "sigma_r", "log_dbb", "sp_lh_eff", "icw_frac_rem"]),
        ("M2_on_f1_over_fci", qc_lowp, "log_f1", ["log_1m_sc", "log_fci", "log_beta", "log_sinth", "log_r", "log_V"]),
        ("M4_on_M3_full", qc_lowp, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V", "log_tau", "sigma_r", "log_dbb", "sp_lh_eff", "icw_frac_rem", "sh07_aT"]),
        ("M4_on_M3_bandavg", qc_lowp_bandavg, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V", "log_tau", "sigma_r", "log_dbb", "sp_lh_band_avg", "icw_frac_rem", "sh07_aT"]),
        ("M2_on_sh07w30", qc_w30, "log_w30", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("M2_on_sh07_linear_sc", qc_lowp, "log_sh07_k1", ["abs_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
    ]

    out = {}
    for lbl, sub, yc, xcs in specs:
        res = run_reg(sub, yc, xcs, lbl, B=args.boot_B, seed=args.seed)
        out[lbl] = res
        c0 = res["coefs"][xcs[0]]
        print(
            f"{lbl:22s} n={res['n']:4d} (G={res['n_enc']:2d}) R2={res['r2']:.3f} | "
            f"{xcs[0]:10s}: b={c0['b']:+.4f} cr_se={c0['se_cr']:.4f} "
            f"CI95=[{c0['ci95_lo']:+.4f},{c0['ci95_hi']:+.4f}]"
        )

    out_dir = os.path.dirname(os.path.abspath(args.out_json))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(args.out_json, "w") as f:
        json.dump(out, f, indent=2)
    print(f"SAVED {args.out_json}")


if __name__ == "__main__":
    main()

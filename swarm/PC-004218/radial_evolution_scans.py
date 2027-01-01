#!/usr/bin/env python3
"""
Multi-Distance Radial Evolution, PSP Fast Radial Scans (13-60 Rs), Empirical Verification
of Theorems 2 & 3, and Switchback-Energy-to-Cascade Coupling (13 Rs -> 215 Rs) (PC-004218).

Combines:
  1. Three continuous PSP Fast Radial Scans (outbound radial passes covering 14 -> 55 Rs):
     - E10 outbound: 2021-11-22 to 2021-11-25
     - E11 outbound: 2022-02-26 to 2022-03-01
     - E15 outbound: 2023-03-19 to 2023-03-22
  2. Full cached multi-mission dataset spanning 13 Rs -> 215 Rs:
     - PSP Perihelia E8/E10/E11/E15 (13-25 Rs, SPAN-i + MAG)
     - PSP Encounter 1 (36-54 Rs, SPC + MAG)
     - Solar Orbiter (0.33 au = 71 Rs and 0.57 au = 119 Rs, PAS + MAG)
     - Wind 1 au (215 Rs, 61 slow Alfvenic intervals, 3DP + MFI)
Computes:
  - Radial profiles of W_w^exact(r), W_w^{WKB,Bbar}(r), W_w^{WKB,|B|}(r), T_RR^wave(r), P_w^WKB(r),
    switchback shares (z_c in {0.15, 0.25, 0.50}), patch shares, and PC-007907 eps_noncol(r).
  - Empirical test of Theorem 2 separating the Alfven-speed choice (R_VA = WKB_Bbar / WKB_|B|)
    from sub-unity Alfvenicity (R_alpha = W_w^exact / WKB_Bbar = R_{alpha,lin} + R_{alpha,varz})
    and Theorem 3 (T_RR^wave / P_w^WKB vs 1 - 2(1-alpha^2)*Var(z)/[zbar*(1-zbar)]).
  - Radial flux-loss vs boundary-localized turbulent cascade heating budget across
    fast Alfvenic, slow Alfvenic, and slow non-Alfvenic wind families.

Run modes:
  - Live SPDF CDF mode:  python3 radial_evolution_scans.py
  - Offline saved mode:  python3 radial_evolution_scans.py --from-saved
"""
import argparse
import json
import os
import sys
import time
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr

warnings.filterwarnings("ignore")
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
OUT_DIR = SCRIPT_DIR

from conjunction_energy_budget import (
    MU0, MP, RS_M, RS_KM, AU_RS, EV_TO_J, KB,
    CACHE_DIR, find_cached, fetch_file, get_spdf_map,
    load_psp_range, load_solo_range, compute_stream_energetics,
)

FAST_SCAN_DAYS = [
    # E10 outbound (2021-11-22..25, ~14 -> 48 Rs)
    "20211122", "20211123", "20211124", "20211125",
    # E11 outbound (2022-02-26..03-01, ~14 -> 48 Rs)
    "20220226", "20220227", "20220228", "20220301",
    # E15 outbound (2023-03-19..22, ~14 -> 48 Rs)
    "20230319", "20230320", "20230321", "20230322",
]


def download_scan_days():
    mag_m, spi_m = {}, {}
    for yr in ["2021", "2022", "2023"]:
        mag_m.update(get_spdf_map(f"https://spdf.gsfc.nasa.gov/pub/data/psp/fields/l2/mag_rtn_4_per_cycle/{yr}/"))
        spi_m.update(get_spdf_map(f"https://spdf.gsfc.nasa.gov/pub/data/psp/sweap/spi/l3/spi_sf00_l3_mom/{yr}/"))
    tasks = []
    for d in FAST_SCAN_DAYS:
        for pref, fmap in [("psp_mag", mag_m), ("psp_spi", spi_m)]:
            fn = f"{pref}_{d}.cdf"
            if d in fmap and find_cached(fn) is None:
                tasks.append((fmap[d], os.path.join(CACHE_DIR, fn)))
    print(f"Downloading {len(tasks)} PSP fast-radial-scan CDFs...")
    with ThreadPoolExecutor(max_workers=2) as ex:
        list(ex.map(lambda a: fetch_file(a[0], a[1]), tasks))


def compute_wind_energetics(meta):
    """Same exact MHD energetics on Wind 1 au GSE intervals (r = 215 Rs)."""
    d = meta["df"]
    # Convert GSE -> RTN-like radial coordinates: R = -x_GSE, T = -y_GSE, N = +z_GSE
    df_rtn = pd.DataFrame({
        "BR": -d["Bx"].values, "BT": -d["By"].values, "BN": d["Bz"].values,
        "VR": -d["Vx"].values, "VT": -d["Vy"].values, "VN": d["Vz"].values,
        "n": d["n"].values, "T_eV": d["T_eV"].fillna(10.0).values,
        "r_rs": np.full(len(d), AU_RS),
        "Vsc_R": np.zeros(len(d)), "Vsc_T": np.zeros(len(d)), "Vsc_N": np.zeros(len(d)),
    }, index=d.index)
    return compute_stream_energetics(df_rtn, dt_sec=10, compute_eps_noncol=True)


def flatten_record(tag, iid, e):
    if e is None:
        return None
    # Single-sector quality check: exclude intervals with large mean-field reversal (HCS)
    # Proxy: ratio_TRR_over_PwWKB > -0.1 and |pol_sign| == 1
    row = dict(
        id=iid, dataset=tag, r_rs=e["r_rs"], r_au=e["r_au"],
        vR_kms=e["vR_kms"], n_cm3=e["n_cm3"], B0_nT=e["B0_nT"], VA_kms=e["VA_kms"],
        MA=e["MA"], Tp_eV=e["Tp_eV"], Phi_P_deg=e["Phi_P_deg"],
        sc_rect=e["sc_rect"], sr=e["sr"], alpha=e["alpha"], zbar=e["zbar"], varz=e["varz"],
        W_w_exact=e["W_w_exact"], W_w_WKB_true=e["W_w_WKB_true"], W_w_Rivera_half=e["W_w_Rivera_half"],
        W_w_th2_pred=e["W_w_th2_pred"], W_S_wave=e["W_S_wave"], W_K_wave=e["W_K_wave"],
        ratio_W_ex_WKB=e["ratio_W_exact_over_WKB"],
        T_RR_wave=e["T_RR_wave"], P_w_WKB=e["P_w_WKB"], T_RR_th3_pred=e["T_RR_th3_pred"],
        ratio_TRR_Pw=e["ratio_TRR_over_PwWKB"],
        ratio_TRR_th3_pred=e["T_RR_th3_pred"] / (e["P_w_WKB"] + 1e-30),
        A_sph_over_2TRR=e["A_sph_over_2TRR"],
        eps_noncol=e["eps_noncol"], eps_cyl=e["eps_cyl"],
        # Local radial heating density per unit R_s [W m^-2 / R_s]: (r/R_s)^2 * rho * eps_noncol * R_s
        dW_turb_per_Rs=float((e["r_rs"]**2) * (e["n_cm3"] * 1e6 * MP) * e["eps_noncol"] * RS_M) if np.isfinite(e["eps_noncol"]) else np.nan,
    )
    for zkey in ["zc_0.10", "zc_0.15", "zc_0.25", "zc_0.50"]:
        zd = e["z_decomp"][zkey]
        ztag = zkey.replace("zc_", "z").replace(".", "")
        row[f"f_{ztag}"] = zd["f_time_sb"]
        row[f"sh_dB2_{ztag}"] = zd["share_dB2_WKB"]
        row[f"sh_Sw_{ztag}"] = zd["share_S_wave"]
        row[f"sh_TRR_{ztag}"] = zd["share_TRR_exact"]
    pi = e.get("patch_info", {})
    row["patch_blk_frac"] = pi.get("frac_patch_blocks", np.nan)
    row["patch_sh_dB2"] = pi.get("patch_share_dB2", np.nan)
    row["patch_sh_Sw"] = pi.get("patch_share_Swave", np.nan)
    fw = pi.get("four_way_dB2", {})
    row["fw_patch_SB"] = fw.get("patch_discrete_SB", np.nan)
    row["fw_patch_amb"] = fw.get("patch_ambient", np.nan)
    row["fw_ip_SB"] = fw.get("interpatch_SB", np.nan)
    row["fw_ip_quiet"] = fw.get("interpatch_quiet", np.nan)
    return row


def boot_stats(arr, n_boot=500, seed=7):
    a = np.asarray(arr, dtype=float)
    a = a[np.isfinite(a)]
    if len(a) < 2:
        return dict(n=int(len(a)), mean=float(np.mean(a)) if len(a) else np.nan, med=float(np.median(a)) if len(a) else np.nan, ci95=[np.nan, np.nan])
    rng = np.random.default_rng(seed)
    m = np.mean(a[rng.integers(0, len(a), size=(n_boot, len(a)))], axis=1)
    return dict(n=int(len(a)), mean=float(np.mean(a)), med=float(np.median(a)),
                ci95=[float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))])


def add_mean_field_wkb_columns(df_all):
    """
    Add separated mean-field WKB flux and Theorem 2 ratios to the interval table:
      - VA_Bbar_kms = VA_|B| * (1 - 2*zbar)  (constant-|B| mean-field Alfven speed, Theorem 2)
      - VA_BR_kms   = VA_Bbar * cos(Phi_P)   (radial component of mean-field Alfven speed)
      - W_w_WKB_Bbar = (3/2*vR + VA_Bbar) * (<|dB|^2>/mu0) * (r/R_s)^2
      - W_w_WKB_BR   = (3/2*vR + VA_BR)   * (<|dB|^2>/mu0) * (r/R_s)^2
      - R_VA_Bbar = W_w_WKB_Bbar / W_w_WKB_true  (pure Alfven-speed choice factor)
      - R_VA_BR   = W_w_WKB_BR   / W_w_WKB_true  (radial mean-field Alfven-speed choice factor)
      - ratio_W_ex_WKB_Bbar = W_w_exact / W_w_WKB_Bbar  (pure sub-unity alpha<1 effect)
      - ratio_W_ex_WKB_BR   = W_w_exact / W_w_WKB_BR
      - R_alpha_th2_pred = R_alpha_lin_pred + R_varz_drop_pred (pure analytic Theorem 2 ratio, = 1 at alpha=1)
    """
    df = df_all.copy()
    vb = df["vR_kms"] * 1e3
    VA_mag = df["VA_kms"] * 1e3
    zb = df["zbar"]
    vz = df["varz"]
    al = df["alpha"]
    dB2_mu0 = 2.0 * df["P_w_WKB"]
    scale = df["r_rs"] ** 2

    VA_Bbar = VA_mag * (1.0 - 2.0 * zb)
    VA_BR = VA_Bbar * np.cos(np.radians(df["Phi_P_deg"]))

    df["VA_Bbar_kms"] = VA_Bbar / 1e3
    df["VA_BR_kms"] = VA_BR / 1e3
    df["W_w_WKB_Bbar"] = (1.5 * vb + VA_Bbar) * dB2_mu0 * scale
    df["W_w_WKB_BR"] = (1.5 * vb + VA_BR) * dB2_mu0 * scale
    df["R_VA_Bbar"] = df["W_w_WKB_Bbar"] / (df["W_w_WKB_true"] + 1e-30)
    df["R_VA_BR"] = df["W_w_WKB_BR"] / (df["W_w_WKB_true"] + 1e-30)
    df["ratio_W_ex_WKB_Bbar"] = df["W_w_exact"] / (df["W_w_WKB_Bbar"] + 1e-30)
    df["ratio_W_ex_WKB_BR"] = df["W_w_exact"] / (df["W_w_WKB_BR"] + 1e-30)

    # Pure analytic Theorem 2 factorization (no shared <|dB|^2> denominator):
    df["R_alpha_lin_pred"] = (0.5 * (2.0 + al**2) * vb + al * VA_Bbar) / (1.5 * vb + VA_Bbar)
    denom_z = np.where(zb * (1.0 - zb) > 1e-12, zb * (1.0 - zb), np.nan)
    df["R_varz_drop_pred"] = -2.0 * (1.0 - al**2) * (vb + al * VA_Bbar) * (vz / denom_z) / (3.0 * vb + 2.0 * VA_Bbar)
    df["R_alpha_th2_pred"] = df["R_alpha_lin_pred"] + df["R_varz_drop_pred"]
    # Same formula evaluated with radial mean-field speed VA_BR = VA_Bbar * cos(Phi_P), plus exact general-Phi_P ratio:
    R_lin_BR = (0.5 * (2.0 + al**2) * vb + al * VA_BR) / (1.5 * vb + VA_BR)
    R_varz_BR = -2.0 * (1.0 - al**2) * (vb + al * VA_BR) * (vz / denom_z) / (3.0 * vb + 2.0 * VA_BR)
    df["R_alpha_th2_BR_pred"] = R_lin_BR + R_varz_BR
    cP = np.cos(np.radians(df["Phi_P_deg"]))
    rho = df["n_cm3"] * 1e6 * MP
    F_WKB_BR_th = (1.5 * vb + VA_BR) * 4.0 * rho * (VA_mag**2) * denom_z
    diff_PhiP = -2.0 * (VA_mag**2) * rho * (al - 1.0) * (
        6 * VA_mag * al**2 * vz * zb * cP**3 - 2 * VA_mag * al**2 * vz * zb * cP - 2 * VA_mag * al**2 * vz * cP
        + 2 * VA_mag * al**2 * zb**3 * cP**3 - 2 * VA_mag * al**2 * zb**3 * cP - 2 * VA_mag * al**2 * zb**2 * cP**3 + 2 * VA_mag * al**2 * zb**2 * cP
        + 6 * VA_mag * al * vz * zb * cP**3 - 2 * VA_mag * al * vz * zb * cP - 2 * VA_mag * al * vz * cP
        + 2 * VA_mag * al * zb**3 * cP**3 - 2 * VA_mag * al * zb**3 * cP - 2 * VA_mag * al * zb**2 * cP**3 + 2 * VA_mag * al * zb**2 * cP
        - 4 * VA_mag * zb**3 * cP + 6 * VA_mag * zb**2 * cP - 2 * VA_mag * zb * cP
        - 3 * al * vz * vb * cP**2 + al * vz * vb - al * vb * zb**2 * cP**2 + 2 * al * vb * zb**2 + al * vb * zb * cP**2 - 2 * al * vb * zb
        - 3 * vz * vb * cP**2 + vz * vb - vb * zb**2 * cP**2 + 2 * vb * zb**2 + vb * zb * cP**2 - 2 * vb * zb
    )
    df["R_alpha_PhiP_pred"] = 1.0 + diff_PhiP / F_WKB_BR_th
    return df


def analyze_and_save(df_all, t0):
    df_all = add_mean_field_wkb_columns(df_all)
    df_all.to_csv(os.path.join(OUT_DIR, "radial_evolution_intervals.csv"), index=False)
    print(f"Analyzed {len(df_all)} single-sector multi-distance intervals in {time.time()-t0:.1f}s")

    # Classify radial bands: [13-22 Rs], [22-35 Rs], [35-55 Rs], [65-80 Rs], [110-135 Rs], [215 Rs]
    bins = [(12, 22, "13-22_Rs"), (22, 35, "22-35_Rs"), (35, 58, "35-55_Rs"),
            (60, 85, "71_Rs_0p33au"), (100, 150, "119_Rs_0p57au"), (200, 230, "215_Rs_1au")]
    radial_profile = {}
    for lo, hi, label in bins:
        sub = df_all[(df_all["r_rs"] >= lo) & (df_all["r_rs"] < hi) & (df_all["sc_rect"] > 0.4)]
        if len(sub) == 0: continue
        radial_profile[label] = dict(
            n=int(len(sub)),
            r_rs_med=float(sub["r_rs"].median()),
            vR_med=float(sub["vR_kms"].median()),
            alpha_med=float(sub["alpha"].median()),
            zbar_med=float(sub["zbar"].median()),
            W_w_exact=boot_stats(sub["W_w_exact"]),
            W_w_WKB_true=boot_stats(sub["W_w_WKB_true"]),
            W_w_WKB_Bbar=boot_stats(sub["W_w_WKB_Bbar"]),
            W_w_WKB_BR=boot_stats(sub["W_w_WKB_BR"]),
            ratio_W_ex_WKB=boot_stats(sub["ratio_W_ex_WKB"]),
            ratio_W_ex_WKB_Bbar=boot_stats(sub["ratio_W_ex_WKB_Bbar"]),
            ratio_W_ex_WKB_BR=boot_stats(sub["ratio_W_ex_WKB_BR"]),
            R_VA_Bbar=boot_stats(sub["R_VA_Bbar"]),
            R_VA_BR=boot_stats(sub["R_VA_BR"]),
            ratio_TRR_Pw=boot_stats(sub["ratio_TRR_Pw"]),
            f_z025=boot_stats(sub["f_z025"]),
            sh_dB2_z015=boot_stats(sub["sh_dB2_z015"]),
            sh_dB2_z025=boot_stats(sub["sh_dB2_z025"]),
            sh_dB2_z050=boot_stats(sub["sh_dB2_z050"]),
            sh_Sw_z025=boot_stats(sub["sh_Sw_z025"]),
            sh_TRR_z025=boot_stats(sub["sh_TRR_z025"]),
            patch_sh_dB2=boot_stats(sub["patch_sh_dB2"]),
            fw_patch_SB=boot_stats(sub["fw_patch_SB"]),
            fw_patch_amb=boot_stats(sub["fw_patch_amb"]),
            fw_ip_quiet=boot_stats(sub["fw_ip_quiet"]),
            eps_noncol=boot_stats(sub["eps_noncol"]),
            dW_turb_per_Rs=boot_stats(sub["dW_turb_per_Rs"]),
        )

    # Empirical test of Theorem 2 & Theorem 3 on near-radial Alfvenic intervals (Phi_P < 35 deg, sc > 0.5, zbar > 0.02, T_RR > 0)
    near_rad = df_all[(df_all["Phi_P_deg"] < 35) & (df_all["sc_rect"] > 0.5) & (df_all["zbar"] > 0.02) &
                      (df_all["ratio_TRR_Pw"] > 0.05) & (df_all["ratio_TRR_Pw"] < 2.0) &
                      (df_all["ratio_W_ex_WKB"] > 0.1) & (df_all["ratio_W_ex_WKB"] < 2.0)]
    th_test = {}
    if len(near_rad) >= 10:
        # Original |B|-based WKB (mixed observed <|dB|^2> denominator)
        r_w, p_w = pearsonr(near_rad["W_w_th2_pred"] / near_rad["W_w_WKB_true"], near_rad["ratio_W_ex_WKB"])
        rs_w, ps_w = spearmanr(near_rad["W_w_th2_pred"] / near_rad["W_w_WKB_true"], near_rad["ratio_W_ex_WKB"])
        # Pure analytic |B|-based WKB (R_VA * R_alpha_th2)
        pred_bmag_pure = near_rad["R_VA_Bbar"] * near_rad["R_alpha_th2_pred"]
        r_w_bp, p_w_bp = pearsonr(pred_bmag_pure, near_rad["ratio_W_ex_WKB"])
        rs_w_bp, ps_w_bp = spearmanr(pred_bmag_pure, near_rad["ratio_W_ex_WKB"])
        # Separated mean-field WKB (pure sub-unity alpha < 1 test, = 1 identically at alpha = 1):
        r_wb_p, p_wb_p = pearsonr(near_rad["R_alpha_th2_pred"], near_rad["ratio_W_ex_WKB_Bbar"])
        rs_wb_p, ps_wb_p = spearmanr(near_rad["R_alpha_th2_pred"], near_rad["ratio_W_ex_WKB_Bbar"])
        r_wb_m, p_wb_m = pearsonr(near_rad["W_w_th2_pred"] / near_rad["W_w_WKB_Bbar"], near_rad["ratio_W_ex_WKB_Bbar"])
        rs_wb_m, ps_wb_m = spearmanr(near_rad["W_w_th2_pred"] / near_rad["W_w_WKB_Bbar"], near_rad["ratio_W_ex_WKB_Bbar"])
        r_wb_lin, p_wb_lin = pearsonr(near_rad["R_alpha_lin_pred"], near_rad["ratio_W_ex_WKB_Bbar"])
        rs_wb_lin, ps_wb_lin = spearmanr(near_rad["R_alpha_lin_pred"], near_rad["ratio_W_ex_WKB_Bbar"])
        # Radial mean-field WKB (including cos(Phi_P)):
        r_wbr, p_wbr = pearsonr(near_rad["R_alpha_th2_BR_pred"], near_rad["ratio_W_ex_WKB_BR"])
        rs_wbr, ps_wbr = spearmanr(near_rad["R_alpha_th2_BR_pred"], near_rad["ratio_W_ex_WKB_BR"])
        r_wphi, p_wphi = pearsonr(near_rad["R_alpha_PhiP_pred"], near_rad["ratio_W_ex_WKB_BR"])
        rs_wphi, ps_wphi = spearmanr(near_rad["R_alpha_PhiP_pred"], near_rad["ratio_W_ex_WKB_BR"])
        # Alfven-speed choice alone (R_VA_Bbar vs observed W_ex/WKB_|B|):
        r_va_only, p_va_only = pearsonr(near_rad["R_VA_Bbar"], near_rad["ratio_W_ex_WKB"])
        rs_va_only, ps_va_only = spearmanr(near_rad["R_VA_Bbar"], near_rad["ratio_W_ex_WKB"])
        # Theorem 3:
        r_t, p_t = pearsonr(near_rad["ratio_TRR_th3_pred"], near_rad["ratio_TRR_Pw"])
        rs_t, ps_t = spearmanr(near_rad["ratio_TRR_th3_pred"], near_rad["ratio_TRR_Pw"])
        # Diagnose +0.11 positive offset of T_RR/P_w above Theorem 3 via uncorrelated/non-Alfvenic radial velocity variance (r_A - alpha^2):
        rA_nr = (1.0 + near_rad["sr"]) / (1.0 - near_rad["sr"])
        nonalf_nr = rA_nr - near_rad["alpha"] ** 2
        trr_resid_nr = near_rad["ratio_TRR_Pw"] - near_rad["ratio_TRR_th3_pred"]
        r_res, p_res = pearsonr(nonalf_nr, trr_resid_nr)
        rs_res, ps_res = spearmanr(nonalf_nr, trr_resid_nr)
        # Alpha-binned separation on N=149 (directly showing R_VA ~ const ~0.97 while R_alpha -> 1 as alpha -> 1):
        alpha_bins = []
        for lo_a, hi_a, albl in [
            (0.0, 0.55, "alpha<0.55"),
            (0.55, 0.70, "0.55<=alpha<0.70"),
            (0.70, 0.85, "0.70<=alpha<0.85"),
            (0.85, 1.15, "alpha>=0.85"),
        ]:
            sa = near_rad[(near_rad["alpha"] >= lo_a) & (near_rad["alpha"] < hi_a)]
            if len(sa) > 0:
                alpha_bins.append(dict(
                    bin=albl,
                    n=int(len(sa)),
                    alpha_med=float(sa["alpha"].median()),
                    zbar_med=float(sa["zbar"].median()),
                    mean_R_VA_Bbar=float(sa["R_VA_Bbar"].mean()),
                    mean_obs_W_ex_over_WKB_Bbar=float(sa["ratio_W_ex_WKB_Bbar"].mean()),
                    mean_R_alpha_th2_pred=float(sa["R_alpha_th2_pred"].mean()),
                    mean_R_alpha_lin_pred=float(sa["R_alpha_lin_pred"].mean()),
                    mean_R_varz_drop_pred=float(sa["R_varz_drop_pred"].mean()),
                    mean_obs_W_ex_over_WKB_Bmag=float(sa["ratio_W_ex_WKB"].mean()),
                ))
        th_test = dict(
            N=int(len(near_rad)),
            # --- Separation of Alfven-speed choice (R_VA) from sub-unity Alfvenicity (alpha < 1) ---
            mean_R_VA_Bbar=float(near_rad["R_VA_Bbar"].mean()),
            med_R_VA_Bbar=float(near_rad["R_VA_Bbar"].median()),
            range_R_VA_Bbar=[float(near_rad["R_VA_Bbar"].min()), float(near_rad["R_VA_Bbar"].max())],
            mean_R_VA_BR=float(near_rad["R_VA_BR"].mean()),
            med_R_VA_BR=float(near_rad["R_VA_BR"].median()),
            range_R_VA_BR=[float(near_rad["R_VA_BR"].min()), float(near_rad["R_VA_BR"].max())],
            pearson_R_VA_alone_vs_WKB_Bmag=[float(r_va_only), float(p_va_only)],
            spearman_R_VA_alone_vs_WKB_Bmag=[float(rs_va_only), float(ps_va_only)],
            # --- Mean-field WKB comparison (isolates alpha < 1 effect; exact = WKB_Bbar at alpha=1) ---
            mean_obs_W_ex_over_WKB_Bbar=float(near_rad["ratio_W_ex_WKB_Bbar"].mean()),
            mean_obs_W_ex_over_WKB_BR=float(near_rad["ratio_W_ex_WKB_BR"].mean()),
            mean_R_alpha_th2_pred=float(near_rad["R_alpha_th2_pred"].mean()),
            mean_R_alpha_th2_BR_pred=float(near_rad["R_alpha_th2_BR_pred"].mean()),
            mean_R_alpha_PhiP_pred=float(near_rad["R_alpha_PhiP_pred"].mean()),
            mean_R_alpha_lin_pred=float(near_rad["R_alpha_lin_pred"].mean()),
            mean_R_varz_drop_pred=float(near_rad["R_varz_drop_pred"].mean()),
            mean_th2_pred_over_WKB_Bbar_mixed=float((near_rad["W_w_th2_pred"] / near_rad["W_w_WKB_Bbar"]).mean()),
            pearson_W_ratio_Bbar_pure=[float(r_wb_p), float(p_wb_p)],
            spearman_W_ratio_Bbar_pure=[float(rs_wb_p), float(ps_wb_p)],
            pearson_W_ratio_Bbar_mixed=[float(r_wb_m), float(p_wb_m)],
            spearman_W_ratio_Bbar_mixed=[float(rs_wb_m), float(ps_wb_m)],
            pearson_W_ratio_Bbar_lin=[float(r_wb_lin), float(p_wb_lin)],
            spearman_W_ratio_Bbar_lin=[float(rs_wb_lin), float(ps_wb_lin)],
            pearson_W_ratio_BR_pure=[float(r_wbr), float(p_wbr)],
            spearman_W_ratio_BR_pure=[float(rs_wbr), float(ps_wbr)],
            pearson_W_ratio_BR_PhiP=[float(r_wphi), float(p_wphi)],
            spearman_W_ratio_BR_PhiP=[float(rs_wphi), float(ps_wphi)],
            # --- Combined |B|-based WKB comparison (R_VA * R_alpha; legacy keys retained) ---
            mean_obs_W_ex_over_WKB=float(near_rad["ratio_W_ex_WKB"].mean()),
            mean_th2_pred_over_WKB_pure=float(pred_bmag_pure.mean()),
            mean_th2_pred_over_WKB=float((near_rad["W_w_th2_pred"] / near_rad["W_w_WKB_true"]).mean()),
            pearson_W_ratio_Bmag_pure=[float(r_w_bp), float(p_w_bp)],
            spearman_W_ratio_Bmag_pure=[float(rs_w_bp), float(ps_w_bp)],
            pearson_W_ratio=[float(r_w), float(p_w)],
            spearman_W_ratio=[float(rs_w), float(ps_w)],
            # --- Theorem 3 (radial wave stress) ---
            mean_obs_TRR_over_Pw=float(near_rad["ratio_TRR_Pw"].mean()),
            mean_th3_pred_over_Pw=float(near_rad["ratio_TRR_th3_pred"].mean()),
            pearson_TRR_ratio=[float(r_t), float(p_t)],
            spearman_TRR_ratio=[float(rs_t), float(ps_t)],
            TRR_resid_vs_rA_minus_alpha2=dict(
                mean_rA=float(rA_nr.mean()),
                mean_alpha2=float((near_rad["alpha"] ** 2).mean()),
                frac_TRR_gt_Pw=float((near_rad["ratio_TRR_Pw"] > 1.0).mean()),
                pearson=[float(r_res), float(p_res)],
                spearman=[float(rs_res), float(ps_res)],
            ),
            alpha_binned_separation=alpha_bins,
        )

    # Power-law radial fit of W_w_exact(r) and dW_turb_per_Rs(r) across 13-215 Rs for Alfvenic streams!
    alf_pts = [(v["r_rs_med"], v["W_w_exact"]["med"], v["W_w_WKB_true"]["med"], v["W_w_WKB_Bbar"]["med"], v["W_w_WKB_BR"]["med"], v["dW_turb_per_Rs"]["med"], v["sh_dB2_z025"]["mean"])
               for v in radial_profile.values() if v["W_w_exact"]["med"] > 0]
    rad_fit = {}
    if len(alf_pts) >= 4:
        rs_a = np.array([x[0] for x in alf_pts])
        we_a = np.array([x[1] for x in alf_pts])
        ww_a = np.array([x[2] for x in alf_pts])
        wb_a = np.array([x[3] for x in alf_pts])
        wbr_a = np.array([x[4] for x in alf_pts])
        sl_e, ic_e = np.polyfit(np.log(rs_a), np.log(we_a), 1)
        sl_w, ic_w = np.polyfit(np.log(rs_a), np.log(ww_a), 1)
        sl_b, ic_b = np.polyfit(np.log(rs_a), np.log(wb_a), 1)
        sl_br, ic_br = np.polyfit(np.log(rs_a), np.log(wbr_a), 1)
        # Integrate radial turbulent heating using EXACT piecewise power-law quadrature
        # (avoids 1.4-1.8x coarse linear-trapezoid inflation on steep power-law decay!)
        pos_t = [(x[0], x[5]) for x in alf_pts if np.isfinite(x[5]) and x[5] > 0]
        def _pw_int(r1, y1, r2, y2):
            p = np.log(y2 / y1) / np.log(r2 / r1)
            if abs(p + 1.0) < 1e-6:
                return y1 * r1 * np.log(r2 / r1)
            return (y2 * r2 - y1 * r1) / (p + 1.0)

        W_turb_pw_band_range = np.nan
        W_turb_pw_15_215 = np.nan
        r_first = pos_t[0][0] if pos_t else np.nan
        r_last = pos_t[-1][0] if pos_t else np.nan
        if len(pos_t) >= 2:
            W_turb_pw_band_range = float(sum(_pw_int(pos_t[i][0], pos_t[i][1], pos_t[i+1][0], pos_t[i+1][1]) for i in range(len(pos_t) - 1)))
            # Extrapolate first segment back from r_first (~16.8 Rs) to 15.0 Rs using first-segment slope
            p0 = np.log(pos_t[1][1] / pos_t[0][1]) / np.log(pos_t[1][0] / pos_t[0][0])
            y_15 = pos_t[0][1] * ((15.0 / r_first) ** p0)
            W_turb_pw_15_215 = float(_pw_int(15.0, y_15, r_first, pos_t[0][1]) + W_turb_pw_band_range)
        W_loss_band_range = float(np.exp(ic_e) * (r_first**sl_e - r_last**sl_e)) if np.isfinite(r_first) else np.nan
        W_loss_15_215 = float(np.exp(ic_e) * (15.0**sl_e - 215.0**sl_e))
        rad_fit = dict(
            W_w_exact_power_slope=float(sl_e),
            W_w_WKB_power_slope=float(sl_w),
            W_w_WKB_Bbar_power_slope=float(sl_b),
            W_w_WKB_BR_power_slope=float(sl_br),
            r_first_band_med_Rs=float(r_first),
            r_last_band_med_Rs=float(r_last),
            W_w_exact_15Rs_fit=float(np.exp(ic_e) * 15.0**sl_e),
            W_w_exact_215Rs_fit=float(np.exp(ic_e) * 215.0**sl_e),
            W_loss_band_range=W_loss_band_range,
            W_loss_15_to_215Rs=W_loss_15_215,
            W_turb_noncol_pw_band_range=W_turb_pw_band_range,
            W_turb_noncol_pw_15_to_215Rs=W_turb_pw_15_215,
            turb_fraction_band_range=float(W_turb_pw_band_range / (W_loss_band_range + 1e-30)) if np.isfinite(W_turb_pw_band_range) else np.nan,
            turb_fraction_15_to_215Rs=float(W_turb_pw_15_215 / (W_loss_15_215 + 1e-30)) if np.isfinite(W_turb_pw_15_215) else np.nan,
        )

    # Also summarize the 3 PSP Fast Radial Scans individually (14 -> 48 Rs)
    scans = {}
    for sname, dlist in [("E10_Nov2021_out", ["20211122", "20211123", "20211124", "20211125"]),
                         ("E11_Feb2022_out", ["20220226", "20220227", "20220228", "20220301"]),
                         ("E15_Mar2023_out", ["20230319", "20230320", "20230321", "20230322"])]:
        m = df_all["id"].str.startswith("PSP_") & df_all["id"].apply(lambda s: any(d in s for d in dlist)) & (df_all["sc_rect"] > 0.4)
        sub = df_all[m].sort_values("r_rs")
        if len(sub) >= 4:
            lo_s = sub.iloc[:len(sub)//2]
            hi_s = sub.iloc[len(sub)//2:]
            scans[sname] = dict(
                n_blocks=int(len(sub)),
                r_inner_med=float(lo_s["r_rs"].median()), r_outer_med=float(hi_s["r_rs"].median()),
                v_inner_med=float(lo_s["vR_kms"].median()), v_outer_med=float(hi_s["vR_kms"].median()),
                W_w_ex_inner=float(lo_s["W_w_exact"].median()), W_w_ex_outer=float(hi_s["W_w_exact"].median()),
                zbar_inner=float(lo_s["zbar"].median()), zbar_outer=float(hi_s["zbar"].median()),
                sh_dB2_025_inner=float(lo_s["sh_dB2_z025"].mean()), sh_dB2_025_outer=float(hi_s["sh_dB2_z025"].mean()),
                patch_sh_inner=float(lo_s["patch_sh_dB2"].mean()), patch_sh_outer=float(hi_s["patch_sh_dB2"].mean()),
            )

    # Additional robustness & theory checks (strictly reproducible from radial_evolution_intervals.csv):
    # (1) Selection-cut sensitivity of Theorem 2 R_VA vs R_alpha separation
    cut_sens = {}
    _base = (df_all["Phi_P_deg"] < 35) & (df_all["sc_rect"] > 0.5) & (df_all["zbar"] > 0.02)
    _out = (df_all["ratio_W_ex_WKB"] > 0.1) & (df_all["ratio_W_ex_WKB"] < 2.0) & (df_all["ratio_TRR_Pw"] > 0.05) & (df_all["ratio_TRR_Pw"] < 2.0)
    cut_specs = [
        ("nominal_N149", _base & _out),
        ("no_outlier_clip", _base),
        ("PhiP_lt_20", (df_all["Phi_P_deg"] < 20) & (df_all["sc_rect"] > 0.5) & (df_all["zbar"] > 0.02) & _out),
        ("sc_gt_0p7", (df_all["Phi_P_deg"] < 35) & (df_all["sc_rect"] > 0.7) & (df_all["zbar"] > 0.02) & _out),
        ("zbar_gt_0p05", (df_all["Phi_P_deg"] < 35) & (df_all["sc_rect"] > 0.5) & (df_all["zbar"] > 0.05) & _out),
        ("all_alfvenic_noclip", df_all["sc_rect"] > 0.4),
        ("psp_only", _base & _out & df_all["dataset"].str.startswith("PSP")),
        ("solo_only", (df_all["sc_rect"] > 0.5) & (df_all["zbar"] > 0.02) & _out & df_all["dataset"].str.startswith("SOLO")),
    ]
    for cname, cmask in cut_specs:
        sc_sub = df_all[cmask].copy()
        sc_sub = sc_sub[np.isfinite(sc_sub["ratio_W_ex_WKB_Bbar"]) & np.isfinite(sc_sub["R_alpha_th2_pred"]) & np.isfinite(sc_sub["R_VA_Bbar"])]
        if len(sc_sub) >= 10:
            rp_c, _ = pearsonr(sc_sub["R_alpha_th2_pred"], sc_sub["ratio_W_ex_WKB_Bbar"])
            rs_c, _ = spearmanr(sc_sub["R_alpha_th2_pred"], sc_sub["ratio_W_ex_WKB_Bbar"])
            rp_p, _ = pearsonr(sc_sub["R_alpha_PhiP_pred"], sc_sub["ratio_W_ex_WKB_BR"])
            rs_p, _ = spearmanr(sc_sub["R_alpha_PhiP_pred"], sc_sub["ratio_W_ex_WKB_BR"])
            obs_bb = float(sc_sub["ratio_W_ex_WKB_Bbar"].mean())
            obs_abs = float(sc_sub["ratio_W_ex_WKB"].mean())
            cut_sens[cname] = dict(
                N=int(len(sc_sub)),
                mean_R_VA_Bbar=float(sc_sub["R_VA_Bbar"].mean()),
                mean_R_VA_BR=float(sc_sub["R_VA_BR"].mean()),
                mean_obs_ex_over_WKB_Bbar=obs_bb,
                mean_R_alpha_th2_pred=float(sc_sub["R_alpha_th2_pred"].mean()),
                pearson_Bbar=float(rp_c),
                spearman_Bbar=float(rs_c),
                mean_obs_ex_over_WKB_BR=float(sc_sub["ratio_W_ex_WKB_BR"].mean()),
                mean_R_alpha_PhiP_pred=float(sc_sub["R_alpha_PhiP_pred"].mean()),
                pearson_BR_PhiP=float(rp_p),
                spearman_BR_PhiP=float(rs_p),
                mean_obs_ex_over_WKB_Bmag=obs_abs,
                alpha_log_shortfall_share=float(np.log(obs_bb) / np.log(obs_abs)) if (0 < obs_abs < 1 and obs_bb > 0) else np.nan,
            )

    # (2) Oblique-Phi_P Theorem 3 empirical test across all Alfvenic intervals (13.3 Rs to 1 au):
    alf_df = df_all[df_all["sc_rect"] > 0.4].copy()
    phi_rad_a = np.radians(alf_df["Phi_P_deg"].values)
    c2_a, s2_a = np.cos(phi_rad_a) ** 2, np.sin(phi_rad_a) ** 2
    zb_a, vz_a, al_a = alf_df["zbar"].values, alf_df["varz"].values, alf_df["alpha"].values
    z1mz_a = np.maximum(zb_a * (1.0 - zb_a), 1e-12)
    alf_df["ratio_TRR_th3_Phi0"] = 1.0 - 2.0 * (1.0 - al_a ** 2) * vz_a / z1mz_a
    alf_df["ratio_TRR_th3_PhiP"] = 1.0 - (1.0 - al_a ** 2) * (2.0 * vz_a * c2_a + (z1mz_a - vz_a) * s2_a) / z1mz_a
    m_trr_all = (alf_df["ratio_TRR_Pw"] > 0.05) & (alf_df["ratio_TRR_Pw"] < 2.0) & np.isfinite(alf_df["ratio_TRR_th3_PhiP"])
    g_trr = alf_df[m_trr_all]
    g_trr_u = alf_df[np.isfinite(alf_df["ratio_TRR_Pw"]) & np.isfinite(alf_df["ratio_TRR_th3_PhiP"])]
    th3_oblique = {}
    if len(g_trr) >= 10:
        rp0, pp0 = pearsonr(g_trr["ratio_TRR_th3_Phi0"], g_trr["ratio_TRR_Pw"])
        rs0, ps0 = spearmanr(g_trr["ratio_TRR_th3_Phi0"], g_trr["ratio_TRR_Pw"])
        rpp, ppp = pearsonr(g_trr["ratio_TRR_th3_PhiP"], g_trr["ratio_TRR_Pw"])
        rsp, psp = spearmanr(g_trr["ratio_TRR_th3_PhiP"], g_trr["ratio_TRR_Pw"])
        rp0_u, pp0_u = pearsonr(g_trr_u["ratio_TRR_th3_Phi0"], g_trr_u["ratio_TRR_Pw"])
        rs0_u, ps0_u = spearmanr(g_trr_u["ratio_TRR_th3_Phi0"], g_trr_u["ratio_TRR_Pw"])
        rpp_u, ppp_u = pearsonr(g_trr_u["ratio_TRR_th3_PhiP"], g_trr_u["ratio_TRR_Pw"])
        rsp_u, psp_u = spearmanr(g_trr_u["ratio_TRR_th3_PhiP"], g_trr_u["ratio_TRR_Pw"])
        th3_oblique = dict(
            N=int(len(g_trr)),
            filter="0.05 < ratio_TRR_Pw < 2.0",
            med_obs_TRR_over_Pw=float(g_trr["ratio_TRR_Pw"].median()),
            med_pred_Phi0=float(g_trr["ratio_TRR_th3_Phi0"].median()),
            med_pred_PhiP=float(g_trr["ratio_TRR_th3_PhiP"].median()),
            pearson_Phi0=[float(rp0), float(pp0)],
            spearman_Phi0=[float(rs0), float(ps0)],
            pearson_PhiP=[float(rpp), float(ppp)],
            spearman_PhiP=[float(rsp), float(psp)],
            N_unclipped=int(len(g_trr_u)),
            pearson_Phi0_unclipped=[float(rp0_u), float(pp0_u)],
            spearman_Phi0_unclipped=[float(rs0_u), float(ps0_u)],
            pearson_PhiP_unclipped=[float(rpp_u), float(ppp_u)],
            spearman_PhiP_unclipped=[float(rsp_u), float(psp_u)],
        )

    # (3) Empirical test of Theorem 4 critical Parker angle (Phi_P* = 54.74 deg):
    alf_sb = alf_df[alf_df["sh_dB2_z025"] > 0.05].copy()
    th4_test = {}
    if len(alf_sb) >= 10:
        alf_sb["ratio_Sw_dB2"] = alf_sb["sh_Sw_z025"] / alf_sb["sh_dB2_z025"]
        phi_s = np.radians(alf_sb["Phi_P_deg"].values)
        alf_sb["th4_norm"] = (
            2.0 * alf_sb["alpha"].values * alf_sb["VA_kms"].values * np.cos(phi_s)
            + alf_sb["vR_kms"].values * (3.0 * np.cos(phi_s) ** 2 - 1.0)
        ) / (2.0 * alf_sb["alpha"].values * alf_sb["VA_kms"].values + 2.0 * alf_sb["vR_kms"].values)
        rs_phi4, p_phi4 = spearmanr(alf_sb["Phi_P_deg"], alf_sb["ratio_Sw_dB2"])
        rs_th4, p_th4 = spearmanr(alf_sb["th4_norm"], alf_sb["ratio_Sw_dB2"])
        phi_bins = []
        for lo_p, hi_p in [(0, 15), (15, 30), (30, 45), (45, 55), (55, 90)]:
            gp = alf_sb[(alf_sb["Phi_P_deg"] >= lo_p) & (alf_sb["Phi_P_deg"] < hi_p)]
            if len(gp) > 0:
                phi_bins.append(dict(
                    Phi_P_range_deg=[lo_p, hi_p],
                    N=int(len(gp)),
                    med_sh_dB2=float(gp["sh_dB2_z025"].median()),
                    med_sh_Sw=float(gp["sh_Sw_z025"].median()),
                    med_Sw_over_dB2=float(gp["ratio_Sw_dB2"].median()),
                    mean_Sw_over_dB2=float(gp["ratio_Sw_dB2"].mean()),
                ))
        th4_test = dict(
            N=int(len(alf_sb)),
            spearman_PhiP_vs_Sw_over_dB2=[float(rs_phi4), float(p_phi4)],
            spearman_th4factor_vs_Sw_over_dB2=[float(rs_th4), float(p_th4)],
            phi_bins=phi_bins,
        )

    # (4) 5-point vs 2-point piecewise power-law interpolation check on Alfvenic band medians (16.8 -> 119.9 Rs):
    interp_check = {}
    band_keys_5 = ["13-22_Rs", "22-35_Rs", "35-55_Rs", "71_Rs_0p33au", "119_Rs_0p57au"]
    if all(k in radial_profile for k in band_keys_5):
        pts5 = []
        for lo, hi, label in bins[:5]:
            s_b = df_all[(df_all["r_rs"] >= lo) & (df_all["r_rs"] < hi) & (df_all["sc_rect"] > 0.4)]
            pts5.append(dict(
                r=float(s_b["r_rs"].median()) * RS_M,
                u=float(s_b["vR_kms"].median()) * 1e3,
                n=float(s_b["n_cm3"].median()) * 1e6,
                Tp=float(s_b["Tp_eV"].median()) * EV_TO_J,
                TRR=float(s_b["T_RR_wave"].median()),
                Asph=float((s_b["A_sph_over_2TRR"] * 2.0 * s_b["T_RR_wave"]).median()),
            ))
        def _int_seg(p1, p2, f1=1.0, f2=1.0):
            rr_s = np.geomspace(p1["r"], p2["r"], 500)
            lf = np.log(rr_s / p1["r"]) / np.log(p2["r"] / p1["r"])
            f_s = f1 * ((f2 / f1) ** lf)
            area = f_s * ((rr_s / RS_M) ** 2)
            u_s = p1["u"] * ((p2["u"] / p1["u"]) ** lf)
            n_s = p1["n"] * ((p2["n"] / p1["n"]) ** lf)
            Tp_s = p1["Tp"] * ((p2["Tp"] / p1["Tp"]) ** lf)
            TRR_s = p1["TRR"] * ((p2["TRR"] / p1["TRR"]) ** lf)
            ar1, ar2 = p1["Asph"] / p1["TRR"], p2["Asph"] / p2["TRR"]
            Asph_s = TRR_s * (ar1 + (ar2 - ar1) * lf)
            wm = float(np.trapezoid(area * u_s * (-np.gradient(TRR_s, rr_s) - Asph_s / rr_s), rr_s))
            wh = float(np.trapezoid(area * u_s * (1.5 * n_s * np.gradient(Tp_s, rr_s) - Tp_s * np.gradient(n_s, rr_s)), rr_s))
            return wm, wh
        wm_2pt, wh_2pt = _int_seg(pts5[0], pts5[-1])
        segs = [_int_seg(pts5[i], pts5[i + 1]) for i in range(4)]
        wm_5pt = float(sum(x[0] for x in segs))
        wh_5pt = float(sum(x[1] for x in segs))
        # Also compute with segment-wise mass-flux normalization f_i = (n_0 u_0 r_0^2) / (n_i u_i r_i^2):
        mf0 = pts5[0]["n"] * pts5[0]["u"] * (pts5[0]["r"] ** 2)
        f_nodes = [mf0 / (pt["n"] * pt["u"] * (pt["r"] ** 2)) for pt in pts5]
        wm_2pt_f, wh_2pt_f = _int_seg(pts5[0], pts5[-1], f_nodes[0], f_nodes[-1])
        segs_f = [_int_seg(pts5[i], pts5[i + 1], f_nodes[i], f_nodes[i + 1]) for i in range(4)]
        wm_5pt_f = float(sum(x[0] for x in segs_f))
        wh_5pt_f = float(sum(x[1] for x in segs_f))
        interp_check = dict(
            r_range_Rs=[float(pts5[0]["r"] / RS_M), float(pts5[-1]["r"] / RS_M)],
            W_mech_2pt=wm_2pt,
            W_mech_5pt=wm_5pt,
            W_mech_5pt_vs_2pt_pct=float((wm_5pt / wm_2pt - 1.0) * 100.0),
            W_heat_p_2pt=wh_2pt,
            W_heat_p_5pt=wh_5pt,
            W_heat_p_5pt_vs_2pt_pct=float((wh_5pt / wh_2pt - 1.0) * 100.0),
            W_mech_2pt_fM=wm_2pt_f,
            W_mech_5pt_fM=wm_5pt_f,
            W_mech_5pt_vs_2pt_fM_pct=float((wm_5pt_f / wm_2pt_f - 1.0) * 100.0),
            W_heat_p_2pt_fM=wh_2pt_f,
            W_heat_p_5pt_fM=wh_5pt_f,
            W_heat_p_5pt_vs_2pt_fM_pct=float((wh_5pt_f / wh_2pt_f - 1.0) * 100.0),
        )

    out = dict(
        radial_profile_Alfvenic=radial_profile,
        theorem_2_3_empirical_test=th_test,
        theorem2_cut_sensitivity=cut_sens,
        theorem3_oblique_PhiP_test=th3_oblique,
        theorem4_parker_angle_test=th4_test,
        two_point_vs_multipoint_ensemble_check=interp_check,
        radial_powerlaw_and_cascade_link=rad_fit,
        psp_fast_radial_scans=scans,
        elapsed_sec=round(time.time() - t0, 1),
    )
    with open(os.path.join(OUT_DIR, "radial_evolution_results.json"), "w") as f:
        json.dump(out, f, indent=2)

    print("\n=== RADIAL PROFILE OF ALFVENIC WIND (13 Rs -> 215 Rs) ===")
    for lbl, v in radial_profile.items():
        print(f"  {lbl:15s} (N={v['n']:2d}, r={v['r_rs_med']:5.1f}Rs, a={v['alpha_med']:.2f}, <z>={v['zbar_med']:.3f}): "
              f"W_ex={v['W_w_exact']['med']:5.2f} (ex/WKB_Bbar={v['ratio_W_ex_WKB_Bbar']['med']:.2f}, R_VA={v['R_VA_Bbar']['med']:.3f}, ex/WKB_|B|={v['ratio_W_ex_WKB']['med']:.2f}) | "
              f"TRR/Pw={v['ratio_TRR_Pw']['med']:.2f} | SB(z>.25) f={v['f_z025']['mean']*100:4.1f}% dB2={v['sh_dB2_z025']['mean']*100:4.1f}% Sw={v['sh_Sw_z025']['mean']*100:4.1f}% | "
              f"patch={v['patch_sh_dB2']['mean']*100:4.1f}% | dW_turb/Rs={v['dW_turb_per_Rs']['med']:.4f}")
    print("\n=== THEOREM 2 & 3 EMPIRICAL TEST (SEPARATED R_VA vs R_alpha) ===")
    print(json.dumps(th_test, indent=2))
    print("\n=== RADIAL POWERLAW & PC-007907 CASCADE LINK ===")
    print(json.dumps(rad_fit, indent=2))
    print("\n=== PSP FAST RADIAL SCANS ===")
    print(json.dumps(scans, indent=2))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--from-saved", action="store_true", help="Recompute radial profiles and Theorem 2/3 tests offline from radial_evolution_intervals.csv")
    args = parser.parse_args()
    t0 = time.time()
    if args.from_saved:
        df_all = pd.read_csv(os.path.join(OUT_DIR, "radial_evolution_intervals.csv"), float_precision="round_trip")
        analyze_and_save(df_all, t0)
        return

    import socket
    import urllib3.util.connection
    urllib3.util.connection.allowed_gai_family = lambda: socket.AF_INET
    sys.path.insert(0, "submission/PC-007907")
    from psp_solo_analysis import load_psp_spc_day
    from wind_analysis import load_wind_day, classify_interval

    download_scan_days()
    rows = []

    # 1. PSP Fast Radial Scans + Perihelia (4-hr blocks)
    all_psp_spi_days = sorted(set(
        FAST_SCAN_DAYS + ["20210428", "20210429", "20210430", "20211120", "20211121",
                          "20220224", "20220225", "20230316", "20230317", "20230318"]
    ))
    for d in all_psp_spi_days:
        df = load_psp_range(f"{d[:4]}-{d[4:6]}-{d[6:8]} 00:00", f"{d[:4]}-{d[4:6]}-{d[6:8]} 23:59", dt_sec=3)
        if df is None or len(df) < 1000:
            continue
        td = pd.Timestamp(f"{d[:4]}-{d[4:6]}-{d[6:8]}")
        tag = "PSP_FAST_SCAN" if d in FAST_SCAN_DAYS else "PSP_PERI"
        for h0 in [0, 4, 8, 12, 16, 20]:
            sub = df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 4))]
            if len(sub) < 600: continue
            # Exclude HCS crossings (require dominant BR polarity >= 80% of samples)
            br_pos = float((sub["BR"] > 0).mean())
            if 0.20 < br_pos < 0.80:
                continue
            e = compute_stream_energetics(sub, dt_sec=3, compute_eps_noncol=True)
            r = flatten_record(tag, f"PSP_{d}_{h0:02d}h", e)
            if r is not None:
                rows.append(r)

    # 2. PSP E1 SPC (2018-11-01..10, 36-54 Rs, 6-hr blocks)
    for d in [f"201811{i:02d}" for i in range(1, 11)]:
        df = load_psp_spc_day(d, dt_sec=3)
        if df is None: continue
        # Convert cs (thermal speed km/s) -> T_eV: (1/2) m_p w_p^2 = k_B T_p
        df["T_eV"] = 0.5 * MP * ((df["cs"] * 1e3) ** 2) / EV_TO_J
        td = df.index[0].floor("D")
        for h0 in [0, 6, 12, 18]:
            sub = df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 6))]
            if len(sub) < 1500: continue
            br_pos = float((sub["BR"] > 0).mean())
            if 0.20 < br_pos < 0.80: continue
            e = compute_stream_energetics(sub, dt_sec=3, compute_eps_noncol=True)
            r = flatten_record("PSP_E1_SPC", f"E1_{d}_{h0:02d}h", e)
            if r is not None:
                rows.append(r)

    # 3. Solar Orbiter (0.32-0.33 au and 0.53-0.59 au, 6-hr blocks, exact COHO1HR daily r_au + Parker-spiral HCS filter!)
    # Exact daily COHO1HR radial distances (au) from solo_solo_coho1hr_merged_mag_plasma_20220[23]01_v01.cdf
    solo_r_au_map = {
        "20220227": 0.5946, "20220228": 0.5829, "20220301": 0.5708,
        "20220302": 0.5575, "20220303": 0.5458, "20220304": 0.5337,
        "20220323": 0.3300, "20220324": 0.3271, "20220325": 0.3200,
        "20220326": 0.3200, "20220327": 0.3200, "20220328": 0.3267, "20220329": 0.3300,
    }
    omega_sun = 2.0 * np.pi / (25.38 * 86400.0)
    for d, r_au in solo_r_au_map.items():
        df = load_solo_range(f"{d[:4]}-{d[4:6]}-{d[6:8]} 00:00", f"{d[:4]}-{d[4:6]}-{d[6:8]} 23:59", r_au * AU_RS, dt_sec=4)
        if df is None: continue
        td = pd.Timestamp(f"{d[:4]}-{d[4:6]}-{d[6:8]}")
        for h0 in [0, 6, 12, 18]:
            sub = df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 6))]
            if len(sub) < 1000: continue
            # Exclude HCS/sector crossings using ideal Parker-spiral field projection B_par
            s_ok = sub[["BR", "BT", "VR"]].dropna()
            if len(s_ok) < 500: continue
            vr_med = float(s_ok["VR"].median()) * 1e3
            tan_p = omega_sun * (r_au * AU_RS * RS_M) / max(vr_med, 1e5)
            cos_p = 1.0 / np.sqrt(1.0 + tan_p**2)
            sin_p = tan_p * cos_p
            b_par = s_ok["BR"].values * cos_p - s_ok["BT"].values * sin_p
            f_pos = float((b_par > 0).mean())
            half = len(b_par) // 2
            if (0.20 < f_pos < 0.80) or (np.median(b_par[:half]) * np.median(b_par[half:]) < 0):
                continue
            e = compute_stream_energetics(sub, dt_sec=4, compute_eps_noncol=True)
            r = flatten_record("SOLO_0p33au" if r_au < 0.45 else "SOLO_0p57au", f"SOLO_{d}_{h0:02d}h", e)
            if r is not None:
                rows.append(r)

    # 4. Wind 1 au (61 qualified slow Alfvenic intervals from PC-007907!)
    df_w = pd.read_csv("submission/PC-007907/wind_intervals_summary.csv")
    w_cache = {}
    for _, wrow in df_w.iterrows():
        d_str = str(int(wrow["date"]))
        h0 = int(wrow["h0"])
        if d_str not in w_cache:
            w_cache[d_str] = load_wind_day(d_str, dt_sec=10)
        dfd = w_cache[d_str]
        t0_w = dfd.index[0].floor("D") + pd.Timedelta(hours=h0)
        sub = dfd.loc[(dfd.index >= t0_w) & (dfd.index < t0_w + pd.Timedelta(hours=8))]
        meta = classify_interval(sub, strict=True)
        if meta is None: continue
        e = compute_wind_energetics(meta)
        r = flatten_record("WIND_1au", f"WIND_{wrow['id']}", e)
        if r is not None:
            rows.append(r)

    df_all = pd.DataFrame(rows)
    analyze_and_save(df_all, t0)


if __name__ == "__main__":
    main()

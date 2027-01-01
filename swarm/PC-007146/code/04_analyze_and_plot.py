#!/usr/bin/env python3
"""
Main statistical analysis, paradox resolution, competing-geometry model comparison,
encounter-blocked bootstrap CIs, sensitivity & convergence suites, synthetic recovery,
and publication-quality figures for PC-007146.

Reads compact tables from submission/PC-007146/data/:
  - events_L26.csv.gz, events_variants.csv.gz, exposure_30s.npz,
    hourly_stats_L26.csv.gz, encounter_summary.csv

Writes tables/JSON to submission/PC-007146/data/ and figures to submission/PC-007146/figures/.
"""
import argparse
import json
import os
import sys
import time
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)
import importlib.util
spec = importlib.util.spec_from_file_location("geom", os.path.join(CODE_DIR, "03_geometry_theory.py"))
geom = importlib.util.module_from_spec(spec)
spec.loader.exec_module(geom)

ROOT = os.path.abspath(os.path.join(CODE_DIR, ".."))
RSUN_KM = 695700.0


def fit_eq4_ols_cr(theta_deg, y, clusters, covars=None, min_pts=6):
    """
    OLS fit of log10(y) = a0 - a1 * cos(2*theta) [+ covars] returning both i.i.d.
    and Liang-Zeger CR1 encounter-clustered standard errors on a1.
    """
    ok = np.isfinite(theta_deg) & np.isfinite(y) & (y > 0)
    if covars is not None:
        for c in covars:
            ok &= np.isfinite(c)
    if np.sum(ok) < min_pts:
        return dict(n=int(np.sum(ok)), a0=np.nan, a1=np.nan, se_iid=np.nan, se_cr=np.nan,
                    gamma=np.nan, g_lo99_iid=np.nan, g_hi99_iid=np.nan, g_lo99_cr=np.nan, g_hi99_cr=np.nan)
    ly = np.log10(y[ok])
    x_th = -np.cos(np.radians(2.0 * theta_deg[ok]))
    cols = [np.ones_like(ly), x_th]
    if covars is not None:
        cols.extend([c[ok] for c in covars])
    X = np.column_stack(cols)
    beta, *_ = np.linalg.lstsq(X, ly, rcond=None)
    resid = ly - X @ beta
    XtXi = np.linalg.pinv(X.T @ X)
    n, k = X.shape
    s2 = float(np.sum(resid * resid)) / max(n - k, 1)
    se_iid = float(np.sqrt(max(XtXi[1, 1] * s2, 0.0)))
    cl = clusters[ok]
    uniq_c = np.unique(cl)
    G = len(uniq_c)
    meat = np.zeros((k, k))
    for uc in uniq_c:
        m = cl == uc
        s = X[m].T @ resid[m]
        meat += np.outer(s, s)
    scale = (G / max(G - 1, 1)) * ((n - 1) / max(n - k, 1))
    cov_cr = scale * (XtXi @ meat @ XtXi)
    se_cr = float(np.sqrt(max(cov_cr[1, 1], 0.0)))
    a0, a1 = float(beta[0]), float(beta[1])
    z99 = 2.5758
    gam = 10.0 ** (2.0 * a1)
    return dict(
        n=int(n), a0=a0, a1=a1, se_iid=se_iid, se_cr=se_cr, gamma=gam,
        g_lo99_iid=10.0 ** (2.0 * (a1 - z99 * se_iid)), g_hi99_iid=10.0 ** (2.0 * (a1 + z99 * se_iid)),
        g_lo99_cr=10.0 ** (2.0 * (a1 - z99 * se_cr)), g_hi99_cr=10.0 ** (2.0 * (a1 + z99 * se_cr)),
    )


def fit_eq4(theta_deg, y, weights=None, min_pts=4):
    """
    Fit Li, Shi & Ding (2026) Eq. (4): log10(X) = a0 - a1 * cos(2 * theta).
    Returns a0, a1, se_a0, se_a1, gamma = 10^(2 a1), gamma_99ci_half (via delta/exact exp).
    """
    ok = np.isfinite(theta_deg) & np.isfinite(y) & (y > 0)
    if weights is not None:
        ok &= np.isfinite(weights) & (weights > 0)
    if np.sum(ok) < min_pts:
        return dict(n=int(np.sum(ok)), a0=np.nan, a1=np.nan, se_a1=np.nan, gamma=np.nan, g_lo99=np.nan, g_hi99=np.nan, g_pm99=np.nan)
    x = np.cos(np.radians(2.0 * theta_deg[ok]))
    ly = np.log10(y[ok])
    if weights is None:
        w = np.ones_like(ly)
    else:
        w = weights[ok]
    w = w / np.mean(w)
    # Weighted OLS: ly = a0 - a1 * x
    X = np.column_stack([np.ones_like(x), -x])
    XtW = X.T * w
    cov_inv = XtW @ X
    if np.linalg.cond(cov_inv) > 1e10:
        return dict(n=int(np.sum(ok)), a0=np.nan, a1=np.nan, se_a1=np.nan, gamma=np.nan, g_lo99=np.nan, g_hi99=np.nan, g_pm99=np.nan)
    cov_b = np.linalg.inv(cov_inv)
    beta = cov_b @ (XtW @ ly)
    resid = ly - X @ beta
    dof = max(len(ly) - 2, 1)
    s2 = np.sum(w * resid * resid) / dof
    se = np.sqrt(np.diag(cov_b) * s2)
    a0, a1 = float(beta[0]), float(beta[1])
    se_a1 = float(se[1])
    gam = 10.0 ** (2.0 * a1)
    z99 = 2.5758
    g_lo = 10.0 ** (2.0 * (a1 - z99 * se_a1))
    g_hi = 10.0 ** (2.0 * (a1 + z99 * se_a1))
    g_pm = gam * np.log(10.0) * 2.0 * z99 * se_a1
    return dict(n=int(np.sum(ok)), a0=a0, a1=a1, se_a1=se_a1, gamma=gam, g_lo99=g_lo, g_hi99=g_hi, g_pm99=g_pm)


def fit_eq4_arith_mean(theta_deg, D, n_bins=9, weights=None):
    """Fit Eq. (4) to binned ARITHMETIC means (matching Cauchy volume-fraction theorem!)."""
    ok = np.isfinite(theta_deg) & np.isfinite(D) & (D > 0)
    th, y = theta_deg[ok], D[ok]
    edges = np.linspace(0.0, 90.0, n_bins + 1)
    mth, my, mw = [], [], []
    for i in range(n_bins):
        m = (th >= edges[i]) & (th < edges[i + 1] if i < n_bins - 1 else th <= edges[i + 1])
        if np.sum(m) >= 5:
            mth.append(np.mean(th[m]))
            my.append(np.mean(y[m]))
            mw.append(float(np.sum(m)))
    return fit_eq4(np.array(mth), np.array(my), weights=np.array(mw), min_pts=4)


def fit_eq4_rate_uncond(df_hr_sub, col_th="th_b0_vc1", col_ds="ds_km", n_bins=9):
    """True exposure-weighted unconditional Poisson rate nu(theta) = sum(N_i)/sum(ds_i) across ALL 1-hr bins (incl. N=0!)."""
    th = df_hr_sub[col_th].to_numpy()
    ns = df_hr_sub["n_sb"].to_numpy()
    ds = df_hr_sub[col_ds].to_numpy() / 1e6  # in 1e6 km
    ok = np.isfinite(th) & np.isfinite(ds) & (ds > 0)
    th, ns, ds = th[ok], ns[ok], ds[ok]
    edges = np.linspace(0.0, 90.0, n_bins + 1)
    mth, mnu, mw = [], [], []
    for i in range(n_bins):
        m = (th >= edges[i]) & (th < edges[i + 1] if i < n_bins - 1 else th <= edges[i + 1])
        if np.sum(m) >= 3 and np.sum(ns[m]) >= 2:
            mth.append(np.mean(th[m]))
            mnu.append(np.sum(ns[m]) / np.sum(ds[m]))
            mw.append(np.sum(ns[m]))  # Fisher weight ~ N
    return fit_eq4(np.array(mth), np.array(mnu), weights=np.array(mw), min_pts=4)


def fit_eq4_fillfrac(ex_sub, col_th="th_b0_vc1", col_sp="sp_vc1", n_bins=9):
    """Direct empirical volume/path filling fraction f_V(theta) = sum(ds_SB)/sum(ds_tot)."""
    th = ex_sub[col_th]
    sp = ex_sub[col_sp]
    w = ex_sub["w_s"]
    in_sb = ex_sub["in_sb_s"]
    ok = np.isfinite(th) & np.isfinite(sp) & (sp > 0) & (w > 0)
    th, ds_tot, ds_sb = th[ok], w[ok] * sp[ok], in_sb[ok] * sp[ok]
    edges = np.linspace(0.0, 90.0, n_bins + 1)
    mth, mf, mw = [], [], []
    for i in range(n_bins):
        m = (th >= edges[i]) & (th < edges[i + 1] if i < n_bins - 1 else th <= edges[i + 1])
        if np.sum(ds_tot[m]) > 0 and np.sum(ds_sb[m]) > 0:
            mth.append(np.sum(th[m] * ds_tot[m]) / np.sum(ds_tot[m]))
            mf.append(np.sum(ds_sb[m]) / np.sum(ds_tot[m]))
            mw.append(np.sum(ds_tot[m]))
    return fit_eq4(np.array(mth), np.array(mf), weights=np.array(mw), min_pts=4)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data_dir", type=str, default=os.path.join(ROOT, "data"))
    ap.add_argument("--fig_dir", type=str, default=os.path.join(ROOT, "figures"))
    ap.add_argument("--n_boot", type=int, default=200)
    ap.add_argument("--n_synth_reps", type=int, default=30)
    args = ap.parse_args()
    os.makedirs(args.fig_dir, exist_ok=True)
    t_start = time.time()

    df_l26 = pd.read_csv(os.path.join(args.data_dir, "events_L26.csv.gz"))
    df_var = pd.read_csv(os.path.join(args.data_dir, "events_variants.csv.gz"))
    df_hr = pd.read_csv(os.path.join(args.data_dir, "hourly_stats_L26.csv.gz"))
    df_sum = pd.read_csv(os.path.join(args.data_dir, "encounter_summary.csv"))
    ex = dict(np.load(os.path.join(args.data_dir, "exposure_30s.npz")))

    # Filter baseline L26 to valid QTN events (matching 2607.10516's 4450/4982 analysis subset)
    q_ev = df_l26[(df_l26["has_qtn"] == 1) & np.isfinite(df_l26["D_vc1"]) & np.isfinite(df_l26["MA"]) & (df_l26["MA"] > 0)].copy()
    print(f"Loaded: {len(df_sum)} encounters | L26 total={len(df_l26)} | L26 QTN={len(q_ev)} | "
          f"variants={len(df_var)} | hourly={len(df_hr)} | exposure_30s={len(ex['w_s'])}")

    # 1. Table 1 validation vs 2607.10516 Table 1
    corr_p = np.corrcoef(df_sum["paper_sb_count"], df_sum["our_L26_total"])[0, 1]
    from scipy.stats import spearmanr
    rho_s, p_s = spearmanr(df_sum["paper_sb_count"], df_sum["our_L26_total"])
    ratio_tot = df_sum["our_L26_total"].sum() / df_sum["paper_sb_count"].sum()
    print(f"\n[TABLE 1] Catalog validation vs 2607.10516 Table 1: "
          f"ours={df_sum['our_L26_total'].sum()} vs paper={df_sum['paper_sb_count'].sum()} "
          f"(ratio={ratio_tot:.3f}, Pearson r={corr_p:.3f}, Spearman rho={rho_s:.3f}, p={p_s:.2e})")
    sub_alf = q_ev[q_ev["MA"] < 1.0]
    print(f"  Sub-Alfvenic (MA<1) events: {len(sub_alf)} (paper: 48) | "
          f"median tau_SB={q_ev['tau_s'].median():.1f}s, median FWHM={q_ev['tau_fwhm_s'].median():.1f}s (ratio={q_ev['tau_s'].median()/q_ev['tau_fwhm_s'].median():.1f}x!), "
          f"median D_vc1/r={np.median(q_ev['D_vc1']/(q_ev['r_Rsun']*RSUN_KM)):.5f} (paper: 0.003)")
    # SPAN-i vs SPC VT cross-check on E02-E05
    spc_sub = q_ev[np.isfinite(q_ev["VT_spc"]) & np.isfinite(q_ev["VT_spi"])]
    if len(spc_sub) > 10:
        print(f"  VT cross-check (E01-E05, N={len(spc_sub)}): median|VT_spi|={np.median(np.abs(spc_sub['VT_spi'])):.1f}, "
              f"median|VT_spc|={np.median(np.abs(spc_sub['VT_spc'])):.1f}, median|diff|={np.median(np.abs(spc_sub['VT_spi']-spc_sub['VT_spc'])):.1f} km/s")

    # 2. Table 2: Resolution of 2607.10516 Table 2 paradox (gamma_nu * gamma_D > 1)
    print("\n[TABLE 2] Ablation of Li, Shi & Ding (2026) Eq. (4) anisotropy & covariate controls:")
    r_ranges = [(10.0, 25.0), (25.0, 40.0), (40.0, 55.0)]
    ablation_rows = []
    ctrl_rows = []
    # Fit empirical M_A_tilde(r) = c * r^p using float64 bin medians (avoids float32 polyfit RankWarning)
    r_x64 = ex["r_Rsun"].astype(np.float64)
    ma_x64 = ex["MA"].astype(np.float64)
    ex_ma_ok = np.isfinite(ma_x64) & (ma_x64 > 0) & np.isfinite(r_x64) & (r_x64 > 0)
    ma_edges = np.linspace(10.0, 55.0, 19)
    mr_b, mm_b = [], []
    for i in range(18):
        kb = ex_ma_ok & (r_x64 >= ma_edges[i]) & (r_x64 < ma_edges[i + 1])
        if np.sum(kb) > 50:
            mr_b.append(0.5 * (ma_edges[i] + ma_edges[i + 1]))
            mm_b.append(float(np.median(ma_x64[kb])))
    p_ma = np.polyfit(np.log(mr_b), np.log(mm_b), 1)
    ma_c, ma_p = float(np.exp(p_ma[1])), float(p_ma[0])
    print(f"  Fitted median background MA(r) = {ma_c:.4f} * (r/Rsun)^{ma_p:.3f} (2607.10516: 0.04 * (r/Rsun)^1.19)")

    z99 = 2.5758
    df_hr_is_hi = df_hr["MA"] > (ma_c * df_hr["r_Rsun"] ** ma_p)
    q_ev_is_hi = q_ev["MA"] > (ma_c * q_ev["r_Rsun"] ** ma_p)

    for r0, r1 in r_ranges:
        ev_r = q_ev[(q_ev["r_Rsun"] >= r0) & (q_ev["r_Rsun"] < r1)].copy()
        hr_r = df_hr[(df_hr["r_Rsun"] >= r0) & (df_hr["r_Rsun"] < r1)].copy()
        hr_pos = hr_r[hr_r["n_sb"] > 0].copy()
        m_ex = (ex["r_Rsun"] >= r0) & (ex["r_Rsun"] < r1)
        ex_r = {k: v[m_ex] for k, v in ex.items()}

        # Exact 2607.10516 Sec. III recipe: conditional nu_SB on N_SB >= 1 dividing by FULL hourly path ds_km!
        f_nu_cond_tot = fit_eq4_ols_cr(hr_pos["th_b0_vc1"].to_numpy(), hr_pos["nu_per_1e6km_tot"].to_numpy(), hr_pos["enc"].to_numpy())
        # Diagnostic: dividing by ambient path outside SBs (ds_amb = ds_km - ds_sb_km)
        f_nu_cond_amb = fit_eq4(hr_pos["th_b0_vc1"].to_numpy(), hr_pos["nu_per_1e6km_amb"].to_numpy())
        f_nu_uncond = fit_eq4_rate_uncond(hr_r, "th_b0_vc1", "ds_km", n_bins=9)
        f_D_geom = fit_eq4_ols_cr(ev_r["th_b0_vc1"].to_numpy(), ev_r["D_vc1"].to_numpy() / RSUN_KM, ev_r["enc"].to_numpy())
        f_D_arith = fit_eq4_arith_mean(ev_r["th_b0_vc1"].to_numpy(), ev_r["D_vc1"].to_numpy() / RSUN_KM, n_bins=9)
        f_tau_geom = fit_eq4(ev_r["th_b0_vc1"].to_numpy(), ev_r["tau_s"].to_numpy())
        f_vc_geom = fit_eq4(ev_r["th_b0_vc1"].to_numpy(), ev_r["vc1_mag"].to_numpy())
        f_fwhm_geom = fit_eq4(ev_r["th_b0_vc1"].to_numpy(), (ev_r["tau_fwhm_s"] * ev_r["vc1_mag"]).to_numpy() / RSUN_KM)
        f_fv = fit_eq4_fillfrac(ex_r, "th_b0_vc1", "sp_vc1", n_bins=9)

        # Propagated 99% CI on prod_L26_tot = gam_nu_cond_tot * gam_D_geom (both i.i.d. and encounter-clustered CR1)
        a_sum = f_nu_cond_tot["a1"] + f_D_geom["a1"]
        se_sum_iid = float(np.hypot(f_nu_cond_tot["se_iid"], f_D_geom["se_iid"]))
        se_sum_cr = float(np.hypot(f_nu_cond_tot["se_cr"], f_D_geom["se_cr"]))
        prod_tot = float(10.0 ** (2.0 * a_sum))
        prod_tot_lo_iid, prod_tot_hi_iid = float(10.0 ** (2.0 * (a_sum - z99 * se_sum_iid))), float(10.0 ** (2.0 * (a_sum + z99 * se_sum_iid)))
        prod_tot_lo_cr, prod_tot_hi_cr = float(10.0 ** (2.0 * (a_sum - z99 * se_sum_cr))), float(10.0 ** (2.0 * (a_sum + z99 * se_sum_cr)))

        # Covariate-controlled Eq. (4) (+ log r, log MA, log VR) on Li's exact nu_tot and D_geom
        hp_ok = hr_pos[np.isfinite(hr_pos["MA"]) & (hr_pos["MA"] > 0) & np.isfinite(hr_pos["VR"]) & (hr_pos["VR"] > 0)].copy()
        ev_ok = ev_r[np.isfinite(ev_r["MA"]) & (ev_r["MA"] > 0) & np.isfinite(ev_r["VR"]) & (ev_r["VR"] > 0)].copy()
        for cname, cols in [
            ("uncontrolled_all", []),
            ("ctrl_r",           ["r_Rsun"]),
            ("ctrl_MA",          ["MA"]),
            ("ctrl_VR",          ["VR"]),
            ("ctrl_r_MA",        ["r_Rsun", "MA"]),
            ("ctrl_r_MA_VR",     ["r_Rsun", "MA", "VR"]),
        ]:
            cov_h = [np.log10(hp_ok[c].to_numpy()) for c in cols] if cols else None
            cov_e = [np.log10(ev_ok[c].to_numpy()) for c in cols] if cols else None
            fn_c = fit_eq4_ols_cr(hp_ok["th_b0_vc1"].to_numpy(), hp_ok["nu_per_1e6km_tot"].to_numpy(), hp_ok["enc"].to_numpy(), covars=cov_h)
            fd_c = fit_eq4_ols_cr(ev_ok["th_b0_vc1"].to_numpy(), ev_ok["D_vc1"].to_numpy() / RSUN_KM, ev_ok["enc"].to_numpy(), covars=cov_e)
            as_c = fn_c["a1"] + fd_c["a1"]
            sei_c = float(np.hypot(fn_c["se_iid"], fd_c["se_iid"]))
            sec_c = float(np.hypot(fn_c["se_cr"], fd_c["se_cr"]))
            ctrl_rows.append({
                "r_bin": f"{int(r0)}-{int(r1)}", "spec": cname,
                "n_hr_pos": fn_c["n"], "n_ev": fd_c["n"],
                "gam_nu": fn_c["gamma"], "gam_nu_lo99_iid": fn_c["g_lo99_iid"], "gam_nu_hi99_iid": fn_c["g_hi99_iid"],
                "gam_D": fd_c["gamma"], "gam_D_lo99_iid": fd_c["g_lo99_iid"], "gam_D_hi99_iid": fd_c["g_hi99_iid"],
                "prod": float(10.0 ** (2.0 * as_c)),
                "prod_lo99_iid": float(10.0 ** (2.0 * (as_c - z99 * sei_c))),
                "prod_hi99_iid": float(10.0 ** (2.0 * (as_c + z99 * sei_c))),
                "prod_lo99_cr": float(10.0 ** (2.0 * (as_c - z99 * sec_c))),
                "prod_hi99_cr": float(10.0 ** (2.0 * (as_c + z99 * sec_c))),
            })
        # Also low-MA / high-MA split matching Li et al. (2026) Table 2 exactly!
        for lbl, is_hi in [("low_MA_split", False), ("high_MA_split", True)]:
            hm = hp_ok[(hp_ok["MA"] > (ma_c * hp_ok["r_Rsun"] ** ma_p)) == is_hi]
            em = ev_ok[(ev_ok["MA"] > (ma_c * ev_ok["r_Rsun"] ** ma_p)) == is_hi]
            fn_m = fit_eq4_ols_cr(hm["th_b0_vc1"].to_numpy(), hm["nu_per_1e6km_tot"].to_numpy(), hm["enc"].to_numpy())
            fd_m = fit_eq4_ols_cr(em["th_b0_vc1"].to_numpy(), em["D_vc1"].to_numpy() / RSUN_KM, em["enc"].to_numpy())
            # Product with ALL-MA D (as in Li Table 2) and with split-MA D
            as_allD = fn_m["a1"] + f_D_geom["a1"]
            sei_allD = float(np.hypot(fn_m["se_iid"], f_D_geom["se_iid"]))
            sec_allD = float(np.hypot(fn_m["se_cr"], f_D_geom["se_cr"]))
            ctrl_rows.append({
                "r_bin": f"{int(r0)}-{int(r1)}", "spec": lbl + "_vs_allD",
                "n_hr_pos": fn_m["n"], "n_ev": f_D_geom["n"],
                "gam_nu": fn_m["gamma"], "gam_nu_lo99_iid": fn_m["g_lo99_iid"], "gam_nu_hi99_iid": fn_m["g_hi99_iid"],
                "gam_D": f_D_geom["gamma"], "gam_D_lo99_iid": f_D_geom["g_lo99_iid"], "gam_D_hi99_iid": f_D_geom["g_hi99_iid"],
                "prod": float(10.0 ** (2.0 * as_allD)),
                "prod_lo99_iid": float(10.0 ** (2.0 * (as_allD - z99 * sei_allD))),
                "prod_hi99_iid": float(10.0 ** (2.0 * (as_allD + z99 * sei_allD))),
                "prod_lo99_cr": float(10.0 ** (2.0 * (as_allD - z99 * sec_allD))),
                "prod_hi99_cr": float(10.0 ** (2.0 * (as_allD + z99 * sec_allD))),
            })
            as_spD = fn_m["a1"] + fd_m["a1"]
            sei_spD = float(np.hypot(fn_m["se_iid"], fd_m["se_iid"]))
            sec_spD = float(np.hypot(fn_m["se_cr"], fd_m["se_cr"]))
            ctrl_rows.append({
                "r_bin": f"{int(r0)}-{int(r1)}", "spec": lbl + "_vs_splitD",
                "n_hr_pos": fn_m["n"], "n_ev": fd_m["n"],
                "gam_nu": fn_m["gamma"], "gam_nu_lo99_iid": fn_m["g_lo99_iid"], "gam_nu_hi99_iid": fn_m["g_hi99_iid"],
                "gam_D": fd_m["gamma"], "gam_D_lo99_iid": fd_m["g_lo99_iid"], "gam_D_hi99_iid": fd_m["g_hi99_iid"],
                "prod": float(10.0 ** (2.0 * as_spD)),
                "prod_lo99_iid": float(10.0 ** (2.0 * (as_spD - z99 * sei_spD))),
                "prod_hi99_iid": float(10.0 ** (2.0 * (as_spD + z99 * sei_spD))),
                "prod_lo99_cr": float(10.0 ** (2.0 * (as_spD - z99 * sec_spD))),
                "prod_hi99_cr": float(10.0 ** (2.0 * (as_spD + z99 * sec_spD))),
            })

        # Grab full-control row for summary table
        full_c = [x for x in ctrl_rows if x["r_bin"] == f"{int(r0)}-{int(r1)}" and x["spec"] == "ctrl_r_MA_VR"][0]

        # Also test vc0 (no V_A!) and tau >= 10s
        ev_r10 = ev_r[ev_r["tau_s"] >= 10]
        f_D_t10 = fit_eq4(ev_r10["th_b0_vc1"].to_numpy(), ev_r10["D_vc1"].to_numpy() / RSUN_KM)
        f_D_vc0 = fit_eq4(ev_r["th_b0_vc0"].to_numpy(), ev_r["D_vc0"].to_numpy() / RSUN_KM)
        f_nu_uncond_vc0 = fit_eq4_rate_uncond(hr_r, "th_b0_vc0", "ds0_km", n_bins=9)
        f_D_ps = fit_eq4(ev_r["th_ps_vc1"].to_numpy(), ev_r["D_vc1"].to_numpy() / RSUN_KM)
        f_nu_uncond_ps = fit_eq4_rate_uncond(hr_r, "th_ps_vc1", "ds_km", n_bins=9)
        row = {
            "r_bin": f"{int(r0)}-{int(r1)}",
            "n_ev": len(ev_r), "n_hr_all": len(hr_r), "n_hr_pos": len(hr_pos),
            "gam_nu_cond_tot": f_nu_cond_tot["gamma"],
            "gam_nu_cond_tot_lo99": f_nu_cond_tot["g_lo99_iid"], "gam_nu_cond_tot_hi99": f_nu_cond_tot["g_hi99_iid"],
            "gam_nu_cond_amb": f_nu_cond_amb["gamma"], "gam_nu_cond_amb_pm": f_nu_cond_amb["g_pm99"],
            "gam_nu_uncond": f_nu_uncond["gamma"], "gam_nu_uncond_pm": f_nu_uncond["g_pm99"],
            "gam_D_geom": f_D_geom["gamma"],
            "gam_D_geom_lo99": f_D_geom["g_lo99_iid"], "gam_D_geom_hi99": f_D_geom["g_hi99_iid"],
            "gam_D_arith": f_D_arith["gamma"], "gam_D_arith_pm": f_D_arith["g_pm99"],
            "gam_tau_geom": f_tau_geom["gamma"], "gam_tau_geom_pm": f_tau_geom["g_pm99"],
            "gam_vc_geom": f_vc_geom["gamma"],
            "gam_fwhm_geom": f_fwhm_geom["gamma"],
            "gam_fV": f_fv["gamma"], "gam_fV_pm": f_fv["g_pm99"],
            "prod_L26_tot_geom": prod_tot,
            "prod_L26_tot_lo99_iid": prod_tot_lo_iid, "prod_L26_tot_hi99_iid": prod_tot_hi_iid,
            "prod_L26_tot_lo99_cr": prod_tot_lo_cr, "prod_L26_tot_hi99_cr": prod_tot_hi_cr,
            "prod_L26_ctrl_rMAVR": full_c["prod"],
            "prod_L26_ctrl_lo99_iid": full_c["prod_lo99_iid"], "prod_L26_ctrl_hi99_iid": full_c["prod_hi99_iid"],
            "prod_L26_amb_geom": f_nu_cond_amb["gamma"] * f_D_geom["gamma"],
            "prod_uncond_arith": f_nu_uncond["gamma"] * f_D_arith["gamma"],
            "gam_D_t10": f_D_t10["gamma"],
            "gam_D_vc0": f_D_vc0["gamma"], "gam_nu_uncond_vc0": f_nu_uncond_vc0["gamma"],
            "prod_vc0": f_nu_uncond_vc0["gamma"] * f_D_vc0["gamma"],
            "gam_D_ps": f_D_ps["gamma"], "gam_nu_uncond_ps": f_nu_uncond_ps["gamma"],
        }
        ablation_rows.append(row)
        print(f"  r={row['r_bin']:5s} (N={row['n_ev']:4d}, hr={row['n_hr_pos']:4d}/{row['n_hr_all']:4d}): "
              f"nu_tot={row['gam_nu_cond_tot']:.2f}, nu_uncond={row['gam_nu_uncond']:.2f} | "
              f"D_geom={row['gam_D_geom']:.2f}, |Vc|={row['gam_vc_geom']:.3f}, fV={row['gam_fV']:.2f} | "
              f"prod_Li_tot={row['prod_L26_tot_geom']:.2f} iid99=[{prod_tot_lo_iid:.2f},{prod_tot_hi_iid:.2f}] "
              f"CR99=[{prod_tot_lo_cr:.2f},{prod_tot_hi_cr:.2f}] | ctrl(r,MA,VR)={full_c['prod']:.2f}")
    df_abl = pd.DataFrame(ablation_rows)
    df_abl.to_csv(os.path.join(args.data_dir, "table2_paradox_ablation.csv"), index=False)
    df_ctrl = pd.DataFrame(ctrl_rows)
    df_ctrl.to_csv(os.path.join(args.data_dir, "table2_li_ablation_controlled.csv"), index=False)

    # Also test empirical filling-fraction P_SB(theta) and binned nu(theta), <D>(theta) at r in [40, 55] & [25, 40]
    bin_profile_rows = []
    th_edges = np.array([0, 10, 20, 30, 40, 50, 60, 70, 90.1])
    for r0, r1 in r_ranges:
        ev_r = q_ev[(q_ev["r_Rsun"] >= r0) & (q_ev["r_Rsun"] < r1)]
        m_ex = (ex["r_Rsun"] >= r0) & (ex["r_Rsun"] < r1)
        for i in range(len(th_edges) - 1):
            tlo, thi = th_edges[i], th_edges[i + 1]
            me = (ev_r["th_b0_vc1"] >= tlo) & (ev_r["th_b0_vc1"] < thi)
            mx = m_ex & (ex["th_b0_vc1"] >= tlo) & (ex["th_b0_vc1"] < thi)
            ds_tot = float(np.sum(ex["w_s"][mx] * ex["sp_vc1"][mx]))
            ds_sb = float(np.sum(ex["in_sb_s"][mx] * ex["sp_vc1"][mx]))
            nev = int(np.sum(me))
            dvals = ev_r.loc[me, "D_vc1"].to_numpy()
            fvals = (ev_r.loc[me, "tau_fwhm_s"] * ev_r.loc[me, "vc1_mag"]).to_numpy()
            bin_profile_rows.append({
                "r_bin": f"{int(r0)}-{int(r1)}", "th_lo": tlo, "th_hi": thi,
                "th_mid": 0.5 * (tlo + thi), "n_ev": nev,
                "ds_tot_1e6km": ds_tot / 1e6,
                "nu_1e6km": nev / (ds_tot / 1e6) if ds_tot > 0 else np.nan,
                "D_mean_km": float(np.mean(dvals)) if nev > 0 else np.nan,
                "D_med_km": float(np.median(dvals)) if nev > 0 else np.nan,
                "D_geom_km": float(10 ** np.mean(np.log10(dvals))) if nev > 0 else np.nan,
                "fwhm_med_km": float(np.median(fvals)) if nev > 0 else np.nan,
                "fV_path": ds_sb / ds_tot if ds_tot > 0 else np.nan,
                "nu_x_Dmean": (nev / ds_tot) * float(np.mean(dvals)) if (ds_tot > 0 and nev > 0) else np.nan,
                "vc1_med_kms": float(np.median(ev_r.loc[me, "vc1_mag"])) if nev > 0 else np.nan,
                "tau_med_s": float(np.median(ev_r.loc[me, "tau_s"])) if nev > 0 else np.nan,
                "MA_med": float(np.median(ex["MA"][mx])) if np.any(mx) else np.nan,
                "r_med": float(np.median(ex["r_Rsun"][mx])) if np.any(mx) else np.nan,
            })
    df_prof = pd.DataFrame(bin_profile_rows)
    df_prof.to_csv(os.path.join(args.data_dir, "binned_theta_profiles.csv"), index=False)

    # 3. Table 3: Censored Joint PPP & Conditional Chord-Only Model Comparison
    print("\n[TABLE 3] Competing 3D Geometry Models (baseline L26 QTN, tau_min=2s, V_cross=vc1, axis=b0):")
    tau_min = 2.0
    ev_D = q_ev["D_vc1"].to_numpy()
    ev_th = q_ev["th_b0_vc1"].to_numpy()
    ev_r = q_ev["r_Rsun"].to_numpy()
    ev_MA = q_ev["MA"].to_numpy()
    ev_VR = q_ev["VR"].to_numpy()
    ev_vc = q_ev["vc1_mag"].to_numpy()

    ex_comp = geom.compress_exposure(ex["w_s"], ex["th_b0_vc1"], ex["r_Rsun"], ex["MA"], ex["VR"], ex["sp_vc1"], n_bins=(8, 7, 4, 12))
    # Also finer quadrature check (12x10x5x18)
    ex_comp_fine = geom.compress_exposure(ex["w_s"], ex["th_b0_vc1"], ex["r_Rsun"], ex["MA"], ex["VR"], ex["sp_vc1"], n_bins=(12, 10, 5, 18))

    model_specs = [
        ("M0_sphere",         dict(fix_A=1.0, fix_bA=0.0, fix_gA=0.0, fix_dA=0.0, use_rate=True)),
        ("M1_const_spheroid", dict(fix_bA=0.0, fix_gA=0.0, fix_dA=0.0, use_rate=True)),
        ("M1_prolate_A6_Wyp", dict(fix_A=6.0, fix_bA=0.0, fix_gA=0.0, fix_dA=0.0, use_rate=True)),
        ("M1_prolate_A10_Lak",dict(fix_A=10.0, fix_bA=0.0, fix_gA=0.0, fix_dA=0.0, use_rate=True)),
        ("M1_oblate_A067_L26",dict(fix_A=1.0/1.5, fix_bA=0.0, fix_gA=0.0, fix_dA=0.0, use_rate=True)),
        ("M2_evol_R_sph",     dict(fix_gA=0.0, fix_dA=0.0, use_rate=True)),
        ("M2_Mozer_bL1_bA1",  dict(fix_bL=1.0, fix_bA=1.0, fix_gA=0.0, fix_dA=0.0, use_rate=True)),
        ("M3_full_spheroid",  dict(use_rate=True)),
        ("M4_noVR_spheroid",  dict(fix_dL=0.0, fix_dA=0.0, fix_dN=True, use_rate=True)),
        ("M5_chord_only_full",dict(use_rate=False)),
        ("M5_chord_only_cst", dict(fix_bA=0.0, fix_gA=0.0, fix_dA=0.0, use_rate=False)),
        ("M5_chord_only_noVR",dict(fix_dL=0.0, fix_dA=0.0, use_rate=False)),
        ("M3_fine_quad",      dict(use_rate=True, ex_comp=ex_comp_fine)),
    ]
    model_rows = []
    fits = {}
    for mname, kw in model_specs:
        ec = kw.pop("ex_comp", ex_comp)
        fit = geom.fit_spheroid_ppp(ev_D, ev_th, ev_r, ev_MA, ev_VR, ev_vc,
                                    ex["w_s"], ex["th_b0_vc1"], ex["r_Rsun"], ex["MA"], ex["VR"], ex["sp_vc1"],
                                    tau_min=tau_min, ex_comp=ec, n_starts=3, **kw)
        fit["model"] = mname
        fits[mname] = fit
        model_rows.append(fit)
        print(f"  {mname:20s}: LL={fit['ll']:10.1f} BIC={fit['bic']:10.1f} | Wp_med={fit['W_perp_med_km']/1e3:6.1f}Mm "
              f"A0={fit['A0']:5.2f} s={fit['s_ln']:.2f} | bL={fit['b_L']:+5.2f} gL={fit['g_L']:+5.2f} dL={fit['d_L']:+5.2f} | "
              f"bA={fit['b_A']:+5.2f} gA={fit['g_A']:+5.2f} dA={fit['d_A']:+5.2f} | b_n={fit['b_n']:+5.2f} g_n={fit['g_n']:+5.2f}")

    df_mod = pd.DataFrame(model_rows)
    df_mod.to_csv(os.path.join(args.data_dir, "table3_model_comparison.csv"), index=False)

    # Profile likelihood scan over fixed aspect ratio A0 for spheroid (rate+chord AND chord-only)
    A_grid = np.array([0.15, 0.25, 0.4, 0.67, 1.0, 1.5, 2.5, 4.0, 6.0, 8.0, 12.0, 20.0])
    prof_rows = []
    for a in A_grid:
        fr = geom.fit_spheroid_ppp(ev_D, ev_th, ev_r, ev_MA, ev_VR, ev_vc,
                                   ex["w_s"], ex["th_b0_vc1"], ex["r_Rsun"], ex["MA"], ex["VR"], ex["sp_vc1"],
                                   tau_min=tau_min, fix_A=a, fix_bA=0.0, fix_gA=0.0, fix_dA=0.0,
                                   use_rate=True, ex_comp=ex_comp, n_starts=1)
        fc = geom.fit_spheroid_ppp(ev_D, ev_th, ev_r, ev_MA, ev_VR, ev_vc,
                                   ex["w_s"], ex["th_b0_vc1"], ex["r_Rsun"], ex["MA"], ex["VR"], ex["sp_vc1"],
                                   tau_min=tau_min, fix_A=a, fix_bA=0.0, fix_gA=0.0, fix_dA=0.0,
                                   use_rate=False, ex_comp=ex_comp, n_starts=1)
        prof_rows.append({"A": a, "ll_joint": fr["ll"], "ll_chord": fc["ll"],
                          "W_perp_med_km": fr["W_perp_med_km"], "b_L": fr["b_L"], "g_L": fr["g_L"]})
    # Also scan cylinder & Wyper hollow ring topologies!
    print("\n  Scanning MC Cylinder & Wyper Hollow Ring topologies (100k rays per theta)...")
    geom_mc_rows = []
    for gname, rrat, alist in [("cylinder", 0.0, [0.5, 1.0, 2.0, 4.0, 6.0, 10.0]),
                               ("ring", 3.0, [0.5, 1.0, 2.0, 4.0, 6.0, 10.0]),
                               ("ring", 6.0, [1.0, 3.0, 6.0])]:
        for a in alist:
            tab = geom.build_geometry_mc_table(gname, a, ring_ratio=rrat, n_th=13, n_rays=100000, seed=17)
            ft = geom.fit_table_ppp(tab, ev_D, ev_th, ev_r, ev_MA, ev_VR, ev_vc, ex_comp, tau_min=tau_min, use_rate=True)
            ftc = geom.fit_table_ppp(tab, ev_D, ev_th, ev_r, ev_MA, ev_VR, ev_vc, ex_comp, tau_min=tau_min, use_rate=False)
            geom_mc_rows.append({
                "geom": gname, "ring_ratio": rrat, "A": a,
                "ll_joint": ft["ll"], "ll_chord": ftc["ll"],
                "W_perp_med_km": ft["W_perp_med_km"], "b_L": ft["b_L"], "g_L": ft["g_L"],
                "max_prod_err": tab["max_prod_err"],
            })
            print(f"    {gname:8s} rr={rrat:3.1f} A={a:4.1f}: LL_joint={ft['ll']:10.1f} LL_chord={ftc['ll']:10.1f} "
                  f"Wp_med={ft['W_perp_med_km']/1e3:5.1f}Mm bL={ft['b_L']:+.2f} gL={ft['g_L']:+.2f}")
    df_prof_A = pd.DataFrame(prof_rows)
    df_prof_A.to_csv(os.path.join(args.data_dir, "profile_likelihood_A.csv"), index=False)
    df_gmc = pd.DataFrame(geom_mc_rows)
    df_gmc.to_csv(os.path.join(args.data_dir, "topology_cylinder_ring.csv"), index=False)

    # MC ray-count convergence check on ring A=6.0 rr=3.0
    mc_conv_rows = []
    for nr in [20000, 100000, 400000]:
        tab = geom.build_geometry_mc_table("ring", 6.0, ring_ratio=3.0, n_th=13, n_rays=nr, seed=99)
        ft = geom.fit_table_ppp(tab, ev_D, ev_th, ev_r, ev_MA, ev_VR, ev_vc, ex_comp, tau_min=tau_min, use_rate=True)
        mc_conv_rows.append({"n_rays": nr, "max_prod_err": tab["max_prod_err"], "ll_joint": ft["ll"],
                             "W_perp_med_km": ft["W_perp_med_km"], "b_L": ft["b_L"], "g_L": ft["g_L"]})
    pd.DataFrame(mc_conv_rows).to_csv(os.path.join(args.data_dir, "convergence_mc_rays.csv"), index=False)

    # 4. Encounter-blocked bootstrap for M3_full_spheroid & M1_const_spheroid & M5_chord_only_full
    print(f"\n[BOOTSTRAP] Running {args.n_boot} encounter-blocked bootstrap resamples...")
    rng = np.random.default_rng(2026)
    encs = sorted(q_ev["enc"].unique())
    ev_by_enc = {e: q_ev[q_ev["enc"] == e] for e in encs}
    ex_by_enc = {}
    for e in encs:
        me = ex["enc"] == e
        ex_by_enc[e] = (ex["w_s"][me], ex["th_b0_vc1"][me], ex["r_Rsun"][me], ex["MA"][me], ex["VR"][me], ex["sp_vc1"][me])

    boot_full, boot_chord, boot_cst = [], [], []
    for b in range(args.n_boot):
        pick = rng.choice(encs, size=len(encs), replace=True)
        eb = pd.concat([ev_by_enc[e] for e in pick], ignore_index=True)
        wb = np.concatenate([ex_by_enc[e][0] for e in pick])
        thb = np.concatenate([ex_by_enc[e][1] for e in pick])
        rb = np.concatenate([ex_by_enc[e][2] for e in pick])
        mb = np.concatenate([ex_by_enc[e][3] for e in pick])
        vb = np.concatenate([ex_by_enc[e][4] for e in pick])
        vcb = np.concatenate([ex_by_enc[e][5] for e in pick])
        ecb = geom.compress_exposure(wb, thb, rb, mb, vb, vcb, n_bins=(6, 6, 3, 10))
        ff = geom.fit_spheroid_ppp(eb["D_vc1"].to_numpy(), eb["th_b0_vc1"].to_numpy(), eb["r_Rsun"].to_numpy(),
                                   eb["MA"].to_numpy(), eb["VR"].to_numpy(), eb["vc1_mag"].to_numpy(),
                                   wb, thb, rb, mb, vb, vcb, tau_min=tau_min, ex_comp=ecb, n_starts=2)
        fc = geom.fit_spheroid_ppp(eb["D_vc1"].to_numpy(), eb["th_b0_vc1"].to_numpy(), eb["r_Rsun"].to_numpy(),
                                   eb["MA"].to_numpy(), eb["VR"].to_numpy(), eb["vc1_mag"].to_numpy(),
                                   wb, thb, rb, mb, vb, vcb, tau_min=tau_min, ex_comp=ecb, use_rate=False, n_starts=2)
        fs = geom.fit_spheroid_ppp(eb["D_vc1"].to_numpy(), eb["th_b0_vc1"].to_numpy(), eb["r_Rsun"].to_numpy(),
                                   eb["MA"].to_numpy(), eb["VR"].to_numpy(), eb["vc1_mag"].to_numpy(),
                                   wb, thb, rb, mb, vb, vcb, tau_min=tau_min, fix_bA=0.0, fix_gA=0.0, fix_dA=0.0,
                                   ex_comp=ecb, n_starts=2)
        boot_full.append(ff); boot_chord.append(fc); boot_cst.append(fs)
        if (b + 1) % 50 == 0:
            print(f"  bootstrap {b+1}/{args.n_boot} ({time.time()-t_start:.1f}s)", flush=True)

    df_bf = pd.DataFrame(boot_full); df_bc = pd.DataFrame(boot_chord); df_bs = pd.DataFrame(boot_cst)
    df_bf.to_csv(os.path.join(args.data_dir, "bootstrap_M3_full.csv.gz"), index=False)
    df_bc.to_csv(os.path.join(args.data_dir, "bootstrap_M5_chord.csv.gz"), index=False)
    df_bs.to_csv(os.path.join(args.data_dir, "bootstrap_M1_const.csv.gz"), index=False)

    ci_cols = ["W_perp_med_km", "W_perp_mean_hit_km", "A0", "b_L", "g_L", "d_L", "b_A", "g_A", "d_A", "b_par", "g_par", "b_n", "g_n"]
    ci_summary = {}
    for label, dbf, fit0 in [("M3_full", df_bf, fits["M3_full_spheroid"]),
                             ("M5_chord", df_bc, fits["M5_chord_only_full"]),
                             ("M1_const", df_bs, fits["M1_const_spheroid"])]:
        ci_summary[label] = {}
        print(f"  95% CI ({label}):")
        for c in ci_cols:
            lo, hi = np.nanquantile(dbf[c], [0.025, 0.975])
            val = fit0[c]
            ci_summary[label][c] = {"est": float(val), "lo95": float(lo), "hi95": float(hi)}
            if c in ("W_perp_med_km", "A0", "b_L", "g_L", "b_A", "g_A", "b_par", "g_par"):
                print(f"    {c:14s}: {val:9.3f}  [{lo:9.3f}, {hi:9.3f}]")
    with open(os.path.join(args.data_dir, "bootstrap_ci_summary.json"), "w") as f:
        json.dump(ci_summary, f, indent=2)

    # 5. Table 4: Comprehensive Sensitivity Suite
    print("\n[TABLE 4] Sensitivity suite (definitions, V_cross frames, axes, tau_min, FWHM, MA regimes):")
    sens_rows = []

    def run_sens(tag, ev_df, col_D, col_th, col_vc, ex_th_a, ex_vc_a, tmin=2.0, use_rate=True, ec_ov=None):
        sub = ev_df[(ev_df["has_qtn"] == 1) & np.isfinite(ev_df[col_D]) & np.isfinite(ev_df[col_th]) & np.isfinite(ev_df[col_vc]) & (ev_df["MA"] > 0)]
        ec = ec_ov if ec_ov is not None else geom.compress_exposure(ex["w_s"], ex_th_a, ex["r_Rsun"], ex["MA"], ex["VR"], ex_vc_a, n_bins=(8, 7, 4, 12))
        f = geom.fit_spheroid_ppp(sub[col_D].to_numpy(), sub[col_th].to_numpy(), sub["r_Rsun"].to_numpy(),
                                  sub["MA"].to_numpy(), sub["VR"].to_numpy(), sub[col_vc].to_numpy(),
                                  ex["w_s"], ex_th_a, ex["r_Rsun"], ex["MA"], ex["VR"], ex_vc_a,
                                  tau_min=tmin, use_rate=use_rate, ex_comp=ec, n_starts=2)
        f["tag"] = tag
        sens_rows.append(f)
        print(f"  {tag:24s}: N={f['n_events']:5d} Wp={f['W_perp_med_km']/1e3:5.1f}Mm A0={f['A0']:5.2f} "
              f"bL={f['b_L']:+5.2f} gL={f['g_L']:+5.2f} bA={f['b_A']:+5.2f} gA={f['g_A']:+5.2f} "
              f"bpar={f['b_par']:+5.2f} gpar={f['g_par']:+5.2f}")

    # Baseline
    run_sens("base_L26_vc1_b0_t2", df_l26, "D_vc1", "th_b0_vc1", "vc1_mag", ex["th_b0_vc1"], ex["sp_vc1"], tmin=2.0, ec_ov=ex_comp)
    # V_cross frames
    run_sens("vc0_noVA_b0",   df_l26, "D_vc0",  "th_b0_vc0",  "vc0_mag",  ex["th_b0_vc0"],  ex["sp_vc0"],  tmin=2.0)
    run_sens("vc05_halfVA_b0",df_l26, "D_vc05", "th_b0_vc05", "vc05_mag", ex["th_b0_vc05"], ex["sp_vc05"], tmin=2.0)
    run_sens("vcsc_sigcVA_b0",df_l26, "D_vcsc", "th_b0_vcsc", "vcsc_mag", ex["th_b0_vcsc"], ex["sp_vcsc"], tmin=2.0)
    run_sens("vc1_fullVT_b0", df_l26, "D_vc1_fullVT", "th_b0_vc1_fullVT", "vc1_fullVT_mag", ex["th_b0_vc1_full"], ex["sp_vc1_full"], tmin=2.0)
    # Alignment axes
    run_sens("axis_radial",   df_l26, "D_vc1", "th_rad_vc1", "vc1_mag", ex["th_rad_vc1"], ex["sp_vc1"], tmin=2.0)
    run_sens("axis_parker",   df_l26, "D_vc1", "th_ps_vc1",  "vc1_mag", ex["th_ps_vc1"],  ex["sp_vc1"], tmin=2.0)
    # Left-censoring thresholds
    for tm in [1.0, 5.0, 10.0, 20.0]:
        run_sens(f"tmin_{int(tm)}s", df_l26, "D_vc1", "th_b0_vc1", "vc1_mag", ex["th_b0_vc1"], ex["sp_vc1"], tmin=tm, ec_ov=ex_comp)
    # FWHM length inside L26 envelopes!
    df_fwhm = df_l26.copy()
    df_fwhm["D_fwhm"] = df_fwhm["tau_fwhm_s"] * df_fwhm["vc1_mag"]
    run_sens("L26_FWHM_joint", df_fwhm, "D_fwhm", "th_b0_vc1", "vc1_mag", ex["th_b0_vc1"], ex["sp_vc1"], tmin=2.0, ec_ov=ex_comp)
    run_sens("L26_FWHM_chord", df_fwhm, "D_fwhm", "th_b0_vc1", "vc1_mag", ex["th_b0_vc1"], ex["sp_vc1"], tmin=2.0, use_rate=False, ec_ov=ex_comp)
    # Variant definitions (chord-only for zb/z05_core since their exposure masks differ slightly? Also joint!)
    for dname in ["z03", "z07", "zb15", "zb25", "z05_core", "Br_rev", "T2h", "T12h"]:
        sub_v = df_var[df_var["def"] == dname]
        if len(sub_v) >= 50:
            run_sens(f"def_{dname}_joint", sub_v, "D_vc1", "th_b0_vc1", "vc1_mag", ex["th_b0_vc1"], ex["sp_vc1"], tmin=2.0, ec_ov=ex_comp)
            run_sens(f"def_{dname}_chord", sub_v, "D_vc1", "th_b0_vc1", "vc1_mag", ex["th_b0_vc1"], ex["sp_vc1"], tmin=2.0, use_rate=False, ec_ov=ex_comp)
    # Solar cycle split: Solar min (E01-E07, 2018-2021) vs Solar max (E15-E24, 2023-2025)
    for tag_sc, cond_e, cond_x in [
        ("cycle_min_E01_07", df_l26["enc"] <= 7, ex["enc"] <= 7),
        ("cycle_max_E15_24", df_l26["enc"] >= 15, ex["enc"] >= 15),
    ]:
        ec_s = geom.compress_exposure(ex["w_s"][cond_x], ex["th_b0_vc1"][cond_x], ex["r_Rsun"][cond_x], ex["MA"][cond_x], ex["VR"][cond_x], ex["sp_vc1"][cond_x], n_bins=(6, 6, 3, 10))
        sub_s = df_l26[cond_e & (df_l26["has_qtn"] == 1) & np.isfinite(df_l26["D_vc1"]) & (df_l26["MA"] > 0)]
        fs = geom.fit_spheroid_ppp(sub_s["D_vc1"].to_numpy(), sub_s["th_b0_vc1"].to_numpy(), sub_s["r_Rsun"].to_numpy(),
                                   sub_s["MA"].to_numpy(), sub_s["VR"].to_numpy(), sub_s["vc1_mag"].to_numpy(),
                                   ex["w_s"][cond_x], ex["th_b0_vc1"][cond_x], ex["r_Rsun"][cond_x], ex["MA"][cond_x], ex["VR"][cond_x], ex["sp_vc1"][cond_x],
                                   tau_min=2.0, ex_comp=ec_s, n_starts=2)
        fs["tag"] = tag_sc; sens_rows.append(fs)
        print(f"  {tag_sc:24s}: N={fs['n_events']:5d} Wp={fs['W_perp_med_km']/1e3:5.1f}Mm A0={fs['A0']:5.2f} "
              f"bL={fs['b_L']:+5.2f} gL={fs['g_L']:+5.2f} bA={fs['b_A']:+5.2f} gA={fs['g_A']:+5.2f}")

    # Low-MA vs High-MA split (matching 2607.10516 Fig. 5: M_A_tilde(r) = ma_c * r^ma_p)
    q_is_hi = q_ev["MA"] > (ma_c * q_ev["r_Rsun"] ** ma_p)
    ex_is_hi = ex["MA"] > (ma_c * ex["r_Rsun"] ** ma_p)
    for tag_mh, ce, cx in [("MA_low_rel_r", ~q_is_hi, ~ex_is_hi), ("MA_high_rel_r", q_is_hi, ex_is_hi)]:
        se = q_ev[ce]
        ec_mh = geom.compress_exposure(ex["w_s"][cx], ex["th_b0_vc1"][cx], ex["r_Rsun"][cx], ex["MA"][cx], ex["VR"][cx], ex["sp_vc1"][cx], n_bins=(6, 5, 3, 10))
        fmh = geom.fit_spheroid_ppp(se["D_vc1"].to_numpy(), se["th_b0_vc1"].to_numpy(), se["r_Rsun"].to_numpy(),
                                    se["MA"].to_numpy(), se["VR"].to_numpy(), se["vc1_mag"].to_numpy(),
                                    ex["w_s"][cx], ex["th_b0_vc1"][cx], ex["r_Rsun"][cx], ex["MA"][cx], ex["VR"][cx], ex["sp_vc1"][cx],
                                    tau_min=2.0, fix_gL=0.0, fix_gA=0.0, ex_comp=ec_mh, n_starts=2)
        fmh["tag"] = tag_mh; sens_rows.append(fmh)
        print(f"  {tag_mh:24s}: N={fmh['n_events']:5d} Wp={fmh['W_perp_med_km']/1e3:5.1f}Mm A0={fmh['A0']:5.2f} "
              f"bL={fmh['b_L']:+5.2f} bA={fmh['b_A']:+5.2f} bpar={fmh['b_par']:+5.2f} b_n={fmh['b_n']:+5.2f}")

    # 4-fold grouped-by-encounter out-of-sample CV log-likelihood (comparing M0, M1, M2, M3)
    print("\n[OOS-CV] 4-fold encounter-grouped cross-validation (log-likelihood per event):")
    cv_rows = []
    enc_sorted = np.array(sorted(q_ev["enc"].unique()))
    for mname, kw in [("M0_sphere", dict(fix_A=1.0, fix_bA=0.0, fix_gA=0.0, fix_dA=0.0, use_rate=False)),
                      ("M1_const_sph", dict(fix_bA=0.0, fix_gA=0.0, fix_dA=0.0, use_rate=False)),
                      ("M2_evol_R", dict(fix_gA=0.0, fix_dA=0.0, use_rate=False)),
                      ("M3_full_chord", dict(use_rate=False))]:
        tot_ll_oos = 0.0; tot_n_oos = 0
        for fold in range(4):
            val_encs = set(enc_sorted[fold::4])
            tr_e = q_ev[~q_ev["enc"].isin(val_encs)]
            va_e = q_ev[q_ev["enc"].isin(val_encs)]
            tr_x = ~np.isin(ex["enc"], list(val_encs))
            ec_tr = geom.compress_exposure(ex["w_s"][tr_x], ex["th_b0_vc1"][tr_x], ex["r_Rsun"][tr_x], ex["MA"][tr_x], ex["VR"][tr_x], ex["sp_vc1"][tr_x], n_bins=(6, 5, 3, 10))
            ft = geom.fit_spheroid_ppp(tr_e["D_vc1"].to_numpy(), tr_e["th_b0_vc1"].to_numpy(), tr_e["r_Rsun"].to_numpy(),
                                       tr_e["MA"].to_numpy(), tr_e["VR"].to_numpy(), tr_e["vc1_mag"].to_numpy(),
                                       ex["w_s"][tr_x], ex["th_b0_vc1"][tr_x], ex["r_Rsun"][tr_x], ex["MA"][tr_x], ex["VR"][tr_x], ex["sp_vc1"][tr_x],
                                       tau_min=2.0, ex_comp=ec_tr, n_starts=2, **kw)
            # Score held-out chord log-likelihood
            D_v = va_e["D_vc1"].to_numpy(); vc_v = va_e["vc1_mag"].to_numpy()
            keep_v = D_v >= 2.0 * vc_v
            D_v, vc_v = D_v[keep_v], vc_v[keep_v]
            th_v = va_e["th_b0_vc1"].to_numpy()[keep_v]
            r_v = va_e["r_Rsun"].to_numpy()[keep_v]
            m_v = va_e["MA"].to_numpy()[keep_v]
            v_v = va_e["VR"].to_numpy()[keep_v]
            Lv = ft["L_perp_med_km"] * (r_v / 30.0) ** ft["b_L"] * (m_v / 3.0) ** ft["g_L"] * (v_v / 350.0) ** ft["d_L"]
            Av = ft["A0"] * (r_v / 30.0) ** ft["b_A"] * (m_v / 3.0) ** ft["g_A"] * (v_v / 350.0) ** ft["d_A"]
            dm_v = geom.spheroid_dmax(Lv, Av, np.sin(np.radians(th_v)))
            lp_v, sv_v = geom.spheroid_lognormal_chord_pdf_and_surv(D_v, dm_v, ft["s_ln"], D_min=2.0 * vc_v)
            tot_ll_oos += float(np.sum(lp_v - np.log(sv_v)))
            tot_n_oos += len(D_v)
        cv_rows.append({"model": mname, "n_oos": tot_n_oos, "ll_oos_total": tot_ll_oos, "ll_oos_per_ev": tot_ll_oos / max(tot_n_oos, 1)})
        print(f"  {mname:16s}: OOS chord LL = {tot_ll_oos:10.1f}  ({tot_ll_oos/max(tot_n_oos,1):.5f} / event)")
    pd.DataFrame(cv_rows).to_csv(os.path.join(args.data_dir, "oos_cv_chord.csv"), index=False)

    # Sub-Alfvenic vs Super-Alfvenic empirical summary (M_A < 1 vs 1..4 vs >4)
    ma_regime_rows = []
    for mtag, mlo, mhi in [("MA<1", 0.0, 1.0), ("1<=MA<3", 1.0, 3.0), ("3<=MA<6", 3.0, 6.0), ("MA>=6", 6.0, 100.0)]:
        se = q_ev[(q_ev["MA"] >= mlo) & (q_ev["MA"] < mhi)]
        mx = (ex["MA"] >= mlo) & (ex["MA"] < mhi)
        if len(se) >= 15 and np.sum(mx) > 50:
            ec_m = geom.compress_exposure(ex["w_s"][mx], ex["th_b0_vc1"][mx], ex["r_Rsun"][mx], ex["MA"][mx], ex["VR"][mx], ex["sp_vc1"][mx], n_bins=(5, 4, 3, 10))
            fm = geom.fit_spheroid_ppp(se["D_vc1"].to_numpy(), se["th_b0_vc1"].to_numpy(), se["r_Rsun"].to_numpy(),
                                       se["MA"].to_numpy(), se["VR"].to_numpy(), se["vc1_mag"].to_numpy(),
                                       ex["w_s"][mx], ex["th_b0_vc1"][mx], ex["r_Rsun"][mx], ex["MA"][mx], ex["VR"][mx], ex["sp_vc1"][mx],
                                       tau_min=2.0, fix_bA=0.0, fix_gA=0.0, fix_dA=0.0, fix_gL=0.0, fix_dL=0.0, ex_comp=ec_m, n_starts=2)
            row_m = {"regime": mtag, "n_ev": len(se), "r_med": float(se["r_Rsun"].median()),
                     "MA_med": float(se["MA"].median()), "W_perp_med_km": fm["W_perp_med_km"],
                     "A0": fm["A0"], "b_L": fm["b_L"], "D_med_km": float(se["D_vc1"].median()),
                     "tau_med_s": float(se["tau_s"].median()), "fwhm_med_s": float(se["tau_fwhm_s"].median())}
            ma_regime_rows.append(row_m)
            print(f"  [MA REGIME] {mtag:8s}: N={len(se):4d} r={row_m['r_med']:4.1f} Wp={row_m['W_perp_med_km']/1e3:5.1f}Mm A0={row_m['A0']:4.2f} bL={row_m['b_L']:+.2f}")
    pd.DataFrame(ma_regime_rows).to_csv(os.path.join(args.data_dir, "ma_regimes.csv"), index=False)

    df_sens = pd.DataFrame(sens_rows)
    df_sens.to_csv(os.path.join(args.data_dir, "table4_sensitivity.csv"), index=False)

    # 6. Synthetic Ground-Truth Recovery + Multi-Seed Identifiability Ensemble on REAL PSP Exposure
    print("\n[SYNTHETIC] Ground-truth recovery & multi-seed identifiability ensemble using REAL PSP exposure:")
    synth_cases = [
        ("Prolate_A8_Wyper_Laker", 15000.0, 0.9, 8.0, 1.0, 0.0, 0.0, 0.0, 2.0),
        ("Oblate_A0.5_L26",        30000.0, 0.9, 0.5, 1.0, 0.0, 0.0, 0.0, 2.0),
        ("Sphere_A1.0",            25000.0, 0.9, 1.0, 1.0, 0.0, 0.0, 0.0, 2.0),
        ("Mozer_bL1_bA1",          15000.0, 0.8, 4.0, 1.0, 0.0, 1.0, 0.0, 2.0),
        ("Prolate_A6_gL05",        15000.0, 0.85,6.0, 0.8, 0.5, 0.0,-0.3, 2.0),
    ]
    synth_rows = []
    ens_rows = []
    ex_use = geom.compress_exposure(ex["w_s"], ex["th_b0_vc1"], ex["r_Rsun"], ex["MA"], ex["VR"], ex["sp_vc1"], n_bins=(8, 7, 4, 12))
    sx_u = np.sin(np.radians(ex_use["th"]))
    for label, L0, s_ln, A0, bL, gL, bA, gA, tmin in synth_cases:
        Lx = L0 * (ex_use["r"] / 30.0) ** bL * (ex_use["MA"] / 3.0) ** gL
        Ax = A0 * (ex_use["r"] / 30.0) ** bA * (ex_use["MA"] / 3.0) ** gA
        sig_x = geom.spheroid_sigma(Lx, Ax, sx_u) * np.exp(2.0 * s_ln * s_ln)
        n_rel = (ex_use["r"] / 30.0) ** 0.3 * (ex_use["MA"] / 3.0) ** 0.5
        lam = n_rel * sig_x * ex_use["ds"]
        lam *= (len(q_ev) * 1.1 / np.sum(lam))
        W_tr = 2.0 * L0
        Wpar_tr = W_tr * A0
        bpar_tr = bL + bA
        gpar_tr = gL + gA
        # Run n_synth_reps realizations (rep 0 saved to synthetic_recovery.csv for single-draw audit)
        m3_recs, m1_recs = [], []
        run_m1 = (bA == 0.0 and gA == 0.0)
        for rep in range(max(args.n_synth_reps, 1)):
            cnt = rng.poisson(lam)
            idx = np.repeat(np.arange(len(lam)), cnt)
            Z = rng.normal(2.0 * s_ln, 1.0, len(idx))
            u2 = rng.uniform(0.0, 1.0, len(idx))
            D_s = geom.spheroid_dmax(Lx[idx] * np.exp(s_ln * Z), Ax[idx], sx_u[idx]) * np.sqrt(1.0 - u2)
            ok = D_s >= tmin * ex_use["vc"][idx]
            idx, D_s = idx[ok], D_s[ok]
            fs = geom.fit_spheroid_ppp(D_s, ex_use["th"][idx], ex_use["r"][idx], ex_use["MA"][idx], ex_use["VR"][idx], ex_use["vc"][idx],
                                       ex["w_s"], ex["th_b0_vc1"], ex["r_Rsun"], ex["MA"], ex["VR"], ex["sp_vc1"],
                                       tau_min=tmin, ex_comp=ex_use, n_starts=2)
            m3_recs.append(fs)
            if rep == 0:
                fD_naive = fit_eq4(ex_use["th"][idx], D_s / RSUN_KM)
                f_rat = fit_eq4_arith_mean(ex_use["th"][idx], D_s / RSUN_KM, n_bins=9)
                synth_rows.append({
                    "case": label, "true_W_km": W_tr, "est_W_km": fs["W_perp_med_km"],
                    "true_Wpar_km": Wpar_tr, "est_Wpar_km": fs["W_perp_med_km"] * fs["A0"],
                    "true_A0": A0, "est_A0": fs["A0"], "true_bL": bL, "est_bL": fs["b_L"],
                    "true_gL": gL, "est_gL": fs["g_L"], "true_bA": bA, "est_bA": fs["b_A"],
                    "true_gA": gA, "est_gA": fs["g_A"],
                    "true_bpar": bpar_tr, "est_bpar": fs["b_par"],
                    "true_gpar": gpar_tr, "est_gpar": fs["g_par"],
                    "naive_gam_D_geom": fD_naive["gamma"], "naive_gam_D_arith": f_rat["gamma"],
                    "n_ev": fs["n_events"],
                })
                print(f"  [rep0] {label:23s}: Wp={fs['W_perp_med_km']/1e3:5.1f}({W_tr/1e3:4.1f}) "
                      f"Wpar={fs['W_perp_med_km']*fs['A0']/1e3:5.1f}({Wpar_tr/1e3:5.1f}) A0={fs['A0']:4.2f}({A0:4.2f}) | "
                      f"bL={fs['b_L']:+.2f}({bL:+.2f}) bA={fs['b_A']:+.2f}({bA:+.2f}) bpar={fs['b_par']:+.2f}({bpar_tr:+.2f})")
            if run_m1:
                f1 = geom.fit_spheroid_ppp(D_s, ex_use["th"][idx], ex_use["r"][idx], ex_use["MA"][idx], ex_use["VR"][idx], ex_use["vc"][idx],
                                           ex["w_s"], ex["th_b0_vc1"], ex["r_Rsun"], ex["MA"], ex["VR"], ex["sp_vc1"],
                                           tau_min=tmin, fix_bA=0.0, fix_gA=0.0, fix_dA=0.0, ex_comp=ex_use, n_starts=2)
                m1_recs.append(f1)

        def summarize_ens(recs, fit_mode):
            df_r = pd.DataFrame(recs)
            df_r["W_par_med_km"] = df_r["W_perp_med_km"] * df_r["A0"]
            row_e = {
                "case": label, "fit_mode": fit_mode, "n_reps": len(df_r),
                "true_W_km": W_tr, "true_Wpar_km": Wpar_tr, "true_A0": A0,
                "true_bL": bL, "true_bA": bA, "true_bpar": bpar_tr,
                "true_gL": gL, "true_gA": gA, "true_gpar": gpar_tr,
            }
            for col, tru in [
                ("W_perp_med_km", W_tr), ("W_par_med_km", Wpar_tr), ("A0", A0),
                ("b_L", bL), ("b_A", bA), ("b_par", bpar_tr),
                ("g_L", gL), ("g_A", gA), ("g_par", gpar_tr),
            ]:
                arr = df_r[col].to_numpy()
                row_e[f"{col}_med"] = float(np.median(arr))
                row_e[f"{col}_p10"] = float(np.quantile(arr, 0.10))
                row_e[f"{col}_p90"] = float(np.quantile(arr, 0.90))
                row_e[f"{col}_rmse"] = float(np.sqrt(np.mean((arr - tru) ** 2)))
            ens_rows.append(row_e)
            print(f"  [ENS {fit_mode:8s} n={len(df_r):2d}] {label:23s}: "
                  f"Wp={row_e['W_perp_med_km_med']/1e3:5.1f}[{row_e['W_perp_med_km_p10']/1e3:4.1f},{row_e['W_perp_med_km_p90']/1e3:5.1f}] "
                  f"Wpar={row_e['W_par_med_km_med']/1e3:5.1f}[{row_e['W_par_med_km_p10']/1e3:4.1f},{row_e['W_par_med_km_p90']/1e3:5.1f}] "
                  f"A0={row_e['A0_med']:4.2f}[{row_e['A0_p10']:4.2f},{row_e['A0_p90']:4.2f}] | "
                  f"bL={row_e['b_L_med']:+.2f}(rmse {row_e['b_L_rmse']:.2f}) bA={row_e['b_A_med']:+.2f}(rmse {row_e['b_A_rmse']:.2f}) "
                  f"bpar={row_e['b_par_med']:+.2f}(rmse {row_e['b_par_rmse']:.2f})")

        summarize_ens(m3_recs, "M3_full")
        if run_m1:
            summarize_ens(m1_recs, "M1_const")

    pd.DataFrame(synth_rows).to_csv(os.path.join(args.data_dir, "synthetic_recovery.csv"), index=False)
    pd.DataFrame(ens_rows).to_csv(os.path.join(args.data_dir, "synthetic_recovery_ensemble.csv"), index=False)

    # 7. Figures
    make_figures(args.fig_dir, df_prof, df_abl, df_prof_A, df_gmc, fits, ci_summary, df_sens, df_sum, q_ev)
    print(f"\nAll analysis and figures completed in {time.time()-t_start:.1f}s!")


def make_figures(fig_dir, df_prof, df_abl, df_prof_A, df_gmc, fits, ci_summary, df_sens, df_sum, q_ev):
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})

    # Fig 1: Paradox ablation — nu(theta), D(theta), f_V(theta), and corrected Li-recipe product with 99% CIs
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 7.8))
    colors = {"10-25": "#d95f02", "25-40": "#7570b3", "40-55": "#1b9e77"}
    for rb, c in colors.items():
        s = df_prof[(df_prof["r_bin"] == rb) & (df_prof["n_ev"] >= 5)]
        axes[0, 0].plot(s["th_mid"], s["nu_1e6km"], "o-", color=c, label=f"{rb} $R_\\odot$")
        axes[0, 1].plot(s["th_mid"], s["D_mean_km"] / 1e3, "o-", color=c, label=f"{rb} $R_\\odot$ mean")
        axes[0, 1].plot(s["th_mid"], s["D_med_km"] / 1e3, "s--", color=c, alpha=0.6, label=f"{rb} $R_\\odot$ med")
        axes[1, 0].plot(s["th_mid"], s["fV_path"], "o-", color=c, label=f"{rb} $R_\\odot$ path $f_V$")
    axes[0, 0].set_ylabel(r"Uncond. rate $\nu_{SB}$ [per $10^6$ km]"); axes[0, 0].set_yscale("log"); axes[0, 0].set_title("(a) Exposure-weighted crossing rate")
    axes[0, 0].legend(fontsize=8)
    axes[0, 1].set_ylabel(r"Intercept length $D_{SB}$ [$10^3$ km]"); axes[0, 1].set_yscale("log"); axes[0, 1].set_title("(b) Mean vs median chord length")
    axes[0, 1].legend(fontsize=7.2, ncol=2)
    axes[1, 0].set_ylabel(r"Filling fraction $f_V(\theta_{VB})$"); axes[1, 0].set_xlabel(r"$\theta_{VB}$ [deg]")
    axes[1, 0].set_title(r"(c) Empirical path filling fraction $f_V(\theta_{VB})$ (non-constant)")
    axes[1, 0].legend(fontsize=8)
    for ax in (axes[0, 0], axes[0, 1]):
        ax.set_xlabel(r"$\theta_{VB}$ [deg]")

    x = np.arange(len(df_abl))
    axd = axes[1, 1]
    # Plot corrected Li-recipe product (nu_tot * D_geom) with i.i.d. and CR1 99% CIs vs (r, MA, VR)-controlled product
    p_li = df_abl["prod_L26_tot_geom"].to_numpy()
    lo_i = df_abl["prod_L26_tot_lo99_iid"].to_numpy(); hi_i = df_abl["prod_L26_tot_hi99_iid"].to_numpy()
    lo_c = df_abl["prod_L26_tot_lo99_cr"].to_numpy(); hi_c = df_abl["prod_L26_tot_hi99_cr"].to_numpy()
    p_ct = df_abl["prod_L26_ctrl_rMAVR"].to_numpy()
    lo_ct = df_abl["prod_L26_ctrl_lo99_iid"].to_numpy(); hi_ct = df_abl["prod_L26_ctrl_hi99_iid"].to_numpy()
    axd.errorbar(x - 0.16, p_li, yerr=[p_li - lo_c, hi_c - p_li], fmt="none", ecolor="#e41a1c", alpha=0.35, lw=4.0, label=r"Li recipe CR1 99% CI")
    axd.errorbar(x - 0.16, p_li, yerr=[p_li - lo_i, hi_i - p_li], fmt="o", color="#e41a1c", ms=6.5, capsize=4, lw=1.6, label=r"Li recipe ($\nu_{\rm tot}\cdot D_{\rm geom}$, i.i.d. 99% CI)")
    axd.errorbar(x + 0.16, p_ct, yerr=[p_ct - lo_ct, hi_ct - p_ct], fmt="s", color="#377eb8", ms=6.5, capsize=4, lw=1.6, label=r"+ $(r, M_A, V_R)$ controls (i.i.d. 99% CI)")
    # Overlay Li+2026 Table 2 high-MA published products (6.61, 3.16, 2.29)
    axd.plot(x, [6.61, 3.16, 2.29], "D", color="k", ms=5.5, mfc="none", mew=1.5, label=r"Li+2026 Table 2 (high-$M_A$)")
    axd.axhline(1.0, color="k", ls="--", lw=1.2)
    axd.set_yscale("log"); axd.set_ylim(0.05, 120.0)
    axd.set_xticks(x); axd.set_xticklabels([f"{r} $R_\\odot$" for r in df_abl["r_bin"]])
    axd.set_ylabel(r"Product $\gamma_\nu \cdot \gamma_D$")
    axd.set_title(r"(d) Li-recipe ablation ($\nu_{\rm tot}$) & covariate control")
    axd.legend(fontsize=7.0, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig1_paradox_ablation.png"))
    plt.close(fig)

    # Fig 2: Profile log-likelihood over aspect ratio A (spheroid, cylinder, Wyper ring)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.3))
    llj_max = df_prof_A["ll_joint"].max()
    llc_max = df_prof_A["ll_chord"].max()
    ax1.plot(df_prof_A["A"], df_prof_A["ll_joint"] - llj_max, "o-", color="#1b9e77", lw=2, label="Spheroid (joint rate+chord)")
    ax1.plot(df_prof_A["A"], df_prof_A["ll_chord"] - llc_max, "s--", color="#7570b3", lw=1.8, label="Spheroid (chord-only)")
    for (gn, rr), col, mk in [(("cylinder", 0.0), "#d95f02", "^"), (("ring", 3.0), "#e7298a", "D"), (("ring", 6.0), "#e6ab02", "v")]:
        sg = df_gmc[(df_gmc["geom"] == gn) & (df_gmc["ring_ratio"] == rr)]
        if len(sg):
            lbl = f"{gn}" if rr == 0 else f"ring ($R/\\Delta r={rr:.0f}$)"
            ax1.plot(sg["A"], sg["ll_joint"] - llj_max, mk + ":", color=col, ms=6, label=f"{lbl} (joint)")
    ax1.set_xscale("log"); ax1.set_xlabel(r"Aspect ratio $A = L_\parallel / L_\perp$")
    ax1.set_ylabel(r"$\Delta \ln \mathcal{L}$ (vs best constant-$A$ spheroid)")
    ax1.set_ylim(-max(300.0, float((llj_max - df_prof_A["ll_joint"].min()) * 0.25)), 15.0)
    ax1.axvline(1.0, color="gray", ls=":", lw=1)
    ax1.axvline(0.67, color="#e41a1c", ls="--", lw=1, alpha=0.7, label="L26 (0.67)")
    ax1.axvline(6.5, color="#377eb8", ls="--", lw=1, alpha=0.7, label="Wyper/Laker (5–10)")
    ax1.set_title("(a) Aspect-ratio profile likelihood")
    ax1.legend(fontsize=7.2, loc="lower left")

    # Panel (b): our catalog count validation vs 2607.10516 Table 1
    ax2.plot(df_sum["enc"], df_sum["paper_sb_count"], "ko-", ms=4, label="Li et al. (2026) Table 1")
    ax2.plot(df_sum["enc"], df_sum["our_L26_total"], "s--", color="#1b9e77", ms=4, label="Our L26 rebuild (E01–E24)")
    ax2.set_xlabel("PSP Encounter"); ax2.set_ylabel("Identified switchbacks")
    ax2.set_title("(b) Catalog reproduction across E01–E24")
    ax2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_geometry_profile.png"))
    plt.close(fig)

    # Fig 3: Radial & Mach scaling of W_perp(R, MA) and A(R, MA) vs prior literature
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4))
    rg = np.linspace(10, 55, 80)
    c_full = ci_summary["M3_full"]
    for ma_v, ls, col, lbl in [(1.5, "--", "#377eb8", r"$M_A=1.5$"), (3.0, "-", "#1b9e77", r"$M_A=3.0$"), (6.0, ":", "#d95f02", r"$M_A=6.0$")]:
        Wp = c_full["W_perp_med_km"]["est"] * (rg / 30.0) ** c_full["b_L"]["est"] * (ma_v / 3.0) ** c_full["g_L"]["est"]
        A = c_full["A0"]["est"] * (rg / 30.0) ** c_full["b_A"]["est"] * (ma_v / 3.0) ** c_full["g_A"]["est"]
        ax1.plot(rg, Wp / 1e3, ls, color=col, lw=2, label=f"M3_full {lbl}")
        ax2.plot(rg, A, ls, color=col, lw=2, label=f"M3_full {lbl}")
    # Reference scalings
    ax1.plot(rg, 50.0 * (rg / 40.0), "k-.", lw=1.2, alpha=0.6, label=r"Laker/Mozer $\propto R$ (50 Mm @ 40$R_\odot$)")
    ax2.axhline(10.0, color="k", ls="-.", lw=1.1, alpha=0.6, label="Laker+2021 ($A\\sim10$)")
    ax2.axhspan(5.0, 8.0, color="#377eb8", alpha=0.12, label="Wyper+2026 ($A\\sim5$–$8$)")
    ax2.axhline(1.0 / 1.5, color="#e41a1c", ls="--", lw=1.1, alpha=0.7, label="Li+2026 ($A\\sim0.67$)")
    ax2.plot(rg, 2.0 * (rg / 20.0), color="#7570b3", ls=":", lw=1.4, label=r"Mozer+2021 slope $A\propto R$")
    ax1.set_xlabel(r"Heliocentric distance $R$ [$R_\odot$]"); ax1.set_ylabel(r"Median transverse width $W_\perp$ [$10^3$ km]")
    ax1.set_yscale("log"); ax1.set_title("(a) Transverse width scaling $W_\\perp(R, M_A)$"); ax1.legend(fontsize=7.3)
    ax2.set_xlabel(r"Heliocentric distance $R$ [$R_\odot$]"); ax2.set_ylabel(r"Aspect ratio $A = L_\parallel / L_\perp$")
    ax2.set_yscale("log"); ax2.set_ylim(0.2, 30.0); ax2.set_title("(b) Aspect ratio $A(R, M_A)$ vs literature"); ax2.legend(fontsize=7.2)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_radial_mach_scaling.png"))
    plt.close(fig)

    # Fig 4: Forest plot of A0, b_L, g_L, b_A across sensitivity tests
    sel_tags = ["base_L26_vc1_b0_t2", "vc0_noVA_b0", "vc05_halfVA_b0", "vcsc_sigcVA_b0", "vc1_fullVT_b0",
                "axis_radial", "axis_parker", "tmin_5s", "tmin_10s", "L26_FWHM_joint",
                "def_zb15_joint", "def_zb25_joint", "def_z05_core_joint", "def_z03_joint", "def_z07_joint",
                "def_T2h_joint", "def_T12h_joint", "cycle_min_E01_07", "cycle_max_E15_24"]
    ss = df_sens[df_sens["tag"].isin(sel_tags)].copy()
    ss["ord"] = ss["tag"].apply(lambda t: sel_tags.index(t))
    ss = ss.sort_values("ord", ascending=False)
    fig, axes = plt.subplots(1, 5, figsize=(13.8, 6.2), sharey=True)
    y = np.arange(len(ss))
    panels = [("A0", r"$A_0$ (@ $30R_\odot, M_A=3$)", True, 1.0),
              ("b_L", r"$\beta_\perp$ ($W_\perp\propto R^{\beta_\perp}$)", False, 1.0),
              ("b_A", r"$\beta_A$ ($A\propto R^{\beta_A}$)", False, 0.0),
              ("b_par", r"$\beta_\parallel = \beta_\perp + \beta_A$", False, 1.0),
              ("g_par", r"$\gamma_\parallel = \gamma_\perp + \gamma_A$", False, 0.0)]
    for ax, (col, title, is_log, ref) in zip(axes, panels):
        ax.plot(ss[col], y, "o", color="#1b9e77", ms=6)
        ax.axvline(ref, color="k", ls="--", lw=1, alpha=0.6)
        if is_log:
            ax.set_xscale("log")
        ax.set_xlabel(title)
    axes[0].set_yticks(y); axes[0].set_yticklabels(ss["tag"], fontsize=8)
    fig.suptitle("Sensitivity of inferred switchback geometry & scalings across definitions, frames, axes, and cycle", fontsize=10.5)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig4_sensitivity_forest.png"))
    plt.close(fig)


if __name__ == "__main__":
    main()

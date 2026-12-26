#!/usr/bin/env python3
"""Comprehensive statistical, DAG/collinearity, sensitivity, and figure-generation script
for PC-006666 (helicity-barrier cross-helicity scaling of k_{perp,1} * rho_i).

Reads compact derived PSP tables (plus synthetic calibration JSON) and outputs:
  - analysis_results.json (all headline numbers, CIs, sensitivity tables, VIFs, model comparisons)
  - 4 publication-quality PNG figures in submission/PC-006666/figures/
"""

import os
import json
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.linear_model import HuberRegressor

BASE = ""
SUB_DIR = os.path.join(BASE, "submission", "PC-006666")
FIG_DIR = os.path.join(SUB_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def ols_hc1(X, y, names=None):
    """OLS with HC1 heteroskedasticity-robust SEs, R^2, and VIFs."""
    n, p = X.shape
    XtX = X.T @ X
    inv = np.linalg.inv(XtX)
    beta = inv @ (X.T @ y)
    resid = y - X @ beta
    rss = float(np.sum(resid**2))
    tss = float(np.sum((y - np.mean(y))**2))
    r2 = 1.0 - rss / max(tss, 1e-30)
    adj_r2 = 1.0 - (1.0 - r2) * (n - 1) / max(n - p, 1)
    meat = X.T @ (X * (resid**2)[:, None])
    V_hc1 = (n / max(n - p, 1)) * inv @ meat @ inv
    se = np.sqrt(np.maximum(np.diag(V_hc1), 0.0))
    # VIF for non-intercept cols (assuming col 0 is intercept if const)
    vifs = {}
    if names and p > 2:
        has_const = np.allclose(X[:, 0], 1.0)
        start = 1 if has_const else 0
        for j in range(start, p):
            others = [k for k in range(p) if k != j]
            if len(others) >= 1:
                bo = np.linalg.lstsq(X[:, others], X[:, j], rcond=None)[0]
                rj = X[:, j] - X[:, others] @ bo
                ss_res = float(np.sum(rj**2))
                ss_tot = float(np.sum((X[:, j] - np.mean(X[:, j]))**2))
                r2j = 1.0 - ss_res / max(ss_tot, 1e-30)
                vifs[names[j]] = float(1.0 / max(1.0 - r2j, 1e-6))
    return beta, se, r2, adj_r2, resid, vifs


def cluster_se_and_boot(X, y, clusters, B=2000, seed=42):
    """Analytical CR1 encounter-cluster SEs AND encounter-cluster bootstrap 95% CIs."""
    n, p = X.shape
    XtX = X.T @ X
    inv = np.linalg.inv(XtX)
    beta = inv @ (X.T @ y)
    resid = y - X @ beta
    u_cl = np.unique(clusters)
    G = len(u_cl)
    meat = np.zeros((p, p))
    cl_idx = {}
    for g in u_cl:
        m = (clusters == g)
        cl_idx[g] = m
        sg = X[m].T @ resid[m]
        meat += np.outer(sg, sg)
    scale = (G / max(G - 1, 1)) * ((n - 1) / max(n - p, 1))
    V_cr = scale * inv @ meat @ inv
    se_cr = np.sqrt(np.maximum(np.diag(V_cr), 0.0))

    # Cluster bootstrap (resample encounters with replacement; use pinv/lstsq for FE stability)
    rng = np.random.default_rng(seed)
    boots = np.empty((B, p))
    ok_b = 0
    for b in range(B):
        picks = rng.choice(u_cl, size=G, replace=True)
        idxs = [np.where(cl_idx[g])[0] for g in picks]
        ii = np.concatenate(idxs)
        Xb, yb = X[ii], y[ii]
        try:
            boots[ok_b] = np.linalg.lstsq(Xb, yb, rcond=None)[0]
            ok_b += 1
        except Exception:
            pass
    boots = boots[:ok_b]
    ci_lo = np.percentile(boots, 2.5, axis=0)
    ci_hi = np.percentile(boots, 97.5, axis=0)
    se_boot = np.std(boots, axis=0, ddof=1)
    return beta, se_cr, se_boot, ci_lo, ci_hi, G


def mcintyre_binned(df, y_col, x_col, c_col="log_conv", n_bins=8):
    sub = df[[y_col, x_col, c_col]].dropna()
    if len(sub) < 60:
        return {"pooled_b": np.nan, "pooled_se": np.nan, "n_bins_used": 0, "bins": []}
    qs = np.quantile(sub[c_col], np.linspace(0, 1, n_bins + 1))
    qs[0] -= 1e-6; qs[-1] += 1e-6
    bins = []
    ws, bs = [], []
    for k in range(n_bins):
        m = (sub[c_col] >= qs[k]) & (sub[c_col] < qs[k + 1])
        sb = sub[m]
        if len(sb) < 20:
            continue
        X = np.column_stack([np.ones(len(sb)), sb[x_col].to_numpy()])
        y = sb[y_col].to_numpy()
        b, se, r2, _, _, _ = ols_hc1(X, y)
        if np.isfinite(se[1]) and se[1] > 0:
            w = 1.0 / (se[1]**2)
            ws.append(w); bs.append(b[1])
            bins.append({
                "bin": k, "n": int(len(sb)),
                "c_lo": float(10**qs[k]), "c_hi": float(10**qs[k + 1]),
                "b": float(b[1]), "se": float(se[1]),
            })
    if not ws:
        return {"pooled_b": np.nan, "pooled_se": np.nan, "n_bins_used": 0, "bins": []}
    ws = np.array(ws); bs = np.array(bs)
    return {
        "pooled_b": float(np.sum(ws * bs) / np.sum(ws)),
        "pooled_se": float(1.0 / np.sqrt(np.sum(ws))),
        "n_bins_used": len(ws),
        "n_total": int(len(sub)),
        "bins": bins,
    }


def add_derived_cols(df):
    d = df.copy()
    d["abs_sc"] = d["sigma_c"].abs()
    d["abs_sc_perp"] = d["sigma_c_perp"].abs()
    # Clip away from 1.0 to avoid log(0)
    sc_clip = np.clip(d["abs_sc"], 0.0, 0.985)
    scp_clip = np.clip(d["abs_sc_perp"], 0.0, 0.985)
    d["log_1m_sc"] = np.log10(1.0 - sc_clip)
    d["log_1m_scp"] = np.log10(1.0 - scp_clip)
    d["log_ratio_lgs"] = np.log10((1.0 - sc_clip) / (1.0 + sc_clip))  # Candidate A: LGS07
    d["log_ratio_kin"] = np.log10(np.where(sc_clip > 0.05, (1.0 - sc_clip) / sc_clip, np.nan))  # Candidate B
    d["log_beta"] = np.log10(np.where(d["beta_i"] > 0, d["beta_i"], np.nan))
    d["log_r"] = np.log10(d["r_rs"])
    d["sin_th"] = np.sin(np.deg2rad(d["theta_bv_deg"]))
    d["log_sinth"] = np.log10(np.where(d["sin_th"] > 0.01, d["sin_th"], np.nan))
    d["log_V"] = np.log10(d["V_rel_kms"])
    d["log_Vsw"] = np.log10(d["V_sw_kms"])
    d["log_rho"] = np.log10(d["rho_i_perp_km"])
    d["log_conv"] = np.log10(2.0 * np.pi * d["rho_i_perp_km"] / d["V_rel_kms"])
    d["log_conv_perp"] = np.log10(2.0 * np.pi * d["rho_i_perp_km"] / (d["V_rel_kms"] * np.maximum(d["sin_th"], 0.01)))
    d["log_tau"] = np.log10(np.where(d["tau_ie"] > 0, d["tau_ie"], np.nan))
    # FLR dispersion coefficient c(tau) = 3/16 + 1/(4*tau) for Z=1
    d["log_ctau"] = np.log10(np.where(d["tau_ie"] > 0, 3.0 / 16.0 + 1.0 / (4.0 * d["tau_ie"]), np.nan))
    d["log_dbb"] = np.log10(np.where(d["db_over_b"] > 0, d["db_over_b"], np.nan))
    for p in ("sh07", "sm2", "sm4", "pl2", "pl2s", "sh05", "sh03", "sh10", "shp07"):
        col = f"{p}_k1_rho"
        if col in d.columns:
            d[f"log_{p}_k1"] = np.log10(np.where(d[col] > 0, d[col], np.nan))
        col2 = f"{p}_k2_rho"
        if col2 in d.columns:
            d[f"log_{p}_k2"] = np.log10(np.where(d[col2] > 0, d[col2], np.nan))
        cold = f"{p}_k1_di"
        if cold in d.columns:
            d[f"log_{p}_k1di"] = np.log10(np.where(d[cold] > 0, d[cold], np.nan))
    for slp in ("sl21", "sl23", "sl25", "sl23_10"):
        col = f"{slp}_k1_rho"
        if col in d.columns:
            d[f"log_{slp}_k1"] = np.log10(np.where(d[col] > 0, d[col], np.nan))
    # Using isotropic rho_i and V_sw (sensitivity)
    d["log_sh07_k1_iso"] = d["log_sh07_k1"] + np.log10(d["rho_i_iso_km"] / d["rho_i_perp_km"])
    d["log_sh07_k1_Vsw"] = np.log10(
        np.where(d["sh07_f1"] > 0,
                 2.0 * np.pi * np.sin(np.deg2rad(d["theta_bv_sw_deg"])) * d["sh07_f1"] * d["rho_i_perp_km"] / d["V_sw_kms"],
                 np.nan)
    )
    # Check polarization handedness sign: use unsigned coherent peak AND signed LH
    d["sp_lh_eff"] = d["sp_lh_signed"]
    return d


def run_reg(df, y_col, x_cols, label, B=2000, seed=42, add_enc_fe=False):
    cols = [y_col] + x_cols + ["enc"]
    sub = df[cols].dropna().copy()
    if len(sub) < max(30, len(x_cols) + 10):
        return {"label": label, "n": int(len(sub)), "error": "too_few"}
    names = ["intercept"] + x_cols
    if add_enc_fe:
        # Exact Frisch-Waugh within-encounter demeaning (never singular in cluster bootstrap!)
        ym = sub[y_col].to_numpy(dtype=np.float64).copy()
        ym -= sub.groupby("enc")[y_col].transform("mean").to_numpy(dtype=np.float64)
        X_cols_d = []
        for c in x_cols:
            xv = sub[c].to_numpy(dtype=np.float64).copy()
            xv -= sub.groupby("enc")[c].transform("mean").to_numpy(dtype=np.float64)
            X_cols_d.append(xv)
        X = np.column_stack([np.ones(len(sub))] + X_cols_d)
        y = ym
    else:
        X = np.column_stack([np.ones(len(sub))] + [sub[c].to_numpy(dtype=np.float64) for c in x_cols])
        y = sub[y_col].to_numpy(dtype=np.float64)
    cl = sub["enc"].to_numpy()
    beta, se_hc1, r2, adj_r2, resid, vifs = ols_hc1(X, y, names=names)
    _, se_cr, se_boot, ci_lo, ci_hi, G = cluster_se_and_boot(X, y, cl, B=B, seed=seed)
    # Also Huber robust on main predictors (without enc dummies if too many)
    huber_b1 = np.nan
    try:
        hs = HuberRegressor(max_iter=500, alpha=0.0).fit(X[:, 1:], y)
        huber_b1 = float(hs.coef_[0])
    except Exception:
        pass
    coefs = {}
    for k, nm in enumerate(names):
        if nm.startswith("E") and len(nm) == 3:
            continue
        coefs[nm] = {
            "b": float(beta[k]), "se_hc1": float(se_hc1[k]),
            "se_cr": float(se_cr[k]), "se_boot": float(se_boot[k]),
            "ci95_lo": float(ci_lo[k]), "ci95_hi": float(ci_hi[k]),
            "vif": vifs.get(nm, np.nan),
        }
    return {
        "label": label, "y": y_col, "n": int(len(sub)), "n_enc": int(G),
        "r2": float(r2), "adj_r2": float(adj_r2), "huber_x0": huber_b1,
        "coefs": coefs,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", type=str, required=True)
    ap.add_argument("--psd", type=str, default=None)
    ap.add_argument("--syn", type=str, default=None)
    ap.add_argument("--out-json", type=str, default=os.path.join(SUB_DIR, "analysis_results.json"))
    ap.add_argument("--boot-B", type=int, default=2000)
    args = ap.parse_args()

    raw = pd.read_csv(args.data)
    df = add_derived_cols(raw)

    # Check circular polarization handedness polarity
    pol_check = {"flipped_sign": False}
    if args.psd and os.path.exists(args.psd):
        hi_sc = (raw["sigma_c"].abs() >= 0.6) & (raw["beta_i"] <= 0.5)
        pos_m = float(raw.loc[hi_sc & (raw["pol_sign"] > 0), "sp_lh_signed"].mean()) if (hi_sc & (raw["pol_sign"] > 0)).any() else np.nan
        neg_m = float(raw.loc[hi_sc & (raw["pol_sign"] < 0), "sp_lh_signed"].mean()) if (hi_sc & (raw["pol_sign"] < 0)).any() else np.nan
        pol_check = {"mean_sp_lh_BR_pos_hi": pos_m, "mean_sp_lh_BR_neg_hi": neg_m,
                     "n_pos": int((hi_sc & (raw["pol_sign"] > 0)).sum()), "n_neg": int((hi_sc & (raw["pol_sign"] < 0)).sum()),
                     "flipped_sign": False}
        print("Polarization handedness check (LH should be >0 for BOTH BR>0 and BR<0):", pol_check)
        if np.isfinite(pos_m) and np.isfinite(neg_m) and pos_m < -0.02 and neg_m < -0.02:
            df["sp_lh_eff"] = -df["sp_lh_signed"]
            pol_check["flipped_sign"] = True
    else:
        pol_check["flipped_sign"] = False

    # Base QC filter (exact McIntyre Sec. II: alpha_K <= alpha_T + 0.1 + physical break interior)
    qc_all = df[
        df["sh07_f1"].notna()
        & (df["sh07_aK"] <= df["sh07_aT"] + 0.1)
        & (df["sh07_rmse"] < 0.25)
        & (df["sh07_f1"] > 0.025)
        & (df["sh07_f2"] < 0.90 * df["f_max_snr"])
        & (df["sigma_c"].notna())
        & (df["abs_sc"] < 0.985)
    ].copy()
    # Low circular-polarization subset (exact McIntyre Sec. III.3.2: sigma_p^LH < 0.5)
    qc_lowp = qc_all[qc_all["sp_lh_eff"] < 0.5].copy()
    # Even stricter unsigned-coherent filter (immune to sign flips!)
    qc_strictp = qc_all[qc_all["sp_coh_max"] < 0.35].copy()
    # Also require a genuine transition range (aT - aI >= 0.4 and aT - aK >= 0.15)
    qc_clear = qc_lowp[(qc_lowp["sh07_aT"] - qc_lowp["sh07_aI"] >= 0.4) & (qc_lowp["sh07_aT"] >= qc_lowp["sh07_aK"] + 0.15)].copy()

    print(f"Dataset sizes: raw={len(df)} | qc_all={len(qc_all)} ({qc_all['enc'].nunique()} enc) | "
          f"lowp(sp_LH<0.5)={len(qc_lowp)} | strictp(coh<0.35)={len(qc_strictp)} | clear_TR={len(qc_clear)}")
    print(f"  lowp beta<=0.5: {(qc_lowp['beta_i']<=0.5).sum()} | |sc|>=0.4: {(qc_lowp['abs_sc']>=0.4).sum()} | "
          f"both: {((qc_lowp['beta_i']<=0.5)&(qc_lowp['abs_sc']>=0.4)).sum()} | "
          f"E01-10: {(qc_lowp['enc']<=10).sum()} | E11-24: {(qc_lowp['enc']>=11).sum()}")

    results = {
        "counts": {
            "raw": int(len(df)),
            "qc_all": int(len(qc_all)),
            "qc_all_enc": int(qc_all["enc"].nunique()),
            "qc_lowp": int(len(qc_lowp)),
            "qc_strictp": int(len(qc_strictp)),
            "qc_clear": int(len(qc_clear)),
            "lowp_beta_le_05": int((qc_lowp["beta_i"] <= 0.5).sum()),
            "lowp_sc_ge_04": int((qc_lowp["abs_sc"] >= 0.4).sum()),
            "lowp_barrier_regime": int(((qc_lowp["beta_i"] <= 0.5) & (qc_lowp["abs_sc"] >= 0.4)).sum()),
            "lowp_E01_10": int((qc_lowp["enc"] <= 10).sum()),
            "lowp_E11_24": int((qc_lowp["enc"] >= 11).sum()),
            "r_min_rs": float(qc_lowp["r_rs"].min()),
            "r_max_rs": float(qc_lowp["r_rs"].max()),
            "conv_fac_p5_p95": [float(np.nanpercentile(qc_lowp["conv_fac_s"], 5)), float(np.nanpercentile(qc_lowp["conv_fac_s"], 95))],
            "median_sh07_aI": float(qc_lowp["sh07_aI"].median()),
            "median_sh07_aT": float(qc_lowp["sh07_aT"].median()),
            "median_sh07_aK": float(qc_lowp["sh07_aK"].median()),
            "median_sh07_k1_rho": float(qc_lowp["sh07_k1_rho"].median()),
            "median_sh07_k2_rho": float(qc_lowp["sh07_k2_rho"].median()),
        },
        "polarization_check": pol_check,
    }

    # --- 1. Positive controls reproducing McIntyre (2024/2025) PRX ---
    # 1a. alpha_T vs |sigma_c|, beta_i, sp_lh_eff (all qc_all)
    results["positive_controls"] = {
        "aT_on_sc_beta_pol": run_reg(qc_all, "sh07_aT", ["abs_sc", "log_beta", "sp_lh_eff", "log_r"], "aT positive control", B=args.boot_B),
        "k2_on_pol_sc_r_th_conv": run_reg(qc_all, "log_sh07_k2", ["sp_lh_eff", "abs_sc", "log_r", "log_sinth", "log_conv"], "k2 positive control", B=args.boot_B),
        "k2_on_abs_pol_sc_r_th_conv": run_reg(qc_all, "log_sh07_k2", ["sp_abs_band", "abs_sc", "log_r", "log_sinth", "log_conv"], "k2 abs-pol control", B=args.boot_B),
        # Also barrier transition index in low vs high beta bins
        "aT_by_beta": [
            {"beta_range": f"[{lo},{hi}]", "n": int(((qc_all["beta_i"]>=lo)&(qc_all["beta_i"]<hi)).sum()),
             "aT_med": float(qc_all.loc[(qc_all["beta_i"]>=lo)&(qc_all["beta_i"]<hi), "sh07_aT"].median()),
             "aT_mean": float(qc_all.loc[(qc_all["beta_i"]>=lo)&(qc_all["beta_i"]<hi), "sh07_aT"].mean())}
            for lo, hi in [(0.01,0.1),(0.1,0.25),(0.25,0.5),(0.5,1.0),(1.0,2.0),(2.0,10.0)]
        ],
        "aT_by_sc": [
            {"sc_range": f"[{lo},{hi}]", "n": int(((qc_all["abs_sc"]>=lo)&(qc_all["abs_sc"]<hi)).sum()),
             "aT_med": float(qc_all.loc[(qc_all["abs_sc"]>=lo)&(qc_all["abs_sc"]<hi), "sh07_aT"].median()),
             "aT_mean": float(qc_all.loc[(qc_all["abs_sc"]>=lo)&(qc_all["abs_sc"]<hi), "sh07_aT"].mean())}
            for lo, hi in [(0.0,0.2),(0.2,0.4),(0.4,0.6),(0.6,0.8),(0.8,1.0)]
        ],
    }

    # --- 2. McIntyre fixed-(2*pi*rho_i/V) binned test (bin-width sensitivity!) ---
    results["mcintyre_binned"] = {
        f"nbins_{nb}": mcintyre_binned(qc_lowp, "log_sh07_k1", "log_1m_sc", n_bins=nb)
        for nb in (4, 6, 8, 12, 16)
    }
    results["mcintyre_binned_sm2"] = {
        f"nbins_{nb}": mcintyre_binned(qc_lowp, "log_sm2_k1", "log_1m_sc", n_bins=nb)
        for nb in (6, 8, 12)
    }
    results["mcintyre_binned_barrier_only"] = mcintyre_binned(
        qc_lowp[(qc_lowp["beta_i"] <= 0.5) & (qc_lowp["abs_sc"] >= 0.4)], "log_sh07_k1", "log_1m_sc", n_bins=8
    )

    # --- 3. Core causal/DAG model ladder on qc_lowp ---
    B = args.boot_B
    models = [
        ("M0_uncond",           qc_lowp, "log_sh07_k1", ["log_1m_sc"], False),
        ("M1_conv_only",        qc_lowp, "log_sh07_k1", ["log_1m_sc", "log_conv"], False),
        ("M2_core_env",         qc_lowp, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"], False),
        ("M3_full_plasma",      qc_lowp, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V", "log_tau", "sigma_r", "log_dbb", "sp_lh_eff", "icw_frac_rem"], False),
        ("M4_plus_alphaT",      qc_lowp, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V", "sh07_aT"], False),
        ("M5_plus_conv_VIF",    qc_lowp, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_conv"], False),
        ("M6_enc_FE",           qc_lowp, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"], True),
        ("M7_barrier_beta05",   qc_lowp[qc_lowp["beta_i"] <= 0.5], "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"], False),
        ("M7_barrier_both",     qc_lowp[(qc_lowp["beta_i"] <= 0.5) & (qc_lowp["abs_sc"] >= 0.4)], "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"], False),
        ("M7_high_sc_06",       qc_lowp[(qc_lowp["beta_i"] <= 0.5) & (qc_lowp["abs_sc"] >= 0.6)], "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"], False),
        ("M7_high_sc_075",      qc_lowp[(qc_lowp["beta_i"] <= 0.5) & (qc_lowp["abs_sc"] >= 0.75)], "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"], False),
        ("M7_high_beta_gt05",   qc_lowp[qc_lowp["beta_i"] > 0.5], "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"], False),
        # Theoretical candidate comparisons!
        ("MA_LGS07_ctau",       qc_lowp, "log_sh07_k1", ["log_ratio_lgs", "log_ctau", "log_beta", "log_r", "log_sinth", "log_V"], False),
        ("MA_LGS07_barrier",    qc_lowp[(qc_lowp["beta_i"] <= 0.5) & (qc_lowp["abs_sc"] >= 0.4)], "log_sh07_k1", ["log_ratio_lgs", "log_ctau", "log_beta", "log_r", "log_sinth", "log_V"], False),
        ("MB_kin_helicity",     qc_lowp[qc_lowp["abs_sc"] >= 0.4], "log_sh07_k1", ["log_ratio_kin", "log_ctau", "log_beta", "log_r", "log_sinth", "log_V"], False),
        ("MC_di_norm",          qc_lowp, "log_sh07_k1di", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"], False),
    ]
    results["model_ladder"] = {}
    for lbl, sub, yc, xcs, fe in models:
        r = run_reg(sub, yc, xcs, lbl, B=B, seed=42, add_enc_fe=fe)
        results["model_ladder"][lbl] = r
        if "coefs" in r:
            c0 = r["coefs"][xcs[0]]
            print(f"{lbl:22s} n={r['n']:4d} (G={r['n_enc']:2d}) R2={r['r2']:.3f} | {xcs[0]:13s}: b={c0['b']:+.4f} cr_se={c0['se_cr']:.4f} CI95=[{c0['ci95_lo']:+.4f},{c0['ci95_hi']:+.4f}] huber={r['huber_x0']:+.4f}")

    # --- 4. Sensitivity suite (fitters, ICW masks, angle, velocity, epochs, rho_i def) ---
    sens_specs = [
        ("fitter_sh07",       qc_lowp, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("fitter_sm2",        qc_lowp, "log_sm2_k1",  ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("fitter_sm4",        qc_lowp, "log_sm4_k1",  ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("fitter_sl21_all",   qc_all[qc_all["sp_lh_eff"] < 0.5], "log_sl21_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("fitter_sl23_all",   qc_all[qc_all["sp_lh_eff"] < 0.5], "log_sl23_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("fitter_sl25_all",   qc_all[qc_all["sp_lh_eff"] < 0.5], "log_sl25_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("fitter_sl23_beta05",df[(df["beta_i"]<=0.5)&(df["sp_lh_eff"]<0.5)&(df["abs_sc"]<0.985)], "log_sl23_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("fitter_sl23_unm",   df[(df["beta_i"]<=0.5)&(df["sp_lh_eff"]<0.5)&(df["abs_sc"]<0.985)], "log_sl23_10_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("fitter_pl2",        qc_lowp, "log_pl2_k1",  ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("fitter_pl2s",       qc_lowp, "log_pl2s_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("mask_sh05",         qc_lowp, "log_sh05_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("mask_sh03",         qc_lowp, "log_sh03_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("mask_unmasked_10",  qc_lowp, "log_sh10_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("mask_unmasked_all", qc_all,  "log_sh10_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("perp_only_shp07",   qc_lowp, "log_shp07_k1",["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("strict_coh_lt035",  qc_strictp, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("strict_sp_lh_lt02", qc_all[qc_all["sp_lh_eff"] < 0.2], "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("all_pol_no_cut",    qc_all,  "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("clear_TR",          qc_clear,"log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("theta_gt_30",       qc_lowp[qc_lowp["theta_bv_deg"] >= 30.0], "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("theta_gt_45",       qc_lowp[qc_lowp["theta_bv_deg"] >= 45.0], "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("rho_iso",           qc_lowp, "log_sh07_k1_iso", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("V_sw_no_Vsc",       qc_lowp, "log_sh07_k1_Vsw", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_Vsw"]),
        ("sigma_c_perp",      qc_lowp[qc_lowp["abs_sc_perp"] < 0.985], "log_sh07_k1", ["log_1m_scp", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("epoch_E01_E10",     qc_lowp[qc_lowp["enc"] <= 10], "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("epoch_E11_E24",     qc_lowp[qc_lowp["enc"] >= 11], "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("r_lt_25Rs",         qc_lowp[qc_lowp["r_rs"] < 25.0], "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("r_ge_25Rs",         qc_lowp[qc_lowp["r_rs"] >= 25.0], "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("sm2_barrier_both",  qc_lowp[(qc_lowp["beta_i"] <= 0.5) & (qc_lowp["abs_sc"] >= 0.4)], "log_sm2_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("sm2_strict_coh",    qc_strictp, "log_sm2_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("sm2_theta_gt_30",   qc_lowp[qc_lowp["theta_bv_deg"] >= 30.0], "log_sm2_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("sm2_E11_E24",       qc_lowp[qc_lowp["enc"] >= 11], "log_sm2_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("sm2_full_plasma",   qc_lowp, "log_sm2_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V", "log_tau", "sigma_r", "log_dbb", "sp_lh_eff"]),
        ("sm2_enc_FE",        qc_lowp, "log_sm2_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
    ]
    results["sensitivity"] = {}
    print("\n--- Sensitivity Suite ---")
    for lbl, sub, yc, xcs in sens_specs:
        r = run_reg(sub, yc, xcs, lbl, B=B, seed=42, add_enc_fe=(lbl == "sm2_enc_FE"))
        results["sensitivity"][lbl] = r
        if "coefs" in r:
            c0 = r["coefs"][xcs[0]]
            print(f"{lbl:22s} n={r['n']:4d} | {xcs[0]:10s}: b={c0['b']:+.4f} cr_se={c0['se_cr']:.4f} CI95=[{c0['ci95_lo']:+.4f},{c0['ci95_hi']:+.4f}]")

    # --- 5. Bootstrap convergence check (B=500 vs 2000 vs 6000) ---
    results["boot_convergence"] = {}
    for Bchk in (500, 2000, 6000):
        rb = run_reg(qc_lowp, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"], f"B={Bchk}", B=Bchk, seed=42)
        results["boot_convergence"][f"B_{Bchk}"] = rb["coefs"]["log_1m_sc"]

    # --- 6. Attach synthetic calibration if available ---
    if args.syn and os.path.exists(args.syn):
        with open(args.syn) as f:
            results["synthetic_calibration"] = json.load(f)

    # Save JSON
    with open(args.out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSAVED {args.out_json}")

    # --- 7. Binned profile data + Publication-Quality Figures ---
    make_figures(qc_all, qc_lowp, results)


def make_figures(qc_all, qc_lowp, results):
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})

    # Fig 1: Positive controls (alpha_T vs beta_i, |sigma_c|) + k_{perp,2} vs sigma_p
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.8))
    # alpha_T vs beta_i
    bins_b = np.geomspace(0.03, 4.0, 12)
    xc, ym, ye = [], [], []
    for lo, hi in zip(bins_b[:-1], bins_b[1:]):
        m = (qc_all["beta_i"] >= lo) & (qc_all["beta_i"] < hi)
        if m.sum() >= 15:
            xc.append(np.sqrt(lo * hi))
            ym.append(qc_all.loc[m, "sh07_aT"].median())
            ye.append(1.253 * qc_all.loc[m, "sh07_aT"].std() / np.sqrt(m.sum()))
    ax[0].errorbar(xc, ym, yerr=ye, fmt="o-", color="#1f77b4", capsize=3)
    ax[0].axvline(0.5, ls="--", color="gray", lw=1, label=r"$\beta_i = 0.5$")
    ax[0].set_xscale("log"); ax[0].set_xlabel(r"$\beta_i$"); ax[0].set_ylabel(r"Transition spectral index $\alpha_T$")
    ax[0].set_title(r"(a) $\alpha_T$ vs $\beta_i$ (all QC)"); ax[0].legend()

    # alpha_T vs |sigma_c| (beta_i <= 0.5 vs > 0.5)
    bins_s = np.linspace(0.0, 0.96, 10)
    for mask, lbl, col in [(qc_all["beta_i"] <= 0.5, r"$\beta_i \leq 0.5$", "#d62728"),
                           (qc_all["beta_i"] > 0.5, r"$\beta_i > 0.5$", "#2ca02c")]:
        xc, ym, ye = [], [], []
        for lo, hi in zip(bins_s[:-1], bins_s[1:]):
            m = mask & (qc_all["abs_sc"] >= lo) & (qc_all["abs_sc"] < hi)
            if m.sum() >= 12:
                xc.append(0.5 * (lo + hi))
                ym.append(qc_all.loc[m, "sh07_aT"].median())
                ye.append(1.253 * qc_all.loc[m, "sh07_aT"].std() / np.sqrt(m.sum()))
        if xc:
            ax[1].errorbar(xc, ym, yerr=ye, fmt="o-", color=col, capsize=3, label=lbl)
    ax[1].axvline(0.4, ls="--", color="gray", lw=1)
    ax[1].set_xlabel(r"$|\sigma_c|$"); ax[1].set_ylabel(r"$\alpha_T$")
    ax[1].set_title(r"(b) $\alpha_T$ vs $|\sigma_c|$ (positive control)"); ax[1].legend()

    # k_{perp,1}*rho_i unconditional vs fixed 2*pi*rho_i/V bins
    conv_q = np.quantile(qc_lowp["conv_fac_s"], np.linspace(0, 1, 6))
    cmap = plt.cm.viridis(np.linspace(0.1, 0.9, 5))
    for k in range(5):
        cm = (qc_lowp["conv_fac_s"] >= conv_q[k]) & (qc_lowp["conv_fac_s"] <= conv_q[k + 1])
        xc, ym, ye = [], [], []
        for lo, hi in zip(bins_s[:-1], bins_s[1:]):
            m = cm & (qc_lowp["abs_sc"] >= lo) & (qc_lowp["abs_sc"] < hi)
            if m.sum() >= 8:
                xc.append(0.5 * (lo + hi))
                ym.append(10 ** qc_lowp.loc[m, "log_sh07_k1"].mean())
                ye.append(ym[-1] * np.log(10) * qc_lowp.loc[m, "log_sh07_k1"].std() / np.sqrt(m.sum()))
        if xc:
            ax[2].errorbar(xc, ym, yerr=ye, fmt="o-", ms=3.5, lw=1.2, color=cmap[k],
                           label=f"{conv_q[k]:.2f}–{conv_q[k+1]:.2f} s")
    xg = np.linspace(0.0, 0.95, 100)
    y0 = 10 ** qc_lowp["log_sh07_k1"].median()
    ax[2].plot(xg, y0 * ((1.0 - xg) / 0.5) ** 0.25, "k--", lw=1.5, label=r"$(1-|\sigma_c|)^{1/4}$")
    ax[2].set_yscale("log"); ax[2].set_xlabel(r"$|\sigma_c|$"); ax[2].set_ylabel(r"$k_{\perp,1}\rho_i$")
    ax[2].set_title(r"(c) $k_{\perp,1}\rho_i$ by $2\pi\rho_i/V_{\rm rel}$ bin"); ax[2].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(FIG_DIR, "fig1_controls_and_conv_bins.png")); plt.close(fig)

    # Fig 2: Main scaling test: k_{perp,1}*rho_i vs (1 - |sigma_c|) — sharp & smooth, raw & residualized
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.2))
    x_all = qc_lowp["log_1m_sc"].to_numpy()
    x_bins = np.linspace(np.percentile(x_all, 2), np.percentile(x_all, 98), 10)
    for col, lbl, clr in [("log_sh07_k1", "Sharp 3PL (McIntyre eq. 2)", "#1f77b4"),
                          ("log_sm2_k1", "Smooth 3PL (n=2, Squire+23)", "#d62728"),
                          ("log_pl2_k1", "Single-break 2PL", "#2ca02c")]:
        xc, ym, ye = [], [], []
        for lo, hi in zip(x_bins[:-1], x_bins[1:]):
            m = (qc_lowp["log_1m_sc"] >= lo) & (qc_lowp["log_1m_sc"] < hi) & qc_lowp[col].notna()
            if m.sum() >= 10:
                xc.append(10 ** (0.5 * (lo + hi)))
                ym.append(10 ** qc_lowp.loc[m, col].mean())
                ye.append(ym[-1] * np.log(10) * qc_lowp.loc[m, col].std() / np.sqrt(m.sum()))
        ax[0].errorbar(xc, ym, yerr=ye, fmt="o-", color=clr, capsize=3, label=lbl)
    xg = np.geomspace(0.04, 1.0, 100)
    yref = 10 ** qc_lowp["log_sh07_k1"].median()
    ax[0].plot(xg, yref * (xg / 0.35) ** 0.25, "k--", lw=1.4, label=r"slope $+1/4$")
    ax[0].plot(xg, yref * (xg / 0.35) ** 0.50, "k:", lw=1.2, label=r"slope $+1/2$")
    ax[0].set_xscale("log"); ax[0].set_yscale("log")
    ax[0].set_xlabel(r"$1 - |\sigma_c|$"); ax[0].set_ylabel(r"$k_{\perp,1}\rho_i$ (geom. mean $\pm$ SE)")
    ax[0].set_title(r"(a) Raw break wavenumber vs $1 - |\sigma_c|$"); ax[0].legend(fontsize=7.5)

    # Panel (b): Partial-residual plot from M2_core_env (controlling beta_i, r, sin_theta, V_rel)
    sub = qc_lowp[["log_sh07_k1", "log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]].dropna()
    X_ctrl = np.column_stack([np.ones(len(sub)), sub["log_beta"], sub["log_r"], sub["log_sinth"], sub["log_V"]])
    by = np.linalg.lstsq(X_ctrl, sub["log_sh07_k1"], rcond=None)[0]
    bx = np.linalg.lstsq(X_ctrl, sub["log_1m_sc"], rcond=None)[0]
    ry = sub["log_sh07_k1"].to_numpy() - X_ctrl @ by
    rx = sub["log_1m_sc"].to_numpy() - X_ctrl @ bx
    rb = np.linspace(np.percentile(rx, 2), np.percentile(rx, 98), 10)
    xc, ym, ye = [], [], []
    for lo, hi in zip(rb[:-1], rb[1:]):
        m = (rx >= lo) & (rx < hi)
        if m.sum() >= 10:
            xc.append(0.5 * (lo + hi)); ym.append(np.mean(ry[m])); ye.append(np.std(ry[m]) / np.sqrt(m.sum()))
    ax[1].scatter(rx, ry, s=5, alpha=0.12, color="#1f77b4", rasterized=True)
    ax[1].errorbar(xc, ym, yerr=ye, fmt="o-", color="#d62728", ms=5, capsize=3, label="Binned residual mean")
    rxg = np.linspace(rx.min() * 0.8, rx.max() * 0.8, 50)
    g_hat = results["model_ladder"]["M2_core_env"]["coefs"]["log_1m_sc"]["b"]
    ax[1].plot(rxg, g_hat * rxg, color="#d62728", lw=1.6, label=rf"M2 fit $\hat\gamma={g_hat:+.3f}$")
    ax[1].plot(rxg, 0.25 * rxg, "k--", lw=1.3, label=r"$\gamma = 0.25$")
    ax[1].plot(rxg, 0.0 * rxg, "gray", ls=":", lw=1.2, label=r"$\gamma = 0$")
    ax[1].set_xlabel(r"Residual $\log_{10}(1 - |\sigma_c|)$"); ax[1].set_ylabel(r"Residual $\log_{10}(k_{\perp,1}\rho_i)$")
    ax[1].set_title(r"(b) Frisch–Waugh partial residual (M2)"); ax[1].legend(fontsize=7.5)
    fig.tight_layout(); fig.savefig(os.path.join(FIG_DIR, "fig2_scaling_and_partial_residual.png")); plt.close(fig)

    # Fig 3: Forest plot of gamma estimates across models & sensitivities
    keys_show = [
        ("M0: Unconditional", ("model_ladder", "M0_uncond", "log_1m_sc")),
        ("M2: Core env (R,β,θ,V)", ("model_ladder", "M2_core_env", "log_1m_sc")),
        ("M3: Full plasma (+τ,σr,δB)", ("model_ladder", "M3_full_plasma", "log_1m_sc")),
        ("M4: Core + α_T", ("model_ladder", "M4_plus_alphaT", "log_1m_sc")),
        ("M5: Core + 2πρ_i/V", ("model_ladder", "M5_plus_conv_VIF", "log_1m_sc")),
        ("M6: Encounter FE", ("model_ladder", "M6_enc_FE", "log_1m_sc")),
        ("M7: β_i ≤ 0.5", ("model_ladder", "M7_barrier_beta05", "log_1m_sc")),
        ("M7: β_i≤0.5 & |σ_c|≥0.4", ("model_ladder", "M7_barrier_both", "log_1m_sc")),
        ("Smooth 3PL (n=4)", ("sensitivity", "fitter_sm4", "log_1m_sc")),
        ("Slope=2.3 (all low-p)", ("sensitivity", "fitter_sl23_all", "log_1m_sc")),
        ("Slope=2.3 (β_i≤0.5)", ("sensitivity", "fitter_sl23_beta05", "log_1m_sc")),
        ("Single-break 2PL", ("sensitivity", "fitter_pl2", "log_1m_sc")),
        ("Mask |σ_p|≤0.5", ("sensitivity", "mask_sh05", "log_1m_sc")),
        ("Mask |σ_p|≤0.3", ("sensitivity", "mask_sh03", "log_1m_sc")),
        ("Unmasked (|σ_p|≤1)", ("sensitivity", "mask_unmasked_10", "log_1m_sc")),
        ("Strict coh. pol <0.35", ("sensitivity", "strict_coh_lt035", "log_1m_sc")),
        ("θ_BV ≥ 30°", ("sensitivity", "theta_gt_30", "log_1m_sc")),
        ("θ_BV ≥ 45°", ("sensitivity", "theta_gt_45", "log_1m_sc")),
        ("E01–E10 (McIntyre epoch)", ("sensitivity", "epoch_E01_E10", "log_1m_sc")),
        ("E11–E24 (new encounters)", ("sensitivity", "epoch_E11_E24", "log_1m_sc")),
        ("k_{⊥,1} d_i norm", ("model_ladder", "MC_di_norm", "log_1m_sc")),
        ("LGS07 (1-|σ_c|)/(1+|σ_c|)", ("model_ladder", "MA_LGS07_ctau", "log_ratio_lgs")),
    ]
    labels, ests, los, his = [], [], [], []
    for disp, (sec, k, coef) in keys_show:
        d = results.get(sec, {}).get(k, {})
        if "coefs" in d and coef in d["coefs"]:
            c = d["coefs"][coef]
            labels.append(f"{disp} (n={d['n']})")
            ests.append(c["b"]); los.append(c["ci95_lo"]); his.append(c["ci95_hi"])
    fig, ax = plt.subplots(figsize=(8.6, 6.2))
    yp = np.arange(len(labels))[::-1]
    ax.errorbar(ests, yp, xerr=[np.array(ests) - np.array(los), np.array(his) - np.array(ests)],
                fmt="o", color="#1f77b4", ecolor="#1f77b4", capsize=3, ms=5)
    # Add McIntyre pooled 8-bin point at top
    mc8 = results["mcintyre_binned"]["nbins_8"]
    ax.errorbar([mc8["pooled_b"]], [len(labels) + 0.3], xerr=[[1.96 * mc8["pooled_se"]], [1.96 * mc8["pooled_se"]]],
                fmt="s", color="#d62728", capsize=3, ms=5, label="McIntyre 8-bin pooled")
    ax.axvline(0.0, color="gray", ls=":", lw=1.2, label=r"$\gamma = 0$")
    ax.axvline(0.25, color="black", ls="--", lw=1.4, label=r"$\gamma = 1/4$")
    ax.axvline(0.50, color="purple", ls="-.", lw=1.1, label=r"$\gamma = 1/2$")
    ax.set_yticks(list(yp) + [len(labels) + 0.3])
    ax.set_yticklabels(labels + [f"M1: Fixed 2πρ_i/V (8 bins, n={mc8.get('n_total',0)})"], fontsize=7.8)
    ax.set_xlabel(r"Estimated cross-helicity exponent $\hat\gamma$ (95% encounter-cluster bootstrap CI)")
    ax.set_title(r"PC-006666: Cross-helicity break-scaling exponent across specifications")
    ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(FIG_DIR, "fig3_forest_plot.png")); plt.close(fig)

    # Fig 4: Synthetic calibration summary (if present)
    if "synthetic_calibration" in results:
        syn = [r for r in results["synthetic_calibration"] if r["fitter"] in ("log_k1_sh", "log_k1_sm4")]
        scens = []
        seen = set()
        for r in syn:
            if r["scenario"] not in seen and "LARGE" not in r["scenario"]:
                scens.append(r["scenario"]); seen.add(r["scenario"])
        fig, ax = plt.subplots(1, 2, figsize=(11.0, 4.3))
        x = np.arange(len(scens))
        w = 0.25
        for j, (est_key, lbl, clr) in enumerate([("mv_b", "M2 Multivar", "#1f77b4"),
                                                  ("mcintyre_b", "McIntyre 8-bin", "#d62728"),
                                                  ("mv_aT_b", "M4 (+α_T)", "#2ca02c")]):
            ys = [next(r[est_key] - r["gamma_true"] for r in syn if r["scenario"] == s and r["fitter"] == "log_k1_sh") for s in scens]
            es = [next(1.96 * r[est_key.replace("_b", "_se")] for r in syn if r["scenario"] == s and r["fitter"] == "log_k1_sh") for s in scens]
            ax[0].bar(x + (j - 1) * w, ys, width=w, yerr=es, capsize=2, label=lbl, color=clr, alpha=0.85)
        ax[0].axhline(0, color="k", lw=1)
        ax[0].set_xticks(x); ax[0].set_xticklabels(scens, rotation=32, ha="right", fontsize=7.5)
        ax[0].set_ylabel(r"Estimator bias $\hat\gamma - \gamma_{\rm true}$")
        ax[0].set_title("(a) Sharp-3PL calibration bias"); ax[0].legend(fontsize=7.5)

        for j, (est_key, lbl, clr) in enumerate([("mv_b", "M2 Multivar", "#1f77b4"),
                                                  ("mcintyre_b", "McIntyre 8-bin", "#d62728"),
                                                  ("mv_aT_b", "M4 (+α_T)", "#2ca02c")]):
            ys = [next(r[est_key] - r["gamma_true"] for r in syn if r["scenario"] == s and r["fitter"] == "log_k1_sm4") for s in scens]
            es = [next(1.96 * r[est_key.replace("_b", "_se")] for r in syn if r["scenario"] == s and r["fitter"] == "log_k1_sm4") for s in scens]
            ax[1].bar(x + (j - 1) * w, ys, width=w, yerr=es, capsize=2, label=lbl, color=clr, alpha=0.85)
        ax[1].axhline(0, color="k", lw=1)
        ax[1].set_xticks(x); ax[1].set_xticklabels(scens, rotation=32, ha="right", fontsize=7.5)
        ax[1].set_ylabel(r"Estimator bias $\hat\gamma - \gamma_{\rm true}$")
        ax[1].set_title("(b) Smooth-3PL (n=4) calibration bias"); ax[1].legend(fontsize=7.5)
        fig.tight_layout(); fig.savefig(os.path.join(FIG_DIR, "fig4_synthetic_calibration.png")); plt.close(fig)


if __name__ == "__main__":
    main()

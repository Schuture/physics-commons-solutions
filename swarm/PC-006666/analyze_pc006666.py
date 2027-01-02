#!/usr/bin/env python3
"""Comprehensive statistical, DAG/collinearity, sensitivity, and figure-generation script
for PC-006666 (helicity-barrier cross-helicity scaling of k_{perp,1} * rho_i).

Reads compact derived PSP tables (plus synthetic calibration JSON) and outputs:
  - analysis_results.json (all headline numbers, CIs, sensitivity tables, VIFs, model comparisons)
  - 5 publication-quality PNG figures in figures/ (fig1-fig4, fig7)
"""

import os
import sys
import json
import itertools
import argparse
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.linear_model import HuberRegressor

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
from spectral_engine import morlet_cwt_psd, compute_mcintyre_sp_lh, eval_smooth_3pl, field_aligned_basis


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


def _pool_random_effects(bs, ses, c_meds=None):
    """DerSimonian-Laird, HKSJ, and REML random-effects pooling plus Cochran's Q and meta-regression."""
    bs = np.asarray(bs, dtype=float)
    ses = np.asarray(ses, dtype=float)
    k = len(bs)
    df_q = k - 1
    ws = 1.0 / (ses ** 2)
    mu_fe = float(np.sum(ws * bs) / np.sum(ws))
    se_fe = float(1.0 / np.sqrt(np.sum(ws)))
    Q = float(np.sum(ws * (bs - mu_fe) ** 2))
    p_Q = float(1.0 - stats.chi2.cdf(Q, df_q)) if df_q > 0 else np.nan
    C = float(np.sum(ws) - np.sum(ws ** 2) / np.sum(ws))
    tau2_dl = max(0.0, (Q - df_q) / C) if (df_q > 0 and C > 0) else 0.0
    I2 = max(0.0, (Q - df_q) / Q) if (df_q > 0 and Q > 0) else 0.0

    w_re = 1.0 / (ses ** 2 + tau2_dl)
    mu_re = float(np.sum(w_re * bs) / np.sum(w_re))
    se_re = float(1.0 / np.sqrt(np.sum(w_re)))
    ci_lo = float(mu_re - 1.96 * se_re)
    ci_hi = float(mu_re + 1.96 * se_re)

    # Hartung-Knapp-Sidik-Jonkman (HKSJ) small-k t-interval & prediction interval
    if df_q > 0:
        q_hksj = float(np.sum(w_re * (bs - mu_re) ** 2) / df_q)
        se_hksj = float(np.sqrt(max(1.0, q_hksj) / np.sum(w_re)))
        t_crit = float(stats.t.ppf(0.975, df_q))
        ci_hksj_lo = float(mu_re - t_crit * se_hksj)
        ci_hksj_hi = float(mu_re + t_crit * se_hksj)
        t_hksj_025 = float((mu_re - 0.25) / se_hksj)
        p_hksj_025 = float(2.0 * (1.0 - stats.t.cdf(abs(t_hksj_025), df_q)))
    else:
        se_hksj = se_re
        ci_hksj_lo, ci_hksj_hi = ci_lo, ci_hi
        t_hksj_025 = float((mu_re - 0.25) / se_re)
        p_hksj_025 = np.nan
    if k >= 3:
        t_pi = float(stats.t.ppf(0.975, k - 2))
        pi_hw = t_pi * float(np.sqrt(tau2_dl + se_re ** 2))
        pi95_lo, pi95_hi = float(mu_re - pi_hw), float(mu_re + pi_hw)
    else:
        pi95_lo, pi95_hi = np.nan, np.nan

    # Exact nonparametric 2^k two-sided sign-flip permutation p-value for H0: gamma = 0.25 (when k <= 12)
    n_lt_025 = int(np.sum(bs < 0.25))
    if 2 <= k <= 12:
        diffs_025 = bs - 0.25
        obs_wm = float(np.sum(w_re * diffs_025) / np.sum(w_re))
        cnt_ext = 0
        for signs in itertools.product((-1.0, 1.0), repeat=k):
            ds = np.asarray(signs, dtype=float) * diffs_025
            if abs(float(np.sum(w_re * ds) / np.sum(w_re))) >= abs(obs_wm) - 1e-12:
                cnt_ext += 1
        p_signflip_025 = float(cnt_ext / (2 ** k))
    else:
        p_signflip_025 = np.nan

    # REML cross-check
    if df_q > 0:
        def neg_reml(t2):
            wt = 1.0 / (ses ** 2 + t2)
            mt = np.sum(wt * bs) / np.sum(wt)
            return 0.5 * (np.sum(np.log(ses ** 2 + t2)) + np.log(np.sum(wt)) + np.sum(wt * (bs - mt) ** 2))
        res_reml = minimize_scalar(neg_reml, bounds=(0.0, 2.0), method="bounded")
        tau2_reml = float(res_reml.x)
        w_reml = 1.0 / (ses ** 2 + tau2_reml)
        mu_reml = float(np.sum(w_reml * bs) / np.sum(w_reml))
        se_reml = float(1.0 / np.sqrt(np.sum(w_reml)))
    else:
        tau2_reml, mu_reml, se_reml = 0.0, mu_re, se_re

    out = {
        # Primary pooled estimate: DerSimonian-Laird random effects
        "pooled_b": mu_re,
        "pooled_se": se_re,
        "ci95_lo": ci_lo,
        "ci95_hi": ci_hi,
        "z_vs_025": float((mu_re - 0.25) / se_re),
        # Explicit aliases + fixed-effects reference
        "pooled_b_re": mu_re,
        "pooled_se_re": se_re,
        "pooled_b_fe": mu_fe,
        "pooled_se_fe": se_fe,
        "z_fe_vs_025": float((mu_fe - 0.25) / se_fe),
        # Heterogeneity statistics
        "Q": Q,
        "df": int(df_q),
        "p_Q": p_Q,
        "I2": float(I2),
        "tau_dl": float(np.sqrt(tau2_dl)),
        # HKSJ, prediction interval, and REML cross-checks
        "se_hksj": se_hksj,
        "ci95_hksj_lo": ci_hksj_lo,
        "ci95_hksj_hi": ci_hksj_hi,
        "t_hksj_vs_025": t_hksj_025,
        "p_hksj_vs_025": p_hksj_025,
        "pi95_lo": pi95_lo,
        "pi95_hi": pi95_hi,
        "n_bins_lt_025": n_lt_025,
        "p_signflip_025": p_signflip_025,
        "pooled_b_reml": mu_reml,
        "pooled_se_reml": se_reml,
        "tau_reml": float(np.sqrt(tau2_reml)),
        "z_reml_vs_025": float((mu_reml - 0.25) / se_reml),
    }

    # Trend across bins vs log10(conversion factor)
    if c_meds is not None and k >= 3:
        lc = np.log10(np.asarray(c_meds, dtype=float))
        Xm = np.column_stack([np.ones(k), lc])
        W = np.diag(ws)
        bm = np.linalg.solve(Xm.T @ W @ Xm, Xm.T @ W @ bs)
        cov_m = np.linalg.inv(Xm.T @ W @ Xm)
        se_sl = float(np.sqrt(cov_m[1, 1]))
        z_sl = float(bm[1] / se_sl)
        Q_res = float(np.sum(ws * (bs - Xm @ bm) ** 2))
        df_res = k - 2
        sp_rho, sp_p = stats.spearmanr(c_meds, bs)
        # Mixed-effects (DL residual tau^2) + Knapp-Hartung small-k meta-regression
        P0 = W - W @ Xm @ cov_m @ Xm.T @ W
        tr_P0 = float(np.trace(P0))
        tau2_res = max(0.0, (Q_res - df_res) / tr_P0) if (df_res > 0 and tr_P0 > 0) else 0.0
        W_mr = np.diag(1.0 / (ses ** 2 + tau2_res))
        cov_mr = np.linalg.inv(Xm.T @ W_mr @ Xm)
        b_mr = cov_mr @ (Xm.T @ W_mr @ bs)
        if df_res > 0:
            res_mr = bs - Xm @ b_mr
            q_kh = float(res_mr @ W_mr @ res_mr) / df_res
            se_mr_kh = float(np.sqrt(max(1.0, q_kh) * cov_mr[1, 1]))
            t_mr_kh = float(b_mr[1] / se_mr_kh)
            p_mr_kh = float(2.0 * (1.0 - stats.t.cdf(abs(t_mr_kh), df_res)))
        else:
            se_mr_kh = float(np.sqrt(cov_mr[1, 1]))
            t_mr_kh, p_mr_kh = np.nan, np.nan
        r2_meta = float(max(0.0, 1.0 - tau2_res / tau2_dl)) if tau2_dl > 0 else np.nan
        out.update({
            "meta_reg_slope": float(bm[1]),
            "meta_reg_se": se_sl,
            "meta_reg_z": z_sl,
            "meta_reg_p": float(2.0 * (1.0 - stats.norm.cdf(abs(z_sl)))),
            "Q_resid": Q_res,
            "df_resid": int(df_res),
            "p_Q_resid": float(1.0 - stats.chi2.cdf(Q_res, df_res)) if df_res > 0 else np.nan,
            "meta_reg_re_slope": float(b_mr[1]),
            "meta_reg_re_se_kh": se_mr_kh,
            "meta_reg_re_t_kh": t_mr_kh,
            "meta_reg_re_p_kh": p_mr_kh,
            "meta_reg_tau_res": float(np.sqrt(tau2_res)),
            "meta_reg_r2": r2_meta,
            "spearman_rho": float(sp_rho),
            "spearman_p": float(sp_p),
        })
    return out


def mcintyre_binned(df, y_col, x_col, c_col="log_conv", n_bins=8, within_controls=None):
    req_cols = list(dict.fromkeys([y_col, x_col, c_col] + (list(within_controls) if within_controls else [])))
    extra_cols = [c for c in ("enc", "beta_i", "r_rs", "theta_bv_deg", "sh07_aT", "log_sinth") if c in df.columns and c not in req_cols]
    sub = df[req_cols + extra_cols].dropna(subset=req_cols)
    if len(sub) < 60:
        return {"pooled_b": np.nan, "pooled_se": np.nan, "n_bins_used": 0, "bins": []}
    qs = np.quantile(sub[c_col], np.linspace(0, 1, n_bins + 1))
    qs[0] -= 1e-6; qs[-1] += 1e-6
    bins = []
    bs, ses, ses_hc3, ses_cr, c_meds = [], [], [], [], []
    for k in range(n_bins):
        m = (sub[c_col] >= qs[k]) & (sub[c_col] < qs[k + 1])
        sb = sub[m]
        if len(sb) < 20:
            continue
        x_cols_mat = [np.ones(len(sb)), sb[x_col].to_numpy()]
        if within_controls:
            for wc in within_controls:
                x_cols_mat.append(sb[wc].to_numpy())
        X = np.column_stack(x_cols_mat)
        y = sb[y_col].to_numpy()
        b, se, r2, _, res_b, _ = ols_hc1(X, y)
        # HC3 jackknife-scaled heteroskedasticity-robust SE cross-check
        XtX_inv = np.linalg.inv(X.T @ X)
        h_diag = np.sum((X @ XtX_inv) * X, axis=1)
        u_hc3 = res_b / np.maximum(1.0 - h_diag, 1e-6)
        V_hc3 = XtX_inv @ ((X * u_hc3[:, None]).T @ (X * u_hc3[:, None])) @ XtX_inv
        se_hc3_val = float(np.sqrt(max(V_hc3[1, 1], 0.0)))
        se_cr_val = np.nan
        n_enc_bin = None
        if "enc" in sb.columns and sb["enc"].nunique() >= 3:
            _, scr, _, _, _, G_bin = cluster_se_and_boot(X, y, sb["enc"].to_numpy(), B=10, seed=42)
            se_cr_val = float(scr[1])
            n_enc_bin = int(G_bin)
        if np.isfinite(se[1]) and se[1] > 0:
            c_med = float(10 ** sb[c_col].median())
            bs.append(float(b[1]))
            ses.append(float(se[1]))
            ses_hc3.append(se_hc3_val if np.isfinite(se_hc3_val) and se_hc3_val > 0 else float(se[1]))
            ses_cr.append(se_cr_val if np.isfinite(se_cr_val) and se_cr_val > 0 else float(se[1]))
            c_meds.append(c_med)
            rec = {
                "bin": k, "n": int(len(sb)),
                "c_lo": float(10 ** qs[k]), "c_hi": float(10 ** qs[k + 1]), "c_med": c_med,
                "b": float(b[1]), "se": float(se[1]),
                "se_cr": se_cr_val,
                "z_vs_025": float((b[1] - 0.25) / se[1]),
            }
            if n_enc_bin is not None:
                rec["n_enc"] = n_enc_bin
            if "beta_i" in sb.columns:
                rec["beta_med"] = float(sb["beta_i"].median())
                rec["frac_beta_le_05"] = float((sb["beta_i"] <= 0.5).mean())
            if "r_rs" in sb.columns:
                rec["r_med"] = float(sb["r_rs"].median())
            if "theta_bv_deg" in sb.columns:
                rec["theta_med"] = float(sb["theta_bv_deg"].median())
            if "sh07_aT" in sb.columns:
                rec["aT_med"] = float(sb["sh07_aT"].median())
            if "log_sinth" in sb.columns:
                ok_s = sb[["log_sinth", x_col]].dropna()
                if len(ok_s) >= 5:
                    rec["corr_sinth_x"] = float(np.corrcoef(ok_s["log_sinth"], ok_s[x_col])[0, 1])
            bins.append(rec)
    if len(bs) < 2:
        return {"pooled_b": np.nan, "pooled_se": np.nan, "n_bins_used": len(bs), "bins": bins}
    out = _pool_random_effects(bs, ses, c_meds=c_meds)
    hc3_pool = _pool_random_effects(bs, ses_hc3)
    cr_pool = _pool_random_effects(bs, ses_cr)
    out.update({
        "pooled_b_re_hc3": hc3_pool["pooled_b"],
        "pooled_se_re_hc3": hc3_pool["pooled_se"],
        "Q_hc3": hc3_pool["Q"],
        "z_re_hc3_vs_025": hc3_pool["z_vs_025"],
        "pooled_b_re_cr1": cr_pool["pooled_b"],
        "pooled_se_re_cr1": cr_pool["pooled_se"],
        "Q_cr1": cr_pool["Q"],
        "z_re_cr1_vs_025": cr_pool["z_vs_025"],
        "n_bins_used": len(bs),
        "n_total": int(len(sub)),
        "bins": bins,
    })
    return out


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
    # Exact perpendicular Taylor conversion factor C_perp = 2*pi*rho_i*sin(theta_BV)/V_rel (multiplying f_1 -> k_{perp,1}*rho_i)
    d["log_conv_perp"] = np.log10(2.0 * np.pi * d["rho_i_perp_km"] * np.maximum(d["sin_th"], 0.01) / d["V_rel_kms"])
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
    d["log_f1"] = np.log10(np.where(d["sh07_f1"] > 0, d["sh07_f1"], np.nan))
    d["log_k1_tot_rho"] = np.log10(
        np.where(d["sh07_f1"] > 0, 2.0 * np.pi * d["sh07_f1"] * d["rho_i_perp_km"] / d["V_rel_kms"], np.nan)
    )
    # Primary McIntyre et al. (2024/2025, Secs. III.2 & III.3.2) circular polarization metric:
    # smoothed left-handed maximum above f1/2 (sp_lh_mc); keep signed band average (sp_lh_signed)
    # explicitly as sp_lh_band_avg for sensitivity comparison.
    d["sp_lh_band_avg"] = d["sp_lh_signed"]
    d["sp_lh_eff"] = d["sp_lh_mc"] if "sp_lh_mc" in d.columns else d["sp_lh_signed"]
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
    ap.add_argument("--data", type=str, default=os.path.join(SCRIPT_DIR, "data", "psp_spectra_E01_E23_refit.csv.gz"))
    ap.add_argument("--psd", type=str, default=os.path.join(SCRIPT_DIR, "data", "psp_spectra_E01_E23_refit_psd.npz"))
    ap.add_argument("--syn", type=str, default=os.path.join(SCRIPT_DIR, "synthetic_calibration.json"))
    ap.add_argument("--out-json", type=str, default=os.path.join(SCRIPT_DIR, "analysis_results.json"))
    ap.add_argument("--fig-dir", type=str, default=os.path.join(SCRIPT_DIR, "figures"))
    ap.add_argument("--boot-B", type=int, default=2000)
    args = ap.parse_args()

    raw = pd.read_csv(args.data)
    df = add_derived_cols(raw)

    # Check circular polarization handedness polarity (both signed band average and McIntyre LH max > f1/2)
    pol_check = {"flipped_sign": False, "metric": "sp_lh_mc" if "sp_lh_mc" in raw.columns else "sp_lh_signed"}
    if args.psd and os.path.exists(args.psd):
        hi_sc = (raw["sigma_c"].abs() >= 0.6) & (raw["beta_i"] <= 0.5)
        pos_m = float(raw.loc[hi_sc & (raw["pol_sign"] > 0), "sp_lh_signed"].mean()) if (hi_sc & (raw["pol_sign"] > 0)).any() else np.nan
        neg_m = float(raw.loc[hi_sc & (raw["pol_sign"] < 0), "sp_lh_signed"].mean()) if (hi_sc & (raw["pol_sign"] < 0)).any() else np.nan
        pos_mc = float(raw.loc[hi_sc & (raw["pol_sign"] > 0), "sp_lh_mc"].median()) if ("sp_lh_mc" in raw.columns and (hi_sc & (raw["pol_sign"] > 0)).any()) else np.nan
        neg_mc = float(raw.loc[hi_sc & (raw["pol_sign"] < 0), "sp_lh_mc"].median()) if ("sp_lh_mc" in raw.columns and (hi_sc & (raw["pol_sign"] < 0)).any()) else np.nan
        pol_check.update({
            "mean_sp_lh_bandavg_BR_pos_hi": pos_m, "mean_sp_lh_bandavg_BR_neg_hi": neg_m,
            "med_sp_lh_mc_BR_pos_hi": pos_mc, "med_sp_lh_mc_BR_neg_hi": neg_mc,
            "n_pos": int((hi_sc & (raw["pol_sign"] > 0)).sum()), "n_neg": int((hi_sc & (raw["pol_sign"] < 0)).sum()),
            "flipped_sign": False,
        })
        print("Polarization handedness check (LH should be >0 for BOTH BR>0 and BR<0):", pol_check)
        if "sp_lh_mc" not in raw.columns and np.isfinite(pos_m) and np.isfinite(neg_m) and pos_m < -0.02 and neg_m < -0.02:
            df["sp_lh_eff"] = -df["sp_lh_signed"]
            pol_check["flipped_sign"] = True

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
    # Low circular-polarization subset: McIntyre et al. (2024/2025, Secs. III.2 & III.3.2)
    # smoothed left-handed maximum above f1/2 < 0.5 (sp_lh_mc < 0.5)
    qc_lowp = qc_all[qc_all["sp_lh_eff"] < 0.5].copy()
    # Legacy signed band-average proxy (< 0.5 over [0.15, 2.5]*f_rho_tot) for sensitivity comparison
    qc_lowp_bandavg = qc_all[qc_all["sp_lh_band_avg"] < 0.5].copy()
    # Absolute-polarization variant of McIntyre metric (Sec. III.2 Doppler-inversion cross-check)
    qc_lowp_absmc = qc_all[qc_all["sp_abs_mc"] < 0.5].copy() if "sp_abs_mc" in qc_all.columns else qc_lowp.copy()
    # Even stricter unsigned-coherent ion-band filter
    qc_strictp = qc_all[qc_all["sp_coh_max"] < 0.35].copy()
    # Also require a genuine transition range (aT - aI >= 0.4 and aT - aK >= 0.15)
    qc_clear = qc_lowp[(qc_lowp["sh07_aT"] - qc_lowp["sh07_aI"] >= 0.4) & (qc_lowp["sh07_aT"] >= qc_lowp["sh07_aK"] + 0.15)].copy()

    print(f"Dataset sizes: raw={len(df)} | qc_all={len(qc_all)} ({qc_all['enc'].nunique()} enc) | "
          f"lowp(McIntyre sp_LH<0.5)={len(qc_lowp)} | abs_mc<0.5={len(qc_lowp_absmc)} | "
          f"bandavg<0.5={len(qc_lowp_bandavg)} | strictp(coh<0.35)={len(qc_strictp)} | clear_TR={len(qc_clear)}")
    print(f"  lowp beta<=0.5: {(qc_lowp['beta_i']<=0.5).sum()} | |sc|>=0.4: {(qc_lowp['abs_sc']>=0.4).sum()} | "
          f"both: {((qc_lowp['beta_i']<=0.5)&(qc_lowp['abs_sc']>=0.4)).sum()} | "
          f"E01-10: {(qc_lowp['enc']<=10).sum()} | E11-24: {(qc_lowp['enc']>=11).sum()}")

    results = {
        "counts": {
            "raw": int(len(df)),
            "qc_all": int(len(qc_all)),
            "qc_all_enc": int(qc_all["enc"].nunique()),
            "qc_lowp": int(len(qc_lowp)),
            "qc_lowp_mc_w1": int((qc_all["sp_lh_mc_w1"] < 0.5).sum()) if "sp_lh_mc_w1" in qc_all.columns else int(len(qc_lowp)),
            "qc_lowp_mc_w5": int((qc_all["sp_lh_mc_w5"] < 0.5).sum()) if "sp_lh_mc_w5" in qc_all.columns else int(len(qc_lowp)),
            "qc_lowp_abs_mc": int(len(qc_lowp_absmc)),
            "qc_lowp_bandavg": int(len(qc_lowp_bandavg)),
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
            "median_sm2_aI": float(qc_lowp["sm2_aI"].median()),
            "median_sm2_aT": float(qc_lowp["sm2_aT"].median()),
            "median_sm2_aK": float(qc_lowp["sm2_aK"].median()),
            "median_sm2_rmse": float(qc_lowp["sm2_rmse"].median()),
            "median_sh07_rmse": float(qc_lowp["sh07_rmse"].median()),
        },
        "polarization_check": pol_check,
    }

    # --- 1. Positive controls reproducing McIntyre (2024/2025) PRX ---
    # 1a. alpha_T vs |sigma_c|, beta_i, sp_lh_eff (all qc_all)
    results["positive_controls"] = {
        "aT_on_sc_beta_pol": run_reg(qc_all, "sh07_aT", ["abs_sc", "log_beta", "sp_lh_eff", "log_r"], "aT positive control (McIntyre sp_LH)", B=args.boot_B),
        "aT_on_sc_beta_pol_bandavg": run_reg(qc_all, "sh07_aT", ["abs_sc", "log_beta", "sp_lh_band_avg", "log_r"], "aT positive control (band-avg proxy)", B=args.boot_B),
        "k2_on_pol_sc_r_th_conv": run_reg(qc_all, "log_sh07_k2", ["sp_lh_eff", "abs_sc", "log_r", "log_sinth", "log_conv"], "k2 positive control (McIntyre sp_LH)", B=args.boot_B),
        "k2_on_abs_pol_sc_r_th_conv": run_reg(qc_all, "log_sh07_k2", ["sp_abs_mc" if "sp_abs_mc" in qc_all.columns else "sp_abs_band", "abs_sc", "log_r", "log_sinth", "log_conv"], "k2 abs-pol control", B=args.boot_B),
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

    # --- 2. McIntyre fixed-(2*pi*rho_i/V) binned test (bin-width sensitivity + random-effects pool!) ---
    results["mcintyre_binned"] = {
        f"nbins_{nb}": mcintyre_binned(qc_lowp, "log_sh07_k1", "log_1m_sc", n_bins=nb)
        for nb in (4, 6, 8, 12, 16)
    }
    results["mcintyre_binned_sm2"] = {
        f"nbins_{nb}": mcintyre_binned(qc_lowp, "log_sm2_k1", "log_1m_sc", n_bins=nb)
        for nb in (6, 8, 12)
    }
    results["mcintyre_binned_sm4_8"] = mcintyre_binned(
        qc_lowp, "log_sm4_k1", "log_1m_sc", n_bins=8
    )
    results["mcintyre_binned_bandavg_8"] = mcintyre_binned(
        qc_lowp_bandavg, "log_sh07_k1", "log_1m_sc", n_bins=8
    )
    results["mcintyre_binned_abs_mc_8"] = mcintyre_binned(
        qc_lowp_absmc, "log_sh07_k1", "log_1m_sc", n_bins=8
    )
    if "sp_lh_mc_w1" in qc_all.columns:
        results["mcintyre_binned_mc_w1_8"] = mcintyre_binned(
            qc_all[qc_all["sp_lh_mc_w1"] < 0.5], "log_sh07_k1", "log_1m_sc", n_bins=8
        )
        results["mcintyre_binned_mc_w5_8"] = mcintyre_binned(
            qc_all[qc_all["sp_lh_mc_w5"] < 0.5], "log_sh07_k1", "log_1m_sc", n_bins=8
        )
    results["mcintyre_binned_barrier_only"] = mcintyre_binned(
        qc_lowp[(qc_lowp["beta_i"] <= 0.5) & (qc_lowp["abs_sc"] >= 0.4)], "log_sh07_k1", "log_1m_sc", n_bins=8
    )
    results["mcintyre_binned_ktot_8"] = mcintyre_binned(
        qc_lowp, "log_k1_tot_rho", "log_1m_sc", n_bins=8
    )
    results["mcintyre_binned_within_conv_8"] = mcintyre_binned(
        qc_lowp, "log_sh07_k1", "log_1m_sc", n_bins=8, within_controls=["log_conv"]
    )
    results["mcintyre_binned_cperp_exact_8"] = mcintyre_binned(
        qc_lowp, "log_sh07_k1", "log_1m_sc", c_col="log_conv_perp", n_bins=8
    )
    results["mcintyre_binned_cperp_exact_beta_le05_8"] = mcintyre_binned(
        qc_lowp[qc_lowp["beta_i"] <= 0.5], "log_sh07_k1", "log_1m_sc", c_col="log_conv_perp", n_bins=8
    )
    # Regime-stratified, trimmed, equal-log-width, and LOEO diagnostics of M1 bin heterogeneity
    results["mcintyre_binned_beta_le05_8"] = mcintyre_binned(
        qc_lowp[qc_lowp["beta_i"] <= 0.5], "log_sh07_k1", "log_1m_sc", n_bins=8
    )
    results["mcintyre_binned_beta_gt05_8"] = mcintyre_binned(
        qc_lowp[qc_lowp["beta_i"] > 0.5], "log_sh07_k1", "log_1m_sc", n_bins=8
    )
    results["mcintyre_binned_E01_E10_8"] = mcintyre_binned(
        qc_lowp[qc_lowp["enc"] <= 10], "log_sh07_k1", "log_1m_sc", n_bins=8
    )
    results["mcintyre_binned_E12_E23_8"] = mcintyre_binned(
        qc_lowp[qc_lowp["enc"] >= 11], "log_sh07_k1", "log_1m_sc", n_bins=8
    )
    p5_c, p95_c = np.nanpercentile(qc_lowp["conv_fac_s"], [5, 95])
    qc_trim = qc_lowp[(qc_lowp["conv_fac_s"] >= p5_c) & (qc_lowp["conv_fac_s"] <= p95_c)].copy()
    results["mcintyre_binned_trimmed_p5_p95_8"] = mcintyre_binned(
        qc_trim, "log_sh07_k1", "log_1m_sc", n_bins=8
    )
    # Equal-log-width bins over [0.07, 0.35] s
    elw_edges = np.linspace(np.log10(0.07), np.log10(0.35), 7)
    elw_bins, elw_bs, elw_ses, elw_cmeds = [], [], [], []
    for k in range(len(elw_edges) - 1):
        sb_e = qc_lowp[(qc_lowp["log_conv"] >= elw_edges[k]) & (qc_lowp["log_conv"] < elw_edges[k + 1] + (1e-6 if k == len(elw_edges) - 2 else 0.0))]
        if len(sb_e) < 20:
            continue
        Xe = np.column_stack([np.ones(len(sb_e)), sb_e["log_1m_sc"].to_numpy()])
        be, see, *_ = ols_hc1(Xe, sb_e["log_sh07_k1"].to_numpy())
        cm = float(10 ** sb_e["log_conv"].median())
        elw_bs.append(float(be[1])); elw_ses.append(float(see[1])); elw_cmeds.append(cm)
        elw_bins.append({
            "bin": k, "n": int(len(sb_e)),
            "c_lo": float(10 ** elw_edges[k]), "c_hi": float(10 ** elw_edges[k + 1]), "c_med": cm,
            "beta_med": float(sb_e["beta_i"].median()),
            "b": float(be[1]), "se": float(see[1]), "z_vs_025": float((be[1] - 0.25) / see[1]),
        })
    elw_out = _pool_random_effects(elw_bs, elw_ses, c_meds=elw_cmeds)
    elw_out.update({"n_bins_used": len(elw_bins), "n_total": int(sum(b["n"] for b in elw_bins)), "bins": elw_bins})
    results["mcintyre_binned_equal_log_width_6"] = elw_out
    # Leave-one-encounter-out (LOEO) stability for M1 (DL RE), M2, and M1 bin 7
    loeo_m1, loeo_m1_se, loeo_m1_Q, loeo_b7, loeo_m2 = [], [], [], [], []
    for enc_drop in sorted(qc_lowp["enc"].unique()):
        sub_e = qc_lowp[qc_lowp["enc"] != enc_drop]
        r1_e = mcintyre_binned(sub_e, "log_sh07_k1", "log_1m_sc", n_bins=8)
        loeo_m1.append(float(r1_e["pooled_b"]))
        loeo_m1_se.append(float(r1_e["pooled_se"]))
        loeo_m1_Q.append(float(r1_e["Q"]))
        loeo_b7.append(float(r1_e["bins"][-1]["b"]))
        s2_e = sub_e[["log_sh07_k1", "log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]].dropna()
        X2_e = np.column_stack([np.ones(len(s2_e)), s2_e["log_1m_sc"], s2_e["log_beta"], s2_e["log_r"], s2_e["log_sinth"], s2_e["log_V"]])
        b2_e, *_ = ols_hc1(X2_e, s2_e["log_sh07_k1"].to_numpy())
        loeo_m2.append(float(b2_e[1]))
    results["loeo_stability"] = {
        "n_enc": int(len(loeo_m1)),
        "M1_re_min_max": [float(min(loeo_m1)), float(max(loeo_m1))],
        "M1_re_se_min_max": [float(min(loeo_m1_se)), float(max(loeo_m1_se))],
        "M1_Q_min_max": [float(min(loeo_m1_Q)), float(max(loeo_m1_Q))],
        "M1_bin7_min_max": [float(min(loeo_b7)), float(max(loeo_b7))],
        "M2_min_max": [float(min(loeo_m2)), float(max(loeo_m2))],
    }
    # Detailed diagnostic for the highest conversion-factor bin (bin 7 of 8)
    qs8 = np.quantile(qc_lowp["log_conv"].dropna(), np.linspace(0, 1, 9))
    qs8[0] -= 1e-6; qs8[-1] += 1e-6
    b7 = qc_lowp[(qc_lowp["log_conv"] >= qs8[7]) & (qc_lowp["log_conv"] < qs8[8])].copy()
    def _bin7_fit(y_c, x_cs):
        sb7 = b7[[y_c] + x_cs].dropna()
        X7 = np.column_stack([np.ones(len(sb7))] + [sb7[c].to_numpy() for c in x_cs])
        bb, ss, rr, _, _, _ = ols_hc1(X7, sb7[y_c].to_numpy())
        return {"n": int(len(sb7)), "b": float(bb[1]), "se": float(ss[1]), "r2": float(rr)}
    results["mcintyre_bin7_diagnostics"] = {
        "n": int(len(b7)),
        "c_lo": float(10 ** qs8[7]),
        "c_hi": float(10 ** qs8[8]),
        "log_conv_span_dex": float(b7["log_conv"].max() - b7["log_conv"].min()),
        "beta_med": float(b7["beta_i"].median()),
        "beta_p90": float(np.nanpercentile(b7["beta_i"], 90)),
        "frac_beta_le_05": float((b7["beta_i"] <= 0.5).mean()),
        "corr_log_conv_x": float(np.corrcoef(b7["log_conv"], b7["log_1m_sc"])[0, 1]),
        "corr_log_beta_x": float(np.corrcoef(b7["log_beta"], b7["log_1m_sc"])[0, 1]),
        "raw": _bin7_fit("log_sh07_k1", ["log_1m_sc"]),
        "plus_conv": _bin7_fit("log_sh07_k1", ["log_1m_sc", "log_conv"]),
        "plus_conv_sinth": _bin7_fit("log_sh07_k1", ["log_1m_sc", "log_conv", "log_sinth"]),
        "M2_controls": _bin7_fit("log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        "raw_log_f1": _bin7_fit("log_f1", ["log_1m_sc"]),
        "raw_k1_di": _bin7_fit("log_sh07_k1di", ["log_1m_sc"]),
    }
    for bcap_lbl, bcap_val in (("beta_le_5", 5.0), ("beta_le_2", 2.0)):
        sb_c = b7[b7["beta_i"] <= bcap_val][["log_sh07_k1", "log_1m_sc"]].dropna()
        Xc = np.column_stack([np.ones(len(sb_c)), sb_c["log_1m_sc"].to_numpy()])
        bc, sc_e, rc, _, _, _ = ols_hc1(Xc, sb_c["log_sh07_k1"].to_numpy())
        results["mcintyre_bin7_diagnostics"][bcap_lbl] = {"n": int(len(sb_c)), "b": float(bc[1]), "se": float(sc_e[1]), "r2": float(rc)}
    # Continuous unbinned interaction diagnostics (testing whether conv/beta/sinth/r moderate gamma)
    qi = qc_lowp.copy()
    for c_mod in ("log_conv", "log_beta", "log_r", "log_sinth", "log_V"):
        qi[c_mod + "_c"] = qi[c_mod] - qi[c_mod].median()
        qi["x_by_" + c_mod] = qi["log_1m_sc"] * qi[c_mod + "_c"]
    results["interaction_diagnostics"] = {
        "unbinned_conv": run_reg(qi, "log_sh07_k1", ["log_1m_sc", "log_conv_c", "x_by_log_conv"], "Unbinned 1D conv interaction", B=min(args.boot_B, 400)),
        "M2_plus_x_conv": run_reg(qi, "log_sh07_k1", ["log_1m_sc", "log_beta_c", "log_r_c", "log_sinth_c", "log_V_c", "log_conv_c", "x_by_log_conv"], "M2 + x*log_conv", B=min(args.boot_B, 400)),
        "M2_plus_x_sinth": run_reg(qi, "log_sh07_k1", ["log_1m_sc", "log_beta_c", "log_r_c", "log_sinth_c", "log_V_c", "x_by_log_sinth"], "M2 + x*log_sinth", B=min(args.boot_B, 400)),
        "M2_horse_race": run_reg(qi, "log_sh07_k1", ["log_1m_sc", "log_beta_c", "log_r_c", "log_sinth_c", "log_V_c", "log_conv_c", "x_by_log_conv", "x_by_log_beta", "x_by_log_sinth", "x_by_log_r"], "M2 simultaneous interactions", B=min(args.boot_B, 400)),
        "k1_di_conv": run_reg(qi, "log_sh07_k1di", ["log_1m_sc", "log_conv_c", "x_by_log_conv"], "k1*d_i 1D conv interaction", B=min(args.boot_B, 400)),
    }
    # High-|sigma_c| piecewise-hinge (>= 0.80) nonlinearity & Webb wild cluster bootstrap checks
    def _hinge80_slope(df_s, y_c, ctrl_cs):
        s_h = df_s[[y_c, "log_1m_sc"] + ctrl_cs + ["enc"]].dropna().copy()
        h80 = np.minimum(0.0, s_h["log_1m_sc"].to_numpy(float) - np.log10(0.20))
        X = np.column_stack([np.ones(len(s_h)), s_h["log_1m_sc"].to_numpy(float), h80] + [s_h[c].to_numpy(float) for c in ctrl_cs])
        yv = s_h[y_c].to_numpy(float)
        b = np.linalg.solve(X.T @ X, X.T @ yv)
        e = yv - X @ b
        enc = s_h["enc"].to_numpy()
        u_e = np.unique(enc); G = len(u_e); n, p = X.shape
        meat = sum(np.outer(X[enc == g].T @ e[enc == g], X[enc == g].T @ e[enc == g]) for g in u_e)
        inv = np.linalg.inv(X.T @ X)
        V = (G / max(G - 1, 1)) * ((n - 1) / max(n - p, 1)) * inv @ meat @ inv
        hi_b = float(b[1] + b[2])
        hi_se = float(np.sqrt(max(V[1, 1] + V[2, 2] + 2.0 * V[1, 2], 0.0)))
        return {"n": int(n), "slope_hi80": hi_b, "se_cr_hi80": hi_se, "z_vs_025": float((hi_b - 0.25) / hi_se),
                "delta_hinge80": float(b[2]), "se_delta": float(np.sqrt(max(V[2, 2], 0.0)))}

    def _wild_cluster_p(df_s, y_c, x_cs, gamma0=0.25, B_w=2000, seed=42):
        s_w = df_s[[y_c] + x_cs + ["enc"]].dropna()
        X = np.column_stack([np.ones(len(s_w))] + [s_w[c].to_numpy(float) for c in x_cs])
        yv = s_w[y_c].to_numpy(float)
        enc = s_w["enc"].to_numpy()
        u_e = np.unique(enc); G = len(u_e); n, p = X.shape
        g_idx = np.searchsorted(u_e, enc)
        inv = np.linalg.inv(X.T @ X)
        Xt_inv = inv @ X.T
        b_h = Xt_inv @ yv
        e_h = yv - X @ b_h
        S0 = np.zeros((G, p)); np.add.at(S0, g_idx, X * e_h[:, None])
        scale = (G / max(G - 1, 1)) * ((n - 1) / max(n - p, 1))
        se_obs = float(np.sqrt(max(scale * float(inv[1, :] @ (S0.T @ S0) @ inv[:, 1]), 1e-30)))
        t_obs = float((b_h[1] - gamma0) / se_obs)
        Xr = np.delete(X, 1, axis=1)
        br = np.linalg.lstsq(Xr, yv - gamma0 * X[:, 1], rcond=None)[0]
        yr = gamma0 * X[:, 1] + Xr @ br
        er = yv - yr
        rng = np.random.default_rng(seed)
        webb = np.array([-np.sqrt(1.5), -1.0, -np.sqrt(0.5), np.sqrt(0.5), 1.0, np.sqrt(1.5)])
        n_ext = 0
        for _ in range(B_w):
            wg = rng.choice(webb, size=G, replace=True)
            yb = yr + er * wg[g_idx]
            bb = Xt_inv @ yb
            eb = yb - X @ bb
            Sb = np.zeros((G, p)); np.add.at(Sb, g_idx, X * eb[:, None])
            vb = scale * float(inv[1, :] @ (Sb.T @ Sb) @ inv[:, 1])
            tb = (bb[1] - gamma0) / np.sqrt(max(vb, 1e-30))
            if abs(tb) >= abs(t_obs):
                n_ext += 1
        return {"n": int(n), "G": int(G), "b": float(b_h[1]), "se_cr": se_obs, "t_obs": t_obs,
                "B": int(B_w), "n_ext": int(n_ext), "p_wild_webb_025": float(n_ext / B_w)}

    sl23_lowb_df = df[(df["beta_i"] <= 0.5) & (df["sp_lh_eff"] < 0.5) & (df["abs_sc"] < 0.985) & df["log_sl23_k1"].notna() & df["log_1m_sc"].notna()].copy()
    results["nonlinearity_and_wild_boot"] = {
        "hinge80_M2": _hinge80_slope(qc_lowp, "log_sh07_k1", ["log_beta", "log_r", "log_sinth", "log_V"]),
        "hinge80_M2_beta05": _hinge80_slope(qc_lowp[qc_lowp["beta_i"] <= 0.5], "log_sh07_k1", ["log_beta", "log_r", "log_sinth", "log_V"]),
        "hinge80_M4": _hinge80_slope(qc_lowp, "log_sh07_k1", ["log_beta", "log_r", "log_sinth", "log_V", "sh07_aT"]),
        "hinge80_sl23_beta05": _hinge80_slope(sl23_lowb_df, "log_sl23_k1", ["log_beta", "log_r", "log_sinth", "log_V"]),
        "wild_boot_M2": _wild_cluster_p(qc_lowp, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"], B_w=args.boot_B),
        "wild_boot_M4": _wild_cluster_p(qc_lowp, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V", "sh07_aT"], B_w=args.boot_B),
    }
    mc8_p = results["mcintyre_binned"]["nbins_8"]
    print(
        f"M1 8-bin fixed 2pi*rho_i/V: DL RE={mc8_p['pooled_b']:+.4f}±{mc8_p['pooled_se']:.4f} "
        f"(CI=[{mc8_p['ci95_lo']:+.4f},{mc8_p['ci95_hi']:+.4f}], z_025={mc8_p['z_vs_025']:+.2f}) | "
        f"HKSJ SE={mc8_p['se_hksj']:.4f} (t_025={mc8_p['t_hksj_vs_025']:+.2f}) | "
        f"FE={mc8_p['pooled_b_fe']:+.4f}±{mc8_p['pooled_se_fe']:.4f} | "
        f"Q={mc8_p['Q']:.2f} (df={mc8_p['df']}, p={mc8_p['p_Q']:.2e}, I2={100*mc8_p['I2']:.1f}%) | "
        f"meta-reg={mc8_p['meta_reg_slope']:+.3f}±{mc8_p['meta_reg_se']:.3f}/dex (p={mc8_p['meta_reg_p']:.2e})"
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
        ("pol_mc_w1_lt05",    qc_all[qc_all["sp_lh_mc_w1"] < 0.5] if "sp_lh_mc_w1" in qc_all.columns else qc_lowp, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("pol_mc_w5_lt05",    qc_all[qc_all["sp_lh_mc_w5"] < 0.5] if "sp_lh_mc_w5" in qc_all.columns else qc_lowp, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("pol_abs_mc_lt05",   qc_lowp_absmc, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
        ("pol_bandavg_lt05",  qc_lowp_bandavg, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"]),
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

    # --- 5b. Masked vs unmasked f1 break-shift audit, sp_lh_mc threshold sweep, & smooth own-QC ---
    dlog_abs = np.log10(qc_all["sh07_f1"] / qc_all["sh10_f1"]).abs()
    dlog_sgn = np.log10(qc_all["sh07_f1"] / qc_all["sh10_f1"])
    mask_audit = {}
    for lbl_m, m_s in [
        ("sp_lh_mc_lt_05", qc_all["sp_lh_eff"] < 0.5),
        ("sp_lh_mc_ge_05", qc_all["sp_lh_eff"] >= 0.5),
        ("leaked_bandavg_only", (qc_all["sp_lh_band_avg"] < 0.5) & (qc_all["sp_lh_eff"] >= 0.5)),
        ("sp_lh_bandavg_lt_05", qc_all["sp_lh_band_avg"] < 0.5),
        ("sp_lh_mc_lt_03", qc_all["sp_lh_eff"] < 0.3),
    ]:
        sa = dlog_abs[m_s].dropna(); ss = dlog_sgn[m_s].dropna()
        mask_audit[lbl_m] = {
            "n": int(len(sa)),
            "med_abs_dlog10_f1": float(sa.median()),
            "p75_abs_dlog10_f1": float(sa.quantile(0.75)),
            "frac_gt_01dex": float((sa > 0.1).mean()),
            "med_signed_dlog10_f1": float(ss.median()),
        }
    thr_sweep = []
    for thr in (0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 1.01):
        sub_t = qc_all[qc_all["sp_lh_eff"] < thr].copy()
        mc_t = mcintyre_binned(sub_t, "log_sh07_k1", "log_1m_sc", n_bins=8)
        r2_t = run_reg(sub_t, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"], f"M2_thr{thr}", B=200)
        r4_t = run_reg(sub_t, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V", "sh07_aT"], f"M4_thr{thr}", B=200)
        r43_t = run_reg(sub_t, "log_sh07_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V", "log_tau", "sigma_r", "log_dbb", "sp_lh_eff", "icw_frac_rem", "sh07_aT"], f"M4M3_thr{thr}", B=200)
        thr_sweep.append({
            "thr": float(thr), "n": int(len(sub_t)),
            "M1_re_b": float(mc_t["pooled_b"]), "M1_re_se": float(mc_t["pooled_se"]),
            "M1_z025": float(mc_t["z_vs_025"]), "M1_Q": float(mc_t["Q"]),
            "M2_b": float(r2_t["coefs"]["log_1m_sc"]["b"]), "M2_se": float(r2_t["coefs"]["log_1m_sc"]["se_cr"]),
            "M4_b": float(r4_t["coefs"]["log_1m_sc"]["b"]), "M4_se": float(r4_t["coefs"]["log_1m_sc"]["se_cr"]),
            "M4M3_b": float(r43_t["coefs"]["log_1m_sc"]["b"]), "M4M3_se": float(r43_t["coefs"]["log_1m_sc"]["se_cr"]),
        })
    smooth_own_qc = {}
    for p_sm in ("sm2", "sm4"):
        sub_s = qc_lowp[(qc_lowp[f"{p_sm}_aK"] <= qc_lowp[f"{p_sm}_aT"] + 0.1) & (qc_lowp[f"{p_sm}_rmse"] < 0.25)].copy()
        mc_s = mcintyre_binned(sub_s, f"log_{p_sm}_k1", "log_1m_sc", n_bins=8)
        r2_s = run_reg(sub_s, f"log_{p_sm}_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V"], f"{p_sm}_M2_ownQC", B=400)
        r4_s = run_reg(sub_s, f"log_{p_sm}_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V", f"{p_sm}_aT"], f"{p_sm}_M4_ownQC", B=400)
        r43_s = run_reg(sub_s, f"log_{p_sm}_k1", ["log_1m_sc", "log_beta", "log_r", "log_sinth", "log_V", "log_tau", "sigma_r", "log_dbb", "sp_lh_eff", "icw_frac_rem", f"{p_sm}_aT"], f"{p_sm}_M4M3_ownQC", B=400)
        smooth_own_qc[p_sm] = {
            "n": int(len(sub_s)),
            "M1_re_b": float(mc_s["pooled_b"]), "M1_re_se": float(mc_s["pooled_se"]),
            "M1_Q": float(mc_s["Q"]), "M1_z025": float(mc_s["z_vs_025"]),
            "M2": r2_s["coefs"]["log_1m_sc"],
            "M4": r4_s["coefs"]["log_1m_sc"],
            "M4M3": r43_s["coefs"]["log_1m_sc"],
        }
    results["icw_mask_diagnostics"] = {"f1_mask_shift_audit": mask_audit, "sp_lh_mc_threshold_sweep": thr_sweep}
    results["smooth_own_qc"] = smooth_own_qc

    # --- 5c. Synthetic 3-axis time-series benchmark: Morlet sp_lh_mc vs McIntyre FFT sliding-window sigma_p^LH ---
    rng_p = np.random.default_rng(2027)
    fs_p = 73.2421875
    N_p = int(round(fs_p * 360.0))
    t_p = np.arange(N_p) / fs_p
    f_rfft = np.fft.rfftfreq(N_p, d=1.0 / fs_p)
    lf_rfft = np.log10(np.maximum(f_rfft, 1e-4))
    freqs_m = np.geomspace(0.012, 24.0, 64)
    p_recs = []
    for k_p in range(48):
        icw_a = float(rng_p.choice([0.0, 0.0, 0.8, 1.5, 2.5, 4.0, 6.0]))
        duty = float(rng_p.choice([0.25, 0.5, 1.0])) if icw_a > 0 else 1.0
        f1_p = float(rng_p.uniform(0.8, 2.2))
        f2_p = f1_p * float(rng_p.uniform(2.5, 4.0))
        icw_f = f1_p * float(rng_p.uniform(0.9, 1.8))
        br_s = 1.0 if (k_p % 2 == 0) else -1.0
        lp_p = eval_smooth_3pl(lf_rfft, 0.0, 1.65, 3.8, 2.6, np.log10(f1_p), np.log10(f2_p), n=2.0)
        amp_p = np.sqrt(10.0 ** lp_p); amp_p[0] = 0.0
        comps = []
        for _ in range(3):
            z_p = amp_p * np.exp(1j * rng_p.uniform(0.0, 2.0 * np.pi, size=len(f_rfft)))
            z_p[0] = 0.0; z_p[-1] = np.abs(z_p[-1])
            comps.append(np.fft.irfft(z_p, n=N_p))
        b1_p, b2_p, bp_p = comps
        if icw_a > 0:
            env_f = np.exp(-0.5 * ((f_rfft - icw_f) / (0.22 * icw_f)) ** 2)
            a_loc = float(np.interp(icw_f, f_rfft, amp_p))
            W_sp = (icw_a * a_loc) * env_f * np.exp(1j * rng_p.uniform(0.0, 2.0 * np.pi, size=len(f_rfft)))
            W_sp[0] = 0.0; W_sp[-1] = 0.0
            w1_p = np.fft.irfft(W_sp, n=N_p)
            w2_p = np.fft.irfft(1j * W_sp, n=N_p)
            if duty < 1.0:
                t_c = float(rng_p.uniform(72.0, 288.0))
                win_t = np.exp(-0.5 * ((t_p - t_c) / (180.0 * duty)) ** 2)
                w1_p *= win_t; w2_p *= win_t
            b1_p = b1_p + w1_p; b2_p = b2_p + w2_p
        B0_p = np.array([br_s * 40.0, 20.0, 5.0])
        e1_p, e2_p, b0_p = field_aligned_basis(B0_p)
        B_syn = B0_p[None, :] + np.outer(b1_p, e1_p) + np.outer(b2_p, e2_p) + np.outer(bp_p, b0_p)
        wt_p = morlet_cwt_psd(B_syn, fs_p, freqs_m, spike_mask=False, sigma_p_thresh_list=(0.7,))
        fmax_p = min(15.0, 3.0 * f2_p)
        sp_w3 = compute_mcintyre_sp_lh(freqs_m, wt_p["sig_p_lh_f"], f1_p, f_max=fmax_p, smooth_win=3)
        ib_p = (freqs_m >= max(0.05, 0.15 * f2_p)) & (freqs_m <= min(fmax_p, 2.5 * f2_p))
        sp_ba = float(np.nanmean(wt_p["sig_p_lh_f"][ib_p]))
        B0_m = B_syn.mean(axis=0); e1_m, e2_m, _ = field_aligned_basis(B0_m)
        dB_m = B_syn - B0_m
        F1_m = np.fft.rfft(dB_m @ e1_m); F2_m = np.fft.rfft(dB_m @ e2_m)
        num_m = -2.0 * np.imag(F1_m * np.conj(F2_m)); den_m = np.abs(F1_m) ** 2 + np.abs(F2_m) ** 2
        sp_raw_f = num_m / np.maximum(den_m, 1e-30)
        bnd_f = (f_rfft > 0.5 * f1_p) & (f_rfft <= fmax_p)
        s_pw61 = pd.Series(num_m).rolling(61, center=True).mean().to_numpy() / np.maximum(pd.Series(den_m).rolling(61, center=True).mean().to_numpy(), 1e-30)
        s_sg61 = pd.Series(sp_raw_f).rolling(61, center=True).mean().to_numpy()
        s_sg101 = pd.Series(sp_raw_f).rolling(101, center=True).mean().to_numpy()
        p_recs.append({
            "icw_a": icw_a, "sp_w3": sp_w3, "sp_ba": sp_ba,
            "fft_pw61": float(np.nanmax(s_pw61[bnd_f])),
            "fft_sg61": float(np.nanmax(s_sg61[bnd_f])),
            "fft_sg101": float(np.nanmax(s_sg101[bnd_f])),
        })
    pdf_b = pd.DataFrame(p_recs)
    pol_bench = {"n_windows": int(len(pdf_b)), "zero_icw_med_w3": float(pdf_b.loc[pdf_b["icw_a"] == 0, "sp_w3"].median())}
    for fc_col in ("fft_pw61", "fft_sg61", "fft_sg101"):
        pol_bench[fc_col] = {
            "corr_w3": float(np.corrcoef(pdf_b["sp_w3"], pdf_b[fc_col])[0, 1]),
            "agree_lt05_w3": float(((pdf_b["sp_w3"] < 0.5) == (pdf_b[fc_col] < 0.5)).mean()),
            "agree_lt05_bandavg": float(((pdf_b["sp_ba"] < 0.5) == (pdf_b[fc_col] < 0.5)).mean()),
            "med_diff_w3_minus_fft": float((pdf_b["sp_w3"] - pdf_b[fc_col]).median()),
        }
    n_hi_fft = int((pdf_b["fft_pw61"] >= 0.5).sum())
    pol_bench["strong_icw_caught_w3_frac"] = float(((pdf_b["fft_pw61"] >= 0.5) & (pdf_b["sp_w3"] >= 0.5)).sum() / max(n_hi_fft, 1))
    pol_bench["strong_icw_caught_bandavg_frac"] = float(((pdf_b["fft_pw61"] >= 0.5) & (pdf_b["sp_ba"] >= 0.5)).sum() / max(n_hi_fft, 1))
    results["morlet_vs_fft_pol_benchmark"] = pol_bench
    print("Morlet-vs-FFT synthetic polarization benchmark:", json.dumps(pol_bench))

    # --- 6. Attach synthetic calibration if available ---
    if args.syn and os.path.exists(args.syn):
        with open(args.syn) as f:
            results["synthetic_calibration"] = json.load(f)

    # Save JSON
    out_dir = os.path.dirname(os.path.abspath(args.out_json))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(args.out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSAVED {args.out_json}")

    # --- 7. Binned profile data + Publication-Quality Figures ---
    make_figures(qc_all, qc_lowp, results, args.fig_dir)


def make_figures(qc_all, qc_lowp, results, fig_dir):
    os.makedirs(fig_dir, exist_ok=True)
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
    fig.tight_layout(); fig.savefig(os.path.join(fig_dir, "fig1_controls_and_conv_bins.png")); plt.close(fig)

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
    fig.tight_layout(); fig.savefig(os.path.join(fig_dir, "fig2_scaling_and_partial_residual.png")); plt.close(fig)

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
        ("Smooth 3PL (n=2, fixed)", ("sensitivity", "fitter_sm2", "log_1m_sc")),
        ("Smooth 3PL (n=4, fixed)", ("sensitivity", "fitter_sm4", "log_1m_sc")),
        ("Slope=2.3 (all low-p)", ("sensitivity", "fitter_sl23_all", "log_1m_sc")),
        ("Slope=2.3 (β_i≤0.5)", ("sensitivity", "fitter_sl23_beta05", "log_1m_sc")),
        ("Single-break 2PL", ("sensitivity", "fitter_pl2", "log_1m_sc")),
        ("Mask |σ_p|≤0.5", ("sensitivity", "mask_sh05", "log_1m_sc")),
        ("Mask |σ_p|≤0.3", ("sensitivity", "mask_sh03", "log_1m_sc")),
        ("Unmasked (|σ_p|≤1)", ("sensitivity", "mask_unmasked_10", "log_1m_sc")),
        ("Abs pol max <0.5", ("sensitivity", "pol_abs_mc_lt05", "log_1m_sc")),
        ("Band-avg proxy <0.5", ("sensitivity", "pol_bandavg_lt05", "log_1m_sc")),
        ("Strict coh. pol <0.35", ("sensitivity", "strict_coh_lt035", "log_1m_sc")),
        ("θ_BV ≥ 30°", ("sensitivity", "theta_gt_30", "log_1m_sc")),
        ("θ_BV ≥ 45°", ("sensitivity", "theta_gt_45", "log_1m_sc")),
        ("E01–E10 (McIntyre epoch)", ("sensitivity", "epoch_E01_E10", "log_1m_sc")),
        ("E12–E23 (new encounters)", ("sensitivity", "epoch_E11_E24", "log_1m_sc")),
        (r"$k_{\perp,1} d_i$ norm", ("model_ladder", "MC_di_norm", "log_1m_sc")),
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
    # Add McIntyre pooled 8-bin random-effects point at top
    mc8 = results["mcintyre_binned"]["nbins_8"]
    ax.errorbar([mc8["pooled_b"]], [len(labels) + 0.3], xerr=[[1.96 * mc8["pooled_se"]], [1.96 * mc8["pooled_se"]]],
                fmt="s", color="#d62728", capsize=3, ms=5, label="McIntyre 8-bin pooled (DL RE)")
    ax.axvline(0.0, color="gray", ls=":", lw=1.2, label=r"$\gamma = 0$")
    ax.axvline(0.25, color="black", ls="--", lw=1.4, label=r"$\gamma = 1/4$")
    ax.axvline(0.50, color="purple", ls="-.", lw=1.1, label=r"$\gamma = 1/2$")
    ax.set_yticks(list(yp) + [len(labels) + 0.3])
    ax.set_yticklabels(labels + [f"M1: Fixed 2πρ_i/V (8 bins RE, n={mc8.get('n_total',0)})"], fontsize=7.8)
    ax.set_xlabel(r"Estimated cross-helicity exponent $\hat\gamma$ (95% CI: enc. boot / DL RE)")
    ax.set_title(r"PC-006666: Cross-helicity break-scaling exponent across specifications")
    ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(fig_dir, "fig3_forest_plot.png")); plt.close(fig)

    # Fig 4: Synthetic calibration summary (if present)
    if "synthetic_calibration" in results:
        syn = results["synthetic_calibration"]
        scen_specs = [
            ("sharp_noICW_g0.00",           "sharp\ng=0"),
            ("sharp_noICW_g0.25",           "sharp\ng=0.25"),
            ("sharp_noICW_g0.50",           "sharp\ng=0.5"),
            ("smooth_n2_noICW_g0.00_LARGE", "sm(n=2)\ng=0 (L)"),
            ("smooth_n2_noICW_g0.25_LARGE", "sm(n=2)\ng=0.25 (L)"),
            ("smooth_n2_noICW_g0.50",       "sm(n=2)\ng=0.5"),
            ("smooth_n2_ICW0.3_g0.00",      "ICW=0.3\ng=0"),
            ("smooth_n2_ICW0.3_g0.25",      "ICW=0.3\ng=0.25"),
            ("smooth_n2_scErr008_g025",     "scErr=.08\ng=0.25"),
            ("smooth_n2_scErr015_g025",     "scErr=.15\ng=0.25"),
        ]
        avail = {r["scenario"] for r in syn}
        scen_specs = [(s, lbl) for s, lbl in scen_specs if s in avail]
        scens = [s for s, _ in scen_specs]
        s_lbls = [lbl for _, lbl in scen_specs]
        if scens:
            fig, ax = plt.subplots(1, 2, figsize=(12.2, 4.4))
            x = np.arange(len(scens))
            w = 0.25
            for j, (est_key, lbl, clr) in enumerate([("mv_b", "M2 multivar", "#1f77b4"),
                                                      ("mcintyre_b", "M1 fixed 2πρ_i/V (RE)", "#d62728"),
                                                      ("mv_aT_b", "M4 (+α_T)", "#2ca02c")]):
                ys = [next(r[est_key] for r in syn if r["scenario"] == s and r["fitter"] == "log_k1_sh") for s in scens]
                es = [next(1.96 * r[est_key.replace("_b", "_se")] for r in syn if r["scenario"] == s and r["fitter"] == "log_k1_sh") for s in scens]
                ax[0].bar(x + (j - 1) * w, ys, width=w, yerr=es, capsize=2, label=lbl, color=clr, alpha=0.85)
            ax[0].axhline(0.25, color="k", ls=":", lw=1.2, label=r"$\gamma = 0.25$")
            ax[0].axhline(0.0, color="gray", lw=0.8)
            ax[0].axhline(results["model_ladder"]["M2_core_env"]["coefs"]["log_1m_sc"]["b"], color="#1f77b4", ls="--", lw=1.1)
            ax[0].axhline(mc8["pooled_b"], color="#d62728", ls="--", lw=1.1)
            ax[0].axhline(results["model_ladder"]["M4_plus_alphaT"]["coefs"]["log_1m_sc"]["b"], color="#2ca02c", ls="--", lw=1.1)
            ax[0].set_xticks(x); ax[0].set_xticklabels(s_lbls, fontsize=7.0)
            ax[0].set_ylim(-0.18, 0.58)
            ax[0].set_ylabel(r"Recovered $\hat\gamma$ (dashed = observed PSP)")
            ax[0].set_title(r"(a) Sharp-3PL calibration (incl. ICW & $\sigma_c$ EIV noise)")
            ax[0].legend(fontsize=7.2, loc="upper right")

            for j, (ft, lbl, clr) in enumerate([("log_k1_sh", "Sharp 3PL (M2)", "#1f77b4"),
                                                 ("log_k1_sm2", "Smooth 3PL n=2 (M2)", "#d62728"),
                                                 ("log_k1_sm4", "Smooth 3PL n=4 (M2)", "#ff7f0e"),
                                                 ("log_k1_sl23", "Slope=2.3 (M2)", "#2ca02c")]):
                w4 = 0.20
                ys, es = [], []
                for s in scens:
                    matches = [r for r in syn if r["scenario"] == s and r["fitter"] == ft]
                    if matches:
                        ys.append(matches[0]["mv_b"] - matches[0]["gamma_true"])
                        es.append(1.96 * matches[0]["mv_se"])
                    else:
                        ys.append(np.nan); es.append(0.0)
                ax[1].bar(x + (j - 1.5) * w4, ys, width=w4, yerr=es, capsize=2, label=lbl, color=clr, alpha=0.85)
            ax[1].axhline(0.0, color="k", lw=1.0)
            ax[1].set_xticks(x); ax[1].set_xticklabels(s_lbls, fontsize=7.0)
            ax[1].set_ylabel(r"Estimator bias $\hat\gamma - \gamma_{\rm true}$")
            ax[1].set_title("(b) Fitter bias across break shapes, ICWs & EIV dilution")
            ax[1].legend(fontsize=7.2, loc="lower left")
            fig.tight_layout(); fig.savefig(os.path.join(fig_dir, "fig4_synthetic_calibration.png")); plt.close(fig)

    # Fig 7: Fixed-(2*pi*rho_i/V_rel) 8-bin heterogeneity & conversion-factor trend diagnostic
    b8 = mc8["bins"]
    b8_ktot = results["mcintyre_binned_ktot_8"]["bins"]
    b8_wc = results["mcintyre_binned_within_conv_8"]["bins"]
    fig, ax = plt.subplots(1, 2, figsize=(11.8, 4.4))

    c_meds = np.array([b["c_med"] for b in b8], dtype=float)
    bs = np.array([b["b"] for b in b8], dtype=float)
    ses = np.array([b["se"] for b in b8], dtype=float)
    betas = np.array([b.get("beta_med", np.nan) for b in b8], dtype=float)

    y_lo_fig7 = min(-0.55, float(np.nanmin(bs - ses)) - 0.14)
    y_hi_fig7 = max(0.45, float(np.nanmax(bs + ses)) + 0.12)

    # Panel (a): 8 bin slopes vs median conversion factor, colored by median beta_i
    ax[0].axhspan(mc8["pooled_b"] - mc8["pooled_se"], mc8["pooled_b"] + mc8["pooled_se"],
                  color="#d62728", alpha=0.14, label=rf"DL RE pool: ${mc8['pooled_b']:+.3f}\pm{mc8['pooled_se']:.3f}$")
    ax[0].axhline(mc8["pooled_b"], color="#d62728", lw=1.4)
    ax[0].axhline(0.25, color="k", ls="--", lw=1.3, label=r"$\gamma = 1/4$")
    ax[0].axhline(0.0, color="gray", ls=":", lw=1.1)
    # WLS meta-regression line
    lc = np.log10(c_meds)
    ws = 1.0 / (ses ** 2)
    Xm = np.column_stack([np.ones(len(lc)), lc])
    bm = np.linalg.solve(Xm.T @ np.diag(ws) @ Xm, Xm.T @ np.diag(ws) @ bs)
    cg = np.geomspace(c_meds.min() * 0.9, c_meds.max() * 1.15, 60)
    ax[0].plot(cg, bm[0] + bm[1] * np.log10(cg), color="#1f77b4", ls="-.", lw=1.4,
               label=rf"WLS trend: ${mc8['meta_reg_slope']:+.2f}\pm{mc8['meta_reg_se']:.2f}$/dex")
    sc_pts = ax[0].scatter(c_meds, bs, c=np.log10(betas), cmap="viridis", s=55, zorder=5, edgecolors="k", lw=0.6)
    ax[0].errorbar(c_meds, bs, yerr=ses, fmt="none", ecolor="k", capsize=3, lw=1.1, zorder=4)
    for b_rec in b8:
        if b_rec["bin"] in (1, 3, 6):
            y_txt, va = b_rec["b"] - b_rec["se"] - 0.025, "top"
        else:
            y_txt, va = b_rec["b"] + b_rec["se"] + 0.025, "bottom"
        ax[0].annotate(rf"$\beta={b_rec['beta_med']:.2f}$",
                       (b_rec["c_med"], y_txt),
                       ha="center", va=va, fontsize=6.7, color="#333333")
    cbar = fig.colorbar(sc_pts, ax=ax[0], pad=0.02)
    cbar.set_label(r"$\log_{10}(\mathrm{median}\ \beta_i)$")
    ax[0].set_xscale("log")
    ax[0].set_ylim(y_lo_fig7, y_hi_fig7)
    ax[0].set_xlabel(r"Bin median $2\pi\rho_i / V_{\rm rel}$ [s]")
    ax[0].set_ylabel(r"Within-bin exponent $\hat\gamma_k \pm \mathrm{SE}_k$")
    ax[0].set_title(rf"(a) 8-bin heterogeneity ($Q={mc8['Q']:.1f}$, $\mathrm{{df}}=7$, $I^2={100*mc8['I2']:.0f}\%$)")
    ax[0].legend(fontsize=7.3, loc="lower right")

    # Panel (b): Decomposition across the 8 bins (raw vs +within-bin conv vs angle-free k_tot)
    idx_b = np.arange(len(b8))
    ax[1].errorbar(idx_b - 0.14, bs, yerr=ses, fmt="o-", color="#d62728", capsize=2.5, ms=5, lw=1.3,
                   label=rf"$k_{{\perp,1}}\rho_i$ raw (RE ${mc8['pooled_b']:+.3f}\pm{mc8['pooled_se']:.3f}$)")
    bs_wc = np.array([b["b"] for b in b8_wc], dtype=float)
    se_wc = np.array([b["se"] for b in b8_wc], dtype=float)
    mc_wc = results["mcintyre_binned_within_conv_8"]
    ax[1].errorbar(idx_b, bs_wc, yerr=se_wc, fmt="s--", color="#ff7f0e", capsize=2.5, ms=4.8, lw=1.2,
                   label=rf"$k_{{\perp,1}}\rho_i$ + within-bin conv (RE ${mc_wc['pooled_b']:+.3f}\pm{mc_wc['pooled_se']:.3f}$)")
    bs_kt = np.array([b["b"] for b in b8_ktot], dtype=float)
    se_kt = np.array([b["se"] for b in b8_ktot], dtype=float)
    mc_kt = results["mcintyre_binned_ktot_8"]
    ax[1].errorbar(idx_b + 0.14, bs_kt, yerr=se_kt, fmt="^-", color="#1f77b4", capsize=2.5, ms=5, lw=1.3,
                   label=r"$k_{{\rm tot},1}\rho_i$ no $\sin\theta_{BV}$ " + f"(RE ${mc_kt['pooled_b']:+.3f}\\pm{mc_kt['pooled_se']:.3f}$)")
    ax[1].axhline(0.25, color="k", ls="--", lw=1.3)
    ax[1].axhline(0.0, color="gray", ls=":", lw=1.1)
    ax[1].set_xticks(idx_b)
    ax[1].set_xticklabels([f"B{b['bin']}\n({b['c_med']:.2f}s)" for b in b8], fontsize=7.5)
    ax[1].set_ylim(y_lo_fig7, y_hi_fig7)
    ax[1].set_xlabel(r"Equal-count $2\pi\rho_i / V_{\rm rel}$ quantile bin (median)")
    ax[1].set_ylabel(r"Within-bin exponent $\hat\gamma_k \pm \mathrm{SE}_k$")
    ax[1].set_title(r"(b) Role of $\sin\theta_{BV}$ projection & bin-7 tail span")
    ax[1].legend(fontsize=7.2, loc="lower right")
    fig.tight_layout(); fig.savefig(os.path.join(fig_dir, "fig7_conv_bin_heterogeneity.png")); plt.close(fig)


if __name__ == "__main__":
    main()

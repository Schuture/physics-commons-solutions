#!/usr/bin/env python3
"""
analyze.py - Full statistical, bootstrap, and finite-size scaling (FSS) analysis
for PC-003243: shear-induced Gardner criticality vs spanning avalanches in
swap-equilibrated 2D polydisperse hard-disk glasses.

Usage:
    python3 analyze.py --runs work/PC-003243/runs --out work/PC-003243/analysis
"""
import argparse
import glob
import json
import os
import re
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit


def parse_header(path):
    with open(path) as f:
        line = f.readline().strip()
    meta = {}
    for tok in line.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                meta[k] = float(v)
                if "." not in v and "e" not in v.lower():
                    meta[k] = int(v)
            except ValueError:
                meta[k] = v
    return meta


def load_campaign(runs_dir, camp_prefix):
    """Load and merge all seed batches for each N belonging to camp_prefix."""
    pat = os.path.join(runs_dir, f"{camp_prefix}_N*_s*.sum")
    files = sorted(glob.glob(pat))
    by_N = {}
    for f in files:
        m = re.search(rf"{re.escape(camp_prefix)}_N(\d+)_s(\d+)\.sum$", os.path.basename(f))
        if not m:
            continue
        N = int(m.group(1))
        by_N.setdefault(N, []).append(f)

    merged = {}
    for N in sorted(by_N.keys()):
        sfiles = by_N[N]
        sum_dfs, samp_dfs, pair_dfs, corr_dfs, chist_dfs = [], [], [], [], []
        metas = []
        s_offset = 0
        for sf in sfiles:
            meta = parse_header(sf)
            metas.append(meta)
            pfx = sf[:-4]
            df = pd.read_csv(sf, sep=r"\s+", comment="#")
            df["_ns"] = meta["n_samples"]
            df["_nc"] = meta["n_clones"]
            df["_np"] = meta["n_samples"] * meta["n_clones"] * (meta["n_clones"] - 1) // 2
            sum_dfs.append(df)

            if os.path.exists(pfx + ".samp"):
                ds = pd.read_csv(pfx + ".samp", sep=r"\s+")
                ds["sample"] = ds["sample"] + s_offset
                samp_dfs.append(ds)
            if os.path.exists(pfx + ".pairs"):
                dp = pd.read_csv(pfx + ".pairs", sep=r"\s+")
                dp["sample"] = dp["sample"] + s_offset
                pair_dfs.append(dp)
            if os.path.exists(pfx + ".corr"):
                corr_dfs.append(pd.read_csv(pfx + ".corr", sep=r"\s+"))
            if os.path.exists(pfx + ".chist"):
                chist_dfs.append(pd.read_csv(pfx + ".chist", sep=r"\s+"))
            s_offset += meta["n_samples"]

        # Weighted average of summary columns (recompute exact pooled pair stats from .pairs if available!)
        weights = np.array([d["_ns"].iloc[0] for d in sum_dfs], dtype=float)
        weights /= weights.sum()
        base = sum_dfs[0].copy()
        num_cols = [c for c in base.columns if c not in ("ig", "gamma", "_ns", "_nc", "_np")]
        for c in num_cols:
            base[c] = sum(w * d[c].values for w, d in zip(weights, sum_dfs))
        base.drop(columns=["_ns", "_nc", "_np"], inplace=True)

        samp_all = pd.concat(samp_dfs, ignore_index=True) if samp_dfs else None
        pair_all = pd.concat(pair_dfs, ignore_index=True) if pair_dfs else None
        corr_all = None
        if corr_dfs:
            c0 = corr_dfs[0].copy()
            for col in ("C_ab", "C_na"):
                c0[col] = sum(w * d[col].values for w, d in zip(weights, corr_dfs))
            corr_all = c0
        chist_all = None
        if chist_dfs:
            ch = pd.concat(chist_dfs, ignore_index=True)
            chist_all = ch.groupby(["ig", "gamma", "bin", "s_lo", "s_hi"], as_index=False)[["count_010", "count_015"]].sum()

        # Recompute exact C0(ig) from summary chi_ab & pooled pair variance so bootstrap preserves exact normalization
        meta_m = dict(metas[0])
        meta_m["n_samples"] = s_offset
        meta_m["n_files"] = len(sfiles)
        meta_m["eq_Z"] = float(np.average([m["eq_Z"] for m in metas], weights=weights))
        meta_m["eq_psi6"] = float(np.average([m["eq_psi6"] for m in metas], weights=weights))
        meta_m["eq_bond_kept"] = float(np.average([m["eq_bond_kept"] for m in metas], weights=weights))
        meta_m["eq_Csig"] = float(np.average([m["eq_Csig"] for m in metas], weights=weights))
        meta_m["eq_MSD"] = float(np.average([m["eq_MSD"] for m in metas], weights=weights))
        meta_m["elapsed_s"] = float(sum(m["elapsed_s"] for m in metas))

        # Exact pooled chi_ab, chi_tilde, chi_bar, skew, binder from pair_all
        if pair_all is not None:
            for ig in base["ig"].values:
                sub = pair_all[pair_all["ig"] == ig]
                if len(sub) == 0:
                    continue
                row_idx = base.index[base["ig"] == ig][0]
                old_chi = base.loc[row_idx, "chi_ab"]
                old_chi_ta = base.loc[row_idx, "chi_ab_ta"]
                for col_p, col_chi, col_ct, col_cb, col_sk, col_bi, col_m in [
                    ("Dab", "chi_ab", "chi_tilde", "chi_bar", "skew_ab", "binder_ab", "Delta_ab"),
                    ("Dab_ta", "chi_ab_ta", "chi_tilde_ta", "chi_bar_ta", "skew_ab_ta", "binder_ab_ta", "Delta_ab_ta"),
                ]:
                    vals = sub[col_p].values
                    smean = sub.groupby("sample")[col_p].mean().values
                    mu = vals.mean()
                    v2 = np.mean((vals - mu) ** 2)
                    v3 = np.mean((vals - mu) ** 3)
                    v4 = np.mean((vals - mu) ** 4)
                    vs = np.mean((smean - mu) ** 2)
                    vw = v2 - vs
                    # Infer C0 from first batch weighted average ratio: N * v2_ref / chi_ref
                    if len(sum_dfs) == 1:
                        # Exact already in summary
                        base.loc[row_idx, col_m] = mu
                        continue
                    c0_est = np.mean([
                        N * np.mean((pd_df.loc[pd_df["ig"] == ig, col_p].values - pd_df.loc[pd_df["ig"] == ig, col_p].mean()) ** 2) / max(sd.loc[sd["ig"] == ig, col_chi].values[0], 1e-12)
                        for pd_df, sd in zip(pair_dfs, sum_dfs)
                        if len(pd_df.loc[pd_df["ig"] == ig]) > 0 and sd.loc[sd["ig"] == ig, col_chi].values[0] > 1e-12
                    ])
                    if c0_est > 1e-30:
                        base.loc[row_idx, col_chi] = N * v2 / c0_est
                        base.loc[row_idx, col_ct] = N * vw / c0_est
                        base.loc[row_idx, col_cb] = N * vs / c0_est
                    base.loc[row_idx, col_m] = mu
                    base.loc[row_idx, col_sk] = v3 / (v2 ** 1.5) if v2 > 1e-30 else 0.0
                    base.loc[row_idx, col_bi] = 0.5 * (3.0 - v4 / (v2 ** 2)) if v2 > 1e-30 else 0.0
                if col_p == "Dab":
                    base.loc[row_idx, "chi_raw_rel"] = N * np.var(sub["Dab"].values) / (max(sub["Dab"].mean(), 1e-30) ** 2)

        merged[N] = {
            "meta": meta_m,
            "sum": base,
            "samp": samp_all,
            "pairs": pair_all,
            "corr": corr_all,
            "chist": chist_all,
        }
    return merged


def first_crossing(g, y, thr):
    for i in range(len(y) - 1):
        if y[i] < thr <= y[i + 1]:
            frac = (thr - y[i]) / max(y[i + 1] - y[i], 1e-30)
            return float(g[i] + frac * (g[i + 1] - g[i]))
    if len(y) > 0 and y[0] >= thr:
        return float(g[0])
    return np.nan


def parabolic_peak(g, y):
    idx = int(np.argmax(y))
    if 0 < idx < len(y) - 1:
        y0, y1, y2 = y[idx - 1], y[idx], y[idx + 1]
        denom = (y0 - 2 * y1 + y2)
        if denom < -1e-18:
            dg = g[idx] - g[idx - 1]
            shift = 0.5 * (y0 - y2) / denom
            shift = max(-0.5, min(0.5, shift))
            gp = float(g[idx] + shift * dg)
            yp = float(y1 - 0.125 * (y0 - y2) ** 2 / denom)
            return gp, yp
    return float(g[idx]), float(y[idx])


def peak_fwhm(g, y):
    gp, yp = parabolic_peak(g, y)
    base = np.min(y[:3]) if len(y) >= 3 else y[0]
    half = base + 0.5 * (yp - base)
    left = np.nan
    for i in range(len(y) - 1):
        if g[i + 1] <= gp + 1e-9 and y[i] <= half <= y[i + 1]:
            left = g[i] + (half - y[i]) / max(y[i + 1] - y[i], 1e-30) * (g[i + 1] - g[i])
            break
    right = np.nan
    for i in range(len(y) - 1):
        if g[i] >= gp - 1e-9 and y[i] >= half >= y[i + 1]:
            right = g[i] + (y[i] - half) / max(y[i] - y[i + 1], 1e-30) * (g[i + 1] - g[i])
            break
    if np.isfinite(left) and np.isfinite(right):
        return float(right - left)
    return np.nan


def bootstrap_metrics(data, N, n_boot=1000, seed=42):
    """Sample-level bootstrap across independent parent samples."""
    rng = np.random.default_rng(seed)
    df = data["sum"]
    g = df["gamma"].values
    ns = int(data["meta"]["n_samples"])
    L = float(data["meta"]["L_approx"])

    # Point estimates
    stress = df["stress"].values
    ratio = df["Delta_ab"].values / np.maximum(df["Delta_intra"].values, 1e-30)
    chi = df["chi_ab"].values
    chi_t = df["chi_tilde"].values
    chi_b = df["chi_bar"].values
    chi_rel = df["chi_raw_rel"].values
    skew = df["skew_ab"].values

    gY, sY = parabolic_peak(g, stress)
    gG_split125 = first_crossing(g, ratio, 1.25)
    gG_split150 = first_crossing(g, ratio, 1.50)
    gG_chi, chi_max = parabolic_peak(g, chi)
    gG_chit, chit_max = parabolic_peak(g, chi_t)
    gG_skew, skew_max = parabolic_peak(g, skew)
    chib_max = float(np.max(chi_b))
    gG_chib, _ = parabolic_peak(g, chi_b)
    chi_rel_max = float(np.max(chi_rel))
    chi_fwhm = peak_fwhm(g, chi)
    gG_chi6 = first_crossing(g, chi, 6.0)

    # Avalanche onset strains
    g_aval_span010 = first_crossing(g, df["pspan_010"].values, 0.10)
    g_aval_span006 = first_crossing(g, df["pspan_006"].values, 0.10)
    g_aval_span015 = first_crossing(g, df["pspan_015"].values, 0.10)
    g_aval_span_ad = first_crossing(g, df["pspan_ad"].values, 0.10)
    g_aval_lmax010 = first_crossing(g, df["lmax_010"].values / L, 0.40)
    g_ab_span010 = first_crossing(g, df["ab_pspan_010"].values, 0.10)
    g_ab_span015 = first_crossing(g, df["ab_pspan_015"].values, 0.10)

    # Peak avalanche metrics across pre-yield / yield / full range
    smax010_max = float(np.max(df["smax_010"].values))
    smax006_max = float(np.max(df["smax_006"].values))
    smax015_max = float(np.max(df["smax_015"].values))
    smax_ad_max = float(np.max(df["smax_ad"].values))
    pspan010_max = float(np.max(df["pspan_010"].values))
    lmax010_overL_max = float(np.max(df["lmax_010"].values) / L)
    rg010_max = float(np.max(df["rg_010"].values))
    Sq_ab_max = float(np.max(df["Sq_ab_y1"].values))
    Sq_na_max = float(np.max(df["Sq_na_y1"].values))

    # Mean psi6 across entire shear trajectory
    psi6_mean = float(np.mean(df["psi6"].values))
    fc90_mean = float(np.mean(df["fcryst90"].values))

    out = {
        "N": N, "L": L, "n_samples": ns, "n_clones": int(data["meta"]["n_clones"]),
        "eq_Z": data["meta"]["eq_Z"], "eq_psi6": data["meta"]["eq_psi6"],
        "eq_bond_kept": data["meta"]["eq_bond_kept"], "eq_Csig": data["meta"]["eq_Csig"],
        "eq_MSD": data["meta"]["eq_MSD"],
        "psi6_mean": psi6_mean, "fc90_mean": fc90_mean,
        "Z0": float(df["Z"].iloc[0]), "Z_end": float(df["Z"].iloc[-1]),
        "gamma_Y": gY, "stress_Y": sY,
        "gamma_G_split125": gG_split125, "gamma_G_split150": gG_split150,
        "gamma_G_chi": gG_chi, "gamma_G_chit": gG_chit, "gamma_G_chib": gG_chib,
        "gamma_G_skew": gG_skew, "gamma_G_chi6": gG_chi6,
        "chi_max": chi_max, "chit_max": chit_max, "chib_max": chib_max,
        "chi_rel_max": chi_rel_max, "skew_max": skew_max, "chi_fwhm": chi_fwhm,
        "chi_0": float(chi[0]), "chit_0": float(chi_t[0]),
        "gamma_aval_span006": g_aval_span006, "gamma_aval_span010": g_aval_span010,
        "gamma_aval_span015": g_aval_span015, "gamma_aval_span_ad": g_aval_span_ad,
        "gamma_aval_lmax010": g_aval_lmax010,
        "gamma_ab_span010": g_ab_span010, "gamma_ab_span015": g_ab_span015,
        "smax006_max": smax006_max, "smax010_max": smax010_max,
        "smax015_max": smax015_max, "smax_ad_max": smax_ad_max,
        "pspan010_max": pspan010_max, "lmax010_overL_max": lmax010_overL_max,
        "rg010_max": rg010_max, "Sq_ab_max": Sq_ab_max, "Sq_na_max": Sq_na_max,
    }

    # Evaluate bootstrap SEs from per-sample and per-pair tables
    ds = data["samp"]
    dp = data["pairs"]
    if ds is not None and dp is not None and ns >= 3:
        sample_ids = sorted(ds["sample"].unique())
        igs = sorted(df["ig"].values)
        n_ig = len(igs)
        # Pre-index arrays for fast bootstrap
        S_stress = np.zeros((ns, n_ig))
        S_dintra = np.zeros((ns, n_ig))
        S_dab = np.zeros((ns, n_ig))
        S_pspan010 = np.zeros((ns, n_ig))
        S_smax010 = np.zeros((ns, n_ig))
        S_abspan = np.zeros((ns, n_ig))
        S_chi_a = np.zeros((ns, n_ig))
        pair_vals = []
        for j, ig in enumerate(igs):
            sub_s = ds[ds["ig"] == ig].sort_values("sample")
            S_stress[:, j] = sub_s["stress"].values
            S_dintra[:, j] = sub_s["Delta_intra"].values
            S_dab[:, j] = sub_s["Delta_ab"].values
            S_pspan010[:, j] = sub_s["span010"].values
            S_smax010[:, j] = sub_s["smax010"].values
            S_abspan[:, j] = sub_s["ab_span010"].values
            S_chi_a[:, j] = sub_s["chi_alpha"].values
            sub_p = dp[dp["ig"] == ig]
            by_s = [sub_p[sub_p["sample"] == sid]["Dab"].values for sid in sample_ids]
            pair_vals.append(by_s)

        # Estimate C0(ig) from point chi_ab so bootstrapped chi_ab keeps exact single-particle normalization
        c0_vec = np.zeros(n_ig)
        for j in range(n_ig):
            allp = np.concatenate(pair_vals[j])
            v2_0 = np.var(allp)
            if chi[j] > 1e-12:
                c0_vec[j] = N * v2_0 / chi[j]
            else:
                c0_vec[j] = 1e-30

        b_gY, b_gG125, b_gGchi, b_chimax, b_chitmax, b_chibmax, b_skewmax = [], [], [], [], [], [], []
        b_gaval, b_gabspan, b_gGchit = [], [], []
        for _ in range(n_boot):
            idx = rng.integers(0, ns, size=ns)
            ms = S_stress[idx].mean(axis=0)
            mr = S_dab[idx].mean(axis=0) / np.maximum(S_dintra[idx].mean(axis=0), 1e-30)
            mp = S_pspan010[idx].mean(axis=0)
            mab = S_abspan[idx].mean(axis=0)

            chi_v = np.zeros(n_ig)
            chit_v = np.zeros(n_ig)
            chib_v = np.zeros(n_ig)
            sk_v = np.zeros(n_ig)
            for j in range(n_ig):
                p_b = [pair_vals[j][k] for k in idx]
                allp = np.concatenate(p_b)
                sm = np.array([x.mean() for x in p_b])
                mu = allp.mean()
                v2 = np.mean((allp - mu) ** 2)
                v3 = np.mean((allp - mu) ** 3)
                vs = np.mean((sm - mu) ** 2)
                chi_v[j] = N * v2 / c0_vec[j] if c0_vec[j] > 1e-29 else 0.0
                chit_v[j] = N * max(v2 - vs, 0.0) / c0_vec[j] if c0_vec[j] > 1e-29 else 0.0
                chib_v[j] = N * vs / c0_vec[j] if c0_vec[j] > 1e-29 else 0.0
                sk_v[j] = v3 / (v2 ** 1.5) if v2 > 1e-30 else 0.0

            b_gY.append(parabolic_peak(g, ms)[0])
            b_gG125.append(first_crossing(g, mr, 1.25))
            gp, cp = parabolic_peak(g, chi_v)
            b_gGchi.append(gp); b_chimax.append(cp)
            gpt, cpt = parabolic_peak(g, chit_v)
            b_gGchit.append(gpt); b_chitmax.append(cpt)
            b_chibmax.append(np.max(chib_v))
            b_skewmax.append(np.max(sk_v))
            b_gaval.append(first_crossing(g, mp, 0.10))
            b_gabspan.append(first_crossing(g, mab, 0.10))

        def se(arr):
            a = np.array(arr, dtype=float)
            a = a[np.isfinite(a)]
            return float(np.std(a, ddof=1)) if len(a) >= 5 else np.nan

        out["gamma_Y_se"] = se(b_gY)
        out["gamma_G_split125_se"] = se(b_gG125)
        out["gamma_G_chi_se"] = se(b_gGchi)
        out["gamma_G_chit_se"] = se(b_gGchit)
        out["chi_max_se"] = se(b_chimax)
        out["chit_max_se"] = se(b_chitmax)
        out["chib_max_se"] = se(b_chibmax)
        out["skew_max_se"] = se(b_skewmax)
        out["gamma_aval_span010_se"] = se(b_gaval)
        out["gamma_ab_span010_se"] = se(b_gabspan)

    # Fit real-space correlation length xi_ab and xi_na from C(r) at selected ig
    corr = data["corr"]
    if corr is not None:
        xi_ab_list, xi_na_list = [], []
        for ig, sub in corr.groupby("ig"):
            for col, lst in [("C_ab", xi_ab_list), ("C_na", xi_na_list)]:
                r = sub["r"].values
                c = sub[col].values
                mask = (r >= 1.0) & (c > 0.02)
                if mask.sum() >= 3:
                    # Simple exponential fit on log(c)
                    sl, ic = np.polyfit(r[mask], np.log(c[mask]), 1)
                    if sl < -1e-4:
                        lst.append((float(sub["gamma"].iloc[0]), float(-1.0 / sl)))
        out["xi_ab_max"] = max([v for _, v in xi_ab_list], default=np.nan)
        out["xi_na_max"] = max([v for _, v in xi_na_list], default=np.nan)
    return out


def fss_compare_models(N_arr, y_arr, se_arr, N_holdout=None):
    """Compare power-law divergence y = A * N^alpha vs saturating crossover y = y_inf * (1 - exp(-sqrt(N)/L0)).
    Fit on N < N_holdout (if provided), evaluate out-of-sample error on N_holdout!"""
    N_arr = np.asarray(N_arr, dtype=float)
    y_arr = np.asarray(y_arr, dtype=float)
    se_arr = np.where(np.isfinite(se_arr) & (se_arr > 0), se_arr, np.maximum(0.1 * y_arr, 1e-3))
    if N_holdout is not None and N_holdout in N_arr:
        mask = N_arr < N_holdout
        hm = N_arr == N_holdout
    else:
        mask = np.ones(len(N_arr), dtype=bool)
        hm = np.zeros(len(N_arr), dtype=bool)
    Nf, yf, sf = N_arr[mask], y_arr[mask], se_arr[mask]
    res = {}
    if len(Nf) < 3:
        return res

    # Model 1: Power-law divergence A * N^alpha
    try:
        p1, cov1 = curve_fit(lambda x, A, a: A * (x ** a), Nf, yf, p0=[1.0, 0.3], sigma=sf, absolute_sigma=True, maxfev=10000)
        pred1 = p1[0] * (Nf ** p1[1])
        chi2_1 = float(np.sum(((yf - pred1) / sf) ** 2))
        aic1 = chi2_1 + 4.0
        hold1 = float((y_arr[hm][0] - p1[0] * (N_holdout ** p1[1])) / se_arr[hm][0]) if hm.any() else np.nan
        res["powerlaw"] = {
            "A": float(p1[0]), "alpha": float(p1[1]), "alpha_se": float(np.sqrt(cov1[1, 1])),
            "chi2": chi2_1, "dof": int(len(Nf) - 2), "aic": aic1,
            "holdout_pred": float(p1[0] * (N_holdout ** p1[1])) if hm.any() else np.nan,
            "holdout_z": hold1,
        }
    except Exception as e:
        res["powerlaw"] = {"error": str(e)}

    # Model 2: Saturating crossover y_inf * (1 - exp(-sqrt(N) / L0))
    try:
        p2, cov2 = curve_fit(lambda x, yi, l0: yi * (1.0 - np.exp(-np.sqrt(x) / l0)),
                             Nf, yf, p0=[np.max(yf) * 1.2, 8.0], sigma=sf, absolute_sigma=True,
                             bounds=([0.0, 0.5], [1e6, 500.0]), maxfev=10000)
        pred2 = p2[0] * (1.0 - np.exp(-np.sqrt(Nf) / p2[1]))
        chi2_2 = float(np.sum(((yf - pred2) / sf) ** 2))
        aic2 = chi2_2 + 4.0
        hp2 = float(p2[0] * (1.0 - np.exp(-np.sqrt(N_holdout) / p2[1]))) if hm.any() else np.nan
        hold2 = float((y_arr[hm][0] - hp2) / se_arr[hm][0]) if hm.any() else np.nan
        res["saturating"] = {
            "y_inf": float(p2[0]), "y_inf_se": float(np.sqrt(cov2[0, 0])),
            "L0": float(p2[1]), "L0_se": float(np.sqrt(cov2[1, 1])),
            "chi2": chi2_2, "dof": int(len(Nf) - 2), "aic": aic2,
            "holdout_pred": hp2, "holdout_z": hold2,
        }
    except Exception as e:
        res["saturating"] = {"error": str(e)}

    # Model 3: Constant (no N dependence)
    yc = float(np.sum(yf / sf**2) / np.sum(1.0 / sf**2))
    chi2_3 = float(np.sum(((yf - yc) / sf) ** 2))
    hold3 = float((y_arr[hm][0] - yc) / se_arr[hm][0]) if hm.any() else np.nan
    res["constant"] = {"y0": yc, "chi2": chi2_3, "dof": int(len(Nf) - 1), "aic": chi2_3 + 2.0, "holdout_z": hold3}
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default="work/PC-003243/runs")
    ap.add_argument("--out", default="work/PC-003243/analysis")
    ap.add_argument("--camps", default="A_0820_0820,B_0820_0835,C_0805_0818")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    summary_json = {}
    for camp in args.camps.split(","):
        camp = camp.strip()
        merged = load_campaign(args.runs, camp)
        if not merged:
            print(f"[SKIP] No runs found for {camp}")
            continue
        rows = []
        for N, data in sorted(merged.items()):
            rows.append(bootstrap_metrics(data, N, n_boot=1000, seed=42 + N))
        df_m = pd.DataFrame(rows)
        df_m.to_csv(os.path.join(args.out, f"{camp}_fss.csv"), index=False)
        print(f"\n=== {camp} FSS SUMMARY ===")
        cols = ["N", "L", "n_samples", "psi6_mean", "gamma_Y", "gamma_G_split125",
                "gamma_G_chi", "chi_max", "chit_max", "chib_max", "skew_max",
                "gamma_aval_span010", "gamma_ab_span010", "smax010_max", "pspan010_max", "lmax010_overL_max"]
        print(df_m[[c for c in cols if c in df_m.columns]].to_string(index=False))

        N_hold = int(df_m["N"].max()) if len(df_m) >= 5 else None
        fits = {}
        for col, se_col in [("chi_max", "chi_max_se"), ("chit_max", "chit_max_se"),
                            ("chib_max", "chib_max_se"), ("smax010_max", "none"),
                            ("smax006_max", "none"), ("gamma_Y", "gamma_Y_se"),
                            ("gamma_G_split125", "gamma_G_split125_se"),
                            ("gamma_G_chi", "gamma_G_chi_se"),
                            ("gamma_aval_span010", "gamma_aval_span010_se")]:
            se_v = df_m[se_col].values if se_col in df_m.columns else np.full(len(df_m), np.nan)
            fits[col] = fss_compare_models(df_m["N"].values, df_m[col].values, se_v, N_holdout=N_hold)
        summary_json[camp] = {"holdout_N": N_hold, "table": df_m.to_dict(orient="records"), "fits": fits}
        print(f"-- {camp} FSS MODEL COMPARISON (holdout N={N_hold}) --")
        for obs in ("chi_max", "chit_max", "chib_max", "smax010_max"):
            f = fits.get(obs, {})
            if "powerlaw" in f and "alpha" in f["powerlaw"]:
                pw = f["powerlaw"]; st = f.get("saturating", {})
                print(f"  {obs:12s}: powerlaw alpha={pw['alpha']:.3f}+/-{pw['alpha_se']:.3f} chi2/dof={pw['chi2']:.2f}/{pw['dof']} aic={pw['aic']:.2f} hold_z={pw['holdout_z']:.2f}"
                      + (f" | sat y_inf={st['y_inf']:.2f} L0={st['L0']:.1f} chi2/dof={st['chi2']:.2f}/{st['dof']} aic={st['aic']:.2f} hold_z={st['holdout_z']:.2f}" if "y_inf" in st else ""))

    with open(os.path.join(args.out, "summary.json"), "w") as f:
        json.dump(summary_json, f, indent=2)
    print(f"\nSaved analysis to {args.out}/summary.json")


if __name__ == "__main__":
    main()

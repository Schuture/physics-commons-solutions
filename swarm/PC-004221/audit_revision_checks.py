#!/usr/bin/env python3
"""
Standalone reproducible audit script for PC-004221 revision checks.
Reads the stream catalogues and analysis JSONs in the same directory and writes
revision_checks.json, covering:
  1. Stream-level stability stratification (all, unstable <0.75, high-stab >=0.75,
     strict >=0.90, and threshold sweep) for Solar Orbiter and ACE 2022-2023.
  2. Speed (v_R) and heliocentric-distance (r_AU) confounding audit on independent
     SASW streams: selection correlations with ballistic transit time, unstable-stream
     four-quadrant anatomy, partial Spearman correlations, linear & nonlinear HC3
     log-OLS, 27.3-day time-bin fixed effects, bin-weighted log-OLS, leave-one-epoch-out
     (LOEO) jackknife, formal (is_ar * stability) interaction, continuous frac_ar30
     regression across all 207 streams, 10,000-draw residual permutation tests,
     caliper-penalized 1-to-1 matched pairs, merged multi-day passages (<=24h & <=48h),
     propensity-score overlap weighting balancing (v_R, r_AU, sigma_c, t_days) with
     Benjamini-Hochberg FDR q-values, nested temporal wild cluster bootstrap
     (<=24h, <=48h passages & 27.3-day epochs), exact dual-LP quantile regression
     (Q25, Q50, Q75), Cinelli-Hazlett (2020) omitted-variable-bias sensitivity,
     oxygen-free (Fe/C, Mg/C, Si/C) & radial-flat Mg/Si FIP-ordering tests,
     HCS/squashing-factor confounder checks, stream-level |B0_raw| / |B0_spec|
     cutoff sweep, and radial / sub-epoch subgroup checks.
  3. Photospheric (Asplund et al. 2021) and apples-to-apples FSW_CH-normalized
     low-FIP ratio audit (Fe/O, Mg/O, Si/O) across SolO SWA-HIS v04 wind classes.
  4. Post-2011 ACE SWICS sw2_h3 Fe/O calibration-offset audit relative to FSW,
     SSW, photospheric values, pre-anomaly 2009 swi_h2, and direct 1-to-1
     Carrington-aligned SolO-ACE 2022-23 stream pairs, plus 2009 Polar_CH
     stream-level counts, speed-controlled checks, and zero-count Wilson bounds.
"""
import json
import os
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import linear_sum_assignment, linprog, minimize

HERE = os.path.dirname(os.path.abspath(__file__))

# Asplund et al. (2021, A&A 653, A141) photospheric ratios (Section 3.1)
PHOT_FE_O = 10.0 ** (7.46 - 8.69)  # 0.058884
PHOT_MG_O = 10.0 ** (7.55 - 8.69)  # 0.072444
PHOT_SI_O = 10.0 ** (7.51 - 8.69)  # 0.066069

AU_KM = 1.495978707e8
RS_KM = 6.957e5
OMEGA_CARR_DEG_DAY = 360.0 / 25.38  # sidereal Carrington rotation rate


def bh_fdr(pvals):
    """Benjamini-Hochberg false discovery rate adjusted q-values."""
    p = np.asarray(pvals, dtype=np.float64)
    m = len(p)
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * m / (np.arange(m, dtype=np.float64) + 1.0)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(m, dtype=np.float64)
    out[order] = q
    return out


def overlap_weighting_audit(sub, cov_cols, metrics, n_boot=1000, seed=20261231):
    """Propensity-score overlap weighting (Li, Morgan & Zaslavsky 2018) balancing
    cov_cols simultaneously without discarding streams, with full-refit bootstrap."""
    need = ["is_ar"] + list(cov_cols) + list(metrics)
    ok = sub[need].notna().all(axis=1)
    for m in metrics:
        ok &= sub[m] > 0
    s = sub[ok].reset_index(drop=True)
    n = len(s)
    T = s["is_ar"].values.astype(np.float64)
    Z_raw = s[list(cov_cols)].values.astype(np.float64)
    Z_std = (Z_raw - Z_raw.mean(axis=0)) / np.maximum(Z_raw.std(axis=0), 1e-12)
    X = np.column_stack([np.ones(n), Z_std])

    def fit_logit(X_mat, t_vec):
        def nll(b):
            eta = np.clip(X_mat @ b, -30.0, 30.0)
            return float(np.sum(np.logaddexp(0.0, eta) - t_vec * eta) + 1e-6 * np.sum(b[1:] ** 2))

        def grad(b):
            eta = np.clip(X_mat @ b, -30.0, 30.0)
            p = 1.0 / (1.0 + np.exp(-eta))
            g = X_mat.T @ (p - t_vec)
            g[1:] += 2e-6 * b[1:]
            return g

        res = minimize(nll, np.zeros(X_mat.shape[1]), jac=grad, method="BFGS")
        eta = np.clip(X_mat @ res.x, -30.0, 30.0)
        return 1.0 / (1.0 + np.exp(-eta))

    e = fit_logit(X, T)
    w = np.where(T == 1.0, 1.0 - e, e)
    balance = {}
    for j, col in enumerate(cov_cols):
        v1, v0 = Z_raw[T == 1.0, j], Z_raw[T == 0.0, j]
        sd_p = float(np.sqrt(0.5 * (np.var(v1, ddof=1) + np.var(v0, ddof=1))))
        w1, w0 = w[T == 1.0], w[T == 0.0]
        m1_post = float(np.sum(w1 * v1) / np.sum(w1))
        m0_post = float(np.sum(w0 * v0) / np.sum(w0))
        balance[col] = {
            "mean_ar_pre": float(np.mean(v1)),
            "mean_ch_pre": float(np.mean(v0)),
            "smd_pre": float((np.mean(v1) - np.mean(v0)) / max(sd_p, 1e-12)),
            "mean_ar_post": m1_post,
            "mean_ch_post": m0_post,
            "smd_post": float((m1_post - m0_post) / max(sd_p, 1e-12)),
        }

    Y = np.column_stack([np.log(s[m].values.astype(np.float64)) for m in metrics])
    w1_norm = (w * T) / np.sum(w * T)
    w0_norm = (w * (1.0 - T)) / np.sum(w * (1.0 - T))
    diff_pt = (w1_norm @ Y) - (w0_norm @ Y)

    rng = np.random.default_rng(seed)
    boot_diffs = np.empty((n_boot, len(metrics)), dtype=np.float64)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        Tb = T[idx]
        if Tb.sum() < 5 or (1.0 - Tb).sum() < 5:
            boot_diffs[b] = diff_pt
            continue
        eb = fit_logit(X[idx], Tb)
        wb = np.where(Tb == 1.0, 1.0 - eb, eb)
        w1b = (wb * Tb) / np.sum(wb * Tb)
        w0b = (wb * (1.0 - Tb)) / np.sum(wb * (1.0 - Tb))
        boot_diffs[b] = (w1b @ Y[idx]) - (w0b @ Y[idx])

    p_norms = []
    for j in range(len(metrics)):
        se = float(np.std(boot_diffs[:, j], ddof=1))
        p_norms.append(float(2.0 * stats.norm.sf(abs(diff_pt[j] / max(se, 1e-12)))))
    q_bhs = bh_fdr(p_norms)

    out_m = {}
    for j, m in enumerate(metrics):
        bd = boot_diffs[:, j]
        ci = np.exp(np.percentile(bd, [2.5, 97.5]))
        p_emp = float(min(1.0, 2.0 * (min(np.sum(bd <= 0.0), np.sum(bd >= 0.0)) + 1.0) / (n_boot + 1.0)))
        out_m[m] = {
            "adj_ratio": float(np.exp(diff_pt[j])),
            "adj_ratio_ci95": [float(ci[0]), float(ci[1])],
            "se_log_boot": float(np.std(bd, ddof=1)),
            "p_norm_boot": float(p_norms[j]),
            "p_emp_boot": p_emp,
            "q_bh_fdr": float(q_bhs[j]),
        }
    return {
        "n_total": int(n),
        "n_ar": int(np.sum(T == 1.0)),
        "n_ch": int(np.sum(T == 0.0)),
        "covariates": list(cov_cols),
        "n_boot": int(n_boot),
        "balance": balance,
        "metrics": out_m,
    }


def carrington_aligned_solo_ace_pairs(st_solo_all, st_ace_all, max_dt_days=1.5, max_dlon_deg=15.0, max_dlat_deg=90.0, r_min=0.0):
    """Unique 1-to-1 caliper-penalized matching of polarity-matched SolO and ACE
    streams by ballistic source-surface launch time, Carrington longitude, and polarity."""
    def prep(df):
        d = df[df["n_pol_matched_bins"] > 0].copy().reset_index(drop=True)
        t0 = pd.to_datetime(d["start_utc"])
        t1 = pd.to_datetime(d["end_utc"])
        tmid = t0 + (t1 - t0) / 2
        dt_day = (d["r_au"].values.astype(float) * AU_KM - 2.5 * RS_KM) / (d["vr"].values.astype(float) * 86400.0)
        d["t_launch_days"] = (tmid - pd.Timestamp("2022-01-01")).dt.total_seconds().values / 86400.0 - dt_day
        d["lon_ss_deg"] = (d["sc_lon_deg"].values.astype(float) + OMEGA_CARR_DEG_DAY * dt_day) % 360.0
        return d

    s = prep(st_solo_all)
    s = s[s["r_au"] >= r_min].reset_index(drop=True)
    a = prep(st_ace_all)
    dt = np.abs(s["t_launch_days"].values[:, None] - a["t_launch_days"].values[None, :])
    dlon = np.abs((s["lon_ss_deg"].values[:, None] - a["lon_ss_deg"].values[None, :] + 180.0) % 360.0 - 180.0)
    dlat = np.abs(s["sc_lat_deg"].values[:, None] - a["sc_lat_deg"].values[None, :])
    same_pol = s["pol_parker"].values[:, None] == a["pol_parker"].values[None, :]
    infeas = (dt > max_dt_days) | (dlon > max_dlon_deg) | (dlat > max_dlat_deg) | (~same_pol)
    cost = np.where(infeas, 1e6, np.sqrt((dt / max_dt_days) ** 2 + (dlon / max_dlon_deg) ** 2))
    ri, ci = linear_sum_assignment(cost)
    keep = ~infeas[ri, ci]
    ri, ci = ri[keep], ci[keep]
    sm, am = s.iloc[ri].reset_index(drop=True), a.iloc[ci].reset_index(drop=True)
    fe_rat = am["fe_o"].values / sm["fe_o"].values
    o7_rat = am["o7_o6"].values / sm["o7_o6"].values
    same_wc = sm["wind_class"].values == am["wind_class"].values
    rho_vr, p_vr = stats.spearmanr(sm["vr"], am["vr"])
    rho_o7, p_o7 = stats.spearmanr(sm["o7_o6"], am["o7_o6"])
    rho_fe, p_fe = stats.spearmanr(sm["fe_o"], am["fe_o"])
    by_wc = {}
    for wc in ["FSW", "SASW", "SW_int", "SSW"]:
        m = same_wc & (sm["wind_class"].values == wc)
        if int(m.sum()) > 0:
            by_wc[wc] = {
                "n_pairs": int(m.sum()),
                "solo_fe_o_med": float(np.median(sm["fe_o"].values[m])),
                "ace_fe_o_med": float(np.median(am["fe_o"].values[m])),
                "ace_over_solo_fe_o_med": float(np.median(fe_rat[m])),
                "ace_over_solo_o7_o6_med": float(np.median(o7_rat[m])),
            }
    return {
        "max_dt_days": float(max_dt_days),
        "max_dlon_deg": float(max_dlon_deg),
        "max_dlat_deg": float(max_dlat_deg),
        "r_min_au": float(r_min),
        "n_unique_pairs": int(len(ri)),
        "n_same_wind_class": int(same_wc.sum()),
        "med_dt_days": float(np.median(dt[ri, ci])),
        "med_dlon_deg": float(np.median(dlon[ri, ci])),
        "med_dlat_deg": float(np.median(dlat[ri, ci])),
        "vr_spearman": {"rho": float(rho_vr), "p": float(p_vr)},
        "o7_o6": {
            "ace_over_solo_med": float(np.median(o7_rat)),
            "ace_over_solo_iqr": [float(np.percentile(o7_rat, 25)), float(np.percentile(o7_rat, 75))],
            "spearman_rho": float(rho_o7),
            "spearman_p": float(p_o7),
        },
        "fe_o": {
            "ace_over_solo_med": float(np.median(fe_rat)),
            "ace_over_solo_iqr": [float(np.percentile(fe_rat, 25)), float(np.percentile(fe_rat, 75))],
            "same_class_ace_over_solo_med": float(np.median(fe_rat[same_wc])) if same_wc.sum() > 0 else None,
            "spearman_rho": float(rho_fe),
            "spearman_p": float(p_fe),
        },
        "same_wind_class_breakdown": by_wc,
    }


def compare_two_groups_exact(x1, x2):
    a = np.asarray(x1, dtype=np.float64)
    b = np.asarray(x2, dtype=np.float64)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n2 = len(a), len(b)
    if n1 < 3 or n2 < 3:
        return {"valid": False, "n1": int(n1), "n2": int(n2)}
    m1 = float(np.median(a))
    m2 = float(np.median(b))
    mw = stats.mannwhitneyu(a, b, alternative="two-sided")
    cliffs_d = float(2.0 * mw.statistic / (n1 * n2) - 1.0)
    return {
        "valid": True,
        "n1": int(n1),
        "n2": int(n2),
        "med1": m1,
        "iqr1": [float(np.percentile(a, 25)), float(np.percentile(a, 75))],
        "med2": m2,
        "iqr2": [float(np.percentile(b, 25)), float(np.percentile(b, 75))],
        "med_ratio": float(m1 / max(m2, 1e-12)),
        "cliffs_delta": cliffs_d,
        "mw_p": float(mw.pvalue),
    }


def partial_spearman(x, y, controls):
    cols = [np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64)] + [
        np.asarray(c, dtype=np.float64) for c in controls
    ]
    ok = np.ones(len(cols[0]), dtype=bool)
    for c in cols:
        ok &= np.isfinite(c)
    n = int(np.sum(ok))
    if n < 10:
        return {"valid": False, "n": n}
    rx = stats.rankdata(cols[0][ok])
    ry = stats.rankdata(cols[1][ok])
    Z = np.column_stack([np.ones(n)] + [stats.rankdata(c[ok]) for c in cols[2:]])
    raw_rho, raw_p = stats.spearmanr(cols[0][ok], cols[1][ok])
    bx, _, _, _ = np.linalg.lstsq(Z, rx, rcond=None)
    by, _, _, _ = np.linalg.lstsq(Z, ry, rcond=None)
    ex = rx - Z @ bx
    ey = ry - Z @ by
    prho = float(np.dot(ex, ey) / max(np.linalg.norm(ex) * np.linalg.norm(ey), 1e-12))
    df_t = n - 2 - len(controls)
    t_stat = prho * np.sqrt(df_t / max(1.0 - prho * prho, 1e-12))
    pp = float(2.0 * stats.t.sf(abs(t_stat), df=df_t))
    return {
        "valid": True,
        "n": n,
        "raw_rho": float(raw_rho),
        "raw_p": float(raw_p),
        "partial_rho": prho,
        "partial_p": pp,
    }


def log_ols_hc3(sub, ycol, control_cols=("vr", "r_au"), xcol="is_ar"):
    need = [xcol, ycol] + list(control_cols)
    ok = sub[need].notna().all(axis=1) & (sub[ycol] > 0)
    s = sub[ok]
    n = len(s)
    if n < len(control_cols) + 5:
        return {"valid": False, "n": int(n)}
    y = np.log(s[ycol].values.astype(np.float64))
    cols = [np.ones(n), s[xcol].values.astype(np.float64)]
    for cc in control_cols:
        v = s[cc].values.astype(np.float64)
        cols.append((v - np.mean(v)) / max(np.std(v), 1e-12))
    X = np.column_stack(cols)
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    XtX_inv = np.linalg.pinv(X.T @ X)
    H_diag = np.sum((X @ XtX_inv) * X, axis=1)
    w = (resid / np.maximum(1.0 - H_diag, 1e-8)) ** 2
    cov = XtX_inv @ (X.T * w @ X) @ XtX_inv
    se = np.sqrt(np.maximum(np.diag(cov), 0.0))
    tval = float(beta[1] / se[1])
    pval = float(2.0 * stats.t.sf(abs(tval), df=n - int(np.linalg.matrix_rank(X))))
    ci_lo = float(np.exp(beta[1] - 1.959964 * se[1]))
    ci_hi = float(np.exp(beta[1] + 1.959964 * se[1]))
    return {
        "valid": True,
        "n": int(n),
        "adj_ratio": float(np.exp(beta[1])),
        "adj_ratio_ci95": [ci_lo, ci_hi],
        "beta_log": float(beta[1]),
        "se_hc3": float(se[1]),
        "t_stat": tval,
        "p_hc3": pval,
    }


def log_ols_timebin_fe_hc2(sub, ycol, xcol="is_ar", use_fe=True, weighted=False):
    need = [xcol, "vr", "r_au", "time_bin_27d", "n_pol_matched_bins", ycol]
    ok = sub[need].notna().all(axis=1) & (sub[ycol] > 0)
    s = sub[ok]
    cols = [
        np.ones(len(s)),
        s[xcol].values.astype(float),
        (s["vr"].values.astype(float) - np.mean(s["vr"])) / max(np.std(s["vr"]), 1e-12),
        (s["r_au"].values.astype(float) - np.mean(s["r_au"])) / max(np.std(s["r_au"]), 1e-12),
    ]
    if use_fe:
        cols.append(pd.get_dummies(s["time_bin_27d"], drop_first=True, dtype=float).values)
    X = np.column_stack(cols)
    y = np.log(s[ycol].values.astype(float))
    w_obs = s["n_pol_matched_bins"].values.astype(float) if weighted else np.ones(len(s))
    sw = np.sqrt(w_obs)
    Xw = X * sw[:, None]
    yw = y * sw
    beta, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
    resid = yw - Xw @ beta
    XtX_inv = np.linalg.pinv(Xw.T @ Xw)
    H = np.sum((Xw @ XtX_inv) * Xw, axis=1)
    scale = np.where(H < 0.99, 1.0 / np.maximum(1.0 - H, 1e-6), 1.0)
    cov = XtX_inv @ (Xw.T * (resid * resid * scale) @ Xw) @ XtX_inv
    se = np.sqrt(np.maximum(np.diag(cov), 0.0))
    df = max(len(s) - int(np.linalg.matrix_rank(Xw)), 1)
    tval = float(beta[1] / se[1])
    pval = float(2.0 * stats.t.sf(abs(tval), df=df))
    return {"n": int(len(s)), "adj_ratio": float(np.exp(beta[1])), "t_stat": tval, "p_hc2": pval}


def optimal_matched_pairs(sub, metrics, vr_cal=30.0, r_cal=0.15):
    """Caliper-penalized optimal 1-to-1 matching on (v_R, r_AU) so infeasible pairs
    do not distort valid pairings."""
    a = sub[sub["modal_topo"] == "AR_highB0"].reset_index(drop=True)
    c = sub[sub["modal_topo"] == "LowLat_CH"].reset_index(drop=True)
    adv = np.abs(a["vr"].values[:, None] - c["vr"].values[None, :])
    adr = np.abs(a["r_au"].values[:, None] - c["r_au"].values[None, :])
    infeasible = (adv > vr_cal) | (adr > r_cal)
    cost = np.where(infeasible, 1e6, np.sqrt((adv / vr_cal) ** 2 + (adr / r_cal) ** 2))
    ri, ci = linear_sum_assignment(cost)
    keep = ~infeasible[ri, ci]
    ri, ci = ri[keep], ci[keep]
    am, cm = a.iloc[ri], c.iloc[ci]
    res = {
        "n_pairs": int(len(ri)),
        "vr_caliper_kms": float(vr_cal),
        "r_caliper_au": float(r_cal),
        "vr_med_ar": float(am["vr"].median()),
        "vr_med_ch": float(cm["vr"].median()),
        "r_med_ar": float(am["r_au"].median()),
        "r_med_ch": float(cm["r_au"].median()),
        "metrics": {},
    }
    for col in metrics:
        va = am[col].values.astype(np.float64)
        vc = cm[col].values.astype(np.float64)
        ok = np.isfinite(va) & np.isfinite(vc)
        diff = va[ok] - vc[ok]
        w = stats.wilcoxon(diff)
        mw = stats.mannwhitneyu(va[ok], vc[ok], alternative="two-sided")
        res["metrics"][col] = {
            "n_pairs": int(np.sum(ok)),
            "med_ar": float(np.median(va[ok])),
            "med_ch": float(np.median(vc[ok])),
            "med_pair_diff": float(np.median(diff)),
            "wilcoxon_p": float(w.pvalue),
            "mw_p": float(mw.pvalue),
        }
    return res


def assign_same_topo_passage_ids(df, max_gap_hr):
    """Assign consecutive same-topology, same-polarity passage cluster IDs for streams
    separated by <= max_gap_hr (assumes df is sorted by t0_dt)."""
    pids = [0]
    for i in range(1, len(df)):
        same_t = df.loc[i, "modal_topo"] == df.loc[i - 1, "modal_topo"]
        same_p = df.loc[i, "pol_parker"] == df.loc[i - 1, "pol_parker"]
        gap_hr = (df.loc[i, "t0_dt"] - df.loc[i - 1, "t1_dt"]).total_seconds() / 3600.0
        pids.append(pids[-1] if (same_t and same_p and gap_hr <= max_gap_hr) else pids[-1] + 1)
    return np.asarray(pids, dtype=int)


def wild_cluster_bootstrap_log_ols(sub, ycol, clusters, B=9999, seed=20261231):
    """Vectorized CR1 cluster-robust SE and restricted Rademacher wild cluster
    bootstrap (Cameron, Gelbach & Miller 2008) for log-OLS controlling for (v_R, r_AU)."""
    n = len(sub)
    X = np.column_stack([
        np.ones(n),
        sub["is_ar"].values.astype(np.float64),
        (sub["vr"].values.astype(np.float64) - np.mean(sub["vr"])) / max(np.std(sub["vr"]), 1e-12),
        (sub["r_au"].values.astype(np.float64) - np.mean(sub["r_au"])) / max(np.std(sub["r_au"]), 1e-12),
    ])
    X0 = X[:, [0, 2, 3]]
    y = np.log(sub[ycol].values.astype(np.float64))
    u_cl, inv = np.unique(clusters, return_inverse=True)
    G = len(u_cl)
    k = X.shape[1]
    XtX_inv = np.linalg.pinv(X.T @ X)
    P_X = XtX_inv @ X.T
    beta = P_X @ y
    e = y - X @ beta
    S = np.zeros((G, n), dtype=np.float64)
    S[inv, np.arange(n)] = 1.0
    a = P_X[1, :]
    dfc = (G / max(G - 1.0, 1.0)) * ((n - 1.0) / max(n - k, 1.0))
    scores_obs = S @ (a * e)
    se_cr1 = float(np.sqrt(dfc * np.dot(scores_obs, scores_obs)))
    t_obs = float(beta[1] / max(se_cr1, 1e-12))
    p_cr1 = float(2.0 * stats.t.sf(abs(t_obs), df=max(G - 1, 1)))

    b0 = np.linalg.lstsq(X0, y, rcond=None)[0]
    e0 = y - X0 @ b0
    rng = np.random.default_rng(seed)
    W_g = rng.choice(np.array([-1.0, 1.0]), size=(G, B))
    V = e0[:, None] * W_g[inv, :]
    bb1 = a @ V
    eb = V - X @ (P_X @ V)
    cl_sc = S @ (a[:, None] * eb)
    se_b = np.sqrt(dfc * np.sum(cl_sc * cl_sc, axis=0))
    t_b = bb1 / np.maximum(se_b, 1e-12)
    p_wcb = float((np.sum(np.abs(t_b) >= abs(t_obs)) + 1.0) / (B + 1.0))
    return {
        "n": int(n),
        "n_clusters": int(G),
        "adj_ratio": float(np.exp(beta[1])),
        "se_cr1": se_cr1,
        "t_cr1": t_obs,
        "p_cr1": p_cr1,
        "p_wcb_rademacher": p_wcb,
        "n_boot": int(B),
    }


def quantile_regression_dual_lp_audit(sub, metrics, taus=(0.25, 0.50, 0.75), n_boot=500, seed=20261231):
    """Exact dual-LP quantile regression controlling for (v_R, r_AU) with paired
    bootstrap standard errors and two-sided empirical Phipson-Smyth p-values."""
    n = len(sub)
    X = np.column_stack([
        np.ones(n),
        sub["is_ar"].values.astype(np.float64),
        (sub["vr"].values.astype(np.float64) - np.mean(sub["vr"])) / max(np.std(sub["vr"]), 1e-12),
        (sub["r_au"].values.astype(np.float64) - np.mean(sub["r_au"])) / max(np.std(sub["r_au"]), 1e-12),
    ])
    k = X.shape[1]
    b_zero = np.zeros(k, dtype=np.float64)

    def fit_dual(X_m, y_v, tau):
        res = linprog(-y_v, A_eq=X_m.T, b_eq=b_zero, bounds=(tau - 1.0, tau), method="highs")
        return -res.eqlin.marginals

    rng = np.random.default_rng(seed)
    idxs = rng.integers(0, n, size=(n_boot, n))
    out_q = {"n": int(n), "n_boot": int(n_boot), "metrics": {}}
    for m in metrics:
        y = np.log(sub[m].values.astype(np.float64))
        out_q["metrics"][m] = {}
        for tau in taus:
            b = fit_dual(X, y, tau)
            bs = np.array([fit_dual(X[idx], y[idx], tau)[1] for idx in idxs], dtype=np.float64)
            se = float(np.std(bs, ddof=1))
            ci = np.exp(np.percentile(bs, [2.5, 97.5]))
            p_wald = float(2.0 * stats.norm.sf(abs(b[1] / max(se, 1e-12))))
            p_emp = float(min(1.0, 2.0 * (min(np.sum(bs <= 0.0), np.sum(bs >= 0.0)) + 1.0) / (n_boot + 1.0)))
            out_q["metrics"][m][f"Q{int(round(tau * 100))}"] = {
                "adj_ratio": float(np.exp(b[1])),
                "adj_ratio_ci95": [float(ci[0]), float(ci[1])],
                "se_log_boot": se,
                "p_wald_boot": p_wald,
                "p_emp_boot": p_emp,
            }
    return out_q


def cinelli_hazlett_ovb_audit(sub, ycol, controls=("vr", "r_au")):
    """Exact Cinelli & Hazlett (2020, JRSS-B 82, 39) omitted-variable-bias robustness
    values (RV_{q=1}, RV_{q=1,alpha=0.05}) and direct partial-R^2 benchmark bounds
    for OLS on log(y) ~ is_ar + controls."""
    n = len(sub)
    D = sub["is_ar"].values.astype(np.float64)
    y = np.log(sub[ycol].values.astype(np.float64))
    Z_cols = [np.ones(n)] + [
        (sub[c].values.astype(np.float64) - np.mean(sub[c])) / max(np.std(sub[c]), 1e-12)
        for c in controls
    ]
    X = np.column_stack([Z_cols[0], D] + Z_cols[1:])
    df = n - X.shape[1]
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    e = y - X @ beta
    s2 = float(np.dot(e, e) / df)
    se = np.sqrt(s2 * np.diag(np.linalg.pinv(X.T @ X)))
    t_D = float(beta[1] / se[1])
    p_ols = float(2.0 * stats.t.sf(abs(t_D), df=df))
    r2_yd_x = float(t_D * t_D / (t_D * t_D + df))
    f = float(np.sqrt(r2_yd_x / max(1.0 - r2_yd_x, 1e-12)))

    def rv_from_f(fq):
        return float(0.5 * (np.sqrt(fq ** 4 + 4.0 * fq ** 2) - fq ** 2))

    t_crit = float(stats.t.ppf(0.975, df=df - 1))
    f_crit = float(t_crit / np.sqrt(df - 1.0))

    X_d = np.column_stack(Z_cols)
    bd = np.linalg.lstsq(X_d, D, rcond=None)[0]
    ed = D - X_d @ bd
    df_d = n - X_d.shape[1]
    sed = np.sqrt((float(np.dot(ed, ed)) / df_d) * np.diag(np.linalg.pinv(X_d.T @ X_d)))
    benchmarks = {}
    for j, cname in enumerate(controls):
        tj_y = float(beta[2 + j] / se[2 + j])
        r2_yx = float(tj_y * tj_y / (tj_y * tj_y + df))
        tj_d = float(bd[1 + j] / sed[1 + j])
        r2_dx = float(tj_d * tj_d / (tj_d * tj_d + df_d))
        bias_t = float(np.sqrt(df * r2_yx * r2_dx / max(1.0 - r2_dx, 1e-12)))
        se_ratio = float(np.sqrt((1.0 - r2_yx) / max(1.0 - r2_dx, 1e-12)) * np.sqrt(df / (df - 1.0)))
        t_adj_mag = float((abs(t_D) - bias_t) / max(se_ratio, 1e-12))
        t_adj_signed = float(np.copysign(1.0, t_D) * t_adj_mag)
        benchmarks[cname] = {
            "r2_d_given_other": r2_dx,
            "r2_y_given_d_other": r2_yx,
            "worst_case_t_adj_direct_1x": t_adj_signed,
            "worst_case_p_adj_direct_1x": float(2.0 * stats.t.sf(max(t_adj_mag, 0.0), df=df - 1)),
            "survives_alpha05": bool(t_adj_mag > t_crit),
        }
    return {
        "n": int(n),
        "df": int(df),
        "adj_ratio": float(np.exp(beta[1])),
        "t_ols": t_D,
        "p_ols": p_ols,
        "partial_r2": r2_yd_x,
        "RV_q1": rv_from_f(f),
        "RV_q1_alpha05": rv_from_f(max(0.0, f - f_crit)),
        "t_crit_df_minus_1": t_crit,
        "direct_partial_r2_benchmarks": benchmarks,
    }


def merge_same_topo_passages(df, max_gap_hr):
    """Merge consecutive same-topology, same-polarity streams separated by <= max_gap_hr
    to test robustness against fragmentation of multi-day passages by brief sigma_c dips."""
    s = df.sort_values("t0_dt").reset_index(drop=True)
    pids = [0]
    for i in range(1, len(s)):
        same_t = s.loc[i, "modal_topo"] == s.loc[i - 1, "modal_topo"]
        same_p = s.loc[i, "pol_parker"] == s.loc[i - 1, "pol_parker"]
        gap_hr = (s.loc[i, "t0_dt"] - s.loc[i - 1, "t1_dt"]).total_seconds() / 3600.0
        if same_t and same_p and gap_hr <= max_gap_hr:
            pids.append(pids[-1])
        else:
            pids.append(pids[-1] + 1)
    s["pid"] = pids
    rows = []
    for _, g in s.groupby("pid"):
        rec = {
            "modal_topo": str(g["modal_topo"].iloc[0]),
            "is_ar": float(g["modal_topo"].iloc[0] == "AR_highB0"),
            "n_streams": int(len(g)),
            "n_bins": int(g["n_pol_matched_bins"].sum()),
        }
        for c in ["vr", "r_au", "o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o", "q_fe"]:
            rec[c] = float(g[c].median())
        rows.append(rec)
    return pd.DataFrame(rows)


def main():
    st_solo = pd.read_csv(os.path.join(HERE, "solo_sasw_streams.csv"))
    st_solo_all = pd.read_csv(os.path.join(HERE, "solo_all_streams_summary.csv"))
    st_ace = pd.read_csv(os.path.join(HERE, "ace_sasw_streams.csv"))
    st_ace_all = pd.read_csv(os.path.join(HERE, "ace_all_streams_summary.csv"))
    st_09_sasw = pd.read_csv(os.path.join(HERE, "ace2009_sasw_streams.csv"))
    st_09_all = pd.read_csv(os.path.join(HERE, "ace2009_all_streams_summary.csv"))
    with open(os.path.join(HERE, "analysis_summary.json")) as f:
        asum = json.load(f)
    with open(os.path.join(HERE, "analysis_summary_ace2009.json")) as f:
        a09 = json.load(f)

    for df in (st_solo, st_ace):
        df["t0_dt"] = pd.to_datetime(df["start_utc"])
        df["t1_dt"] = pd.to_datetime(df["end_utc"])
        df["t_days"] = (df["t0_dt"] - pd.Timestamp("2022-01-01")).dt.total_seconds() / 86400.0
        df["time_bin_27d"] = np.floor(df["t_days"] / 27.2753).astype(int)
        df["dt_ballistic_hr"] = (df["r_au"] * AU_KM - 2.5 * RS_KM) / (df["vr"] * 3600.0)

    out = {}

    # 1. Stream-level stability stratification (SolO and ACE22)
    solo_cols = [
        "o7_o6", "c6_c5", "c6_c4", "q_fe",
        "fe_o", "fip_fe_o", "mg_o", "fip_mg_o", "si_o", "fip_si_o", "c_o",
        "vr", "r_au", "dt_ballistic_hr", "sigma_c", "foot_spread_deg", "b0_raw_med", "frac_ar30",
    ]
    solo_tiers = {
        "all_streams": st_solo,
        "unstable_lt075": st_solo[st_solo["topo_stability"] < 0.75],
        "high_stab_ge075": st_solo[st_solo["topo_stability"] >= 0.75],
        "strict_stab_ge090": st_solo[st_solo["topo_stability"] >= 0.90],
    }
    out["solo_stream_stability_tiers"] = {}
    for tname, sub in solo_tiers.items():
        ar = sub[sub["modal_topo"] == "AR_highB0"]
        ch = sub[sub["modal_topo"] == "LowLat_CH"]
        out["solo_stream_stability_tiers"][tname] = {
            c: compare_two_groups_exact(ar[c], ch[c]) for c in solo_cols
        }

    st_solo_arch = st_solo[st_solo["modal_topo"].isin(["AR_highB0", "LowLat_CH"])].copy()
    st_solo_arch["is_ar"] = (st_solo_arch["modal_topo"] == "AR_highB0").astype(float)

    # Threshold sweep across topo_stability on SolO streams (unadjusted + (v_R, r_AU) partial Spearman)
    sweep = []
    for thr in [0.0, 0.5, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9]:
        sub = st_solo[st_solo["topo_stability"] >= thr]
        sub_arch = st_solo_arch[st_solo_arch["topo_stability"] >= thr]
        ar = sub[sub["modal_topo"] == "AR_highB0"]
        ch = sub[sub["modal_topo"] == "LowLat_CH"]
        rec = {"stab_min": thr, "n_ar": int(len(ar)), "n_ch": int(len(ch)), "partial_spearman_ctrl_vr_r": {}}
        for c in ["vr", "r_au", "o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]:
            rec[c] = compare_two_groups_exact(ar[c], ch[c])
        for c in ["o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]:
            rec["partial_spearman_ctrl_vr_r"][c] = partial_spearman(
                sub_arch["is_ar"], sub_arch[c], [sub_arch["vr"], sub_arch["r_au"]]
            )
        sweep.append(rec)
    out["solo_stream_stability_sweep"] = sweep

    ace_cols = ["o7_o6", "c6_c5", "fe_o", "fip_fe_o", "q_fe", "vr", "r_au", "dt_ballistic_hr"]
    ace_tiers = {
        "all_streams": st_ace,
        "unstable_lt075": st_ace[st_ace["topo_stability"] < 0.75],
        "high_stab_ge075": st_ace[st_ace["topo_stability"] >= 0.75],
        "strict_stab_ge090": st_ace[st_ace["topo_stability"] >= 0.90],
    }
    out["ace22_stream_stability_tiers"] = {}
    for tname, sub in ace_tiers.items():
        ar = sub[sub["modal_topo"] == "AR_highB0"]
        ch = sub[sub["modal_topo"] == "LowLat_CH"]
        out["ace22_stream_stability_tiers"][tname] = {
            c: compare_two_groups_exact(ar[c], ch[c]) for c in ace_cols
        }

    # 2. Speed, distance, radial-drift, and stability-selection correlations
    sel_corr = {}
    for topo in ["AR_highB0", "LowLat_CH"]:
        sub = st_solo[st_solo["modal_topo"] == topo]
        sel_corr[topo] = {"n": int(len(sub))}
        for var in ["vr", "r_au", "dt_ballistic_hr", "o7_o6", "fe_o"]:
            rho, p = stats.spearmanr(sub[var], sub["topo_stability"], nan_policy="omit")
            sel_corr[topo][f"stab_vs_{var}"] = {"rho": float(rho), "p": float(p)}
    co_r_rho, co_r_p = stats.spearmanr(st_solo["r_au"], st_solo["c_o"], nan_policy="omit")
    sel_corr["all_sasw_c_o_vs_r_au"] = {"n": int(len(st_solo)), "rho": float(co_r_rho), "p": float(co_r_p)}
    out["solo_stability_selection_correlations"] = sel_corr

    comp_solo = ["o7_o6", "c6_c5", "c6_c4", "q_fe", "fe_o", "mg_o", "si_o", "c_o"]
    pcorr_out, ols_out, ols_nl_out = {}, {}, {}
    for tname, sub in [
        ("all_arch_streams", st_solo_arch),
        ("high_stab_ge075", st_solo_arch[st_solo_arch["topo_stability"] >= 0.75]),
        ("unstable_lt075", st_solo_arch[st_solo_arch["topo_stability"] < 0.75]),
    ]:
        pcorr_out[tname] = {
            "ctrl_vr_r": {y: partial_spearman(sub["is_ar"], sub[y], [sub["vr"], sub["r_au"]]) for y in comp_solo},
            "ctrl_vr_r_t": {y: partial_spearman(sub["is_ar"], sub[y], [sub["vr"], sub["r_au"], sub["t_days"]]) for y in comp_solo},
        }
        ols_out[tname] = {y: log_ols_hc3(sub, y, ("vr", "r_au")) for y in comp_solo}
        sub_nl = sub.copy()
        v_z = (sub_nl["vr"] - sub_nl["vr"].mean()) / max(sub_nl["vr"].std(), 1e-12)
        r_z = (sub_nl["r_au"] - sub_nl["r_au"].mean()) / max(sub_nl["r_au"].std(), 1e-12)
        sub_nl["vr2"] = v_z * v_z
        sub_nl["r2"] = r_z * r_z
        sub_nl["vr_r"] = v_z * r_z
        ols_nl_out[tname] = {y: log_ols_hc3(sub_nl, y, ("vr", "vr2", "r_au", "r2", "vr_r", "t_days")) for y in comp_solo}
    out["solo_streams_confounding_partial_spearman"] = pcorr_out
    out["solo_streams_confounding_log_ols_hc3"] = ols_out
    out["solo_streams_confounding_nonlinear_log_ols_hc3"] = ols_nl_out

    # 2b. Four-quadrant anatomy of the unstable-stream reversal (non-monotonicity)
    un_arch = st_solo_arch[st_solo_arch["topo_stability"] < 0.75]
    hs_arch = st_solo_arch[st_solo_arch["topo_stability"] >= 0.75]
    ch_un, ch_hs = un_arch[un_arch["is_ar"] == 0], hs_arch[hs_arch["is_ar"] == 0]
    ar_un, ar_hs = un_arch[un_arch["is_ar"] == 1], hs_arch[hs_arch["is_ar"] == 1]
    out["solo_unstable_reversal_anatomy"] = {
        "ch_un_n": int(len(ch_un)),
        "ch_un_n_with_frac_ar30_gt0": int((ch_un["frac_ar30"] > 0).sum()),
        "ch_un_n_with_frac_ar30_ge025": int((ch_un["frac_ar30"] >= 0.25).sum()),
        "ch_un_n_with_non_ch_ar_votes_ge005": int((ch_un["topo_stability"] + ch_un["frac_ar30"] < 0.95).sum()),
        "ch_un_vs_ch_hs": {
            c: compare_two_groups_exact(ch_un[c], ch_hs[c])
            for c in ["vr", "r_au", "b0_raw_med", "b0_spec_med", "fss_med", "frac_ar30", "o7_o6", "c6_c5", "q_fe", "fe_o", "mg_o"]
        },
        "ar_un_vs_ar_hs": {
            c: compare_two_groups_exact(ar_un[c], ar_hs[c])
            for c in ["vr", "r_au", "b0_raw_med", "b0_spec_med", "fss_med", "foot_spread_deg", "frac_ar30", "o7_o6", "c6_c5", "q_fe", "fe_o", "mg_o"]
        },
    }

    # 2c. Formal (is_ar * stability) interaction & continuous frac_ar30 regression (all 207 streams)
    inter_out = {}
    stab_c = st_solo_arch["topo_stability"].values - 0.75
    X_int = np.column_stack([
        np.ones(len(st_solo_arch)),
        st_solo_arch["is_ar"].values,
        stab_c,
        st_solo_arch["is_ar"].values * stab_c,
        (st_solo_arch["vr"].values - 390.0) / 100.0,
        st_solo_arch["r_au"].values - 0.7,
    ])
    for ycol in ["o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]:
        y = np.log(st_solo_arch[ycol].values.astype(float))
        beta = np.linalg.lstsq(X_int, y, rcond=None)[0]
        resid = y - X_int @ beta
        XtX_inv = np.linalg.pinv(X_int.T @ X_int)
        H = np.sum((X_int @ XtX_inv) * X_int, axis=1)
        w = (resid / np.maximum(1.0 - H, 1e-6)) ** 2
        cov = XtX_inv @ (X_int.T * w @ X_int) @ XtX_inv
        se = np.sqrt(np.maximum(np.diag(cov), 0.0))
        df_i = len(st_solo_arch) - int(np.linalg.matrix_rank(X_int))
        t_in = float(beta[3] / se[3])
        inter_out[ycol] = {
            "n": int(len(st_solo_arch)),
            "beta_interaction": float(beta[3]),
            "t_interaction": t_in,
            "p_interaction_hc3": float(2.0 * stats.t.sf(abs(t_in), df=df_i)),
        }
    out["solo_streams_stability_interaction"] = inter_out

    out["solo_all207_continuous_frac_ar30"] = {
        "ctrl_vr_r": {y: log_ols_hc3(st_solo, y, ("vr", "r_au"), xcol="frac_ar30") for y in ["o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]},
        "ctrl_vr_r_timebin27d_fe": {y: log_ols_timebin_fe_hc2(st_solo, y, xcol="frac_ar30", use_fe=True, weighted=False) for y in ["o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]},
    }

    # 2d. 27.3-day time-bin fixed effects, bin-weighted log-OLS, leave-one-epoch-out (LOEO), & permutation tests
    hs_fe = st_solo_arch[st_solo_arch["topo_stability"] >= 0.75].copy().reset_index(drop=True)
    tb_list = sorted(hs_fe["time_bin_27d"].unique())
    loeo_summary = {}
    loeo_fe_summary = {}
    for ycol in ["o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]:
        per_tb = []
        per_tb_fe = []
        for tb_drop in tb_list:
            sub_drop = hs_fe[hs_fe["time_bin_27d"] != tb_drop]
            r_drop = log_ols_hc3(sub_drop, ycol, ("vr", "r_au"))
            per_tb.append({"dropped_time_bin_27d": int(tb_drop), "adj_ratio": r_drop["adj_ratio"], "p_hc3": r_drop["p_hc3"]})
            r_drop_fe = log_ols_timebin_fe_hc2(sub_drop, ycol, use_fe=True, weighted=False)
            per_tb_fe.append({"dropped_time_bin_27d": int(tb_drop), "adj_ratio": r_drop_fe["adj_ratio"], "p_hc2": r_drop_fe["p_hc2"]})
        worst = max(per_tb, key=lambda d: d["p_hc3"])
        loeo_summary[ycol] = {
            "n_epochs_total": int(len(tb_list)),
            "n_epochs_with_both_topos": int(sum(hs_fe[hs_fe["time_bin_27d"] == tb]["is_ar"].nunique() == 2 for tb in tb_list)),
            "ratio_min": float(min(d["adj_ratio"] for d in per_tb)),
            "ratio_max": float(max(d["adj_ratio"] for d in per_tb)),
            "max_p_hc3": float(worst["p_hc3"]),
            "most_leveraged_time_bin_27d": int(worst["dropped_time_bin_27d"]),
            "most_leveraged_epoch_start_utc": str(hs_fe[hs_fe["time_bin_27d"] == worst["dropped_time_bin_27d"]]["start_utc"].min()),
        }
        worst_fe = max(per_tb_fe, key=lambda d: d["p_hc2"])
        loeo_fe_summary[ycol] = {
            "n_epochs_total": int(len(tb_list)),
            "ratio_min": float(min(d["adj_ratio"] for d in per_tb_fe)),
            "ratio_max": float(max(d["adj_ratio"] for d in per_tb_fe)),
            "max_p_hc2": float(worst_fe["p_hc2"]),
            "most_leveraged_time_bin_27d": int(worst_fe["dropped_time_bin_27d"]),
            "most_leveraged_epoch_start_utc": str(hs_fe[hs_fe["time_bin_27d"] == worst_fe["dropped_time_bin_27d"]]["start_utc"].min()),
        }

    # 10,000-draw Kennedy (1995) residual permutation tests (global & within 27.3-day time bins)
    rng = np.random.default_rng(20261231)
    Z_p = np.column_stack([np.ones(len(hs_fe)), (hs_fe["vr"].values - 390.0) / 100.0, hs_fe["r_au"].values - 0.7])
    P_Z = Z_p @ np.linalg.pinv(Z_p)
    x_res = hs_fe["is_ar"].values - P_Z @ hs_fe["is_ar"].values
    x_norm = np.linalg.norm(x_res)
    tb_indices = [np.where(hs_fe["time_bin_27d"].values == tb)[0] for tb in tb_list]
    perm_out = {}
    for ycol in ["o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]:
        y_res = np.log(hs_fe[ycol].values) - P_Z @ np.log(hs_fe[ycol].values)
        obs_r = float(np.dot(x_res, y_res) / (x_norm * np.linalg.norm(y_res)))
        ge_glob, ge_tb = 0, 0
        for _ in range(10000):
            yp = rng.permutation(y_res)
            if abs(np.dot(x_res, yp) / (x_norm * np.linalg.norm(yp))) >= abs(obs_r):
                ge_glob += 1
            yp2 = y_res.copy()
            for idx in tb_indices:
                if len(idx) > 1:
                    yp2[idx] = rng.permutation(yp2[idx])
            if abs(np.dot(x_res, yp2) / (x_norm * np.linalg.norm(yp2))) >= abs(obs_r):
                ge_tb += 1
        perm_out[ycol] = {
            "partial_r_log": obs_r,
            "p_perm_global_10k": float((ge_glob + 1) / 10001.0),
            "p_perm_within_27d_10k": float((ge_tb + 1) / 10001.0),
        }

    out["solo_streams_timebin27d_fe_weighted_loeo_perm"] = {
        "high_stab_timebin27d_fixed_effects": {y: log_ols_timebin_fe_hc2(hs_fe, y, use_fe=True, weighted=False) for y in ["o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]},
        "high_stab_bin_weighted": {y: log_ols_timebin_fe_hc2(hs_fe, y, use_fe=False, weighted=True) for y in ["o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]},
        "high_stab_bin_weighted_timebin27d_fe": {y: log_ols_timebin_fe_hc2(hs_fe, y, use_fe=True, weighted=True) for y in ["o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]},
        "all_arch_timebin27d_fixed_effects": {y: log_ols_timebin_fe_hc2(st_solo_arch, y, use_fe=True, weighted=False) for y in ["o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]},
        "high_stab_leave_one_epoch_out": loeo_summary,
        "high_stab_leave_one_epoch_out_timebin_fe": loeo_fe_summary,
        "high_stab_residual_permutation_10k": perm_out,
    }

    # 2e. Caliper-penalized matched pairs & merged multi-day passages (<=24h and <=48h)
    out["solo_streams_matched_pairs_vr_r"] = {
        "high_stab_ge075": optimal_matched_pairs(hs_fe, comp_solo, vr_cal=30.0, r_cal=0.15),
        "all_arch_streams": optimal_matched_pairs(st_solo_arch, comp_solo, vr_cal=30.0, r_cal=0.15),
    }

    merged_out = {}
    for ghr in [24.0, 48.0]:
        mp = merge_same_topo_passages(hs_fe, ghr)
        ar_m = mp[mp["is_ar"] == 1]
        ch_m = mp[mp["is_ar"] == 0]
        merged_out[f"gap_le_{int(ghr)}hr"] = {
            "n_ar_passages": int(len(ar_m)),
            "n_ch_passages": int(len(ch_m)),
            "unadjusted": {y: compare_two_groups_exact(ar_m[y], ch_m[y]) for y in ["vr", "r_au", "o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]},
            "partial_spearman_ctrl_vr_r": {y: partial_spearman(mp["is_ar"], mp[y], [mp["vr"], mp["r_au"]]) for y in ["o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]},
        }
    out["solo_high_stab_merged_passages"] = merged_out

    # 2e2. Propensity-score overlap weighting balancing (v_R, r_AU, sigma_c, t_days) + BH-FDR q-values
    ow_audit = overlap_weighting_audit(hs_fe, ["vr", "r_au", "sigma_c", "t_days"], comp_solo, n_boot=1000, seed=20261231)
    ps_hs_p = [pcorr_out["high_stab_ge075"]["ctrl_vr_r"][m]["partial_p"] for m in comp_solo]
    ols_hs_p = [ols_out["high_stab_ge075"][m]["p_hc3"] for m in comp_solo]
    ow_audit["table6b_bh_fdr_across_8_tracers"] = {
        "partial_spearman_ctrl_vr_r_q_bh": {m: float(q) for m, q in zip(comp_solo, bh_fdr(ps_hs_p))},
        "log_ols_hc3_ctrl_vr_r_q_bh": {m: float(q) for m, q in zip(comp_solo, bh_fdr(ols_hs_p))},
    }
    out["solo_high_stab_overlap_weighting_and_bh_fdr"] = ow_audit

    # 2e3. Stream-level |B0_raw| (20-50 G) and spectral |B0_spec| (20-40 G) cutoff sweep ctrl (v_R, r_AU)
    b0_sweep = {}
    for sname, sub_b in [("all_207_streams", st_solo), ("high_stab_115_streams", st_solo[st_solo["topo_stability"] >= 0.75])]:
        b0_sweep[sname] = {}
        for col, cuts in [("b0_raw_med", [20, 25, 30, 40, 50]), ("b0_spec_med", [20, 30, 40])]:
            for cut in cuts:
                x_hi = (sub_b[col] >= cut).astype(float).values
                key = f"{col}_ge_{cut}G"
                b0_sweep[sname][key] = {
                    "n_high": int(np.sum(x_hi == 1.0)),
                    "n_low": int(np.sum(x_hi == 0.0)),
                    "partial_spearman_ctrl_vr_r": {
                        y: partial_spearman(x_hi, sub_b[y].values, [sub_b["vr"].values, sub_b["r_au"].values])
                        for y in ["o7_o6", "fe_o", "mg_o", "si_o", "c_o"]
                    },
                }
    out["solo_stream_b0_threshold_sweep_ctrl_vr_r"] = b0_sweep

    # 2e4. Nested temporal wild cluster bootstrap (<=24h, <=48h passages & 27.3-d epochs),
    # exact dual-LP quantile regression (Q25, Q50, Q75), and HCS/logQ confounder checks
    hs_sorted = hs_fe.sort_values("t0_dt").reset_index(drop=True)
    cl_24 = assign_same_topo_passage_ids(hs_sorted, 24.0)
    cl_48 = assign_same_topo_passage_ids(hs_sorted, 48.0)
    cl_tb = hs_sorted["time_bin_27d"].values
    wcb_metrics = ["o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]
    out["solo_high_stab_nested_wild_cluster_bootstrap"] = {
        "passage_le_24hr": {m: wild_cluster_bootstrap_log_ols(hs_sorted, m, cl_24, B=9999, seed=20261231) for m in wcb_metrics},
        "passage_le_48hr": {m: wild_cluster_bootstrap_log_ols(hs_sorted, m, cl_48, B=9999, seed=20261231) for m in wcb_metrics},
        "epoch_27d": {m: wild_cluster_bootstrap_log_ols(hs_sorted, m, cl_tb, B=9999, seed=20261231) for m in wcb_metrics},
    }
    out["solo_high_stab_quantile_regression_vr_r"] = quantile_regression_dual_lp_audit(
        hs_sorted, wcb_metrics, taus=(0.25, 0.50, 0.75), n_boot=500, seed=20261231
    )
    ar_hs_s = hs_sorted[hs_sorted["is_ar"] == 1.0]
    ch_hs_s = hs_sorted[hs_sorted["is_ar"] == 0.0]
    out["solo_high_stab_topological_confounder_check"] = {
        "covariate_balance": {
            c: compare_two_groups_exact(ar_hs_s[c], ch_hs_s[c])
            for c in ["hcs_med", "nom_logQ", "foot_spread_deg", "abs_lat0_med", "dur_hr"]
        },
        "partial_spearman_ctrl_vr_r_hcs_logQ": {
            m: partial_spearman(
                hs_sorted["is_ar"], hs_sorted[m],
                [hs_sorted["vr"], hs_sorted["r_au"], hs_sorted["hcs_med"], hs_sorted["nom_logQ"]],
            )
            for m in wcb_metrics
        },
    }

    # 2e5. Cinelli & Hazlett (2020) omitted-variable-bias sensitivity & oxygen-free / Mg/Si FIP-ordering tests
    out["solo_high_stab_ovb_sensitivity_cinelli_hazlett"] = {
        m: cinelli_hazlett_ovb_audit(hs_sorted, m, ("vr", "r_au")) for m in wcb_metrics
    }
    phot_derived = {
        "fe_c": 10.0 ** (7.46 - 8.46),
        "mg_c": 10.0 ** (7.55 - 8.46),
        "si_c": 10.0 ** (7.51 - 8.46),
        "mg_si": 10.0 ** (7.55 - 7.51),
        "fe_si": 10.0 ** (7.46 - 7.51),
        "fe_mg": 10.0 ** (7.46 - 7.55),
    }
    for dtmp in (hs_sorted, st_solo, st_solo_all):
        dtmp["fe_c"] = dtmp["fe_o"] / dtmp["c_o"]
        dtmp["mg_c"] = dtmp["mg_o"] / dtmp["c_o"]
        dtmp["si_c"] = dtmp["si_o"] / dtmp["c_o"]
        dtmp["mg_si"] = dtmp["mg_o"] / dtmp["si_o"]
        dtmp["fe_si"] = dtmp["fe_o"] / dtmp["si_o"]
        dtmp["fe_mg"] = dtmp["fe_o"] / dtmp["mg_o"]
    fsw_all_s = st_solo_all[st_solo_all["wind_class"] == "FSW"]
    oxy_free = {}
    for col in ["fe_c", "mg_c", "si_c", "mg_si", "fe_si", "fe_mg"]:
        ar_v = hs_sorted[hs_sorted["is_ar"] == 1.0][col]
        ch_v = hs_sorted[hs_sorted["is_ar"] == 0.0][col]
        r_rad, p_rad = stats.spearmanr(st_solo["r_au"], st_solo[col], nan_policy="omit")
        fsw_in = float(fsw_all_s[fsw_all_s["r_au"] < 0.50][col].median())
        fsw_out = float(fsw_all_s[fsw_all_s["r_au"] >= 0.50][col].median())
        entry = {
            "phot_asplund2021": float(phot_derived[col]),
            "hs_unadjusted": compare_two_groups_exact(ar_v, ch_v),
            "hs_partial_spearman_ctrl_vr_r": partial_spearman(
                hs_sorted["is_ar"], hs_sorted[col], [hs_sorted["vr"], hs_sorted["r_au"]]
            ),
            "hs_log_ols_hc3_ctrl_vr_r": log_ols_hc3(hs_sorted, col, ("vr", "r_au")),
            "all207_radial_spearman": {"rho": float(r_rad), "p": float(p_rad)},
            "fsw_radial_flatness": {
                "r_lt_050_med": fsw_in,
                "r_ge_050_med": fsw_out,
                "inner_over_outer": float(fsw_in / max(fsw_out, 1e-12)),
            },
        }
        if col == "mg_si":
            entry["hs_timebin27d_fe"] = log_ols_timebin_fe_hc2(hs_sorted, col, use_fe=True, weighted=False)
            entry["hs_wcb_epoch_27d"] = wild_cluster_bootstrap_log_ols(hs_sorted, col, cl_tb, B=9999, seed=20261231)
            loeo_m = []
            for tb_drop in tb_list:
                r_d = log_ols_hc3(hs_sorted[hs_sorted["time_bin_27d"] != tb_drop], col, ("vr", "r_au"))
                loeo_m.append({"dropped_time_bin_27d": int(tb_drop), "adj_ratio": r_d["adj_ratio"], "p_hc3": r_d["p_hc3"]})
            wm = max(loeo_m, key=lambda d: d["p_hc3"])
            entry["hs_loeo_hc3_ols"] = {
                "ratio_min": float(min(d["adj_ratio"] for d in loeo_m)),
                "ratio_max": float(max(d["adj_ratio"] for d in loeo_m)),
                "max_p_hc3": float(wm["p_hc3"]),
                "most_leveraged_time_bin_27d": int(wm["dropped_time_bin_27d"]),
            }
        oxy_free[col] = entry
    out["solo_oxygen_free_and_fip_ordering_ratios"] = oxy_free

    # 2f. Speed-matched, radial-split, and 6-month sub-epoch checks on high-stab streams
    slices = {
        "hs_vr_350_420": hs_fe[(hs_fe["vr"] >= 350.0) & (hs_fe["vr"] <= 420.0)],
        "hs_vr_340_420_r_ge_060": hs_fe[(hs_fe["vr"] >= 340.0) & (hs_fe["vr"] <= 420.0) & (hs_fe["r_au"] >= 0.60)],
        "hs_r_lt_065": hs_fe[hs_fe["r_au"] < 0.65],
        "hs_r_ge_065": hs_fe[hs_fe["r_au"] >= 0.65],
        "hs_2022_H1": hs_fe[(hs_fe["start_utc"] >= "2022-01-01") & (hs_fe["start_utc"] < "2022-07-01")],
        "hs_2022_H2": hs_fe[(hs_fe["start_utc"] >= "2022-07-01") & (hs_fe["start_utc"] < "2023-01-01")],
        "hs_2023_Q1plus": hs_fe[hs_fe["start_utc"] >= "2023-01-01"],
    }
    out["solo_high_stab_stream_subgroups"] = {}
    for sname, sub in slices.items():
        ar = sub[sub["modal_topo"] == "AR_highB0"]
        ch = sub[sub["modal_topo"] == "LowLat_CH"]
        out["solo_high_stab_stream_subgroups"][sname] = {
            c: compare_two_groups_exact(ar[c], ch[c]) for c in ["vr", "r_au", "o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]
        }

    # ACE22 stream confounding partial Spearman & 27.3-day time-bin fixed effects
    st_ace_arch = st_ace[st_ace["modal_topo"].isin(["AR_highB0", "LowLat_CH"])].copy()
    st_ace_arch["is_ar"] = (st_ace_arch["modal_topo"] == "AR_highB0").astype(float)
    out["ace22_streams_confounding_partial_spearman"] = {}
    for tname, sub in [
        ("all_arch_streams", st_ace_arch),
        ("high_stab_ge075", st_ace_arch[st_ace_arch["topo_stability"] >= 0.75]),
    ]:
        out["ace22_streams_confounding_partial_spearman"][tname] = {
            y: partial_spearman(sub["is_ar"], sub[y], [sub["vr"], sub["r_au"]])
            for y in ["o7_o6", "c6_c5", "fe_o", "q_fe"]
        }
    hs_ace_fe = st_ace_arch[st_ace_arch["topo_stability"] >= 0.75]
    out["ace22_high_stab_streams_timebin27d_fe"] = {
        y: log_ols_timebin_fe_hc2(hs_ace_fe, y, use_fe=True, weighted=False)
        for y in ["o7_o6", "c6_c5", "fe_o", "q_fe"]
    }

    # 3. Photospheric & apples-to-apples FSW_CH-normalized low-FIP audit (SolO SWA-HIS v04)
    def fip_block(fe, mg, si):
        return {
            "fe_o": float(fe), "fe_o_over_phot": float(fe / PHOT_FE_O),
            "mg_o": float(mg), "mg_o_over_phot": float(mg / PHOT_MG_O),
            "si_o": float(si), "si_o_over_phot": float(si / PHOT_SI_O),
        }

    solo_fsw_ch_bins = asum["solo"]["pairwise_tests_bins"]["SASW_LowLatCH_vs_FSW_CH"]
    solo_ll_all_bins = asum["solo"]["sasw_by_topo_bins"]["LowLat_CH"]
    solo_ll_hs_bins = asum["solo"]["sasw_by_topo_high_stab_bins"]["LowLat_CH"]
    solo_ar_hs_bins = asum["solo"]["sasw_by_topo_high_stab_bins"]["AR_highB0"]
    solo_ssw_bins = asum["solo"]["wind_class_bins"]["SSW"]

    fsw_ch_st = st_solo_all[(st_solo_all["wind_class"] == "FSW") & (st_solo_all["modal_topo"].isin(["LowLat_CH", "Polar_CH"]))]
    fsw_ch_st_r05 = fsw_ch_st[fsw_ch_st["r_au"] >= 0.50]
    ll_st_all = st_solo[st_solo["modal_topo"] == "LowLat_CH"]
    ll_st_hs = ll_st_all[ll_st_all["topo_stability"] >= 0.75]
    ar_st_hs = st_solo[(st_solo["modal_topo"] == "AR_highB0") & (st_solo["topo_stability"] >= 0.75)]
    ll_st_hs_r05 = ll_st_hs[ll_st_hs["r_au"] >= 0.50]
    ar_st_hs_r05 = ar_st_hs[ar_st_hs["r_au"] >= 0.50]
    ssw_st_r05 = st_solo_all[(st_solo_all["wind_class"] == "SSW") & (st_solo_all["r_au"] >= 0.50)]

    out["solo_photospheric_low_fip_audit"] = {
        "asplund2021_photospheric_refs": {
            "fe_o": PHOT_FE_O,
            "mg_o": PHOT_MG_O,
            "si_o": PHOT_SI_O,
        },
        "bins": {
            "FSW_CH_pol_matched_n1131": fip_block(solo_fsw_ch_bins["fe_o"]["med2"], solo_fsw_ch_bins["mg_o"]["med2"], solo_fsw_ch_bins["si_o"]["med2"]),
            "SASW_LowLatCH_all_pol_n820": fip_block(solo_ll_all_bins["fe_o"]["med"], solo_ll_all_bins["mg_o"]["med"], solo_ll_all_bins["si_o"]["med"]),
            "SASW_LowLatCH_high_stab_n539": fip_block(solo_ll_hs_bins["fe_o"]["med"], solo_ll_hs_bins["mg_o"]["med"], solo_ll_hs_bins["si_o"]["med"]),
            "SASW_AR_high_stab_n348": fip_block(solo_ar_hs_bins["fe_o"]["med"], solo_ar_hs_bins["mg_o"]["med"], solo_ar_hs_bins["si_o"]["med"]),
            "SSW_clean_n359": fip_block(solo_ssw_bins["fe_o"]["med"], solo_ssw_bins["mg_o"]["med"], solo_ssw_bins["si_o"]["med"]),
        },
        "streams": {
            "FSW_CH_all_n73": fip_block(fsw_ch_st["fe_o"].median(), fsw_ch_st["mg_o"].median(), fsw_ch_st["si_o"].median()),
            "FSW_CH_r_ge_050_n63": fip_block(fsw_ch_st_r05["fe_o"].median(), fsw_ch_st_r05["mg_o"].median(), fsw_ch_st_r05["si_o"].median()),
            "SASW_LowLatCH_all_n99": fip_block(ll_st_all["fe_o"].median(), ll_st_all["mg_o"].median(), ll_st_all["si_o"].median()),
            "SASW_LowLatCH_high_stab_n62": fip_block(ll_st_hs["fe_o"].median(), ll_st_hs["mg_o"].median(), ll_st_hs["si_o"].median()),
            "SASW_AR_high_stab_n49": fip_block(ar_st_hs["fe_o"].median(), ar_st_hs["mg_o"].median(), ar_st_hs["si_o"].median()),
        },
        "apples_to_apples_r_ge_050_streams_over_FSW_CH": {
            "n_fsw_ch": int(len(fsw_ch_st_r05)),
            "n_lowlat_ch_hs": int(len(ll_st_hs_r05)),
            "n_ar_hs": int(len(ar_st_hs_r05)),
            "n_ssw": int(len(ssw_st_r05)),
            "SASW_LowLatCH_hs_over_FSW_CH": {
                "fe_o": float(ll_st_hs_r05["fe_o"].median() / fsw_ch_st_r05["fe_o"].median()),
                "mg_o": float(ll_st_hs_r05["mg_o"].median() / fsw_ch_st_r05["mg_o"].median()),
                "si_o": float(ll_st_hs_r05["si_o"].median() / fsw_ch_st_r05["si_o"].median()),
            },
            "SASW_AR_hs_over_FSW_CH": {
                "fe_o": float(ar_st_hs_r05["fe_o"].median() / fsw_ch_st_r05["fe_o"].median()),
                "mg_o": float(ar_st_hs_r05["mg_o"].median() / fsw_ch_st_r05["mg_o"].median()),
                "si_o": float(ar_st_hs_r05["si_o"].median() / fsw_ch_st_r05["si_o"].median()),
            },
            "SSW_over_FSW_CH": {
                "fe_o": float(ssw_st_r05["fe_o"].median() / fsw_ch_st_r05["fe_o"].median()),
                "mg_o": float(ssw_st_r05["mg_o"].median() / fsw_ch_st_r05["mg_o"].median()),
                "si_o": float(ssw_st_r05["si_o"].median() / fsw_ch_st_r05["si_o"].median()),
            },
        },
        "apples_to_apples_all_bins_over_FSW_CH_bins": {
            "SASW_LowLatCH_hs_over_FSW_CH": {
                "fe_o": float(solo_ll_hs_bins["fe_o"]["med"] / solo_fsw_ch_bins["fe_o"]["med2"]),
                "mg_o": float(solo_ll_hs_bins["mg_o"]["med"] / solo_fsw_ch_bins["mg_o"]["med2"]),
                "si_o": float(solo_ll_hs_bins["si_o"]["med"] / solo_fsw_ch_bins["si_o"]["med2"]),
            },
        },
    }

    # 4. ACE 2022-23 sw2_h3 Fe/O calibration-offset audit & ACE 2009 Polar_CH stream check
    def ace_fe_block(val):
        return {"fe_o": float(val), "fe_o_over_phot": float(val / PHOT_FE_O)}

    ace22_bins = asum["ace"]["wind_class_bins"]
    ace22_stab = asum["ace"]["stability_stratification_AR_vs_CH"]
    ace22_ssw_pol = asum["ace"]["pairwise_tests_high_stab_bins"]["SASW_AR_vs_SSW_all"]["fe_o"]["med2"]
    ace09_bins = a09["wind_class_bins"]

    fsw09_p = st_09_all[(st_09_all["wind_class"] == "FSW") & (st_09_all["modal_topo"] == "Polar_CH")]
    sasw09_p = st_09_all[(st_09_all["wind_class"] == "SASW") & (st_09_all["modal_topo"] == "Polar_CH")]

    out["ace22_sw2_h3_feo_calibration_audit"] = {
        "ace22_sw2_h3_bins": {
            "FSW_clean_n239": ace_fe_block(ace22_bins["FSW"]["fe_o"]["med"]),
            "SASW_clean_n397": ace_fe_block(ace22_bins["SASW"]["fe_o"]["med"]),
            "SSW_clean_n324": ace_fe_block(ace22_bins["SSW"]["fe_o"]["med"]),
            "SSW_pol_matched_n299": ace_fe_block(ace22_ssw_pol),
            "SASW_LowLatCH_high_stab_n162": ace_fe_block(ace22_stab["high_stab_ge075"]["fe_o"]["med2"]),
            "SASW_AR_high_stab_n63": ace_fe_block(ace22_stab["high_stab_ge075"]["fe_o"]["med1"]),
            "SASW_AR_strict_n33": ace_fe_block(ace22_stab["strict_stab_ge090"]["fe_o"]["med1"]),
            "ratio_AR_hs_to_FSW": float(ace22_stab["high_stab_ge075"]["fe_o"]["med1"] / ace22_bins["FSW"]["fe_o"]["med"]),
            "ratio_AR_hs_to_SSW_pol": float(ace22_stab["high_stab_ge075"]["fe_o"]["med1"] / ace22_ssw_pol),
            "ratio_SSW_pol_to_FSW": float(ace22_ssw_pol / ace22_bins["FSW"]["fe_o"]["med"]),
            "ratio_SASW_all_to_FSW": float(ace22_bins["SASW"]["fe_o"]["med"] / ace22_bins["FSW"]["fe_o"]["med"]),
            "ratio_LowLatCH_hs_to_FSW": float(ace22_stab["high_stab_ge075"]["fe_o"]["med2"] / ace22_bins["FSW"]["fe_o"]["med"]),
            "ratio_AR_hs_to_LowLatCH_hs": float(ace22_stab["high_stab_ge075"]["fe_o"]["med1"] / ace22_stab["high_stab_ge075"]["fe_o"]["med2"]),
        },
        "ace22_sw2_h3_streams": {
            wc: ace_fe_block(st_ace_all[st_ace_all["wind_class"] == wc]["fe_o"].median())
            for wc in ["FSW", "SASW", "SW_int", "SSW"]
        },
        "ace09_swi_h2_pre_anomaly_bins": {
            wc: ace_fe_block(ace09_bins[wc]["fe_o"]["med"])
            for wc in ["FSW", "SASW", "SSW"]
        },
        "ace22_v_lt_450_sensitivity": {
            "n_sasw": asum["ace"]["threshold_sensitivity"]["v_lt_450"]["topo_fracs"]["n_total"],
            "o7_o6": asum["ace"]["threshold_sensitivity"]["v_lt_450"]["AR_vs_LowLatCH_o7_o6"],
            "fe_o": asum["ace"]["threshold_sensitivity"]["v_lt_450"]["AR_vs_LowLatCH_fe_o"],
        },
        "solo_ace22_carrington_aligned_1to1_pairs": {
            "dt1p5d_dlon15deg_all_dlat": carrington_aligned_solo_ace_pairs(st_solo_all, st_ace_all, 1.5, 15.0, 90.0, 0.0),
            "dt1p5d_dlon15deg_dlat_le_5deg": carrington_aligned_solo_ace_pairs(st_solo_all, st_ace_all, 1.5, 15.0, 5.0, 0.0),
            "dt1p0d_dlon10deg_dlat_le_5deg": carrington_aligned_solo_ace_pairs(st_solo_all, st_ace_all, 1.0, 10.0, 5.0, 0.0),
            "dt1p5d_dlon15deg_r_ge_070": carrington_aligned_solo_ace_pairs(st_solo_all, st_ace_all, 1.5, 15.0, 90.0, 0.70),
        },
    }
    sub09_pl = st_09_sasw[st_09_sasw["modal_topo"].isin(["Polar_CH", "LowLat_CH"])].copy()
    sub09_pl["is_pol"] = (sub09_pl["modal_topo"] == "Polar_CH").astype(float)
    out["ace09_polar_stream_audit"] = {
        "n_fsw_polar_ch_streams": int(len(fsw09_p)),
        "n_sasw_polar_ch_streams": int(len(sasw09_p)),
        "n_sasw_polar_ch_high_stab_streams": int((sasw09_p["topo_stability"] >= 0.75).sum()),
        "sasw_vs_fsw_polar_ch_streams": {
            c: compare_two_groups_exact(sasw09_p[c], fsw09_p[c]) for c in ["o7_o6", "c6_c5", "fe_o"]
        },
        "sasw_polar_vs_lowlat_ch_streams_ctrl_vr": {
            c: partial_spearman(sub09_pl["is_pol"], sub09_pl[c], [sub09_pl["vr"]])
            for c in ["o7_o6", "c6_c5", "fe_o", "q_fe", "fss_med"]
        },
    }
    out["polar_ch_zero_count_wilson_bounds"] = {
        "solo_pol_matched_bins_n1590": asum["solo"]["topology_fractions"]["pol_matched_bins"]["SASW"]["Polar_CH"],
        "ace22_pol_matched_bins_n394": asum["ace"]["topology_fractions"]["pol_matched_bins"]["SASW"]["Polar_CH"],
        "solo_bdy_ps_frac_of_lowlat_ch": float(
            asum["solo"]["topology_fractions"]["sub_topo_bins"]["SASW"]["LowLat_CH_bdy_PS"]["k"]
            / asum["solo"]["topology_fractions"]["pol_matched_bins"]["SASW"]["LowLat_CH"]["k"]
        ),
        "ace22_bdy_ps_frac_of_lowlat_ch": float(
            asum["ace"]["topology_fractions"]["sub_topo_bins"]["SASW"]["LowLat_CH_bdy_PS"]["k"]
            / asum["ace"]["topology_fractions"]["pol_matched_bins"]["SASW"]["LowLat_CH"]["k"]
        ),
    }

    out_path = os.path.join(HERE, "revision_checks.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}")

    s_all = out["solo_stream_stability_tiers"]["all_streams"]
    s_un = out["solo_stream_stability_tiers"]["unstable_lt075"]
    s_hs = out["solo_stream_stability_tiers"]["high_stab_ge075"]
    mp24 = out["solo_high_stab_merged_passages"]["gap_le_24hr"]
    mp_cal = out["solo_streams_matched_pairs_vr_r"]["high_stab_ge075"]
    print(f"SolO ALL streams: O7/O6={s_all['o7_o6']['med1']:.4f} vs {s_all['o7_o6']['med2']:.4f} (p={s_all['o7_o6']['mw_p']:.4f}), "
          f"C6/C5={s_all['c6_c5']['med1']:.4f} vs {s_all['c6_c5']['med2']:.4f} (p={s_all['c6_c5']['mw_p']:.4f}), "
          f"Fe/O={s_all['fe_o']['med1']:.4f} vs {s_all['fe_o']['med2']:.4f} (p={s_all['fe_o']['mw_p']:.4f})")
    print(f"SolO UNSTABLE streams: O7/O6={s_un['o7_o6']['med1']:.4f} vs {s_un['o7_o6']['med2']:.4f} (p={s_un['o7_o6']['mw_p']:.4e})")
    print(f"SolO HIGH-STAB streams: vr={s_hs['vr']['med1']:.1f} vs {s_hs['vr']['med2']:.1f} km/s (p={s_hs['vr']['mw_p']:.3e}), "
          f"r={s_hs['r_au']['med1']:.3f} vs {s_hs['r_au']['med2']:.3f} AU (p={s_hs['r_au']['mw_p']:.3e})")
    print(f"Caliper-penalized matched HS pairs: n={mp_cal['n_pairs']} | Merged <=24h HS passages: n={mp24['n_ar_passages']}/{mp24['n_ch_passages']}")
    fip_ll = out["solo_photospheric_low_fip_audit"]["bins"]["SASW_LowLatCH_high_stab_n539"]
    print(f"SolO LowLat_CH high-stab bins vs photospheric: Fe/O={fip_ll['fe_o']:.4f} ({fip_ll['fe_o_over_phot']:.2f}x), "
          f"Mg/O={fip_ll['mg_o']:.4f} ({fip_ll['mg_o_over_phot']:.2f}x), Si/O={fip_ll['si_o']:.4f} ({fip_ll['si_o_over_phot']:.2f}x)")
    a_cal = out["ace22_sw2_h3_feo_calibration_audit"]["ace22_sw2_h3_bins"]
    print(f"ACE22 sw2_h3 Fe/O: FSW={a_cal['FSW_clean_n239']['fe_o']:.4f} ({a_cal['FSW_clean_n239']['fe_o_over_phot']:.2f}x phot), "
          f"AR_hs={a_cal['SASW_AR_high_stab_n63']['fe_o']:.4f} ({a_cal['SASW_AR_high_stab_n63']['fe_o_over_phot']:.2f}x phot, {a_cal['ratio_AR_hs_to_FSW']:.2f}x FSW)")
    ow = out["solo_high_stab_overlap_weighting_and_bh_fdr"]["metrics"]
    print(f"Overlap-weighted HS ratios (q_BH): O7/O6={ow['o7_o6']['adj_ratio']:.3f} ({ow['o7_o6']['q_bh_fdr']:.2e}), "
          f"Fe/O={ow['fe_o']['adj_ratio']:.3f} ({ow['fe_o']['q_bh_fdr']:.2e}), "
          f"Mg/O={ow['mg_o']['adj_ratio']:.3f} ({ow['mg_o']['q_bh_fdr']:.2e}), "
          f"Si/O={ow['si_o']['adj_ratio']:.3f} ({ow['si_o']['q_bh_fdr']:.2e}), "
          f"C6/C5={ow['c6_c5']['adj_ratio']:.3f} ({ow['c6_c5']['q_bh_fdr']:.2f}), "
          f"C/O={ow['c_o']['adj_ratio']:.3f} ({ow['c_o']['q_bh_fdr']:.2f})")
    xa = out["ace22_sw2_h3_feo_calibration_audit"]["solo_ace22_carrington_aligned_1to1_pairs"]["dt1p5d_dlon15deg_dlat_le_5deg"]
    print(f"Aligned SolO-ACE 1-to-1 pairs (|dlat|<=5deg, n={xa['n_unique_pairs']}): "
          f"ACE/SolO Fe/O={xa['fe_o']['ace_over_solo_med']:.2f}x (rho={xa['fe_o']['spearman_rho']:.3f}, p={xa['fe_o']['spearman_p']:.2f}) | "
          f"O7/O6={xa['o7_o6']['ace_over_solo_med']:.2f}x (rho={xa['o7_o6']['spearman_rho']:.3f}, p={xa['o7_o6']['spearman_p']:.3f})")
    wcb_ep = out["solo_high_stab_nested_wild_cluster_bootstrap"]["epoch_27d"]
    wcb_48 = out["solo_high_stab_nested_wild_cluster_bootstrap"]["passage_le_48hr"]
    print(f"WCB (<=48h G={wcb_48['o7_o6']['n_clusters']} / 27d-epoch G={wcb_ep['o7_o6']['n_clusters']}): "
          f"O7/O6={wcb_48['o7_o6']['p_wcb_rademacher']:.4f}/{wcb_ep['o7_o6']['p_wcb_rademacher']:.4f}, "
          f"Fe/O={wcb_48['fe_o']['p_wcb_rademacher']:.4f}/{wcb_ep['fe_o']['p_wcb_rademacher']:.4f}, "
          f"Mg/O={wcb_48['mg_o']['p_wcb_rademacher']:.4f}/{wcb_ep['mg_o']['p_wcb_rademacher']:.4f}, "
          f"Si/O={wcb_48['si_o']['p_wcb_rademacher']:.4f}/{wcb_ep['si_o']['p_wcb_rademacher']:.4f}")


if __name__ == "__main__":
    main()

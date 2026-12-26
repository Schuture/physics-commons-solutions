#!/usr/bin/env python3
"""Windowed power-law fits and shape comparisons for the stored spectra.

The conditional log likelihood omits frequencies outside the window and
contains no amplitude term. Resample parents, with all their chain entries
and modes, for percentile intervals. The one- and two-sample KS p-values
and fixed-beta likelihood-ratio p-values are nominal iid diagnostics only.
In particular, the one-sample KS reference law also ignores fitting beta.
"""
import math
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import ks_2samp, kstest

def mle_powerlaw_window(w, w_min, w_max):
    """Bounded MLE of beta for pdf p(w) proportional to w^beta on [w_min, w_max].
    Returns (beta_hat, logL, n_obs, ks_stat, ks_pval).
    """
    mask = (w >= w_min) & (w <= w_max)
    x = np.sort(w[mask])
    n = len(x)
    if n < 5:
        return np.nan, np.nan, n, np.nan, np.nan
    s_log = float(np.sum(np.log(x)))
    lw_min, lw_max = math.log(w_min), math.log(w_max)

    def nll(b):
        bp = b + 1.0
        if abs(bp) < 1e-8:
            logZ = math.log(lw_max - lw_min)
        else:
            # Stable log((w_max^bp - w_min^bp) / bp)
            if bp > 0:
                logZ = bp * lw_max + math.log(-math.expm1(bp * (lw_min - lw_max))) - math.log(bp)
            else:
                logZ = bp * lw_min + math.log(-math.expm1(bp * (lw_max - lw_min))) - math.log(-bp)
        return n * logZ - b * s_log

    res = minimize_scalar(nll, bounds=(-0.5, 15.0), method='bounded', options={'xatol': 1e-8})
    bhat = float(res.x)
    logL = float(-res.fun)

    def cdf_fn(vals):
        bp = bhat + 1.0
        if abs(bp) < 1e-8:
            return (np.log(vals) - lw_min) / (lw_max - lw_min)
        return (np.power(vals / w_max, bp) - math.pow(w_min / w_max, bp)) / (1.0 - math.pow(w_min / w_max, bp))

    ks_res = kstest(x, cdf_fn)
    return bhat, logL, n, float(ks_res.statistic), float(ks_res.pvalue)

def logL_fixed_beta(w, w_min, w_max, beta):
    mask = (w >= w_min) & (w <= w_max)
    x = w[mask]
    n = len(x)
    if n < 1:
        return np.nan
    s_log = float(np.sum(np.log(x)))
    lw_min, lw_max = math.log(w_min), math.log(w_max)
    bp = beta + 1.0
    if abs(bp) < 1e-8:
        logZ = math.log(lw_max - lw_min)
    elif bp > 0:
        logZ = bp * lw_max + math.log(-math.expm1(bp * (lw_min - lw_max))) - math.log(bp)
    else:
        logZ = bp * lw_min + math.log(-math.expm1(bp * (lw_max - lw_min))) - math.log(-bp)
    return float(beta * s_log - n * logZ)

def cluster_bootstrap_beta(w, parent_ids, w_min, w_max, n_boot=600, rng_seed=42):
    """Parent-cluster bootstrap for the shape estimate. Pass modes before the window cut."""
    mask = (w >= w_min) & (w <= w_max)
    wm = w[mask]
    pm = parent_ids[mask]
    if len(wm) < 5:
        return {"beta": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "se": np.nan, "n": int(len(wm)), "boot": np.array([])}
    bhat, logL, n, ks_s, ks_p = mle_powerlaw_window(wm, w_min, w_max)
    uniq_p = np.unique(parent_ids) # all parents (including those with 0 modes in window!)
    # Map parent -> list of frequencies in window
    p_map = {int(p): [] for p in uniq_p}
    for wi, pi in zip(wm, pm):
        p_map[int(pi)].append(wi)
    p_lists = [np.array(p_map[int(p)], dtype=np.float64) for p in uniq_p]
    np_all = len(p_lists)
    # Precompute the count and sum of log frequencies for each parent.
    p_cnt = np.array([len(a) for a in p_lists], dtype=np.int64)
    p_slog = np.array([float(np.sum(np.log(a))) if len(a) > 0 else 0.0 for a in p_lists], dtype=np.float64)
    lw_min, lw_max = math.log(w_min), math.log(w_max)

    rng = np.random.default_rng(rng_seed)
    boots = np.empty(n_boot, dtype=np.float64)
    for b_idx in range(n_boot):
        sel = rng.integers(0, np_all, size=np_all)
        nb = int(p_cnt[sel].sum())
        if nb < 5:
            boots[b_idx] = np.nan
            continue
        sl = float(p_slog[sel].sum())
        def nll(b):
            bp = b + 1.0
            if abs(bp) < 1e-8:
                logZ = math.log(lw_max - lw_min)
            elif bp > 0:
                logZ = bp * lw_max + math.log(-math.expm1(bp * (lw_min - lw_max))) - math.log(bp)
            else:
                logZ = bp * lw_min + math.log(-math.expm1(bp * (lw_max - lw_min))) - math.log(-bp)
            return nb * logZ - b * sl
        res = minimize_scalar(nll, bounds=(-0.5, 15.0), method='bounded', options={'xatol': 1e-6})
        boots[b_idx] = float(res.x)
    valid = boots[np.isfinite(boots)]
    return {
        "beta": bhat,
        "se": float(np.std(valid, ddof=1)) if len(valid) > 2 else np.nan,
        "ci_lo": float(np.percentile(valid, 2.5)) if len(valid) > 2 else np.nan,
        "ci_hi": float(np.percentile(valid, 97.5)) if len(valid) > 2 else np.nan,
        "n": int(n),
        "logL": logL,
        "ks_stat": ks_s,
        "ks_pval": ks_p,
        "boot": valid,
    }

def aic_compare(w, w_min, w_max, hypotheses=(3.0, 3.5, 4.0, 5.0, 5.5, 6.5)):
    bhat, logL_free, n, ks_s, ks_p = mle_powerlaw_window(w, w_min, w_max)
    if n < 5:
        return {"n": int(n)}
    aic_free = 2 * 1 - 2 * logL_free  # k=1 free parameter (beta)
    out = {"n": int(n), "beta_mle": bhat, "logL_free": logL_free, "AIC_free": aic_free,
           "ks_stat": ks_s, "ks_pval": ks_p, "hypotheses": {}}
    for h in hypotheses:
        ll = logL_fixed_beta(w, w_min, w_max, h)
        aic_h = -2 * ll  # k=0 free parameters
        # Asymptotic chi-square reference assumes independent modes.
        lrt = max(0.0, 2.0 * (logL_free - ll))
        from scipy.stats import chi2
        pval = float(chi2.sf(lrt, df=1))
        out["hypotheses"][str(h)] = {"logL": ll, "AIC": aic_h, "dAIC_vs_free": aic_h - aic_free, "LRT": lrt, "pval": pval}
    return out

def two_sample_shape_test(wA, wB, w_min, w_max):
    """Compare conditional frequency CDFs by two-sided KS.

    Scaling the density by a constant leaves its conditional CDF unchanged.
    Shape differences need not be power-law exponent differences. The
    reference p-value treats modes as independent, ignoring parent clusters.
    """
    a = wA[(wA >= w_min) & (wA <= w_max)]
    b = wB[(wB >= w_min) & (wB <= w_max)]
    if len(a) < 5 or len(b) < 5:
        return {"nA": len(a), "nB": len(b), "ks": np.nan, "pval": np.nan}
    res = ks_2samp(a, b)
    return {"nA": int(len(a)), "nB": int(len(b)), "ks": float(res.statistic), "pval": float(res.pvalue)}

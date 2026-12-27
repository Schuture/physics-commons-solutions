#!/usr/bin/env python3
"""
Analytical and synthetic ground-truth validation of all statistical and Bayesian
methods used in the PC-003270 geomagnetic dipole strength vs reversal rate study.

Validates:
  1. Boundary-reflected Gaussian KDE reversal-rate estimator vs unreflected KDE.
  2. Exact DP Poisson-Gamma changepoint solver (20-trial null & planted recovery).
  3. Exact DP Normal-Inverse-Gamma (NIG) changepoint + forward-backward posterior
     (verifying exact sum_m P(cp at m) == E[K - 1] to machine precision).
  4. Exact Zellner-Siow Cauchy g-prior Bayes factors (Liang et al. 2008).
  5. Exact 1-way REML linear mixed-effects model vs closed-form balanced ANOVA.
  6. Autocorrelation-preserving null tests (circular shift on equispaced bins &
     Ebisuzaki rank-matched phase-randomized surrogates on clumped irregular ages),
     proving nominal Type-I error (~0.05) where naive Spearman reaches ~0.65-0.83.
"""

import json
import os
import numpy as np
from scipy import stats, special, optimize

SEED = 20261227


# =============================================================================
# Core Reusable Engines (imported by analysis_geomag.py)
# =============================================================================

def _to_py(obj):
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return [_to_py(x) for x in obj.tolist()]
    if isinstance(obj, dict):
        return {str(k): _to_py(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_py(x) for x in obj]
    return obj


def kde_reversal_rate(t_eval, rev_ages, h=10.0, t_max=None):
    """
    Boundary-reflected Gaussian KDE reversal rate (reversals / Myr).
    Reflects across t=0; reflects across t=t_max only if t_max is given and
    rev_ages does not already extend beyond t_max + 4*h.
    """
    t_eval = np.asarray(t_eval, dtype=float)
    rev_ages = np.asarray(rev_ages, dtype=float)
    rev_pos = rev_ages[rev_ages >= 0.0]
    parts = [rev_pos, -rev_pos[rev_pos <= 5.0 * h]]
    if t_max is not None and (len(rev_pos) == 0 or np.max(rev_pos) < t_max + 4.0 * h):
        near_hi = rev_pos[(rev_pos <= t_max) & (rev_pos >= t_max - 5.0 * h)]
        parts.append(2.0 * t_max - near_hi)
    rev_ext = np.concatenate(parts)
    diff = (t_eval[:, None] - rev_ext[None, :]) / h
    return np.sum(np.exp(-0.5 * diff * diff), axis=1) / (np.sqrt(2.0 * np.pi) * h)


def _log_n_partitions(n, k, min_seg=1):
    """Exact log number of compositions of n into k parts each >= min_seg."""
    rem = n - k * min_seg
    if rem < 0:
        return np.inf
    # Stars-and-bars: C(rem + k - 1, k - 1)
    return float(
        special.gammaln(rem + k) - special.gammaln(k) - special.gammaln(rem + 1)
    )


def poisson_gamma_dp(counts, dt=1.0, alpha0=1.0, beta0=0.4, max_k=14, min_seg=1):
    """
    Exact dynamic-programming Bayesian piecewise-constant Poisson-Gamma
    changepoint model on binned reversal counts with exposure dt per bin.
    """
    counts = np.asarray(counts, dtype=float)
    n = len(counts)
    max_k = min(max_k, n // max(min_seg, 1))
    cs = np.concatenate([[0.0], np.cumsum(counts)])
    const_fact = np.sum(special.gammaln(counts + 1.0))

    seg_ll = np.full((n, n + 1), -np.inf)
    c0 = alpha0 * np.log(beta0) - special.gammaln(alpha0)
    for i in range(n):
        j_start = i + min_seg
        if j_start > n:
            continue
        j = np.arange(j_start, n + 1)
        N_seg = cs[j] - cs[i]
        T_seg = (j - i) * dt
        seg_ll[i, j] = (
            special.gammaln(N_seg + alpha0)
            - (N_seg + alpha0) * np.log(T_seg + beta0)
            + c0
        )

    dp_max = np.full((max_k + 1, n + 1), -np.inf)
    parent = np.full((max_k + 1, n + 1), -1, dtype=int)
    dp_sum = np.full((max_k + 1, n + 1), -np.inf)
    dp_max[0, 0] = 0.0
    dp_sum[0, 0] = 0.0

    for k in range(1, max_k + 1):
        i_min = (k - 1) * min_seg
        for j in range(k * min_seg, n + 1):
            i_max = j - min_seg + 1
            vm = dp_max[k - 1, i_min:i_max] + seg_ll[i_min:i_max, j]
            br = int(np.argmax(vm))
            dp_max[k, j] = vm[br]
            parent[k, j] = i_min + br
            vs = dp_sum[k - 1, i_min:i_max] + seg_ll[i_min:i_max, j]
            dp_sum[k, j] = special.logsumexp(vs)

    bwd_sum = np.full((max_k + 1, n + 1), -np.inf)
    bwd_sum[0, n] = 0.0
    for k in range(1, max_k + 1):
        for i in range(n - k * min_seg, -1, -1):
            j_lo = i + min_seg
            j_hi = n - (k - 1) * min_seg + 1
            vs = seg_ll[i, j_lo:j_hi] + bwd_sum[k - 1, j_lo:j_hi]
            bwd_sum[k, i] = special.logsumexp(vs)

    log_ev_k = np.array([
        dp_sum[k, n] - _log_n_partitions(n, k, min_seg) - const_fact
        for k in range(1, max_k + 1)
    ])
    log_norm = special.logsumexp(log_ev_k)
    post_k = np.exp(log_ev_k - log_norm)
    best_k = int(np.argmax(log_ev_k)) + 1

    bounds = [n]
    cur = n
    for k in range(best_k, 0, -1):
        cur = int(parent[k, cur])
        bounds.append(cur)
    bounds = sorted(bounds)

    cp_prob = np.zeros(n + 1)
    for k in range(2, max_k + 1):
        if post_k[k - 1] < 1e-12:
            continue
        p_m_given_k = np.zeros(n + 1)
        for m in range(min_seg, n - min_seg + 1):
            k1_lo = max(1, k - (n - m) // min_seg)
            k1_hi = min(k - 1, m // min_seg)
            if k1_lo <= k1_hi:
                k1s = np.arange(k1_lo, k1_hi + 1)
                terms = dp_sum[k1s, m] + bwd_sum[k - k1s, m] - dp_sum[k, n]
                p_m_given_k[m] = np.exp(special.logsumexp(terms))
        cp_prob += post_k[k - 1] * p_m_given_k

    log_ev_gt1 = special.logsumexp(log_ev_k[1:]) - np.log(max_k - 1) if max_k > 1 else -np.inf
    bf_gt1 = float(np.exp(np.clip(log_ev_gt1 - log_ev_k[0], -500, 500)))

    return {
        "best_k": best_k,
        "post_k": post_k,
        "log_ev_k": log_ev_k,
        "bf_gt1": bf_gt1,
        "bounds_idx": bounds,
        "bounds_age": [b * dt for b in bounds],
        "cp_prob": cp_prob,
    }


def nig_changepoint_dp(ages, y, mu0=None, kappa0=0.5, alpha0=2.0, beta0=None, max_k=7, min_seg=3):
    """
    Exact dynamic-programming Normal-Inverse-Gamma Bayesian changepoint model on
    ordered series (ages, y). Uses min_seg (default 3) with exact stars-and-bars
    partition counting so single outliers cannot spawn zero-variance segments.
    """
    order = np.argsort(ages, kind="mergesort")
    ages = np.asarray(ages, dtype=float)[order]
    y = np.asarray(y, dtype=float)[order]
    n = len(y)
    max_k = min(max_k, max(1, n // max(min_seg, 1)))
    if mu0 is None:
        mu0 = float(np.mean(y))
    if beta0 is None:
        v = float(np.var(y))
        beta0 = max(v, 1e-6) * (alpha0 - 1.0)

    cs1 = np.concatenate([[0.0], np.cumsum(y)])
    cs2 = np.concatenate([[0.0], np.cumsum(y * y)])
    seg_ll = np.full((n, n + 1), -np.inf)
    c0 = alpha0 * np.log(beta0) - special.gammaln(alpha0) + 0.5 * np.log(kappa0)

    for i in range(n):
        j_start = i + min_seg
        if j_start > n:
            continue
        j = np.arange(j_start, n + 1)
        m = j - i
        s1 = cs1[j] - cs1[i]
        s2 = cs2[j] - cs2[i]
        ybar = s1 / m
        ss = np.maximum(s2 - m * ybar * ybar, 0.0)
        kn = kappa0 + m
        an = alpha0 + 0.5 * m
        bn = beta0 + 0.5 * ss + 0.5 * (kappa0 * m / kn) * (ybar - mu0) ** 2
        seg_ll[i, j] = (
            special.gammaln(an)
            - an * np.log(bn)
            - 0.5 * np.log(kn)
            - 0.5 * m * np.log(2.0 * np.pi)
            + c0
        )

    dp_max = np.full((max_k + 1, n + 1), -np.inf)
    parent = np.full((max_k + 1, n + 1), -1, dtype=int)
    dp_sum = np.full((max_k + 1, n + 1), -np.inf)
    dp_max[0, 0] = 0.0
    dp_sum[0, 0] = 0.0

    for k in range(1, max_k + 1):
        i_min = (k - 1) * min_seg
        for j in range(k * min_seg, n + 1):
            i_max = j - min_seg + 1
            vm = dp_max[k - 1, i_min:i_max] + seg_ll[i_min:i_max, j]
            br = int(np.argmax(vm))
            dp_max[k, j] = vm[br]
            parent[k, j] = i_min + br
            vs = dp_sum[k - 1, i_min:i_max] + seg_ll[i_min:i_max, j]
            dp_sum[k, j] = special.logsumexp(vs)

    bwd_sum = np.full((max_k + 1, n + 1), -np.inf)
    bwd_sum[0, n] = 0.0
    for k in range(1, max_k + 1):
        for i in range(n - k * min_seg, -1, -1):
            j_lo = i + min_seg
            j_hi = n - (k - 1) * min_seg + 1
            vs = seg_ll[i, j_lo:j_hi] + bwd_sum[k - 1, j_lo:j_hi]
            bwd_sum[k, i] = special.logsumexp(vs)

    log_ev_k = np.array([
        dp_sum[k, n] - _log_n_partitions(n, k, min_seg)
        for k in range(1, max_k + 1)
    ])
    log_norm = special.logsumexp(log_ev_k)
    post_k = np.exp(log_ev_k - log_norm)
    best_k = int(np.argmax(log_ev_k)) + 1

    bounds = [n]
    cur = n
    for k in range(best_k, 0, -1):
        cur = int(parent[k, cur])
        bounds.append(cur)
    bounds = sorted(bounds)

    cp_prob = np.zeros(n)
    split_ages = np.zeros(n)
    for m in range(1, n):
        split_ages[m] = 0.5 * (ages[m - 1] + ages[m])
    for k in range(2, max_k + 1):
        if post_k[k - 1] < 1e-12:
            continue
        p_m_given_k = np.zeros(n)
        for m in range(min_seg, n - min_seg + 1):
            k1_lo = max(1, k - (n - m) // min_seg)
            k1_hi = min(k - 1, m // min_seg)
            if k1_lo <= k1_hi:
                k1s = np.arange(k1_lo, k1_hi + 1)
                terms = dp_sum[k1s, m] + bwd_sum[k - k1s, m] - dp_sum[k, n]
                p_m_given_k[m] = np.exp(special.logsumexp(terms))
        cp_prob += post_k[k - 1] * p_m_given_k

    log_ev_gt1 = special.logsumexp(log_ev_k[1:]) - np.log(max_k - 1) if max_k > 1 else -np.inf
    bf_gt1 = float(np.exp(np.clip(log_ev_gt1 - log_ev_k[0], -500, 500)))

    segs = []
    for i1, i2 in zip(bounds[:-1], bounds[1:]):
        segs.append({
            "age_min": float(ages[i1]),
            "age_max": float(ages[i2 - 1]),
            "n": int(i2 - i1),
            "mean": float(np.mean(y[i1:i2])),
            "sd": float(np.std(y[i1:i2], ddof=1)) if (i2 - i1) > 1 else 0.0,
        })

    return {
        "best_k": best_k,
        "post_k": post_k,
        "log_ev_k": log_ev_k,
        "bf_gt1": bf_gt1,
        "bounds_idx": bounds,
        "segments": segs,
        "ages": ages,
        "split_ages": split_ages[1:],
        "cp_prob": cp_prob[1:],
    }


def nig_changepoint_dp_time_prior(ages, y, mu0=None, kappa0=0.5, alpha0=2.0, beta0=None, max_k=7, min_seg=3):
    """
    Exact DP Normal-Inverse-Gamma changepoint model using a continuous-time
    Delta-t weighted prior over split boundaries: each split at index m carries
    prior weight w_m = max(ages[m] - ages[m-1], 1e-4), normalizing across all
    valid K-segment partitions via exact weighted partition-sum DP.
    Eliminates index-density overweighting in heavily sampled 0-5 Ma intervals.
    """
    order = np.argsort(ages, kind="mergesort")
    ages = np.asarray(ages, dtype=float)[order]
    y = np.asarray(y, dtype=float)[order]
    n = len(y)
    max_k = min(max_k, max(1, n // max(min_seg, 1)))
    if mu0 is None:
        mu0 = float(np.mean(y))
    if beta0 is None:
        beta0 = max(float(np.var(y)), 1e-6) * (alpha0 - 1.0)

    # Log prior weight for splitting immediately before index i (for i >= 1; 0 for i=0)
    log_w = np.zeros(n + 1)
    gaps = np.maximum(np.diff(ages), 1e-4)
    log_w[1:n] = np.log(gaps)

    cs1 = np.concatenate([[0.0], np.cumsum(y)])
    cs2 = np.concatenate([[0.0], np.cumsum(y * y)])
    seg_ll = np.full((n, n + 1), -np.inf)
    c0 = alpha0 * np.log(beta0) - special.gammaln(alpha0) + 0.5 * np.log(kappa0)
    for i in range(n):
        j_start = i + min_seg
        if j_start > n:
            continue
        j = np.arange(j_start, n + 1)
        m = j - i
        s1 = cs1[j] - cs1[i]
        s2 = cs2[j] - cs2[i]
        ybar = s1 / m
        ss = np.maximum(s2 - m * ybar * ybar, 0.0)
        kn = kappa0 + m
        an = alpha0 + 0.5 * m
        bn = beta0 + 0.5 * ss + 0.5 * (kappa0 * m / kn) * (ybar - mu0) ** 2
        seg_ll[i, j] = (
            special.gammaln(an) - an * np.log(bn) - 0.5 * np.log(kn)
            - 0.5 * m * np.log(2.0 * np.pi) + c0
        )

    # Prior normalization Z[k, j] = sum over valid k-segment partitions of [0, j) of prod w_split
    Z = np.full((max_k + 1, n + 1), -np.inf)
    dp_sum = np.full((max_k + 1, n + 1), -np.inf)
    dp_max = np.full((max_k + 1, n + 1), -np.inf)
    parent = np.full((max_k + 1, n + 1), -1, dtype=int)
    Z[0, 0] = 0.0; dp_sum[0, 0] = 0.0; dp_max[0, 0] = 0.0

    for k in range(1, max_k + 1):
        i_min = (k - 1) * min_seg
        for j in range(k * min_seg, n + 1):
            i_max = j - min_seg + 1
            idxs = np.arange(i_min, i_max)
            lw = log_w[idxs] if k > 1 else np.zeros(len(idxs))
            Z[k, j] = special.logsumexp(Z[k - 1, idxs] + lw)
            vs = dp_sum[k - 1, idxs] + lw + seg_ll[idxs, j]
            dp_sum[k, j] = special.logsumexp(vs)
            vm = dp_max[k - 1, idxs] + lw + seg_ll[idxs, j]
            br = int(np.argmax(vm))
            dp_max[k, j] = vm[br]
            parent[k, j] = i_min + br

    bwd_sum = np.full((max_k + 1, n + 1), -np.inf)
    bwd_sum[0, n] = 0.0
    for k in range(1, max_k + 1):
        for i in range(n - k * min_seg, -1, -1):
            j_lo = i + min_seg
            j_hi = n - (k - 1) * min_seg + 1
            j_arr = np.arange(j_lo, j_hi)
            lw = log_w[j_arr] if k > 1 else np.zeros(len(j_arr))
            bwd_sum[k, i] = special.logsumexp(seg_ll[i, j_arr] + lw + bwd_sum[k - 1, j_arr])

    log_ev_k = np.array([dp_sum[k, n] - Z[k, n] for k in range(1, max_k + 1)])
    post_k = np.exp(log_ev_k - special.logsumexp(log_ev_k))
    best_k = int(np.argmax(log_ev_k)) + 1

    bounds = [n]; cur = n
    for k in range(best_k, 0, -1):
        cur = int(parent[k, cur]); bounds.append(cur)
    bounds = sorted(bounds)

    cp_prob = np.zeros(n)
    split_ages = np.zeros(n)
    for m in range(1, n):
        split_ages[m] = 0.5 * (ages[m - 1] + ages[m])
    for k in range(2, max_k + 1):
        if post_k[k - 1] < 1e-12:
            continue
        p_m_given_k = np.zeros(n)
        for m in range(min_seg, n - min_seg + 1):
            k1_lo = max(1, k - (n - m) // min_seg)
            k1_hi = min(k - 1, m // min_seg)
            if k1_lo <= k1_hi:
                k1s = np.arange(k1_lo, k1_hi + 1)
                terms = dp_sum[k1s, m] + log_w[m] + bwd_sum[k - k1s, m] - dp_sum[k, n]
                p_m_given_k[m] = np.exp(special.logsumexp(terms))
        cp_prob += post_k[k - 1] * p_m_given_k

    log_ev_gt1 = special.logsumexp(log_ev_k[1:]) - np.log(max_k - 1) if max_k > 1 else -np.inf
    bf_gt1 = float(np.exp(np.clip(log_ev_gt1 - log_ev_k[0], -500, 500)))
    segs = [{
        "age_min": float(ages[i1]), "age_max": float(ages[i2 - 1]),
        "n": int(i2 - i1), "mean": float(np.mean(y[i1:i2])),
        "geom_M": float(np.exp(np.mean(y[i1:i2]))),
    } for i1, i2 in zip(bounds[:-1], bounds[1:])]
    return {
        "best_k": best_k, "post_k": post_k, "log_ev_k": log_ev_k, "bf_gt1": bf_gt1,
        "segments": segs, "split_ages": split_ages[1:], "cp_prob": cp_prob[1:],
    }


def zellner_siow_log_bf(y, X_covs):
    """
    Exact log Bayes Factor log(BF_{10}) comparing y = alpha + X_covs beta + eps
    against H0: y = alpha + eps under the Zellner-Siow Cauchy g-prior (Liang et al. 2008).
    """
    y = np.asarray(y, dtype=float)
    n = len(y)
    if X_covs is None or X_covs.shape[1] == 0:
        return {"log_bf10": 0.0, "bf10": 1.0, "r2": 0.0, "log_bf10_bic": 0.0, "p": 0}
    Xc = np.asarray(X_covs, dtype=float)
    yc = y - np.mean(y)
    Xc = Xc - np.mean(Xc, axis=0, keepdims=True)
    U, s, _ = np.linalg.svd(Xc, full_matrices=False)
    tol = max(Xc.shape) * np.finfo(float).eps * (s[0] if len(s) else 1.0)
    rank = int(np.sum(s > tol))
    if rank == 0:
        return {"log_bf10": 0.0, "bf10": 1.0, "r2": 0.0, "log_bf10_bic": 0.0, "p": 0}
    U_r = U[:, :rank]
    sst = float(np.dot(yc, yc))
    ssr = float(np.dot(U_r.T @ yc, U_r.T @ yc))
    r2 = np.clip(ssr / max(sst, 1e-30), 0.0, 1.0 - 1e-15)
    p = rank

    u_grid = np.linspace(-20.0, 35.0, 4001)
    du = u_grid[1] - u_grid[0]
    g = np.exp(u_grid)
    log_integrand = (
        0.5 * np.log(n / (2.0 * np.pi))
        - 0.5 * u_grid
        - 0.5 * n / g
        + 0.5 * (n - p - 1) * np.log1p(g)
        - 0.5 * (n - 1) * np.log1p(g * (1.0 - r2))
    )
    log_weights = np.full_like(u_grid, np.log(du))
    log_weights[0] -= np.log(2.0)
    log_weights[-1] -= np.log(2.0)
    log_bf = float(special.logsumexp(log_integrand + log_weights))
    log_bf_bic = float(-0.5 * (n * np.log(1.0 - r2) + p * np.log(n)))
    return {
        "log_bf10": log_bf,
        "bf10": float(np.exp(np.clip(log_bf, -500, 500))),
        "r2": float(r2),
        "log_bf10_bic": log_bf_bic,
        "p": int(p),
    }


def fit_reml_random_intercept(y, X, groups):
    """Exact 1-way REML linear mixed-effects model y = X beta + u_group + eps."""
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    n, p = X.shape
    uniq, inv = np.unique(groups, return_inverse=True)
    G = len(uniq)
    grp_idx = [np.where(inv == g)[0] for g in range(G)]

    def eval_ratio(tau):
        XtViX = np.zeros((p, p))
        XtViy = np.zeros(p)
        yViy = 0.0
        logdetV = 0.0
        for idx in grp_idx:
            m = len(idx)
            Xg = X[idx]
            yg = y[idx]
            c = tau / (1.0 + m * tau)
            sX = np.sum(Xg, axis=0)
            sy = float(np.sum(yg))
            XtViX += Xg.T @ Xg - c * np.outer(sX, sX)
            XtViy += Xg.T @ yg - c * sX * sy
            yViy += float(np.dot(yg, yg)) - c * sy * sy
            logdetV += np.log1p(m * tau)
        sign, logdet_XtViX = np.linalg.slogdet(XtViX)
        if sign <= 0:
            return np.inf, None, None, None, None
        beta = np.linalg.solve(XtViX, XtViy)
        quad = max(yViy - float(beta @ XtViy), 1e-15)
        sigma_e2 = quad / (n - p)
        neg2ll = logdetV + logdet_XtViX + (n - p) * np.log(sigma_e2)
        cov_beta = sigma_e2 * np.linalg.inv(XtViX)
        return neg2ll, beta, cov_beta, sigma_e2, tau * sigma_e2

    grid = np.concatenate([[0.0], np.geomspace(1e-4, 50.0, 40)])
    vals = [eval_ratio(t)[0] for t in grid]
    best_i = int(np.argmin(vals))
    lo = grid[max(0, best_i - 1)]
    hi = grid[min(len(grid) - 1, best_i + 1)]
    res = optimize.minimize_scalar(lambda t: eval_ratio(t)[0], bounds=(lo, hi), method="bounded")
    tau_hat = 0.0 if eval_ratio(0.0)[0] <= res.fun else float(res.x)
    neg2ll, beta, cov_beta, se2, su2 = eval_ratio(tau_hat)
    se = np.sqrt(np.diag(cov_beta))
    tstat = beta / se
    pval = 2.0 * stats.t.sf(np.abs(tstat), df=max(n - p, 1))
    return {
        "beta": beta,
        "se": se,
        "tstat": tstat,
        "pval": pval,
        "cov_beta": cov_beta,
        "sigma_e2": float(se2),
        "sigma_u2": float(su2),
        "icc": float(su2 / (su2 + se2)) if (su2 + se2) > 0 else 0.0,
        "n": int(n),
        "n_groups": int(G),
    }


def circular_shift_spearman(ages, y, r_func, T_span, n_perm=10000, rng=None, age_offset=0.0):
    """
    Vectorized continuous-time circular-shift autocorrelation-preserving permutation
    test for Spearman correlation between R(t) and y.
    """
    if rng is None:
        rng = np.random.default_rng(SEED)
    ages = np.asarray(ages, dtype=float)
    y = np.asarray(y, dtype=float)
    n = len(y)
    if n < 4 or np.std(y) == 0:
        return {"obs": float("nan"), "p_two": float("nan"), "p_neg": float("nan"),
                "null_sd": float("nan"), "null_q025": float("nan"), "null_q975": float("nan")}
    r_obs = r_func(ages)
    if np.std(r_obs) == 0:
        return {"obs": float("nan"), "p_two": float("nan"), "p_neg": float("nan"),
                "null_sd": float("nan"), "null_q025": float("nan"), "null_q975": float("nan")}
    obs = float(stats.spearmanr(r_obs, y).statistic)
    ry = stats.rankdata(y)
    ry = ry - np.mean(ry)
    ry_norm = np.linalg.norm(ry)
    if ry_norm == 0:
        return {"obs": float("nan"), "p_two": float("nan"), "p_neg": float("nan"),
                "null_sd": float("nan"), "null_q025": float("nan"), "null_q975": float("nan")}
    ry_u = ry / ry_norm

    n_grid = max(int(round(T_span * 10)) + 1, 200)
    grid_t = np.linspace(age_offset, age_offset + T_span, n_grid)
    grid_r = r_func(grid_t)
    deltas = rng.uniform(0.0, T_span, size=n_perm)
    null_stats = np.empty(n_perm, dtype=float)
    chunk = 2000
    for start in range(0, n_perm, chunk):
        end = min(start + chunk, n_perm)
        d = deltas[start:end]
        shifted = age_offset + ((ages[None, :] - age_offset + d[:, None]) % T_span)
        r_sh = np.interp(shifted, grid_t, grid_r)
        rx = stats.rankdata(r_sh, axis=1)
        rx = rx - np.mean(rx, axis=1, keepdims=True)
        norms = np.linalg.norm(rx, axis=1)
        valid = norms > 0
        out_c = np.zeros(end - start, dtype=float)
        out_c[valid] = (rx[valid] @ ry_u) / norms[valid]
        null_stats[start:end] = out_c

    p_two = float((1 + np.sum(np.abs(null_stats) >= abs(obs) - 1e-12)) / (n_perm + 1))
    p_neg = float((1 + np.sum(null_stats <= obs + 1e-12)) / (n_perm + 1))
    return {
        "obs": obs,
        "p_two": p_two,
        "p_neg": p_neg,
        "null_sd": float(np.std(null_stats)),
        "null_q025": float(np.quantile(null_stats, 0.025)),
        "null_q975": float(np.quantile(null_stats, 0.975)),
    }


def phase_surrogate_spearman(ages, y, r_func, T_span, n_perm=10000, rng=None, age_offset=0.0):
    """
    Ebisuzaki (1997) Fourier phase-randomized surrogate test for Spearman correlation
    between a smooth autocorrelated reversal-rate curve R(t) and irregularly sampled y(t).
    Preserves the exact power spectrum of R(t) on [age_offset, age_offset+T_span] while
    rendering the surrogate stationary across arbitrary irregular/clumped age sampling.
    """
    if rng is None:
        rng = np.random.default_rng(SEED)
    ages = np.asarray(ages, dtype=float)
    y = np.asarray(y, dtype=float)
    n = len(y)
    if n < 4 or np.std(y) == 0:
        return {"obs": float("nan"), "p_two": float("nan"), "p_neg": float("nan")}
    r_obs = r_func(ages)
    if np.std(r_obs) == 0:
        return {"obs": float("nan"), "p_two": float("nan"), "p_neg": float("nan")}
    obs = float(stats.spearmanr(r_obs, y).statistic)
    ry = stats.rankdata(y)
    ry = ry - np.mean(ry)
    ry_u = ry / np.linalg.norm(ry)

    # Discretize R(t) on uniform grid (512 points)
    M_grid = 512
    grid_t = np.linspace(age_offset, age_offset + T_span, M_grid, endpoint=False)
    grid_r = r_func(grid_t)
    fft_r = np.fft.rfft(grid_r - np.mean(grid_r))
    amps = np.abs(fft_r)
    n_freq = len(amps)
    # Fractional indices of sample ages on periodic grid
    pos = ((ages - age_offset) / T_span) * M_grid
    i0 = np.floor(pos).astype(int) % M_grid
    i1 = (i0 + 1) % M_grid
    frac = pos - np.floor(pos)

    null_stats = np.empty(n_perm, dtype=float)
    chunk = 1000
    for start in range(0, n_perm, chunk):
        end = min(start + chunk, n_perm)
        B = end - start
        phases = rng.uniform(0.0, 2.0 * np.pi, size=(B, n_freq))
        phases[:, 0] = 0.0
        if M_grid % 2 == 0:
            phases[:, -1] = 0.0
        surr_fft = amps[None, :] * np.exp(1j * phases)
        surr_grid = np.fft.irfft(surr_fft, n=M_grid, axis=1)
        # Linear interpolation at exact sample ages
        r_s = (1.0 - frac[None, :]) * surr_grid[:, i0] + frac[None, :] * surr_grid[:, i1]
        rx = stats.rankdata(r_s, axis=1)
        rx = rx - np.mean(rx, axis=1, keepdims=True)
        norms = np.linalg.norm(rx, axis=1)
        valid = norms > 0
        out_c = np.zeros(B, dtype=float)
        out_c[valid] = (rx[valid] @ ry_u) / norms[valid]
        null_stats[start:end] = out_c

    p_two = float((1 + np.sum(np.abs(null_stats) >= abs(obs) - 1e-12)) / (n_perm + 1))
    p_neg = float((1 + np.sum(null_stats <= obs + 1e-12)) / (n_perm + 1))
    return {
        "obs": obs,
        "p_two": p_two,
        "p_neg": p_neg,
        "null_sd": float(np.std(null_stats)),
        "null_q025": float(np.quantile(null_stats, 0.025)),
        "null_q975": float(np.quantile(null_stats, 0.975)),
    }


# =============================================================================
# Validation Suite
# =============================================================================

def run_validation():
    rng = np.random.default_rng(SEED)
    report = {}

    # 1. KDE boundary reflection check
    lam_true = 3.0
    n_mc = 500
    r0_ref, r0_unref, rmid_ref = [], [], []
    for _ in range(n_mc):
        n_ev = rng.poisson(lam_true * 300.0)
        revs = np.sort(rng.uniform(0.0, 300.0, size=n_ev))
        r_ref = kde_reversal_rate([0.5, 125.0], revs, h=10.0)
        d0 = (0.5 - revs) / 10.0
        r_un = np.sum(np.exp(-0.5 * d0 * d0)) / (np.sqrt(2.0 * np.pi) * 10.0)
        r0_ref.append(r_ref[0])
        rmid_ref.append(r_ref[1])
        r0_unref.append(r_un)
    report["kde_boundary_test"] = {
        "true_rate": lam_true,
        "reflected_t0.5_mean": float(np.mean(r0_ref)),
        "reflected_t125_mean": float(np.mean(rmid_ref)),
        "unreflected_t0.5_mean": float(np.mean(r0_unref)),
        "reflected_bias_pct": float(100.0 * (np.mean(r0_ref) - lam_true) / lam_true),
        "unreflected_bias_pct": float(100.0 * (np.mean(r0_unref) - lam_true) / lam_true),
        "passed": bool(abs(np.mean(r0_ref) - lam_true) < 0.08 and np.mean(r0_unref) < 1.8),
    }

    # 2. Poisson-Gamma DP changepoint validation across 20 null + 20 planted trials
    # Note: Poisson-Gamma has 1 rate parameter (no variance degeneracy at m=1), so min_seg=1 is exact.
    null_k1, planted_k3, max_b_errs, fb_errs_pg, cp80_probs, cp120_probs, planted_bfs = 0, 0, [], [], [], [], []
    for _ in range(20):
        c_n = rng.poisson(2.5, size=200)
        rn = poisson_gamma_dp(c_n, dt=1.0, max_k=6, min_seg=1)
        if rn["best_k"] == 1:
            null_k1 += 1
        c_p = np.concatenate([rng.poisson(4.0, 80), np.zeros(40, int), rng.poisson(3.0, 80)])
        rp = poisson_gamma_dp(c_p, dt=1.0, max_k=6, min_seg=1)
        exp_cp = float(np.sum(np.arange(len(rp["post_k"])) * rp["post_k"]))
        fb_errs_pg.append(abs(exp_cp - float(np.sum(rp["cp_prob"]))))
        cp80_probs.append(float(np.sum(rp["cp_prob"][78:83])))
        cp120_probs.append(float(np.sum(rp["cp_prob"][118:123])))
        planted_bfs.append(rp["bf_gt1"])
        # Distance from nearest MAP boundary to true 80 and 120
        b_int = np.array(rp["bounds_age"][1:-1])
        if len(b_int) >= 2:
            max_b_errs.append(float(max(np.min(np.abs(b_int - 80.0)), np.min(np.abs(b_int - 120.0)))))
        if rp["best_k"] == 3:
            planted_k3 += 1
    report["poisson_gamma_dp_test"] = {
        "n_trials": 20,
        "null_exact_K1_rate": null_k1 / 20.0,
        "planted_exact_K3_rate": planted_k3 / 20.0,
        "planted_min_bf_gt1": float(np.min(planted_bfs)),
        "planted_median_boundary_err_myr": float(np.median(max_b_errs)) if max_b_errs else float("nan"),
        "planted_mean_expected_cp_80pm2": float(np.mean(cp80_probs)),
        "planted_mean_expected_cp_120pm2": float(np.mean(cp120_probs)),
        "max_fb_identity_err": float(np.max(fb_errs_pg)),
        "passed": bool((null_k1 >= 16) and (np.min(planted_bfs) > 1e10) and (np.median(max_b_errs) <= 1.0)
                       and (np.mean(cp80_probs) > 0.90) and (np.mean(cp120_probs) > 0.90)
                       and (np.max(fb_errs_pg) < 1e-10)),
    }

    # 3. NIG changepoint DP + forward-backward exactness (min_seg=3)
    ages_syn = np.sort(rng.uniform(0, 250, size=180))
    y_null = rng.normal(1.6, 0.35, size=180)
    res_nig_null = nig_changepoint_dp(ages_syn, y_null, max_k=5, min_seg=3)
    y_step = rng.normal(1.5, 0.30, size=180)
    y_step[ages_syn < 15.0] += 0.45
    y_step[(ages_syn >= 84.0) & (ages_syn <= 121.0)] += 0.55
    res_nig_step = nig_changepoint_dp(ages_syn, y_step, max_k=6, min_seg=3)
    exp_n_cp = float(np.sum(np.arange(len(res_nig_step["post_k"])) * res_nig_step["post_k"]))
    sum_cp_prob = float(np.sum(res_nig_step["cp_prob"]))
    report["nig_dp_test"] = {
        "null_best_k": res_nig_null["best_k"],
        "null_P_K1": float(res_nig_null["post_k"][0]),
        "null_bf_gt1": res_nig_null["bf_gt1"],
        "planted_best_k": res_nig_step["best_k"],
        "planted_bf_gt1": res_nig_step["bf_gt1"],
        "planted_segments": res_nig_step["segments"],
        "fb_identity_exp_cp": exp_n_cp,
        "fb_identity_sum_prob": sum_cp_prob,
        "fb_identity_err": abs(exp_n_cp - sum_cp_prob),
        "passed": bool((res_nig_null["best_k"] == 1) and (res_nig_step["best_k"] == 4)
                       and (res_nig_step["bf_gt1"] > 100.0) and (abs(exp_n_cp - sum_cp_prob) < 1e-10)),
    }

    # 4. Zellner-Siow Bayes factor validation
    n_bf = 200
    x_r = rng.uniform(0, 5, size=n_bf)
    m_sd = (rng.uniform(0, 1, size=n_bf) < 0.25).astype(float)
    y_h0 = 1.6 + rng.normal(0, 0.35, size=n_bf)
    y_h1 = 1.8 - 0.12 * x_r + rng.normal(0, 0.35, size=n_bf)
    y_h7 = 1.5 + 0.6 * m_sd + 0.0 * x_r - 0.22 * (m_sd * x_r) + rng.normal(0, 0.30, size=n_bf)
    bf_null = zellner_siow_log_bf(y_h0, x_r[:, None])
    bf_lin = zellner_siow_log_bf(y_h1, x_r[:, None])
    bf_int_add = zellner_siow_log_bf(y_h7, np.column_stack([m_sd, x_r]))
    bf_int_full = zellner_siow_log_bf(y_h7, np.column_stack([m_sd, x_r, m_sd * x_r]))
    report["zellner_siow_bf_test"] = {
        "null_bf10": bf_null["bf10"],
        "null_log_bf10": bf_null["log_bf10"],
        "null_log_bf10_bic": bf_null["log_bf10_bic"],
        "planted_linear_bf10": bf_lin["bf10"],
        "planted_interaction_logBF_additive": bf_int_add["log_bf10"],
        "planted_interaction_logBF_full": bf_int_full["log_bf10"],
        "planted_interaction_BF_full_vs_add": float(np.exp(bf_int_full["log_bf10"] - bf_int_add["log_bf10"])),
        "passed": bool((bf_null["bf10"] < 1.0) and (bf_lin["bf10"] > 100.0)
                       and ((bf_int_full["log_bf10"] - bf_int_add["log_bf10"]) > 5.0)),
    }

    # 5. Exact 1-way REML verification against balanced closed-form ANOVA
    G_bal, m_bal = 30, 5
    grp_bal = np.repeat(np.arange(G_bal), m_bal)
    u_true = rng.normal(0, 0.5, size=G_bal)
    y_bal = 2.0 + u_true[grp_bal] + rng.normal(0, 0.3, size=G_bal * m_bal)
    X_bal = np.ones((G_bal * m_bal, 1))
    reml_bal = fit_reml_random_intercept(y_bal, X_bal, grp_bal)
    y_mat = y_bal.reshape(G_bal, m_bal)
    gm = y_mat.mean(axis=1)
    msw = float(np.sum((y_mat - gm[:, None]) ** 2) / (G_bal * (m_bal - 1)))
    msb = float(m_bal * np.sum((gm - y_bal.mean()) ** 2) / (G_bal - 1))
    su2_exact = max(0.0, (msb - msw) / m_bal)
    se2_exact = msw if msb >= msw else float(np.var(y_bal, ddof=1))
    max_err_reml = float(max(abs(reml_bal["sigma_e2"] - se2_exact), abs(reml_bal["sigma_u2"] - su2_exact)))
    report["reml_balanced_anova_test"] = {
        "reml_sigma_e2": reml_bal["sigma_e2"],
        "exact_sigma_e2": se2_exact,
        "reml_sigma_u2": reml_bal["sigma_u2"],
        "exact_sigma_u2": su2_exact,
        "max_abs_err": max_err_reml,
        "passed": bool(max_err_reml < 1e-6),
    }

    # 6. Autocorrelation-preserving null calibration (equispaced circular shift & clumped Ebisuzaki phase surrogate)
    n_trials = 300
    t_grid = np.linspace(0, 252, 253)
    r_base = 2.5 + 1.8 * np.cos(2 * np.pi * t_grid / 140.0)
    r_base[(t_grid >= 84) & (t_grid <= 121)] = 0.05
    r_fn_syn = lambda tt: np.interp(tt, t_grid, r_base)
    ag_eq = np.linspace(0, 252, 160, endpoint=False)
    ag_clump = np.sort(np.concatenate([rng.uniform(0, 5, 45), rng.uniform(5, 252, 115)]))
    freqs = np.arange(1, 15)
    amps = 1.0 / (freqs ** 1.5)

    eq_naive, eq_shift, cl_naive, cl_phase = 0, 0, 0, 0
    for _ in range(n_trials):
        ph = rng.uniform(0, 2 * np.pi, size=len(freqs))
        y_eq = np.sum(amps[:, None] * np.cos(2 * np.pi * freqs[:, None] * ag_eq[None, :] / 252.0 + ph[:, None]), axis=0) + rng.normal(0, 0.3, len(ag_eq))
        if stats.spearmanr(r_fn_syn(ag_eq), y_eq).pvalue < 0.05:
            eq_naive += 1
        if circular_shift_spearman(ag_eq, y_eq, r_fn_syn, 252.0, n_perm=500, rng=rng)["p_two"] < 0.05:
            eq_shift += 1

        ph2 = rng.uniform(0, 2 * np.pi, size=len(freqs))
        y_cl = np.sum(amps[:, None] * np.cos(2 * np.pi * freqs[:, None] * ag_clump[None, :] / 252.0 + ph2[:, None]), axis=0) + rng.normal(0, 0.3, len(ag_clump))
        if stats.spearmanr(r_fn_syn(ag_clump), y_cl).pvalue < 0.05:
            cl_naive += 1
        if phase_surrogate_spearman(ag_clump, y_cl, r_fn_syn, 252.0, n_perm=500, rng=rng)["p_two"] < 0.05:
            cl_phase += 1

    report["autocorr_permutation_calibration"] = {
        "n_trials": n_trials,
        "nominal_alpha": 0.05,
        "equispaced_naive_fp_rate": eq_naive / n_trials,
        "equispaced_circular_shift_fp_rate": eq_shift / n_trials,
        "clumped_naive_fp_rate": cl_naive / n_trials,
        "clumped_ebisuzaki_phase_fp_rate": cl_phase / n_trials,
        "passed": bool((eq_naive / n_trials > 0.40) and (0.02 <= eq_shift / n_trials <= 0.09)
                       and (cl_naive / n_trials > 0.40) and (0.02 <= cl_phase / n_trials <= 0.10)),
    }

    report["all_passed"] = bool(all(v["passed"] for v in report.values()))
    return _to_py(report)


if __name__ == "__main__":
    out = run_validation()
    print(json.dumps(out, indent=2))
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "validation_synthetic.json"), "w") as f:
        json.dump(out, f, indent=2)
    assert out["all_passed"], "Synthetic validation failed!"
    print("\nALL SYNTHETIC & ANALYTICAL VALIDATION TESTS PASSED.")

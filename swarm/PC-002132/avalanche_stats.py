#!/usr/bin/env python3
"""Discrete avalanche statistics: MLE, historical CDF diagnostic, bootstrap GoF, normalized LLR,
truncated power-law window detection, cutoff extraction, and crackling test.
"""
import numpy as np
from scipy.optimize import minimize_scalar, minimize
from scipy.special import zeta, gammaln
from scipy.stats import norm, chi2


def _unique_counts(x):
    vals, cnts = np.unique(x, return_counts=True)
    return vals.astype(np.float64), cnts.astype(np.float64)


def _hurwitz_norm(alpha, xmin, xmax=None):
    """Normalization sum_{k=xmin}^{xmax} k^{-alpha} (exact for finite xmax, Hurwitz zeta for inf)."""
    if xmax is None:
        return float(zeta(alpha, xmin))
    # Exact sum for small range; Euler-Maclaurin / zeta difference for large range
    if xmax - xmin <= 50000:
        ks = np.arange(xmin, xmax + 1, dtype=np.float64)
        return float(np.sum(ks ** (-alpha)))
    return float(zeta(alpha, xmin) - zeta(alpha, xmax + 1))


def _disc_pl_logpmf(vals, alpha, xmin, xmax=None):
    Z = _hurwitz_norm(alpha, xmin, xmax)
    if Z <= 0 or not np.isfinite(Z):
        return np.full_like(vals, -np.inf)
    return -alpha * np.log(vals) - np.log(Z)


def fit_discrete_pl(x, xmin=1, xmax=None):
    """Exact discrete power-law MLE on [xmin, xmax] (or [xmin, inf))."""
    mask = x >= xmin if xmax is None else (x >= xmin) & (x <= xmax)
    xt = x[mask]
    n = len(xt)
    if n < 10:
        return {"alpha": np.nan, "n": n, "ll": np.nan, "ks": np.nan, "xmin": xmin, "xmax": xmax}
    vals, cnts = _unique_counts(xt)
    sum_log = float(np.sum(cnts * np.log(vals)))

    def nll(alpha):
        if xmax is None and alpha <= 1.0005:
            return 1e30
        if xmax is not None and (alpha <= -2.0 or alpha >= 10.0):
            return 1e30
        # Compute log Z stably for alpha <= 0 or > 1
        if xmax is None:
            Z = float(zeta(alpha, xmin))
            if not np.isfinite(Z) or Z <= 0:
                return 1e30
            logZ = np.log(Z)
        else:
            if xmax - xmin <= 50000:
                ks = np.arange(xmin, xmax + 1, dtype=np.float64)
                lp = -alpha * np.log(ks)
                m = np.max(lp)
                logZ = m + np.log(np.sum(np.exp(lp - m)))
            else:
                if abs(alpha - 1.0) < 1e-4:
                    # harmonic difference ~ log
                    ks_lo = np.arange(xmin, min(xmax + 1, xmin + 2000), dtype=np.float64)
                    if ks_lo[-1] < xmax:
                        # Euler-Maclaurin tail
                        a0 = ks_lo[-1] + 0.5
                        b0 = xmax + 0.5
                        tail = (b0 ** (1 - alpha) - a0 ** (1 - alpha)) / (1 - alpha) if abs(alpha - 1.0) > 1e-8 else np.log(b0 / a0)
                        Z = np.sum(ks_lo ** (-alpha)) + tail
                    else:
                        Z = np.sum(ks_lo ** (-alpha))
                    logZ = np.log(Z)
                elif alpha > 1.0:
                    Z = float(zeta(alpha, xmin) - zeta(alpha, xmax + 1))
                    if Z <= 0 or not np.isfinite(Z):
                        return 1e30
                    logZ = np.log(Z)
                else:
                    ks_lo = np.arange(xmin, min(xmax + 1, xmin + 5000), dtype=np.float64)
                    if ks_lo[-1] < xmax:
                        a0 = ks_lo[-1] + 0.5
                        b0 = xmax + 0.5
                        tail = (b0 ** (1 - alpha) - a0 ** (1 - alpha)) / (1 - alpha)
                        Z = np.sum(ks_lo ** (-alpha)) + tail
                    else:
                        Z = np.sum(ks_lo ** (-alpha))
                    logZ = np.log(Z)
        return alpha * sum_log + n * logZ

    bounds = (1.01, 6.0) if xmax is None else (0.05, 6.0)
    res = minimize_scalar(nll, bounds=bounds, method="bounded", options={"xatol": 1e-6})
    alpha = float(res.x)
    ll = -float(res.fun)

    # Historical observed-integer CDF discrepancy (see window_audit.grid_ks).
    ks_dist = compute_ks_pl(vals, cnts, n, alpha, xmin, xmax)
    return {"alpha": alpha, "n": n, "ll": ll, "ks": ks_dist, "xmin": int(xmin),
            "xmax": None if xmax is None else int(xmax)}


def compute_ks_pl(vals, cnts, n, alpha, xmin, xmax=None):
    """Legacy discrepancy at observed values, retained to reproduce archived results.

    Gaps can make this smaller than the KS distance. The revised finite-window
    analysis computes the full-support statistic in window_audit.grid_ks.
    """
    # Empirical CDF at observed vals
    emp = np.cumsum(cnts) / n
    # Model CDF at observed values
    vmax = int(vals[-1])
    if xmax is None:
        if vmax - xmin <= 100000:
            ks = np.arange(xmin, vmax + 1, dtype=np.float64)
            pmf = ks ** (-alpha) / float(zeta(alpha, xmin))
            cdf_all = np.cumsum(pmf)
            idx = vals.astype(np.int64) - int(xmin)
            mod_r = cdf_all[idx]
        else:
            Z = float(zeta(alpha, xmin))
            mod_r = 1.0 - np.array([float(zeta(alpha, v + 1)) for v in vals]) / Z
    else:
        if xmax - xmin <= 100000:
            ks = np.arange(xmin, xmax + 1, dtype=np.float64)
            lp = -alpha * np.log(ks)
            m = np.max(lp)
            pmf = np.exp(lp - m)
            pmf /= np.sum(pmf)
            cdf_all = np.cumsum(pmf)
            idx = vals.astype(np.int64) - int(xmin)
            mod_r = cdf_all[idx]
        else:
            # approximate tail via continuous integral beyond xmin+5000
            Z_hi = xmin + 5000
            ks_lo = np.arange(xmin, min(xmax + 1, Z_hi), dtype=np.float64)
            pmf_lo = ks_lo ** (-alpha)
            if abs(alpha - 1.0) > 1e-6:
                Z_tail = ((xmax + 0.5) ** (1 - alpha) - (Z_hi - 0.5) ** (1 - alpha)) / (1 - alpha)
            else:
                Z_tail = np.log((xmax + 0.5) / (Z_hi - 0.5))
            Z_tot = np.sum(pmf_lo) + Z_tail
            cdf_lo = np.cumsum(pmf_lo) / Z_tot
            mod_r = np.empty_like(vals)
            for i, v in enumerate(vals):
                if v < Z_hi:
                    mod_r[i] = cdf_lo[int(v) - int(xmin)]
                else:
                    if abs(alpha - 1.0) > 1e-6:
                        rem = ((xmax + 0.5) ** (1 - alpha) - (v + 0.5) ** (1 - alpha)) / (1 - alpha)
                    else:
                        rem = np.log((xmax + 0.5) / (v + 0.5))
                    mod_r[i] = 1.0 - max(0.0, rem) / Z_tot
    return float(np.max(np.abs(emp - mod_r)))


def fit_discrete_tpl(x, xmin=1, xmax=None):
    """Exact discrete exponentially truncated power law p(x) ~ x^{-alpha} exp(-lam * x) on [xmin, xmax]."""
    mask = x >= xmin if xmax is None else (x >= xmin) & (x <= xmax)
    xt = x[mask]
    n = len(xt)
    if n < 10:
        return {"alpha": np.nan, "lam": np.nan, "xc": np.nan, "n": n, "ll": np.nan, "ks": np.nan}
    vals, cnts = _unique_counts(xt)
    sum_log = float(np.sum(cnts * np.log(vals)))
    sum_x = float(np.sum(cnts * vals))
    # Support ceiling for normalization
    mean_x = sum_x / n
    max_obs = int(vals[-1])
    k_hi = int(xmax) if xmax is not None else max(max_obs * 4, int(xmin + 200 * max(1.0, mean_x)))
    k_hi = min(k_hi, max(max_obs + 5000, 100000))
    # Build integer grid for fast exact logZ (if huge, use log-spaced midpoint above 5000)
    use_exact = (k_hi - xmin <= 50000)
    if use_exact:
        ks = np.arange(xmin, k_hi + 1, dtype=np.float64)
        log_ks = np.log(ks)
    else:
        ks_lo = np.arange(xmin, xmin + 5000, dtype=np.float64)
        log_ks_lo = np.log(ks_lo)
        # geometric tail grid
        edges = np.geomspace(xmin + 4999.5, k_hi + 0.5, 1001)
        mids = np.sqrt(edges[:-1] * edges[1:])
        widths = np.diff(edges)
        log_mids = np.log(mids)
        log_w = np.log(widths)

    def logZ_fn(alpha, lam):
        if use_exact:
            lp = -alpha * log_ks - lam * ks
            m = np.max(lp)
            return m + np.log(np.sum(np.exp(lp - m)))
        else:
            lp1 = -alpha * log_ks_lo - lam * ks_lo
            lp2 = -alpha * log_mids - lam * mids + log_w
            m = max(np.max(lp1), np.max(lp2))
            return m + np.log(np.sum(np.exp(lp1 - m)) + np.sum(np.exp(lp2 - m)))

    def nll(theta):
        alpha, log_lam = theta
        if log_lam < -14.0 or log_lam > 2.0:
            return 1e30
        lam = np.exp(log_lam)
        if alpha < -0.5 or alpha > 6.0 or lam > 5.0:
            return 1e30
        if xmax is None and lam < 1e-6 and alpha <= 1.01:
            return 1e30
        return alpha * sum_log + lam * sum_x + n * logZ_fn(alpha, lam)

    best = None
    for a0 in [1.5, 2.2]:
        for ll0 in [-2.0, -4.5, -7.5]:
            r = minimize(nll, [a0, ll0], method="Nelder-Mead",
                         options={"xatol": 1e-4, "fatol": 1e-4, "maxiter": 400})
            if best is None or r.fun < best.fun:
                best = r
    alpha = float(best.x[0])
    lam = float(np.exp(best.x[1]))
    at_bound = bool(best.x[1] <= -13.5)
    ll = -float(best.fun)
    logZ = logZ_fn(alpha, lam)

    # KS distance
    vmax = int(vals[-1])
    if use_exact and vmax <= k_hi:
        lp = -alpha * log_ks - lam * ks - logZ
        cdf_all = np.cumsum(np.exp(lp))
        idx = vals.astype(np.int64) - int(xmin)
        mod_r = cdf_all[idx]
    else:
        # evaluate on dense grid up to vmax
        ks_d = np.arange(xmin, min(vmax + 1, 50000), dtype=np.float64)
        pmf_d = np.exp(-alpha * np.log(ks_d) - lam * ks_d - logZ)
        cdf_d = np.cumsum(pmf_d)
        mod_r = np.empty_like(vals)
        for i, v in enumerate(vals):
            if v < xmin + len(cdf_d):
                mod_r[i] = cdf_d[int(v) - int(xmin)]
            else:
                mod_r[i] = 1.0
    emp = np.cumsum(cnts) / n
    ks_dist = float(np.max(np.abs(emp - mod_r)))
    return {"alpha": alpha, "lam": lam, "xc": (1.0 / lam if (lam > 0 and not at_bound) else np.inf),
            "at_bound": at_bound, "n": n, "ll": ll, "ks": ks_dist, "logZ": logZ}


def _disc_exp_fit(vals, cnts, n, xmin, xmax=None):
    mean_shift = float(np.sum(cnts * (vals - xmin)) / n)
    if xmax is None:
        p = 1.0 / (1.0 + mean_shift)
        lam = -np.log(max(1e-15, 1.0 - p))
        ll_i = np.log(max(1e-300, p)) + (vals - xmin) * np.log(max(1e-300, 1.0 - p))
        return lam, ll_i, float(np.sum(cnts * ll_i))
    K = int(xmax - xmin)
    def nll(log_lam):
        lam = np.exp(log_lam)
        if lam < 1e-12:
            logZ = np.log(K + 1.0)
        elif lam * (K + 1) > 700:
            logZ = -np.log1p(-np.exp(-lam))
        else:
            logZ = np.log(-np.expm1(-lam * (K + 1))) - np.log(-np.expm1(-lam))
        return lam * mean_shift * n + n * logZ
    r = minimize_scalar(nll, bounds=(-20.0, 2.0), method="bounded")
    lam = float(np.exp(r.x))
    if lam * (K + 1) > 700:
        logZ = -np.log1p(-np.exp(-lam))
    elif lam < 1e-12:
        logZ = np.log(K + 1.0)
    else:
        logZ = np.log(-np.expm1(-lam * (K + 1))) - np.log(-np.expm1(-lam))
    ll_i = -lam * (vals - xmin) - logZ
    return lam, ll_i, float(np.sum(cnts * ll_i))


def _disc_lognorm_fit(vals, cnts, n, xmin, xmax=None):
    """Exact discrete lognormal p(k) ~ (1/k) exp(-(ln k - mu)^2 / (2 sigma^2)) on [xmin, xmax]."""
    logv = np.log(vals)
    k_hi = int(xmax) if xmax is not None else max(int(vals[-1]) * 4, int(xmin + 10000))
    k_hi = min(k_hi, max(int(vals[-1]) + 2000, 50000))
    use_exact = (k_hi - xmin <= 40000)
    if use_exact:
        ks = np.arange(xmin, k_hi + 1, dtype=np.float64)
        lks = np.log(ks)
    else:
        ks_lo = np.arange(xmin, xmin + 4000, dtype=np.float64)
        lks_lo = np.log(ks_lo)
        edges = np.geomspace(xmin + 3999.5, k_hi + 0.5, 801)
        mids = np.sqrt(edges[:-1] * edges[1:])
        lmids = np.log(mids)
        lw = np.log(np.diff(edges))

    def logZ_fn(mu, sig):
        inv2 = 0.5 / (sig * sig)
        if use_exact:
            lp = -lks - inv2 * (lks - mu) ** 2
            m = np.max(lp)
            return m + np.log(np.sum(np.exp(lp - m)))
        else:
            lp1 = -lks_lo - inv2 * (lks_lo - mu) ** 2
            lp2 = -lmids - inv2 * (lmids - mu) ** 2 + lw
            m = max(np.max(lp1), np.max(lp2))
            return m + np.log(np.sum(np.exp(lp1 - m)) + np.sum(np.exp(lp2 - m)))

    mu0 = float(np.sum(cnts * logv) / n)
    sig0 = float(np.sqrt(max(0.05, np.sum(cnts * (logv - mu0) ** 2) / n)))

    def nll(theta):
        mu, log_sig = theta
        sig = np.exp(log_sig)
        if sig < 0.05 or sig > 15.0 or mu < -20.0 or mu > 20.0:
            return 1e30
        inv2 = 0.5 / (sig * sig)
        ll_i = -logv - inv2 * (logv - mu) ** 2
        return -(float(np.sum(cnts * ll_i)) - n * logZ_fn(mu, sig))

    r = minimize(nll, [mu0, np.log(sig0)], method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-4, "maxiter": 400})
    mu, sig = float(r.x[0]), float(np.exp(r.x[1]))
    logZ = logZ_fn(mu, sig)
    ll_i = -logv - 0.5 * ((logv - mu) / sig) ** 2 - logZ
    return (mu, sig), ll_i, float(np.sum(cnts * ll_i))


def vuong_llr(ll1_i, ll2_i, cnts):
    """Vuong's normalized log-likelihood ratio test statistic R, p (two-sided)."""
    d = ll1_i - ll2_i
    n = float(np.sum(cnts))
    mean_d = float(np.sum(cnts * d) / n)
    var_d = float(np.sum(cnts * (d - mean_d) ** 2) / n)
    if var_d <= 1e-18:
        return 0.0, 1.0, float(np.sum(cnts * d))
    R = np.sqrt(n) * mean_d / np.sqrt(var_d)
    p = float(2.0 * norm.sf(abs(R)))
    return float(R), p, float(np.sum(cnts * d))


def compare_distributions(x, xmin=1, xmax=None):
    """Compare discrete PL vs Exp, LogNorm, and TPL on [xmin, xmax]."""
    mask = x >= xmin if xmax is None else (x >= xmin) & (x <= xmax)
    xt = x[mask]
    n = len(xt)
    if n < 30:
        return {"n": n}
    vals, cnts = _unique_counts(xt)
    pl = fit_discrete_pl(xt, xmin, xmax)
    tpl = fit_discrete_tpl(xt, xmin, xmax)
    lam_e, ll_e_i, ll_e = _disc_exp_fit(vals, cnts, n, xmin, xmax)
    (mu_ln, sig_ln), ll_ln_i, ll_ln = _disc_lognorm_fit(vals, cnts, n, xmin, xmax)

    # PL per-value log-likelihood
    if xmax is None:
        logZ_pl = np.log(float(zeta(pl["alpha"], xmin)))
    else:
        if xmax - xmin <= 50000:
            ks = np.arange(xmin, xmax + 1, dtype=np.float64)
            lp = -pl["alpha"] * np.log(ks)
            m = np.max(lp)
            logZ_pl = m + np.log(np.sum(np.exp(lp - m)))
        elif pl["alpha"] > 1.0:
            logZ_pl = np.log(float(zeta(pl["alpha"], xmin) - zeta(pl["alpha"], xmax + 1)))
        else:
            ks_lo = np.arange(xmin, min(xmax + 1, xmin + 5000), dtype=np.float64)
            a0 = ks_lo[-1] + 0.5
            b0 = xmax + 0.5
            tail = (b0 ** (1 - pl["alpha"]) - a0 ** (1 - pl["alpha"])) / (1 - pl["alpha"]) if abs(pl["alpha"] - 1.0) > 1e-6 else np.log(b0 / a0)
            logZ_pl = np.log(np.sum(ks_lo ** (-pl["alpha"])) + tail)
    ll_pl_i = -pl["alpha"] * np.log(vals) - logZ_pl

    R_exp, p_exp, d_exp = vuong_llr(ll_pl_i, ll_e_i, cnts)
    R_ln, p_ln, d_ln = vuong_llr(ll_pl_i, ll_ln_i, cnts)
    # TPL vs PL nested LRT (2*(ll_tpl - ll_pl) ~ chi2_1)
    lrt_tpl = max(0.0, 2.0 * (tpl["ll"] - pl["ll"]))
    p_tpl_vs_pl = float(chi2.sf(lrt_tpl, df=1))
    # Also TPL vs LogNorm and TPL vs Exp
    ll_tpl_i = -tpl["alpha"] * np.log(vals) - tpl["lam"] * vals - tpl["logZ"]
    R_tpl_ln, p_tpl_ln, _ = vuong_llr(ll_tpl_i, ll_ln_i, cnts)
    R_tpl_exp, p_tpl_exp, _ = vuong_llr(ll_tpl_i, ll_e_i, cnts)

    return {
        "n": int(n), "xmin": int(xmin), "xmax": None if xmax is None else int(xmax),
        "pl_alpha": pl["alpha"], "pl_ks": pl["ks"], "pl_ll": pl["ll"],
        "tpl_alpha": tpl["alpha"], "tpl_lam": tpl["lam"], "tpl_xc": tpl["xc"],
        "tpl_at_bound": tpl["at_bound"], "tpl_ks": tpl["ks"], "tpl_ll": tpl["ll"],
        "exp_lam": lam_e, "exp_ll": ll_e,
        "ln_mu": mu_ln, "ln_sig": sig_ln, "ln_ll": ll_ln,
        "R_pl_vs_exp": R_exp, "p_pl_vs_exp": p_exp,
        "R_pl_vs_ln": R_ln, "p_pl_vs_ln": p_ln,
        "lrt_tpl_vs_pl": lrt_tpl, "p_tpl_vs_pl": p_tpl_vs_pl,
        "R_tpl_vs_ln": R_tpl_ln, "p_tpl_vs_ln": p_tpl_ln,
        "R_tpl_vs_exp": R_tpl_exp, "p_tpl_vs_exp": p_tpl_exp,
    }


def csn_select_xmin(x, xmin_candidates=None, min_tail=200):
    """Select xmin minimizing KS distance of pure discrete power law."""
    if xmin_candidates is None:
        uniq = np.unique(x)
        # Candidate values up to 90th percentile leaving >= min_tail events
        cands = uniq[uniq <= np.percentile(x, 80)]
        if len(cands) > 40:
            idx = np.unique(np.geomspace(1, len(cands), 40).astype(int) - 1)
            cands = cands[idx]
        xmin_candidates = cands
    best = None
    for xm in xmin_candidates:
        if np.sum(x >= xm) < min_tail:
            continue
        fit = fit_discrete_pl(x, xmin=int(xm))
        if np.isfinite(fit["ks"]) and (best is None or fit["ks"] < best["ks"]):
            best = fit
    return best


def csn_bootstrap_pvalue(x, xmin, alpha, ks_obs, n_boot=200, seed=0):
    """Fast discrete power-law GoF p-value (fixed xmin, alpha re-estimated on each synthetic sample)."""
    rng = np.random.default_rng(seed)
    n_tail = int(np.sum(x >= xmin))
    if n_tail < 20:
        return np.nan
    # Build inverse-CDF sampling table up to max(100000, 10*max(x))
    k_max = max(50000, int(np.max(x)) * 2)
    k_max = min(k_max, 200000)
    ks_arr = np.arange(xmin, k_max + 1, dtype=np.float64)
    pmf = ks_arr ** (-alpha)
    cdf = np.cumsum(pmf) / float(zeta(alpha, xmin))
    # Rejection / continuous Pareto approximation for tail > k_max
    p_in = float(cdf[-1])

    ge = 0
    for _ in range(n_boot):
        u = rng.random(n_tail)
        in_tab = u <= p_in
        syn = np.empty(n_tail, dtype=np.int64)
        if np.any(in_tab):
            idx = np.searchsorted(cdf, u[in_tab], side="left")
            idx = np.clip(idx, 0, len(ks_arr) - 1)
            syn[in_tab] = int(xmin) + idx
        if np.any(~in_tab):
            u2 = (u[~in_tab] - p_in) / max(1e-15, 1.0 - p_in)
            syn[~in_tab] = np.floor((k_max + 0.5) * (1.0 - u2) ** (-1.0 / (alpha - 1.0))).astype(np.int64)
        f = fit_discrete_pl(syn, xmin=xmin)
        if f["ks"] >= ks_obs:
            ge += 1
    return float(ge / n_boot)


def find_pl_window(x, xmin=2, ks_thresh=0.03, min_decades=0.8):
    """Legacy xmax scan with observed-only CDF discrepancy and R>2.

    Returns widths including sub-decade intervals. The min_decades argument
    is retained for compatibility. Callers apply a one-decade threshold.
    """
    max_x = int(np.max(x[x >= xmin])) if np.any(x >= xmin) else xmin
    if max_x <= xmin * 3:
        return {"xmax_ks": xmin, "decades_ks": 0.0, "xmax_strict": xmin, "decades_strict": 0.0}
    cands = np.unique(np.round(np.geomspace(max(xmin + 2, xmin * 2), max_x, 22)).astype(int))
    xmax_ks = xmin
    xmax_strict = xmin
    best_strict = None
    best_ks = None
    for xm in cands:
        if np.sum((x >= xmin) & (x <= xm)) < 200:
            continue
        res = compare_distributions(x, xmin=xmin, xmax=int(xm))
        if res["pl_ks"] <= ks_thresh:
            xmax_ks = int(xm)
            best_ks = res
            if res["R_pl_vs_exp"] > 2.0 and res["R_pl_vs_ln"] > 2.0:
                xmax_strict = int(xm)
                best_strict = res
    return {
        "xmin": int(xmin),
        "xmax_ks": int(xmax_ks),
        "decades_ks": float(np.log10(xmax_ks / xmin)) if xmax_ks > xmin else 0.0,
        "alpha_ks": best_ks["pl_alpha"] if best_ks else np.nan,
        "xmax_strict": int(xmax_strict),
        "decades_strict": float(np.log10(xmax_strict / xmin)) if xmax_strict > xmin else 0.0,
        "alpha_strict": best_strict["pl_alpha"] if best_strict else np.nan,
    }


def crackling_test(av_S, av_T, t_min=2, t_max=None, min_cnt=30, n_blocks=40, n_boot=300, seed=0, s_bounds=None):
    """Test <S|T> ~ T^gamma and compare gamma to (alpha - 1) / (tau - 1) with block bootstrap."""
    S = np.asarray(av_S, dtype=np.float64)
    T = np.asarray(av_T, dtype=np.int64)
    if t_max is None:
        t_max = int(np.percentile(T, 99.5))
    mask_t = (T >= t_min) & (T <= t_max)
    uniq_T, cnts_T = np.unique(T[mask_t], return_counts=True)
    keep = uniq_T[cnts_T >= min_cnt]
    if len(keep) < 4:
        return {"ok": False, "n_T_bins": int(len(keep))}

    mean_S = np.array([np.mean(S[T == t]) for t in keep])
    se_S = np.array([np.std(S[T == t], ddof=1) / np.sqrt(np.sum(T == t)) for t in keep])
    cnt_S = np.array([np.sum(T == t) for t in keep], dtype=np.float64)
    lx = np.log(keep.astype(np.float64))
    ly = np.log(mean_S)
    # WLS weights = 1 / Var(log mean_S) ~ (mean_S / se_S)^2
    w = np.where(se_S > 0, (mean_S / se_S) ** 2, cnt_S)
    w = np.clip(w, 1.0, np.percentile(w, 95) * 10.0)
    sw = np.sum(w)
    mx = np.sum(w * lx) / sw
    my = np.sum(w * ly) / sw
    gamma_wls = float(np.sum(w * (lx - mx) * (ly - my)) / np.sum(w * (lx - mx) ** 2))
    intercept = float(my - gamma_wls * mx)
    resid = ly - (gamma_wls * lx + intercept)
    r2 = float(1.0 - np.sum(w * resid ** 2) / np.sum(w * (ly - my) ** 2))
    # Unweighted log-log OLS (for comparison)
    ols_slope = float(np.polyfit(lx, ly, 1)[0])

    # Truncated MLE on matching windows
    s_min = int(round(np.exp(intercept + gamma_wls * np.log(t_min))))
    s_min = max(2, s_min)
    s_max = int(round(np.exp(intercept + gamma_wls * np.log(t_max))))
    if s_bounds is not None:
        s_min, s_max = map(int, s_bounds)
        if s_max < s_min+5:
            raise ValueError("Explicit count support is too short")
    pl_T = fit_discrete_pl(T, xmin=t_min, xmax=t_max)
    pl_S = fit_discrete_pl(S, xmin=s_min, xmax=max(s_min + 5, s_max))
    alpha = pl_T["alpha"]
    tau = pl_S["alpha"]
    gamma_pred = (alpha - 1.0) / (tau - 1.0) if (np.isfinite(alpha) and np.isfinite(tau) and tau > 1.02) else np.nan

    # Block bootstrap (contiguous chunks of avalanches to respect temporal correlation)
    rng = np.random.default_rng(seed)
    n = len(S)
    nb = min(n_blocks, max(5, n // 100))
    edges = np.linspace(0, n, nb + 1, dtype=int)
    blocks = [(edges[i], edges[i + 1]) for i in range(nb)]
    gammas_b = []
    diffs_b = []
    gpreds_b = []
    for _ in range(n_boot):
        pick = rng.integers(0, nb, size=nb)
        idx = np.concatenate([np.arange(blocks[k][0], blocks[k][1]) for k in pick])
        Sb, Tb = S[idx], T[idx]
        ms_b = []
        ts_b = []
        ws_b = []
        for t in keep:
            sel = Sb[Tb == t]
            if len(sel) >= 5:
                m = np.mean(sel)
                sd = np.std(sel, ddof=1) if len(sel) > 1 else 0.0
                ms_b.append(np.log(m))
                ts_b.append(np.log(float(t)))
                ws_b.append((m * m * len(sel)) / (sd * sd + 1e-12) if sd > 0 else float(len(sel)))
        if len(ts_b) < 4:
            continue
        lx_b = np.array(ts_b)
        ly_b = np.array(ms_b)
        w_b = np.clip(np.array(ws_b), 1.0, np.percentile(ws_b, 95) * 10.0)
        sw_b = np.sum(w_b)
        mx_b = np.sum(w_b * lx_b) / sw_b
        my_b = np.sum(w_b * ly_b) / sw_b
        gb = float(np.sum(w_b * (lx_b - mx_b) * (ly_b - my_b)) / np.sum(w_b * (lx_b - mx_b) ** 2))
        gammas_b.append(gb)
        ab = fit_discrete_pl(Tb, xmin=t_min, xmax=t_max)["alpha"]
        tb = fit_discrete_pl(Sb, xmin=s_min, xmax=max(s_min + 5, s_max))["alpha"]
        if np.isfinite(ab) and np.isfinite(tb) and tb > 1.02:
            gp = (ab - 1.0) / (tb - 1.0)
            gpreds_b.append(gp)
            diffs_b.append(gb - gp)

    ci = lambda arr: [float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))] if len(arr) >= 20 else [np.nan, np.nan]
    return {
        "ok": True,
        "t_min": int(t_min), "t_max": int(t_max), "s_min": int(s_min), "s_max": int(s_max),
        "n_T_bins": int(len(keep)),
        "gamma_wls": gamma_wls, "gamma_ols": ols_slope, "r2_wls": r2,
        "alpha_T": alpha, "ks_T": pl_T["ks"],
        "tau_S": tau, "ks_S": pl_S["ks"],
        "gamma_pred": float(gamma_pred),
        "diff": float(gamma_wls - gamma_pred) if np.isfinite(gamma_pred) else np.nan,
        "gamma_ci95": ci(gammas_b),
        "gpred_ci95": ci(gpreds_b),
        "diff_ci95": ci(diffs_b),
        "consistent_95": bool(ci(diffs_b)[0] <= 0.0 <= ci(diffs_b)[1]) if len(diffs_b) >= 20 else None,
        **({"n_valid_diffs": len(diffs_b), "n_blocks": nb} if s_bounds is not None else {}),
        "T_vals": keep.tolist(), "mean_S": mean_S.tolist(), "cnt_S": cnt_S.astype(int).tolist(),
    }


def matched_quantiles(x, M=20000, n_sub=20, seed=0):
    """Quantiles from min(M,n) observations. For n<M this uses the entire run."""
    rng = np.random.default_rng(seed)
    n = len(x)
    if n < M:
        return {"q95": float(np.percentile(x, 95)), "q99": float(np.percentile(x, 99)),
                "q999": float(np.percentile(x, 99.9)), "max": float(np.max(x)), "M_used": int(n)}
    q95, q99, q999, mx = [], [], [], []
    for _ in range(n_sub):
        sub = x[rng.choice(n, size=M, replace=False)]
        q95.append(np.percentile(sub, 95))
        q99.append(np.percentile(sub, 99))
        q999.append(np.percentile(sub, 99.9))
        mx.append(np.max(sub))
    return {
        "q95": float(np.mean(q95)), "q99": float(np.mean(q99)),
        "q999": float(np.mean(q999)), "q999_se": float(np.std(q999, ddof=1) / np.sqrt(n_sub)),
        "max_M": float(np.mean(mx)), "M_used": int(M),
    }


def local_log_slope(x, n_bins=18):
    """Compute log-binned PDF and local effective exponent -d log P / d log x."""
    xmin, xmax = max(1, int(np.min(x))), int(np.max(x))
    edges = np.unique(np.round(np.geomspace(xmin, xmax + 1, n_bins + 1)).astype(int))
    centers, pdf = [], []
    n = len(x)
    for a, b in zip(edges[:-1], edges[1:]):
        if b <= a:
            continue
        c = np.sum((x >= a) & (x < b))
        if c >= 5:
            centers.append(np.sqrt(a * (b - 1 if b - 1 > a else a)))
            pdf.append(c / (n * (b - a)))
    centers = np.array(centers)
    pdf = np.array(pdf)
    if len(centers) < 3:
        return [], [], [], []
    lc, lp = np.log(centers), np.log(pdf)
    slopes = -np.diff(lp) / np.diff(lc)
    mid_c = np.sqrt(centers[:-1] * centers[1:])
    return centers.tolist(), pdf.tolist(), mid_c.tolist(), slopes.tolist()


def bin_spikes_to_avalanches(spike_times_ms, dt_bin_ms=None):
    """Exact spike-train binning into avalanches (run of nonempty bins)."""
    t = np.asarray(spike_times_ms, dtype=np.float64)
    if len(t) < 2:
        return np.array([], dtype=np.int32), np.array([], dtype=np.int32), np.nan
    if dt_bin_ms is None:
        dt_bin_ms = float((t[-1] - t[0]) / (len(t) - 1))
    bins = np.floor(t / dt_bin_ms).astype(np.int64)
    # Count spikes per occupied bin
    ubins, cnts = np.unique(bins, return_counts=True)
    # Split wherever ubins[i] != ubins[i-1] + 1
    splits = np.where(np.diff(ubins) > 1)[0] + 1
    starts = np.concatenate([[0], splits])
    ends = np.concatenate([splits, [len(ubins)]])
    av_T = (ends - starts).astype(np.int32)
    csum = np.concatenate([[0], np.cumsum(cnts)])
    av_S = (csum[ends] - csum[starts]).astype(np.int32)
    return av_S, av_T, dt_bin_ms


def inhomogeneous_poisson_surrogate(pop_counts, dt_pop_ms, target_mean_rate_count=None, seed=0):
    """Generate an inhomogeneous Poisson spike train matching population count series r(t),
    binned at its own mean recorded ISI!
    """
    rng = np.random.default_rng(seed)
    lam = np.asarray(pop_counts, dtype=np.float64)
    if target_mean_rate_count is not None:
        lam = lam * (target_mean_rate_count / max(1e-12, np.sum(lam)))
    counts = rng.poisson(lam)
    # Place spikes uniformly inside each dt_pop_ms bin
    idx = np.repeat(np.arange(len(counts), dtype=np.float64), counts)
    times = (idx + rng.random(len(idx))) * dt_pop_ms
    times.sort()
    return bin_spikes_to_avalanches(times, dt_bin_ms=None)

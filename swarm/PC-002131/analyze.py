#!/usr/bin/env python3
"""Recompute diagnostics for the original grid. See calibrate.py and
revision.py for common-window calibration, scan data and pass counts.
All likelihood scores here are descriptive. The estimates and reference
p-values do not adjust for dependence, model selection or approximate
normalization of the alternatives. They do not enter any classification.
"""

import json
import os
import sys
import warnings
import numpy as np
import pandas as pd
from scipy import integrate, optimize, special, stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore", category=RuntimeWarning)


def hurwitz_zeta(alpha, xmin):
    if alpha <= 1.0001:
        return np.inf
    return float(special.zeta(alpha, xmin))


def discrete_pl_mle_untrunc(vals, counts, xmin):
    mask = vals >= xmin
    v = vals[mask].astype(np.float64)
    c = counts[mask].astype(np.float64)
    n = c.sum()
    if n < 50 or len(v) < 2:
        return np.nan, np.nan, 0
    target = np.sum(c * np.log(v)) / n

    def f(a):
        da = 1e-5
        return -(np.log(hurwitz_zeta(a + da, xmin)) - np.log(hurwitz_zeta(a - da, xmin))) / (2.0 * da) - target

    lo, hi = 1.02, 7.0
    if f(lo) < 0:
        alpha = lo
    elif f(hi) > 0:
        alpha = hi
    else:
        alpha = optimize.brentq(f, lo, hi, xtol=1e-6)
    # Fisher information SE
    da = 1e-4
    lz = lambda a: np.log(hurwitz_zeta(a, xmin))
    info = (lz(alpha + da) - 2.0 * lz(alpha) + lz(alpha - da)) / (da * da)
    se = 1.0 / np.sqrt(max(1e-12, n * info))
    return float(alpha), float(se), int(n)


def discrete_pl_ks_untrunc(vals, counts, xmin, alpha):
    if not np.isfinite(alpha):
        return np.nan
    mask = vals >= xmin
    v = vals[mask].astype(np.int64)
    c = counts[mask].astype(np.float64)
    n = c.sum()
    if n < 50:
        return np.nan
    Z = hurwitz_zeta(alpha, xmin)
    xmax = int(v.max())
    if xmax - xmin > 200000:
        # evaluate on observed values + predecessors (exact supremum)
        order = np.argsort(v)
        v = v[order]
        c = c[order]
        ecdf = np.cumsum(c) / n
        # compute exact model CDF at v via tail difference
        mcdf = np.array([1.0 - hurwitz_zeta(alpha, int(x) + 1) / Z for x in v])
        prev_ecdf = np.concatenate([[0.0], ecdf[:-1]])
        # Both CDFs must be evaluated on the same side of the jump.
        prev_mcdf = 1.0 - special.zeta(alpha, v.astype(float)) / Z
        return float(np.max(np.maximum(np.abs(ecdf - mcdf), np.abs(prev_ecdf - prev_mcdf))))
    grid = np.arange(xmin, xmax + 1, dtype=np.float64)
    cnt_full = np.zeros(len(grid), dtype=np.float64)
    cnt_full[v - xmin] = c
    ecdf = np.cumsum(cnt_full) / n
    mcdf = np.cumsum(grid ** (-alpha)) / Z
    return float(np.max(np.abs(ecdf - mcdf)))


def discrete_pl_mle_trunc(vals, counts, xmin, xmax):
    mask = (vals >= xmin) & (vals <= xmax)
    v = vals[mask].astype(np.float64)
    c = counts[mask].astype(np.float64)
    n = c.sum()
    if n < 50 or len(v) < 3:
        return np.nan, np.nan, 0
    target = np.sum(c * np.log(v)) / n
    grid = np.arange(xmin, xmax + 1, dtype=np.float64)
    lgrid = np.log(grid)

    def mlog(a):
        w = np.exp(-a * (lgrid - lgrid[0]))
        return np.sum(w * lgrid) / np.sum(w)

    lo, hi = -1.0, 7.0
    if mlog(lo) <= target:
        alpha = lo
    elif mlog(hi) >= target:
        alpha = hi
    else:
        alpha = optimize.brentq(lambda a: mlog(a) - target, lo, hi, xtol=1e-6)
    Z = np.sum(np.exp(-alpha * (lgrid - lgrid[0])))
    w = np.exp(-alpha * (lgrid - lgrid[0])) / Z
    ecdf = np.cumsum(np.bincount((v - xmin).astype(np.int64), weights=c, minlength=len(grid))) / n
    mcdf = np.cumsum(w)
    ks = float(np.max(np.abs(ecdf - mcdf)))
    return float(alpha), ks, int(n)


def csn_optimal_xmin(vals, counts, xmin_max=40, min_tail=200):
    best = {"xmin": np.nan, "alpha": np.nan, "se": np.nan, "ks": np.inf, "n_tail": 0}
    candidates = sorted(set(int(x) for x in vals if 1 <= x <= xmin_max))
    for xm in candidates:
        n_tail = int(counts[vals >= xm].sum())
        if n_tail < min_tail:
            continue
        a, se, n = discrete_pl_mle_untrunc(vals, counts, xm)
        ks = discrete_pl_ks_untrunc(vals, counts, xm, a)
        if np.isfinite(ks) and ks < best["ks"]:
            best = {"xmin": xm, "alpha": a, "se": se, "ks": ks, "n_tail": n}
    return best


def vuong_llr_suite(vals, counts, xmin, alpha_pl):
    """Vuong normalized LLR (positive => power law preferred) vs:
    1) discrete exponential
    2) discrete lognormal (truncated to >= xmin)
    3) discrete stretched exponential (Weibull)
    4) exponentially truncated power law (x^-a * exp(-lam * x))
    """
    mask = vals >= xmin
    v = vals[mask].astype(np.float64)
    c = counts[mask].astype(np.float64)
    n = c.sum()
    if n < 50 or not np.isfinite(alpha_pl) or len(v) < 3:
        return {}

    def vuong_from_ll(ll_a, ll_b):
        d = ll_a - ll_b
        md = np.sum(c * d) / n
        vd = np.sum(c * (d - md) ** 2) / n
        if vd < 1e-18:
            return 0.0, 1.0
        z = md / np.sqrt(vd / n)
        p = float(special.erfc(abs(z) / np.sqrt(2.0)))
        return float(z), p

    lv = np.log(v)
    ll_pl = -alpha_pl * lv - np.log(hurwitz_zeta(alpha_pl, xmin))

    out = {}
    # 1. Discrete exponential: p(x) = (1-e^-lam) e^(-lam*(x-xmin))
    mean_d = np.sum(c * (v - xmin)) / n
    lam = np.log(1.0 + 1.0 / max(1e-9, mean_d))
    ll_exp = np.log(1.0 - np.exp(-lam)) - lam * (v - xmin)
    z, p = vuong_from_ll(ll_pl, ll_exp)
    out["vs_exp"] = {"z": z, "p": p, "lam": float(lam)}

    # 2. Discrete lognormal via continuous MLE with normalization sum_{x=xmin}^M
    xmax_norm = int(max(v.max() * 2, xmin + 2000))
    if xmax_norm > 50000:
        grid = np.unique(np.concatenate([np.arange(xmin, min(5000, xmax_norm)), v.astype(np.int64)]))
    else:
        grid = np.arange(xmin, xmax_norm + 1, dtype=np.float64)
    use_integral_tail = xmax_norm > 50000
    lgrid = np.log(grid)

    def nll_ln(params):
        mu, log_sig = params
        sig = np.exp(log_sig)
        if sig < 0.05 or sig > 10.0:
            return 1e30
        if use_integral_tail:
            # exact continuous normalization integral_{xmin-0.5}^inf = 1 - Phi((log(xmin-0.5)-mu)/sig)
            x0 = max(1e-6, xmin - 0.5)
            logZ = np.log(max(1e-300, stats.norm.sf((np.log(x0) - mu) / sig)))
            ll = -np.log(sig) - 0.5 * np.log(2.0 * np.pi) - 0.5 * ((lv - mu) / sig) ** 2 - lv - logZ
        else:
            lpdf = -0.5 * ((lgrid - mu) / sig) ** 2 - lgrid
            mx = np.max(lpdf)
            logZ = mx + np.log(np.sum(np.exp(lpdf - mx)))
            ll = -0.5 * ((lv - mu) / sig) ** 2 - lv - logZ
        return -np.sum(c * ll) / n

    mu0 = np.sum(c * lv) / n
    sig0 = max(0.2, np.sqrt(np.sum(c * (lv - mu0) ** 2) / n))
    res_ln = optimize.minimize(nll_ln, [mu0, np.log(sig0)], method="Nelder-Mead",
                               options={"maxiter": 400, "xatol": 1e-3, "fatol": 1e-5})
    mu_ln, sig_ln = res_ln.x[0], np.exp(res_ln.x[1])
    if use_integral_tail:
        x0 = max(1e-6, xmin - 0.5)
        logZ = np.log(max(1e-300, stats.norm.sf((np.log(x0) - mu_ln) / sig_ln)))
        ll_ln = -np.log(sig_ln) - 0.5 * np.log(2.0 * np.pi) - 0.5 * ((lv - mu_ln) / sig_ln) ** 2 - lv - logZ
    else:
        lpdf = -0.5 * ((lgrid - mu_ln) / sig_ln) ** 2 - lgrid
        mx = np.max(lpdf)
        logZ = mx + np.log(np.sum(np.exp(lpdf - mx)))
        ll_ln = -0.5 * ((lv - mu_ln) / sig_ln) ** 2 - lv - logZ
    z, p = vuong_from_ll(ll_pl, ll_ln)
    out["vs_lognormal"] = {"z": z, "p": p, "mu": float(mu_ln), "sigma": float(sig_ln)}

    # 3. Discrete exponentially truncated power law: p(x) ~ x^-a * exp(-lam * x)
    # Nested likelihood ratio test (2*(ll_tpl - ll_pl) ~ chi2_1 / 2)
    M_tpl = int(min(max(v.max() * 3, xmin + 5000), 100000))
    g_tpl = np.arange(xmin, M_tpl + 1, dtype=np.float64)
    lg_tpl = np.log(g_tpl)

    def nll_tpl(params):
        a, log_lam = params
        lam_t = np.exp(log_lam)
        if a < -1.0 or a > 6.5 or lam_t > 5.0:
            return 1e30
        lpdf = -a * lg_tpl - lam_t * g_tpl
        mx = np.max(lpdf)
        logZ_t = mx + np.log(np.sum(np.exp(lpdf - mx)))
        # tail correction if lam_t is very small
        if lam_t * M_tpl < 10.0 and a > 1.05:
            tail = np.exp(-a * np.log(M_tpl + 0.5) - lam_t * (M_tpl + 0.5)) * (M_tpl + 0.5) / max(0.05, a - 1.0 + lam_t * M_tpl)
            logZ_t = np.logaddexp(logZ_t, np.log(max(1e-300, tail)))
        ll = -a * lv - lam_t * v - logZ_t
        return -np.sum(c * ll) / n

    res_tpl = optimize.minimize(nll_tpl, [max(0.5, alpha_pl - 0.3), np.log(max(1e-5, 0.5 * lam))],
                                method="Nelder-Mead", options={"maxiter": 400, "xatol": 1e-3, "fatol": 1e-5})
    a_tpl, lam_tpl = res_tpl.x[0], np.exp(res_tpl.x[1])
    lpdf = -a_tpl * lg_tpl - lam_tpl * g_tpl
    mx = np.max(lpdf)
    logZ_t = mx + np.log(np.sum(np.exp(lpdf - mx)))
    if lam_tpl * M_tpl < 10.0 and a_tpl > 1.05:
        tail = np.exp(-a_tpl * np.log(M_tpl + 0.5) - lam_tpl * (M_tpl + 0.5)) * (M_tpl + 0.5) / max(0.05, a_tpl - 1.0 + lam_tpl * M_tpl)
        logZ_t = np.logaddexp(logZ_t, np.log(max(1e-300, tail)))
    ll_tpl = -a_tpl * lv - lam_tpl * v - logZ_t
    z_tpl, p_tpl = vuong_from_ll(ll_pl, ll_tpl)
    lr2 = float(2.0 * np.sum(c * (ll_tpl - ll_pl)))
    out["vs_trunc_pl"] = {
        "z": z_tpl, "p": p_tpl, "2dLL": lr2,
        "alpha_tpl": float(a_tpl), "cutoff_tpl": float(1.0 / max(1e-12, lam_tpl))
    }

    # 4. Discrete stretched exponential (Weibull-like): p(x) ~ x^(beta-1) * exp(-lam * x^beta)
    def nll_se(params):
        log_beta, log_lam = params
        beta = np.exp(log_beta)
        lam_s = np.exp(log_lam)
        if beta < 0.08 or beta > 3.0 or lam_s > 20.0:
            return 1e30
        if lam_s * (g_tpl[-1] ** beta) < 8.0:
            # use continuous tail normalization approx
            x0 = max(0.5, xmin - 0.5)
            logZ_s = -np.log(beta * lam_s) - lam_s * (x0 ** beta)
            # adjust to match sum(x^(b-1) e^(-lam x^b))
            ll = (beta - 1.0) * lv - lam_s * (v ** beta) - logZ_s
            return -np.sum(c * ll) / n
        lpdf = (beta - 1.0) * lg_tpl - lam_s * (g_tpl ** beta)
        mx = np.max(lpdf)
        logZ_s = mx + np.log(np.sum(np.exp(lpdf - mx)))
        ll = (beta - 1.0) * lv - lam_s * (v ** beta) - logZ_s
        return -np.sum(c * ll) / n

    res_se = optimize.minimize(nll_se, [np.log(0.7), np.log(max(1e-4, lam))],
                               method="Nelder-Mead", options={"maxiter": 400, "xatol": 1e-3, "fatol": 1e-5})
    b_se, lam_se = np.exp(res_se.x[0]), np.exp(res_se.x[1])
    if lam_se * (g_tpl[-1] ** b_se) < 8.0:
        x0 = max(0.5, xmin - 0.5)
        logZ_s = -np.log(b_se * lam_se) - lam_se * (x0 ** b_se)
    else:
        lpdf = (b_se - 1.0) * lg_tpl - lam_se * (g_tpl ** b_se)
        mx = np.max(lpdf)
        logZ_s = mx + np.log(np.sum(np.exp(lpdf - mx)))
    ll_se = (b_se - 1.0) * lv - lam_se * (v ** b_se) - logZ_s
    z_se, p_se = vuong_from_ll(ll_pl, ll_se)
    out["vs_stretched_exp"] = {"z": z_se, "p": p_se, "beta": float(b_se), "lam": float(lam_se)}
    return out


def load_pmf(path):
    df = pd.read_csv(path)
    out = {}
    for k in ["S", "D", "IEI"]:
        sub = df[df["kind"] == k]
        out[k+"_total"] = sub["count"].sum() + df.loc[df["kind"]==k+"_ov", "count"].sum()
        out[k] = (sub["val"].to_numpy(np.int64), sub["count"].to_numpy(np.float64), sub["sumS"].to_numpy(np.float64))
    return out


def log_bin_slopes(vals, counts, total):
    edges = [1, 2, 3, 5, 9, 17, 33, 65, 129, 257, 513, 1025, 2049, 4097, 8193, 16385, 32769]
    # Keep overflow in the denominator even where displayed bins are small.
    tot = total
    xs, ys = [], []
    for i in range(len(edges) - 1):
        lo, hi = edges[i], edges[i + 1] - 1
        c = counts[(vals >= lo) & (vals <= hi)].sum()
        if c >= 10:
            w = float(hi - lo + 1)
            xs.append(np.sqrt(lo * hi))
            ys.append(c / (tot * w))
    return np.array(xs), np.array(ys)


# Exact analytical predictions
def exact_poisson_null_at_iei():
    q = np.exp(-1.0)
    Smax = 100
    p_ztp = np.zeros(Smax + 1)
    for k in range(1, Smax + 1):
        p_ztp[k] = np.exp(-1.0) / special.factorial(k) / (1.0 - q)
    p_S = np.zeros(Smax + 1)
    conv = np.zeros(Smax + 1)
    conv[0] = 1.0
    for d in range(1, Smax + 1):
        newc = np.zeros(Smax + 1)
        for s in range(d, Smax + 1):
            newc[s] = np.sum(conv[:s] * p_ztp[s:0:-1])
        conv = newc
        p_S += ((1.0 - q) ** (d - 1) * q) * conv
    d_arr = np.arange(1, Smax + 1)
    p_D = (1.0 - q) ** (d_arr - 1) * q
    # The omitted tails have negligible mass at the precision quoted.
    assert 0 <= 1.0-p_S.sum() < 1.e-10 and abs(1.0-p_D.sum()) < 1.e-12
    vals_s = np.arange(1, Smax + 1)
    t1, _, _ = discrete_pl_mle_untrunc(vals_s, p_S[1:] * 1e6, 1)
    t3, _, _ = discrete_pl_mle_untrunc(vals_s, p_S[1:] * 1e6, 3)
    a1, _, _ = discrete_pl_mle_untrunc(d_arr, p_D * 1e6, 1)
    a2, _, _ = discrete_pl_mle_untrunc(d_arr, p_D * 1e6, 2)
    return {
        "numerical_support_max": Smax,
        "omitted_mass_S": float(1.0-p_S.sum()), "omitted_mass_D": float((1.-q)**Smax),
        "E_D": float(1.0 / q),
        "E_S": float(1.0 / (q * (1.0 - q))),
        "tau_1": t1, "tau_3": t3, "alpha_1": a1, "alpha_2": a2,
        "ks_s1": discrete_pl_ks_untrunc(vals_s, p_S[1:] * 1e6, 1, t1),
        "ks_d1": discrete_pl_ks_untrunc(d_arr, p_D * 1e6, 1, a1),
        "p_S": p_S[1:], "p_D": p_D,
    }


def exact_ET_true_poisson(m):
    p = 1.0
    et = 0.0
    for _ in range(int(40 / (1.0 - m))):
        et += p
        p = -np.expm1(-m * p)
    return et


def iei_prediction(row):
    """Exact for iid noise and raw zero cutoff. Approximate otherwise."""
    if row["op_mode"] == "white_noise":
        z = row["z_req"]
        p = stats.norm.cdf(z) * stats.norm.sf(z)
        return 1.0 / p
    m, h, tf, nf, z = row["m"], row["h"], row["tau_f"], row["noise_frac"], row["z_req"]
    if row["group"] == "regime1_abs" and row["theta"] == 0.0 and tf == 0.0 and nf == 0.0 and row["offspring"] == "poisson":
        # Exact discrete zero-threshold up-crossing rate: P(X_{t-1}=0) * P(I_t >= 1)
        et = exact_ET_true_poisson(m)
        return 1.0 / (np.exp(-h * et) * (1.0 - np.exp(-h)))
    if row["op_mode"] != "exact" or row["filter"] not in ("none", "exp") or row["offspring"] != "poisson":
        return np.nan
    eps = 1.0 - m
    mu = h / eps
    var_x = h / (eps * (1.0 - m * m))
    kap = 2.0 * h / m
    if tf == 0.0 and nf == 0.0:
        if row["group"] == "regime1_abs":
            return np.nan
        th = mu + z * np.sqrt(var_x)
        pdf = stats.gamma.pdf(th, a=kap, scale=mu / kap)
        sig1 = np.sqrt(m * th + h)
        p = sig1 / np.sqrt(2.0 * np.pi) * pdf
        return 1.0 / p if p > 0 else np.nan
    if tf > 0.0 and nf == 0.0:
        a = 1.0 - np.exp(-1.0 / tf)
        r = 1.0 - a
        var_fac = a * (1.0 + r * m) / ((2.0 - a) * (1.0 - r * m))
        var_y = var_x * var_fac
        RY1 = r + a * (a * m / (1.0 - r * m)) / var_fac
        th = mu + z * np.sqrt(var_y)
        # Smooth-signal approximation, matching the gamma density to two moments
        kap_eff = mu * mu / var_y
        pdf = stats.gamma.pdf(th, a=kap_eff, scale=mu / kap_eff)
        sd_ydot = np.sqrt(max(0.0, var_y * 2.0 * (1.0 - RY1)))
        p = sd_ydot * np.sqrt(max(0.0, th / mu)) / np.sqrt(2.0 * np.pi) * pdf
        return 1.0 / p if p > 0 else np.nan
    if tf > 0.0 and nf > 0.0:
        # Noise-dominated Gamma-CIR formula (uses stationary Gamma shape kappa = 2h/m)
        sd_y = np.sqrt(kap)
        se = nf * sd_y
        sd_z = np.sqrt(sd_y * sd_y + se * se)
        th = kap + z * sd_z
        def integ(y):
            u = (th - y) / se
            c = stats.norm.cdf(u)
            return stats.gamma.pdf(y, a=kap, scale=1.0) * c * (1.0 - c)
        p, _ = integrate.quad(integ, max(0.0, th - 12.0 * se), th + 12.0 * se, limit=200)
        return 1.0 / p if p > 0 else np.nan
    return np.nan


def json_ready(item):
    """Use JSON null for undefined estimates rather than nonstandard NaN."""
    if isinstance(item, dict):
        return {k: json_ready(v) for k, v in item.items()}
    if isinstance(item, list):
        return [json_ready(v) for v in item]
    if isinstance(item, (float, np.floating)) and not np.isfinite(item):
        return None
    if isinstance(item, np.generic):
        return item.item()
    return item


def main():
    root = os.path.dirname(os.path.abspath(__file__))
    data_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(root, "data")
    fig_dir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(root, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    df = pd.read_csv(os.path.join(data_dir, "summary.csv"))
    results = {}

    # 1. Exact capacity bound assertion (Section 2.1)
    obs_df = df[df["op_mode"].isin(["exact", "spitzner", "white_noise"]) & (df["n_av"] > 0)]
    total_cap_viol = int(obs_df["cap_violations"].sum())
    max_s_over_d_ratio = float(obs_df["max_S_over_D_ratio"].max())
    results["theorem1_capacity"] = {
        "total_avalanches_checked": int(obs_df["n_av"].sum()),
        "total_cap_violations": total_cap_viol,
        "max_observed_S_over_T_dt": max_s_over_d_ratio,
        "max_gamma_2_30_all_exact": float(df[df["op_mode"] == "exact"]["gam_2_30"].max()),
        "median_gamma_2_30_all_exact": float(df[df["op_mode"] == "exact"]["gam_2_30"].median()),
    }
    assert total_cap_viol == 0, f"Capacity bound violated {total_cap_viol} times!"
    print(f"[Section 2.1] Checked {results['theorem1_capacity']['total_avalanches_checked']:,} avalanches: "
          f"0 capacity violations, max S/(T/dt_s)={max_s_over_d_ratio:.4f}, "
          f"median gamma={results['theorem1_capacity']['median_gamma_2_30_all_exact']:.3f}")

    # 2. Exact Poisson null at dt=<IEI>
    pnull = exact_poisson_null_at_iei()
    results["poisson_null"] = {k: v for k, v in pnull.items() if k not in ("p_S", "p_D")}
    print(f"[Poisson null dt=<IEI>] E[D]={pnull['E_D']:.4f}, E[S]={pnull['E_S']:.4f}, "
          f"tau[1+]={pnull['tau_1']:.4f} (KS={pnull['ks_s1']:.4f}), alpha[1+]={pnull['alpha_1']:.4f} (KS={pnull['ks_d1']:.4f})")

    # 3. Exact P0 and comparison to critical-limit scaling predictions
    zex = df[(df["group"] == "zero_excursion") & (df["offspring"] == "poisson")].copy()
    et_9995 = exact_ET_true_poisson(0.9995)
    zex_rows = []
    for _, r in zex.iterrows():
        kap = 2.0 * r["h"]  # variance at m=1 is one for Poisson
        p0_th = float(np.exp(-r["h"] * et_9995))
        tau_th = 1.5 - 0.5 * kap if kap < 1.0 else (0.5 * (1. + kap) if 1 < kap < 3 else np.nan)
        alp_th = 2.0 - kap if kap < 1.0 else (kap if kap > 1 else np.nan)
        zex_rows.append({
            "h": float(r["h"]), "kappa": float(kap),
            "p0_sim": float(r["p_zero"]), "p0_exact": p0_th,
            "tau_sim": float(r["tau_w"]), "tau_theory": tau_th,
            "alpha_sim": float(r["alp_w"]), "alpha_theory": float(alp_th),
            "gamma_sim": float(r["gam_2_30"]), "n_av": int(r["n_av"]),
        })
    results["zero_excursion"] = zex_rows
    print("\n[Section 2.2] Zero-threshold unfiltered excursions (m=0.9995, Poisson):")
    for zr in zex_rows:
        tth = f"{zr['tau_theory']:.3f}" if np.isfinite(zr["tau_theory"]) else "n/a  "
        print(f"  h={zr['h']:.3f} kap={zr['kappa']:.3f} P0={zr['p0_sim']:.5f} (ex={zr['p0_exact']:.5f}) "
              f"tau={zr['tau_sim']:.3f} (th={tth}) alp={zr['alpha_sim']:.3f} (th={zr['alpha_theory']:.3f}) gam={zr['gamma_sim']:.3f}")

    # 4. Analytical <IEI>_obs validation (Section 2.3 — includes tauf_sweep, drive_sweep, r1_th0.0, low_snr_cox)
    iei_checks = []
    iei_groups = ["white_noise_null", "regime1_abs", "regime2_m_conv", "phase_nf_z",
                  "regime3_scaled_tf", "tauf_sweep", "drive_sweep", "low_snr_cox"]
    for _, r in df[df["group"].isin(iei_groups)].iterrows():
        if abs(r["dt_mult"] - 1.0) > 0.15 or r["phase_shift"] != 0:
            continue
        pred = iei_prediction(r)
        if np.isfinite(pred):
            iei_checks.append({
                "label": r["label"], "group": r["group"],
                "iei_sim": float(r["mean_iei"]), "iei_pred": float(pred),
                "ratio": float(r["mean_iei"] / pred),
            })
    results["iei_validation"] = iei_checks
    ratios_all = [x["ratio"] for x in iei_checks]
    results["iei_ratio_summary"] = {
        "definition": "simulated divided by predicted", "n": len(ratios_all),
        "min_q25_median_q75_max": np.percentile(ratios_all,[0,25,50,75,100]).tolist()
    }
    print(f"\n[Section 2.3] Analytic <IEI>_obs validation across {len(iei_checks)} runs: "
          f"median ratio={np.median(ratios_all):.4f}, IQR=[{np.percentile(ratios_all,25):.4f}, {np.percentile(ratios_all,75):.4f}], "
          f"range=[{min(ratios_all):.4f}, {max(ratios_all):.4f}]")

    # 5. Historical descriptive comparisons on saved (capped) PMFs
    pmf_dir = os.path.join(data_dir, "pmf")
    pmf_reports = {}
    print("\n[PMF CSN + Vuong LLR Analysis]")
    for fname in sorted(os.listdir(pmf_dir)):
        if not fname.endswith(".csv"):
            continue
        key = fname[:-4]
        pmf = load_pmf(os.path.join(pmf_dir, fname))
        rep = {}
        for kind in ("S", "D"):
            vals, cnts, sumS = pmf[kind]
            if cnts.sum() < 200 or len(vals) < 3:
                continue
            a1, se1, n1 = discrete_pl_mle_untrunc(vals, cnts, 1)
            ks1 = discrete_pl_ks_untrunc(vals, cnts, 1, a1)
            opt = csn_optimal_xmin(vals, cnts, xmin_max=25, min_tail=250)
            # Vuong tests at fixed xmin=3 (S) / 2 (D) AND at optimal xmin
            xm_fix = 3 if kind == "S" else 2
            af, sef, nf_cnt = discrete_pl_mle_untrunc(vals, cnts, xm_fix)
            ksf = discrete_pl_ks_untrunc(vals, cnts, xm_fix, af)
            llr_fix = vuong_llr_suite(vals, cnts, xm_fix, af) if np.isfinite(af) else {}
            llr_opt = vuong_llr_suite(vals, cnts, opt["xmin"], opt["alpha"]) if np.isfinite(opt["alpha"]) else {}
            # Truncated PL over [3, 50] / [2, 30]
            hi_w = 50 if kind == "S" else 30
            aw, ksw, nw = discrete_pl_mle_trunc(vals, cnts, xm_fix, hi_w)
            rep[kind] = {
                "xmin1": {"alpha": a1, "se": se1, "ks": ks1, "n": n1},
                "xmin_fix": {"xmin": xm_fix, "alpha": af, "se": sef, "ks": ksf, "n": nf_cnt, "llr": llr_fix},
                "xmin_opt": {**opt, "llr": llr_opt},
                "trunc_win": {"lo": xm_fix, "hi": hi_w, "alpha": aw, "ks": ksw, "n": nw},
            }
        pmf_reports[key] = rep
        if "S" in rep and "D" in rep:
            s_o, d_o = rep["S"]["xmin_opt"], rep["D"]["xmin_opt"]
            s_f, d_f = rep["S"]["xmin_fix"], rep["D"]["xmin_fix"]
            ze_s = s_f["llr"].get("vs_exp", {}).get("z", np.nan)
            zl_s = s_f["llr"].get("vs_lognormal", {}).get("z", np.nan)
            zt_s = s_f["llr"].get("vs_trunc_pl", {}).get("2dLL", np.nan)
            ze_d = d_f["llr"].get("vs_exp", {}).get("z", np.nan)
            zl_d = d_f["llr"].get("vs_lognormal", {}).get("z", np.nan)
            print(f"  {key:28s} | S[3+]:{s_f['alpha']:.2f}(KS={s_f['ks']:.3f},zE={ze_s:+.1f},zLN={zl_s:+.1f}) "
                  f"S_opt(xm={s_o['xmin']}):{s_o['alpha']:.2f}(KS={s_o['ks']:.3f}) | "
                  f"D[2+]:{d_f['alpha']:.2f}(KS={d_f['ks']:.3f},zE={ze_d:+.1f},zLN={zl_d:+.1f}) "
                  f"D_opt(xm={d_o['xmin']}):{d_o['alpha']:.2f}(KS={d_o['ks']:.3f})")
    results["pmf_csn_llr"] = pmf_reports

    # 6. Multi-seed SE summary
    se_rep = {}
    for pref in ("se_r2", "se_bp", "se_r4"):
        sub = df[(df["group"] == "seed_err") & (df["label"].str.startswith(pref))]
        se_rep[pref] = {}
        for col in ("mean_iei", "cv_iei", "mean_S", "mean_D", "tau_1", "tau_3", "tau_w", "alp_1", "alp_2", "alp_w", "gam_2_30"):
            vals_c = sub[col].to_numpy(float)
            se_rep[pref][col] = {"mean": float(np.nanmean(vals_c)), "sd": float(np.nanstd(vals_c, ddof=1)),
                                 "se": float(np.nanstd(vals_c, ddof=1) / np.sqrt(np.sum(np.isfinite(vals_c))))}
    results["multi_seed_se"] = se_rep
    print("\n[Multi-seed SE (5 seeds, N=2.5e7)]")
    for pref, d in se_rep.items():
        print(f"  {pref}: <IEI>={d['mean_iei']['mean']:.2f}±{d['mean_iei']['se']:.2f}, "
              f"<S>={d['mean_S']['mean']:.2f}±{d['mean_S']['se']:.2f}, "
              f"<D>={d['mean_D']['mean']:.2f}±{d['mean_D']['se']:.2f}, "
              f"tau_w={d['tau_w']['mean']:.3f}±{d['tau_w']['se']:.3f}, "
              f"alp_w={d['alp_w']['mean']:.3f}±{d['alp_w']['se']:.3f}, "
              f"gam={d['gam_2_30']['mean']:.3f}±{d['gam_2_30']['se']:.3f}")

    # 7. Original screens on the original mean-IEI rows. Calibration is in calibrate.py.
    ex1 = df[(df["op_mode"] == "exact") & (np.abs(df["dt_mult"] - 1.0) < 0.15) & (df["phase_shift"] == 0) & (df["n_av"] >= 200)].copy()
    ex1["hit_1plus_naive"] = (ex1["tau_1"].between(1.35, 1.65)) & (ex1["alp_1"].between(1.80, 2.20))
    ex1["hit_win_naive"] = (ex1["tau_w"].between(1.35, 1.65)) & (ex1["alp_w"].between(1.80, 2.20))
    ex1["hit_strict_crack"] = (
        ex1["tau_3"].between(1.35, 1.65) & ex1["alp_2"].between(1.80, 2.20)
        & (ex1["ks_s3"] < 0.03) & (ex1["ks_d2"] < 0.03)
        & ex1["gam_2_30"].between(1.70, 2.30)
    )
    core1 = ex1[~ex1["group"].isin(["len_conv", "seed_err"])].copy()
    results["historical_screen"] = {
        "n_exact_runs_at_1x_iei": int(len(ex1)),
        "hit_1plus_naive_32_2": int(ex1["hit_1plus_naive"].sum()),
        "hit_win_naive_32_2": int(ex1["hit_win_naive"].sum()),
        "hit_win_labels": list(ex1[ex1["hit_win_naive"]]["label"]),
        "hit_strict_crackling_32_2": int(ex1["hit_strict_crack"].sum()),
        "n_core_rows": int(len(core1)),
        "core_hit_1plus_naive_32_2": int(core1["hit_1plus_naive"].sum()),
        "core_hit_win_naive_32_2": int(core1["hit_win_naive"].sum()),
        "core_hit_win_labels": list(core1[core1["hit_win_naive"]]["label"]),
        "core_hit_strict_crackling_32_2": int(core1["hit_strict_crack"].sum()),
        "frac_tau1_near_15": float(ex1["tau_1"].between(1.35, 1.65).mean()),
        "frac_alp1_near_20": float(ex1["alp_1"].between(1.80, 2.20).mean()),
    }
    print(f"\n[Original screens: {len(core1)} core / {len(ex1)} total exact runs at dt=<IEI>]")
    print(f"  Naive xmin=1 in [1.35,1.65]x[1.80,2.20]: {results['historical_screen']['core_hit_1plus_naive_32_2']}/{len(core1)} core ({results['historical_screen']['hit_1plus_naive_32_2']}/{len(ex1)} total)")
    print(f"  Fixed-window [3,50]x[2,30] in box:       {results['historical_screen']['core_hit_win_naive_32_2']}/{len(core1)} core -> {results['historical_screen']['core_hit_win_labels']}")
    print(f"  Historical both KS<0.03 + gamma in [1.7,2.3]: {results['historical_screen']['core_hit_strict_crackling_32_2']}/{len(core1)} core ({results['historical_screen']['hit_strict_crackling_32_2']}/{len(ex1)} total)")

    # Save full JSON report
    with open(os.path.join(data_dir, "analysis_results.json"), "w") as f:
        json.dump(json_ready(results), f, indent=2, allow_nan=False)
        f.write("\n")

    # Figures for the original parameter grid
    make_figures(df, pmf_dir, fig_dir, pnull, zex_rows, iei_checks)
    print(f"\nSaved analysis_results.json and figures to {fig_dir}")


def make_figures(df, pmf_dir, fig_dir, pnull, zex_rows, iei_checks):
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

    # Figure 1: Exact limiting laws vs PC-002131 operator (log-binned P(S) and P(D))
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.1))
    curves = [
        ("true_lin_poisson_m0.9990", "True lineage ($m=0.999$)", "#111111", "-", 2.0),
        ("raw_m0.9990_h0.0050_dt1", r"Raw spikes ($\Delta t=1, h=0.005$)", "#2b8cbe", "--", 1.7),
        ("r1_th0.0_m0.999", r"$\theta=0, h=0.005, \rho=0$", "#d95f02", "-", 1.8),
        ("r2_h0.05_z1.0_m0.9990", r"$z=1, h=0.05, \tau_f=0$", "#7570b3", "-", 1.7),
        ("pz_nf0.20_z1.0", r"$z=1, \tau_f=5, \rho=0.2$", "#e7298a", "-", 1.7),
        ("bp50_z0_nf02_m0.9990", r"bandpass, $z=0, \rho=0.2$", "#1b9e77", "-", 1.7),
    ]
    for key, lbl, col, ls, lw in curves:
        p = os.path.join(pmf_dir, key + ".csv")
        if not os.path.exists(p):
            continue
        pmf = load_pmf(p)
        xs, ys = log_bin_slopes(*pmf["S"][:2],pmf["S_total"])
        axes[0].loglog(xs, ys, color=col, ls=ls, lw=lw, label=lbl)
        xd, yd = log_bin_slopes(*pmf["D"][:2],pmf["D_total"])
        axes[1].loglog(xd, yd, color=col, ls=ls, lw=lw, label=lbl)
    # Exact Poisson null overlay
    sv = np.arange(1, len(pnull["p_S"]) + 1)
    axes[0].loglog(sv[:35], pnull["p_S"][:35], "k:", lw=1.3, label=r"Poisson null ($\Delta t=\langle\mathrm{IEI}\rangle$)")
    dv = np.arange(1, 25)
    axes[1].loglog(dv, pnull["p_D"][:24], "k:", lw=1.3, label=r"Geom($e^{-1}$) null")
    # Reference slopes
    xx = np.logspace(0.5, 3.2, 50)
    axes[0].loglog(xx, 0.28 * xx ** (-1.5), color="#666666", ls="-.", lw=1.0, alpha=0.8)
    axes[0].text(120, 0.0005, r"$S^{-3/2}$", fontsize=9, color="#444444")
    xd_ref = np.logspace(0.4, 2.3, 50)
    axes[1].loglog(xd_ref, 0.35 * xd_ref ** (-2.0), color="#666666", ls="-.", lw=1.0, alpha=0.8)
    axes[1].text(115, 0.00031, r"$D^{-2}$", fontsize=9, color="#444444")

    axes[0].set_xlabel(r"Avalanche size $S$")
    axes[0].set_ylabel(r"$P(S)$")
    axes[0].set_title(r"(a) Size distribution ($m=0.999$)")
    axes[0].set_xlim(0.9, 1e4)
    axes[0].set_ylim(1e-7, 1.0)
    axes[1].set_xlabel(r"Avalanche duration $D$ (bins)")
    axes[1].set_ylabel(r"$P(D)$")
    axes[1].set_title(r"(b) Duration distribution ($m=0.999$)")
    axes[1].set_xlim(0.9, 1e3)
    axes[1].set_ylim(1e-7, 1.0)
    axes[0].legend(fontsize=6.6, frameon=False, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig1_pmf_comparison.png"), dpi=160)
    plt.close(fig)

    # Figure 2: Section 2.2 (ABBM indices and finite returns) + Section 2.3 (IEIs)
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.0))
    ks = np.array([r["kappa"] for r in zex_rows])
    ts = np.array([r["tau_sim"] for r in zex_rows])
    al = np.array([r["alpha_sim"] for r in zex_rows])
    kgrid = np.linspace(0, 0.995, 100)
    axes[0].plot(kgrid, 1.5 - 0.5 * kgrid, "-", color="#2b8cbe", lw=1.8, label=r"$\tau=3/2-\kappa/2$")
    axes[0].plot(kgrid, 2.0 - kgrid, "-", color="#d95f02", lw=1.8, label=r"$\alpha=2-\kappa$")
    kg2 = np.linspace(1.005, 1.6, 40)
    axes[0].plot(kg2, kg2, "--", color="#d95f02", lw=1.4, label=r"$\kappa>1$ ($\alpha=\kappa$)")
    axes[0].plot(kg2, 0.5 * (1.0 + kg2), "--", color="#2b8cbe", lw=1.4, label=r"$1<\kappa<3$ ($\tau=(1+\kappa)/2$)")
    axes[0].scatter(ks, ts, color="#2b8cbe", s=38, zorder=4, label=r"Sim $\hat{\tau}$ ($m=0.9995$)")
    axes[0].scatter(ks, al, color="#d95f02", s=38, marker="s", zorder=4, label=r"Sim $\hat{\alpha}$ ($m=0.9995$)")
    axes[0].axvline(1.0, color="#888888", ls=":", lw=1.0)
    axes[0].set_xlabel(r"Poisson drive $\kappa = 2h$ at criticality")
    axes[0].set_ylabel("Exponent")
    axes[0].set_title(r"(a) Raw excursions and critical reference indices")
    axes[0].legend(fontsize=6.8, frameon=False)
    axes[0].set_ylim(0.9, 2.15)

    g_cols = {"white_noise_null": "#111111", "regime1_abs": "#d95f02", "regime2_m_conv": "#7570b3",
              "phase_nf_z": "#e7298a", "regime3_scaled_tf": "#1b9e77",
              "tauf_sweep": "#66a61e", "drive_sweep": "#e6ab02", "low_snr_cox": "#2b8cbe"}
    g_lbls = {"white_noise_null": "White noise null", "regime1_abs": r"Regime I ($\theta=0$)",
              "regime2_m_conv": "Regime II (counts)", "phase_nf_z": "Regime III/IV (exp+noise)",
              "regime3_scaled_tf": r"Regime III ($\varepsilon \tau_f=0.02$)",
              "tauf_sweep": r"$\tau_f$ sweep", "drive_sweep": r"$h$ sweep", "low_snr_cox": r"High noise ($\rho\geq 0.8$)"}
    for g in g_cols:
        sub = [x for x in iei_checks if x["group"] == g]
        if not sub:
            continue
        axes[1].loglog([x["iei_pred"] for x in sub], [x["iei_sim"] for x in sub], "o",
                       color=g_cols[g], ms=5.0, alpha=0.85, label=g_lbls[g])
    mn = min(min(x["iei_pred"] for x in iei_checks), min(x["iei_sim"] for x in iei_checks)) * 0.8
    mx = max(max(x["iei_pred"] for x in iei_checks), max(x["iei_sim"] for x in iei_checks)) * 1.2
    axes[1].loglog([mn, mx], [mn, mx], "k--", lw=1.0)
    axes[1].set_xlabel(r"Analytic $\langle\mathrm{IEI}\rangle_{\mathrm{obs}}$ prediction")
    axes[1].set_ylabel(r"Simulated $\langle\mathrm{IEI}\rangle_{\mathrm{obs}}$")
    axes[1].set_title(r"(b) Predicted and measured inter-event intervals")
    axes[1].legend(fontsize=7.0, frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_exact_theory.png"), dpi=160)
    plt.close(fig)

    # Figure 3: Scaling with eps = 1-m across Regimes I, II, III, IV
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.0))
    # Left: <IEI>_obs vs 1/eps
    r1 = df[(df["group"] == "regime1_abs") & (df["theta"] == 1.5)]
    r2_05 = df[(df["group"] == "regime2_m_conv") & (df["h"] == 0.05) & (df["z_req"] == 1.0) & (np.abs(df["dt_mult"] - 1.0) < 0.05) & (df["phase_shift"] == 0)]
    r2_5 = df[(df["group"] == "regime2_m_conv") & (df["h"] == 5.0) & (df["z_req"] == 1.0)]
    r3 = df[df["group"] == "regime3_scaled_tf"]
    bp = df[(df["group"] == "bandpass_chatter") & (np.abs(df["dt_mult"] - 1.0) < 0.15)]
    for sub, lbl, col, mk in [
        (r1, r"I, $\theta=1.5, h=0.005$", "#d95f02", "o"),
        (r2_05, r"II, $z=1, h=0.05, \tau_f=0$", "#7570b3", "s"),
        (r2_5, r"II, $z=1, h=5.0, \tau_f=0$", "#2b8cbe", "^"),
        (r3, r"III, $\varepsilon \tau_f=0.02,\ \rho=0$", "#1b9e77", "D"),
        (bp, r"IV (bandpass), $z=0, \rho=0.2$", "#e7298a", "v"),
    ]:
        sub = sub.sort_values("m")
        tc = 1.0 / (1.0 - sub["m"])
        axes[0].loglog(tc, sub["mean_iei"], mk + "-", color=col, lw=1.4, ms=5, label=lbl)
        axes[1].loglog(tc, sub["mean_S"], mk + "-", color=col, lw=1.4, ms=5, label=lbl)
    tc_ref = np.logspace(1.3, 3.6, 40)
    axes[0].loglog(tc_ref, 18.0 * tc_ref ** 0.5, "k:", lw=1.0, label=r"$\propto \varepsilon^{-1/2}$")
    axes[0].loglog(tc_ref, 1.5 * tc_ref, "k--", lw=1.0, label=r"$\propto \varepsilon^{-1}$")
    axes[1].loglog(tc_ref, 1.8 * tc_ref ** 0.25, "k:", lw=1.0, label=r"$\propto \varepsilon^{-1/4}$")
    axes[1].axhline(pnull["E_S"], color="#444444", ls="--", lw=1.0, label=r"Poisson $e/(1-e^{-1})=4.30$")
    axes[0].set_xlabel(r"Inverse distance to criticality $(1-m)^{-1}$")
    axes[0].set_ylabel(r"$\langle\mathrm{IEI}\rangle_{\mathrm{obs}}$")
    axes[0].set_title(r"(a) Observed mean IEI scaling as $m\to 1$")
    axes[1].set_xlabel(r"Inverse distance to criticality $(1-m)^{-1}$")
    axes[1].set_ylabel(r"Mean peak count at one mean IEI")
    axes[1].set_title(r"(b) Mean avalanche size as $m\to 1$")
    axes[0].legend(fontsize=6.5, frameon=False, loc="upper left")
    axes[1].legend(fontsize=6.5, frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_m_scaling_regimes.png"), dpi=160)
    plt.close(fig)

    # Figure 4: (noise_frac x z) heatmaps of tau_w, alpha_w, KS_S, gamma at m=0.999, tau_f=5
    ph = df[(df["group"] == "phase_nf_z") & (df["phase_shift"] == 0)
            & (np.abs(df["dt_mult"]-1.)<.15)].copy()
    if len(ph) > 0:
        nfs = sorted(ph["noise_frac"].unique())
        zs = sorted(ph["z_req"].unique())
        fig, axes = plt.subplots(2, 2, figsize=(9.2, 7.0))
        panels = [
            ("tau_w", r"Fitted $\hat{\tau}_{\mathrm{win}}$ on $[3,50]$ (target $1.5$)", 0.5, 2.5, "RdBu_r"),
            ("alp_w", r"Fitted $\hat{\alpha}_{\mathrm{win}}$ on $[2,30]$ (target $2.0$)", 1.3, 4.5, "RdBu_r"),
            ("ks_s3", r"KS distance ($S\geq 3$ untruncated PL)", 0.0, 0.30, "viridis"),
            ("gam_2_30", r"Conditional-mean slope $\hat{\gamma}$ over $D=2$–$30$", 0.9, 1.8, "magma"),
        ]
        for ax, (col, title, vmin, vmax, cmap) in zip(axes.ravel(), panels):
            mat = np.full((len(nfs), len(zs)), np.nan)
            for i, nf in enumerate(nfs):
                for j, z in enumerate(zs):
                    sel = ph[(ph["noise_frac"] == nf) & (ph["z_req"] == z)]
                    if len(sel):
                        mat[i, j] = sel[col].iloc[0]
            norm = (matplotlib.colors.TwoSlopeNorm(vmin=vmin, vcenter=2., vmax=vmax)
                    if col == 'alp_w' else matplotlib.colors.Normalize(vmin, vmax))
            im = ax.imshow(mat, origin="lower", aspect="auto", cmap=cmap, norm=norm)
            ax.set_xticks(range(len(zs)))
            ax.set_xticklabels([f"{z:g}" for z in zs])
            ax.set_yticks(range(len(nfs)))
            ax.set_yticklabels([f"{nf:.2f}" for nf in nfs])
            ax.set_xlabel(r"Cutoff $z = (\theta-\mu_Z)/\sigma_Z$")
            ax.set_ylabel(r"Noise ratio $\rho = \sigma_\eta/\sigma_Y$")
            ax.set_title(title, fontsize=9)
            for i in range(len(nfs)):
                for j in range(len(zs)):
                    if np.isfinite(mat[i, j]):
                        color = im.cmap(im.norm(mat[i,j]))[:3]
                        dark = np.dot(color, [.299, .587, .114]) < .53
                        ax.text(j, i, f"{mat[i,j]:.2f}", ha="center", va="center", fontsize=8,
                                color="white" if dark else "black")
                    else:
                        ax.text(j, i, "–", ha="center", va="center", color="#666666")
            fig.colorbar(im, ax=ax, shrink=0.85)
        fig.suptitle(r"Original cutoff and noise scan at one mean IEI ($m=0.999, h=0.1, \tau_f=5$)", fontsize=10.5)
        fig.tight_layout(rect=[0, 0, 1, 0.96])
        fig.savefig(os.path.join(fig_dir, "fig4_phase_map_nf_z.png"), dpi=160)
        plt.close(fig)


if __name__ == "__main__":
    main()

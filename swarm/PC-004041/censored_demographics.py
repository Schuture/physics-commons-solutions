#!/usr/bin/env python3
"""
Exact Left-/Right-Censored Hierarchical Bayesian Demographics & Survival Analysis
for PC-004041: Coexistence and M_BH / M_NSC mass ratios in nearby galaxies.

Computes:
1. Published detection-only benchmarks (Greene+2020 ~0.25; Neumayer+2020 full/low-mass).
2. Exact non-parametric reverse Kaplan-Meier survival curves for left-censored log(M_BH/M_NSC).
3. Exact 2D grid-marginalized identifiability frontier p(f_BH|NSC, mu | data) in 10^9-10^10 Msun
   (and 10^8.8-10^10.3 Msun), with explicit quadrature convergence checks (N_grid = 80, 160, 320).
4. Multi-chain Adaptive Metropolis MCMC + Importance-Sampled Bayesian Evidence (ln Z) + BIC/WAIC
   across models E0..E5 on Scope I (N=43 nucleated intact galaxies) and Scope II (N=54 all intact
   galaxies including 11 NSC upper limits).
5. Full systematic sensitivity matrix:
   - Neumayer & Walcher (2012) M_BH^max vs M_BH^best upper limits
   - Sharp Tobit vs soft finite-CL likelihood (k_CL = 3, 2, 1; Gauss-Hermite N_GH = 32, 64, 128)
   - NGC 5102/5206 total (NSC1+2) vs core-only (NSC1, Greene+2020 Supplemental Table 2)
   - Excluding marginal NGC 205; FCC 47 free-IMF vs MW-IMF; NGC 4395 dynamical vs RM low mass
   - Broad vs weakly informative priors
   - Intact galaxies vs including stripped-nucleus UCDs (N=63)
"""

import csv
import json
import math
import os
import numpy as np
from scipy.special import ndtr, log_ndtr, logsumexp, erf
from scipy.optimize import minimize

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CATALOG_CSV = os.path.join(SCRIPT_DIR, "bh_nsc_dynamical_catalog.csv")
OUT_JSON = os.path.join(SCRIPT_DIR, "demographics_results.json")


def load_catalog(variant="baseline"):
    """Load verified catalog with optional systematic variant."""
    rows = []
    with open(CATALOG_CSV) as f:
        for r in csv.DictReader(f):
            obj = r["object"]
            gt = int(r["galtype"])
            lm = float(r["log_mstar"]) if r["log_mstar"] != "" else np.nan
            lbh = float(r["log_mbh"])
            ebh = float(r["err_log_mbh"])
            bul = int(r["bh_ulimit"])
            lnsc = float(r["log_mnsc"])
            ensc = float(r["err_log_mnsc"])
            nul = int(r["nsc_ulimit"])
            lbh_alt = float(r["log_mbh_alt"]) if r["log_mbh_alt"] != "" else np.nan
            ult = r["ul_type"]

            # Apply systematic variants
            if variant == "nw12_best" and ult == "ul_mlmin_max" and not np.isnan(lbh_alt):
                lbh = lbh_alt
            elif variant == "gsh20_nsc1_core":
                if obj == "NGC5102":
                    lnsc = np.log10(7.1e6)  # Nguyen+2018 Table 4 NSC 1 core
                elif obj == "NGC5206":
                    lnsc = np.log10(1.7e6)  # Nguyen+2018 Table 4 NSC 1 core
            elif variant == "no_ngc205" and obj == "NGC205":
                continue
            elif variant == "fcc47_mwimf" and obj == "NGC1336/FCC47":
                lbh = lbh_alt  # 7.85 MW-IMF
            elif variant == "ngc4395_rmlow" and obj == "NGC4395":
                lbh = lbh_alt  # 3.96 RM low

            rows.append({
                "object": obj, "galtype": gt, "log_mstar": lm,
                "log_mbh": lbh, "err_log_mbh": ebh, "bh_ulimit": bul,
                "log_mnsc": lnsc, "err_log_mnsc": ensc, "nsc_ulimit": nul,
                "log_q": lbh - lnsc, "ul_type": ult, "in_nsb20": int(r["in_nsb20"])
            })
    return rows


def reverse_kaplan_meier_left(y_vals, is_ul):
    """
    Exact non-parametric reverse Kaplan-Meier CDF F(y) = P(Y <= y) for left-censored data.
    Map Z = -Y (right-censored when is_ul=1); S_Z(z) = P(Z > z) = P(Y < -z) = F(y^-).
    Returns sorted thresholds y_grid, F_hat(y), Greenwood std err, median (or upper bound).
    """
    z = -np.asarray(y_vals, dtype=float)
    event = 1 - np.asarray(is_ul, dtype=int)  # 1 = exact detection, 0 = right-censored in Z
    order = np.argsort(z)
    z_s = z[order]
    e_s = event[order]
    n = len(z_s)

    # Distinct event times
    uniq_events = np.unique(z_s[e_s == 1])
    S = 1.0
    var_sum = 0.0
    points = []
    for t in uniq_events:
        at_risk = np.sum(z_s >= t)
        d = np.sum((z_s == t) & (e_s == 1))
        S *= (1.0 - d / at_risk)
        if at_risk > d:
            var_sum += d / (at_risk * (at_risk - d))
        se = S * math.sqrt(var_sum) if var_sum > 0 else 0.0
        # S(t+) = P(Z > t) = P(Y < -t) = F((-t)-)
        points.append((-t, S, se, int(at_risk), int(d)))
    # Sort ascending in y
    points.sort(key=lambda x: x[0])
    # In reverse KM, as y decreases (z increases), F(y) decreases from 1 toward S_min.
    # Median is y where F(y) crosses 0.5; if S_min > 0.5, median is strictly <= min_det_y!
    # More precisely, F(y) = 1 at y > max(z_s)=-min(z_s), drops at detections going downwards.
    # Wait: S(t) = P(Z >= t) drops as t increases (= y decreases). So at y = -t:
    # F(y^-) = S(t+), F(y^+) = S(t-).
    S_min = S  # survival mass remaining below the smallest detection (i.e. at Y < min_det)
    median_y = None
    median_is_ul = False
    prev_S = 1.0
    for y_pt, s_after, se, ar, d in reversed(points):
        # Going from largest y downwards: before step F = prev_S, after step F = s_after
        if prev_S >= 0.5 and s_after <= 0.5:
            median_y = y_pt
            break
        prev_S = s_after
    n_det = int(np.sum(event == 1))
    n_ul = int(np.sum(event == 0))
    unidentified_no_det = (n_det == 0)
    if unidentified_no_det:
        median_y = None
        median_is_ul = True
    elif median_y is None:
        # Even at the lowest detection, F >= 0.5 -> at least 50% of mass lies at or below min detection!
        median_is_ul = True
        median_y = float(np.min(y_vals[event == 1]))
    else:
        median_y = float(median_y)
    return {
        "n_total": int(n),
        "n_det": n_det,
        "n_ul": n_ul,
        "unidentified_no_detections": bool(unidentified_no_det),
        "S_tail_below_min_det": float(S_min),
        "km_median_log_q": median_y,
        "km_median_is_upper_bound": bool(median_is_ul),
        "det_only_median_log_q": float(np.median(y_vals[event == 1])) if n_det > 0 else None,
        "ul_median_log_q": float(np.median(y_vals[event == 0])) if n_ul > 0 else None,
        "ul_min_log_q": float(np.min(y_vals[event == 0])) if n_ul > 0 else None,
        "curve": [(float(p[0]), float(p[1]), float(p[2])) for p in points],
    }


def log_prob_left_soft(y_ul, mu, sig, k_cl, gh_x, gh_w):
    """
    Soft left-censored likelihood integral via Gauss-Hermite quadrature:
    I = int Phi(k_cl * (1 - 10^{y - y_ul})) * N(y; mu, sig^2) dy
      = (1/sqrt(pi)) * sum_j w_j * Phi(k_cl * (1 - 10^{mu + sqrt(2)*sig*x_j - y_ul}))
    Exact Tobit limit recovered as k_cl -> infinity.
    """
    # Vectorized over data points (shape N) and GH nodes (shape M)
    y_nodes = mu[:, None] + math.sqrt(2.0) * sig[:, None] * gh_x[None, :]
    arg = k_cl * (1.0 - np.power(10.0, np.clip(y_nodes - y_ul[:, None], -30.0, 6.0)))
    # Use log_ndtr for numerical stability
    log_p = log_ndtr(arg) + np.log(gh_w[None, :]) - 0.5 * math.log(math.pi)
    return logsumexp(log_p, axis=1)


def log_lik_nucleated(mu, sigma, f_occ, y, s_det, s_ul, is_ul, k_cl=None, gh_x=None, gh_w=None):
    """
    Exact censored zero-inflated log-likelihood for nucleated galaxies (Scope I):
      det:  log [ f * N(y; mu, sigma^2 + s_det^2) ]
      UL:   log [ (1 - f) + f * P(ND | mu, sigma, y_ul) ]
    """
    ll = np.empty_like(y)
    det_m = (is_ul == 0)
    ul_m = (is_ul == 1)

    if np.any(det_m):
        var = sigma * sigma + s_det[det_m] ** 2
        ll_det = -0.5 * (np.log(2.0 * np.pi * var) + (y[det_m] - mu[det_m]) ** 2 / var)
        ll[det_m] = np.log(np.clip(f_occ[det_m], 1e-15, 1.0)) + ll_det

    if np.any(ul_m):
        sig_u = np.sqrt(sigma * sigma + s_ul[ul_m] ** 2)
        if k_cl is None:
            log_cdf = log_ndtr((y[ul_m] - mu[ul_m]) / sig_u)
        else:
            log_cdf = log_prob_left_soft(y[ul_m], mu[ul_m], sig_u, k_cl, gh_x, gh_w)
        f_u = np.clip(f_occ[ul_m], 1e-15, 1.0 - 1e-15)
        # log((1-f) + f * exp(log_cdf))
        ll[ul_m] = np.logaddexp(np.log1p(-f_u), np.log(f_u) + log_cdf)

    return ll


def log_lik_full_intact(mu, sigma, f_bh, f_nsc, y, s_det, s_ul, bh_ul, nsc_ul, k_cl=None, gh_x=None, gh_w=None):
    """
    Exact left- AND right-censored likelihood for all N=54 intact galaxies (Scope II):
      - BH+NSC det (bh_ul=0, nsc_ul=0): f_bh * f_nsc * N(y; mu, sigma^2+s_det^2)
        (conditioned on observation class: for nucleated sample -> f_bh; for BH-selected -> f_nsc;
         here we treat the joint 3-outcome probability cleanly:
         P(both) = f_bh * f_nsc, P(NSC-only) = (1-f_bh)*f_nsc, P(BH-only) = f_bh*(1-f_nsc),
         normalized by 1 - (1-f_bh)(1-f_nsc) since every galaxy in the catalog hosts at least one central object!)
      - BH UL (bh_ul=1, nsc_ul=0): [(1 - f_bh)*f_nsc + f_bh*f_nsc * P(Y <= y_ul)] / Z_norm
      - NSC UL (bh_ul=0, nsc_ul=1): [f_bh*(1 - f_nsc) + f_bh*f_nsc * P(Y >= y_ll)] / Z_norm
    Note: when f_nsc=1 everywhere, reduces identically to Scope I for nucleated + standard right-censoring for NSC ULs!
    """
    ll = np.empty_like(y)
    fb = np.clip(f_bh, 1e-12, 1.0 - 1e-12)
    fn = np.clip(f_nsc, 1e-12, 1.0 - 1e-12)
    z_norm = np.clip(1.0 - (1.0 - fb) * (1.0 - fn), 1e-12, 1.0)

    det_m = (bh_ul == 0) & (nsc_ul == 0)
    bul_m = (bh_ul == 1) & (nsc_ul == 0)
    nul_m = (bh_ul == 0) & (nsc_ul == 1)

    if np.any(det_m):
        var = sigma * sigma + s_det[det_m] ** 2
        ll_g = -0.5 * (np.log(2.0 * np.pi * var) + (y[det_m] - mu[det_m]) ** 2 / var)
        ll[det_m] = np.log(fb[det_m] * fn[det_m] / z_norm[det_m]) + ll_g

    if np.any(bul_m):
        sig_u = np.sqrt(sigma * sigma + s_ul[bul_m] ** 2)
        if k_cl is None:
            log_cdf = log_ndtr((y[bul_m] - mu[bul_m]) / sig_u)
        else:
            log_cdf = log_prob_left_soft(y[bul_m], mu[bul_m], sig_u, k_cl, gh_x, gh_w)
        t1 = np.log((1.0 - fb[bul_m]) * fn[bul_m])
        t2 = np.log(fb[bul_m] * fn[bul_m]) + log_cdf
        ll[bul_m] = np.logaddexp(t1, t2) - np.log(z_norm[bul_m])

    if np.any(nul_m):
        sig_u = np.sqrt(sigma * sigma + s_ul[nul_m] ** 2)
        # Right-censored: P(Y >= y_ll) = 1 - Phi((y_ll - mu)/sig) = Phi((mu - y_ll)/sig)
        log_sf = log_ndtr((mu[nul_m] - y[nul_m]) / sig_u)
        t1 = np.log(fb[nul_m] * (1.0 - fn[nul_m]))
        t2 = np.log(fb[nul_m] * fn[nul_m]) + log_sf
        ll[nul_m] = np.logaddexp(t1, t2) - np.log(z_norm[nul_m])

    return ll


def low_mass_identifiability_grid(rows, lo=9.0, hi=10.0, n_grid=160, n_sig=60,
                                  galtype_filter=None, k_cl=None, n_gh=64, prior="flat"):
    """
    EXACT 2D deterministic quadrature of p(f_BH|NSC, mu | data) marginalized over sigma in [0.2, 2.0].
    Zero MCMC noise! Returns posterior summaries, 2D credible region, conditional medians at fixed f,
    and exact upper/lower bounds on f_BH|NSC at fixed mu.
    """
    sub = [r for r in rows if r["galtype"] in (1, 2) and r["nsc_ulimit"] == 0
           and lo <= r["log_mstar"] <= hi
           and (galtype_filter is None or r["galtype"] == galtype_filter)]
    y = np.array([r["log_q"] for r in sub])
    is_ul = np.array([r["bh_ulimit"] for r in sub])
    s_det = np.array([math.hypot(r["err_log_mbh"], r["err_log_mnsc"]) for r in sub])
    s_ul = np.array([r["err_log_mnsc"] for r in sub])

    gh_x, gh_w = np.polynomial.hermite.hermgauss(n_gh) if k_cl is not None else (None, None)

    f_vals = np.linspace(0.02, 0.9999, n_grid)
    mu_vals = np.linspace(-4.5, 0.0, n_grid)
    sig_vals = np.linspace(0.20, 2.00, n_sig)
    df = f_vals[1] - f_vals[0]
    dmu = mu_vals[1] - mu_vals[0]
    dsig = sig_vals[1] - sig_vals[0]

    # Log-prior on sigma: either flat on [0.2, 2.0] or weakly informative HalfNormal/LogNormal around 0.7
    if prior == "flat":
        lp_sig = np.zeros(n_sig)
        lp_f = np.zeros(n_grid)
        lp_mu = np.zeros(n_grid)
    elif prior == "informative":
        lp_sig = -0.5 * ((np.log(sig_vals) - np.log(0.75)) / 0.5) ** 2 - np.log(sig_vals)
        lp_f = np.zeros(n_grid)  # Uniform(0,1)
        lp_mu = -0.5 * ((mu_vals + 1.5) / 1.5) ** 2
    else:
        raise ValueError(prior)

    # Evaluate exact 3D log-posterior on (n_grid, n_grid, n_sig)
    # Vectorize cleanly over mu_vals for each (sig)
    log_post_2d = np.full((n_grid, n_grid), -np.inf)
    # Precompute per-datum log-density and log-cdf on (n_mu, n_sig, n_data)
    det_m = (is_ul == 0)
    ul_m = (is_ul == 1)
    n_det = int(np.sum(det_m))
    n_ul = int(np.sum(ul_m))

    # Shape: (n_mu, n_sig)
    ll_det_sum = np.zeros((n_grid, n_sig))
    if n_det > 0:
        for k_s, sig in enumerate(sig_vals):
            var = sig * sig + s_det[det_m] ** 2  # (n_det,)
            diff = y[det_m][None, :] - mu_vals[:, None]  # (n_mu, n_det)
            ll_det_sum[:, k_s] = np.sum(-0.5 * (np.log(2.0 * np.pi * var[None, :]) + diff ** 2 / var[None, :]), axis=1)

    # For ULs: precompute log_cdf[j_mu, k_sig, i_ul]
    log_cdf_ul = np.zeros((n_grid, n_sig, n_ul))
    if n_ul > 0:
        for k_s, sig in enumerate(sig_vals):
            sig_u = np.sqrt(sig * sig + s_ul[ul_m] ** 2)  # (n_ul,)
            if k_cl is None:
                z = (y[ul_m][None, :] - mu_vals[:, None]) / sig_u[None, :]
                log_cdf_ul[:, k_s, :] = log_ndtr(z)
            else:
                for j_m, mu_v in enumerate(mu_vals):
                    log_cdf_ul[j_m, k_s, :] = log_prob_left_soft(
                        y[ul_m], np.full(n_ul, mu_v), sig_u, k_cl, gh_x, gh_w
                    )

    # Integrate over sigma using trapezoidal weights in log-space
    w_sig = np.ones(n_sig) * dsig
    w_sig[0] *= 0.5
    w_sig[-1] *= 0.5
    lw_sig = np.log(w_sig) + lp_sig

    log_f = np.log(f_vals)
    log_1mf = np.log1p(-f_vals)

    for i_f in range(n_grid):
        # ll_3d[j_mu, k_sig] = n_det * log(f) + ll_det_sum + sum_ul log((1-f) + f*cdf)
        ll_slice = n_det * log_f[i_f] + ll_det_sum
        if n_ul > 0:
            t1 = log_1mf[i_f]
            t2 = log_f[i_f] + log_cdf_ul  # (n_mu, n_sig, n_ul)
            ll_slice = ll_slice + np.sum(np.logaddexp(t1, t2), axis=2)
        log_post_2d[i_f, :] = logsumexp(ll_slice + lw_sig[None, :], axis=1) + lp_f[i_f] + lp_mu

    # Normalize 2D posterior (trapezoidal)
    log_Z = logsumexp(log_post_2d) + math.log(df * dmu)
    post_2d = np.exp(log_post_2d - logsumexp(log_post_2d))  # sums to 1

    # Marginals
    p_f = np.sum(post_2d, axis=1)
    p_mu = np.sum(post_2d, axis=0)

    def quantiles(grid, probs):
        cdf = np.cumsum(probs)
        cdf /= cdf[-1]
        return [float(np.interp(q, cdf, grid)) for q in (0.05, 0.16, 0.50, 0.84, 0.95)]

    # Conditional mu quantiles at fixed f = 1.0, 0.8, 0.5, 0.3
    cond_mu_at_f = {}
    for f_target in [1.0, 0.8, 0.5, 0.3]:
        idx_f = int(np.argmin(np.abs(f_vals - min(f_target, f_vals[-1]))))
        p_row = post_2d[idx_f, :]
        p_row = p_row / np.sum(p_row)
        cond_mu_at_f[f"f={f_target:.1f}"] = quantiles(mu_vals, p_row)

    # Conditional f quantiles at fixed mu = -1.35 (ETG det median), -1.65, -2.0, -2.5
    cond_f_at_mu = {}
    for mu_target in [-1.0, -1.35, -1.65, -2.0, -2.5]:
        idx_m = int(np.argmin(np.abs(mu_vals - mu_target)))
        p_col = post_2d[:, idx_m]
        p_col = p_col / np.sum(p_col)
        cond_f_at_mu[f"mu={mu_target:.2f}"] = quantiles(f_vals, p_col)

    # Also compute conditional sigma posterior at f=1 and overall
    # Recompute marginal over (f, mu) for sigma
    ll_f1_mu_sig = n_det * np.log(0.9999) + ll_det_sum
    if n_ul > 0:
        ll_f1_mu_sig = ll_f1_mu_sig + np.sum(np.logaddexp(np.log(1e-4), np.log(0.9999) + log_cdf_ul), axis=2)
    lp_sig_f1 = logsumexp(ll_f1_mu_sig + lp_mu[:, None], axis=0) + lp_sig
    p_sig_f1 = np.exp(lp_sig_f1 - logsumexp(lp_sig_f1))

    # MAP in 2D
    imax = np.unravel_index(np.argmax(post_2d), post_2d.shape)

    return {
        "n_total": len(sub), "n_det": n_det, "n_ul": n_ul,
        "log_Z": float(log_Z),
        "f_quantiles_5_16_50_84_95": quantiles(f_vals, p_f),
        "mu_quantiles_5_16_50_84_95": quantiles(mu_vals, p_mu),
        "sigma_f1_quantiles_5_16_50_84_95": quantiles(sig_vals, p_sig_f1),
        "cond_mu_at_f": cond_mu_at_f,
        "cond_f_at_mu": cond_f_at_mu,
        "map_2d": {"f": float(f_vals[imax[0]]), "mu": float(mu_vals[imax[1]])},
        "grid_meta": {"n_grid": n_grid, "n_sig": n_sig},
        "f_grid": f_vals[::max(1, n_grid // 40)].tolist(),
        "mu_grid": mu_vals[::max(1, n_grid // 40)].tolist(),
        "post_2d_coarse": post_2d[::max(1, n_grid // 40), ::max(1, n_grid // 40)].tolist(),
    }


def run_adaptive_mcmc(log_post_fn, theta_init, bounds, n_chains=4, n_steps=30000, burn=10000, seed=42):
    """
    Self-contained multi-chain Adaptive Metropolis (Haario+2001) with exact split-Rhat,
    autocorrelation-based ESS, MAP refinement, and importance-sampled Bayesian evidence ln(Z)
    using a multivariate Student-t (df=5) proposal fitted to the posterior!
    """
    rng = np.random.default_rng(seed)
    dim = len(theta_init)
    lo = np.array([b[0] for b in bounds], dtype=float)
    hi = np.array([b[1] for b in bounds], dtype=float)

    # First locate MAP via multi-start Nelder-Mead / Powell
    best_x = np.array(theta_init, dtype=float)
    best_lp = log_post_fn(best_x)
    for trial in range(12):
        x0 = best_x if trial == 0 else lo + (hi - lo) * (0.15 + 0.70 * rng.random(dim))
        res = minimize(lambda x: -log_post_fn(x) if np.all((x >= lo) & (x <= hi)) else 1e30,
                       x0, method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-6, "fatol": 1e-6})
        if -res.fun > best_lp and np.all((res.x >= lo) & (res.x <= hi)):
            best_lp = -res.fun
            best_x = res.x.copy()

    # Numerical Hessian at MAP for initial proposal covariance
    eps = 1e-3 * (hi - lo)
    H = np.zeros((dim, dim))
    f0 = best_lp
    for i in range(dim):
        ei = np.zeros(dim); ei[i] = min(eps[i], 0.25 * min(best_x[i] - lo[i], hi[i] - best_x[i]) + 1e-6)
        fp = log_post_fn(best_x + ei)
        fm = log_post_fn(best_x - ei)
        H[i, i] = (fp - 2.0 * f0 + fm) / (ei[i] ** 2)
    diag_scale = np.sqrt(1.0 / np.clip(-np.diag(H), 1.0, 1e6))
    diag_scale = np.clip(diag_scale, 0.005 * (hi - lo), 0.15 * (hi - lo))
    init_cov = np.diag(diag_scale ** 2)

    chains = np.zeros((n_chains, n_steps - burn, dim))
    lp_chains = np.zeros((n_chains, n_steps - burn))
    acc_rates = []

    sd_scale = (2.38 ** 2) / dim

    for c in range(n_chains):
        crng = np.random.default_rng(seed + 1009 * (c + 1))
        # Overdispersed start near MAP
        x = np.clip(best_x + crng.normal(0.0, 1.5 * diag_scale), lo + 1e-5 * (hi - lo), hi - 1e-5 * (hi - lo))
        lp = log_post_fn(x)
        cov = init_cov.copy()
        L = np.linalg.cholesky(sd_scale * cov + 1e-10 * np.eye(dim))
        mean_x = x.copy()
        cov_emp = np.zeros((dim, dim))
        acc = 0

        for t in range(n_steps):
            prop = x + L @ crng.normal(size=dim)
            if np.all((prop >= lo) & (prop <= hi)):
                lp_prop = log_post_fn(prop)
                if math.log(crng.random()) < lp_prop - lp:
                    x = prop
                    lp = lp_prop
                    acc += 1
            # Adapt covariance during burn-in only (preserves exact Markov invariance post-burn!)
            if t < burn:
                if t == 0:
                    mean_x = x.copy()
                else:
                    dx = x - mean_x
                    mean_x += dx / (t + 1)
                    cov_emp += np.outer(dx, x - mean_x)
                if t >= 400 and t % 200 == 0:
                    c_est = cov_emp / t
                    # Ensure positive definite
                    eigvals, eigvecs = np.linalg.eigh(c_est)
                    eigvals = np.clip(eigvals, (1e-4 * (hi - lo).min()) ** 2, None)
                    c_pd = (eigvecs * eigvals) @ eigvecs.T
                    L = np.linalg.cholesky(sd_scale * c_pd + 1e-10 * np.eye(dim))
            else:
                chains[c, t - burn] = x
                lp_chains[c, t - burn] = lp
        acc_rates.append(acc / n_steps)

    # Compute split-Rhat (Vehtari+2021 style: split each chain in half -> 2*n_chains half-chains)
    half = (n_steps - burn) // 2
    split = np.concatenate([chains[:, :half, :], chains[:, half:2 * half, :]], axis=0)
    m_c, n_s, _ = split.shape
    chain_means = np.mean(split, axis=1)
    chain_vars = np.var(split, axis=1, ddof=1)
    W = np.mean(chain_vars, axis=0)
    B = n_s * np.var(chain_means, axis=0, ddof=1)
    var_hat = ((n_s - 1) / n_s) * W + B / n_s
    rhat = np.sqrt(np.where(W > 0, var_hat / W, 1.0))

    # Compute ESS via FFT autocorrelation summed over positive pairs
    flat = chains.reshape(-1, dim)
    ess_list = []
    for d in range(dim):
        tau_sum = 0.0
        for c in range(n_chains):
            v = chains[c, :, d] - np.mean(chains[c, :, d])
            n = len(v)
            f = np.fft.rfft(v, n=2 * n)
            ac = np.fft.irfft(f * np.conjugate(f))[:n]
            if ac[0] <= 0:
                continue
            ac /= ac[0]
            # Initial positive sequence (Geyer 1992)
            tau = 1.0
            for k in range(1, min(n // 2, 1000), 2):
                pair = ac[k] + ac[k + 1]
                if pair <= 0:
                    break
                tau += 2.0 * pair
            tau_sum += n / max(tau, 1.0)
        ess_list.append(float(tau_sum))

    # Importance-sampled marginal likelihood ln(Z) with Student-t (df=5) proposal fitted to posterior
    mu_p = np.mean(flat, axis=0)
    cov_p = np.cov(flat.T) + 1e-9 * np.eye(dim)
    # Slightly inflate covariance (1.25x) to guarantee heavy-tailed envelope
    cov_q = 1.25 * cov_p
    L_q = np.linalg.cholesky(cov_q)
    inv_cov_q = np.linalg.inv(cov_q)
    sign, logdet_q = np.linalg.slogdet(cov_q)
    df_t = 5.0
    n_is = 25000
    is_rng = np.random.default_rng(seed + 77777)
    z_norm = is_rng.normal(size=(n_is, dim))
    chi2 = is_rng.chisquare(df_t, size=n_is)
    samples_q = mu_p[None, :] + (z_norm @ L_q.T) / np.sqrt(chi2[:, None] / df_t)
    in_b = np.all((samples_q >= lo[None, :]) & (samples_q <= hi[None, :]), axis=1)

    from scipy.special import gammaln
    log_c_t = (gammaln(0.5 * (df_t + dim)) - gammaln(0.5 * df_t)
               - 0.5 * dim * math.log(df_t * math.pi) - 0.5 * logdet_q)
    diff_q = samples_q - mu_p[None, :]
    quad_q = np.einsum("ij,jk,ik->i", diff_q, inv_cov_q, diff_q)
    log_q_vals = log_c_t - 0.5 * (df_t + dim) * np.log1p(quad_q / df_t)

    log_w = np.full(n_is, -np.inf)
    for idx in np.where(in_b)[0]:
        log_w[idx] = log_post_fn(samples_q[idx]) - log_q_vals[idx]
    valid = np.isfinite(log_w)
    log_Z = float(logsumexp(log_w[valid]) - math.log(n_is))
    # Importance sampling effective sample size & Monte Carlo SE on log_Z
    w_norm = np.exp(log_w[valid] - logsumexp(log_w[valid]))
    is_ess = float(1.0 / np.sum(w_norm ** 2))
    # Relative variance of Z_hat is (1/is_ess - 1/n_is) approx 1/is_ess
    log_Z_se = float(math.sqrt(max(1.0 / is_ess - 1.0 / n_is, 1e-12)))

    # Maximum log-likelihood / posterior
    flat_lp = lp_chains.reshape(-1)
    idx_best = int(np.argmax(flat_lp))
    if flat_lp[idx_best] > best_lp:
        best_lp = float(flat_lp[idx_best])
        best_x = flat[idx_best].copy()

    q_summary = {}
    for d in range(dim):
        qs = np.percentile(flat[:, d], [5, 16, 50, 84, 95])
        q_summary[d] = [float(v) for v in qs]

    return {
        "samples": flat,
        "map": best_x.tolist(),
        "max_log_post": float(best_lp),
        "log_Z": log_Z,
        "log_Z_se": log_Z_se,
        "is_ess": is_ess,
        "rhat_max": float(np.max(rhat)),
        "rhat": [float(v) for v in rhat],
        "ess_min": float(np.min(ess_list)),
        "ess": ess_list,
        "acc_rate_mean": float(np.mean(acc_rates)),
        "quantiles": q_summary,
    }


def fit_global_models(rows, scope="nucleated", k_cl=None, n_gh=64, n_steps=30000, burn=10000, prior_scale="baseline", subset=None):
    """
    Fit competing global models E0..E5 on Scope I (N=43 nucleated intact) or Scope II (N=54 all intact).
    """
    if scope == "nucleated":
        sub = [r for r in rows if r["galtype"] in (1, 2) and r["nsc_ulimit"] == 0]
    elif scope == "all_intact":
        sub = [r for r in rows if r["galtype"] in (1, 2)]
    else:
        raise ValueError(scope)

    x = np.array([r["log_mstar"] - 10.0 for r in sub])
    y = np.array([r["log_q"] for r in sub])
    gt = np.array([r["galtype"] for r in sub])  # 1=LTG, 2=ETG
    is_ltg = (gt == 1).astype(float)
    bh_ul = np.array([r["bh_ulimit"] for r in sub])
    nsc_ul = np.array([r["nsc_ulimit"] for r in sub])
    s_det = np.array([math.hypot(r["err_log_mbh"], r["err_log_mnsc"]) for r in sub])
    s_ul = np.array([r["err_log_mnsc"] if r["nsc_ulimit"] == 0 else r["err_log_mbh"] for r in sub])
    n_obs = len(sub)
    gh_x, gh_w = np.polynomial.hermite.hermgauss(n_gh) if k_cl is not None else (None, None)

    # Prior widths: normalized log-prior densities (CRITICAL for exact Bayes factors ln Z!)
    def uniform_lp(bounds):
        return -sum(math.log(b[1] - b[0]) for b in bounds)

    def eval_ll(mu, sigma, f_bh, f_nsc=None):
        if scope == "nucleated":
            return log_lik_nucleated(mu, sigma, f_bh, y, s_det, s_ul, bh_ul, k_cl=k_cl, gh_x=gh_x, gh_w=gh_w)
        else:
            if f_nsc is None:
                f_nsc = np.ones_like(x)
            return log_lik_full_intact(mu, sigma, f_bh, f_nsc, y, s_det, s_ul, bh_ul, nsc_ul, k_cl=k_cl, gh_x=gh_x, gh_w=gh_w)

    def sigmoid(z):
        return 1.0 / (1.0 + np.exp(-np.clip(z, -40.0, 40.0)))

    models = {}

    if scope == "nucleated":
        # E0: constant mu, f=1
        b0 = [(-4.0, 2.0), (0.15, 2.5)]
        lp0 = uniform_lp(b0)
        def f0(th):
            a, s = th
            return lp0 + float(np.sum(eval_ll(np.full(n_obs, a), s, np.ones(n_obs))))
        models["E0_const_f1"] = (f0, [-1.0, 1.0], b0, ["alpha", "sigma"])

        # E1: single power-law, f=1
        b1 = [(-3.0, 2.0), (-0.5, 3.5), (0.15, 2.5)]
        lp1 = uniform_lp(b1)
        def f1(th):
            a, b, s = th
            return lp1 + float(np.sum(eval_ll(a + b * x, s, np.ones(n_obs))))
        models["E1_powlaw_f1"] = (f1, [-0.8, 1.2, 0.8], b1, ["alpha", "beta", "sigma"])

        # E2: single power-law + logistic f_BH|NSC(x)
        b2 = [(-3.0, 2.0), (-0.5, 3.5), (0.15, 2.5), (-1.5, 1.5), (0.5, 10.0)]
        lp2 = uniform_lp(b2)
        def f2(th):
            a, b, s, xf, kf = th
            f_occ = sigmoid(kf * (x - xf))
            return lp2 + float(np.sum(eval_ll(a + b * x, s, f_occ)))
        models["E2_powlaw_focc"] = (f2, [-0.5, 1.0, 0.7, -0.3, 3.0], b2, ["alpha", "beta", "sigma", "x_f", "k_f"])

        # E3: broken power-law with transition mass x_t = log(M_trans/1e10), f=1
        b3 = [(-3.0, 2.0), (-0.5, 3.5), (-0.5, 3.5), (-1.0, 1.0), (0.15, 2.5)]
        lp3 = uniform_lp(b3)
        def f3(th):
            a, b1s, b2s, xt, s = th
            delta = 0.15
            # Smooth broken power-law continuous at x_t
            dx = x - xt
            softplus = delta * np.logaddexp(0.0, dx / delta) - delta * math.log(2.0)
            mu = a + b1s * dx + (b2s - b1s) * softplus
            return lp3 + float(np.sum(eval_ll(mu, s, np.ones(n_obs))))
        models["E3_broken_f1"] = (f3, [-0.5, 1.8, 0.5, 0.1, 0.7], b3, ["alpha_t", "beta_low", "beta_high", "x_trans", "sigma"])

        # E4: morphology-split intercept (ETG vs LTG), shared slope, f=1
        b4 = [(-3.0, 2.0), (-3.5, 1.5), (-0.5, 3.5), (0.15, 2.5)]
        lp4 = uniform_lp(b4)
        def f4(th):
            a_etg, d_ltg, b, s = th
            mu = a_etg + d_ltg * is_ltg + b * x
            return lp4 + float(np.sum(eval_ll(mu, s, np.ones(n_obs))))
        models["E4_morph_f1"] = (f4, [-0.5, -1.2, 1.3, 0.65], b4, ["alpha_ETG", "delta_LTG", "beta", "sigma"])

        # E4b: morphology-split intercept AND slope, f=1
        b4b = [(-3.0, 2.0), (-3.5, 1.5), (-0.5, 3.5), (-0.5, 3.5), (0.15, 2.5)]
        lp4b = uniform_lp(b4b)
        def f4b(th):
            a_etg, d_ltg, b_etg, b_ltg, s = th
            mu = a_etg + d_ltg * is_ltg + (b_etg * (1.0 - is_ltg) + b_ltg * is_ltg) * x
            return lp4b + float(np.sum(eval_ll(mu, s, np.ones(n_obs))))
        models["E4b_morph_2slope_f1"] = (f4b, [-0.5, -1.2, 1.5, 1.0, 0.65], b4b, ["alpha_ETG", "delta_LTG", "beta_ETG", "beta_LTG", "sigma"])

        # E5: morphology-split intercept + separate occupation fractions (f_ETG, f_LTG)
        b5 = [(-3.0, 2.0), (-3.5, 1.5), (-0.5, 3.5), (0.15, 2.5), (0.05, 0.999), (0.05, 0.999)]
        lp5 = uniform_lp(b5)
        def f5(th):
            a_etg, d_ltg, b, s, f_etg, f_ltg = th
            mu = a_etg + d_ltg * is_ltg + b * x
            f_occ = f_etg * (1.0 - is_ltg) + f_ltg * is_ltg
            return lp5 + float(np.sum(eval_ll(mu, s, f_occ)))
        models["E5_morph_focc"] = (f5, [-0.5, -0.8, 1.4, 0.65, 0.90, 0.45], b5, ["alpha_ETG", "delta_LTG", "beta", "sigma", "f_ETG", "f_LTG"])

        # E5b: shared scaling (no morph offset in mu), ONLY morphology-dependent occupation f_ETG vs f_LTG
        b5b = [(-3.0, 2.0), (-0.5, 3.5), (0.15, 2.5), (0.05, 0.999), (0.05, 0.999)]
        lp5b = uniform_lp(b5b)
        def f5b(th):
            a, b, s, f_etg, f_ltg = th
            mu = a + b * x
            f_occ = f_etg * (1.0 - is_ltg) + f_ltg * is_ltg
            return lp5b + float(np.sum(eval_ll(mu, s, f_occ)))
        models["E5b_sharedmu_morphfocc"] = (f5b, [-0.6, 1.3, 0.7, 0.95, 0.35], b5b, ["alpha", "beta", "sigma", "f_ETG", "f_LTG"])

    else:
        # Scope II: All 54 intact galaxies (incl. 11 NSC upper limits)
        # S1: continuous censored power-law (f_bh=1, f_nsc=1)
        bs1 = [(-3.0, 2.0), (-0.5, 3.5), (0.15, 2.5)]
        lps1 = uniform_lp(bs1)
        def fs1(th):
            a, b, s = th
            return lps1 + float(np.sum(eval_ll(a + b * x, s, np.ones(n_obs), np.ones(n_obs))))
        models["S1_powlaw_all54"] = (fs1, [-0.8, 1.5, 0.8], bs1, ["alpha", "beta", "sigma"])

        # S2: morphology-split power-law (f_bh=1, f_nsc=1)
        bs2 = [(-3.0, 2.0), (-3.5, 1.5), (-0.5, 3.5), (0.15, 2.5)]
        lps2 = uniform_lp(bs2)
        def fs2(th):
            a_etg, d_ltg, b, s = th
            return lps2 + float(np.sum(eval_ll(a_etg + d_ltg * is_ltg + b * x, s, np.ones(n_obs), np.ones(n_obs))))
        models["S2_morph_all54"] = (fs2, [-0.5, -1.4, 1.5, 0.7], bs2, ["alpha_ETG", "delta_LTG", "beta", "sigma"])

        # S3: morphology-split + logistic f_NSC(x) = sigmoid(-k_n*(x - x_n)) for this selected sample
        bs3 = [(-3.0, 2.0), (-3.5, 1.5), (-0.5, 3.5), (0.15, 2.5), (0.0, 2.0), (0.5, 10.0)]
        lps3 = uniform_lp(bs3)
        def fs3(th):
            a_etg, d_ltg, b, s, xn, kn = th
            f_nsc = sigmoid(-kn * (x - xn))
            return lps3 + float(np.sum(eval_ll(a_etg + d_ltg * is_ltg + b * x, s, np.ones(n_obs), f_nsc)))
        models["S3_morph_nscsurv_all54"] = (fs3, [-0.5, -1.3, 1.4, 0.65, 0.9, 3.5], bs3, ["alpha_ETG", "delta_LTG", "beta", "sigma", "x_nsc_mid", "k_nsc"])

        # S4: morphology-split + BOTH logistic f_BH(x) AND f_NSC(x) for this selected sample
        bs4 = [(-3.0, 2.0), (-3.5, 1.5), (-0.5, 3.5), (0.15, 2.5), (-1.5, 1.0), (0.0, 2.0)]
        lps4 = uniform_lp(bs4)
        def fs4(th):
            a_etg, d_ltg, b, s, xf, xn = th
            f_bh = sigmoid(3.0 * (x - xf))
            f_nsc = sigmoid(-3.0 * (x - xn))
            return lps4 + float(np.sum(eval_ll(a_etg + d_ltg * is_ltg + b * x, s, f_bh, f_nsc)))
        models["S4_morph_twoocc_all54"] = (fs4, [-0.5, -1.0, 1.4, 0.65, -0.5, 0.9], bs4, ["alpha_ETG", "delta_LTG", "beta", "sigma", "x_bh_occ", "x_nsc_mid"])

    out = {}
    for name, (fn, init, bounds, pnames) in models.items():
        if subset is not None and name not in subset:
            continue
        res = run_adaptive_mcmc(fn, init, bounds, n_chains=4, n_steps=n_steps, burn=burn, seed=101 + len(out))
        k_dim = len(pnames)
        lp_prior = uniform_lp(bounds)
        max_ll = res["max_log_post"] - lp_prior
        bic = k_dim * math.log(n_obs) - 2.0 * max_ll

        # Compute WAIC on a 2000-draw thin of posterior samples
        thin_idx = np.linspace(0, len(res["samples"]) - 1, 2000, dtype=int)
        ll_mat = np.zeros((len(thin_idx), n_obs))
        for ti, idx in enumerate(thin_idx):
            th = res["samples"][idx]
            if name == "E0_const_f1":
                ll_mat[ti] = eval_ll(np.full(n_obs, th[0]), th[1], np.ones(n_obs))
            elif name == "E1_powlaw_f1":
                ll_mat[ti] = eval_ll(th[0] + th[1] * x, th[2], np.ones(n_obs))
            elif name == "E2_powlaw_focc":
                ll_mat[ti] = eval_ll(th[0] + th[1] * x, th[2], sigmoid(th[4] * (x - th[3])))
            elif name == "E3_broken_f1":
                dx = x - th[3]
                sp = 0.15 * np.logaddexp(0.0, dx / 0.15) - 0.15 * math.log(2.0)
                ll_mat[ti] = eval_ll(th[0] + th[1] * dx + (th[2] - th[1]) * sp, th[4], np.ones(n_obs))
            elif name == "E4_morph_f1":
                ll_mat[ti] = eval_ll(th[0] + th[1] * is_ltg + th[2] * x, th[3], np.ones(n_obs))
            elif name == "E4b_morph_2slope_f1":
                ll_mat[ti] = eval_ll(th[0] + th[1] * is_ltg + (th[2] * (1.0 - is_ltg) + th[3] * is_ltg) * x, th[4], np.ones(n_obs))
            elif name == "E5_morph_focc":
                ll_mat[ti] = eval_ll(th[0] + th[1] * is_ltg + th[2] * x, th[3], th[4] * (1.0 - is_ltg) + th[5] * is_ltg)
            elif name == "E5b_sharedmu_morphfocc":
                ll_mat[ti] = eval_ll(th[0] + th[1] * x, th[2], th[3] * (1.0 - is_ltg) + th[4] * is_ltg)
            elif name == "S1_powlaw_all54":
                ll_mat[ti] = eval_ll(th[0] + th[1] * x, th[2], np.ones(n_obs), np.ones(n_obs))
            elif name == "S2_morph_all54":
                ll_mat[ti] = eval_ll(th[0] + th[1] * is_ltg + th[2] * x, th[3], np.ones(n_obs), np.ones(n_obs))
            elif name == "S3_morph_nscsurv_all54":
                ll_mat[ti] = eval_ll(th[0] + th[1] * is_ltg + th[2] * x, th[3], np.ones(n_obs), sigmoid(-th[5] * (x - th[4])))
            elif name == "S4_morph_twoocc_all54":
                ll_mat[ti] = eval_ll(th[0] + th[1] * is_ltg + th[2] * x, th[3], sigmoid(3.0 * (x - th[4])), sigmoid(-3.0 * (x - th[5])))

        lppd = float(np.sum(logsumexp(ll_mat, axis=0) - math.log(len(thin_idx))))
        p_waic = float(np.sum(np.var(ll_mat, axis=0, ddof=1)))
        waic = -2.0 * (lppd - p_waic)

        params_out = {}
        for j, pn in enumerate(pnames):
            params_out[pn] = {
                "map": float(res["map"][j]),
                "q05_16_50_84_95": res["quantiles"][j],
            }
        out[name] = {
            "n_obs": n_obs, "k_params": k_dim,
            "max_log_lik": float(max_ll), "BIC": float(bic),
            "WAIC": float(waic), "p_waic": float(p_waic),
            "log_Z": res["log_Z"], "log_Z_se": res["log_Z_se"], "is_ess": res["is_ess"],
            "rhat_max": res["rhat_max"], "ess_min": res["ess_min"],
            "acc_rate": res["acc_rate_mean"],
            "params": params_out,
        }
        print(f"[{scope}] {name:24s} | lnL={max_ll:7.2f} | BIC={bic:7.2f} | WAIC={waic:7.2f} | lnZ={res['log_Z']:7.2f}+-{res['log_Z_se']:.2f} | Rhat={res['rhat_max']:.4f} | ESS={res['ess_min']:.0f}")
    return out


def reverse_gehan_peto_test(y, is_ul, group, n_perm=20000, seed=42):
    """
    Exploratory Monte Carlo label-permutation comparisons for LEFT-censored data
    (mapping Z = -Y to right-censored) using Gehan-Wilcoxon and reverse Peto-Prentice scores.
    NOTE: These are exploratory Monte Carlo comparisons, NOT calibrated distribution-free
    hypothesis tests: label permutation assumes equal censoring distributions across groups
    (violated here because all 9 Neumayer & Walcher 2012 upper limits are late types and
    censoring fractions differ between ETGs and LTGs), fixed-slope detrending does not account
    for uncertainty in the fitted mass trend or mass-distribution mismatch, and a difference
    in BH occupation alone can also shift these scores.
    group: 1 = LTG, 0 = ETG. Negative Z => LTG ranks lower than ETG in Y.
    """
    y = np.asarray(y, dtype=float)
    ul = np.asarray(is_ul, dtype=int)
    g = np.asarray(group, dtype=int)
    n = len(y)
    z = -y
    e = 1 - ul

    # 1. Exact Gehan-Wilcoxon scores on left-censored Y
    scores_g = np.zeros(n)
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            i_lt_j = (e[j] == 1) and ((z[i] > z[j]) or (z[i] == z[j] and e[i] == 0))
            i_gt_j = (e[i] == 1) and ((z[j] > z[i]) or (z[j] == z[i] and e[j] == 0))
            if i_lt_j:
                scores_g[i] -= 1.0
            elif i_gt_j:
                scores_g[i] += 1.0

    # 2. Reverse Peto-Prentice scores on Z = -Y using modified KM S_tilde
    uniq_ev = np.unique(z[e == 1])
    S_map = {}
    S_cur = 1.0
    for t in uniq_ev:
        at_risk = np.sum(z >= t)
        d = np.sum((z == t) & (e == 1))
        S_cur *= (1.0 - d / (at_risk + 1.0))
        S_map[t] = S_cur
    scores_pp = np.zeros(n)
    ev_sorted = np.sort(uniq_ev)
    for i in range(n):
        if e[i] == 1:
            idx = np.searchsorted(ev_sorted, z[i], side="left")
            s_prev = 1.0 if idx == 0 else S_map[ev_sorted[idx - 1]]
            s_cur = S_map[z[i]]
            scores_pp[i] = (s_prev + s_cur) - 1.0
        else:
            idx = np.searchsorted(ev_sorted, z[i], side="right")
            s_prev = 1.0 if idx == 0 else S_map[ev_sorted[idx - 1]]
            scores_pp[i] = s_prev - 1.0

    obs_g = float(np.sum(scores_g[g == 1]))
    obs_pp = float(np.sum(scores_pp[g == 1]))
    rng = np.random.default_rng(seed)
    n1 = int(np.sum(g == 1))
    cnt_g = cnt_pp = 0
    for _ in range(n_perm):
        idx = rng.choice(n, size=n1, replace=False)
        tg = float(np.sum(scores_g[idx]))
        tp = float(np.sum(scores_pp[idx]))
        if abs(tg) >= abs(obs_g) - 1e-12:
            cnt_g += 1
        if abs(tp) >= abs(obs_pp) - 1e-12:
            cnt_pp += 1

    def perm_z(sc, obs):
        m = float(np.mean(sc))
        v = float(np.var(sc, ddof=1)) * n1 * (n - n1) / n
        return float((obs - n1 * m) / math.sqrt(max(v, 1e-12)))

    return {
        "n_total": int(n), "n_etg": int(n - n1), "n_ltg": int(n1),
        "gehan_z": perm_z(scores_g, obs_g), "gehan_mc_two_sided": float((cnt_g + 1) / (n_perm + 1)),
        "peto_prentice_z": perm_z(scores_pp, obs_pp), "peto_prentice_mc_two_sided": float((cnt_pp + 1) / (n_perm + 1)),
    }


def compare_with_gsh20_nsb20(rows_base):
    """
    Quantitative comparison with the closest prior scaling relations:
    - Greene, Strader & Ho (2020, arXiv:1911.09678, Sec. 8.2 & Supplemental Table 9):
      M_BH - M_* with upper limits at M0 = 3e10 Msun:
        Early: alpha = 7.89 +- 0.09, beta = 1.33 +- 0.12, eps = 0.65 +- 0.05
        Late (limits): alpha = 6.70 +- 0.13, beta = 1.61 +- 0.24, eps = 0.65 +- 0.09
    - Neumayer, Seth & Boker (2020, arXiv:2001.03626, Eq. 1):
      log M_NSC = 6.51 + 0.48 * log(M*/1e9) = 6.99 + 0.48 * log(M*/1e10), scatter ~ 0.60 dex.
    Also fits M_BH(M*, type) (censored Bayesian) and M_NSC(M*, type) (OLS) directly on the
    EXACT same N=43 nucleated dynamical sample, tests within-galaxy residual correlation on
    the N=22 coexisting detections, and compares pre-2020 (in_nsb20==1) vs post-2020 updated samples.
    """
    from scipy.stats import pearsonr, spearmanr

    # 1. Exact algebraic prediction from GSH20 Table 9 minus NSB20 Eq. 1
    log_3 = math.log10(3.0)
    etg_a3, etg_ea3, etg_b, etg_eb = 7.89, 0.09, 1.33, 0.12
    ltg_a3, ltg_ea3, ltg_b, ltg_eb = 6.70, 0.13, 1.61, 0.24
    # At 1e10 Msun: log(M*/3e10) = -log10(3)
    etg_a10 = etg_a3 - etg_b * log_3
    etg_ea10 = math.hypot(etg_ea3, etg_eb * log_3)
    ltg_a10 = ltg_a3 - ltg_b * log_3
    ltg_ea10 = math.hypot(ltg_ea3, ltg_eb * log_3)
    delta_3e10 = ltg_a3 - etg_a3
    edelta_3e10 = math.hypot(ltg_ea3, etg_ea3)
    delta_1e10 = ltg_a10 - etg_a10
    edelta_1e10 = math.hypot(ltg_ea10, etg_ea10)
    # Subtract NSB20 Eq. 1 (log M_NSC = 6.99 +- 0.04 + (0.48 +- 0.04) * log(M*/1e10))
    nsc_a10, nsc_b = 6.99, 0.48
    pred_q_etg_1e10 = etg_a10 - nsc_a10
    pred_q_ltg_1e10 = ltg_a10 - nsc_a10
    pred_slope_etg = etg_b - nsc_b
    pred_slope_ltg = ltg_b - nsc_b

    # 2. Direct M_NSC(M*, type) OLS and censored Bayesian M_BH(M*, type) on the SAME N=43 nucleated sample
    sub = [r for r in rows_base if r["galtype"] in (1, 2) and r["nsc_ulimit"] == 0]
    x = np.array([r["log_mstar"] - 10.0 for r in sub], dtype=float)
    is_ltg = np.array([1.0 if r["galtype"] == 1 else 0.0 for r in sub], dtype=float)
    y_bh = np.array([r["log_mbh"] for r in sub], dtype=float)
    e_bh = np.array([r["err_log_mbh"] for r in sub], dtype=float)
    y_nsc = np.array([r["log_mnsc"] for r in sub], dtype=float)
    bh_ul = np.array([r["bh_ulimit"] for r in sub], dtype=int)
    n_obs = len(sub)

    # OLS M_NSC(M*, type) on N=43
    X = np.vstack([np.ones(n_obs), is_ltg, x]).T
    b_nsc, *_ = np.linalg.lstsq(X, y_nsc, rcond=None)
    res_nsc = y_nsc - X @ b_nsc
    se_nsc = np.sqrt(np.diag(np.linalg.inv(X.T @ X) * float(np.sum(res_nsc ** 2)) / (n_obs - 3)))
    nsc_fit = {
        "n_obs": n_obs,
        "alpha_ETG_1e10": float(b_nsc[0]), "se_alpha_ETG": float(se_nsc[0]),
        "delta_LTG": float(b_nsc[1]), "se_delta_LTG": float(se_nsc[1]),
        "beta": float(b_nsc[2]), "se_beta": float(se_nsc[2]),
        "rms_dex": float(np.std(res_nsc)),
    }

    # Censored Bayesian M_BH(M*, type) on the SAME N=43 nucleated sample
    def ll_mbh(mu, sigma):
        ll = np.empty(n_obs)
        det_m = (bh_ul == 0)
        ul_m = (bh_ul == 1)
        var = sigma * sigma + e_bh[det_m] ** 2
        ll[det_m] = -0.5 * (np.log(2.0 * np.pi * var) + (y_bh[det_m] - mu[det_m]) ** 2 / var)
        ll[ul_m] = log_ndtr((y_bh[ul_m] - mu[ul_m]) / sigma)
        return ll

    b_m1 = [(4.0, 9.5), (-0.5, 3.5), (0.15, 2.5)]
    lp_m1 = -sum(math.log(b[1] - b[0]) for b in b_m1)
    r_mbh_e1 = run_adaptive_mcmc(
        lambda th: lp_m1 + float(np.sum(ll_mbh(th[0] + th[1] * x, th[2]))),
        [6.5, 1.5, 0.9], b_m1, n_chains=4, n_steps=20000, burn=7000, seed=501
    )
    b_m4 = [(4.0, 9.5), (-3.5, 1.5), (-0.5, 3.5), (0.15, 2.5)]
    lp_m4 = -sum(math.log(b[1] - b[0]) for b in b_m4)
    r_mbh_e4 = run_adaptive_mcmc(
        lambda th: lp_m4 + float(np.sum(ll_mbh(th[0] + th[1] * is_ltg + th[2] * x, th[3]))),
        [6.8, -1.6, 1.6, 0.9], b_m4, n_chains=4, n_steps=20000, burn=7000, seed=502
    )
    mbh_fit = {
        "n_obs": n_obs,
        "E1_log_Z": r_mbh_e1["log_Z"],
        "E4_log_Z": r_mbh_e4["log_Z"],
        "lnB_E4_vs_E1": float(r_mbh_e4["log_Z"] - r_mbh_e1["log_Z"]),
        "E4_alpha_ETG_1e10": r_mbh_e4["quantiles"][0],
        "E4_delta_LTG": r_mbh_e4["quantiles"][1],
        "E4_beta": r_mbh_e4["quantiles"][2],
        "E4_sigma": r_mbh_e4["quantiles"][3],
        "E4_rhat_max": r_mbh_e4["rhat_max"],
    }

    # 3. Full censored partial regression log(M_BH) ~ (M*, type, log M_NSC) on ALL N=43 nucleated galaxies
    #    Tests directly on the SAME observable log(M_BH) whether normalizing by M_NSC (beta_NSC=1)
    #    outperforms M_BH(M*, type) alone (beta_NSC=0) and measures partial elasticity beta_NSC.
    m_nsc_c = y_nsc - 7.0
    e_nsc = np.array([r["err_log_mnsc"] for r in sub], dtype=float)
    partial_reg = {}
    for err_mode in ["with_e_nsc", "no_e_nsc"]:
        def ll_mbh_partial(mu, sigma, b_nsc_val):
            ll = np.empty(n_obs)
            dm = (bh_ul == 0)
            um = (bh_ul == 1)
            en = (b_nsc_val * e_nsc) if err_mode == "with_e_nsc" else np.zeros(n_obs)
            vd = sigma * sigma + e_bh[dm] ** 2 + en[dm] ** 2
            ll[dm] = -0.5 * (np.log(2.0 * np.pi * vd) + (y_bh[dm] - mu[dm]) ** 2 / vd)
            su = np.sqrt(sigma * sigma + en[um] ** 2)
            ll[um] = log_ndtr((y_bh[um] - mu[um]) / su)
            return ll

        b_p0 = [(4.0, 9.5), (-3.5, 1.5), (-0.5, 3.5), (0.15, 2.5)]
        lp_p0 = -sum(math.log(b[1] - b[0]) for b in b_p0)
        b_pf = [(4.0, 9.5), (-3.5, 1.5), (-0.5, 3.5), (-1.0, 2.0), (0.15, 2.5)]
        lp_pf = -sum(math.log(b[1] - b[0]) for b in b_pf)

        r_p0 = run_adaptive_mcmc(
            lambda th: lp_p0 + float(np.sum(ll_mbh_partial(th[0] + th[1] * is_ltg + th[2] * x, th[3], 0.0))),
            [6.7, -1.7, 1.6, 1.0], b_p0, n_chains=4, n_steps=30000, burn=10000, seed=601
        )
        r_p1 = run_adaptive_mcmc(
            lambda th: lp_p0 + float(np.sum(ll_mbh_partial(th[0] + th[1] * is_ltg + th[2] * x + m_nsc_c, th[3], 1.0))),
            [6.3, -1.5, 1.2, 1.0], b_p0, n_chains=4, n_steps=30000, burn=10000, seed=602
        )
        r_pf = run_adaptive_mcmc(
            lambda th: lp_pf + float(np.sum(ll_mbh_partial(th[0] + th[1] * is_ltg + th[2] * x + th[3] * m_nsc_c, th[4], th[3]))),
            [6.5, -1.6, 1.4, 0.5, 1.0], b_pf, n_chains=4, n_steps=30000, burn=10000, seed=603
        )
        mll0 = r_p0["max_log_post"] - lp_p0
        mll1 = r_p1["max_log_post"] - lp_p0
        mllf = r_pf["max_log_post"] - lp_pf
        p_pos = float(np.mean(r_pf["samples"][:, 3] > 0.0))
        partial_reg[err_mode] = {
            "beta_nsc_0": {"max_log_lik": float(mll0), "BIC": float(4 * math.log(n_obs) - 2 * mll0), "log_Z": r_p0["log_Z"], "log_Z_se": r_p0["log_Z_se"]},
            "beta_nsc_1": {"max_log_lik": float(mll1), "BIC": float(4 * math.log(n_obs) - 2 * mll1), "log_Z": r_p1["log_Z"], "log_Z_se": r_p1["log_Z_se"]},
            "beta_nsc_free": {
                "max_log_lik": float(mllf), "BIC": float(5 * math.log(n_obs) - 2 * mllf),
                "log_Z": r_pf["log_Z"], "log_Z_se": r_pf["log_Z_se"], "rhat_max": r_pf["rhat_max"],
                "beta_nsc_quantiles": r_pf["quantiles"][3], "delta_ltg_quantiles": r_pf["quantiles"][1],
                "beta_star_quantiles": r_pf["quantiles"][2], "sigma_quantiles": r_pf["quantiles"][4],
                "P_beta_nsc_gt_0": p_pos, "two_delta_lnL_vs_0": float(2.0 * (mllf - mll0)),
            },
            "lnB_ratio_vs_mbh_only": float(r_p1["log_Z"] - r_p0["log_Z"]),
            "dBIC_ratio_vs_mbh_only": float((4 * math.log(n_obs) - 2 * mll1) - (4 * math.log(n_obs) - 2 * mll0)),
        }
        print(f"  [Partial M_BH~M_NSC ({err_mode:10s})] b_NSC={r_pf['quantiles'][3][2]:+.2f} [{r_pf['quantiles'][3][1]:+.2f},{r_pf['quantiles'][3][3]:+.2f}], P(>0)={p_pos:.4f}, 2dlnL={2*(mllf-mll0):.2f} | lnB(b=1 vs b=0)={r_p1['log_Z']-r_p0['log_Z']:+.2f}")

    # 4. Within-galaxy residual correlation between delta log(M_BH) and delta log(M_NSC) on N=22 detections
    det = [r for r in sub if r["bh_ulimit"] == 0]
    xd = np.array([r["log_mstar"] - 10.0 for r in det], dtype=float)
    ld = np.array([1.0 if r["galtype"] == 1 else 0.0 for r in det], dtype=float)
    Xd = np.vstack([np.ones(len(det)), ld, xd]).T
    ybhd = np.array([r["log_mbh"] for r in det], dtype=float)
    ynscd = np.array([r["log_mnsc"] for r in det], dtype=float)
    rbh = ybhd - Xd @ np.linalg.lstsq(Xd, ybhd, rcond=None)[0]
    rnsc = ynscd - Xd @ np.linalg.lstsq(Xd, ynscd, rcond=None)[0]
    rp, pp = pearsonr(rbh, rnsc)
    rs, ps = spearmanr(rbh, rnsc)

    # 5. Pre-2020 NSB20-only nucleated subset (N=37, in_nsb20==1) vs full updated N=43
    pre20_rows = [r for r in rows_base if r["in_nsb20"] == 1]
    pre20_fit = fit_global_models(
        pre20_rows, scope="nucleated", n_steps=20000, burn=7000,
        subset={"E1_powlaw_f1", "E3_broken_f1", "E4_morph_f1", "E5b_sharedmu_morphfocc"}
    )

    print(f"  [GSH20 T9 - NSB20 Eq1] Delta_LTG(3e10)={delta_3e10:+.2f}+-{edelta_3e10:.2f}, Delta_LTG(1e10)={delta_1e10:+.2f}+-{edelta_1e10:.2f} dex; pred log q(1e10): ETG={pred_q_etg_1e10:+.2f}, LTG={pred_q_ltg_1e10:+.2f}")
    print(f"  [Same N={n_obs} M_NSC OLS]  alpha_ETG={b_nsc[0]:.2f}+-{se_nsc[0]:.2f}, Delta_LTG={b_nsc[1]:+.2f}+-{se_nsc[1]:.2f}, beta={b_nsc[2]:.2f}+-{se_nsc[2]:.2f}")
    print(f"  [Same N={n_obs} M_BH MCMC]  alpha_ETG={r_mbh_e4['quantiles'][0][2]:.2f}, Delta_LTG={r_mbh_e4['quantiles'][1][2]:+.2f}, beta={r_mbh_e4['quantiles'][2][2]:.2f}, lnB(E4/E1)={r_mbh_e4['log_Z']-r_mbh_e1['log_Z']:+.2f}")
    print(f"  [Det N={len(det)} residuals]   Pearson r={rp:+.3f} (p={pp:.3f}), Spearman rho={rs:+.3f} (p={ps:.3f})")
    print(f"  [Pre-2020 N=37 E4]     Delta_LTG={pre20_fit['E4_morph_f1']['params']['delta_LTG']['q05_16_50_84_95'][2]:+.2f}, lnB(E4/E1)={pre20_fit['E4_morph_f1']['log_Z']-pre20_fit['E1_powlaw_f1']['log_Z']:+.2f}, lnB(E4/E3)={pre20_fit['E4_morph_f1']['log_Z']-pre20_fit['E3_broken_f1']['log_Z']:+.2f}")

    return {
        "gsh20_table9_minus_nsb20_eq1": {
            "etg_log_mbh_at_3e10": etg_a3, "ltg_log_mbh_at_3e10": ltg_a3,
            "delta_mbh_at_3e10": delta_3e10, "se_delta_3e10": edelta_3e10,
            "etg_log_mbh_at_1e10": etg_a10, "se_etg_1e10": etg_ea10,
            "ltg_log_mbh_at_1e10": ltg_a10, "se_ltg_1e10": ltg_ea10,
            "delta_mbh_at_1e10": delta_1e10, "se_delta_1e10": edelta_1e10,
            "implied_log_q_etg_1e10": pred_q_etg_1e10,
            "implied_log_q_ltg_1e10": pred_q_ltg_1e10,
            "implied_slope_etg": pred_slope_etg,
            "implied_slope_ltg": pred_slope_ltg,
        },
        "same_N43_mnsc_ols": nsc_fit,
        "same_N43_mbh_censored_mcmc": mbh_fit,
        "same_N43_partial_mnsc_regression": partial_reg,
        "det_N22_residual_correlation": {
            "n_det": len(det), "pearson_r": float(rp), "pearson_p": float(pp),
            "spearman_rho": float(rs), "spearman_p": float(ps),
            "std_resid_mbh": float(np.std(rbh)), "std_resid_mnsc": float(np.std(rnsc)),
            "std_resid_logq": float(np.std(rbh - rnsc)),
        },
        "pre2020_nsb20_subset_N37": pre20_fit,
    }


def main():
    rows_base = load_catalog("baseline")
    rows_best = load_catalog("nw12_best")
    results = {}

    # 1. Non-parametric Reverse Kaplan-Meier across bins & morphology (baseline and NW12 best-fit M/L)
    print("=== 1. EXACT REVERSE KAPLAN-MEIER SURVIVAL ANALYSIS ===")
    km_specs = [
        ("low_9p0_10p0_all",   lambda r: r["galtype"] in (1,2) and r["nsc_ulimit"]==0 and 9.0 <= r["log_mstar"] <= 10.0),
        ("low_9p0_10p0_ETG",   lambda r: r["galtype"]==2 and r["nsc_ulimit"]==0 and 9.0 <= r["log_mstar"] <= 10.0),
        ("low_9p0_10p0_LTG",   lambda r: r["galtype"]==1 and r["nsc_ulimit"]==0 and 9.0 <= r["log_mstar"] <= 10.0),
        ("low_8p8_10p0_all",   lambda r: r["galtype"] in (1,2) and r["nsc_ulimit"]==0 and 8.8 <= r["log_mstar"] <= 10.0),
        ("low_8p8_10p3_all",   lambda r: r["galtype"] in (1,2) and r["nsc_ulimit"]==0 and 8.8 <= r["log_mstar"] <= 10.3),
        ("low_8p8_10p0_ETG",   lambda r: r["galtype"]==2 and r["nsc_ulimit"]==0 and 8.8 <= r["log_mstar"] <= 10.0),
        ("low_8p8_10p0_LTG",   lambda r: r["galtype"]==1 and r["nsc_ulimit"]==0 and 8.8 <= r["log_mstar"] <= 10.0),
        ("all_nucleated_43",   lambda r: r["galtype"] in (1,2) and r["nsc_ulimit"]==0),
        ("all_nucleated_ETG",  lambda r: r["galtype"]==2 and r["nsc_ulimit"]==0),
        ("all_nucleated_LTG",  lambda r: r["galtype"]==1 and r["nsc_ulimit"]==0),
        ("ucds_9",             lambda r: r["galtype"]==0),
    ]
    km_res = {}
    km_res_best = {}
    for label, filt in km_specs:
        sub = [r for r in rows_base if filt(r)]
        y = np.array([r["log_q"] for r in sub])
        u = np.array([r["bh_ulimit"] for r in sub])
        km = reverse_kaplan_meier_left(y, u)
        km_res[label] = km
        det_m = f"{km['det_only_median_log_q']:+.3f}" if km['det_only_median_log_q'] is not None else "  None"
        if km["unidentified_no_detections"]:
            km_str = f"UNIDENTIFIED (0 det; UL med={km['ul_median_log_q']:+.3f})"
        else:
            ul_flag = "<=" if km["km_median_is_upper_bound"] else " ="
            km_str = f"{ul_flag} {km['km_median_log_q']:+.3f} (q={10**km['km_median_log_q']:.4f})"
        print(f"  [base] {label:20s}: N={km['n_total']:2d} (det={km['n_det']:2d}, UL={km['n_ul']:2d}) | det_med={det_m} | KM_med {km_str} | S_tail={km['S_tail_below_min_det']:.3f}")

        sub_b = [r for r in rows_best if filt(r)]
        km_b = reverse_kaplan_meier_left(np.array([r["log_q"] for r in sub_b]), np.array([r["bh_ulimit"] for r in sub_b]))
        km_res_best[label] = km_b
    print(f"  [nw12_best] low_9p0_10p0_all: KM_med = {km_res_best['low_9p0_10p0_all']['km_median_log_q']:+.3f} (q={10**km_res_best['low_9p0_10p0_all']['km_median_log_q']:.5f}), S_tail={km_res_best['low_9p0_10p0_all']['S_tail_below_min_det']:.3f}")
    results["kaplan_meier"] = km_res
    results["kaplan_meier_nw12_best"] = km_res_best

    # 2. Exact 2D Identifiability Frontier + Quadrature Convergence Table
    print("\n=== 2. EXACT 2D IDENTIFIABILITY FRONTIER IN 10^9-10^10 Msun (+ CONVERGENCE) ===")
    id_res = {}
    for ng, ns in [(80, 30), (160, 60), (320, 120)]:
        g = low_mass_identifiability_grid(rows_base, 9.0, 10.0, n_grid=ng, n_sig=ns)
        id_res[f"conv_9_10_g{ng}_s{ns}"] = {k: v for k, v in g.items() if k not in ("f_grid", "mu_grid", "post_2d_coarse")}
        print(f"  [Conv 9-10] grid=({ng}x{ns}): logZ={g['log_Z']:.6f}, f50={g['f_quantiles_5_16_50_84_95'][2]:.4f}, mu50={g['mu_quantiles_5_16_50_84_95'][2]:.4f}, mu50(f=1)={g['cond_mu_at_f']['f=1.0'][2]:.4f}")

    # Primary high-res grids across bins & morphologies
    for label, rw_use, lo, hi, gt_f in [
        ("bin_9p0_10p0_all",           rows_base, 9.0, 10.0, None),
        ("bin_9p0_10p0_ETG",           rows_base, 9.0, 10.0, 2),
        ("bin_9p0_10p0_LTG",           rows_base, 9.0, 10.0, 1),
        ("bin_9p0_10p0_LTG_nw12_best", rows_best, 9.0, 10.0, 1),
        ("bin_8p8_10p0_all",           rows_base, 8.8, 10.0, None),
        ("bin_8p8_10p3_all",           rows_base, 8.8, 10.3, None),
        ("bin_8p8_10p0_ETG",           rows_base, 8.8, 10.0, 2),
        ("bin_8p8_10p0_LTG",           rows_base, 8.8, 10.0, 1),
        ("bin_8p8_10p0_LTG_nw12_best", rows_best, 8.8, 10.0, 1),
        ("bin_8p8_10p3_LTG",           rows_base, 8.8, 10.3, 1),
    ]:
        g = low_mass_identifiability_grid(rw_use, lo, hi, n_grid=200, n_sig=80, galtype_filter=gt_f)
        id_res[label] = g
        print(f"  {label:26s} (N={g['n_total']:2d},d={g['n_det']},u={g['n_ul']}): f=[{g['f_quantiles_5_16_50_84_95'][1]:.2f},{g['f_quantiles_5_16_50_84_95'][2]:.2f},{g['f_quantiles_5_16_50_84_95'][3]:.2f}] | mu(f=1)=[{g['cond_mu_at_f']['f=1.0'][1]:.2f},{g['cond_mu_at_f']['f=1.0'][2]:.2f},{g['cond_mu_at_f']['f=1.0'][3]:.2f}] | f(mu=-1.35)=[{g['cond_f_at_mu']['mu=-1.35'][1]:.2f},{g['cond_f_at_mu']['mu=-1.35'][2]:.2f},{g['cond_f_at_mu']['mu=-1.35'][3]:.2f}]")
    results["identifiability"] = id_res

    # 3. Global Hierarchical Bayesian Models (Scope I: N=43 nucleated; Scope II: N=54 all intact)
    print("\n=== 3. GLOBAL CENSORED HIERARCHICAL BAYESIAN MODELS (SCOPE I: N=43 NUCLEATED) ===")
    results["scope1_nucleated"] = fit_global_models(rows_base, scope="nucleated", n_steps=30000, burn=10000)

    print("\n=== 4. GLOBAL CENSORED HIERARCHICAL BAYESIAN MODELS (SCOPE II: N=54 ALL INTACT) ===")
    results["scope2_all_intact"] = fit_global_models(rows_base, scope="all_intact", n_steps=30000, burn=10000)

    # 3b. Exploratory Monte Carlo censored rank comparisons (ETG vs LTG; NOT calibrated null tests)
    print("\n=== 4b. EXPLORATORY MONTE CARLO CENSORED RANK COMPARISONS (ETG vs LTG) ===")
    beta_e4 = round(results["scope1_nucleated"]["E4_morph_f1"]["params"]["beta"]["q05_16_50_84_95"][2], 2)
    beta_e1 = round(results["scope1_nucleated"]["E1_powlaw_f1"]["params"]["beta"]["q05_16_50_84_95"][2], 2)
    mc_tests = {
        "note": (
            "Exploratory Monte Carlo label-permutation comparisons only (not calibrated distribution-free "
            "hypothesis tests): label permutation does not preserve morphology-specific censoring (all 9 "
            "Neumayer & Walcher 2012 upper limits are late types), fixed-slope detrending does not account "
            "for uncertainty in the fitted mass trend or ETG/LTG mass differences, and a difference in BH "
            "occupation fraction alone can also shift these rank scores."
        ),
        "detrend_beta_E4": beta_e4,
        "detrend_beta_E1": beta_e1,
    }
    for vname, rw_use in [("baseline", rows_base), ("nw12_best", rows_best)]:
        for lbl, filt, detrend in [
            ("9p0_10p0_raw",    lambda r: r["galtype"] in (1,2) and r["nsc_ulimit"]==0 and 9.0<=r["log_mstar"]<=10.0, 0.0),
            ("8p8_10p0_raw",    lambda r: r["galtype"] in (1,2) and r["nsc_ulimit"]==0 and 8.8<=r["log_mstar"]<=10.0, 0.0),
            ("all43_raw",       lambda r: r["galtype"] in (1,2) and r["nsc_ulimit"]==0, 0.0),
            ("all43_detrend_E4", lambda r: r["galtype"] in (1,2) and r["nsc_ulimit"]==0, beta_e4),
            ("all43_detrend_E1", lambda r: r["galtype"] in (1,2) and r["nsc_ulimit"]==0, beta_e1),
        ]:
            sub_t = [r for r in rw_use if filt(r)]
            yt = np.array([r["log_q"] - detrend * (r["log_mstar"] - 10.0) for r in sub_t])
            ut = np.array([r["bh_ulimit"] for r in sub_t])
            gt = np.array([1 if r["galtype"] == 1 else 0 for r in sub_t])
            tres = reverse_gehan_peto_test(yt, ut, gt, n_perm=20000, seed=42)
            mc_tests[f"{vname}_{lbl}"] = tres
            print(f"  [{vname:9s} | {lbl:16s}] Gehan Z={tres['gehan_z']:+.2f} (mc_frac={tres['gehan_mc_two_sided']:.4f}) | Peto-Prentice Z={tres['peto_prentice_z']:+.2f} (mc_frac={tres['peto_prentice_mc_two_sided']:.4f})")
    results["exploratory_mc_rank_comparisons"] = mc_tests

    # 4. MCMC Convergence Verification (running one longer chain beyond 30k: 15k vs 30k vs 60k on winning model E4 & E5)
    print("\n=== 5. MCMC CHAIN-LENGTH & QUADRATURE CONVERGENCE CHECK ===")
    conv_mcmc = {}
    for ns, nb in [(15000, 5000), (30000, 10000), (60000, 20000)]:
        r_tmp = fit_global_models(rows_base, scope="nucleated", n_steps=ns, burn=nb,
                                  subset={"E1_powlaw_f1", "E4_morph_f1", "E5_morph_focc"})
        conv_mcmc[f"steps_{ns}"] = {
            "E4_alpha_ETG": r_tmp["E4_morph_f1"]["params"]["alpha_ETG"]["q05_16_50_84_95"][2],
            "E4_delta_LTG": r_tmp["E4_morph_f1"]["params"]["delta_LTG"]["q05_16_50_84_95"][2],
            "E4_beta": r_tmp["E4_morph_f1"]["params"]["beta"]["q05_16_50_84_95"][2],
            "E4_sigma": r_tmp["E4_morph_f1"]["params"]["sigma"]["q05_16_50_84_95"][2],
            "E4_log_Z": r_tmp["E4_morph_f1"]["log_Z"],
            "E4_rhat": r_tmp["E4_morph_f1"]["rhat_max"],
            "E4_ess": r_tmp["E4_morph_f1"]["ess_min"],
            "E1_log_Z": r_tmp["E1_powlaw_f1"]["log_Z"],
            "E5_log_Z": r_tmp["E5_morph_focc"]["log_Z"],
        }
    results["mcmc_convergence"] = conv_mcmc

    # 5. Comprehensive Systematic Sensitivity Matrix
    print("\n=== 6. SYSTEMATIC SENSITIVITY MATRIX ===")
    sens = {}
    for sname, var, kcl, ngh, prior in [
        ("baseline_sharp",  "baseline",        None, 64, "flat"),
        ("soft_3sigma_gh32","baseline",        3.0,  32, "flat"),
        ("soft_3sigma_gh64","baseline",        3.0,  64, "flat"),
        ("soft_3sigma_gh128","baseline",       3.0, 128, "flat"),
        ("soft_2sigma",     "baseline",        2.0,  64, "flat"),
        ("soft_1sigma",     "baseline",        1.0,  64, "flat"),
        ("nw12_best_ML",    "nw12_best",       None, 64, "flat"),
        ("gsh20_nsc1_core", "gsh20_nsc1_core", None, 64, "flat"),
        ("no_ngc205",       "no_ngc205",       None, 64, "flat"),
        ("fcc47_mwimf",     "fcc47_mwimf",     None, 64, "flat"),
        ("ngc4395_rmlow",   "ngc4395_rmlow",   None, 64, "flat"),
        ("informative_prior","baseline",       None, 64, "informative"),
    ]:
        rw = load_catalog(var)
        g_low = low_mass_identifiability_grid(rw, 9.0, 10.0, n_grid=120, n_sig=50, k_cl=kcl, n_gh=ngh, prior=prior)
        # Fit key models E1, E4, E5 on full nucleated sample
        if sname in ("baseline_sharp", "soft_3sigma_gh64", "soft_1sigma", "nw12_best_ML", "gsh20_nsc1_core", "no_ngc205", "fcc47_mwimf", "ngc4395_rmlow"):
            gm = fit_global_models(rw, scope="nucleated", k_cl=kcl, n_gh=ngh, n_steps=20000, burn=7000,
                                   subset={"E1_powlaw_f1", "E4_morph_f1", "E5_morph_focc"})
            e1_z = gm["E1_powlaw_f1"]["log_Z"]
            e4_z = gm["E4_morph_f1"]["log_Z"]
            e5_z = gm["E5_morph_focc"]["log_Z"]
            d_ltg = gm["E4_morph_f1"]["params"]["delta_LTG"]["q05_16_50_84_95"]
            beta_e4 = gm["E4_morph_f1"]["params"]["beta"]["q05_16_50_84_95"]
            sig_e4 = gm["E4_morph_f1"]["params"]["sigma"]["q05_16_50_84_95"]
        else:
            e1_z = e4_z = e5_z = None
            d_ltg = beta_e4 = sig_e4 = None

        sens[sname] = {
            "low9_10_mu_f1": g_low["cond_mu_at_f"]["f=1.0"],
            "low9_10_f_at_mu_m135": g_low["cond_f_at_mu"]["mu=-1.35"],
            "low9_10_f_marginal": g_low["f_quantiles_5_16_50_84_95"],
            "low9_10_mu_marginal": g_low["mu_quantiles_5_16_50_84_95"],
            "E4_delta_LTG": d_ltg,
            "E4_beta": beta_e4,
            "E4_sigma": sig_e4,
            "lnB_E4_vs_E1": None if e4_z is None else float(e4_z - e1_z),
            "lnB_E5_vs_E4": None if e5_z is None else float(e5_z - e4_z),
        }
        d_str = f"{d_ltg[2]:+.2f} [{d_ltg[1]:+.2f},{d_ltg[3]:+.2f}]" if d_ltg else "N/A"
        b_str = f"{e4_z-e1_z:+.2f}" if e4_z is not None else "N/A"
        print(f"  {sname:18s} | low mu(f=1)={g_low['cond_mu_at_f']['f=1.0'][2]:+.2f} | f(mu=-1.35)={g_low['cond_f_at_mu']['mu=-1.35'][2]:.2f} | d_LTG={d_str} | lnB(E4/E1)={b_str}")
    results["sensitivity"] = sens

    # 6. Compare detection-only fit vs censored fit (quantifying exact selection bias!)
    print("\n=== 7. DETECTION-ONLY VS CENSORED FIT BIAS QUANTIFICATION ===")
    det_only_rows = [r for r in rows_base if r["galtype"] in (1,2) and r["bh_ulimit"]==0 and r["nsc_ulimit"]==0]
    results["det_only_fit"] = fit_global_models(det_only_rows, scope="nucleated", n_steps=20000, burn=7000,
                                                subset={"E0_const_f1", "E1_powlaw_f1", "E4_morph_f1"})

    # 7. Quantitative comparison with Greene+2020 Sec. 8.2 / Table 9 + Neumayer+2020 Eq. 1
    print("\n=== 8. COMPARISON WITH GREENE+2020 (SEC 8.2 / TABLE 9) + NEUMAYER+2020 (EQ 1) ===")
    results["gsh20_nsb20_comparison"] = compare_with_gsh20_nsb20(rows_base)

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved complete censored demographics results to {OUT_JSON}")


if __name__ == "__main__":
    main()

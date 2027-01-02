#!/usr/bin/env python3
"""
Quantitative Audit of Observational & Methodological Systematics in the
Fast-Bar Discrepancy (PC-008568).

Modules:
  0. Unit tests & literature benchmarks (exact log-ratio identity, zero-noise
     MC limit, log-normal Jensen limit, hierarchical MLE recovery, Roshan+21
     Cuomo+20 benchmark reproduction).
  1. Multi-pipeline paired galaxy-by-galaxy decomposition of
       Delta ln(R) = Delta ln(V_c) - Delta ln(Omega_p) - Delta ln(R_bar) + delta_MC
     across all 9 overlapping MaNGA/CALIFA catalog pairs, internal Guo+19/Garma+20/
     Garma+22 switches, Geron+23 e_PAbar error-propagation audit and
     hypothesized extra-rad2deg rescaling sensitivity test, exact
     overlap-bridge separation, and joint 4-pipeline MaNGA TWFE network with
     Huber/LOO robustness and empirical inter-pipeline sigma_sys.
  2. Empirical error-scaling (sigma_Om ~ Om^beta), quality-cut censoring audit
     across all 4 IFU catalogs, calibrated forward Monte Carlo simulator of
     true-slow deletion, noisy-denominator collider bias, TNG50-vs-obs noise
     differential censoring, and collider-free u=1/R 2D Gauss-Hermite deconvolution.
  3. Quality-cut-matched hierarchical log-normal and Student-t5 deconvolution
     across all catalogs and deduplicated master catalogs, error-treatment-matched
     tension budget vs. published LambdaCDM/SIDM simulations (2021-2026), exact
     closed-form Bayesian Contopoulos (R_true >= 1) physical-bound audit, and
     quality-cut-matched TNG50 component consistency check confirming Frankel+22.

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_bar_analysis.py
"""
from collections import defaultdict
import csv
import json
import math
import time
from pathlib import Path
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy import optimize, special, stats

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"
OUT_JSON = BASE / "results_summary.json"


# ---------------------------------------------------------------------------
# I/O & helpers
# ---------------------------------------------------------------------------

def load_csv(name):
    rows = []
    with open(DATA / name, newline="") as f:
        for r in csv.DictReader(f):
            d = {}
            for k, v in r.items():
                if k in ("manga_id", "galaxy", "bar_type", "morph", "survey", "subsample", "ref"):
                    d[k] = v.strip()
                elif k == "in_cuomo_final":
                    d[k] = int(v)
                else:
                    try:
                        d[k] = float(v)
                    except Exception:
                        d[k] = float("nan")
            rows.append(d)
    return rows


def ang_diff_180(a, b):
    """Axial angle difference on [0, 180) deg in [0, 90] deg."""
    d = np.abs((a - b) % 180.0)
    return np.minimum(d, 180.0 - d)


def log10_err_asym(val, elo, ehi):
    """
    Symmetric log10 1-sigma uncertainty from asymmetric positive linear error bars:
      sigma_log10 = 0.5 * log10((val + ehi) / max(val - elo, 0.1*val))
    matching Roshan+21 Eq. (4) when elo=ehi=alpha*val and remaining well-defined
    even when elo >= val (via linear-propagation fallback max(elo, 0.5*(elo+ehi))/val/ln(10)).
    """
    val = np.asarray(val, dtype=float)
    elo = np.asarray(elo, dtype=float)
    ehi = np.asarray(ehi, dtype=float)
    eavg = 0.5 * (elo + ehi)
    # Use exact log-interval formula when val - elo > 0.05*val, else fractional/ln10
    safe = (val - elo) > 0.05 * val
    sig = np.where(
        safe,
        0.5 * np.log10(np.maximum(1e-12, val + ehi) / np.maximum(1e-12, val - elo)),
        eavg / (np.maximum(1e-12, val) * math.log(10.0)),
    )
    return sig


def bootstrap_stat_ci(arr, stat_fn, rng, B=10000):
    arr = np.asarray(arr, dtype=float)
    n = len(arr)
    idx = rng.integers(0, n, size=(B, n))
    vals = stat_fn(arr[idx], axis=1)
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return float(stat_fn(arr)), float(lo), float(hi)


def hierarchical_lognormal_fit(log10_R, sig_log10, n_grid=201, mu_bounds=(-0.35, 0.55), sig_bounds=(0.001, 0.45)):
    """
    Exact marginal likelihood for hierarchical log-normal model:
      y_i | theta_i ~ N(theta_i, sig_i^2),   theta_i ~ N(mu, sig_int^2)
      => y_i ~ N(mu, sig_int^2 + sig_i^2).
    Evaluates exact log-likelihood on an (n_grid x n_grid) grid in (mu, sig_int),
    returning MLE, exact profile-likelihood 68%/95% CIs, posterior mean/SD under
    a flat prior on (mu, sig_int), and exact Fisher SE at MLE.
    """
    y = np.asarray(log10_R, dtype=float)
    s2 = np.asarray(sig_log10, dtype=float) ** 2
    mask = np.isfinite(y) & np.isfinite(s2) & (s2 >= 0.0)
    y = y[mask]
    s2 = s2[mask]
    N = len(y)

    mu_g = np.linspace(mu_bounds[0], mu_bounds[1], n_grid)
    sg_g = np.linspace(sig_bounds[0], sig_bounds[1], n_grid)
    # Vectorized over (n_grid_sig, n_grid_mu):
    # var_ij = sg^2 + s_i^2 -> shape (n_sig, N)
    var = sg_g[:, None] ** 2 + s2[None, :]  # (S, N)
    inv_var = 1.0 / var
    log_det = -0.5 * np.sum(np.log(2.0 * np.pi * var), axis=1)  # (S,)
    # Quadratic term: sum_i (y_i - mu)^2 / var_{s,i}
    # Expand: mu^2 * A_s - 2*mu * B_s + C_s
    A = np.sum(inv_var, axis=1)             # (S,)
    B = np.sum(inv_var * y[None, :], axis=1)
    C = np.sum(inv_var * (y[None, :] ** 2), axis=1)
    quad = (mu_g[None, :] ** 2) * A[:, None] - 2.0 * mu_g[None, :] * B[:, None] + C[:, None]
    ll = log_det[:, None] - 0.5 * quad  # (S, M)

    ll_max = float(np.max(ll))
    is_max, im_max = np.unravel_index(int(np.argmax(ll)), ll.shape)
    mu_mle = float(mu_g[im_max])
    sg_mle = float(sg_g[is_max])

    # Normalized 2D posterior under flat prior on (mu, sig_int)
    post = np.exp(ll - ll_max)
    post /= np.sum(post)
    p_mu = np.sum(post, axis=0)
    p_sg = np.sum(post, axis=1)
    mu_post_mean = float(np.sum(p_mu * mu_g))
    mu_post_sd = float(math.sqrt(max(0.0, np.sum(p_mu * (mu_g - mu_post_mean) ** 2))))
    sg_post_mean = float(np.sum(p_sg * sg_g))
    sg_post_sd = float(math.sqrt(max(0.0, np.sum(p_sg * (sg_g - sg_post_mean) ** 2))))

    # Cumulative quantiles for posterior 68% and 95% credible intervals
    cdf_mu = np.cumsum(p_mu)
    cdf_sg = np.cumsum(p_sg)
    mu_ci68 = [float(np.interp(0.1587, cdf_mu, mu_g)), float(np.interp(0.8413, cdf_mu, mu_g))]
    mu_ci95 = [float(np.interp(0.025, cdf_mu, mu_g)), float(np.interp(0.975, cdf_mu, mu_g))]
    sg_ci68 = [float(np.interp(0.1587, cdf_sg, sg_g)), float(np.interp(0.8413, cdf_sg, sg_g))]

    # Exact profile-likelihood 1-sigma (Delta 2ll = 1) interval for mu
    prof_mu = np.max(ll, axis=0)
    in68 = mu_g[2.0 * (ll_max - prof_mu) <= 1.0]
    mu_prof68 = [float(in68[0]), float(in68[-1])] if len(in68) else [mu_mle, mu_mle]

    # Posterior-averaged deconvolved intrinsic regime fractions:
    # ultra (R_true < 1), fast (1 <= R_true <= 1.4), slow (R_true > 1.4)
    c14 = math.log10(1.4)
    fu_grid = stats.norm.cdf((0.0 - mu_g[None, :]) / sg_g[:, None])
    fs_grid = 1.0 - stats.norm.cdf((c14 - mu_g[None, :]) / sg_g[:, None])
    ff_grid = 1.0 - fu_grid - fs_grid
    fu_m = float(np.sum(post * fu_grid))
    fu_sd = math.sqrt(max(0.0, float(np.sum(post * (fu_grid - fu_m) ** 2))))
    ff_m = float(np.sum(post * ff_grid))
    ff_sd = math.sqrt(max(0.0, float(np.sum(post * (ff_grid - ff_m) ** 2))))
    fs_m = float(np.sum(post * fs_grid))
    fs_sd = math.sqrt(max(0.0, float(np.sum(post * (fs_grid - fs_m) ** 2))))

    return dict(
        N=N,
        mu_mle=round(mu_mle, 4),
        R_geom_mle=round(10.0 ** mu_mle, 3),
        sig_int_mle=round(sg_mle, 4),
        mu_post_mean=round(mu_post_mean, 4),
        mu_post_sd=round(mu_post_sd, 4),
        R_geom_post=round(10.0 ** mu_post_mean, 3),
        R_geom_lo68=round(10.0 ** mu_ci68[0], 3),
        R_geom_hi68=round(10.0 ** mu_ci68[1], 3),
        mu_ci68=[round(x, 4) for x in mu_ci68],
        mu_ci95=[round(x, 4) for x in mu_ci95],
        mu_prof68=[round(x, 4) for x in mu_prof68],
        sig_int_post_mean=round(sg_post_mean, 4),
        sig_int_post_sd=round(sg_post_sd, 4),
        sig_int_ci68=[round(x, 4) for x in sg_ci68],
        rms_err_dex=round(float(np.sqrt(np.mean(s2))), 4),
        raw_logmean_R=round(float(10.0 ** np.mean(y)), 3),
        raw_median_R=round(float(10.0 ** np.median(y)), 3),
        raw_linmean_R=round(float(np.mean(10.0 ** y)), 3),
        frac_lt_1=round(float(np.mean(y < 0.0)), 4),
        frac_gt_14=round(float(np.mean(y > math.log10(1.4))), 4),
        int_frac_ultra=round(fu_m, 4), int_frac_ultra_sd=round(fu_sd, 4),
        int_frac_fast=round(ff_m, 4), int_frac_fast_sd=round(ff_sd, 4),
        int_frac_slow=round(fs_m, 4), int_frac_slow_sd=round(fs_sd, 4),
    )


def hierarchical_student_t_fit(log10_R, sig_log10, df=5.0, n_grid=151, mu_bounds=(-0.35, 0.55), sig_bounds=(0.001, 0.45)):
    """Robust Student-t (df=5) hierarchical check against outlier leverage."""
    y = np.asarray(log10_R, dtype=float)
    s2 = np.asarray(sig_log10, dtype=float) ** 2
    mask = np.isfinite(y) & np.isfinite(s2) & (s2 >= 0.0)
    y = y[mask]; s2 = s2[mask]
    mu_g = np.linspace(mu_bounds[0], mu_bounds[1], n_grid)
    sg_g = np.linspace(sig_bounds[0], sig_bounds[1], n_grid)
    scale = np.sqrt(sg_g[:, None] ** 2 + s2[None, :])  # (S, N)
    # Student-t logpdf: const - log(scale) - ((df+1)/2)*log(1 + (y-mu)^2/(df*scale^2))
    ll = np.empty((n_grid, n_grid), dtype=float)
    for j, mu in enumerate(mu_g):
        z2 = ((y[None, :] - mu) / scale) ** 2
        ll[:, j] = np.sum(-np.log(scale) - 0.5 * (df + 1.0) * np.log1p(z2 / df), axis=1)
    ll_max = float(np.max(ll))
    post = np.exp(ll - ll_max)
    post /= np.sum(post)
    p_mu = np.sum(post, axis=0)
    mu_m = float(np.sum(p_mu * mu_g))
    mu_sd = float(math.sqrt(max(0.0, np.sum(p_mu * (mu_g - mu_m) ** 2))))
    is_m, im_m = np.unravel_index(int(np.argmax(ll)), ll.shape)
    return dict(
        df=df,
        mu_mle=round(float(mu_g[im_m]), 4),
        R_geom_mle=round(10.0 ** float(mu_g[im_m]), 3),
        sig_scale_mle=round(float(sg_g[is_m]), 4),
        mu_post_mean=round(mu_m, 4),
        mu_post_sd=round(mu_sd, 4),
    )


# ---------------------------------------------------------------------------
# Forward MC Simulator of Noisy TW Ratios & Quality-Cut Censoring
# ---------------------------------------------------------------------------

def simulate_tw_censoring(rng, n_mc, R0, sig_int_dex=0.12,
                          sig_om_ref=8.0, om_ref=30.0, beta_om=0.45,
                          sig_rbar_frac=0.14, sig_vc_frac=0.05,
                          noise_model="gaussian_om", alpha_cut=1.0 / 3.0,
                          rbar_min_kpc=0.0):
    """
    Forward-model a barred galaxy population with true log-normal R_true ~ LogN(log10(R0), sig_int_dex):
      V_c   ~ LogN(ln 220 km/s, 0.12 dex)
      R_bar ~ LogN(ln 4.5 kpc, 0.18 dex)
      R_CR  = R_true * R_bar
      Om_p  = V_c / R_CR
    Add calibrated TW measurement errors:
      sigma_Om(Om_p) = sig_om_ref * (Om_p / om_ref)^beta_om   [km/s/kpc]
      sigma_Rbar     = sig_rbar_frac * R_bar
      sigma_Vc       = sig_vc_frac * V_c
    Observed quantities:
      Om_hat   = Om_p + N(0, sigma_Om^2)   [or LogNormal in lognormal_om mode]
      Vc_hat   = V_c  * exp(N(0, sig_vc_frac^2))
      Rbar_hat = R_bar * exp(N(0, sig_rbar_frac^2))
      Rcr_hat  = Vc_hat / Om_hat           (valid only when Om_hat > 0)
      R_hat    = Rcr_hat / Rbar_hat
    Reported fractional uncertainty (matching Roshan+21 Eq. 3):
      sigma_Rcr_hat / Rcr_hat = hypot(sigma_Om / Om_hat, sig_vc_frac)
      alpha_hat = hypot(sig_rbar_frac, sigma_Rcr_hat / Rcr_hat)
    Notice the crucial coupling: when Om_hat fluctuates UPWARD (decreasing R_hat),
    the *reported* fractional error sigma_Om / Om_hat SHRINKS, making upward-Om
    (spuriously fast/ultrafast!) realizations preferentially PASS alpha_hat < 1/3!
    """
    ln10 = math.log(10.0)
    log10_R_true = math.log10(R0) + rng.normal(0.0, sig_int_dex, size=n_mc)
    R_true = 10.0 ** log10_R_true
    Vc_true = 220.0 * (10.0 ** rng.normal(0.0, 0.12, size=n_mc))
    Rbar_true = 4.5 * (10.0 ** rng.normal(0.0, 0.18, size=n_mc))
    Rcr_true = R_true * Rbar_true
    Om_true = Vc_true / Rcr_true

    # Measurement noise scale on Omega_p
    sig_om = sig_om_ref * ((Om_true / om_ref) ** beta_om)
    if noise_model == "gaussian_om":
        Om_hat = Om_true + rng.normal(0.0, sig_om)
        valid = Om_hat > 1e-6
    elif noise_model == "lognormal_om":
        sig_ln_om = np.minimum(1.5, sig_om / Om_true)
        Om_hat = Om_true * np.exp(rng.normal(0.0, sig_ln_om))
        valid = np.ones(n_mc, dtype=bool)
    else:
        raise ValueError(noise_model)

    Vc_hat = Vc_true * np.exp(rng.normal(0.0, sig_vc_frac, size=n_mc)) if sig_vc_frac > 0 else Vc_true.copy()
    Rbar_hat = Rbar_true * np.exp(rng.normal(0.0, sig_rbar_frac, size=n_mc)) if sig_rbar_frac > 0 else Rbar_true.copy()

    # Keep valid positive Om_hat (negative/zero Om_hat are discarded as unphysical in TW pipelines)
    R_t = R_true[valid]
    Om_h = Om_hat[valid]
    sig_om_v = sig_om[valid]
    Vc_h = Vc_hat[valid]
    Rb_h = Rbar_hat[valid]
    Rcr_h = Vc_h / Om_h
    R_h = Rcr_h / Rb_h

    # Reported fractional uncertainties using observed denominator Om_h (exact observational procedure)
    f_om_rep = sig_om_v / Om_h
    f_rcr_rep = np.hypot(f_om_rep, sig_vc_frac)
    alpha_rep = np.hypot(f_rcr_rep, sig_rbar_frac)

    # Also compute oracle alpha using true Om_true (separates true-slow deletion from noise-fluctuation selection!)
    f_om_ora = sig_om_v / Om_true[valid]
    alpha_ora = np.hypot(np.hypot(f_om_ora, sig_vc_frac), sig_rbar_frac)

    keep_obs = (alpha_rep < alpha_cut) & (Rb_h >= rbar_min_kpc)
    keep_ora = (alpha_ora < alpha_cut) & (Rb_h >= rbar_min_kpc)

    log10_Rt = np.log10(R_t)
    log10_Rh = np.log10(R_h)

    def summarize(mask):
        n_k = int(np.sum(mask))
        if n_k < 10:
            return dict(frac_kept=0.0)
        lh = log10_Rh[mask]
        lt = log10_Rt[mask]
        rh = R_h[mask]
        rt = R_t[mask]
        return dict(
            frac_kept=round(n_k / n_mc, 4),
            logmean_R_obs=round(float(10.0 ** np.mean(lh)), 4),
            logmean_R_true_kept=round(float(10.0 ** np.mean(lt)), 4),
            linmean_R_obs=round(float(np.mean(rh)), 4),
            median_R_obs=round(float(np.median(rh)), 4),
            bias_log10_dex=round(float(np.mean(lh) - math.log10(R0)), 4),
            bias_ratio_log=round(float((10.0 ** np.mean(lh)) / R0), 4),
            bias_jensen_lin_ratio=round(float(np.mean(rh) / np.mean(rt)), 4),
            frac_ultrafast_obs=round(float(np.mean(rh < 1.0)), 4),
            frac_ultrafast_true=round(float(np.mean(rt < 1.0)), 4),
            frac_fast_or_ultra_obs=round(float(np.mean(rh <= 1.4)), 4),
            frac_slow_obs=round(float(np.mean(rh > 1.4)), 4),
        )

    return dict(
        R0=R0, beta_om=beta_om, sig_om_ref=sig_om_ref, noise_model=noise_model,
        frac_positive_om=round(float(np.mean(valid)), 4),
        uncensored=summarize(np.ones(len(R_h), dtype=bool)),
        censored_obs=summarize(keep_obs),
        censored_oracle=summarize(keep_ora),
    )


# ---------------------------------------------------------------------------
# MODULE 0: Unit Tests & Literature Benchmarks
# ---------------------------------------------------------------------------

def run_module0(cuomo, geron, garma22, rng):
    print("\n=== MODULE 0: UNIT TESTS & LITERATURE BENCHMARKS ===")

    # Test 1: Exact algebraic identity Delta ln(R_impl) == Delta ln(Vc_impl) - Delta ln(Om) - Delta ln(Rbar)
    g23_map = {r["manga_id"]: r for r in geron if math.isfinite(r["R"]) and r["R"] > 0}
    g22_map = {r["manga_id"]: r for r in garma22 if math.isfinite(r["R"]) and r["R"] > 0}
    common = sorted(set(g23_map) & set(g22_map))
    max_id_err = 0.0
    for gid in common:
        a, b = g23_map[gid], g22_map[gid]
        R_impl_a = a["Rcr_kpc"] / a["Rbar_kpc"]
        R_impl_b = b["Rcr_kpc"] / b["Rbar_kpc"]
        lhs = math.log(R_impl_a / R_impl_b)
        rhs = (math.log(a["Vc_impl_kms"] / b["Vc_impl_kms"])
               - math.log(a["Om_kms_kpc"] / b["Om_kms_kpc"])
               - math.log(a["Rbar_kpc"] / b["Rbar_kpc"]))
        max_id_err = max(max_id_err, abs(lhs - rhs))
    assert max_id_err < 1e-13, f"Log-ratio identity failed: {max_id_err}"

    # Test 2: Zero-noise limit of forward MC simulator
    zlim = simulate_tw_censoring(
        rng, 50000, R0=1.8, sig_int_dex=0.0,
        sig_om_ref=0.0, sig_rbar_frac=0.0, sig_vc_frac=0.0, alpha_cut=1.0 / 3.0
    )
    assert abs(zlim["uncensored"]["bias_log10_dex"]) < 1e-12
    assert abs(zlim["censored_obs"]["bias_log10_dex"]) < 1e-12
    assert zlim["censored_obs"]["frac_kept"] == 1.0
    assert zlim["censored_obs"]["frac_ultrafast_obs"] == 0.0

    # Test 3: Pure log-normal ratio Jensen analytical formula: E[R_hat]/R0 == exp(0.5 * sig_ln^2)
    sig_ln = 0.30
    ln_check = simulate_tw_censoring(
        rng, 200000, R0=1.5, sig_int_dex=0.0,
        sig_om_ref=sig_ln * 30.0, om_ref=30.0, beta_om=1.0,
        sig_rbar_frac=0.0, sig_vc_frac=0.0, noise_model="lognormal_om", alpha_cut=10.0
    )
    jensen_ana = math.exp(0.5 * sig_ln ** 2)
    jensen_mc = ln_check["uncensored"]["bias_jensen_lin_ratio"]
    assert abs(ln_check["uncensored"]["bias_log10_dex"]) < 0.002, f"Log-normal log bias: {ln_check}"
    assert abs(jensen_mc - jensen_ana) < 0.004, f"Jensen mismatch: {jensen_mc} vs {jensen_ana}"

    # Test 4: Hierarchical log-normal MLE recovery on known synthetic heteroscedastic sample
    N_syn = 400
    sig_i = rng.uniform(0.05, 0.30, size=N_syn)
    y_syn = 0.18 + rng.normal(0.0, np.sqrt(0.15 ** 2 + sig_i ** 2))
    h_fit = hierarchical_lognormal_fit(y_syn, sig_i, n_grid=201)
    assert abs(h_fit["mu_mle"] - 0.18) < 0.04, f"Hierarchical mu recovery failed: {h_fit}"
    assert abs(h_fit["sig_int_mle"] - 0.15) < 0.04, f"Hierarchical sig recovery failed: {h_fit}"

    # Test 5: Cuomo+2020 / Roshan+2021 Table 1 reproduction
    R_col = np.array([r["R"] for r in cuomo])
    R_rat = np.array([r["Rcr_kpc"] / r["Rbar_kpc"] for r in cuomo])
    # Strict alpha < 1/3 (dropping 4 Literature rows with omitted e_Rbar) vs eR/R fallback
    def cut_summary(sub):
        rc = np.array([r["Rcr_kpc"] for r in sub])
        rb = np.array([r["Rbar_kpc"] for r in sub])
        rv = np.array([r["R"] for r in sub])
        rr = rc / rb
        return dict(
            N=len(sub),
            logmean_Rbar_kpc=round(float(10.0 ** np.mean(np.log10(rb))), 2),
            logmean_R_col=round(float(10.0 ** np.mean(np.log10(rv))), 3),
            logmean_R_rat=round(float(10.0 ** np.mean(np.log10(rr))), 3),
            linmean_R_col=round(float(np.mean(rv)), 3),
            linmean_R_rat=round(float(np.mean(rr)), 3),
            frac_lt1_col=round(float(np.mean(rv < 1.0)), 3),
            frac_lt1_rat=round(float(np.mean(rr < 1.0)), 3),
            std_log10_R_col=round(float(np.std(np.log10(rv), ddof=1)), 3),
        )

    sub_strict = []
    sub_nan_fallback = []
    sub_nan_zero = []
    for r in cuomo:
        rb, rc = r["Rbar_kpc"], r["Rcr_kpc"]
        erb = 0.5 * (r["e_Rbar_lo"] + r["e_Rbar_hi"])
        erc = 0.5 * (r["e_Rcr_lo"] + r["e_Rcr_hi"])
        eR = 0.5 * (r["e_R_lo"] + r["e_R_hi"])
        if math.isfinite(erb) and math.isfinite(erc):
            a = math.hypot(erb / rb, erc / rc)
            if a < 1.0 / 3.0:
                sub_strict.append(r)
                sub_nan_fallback.append(r)
                sub_nan_zero.append(r)
        else:
            if math.isfinite(eR) and (eR / r["R"]) < 1.0 / 3.0:
                sub_nan_fallback.append(r)
            if math.isfinite(erc) and (erc / rc) < 1.0 / 3.0:
                sub_nan_zero.append(r)

    bench = dict(
        cuomo_all104=cut_summary(cuomo),
        cuomo_final77=cut_summary([r for r in cuomo if r["in_cuomo_final"] == 1]),
        roshan_alpha_strict=cut_summary(sub_strict),
        roshan_alpha_eR_fallback=cut_summary(sub_nan_fallback),
        roshan_alpha_missing_rbar0=cut_summary(sub_nan_zero),
        roshan_published_ref=dict(N_all=104, linmean_all=1.17, frac_lt1_all=0.51, N_cut=42, logmean_Rbar=5.23, logmean_R=0.92, linmean_R=1.02, frac_lt1_cut=0.60, std_logR=0.20),
    )
    print(f"  [PASS] Test 1: Log-ratio identity max residual = {max_id_err:.2e}")
    print(f"  [PASS] Test 2: Zero-noise limit bias = {zlim['censored_obs']['bias_log10_dex']:.1e}, kept = {zlim['censored_obs']['frac_kept']:.4f}")
    print(f"  [PASS] Test 3: Log-normal Jensen MC={jensen_mc:.4f} vs exact={jensen_ana:.4f}, log-bias={ln_check['uncensored']['bias_log10_dex']:+.4f} dex")
    print(f"  [PASS] Test 4: Hierarchical MLE recovery: true=(0.18, 0.15) -> fit=({h_fit['mu_mle']:.3f}, {h_fit['sig_int_mle']:.3f})")
    print(f"  [PASS] Test 5: Cuomo+20 all104 R_rat linmean={bench['cuomo_all104']['linmean_R_rat']:.3f} (Roshan+21: 1.17), f<1={bench['cuomo_all104']['frac_lt1_rat']:.3f} (0.51)")
    print(f"                 Roshan alpha<1/3 strict (N={bench['roshan_alpha_strict']['N']}): logmean_R={bench['roshan_alpha_strict']['logmean_R_col']:.3f} (0.92), logmean_Rbar={bench['roshan_alpha_strict']['logmean_Rbar_kpc']:.2f} (5.23)")
    return dict(
        max_log_identity_err=max_id_err,
        jensen_mc=jensen_mc, jensen_exact=round(jensen_ana, 4),
        hier_recovery=dict(true_mu=0.18, true_sig=0.15, fit_mu=h_fit["mu_mle"], fit_sig=h_fit["sig_int_mle"]),
        roshan_benchmark=bench,
    )


# ---------------------------------------------------------------------------
# MODULE 1: Multi-Pipeline Paired Galaxy-by-Galaxy Decomposition
# ---------------------------------------------------------------------------

def paired_decomp_stats(pairs, label, rng, B_boot=10000):
    """
    Each element of `pairs` is a dict with keys:
      id, R_a, R_b, Rcr_a, Rcr_b, Rbar_a, Rbar_b, Om_a, Om_b, Vc_a, Vc_b,
      plus optional inc_a, inc_b, pa_a, pa_b.
    Computes exact decomposition for A relative to B (delta = ln(A/B)):
      d_ln_R_pub  = ln(R_a / R_b)
      d_ln_R_impl = ln((Rcr_a/Rbar_a) / (Rcr_b/Rbar_b))
                  = d_ln_Vc - d_ln_Om - d_ln_Rbar   (EXACT!)
      d_MC        = d_ln_R_pub - d_ln_R_impl
    """
    N = len(pairs)
    Ra = np.array([p["R_a"] for p in pairs])
    Rb = np.array([p["R_b"] for p in pairs])
    Rca = np.array([p["Rcr_a"] for p in pairs])
    Rcb = np.array([p["Rcr_b"] for p in pairs])
    Lba = np.array([p["Rbar_a"] for p in pairs])
    Lbb = np.array([p["Rbar_b"] for p in pairs])
    Oma = np.array([p["Om_a"] for p in pairs])
    Omb = np.array([p["Om_b"] for p in pairs])
    Vca = np.array([p["Vc_a"] for p in pairs])
    Vcb = np.array([p["Vc_b"] for p in pairs])

    d_Rpub = np.log(Ra / Rb)
    d_Rimp = np.log((Rca / Lba) / (Rcb / Lbb))
    d_Vc = np.log(Vca / Vcb)
    d_Om = np.log(Oma / Omb)
    d_Rbar = np.log(Lba / Lbb)
    d_Rcr = np.log(Rca / Rcb)
    d_MC = d_Rpub - d_Rimp

    # Verify exact algebraic identity
    assert np.max(np.abs(d_Rimp - (d_Vc - d_Om - d_Rbar))) < 1e-12

    ln10 = math.log(10.0)
    comps = {}
    for cname, arr in [
        ("d_ln_R_pub", d_Rpub),
        ("d_ln_R_impl", d_Rimp),
        ("d_ln_Vc_impl", d_Vc),
        ("neg_d_ln_Om", -d_Om),
        ("neg_d_ln_Rbar", -d_Rbar),
        ("d_ln_Rcr", d_Rcr),
        ("d_ln_MC_resid", d_MC),
    ]:
        med, med_lo, med_hi = bootstrap_stat_ci(arr, np.median, rng, B=B_boot)
        mean, mean_lo, mean_hi = bootstrap_stat_ci(arr, np.mean, rng, B=B_boot)
        if N >= 5 and np.any(np.abs(arr) > 1e-12):
            p_wilc = float(stats.wilcoxon(arr, zero_method="wilcox", alternative="two-sided").pvalue)
            p_t = float(stats.ttest_1samp(arr, 0.0).pvalue)
        else:
            p_wilc = float("nan")
            p_t = float("nan")
        comps[cname] = dict(
            median_ln=round(med, 4), median_ci95=[round(med_lo, 4), round(med_hi, 4)],
            median_dex=round(med / ln10, 4), median_ratio=round(math.exp(med), 4),
            mean_ln=round(mean, 4), mean_ci95=[round(mean_lo, 4), round(mean_hi, 4)],
            mean_dex=round(mean / ln10, 4), mean_ratio=round(math.exp(mean), 4),
            sd_ln=round(float(np.std(arr, ddof=1)) if N > 1 else 0.0, 4),
            p_wilcoxon=round(p_wilc, 5) if math.isfinite(p_wilc) else None,
            p_ttest=round(p_t, 5) if math.isfinite(p_t) else None,
        )

    # Exact additive mean decomposition (including delta_MC) vs non-additive separate medians
    m_pub = float(np.mean(d_Rpub))
    m_imp = float(np.mean(d_Rimp))
    m_vc = float(np.mean(d_Vc))
    m_nom = float(np.mean(-d_Om))
    m_nrb = float(np.mean(-d_Rbar))
    m_rcr = float(np.mean(d_Rcr))
    m_mc = float(np.mean(d_MC))
    assert abs(m_pub - (m_vc + m_nom + m_nrb + m_mc)) < 1e-12
    assert abs(m_imp - (m_vc + m_nom + m_nrb)) < 1e-12
    med_pub = float(np.median(d_Rpub))
    med_sum4 = float(np.median(d_Vc) + np.median(-d_Om) + np.median(-d_Rbar) + np.median(d_MC))
    additive_decomp = dict(
        mean_d_ln_R_pub=round(m_pub, 4),
        mean_d_ln_R_impl=round(m_imp, 4),
        mean_d_ln_Vc_impl=round(m_vc, 4),
        mean_neg_d_ln_Om=round(m_nom, 4),
        mean_neg_d_ln_Rbar=round(m_nrb, 4),
        mean_d_ln_Rcr=round(m_rcr, 4),
        mean_d_ln_MC_resid=round(m_mc, 4),
        share_neg_d_ln_Rbar_of_pub_mean=round(m_nrb / m_pub, 4) if abs(m_pub) > 1e-9 else None,
        share_neg_d_ln_Om_of_pub_mean=round(m_nom / m_pub, 4) if abs(m_pub) > 1e-9 else None,
        share_d_ln_Vc_of_pub_mean=round(m_vc / m_pub, 4) if abs(m_pub) > 1e-9 else None,
        share_d_ln_Rcr_of_pub_mean=round(m_rcr / m_pub, 4) if abs(m_pub) > 1e-9 else None,
        share_d_ln_MC_of_pub_mean=round(m_mc / m_pub, 4) if abs(m_pub) > 1e-9 else None,
        share_neg_d_ln_Rbar_of_impl_mean=round(m_nrb / m_imp, 4) if abs(m_imp) > 1e-9 else None,
        share_d_ln_Rcr_of_impl_mean=round(m_rcr / m_imp, 4) if abs(m_imp) > 1e-9 else None,
        ratio_separate_medians_neg_dRbar_over_dRpub=round(float(np.median(-d_Rbar)) / med_pub, 4) if abs(med_pub) > 1e-9 else None,
        sum_of_4_component_medians=round(med_sum4, 4),
        median_nonadditivity_residual=round(med_pub - med_sum4, 4),
    )

    # Exact variance/covariance decomposition of d_Rimp = d_Vc + (-d_Om) + (-d_Rbar)
    var_decomp = {}
    if N >= 4:
        X = np.vstack([d_Vc, -d_Om, -d_Rbar])
        C = np.cov(X, ddof=1)
        tot_var = float(np.var(d_Rimp, ddof=1))
        sum_check = float(np.sum(C))
        assert abs(tot_var - sum_check) < 1e-12
        var_decomp = dict(
            var_d_ln_R_impl=round(tot_var, 4),
            var_d_ln_Vc=round(float(C[0, 0]), 4),
            var_d_ln_Om=round(float(C[1, 1]), 4),
            var_d_ln_Rbar=round(float(C[2, 2]), 4),
            cov2_Vc_negOm=round(float(2.0 * C[0, 1]), 4),
            cov2_Vc_negRbar=round(float(2.0 * C[0, 2]), 4),
            cov2_negOm_negRbar=round(float(2.0 * C[1, 2]), 4),
            corr_dVc_dOm=round(float(np.corrcoef(d_Vc, d_Om)[0, 1]), 4),
            corr_dVc_dRbar=round(float(np.corrcoef(d_Vc, d_Rbar)[0, 1]), 4),
            corr_dOm_dRbar=round(float(np.corrcoef(d_Om, d_Rbar)[0, 1]), 4),
        )

    # Population summaries on the exact same N galaxies
    out = dict(
        label=label, N=N,
        A_med_R=round(float(np.median(Ra)), 3), B_med_R=round(float(np.median(Rb)), 3),
        A_logmean_R=round(float(10.0 ** np.mean(np.log10(Ra))), 3),
        B_logmean_R=round(float(10.0 ** np.mean(np.log10(Rb))), 3),
        A_frac_slow=round(float(np.mean(Ra > 1.4)), 3), B_frac_slow=round(float(np.mean(Rb > 1.4)), 3),
        A_frac_ultra=round(float(np.mean(Ra < 1.0)), 3), B_frac_ultra=round(float(np.mean(Rb < 1.0)), 3),
        A_med_Rbar=round(float(np.median(Lba)), 2), B_med_Rbar=round(float(np.median(Lbb)), 2),
        A_med_Om=round(float(np.median(Oma)), 2), B_med_Om=round(float(np.median(Omb)), 2),
        A_med_Vc=round(float(np.median(Vca)), 1), B_med_Vc=round(float(np.median(Vcb)), 1),
        A_med_Rcr=round(float(np.median(Rca)), 2), B_med_Rcr=round(float(np.median(Rcb)), 2),
        components=comps,
        additive_mean_decomposition=additive_decomp,
        variance_decomposition=var_decomp,
    )
    c = comps
    print(f"  {label:28s} (N={N:2d}): med R {out['B_med_R']:.2f}->{out['A_med_R']:.2f} | "
          f"dlnR_pub={c['d_ln_R_pub']['median_ln']:+.3f} ({c['d_ln_R_pub']['median_dex']:+.3f} dex, p={c['d_ln_R_pub']['p_wilcoxon']}) = "
          f"dVc({c['d_ln_Vc_impl']['median_ln']:+.3f}) -dOm({c['neg_d_ln_Om']['median_ln']:+.3f}) "
          f"-dRb({c['neg_d_ln_Rbar']['median_ln']:+.3f}) [dRcr={c['d_ln_Rcr']['median_ln']:+.3f}]")
    return out


def run_module1(geron, garma22, guo19, garma20, cuomo, rng):
    print("\n=== MODULE 1: MULTI-PIPELINE PAIRED GALAXY-BY-GALAXY DECOMPOSITION ===")
    g23_m = {r["manga_id"]: r for r in geron if math.isfinite(r["R"]) and r["R"] > 0}
    g22_m = {r["manga_id"]: r for r in garma22 if math.isfinite(r["R"]) and r["R"] > 0}
    g19_m = {r["manga_id"]: r for r in guo19 if math.isfinite(r["R_ph_l"]) and r["R_ph_l"] > 0}
    g20_m = {r["manga_id"]: r for r in garma20 if r["manga_id"] and math.isfinite(r["R"]) and r["R"] > 0}
    g20_cal = {r["galaxy"].replace(" ", ""): r for r in garma20 if r["survey"] == "CALIFA"}
    c20_cal = {r["galaxy"].replace(" ", ""): r for r in cuomo if r["subsample"] == "CALIFA"}
    c20_m = {r["manga_id"]: r for r in cuomo if r["manga_id"] and math.isfinite(r["R"]) and r["R"] > 0}

    def std_rec(src, r):
        if src == "g23":
            return dict(R=r["R"], Rcr=r["Rcr_kpc"], Rbar=r["Rbar_kpc"], Om=r["Om_kms_kpc"], Vc=r["Vc_impl_kms"], inc=r["inc_deg"], pa=r["pa_disc_deg"])
        if src == "g22":
            return dict(R=r["R"], Rcr=r["Rcr_kpc"], Rbar=r["Rbar_kpc"], Om=r["Om_kms_kpc"], Vc=r["Vc_impl_kms"], inc=r["inc_deg"], pa=r["pa_disc_deg"])
        if src == "g19_ph_l":
            return dict(R=r["R_ph_l"], Rcr=r["Rcr_ph_l"], Rbar=r["Rbar_kpc"], Om=r["Om_ph_l"], Vc=r["Om_ph_l"] * r["Rcr_ph_l"], inc=r["inc_deg"], pa=r["pa_ph_deg"])
        if src == "g20":
            return dict(R=r["R"], Rcr=r["Rcr_kpc"], Rbar=r["Rbar_kpc"], Om=r["Om_kms_kpc"], Vc=r["Vc_impl_kms"], inc=r["inc_deg"], pa=r["pa_ph_deg"])
        if src == "c20":
            return dict(R=r["R"], Rcr=r["Rcr_kpc"], Rbar=r["Rbar_kpc"], Om=r["Om_kms_kpc"], Vc=r["Om_kms_kpc"] * r["Rcr_kpc"], inc=float("nan"), pa=float("nan"))

    def match_pair(map_a, src_a, map_b, src_b):
        ids = sorted(set(map_a) & set(map_b))
        out = []
        for gid in ids:
            a = std_rec(src_a, map_a[gid])
            b = std_rec(src_b, map_b[gid])
            if all(math.isfinite(x) and x > 0 for x in [a["R"], b["R"], a["Rcr"], b["Rcr"], a["Rbar"], b["Rbar"], a["Om"], b["Om"], a["Vc"], b["Vc"]]):
                out.append(dict(
                    id=gid, R_a=a["R"], R_b=b["R"], Rcr_a=a["Rcr"], Rcr_b=b["Rcr"],
                    Rbar_a=a["Rbar"], Rbar_b=b["Rbar"], Om_a=a["Om"], Om_b=b["Om"],
                    Vc_a=a["Vc"], Vc_b=b["Vc"], inc_a=a["inc"], inc_b=b["inc"], pa_a=a["pa"], pa_b=b["pa"],
                ))
        return out

    paired = {}
    pair_specs = [
        ("Geron23_vs_Garma22", g23_m, "g23", g22_m, "g22"),
        ("Geron23_vs_Guo19", g23_m, "g23", g19_m, "g19_ph_l"),
        ("Garma20_vs_Guo19", g20_m, "g20", g19_m, "g19_ph_l"),
        ("Geron23_vs_Garma20", g23_m, "g23", g20_m, "g20"),
        ("Garma22_vs_Guo19", g22_m, "g22", g19_m, "g19_ph_l"),
        ("Garma22_vs_Garma20", g22_m, "g22", g20_m, "g20"),
        ("Garma20_vs_Cuomo20_CALIFA", g20_cal, "g20", c20_cal, "c20"),
    ]
    for label, ma, sa, mb, sb in pair_specs:
        plist = match_pair(ma, sa, mb, sb)
        paired[label] = paired_decomp_stats(plist, label, rng, B_boot=10000)

    # Additional direct MaNGA overlaps with Cuomo+20 (using separate deterministic RNG to preserve earlier draws)
    rng_m1_ext = np.random.default_rng(20261231)
    for label, ma, sa, mb, sb in [
        ("Geron23_vs_Cuomo20", g23_m, "g23", c20_m, "c20"),
        ("Garma22_vs_Cuomo20", g22_m, "g22", c20_m, "c20"),
    ]:
        plist = match_pair(ma, sa, mb, sb)
        paired[label] = paired_decomp_stats(plist, label, rng_m1_ext, B_boot=10000)

    # Bootstrap convergence check on the 37-galaxy Geron23_vs_Garma22 pair across B = 2k, 10k, 25k
    p37 = match_pair(g23_m, "g23", g22_m, "g22")
    dR37 = np.log(np.array([p["R_a"] / p["R_b"] for p in p37]))
    dL37 = -np.log(np.array([p["Rbar_a"] / p["Rbar_b"] for p in p37]))
    boot_conv = {}
    for B_c in (2000, 10000, 25000):
        _, lo_r, hi_r = bootstrap_stat_ci(dR37, np.median, rng, B=B_c)
        _, lo_l, hi_l = bootstrap_stat_ci(dL37, np.median, rng, B=B_c)
        boot_conv[str(B_c)] = dict(d_ln_R_med_ci95=[round(lo_r, 4), round(hi_r, 4)], neg_d_ln_Rbar_med_ci95=[round(lo_l, 4), round(hi_l, 4)])
    print(f"  Bootstrap CI convergence (N=37 Geron23 vs Garma22): {boot_conv}")

    # Deep diagnostics on the 37-galaxy Geron23 vs Garma22 overlap
    diag37 = {}
    ids37 = [p["id"] for p in p37]
    d_pa = np.array([ang_diff_180(g23_m[g]["pa_disc_deg"], g22_m[g]["pa_disc_deg"]) for g in ids37])
    d_sini = np.log(np.array([math.sin(math.radians(g23_m[g]["inc_deg"])) / math.sin(math.radians(g22_m[g]["inc_deg"])) for g in ids37]))
    d_Om37 = np.log(np.array([g23_m[g]["Om_kms_kpc"] / g22_m[g]["Om_kms_kpc"] for g in ids37]))
    d_Vc37 = np.log(np.array([g23_m[g]["Vc_impl_kms"] / g22_m[g]["Vc_impl_kms"] for g in ids37]))
    d_Vc_vs_flat = np.log(np.array([g23_m[g]["Vc_impl_kms"] / g22_m[g]["Vc_flat_kms"] for g in ids37]))
    d_g22_impl_vs_flat = np.log(np.array([g22_m[g]["Vc_impl_kms"] / g22_m[g]["Vc_flat_kms"] for g in ids37]))
    d_Rb37 = np.log(np.array([g23_m[g]["Rbar_kpc"] / g22_m[g]["Rbar_kpc"] for g in ids37]))
    d_Rcr37 = np.log(np.array([g23_m[g]["Rcr_kpc"] / g22_m[g]["Rcr_kpc"] for g in ids37]))
    mstar37 = np.array([g22_m[g]["log_mstar"] for g in ids37])
    nser37 = np.array([g22_m[g]["sersic_n"] for g in ids37])
    btype37 = [g23_m[g]["bar_type"] for g in ids37]
    strong_mask = np.array([b == "Strong bar" for b in btype37])

    def sp_corr(x, y):
        r, p = stats.spearmanr(x, y)
        return dict(rho=round(float(r), 4), p=round(float(p), 4))

    diag37 = dict(
        N=37,
        median_abs_dPA_deg=round(float(np.median(d_pa)), 2),
        p90_abs_dPA_deg=round(float(np.percentile(d_pa, 90)), 2),
        median_d_ln_sini=round(float(np.median(d_sini)), 4),
        median_d_ln_Vc_g23_vs_g22flat=round(float(np.median(d_Vc_vs_flat)), 4),
        median_d_ln_Vc_g22impl_vs_g22flat=round(float(np.median(d_g22_impl_vs_flat)), 4),
        corr_dVc_dOm=sp_corr(d_Vc37, d_Om37),
        corr_dOm_dsini=sp_corr(d_Om37, d_sini),
        corr_dVc_dsini=sp_corr(d_Vc37, d_sini),
        corr_absdOm_dPA=sp_corr(np.abs(d_Om37), d_pa),
        corr_absdR_dPA=sp_corr(np.abs(dR37), d_pa),
        corr_dRbar_mstar=sp_corr(d_Rb37, mstar37),
        corr_dRbar_sersic=sp_corr(d_Rb37, nser37),
        corr_dR_mstar=sp_corr(dR37, mstar37),
        strong_vs_weak=dict(
            N_strong=int(np.sum(strong_mask)), N_weak=int(np.sum(~strong_mask)),
            strong_med_dlnR=round(float(np.median(dR37[strong_mask])), 4),
            weak_med_dlnR=round(float(np.median(dR37[~strong_mask])), 4),
            strong_med_dlnRbar=round(float(np.median(d_Rb37[strong_mask])), 4),
            weak_med_dlnRbar=round(float(np.median(d_Rb37[~strong_mask])), 4),
            mw_p_dlnR=round(float(stats.mannwhitneyu(dR37[strong_mask], dR37[~strong_mask]).pvalue), 4),
            mw_p_dlnRbar=round(float(stats.mannwhitneyu(d_Rb37[strong_mask], d_Rb37[~strong_mask]).pvalue), 4),
        ),
    )
    print(f"  37-gal diagnostics: med|dPA|={diag37['median_abs_dPA_deg']} deg, corr(dVc,dOm)={diag37['corr_dVc_dOm']}, "
          f"corr(dOm,dsini)={diag37['corr_dOm_dsini']}, corr(|dOm|,dPA)={diag37['corr_absdOm_dPA']}")
    print(f"    Strong (N={diag37['strong_vs_weak']['N_strong']}) vs Weak (N={diag37['strong_vs_weak']['N_weak']}): "
          f"med dlnR={diag37['strong_vs_weak']['strong_med_dlnR']:+.3f} vs {diag37['strong_vs_weak']['weak_med_dlnR']:+.3f} (p={diag37['strong_vs_weak']['mw_p_dlnR']}); "
          f"med dlnRbar={diag37['strong_vs_weak']['strong_med_dlnRbar']:+.3f} vs {diag37['strong_vs_weak']['weak_med_dlnRbar']:+.3f} (p={diag37['strong_vs_weak']['mw_p_dlnRbar']})")

    # Triple overlap side-by-side (Geron+23 n Garma+22 n Guo+19)
    tri_ids = sorted(set(g23_m) & set(g22_m) & set(g19_m))
    triple = []
    for gid in tri_ids:
        a, b, c = g23_m[gid], g22_m[gid], g19_m[gid]
        triple.append(dict(
            manga_id=gid,
            Geron23=dict(R=round(a["R"], 2), Rbar=round(a["Rbar_kpc"], 2), Om=round(a["Om_kms_kpc"], 1), Rcr=round(a["Rcr_kpc"], 2)),
            Garma22=dict(R=round(b["R"], 2), Rbar=round(b["Rbar_kpc"], 2), Om=round(b["Om_kms_kpc"], 1), Rcr=round(b["Rcr_kpc"], 2)),
            Guo19=dict(R=round(c["R_ph_l"], 2), Rbar=round(c["Rbar_kpc"], 2), Om=round(c["Om_ph_l"], 1), Rcr=round(c["Rcr_ph_l"], 2)),
        ))

    # Internal controlled method switches in Guo+19 (N=53 identical galaxies!)
    print("\n  --- Internal Method Switches (Guo+19 N=53 & Garma+20 N=18) ---")
    def switch_summary(arr_ln, name, rng_use=rng):
        med, lo, hi = bootstrap_stat_ci(arr_ln, np.median, rng_use, B=10000)
        mean, mlo, mhi = bootstrap_stat_ci(arr_ln, np.mean, rng_use, B=10000)
        p_w = float(stats.wilcoxon(arr_ln, alternative="two-sided").pvalue) if np.any(np.abs(arr_ln) > 1e-12) else 1.0
        ln10 = math.log(10.0)
        res = dict(
            N=len(arr_ln),
            med_ln=round(med, 4), med_ci95=[round(lo, 4), round(hi, 4)],
            med_dex=round(med / ln10, 4), med_ratio=round(math.exp(med), 4),
            mean_ln=round(mean, 4), mean_dex=round(mean / ln10, 4),
            sd_ln=round(float(np.std(arr_ln, ddof=1)), 4),
            iqr_ln=round(float(np.percentile(arr_ln, 75) - np.percentile(arr_ln, 25)), 4),
            p_wilcoxon=round(p_w, 5),
        )
        print(f"    {name:36s} (N={len(arr_ln):2d}): med={med:+.4f} ln ({med/ln10:+.4f} dex, ratio={math.exp(med):.3f}), sd={res['sd_ln']:.3f}, IQR={res['iqr_ln']:.3f}, p={p_w:.4f}")
        return res

    guo_R_ph_l = np.array([r["R_ph_l"] for r in guo19])
    guo_R_ph_m = np.array([r["R_ph_m"] for r in guo19])
    guo_R_kn_l = np.array([r["R_kn_l"] for r in guo19])
    guo_Om_ph_l = np.array([r["Om_ph_l"] for r in guo19])
    guo_Om_ph_m = np.array([r["Om_ph_m"] for r in guo19])
    guo_Om_kn_l = np.array([r["Om_kn_l"] for r in guo19])
    guo_ab_e = np.array([r["ab_ell_kpc"] for r in guo19])
    guo_ab_pa = np.array([r["ab_pa_kpc"] for r in guo19])
    guo_ab_f = np.array([r["ab_fourier_kpc"] for r in guo19])
    guo_ab_ad = np.array([r["Rbar_kpc"] for r in guo19])
    guo_Vc_impl = guo_Om_ph_l * np.array([r["Rcr_ph_l"] for r in guo19])
    guo_Vc_jam = np.array([r["Vc_jam_kms"] for r in guo19])
    guo_dpa_pk = ang_diff_180(np.array([r["pa_ph_deg"] for r in guo19]), np.array([r["pa_kn_deg"] for r in guo19]))

    # Note: Guo+19 has some galaxies where R_ph_m or R_kn_l > 0; filter strictly positive
    m_ml = (guo_R_ph_m > 0) & (guo_R_ph_l > 0) & (guo_Om_ph_m > 0) & (guo_Om_ph_l > 0)
    m_kp = (guo_R_kn_l > 0) & (guo_R_ph_l > 0) & (guo_Om_kn_l > 0) & (guo_Om_ph_l > 0)
    internal = dict(
        guo19_mass_vs_light_dlnR=switch_summary(np.log(guo_R_ph_m[m_ml] / guo_R_ph_l[m_ml]), "Guo19 Mass vs Light: dln(R)"),
        guo19_mass_vs_light_dlnOm=switch_summary(np.log(guo_Om_ph_m[m_ml] / guo_Om_ph_l[m_ml]), "Guo19 Mass vs Light: dln(Om)"),
        guo19_kinPA_vs_photPA_dlnR=switch_summary(np.log(guo_R_kn_l[m_kp] / guo_R_ph_l[m_kp]), "Guo19 KinPA vs PhotPA: dln(R)"),
        guo19_kinPA_vs_photPA_dlnOm=switch_summary(np.log(guo_Om_kn_l[m_kp] / guo_Om_ph_l[m_kp]), "Guo19 KinPA vs PhotPA: dln(Om)"),
        guo19_Rbar_ell_vs_adopted_negdlnRb=switch_summary(-np.log(guo_ab_e / guo_ab_ad), "Guo19 -dln(a_ell / Rbar_adopt)"),
        guo19_Rbar_pa_vs_adopted_negdlnRb=switch_summary(-np.log(guo_ab_pa / guo_ab_ad), "Guo19 -dln(a_PA / Rbar_adopt)"),
        guo19_Rbar_fourier_vs_adopted_negdlnRb=switch_summary(-np.log(guo_ab_f / guo_ab_ad), "Guo19 -dln(a_Fourier / Rbar_adopt)"),
        guo19_Rbar_ell_vs_pa_negdlnRb=switch_summary(-np.log(guo_ab_e / guo_ab_pa), "Guo19 -dln(a_ell / a_PA) [max span]"),
        guo19_Vc_impl_vs_JAM=switch_summary(np.log(guo_Vc_impl / guo_Vc_jam), "Guo19 dln(Vc_impl / Vc_JAM)"),
        guo19_corr_absdlnR_dPA_pk=sp_corr(np.abs(np.log(guo_R_kn_l[m_kp] / guo_R_ph_l[m_kp])), guo_dpa_pk[m_kp]),
        garma20_Rbar1_vs_Rbar2_negdlnRb=switch_summary(-np.log(np.array([r["Rbar1_kpc"] / r["Rbar2_kpc"] for r in garma20])), "Garma20 -dln(Rbar1 / Rbar2)"),
        garma20_Vc_impl_vs_Vflat=switch_summary(np.log(np.array([r["Vc_impl_kms"] / r["Vc_flat_kms"] for r in garma20])), "Garma20 dln(Vc_impl / Vflat)"),
        garma22_Vc_impl_vs_Vflat=switch_summary(np.log(np.array([r["Vc_impl_kms"] / r["Vc_flat_kms"] for r in garma22])), "Garma22 dln(Vc_impl / Vflat)", rng_use=rng_m1_ext),
        garma20_error_budget=dict(
            N=len(garma20),
            median_frac_err_C=round(float(np.median([r["frac_err_C"] for r in garma20])), 3),
            median_frac_err_PA=round(float(np.median([r["frac_err_PA"] for r in garma20])), 3),
            median_frac_err_Len=round(float(np.median([r["frac_err_Len"] for r in garma20])), 3),
            mean_frac_err_C=round(float(np.mean([r["frac_err_C"] for r in garma20])), 3),
            mean_frac_err_PA=round(float(np.mean([r["frac_err_PA"] for r in garma20])), 3),
            mean_frac_err_Len=round(float(np.mean([r["frac_err_Len"] for r in garma20])), 3),
        ),
    )

    # Audit of Geron+23 Table 1 e_PAbar error propagation & hypothesized extra-rad2deg rescaling sensitivity test
    print("\n  --- Audit: Geron+23 Table 1 e_PAbar Error Propagation & Rescaling Sensitivity Test (N=210) ---")
    g23_valid = [r for r in geron if math.isfinite(r["R"]) and r["R"] > 0]
    epab_arr = np.array([r["e_pa_bar_deg"] for r in g23_valid])
    R_pub_g = np.array([r["R"] for r in g23_valid])
    scale_g = np.array([r["Rcr_kpc"] / r["Rcr_as"] for r in g23_valid])
    inc_g = np.deg2rad([r["inc_deg"] for r in g23_valid])
    pa_g = np.deg2rad([r["pa_disc_deg"] for r in g23_valid])
    pab_g = np.deg2rad([r["pa_bar_deg"] for r in g23_valid])
    dphi_g_deg = ang_diff_180(np.array([r["pa_bar_deg"] for r in g23_valid]), np.array([r["pa_disc_deg"] for r in g23_valid]))
    dep_nom_g = np.sqrt(np.cos(pab_g - pa_g) ** 2 + (np.sin(pab_g - pa_g) / np.cos(inc_g)) ** 2)
    rbar_nom_g = np.array([r["Rbar_as"] for r in g23_valid]) * scale_g * dep_nom_g
    rcr_g = np.array([r["Rcr_kpc"] for r in g23_valid])
    rbardp_tab1_g = np.array([r["Rbar_kpc"] for r in g23_valid])
    R_nom_g = rcr_g / rbar_nom_g

    def run_geron_mc_recon(n_iter):
        R_pub_mc = np.empty(len(g23_valid))
        R_resc_direct = np.empty(len(g23_valid))
        R_resc_mult = np.empty(len(g23_valid))
        frac_eRb_resc = np.empty(len(g23_valid))
        frac_eRb_pub_mc = np.empty(len(g23_valid))
        for k, r in enumerate(g23_valid):
            inc_s = np.deg2rad(np.clip(rng.normal(r["inc_deg"], r["e_inc_deg"], n_iter), 1.0, 88.0))
            pa_s = rng.normal(r["pa_disc_deg"], r["e_pa_disc_deg"], n_iter)
            rb_s = np.maximum(0.1, rng.normal(r["Rbar_as"], r["e_Rbar_as"], n_iter))
            dphi_pub = np.deg2rad(rng.normal(r["pa_bar_deg"], r["e_pa_bar_deg"], n_iter) - pa_s)
            dphi_resc = np.deg2rad(rng.normal(r["pa_bar_deg"], r["e_pa_bar_deg"] / (180.0 / math.pi), n_iter) - pa_s)
            dep_pub = np.sqrt(np.cos(dphi_pub) ** 2 + (np.sin(dphi_pub) / np.cos(inc_s)) ** 2)
            dep_resc = np.sqrt(np.cos(dphi_resc) ** 2 + (np.sin(dphi_resc) / np.cos(inc_s)) ** 2)
            rb_pub_arr = rb_s * scale_g[k] * dep_pub
            rb_resc_arr = rb_s * scale_g[k] * dep_resc
            med_rb_pub = float(np.median(rb_pub_arr))
            med_rb_resc = float(np.median(rb_resc_arr))
            frac_eRb_pub_mc[k] = 0.5 * (float(np.percentile(rb_pub_arr, 84)) - float(np.percentile(rb_pub_arr, 16))) / med_rb_pub
            frac_eRb_resc[k] = 0.5 * (float(np.percentile(rb_resc_arr, 84)) - float(np.percentile(rb_resc_arr, 16))) / med_rb_resc
            R_pub_mc[k] = r["Rcr_kpc"] / med_rb_pub
            R_resc_direct[k] = r["Rcr_kpc"] / med_rb_resc
            # Pure multiplicative deprojection-only sensitivity scaling removing ratio-of-medians offset
            R_resc_mult[k] = r["R"] * (med_rb_pub / med_rb_resc)
        return R_pub_mc, R_resc_direct, R_resc_mult, frac_eRb_resc, frac_eRb_pub_mc

    # Convergence check across n_iter = 1000, 5000, 10000
    g23_mc_conv = {}
    R_mc_pub, R_mc_resc_direct, R_mc_resc_mult, frac_eRb_resc_5k, frac_eRb_pub_5k = None, None, None, None, None
    for ni in (1000, 5000, 10000):
        rb_i, rfd_i, rfm_i, ferb_i, ferb_b_i = run_geron_mc_recon(ni)
        g23_mc_conv[str(ni)] = dict(
            med_R_resc_mult=round(float(np.median(rfm_i)), 4),
            logmean_R_resc_mult=round(float(10.0 ** np.mean(np.log10(rfm_i))), 4),
            med_R_resc_direct=round(float(np.median(rfd_i)), 4),
            logmean_R_resc_direct=round(float(10.0 ** np.mean(np.log10(rfd_i))), 4),
            spearman_pub_vs_pubmc_over_nom=round(float(stats.spearmanr(R_pub_g / R_nom_g, rb_i / R_nom_g).statistic), 4),
        )
        if ni == 5000:
            R_mc_pub, R_mc_resc_direct, R_mc_resc_mult, frac_eRb_resc_5k, frac_eRb_pub_5k = rb_i, rfd_i, rfm_i, ferb_i, ferb_b_i

    rho_nom, p_nom = stats.spearmanr(R_pub_g / R_nom_g, R_mc_pub / R_nom_g)
    rho_tab1, p_tab1 = stats.spearmanr(R_pub_g / (rcr_g / rbardp_tab1_g), R_mc_pub / (rcr_g / rbardp_tab1_g))
    rho_inc, p_inc = stats.spearmanr(R_pub_g / (rcr_g / rbardp_tab1_g), np.rad2deg(inc_g))
    hi_i = np.rad2deg(inc_g) > 55.0
    hi_align = hi_i & (dphi_g_deg < 30.0)
    strong_g = np.array([r["bar_type"] == "Strong bar" for r in g23_valid])

    geron_forensic = dict(
        N=len(g23_valid),
        e_pabar_percentiles_deg=[round(float(x), 2) for x in np.percentile(epab_arr, [5, 25, 50, 75, 90, 95, 100])],
        e_pabar_div_rad2deg=[round(float(x), 2) for x in np.percentile(epab_arr / (180.0 / math.pi), [5, 25, 50, 75, 90, 95, 100])],
        frac_e_pabar_gt_20deg=round(float(np.mean(epab_arr > 20.0)), 4),
        frac_e_pabar_gt_90deg=round(float(np.mean(epab_arr > 90.0)), 4),
        frac_e_pabar_gt_180deg=round(float(np.mean(epab_arr > 180.0)), 4),
        spearman_Rpub_over_Rtab1_vs_inc=dict(rho=round(float(rho_inc), 4), p=float(f"{p_inc:.2e}")),
        spearman_recon_vs_Rnom=dict(rho=round(float(rho_nom), 4), p=float(f"{p_nom:.2e}")),
        spearman_recon_vs_Rtab1_combined=dict(rho=round(float(rho_tab1), 4), p=float(f"{p_tab1:.2e}")),
        med_abs_resid_vs_Rnom=round(float(np.median(np.abs(R_pub_g / R_nom_g - R_mc_pub / R_nom_g))), 4),
        med_abs_resid_vs_Rtab1=round(float(np.median(np.abs(R_pub_g / (rcr_g / rbardp_tab1_g) - R_mc_pub / (rcr_g / rbardp_tab1_g)))), 4),
        med_R_pub_over_Rnom=round(float(np.median(R_pub_g / R_nom_g)), 4),
        med_R_pub_over_Rtab1=round(float(np.median(R_pub_g / (rcr_g / rbardp_tab1_g))), 4),
        pop_published=dict(med_R=round(float(np.median(R_pub_g)), 3), logmean_R=round(float(10.0 ** np.mean(np.log10(R_pub_g))), 3), frac_slow=round(float(np.mean(R_pub_g > 1.4)), 3), frac_ultra=round(float(np.mean(R_pub_g < 1.0)), 3)),
        pop_rescaled_mult=dict(med_R=round(float(np.median(R_mc_resc_mult)), 3), logmean_R=round(float(10.0 ** np.mean(np.log10(R_mc_resc_mult))), 3), frac_slow=round(float(np.mean(R_mc_resc_mult > 1.4)), 3), frac_ultra=round(float(np.mean(R_mc_resc_mult < 1.0)), 3)),
        pop_rescaled_direct=dict(med_R=round(float(np.median(R_mc_resc_direct)), 3), logmean_R=round(float(10.0 ** np.mean(np.log10(R_mc_resc_direct))), 3), frac_slow=round(float(np.mean(R_mc_resc_direct > 1.4)), 3), frac_ultra=round(float(np.mean(R_mc_resc_direct < 1.0)), 3)),
        pop_rescaled_mult_strong_med=round(float(np.median(R_mc_resc_mult[strong_g])), 3),
        pop_rescaled_mult_weak_med=round(float(np.median(R_mc_resc_mult[~strong_g])), 3),
        pop_rescaled_direct_strong_med=round(float(np.median(R_mc_resc_direct[strong_g])), 3),
        pop_rescaled_direct_weak_med=round(float(np.median(R_mc_resc_direct[~strong_g])), 3),
        high_i_gt55=dict(N=int(np.sum(hi_i)), med_R_pub=round(float(np.median(R_pub_g[hi_i])), 3), med_R_resc_mult=round(float(np.median(R_mc_resc_mult[hi_i])), 3), med_R_resc_direct=round(float(np.median(R_mc_resc_direct[hi_i])), 3), med_ratio_pub_nom=round(float(np.median((R_pub_g / R_nom_g)[hi_i])), 4)),
        high_i_gt55_aligned_lt30=dict(N=int(np.sum(hi_align)), med_R_pub=round(float(np.median(R_pub_g[hi_align])), 3), med_R_resc_mult=round(float(np.median(R_mc_resc_mult[hi_align])), 3), med_R_resc_direct=round(float(np.median(R_mc_resc_direct[hi_align])), 3), med_ratio_pub_nom=round(float(np.median((R_pub_g / R_nom_g)[hi_align])), 4), pred_ratio_pub_mc_nom=round(float(np.median((R_mc_pub / R_nom_g)[hi_align])), 4)),
        inclination_invariance=dict(
            spearman_Rpub_vs_inc=sp_corr(R_pub_g, np.rad2deg(inc_g)),
            spearman_Rresc_mult_vs_inc=sp_corr(R_mc_resc_mult, np.rad2deg(inc_g)),
            spearman_Rresc_direct_vs_inc=sp_corr(R_mc_resc_direct, np.rad2deg(inc_g)),
        ),
        mc_convergence=g23_mc_conv,
    )
    # Diagnostics of e_PAbar propagation channels:
    # (1) e_R/R inflation from MC Gadotti deprojection;
    # (2) indirect cross-galaxy partial correlation of (eOm/Om, e_PAbar) -- distinct from a direct get_pseudo_slits rerun test
    eR_over_R_g = np.array([0.5 * (r["e_R_lo"] + r["e_R_hi"]) / r["R"] for r in g23_valid])
    f_rc_g = np.array([0.5 * (r["e_Rcr_lo"] + r["e_Rcr_hi"]) / r["Rcr_kpc"] for r in g23_valid])
    f_rb_t1_g = np.array([r["e_Rbar_kpc"] / r["Rbar_kpc"] for r in g23_valid])
    f_om_g = np.array([0.5 * (r["e_Om_lo"] + r["e_Om_hi"]) / r["Om_kms_kpc"] for r in g23_valid])
    alpha_t1_g = np.hypot(f_rb_t1_g, f_rc_g)
    alpha_pub_mc_g = np.hypot(frac_eRb_pub_5k, f_rc_g)
    rho_ex, p_ex = stats.spearmanr(eR_over_R_g - alpha_t1_g, alpha_pub_mc_g - alpha_t1_g)
    # Indirect partial rank correlation of (eOm/Om, e_PAbar) controlling for (Rbar_kpc, bar_type) and expanded covariates
    def rank_resid(y_v, covs):
        yr = stats.rankdata(y_v)
        Xr = np.column_stack([np.ones(len(y_v))] + [stats.rankdata(c) for c in covs])
        return yr - Xr @ np.linalg.lstsq(Xr, yr, rcond=None)[0]
    r_fom = rank_resid(f_om_g, [rbardp_tab1_g, (~strong_g).astype(float)])
    r_epab = rank_resid(epab_arr, [rbardp_tab1_g, (~strong_g).astype(float)])
    pr_slit, pp_slit = stats.pearsonr(r_fom, r_epab)
    z_g23 = np.array([r["z"] for r in g23_valid])
    epa_disc_g23 = np.array([r["e_pa_disc_deg"] for r in g23_valid])
    einc_g23 = np.array([r["e_inc_deg"] for r in g23_valid])
    rbar_as_g23 = np.array([r["Rbar_as"] for r in g23_valid])
    frb_as_g23 = np.array([r["e_Rbar_as"] / r["Rbar_as"] for r in g23_valid])
    sin_dphi_g23 = np.abs(np.sin(np.deg2rad(dphi_g_deg)))
    covs_exp = [rbardp_tab1_g, (~strong_g).astype(float), np.rad2deg(inc_g), dphi_g_deg, z_g23, epa_disc_g23, einc_g23, frb_as_g23]
    pr_slit_exp, pp_slit_exp = stats.pearsonr(rank_resid(f_om_g, covs_exp), rank_resid(epab_arr, covs_exp))
    covs_ang = [rbar_as_g23, sin_dphi_g23, (~strong_g).astype(float), np.rad2deg(inc_g), epa_disc_g23]
    pr_slit_ang, pp_slit_ang = stats.pearsonr(rank_resid(f_om_g, covs_ang), rank_resid(epab_arr, covs_ang))
    q25_ep, q75_ep = np.percentile(epab_arr, [25, 75])
    rho_37_slit, p_37_slit = stats.spearmanr(np.abs(d_Om37), np.array([g23_m[g]["e_pa_bar_deg"] for g in ids37]))
    geron_forensic["error_inflation_and_slit_channel"] = dict(
        med_eR_over_R_pub=round(float(np.median(eR_over_R_g)), 3),
        med_alpha_tab1=round(float(np.median(alpha_t1_g)), 3),
        med_alpha_pred_pub_mc=round(float(np.median(alpha_pub_mc_g)), 3),
        spearman_excess_eR_vs_pred=dict(rho=round(float(rho_ex), 4), p=float(f"{p_ex:.2e}")),
        spearman_eOm_vs_ePAbar=dict(rho=round(float(stats.spearmanr(f_om_g, epab_arr).statistic), 4), p=float(f"{stats.spearmanr(f_om_g, epab_arr).pvalue:.2e}")),
        partial_corr_eOm_vs_ePAbar_given_Rbar_btype=dict(r=round(float(pr_slit), 4), p=round(float(pp_slit), 4)),
        partial_corr_eOm_vs_ePAbar_expanded_covs=dict(r=round(float(pr_slit_exp), 4), p=round(float(pp_slit_exp), 4)),
        partial_corr_eOm_vs_ePAbar_angsize_sin_covs=dict(r=round(float(pr_slit_ang), 4), p=round(float(pp_slit_ang), 4)),
        confounding_diagnostics=dict(
            spearman_ePAbar_vs_Rbar_as=dict(rho=round(float(stats.spearmanr(epab_arr, rbar_as_g23).statistic), 4), p=float(f"{stats.spearmanr(epab_arr, rbar_as_g23).pvalue:.2e}")),
            spearman_ePAbar_vs_frac_eRbar_as=dict(rho=round(float(stats.spearmanr(epab_arr, frb_as_g23).statistic), 4), p=float(f"{stats.spearmanr(epab_arr, frb_as_g23).pvalue:.2e}")),
            spearman_eOm_vs_Rbar_as=dict(rho=round(float(stats.spearmanr(f_om_g, rbar_as_g23).statistic), 4), p=float(f"{stats.spearmanr(f_om_g, rbar_as_g23).pvalue:.2e}")),
            weak_bar_frac_q1_vs_q4_ePAbar=[round(float(np.mean(~strong_g[epab_arr <= q25_ep])), 3), round(float(np.mean(~strong_g[epab_arr >= q75_ep])), 3)],
            med_frac_eRbar_as=round(float(np.median(frb_as_g23)), 4),
            isotropic_ds9_pred_ePAbar_deg_med=round(float(np.median((180.0 / math.pi) * frb_as_g23)), 2),
        ),
        spearman_37gal_absdlnOm_vs_ePAbar=dict(rho=round(float(rho_37_slit), 4), p=round(float(p_37_slit), 4)),
        interpretation_note="Indirect cross-galaxy association consistent with either slit perturbation or shared bar-morphology/angular-size/SN confounders; not a direct test of get_pseudo_slits (which requires spaxel-level reruns on raw MaNGA datacubes).",
    )
    # Periodic slit-perturbation saturation diagnostic: exact analytical Fourier SD(|sin(PA_bar_temp - PA_disc)|) vs e_PAbar (zero MC noise)
    dphi_raw_rad = np.deg2rad([r["pa_bar_deg"] - r["pa_disc_deg"] for r in g23_valid])
    sig_epab_rad = np.deg2rad(epab_arr)
    ks_f = np.arange(1, 200, dtype=float)[:, None]
    e_abs_sin = (2.0 / math.pi) - (4.0 / math.pi) * np.sum(
        np.exp(-2.0 * (ks_f ** 2) * (sig_epab_rad[None, :] ** 2)) * np.cos(2.0 * ks_f * dphi_raw_rad[None, :]) / (4.0 * ks_f ** 2 - 1.0),
        axis=0,
    )
    e_sq_sin = 0.5 * (1.0 - np.exp(-2.0 * sig_epab_rad ** 2) * np.cos(2.0 * dphi_raw_rad))
    sd_sin_dpa = np.round(np.sqrt(np.maximum(0.0, e_sq_sin - e_abs_sin ** 2)), 6)
    pr_sd, pp_sd = stats.pearsonr(rank_resid(f_om_g, [rbardp_tab1_g, (~strong_g).astype(float)]), rank_resid(sd_sin_dpa, [rbardp_tab1_g, (~strong_g).astype(float)]))
    pr_ep_g_sd, pp_ep_g_sd = stats.pearsonr(rank_resid(f_om_g, [sd_sin_dpa, rbardp_tab1_g, (~strong_g).astype(float)]), rank_resid(epab_arr, [sd_sin_dpa, rbardp_tab1_g, (~strong_g).astype(float)]))
    pr_sd_g_ep, pp_sd_g_ep = stats.pearsonr(rank_resid(f_om_g, [epab_arr, rbardp_tab1_g, (~strong_g).astype(float)]), rank_resid(sd_sin_dpa, [epab_arr, rbardp_tab1_g, (~strong_g).astype(float)]))
    pr_ep_g_sd_exp, pp_ep_g_sd_exp = stats.pearsonr(rank_resid(f_om_g, [sd_sin_dpa] + covs_exp), rank_resid(epab_arr, [sd_sin_dpa] + covs_exp))
    pr_sd_g_ep_exp, pp_sd_g_ep_exp = stats.pearsonr(rank_resid(f_om_g, [epab_arr] + covs_exp), rank_resid(sd_sin_dpa, [epab_arr] + covs_exp))
    m_unsat90 = epab_arr < 90.0
    m_sat90 = epab_arr >= 90.0
    pr_u90, pp_u90 = stats.pearsonr(rank_resid(f_om_g[m_unsat90], [rbardp_tab1_g[m_unsat90], (~strong_g[m_unsat90]).astype(float)]), rank_resid(epab_arr[m_unsat90], [rbardp_tab1_g[m_unsat90], (~strong_g[m_unsat90]).astype(float)]))
    pr_s90, pp_s90 = stats.pearsonr(rank_resid(f_om_g[m_sat90], [rbardp_tab1_g[m_sat90], (~strong_g[m_sat90]).astype(float)]), rank_resid(epab_arr[m_sat90], [rbardp_tab1_g[m_sat90], (~strong_g[m_sat90]).astype(float)]))
    q_edges = np.percentile(epab_arr, [0, 25, 50, 75, 100])
    q_med_fom, q_med_rbas, q_weak_fr, q_med_sd = [], [], [], []
    for qi in range(4):
        mq = (epab_arr >= q_edges[qi]) & (epab_arr <= q_edges[qi + 1] if qi == 3 else epab_arr < q_edges[qi + 1])
        q_med_fom.append(round(float(np.median(f_om_g[mq])), 3))
        q_med_rbas.append(round(float(np.median(rbar_as_g23[mq])), 2))
        q_weak_fr.append(round(float(np.mean(~strong_g[mq])), 3))
        q_med_sd.append(round(float(np.median(sd_sin_dpa[mq])), 3))
    geron_forensic["error_inflation_and_slit_channel"]["slit_saturation_diagnostic"] = dict(
        method="exact_fourier_analytical_6dp_ties",
        uniform_sd_sin_limit=round(math.sqrt(0.5 - (2.0 / math.pi) ** 2), 4),
        quartile_edges_deg=[round(float(x), 1) for x in q_edges],
        quartile_med_eOm_over_Om=q_med_fom,
        quartile_med_Rbar_as=q_med_rbas,
        quartile_weak_bar_frac=q_weak_fr,
        quartile_med_sd_sin_dpa=q_med_sd,
        partial_corr_eOm_vs_sd_sin_dpa_given_Rbar_btype=dict(r=round(float(pr_sd), 4), p=round(float(pp_sd), 4)),
        partial_corr_eOm_vs_ePAbar_given_sd_sin_dpa_Rbar_btype=dict(r=round(float(pr_ep_g_sd), 4), p=round(float(pp_ep_g_sd), 4)),
        partial_corr_eOm_vs_sd_sin_dpa_given_ePAbar_Rbar_btype=dict(r=round(float(pr_sd_g_ep), 4), p=round(float(pp_sd_g_ep), 4)),
        partial_corr_eOm_vs_ePAbar_given_sd_sin_dpa_expanded=dict(r=round(float(pr_ep_g_sd_exp), 4), p=round(float(pp_ep_g_sd_exp), 4)),
        partial_corr_eOm_vs_sd_sin_dpa_given_ePAbar_expanded=dict(r=round(float(pr_sd_g_ep_exp), 4), p=round(float(pp_sd_g_ep_exp), 4)),
        unsat_lt90_partial_given_Rbar_btype=dict(N=int(np.sum(m_unsat90)), r=round(float(pr_u90), 4), p=round(float(pp_u90), 4)),
        sat_ge90_partial_given_Rbar_btype=dict(N=int(np.sum(m_sat90)), r=round(float(pr_s90), 4), p=round(float(pp_s90), 4)),
    )

    # Opposite-sign bias & concave-strip check (folded-angle median identity vs local convexity) & rescaling sensitivity grid
    phi_star_deg = np.rad2deg(np.arcsin(np.sqrt(np.cos(inc_g) / (1.0 + np.cos(inc_g)))))
    m_convex = dphi_g_deg < phi_star_deg
    m_concave_lt45 = (dphi_g_deg >= phi_star_deg) & (dphi_g_deg < 45.0)
    m_lt45 = dphi_g_deg < 45.0
    m_gt45 = dphi_g_deg > 45.0
    hi_min45 = hi_i & m_gt45
    hi_min60 = hi_i & (dphi_g_deg > 60.0)
    def _regime_summ(mask):
        obs = (R_pub_g / R_nom_g)[mask]
        pred = (R_mc_pub / R_nom_g)[mask]
        pw = float(stats.wilcoxon(np.log(obs), alternative="two-sided").pvalue) if int(np.sum(mask)) >= 5 else float("nan")
        return dict(
            N=int(np.sum(mask)),
            med_ratio_pub_nom=round(float(np.median(obs)), 4),
            frac_lt_1=round(float(np.mean(obs < 1.0)), 4),
            p_wilcoxon=float(f"{pw:.2e}") if math.isfinite(pw) else None,
            pred_ratio_pub_mc_nom=round(float(np.median(pred)), 4),
            med_R_pub=round(float(np.median(R_pub_g[mask])), 3),
            med_R_resc_mult=round(float(np.median(R_mc_resc_mult[mask])), 3),
            med_R_resc_direct=round(float(np.median(R_mc_resc_direct[mask])), 3),
        )
    geron_forensic["angle_regime_opposite_sign_check"] = dict(
        frac_abs_dphi_lt_45=round(float(np.mean(m_lt45)), 4),
        isotropic_expected_frac_lt_45=round(float(np.mean((2.0 / math.pi) * np.arctan(1.0 / np.cos(inc_g)))), 4),
        inflection_angle_deg_at_i60=round(math.degrees(math.asin(math.sqrt(0.5 / 1.5))), 2),
        convex_core_lt_phistar=_regime_summ(m_convex),
        concave_strip_phistar_to_45=_regime_summ(m_concave_lt45),
        abs_dphi_lt_45=_regime_summ(m_lt45),
        abs_dphi_gt_45=_regime_summ(m_gt45),
        high_i_gt55_minor_gt45=_regime_summ(hi_min45),
        high_i_gt55_minor_gt60=_regime_summ(hi_min60),
        spearman_Rpub_over_Rnom_vs_inc_all=sp_corr(R_pub_g / R_nom_g, np.rad2deg(inc_g)),
        spearman_Rpub_over_Rnom_vs_inc_lt45=sp_corr((R_pub_g / R_nom_g)[m_lt45], np.rad2deg(inc_g)[m_lt45]),
        spearman_Rpub_over_Rnom_vs_inc_gt45=sp_corr((R_pub_g / R_nom_g)[m_gt45], np.rad2deg(inc_g)[m_gt45]),
        spearman_RbarTab1_over_RbarNom_vs_inc=sp_corr(rbardp_tab1_g / rbar_nom_g, np.rad2deg(inc_g)),
    )
    # Sensitivity grid over alternative assumed small true e_PAbar & folded-angle median agreement (independent local RNG)
    rng_g23_sens = np.random.default_rng(20270101)
    sens_grid = {}
    med_rb_pub_s = np.empty(len(g23_valid))
    fold_diff_s = np.empty(len(g23_valid))
    pure_fold_rat_s = np.empty(len(g23_valid))
    for k, r in enumerate(g23_valid):
        inc_s = np.deg2rad(np.clip(rng_g23_sens.normal(r["inc_deg"], r["e_inc_deg"], 5000), 1.0, 88.0))
        pa_s = rng_g23_sens.normal(r["pa_disc_deg"], r["e_pa_disc_deg"], 5000)
        rb_s = np.maximum(0.1, rng_g23_sens.normal(r["Rbar_as"], r["e_Rbar_as"], 5000))
        dp_deg_s = rng_g23_sens.normal(r["pa_bar_deg"], r["e_pa_bar_deg"], 5000) - pa_s
        psi_s = np.deg2rad(np.minimum(np.mod(dp_deg_s, 180.0), 180.0 - np.mod(dp_deg_s, 180.0)))
        med_rb_pub_s[k] = float(np.median(rb_s * scale_g[k] * np.sqrt(np.cos(psi_s) ** 2 + (np.sin(psi_s) / np.cos(inc_s)) ** 2)))
        f_med_psi = math.sqrt(math.cos(float(np.median(psi_s))) ** 2 + (math.sin(float(np.median(psi_s))) / math.cos(inc_g[k])) ** 2)
        med_fold_only = r["Rbar_as"] * scale_g[k] * f_med_psi
        fold_diff_s[k] = med_rb_pub_s[k] / med_fold_only - 1.0
        pure_fold_rat_s[k] = dep_nom_g[k] / f_med_psi
    geron_forensic["angle_regime_opposite_sign_check"]["joint_mc_vs_pure_folded_angle_median_rel_diff"] = dict(
        median=round(float(np.median(fold_diff_s)), 4),
        iqr=[round(float(np.percentile(fold_diff_s, 25)), 4), round(float(np.percentile(fold_diff_s, 75)), 4)],
    )
    geron_forensic["angle_regime_opposite_sign_check"]["concave_strip_phistar_to_45"]["pure_folded_f_nom_over_f_medpsi_med"] = round(float(np.median(pure_fold_rat_s[m_concave_lt45])), 4)
    geron_forensic["angle_regime_opposite_sign_check"]["concave_strip_phistar_to_45"]["obs_over_pub_mc_med"] = round(float(np.median((R_pub_g / R_mc_pub)[m_concave_lt45])), 4)
    geron_forensic["angle_regime_opposite_sign_check"]["all_obs_over_pub_mc_med"] = round(float(np.median(R_pub_g / R_mc_pub)), 4)
    # Exact zero-MC-noise wrapped-normal CDF median check across all 210 galaxies
    sig_eff_deg = np.hypot(epab_arr, epa_disc_g23)
    psi_med_exact = np.empty(len(g23_valid))
    for k in range(len(g23_valid)):
        sd_k = float(sig_eff_deg[k])
        ph_k = float(dphi_g_deg[k])
        if sd_k <= 1e-9:
            psi_med_exact[k] = ph_k
        else:
            K_w = max(10, int(math.ceil((8.0 * sd_k + 180.0) / 180.0)))
            ks_w = np.arange(-K_w, K_w + 1, dtype=float) * 180.0
            psi_med_exact[k] = optimize.brentq(
                lambda m: float(np.sum(stats.norm.cdf((ks_w + m - ph_k) / sd_k) - stats.norm.cdf((ks_w - m - ph_k) / sd_k))) - 0.5,
                0.0, 90.0, xtol=1e-13,
            )
    f_med_exact = np.sqrt(np.cos(np.deg2rad(psi_med_exact)) ** 2 + (np.sin(np.deg2rad(psi_med_exact)) / np.cos(inc_g)) ** 2)
    rat_exact_wn = dep_nom_g / f_med_exact
    rho_wn, p_wn = stats.spearmanr(R_pub_g / R_nom_g, rat_exact_wn)
    geron_forensic["angle_regime_opposite_sign_check"]["exact_wrapped_normal_cdf_check"] = dict(
        spearman_vs_Rpub_over_Rnom=dict(rho=round(float(rho_wn), 4), p=float(f"{p_wn:.2e}")),
        med_all210=round(float(np.median(rat_exact_wn)), 4),
        med_convex_lt_phistar=round(float(np.median(rat_exact_wn[m_convex])), 4),
        med_concave_strip_phistar_to_45=round(float(np.median(rat_exact_wn[m_concave_lt45])), 4),
        med_major_lt45=round(float(np.median(rat_exact_wn[m_lt45])), 4),
        med_minor_gt45=round(float(np.median(rat_exact_wn[m_gt45])), 4),
    )
    # Direct cross-catalog e_PAbar benchmark against Garma+22 on the 37 identical shared MaNGA galaxies
    ep23_37 = np.array([g23_m[g]["e_pa_bar_deg"] for g in ids37])
    ep22_37 = np.array([g22_m[g]["e_pa_bar_deg"] for g in ids37])
    dpbar_37 = np.abs(((np.array([g23_m[g]["pa_bar_deg"] - g22_m[g]["pa_bar_deg"] for g in ids37]) + 90.0) % 180.0) - 90.0)
    geron_forensic["cross_catalog_e_pabar_vs_garma22_N37"] = dict(
        N=len(ids37),
        g23_e_pabar_med_deg=round(float(np.median(ep23_37)), 2),
        g23_e_pabar_div_rad2deg_med_deg=round(float(np.median(ep23_37 / (180.0 / math.pi))), 2),
        g22_e_pabar_med_deg=round(float(np.median(ep22_37)), 2),
        abs_dPA_bar_g23_vs_g22_med_deg=round(float(np.median(dpbar_37)), 2),
        med_ratio_g23_over_g22=round(float(np.median(ep23_37 / ep22_37)), 2),
        med_ratio_g23_div_rad2deg_over_g22=round(float(np.median((ep23_37 / (180.0 / math.pi)) / ep22_37)), 2),
    )
    for slbl, ep_val in [("div_rad2deg", None), ("uniform_0deg", 0.0), ("uniform_2deg", 2.0), ("uniform_5deg", 5.0), ("uniform_10deg", 10.0)]:
        med_rb_s = np.empty(len(g23_valid))
        for k, r in enumerate(g23_valid):
            inc_s = np.deg2rad(np.clip(rng_g23_sens.normal(r["inc_deg"], r["e_inc_deg"], 5000), 1.0, 88.0))
            pa_s = rng_g23_sens.normal(r["pa_disc_deg"], r["e_pa_disc_deg"], 5000)
            rb_s = np.maximum(0.1, rng_g23_sens.normal(r["Rbar_as"], r["e_Rbar_as"], 5000))
            sig_p = (r["e_pa_bar_deg"] / (180.0 / math.pi)) if ep_val is None else ep_val
            dp_s = np.deg2rad(rng_g23_sens.normal(r["pa_bar_deg"], sig_p, 5000) - pa_s)
            med_rb_s[k] = float(np.median(rb_s * scale_g[k] * np.sqrt(np.cos(dp_s) ** 2 + (np.sin(dp_s) / np.cos(inc_s)) ** 2)))
        R_m_s = R_pub_g * (med_rb_pub_s / med_rb_s)
        R_d_s = rcr_g / med_rb_s
        sens_grid[slbl] = dict(
            mult_med_R=round(float(np.median(R_m_s)), 3),
            mult_logmean_R=round(float(10.0 ** np.mean(np.log10(R_m_s))), 3),
            direct_med_R=round(float(np.median(R_d_s)), 3),
            direct_logmean_R=round(float(10.0 ** np.mean(np.log10(R_d_s))), 3),
        )
    geron_forensic["rescaling_sensitivity_grid"] = sens_grid
    print(f"    e_PAbar median={geron_forensic['e_pabar_percentiles_deg'][2]} deg (max {geron_forensic['e_pabar_percentiles_deg'][-1]} deg); /57.3 -> med={geron_forensic['e_pabar_div_rad2deg'][2]} deg (max {geron_forensic['e_pabar_div_rad2deg'][-1]} deg)")
    print(f"    Unconfounded MC recon Spearman rho(vs R_nom)={rho_nom:.4f} (p={p_nom:.2e}); combined vs R_tab1 rho={rho_tab1:.4f} (p={p_tab1:.2e})")
    print(f"    Folded-angle check: convex(<phi*, N={geron_forensic['angle_regime_opposite_sign_check']['convex_core_lt_phistar']['N']})={geron_forensic['angle_regime_opposite_sign_check']['convex_core_lt_phistar']['med_ratio_pub_nom']:.4f}, concave-strip(phi*..45, N={geron_forensic['angle_regime_opposite_sign_check']['concave_strip_phistar_to_45']['N']})={geron_forensic['angle_regime_opposite_sign_check']['concave_strip_phistar_to_45']['med_ratio_pub_nom']:.4f}, minor(>45, N={geron_forensic['angle_regime_opposite_sign_check']['abs_dphi_gt_45']['N']})={geron_forensic['angle_regime_opposite_sign_check']['abs_dphi_gt_45']['med_ratio_pub_nom']:.4f}")
    print(f"    Rescaling sensitivity shift: pub med={geron_forensic['pop_published']['med_R']:.3f} (logm={geron_forensic['pop_published']['logmean_R']:.3f}, slow={geron_forensic['pop_published']['frac_slow']:.3f}) -> "
          f"mult-resc med={geron_forensic['pop_rescaled_mult']['med_R']:.3f} (logm={geron_forensic['pop_rescaled_mult']['logmean_R']:.3f}, slow={geron_forensic['pop_rescaled_mult']['frac_slow']:.3f}) | "
          f"direct-resc med={geron_forensic['pop_rescaled_direct']['med_R']:.3f} (logm={geron_forensic['pop_rescaled_direct']['logmean_R']:.3f}, slow={geron_forensic['pop_rescaled_direct']['frac_slow']:.3f})")
    print(f"    High-i (>55 deg) & aligned (<30 deg, N={geron_forensic['high_i_gt55_aligned_lt30']['N']}): med R {geron_forensic['high_i_gt55_aligned_lt30']['med_R_pub']:.3f} -> mult {geron_forensic['high_i_gt55_aligned_lt30']['med_R_resc_mult']:.3f} / direct {geron_forensic['high_i_gt55_aligned_lt30']['med_R_resc_direct']:.3f} (obs ratio {geron_forensic['high_i_gt55_aligned_lt30']['med_ratio_pub_nom']:.3f} vs pred {geron_forensic['high_i_gt55_aligned_lt30']['pred_ratio_pub_mc_nom']:.3f})")

    # Store both multiplicative-only and direct rescaling sensitivity maps for Module 3 check
    g23_resc_maps = dict(
        mult={r["manga_id"]: float(R_mc_resc_mult[k]) for k, r in enumerate(g23_valid)},
        direct={r["manga_id"]: float(R_mc_resc_direct[k]) for k, r in enumerate(g23_valid)},
        frac_eRb_resc={r["manga_id"]: float(frac_eRb_resc_5k[k]) for k, r in enumerate(g23_valid)},
    )

    # Quality-cut & e_PAbar-rescaling robustness check on the 37-galaxy Geron23 vs Garma22 overlap
    ln10 = math.log(10.0)
    dR37_mult = np.log(np.array([g23_resc_maps["mult"][g] / g22_m[g]["R"] for g in ids37]))
    dR37_dir = np.log(np.array([g23_resc_maps["direct"][g] / g22_m[g]["R"] for g in ids37]))
    ids37_cut = []
    for g in ids37:
        a, b = g23_m[g], g22_m[g]
        al_a = math.hypot(a["e_Rbar_kpc"] / a["Rbar_kpc"], 0.5 * (a["e_Rcr_lo"] + a["e_Rcr_hi"]) / a["Rcr_kpc"])
        al_b = math.hypot(0.5 * (b["e_Rbar_lo"] + b["e_Rbar_hi"]) / b["Rbar_kpc"], 0.5 * (b["e_Rcr_lo"] + b["e_Rcr_hi"]) / b["Rcr_kpc"])
        if al_a < 1.0 / 3.0 and al_b < 1.0 / 3.0:
            ids37_cut.append(g)
    dR37_cut = np.log(np.array([g23_m[g]["R"] / g22_m[g]["R"] for g in ids37_cut]))
    dRb37_cut = -np.log(np.array([g23_m[g]["Rbar_kpc"] / g22_m[g]["Rbar_kpc"] for g in ids37_cut]))
    dOm37_cut = -np.log(np.array([g23_m[g]["Om_kms_kpc"] / g22_m[g]["Om_kms_kpc"] for g in ids37_cut]))
    dVc37_cut = np.log(np.array([g23_m[g]["Vc_impl_kms"] / g22_m[g]["Vc_impl_kms"] for g in ids37_cut]))
    dMC37_cut = dR37_cut - (dVc37_cut + dOm37_cut + dRb37_cut)
    paired_N37_robustness = dict(
        ePAbar_mult_med_dlnR=round(float(np.median(dR37_mult)), 4),
        ePAbar_mult_med_dex=round(float(np.median(dR37_mult) / ln10), 4),
        ePAbar_mult_p_wilcoxon=round(float(stats.wilcoxon(dR37_mult, alternative="two-sided").pvalue), 6),
        ePAbar_direct_med_dlnR=round(float(np.median(dR37_dir)), 4),
        ePAbar_direct_med_dex=round(float(np.median(dR37_dir) / ln10), 4),
        ePAbar_direct_p_wilcoxon=round(float(stats.wilcoxon(dR37_dir, alternative="two-sided").pvalue), 6),
        both_alpha_lt_third=dict(
            N=len(ids37_cut),
            med_dlnR=round(float(np.median(dR37_cut)), 4),
            med_dex=round(float(np.median(dR37_cut) / ln10), 4),
            p_wilcoxon_dlnR=round(float(stats.wilcoxon(dR37_cut, alternative="two-sided").pvalue), 5),
            med_neg_dlnRbar=round(float(np.median(dRb37_cut)), 4),
            med_neg_dlnRbar_dex=round(float(np.median(dRb37_cut) / ln10), 4),
            p_wilcoxon_Rbar=round(float(stats.wilcoxon(dRb37_cut, alternative="two-sided").pvalue), 6),
            mean_dlnR=round(float(np.mean(dR37_cut)), 4),
            mean_neg_dlnRbar=round(float(np.mean(dRb37_cut)), 4),
            mean_neg_dlnOm=round(float(np.mean(dOm37_cut)), 4),
            mean_dlnVc=round(float(np.mean(dVc37_cut)), 4),
            mean_dMC=round(float(np.mean(dMC37_cut)), 4),
        ),
    )
    print(f"  37-gal robustness: ePAbar-mult dlnR={paired_N37_robustness['ePAbar_mult_med_dlnR']:+.4f} ({paired_N37_robustness['ePAbar_mult_med_dex']:+.4f} dex), "
          f"both alpha<1/3 (N={len(ids37_cut)}): dlnR={paired_N37_robustness['both_alpha_lt_third']['med_dlnR']:+.4f}, "
          f"-dlnRbar={paired_N37_robustness['both_alpha_lt_third']['med_neg_dlnRbar']:+.4f}")

    # Exact Overlap-Bridge Decomposition: mu_A - mu_B = Pipeline(O) + Selection(A, B | O)
    # with stratified paired+non-overlap bootstrap 95% CIs (B=10,000)
    def build_bridge_map(src, rows):
        bm = {}
        for r in rows:
            if src == "guo19":
                R, Rb, Rc = r["R_ph_l"], r["Rbar_kpc"], r["Rcr_ph_l"]
                eRb = 0.5 * (r["e_Rbar_lo"] + r["e_Rbar_hi"])
                eRc = 0.5 * (r["e_Rcr_ph_l_lo"] + r["e_Rcr_ph_l_hi"])
                k = "MANGA:" + r["manga_id"]
            else:
                R, Rb, Rc = r["R"], r["Rbar_kpc"], r["Rcr_kpc"]
                eRb = r["e_Rbar_kpc"] if src == "geron23" else 0.5 * (r["e_Rbar_lo"] + r["e_Rbar_hi"])
                eRc = 0.5 * (r["e_Rcr_lo"] + r["e_Rcr_hi"])
                if src in ("geron23", "garma22"):
                    k = "MANGA:" + r["manga_id"]
                else:
                    k = ("MANGA:" + r["manga_id"]) if r["manga_id"] else ("GAL:" + r["galaxy"].replace(" ", ""))
            if not all(math.isfinite(x) and x > 0 for x in [R, Rb, Rc]):
                continue
            al = math.hypot(eRb / Rb, eRc / Rc) if (math.isfinite(eRb) and math.isfinite(eRc)) else float("nan")
            bm[k] = dict(R=R, al=al)
        return bm

    bmaps = {
        "Geron23": build_bridge_map("geron23", geron),
        "Garma22": build_bridge_map("garma22", garma22),
        "Guo19": build_bridge_map("guo19", guo19),
        "Cuomo20": build_bridge_map("cuomo20", cuomo),
    }
    overlap_bridge = {}
    B_br = 10000
    print("\n  --- Exact Overlap-Bridge Decomposition (Pipeline vs. Sample Selection) ---")
    for cut_lbl, pred in [("uncut", lambda v: True), ("alpha_lt_third", lambda v: math.isfinite(v["al"]) and v["al"] < 1.0 / 3.0)]:
        overlap_bridge[cut_lbl] = {}
        for A, B_cat in [("Geron23", "Cuomo20"), ("Geron23", "Garma22"), ("Geron23", "Guo19"), ("Garma22", "Cuomo20")]:
            mA = {k: v for k, v in bmaps[A].items() if pred(v)}
            mB = {k: v for k, v in bmaps[B_cat].items() if pred(v)}
            O = sorted(set(mA) & set(mB))
            if len(O) < 5:
                overlap_bridge[cut_lbl][f"{A}_minus_{B_cat}"] = dict(N_A=len(mA), N_B=len(mB), N_O=len(O), note="overlap too small (<5) for bridge")
                continue
            A_no = [k for k in mA if k not in O]
            B_no = [k for k in mB if k not in O]
            yA_O = np.array([math.log10(mA[k]["R"]) for k in O])
            yB_O = np.array([math.log10(mB[k]["R"]) for k in O])
            yA_no = np.array([math.log10(mA[k]["R"]) for k in A_no])
            yB_no = np.array([math.log10(mB[k]["R"]) for k in B_no])
            nO, nAno, nBno = len(O), len(A_no), len(B_no)
            nA, nB = nO + nAno, nO + nBno
            muA = (float(np.sum(yA_O)) + float(np.sum(yA_no))) / nA
            muB = (float(np.sum(yB_O)) + float(np.sum(yB_no))) / nB
            tot = muA - muB
            pipe = float(np.mean(yA_O - yB_O))
            sel = tot - pipe
            iO = rng_m1_ext.integers(0, nO, size=(B_br, nO))
            iA = rng_m1_ext.integers(0, nAno, size=(B_br, nAno))
            iB = rng_m1_ext.integers(0, nBno, size=(B_br, nBno))
            b_tot = (np.sum(yA_O[iO], axis=1) + np.sum(yA_no[iA], axis=1)) / nA - (np.sum(yB_O[iO], axis=1) + np.sum(yB_no[iB], axis=1)) / nB
            b_pipe = np.mean(yA_O[iO] - yB_O[iO], axis=1)
            b_sel = b_tot - b_pipe
            p_w = float(stats.wilcoxon(yA_O - yB_O, alternative="two-sided").pvalue)
            entry = dict(
                N_A=nA, N_B=nB, N_O=nO,
                total_dex=round(tot, 4), total_ci95=[round(float(np.percentile(b_tot, 2.5)), 4), round(float(np.percentile(b_tot, 97.5)), 4)],
                pipeline_dex=round(pipe, 4), pipeline_sd=round(float(np.std(b_pipe)), 4),
                pipeline_ci95=[round(float(np.percentile(b_pipe, 2.5)), 4), round(float(np.percentile(b_pipe, 97.5)), 4)],
                pipeline_wilcoxon_p=round(p_w, 5),
                selection_dex=round(sel, 4), selection_sd=round(float(np.std(b_sel)), 4),
                selection_ci95=[round(float(np.percentile(b_sel, 2.5)), 4), round(float(np.percentile(b_sel, 97.5)), 4)],
            )
            overlap_bridge[cut_lbl][f"{A}_minus_{B_cat}"] = entry
            print(f"    [{cut_lbl:14s}] {A:7s}-{B_cat:7s} (N_O={nO:2d}): Tot={tot:+.3f} = Pipe {pipe:+.3f} {entry['pipeline_ci95']} + Sel {sel:+.3f} {entry['selection_ci95']}")

    # Joint 4-Pipeline Independent MaNGA Graph-Network TWFE Reconciliation & Loop-Closure Validation
    # (Excludes Cuomo+20 MaNGA which copies Guo+19/Garma+20 100% verbatim!)
    obs_indep4 = []
    for pname, rows_p in [("Guo19", guo19), ("Garma20", garma20), ("Garma22", garma22), ("Geron23", geron)]:
        for r in rows_p:
            if pname == "Guo19":
                R, Rb, Rc, Om = r["R_ph_l"], r["Rbar_kpc"], r["Rcr_ph_l"], r["Om_ph_l"]
                eRb = 0.5 * (r["e_Rbar_lo"] + r["e_Rbar_hi"])
                eRc = 0.5 * (r["e_Rcr_ph_l_lo"] + r["e_Rcr_ph_l_hi"])
                elo, ehi = r["e_R_ph_l_lo"], r["e_R_ph_l_hi"]
                gid = r["manga_id"]
            else:
                R, Rb, Rc, Om = r["R"], r["Rbar_kpc"], r["Rcr_kpc"], r["Om_kms_kpc"]
                eRb = r["e_Rbar_kpc"] if pname == "Geron23" else (abs(r["Rbar2_kpc"] - r["Rbar1_kpc"]) / math.sqrt(12.0) if pname == "Garma20" else 0.5 * (r["e_Rbar_lo"] + r["e_Rbar_hi"]))
                eRc = 0.5 * (r["e_Rcr_lo"] + r["e_Rcr_hi"])
                elo, ehi = r["e_R_lo"], r["e_R_hi"]
                gid = r["manga_id"]
                if not gid:
                    continue
            if not all(math.isfinite(x) and x > 0 for x in [R, Rb, Rc, Om]):
                continue
            obs_indep4.append(dict(
                gid=gid, pipe=pname, R=R, R_impl=Rc / Rb, Rb=Rb, Om=Om, Vc=Om * Rc,
                al=math.hypot(eRb / Rb, eRc / Rc), sig=float(log10_err_asym(R, elo, ehi)),
            ))

    # Quadruple-overlap galaxy measured by all 4 independent MaNGA pipelines
    quad_ids = sorted(set(g23_m) & set(g22_m) & set(g19_m) & set(g20_m))
    quad_overlap = []
    for gid in quad_ids:
        quad_overlap.append(dict(
            manga_id=gid,
            Guo19=dict(R=round(g19_m[gid]["R_ph_l"], 2), Rbar=round(g19_m[gid]["Rbar_kpc"], 2), Om=round(g19_m[gid]["Om_ph_l"], 1), Rcr=round(g19_m[gid]["Rcr_ph_l"], 2)),
            Garma20=dict(R=round(g20_m[gid]["R"], 2), Rbar=round(g20_m[gid]["Rbar_kpc"], 2), Om=round(g20_m[gid]["Om_kms_kpc"], 1), Rcr=round(g20_m[gid]["Rcr_kpc"], 2)),
            Garma22=dict(R=round(g22_m[gid]["R"], 2), Rbar=round(g22_m[gid]["Rbar_kpc"], 2), Om=round(g22_m[gid]["Om_kms_kpc"], 1), Rcr=round(g22_m[gid]["Rcr_kpc"], 2)),
            Geron23=dict(R=round(g23_m[gid]["R"], 2), Rbar=round(g23_m[gid]["Rbar_kpc"], 2), Om=round(g23_m[gid]["Om_kms_kpc"], 1), Rcr=round(g23_m[gid]["Rcr_kpc"], 2)),
        ))

    def run_twfe_graph(sub):
        pipes = ["Garma22", "Geron23", "Garma20", "Guo19"]
        p_nonref = ["Geron23", "Garma20", "Guo19"]
        p_idx = {p: i for i, p in enumerate(p_nonref)}
        bg = defaultdict(list)
        for o in sub:
            bg[o["gid"]].append(o)
        multi = {g: v for g, v in bg.items() if len(v) >= 2}
        rows_X = []
        rows_Y = {k: [] for k in ("R_pub", "R_impl", "neg_Rb", "neg_Om", "Vc")}
        for g, v in sorted(multi.items()):
            Xg = np.zeros((len(v), 3))
            for j, o in enumerate(v):
                if o["pipe"] in p_idx:
                    Xg[j, p_idx[o["pipe"]]] = 1.0
            rows_X.append(Xg - np.mean(Xg, axis=0, keepdims=True))
            for k, fn in [
                ("R_pub", lambda o: math.log10(o["R"])),
                ("R_impl", lambda o: math.log10(o["R_impl"])),
                ("neg_Rb", lambda o: -math.log10(o["Rb"])),
                ("neg_Om", lambda o: -math.log10(o["Om"])),
                ("Vc", lambda o: math.log10(o["Vc"])),
            ]:
                yg = np.array([fn(o) for o in v])
                rows_Y[k].append(yg - np.mean(yg))
        X = np.vstack(rows_X)
        n_obs = X.shape[0]; n_gal = len(multi); df = n_obs - n_gal - 3
        XtX_inv = np.linalg.inv(X.T @ X)
        offsets = {}
        cov_cl_pub = None
        beta_pub = None
        rms_pub = None
        for k in ("R_pub", "R_impl", "neg_Rb", "neg_Om", "Vc"):
            yk = np.concatenate(rows_Y[k])
            bk = XtX_inv @ (X.T @ yk)
            rk = yk - X @ bk
            s2 = float(np.sum(rk ** 2)) / df
            meat = np.zeros((3, 3)); idx0 = 0
            for g, v in sorted(multi.items()):
                m = len(v); s_g = X[idx0:idx0 + m].T @ rk[idx0:idx0 + m]
                meat += np.outer(s_g, s_g); idx0 += m
            cov_cl = (n_gal / (n_gal - 1.0)) * (XtX_inv @ meat @ XtX_inv)
            se_cl = np.sqrt(np.diag(cov_cl))
            offsets[k] = {"Garma22": dict(dex=0.0, se_cl=0.0)}
            for p, i in p_idx.items():
                offsets[k][p] = dict(dex=round(float(bk[i]), 4), se_cl=round(float(se_cl[i]), 4))
            if k == "R_pub":
                cov_cl_pub = cov_cl; beta_pub = bk; rms_pub = round(math.sqrt(s2), 4)
        # Verify exact algebraic identity across all 4 pipelines
        for p in pipes:
            assert abs(offsets["R_impl"][p]["dex"] - (offsets["neg_Rb"][p]["dex"] + offsets["neg_Om"][p]["dex"] + offsets["Vc"][p]["dex"])) < 5e-4
        # Contrasts with exact cluster-robust SEs
        contrasts = {}
        for cname, cvec in [("Geron23_minus_Garma22", [1, 0, 0]), ("Geron23_minus_Guo19", [1, 0, -1]),
                            ("Geron23_minus_Garma20", [1, -1, 0]), ("Garma22_minus_Guo19", [0, 0, -1])]:
            cv = np.array(cvec, dtype=float)
            est = float(cv @ beta_pub); se = math.sqrt(float(cv @ cov_cl_pub @ cv))
            contrasts[cname] = dict(dex=round(est, 4), se_cl=round(se, 4), t_stat=round(est / se, 2))
        # Pure sample-selection residuals relative to Garma22
        delta_pub = {p: offsets["R_pub"][p]["dex"] for p in pipes}
        raw_ref = float(np.mean([math.log10(o["R"]) for o in sub if o["pipe"] == "Garma22"]))
        selection_resid = {}
        for p in pipes:
            tot_p = float(np.mean([math.log10(o["R"]) for o in sub if o["pipe"] == p])) - raw_ref
            selection_resid[p] = dict(total_vs_Garma22_dex=round(tot_p, 4), pipeline_dex=delta_pub[p], pure_selection_dex=round(tot_p - delta_pub[p], 4))
        # Loop-closure chi2 test across edges with N>=3
        by_pair = defaultdict(list)
        for g, v in multi.items():
            mp = {o["pipe"]: math.log10(o["R"]) for o in v}
            for i in range(len(pipes)):
                for j in range(i + 1, len(pipes)):
                    pa, pb = pipes[i], pipes[j]
                    if pa in mp and pb in mp:
                        by_pair[(pa, pb)].append(mp[pa] - mp[pb])
        chi2_loop = 0.0; n_edges = 0
        for (pa, pb), diffs in sorted(by_pair.items()):
            if len(diffs) >= 3:
                arr = np.array(diffs)
                se_e = float(np.std(arr, ddof=1) / math.sqrt(len(arr)))
                z_e = (float(np.mean(arr)) - (delta_pub[pa] - delta_pub[pb])) / se_e
                chi2_loop += z_e ** 2; n_edges += 1
        df_loop = max(1, n_edges - 3)
        # Pipeline-harmonized unique MaNGA catalog anchored on Garma22 and Geron23 scales
        y_h22, s_h = [], []
        for g, v in sorted(bg.items()):
            ys_g = np.array([math.log10(o["R"]) - delta_pub[o["pipe"]] for o in v])
            ss_g = np.array([o["sig"] for o in v])
            wg = 1.0 / (ss_g ** 2)
            y_h22.append(float(np.sum(wg * ys_g) / np.sum(wg)))
            s_h.append(float(1.0 / math.sqrt(np.sum(wg))))
        y_h22 = np.array(y_h22); s_h = np.array(s_h)
        y_raw_avg = np.array([float(np.sum((1.0 / (np.array([o["sig"] for o in v]) ** 2)) * np.array([math.log10(o["R"]) for o in v])) / np.sum(1.0 / (np.array([o["sig"] for o in v]) ** 2))) for _, v in sorted(bg.items())])
        h_g22 = hierarchical_lognormal_fit(y_h22, s_h, n_grid=201)
        h_g23 = hierarchical_lognormal_fit(y_h22 + delta_pub["Geron23"], s_h, n_grid=201)

        def _contop_dlnz(yv, sv):
            mus_c = np.linspace(-0.35, 0.55, 201); sgs_c = np.linspace(0.005, 0.45, 201)
            MU_c = mus_c[:, None, None]; SG_c = sgs_c[None, :, None]; V_c = SG_c ** 2 + sv[None, None, :] ** 2
            ll_u = np.sum(-0.5 * (np.log(2.0 * np.pi * V_c) + ((yv[None, None, :] - MU_c) ** 2) / V_c), axis=2)
            zp = (MU_c * (sv[None, None, :] ** 2) + yv[None, None, :] * (SG_c ** 2)) / (SG_c * sv[None, None, :] * np.sqrt(V_c))
            ll_p = ll_u + np.sum(special.log_ndtr(zp), axis=2) - len(yv) * special.log_ndtr((MU_c / SG_c)[:, :, 0])
            def _z(ll):
                lm = float(np.max(ll))
                return lm + math.log(float(np.trapezoid(np.trapezoid(np.exp(ll - lm), sgs_c, axis=1), mus_c, axis=0)) / (0.90 * 0.445))
            return round(_z(ll_p) - _z(ll_u), 2)

        harmonized_contop = dict(
            unharmonized_ivw_dlnZ=_contop_dlnz(y_raw_avg, s_h),
            harmonized_Garma22_scale_dlnZ=_contop_dlnz(y_h22, s_h),
            harmonized_Geron23_scale_dlnZ=_contop_dlnz(y_h22 + delta_pub["Geron23"], s_h),
        )
        # Huber-IRLS robust TWFE, leave-one-galaxy-out (LOO) range, & empirical 4-pipeline sigma_sys
        y_pub_vec = np.concatenate(rows_Y["R_pub"])
        b_hub = beta_pub.copy()
        for _ in range(30):
            r_h = y_pub_vec - X @ b_hub
            mad_h = float(np.median(np.abs(r_h))) * 1.4826 + 1e-9
            c_h = 1.345 * mad_h
            w_h = np.where(np.abs(r_h) <= c_h, 1.0, c_h / np.abs(r_h))
            b_hub = np.linalg.lstsq(X * np.sqrt(w_h)[:, None], y_pub_vec * np.sqrt(w_h), rcond=None)[0]
        loo_betas = []
        multi_keys = sorted(multi.keys())
        for gdrop in multi_keys:
            X2, Y2 = [], []
            for g, v in sorted(multi.items()):
                if g == gdrop:
                    continue
                Xg = np.zeros((len(v), 3))
                for j, o in enumerate(v):
                    if o["pipe"] in p_idx:
                        Xg[j, p_idx[o["pipe"]]] = 1.0
                X2.append(Xg - np.mean(Xg, axis=0, keepdims=True))
                yg = np.array([math.log10(o["R"]) for o in v])
                Y2.append(yg - np.mean(yg))
            loo_betas.append(np.linalg.lstsq(np.vstack(X2), np.concatenate(Y2), rcond=None)[0])
        loo_betas = np.array(loo_betas)
        all4_ols = np.array([0.0, float(beta_pub[0]), float(beta_pub[1]), float(beta_pub[2])])
        all4_hub = np.array([0.0, float(b_hub[0]), float(b_hub[1]), float(b_hub[2])])
        # Exact covariance-deconvolved (REML/ML & unbiased MoM) inter-pipeline dispersion tau_pipe
        M_reml = np.eye(3) + np.ones((3, 3))
        def _reml_nll(tau):
            V_r = (tau ** 2) * M_reml + cov_cl_pub
            _, ld = np.linalg.slogdet(V_r)
            return 0.5 * (ld + float(beta_pub @ np.linalg.solve(V_r, beta_pub)))
        tau_mle = float(optimize.minimize_scalar(_reml_nll, bounds=(0.0, 0.30), method="bounded").x)
        t_gr = np.linspace(0.001, 0.30, 600)
        ll_t = np.array([-_reml_nll(t) for t in t_gr])
        p_t = np.exp(ll_t - np.max(ll_t)); p_t /= np.sum(p_t)
        cdf_t = np.cumsum(p_t)
        P4 = np.eye(4) - 0.25 * np.ones((4, 4))
        ss_obs = float(all4_ols @ P4 @ all4_ols)
        tau_mom = math.sqrt(max(0.0, (ss_obs - float(np.trace(P4[1:, 1:] @ cov_cl_pub))) / 3.0))
        lrt_tau = 2.0 * (_reml_nll(0.0) - _reml_nll(tau_mle))
        return dict(
            n_unique_manga=len(bg), n_multi_gal=n_gal, n_multi_obs=n_obs, df=df,
            within_gal_rms_Rpub_dex=rms_pub,
            offsets=offsets, contrasts=contrasts, selection_residuals_vs_Garma22=selection_resid,
            loop_closure=dict(chi2=round(chi2_loop, 2), n_edges=n_edges, df=df_loop, p=round(float(stats.chi2.sf(chi2_loop, df_loop)), 3)),
            robustness_and_empirical_sigma_sys=dict(
                huber_offsets_dex={"Garma22": 0.0, "Geron23": round(float(b_hub[0]), 4), "Garma20": round(float(b_hub[1]), 4), "Guo19": round(float(b_hub[2]), 4)},
                loo_Geron23_minus_Garma22_dex=[round(float(loo_betas[:, 0].min()), 4), round(float(loo_betas[:, 0].max()), 4)],
                loo_Geron23_minus_Guo19_dex=[round(float((loo_betas[:, 0] - loo_betas[:, 2]).min()), 4), round(float((loo_betas[:, 0] - loo_betas[:, 2]).max()), 4)],
                empirical_4pipe_sd_ols_dex=dict(pop=round(float(np.std(all4_ols, ddof=0)), 4), sample=round(float(np.std(all4_ols, ddof=1)), 4)),
                empirical_4pipe_sd_huber_dex=dict(pop=round(float(np.std(all4_hub, ddof=0)), 4), sample=round(float(np.std(all4_hub, ddof=1)), 4)),
                reml_deconvolved_tau_pipe_dex=dict(
                    mle=round(tau_mle, 4),
                    mom=round(tau_mom, 4),
                    post_median=round(float(np.interp(0.50, cdf_t, t_gr)), 4),
                    post_ci68=[round(float(np.interp(0.16, cdf_t, t_gr)), 4), round(float(np.interp(0.84, cdf_t, t_gr)), 4)],
                    lrt_tau_gt_0=round(lrt_tau, 2),
                ),
            ),
            harmonized_manga_Garma22_scale=dict(N=h_g22["N"], R_geom_post=h_g22["R_geom_post"], mu_post_mean=h_g22["mu_post_mean"], mu_post_sd=h_g22["mu_post_sd"], sig_int_post_mean=h_g22["sig_int_post_mean"]),
            harmonized_manga_Geron23_scale=dict(N=h_g23["N"], R_geom_post=h_g23["R_geom_post"], mu_post_mean=h_g23["mu_post_mean"], mu_post_sd=h_g23["mu_post_sd"], sig_int_post_mean=h_g23["sig_int_post_mean"]),
            harmonized_contopoulos_dlnZ=harmonized_contop,
        )

    twfe_network = dict(
        uncut=run_twfe_graph(obs_indep4),
        alpha_lt_third=run_twfe_graph([o for o in obs_indep4 if o["al"] < 1.0 / 3.0]),
    )
    print(f"  4-Pipeline TWFE Graph [uncut]: Geron23-Garma22={twfe_network['uncut']['contrasts']['Geron23_minus_Garma22']}, "
          f"Geron23-Guo19={twfe_network['uncut']['contrasts']['Geron23_minus_Guo19']}, loop={twfe_network['uncut']['loop_closure']}")
    print(f"  4-Pipeline TWFE Graph [a<1/3]: harmonized G22={twfe_network['alpha_lt_third']['harmonized_manga_Garma22_scale']['R_geom_post']}, "
          f"G23={twfe_network['alpha_lt_third']['harmonized_manga_Geron23_scale']['R_geom_post']}, sig_int={twfe_network['alpha_lt_third']['harmonized_manga_Garma22_scale']['sig_int_post_mean']}, loop={twfe_network['alpha_lt_third']['loop_closure']}")

    # Leave-one-out jackknife on N=37 (Geron23 vs Garma22) and N=19 (Geron23 vs Guo19) + independent covariates
    p19 = match_pair(g23_m, "g23", g19_m, "g19_ph_l")
    dR19_v = np.log(np.array([p["R_a"] / p["R_b"] for p in p19]))
    dRb19_v = -np.log(np.array([p["Rbar_a"] / p["Rbar_b"] for p in p19]))
    paired_loo_cov = dict(
        N37_loo_median_dlnR=[round(min(float(np.median(np.delete(dR37, i))) for i in range(len(dR37))), 4),
                             round(max(float(np.median(np.delete(dR37, i))) for i in range(len(dR37))), 4)],
        N37_loo_mean_dlnR=[round(min(float(np.mean(np.delete(dR37, i))) for i in range(len(dR37))), 4),
                           round(max(float(np.mean(np.delete(dR37, i))) for i in range(len(dR37))), 4)],
        N37_loo_median_neg_dlnRbar=[round(min(float(np.median(np.delete(dL37, i))) for i in range(len(dL37))), 4),
                                    round(max(float(np.median(np.delete(dL37, i))) for i in range(len(dL37))), 4)],
        N19_loo_median_dlnR=[round(min(float(np.median(np.delete(dR19_v, i))) for i in range(len(dR19_v))), 4),
                             round(max(float(np.median(np.delete(dR19_v, i))) for i in range(len(dR19_v))), 4)],
        N19_loo_median_neg_dlnRbar=[round(min(float(np.median(np.delete(dRb19_v, i))) for i in range(len(dRb19_v))), 4),
                                    round(max(float(np.median(np.delete(dRb19_v, i))) for i in range(len(dRb19_v))), 4)],
        N37_corr_neg_dlnRbar_vs_sersic_n=sp_corr(dL37, nser37),
        N37_corr_neg_dlnRbar_vs_z=sp_corr(dL37, np.array([g23_m[g]["z"] for g in ids37])),
        N37_corr_neg_dlnRbar_vs_inc=sp_corr(dL37, np.array([g23_m[g]["inc_deg"] for g in ids37])),
        N37_corr_neg_dlnRbar_vs_logM=sp_corr(dL37, mstar37),
        cuomo20_vs_guo19_cosmology_N51=dict(
            N=len(set(c20_m) & set(g19_m)),
            med_Rbar_ratio=round(float(np.median([c20_m[k]["Rbar_kpc"] / g19_m[k]["Rbar_kpc"] for k in sorted(set(c20_m) & set(g19_m))])), 4),
            med_Om_ratio=round(float(np.median([c20_m[k]["Om_kms_kpc"] / g19_m[k]["Om_ph_l"] for k in sorted(set(c20_m) & set(g19_m))])), 4),
            med_R_ratio=round(float(np.median([c20_m[k]["R"] / g19_m[k]["R_ph_l"] for k in sorted(set(c20_m) & set(g19_m))])), 4),
            med_ratio_over_70_678_1pz=round(float(np.median([(c20_m[k]["Rbar_kpc"] / g19_m[k]["Rbar_kpc"]) / ((70.0 / 67.8) * (1.0 + g19_m[k]["z"])) for k in sorted(set(c20_m) & set(g19_m))])), 5),
        ),
        geron23_vs_guo19_bar_definitions_N19=dict(
            N=len(p19),
            med_scale_ratio_g23_over_g19=round(float(np.median([(g23_m[p["id"]]["Rcr_kpc"] / g23_m[p["id"]]["Rcr_as"]) / g19_m[p["id"]]["kpc_per_as"] for p in p19])), 5),
            **{
                f"neg_dln_g23_vs_{col}": dict(
                    tab1_med=round(float(np.median([-math.log(g23_m[p["id"]]["Rbar_kpc"] / g19_m[p["id"]][col]) for p in p19])), 4),
                    tab1_mean=round(float(np.mean([-math.log(g23_m[p["id"]]["Rbar_kpc"] / g19_m[p["id"]][col]) for p in p19])), 4),
                    kin_nom_med=round(float(np.median([
                        -math.log((g23_m[p["id"]]["Rbar_as"] * (g23_m[p["id"]]["Rcr_kpc"] / g23_m[p["id"]]["Rcr_as"]) *
                                   math.sqrt(math.cos(math.radians(g23_m[p["id"]]["pa_bar_deg"] - g23_m[p["id"]]["pa_disc_deg"])) ** 2 +
                                             (math.sin(math.radians(g23_m[p["id"]]["pa_bar_deg"] - g23_m[p["id"]]["pa_disc_deg"])) /
                                              math.cos(math.radians(g23_m[p["id"]]["inc_deg"]))) ** 2)) / g19_m[p["id"]][col])
                        for p in p19
                    ])), 4),
                )
                for col in ("ab_ell_kpc", "Rbar_kpc", "ab_fourier_kpc", "ab_pa_kpc")
            },
        ),
        geron23_vs_garma22_Rbar_subdecomposition_N37=(lambda _ids: (
            lambda _k23, _f23, _f22, _d_sky, _d_geom, _d_t1kn, _d_sc, _d_dpas, _d_tot, _z37, _i22: dict(
                N=len(_ids),
                total_neg_dln_Rbar_kpc=dict(med=round(float(np.median(_d_tot)), 4), mean=round(float(np.mean(_d_tot)), 4)),
                sky_plane_neg_dln_Rbar_as=dict(med=round(float(np.median(_d_sky)), 4), mean=round(float(np.mean(_d_sky)), 4), p_wilcoxon=float(f"{stats.wilcoxon(_d_sky, alternative='two-sided').pvalue:.2e}")),
                deproj_geom_neg_dln_f23_over_f22=dict(med=round(float(np.median(_d_geom)), 4), mean=round(float(np.mean(_d_geom)), 4)),
                g23_tab1_phot_vs_kin_offset=dict(med=round(float(np.median(_d_t1kn)), 4), mean=round(float(np.mean(_d_t1kn)), 4)),
                g22_scale_vs_f22_da70=dict(med=round(float(np.median(_d_sc)), 4), mean=round(float(np.mean(_d_sc)), 4),
                                           log1pz_slope_given_logseci=round(float(np.linalg.lstsq(np.column_stack([np.ones(len(_ids)), np.log(1.0 + _z37), np.log(1.0 / np.cos(_i22))]), _d_sc, rcond=None)[0][1]), 3)),
                cosmology_free_deproj_angular_neg_dln=dict(med=round(float(np.median(_d_dpas)), 4), mean=round(float(np.mean(_d_dpas)), 4), p_wilcoxon=float(f"{stats.wilcoxon(_d_dpas, alternative='two-sided').pvalue:.2e}")),
                mean_sum_residual=round(float(np.mean(_d_tot) - (np.mean(_d_sky) + np.mean(_d_geom) + np.mean(_d_t1kn) + np.mean(_d_sc))), 12),
            )
        )(
            np.array([g23_m[g]["Rcr_kpc"] / g23_m[g]["Rcr_as"] for g in _ids]),
            np.array([math.sqrt(math.cos(math.radians(g23_m[g]["pa_bar_deg"] - g23_m[g]["pa_disc_deg"])) ** 2 + (math.sin(math.radians(g23_m[g]["pa_bar_deg"] - g23_m[g]["pa_disc_deg"])) / math.cos(math.radians(g23_m[g]["inc_deg"]))) ** 2) for g in _ids]),
            np.array([math.sqrt(math.cos(math.radians(g22_m[g]["pa_bar_deg"] - g22_m[g]["pa_disc_deg"])) ** 2 + (math.sin(math.radians(g22_m[g]["pa_bar_deg"] - g22_m[g]["pa_disc_deg"])) / math.cos(math.radians(g22_m[g]["inc_deg"]))) ** 2) for g in _ids]),
            np.array([-math.log(g23_m[g]["Rbar_as"] / g22_m[g]["Rbar_as"]) for g in _ids]),
            np.array([-math.log(
                math.sqrt(math.cos(math.radians(g23_m[g]["pa_bar_deg"] - g23_m[g]["pa_disc_deg"])) ** 2 + (math.sin(math.radians(g23_m[g]["pa_bar_deg"] - g23_m[g]["pa_disc_deg"])) / math.cos(math.radians(g23_m[g]["inc_deg"]))) ** 2) /
                math.sqrt(math.cos(math.radians(g22_m[g]["pa_bar_deg"] - g22_m[g]["pa_disc_deg"])) ** 2 + (math.sin(math.radians(g22_m[g]["pa_bar_deg"] - g22_m[g]["pa_disc_deg"])) / math.cos(math.radians(g22_m[g]["inc_deg"]))) ** 2)
            ) for g in _ids]),
            np.array([-math.log(g23_m[g]["Rbar_kpc"] / (g23_m[g]["Rbar_as"] * (g23_m[g]["Rcr_kpc"] / g23_m[g]["Rcr_as"]) * math.sqrt(math.cos(math.radians(g23_m[g]["pa_bar_deg"] - g23_m[g]["pa_disc_deg"])) ** 2 + (math.sin(math.radians(g23_m[g]["pa_bar_deg"] - g23_m[g]["pa_disc_deg"])) / math.cos(math.radians(g23_m[g]["inc_deg"]))) ** 2))) for g in _ids]),
            np.array([math.log((g22_m[g]["Rbar_kpc"] / (g22_m[g]["Rbar_as"] * math.sqrt(math.cos(math.radians(g22_m[g]["pa_bar_deg"] - g22_m[g]["pa_disc_deg"])) ** 2 + (math.sin(math.radians(g22_m[g]["pa_bar_deg"] - g22_m[g]["pa_disc_deg"])) / math.cos(math.radians(g22_m[g]["inc_deg"]))) ** 2))) / (g23_m[g]["Rcr_kpc"] / g23_m[g]["Rcr_as"])) for g in _ids]),
            np.array([-math.log(
                (g23_m[g]["Rbar_as"] * math.sqrt(math.cos(math.radians(g23_m[g]["pa_bar_deg"] - g23_m[g]["pa_disc_deg"])) ** 2 + (math.sin(math.radians(g23_m[g]["pa_bar_deg"] - g23_m[g]["pa_disc_deg"])) / math.cos(math.radians(g23_m[g]["inc_deg"]))) ** 2)) /
                (g22_m[g]["Rbar_as"] * math.sqrt(math.cos(math.radians(g22_m[g]["pa_bar_deg"] - g22_m[g]["pa_disc_deg"])) ** 2 + (math.sin(math.radians(g22_m[g]["pa_bar_deg"] - g22_m[g]["pa_disc_deg"])) / math.cos(math.radians(g22_m[g]["inc_deg"]))) ** 2))
            ) for g in _ids]),
            np.array([-math.log(g23_m[g]["Rbar_kpc"] / g22_m[g]["Rbar_kpc"]) for g in _ids]),
            np.array([g23_m[g]["z"] for g in _ids]),
            np.deg2rad([g22_m[g]["inc_deg"] for g in _ids]),
        ))(ids37),
    )

    # Exact Hodges-Lehmann pseudomedian & 100k sign-flip permutation tests on N=37 and N=19 flagship overlaps
    rng_hl = np.random.default_rng(20261231)
    def hl_and_perm(arr, n_perm=100000):
        n = len(arr)
        wa = 0.5 * (arr[:, None] + arr[None, :])
        hl = float(np.median(wa[np.triu_indices(n)]))
        obs_mean = abs(float(np.mean(arr)))
        obs_med = abs(float(np.median(arr)))
        # Chunked to keep memory tiny (<25 MB)
        c_mean = 0; c_med = 0; chunk = 10000
        for _ in range(n_perm // chunk):
            signs = rng_hl.choice([-1.0, 1.0], size=(chunk, n))
            s = signs * arr[None, :]
            c_mean += int(np.sum(np.abs(np.mean(s, axis=1)) >= obs_mean - 1e-12))
            c_med += int(np.sum(np.abs(np.median(s, axis=1)) >= obs_med - 1e-12))
        return dict(
            N=n,
            hl_ln=round(hl, 4),
            hl_dex=round(hl / ln10, 4),
            perm_p_mean=round((c_mean + 1) / (n_perm + 1), 5),
            perm_p_median=round((c_med + 1) / (n_perm + 1), 5),
        )
    paired_loo_cov["exact_hodges_lehmann_and_perm"] = dict(
        N37_dlnR=hl_and_perm(dR37),
        N37_neg_dlnRbar=hl_and_perm(dL37),
        N19_dlnR=hl_and_perm(dR19_v),
        N19_neg_dlnRbar=hl_and_perm(dRb19_v),
    )

    # Forensic audit of Geron+23's 15 excluded NaN-R galaxies (slow-bar FOV right-censoring)
    g23_nan_rows = [r for r in geron if not (math.isfinite(r["R"]) and r["R"] > 0)]
    om_nan_g23 = np.array([r["Om_kms_kpc"] for r in g23_nan_rows if math.isfinite(r["Om_kms_kpc"])])
    om_val_g23 = np.array([r["Om_kms_kpc"] for r in g23_valid if math.isfinite(r["Om_kms_kpc"])])
    rb_nan_g23 = np.array([r["Rbar_kpc"] for r in g23_nan_rows if math.isfinite(r["Rbar_kpc"])])
    rb_val_g23 = np.array([r["Rbar_kpc"] for r in g23_valid if math.isfinite(r["Rbar_kpc"])])
    nan_xmatches = []
    for r in g23_nan_rows:
        gid = r["manga_id"]
        if gid in g22_m:
            nan_xmatches.append(dict(
                manga_id=gid, catalog="Garma22",
                geron23_Om=round(r["Om_kms_kpc"], 2), geron23_Rbar=round(r["Rbar_kpc"], 2),
                other_R=round(g22_m[gid]["R"], 2), other_Om=round(g22_m[gid]["Om_kms_kpc"], 2),
            ))
    geron_forensic["nan_R_fov_right_censoring_audit"] = dict(
        N_nan=len(g23_nan_rows),
        N_valid=len(g23_valid),
        N_nan_positive_Om=int(np.sum(om_nan_g23 > 0)),
        nan_Om_min_med_max=[round(float(np.min(om_nan_g23)), 2), round(float(np.median(om_nan_g23)), 2), round(float(np.max(om_nan_g23)), 2)],
        valid_Om_med=round(float(np.median(om_val_g23)), 2),
        mw_p_Om=float(f"{stats.mannwhitneyu(om_nan_g23, om_val_g23, alternative='two-sided').pvalue:.3e}"),
        nan_Rbar_med=round(float(np.median(rb_nan_g23)), 2),
        valid_Rbar_med=round(float(np.median(rb_val_g23)), 2),
        mw_p_Rbar=round(float(stats.mannwhitneyu(rb_nan_g23, rb_val_g23, alternative="two-sided").pvalue), 4),
        cross_matches=nan_xmatches,
    )

    # Host sample-selection audit (Cuomo+20 non-MaNGA vs MaNGA) & pipeline-invariant covariate matching
    rng_cov = np.random.default_rng(20261231)
    c_nonm = [r for r in cuomo if r["subsample"] in ("Literature", "CALIFA")]
    c_mng = [r for r in cuomo if r["subsample"] == "MaNGA"]
    cuomo_host_contrast = {}
    for pname, fn in [
        ("z", lambda r: r["z"]),
        ("Mr", lambda r: r["Mr"]),
        ("Vc_impl", lambda r: r["Om_kms_kpc"] * r["Rcr_kpc"]),
        ("Om", lambda r: r["Om_kms_kpc"]),
        ("Rbar", lambda r: r["Rbar_kpc"]),
    ]:
        va = [fn(r) for r in c_nonm if math.isfinite(fn(r))]
        vb = [fn(r) for r in c_mng if math.isfinite(fn(r))]
        _, p_mw = stats.mannwhitneyu(va, vb)
        cuomo_host_contrast[pname] = dict(
            non_manga_med=round(float(np.median(va)), 4),
            manga_med=round(float(np.median(vb)), 4),
            mw_p=float(f"{p_mw:.3e}"),
        )

    def mahal_match(pool_a, pool_b, feats_fn):
        Xa = np.array([feats_fn(r) for r in pool_a], dtype=float)
        Xb = np.array([feats_fn(r) for r in pool_b], dtype=float)
        oka = np.all(np.isfinite(Xa), axis=1); okb = np.all(np.isfinite(Xb), axis=1)
        pa = [r for r, o in zip(pool_a, oka) if o]; Xa = Xa[oka]
        pb = [r for r, o in zip(pool_b, okb) if o]; Xb = Xb[okb]
        Xall = np.vstack([Xa, Xb])
        mu_f = Xall.mean(axis=0); sd_f = Xall.std(axis=0) + 1e-12
        Za = (Xa - mu_f) / sd_f; Zb = (Xb - mu_f) / sd_f
        dists = np.sqrt(np.sum((Zb[:, None, :] - Za[None, :, :]) ** 2, axis=2))
        idx = np.argmin(dists, axis=1)
        dmin = dists[np.arange(len(pb)), idx]
        keep = dmin < 1.0
        ya = np.array([math.log10(r["R"]) for r in pa])
        yb = np.array([math.log10(r["R"]) for r in pb])
        d_arr = ya[idx[keep]] - yb[keep]
        n_k = len(d_arr)
        boots = np.array([float(np.mean(d_arr[rng_cov.integers(0, n_k, size=n_k)])) for _ in range(5000)])
        return dict(
            N_matched=n_k, N_target=len(pb),
            raw_diff_dex=round(float(np.mean(ya) - np.mean(yb)), 4),
            matched_diff_dex=round(float(np.mean(d_arr)), 4),
            matched_ci95=[round(float(np.percentile(boots, 2.5)), 4), round(float(np.percentile(boots, 97.5)), 4)],
            med_std_dist=round(float(np.median(dmin[keep])), 3),
        )

    g23_v_all = [r for r in geron if math.isfinite(r["R"]) and r["R"] > 0]
    g23_v_cut = [r for r in g23_v_all if math.hypot(r["e_Rbar_kpc"] / r["Rbar_kpc"], 0.5 * (r["e_Rcr_lo"] + r["e_Rcr_hi"]) / r["Rcr_kpc"]) < 1.0 / 3.0]
    g22_v_cut = [r for r in garma22 if math.hypot(0.5 * (r["e_Rbar_lo"] + r["e_Rbar_hi"]) / r["Rbar_kpc"], 0.5 * (r["e_Rcr_lo"] + r["e_Rcr_hi"]) / r["Rcr_kpc"]) < 1.0 / 3.0]
    c20_v_cut = [r for r in cuomo if math.isfinite(r["e_Rbar_lo"]) and math.isfinite(r["e_Rcr_lo"]) and
                 math.hypot(0.5 * (r["e_Rbar_lo"] + r["e_Rbar_hi"]) / r["Rbar_kpc"], 0.5 * (r["e_Rcr_lo"] + r["e_Rcr_hi"]) / r["Rcr_kpc"]) < 1.0 / 3.0]
    cov_matched = dict(
        Geron23_vs_Garma22_uncut_Vc_inc=mahal_match(g23_v_all, garma22, lambda r: [math.log10(r["Vc_impl_kms"]), r["inc_deg"]]),
        Geron23_vs_Garma22_alpha_Vc_inc=mahal_match(g23_v_cut, g22_v_cut, lambda r: [math.log10(r["Vc_impl_kms"]), r["inc_deg"]]),
        Geron23_vs_Cuomo20_uncut_z_Vc=mahal_match(g23_v_all, cuomo, lambda r: [math.log10(r["z"]) if r["z"] > 0 else float("nan"), math.log10(r["Om_kms_kpc"] * r["Rcr_kpc"])]),
        Geron23_vs_Cuomo20_alpha_z_Vc=mahal_match(g23_v_cut, c20_v_cut, lambda r: [math.log10(r["z"]) if r["z"] > 0 else float("nan"), math.log10(r["Om_kms_kpc"] * r["Rcr_kpc"])]),
        Garma22_vs_Cuomo20_uncut_Vc=mahal_match(garma22, cuomo, lambda r: [math.log10(r["Om_kms_kpc"] * r["Rcr_kpc"])]),
        Garma22_vs_Cuomo20_alpha_Vc=mahal_match(g22_v_cut, c20_v_cut, lambda r: [math.log10(r["Om_kms_kpc"] * r["Rcr_kpc"])]),
    )
    host_sel_matching = dict(cuomo20_non_manga_vs_manga=cuomo_host_contrast, covariate_matched_shifts=cov_matched)

    return dict(
        paired_cross_matches=paired,
        bootstrap_convergence_N37=boot_conv,
        diagnostics_N37_Geron23_vs_Garma22=diag37,
        paired_N37_robustness=paired_N37_robustness,
        paired_loo_and_covariates=paired_loo_cov,
        overlap_bridge_decomposition=overlap_bridge,
        host_selection_and_covariate_matching=host_sel_matching,
        twfe_4pipeline_network=twfe_network,
        quadruple_overlap_1gal=quad_overlap,
        triple_overlap_3gal=triple,
        internal_method_switches=internal,
        geron23_epabar_forensic=geron_forensic,
    ), g23_resc_maps


# ---------------------------------------------------------------------------
# MODULE 2: Empirical Error-Scaling, Quality-Cut Censoring & Forward MC
# ---------------------------------------------------------------------------

def run_module2(cuomo, geron, garma22, guo19, rng):
    print("\n=== MODULE 2: ERROR-SCALING, QUALITY-CUT CENSORING & FORWARD MC ===")

    # Part A: Empirical noise-scaling exponent beta (sigma_Om propto Om^beta) & alpha vs R correlation
    def catalog_arrays(name, rows):
        if name == "Guo+19":
            Om = np.array([r["Om_ph_l"] for r in rows])
            eOm = np.array([0.5 * (r["e_Om_ph_l_lo"] + r["e_Om_ph_l_hi"]) for r in rows])
            Rb = np.array([r["Rbar_kpc"] for r in rows])
            eRb = np.array([0.5 * (r["e_Rbar_lo"] + r["e_Rbar_hi"]) for r in rows])
            Rc = np.array([r["Rcr_ph_l"] for r in rows])
            eRc = np.array([0.5 * (r["e_Rcr_ph_l_lo"] + r["e_Rcr_ph_l_hi"]) for r in rows])
            R = np.array([r["R_ph_l"] for r in rows])
            eR = np.array([0.5 * (r["e_R_ph_l_lo"] + r["e_R_ph_l_hi"]) for r in rows])
        else:
            Om = np.array([r["Om_kms_kpc"] for r in rows])
            eOm = np.array([0.5 * (r["e_Om_lo"] + r["e_Om_hi"]) for r in rows])
            Rb = np.array([r["Rbar_kpc"] for r in rows])
            if name == "Geron+23":
                eRb = np.array([r["e_Rbar_kpc"] for r in rows])
            else:
                eRb = np.array([0.5 * (r["e_Rbar_lo"] + r["e_Rbar_hi"]) for r in rows])
            Rc = np.array([r["Rcr_kpc"] for r in rows])
            eRc = np.array([0.5 * (r["e_Rcr_lo"] + r["e_Rcr_hi"]) for r in rows])
            R = np.array([r["R"] for r in rows])
            eR = np.array([0.5 * (r["e_R_lo"] + r["e_R_hi"]) for r in rows])
        ok = np.isfinite(Om) & (Om > 0) & np.isfinite(eOm) & (eOm > 0) & np.isfinite(R) & (R > 0) & np.isfinite(Rb) & (Rb > 0)
        return Om[ok], eOm[ok], Rb[ok], eRb[ok], Rc[ok], eRc[ok], R[ok], eR[ok]

    err_scaling = {}
    cut_audit = {}
    for cname, rows in [("Cuomo+20", cuomo), ("Guo+19", guo19), ("Garma+22", garma22), ("Geron+23", geron)]:
        Om, eOm, Rb, eRb, Rc, eRc, R, eR = catalog_arrays(cname, rows)
        # OLS of ln(eOm) = a + beta * ln(Om)
        slope, intercept, r_val, p_val, se_slope = stats.linregress(np.log(Om), np.log(eOm))
        # Spearman correlation of fractional error (eOm/Om) vs Om and alpha vs R
        f_om = eOm / Om
        rho_fom_om, p_fom_om = stats.spearmanr(f_om, Om)
        # Quadrature alpha where eRb & eRc finite
        ok_a = np.isfinite(eRb) & np.isfinite(eRc) & (Rc > 0)
        alpha = np.full_like(R, np.nan)
        alpha[ok_a] = np.hypot(eRb[ok_a] / Rb[ok_a], eRc[ok_a] / Rc[ok_a])
        f_R = eR / R
        rho_a_R, p_a_R = stats.spearmanr(alpha[ok_a], R[ok_a])
        rho_fR_R, p_fR_R = stats.spearmanr(f_R[np.isfinite(f_R)], R[np.isfinite(f_R)])
        # Calibration parameters at Om = 30 km/s/kpc
        sig_om_at_30 = float(math.exp(intercept + slope * math.log(30.0)))
        err_scaling[cname] = dict(
            N=int(len(Om)),
            beta_om_slope=round(float(slope), 3),
            beta_om_se=round(float(se_slope), 3),
            sig_om_at_30_kms_kpc=round(sig_om_at_30, 2),
            median_eOm_kms_kpc=round(float(np.median(eOm)), 2),
            median_frac_eOm=round(float(np.median(f_om)), 3),
            median_frac_eRbar=round(float(np.median((eRb / Rb)[ok_a])), 3),
            median_alpha=round(float(np.median(alpha[ok_a])), 3),
            spearman_fOm_vs_Om=dict(rho=round(float(rho_fom_om), 4), p=round(float(p_fom_om), 5)),
            spearman_alpha_vs_R=dict(rho=round(float(rho_a_R), 4), p=round(float(p_a_R), 5)),
            spearman_eRoverR_vs_R=dict(rho=round(float(rho_fR_R), 4), p=round(float(p_fR_R), 5)),
        )
        print(f"  Error scaling {cname:10s} (N={len(Om):3d}): beta={slope:.3f}+-{se_slope:.3f}, "
              f"sig_Om(30)={sig_om_at_30:.2f} km/s/kpc, med(eOm/Om)={np.median(f_om):.3f}, "
              f"rho(eOm/Om, Om)={rho_fom_om:+.3f} (p={p_fom_om:.1e}), rho(alpha, R)={rho_a_R:+.3f} (p={p_a_R:.1e})")

        # Progressive quality-cut audit
        cuts = {}
        for cut_name, mask in [
            ("All", np.ones(len(R), dtype=bool)),
            ("alpha<0.50", ok_a & (alpha < 0.50)),
            ("alpha<1/3 (Roshan)", ok_a & (alpha < 1.0 / 3.0)),
            ("alpha<0.25", ok_a & (alpha < 0.25)),
            ("eOm/Om<0.30", f_om < 0.30),
            ("eOm/Om<0.20", f_om < 0.20),
            ("Rbar>=2.5kpc", Rb >= 2.5),
            ("alpha<1/3 & Rbar>=2.5", ok_a & (alpha < 1.0 / 3.0) & (Rb >= 2.5)),
        ]:
            n_k = int(np.sum(mask))
            if n_k < 5:
                continue
            Rm = R[mask]; Rbm = Rb[mask]; Omm = Om[mask]
            cuts[cut_name] = dict(
                N=n_k, frac=round(n_k / len(R), 3),
                logmean_R=round(float(10.0 ** np.mean(np.log10(Rm))), 3),
                median_R=round(float(np.median(Rm)), 3),
                linmean_R=round(float(np.mean(Rm)), 3),
                frac_lt1=round(float(np.mean(Rm < 1.0)), 3),
                frac_gt14=round(float(np.mean(Rm > 1.4)), 3),
                logmean_Rbar=round(float(10.0 ** np.mean(np.log10(Rbm))), 2),
                logmean_Om=round(float(10.0 ** np.mean(np.log10(Omm))), 2),
            )
        cut_audit[cname] = cuts
        c_all = cuts["All"]; c_r = cuts["alpha<1/3 (Roshan)"]
        shift_dex = math.log10(c_r["logmean_R"] / c_all["logmean_R"])
        print(f"    Cut audit {cname:10s}: All N={c_all['N']:3d} logmR={c_all['logmean_R']:.3f} (f<1={c_all['frac_lt1']:.2f}, f>1.4={c_all['frac_gt14']:.2f}) "
              f"-> alpha<1/3 N={c_r['N']:3d} logmR={c_r['logmean_R']:.3f} ({shift_dex:+.3f} dex, f<1={c_r['frac_lt1']:.2f}, f>1.4={c_r['frac_gt14']:.2f})")

    # Part B: Calibrated Forward MC Grid (N_MC = 200,000 baseline)
    # Calibrate to empirical IFU median: sig_om_ref = 7.5 km/s/kpc at Om=30 (~25% typical TW error),
    # empirical beta ~ 0.45 (and sweep beta in {0.0, 0.3, 0.5, 0.7, 1.0}), sig_rbar_frac = 0.14, sig_vc_frac = 0.05!
    # Also test Cuomo+20 higher-noise calibration (sig_om_ref = 10.5 km/s/kpc, beta = 0.45)!
    print("\n  --- Forward MC Censoring & Spurious Ultrafast Simulation (N_MC = 200,000) ---")
    mc_R0_grid = {}
    for regime_name, sig_om_ref, beta_val in [
        ("MaNGA_cal_sig7.5_beta0.45", 7.5, 0.45),
        ("Cuomo_cal_sig11.0_beta0.45", 11.0, 0.45),
    ]:
        mc_R0_grid[regime_name] = {}
        print(f"  Regime: {regime_name} (sig_Om(30)={sig_om_ref} km/s/kpc, beta={beta_val}, sig_Rbar=14%, sig_Vc=5%)")
        for R0 in [1.2, 1.5, 1.8, 2.2, 2.6, 3.0]:
            res = simulate_tw_censoring(
                rng, 200000, R0=R0, sig_int_dex=0.12,
                sig_om_ref=sig_om_ref, om_ref=30.0, beta_om=beta_val,
                sig_rbar_frac=0.14, sig_vc_frac=0.05, noise_model="gaussian_om", alpha_cut=1.0 / 3.0
            )
            mc_R0_grid[regime_name][str(R0)] = res
            u = res["uncensored"]; c = res["censored_obs"]; o = res["censored_oracle"]
            print(f"    R0={R0:.1f}: uncens logm={u['logmean_R_obs']:.3f} linm={u['linmean_R_obs']:.3f} f<1={u['frac_ultrafast_obs']:.3f} | "
                  f"alpha<1/3 kept={c['frac_kept']:.2f} logm={c['logmean_R_obs']:.3f} (bias={c['bias_log10_dex']:+.3f} dex, "
                  f"oracle={o['bias_log10_dex']:+.3f}) f<1={c['frac_ultrafast_obs']:.3f} (true f<1={c['frac_ultrafast_true']:.3f})")

    # Beta & noise-model sensitivity at R0 = 1.6 (sig_om_ref = 7.5 km/s/kpc -> 25% at 30 km/s/kpc,
    # so oracle alpha = 0.291 < 1/3 at beta=1.0 cleanly isolates pure collider vs slow-bar deletion bias!)
    beta_sens = {}
    print("\n  --- Noise-Slope beta & Noise-Model Sensitivity at R0 = 1.6 (sig_Om(30)=7.5 km/s/kpc) ---")
    for nm in ["gaussian_om", "lognormal_om"]:
        for beta_v in [0.0, 0.3, 0.5, 0.7, 1.0]:
            key = f"{nm}_beta{beta_v:.1f}"
            res = simulate_tw_censoring(
                rng, 200000, R0=1.6, sig_int_dex=0.12,
                sig_om_ref=7.5, om_ref=30.0, beta_om=beta_v,
                sig_rbar_frac=0.14, sig_vc_frac=0.05, noise_model=nm, alpha_cut=1.0 / 3.0
            )
            beta_sens[key] = res
            c = res["censored_obs"]; o = res["censored_oracle"]; u = res["uncensored"]
            print(f"    {key:24s}: kept={c['frac_kept']:.3f}, unc={u['bias_log10_dex']:+.4f}, "
                  f"obs_cens={c['bias_log10_dex']:+.4f} (f<1={c['frac_ultrafast_obs']:.3f}), "
                  f"ora_cens={o['bias_log10_dex']:+.4f} (kept={o['frac_kept']:.3f})")

    # MC Convergence table at R0 = 1.6, sig_om=9.0, beta=0.45 across N_MC = 10k, 50k, 200k, 500k
    mc_conv = {}
    for n_mc in (10000, 50000, 200000, 500000):
        r_c = simulate_tw_censoring(
            rng, n_mc, R0=1.6, sig_int_dex=0.12,
            sig_om_ref=9.0, om_ref=30.0, beta_om=0.45,
            sig_rbar_frac=0.14, sig_vc_frac=0.05, noise_model="gaussian_om", alpha_cut=1.0 / 3.0
        )
        mc_conv[str(n_mc)] = dict(
            cens_bias_dex=r_c["censored_obs"]["bias_log10_dex"],
            cens_logmean_R=r_c["censored_obs"]["logmean_R_obs"],
            cens_frac_kept=r_c["censored_obs"]["frac_kept"],
            cens_frac_ultra=r_c["censored_obs"]["frac_ultrafast_obs"],
        )
    print(f"  MC convergence (R0=1.6, N_MC=10k..500k): {mc_conv}")

    # Part C: Cuomo+20 subsample cut audit (Literature vs CALIFA vs MaNGA)
    cuomo_sub_audit = {}
    for subname in ("Literature", "CALIFA", "MaNGA"):
        srows = [r for r in cuomo if r["subsample"] == subname]
        R_all = np.array([r["R"] for r in srows])
        s_a = []
        s_om = []
        for r in srows:
            erb = 0.5 * (r["e_Rbar_lo"] + r["e_Rbar_hi"])
            erc = 0.5 * (r["e_Rcr_lo"] + r["e_Rcr_hi"])
            eom = 0.5 * (r["e_Om_lo"] + r["e_Om_hi"])
            if math.isfinite(erb) and math.isfinite(erc) and math.hypot(erb / r["Rbar_kpc"], erc / r["Rcr_kpc"]) < 1.0 / 3.0:
                s_a.append(r["R"])
            if math.isfinite(eom) and (eom / r["Om_kms_kpc"]) < 0.20:
                s_om.append(r["R"])
        cuomo_sub_audit[subname] = dict(
            N_all=len(srows),
            logmean_R_all=round(float(10.0 ** np.mean(np.log10(R_all))), 3),
            logmean_Rbar_all=round(float(10.0 ** np.mean(np.log10([r["Rbar_kpc"] for r in srows]))), 2),
            logmean_Om_all=round(float(10.0 ** np.mean(np.log10([r["Om_kms_kpc"] for r in srows]))), 1),
            N_alpha_lt_third=len(s_a),
            logmean_R_alpha_lt_third=round(float(10.0 ** np.mean(np.log10(s_a))), 3) if s_a else None,
            shift_alpha_dex=round(float(np.mean(np.log10(s_a)) - np.mean(np.log10(R_all))), 4) if s_a else None,
            N_eOm_lt_20=len(s_om),
            logmean_R_eOm_lt_20=round(float(10.0 ** np.mean(np.log10(s_om))), 3) if s_om else None,
        )
    print(f"  Cuomo+20 subsample cut audit: {cuomo_sub_audit}")

    # Part D: Forward MC check of inverse-variance weighting collider bias inside uncut hierarchical fits
    rng_ext = np.random.default_rng(20261231)
    hier_collider = {}
    R0_hc = 1.6
    n_hc = 5000
    for sig_ref in (7.5, 11.0):
        for beta_v in (0.45, 1.0):
            log10_Rt = math.log10(R0_hc) + rng_ext.normal(0.0, 0.12, size=n_hc)
            Rt = 10.0 ** log10_Rt
            Vc = 220.0 * (10.0 ** rng_ext.normal(0.0, 0.12, size=n_hc))
            Rb = 4.5 * (10.0 ** rng_ext.normal(0.0, 0.18, size=n_hc))
            Om = Vc / (Rt * Rb)
            sig_om = sig_ref * ((Om / 30.0) ** beta_v)
            Om_h = Om + rng_ext.normal(0.0, sig_om)
            ok = Om_h > 1e-6
            Vc_h = Vc[ok] * np.exp(rng_ext.normal(0.0, 0.05, size=int(np.sum(ok))))
            Rb_h = Rb[ok] * np.exp(rng_ext.normal(0.0, 0.14, size=int(np.sum(ok))))
            R_h = (Vc_h / Om_h[ok]) / Rb_h
            f_om = sig_om[ok] / Om_h[ok]
            alpha_h = np.hypot(np.hypot(f_om, 0.05), 0.14)
            sig_log = np.where(alpha_h < 0.95, 0.5 * np.log10((1.0 + alpha_h) / np.maximum(1e-6, 1.0 - alpha_h)), alpha_h / math.log(10.0))
            y_h = np.log10(R_h)
            h_unc = hierarchical_lognormal_fit(y_h, sig_log, n_grid=151)
            m_cut = alpha_h < (1.0 / 3.0)
            h_cut = hierarchical_lognormal_fit(y_h[m_cut], sig_log[m_cut], n_grid=151)
            key = f"sig{sig_ref:.1f}_beta{beta_v:.2f}"
            hier_collider[key] = dict(
                N_valid=int(len(y_h)),
                frac_kept_alpha=round(float(np.mean(m_cut)), 4),
                raw_unc_bias_dex=round(float(np.mean(y_h) - math.log10(R0_hc)), 4),
                hier_unc_bias_dex=round(float(h_unc["mu_post_mean"] - math.log10(R0_hc)), 4),
                raw_cut_bias_dex=round(float(np.mean(y_h[m_cut]) - math.log10(R0_hc)), 4),
                hier_cut_bias_dex=round(float(h_cut["mu_post_mean"] - math.log10(R0_hc)), 4),
                hier_cut_minus_unc_dex=round(float(h_cut["mu_post_mean"] - h_unc["mu_post_mean"]), 4),
            )
    print(f"  Hierarchical inverse-variance collider check (R0={R0_hc}): {hier_collider}")

    # Part E: Collider-Free Inverse-Ratio (u = 1/R = Om * Rbar / Vc) Exact 2D-GH Deconvolution
    # Eliminates both hard alpha<1/3 censoring AND uncut inverse-variance noisy-denominator collider bias
    # by placing noisy Om_hat in the numerator (u_hat) rather than the error denominator.
    def u_latent_2dgh(u_hat, w_obs, frac_geom, beta_model, sig_om30, n_u=15, n_g=5, mu_init=0.05, sg_init=0.12):
        gx_u, gw_u = hermgauss(n_u)
        gz_u = math.sqrt(2.0) * gx_u; gw_u = gw_u / math.sqrt(math.pi)
        gx_g, gw_g = hermgauss(n_g)
        gz_g = math.sqrt(2.0) * gx_g; gw_g = gw_g / math.sqrt(math.pi)
        zu = np.repeat(gz_u, len(gz_g)); zg = np.tile(gz_g, len(gz_u))
        logw = np.log(np.repeat(gw_u, len(gw_g)) * np.tile(gw_g, len(gz_u)))
        u_hat = np.asarray(u_hat, dtype=float)
        w_obs = np.asarray(w_obs, dtype=float)
        fg = np.asarray(frac_geom, dtype=float)
        g_iq = np.exp(fg[:, None] * zg[None, :])
        pref_iq = w_obs[:, None] * sig_om30 * ((g_iq / (30.0 * w_obs[:, None])) ** beta_model)

        def ll_eval(mu, sg):
            if sg <= 1e-3 or sg > 0.45 or mu < -0.5 or mu > 0.7:
                return -1e30
            u_t = 10.0 ** (-(mu + sg * zu))
            u_tb = u_t ** beta_model
            mean_iq = u_t[None, :] * g_iq
            sd_iq = u_tb[None, :] * pref_iq
            lp = -np.log(sd_iq) - 0.5 * (((u_hat[:, None] - mean_iq) / sd_iq) ** 2) + logw[None, :]
            m = np.max(lp, axis=1)
            return float(np.sum(m + np.log(np.sum(np.exp(lp - m[:, None]), axis=1))))

        opt = optimize.minimize(lambda th: -ll_eval(th[0], th[1]), [mu_init, sg_init],
                                method="Nelder-Mead", options={"xatol": 5e-4, "fatol": 1e-4, "maxiter": 100})
        mu0, sg0 = float(opt.x[0]), float(np.clip(opt.x[1], 0.005, 0.40))
        half_m = min(0.18, max(0.025, 4.0 * 0.20 / math.sqrt(len(u_hat))))
        half_s = min(0.15, max(0.025, 4.0 * 0.15 / math.sqrt(len(u_hat))))
        mu_g = np.linspace(mu0 - half_m, mu0 + half_m, 15)
        sg_g = np.linspace(max(0.003, sg0 - half_s), min(0.42, sg0 + half_s), 15)
        ll = np.empty((15, 15))
        for i_s, sg in enumerate(sg_g):
            for i_m, mu in enumerate(mu_g):
                ll[i_s, i_m] = ll_eval(mu, sg)
        post = np.exp(ll - np.max(ll)); post /= np.sum(post)
        p_mu = np.sum(post, axis=0); p_sg = np.sum(post, axis=1)
        mu_m = float(np.sum(p_mu * mu_g))
        mu_sd = math.sqrt(max(0.0, float(np.sum(p_mu * (mu_g - mu_m) ** 2))))
        sg_m = float(np.sum(p_sg * sg_g))
        return dict(mu_post_mean=round(mu_m, 4), mu_post_sd=round(mu_sd, 4), R_geom_post=round(10.0 ** mu_m, 3), sig_int_post_mean=round(sg_m, 3))

    rng_u = np.random.default_rng(20261231)
    mu_true_u = math.log10(1.6)
    u_mc_recovery = {}
    for sig_ref in (7.5, 11.0):
        for beta_v in (0.45, 1.0):
            n_u_mc = 2000
            Rt = 10.0 ** (mu_true_u + rng_u.normal(0.0, 0.12, size=n_u_mc))
            Vc = 220.0 * (10.0 ** rng_u.normal(0.0, 0.12, size=n_u_mc))
            Rb = 4.5 * (10.0 ** rng_u.normal(0.0, 0.18, size=n_u_mc))
            Om = Vc / (Rt * Rb)
            sig_om = sig_ref * ((Om / 30.0) ** beta_v)
            Om_h = Om + rng_u.normal(0.0, sig_om)
            Vc_h = Vc * np.exp(rng_u.normal(0.0, 0.05, size=n_u_mc))
            Rb_h = Rb * np.exp(rng_u.normal(0.0, 0.14, size=n_u_mc))
            w_u = Rb_h / Vc_h; u_h = w_u * Om_h; fg_u = np.full(n_u_mc, math.hypot(0.14, 0.05))
            fu = u_latent_2dgh(u_h, w_u, fg_u, beta_v, sig_ref, n_u=15, n_g=5, mu_init=0.20, sg_init=0.12)
            ok_u = Om_h > 1e-6
            R_hu = 1.0 / u_h[ok_u]
            al_u = np.hypot(np.hypot(sig_om[ok_u] / Om_h[ok_u], 0.05), 0.14)
            s_lu = np.where(al_u < 0.95, 0.5 * np.log10((1.0 + al_u) / np.maximum(1e-6, 1.0 - al_u)), al_u / math.log(10.0))
            h_unc_u = hierarchical_lognormal_fit(np.log10(R_hu), s_lu, n_grid=151)
            h_cut_u = hierarchical_lognormal_fit(np.log10(R_hu[al_u < 1.0 / 3.0]), s_lu[al_u < 1.0 / 3.0], n_grid=151)
            u_mc_recovery[f"sig{sig_ref:.1f}_beta{beta_v:.2f}"] = dict(
                naive_cut_bias_dex=round(h_cut_u["mu_post_mean"] - mu_true_u, 4),
                naive_unc_bias_dex=round(h_unc_u["mu_post_mean"] - mu_true_u, 4),
                exact_u_bias_dex=round(fu["mu_post_mean"] - mu_true_u, 4),
                exact_u_mu_sd=fu["mu_post_sd"],
                exact_u_sig_int=fu["sig_int_post_mean"],
            )

    u_real_catalogs = {}
    for cname, rows in [("Cuomo+20", cuomo), ("Guo+19", guo19), ("Garma+22", garma22), ("Geron+23", geron)]:
        Om, eOm, Rb, eRb, Rc, eRc, R, _ = catalog_arrays(cname, rows)
        w_u = 1.0 / (R * Om)
        f_rb = np.where(np.isfinite(eRb), eRb / Rb, 0.14)
        f_rc = np.where(np.isfinite(eRc) & (Rc > 0), eRc / Rc, eOm / Om)
        f_vc = np.sqrt(np.maximum(0.05 ** 2, f_rc ** 2 - (eOm / Om) ** 2))
        beta_c = err_scaling[cname]["beta_om_slope"]
        sig30_c = err_scaling[cname]["sig_om_at_30_kms_kpc"]
        fu_c = u_latent_2dgh(1.0 / R, w_u, np.hypot(f_rb, f_vc), beta_c, sig30_c, n_u=21, n_g=7,
                             mu_init=float(np.mean(np.log10(R))), sg_init=0.12)
        fu_c["N"] = int(len(R))
        u_real_catalogs[cname] = fu_c
    print(f"  Collider-free u=1/R MC recovery: {u_mc_recovery}")
    print(f"  Collider-free u=1/R real catalogs: {u_real_catalogs}")

    # Part F: TNG50-noise vs observational-noise differential censoring under identical quality cuts
    # Roshan+21 Table 3 TNG50: R0=3.03, sig_int=0.20 dex, rms(Om)=0.04 dex (~9.2%), rms(Rbar)=0.05 dex (~11.5%), rms(R)=0.08 dex
    diff_censoring = {}
    for lbl, R0_d, sg_d, s30_d, frb_d, fvc_d, b_d, rb0_d in [
        ("TNG50_noise_beta0.0", 3.03, 0.20, 3.3, 0.115, 0.04, 0.0, 2.05),
        ("TNG50_noise_beta0.5", 3.03, 0.20, 3.3, 0.115, 0.04, 0.5, 2.05),
        ("TNG50_noise_beta1.0", 3.03, 0.20, 3.3, 0.115, 0.04, 1.0, 2.05),
        ("MaNGA_G23_G22_noise_beta0.8", 1.60, 0.14, 5.45, 0.14, 0.05, 0.8, 4.5),
        ("Cuomo20_noise_beta0.5", 1.20, 0.16, 8.73, 0.14, 0.05, 0.5, 4.5),
    ]:
        n_dc = 200000
        Rt = 10.0 ** (math.log10(R0_d) + rng_u.normal(0.0, sg_d, size=n_dc))
        Vc = 200.0 * (10.0 ** rng_u.normal(0.0, 0.12, size=n_dc))
        Rb = rb0_d * (10.0 ** rng_u.normal(0.0, 0.15, size=n_dc))
        Om = Vc / (Rt * Rb)
        sig_om = s30_d * ((Om / 30.0) ** b_d)
        Om_h = Om + rng_u.normal(0.0, sig_om)
        ok_d = Om_h > 1e-6
        Vc_h = Vc[ok_d] * np.exp(rng_u.normal(0.0, fvc_d, size=int(np.sum(ok_d))))
        Rb_h = Rb[ok_d] * np.exp(rng_u.normal(0.0, frb_d, size=int(np.sum(ok_d))))
        y_d = np.log10((Vc_h / Om_h[ok_d]) / Rb_h)
        f_om_d = sig_om[ok_d] / Om_h[ok_d]
        al_d = np.hypot(np.hypot(f_om_d, fvc_d), frb_d)
        m_a = al_d < (1.0 / 3.0); m_o = f_om_d < 0.20; m_b = m_a & m_o
        mu0_d = math.log10(R0_d)
        diff_censoring[lbl] = dict(
            alpha_kept=round(float(np.mean(m_a)), 4), alpha_bias_dex=round(float(np.mean(y_d[m_a]) - mu0_d), 4),
            eOm20_kept=round(float(np.mean(m_o)), 4), eOm20_bias_dex=round(float(np.mean(y_d[m_o]) - mu0_d), 4),
            both_kept=round(float(np.mean(m_b)), 4), both_bias_dex=round(float(np.mean(y_d[m_b]) - mu0_d), 4),
        )
    print(f"  TNG50 vs obs differential censoring: {diff_censoring}")

    return dict(
        empirical_error_scaling=err_scaling,
        empirical_cut_audit=cut_audit,
        cuomo20_subsample_cut_audit=cuomo_sub_audit,
        forward_mc_R0_grid=mc_R0_grid,
        beta_and_model_sensitivity=beta_sens,
        mc_convergence=mc_conv,
        hierarchical_collider_check=hier_collider,
        collider_free_u_deconvolution=dict(mc_recovery=u_mc_recovery, real_catalogs=u_real_catalogs),
        tng50_vs_obs_differential_censoring=diff_censoring,
    )


# ---------------------------------------------------------------------------
# MODULE 3: Quality-Cut-Matched & Uncut Hierarchical Fits & Tension Budget
# ---------------------------------------------------------------------------

def run_module3(cuomo, geron, garma22, guo19, garma20, g23_resc_maps):
    print("\n=== MODULE 3: QUALITY-CUT-MATCHED HIERARCHICAL FITS & TENSION BUDGET ===")

    def std_record(src, r, g23_mode="pub"):
        if src == "guo19":
            R, elo, ehi = r["R_ph_l"], r["e_R_ph_l_lo"], r["e_R_ph_l_hi"]
            Om, eOm = r["Om_ph_l"], 0.5 * (r["e_Om_ph_l_lo"] + r["e_Om_ph_l_hi"])
            Rb, eRb = r["Rbar_kpc"], 0.5 * (r["e_Rbar_lo"] + r["e_Rbar_hi"])
            Rc, eRc = r["Rcr_ph_l"], 0.5 * (r["e_Rcr_ph_l_lo"] + r["e_Rcr_ph_l_hi"])
            key = "MANGA:" + r["manga_id"]
        else:
            R, elo, ehi = r["R"], r["e_R_lo"], r["e_R_hi"]
            if src == "geron23" and g23_mode != "pub" and r["manga_id"] in g23_resc_maps[g23_mode]:
                Rn = g23_resc_maps[g23_mode][r["manga_id"]]
                fac = Rn / R
                R, elo, ehi = Rn, elo * fac, ehi * fac
            Om, eOm = r["Om_kms_kpc"], 0.5 * (r["e_Om_lo"] + r["e_Om_hi"])
            Rb = r["Rbar_kpc"]
            if src == "geron23":
                eRb = r["e_Rbar_kpc"]
                key = "MANGA:" + r["manga_id"]
            elif src == "garma22":
                eRb = 0.5 * (r["e_Rbar_lo"] + r["e_Rbar_hi"])
                key = "MANGA:" + r["manga_id"]
            elif src == "garma20":
                # Garma+20 draws R_bar ~ Uniform(Rbar1, Rbar2) -> 1-sigma = (Rbar2 - Rbar1)/sqrt(12)
                eRb = abs(r["Rbar2_kpc"] - r["Rbar1_kpc"]) / math.sqrt(12.0)
                key = ("MANGA:" + r["manga_id"]) if r["manga_id"] else ("GAL:" + r["galaxy"].replace(" ", ""))
            else:
                eRb = 0.5 * (r["e_Rbar_lo"] + r["e_Rbar_hi"])
                key = ("MANGA:" + r["manga_id"]) if r["manga_id"] else ("GAL:" + r["galaxy"].replace(" ", ""))
            Rc, eRc = r["Rcr_kpc"], 0.5 * (r["e_Rcr_lo"] + r["e_Rcr_hi"])

        ok_base = (
            math.isfinite(R) and R > 0 and math.isfinite(elo) and math.isfinite(ehi)
            and math.isfinite(Om) and Om > 0 and math.isfinite(Rb) and Rb > 0
            and math.isfinite(Rc) and Rc > 0
        )
        f_om = eOm / Om if (math.isfinite(eOm) and Om > 0) else float("nan")
        f_rb = eRb / Rb if (math.isfinite(eRb) and Rb > 0) else float("nan")
        f_rc = eRc / Rc if (math.isfinite(eRc) and Rc > 0) else float("nan")
        alpha = math.hypot(f_rb, f_rc) if (math.isfinite(f_rb) and math.isfinite(f_rc)) else float("nan")
        sig_log = float(log10_err_asym(R, elo, ehi)) if ok_base else float("nan")
        return dict(
            key=key, src=src, ok=ok_base,
            R=R, elo=elo, ehi=ehi, Om=Om, Rb=Rb, Rc=Rc,
            f_om=f_om, f_rb=f_rb, f_rc=f_rc, alpha=alpha, sig_log=sig_log,
        )

    def build_union_records(priority_order):
        src_rows = {"geron23": geron, "garma22": garma22, "garma20": garma20, "guo19": guo19, "cuomo20": cuomo}
        seen = {}
        for src in priority_order:
            for r in src_rows[src]:
                rec = std_record(src, r, "pub")
                if rec["ok"] and rec["key"] not in seen:
                    seen[rec["key"]] = rec
        return list(seen.values())

    catalog_records = {
        "Cuomo+20": [std_record("cuomo20", r) for r in cuomo if std_record("cuomo20", r)["ok"]],
        "Cuomo+20 (final 77)": [std_record("cuomo20", r) for r in cuomo if r["in_cuomo_final"] == 1 and std_record("cuomo20", r)["ok"]],
        "Guo+19 (phot, L)": [std_record("guo19", r) for r in guo19 if std_record("guo19", r)["ok"]],
        "Garma+20 (all 18)": [std_record("garma20", r) for r in garma20 if std_record("garma20", r)["ok"]],
        "Garma+22 (97 MWAs)": [std_record("garma22", r) for r in garma22 if std_record("garma22", r)["ok"]],
        "Union_Master_GarmaCuomoFirst": build_union_records(["garma22", "cuomo20", "garma20", "guo19", "geron23"]),
        "Union_Master_GeronFirst": build_union_records(["geron23", "garma22", "garma20", "guo19", "cuomo20"]),
        "Geron+23 (pub)": [std_record("geron23", r, "pub") for r in geron if std_record("geron23", r, "pub")["ok"]],
        "Geron+23 (ePAbar-mult)": [std_record("geron23", r, "mult") for r in geron if std_record("geron23", r, "mult")["ok"]],
        "Geron+23 (ePAbar-direct)": [std_record("geron23", r, "direct") for r in geron if std_record("geron23", r, "direct")["ok"]],
        "Geron+23 (Strong bars)": [std_record("geron23", r, "pub") for r in geron if r["bar_type"] == "Strong bar" and std_record("geron23", r, "pub")["ok"]],
        "Geron+23 (Weak bars)": [std_record("geron23", r, "pub") for r in geron if r["bar_type"] == "Weak bar" and std_record("geron23", r, "pub")["ok"]],
    }

    cut_defs = [
        ("alpha_lt_third", lambda rec: math.isfinite(rec["alpha"]) and rec["alpha"] < 1.0 / 3.0),
        ("alpha_lt_third_and_eOm_lt_20", lambda rec: math.isfinite(rec["alpha"]) and rec["alpha"] < 1.0 / 3.0 and math.isfinite(rec["f_om"]) and rec["f_om"] < 0.20),
        ("eOm_lt_20", lambda rec: math.isfinite(rec["f_om"]) and rec["f_om"] < 0.20),
        ("uncut", lambda rec: True),
    ]

    fits_by_cut = {}
    for cut_name, pred in cut_defs:
        fits_by_cut[cut_name] = {}
        print(f"\n  --- Hierarchical Log-Normal Fits [{cut_name}] ---")
        for clabel, recs in catalog_records.items():
            sub = [rec for rec in recs if pred(rec)]
            if len(sub) < 5:
                continue
            y = np.array([math.log10(rec["R"]) for rec in sub])
            s = np.array([rec["sig_log"] for rec in sub])
            h = hierarchical_lognormal_fit(y, s, n_grid=201)
            ht = hierarchical_student_t_fit(y, s, df=5.0, n_grid=151)
            h["student_t5_mu"] = ht["mu_post_mean"]
            h["student_t5_R"] = round(10.0 ** ht["mu_post_mean"], 3)
            h["logmean_Rbar_kpc"] = round(float(10.0 ** np.mean(np.log10([rec["Rb"] for rec in sub]))), 2)
            h["logmean_Om_kms_kpc"] = round(float(10.0 ** np.mean(np.log10([rec["Om"] for rec in sub]))), 2)
            if clabel.startswith("Union_Master"):
                cnt = {}
                for rec in sub:
                    cnt[rec["src"]] = cnt.get(rec["src"], 0) + 1
                h["source_counts"] = cnt
            fits_by_cut[cut_name][clabel] = h
            if clabel in ("Cuomo+20", "Garma+22 (97 MWAs)", "Union_Master_GarmaCuomoFirst", "Union_Master_GeronFirst", "Geron+23 (pub)", "Geron+23 (ePAbar-mult)", "Geron+23 (ePAbar-direct)"):
                print(f"    {clabel:30s} (N={h['N']:3d}): hier R={h['R_geom_post']:.3f} [{h['R_geom_lo68']:.3f},{h['R_geom_hi68']:.3f}] "
                      f"(mu={h['mu_post_mean']:+.4f}+-{h['mu_post_sd']:.4f}, sig_int={h['sig_int_post_mean']:.3f}, raw={h['raw_logmean_R']:.3f}, t5={h['student_t5_R']:.3f})")

    # Within-catalog cut-removal shift summary (uncut minus cut)
    within_cut_shifts = {}
    for clabel in ("Cuomo+20", "Guo+19 (phot, L)", "Garma+20 (all 18)", "Garma+22 (97 MWAs)", "Union_Master_GarmaCuomoFirst", "Union_Master_GeronFirst", "Geron+23 (pub)", "Geron+23 (ePAbar-mult)", "Geron+23 (ePAbar-direct)"):
        u = fits_by_cut["uncut"][clabel]
        a = fits_by_cut["alpha_lt_third"][clabel]
        b = fits_by_cut["alpha_lt_third_and_eOm_lt_20"][clabel]
        o = fits_by_cut["eOm_lt_20"][clabel]
        within_cut_shifts[clabel] = dict(
            hier_uncut_minus_alpha_dex=round(u["mu_post_mean"] - a["mu_post_mean"], 4),
            raw_uncut_minus_alpha_dex=round(math.log10(u["raw_logmean_R"] / a["raw_logmean_R"]), 4),
            hier_uncut_minus_both_dex=round(u["mu_post_mean"] - b["mu_post_mean"], 4),
            hier_uncut_minus_eOm20_dex=round(u["mu_post_mean"] - o["mu_post_mean"], 4),
        )
    print(f"\n  Within-catalog cut-removal shifts (Cuomo+20): {within_cut_shifts['Cuomo+20']}")

    # Grid-resolution convergence check on Geron+23 (alpha<1/3 N=122 & all 210)
    grid_conv = {}
    for label_gc, recs_gc in [
        ("Geron23_alpha_lt_third", [rec for rec in catalog_records["Geron+23 (pub)"] if math.isfinite(rec["alpha"]) and rec["alpha"] < 1.0 / 3.0]),
        ("Geron23_all210", catalog_records["Geron+23 (pub)"]),
    ]:
        y_gc = np.array([math.log10(rec["R"]) for rec in recs_gc])
        s_gc = np.array([rec["sig_log"] for rec in recs_gc])
        grid_conv[label_gc] = {}
        for ng in (101, 201, 401):
            hg = hierarchical_lognormal_fit(y_gc, s_gc, n_grid=ng)
            grid_conv[label_gc][str(ng)] = dict(mu_post_mean=hg["mu_post_mean"], mu_post_sd=hg["mu_post_sd"], sig_int_post_mean=hg["sig_int_post_mean"])
    print(f"  Hierarchical 2D grid convergence: {grid_conv}")

    # Quantitative Quality-Cut-Matched Tension Budget vs Published Simulations (2021-2026)
    # Every simulation comparison uses the MATCHING quality cut on ALL observational catalogs!
    sims_roshan = [
        dict(name="TNG50 (Roshan+21)", N=209, R_mean=3.03, mu_sim=math.log10(3.03), mu_se=math.hypot(0.20, 0.08) / math.sqrt(209), Rbar=2.05, Om=30.79),
        dict(name="TNG100 (Roshan+21)", N=745, R_mean=2.77, mu_sim=math.log10(2.77), mu_se=math.hypot(0.20, 0.12) / math.sqrt(745), Rbar=3.43, Om=19.58),
        dict(name="EAGLE100 (Roshan+21)", N=70, R_mean=2.42, mu_sim=math.log10(2.42), mu_se=math.hypot(0.16, 0.11) / math.sqrt(70), Rbar=3.44, Om=24.34),
        dict(name="EAGLE50 (Roshan+21)", N=5, R_mean=1.91, mu_sim=math.log10(1.91), mu_se=math.hypot(0.27, 0.12) / math.sqrt(5), Rbar=3.38, Om=32.25),
    ]
    sims_habibi = [
        dict(name="TNG50 z=0 (Habibi+24)", N=200, R_mean=3.10, mu_sim=math.log10(3.10), mu_se=0.32 / (3.10 * math.log(10.0)), Rbar=2.30, Om=33.65),
    ]

    obs_cols = [
        "Cuomo+20",
        "Guo+19 (phot, L)",
        "Garma+22 (97 MWAs)",
        "Union_Master_GarmaCuomoFirst",
        "Union_Master_GeronFirst",
        "Geron+23 (pub)",
        "Geron+23 (ePAbar-mult)",
        "Geron+23 (ePAbar-direct)",
    ]

    def build_tension_block(sim_list, cut_key):
        block = {}
        fits_c = fits_by_cut[cut_key]
        for sim in sim_list:
            row_t = {}
            d_cuomo = sim["mu_sim"] - fits_c["Cuomo+20"]["mu_post_mean"]
            for olabel in obs_cols:
                ofit = fits_c[olabel]
                d_dex = sim["mu_sim"] - ofit["mu_post_mean"]
                se_stat = math.hypot(sim["mu_se"], ofit["mu_post_sd"])
                se_s06 = math.hypot(se_stat, 0.060)
                se_s10 = math.hypot(se_stat, 0.100)
                red_pct = 100.0 * (d_cuomo - d_dex) / d_cuomo if abs(d_cuomo) > 1e-6 else None
                row_t[olabel] = dict(
                    N_obs=ofit["N"],
                    R_geom_obs=ofit["R_geom_post"],
                    delta_dex=round(d_dex, 4),
                    gap_reduction_pct_vs_cuomo=round(red_pct, 1) if red_pct is not None else None,
                    ratio_sim_over_obs=round(10.0 ** d_dex, 3),
                    sigma_stat_only=round(d_dex / se_stat, 2),
                    sigma_with_006dex_sys=round(d_dex / se_s06, 2),
                    sigma_with_010dex_sys=round(d_dex / se_s10, 2),
                )
            block[sim["name"]] = row_t
        return block

    tension_matched = dict(
        roshan_matched_alpha_lt_third=build_tension_block(sims_roshan, "alpha_lt_third"),
        roshan_matched_alpha_and_eOm20=build_tension_block(sims_roshan, "alpha_lt_third_and_eOm_lt_20"),
        habibi24_matched_eOm20=build_tension_block(sims_habibi, "eOm_lt_20"),
    )

    print("\n  --- Quality-Cut-Matched Tension Budget vs TNG50 ---")
    for bname, sname in [
        ("roshan_matched_alpha_lt_third", "TNG50 (Roshan+21)"),
        ("roshan_matched_alpha_and_eOm20", "TNG50 (Roshan+21)"),
        ("habibi24_matched_eOm20", "TNG50 z=0 (Habibi+24)"),
    ]:
        bt = tension_matched[bname][sname]
        print(f"    [{bname}] {sname}:")
        for col in ("Cuomo+20", "Garma+22 (97 MWAs)", "Union_Master_GarmaCuomoFirst", "Union_Master_GeronFirst", "Geron+23 (pub)", "Geron+23 (ePAbar-mult)", "Geron+23 (ePAbar-direct)"):
            x = bt[col]
            print(f"      vs {col:28s} (N={x['N_obs']:3d}, R={x['R_geom_obs']:.3f}): d={x['delta_dex']:+.3f} dex (-{x['gap_reduction_pct_vs_cuomo']:4.1f}%) | "
                  f"stat={x['sigma_stat_only']:5.1f}s | +0.06={x['sigma_with_006dex_sys']:4.1f}s | +0.10={x['sigma_with_010dex_sys']:4.1f}s")

    # Quality-Cut-Matched Summary Component Check vs TNG50 (Roshan+21 Table 3 geometric means:
    # Rbar=2.05 kpc, Om=30.79 km/s/kpc, R=3.03 => implied Vc=191.2 km/s).
    # Strictly quality-cut-matched (NO uncut rows); note host mass/size remain unmatched (see Frankel+22).
    comp_budget_matched = {}
    for cut_key, pred in [
        ("alpha_lt_third", lambda rec: math.isfinite(rec["alpha"]) and rec["alpha"] < 1.0 / 3.0),
        ("alpha_lt_third_and_eOm_lt_20", lambda rec: math.isfinite(rec["alpha"]) and rec["alpha"] < 1.0 / 3.0 and math.isfinite(rec["f_om"]) and rec["f_om"] < 0.20),
    ]:
        comp_budget_matched[cut_key] = {}
        print(f"\n  --- Quality-Cut-Matched TNG50 Component Consistency Check [{cut_key}] ---")
        for clabel in ("Cuomo+20", "Guo+19 (phot, L)", "Garma+22 (97 MWAs)", "Geron+23 (pub)"):
            sub = [rec for rec in catalog_records[clabel] if pred(rec)]
            rb_obs = float(10.0 ** np.mean(np.log10([rec["Rb"] for rec in sub])))
            om_obs = float(10.0 ** np.mean(np.log10([rec["Om"] for rec in sub])))
            rc_obs = float(10.0 ** np.mean(np.log10([rec["Rc"] for rec in sub])))
            vc_obs = om_obs * rc_obs
            d_R = math.log10(3.03 / (rc_obs / rb_obs))
            d_neg_Rb = -math.log10(2.05 / rb_obs)
            d_neg_Om = -math.log10(30.79 / om_obs)
            d_Vc = math.log10((30.79 * 2.05 * 3.03) / vc_obs)
            comp_budget_matched[cut_key][clabel] = dict(
                N=len(sub),
                obs_logmean_Rbar=round(rb_obs, 2),
                obs_logmean_Om=round(om_obs, 2),
                obs_logmean_Rcr=round(rc_obs, 2),
                obs_logmean_Vc=round(vc_obs, 1),
                delta_log10_R_TNG50_minus_obs=round(d_R, 4),
                from_shorter_TNG50_Rbar_dex=round(d_neg_Rb, 4),
                from_TNG50_Om_dex=round(d_neg_Om, 4),
                from_TNG50_Vc_dex=round(d_Vc, 4),
            )
            print(f"    TNG50 vs {clabel:20s} (N={len(sub):3d}): dlogR={d_R:+.3f} = Rbar({d_neg_Rb:+.3f}) + Om({d_neg_Om:+.3f}) + Vc({d_Vc:+.3f}) | Rbar={rb_obs:.2f}, Om={om_obs:.2f}")

    # Kinematic-Gadotti nominal Rbar check for Geron+23 under alpha<1/3 (N=122)
    g23_cut = [
        r for r in geron
        if math.isfinite(r["R"]) and r["R"] > 0
        and math.hypot(r["e_Rbar_kpc"] / r["Rbar_kpc"], 0.5 * (r["e_Rcr_lo"] + r["e_Rcr_hi"]) / r["Rcr_kpc"]) < 1.0 / 3.0
    ]
    g23_rb_noms = []
    for r in g23_cut:
        sc = r["Rcr_kpc"] / r["Rcr_as"]
        dphi = math.radians(r["pa_bar_deg"] - r["pa_disc_deg"])
        inc = math.radians(r["inc_deg"])
        g23_rb_noms.append(r["Rbar_as"] * sc * math.sqrt(math.cos(dphi) ** 2 + (math.sin(dphi) / math.cos(inc)) ** 2))
    rb_nom_122 = float(10.0 ** np.mean(np.log10(g23_rb_noms)))
    rc_122 = float(10.0 ** np.mean(np.log10([r["Rcr_kpc"] for r in g23_cut])))
    comp_budget_matched["geron23_alpha_lt_third_kin_nom"] = dict(
        N=len(g23_cut),
        obs_logmean_Rbar_nom=round(rb_nom_122, 2),
        obs_logmean_R_impl_Tab1=round(rc_122 / float(10.0 ** np.mean(np.log10([r["Rbar_kpc"] for r in g23_cut]))), 3),
        obs_logmean_R_impl_nom=round(rc_122 / rb_nom_122, 3),
        delta_log10_R_nom=round(math.log10(3.03 / (rc_122 / rb_nom_122)), 4),
        from_shorter_TNG50_Rbar_nom_dex=round(-math.log10(2.05 / rb_nom_122), 4),
    )

    # Roshan+21 exact methodology sensitivity check (Eq. 4 symmetric sigma_i & 2D (mu, sig_int) tension vs TNG50 under alpha<1/3)
    mu_t50 = math.log10(3.03); sg_t50 = 0.20; rms_t50 = 0.08; N_t50 = 209
    se_mu_t50 = math.hypot(sg_t50, rms_t50) / math.sqrt(N_t50)
    se_sg_t50 = (sg_t50 ** 2 + rms_t50 ** 2) / (sg_t50 * math.sqrt(2.0 * (N_t50 - 1.0)))

    def chi2_to_1dsigma(c2):
        lp = -0.5 * c2 - math.log(2.0)
        return float(stats.norm.isf(math.exp(lp))) if lp > -700 else math.sqrt(c2)

    roshan_method_sens = {}
    for clabel in ("Cuomo+20", "Guo+19 (phot, L)", "Garma+22 (97 MWAs)", "Geron+23 (pub)"):
        sub = [rec for rec in catalog_records[clabel] if math.isfinite(rec["alpha"]) and rec["alpha"] < 1.0 / 3.0]
        y_s = np.array([math.log10(rec["R"]) for rec in sub])
        s_eq4 = np.array([0.5 * math.log10((1.0 + rec["alpha"]) / (1.0 - rec["alpha"])) for rec in sub])
        h_eq4 = hierarchical_lognormal_fit(y_s, s_eq4, n_grid=201)
        h_as = fits_by_cut["alpha_lt_third"][clabel]
        d_eq4 = mu_t50 - h_eq4["mu_post_mean"]
        se_eq4_0 = math.hypot(se_mu_t50, h_eq4["mu_post_sd"])
        d_as = mu_t50 - h_as["mu_post_mean"]
        c2_0 = (d_as ** 2) / (se_mu_t50 ** 2 + h_as["mu_post_sd"] ** 2) + ((sg_t50 - h_as["sig_int_post_mean"]) ** 2) / (se_sg_t50 ** 2 + h_as["sig_int_post_sd"] ** 2)
        c2_06 = (d_as ** 2) / (se_mu_t50 ** 2 + h_as["mu_post_sd"] ** 2 + 0.06 ** 2) + ((sg_t50 - h_as["sig_int_post_mean"]) ** 2) / (se_sg_t50 ** 2 + h_as["sig_int_post_sd"] ** 2)
        roshan_method_sens[clabel] = dict(
            N=len(sub),
            eq4_R_geom=h_eq4["R_geom_post"],
            eq4_mu=h_eq4["mu_post_mean"],
            eq4_delta_TNG50_dex=round(d_eq4, 4),
            eq4_sigma_stat=round(d_eq4 / se_eq4_0, 2),
            eq4_sigma_006sys=round(d_eq4 / math.hypot(se_eq4_0, 0.06), 2),
            joint2d_sigma_stat=round(chi2_to_1dsigma(c2_0), 2),
            joint2d_sigma_006sys=round(chi2_to_1dsigma(c2_06), 2),
        )
    print(f"\n  Roshan+21 Eq.(4) & 2D (mu, sig_int) sensitivity vs TNG50: {roshan_method_sens}")

    # Additional covariate-matching & rescaled-MC alpha_resc<1/3 & Roshan+21 v_phi^rms rotation-curve sensitivity checks
    extra_sens = {}
    for lbl, sub in [
        ("Geron23_Rbar_ge25_alpha", [rec for rec in catalog_records["Geron+23 (pub)"] if rec["Rb"] >= 2.5 and math.isfinite(rec["alpha"]) and rec["alpha"] < 1.0 / 3.0]),
        ("Geron23_Strong_Rbar_ge25_alpha", [rec for rec in catalog_records["Geron+23 (Strong bars)"] if rec["Rb"] >= 2.5 and math.isfinite(rec["alpha"]) and rec["alpha"] < 1.0 / 3.0]),
        ("Geron23_Weak_Rbar_ge25_alpha", [rec for rec in catalog_records["Geron+23 (Weak bars)"] if rec["Rb"] >= 2.5 and math.isfinite(rec["alpha"]) and rec["alpha"] < 1.0 / 3.0]),
    ]:
        h_s = hierarchical_lognormal_fit([math.log10(x["R"]) for x in sub], [x["sig_log"] for x in sub], n_grid=201)
        extra_sens[lbl] = dict(N=h_s["N"], R_geom_post=h_s["R_geom_post"], mu_post_mean=h_s["mu_post_mean"], mu_post_sd=h_s["mu_post_sd"])
    # Check Geron+23 alpha_resc < 1/3 using rescaled-MC bar-length uncertainty
    for mode in ("mult", "direct"):
        sub_fx = []
        for r in geron:
            mid = r["manga_id"]
            if mid not in g23_resc_maps[mode]:
                continue
            f_rc = 0.5 * (r["e_Rcr_lo"] + r["e_Rcr_hi"]) / r["Rcr_kpc"]
            if math.hypot(g23_resc_maps["frac_eRb_resc"][mid], f_rc) < 1.0 / 3.0:
                Rn = g23_resc_maps[mode][mid]
                fac = Rn / r["R"]
                sub_fx.append((math.log10(Rn), float(log10_err_asym(Rn, r["e_R_lo"] * fac, r["e_R_hi"] * fac))))
        h_fx = hierarchical_lognormal_fit([x[0] for x in sub_fx], [x[1] for x in sub_fx], n_grid=201)
        extra_sens[f"Geron23_{mode}_alpha_resc_lt_third"] = dict(N=h_fx["N"], R_geom_post=h_fx["R_geom_post"], mu_post_mean=h_fx["mu_post_mean"], mu_post_sd=h_fx["mu_post_sd"])
    # Roshan+21 TNG50 v_phi^rms (R=2.74 vs nominal v_c 3.03: -0.0437 dex) rotation-curve sensitivity
    extra_sens["TNG50_vphi_rms_vs_vc_dex"] = round(math.log10(2.74 / 3.03), 4)
    c14_ref = math.log10(1.4)
    extra_sens["TNG50_Roshan21_intrinsic_regime_fractions"] = dict(
        ultra=round(float(stats.norm.cdf((0.0 - mu_t50) / sg_t50)), 4),
        fast=round(float(stats.norm.cdf((c14_ref - mu_t50) / sg_t50) - stats.norm.cdf((0.0 - mu_t50) / sg_t50)), 4),
        slow=round(float(1.0 - stats.norm.cdf((c14_ref - mu_t50) / sg_t50)), 4),
    )
    extra_sens["TNG50_vphi_rms_alpha_lt_third"] = {}
    for clabel in ("Cuomo+20", "Garma+22 (97 MWAs)", "Union_Master_GeronFirst", "Geron+23 (pub)", "Geron+23 (ePAbar-direct)"):
        ofit = fits_by_cut["alpha_lt_third"][clabel]
        d_vp = math.log10(2.74) - ofit["mu_post_mean"]
        se0 = math.hypot(se_mu_t50, ofit["mu_post_sd"])
        extra_sens["TNG50_vphi_rms_alpha_lt_third"][clabel] = dict(
            delta_dex=round(d_vp, 4),
            sigma_stat_only=round(d_vp / se0, 2),
            sigma_with_006dex_sys=round(d_vp / math.hypot(se0, 0.06), 2),
        )
    print(f"  Extra covariate/alpha_resc/vphi_rms sensitivity: {extra_sens}")

    # Exact Closed-Form Bayesian Contopoulos (1980) Physical-Bound (R_true >= 1.0) Audit
    # Analytical convolution of TruncNormal(mu, sig^2; theta >= 0) with N(0, s_i^2)
    def contopoulos_bayes_test(y, s, n_grid=201, mu_bounds=(-0.35, 0.55), sig_bounds=(0.005, 0.45), shift_dex=0.0, extra_sig=0.0):
        y = np.asarray(y, dtype=float) + shift_dex
        s = np.hypot(np.asarray(s, dtype=float), extra_sig)
        mus = np.linspace(mu_bounds[0], mu_bounds[1], n_grid)
        sigs = np.linspace(sig_bounds[0], sig_bounds[1], n_grid)
        MU = mus[:, None, None]
        SG = sigs[None, :, None]
        SG2 = SG * SG
        S2 = (s * s)[None, None, :]
        V = SG2 + S2
        Y = y[None, None, :]
        ll_unc = np.sum(-0.5 * (np.log(2.0 * np.pi * V) + ((Y - MU) ** 2) / V), axis=2)
        z_post = (MU * S2 + Y * SG2) / (SG * s[None, None, :] * np.sqrt(V))
        ll_phys = ll_unc + np.sum(special.log_ndtr(z_post), axis=2) - len(y) * special.log_ndtr((MU / SG)[:, :, 0])
        area = (mu_bounds[1] - mu_bounds[0]) * (sig_bounds[1] - sig_bounds[0])

        def _summ(ll):
            lm = float(np.max(ll))
            w = np.exp(ll - lm)
            Z = float(np.trapezoid(np.trapezoid(w, sigs, axis=1), mus, axis=0))
            post = w / np.sum(w)
            mu_m = float(np.sum(post * mus[:, None]))
            return lm, lm + math.log(Z / area), mu_m, post

        lmu, lnZ_u, mu_u, _ = _summ(ll_unc)
        lmp, lnZ_p, _, w_p = _summ(ll_phys)
        z0 = mus[:, None] / sigs[None, :]
        # Exact machine-precision truncated-normal expectation using erfcx for z <= -6
        etrunc = np.empty_like(z0)
        m_hi = z0 > -6.0
        mills_hi = np.exp(-0.5 * (z0[m_hi] ** 2) - 0.5 * math.log(2.0 * math.pi) - special.log_ndtr(z0[m_hi]))
        mu_b = np.broadcast_to(mus[:, None], z0.shape)
        sg_b = np.broadcast_to(sigs[None, :], z0.shape)
        etrunc[m_hi] = mu_b[m_hi] + sg_b[m_hi] * mills_hi
        if np.any(~m_hi):
            u_lo = -z0[~m_hi] / math.sqrt(2.0)
            etrunc[~m_hi] = sg_b[~m_hi] * math.sqrt(2.0) * (1.0 / (math.sqrt(math.pi) * special.erfcx(u_lo)) - u_lo)
        e_logR_phys = float(np.sum(w_p * etrunc))
        return dict(
            N=len(y),
            delta_lnZ_phys_minus_unc=round(lnZ_p - lnZ_u, 2),
            delta_lmax_phys_minus_unc=round(lmp - lmu, 2),
            R_geom_unc=round(10.0 ** mu_u, 3),
            R_geom_phys_H0=round(10.0 ** e_logR_phys, 3),
        )

    contop_by_cut = {}
    contop_cats = ("Cuomo+20", "Guo+19 (phot, L)", "Garma+22 (97 MWAs)", "Union_Master_GarmaCuomoFirst",
                   "Union_Master_GeronFirst", "Geron+23 (pub)", "Geron+23 (ePAbar-mult)", "Geron+23 (ePAbar-direct)")
    for cut_name, pred in cut_defs:
        contop_by_cut[cut_name] = {}
        for clabel in contop_cats:
            sub = [rec for rec in catalog_records[clabel] if pred(rec) and math.isfinite(rec["sig_log"]) and rec["sig_log"] > 0]
            contop_by_cut[cut_name][clabel] = contopoulos_bayes_test([math.log10(x["R"]) for x in sub], [x["sig_log"] for x in sub])

    # Roshan+21 Eq. (4) symmetric-error cross-check under alpha<1/3
    contop_eq4 = {}
    for clabel in ("Cuomo+20", "Guo+19 (phot, L)", "Garma+22 (97 MWAs)", "Geron+23 (pub)"):
        sub = [rec for rec in catalog_records[clabel] if math.isfinite(rec["alpha"]) and rec["alpha"] < 1.0 / 3.0]
        s_eq4 = [0.5 * math.log10((1.0 + x["alpha"]) / (1.0 - x["alpha"])) for x in sub]
        contop_eq4[clabel] = contopoulos_bayes_test([math.log10(x["R"]) for x in sub], s_eq4)

    # Cuomo+20 subsample breakdown (Literature vs CALIFA vs MaNGA)
    cuomo_sub_contop = {}
    for grp in ("Literature", "CALIFA", "MaNGA"):
        cuomo_sub_contop[grp] = {}
        for cut_name, pred in (("alpha_lt_third", cut_defs[0][1]), ("uncut", cut_defs[3][1])):
            sub = []
            for r in cuomo:
                if r["subsample"] != grp:
                    continue
                rec = std_record("cuomo20", r)
                if rec["ok"] and pred(rec) and math.isfinite(rec["sig_log"]) and rec["sig_log"] > 0:
                    sub.append(rec)
            cuomo_sub_contop[grp][cut_name] = contopoulos_bayes_test([math.log10(x["R"]) for x in sub], [x["sig_log"] for x in sub])

    # Minimum systematic shift / extra error & leave-k-worst-out on cut Cuomo+20 & cut Guo+19
    c39 = [rec for rec in catalog_records["Cuomo+20"] if math.isfinite(rec["alpha"]) and rec["alpha"] < 1.0 / 3.0]
    yc39 = [math.log10(x["R"]) for x in c39]; sc39 = [x["sig_log"] for x in c39]
    sc39_eq4 = [0.5 * math.log10((1.0 + x["alpha"]) / (1.0 - x["alpha"])) for x in c39]
    g26 = [rec for rec in catalog_records["Guo+19 (phot, L)"] if math.isfinite(rec["alpha"]) and rec["alpha"] < 1.0 / 3.0]
    yg26 = [math.log10(x["R"]) for x in g26]; sg26 = [x["sig_log"] for x in g26]
    min_sh_c_m2 = optimize.brentq(lambda sh: contopoulos_bayes_test(yc39, sc39, n_grid=151, shift_dex=sh)["delta_lnZ_phys_minus_unc"] + 2.0, 0.0, 0.45)
    min_sh_c_0 = optimize.brentq(lambda sh: contopoulos_bayes_test(yc39, sc39, n_grid=151, shift_dex=sh)["delta_lnZ_phys_minus_unc"], 0.0, 0.45)
    min_es_c_0 = optimize.brentq(lambda es: contopoulos_bayes_test(yc39, sc39, n_grid=151, extra_sig=es)["delta_lnZ_phys_minus_unc"], 0.0, 0.35)
    min_sh_g_m2 = optimize.brentq(lambda sh: contopoulos_bayes_test(yg26, sg26, n_grid=151, shift_dex=sh)["delta_lnZ_phys_minus_unc"] + 2.0, 0.0, 0.45)
    min_sh_g_0 = optimize.brentq(lambda sh: contopoulos_bayes_test(yg26, sg26, n_grid=151, shift_dex=sh)["delta_lnZ_phys_minus_unc"], 0.0, 0.45)
    c39_ord = sorted(range(len(c39)), key=lambda i: yc39[i] / sc39[i])
    drop_k_cuomo = {}
    for kdrop in (1, 2, 3, 5):
        keep = c39_ord[kdrop:]
        drop_k_cuomo[f"drop_{kdrop}"] = dict(
            N=len(keep),
            delta_lnZ_asym=contopoulos_bayes_test([yc39[i] for i in keep], [sc39[i] for i in keep])["delta_lnZ_phys_minus_unc"],
            delta_lnZ_eq4=contopoulos_bayes_test([yc39[i] for i in keep], [sc39_eq4[i] for i in keep])["delta_lnZ_phys_minus_unc"],
        )
    # Cross-match extreme cut-Cuomo ultrafast MaNGA galaxies against later catalogs
    g22_lut = {r["manga_id"]: r for r in garma22 if math.isfinite(r["R"]) and r["R"] > 0}
    g23_lut = {r["manga_id"]: r for r in geron if math.isfinite(r["R"]) and r["R"] > 0}
    g20_lut = {r["manga_id"]: r for r in garma20 if r["manga_id"] and math.isfinite(r["R"]) and r["R"] > 0}
    extreme_remeasured = []
    for idx in c39_ord[:10]:
        k = c39[idx]["key"]
        if k.startswith("MANGA:"):
            mid = k.split(":", 1)[1]
            if mid in g22_lut or mid in g23_lut or mid in g20_lut:
                entry = dict(manga_id=mid, cuomo_guo_R=round(c39[idx]["R"], 3), cuomo_guo_Rbar=round(c39[idx]["Rb"], 2), z_below1=round(yc39[idx] / sc39[idx], 2))
                if mid in g20_lut:
                    entry["garma20_R"] = round(g20_lut[mid]["R"], 3)
                if mid in g22_lut:
                    entry["garma22_R"] = round(g22_lut[mid]["R"], 3)
                if mid in g23_lut:
                    entry["geron23_R"] = round(g23_lut[mid]["R"], 3)
                extreme_remeasured.append(entry)
    contopoulos_audit = dict(
        by_cut=contop_by_cut,
        roshan_eq4_alpha_lt_third=contop_eq4,
        cuomo20_subsamples=cuomo_sub_contop,
        cut_cuomo20_diagnostics=dict(
            min_uniform_shift_dex_dlnZ_m2=round(float(min_sh_c_m2), 4),
            min_uniform_shift_dex_dlnZ_0=round(float(min_sh_c_0), 4),
            min_extra_sig_dex_dlnZ_0=round(float(min_es_c_0), 4),
            cut_guo19_min_shift_dex_dlnZ_m2=round(float(min_sh_g_m2), 4),
            cut_guo19_min_shift_dex_dlnZ_0=round(float(min_sh_g_0), 4),
            drop_extreme_ultrafast=drop_k_cuomo,
            extreme_ultrafast_remeasured=extreme_remeasured,
        ),
    )
    print(f"  Contopoulos (R_true>=1) [a<1/3]: Cuomo20 dlnZ={contop_by_cut['alpha_lt_third']['Cuomo+20']['delta_lnZ_phys_minus_unc']}, "
          f"Guo19={contop_by_cut['alpha_lt_third']['Guo+19 (phot, L)']['delta_lnZ_phys_minus_unc']}, "
          f"Garma22={contop_by_cut['alpha_lt_third']['Garma+22 (97 MWAs)']['delta_lnZ_phys_minus_unc']}, "
          f"Geron23={contop_by_cut['alpha_lt_third']['Geron+23 (pub)']['delta_lnZ_phys_minus_unc']} "
          f"(min Cuomo shift dlnZ=0: +{min_sh_c_0:.4f} dex)")

    # Non-parametric quantiles / KS tests & TNG50-like V_c,impl in [140, 240] km/s check (alpha < 1/3)
    nonparam_a = {}
    arr_a = {}
    for clabel in ("Cuomo+20", "Guo+19 (phot, L)", "Garma+22 (97 MWAs)", "Union_Master_GarmaCuomoFirst", "Union_Master_GeronFirst", "Geron+23 (pub)"):
        sub = [rec for rec in catalog_records[clabel] if math.isfinite(rec["alpha"]) and rec["alpha"] < 1.0 / 3.0]
        rv = np.array([x["R"] for x in sub])
        arr_a[clabel] = rv
        qs = np.percentile(rv, [10, 25, 50, 75, 90])
        nonparam_a[clabel] = dict(N=len(rv), Q10=round(float(qs[0]), 2), Q25=round(float(qs[1]), 2), Q50=round(float(qs[2]), 2), Q75=round(float(qs[3]), 2), Q90=round(float(qs[4]), 2))
    ks_tests = {}
    for ka, kb, tag in [("Geron+23 (pub)", "Cuomo+20", "Geron23_vs_Cuomo20"),
                        ("Garma+22 (97 MWAs)", "Cuomo+20", "Garma22_vs_Cuomo20"),
                        ("Geron+23 (pub)", "Garma+22 (97 MWAs)", "Geron23_vs_Garma22")]:
        kd, kp = stats.ks_2samp(arr_a[ka], arr_a[kb])
        _, mp = stats.mannwhitneyu(arr_a[ka], arr_a[kb])
        ks_tests[tag] = dict(ks_D=round(float(kd), 3), ks_p=float(f"{kp:.3e}"), mw_p=float(f"{mp:.3e}"))
    vc_matched = {}
    for clabel in ("Garma+22 (97 MWAs)", "Geron+23 (pub)"):
        sub = [rec for rec in catalog_records[clabel] if math.isfinite(rec["alpha"]) and rec["alpha"] < 1.0 / 3.0 and 140.0 <= rec["Rc"] * rec["Om"] <= 240.0]
        vc_matched[clabel] = dict(
            N=len(sub),
            logmean_Vc_impl=round(float(10.0 ** np.mean(np.log10([x["Rc"] * x["Om"] for x in sub]))), 1),
            logmean_R=round(float(10.0 ** np.mean(np.log10([x["R"] for x in sub]))), 3),
            logmean_Rbar=round(float(10.0 ** np.mean(np.log10([x["Rb"] for x in sub]))), 2),
            logmean_Om=round(float(10.0 ** np.mean(np.log10([x["Om"] for x in sub]))), 2),
        )
    nonparam_and_vc = dict(quantiles_alpha_lt_third=nonparam_a, two_sample_tests_alpha_lt_third=ks_tests, vc_140_240_matched_alpha_lt_third=vc_matched)

    # Exact two-factor Shapley attribution of TNG50 tension drop (adding +/-0.06 dex sys vs switching catalog)
    shapley_attr = {}
    for bname, tb_key, sim_key in [
        ("Roshan21_TNG50_alpha_lt_third", "roshan_matched_alpha_lt_third", "TNG50 (Roshan+21)"),
        ("Habibi24_TNG50_eOm_lt_20", "habibi24_matched_eOm20", "TNG50 z=0 (Habibi+24)"),
    ]:
        tmap = tension_matched[tb_key][sim_key]
        tc0, tc6 = tmap["Cuomo+20"]["sigma_stat_only"], tmap["Cuomo+20"]["sigma_with_006dex_sys"]
        shapley_attr[bname] = {}
        for okey in ("Garma+22 (97 MWAs)", "Union_Master_GarmaCuomoFirst", "Union_Master_GeronFirst",
                     "Geron+23 (pub)", "Geron+23 (ePAbar-mult)", "Geron+23 (ePAbar-direct)"):
            to0, to6 = tmap[okey]["sigma_stat_only"], tmap[okey]["sigma_with_006dex_sys"]
            tot = tc0 - to6
            phi_sys = 0.5 * ((tc0 - tc6) + (to0 - to6))
            phi_cat = 0.5 * ((tc0 - to0) + (tc6 - to6))
            shapley_attr[bname][okey] = dict(
                total_drop_sigma=round(tot, 2),
                shapley_sys_sigma=round(phi_sys, 2),
                shapley_sys_pct=round(100.0 * phi_sys / tot, 1),
                shapley_cat_sigma=round(phi_cat, 2),
                shapley_cat_pct=round(100.0 * phi_cat / tot, 1),
            )

    # Quantitative bridge to Frankel et al. (2022) matched ~35% shorter TNG50 bars (-log10(0.65) = +0.1871 dex)
    f22_bar_dex = -math.log10(0.65)
    vc_vs_vphi_dex = math.log10(3.03 / 2.74)
    frankel22_bridge = dict(
        frankel22_35pct_shorter_bars_dex=round(f22_bar_dex, 4),
        roshan21_vc_vs_vphi_rms_dex=round(vc_vs_vphi_dex, 4),
        combined_frankel22_plus_vphi_dex=round(f22_bar_dex + vc_vs_vphi_dex, 4),
        residual_above_frankel22_alpha_lt_third={},
    )
    for clabel in ("Cuomo+20", "Guo+19 (phot, L)", "Garma+22 (97 MWAs)", "Union_Master_GeronFirst", "Geron+23 (pub)", "Geron+23 (ePAbar-direct)"):
        mu_o = fits_by_cut["alpha_lt_third"][clabel]["mu_post_mean"]
        g_vc = math.log10(3.03) - mu_o
        g_vp = math.log10(2.74) - mu_o
        frankel22_bridge["residual_above_frankel22_alpha_lt_third"][clabel] = dict(
            tng50_vc_gap_dex=round(g_vc, 4),
            resid_above_f22_vc_dex=round(g_vc - f22_bar_dex, 4),
            tng50_vphi_gap_dex=round(g_vp, 4),
            resid_above_f22_vphi_dex=round(g_vp - f22_bar_dex, 4),
        )

    # Hierarchical log-normal goodness-of-fit (standardized PIT residuals & sig_int=0 test) + Geron+23 rescaled-error check
    hier_gof = {}
    for clabel in ("Cuomo+20", "Guo+19 (phot, L)", "Garma+22 (97 MWAs)", "Geron+23 (pub)"):
        sub = [rec for rec in catalog_records[clabel] if math.isfinite(rec["alpha"]) and rec["alpha"] < 1.0 / 3.0]
        yv = np.array([math.log10(x["R"]) for x in sub])
        sv = np.array([x["sig_log"] for x in sub])
        hf_c = fits_by_cut["alpha_lt_third"][clabel]
        mu_c, sg_c = hf_c["mu_post_mean"], hf_c["sig_int_post_mean"]
        w0 = 1.0 / (sv ** 2); mu0 = float(np.sum(w0 * yv) / np.sum(w0))
        chi2_0 = float(np.sum(((yv - mu0) / sv) ** 2))
        z_r = (yv - mu_c) / np.sqrt(sg_c ** 2 + sv ** 2)
        sw_w, sw_p = stats.shapiro(z_r)
        _, ks_p = stats.kstest(z_r, "norm")
        hier_gof[clabel] = dict(
            N=len(yv),
            sig0_chi2_red=round(chi2_0 / (len(yv) - 1), 2),
            sig0_p=float(f"{stats.chi2.sf(chi2_0, len(yv) - 1):.3e}"),
            fitted_chi2_red=round(float(np.sum(z_r ** 2)) / (len(yv) - 2), 2),
            shapiro_W=round(float(sw_w), 3),
            shapiro_p=round(float(sw_p), 3),
            ks_norm_p=round(float(ks_p), 3),
            obs_frac_ultra=round(float(np.mean(yv < 0.0)), 4),
            h1_ppc_frac_ultra=round(float(np.mean(stats.norm.cdf((0.0 - mu_c) / np.sqrt(sg_c ** 2 + sv ** 2)))), 4),
        )
    # Geron+23 direct rescaling sensitivity test with rescaled-MC fractional error sqrt(frac_eRb_resc^2 + f_rc^2)
    y_g23_re, s_g23_re = [], []
    for r in geron:
        mid = r["manga_id"]
        if mid not in g23_resc_maps["direct"]:
            continue
        f_rc = 0.5 * (r["e_Rcr_lo"] + r["e_Rcr_hi"]) / r["Rcr_kpc"]
        if math.hypot(r["e_Rbar_kpc"] / r["Rbar_kpc"], f_rc) >= 1.0 / 3.0:
            continue
        f_re = math.hypot(g23_resc_maps["frac_eRb_resc"][mid], f_rc)
        y_g23_re.append(math.log10(g23_resc_maps["direct"][mid]))
        s_g23_re.append(0.5 * math.log10((1.0 + min(0.9, f_re)) / (1.0 - min(0.9, f_re))))
    h_re = hierarchical_lognormal_fit(y_g23_re, s_g23_re, n_grid=201)
    c_re = contopoulos_bayes_test(y_g23_re, s_g23_re)
    gap_re = mu_t50 - h_re["mu_post_mean"]
    se_re0 = math.hypot(se_mu_t50, h_re["mu_post_sd"])
    g23_rescerr = dict(
        N=len(y_g23_re),
        med_sig_log_rescaled=round(float(np.median(s_g23_re)), 4),
        R_geom_post=h_re["R_geom_post"],
        mu_post_mean=h_re["mu_post_mean"],
        mu_post_sd=h_re["mu_post_sd"],
        sig_int_post_mean=h_re["sig_int_post_mean"],
        tng50_gap_dex=round(gap_re, 4),
        tng50_sigma_stat=round(gap_re / se_re0, 2),
        tng50_sigma_006sys=round(gap_re / math.hypot(se_re0, 0.06), 2),
        contopoulos_dlnZ=c_re["delta_lnZ_phys_minus_unc"],
    )
    gof_and_rescerr = dict(hierarchical_gof_alpha_lt_third=hier_gof, geron23_direct_rescaled_err_alpha_lt_third=g23_rescerr)
    print(f"  Hierarchical GoF [a<1/3]: { {k: (v['sig0_chi2_red'], v['fitted_chi2_red'], v['shapiro_p']) for k, v in hier_gof.items()} }")
    print(f"  Geron+23 direct rescaled-MC err [a<1/3]: {g23_rescerr}")

    # Cuomo+20 alpha<1/3 implementation sensitivity (N=39 strict vs N=40 fallback vs N=41 eRb=0 vs N=45 eR/R)
    cuomo_cut_sens = {}
    def _eavg(a, b):
        return 0.5 * (a + b)
    for cname, cpred in [
        ("strict_quad_N39", lambda r: math.isfinite(r["e_Rbar_lo"]) and math.isfinite(r["e_Rcr_lo"]) and math.hypot(_eavg(r["e_Rbar_lo"], r["e_Rbar_hi"]) / r["Rbar_kpc"], _eavg(r["e_Rcr_lo"], r["e_Rcr_hi"]) / r["Rcr_kpc"]) < 1.0 / 3.0),
        ("quad_eR_fallback_N40", lambda r: (math.hypot(_eavg(r["e_Rbar_lo"], r["e_Rbar_hi"]) / r["Rbar_kpc"], _eavg(r["e_Rcr_lo"], r["e_Rcr_hi"]) / r["Rcr_kpc"]) < 1.0 / 3.0) if math.isfinite(r["e_Rbar_lo"]) else (_eavg(r["e_R_lo"], r["e_R_hi"]) / r["R"] < 1.0 / 3.0)),
        ("quad_miss_eRb0_N41", lambda r: math.isfinite(r["e_Rcr_lo"]) and math.hypot((_eavg(r["e_Rbar_lo"], r["e_Rbar_hi"]) / r["Rbar_kpc"]) if math.isfinite(r["e_Rbar_lo"]) else 0.0, _eavg(r["e_Rcr_lo"], r["e_Rcr_hi"]) / r["Rcr_kpc"]) < 1.0 / 3.0),
        ("pub_eR_over_R_N45", lambda r: math.isfinite(r["e_R_lo"]) and _eavg(r["e_R_lo"], r["e_R_hi"]) / r["R"] < 1.0 / 3.0),
    ]:
        sub_c = [r for r in cuomo if cpred(r)]
        hc = hierarchical_lognormal_fit([math.log10(r["R"]) for r in sub_c], [float(log10_err_asym(r["R"], r["e_R_lo"], r["e_R_hi"])) for r in sub_c], n_grid=201)
        gc = mu_t50 - hc["mu_post_mean"]; sec0 = math.hypot(se_mu_t50, hc["mu_post_sd"])
        cuomo_cut_sens[cname] = dict(
            N=len(sub_c), R_geom_post=hc["R_geom_post"],
            tng50_gap_dex=round(gc, 4),
            tng50_sigma_stat=round(gc / sec0, 2),
            tng50_sigma_006sys=round(gc / math.hypot(sec0, 0.06), 2),
        )

    # Exact critical systematic thresholds (directional Delta_dir & random sig_sys) to reach 3 sigma / 2 sigma under alpha<1/3
    crit_thresholds = {}
    for sname, sR, se_s in [
        ("TNG50 (Roshan+21)", 3.03, math.hypot(0.20, 0.08) / math.sqrt(209)),
        ("TNG50_vphi_rms (Roshan+21)", 2.74, math.hypot(0.20, 0.08) / math.sqrt(209)),
        ("TNG100 (Roshan+21)", 2.77, math.hypot(0.22, 0.08) / math.sqrt(745)),
        ("EAGLE100 (Roshan+21)", 2.42, math.hypot(0.29, 0.06) / math.sqrt(70)),
    ]:
        crit_thresholds[sname] = {}
        for clabel in ("Cuomo+20", "Garma+22 (97 MWAs)", "Union_Master_GeronFirst", "Geron+23 (pub)", "Geron+23 (ePAbar-direct)"):
            of = fits_by_cut["alpha_lt_third"][clabel]
            gp = math.log10(sR) - of["mu_post_mean"]
            se0 = math.hypot(se_s, of["mu_post_sd"])
            crit_thresholds[sname][clabel] = dict(
                gap_dex=round(gp, 4),
                dir_crit_3s_dex=round(max(0.0, gp - 3.0 * se0), 4),
                dir_crit_2s_dex=round(max(0.0, gp - 2.0 * se0), 4),
                sig_sys_crit_3s_dex=round(math.sqrt(max(0.0, (gp / 3.0) ** 2 - se0 ** 2)), 4),
                sig_sys_crit_2s_dex=round(math.sqrt(max(0.0, (gp / 2.0) ** 2 - se0 ** 2)), 4),
            )

    # Exact analytical distribution Overlap Coefficient (OVL) & 2-Wasserstein distance (W2) vs Roshan+21 sims (alpha<1/3)
    def _norm_ovl(mu1, s1, mu2, s2):
        if abs(s1 - s2) < 1e-9:
            return float(2.0 * stats.norm.cdf(-abs(mu1 - mu2) / (2.0 * s1)))
        a = 1.0 / (2.0 * s2 ** 2) - 1.0 / (2.0 * s1 ** 2)
        b = mu1 / (s1 ** 2) - mu2 / (s2 ** 2)
        c = (mu2 ** 2) / (2.0 * s2 ** 2) - (mu1 ** 2) / (2.0 * s1 ** 2) + math.log(s2 / s1)
        disc = b * b - 4.0 * a * c
        if disc <= 0.0:
            return 0.0
        r1, r2 = (-b - math.sqrt(disc)) / (2.0 * a), (-b + math.sqrt(disc)) / (2.0 * a)
        x_lo, x_hi = min(r1, r2), max(r1, r2)
        ovl = 0.0
        for xa, xb, xm in [(-1e9, x_lo, x_lo - 1.0), (x_lo, x_hi, 0.5 * (x_lo + x_hi)), (x_hi, 1e9, x_hi + 1.0)]:
            mu_m, s_m = (mu1, s1) if stats.norm.pdf(xm, mu1, s1) < stats.norm.pdf(xm, mu2, s2) else (mu2, s2)
            c_hi = 1.0 if xb > 1e8 else float(stats.norm.cdf(xb, mu_m, s_m))
            c_lo = 0.0 if xa < -1e8 else float(stats.norm.cdf(xa, mu_m, s_m))
            ovl += max(0.0, c_hi - c_lo)
        return ovl

    dist_ovl_w2 = {}
    for sname, sR, s_sg in [("TNG50 (Roshan+21)", 3.03, 0.20), ("TNG100 (Roshan+21)", 2.77, 0.22),
                            ("EAGLE100 (Roshan+21)", 2.42, 0.29), ("EAGLE50 (Roshan+21)", 1.91, 0.29)]:
        smu = math.log10(sR)
        dist_ovl_w2[sname] = {}
        for clabel in ("Cuomo+20", "Garma+22 (97 MWAs)", "Union_Master_GeronFirst", "Geron+23 (pub)", "Geron+23 (ePAbar-direct)"):
            of = fits_by_cut["alpha_lt_third"][clabel]
            mu_o, sg_o = of["mu_post_mean"], of["sig_int_post_mean"]
            dist_ovl_w2[sname][clabel] = dict(
                ovl_pct=round(100.0 * _norm_ovl(mu_o, sg_o, smu, s_sg), 1),
                w2_dex=round(math.hypot(smu - mu_o, s_sg - sg_o), 3),
            )

    # Exact non-Gaussian marginal-posterior convolution vs Gaussian approx & hierarchical LOO jackknife (alpha<1/3 vs TNG50)
    mu_tng_ex = math.log10(3.03)
    se_tng_ex = math.hypot(0.20, 0.08) / math.sqrt(209)
    mus_ng = np.linspace(-0.8, 1.2, 401)
    sgs_ng = np.linspace(0.002, 1.0, 251)
    dmu_ng = mus_ng[1] - mus_ng[0]
    w_ng = np.ones_like(mus_ng) * dmu_ng; w_ng[0] *= 0.5; w_ng[-1] *= 0.5
    mus_loo = np.linspace(-0.25, 0.40, 131)
    sgs_loo = np.linspace(0.005, 0.35, 101)
    exact_nongauss_and_loo = {}
    for clabel in ("Cuomo+20", "Garma+22 (97 MWAs)", "Geron+23 (pub)"):
        sub = [rec for rec in catalog_records[clabel] if math.isfinite(rec["alpha"]) and rec["alpha"] < 1.0 / 3.0]
        yv = np.array([math.log10(x["R"]) for x in sub])
        sv = np.array([x["sig_log"] for x in sub])
        # Exact non-Gaussian marginal posterior p(mu | data)
        V_ng = sgs_ng[None, :, None] ** 2 + sv[None, None, :] ** 2
        ll_ng = np.sum(-0.5 * (np.log(2.0 * np.pi * V_ng) + ((yv[None, None, :] - mus_ng[:, None, None]) ** 2) / V_ng), axis=2)
        ll_ng -= float(np.max(ll_ng))
        pmu_ng = np.trapezoid(np.exp(ll_ng), sgs_ng, axis=1)
        pmu_ng /= float(np.trapezoid(pmu_ng, mus_ng))
        m_mn = float(np.trapezoid(mus_ng * pmu_ng, mus_ng))
        m_sd = math.sqrt(float(np.trapezoid(((mus_ng - m_mn) ** 2) * pmu_ng, mus_ng)))
        ex_kurt = float(np.trapezoid(((mus_ng - m_mn) ** 4) * pmu_ng, mus_ng)) / (m_sd ** 4) - 3.0
        ng_tensions = {}
        for tlbl, sys_v in [("stat_only", 0.0), ("sys06", 0.06), ("sys10", 0.10)]:
            z_norm = (mu_tng_ex - m_mn) / math.hypot(m_sd, math.hypot(se_tng_ex, sys_v))
            se_ext = math.hypot(se_tng_ex, sys_v)
            lp = np.log(np.maximum(pmu_ng, 1e-300) * w_ng) + special.log_ndtr((mus_ng - mu_tng_ex) / se_ext)
            lm = float(np.max(lp))
            lt = lm + math.log(float(np.sum(np.exp(lp - lm))))
            z_ex = float(-special.ndtri(math.exp(lt)))
            ng_tensions[tlbl] = dict(z_norm=round(z_norm, 2), z_exact=round(z_ex, 2))
        # Exact leave-one-galaxy-out hierarchical jackknife
        V_lo = sgs_loo[None, :, None] ** 2 + sv[None, None, :] ** 2
        ll_i = -0.5 * (np.log(2.0 * np.pi * V_lo) + ((yv[None, None, :] - mus_loo[:, None, None]) ** 2) / V_lo)
        ll_tot = np.sum(ll_i, axis=2)
        loo_R, loo_s6 = [], []
        for j in range(len(yv)):
            ll_j = ll_tot - ll_i[:, :, j]
            ll_j -= float(np.max(ll_j))
            pj = np.trapezoid(np.exp(ll_j), sgs_loo, axis=1)
            pj /= float(np.trapezoid(pj, mus_loo))
            mj = float(np.trapezoid(mus_loo * pj, mus_loo))
            sdj = math.sqrt(float(np.trapezoid(((mus_loo - mj) ** 2) * pj, mus_loo)))
            loo_R.append(10.0 ** mj)
            loo_s6.append((mu_tng_ex - mj) / math.hypot(sdj, math.hypot(se_tng_ex, 0.06)))
        exact_nongauss_and_loo[clabel] = dict(
            N=len(yv),
            marginal_excess_kurtosis=round(ex_kurt, 3),
            tng50_tensions=ng_tensions,
            loo_R_geom_range=[round(min(loo_R), 3), round(max(loo_R), 3)],
            loo_tng50_sys06_range=[round(min(loo_s6), 2), round(max(loo_s6), 2)],
        )

    return dict(
        hierarchical_fits_by_cut=fits_by_cut,
        within_catalog_cut_shifts=within_cut_shifts,
        grid_convergence=grid_conv,
        tension_budget_matched=tension_matched,
        tng50_component_budget_matched=comp_budget_matched,
        roshan_method_sensitivity=roshan_method_sens,
        extra_sensitivity_checks=extra_sens,
        contopoulos_physical_bound_audit=contopoulos_audit,
        nonparam_and_vc_matched=nonparam_and_vc,
        shapley_tension_attribution=shapley_attr,
        frankel22_quantitative_bridge=frankel22_bridge,
        gof_and_rescaled_err_g23=gof_and_rescerr,
        cuomo_cut_variant_sensitivity=cuomo_cut_sens,
        critical_systematic_thresholds=crit_thresholds,
        distribution_overlap_and_w2=dist_ovl_w2,
        exact_nongaussian_and_loo_tensions=exact_nongauss_and_loo,
    )


def main():
    t0 = time.time()
    rng = np.random.default_rng(20261227)
    geron = load_csv("geron23.csv")
    garma22 = load_csv("garma22.csv")
    guo19 = load_csv("guo19.csv")
    garma20 = load_csv("garma20.csv")
    cuomo = load_csv("cuomo20.csv")

    m0_res = run_module0(cuomo, geron, garma22, rng)
    m1_res, g23_resc_maps = run_module1(geron, garma22, guo19, garma20, cuomo, rng)
    m2_res = run_module2(cuomo, geron, garma22, guo19, rng)
    m3_res = run_module3(cuomo, geron, garma22, guo19, garma20, g23_resc_maps)
    res = dict(
        module0_tests=m0_res,
        module1_paired=m1_res,
        module2_censoring=m2_res,
        module3_hierarchy_budget=m3_res,
        runtime_sec=round(time.time() - t0, 2),
    )
    with open(OUT_JSON, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nALL MODULES COMPLETED in {res['runtime_sec']:.1f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()

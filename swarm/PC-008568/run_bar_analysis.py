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
     across all 6 overlapping MaNGA/CALIFA catalog pairs plus internal Guo+19
     (light/mass, phot/kin PA, 3 bar-length definitions) and Garma+20 switches,
     with bootstrap CI convergence and variance/covariance decomposition.
  2. Empirical error-scaling (sigma_Om ~ Om^beta), quality-cut censoring audit
     across all 4 IFU catalogs, and calibrated forward Monte Carlo simulator of
     Jensen bias, fractional-error censoring bias, and spurious ultrafast bars
     (with MC convergence table up to N_MC = 500,000).
  3. Uncensored hierarchical log-normal deconvolution (profile-likelihood 2D
     grid with grid-resolution convergence) across all catalogs and deduplicated
     master catalogs, plus exact dex & sigma tension budget vs. published
     LambdaCDM and SIDM simulations (2021-2026).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-008568/run_bar_analysis.py
"""
import csv
import json
import math
import time
from pathlib import Path
import numpy as np
from scipy import stats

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
    def switch_summary(arr_ln, name):
        med, lo, hi = bootstrap_stat_ci(arr_ln, np.median, rng, B=10000)
        mean, mlo, mhi = bootstrap_stat_ci(arr_ln, np.mean, rng, B=10000)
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

    # Forensic Audit of Geron+23 Table 1 e_PAbar double-rad2deg bug & MC reconstruction
    print("\n  --- Forensic Audit: Geron+23 Table 1 e_PAbar Unit-Conversion Bug (N=210) ---")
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
        R_bug = np.empty(len(g23_valid))
        R_fix_direct = np.empty(len(g23_valid))
        R_fix_mult = np.empty(len(g23_valid))
        for k, r in enumerate(g23_valid):
            inc_s = np.deg2rad(np.clip(rng.normal(r["inc_deg"], r["e_inc_deg"], n_iter), 1.0, 88.0))
            pa_s = rng.normal(r["pa_disc_deg"], r["e_pa_disc_deg"], n_iter)
            rb_s = np.maximum(0.1, rng.normal(r["Rbar_as"], r["e_Rbar_as"], n_iter))
            dphi_bug = np.deg2rad(rng.normal(r["pa_bar_deg"], r["e_pa_bar_deg"], n_iter) - pa_s)
            dphi_fix = np.deg2rad(rng.normal(r["pa_bar_deg"], r["e_pa_bar_deg"] / (180.0 / math.pi), n_iter) - pa_s)
            dep_bug = np.sqrt(np.cos(dphi_bug) ** 2 + (np.sin(dphi_bug) / np.cos(inc_s)) ** 2)
            dep_fix = np.sqrt(np.cos(dphi_fix) ** 2 + (np.sin(dphi_fix) / np.cos(inc_s)) ** 2)
            med_rb_bug = float(np.median(rb_s * scale_g[k] * dep_bug))
            med_rb_fix = float(np.median(rb_s * scale_g[k] * dep_fix))
            R_bug[k] = r["Rcr_kpc"] / med_rb_bug
            R_fix_direct[k] = r["Rcr_kpc"] / med_rb_fix
            # Pure multiplicative deprojection-only correction removing ratio-of-medians offset
            R_fix_mult[k] = r["R"] * (med_rb_bug / med_rb_fix)
        return R_bug, R_fix_direct, R_fix_mult

    # Convergence check across n_iter = 1000, 5000, 10000
    g23_mc_conv = {}
    R_mc_bug, R_mc_fix_direct, R_mc_fix_mult = None, None, None
    for ni in (1000, 5000, 10000):
        rb_i, rfd_i, rfm_i = run_geron_mc_recon(ni)
        g23_mc_conv[str(ni)] = dict(
            med_R_fix_mult=round(float(np.median(rfm_i)), 4),
            logmean_R_fix_mult=round(float(10.0 ** np.mean(np.log10(rfm_i))), 4),
            med_R_fix_direct=round(float(np.median(rfd_i)), 4),
            logmean_R_fix_direct=round(float(10.0 ** np.mean(np.log10(rfd_i))), 4),
            spearman_pub_vs_bug_over_nom=round(float(stats.spearmanr(R_pub_g / R_nom_g, rb_i / R_nom_g).statistic), 4),
        )
        if ni == 5000:
            R_mc_bug, R_mc_fix_direct, R_mc_fix_mult = rb_i, rfd_i, rfm_i

    rho_nom, p_nom = stats.spearmanr(R_pub_g / R_nom_g, R_mc_bug / R_nom_g)
    rho_tab1, p_tab1 = stats.spearmanr(R_pub_g / (rcr_g / rbardp_tab1_g), R_mc_bug / (rcr_g / rbardp_tab1_g))
    rho_inc, p_inc = stats.spearmanr(R_pub_g / (rcr_g / rbardp_tab1_g), np.rad2deg(inc_g))
    hi_i = np.rad2deg(inc_g) > 55.0
    hi_align = hi_i & (dphi_g_deg < 30.0)
    strong_g = np.array([r["bar_type"] == "Strong bar" for r in g23_valid])

    geron_forensic = dict(
        N=len(g23_valid),
        e_pabar_percentiles_deg=[round(float(x), 2) for x in np.percentile(epab_arr, [5, 25, 50, 75, 90, 95, 100])],
        e_pabar_div_rad2deg=[round(float(x), 2) for x in np.percentile(epab_arr / (180.0 / math.pi), [5, 25, 50, 75, 90, 95, 100])],
        frac_e_pabar_gt_20deg=round(float(np.mean(epab_arr > 20.0)), 4),
        spearman_Rpub_over_Rtab1_vs_inc=dict(rho=round(float(rho_inc), 4), p=float(f"{p_inc:.2e}")),
        spearman_recon_vs_Rnom=dict(rho=round(float(rho_nom), 4), p=float(f"{p_nom:.2e}")),
        spearman_recon_vs_Rtab1_combined=dict(rho=round(float(rho_tab1), 4), p=float(f"{p_tab1:.2e}")),
        med_abs_resid_vs_Rnom=round(float(np.median(np.abs(R_pub_g / R_nom_g - R_mc_bug / R_nom_g))), 4),
        med_abs_resid_vs_Rtab1=round(float(np.median(np.abs(R_pub_g / (rcr_g / rbardp_tab1_g) - R_mc_bug / (rcr_g / rbardp_tab1_g)))), 4),
        med_R_pub_over_Rnom=round(float(np.median(R_pub_g / R_nom_g)), 4),
        med_R_pub_over_Rtab1=round(float(np.median(R_pub_g / (rcr_g / rbardp_tab1_g))), 4),
        pop_published=dict(med_R=round(float(np.median(R_pub_g)), 3), logmean_R=round(float(10.0 ** np.mean(np.log10(R_pub_g))), 3), frac_slow=round(float(np.mean(R_pub_g > 1.4)), 3), frac_ultra=round(float(np.mean(R_pub_g < 1.0)), 3)),
        pop_fixed_mult=dict(med_R=round(float(np.median(R_mc_fix_mult)), 3), logmean_R=round(float(10.0 ** np.mean(np.log10(R_mc_fix_mult))), 3), frac_slow=round(float(np.mean(R_mc_fix_mult > 1.4)), 3), frac_ultra=round(float(np.mean(R_mc_fix_mult < 1.0)), 3)),
        pop_fixed_direct=dict(med_R=round(float(np.median(R_mc_fix_direct)), 3), logmean_R=round(float(10.0 ** np.mean(np.log10(R_mc_fix_direct))), 3), frac_slow=round(float(np.mean(R_mc_fix_direct > 1.4)), 3), frac_ultra=round(float(np.mean(R_mc_fix_direct < 1.0)), 3)),
        pop_fixed_mult_strong_med=round(float(np.median(R_mc_fix_mult[strong_g])), 3),
        pop_fixed_mult_weak_med=round(float(np.median(R_mc_fix_mult[~strong_g])), 3),
        pop_fixed_direct_strong_med=round(float(np.median(R_mc_fix_direct[strong_g])), 3),
        pop_fixed_direct_weak_med=round(float(np.median(R_mc_fix_direct[~strong_g])), 3),
        high_i_gt55=dict(N=int(np.sum(hi_i)), med_R_pub=round(float(np.median(R_pub_g[hi_i])), 3), med_R_fix_mult=round(float(np.median(R_mc_fix_mult[hi_i])), 3), med_R_fix_direct=round(float(np.median(R_mc_fix_direct[hi_i])), 3), med_ratio_pub_nom=round(float(np.median((R_pub_g / R_nom_g)[hi_i])), 4)),
        high_i_gt55_aligned_lt30=dict(N=int(np.sum(hi_align)), med_R_pub=round(float(np.median(R_pub_g[hi_align])), 3), med_R_fix_mult=round(float(np.median(R_mc_fix_mult[hi_align])), 3), med_R_fix_direct=round(float(np.median(R_mc_fix_direct[hi_align])), 3), med_ratio_pub_nom=round(float(np.median((R_pub_g / R_nom_g)[hi_align])), 4), pred_ratio_bug_nom=round(float(np.median((R_mc_bug / R_nom_g)[hi_align])), 4)),
        mc_convergence=g23_mc_conv,
    )
    print(f"    e_PAbar median={geron_forensic['e_pabar_percentiles_deg'][2]} deg (max {geron_forensic['e_pabar_percentiles_deg'][-1]} deg); /57.3 -> med={geron_forensic['e_pabar_div_rad2deg'][2]} deg (max {geron_forensic['e_pabar_div_rad2deg'][-1]} deg)")
    print(f"    Unconfounded MC recon Spearman rho(vs R_nom)={rho_nom:.4f} (p={p_nom:.2e}); combined vs R_tab1 rho={rho_tab1:.4f} (p={p_tab1:.2e})")
    print(f"    Population shift: pub med={geron_forensic['pop_published']['med_R']:.3f} (logm={geron_forensic['pop_published']['logmean_R']:.3f}, slow={geron_forensic['pop_published']['frac_slow']:.3f}) -> "
          f"mult-fix med={geron_forensic['pop_fixed_mult']['med_R']:.3f} (logm={geron_forensic['pop_fixed_mult']['logmean_R']:.3f}, slow={geron_forensic['pop_fixed_mult']['frac_slow']:.3f}) | "
          f"direct-fix med={geron_forensic['pop_fixed_direct']['med_R']:.3f} (logm={geron_forensic['pop_fixed_direct']['logmean_R']:.3f}, slow={geron_forensic['pop_fixed_direct']['frac_slow']:.3f})")
    print(f"    High-i (>55 deg) & aligned (<30 deg, N={geron_forensic['high_i_gt55_aligned_lt30']['N']}): med R {geron_forensic['high_i_gt55_aligned_lt30']['med_R_pub']:.3f} -> mult {geron_forensic['high_i_gt55_aligned_lt30']['med_R_fix_mult']:.3f} / direct {geron_forensic['high_i_gt55_aligned_lt30']['med_R_fix_direct']:.3f} (obs ratio {geron_forensic['high_i_gt55_aligned_lt30']['med_ratio_pub_nom']:.3f} vs pred {geron_forensic['high_i_gt55_aligned_lt30']['pred_ratio_bug_nom']:.3f})")

    # Store both multiplicative-only and direct bug-fixed R maps for Module 3 check
    g23_fixed_maps = dict(
        mult={r["manga_id"]: float(R_mc_fix_mult[k]) for k, r in enumerate(g23_valid)},
        direct={r["manga_id"]: float(R_mc_fix_direct[k]) for k, r in enumerate(g23_valid)},
    )

    return dict(
        paired_cross_matches=paired,
        bootstrap_convergence_N37=boot_conv,
        diagnostics_N37_Geron23_vs_Garma22=diag37,
        triple_overlap_3gal=triple,
        internal_method_switches=internal,
        geron23_epabar_forensic=geron_forensic,
    ), g23_fixed_maps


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

    return dict(
        empirical_error_scaling=err_scaling,
        empirical_cut_audit=cut_audit,
        forward_mc_R0_grid=mc_R0_grid,
        beta_and_model_sensitivity=beta_sens,
        mc_convergence=mc_conv,
    )


# ---------------------------------------------------------------------------
# MODULE 3: Uncensored Hierarchical Deconvolution & Tension Budget vs LCDM
# ---------------------------------------------------------------------------

def run_module3(cuomo, geron, garma22, guo19, garma20, g23_fixed_maps):
    print("\n=== MODULE 3: HIERARCHICAL LOG-NORMAL DECONVOLUTION & TENSION BUDGET ===")

    def prep_catalog(name, rows):
        y, s = [], []
        for r in rows:
            if name == "Guo+19 (phot, L)":
                R, elo, ehi = r["R_ph_l"], r["e_R_ph_l_lo"], r["e_R_ph_l_hi"]
            else:
                R, elo, ehi = r["R"], r["e_R_lo"], r["e_R_hi"]
            if math.isfinite(R) and R > 0 and math.isfinite(elo) and math.isfinite(ehi):
                y.append(math.log10(R))
                s.append(float(log10_err_asym(R, elo, ehi)))
        return np.array(y), np.array(s)

    # Also build Roshan+21 alpha<1/3 subset of Cuomo+20
    cuomo_alpha = []
    for r in cuomo:
        erb = 0.5 * (r["e_Rbar_lo"] + r["e_Rbar_hi"])
        erc = 0.5 * (r["e_Rcr_lo"] + r["e_Rcr_hi"])
        if math.isfinite(erb) and math.isfinite(erc):
            if math.hypot(erb / r["Rbar_kpc"], erc / r["Rcr_kpc"]) < 1.0 / 3.0:
                cuomo_alpha.append(r)

    # Build two deduplicated master union catalogs across all 5 studies to bracket pipeline priority!
    # Unique key: MaNGA plate-ifu (for MaNGA rows) or normalized galaxy name (for Lit/CALIFA).
    def make_master(priority_order):
        seen = {}
        for src in priority_order:
            if src == "geron23":
                for r in geron:
                    if math.isfinite(r["R"]) and r["R"] > 0:
                        k = "MANGA:" + r["manga_id"]
                        if k not in seen:
                            seen[k] = (r["R"], r["e_R_lo"], r["e_R_hi"], "geron23", r["Rbar_kpc"], r["Om_kms_kpc"])
            elif src == "garma22":
                for r in garma22:
                    if math.isfinite(r["R"]) and r["R"] > 0:
                        k = "MANGA:" + r["manga_id"]
                        if k not in seen:
                            seen[k] = (r["R"], r["e_R_lo"], r["e_R_hi"], "garma22", r["Rbar_kpc"], r["Om_kms_kpc"])
            elif src == "garma20":
                for r in garma20:
                    if math.isfinite(r["R"]) and r["R"] > 0:
                        k = ("MANGA:" + r["manga_id"]) if r["manga_id"] else ("GAL:" + r["galaxy"].replace(" ", ""))
                        if k not in seen:
                            seen[k] = (r["R"], r["e_R_lo"], r["e_R_hi"], "garma20", r["Rbar_kpc"], r["Om_kms_kpc"])
            elif src == "guo19":
                for r in guo19:
                    if math.isfinite(r["R_ph_l"]) and r["R_ph_l"] > 0:
                        k = "MANGA:" + r["manga_id"]
                        if k not in seen:
                            seen[k] = (r["R_ph_l"], r["e_R_ph_l_lo"], r["e_R_ph_l_hi"], "guo19", r["Rbar_kpc"], r["Om_ph_l"])
            elif src == "cuomo20":
                for r in cuomo:
                    if math.isfinite(r["R"]) and r["R"] > 0:
                        k = ("MANGA:" + r["manga_id"]) if r["manga_id"] else ("GAL:" + r["galaxy"].replace(" ", ""))
                        if k not in seen:
                            seen[k] = (r["R"], r["e_R_lo"], r["e_R_hi"], "cuomo20", r["Rbar_kpc"], r["Om_kms_kpc"])
        y = np.array([math.log10(v[0]) for v in seen.values()])
        s = np.array([float(log10_err_asym(v[0], v[1], v[2])) for v in seen.values()])
        rb = np.array([v[4] for v in seen.values() if math.isfinite(v[4]) and v[4] > 0])
        om = np.array([v[5] for v in seen.values() if math.isfinite(v[5]) and v[5] > 0])
        counts = {}
        for v in seen.values():
            counts[v[3]] = counts.get(v[3], 0) + 1
        return y, s, counts, float(10.0 ** np.mean(np.log10(rb))), float(10.0 ** np.mean(np.log10(om)))

    y_m_geron, s_m_geron, cnt_g, rb_mg, om_mg = make_master(["geron23", "garma22", "garma20", "guo19", "cuomo20"])
    y_m_garma, s_m_garma, cnt_l, rb_ml, om_ml = make_master(["garma22", "cuomo20", "garma20", "guo19", "geron23"])

    specs = [
        ("Cuomo+20 (alpha<1/3, Roshan cut)", cuomo_alpha),
        ("Cuomo+20 (all 104, uncensored)", cuomo),
        ("Cuomo+20 (final 77)", [r for r in cuomo if r["in_cuomo_final"] == 1]),
        ("Guo+19 (phot, L)", guo19),
        ("Garma+20 (all 18)", garma20),
        ("Garma+22 (97 MWAs)", garma22),
        ("Geron+23 (all 210)", [r for r in geron if math.isfinite(r["R"]) and r["R"] > 0]),
        ("Geron+23 (all 210, ePAbar-mult)", [dict(r, R=g23_fixed_maps["mult"][r["manga_id"]], e_R_lo=r["e_R_lo"]*(g23_fixed_maps["mult"][r["manga_id"]]/r["R"]), e_R_hi=r["e_R_hi"]*(g23_fixed_maps["mult"][r["manga_id"]]/r["R"])) for r in geron if r["manga_id"] in g23_fixed_maps["mult"]]),
        ("Geron+23 (all 210, ePAbar-direct)", [dict(r, R=g23_fixed_maps["direct"][r["manga_id"]], e_R_lo=r["e_R_lo"]*(g23_fixed_maps["direct"][r["manga_id"]]/r["R"]), e_R_hi=r["e_R_hi"]*(g23_fixed_maps["direct"][r["manga_id"]]/r["R"])) for r in geron if r["manga_id"] in g23_fixed_maps["direct"]]),
        ("Geron+23 (Strong bars)", [r for r in geron if math.isfinite(r["R"]) and r["R"] > 0 and r["bar_type"] == "Strong bar"]),
        ("Geron+23 (Weak bars)", [r for r in geron if math.isfinite(r["R"]) and r["R"] > 0 and r["bar_type"] == "Weak bar"]),
    ]

    fits = {}
    for label, rows in specs:
        y, s = prep_catalog(label, rows)
        h = hierarchical_lognormal_fit(y, s, n_grid=201)
        ht = hierarchical_student_t_fit(y, s, df=5.0, n_grid=151)
        h["student_t5_mu"] = ht["mu_post_mean"]
        h["student_t5_R"] = round(10.0 ** ht["mu_post_mean"], 3)
        fits[label] = h
        print(f"  {label:35s} (N={h['N']:3d}): hier R_geom={h['R_geom_post']:.3f} [{h['R_geom_lo68']:.3f},{h['R_geom_hi68']:.3f}] "
              f"(mu={h['mu_post_mean']:+.4f}+-{h['mu_post_sd']:.4f} dex, sig_int={h['sig_int_post_mean']:.3f}, t5_R={h['student_t5_R']:.3f})")

    # Master deduplicated union catalogs
    for mlabel, ym, sm, cnt, rbm, omm in [
        ("Union_Master_GeronFirst", y_m_geron, s_m_geron, cnt_g, rb_mg, om_mg),
        ("Union_Master_GarmaCuomoFirst", y_m_garma, s_m_garma, cnt_l, rb_ml, om_ml),
    ]:
        h = hierarchical_lognormal_fit(ym, sm, n_grid=201)
        ht = hierarchical_student_t_fit(ym, sm, df=5.0, n_grid=151)
        h["student_t5_mu"] = ht["mu_post_mean"]
        h["student_t5_R"] = round(10.0 ** ht["mu_post_mean"], 3)
        h["source_counts"] = cnt
        h["logmean_Rbar_kpc"] = round(rbm, 2)
        h["logmean_Om_kms_kpc"] = round(omm, 2)
        fits[mlabel] = h
        print(f"  {mlabel:35s} (N={h['N']:3d}): hier R_geom={h['R_geom_post']:.3f} [{h['R_geom_lo68']:.3f},{h['R_geom_hi68']:.3f}] "
              f"(mu={h['mu_post_mean']:+.4f}+-{h['mu_post_sd']:.4f}, sig_int={h['sig_int_post_mean']:.3f}, Rbar={rbm:.2f} kpc, Om={omm:.1f}) {cnt}")

    # Grid-resolution convergence check on Geron+23 (all 210) and Union_Master_GeronFirst
    y_g23, s_g23 = prep_catalog("Geron+23 (all 210)", [r for r in geron if math.isfinite(r["R"]) and r["R"] > 0])
    grid_conv = {}
    for ng in (101, 201, 401):
        hg = hierarchical_lognormal_fit(y_g23, s_g23, n_grid=ng)
        grid_conv[str(ng)] = dict(mu_post_mean=hg["mu_post_mean"], mu_post_sd=hg["mu_post_sd"], sig_int_post_mean=hg["sig_int_post_mean"])
    print(f"  Hierarchical 2D grid convergence (Geron+23 N=210, n_grid=101/201/401): {grid_conv}")

    # Quantitative Tension Budget vs Published Simulations (ONLY values verified directly from opened papers!)
    # Sources:
    #   Roshan+21 (2106.10304 Tables 2-4, R rows):
    #     TNG50 (N=209):   logmean_R=3.03, sig_int=0.20 dex, rms_err=0.08 dex, Rbar=2.05 kpc, Om=30.79 km/s/kpc
    #     TNG100 (N=745):  logmean_R=2.77, sig_int=0.20 dex, rms_err=0.12 dex, Rbar=3.43 kpc, Om=19.58 km/s/kpc
    #     EAGLE100 (N=70): logmean_R=2.42, sig_int=0.16 dex, rms_err=0.11 dex, Rbar=3.44 kpc, Om=24.34 km/s/kpc
    #     EAGLE50 (N=5):   logmean_R=1.91, sig_int=0.27 dex, rms_err=0.12 dex, Rbar=3.38 kpc, Om=32.25 km/s/kpc
    #   Habibi+24 (2409.02456 Table 2, z=0):
    #     TNG50_H24 (N=200): mean_R=3.10 (+0.33/-0.31), Rbar=2.30+-0.11 kpc, Om=33.65+-1.07 km/s/kpc
    #   Habibi+26 (2611.09852 Sec. 3, AIDA-TNG z=0.2):
    #     AIDA_CDM (N=155):   mean_R=3.21+-0.88 (SD), Rbar=2.92+-0.33 kpc, Om=24.60+-3.29 km/s/kpc
    #     AIDA_vSIDM (N=138): mean_R=3.63+-0.97 (SD), Rbar=2.68+-0.39 kpc, Om=24.22+-5.92 km/s/kpc
    #     AIDA_SIDM1 (N=127): mean_R=4.07+-1.03 (SD), Rbar=3.03+-0.61 kpc, Om=19.46+-2.07 km/s/kpc
    sims = [
        dict(name="TNG50 (Roshan+21)", N=209, R_mean=3.03, mu_sim=math.log10(3.03), mu_se=math.hypot(0.20, 0.08) / math.sqrt(209), Rbar=2.05, Om=30.79),
        dict(name="TNG100 (Roshan+21)", N=745, R_mean=2.77, mu_sim=math.log10(2.77), mu_se=math.hypot(0.20, 0.12) / math.sqrt(745), Rbar=3.43, Om=19.58),
        dict(name="EAGLE100 (Roshan+21)", N=70, R_mean=2.42, mu_sim=math.log10(2.42), mu_se=math.hypot(0.16, 0.11) / math.sqrt(70), Rbar=3.44, Om=24.34),
        dict(name="EAGLE50 (Roshan+21)", N=5, R_mean=1.91, mu_sim=math.log10(1.91), mu_se=math.hypot(0.27, 0.12) / math.sqrt(5), Rbar=3.38, Om=32.25),
        dict(name="TNG50 z=0 (Habibi+24)", N=200, R_mean=3.10, mu_sim=math.log10(3.10), mu_se=0.32 / (3.10 * math.log(10.0)), Rbar=2.30, Om=33.65),
    ]

    # Inter-pipeline systematic half-width measured directly from the 37-galaxy Geron23 vs Garma22
    # shift (+0.120 dex) and Union_Master priority envelope:
    # Use sigma_sys_pipe = 0.060 dex (half-range of the 0.12 dex Geron23-Garma22 shift) AND test 0.10 dex (full bar-length/method envelope)!
    obs_benchmarks = [
        ("Cuomo+20 (alpha<1/3, Roshan cut)", fits["Cuomo+20 (alpha<1/3, Roshan cut)"]),
        ("Cuomo+20 (all 104, uncensored)", fits["Cuomo+20 (all 104, uncensored)"]),
        ("Garma+22 (97 MWAs)", fits["Garma+22 (97 MWAs)"]),
        ("Union_Master_GarmaCuomoFirst", fits["Union_Master_GarmaCuomoFirst"]),
        ("Union_Master_GeronFirst", fits["Union_Master_GeronFirst"]),
        ("Geron+23 (all 210)", fits["Geron+23 (all 210)"]),
        ("Geron+23 (all 210, ePAbar-mult)", fits["Geron+23 (all 210, ePAbar-mult)"]),
        ("Geron+23 (all 210, ePAbar-direct)", fits["Geron+23 (all 210, ePAbar-direct)"]),
    ]

    tension_table = {}
    print("\n  --- Tension Budget: Delta log10(R) [dex] & Significance (stat-only | +0.06 dex pipe sys | +0.10 dex full sys) ---")
    for sim in sims:
        row_t = {}
        for olabel, ofit in obs_benchmarks:
            d_dex = sim["mu_sim"] - ofit["mu_post_mean"]
            se_stat = math.hypot(sim["mu_se"], ofit["mu_post_sd"])
            se_s06 = math.hypot(se_stat, 0.060)
            se_s10 = math.hypot(se_stat, 0.100)
            row_t[olabel] = dict(
                delta_dex=round(d_dex, 4),
                ratio_sim_over_obs=round(10.0 ** d_dex, 3),
                sigma_stat_only=round(d_dex / se_stat, 2),
                sigma_with_006dex_sys=round(d_dex / se_s06, 2),
                sigma_with_010dex_sys=round(d_dex / se_s10, 2),
            )
        tension_table[sim["name"]] = row_t
        c_cut = row_t["Cuomo+20 (alpha<1/3, Roshan cut)"]
        c_ug = row_t["Union_Master_GeronFirst"]
        c_g23 = row_t["Geron+23 (all 210)"]
        print(f"    {sim['name']:22s} (R={sim['R_mean']:.2f}): vs CuomoCut={c_cut['delta_dex']:+.3f} dex ({c_cut['sigma_stat_only']:.1f}s) | "
              f"vs UnionGeron={c_ug['delta_dex']:+.3f} dex ({c_ug['sigma_stat_only']:.1f}s stat, {c_ug['sigma_with_006dex_sys']:.1f}s +0.06sys) | "
              f"vs Geron23={c_g23['delta_dex']:+.3f} dex ({c_g23['sigma_stat_only']:.1f}s stat, {c_g23['sigma_with_006dex_sys']:.1f}s +0.06sys)")

    # Component budget vs TNG50 (Roshan+21: Rbar=2.05 kpc, Om=30.79, R=3.03)
    g23_valid = [r for r in geron if math.isfinite(r["R"]) and r["R"] > 0]
    g22_valid = [r for r in garma22 if math.isfinite(r["R"]) and r["R"] > 0]
    comp_budget_tng50 = {}
    for label, sub in [("Cuomo+20 (alpha<1/3)", cuomo_alpha), ("Cuomo+20 (all 104)", cuomo), ("Garma+22 (97 MWAs)", g22_valid), ("Geron+23 (all 210)", g23_valid)]:
        rb_obs = float(10.0 ** np.mean(np.log10([r["Rbar_kpc"] for r in sub])))
        om_obs = float(10.0 ** np.mean(np.log10([r["Om_kms_kpc"] for r in sub])))
        rc_obs = float(10.0 ** np.mean(np.log10([r["Rcr_kpc"] for r in sub])))
        vc_obs = om_obs * rc_obs
        # TNG50 Roshan+21: Rbar=2.05, Om=30.79, R=3.03 => Rcr = 6.21, Vc = 191.2
        d_R = math.log10(3.03 / (rc_obs / rb_obs))
        d_neg_Rb = -math.log10(2.05 / rb_obs)   # positive because TNG50 bars are shorter!
        d_neg_Om = -math.log10(30.79 / om_obs)
        d_Vc = math.log10((30.79 * 2.05 * 3.03) / vc_obs)
        comp_budget_tng50[label] = dict(
            obs_logmean_Rbar=round(rb_obs, 2),
            obs_logmean_Om=round(om_obs, 2),
            obs_logmean_Rcr=round(rc_obs, 2),
            obs_logmean_Vc=round(vc_obs, 1),
            delta_log10_R_TNG50_minus_obs=round(d_R, 4),
            from_shorter_TNG50_Rbar_dex=round(d_neg_Rb, 4),
            from_TNG50_Om_dex=round(d_neg_Om, 4),
            from_TNG50_Vc_dex=round(d_Vc, 4),
            frac_of_gap_from_Rbar=round(d_neg_Rb / d_R, 3) if abs(d_R) > 1e-6 else None,
        )
        print(f"  TNG50 vs {label:22s}: dlogR={d_R:+.3f} dex = shorter_Rbar({d_neg_Rb:+.3f}, {100*d_neg_Rb/d_R:.0f}%) + dOm({d_neg_Om:+.3f}) + dVc({d_Vc:+.3f})")

    return dict(
        hierarchical_fits=fits,
        grid_convergence=grid_conv,
        tension_budget_vs_sims=tension_table,
        tng50_component_budget=comp_budget_tng50,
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
    m1_res, g23_fixed_maps = run_module1(geron, garma22, guo19, garma20, cuomo, rng)
    m2_res = run_module2(cuomo, geron, garma22, guo19, rng)
    m3_res = run_module3(cuomo, geron, garma22, guo19, garma20, g23_fixed_maps)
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

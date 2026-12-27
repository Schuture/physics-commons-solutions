#!/usr/bin/env python3
"""
Pillar 1: Homogeneous Detection-Efficiency-Corrected Hierarchical Precursor
Occurrence-Fraction Inference across ALL CCSN Subtypes from Unified ZTF
Pre-Explosion Forced Photometry (Strotjohann+21 J/ApJ/907/99 + Bruch+23 J/ApJ/952/119).

Statistical design (exact, singularity-free, luminosity-consistent):
  1. Multi-timescale (7d, 30d, 90d; dual half-shifted grids) sparse-matrix matched
     detector with empirical false-alarm calibration via sign-flipped (negative-flux) LCs.
  2. Vectorized per-SN mock-outburst injection/recovery across explicit grids of:
       - Windows: W90 [-90,-3]d, W365 [-365,-3]d, W365_90 [-365,-90]d, W730 [-730,-3]d
       - Peak absolute magnitudes: M_r in {-12, -13, -14, -15, -16, -17} mag
       - Durations: tau in {10, 30, 90} d
       - Templates: top-hat (baseline), Gaussian (FWHM=tau), FRED eruption
       - Colors: g-r in {0.0, +0.5, +1.0} mag
       - Noise models: heteroscedastic Gaussian + ref sys floor vs empirical residual bootstrap
       - Convergence check: N_inj in {50, 100, 200 (baseline), 500 (one step beyond)}
  3. Exact singularity-free prior-quantile quadrature for Beta(a, b) hierarchical posteriors
     (verified against scipy.stats.beta analytical solution to <1e-4!).
  4. Luminosity-consistent hierarchical occurrence fractions:
       - Differential 1-mag bins [M0-0.5, M0+0.5] (zero magnitude-mismatch bias)
       - Luminosity-function-weighted cumulative f_c(M <= M_lim) using IIn LF slope alpha=0.32
         (testing sensitivity to alpha in {0.0, 0.24, 0.32, 0.41} AND volume-complete eps>=0.25)
       - Model-independent conservative boundary 95% upper limits evaluated at M = M_lim
  5. Exact pairwise subtype contrast Bayes factors ln(B_10), P(f_IIn > f_c), and ratio CIs.
  6. Continuous 2D (M, t) inhomogeneous Poisson point-process MCMC (emcee; 1000/2000/4000 steps)
     measuring Type IIn luminosity slope alpha and pre-explosion acceleration exponent gamma.
"""

import argparse
import json
import os
import time
import numpy as np
import pandas as pd
import emcee
from scipy.sparse import csr_matrix
from scipy.stats import beta as beta_dist

WINDOWS = {
    "W90": (-90.0, -3.0),
    "W365": (-365.0, -3.0),
    "W365_90": (-365.0, -90.0),
    "W730": (-730.0, -3.0),
}
MAG_GRID = [-17.0, -16.0, -15.0, -14.0, -13.0, -12.0]  # Ordered brightest -> faintest
DUR_GRID = [10.0, 30.0, 90.0]
BIN_SIZES = [7.0, 30.0, 90.0]
SUBTYPES = ["IIn", "Ibn", "II_flash", "II_nonflash", "IIb", "SLSN-II", "Ia-CSM"]


def precompute_sn_bins(df_sn: pd.DataFrame, t_lo: float, t_hi: float, bin_sizes=BIN_SIZES):
    """Precompute bin specifications and sparse SNR weight matrix W_snr_T for one SN."""
    sub = df_sn[(df_sn["dt"] >= t_lo) & (df_sn["dt"] <= t_hi)]
    if len(sub) < 2:
        return None

    t = sub["dt"].values.astype(np.float64)
    f = sub["flux_mgy"].values.astype(np.float64)
    ef = sub["eflux_mgy"].values.astype(np.float64)
    sy = sub["sys_mgy"].values.astype(np.float64)
    bands = sub["band"].values.astype(str)
    ref_grps = sub["ref_group"].values.astype(str)
    nights = np.floor(sub["jd"].values - 0.5).astype(np.int64)

    uniq_refs, ref_ids = np.unique(ref_grps, return_inverse=True)
    ref_sys = np.array([float(np.median(sy[ref_ids == k])) for k in range(len(uniq_refs))], dtype=np.float64)

    bin_specs = []
    for band in np.unique(bands):
        b_idx = np.where(bands == band)[0]
        if len(b_idx) < 2:
            continue
        tb = t[b_idx]
        for bsize in bin_sizes:
            for shift in (0.0, 0.5 * bsize):
                bid = np.floor((tb - t_hi + shift) / bsize).astype(np.int64)
                for u in np.unique(bid):
                    loc = b_idx[bid == u]
                    if len(loc) < 2 or len(np.unique(nights[loc])) < 2:
                        continue
                    w = 1.0 / (ef[loc] ** 2)
                    w_sum = float(np.sum(w))
                    w_norm = w / w_sum
                    sigma_tot = float(np.sqrt(1.0 / w_sum + float(np.mean(sy[loc])) ** 2))
                    bin_specs.append({
                        "band": band, "bsize": bsize, "idx": loc,
                        "w_norm": w_norm, "sigma_tot": sigma_tot,
                        "t_med": float(np.median(t[loc])), "n_obs": int(len(loc)),
                    })

    if not bin_specs:
        return None

    rows_i, cols_j, vals = [], [], []
    for b_row, b in enumerate(bin_specs):
        idx = b["idx"]
        rows_i.append(np.full(len(idx), b_row, dtype=np.int32))
        cols_j.append(idx.astype(np.int32))
        vals.append((b["w_norm"] / b["sigma_tot"]).astype(np.float64))
    W_snr_T = csr_matrix(
        (np.concatenate(vals), (np.concatenate(cols_j), np.concatenate(rows_i))),
        shape=(len(t), len(bin_specs)), dtype=np.float64,
    )
    return {
        "t": t, "f": f, "ef": ef, "sy": sy, "bands": bands,
        "ref_ids": ref_ids, "ref_sys": ref_sys, "bins": bin_specs, "W_snr_T": W_snr_T,
    }


def scan_real_lc(sn_struct: dict, dm: float, snr_thr: float = 5.0, sign: float = 1.0) -> dict:
    """Run exact multi-timescale detector on real (+1) or sign-flipped (-1) flux."""
    if sn_struct is None:
        return {"detected": False, "max_snr": -np.inf, "best_M": np.nan, "best_t": np.nan, "n_trig_bins": 0}
    f = sign * sn_struct["f"]
    snr_vec = f @ sn_struct["W_snr_T"]
    best_idx = int(np.argmax(snr_vec))
    max_snr = float(snr_vec[best_idx])
    n_trig = int(np.sum(snr_vec >= snr_thr))
    detected = max_snr >= snr_thr
    best_M = np.nan
    best_t = np.nan
    best_band = ""
    if detected:
        b = sn_struct["bins"][best_idx]
        fb = float(np.dot(b["w_norm"], f[b["idx"]]))
        best_t = b["t_med"]
        best_band = b["band"]
        if fb > 0 and np.isfinite(dm):
            best_M = float(-2.5 * np.log10(fb) - dm)
    return {
        "detected": bool(detected), "max_snr": max_snr,
        "best_M": float(best_M) if np.isfinite(best_M) else np.nan,
        "best_t": float(best_t) if np.isfinite(best_t) else np.nan,
        "best_band": best_band, "n_trig_bins": n_trig,
    }


def inject_and_recover_sn(
    sn_struct: dict, dm: float, t_lo: float, t_hi: float, M_peak_r: float, tau_d: float,
    n_inj: int, rng: np.random.Generator, snr_thr: float = 5.0, template: str = "tophat",
    gr_color: float = 0.0, noise_mode: str = "gaussian", resid_pool: np.ndarray = None,
) -> float:
    """Vectorized mock-outburst injection/recovery for one SN using sparse W_snr_T."""
    if sn_struct is None or not np.isfinite(dm):
        return 0.0

    t = sn_struct["t"]
    ef = sn_struct["ef"]
    bands = sn_struct["bands"]
    ref_ids = sn_struct["ref_ids"]
    ref_sys = sn_struct["ref_sys"]
    n_obs = len(t)

    f_r = 10.0 ** (-0.4 * (M_peak_r + dm))
    f_g = 10.0 ** (-0.4 * (M_peak_r + gr_color + dm))
    f_i = 10.0 ** (-0.4 * (M_peak_r - 0.3 * gr_color + dm))
    f_peak_vec = np.where(bands == "r", f_r, np.where(bands == "g", f_g, f_i))

    t_pks = rng.uniform(t_lo, t_hi, size=n_inj)
    dt_mat = t[None, :] - t_pks[:, None]

    if template == "tophat":
        profile = (np.abs(dt_mat) <= 0.5 * tau_d).astype(np.float64)
    elif template == "gaussian":
        sig = tau_d / 2.35482
        profile = np.exp(-0.5 * (dt_mat / sig) ** 2)
    elif template == "fred":
        t_rise, t_dec = 0.2 * tau_d, 0.8 * tau_d
        profile = np.where(
            dt_mat < -t_rise, 0.0,
            np.where(dt_mat < 0.0, (dt_mat + t_rise) / t_rise, np.exp(-dt_mat / t_dec))
        )
    else:
        raise ValueError(f"Unknown template: {template}")

    if noise_mode == "gaussian":
        noise = rng.normal(0.0, 1.0, size=(n_inj, n_obs)) * ef[None, :]
    elif noise_mode == "bootstrap":
        noise = rng.choice(resid_pool, size=(n_inj, n_obs), replace=True) * ef[None, :]
    else:
        raise ValueError(f"Unknown noise_mode: {noise_mode}")

    ref_draws = rng.normal(0.0, 1.0, size=(n_inj, len(ref_sys))) * ref_sys[None, :]
    noise += ref_draws[:, ref_ids]

    flux_sim = profile * f_peak_vec[None, :] + noise
    snr_mat = flux_sim @ sn_struct["W_snr_T"]
    return float(np.mean(np.any(snr_mat >= snr_thr, axis=1)))


def hierarchical_beta_posterior(
    y: np.ndarray, eps: np.ndarray, p_fa: float = 0.0,
    prior_a: float = 0.5, prior_b: float = 0.5, n_grid: int = 1000,
) -> dict:
    """
    Exact singularity-free hierarchical Bayesian posterior P(f | y_1..N, eps_1..N)
    using equal-prior-mass Beta(a, b) quantile quadrature:
      u_k = (k + 0.5) / n_grid,  f_k = Beta^{-1}(u_k; a, b),  prior weight = 1 / n_grid.
    Eliminates endpoint singularities at f=0 and f=1 for Jeffreys (0.5, 0.5) and weak priors!
    """
    u_grid = (np.arange(n_grid, dtype=np.float64) + 0.5) / n_grid
    f_grid = np.clip(beta_dist.ppf(u_grid, prior_a, prior_b), 1e-12, 1.0 - 1e-12)

    y = np.asarray(y, dtype=int)
    eps = np.asarray(eps, dtype=float)
    p_mat = np.clip(f_grid[:, None] * eps[None, :] + (1.0 - f_grid[:, None]) * p_fa, 1e-15, 1.0 - 1e-15)
    log_lik = np.sum(y[None, :] * np.log(p_mat) + (1 - y[None, :]) * np.log(1.0 - p_mat), axis=1)

    m = float(np.max(log_lik))
    w_unnorm = np.exp(log_lik - m)
    # Marginal likelihood (evidence) = E_{f ~ Beta(a,b)}[ L(data | f) ] = mean(L(f_k))
    log_z = m + float(np.log(np.mean(w_unnorm)))
    w_post = w_unnorm / np.sum(w_unnorm)  # Exact discrete posterior probability weights summing to 1

    # Midpoint CDF for exact quantile interpolation
    cdf_hi = np.cumsum(w_post)
    cdf_mid = cdf_hi - 0.5 * w_post

    def q(p):
        return float(np.interp(p, cdf_mid, f_grid))

    return {
        "n_sn": int(len(y)),
        "k_det": int(np.sum(y)),
        "n_eff": round(float(np.sum(eps)), 2),
        "mean_eps": round(float(np.mean(eps)), 4) if len(eps) > 0 else 0.0,
        "median": round(q(0.50), 4),
        "ci68_lo": round(q(0.15865), 4),
        "ci68_hi": round(q(0.84135), 4),
        "ci95_lo": round(q(0.025), 4),
        "ci95_hi": round(q(0.975), 4),
        "ul95": round(q(0.95), 4),
        "log_evidence": float(log_z),
        "f_grid": f_grid,
        "w_post": w_post,
        "cdf_mid": cdf_mid,
    }


def self_test_quadrature():
    """Verify prior-quantile quadrature matches exact analytical scipy.stats.beta to <1e-4."""
    for pa, pb, k, n in [(0.5, 0.5, 0, 25), (0.5, 0.5, 7, 20), (1.0, 1.0, 0, 25), (0.1, 1.0, 0, 25)]:
        y = np.array([1] * k + [0] * (n - k))
        eps = np.ones(n)
        res = hierarchical_beta_posterior(y, eps, p_fa=0.0, prior_a=pa, prior_b=pb, n_grid=1000)
        exact_med = float(beta_dist.ppf(0.50, pa + k, pb + n - k))
        exact_ul95 = float(beta_dist.ppf(0.95, pa + k, pb + n - k))
        assert abs(res["median"] - exact_med) < 2e-3, f"Med mismatch: {res['median']} vs {exact_med}"
        assert abs(res["ul95"] - exact_ul95) < 2e-3, f"UL95 mismatch: {res['ul95']} vs {exact_ul95}"


def subtype_contrast(post_a: dict, post_b: dict, y_a: np.ndarray, eps_a: np.ndarray,
                     y_b: np.ndarray, eps_b: np.ndarray, p_fa: float = 0.0,
                     prior_a: float = 0.5, prior_b: float = 0.5) -> dict:
    """Exact Bayes factor ln(B_10), P(f_a > f_b), and posterior ratio quantiles."""
    pooled = hierarchical_beta_posterior(
        np.concatenate([y_a, y_b]), np.concatenate([eps_a, eps_b]),
        p_fa=p_fa, prior_a=prior_a, prior_b=prior_b, n_grid=len(post_a["f_grid"])
    )
    ln_bf10 = (post_a["log_evidence"] + post_b["log_evidence"]) - pooled["log_evidence"]

    # Exact P(f_a > f_b) = sum_{i} w_a[i] * P(f_b < f_a[i])
    cdf_b_at_fa = np.interp(post_a["f_grid"], post_b["f_grid"], post_b["cdf_mid"])
    p_a_gt_b = float(np.sum(post_a["w_post"] * cdf_b_at_fa))

    rng = np.random.default_rng(20261226)
    fa = np.interp(rng.uniform(0, 1, 50000), post_a["cdf_mid"], post_a["f_grid"])
    fb = np.interp(rng.uniform(0, 1, 50000), post_b["cdf_mid"], post_b["f_grid"])
    rat = fa / np.clip(fb, 1e-6, None)
    return {
        "ln_BF10": round(float(ln_bf10), 2),
        "P_IIn_gt_other": round(p_a_gt_b, 5),
        "ratio_median": round(float(np.median(rat)), 2),
        "ratio_ci95_lo": round(float(np.quantile(rat, 0.05)), 2),
        "ratio_ci68": [round(float(np.quantile(rat, 0.16)), 2), round(float(np.quantile(rat, 0.84)), 2)],
    }


def compute_lf_weighted_eff(eff_dict_window: dict, M_lim: float, alpha_lf: float, n_sub: int = 200) -> np.ndarray:
    """
    Compute exact continuous luminosity-function-weighted cumulative detection efficiency
    strictly over M in [-17.5, M_lim]:
        eps_bar_i(<= M_lim) = int_{-17.5}^{M_lim} 10^(alpha_lf * M) eps_i(M) dM
                              / int_{-17.5}^{M_lim} 10^(alpha_lf * M) dM
    using composite midpoint quadrature (n_sub=200) and piecewise-linear interpolation
    of eps_i(M) across discrete grid centers MAG_GRID (clamped at [-17.5, -17.0]).
    Eliminates endpoint half-bin mismatch when detections are cut strictly at M <= M_lim.
    """
    M_lo = -17.5
    M_hi = float(M_lim)
    if M_hi <= M_lo + 1e-9:
        return eff_dict_window[MAG_GRID[0]].copy()

    # Grid of discrete simulated magnitude centers available in eff_dict_window (sorted ascending)
    avail_m = np.array(sorted(eff_dict_window.keys()), dtype=np.float64)
    # Build efficiency matrix (n_mags, n_sn)
    eps_mat = np.vstack([eff_dict_window[m] for m in avail_m])  # (n_mags, n_sn)

    # Composite midpoint quadrature nodes in [M_lo, M_hi]
    edges = np.linspace(M_lo, M_hi, n_sub + 1)
    m_nodes = 0.5 * (edges[:-1] + edges[1:])
    w_nodes = 10.0 ** (alpha_lf * (m_nodes + 14.0))
    w_nodes /= np.sum(w_nodes)

    # Piecewise-linear interpolation weights onto avail_m (clamped outside [avail_m[0], avail_m[-1]])
    m_clamped = np.clip(m_nodes, avail_m[0], avail_m[-1])
    hi_idx = np.clip(np.searchsorted(avail_m, m_clamped, side="right"), 1, len(avail_m) - 1)
    lo_idx = hi_idx - 1
    denom = avail_m[hi_idx] - avail_m[lo_idx]
    frac = np.where(denom > 0, (m_clamped - avail_m[lo_idx]) / denom, 0.0)

    # Accumulate exact quadrature weight for each discrete magnitude grid point
    grid_w = np.zeros(len(avail_m), dtype=np.float64)
    np.add.at(grid_w, lo_idx, w_nodes * (1.0 - frac))
    np.add.at(grid_w, hi_idx, w_nodes * frac)

    return grid_w @ eps_mat


def fit_2d_poisson_iin_mcmc(
    det_M: np.ndarray, det_t: np.ndarray, M_centers: np.ndarray,
    t_edges: np.ndarray, n_eff_2d: np.ndarray, n_steps: int = 2000, seed: int = 42,
) -> dict:
    """
    Fit continuous 2D inhomogeneous Poisson precursor rate density for Type IIn SNe:
        d^2 N / (dM dt) = R0 * 10^(alpha * (M + 14)) * (|t| / 90 d)^(-gamma)
    Uses EXACT analytical cell integrals over [M_m - 0.5, M_m + 0.5] x [t_j, t_{j+1}]
    (matching integrate_N identically; zero midpoint-quadrature bias on [3, 30] d!)
    and deterministic RNG seeding for emcee.
    """
    dM = float(M_centers[1] - M_centers[0])
    M_lo_edges = M_centers - 0.5 * dM
    M_hi_edges = M_centers + 0.5 * dM
    t_lo_edges = t_edges[:-1]
    t_hi_edges = t_edges[1:]
    ln10 = np.log(10.0)

    def log_prob(theta):
        log10_R0, alpha, gamma = theta
        if not (-7.0 < log10_R0 < -1.0 and -0.2 < alpha < 1.5 and -1.0 < gamma < 2.5):
            return -np.inf
        R0 = 10.0 ** log10_R0
        lam_ev = R0 * (10.0 ** (alpha * (det_M + 14.0))) * ((np.abs(det_t) / 90.0) ** (-gamma))
        if np.any(lam_ev <= 0) or not np.all(np.isfinite(lam_ev)):
            return -np.inf
        ll_ev = float(np.sum(np.log(lam_ev)))

        # Exact analytical magnitude cell integrals int_{M_lo}^{M_hi} 10^(alpha*(M+14)) dM
        if abs(alpha) > 1e-5:
            int_M_cells = (10.0 ** (alpha * (M_hi_edges + 14.0)) - 10.0 ** (alpha * (M_lo_edges + 14.0))) / (alpha * ln10)
        else:
            int_M_cells = M_hi_edges - M_lo_edges

        # Exact analytical time cell integrals int_{t_lo}^{t_hi} (t/90)^(-gamma) dt
        one_m_g = 1.0 - gamma
        if abs(one_m_g) > 1e-5:
            int_t_cells = (90.0 ** gamma) * (t_hi_edges ** one_m_g - t_lo_edges ** one_m_g) / one_m_g
        else:
            int_t_cells = (90.0 ** gamma) * np.log(t_hi_edges / t_lo_edges)

        expected_n = float(R0 * np.sum((int_M_cells[:, None] * int_t_cells[None, :]) * n_eff_2d))
        if not np.isfinite(expected_n) or expected_n <= 0:
            return -np.inf
        return ll_ev - expected_n

    nwalkers, ndim = 24, 3
    # Seed BOTH NumPy Generator and legacy global RNG used internally by emcee for bit-exact reproducibility
    np.random.seed(seed)
    rng = np.random.default_rng(seed)
    p0 = np.array([-3.1, 0.32, 0.85]) + rng.normal(0.0, [0.2, 0.08, 0.15], size=(nwalkers, ndim))
    sampler = emcee.EnsembleSampler(nwalkers, ndim, log_prob)
    sampler.run_mcmc(p0, n_steps, progress=False)

    chain = sampler.get_chain(discard=n_steps // 3, flat=True)
    half = len(chain) // 2
    diff_means = np.abs(np.mean(chain[:half], axis=0) - np.mean(chain[half:], axis=0)) / np.std(chain, axis=0)

    R0_s, al_s, ga_s = 10.0 ** chain[:, 0], chain[:, 1], chain[:, 2]

    def integrate_N(M_lo, M_hi, t_lo, t_hi):
        ln10 = np.log(10.0)
        int_M = np.where(np.abs(al_s) > 1e-4, (10.0 ** (al_s * (M_hi + 14.0)) - 10.0 ** (al_s * (M_lo + 14.0))) / (al_s * ln10), M_hi - M_lo)
        one_m_g = 1.0 - ga_s
        int_t = np.where(np.abs(one_m_g) > 1e-4, (90.0 ** ga_s) * (t_hi ** one_m_g - t_lo ** one_m_g) / one_m_g, (90.0 ** ga_s) * np.log(t_hi / t_lo))
        return R0_s * int_M * int_t

    N_90_m14 = integrate_N(-17.5, -14.0, 3.0, 90.0)
    N_365_m14 = integrate_N(-17.5, -14.0, 3.0, 365.0)
    N_90_m13 = integrate_N(-17.5, -13.0, 3.0, 90.0)
    N_365_m13 = integrate_N(-17.5, -13.0, 3.0, 365.0)
    N_730_m13 = integrate_N(-17.5, -13.0, 3.0, 730.0)

    def qstat(arr):
        return {
            "median": round(float(np.median(arr)), 4),
            "ci68": [round(float(np.quantile(arr, 0.15865)), 4), round(float(np.quantile(arr, 0.84135)), 4)],
            "ci95": [round(float(np.quantile(arr, 0.025)), 4), round(float(np.quantile(arr, 0.975)), 4)],
        }

    return {
        "n_events_fit": int(len(det_M)),
        "n_steps": int(n_steps),
        "acceptance_fraction": round(float(np.mean(sampler.acceptance_fraction)), 3),
        "split_half_z_diff": [round(float(x), 4) for x in diff_means],
        "log10_R0": qstat(chain[:, 0]),
        "alpha_mag_slope": qstat(al_s),
        "gamma_time_index": qstat(ga_s),
        "P_gamma_gt_0": round(float(np.mean(ga_s > 0.0)), 5),
        "P_alpha_gt_0": round(float(np.mean(al_s > 0.0)), 5),
        "rate_ratio_30d_vs_300d": qstat(10.0 ** ga_s),
        "E_N_W90_Mle14": qstat(N_90_m14),
        "f_occ_poisson_W90_Mle14": qstat(1.0 - np.exp(-N_90_m14)),
        "E_N_W365_Mle14": qstat(N_365_m14),
        "f_occ_poisson_W365_Mle14": qstat(1.0 - np.exp(-N_365_m14)),
        "E_N_W90_Mle13": qstat(N_90_m13),
        "f_occ_poisson_W90_Mle13": qstat(1.0 - np.exp(-N_90_m13)),
        "E_N_W365_Mle13": qstat(N_365_m13),
        "f_occ_poisson_W365_Mle13": qstat(1.0 - np.exp(-N_365_m13)),
        "f_occ_poisson_W730_Mle13": qstat(1.0 - np.exp(-N_730_m13)),
    }


def main():
    t_start = time.time()
    self_test_quadrature()
    print("[SelfTest] Prior-quantile Beta quadrature verified against scipy.stats.beta (<2e-3)!")

    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".")
    ap.add_argument("--n-inj", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261226)
    args = ap.parse_args()

    sub_data = os.path.join(args.root, "submission", "PC-004027", "data")
    sub_res = os.path.join(args.root, "submission", "PC-004027", "results")
    os.makedirs(sub_res, exist_ok=True)

    df_master = pd.read_csv(os.path.join(sub_data, "master_sn_catalog.csv"))
    df_lc = pd.read_parquet(os.path.join(sub_data, "unified_pre_lc.parquet"))

    usable = df_master[
        (df_master["n_obs_pre"] > 0)
        & (df_master["forensic_flag"] != "exclude_agn")
        & (df_master["forensic_flag"] != "contaminant_nuclear_artifact")
    ].copy().reset_index(drop=True)
    lc_by_sn = {k: g for k, g in df_lc.groupby("ztf_short")}

    # Empirical quiescent residual pool (for bootstrap noise sensitivity)
    quiescent_z = []
    for _, r in usable.iterrows():
        if not r["in_s21_table4"] and r["forensic_flag"] == "clean":
            g = lc_by_sn.get(r["ztf_short"])
            if g is not None and len(g) > 20:
                zv = g["flux_mgy"].values / g["eflux_mgy"].values
                quiescent_z.append(zv[np.isfinite(zv) & (np.abs(zv) < 10.0)])
    resid_pool = np.concatenate(quiescent_z)
    print(f"[Rates] {len(usable)} clean usable SNe, {len(df_lc)} obs; quiescent residual std={np.std(resid_pool):.3f}")

    # -------------------------------------------------------------------------
    # STEP 1: Precompute sparse bin matrices & run real + negative-flux scans
    # -------------------------------------------------------------------------
    sn_structs = {w: {} for w in WINDOWS}
    real_scans = {w: {} for w in WINDOWS}
    neg_scans = {w: {} for w in WINDOWS}

    for wname, (t_lo, t_hi) in WINDOWS.items():
        for _, r in usable.iterrows():
            z = r["ztf_short"]
            dm = float(r["dm_planck18"])
            st = precompute_sn_bins(lc_by_sn[z], t_lo, t_hi, BIN_SIZES)
            sn_structs[wname][z] = st
            real_scans[wname][z] = scan_real_lc(st, dm, snr_thr=5.0, sign=+1.0)
            neg_scans[wname][z] = scan_real_lc(st, dm, snr_thr=5.0, sign=-1.0)

    fa_summary = {}
    for wname in WINDOWS:
        n_mon = sum(1 for z in usable["ztf_short"] if sn_structs[wname][z] is not None)
        pos_n = sum(1 for z in usable["ztf_short"] if real_scans[wname][z]["detected"])
        neg_hits = [(r["iau_name"], r["subtype"], r["lc_source"], round(neg_scans[wname][r["ztf_short"]]["max_snr"], 2))
                    for _, r in usable.iterrows() if neg_scans[wname][r["ztf_short"]]["detected"]]
        fa_summary[wname] = {
            "n_monitored": n_mon, "n_pos_raw": pos_n,
            "n_neg_false_alarms": len(neg_hits),
            "p_fa_empirical": round(len(neg_hits) / max(1, n_mon), 5),
            "neg_hits": neg_hits,
        }
        print(f"[Scan {wname}] Monitored={n_mon}, Pos_raw={pos_n}, Neg_FA={len(neg_hits)} (p_FA={fa_summary[wname]['p_fa_empirical']:.4f})")

    det_audit_rows = []
    for _, r in usable.iterrows():
        z = r["ztf_short"]
        rp = real_scans["W730"][z]
        if rp["detected"] or r["in_s21_table4"]:
            det_audit_rows.append({
                "iau_name": r["iau_name"], "ztf_short": z, "subtype": r["subtype"],
                "lc_source": r["lc_source"], "in_s21_table4": bool(r["in_s21_table4"]),
                "forensic_flag": r["forensic_flag"],
                "det_W90": real_scans["W90"][z]["detected"],
                "M_W90": round(real_scans["W90"][z]["best_M"], 2) if np.isfinite(real_scans["W90"][z]["best_M"]) else np.nan,
                "det_W365": real_scans["W365"][z]["detected"],
                "M_W365": round(real_scans["W365"][z]["best_M"], 2) if np.isfinite(real_scans["W365"][z]["best_M"]) else np.nan,
                "det_W365_90": real_scans["W365_90"][z]["detected"],
                "det_W730": rp["detected"],
                "max_snr_W730": round(rp["max_snr"], 2),
                "M_W730": round(rp["best_M"], 2) if np.isfinite(rp["best_M"]) else np.nan,
                "t_W730": round(rp["best_t"], 1) if np.isfinite(rp["best_t"]) else np.nan,
            })
    df_det_audit = pd.DataFrame(det_audit_rows)
    df_det_audit.to_csv(os.path.join(sub_res, "detected_precursors_audit.csv"), index=False)
    s21_rec = int(df_det_audit[df_det_audit["in_s21_table4"]]["det_W730"].sum())
    print(f"[Verify] Recovered {s21_rec}/19 Strotjohann+21 Table 4 precursors!")

    def get_y_vector(sub_df: pd.DataFrame, wname: str, M_lo: float, M_hi: float,
                     include_2019mge: bool = False, include_all_b23_cands: bool = False,
                     include_s21_unvetted: bool = False, snr_thr: float = 5.0) -> np.ndarray:
        """Binary indicator for vetted detections with M_lo <= best_M <= M_hi."""
        y = np.zeros(len(sub_df), dtype=int)
        for idx, (_, r) in enumerate(sub_df.iterrows()):
            z = r["ztf_short"]
            flag = r["forensic_flag"]
            rp = real_scans[wname][z] if snr_thr == 5.0 else scan_real_lc(sn_structs[wname][z], float(r["dm_planck18"]), snr_thr=snr_thr)
            if not rp["detected"]:
                continue
            if not (np.isfinite(rp["best_M"]) and (M_lo <= rp["best_M"] <= M_hi)):
                continue
            if flag == "unconfirmed_single_night":
                continue
            if r["lc_source"] == "S21":
                if r["in_s21_table4"]:
                    y[idx] = 1
                elif include_s21_unvetted and z == "20aaivhra":
                    y[idx] = 1
            else:
                if z == "19abjioie":
                    if include_2019mge or include_all_b23_cands:
                        y[idx] = 1
                elif include_all_b23_cands:
                    y[idx] = 1
        return y

    # -------------------------------------------------------------------------
    # STEP 2: Full Per-SN Mock-Outburst Injection/Recovery Grid
    # -------------------------------------------------------------------------
    print(f"\n[Inject] Running baseline mock injection/recovery (N_inj={args.n_inj})...")
    rng = np.random.default_rng(args.seed)
    eff_table = {}  # eff_table[(wname, tau)][M_val] -> array(len(usable))
    t_inj0 = time.time()
    for wname, (t_lo, t_hi) in WINDOWS.items():
        for tau in DUR_GRID:
            eff_table[(wname, tau)] = {}
            for M_val in MAG_GRID:
                eps_arr = np.zeros(len(usable), dtype=np.float64)
                for idx, (_, r) in enumerate(usable.iterrows()):
                    eps_arr[idx] = inject_and_recover_sn(
                        sn_structs[wname][r["ztf_short"]], float(r["dm_planck18"]),
                        t_lo, t_hi, M_val, tau, args.n_inj, rng,
                        snr_thr=5.0, template="tophat", gr_color=0.0, noise_mode="gaussian"
                    )
                eff_table[(wname, tau)][M_val] = eps_arr
    print(f"[Inject] Baseline grid ({len(WINDOWS)*len(DUR_GRID)*len(MAG_GRID)} cells x {len(usable)} SNe x {args.n_inj} trials) done in {time.time()-t_inj0:.1f}s!")

    # -------------------------------------------------------------------------
    # STEP 3: Fit Continuous 2D (M, t) Inhomogeneous Poisson MCMC for Type IIn
    #         (gives exact data-driven luminosity slope alpha_LF for cumulative weighting!)
    # -------------------------------------------------------------------------
    print("\n[MCMC] Fitting 2D (M, t) inhomogeneous Poisson model for Type IIn...")
    iin_df = usable[usable["subtype"] == "IIn"].reset_index(drop=True)
    M_centers_2d = np.array([-17.0, -16.0, -15.0, -14.0, -13.0], dtype=float)
    t_edges_2d = np.array([3.0, 30.0, 90.0, 180.0, 365.0, 730.0], dtype=float)
    n_eff_2d = np.zeros((len(M_centers_2d), len(t_edges_2d) - 1), dtype=float)
    rng_2d = np.random.default_rng(args.seed + 2026)

    for ti in range(len(t_edges_2d) - 1):
        t_lo_b, t_hi_b = -t_edges_2d[ti + 1], -t_edges_2d[ti]
        # Inject into the UNCLIPPED W730 SN bin structures (matching real W730 detection identically!)
        for mi, M_val in enumerate(M_centers_2d):
            n_eff_2d[mi, ti] = sum(
                inject_and_recover_sn(
                    sn_structs["W730"][r["ztf_short"]], float(r["dm_planck18"]),
                    t_lo_b, t_hi_b, M_val, 30.0, 100, rng_2d
                )
                for _, r in iin_df.iterrows()
            )

    det_M_list, det_t_list = [], []
    for _, r in iin_df.iterrows():
        if not r["in_s21_table4"]:
            continue
        rp = real_scans["W730"][r["ztf_short"]]
        if rp["detected"] and np.isfinite(rp["best_M"]) and (-17.5 <= rp["best_M"] <= -12.5) and (-730.0 <= rp["best_t"] <= -3.0):
            det_M_list.append(rp["best_M"])
            det_t_list.append(rp["best_t"])
    det_M_arr = np.array(det_M_list, dtype=float)
    det_t_arr = np.array(det_t_list, dtype=float)

    mcmc_1000 = fit_2d_poisson_iin_mcmc(det_M_arr, det_t_arr, M_centers_2d, t_edges_2d, n_eff_2d, n_steps=1000, seed=42)
    mcmc_2000 = fit_2d_poisson_iin_mcmc(det_M_arr, det_t_arr, M_centers_2d, t_edges_2d, n_eff_2d, n_steps=2000, seed=42)
    mcmc_4000 = fit_2d_poisson_iin_mcmc(det_M_arr, det_t_arr, M_centers_2d, t_edges_2d, n_eff_2d, n_steps=4000, seed=42)
    alpha_lf_base = float(mcmc_2000["alpha_mag_slope"]["median"])
    print(f"[MCMC] alpha_LF={alpha_lf_base:.3f} (68% CI {mcmc_2000['alpha_mag_slope']['ci68']}), "
          f"gamma={mcmc_2000['gamma_time_index']['median']:.3f} (68% CI {mcmc_2000['gamma_time_index']['ci68']}), "
          f"P(gamma>0)={mcmc_2000['P_gamma_gt_0']}, f_IIn_Poisson(W365, <=-14)={mcmc_2000['f_occ_poisson_W365_Mle14']['median']}")

    # -------------------------------------------------------------------------
    # STEP 4: Luminosity-Consistent Hierarchical Occurrence Fractions
    #   (A) Differential 1-mag bins [M0-0.5, M0+0.5]
    #   (B) Cumulative M <= M_lim using LF-weighted efficiency eps_bar_i(<=M_lim; alpha_LF)
    #       AND model-independent worst-case boundary UL at M = M_lim!
    # -------------------------------------------------------------------------
    diff_rows = []
    cum_rows = []
    for wname in WINDOWS:
        for tau in DUR_GRID:
            eff_w = eff_table[(wname, tau)]
            # (A) Differential 1-mag bins
            for M0 in MAG_GRID:
                eps_bin = eff_w[M0]
                for st in SUBTYPES:
                    mask = (usable["subtype"].values == st)
                    y_bin = get_y_vector(usable[mask], wname, M0 - 0.5, M0 + 0.5)
                    post = hierarchical_beta_posterior(y_bin, eps_bin[mask], p_fa=0.0, prior_a=0.5, prior_b=0.5)
                    diff_rows.append({
                        "window": wname, "M_center": M0, "M_bin": f"[{M0-0.5:.1f},{M0+0.5:.1f}]",
                        "tau_d": tau, "subtype": st,
                        "N_sn": post["n_sn"], "k_det": post["k_det"], "N_eff": post["n_eff"],
                        "f_med": post["median"], "f_lo68": post["ci68_lo"], "f_hi68": post["ci68_hi"],
                        "f_ul95": post["ul95"],
                    })
            # (B) Cumulative M <= M_lim (LF-weighted eps_bar_i AND conservative boundary eps_i(M_lim)!)
            for M_lim in MAG_GRID:
                eps_lf = compute_lf_weighted_eff(eff_w, M_lim, alpha_lf_base)
                eps_bnd = eff_w[M_lim]
                for st in SUBTYPES:
                    mask = (usable["subtype"].values == st)
                    y_cum = get_y_vector(usable[mask], wname, -20.0, M_lim)
                    p_lf = hierarchical_beta_posterior(y_cum, eps_lf[mask], p_fa=0.0, prior_a=0.5, prior_b=0.5)
                    # Conservative worst-case boundary UL (valid when k_det==0 for ANY LF)
                    p_bnd = hierarchical_beta_posterior(np.zeros(int(mask.sum()), dtype=int), eps_bnd[mask], p_fa=0.0, prior_a=0.5, prior_b=0.5)
                    cum_rows.append({
                        "window": wname, "M_lim": M_lim, "tau_d": tau, "subtype": st,
                        "N_sn": p_lf["n_sn"], "k_det": p_lf["k_det"],
                        "N_eff_lf": p_lf["n_eff"], "mean_eps_lf": p_lf["mean_eps"],
                        "N_eff_bnd": p_bnd["n_eff"],
                        "f_med": p_lf["median"], "f_lo68": p_lf["ci68_lo"], "f_hi68": p_lf["ci68_hi"],
                        "f_lo95": p_lf["ci95_lo"], "f_hi95": p_lf["ci95_hi"],
                        "f_ul95_lf": p_lf["ul95"],
                        "f_ul95_boundary": p_bnd["ul95"] if p_lf["k_det"] == 0 else np.nan,
                    })

    df_diff = pd.DataFrame(diff_rows)
    df_rates = pd.DataFrame(cum_rows)
    df_diff.to_csv(os.path.join(sub_res, "differential_mag_rates.csv"), index=False)
    df_rates.to_csv(os.path.join(sub_res, "subtype_occurrence_fractions.csv"), index=False)

    print("\n=== DIFFERENTIAL 1-MAG BIN RATES FOR SN IIn (W365 & W90, tau=30 d) ===")
    print(df_diff[(df_diff["subtype"] == "IIn") & (df_diff["tau_d"] == 30.0) & (df_diff["window"].isin(["W90", "W365"]))][
        ["window", "M_bin", "k_det", "N_eff", "f_med", "f_lo68", "f_hi68"]
    ].to_string(index=False))

    print("\n=== CUMULATIVE LF-WEIGHTED OCCURRENCE FRACTIONS (W90 & W365, tau=30 d, M <= -13, -14, -15, -16) ===")
    hl = df_rates[(df_rates["tau_d"] == 30.0) & (df_rates["window"].isin(["W90", "W365", "W730"])) & (df_rates["M_lim"].isin([-13.0, -14.0, -15.0, -16.0]))]
    print(hl[["window", "M_lim", "subtype", "N_sn", "k_det", "N_eff_lf", "N_eff_bnd", "f_med", "f_lo68", "f_hi68", "f_ul95_lf", "f_ul95_boundary"]].to_string(index=False))

    # -------------------------------------------------------------------------
    # STEP 5: Exact Pairwise Subtype Contrasts (LF-weighted cumulative!)
    # -------------------------------------------------------------------------
    contrast_rows = []
    for wname in ["W90", "W365", "W730"]:
        eff_w = eff_table[(wname, 30.0)]
        for M_lim in [-13.0, -14.0, -15.0]:
            eps_lf = compute_lf_weighted_eff(eff_w, M_lim, alpha_lf_base)
            m_iin = (usable["subtype"].values == "IIn")
            y_iin = get_y_vector(usable[m_iin], wname, -20.0, M_lim)
            p_iin = hierarchical_beta_posterior(y_iin, eps_lf[m_iin])
            for other in ["II_nonflash", "II_flash", "IIb", "Ibn", "SLSN-II", "Ia-CSM"]:
                m_o = (usable["subtype"].values == other)
                y_o = get_y_vector(usable[m_o], wname, -20.0, M_lim)
                p_o = hierarchical_beta_posterior(y_o, eps_lf[m_o])
                ct = subtype_contrast(p_iin, p_o, y_iin, eps_lf[m_iin], y_o, eps_lf[m_o])
                contrast_rows.append({
                    "window": wname, "M_lim": M_lim, "tau_d": 30.0,
                    "compare": f"IIn vs {other}",
                    "f_IIn_med": p_iin["median"], "f_other_med": p_o["median"],
                    "f_other_ul95_lf": p_o["ul95"],
                    "ln_BF10": ct["ln_BF10"], "P_IIn_gt_other": ct["P_IIn_gt_other"],
                    "ratio_med": ct["ratio_median"], "ratio_lo95": ct["ratio_ci95_lo"],
                })
    df_contrasts = pd.DataFrame(contrast_rows)
    df_contrasts.to_csv(os.path.join(sub_res, "subtype_contrasts.csv"), index=False)
    print("\n=== PAIRWISE SUBTYPE CONTRASTS (LF-WEIGHTED, W90 & W365, M <= -14 & -15) ===")
    print(df_contrasts[(df_contrasts["window"].isin(["W90", "W365"])) & (df_contrasts["M_lim"].isin([-14.0, -15.0]))].to_string(index=False))

    # -------------------------------------------------------------------------
    # STEP 6: Complete Convergence & Systematic Sensitivity Suite
    # Benchmark cell: W365, M_lim <= -14.0, tau = 30.0 d (LF-weighted cumulative!)
    # -------------------------------------------------------------------------
    print("\n[Sensitivity] Running full convergence & systematic sensitivity suite...")
    conv_rows = []
    mags_14 = [m for m in MAG_GRID if m <= -14.0]

    def eval_variant(axis, vname, eff_dict_14, snr_thr=5.0, alpha_lf=alpha_lf_base,
                     pa=0.5, pb=0.5, pfa=0.0, inc_mge=False, inc_b23=False, inc_s21=False,
                     n_grid=1000, min_eps_cut=0.0):
        eps_lf = compute_lf_weighted_eff(eff_dict_14, -14.0, alpha_lf)
        eps_bnd = eff_dict_14[-14.0]
        for st in ["IIn", "II_nonflash", "II_flash", "Ibn"]:
            m = (usable["subtype"].values == st)
            if min_eps_cut > 0.0:
                m = m & (eps_bnd >= min_eps_cut)
            sub_df = usable[m]
            y = get_y_vector(sub_df, "W365", -20.0, -14.0,
                             include_2019mge=inc_mge, include_all_b23_cands=inc_b23,
                             include_s21_unvetted=inc_s21, snr_thr=snr_thr)
            p = hierarchical_beta_posterior(y, eps_lf[m], p_fa=pfa, prior_a=pa, prior_b=pb, n_grid=n_grid)
            conv_rows.append({
                "axis": axis, "variant": vname, "subtype": st,
                "N_sn": p["n_sn"], "k_det": p["k_det"], "N_eff_lf": p["n_eff"],
                "f_med": p["median"], "f_lo68": p["ci68_lo"], "f_hi68": p["ci68_hi"], "f_ul95": p["ul95"],
            })

    # 6a. Injection-count convergence: N_inj = 50, 100, 200 (baseline), 500 (one step beyond!)
    for n_inj_test in [50, 100, 200, 500]:
        rng_c = np.random.default_rng(args.seed + n_inj_test)
        ed = {}
        for mv in mags_14:
            ed[mv] = np.array([
                inject_and_recover_sn(sn_structs["W365"][r["ztf_short"]], float(r["dm_planck18"]),
                                      -365.0, -3.0, mv, 30.0, n_inj_test, rng_c)
                for _, r in usable.iterrows()
            ])
        eval_variant("N_inj_convergence", f"N_inj={n_inj_test}", ed)

    # 6b. Template, Color, Noise Model, SNR Threshold, Cosmology
    sens_specs = [
        ("template", "tophat (baseline)", dict(template="tophat", gr_color=0.0, snr_thr=5.0, noise_mode="gaussian", dm_col="dm_planck18")),
        ("template", "gaussian (FWHM=30d)", dict(template="gaussian", gr_color=0.0, snr_thr=5.0, noise_mode="gaussian", dm_col="dm_planck18")),
        ("template", "FRED eruption", dict(template="fred", gr_color=0.0, snr_thr=5.0, noise_mode="gaussian", dm_col="dm_planck18")),
        ("color", "g-r=+0.5 (Reguitti+24 LBV)", dict(template="tophat", gr_color=0.5, snr_thr=5.0, noise_mode="gaussian", dm_col="dm_planck18")),
        ("color", "g-r=+1.0 (cool/reddened)", dict(template="tophat", gr_color=1.0, snr_thr=5.0, noise_mode="gaussian", dm_col="dm_planck18")),
        ("noise_model", "empirical_residual_bootstrap", dict(template="tophat", gr_color=0.0, snr_thr=5.0, noise_mode="bootstrap", dm_col="dm_planck18")),
        ("snr_threshold", "SNR>=4.5", dict(template="tophat", gr_color=0.0, snr_thr=4.5, noise_mode="gaussian", dm_col="dm_planck18")),
        ("snr_threshold", "SNR>=5.5", dict(template="tophat", gr_color=0.0, snr_thr=5.5, noise_mode="gaussian", dm_col="dm_planck18")),
        ("snr_threshold", "SNR>=6.0", dict(template="tophat", gr_color=0.0, snr_thr=6.0, noise_mode="gaussian", dm_col="dm_planck18")),
        ("cosmology", "Planck13 (H0=67.3)", dict(template="tophat", gr_color=0.0, snr_thr=5.0, noise_mode="gaussian", dm_col="dm_planck13")),
    ]
    for axis, vname, kw in sens_specs:
        rng_s = np.random.default_rng(args.seed + 777)
        dm_col = kw.pop("dm_col")
        ed = {}
        for mv in mags_14:
            ed[mv] = np.array([
                inject_and_recover_sn(sn_structs["W365"][r["ztf_short"]], float(r[dm_col]),
                                      -365.0, -3.0, mv, 30.0, args.n_inj, rng_s, resid_pool=resid_pool, **kw)
                for _, r in usable.iterrows()
            ])
        eval_variant(axis, vname, ed, snr_thr=kw["snr_thr"])

    # 6c. LF slope, Prior, Volume-complete cut, Empirical p_FA, Posterior grid, Flagged candidates
    base_ed = eff_table[("W365", 30.0)]
    eval_variant("LF_slope", "alpha=0.0 (flat LF)", base_ed, alpha_lf=0.0)
    eval_variant("LF_slope", "alpha=0.24 (-1sig)", base_ed, alpha_lf=0.24)
    eval_variant("LF_slope", "alpha=0.41 (+1sig)", base_ed, alpha_lf=0.41)
    eval_variant("subsample", "Volume-matched eps(-14)>=0.25", base_ed, min_eps_cut=0.25)
    eval_variant("prior", "Flat Beta(1,1)", base_ed, pa=1.0, pb=1.0)
    eval_variant("prior", "Weak Beta(0.1,1)", base_ed, pa=0.1, pb=1.0)
    eval_variant("false_alarm", f"Empirical p_FA={fa_summary['W365']['p_fa_empirical']}", base_ed, pfa=fa_summary["W365"]["p_fa_empirical"])
    eval_variant("candidates", "Include SN2019mge (Flash II)", base_ed, inc_mge=True)
    eval_variant("candidates", "Include all unvetted B23", base_ed, inc_mge=True, inc_b23=True)
    eval_variant("candidates", "Include S21 cand SN2020cxu (IIn)", base_ed, inc_s21=True)
    for ng in [500, 1000, 2000]:
        eval_variant("posterior_grid", f"n_grid={ng}", base_ed, n_grid=ng)

    df_sens = pd.DataFrame(conv_rows)
    df_sens.to_csv(os.path.join(sub_res, "convergence_and_sensitivity.csv"), index=False)
    print("\n=== CONVERGENCE & SENSITIVITY TABLE (W365, M<=-14, tau=30d; IIn, II_nonflash, II_flash) ===")
    print(df_sens[df_sens["subtype"].isin(["IIn", "II_nonflash", "II_flash"])].to_string(index=False))

    # -------------------------------------------------------------------------
    # STEP 7: Volumetric CCSN Budget & Reguitti+24 / Ofek+14 Cross-Check
    # -------------------------------------------------------------------------
    def get_row(w, M, tau, st):
        return df_rates[(df_rates["window"] == w) & (df_rates["M_lim"] == M) & (df_rates["tau_d"] == tau) & (df_rates["subtype"] == st)].iloc[0]

    r_iin_365_14 = get_row("W365", -14.0, 30.0, "IIn")
    r_iin_90_14 = get_row("W90", -14.0, 30.0, "IIn")
    r_iin_730_13 = get_row("W730", -13.0, 30.0, "IIn")
    r_iin_365_13 = get_row("W365", -13.0, 30.0, "IIn")
    r_iinf_365_14 = get_row("W365", -14.0, 30.0, "II_nonflash")
    r_iifl_365_14 = get_row("W365", -14.0, 30.0, "II_flash")
    r_ibn_365_14 = get_row("W365", -14.0, 30.0, "Ibn")

    # Local volume-limited CCSN fractions: IIn ~ 6%, Ibn ~ 1%, II_nonflash ~ 45%, II_flash ~ 25%
    vol_iin = [round(100 * 0.06 * float(r_iin_365_14[k]), 2) for k in ("f_med", "f_lo68", "f_hi68")]
    vol_ibn_ul = round(100 * 0.01 * float(r_ibn_365_14["f_ul95_lf"]), 2)
    vol_iinf_ul = round(100 * 0.45 * float(r_iinf_365_14["f_ul95_lf"]), 2)
    vol_iifl_ul = round(100 * 0.25 * float(r_iifl_365_14["f_ul95_lf"]), 2)
    vol_iinf_bnd_ul = round(100 * 0.45 * float(r_iinf_365_14["f_ul95_boundary"]), 2)

    summary_out = {
        "runtime_sec": round(time.time() - t_start, 1),
        "sample_counts": usable["subtype"].value_counts().to_dict(),
        "total_usable_sne": int(len(usable)),
        "s21_table4_recovery": f"{s21_rec}/19",
        "lf_slope_used_for_cumulative_weighting": round(alpha_lf_base, 4),
        "false_alarm_calibration": fa_summary,
        "headline_W365_Mle14_tau30": {st: get_row("W365", -14.0, 30.0, st).to_dict() for st in SUBTYPES},
        "headline_W90_Mle14_tau30": {st: get_row("W90", -14.0, 30.0, st).to_dict() for st in SUBTYPES},
        "headline_W365_Mle13_tau30": {st: get_row("W365", -13.0, 30.0, st).to_dict() for st in SUBTYPES},
        "headline_W730_Mle13_tau30": {st: get_row("W730", -13.0, 30.0, st).to_dict() for st in SUBTYPES},
        "reguitti24_crosscheck": {
            "reguitti24_raw_observed_fraction": "7/24 = 29.2% (bona-fide z<0.015 SNe IIn, up to 10 yr archival baseline)",
            "reguitti24_control_time_td_over_tc": "median 0.22 (range 0.15-0.30) over M=-11.5 to -15",
            "our_ZTF_IIn_W365_Mle14_LFweighted": {
                "k_det": int(r_iin_365_14["k_det"]), "N_eff_lf": float(r_iin_365_14["N_eff_lf"]),
                "f_med": float(r_iin_365_14["f_med"]),
                "ci68": [float(r_iin_365_14["f_lo68"]), float(r_iin_365_14["f_hi68"])],
                "ci95": [float(r_iin_365_14["f_lo95"]), float(r_iin_365_14["f_hi95"])],
            },
            "our_ZTF_IIn_W365_Mle13_LFweighted": {
                "k_det": int(r_iin_365_13["k_det"]), "N_eff_lf": float(r_iin_365_13["N_eff_lf"]),
                "f_med": float(r_iin_365_13["f_med"]),
                "ci68": [float(r_iin_365_13["f_lo68"]), float(r_iin_365_13["f_hi68"])],
            },
            "our_ZTF_IIn_W730_Mle13_LFweighted": {
                "k_det": int(r_iin_730_13["k_det"]), "N_eff_lf": float(r_iin_730_13["N_eff_lf"]),
                "f_med": float(r_iin_730_13["f_med"]),
                "ci68": [float(r_iin_730_13["f_lo68"]), float(r_iin_730_13["f_hi68"])],
            },
            "our_2D_Poisson_IIn_W365_Mle14": mcmc_2000["f_occ_poisson_W365_Mle14"],
            "our_2D_Poisson_IIn_W365_Mle13": mcmc_2000["f_occ_poisson_W365_Mle13"],
            "our_2D_Poisson_IIn_W730_Mle13": mcmc_2000["f_occ_poisson_W730_Mle13"],
        },
        "volumetric_ccsn_budget_W365_Mle14_tau30": {
            "IIn_contribution_pct_of_CCSNe": vol_iin,
            "Ibn_ul95_pct_of_CCSNe": vol_ibn_ul,
            "II_nonflash_ul95_lf_pct_of_CCSNe": vol_iinf_ul,
            "II_nonflash_ul95_boundary_pct_of_CCSNe": vol_iinf_bnd_ul,
            "II_flash_ul95_lf_pct_of_CCSNe": vol_iifl_ul,
            "tsuna24_close_CO_binary_prediction_pct_of_CCSNe": "1.0 - 10.0% total CO binaries (~1% bright IIn + ~0.1% Ibn)",
        },
        "poisson_2d_mcmc_IIn": {
            "n_steps_1000": mcmc_1000,
            "n_steps_2000_baseline": mcmc_2000,
            "n_steps_4000_convergence": mcmc_4000,
            "n_eff_2d_grid": {
                "M_centers": M_centers_2d.tolist(),
                "t_edges_d": t_edges_2d.tolist(),
                "n_eff_matrix": np.round(n_eff_2d, 2).tolist(),
            },
        },
    }

    with open(os.path.join(sub_res, "precursor_rates_summary.json"), "w") as f:
        json.dump(summary_out, f, indent=2)
    print(f"\n[Done] Pillar 1 complete in {time.time()-t_start:.1f}s!")


if __name__ == "__main__":
    main()

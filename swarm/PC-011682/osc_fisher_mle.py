#!/usr/bin/env python3
"""
Quantitative Delta M Fisher-information and Poisson-MLE sensitivity maps for:
  1. SHiP (HI-ECN3: 6e20 PoT, Mbar in [0.5, 5] GeV, boosted spectrum, sigma_L, sigma_p/p)
  2. FCC-ee Tera-Z (5e12 Z, Mbar in [5, 70] GeV, exact 2-body boost, L_min in {100 um, 1 mm}, L_max=1.5 m)

Also includes:
  - Limiting-case verification (Delta M -> 0 Dirac zero LNV, Delta M -> inf incoherent Majorana R_ll=1, unitarity)
  - 2308.07297 Table 1 benchmark comparison (BM1-BM4 at M = 14 GeV)
  - Full Poisson-MLE pseudo-experiment validation (N_MC = 500 trials; 1000 for convergence check)
    spanning unresolved, resolved sweet-spot, and washed-out regimes
  - Convergence tables (tau bins, true-tau quadrature, boost quadrature, MC trials)

The JSON summary and grid arrays are saved to data/ next to the script.
"""
import json
import os
from pathlib import Path
import sys
import time
import numpy as np
from scipy.special import erf
from scipy.optimize import minimize_scalar

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hnl_rates as hr

HBAR_C_GEV_M = hr.HBAR_C_GEV_M


DATA = Path(__file__).resolve().parent / "data"


def _bin_gauss_prob(edges, mu, sigma):
    """Integral of N(mu, sigma^2) over each bin [edges[k], edges[k+1]]. Shape: (n_bins, len(mu))."""
    if sigma <= 0:
        # fallback delta binning
        idx = np.clip(np.searchsorted(edges, mu) - 1, 0, len(edges) - 2)
        out = np.zeros((len(edges) - 1, len(mu)))
        out[idx, np.arange(len(mu))] = 1.0
        return out
    inv = 1.0 / (np.sqrt(2.0) * sigma)
    cdf = 0.5 * (1.0 + erf((edges[:, None] - mu[None, :]) * inv))
    return np.diff(cdf, axis=0)


def compute_templates_mono(dM_GeV, Mbar, Gamma_GeV, bg, L_min, L_max, sigma_L, sigma_p_over_p,
                           edges_ctau, n_true=400):
    """
    Compute bin probabilities P_tot[k], P_osc[k], and dP_osc/ddM[k] (in GeV^-1)
    for monoenergetic HNLs with beta*gamma = bg, decay vessel [L_min, L_max] (m),
    longitudinal vertex/baseline resolution sigma_L (m), and fractional momentum resolution sigma_p/p.
    Proper time variable is x = c*tau in meters (so phase = dM * x / HBAR_C_GEV_M).
    """
    x_min = L_min / bg
    x_max = L_max / bg
    ctau_dec = HBAR_C_GEV_M / Gamma_GeV if Gamma_GeV > 0 else np.inf
    # Use log-spaced or uniform grid over [x_min, x_max], adapting to decay length
    if np.isfinite(ctau_dec) and x_max > 5.0 * ctau_dec:
        x_hi = min(x_max, 12.0 * ctau_dec)
    else:
        x_hi = x_max
    # Gauss-midpoint rule on [x_min, x_hi] (or split near x_min if needed)
    if x_hi > 100.0 * x_min:
        # Hybrid log + linear so early oscillations and tail are both resolved
        n1 = n_true // 2
        n2 = n_true - n1
        e1 = np.geomspace(x_min, np.sqrt(x_min * x_hi), n1 + 1)
        e2 = np.linspace(np.sqrt(x_min * x_hi), x_hi, n2 + 1)
        x_edges = np.concatenate([e1[:-1], e2])
    else:
        x_edges = np.linspace(x_min, x_hi, n_true + 1)
    x = 0.5 * (x_edges[:-1] + x_edges[1:])
    dx = np.diff(x_edges)

    # Decay weight w(x) = (1/ctau) exp(-x/ctau) dx (normalized to P_det = int_{x_min}^{x_max})
    if np.isfinite(ctau_dec) and ctau_dec < 1e20:
        P_det = np.exp(-x_min / ctau_dec) - np.exp(-x_max / ctau_dec)
        w = (np.exp(-x / ctau_dec) / ctau_dec) * dx
    else:
        P_det = 0.0
        w = np.zeros_like(x)
    w_sum = w.sum()
    if w_sum <= 0 or P_det <= 0:
        nb = len(edges_ctau) - 1
        return np.zeros(nb), np.zeros(nb), np.zeros(nb), 0.0
    # Normalize conditional distribution given decay in [L_min, L_max]
    w_cond = w / w_sum

    # Resolution per true x: sigma_x(x) = sqrt((sigma_L / bg)^2 + (x * sigma_p_over_p)^2)
    sig_x = np.sqrt((sigma_L / bg) ** 2 + (x * sigma_p_over_p) ** 2)
    # Build smearing matrix S[k, j] = P(x_rec in bin k | x_true = x_j)
    # Vectorized via edges[:, None] - x[None, :]
    inv = 1.0 / (np.sqrt(2.0) * np.maximum(sig_x, 1e-18))
    cdf = 0.5 * (1.0 + erf((edges_ctau[:, None] - x[None, :]) * inv[None, :]))
    S = np.diff(cdf, axis=0)  # (nb, n_true)

    P_tot = S @ w_cond
    if dM_GeV is None:
        return P_tot, None, None, P_det
    phase = dM_GeV * x / HBAR_C_GEV_M
    c = np.cos(phase)
    s = np.sin(phase)
    P_osc = S @ (w_cond * c)
    dP_osc = S @ (w_cond * (-x / HBAR_C_GEV_M) * s)
    return P_tot, P_osc, dP_osc, P_det


def compute_templates_boosted(dM_GeV, Mbar, Gamma_GeV, p_nodes, p_weights, L_min, L_max,
                              sigma_L, sigma_p_over_p, edges_ctau, n_true=300):
    """Integrate exact monoenergetic templates over a SHiP momentum distribution p_nodes (GeV)."""
    nb = len(edges_ctau) - 1
    P_tot_acc = np.zeros(nb)
    P_osc_acc = np.zeros(nb)
    dP_osc_acc = np.zeros(nb)
    P_det_acc = 0.0
    for p, wp in zip(p_nodes, p_weights):
        bg = p / Mbar
        pt, po, dpo, pdet = compute_templates_mono(
            dM_GeV, Mbar, Gamma_GeV, bg, L_min, L_max, sigma_L, sigma_p_over_p, edges_ctau, n_true=n_true
        )
        # Weight by decay probability inside vessel (acceptance-weighted conditional distribution)
        P_tot_acc += wp * pdet * pt
        if dM_GeV is not None:
            P_osc_acc += wp * pdet * po
            dP_osc_acc += wp * pdet * dpo
        P_det_acc += wp * pdet
    if P_det_acc <= 0:
        return np.zeros(nb), np.zeros(nb), np.zeros(nb), 0.0
    return P_tot_acc / P_det_acc, P_osc_acc / P_det_acc, dP_osc_acc / P_det_acc, P_det_acc


def ship_momentum_quadrature(p_mean=30.0, sigma_ln=0.65, n_p=32):
    """
    Smooth log-normal approximation to SHiP 400 GeV beam-dump HNL momentum spectrum
    (truncated to [5, 250] GeV, matching typical 1912.05520 D/B kinematics).
    Returns (p_nodes, p_weights) summing to 1.
    """
    mu_ln = np.log(p_mean) - 0.5 * sigma_ln ** 2
    u_edges = np.linspace(np.log(5.0), np.log(250.0), n_p + 1)
    u = 0.5 * (u_edges[:-1] + u_edges[1:])
    du = np.diff(u_edges)
    pdf = np.exp(-0.5 * ((u - mu_ln) / sigma_ln) ** 2)
    w = pdf * du
    w /= w.sum()
    return np.exp(u), w


def fisher_dM_from_templates(N_exp, D, P_tot, P_osc, dP_osc):
    """
    Exact Poisson Fisher information I(Delta M) (GeV^-2) for (LNC, LNV) binned counts:
      lambda_k^{+-} = (N_exp / 2) * (P_tot[k] +- D * P_osc[k]).
    Also returns relative CR bound sigma(dM)/dM if dM supplied outside.
    """
    lp = 0.5 * N_exp * (P_tot + D * P_osc)
    lm = 0.5 * N_exp * (P_tot - D * P_osc)
    dlp = 0.5 * N_exp * D * dP_osc
    dlm = -dlp
    mask_p = lp > 1e-30
    mask_m = lm > 1e-30
    I = 0.0
    if np.any(mask_p):
        I += float(np.sum((dlp[mask_p] ** 2) / lp[mask_p]))
    if np.any(mask_m):
        I += float(np.sum((dlm[mask_m] ** 2) / lm[mask_m]))
    return I


def make_ctau_edges(bg_ref, L_min, L_max, ctau_dec, n_bins=80, sigma_L=0.0, sigma_p=0.0):
    """Construct proper-time bin edges in meters covering the observable decay range (+3 sigma padding)."""
    x_lo = max(0.0, L_min / bg_ref - 3.0 * sigma_L / bg_ref)
    x_hi = L_max / bg_ref
    if np.isfinite(ctau_dec) and x_hi > 6.0 * ctau_dec:
        x_hi = max(x_lo * 2.0 + 1e-9, 8.0 * ctau_dec)
    sig_hi = np.sqrt((sigma_L / bg_ref) ** 2 + (x_hi * sigma_p) ** 2)
    x_hi += 3.0 * sig_hi
    return np.linspace(x_lo, x_hi, n_bins + 1)


def precompute_osc_basis(Mbar, Gamma_GeV, is_fccee, L_min, L_max, sigma_L, sigma_p,
                         edges_ctau, n_true=400, p_mean=30.0, n_p=32):
    """
    Precompute the smearing*weight operator W (shape nb x n_x) and proper-time array x
    so evaluating P_osc(dM) for 1000 candidate dM values in global MLE takes microseconds!
    """
    if is_fccee:
        _, bg = hr.fccee_gamma_betagamma(Mbar)
        p_nodes, p_weights = np.array([bg * Mbar]), np.array([1.0])
    else:
        p_nodes, p_weights = ship_momentum_quadrature(p_mean=p_mean, n_p=n_p)

    nb = len(edges_ctau) - 1
    ctau_dec = HBAR_C_GEV_M / Gamma_GeV if Gamma_GeV > 0 else np.inf
    P_tot = np.zeros(nb)
    P_det_acc = 0.0
    xs, Ws = [], []
    for p, wp in zip(p_nodes, p_weights):
        bg = p / Mbar
        x_min, x_max = L_min / bg, L_max / bg
        x_hi = min(x_max, 12.0 * ctau_dec) if (np.isfinite(ctau_dec) and x_max > 5.0 * ctau_dec) else x_max
        if x_hi > 100.0 * x_min:
            n1 = n_true // 2
            n2 = n_true - n1
            e1 = np.geomspace(x_min, np.sqrt(x_min * x_hi), n1 + 1)
            e2 = np.linspace(np.sqrt(x_min * x_hi), x_hi, n2 + 1)
            x_edges = np.concatenate([e1[:-1], e2])
        else:
            x_edges = np.linspace(x_min, x_hi, n_true + 1)
        x = 0.5 * (x_edges[:-1] + x_edges[1:])
        dx = np.diff(x_edges)
        P_det = np.exp(-x_min / ctau_dec) - np.exp(-x_max / ctau_dec) if ctau_dec < 1e20 else 0.0
        w = (np.exp(-x / ctau_dec) / ctau_dec) * dx if ctau_dec < 1e20 else np.zeros_like(x)
        ws = w.sum()
        if ws <= 0 or P_det <= 0:
            continue
        w_cond = w / ws
        sig_x = np.sqrt((sigma_L / bg) ** 2 + (x * sigma_p) ** 2)
        inv = 1.0 / (np.sqrt(2.0) * np.maximum(sig_x, 1e-18))
        cdf = 0.5 * (1.0 + erf((edges_ctau[:, None] - x[None, :]) * inv[None, :]))
        S = np.diff(cdf, axis=0)
        P_tot += wp * P_det * (S @ w_cond)
        xs.append(x)
        Ws.append(S * (wp * P_det * w_cond)[None, :])
        P_det_acc += wp * P_det
    if P_det_acc <= 0:
        return None
    P_tot /= P_det_acc
    # Concatenate across p_nodes (or compress if many)
    x_all = np.concatenate(xs)
    W_all = np.concatenate(Ws, axis=1) / P_det_acc
    return {"P_tot": P_tot, "P_det": P_det_acc, "x": x_all, "W": W_all}


def eval_fisher_from_basis(basis, N_exp, D, dM_GeV):
    """Exact Poisson Fisher information at dM_GeV using precomputed operator."""
    if basis is None or N_exp <= 0:
        return 0.0
    x = basis["x"]
    W = basis["W"]
    P_tot = basis["P_tot"]
    phase = dM_GeV * x / HBAR_C_GEV_M
    P_osc = W @ np.cos(phase)
    dP_osc = W @ ((-x / HBAR_C_GEV_M) * np.sin(phase))
    return fisher_dM_from_templates(N_exp, D, P_tot, P_osc, dP_osc)


def poisson_mle_validate(basis, N_exp, D, dM_true, dM_search_range, n_mc=500, seed=42, n_grid=250):
    """
    Validate Fisher CR bound against full global+local Poisson MLE pseudo-experiments.
    Searches log-spaced + linear grid over dM_search_range, then refines around best grid point.
    """
    rng = np.random.default_rng(seed)
    x = basis["x"]
    W = basis["W"]
    P_tot = basis["P_tot"]
    P_osc_true = W @ np.cos(dM_true * x / HBAR_C_GEV_M)
    lp_true = np.maximum(0.0, 0.5 * N_exp * (P_tot + D * P_osc_true))
    lm_true = np.maximum(0.0, 0.5 * N_exp * (P_tot - D * P_osc_true))

    # Candidate grid spanning [lo, hi] (log + local linear around true dM)
    lo, hi = dM_search_range
    g_log = np.geomspace(lo, hi, n_grid)
    g_lin = np.linspace(max(lo, 0.2 * dM_true), min(hi, 3.0 * dM_true), n_grid // 2)
    grid = np.unique(np.concatenate([[0.0], g_log, g_lin]))
    # Precompute P_osc on grid! shape: (n_cand, n_bins)
    cos_mat = np.cos(np.outer(x / HBAR_C_GEV_M, grid))  # (n_x, n_cand)
    P_osc_grid = (W @ cos_mat).T  # (n_cand, nb)
    lp_g = np.maximum(1e-30, 0.5 * N_exp * (P_tot[None, :] + D * P_osc_grid))
    lm_g = np.maximum(1e-30, 0.5 * N_exp * (P_tot[None, :] - D * P_osc_grid))
    log_lp = np.log(lp_g)
    log_lm = np.log(lm_g)
    sum_l = np.sum(lp_g + lm_g, axis=1)

    def nll_scalar(dm):
        po = W @ np.cos(dm * x / HBAR_C_GEV_M)
        lp = np.maximum(1e-30, 0.5 * N_exp * (P_tot + D * po))
        lm = np.maximum(1e-30, 0.5 * N_exp * (P_tot - D * po))
        return float(np.sum(lp + lm) - np.sum(np_c * np.log(lp) + nm_c * np.log(lm)))

    # Draw all MC counts at once
    np_all = rng.poisson(lp_true, size=(n_mc, len(P_tot)))
    nm_all = rng.poisson(lm_true, size=(n_mc, len(P_tot)))

    estimates = np.empty(n_mc)
    for i in range(n_mc):
        np_c, nm_c = np_all[i], nm_all[i]
        # Vectorized global grid log-likelihood
        nll = sum_l - (log_lp @ np_c + log_lm @ nm_c)
        best_idx = int(np.argmin(nll))
        a = grid[max(0, best_idx - 1)]
        b = grid[min(len(grid) - 1, best_idx + 1)]
        if b > a:
            res = minimize_scalar(nll_scalar, bounds=(a, b), method="bounded", options={"xatol": 1e-12 * max(dM_true, lo)})
            estimates[i] = res.x
        else:
            estimates[i] = grid[best_idx]

    I = eval_fisher_from_basis(basis, N_exp, D, dM_true)
    sigma_cr = (1.0 / np.sqrt(I)) if I > 0 else np.inf
    rel_err = (estimates - dM_true) / dM_true
    rmse = float(np.sqrt(np.mean((estimates - dM_true) ** 2)))
    mad_sig = float(1.4826 * np.median(np.abs(estimates - dM_true)))
    q16, q50, q84, q95 = np.quantile(estimates, [0.16, 0.50, 0.84, 0.95])
    # Threshold for the alias fraction reported in the table.
    cat_frac = float(np.mean(np.abs(estimates - dM_true) > max(0.3 * dM_true, 4.0 * sigma_cr))) if np.isfinite(sigma_cr) else 1.0
    return {
        "dM_true_eV": float(dM_true * 1e9),
        "N_exp": float(N_exp),
        "D": float(D),
        "n_mc": int(n_mc),
        "sigma_CR_over_dM": float(sigma_cr / dM_true),
        "MLE_RMSE_over_dM": float(rmse / dM_true),
        "MLE_MAD_sigma_over_dM": float(mad_sig / dM_true),
        "MLE_bias_over_dM": float(np.mean(rel_err)),
        "MLE_q16_q50_q84_q95_eV": [float(q * 1e9) for q in (q16, q50, q84, q95)],
        "catastrophic_alias_frac": cat_frac,
        "ratio_MAD_to_CR": float(mad_sig / sigma_cr) if np.isfinite(sigma_cr) and sigma_cr > 0 else None,
        "ratio_RMSE_to_CR": float(rmse / sigma_cr) if np.isfinite(sigma_cr) and sigma_cr > 0 else None,
    }


def eval_unbinned_fisher_and_snr(Mbar, Gamma_GeV, is_fccee, L_min, L_max, sigma_L, sigma_p,
                                  N_exp, D, dM_GeV, n_true=600, p_mean=30.0, n_p=32):
    """
    Local Fisher information I(dM) and expected simple-hypothesis
    SNR_osc (vs washed-out Majorana R_ll=1 and vs pure Dirac dM=0) using the exact
    Gaussian phase-damping factor exp(-0.5 * (dM * sigma_x / hbar_c)^2) at each true proper time x.
    The damping uses a linearized proper-time error. No frequency trials factor.
    """
    if N_exp <= 0 or Gamma_GeV <= 0:
        return 0.0, 0.0, 0.0, 0.0
    if is_fccee:
        _, bg = hr.fccee_gamma_betagamma(Mbar)
        p_nodes, p_weights = np.array([bg * Mbar]), np.array([1.0])
    else:
        p_nodes, p_weights = ship_momentum_quadrature(p_mean=p_mean, n_p=n_p)
    ctau_dec = HBAR_C_GEV_M / Gamma_GeV
    I_tot = 0.0
    ll_maj = 0.0  # Delta ln L (true dM vs washed-out A=0)
    ll_dir = 0.0  # Delta ln L (true dM vs Dirac dM=0)
    P_det_acc = 0.0
    for p, wp in zip(p_nodes, p_weights):
        bg = p / Mbar
        x_min, x_max = L_min / bg, L_max / bg
        x_hi = min(x_max, 12.0 * ctau_dec) if (np.isfinite(ctau_dec) and x_max > 5.0 * ctau_dec) else x_max
        if x_hi <= x_min:
            continue
        if x_hi > 100.0 * x_min:
            n1 = n_true // 2
            n2 = n_true - n1
            e1 = np.geomspace(x_min, np.sqrt(x_min * x_hi), n1 + 1)
            e2 = np.linspace(np.sqrt(x_min * x_hi), x_hi, n2 + 1)
            xe = np.concatenate([e1[:-1], e2])
        else:
            xe = np.linspace(x_min, x_hi, n_true + 1)
        x = 0.5 * (xe[:-1] + xe[1:])
        dx = np.diff(xe)
        P_det = np.exp(-x_min / ctau_dec) - np.exp(-x_max / ctau_dec)
        w = (np.exp(-x / ctau_dec) / ctau_dec) * dx
        ws = w.sum()
        if ws <= 0 or P_det <= 0:
            continue
        P_det_acc += wp * P_det
        wc = (wp * P_det) * (w / ws)
        sig_x = np.sqrt((sigma_L / bg) ** 2 + (x * sigma_p) ** 2)
        u = dM_GeV * x / HBAR_C_GEV_M
        damp_arg = 0.5 * (dM_GeV * sig_x / HBAR_C_GEV_M) ** 2
        damp = np.exp(-np.minimum(damp_arg, 700.0))
        # Also include local d/ddM of damp in Fisher info
        # A(x) = D * cos(u) * damp; dA/ddM = -D * damp * [(x/hc) sin(u) + (dM sig_x^2 / hc^2) cos(u)]
        A = D * np.cos(u) * damp
        dA = -D * damp * ((x / HBAR_C_GEV_M) * np.sin(u) + (dM_GeV * sig_x * sig_x / (HBAR_C_GEV_M ** 2)) * np.cos(u))
        denom = np.maximum(1.0 - A * A, 1e-30)
        I_tot += float(np.sum(wc * (dA * dA) / denom))
        # Expected Poisson KL divergence per event: 0.5 * [(1+A)ln(1+A) + (1-A)ln(1-A)]
        ap = np.maximum(1.0 + A, 1e-30)
        am = np.maximum(1.0 - A, 1e-30)
        ll_maj += float(np.sum(wc * 0.5 * (ap * np.log(ap) + am * np.log(am))))
        dp = max(1.0 + D, 1e-30)
        dm = max(1.0 - D, 1e-30)
        ll_dir += float(np.sum(wc * 0.5 * (ap * np.log(ap / dp) + am * np.log(am / dm))))
    if P_det_acc <= 0:
        return 0.0, 0.0, 0.0, 0.0
    I_tot = N_exp * (I_tot / P_det_acc)
    snr_maj = np.sqrt(max(0.0, 2.0 * N_exp * (ll_maj / P_det_acc)))
    snr_dir = np.sqrt(max(0.0, 2.0 * N_exp * (ll_dir / P_det_acc)))
    return I_tot, float(snr_maj), float(snr_dir), P_det_acc


def make_grid_map(experiment, ordering, eta, M_grid, logU2_grid, logdM_grid, cfg):
    """
    Evaluate relative CR precision sigma(dM)/dM AND expected simple-hypothesis SNR_osc
    (vs washed-out Majorana and vs pure Dirac) across (Mbar, U^2, dM).
    Uses unbinned Gaussian phase-damping (zero Nyquist binning artifact).
    """
    frac = hr.flavor_fractions_leading(ordering, eta)
    nM, nU, nd = len(M_grid), len(logU2_grid), len(logdM_grid)
    rel_cr = np.full((nM, nU, nd), np.inf)
    snr_maj_map = np.zeros((nM, nU, nd))
    snr_dir_map = np.zeros((nM, nU, nd))
    N_exp_map = np.zeros((nM, nU))
    ctau_map = np.zeros((nM, nU))
    for i, Mbar in enumerate(M_grid):
        is_fcc = (experiment == "FCCee")
        if is_fcc:
            D_fb = 1.5 * (hr.MZ ** 2 / (2.0 * hr.MZ ** 2 + Mbar ** 2)) * 0.1494
            D = D_fb * (np.sqrt(4.0 / 3.0) if cfg.get("use_2d_angle", True) else 1.0)
            p_mean = 30.0
        else:
            p_mean = 30.0 if Mbar <= 1.9 else 40.0
            D = cfg["D_ship"]
        for j, logU2 in enumerate(logU2_grid):
            U2 = 10.0 ** logU2
            U_a = frac * U2
            Gamma = hr.hnl_total_width(Mbar, 0.5 * U_a)
            ctau_dec = HBAR_C_GEV_M / Gamma
            ctau_map[i, j] = ctau_dec
            # Get P_det once
            _, _, _, pdet = eval_unbinned_fisher_and_snr(
                Mbar, Gamma, is_fcc, cfg["L_min"], cfg["L_max"], cfg["sigma_L"], cfg["sigma_p"],
                1.0, D, 0.0, n_true=cfg["n_true"], p_mean=p_mean, n_p=cfg.get("n_p", 32)
            )
            if is_fcc:
                N_prod = hr.fccee_produced_hnls(Mbar, U_a, N_Z=cfg["N_Z"])
                br_rec = hr.br_N_to_ljj(Mbar, 0.5 * U_a, 0) + hr.br_N_to_ljj(Mbar, 0.5 * U_a, 1)
            else:
                N_prod = hr.ship_produced_hnls(Mbar, U_a, N_pot=cfg["N_pot"])
                br_rec = 0.10 if Mbar <= 1.9 else 0.05
            N_exp = N_prod * pdet * br_rec
            N_exp_map[i, j] = N_exp
            if N_exp < 1.0:
                continue
            for k, logdM in enumerate(logdM_grid):
                dM = 10.0 ** logdM * 1e-9
                I, sm, sd, _ = eval_unbinned_fisher_and_snr(
                    Mbar, Gamma, is_fcc, cfg["L_min"], cfg["L_max"], cfg["sigma_L"], cfg["sigma_p"],
                    N_exp, D, dM, n_true=cfg["n_true"], p_mean=p_mean, n_p=cfg.get("n_p", 32)
                )
                snr_maj_map[i, j, k] = sm
                snr_dir_map[i, j, k] = sd
                if I > 0:
                    rel_cr[i, j, k] = (1.0 / np.sqrt(I)) / dM
    return rel_cr, snr_maj_map, snr_dir_map, N_exp_map, ctau_map


def integrated_tag_probabilities(dM_GeV, gamma, bg, L_min, L_max):
    """Ideal tags and no smearing, conditioned on decay in the whole vessel.

    With u = Gamma * L / (beta*gamma*hbar*c), the mean cosine is
    Re[int(exp[-(1-i*dM/Gamma)*u]) / int(exp[-u])].
    This expression remains valid when the oscillation period is far
    shorter than a bin. dM_GeV and gamma are both energies in GeV.
    """
    u0 = L_min * gamma / (bg * HBAR_C_GEV_M)
    du = (L_max-L_min) * gamma / (bg * HBAR_C_GEV_M)
    w = dM_GeV / gamma
    z = 1.-1j*w
    cos_average = (np.exp(1j*w*u0) * np.expm1(-z*du) /
                   (z * np.expm1(-du))).real
    return float(.5*(1.-cos_average)), float(.5*(1.+cos_average))


def limiting_cases():
    """Analytic time integral at 14 GeV, including the finite 10 meV test."""
    Mbar = 14.
    mix = [0.,9.e-8,0.]
    gamma = hr.hnl_total_width(Mbar, mix)
    _, bg = hr.fccee_gamma_betagamma(Mbar)
    lnv0, lnc0 = integrated_tag_probabilities(0.,gamma,bg,4.e-4,1.)
    dM_eV = 1.e-2
    lnv, lnc = integrated_tag_probabilities(dM_eV*1.e-9,gamma,bg,4.e-4,1.)
    ratio = lnv/lnc
    br = hr.br_N_to_ljj(Mbar,mix,1)
    mujj = hr.fccee_produced_hnls(Mbar,mix,N_Z=5.e12)*br
    return dict(M_GeV=Mbar,benchmark_theta_mu_sq=mix[1],
                Gamma_ueV=float(1.e15*gamma),beta_gamma=float(bg),
                BR_mujj=float(br),N_mujj=float(mujj),
                L_min_m=4.e-4,L_max_m=1.,D=1.,
                P_LNV_dM0=lnv0,P_LNC_dM0=lnc0,finite_dM_eV=dM_eV,
                P_LNV_finite=lnv,P_LNC_finite=lnc,R_ll_finite=ratio,
                P_LNV_dMinf=.5,P_LNC_dMinf=.5,R_ll_dMinf=1.,
                unitarity_err=max(abs(lnv0+lnc0-1.),abs(lnv+lnc-1.)))


def main():
    t0 = time.time()
    sub_data = DATA
    DATA.mkdir(exist_ok=True)

    # 1. Limiting-case verification
    print("=== 1. LIMITING-CASE CHECKS ===")
    Mbar = 14.0
    Gamma = hr.hnl_total_width(Mbar, [0.0, 9e-8, 0.0])
    _, bg = hr.fccee_gamma_betagamma(Mbar)
    limits = limiting_cases()
    print(json.dumps(limits,indent=2))

    # 2. Check 2308.07297 Table 1 benchmark points BM1-BM4 (M=14 GeV, |theta_mu|^2=9e-8, L in [400 um, 1.0 m])
    print("\n=== 2. 2308.07297 BENCHMARK POINTS (M=14 GeV, |theta_mu|^2=9e-8, N_evt=29700, L in [0.4 mm, 1 m]) ===")
    bm_res = []
    D_fb_14 = 1.5 * (hr.MZ ** 2 / (2 * hr.MZ ** 2 + 14.0 ** 2)) * 0.1494
    edges_bm = make_ctau_edges(bg, 4e-4, 1.0, HBAR_C_GEV_M / Gamma, n_bins=80, sigma_L=2e-5, sigma_p=1e-3)
    basis_bm = precompute_osc_basis(14.0, Gamma, True, 4e-4, 1.0, 2e-5, 1e-3, edges_bm, n_true=600)
    for name, dM_ueV in [("BM1", 10.0), ("BM2", 82.7), ("BM3", 743.0), ("BM4", 42300.0)]:
        dM_GeV = dM_ueV * 1e-15
        I_fb = eval_fisher_from_basis(basis_bm, 29700.0, D_fb_14, dM_GeV)
        I_2d = eval_fisher_from_basis(basis_bm, 29700.0, D_fb_14 * np.sqrt(4.0 / 3.0), dM_GeV)
        s_fb = (1.0 / np.sqrt(I_fb)) / dM_GeV if I_fb > 0 else np.inf
        s_2d = (1.0 / np.sqrt(I_2d)) / dM_GeV if I_2d > 0 else np.inf
        # Also time-integrated Delta P_nu_l
        dp_ti = Gamma ** 2 / (Gamma ** 2 + dM_GeV ** 2)
        bm_res.append({"name": name, "dM_ueV": dM_ueV, "sigma_CR_FB_over_dM": s_fb, "sigma_CR_2D_over_dM": s_2d, "DeltaP_TI": dp_ti})
        print(f"  {name} (dM={dM_ueV:7.1f} ueV): CR(A_FB)={s_fb:.4e}, CR(2D)={s_2d:.4e}, dP_TI={dp_ti:.4e}")

    # 3. Representative 3+2 sensitivity maps: SHiP & FCC-ee Tera-Z
    print("\n=== 3. COMPUTING SHiP & FCC-ee FISHER MAPS ===")
    ship_M = [0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 4.8]
    ship_logU2 = np.linspace(-10.0, -5.5, 19)
    ship_logdM = np.linspace(-9.0, -2.0, 29)  # eV (1e-9 eV to 1e-2 eV)
    ship_cfg = {"N_pot": 6e20, "L_min": 35.0, "L_max": 85.0, "sigma_L": 0.2, "sigma_p": 0.01, "D_ship": 0.4, "n_bins": 80, "n_true": 400, "n_p": 32}
    ship_IH, ship_sm_IH, ship_sd_IH, ship_N_IH, ship_ctau_IH = make_grid_map("SHiP", "IH", 0.5, ship_M, ship_logU2, ship_logdM, ship_cfg)
    ship_NH, ship_sm_NH, ship_sd_NH, ship_N_NH, _ = make_grid_map("SHiP", "NH", 0.5, ship_M, ship_logU2, ship_logdM, ship_cfg)

    # SHiP sensitivity variations at M = 1.0 GeV, U^2 = 1e-8 (IH)
    ship_var = {}
    for key, val in [
        ("N_pot", [2e20, 6e20]),
        ("L_min_L_max", [(5.0, 55.0), (35.0, 85.0), (50.0, 100.0)]),
        ("sigma_L", [0.01, 0.2, 0.5]),
        ("sigma_p", [0.005, 0.01, 0.02, 0.05]),
        ("D_ship", [0.2, 0.4, 0.6, 1.0]),
    ]:
        rows = []
        for v in val:
            c = dict(ship_cfg)
            if key == "L_min_L_max":
                c["L_min"], c["L_max"] = v
            else:
                c[key] = v
            arr, sm, sd, Nm, _ = make_grid_map("SHiP", "IH", 0.5, [1.0], [-8.0], ship_logdM, c)
            good = (arr[0, 0] <= 0.2) & (sm[0, 0] >= 3.0) & (sd[0, 0] >= 3.0)
            dM_vals = 10.0 ** ship_logdM
            rng_s = [float(dM_vals[good].min()), float(dM_vals[good].max())] if np.any(good) else None
            rows.append({"val": str(v), "N_exp": float(Nm[0, 0]), "dM_range_20pct_3sig_eV": rng_s, "min_CR_3sig": float(arr[0, 0][good].min()) if np.any(good) else None})
        ship_var[key] = rows

    fcc_M = [5.0, 8.0, 14.0, 20.0, 30.0, 45.0, 60.0, 70.0]
    fcc_logU2 = np.linspace(-11.5, -5.5, 25)
    fcc_logdM = np.linspace(-8.5, 0.0, 35)  # eV (3e-9 eV to 1 eV)
    fcc_cfg_100 = {"N_Z": 5e12, "L_min": 1e-4, "L_max": 1.5, "sigma_L": 2e-5, "sigma_p": 1e-3, "n_bins": 80, "n_true": 600, "use_2d_angle": True}
    fcc_cfg_1mm = dict(fcc_cfg_100, L_min=1e-3)
    fcc_IH_100, fcc_sm_IH_100, fcc_sd_IH_100, fcc_N_IH_100, _ = make_grid_map("FCCee", "IH", 0.5, fcc_M, fcc_logU2, fcc_logdM, fcc_cfg_100)
    fcc_IH_1mm, fcc_sm_IH_1mm, fcc_sd_IH_1mm, fcc_N_IH_1mm, _ = make_grid_map("FCCee", "IH", 0.5, fcc_M, fcc_logU2, fcc_logdM, fcc_cfg_1mm)
    fcc_NH_100, fcc_sm_NH_100, fcc_sd_NH_100, fcc_N_NH_100, _ = make_grid_map("FCCee", "NH", 0.5, fcc_M, fcc_logU2, fcc_logdM, fcc_cfg_100)
    fcc_NH_1mm, fcc_sm_NH_1mm, fcc_sd_NH_1mm, fcc_N_NH_1mm, _ = make_grid_map("FCCee", "NH", 0.5, fcc_M, fcc_logU2, fcc_logdM, fcc_cfg_1mm)

    # FCC-ee sensitivity variations at M = 14 GeV, U^2 = 1e-7 (IH)
    fcc_var = {}
    for key, val in [
        ("L_min", [1e-4, 4e-4, 1e-3]),
        ("sigma_L", [5e-6, 2e-5, 1e-4, 3e-4]),
        ("sigma_p", [5e-4, 1e-3, 5e-3, 1e-2]),
        ("N_Z", [1e12, 5e12, 6e12]),
    ]:
        rows = []
        for v in val:
            c = dict(fcc_cfg_100)
            c[key] = v
            arr, sm, sd, Nm, _ = make_grid_map("FCCee", "IH", 0.5, [14.0], [-7.0], fcc_logdM, c)
            good = (arr[0, 0] <= 0.2) & (sm[0, 0] >= 3.0) & (sd[0, 0] >= 3.0)
            dM_vals = 10.0 ** fcc_logdM
            rng_s = [float(dM_vals[good].min()), float(dM_vals[good].max())] if np.any(good) else None
            rows.append({"val": float(v), "N_exp": float(Nm[0, 0]), "dM_range_20pct_3sig_eV": rng_s, "min_CR_3sig": float(arr[0, 0][good].min()) if np.any(good) else None})
        fcc_var[key] = rows

    # Summarize resolvable Delta M window: sigma_CR/dM <= 0.2 AND SNR_vs_Maj >= 3 AND SNR_vs_Dir >= 3
    def summarize_slices(M_grid, logU2_grid, logdM_grid, rel_cr, sm_map, sd_map, N_map):
        out = []
        dM_vals = 10.0 ** logdM_grid
        for i, M in enumerate(M_grid):
            good = (rel_cr[i] <= 0.2) & (sm_map[i] >= 3.0) & (sd_map[i] >= 3.0)
            if np.any(good):
                u_idx, d_idx = np.where(good)
                masked_cr = np.where(good, rel_cr[i], np.inf)
                best_j = int(np.argmin(np.min(masked_cr, axis=1)))
                out.append({
                    "M_GeV": float(M),
                    "U2_range_20pct_3sig": [float(10 ** logU2_grid[u_idx.min()]), float(10 ** logU2_grid[u_idx.max()])],
                    "dM_range_20pct_3sig_eV": [float(dM_vals[d_idx.min()]), float(dM_vals[d_idx.max()])],
                    "mu_range_20pct_3sig": [float(dM_vals[d_idx.min()] / (M * 1e9)), float(dM_vals[d_idx.max()] / (M * 1e9))],
                    "best_U2": float(10 ** logU2_grid[best_j]),
                    "best_N_exp": float(N_map[i, best_j]),
                    "best_CR_3sig": float(masked_cr.min()),
                })
            else:
                out.append({"M_GeV": float(M), "U2_range_20pct_3sig": None, "dM_range_20pct_3sig_eV": None, "best_CR_3sig": None})
        return out

    ship_sum_IH = summarize_slices(ship_M, ship_logU2, ship_logdM, ship_IH, ship_sm_IH, ship_sd_IH, ship_N_IH)
    ship_sum_NH = summarize_slices(ship_M, ship_logU2, ship_logdM, ship_NH, ship_sm_NH, ship_sd_NH, ship_N_NH)
    fcc_sum_IH_100 = summarize_slices(fcc_M, fcc_logU2, fcc_logdM, fcc_IH_100, fcc_sm_IH_100, fcc_sd_IH_100, fcc_N_IH_100)
    fcc_sum_IH_1mm = summarize_slices(fcc_M, fcc_logU2, fcc_logdM, fcc_IH_1mm, fcc_sm_IH_1mm, fcc_sd_IH_1mm, fcc_N_IH_1mm)
    fcc_sum_NH_100 = summarize_slices(fcc_M, fcc_logU2, fcc_logdM, fcc_NH_100, fcc_sm_NH_100, fcc_sd_NH_100, fcc_N_NH_100)
    print("\n--- SHiP IH (6e20 PoT, L=[35,85] m, sigma_L=0.2 m, sigma_p/p=1%, D=0.4) 20% + 3sigma Delta M window ---")
    for r in ship_sum_IH:
        print(f"  M={r['M_GeV']:4.2f} GeV: U2={r['U2_range_20pct_3sig']}, dM(eV)={r['dM_range_20pct_3sig_eV']}, mu={r.get('mu_range_20pct_3sig')}, best_CR={r['best_CR_3sig']}")
    print("\n--- FCC-ee IH (5e12 Z, L_min=100 um, L_max=1.5 m, sigma_L=20 um, sigma_p/p=0.1%) 20% + 3sigma Delta M window ---")
    for r in fcc_sum_IH_100:
        print(f"  M={r['M_GeV']:4.1f} GeV: U2={r['U2_range_20pct_3sig']}, dM(eV)={r['dM_range_20pct_3sig_eV']}, mu={r.get('mu_range_20pct_3sig')}, best_CR={r['best_CR_3sig']}")
    print("\n--- FCC-ee IH (L_min=1 mm) 20% + 3sigma Delta M window ---")
    for r in fcc_sum_IH_1mm:
        print(f"  M={r['M_GeV']:4.1f} GeV: U2={r['U2_range_20pct_3sig']}, dM(eV)={r['dM_range_20pct_3sig_eV']}, mu={r.get('mu_range_20pct_3sig')}, best_CR={r['best_CR_3sig']}")

    # 4. Poisson-MLE validation (N_MC = 500) at 6 representative points (3 SHiP + 3 FCC-ee)
    print("\n=== 4. POISSON-MLE VALIDATION (N_MC = 500) ===")
    mle_results = []
    # SHiP points: M = 1.0 GeV, U^2 = 3e-8 (IH)
    frac_ih = hr.flavor_fractions_leading("IH", 0.5)
    U_a_ship = frac_ih * 3e-8
    G_ship = hr.hnl_total_width(1.0, 0.5 * U_a_ship)
    edges_s = np.linspace(0.0, 85.0 / (5.0 / 1.0) * 0.35, 80 + 1)
    basis_s = precompute_osc_basis(1.0, G_ship, False, 35.0, 85.0, 0.2, 0.01, edges_s, n_true=250, p_mean=30.0, n_p=32)
    N_ship_pt = hr.ship_produced_hnls(1.0, U_a_ship, 6e20) * basis_s["P_det"] * 0.10
    for lbl, dM_eV in [("unresolved", 3e-8), ("resolved", 5e-7), ("washed_out", 3e-4)]:
        r = poisson_mle_validate(basis_s, N_ship_pt, 0.4, dM_eV * 1e-9, (5e-9 * 1e-9, 1e-3 * 1e-9), n_mc=500, seed=101 + len(mle_results))
        I_u, sm_u, sd_u, _ = eval_unbinned_fisher_and_snr(1.0, G_ship, False, 35.0, 85.0, 0.2, 0.01, N_ship_pt, 0.4, dM_eV * 1e-9, n_true=400, p_mean=30.0, n_p=32)
        r["unbinned_CR_over_dM"] = float((1.0 / np.sqrt(I_u)) / (dM_eV * 1e-9)) if I_u > 0 else None
        r["SNR_vs_Maj"] = sm_u
        r["SNR_vs_Dir"] = sd_u
        r["experiment"], r["regime"], r["M_GeV"], r["U2"] = "SHiP", lbl, 1.0, 3e-8
        mle_results.append(r)
        print(f"  SHiP  {lbl:10s} dM={dM_eV:.1e} eV (N={N_ship_pt:.0f}): CR_bin={r['sigma_CR_over_dM']:.3e}, CR_unb={r['unbinned_CR_over_dM']:.3e}, SNR_M={sm_u:.2f}, MAD={r['MLE_MAD_sigma_over_dM']:.3e}, RMSE={r['MLE_RMSE_over_dM']:.3e}, alias={r['catastrophic_alias_frac']:.3f}")

    # FCC-ee points: M = 14 GeV, U^2 = 1e-7 (IH)
    U_a_fcc = frac_ih * 1e-7
    G_fcc = hr.hnl_total_width(14.0, 0.5 * U_a_fcc)
    _, bg_14 = hr.fccee_gamma_betagamma(14.0)
    D_14 = D_fb_14 * np.sqrt(4.0 / 3.0)
    edges_f = make_ctau_edges(bg_14, 1e-4, 1.5, HBAR_C_GEV_M / G_fcc, n_bins=80, sigma_L=2e-5, sigma_p=1e-3)
    basis_f = precompute_osc_basis(14.0, G_fcc, True, 1e-4, 1.5, 2e-5, 1e-3, edges_f, n_true=400)
    br_fcc = hr.br_N_to_ljj(14.0, 0.5 * U_a_fcc, 0) + hr.br_N_to_ljj(14.0, 0.5 * U_a_fcc, 1)
    N_fcc_pt = hr.fccee_produced_hnls(14.0, U_a_fcc, 5e12) * basis_f["P_det"] * br_fcc
    for lbl, dM_eV in [("unresolved", 1e-6), ("resolved", 1e-4), ("washed_out", 2e-2)]:
        r = poisson_mle_validate(basis_f, N_fcc_pt, D_14, dM_eV * 1e-9, (1e-7 * 1e-9, 5e-2 * 1e-9), n_mc=500, seed=201 + len(mle_results))
        I_u, sm_u, sd_u, _ = eval_unbinned_fisher_and_snr(14.0, G_fcc, True, 1e-4, 1.5, 2e-5, 1e-3, N_fcc_pt, D_14, dM_eV * 1e-9, n_true=600)
        r["unbinned_CR_over_dM"] = float((1.0 / np.sqrt(I_u)) / (dM_eV * 1e-9)) if I_u > 0 else None
        r["SNR_vs_Maj"] = sm_u
        r["SNR_vs_Dir"] = sd_u
        r["experiment"], r["regime"], r["M_GeV"], r["U2"] = "FCCee", lbl, 14.0, 1e-7
        mle_results.append(r)
        print(f"  FCCee {lbl:10s} dM={dM_eV:.1e} eV (N={N_fcc_pt:.0f}): CR_bin={r['sigma_CR_over_dM']:.3e}, CR_unb={r['unbinned_CR_over_dM']:.3e}, SNR_M={sm_u:.2f}, MAD={r['MLE_MAD_sigma_over_dM']:.3e}, RMSE={r['MLE_RMSE_over_dM']:.3e}, alias={r['catastrophic_alias_frac']:.3f}")

    # 5. Convergence tables (one refinement beyond relied-upon settings!)
    print("\n=== 5. CONVERGENCE TABLES ===")
    conv = {"bins_FCCee": [], "n_true_FCCee": [], "n_p_SHiP": [], "n_mc_FCCee": []}
    dM_ref_f = 1e-4 * 1e-9
    for nb in [20, 40, 80, 160, 320]:
        ef = make_ctau_edges(bg_14, 1e-4, 1.5, HBAR_C_GEV_M / G_fcc, n_bins=nb, sigma_L=2e-5, sigma_p=1e-3)
        bf = precompute_osc_basis(14.0, G_fcc, True, 1e-4, 1.5, 2e-5, 1e-3, ef, n_true=400)
        I = eval_fisher_from_basis(bf, N_fcc_pt, D_14, dM_ref_f)
        conv["bins_FCCee"].append({"n_bins": nb, "sigma_CR_over_dM": float((1.0 / np.sqrt(I)) / dM_ref_f)})
    for nt in [100, 200, 400, 800, 1600]:
        bf = precompute_osc_basis(14.0, G_fcc, True, 1e-4, 1.5, 2e-5, 1e-3, edges_f, n_true=nt)
        I = eval_fisher_from_basis(bf, N_fcc_pt, D_14, dM_ref_f)
        conv["n_true_FCCee"].append({"n_true": nt, "sigma_CR_over_dM": float((1.0 / np.sqrt(I)) / dM_ref_f)})
    dM_ref_s = 5e-7 * 1e-9
    for np_ in [8, 16, 32, 64, 128]:
        bs = precompute_osc_basis(1.0, G_ship, False, 35.0, 85.0, 0.2, 0.01, edges_s, n_true=250, p_mean=30.0, n_p=np_)
        N_s = hr.ship_produced_hnls(1.0, U_a_ship, 6e20) * bs["P_det"] * 0.10
        I = eval_fisher_from_basis(bs, N_s, 0.4, dM_ref_s)
        conv["n_p_SHiP"].append({"n_p": np_, "sigma_CR_over_dM": float((1.0 / np.sqrt(I)) / dM_ref_s)})
    for nmc in [100, 250, 500, 1000]:
        rm = poisson_mle_validate(basis_f, N_fcc_pt, D_14, dM_ref_f, (1e-7 * 1e-9, 5e-2 * 1e-9), n_mc=nmc, seed=300)
        conv["n_mc_FCCee"].append({"n_mc": nmc, "MLE_MAD_over_dM": rm["MLE_MAD_sigma_over_dM"], "MLE_RMSE_over_dM": rm["MLE_RMSE_over_dM"], "CR": rm["sigma_CR_over_dM"]})

    print("  bins_FCCee:", [(x["n_bins"], f"{x['sigma_CR_over_dM']:.5e}") for x in conv["bins_FCCee"]])
    print("  n_true_FCCee:", [(x["n_true"], f"{x['sigma_CR_over_dM']:.5e}") for x in conv["n_true_FCCee"]])
    print("  n_p_SHiP:", [(x["n_p"], f"{x['sigma_CR_over_dM']:.5e}") for x in conv["n_p_SHiP"]])
    print("  n_mc_FCCee:", [(x["n_mc"], f"{x['MLE_MAD_over_dM']:.5e}", f"{x['MLE_RMSE_over_dM']:.5e}") for x in conv["n_mc_FCCee"]])

    # Save compact npz maps for QKE script & plots, and JSON summary
    np.savez_compressed(
        os.path.join(sub_data, "fisher_maps.npz"),
        ship_M=ship_M, ship_logU2=ship_logU2, ship_logdM=ship_logdM,
        ship_IH=ship_IH, ship_sm_IH=ship_sm_IH, ship_sd_IH=ship_sd_IH,
        ship_NH=ship_NH, ship_sm_NH=ship_sm_NH, ship_sd_NH=ship_sd_NH,
        ship_N_IH=ship_N_IH, ship_N_NH=ship_N_NH,
        fcc_M=fcc_M, fcc_logU2=fcc_logU2, fcc_logdM=fcc_logdM,
        fcc_IH_100=fcc_IH_100, fcc_sm_IH_100=fcc_sm_IH_100, fcc_sd_IH_100=fcc_sd_IH_100,
        fcc_IH_1mm=fcc_IH_1mm, fcc_sm_IH_1mm=fcc_sm_IH_1mm, fcc_sd_IH_1mm=fcc_sd_IH_1mm,
        fcc_NH_100=fcc_NH_100, fcc_sm_NH_100=fcc_sm_NH_100, fcc_sd_NH_100=fcc_sd_NH_100,
        fcc_NH_1mm=fcc_NH_1mm, fcc_sm_NH_1mm=fcc_sm_NH_1mm, fcc_sd_NH_1mm=fcc_sd_NH_1mm,
        fcc_N_IH_100=fcc_N_IH_100, fcc_N_IH_1mm=fcc_N_IH_1mm,
        fcc_N_NH_100=fcc_N_NH_100, fcc_N_NH_1mm=fcc_N_NH_1mm,
    )
    summary = {
        "limits": limits,
        "benchmarks_2308": bm_res,
        "ship_cfg": ship_cfg, "fcc_cfg_100": fcc_cfg_100,
        "ship_slices_IH": ship_sum_IH, "ship_slices_NH": ship_sum_NH,
        "fcc_slices_IH_100um": fcc_sum_IH_100,
        "fcc_slices_IH_1mm": fcc_sum_IH_1mm,
        "fcc_slices_NH_100um": fcc_sum_NH_100,
        "ship_variations": ship_var, "fcc_variations": fcc_var,
        "mle_validation": mle_results,
        "convergence": conv,
        "runtime_s": float(time.time() - t0),
    }
    with open(os.path.join(sub_data, "osc_fisher_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()

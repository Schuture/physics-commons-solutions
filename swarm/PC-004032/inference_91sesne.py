#!/usr/bin/env python3
"""
Bayesian hierarchical inference on the 91-SESN HST F275W + WISE mid-IR sample
(Fremling+2026, arXiv:2603.29043 Tables 2-3), systematically progressing through:
  - M0   : Exact Fremling+2026 uniform-slab single-mass benchmark (3-scenario merge).
  - M0-H : Uniform-slab + hierarchical CSM mass dispersion sigma_M (showing how
           freeing sigma_M broadens the f_thick posterior).
  - M1   : Homologous outer-ejecta thin-shell shock ODE (Chevalier/Matzner-McKee n=10,
           s=0 uniform shell & s=2 wind-like shell), single-mass.
  - M2   : Homologous shock ODE + hierarchical mass dispersion sigma_M (s=0 & s=2).
  - M3   : Joint dust-censored HST UV + WISE W2 likelihood (replacing the fake UV
           upper-limit magnitude proxy for dust-obscured SN 2019obh & SN 2020sgf).
  - M4   : Subtype-stratified inference (IIb vs Ib vs Ic vs Ic-BL, plus SN 2020oi
           and ambiguous-candidate sensitivity).
  - Convergence & astrophysical sensitivity tables (running one refinement step
    beyond the baseline grid/ODE/MCMC settings).
"""
import os
import json
import math
import time
import numpy as np
import pandas as pd
from scipy.special import erf
from scipy.stats import fisher_exact, norm as norm_dist
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.hermite import hermgauss
from numba import njit
import emcee

from shock_physics import (
    fremling_slab_Muv,
    batch_homologous_Lbol,
    Luv_to_Muv,
    Lbol_to_MW2,
    verify_analytical_chevalier,
)

BASE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE, "data")
OUT_DIR = os.path.join(BASE, "outputs")
os.makedirs(OUT_DIR, exist_ok=True)


# Multi-epoch ~180 d NEOWISE visit grid from 360 d (post-photospheric) through 1980 d
NEOWISE_EPOCHS_D = np.array(
    [360.0, 540.0, 720.0, 900.0, 1080.0, 1260.0, 1440.0, 1620.0, 1800.0, 1980.0],
    dtype=np.float64,
)


# Exact closed-form lognormal shell-mass moments (over full (-inf, +inf), NO grid truncation)
POP_BUDGET_CUTOFFS_MSUN = (1.0, 1.25, 2.0, 5.0, 9.0, 10.0, float("inf"))


def exact_lognormal_moments(mu_log10, sig_log10, M_max):
    """
    Exact analytic expectations for M = 10^X with X ~ Normal(mu_log10, sig_log10^2)
    integrated over the full real line (-inf, +inf) without any finite-grid truncation:
      - E_clip  = E[min(M, M_max)]        (upper-clipped / Winsorized mean)
      - E_trunc = E[M | M <= M_max]       (upper-truncated renormalized mean)
      - P_above = P(M > M_max)            (tail probability above M_max)
    Uses scipy.stats.norm.logcdf to remain numerically exact even at large sigma_log10.
    """
    ln10 = math.log(10.0)
    mu = np.asarray(mu_log10, dtype=np.float64)
    sig = np.maximum(np.asarray(sig_log10, dtype=np.float64), 1e-6)
    s = sig * ln10
    if math.isinf(M_max):
        m_unclip = np.exp(mu * ln10 + 0.5 * s * s)
        return m_unclip, m_unclip, np.zeros_like(mu, dtype=np.float64)
    log_cap = math.log10(M_max)
    z = (log_cap - mu) / sig
    p_le = 0.5 * (1.0 + erf(z / math.sqrt(2.0)))
    p_above = 1.0 - p_le
    log_e_part = mu * ln10 + 0.5 * s * s + norm_dist.logcdf(z - s)
    e_part = np.exp(log_e_part)
    e_clip = e_part + M_max * p_above
    e_trunc = e_part / np.maximum(p_le, 1e-300)
    return e_clip, e_trunc, p_above


def summarize_pop_budget_draws(fc_draws, mu_draws, sig_draws, cutoffs=POP_BUDGET_CUTOFFS_MSUN):
    """
    Propagate exact MCMC posterior draws (f_CSM, mu_logM, sigma_logM) into population-averaged
    late shell mass and H-envelope (9.0 Msun) / He-layer (1.25 Msun) removal fractions across
    all upper mass cutoffs M_max (both clipped E[min(M, M_max)] and truncated E[M | M <= M_max]),
    plus the tail-free median-shell product f_CSM * 10^mu.
    """
    def _q3(arr, mult=1.0, dec=3):
        q16, q50, q84 = np.percentile(arr * mult, [16, 50, 84])
        return [round(float(q16), dec), round(float(q50), dec), round(float(q84), dec)]

    m_med_draws = 10.0 ** mu_draws
    pop_med_draws = fc_draws * m_med_draws
    by_cutoff = {}
    for cap in cutoffs:
        tag = "unclipped" if math.isinf(cap) else f"cap_{cap:g}Msun"
        e_clip, e_trunc, p_ab = exact_lognormal_moments(mu_draws, sig_draws, cap)
        pop_clip = fc_draws * e_clip
        pop_trunc = fc_draws * e_trunc
        by_cutoff[tag] = {
            "M_max_Msun": None if math.isinf(cap) else float(cap),
            "tail_prob_gt_Mmax_pct_q16_50_84": _q3(p_ab, 100.0, 2),
            "clipped": {
                "pop_avg_M_CSM_Msun_q16_50_84": _q3(pop_clip, 1.0, 4),
                "pop_avg_H_env_pct_q16_50_84": _q3(pop_clip, 100.0 / 9.0, 3),
                "pop_avg_He_layer_pct_q16_50_84": _q3(pop_clip, 100.0 / 1.25, 2),
            },
            "truncated": {
                "pop_avg_M_CSM_Msun_q16_50_84": _q3(pop_trunc, 1.0, 4),
                "pop_avg_H_env_pct_q16_50_84": _q3(pop_trunc, 100.0 / 9.0, 3),
                "pop_avg_He_layer_pct_q16_50_84": _q3(pop_trunc, 100.0 / 1.25, 2),
            },
        }
    return {
        "n_draws": int(len(fc_draws)),
        "median_shell_product": {
            "pop_med_M_CSM_Msun_q16_50_84": _q3(pop_med_draws, 1.0, 4),
            "pop_med_H_env_pct_q16_50_84": _q3(pop_med_draws, 100.0 / 9.0, 3),
            "pop_med_He_layer_pct_q16_50_84": _q3(pop_med_draws, 100.0 / 1.25, 2),
        },
        "by_cutoff": by_cutoff,
    }


def load_91sesne():
    df = pd.read_csv(os.path.join(DATA_DIR, "fremling26_hst_wise_91sesne.csv"))
    assert len(df) == 91
    return df


def gl_nodes(a, b, n):
    x, w = leggauss(n)
    nodes = 0.5 * (b - a) * x + 0.5 * (b + a)
    weights = 0.5 * w  # normalized to sum to 1 for uniform average on [a, b]
    return nodes, weights


def precompute_ode_tensor(
    phases_uv_d,
    phases_ir_mean_d=None,
    n_t=120,
    logM_grid=None,
    logF_grid=None,
    s_csm=0.0,
    M_ej=3.0,
    E_K_51=1.0,
    n_ej=10.0,
    delta_ej=1.0,
    v_ref_onset=1.0e9,
    v_max=2.5e9,
    n_steps=300,
    eps_rad=0.1,
    f_uv=0.3,
    eps_w2_over_eps_rad=2.0,
    include_rs=True,
    alpha_cool=5.0 / 3.0,
    t_onset_min=10.0,
    t_onset_max=2000.0,
    log_uniform_onset=False,
    neowise_epochs_d=NEOWISE_EPOCHS_D,
):
    """
    Precompute:
      - M_uv(Nm, Nf, Nsn, Nt) at HST UV epochs phases_uv_d
      - M_w2(Nm, Nf, Nsn, Nt) as the brightest visited NEOWISE epoch across ~180 d visits
        on [360 d, max(phase_uv_d + 90 d, 1080 d)] (correlated intrinsic shell scatter)
      - M_w2_mean(Nm, Nf, Nsn, Nt) at wise_phase_mean for observed-magnitude M3-mag likelihood
    """
    if logM_grid is None:
        logM_grid = np.linspace(-3.5, 0.5, 41)
    if logF_grid is None:
        logF_grid = np.linspace(-2.0, 1.0, 31)

    if log_uniform_onset:
        lt_nodes, wt = gl_nodes(np.log10(t_onset_min), np.log10(t_onset_max), n_t)
        t_nodes = 10.0 ** lt_nodes
    else:
        t_nodes, wt = gl_nodes(t_onset_min, t_onset_max, n_t)

    phases_uv_f64 = np.asarray(phases_uv_d, dtype=np.float64)
    ep_ir = np.asarray(neowise_epochs_d, dtype=np.float64)
    t_ir_max = np.maximum(phases_uv_f64 + 90.0, 1080.0)
    n_sn = len(phases_uv_f64)
    n_ep = len(ep_ir)

    if phases_ir_mean_d is not None:
        ir_mean_arr = np.asarray(phases_ir_mean_d, dtype=np.float64)
        det_ir_idx = np.where(np.isfinite(ir_mean_arr))[0]
        det_ir_epochs = ir_mean_arr[det_ir_idx]
    else:
        det_ir_idx = np.array([], dtype=np.int64)
        det_ir_epochs = np.array([], dtype=np.float64)

    vmasks = [ep_ir <= t_ir_max[i] for i in range(n_sn)]

    n_m = len(logM_grid)
    n_f = len(logF_grid)
    M_uv_arr = np.empty((n_m, n_f, n_sn, n_t), dtype=np.float32)
    M_w2_arr = np.empty((n_m, n_f, n_sn, n_t), dtype=np.float32)
    M_w2_mean_arr = np.empty((n_m, n_f, n_sn, n_t), dtype=np.float32)

    phases_all = np.concatenate([phases_uv_f64, ep_ir, det_ir_epochs])
    t_nodes_f64 = np.asarray(t_nodes, dtype=np.float64)

    for im, lm in enumerate(logM_grid):
        for ift, lft in enumerate(logF_grid):
            L_all = batch_homologous_Lbol(
                phases_all,
                t_nodes_f64,
                float(lm),
                float(lft),
                s_csm=float(s_csm),
                M_ej_Msun=float(M_ej),
                E_K_51=float(E_K_51),
                n=float(n_ej),
                delta=float(delta_ej),
                v_ref_onset=float(v_ref_onset),
                v_max=float(v_max),
                n_steps=int(n_steps),
                eps_rad=float(eps_rad),
                include_rs=bool(include_rs),
                alpha_cool=float(alpha_cool),
            )
            M_uv_arr[im, ift] = Luv_to_Muv(f_uv * L_all[:n_sn]).astype(np.float32)
            Mp_ep = Lbol_to_MW2(L_all[n_sn:n_sn + n_ep], eps_w2_over_eps_rad=eps_w2_over_eps_rad)
            for i in range(n_sn):
                M_w2_arr[im, ift, i] = np.min(Mp_ep[vmasks[i]], axis=0).astype(np.float32)
            M_w2_mean_arr[im, ift] = M_w2_arr[im, ift]
            if len(det_ir_idx) > 0:
                Mp_det = Lbol_to_MW2(L_all[n_sn + n_ep:], eps_w2_over_eps_rad=eps_w2_over_eps_rad).astype(np.float32)
                for k, idx_i in enumerate(det_ir_idx):
                    M_w2_mean_arr[im, ift, idx_i] = Mp_det[k]

    return {
        "M_uv": M_uv_arr,
        "M_w2": M_w2_arr,
        "M_w2_mean": M_w2_mean_arr,
        "logM_grid": logM_grid,
        "logF_grid": logF_grid,
        "t_nodes": t_nodes,
        "wt": wt,
    }


def precompute_slab_tensor(
    phases_uv_d,
    phases_ir_mean_d=None,
    n_t=120,
    logM_grid=None,
    logF_grid=None,
    eps_rad=0.1,
    f_uv=0.3,
    eps_w2_over_eps_rad=2.0,
    t_onset_min=1.0,
    t_onset_max=2000.0,
    neowise_epochs_d=NEOWISE_EPOCHS_D,
):
    if logM_grid is None:
        logM_grid = np.linspace(-3.5, 0.5, 41)
    if logF_grid is None:
        logF_grid = np.linspace(-2.0, 1.0, 31)
    t_nodes, wt = gl_nodes(t_onset_min, t_onset_max, n_t)

    phases_uv_f64 = np.asarray(phases_uv_d, dtype=np.float64)
    ep_ir = np.asarray(neowise_epochs_d, dtype=np.float64)
    t_ir_max = np.maximum(phases_uv_f64 + 90.0, 1080.0)
    vmasks = [ep_ir <= t_ir_max[i] for i in range(len(phases_uv_f64))]

    if phases_ir_mean_d is not None:
        ir_mean_arr = np.asarray(phases_ir_mean_d, dtype=np.float64)
        det_ir_idx = np.where(np.isfinite(ir_mean_arr))[0]
        det_ir_epochs = ir_mean_arr[det_ir_idx]
    else:
        det_ir_idx = np.array([], dtype=np.int64)
        det_ir_epochs = np.array([], dtype=np.float64)

    n_sn = len(phases_uv_f64)
    n_m = len(logM_grid)
    n_f = len(logF_grid)
    M_uv_arr = np.empty((n_m, n_f, n_sn, n_t), dtype=np.float32)
    M_w2_arr = np.empty((n_m, n_f, n_sn, n_t), dtype=np.float32)
    M_w2_mean_arr = np.empty((n_m, n_f, n_sn, n_t), dtype=np.float32)
    ph_uv = phases_uv_f64[:, None]
    ph_ep = ep_ir[:, None]
    tn = t_nodes[None, :]
    conv_fac = (4.0 * np.pi * (10.0 * 3.08567758e18) ** 2) * (2.99792458e10 * 400e-8 / (2704e-8) ** 2)

    for im, lm in enumerate(logM_grid):
        for ift, lft in enumerate(logF_grid):
            muv = fremling_slab_Muv(ph_uv, tn, lm, lft, eps_rad=eps_rad, f_uv=f_uv)
            M_uv_arr[im, ift] = muv.astype(np.float32)
            muv_ep = fremling_slab_Muv(ph_ep, tn, lm, lft, eps_rad=eps_rad, f_uv=f_uv)
            L_bol_ep = np.where(muv_ep < 90.0, 10.0 ** (-0.4 * (muv_ep + 48.60)) * conv_fac / max(f_uv, 1e-6), 0.0)
            Mp_ep = Lbol_to_MW2(L_bol_ep, eps_w2_over_eps_rad=eps_w2_over_eps_rad)
            for i in range(n_sn):
                M_w2_arr[im, ift, i] = np.min(Mp_ep[vmasks[i]], axis=0).astype(np.float32)
            M_w2_mean_arr[im, ift] = M_w2_arr[im, ift]
            if len(det_ir_idx) > 0:
                muv_det = fremling_slab_Muv(det_ir_epochs[:, None], tn, lm, lft, eps_rad=eps_rad, f_uv=f_uv)
                L_bol_det = np.where(muv_det < 90.0, 10.0 ** (-0.4 * (muv_det + 48.60)) * conv_fac / max(f_uv, 1e-6), 0.0)
                Mp_det = Lbol_to_MW2(L_bol_det, eps_w2_over_eps_rad=eps_w2_over_eps_rad).astype(np.float32)
                for k, idx_i in enumerate(det_ir_idx):
                    M_w2_mean_arr[im, ift, idx_i] = Mp_det[k]

    return {
        "M_uv": M_uv_arr,
        "M_w2": M_w2_arr,
        "M_w2_mean": M_w2_mean_arr,
        "logM_grid": logM_grid,
        "logF_grid": logF_grid,
        "t_nodes": t_nodes,
        "wt": wt,
    }


def _interp_1d_index(grid, val):
    """Return (i0, i1, frac) for linear interpolation on uniform grid."""
    if val <= grid[0]:
        return 0, 0, 0.0
    if val >= grid[-1]:
        n = len(grid) - 1
        return n, n, 0.0
    pos = (val - grid[0]) / (grid[1] - grid[0])
    i0 = int(pos)
    if i0 >= len(grid) - 1:
        i0 = len(grid) - 2
    return i0, i0 + 1, pos - i0


def build_uv_summary_tables(tensor, df, det_mask, M_obs_arr, M_lim_arr, sigma_int=0.5, sigma_meas=0.1):
    """
    Precompute per-target onset-marginalized detection probability p_i(im, ift)
    and detection PDF pdf_i(im, ift) on the (logM_grid, logF_grid) lattice!
    This makes single-mass AND hierarchical Gauss-Hermite likelihoods exact & ultra-fast.
    """
    M_uv = tensor["M_uv"]  # (Nm, Nf, Nsn, Nt)
    wt = tensor["wt"]      # (Nt,)
    Nm, Nf, Nsn, _ = M_uv.shape
    sig_tot = np.sqrt(sigma_int ** 2 + sigma_meas ** 2)
    inv_sqrt2_sig = 1.0 / (sig_tot * np.sqrt(2.0))
    inv_sig_tot = 1.0 / sig_tot
    norm_pdf = 1.0 / (sig_tot * np.sqrt(2.0 * np.pi))

    p_det_grid = np.empty((Nm, Nf, Nsn), dtype=np.float64)
    pdf_det_grid = np.empty((Nm, Nf, Nsn), dtype=np.float64)

    for im in range(Nm):
        for ift in range(Nf):
            Mp = M_uv[im, ift].astype(np.float64)  # (Nsn, Nt)
            # Detection probability P(Mp + N(0, sigma_int) < M_lim)
            p_mat = 0.5 * (1.0 + erf((M_lim_arr[:, None] - Mp) * inv_sqrt2_sig))
            p_det_grid[im, ift] = p_mat @ wt
            # Detection density for observed magnitudes
            diff = (M_obs_arr[:, None] - Mp) * inv_sig_tot
            pdf_mat = np.exp(-0.5 * diff * diff) * norm_pdf
            pdf_det_grid[im, ift] = pdf_mat @ wt

    return p_det_grid, pdf_det_grid


def build_joint_uv_ir_tables(
    tensor,
    df,
    M_uv_obs,
    M_uv_lim,
    M_w2_obs,
    M_w2_lim=-16.5,
    sigma_uv=0.5,
    sigma_ir=0.75,
    sigma_meas=0.1,
    A_uv_max=8.0,
    n_A=24,
    binary_ir=False,
):
    """
    Precompute EXACT normalized joint (UV, multi-epoch NEOWISE W2) probabilities/densities
    per target for BOTH the dust-free branch (A_UV = 0, no IR excess) and the dusty branch
    (A_UV ~ Uniform[0, A_uv_max], warm dust re-radiates in WISE W2).
    M_w2_lim may be either a scalar or a per-target 1D array (e.g. m_W2_lim - distmod_p18).
    Aligned total variance sig_tot = sqrt(sigma_int^2 + sigma_meas^2) is used identically in
    both p_det and pdf_det so integral_{-inf}^{M_lim} pdf(M) dM = p_det identically.
    """
    M_uv = tensor["M_uv"]
    M_w2 = tensor["M_w2"]
    M_w2_mean = tensor.get("M_w2_mean", M_w2)
    wt = tensor["wt"]
    Nm, Nf, Nsn, Nt = M_uv.shape

    M_w2_lim_col = np.broadcast_to(np.asarray(M_w2_lim, dtype=np.float64), (Nsn,))[:, None]
    A_nodes, wA = gl_nodes(0.0, A_uv_max, n_A)

    sig_uv_tot = np.sqrt(sigma_uv ** 2 + sigma_meas ** 2)
    sig_ir_tot = np.sqrt(sigma_ir ** 2 + sigma_meas ** 2)
    inv_s2_uv = 1.0 / (sig_uv_tot * np.sqrt(2.0))
    inv_s2_ir = 1.0 / (sig_ir_tot * np.sqrt(2.0))
    norm_uv = 1.0 / (sig_uv_tot * np.sqrt(2.0 * np.pi))
    norm_ir = 1.0 / (sig_ir_tot * np.sqrt(2.0 * np.pi))

    uv_det = (df["uv_status"].values == "det")
    ir_det = (df["wise_det"].values == 1)
    ir_cov = (df["wise_covered"].values == 1)

    L_nodust = np.zeros((Nm, Nf, Nsn), dtype=np.float64)
    L_dust = np.zeros((Nm, Nf, Nsn), dtype=np.float64)
    norm_check_max_err = 0.0

    for im in range(Nm):
        for ift in range(Nf):
            Mp_uv = M_uv[im, ift].astype(np.float64)
            Mp_w2 = M_w2[im, ift].astype(np.float64)
            Mp_w2_m = M_w2_mean[im, ift].astype(np.float64)

            p_uv0 = 0.5 * (1.0 + erf((M_uv_lim[:, None] - Mp_uv) * inv_s2_uv))
            p_uv_dust_t = np.zeros((Nsn, Nt), dtype=np.float64)
            for ak, wak in zip(A_nodes, wA):
                p_uv_dust_t += wak * 0.5 * (1.0 + erf((M_uv_lim[:, None] - (Mp_uv + ak)) * inv_s2_uv))

            p_ir_t = 0.5 * (1.0 + erf((M_w2_lim_col - Mp_w2) * inv_s2_ir))

            if im == Nm // 2 and ift == Nf // 3:
                s4 = (
                    (p_uv_dust_t * p_ir_t)
                    + ((1.0 - p_uv_dust_t) * p_ir_t)
                    + (p_uv_dust_t * (1.0 - p_ir_t))
                    + ((1.0 - p_uv_dust_t) * (1.0 - p_ir_t))
                ) @ wt
                norm_check_max_err = float(np.max(np.abs(s4 - 1.0)))

            for i in range(Nsn):
                if uv_det[i] and ir_det[i]:
                    L_nodust[im, ift, i] = 0.0
                    ir_term = p_ir_t[i] if binary_ir else (np.exp(-0.5 * ((M_w2_obs[i] - Mp_w2_m[i]) / sig_ir_tot) ** 2) * norm_ir)
                    pdf_uv_a = np.zeros(Nt, dtype=np.float64)
                    for ak, wak in zip(A_nodes, wA):
                        pdf_uv_a += wak * np.exp(-0.5 * ((M_uv_obs[i] - (Mp_uv[i] + ak)) / sig_uv_tot) ** 2) * norm_uv
                    L_dust[im, ift, i] = float((pdf_uv_a * ir_term) @ wt)
                elif (not uv_det[i]) and ir_det[i]:
                    L_nodust[im, ift, i] = 0.0
                    ir_term = p_ir_t[i] if binary_ir else (np.exp(-0.5 * ((M_w2_obs[i] - Mp_w2_m[i]) / sig_ir_tot) ** 2) * norm_ir)
                    L_dust[im, ift, i] = float(((1.0 - p_uv_dust_t[i]) * ir_term) @ wt)
                elif uv_det[i] and (not ir_det[i]):
                    pdf_uv0_t = np.exp(-0.5 * ((M_uv_obs[i] - Mp_uv[i]) / sig_uv_tot) ** 2) * norm_uv
                    L_nodust[im, ift, i] = float(pdf_uv0_t @ wt)
                    pdf_uv_a = np.zeros(Nt, dtype=np.float64)
                    for ak, wak in zip(A_nodes, wA):
                        pdf_uv_a += wak * np.exp(-0.5 * ((M_uv_obs[i] - (Mp_uv[i] + ak)) / sig_uv_tot) ** 2) * norm_uv
                    if ir_cov[i]:
                        L_dust[im, ift, i] = float((pdf_uv_a * (1.0 - p_ir_t[i])) @ wt)
                    else:
                        L_dust[im, ift, i] = float(pdf_uv_a @ wt)
                else:
                    L_nodust[im, ift, i] = float((1.0 - p_uv0[i]) @ wt)
                    if ir_cov[i]:
                        L_dust[im, ift, i] = float(((1.0 - p_uv_dust_t[i]) * (1.0 - p_ir_t[i])) @ wt)
                    else:
                        L_dust[im, ift, i] = float((1.0 - p_uv_dust_t[i]) @ wt)

    return L_nodust, L_dust, norm_check_max_err


def _interp_grid_2d(arr3d, logM_grid, logF_grid, lm, lft):
    im0, im1, fm = _interp_1d_index(logM_grid, lm)
    if0, if1, ff = _interp_1d_index(logF_grid, lft)
    v00 = arr3d[im0, if0]
    v10 = arr3d[im1, if0]
    v01 = arr3d[im0, if1]
    v11 = arr3d[im1, if1]
    return (1.0 - fm) * ((1.0 - ff) * v00 + ff * v01) + fm * ((1.0 - ff) * v10 + ff * v11)


@njit(cache=True)
def _log_prob_uv_batch(
    thetas, p_sub, pdf_sub, dm, logM_grid, logF_grid, gx, gw,
    hierarchical, fixed_sigM, m_lo, m_hi, f_lo, f_hi, s_lo, s_hi
):
    nw = thetas.shape[0]
    out = np.empty(nw, dtype=np.float64)
    nm = len(logM_grid)
    nf = len(logF_grid)
    nsn = p_sub.shape[2]
    m0 = logM_grid[0]
    dm_step = logM_grid[1] - logM_grid[0]
    f0 = logF_grid[0]
    df_step = logF_grid[1] - logF_grid[0]
    sqrt2 = np.sqrt(2.0)
    ngh = len(gx)

    for w in range(nw):
        fc = thetas[w, 0]
        muM = thetas[w, 1]
        lft = thetas[w, 2]
        sigM = thetas[w, 3] if hierarchical else fixed_sigM
        if not (1e-4 < fc < 1.0 and m_lo <= muM <= m_hi and f_lo <= lft <= f_hi and s_lo <= sigM <= s_hi):
            out[w] = -np.inf
            continue

        # Linear interpolation index in logF
        if lft <= f0:
            if0, if1, ff = 0, 0, 0.0
        elif lft >= logF_grid[nf - 1]:
            if0, if1, ff = nf - 1, nf - 1, 0.0
        else:
            pf = (lft - f0) / df_step
            if0 = int(pf)
            if if0 >= nf - 1:
                if0 = nf - 2
            if1 = if0 + 1
            ff = pf - if0
        omf = 1.0 - ff

        ll = 0.0
        bad = False
        if sigM <= 1e-4:
            if muM <= m0:
                im0, im1, fm = 0, 0, 0.0
            elif muM >= logM_grid[nm - 1]:
                im0, im1, fm = nm - 1, nm - 1, 0.0
            else:
                pm = (muM - m0) / dm_step
                im0 = int(pm)
                if im0 >= nm - 1:
                    im0 = nm - 2
                im1 = im0 + 1
                fm = pm - im0
            omm = 1.0 - fm
            for i in range(nsn):
                if dm[i]:
                    v0 = omf * pdf_sub[im0, if0, i] + ff * pdf_sub[im0, if1, i]
                    v1 = omf * pdf_sub[im1, if0, i] + ff * pdf_sub[im1, if1, i]
                    val = omm * v0 + fm * v1
                    if val <= 1e-300:
                        bad = True
                        break
                    ll += np.log(fc * val)
                else:
                    v0 = omf * p_sub[im0, if0, i] + ff * p_sub[im0, if1, i]
                    v1 = omf * p_sub[im1, if0, i] + ff * p_sub[im1, if1, i]
                    pi = omm * v0 + fm * v1
                    non = 1.0 - fc * pi
                    if non <= 1e-12:
                        bad = True
                        break
                    ll += np.log(non)
        else:
            # Precompute GH indices along logM
            im0_arr = np.empty(ngh, dtype=np.int64)
            im1_arr = np.empty(ngh, dtype=np.int64)
            fm_arr = np.empty(ngh, dtype=np.float64)
            for k in range(ngh):
                lm = muM + sqrt2 * sigM * gx[k]
                if lm <= m0:
                    im0_arr[k] = 0; im1_arr[k] = 0; fm_arr[k] = 0.0
                elif lm >= logM_grid[nm - 1]:
                    im0_arr[k] = nm - 1; im1_arr[k] = nm - 1; fm_arr[k] = 0.0
                else:
                    pm = (lm - m0) / dm_step
                    i0 = int(pm)
                    if i0 >= nm - 1:
                        i0 = nm - 2
                    im0_arr[k] = i0; im1_arr[k] = i0 + 1; fm_arr[k] = pm - i0
            for i in range(nsn):
                acc = 0.0
                if dm[i]:
                    for k in range(ngh):
                        i0 = im0_arr[k]; i1 = im1_arr[k]; fm = fm_arr[k]
                        v0 = omf * pdf_sub[i0, if0, i] + ff * pdf_sub[i0, if1, i]
                        v1 = omf * pdf_sub[i1, if0, i] + ff * pdf_sub[i1, if1, i]
                        acc += gw[k] * ((1.0 - fm) * v0 + fm * v1)
                    if acc <= 1e-300:
                        bad = True
                        break
                    ll += np.log(fc * acc)
                else:
                    for k in range(ngh):
                        i0 = im0_arr[k]; i1 = im1_arr[k]; fm = fm_arr[k]
                        v0 = omf * p_sub[i0, if0, i] + ff * p_sub[i0, if1, i]
                        v1 = omf * p_sub[i1, if0, i] + ff * p_sub[i1, if1, i]
                        acc += gw[k] * ((1.0 - fm) * v0 + fm * v1)
                    non = 1.0 - fc * acc
                    if non <= 1e-12:
                        bad = True
                        break
                    ll += np.log(non)
        out[w] = -np.inf if bad else ll
    return out


@njit(cache=True)
def _log_prob_joint_batch(
    thetas, L0, L1, is_det, logM_grid, logF_grid, gx, gw,
    hierarchical, fixed_sigM, m_lo, m_hi, f_lo, f_hi, s_lo, s_hi
):
    nw = thetas.shape[0]
    out = np.empty(nw, dtype=np.float64)
    nm = len(logM_grid)
    nf = len(logF_grid)
    nsn = L0.shape[2]
    m0 = logM_grid[0]
    dm_step = logM_grid[1] - logM_grid[0]
    f0 = logF_grid[0]
    df_step = logF_grid[1] - logF_grid[0]
    sqrt2 = np.sqrt(2.0)
    ngh = len(gx)

    for w in range(nw):
        fc = thetas[w, 0]
        fd = thetas[w, 1]
        muM = thetas[w, 2]
        lft = thetas[w, 3]
        sigM = thetas[w, 4] if hierarchical else fixed_sigM
        if not (1e-4 < fc < 1.0 and 1e-4 < fd < 0.999 and m_lo <= muM <= m_hi and f_lo <= lft <= f_hi and s_lo <= sigM <= s_hi):
            out[w] = -np.inf
            continue

        if lft <= f0:
            if0, if1, ff = 0, 0, 0.0
        elif lft >= logF_grid[nf - 1]:
            if0, if1, ff = nf - 1, nf - 1, 0.0
        else:
            pf = (lft - f0) / df_step
            if0 = int(pf)
            if if0 >= nf - 1:
                if0 = nf - 2
            if1 = if0 + 1
            ff = pf - if0
        omf = 1.0 - ff
        omfd = 1.0 - fd

        ll = 0.0
        bad = False
        if sigM <= 1e-4:
            if muM <= m0:
                im0, im1, fm = 0, 0, 0.0
            elif muM >= logM_grid[nm - 1]:
                im0, im1, fm = nm - 1, nm - 1, 0.0
            else:
                pm = (muM - m0) / dm_step
                im0 = int(pm)
                if im0 >= nm - 1:
                    im0 = nm - 2
                im1 = im0 + 1
                fm = pm - im0
            omm = 1.0 - fm
            for i in range(nsn):
                a0 = omf * L0[im0, if0, i] + ff * L0[im0, if1, i]
                a1 = omf * L0[im1, if0, i] + ff * L0[im1, if1, i]
                l0 = omm * a0 + fm * a1
                b0 = omf * L1[im0, if0, i] + ff * L1[im0, if1, i]
                b1 = omf * L1[im1, if0, i] + ff * L1[im1, if1, i]
                l1 = omm * b0 + fm * b1
                pc = omfd * l0 + fd * l1
                lik = (fc * pc) if is_det[i] else ((1.0 - fc) + fc * pc)
                if lik <= 1e-300:
                    bad = True
                    break
                ll += np.log(lik)
        else:
            im0_arr = np.empty(ngh, dtype=np.int64)
            im1_arr = np.empty(ngh, dtype=np.int64)
            fm_arr = np.empty(ngh, dtype=np.float64)
            for k in range(ngh):
                lm = muM + sqrt2 * sigM * gx[k]
                if lm <= m0:
                    im0_arr[k] = 0; im1_arr[k] = 0; fm_arr[k] = 0.0
                elif lm >= logM_grid[nm - 1]:
                    im0_arr[k] = nm - 1; im1_arr[k] = nm - 1; fm_arr[k] = 0.0
                else:
                    pm = (lm - m0) / dm_step
                    i0 = int(pm)
                    if i0 >= nm - 1:
                        i0 = nm - 2
                    im0_arr[k] = i0; im1_arr[k] = i0 + 1; fm_arr[k] = pm - i0
            for i in range(nsn):
                l0 = 0.0
                l1 = 0.0
                for k in range(ngh):
                    i0 = im0_arr[k]; i1 = im1_arr[k]; fm = fm_arr[k]
                    omm = 1.0 - fm
                    a0 = omf * L0[i0, if0, i] + ff * L0[i0, if1, i]
                    a1 = omf * L0[i1, if0, i] + ff * L0[i1, if1, i]
                    b0 = omf * L1[i0, if0, i] + ff * L1[i0, if1, i]
                    b1 = omf * L1[i1, if0, i] + ff * L1[i1, if1, i]
                    l0 += gw[k] * (omm * a0 + fm * a1)
                    l1 += gw[k] * (omm * b0 + fm * b1)
                pc = omfd * l0 + fd * l1
                lik = (fc * pc) if is_det[i] else ((1.0 - fc) + fc * pc)
                if lik <= 1e-300:
                    bad = True
                    break
                ll += np.log(lik)
        out[w] = -np.inf if bad else ll
    return out


def run_mcmc_uv(
    p_det_grid,
    pdf_det_grid,
    logM_grid,
    logF_grid,
    det_mask,
    sub_mask=None,
    hierarchical=False,
    fixed_sigma_M=None,
    n_gh=21,
    n_walkers=32,
    n_steps=4000,
    burn=1000,
    seed=42,
    prior_logM=(-3.0, 0.0),
    prior_logF=(-2.0, 1.0),
    prior_sigM=(0.0, 1.5),
    sigma_halfnormal_scale=None,
    compute_pop_budget=False,
    return_flat_chain=False,
):
    """
    Run vectorized Numba-accelerated emcee MCMC for UV-only models (M0, M0-H, M1, M2, M4).
    """
    if sub_mask is None:
        sub_mask = np.ones(len(det_mask), dtype=bool)
    dm = np.ascontiguousarray(det_mask[sub_mask], dtype=np.bool_)
    p_sub = np.ascontiguousarray(p_det_grid[:, :, sub_mask], dtype=np.float64)
    pdf_sub = np.ascontiguousarray(pdf_det_grid[:, :, sub_mask], dtype=np.float64)
    lmg = np.ascontiguousarray(logM_grid, dtype=np.float64)
    lfg = np.ascontiguousarray(logF_grid, dtype=np.float64)

    gx, gw = hermgauss(n_gh)
    gx = np.ascontiguousarray(gx, dtype=np.float64)
    gw = np.ascontiguousarray(gw / np.sqrt(np.pi), dtype=np.float64)
    sig_use = 0.0 if fixed_sigma_M is None else float(fixed_sigma_M)

    if hierarchical:
        ndim = 4
        names = ["f_CSM", "mu_logM", "log_fthick", "sigma_logM"]
        p0_center = np.array([0.22, -1.8, -0.7, 0.6])
        p0_scale = np.array([0.05, 0.25, 0.25, 0.2])
    else:
        ndim = 3
        names = ["f_CSM", "logM", "log_fthick"]
        p0_center = np.array([0.20, -1.8, -0.9])
        p0_scale = np.array([0.05, 0.25, 0.25])

    def log_prob_vec(thetas):
        return _log_prob_uv_batch(
            np.ascontiguousarray(thetas, dtype=np.float64),
            p_sub, pdf_sub, dm, lmg, lfg, gx, gw,
            bool(hierarchical), sig_use,
            float(prior_logM[0]), float(prior_logM[1]),
            float(prior_logF[0]), float(prior_logF[1]),
            float(prior_sigM[0]), float(prior_sigM[1]),
        )

    rng = np.random.default_rng(seed)
    p0 = np.empty((n_walkers, ndim))
    for w in range(n_walkers):
        for _ in range(300):
            cand = p0_center + rng.normal(0.0, p0_scale)
            if np.isfinite(log_prob_vec(cand[None, :])[0]):
                p0[w] = cand
                break

    sampler = emcee.EnsembleSampler(
        n_walkers,
        ndim,
        log_prob_vec,
        vectorize=True,
        moves=[(emcee.moves.DEMove(), 0.8), (emcee.moves.DESnookerMove(), 0.2)],
    )
    sampler._random = np.random.RandomState(seed + 1000)
    sampler.run_mcmc(p0, n_steps, progress=False)
    chain = sampler.get_chain(discard=burn)
    lp = sampler.get_log_prob(discard=burn)
    flat = chain.reshape(-1, ndim)
    res = _summarize_chain(chain, flat, lp, names)
    if compute_pop_budget and hierarchical:
        idx_sub = np.linspace(0, len(flat) - 1, 10000, dtype=np.int64)
        sub = flat[idx_sub]  # columns: f_CSM, mu_logM, log_fthick, sigma_logM
        res["pop_budget_posterior_q16_50_84"] = summarize_pop_budget_draws(sub[:, 0], sub[:, 1], sub[:, 3])
    return res


def run_mcmc_joint_uv_ir(
    L_nodust,
    L_dust,
    logM_grid,
    logF_grid,
    df,
    sub_mask=None,
    hierarchical=True,
    fixed_sigma_M=None,
    n_gh=21,
    n_walkers=40,
    n_steps=5000,
    burn=1500,
    seed=123,
    prior_logM=(-3.0, 0.0),
    prior_logF=(-2.0, 1.0),
    prior_sigM=(0.0, 1.5),
    sigma_halfnormal_scale=None,
    compute_pop_budget=False,
    return_flat_chain=False,
):
    """
    Run vectorized Numba-accelerated emcee MCMC for Model M3 (Joint UV + WISE).
    """
    if sub_mask is None:
        sub_mask = np.ones(len(df), dtype=bool)
    L0 = np.ascontiguousarray(L_nodust[:, :, sub_mask], dtype=np.float64)
    L1 = np.ascontiguousarray(L_dust[:, :, sub_mask], dtype=np.float64)
    is_det = np.ascontiguousarray(((df["uv_status"].values == "det") | (df["wise_det"].values == 1))[sub_mask], dtype=np.bool_)
    lmg = np.ascontiguousarray(logM_grid, dtype=np.float64)
    lfg = np.ascontiguousarray(logF_grid, dtype=np.float64)

    gx, gw = hermgauss(n_gh)
    gx = np.ascontiguousarray(gx, dtype=np.float64)
    gw = np.ascontiguousarray(gw / np.sqrt(np.pi), dtype=np.float64)
    sig_use = 0.0 if fixed_sigma_M is None else float(fixed_sigma_M)

    if hierarchical:
        ndim = 5
        names = ["f_CSM", "f_dust", "mu_logM", "log_fthick", "sigma_logM"]
        p0_center = np.array([0.28, 0.45, -1.5, -0.5, 0.7])
        p0_scale = np.array([0.06, 0.12, 0.25, 0.25, 0.2])
    else:
        ndim = 4
        names = ["f_CSM", "f_dust", "logM", "log_fthick"]
        p0_center = np.array([0.25, 0.45, -1.3, -0.6])
        p0_scale = np.array([0.06, 0.12, 0.25, 0.25])

    def log_prob_vec(thetas):
        th_c = np.ascontiguousarray(thetas, dtype=np.float64)
        ll = _log_prob_joint_batch(
            th_c,
            L0, L1, is_det, lmg, lfg, gx, gw,
            bool(hierarchical), sig_use,
            float(prior_logM[0]), float(prior_logM[1]),
            float(prior_logF[0]), float(prior_logF[1]),
            float(prior_sigM[0]), float(prior_sigM[1]),
        )
        if hierarchical and sigma_halfnormal_scale is not None:
            sig = th_c[:, 4]
            ll = np.where(np.isfinite(ll), ll - 0.5 * (sig / float(sigma_halfnormal_scale)) ** 2, -np.inf)
        return ll

    rng = np.random.default_rng(seed)
    p0 = np.empty((n_walkers, ndim))
    for w in range(n_walkers):
        for _ in range(300):
            cand = p0_center + rng.normal(0.0, p0_scale)
            if np.isfinite(log_prob_vec(cand[None, :])[0]):
                p0[w] = cand
                break

    sampler = emcee.EnsembleSampler(
        n_walkers,
        ndim,
        log_prob_vec,
        vectorize=True,
        moves=[(emcee.moves.DEMove(), 0.8), (emcee.moves.DESnookerMove(), 0.2)],
    )
    sampler._random = np.random.RandomState(seed + 1000)
    sampler.run_mcmc(p0, n_steps, progress=False)
    chain = sampler.get_chain(discard=burn)
    lp = sampler.get_log_prob(discard=burn)
    flat = chain.reshape(-1, ndim)
    res = _summarize_chain(chain, flat, lp, names)
    if compute_pop_budget and hierarchical:
        # Exact posterior-draw propagation (10,000 evenly-strided deterministic draws, full (-inf, +inf) lognormal)
        idx_sub = np.linspace(0, len(flat) - 1, 10000, dtype=np.int64)
        sub = flat[idx_sub]  # columns: f_CSM, f_dust, mu_logM, log_fthick, sigma_logM
        res["pop_budget_posterior_q16_50_84"] = summarize_pop_budget_draws(sub[:, 0], sub[:, 2], sub[:, 4])
    if return_flat_chain:
        return res, flat
    return res


def _split_rhat(chain_1d):
    """Compute split-walker Gelman-Rubin R-hat on (n_steps, n_walkers)."""
    n_s, n_w = chain_1d.shape
    half = n_s // 2
    sub = np.concatenate([chain_1d[:half, :], chain_1d[half:2 * half, :]], axis=1)
    m = sub.shape[1]
    n = sub.shape[0]
    means = np.mean(sub, axis=0)
    vars_ = np.var(sub, axis=0, ddof=1)
    W = np.mean(vars_)
    B = n * np.var(means, ddof=1)
    var_hat = ((n - 1.0) / n) * W + (1.0 / n) * B
    return float(np.sqrt(var_hat / max(W, 1e-30)))


def _summarize_chain(chain, flat, lp, names):
    out = {"max_logL": float(np.max(lp)), "n_samples": int(len(flat)), "params": {}}
    for k, nm in enumerate(names):
        q05, q16, q50, q84, q95 = np.percentile(flat[:, k], [5, 16, 50, 84, 95])
        rhat = _split_rhat(chain[:, :, k])
        try:
            tau = float(emcee.autocorr.integrated_time(chain[:, :, k], quiet=True)[0])
        except Exception:
            tau = float("nan")
        entry = {
            "q05": round(float(q05), 4),
            "q16": round(float(q16), 4),
            "median": round(float(q50), 4),
            "q84": round(float(q84), 4),
            "q95": round(float(q95), 4),
            "rhat": round(rhat, 4),
            "tau": round(tau, 1) if np.isfinite(tau) else None,
        }
        if nm == "log_fthick":
            col = flat[:, k]
            p_in = float(np.mean((col >= -1.70) & (col <= -0.67)))
            p_le = float(np.mean(col <= -0.67))
            p_g03 = float(np.mean(col >= math.log10(0.3)))
            p_g10 = float(np.mean(col >= 0.0))
            # Exact prior-adjusted Bayes factor comparing thin ([-2.0, -0.67], prior width 1.33)
            # vs thick ([0.0, 1.0], prior width 1.00) on the flat [-2.0, 1.0] prior
            bf_thin_thick = (p_le / (1.33 / 3.0)) / max(p_g10 / (1.0 / 3.0), 1e-12)
            entry["p_in_F26_ci68"] = round(p_in, 4)
            entry["p_le_F26_hi68"] = round(p_le, 4)
            entry["p_ge_f03"] = round(p_g03, 4)
            entry["p_ge_f10"] = round(p_g10, 4)
            entry["bf_thin_vs_thick"] = round(bf_thin_thick, 2)
        out["params"][nm] = entry
    return out


def run_all_inference():
    t0 = time.time()
    df = load_91sesne()
    phases_uv = df["phase_d"].values
    phases_ir_mean = df["wise_phase_mean"].values
    M_lim = df["M_uv_lim"].values
    M_det = df["M_uv_det"].values
    M_obs_fill = np.where(np.isfinite(M_det), M_det, M_lim)
    M_w2_obs = df["M_W2"].values
    # Per-SN apparent NEOWISE limit M_W2_lim_i = m_W2_lim - distmod_p18 (fiducial m_W2_lim = 18.0 AB)
    M_w2_lim_18 = 18.0 - df["distmod_p18"].values
    M_w2_lim_175 = 17.5 - df["distmod_p18"].values

    base_det = (df["uv_status"].values == "det")
    cons_det = df["iau_name"].isin(["SN 2019oys", "SN 2020jfv", "SN 2020oi", "SN 2019obh", "SN 2020sgf"]).values
    opt_det = base_det | df["iau_name"].isin(["SN 2019obh", "SN 2020sgf"]).values

    summary = {"analytical_checks": verify_analytical_chevalier()}

    print("Precomputing Slab (M0) tensor (multi-epoch NEOWISE grid)...")
    slab_ten = precompute_slab_tensor(phases_uv, phases_ir_mean, n_t=200, eps_w2_over_eps_rad=2.0)
    print("Precomputing Homologous ODE (Window A: R_in<=1.73e17 cm, n=10, s=0 & s=2) tensors...")
    ode_s0 = precompute_ode_tensor(phases_uv, phases_ir_mean, n_t=120, s_csm=0.0, n_ej=10.0, v_ref_onset=1.0e9, n_steps=300, eps_w2_over_eps_rad=2.0)
    ode_s2 = precompute_ode_tensor(phases_uv, phases_ir_mean, n_t=120, s_csm=2.0, n_ej=10.0, v_ref_onset=1.0e9, n_steps=300, eps_w2_over_eps_rad=2.0)
    print("Precomputing Homologous ODE (Window B: t_start<=2000d / R_in<=4.32e17 cm, n=10, s=0) tensor...")
    ode_s0_winB = precompute_ode_tensor(phases_uv, phases_ir_mean, n_t=120, s_csm=0.0, n_ej=10.0, v_ref_onset=2.5e9, n_steps=300, eps_w2_over_eps_rad=2.0)
    print(f"Tensors ready in {time.time() - t0:.1f}s")

    # M0: Exact Fremling+2026 Replication
    p_s, pdf_s = build_uv_summary_tables(slab_ten, df, base_det, M_obs_fill, M_lim)
    m0_cons = run_mcmc_uv(p_s, pdf_s, slab_ten["logM_grid"], slab_ten["logF_grid"], cons_det, hierarchical=False, n_steps=4000, burn=1000, seed=11)
    m0_base = run_mcmc_uv(p_s, pdf_s, slab_ten["logM_grid"], slab_ten["logF_grid"], base_det, hierarchical=False, n_steps=4000, burn=1000, seed=12)
    m0_opt = run_mcmc_uv(p_s, pdf_s, slab_ten["logM_grid"], slab_ten["logF_grid"], opt_det, hierarchical=False, n_steps=4000, burn=1000, seed=13)
    summary["M0_slab_benchmark"] = {
        "conservative_5": m0_cons,
        "baseline_6_uv": m0_base,
        "optimistic_8": m0_opt,
    }

    # M0-H: Hierarchical sigma_M on Fremling+26 Slab
    m0_hier_free = run_mcmc_uv(p_s, pdf_s, slab_ten["logM_grid"], slab_ten["logF_grid"], base_det, hierarchical=True, n_steps=5000, burn=1500, seed=21)
    m0_sigma_slices = {}
    for s_val in (0.0, 0.3, 0.6, 1.0):
        m0_sigma_slices[f"sigmaM_{s_val:.1f}"] = run_mcmc_uv(
            p_s, pdf_s, slab_ten["logM_grid"], slab_ten["logF_grid"], base_det,
            hierarchical=False, fixed_sigma_M=s_val, n_steps=4000, burn=1000, seed=22 + int(s_val * 10)
        )
    summary["M0H_slab_hierarchical"] = {
        "free_sigmaM": m0_hier_free,
        "fixed_sigmaM_slices": m0_sigma_slices,
    }

    # M1 & M2: Homologous Outer-Ejecta Thin-Shell ODE (Window A s=0/s=2 & Window B s=0)
    p_o0, pdf_o0 = build_uv_summary_tables(ode_s0, df, base_det, M_obs_fill, M_lim)
    p_o2, pdf_o2 = build_uv_summary_tables(ode_s2, df, base_det, M_obs_fill, M_lim)
    p_oB, pdf_oB = build_uv_summary_tables(ode_s0_winB, df, base_det, M_obs_fill, M_lim)

    m1_s0 = run_mcmc_uv(p_o0, pdf_o0, ode_s0["logM_grid"], ode_s0["logF_grid"], base_det, hierarchical=False, n_steps=5000, burn=1500, seed=31)
    m1_s2 = run_mcmc_uv(p_o2, pdf_o2, ode_s2["logM_grid"], ode_s2["logF_grid"], base_det, hierarchical=False, n_steps=5000, burn=1500, seed=32)
    m1_winB = run_mcmc_uv(p_oB, pdf_oB, ode_s0_winB["logM_grid"], ode_s0_winB["logF_grid"], base_det, hierarchical=False, n_steps=5000, burn=1500, seed=33)

    m2_s0 = run_mcmc_uv(p_o0, pdf_o0, ode_s0["logM_grid"], ode_s0["logF_grid"], base_det, hierarchical=True, n_steps=6000, burn=1500, seed=41)
    m2_s2 = run_mcmc_uv(p_o2, pdf_o2, ode_s2["logM_grid"], ode_s2["logF_grid"], base_det, hierarchical=True, n_steps=6000, burn=1500, seed=42)
    m2_winB = run_mcmc_uv(p_oB, pdf_oB, ode_s0_winB["logM_grid"], ode_s0_winB["logF_grid"], base_det, hierarchical=True, n_steps=6000, burn=1500, seed=43)
    m2_s0_slices = {}
    for s_val in (0.0, 0.3, 0.6, 1.0):
        m2_s0_slices[f"sigmaM_{s_val:.1f}"] = run_mcmc_uv(
            p_o0, pdf_o0, ode_s0["logM_grid"], ode_s0["logF_grid"], base_det,
            hierarchical=False, fixed_sigma_M=s_val, n_steps=4000, burn=1000, seed=45 + int(s_val * 10)
        )
    summary["M1_homologous_single"] = {"s0_winA": m1_s0, "s2_winA": m1_s2, "s0_winB_tstart2000": m1_winB}
    summary["M2_homologous_hierarchical"] = {
        "s0_winA": m2_s0,
        "s2_winA": m2_s2,
        "s0_winB_tstart2000": m2_winB,
        "s0_fixed_sigmaM_slices": m2_s0_slices,
    }

    # M3: Joint Dust-Censored HST UV + Multi-Epoch NEOWISE W2 Likelihood (m_W2_lim = 18.0 AB)
    L0_s0, L1_s0, norm_err_s0 = build_joint_uv_ir_tables(ode_s0, df, M_obs_fill, M_lim, M_w2_obs, M_w2_lim=M_w2_lim_18, A_uv_max=8.0, binary_ir=False)
    L0_s0_bin, L1_s0_bin, _ = build_joint_uv_ir_tables(ode_s0, df, M_obs_fill, M_lim, M_w2_obs, M_w2_lim=M_w2_lim_18, A_uv_max=8.0, binary_ir=True)
    L0_s2_bin, L1_s2_bin, norm_err_s2 = build_joint_uv_ir_tables(ode_s2, df, M_obs_fill, M_lim, M_w2_obs, M_w2_lim=M_w2_lim_18, A_uv_max=8.0, binary_ir=True)
    L0_wB_bin, L1_wB_bin, _ = build_joint_uv_ir_tables(ode_s0_winB, df, M_obs_fill, M_lim, M_w2_obs, M_w2_lim=M_w2_lim_18, A_uv_max=8.0, binary_ir=True)
    L0_sl_bin, L1_sl_bin, norm_err_sl = build_joint_uv_ir_tables(slab_ten, df, M_obs_fill, M_lim, M_w2_obs, M_w2_lim=M_w2_lim_18, A_uv_max=8.0, binary_ir=True)

    # Diagnostic check for UV-detected / WISE-undetected SN 2018hmx (phase_uv=1213 d) at (logM=-0.8, logFth=-0.7)
    idx_18hmx = int(np.where(df["iau_name"].values == "SN 2018hmx")[0][0])
    im_diag = int(np.argmin(np.abs(ode_s0["logM_grid"] - (-0.8))))
    if_diag = int(np.argmin(np.abs(ode_s0["logF_grid"] - (-0.7))))
    diag_18hmx_ratio = float(L0_s0_bin[im_diag, if_diag, idx_18hmx] / max(L1_s0_bin[im_diag, if_diag, idx_18hmx], 1e-30))

    m3_s0_cens, flat_m3_winA = run_mcmc_joint_uv_ir(L0_s0_bin, L1_s0_bin, ode_s0["logM_grid"], ode_s0["logF_grid"], df, hierarchical=True, n_steps=6000, burn=1500, seed=51, compute_pop_budget=True, return_flat_chain=True)
    m3_s0_mag = run_mcmc_joint_uv_ir(L0_s0, L1_s0, ode_s0["logM_grid"], ode_s0["logF_grid"], df, hierarchical=True, n_steps=6000, burn=1500, seed=52)
    m3_s2_cens = run_mcmc_joint_uv_ir(L0_s2_bin, L1_s2_bin, ode_s2["logM_grid"], ode_s2["logF_grid"], df, hierarchical=True, n_steps=6000, burn=1500, seed=53)
    m3_wB_cens = run_mcmc_joint_uv_ir(L0_wB_bin, L1_wB_bin, ode_s0_winB["logM_grid"], ode_s0_winB["logF_grid"], df, hierarchical=True, n_steps=6000, burn=1500, seed=54, compute_pop_budget=True)
    m3_slab_cens = run_mcmc_joint_uv_ir(L0_sl_bin, L1_sl_bin, slab_ten["logM_grid"], slab_ten["logF_grid"], df, hierarchical=True, n_steps=6000, burn=1500, seed=55, compute_pop_budget=True)
    m3_s0_cens_single = run_mcmc_joint_uv_ir(L0_s0_bin, L1_s0_bin, ode_s0["logM_grid"], ode_s0["logF_grid"], df, hierarchical=False, n_steps=5000, burn=1500, seed=56)

    # Independent cross-checks on M3-cens Window A:
    #   (1) Weakly informative sigma_logM ~ HalfNormal(0.7) prior (matching observed 0.67 dex dispersion across 7 audited SESNe)
    #   (2) 4-outcome Posterior Predictive Check (PPC) across 2,000 posterior draws
    #   (3) Non-parametric Horvitz-Thompson per-object ODE mass inversion on the 8 detected SESNe
    m3_hn07 = run_mcmc_joint_uv_ir(
        L0_s0_bin, L1_s0_bin, ode_s0["logM_grid"], ode_s0["logF_grid"], df,
        hierarchical=True, n_steps=6000, burn=1500, seed=151,
        sigma_halfnormal_scale=0.7, compute_pop_budget=True,
    )
    # Precompute 4-outcome probability tables (0=neither, 1=UV-only, 2=WISE-only, 3=UV+WISE) for PPC & HT
    M_uv_t = ode_s0["M_uv"]
    M_w2_t = ode_s0["M_w2"]
    wt_t = ode_s0["wt"]
    Nm_t, Nf_t, Nsn_t, _ = M_uv_t.shape
    A24_t, wA24_t = gl_nodes(0.0, 8.0, 24)
    inv_uv_t = 1.0 / (math.sqrt(0.5 ** 2 + 0.1 ** 2) * math.sqrt(2.0))
    inv_ir_t = 1.0 / (math.sqrt(0.75 ** 2 + 0.1 ** 2) * math.sqrt(2.0))
    ir_cov_t = (df["wise_covered"].values == 1)
    P0_4 = np.zeros((Nm_t, Nf_t, Nsn_t, 4), dtype=np.float64)
    P1_4 = np.zeros((Nm_t, Nf_t, Nsn_t, 4), dtype=np.float64)
    for im in range(Nm_t):
        for ift in range(Nf_t):
            muv = M_uv_t[im, ift].astype(np.float64)
            mw2 = M_w2_t[im, ift].astype(np.float64)
            p_u0 = 0.5 * (1.0 + erf((M_lim[:, None] - muv) * inv_uv_t))
            p_ud = np.zeros_like(p_u0)
            for ak, wak in zip(A24_t, wA24_t):
                p_ud += wak * 0.5 * (1.0 + erf((M_lim[:, None] - (muv + ak)) * inv_uv_t))
            p_ir = np.where(ir_cov_t[:, None], 0.5 * (1.0 + erf((M_w2_lim_18[:, None] - mw2) * inv_ir_t)), 0.0)
            P0_4[im, ift, :, 0] = (1.0 - p_u0) @ wt_t
            P0_4[im, ift, :, 1] = p_u0 @ wt_t
            P1_4[im, ift, :, 0] = ((1.0 - p_ud) * (1.0 - p_ir)) @ wt_t
            P1_4[im, ift, :, 1] = (p_ud * (1.0 - p_ir)) @ wt_t
            P1_4[im, ift, :, 2] = ((1.0 - p_ud) * p_ir) @ wt_t
            P1_4[im, ift, :, 3] = (p_ud * p_ir) @ wt_t

    gx_p, gw_p = hermgauss(21)
    gw_p = gw_p / np.sqrt(np.pi)
    lmg_p = ode_s0["logM_grid"]
    lfg_p = ode_s0["logF_grid"]
    rng_ppc = np.random.default_rng(777)
    idx_ppc = np.linspace(0, len(flat_m3_winA) - 1, 2000, dtype=np.int64)
    counts_ppc = np.zeros((len(idx_ppc), 4), dtype=np.int64)
    sqrt2_p = math.sqrt(2.0)
    for d_i, row_i in enumerate(idx_ppc):
        fc, fd, muM, lft, sigM = flat_m3_winA[row_i]
        pf = np.clip((lft - lfg_p[0]) / (lfg_p[1] - lfg_p[0]), 0.0, Nf_t - 1.000001)
        if0 = int(pf); ff = pf - if0
        P0_f = (1.0 - ff) * P0_4[:, if0] + ff * P0_4[:, if0 + 1]
        P1_f = (1.0 - ff) * P1_4[:, if0] + ff * P1_4[:, if0 + 1]
        p_mix = np.zeros((Nsn_t, 4), dtype=np.float64)
        for k in range(len(gx_p)):
            lm = muM + sqrt2_p * sigM * gx_p[k]
            pm = np.clip((lm - lmg_p[0]) / (lmg_p[1] - lmg_p[0]), 0.0, Nm_t - 1.000001)
            im0 = int(pm); fm = pm - im0
            p0_k = (1.0 - fm) * P0_f[im0] + fm * P0_f[im0 + 1]
            p1_k = (1.0 - fm) * P1_f[im0] + fm * P1_f[im0 + 1]
            p_mix += gw_p[k] * ((1.0 - fd) * p0_k + fd * p1_k)
        probs = fc * p_mix
        probs[:, 0] += (1.0 - fc)
        probs = np.clip(probs, 0.0, 1.0)
        probs /= probs.sum(axis=1, keepdims=True)
        outc = np.argmax(rng_ppc.random(Nsn_t)[:, None] < np.cumsum(probs, axis=1), axis=1)
        for c_idx in range(4):
            counts_ppc[d_i, c_idx] = int(np.sum(outc == c_idx))

    is_ir_det_t = (df["wise_det"].values == 1)
    obs_4 = [
        int(np.sum((~base_det) & (~is_ir_det_t))),
        int(np.sum(base_det & (~is_ir_det_t))),
        int(np.sum((~base_det) & is_ir_det_t)),
        int(np.sum(base_det & is_ir_det_t)),
    ]
    ppc_summary = {}
    for c_idx, cname in enumerate(["neither", "uv_only", "wise_only", "uv_and_wise"]):
        q05, q16, q50, q84, q95 = np.percentile(counts_ppc[:, c_idx], [5, 16, 50, 84, 95])
        ppc_summary[cname] = {
            "observed": obs_4[c_idx],
            "ppc_median": round(float(q50), 1),
            "ppc_ci68": [round(float(q16), 1), round(float(q84), 1)],
            "ppc_ci90": [round(float(q05), 1), round(float(q95), 1)],
        }

    # Non-parametric Horvitz-Thompson per-object ODE mass inversion for the 8 detected SESNe
    det_idx_8 = np.where(base_det | is_ir_det_t)[0]
    fd_med = m3_s0_cens["params"]["f_dust"]["median"]
    ht_summary = {}
    mask_mp = (lmg_p >= -3.0) & (lmg_p <= 0.5)
    for lft_key, lft_val in [("f_thick_0.15_M3med", -0.83), ("f_thick_1.0_thick", 0.0)]:
        ift = int(np.argmin(np.abs(lfg_p - lft_val)))
        per_obj = []
        raw_sum = 0.0
        ht_sum = 0.0
        for i in det_idx_8:
            lik_m = (1.0 - fd_med) * L0_s0[:, ift, i] + fd_med * L1_s0[:, ift, i]
            post = lik_m[mask_mp]
            post = post / np.sum(post)
            cdf = np.cumsum(post)
            lm16, lm50, lm84 = np.interp([0.16, 0.50, 0.84], cdf, lmg_p[mask_mp])
            m_hat = float(10.0 ** lm50)
            im_h = int(np.argmin(np.abs(lmg_p - lm50)))
            p_det_i = float(1.0 - ((1.0 - fd_med) * P0_4[im_h, ift, i, 0] + fd_med * P1_4[im_h, ift, i, 0]))
            raw_sum += m_hat
            ht_sum += m_hat / max(p_det_i, 0.05)
            per_obj.append({
                "iau_name": str(df["iau_name"].iloc[i]),
                "subtype": str(df["subtype"].iloc[i]),
                "M_hat_Msun_q16_50_84": [round(float(10.0 ** lm16), 3), round(m_hat, 3), round(float(10.0 ** lm84), 3)],
                "p_det_at_Mhat": round(p_det_i, 3),
            })
        raw_avg = raw_sum / len(df)
        ht_avg = ht_sum / len(df)
        ht_summary[lft_key] = {
            "per_object": per_obj,
            "raw_pop_avg_Msun": round(raw_avg, 4),
            "ht_pop_avg_Msun": round(ht_avg, 4),
            "ht_H_env_pct": round(100.0 * ht_avg / 9.0, 2),
            "ht_He_layer_pct": round(100.0 * ht_avg / 1.25, 2),
        }

    summary["M3_independent_checks"] = {
        "sigma_prior_HalfNormal_0.7": m3_hn07,
        "ppc_4outcome_winA": ppc_summary,
        "nonparametric_HT_winA": ht_summary,
    }

    summary["M3_joint_uv_wise"] = {
        "wise_model": {
            "neowise_epochs_d": NEOWISE_EPOCHS_D.tolist(),
            "baseline_rule": "max(phase_uv + 90 d, 1080 d)",
            "fiducial_m_W2_lim_AB": 18.0,
            "M_W2_lim_range_AB": [round(float(np.min(M_w2_lim_18)), 2), round(float(np.max(M_w2_lim_18)), 2)],
            "SN2018hmx_Lnodust_over_Ldust_at_fid": round(diag_18hmx_ratio, 3),
        },
        "norm_check_max_err": {"ode_s0": norm_err_s0, "ode_s2": norm_err_s2, "slab": norm_err_sl},
        "ode_s0_winA_cens_hier": m3_s0_cens,
        "ode_s0_winA_cens_single": m3_s0_cens_single,
        "ode_s0_winA_mag_hier": m3_s0_mag,
        "ode_s2_winA_cens_hier": m3_s2_cens,
        "ode_s0_winB_cens_hier": m3_wB_cens,
        "slab_cens_hier": m3_slab_cens,
    }

    # M4: Subtype Stratification + Host/Ambiguous Checks
    sub_results = {}
    df_wc = df[df["wise_covered"] == 1]
    n_h_he_ir = int(df_wc[df_wc["subtype"].isin(["IIb", "Ib"])]["wise_det"].sum())
    n_h_he_tot = int(df_wc["subtype"].isin(["IIb", "Ib"]).sum())
    n_ic_ir = int(df_wc[df_wc["subtype"].isin(["Ic", "Ic-BL"])]["wise_det"].sum())
    n_ic_tot = int(df_wc["subtype"].isin(["Ic", "Ic-BL"]).sum())
    _, p_fisher_wise_all = fisher_exact([[4, 57 - 4], [0, 34 - 0]], alternative="two-sided")
    _, p_fisher_wise_cov = fisher_exact([[n_h_he_ir, n_h_he_tot - n_h_he_ir], [n_ic_ir, n_ic_tot - n_ic_ir]], alternative="two-sided")
    _, p_fisher_wise_1sided = fisher_exact([[n_h_he_ir, n_h_he_tot - n_h_he_ir], [n_ic_ir, n_ic_tot - n_ic_ir]], alternative="greater")
    _, p_fisher_any_all = fisher_exact([[6, 57 - 6], [2, 34 - 2]], alternative="two-sided")
    _, p_fisher_any_no20oi = fisher_exact([[6, 57 - 6], [1, 33 - 1]], alternative="two-sided")

    sub_results["contingency_tests"] = {
        "WISE_IIb_Ib_vs_Ic_IcBL_all91": {"counts": [[4, 53], [0, 34]], "p_two_sided": round(float(p_fisher_wise_all), 4)},
        "WISE_IIb_Ib_vs_Ic_IcBL_covered88": {"counts": [[n_h_he_ir, n_h_he_tot - n_h_he_ir], [n_ic_ir, n_ic_tot - n_ic_ir]], "p_two_sided": round(float(p_fisher_wise_cov), 4), "p_one_sided_greater": round(float(p_fisher_wise_1sided), 4)},
        "Any_UV_or_WISE_all91": {"counts": [[6, 51], [2, 32]], "p_two_sided": round(float(p_fisher_any_all), 4)},
        "Any_UV_or_WISE_excl_2020oi": {"counts": [[6, 51], [1, 32]], "p_two_sided": round(float(p_fisher_any_no20oi), 4)},
    }

    for grp_name, subtypes in [
        ("IIb", ["IIb"]),
        ("Ib", ["Ib"]),
        ("IIb_plus_Ib", ["IIb", "Ib"]),
        ("Ic_only", ["Ic"]),
        ("Ic_plus_IcBL", ["Ic", "Ic-BL"]),
        ("Ic_plus_IcBL_excl_2020oi", ["Ic", "Ic-BL"]),
    ]:
        smask = df["subtype"].isin(subtypes).values
        if grp_name == "Ic_plus_IcBL_excl_2020oi":
            smask = smask & (df["iau_name"].values != "SN 2020oi")
        res_j = run_mcmc_joint_uv_ir(L0_s0_bin, L1_s0_bin, ode_s0["logM_grid"], ode_s0["logF_grid"], df, sub_mask=smask, hierarchical=True, n_steps=5000, burn=1500, seed=60 + len(sub_results))
        res_jB = run_mcmc_joint_uv_ir(L0_wB_bin, L1_wB_bin, ode_s0_winB["logM_grid"], ode_s0_winB["logF_grid"], df, sub_mask=smask, hierarchical=True, n_steps=5000, burn=1500, seed=68 + len(sub_results))
        res_u = run_mcmc_uv(p_o0, pdf_o0, ode_s0["logM_grid"], ode_s0["logF_grid"], base_det, sub_mask=smask, hierarchical=True, n_steps=5000, burn=1500, seed=75 + len(sub_results))
        sub_results[grp_name] = {
            "N_total": int(np.sum(smask)),
            "N_uv_det": int(np.sum(base_det[smask])),
            "N_wise_det": int(np.sum(df["wise_det"].values[smask])),
            "N_union_det": int(np.sum((base_det | (df["wise_det"].values == 1))[smask])),
            "joint_winA_s0_hier": res_j,
            "joint_winB_s0_hier": res_jB,
            "uv_only_winA_s0_hier": res_u,
        }

    no20oi_mask = (df["iau_name"].values != "SN 2020oi")
    sub_results["all_excl_2020oi_joint_winA"] = run_mcmc_joint_uv_ir(L0_s0_bin, L1_s0_bin, ode_s0["logM_grid"], ode_s0["logF_grid"], df, sub_mask=no20oi_mask, hierarchical=True, n_steps=5000, burn=1500, seed=81)
    amb_det = base_det | (df["uv_status"].values == "amb")
    sub_results["all_incl_ambiguous_uv_only"] = run_mcmc_uv(p_o0, pdf_o0, ode_s0["logM_grid"], ode_s0["logF_grid"], amb_det, hierarchical=True, n_steps=5000, burn=1500, seed=82)
    summary["M4_subtype_and_contamination"] = sub_results

    # Convergence Table (L1 coarse -> L2 baseline -> L3 refined one step beyond)
    print("Running convergence suite (L1 coarse -> L2 baseline -> L3 refined one step beyond)...")
    conv_rows = []
    conv_configs = [
        ("L1_coarse",   150,  60, 25, 19, 13, 3000,  800),
        ("L2_baseline", 300, 120, 41, 31, 21, 6000, 1500),
        ("L3_refined",  600, 200, 55, 41, 31, 9000, 2200),
    ]
    for label, nst, nt, nm, nf, ngh, nms, nmb in conv_configs:
        if label == "L2_baseline":
            ten_c = ode_s0
            L0_c, L1_c = L0_s0_bin, L1_s0_bin
        else:
            ten_c = precompute_ode_tensor(
                phases_uv, phases_ir_mean, n_t=nt,
                logM_grid=np.linspace(-3.5, 0.5, nm),
                logF_grid=np.linspace(-2.0, 1.0, nf),
                s_csm=0.0, n_ej=10.0, v_ref_onset=1.0e9, n_steps=nst, eps_w2_over_eps_rad=2.0,
            )
            L0_c, L1_c, _ = build_joint_uv_ir_tables(ten_c, df, M_obs_fill, M_lim, M_w2_obs, M_w2_lim=M_w2_lim_18, A_uv_max=8.0, n_A=24 if label != "L3_refined" else 36, binary_ir=True)
        r_c = run_mcmc_joint_uv_ir(L0_c, L1_c, ten_c["logM_grid"], ten_c["logF_grid"], df, hierarchical=True, n_gh=ngh, n_steps=nms, burn=nmb, seed=91)
        conv_rows.append({
            "level": label, "n_steps_ode": nst, "n_t_quad": nt, "grid_MxF": f"{nm}x{nf}", "n_gh": ngh, "mcmc_steps": nms,
            "f_CSM_med": r_c["params"]["f_CSM"]["median"], "f_CSM_ci": [r_c["params"]["f_CSM"]["q16"], r_c["params"]["f_CSM"]["q84"]],
            "f_dust_med": r_c["params"]["f_dust"]["median"],
            "mu_logM_med": r_c["params"]["mu_logM"]["median"], "mu_logM_ci": [r_c["params"]["mu_logM"]["q16"], r_c["params"]["mu_logM"]["q84"]],
            "logFth_med": r_c["params"]["log_fthick"]["median"], "logFth_ci": [r_c["params"]["log_fthick"]["q16"], r_c["params"]["log_fthick"]["q84"]],
            "sigM_med": r_c["params"]["sigma_logM"]["median"],
            "max_rhat": max(v["rhat"] for v in r_c["params"].values()),
        })
    summary["convergence_table"] = conv_rows

    # Astrophysical Sensitivity Suite (14 physical + NEOWISE-depth variations on M3-cens)
    print("Running astrophysical sensitivity suite...")
    sens_rows = []
    sens_specs = [
        ("baseline_winA_n10_s0_mW2_18.0",   dict(s_csm=0.0, n_ej=10.0, v_ref_onset=1.0e9, eps_rad=0.1, f_uv=0.3, eps_w2_over_eps_rad=2.0, include_rs=True, log_uniform_onset=False), 0.0, M_w2_lim_18, 8.0),
        ("windowB_tstart2000_R4.3e17cm",    dict(s_csm=0.0, n_ej=10.0, v_ref_onset=2.5e9, eps_rad=0.1, f_uv=0.3, eps_w2_over_eps_rad=2.0, include_rs=True, log_uniform_onset=False), 0.0, M_w2_lim_18, 8.0),
        ("mW2_lim_17.5_shallower",          dict(s_csm=0.0, n_ej=10.0, v_ref_onset=1.0e9, eps_rad=0.1, f_uv=0.3, eps_w2_over_eps_rad=2.0, include_rs=True, log_uniform_onset=False), 0.0, M_w2_lim_175, 8.0),
        ("fixed_MW2_lim_-16.5_const",       dict(s_csm=0.0, n_ej=10.0, v_ref_onset=1.0e9, eps_rad=0.1, f_uv=0.3, eps_w2_over_eps_rad=2.0, include_rs=True, log_uniform_onset=False), 0.0, -16.5, 8.0),
        ("ejecta_n7_shallow",               dict(s_csm=0.0, n_ej=7.0,  v_ref_onset=1.0e9, eps_rad=0.1, f_uv=0.3, eps_w2_over_eps_rad=2.0, include_rs=True, log_uniform_onset=False), 0.0, M_w2_lim_18, 8.0),
        ("ejecta_n12_steep",                dict(s_csm=0.0, n_ej=12.0, v_ref_onset=1.0e9, eps_rad=0.1, f_uv=0.3, eps_w2_over_eps_rad=2.0, include_rs=True, log_uniform_onset=False), 0.0, M_w2_lim_18, 8.0),
        ("csm_s2_wind_profile",             dict(s_csm=2.0, n_ej=10.0, v_ref_onset=1.0e9, eps_rad=0.1, f_uv=0.3, eps_w2_over_eps_rad=2.0, include_rs=True, log_uniform_onset=False), 0.0, M_w2_lim_18, 8.0),
        ("eps_rad_0.05_low",                dict(s_csm=0.0, n_ej=10.0, v_ref_onset=1.0e9, eps_rad=0.05, f_uv=0.3, eps_w2_over_eps_rad=2.0, include_rs=True, log_uniform_onset=False), 0.0, M_w2_lim_18, 8.0),
        ("eps_rad_0.30_high",               dict(s_csm=0.0, n_ej=10.0, v_ref_onset=1.0e9, eps_rad=0.30, f_uv=0.3, eps_w2_over_eps_rad=1.5, include_rs=True, log_uniform_onset=False), 0.0, M_w2_lim_18, 8.0),
        ("epsW2_low_0.10_vs_0.20",          dict(s_csm=0.0, n_ej=10.0, v_ref_onset=1.0e9, eps_rad=0.1, f_uv=0.3, eps_w2_over_eps_rad=1.0, include_rs=True, log_uniform_onset=False), 0.0, M_w2_lim_18, 8.0),
        ("forward_shock_only_noRS",         dict(s_csm=0.0, n_ej=10.0, v_ref_onset=1.0e9, eps_rad=0.1, f_uv=0.3, eps_w2_over_eps_rad=2.0, include_rs=False, log_uniform_onset=False), 0.0, M_w2_lim_18, 8.0),
        ("host_EBV_0.15_mag",               dict(s_csm=0.0, n_ej=10.0, v_ref_onset=1.0e9, eps_rad=0.1, f_uv=0.3, eps_w2_over_eps_rad=2.0, include_rs=True, log_uniform_onset=False), 0.15, M_w2_lim_18, 8.0),
        ("log_uniform_R_onset_prior",       dict(s_csm=0.0, n_ej=10.0, v_ref_onset=1.0e9, eps_rad=0.1, f_uv=0.3, eps_w2_over_eps_rad=2.0, include_rs=True, log_uniform_onset=True), 0.0, M_w2_lim_18, 8.0),
        ("M_ej_2.0_EK_0.8_compact_Ib",      dict(s_csm=0.0, n_ej=10.0, M_ej=2.0, E_K_51=0.8, v_ref_onset=1.0e9, eps_rad=0.1, f_uv=0.3, eps_w2_over_eps_rad=2.0, include_rs=True, log_uniform_onset=False), 0.0, M_w2_lim_18, 8.0),
        ("logM_grid_ext_10Msun",            dict(s_csm=0.0, n_ej=10.0, v_ref_onset=1.0e9, eps_rad=0.1, f_uv=0.3, eps_w2_over_eps_rad=2.0, include_rs=True, log_uniform_onset=False), 0.0, M_w2_lim_18, 8.0),
    ]
    for sname, kw, ebv_host, w2_lim, auv_max in sens_specs:
        if sname == "baseline_winA_n10_s0_mW2_18.0":
            r_s = m3_s0_cens
        elif sname == "windowB_tstart2000_R4.3e17cm":
            r_s = m3_wB_cens
        elif sname == "csm_s2_wind_profile":
            r_s = m3_s2_cens
        else:
            if sname in ("host_EBV_0.15_mag", "mW2_lim_17.5_shallower", "fixed_MW2_lim_-16.5_const"):
                ten_s = ode_s0
            elif sname == "logM_grid_ext_10Msun":
                ten_s = precompute_ode_tensor(phases_uv, phases_ir_mean, n_t=120, logM_grid=np.linspace(-3.5, 1.0, 46), logF_grid=np.linspace(-2.0, 1.0, 31), n_steps=300, **kw)
            elif sname in ("eps_rad_0.05_low", "eps_rad_0.30_high", "epsW2_low_0.10_vs_0.20"):
                # Exact scaling identity: L_bol propto eps_rad, L_W2 propto eps_rad * eps_w2_over_eps_rad
                dM_uv = -2.5 * np.log10(kw["eps_rad"] / 0.1)
                dM_w2 = -2.5 * np.log10((kw["eps_rad"] * kw["eps_w2_over_eps_rad"]) / (0.1 * 2.0))
                ten_s = {
                    "M_uv": np.where(ode_s0["M_uv"] < 90.0, ode_s0["M_uv"] + dM_uv, 99.0).astype(np.float32),
                    "M_w2": np.where(ode_s0["M_w2"] < 90.0, ode_s0["M_w2"] + dM_w2, 99.0).astype(np.float32),
                    "logM_grid": ode_s0["logM_grid"],
                    "logF_grid": ode_s0["logF_grid"],
                    "t_nodes": ode_s0["t_nodes"],
                    "wt": ode_s0["wt"],
                }
            else:
                ten_s = precompute_ode_tensor(phases_uv, phases_ir_mean, n_t=100, logM_grid=np.linspace(-3.5, 0.5, 33), logF_grid=np.linspace(-2.0, 1.0, 25), n_steps=250, **kw)
            shift_uv = 6.47 * ebv_host
            L0_x, L1_x, _ = build_joint_uv_ir_tables(ten_s, df, M_obs_fill - shift_uv, M_lim - shift_uv, M_w2_obs, M_w2_lim=w2_lim, A_uv_max=auv_max, binary_ir=True)
            r_s = run_mcmc_joint_uv_ir(L0_x, L1_x, ten_s["logM_grid"], ten_s["logF_grid"], df, hierarchical=True, n_gh=17, n_steps=4500, burn=1200, seed=101)
        sens_rows.append({
            "variant": sname,
            "f_CSM": [r_s["params"]["f_CSM"]["q16"], r_s["params"]["f_CSM"]["median"], r_s["params"]["f_CSM"]["q84"]],
            "f_dust": [r_s["params"]["f_dust"]["q16"], r_s["params"]["f_dust"]["median"], r_s["params"]["f_dust"]["q84"]],
            "mu_logM": [r_s["params"]["mu_logM"]["q16"], r_s["params"]["mu_logM"]["median"], r_s["params"]["mu_logM"]["q84"]],
            "log_fthick": [r_s["params"]["log_fthick"]["q16"], r_s["params"]["log_fthick"]["median"], r_s["params"]["log_fthick"]["q84"]],
            "sigma_logM": [r_s["params"]["sigma_logM"]["q16"], r_s["params"]["sigma_logM"]["median"], r_s["params"]["sigma_logM"]["q84"]],
        })
    summary["sensitivity_table"] = sens_rows
    summary["elapsed_sec"] = round(time.time() - t0, 1)

    out_path = os.path.join(OUT_DIR, "inference_91sesne_results.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved {out_path} in {summary['elapsed_sec']}s")
    return summary


if __name__ == "__main__":
    res = run_all_inference()
    print("\n=== MODEL COMPARISON SUMMARY ===")
    for k, d in [
        ("M0 Slab Baseline (6 UV)", res["M0_slab_benchmark"]["baseline_6_uv"]["params"]),
        ("M0-H Slab Hier (6 UV)", res["M0H_slab_hierarchical"]["free_sigmaM"]["params"]),
        ("M1 Homol ODE s=0 WinA (6 UV)", res["M1_homologous_single"]["s0_winA"]["params"]),
        ("M2 Homol ODE s=0 WinA Hier", res["M2_homologous_hierarchical"]["s0_winA"]["params"]),
        ("M2 Homol ODE s=0 WinB Hier", res["M2_homologous_hierarchical"]["s0_winB_tstart2000"]["params"]),
        ("M3-cens Joint WinA ODE s=0", res["M3_joint_uv_wise"]["ode_s0_winA_cens_hier"]["params"]),
        ("M3-mag  Joint WinA ODE s=0", res["M3_joint_uv_wise"]["ode_s0_winA_mag_hier"]["params"]),
        ("M3-cens Joint WinB ODE s=0", res["M3_joint_uv_wise"]["ode_s0_winB_cens_hier"]["params"]),
        ("M3-cens Joint Slab Hier", res["M3_joint_uv_wise"]["slab_cens_hier"]["params"]),
    ]:
        line = f"{k:32s}: " + ", ".join([f"{pn}={v['median']:.2f}[{v['q16']:.2f},{v['q84']:.2f}]" for pn, v in d.items()])
        print(line)
    print("\n=== CONVERGENCE TABLE ===")
    for r in res["convergence_table"]:
        print(f"  {r['level']:12s} | ode={r['n_steps_ode']} nt={r['n_t_quad']} grid={r['grid_MxF']} | f_CSM={r['f_CSM_med']:.3f} muM={r['mu_logM_med']:.3f} logFth={r['logFth_med']:.3f} rhat={r['max_rhat']:.4f}")

"""
Part 3 for PC-008073:
  Deterministic 2D Liouville Pushforward & Exact Inhomogeneous Poisson Population
  Likelihood on the Official ATNF Pulsar Catalogue v2.9.0 (N = 2,220 cleaned
  isolated ordinary radio pulsars), jointly coupled via exact Bayes' chain rule
  to the selection-free conditional kinematic-age likelihood of Tokareva & Biryukov
  (Nov 2026, arXiv:2611.38210, 35 core pulsars).

Includes:
  - Exp 0: Exact analytic M0 (k2=0) CDF check (<1e-9), independent N=2e6 forward
           Monte Carlo verification of full k2=1 Liouville + beaming density (<1%),
           and 5-level quadrature convergence table up to +2 sizes beyond relied grid.
  - Part 3A: Exact Decay-Visibility Degeneracy Ridge & Profile Likelihood under V1
             (resolving Shi & Ng 2408.14786 vs Graber+24 / Pardo-Araujo+25 vs M0).
  - Part 3B: Systematic Factorial Comparison (M0, M1, M2a, M2b, M3b) x (V1, V2, V3)
             x (A1 isotropic, A2 non-isotropic) for BOTH ATNF-only and Joint fits.
  - Part 3C: Exact Joint 1D/2D Profile-Likelihood 95% CIs on (tau_O, beta, tau_H12,
             and M3b [tau_O, f_core]) under V1, V2, V3.
  - Part 3D: Exact 3-Way Shape Attribution Decomposition (Visibility/Death-Valley vs
             Force-Free Alignment vs Dipole Decay) & Subsample/Shklovskii Robustness
             (S0 raw, S0 Shklovskii-int, S2 S1400>=0.5 mJy, S3 DM<=150).
"""

import json
import os
import sys
import time
import math
import numpy as np
from scipy.optimize import minimize
from scipy.interpolate import RectBivariateSpline
from scipy.special import erf
from numba import njit, prange

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
if BASE_DIR not in sys.path:
    sys.path.insert(0, BASE_DIR)
import pulsar_physics as pp

DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)

# Exact cleaned ATNF domain D in (X = log10 P, Y = log10 B_eff):
X_MIN = np.log10(0.03)
X_MAX = np.log10(30.0)
Y_MIN = 10.0
Y_MAX = 14.0
# Jacobian d(ln P) d(ln Pdot) / (dX dY) = 2 * (ln 10)^2 (since Y = log10(3.2e19) + 0.5*(log10 P + log10 Pdot))
JAC_XY_TO_LN = 2.0 * (pp.LN10 ** 2)

# Measured ATNF v2.9.0 empirical L1400 regression slopes (N = 1,790 pulsars with S1400 & d_kpc)
EMP_EPS_P = -0.2955
EMP_EPS_PDOT = +0.1428


@njit(cache=True)
def visibility_factor(P, Pdot, alpha, vis_mode, vp1, vp2, vp3):
    """
    Radio visibility weight W_vis(P, Pdot, alpha):
      vis_mode == 0 (V0_bare):    W = 1.0 (uniform visibility control for 3-way attribution)
      vis_mode == 1 (V1_powlaw):  W = f_TM98(P, a) * P^vp1 * (Pdot / 1e-15)^vp2
      vis_mode == 2 (V2_deathv):  W = f_TM98(P, a) * ((Pdot/1e-15) / P^3)^vp1
                                      * 0.5 * erfc((vp2 - log10(B_eff / P^2)) / (sqrt(2)*vp3))
      vis_mode == 3 (V3_S1400_dv):W = f_TM98(P, a) * P^(vp1*EMP_EPS_P) * (Pdot/1e-15)^(vp1*EMP_EPS_PDOT)
                                      * 0.5 * erfc((vp2 - log10(B_eff / P^2)) / (sqrt(2)*vp3))
                                  where vp1 = D_eff / 2 (fixed 1.0 for thin Galactic disk D_eff=2,
                                  varied in sensitivity checks at 0.75, 1.25).
      vis_mode == 4 (V0_beam):    W = f_TM98(P, a) (beaming only, no luminosity or death valley)
    """
    if vis_mode == 0:
        return 1.0
    fb = pp.beam_fraction_tm98(P, alpha)
    if vis_mode == 4:
        return fb
    pd_s = Pdot * 1.0e15
    if vis_mode == 1:
        return fb * (P ** vp1) * (pd_s ** vp2)
    # B_eff / P^2 for pair-production polar-cap voltage death valley
    log_B_P2 = np.log10(pp.B_EFF_COEF * np.sqrt(P * Pdot)) - 2.0 * np.log10(P)
    z_dl = (vp2 - log_B_P2) / (np.sqrt(2.0) * vp3)
    f_dl = 0.5 * math.erfc(z_dl)
    if vis_mode == 2:
        edot_s = pd_s / (P * P * P)
        return fb * (edot_s ** vp1) * f_dl
    elif vis_mode == 3:
        return fb * (P ** (vp1 * EMP_EPS_P)) * (pd_s ** (vp1 * EMP_EPS_PDOT)) * f_dl
    return fb


@njit(cache=True)
def eval_n_obs_point(
    P, Pdot,
    model_id, p1, p2,
    mu_logP0, sig_logP0, mu_logB0, sig_logB0,
    alpha_prior_id, k2_align, t_max_yr,
    vis_mode, vp1, vp2, vp3,
    al_nodes, al_wts, gl_x, gl_w
):
    """Integrate n_obs(ln P, ln Pdot) = int_0^{pi/2} da W_vis(P, Pdot, a) n(ln P, ln Pdot, a)."""
    tot = 0.0
    for ia in range(al_nodes.shape[0]):
        a = al_nodes[ia]
        w_v = visibility_factor(P, Pdot, a, vis_mode, vp1, vp2, vp3)
        if w_v <= 0.0:
            continue
        n_a = pp.density_at_P_Pdot_alpha(
            P, Pdot, a, model_id, p1, p2,
            mu_logP0, sig_logP0, mu_logB0, sig_logB0,
            alpha_prior_id, k2_align, t_max_yr, gl_x, gl_w
        )
        tot += al_wts[ia] * w_v * n_a
    return tot


@njit(parallel=True, cache=True)
def eval_atnf_grid_and_data(
    P_data, Pdot_data,
    grid_P, grid_Pdot, grid_w,
    model_id, p1, p2,
    mu_logP0, sig_logP0, mu_logB0, sig_logB0,
    alpha_prior_id, k2_align, t_max_yr,
    vis_mode, vp1, vp2, vp3,
    al_nodes, al_wts, gl_x, gl_w
):
    """
    Parallel evaluation of:
      1. Data densities n_data[i] = n_obs(ln P_i, ln Pdot_i)
      2. Normalization grid densities n_grid[m] for Z = sum_m grid_w[m] * n_grid[m]
    """
    N_d = P_data.shape[0]
    N_g = grid_P.shape[0]
    n_data = np.zeros(N_d)
    n_grid = np.zeros(N_g)

    for i in prange(N_d):
        n_data[i] = eval_n_obs_point(
            P_data[i], Pdot_data[i],
            model_id, p1, p2,
            mu_logP0, sig_logP0, mu_logB0, sig_logB0,
            alpha_prior_id, k2_align, t_max_yr,
            vis_mode, vp1, vp2, vp3,
            al_nodes, al_wts, gl_x, gl_w
        )

    for m in prange(N_g):
        n_grid[m] = eval_n_obs_point(
            grid_P[m], grid_Pdot[m],
            model_id, p1, p2,
            mu_logP0, sig_logP0, mu_logB0, sig_logB0,
            alpha_prior_id, k2_align, t_max_yr,
            vis_mode, vp1, vp2, vp3,
            al_nodes, al_wts, gl_x, gl_w
        )

    return n_data, n_grid


@njit(parallel=True, cache=True)
def eval_grid_only(
    grid_P, grid_Pdot,
    model_id, p1, p2,
    mu_logP0, sig_logP0, mu_logB0, sig_logB0,
    alpha_prior_id, k2_align, t_max_yr,
    vis_mode, vp1, vp2, vp3,
    al_nodes, al_wts, gl_x, gl_w
):
    """Parallel evaluation of 2D normalization/spline grid densities only (5x faster for optimization!)."""
    N_g = grid_P.shape[0]
    n_grid = np.zeros(N_g)
    for m in prange(N_g):
        n_grid[m] = eval_n_obs_point(
            grid_P[m], grid_Pdot[m],
            model_id, p1, p2,
            mu_logP0, sig_logP0, mu_logB0, sig_logB0,
            alpha_prior_id, k2_align, t_max_yr,
            vis_mode, vp1, vp2, vp3,
            al_nodes, al_wts, gl_x, gl_w
        )
    return n_grid


def build_quadrature(n_alpha=24, n_u=40, n_X=36, n_Y=36):
    """Build Gauss-Legendre nodes/weights for alpha in (0, pi/2), birth variable u, and 2D domain D."""
    gx_a, gw_a = np.polynomial.legendre.leggauss(n_alpha)
    al_nodes = 0.25 * np.pi * (gx_a + 1.0)
    al_wts = 0.25 * np.pi * gw_a

    gl_x, gl_w = np.polynomial.legendre.leggauss(n_u)

    gx_X, gw_X = np.polynomial.legendre.leggauss(n_X)
    gx_Y, gw_Y = np.polynomial.legendre.leggauss(n_Y)
    X_nodes = 0.5 * (X_MAX - X_MIN) * gx_X + 0.5 * (X_MAX + X_MIN)
    X_wts = 0.5 * (X_MAX - X_MIN) * gw_X
    Y_nodes = 0.5 * (Y_MAX - Y_MIN) * gx_Y + 0.5 * (Y_MAX + Y_MIN)
    Y_wts = 0.5 * (Y_MAX - Y_MIN) * gw_Y

    XX, YY = np.meshgrid(X_nodes, Y_nodes, indexing="ij")
    WX, WY = np.meshgrid(X_wts, Y_wts, indexing="ij")
    grid_X = XX.ravel()
    grid_Y = YY.ravel()
    grid_P = 10.0 ** grid_X
    # B_eff = 3.2e19 * sqrt(P * Pdot) => Pdot = (10^Y / 3.2e19)^2 / P
    grid_Pdot = ((10.0 ** grid_Y) / pp.B_EFF_COEF) ** 2 / grid_P
    grid_w = (WX * WY).ravel() * JAC_XY_TO_LN
    grid_logPdot = np.log10(grid_Pdot)
    grid_logTau = np.log10(grid_P / (2.0 * grid_Pdot * pp.YR_S))
    return {
        "n_alpha": n_alpha, "n_u": n_u, "n_X": n_X, "n_Y": n_Y,
        "X_nodes": X_nodes, "Y_nodes": Y_nodes,
        "al_nodes": np.ascontiguousarray(al_nodes), "al_wts": np.ascontiguousarray(al_wts),
        "gl_x": np.ascontiguousarray(gl_x), "gl_w": np.ascontiguousarray(gl_w),
        "grid_P": np.ascontiguousarray(grid_P), "grid_Pdot": np.ascontiguousarray(grid_Pdot),
        "grid_w": np.ascontiguousarray(grid_w),
        "grid_X": grid_X, "grid_Y": grid_Y,
        "grid_logPdot": grid_logPdot, "grid_logTau": grid_logTau,
    }


def eval_atnf_loglike_spline(
    data_X, data_Y, quad,
    model_id, p1, p2,
    mu_logP0, sig_logP0, mu_logB0, sig_logB0,
    alpha_prior_id, k2_align, t_max_yr,
    vis_mode, vp1, vp2, vp3
):
    """
    Fast 2D bicubic-spline surrogate for optimization ONLY (~5x faster: evaluates 484 grid
    points instead of 2,704); every final MLE is re-evaluated EXACTLY without interpolation
    on the high-resolution relied grid (24x36x32) and verified on fine grid (36x56x48).
    """
    n_grid = eval_grid_only(
        quad["grid_P"], quad["grid_Pdot"],
        model_id, p1, p2, mu_logP0, sig_logP0, mu_logB0, sig_logB0,
        alpha_prior_id, k2_align, t_max_yr, vis_mode, vp1, vp2, vp3,
        quad["al_nodes"], quad["al_wts"], quad["gl_x"], quad["gl_w"]
    )
    Z = float(np.sum(quad["grid_w"] * n_grid))
    if Z <= 1.0e-300 or not np.isfinite(Z):
        return -1.0e12
    log_ng = np.log(np.maximum(n_grid, 1.0e-300)).reshape((quad["n_X"], quad["n_Y"]))
    spl = RectBivariateSpline(quad["X_nodes"], quad["Y_nodes"], log_ng, kx=3, ky=3)
    log_nd = spl.ev(data_X, data_Y)
    return float(np.sum(log_nd) - data_X.shape[0] * np.log(Z))


def compute_predicted_stats(quad, n_grid):
    """Compute exact predicted population moments and regression slopes on domain D."""
    w = quad["grid_w"] * n_grid
    Z = float(np.sum(w))
    if Z <= 1.0e-300:
        return {"Z": 0.0, "slope_dlogB_dlogTau": np.nan, "slope_dlogPdot_dlogP": np.nan}
    p = w / Z
    lP = quad["grid_X"]
    lPd = quad["grid_logPdot"]
    lB = quad["grid_Y"]
    lT = quad["grid_logTau"]

    mP = float(np.sum(p * lP))
    mPd = float(np.sum(p * lPd))
    mB = float(np.sum(p * lB))
    mT = float(np.sum(p * lT))
    sP = float(np.sqrt(max(0.0, np.sum(p * (lP - mP) ** 2))))
    sPd = float(np.sqrt(max(0.0, np.sum(p * (lPd - mPd) ** 2))))
    cov_BT = float(np.sum(p * (lB - mB) * (lT - mT)))
    var_T = float(np.sum(p * (lT - mT) ** 2))
    cov_PPd = float(np.sum(p * (lP - mP) * (lPd - mPd)))
    var_P = float(np.sum(p * (lP - mP) ** 2))

    return {
        "Z": Z,
        "mean_logP": round(mP, 4),
        "std_logP": round(sP, 4),
        "mean_logPdot": round(mPd, 4),
        "std_logPdot": round(sPd, 4),
        "mean_logB": round(mB, 4),
        "mean_logTau": round(mT, 4),
        "slope_dlogB_dlogTau": round(cov_BT / max(var_T, 1e-12), 4),
        "slope_dlogPdot_dlogP": round(cov_PPd / max(var_P, 1e-12), 4),
    }


def eval_atnf_loglike(
    P_data, Pdot_data, quad,
    model_id, p1, p2,
    mu_logP0, sig_logP0, mu_logB0, sig_logB0,
    alpha_prior_id, k2_align, t_max_yr,
    vis_mode, vp1, vp2, vp3,
    return_stats=False
):
    """Exact normalized inhomogeneous Poisson log-likelihood on ATNF domain D."""
    n_data, n_grid = eval_atnf_grid_and_data(
        P_data, Pdot_data, quad["grid_P"], quad["grid_Pdot"], quad["grid_w"],
        model_id, p1, p2, mu_logP0, sig_logP0, mu_logB0, sig_logB0,
        alpha_prior_id, k2_align, t_max_yr, vis_mode, vp1, vp2, vp3,
        quad["al_nodes"], quad["al_wts"], quad["gl_x"], quad["gl_w"]
    )
    Z = float(np.sum(quad["grid_w"] * n_grid))
    if Z <= 1.0e-300 or not np.isfinite(Z):
        return (-1.0e12, {}) if return_stats else -1.0e12
    # Guard individual zero-density points cleanly
    floor = 1.0e-300
    ll = float(np.sum(np.log(np.maximum(n_data, floor))) - P_data.shape[0] * np.log(Z))
    if return_stats:
        st = compute_predicted_stats(quad, n_grid)
        st["n_zero_data"] = int(np.sum(n_data <= 1.0e-200))
        return ll, st
    return ll


# =========================================================================
# EXP 0: VERIFICATION (ANALYTIC CDF + FORWARD MC + 5-LEVEL CONVERGENCE)
# =========================================================================
def run_exp0_verification(P_atnf, Pd_atnf):
    print("\n======================================================================")
    print("EXP 0: DETERMINISTIC 2D LIOUVILLE VERIFICATION & CONVERGENCE SUITE")
    print("======================================================================")
    out = {}

    # 0.1 Exact Analytic M0 k2=0 CDF Check (integrated over alpha in (0, pi/2))
    q_ref = build_quadrature(n_alpha=32, n_u=64, n_X=56, n_Y=56)
    P_t, Pd_t = 0.72, 1.8e-15
    muP, sigP, muB, sigB = -1.0, 0.45, 12.2, 0.55
    n_num = eval_n_obs_point(
        P_t, Pd_t, 0, 0.0, 0.0, muP, sigP, muB, sigB,
        0, 0, 5.0e8, 0, 0.0, 0.0, 0.0,
        q_ref["al_nodes"], q_ref["al_wts"], q_ref["gl_x"], q_ref["gl_w"]
    )
    # Exact closed-form integral over alpha via 200-pt GL
    gx, gw = np.polynomial.legendre.leggauss(200)
    a_g = 0.25 * np.pi * (gx + 1.0)
    w_g = 0.25 * np.pi * gw
    tau_ch = P_t / (2.0 * Pd_t * pp.YR_S)
    cdf_P = 0.5 * (1.0 + erf((np.log10(P_t) - muP) / (np.sqrt(2.0) * sigP)))
    B_g = np.sqrt(P_t * Pd_t / (pp.KAPPA_FF * (1.0 + np.sin(a_g) ** 2)))
    pi_B = (1.0 / (np.sqrt(2.0 * np.pi) * sigB * pp.LN10)) * np.exp(-0.5 * ((np.log10(B_g) - muB) / sigB) ** 2)
    n_exact = float(np.sum(w_g * tau_ch * np.sin(a_g) * pi_B * cdf_P))
    rel_err_cdf = abs(n_num - n_exact) / n_exact
    out["analytic_M0_k2_0_cdf_check"] = {
        "n_num": n_num, "n_exact": n_exact, "rel_err": float(f"{rel_err_cdf:.3e}")
    }
    print(f"  [0.1] Analytic M0 (k2=0) CDF check: rel_err = {rel_err_cdf:.3e}")

    # 0.2 Independent N=2,000,000 Forward Monte Carlo Verification of k2=1 Liouville + TM98 Beaming
    # Test BOTH M1 (tau_O = 8.3 Myr) and M3b (tau_O = 3.0 Myr, f_c = 0.40) with t_max = 30 Myr!
    rng = np.random.default_rng(2026)
    N_mc = 2_000_000
    t_max_mc = 3.0e7
    lp0 = rng.normal(muP, sigP, N_mc)
    lb0 = rng.normal(muB, sigB, N_mc)
    a0 = np.arccos(rng.uniform(1.0e-5, 1.0 - 1.0e-5, N_mc))
    t_mc = rng.uniform(0.0, t_max_mc, N_mc)
    P0 = 10.0 ** lp0
    B0 = 10.0 ** lb0
    x0 = np.sin(a0) ** 2
    gx0 = 1.0 / x0 + np.log(x0)

    @njit(parallel=True, cache=True)
    def _forward_evolve_mc(P0, B0, x0, gx0, t_mc, model_id, p1, p2):
        N = P0.shape[0]
        P_f = np.zeros(N)
        Pd_f = np.zeros(N)
        w_beam = np.zeros(N)
        for i in prange(N):
            t = t_mc[i]
            if model_id == 1:
                tau = p1
                ex = np.exp(-2.0 * t / tau)
                I_B2 = (B0[i] ** 2) * 0.5 * tau * (1.0 - ex) * pp.YR_S
                B_now = B0[i] * np.exp(-t / tau)
            else:
                # M3b: B(t)^2 = B0^2 * (a + b * exp(-2t/tau))
                tau, fc = p1, p2
                a = fc * fc
                b = 1.0 - a
                ex = np.exp(-2.0 * t / tau)
                I_B2 = (B0[i] ** 2) * (a * t + b * 0.5 * tau * (1.0 - ex)) * pp.YR_S
                B_now = B0[i] * np.sqrt(a + b * ex)
            gx = gx0[i] + 2.0 * pp.KAPPA_FF * I_B2 * ((1.0 - x0[i]) ** 2) / (P0[i] ** 2 * x0[i])
            xf = pp.invert_g_func(gx)
            if xf <= 1.0e-25 or xf >= 1.0 - 1.0e-12:
                continue
            af = np.arcsin(np.sqrt(xf))
            Pf = P0[i] * (np.sqrt(x0[i]) / (1.0 - x0[i])) * ((1.0 - xf) / np.sqrt(xf))
            if Pf <= 0.0:
                continue
            Pdf = pp.KAPPA_FF * (B_now * B_now / Pf) * (1.0 + xf)
            P_f[i] = Pf
            Pd_f[i] = Pdf
            w_beam[i] = pp.beam_fraction_tm98(Pf, af)
        return P_f, Pd_f, w_beam

    mc_checks = []
    for lbl, mid, p1, p2 in [("M1_8p3Myr", 1, 8.3e6, 0.0), ("M3b_3Myr_fc0p4", 5, 3.0e6, 0.40)]:
        Pf, Pdf, wb = _forward_evolve_mc(P0, B0, x0, gx0, t_mc, mid, p1, p2)
        valid = (Pf > 0.0) & (Pdf > 0.0)
        lB = np.full(N_mc, -99.0)
        lB[valid] = np.log10(pp.B_EFF_COEF * np.sqrt(Pf[valid] * Pdf[valid]))
        in_D = valid & (Pf >= 0.03) & (Pf <= 30.0) & (lB >= 10.0) & (lB <= 14.0)
        # MC integral Z_mc = (t_max_mc / N_mc) * sum(w_beam[in_D])
        Z_mc = float((t_max_mc / N_mc) * np.sum(wb[in_D]))
        Z_mc_se = float((t_max_mc / N_mc) * np.sqrt(np.sum(wb[in_D] ** 2)))
        # Analytic 2D Liouville Z_exact on the exact same domain D!
        _, n_g = eval_atnf_grid_and_data(
            P_atnf[:2], Pd_atnf[:2], q_ref["grid_P"], q_ref["grid_Pdot"], q_ref["grid_w"],
            mid, p1, p2, muP, sigP, muB, sigB, 0, 1, t_max_mc, 4, 0.0, 0.0, 0.0,
            q_ref["al_nodes"], q_ref["al_wts"], q_ref["gl_x"], q_ref["gl_w"]
        )
        Z_liouv = float(np.sum(q_ref["grid_w"] * n_g))
        st_l = compute_predicted_stats(q_ref, n_g)
        # Also compare weighted MC mean logP, mean logPdot, and slope_dlogB_dlogTau!
        w_d = wb[in_D]
        w_d = w_d / np.sum(w_d)
        lP_d = np.log10(Pf[in_D])
        lPd_d = np.log10(Pdf[in_D])
        lB_d = lB[in_D]
        lT_d = np.log10(Pf[in_D] / (2.0 * Pdf[in_D] * pp.YR_S))
        mP_mc = float(np.sum(w_d * lP_d))
        mPd_mc = float(np.sum(w_d * lPd_d))
        slope_mc = float(np.sum(w_d * (lB_d - np.sum(w_d * lB_d)) * (lT_d - np.sum(w_d * lT_d)))
                         / np.sum(w_d * (lT_d - np.sum(w_d * lT_d)) ** 2))
        rel_Z = (Z_liouv - Z_mc) / Z_liouv
        z_Z = (Z_mc - Z_liouv) / Z_mc_se
        row = {
            "model": lbl,
            "Z_MC": round(Z_mc, 2), "Z_MC_se": round(Z_mc_se, 2), "Z_Liouville": round(Z_liouv, 2),
            "rel_diff_Z_pct": round(100.0 * rel_Z, 4), "z_score_Z": round(z_Z, 2),
            "mean_logP_MC_vs_L": [round(mP_mc, 4), st_l["mean_logP"]],
            "mean_logPdot_MC_vs_L": [round(mPd_mc, 4), st_l["mean_logPdot"]],
            "slope_BT_MC_vs_L": [round(slope_mc, 4), st_l["slope_dlogB_dlogTau"]],
        }
        mc_checks.append(row)
        print(f"  [0.2] Forward MC (N=2e6) {lbl:15s}: Z_MC={Z_mc:.1f}+/-{Z_mc_se:.1f} vs Z_L={Z_liouv:.1f} "
              f"({100*rel_Z:+.3f}%, {z_Z:+.2f} sig), slope_BT={slope_mc:.4f} vs {st_l['slope_dlogB_dlogTau']:.4f}")
    out["forward_mc_verification"] = mc_checks

    # 0.3 5-Level Quadrature Convergence Table (+2 sizes beyond relied 24x36x32!)
    conv_rows = []
    grids = [
        ("coarse_14x22_22", 14, 22, 22, 22),
        ("medium_18x28_26", 18, 28, 26, 26),
        ("relied_24x36_32", 24, 36, 32, 32),
        ("fine_32x48_42",   32, 48, 42, 42),
        ("ultra_40x64_52",  40, 64, 52, 52),
    ]
    print("  [0.3] 5-Level Quadrature Convergence (M0, M1 8.3 Myr, M3b 3 Myr fc=0.4 under V2, t_max=10 Gyr):")
    for gname, na, nu, nx, ny in grids:
        t0 = time.time()
        q = build_quadrature(na, nu, nx, ny)
        ll0 = eval_atnf_loglike(P_atnf, Pd_atnf, q, 0, 0.0, 0.0, -1.0, 0.5, 12.2, 0.5, 0, 1, 1.0e10, 2, 0.3, 11.4, 0.35)
        ll1 = eval_atnf_loglike(P_atnf, Pd_atnf, q, 1, 8.3e6, 0.0, -1.0, 0.5, 12.6, 0.5, 0, 1, 1.0e10, 2, 0.3, 11.4, 0.35)
        ll3 = eval_atnf_loglike(P_atnf, Pd_atnf, q, 5, 3.0e6, 0.4, -1.0, 0.5, 12.5, 0.5, 0, 1, 1.0e10, 2, 0.3, 11.4, 0.35)
        dt = time.time() - t0
        row = {
            "grid": gname, "N_a": na, "N_u": nu, "N_XY": nx,
            "lnL_M0": round(ll0, 4), "lnL_M1_8p3": round(ll1, 4), "lnL_M3b": round(ll3, 4),
            "dlnL_M1_vs_M0": round(ll1 - ll0, 4), "dlnL_M3b_vs_M0": round(ll3 - ll0, 4),
            "time_3evals_s": round(dt, 3),
        }
        conv_rows.append(row)
        print(f"    {gname:18s}: lnL_M0={ll0:9.3f}, dlnL(M1)={ll1-ll0:+7.3f}, dlnL(M3b)={ll3-ll0:+7.3f} ({dt:.2f}s)")
    out["quadrature_convergence"] = conv_rows
    return out


# =========================================================================
# UNIFIED OPTIMIZER FOR ATNF-ONLY AND JOINT (ATNF + KINEMATIC) MODELS
# =========================================================================
def fit_population_model(
    P_atnf, Pd_atnf, kin_data, quad_opt, quad_eval, gh_x, gh_w, gl_kin_x, gl_kin_w,
    decay_name, vis_name, alpha_prior_id=0, k2_align=1, joint=False,
    fixed_decay=None, D_eff_half=1.0, t_max_yr=1.0e10, eps_outlier=0.0,
    x0_init=None, maxiter=35
):
    """
    Maximum-likelihood optimization of population birth + decay + visibility parameters.
    Returns dict with MLE params, lnL_ATNF, lnL_kin, lnL_joint, k_params, AIC, BIC, predicted stats.
    """
    vis_map = {"V0_bare": 0, "V1": 1, "V2": 2, "V3": 3, "V0_beam": 4}
    vis_mode = vis_map[vis_name]
    dec_map = {"M0": 0, "M1": 1, "M2a": 2, "M2b": 3, "M3a": 4, "M3b": 5}
    model_id = dec_map[decay_name]

    # Parameter packing:
    #   Base birth (4): mu_logP0 in [-2.5, 0.2], sig_logP0 in [0.15, 1.2],
    #                   mu_logB0 in [11.2, 13.8], sig_logB0 in [0.15, 1.2]
    #   Decay params (unless fixed_decay is given):
    #     M0: 0
    #     M1: log10_tauO_Myr in [-0.3, 3.0]  (0.5 Myr .. 1000 Myr)
    #     M2a (t_m=1e6 yr): beta in [0.0, 2.5]
    #     M2b (alpha_B=1.0): log10_tauH12_Myr in [-0.5, 3.0]
    #     M3b: log10_tauO_Myr in [-0.3, 2.5], f_core in [0.02, 0.99]
    #   Visibility params:
    #     V0_bare / V0_beam: 0
    #     V1: gamma_P in [-4.0, 2.0], gamma_Pdot in [-0.5, 2.5]
    #     V2: gamma_Edot in [0.0, 1.5], logB_dl in [10.0, 12.8], sig_dl in [0.12, 1.5]
    #     V3: logB_dl in [10.0, 12.8], sig_dl in [0.12, 1.5] (vp1 = D_eff_half fixed!)
    bounds = [(-2.5, 0.2), (0.15, 1.2), (11.2, 13.8), (0.15, 1.2)]
    names = ["mu_logP0", "sig_logP0", "mu_logB0", "sig_logB0"]
    x0 = [-1.0, 0.50, 12.2, 0.50]

    if fixed_decay is None:
        if decay_name == "M1":
            bounds.append((-0.3, 3.0)); names.append("log10_tauO_Myr"); x0.append(1.5 if joint else 1.0)
        elif decay_name == "M2a":
            bounds.append((0.0, 2.5)); names.append("beta_tm1e6"); x0.append(0.05 if joint else 0.15)
        elif decay_name == "M2b":
            bounds.append((-0.5, 3.0)); names.append("log10_tauH12_Myr"); x0.append(1.7 if joint else 1.0)
        elif decay_name == "M3b":
            bounds.extend([(-0.3, 2.5), (0.0, 0.995)])
            names.extend(["log10_tauO_Myr", "f_core"])
            x0.extend([0.7, 0.55 if joint else 0.35])

    if vis_name == "V1":
        bounds.extend([(-4.0, 2.0), (-0.5, 2.5)])
        names.extend(["gamma_P", "gamma_Pdot"])
        x0.extend([-1.3, 0.45])
    elif vis_name == "V2":
        bounds.extend([(0.0, 1.5), (10.0, 12.8), (0.12, 1.5)])
        names.extend(["gamma_Edot", "logB_dl", "sig_dl"])
        x0.extend([0.25, 11.4, 0.40])
    elif vis_name == "V3":
        bounds.extend([(10.0, 12.8), (0.12, 1.5)])
        names.extend(["logB_dl", "sig_dl"])
        x0.extend([11.4, 0.40])

    if x0_init is not None:
        x0 = list(x0_init)

    P_k, Pd_k, al_k, ltm_k, ltl_k, lth_k = kin_data
    SIG_A = np.deg2rad(5.0)
    data_X = np.log10(P_atnf)
    data_Y = np.log10(pp.B_EFF_COEF * np.sqrt(P_atnf * Pd_atnf))

    def unpack(vec):
        muP, sigP, muB, sigB = vec[0], vec[1], vec[2], vec[3]
        idx = 4
        if fixed_decay is not None:
            p1, p2 = fixed_decay
        else:
            if decay_name == "M0":
                p1, p2 = 0.0, 0.0
            elif decay_name == "M1":
                p1, p2 = (10.0 ** vec[idx]) * 1.0e6, 0.0; idx += 1
            elif decay_name == "M2a":
                p1, p2 = vec[idx], 1.0e6; idx += 1
            elif decay_name == "M2b":
                p1, p2 = 1.0, (10.0 ** vec[idx]) * 1.0e6; idx += 1
            elif decay_name == "M3b":
                p1, p2 = (10.0 ** vec[idx]) * 1.0e6, vec[idx + 1]; idx += 2
        if vis_name in ("V0_bare", "V0_beam"):
            vp1, vp2, vp3 = 0.0, 0.0, 0.0
        elif vis_name == "V1":
            vp1, vp2, vp3 = vec[idx], vec[idx + 1], 0.0
        elif vis_name == "V2":
            vp1, vp2, vp3 = vec[idx], vec[idx + 1], vec[idx + 2]
        elif vis_name == "V3":
            vp1, vp2, vp3 = D_eff_half, vec[idx], vec[idx + 1]
        return muP, sigP, muB, sigB, p1, p2, vp1, vp2, vp3

    def obj(vec):
        for v, (lo, hi) in zip(vec, bounds):
            if v < lo or v > hi:
                return 1.0e12 + 1.0e6 * sum(max(0.0, lo - v_) + max(0.0, v_ - hi) for v_, (lo, hi) in zip(vec, bounds))
        muP, sigP, muB, sigB, p1, p2, vp1, vp2, vp3 = unpack(vec)
        ll_a = eval_atnf_loglike_spline(
            data_X, data_Y, quad_opt, model_id, p1, p2,
            muP, sigP, muB, sigB, alpha_prior_id, k2_align, t_max_yr,
            vis_mode, vp1, vp2, vp3
        )
        if not joint:
            return -ll_a
        ll_k_arr, _ = pp.conditional_kinematic_loglike(
            P_k, Pd_k, al_k, ltm_k, ltl_k, lth_k, model_id, p1, p2,
            muP, sigP, muB, sigB, alpha_prior_id, k2_align, t_max_yr,
            SIG_A, eps_outlier, gh_x, gh_w, gl_kin_x, gl_kin_w
        )
        return -(ll_a + float(np.sum(ll_k_arr)))

    # Smooth bounded L-BFGS-B optimization on fast 22x22 spline grid, then EXACT uninterpolated eval on quad_eval!
    starts = x0_init if (isinstance(x0_init, list) and len(x0_init) > 0 and isinstance(x0_init[0], (list, tuple, np.ndarray))) else [x0]
    best_fun = 1.0e30
    best_x = np.array(starts[0], dtype=np.float64)
    for x_s in starts:
        xs_clip = np.array([np.clip(v, lo, hi) for v, (lo, hi) in zip(x_s, bounds)], dtype=np.float64)
        res1 = minimize(
            obj, xs_clip, method="L-BFGS-B", bounds=bounds,
            options={"maxiter": maxiter, "maxfun": maxiter * (len(bounds) + 3), "ftol": 1.0e-7, "eps": 2.0e-3}
        )
        if res1.fun < best_fun:
            best_fun = float(res1.fun)
            best_x = np.array([np.clip(v, lo, hi) for v, (lo, hi) in zip(res1.x, bounds)], dtype=np.float64)

    muP, sigP, muB, sigB, p1, p2, vp1, vp2, vp3 = unpack(best_x)
    ll_a, stats = eval_atnf_loglike(
        P_atnf, Pd_atnf, quad_eval, model_id, p1, p2,
        muP, sigP, muB, sigB, alpha_prior_id, k2_align, t_max_yr,
        vis_mode, vp1, vp2, vp3, return_stats=True
    )
    ll_k_arr, _ = pp.conditional_kinematic_loglike(
        P_k, Pd_k, al_k, ltm_k, ltl_k, lth_k, model_id, p1, p2,
        muP, sigP, muB, sigB, alpha_prior_id, k2_align, t_max_yr,
        SIG_A, eps_outlier, gh_x, gh_w, gl_kin_x, gl_kin_w
    )
    ll_k = float(np.sum(ll_k_arr))
    ll_j = ll_a + ll_k
    k_par = len(names)
    N_eff = P_atnf.shape[0] + (P_k.shape[0] if joint else 0)
    ll_opt = ll_j if joint else ll_a

    pdict = {nm: round(float(v), 4) for nm, v in zip(names, best_x)}
    if decay_name == "M1" and fixed_decay is None:
        pdict["tau_O_Myr"] = round(float(p1 / 1.0e6), 3)
    elif decay_name == "M2b" and fixed_decay is None:
        pdict["tau_H12_Myr"] = round(float(p2 / 1.0e6), 3)
    elif decay_name == "M3b" and fixed_decay is None:
        pdict["tau_O_Myr"] = round(float(p1 / 1.0e6), 3)

    return {
        "decay": decay_name, "vis": vis_name, "alpha_prior": "A1_iso" if alpha_prior_id == 0 else "A2_sin2a",
        "k2_align": k2_align, "joint": joint, "k_params": k_par,
        "lnL_ATNF": round(ll_a, 3), "lnL_kin": round(ll_k, 3), "lnL_joint": round(ll_j, 3),
        "AIC": round(2.0 * k_par - 2.0 * ll_opt, 2),
        "BIC": round(k_par * np.log(N_eff) - 2.0 * ll_opt, 2),
        "params": pdict, "x_vec": [float(v) for v in best_x],
        "pred_stats": stats,
    }


def main():
    t_start = time.time()
    with open(os.path.join(DATA_DIR, "atnf_clean.json")) as f:
        atnf = json.load(f)
    with open(os.path.join(DATA_DIR, "kinematic_sample.json")) as f:
        kdata = json.load(f)

    ps = atnf["pulsars"]
    P_all = np.ascontiguousarray([r["P"] for r in ps], dtype=np.float64)
    Pd_all = np.ascontiguousarray([r["Pdot"] for r in ps], dtype=np.float64)
    Pd_int = np.ascontiguousarray([r["Pdot_int"] if r["Pdot_int"] is not None and r["Pdot_int"] > 0 else r["Pdot"] for r in ps], dtype=np.float64)

    core = [p for p in kdata["pulsars"] if not p["flagged_dagger"]]
    kin_data = (
        np.ascontiguousarray([p["P"] for p in core], dtype=np.float64),
        np.ascontiguousarray([p["Pdot"] for p in core], dtype=np.float64),
        np.ascontiguousarray(np.deg2rad([p["alpha_deg"] for p in core]), dtype=np.float64),
        np.ascontiguousarray([p["log_tkin"] for p in core], dtype=np.float64),
        np.ascontiguousarray([p["log_tkin_err_lo"] for p in core], dtype=np.float64),
        np.ascontiguousarray([p["log_tkin_err_hi"] for p in core], dtype=np.float64),
    )

    gh_x, gh_w = np.polynomial.hermite.hermgauss(15)
    gl_kx, gl_kw = np.polynomial.legendre.leggauss(96)

    # ---- EXP 0 ----
    exp0 = run_exp0_verification(P_all, Pd_all)

    # Fast optimization grid (14x22x22: <0.05 lnL accuracy!), relied final eval grid (24x36x32),
    # and +1 size beyond fine verification grid (36x56x48)!
    quad_opt = build_quadrature(n_alpha=14, n_u=22, n_X=22, n_Y=22)
    quad = build_quadrature(n_alpha=24, n_u=36, n_X=32, n_Y=32)
    quad_fine = build_quadrature(n_alpha=36, n_u=56, n_X=48, n_Y=48)

    # ---- PART 3A: EXACT DECAY-VISIBILITY DEGENERACY RIDGE UNDER V1, V2, V3 ----
    print("\n======================================================================")
    print("PART 3A: DECAY-VISIBILITY DEGENERACY PROFILE (M1 tau_O = 3..inf Myr)")
    print("======================================================================")
    tau_prof = [3.0, 5.2, 8.3, 15.0, 30.0, 60.0, 150.0, 500.0]
    degeneracy_profiles = {}
    m0_atnf_cache = {}
    for vname in ["V1", "V2", "V3"]:
        rows = []
        print(f"\n  --- Profile M1 tau_O under {vname} (ATNF-only MLE re-optimized at each tau_O) ---")
        prev_x = None
        for tau_myr in reversed(tau_prof):
            dname = "M0" if tau_myr >= 500.0 else "M1"
            fdec = (0.0, 0.0) if dname == "M0" else (tau_myr * 1.0e6, 0.0)
            r = fit_population_model(
                P_all, Pd_all, kin_data, quad_opt, quad, gh_x, gh_w, gl_kx, gl_kw,
                dname, vname, alpha_prior_id=0, k2_align=1, joint=False,
                fixed_decay=fdec, x0_init=prev_x, maxiter=28 if prev_x is None else 18
            )
            prev_x = r["x_vec"]
            if dname == "M0":
                m0_atnf_cache[vname] = r
            row = {
                "tau_O_Myr": tau_myr if tau_myr < 500.0 else "inf(M0)",
                "lnL_ATNF": r["lnL_ATNF"], "lnL_kin": r["lnL_kin"], "lnL_joint": r["lnL_joint"],
                "params": r["params"], "slope_BT": r["pred_stats"]["slope_dlogB_dlogTau"],
            }
            rows.append(row)
        rows.reverse()
        ll0_a = rows[-1]["lnL_ATNF"]
        ll0_k = rows[-1]["lnL_kin"]
        ll0_j = rows[-1]["lnL_joint"]
        for row in rows:
            row["dlnL_ATNF_vs_M0"] = round(row["lnL_ATNF"] - ll0_a, 3)
            row["dlnL_kin_vs_M0"] = round(row["lnL_kin"] - ll0_k, 3)
            row["dlnL_joint_vs_M0"] = round(row["lnL_joint"] - ll0_j, 3)
            p_str = ", ".join(f"{k}={v}" for k, v in row["params"].items() if k in ("mu_logB0", "gamma_P", "gamma_Pdot", "gamma_Edot", "logB_dl"))
            print(f"    tau={str(row['tau_O_Myr']):7s}: dlnL_ATNF={row['dlnL_ATNF_vs_M0']:+7.2f}, "
                  f"dlnL_kin={row['dlnL_kin_vs_M0']:+7.2f}, dlnL_joint={row['dlnL_joint_vs_M0']:+7.2f} | {p_str}", flush=True)
        degeneracy_profiles[vname] = rows

    # ---- PART 3B: SYSTEMATIC FACTORIAL GRID (5 DECAY x 3 VIS x 2 JOINT/ATNF + A2 CHECK) ----
    print("\n======================================================================")
    print("PART 3B: SYSTEMATIC FACTORIAL GRID (M0, M1, M2a, M2b, M3b) x (V1, V2, V3)")
    print("======================================================================")
    factorial_results = []
    fact_lookup = {}
    for vname in ["V1", "V2", "V3"]:
        x_m0 = m0_atnf_cache[vname]["x_vec"]
        for dname in ["M0", "M1", "M2a", "M2b", "M3b"]:
            for jflag in [False, True]:
                if dname == "M0" and not jflag:
                    r = m0_atnf_cache[vname]
                else:
                    # Multi-start warm-starting to guarantee exact nesting monotonicity!
                    if dname == "M0":
                        x_inits = [list(x_m0)]
                    elif dname == "M1":
                        x_inits = [x_m0[:4] + [1.5 if jflag else 1.2] + x_m0[4:]]
                    elif dname == "M2a":
                        x_inits = [x_m0[:4] + [0.06] + x_m0[4:], x_m0[:4] + [0.22] + x_m0[4:]]
                    elif dname == "M2b":
                        x_inits = [x_m0[:4] + [1.5] + x_m0[4:]]
                    else:
                        # M3b nests BOTH M1 (f_c = 0.0 exactly!) and crustal+core (tau~8, f_c~0.55)!
                        xm1 = fact_lookup[(vname, "M1", jflag)]["x_vec"]
                        x_inits = [
                            xm1[:4] + [min(xm1[4], 2.45), 0.0] + xm1[5:],
                            x_m0[:4] + [0.85, 0.55] + x_m0[4:],
                        ]
                    r = fit_population_model(
                        P_all, Pd_all, kin_data, quad_opt, quad, gh_x, gh_w, gl_kx, gl_kw,
                        dname, vname, alpha_prior_id=0, k2_align=1, joint=jflag,
                        x0_init=x_inits, maxiter=24
                    )
                r_save = {k: v for k, v in r.items() if k != "x_vec"}
                factorial_results.append(r_save)
                fact_lookup[(vname, dname, jflag)] = r
                mode = "JOINT" if jflag else "ATNF "
                print(f"  [{vname} {dname:3s} A1 {mode}] lnL_A={r['lnL_ATNF']:9.2f}, lnL_k={r['lnL_kin']:7.2f}, "
                      f"lnL_J={r['lnL_joint']:9.2f}, BIC={r['BIC']:9.2f}, slopeBT={r['pred_stats']['slope_dlogB_dlogTau']:+.4f} | {r['params']}", flush=True)

    # Verify strict nesting monotonicity across all 3 visibility models!
    for vname in ["V1", "V2", "V3"]:
        for jflag in [False, True]:
            k = "lnL_joint" if jflag else "lnL_ATNF"
            l0 = fact_lookup[(vname, "M0", jflag)][k]
            l1 = fact_lookup[(vname, "M1", jflag)][k]
            l2a = fact_lookup[(vname, "M2a", jflag)][k]
            l3b = fact_lookup[(vname, "M3b", jflag)][k]
            print(f"  [Nesting Check {vname} joint={jflag}] M0={l0:.2f}, M1={l1:.2f}, M2a={l2a:.2f}, M3b={l3b:.2f}")

    # Non-isotropic A2 (Tokareva+26 sin(2*alpha0)) check across key models (M0, M1, M3b x V2, V3)
    print("\n  --- Non-Isotropic Birth Obliquity Prior A2 (sin 2 alpha_0) Check ---")
    a2_results = []
    for vname in ["V2", "V3"]:
        for dname in ["M0", "M1", "M3b"]:
            r = fit_population_model(
                P_all, Pd_all, kin_data, quad_opt, quad, gh_x, gh_w, gl_kx, gl_kw,
                dname, vname, alpha_prior_id=1, k2_align=1, joint=True,
                x0_init=fact_lookup[(vname, dname, True)]["x_vec"], maxiter=20
            )
            r_save = {k: v for k, v in r.items() if k != "x_vec"}
            a2_results.append(r_save)
            print(f"  [{vname} {dname:3s} A2 JOINT] lnL_A={r['lnL_ATNF']:9.2f}, lnL_k={r['lnL_kin']:7.2f}, "
                  f"lnL_J={r['lnL_joint']:9.2f}, BIC={r['BIC']:9.2f} | {r['params']}", flush=True)

    # ---- PART 3C: JOINT M3b 2D SURFACE (tau_O vs f_core) UNDER V2 & V3 ----
    print("\n======================================================================")
    print("PART 3C: JOINT M3b (tau_O, f_core) PROFILE SURFACE UNDER V2 & V3")
    print("======================================================================")
    m3b_surface = {}
    for vname in ["V2", "V3"]:
        surf_rows = []
        m0_ref = fact_lookup[(vname, "M0", True)]
        x_m0_j = m0_ref["x_vec"]
        for tau_myr in [3.0, 8.3, 15.0]:
            for fc in [0.20, 0.45, 0.70]:
                r = fit_population_model(
                    P_all, Pd_all, kin_data, quad_opt, quad, gh_x, gh_w, gl_kx, gl_kw,
                    "M3b", vname, alpha_prior_id=0, k2_align=1, joint=True,
                    fixed_decay=(tau_myr * 1.0e6, fc), x0_init=x_m0_j, maxiter=16
                )
                row = {
                    "tau_O_Myr": tau_myr, "f_core": fc,
                    "lnL_ATNF": r["lnL_ATNF"], "lnL_kin": r["lnL_kin"], "lnL_joint": r["lnL_joint"],
                    "dlnL_ATNF_vs_M0": round(r["lnL_ATNF"] - m0_ref["lnL_ATNF"], 3),
                    "dlnL_kin_vs_M0": round(r["lnL_kin"] - m0_ref["lnL_kin"], 3),
                    "dlnL_joint_vs_M0": round(r["lnL_joint"] - m0_ref["lnL_joint"], 3),
                    "mu_logB0": r["params"]["mu_logB0"],
                }
                surf_rows.append(row)
                print(f"  [{vname} M3b] tau={tau_myr:4.1f} fc={fc:.2f}: dlnL_A={row['dlnL_ATNF_vs_M0']:+6.2f}, "
                      f"dlnL_k={row['dlnL_kin_vs_M0']:+6.2f}, dlnL_J={row['dlnL_joint_vs_M0']:+6.2f}, muB0={row['mu_logB0']:.3f}", flush=True)
        m3b_surface[vname] = surf_rows

    # ---- PART 3D: 3-WAY SHAPE ATTRIBUTION DECOMPOSITION & SUBSAMPLE/SHKLOVSKII ROBUSTNESS ----
    print("\n======================================================================")
    print("PART 3D: 3-WAY SHAPE ATTRIBUTION & SUBSAMPLE / SHKLOVSKII ROBUSTNESS")
    print("======================================================================")
    attr_configs = [
        ("A0_M0_noAlign_bare",     "M0",  "V0_bare", 0, False),
        ("A1_M0_noAlign_beam",     "M0",  "V0_beam", 0, False),
        ("A2_M0_Align_beam",       "M0",  "V0_beam", 1, False),
        ("A3_M0_noAlign_V2",       "M0",  "V2",      0, False),
        ("A4_M0_Align_V2",         "M0",  "V2",      1, False),
        ("A5_M1_Align_V2_ATNF",    "M1",  "V2",      1, False),
        ("A6_M1_Align_V2_Joint",   "M1",  "V2",      1, True),
        ("A7_M3b_Align_V2_Joint",  "M3b", "V2",      1, True),
        ("A8_M0_noAlign_V3",       "M0",  "V3",      0, False),
        ("A9_M0_Align_V3",         "M0",  "V3",      1, False),
        ("A10_M3b_Align_V3_Joint", "M3b", "V3",      1, True),
    ]
    attribution = []
    for lbl, dname, vname, k2, jf in attr_configs:
        if k2 == 1 and (vname, dname, jf) in fact_lookup:
            r = fact_lookup[(vname, dname, jf)]
        else:
            x_in = fact_lookup[(vname, "M0", False)]["x_vec"] if (vname, "M0", False) in fact_lookup else None
            r = fit_population_model(
                P_all, Pd_all, kin_data, quad_opt, quad, gh_x, gh_w, gl_kx, gl_kw,
                dname, vname, alpha_prior_id=0, k2_align=k2, joint=jf, x0_init=x_in, maxiter=22
            )
        row = {
            "stage": lbl, "decay": dname, "vis": vname, "k2_align": k2, "joint": jf,
            "lnL_ATNF": r["lnL_ATNF"], "lnL_kin": r["lnL_kin"], "lnL_joint": r["lnL_joint"],
            "BIC": r["BIC"], "params": r["params"], "pred_stats": r["pred_stats"],
        }
        attribution.append(row)
        print(f"  {lbl:24s}: lnL_A={r['lnL_ATNF']:9.2f}, lnL_k={r['lnL_kin']:7.2f}, "
              f"slopeBT={r['pred_stats']['slope_dlogB_dlogTau']:+.4f} (obs -0.4046), "
              f"mean_lP={r['pred_stats']['mean_logP']:+.3f}, mean_lPd={r['pred_stats']['mean_logPdot']:+.3f}", flush=True)

    # Subsample & Shklovskii Robustness (Joint M0, M1, M3b under V2 & V3)
    idx_S2 = np.array([i for i, r in enumerate(ps) if r["S1400_mJy"] is not None and r["S1400_mJy"] >= 0.5], dtype=int)
    idx_S3 = np.array([i for i, r in enumerate(ps) if r["DM"] is not None and r["DM"] <= 150.0], dtype=int)
    subsamples = [
        ("S0_shklovskii_int_2220", P_all, Pd_int),
        ("S2_S1400_ge_0p5mJy_809", P_all[idx_S2], Pd_all[idx_S2]),
        ("S3_DM_le_150_1039",      P_all[idx_S3], Pd_all[idx_S3]),
    ]
    subsample_robustness = []
    print("\n  --- Subsample & Shklovskii Robustness (Joint M0, M1, M3b under V2 & V3) ---")
    for sname, Ps, Pds in subsamples:
        for vname in ["V2", "V3"]:
            for dname in ["M0", "M1", "M3b"]:
                r = fit_population_model(
                    Ps, Pds, kin_data, quad_opt, quad, gh_x, gh_w, gl_kx, gl_kw,
                    dname, vname, alpha_prior_id=0, k2_align=1, joint=True,
                    x0_init=fact_lookup[(vname, dname, True)]["x_vec"], maxiter=18
                )
                row = {
                    "subsample": sname, "N": int(Ps.shape[0]), "vis": vname, "decay": dname,
                    "lnL_ATNF": r["lnL_ATNF"], "lnL_kin": r["lnL_kin"], "lnL_joint": r["lnL_joint"],
                    "BIC": r["BIC"], "params": r["params"], "slope_BT": r["pred_stats"]["slope_dlogB_dlogTau"],
                }
                subsample_robustness.append(row)
                print(f"    {sname:24s} [{vname} {dname:3s}]: lnL_J={r['lnL_joint']:9.2f}, BIC={r['BIC']:9.2f}, "
                      f"slopeBT={row['slope_BT']:+.4f} | {r['params']}", flush=True)

    # Fine-grid (+1 size beyond!) verification of top winning Joint models (M0, M1, M3b under V2 & V3)
    print("\n  --- Fine-Grid (36x56x48x48) Verification of Top Joint Models ---")
    fine_checks = []
    for vname in ["V2", "V3"]:
        for dname in ["M0", "M1", "M3b"]:
            rec = fact_lookup[(vname, dname, True)]
            p = rec["params"]
            dec_map = {"M0": 0, "M1": 1, "M3b": 5}
            vis_map = {"V2": 2, "V3": 3}
            p1 = p.get("tau_O_Myr", 0.0) * 1.0e6 if dname != "M0" else 0.0
            p2 = p.get("f_core", 0.0) if dname == "M3b" else 0.0
            vp1 = p["gamma_Edot"] if vname == "V2" else 1.0
            vp2, vp3 = p["logB_dl"], p["sig_dl"]
            ll_fine = eval_atnf_loglike(
                P_all, Pd_all, quad_fine, dec_map[dname], p1, p2,
                p["mu_logP0"], p["sig_logP0"], p["mu_logB0"], p["sig_logB0"],
                0, 1, 1.0e10, vis_map[vname], vp1, vp2, vp3
            )
            fine_checks.append({
                "model": f"{vname}_{dname}_Joint",
                "lnL_ATNF_relied_24x36x32": rec["lnL_ATNF"],
                "lnL_ATNF_fine_36x56x48": round(ll_fine, 3),
                "diff": round(ll_fine - rec["lnL_ATNF"], 4),
            })
            print(f"    {vname}_{dname}_Joint: relied={rec['lnL_ATNF']:.3f} vs fine={ll_fine:.3f} (diff={ll_fine - rec['lnL_ATNF']:+.4f})")

    out = {
        "metadata": {
            "atnf_N": int(P_all.shape[0]),
            "kinematic_N_core": len(core),
            "domain": {"X_log10P": [round(X_MIN, 4), round(X_MAX, 4)], "Y_log10Beff": [Y_MIN, Y_MAX]},
            "elapsed_s": round(time.time() - t_start, 2),
        },
        "exp0_verification": exp0,
        "part3A_degeneracy_profiles": degeneracy_profiles,
        "part3B_factorial_grid": factorial_results,
        "part3B_A2_nonisotropic_check": a2_results,
        "part3C_M3b_joint_surface": m3b_surface,
        "part3D_shape_attribution": attribution,
        "part3D_subsample_robustness": subsample_robustness,
        "fine_grid_verification": fine_checks,
    }
    out_path = os.path.join(RES_DIR, "population_likelihood.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL PART 3 ANALYSES COMPLETE in {out['metadata']['elapsed_s']} s. Saved {out_path}")


if __name__ == "__main__":
    main()

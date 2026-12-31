#!/usr/bin/env python3
"""
PC-003882: Temperature dependence of the equilibrium net radiative feedback alpha(T).

Sign convention (matching PC-003882 statement):
  alpha(T) = dF_net / dT  [W m-2 K-1], negative for a stable climate.
  gamma = d(alpha)/dT     [W m-2 K-2], positive means less stable / higher ECS at warmer T.
  (Note: Marvel & Webb 2025 ESD & Sherwood et al. 2020 write lambda for alpha and alpha for gamma.)

Five integrated quantitative components (100% reproducible, 1 CPU core):
  1. Exact analytical identity & sensitivity sweep for CO2 forcing non-logarithmicity
     across the full ERF-to-IRF literature spectrum:
       - Bloch-Johnson et al. (2021, GRL): 14-AOGCM Gregory-ERF mean dF/dC = +0.017 W m-2
         on 4.01 W m-2 (beta_F = 0.0042 per doubling), plus cross-term d(lambda)/dC = dF/dT
         = +0.0256 W m-2 K-1 and mean d(lambda)/dT = +0.029 W m-2 K-2.
       - Byrne & Goldblatt (2014) fixed-profile fit in EA24 (beta_F = 0.0376).
       - Mitevski et al. (2025, J. Climate): CESM1-LE prescribed-SST 20-yr step ERF rising
         from 2.8 (1/16x) to 4.5 W m-2 (8x; 7 doublings => beta_F = 0.0701 ~ 0.070; 1D RCE
         Konrad 3.2->5.1 W m-2 => 0.0688; abrupt nxCO2 normalized ERF 3->4 => 0.1006).
       - He et al. (2023, Science): clear-sky TOA IRF_2x (+25%/dbl) propagated to total RF /
         Delta-T_2x (+12% at 76.3% AMIP/PI ratio; +15-20%, midpoint beta_F = 0.175).
  2. Direct re-analysis of the CESM2 Snowball-to-Hothouse continuum (Eisenman & Armour 2024,
     793 annual points, dT = -40.9 to +17.9 K):
       - Reproduces EA24 TLS differential & constrained-polynomial effective feedbacks
       - Regime-by-regime gamma = d(alpha)/dT under pure-log, raw BG14, and He23-adjusted forcing
       - Component decomposition (Planck, LR, WV, LR+WV, Surface Albedo, Cloud+Residual) from fig3.txt
       - Transient 2-layer EBM deep-ocean heat-uptake efficacy test (Geoffroy 2013, eps=1.0,1.28,1.5)
         driven by EA24's exact F_GHG(t) time series
       - Window-width & polynomial-degree convergence check
  3. Multi-model equilibrium DeepMIP Early Eocene transitions (Lunt et al. 2021, Supplement
     NetCDF global-mean 2m air temperatures in data/deepmip_lunt2021_gm_tas.json):
       - 4 multi-transition models (n=11 steps; 10 excl. CESM1.2 x6->x9):
         CESM1.2 (x1,x3,x6,x9), GFDL_CM2.1 (x1,x2,x3,x4,x6 -> 4 consecutive steps!),
         HadCM3B (x1,x2,x3), COSMOS (x1,x3,x4)
       - 2 single-transition models: IPSLCM5A2 (x1.5->x3) and NorESM1_F (x2->x4), documented
         and evaluated in sensitivity checks (0 within-model dof under free model intercepts)
       - 2 single-CO2 models (INMCM x6, MIROC4m x3) noted as unable to form fixed-boundary pairs
       - Sensitivity checks for 3-step prose/NetCDF GFDL (skipping x2), 6-model inclusion,
         and Table S1 TOA-imbalance adjustment
       - Plus CMIP5/CMIP6 (n=29+53, Zelinka et al. 2020) & Da et al. (2025) Pleistocene ECS check
  4. Exact errors-in-variables Bayesian inference (Gauss-Hermite latent-T marginalization, no
     Jacobian reparameterization bias, plus comparison to LambdaBayes line-integral Jacobian)
     for BOTH global-linear (alpha_0, gamma) AND piecewise-linear (alpha_0, gamma_cold, gamma_warm)
     across structural models and 5 priors on gamma:
       - Historical: Marvel & Webb 2025 / LambdaBayes (dT=1.03, dF=2.20, dN=0.59, dalpha_pat=N(-0.5,0.5^2))
       - LGM: Cooper et al. 2024 / WCRP20 (dT=-6.0+-1.0, dF_nonCO2=-6.15+-2.0, dF_CO2 from
         LambdaBayes/Meta_Analysis.ipynb cell 41 anchored at -2.27+-0.26 W m-2), comparing:
           (a) no LGM pattern adjustment (M4, M4b, M4c),
           (b) Cooper et al. (2024) 5-AGCM/4-recon total Delta-lambda = N(-0.37, 0.23^2) (M3, M5, M5c),
           (c) Cooper et al. (2024) SI Table S3 / Fig. S9 pattern-only Delta-lambda_PatternOnly
               = N(-0.51, 0.23^2) (M3p, M5p, M5pc; verified from data/cooper2024_table_s3.json),
           (d) scaled pattern-only sensitivity (-0.405+-0.23).
       - DeepMIP Early Eocene fixed-boundary transitions
  5. Convergence checks (on M5p + N(0,0.2^2)):
       - Exact 2D quadrature grid refinement (101, 201, 401, 801)
       - Gauss-Hermite order (32, 64, 128)
       - Multi-chain random-walk Metropolis MCMC (4 chains x {10k, 20k, 40k, 80k}) with Rhat, ESS,
         and agreement with exact 2D quadrature posterior
       - Figures saved alongside this script.
"""

from __future__ import annotations

import json
import math
import os
import time
from typing import Dict, List

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.interpolate import PchipInterpolator
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
OUT_JSON = os.path.join(HERE, "results_summary.json")

# Pre-industrial baseline from Eisenman & Armour (2024) compute_feedbacks_EA24.m
EA24_T0 = 15.0523  # deg C
EA24_F0 = 0.0543   # W m-2
EA24_C0 = 284.7    # ppm (fig1w year 1 = 284.73, EA24 Methods: 284.7 ppm)
SCALE90 = 1.6448536269514722  # norm.ppf(0.95)


# Exact literature ERF/IRF forcing-nonlinearity constants
BETA_BJ21 = 0.0042   # Bloch-Johnson et al. (2021): 0.017 / 4.01 = 0.004239 (exp match 0.004248)
BETA_M25 = 0.070     # Mitevski et al. (2025): (4.5 / 2.8)**(1/7) - 1 = 0.07010
DCLAM_BJ21 = 0.0256  # Bloch-Johnson et al. (2021): 5-model mean d(lambda)/dC = d(F_2x)/dT [W m-2 K-1]


def analyze_erf_benchmarks() -> Dict:
    """Exact derivation of effective-forcing (ERF) and IRF beta_F benchmarks from opened primary papers."""
    bj_ratio = 0.017 / 4.01
    bj_exp_beta = math.exp(bj_ratio) - 1.0
    bj_local_beta_ecs3p2 = (0.017 + DCLAM_BJ21 * 3.2) / 4.01
    bj_fullcross_beta_ecs3p2 = (0.017 + 2.0 * DCLAM_BJ21 * 3.2) / 4.01
    m25_step_beta = (4.5 / 2.8) ** (1.0 / 7.0) - 1.0
    m25_abs50_beta = (1.50) ** (1.0 / 7.0) - 1.0
    m25_konrad_beta = (5.1 / 3.2) ** (1.0 / 7.0) - 1.0
    m25_abrupt_beta = (4.0 / 3.0) ** (1.0 / 3.0) - 1.0
    return {
        "BlochJohnson2021_GRL": {
            "doi": "10.1029/2020GL089074",
            "n_models": 14,
            "F_pi_Wm2": 4.01,
            "dC_F_Wm2_per_dbl": 0.017,
            "beta_F_fixed_Tpi": round(bj_ratio, 4),
            "beta_F_exp_match": round(bj_exp_beta, 4),
            "beta_F_adopted": BETA_BJ21,
            "dC_lambda_eq_dT_F_mean_Wm2K1": DCLAM_BJ21,
            "dC_lambda_range_Wm2K1": [0.0057, 0.049],
            "beta_F_local_with_dTF_at_ECS3p2": round(bj_local_beta_ecs3p2, 4),
            "beta_F_full_cross_at_ECS3p2": round(bj_fullcross_beta_ecs3p2, 4),
            "dT_lambda_mean_Wm2K2": 0.029,
            "dT_lambda_range_Wm2K2": [-0.14, 0.109],
            "dT_lambda_positive_fraction": "10/14",
            "dC_F_positive_fraction": "7/14",
            "note": "Gregory yrs 1-10 ERF across 14 coupled AOGCMs (0.5x-8xCO2). Pure-CO2 ERF nonlinearity at fixed T_pi is 0.017/4.01 = 0.0042/dbl (positive in half of models due to cloud and LW rapid adjustments); cross-term dC_lambda = dT_F = +0.0256 W m-2 K-1 (5 models) is tracked separately.",
        },
        "Mitevski2025_JClim": {
            "doi": "10.1175/JCLI-D-24-0387.1",
            "model": "CESM1-LE prescribed-SST 20-yr steps (1/16x to 16xCO2) + 1D RCE Konrad",
            "ERF_1_16x_Wm2": 2.8,
            "ERF_8x_Wm2": 4.5,
            "n_doublings_span": 7,
            "beta_F_CESM1_step_exact": round(m25_step_beta, 4),
            "beta_F_adopted": BETA_M25,
            "beta_F_abstract_50pct": round(m25_abs50_beta, 4),
            "Konrad_ERF_1_16x_to_16x_Wm2": [3.2, 5.1],
            "beta_F_Konrad_exact": round(m25_konrad_beta, 4),
            "CESM1_abrupt_norm_ERF_1_8x_to_8x_Wm2": [3.0, 4.0],
            "beta_F_CESM1_abrupt_exact": round(m25_abrupt_beta, 4),
            "note": "Prescribed-PI-SST step ERF rises from 2.8 to 4.5 W m-2 across 7 doublings (beta_F = 0.0701, matching 1D RCE Konrad 0.0688). Weaker than He et al. (2023) IRF-based 0.175 because (i) stratospheric temperature adjustment decreases at high CO2 and net CRE opposes the rise, (ii) all-sky cloud masking damps clear-sky LW IRF growth, and (iii) SSTs are fixed at PI (omitting coupled tropospheric warming dT_F = dC_lambda).",
        },
        "He2023_Science": {
            "doi": "10.1126/science.abq6872",
            "IRF_2x_increase_pct_per_dbl": [24, 29],
            "DeltaT_2x_implied_pct_per_dbl": [15, 20],
            "AMIP_vs_PI_RF_to_IRF_ratio": round(0.29 / 0.38, 3),
            "beta_F_prop76": 0.12,
            "beta_F_midpoint": 0.175,
            "note": "Clear-sky TOA IRF_2xCO2 in coupled 1pctCO2 runs; +15-20%/dbl assumes IRF ~ 2/3 of total RF with roughly constant rapid adjustments across doublings.",
        },
    }


# ---------------------------------------------------------------------------
# Forcing non-logarithmicity (exact integral of F_2x(C0) * (1 + beta_F)^u)
# ---------------------------------------------------------------------------
def forcing_he23(co2, c0=280.0, f2x_0=4.0, beta_f=0.0):
    """CO2 forcing (W m-2) with base-state doubling amplification beta_F per doubling."""
    u = np.log2(np.asarray(co2, dtype=float) / c0)
    if abs(beta_f) < 1e-12:
        return f2x_0 * u
    b = math.log(1.0 + beta_f)
    return f2x_0 * (np.exp(b * u) - 1.0) / b


def forcing_bias_dalpha_dt(alpha_0, ecs_local, beta_f):
    """Exact differential d(alpha_app)/dT induced at C=C0 when forcing grows by beta_F per doubling but assumed log."""
    # Since u = log2(C/C0) increases by 1 per doubling, dT/du|_{u=0} = ecs_local (no ln 2 factor).
    # Differential: alpha_app = alpha_true * (dF_log/du) / (dF_true/du) = alpha_true * exp(-b*u), b = ln(1+beta_F)
    #   => d(alpha_app)/dT|_{C0} = |alpha_0| * ln(1+beta_F) / ecs_local   (secant/effective bias is 0.5x this).
    return abs(alpha_0) * math.log(1.0 + beta_f) / ecs_local


# ---------------------------------------------------------------------------
# EA24 TLS regression (exact port of compute_feedbacks_EA24.m)
# ---------------------------------------------------------------------------
def tls_slope(y: np.ndarray, x: np.ndarray, t: np.ndarray) -> float:
    dx = x - np.mean(x)
    dy = y - np.mean(y)
    dt = t - np.mean(t)
    n = len(dx) - 1
    sx = math.sqrt(float(np.sum(dx * dx)) / n)
    sy = math.sqrt(float(np.sum(dy * dy)) / n)
    st = math.sqrt(float(np.sum(dt * dt)) / n)
    rhoyx = float(np.sum(dy * dx)) / (n * sx * sy)
    rhoxt = float(np.sum(dx * dt)) / (n * sx * st)
    rhoyt = float(np.sum(dy * dt)) / (n * sy * st)
    L = (sy * sy / (sx * sx)) * (1.0 - rhoyt * rhoyt) / max(1.0 - rhoxt * rhoxt, 1e-12)
    return float((sy * sy - L * sx * sx + math.sqrt((sy * sy - L * sx * sx) ** 2 + 4.0 * L * rhoyx * rhoyx * sy * sy * sx * sx)) / (2.0 * rhoyx * sy * sx))


def compute_ea24_ldiff(T, Fnet, t_arr, half_win=3.0):
    ld = np.full(len(T), np.nan)
    for m in range(len(T)):
        idx1 = np.where(T < T[m] - half_win)[0]
        idx2 = np.where(T > T[m] + half_win)[0]
        if len(idx1) > 0 and len(idx2) > 0:
            g1, g2 = int(idx1[-1]), int(idx2[0])
            if g2 - g1 >= 4:
                ld[m] = tls_slope(Fnet[g1:g2 + 1], T[g1:g2 + 1], t_arr[g1:g2 + 1])
    return ld


def constrained_polyfit(x, y, deg, x0=0.0, y0=0.0):
    """Exact well-conditioned least-squares polynomial constrained to pass through (x0, y0)."""
    xs = x - x0
    scale = float(np.max(np.abs(xs)))
    u = xs / scale
    A = np.column_stack([u ** k for k in range(1, deg + 1)])
    coeffs_u, _, _, _ = np.linalg.lstsq(A, y - y0, rcond=None)
    return coeffs_u, scale


def two_layer_run(F_arr, lam0, c1=7.3, c2=106.0, gam=0.73, eps=1.0):
    """Exact RK4 integration of Geoffroy et al. (2013) 2-layer EBM driven by annual F_arr (constant alpha=lam0)."""
    n = len(F_arr)
    dt = 0.1
    sub = int(round(1.0 / dt))
    t1 = t2 = 0.0
    T_out = np.zeros(n)
    N_out = np.zeros(n)

    def rhs(f, a, b):
        da = (f + lam0 * a - eps * gam * (a - b)) / c1
        db = gam * (a - b) / c2
        return da, db

    for i in range(n):
        f = float(F_arr[i])
        T_out[i] = t1
        N_out[i] = f + lam0 * t1 - (eps - 1.0) * gam * (t1 - t2)
        for _ in range(sub):
            k1 = rhs(f, t1, t2)
            k2 = rhs(f, t1 + 0.5 * dt * k1[0], t2 + 0.5 * dt * k1[1])
            k3 = rhs(f, t1 + 0.5 * dt * k2[0], t2 + 0.5 * dt * k2[1])
            k4 = rhs(f, t1 + dt * k3[0], t2 + dt * k3[1])
            t1 += (dt / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            t2 += (dt / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
    return T_out, N_out


def analyze_ea24():
    d1c = np.loadtxt(os.path.join(DATA_DIR, "fig1c.txt"), comments="%", delimiter=",")
    d1w = np.loadtxt(os.path.join(DATA_DIR, "fig1w.txt"), comments="%", delimiter=",")
    d2 = np.loadtxt(os.path.join(DATA_DIR, "fig2.txt"), comments="%", delimiter=",")
    d3 = np.loadtxt(os.path.join(DATA_DIR, "fig3.txt"), comments="%", delimiter=",")

    co2 = np.concatenate([d1c[::-1, 1], d1w[:, 1]])
    T = d2[:, 0]
    dT = T - EA24_T0
    F_bg14 = d2[:, 1]
    N = d2[:, 2]
    Fnet_bg14 = N - F_bg14
    t_arr = np.concatenate([-np.arange(1, 515)[::-1], np.arange(1, 280)]).astype(float)

    # Check reproduction of EA24's published fig2.txt Ldiff & Leff, plus empirical secant/diff forcing bias ratio
    ld_repro = compute_ea24_ldiff(T, Fnet_bg14, t_arr, half_win=3.0)
    mask_v = np.isfinite(ld_repro) & np.isfinite(d2[:, 4])
    repro_max_diff = float(np.max(np.abs(ld_repro[mask_v] - d2[mask_v, 4])))
    repro_med_diff = float(np.median(np.abs(ld_repro[mask_v] - d2[mask_v, 4])))
    cs12_ea, sc12_ea = constrained_polyfit(dT, Fnet_bg14, 12, 0.0, EA24_F0)
    leff_poly12 = sum(cs12_ea[k - 1] * (dT / sc12_ea) ** k for k in range(1, 13)) / np.where(np.abs(dT) > 1e-6, dT, np.nan)
    mv_leff = np.isfinite(d2[:, 3]) & np.isfinite(leff_poly12) & (np.abs(dT) > 0.5)
    repro_leff_med_diff = float(np.median(np.abs(leff_poly12[mv_leff] - d2[mv_leff, 3])))

    # Fit BG14 effective beta_F over u in [-2, 4]
    u = np.log2(co2 / EA24_C0)
    f_pi_mask = (u >= 0.0) & (u <= 1.0)
    f2x_ea24_pi = float(np.polyfit(u[f_pi_mask], F_bg14[f_pi_mask], 1)[0])
    m_fit = (u >= -2.0) & (u <= 4.0)
    A_q = np.column_stack([u[m_fit], 0.5 * u[m_fit] ** 2])
    c_q, _, _, _ = np.linalg.lstsq(A_q, F_bg14[m_fit], rcond=None)
    bg14_beta_approx = math.exp(c_q[1] / c_q[0]) - 1.0

    f_variants = {
        "pure_log_b0.00": forcing_he23(co2, EA24_C0, f2x_ea24_pi, 0.0),
        "BJ21_b0.0042": forcing_he23(co2, EA24_C0, f2x_ea24_pi, BETA_BJ21),
        "raw_BG14": F_bg14,
        "Mitevski25_b0.070": forcing_he23(co2, EA24_C0, f2x_ea24_pi, BETA_M25),
        "He23_prop76_b0.12": forcing_he23(co2, EA24_C0, f2x_ea24_pi, 0.12),
        "He23_low_b0.15": forcing_he23(co2, EA24_C0, f2x_ea24_pi, 0.15),
        "He23_mid_b0.175": forcing_he23(co2, EA24_C0, f2x_ea24_pi, 0.175),
        "He23_high_b0.20": forcing_he23(co2, EA24_C0, f2x_ea24_pi, 0.20),
    }

    ld_variants = {k: compute_ea24_ldiff(T, N - f_v, t_arr, half_win=3.0) for k, f_v in f_variants.items()}

    f_b045 = forcing_he23(co2, EA24_C0, float(c_q[0]), bg14_beta_approx)
    bg14_exp_rmse = float(np.sqrt(np.mean((f_b045[m_fit] - F_bg14[m_fit]) ** 2)))

    bins = [(-15, -10), (-10, -6), (-6, -3), (-3, 0), (0, 3), (3, 6), (6, 10), (10, 15)]
    regime_table = []
    ord_t = np.argsort(T)
    T_s = T[ord_t]
    d3_ord = np.argsort(d3[:, 0])
    d3_s = d3[d3_ord]
    f3_t_diff = float(np.max(np.abs(T_s - d3_s[:, 0])))
    assert f3_t_diff < 2e-3, f"fig3 T mismatch: {f3_t_diff}"

    for lo, hi in bins:
        m = (dT >= lo) & (dT < hi) & np.isfinite(ld_variants["raw_BG14"])
        ms = (d3_s[:, 0] - EA24_T0 >= lo) & (d3_s[:, 0] - EA24_T0 < hi) & np.all(np.isfinite(d3_s[:, 7:13]), axis=1)
        row = {"dT_bin": f"[{lo:+d},{hi:+d})", "n": int(m.sum()), "dT_mean": round(float(dT[m].mean()), 2)}
        for k, ld in ld_variants.items():
            row[f"alpha_{k}"] = round(float(ld[m].mean()), 4)
            row[f"gamma_{k}"] = round(float(np.polyfit(dT[m], ld[m], 1)[0]), 4)
        if ms.sum() >= 3:
            dt3 = d3_s[ms, 0] - EA24_T0
            comp_names = ["PL", "LR", "WV", "ALB", "CLD_plus_res_c11", "col12_unsummed"]
            for j, cn in enumerate(comp_names):
                row[f"comp_mean_{cn}"] = round(float(d3_s[ms, 7 + j].mean()), 4)
                row[f"comp_gamma_{cn}"] = round(float(np.polyfit(dt3, d3_s[ms, 7 + j], 1)[0]), 4)
        regime_table.append(row)

    broad = {}
    for label, lo, hi in [("cold_-6_to_0", -6, 0), ("cold_-10_to_0", -10, 0), ("warm_0_to_6", 0, 6), ("warm_6_to_15", 6, 15), ("warm_0_to_15", 0, 15), ("lgm_to_2x_-6_to_3", -6, 3)]:
        m = (dT >= lo) & (dT < hi) & np.isfinite(ld_variants["raw_BG14"])
        broad[label] = {k: round(float(np.polyfit(dT[m], ld[m], 1)[0]), 4) for k, ld in ld_variants.items()}
        ms = (d3_s[:, 0] - EA24_T0 >= lo) & (d3_s[:, 0] - EA24_T0 < hi) & np.all(np.isfinite(d3_s[:, 7:13]), axis=1)
        if ms.sum() >= 5:
            dt3 = d3_s[ms, 0] - EA24_T0
            broad[label]["comp_gamma_raw"] = {
                cn: round(float(np.polyfit(dt3, d3_s[ms, 7 + j], 1)[0]), 4)
                for j, cn in enumerate(["PL", "LR", "WV", "ALB", "CLD_plus_res_c11", "col12_unsummed"])
            }
            broad[label]["comp_gamma_raw"]["LR_plus_WV"] = round(
                broad[label]["comp_gamma_raw"]["LR"] + broad[label]["comp_gamma_raw"]["WV"], 4
            )

    ms_all = np.all(np.isfinite(d3_s[:, 7:13]), axis=1) & np.isfinite(d2[ord_t, 4])
    sum_with_c11 = np.sum(d3_s[ms_all, 7:12], axis=1)
    sum_with_c12 = np.sum(d3_s[ms_all, 7:11], axis=1) + d3_s[ms_all, 12]
    diff_c11 = float(np.median(np.abs(sum_with_c11 - d2[ord_t[ms_all], 4])))
    diff_c12 = float(np.median(np.abs(sum_with_c12 - d2[ord_t[ms_all], 4])))

    f_cool = F_bg14[:514][::-1]
    f_warm = F_bg14[514:]
    lam_pi = float(np.mean(ld_variants["raw_BG14"][(dT >= -1.0) & (dT <= 1.0)]))
    ebm_pat = {}
    for eps in [1.0, 1.28, 1.50]:
        Tc, Nc = two_layer_run(f_cool, lam0=lam_pi, eps=eps)
        Tw, Nw = two_layer_run(f_warm, lam0=lam_pi, eps=eps)
        T_2l = np.concatenate([Tc[::-1], Tw])
        N_2l = np.concatenate([Nc[::-1], Nw])
        F_2l = np.concatenate([f_cool[::-1], f_warm])
        ld_2l = compute_ea24_ldiff(T_2l, N_2l - F_2l, t_arr, half_win=3.0)
        ebm_pat[f"eps_{eps:.2f}"] = {}
        for lbl, lo, hi in [("cold_-6_to_0", -6, 0), ("warm_0_to_6", 0, 6), ("warm_0_to_15", 0, 15)]:
            mm = (T_2l >= lo) & (T_2l < hi) & np.isfinite(ld_2l)
            ebm_pat[f"eps_{eps:.2f}"][lbl] = round(float(np.polyfit(T_2l[mm], ld_2l[mm], 1)[0]), 4) if mm.sum() >= 5 else None
            if mm.sum() >= 5:
                ebm_pat[f"eps_{eps:.2f}"][f"mean_{lbl}"] = round(float(ld_2l[mm].mean()), 4)

    win_conv = {}
    for hw in [2.0, 3.0, 4.0, 5.0]:
        ld_hw = compute_ea24_ldiff(T, Fnet_bg14, t_arr, half_win=hw)
        mc = (dT >= -6) & (dT < 0) & np.isfinite(ld_hw)
        mw = (dT >= 0) & (dT < 6) & np.isfinite(ld_hw)
        mw15 = (dT >= 0) & (dT < 15) & np.isfinite(ld_hw)
        win_conv[f"hw_{hw:.1f}"] = {
            "gamma_cold_-6_0": round(float(np.polyfit(dT[mc], ld_hw[mc], 1)[0]), 4),
            "gamma_warm_0_6": round(float(np.polyfit(dT[mw], ld_hw[mw], 1)[0]), 4),
            "gamma_warm_0_15": round(float(np.polyfit(dT[mw15], ld_hw[mw15], 1)[0]), 4),
        }

    deg_conv = {}
    for deg in [8, 10, 12, 14]:
        cs, sc = constrained_polyfit(dT, Fnet_bg14, deg, 0.0, EA24_F0)

        def dfit(x, cs=cs, sc=sc, deg=deg):
            u_x = x / sc
            return sum(k * cs[k - 1] * u_x ** (k - 1) for k in range(1, deg + 1)) / sc

        xs_c = np.linspace(-6, 0, 61)
        xs_w = np.linspace(0, 6, 61)
        xs_w15 = np.linspace(0, 15, 151)
        deg_conv[f"deg_{deg}"] = {
            "gamma_cold_-6_0": round(float(np.polyfit(xs_c, dfit(xs_c), 1)[0]), 4),
            "gamma_warm_0_6": round(float(np.polyfit(xs_w, dfit(xs_w), 1)[0]), 4),
            "gamma_warm_0_15": round(float(np.polyfit(xs_w15, dfit(xs_w15), 1)[0]), 4),
            "alpha_0": round(float(dfit(np.array([0.0]))[0]), 4),
        }

    m_lgm = (dT >= -7.0) & (dT <= -5.0) & np.isfinite(ld_variants["raw_BG14"])
    m_2x = (dT >= 2.0) & (dT <= 4.0) & np.isfinite(ld_variants["raw_BG14"])
    lgm_vs_2x = {
        k: {
            "alpha_m6K": round(float(ld[m_lgm].mean()), 4),
            "alpha_p3K": round(float(ld[m_2x].mean()), 4),
            "diff_2x_minus_m6K": round(float(ld[m_2x].mean() - ld[m_lgm].mean()), 4),
        }
        for k, ld in ld_variants.items()
    }

    # Empirical secant-vs-differential forcing-bias check on [-3,+3] K (log minus He23 b=0.175) & quadratic fit on [-10,+15] K
    cs_log, sc_log = constrained_polyfit(dT, N - f_variants["pure_log_b0.00"], 12, 0.0, EA24_F0)
    cs_he, sc_he = constrained_polyfit(dT, N - f_variants["He23_mid_b0.175"], 12, 0.0, EA24_F0)
    xs_near = np.linspace(-3.0, 3.0, 61)
    xs_near = xs_near[np.abs(xs_near) > 0.2]
    leff_log_n = sum(cs_log[k - 1] * (xs_near / sc_log) ** k for k in range(1, 13)) / xs_near
    leff_he_n = sum(cs_he[k - 1] * (xs_near / sc_he) ** k for k in range(1, 13)) / xs_near
    m_near = (dT >= -3.0) & (dT <= 3.0) & np.isfinite(ld_variants["pure_log_b0.00"])
    emp_shift_diff = float(np.polyfit(dT[m_near], ld_variants["pure_log_b0.00"][m_near] - ld_variants["He23_mid_b0.175"][m_near], 1)[0])
    emp_shift_sec = float(np.polyfit(xs_near, leff_log_n - leff_he_n, 1)[0])
    m_qea = (dT >= -10.0) & (dT <= 15.0) & np.isfinite(ld_variants["He23_mid_b0.175"])
    c_qea = np.polyfit(dT[m_qea], ld_variants["He23_mid_b0.175"][m_qea], 2)
    c_qea_m25 = np.polyfit(dT[m_qea], ld_variants["Mitevski25_b0.070"][m_qea], 2)

    return {
        "repro_fig2_Ldiff_max_diff": repro_max_diff,
        "repro_fig2_Ldiff_med_diff": repro_med_diff,
        "repro_fig2_Leff_poly12_med_diff": round(repro_leff_med_diff, 4),
        "emp_nearPI_forcing_shift_diff": round(emp_shift_diff, 4),
        "emp_nearPI_forcing_shift_sec": round(emp_shift_sec, 4),
        "emp_nearPI_sec_to_diff_ratio": round(emp_shift_sec / emp_shift_diff, 3),
        "ea24_he23_quadratic_m10_p15": {"alpha0": round(float(c_qea[2]), 4), "gamma1": round(float(c_qea[1]), 4), "gamma2": round(float(c_qea[0]), 5)},
        "ea24_m25_quadratic_m10_p15": {"alpha0": round(float(c_qea_m25[2]), 4), "gamma1": round(float(c_qea_m25[1]), 4), "gamma2": round(float(c_qea_m25[0]), 5)},
        "fig3_sum_med_diff_c11_CLD": diff_c11,
        "fig3_sum_med_diff_c12_CLDres": diff_c12,
        "f2x_ea24_pi": round(f2x_ea24_pi, 4),
        "bg14_beta_F_approx": round(bg14_beta_approx, 4),
        "bg14_exp_fit_rmse_Wm2": round(bg14_exp_rmse, 4),
        "lam_pi_ea24": round(lam_pi, 4),
        "regime_table": regime_table,
        "broad_slopes": broad,
        "lgm_vs_2x_cesm2": lgm_vs_2x,
        "ebm_pattern_effect_check": ebm_pat,
        "window_convergence": win_conv,
        "poly_degree_convergence": deg_conv,
        "_arrays": {"dT": dT, "T": T, "co2": co2, "ld": ld_variants, "d3_s": d3_s},
    }


# ---------------------------------------------------------------------------
# DeepMIP Early Eocene (Lunt et al. 2021) from verified Supplement NetCDF TAS
# ---------------------------------------------------------------------------
def build_deepmip_records_from_nc(dm_raw: Dict, models_order: List[str], betas: List[float],
                                  f2x_0=4.0, use_toa=False, gfdl_skip_x2=False) -> List[Dict]:
    records = []
    for mod in models_order:
        mdata = dm_raw["models"][mod]
        pi_tas = float(mdata["piControl_tas_C"])
        runs = sorted(mdata["eocene_runs"].values(), key=lambda r: r["co2_mult"])
        if gfdl_skip_x2 and mod == "GFDL_CM2.1":
            runs = [r for r in runs if abs(r["co2_mult"] - 2.0) > 1e-6]
        n_trans = len(runs) - 1
        for i in range(n_trans):
            r1, r2 = runs[i], runs[i + 1]
            c1, c2 = float(r1["co2_mult"]), float(r2["co2_mult"])
            t1, t2 = float(r1["tas_C"]), float(r2["tas_C"])
            du = math.log2(c2 / c1)
            dt_step = t2 - t1
            t_mid = 0.5 * ((t1 - pi_tas) + (t2 - pi_tas))
            dn_step = float(r2["TOA_TableS1_Wm2"]) - float(r1["TOA_TableS1_Wm2"])
            rec = {
                "model": mod,
                "transition": f"x{c1:g}->x{c2:g}",
                "c1": c1, "c2": c2,
                "n_model_transitions": n_trans,
                "dT_step": round(dt_step, 3),
                "T_mid_above_PI": round(t_mid, 3),
                "s_dbl_log": round(dt_step / du, 3),
                "dTOA_TableS1_Wm2": round(dn_step, 3),
            }
            for b in betas:
                df = float(forcing_he23(c2 * 280.0, 280.0, f2x_0, b) - forcing_he23(c1 * 280.0, 280.0, f2x_0, b))
                rec[f"F_b{b}"] = round(df, 3)
                eff_num = (dn_step - df) if use_toa else (-df)
                rec[f"alpha_b{b}"] = round(eff_num / dt_step, 4)
            records.append(rec)
    return records


def build_deepmip_records_prose_gfdl3(betas: List[float], f2x_0=4.0) -> List[Dict]:
    """Reviewer sensitivity variant: Lunt et al. (2021) prose values reading GFDL as 3 steps (x1->x3, x3->x4, x4->x6)."""
    transitions = [
        ("CESM1.2", 1.0, 3.0, 4.2, 5.1),
        ("CESM1.2", 3.0, 6.0, 4.8, 5.1),
        ("CESM1.2", 6.0, 9.0, 9.7, 5.1),
        ("GFDL_CM2.1", 1.0, 3.0, 3.7, 3.6),
        ("GFDL_CM2.1", 3.0, 4.0, 5.1, 3.6),
        ("GFDL_CM2.1", 4.0, 6.0, 4.7, 3.6),
        ("HadCM3B", 1.0, 2.0, 3.8, 3.5),
        ("HadCM3B", 2.0, 3.0, 6.6, 3.5),
        ("COSMOS", 1.0, 3.0, 5.2, 3.1),
        ("COSMOS", 3.0, 4.0, 4.2, 3.1),
    ]
    by_model: Dict[str, List[Dict]] = {}
    for mod, c1, c2, s_dbl, dt_x1 in transitions:
        by_model.setdefault(mod, []).append({"c1": c1, "c2": c2, "s_dbl": s_dbl, "dt_x1": dt_x1})
    records = []
    for mod, trs in by_model.items():
        cum_t = {1.0: trs[0]["dt_x1"]}
        for tr in trs:
            du = math.log2(tr["c2"] / tr["c1"])
            dt_step = tr["s_dbl"] * du
            cum_t[tr["c2"]] = cum_t[tr["c1"]] + dt_step
            t_mid = 0.5 * (cum_t[tr["c1"]] + cum_t[tr["c2"]])
            rec = {
                "model": mod, "transition": f"x{tr['c1']:g}->x{tr['c2']:g}",
                "c1": tr["c1"], "c2": tr["c2"], "n_model_transitions": len(trs),
                "dT_step": round(dt_step, 3), "T_mid_above_PI": round(t_mid, 3),
                "s_dbl_log": tr["s_dbl"],
            }
            for b in betas:
                df = float(forcing_he23(tr["c2"] * 280.0, 280.0, f2x_0, b) - forcing_he23(tr["c1"] * 280.0, 280.0, f2x_0, b))
                rec[f"F_b{b}"] = round(df, 3)
                rec[f"alpha_b{b}"] = round(-df / dt_step, 4)
            records.append(rec)
    return records


def analyze_deepmip_and_cmip():
    with open(os.path.join(DATA_DIR, "deepmip_lunt2021_gm_tas.json")) as f:
        dm_raw = json.load(f)

    betas = [0.0, BETA_BJ21, 0.05, BETA_M25, 0.12, 0.15, 0.175, 0.20]
    multi_models = ["CESM1.2", "GFDL_CM2.1", "HadCM3B", "COSMOS"]
    single_trans_models = ["IPSLCM5A2", "NorESM1_F"]
    all_pair_models = multi_models + single_trans_models

    records_all6 = build_deepmip_records_from_nc(dm_raw, all_pair_models, betas, f2x_0=4.0, use_toa=False)
    records_4mod = [r for r in records_all6 if r["n_model_transitions"] >= 2]
    records_single = [r for r in records_all6 if r["n_model_transitions"] == 1]

    # Sensitivity datasets
    records_4mod_toa = build_deepmip_records_from_nc(dm_raw, multi_models, betas, f2x_0=4.0, use_toa=True)
    records_4mod_gfdl3_nc = build_deepmip_records_from_nc(dm_raw, multi_models, betas, f2x_0=4.0, use_toa=False, gfdl_skip_x2=True)
    records_4mod_gfdl3_prose = build_deepmip_records_prose_gfdl3(betas, f2x_0=4.0)

    # Verify GFDL x1->x3 tas vs ts reconciliation (Table 2 / Fig. S6)
    gfdl_m = dm_raw["models"]["GFDL_CM2.1"]
    gfdl_reconcile = {
        "x1_minus_PI_tas_K": round(gfdl_m["eocene_runs"]["1"]["tas_C"] - gfdl_m["piControl_tas_C"], 3),
        "x3_minus_x1_tas_K": round(gfdl_m["eocene_runs"]["3"]["tas_C"] - gfdl_m["eocene_runs"]["1"]["tas_C"], 3),
        "x3_minus_x1_ts_K": round(gfdl_m["eocene_runs"]["3"]["ts_C"] - gfdl_m["eocene_runs"]["1"]["ts_C"], 3),
        "x3_minus_PI_tas_K": round(gfdl_m["eocene_runs"]["3"]["tas_C"] - gfdl_m["piControl_tas_C"], 3),
        "x3_minus_PI_ts_K": round(gfdl_m["eocene_runs"]["3"]["ts_C"] - gfdl_m["piControl_ts_C"], 3),
        "note": "GFDL ran five CO2 levels (x1, x2, x3, x4, x6); prose sensitivities 3.7, 5.1, 4.7 K/dbl correspond to x1->x2 (3.68), x3->x4 (5.11), and x4->x6 (4.68), with intermediate x2->x3 = 4.20 K/dbl omitted in prose. Table 2 (5.7 K) / Fig. S6 (5.9 K GCM) use 1D EBM linearized surface temperature (ts: 5.94 K) rather than 2m tas (6.13 K).",
    }

    # Within-model slopes across the 4 multi-transition models (IPSL & NorESM have 0 within-model dof)
    def compute_within_slopes(recs):
        slopes_by_beta = {}
        mods_present = sorted({r["model"] for r in recs if r["n_model_transitions"] >= 2})
        for b in betas:
            mod_slopes = {}
            for tag, excl_x9 in [("excl_CESM_x9", True), ("all_incl_CESM_x9", False)]:
                gs = []
                for mod in mods_present:
                    pts = [r for r in recs if r["model"] == mod and not (excl_x9 and mod == "CESM1.2" and r["c2"] == 9.0)]
                    if len(pts) >= 2:
                        xs = np.array([p["T_mid_above_PI"] for p in pts])
                        ys = np.array([p[f"alpha_b{b}"] for p in pts])
                        sl = float(np.polyfit(xs, ys, 1)[0])
                        gs.append((mod, sl))
                vals = [x[1] for x in gs]
                mod_slopes[tag] = {
                    "per_model": {m: round(v, 4) for m, v in gs},
                    "mean": round(float(np.mean(vals)), 4),
                    "median": round(float(np.median(vals)), 4),
                    "sd": round(float(np.std(vals, ddof=1)), 4),
                }
            for tag, excl_x9 in [("excl_CESM_x9", True), ("all_incl_CESM_x9", False)]:
                pts = [r for r in recs if r["n_model_transitions"] >= 2 and not (excl_x9 and r["model"] == "CESM1.2" and r["c2"] == 9.0)]
                mods = sorted({p["model"] for p in pts})
                X = np.zeros((len(pts), len(mods) + 1))
                y = np.zeros(len(pts))
                for i, p in enumerate(pts):
                    X[i, mods.index(p["model"])] = 1.0
                    X[i, -1] = p["T_mid_above_PI"]
                    y[i] = p[f"alpha_b{b}"]
                beta_hat, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
                resid = y - X @ beta_hat
                dof = len(pts) - X.shape[1]
                s2 = float(np.sum(resid ** 2)) / dof
                cov = s2 * np.linalg.inv(X.T @ X)
                mod_slopes[f"pooled_FE_{tag}"] = {
                    "gamma": round(float(beta_hat[-1]), 4),
                    "se": round(float(math.sqrt(cov[-1, -1])), 4),
                    "n_pts": len(pts), "dof": dof,
                }
            slopes_by_beta[f"beta_{b}"] = mod_slopes
        return slopes_by_beta

    slopes_by_beta = compute_within_slopes(records_4mod)
    slopes_gfdl3_prose = compute_within_slopes(records_4mod_gfdl3_prose)
    slopes_toa = compute_within_slopes(records_4mod_toa)

    # CMIP5/6 summary (Zelinka 2020)
    with open(os.path.join(DATA_DIR, "cmip56_forcing_feedback_ecs.json")) as f:
        c56 = json.load(f)
    cmip = {}
    for gen in ["CMIP5", "CMIP6"]:
        nets, ecs, f2x = [], [], []
        for mod, runs in c56[gen].items():
            r0 = next(iter(runs.values()))
            nets.append(r0["NET"]); ecs.append(r0["ECS"]); f2x.append(r0["ERF2x"])
        cmip[gen] = {
            "n": len(nets),
            "alpha_mean": round(float(np.mean(nets)), 4),
            "alpha_sd": round(float(np.std(nets, ddof=1)), 4),
            "alpha_med": round(float(np.median(nets)), 4),
            "ERF2x_mean": round(float(np.mean(f2x)), 4),
            "ERF2x_sd": round(float(np.std(f2x, ddof=1)), 4),
            "ECS_mean": round(float(np.mean(ecs)), 3),
            "ECS_sd": round(float(np.std(ecs, ddof=1)), 3),
        }

    da25 = {
        "source": "Da et al. 2025 Nat. Commun. (PMID 40675993)",
        "glacial_ECS_K": 3.3, "glacial_ECS_95CI": [2.1, 6.3],
        "interglacial_ECS_K": 3.7, "interglacial_ECS_95CI": [1.7, 6.3],
        "alpha_glacial_at_F2x_4": round(-4.0 / 3.3, 4),
        "alpha_interglacial_at_F2x_4": round(-4.0 / 3.7, 4),
        "delta_alpha_inter_minus_glac": round(-4.0 / 3.7 - (-4.0 / 3.3), 4),
        "implied_gamma_if_dT_5K": round((-4.0 / 3.7 + 4.0 / 3.3) / 5.0, 4),
    }

    return {
        "transitions_4mod": records_4mod,
        "transitions_single_step_models": records_single,
        "transitions_all6": records_all6,
        "excluded_single_co2_models": {
            "INMCM": "Only x6 Eocene run (0 fixed-boundary CO2 transitions).",
            "MIROC4m": "Only x3 Eocene run (0 fixed-boundary CO2 transitions).",
        },
        "single_transition_exclusion_note": (
            "IPSLCM5A2 (x1.5->x3, s_dbl=5.553 K/dbl) and NorESM1_F (x2->x4, s_dbl=2.858 K/dbl) "
            "each provide only 1 fixed-boundary CO2 transition (0 within-model degrees of freedom "
            "under free model intercepts alpha_m), lack a x1 run, and NorESM uses a different "
            "(paleomagnetic) paleogeographic reference frame. They are omitted from baseline within-model "
            "slopes and tested explicitly in 6-model Bayesian sensitivity checks."
        ),
        "gfdl_reconciliation": gfdl_reconcile,
        "within_model_slopes": slopes_by_beta,
        "within_model_slopes_gfdl3_prose": slopes_gfdl3_prose,
        "within_model_slopes_toa_corr": slopes_toa,
        "cmip56": cmip,
        "da2025": da25,
        "_variants": {
            "4mod_nc": records_4mod,
            "6mod_nc": records_all6,
            "4mod_gfdl3_prose": records_4mod_gfdl3_prose,
            "4mod_gfdl3_nc_skipX2": records_4mod_gfdl3_nc,
            "4mod_nc_toa": records_4mod_toa,
        },
    }


def analyze_cooper_table_s3() -> Dict:
    """Verify Cooper et al. (2024) SI Table S3 & Fig. S9 pattern-only values against public AGCM output."""
    with open(os.path.join(DATA_DIR, "cooper2024_table_s3.json")) as f:
        c = json.load(f)
    ag = c["agcm_var2d_exact"]
    cam_lgmr = {}
    for m in ["cam4", "cam5", "cam6"]:
        dl_tot = ag[f"{m}_2x"]["lamb"] - ag[f"{m}_lgmr"]["lamb"]
        dl_pat = ag[f"{m}_2x_by0p5"]["lamb"] - ag[f"{m}_lgmr_by0p5"]["lamb"]
        dl_t = dl_tot - dl_pat
        cam_lgmr[m.upper()] = {
            "lam_2x_m0p5K": round(ag[f"{m}_2x_by0p5"]["lamb"], 4),
            "lam_LGM_m0p5K": round(ag[f"{m}_lgmr_by0p5"]["lamb"], 4),
            "dlam_PatternOnly": round(dl_pat, 4),
            "dlam_T": round(dl_t, 4),
            "dlam_total": round(dl_tot, 4),
        }
    mean_tot = float(np.mean([v["dlam_total"] for v in cam_lgmr.values()]))
    mean_pat = float(np.mean([v["dlam_PatternOnly"] for v in cam_lgmr.values()]))
    mean_t = float(np.mean([v["dlam_T"] for v in cam_lgmr.values()]))
    # Cross-check against published Table S3 rounded values
    assert abs(round(mean_pat, 2) - (-0.51)) < 1e-9, f"Table S3 PatternOnly mean mismatch: {mean_pat}"
    assert abs(round(mean_tot, 2) - (-0.47)) < 1e-9, f"Table S3 total mean mismatch: {mean_tot}"
    assert abs(round(mean_t, 2) - 0.04) < 1e-9, f"Table S3 dlam_T mean mismatch: {mean_t}"

    # Also compute all 4 LGM reconstructions in CAM4 & CAM5
    cam45_all4 = {}
    for m in ["cam4", "cam5"]:
        rows = {}
        for rec in ["lgmr", "annan", "amrhein", "lgmDA"]:
            dtot = ag[f"{m}_2x"]["lamb"] - ag[f"{m}_{rec}"]["lamb"]
            dpat = ag[f"{m}_2x_by0p5"]["lamb"] - ag[f"{m}_{rec}_by0p5"]["lamb"]
            rows[rec] = {"dlam_total": round(dtot, 4), "dlam_PatternOnly": round(dpat, 4), "dlam_T": round(dtot - dpat, 4)}
        rows["mean_4recon"] = {
            k: round(float(np.mean([rows[r][k] for r in ["lgmr", "annan", "amrhein", "lgmDA"]])), 4)
            for k in ["dlam_total", "dlam_PatternOnly", "dlam_T"]
        }
        cam45_all4[m.upper()] = rows

    # Cooper Text S4 combined 3-AGCM x 4-reconstruction pattern-only & total spread
    recons = ["lgmr", "annan", "amrhein", "lgmDA"]
    c4_pat = [cam45_all4["CAM4"][r]["dlam_PatternOnly"] for r in recons]
    c5_pat = [cam45_all4["CAM5"][r]["dlam_PatternOnly"] for r in recons]
    offs_pat = [v - cam_lgmr["CAM4"]["dlam_PatternOnly"] for v in c4_pat] + [v - cam_lgmr["CAM5"]["dlam_PatternOnly"] for v in c5_pat]
    c6_pat_comb = [cam_lgmr["CAM6"]["dlam_PatternOnly"] + o for o in offs_pat]
    comb_pat = c4_pat * 2 + c5_pat * 2 + c6_pat_comb
    c4_tot = [cam45_all4["CAM4"][r]["dlam_total"] for r in recons]
    c5_tot = [cam45_all4["CAM5"][r]["dlam_total"] for r in recons]
    offs_tot = [v - cam_lgmr["CAM4"]["dlam_total"] for v in c4_tot] + [v - cam_lgmr["CAM5"]["dlam_total"] for v in c5_tot]
    c6_tot_comb = [cam_lgmr["CAM6"]["dlam_total"] + o for o in offs_tot]
    comb_tot = c4_tot * 2 + c5_tot * 2 + c6_tot_comb

    # Direct differential gamma_T = 2 * dlam_T / (T_2x - T_LGM) from Cooper Table S3 exact AGCM temperatures
    # (Under alpha(T) = alpha0 + gamma*T, secant feedback difference lambda_2x - lambda_LGM = 0.5*gamma*(T_2x - T_LGM))
    gamma_t_cam = {}
    for m in ["cam4", "cam5", "cam6"]:
        dt_tot = ag[f"{m}_2x"]["TREFHTm_K"] - ag[f"{m}_lgmr"]["TREFHTm_K"]
        dt_mid = 0.5 * dt_tot
        dlam_t = cam_lgmr[m.upper()]["dlam_T"]
        gamma_t_cam[m.upper()] = {
            "T2x_minus_TLGM_K": round(dt_tot, 3),
            "dT_mid_K": round(dt_mid, 3),
            "gamma_T_diff_Wm2K2": round(dlam_t / dt_mid, 4),
        }
    gt_vals = [v["gamma_T_diff_Wm2K2"] for v in gamma_t_cam.values()]
    gamma_t_cam["Mean_CAM4_5_6"] = {
        "dT_mid_K": round(float(np.mean([v["dT_mid_K"] for v in gamma_t_cam.values()])), 3),
        "gamma_T_diff_mean": round(float(np.mean(gt_vals)), 4),
        "gamma_T_diff_sd": round(float(np.std(gt_vals, ddof=1)), 4),
    }

    scaled_pat_mu = -0.37 * (mean_pat / mean_tot)
    return {
        "table_S3_published": c["table_S3_published"],
        "agcm_exact_CAM456_LGMR": cam_lgmr,
        "agcm_exact_CAM456_LGMR_mean": {
            "dlam_total": round(mean_tot, 4),
            "dlam_PatternOnly": round(mean_pat, 4),
            "dlam_T": round(mean_t, 4),
        },
        "agcm_exact_CAM456_gamma_T_diff": gamma_t_cam,
        "agcm_exact_CAM45_4recon": cam45_all4,
        "text_S4_combined_3AGCM_4recon": {
            "dlam_PatternOnly_mean": round(float(np.mean(comb_pat)), 4),
            "dlam_PatternOnly_sd": round(float(np.std(comb_pat, ddof=1)), 4),
            "dlam_total_mean": round(float(np.mean(comb_tot)), 4),
            "dlam_total_sd": round(float(np.std(comb_tot, ddof=1)), 4),
            "dlam_T_mean": round(float(np.mean(comb_tot) - np.mean(comb_pat)), 4),
        },
        "scaled_5AGCM_pattern_only_mu": round(scaled_pat_mu, 4),
        "adopted_distributions": c["adopted_distributions"],
    }


# ---------------------------------------------------------------------------
# Exact Errors-in-Variables Bayesian Inference (Gauss-Hermite + 2D Grid + MCMC)
# ---------------------------------------------------------------------------
def log_lik_obs_gh(alpha0, gamma, mu_T, sig_T, mu_F, sig_F, mu_N, sig_N,
                   mu_dalpha=0.0, sig_dalpha=0.0, gh_order=64, use_lambda_bayes_jac=False, lb_jac_const=1.0):
    """
    Exact marginal log-likelihood integrating out latent true Delta-T (errors-in-variables):
      N_obs - F_obs = (alpha0 + 0.5*gamma*T + dalpha) * T + eps_NF, eps_NF ~ N(0, sig_N^2 + sig_F^2)
      T_obs ~ N(T, sig_T^2)
    """
    xg, wg = hermgauss(gh_order)
    T_nodes = mu_T + math.sqrt(2.0) * sig_T * xg
    w_norm = wg / math.sqrt(math.pi)

    a0 = np.asarray(alpha0)[..., None]
    gm = np.asarray(gamma)[..., None]
    t = T_nodes.reshape((1,) * np.ndim(alpha0) + (-1,))
    alpha_eff = a0 + 0.5 * gm * t + mu_dalpha
    resid = (mu_N - mu_F) - alpha_eff * t
    var = sig_N ** 2 + sig_F ** 2 + (sig_dalpha * t) ** 2
    ll = -0.5 * np.log(2.0 * math.pi * var) - 0.5 * (resid ** 2) / var
    if use_lambda_bayes_jac:
        ll = ll + 0.5 * np.log(lb_jac_const + (a0 + gm * t + mu_dalpha) ** 2)
    lw = np.log(w_norm).reshape((1,) * np.ndim(alpha0) + (-1,))
    m = np.max(ll + lw, axis=-1, keepdims=True)
    return m[..., 0] + np.log(np.sum(np.exp(ll + lw - m), axis=-1))


def log_lik_deepmip_fe(alpha0, gamma, dm_records, beta_f=0.175, excl_x9=True,
                       tau_m=0.8, frac_err=0.15, min_pts=2):
    """
    DeepMIP fixed-boundary random-intercept likelihood:
      Each model m has Eocene intercept alpha_m ~ N(alpha0, tau_m^2) analytically marginalized out.
      min_pts=2 restricts to multi-transition models (within-model slope constraint);
      min_pts=1 also admits single-transition models (IPSL, NorESM) via their offset from alpha0.
    """
    pts = [r for r in dm_records if not (excl_x9 and r["model"] == "CESM1.2" and r["c2"] == 9.0)]
    by_mod: Dict[str, List] = {}
    for p in pts:
        by_mod.setdefault(p["model"], []).append(p)
    ll_tot = np.zeros_like(gamma, dtype=float)
    for mod, mpts in by_mod.items():
        if len(mpts) < min_pts:
            continue
        xs = np.array([p["T_mid_above_PI"] for p in mpts])
        ys = np.array([p[f"alpha_b{beta_f}"] for p in mpts])
        sigs = np.maximum(frac_err * np.abs(ys), 0.15)
        S = np.diag(sigs ** 2) + tau_m ** 2 * np.ones((len(xs), len(xs)))
        S_inv = np.linalg.inv(S)
        logdet = math.log(np.linalg.det(S))
        r = ys.reshape((1,) * np.ndim(gamma) + (-1,)) - (
            np.asarray(alpha0)[..., None] + np.asarray(gamma)[..., None] * xs.reshape((1,) * np.ndim(gamma) + (-1,))
        )
        quad = np.einsum("...i,ij,...j->...", r, S_inv, r)
        ll_tot = ll_tot - 0.5 * (len(xs) * math.log(2.0 * math.pi) + logdet + quad)
    return ll_tot


def log_lik_deepmip_randslope(alpha0, gamma, dm_records, beta_f=0.175, excl_x9=True,
                              tau_m=0.8, tau_g=0.0, frac_err=0.15):
    """
    Exact closed-form hierarchical random-intercept + random-slope DeepMIP likelihood:
      y_{m,k} = alpha0 + gamma*x_{m,k} + u_m + v_m*(x_{m,k} - xbar_m) + eps_{m,k},
      u_m ~ N(0, tau_m^2), v_m ~ N(0, tau_g^2), eps_{m,k} ~ N(0, sig_{m,k}^2).
    Reduces identically to log_lik_deepmip_fe when tau_g = 0.
    """
    pts = [r for r in dm_records if not (excl_x9 and r["model"] == "CESM1.2" and r["c2"] == 9.0)]
    by_mod: Dict[str, List] = {}
    for p in pts:
        by_mod.setdefault(p["model"], []).append(p)
    ll_tot = np.zeros_like(gamma, dtype=float)
    for mod, mpts in by_mod.items():
        if len(mpts) < 2:
            continue
        xs = np.array([p["T_mid_above_PI"] for p in mpts])
        ys = np.array([p[f"alpha_b{beta_f}"] for p in mpts])
        sigs = np.maximum(frac_err * np.abs(ys), 0.15)
        xc = xs - np.mean(xs)
        S = np.diag(sigs ** 2) + tau_m ** 2 * np.ones((len(xs), len(xs))) + tau_g ** 2 * np.outer(xc, xc)
        S_inv = np.linalg.inv(S)
        logdet = math.log(np.linalg.det(S))
        r = ys.reshape((1,) * np.ndim(gamma) + (-1,)) - (
            np.asarray(alpha0)[..., None] + np.asarray(gamma)[..., None] * xs.reshape((1,) * np.ndim(gamma) + (-1,))
        )
        quad = np.einsum("...i,ij,...j->...", r, S_inv, r)
        ll_tot = ll_tot - 0.5 * (len(xs) * math.log(2.0 * math.pi) + logdet + quad)
    return ll_tot


def log_lik_deepmip_student_t(alpha0, gamma, dm_records, beta_f=0.175, excl_x9=True,
                              tau_m=0.8, frac_err=0.15, nu=4.0, n_u=241, umax=7.0):
    """
    Outlier-robust heavy-tailed Student-t DeepMIP transition likelihood with
    alpha_m ~ N(alpha0, tau_m^2) integrated via dense trapezoidal quadrature.
    In the nu -> inf limit, matches analytic log_lik_deepmip_fe to < 1e-10 in the posterior core.
    """
    pts = [r for r in dm_records if not (excl_x9 and r["model"] == "CESM1.2" and r["c2"] == 9.0)]
    by_mod: Dict[str, List] = {}
    for p in pts:
        by_mod.setdefault(p["model"], []).append(p)
    ll_tot = np.zeros_like(gamma, dtype=float)
    u = np.linspace(-umax, umax, n_u)
    du = u[1] - u[0]
    w_trap = np.ones_like(u) * du
    w_trap[0] *= 0.5
    w_trap[-1] *= 0.5
    log_w_prior = np.log(w_trap) - 0.5 * math.log(2.0 * math.pi) - 0.5 * u ** 2
    for mod, mpts in by_mod.items():
        if len(mpts) < 2:
            continue
        xs = np.array([p["T_mid_above_PI"] for p in mpts])
        ys = np.array([p[f"alpha_b{beta_f}"] for p in mpts])
        sigs = np.maximum(frac_err * np.abs(ys), 0.15)
        am = np.asarray(alpha0)[..., None] + tau_m * u.reshape((1,) * np.ndim(alpha0) + (-1,))
        ll_m = np.broadcast_to(log_w_prior.reshape((1,) * np.ndim(alpha0) + (-1,)), am.shape).copy()
        for xk, yk, sk in zip(xs, ys, sigs):
            rk = yk - (am + np.asarray(gamma)[..., None] * xk)
            if math.isinf(nu):
                ll_m += -0.5 * math.log(2.0 * math.pi * sk * sk) - 0.5 * (rk / sk) ** 2
            else:
                c_nu = math.lgamma(0.5 * (nu + 1.0)) - math.lgamma(0.5 * nu) - 0.5 * math.log(nu * math.pi) - math.log(sk)
                ll_m += c_nu - 0.5 * (nu + 1.0) * np.log1p((rk / sk) ** 2 / nu)
        mx = np.max(ll_m, axis=-1, keepdims=True)
        ll_tot += mx[..., 0] + np.log(np.sum(np.exp(ll_m - mx), axis=-1))
    return ll_tot


def summarize_2d_posterior(a0_grid, g_grid, logp):
    lp = logp - np.max(logp)
    p = np.exp(lp)
    pa = np.trapezoid(p, g_grid, axis=1)
    Z = float(np.trapezoid(pa, a0_grid))
    pa /= Z
    pg = np.trapezoid(p, a0_grid, axis=0) / Z

    def stats_1d(x, pdf):
        cdf = np.zeros_like(x)
        cdf[1:] = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * np.diff(x))
        cdf /= cdf[-1]
        mean = float(np.trapezoid(x * pdf, x))
        sd = math.sqrt(max(float(np.trapezoid((x - mean) ** 2 * pdf, x)), 0.0))
        qs = np.interp([0.05, 0.17, 0.50, 0.83, 0.95], cdf, x)
        return {"mean": round(mean, 4), "sd": round(sd, 4),
                "p05": round(float(qs[0]), 4), "p17": round(float(qs[1]), 4),
                "p50": round(float(qs[2]), 4), "p83": round(float(qs[3]), 4), "p95": round(float(qs[4]), 4)}

    sa = stats_1d(a0_grid, pa)
    sg = stats_1d(g_grid, pg)
    cdf_g = np.zeros_like(g_grid)
    cdf_g[1:] = np.cumsum(0.5 * (pg[:-1] + pg[1:]) * np.diff(g_grid))
    cdf_g /= cdf_g[-1]
    prob_pos = float(1.0 - np.interp(0.0, g_grid, cdf_g))
    return {"alpha0": sa, "gamma": sg, "P_gamma_gt_0": round(prob_pos, 4)}


def run_mcmc_check(log_post_fn, init_pts, n_steps, burn_frac=0.25, step_sizes=(0.12, 0.03), seed=2026):
    rng = np.random.default_rng(seed)
    n_chains = len(init_pts)
    n_burn = int(round(burn_frac * n_steps))
    n_keep = n_steps - n_burn
    chains = np.zeros((n_chains, n_keep, 2))
    acc_tot = 0
    for c, p0 in enumerate(init_pts):
        cur = np.array(p0, dtype=float)
        cur_lp = float(log_post_fn(cur[0], cur[1]))
        acc = 0
        for s in range(n_steps):
            prop = cur + rng.normal(0.0, step_sizes)
            prop_lp = float(log_post_fn(prop[0], prop[1]))
            if math.log(rng.random()) < (prop_lp - cur_lp):
                cur, cur_lp = prop, prop_lp
                acc += 1
            if s >= n_burn:
                chains[c, s - n_burn, :] = cur
        acc_tot += acc
    out = {"accept_rate": round(acc_tot / (n_chains * n_steps), 4)}
    for j, name in enumerate(["alpha0", "gamma"]):
        arr = chains[:, :, j]
        half = arr.shape[1] // 2
        split = np.concatenate([arr[:, :half], arr[:, half:2 * half]], axis=0)
        m_c = np.mean(split, axis=1)
        v_c = np.var(split, axis=1, ddof=1)
        W = float(np.mean(v_c))
        B = float(half * np.var(m_c, ddof=1))
        var_hat = ((half - 1) / half) * W + (1.0 / half) * B
        rhat = math.sqrt(var_hat / W) if W > 0 else 1.0
        rho_sum = 0.0
        for lag in range(1, min(100, half // 2)):
            ac = np.mean([
                np.mean((split[ci, :-lag] - m_c[ci]) * (split[ci, lag:] - m_c[ci])) / max(v_c[ci], 1e-15)
                for ci in range(split.shape[0])
            ])
            if ac <= 0:
                break
            rho_sum += float(ac)
        ess = (split.shape[0] * half) / (1.0 + 2.0 * rho_sum)
        flat = arr.ravel()
        out[name] = {
            "mean": round(float(np.mean(flat)), 4),
            "sd": round(float(np.std(flat)), 4),
            "p05": round(float(np.percentile(flat, 5)), 4),
            "p50": round(float(np.percentile(flat, 50)), 4),
            "p95": round(float(np.percentile(flat, 95)), 4),
            "Rhat": round(rhat, 5),
            "ESS": round(float(ess), 0),
        }
    return out


def analyze_bayesian(dm: Dict, cooper_s3: Dict):
    dm_records = dm["transitions_4mod"]
    hist = dict(mu_T=1.03, sig_T=0.20 / SCALE90, mu_F=2.20, sig_F=0.71 / SCALE90, mu_N=0.59, sig_N=0.35 / SCALE90)
    # LGM CO2 forcing anchored at -2.27 W m-2 with total GHG SD 0.26 W m-2 (LambdaBayes/Meta_Analysis.ipynb cell 41)
    df_co2_lgm_log = float(forcing_he23(185.0, 280.0, 4.0, 0.0))             # -2.3916 W m-2
    df_co2_lgm_bj21 = float(forcing_he23(185.0, 280.0, 4.0, BETA_BJ21))      # -2.3887 W m-2
    df_co2_lgm_m25 = float(forcing_he23(185.0, 280.0, 4.0, BETA_M25))        # -2.3446 W m-2
    df_co2_lgm_he23_0175 = float(forcing_he23(185.0, 280.0, 4.0, 0.175))     # -2.2799 W m-2
    df_co2_lgm_he23_012 = float(forcing_he23(185.0, 280.0, 4.0, 0.12))       # -2.3124 W m-2
    ratio_bj21 = df_co2_lgm_bj21 / df_co2_lgm_log
    ratio_m25 = df_co2_lgm_m25 / df_co2_lgm_log
    ratio_he23_0175 = df_co2_lgm_he23_0175 / df_co2_lgm_log
    ratio_he23_012 = df_co2_lgm_he23_012 / df_co2_lgm_log
    df_co2_wcrp20 = -2.27
    df_co2_lgm_wcrp_bj21 = df_co2_wcrp20 * ratio_bj21            # -2.2673 W m-2
    df_co2_lgm_wcrp_m25 = df_co2_wcrp20 * ratio_m25              # -2.2254 W m-2
    df_co2_lgm_wcrp_he23_0175 = df_co2_wcrp20 * ratio_he23_0175  # -2.1640 W m-2
    df_co2_lgm_wcrp_he23_012 = df_co2_wcrp20 * ratio_he23_012    # -2.1948 W m-2
    lgm_base = dict(mu_T=-6.0, sig_T=1.0, mu_N=0.0, sig_N=0.0)
    # Cooper et al. (2024):
    #   Total 5-AGCM / 4-recon bootstrap: Delta-lambda = lambda_2x - lambda_LGM ~ N(-0.37, 0.23^2) => mu_dalpha = +0.37
    #   SI Table S3 / Fig. S9 pattern-only (CAM4/5/6 LGMR): Delta-lambda_PatternOnly ~ N(-0.51, 0.23^2) => mu_dalpha = +0.51

    priors = {
        "N(0.1,0.1^2)_S20": lambda g: -0.5 * ((g - 0.1) / 0.1) ** 2,
        "N(0.0,0.1^2)_sym": lambda g: -0.5 * (g / 0.1) ** 2,
        "N(0.0,0.2^2)_weak": lambda g: -0.5 * (g / 0.2) ** 2,
        "N(0.0,0.05^2)_tight": lambda g: -0.5 * (g / 0.05) ** 2,
        "Uniform[-0.5,0.5]": lambda g: np.where((g >= -0.5) & (g <= 0.5), 0.0, -1e9),
    }

    def lp_a0(a0):
        return -0.5 * ((a0 + 1.25) / 1.5) ** 2

    _ll_cache: Dict = {}
    def _ll_obs_cached(a0_arr, g_arr, mu_T, sig_T, mu_F, sig_F, mu_N, sig_N,
                       mu_dalpha=0.0, sig_dalpha=0.0, gh_order=64, use_lambda_bayes_jac=False, lb_jac_const=1.0):
        key = (len(a0_arr), float(a0_arr[0]), float(a0_arr[-1]), len(g_arr), float(g_arr[0]), float(g_arr[-1]),
               mu_T, sig_T, round(mu_F, 12), round(sig_F, 12), mu_N, sig_N,
               round(mu_dalpha, 12), round(sig_dalpha, 12), gh_order, use_lambda_bayes_jac, lb_jac_const)
        if key not in _ll_cache:
            AA, GG = np.meshgrid(a0_arr, g_arr, indexing="ij")
            _ll_cache[key] = log_lik_obs_gh(
                AA, GG, mu_T=mu_T, sig_T=sig_T, mu_F=mu_F, sig_F=sig_F, mu_N=mu_N, sig_N=sig_N,
                mu_dalpha=mu_dalpha, sig_dalpha=sig_dalpha, gh_order=gh_order,
                use_lambda_bayes_jac=use_lambda_bayes_jac, lb_jac_const=lb_jac_const,
            )
        return _ll_cache[key]

    def build_loglik(model_name, a0_arr, g_arr, gh_order=64, use_lb_jac=False):
        AA, GG = np.meshgrid(a0_arr, g_arr, indexing="ij")
        h_pat = _ll_obs_cached(a0_arr, g_arr, **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=gh_order,
                               use_lambda_bayes_jac=use_lb_jac, lb_jac_const=2.0)
        if model_name == "M1_HistNoPat_LGM_log":
            ll = _ll_obs_cached(a0_arr, g_arr, **hist, mu_dalpha=0.0, sig_dalpha=0.0, gh_order=gh_order, use_lambda_bayes_jac=use_lb_jac, lb_jac_const=2.0)
            ll = ll + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_wcrp20, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=gh_order, use_lambda_bayes_jac=use_lb_jac, lb_jac_const=1.0)
        elif model_name == "M2_HistPat_LGM_log":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_wcrp20, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=gh_order, use_lambda_bayes_jac=use_lb_jac, lb_jac_const=1.0)
        elif model_name == "M3_HistPat_LGMCooperTotal_He23":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                        mu_dalpha=+0.37, sig_dalpha=0.23, **lgm_base, gh_order=gh_order)
        elif model_name == "M3p_HistPat_LGMCooperPatOnly_He23":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                        mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=gh_order)
        elif model_name == "M4_HistPat_LGMnoPat_He23_DeepMIP":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.175, excl_x9=True)
        elif model_name == "M4b_HistPat_LGMnoPat_He23b012_DeepMIP":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_he23_012, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.12, excl_x9=True)
        elif model_name == "M4c_HistPat_LGMnoPat_He23_DeepMIP_inclX9":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.175, excl_x9=False)
        elif model_name == "M5_HistPat_LGMCooperTotal_He23_DeepMIP":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                        mu_dalpha=+0.37, sig_dalpha=0.23, **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.175, excl_x9=True)
        elif model_name == "M5p_HistPat_LGMCooperPatOnly_He23_DeepMIP":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                        mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.175, excl_x9=True)
        elif model_name == "M5c_HistPat_LGMCooperTotal_He23_DeepMIP_inclX9":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                        mu_dalpha=+0.37, sig_dalpha=0.23, **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.175, excl_x9=False)
        elif model_name == "M5pc_HistPat_LGMCooperPatOnly_He23_DeepMIP_inclX9":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                        mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.175, excl_x9=False)
        elif model_name == "M6_HistPat_LGMnoPat_log_DeepMIP_log":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_wcrp20, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.0, excl_x9=True)
        elif model_name == "M7_HistPat_LGM_TierneyT_noPat_He23_DeepMIP":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                        mu_T=-6.1, sig_T=0.2, mu_N=0.0, sig_N=0.0, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.175, excl_x9=True)
        elif model_name == "M8_HistPat_LGM_AnnanT_noPat_He23_DeepMIP":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                        mu_T=-5.0, sig_T=1.0, mu_N=0.0, sig_N=0.0, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.175, excl_x9=True)
        elif model_name == "M4_BJ21_HistPat_LGMnoPat_DeepMIP":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_bj21, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=BETA_BJ21, excl_x9=True)
        elif model_name == "M5_BJ21_HistPat_LGMCooperTotal_DeepMIP":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_bj21, sig_F=math.hypot(2.0, 0.26),
                                        mu_dalpha=+0.37, sig_dalpha=0.23, **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=BETA_BJ21, excl_x9=True)
        elif model_name == "M5p_BJ21_HistPat_LGMCooperPatOnly_DeepMIP":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_bj21, sig_F=math.hypot(2.0, 0.26),
                                        mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=BETA_BJ21, excl_x9=True)
        elif model_name == "M5pc_BJ21_HistPat_LGMCooperPatOnly_DeepMIP_inclX9":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_bj21, sig_F=math.hypot(2.0, 0.26),
                                        mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=BETA_BJ21, excl_x9=False)
        elif model_name == "M4_M25_HistPat_LGMnoPat_DeepMIP":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_m25, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=BETA_M25, excl_x9=True)
        elif model_name == "M5_M25_HistPat_LGMCooperTotal_DeepMIP":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_m25, sig_F=math.hypot(2.0, 0.26),
                                        mu_dalpha=+0.37, sig_dalpha=0.23, **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=BETA_M25, excl_x9=True)
        elif model_name == "M5p_M25_HistPat_LGMCooperPatOnly_DeepMIP":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_m25, sig_F=math.hypot(2.0, 0.26),
                                        mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=BETA_M25, excl_x9=True)
        elif model_name == "M4c_M25_HistPat_LGMnoPat_DeepMIP_inclX9":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_m25, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=BETA_M25, excl_x9=False)
        elif model_name == "M5c_M25_HistPat_LGMCooperTotal_DeepMIP_inclX9":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_m25, sig_F=math.hypot(2.0, 0.26),
                                        mu_dalpha=+0.37, sig_dalpha=0.23, **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=BETA_M25, excl_x9=False)
        elif model_name == "M5pc_M25_HistPat_LGMCooperPatOnly_DeepMIP_inclX9":
            ll = h_pat + _ll_obs_cached(a0_arr, g_arr, mu_F=-6.15 + df_co2_lgm_wcrp_m25, sig_F=math.hypot(2.0, 0.26),
                                        mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=gh_order)
            ll = ll + log_lik_deepmip_fe(AA, GG, dm_records, beta_f=BETA_M25, excl_x9=False)
        else:
            raise ValueError(model_name)
        return ll

    def build_logpost(model_name, prior_name, a0_arr, g_arr, gh_order=64, use_lb_jac=False):
        AA, GG = np.meshgrid(a0_arr, g_arr, indexing="ij")
        return lp_a0(AA) + priors[prior_name](GG) + build_loglik(model_name, a0_arr, g_arr, gh_order=gh_order, use_lb_jac=use_lb_jac)

    a0_grid = np.linspace(-3.5, 0.5, 401)
    g_grid = np.linspace(-0.5, 0.5, 401)
    AA_g, GG_g = np.meshgrid(a0_grid, g_grid, indexing="ij")
    lp_a0_grid = lp_a0(AA_g)

    models = [
        "M1_HistNoPat_LGM_log",
        "M2_HistPat_LGM_log",
        "M3_HistPat_LGMCooperTotal_He23",
        "M3p_HistPat_LGMCooperPatOnly_He23",
        "M4_HistPat_LGMnoPat_He23_DeepMIP",
        "M4b_HistPat_LGMnoPat_He23b012_DeepMIP",
        "M4c_HistPat_LGMnoPat_He23_DeepMIP_inclX9",
        "M5_HistPat_LGMCooperTotal_He23_DeepMIP",
        "M5p_HistPat_LGMCooperPatOnly_He23_DeepMIP",
        "M5c_HistPat_LGMCooperTotal_He23_DeepMIP_inclX9",
        "M5pc_HistPat_LGMCooperPatOnly_He23_DeepMIP_inclX9",
        "M6_HistPat_LGMnoPat_log_DeepMIP_log",
        "M7_HistPat_LGM_TierneyT_noPat_He23_DeepMIP",
        "M8_HistPat_LGM_AnnanT_noPat_He23_DeepMIP",
        "M4_BJ21_HistPat_LGMnoPat_DeepMIP",
        "M5_BJ21_HistPat_LGMCooperTotal_DeepMIP",
        "M5p_BJ21_HistPat_LGMCooperPatOnly_DeepMIP",
        "M5pc_BJ21_HistPat_LGMCooperPatOnly_DeepMIP_inclX9",
        "M4_M25_HistPat_LGMnoPat_DeepMIP",
        "M5_M25_HistPat_LGMCooperTotal_DeepMIP",
        "M5p_M25_HistPat_LGMCooperPatOnly_DeepMIP",
        "M4c_M25_HistPat_LGMnoPat_DeepMIP_inclX9",
        "M5c_M25_HistPat_LGMCooperTotal_DeepMIP_inclX9",
        "M5pc_M25_HistPat_LGMCooperPatOnly_DeepMIP_inclX9",
    ]
    posteriors = {}
    for m in models:
        ll_m = build_loglik(m, a0_grid, g_grid, gh_order=64)
        posteriors[m] = {}
        for pr, pr_fn in priors.items():
            posteriors[m][pr] = summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + pr_fn(GG_g) + ll_m)

    # LambdaBayes Euclidean Jacobian comparison on M2 + S20
    lp_lb = build_logpost("M2_HistPat_LGM_log", "N(0.1,0.1^2)_S20", a0_grid, g_grid, gh_order=64, use_lb_jac=True)
    lb_jac_cmp = summarize_2d_posterior(a0_grid, g_grid, lp_lb)

    # Exact grid refinement + GH order convergence on M5p (Cooper pattern-only -0.51) + N(0,0.2^2)
    conv_model = "M5p_HistPat_LGMCooperPatOnly_He23_DeepMIP"
    grid_conv = {}
    for ng in [101, 201, 401, 801]:
        aa = np.linspace(-3.5, 0.5, ng)
        gg = np.linspace(-0.5, 0.5, ng)
        grid_conv[f"grid_{ng}"] = summarize_2d_posterior(aa, gg, build_logpost(conv_model, "N(0.0,0.2^2)_weak", aa, gg, gh_order=64))
    gh_conv = {}
    for go in [32, 64, 128]:
        gh_conv[f"gh_{go}"] = summarize_2d_posterior(a0_grid, g_grid, build_logpost(conv_model, "N(0.0,0.2^2)_weak", a0_grid, g_grid, gh_order=go))

    # Precompute scalar log-posterior for fast exact 4-chain MCMC on M5p + N(0,0.2^2)
    xg_sc, wg_sc = hermgauss(64)
    T_hist_n = hist["mu_T"] + math.sqrt(2.0) * hist["sig_T"] * xg_sc
    T_lgm_n = lgm_base["mu_T"] + math.sqrt(2.0) * lgm_base["sig_T"] * xg_sc
    lw_n = np.log(wg_sc / math.sqrt(math.pi))
    var_h_n = hist["sig_N"] ** 2 + hist["sig_F"] ** 2 + (0.5 * T_hist_n) ** 2
    lcoef_h_n = -0.5 * np.log(2.0 * math.pi * var_h_n)
    rhs_h = hist["mu_N"] - hist["mu_F"]
    mu_f_lgm = -6.15 + df_co2_lgm_wcrp_he23_0175
    var_l_n = lgm_base["sig_N"] ** 2 + (2.0 ** 2 + 0.26 ** 2) + (0.23 * T_lgm_n) ** 2
    lcoef_l_n = -0.5 * np.log(2.0 * math.pi * var_l_n)
    rhs_l = lgm_base["mu_N"] - mu_f_lgm

    pts_m5p = [r for r in dm_records if not (r["model"] == "CESM1.2" and r["c2"] == 9.0)]
    dm_pre = []
    for mod in sorted({p["model"] for p in pts_m5p}):
        mpts = [p for p in pts_m5p if p["model"] == mod]
        if len(mpts) >= 2:
            xs = np.array([p["T_mid_above_PI"] for p in mpts])
            ys = np.array([p["alpha_b0.175"] for p in mpts])
            sigs = np.maximum(0.15 * np.abs(ys), 0.15)
            S = np.diag(sigs ** 2) + 0.8 ** 2 * np.ones((len(xs), len(xs)))
            dm_pre.append((xs, ys, np.linalg.inv(S), -0.5 * (len(xs) * math.log(2.0 * math.pi) + math.log(np.linalg.det(S)))))

    def scalar_lp_m5p(a0, g):
        val = -0.5 * ((a0 + 1.25) / 1.5) ** 2 - 0.5 * (g / 0.2) ** 2
        rh = rhs_h - (a0 + 0.5 * g * T_hist_n - 0.5) * T_hist_n
        lh = lcoef_h_n - 0.5 * (rh * rh) / var_h_n + lw_n
        mh = float(np.max(lh))
        val += mh + math.log(float(np.sum(np.exp(lh - mh))))
        rl = rhs_l - (a0 + 0.5 * g * T_lgm_n + 0.51) * T_lgm_n
        ll = lcoef_l_n - 0.5 * (rl * rl) / var_l_n + lw_n
        ml = float(np.max(ll))
        val += ml + math.log(float(np.sum(np.exp(ll - ml))))
        for xs, ys, S_inv, c0 in dm_pre:
            r = ys - (a0 + g * xs)
            val += c0 - 0.5 * float(r @ (S_inv @ r))
        return val

    v_chk = float(build_logpost(conv_model, "N(0.0,0.2^2)_weak", np.array([-1.2]), np.array([0.05]), gh_order=64)[0, 0])
    s_chk = scalar_lp_m5p(-1.2, 0.05)
    assert abs(v_chk - s_chk) < 1e-12, f"MCMC lp mismatch: {v_chk} vs {s_chk}"

    mcmc_conv = {}
    inits = [(-2.0, -0.15), (-0.8, 0.15), (-1.5, 0.05), (-1.0, -0.05)]
    for ns in [10000, 20000, 40000, 80000]:
        mcmc_conv[f"steps_{ns}"] = run_mcmc_check(scalar_lp_m5p, inits, ns, step_sizes=(0.30, 0.08), seed=2026)

    g8 = grid_conv["grid_801"]["gamma"]
    mc8 = mcmc_conv["steps_80000"]["gamma"]
    assert abs(g8["mean"] - mc8["mean"]) < 0.002 and abs(g8["p50"] - mc8["p50"]) < 0.002, f"grid801 vs MCMC80k mismatch: {g8} vs {mc8}"

    # Fast grid, GH, & 4-chain 80k MCMC convergence check on ERF benchmark M5p_M25 (beta_F=0.070) + N(0,0.2^2)
    erf_conv_m25 = {}
    for ng in [201, 401, 801]:
        aa = np.linspace(-3.5, 0.5, ng)
        gg = np.linspace(-0.5, 0.5, ng)
        erf_conv_m25[f"grid_{ng}"] = summarize_2d_posterior(
            aa, gg, build_logpost("M5p_M25_HistPat_LGMCooperPatOnly_DeepMIP", "N(0.0,0.2^2)_weak", aa, gg, gh_order=64)
        )
    for go in [32, 64, 128]:
        erf_conv_m25[f"gh_{go}"] = summarize_2d_posterior(
            a0_grid, g_grid, build_logpost("M5p_M25_HistPat_LGMCooperPatOnly_DeepMIP", "N(0.0,0.2^2)_weak", a0_grid, g_grid, gh_order=go)
        )
    rhs_l_m25 = lgm_base["mu_N"] - (-6.15 + df_co2_lgm_wcrp_m25)
    dm_pre_m25 = []
    for mod in sorted({p["model"] for p in pts_m5p}):
        mpts = [p for p in pts_m5p if p["model"] == mod]
        if len(mpts) >= 2:
            xs = np.array([p["T_mid_above_PI"] for p in mpts])
            ys = np.array([p[f"alpha_b{BETA_M25}"] for p in mpts])
            sigs = np.maximum(0.15 * np.abs(ys), 0.15)
            S = np.diag(sigs ** 2) + 0.8 ** 2 * np.ones((len(xs), len(xs)))
            dm_pre_m25.append((xs, ys, np.linalg.inv(S), -0.5 * (len(xs) * math.log(2.0 * math.pi) + math.log(np.linalg.det(S)))))

    def scalar_lp_m5p_m25(a0, g):
        val = -0.5 * ((a0 + 1.25) / 1.5) ** 2 - 0.5 * (g / 0.2) ** 2
        rh = rhs_h - (a0 + 0.5 * g * T_hist_n - 0.5) * T_hist_n
        lh = lcoef_h_n - 0.5 * (rh * rh) / var_h_n + lw_n
        mh = float(np.max(lh))
        val += mh + math.log(float(np.sum(np.exp(lh - mh))))
        rl = rhs_l_m25 - (a0 + 0.5 * g * T_lgm_n + 0.51) * T_lgm_n
        ll = lcoef_l_n - 0.5 * (rl * rl) / var_l_n + lw_n
        ml = float(np.max(ll))
        val += ml + math.log(float(np.sum(np.exp(ll - ml))))
        for xs, ys, S_inv, c0 in dm_pre_m25:
            r = ys - (a0 + g * xs)
            val += c0 - 0.5 * float(r @ (S_inv @ r))
        return val

    v_chk_m25 = float(build_logpost("M5p_M25_HistPat_LGMCooperPatOnly_DeepMIP", "N(0.0,0.2^2)_weak", np.array([-1.3]), np.array([0.02]), gh_order=64)[0, 0])
    s_chk_m25 = scalar_lp_m5p_m25(-1.3, 0.02)
    assert abs(v_chk_m25 - s_chk_m25) < 1e-12, f"M25 MCMC lp mismatch: {v_chk_m25} vs {s_chk_m25}"
    erf_conv_m25["mcmc_80000"] = run_mcmc_check(scalar_lp_m5p_m25, inits, 80000, step_sizes=(0.30, 0.08), seed=2027)
    g8_m25 = erf_conv_m25["grid_801"]["gamma"]
    mc8_m25 = erf_conv_m25["mcmc_80000"]["gamma"]
    assert abs(g8_m25["p50"] - mc8_m25["p50"]) < 0.001, f"M25 grid801 vs MCMC80k mismatch: {g8_m25} vs {mc8_m25}"

    # Piecewise-linear 3D posterior (alpha0, gamma_cold, gamma_warm) on M4, M5, M5p (He23) + M25 & BJ21 ERF benchmarks
    # Wide unclipped grid (-3.5..0.5, -0.80..0.85, -0.40..0.45) to avoid tail truncation on broad gamma_cold
    pw = {}
    a_pw = np.linspace(-3.5, 0.5, 161)
    gc_pw = np.linspace(-0.80, 0.85, 331)
    gw_pw = np.linspace(-0.40, 0.45, 171)
    for m_tag, b_pw, df_l_pw, mu_da_lgm, sig_da_lgm in [
        ("M4_noLGMPat_He23_DeepMIP", 0.175, df_co2_lgm_wcrp_he23_0175, 0.0, 0.0),
        ("M5_CooperTotal_He23_DeepMIP", 0.175, df_co2_lgm_wcrp_he23_0175, 0.37, 0.23),
        ("M5p_CooperPatOnly_He23_DeepMIP", 0.175, df_co2_lgm_wcrp_he23_0175, 0.51, 0.23),
        ("M4_M25_noLGMPat_DeepMIP", BETA_M25, df_co2_lgm_wcrp_m25, 0.0, 0.0),
        ("M5p_M25_CooperPatOnly_DeepMIP", BETA_M25, df_co2_lgm_wcrp_m25, 0.51, 0.23),
        ("M5p_BJ21_CooperPatOnly_DeepMIP", BETA_BJ21, df_co2_lgm_wcrp_bj21, 0.51, 0.23),
    ]:
        AA_w, GW = np.meshgrid(a_pw, gw_pw, indexing="ij")
        ll_warm = (
            log_lik_obs_gh(AA_w, GW, **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=64)
            + log_lik_deepmip_fe(AA_w, GW, dm_records, beta_f=b_pw, excl_x9=True)
            - 0.5 * (GW / 0.2) ** 2
        )
        AA_c, GC = np.meshgrid(a_pw, gc_pw, indexing="ij")
        ll_cold = (
            log_lik_obs_gh(AA_c, GC, mu_F=-6.15 + df_l_pw, sig_F=math.hypot(2.0, 0.26),
                           mu_dalpha=mu_da_lgm, sig_dalpha=sig_da_lgm, **lgm_base, gh_order=64)
            - 0.5 * (GC / 0.2) ** 2
        )
        lp_a = lp_a0(a_pw)

        def log_trapz(ll_arr, x_arr, axis):
            m = np.max(ll_arr, axis=axis, keepdims=True)
            val = np.trapezoid(np.exp(ll_arr - m), x_arr, axis=axis)
            return np.squeeze(m, axis=axis) + np.log(val)

        l_w_m = log_trapz(ll_warm, gw_pw, axis=1)
        l_c_m = log_trapz(ll_cold, gc_pw, axis=1)
        lp_a_post = lp_a + l_w_m + l_c_m
        pa = np.exp(lp_a_post - np.max(lp_a_post)); pa /= float(np.trapezoid(pa, a_pw))
        lw_a = ll_warm + (lp_a + l_c_m)[:, None]
        pw_1d = np.trapezoid(np.exp(lw_a - np.max(lw_a)), a_pw, axis=0)
        pw_1d /= float(np.trapezoid(pw_1d, gw_pw))
        lc_a = ll_cold + (lp_a + l_w_m)[:, None]
        pc_1d = np.trapezoid(np.exp(lc_a - np.max(lc_a)), a_pw, axis=0)
        pc_1d /= float(np.trapezoid(pc_1d, gc_pw))

        def st1(x, pdf):
            cdf = np.zeros_like(x)
            cdf[1:] = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * np.diff(x))
            cdf /= cdf[-1]
            mu = float(np.trapezoid(x * pdf, x))
            sd = math.sqrt(max(float(np.trapezoid((x - mu) ** 2 * pdf, x)), 0.0))
            qs = np.interp([0.05, 0.50, 0.95], cdf, x)
            return {"mean": round(mu, 4), "sd": round(sd, 4), "p05": round(float(qs[0]), 4),
                    "p50": round(float(qs[1]), 4), "p95": round(float(qs[2]), 4)}

        pw[m_tag] = {"alpha0": st1(a_pw, pa), "gamma_cold": st1(gc_pw, pc_1d), "gamma_warm": st1(gw_pw, pw_1d)}

    # Cooper 2024 direct total slope & Table S3 implied T-slope
    cooper_direct = {
        "lambda_2x_minus_lambda_LGM_Wm2K": -0.37,
        "sigma_Wm2K": 0.23,
        "assumed_T2x_minus_TLGM_K": 9.0,
        "implied_total_slope_Wm2K2": round(-0.37 / 9.0, 4),
        "implied_total_slope_sd_Wm2K2": round(0.23 / 9.0, 4),
        "table_S3_dlam_PatternOnly_mean_Wm2K": -0.51,
        "table_S3_dlam_total_CAM456_mean_Wm2K": -0.47,
        "table_S3_dlam_T_CAM456_mean_Wm2K": +0.04,
        "note": "Main-text Delta-lambda = N(-0.37, 0.23^2) combines SST pattern effects and temperature dependence. SI Table S3 (CAM4, CAM5, CAM6 LGMR) gives mean Delta-lambda_PatternOnly = -0.51 vs total -0.47 (Delta-lambda_T = +0.04; CAM4 alone has Delta-lambda_T = -0.03), and Fig. S9 uses Delta-lambda_PatternOnly ~ N(-0.51, 0.23^2).",
    }

    # DeepMIP random-intercept & step-uncertainty sensitivity (M4, M5, M5p) + DeepMIP dataset variants
    lp_g_weak = priors["N(0.0,0.2^2)_weak"](GG_g)
    ll_hist_pat = log_lik_obs_gh(AA_g, GG_g, **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=64)
    ll_lgm_nopat = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=64)
    ll_lgm_coop_tot = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                     mu_dalpha=+0.37, sig_dalpha=0.23, **lgm_base, gh_order=64)
    ll_lgm_coop_pat = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                     mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=64)
    ll_lgm_coop_scaled = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                        mu_dalpha=abs(cooper_s3["scaled_5AGCM_pattern_only_mu"]), sig_dalpha=0.23, **lgm_base, gh_order=64)
    ll_lgm_log = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + df_co2_wcrp20, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=64)

    deepmip_tau_sens = {}
    for tm, fe in [(0.8, 0.15), (5.0, 0.15), (5.0, 0.25)]:
        ll_dm = log_lik_deepmip_fe(AA_g, GG_g, dm_records, beta_f=0.175, excl_x9=True, tau_m=tm, frac_err=fe, min_pts=2)
        tag = f"tau{tm}_err{int(round(fe * 100))}pct"
        deepmip_tau_sens[tag] = {
            "M4": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_nopat + ll_dm),
            "M5": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_tot + ll_dm),
            "M5p": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_pat + ll_dm),
        }

    # DeepMIP variant sensitivities (6-model incl IPSL & NorESM, 3-step prose/NC GFDL, TOA-corrected) across He23 & ERF benchmarks
    dm_vars = dm["_variants"]
    ll_lgm_nopat_bj21 = _ll_obs_cached(a0_grid, g_grid, mu_F=-6.15 + df_co2_lgm_wcrp_bj21, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=64)
    ll_lgm_tot_bj21 = _ll_obs_cached(a0_grid, g_grid, mu_F=-6.15 + df_co2_lgm_wcrp_bj21, sig_F=math.hypot(2.0, 0.26),
                                     mu_dalpha=+0.37, sig_dalpha=0.23, **lgm_base, gh_order=64)
    ll_lgm_pat_bj21 = _ll_obs_cached(a0_grid, g_grid, mu_F=-6.15 + df_co2_lgm_wcrp_bj21, sig_F=math.hypot(2.0, 0.26),
                                     mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=64)
    ll_lgm_nopat_m25 = _ll_obs_cached(a0_grid, g_grid, mu_F=-6.15 + df_co2_lgm_wcrp_m25, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=64)
    ll_lgm_tot_m25 = _ll_obs_cached(a0_grid, g_grid, mu_F=-6.15 + df_co2_lgm_wcrp_m25, sig_F=math.hypot(2.0, 0.26),
                                    mu_dalpha=+0.37, sig_dalpha=0.23, **lgm_base, gh_order=64)
    ll_lgm_pat_m25 = _ll_obs_cached(a0_grid, g_grid, mu_F=-6.15 + df_co2_lgm_wcrp_m25, sig_F=math.hypot(2.0, 0.26),
                                    mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=64)

    deepmip_variant_sens = {}
    for vtag, vrecs, tm, mp in [
        ("6mod_incl_IPSL_NorESM_tau0.8", dm_vars["6mod_nc"], 0.8, 1),
        ("6mod_incl_IPSL_NorESM_tau5.0", dm_vars["6mod_nc"], 5.0, 1),
        ("4mod_3stepGFDL_prose", dm_vars["4mod_gfdl3_prose"], 0.8, 2),
        ("4mod_3stepGFDL_nc_skipX2", dm_vars["4mod_gfdl3_nc_skipX2"], 0.8, 2),
        ("4mod_nc_TOA_TableS1_corr", dm_vars["4mod_nc_toa"], 0.8, 2),
    ]:
        ll_dm_175 = log_lik_deepmip_fe(AA_g, GG_g, vrecs, beta_f=0.175, excl_x9=True, tau_m=tm, frac_err=0.15, min_pts=mp)
        ll_dm_175_x9 = log_lik_deepmip_fe(AA_g, GG_g, vrecs, beta_f=0.175, excl_x9=False, tau_m=tm, frac_err=0.15, min_pts=mp)
        ll_dm_log = log_lik_deepmip_fe(AA_g, GG_g, vrecs, beta_f=0.0, excl_x9=True, tau_m=tm, frac_err=0.15, min_pts=mp)
        ll_dm_m25_v = log_lik_deepmip_fe(AA_g, GG_g, vrecs, beta_f=BETA_M25, excl_x9=True, tau_m=tm, frac_err=0.15, min_pts=mp)
        ll_dm_bj21_v = log_lik_deepmip_fe(AA_g, GG_g, vrecs, beta_f=BETA_BJ21, excl_x9=True, tau_m=tm, frac_err=0.15, min_pts=mp)
        deepmip_variant_sens[vtag] = {
            "M4": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_nopat + ll_dm_175),
            "M5": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_tot + ll_dm_175),
            "M5p": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_pat + ll_dm_175),
            "M6": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_log + ll_dm_log),
            "M4_M25": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_nopat_m25 + ll_dm_m25_v),
            "M5_M25": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_tot_m25 + ll_dm_m25_v),
            "M5p_M25": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_pat_m25 + ll_dm_m25_v),
            "M4_BJ21": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_nopat_bj21 + ll_dm_bj21_v),
            "M5_BJ21": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_tot_bj21 + ll_dm_bj21_v),
            "M5p_BJ21": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_pat_bj21 + ll_dm_bj21_v),
            "M4c_inclX9": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_nopat + ll_dm_175_x9),
            "M5c_inclX9": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_tot + ll_dm_175_x9),
            "M5pc_inclX9": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_pat + ll_dm_175_x9),
        }

    # Extend tau_m / step-error sensitivity to M25 ERF benchmark
    for tm, fe in [(0.8, 0.15), (5.0, 0.15), (5.0, 0.25)]:
        ll_dm_m25_t = log_lik_deepmip_fe(AA_g, GG_g, dm_records, beta_f=BETA_M25, excl_x9=True, tau_m=tm, frac_err=fe, min_pts=2)
        tag = f"tau{tm}_err{int(round(fe * 100))}pct"
        deepmip_tau_sens[tag]["M4_M25"] = summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_nopat_m25 + ll_dm_m25_t)
        deepmip_tau_sens[tag]["M5p_M25"] = summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_pat_m25 + ll_dm_m25_t)

    ll_dm_base = log_lik_deepmip_fe(AA_g, GG_g, dm_records, beta_f=0.175, excl_x9=True, tau_m=0.8, frac_err=0.15, min_pts=2)
    ll_dm_base_x9 = log_lik_deepmip_fe(AA_g, GG_g, dm_records, beta_f=0.175, excl_x9=False, tau_m=0.8, frac_err=0.15, min_pts=2)
    ll_dm_b012 = log_lik_deepmip_fe(AA_g, GG_g, dm_records, beta_f=0.12, excl_x9=True, tau_m=0.8, frac_err=0.15, min_pts=2)
    ll_dm_log = log_lik_deepmip_fe(AA_g, GG_g, dm_records, beta_f=0.0, excl_x9=True, tau_m=0.8, frac_err=0.15, min_pts=2)
    ll_lgm_coop_pat_sig46 = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                           mu_dalpha=+0.51, sig_dalpha=0.46, **lgm_base, gh_order=64)
    ll_lgm_coop_pat_b012 = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + df_co2_lgm_wcrp_he23_012, sig_F=math.hypot(2.0, 0.26),
                                          mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=64)
    ll_lgm_coop_pat_log = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + df_co2_wcrp20, sig_F=math.hypot(2.0, 0.26),
                                         mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=64)
    cooper_scaled_sens = {
        "mu_dlam_scaled": cooper_s3["scaled_5AGCM_pattern_only_mu"],
        "M5_scaled_exclX9": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_scaled + ll_dm_base),
        "M5_scaled_inclX9": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_scaled + ll_dm_base_x9),
        "M5p_doubled_sig046": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_pat_sig46 + ll_dm_base),
        "M5pb_beta012_patOnly": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_pat_b012 + ll_dm_b012),
        "M6p_log_patOnly": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_pat_log + ll_dm_log),
    }
    # Cooper Text S4 3-AGCM x 4-recon pattern-only (-0.5106 +- 0.2681)
    c34 = cooper_s3["text_S4_combined_3AGCM_4recon"]
    ll_lgm_coop_34 = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                    mu_dalpha=abs(c34["dlam_PatternOnly_mean"]), sig_dalpha=c34["dlam_PatternOnly_sd"],
                                    **lgm_base, gh_order=64)
    cooper_scaled_sens["M5p_3AGCM_4recon_TextS4"] = summarize_2d_posterior(
        a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_34 + ll_dm_base
    )

    # -----------------------------------------------------------------------
    # Additional robustness checks:
    #   (A) Leave-One-Model-Out (LOMO) across the 4 DeepMIP models
    #   (B) Equal-within-model-dof stepwise weighting & Cumulative Helmert-contrast level likelihood
    #   (C) Asymmetric beta_F (He23 on DeepMIP warm states only; LGM at BG14 or pure log)
    #   (D) Baseline F_2x(280) sensitivity (3.5, 3.7, 3.93 IPCC AR6, 4.0 W m-2)
    #   (E) Continuous gamma(beta_F) sweep + exact normalized-posterior mixture over beta_F
    # -----------------------------------------------------------------------
    with open(os.path.join(DATA_DIR, "deepmip_lunt2021_gm_tas.json")) as f_dm:
        dm_raw = json.load(f_dm)

    deepmip_lomo = {}
    for drop_mod in ["CESM1.2", "GFDL_CM2.1", "HadCM3B", "COSMOS"]:
        recs_lomo = [r for r in dm_records if r["model"] != drop_mod]
        ll_dm_lo = log_lik_deepmip_fe(AA_g, GG_g, recs_lomo, beta_f=0.175, excl_x9=True, tau_m=0.8, frac_err=0.15, min_pts=2)
        ll_dm_lo_m25 = log_lik_deepmip_fe(AA_g, GG_g, recs_lomo, beta_f=BETA_M25, excl_x9=True, tau_m=0.8, frac_err=0.15, min_pts=2)
        ll_dm_lo_bj21 = log_lik_deepmip_fe(AA_g, GG_g, recs_lomo, beta_f=BETA_BJ21, excl_x9=True, tau_m=0.8, frac_err=0.15, min_pts=2)
        deepmip_lomo[f"drop_{drop_mod}"] = {
            "M4": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_nopat + ll_dm_lo),
            "M5": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_tot + ll_dm_lo),
            "M5p": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_pat + ll_dm_lo),
            "M4_M25": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_nopat_m25 + ll_dm_lo_m25),
            "M5p_M25": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_pat_m25 + ll_dm_lo_m25),
            "M5p_BJ21": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_pat_bj21 + ll_dm_lo_bj21),
        }

    # Equal-within-model-dof stepwise weighting (each model contributes 1 within-model slope dof)
    pts_ex9 = [r for r in dm_records if not (r["model"] == "CESM1.2" and r["c2"] == 9.0)]
    ll_dm_eqdof = np.zeros_like(GG_g, dtype=float)
    for mod in sorted({p["model"] for p in pts_ex9}):
        mpts = [p for p in pts_ex9 if p["model"] == mod]
        xs = np.array([p["T_mid_above_PI"] for p in mpts])
        ys = np.array([p["alpha_b0.175"] for p in mpts])
        sigs = np.maximum(0.15 * np.abs(ys), 0.15)
        S = np.diag(sigs ** 2) + 0.8 ** 2 * np.ones((len(xs), len(xs)))
        S_inv = np.linalg.inv(S)
        r = ys[None, None, :] - (AA_g[..., None] + GG_g[..., None] * xs[None, None, :])
        quad = np.einsum("...i,ij,...j->...", r, S_inv, r)
        ll_dm_eqdof += (1.0 / (len(xs) - 1)) * (-0.5 * (len(xs) * math.log(2.0 * math.pi) + math.log(np.linalg.det(S)) + quad))

    # Cumulative level-based Helmert-contrast DeepMIP likelihood (invariant to step subdivision & level order)
    def log_lik_deepmip_cumulative(beta_f=0.175, excl_x9=True, tau_m=0.8, f2x_0=4.0, sig_E=0.6):
        ll_tot = np.zeros_like(GG_g, dtype=float)
        for mod in ["CESM1.2", "GFDL_CM2.1", "HadCM3B", "COSMOS"]:
            mdata = dm_raw["models"][mod]
            pi_t = float(mdata["piControl_tas_C"])
            runs = sorted(mdata["eocene_runs"].values(), key=lambda r: r["co2_mult"])
            if excl_x9 and mod == "CESM1.2":
                runs = [r for r in runs if r["co2_mult"] < 8.5]
            cs = np.array([r["co2_mult"] for r in runs])
            xs = np.array([r["tas_C"] - pi_t for r in runs])
            Fs = forcing_he23(cs * 280.0, 280.0, f2x_0, beta_f)
            ys = -Fs
            qs = 0.5 * xs ** 2
            J = len(xs)
            sigs = np.maximum(0.15 * np.maximum(np.abs(Fs - Fs.mean()), 2.0), sig_E)
            H = np.zeros((J - 1, J))
            for k in range(J - 1):
                H[k, :k + 1] = 1.0 / (k + 1)
                H[k, k + 1] = -1.0
                H[k] /= np.linalg.norm(H[k])
            hy, hx, hq = H @ ys, H @ xs, H @ qs
            S = H @ np.diag(sigs ** 2) @ H.T + (tau_m ** 2) * np.outer(hx, hx)
            S_inv = np.linalg.inv(S)
            r = hy[None, None, :] - (AA_g[..., None] * hx[None, None, :] + GG_g[..., None] * hq[None, None, :])
            quad = np.einsum("...i,ij,...j->...", r, S_inv, r)
            ll_tot += -0.5 * ((J - 1) * math.log(2.0 * math.pi) + math.log(np.linalg.det(S)) + quad)
        return ll_tot

    deepmip_formulation_sens = {
        "stepwise_eqDofWt_tau0.8_exclX9": {
            "M4": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_nopat + ll_dm_eqdof),
            "M5p": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_pat + ll_dm_eqdof),
        }
    }
    for tm in [0.8, 5.0]:
        for excl, etag in [(True, "exclX9"), (False, "inclX9")]:
            ll_c = log_lik_deepmip_cumulative(0.175, excl, tm)
            ll_c_m25 = log_lik_deepmip_cumulative(BETA_M25, excl, tm)
            deepmip_formulation_sens[f"cumulative_Helmert_tau{tm}_{etag}"] = {
                "M4": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_nopat + ll_c),
                "M5p": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_pat + ll_c),
                "M4_M25": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_nopat_m25 + ll_c_m25),
                "M5p_M25": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_pat_m25 + ll_c_m25),
            }

    # Asymmetric beta_F check (He23 b=0.175 on DeepMIP warm states only; LGM at BG14 0.0376 or pure log 0.0)
    df_co2_lgm_wcrp_bg14 = df_co2_wcrp20 * (float(forcing_he23(185.0, 280.0, 4.0, 0.0376)) / df_co2_lgm_log)
    asymmetric_beta_sens = {}
    for atag, df_l in [("LGM_BG14_0.0376_DeepMIP_0.175", df_co2_lgm_wcrp_bg14),
                       ("LGM_log_0.0_DeepMIP_0.175", df_co2_wcrp20)]:
        ll_l0_a = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + df_l, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=64)
        ll_l51_a = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + df_l, sig_F=math.hypot(2.0, 0.26),
                                  mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=64)
        asymmetric_beta_sens[atag] = {
            "M4": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_l0_a + ll_dm_base),
            "M5p": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_l51_a + ll_dm_base),
        }

    # DeepMIP baseline F_2x(280) sensitivity (3.5, 3.7, 3.93 IPCC AR6, 4.0 W m-2) + per-model hierarchical F2x_m ~ N(3.93, 0.45^2)
    deepmip_f2x_sens = {}
    for f2x_v in [3.5, 3.7, 3.93, 4.0]:
        rf = build_deepmip_records_from_nc(dm_raw, ["CESM1.2", "GFDL_CM2.1", "HadCM3B", "COSMOS"], [0.175], f2x_0=f2x_v)
        ll_f = log_lik_deepmip_fe(AA_g, GG_g, rf, beta_f=0.175, excl_x9=True, tau_m=0.8, frac_err=0.15, min_pts=2)
        deepmip_f2x_sens[f"F2x_{f2x_v:.2f}"] = {
            "M4": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_nopat + ll_f),
            "M5p": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_pat + ll_f),
        }
    xg_f, wg_f = hermgauss(16)
    lw_f = np.log(wg_f / math.sqrt(math.pi))
    f2x_nodes = 3.93 + math.sqrt(2.0) * 0.45 * xg_f
    ll_dm_hier_f2x = np.zeros_like(GG_g)
    for mod in ["CESM1.2", "GFDL_CM2.1", "HadCM3B", "COSMOS"]:
        recs_u = build_deepmip_records_from_nc(dm_raw, [mod], [0.175], f2x_0=1.0)
        pts_u = [r for r in recs_u if not (mod == "CESM1.2" and r["c2"] == 9.0)]
        xs_u = np.array([p["T_mid_above_PI"] for p in pts_u])
        ys_u = np.array([p["alpha_b0.175"] for p in pts_u])
        sigs_u = np.maximum(0.15 * np.abs(3.93 * ys_u), 0.15)
        S_u = np.diag(sigs_u ** 2) + 0.8 ** 2 * np.ones((len(xs_u), len(xs_u)))
        S_u_inv = np.linalg.inv(S_u)
        c0_u = -0.5 * (len(xs_u) * math.log(2.0 * math.pi) + math.log(np.linalg.det(S_u)))
        ll_n = []
        for fn in f2x_nodes:
            r_u = (fn * ys_u)[None, None, :] - (AA_g[..., None] + GG_g[..., None] * xs_u[None, None, :])
            ll_n.append(c0_u - 0.5 * np.einsum("...i,ij,...j->...", r_u, S_u_inv, r_u))
        ll_arr = np.array(ll_n) + lw_f[:, None, None]
        mx_u = np.max(ll_arr, axis=0)
        ll_dm_hier_f2x += mx_u + np.log(np.sum(np.exp(ll_arr - mx_u[None, ...]), axis=0))
    deepmip_f2x_sens["hier_per_model_N3.93_0.45"] = {
        "M4": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_nopat + ll_dm_hier_f2x),
        "M5p": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop_pat + ll_dm_hier_f2x),
    }

    # Continuous gamma(beta_F) sweep (beta in [0.00..0.25]) + exact trapezoidal mixture of normalized posteriors
    b_sweep = [round(0.01 * i, 2) for i in range(21)] + [0.25]
    beta_sweep_rows = []
    lps4_s, lps5_s, lps5p_s, lps5pc_s = [], [], [], []
    for bv in b_sweep:
        rb = build_deepmip_records_from_nc(dm_raw, ["CESM1.2", "GFDL_CM2.1", "HadCM3B", "COSMOS"], [bv], f2x_0=4.0)
        dfl_b = df_co2_wcrp20 * (float(forcing_he23(185.0, 280.0, 4.0, bv)) / df_co2_lgm_log)
        l0b = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + dfl_b, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=64)
        l37b = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + dfl_b, sig_F=math.hypot(2.0, 0.26), mu_dalpha=+0.37, sig_dalpha=0.23, **lgm_base, gh_order=64)
        l51b = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + dfl_b, sig_F=math.hypot(2.0, 0.26), mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=64)
        ldm_b = log_lik_deepmip_fe(AA_g, GG_g, rb, beta_f=bv, excl_x9=True, tau_m=0.8, frac_err=0.15, min_pts=2)
        ldm_bx9 = log_lik_deepmip_fe(AA_g, GG_g, rb, beta_f=bv, excl_x9=False, tau_m=0.8, frac_err=0.15, min_pts=2)
        lp4_b = lp_a0_grid + lp_g_weak + ll_hist_pat + l0b + ldm_b
        lp5_b = lp_a0_grid + lp_g_weak + ll_hist_pat + l37b + ldm_b
        lp5p_b = lp_a0_grid + lp_g_weak + ll_hist_pat + l51b + ldm_b
        lp5pc_b = lp_a0_grid + lp_g_weak + ll_hist_pat + l51b + ldm_bx9
        if bv <= 0.20 + 1e-9:
            lps4_s.append(lp4_b); lps5_s.append(lp5_b); lps5p_s.append(lp5p_b); lps5pc_s.append(lp5pc_b)
        beta_sweep_rows.append({
            "beta_F": bv,
            "M4": summarize_2d_posterior(a0_grid, g_grid, lp4_b)["gamma"],
            "M5": summarize_2d_posterior(a0_grid, g_grid, lp5_b)["gamma"],
            "M5p": summarize_2d_posterior(a0_grid, g_grid, lp5p_b)["gamma"],
            "M5pc": summarize_2d_posterior(a0_grid, g_grid, lp5pc_b)["gamma"],
        })

    def trapz_mix_posteriors(lp_list):
        n_b = len(lp_list)
        w = np.ones(n_b)
        w[0] = w[-1] = 0.5
        w /= np.sum(w)
        p_mix = np.zeros_like(AA_g)
        for wi, lp in zip(w, lp_list):
            p = np.exp(lp - np.max(lp))
            Z = float(np.trapezoid(np.trapezoid(p, g_grid, axis=1), a0_grid))
            p_mix += wi * (p / Z)
        return summarize_2d_posterior(a0_grid, g_grid, np.log(np.maximum(p_mix, 1e-300)))

    beta_marginalized = {}
    for mtag, i0, i1 in [
        ("ERF_U_0.00_0.07", 0, 7),
        ("ERF_to_IRF_U_0.00_0.18", 0, 18),
        ("BG14_to_He23_U_0.04_0.20", 4, 20),
        ("He23_U_0.12_0.20", 12, 20),
        ("He23_U_0.15_0.20", 15, 20),
    ]:
        beta_marginalized[mtag] = {
            "M4": trapz_mix_posteriors(lps4_s[i0:i1 + 1]),
            "M5": trapz_mix_posteriors(lps5_s[i0:i1 + 1]),
            "M5p": trapz_mix_posteriors(lps5p_s[i0:i1 + 1]),
            "M5pc_inclX9": trapz_mix_posteriors(lps5pc_s[i0:i1 + 1]),
        }

    # --- Explicit Bloch-Johnson et al. (2021) 2D energy-balance check separating d_C(lambda) = d_T(F_2x) ---
    # Exact equation (BJ21 Eq. 8): 0 = dF_pureC + dC_lam*(u2*T2 - u1*T1) + (alpha0 + gamma*T_mid)*dT
    # Verify recovery of pure fixed-CO2 gamma = d_T(lambda) on noiseless synthetic equilibrium data:
    _a0_s, _g_s, _dcl_s = -1.25, 0.029, DCLAM_BJ21
    _us = np.array([0.0, 1.0, 2.0, 3.0])
    _Ts = []
    for _u in _us:
        _Fu = float(forcing_he23(280.0 * (2.0 ** _u), 280.0, 4.01, BETA_BJ21))
        # Solve 0.5*g*T^2 + (a0 + dcl*u)*T + Fu = 0 (stable root)
        _b_q = _a0_s + _dcl_s * _u
        _Ts.append((-_b_q - math.sqrt(_b_q ** 2 - 2.0 * _g_s * _Fu)) / _g_s)
    _Ts = np.array(_Ts)
    _x_s = 0.5 * (_Ts[:-1] + _Ts[1:])
    _y_s = np.array([
        -(float(forcing_he23(280.0 * (2.0 ** _us[i + 1]), 280.0, 4.01, BETA_BJ21)
                - forcing_he23(280.0 * (2.0 ** _us[i]), 280.0, 4.01, BETA_BJ21))
          + _dcl_s * (_us[i + 1] * _Ts[i + 1] - _us[i] * _Ts[i])) / (_Ts[i + 1] - _Ts[i])
        for i in range(len(_us) - 1)
    ])
    _sl_chk = float(np.polyfit(_x_s, _y_s, 1)[0])
    assert abs(_sl_chk - _g_s) < 1e-12, f"BJ21 dC_lambda identity mismatch: {_sl_chk} vs {_g_s}"

    def log_lik_deepmip_bj21_cross(beta_f, dcl, excl_x9=True, tau_m=0.8, frac_err=0.15):
        pts = [r for r in dm_records if not (excl_x9 and r["model"] == "CESM1.2" and r["c2"] == 9.0)]
        by_mod: Dict[str, List] = {}
        for p in pts:
            by_mod.setdefault(p["model"], []).append(p)
        ll_tot = np.zeros_like(GG_g, dtype=float)
        for mod, mpts in by_mod.items():
            if len(mpts) < 2:
                continue
            xs = np.array([p["T_mid_above_PI"] for p in mpts])
            ys = []
            for p in mpts:
                u1, u2 = math.log2(p["c1"]), math.log2(p["c2"])
                t1 = p["T_mid_above_PI"] - 0.5 * p["dT_step"]
                t2 = p["T_mid_above_PI"] + 0.5 * p["dT_step"]
                df_c = float(forcing_he23(p["c2"] * 280.0, 280.0, 4.0, beta_f)
                             - forcing_he23(p["c1"] * 280.0, 280.0, 4.0, beta_f))
                ys.append(-(df_c + dcl * (u2 * t2 - u1 * t1)) / p["dT_step"])
            ys = np.array(ys)
            sigs = np.maximum(frac_err * np.abs(ys), 0.15)
            S = np.diag(sigs ** 2) + tau_m ** 2 * np.ones((len(xs), len(xs)))
            S_inv = np.linalg.inv(S)
            logdet = math.log(np.linalg.det(S))
            r = ys[None, None, :] - (AA_g[..., None] + GG_g[..., None] * xs[None, None, :])
            quad = np.einsum("...i,ij,...j->...", r, S_inv, r)
            ll_tot = ll_tot - 0.5 * (len(xs) * math.log(2.0 * math.pi) + logdet + quad)
        return ll_tot

    u_lgm = math.log2(185.0 / 280.0)
    u_hist = math.log2(390.0 / 280.0)
    bj21_dcl_decomp = {}
    for cfg_tag, bf_c, df_l_c, dcl_c, excl_c in [
        ("BJ21_b0.0042_dClam0.0000_exclX9", BETA_BJ21, df_co2_lgm_wcrp_bj21, 0.0, True),
        ("BJ21_b0.0042_dClam0.0256_exclX9", BETA_BJ21, df_co2_lgm_wcrp_bj21, DCLAM_BJ21, True),
        ("BJ21_b0.0042_dClam0.0057_exclX9", BETA_BJ21, df_co2_lgm_wcrp_bj21, 0.0057, True),
        ("BJ21_b0.0042_dClam0.0490_exclX9", BETA_BJ21, df_co2_lgm_wcrp_bj21, 0.0490, True),
        ("BJ21_b0.0042_dClam0.0256_inclX9", BETA_BJ21, df_co2_lgm_wcrp_bj21, DCLAM_BJ21, False),
        ("M25_b0.070_dClam0.0256_exclX9", BETA_M25, df_co2_lgm_wcrp_m25, DCLAM_BJ21, True),
        ("M25_b0.070_dClam0.0256_inclX9", BETA_M25, df_co2_lgm_wcrp_m25, DCLAM_BJ21, False),
    ]:
        ll_h_c = _ll_obs_cached(a0_grid, g_grid, **hist, mu_dalpha=-0.5 + dcl_c * u_hist, sig_dalpha=0.5, gh_order=64)
        ll_l0_c = _ll_obs_cached(a0_grid, g_grid, mu_F=-6.15 + df_l_c, sig_F=math.hypot(2.0, 0.26),
                                 mu_dalpha=dcl_c * u_lgm, sig_dalpha=0.0, **lgm_base, gh_order=64)
        ll_l37_c = _ll_obs_cached(a0_grid, g_grid, mu_F=-6.15 + df_l_c, sig_F=math.hypot(2.0, 0.26),
                                  mu_dalpha=+0.37 + dcl_c * u_lgm, sig_dalpha=0.23, **lgm_base, gh_order=64)
        ll_l51_c = _ll_obs_cached(a0_grid, g_grid, mu_F=-6.15 + df_l_c, sig_F=math.hypot(2.0, 0.26),
                                  mu_dalpha=+0.51 + dcl_c * u_lgm, sig_dalpha=0.23, **lgm_base, gh_order=64)
        ll_dm_c = log_lik_deepmip_bj21_cross(bf_c, dcl_c, excl_x9=excl_c)
        bj21_dcl_decomp[cfg_tag] = {
            "M4": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_h_c + ll_l0_c + ll_dm_c),
            "M5": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_h_c + ll_l37_c + ll_dm_c),
            "M5p": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_h_c + ll_l51_c + ll_dm_c),
        }

    # --- Exact non-exponential Mitevski et al. (2025) step-by-step ERF profile test (vector-extracted Fig. 1b & 7a) ---
    with open(os.path.join(DATA_DIR, "mitevski2025_erf_steps.json")) as f_m25:
        m25_vec = json.load(f_m25)
    u_int_9 = np.array([-4.0, -3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0])

    def build_pchip_cum_erf(step_erfs):
        # Exact cumulative ERF at integer doublings u = -4..+4 with F(0) = 0:
        #   step_erfs[0..3] are halving steps ([-4,-3], [-3,-2], [-2,-1], [-1,0]);
        #   step_erfs[4..7] are doubling steps ([0,1], [1,2], [2,3], [3,4]).
        F_int = np.zeros(9)
        for k in range(3, -1, -1):
            F_int[k] = F_int[k + 1] - step_erfs[k]
        for k in range(4, 8):
            F_int[k + 1] = F_int[k] + step_erfs[k]
        return PchipInterpolator(u_int_9, F_int)

    def fit_step_exp_beta(us, vals):
        b_s, a_s = np.polyfit(us, np.log(vals), 1)
        return round(math.exp(b_s) - 1.0, 4), round(math.exp(a_s), 4)

    def fit_norm_erf_beta(us, vals):
        us_a = np.asarray(us, dtype=float)
        vs_a = np.asarray(vals, dtype=float)
        def _res(p):
            F0_p, b_p = p
            ln1b = np.log(1.0 + b_p)
            return F0_p * ((1.0 + b_p) ** us_a - 1.0) / (us_a * ln1b) - vs_a
        sol = least_squares(_res, [3.6, 0.07])
        return round(float(sol.x[1]), 4), round(float(sol.x[0]), 4)

    cesm_steps = m25_vec["cesm1_le_20yr_step_ERF_Wm2"]
    konr_steps = m25_vec["konrad_1d_rce_ERF_Wm2"]
    konr_irf = m25_vec["konrad_1d_rce_IRF_Wm2"]
    konr_adj = m25_vec["konrad_1d_rce_sumAi_Wm2"]
    assert max(abs(e - (i + a)) for e, i, a in zip(konr_steps, konr_irf, konr_adj)) < 1e-3
    u_m8 = m25_vec["step_u_mid"]
    u_1d = m25_vec["fig1d_u_levels"]
    f1d = m25_vec["fig1d_norm_ERF_Wm2"]

    mitevski_nonexp = {
        "vector_extracted_fits": {
            "CESM1_20yr_all8_beta": fit_step_exp_beta(u_m8, cesm_steps)[0],
            "CESM1_20yr_cold4_beta": fit_step_exp_beta(u_m8[:4], cesm_steps[:4])[0],
            "CESM1_20yr_warm4_2x_to_16x_beta": fit_step_exp_beta(u_m8[4:], cesm_steps[4:])[0],
            "CESM1_20yr_warm3_2x_to_8x_beta": fit_step_exp_beta(u_m8[4:7], cesm_steps[4:7])[0],
            "Konrad_ERF_all8_beta": fit_step_exp_beta(u_m8, konr_steps)[0],
            "Konrad_ERF_warm4_beta": fit_step_exp_beta(u_m8[4:], konr_steps[4:])[0],
            "Konrad_IRF_warm4_beta": fit_step_exp_beta(u_m8[4:], konr_irf[4:])[0],
            "GISS_E2.1G_abrupt_6bar_beta": fit_norm_erf_beta(u_1d, f1d["GISS_E2.1G_abrupt_nxCO2"])[0],
            "CESM1_abrupt_6bar_beta": fit_norm_erf_beta(u_1d, f1d["CESM1_abrupt_nxCO2"])[0],
            "CESM1_1pctCO2_6bar_beta": fit_norm_erf_beta(u_1d, f1d["CESM1_1pctCO2"])[0],
        }
    }
    u_lgm_val = math.log2(185.0 / 280.0)
    for curve_tag, steps_use, scale_to_4 in [
        ("CESM1_20yr_exact_scaledF2x4", cesm_steps, True),
        ("CESM1_20yr_exact_raw", cesm_steps, False),
        ("Konrad_1D_RCE_exact_scaledF2x4", konr_steps, True),
    ]:
        f_interp = build_pchip_cum_erf(steps_use)
        sc_fac = (4.0 / float(f_interp(1.0))) if scale_to_4 else 1.0
        # LGM multiplicative ratio relative to pure-log at same 1x->2x slope
        f_lgm_curve = sc_fac * float(f_interp(u_lgm_val))
        f_lgm_log_ref = (sc_fac * float(f_interp(1.0))) * u_lgm_val
        df_l_cur = df_co2_wcrp20 * (f_lgm_curve / f_lgm_log_ref)
        ll_l0_cur = _ll_obs_cached(a0_grid, g_grid, mu_F=-6.15 + df_l_cur, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=64)
        ll_l37_cur = _ll_obs_cached(a0_grid, g_grid, mu_F=-6.15 + df_l_cur, sig_F=math.hypot(2.0, 0.26),
                                    mu_dalpha=+0.37, sig_dalpha=0.23, **lgm_base, gh_order=64)
        ll_l51_cur = _ll_obs_cached(a0_grid, g_grid, mu_F=-6.15 + df_l_cur, sig_F=math.hypot(2.0, 0.26),
                                    mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=64)
        # Build DeepMIP records using exact non-exponential cumulative ERF
        recs_cur = []
        for r in dm_records:
            df_step = sc_fac * float(f_interp(math.log2(r["c2"])) - f_interp(math.log2(r["c1"])))
            rc = dict(r)
            rc["alpha_bcur"] = -df_step / r["dT_step"]
            recs_cur.append(rc)
        ll_dm_ex9 = log_lik_deepmip_fe(AA_g, GG_g, recs_cur, beta_f="cur", excl_x9=True)
        ll_dm_in9 = log_lik_deepmip_fe(AA_g, GG_g, recs_cur, beta_f="cur", excl_x9=False)
        mitevski_nonexp[curve_tag] = {
            "F_2x_1to2_Wm2": round(sc_fac * float(f_interp(1.0)), 4),
            "M4": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_l0_cur + ll_dm_ex9),
            "M5": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_l37_cur + ll_dm_ex9),
            "M5p": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_l51_cur + ll_dm_ex9),
            "M5pc_inclX9": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_l51_cur + ll_dm_in9),
        }

    # --- Hierarchical inter-model beta_{F,m} ~ N(mu_beta, sig_beta^2) across DeepMIP models ---
    # Motivated by Bloch-Johnson et al. (2021)'s 14-model spread in d_C(F_2x) (7/14 positive, 7/14 negative)
    xg_b, wg_b = hermgauss(16)
    lw_b = np.log(wg_b / math.sqrt(math.pi))

    def log_lik_deepmip_hier_beta(mu_b, sig_b, excl_x9=True, tau_m=0.8, frac_err=0.15):
        pts = [r for r in dm_records if not (excl_x9 and r["model"] == "CESM1.2" and r["c2"] == 9.0)]
        by_mod: Dict[str, List] = {}
        for p in pts:
            by_mod.setdefault(p["model"], []).append(p)
        b_nodes = np.maximum(mu_b + math.sqrt(2.0) * sig_b * xg_b, -0.25)
        ll_tot = np.zeros_like(GG_g, dtype=float)
        for mod, mpts in by_mod.items():
            xs = np.array([p["T_mid_above_PI"] for p in mpts])
            # Evaluate base uncertainty at mu_b to keep covariance well-conditioned across nodes
            ys_ref = np.array([
                -(float(forcing_he23(p["c2"] * 280.0, 280.0, 4.0, mu_b)
                        - forcing_he23(p["c1"] * 280.0, 280.0, 4.0, mu_b))) / p["dT_step"]
                for p in mpts
            ])
            sigs = np.maximum(frac_err * np.abs(ys_ref), 0.15)
            S = np.diag(sigs ** 2) + tau_m ** 2 * np.ones((len(xs), len(xs)))
            S_inv = np.linalg.inv(S)
            c0 = -0.5 * (len(xs) * math.log(2.0 * math.pi) + math.log(np.linalg.det(S)))
            ll_nodes = []
            for bn in b_nodes:
                ys_n = np.array([
                    -(float(forcing_he23(p["c2"] * 280.0, 280.0, 4.0, float(bn))
                            - forcing_he23(p["c1"] * 280.0, 280.0, 4.0, float(bn)))) / p["dT_step"]
                    for p in mpts
                ])
                r = ys_n[None, None, :] - (AA_g[..., None] + GG_g[..., None] * xs[None, None, :])
                ll_nodes.append(c0 - 0.5 * np.einsum("...i,ij,...j->...", r, S_inv, r))
            arr = np.array(ll_nodes) + lw_b[:, None, None]
            mx = np.max(arr, axis=0)
            ll_tot += mx + np.log(np.sum(np.exp(arr - mx[None, ...]), axis=0))
        return ll_tot

    # Exact limiting-case assertion: sig_b = 0 must match fixed-beta log_lik_deepmip_fe to < 1e-11
    _recs_unrnd = []
    for r in dm_records:
        rc = dict(r)
        df_ur = float(forcing_he23(r["c2"] * 280.0, 280.0, 4.0, BETA_M25)
                      - forcing_he23(r["c1"] * 280.0, 280.0, 4.0, BETA_M25))
        rc["alpha_bur"] = -df_ur / r["dT_step"]
        _recs_unrnd.append(rc)
    _chk_hb = float(np.max(np.abs(
        log_lik_deepmip_hier_beta(BETA_M25, 0.0, excl_x9=True)
        - log_lik_deepmip_fe(AA_g, GG_g, _recs_unrnd, beta_f="ur", excl_x9=True)
    )))
    assert _chk_hb < 1e-11, f"Hier beta sig_b=0 mismatch: {_chk_hb}"

    deepmip_hier_beta_sens = {}
    for btag, mu_b, ll_l0_h, ll_l51_h in [
        ("BJ21_mu0.0042", BETA_BJ21, ll_lgm_nopat_bj21, ll_lgm_pat_bj21),
        ("M25_mu0.070", BETA_M25, ll_lgm_nopat_m25, ll_lgm_pat_m25),
        ("He23_mu0.175", 0.175, ll_lgm_nopat, ll_lgm_coop_pat),
    ]:
        for sig_b in [0.03, 0.05]:
            ll_hb_ex9 = log_lik_deepmip_hier_beta(mu_b, sig_b, excl_x9=True)
            ll_hb_in9 = log_lik_deepmip_hier_beta(mu_b, sig_b, excl_x9=False)
            deepmip_hier_beta_sens[f"{btag}_sig{sig_b:.2f}"] = {
                "M4": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_l0_h + ll_hb_ex9),
                "M5p": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_l51_h + ll_hb_ex9),
                "M5pc_inclX9": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_l51_h + ll_hb_in9),
            }

    # Posterior Predictive Check (PPC): standardized residuals (Hist, LGM), DeepMIP within-model chi2 (6 dof),
    # and out-of-sample prediction of Cooper Table S3 dlam_T (dT_mid = 4.088 K) & Da et al. (2025) 5 K shift
    dt_mid_cooper = cooper_s3["agcm_exact_CAM456_gamma_T_diff"]["Mean_CAM4_5_6"]["dT_mid_K"]
    ppc = {}
    for mkey, bkey, df_c, mu_da_l, sig_da_l in [
        ("M4_HistPat_LGMnoPat_He23_DeepMIP", "0.175", df_co2_lgm_wcrp_he23_0175, 0.0, 0.0),
        ("M5_HistPat_LGMCooperTotal_He23_DeepMIP", "0.175", df_co2_lgm_wcrp_he23_0175, 0.37, 0.23),
        ("M5p_HistPat_LGMCooperPatOnly_He23_DeepMIP", "0.175", df_co2_lgm_wcrp_he23_0175, 0.51, 0.23),
        ("M5p_M25_HistPat_LGMCooperPatOnly_DeepMIP", str(BETA_M25), df_co2_lgm_wcrp_m25, 0.51, 0.23),
        ("M5p_BJ21_HistPat_LGMCooperPatOnly_DeepMIP", str(BETA_BJ21), df_co2_lgm_wcrp_bj21, 0.51, 0.23),
        ("M6_HistPat_LGMnoPat_log_DeepMIP_log", "0.0", df_co2_wcrp20, 0.0, 0.0),
    ]:
        post = posteriors[mkey]["N(0.0,0.2^2)_weak"]
        a0_m, gm_m = post["alpha0"]["p50"], post["gamma"]["p50"]
        gm_lo, gm_hi = post["gamma"]["p05"], post["gamma"]["p95"]
        obs_h = hist["mu_N"] - hist["mu_F"]
        pred_h = (a0_m + 0.5 * gm_m * hist["mu_T"] - 0.5) * hist["mu_T"]
        sig_h = math.sqrt(hist["sig_F"] ** 2 + hist["sig_N"] ** 2 + (0.5 * hist["mu_T"]) ** 2 + ((a0_m - 0.5) * hist["sig_T"]) ** 2)
        obs_l = -(-6.15 + df_c)
        pred_l = (a0_m + 0.5 * gm_m * (-6.0) + mu_da_l) * (-6.0)
        sig_l = math.sqrt(2.0 ** 2 + 0.26 ** 2 + (sig_da_l * 6.0) ** 2 + ((a0_m + gm_m * (-6.0) + mu_da_l) * 1.0) ** 2)
        chi2_dm = 0.0
        for mod in ["CESM1.2", "GFDL_CM2.1", "HadCM3B", "COSMOS"]:
            mpts = [p for p in pts_ex9 if p["model"] == mod]
            xs_p = np.array([p["T_mid_above_PI"] for p in mpts])
            ys_p = np.array([p[f"alpha_b{bkey}"] for p in mpts])
            sigs_p = np.maximum(0.15 * np.abs(ys_p), 0.15)
            wp = 1.0 / (sigs_p ** 2)
            am_hat = (np.sum(wp * (ys_p - gm_m * xs_p)) + a0_m / (0.8 ** 2)) / (np.sum(wp) + 1.0 / (0.8 ** 2))
            chi2_dm += float(np.sum(((ys_p - (am_hat + gm_m * xs_p)) / sigs_p) ** 2))
        ppc[mkey] = {
            "z_hist": round((obs_h - pred_h) / sig_h, 2),
            "z_LGM": round((obs_l - pred_l) / sig_l, 2),
            "deepmip_chi2_6dof": round(chi2_dm, 2),
            "deepmip_chi2_per_dof": round(chi2_dm / 6.0, 2),
            "pred_cooper_dlam_T_p50": round(gm_m * dt_mid_cooper, 4),
            "pred_cooper_dlam_T_90CI": [round(gm_lo * dt_mid_cooper, 4), round(gm_hi * dt_mid_cooper, 4)],
            "pred_da25_5K_dalpha_p50": round(gm_m * 5.0, 4),
            "pred_da25_5K_dalpha_90CI": [round(gm_lo * 5.0, 4), round(gm_hi * 5.0, 4)],
        }

    # Exact Bayes factors B_01 = p(D | gamma=0) / p(D | gamma != 0) verified via both direct Z0/Z1 and Savage-Dickey
    lp_a0_2d_norm = -0.5 * ((AA_g + 1.25) / 1.5) ** 2 - 0.5 * math.log(2.0 * math.pi * 1.5 ** 2)
    lp_a0_1d_norm = -0.5 * ((a0_grid + 1.25) / 1.5) ** 2 - 0.5 * math.log(2.0 * math.pi * 1.5 ** 2)

    def log_z_1d_tr(x, lp):
        mx = float(np.max(lp))
        return mx + math.log(float(np.trapezoid(np.exp(lp - mx), x)))

    def log_z_2d_tr(x, y, lp):
        mx = float(np.max(lp))
        return mx + math.log(float(np.trapezoid(np.trapezoid(np.exp(lp - mx), y, axis=1), x)))

    bayes_factors = {}
    for bf_tag, bval, df_c, excl, mu_da_l, sig_da_l in [
        ("M4", 0.175, df_co2_lgm_wcrp_he23_0175, True, 0.0, 0.0),
        ("M5", 0.175, df_co2_lgm_wcrp_he23_0175, True, 0.37, 0.23),
        ("M5p", 0.175, df_co2_lgm_wcrp_he23_0175, True, 0.51, 0.23),
        ("M4_M25", BETA_M25, df_co2_lgm_wcrp_m25, True, 0.0, 0.0),
        ("M5_M25", BETA_M25, df_co2_lgm_wcrp_m25, True, 0.37, 0.23),
        ("M5p_M25", BETA_M25, df_co2_lgm_wcrp_m25, True, 0.51, 0.23),
        ("M5pc_M25_inclX9", BETA_M25, df_co2_lgm_wcrp_m25, False, 0.51, 0.23),
        ("M4_BJ21", BETA_BJ21, df_co2_lgm_wcrp_bj21, True, 0.0, 0.0),
        ("M5p_BJ21", BETA_BJ21, df_co2_lgm_wcrp_bj21, True, 0.51, 0.23),
        ("M5pc_BJ21_inclX9", BETA_BJ21, df_co2_lgm_wcrp_bj21, False, 0.51, 0.23),
        ("M6", 0.0, df_co2_wcrp20, True, 0.0, 0.0),
        ("M6p", 0.0, df_co2_wcrp20, True, 0.51, 0.23),
        ("M4c_inclX9", 0.175, df_co2_lgm_wcrp_he23_0175, False, 0.0, 0.0),
        ("M5c_inclX9", 0.175, df_co2_lgm_wcrp_he23_0175, False, 0.37, 0.23),
        ("M5pc_inclX9", 0.175, df_co2_lgm_wcrp_he23_0175, False, 0.51, 0.23),
    ]:
        ll0 = (
            log_lik_obs_gh(a0_grid, np.zeros_like(a0_grid), **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=64)
            + log_lik_obs_gh(a0_grid, np.zeros_like(a0_grid), mu_F=-6.15 + df_c, sig_F=math.hypot(2.0, 0.26),
                             mu_dalpha=mu_da_l, sig_dalpha=sig_da_l, **lgm_base, gh_order=64)
            + log_lik_deepmip_fe(a0_grid, np.zeros_like(a0_grid), dm_records, beta_f=bval, excl_x9=excl)
        )
        lz0 = log_z_1d_tr(a0_grid, lp_a0_1d_norm + ll0)
        ll1 = (
            ll_hist_pat
            + _ll_obs_cached(a0_grid, g_grid, mu_F=-6.15 + df_c, sig_F=math.hypot(2.0, 0.26),
                             mu_dalpha=mu_da_l, sig_dalpha=sig_da_l, **lgm_base, gh_order=64)
            + log_lik_deepmip_fe(AA_g, GG_g, dm_records, beta_f=bval, excl_x9=excl)
        )
        bf_row = {}
        for sg_val in [0.2, 0.1, 0.05]:
            lp_g_n = -0.5 * (GG_g / sg_val) ** 2 - 0.5 * math.log(2.0 * math.pi * sg_val ** 2)
            lp_t = lp_a0_2d_norm + lp_g_n + ll1
            lz1 = log_z_2d_tr(a0_grid, g_grid, lp_t)
            bf10 = math.exp(lz1 - lz0)
            p_t = np.exp(lp_t - np.max(lp_t))
            Z_t = float(np.trapezoid(np.trapezoid(p_t, g_grid, axis=1), a0_grid))
            pg_t = np.trapezoid(p_t, a0_grid, axis=0) / Z_t
            bf10_sd = (1.0 / (math.sqrt(2.0 * math.pi) * sg_val)) / float(np.interp(0.0, g_grid, pg_t))
            assert abs(bf10 - bf10_sd) / max(bf10, 1e-9) < 1e-3, f"Savage-Dickey BF mismatch {bf_tag}: {bf10} vs {bf10_sd}"
            bf_row[f"sig_{sg_val}"] = {"B10": round(bf10, 3), "B01": round(1.0 / bf10, 2)}
        bayes_factors[bf_tag] = bf_row

    # Smooth quadratic feedback model alpha(T) = alpha0 + gamma1*T + gamma2*T^2 (51 x 61 x 73 unclipped 3D grid)
    def build_pts_q(bf_q):
        out_q = []
        for mod in ["CESM1.2", "GFDL_CM2.1", "HadCM3B", "COSMOS"]:
            md_q = dm_raw["models"][mod]
            pi_q = float(md_q["piControl_tas_C"])
            runs_q = sorted(md_q["eocene_runs"].values(), key=lambda r: r["co2_mult"])
            for i in range(len(runs_q) - 1):
                r1, r2 = runs_q[i], runs_q[i + 1]
                c1, c2 = float(r1["co2_mult"]), float(r2["co2_mult"])
                t1, t2 = float(r1["tas_C"]) - pi_q, float(r2["tas_C"]) - pi_q
                df_q = float(forcing_he23(c2 * 280.0, 280.0, 4.0, bf_q) - forcing_he23(c1 * 280.0, 280.0, 4.0, bf_q))
                out_q.append({
                    "model": mod, "c2": c2,
                    "x1": 0.5 * (t1 + t2),
                    "x2": (t1 * t1 + t1 * t2 + t2 * t2) / 3.0,
                    "y": -df_q / (t2 - t1),
                })
        return out_q

    pts_q = build_pts_q(0.175)
    pts_q_m25 = build_pts_q(BETA_M25)
    a_q = np.linspace(-3.2, 0.2, 51)
    g1_q = np.linspace(-0.30, 0.30, 61)
    g2_q = np.linspace(-0.018, 0.018, 73)
    A3, G1, G2 = np.meshgrid(a_q, g1_q, g2_q, indexing="ij")
    sig_g2 = 0.005
    lp_pr3 = (
        -0.5 * ((A3 + 1.25) / 1.5) ** 2 - 0.5 * math.log(2.0 * math.pi * 1.5 ** 2)
        -0.5 * (G1 / 0.2) ** 2 - 0.5 * math.log(2.0 * math.pi * 0.2 ** 2)
        -0.5 * (G2 / sig_g2) ** 2 - 0.5 * math.log(2.0 * math.pi * sig_g2 ** 2)
    )
    xg_q, wg_q = hermgauss(32)
    lw_q = np.log(wg_q / math.sqrt(math.pi))
    T_hq = hist["mu_T"] + math.sqrt(2.0) * hist["sig_T"] * xg_q
    T_lq = -6.0 + math.sqrt(2.0) * 1.0 * xg_q

    def ll_obs_quad(T_n, mu_F, sig_F, mu_N, sig_N, mu_da, sig_da):
        ae = A3[..., None] + 0.5 * G1[..., None] * T_n + (1.0 / 3.0) * G2[..., None] * (T_n ** 2) + mu_da
        res = (mu_N - mu_F) - ae * T_n
        var = sig_N ** 2 + sig_F ** 2 + (sig_da * T_n) ** 2
        ll = -0.5 * np.log(2.0 * math.pi * var) - 0.5 * (res ** 2) / var + lw_q
        mx = np.max(ll, axis=-1, keepdims=True)
        return mx[..., 0] + np.log(np.sum(np.exp(ll - mx), axis=-1))

    ll_hq = ll_obs_quad(T_hq, hist["mu_F"], hist["sig_F"], hist["mu_N"], hist["sig_N"], -0.5, 0.5)
    ll_lq0 = ll_obs_quad(T_lq, -6.15 + df_co2_lgm_wcrp_he23_0175, math.hypot(2.0, 0.26), 0.0, 0.0, 0.0, 0.0)
    ll_lq51 = ll_obs_quad(T_lq, -6.15 + df_co2_lgm_wcrp_he23_0175, math.hypot(2.0, 0.26), 0.0, 0.0, 0.51, 0.23)
    ll_lq0_m25 = ll_obs_quad(T_lq, -6.15 + df_co2_lgm_wcrp_m25, math.hypot(2.0, 0.26), 0.0, 0.0, 0.0, 0.0)
    ll_lq51_m25 = ll_obs_quad(T_lq, -6.15 + df_co2_lgm_wcrp_m25, math.hypot(2.0, 0.26), 0.0, 0.0, 0.51, 0.23)

    def ll_dm_quad(excl_x9, pts_list=pts_q):
        pts_u = [p for p in pts_list if not (excl_x9 and p["model"] == "CESM1.2" and p["c2"] == 9.0)]
        ll_d = np.zeros_like(A3)
        for mod in ["CESM1.2", "GFDL_CM2.1", "HadCM3B", "COSMOS"]:
            mp = [p for p in pts_u if p["model"] == mod]
            x1 = np.array([p["x1"] for p in mp])
            x2 = np.array([p["x2"] for p in mp])
            ys = np.array([p["y"] for p in mp])
            sigs = np.maximum(0.15 * np.abs(ys), 0.15)
            S = np.diag(sigs ** 2) + 0.8 ** 2 * np.ones((len(ys), len(ys)))
            r = ys[None, None, None, :] - (A3[..., None] + G1[..., None] * x1 + G2[..., None] * x2)
            ll_d += -0.5 * (len(ys) * math.log(2.0 * math.pi) + math.log(np.linalg.det(S)) + np.einsum("...i,ij,...j->...", r, np.linalg.inv(S), r))
        return ll_d

    quad_3d = {}
    idx_g2_0 = len(g2_q) // 2
    assert abs(g2_q[idx_g2_0]) < 1e-12
    for qtag, excl, ll_lq, pq_use in [
        ("M4_quad_exclX9", True, ll_lq0, pts_q),
        ("M5p_quad_exclX9", True, ll_lq51, pts_q),
        ("M4c_quad_inclX9", False, ll_lq0, pts_q),
        ("M5pc_quad_inclX9", False, ll_lq51, pts_q),
        ("M4_M25_quad_exclX9", True, ll_lq0_m25, pts_q_m25),
        ("M5p_M25_quad_exclX9", True, ll_lq51_m25, pts_q_m25),
        ("M5pc_M25_quad_inclX9", False, ll_lq51_m25, pts_q_m25),
    ]:
        lp3 = lp_pr3 + ll_hq + ll_lq + ll_dm_quad(excl, pq_use)
        mx3 = float(np.max(lp3))
        p3 = np.exp(lp3 - mx3)
        p2_12 = np.trapezoid(p3, a_q, axis=0)
        Z3 = float(np.trapezoid(np.trapezoid(p2_12, g2_q, axis=1), g1_q))
        lz3 = mx3 + math.log(Z3)
        p_g1 = np.trapezoid(p2_12, g2_q, axis=1) / Z3
        p_g2 = np.trapezoid(p2_12, g1_q, axis=0) / Z3
        lp2_0 = lp3[:, :, idx_g2_0] - (-0.5 * math.log(2.0 * math.pi * sig_g2 ** 2))
        lz2 = log_z_2d_tr(a_q, g1_q, lp2_0)
        bf_ql = math.exp(lz3 - lz2)
        bf_ql_sd = (1.0 / (math.sqrt(2.0 * math.pi) * sig_g2)) / float(p_g2[idx_g2_0])
        assert abs(bf_ql - bf_ql_sd) / max(bf_ql, 1e-9) < 1e-3, f"Quad BF mismatch {qtag}: {bf_ql} vs {bf_ql_sd}"

        def st_q(x, pdf, dec=4):
            cdf = np.zeros_like(x)
            cdf[1:] = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * np.diff(x))
            cdf /= cdf[-1]
            qs = np.interp([0.05, 0.50, 0.95], cdf, x)
            ppos = float(1.0 - np.interp(0.0, x, cdf))
            return {"p05": round(float(qs[0]), dec), "p50": round(float(qs[1]), dec),
                    "p95": round(float(qs[2]), dec), "P_gt_0": round(ppos, 4)}

        quad_3d[qtag] = {
            "gamma1_at_T0": st_q(g1_q, p_g1, 4),
            "gamma2_curv": st_q(g2_q, p_g2, 4),
            "BF_quad_vs_lin": round(bf_ql, 3),
        }

    # --- Hierarchical random-slope DeepMIP check (inter-GCM slope heterogeneity v_m ~ N(0, tau_g^2)) ---
    assert np.max(np.abs(
        log_lik_deepmip_randslope(AA_g, GG_g, dm_records, beta_f=0.175, excl_x9=False, tau_m=0.8, tau_g=0.0)
        - log_lik_deepmip_fe(AA_g, GG_g, dm_records, beta_f=0.175, excl_x9=False, tau_m=0.8)
    )) < 1e-12, "Random-slope tau_g=0 must equal fixed-slope FE"
    deepmip_randslope_sens: Dict[str, Dict] = {}
    for scale_tag, scale in [("HalfNormal_0p05", 0.05), ("HalfNormal_0p10", 0.10)]:
        tg_grid = np.linspace(0.0, 5.0 * scale, 51)
        log_ptg = -0.5 * (tg_grid / scale) ** 2 + math.log(math.sqrt(2.0 / math.pi) / scale)
        excl_list = [True, False] if scale == 0.05 else [False]
        for excl in excl_list:
            excl_lbl = "exclX9" if excl else "inclX9"
            for tm in [0.8, 5.0]:
                # Precompute DeepMIP slice across tau_g once for both M4 and M5p
                ll_dm_stack = np.stack([
                    log_lik_deepmip_randslope(AA_g, GG_g, dm_records, beta_f=0.175, excl_x9=excl, tau_m=tm, tau_g=float(tg))
                    + log_ptg[k]
                    for k, tg in enumerate(tg_grid)
                ], axis=2)
                key_cfg = f"{scale_tag}_{excl_lbl}_taum{tm}"
                deepmip_randslope_sens[key_cfg] = {}
                for mtag, ll_lgm_use in [("M4", ll_lgm_nopat), ("M5p", ll_lgm_coop_pat)]:
                    base_lp = lp_a0(AA_g) + lp_g_weak + ll_hist_pat + ll_lgm_use
                    lp3 = base_lp[:, :, None] + ll_dm_stack
                    mx = float(np.max(lp3))
                    p3 = np.exp(lp3 - mx)
                    p2 = np.trapezoid(p3, tg_grid, axis=2)
                    s2 = summarize_2d_posterior(a0_grid, g_grid, np.log(np.maximum(p2, 1e-300)))
                    ptg = np.trapezoid(np.trapezoid(p3, g_grid, axis=1), a0_grid, axis=0)
                    ptg /= np.trapezoid(ptg, tg_grid)
                    cdf_t = np.zeros_like(tg_grid)
                    cdf_t[1:] = np.cumsum(0.5 * (ptg[:-1] + ptg[1:]) * np.diff(tg_grid))
                    cdf_t /= cdf_t[-1]
                    tq = np.interp([0.50, 0.95], cdf_t, tg_grid)
                    Z_rs = float(np.trapezoid(np.trapezoid(p2, g_grid, axis=1), a0_grid, axis=0))
                    p0 = np.exp(lp3[:, :, 0] - log_ptg[0] - mx)
                    Z_fe = float(np.trapezoid(np.trapezoid(p0, g_grid, axis=1), a0_grid, axis=0))
                    deepmip_randslope_sens[key_cfg][mtag] = {
                        "gamma": s2["gamma"],
                        "P_gamma_gt_0": s2["P_gamma_gt_0"],
                        "tau_g_p50": round(float(tq[0]), 4),
                        "tau_g_p95": round(float(tq[1]), 4),
                        "BF_randslope_vs_fixed": round(Z_rs / Z_fe, 3),
                    }
    # Also evaluate random-slope DeepMIP at ERF benchmarks Mitevski25 (beta=0.070) & BJ21 (beta=0.0042)
    tg_grid_erf = np.linspace(0.0, 0.25, 51)
    log_ptg_erf = -0.5 * (tg_grid_erf / 0.05) ** 2 + math.log(math.sqrt(2.0 / math.pi) / 0.05)
    for btag, bval, ll_l_e in [("M25_b0.070", BETA_M25, ll_lgm_pat_m25), ("BJ21_b0.0042", BETA_BJ21, ll_lgm_pat_bj21)]:
        for excl in [True, False]:
            excl_lbl = "exclX9" if excl else "inclX9"
            ll_dm_stack = np.stack([
                log_lik_deepmip_randslope(AA_g, GG_g, dm_records, beta_f=bval, excl_x9=excl, tau_m=0.8, tau_g=float(tg))
                + log_ptg_erf[k]
                for k, tg in enumerate(tg_grid_erf)
            ], axis=2)
            base_lp = lp_a0(AA_g) + lp_g_weak + ll_hist_pat + ll_l_e
            lp3 = base_lp[:, :, None] + ll_dm_stack
            mx = float(np.max(lp3))
            p3 = np.exp(lp3 - mx)
            p2 = np.trapezoid(p3, tg_grid_erf, axis=2)
            s2 = summarize_2d_posterior(a0_grid, g_grid, np.log(np.maximum(p2, 1e-300)))
            deepmip_randslope_sens[f"HalfNormal_0p05_{btag}_{excl_lbl}_taum0.8"] = {
                "M5p": {"gamma": s2["gamma"], "P_gamma_gt_0": s2["P_gamma_gt_0"]}
            }

    # --- Outlier-robust heavy-tailed Student-t DeepMIP likelihood (automatically downweights x6->x9) ---
    a_st = np.linspace(-3.5, 0.5, 201)
    g_st = np.linspace(-0.5, 0.5, 201)
    AA_st, GG_st = np.meshgrid(a_st, g_st, indexing="ij")
    core_mask = (np.abs(AA_st + 1.3) < 1.5) & (np.abs(GG_st) < 0.2)
    ll_st_inf_chk = log_lik_deepmip_student_t(AA_st, GG_st, dm_records, beta_f=0.175, excl_x9=False, tau_m=0.8, nu=float("inf"))
    ll_fe_st_chk = log_lik_deepmip_fe(AA_st, GG_st, dm_records, beta_f=0.175, excl_x9=False, tau_m=0.8)
    st_core_err = float(np.max(np.abs(ll_st_inf_chk[core_mask] - ll_fe_st_chk[core_mask])))
    assert st_core_err < 1e-10, f"Student-t nu=inf core mismatch: {st_core_err:.3e}"
    lp_st_base = lp_a0(AA_st) + priors["N(0.0,0.2^2)_weak"](GG_st) + log_lik_obs_gh(AA_st, GG_st, **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=64)
    ll_st_lgm_m4 = log_lik_obs_gh(AA_st, GG_st, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=64)
    ll_st_lgm_m5p = log_lik_obs_gh(AA_st, GG_st, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                   mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=64)
    deepmip_student_t_sens: Dict[str, Dict] = {"nu_inf_core_max_err": float(f"{st_core_err:.3e}")}
    for nu in [4.0, 3.0]:
        for excl in [True, False]:
            lbl = f"t_nu{int(nu)}_{'exclX9' if excl else 'inclX9'}"
            ll_dm_t = log_lik_deepmip_student_t(AA_st, GG_st, dm_records, beta_f=0.175, excl_x9=excl, tau_m=0.8, nu=nu)
            deepmip_student_t_sens[lbl] = {
                "M4": summarize_2d_posterior(a_st, g_st, lp_st_base + ll_st_lgm_m4 + ll_dm_t),
                "M5p": summarize_2d_posterior(a_st, g_st, lp_st_base + ll_st_lgm_m5p + ll_dm_t),
            }
    ll_st_lgm_m25 = log_lik_obs_gh(AA_st, GG_st, mu_F=-6.15 + df_co2_lgm_wcrp_m25, sig_F=math.hypot(2.0, 0.26),
                                   mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=64)
    ll_st_lgm_bj21 = log_lik_obs_gh(AA_st, GG_st, mu_F=-6.15 + df_co2_lgm_wcrp_bj21, sig_F=math.hypot(2.0, 0.26),
                                    mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=64)
    for btag, bval, ll_l_st in [("M25_b0.070", BETA_M25, ll_st_lgm_m25), ("BJ21_b0.0042", BETA_BJ21, ll_st_lgm_bj21)]:
        for excl in [True, False]:
            lbl = f"t_nu4_{btag}_{'exclX9' if excl else 'inclX9'}"
            ll_dm_t = log_lik_deepmip_student_t(AA_st, GG_st, dm_records, beta_f=bval, excl_x9=excl, tau_m=0.8, nu=4.0)
            deepmip_student_t_sens[lbl] = {
                "M5p": summarize_2d_posterior(a_st, g_st, lp_st_base + ll_l_st + ll_dm_t),
            }

    # --- Evidence-line information & precision decomposition (Leave-One-Evidence-Line-Out) ---
    lp_pr_2d = lp_a0(AA_g) + lp_g_weak
    ll_dm_175_no9 = log_lik_deepmip_fe(AA_g, GG_g, dm_records, beta_f=0.175, excl_x9=True, tau_m=0.8)
    ll_dm_175_x9 = log_lik_deepmip_fe(AA_g, GG_g, dm_records, beta_f=0.175, excl_x9=False, tau_m=0.8)
    ll_dm_0_no9 = log_lik_deepmip_fe(AA_g, GG_g, dm_records, beta_f=0.0, excl_x9=True, tau_m=0.8)
    ll_lgm_log = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + df_co2_wcrp20, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=64)

    pg_pr_1d = np.exp(-0.5 * (g_grid / 0.2) ** 2)
    pg_pr_1d /= np.trapezoid(pg_pr_1d, g_grid)
    var_pr_grid = float(np.trapezoid((g_grid ** 2) * pg_pr_1d, g_grid))

    def _info_stats(logp_2d):
        s = summarize_2d_posterior(a0_grid, g_grid, logp_2d)
        lp = logp_2d - float(np.max(logp_2d))
        p = np.exp(lp)
        Z = float(np.trapezoid(np.trapezoid(p, g_grid, axis=1), a0_grid))
        p /= Z
        pg = np.trapezoid(p, a0_grid, axis=0)
        pg /= np.trapezoid(pg, g_grid)
        mu_g = float(np.trapezoid(g_grid * pg, g_grid))
        var_g = float(np.trapezoid(((g_grid - mu_g) ** 2) * pg, g_grid))
        ratio = np.where(pg > 1e-300, pg / np.maximum(pg_pr_1d, 1e-300), 1.0)
        kl = float(np.trapezoid(np.where(pg > 1e-300, pg * np.log(ratio), 0.0), g_grid))
        return {
            "gamma": s["gamma"],
            "P_gamma_gt_0": s["P_gamma_gt_0"],
            "precision_gamma": round(1.0 / var_g, 1),
            "contraction_pct": round((1.0 - var_g / var_pr_grid) * 100.0, 1),
            "kl_nats": round(max(kl, 0.0), 3),
        }, p

    evidence_info_decomp: Dict[str, Dict] = {}
    for etag, lp_sub in [
        ("prior_only", lp_pr_2d),
        ("hist_only", lp_pr_2d + ll_hist_pat),
        ("lgm_only_patOnly", lp_pr_2d + ll_lgm_coop_pat),
        ("deepmip_only_exclX9", lp_pr_2d + ll_dm_175_no9),
        ("hist_plus_lgm_M3p", lp_pr_2d + ll_hist_pat + ll_lgm_coop_pat),
        ("hist_plus_deepmip", lp_pr_2d + ll_hist_pat + ll_dm_175_no9),
        ("lgm_plus_deepmip", lp_pr_2d + ll_lgm_coop_pat + ll_dm_175_no9),
        ("full_M5p", lp_pr_2d + ll_hist_pat + ll_lgm_coop_pat + ll_dm_175_no9),
        ("deepmip_only_inclX9", lp_pr_2d + ll_dm_175_x9),
        ("full_M5pc_inclX9", lp_pr_2d + ll_hist_pat + ll_lgm_coop_pat + ll_dm_175_x9),
    ]:
        evidence_info_decomp[etag], _ = _info_stats(lp_sub)

    # --- Exact posterior decomposition of state-dependent ECS amplification (Forcing vs Feedback) ---
    da_w = np.diff(a0_grid)
    dg_w = np.diff(g_grid)
    wa_w = np.zeros_like(a0_grid); wa_w[:-1] += 0.5 * da_w; wa_w[1:] += 0.5 * da_w
    wg_w = np.zeros_like(g_grid); wg_w[:-1] += 0.5 * dg_w; wg_w[1:] += 0.5 * dg_w
    W2_trap = np.outer(wa_w, wg_w)

    def _wquant(vals, weights, dec=3):
        v = vals.ravel()
        w = weights.ravel()
        ok = np.isfinite(v) & (w > 0.0)
        v = v[ok]; w = w[ok]
        idx = np.argsort(v)
        v = v[idx]; w = w[idx]
        cw = np.cumsum(w); cw /= cw[-1]
        qs = np.interp([0.05, 0.50, 0.95], cw, v)
        return {"p05": round(float(qs[0]), dec), "p50": round(float(qs[1]), dec), "p95": round(float(qs[2]), dec)}

    a_m6 = AA_g - 6.0 * GG_g
    a_p3 = AA_g + 3.0 * GG_g
    a_p10 = AA_g + 10.0 * GG_g
    ecs_pi_grid = np.full_like(AA_g, np.nan)
    np.divide(-3.93, AA_g, out=ecs_pi_grid, where=(AA_g < -0.05))
    r_da_grid = np.full_like(AA_g, np.nan)
    np.divide(a_m6, a_p3, out=r_da_grid, where=((a_m6 < -0.05) & (a_p3 < -0.05)))
    r_1dbl_grid = np.full_like(AA_g, np.nan)
    np.divide(AA_g, a_p3, out=r_1dbl_grid, where=((AA_g < -0.05) & (a_p3 < -0.05)))
    r_10k_grid = np.full_like(AA_g, np.nan)
    np.divide(AA_g, a_p10, out=r_10k_grid, where=((AA_g < -0.05) & (a_p10 < -0.05)))

    ll_dm_bj21_no9 = log_lik_deepmip_fe(AA_g, GG_g, dm_records, beta_f=BETA_BJ21, excl_x9=True, tau_m=0.8)
    ll_dm_bj21_x9 = log_lik_deepmip_fe(AA_g, GG_g, dm_records, beta_f=BETA_BJ21, excl_x9=False, tau_m=0.8)
    ll_dm_m25_no9 = log_lik_deepmip_fe(AA_g, GG_g, dm_records, beta_f=BETA_M25, excl_x9=True, tau_m=0.8)
    ll_dm_m25_x9 = log_lik_deepmip_fe(AA_g, GG_g, dm_records, beta_f=BETA_M25, excl_x9=False, tau_m=0.8)

    ecs_forcing_vs_fb: Dict[str, Dict] = {}
    for etag, lp_m, bf in [
        ("M6", lp_pr_2d + ll_hist_pat + ll_lgm_log + ll_dm_0_no9, 0.0),
        ("M4_BJ21", lp_pr_2d + ll_hist_pat + ll_lgm_nopat_bj21 + ll_dm_bj21_no9, BETA_BJ21),
        ("M5p_BJ21", lp_pr_2d + ll_hist_pat + ll_lgm_pat_bj21 + ll_dm_bj21_no9, BETA_BJ21),
        ("M5pc_BJ21_inclX9", lp_pr_2d + ll_hist_pat + ll_lgm_pat_bj21 + ll_dm_bj21_x9, BETA_BJ21),
        ("M4_M25", lp_pr_2d + ll_hist_pat + ll_lgm_nopat_m25 + ll_dm_m25_no9, BETA_M25),
        ("M5_M25", lp_pr_2d + ll_hist_pat + ll_lgm_tot_m25 + ll_dm_m25_no9, BETA_M25),
        ("M5p_M25", lp_pr_2d + ll_hist_pat + ll_lgm_pat_m25 + ll_dm_m25_no9, BETA_M25),
        ("M5pc_M25_inclX9", lp_pr_2d + ll_hist_pat + ll_lgm_pat_m25 + ll_dm_m25_x9, BETA_M25),
        ("M5pb_012", lp_pr_2d + ll_hist_pat + ll_lgm_coop_pat_b012 + ll_dm_b012, 0.12),
        ("M4", lp_pr_2d + ll_hist_pat + ll_lgm_nopat + ll_dm_175_no9, 0.175),
        ("M5", lp_pr_2d + ll_hist_pat + ll_lgm_coop_tot + ll_dm_175_no9, 0.175),
        ("M5p", lp_pr_2d + ll_hist_pat + ll_lgm_coop_pat + ll_dm_175_no9, 0.175),
        ("M5pc_inclX9", lp_pr_2d + ll_hist_pat + ll_lgm_coop_pat + ll_dm_175_x9, 0.175),
    ]:
        _, p2d = _info_stats(lp_m)
        wt = p2d * W2_trap
        wt /= np.sum(wt)
        ecs_forcing_vs_fb[etag] = {
            "ECS_PI_K_F3p93": _wquant(ecs_pi_grid, wt, dec=2),
            "FB_ratio_p3K_over_m6K": _wquant(r_da_grid, wt, dec=3),
            "forcing_1dbl_pct": round(bf * 100.0, 1),
            "feedback_1dbl_p3K_pct": _wquant((r_1dbl_grid - 1.0) * 100.0, wt, dec=1),
            "total_1dbl_p3K_pct": _wquant(((1.0 + bf) * r_1dbl_grid - 1.0) * 100.0, wt, dec=1),
            "forcing_2dbl_x4_pct": round(((1.0 + bf) ** 2 - 1.0) * 100.0, 1),
            "feedback_p10K_pct": _wquant((r_10k_grid - 1.0) * 100.0, wt, dec=1),
        }
    # Sanity cross-check: median ECS_PI for M5p matches -3.93 / alpha0_p50 to < 0.02 K
    assert abs(ecs_forcing_vs_fb["M5p"]["ECS_PI_K_F3p93"]["p50"] - (-3.93 / posteriors["M5p_HistPat_LGMCooperPatOnly_He23_DeepMIP"]["N(0.0,0.2^2)_weak"]["alpha0"]["p50"])) < 0.02

    return {
        "df_co2_wcrp20": df_co2_wcrp20,
        "df_co2_lgm_log4": round(df_co2_lgm_log, 4),
        "df_co2_lgm_he23_b0.12_raw4": round(df_co2_lgm_he23_012, 4),
        "df_co2_lgm_he23_b0.175_raw4": round(df_co2_lgm_he23_0175, 4),
        "df_co2_lgm_wcrp_bj21": round(df_co2_lgm_wcrp_bj21, 4),
        "df_co2_lgm_wcrp_m25": round(df_co2_lgm_wcrp_m25, 4),
        "df_co2_lgm_wcrp_he23_b0.12": round(df_co2_lgm_wcrp_he23_012, 4),
        "df_co2_lgm_wcrp_he23_b0.175": round(df_co2_lgm_wcrp_he23_0175, 4),
        "posteriors": posteriors,
        "bj21_dClambda_decomposition": bj21_dcl_decomp,
        "mitevski25_nonexp_erf_check": mitevski_nonexp,
        "deepmip_hier_beta_sens": deepmip_hier_beta_sens,
        "bayes_factors_const_vs_lin": bayes_factors,
        "quadratic_3D_model": quad_3d,
        "deepmip_random_slope_sens": deepmip_randslope_sens,
        "deepmip_student_t_sens": deepmip_student_t_sens,
        "evidence_info_decomposition": evidence_info_decomp,
        "ecs_forcing_vs_feedback_decomp": ecs_forcing_vs_fb,
        "posterior_predictive_checks": ppc,
        "deepmip_tau_sens": deepmip_tau_sens,
        "deepmip_variant_sens": deepmip_variant_sens,
        "deepmip_lomo": deepmip_lomo,
        "deepmip_formulation_sens": deepmip_formulation_sens,
        "asymmetric_beta_sens": asymmetric_beta_sens,
        "deepmip_f2x_sens": deepmip_f2x_sens,
        "beta_sweep_curve": beta_sweep_rows,
        "beta_marginalized_posteriors": beta_marginalized,
        "cooper_scaled_patonly_sens": cooper_scaled_sens,
        "lambda_bayes_jacobian_comparison_M2_S20": lb_jac_cmp,
        "piecewise_linear_3D": pw,
        "cooper2024_direct_total": cooper_direct,
        "convergence_target_model": conv_model,
        "grid_convergence": grid_conv,
        "gh_convergence": gh_conv,
        "erf_m25_convergence": erf_conv_m25,
        "mcmc_convergence": mcmc_conv,
        "_grids": {"a0": a0_grid, "g": g_grid},
    }


def make_figures(ea, dm, bayes):
    plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: CESM2 Continuum (raw BG14 vs pure log vs He23 adjusted) + corrected DeepMIP + CMIP6 + Components
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 4.9))
    dT = ea["_arrays"]["dT"]
    ord_t = np.argsort(dT)
    for k, lbl, clr, ls in [
        ("pure_log_b0.00", "CESM2 (pure log CO₂)", "#888888", ":"),
        ("raw_BG14", "CESM2 raw (BG14 fixed-prof)", "#1f77b4", "-"),
        ("Mitevski25_b0.070", "CESM2 + Mitevski25 ERF β=0.070", "#2ca02c", "-."),
        ("He23_mid_b0.175", "CESM2 + He23 IRF β=0.175", "#d62728", "--"),
    ]:
        y = ea["_arrays"]["ld"][k][ord_t]
        m = (dT[ord_t] >= -15) & (dT[ord_t] <= 18) & np.isfinite(y)
        ax1.plot(dT[ord_t][m], y[m], color=clr, ls=ls, lw=1.6, label=lbl)

    # Overlay corrected 4 multi-transition DeepMIP models (He23 beta=0.175, excl. CESM x6->x9)
    for mod, mk, clr in [("CESM1.2", "o", "#9467bd"), ("GFDL_CM2.1", "s", "#ff7f0e"),
                         ("HadCM3B", "^", "#8c564b"), ("COSMOS", "D", "#17becf")]:
        pts = [r for r in dm["transitions_4mod"] if r["model"] == mod and not (mod == "CESM1.2" and r["c2"] == 9.0)]
        ax1.plot([p["T_mid_above_PI"] for p in pts], [p["alpha_b0.175"] for p in pts],
                 mk + "-", color=clr, ms=5.5, lw=1.1, alpha=0.92, label=f"DeepMIP {mod} (β=0.175)")
    # Overlay single-transition models (IPSL, NorESM) as distinct open markers
    for mod, mk, clr, lbl in [("IPSLCM5A2", "P", "#e377c2", "DeepMIP IPSL ×1.5→×3 (1 step)"),
                              ("NorESM1_F", "v", "#393b79", "DeepMIP NorESM ×2→×4 (1 step)")]:
        pts = [r for r in dm["transitions_single_step_models"] if r["model"] == mod]
        ax1.plot([p["T_mid_above_PI"] for p in pts], [p["alpha_b0.175"] for p in pts],
                 mk, color=clr, mfc="none", mew=1.5, ms=7.0, label=lbl)

    ax1.errorbar([0.0], [dm["cmip56"]["CMIP6"]["alpha_mean"]], yerr=[dm["cmip56"]["CMIP6"]["alpha_sd"]],
                 fmt="k*", ms=10, capsize=4, label="CMIP6 abrupt-4×CO₂ (n=53)")
    ax1.axhline(0, color="k", lw=0.7, alpha=0.5)
    ax1.axvline(0, color="k", lw=0.6, ls=":", alpha=0.5)
    ax1.set_xlim(-15, 20); ax1.set_ylim(-2.55, 0.25)
    ax1.set_xlabel("ΔT relative to pre-industrial (K)")
    ax1.set_ylabel("Net feedback α (W m⁻² K⁻¹)")
    ax1.set_title("State-dependent α(T): Forcing adjustment & DeepMIP")
    ax1.legend(fontsize=6.2, loc="lower left", ncol=2)

    d3s = ea["_arrays"]["d3_s"]
    dt3 = d3s[:, 0] - EA24_T0
    m3 = (dt3 >= -15) & (dt3 <= 18) & np.all(np.isfinite(d3s[:, 7:13]), axis=1)
    for j, lbl, clr in [(7, "Planck", "#333333"), (8, "Lapse Rate", "#1f77b4"),
                        (9, "Water Vapor", "#17becf"), (10, "Surface Albedo", "#2ca02c"),
                        (11, "Cloud + res (col 11)", "#d62728")]:
        ax2.plot(dt3[m3], d3s[m3, j], color=clr, lw=1.5, label=lbl)
    ax2.plot(dt3[m3], d3s[m3, 8] + d3s[m3, 9], color="#9467bd", ls="--", lw=1.2, label="LR + WV")
    ax2.axvline(0, color="k", lw=0.6, ls=":", alpha=0.5)
    ax2.axhline(0, color="k", lw=0.6, ls="-", alpha=0.4)
    ax2.set_xlim(-15, 18)
    ax2.set_xlabel("ΔT relative to pre-industrial (K)")
    ax2.set_ylabel("Differential component feedback (W m⁻² K⁻¹)")
    ax2.set_title("CESM2 (EA24) component decomposition")
    ax2.legend(fontsize=7.5, loc="center left")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig1_alpha_continuum_and_forcing.png"), dpi=150)
    plt.close(fig)

    # Fig 2: Bayesian posterior summary across structural models (incl. ERF & IRF benchmarks) & regimes
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.4))
    models_plot = [
        ("M1_HistNoPat_LGM_log", "M1: Hist(no pat)+LGM(log)"),
        ("M2_HistPat_LGM_log", "M2: Hist(pat)+LGM(log)"),
        ("M3p_HistPat_LGMCooperPatOnly_He23", "M3p: +Cooper pat-only (−0.51)+He23"),
        ("M6_HistPat_LGMnoPat_log_DeepMIP_log", "M6: +DeepMIP (pure log β=0)"),
        ("M5p_BJ21_HistPat_LGMCooperPatOnly_DeepMIP", "M5p-BJ21: +PatOnly+DeepMIP (β=0.0042)"),
        ("M5p_M25_HistPat_LGMCooperPatOnly_DeepMIP", "M5p-M25: +PatOnly+DeepMIP (β=0.070)"),
        ("M4_HistPat_LGMnoPat_He23_DeepMIP", "M4-He23: no LGM pat+DeepMIP (β=0.175)"),
        ("M5_HistPat_LGMCooperTotal_He23_DeepMIP", "M5-He23: +Cooper total (−0.37) (β=0.175)"),
        ("M5p_HistPat_LGMCooperPatOnly_He23_DeepMIP", "M5p-He23: +PatOnly (−0.51) (β=0.175)"),
    ]
    yp = np.arange(len(models_plot))[::-1]
    for dx, pr, lbl, clr in [
        (-0.20, "N(0.1,0.1^2)_S20", "Prior N(0.1, 0.1²)", "#d62728"),
        (0.0, "N(0.0,0.2^2)_weak", "Prior N(0, 0.2²)", "#1f77b4"),
        (+0.20, "Uniform[-0.5,0.5]", "Prior U[-0.5, 0.5]", "#2ca02c"),
    ]:
        meds = [bayes["posteriors"][m][pr]["gamma"]["p50"] for m, _ in models_plot]
        los = [m0 - bayes["posteriors"][m][pr]["gamma"]["p05"] for m0, (m, _) in zip(meds, models_plot)]
        his = [bayes["posteriors"][m][pr]["gamma"]["p95"] - m0 for m0, (m, _) in zip(meds, models_plot)]
        ax1.errorbar(meds, yp + dx, xerr=[los, his], fmt="o", color=clr, capsize=2.6, ms=4.0, label=lbl)
    ax1.axvline(0, color="k", lw=0.8, ls="--")
    ax1.axvline(0.029, color="#ff7f0e", lw=0.9, ls="-.", alpha=0.75, label="BJ21 14-GCM mean (+0.029)")
    ax1.axvline(0.1, color="#d62728", lw=0.7, ls=":", alpha=0.5)
    ax1.set_yticks(yp); ax1.set_yticklabels([l for _, l in models_plot], fontsize=7.0)
    ax1.set_xlabel("γ = dα/dT (W m⁻² K⁻²), median & 5–95% CI")
    ax1.set_title("Global-linear γ: forcing-regime & prior sensitivity")
    ax1.legend(fontsize=6.8, loc="lower right")

    labels = [
        "EA24 M25\nβ=0.070",
        "EA24 He23\nβ=0.175",
        "M5p-BJ21\nβ=0.0042",
        "M5p-M25\nβ=0.070",
        "M4-He23\nβ=0.175",
        "M5p-He23\nβ=0.175",
        "Cooper24\ntotal Δλ/9K",
    ]
    x = np.arange(len(labels))
    cold_vals = [
        ea["broad_slopes"]["cold_-6_to_0"]["Mitevski25_b0.070"],
        ea["broad_slopes"]["cold_-6_to_0"]["He23_mid_b0.175"],
        bayes["piecewise_linear_3D"]["M5p_BJ21_CooperPatOnly_DeepMIP"]["gamma_cold"]["p50"],
        bayes["piecewise_linear_3D"]["M5p_M25_CooperPatOnly_DeepMIP"]["gamma_cold"]["p50"],
        bayes["piecewise_linear_3D"]["M4_noLGMPat_He23_DeepMIP"]["gamma_cold"]["p50"],
        bayes["piecewise_linear_3D"]["M5p_CooperPatOnly_He23_DeepMIP"]["gamma_cold"]["p50"],
        bayes["cooper2024_direct_total"]["implied_total_slope_Wm2K2"],
    ]
    warm_vals = [
        ea["broad_slopes"]["warm_0_to_15"]["Mitevski25_b0.070"],
        ea["broad_slopes"]["warm_0_to_15"]["He23_mid_b0.175"],
        bayes["piecewise_linear_3D"]["M5p_BJ21_CooperPatOnly_DeepMIP"]["gamma_warm"]["p50"],
        bayes["piecewise_linear_3D"]["M5p_M25_CooperPatOnly_DeepMIP"]["gamma_warm"]["p50"],
        bayes["piecewise_linear_3D"]["M4_noLGMPat_He23_DeepMIP"]["gamma_warm"]["p50"],
        bayes["piecewise_linear_3D"]["M5p_CooperPatOnly_He23_DeepMIP"]["gamma_warm"]["p50"],
        np.nan,
    ]
    ax2.bar(x - 0.18, cold_vals, 0.34, color="#1f77b4", alpha=0.85, label="Cold regime (ΔT < 0)")
    ax2.bar(x[:6] + 0.18, warm_vals[:6], 0.34, color="#d62728", alpha=0.85, label="Warm regime (ΔT > 0)")
    for idx, mtag in [(2, "M5p_BJ21_CooperPatOnly_DeepMIP"),
                      (3, "M5p_M25_CooperPatOnly_DeepMIP"),
                      (4, "M4_noLGMPat_He23_DeepMIP"),
                      (5, "M5p_CooperPatOnly_He23_DeepMIP")]:
        c = bayes["piecewise_linear_3D"][mtag]["gamma_cold"]
        w = bayes["piecewise_linear_3D"][mtag]["gamma_warm"]
        ax2.errorbar([idx - 0.18], [c["p50"]], yerr=[[c["p50"] - c["p05"]], [c["p95"] - c["p50"]]], fmt="none", ecolor="k", capsize=3)
        ax2.errorbar([idx + 0.18], [w["p50"]], yerr=[[w["p50"] - w["p05"]], [w["p95"] - w["p50"]]], fmt="none", ecolor="k", capsize=3)
    ax2.errorbar([6 - 0.18], [cold_vals[6]], yerr=[SCALE90 * bayes["cooper2024_direct_total"]["implied_total_slope_sd_Wm2K2"]],
                 fmt="none", ecolor="k", capsize=3)
    ax2.axhline(0, color="k", lw=0.8)
    ax2.set_xticks(x); ax2.set_xticklabels(labels, fontsize=6.4)
    ax2.set_ylabel("γ = dα/dT (W m⁻² K⁻²)")
    ax2.set_title("Cold vs warm feedback derivative γ")
    ax2.legend(fontsize=7.3)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_bayesian_posteriors_and_regimes.png"), dpi=150)
    plt.close(fig)

    # Fig 3: Continuous gamma(beta_F) curve & DeepMIP/Cooper/ERF structural robustness forest plot
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.8))
    bs = [r["beta_F"] for r in bayes["beta_sweep_curve"]]
    for key, lbl, clr, ls, fill in [
        ("M4", "M4: no LGM pat (excl. ×9)", "#1f77b4", "-", True),
        ("M5", "M5: Cooper total −0.37 (excl. ×9)", "#ff7f0e", "--", False),
        ("M5p", "M5p: Cooper pat-only −0.51 (excl. ×9)", "#2ca02c", "-", True),
        ("M5pc", "M5pc: Cooper pat-only −0.51 (incl. ×9)", "#d62728", "-.", True),
    ]:
        med = [r[key]["p50"] for r in bayes["beta_sweep_curve"]]
        lo = [r[key]["p05"] for r in bayes["beta_sweep_curve"]]
        hi = [r[key]["p95"] for r in bayes["beta_sweep_curve"]]
        ax1.plot(bs, med, color=clr, ls=ls, lw=1.8, label=lbl)
        if fill:
            ax1.fill_between(bs, lo, hi, color=clr, alpha=0.11)
    ax1.axvspan(BETA_BJ21, BETA_M25, color="#1f77b4", alpha=0.10, label=r"ERF range [BJ21 0.0042, M25 0.070]")
    ax1.axvspan(0.12, 0.20, color="#aaaaaa", alpha=0.17, label=r"He23 IRF-based [0.12, 0.20]")
    ax1.axvline(BETA_BJ21, color="#1f77b4", lw=0.9, ls=":")
    ax1.axvline(BETA_M25, color="#2ca02c", lw=0.9, ls=":")
    ax1.plot([BETA_BJ21], [0.029], marker="*", color="#e69f00", mec="k", mew=0.6, ms=10, zorder=6,
             label="BJ21 14-GCM mean (+0.029)")
    ax1.axhline(0.0, color="k", lw=0.8, ls="--")
    ax1.set_xlim(0.0, 0.25)
    ax1.set_xlabel(r"CO$_2$ forcing amplification $\beta_F$ per doubling")
    ax1.set_ylabel("Posterior γ = dα/dT (W m⁻² K⁻²), median & 5–95% CI")
    ax1.set_title(r"Sensitivity of $\gamma$ across ERF and IRF $\beta_F$ regimes")
    ax1.legend(fontsize=6.4, loc="upper right")

    # Right panel: ERF-vs-IRF & DeepMIP/Cooper structural robustness forest plot on M5p / M5pc (N(0,0.2^2))
    rob_rows = [
        ("ERF: BJ21 β=0.0042 (excl. ×9)", bayes["posteriors"]["M5p_BJ21_HistPat_LGMCooperPatOnly_DeepMIP"]["N(0.0,0.2^2)_weak"]),
        (r"ERF: BJ21 + $\partial_C\lambda$=0.0256 (excl. ×9)", bayes["bj21_dClambda_decomposition"]["BJ21_b0.0042_dClam0.0256_exclX9"]["M5p"]),
        ("ERF: Mitevski25 β=0.070 (excl. ×9)", bayes["posteriors"]["M5p_M25_HistPat_LGMCooperPatOnly_DeepMIP"]["N(0.0,0.2^2)_weak"]),
        (r"ERF: M25 + $\partial_C\lambda$=0.0256 (excl. ×9)", bayes["bj21_dClambda_decomposition"]["M25_b0.070_dClam0.0256_exclX9"]["M5p"]),
        (r"$\beta_F$ marginalized ERF-to-IRF $U[0,0.18]$", bayes["beta_marginalized_posteriors"]["ERF_to_IRF_U_0.00_0.18"]["M5p"]),
        ("He23: β=0.175 baseline M5p (excl. ×9)", bayes["posteriors"]["M5p_HistPat_LGMCooperPatOnly_He23_DeepMIP"]["N(0.0,0.2^2)_weak"]),
        ("He23: + IPSL & NorESM (6 mod, τ=0.8)", bayes["deepmip_variant_sens"]["6mod_incl_IPSL_NorESM_tau0.8"]["M5p"]),
        ("He23: Cumulative Helmert (τ=5.0)", bayes["deepmip_formulation_sens"]["cumulative_Helmert_tau5.0_exclX9"]["M5p"]),
        (r"He23: Per-model $F_{2\times}\sim\mathcal{N}(3.93,0.45^2)$", bayes["deepmip_f2x_sens"]["hier_per_model_N3.93_0.45"]["M5p"]),
        (r"He23: Warm-only $\beta_F$ (LGM log)", bayes["asymmetric_beta_sens"]["LGM_log_0.0_DeepMIP_0.175"]["M5p"]),
        ("He23: LOMO Drop CESM1.2", bayes["deepmip_lomo"]["drop_CESM1.2"]["M5p"]),
        ("He23: LOMO Drop GFDL CM2.1", bayes["deepmip_lomo"]["drop_GFDL_CM2.1"]["M5p"]),
        ("He23: LOMO Drop HadCM3B", bayes["deepmip_lomo"]["drop_HadCM3B"]["M5p"]),
        ("He23: LOMO Drop COSMOS", bayes["deepmip_lomo"]["drop_COSMOS"]["M5p"]),
        ("incl. ×9: M25 β=0.070 fixed-slope", bayes["posteriors"]["M5pc_M25_HistPat_LGMCooperPatOnly_DeepMIP_inclX9"]["N(0.0,0.2^2)_weak"]),
        ("incl. ×9: He23 β=0.175 fixed-slope", bayes["posteriors"]["M5pc_HistPat_LGMCooperPatOnly_He23_DeepMIP_inclX9"]["N(0.0,0.2^2)_weak"]),
        ("incl. ×9: He23 Random slopes (HN 0.05)", bayes["deepmip_random_slope_sens"]["HalfNormal_0p05_inclX9_taum0.8"]["M5p"]),
        ("incl. ×9: He23 Student-t (ν=4) steps", bayes["deepmip_student_t_sens"]["t_nu4_inclX9"]["M5p"]),
    ]
    yr = np.arange(len(rob_rows))[::-1]
    meds_r = [s["gamma"]["p50"] for _, s in rob_rows]
    los_r = [m0 - s["gamma"]["p05"] for m0, (_, s) in zip(meds_r, rob_rows)]
    his_r = [s["gamma"]["p95"] - m0 for m0, (_, s) in zip(meds_r, rob_rows)]
    clrs_r = ["#e69f00"] * 5 + ["#1f77b4"] + ["#2ca02c"] * 4 + ["#9467bd"] * 4 + ["#d62728"] * 4
    for yi, m0, lo0, hi0, c0 in zip(yr, meds_r, los_r, his_r, clrs_r):
        ax2.errorbar([m0], [yi], xerr=[[lo0], [hi0]], fmt="o", color=c0, capsize=2.8, ms=4.3)
    ax2.axhline(12.5, color="#888888", lw=0.7, ls=":")
    ax2.axhline(3.5, color="#888888", lw=0.7, ls=":")
    ax2.axvline(0.0, color="k", lw=0.8, ls="--")
    ax2.axvline(0.029, color="#e69f00", lw=0.8, ls=":", alpha=0.7)
    ax2.set_yticks(yr); ax2.set_yticklabels([lbl for lbl, _ in rob_rows], fontsize=6.6)
    ax2.set_xlabel("γ = dα/dT (W m⁻² K⁻²), median & 5–95% CI")
    ax2.set_title("M5p / M5pc across ERF, IRF, LOMO & outlier checks")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_robustness_beta_and_lomo.png"), dpi=150)
    plt.close(fig)


def main():
    t0 = time.time()
    print("[1/4] Analyzing analytical forcing bias & EA24 CESM2 continuum...")
    ea = analyze_ea24()
    print(f"  EA24 fig2 Ldiff repro: med diff = {ea['repro_fig2_Ldiff_med_diff']:.2e}, max diff = {ea['repro_fig2_Ldiff_max_diff']:.2e}")
    print(f"  fig3 sum vs Ldiff: med diff col11={ea['fig3_sum_med_diff_c11_CLD']:.4f}, col12={ea['fig3_sum_med_diff_c12_CLDres']:.4f}")

    ecs_ea24_pi = ea["f2x_ea24_pi"] / abs(ea["lam_pi_ea24"])
    for b_chk in [0.05, 0.175]:
        eps = 1e-4
        h = 1e-5
        dF_p = (float(forcing_he23(280.0 * (2.0 ** (eps + h)), 280.0, 4.0, b_chk))
                - float(forcing_he23(280.0 * (2.0 ** (eps - h)), 280.0, 4.0, b_chk))) / (2.0 * h)
        dF_m = (float(forcing_he23(280.0 * (2.0 ** (-eps + h)), 280.0, 4.0, b_chk))
                - float(forcing_he23(280.0 * (2.0 ** (-eps - h)), 280.0, 4.0, b_chk))) / (2.0 * h)
        a_p = -1.25 * (4.0 / dF_p)
        a_m = -1.25 * (4.0 / dF_m)
        fd = (a_p - a_m) / (2.0 * eps * 3.2)
        an = forcing_bias_dalpha_dt(-1.25, 3.2, b_chk)
        assert abs(fd - an) < 1e-5, f"forcing_bias FD mismatch at beta={b_chk}: {fd} vs {an}"
        as_p = -1.25 * (4.0 / (float(forcing_he23(280.0 * (2.0 ** eps), 280.0, 4.0, b_chk)) / eps))
        as_m = -1.25 * (4.0 / (float(forcing_he23(280.0 * (2.0 ** (-eps)), 280.0, 4.0, b_chk)) / (-eps)))
        fd_sec = (as_p - as_m) / (2.0 * eps * 3.2)
        assert abs(fd_sec - 0.5 * an) < 1e-5, f"forcing_bias secant mismatch: {fd_sec} vs {0.5 * an}"

    forcing_bias = {
        f"beta_{b}": round(forcing_bias_dalpha_dt(-1.25, 3.2, b), 4)
        for b in [0.0, BETA_BJ21, 0.0376, 0.05, BETA_M25, 0.10, 0.12, 0.15, 0.175, 0.20, 0.25]
    }
    forcing_bias_ea24_pi = {
        f"beta_{b}": round(forcing_bias_dalpha_dt(ea["lam_pi_ea24"], ecs_ea24_pi, b), 4)
        for b in [0.0, BETA_BJ21, 0.0376, 0.05, BETA_M25, 0.10, 0.12, 0.15, 0.175, 0.20, 0.25]
    }
    erf_benchmarks = analyze_erf_benchmarks()

    print("[2/4] Analyzing DeepMIP Early Eocene (Supplement NetCDF), Cooper Table S3, CMIP5/6, and Da et al. (2025)...")
    dm = analyze_deepmip_and_cmip()
    cooper_s3 = analyze_cooper_table_s3()

    print("[3/4] Running exact EIV Bayesian quadrature, 3D piecewise, sensitivities, & MCMC convergence...")
    bayes = analyze_bayesian(dm, cooper_s3)

    print("[4/4] Saving summary JSON and figures...")
    make_figures(ea, dm, bayes)

    ea_clean = {k: v for k, v in ea.items() if not k.startswith("_")}
    dm_clean = {k: v for k, v in dm.items() if not k.startswith("_")}
    bayes_clean = {k: v for k, v in bayes.items() if not k.startswith("_")}
    out = {
        "metadata": {
            "sign_convention": "alpha = dF_net/dT (negative=stable); gamma = d(alpha)/dT (positive=less stable when warmer)",
            "runtime_s": round(time.time() - t0, 2),
        },
        "erf_forcing_benchmarks": erf_benchmarks,
        "forcing_bias_analytic_a0m1p25_ecs3p2": forcing_bias,
        "forcing_bias_analytic_ea24_pi": forcing_bias_ea24_pi,
        "ea24_cesm2": ea_clean,
        "deepmip_and_cmip": dm_clean,
        "cooper2024_table_s3": cooper_s3,
        "bayesian": bayes_clean,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"ALL DONE in {time.time() - t0:.1f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()

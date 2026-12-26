#!/usr/bin/env python3
"""
PC-003882: Temperature dependence of the equilibrium net radiative feedback alpha(T).

Sign convention (matching PC-003882 statement):
  alpha(T) = dF_net / dT  [W m-2 K-1], negative for a stable climate.
  gamma = d(alpha)/dT     [W m-2 K-2], positive means less stable / higher ECS at warmer T.
  (Note: Marvel & Webb 2025 ESD & Sherwood et al. 2020 write lambda for alpha and alpha for gamma.)

Five integrated quantitative components (100% reproducible, 1 CPU core):
  1. Exact analytical identity & sensitivity sweep for CO2 forcing non-logarithmicity
     (Byrne & Goldblatt 2014 fixed-profile vs He et al. 2023 base-state stratospheric-cooling
     IRF amplification, beta_F in [0.00, 0.20] per CO2 doubling).
  2. Direct re-analysis of the CESM2 Snowball-to-Hothouse continuum (Eisenman & Armour 2024,
     793 annual points, dT = -40.9 to +17.9 K):
       - Reproduces EA24 TLS differential & constrained-polynomial effective feedbacks
       - Regime-by-regime gamma = d(alpha)/dT under pure-log, raw BG14, and He23-adjusted forcing
       - Component decomposition (Planck, LR, WV, LR+WV, Surface Albedo, Cloud+Residual) from fig3.txt
       - Transient 2-layer EBM deep-ocean heat-uptake efficacy test (Geoffroy 2013, eps=1.0,1.28,1.5)
         driven by EA24's exact F_GHG(t) time series
       - Window-width & polynomial-degree convergence check
  3. Multi-model equilibrium DeepMIP Early Eocene transitions (Lunt et al. 2021, fixed ice-free
     Eocene boundary conditions: CESM1.2, GFDL CM2.1, HadCM3B, COSMOS) + CMIP5/CMIP6 (n=29+53,
     Zelinka et al. 2020) + Da et al. (2025) Pleistocene glacial/interglacial ECS check.
  4. Exact errors-in-variables Bayesian inference (Gauss-Hermite latent-T marginalization, no
     Jacobian reparameterization bias, plus comparison to LambdaBayes line-integral Jacobian!)
     for BOTH global-linear (alpha_0, gamma) AND piecewise-linear (alpha_0, gamma_cold, gamma_warm)
     across 5 structural models (pattern effects, He23 forcing, DeepMIP) and 5 priors on gamma:
       - Historical: Marvel & Webb 2025 / LambdaBayes (dT=1.03, dF=2.20, dN=0.59, dalpha_pat=N(0.5,0.5^2))
       - LGM: Cooper et al. 2024 / WCRP20 (dT=-6.0+-1.0, dF_nonCO2=-6.15+-2.0, dF_CO2(280->185),
         comparing uncorrected vs Cooper 2024 delta_lambda = N(-0.37, 0.23^2) explicitly labeled
         as pattern+state total vs upper-bound pattern-removal sensitivity)
       - DeepMIP Early Eocene within-model fixed-boundary transitions (x1->x3->x6 / x1->x2->x3->x4)
  5. Convergence checks:
       - Exact 2D quadrature grid refinement (101, 201, 401, 801)
       - Gauss-Hermite order (32, 64, 128)
       - Multi-chain random-walk Metropolis MCMC (4 chains x {10k, 20k, 40k, 80k}) with Rhat, ESS,
         and agreement with exact 2D quadrature posterior!
       - Figures saved to submission/PC-003882/.
"""

from __future__ import annotations

import json
import math
import os
import time
from typing import Dict, List, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numpy.polynomial.hermite import hermgauss

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
OUT_JSON = os.path.join(HERE, "results_summary.json")

# Pre-industrial baseline from Eisenman & Armour (2024) compute_feedbacks_EA24.m
EA24_T0 = 15.0523  # deg C
EA24_F0 = 0.0543   # W m-2
EA24_C0 = 284.7    # ppm (fig1w year 1 = 284.73, EA24 Methods: 284.7 ppm)
SCALE90 = 1.6448536269514722  # norm.ppf(0.95)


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
    # Return coeffs for ascending powers of u = (x - x0)/scale, plus scale
    return coeffs_u, scale


def two_layer_run(F_arr, lam0, c1=7.3, c2=106.0, gam=0.73, eps=1.0):
    """Exact RK4 integration of Geoffroy et al. (2013) 2-layer EBM driven by annual F_arr (constant alpha=lam0)."""
    n = len(F_arr)
    dt = 0.1
    sub = int(round(1.0 / dt))
    t1 = t2 = 0.0
    T_out = np.zeros(n)
    N_out = np.zeros(n)
    # Note: lam0 < 0 (stable)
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

    # Check reproduction of EA24's published fig2.txt Ldiff & Leff
    ld_repro = compute_ea24_ldiff(T, Fnet_bg14, t_arr, half_win=3.0)
    mask_v = np.isfinite(ld_repro) & np.isfinite(d2[:, 4])
    repro_max_diff = float(np.max(np.abs(ld_repro[mask_v] - d2[mask_v, 4])))
    repro_med_diff = float(np.median(np.abs(ld_repro[mask_v] - d2[mask_v, 4])))

    # Fit BG14 effective beta_F over [143, 4522] ppm (log2 in [-1, 4])
    u = np.log2(co2 / EA24_C0)
    f_pi_mask = (u >= 0.0) & (u <= 1.0)
    f2x_ea24_pi = float(np.polyfit(u[f_pi_mask], F_bg14[f_pi_mask], 1)[0])
    # Fit quadratic F = f2x_0 * (u + 0.5 * b * u^2) over [-2, 4]
    m_fit = (u >= -2.0) & (u <= 4.0)
    A_q = np.column_stack([u[m_fit], 0.5 * u[m_fit] ** 2])
    c_q, _, _, _ = np.linalg.lstsq(A_q, F_bg14[m_fit], rcond=None)
    bg14_beta_approx = math.exp(c_q[1] / c_q[0]) - 1.0

    # Compare forcing variants:
    # (a) pure_log: f2x_ea24_pi * log2(C/C0)
    # (b) raw_bg14: EA24's Byrne & Goldblatt (2014) fixed-profile forcing
    # (c) he23_d010: BG14 * exp(b*u/2) or integral replacing BG14 slope with +10%/dbl extra (He23 low: 15% - 5% BG14)
    # (d) he23_d0125: +12.5%/dbl extra (He23 mid: 17.5% - 5% BG14)
    # (e) he23_d015: +15%/dbl extra (He23 high: 20% - 5% BG14)
    # Exact He23-total directly replaces F_bg14 with forcing_he23(co2, EA24_C0, f2x_ea24_pi, beta_f)
    # (note: check beta_f = 0.05 reproduces BG14 closely!)
    f_variants = {
        "pure_log_b0.00": forcing_he23(co2, EA24_C0, f2x_ea24_pi, 0.0),
        "raw_BG14": F_bg14,
        "He23_prop76_b0.12": forcing_he23(co2, EA24_C0, f2x_ea24_pi, 0.12),
        "He23_low_b0.15": forcing_he23(co2, EA24_C0, f2x_ea24_pi, 0.15),
        "He23_mid_b0.175": forcing_he23(co2, EA24_C0, f2x_ea24_pi, 0.175),
        "He23_high_b0.20": forcing_he23(co2, EA24_C0, f2x_ea24_pi, 0.20),
    }

    ld_variants = {}
    for k, f_v in f_variants.items():
        ld_variants[k] = compute_ea24_ldiff(T, N - f_v, t_arr, half_win=3.0)

    # Check RMSE between forcing_he23(beta=0.045) and BG14 over [-2, 4]
    f_b045 = forcing_he23(co2, EA24_C0, float(c_q[0]), bg14_beta_approx)
    bg14_exp_rmse = float(np.sqrt(np.mean((f_b045[m_fit] - F_bg14[m_fit]) ** 2)))

    # Regime table of mean alpha_diff and local slope gamma = d(alpha_diff)/dT
    bins = [(-15, -10), (-10, -6), (-6, -3), (-3, 0), (0, 3), (3, 6), (6, 10), (10, 15)]
    regime_table = []
    # Match fig3 rows to dT (verify exact sort order!)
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
        # Component mean & d(alpha_comp)/dT from fig3 (cols 7:13 = PL, LR, WV, ALB, CLD_old?, check col sum!)
        # Note fig3 col 7..11 are PL, LR, WV, ALB, CLD+res; col 12 is CLD+res (check sum vs raw_BG14!)
        if ms.sum() >= 3:
            dt3 = d3_s[ms, 0] - EA24_T0
            comp_names = ["PL", "LR", "WV", "ALB", "CLD_plus_res_c11", "col12_unsummed"]
            for j, cn in enumerate(comp_names):
                row[f"comp_mean_{cn}"] = round(float(d3_s[ms, 7 + j].mean()), 4)
                row[f"comp_gamma_{cn}"] = round(float(np.polyfit(dt3, d3_s[ms, 7 + j], 1)[0]), 4)
        regime_table.append(row)

    # Broad cold [-6, 0] vs warm [0, +6] and [+0, +15] summary slopes
    broad = {}
    for label, lo, hi in [("cold_-6_to_0", -6, 0), ("cold_-10_to_0", -10, 0), ("warm_0_to_6", 0, 6), ("warm_0_to_15", 0, 15), ("lgm_to_2x_-6_to_3", -6, 3)]:
        m = (dT >= lo) & (dT < hi) & np.isfinite(ld_variants["raw_BG14"])
        broad[label] = {
            k: round(float(np.polyfit(dT[m], ld[m], 1)[0]), 4) for k, ld in ld_variants.items()
        }
        # Also report component slopes for raw_BG14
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

    # Check fig3 sum vs EA24 Ldiff (sanity check on col 11 vs col 12!)
    ms_all = np.all(np.isfinite(d3_s[:, 7:13]), axis=1) & np.isfinite(d2[ord_t, 4])
    sum_with_c11 = np.sum(d3_s[ms_all, 7:12], axis=1)
    sum_with_c12 = np.sum(d3_s[ms_all, 7:11], axis=1) + d3_s[ms_all, 12]
    diff_c11 = float(np.median(np.abs(sum_with_c11 - d2[ord_t[ms_all], 4])))
    diff_c12 = float(np.median(np.abs(sum_with_c12 - d2[ord_t[ms_all], 4])))

    # Transient pattern-effect / deep-ocean efficacy test (Geoffroy 2013 2-layer EBM driven by F_bg14!)
    # Split cooling (indices 0..513 reversed from PI) and warming (indices 514..792 forward from PI)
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
        # Measure apparent gamma over [-6, 0], [0, 6], [0, 15] generated purely by eps!
        ebm_pat[f"eps_{eps:.2f}"] = {}
        for lbl, lo, hi in [("cold_-6_to_0", -6, 0), ("warm_0_to_6", 0, 6), ("warm_0_to_15", 0, 15)]:
            mm = (T_2l >= lo) & (T_2l < hi) & np.isfinite(ld_2l)
            ebm_pat[f"eps_{eps:.2f}"][lbl] = (
                round(float(np.polyfit(T_2l[mm], ld_2l[mm], 1)[0]), 4) if mm.sum() >= 5 else None
            )
            if mm.sum() >= 5:
                ebm_pat[f"eps_{eps:.2f}"][f"mean_{lbl}"] = round(float(ld_2l[mm].mean()), 4)

    # EA24 window-width convergence check (half_win = 2, 3, 4, 5 K) & poly degree (8, 10, 12, 14)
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
        # derivative w.r.t. dT: d(Fnet_fit)/d(dT) = (1/sc) * sum_{k=1}^deg k c_k (dT/sc)^{k-1}
        def dfit(x, cs=cs, sc=sc, deg=deg):
            u = x / sc
            return sum(k * cs[k - 1] * u ** (k - 1) for k in range(1, deg + 1)) / sc
        xs_c = np.linspace(-6, 0, 61)
        xs_w = np.linspace(0, 6, 61)
        xs_w15 = np.linspace(0, 15, 151)
        deg_conv[f"deg_{deg}"] = {
            "gamma_cold_-6_0": round(float(np.polyfit(xs_c, dfit(xs_c), 1)[0]), 4),
            "gamma_warm_0_6": round(float(np.polyfit(xs_w, dfit(xs_w), 1)[0]), 4),
            "gamma_warm_0_15": round(float(np.polyfit(xs_w15, dfit(xs_w15), 1)[0]), 4),
            "alpha_0": round(float(dfit(np.array([0.0]))[0]), 4),
        }

    # Exact values for LGM-like (-6 K) vs 2xCO2 (+3 K) in CESM2 (for comparison with Cooper 2024!)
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

    return {
        "repro_fig2_Ldiff_max_diff": repro_max_diff,
        "repro_fig2_Ldiff_med_diff": repro_med_diff,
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
# DeepMIP Early Eocene (Lunt et al. 2021) fixed-boundary within-model pairs
# ---------------------------------------------------------------------------
def analyze_deepmip_and_cmip():
    # Exact values directly from opened deepmip21.xml (Lunt et al. 2021, Clim. Past 17, 203-228)
    # Non-CO2 Eocene warming (x1 - PI): CESM 5.1, GFDL 3.6, HadCM3 3.5, COSMOS 3.1 C
    # Doubling-normalized sensitivities (deg C / doubling):
    transitions = [
        # (model, c1_mult, c2_mult, dT_per_dbl, non_co2_x1_warm)
        ("CESM1.2", 1.0, 3.0, 4.2, 5.1),
        ("CESM1.2", 3.0, 6.0, 4.8, 5.1),
        ("CESM1.2", 6.0, 9.0, 9.7, 5.1),
        ("GFDL_CM2.1", 1.0, 2.0, 3.7, 3.6),
        ("GFDL_CM2.1", 2.0, 3.0, 5.1, 3.6),
        ("GFDL_CM2.1", 3.0, 4.0, 4.7, 3.6),
        ("HadCM3B", 1.0, 2.0, 3.8, 3.5),
        ("HadCM3B", 2.0, 3.0, 6.6, 3.5),
        ("COSMOS", 1.0, 3.0, 5.2, 3.1),
        ("COSMOS", 3.0, 4.0, 4.2, 3.1),
    ]
    # Reconstruct cumulative dT above PI at each mult for each model
    by_model: Dict[str, List[Dict]] = {}
    for mod, c1, c2, s_dbl, dt_x1 in transitions:
        by_model.setdefault(mod, []).append({"c1": c1, "c2": c2, "s_dbl": s_dbl, "dt_x1": dt_x1})

    records = []
    f2x_0 = 4.0  # W m-2 (WCRP20 / Cooper 2024 central value; sensitivity to 3.7 / 3.93 checked)
    betas = [0.0, 0.05, 0.12, 0.15, 0.175, 0.20]
    for mod, trs in by_model.items():
        cum_t = {1.0: trs[0]["dt_x1"]}
        for tr in trs:
            du = math.log2(tr["c2"] / tr["c1"])
            dt_step = tr["s_dbl"] * du
            cum_t[tr["c2"]] = cum_t[tr["c1"]] + dt_step
            t_mid = 0.5 * (cum_t[tr["c1"]] + cum_t[tr["c2"]])
            rec = {
                "model": mod, "transition": f"x{tr['c1']:g}->x{tr['c2']:g}",
                "c1": tr["c1"], "c2": tr["c2"],
                "dT_step": round(dt_step, 3), "T_mid_above_PI": round(t_mid, 3),
                "s_dbl_log": tr["s_dbl"],
            }
            for b in betas:
                df = float(forcing_he23(tr["c2"] * 280.0, 280.0, f2x_0, b) - forcing_he23(tr["c1"] * 280.0, 280.0, f2x_0, b))
                rec[f"F_b{b}"] = round(df, 3)
                rec[f"alpha_b{b}"] = round(-df / dt_step, 4)
            records.append(rec)

    # Within-model gamma = (alpha_high - alpha_low) / (T_mid_high - T_mid_low)
    slopes_by_beta = {}
    for b in betas:
        mod_slopes = {}
        # Pairwise slope via linear regression within each model (excl CESM x6->x9 anomaly AND incl it)
        for tag, excl_x9 in [("excl_CESM_x9", True), ("all_incl_CESM_x9", False)]:
            gs = []
            for mod in by_model:
                pts = [r for r in records if r["model"] == mod and not (excl_x9 and mod == "CESM1.2" and r["c2"] == 9.0)]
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
        # Also pooled fixed-effects slope (each model has its own intercept alpha_m)
        for tag, excl_x9 in [("excl_CESM_x9", True), ("all_incl_CESM_x9", False)]:
            pts = [r for r in records if not (excl_x9 and r["model"] == "CESM1.2" and r["c2"] == 9.0)]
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

    # CMIP5/6 summary (Zelinka 2020)
    c56 = json.load(open(os.path.join(DATA_DIR, "cmip56_forcing_feedback_ecs.json")))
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

    # Da et al. (2025) Pleistocene glacial/interglacial implied alpha (ECS -> -F2x / ECS)
    da25 = {
        "source": "Da et al. 2025 Nat. Commun. (PMID 40675993)",
        "glacial_ECS_K": 3.3, "glacial_ECS_95CI": [2.1, 6.3],
        "interglacial_ECS_K": 3.7, "interglacial_ECS_95CI": [1.7, 6.3],
        "alpha_glacial_at_F2x_4": round(-4.0 / 3.3, 4),
        "alpha_interglacial_at_F2x_4": round(-4.0 / 3.7, 4),
        "delta_alpha_inter_minus_glac": round(-4.0 / 3.7 - (-4.0 / 3.3), 4),
        "implied_gamma_if_dT_5K": round((-4.0 / 3.7 + 4.0 / 3.3) / 5.0, 4),
    }

    return {"transitions": records, "within_model_slopes": slopes_by_beta, "cmip56": cmip, "da2025": da25}


# ---------------------------------------------------------------------------
# Exact Errors-in-Variables Bayesian Inference (Gauss-Hermite + 2D Grid + MCMC)
# ---------------------------------------------------------------------------
def log_lik_obs_gh(alpha0, gamma, mu_T, sig_T, mu_F, sig_F, mu_N, sig_N,
                   mu_dalpha=0.0, sig_dalpha=0.0, gh_order=64, use_lambda_bayes_jac=False, lb_jac_const=1.0):
    """
    Exact marginal log-likelihood integrating out latent true Delta-T (errors-in-variables):
      N_obs - F_obs = (alpha0 + 0.5*gamma*T + dalpha) * T + eps_NF, eps_NF ~ N(0, sig_N^2 + sig_F^2)
      T_obs ~ N(T, sig_T^2)
    Supports broadcasting over arrays (alpha0, gamma).
    Note: dalpha represents additive feedback shift relative to alpha0 (e.g. pattern effect:
      alpha_state = alpha0 + 0.5*gamma*T + dalpha). Since dalpha is Gaussian with variance
      sig_dalpha^2, its variance adds sig_dalpha^2 * T^2.
    """
    xg, wg = hermgauss(gh_order)
    # T = mu_T + sqrt(2) * sig_T * xg
    T_nodes = mu_T + math.sqrt(2.0) * sig_T * xg  # shape (G,)
    w_norm = wg / math.sqrt(math.pi)  # sum = 1

    # Broadcast shapes: (..., G)
    a0 = np.asarray(alpha0)[..., None]
    gm = np.asarray(gamma)[..., None]
    t = T_nodes.reshape((1,) * np.ndim(alpha0) + (-1,))
    alpha_eff = a0 + 0.5 * gm * t + mu_dalpha
    resid = (mu_N - mu_F) - alpha_eff * t
    var = sig_N ** 2 + sig_F ** 2 + (sig_dalpha * t) ** 2
    ll = -0.5 * np.log(2.0 * math.pi * var) - 0.5 * (resid ** 2) / var
    if use_lambda_bayes_jac:
        # Matches LambdaBayes LinesOfEvidence-submitted.ipynb: cell 81 hist uses const=2, cell 14 LGM uses const=1
        ll = ll + 0.5 * np.log(lb_jac_const + (a0 + gm * t + mu_dalpha) ** 2)
    # Log-sum-exp with GH weights
    lw = np.log(w_norm).reshape((1,) * np.ndim(alpha0) + (-1,))
    m = np.max(ll + lw, axis=-1, keepdims=True)
    return (m[..., 0] + np.log(np.sum(np.exp(ll + lw - m), axis=-1)))


def log_lik_deepmip_fe(alpha0, gamma, dm_records, beta_f=0.175, excl_x9=True, tau_m=0.8, frac_err=0.15):
    """
    DeepMIP fixed-boundary within-model likelihood:
      Each model m has its own Eocene intercept alpha_m ~ N(alpha0, tau_m^2) analytically marginalized out
      (default tau_m = 0.8; sensitivity to tau_m = 5.0 and frac_err = 0.25 checked in deepmip_tau_sens).
    For transition k in model m from T1 to T2 with forcing dF_k:
      alpha_bar_k = -dF_k / (T2 - T1) = alpha_m + gamma * T_mid_k + eps_k, eps_k ~ N(0, sig_k^2)
    where sig_k = max(frac_err * |alpha_k|, 0.15) reflects forcing/equilibration uncertainty.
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
        # Residual r = y - (alpha0 + gamma * x), covariance Sigma = diag(sigs^2) + tau_m^2 * 1 1^T
        S = np.diag(sigs ** 2) + tau_m ** 2 * np.ones((len(xs), len(xs)))
        S_inv = np.linalg.inv(S)
        logdet = math.log(np.linalg.det(S))
        # r shape (..., K)
        r = ys.reshape((1,) * np.ndim(gamma) + (-1,)) - (
            np.asarray(alpha0)[..., None] + np.asarray(gamma)[..., None] * xs.reshape((1,) * np.ndim(gamma) + (-1,))
        )
        quad = np.einsum("...i,ij,...j->...", r, S_inv, r)
        ll_tot = ll_tot - 0.5 * (len(xs) * math.log(2.0 * math.pi) + logdet + quad)
    return ll_tot


def summarize_2d_posterior(a0_grid, g_grid, logp):
    lp = logp - np.max(logp)
    p = np.exp(lp)
    da = a0_grid[1] - a0_grid[0]
    dg = g_grid[1] - g_grid[0]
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
    # Exact trapezoidal P(gamma > 0) including interpolated endpoint at gamma=0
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
    # Compute split-Rhat and bulk-approx ESS for each parameter
    out = {"accept_rate": round(acc_tot / (n_chains * n_steps), 4)}
    for j, name in enumerate(["alpha0", "gamma"]):
        arr = chains[:, :, j]  # (C, L)
        half = arr.shape[1] // 2
        split = np.concatenate([arr[:, :half], arr[:, half:2 * half]], axis=0)  # (2C, half)
        m_c = np.mean(split, axis=1)
        v_c = np.var(split, axis=1, ddof=1)
        W = float(np.mean(v_c))
        B = float(half * np.var(m_c, ddof=1))
        var_hat = ((half - 1) / half) * W + (1.0 / half) * B
        rhat = math.sqrt(var_hat / W) if W > 0 else 1.0
        # Lag autocorrelation ESS (Geyer initial positive sequence cap lag 100)
        flat_var = var_hat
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


def analyze_bayesian(dm_records):
    # Historical (LambdaBayes cell 81 / Sherwood 2020):
    # dT = 1.03 +- 0.2/1.645, dF = 2.20 +- 0.71/1.645, dN = 0.59 +- 0.35/1.645
    # Pattern effect: alpha_hist = alpha_0 - dlam_hist, dlam_hist ~ N(0.5, 0.5^2)
    # (so modern historical pattern is 0.5 W m-2 K-1 MORE stabilizing than equilibrium!)
    hist = dict(mu_T=1.03, sig_T=0.20 / SCALE90, mu_F=2.20, sig_F=0.71 / SCALE90, mu_N=0.59, sig_N=0.35 / SCALE90)
    # LGM: non-CO2 = -6.15 +- 2.0 W m-2 (Cooper 2024 Eq. 6 / WCRP20); CO2 = -2.27 W m-2 with SD 0.26
    # taken from LambdaBayes/Meta_Analysis.ipynb cell 41 (GHG_forcing = N(-2.27-0.57-0.28, 0.26); total GHG SD).
    # Anchor He23 multiplicatively to -2.27 W m-2 so M2->M3 isolates He23!
    df_co2_lgm_log = float(forcing_he23(185.0, 280.0, 4.0, 0.0))          # -2.3916 W m-2
    df_co2_lgm_he23_0175 = float(forcing_he23(185.0, 280.0, 4.0, 0.175))  # -2.2799 W m-2
    df_co2_lgm_he23_012 = float(forcing_he23(185.0, 280.0, 4.0, 0.12))    # -2.3124 W m-2
    ratio_he23_0175 = df_co2_lgm_he23_0175 / df_co2_lgm_log
    ratio_he23_012 = df_co2_lgm_he23_012 / df_co2_lgm_log
    df_co2_wcrp20 = -2.27
    df_co2_lgm_wcrp_he23_0175 = df_co2_wcrp20 * ratio_he23_0175  # -2.1640 W m-2
    df_co2_lgm_wcrp_he23_012 = df_co2_wcrp20 * ratio_he23_012    # -2.1948 W m-2
    lgm_base = dict(mu_T=-6.0, sig_T=1.0, mu_N=0.0, sig_N=0.0)
    # Cooper 2024: lambda_2x - lambda_LGM = N(-0.37, 0.23^2) => lambda_LGM = lambda_2x + 0.37 +- 0.23!
    # Check: if lambda_2x = -1.77, then lambda_LGM = -1.77 + 0.37 = -1.40 => matches Cooper 2024 ECS=2.4 K!

    priors = {
        "N(0.1,0.1^2)_S20": lambda g: -0.5 * ((g - 0.1) / 0.1) ** 2,
        "N(0.0,0.1^2)_sym": lambda g: -0.5 * (g / 0.1) ** 2,
        "N(0.0,0.2^2)_weak": lambda g: -0.5 * (g / 0.2) ** 2,
        "N(0.0,0.05^2)_tight": lambda g: -0.5 * (g / 0.05) ** 2,
        "Uniform[-0.5,0.5]": lambda g: np.where((g >= -0.5) & (g <= 0.5), 0.0, -1e9),
    }
    # Common weak prior on alpha_0: N(-1.25, 1.5^2) (flat across physical stable+near-zero feedback)
    def lp_a0(a0):
        return -0.5 * ((a0 + 1.25) / 1.5) ** 2

    def build_loglik(model_name, a0_arr, g_arr, gh_order=64, use_lb_jac=False):
        AA, GG = np.meshgrid(a0_arr, g_arr, indexing="ij")
        if model_name == "M1_HistNoPat_LGM_log":
            ll = log_lik_obs_gh(AA, GG, **hist, mu_dalpha=0.0, sig_dalpha=0.0, gh_order=gh_order, use_lambda_bayes_jac=use_lb_jac, lb_jac_const=2.0)
            ll += log_lik_obs_gh(AA, GG, mu_F=-6.15 + df_co2_wcrp20, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=gh_order, use_lambda_bayes_jac=use_lb_jac, lb_jac_const=1.0)
        elif model_name == "M2_HistPat_LGM_log":
            ll = log_lik_obs_gh(AA, GG, **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=gh_order, use_lambda_bayes_jac=use_lb_jac, lb_jac_const=2.0)
            ll += log_lik_obs_gh(AA, GG, mu_F=-6.15 + df_co2_wcrp20, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=gh_order, use_lambda_bayes_jac=use_lb_jac, lb_jac_const=1.0)
        elif model_name == "M3_HistPat_LGMCooper_He23":
            # Treating Cooper's N(-0.37, 0.23^2) as pure pattern effect (upper-bound cold-side sensitivity!)
            ll = log_lik_obs_gh(AA, GG, **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=gh_order)
            ll += log_lik_obs_gh(AA, GG, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                 mu_dalpha=+0.37, sig_dalpha=0.23, **lgm_base, gh_order=gh_order)
        elif model_name == "M4_HistPat_LGMnoPat_He23_DeepMIP":
            ll = log_lik_obs_gh(AA, GG, **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=gh_order)
            ll += log_lik_obs_gh(AA, GG, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=gh_order)
            ll += log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.175, excl_x9=True)
        elif model_name == "M4b_HistPat_LGMnoPat_He23b012_DeepMIP":
            ll = log_lik_obs_gh(AA, GG, **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=gh_order)
            ll += log_lik_obs_gh(AA, GG, mu_F=-6.15 + df_co2_lgm_wcrp_he23_012, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=gh_order)
            ll += log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.12, excl_x9=True)
        elif model_name == "M4c_HistPat_LGMnoPat_He23_DeepMIP_inclX9":
            ll = log_lik_obs_gh(AA, GG, **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=gh_order)
            ll += log_lik_obs_gh(AA, GG, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=gh_order)
            ll += log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.175, excl_x9=False)
        elif model_name == "M5_HistPat_LGMCooper_He23_DeepMIP":
            ll = log_lik_obs_gh(AA, GG, **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=gh_order)
            ll += log_lik_obs_gh(AA, GG, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                 mu_dalpha=+0.37, sig_dalpha=0.23, **lgm_base, gh_order=gh_order)
            ll += log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.175, excl_x9=True)
        elif model_name == "M5c_HistPat_LGMCooper_He23_DeepMIP_inclX9":
            ll = log_lik_obs_gh(AA, GG, **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=gh_order)
            ll += log_lik_obs_gh(AA, GG, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                 mu_dalpha=+0.37, sig_dalpha=0.23, **lgm_base, gh_order=gh_order)
            ll += log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.175, excl_x9=False)
        elif model_name == "M6_HistPat_LGMnoPat_log_DeepMIP_log":
            ll = log_lik_obs_gh(AA, GG, **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=gh_order)
            ll += log_lik_obs_gh(AA, GG, mu_F=-6.15 + df_co2_wcrp20, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=gh_order)
            ll += log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.0, excl_x9=True)
        elif model_name == "M7_HistPat_LGM_TierneyT_noPat_He23_DeepMIP":
            ll = log_lik_obs_gh(AA, GG, **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=gh_order)
            ll += log_lik_obs_gh(AA, GG, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                 mu_T=-6.1, sig_T=0.2, mu_N=0.0, sig_N=0.0, gh_order=gh_order)
            ll += log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.175, excl_x9=True)
        elif model_name == "M8_HistPat_LGM_AnnanT_noPat_He23_DeepMIP":
            ll = log_lik_obs_gh(AA, GG, **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=gh_order)
            ll += log_lik_obs_gh(AA, GG, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                 mu_T=-5.0, sig_T=1.0, mu_N=0.0, sig_N=0.0, gh_order=gh_order)
            ll += log_lik_deepmip_fe(AA, GG, dm_records, beta_f=0.175, excl_x9=True)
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
        "M3_HistPat_LGMCooper_He23",
        "M4_HistPat_LGMnoPat_He23_DeepMIP",
        "M4b_HistPat_LGMnoPat_He23b012_DeepMIP",
        "M4c_HistPat_LGMnoPat_He23_DeepMIP_inclX9",
        "M5_HistPat_LGMCooper_He23_DeepMIP",
        "M5c_HistPat_LGMCooper_He23_DeepMIP_inclX9",
        "M6_HistPat_LGMnoPat_log_DeepMIP_log",
        "M7_HistPat_LGM_TierneyT_noPat_He23_DeepMIP",
        "M8_HistPat_LGM_AnnanT_noPat_He23_DeepMIP",
    ]
    posteriors = {}
    for m in models:
        # Compute expensive GH likelihood ONCE per model (5x speedup across priors!)
        ll_m = build_loglik(m, a0_grid, g_grid, gh_order=64)
        posteriors[m] = {}
        for pr, pr_fn in priors.items():
            posteriors[m][pr] = summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + pr_fn(GG_g) + ll_m)

    # Compare LambdaBayes line-integral Jacobian vs exact EIV marginal likelihood on M2 + N(0.1,0.1^2)
    lp_lb = build_logpost("M2_HistPat_LGM_log", "N(0.1,0.1^2)_S20", a0_grid, g_grid, gh_order=64, use_lb_jac=True)
    lb_jac_cmp = summarize_2d_posterior(a0_grid, g_grid, lp_lb)

    # Exact grid refinement convergence + GH order convergence on M5 + N(0,0.2^2)
    grid_conv = {}
    for ng in [101, 201, 401, 801]:
        aa = np.linspace(-3.5, 0.5, ng)
        gg = np.linspace(-0.5, 0.5, ng)
        grid_conv[f"grid_{ng}"] = summarize_2d_posterior(aa, gg, build_logpost("M5_HistPat_LGMCooper_He23_DeepMIP", "N(0.0,0.2^2)_weak", aa, gg, gh_order=64))
    gh_conv = {}
    for go in [32, 64, 128]:
        gh_conv[f"gh_{go}"] = summarize_2d_posterior(a0_grid, g_grid, build_logpost("M5_HistPat_LGMCooper_He23_DeepMIP", "N(0.0,0.2^2)_weak", a0_grid, g_grid, gh_order=go))

    # Precompute Gauss-Hermite nodes and DeepMIP covariance inverses ONCE (50x speedup for MCMC!)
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

    pts_m5 = [r for r in dm_records if not (r["model"] == "CESM1.2" and r["c2"] == 9.0)]
    dm_pre = []
    for mod in sorted({p["model"] for p in pts_m5}):
        mpts = [p for p in pts_m5 if p["model"] == mod]
        if len(mpts) >= 2:
            xs = np.array([p["T_mid_above_PI"] for p in mpts])
            ys = np.array([p["alpha_b0.175"] for p in mpts])
            sigs = np.maximum(0.15 * np.abs(ys), 0.15)
            S = np.diag(sigs ** 2) + 0.8 ** 2 * np.ones((len(xs), len(xs)))
            dm_pre.append((xs, ys, np.linalg.inv(S), -0.5 * (len(xs) * math.log(2.0 * math.pi) + math.log(np.linalg.det(S)))))

    def scalar_lp_m5(a0, g):
        val = -0.5 * ((a0 + 1.25) / 1.5) ** 2 - 0.5 * (g / 0.2) ** 2
        # Hist GH marginal
        rh = rhs_h - (a0 + 0.5 * g * T_hist_n - 0.5) * T_hist_n
        lh = lcoef_h_n - 0.5 * (rh * rh) / var_h_n + lw_n
        mh = float(np.max(lh))
        val += mh + math.log(float(np.sum(np.exp(lh - mh))))
        # LGM GH marginal
        rl = rhs_l - (a0 + 0.5 * g * T_lgm_n + 0.37) * T_lgm_n
        ll = lcoef_l_n - 0.5 * (rl * rl) / var_l_n + lw_n
        ml = float(np.max(ll))
        val += ml + math.log(float(np.sum(np.exp(ll - ml))))
        # DeepMIP fixed-effects
        for xs, ys, S_inv, c0 in dm_pre:
            r = ys - (a0 + g * xs)
            val += c0 - 0.5 * float(r @ (S_inv @ r))
        return val

    # Cross-check scalar_lp_m5 vs vectorized build_logpost at (-1.2, 0.05)
    v_chk = float(build_logpost("M5_HistPat_LGMCooper_He23_DeepMIP", "N(0.0,0.2^2)_weak", np.array([-1.2]), np.array([0.05]), gh_order=64)[0, 0])
    s_chk = scalar_lp_m5(-1.2, 0.05)
    assert abs(v_chk - s_chk) < 1e-12, f"MCMC lp mismatch: {v_chk} vs {s_chk}"

    mcmc_conv = {}
    inits = [(-2.0, -0.15), (-0.8, 0.15), (-1.5, 0.05), (-1.0, -0.05)]
    for ns in [10000, 20000, 40000, 80000]:
        mcmc_conv[f"steps_{ns}"] = run_mcmc_check(scalar_lp_m5, inits, ns, step_sizes=(0.30, 0.08), seed=2026)

    # Piecewise-linear check (alpha0, gamma_cold, gamma_warm) on M4 (no LGM pat) & M5 (Cooper pat)
    # Using exact 1D-conditional/3D grid (81 x 61 x 61 = 301k points -> ~0.3 s!)
    pw = {}
    a_pw = np.linspace(-2.5, 0.0, 51)
    gc_pw = np.linspace(-0.30, 0.35, 66)
    gw_pw = np.linspace(-0.20, 0.30, 51)
    for m_tag, mu_da_lgm, sig_da_lgm in [("M4_noLGMPat_He23_DeepMIP", 0.0, 0.0),
                                         ("M5_CooperPat_He23_DeepMIP", 0.37, 0.23)]:
        # Historical + DeepMIP depend on (alpha0, gamma_warm); LGM depends on (alpha0, gamma_cold)!
        AA_w, GW = np.meshgrid(a_pw, gw_pw, indexing="ij")
        ll_warm = (
            log_lik_obs_gh(AA_w, GW, **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=64)
            + log_lik_deepmip_fe(AA_w, GW, dm_records, beta_f=0.175, excl_x9=True)
            - 0.5 * (GW / 0.2) ** 2
        )
        AA_c, GC = np.meshgrid(a_pw, gc_pw, indexing="ij")
        ll_cold = (
            log_lik_obs_gh(AA_c, GC, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                           mu_dalpha=mu_da_lgm, sig_dalpha=sig_da_lgm, **lgm_base, gh_order=64)
            - 0.5 * (GC / 0.2) ** 2
        )
        # Marginalize alpha0 cleanly via trapezoidal logsumexp -> exact factorized 3D joint posterior!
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
            mu = float(np.trapezoid(x * pdf, x)); sd = math.sqrt(max(float(np.trapezoid((x - mu) ** 2 * pdf, x)), 0.0))
            qs = np.interp([0.05, 0.50, 0.95], cdf, x)
            return {"mean": round(mu, 4), "sd": round(sd, 4), "p05": round(float(qs[0]), 4),
                    "p50": round(float(qs[1]), 4), "p95": round(float(qs[2]), 4)}
        pw[m_tag] = {"alpha0": st1(a_pw, pa), "gamma_cold": st1(gc_pw, pc_1d), "gamma_warm": st1(gw_pw, pw_1d)}

    # Cross-check continuous MCMC (80k) vs grid_801
    g8 = grid_conv["grid_801"]["gamma"]
    mc8 = mcmc_conv["steps_80000"]["gamma"]
    assert abs(g8["mean"] - mc8["mean"]) < 0.002 and abs(g8["p50"] - mc8["p50"]) < 0.002, f"grid801 vs MCMC80k mismatch: {g8} vs {mc8}"

    # Also compute exact analytic Cooper 2024 vs LGM total slope (no double counting!)
    cooper_direct = {
        "lambda_2x_minus_lambda_LGM_Wm2K": -0.37,
        "sigma_Wm2K": 0.23,
        "assumed_T2x_minus_TLGM_K": 9.0,
        "implied_total_slope_Wm2K2": round(-0.37 / 9.0, 4),
        "implied_total_slope_sd_Wm2K2": round(0.23 / 9.0, 4),
        "note": "Total difference includes both SST/SIC pattern effect and background T-dependence (Cooper 2024 Fig. 2B caption).",
    }

    # DeepMIP random-intercept & step-uncertainty sensitivity (tau_m = 5.0, frac_err = 0.25) under N(0,0.2^2)
    lp_g_weak = priors["N(0.0,0.2^2)_weak"](GG_g)
    ll_hist_pat = log_lik_obs_gh(AA_g, GG_g, **hist, mu_dalpha=-0.5, sig_dalpha=0.5, gh_order=64)
    ll_lgm_nopat = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=64)
    ll_lgm_coop = log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + df_co2_lgm_wcrp_he23_0175, sig_F=math.hypot(2.0, 0.26),
                                 mu_dalpha=+0.37, sig_dalpha=0.23, **lgm_base, gh_order=64)
    deepmip_tau_sens = {}
    for tm, fe in [(0.8, 0.15), (5.0, 0.15), (5.0, 0.25)]:
        ll_dm = log_lik_deepmip_fe(AA_g, GG_g, dm_records, beta_f=0.175, excl_x9=True, tau_m=tm, frac_err=fe)
        tag = f"tau{tm}_err{int(round(fe * 100))}pct"
        deepmip_tau_sens[tag] = {
            "M4": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_nopat + ll_dm),
            "M5": summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_lgm_coop + ll_dm),
        }

    return {
        "df_co2_wcrp20": df_co2_wcrp20,
        "df_co2_lgm_log4": round(df_co2_lgm_log, 4),
        "df_co2_lgm_he23_b0.12_raw4": round(df_co2_lgm_he23_012, 4),
        "df_co2_lgm_he23_b0.175_raw4": round(df_co2_lgm_he23_0175, 4),
        "df_co2_lgm_wcrp_he23_b0.12": round(df_co2_lgm_wcrp_he23_012, 4),
        "df_co2_lgm_wcrp_he23_b0.175": round(df_co2_lgm_wcrp_he23_0175, 4),
        "posteriors": posteriors,
        "deepmip_tau_sens": deepmip_tau_sens,
        "lambda_bayes_jacobian_comparison_M2_S20": lb_jac_cmp,
        "piecewise_linear_3D": pw,
        "cooper2024_direct_total": cooper_direct,
        "grid_convergence": grid_conv,
        "gh_convergence": gh_conv,
        "mcmc_convergence": mcmc_conv,
        "_grids": {"a0": a0_grid, "g": g_grid},
    }


def make_figures(ea, dm, bayes):
    plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: CESM2 Continuum (raw BG14 vs pure log vs He23 adjusted) + DeepMIP + Da25 + CMIP5/6 + Components
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8))
    dT = ea["_arrays"]["dT"]
    ord_t = np.argsort(dT)
    for k, lbl, clr, ls in [
        ("pure_log_b0.00", "CESM2 (pure log CO₂)", "#888888", ":"),
        ("raw_BG14", "CESM2 raw (BG14 fixed-prof)", "#1f77b4", "-"),
        ("He23_low_b0.15", "CESM2 + He23 β=0.15", "#2ca02c", "--"),
        ("He23_high_b0.20", "CESM2 + He23 β=0.20", "#d62728", "--"),
    ]:
        y = ea["_arrays"]["ld"][k][ord_t]
        m = (dT[ord_t] >= -15) & (dT[ord_t] <= 18) & np.isfinite(y)
        ax1.plot(dT[ord_t][m], y[m], color=clr, ls=ls, lw=1.6, label=lbl)
    # Overlay DeepMIP within-model points (He23 β=0.175)
    for mod, mk, clr in [("CESM1.2", "o", "#9467bd"), ("GFDL_CM2.1", "s", "#ff7f0e"), ("HadCM3B", "^", "#8c564b"), ("COSMOS", "D", "#17becf")]:
        pts = [r for r in dm["transitions"] if r["model"] == mod and not (mod == "CESM1.2" and r["c2"] == 9.0)]
        ax1.plot([p["T_mid_above_PI"] for p in pts], [p["alpha_b0.175"] for p in pts],
                 mk + "-", color=clr, ms=5.5, lw=1.0, alpha=0.9, label=f"DeepMIP {mod} (β=0.175)")
    # Overlay CMIP6 mean & Da 2025
    ax1.errorbar([0.0], [dm["cmip56"]["CMIP6"]["alpha_mean"]], yerr=[dm["cmip56"]["CMIP6"]["alpha_sd"]],
                 fmt="k*", ms=10, capsize=4, label="CMIP6 abrupt-4×CO₂ (n=53)")
    ax1.axhline(0, color="k", lw=0.7, alpha=0.5)
    ax1.axvline(0, color="k", lw=0.6, ls=":", alpha=0.5)
    ax1.set_xlim(-15, 21); ax1.set_ylim(-2.45, 0.25)
    ax1.set_xlabel("ΔT relative to pre-industrial (K)")
    ax1.set_ylabel("Net feedback α (W m⁻² K⁻¹)")
    ax1.set_title("State-dependent α(T): Forcing adjustment & DeepMIP")
    ax1.legend(fontsize=6.5, loc="lower right", ncol=2)

    # Panel 2: EA24 component decomposition (fig3 col 7..10, 11 = CLD+res)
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

    # Fig 2: Bayesian posterior summary for gamma = d(alpha)/dT across structural models & priors
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.6))
    models_plot = [
        ("M1_HistNoPat_LGM_log", "M1: Hist(no pat)+LGM(log)"),
        ("M2_HistPat_LGM_log", "M2: Hist(pat)+LGM(log)"),
        ("M3_HistPat_LGMCooper_He23", "M3: +Cooper pat+He23"),
        ("M4_HistPat_LGMnoPat_He23_DeepMIP", "M4: Hist+LGM+DeepMIP (He23)"),
        ("M5_HistPat_LGMCooper_He23_DeepMIP", "M5: +Cooper+DeepMIP (He23)"),
        ("M6_HistPat_LGMnoPat_log_DeepMIP_log", "M6: Hist+LGM+DeepMIP (log)"),
    ]
    yp = np.arange(len(models_plot))[::-1]
    for dx, pr, lbl, clr in [
        (-0.18, "N(0.1,0.1^2)_S20", "Prior N(0.1, 0.1²)", "#d62728"),
        (0.0, "N(0.0,0.2^2)_weak", "Prior N(0, 0.2²)", "#1f77b4"),
        (+0.18, "Uniform[-0.5,0.5]", "Prior U[-0.5, 0.5]", "#2ca02c"),
    ]:
        meds = [bayes["posteriors"][m][pr]["gamma"]["p50"] for m, _ in models_plot]
        los = [m0 - bayes["posteriors"][m][pr]["gamma"]["p05"] for m0, (m, _) in zip(meds, models_plot)]
        his = [bayes["posteriors"][m][pr]["gamma"]["p95"] - m0 for m0, (m, _) in zip(meds, models_plot)]
        ax1.errorbar(meds, yp + dx, xerr=[los, his], fmt="o", color=clr, capsize=3, ms=4.5, label=lbl)
    ax1.axvline(0, color="k", lw=0.8, ls="--")
    ax1.axvline(0.1, color="#d62728", lw=0.7, ls=":", alpha=0.5)
    ax1.set_yticks(yp); ax1.set_yticklabels([l for _, l in models_plot], fontsize=7.5)
    ax1.set_xlabel("γ = dα/dT (W m⁻² K⁻²), median & 5–95% CI")
    ax1.set_title("Global-linear γ: structural & prior sensitivity")
    ax1.legend(fontsize=7.2, loc="lower right")

    # Panel 2: Piecewise-linear (gamma_cold vs gamma_warm) vs EA24 & Cooper direct!
    labels = ["EA24 raw\n[-6,0] / [0,15]", "EA24 He23 β=0.175\n[-6,0] / [0,15]",
              "M4 piecewise\n(no LGM pat)", "M5 piecewise\n(Cooper pat)", "Cooper24 total\nλ₂ₓ−λ_LGM / 9K"]
    x = np.arange(len(labels))
    # Cold bars (blue), Warm bars (red)
    cold_vals = [
        ea["broad_slopes"]["cold_-6_to_0"]["raw_BG14"],
        ea["broad_slopes"]["cold_-6_to_0"]["He23_mid_b0.175"],
        bayes["piecewise_linear_3D"]["M4_noLGMPat_He23_DeepMIP"]["gamma_cold"]["p50"],
        bayes["piecewise_linear_3D"]["M5_CooperPat_He23_DeepMIP"]["gamma_cold"]["p50"],
        bayes["cooper2024_direct_total"]["implied_total_slope_Wm2K2"],
    ]
    warm_vals = [
        ea["broad_slopes"]["warm_0_to_15"]["raw_BG14"],
        ea["broad_slopes"]["warm_0_to_15"]["He23_mid_b0.175"],
        bayes["piecewise_linear_3D"]["M4_noLGMPat_He23_DeepMIP"]["gamma_warm"]["p50"],
        bayes["piecewise_linear_3D"]["M5_CooperPat_He23_DeepMIP"]["gamma_warm"]["p50"],
        np.nan,
    ]
    ax2.bar(x - 0.18, cold_vals, 0.34, color="#1f77b4", alpha=0.85, label="Cold regime (ΔT < 0)")
    ax2.bar(x[:4] + 0.18, warm_vals[:4], 0.34, color="#d62728", alpha=0.85, label="Warm regime (ΔT > 0)")
    # Error bars for M4, M5, Cooper
    for idx, (mtag) in [(2, "M4_noLGMPat_He23_DeepMIP"), (3, "M5_CooperPat_He23_DeepMIP")]:
        c = bayes["piecewise_linear_3D"][mtag]["gamma_cold"]
        w = bayes["piecewise_linear_3D"][mtag]["gamma_warm"]
        ax2.errorbar([idx - 0.18], [c["p50"]], yerr=[[c["p50"] - c["p05"]], [c["p95"] - c["p50"]]], fmt="none", ecolor="k", capsize=3)
        ax2.errorbar([idx + 0.18], [w["p50"]], yerr=[[w["p50"] - w["p05"]], [w["p95"] - w["p50"]]], fmt="none", ecolor="k", capsize=3)
    ax2.errorbar([4 - 0.18], [cold_vals[4]], yerr=[1.645 * bayes["cooper2024_direct_total"]["implied_total_slope_sd_Wm2K2"]], fmt="none", ecolor="k", capsize=3)
    ax2.axhline(0, color="k", lw=0.8)
    ax2.set_xticks(x); ax2.set_xticklabels(labels, fontsize=7.0)
    ax2.set_ylabel("γ = dα/dT (W m⁻² K⁻²)")
    ax2.set_title("Cold vs warm feedback derivative γ")
    ax2.legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_bayesian_posteriors_and_regimes.png"), dpi=150)
    plt.close(fig)


def main():
    t0 = time.time()
    print("[1/4] Analyzing analytical forcing bias & EA24 CESM2 continuum...")
    ea = analyze_ea24()
    print(f"  EA24 fig2 Ldiff repro: med diff = {ea['repro_fig2_Ldiff_med_diff']:.2e}, max diff = {ea['repro_fig2_Ldiff_max_diff']:.2e}")
    print(f"  fig3 sum vs Ldiff: med diff col11={ea['fig3_sum_med_diff_c11_CLD']:.4f}, col12={ea['fig3_sum_med_diff_c12_CLDres']:.4f}")

    # Analytical forcing-bias lookup table + centered finite-difference cross-check (eps=1e-4)
    ecs_ea24_pi = ea["f2x_ea24_pi"] / abs(ea["lam_pi_ea24"])
    for b_chk in [0.05, 0.175]:
        eps = 1e-4
        # Exact derivative dF_true/du = f2x_0 * (1 + beta_F)^u (check vs forcing_he23(u+eps)-forcing_he23(-eps) too)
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
        # Secant/effective bias is 0.5x differential bias:
        as_p = -1.25 * (4.0 / (float(forcing_he23(280.0 * (2.0 ** eps), 280.0, 4.0, b_chk)) / eps))
        as_m = -1.25 * (4.0 / (float(forcing_he23(280.0 * (2.0 ** (-eps)), 280.0, 4.0, b_chk)) / (-eps)))
        fd_sec = (as_p - as_m) / (2.0 * eps * 3.2)
        assert abs(fd_sec - 0.5 * an) < 1e-5, f"forcing_bias secant mismatch: {fd_sec} vs {0.5 * an}"
    forcing_bias = {
        f"beta_{b}": round(forcing_bias_dalpha_dt(-1.25, 3.2, b), 4)
        for b in [0.0, 0.0376, 0.05, 0.10, 0.12, 0.15, 0.175, 0.20, 0.25]
    }
    forcing_bias_ea24_pi = {
        f"beta_{b}": round(forcing_bias_dalpha_dt(ea["lam_pi_ea24"], ecs_ea24_pi, b), 4)
        for b in [0.0, 0.0376, 0.05, 0.10, 0.12, 0.15, 0.175, 0.20, 0.25]
    }

    print("[2/4] Analyzing DeepMIP Early Eocene, CMIP5/6, and Da et al. (2025)...")
    dm = analyze_deepmip_and_cmip()

    print("[3/4] Running exact EIV Bayesian quadrature, 3D piecewise, & MCMC convergence...")
    bayes = analyze_bayesian(dm["transitions"])

    print("[4/4] Saving summary JSON and figures...")
    make_figures(ea, dm, bayes)

    # Strip large raw arrays before JSON dump
    ea_clean = {k: v for k, v in ea.items() if not k.startswith("_")}
    bayes_clean = {k: v for k, v in bayes.items() if not k.startswith("_")}
    out = {
        "metadata": {"sign_convention": "alpha = dF_net/dT (negative=stable); gamma = d(alpha)/dT (positive=less stable when warmer)",
                     "runtime_s": round(time.time() - t0, 2)},
        "forcing_bias_analytic_a0m1p25_ecs3p2": forcing_bias,
        "forcing_bias_analytic_ea24_pi": forcing_bias_ea24_pi,
        "ea24_cesm2": ea_clean,
        "deepmip_and_cmip": dm,
        "bayesian": bayes_clean,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"ALL DONE in {time.time() - t0:.1f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()

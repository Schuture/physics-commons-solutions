#!/usr/bin/env python3
"""
PC-002623: Predictive Continuum Modeling and Mechanism-Identifiability Audit for
Loss of Uniform Elongation in Neutron-Irradiated EUROFER97 Steels

Self-contained reproducible analysis script.
Reproduces:
  1. Single-curve calibration on Terentyev et al. (2026) Fig. 21(a) Bridgman stereo-DIC
     true stress-strain curve (0 vs 2.1 dpa, 20 C) for M3 (RSS + two-step Yuan-Erlang
     loop-clearance softening) and seven core no-softening (theta > 0 everywhere) models:
       - M1      : strict Byun-Farrell constant-sigma_PIS strain shift
       - M1b     : partial strain shift + additive offset sigma_0(e+es) + c
       - M1c     : partial strain shift + static RSS obstacles
       - M2a     : homogeneous additive hardening (unmodified theta_0)
       - M2b     : homogeneous RSS obstacle superposition (unmodified theta_0)
       - M2c-Add : homogeneous Kocks-Mecking enhanced dynamic recovery (additive)
       - M2c-RSS : homogeneous Kocks-Mecking enhanced dynamic recovery (RSS)
  2. Zero-fit out-of-sample evaluation across all 43 bulk tensile conditions (33 low-T
     hardened, 10 high-T annealed; 3 reactors: BR2, HFIR, BOR-60; 13 EUROFER97 variants).
  3. Baseline-dependence and Pareto-tradeoff audit demonstrating why bulk (UE_p, sigma_PIS)
     data do not uniquely separate loop-clearance softening from no-softening exhaustion.
  4. Chakin Fig. 7 marker-mean sensitivity, LODO/LOVO cross-validation, elastic Considere,
     Stage-IV, lattice-stress, clearance-kernel, and RSS exponent-p sensitivity sweeps,
     plus Considere root-finder grid convergence and closed-form M2c-Add verification.
  5. Exact-equilibrium implicit 1D Bridgman + Aifantis axisymmetric necking bar simulations
     for Chakin (2025) 21 dpa curves comparing M2b, M1b, M2c-Add, M2c-RSS, perfect
     plasticity (theta = 0), and M3, with mesh convergence and parameter sensitivity.
  6. Four diagnostic figures in figures/ and CSV/JSON tables in results/.

Run command:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 run_analysis.py
"""
import os
import json
import numpy as np
import pandas as pd
from scipy.optimize import brentq, curve_fit, minimize, minimize_scalar
from scipy.linalg import solve_banded
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
FIG_DIR = os.path.join(BASE_DIR, "figures")
OUT_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(FIG_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)


# ==============================================================================
# 1. UNIRRADIATED CONSTITUTIVE LAWS & CONSIDERE SOLVER
# ==============================================================================
def voce4(e, sy0, ssat, er, th4, eps_y=0.002):
    """Extended Voce (Kocks-Mecking Stage III + linear Stage IV) shifted by eps_y=0.002:
       sigma_0(e) = s_sat - (s_sat - s_y0) * exp(-(e - eps_y)/e_r) + theta_IV * (e - eps_y)."""
    de = np.asarray(e, dtype=float) - eps_y
    return ssat - (ssat - sy0) * np.exp(-de / er) + th4 * de


def theta_voce4(e, sy0, ssat, er, th4, eps_y=0.002):
    de = np.asarray(e, dtype=float) - eps_y
    return ((ssat - sy0) / er) * np.exp(-de / er) + th4


def invert_voce_3pt(sy0, uts0, uep0_pct, eps_y=0.002, th4_ratio=0.0):
    """Exact unique inversion of unirradiated (sy0, uts0, UEp0) to Voce (+ optional Stage IV)
    satisfying sig0(eps_y)=sy0, sig0(eu0)=spis0, theta0(eu0)=spis0."""
    eu0 = np.log(1.0 + uep0_pct / 100.0)
    de = max(1e-4, eu0 - eps_y)
    spis0 = uts0 * (1.0 + uep0_pct / 100.0)
    th4 = th4_ratio * spis0
    denom = (spis0 - th4) * de
    H0 = (spis0 - th4 * de - sy0) / denom
    if H0 <= 1.0001:
        x = 1e-4
    else:
        x = brentq(lambda z: (np.exp(z) - 1.0) / z - H0, 1e-7, 45.0, xtol=1e-13)
    er = de / x
    ds = (spis0 - th4) * er * np.exp(x)
    ssat = sy0 + ds

    def sig_fn(e):
        ee = np.asarray(e, dtype=float)
        return ssat - ds * np.exp(-(ee - eps_y) / er) + th4 * (ee - eps_y)

    def th_fn(e):
        ee = np.asarray(e, dtype=float)
        return (ds / er) * np.exp(-(ee - eps_y) / er) + th4

    return sig_fn, th_fn, dict(ssat=ssat, er=er, ds=ds, th4=th4, th_y=ds / er + th4, eu0=eu0, spis0=spis0)


def invert_swift_3pt(sy0, uts0, uep0_pct, eps_y=0.002):
    """Exact unique 3-point inversion of unirradiated (sy0, uts0, UEp0) to Swift power law
    (Byun-Farrell functional form): sigma_0(e) = K * (eps_i + e - eps_y)^n."""
    eu0 = np.log(1.0 + uep0_pct / 100.0)
    de = max(1e-4, eu0 - eps_y)
    spis0 = uts0 * (1.0 + uep0_pct / 100.0)
    ratio = spis0 / sy0
    if ratio <= np.exp(de) + 1e-6:
        ei = 10.0
    else:
        ei = brentq(lambda z: (1.0 + de / z) ** (z + de) - ratio, 1e-7, 10.0, xtol=1e-13)
    n = ei + de
    K = sy0 / (ei ** n)

    def sig_fn(e):
        ee = np.asarray(e, dtype=float)
        return K * (ei + np.maximum(-ei + 1e-9, ee - eps_y)) ** n

    def th_fn(e):
        ee = np.asarray(e, dtype=float)
        return K * n * (ei + np.maximum(-ei + 1e-9, ee - eps_y)) ** (n - 1.0)

    return sig_fn, th_fn, dict(K=K, ei=ei, n=n, eu0=eu0, spis0=spis0)


def first_considere(sf, tf, eps_y=0.002, e_max=0.25, n_grid=5001):
    """Exact FIRST Considere plastic instability: smallest e >= eps_y where theta(e) <= sig(e)."""
    es = np.linspace(eps_y, e_max, n_grid)
    g = tf(es) - sf(es)
    if g[0] <= 0.0:
        return eps_y, float(sf(eps_y)), True
    idx = np.where(g <= 0.0)[0]
    if len(idx) == 0:
        return e_max, float(sf(e_max)), False
    k = int(idx[0])
    eu = brentq(lambda z: float(tf(z) - sf(z)), es[k - 1], es[k], xtol=1e-13)
    return float(eu), float(sf(eu)), False


def clearance_kernel(de, e0_cl, mode="erlang2"):
    """Normalized clearable loop-density decay g(de) and derivative dg/dde."""
    de_pos = np.maximum(0.0, de)
    if mode == "erlang2":
        ex = np.exp(-de_pos / e0_cl)
        g = (1.0 + de_pos / e0_cl) * ex
        dg = -(de_pos / (e0_cl ** 2)) * ex
    elif mode == "exp":
        ex = np.exp(-de_pos / e0_cl)
        g = ex
        dg = -(1.0 / e0_cl) * ex
    elif mode == "avrami15":
        u = np.maximum(1e-12, de_pos) / e0_cl
        ex = np.exp(-(u ** 1.5))
        g = np.where(de_pos <= 0.0, 1.0, ex)
        dg = np.where(de_pos <= 0.0, 0.0, -(1.5 / e0_cl) * (u ** 0.5) * ex)
    elif mode == "avrami20":
        u = de_pos / e0_cl
        ex = np.exp(-(u ** 2))
        g = ex
        dg = -(2.0 / e0_cl) * u * ex
    else:
        raise ValueError(f"Unknown clearance mode: {mode}")
    return g, dg


# ==============================================================================
# 2. CALIBRATE ON TERENTYEV 2026 FIG. 21(a) BRIDGMAN TRUE STRESS-STRAIN CURVE
# ==============================================================================
def calibrate_bridgman_fig21a(slat=250.0):
    df0 = pd.read_csv(os.path.join(DATA_DIR, "terentyev_fig21a_0dpa_20C.csv"))
    df2 = pd.read_csv(os.path.join(DATA_DIR, "terentyev_fig21a_2p1dpa_20C.csv"))
    m0 = df0["true_strain"].values >= 0.008
    e0v, s0v = df0["true_strain"].values[m0], df0["true_stress_MPa"].values[m0]
    m2 = df2["true_strain"].values >= 0.008
    e2v, s2v = df2["true_strain"].values[m2], df2["true_stress_MPa"].values[m2]

    p0, _ = curve_fit(voce4, e0v, s0v, p0=[640, 810, 0.04, 246],
                      bounds=([300, 600, 0.005, 0], [750, 1100, 0.3, 600]))
    sy0_f, ssat_f, er0_f, th4_f = [float(v) for v in p0]
    s0_rmse = float(np.sqrt(np.mean((s0v - voce4(e0v, *p0)) ** 2)))
    eu0 = brentq(lambda e: theta_voce4(e, *p0) - voce4(e, *p0), 0.002, 0.5)
    spis0 = float(voce4(eu0, *p0))

    # Anchor at eps=0.01 for yield-anchored M2a / M2b and M1b offset ratio c / dsy(0.01)
    s0_01 = float(voce4(0.01, *p0))
    s2_01 = float(np.interp(0.01, e2v, s2v))
    dsy_01 = s2_01 - s0_01

    # M1: Strict strain-shift
    r_m1 = minimize(lambda x: np.mean((s2v - voce4(e2v + x[0], *p0)) ** 2), [0.2], bounds=[(0, 0.8)])
    es_m1 = float(r_m1.x[0])
    s2_m1 = voce4(e2v + es_m1, *p0)
    rmse_m1 = float(np.sqrt(r_m1.fun))

    # M1b (no softening): Partial strain-shift + additive offset: sig0(e + es) + c
    def fn_m1b(e, eps_s, c):
        return voce4(e + eps_s, *p0) + c

    p_1b, cov_1b = curve_fit(fn_m1b, e2v, s2v, p0=[0.075, 41.0], bounds=([0.0, -200.0], [1.0, 500.0]))
    err_1b = np.sqrt(np.diag(cov_1b))
    s2_m1b = fn_m1b(e2v, *p_1b)
    rmse_m1b = float(np.sqrt(np.mean((s2v - s2_m1b) ** 2)))
    alpha_c_1b = float(p_1b[1] / dsy_01)  # c / dsy(0.01) = 40.92 / 156.80 = 0.2610
    m1b_fit = dict(
        eps_s=float(p_1b[0]), eps_s_err=float(err_1b[0]),
        c_MPa=float(p_1b[1]), c_err_MPa=float(err_1b[1]),
        dsy_01_MPa=float(dsy_01), alpha_c=alpha_c_1b, rmse=rmse_m1b, pred=s2_m1b
    )

    # M1c (no softening): Partial strain-shift + static RSS obstacles
    def fn_m1c(e, eps_s, s_res):
        return slat + np.sqrt((voce4(e + eps_s, *p0) - slat) ** 2 + s_res ** 2)

    p_1c, cov_1c = curve_fit(fn_m1c, e2v, s2v, p0=[0.065, 240.0], bounds=([0.0, 0.0], [1.0, 1000.0]))
    err_1c = np.sqrt(np.diag(cov_1c))
    s2_m1c = fn_m1c(e2v, *p_1c)
    rmse_m1c = float(np.sqrt(np.mean((s2v - s2_m1c) ** 2)))
    s_1c_y = float(fn_m1c(0.002, *p_1c))
    sobs2_1c = (s_1c_y - slat) ** 2 - (sy0_f - slat) ** 2
    f_res_1c = float((p_1c[1] ** 2) / sobs2_1c)
    m1c_fit = dict(
        eps_s=float(p_1c[0]), eps_s_err=float(err_1c[0]),
        s_res_MPa=float(p_1c[1]), s_res_err_MPa=float(err_1c[1]),
        f_res=f_res_1c, rmse=rmse_m1c, pred=s2_m1c
    )

    # M2a: Homogeneous additive (unmodified theta_0), anchored at eps=0.01
    s2_m2a = voce4(e2v, *p0) + dsy_01
    rmse_m2a = float(np.sqrt(np.mean((s2v - s2_m2a) ** 2)))

    # M2b: Homogeneous RSS (unmodified theta_0), anchored at eps=0.01
    sobs2_01 = (s2_01 - slat) ** 2 - (s0_01 - slat) ** 2
    s2_m2b = slat + np.sqrt((voce4(e2v, *p0) - slat) ** 2 + sobs2_01)
    rmse_m2b = float(np.sqrt(np.mean((s2v - s2_m2b) ** 2)))

    # M2c-Add (no softening): Homogeneous Kocks-Mecking enhanced dynamic recovery (additive)
    # theta(e) = ((ssat - sy0)/er0) * exp(-beta*(e-ey)/er0) + th4 > 0 strictly everywhere
    def fn_m2c_add(e, dsy, beta):
        de = np.maximum(0.0, e - 0.002)
        return sy0_f + dsy + ((ssat_f - sy0_f) / beta) * (1.0 - np.exp(-beta * de / er0_f)) + th4_f * de

    p_2ca, cov_2ca = curve_fit(fn_m2c_add, e2v, s2v, p0=[170.0, 2.9], bounds=([0.0, 1.0], [600.0, 50.0]))
    err_2ca = np.sqrt(np.diag(cov_2ca))
    s2_m2ca = fn_m2c_add(e2v, *p_2ca)
    rmse_m2ca = float(np.sqrt(np.mean((s2v - s2_m2ca) ** 2)))
    kappa_2ca = float((p_2ca[1] - 1.0) / (p_2ca[0] / sy0_f))
    # Anchored-at-0.01 sensitivity fit for M2c-Add
    def fn_m2c_add_anc(e, beta):
        de = np.maximum(0.0, e - 0.002)
        de01 = 0.01 - 0.002
        h01 = ((ssat_f - sy0_f) / beta) * (1.0 - np.exp(-beta * de01 / er0_f)) + th4_f * de01
        return (s2_01 - h01) + ((ssat_f - sy0_f) / beta) * (1.0 - np.exp(-beta * de / er0_f)) + th4_f * de
    p_2ca_anc, _ = curve_fit(fn_m2c_add_anc, e2v, s2v, p0=[2.5], bounds=([1.0], [50.0]))
    rmse_m2ca_anc = float(np.sqrt(np.mean((s2v - fn_m2c_add_anc(e2v, *p_2ca_anc)) ** 2)))
    kappa_2ca_anc = float((p_2ca_anc[0] - 1.0) / (dsy_01 / sy0_f))
    m2c_add_fit = dict(
        dsy_MPa=float(p_2ca[0]), dsy_err_MPa=float(err_2ca[0]),
        beta=float(p_2ca[1]), beta_err=float(err_2ca[1]),
        kappa=kappa_2ca, rmse=rmse_m2ca, pred=s2_m2ca,
        beta_anc01=float(p_2ca_anc[0]), kappa_anc01=kappa_2ca_anc, rmse_anc01=rmse_m2ca_anc
    )

    # M2c-RSS (no softening): Homogeneous Kocks-Mecking enhanced dynamic recovery + RSS
    def fn_m2c_rss(e, sobs, beta):
        de = np.maximum(0.0, e - 0.002)
        sd = (sy0_f - slat) + ((ssat_f - sy0_f) / beta) * (1.0 - np.exp(-beta * de / er0_f)) + th4_f * de
        return slat + np.sqrt(sd ** 2 + sobs ** 2)

    p_2cr, cov_2cr = curve_fit(fn_m2c_rss, e2v, s2v, p0=[400.0, 1.5], bounds=([0.0, 1.0], [1200.0, 50.0]))
    err_2cr = np.sqrt(np.diag(cov_2cr))
    s2_m2cr = fn_m2c_rss(e2v, *p_2cr)
    rmse_m2cr = float(np.sqrt(np.mean((s2v - s2_m2cr) ** 2)))
    kappa_2cr = float((p_2cr[1] - 1.0) / ((p_2cr[0] / (sy0_f - slat)) ** 2))
    m2c_rss_fit = dict(
        sobs_MPa=float(p_2cr[0]), sobs_err_MPa=float(err_2cr[0]),
        beta=float(p_2cr[1]), beta_err=float(err_2cr[1]),
        kappa_sobs2=kappa_2cr, rmse=rmse_m2cr, pred=s2_m2cr
    )

    # Fit M3 variants (erlang2, exp, avrami15, avrami20)
    m3_fits = {}
    for mode in ["erlang2", "exp", "avrami15", "avrami20"]:
        def fn(e, s_cl, e0_cl, s_res, mode=mode):
            g, _ = clearance_kernel(e - 0.002, e0_cl, mode=mode)
            return slat + np.sqrt((voce4(e, *p0) - slat) ** 2 + (s_cl ** 2) * g + s_res ** 2)
        popt, pcov = curve_fit(fn, e2v, s2v, p0=[350, 0.03, 280], bounds=([0, 0.002, 0], [1200, 0.4, 800]))
        perr = np.sqrt(np.diag(pcov))
        pred = fn(e2v, *popt)
        rmse = float(np.sqrt(np.mean((s2v - pred) ** 2)))
        scl, e0_c, sres = [float(v) for v in popt]
        fcl = scl ** 2 / (scl ** 2 + sres ** 2)
        df_dscl = 2 * scl * (sres ** 2) / ((scl ** 2 + sres ** 2) ** 2)
        df_dsres = -2 * sres * (scl ** 2) / ((scl ** 2 + sres ** 2) ** 2)
        fcl_err = float(np.sqrt((df_dscl * perr[0]) ** 2 + (df_dsres * perr[2]) ** 2))
        m3_fits[mode] = dict(s_cl=scl, s_cl_err=float(perr[0]), e0_cl=e0_c, e0_cl_err=float(perr[1]),
                             s_res=sres, s_res_err=float(perr[2]), f_cl=fcl, f_cl_err=fcl_err,
                             rmse=rmse, pred=pred)

    # Continuous theta(eps) curves for M3, M1b, and M2c-Add
    es_fine = np.linspace(0.008, 0.50, 4000)
    sd_f = voce4(es_fine, *p0) - slat
    th0_f = theta_voce4(es_fine, *p0)
    g_f, dg_f = clearance_kernel(es_fine - 0.002, m3_fits["erlang2"]["e0_cl"], "erlang2")
    st_f = np.sqrt(sd_f ** 2 + (m3_fits["erlang2"]["s_cl"] ** 2) * g_f + m3_fits["erlang2"]["s_res"] ** 2)
    th_m3_fine = (sd_f * th0_f + 0.5 * (m3_fits["erlang2"]["s_cl"] ** 2) * dg_f) / st_f
    th_m1b_fine = theta_voce4(es_fine + m1b_fit["eps_s"], *p0)
    th_m2ca_fine = ((ssat_f - sy0_f) / er0_f) * np.exp(-m2c_add_fit["beta"] * (es_fine - 0.002) / er0_f) + th4_f

    m_dip = es_fine <= 0.08
    imin = int(np.argmin(th_m3_fine[m_dip]))
    m_rec = (es_fine > es_fine[imin]) & (es_fine <= 0.12)
    imax_rec = int(np.where(m_rec)[0][np.argmax(th_m3_fine[m_rec])])
    theta_dip_info = dict(
        eps_dip=float(es_fine[imin]), theta_dip_MPa=float(th_m3_fine[imin]),
        eps_rec=float(es_fine[imax_rec]), theta_rec_MPa=float(th_m3_fine[imax_rec]),
    )

    # Windowed tangent hardening rate theta(eps) audit
    theta_windows = []
    for a, b in [(0.02, 0.05), (0.05, 0.12), (0.12, 0.20), (0.20, 0.35), (0.35, 0.50)]:
        mw = (e2v >= a) & (e2v <= b)
        theta_windows.append(dict(
            window=f"[{a:.2f},{b:.2f}]",
            obs=float(np.polyfit(e2v[mw], s2v[mw], 1)[0]),
            unirr=float(np.polyfit(e2v[mw], voce4(e2v[mw], *p0), 1)[0]),
            M1=float(np.polyfit(e2v[mw], s2_m1[mw], 1)[0]),
            M1b=float(np.polyfit(e2v[mw], s2_m1b[mw], 1)[0]),
            M1c=float(np.polyfit(e2v[mw], s2_m1c[mw], 1)[0]),
            M2b=float(np.polyfit(e2v[mw], s2_m2b[mw], 1)[0]),
            M2c_Add=float(np.polyfit(e2v[mw], s2_m2ca[mw], 1)[0]),
            M2c_RSS=float(np.polyfit(e2v[mw], s2_m2cr[mw], 1)[0]),
            M3_erlang2=float(np.polyfit(e2v[mw], m3_fits["erlang2"]["pred"][mw], 1)[0]),
            M3_avrami20=float(np.polyfit(e2v[mw], m3_fits["avrami20"]["pred"][mw], 1)[0]),
        ))

    # Microscopic consistency check against Yuan et al. (2025): d_L = 7.0 nm, b = 0.248 nm, M = 3.06
    e0_er = m3_fits["erlang2"]["e0_cl"]
    chi_yuan = 0.248 / (3.06 * 7.0 * e0_er)
    eps_half = 1.67834699 * e0_er  # exact root of (1+u)e^{-u} = 0.5

    return dict(
        e0v=e0v, s0v=s0v, e2v=e2v, s2v=s2v,
        p0=[float(v) for v in p0], s0_rmse=s0_rmse, eu0=float(eu0), spis0=spis0,
        es_m1=es_m1, rmse_m1=rmse_m1, rmse_m2a=rmse_m2a, rmse_m2b=rmse_m2b,
        s2_m1=s2_m1, s2_m2a=s2_m2a, s2_m2b=s2_m2b,
        m1b_fit=m1b_fit, m1c_fit=m1c_fit, m2c_add_fit=m2c_add_fit, m2c_rss_fit=m2c_rss_fit,
        m3_fits=m3_fits,
        es_fine=es_fine, th_m3_fine=th_m3_fine, th_m1b_fine=th_m1b_fine, th_m2ca_fine=th_m2ca_fine,
        theta_dip_info=theta_dip_info, theta_windows=theta_windows,
        chi_yuan=chi_yuan, eps_half_pct=eps_half * 100.0
    )


# ==============================================================================
# 3. BUILD UNIFIED 43-CONDITION MULTI-REACTOR BULK DATASET (100% CSV-DRIVEN)
# ==============================================================================
CHAKIN_PANEL_MAP = {
    "980_780_330C_25C":  ("980/780",  20.8, 330.0,  25.0, [0, 1],    [2]),
    "980_780_330C_325C": ("980/780",  20.8, 330.0, 325.0, [0, 1, 2], [3, 4]),
    "1100_700_330C_25C": ("1100/700", 22.1, 330.0,  25.0, [0, 1],    [2, 3]),
    "1100_700_330C_325C":("1100/700", 22.1, 330.0, 325.0, [0, 1, 2], [3, 4]),
    "980_780_540C_25C":  ("980/780",  19.2, 540.0,  25.0, [0, 1],    [2, 3, 4]),
    "980_780_540C_550C": ("980/780",  19.2, 540.0, 550.0, [0, 1, 2], [3, 4]),
    "1100_700_540C_25C": ("1100/700", 23.3, 540.0,  25.0, [0, 1],    [2, 3, 4]),
    "1100_700_540C_550C":("1100/700", 23.3, 540.0, 550.0, [0],       [1, 2, 3]),
}


def build_master_dataset():
    master = []

    # A. Bhattacharya et al. (2021), Fusion Eng. Des. 173, 112935 (Tables A1 & A2, HFIR, 2.94-3.24 dpa)
    df_b = pd.read_csv(os.path.join(DATA_DIR, "bhattacharya2021_tableA1A2.csv"))
    for _, r in df_b.iterrows():
        master.append(dict(
            dataset="Bhattacharya2021", reactor="HFIR", variant=r["steel"],
            label=f"{r['steel']}@{int(r['Ttest_C'])}C",
            dose=3.09, Tirr=300.0, Ttest=float(r["Ttest_C"]),
            sy0=float(r["ys_unirr_MPa"]), uts0=float(r["uts_unirr_MPa"]), uep0=float(r["uep_unirr_pct"]),
            sy1=float(r["ys_irr_MPa"]), uts1=float(r["uts_irr_MPa"]), uep1=float(r["uep_irr_pct"])
        ))

    # B. Chakin et al. (Nov 2025), Nucl. Mater. Energy 45, 102034 (BOR-60, 19.2-23.3 dpa)
    df_cs = pd.read_csv(os.path.join(DATA_DIR, "chakin2025_extracted_summary.csv"))
    for pnl, (var, dpa, tirr, tt, u_idx, i_idx) in CHAKIN_PANEL_MAP.items():
        sub = df_cs[df_cs["panel"] == pnl]
        u = sub[sub["curve_idx"].isin(u_idx)]
        ir = sub[sub["curve_idx"].isin(i_idx)]
        master.append(dict(
            dataset="Chakin2025", reactor="BOR-60", variant=var,
            label=f"{var}_{int(tirr)}C->{int(tt)}C",
            dose=dpa, Tirr=tirr, Ttest=tt,
            sy0=float(u["ys_MPa"].mean()), uts0=float(u["uts_MPa"].mean()), uep0=float(u["ue_p_pct"].mean()),
            sy1=float(ir["ys_MPa"].mean()), uts1=float(ir["uts_MPa"].mean()), uep1=float(ir["ue_p_pct"].mean())
        ))

    # C. Terentyev et al. (Oct 2026), J. Nucl. Mater. 635, 157169 (BR2, Batch 4, 0.7 & 1.4 dpa, Fig. 20)
    df_u = pd.read_csv(os.path.join(DATA_DIR, "terentyev2026_fig20_unirr.csv"))
    piv_u = df_u.pivot_table(index="Ttest_nom", columns="metric", values="value", aggfunc="mean")
    b4_unirr = {int(t): (float(piv_u.loc[t, "YS_MPa"]), float(piv_u.loc[t, "UTS_MPa"]), float(piv_u.loc[t, "UE_pct"]))
                for t in piv_u.index}
    w275 = (275.0 - 25.0) / (300.0 - 25.0)
    b4_unirr[275] = tuple(b4_unirr[25][k] + w275 * (b4_unirr[300][k] - b4_unirr[25][k]) for k in range(3))

    df20 = pd.read_csv(os.path.join(DATA_DIR, "terentyev2026_fig20_clean.csv"))
    piv = df20.pivot_table(index=["Tirr_C", "dose_dpa", "Ttest_nom"], columns="metric",
                           values="value", aggfunc="mean").reset_index()
    for _, r in piv.iterrows():
        if pd.isna(r["YS_MPa"]) or pd.isna(r["UTS_MPa"]) or pd.isna(r["UE_pct"]):
            continue
        tt = int(r["Ttest_nom"])
        if tt not in b4_unirr:
            continue
        sy0, u0, e0 = b4_unirr[tt]
        master.append(dict(
            dataset="Terentyev2026_B4", reactor="BR2", variant="Batch4",
            label=f"B4_{r['dose_dpa']}dpa_{int(r['Tirr_C'])}C->{tt}C",
            dose=float(r["dose_dpa"]), Tirr=float(r["Tirr_C"]), Ttest=float(tt),
            sy0=sy0, uts0=u0, uep0=e0,
            sy1=float(r["YS_MPa"]), uts1=float(r["UTS_MPa"]), uep1=float(r["UE_pct"])
        ))
    return pd.DataFrame(master), b4_unirr


# ==============================================================================
# 4. EVALUATE ALL 8 CORE MODELS (7 NO-SOFTENING + M3) ON EVERY BULK CONDITION
# ==============================================================================
MODEL_KEYS = ["M1", "M1b", "M1c", "M2a", "M2b", "M2cA", "M2cR", "M3"]


def eval_m1b_row(sig0, th0, meta, sy0, sy1, alpha_c, eps_y=0.002, n_grid=5001):
    """Partial strain-shift + additive offset: sigma(e) = sigma_0(e + es) + c, c = alpha_c * dsy."""
    dsy = sy1 - sy0
    if dsy <= 1.0:
        eu, pis, _ = first_considere(lambda e: sig0(e) + dsy, th0, eps_y=eps_y, n_grid=n_grid)
        return float((np.exp(eu) - 1.0) * 100.0), float(pis)
    c = alpha_c * dsy
    target = sy1 - c
    if target >= meta["spis0"]:
        return 0.0, float(sy1)
    if target <= sy0 + 1e-12:
        eu, pis, _ = first_considere(lambda e: sig0(e) + dsy, th0, eps_y=eps_y, n_grid=n_grid)
        return float((np.exp(eu) - 1.0) * 100.0), float(pis)
    esh = brentq(lambda z: float(sig0(z) - target), eps_y, meta["eu0"], xtol=1e-13) - eps_y
    eu, pis, hit0 = first_considere(lambda e: sig0(e + esh) + c, lambda e: th0(e + esh),
                                    eps_y=eps_y, n_grid=n_grid)
    if hit0:
        return 0.0, float(sy1)
    return float((np.exp(eu) - 1.0) * 100.0), float(pis)


def eval_m1c_row(sig0, th0, meta, sy0, sy1, f_res, slat_frac=0.45, eps_y=0.002, n_grid=5001):
    """Partial strain-shift + static RSS obstacles (no softening)."""
    dsy = sy1 - sy0
    if dsy <= 1.0:
        eu, pis, _ = first_considere(lambda e: sig0(e) + dsy, th0, eps_y=eps_y, n_grid=n_grid)
        return float((np.exp(eu) - 1.0) * 100.0), float(pis)
    sl = slat_frac * sy0
    sd0 = sy0 - sl
    sobs2 = (sy1 - sl) ** 2 - sd0 ** 2
    sres2 = f_res * sobs2
    f_sh = 1.0 - f_res
    if f_sh <= 1e-12:
        sf = lambda e: sl + np.sqrt((sig0(e) - sl) ** 2 + sobs2)
        tf = lambda e: ((sig0(e) - sl) / np.sqrt((sig0(e) - sl) ** 2 + sobs2)) * th0(e)
        eu, pis, _ = first_considere(sf, tf, eps_y=eps_y, n_grid=n_grid)
        return float((np.exp(eu) - 1.0) * 100.0), float(pis)
    sig_target = sl + np.sqrt(sd0 ** 2 + f_sh * sobs2)
    if sig_target >= meta["spis0"]:
        return 0.0, float(sy1)
    esh = brentq(lambda z: float(sig0(z) - sig_target), eps_y, meta["eu0"], xtol=1e-13) - eps_y
    sf = lambda e: sl + np.sqrt((sig0(e + esh) - sl) ** 2 + sres2)
    tf = lambda e: ((sig0(e + esh) - sl) / np.sqrt((sig0(e + esh) - sl) ** 2 + sres2)) * th0(e + esh)
    eu, pis, hit0 = first_considere(sf, tf, eps_y=eps_y, n_grid=n_grid)
    if hit0:
        return 0.0, float(sy1)
    return float((np.exp(eu) - 1.0) * 100.0), float(pis)


def eval_m2c_add_row(sig0, th0, meta, sy0, sy1, kappa_add, eps_y=0.002, n_grid=5001):
    """Homogeneous Kocks-Mecking enhanced dynamic recovery (additive, strictly theta > 0)."""
    dsy = sy1 - sy0
    if dsy <= 1.0:
        eu, pis, _ = first_considere(lambda e: sig0(e) + dsy, th0, eps_y=eps_y, n_grid=n_grid)
        return float((np.exp(eu) - 1.0) * 100.0), float(pis), 0.0
    beta = 1.0 + kappa_add * (dsy / sy0)
    ds_v, er_v, th4_v = meta["ds"], meta["er"], meta["th4"]

    def sf(e):
        de = np.maximum(0.0, np.asarray(e, dtype=float) - eps_y)
        return sy1 + (ds_v / beta) * (1.0 - np.exp(-beta * de / er_v)) + th4_v * de

    def tf(e):
        de = np.maximum(0.0, np.asarray(e, dtype=float) - eps_y)
        return (ds_v / er_v) * np.exp(-beta * de / er_v) + th4_v

    eu, pis, _ = first_considere(sf, tf, eps_y=eps_y, n_grid=n_grid)
    # Closed-form verification when th4_v == 0
    cf_err = 0.0
    if th4_v == 0.0:
        th_y0 = ds_v / er_v
        if th_y0 <= sy1:
            eu_cf = eps_y
        else:
            eu_cf = eps_y + (er_v / beta) * np.log((th_y0 + ds_v / beta) / (sy1 + ds_v / beta))
        cf_err = abs(eu - eu_cf)
    return float((np.exp(eu) - 1.0) * 100.0), float(pis), float(cf_err)


def eval_m2c_rss_row(sig0, th0, meta, sy0, sy1, kappa_rss, slat_frac=0.45, eps_y=0.002, n_grid=5001):
    """Homogeneous Kocks-Mecking enhanced dynamic recovery + RSS (strictly theta > 0)."""
    dsy = sy1 - sy0
    if dsy <= 1.0:
        eu, pis, _ = first_considere(lambda e: sig0(e) + dsy, th0, eps_y=eps_y, n_grid=n_grid)
        return float((np.exp(eu) - 1.0) * 100.0), float(pis)
    sl = slat_frac * sy0
    sd0 = sy0 - sl
    sobs2 = (sy1 - sl) ** 2 - sd0 ** 2
    beta = 1.0 + kappa_rss * (sobs2 / (sd0 ** 2))
    ds_v, er_v, th4_v = meta["ds"], meta["er"], meta["th4"]

    def sf(e):
        de = np.maximum(0.0, np.asarray(e, dtype=float) - eps_y)
        sd = sd0 + (ds_v / beta) * (1.0 - np.exp(-beta * de / er_v)) + th4_v * de
        return sl + np.sqrt(sd ** 2 + sobs2)

    def tf(e):
        de = np.maximum(0.0, np.asarray(e, dtype=float) - eps_y)
        sd = sd0 + (ds_v / beta) * (1.0 - np.exp(-beta * de / er_v)) + th4_v * de
        thd = (ds_v / er_v) * np.exp(-beta * de / er_v) + th4_v
        return (sd / np.sqrt(sd ** 2 + sobs2)) * thd

    eu, pis, _ = first_considere(sf, tf, eps_y=eps_y, n_grid=n_grid)
    return float((np.exp(eu) - 1.0) * 100.0), float(pis)


def evaluate_models_on_row(r, e0_cl, f_cl, alpha_c=0.2610, f_res_1c=0.2949,
                           kappa_2ca=7.111, kappa_2cr=0.527, mode="erlang2",
                           slat_frac=0.45, th4_ratio=0.0, n_grid=5001, eps_y=0.002):
    sy0, uts0, uep0, sy1 = r["sy0"], r["uts0"], r["uep0"], r["sy1"]
    sig0, th0, meta = invert_voce_3pt(sy0, uts0, uep0, eps_y=eps_y, th4_ratio=th4_ratio)
    eu0, spis0 = meta["eu0"], meta["spis0"]
    dsy = sy1 - sy0
    sl = slat_frac * sy0
    pis_obs = r["uts1"] * (1.0 + r["uep1"] / 100.0)

    # Annealed / slightly softened high-T condition (no net irradiation hardening)
    if sy1 <= sy0 + 1.0:
        sf = lambda e: sig0(e) + dsy
        eu_a, pis_a, _ = first_considere(sf, th0, eps_y=eps_y, n_grid=n_grid)
        ue_a = float((np.exp(eu_a) - 1.0) * 100.0)
        return dict(
            PIS0=spis0, PIS_obs=pis_obs, dSy=dsy, dPIS_obs=pis_obs - spis0,
            M1_UE=ue_a, M1b_UE=ue_a, M1c_UE=ue_a, M2a_UE=ue_a, M2b_UE=ue_a,
            M2cA_UE=ue_a, M2cR_UE=ue_a, M3_UE=ue_a,
            M1_PIS=pis_a, M1b_PIS=pis_a, M1c_PIS=pis_a, M2a_PIS=pis_a, M2b_PIS=pis_a,
            M2cA_PIS=pis_a, M2cR_PIS=pis_a, M3_PIS=pis_a,
            M2cA_cf_err=0.0,
        )

    sobs2 = (sy1 - sl) ** 2 - (sy0 - sl) ** 2
    scl2, sres2 = f_cl * sobs2, (1.0 - f_cl) * sobs2

    # M1: Strict Byun-Farrell strain-shift (constant sigma_PIS)
    if sy1 >= spis0:
        ue1, pis1 = 0.0, float(sy1)
    else:
        esh = brentq(lambda z: float(sig0(z) - sy1), eps_y, eu0, xtol=1e-13)
        ue1 = float((np.exp(max(0.0, eu0 - esh + eps_y)) - 1.0) * 100.0)
        pis1 = float(spis0)

    # M1b: Partial strain-shift + additive offset
    ue1b, pis1b = eval_m1b_row(sig0, th0, meta, sy0, sy1, alpha_c, eps_y=eps_y, n_grid=n_grid)

    # M1c: Partial strain-shift + static RSS obstacles
    ue1c, pis1c = eval_m1c_row(sig0, th0, meta, sy0, sy1, f_res_1c, slat_frac=slat_frac, eps_y=eps_y, n_grid=n_grid)

    # M2a: Homogeneous additive hardening (unmodified theta_0)
    eu2a, pis2a, _ = first_considere(lambda e: sig0(e) + dsy, th0, eps_y=eps_y, n_grid=n_grid)
    ue2a = float((np.exp(eu2a) - 1.0) * 100.0)

    # M2b: Homogeneous RSS obstacle superposition (unmodified theta_0)
    def sf2b(e):
        sd = sig0(e) - sl
        return sl + np.sqrt(sd ** 2 + sobs2)

    def tf2b(e):
        sd = sig0(e) - sl
        return (sd / np.sqrt(sd ** 2 + sobs2)) * th0(e)

    eu2b, pis2b, _ = first_considere(sf2b, tf2b, eps_y=eps_y, n_grid=n_grid)
    ue2b = float((np.exp(eu2b) - 1.0) * 100.0)

    # M2c-Add & M2c-RSS: Homogeneous Kocks-Mecking enhanced dynamic recovery (no softening)
    ue2ca, pis2ca, cf_err = eval_m2c_add_row(sig0, th0, meta, sy0, sy1, kappa_2ca, eps_y=eps_y, n_grid=n_grid)
    ue2cr, pis2cr = eval_m2c_rss_row(sig0, th0, meta, sy0, sy1, kappa_2cr, slat_frac=slat_frac, eps_y=eps_y, n_grid=n_grid)

    # M3: Coupled RSS + two-step Yuan-Erlang loop-clearance softening
    def sf3(e):
        sd = sig0(e) - sl
        g, _ = clearance_kernel(e - eps_y, e0_cl, mode=mode)
        return sl + np.sqrt(sd ** 2 + scl2 * g + sres2)

    def tf3(e):
        sd = sig0(e) - sl
        g, dg = clearance_kernel(e - eps_y, e0_cl, mode=mode)
        st = np.sqrt(sd ** 2 + scl2 * g + sres2)
        return (sd * th0(e) + 0.5 * scl2 * dg) / st

    eu3, pis3, _ = first_considere(sf3, tf3, eps_y=eps_y, n_grid=n_grid)
    ue3 = float((np.exp(eu3) - 1.0) * 100.0)

    return dict(
        PIS0=spis0, PIS_obs=pis_obs, dSy=dsy, dPIS_obs=pis_obs - spis0,
        M1_UE=ue1, M1b_UE=ue1b, M1c_UE=ue1c, M2a_UE=ue2a, M2b_UE=ue2b,
        M2cA_UE=ue2ca, M2cR_UE=ue2cr, M3_UE=ue3,
        M1_PIS=pis1, M1b_PIS=pis1b, M1c_PIS=pis1c, M2a_PIS=pis2a, M2b_PIS=pis2b,
        M2cA_PIS=pis2ca, M2cR_PIS=pis2cr, M3_PIS=pis3,
        M2cA_cf_err=cf_err,
    )


def evaluate_dataset(df, e0_cl, f_cl, **kwargs):
    rows = []
    for _, r in df.iterrows():
        out = evaluate_models_on_row(r, e0_cl, f_cl, **kwargs)
        rows.append({**r.to_dict(), **out})
    return pd.DataFrame(rows)


def compute_metrics(df_eval, keys=MODEL_KEYS):
    res = {}
    for m in keys:
        pred_u = df_eval[f"{m}_UE"].values
        obs_u = df_eval["uep1"].values
        eu = pred_u - obs_u
        ep = df_eval[f"{m}_PIS"].values - df_eval["PIS_obs"].values
        r_corr = float(np.corrcoef(pred_u, obs_u)[0, 1]) if (
            len(df_eval) > 2 and np.std(pred_u) > 1e-6
        ) else np.nan
        n_false_zero = int(((pred_u == 0.0) & (obs_u > 0.0)).sum())
        res[m] = dict(
            mean_UE=float(np.mean(pred_u)),
            UE_RMSE=float(np.sqrt(np.mean(eu ** 2))),
            UE_MAE=float(np.mean(np.abs(eu))),
            UE_bias=float(np.mean(eu)),
            UE_r=r_corr,
            PIS_RMSE=float(np.sqrt(np.mean(ep ** 2))),
            PIS_MAE=float(np.mean(np.abs(ep))),
            PIS_bias=float(np.mean(ep)),
            n_false_zero=n_false_zero,
        )
    return res


# ==============================================================================
# 5. LEAVE-ONE-DATASET-OUT (LODO) & LEAVE-ONE-VARIANT-OUT (LOVO) CV
# ==============================================================================
def fit_m3_on_subset(df_sub, mode="erlang2", slat_frac=0.45):
    """Jointly optimize (e0_cl, f_cl) on a training subset of bulk low-T conditions."""
    low = df_sub[df_sub["Tirr"] <= 350.0]

    def obj(x):
        e0_c, f_c = x
        if not (0.004 <= e0_c <= 0.15 and 0.1 <= f_c <= 0.99):
            return 1e6
        ev = evaluate_dataset(low, e0_c, f_c, mode=mode, slat_frac=slat_frac, n_grid=2001)
        ue_mse = np.mean((ev["M3_UE"] - ev["uep1"]) ** 2)
        pis_mse = np.mean(((ev["M3_PIS"] - ev["PIS_obs"]) / 50.0) ** 2)
        return float(ue_mse + 0.25 * pis_mse)

    best = (1e9, (0.025, 0.6))
    for ec in np.linspace(0.010, 0.055, 7):
        for fc in np.linspace(0.35, 0.85, 7):
            v = obj((ec, fc))
            if v < best[0]:
                best = (v, (ec, fc))
    res = minimize(obj, best[1], method="Nelder-Mead", options={"xatol": 2e-3, "fatol": 2e-4, "maxiter": 80})
    return float(res.x[0]), float(res.x[1])


def fit_1param_on_subset(df_sub, model_kind, bounds):
    """Optimize 1-parameter no-softening models (M1b alpha_c, M2c-Add kappa, M2c-RSS kappa)."""
    low = df_sub[df_sub["Tirr"] <= 350.0]
    pis_obs = low["uts1"].values * (1.0 + low["uep1"].values / 100.0)

    def eval_vec(df_t, par):
        ues, piss = [], []
        for _, r in df_t.iterrows():
            sig0, th0, meta = invert_voce_3pt(r["sy0"], r["uts0"], r["uep0"])
            if model_kind == "M1b":
                u, p = eval_m1b_row(sig0, th0, meta, r["sy0"], r["sy1"], par, n_grid=2001)
            elif model_kind == "M2cA":
                u, p, _ = eval_m2c_add_row(sig0, th0, meta, r["sy0"], r["sy1"], par, n_grid=2001)
            elif model_kind == "M2cR":
                u, p = eval_m2c_rss_row(sig0, th0, meta, r["sy0"], r["sy1"], par, n_grid=2001)
            else:
                raise ValueError(model_kind)
            ues.append(u)
            piss.append(p)
        return np.array(ues), np.array(piss)

    def obj(par):
        u, p = eval_vec(low, par)
        return float(np.mean((u - low["uep1"].values) ** 2) + 0.25 * np.mean(((p - pis_obs) / 50.0) ** 2))

    res = minimize_scalar(obj, bounds=bounds, method="bounded")
    return float(res.x), eval_vec


# ==============================================================================
# 6. EXACT-EQUILIBRIUM IMPLICIT 1D AXISYMMETRIC NECKING BAR (CHAKIN 2025)
# ==============================================================================
def simulate_tensile_bar(sig_flow_fn, L0=10.0, D0=2.0, Nz=161, de=1e-4, e_max=0.10,
                         delta0=1e-3, m_rate=0.008, ell_g=1.0, c_aif=0.25, use_bridgman=True):
    """Implicit Backward-Euler 1D axisymmetric viscoplastic necking bar satisfying EXACT
    local axial force equilibrium at every node z0 and every timestep."""
    z0 = np.linspace(0.0, L0, Nz)
    dz0 = L0 / (Nz - 1)
    w = np.ones(Nz) * dz0
    w[0] *= 0.5
    w[-1] *= 0.5
    A_nom = np.pi * (D0 / 2.0) ** 2
    A0 = A_nom * (1.0 - delta0 * np.sin(np.pi * z0 / L0) ** 2)
    eps = np.full(Nz, 0.002)
    e_macro = float(np.sum(w * np.exp(eps)) / L0 - 1.0)
    sig_ref = float(sig_flow_fn(0.002))

    def eval_W(ev):
        A = A0 * np.exp(-ev)
        a = np.sqrt(A / np.pi)
        if use_bridgman:
            dz_half = 0.5 * (np.exp(ev[:-1]) + np.exp(ev[1:])) * dz0
            da_dz_half = (a[1:] - a[:-1]) / dz_half
            d2a = np.zeros(Nz)
            d2a[1:-1] = 2.0 * (da_dz_half[1:] - da_dz_half[:-1]) / (dz_half[1:] + dz_half[:-1])
            d2a[0] = 2.0 * da_dz_half[0] / dz_half[0]
            d2a[-1] = -2.0 * da_dz_half[-1] / dz_half[-1]
            zr = a * d2a
            zeta = 0.5 * (zr + np.sqrt(zr * zr + 1e-6))
            B = np.where(zeta > 1e-4, (1.0 + 2.0 / zeta) * np.log(1.0 + 0.5 * zeta), 1.0 + 0.25 * zeta)
        else:
            B = np.ones(Nz)
        if c_aif > 0.0 and ell_g > 0.0:
            d2e = np.zeros(Nz)
            d2e[1:-1] = (ev[2:] - 2.0 * ev[1:-1] + ev[:-2]) / (dz0 ** 2)
            d2e[0] = 2.0 * (ev[1] - ev[0]) / (dz0 ** 2)
            d2e[-1] = 2.0 * (ev[-2] - ev[-1]) / (dz0 ** 2)
            sig = np.maximum(1.0, sig_flow_fn(ev) - c_aif * sig_ref * (ell_g ** 2) * d2e)
        else:
            sig = np.maximum(1.0, sig_flow_fn(ev))
        return A, B, sig, A * B * sig

    n_steps = int(round((e_max - e_macro) / de))
    e_hist = np.zeros(n_steps + 1)
    s_hist = np.zeros(n_steps + 1)
    emax_loc = np.zeros(n_steps + 1)
    max_eq_res = 0.0
    max_L_res = 0.0

    _, _, _, W = eval_W(eps)
    inv_m = 1.0 / m_rate
    lt = eps - inv_m * np.log(W)
    cm = np.max(lt)
    S = np.sum(w * np.exp(lt - cm)) / L0
    logF = -m_rate * (cm + np.log(S))
    u = inv_m * (logF - np.log(W))
    e_hist[0] = e_macro
    s_hist[0] = float(np.exp(logF) / A_nom)
    emax_loc[0] = float(np.max(eps))

    for k in range(n_steps):
        e_target = e_macro + de
        eps_old = eps.copy()
        u_cur = u.copy()
        lF = logF

        def eval_phi(uv):
            ev = eps_old + de * np.exp(np.clip(uv, -40.0, 20.0))
            _, _, _, Wv = eval_W(ev)
            return np.log(Wv) + m_rate * uv, ev

        for _ in range(30):
            phi, ev = eval_phi(u_cur)
            r_eq = phi - lF
            r_L = float(np.sum(w * np.exp(ev)) / L0 - (1.0 + e_target))
            if max(float(np.max(np.abs(r_eq))), abs(r_L)) < 1e-11:
                break
            h = 1e-7
            ab = np.zeros((3, Nz))
            for col in range(3):
                du = np.zeros(Nz)
                du[col::3] = h
                phi_p, _ = eval_phi(u_cur + du)
                dphi = (phi_p - phi) / h
                idx = np.arange(col, Nz, 3)
                ab[1, idx] = dphi[idx]
                im1 = idx[idx > 0] - 1
                ab[0, im1 + 1] = dphi[im1]
                ip1 = idx[idx < Nz - 1] + 1
                ab[2, ip1 - 1] = dphi[ip1]
            v1 = solve_banded((1, 1), ab, -r_eq)
            v2 = solve_banded((1, 1), ab, np.ones(Nz))
            g_L = (w / L0) * np.exp(ev) * de * np.exp(np.clip(u_cur, -40.0, 20.0))
            dlF = (-r_L - float(np.dot(g_L, v1))) / float(np.dot(g_L, v2))
            du_step = v1 + dlF * v2
            merit0 = float(np.dot(r_eq, r_eq)) + (1e2 * r_L) ** 2
            alpha = min(1.0, 3.0 / max(1e-12, float(np.max(np.abs(du_step)))))
            while alpha > 1e-5:
                u_try = u_cur + alpha * du_step
                lF_try = lF + alpha * dlF
                phi_t, ev_t = eval_phi(u_try)
                req_t = phi_t - lF_try
                rL_t = float(np.sum(w * np.exp(ev_t)) / L0 - (1.0 + e_target))
                if float(np.dot(req_t, req_t)) + (1e2 * rL_t) ** 2 < merit0:
                    break
                alpha *= 0.5
            u_cur = u_cur + alpha * du_step
            lF = lF + alpha * dlF

        ev = eps_old + de * np.exp(np.clip(u_cur, -40.0, 20.0))
        _, _, _, W_n = eval_W(ev)
        F_vec = W_n * np.exp(m_rate * u_cur)
        F_mean = float(np.mean(F_vec))
        eq_res = float(np.max(np.abs(F_vec - F_mean)) / F_mean)
        L_res = abs(float(np.sum(w * np.exp(ev)) / L0 - (1.0 + e_target)))
        max_eq_res = max(max_eq_res, eq_res)
        max_L_res = max(max_L_res, L_res)

        eps = ev
        u = u_cur
        logF = lF
        e_macro = e_target
        e_hist[k + 1] = e_macro
        s_hist[k + 1] = F_mean / A_nom
        emax_loc[k + 1] = float(np.max(eps))
        if emax_loc[k + 1] > 1.2:
            e_hist, s_hist, emax_loc = e_hist[:k + 2], s_hist[:k + 2], emax_loc[:k + 2]
            break
    return e_hist, s_hist, emax_loc, max_eq_res, max_L_res


def bar_peak_and_slopes(eh, sh):
    """O(de^2) quadratic peak interpolation + post-peak normalized slopes (ds/de)/s0."""
    im = int(np.argmax(sh))
    if 0 < im < len(sh) - 1:
        y0, y1, y2 = sh[im - 1], sh[im], sh[im + 1]
        denom = (y0 - 2.0 * y1 + y2)
        if denom < -1e-14:
            delta = 0.5 * (y0 - y2) / denom
            epk = float(eh[im] + delta * (eh[im + 1] - eh[im]))
            spk = float(y1 - 0.25 * (y0 - y2) * delta)
        else:
            epk, spk = float(eh[im]), float(sh[im])
    else:
        epk, spk = float(eh[im]), float(sh[im])
    sl05 = float((np.interp(epk + 0.005, eh, sh) - spk) / (0.005 * spk)) if eh[-1] >= epk + 0.005 else np.nan
    sl10 = float((np.interp(epk + 0.010, eh, sh) - spk) / (0.010 * spk)) if eh[-1] >= epk + 0.010 else np.nan
    sl15 = float((np.interp(epk + 0.015, eh, sh) - spk) / (0.015 * spk)) if eh[-1] >= epk + 0.015 else np.nan
    sl20 = float((np.interp(epk + 0.020, eh, sh) - spk) / (0.020 * spk)) if eh[-1] >= epk + 0.020 else np.nan
    return epk, spk, sl05, sl10, sl15, sl20


def fit_chakin_unirr_curve(fn):
    df = pd.read_csv(os.path.join(DATA_DIR, fn))
    e_eng = df["eng_strain_pct"].values / 100.0
    s_eng = df["eng_stress_MPa"].values
    im = int(np.argmax(s_eng))
    eu, su = e_eng[:im + 1], s_eng[:im + 1]
    uts = su[-1]
    m_el = (su > 0.2 * uts) & (su < 0.65 * uts)
    Eapp, bel = np.polyfit(eu[m_el], su[m_el], 1)
    ep_e = eu - (su - bel) / Eapp
    m = ep_e >= 0.0018
    ep, st = np.log(1.0 + ep_e[m]), su[m] * (1.0 + ep_e[m])
    th4 = 246.5 * (uts / 685.0)
    p, _ = curve_fit(lambda e, sy, ds, er: sy + ds * (1.0 - np.exp(-(e - 0.002) / er)) + th4 * (e - 0.002),
                     ep, st, p0=[st[0], 180, 0.02], bounds=([100, 1, 1e-3], [1200, 800, 0.3]))
    return p, th4, Eapp, bel


# ==============================================================================
# MAIN EXECUTION
# ==============================================================================
def main():
    print("=" * 84)
    print("PC-002623: PREDICTIVE CONTINUUM MODELING & NO-SOFTENING IDENTIFIABILITY AUDIT")
    print("=" * 84)

    # 1. Bridgman Fig. 21(a) Calibration for ALL 8 core models (7 no-softening + M3)
    cal = calibrate_bridgman_fig21a(slat=250.0)
    er_fit = cal["m3_fits"]["erlang2"]
    e0_tr, fcl_tr = er_fit["e0_cl"], er_fit["f_cl"]
    alpha_c_tr = cal["m1b_fit"]["alpha_c"]
    f_res_1c_tr = cal["m1c_fit"]["f_res"]
    kap_2ca_tr = cal["m2c_add_fit"]["kappa"]
    kap_2cr_tr = cal["m2c_rss_fit"]["kappa_sobs2"]

    print("\n[1] Terentyev Fig. 21(a) Bridgman True Curve Calibration (0 vs 2.1 dpa, 20 C):")
    print(f"    Unirradiated Extended Voce: sy0={cal['p0'][0]:.1f}, s_sat={cal['p0'][1]:.1f}, eps_r={cal['p0'][2]:.4f}, theta_IV={cal['p0'][3]:.1f} MPa (RMSE={cal['s0_rmse']:.2f} MPa)")
    print(f"    2.1 dpa Full-Curve RMSE [MPa]:")
    print(f"      M1 (strict shift, es={cal['es_m1']:.4f})                : {cal['rmse_m1']:.2f} MPa")
    print(f"      M1b (shift+c, es={cal['m1b_fit']['eps_s']:.4f}, c={cal['m1b_fit']['c_MPa']:.2f} MPa) : {cal['m1b_fit']['rmse']:.2f} MPa (c/dsy@0.01 = {alpha_c_tr:.4f})")
    print(f"      M1c (shift+RSS, es={cal['m1c_fit']['eps_s']:.4f}, sres={cal['m1c_fit']['s_res_MPa']:.1f})  : {cal['m1c_fit']['rmse']:.2f} MPa (f_res = {f_res_1c_tr:.3f})")
    print(f"      M2a (additive, unmodified theta_0)              : {cal['rmse_m2a']:.2f} MPa")
    print(f"      M2b (RSS, unmodified theta_0)                   : {cal['rmse_m2b']:.2f} MPa")
    print(f"      M2c-Add (KM enh. recovery, beta={cal['m2c_add_fit']['beta']:.3f})        : {cal['m2c_add_fit']['rmse']:.2f} MPa (kappa_Add = {kap_2ca_tr:.3f})")
    print(f"      M2c-RSS (KM enh. recovery+RSS, beta={cal['m2c_rss_fit']['beta']:.3f})    : {cal['m2c_rss_fit']['rmse']:.2f} MPa (kappa_RSS = {kap_2cr_tr:.3f})")
    print(f"      M3-Erlang2 (eps_0={e0_tr:.4f}, f_cl={fcl_tr:.3f})        : {er_fit['rmse']:.2f} MPa")
    print(f"      M3-Avrami2 (eps_0={cal['m3_fits']['avrami20']['e0_cl']:.4f}, f_cl={cal['m3_fits']['avrami20']['f_cl']:.3f})        : {cal['m3_fits']['avrami20']['rmse']:.2f} MPa")
    print(f"    Continuous theta_M3_erlang2(eps) dip: {cal['theta_dip_info']['theta_dip_MPa']:.1f} MPa at eps={cal['theta_dip_info']['eps_dip']:.4f} -> {cal['theta_dip_info']['theta_rec_MPa']:.1f} MPa at eps={cal['theta_dip_info']['eps_rec']:.4f}")
    print(f"    Microscopic Yuan (2025) check: half-clearance={cal['eps_half_pct']:.2f}% (vs ~3.5%), chi={cal['chi_yuan']:.3f} (for d_L=7.0 nm)")
    print("    Windowed tangent hardening rate theta(eps) [MPa] at 2.1 dpa:")
    for w in cal["theta_windows"]:
        print(f"      {w['window']}: obs={w['obs']:6.1f} | M1b={w['M1b']:6.1f} | M1c={w['M1c']:6.1f} | M2cA={w['M2c_Add']:6.1f} | M2cR={w['M2c_RSS']:6.1f} | M2b={w['M2b']:6.1f} | M3-Er2={w['M3_erlang2']:6.1f} | M3-Av2={w['M3_avrami20']:6.1f}")

    # 2. Build Master 43-Condition Dataset & Run Zero-Fit Transfer for ALL Models
    df_master, _ = build_master_dataset()
    df_eval = evaluate_dataset(
        df_master, e0_tr, fcl_tr,
        alpha_c=alpha_c_tr, f_res_1c=f_res_1c_tr,
        kappa_2ca=kap_2ca_tr, kappa_2cr=kap_2cr_tr,
        mode="erlang2", slat_frac=0.45, n_grid=5001
    )
    df_eval.to_csv(os.path.join(OUT_DIR, "master_43cond_zero_fit.csv"), index=False)
    max_cf_err = float(df_eval["M2cA_cf_err"].max())
    print(f"\n    Closed-form vs numerical Considere check for M2c-Add: max|deu| = {max_cf_err:.3e}")

    lowT = df_eval[df_eval["Tirr"] <= 350.0]
    hiT = df_eval[df_eval["Tirr"] >= 450.0]
    bhatt = df_eval[df_eval["dataset"] == "Bhattacharya2021"]
    n_pis_up_lowT = int((lowT["PIS_obs"] > lowT["PIS0"]).sum())
    n_pis_up_bhatt = int((bhatt["PIS_obs"] > bhatt["PIS0"]).sum())
    n_false_zero_m1 = int(((lowT["M1_UE"] == 0.0) & (lowT["uep1"] > 0.0)).sum())
    n_false_zero_m1b = int(((lowT["M1b_UE"] == 0.0) & (lowT["uep1"] > 0.0)).sum())
    above_pis0_bhatt = bhatt[bhatt["sy1"] > bhatt["PIS0"]]
    below_pis0_bhatt = bhatt[bhatt["sy1"] <= bhatt["PIS0"]]

    print("\n[2] Direct Quantitative Falsification of Strict Constant-sigma_PIS (M1) & Unmodified-theta_0 (M2a/M2b):")
    print(f"    Total bulk conditions: {len(df_eval)} (Low-T hardened: {len(lowT)}, High-T annealed: {len(hiT)})")
    print(f"    Bhattacharya 2021 (3.1 dpa): sigma_PIS,irr > sigma_PIS,0 in {n_pis_up_bhatt}/{len(bhatt)} cases (+{bhatt['dPIS_obs'].min():.1f} to +{bhatt['dPIS_obs'].max():.1f} MPa)")
    print(f"      - Sub-threshold (sy_irr <= PIS_0, n={len(below_pis0_bhatt)}): dPIS = +{below_pis0_bhatt['dPIS_obs'].min():.1f} to +{below_pis0_bhatt['dPIS_obs'].max():.1f} MPa")
    print(f"      - Super-threshold (sy_irr > PIS_0, n={len(above_pis0_bhatt)}): ALL {len(above_pis0_bhatt)} retain UTS-YS = {(above_pis0_bhatt['uts1']-above_pis0_bhatt['sy1']).min():.1f}-{(above_pis0_bhatt['uts1']-above_pis0_bhatt['sy1']).max():.1f} MPa & UE_p = {above_pis0_bhatt['uep1'].min():.1f}-{above_pis0_bhatt['uep1'].max():.1f}%")
    print(f"    Low-T false-zero UE_p: M1 = {n_false_zero_m1}/{len(lowT)}, M1b = {n_false_zero_m1b}/{len(lowT)}, M2cA = 0/{len(lowT)}, M2cR = 0/{len(lowT)}, M3 = 0/{len(lowT)}")

    # Post-uniform elongation retention in Bhattacharya 2021 (3.1 dpa, n=20)
    df_b_raw = pd.read_csv(os.path.join(DATA_DIR, "bhattacharya2021_tableA1A2.csv"))
    pue0 = df_b_raw["tep_unirr_pct"].values - df_b_raw["uep_unirr_pct"].values
    pue1 = df_b_raw["tep_irr_pct"].values - df_b_raw["uep_irr_pct"].values
    bhatt_pue = dict(
        ue0_mean=float(df_b_raw["uep_unirr_pct"].mean()), ue1_mean=float(df_b_raw["uep_irr_pct"].mean()),
        ue_retained_pct=float(100.0 * df_b_raw["uep_irr_pct"].mean() / df_b_raw["uep_unirr_pct"].mean()),
        pue0_mean=float(pue0.mean()), pue1_mean=float(pue1.mean()),
        pue1_min=float(pue1.min()), pue1_max=float(pue1.max()),
        pue_retained_pct=float(100.0 * pue1.mean() / pue0.mean()),
    )
    print(f"    Bhattacharya 2021 (3.1 dpa) ductility retention: UE {bhatt_pue['ue0_mean']:.2f}%->{bhatt_pue['ue1_mean']:.2f}% ({bhatt_pue['ue_retained_pct']:.1f}%) vs post-uniform TE-UE {bhatt_pue['pue0_mean']:.2f}%->{bhatt_pue['pue1_mean']:.2f}% ({bhatt_pue['pue_retained_pct']:.1f}%, range {bhatt_pue['pue1_min']:.1f}-{bhatt_pue['pue1_max']:.1f}%)")

    # Zero-fit performance table across strata
    strata = [
        ("All 43 conditions", df_eval),
        ("Low-T hardened (Tirr<=350C)", lowT),
        ("Bhattacharya 2021 (3.1 dpa, HFIR)", bhatt),
        ("Terentyev 2026 B4 (0.7-1.4 dpa, low-T, BR2)", df_eval[(df_eval["dataset"] == "Terentyev2026_B4") & (df_eval["Tirr"] <= 350)]),
        ("Chakin 2025 (21 dpa, 330C, BOR-60)", df_eval[(df_eval["dataset"] == "Chakin2025") & (df_eval["Tirr"] == 330)]),
        ("High-T annealed (Tirr>=450C)", hiT),
    ]
    print("\n[3] Head-to-Head Zero-Fit Predictive Metrics Across All 43 Bulk Conditions (7 No-Softening + M3):")
    metrics_summary = {}
    for sname, sdf in strata:
        met = compute_metrics(sdf)
        metrics_summary[sname] = met
        print(f"  -- {sname} (n={len(sdf)}, obs meanUE={sdf['uep1'].mean():.2f}%) --")
        for m in MODEL_KEYS:
            mm = met[m]
            print(f"     {m:5s}: meanUE={mm['mean_UE']:4.2f}% | UE_RMSE={mm['UE_RMSE']:4.2f}%, MAE={mm['UE_MAE']:4.2f}%, bias={mm['UE_bias']:+5.2f}%, r={mm['UE_r']:+.3f} | PIS_RMSE={mm['PIS_RMSE']:5.1f}, bias={mm['PIS_bias']:+5.1f} | z={mm['n_false_zero']}")

    # 3. Baseline-Dependence & Pareto Audit (Why Bulk Data Do Not Decide Mechanisms)
    ue0_mean = float(lowT["uep0"].mean())
    ue_obs_mean = float(lowT["uep1"].mean())
    obs_loss_mean = ue0_mean - ue_obs_mean
    fig21_rmses = {
        "M1": cal["rmse_m1"], "M1b": cal["m1b_fit"]["rmse"], "M1c": cal["m1c_fit"]["rmse"],
        "M2a": cal["rmse_m2a"], "M2b": cal["rmse_m2b"],
        "M2cA": cal["m2c_add_fit"]["rmse"], "M2cR": cal["m2c_rss_fit"]["rmse"],
        "M3": er_fit["rmse"],
    }
    model_meta = [
        ("M2a",  "Homog. additive (unmodified theta_0)",    False),
        ("M2b",  "Homog. RSS (unmodified theta_0)",         False),
        ("M2cR", "KM enhanced dynamic recovery + RSS",      False),
        ("M2cA", "KM enhanced dynamic recovery + additive", False),
        ("M1b",  "Partial strain-shift + c=0.26*dSy",       False),
        ("M1c",  "Partial strain-shift + static RSS",       False),
        ("M1",   "Strict Byun-Farrell strain-shift",        False),
        ("M3",   "RSS + Yuan-Erlang loop clearance",        True),
    ]
    baseline_rows = []
    print(f"\n[4] Baseline-Dependence of Mean UE_p Loss Explained Without Softening (Low-T n={len(lowT)}, UE0={ue0_mean:.2f}% -> Obs={ue_obs_mean:.2f}%):")
    for mk, desc, has_soft in model_meta:
        mm = metrics_summary["Low-T hardened (Tirr<=350C)"][mk]
        mm43 = metrics_summary["All 43 conditions"][mk]
        loss_pred = ue0_mean - mm["mean_UE"]
        pct_obs_loss = 100.0 * loss_pred / obs_loss_mean
        rem_pct = 100.0 - pct_obs_loss
        row = dict(
            model=mk, description=desc, allows_softening=has_soft,
            fig21a_RMSE_MPa=fig21_rmses[mk],
            lowT_mean_UE_pct=mm["mean_UE"], lowT_mean_loss_pct=loss_pred,
            pct_of_obs_mean_loss=pct_obs_loss, residual_mean_loss_pct=rem_pct,
            lowT_UE_RMSE_pct=mm["UE_RMSE"], lowT_UE_MAE_pct=mm["UE_MAE"],
            lowT_UE_bias_pct=mm["UE_bias"], lowT_UE_r=mm["UE_r"],
            lowT_PIS_RMSE_MPa=mm["PIS_RMSE"], lowT_PIS_bias_MPa=mm["PIS_bias"],
            lowT_false_zeros=mm["n_false_zero"],
            all43_UE_RMSE_pct=mm43["UE_RMSE"], all43_PIS_RMSE_MPa=mm43["PIS_RMSE"],
        )
        baseline_rows.append(row)
        print(f"  {mk:5s} ({'SOFT' if has_soft else 'NO-S'}): Fig21={fig21_rmses[mk]:5.2f} | meanUE={mm['mean_UE']:4.2f}% ({pct_obs_loss:5.1f}% obs loss, rem={rem_pct:+5.1f}%) | UE_RMSE={mm['UE_RMSE']:4.2f}%, PIS_RMSE={mm['PIS_RMSE']:5.1f}, z={mm['n_false_zero']:2d}/33")
    pd.DataFrame(baseline_rows).to_csv(os.path.join(OUT_DIR, "no_softening_baseline_comparison.csv"), index=False)

    # Continuous Pareto sweeps for shift-based no-softening families: M1b (alpha_c in [0,1]) and M1c (f_res in [0,1])
    low_raw = df_master[df_master["Tirr"] <= 350.0].reset_index(drop=True)
    obs_u_low = low_raw["uep1"].values
    obs_p_low = low_raw["uts1"].values * (1.0 + obs_u_low / 100.0)
    pareto_m1b, pareto_m1c = [], []
    for ac in np.linspace(0.0, 1.0, 21):
        us, ps = [], []
        for _, r in low_raw.iterrows():
            s0, t0, meta = invert_voce_3pt(r["sy0"], r["uts0"], r["uep0"])
            u, p = eval_m1b_row(s0, t0, meta, r["sy0"], r["sy1"], float(ac), n_grid=2001)
            us.append(u); ps.append(p)
        us, ps = np.array(us), np.array(ps)
        pareto_m1b.append(dict(
            alpha_c=float(ac), mean_UE=float(us.mean()),
            UE_RMSE=float(np.sqrt(np.mean((us - obs_u_low) ** 2))),
            PIS_RMSE=float(np.sqrt(np.mean((ps - obs_p_low) ** 2))),
            n_false_zero=int(((us == 0.0) & (obs_u_low > 0.0)).sum()),
        ))
    for fr in np.linspace(0.0, 1.0, 21):
        us, ps = [], []
        for _, r in low_raw.iterrows():
            s0, t0, meta = invert_voce_3pt(r["sy0"], r["uts0"], r["uep0"])
            u, p = eval_m1c_row(s0, t0, meta, r["sy0"], r["sy1"], float(fr), n_grid=2001)
            us.append(u); ps.append(p)
        us, ps = np.array(us), np.array(ps)
        pareto_m1c.append(dict(
            f_res=float(fr), mean_UE=float(us.mean()),
            UE_RMSE=float(np.sqrt(np.mean((us - obs_u_low) ** 2))),
            PIS_RMSE=float(np.sqrt(np.mean((ps - obs_p_low) ** 2))),
            n_false_zero=int(((us == 0.0) & (obs_u_low > 0.0)).sum()),
        ))

    # Chakin Fig. 7 marker-mean cross-audit & sensitivity check
    df7 = pd.read_csv(os.path.join(DATA_DIR, "chakin2025_fig7_markers.csv"))
    c_map = {
        "(0.44, 0.45, 0.46)": ("980/780", "unirr"),
        "(0.93, 0.26, 0.28)": ("980/780", "330C"),
        "(0.19, 0.42, 0.69)": ("980/780", "540C"),
        "(0.05, 0.63, 0.4)":  ("1100/700", "unirr"),
        "(0.56, 0.46, 0.65)": ("1100/700", "330C"),
        "(0.77, 0.58, 0.19)": ("1100/700", "540C"),
    }
    df7["Tnom"] = df7["Ttest_C"].apply(lambda x: 25 if x < 100 else (325 if x < 450 else 550))
    df7_sub = df7[df7["color"].isin(c_map.keys())].copy()
    df7_sub["var"] = df7_sub["color"].apply(lambda c: c_map[c][0])
    df7_sub["cond"] = df7_sub["color"].apply(lambda c: c_map[c][1])
    p7 = df7_sub.pivot_table(index=["var", "cond", "Tnom"], columns="metric", values="value", aggfunc="mean")
    f7_330 = []
    for var in ["980/780", "1100/700"]:
        for tt in [25, 325]:
            u7, i7 = p7.loc[(var, "unirr", tt)], p7.loc[(var, "330C", tt)]
            f7_330.append(dict(sy0=float(u7["YS_MPa"]), uts0=float(u7["UTS_MPa"]), uep0=float(u7["UE_pct"]),
                               sy1=float(i7["YS_MPa"]), uts1=float(i7["UTS_MPa"]), uep1=float(i7["UE_pct"]),
                               Tirr=330.0, Ttest=float(tt)))
    met_fig7 = compute_metrics(evaluate_dataset(
        pd.DataFrame(f7_330), e0_tr, fcl_tr,
        alpha_c=alpha_c_tr, f_res_1c=f_res_1c_tr, kappa_2ca=kap_2ca_tr, kappa_2cr=kap_2cr_tr
    ))
    print(f"\n  Chakin 2025 Fig. 7 marker-mean sensitivity (330 C, n=4):")
    for mk in ["M1b", "M2b", "M2cA", "M2cR", "M3"]:
        print(f"    {mk:5s}: UE_RMSE={met_fig7[mk]['UE_RMSE']:.2f}%, PIS_RMSE={met_fig7[mk]['PIS_RMSE']:.1f} MPa")

    # 4. Leave-One-Dataset-Out (LODO) & Leave-One-Variant-Out (LOVO) Cross-Validation
    print("\n[5] Out-of-Sample Cross-Validation (LODO across 3 Reactors & LOVO across 10 Bhattacharya Variants):")
    lodo_rows = []
    for ds_hold in ["Bhattacharya2021", "Terentyev2026_B4", "Chakin2025"]:
        tr = df_master[df_master["dataset"] != ds_hold]
        te = df_master[(df_master["dataset"] == ds_hold) & (df_master["Tirr"] <= 350.0)]
        e0_cv, fcl_cv = fit_m3_on_subset(tr)
        ev_te = evaluate_dataset(te, e0_cv, fcl_cv)
        met_te = compute_metrics(ev_te, keys=["M3"])["M3"]
        lodo_rows.append(dict(model="M3", held_out=ds_hold, n=int(len(te)), e0_fit=e0_cv, fcl_fit=fcl_cv,
                              UE_RMSE=met_te["UE_RMSE"], UE_MAE=met_te["UE_MAE"], PIS_RMSE=met_te["PIS_RMSE"]))
        print(f"  LODO M3      hold-out {ds_hold:18s} (n={len(te):2d}): train(e0={e0_cv:.4f}, f_cl={fcl_cv:.3f}) -> UE_RMSE={met_te['UE_RMSE']:.2f}%, PIS_RMSE={met_te['PIS_RMSE']:.1f} MPa")

    lodo_nosoft = []
    for mkind, bnds in [("M1b", (0.0, 0.99)), ("M2cA", (0.1, 20.0)), ("M2cR", (0.05, 5.0))]:
        for ds_hold in ["Bhattacharya2021", "Terentyev2026_B4", "Chakin2025"]:
            tr = df_master[df_master["dataset"] != ds_hold]
            te = df_master[(df_master["dataset"] == ds_hold) & (df_master["Tirr"] <= 350.0)]
            te_pis = te["uts1"].values * (1.0 + te["uep1"].values / 100.0)
            p_fit, eval_vec = fit_1param_on_subset(tr, mkind, bnds)
            u_te, p_te = eval_vec(te, p_fit)
            ue_r = float(np.sqrt(np.mean((u_te - te["uep1"].values) ** 2)))
            pis_r = float(np.sqrt(np.mean((p_te - te_pis) ** 2)))
            lodo_nosoft.append(dict(model=mkind, held_out=ds_hold, n=int(len(te)), param_fit=p_fit,
                                    UE_RMSE=ue_r, PIS_RMSE=pis_r))
            print(f"  LODO {mkind:5s}   hold-out {ds_hold:18s} (n={len(te):2d}): param={p_fit:.3f} -> UE_RMSE={ue_r:.2f}%, PIS_RMSE={pis_r:.1f} MPa")

    bhatt_raw = df_master[df_master["dataset"] == "Bhattacharya2021"]
    lovo_preds = []
    for var in bhatt_raw["variant"].unique():
        tr = bhatt_raw[bhatt_raw["variant"] != var]
        te = bhatt_raw[bhatt_raw["variant"] == var]
        e0_cv, fcl_cv = fit_m3_on_subset(tr)
        ev_te = evaluate_dataset(te, e0_cv, fcl_cv)
        ev_te["e0_cv"] = e0_cv
        ev_te["fcl_cv"] = fcl_cv
        lovo_preds.append(ev_te)
    df_lovo = pd.concat(lovo_preds, ignore_index=True)
    met_lovo = compute_metrics(df_lovo, keys=["M3"])["M3"]
    print(f"  LOVO M3 (10 Bhattacharya variants, n=20): e0={df_lovo['e0_cv'].mean():.4f}+/-{df_lovo['e0_cv'].std():.4f}, f_cl={df_lovo['fcl_cv'].mean():.3f}+/-{df_lovo['fcl_cv'].std():.3f} -> UE_RMSE={met_lovo['UE_RMSE']:.2f}%, MAE={met_lovo['UE_MAE']:.2f}%, PIS_RMSE={met_lovo['PIS_RMSE']:.1f} MPa")

    # 5. Sensitivity Sweeps: slat_frac, clearance kernel, Stage-IV, RSS exponent p, M2c-Add anchored/Stage-IV, & Elastic Considere
    print(f"\n[6] Sensitivity Sweeps (Zero-Fit Transfer from Fig. 21(a) to Low-T n={len(lowT)}):")
    sens_rows = []
    for sf in [0.0, 0.30, 0.45, 0.60]:
        c_sf = calibrate_bridgman_fig21a(slat=sf * 560.0)
        e0_s, fcl_s = c_sf["m3_fits"]["erlang2"]["e0_cl"], c_sf["m3_fits"]["erlang2"]["f_cl"]
        ev_s = evaluate_dataset(low_raw, e0_s, fcl_s, mode="erlang2", slat_frac=sf)
        m3, m2b = compute_metrics(ev_s, keys=["M3", "M2b"])["M3"], compute_metrics(ev_s, keys=["M2b"])["M2b"]
        sens_rows.append(dict(sweep=f"slat_frac={sf:.2f}", e0_cl=e0_s, f_cl=fcl_s,
                              M2b_UE_RMSE=m2b["UE_RMSE"], M3_UE_RMSE=m3["UE_RMSE"], M3_PIS_RMSE=m3["PIS_RMSE"], M3_r=m3["UE_r"]))
        print(f"  slat_frac={sf:.2f} (e0={e0_s:.4f}, f_cl={fcl_s:.3f}): M2b UE_RMSE={m2b['UE_RMSE']:.2f}% vs M3 UE_RMSE={m3['UE_RMSE']:.2f}%, PIS_RMSE={m3['PIS_RMSE']:.1f} MPa, r={m3['UE_r']:.3f}")

    for mode in ["exp", "erlang2", "avrami15", "avrami20"]:
        e0_m, fcl_m = cal["m3_fits"][mode]["e0_cl"], cal["m3_fits"][mode]["f_cl"]
        ev_m = evaluate_dataset(low_raw, e0_m, fcl_m, mode=mode, slat_frac=0.45)
        m3, m2b = compute_metrics(ev_m, keys=["M3", "M2b"])["M3"], compute_metrics(ev_m, keys=["M2b"])["M2b"]
        sens_rows.append(dict(sweep=f"kernel={mode}", e0_cl=e0_m, f_cl=fcl_m,
                              M2b_UE_RMSE=m2b["UE_RMSE"], M3_UE_RMSE=m3["UE_RMSE"], M3_PIS_RMSE=m3["PIS_RMSE"], M3_r=m3["UE_r"]))
        print(f"  kernel={mode:9s} (e0={e0_m:.4f}, f_cl={fcl_m:.3f}): M3 UE_RMSE={m3['UE_RMSE']:.2f}%, MAE={m3['UE_MAE']:.2f}%, PIS_RMSE={m3['PIS_RMSE']:.1f} MPa, r={m3['UE_r']:.3f}")

    th4_rows = []
    for th4r in [0.0, 0.20, 0.30]:
        ev_t = evaluate_dataset(low_raw, e0_tr, fcl_tr, kappa_2ca=kap_2ca_tr, mode="erlang2", slat_frac=0.45, th4_ratio=th4r)
        mm_t = compute_metrics(ev_t, keys=["M3", "M2cA"])
        th4_rows.append(dict(th4_ratio=th4r, M3_UE_RMSE=mm_t["M3"]["UE_RMSE"], M3_PIS_RMSE=mm_t["M3"]["PIS_RMSE"],
                             M3_r=mm_t["M3"]["UE_r"], M2cA_UE_RMSE=mm_t["M2cA"]["UE_RMSE"], M2cA_PIS_RMSE=mm_t["M2cA"]["PIS_RMSE"]))
        print(f"  th4_ratio={th4r:.2f}: M3 UE_RMSE={mm_t['M3']['UE_RMSE']:.2f}% (PIS={mm_t['M3']['PIS_RMSE']:.1f}) | M2cA UE_RMSE={mm_t['M2cA']['UE_RMSE']:.2f}% (PIS={mm_t['M2cA']['PIS_RMSE']:.1f})")

    # M2c-Add anchored@0.01 calibration sensitivity
    ev_2ca_anc = evaluate_dataset(low_raw, e0_tr, fcl_tr, kappa_2ca=cal["m2c_add_fit"]["kappa_anc01"])
    met_2ca_anc = compute_metrics(ev_2ca_anc, keys=["M2cA"])["M2cA"]
    print(f"  M2c-Add anchored@0.01 (beta={cal['m2c_add_fit']['beta_anc01']:.3f}, kappa={cal['m2c_add_fit']['kappa_anc01']:.2f}): UE_RMSE={met_2ca_anc['UE_RMSE']:.2f}%, PIS_RMSE={met_2ca_anc['PIS_RMSE']:.1f} MPa, r={met_2ca_anc['UE_r']:.3f}")

    # RSS exponent p sweep in [1.0, 3.0]
    p_rows = []
    for p_exp in [1.0, 1.5, 2.0, 2.5, 3.0]:
        def fn_p(e, scl, e0c, sres, p=p_exp):
            g, _ = clearance_kernel(e - 0.002, e0c, "erlang2")
            sobs_p = (scl ** 2 * g + sres ** 2) ** (p / 2.0)
            return 250.0 + ((voce4(e, *cal["p0"]) - 250.0) ** p + sobs_p) ** (1.0 / p)
        pp, _ = curve_fit(fn_p, cal["e2v"], cal["s2v"], p0=[300, 0.025, 250], bounds=([0, 0.002, 0], [1500, 0.4, 1000]))
        rmse_21 = float(np.sqrt(np.mean((cal["s2v"] - fn_p(cal["e2v"], *pp)) ** 2)))
        scl_p, e0_p, sres_p = [float(v) for v in pp]
        fcl_p = scl_p ** 2 / (scl_p ** 2 + sres_p ** 2)
        ues_p, pis_p = [], []
        for _, r in low_raw.iterrows():
            sig0, th0, _ = invert_voce_3pt(r["sy0"], r["uts0"], r["uep0"])
            sl = 0.45 * r["sy0"]
            sobs_p0 = (r["sy1"] - sl) ** p_exp - (r["sy0"] - sl) ** p_exp
            def sf3p(e):
                sd = sig0(e) - sl
                g, _ = clearance_kernel(e - 0.002, e0_p, "erlang2")
                return sl + (sd ** p_exp + sobs_p0 * (fcl_p * g + (1.0 - fcl_p)) ** (p_exp / 2.0)) ** (1.0 / p_exp)
            def tf3p(e):
                sd = sig0(e) - sl
                g, dg = clearance_kernel(e - 0.002, e0_p, "erlang2")
                fac = fcl_p * g + (1.0 - fcl_p)
                sp = sobs_p0 * fac ** (p_exp / 2.0)
                dsp = sobs_p0 * (p_exp / 2.0) * fac ** (p_exp / 2.0 - 1.0) * fcl_p * dg
                tot = (sd ** p_exp + sp) ** (1.0 / p_exp)
                return (tot ** (1.0 - p_exp)) * (sd ** (p_exp - 1.0) * th0(e) + dsp / p_exp)
            eu3p, pis3p, _ = first_considere(sf3p, tf3p, n_grid=2001)
            ues_p.append((np.exp(eu3p) - 1.0) * 100.0)
            pis_p.append(pis3p)
        ues_p, pis_p = np.array(ues_p), np.array(pis_p)
        pis_obs = low_raw["uts1"].values * (1.0 + low_raw["uep1"].values / 100.0)
        pr = dict(p=p_exp, fig21a_RMSE_MPa=rmse_21, e0_cl=e0_p, f_cl=fcl_p,
                  UE_RMSE=float(np.sqrt(np.mean((ues_p - low_raw["uep1"].values) ** 2))),
                  PIS_RMSE=float(np.sqrt(np.mean((pis_p - pis_obs) ** 2))),
                  UE_r=float(np.corrcoef(ues_p, low_raw["uep1"].values)[0, 1]))
        p_rows.append(pr)
        print(f"  RSS exponent p={p_exp:.1f} (Fig21a RMSE={rmse_21:.2f} MPa, e0={e0_p:.4f}, f_cl={fcl_p:.3f}): UE_RMSE={pr['UE_RMSE']:.2f}%, PIS_RMSE={pr['PIS_RMSE']:.1f} MPa, r={pr['UE_r']:.3f}")

    # Elastic Considere correction: theta * (1 - 2*nu*sigma/E(T)) = sigma
    max_d_ue_el, max_d_pis_el = 0.0, 0.0
    for _, r in low_raw.iterrows():
        E_MPa = (219.0 - 0.073 * r["Ttest"]) * 1e3
        nu = 0.30
        sig0, th0, _ = invert_voce_3pt(r["sy0"], r["uts0"], r["uep0"])
        sl = 0.45 * r["sy0"]
        sobs2 = (r["sy1"] - sl) ** 2 - (r["sy0"] - sl) ** 2
        scl2, sres2 = fcl_tr * sobs2, (1.0 - fcl_tr) * sobs2
        sf3 = lambda e: sl + np.sqrt((sig0(e) - sl) ** 2 + scl2 * clearance_kernel(e - 0.002, e0_tr, "erlang2")[0] + sres2)
        tf3 = lambda e: ((sig0(e) - sl) * th0(e) + 0.5 * scl2 * clearance_kernel(e - 0.002, e0_tr, "erlang2")[1]) / np.sqrt((sig0(e) - sl) ** 2 + scl2 * clearance_kernel(e - 0.002, e0_tr, "erlang2")[0] + sres2)
        eu_std, pis_std, _ = first_considere(sf3, tf3)
        eu_el, pis_el, _ = first_considere(sf3, lambda e: tf3(e) * (1.0 - 2.0 * nu * sf3(e) / E_MPa))
        max_d_ue_el = max(max_d_ue_el, abs((np.exp(eu_el) - np.exp(eu_std)) * 100.0))
        max_d_pis_el = max(max_d_pis_el, abs(pis_el - pis_std))
    print(f"  Elastic Considere (1/(1-2*nu*sig/E), nu=0.30) across 33 low-T: max|dUE_p|={max_d_ue_el:.4f}%, max|dPIS|={max_d_pis_el:.3f} MPa")

    # Pre-necking positivity of M3 & flow-curve equivalence with M2c-RSS / M2c-Add on [eps_y, eu]
    n_m3_pos_pre = 0
    min_th_y_ratio = 1e9
    gap_neg_list, rms_m2cr_list, max_m2cr_list, rms_m2ca_list, max_m2ca_list = [], [], [], [], []
    for _, r in lowT.iterrows():
        sig0, th0, meta = invert_voce_3pt(r["sy0"], r["uts0"], r["uep0"])
        sy0, sy1, dsy = r["sy0"], r["sy1"], r["sy1"] - r["sy0"]
        sl = 0.45 * sy0
        sd0 = sy0 - sl
        sobs2 = (sy1 - sl) ** 2 - sd0 ** 2
        scl2, sres2 = fcl_tr * sobs2, (1.0 - fcl_tr) * sobs2
        ds_v, er_v = meta["ds"], meta["er"]

        def sf3_p(e):
            sd = sig0(e) - sl
            g, _ = clearance_kernel(e - 0.002, e0_tr, "erlang2")
            return sl + np.sqrt(sd ** 2 + scl2 * g + sres2)

        def tf3_p(e):
            sd = sig0(e) - sl
            g, dg = clearance_kernel(e - 0.002, e0_tr, "erlang2")
            st = np.sqrt(sd ** 2 + scl2 * g + sres2)
            return (sd * th0(e) + 0.5 * scl2 * dg) / st

        eu3_r = np.log(1.0 + r["M3_UE"] / 100.0)
        es_pre = np.linspace(0.002, eu3_r, 200)
        th3_pre = tf3_p(es_pre)
        if np.all(th3_pre > 0.0) and float(th3_pre[0]) > sy1:
            n_m3_pos_pre += 1
        min_th_y_ratio = min(min_th_y_ratio, float(th3_pre[0]) / sy1)

        es_all = np.linspace(0.002, 0.25, 5000)
        idx_neg = np.where(tf3_p(es_all) <= 0.0)[0]
        if len(idx_neg):
            gap_neg_list.append(float((es_all[idx_neg[0]] - eu3_r) * 100.0))

        ba = 1.0 + kap_2ca_tr * (dsy / sy0)
        sf2ca_p = lambda e: sy1 + (ds_v / ba) * (1.0 - np.exp(-ba * (e - 0.002) / er_v))
        br = 1.0 + kap_2cr_tr * (sobs2 / (sd0 ** 2))
        sf2cr_p = lambda e: sl + np.sqrt((sd0 + (ds_v / br) * (1.0 - np.exp(-br * (e - 0.002) / er_v))) ** 2 + sobs2)

        eu_r = np.log(1.0 + r["M2cR_UE"] / 100.0)
        eu_a = np.log(1.0 + r["M2cA_UE"] / 100.0)
        e_ov_r = np.linspace(0.002, min(eu3_r, eu_r), 200)
        e_ov_a = np.linspace(0.002, min(eu3_r, eu_a), 200)
        dr = np.abs(sf3_p(e_ov_r) - sf2cr_p(e_ov_r))
        da = np.abs(sf3_p(e_ov_a) - sf2ca_p(e_ov_a))
        rms_m2cr_list.append(float(np.sqrt(np.mean(dr ** 2))))
        max_m2cr_list.append(float(np.max(dr)))
        rms_m2ca_list.append(float(np.sqrt(np.mean(da ** 2))))
        max_m2ca_list.append(float(np.max(da)))

    prenecking_equiv = dict(
        n_m3_strictly_pos_prenecking=int(n_m3_pos_pre),
        n_lowT=int(len(lowT)),
        min_theta_y_over_sy1=float(min_th_y_ratio),
        n_eventually_neg_postnecking=int(len(gap_neg_list)),
        min_postnecking_gap_pct=float(min(gap_neg_list)),
        median_postnecking_gap_pct=float(np.median(gap_neg_list)),
        M3_vs_M2cR_median_RMS_MPa=float(np.median(rms_m2cr_list)),
        M3_vs_M2cR_mean_RMS_MPa=float(np.mean(rms_m2cr_list)),
        M3_vs_M2cR_median_max_MPa=float(np.median(max_m2cr_list)),
        M3_vs_M2cA_median_RMS_MPa=float(np.median(rms_m2ca_list)),
        M3_vs_M2cA_mean_RMS_MPa=float(np.mean(rms_m2ca_list)),
        M3_vs_M2cA_median_max_MPa=float(np.median(max_m2ca_list)),
    )
    print(f"\n  Pre-necking positivity of M3: theta_M3 > 0 on {n_m3_pos_pre}/{len(lowT)} low-T states (min theta_y/sy1={min_th_y_ratio:.2f}; theta<=0 starts strictly post-necking by >= +{min(gap_neg_list):.3f}%, median +{np.median(gap_neg_list):.3f}%)")
    print(f"  Pre-necking flow-curve closeness: |M3 - M2cR| median RMS={np.median(rms_m2cr_list):.2f} MPa (mean {np.mean(rms_m2cr_list):.2f}); |M3 - M2cA| median RMS={np.median(rms_m2ca_list):.2f} MPa")

    # Paired bootstrap 95% CIs (B=10000, seed=42) on 33 low-T conditions
    rng_bs = np.random.default_rng(42)
    B_bs = 10000
    idx_bs = rng_bs.integers(0, len(lowT), size=(B_bs, len(lowT)))
    u_obs_bs, p_obs_bs = lowT["uep1"].values, lowT["PIS_obs"].values
    ru_m3_bs = np.sqrt(((lowT["M3_UE"].values - u_obs_bs) ** 2)[idx_bs].mean(axis=1))
    rp_m3_bs = np.sqrt(((lowT["M3_PIS"].values - p_obs_bs) ** 2)[idx_bs].mean(axis=1))
    bootstrap_ci = {}
    print(f"\n  Paired Bootstrap 95% CIs (B={B_bs}, seed=42) on Low-T n={len(lowT)}:")
    for mk in ["M1", "M1b", "M1c", "M2b", "M2cA", "M2cR", "M3"]:
        eu_sq = (lowT[f"{mk}_UE"].values - u_obs_bs) ** 2
        ep_sq = (lowT[f"{mk}_PIS"].values - p_obs_bs) ** 2
        ru = np.sqrt(eu_sq[idx_bs].mean(axis=1))
        rp = np.sqrt(ep_sq[idx_bs].mean(axis=1))
        entry = dict(
            UE_RMSE=float(np.sqrt(eu_sq.mean())),
            UE_CI95=[float(np.percentile(ru, 2.5)), float(np.percentile(ru, 97.5))],
            PIS_RMSE=float(np.sqrt(ep_sq.mean())),
            PIS_CI95=[float(np.percentile(rp, 2.5)), float(np.percentile(rp, 97.5))],
        )
        if mk != "M3":
            du = ru - ru_m3_bs
            dp = rp - rp_m3_bs
            entry.update(
                dUE_vs_M3=float(du.mean()),
                dUE_CI95=[float(np.percentile(du, 2.5)), float(np.percentile(du, 97.5))],
                P_UE_better_than_M3=float(np.mean(du < 0.0)),
                dPIS_vs_M3=float(dp.mean()),
                dPIS_CI95=[float(np.percentile(dp, 2.5)), float(np.percentile(dp, 97.5))],
                P_PIS_better_than_M3=float(np.mean(dp < 0.0)),
            )
            print(f"    {mk:5s}: UE={entry['UE_RMSE']:.2f}% [{entry['UE_CI95'][0]:.2f},{entry['UE_CI95'][1]:.2f}] (vs M3: {entry['dUE_vs_M3']:+.2f}%, P<0={entry['P_UE_better_than_M3']:.3f}) | PIS={entry['PIS_RMSE']:.1f} [{entry['PIS_CI95'][0]:.1f},{entry['PIS_CI95'][1]:.1f}] (vs M3: {entry['dPIS_vs_M3']:+.1f}, P<0={entry['P_PIS_better_than_M3']:.3f})")
        else:
            print(f"    {mk:5s}: UE={entry['UE_RMSE']:.2f}% [{entry['UE_CI95'][0]:.2f},{entry['UE_CI95'][1]:.2f}] | PIS={entry['PIS_RMSE']:.1f} [{entry['PIS_CI95'][0]:.1f},{entry['PIS_CI95'][1]:.1f}]")
        bootstrap_ci[mk] = entry

    # Swift power-law unirradiated baseline sensitivity (Byun-Farrell functional form)
    print(f"\n  Swift Power-Law Unirradiated Baseline Sensitivity (Low-T n={len(low_raw)}):")
    p0_sw, _ = curve_fit(lambda e, K, ei, n: K * (ei + e - 0.002) ** n, cal["e0v"], cal["s0v"],
                         p0=[1050, 0.01, 0.12], bounds=([500, 1e-5, 0.01], [2500, 0.5, 0.5]))
    K0_sw, ei0_sw, n0_sw = [float(v) for v in p0_sw]
    sy0_sw = float(K0_sw * (ei0_sw ** n0_sw))
    v_sw = lambda e: K0_sw * (ei0_sw + np.maximum(0.0, np.asarray(e, dtype=float) - 0.002)) ** n0_sw
    rmse_sw0 = float(np.sqrt(np.mean((cal["s0v"] - v_sw(cal["e0v"])) ** 2)))
    p1b_sw, _ = curve_fit(lambda e, es, c: v_sw(e + es) + c, cal["e2v"], cal["s2v"], p0=[0.07, 40.0], bounds=([0, -200], [1.0, 500]))
    rmse_1b_sw = float(np.sqrt(np.mean((cal["s2v"] - (v_sw(cal["e2v"] + p1b_sw[0]) + p1b_sw[1])) ** 2)))
    ac_sw = float(p1b_sw[1] / (float(np.interp(0.01, cal["e2v"], cal["s2v"])) - float(v_sw(0.01))))
    p_sw2ca, _ = curve_fit(lambda e, dsy, b: sy0_sw + dsy + (sy0_sw / b) * ((1.0 + b * np.maximum(0.0, e - 0.002) / ei0_sw) ** n0_sw - 1.0),
                           cal["e2v"], cal["s2v"], p0=[170.0, 2.5], bounds=([0.0, 1.0], [600.0, 50.0]))
    rmse_sw2ca = float(np.sqrt(np.mean((cal["s2v"] - (sy0_sw + p_sw2ca[0] + (sy0_sw / p_sw2ca[1]) * ((1.0 + p_sw2ca[1] * np.maximum(0.0, cal["e2v"] - 0.002) / ei0_sw) ** n0_sw - 1.0))) ** 2)))
    kap_sw2ca = float((p_sw2ca[1] - 1.0) / (p_sw2ca[0] / sy0_sw))
    p_sw2cr, _ = curve_fit(lambda e, sobs, b: 250.0 + np.sqrt(((sy0_sw - 250.0) + (sy0_sw / b) * ((1.0 + b * np.maximum(0.0, e - 0.002) / ei0_sw) ** n0_sw - 1.0)) ** 2 + sobs ** 2),
                           cal["e2v"], cal["s2v"], p0=[400.0, 2.0], bounds=([0.0, 1.0], [1200.0, 50.0]))
    rmse_sw2cr = float(np.sqrt(np.mean((cal["s2v"] - (250.0 + np.sqrt(((sy0_sw - 250.0) + (sy0_sw / p_sw2cr[1]) * ((1.0 + p_sw2cr[1] * np.maximum(0.0, cal["e2v"] - 0.002) / ei0_sw) ** n0_sw - 1.0)) ** 2 + p_sw2cr[0] ** 2))) ** 2)))
    kap_sw2cr = float((p_sw2cr[1] - 1.0) / ((p_sw2cr[0] / (sy0_sw - 250.0)) ** 2))
    p3_sw, _ = curve_fit(lambda e, scl, e0c, sres: 250.0 + np.sqrt((v_sw(e) - 250.0) ** 2 + (scl ** 2) * clearance_kernel(e - 0.002, e0c, "erlang2")[0] + sres ** 2),
                         cal["e2v"], cal["s2v"], p0=[320, 0.025, 280], bounds=([0, 0.002, 0], [1200, 0.4, 800]))
    rmse_3_sw = float(np.sqrt(np.mean((cal["s2v"] - (250.0 + np.sqrt((v_sw(cal["e2v"]) - 250.0) ** 2 + (p3_sw[0] ** 2) * clearance_kernel(cal["e2v"] - 0.002, p3_sw[1], "erlang2")[0] + p3_sw[2] ** 2))) ** 2)))
    e0_3_sw, fcl_3_sw = float(p3_sw[1]), float((p3_sw[0] ** 2) / (p3_sw[0] ** 2 + p3_sw[2] ** 2))

    sw_preds = {m: ([], []) for m in ["M1", "M1b", "M2a", "M2b", "M2cA", "M2cR", "M3"]}
    for _, r in low_raw.iterrows():
        sig0, th0, meta = invert_swift_3pt(r["sy0"], r["uts0"], r["uep0"])
        sy0, sy1, dsy = r["sy0"], r["sy1"], r["sy1"] - r["sy0"]
        ei_v, n_v = meta["ei"], meta["n"]
        sl = 0.45 * sy0
        sd0 = sy0 - sl
        sobs2 = (sy1 - sl) ** 2 - sd0 ** 2
        if sy1 >= meta["spis0"]:
            sw_preds["M1"][0].append(0.0); sw_preds["M1"][1].append(sy1)
        else:
            esh = brentq(lambda z: float(sig0(z) - sy1), 0.002, meta["eu0"], xtol=1e-13)
            sw_preds["M1"][0].append((np.exp(max(0.0, meta["eu0"] - esh + 0.002)) - 1.0) * 100.0); sw_preds["M1"][1].append(meta["spis0"])
        u1b, p1b = eval_m1b_row(sig0, th0, meta, sy0, sy1, ac_sw, n_grid=2001)
        sw_preds["M1b"][0].append(u1b); sw_preds["M1b"][1].append(p1b)
        eu, pis, _ = first_considere(lambda e: sig0(e) + dsy, th0, n_grid=2001)
        sw_preds["M2a"][0].append((np.exp(eu) - 1.0) * 100.0); sw_preds["M2a"][1].append(pis)
        eu, pis, _ = first_considere(lambda e: sl + np.sqrt((sig0(e) - sl) ** 2 + sobs2),
                                     lambda e: ((sig0(e) - sl) / np.sqrt((sig0(e) - sl) ** 2 + sobs2)) * th0(e), n_grid=2001)
        sw_preds["M2b"][0].append((np.exp(eu) - 1.0) * 100.0); sw_preds["M2b"][1].append(pis)
        ba = 1.0 + kap_sw2ca * (dsy / sy0)
        eu, pis, h0 = first_considere(
            lambda e: sy1 + (sy0 / ba) * ((1.0 + ba * np.maximum(0.0, np.asarray(e) - 0.002) / ei_v) ** n_v - 1.0),
            lambda e: sy0 * (n_v / ei_v) * (1.0 + ba * np.maximum(0.0, np.asarray(e) - 0.002) / ei_v) ** (n_v - 1.0), n_grid=2001
        )
        sw_preds["M2cA"][0].append(0.0 if h0 else (np.exp(eu) - 1.0) * 100.0); sw_preds["M2cA"][1].append(pis)
        br = 1.0 + kap_sw2cr * (sobs2 / (sd0 ** 2))
        def sf_swr(e):
            de = np.maximum(0.0, np.asarray(e, dtype=float) - 0.002)
            sd = sd0 + (sy0 / br) * ((1.0 + br * de / ei_v) ** n_v - 1.0)
            return sl + np.sqrt(sd ** 2 + sobs2)
        def tf_swr(e):
            de = np.maximum(0.0, np.asarray(e, dtype=float) - 0.002)
            sd = sd0 + (sy0 / br) * ((1.0 + br * de / ei_v) ** n_v - 1.0)
            thd = sy0 * (n_v / ei_v) * (1.0 + br * de / ei_v) ** (n_v - 1.0)
            return (sd / np.sqrt(sd ** 2 + sobs2)) * thd
        eu, pis, h0 = first_considere(sf_swr, tf_swr, n_grid=2001)
        sw_preds["M2cR"][0].append(0.0 if h0 else (np.exp(eu) - 1.0) * 100.0); sw_preds["M2cR"][1].append(pis)
        scl2_s, sres2_s = fcl_3_sw * sobs2, (1.0 - fcl_3_sw) * sobs2
        eu, pis, _ = first_considere(
            lambda e: sl + np.sqrt((sig0(e) - sl) ** 2 + scl2_s * clearance_kernel(e - 0.002, e0_3_sw, "erlang2")[0] + sres2_s),
            lambda e: ((sig0(e) - sl) * th0(e) + 0.5 * scl2_s * clearance_kernel(e - 0.002, e0_3_sw, "erlang2")[1]) / np.sqrt((sig0(e) - sl) ** 2 + scl2_s * clearance_kernel(e - 0.002, e0_3_sw, "erlang2")[0] + sres2_s),
            n_grid=2001
        )
        sw_preds["M3"][0].append((np.exp(eu) - 1.0) * 100.0); sw_preds["M3"][1].append(pis)

    swift_summary = dict(
        fig21a_0dpa_rmse=rmse_sw0, fig21a_M1b_rmse=rmse_1b_sw, M1b_alpha_c=ac_sw,
        fig21a_M2cA_rmse=rmse_sw2ca, M2cA_kappa=kap_sw2ca,
        fig21a_M2cR_rmse=rmse_sw2cr, M2cR_kappa=kap_sw2cr,
        fig21a_M3_rmse=rmse_3_sw, M3_e0=e0_3_sw, M3_fcl=fcl_3_sw, models={}
    )
    for m in ["M1", "M1b", "M2a", "M2b", "M2cA", "M2cR", "M3"]:
        u_s, p_s = np.array(sw_preds[m][0]), np.array(sw_preds[m][1])
        nz_s = int(((u_s == 0.0) & (obs_u_low > 0.0)).sum())
        swift_summary["models"][m] = dict(
            mean_UE=float(u_s.mean()),
            UE_RMSE=float(np.sqrt(np.mean((u_s - obs_u_low) ** 2))),
            UE_r=float(np.corrcoef(u_s, obs_u_low)[0, 1]),
            PIS_RMSE=float(np.sqrt(np.mean((p_s - obs_p_low) ** 2))),
            n_false_zero=nz_s,
        )
        ms = swift_summary["models"][m]
        print(f"    Swift {m:5s}: meanUE={ms['mean_UE']:4.2f}% | UE_RMSE={ms['UE_RMSE']:4.2f}%, r={ms['UE_r']:+.3f} | PIS_RMSE={ms['PIS_RMSE']:5.1f} | z={nz_s}/33")

    # Zero-fit nested continuum family interpolating f_cl in [0, 0.568] from M2c-RSS to M3
    print(f"\n  Zero-Fit Nested Continuum Path (M2c-RSS f_cl=0 -> M3 f_cl={fcl_tr:.3f}, calibrated on Fig. 21a):")
    sy0_f, ssat_f, er0_f, th4_f = cal["p0"]
    sd0_f = sy0_f - 250.0
    nested_path = []
    for f_c in [0.0, 0.15, 0.30, 0.45, fcl_tr]:
        def fn21_nest(e, sobs_a, beta_a, fc=f_c):
            de = np.maximum(0.0, e - 0.002)
            sd_f = sd0_f + ((ssat_f - sy0_f) / beta_a) * (1.0 - np.exp(-beta_a * de / er0_f)) + th4_f * de
            g_f, _ = clearance_kernel(de, e0_tr, "erlang2")
            return 250.0 + np.sqrt(sd_f ** 2 + (sobs_a ** 2) * (fc * g_f + (1.0 - fc)))
        p_n, _ = curve_fit(fn21_nest, cal["e2v"], cal["s2v"], p0=[410.0, 1.2], bounds=([100.0, 1.0], [1000.0, 20.0]))
        r21_n = float(np.sqrt(np.mean((cal["s2v"] - fn21_nest(cal["e2v"], *p_n)) ** 2)))
        kap_n = float((p_n[1] - 1.0) / ((p_n[0] / sd0_f) ** 2))
        us_n, ps_n = [], []
        for _, r in low_raw.iterrows():
            sig0, th0, meta = invert_voce_3pt(r["sy0"], r["uts0"], r["uep0"])
            sl = 0.45 * r["sy0"]
            sd0 = r["sy0"] - sl
            sobs2 = (r["sy1"] - sl) ** 2 - sd0 ** 2
            br = 1.0 + kap_n * (sobs2 / (sd0 ** 2))
            scl2_n, sres2_n = f_c * sobs2, (1.0 - f_c) * sobs2
            ds_v, er_v = meta["ds"], meta["er"]
            def sf_n(e):
                de = np.maximum(0.0, np.asarray(e, dtype=float) - 0.002)
                sd = sd0 + (ds_v / br) * (1.0 - np.exp(-br * de / er_v))
                g, _ = clearance_kernel(de, e0_tr, "erlang2")
                return sl + np.sqrt(sd ** 2 + scl2_n * g + sres2_n)
            def tf_n(e):
                de = np.maximum(0.0, np.asarray(e, dtype=float) - 0.002)
                sd = sd0 + (ds_v / br) * (1.0 - np.exp(-br * de / er_v))
                thd = (ds_v / er_v) * np.exp(-br * de / er_v)
                g, dg = clearance_kernel(de, e0_tr, "erlang2")
                st = np.sqrt(sd ** 2 + scl2_n * g + sres2_n)
                return (sd * thd + 0.5 * scl2_n * dg) / st
            eu, pis, _ = first_considere(sf_n, tf_n, n_grid=2001)
            us_n.append((np.exp(eu) - 1.0) * 100.0); ps_n.append(pis)
        us_n, ps_n = np.array(us_n), np.array(ps_n)
        nr = dict(
            f_cl=float(f_c), beta_fig21=float(p_n[1]), kappa_RSS=kap_n, fig21a_RMSE_MPa=r21_n,
            mean_UE=float(us_n.mean()), UE_RMSE=float(np.sqrt(np.mean((us_n - obs_u_low) ** 2))),
            PIS_RMSE=float(np.sqrt(np.mean((ps_n - obs_p_low) ** 2))),
            UE_r=float(np.corrcoef(us_n, obs_u_low)[0, 1]),
        )
        nested_path.append(nr)
        print(f"    f_cl={f_c:5.3f} (beta={nr['beta_fig21']:.3f}, kap={kap_n:.3f}, Fig21={r21_n:5.2f}): UE_RMSE={nr['UE_RMSE']:.2f}%, PIS_RMSE={nr['PIS_RMSE']:4.1f}, meanUE={nr['mean_UE']:.2f}%, r={nr['UE_r']:+.3f}")

    # Test-temperature stratified residual breakdown (RT vs 275-350 C) on 33 low-T conditions
    ttest_strata = {}
    for lbl_t, sub_t in [("RT_25C", lowT[lowT["Ttest"] <= 50]), ("Elev_275_350C", lowT[lowT["Ttest"] > 50])]:
        ttest_strata[lbl_t] = compute_metrics(sub_t, keys=["M1", "M1b", "M2b", "M2cA", "M2cR", "M3"])

    # Empirical within-condition replicate noise floor (Terentyev Fig. 20 low-T & Chakin Figs. 4-5)
    df20_raw = pd.read_csv(os.path.join(DATA_DIR, "terentyev2026_fig20_clean.csv"))
    df20_lt = df20_raw[df20_raw["Tirr_C"] <= 350.0]
    rep_noise = {"Terentyev_Fig20_lowT": {}, "Chakin_Figs4_5": {}}
    for met_c in ["YS_MPa", "UTS_MPa", "UE_pct"]:
        sub_m = df20_lt[df20_lt["metric"] == met_c]
        ss, dof = 0.0, 0
        for _, grp in sub_m.groupby(["Tirr_C", "dose_dpa", "Ttest_nom"]):
            vals = grp["value"].values
            if len(vals) >= 2:
                ss += float(np.sum((vals - vals.mean()) ** 2))
                dof += len(vals) - 1
        rep_noise["Terentyev_Fig20_lowT"][met_c] = dict(pooled_SD=float(np.sqrt(ss / dof)), dof=int(dof))
    df_cs_raw = pd.read_csv(os.path.join(DATA_DIR, "chakin2025_extracted_summary.csv"))
    ss_ui, dof_ui, ss_uu, dof_uu, ss_utsi, dof_utsi = 0.0, 0, 0.0, 0, 0.0, 0
    for pnl, (_, _, tirr, _, u_idx, i_idx) in CHAKIN_PANEL_MAP.items():
        sub_p = df_cs_raw[df_cs_raw["panel"] == pnl]
        gu = sub_p[sub_p["curve_idx"].isin(u_idx)]
        gi = sub_p[sub_p["curve_idx"].isin(i_idx)]
        if len(gu) >= 2:
            ss_uu += float(np.sum((gu["ue_p_pct"] - gu["ue_p_pct"].mean()) ** 2)); dof_uu += len(gu) - 1
        if len(gi) >= 2 and tirr <= 350.0:
            ss_ui += float(np.sum((gi["ue_p_pct"] - gi["ue_p_pct"].mean()) ** 2)); dof_ui += len(gi) - 1
            ss_utsi += float(np.sum((gi["uts_MPa"] - gi["uts_MPa"].mean()) ** 2)); dof_utsi += len(gi) - 1
    rep_noise["Chakin_Figs4_5"] = dict(
        unirr_UE_SD_pct=float(np.sqrt(ss_uu / dof_uu)), unirr_dof=int(dof_uu),
        irr330_UE_SD_pct=float(np.sqrt(ss_ui / dof_ui)), irr330_UTS_SD_MPa=float(np.sqrt(ss_utsi / dof_utsi)), irr330_dof=int(dof_ui),
    )
    print(f"\n  Empirical replicate noise floor: Terentyev Fig. 20 low-T pooled SD: UE={rep_noise['Terentyev_Fig20_lowT']['UE_pct']['pooled_SD']:.2f}%, UTS={rep_noise['Terentyev_Fig20_lowT']['UTS_MPa']['pooled_SD']:.1f} MPa, YS={rep_noise['Terentyev_Fig20_lowT']['YS_MPa']['pooled_SD']:.1f} MPa | Chakin unirr UE SD={rep_noise['Chakin_Figs4_5']['unirr_UE_SD_pct']:.2f}%")

    # Quantitative experimental discriminator in geometric-necking-free loading (compression/torsion, th4_ratio=0.30):
    # All 6 no-softening models predict Delta_sigma_drop == 0 identically; M3 predicts intrinsic drop before Stage-IV recovery.
    comp_drops = {}
    for th4r_c in [0.0, 0.30]:
        dr_rows = []
        for _, r in lowT.iterrows():
            sig0, th0, _ = invert_voce_3pt(r["sy0"], r["uts0"], r["uep0"], th4_ratio=th4r_c)
            sl = 0.45 * r["sy0"]
            sobs2 = (r["sy1"] - sl) ** 2 - (r["sy0"] - sl) ** 2
            scl2_c, sres2_c = fcl_tr * sobs2, (1.0 - fcl_tr) * sobs2
            es_c = np.linspace(0.002, 0.25, 5000)
            sd_c = sig0(es_c) - sl
            g_c, dg_c = clearance_kernel(es_c - 0.002, e0_tr, "erlang2")
            st_c = np.sqrt(sd_c ** 2 + scl2_c * g_c + sres2_c)
            sig3_c = sl + st_c
            th3_c = (sd_c * th0(es_c) + 0.5 * scl2_c * dg_c) / st_c
            idx_neg = np.where(th3_c <= 0.0)[0]
            if len(idx_neg) == 0:
                dr_rows.append(dict(ds=r["dataset"], drop_MPa=0.0, drop_pct=0.0))
            else:
                k_pk = int(idx_neg[0])
                k_min = k_pk + int(np.argmin(sig3_c[k_pk:]))
                dd = float(sig3_c[k_pk] - sig3_c[k_min])
                dr_rows.append(dict(ds=r["dataset"], drop_MPa=dd, drop_pct=float(100.0 * dd / sig3_c[k_pk])))
        df_dr = pd.DataFrame(dr_rows)
        comp_drops[f"th4_{th4r_c:.2f}"] = dict(
            n_drop_gt_5MPa=int((df_dr["drop_MPa"] > 5.0).sum()),
            bhatt_n_gt_5MPa=int(((df_dr["ds"] == "Bhattacharya2021") & (df_dr["drop_MPa"] > 5.0)).sum()),
            bhatt_median_MPa=float(df_dr[df_dr["ds"] == "Bhattacharya2021"]["drop_MPa"].median()),
            bhatt_max_MPa=float(df_dr[df_dr["ds"] == "Bhattacharya2021"]["drop_MPa"].max()),
            chakin_min_MPa=float(df_dr[df_dr["ds"] == "Chakin2025"]["drop_MPa"].min()),
            chakin_max_MPa=float(df_dr[df_dr["ds"] == "Chakin2025"]["drop_MPa"].max()),
            chakin_median_pct=float(df_dr[df_dr["ds"] == "Chakin2025"]["drop_pct"].median()),
        )
    cd30 = comp_drops["th4_0.30"]
    print(f"  Compression/torsion discriminator (th4/PIS0=0.30; 0 MPa for all no-softening models): M3 predicts drop >5 MPa in {cd30['n_drop_gt_5MPa']}/33 low-T states (3.1 dpa up to {cd30['bhatt_max_MPa']:.1f} MPa, median {cd30['bhatt_median_MPa']:.1f} MPa; 21 dpa {cd30['chakin_min_MPa']:.1f}-{cd30['chakin_max_MPa']:.1f} MPa / {cd30['chakin_median_pct']:.1f}%)")

    # Autonomous stress-assisted Kocks-Mecking dynamic recovery ODE (no beta(dSy) scaling formula,
    # no sigma_lat, strictly theta > 0 everywhere): dh/de = (ds - ((sy0+h+dSy)/(sy0+h))^q * h) / er
    def integrate_m2d_pow_ode(de_eval, sy0_v, ds_v, er_v, dsy_v, q_v):
        de_eval = np.asarray(de_eval, dtype=float)
        de_max = float(np.max(de_eval))
        if dsy_v <= 1e-6 or de_max <= 0.0:
            h_v = ds_v * (1.0 - np.exp(-de_eval / er_v))
            dh_v = (ds_v / er_v) * np.exp(-de_eval / er_v)
            return h_v, dh_v
        F0 = ((sy0_v + dsy_v) / sy0_v) ** q_v
        dt_safe = min(2.0e-4, 0.05 * er_v / max(1.0, F0))
        n_rk = max(401, int(np.ceil(de_max / dt_safe)) + 1)
        g_de = np.linspace(0.0, de_max, n_rk)
        st = g_de[1] - g_de[0]
        h_g = np.zeros(n_rk)
        dh_g = np.zeros(n_rk)
        hc = 0.0
        for i in range(n_rk - 1):
            k1 = (ds_v - (((sy0_v + hc + dsy_v) / (sy0_v + hc)) ** q_v) * hc) / er_v
            dh_g[i] = k1
            h2 = hc + 0.5 * st * k1
            k2 = (ds_v - (((sy0_v + h2 + dsy_v) / (sy0_v + h2)) ** q_v) * h2) / er_v
            h3 = hc + 0.5 * st * k2
            k3 = (ds_v - (((sy0_v + h3 + dsy_v) / (sy0_v + h3)) ** q_v) * h3) / er_v
            h4 = hc + st * k3
            k4 = (ds_v - (((sy0_v + h4 + dsy_v) / (sy0_v + h4)) ** q_v) * h4) / er_v
            hc = hc + (st / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            h_g[i + 1] = hc
        dh_g[-1] = (ds_v - (((sy0_v + hc + dsy_v) / (sy0_v + hc)) ** q_v) * hc) / er_v
        return np.interp(de_eval, g_de, h_g), np.interp(de_eval, g_de, dh_g)

    def eval_m2d_pow_row(r_row, q_v):
        sig0, th0, meta = invert_voce_3pt(r_row["sy0"], r_row["uts0"], r_row["uep0"])
        dsy_v = r_row["sy1"] - r_row["sy0"]
        if dsy_v <= 1.0:
            eu, pis, _ = first_considere(lambda e: sig0(e) + dsy_v, th0, n_grid=2001)
            return float((np.exp(eu) - 1.0) * 100.0), float(pis), float(th0(eu))
        de_g = np.linspace(0.0, 0.25, 2501)
        h_g, dh_g = integrate_m2d_pow_ode(de_g, r_row["sy0"], meta["ds"], meta["er"], dsy_v, q_v)
        sig_g = r_row["sy1"] + h_g
        diff = dh_g - sig_g
        if diff[0] <= 0.0:
            return 0.0, float(r_row["sy1"]), float(np.min(dh_g))
        idx = np.where(diff <= 0.0)[0]
        if len(idx) == 0:
            return float((np.exp(0.252) - 1.0) * 100.0), float(sig_g[-1]), float(np.min(dh_g))
        k = int(idx[0])
        w = diff[k - 1] / (diff[k - 1] - diff[k])
        de_u = float(de_g[k - 1] + w * (de_g[k] - de_g[k - 1]))
        pis = float(sig_g[k - 1] + w * (sig_g[k] - sig_g[k - 1]))
        return float((np.exp(0.002 + de_u) - 1.0) * 100.0), pis, float(np.min(dh_g))

    def fn_m2d_21(e, sy1_v, q_v):
        de = np.maximum(0.0, np.asarray(e, dtype=float) - 0.002)
        hv, _ = integrate_m2d_pow_ode(de, sy0_f, ssat_f - sy0_f, er0_f, sy1_v - sy0_f, q_v)
        return sy1_v + hv + th4_f * de

    p_m2d, cov_m2d = curve_fit(fn_m2d_21, cal["e2v"], cal["s2v"], p0=[811.0, 4.9], bounds=([660.0, 0.0], [1100.0, 20.0]))
    err_m2d = np.sqrt(np.diag(cov_m2d))
    rmse21_m2d = float(np.sqrt(np.mean((cal["s2v"] - fn_m2d_21(cal["e2v"], *p_m2d)) ** 2)))
    q_m2d = float(p_m2d[1])
    res_m2d_all = [eval_m2d_pow_row(r, q_m2d) for _, r in df_master.iterrows()]
    u_m2d_all = np.array([x[0] for x in res_m2d_all])
    p_m2d_all = np.array([x[1] for x in res_m2d_all])
    min_th_m2d_all = float(min(x[2] for x in res_m2d_all))
    m_lt_idx = (df_master["Tirr"].values <= 350.0)
    ou_all = df_master["uep1"].values
    op_all = df_master["uts1"].values * (1.0 + ou_all / 100.0)
    # LODO CV for autonomous M2d-Pow-Add
    lodo_m2d = []
    for hold_ds in ["Bhattacharya2021", "Terentyev2026_B4", "Chakin2025"]:
        tr_d = low_raw[low_raw["dataset"] != hold_ds]
        te_d = low_raw[low_raw["dataset"] == hold_ds]
        ou_tr = tr_d["uep1"].values; op_tr = tr_d["uts1"].values * (1.0 + ou_tr / 100.0)
        def obj_m2d(qv):
            rr = [eval_m2d_pow_row(r, qv) for _, r in tr_d.iterrows()]
            u_t = np.array([x[0] for x in rr]); p_t = np.array([x[1] for x in rr])
            return float(np.mean((u_t - ou_tr) ** 2) + 0.25 * np.mean(((p_t - op_tr) / 50.0) ** 2))
        opt_q = minimize_scalar(obj_m2d, bounds=(0.0, 15.0), method="bounded")
        rr_te = [eval_m2d_pow_row(r, float(opt_q.x)) for _, r in te_d.iterrows()]
        u_te = np.array([x[0] for x in rr_te]); p_te = np.array([x[1] for x in rr_te])
        ou_te = te_d["uep1"].values; op_te = te_d["uts1"].values * (1.0 + ou_te / 100.0)
        lodo_m2d.append(dict(
            held_out=hold_ds, q_fit=float(opt_q.x),
            UE_RMSE=float(np.sqrt(np.mean((u_te - ou_te) ** 2))),
            PIS_RMSE=float(np.sqrt(np.mean((p_te - op_te) ** 2))),
        ))
    # Arrhenius cross-slip closed-form variant: beta = exp(gamma * dSy / sy0)
    gamma_exp_add = float(np.log(cal["m2c_add_fit"]["beta"]) / (cal["m2c_add_fit"]["dsy_MPa"] / sy0_f))
    u_exp_lt, p_exp_lt = [], []
    for _, r in low_raw.iterrows():
        sig0, th0, meta = invert_voce_3pt(r["sy0"], r["uts0"], r["uep0"])
        dsy_v = r["sy1"] - r["sy0"]
        beta_e = np.exp(gamma_exp_add * (dsy_v / r["sy0"]))
        ds_v, er_v = meta["ds"], meta["er"]
        eu, pis, h0 = first_considere(
            lambda e, s1=r["sy1"], ds=ds_v, er=er_v, b=beta_e: s1 + (ds / b) * (1.0 - np.exp(-b * np.maximum(0.0, np.asarray(e) - 0.002) / er)),
            lambda e, ds=ds_v, er=er_v, b=beta_e: (ds / er) * np.exp(-b * np.maximum(0.0, np.asarray(e) - 0.002) / er),
            n_grid=2001
        )
        u_exp_lt.append(0.0 if h0 else (np.exp(eu) - 1.0) * 100.0); p_exp_lt.append(pis)
    u_exp_lt, p_exp_lt = np.array(u_exp_lt), np.array(p_exp_lt)
    autonomous_m2d = dict(
        M2d_Pow_Add=dict(
            sy1_fig21_MPa=float(p_m2d[0]), sy1_err_MPa=float(err_m2d[0]),
            q=q_m2d, q_err=float(err_m2d[1]), fig21a_RMSE_MPa=rmse21_m2d,
            min_theta_all43_MPa=min_th_m2d_all,
            lowT_mean_UE=float(u_m2d_all[m_lt_idx].mean()),
            lowT_UE_RMSE=float(np.sqrt(np.mean((u_m2d_all[m_lt_idx] - ou_all[m_lt_idx]) ** 2))),
            lowT_UE_r=float(np.corrcoef(u_m2d_all[m_lt_idx], ou_all[m_lt_idx])[0, 1]),
            lowT_PIS_RMSE=float(np.sqrt(np.mean((p_m2d_all[m_lt_idx] - op_all[m_lt_idx]) ** 2))),
            lowT_false_zeros=int(((u_m2d_all[m_lt_idx] == 0.0) & (ou_all[m_lt_idx] > 0.0)).sum()),
            all43_UE_RMSE=float(np.sqrt(np.mean((u_m2d_all - ou_all) ** 2))),
            all43_UE_r=float(np.corrcoef(u_m2d_all, ou_all)[0, 1]),
            all43_PIS_RMSE=float(np.sqrt(np.mean((p_m2d_all - op_all) ** 2))),
            lodo_cv=lodo_m2d,
        ),
        M2d_Exp_Add=dict(
            gamma=gamma_exp_add, fig21a_RMSE_MPa=cal["m2c_add_fit"]["rmse"],
            lowT_mean_UE=float(u_exp_lt.mean()),
            lowT_UE_RMSE=float(np.sqrt(np.mean((u_exp_lt - obs_u_low) ** 2))),
            lowT_UE_r=float(np.corrcoef(u_exp_lt, obs_u_low)[0, 1]),
            lowT_PIS_RMSE=float(np.sqrt(np.mean((p_exp_lt - obs_p_low) ** 2))),
            lowT_false_zeros=int(((u_exp_lt == 0.0) & (obs_u_low > 0.0)).sum()),
        ),
    )
    print(f"\n  Autonomous stress-assisted dynamic recovery ODE M2d-Pow-Add (q={q_m2d:.3f}+/-{err_m2d[1]:.3f}, Fig21={rmse21_m2d:.2f} MPa, min_theta={min_th_m2d_all:.2e} MPa):")
    print(f"    Low-T (n=33): meanUE={autonomous_m2d['M2d_Pow_Add']['lowT_mean_UE']:.2f}%, UE_RMSE={autonomous_m2d['M2d_Pow_Add']['lowT_UE_RMSE']:.2f}%, r={autonomous_m2d['M2d_Pow_Add']['lowT_UE_r']:+.3f}, PIS_RMSE={autonomous_m2d['M2d_Pow_Add']['lowT_PIS_RMSE']:.1f} MPa, z={autonomous_m2d['M2d_Pow_Add']['lowT_false_zeros']}/33")
    print(f"    All 43      : UE_RMSE={autonomous_m2d['M2d_Pow_Add']['all43_UE_RMSE']:.2f}%, r={autonomous_m2d['M2d_Pow_Add']['all43_UE_r']:+.3f}, PIS_RMSE={autonomous_m2d['M2d_Pow_Add']['all43_PIS_RMSE']:.1f} MPa")
    for lr_m in lodo_m2d:
        print(f"    LODO hold {lr_m['held_out']:16s}: q={lr_m['q_fit']:.3f}, UE_RMSE={lr_m['UE_RMSE']:.2f}%, PIS_RMSE={lr_m['PIS_RMSE']:.1f} MPa")
    print(f"    Arrhenius closed-form M2d-Exp-Add (gamma={gamma_exp_add:.3f}): Low-T UE_RMSE={autonomous_m2d['M2d_Exp_Add']['lowT_UE_RMSE']:.2f}%, PIS_RMSE={autonomous_m2d['M2d_Exp_Add']['lowT_PIS_RMSE']:.1f} MPa, z={autonomous_m2d['M2d_Exp_Add']['lowT_false_zeros']}/33")

    # Fig. 21(a) calibration cutoff (e_max in [0.15, full]), +/-7 MPa scatter shift, & pcov propagation
    print("\n  Fig. 21(a) Calibration Cutoff, +/-7 MPa Shift & Covariance Propagation Audit:")
    s0_01_c = float(voce4(0.01, *cal["p0"]))
    def recal_subset(e2_s, s2_s):
        dsy01_s = float(np.interp(0.01, e2_s, s2_s)) - s0_01_c
        p1b_s, cov1b_s = curve_fit(lambda e, es, c: voce4(e + es, *cal["p0"]) + c, e2_s, s2_s, p0=[0.075, 41.0], bounds=([0, -200], [1, 500]))
        p2a_s, cov2a_s = curve_fit(lambda e, dsy, b: sy0_f + dsy + ((ssat_f - sy0_f) / b) * (1.0 - np.exp(-b * np.maximum(0, e - 0.002) / er0_f)) + th4_f * np.maximum(0, e - 0.002),
                                   e2_s, s2_s, p0=[170, 2.9], bounds=([0, 1.0], [600, 50.0]))
        p2r_s, cov2r_s = curve_fit(lambda e, sobs, b: 250.0 + np.sqrt((sd0_f + ((ssat_f - sy0_f) / b) * (1.0 - np.exp(-b * np.maximum(0, e - 0.002) / er0_f)) + th4_f * np.maximum(0, e - 0.002)) ** 2 + sobs ** 2),
                                   e2_s, s2_s, p0=[400, 1.5], bounds=([0, 1.0], [1200, 50.0]))
        p3_s, cov3_s = curve_fit(lambda e, scl, e0c, sres: 250.0 + np.sqrt((voce4(e, *cal["p0"]) - 250.0) ** 2 + (scl ** 2) * clearance_kernel(e - 0.002, e0c, "erlang2")[0] + sres ** 2),
                                 e2_s, s2_s, p0=[350, 0.025, 280], bounds=([0, 0.002, 0], [1200, 0.4, 800]))
        ac_s = float(p1b_s[1] / dsy01_s)
        k2a_s = float((p2a_s[1] - 1.0) / (p2a_s[0] / sy0_f))
        k2r_s = float((p2r_s[1] - 1.0) / ((p2r_s[0] / sd0_f) ** 2))
        e0_s = float(p3_s[1])
        fcl_s = float((p3_s[0] ** 2) / (p3_s[0] ** 2 + p3_s[2] ** 2))
        ev_s = evaluate_dataset(low_raw, e0_s, fcl_s, alpha_c=ac_s, kappa_2ca=k2a_s, kappa_2cr=k2r_s, n_grid=2001)
        met_s = compute_metrics(ev_s, keys=["M1b", "M2cA", "M2cR", "M3"])
        return dict(ac=ac_s, k2a=k2a_s, k2r=k2r_s, e0=e0_s, fcl=fcl_s, met=met_s,
                    fits=(p1b_s, cov1b_s, p2a_s, cov2a_s, p2r_s, cov2r_s, p3_s, cov3_s, dsy01_s), ev=ev_s)

    cutoff_audit = []
    for emax_c in [0.15, 0.20, 0.30, 0.50, 0.80]:
        mc_mask = cal["e2v"] <= emax_c
        rc = recal_subset(cal["e2v"][mc_mask], cal["s2v"][mc_mask])
        row_c = dict(
            e_max=float(emax_c), n_pts=int(mc_mask.sum()),
            M1b_alpha_c=rc["ac"], M1b_UE_RMSE=rc["met"]["M1b"]["UE_RMSE"], M1b_mean_UE=rc["met"]["M1b"]["mean_UE"],
            M2cA_kappa=rc["k2a"], M2cA_UE_RMSE=rc["met"]["M2cA"]["UE_RMSE"], M2cA_PIS_RMSE=rc["met"]["M2cA"]["PIS_RMSE"],
            M2cR_kappa=rc["k2r"], M2cR_UE_RMSE=rc["met"]["M2cR"]["UE_RMSE"], M2cR_PIS_RMSE=rc["met"]["M2cR"]["PIS_RMSE"],
            M3_e0=rc["e0"], M3_fcl=rc["fcl"], M3_UE_RMSE=rc["met"]["M3"]["UE_RMSE"], M3_PIS_RMSE=rc["met"]["M3"]["PIS_RMSE"],
        )
        cutoff_audit.append(row_c)
        print(f"    e_max={emax_c:.2f} (n={row_c['n_pts']:3d}): M1b={row_c['M1b_UE_RMSE']:.2f}% | M2cA={row_c['M2cA_UE_RMSE']:.2f}%/{row_c['M2cA_PIS_RMSE']:.1f} | M2cR={row_c['M2cR_UE_RMSE']:.2f}%/{row_c['M2cR_PIS_RMSE']:.1f} | M3={row_c['M3_UE_RMSE']:.2f}%/{row_c['M3_PIS_RMSE']:.1f}")

    shift_audit = []
    h25_shift_ue = {}
    for sh_mpa in [-7.0, 0.0, +7.0]:
        rc = recal_subset(cal["e2v"], cal["s2v"] + sh_mpa)
        h25_u = float(rc["ev"][rc["ev"]["label"] == "H@25C"]["M3_UE"].iloc[0])
        h25_shift_ue[f"{sh_mpa:+.0f}MPa"] = h25_u
        row_s = dict(
            shift_MPa=float(sh_mpa),
            M1b_alpha_c=rc["ac"], M1b_UE_RMSE=rc["met"]["M1b"]["UE_RMSE"],
            M2cA_kappa=rc["k2a"], M2cA_UE_RMSE=rc["met"]["M2cA"]["UE_RMSE"], M2cA_PIS_RMSE=rc["met"]["M2cA"]["PIS_RMSE"],
            M2cR_kappa=rc["k2r"], M2cR_UE_RMSE=rc["met"]["M2cR"]["UE_RMSE"], M2cR_PIS_RMSE=rc["met"]["M2cR"]["PIS_RMSE"],
            M3_e0=rc["e0"], M3_fcl=rc["fcl"], M3_UE_RMSE=rc["met"]["M3"]["UE_RMSE"], M3_PIS_RMSE=rc["met"]["M3"]["PIS_RMSE"],
            M3_H25C_UE=h25_u,
        )
        shift_audit.append(row_s)
        print(f"    shift={sh_mpa:+4.1f} MPa: M2cA={row_s['M2cA_UE_RMSE']:.2f}% | M2cR={row_s['M2cR_UE_RMSE']:.2f}% | M3={row_s['M3_UE_RMSE']:.2f}% (H@25C M3_UE={h25_u:.2f}%)")

    # Parameter covariance propagation (N=200 MC draws, seed=42) on full Fig. 21(a)
    full_rc = recal_subset(cal["e2v"], cal["s2v"])
    p1b_f, cov1b_f, p2a_f, cov2a_f, p2r_f, cov2r_f, p3_f, cov3_f, dsy01_f = full_rc["fits"]
    rng_pc = np.random.default_rng(42)
    N_pc = 200
    pc_samples = {m: ([], []) for m in ["M1b", "M2cA", "M2cR", "M3"]}
    for _ in range(N_pc):
        d1b = rng_pc.multivariate_normal(p1b_f, cov1b_f)
        d2a = rng_pc.multivariate_normal(p2a_f, cov2a_f)
        d2r = rng_pc.multivariate_normal(p2r_f, cov2r_f)
        d3 = rng_pc.multivariate_normal(p3_f, cov3_f)
        ev_mc = evaluate_dataset(
            low_raw, max(0.005, float(d3[1])), float((d3[0] ** 2) / (d3[0] ** 2 + d3[2] ** 2)),
            alpha_c=max(0.0, float(d1b[1] / dsy01_f)),
            kappa_2ca=max(0.0, float((d2a[1] - 1.0) / (d2a[0] / sy0_f))),
            kappa_2cr=max(0.0, float((d2r[1] - 1.0) / ((d2r[0] / sd0_f) ** 2))),
            n_grid=1001
        )
        met_mc = compute_metrics(ev_mc, keys=["M1b", "M2cA", "M2cR", "M3"])
        for m in ["M1b", "M2cA", "M2cR", "M3"]:
            pc_samples[m][0].append(met_mc[m]["UE_RMSE"])
            pc_samples[m][1].append(met_mc[m]["PIS_RMSE"])
    pcov_propagation = {}
    for m in ["M1b", "M2cA", "M2cR", "M3"]:
        ua, pa = np.array(pc_samples[m][0]), np.array(pc_samples[m][1])
        pcov_propagation[m] = dict(
            UE_RMSE_CI95=[float(np.percentile(ua, 2.5)), float(np.percentile(ua, 97.5))],
            UE_RMSE_SD=float(ua.std()),
            PIS_RMSE_CI95=[float(np.percentile(pa, 2.5)), float(np.percentile(pa, 97.5))],
            PIS_RMSE_SD=float(pa.std()),
        )
        print(f"    pcov MC ({N_pc}) {m:5s}: UE_RMSE 95%=[{pcov_propagation[m]['UE_RMSE_CI95'][0]:.3f},{pcov_propagation[m]['UE_RMSE_CI95'][1]:.3f}]% (SD={pcov_propagation[m]['UE_RMSE_SD']:.3f}%) | PIS 95%=[{pcov_propagation[m]['PIS_RMSE_CI95'][0]:.1f},{pcov_propagation[m]['PIS_RMSE_CI95'][1]:.1f}] MPa")

    # 3-point vs full-curve Voce reconstruction audit on all 8 native-vector Chakin 2025 panels
    print("\n  3-Point vs Full-Curve Voce Reconstruction Audit (Chakin 2025 native vectors, 8 panels):")
    df_chk = df_master[df_master["dataset"] == "Chakin2025"].reset_index(drop=True)
    voce_3pt_audit_rows = []
    voce_diffs = {m: [] for m in ["M1", "M1b", "M2b", "M2cA", "M2cR", "M3"]}
    for idx_p, (pnl, (var, dpa, tirr, tt, u_idx, i_idx)) in enumerate(CHAKIN_PANEL_MAP.items()):
        r = df_chk.iloc[idx_p]
        s0_3, t0_3, m_3 = invert_voce_3pt(r["sy0"], r["uts0"], r["uep0"])
        eps_all, sig_all = [], []
        for ci in u_idx:
            df_c = pd.read_csv(os.path.join(DATA_DIR, f"chakin_{pnl}_c{ci}.csv"))
            ee, ss = df_c["eng_strain_pct"].values / 100.0, df_c["eng_stress_MPa"].values
            im = int(np.argmax(ss))
            eu_c, su_c = ee[:im + 1], ss[:im + 1]
            uts_c = su_c[-1]
            m_el = (su_c > 0.2 * uts_c) & (su_c < 0.65 * uts_c)
            Ea_c, ba_c = np.polyfit(eu_c[m_el], su_c[m_el], 1)
            ep_e = eu_c - (su_c - ba_c) / Ea_c
            mk_c = ep_e >= 0.002
            eps_all.append(np.log(1.0 + ep_e[mk_c]))
            sig_all.append(su_c[mk_c] * (1.0 + ep_e[mk_c]))
        ep_u = np.concatenate(eps_all)
        st_u = np.concatenate(sig_all)
        rmse_3pt = float(np.sqrt(np.mean((st_u - s0_3(ep_u)) ** 2)))
        pf, _ = curve_fit(lambda e, sy, ds, er: sy + ds * (1.0 - np.exp(-np.maximum(0.0, e - 0.002) / er)),
                          ep_u, st_u, p0=[r["sy0"], m_3["ds"], m_3["er"]], bounds=([100, 1, 1e-3], [1200, 800, 0.5]))
        rmse_full = float(np.sqrt(np.mean((st_u - (pf[0] + pf[1] * (1.0 - np.exp(-np.maximum(0.0, ep_u - 0.002) / pf[2])))) ** 2)))
        s0_f = lambda e, p=pf: p[0] + p[1] * (1.0 - np.exp(-np.maximum(0.0, np.asarray(e, dtype=float) - 0.002) / p[2]))
        t0_f = lambda e, p=pf: (p[1] / p[2]) * np.exp(-np.maximum(0.0, np.asarray(e, dtype=float) - 0.002) / p[2])
        eu0_f, spis0_f, _ = first_considere(s0_f, t0_f)
        meta_f = dict(ssat=pf[0] + pf[1], er=pf[2], ds=pf[1], th4=0.0, th_y=pf[1] / pf[2], eu0=eu0_f, spis0=spis0_f)
        out_3 = evaluate_models_on_row(r, e0_tr, fcl_tr, alpha_c=alpha_c_tr, f_res_1c=f_res_1c_tr, kappa_2ca=kap_2ca_tr, kappa_2cr=kap_2cr_tr)
        sy0_fc, sy1_fc = float(pf[0]), float(r["sy1"])
        dsy_fc = sy1_fc - sy0_fc
        sl_fc = 0.45 * sy0_fc
        if sy1_fc >= spis0_f:
            u1_f = 0.0
        elif dsy_fc <= 0.0:
            eu_t, _, _ = first_considere(lambda e: s0_f(e) + dsy_fc, t0_f); u1_f = (np.exp(eu_t) - 1.0) * 100.0
        else:
            esh = brentq(lambda z: float(s0_f(z) - sy1_fc), 0.002, eu0_f, xtol=1e-13) - 0.002
            u1_f = (np.exp(max(0.0, eu0_f - esh)) - 1.0) * 100.0
        u1b_f, _ = eval_m1b_row(s0_f, t0_f, meta_f, sy0_fc, sy1_fc, alpha_c_tr)
        if dsy_fc > 1.0:
            sobs2_f = (sy1_fc - sl_fc) ** 2 - (sy0_fc - sl_fc) ** 2
            eu_t, _, _ = first_considere(lambda e: sl_fc + np.sqrt((s0_f(e) - sl_fc) ** 2 + sobs2_f),
                                         lambda e: ((s0_f(e) - sl_fc) / np.sqrt((s0_f(e) - sl_fc) ** 2 + sobs2_f)) * t0_f(e))
            u2b_f = (np.exp(eu_t) - 1.0) * 100.0
            u2ca_f, _, _ = eval_m2c_add_row(s0_f, t0_f, meta_f, sy0_fc, sy1_fc, kap_2ca_tr)
            u2cr_f, _ = eval_m2c_rss_row(s0_f, t0_f, meta_f, sy0_fc, sy1_fc, kap_2cr_tr)
            scl2_f, sres2_f = fcl_tr * sobs2_f, (1.0 - fcl_tr) * sobs2_f
            eu_t, _, _ = first_considere(lambda e: sl_fc + np.sqrt((s0_f(e) - sl_fc) ** 2 + scl2_f * clearance_kernel(e - 0.002, e0_tr)[0] + sres2_f),
                                         lambda e: ((s0_f(e) - sl_fc) * t0_f(e) + 0.5 * scl2_f * clearance_kernel(e - 0.002, e0_tr)[1]) / np.sqrt((s0_f(e) - sl_fc) ** 2 + scl2_f * clearance_kernel(e - 0.002, e0_tr)[0] + sres2_f))
            u3_f = (np.exp(eu_t) - 1.0) * 100.0
        else:
            eu_t, _, _ = first_considere(lambda e: s0_f(e) + dsy_fc, t0_f)
            u2b_f = u2ca_f = u2cr_f = u3_f = (np.exp(eu_t) - 1.0) * 100.0
        for mk, uf in [("M1", u1_f), ("M1b", u1b_f), ("M2b", u2b_f), ("M2cA", u2ca_f), ("M2cR", u2cr_f), ("M3", u3_f)]:
            voce_diffs[mk].append(float(abs(uf - out_3[f"{mk}_UE"])))
        voce_3pt_audit_rows.append(dict(
            panel=pnl, Tirr=float(tirr), unirr_RMSE_3pt_MPa=rmse_3pt, unirr_RMSE_full_MPa=rmse_full,
            dUE_M2cA_pct=float(abs(u2ca_f - out_3["M2cA_UE"])),
            dUE_M2cR_pct=float(abs(u2cr_f - out_3["M2cR_UE"])),
            dUE_M3_pct=float(abs(u3_f - out_3["M3_UE"])),
        ))
    voce_3pt_audit = dict(
        unirr_RMSE_3pt_range_MPa=[float(min(r["unirr_RMSE_3pt_MPa"] for r in voce_3pt_audit_rows)),
                                  float(max(r["unirr_RMSE_3pt_MPa"] for r in voce_3pt_audit_rows))],
        unirr_RMSE_full_range_MPa=[float(min(r["unirr_RMSE_full_MPa"] for r in voce_3pt_audit_rows)),
                                   float(max(r["unirr_RMSE_full_MPa"] for r in voce_3pt_audit_rows))],
        max_dUE_lowT_4panels={mk: float(max(voce_diffs[mk][:4])) for mk in voce_diffs},
        mean_dUE_all8={mk: float(np.mean(voce_diffs[mk])) for mk in voce_diffs},
        max_dUE_all8={mk: float(max(voce_diffs[mk])) for mk in voce_diffs},
        panels=voce_3pt_audit_rows,
    )
    print(f"    Unirradiated pre-necking curve RMSE: 3-pt Voce {voce_3pt_audit['unirr_RMSE_3pt_range_MPa'][0]:.1f}-{voce_3pt_audit['unirr_RMSE_3pt_range_MPa'][1]:.1f} MPa vs full-curve {voce_3pt_audit['unirr_RMSE_full_range_MPa'][0]:.1f}-{voce_3pt_audit['unirr_RMSE_full_range_MPa'][1]:.1f} MPa")
    print(f"    Low-T (330 C, 4 panels) max |dUE_full - dUE_3pt|: M3={voce_3pt_audit['max_dUE_lowT_4panels']['M3']:.2f}%, M2cA={voce_3pt_audit['max_dUE_lowT_4panels']['M2cA']:.2f}%, M2cR={voce_3pt_audit['max_dUE_lowT_4panels']['M2cR']:.2f}%")

    # Model-free experimental pre-necking average hardening rate & Considere curvature index H_irr
    eu0_lt = np.log(1.0 + lowT["uep0"].values / 100.0)
    eu1_lt = np.log(1.0 + lowT["uep1"].values / 100.0)
    th_bar0_lt = (lowT["PIS0"].values - lowT["sy0"].values) / np.maximum(1e-4, eu0_lt - 0.002)
    H0_lt = th_bar0_lt / lowT["PIS0"].values
    # Strictly conservative lower bound on average pre-necking hardening rate (denominator eu1_lt from 0)
    th_bar1_lt = (lowT["PIS_obs"].values - lowT["sy1"].values) / eu1_lt
    H1_lt = th_bar1_lt / lowT["PIS_obs"].values
    m_sup_lt = (lowT["dataset"].values == "Bhattacharya2021") & (lowT["sy1"].values > lowT["PIS0"].values)
    # Hermite-Hadamard convexity bound R_conv = th_bar / [0.5*(theta_y0 + PIS_obs)] for Voce vs Swift
    rv_hh, rs_hh, thy_v_list, thy_s_list = [], [], [], []
    for i_r, (_, r_hh) in enumerate(lowT.iterrows()):
        _, _, mv_hh = invert_voce_3pt(r_hh["sy0"], r_hh["uts0"], r_hh["uep0"])
        _, ts_hh, _ = invert_swift_3pt(r_hh["sy0"], r_hh["uts0"], r_hh["uep0"])
        tv0, ts0 = float(mv_hh["th_y"]), float(ts_hh(0.002))
        thy_v_list.append(tv0); thy_s_list.append(ts0)
        rv_hh.append(float(th_bar1_lt[i_r] / (0.5 * (tv0 + r_hh["PIS_obs"]))))
        rs_hh.append(float(th_bar1_lt[i_r] / (0.5 * (ts0 + r_hh["PIS_obs"]))))
    rv_hh, rs_hh = np.array(rv_hh), np.array(rs_hh)
    m_bhatt_lt = (lowT["dataset"].values == "Bhattacharya2021")
    model_free_curvature = dict(
        n_lowT=int(len(lowT)),
        n_H_irr_gt_1=int((H1_lt > 1.0).sum()),
        n_H_irr_gt_2=int((H1_lt > 2.0).sum()),
        th_bar_irr_median_MPa=float(np.median(th_bar1_lt)),
        H_irr_median=float(np.median(H1_lt)),
        H_irr_min=float(np.min(H1_lt)),
        H_irr_max=float(np.max(H1_lt)),
        H_unirr_median=float(np.median(H0_lt)),
        bhatt_super_n=int(m_sup_lt.sum()),
        bhatt_super_th_bar_min_MPa=float(np.min(th_bar1_lt[m_sup_lt])),
        bhatt_super_th_bar_max_MPa=float(np.max(th_bar1_lt[m_sup_lt])),
        bhatt_super_th_bar_median_MPa=float(np.median(th_bar1_lt[m_sup_lt])),
        bhatt_super_H_irr_min=float(np.min(H1_lt[m_sup_lt])),
        bhatt_super_H_irr_max=float(np.max(H1_lt[m_sup_lt])),
        bhatt_super_H_irr_median=float(np.median(H1_lt[m_sup_lt])),
        bhatt_super_ratio_vs_unirr_median=float(np.median(th_bar1_lt[m_sup_lt] / th_bar0_lt[m_sup_lt])),
        voce_median_theta_y0_MPa=float(np.median(thy_v_list)),
        swift_median_theta_y0_MPa=float(np.median(thy_s_list)),
        voce_HH_viol_lowT=int((rv_hh > 1.0).sum()),
        voce_HH_viol_bhatt=int((rv_hh[m_bhatt_lt] > 1.0).sum()),
        swift_HH_viol_lowT=int((rs_hh > 1.0).sum()),
        swift_HH_viol_bhatt=int((rs_hh[m_bhatt_lt] > 1.0).sum()),
    )
    print(f"\n  Model-free experimental Considere curvature H_irr = [(PIS-sy1)/eu1]/PIS (33 low-T):")
    print(f"    H_irr > 1 in {model_free_curvature['n_H_irr_gt_1']}/33 (>2 in {model_free_curvature['n_H_irr_gt_2']}/33), median H_irr={model_free_curvature['H_irr_median']:.2f} (range {model_free_curvature['H_irr_min']:.2f}-{model_free_curvature['H_irr_max']:.2f}), median th_bar_irr={model_free_curvature['th_bar_irr_median_MPa']:.0f} MPa")
    print(f"    14 super-threshold Bhattacharya: H_irr={model_free_curvature['bhatt_super_H_irr_min']:.2f}-{model_free_curvature['bhatt_super_H_irr_max']:.2f} (med {model_free_curvature['bhatt_super_H_irr_median']:.2f}), th_bar={model_free_curvature['bhatt_super_th_bar_min_MPa']:.0f}-{model_free_curvature['bhatt_super_th_bar_max_MPa']:.0f} MPa (med {model_free_curvature['bhatt_super_th_bar_median_MPa']:.0f} MPa, {model_free_curvature['bhatt_super_ratio_vs_unirr_median']:.2f}x unirr)")
    print(f"    Hermite-Hadamard convexity bound R_conv>1: Voce={model_free_curvature['voce_HH_viol_lowT']}/33 ({model_free_curvature['voce_HH_viol_bhatt']}/20 Bhatt, med th_y0={model_free_curvature['voce_median_theta_y0_MPa']:.0f} MPa) vs Swift={model_free_curvature['swift_HH_viol_lowT']}/33 ({model_free_curvature['swift_HH_viol_bhatt']}/20 Bhatt, med th_y0={model_free_curvature['swift_median_theta_y0_MPa']:.0f} MPa)")

    # Direct pre-necking irradiated true stress-strain curve RMSE on Chakin 2025 native-vector panels
    chakin_irr_prenecking = []
    for idx_p, (pnl, (var, dpa, tirr, tt, u_idx, i_idx)) in enumerate(CHAKIN_PANEL_MAP.items()):
        r_ch = df_chk.iloc[idx_p]
        if r_ch["sy1"] - r_ch["sy0"] <= 1.0:
            continue
        eps_i, sig_i = [], []
        for ci in i_idx:
            dfc = pd.read_csv(os.path.join(DATA_DIR, f"chakin_{pnl}_c{ci}.csv"))
            ee, ss = dfc["eng_strain_pct"].values / 100.0, dfc["eng_stress_MPa"].values
            im_c = int(np.argmax(ss))
            eu_c, su_c = ee[:im_c + 1], ss[:im_c + 1]
            uts_c = su_c[-1]
            m_el = (su_c > 0.2 * uts_c) & (su_c < 0.65 * uts_c)
            Ea_c, ba_c = np.polyfit(eu_c[m_el], su_c[m_el], 1)
            ep_e = eu_c - (su_c - ba_c) / Ea_c
            mk_c = ep_e >= 0.002
            if mk_c.sum() >= 3:
                eps_i.append(np.log(1.0 + ep_e[mk_c]))
                sig_i.append(su_c[mk_c] * (1.0 + ep_e[mk_c]))
        if not eps_i:
            continue
        ep_i = np.concatenate(eps_i); st_i = np.concatenate(sig_i)
        s0_c, _, m_c = invert_voce_3pt(r_ch["sy0"], r_ch["uts0"], r_ch["uep0"])
        sy0_c, sy1_c, dsy_c = r_ch["sy0"], r_ch["sy1"], r_ch["sy1"] - r_ch["sy0"]
        sl_c = 0.45 * sy0_c; sd0_c = sy0_c - sl_c; sobs2_c = (sy1_c - sl_c) ** 2 - sd0_c ** 2
        ds_c, er_c = m_c["ds"], m_c["er"]
        ba_c = 1.0 + kap_2ca_tr * (dsy_c / sy0_c)
        br_c = 1.0 + kap_2cr_tr * (sobs2_c / (sd0_c ** 2))
        de_i = np.maximum(0.0, ep_i - 0.002)
        s_2b = sl_c + np.sqrt((s0_c(ep_i) - sl_c) ** 2 + sobs2_c)
        s_2ca = sy1_c + (ds_c / ba_c) * (1.0 - np.exp(-ba_c * de_i / er_c))
        s_2cr = sl_c + np.sqrt((sd0_c + (ds_c / br_c) * (1.0 - np.exp(-br_c * de_i / er_c))) ** 2 + sobs2_c)
        s_3 = sl_c + np.sqrt((s0_c(ep_i) - sl_c) ** 2 + fcl_tr * sobs2_c * clearance_kernel(de_i, e0_tr)[0] + (1.0 - fcl_tr) * sobs2_c)
        chakin_irr_prenecking.append(dict(
            panel=pnl, Tirr=float(tirr), n_pts=int(len(ep_i)), ep_max_pct=float(ep_i.max() * 100.0),
            M2b_RMSE_MPa=float(np.sqrt(np.mean((st_i - s_2b) ** 2))),
            M2cA_RMSE_MPa=float(np.sqrt(np.mean((st_i - s_2ca) ** 2))),
            M2cR_RMSE_MPa=float(np.sqrt(np.mean((st_i - s_2cr) ** 2))),
            M3_RMSE_MPa=float(np.sqrt(np.mean((st_i - s_3) ** 2))),
        ))
    print("  Chakin 2025 irradiated pre-necking true stress-strain curve RMSE [MPa]:")
    for cr in chakin_irr_prenecking:
        print(f"    {cr['panel']:18s} (Tirr={int(cr['Tirr'])}C, n={cr['n_pts']:4d}): M2b={cr['M2b_RMSE_MPa']:4.1f} | M2cA={cr['M2cA_RMSE_MPa']:4.1f} | M2cR={cr['M2cR_RMSE_MPa']:4.1f} | M3={cr['M3_RMSE_MPa']:4.1f}")

    # Self-consistent Hart viscoplastic stability criterion: theta(eu) = (1 - m) * sigma(eu) on BOTH unirr & irr
    print("\n  Self-Consistent Hart Viscoplastic Stability Check theta = (1 - m)*sigma (Low-T n=33):")
    def invert_voce_hart(sy0_h, uts0_h, uep0_h, mr):
        eu0_h = np.log(1.0 + uep0_h / 100.0)
        de_h = max(1e-4, eu0_h - 0.002)
        spis0_h = uts0_h * (1.0 + uep0_h / 100.0)
        H0_h = (spis0_h - sy0_h) / ((1.0 - mr) * spis0_h * de_h)
        xh = 1e-4 if H0_h <= 1.0001 else brentq(lambda z: (np.exp(z) - 1.0) / z - H0_h, 1e-7, 45.0, xtol=1e-13)
        er_h = de_h / xh
        ds_h = (1.0 - mr) * spis0_h * er_h * np.exp(xh)
        ssat_h = sy0_h + ds_h
        return (lambda e: ssat_h - ds_h * np.exp(-(np.asarray(e, dtype=float) - 0.002) / er_h)), (lambda e: (ds_h / er_h) * np.exp(-(np.asarray(e, dtype=float) - 0.002) / er_h)), dict(ssat=ssat_h, er=er_h, ds=ds_h, eu0=eu0_h, spis0=spis0_h)

    def first_hart(sf, tf, mr, n_grid=2001):
        es = np.linspace(0.002, 0.25, n_grid)
        g = tf(es) - (1.0 - mr) * sf(es)
        if g[0] <= 0.0:
            return 0.002, float(sf(0.002)), True
        idx = np.where(g <= 0.0)[0]
        if len(idx) == 0:
            return 0.25, float(sf(0.25)), False
        k = int(idx[0])
        eu = brentq(lambda z: float(tf(z) - (1.0 - mr) * sf(z)), es[k - 1], es[k], xtol=1e-12)
        return float(eu), float(sf(eu)), False

    hart_sens = []
    for m_h in [0.000, 0.008, 0.015, 0.025]:
        hp = {mk: ([], []) for mk in ["M1b", "M2cA", "M2cR", "M3"]}
        for _, r in low_raw.iterrows():
            s0_h, t0_h, mt_h = invert_voce_hart(r["sy0"], r["uts0"], r["uep0"], m_h)
            sy0_h, sy1_h, dsy_h = r["sy0"], r["sy1"], r["sy1"] - r["sy0"]
            sl_h = 0.45 * sy0_h; sd0_h = sy0_h - sl_h
            sobs2_h = (sy1_h - sl_h) ** 2 - sd0_h ** 2
            ds_h, er_h = mt_h["ds"], mt_h["er"]
            c_h = alpha_c_tr * dsy_h
            if sy1_h - c_h >= mt_h["spis0"]:
                hp["M1b"][0].append(0.0); hp["M1b"][1].append(sy1_h)
            else:
                esh = brentq(lambda z: float(s0_h(z) - (sy1_h - c_h)), 0.002, mt_h["eu0"]) - 0.002
                eu, pis, h0 = first_hart(lambda e: s0_h(e + esh) + c_h, lambda e: t0_h(e + esh), m_h)
                hp["M1b"][0].append(0.0 if h0 else (np.exp(eu) - 1.0) * 100.0); hp["M1b"][1].append(pis)
            ba = 1.0 + kap_2ca_tr * (dsy_h / sy0_h)
            eu, pis, h0 = first_hart(lambda e: sy1_h + (ds_h / ba) * (1.0 - np.exp(-ba * (e - 0.002) / er_h)),
                                     lambda e: (ds_h / er_h) * np.exp(-ba * (e - 0.002) / er_h), m_h)
            hp["M2cA"][0].append(0.0 if h0 else (np.exp(eu) - 1.0) * 100.0); hp["M2cA"][1].append(pis)
            br = 1.0 + kap_2cr_tr * (sobs2_h / (sd0_h ** 2))
            eu, pis, h0 = first_hart(lambda e: sl_h + np.sqrt((sd0_h + (ds_h / br) * (1.0 - np.exp(-br * (e - 0.002) / er_h))) ** 2 + sobs2_h),
                                     lambda e: ((sd0_h + (ds_h / br) * (1.0 - np.exp(-br * (e - 0.002) / er_h))) / np.sqrt((sd0_h + (ds_h / br) * (1.0 - np.exp(-br * (e - 0.002) / er_h))) ** 2 + sobs2_h)) * (ds_h / er_h) * np.exp(-br * (e - 0.002) / er_h), m_h)
            hp["M2cR"][0].append(0.0 if h0 else (np.exp(eu) - 1.0) * 100.0); hp["M2cR"][1].append(pis)
            scl2_h, sres2_h = fcl_tr * sobs2_h, (1.0 - fcl_tr) * sobs2_h
            eu, pis, h0 = first_hart(lambda e: sl_h + np.sqrt((s0_h(e) - sl_h) ** 2 + scl2_h * clearance_kernel(e - 0.002, e0_tr)[0] + sres2_h),
                                     lambda e: ((s0_h(e) - sl_h) * t0_h(e) + 0.5 * scl2_h * clearance_kernel(e - 0.002, e0_tr)[1]) / np.sqrt((s0_h(e) - sl_h) ** 2 + scl2_h * clearance_kernel(e - 0.002, e0_tr)[0] + sres2_h), m_h)
            hp["M3"][0].append(0.0 if h0 else (np.exp(eu) - 1.0) * 100.0); hp["M3"][1].append(pis)
        hr = dict(m_rate=float(m_h))
        for mk in ["M1b", "M2cA", "M2cR", "M3"]:
            uh, ph = np.array(hp[mk][0]), np.array(hp[mk][1])
            hr[f"{mk}_UE_RMSE"] = float(np.sqrt(np.mean((uh - obs_u_low) ** 2)))
            hr[f"{mk}_PIS_RMSE"] = float(np.sqrt(np.mean((ph - obs_p_low) ** 2)))
        hart_sens.append(hr)
        print(f"    m={m_h:.3f}: M1b={hr['M1b_UE_RMSE']:.2f}%/{hr['M1b_PIS_RMSE']:.1f} | M2cA={hr['M2cA_UE_RMSE']:.2f}%/{hr['M2cA_PIS_RMSE']:.1f} | M2cR={hr['M2cR_UE_RMSE']:.2f}%/{hr['M2cR_PIS_RMSE']:.1f} | M3={hr['M3_UE_RMSE']:.2f}%/{hr['M3_PIS_RMSE']:.1f}")

    # Considere root-finder grid convergence (relying on N=5001, testing up to N=20001)
    print(f"\n[7] Considere Grid Convergence Table (n_grid = 501 -> 20001 on Low-T n={len(low_raw)}):")
    conv_cons = []
    ref_ev = evaluate_dataset(low_raw, e0_tr, fcl_tr, alpha_c=alpha_c_tr, f_res_1c=f_res_1c_tr,
                              kappa_2ca=kap_2ca_tr, kappa_2cr=kap_2cr_tr, n_grid=20001)
    for ng in [501, 2001, 5001, 10001, 20001]:
        ev_g = evaluate_dataset(low_raw, e0_tr, fcl_tr, alpha_c=alpha_c_tr, f_res_1c=f_res_1c_tr,
                                kappa_2ca=kap_2ca_tr, kappa_2cr=kap_2cr_tr, n_grid=ng)
        max_d_ue = float(np.max(np.abs(ev_g["M3_UE"].values - ref_ev["M3_UE"].values)))
        max_d_pis = float(np.max(np.abs(ev_g["M3_PIS"].values - ref_ev["M3_PIS"].values)))
        conv_cons.append(dict(n_grid=ng, max_diff_UE_pct=max_d_ue, max_diff_PIS_MPa=max_d_pis))
        print(f"  n_grid={ng:5d}: max|dUE|={max_d_ue:.3e}%, max|dPIS|={max_d_pis:.3e} MPa")

    # 6. Exact-Equilibrium Implicit 1D Axisymmetric Necking Bar Simulation (Chakin 2025: L0=10 mm, D0=2 mm)
    print("\n[8] Exact-Equilibrium 1D Axisymmetric Necking Bar (Chakin 2025: L0=10 mm, D0=2 mm, c_aif=0.25, ell_g=1.0 mm):")
    chakin_sy1 = {r["label"]: r["sy1"] for _, r in df_master[df_master["dataset"] == "Chakin2025"].iterrows()}
    bar_cases = [
        ("chakin_980_780_330C_25C_c1.csv",  "chakin_980_780_330C_25C_c2.csv",  "980/780 25C (20.8 dpa)",  chakin_sy1["980/780_330C->25C"]),
        ("chakin_980_780_330C_325C_c0.csv", "chakin_980_780_330C_325C_c3.csv", "980/780 325C (20.8 dpa)", chakin_sy1["980/780_330C->325C"]),
        ("chakin_1100_700_330C_25C_c0.csv", "chakin_1100_700_330C_25C_c2.csv", "1100/700 25C (22.1 dpa)", chakin_sy1["1100/700_330C->25C"]),
        ("chakin_1100_700_330C_325C_c0.csv","chakin_1100_700_330C_325C_c3.csv","1100/700 325C (22.1 dpa)",chakin_sy1["1100/700_330C->325C"]),
    ]
    bar_results = {}
    bar_summary_json = []
    for fn_u, fn_i, lbl, sy1_obs in bar_cases:
        p_u, th4_u, _, _ = fit_chakin_unirr_curve(fn_u)
        sy0_u, ds_u, er_u = p_u
        sig0_fn = lambda e, sy0=sy0_u, ds=ds_u, er=er_u, th4=th4_u: (
            sy0 + ds * (1.0 - np.exp(-np.maximum(0.0, e - 0.002) / er)) + th4 * np.maximum(0.0, e - 0.002)
        )
        dsy_u = sy1_obs - sy0_u
        sl = 0.45 * sy0_u
        sobs2 = (sy1_obs - sl) ** 2 - (sy0_u - sl) ** 2
        scl2, sres2 = fcl_tr * sobs2, (1.0 - fcl_tr) * sobs2

        # M1b (shift+c) on full Stage-IV curve
        target_1b = sy1_obs - alpha_c_tr * dsy_u
        esh_1b = brentq(lambda es: float(sig0_fn(0.002 + es) - target_1b), 0.0, 10.0)
        sf_m1b = lambda e, sig0=sig0_fn, es=esh_1b, c=alpha_c_tr * dsy_u: sig0(e + es) + c
        # M2b (unmodified theta_0, RSS)
        sf_m2b = lambda e, sig0=sig0_fn, sl=sl, sobs2=sobs2: sl + np.sqrt((sig0(e) - sl) ** 2 + sobs2)
        # M2c-Add (KM enhanced dynamic recovery, additive, no softening)
        beta_2ca = 1.0 + kap_2ca_tr * (dsy_u / sy0_u)
        sf_m2ca = lambda e, sy1=sy1_obs, ds=ds_u, er=er_u, b=beta_2ca, th4=th4_u: (
            sy1 + (ds / b) * (1.0 - np.exp(-b * np.maximum(0.0, e - 0.002) / er)) + th4 * np.maximum(0.0, e - 0.002)
        )
        # M2c-RSS (KM enhanced dynamic recovery, RSS, no softening — M3's closest bulk twin)
        sd0_u = sy0_u - sl
        beta_2cr = 1.0 + kap_2cr_tr * (sobs2 / (sd0_u ** 2))
        sf_m2cr = lambda e, sd0=sd0_u, ds=ds_u, er=er_u, b=beta_2cr, th4=th4_u, sl=sl, s2=sobs2: (
            sl + np.sqrt((sd0 + (ds / b) * (1.0 - np.exp(-b * np.maximum(0.0, e - 0.002) / er)) + th4 * np.maximum(0.0, e - 0.002)) ** 2 + s2)
        )
        # Perfect plasticity (theta = 0 everywhere: sharpest non-softening bound)
        sf_pp = lambda e, sy1=sy1_obs: np.full_like(np.asarray(e, dtype=float), sy1)
        # M3 (RSS + Yuan-Erlang loop-clearance softening)
        sf_m3 = lambda e, sig0=sig0_fn, sl=sl, scl2=scl2, sres2=sres2: (
            sl + np.sqrt((sig0(e) - sl) ** 2 + scl2 * clearance_kernel(e - 0.002, e0_tr, "erlang2")[0] + sres2)
        )

        res_c = {}
        for mname, sfn, emax_c in [("unirr", sig0_fn, 0.10), ("M2b", sf_m2b, 0.10),
                                   ("M1b", sf_m1b, 0.10), ("M2cA", sf_m2ca, 0.10),
                                   ("M2cR", sf_m2cr, 0.10), ("PP", sf_pp, 0.10), ("M3", sf_m3, 0.10)]:
            eh, sh, _, eqr, lr = simulate_tensile_bar(sfn, Nz=161, de=1e-4, e_max=emax_c, delta0=1e-3, m_rate=0.008, ell_g=1.0, c_aif=0.25)
            epk, spk, sl05, sl10, sl15, sl20 = bar_peak_and_slopes(eh, sh)
            res_c[mname] = dict(e=eh, s=sh, UE=epk * 100.0, UTS=spk, sl05=sl05, sl10=sl10, sl15=sl15, sl20=sl20, max_eq_res=eqr, max_L_res=lr)

        # Experimental Chakin post-peak slopes AFTER subtracting elastic unloading: (1/s0) * ds/de_p
        dfi = pd.read_csv(os.path.join(DATA_DIR, fn_i))
        ei, si = dfi["eng_strain_pct"].values / 100.0, dfi["eng_stress_MPa"].values
        imi = int(np.argmax(si))
        s0i = float(si[imi])
        m_el_i = (si[:imi + 1] > 0.2 * s0i) & (si[:imi + 1] < 0.65 * s0i)
        Ea_i, ba_i = np.polyfit(ei[:imi + 1][m_el_i], si[:imi + 1][m_el_i], 1)
        ep_i = ei - (si - ba_i) / Ea_i
        ep_post, s_post = ep_i[imi:], si[imi:]
        sl05_p = float((np.interp(ep_i[imi] + 0.005, ep_post, s_post) - s0i) / (0.005 * s0i)) if ep_post[-1] >= ep_i[imi] + 0.005 else np.nan
        sl10_p = float((np.interp(ep_i[imi] + 0.010, ep_post, s_post) - s0i) / (0.010 * s0i)) if ep_post[-1] >= ep_i[imi] + 0.010 else np.nan
        res_c["exp_irr"] = dict(fn_u=fn_u, fn_i=fn_i, UTS=s0i, sl05_p=sl05_p, sl10_p=sl10_p)
        bar_results[lbl] = res_c
        bar_summary_json.append(dict(
            case=lbl, exp_sl05_p=sl05_p, exp_sl10_p=sl10_p,
            M2b_UE=res_c["M2b"]["UE"], M2b_sl10=res_c["M2b"]["sl10"], M2b_eq_res=res_c["M2b"]["max_eq_res"],
            M1b_UE=res_c["M1b"]["UE"], M1b_sl10=res_c["M1b"]["sl10"], M1b_sl20=res_c["M1b"]["sl20"],
            M2cA_UE=res_c["M2cA"]["UE"], M2cA_sl10=res_c["M2cA"]["sl10"], M2cA_sl20=res_c["M2cA"]["sl20"],
            M2cR_UE=res_c["M2cR"]["UE"], M2cR_sl10=res_c["M2cR"]["sl10"], M2cR_sl20=res_c["M2cR"]["sl20"], M2cR_eq_res=res_c["M2cR"]["max_eq_res"],
            PP_UE=res_c["PP"]["UE"], PP_sl10=res_c["PP"]["sl10"], PP_sl20=res_c["PP"]["sl20"],
            M3_UE=res_c["M3"]["UE"], M3_sl05=res_c["M3"]["sl05"], M3_sl10=res_c["M3"]["sl10"], M3_sl20=res_c["M3"]["sl20"], M3_eq_res=res_c["M3"]["max_eq_res"]
        ))
        print(f"  {lbl:25s}: Exp sl={sl05_p:+5.2f}/{sl10_p:+5.2f} | M2b={res_c['M2b']['sl10']:+5.2f} | M2cA={res_c['M2cA']['sl10']:+5.2f}/{res_c['M2cA']['sl20']:+5.2f} | M2cR={res_c['M2cR']['sl10']:+5.2f}/{res_c['M2cR']['sl20']:+5.2f} | M1b={res_c['M1b']['sl10']:+5.2f} | PP={res_c['PP']['sl10']:+5.2f}/{res_c['PP']['sl20']:+5.2f} | M3={res_c['M3']['sl05']:+5.2f}/{res_c['M3']['sl10']:+5.2f}/{res_c['M3']['sl20']:+5.2f}")

    # Extreme-localization check & mesh convergence for Perfect Plasticity (theta=0, c_aif=0, Bridgman ON)
    sy1_325 = chakin_sy1["980/780_330C->325C"]
    sf_pp_325 = lambda e: np.full_like(np.asarray(e, dtype=float), sy1_325)
    pp_extreme_conv = []
    for Nz_p, de_p in [(41, 4e-4), (81, 2e-4), (161, 1e-4), (321, 5e-5)]:
        eh_p, sh_p, _, eqr_p, _ = simulate_tensile_bar(sf_pp_325, Nz=Nz_p, de=de_p, e_max=0.05, delta0=1e-2, m_rate=0.002, ell_g=0.0, c_aif=0.0, use_bridgman=True)
        _, _, sl05_p, sl10_p, _, sl20_p = bar_peak_and_slopes(eh_p, sh_p)
        pp_extreme_conv.append(dict(Nz=Nz_p, de=de_p, sl05=sl05_p, sl10=sl10_p, sl20=sl20_p, max_eq_res=eqr_p))
    pp_extreme = dict(m_rate=0.002, delta0=1e-2, c_aif=0.0, **pp_extreme_conv[2])
    print(f"  Perfect plasticity extreme bound convergence (m=0.002, d0=1e-2, c_aif=0, Bridgman ON):")
    for r_p in pp_extreme_conv:
        print(f"    Nz={r_p['Nz']:3d}, de={r_p['de']:.1e}: sl@0.5%={r_p['sl05']:+.4f}, @1.0%={r_p['sl10']:+.4f}, @2.0%={r_p['sl20']:+.4f} (eq={r_p['max_eq_res']:.1e})")

    # Bar mesh & timestep convergence (TWO refinements beyond relied Nz=161 -> Nz=321, 641)
    print("\n[9] 1D Exact-Equilibrium Bar Convergence Table (M3, 980/780 325 C, m=0.008, delta0=1e-3, c_aif=0.25, ell_g=1.0 mm):")
    p_u, th4_u, _, _ = fit_chakin_unirr_curve("chakin_980_780_330C_325C_c0.csv")
    sy0_u, ds_u, er_u = p_u
    sig0_325 = lambda e: sy0_u + ds_u * (1.0 - np.exp(-np.maximum(0.0, e - 0.002) / er_u)) + th4_u * np.maximum(0.0, e - 0.002)
    sl_325 = 0.45 * sy0_u
    sobs2_325 = (sy1_325 - sl_325) ** 2 - (sy0_u - sl_325) ** 2
    sf_m3_325 = lambda e: sl_325 + np.sqrt((sig0_325(e) - sl_325) ** 2 + fcl_tr * sobs2_325 * clearance_kernel(e - 0.002, e0_tr, "erlang2")[0] + (1.0 - fcl_tr) * sobs2_325)

    # M2d-Pow-Add 1D bar check & local necking peak strain comparison on 980/780 325 C
    de_tab_b = np.linspace(0.0, 1.5, 15001)
    h_tab_b, _ = integrate_m2d_pow_ode(de_tab_b, sy0_u, ds_u, er_u, sy1_325 - sy0_u, q_m2d)
    sf_m2d_325 = lambda e: sy1_325 + np.interp(np.maximum(0.0, np.asarray(e, dtype=float) - 0.002), de_tab_b, h_tab_b) + th4_u * np.maximum(0.0, np.asarray(e, dtype=float) - 0.002)
    bar_loc_comp = {}
    for b_lbl, sfn_b, mr_b, d0_b, ca_b, lg_b in [
        ("M2d_Pow_Add_std", sf_m2d_325, 0.008, 1e-3, 0.25, 1.0),
        ("PP_std",          sf_pp_325,  0.008, 1e-3, 0.25, 1.0),
        ("PP_extreme",      sf_pp_325,  0.002, 1e-2, 0.00, 0.0),
        ("M3_std",          sf_m3_325,  0.008, 1e-3, 0.25, 1.0),
    ]:
        eh_b, sh_b, emx_b, eqr_b, _ = simulate_tensile_bar(sfn_b, Nz=161, de=1e-4, e_max=0.05, delta0=d0_b, m_rate=mr_b, ell_g=lg_b, c_aif=ca_b)
        epk_b, spk_b, sl05_b, sl10_b, _, sl20_b = bar_peak_and_slopes(eh_b, sh_b)
        em_at_2 = float(np.interp(epk_b + 0.020, eh_b, emx_b))
        bar_loc_comp[b_lbl] = dict(
            UE_pct=epk_b * 100.0, UTS_MPa=spk_b, sl10=sl10_b, sl20=sl20_b,
            eps_max_local_at_plus2pct=em_at_2 * 100.0, max_eq_res=eqr_b,
        )
        print(f"  1D localization ({b_lbl:15s}): UE={epk_b*100:.2f}%, sl@1%={sl10_b:+.2f}, sl@2%={sl20_b:+.2f}, peak local strain@+2%={em_at_2*100:.1f}% (eq={eqr_b:.1e})")

    conv_bar = []
    for Nz, de in [(41, 4e-4), (81, 2e-4), (161, 1e-4), (321, 5e-5), (641, 2.5e-5)]:
        eh, sh, _, eqr, lr = simulate_tensile_bar(sf_m3_325, Nz=Nz, de=de, e_max=0.05, delta0=1e-3, m_rate=0.008, ell_g=1.0, c_aif=0.25)
        epk, spk, sl05, sl10, _, sl20 = bar_peak_and_slopes(eh, sh)
        conv_bar.append(dict(Nz=Nz, de=de, UE_pct=epk * 100.0, UTS_MPa=spk,
                             sl05=sl05, sl10=sl10, sl20=sl20, max_eq_res=eqr, max_L_res=lr))
        print(f"  Nz={Nz:3d}, de={de:.1e}: UE={epk*100:.4f}%, UTS={spk:.3f} MPa, sl@0.5%={sl05:+.4f}, sl@1.0%={sl10:+.4f}, sl@2.0%={sl20:+.4f} | max_eq={eqr:.2e}, max_L={lr:.2e}")

    # Rate-sensitivity, imperfection, and Aifantis gradient sensitivity of 1D bar
    print("\n[10] 1D Exact-Equilibrium Bar Sensitivity (m_rate, delta0, c_aif, ell_g):")
    bar_sens = []
    for m_r, d0, ca, lg in [(0.005, 1e-3, 0.25, 1.0), (0.008, 1e-3, 0.25, 1.0), (0.012, 1e-3, 0.25, 1.0),
                            (0.008, 2e-4, 0.25, 1.0), (0.008, 3e-3, 0.25, 1.0),
                            (0.008, 1e-3, 0.00, 0.0), (0.008, 1e-3, 0.10, 1.0), (0.008, 1e-3, 0.50, 1.0)]:
        eh, sh, _, eqr, _ = simulate_tensile_bar(sf_m3_325, Nz=161, de=1e-4, e_max=0.05, delta0=d0, m_rate=m_r, ell_g=lg, c_aif=ca)
        epk, spk, sl05, sl10, _, sl20 = bar_peak_and_slopes(eh, sh)
        bar_sens.append(dict(m_rate=m_r, delta0=d0, c_aif=ca, ell_g_mm=lg, UE_pct=epk * 100.0, UTS_MPa=spk,
                             sl05=sl05, sl10=sl10, sl20=sl20, max_eq_res=eqr))
        print(f"  m={m_r:.3f}, d0={d0:.0e}, c_aif={ca:.2f}, ell_g={lg:.2f} mm: UE={epk*100:.3f}%, UTS={spk:.2f} MPa, sl@0.5%={sl05:+.2f}, sl@1.0%={sl10:+.2f}, sl@2.0%={sl20:+.2f}, eq={eqr:.1e}")

    # Save structured JSON summary of all key results
    summary_json = {
        "n_total": int(len(df_eval)), "n_lowT": int(len(lowT)), "n_highT": int(len(hiT)),
        "m1_falsification": {
            "n_pis_up_lowT": n_pis_up_lowT, "n_lowT": int(len(lowT)),
            "n_pis_up_bhatt": n_pis_up_bhatt, "n_bhatt": int(len(bhatt)),
            "n_false_zero_m1_lowT": n_false_zero_m1,
            "n_false_zero_m1b_lowT": n_false_zero_m1b,
            "bhatt_pue_retention": bhatt_pue,
        },
        "bridgman_calibration": {
            "unirr_voce4_shifted": cal["p0"], "unirr_rmse_MPa": cal["s0_rmse"],
            "eu0": cal["eu0"], "spis0_MPa": cal["spis0"],
            "rmse_M1_MPa": cal["rmse_m1"], "rmse_M2a_MPa": cal["rmse_m2a"], "rmse_M2b_MPa": cal["rmse_m2b"],
            "M1b": {k: v for k, v in cal["m1b_fit"].items() if k != "pred"},
            "M1c": {k: v for k, v in cal["m1c_fit"].items() if k != "pred"},
            "M2c_Add": {k: v for k, v in cal["m2c_add_fit"].items() if k != "pred"},
            "M2c_RSS": {k: v for k, v in cal["m2c_rss_fit"].items() if k != "pred"},
            "erlang2": {k: v for k, v in er_fit.items() if k != "pred"},
            "theta_dip_info": cal["theta_dip_info"],
            "chi_yuan_7nm": cal["chi_yuan"], "eps_half_pct": cal["eps_half_pct"],
            "theta_windows": cal["theta_windows"],
        },
        "metrics_summary": metrics_summary,
        "no_softening_baseline_comparison": baseline_rows,
        "pareto_m1b_alpha_c": pareto_m1b,
        "pareto_m1c_f_res": pareto_m1c,
        "chakin_fig7_sensitivity": met_fig7,
        "lodo_cv_m3": lodo_rows,
        "lodo_cv_no_softening": lodo_nosoft,
        "lovo_cv_m3": {"e0_mean": float(df_lovo["e0_cv"].mean()), "e0_std": float(df_lovo["e0_cv"].std()),
                       "fcl_mean": float(df_lovo["fcl_cv"].mean()), "fcl_std": float(df_lovo["fcl_cv"].std()), **met_lovo},
        "sensitivity": sens_rows,
        "stage4_sensitivity": th4_rows,
        "m2c_add_anchored01_sensitivity": met_2ca_anc,
        "m2c_add_closed_form_max_err": max_cf_err,
        "rss_exponent_p_sensitivity": p_rows,
        "elastic_considere_max_shift": {"max_dUE_pct": max_d_ue_el, "max_dPIS_MPa": max_d_pis_el},
        "prenecking_equivalence": prenecking_equiv,
        "paired_bootstrap_lowT": bootstrap_ci,
        "swift_baseline_sensitivity": swift_summary,
        "nested_continuum_path": nested_path,
        "ttest_stratified_lowT": ttest_strata,
        "replicate_noise_floor": rep_noise,
        "compression_discriminator_m3": comp_drops,
        "autonomous_recovery_m2d": autonomous_m2d,
        "fig21a_cutoff_audit": cutoff_audit,
        "fig21a_shift_audit": shift_audit,
        "fig21a_pcov_propagation": pcov_propagation,
        "chakin_3pt_vs_full_voce_audit": voce_3pt_audit,
        "chakin_irr_prenecking_curve_audit": chakin_irr_prenecking,
        "model_free_curvature_audit": model_free_curvature,
        "hart_viscoplastic_sensitivity": hart_sens,
        "considere_convergence": conv_cons,
        "bar_cases": bar_summary_json,
        "bar_m2d_and_localization": bar_loc_comp,
        "bar_pp_extreme_bound": pp_extreme,
        "bar_pp_extreme_convergence": pp_extreme_conv,
        "bar_convergence": conv_bar,
        "bar_sensitivity": bar_sens,
    }
    with open(os.path.join(OUT_DIR, "summary_metrics.json"), "w") as f:
        json.dump(summary_json, f, indent=2)

    # ==========================================================================
    # GENERATE 4 PUBLICATION-GRADE DIAGNOSTIC FIGURES
    # ==========================================================================
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})

    # --- Figure 1: Bridgman Fig 21(a) fit (softening & no-softening), theta(eps), & M1 falsification ---
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4), dpi=180)
    ax = axes[0]
    ax.plot(cal["e0v"], cal["s0v"], "k-", lw=1.6, label="0 dpa (Terentyev Fig. 21a)")
    ax.plot(cal["e2v"], cal["s2v"], "r-", lw=1.9, label="2.1 dpa @ 300°C (obs)")
    ax.plot(cal["e2v"], cal["s2_m2a"], "--", color="#999999", lw=1.2, label=f"M2a Add (RMSE={cal['rmse_m2a']:.0f} MPa)")
    ax.plot(cal["e2v"], cal["s2_m2b"], "-.", color="#1f77b4", lw=1.3, label=f"M2b RSS (RMSE={cal['rmse_m2b']:.0f} MPa)")
    ax.plot(cal["e2v"], cal["m1b_fit"]["pred"], ":", color="#9467bd", lw=1.9, label=f"M1b Shift+c (RMSE={cal['m1b_fit']['rmse']:.1f} MPa)")
    ax.plot(cal["e2v"], cal["m2c_add_fit"]["pred"], "-", color="#ff7f0e", lw=1.4, alpha=0.9, label=f"M2c-Add KM rec. (RMSE={cal['m2c_add_fit']['rmse']:.1f} MPa)")
    ax.plot(cal["e2v"], er_fit["pred"], "--", color="#2ca02c", lw=2.0, label=f"M3 Erlang-2 (RMSE={er_fit['rmse']:.1f} MPa)")
    ax.set_xlabel("Bridgman True Strain $\\varepsilon_{\\mathrm{eq}}$")
    ax.set_ylabel("Bridgman True Stress $\\sigma_{\\mathrm{eq}}$ (MPa)")
    ax.set_title("(a) Stereo-DIC True Flow Curve (Batch 3, 20°C)")
    ax.legend(fontsize=6.9, loc="lower right")
    ax.set_xlim(0, 0.80); ax.set_ylim(500, 1100)

    ax = axes[1]
    w_x = [0.035, 0.085, 0.16, 0.275, 0.425]
    ax.plot(w_x, [w["obs"] for w in cal["theta_windows"]], "ro-", lw=2.0, ms=6, label="2.1 dpa Observed (windowed)")
    ax.plot(w_x, [w["M2b"] for w in cal["theta_windows"]], "^-.", color="#1f77b4", lw=1.3, label="M2b Homog. RSS")
    ax.plot(cal["es_fine"], cal["th_m1b_fine"], ":", color="#9467bd", lw=1.8, label="M1b Shift+c (monotonic)")
    ax.plot(cal["es_fine"], cal["th_m2ca_fine"], "-", color="#ff7f0e", lw=1.5, label="M2c-Add KM rec. (monotonic)")
    ax.plot(cal["es_fine"], cal["th_m3_fine"], "-", color="#2ca02c", lw=1.9, label="M3 Erlang-2 (dip 338$\\to$370 MPa)")
    ax.plot(w_x, [w["M3_avrami20"] for w in cal["theta_windows"]], "v--", color="#8c564b", lw=1.2, label="M3 Avrami p=2 (windowed)")
    ax.set_xlabel("True Strain $\\varepsilon$")
    ax.set_ylabel("Tangent Work-Hardening Rate $\\theta = d\\sigma/d\\varepsilon$ (MPa)")
    ax.set_title("(b) Post-Necking $\\theta(\\varepsilon)$: Monotonic vs Non-Monotonic")
    ax.legend(fontsize=6.9, loc="upper right")
    ax.set_xlim(0.0, 0.46); ax.set_ylim(0, 1800)

    ax = axes[2]
    b_rt = bhatt[bhatt["Ttest"] == 25]
    b_300 = bhatt[bhatt["Ttest"] == 300]
    ax.scatter(b_rt["sy1"] - b_rt["PIS0"], b_rt["dPIS_obs"], c="#d62728", s=45, label="Bhattacharya RT (n=10)")
    ax.scatter(b_300["sy1"] - b_300["PIS0"], b_300["dPIS_obs"], c="#1f77b4", marker="s", s=45, label="Bhattacharya 300°C (n=10)")
    xs_line = np.linspace(-100, 190, 200)
    ax.plot(xs_line, np.maximum(0.0, xs_line), "k--", lw=1.5, label="Strict M1 ($\\max(0, \\sigma_{y,\\mathrm{irr}}-\\sigma_{\\mathrm{PIS},0})$)")
    ax.axvline(0, color="gray", ls=":", lw=1.0)
    ax.set_xlabel("$\\sigma_{y,\\mathrm{irr}} - \\sigma_{\\mathrm{PIS},0}$ (MPa)")
    ax.set_ylabel("$\\Delta\\sigma_{\\mathrm{PIS}} = \\sigma_{\\mathrm{PIS,irr}} - \\sigma_{\\mathrm{PIS},0}$ (MPa)")
    ax.set_title("(c) 20/20 Falsification of Strict Constant-$\\sigma_{\\mathrm{PIS}}$")
    ax.legend(fontsize=7.3, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_bridgman_and_falsification.png"))
    plt.close(fig)

    # --- Figure 2: Parity plots across ALL 43 bulk conditions (M1, M1b, M2b, M2c-Add, M3) ---
    fig, axes = plt.subplots(2, 5, figsize=(17.2, 7.0), dpi=180)
    colors_ds = {"Bhattacharya2021": "#1f77b4", "Terentyev2026_B4": "#ff7f0e", "Chakin2025": "#d62728"}
    markers_ds = {"Bhattacharya2021": "o", "Terentyev2026_B4": "^", "Chakin2025": "s"}
    titles_m = [
        ("M1",   "M1: Strict Shift\n(no softening)"),
        ("M1b",  "M1b: Shift + 0.26$\\Delta\\sigma_y$\n(no softening)"),
        ("M2b",  "M2b: Homog. RSS\n(unmod. $\\theta_0$, no soft.)"),
        ("M2cA", "M2c-Add: KM Enh. Rec.\n(no softening)"),
        ("M3",   "M3: RSS + Yuan–Erlang\n(loop clearance)"),
    ]
    for j, (mkey, mtitle) in enumerate(titles_m):
        ax1, ax2 = axes[0, j], axes[1, j]
        for ds in ["Bhattacharya2021", "Terentyev2026_B4", "Chakin2025"]:
            s_low = df_eval[(df_eval["dataset"] == ds) & (df_eval["Tirr"] <= 350)]
            s_hi = df_eval[(df_eval["dataset"] == ds) & (df_eval["Tirr"] >= 450)]
            ax1.scatter(s_low["uep1"], s_low[f"{mkey}_UE"], c=colors_ds[ds], marker=markers_ds[ds], s=30, alpha=0.88,
                        label=f"{ds} ($\\leq 350^\\circ$C)" if j == 0 else None)
            if len(s_hi):
                ax1.scatter(s_hi["uep1"], s_hi[f"{mkey}_UE"], facecolors="none", edgecolors=colors_ds[ds],
                            marker=markers_ds[ds], s=36, lw=1.2, label=f"{ds} ($\\geq 450^\\circ$C)" if j == 0 else None)
            ax2.scatter(s_low["PIS_obs"], s_low[f"{mkey}_PIS"], c=colors_ds[ds], marker=markers_ds[ds], s=30, alpha=0.88)
            if len(s_hi):
                ax2.scatter(s_hi["PIS_obs"], s_hi[f"{mkey}_PIS"], facecolors="none", edgecolors=colors_ds[ds],
                            marker=markers_ds[ds], s=36, lw=1.2)
        ax1.plot([0, 10], [0, 10], "k--", lw=1.1)
        ax1.set_xlim(-0.3, 8.0); ax1.set_ylim(-0.3, 11.0)
        met_lt = metrics_summary["Low-T hardened (Tirr<=350C)"][mkey]
        ax1.set_title(f"{mtitle}\nLow-T RMSE={met_lt['UE_RMSE']:.2f}%, z={met_lt['n_false_zero']}/33", fontsize=8.8)
        ax1.set_xlabel("Measured $\\mathrm{UE}_p$ (%)")
        if j == 0:
            ax1.set_ylabel("Predicted $\\mathrm{UE}_p$ (%)")
            ax1.legend(fontsize=6.2, loc="upper left")
        ax2.plot([350, 1500], [350, 1500], "k--", lw=1.1)
        ax2.set_xlim(350, 1500); ax2.set_ylim(350, 1500)
        ax2.set_title(f"Low-T $\\sigma_{{\\mathrm{{PIS}}}}$ RMSE={met_lt['PIS_RMSE']:.1f} MPa\n(bias={met_lt['PIS_bias']:+.1f} MPa)", fontsize=8.8)
        ax2.set_xlabel("Measured $\\sigma_{\\mathrm{PIS}}$ (MPa)")
        if j == 0:
            ax2.set_ylabel("Predicted $\\sigma_{\\mathrm{PIS}}$ (MPa)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_bulk_predictions_43cond.png"))
    plt.close(fig)

    # --- Figure 3: No-Softening Identifiability & Baseline-Dependence Comparison ---
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.9), dpi=180)
    ax = axes[0]
    ax.plot([r["UE_RMSE"] for r in pareto_m1b], [r["PIS_RMSE"] for r in pareto_m1b],
            "--", color="#9467bd", lw=1.6, alpha=0.85, label="M1b family ($\\alpha_c \\in [0,1]$, M1$\\to$M2a)")
    ax.plot([r["UE_RMSE"] for r in pareto_m1c], [r["PIS_RMSE"] for r in pareto_m1c],
            "-.", color="#1f77b4", lw=1.6, alpha=0.85, label="M1c family ($f_{\\mathrm{res}} \\in [0,1]$, M1$\\to$M2b)")
    ax.plot([r["UE_RMSE"] for r in nested_path], [r["PIS_RMSE"] for r in nested_path],
            "k-", lw=1.8, alpha=0.85, zorder=5, label="Nested M2c-RSS$\\to$M3 ($f_{\\mathrm{cl}} \\in [0, 0.57]$)")
    pts_cfg = [
        ("M1",   "o", "#555555", (7, 3),     "M1 (strict shift)"),
        ("M1b",  "D", "#9467bd", (9, 2),     "M1b (c=0.26$\\Delta\\sigma_y$)"),
        ("M1c",  "v", "#17becf", (-76, -4),  "M1c (shift+RSS)"),
        ("M2a",  "s", "#8c564b", (-105, -14),"M2a (Add, unmod. $\\theta_0$)"),
        ("M2b",  "^", "#1f77b4", (-62, -16), "M2b (RSS, unmod. $\\theta_0$)"),
        ("M2cR", "P", "#d62728", (8, -12),   "M2c-RSS (KM rec., no soft.)"),
        ("M2cA", "X", "#ff7f0e", (8, 7),     "M2c-Add (KM rec., no soft.)"),
        ("M3",   "*", "#2ca02c", (10, -2),   "M3 (RSS + Yuan–Erlang)"),
    ]
    for mk, mkr, col, offs, lbl_p in pts_cfg:
        mm = metrics_summary["Low-T hardened (Tirr<=350C)"][mk]
        sz = 150 if mk == "M3" else (90 if mk in ("M2cA", "M2cR") else 65)
        ax.scatter(mm["UE_RMSE"], mm["PIS_RMSE"], marker=mkr, s=sz, color=col, edgecolor="k", lw=0.7, zorder=6)
        ax.annotate(lbl_p, (mm["UE_RMSE"], mm["PIS_RMSE"]), xytext=offs, textcoords="offset points",
                    fontsize=7.6, fontweight="bold" if mk in ("M3", "M2cA", "M2cR", "M1b") else "normal", color=col,
                    bbox=dict(facecolor="white", alpha=0.80, edgecolor="none", pad=0.8), zorder=7)
    ax.set_xlabel("Low-$T$ $\\mathrm{UE}_p$ RMSE (%) [Zero-Fit Transfer from Fig. 21a]")
    ax.set_ylabel("Low-$T$ $\\sigma_{\\mathrm{PIS}}$ RMSE (MPa)")
    ax.set_title("(a) Softening (M3) vs No-Softening Models (33 Low-$T$)")
    ax.set_xlim(0.2, 4.1); ax.set_ylim(12, 82)
    ax.legend(fontsize=7.3, loc="lower right")

    ax = axes[1]
    order_b = ["M2a", "M2b", "M2cR", "M3", "M2cA", "M1b", "M1c", "M1"]
    labels_b = ["M2a\n(Add)", "M2b\n(RSS)", "M2c-RSS\n(no soft.)", "M3\n(softening)", "M2c-Add\n(no soft.)", "M1b\n(shift+c)", "M1c\n(shift+RSS)", "M1\n(shift)"]
    vals_b = [metrics_summary["Low-T hardened (Tirr<=350C)"][k]["mean_UE"] for k in order_b]
    cols_b = ["#8c564b", "#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd", "#17becf", "#555555"]
    xb = np.arange(len(order_b))
    bars = ax.bar(xb, vals_b, color=cols_b, alpha=0.86, edgecolor="k", lw=0.6)
    ax.axhline(ue_obs_mean, color="k", ls="-", lw=1.8, label=f"Observed mean $\\mathrm{{UE}}_p$ = {ue_obs_mean:.2f}%")
    ax.axhline(ue0_mean, color="gray", ls="--", lw=1.3, label=f"Unirradiated mean $\\mathrm{{UE}}_{{p,0}}$ = {ue0_mean:.2f}%")
    for bar, v in zip(bars, vals_b):
        if 1.10 < v < ue_obs_mean - 0.10:
            ax.text(bar.get_x() + bar.get_width() / 2.0, v - 0.08, f"{v:.2f}%", ha="center", va="top", fontsize=7.6, color="k")
        else:
            ax.text(bar.get_x() + bar.get_width() / 2.0, max(v, ue_obs_mean if abs(v - ue_obs_mean) < 0.12 else v) + 0.12,
                    f"{v:.2f}%", ha="center", va="bottom", fontsize=7.6)
    ax.set_xticks(xb); ax.set_xticklabels(labels_b, fontsize=7.6)
    ax.set_ylabel("Predicted Mean $\\mathrm{UE}_p$ on 33 Low-$T$ Conditions (%)")
    ax.set_ylim(0, 5.7)
    ax.set_title("(b) Baseline-Dependence of Mean $\\mathrm{UE}_p$ Loss Without Softening")
    ax.legend(fontsize=7.6, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_no_softening_identifiability.png"))
    plt.close(fig)

    # --- Figure 4: Exact-Equilibrium 1D Axisymmetric Necking Bar vs Chakin 2025 Vector Curves ---
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.7), dpi=180)
    for ax, lbl in zip(axes, ["980/780 25C (20.8 dpa)", "980/780 325C (20.8 dpa)"]):
        rc = bar_results[lbl]
        dfu = pd.read_csv(os.path.join(DATA_DIR, rc["exp_irr"]["fn_u"]))
        dfi = pd.read_csv(os.path.join(DATA_DIR, rc["exp_irr"]["fn_i"]))
        for dfx, col, lab in [(dfu, "k", "Exp. Unirradiated (Chakin 2025)"), (dfi, "#d62728", "Exp. 20.8 dpa @ 330°C (Chakin 2025)")]:
            ee, ss = dfx["eng_strain_pct"].values, dfx["eng_stress_MPa"].values
            im = int(np.argmax(ss))
            m_el = (ss[:im + 1] > 0.2 * ss[im]) & (ss[:im + 1] < 0.65 * ss[im])
            E_a, b_a = np.polyfit(ee[:im + 1][m_el], ss[:im + 1][m_el], 1)
            ep_p = ee - (ss - b_a) / E_a
            m = ep_p >= 0.15
            ax.plot(ep_p[m], ss[m], color=col, lw=2.0, label=lab)
        ax.plot(rc["unirr"]["e"] * 100, rc["unirr"]["s"], "k--", lw=1.3, label="1D Bar: Unirradiated")
        ax.plot(rc["M2b"]["e"] * 100, rc["M2b"]["s"], "-.", color="#1f77b4", lw=1.5, label="1D Bar: M2b (unmod. $\\theta_0$)")
        ax.plot(rc["M2cA"]["e"] * 100, rc["M2cA"]["s"], "-", color="#ff7f0e", lw=1.6, label="1D Bar: M2c-Add (KM rec., no soft.)")
        ax.plot(rc["PP"]["e"] * 100, rc["PP"]["s"], ":", color="#9467bd", lw=1.8, label="1D Bar: Perfect Plasticity ($\\theta\\equiv 0$)")
        ax.plot(rc["M3"]["e"] * 100, rc["M3"]["s"], "--", color="#2ca02c", lw=2.1, label="1D Bar: M3 (Zero-Fit Softening)")
        ax.set_xlim(0, 10.5); ax.set_ylim(300, 1460 if " 25C" in lbl else 1230)
        ax.set_xlabel("Macroscopic Plastic Engineering Strain $e_p$ (%)")
        ax.set_ylabel("Engineering Stress $s$ (MPa)")
        ax.set_title(f"1D Axisymmetric Bar ($L_0/D_0=5$): {lbl}")
        ax.legend(fontsize=6.6, loc="upper right", ncol=2, framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_chakin_1d_necking_bar.png"))
    plt.close(fig)

    print("\nALL ANALYSES, CONVERGENCE CHECKS & 4 FIGURES COMPLETE!")


if __name__ == "__main__":
    main()

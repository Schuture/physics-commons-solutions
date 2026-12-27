#!/usr/bin/env python3
"""
Master Z_2-symmetric xSM pipeline for PC-002799:
  1. Gauge-independent 3D EFT (LO, NLO, NNLO) thermodynamics F_pm(T), T_c,
     alpha_theta, alpha_bartheta, alpha_L, Psi, c_s^2, and explicit
     xi in {0, 1, 5, 20} Nielsen-identity verification.
  2. 2-field O(3) LO bounce + exact coupled 2x2 Gel'fand-Yaglom scalar
     determinant + Goldstone (xi=0) + transverse gauge (W+,W-,Z) determinant
     + dynamical prefactor A_dyn = kappa_0/(2 pi) (NO double counting!).
     Also compares naive local NLO insertion B1_loc(xi) across xi in {0,1,5,20}.
  3. Perturbative truncation uncertainties:
       - 4D matching scale mu_4D in [pi T, 4 pi T]
       - 3D RG scale mu_3D in [0.5 g_3^2, 2 g_3^2] (plus mu_3D = T)
       - EFT validity diagnostics: m_W/(pi T), m_t/(pi T), m_s/(pi T), delta_EFT
  4. Conventional 4D Arnold-Espinosa daisy 1-loop comparison across
     xi in {0, 1, 5, 20} and mu_4D in [pi T, 4 pi T] (with 1-loop RG running).
  5. Coupled Friedmann + JMAK ODE solver yielding T_n, T_p, T_f, w_min,
     beta_{1,n}, beta_{1,p}, beta_2, beta_eff, beta_nu, width_rel_err, and
     pinpointing where single-timescale beta fails (>20% discrepancy).
  6. Convergence tables for GY (l_max, n_r, r_max) and ODE (rtol 1e-6 -> 1e-10).

Resource cap: single-threaded (OMP_NUM_THREADS=1).
Outputs compact CSV & JSON files under submission/PC-002799/data/.
"""
import argparse
import csv
import json
import math
import os
import time
import numpy as np
from scipy import integrate, interpolate, optimize

from xsm_3deft import (
    G_STAR_XSM, M_Z, sm_xsm_msbar_at_MZ, run_params_4d, match_3d_eft, V3d_pieces, dV1_dv_exact
)
from xsm_4d_daisy import V4d_daisy
from bounce_and_det import (
    find_2field_bounce, compute_fluct_det_2field, compute_transverse_gauge_det_3d, _gy_ratio_1d
)
from friedmann_jmak import solve_friedmann_jmak, M_PL, EIGHT_PI_G_OVER_3

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def f_rad_xsm(T):
    return -(math.pi ** 2 / 90.0) * G_STAR_XSM * (T ** 4)


def _dV1_ds_fd(v, x, prm, xi=0.0):
    """Finite-difference dV1/ds at (0, x) where all gauge masses vanish (exact!)."""
    eps = max(1e-5 * abs(x), 1e-6 * math.sqrt(prm["T"]))
    _, vp, _ = V3d_pieces(v, x + eps, prm, xi=xi)
    _, vm, _ = V3d_pieces(v, x - eps, prm, xi=xi)
    return (vp - vm) / (2.0 * eps)


def F_3d_phase(phase, T, pMZ, order="NNLO", xi=0.0, mu4d_factor=1.0, mu3d_factor=1.0, mu3d_g2_mult=None):
    """Gauge-independent 3D EFT free energy density F_pm(T) in GeV^4."""
    if mu3d_g2_mult is not None:
        # First get g2_soft at default mu3d_factor=1.0 to set mu3d = mu3d_g2_mult * g3^2
        p_tmp = match_3d_eft(pMZ, T, mu4d_factor=mu4d_factor, mu3d_factor=1.0)
        f3 = max(0.05, mu3d_g2_mult * p_tmp["g2_soft"] / T)
        prm = match_3d_eft(pMZ, T, mu4d_factor=mu4d_factor, mu3d_factor=f3)
    else:
        prm = match_3d_eft(pMZ, T, mu4d_factor=mu4d_factor, mu3d_factor=mu3d_factor)

    fr = f_rad_xsm(T)
    if phase == "+":
        if prm["mS2_bar"] >= 0.0 or prm["b4_bar"] <= 0.0:
            return None
        x0 = math.sqrt(-prm["mS2_bar"] / prm["b4_bar"])
        V0, V1, V2 = V3d_pieces(0.0, x0, prm, xi=xi)
        if order == "LO":
            return fr + T * V0
        if order == "NLO":
            return fr + T * (V0 + V1)
        Hss = 2.0 * prm["b4_bar"] * x0 * x0
        dV1s = _dV1_ds_fd(0.0, x0, prm, xi=xi)
        return fr + T * (V0 + V1 + V2 - 0.5 * dV1s * dV1s / Hss)
    else:
        if prm["mphi2_bar"] >= 0.0 or prm["lam_bar"] <= 0.0:
            return None
        v0 = math.sqrt(-prm["mphi2_bar"] / prm["lam_bar"])
        V0, V1, V2 = V3d_pieces(v0, 0.0, prm, xi=xi)
        if order == "LO":
            return fr + T * V0
        if order == "NLO":
            return fr + T * (V0 + V1)
        Hhh = 2.0 * prm["lam_bar"] * v0 * v0
        dV1h = dV1_dv_exact(v0, 0.0, prm, xi=xi)
        return fr + T * (V0 + V1 + V2 - 0.5 * dV1h * dV1h / Hhh)


def find_Tc_Tsp_3d(pMZ, order="NNLO", xi=0.0, mu4d_factor=1.0, mu3d_factor=1.0, mu3d_g2_mult=None, T_lo=25.0, T_hi=180.0):
    def dF(T):
        fp = F_3d_phase("+", T, pMZ, order, xi, mu4d_factor, mu3d_factor, mu3d_g2_mult)
        fm = F_3d_phase("-", T, pMZ, order, xi, mu4d_factor, mu3d_factor, mu3d_g2_mult)
        if fp is None or fm is None:
            return np.nan
        return fm - fp

    Ts = np.linspace(T_lo, T_hi, 156)
    vals = [dF(float(t)) for t in Ts]
    Tc = None
    for i in range(len(Ts) - 1):
        if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] <= 0.0 and vals[i + 1] >= 0.0:
            Tc = float(optimize.brentq(dF, Ts[i], Ts[i + 1], xtol=1e-6))
            break

    # EW spinodal T_sp where mphi2_bar + 0.5 a2_bar x0^2 = 0 (origin of EW direction in singlet phase)
    def mEW2_in_S(T):
        pr = match_3d_eft(pMZ, T, mu4d_factor=mu4d_factor, mu3d_factor=mu3d_factor)
        if pr["mS2_bar"] >= 0.0:
            return np.nan
        x02 = -pr["mS2_bar"] / pr["b4_bar"]
        return pr["mphi2_bar"] + 0.5 * pr["a2_bar"] * x02

    Tsp = None
    Ts2 = np.linspace(20.0, Tc if Tc else 160.0, 120)
    v2 = [mEW2_in_S(float(t)) for t in Ts2]
    for i in range(len(Ts2) - 1):
        if np.isfinite(v2[i]) and np.isfinite(v2[i + 1]) and v2[i] <= 0.0 and v2[i + 1] >= 0.0:
            Tsp = float(optimize.brentq(mEW2_in_S, Ts2[i], Ts2[i + 1], xtol=1e-5))
            break
    return Tc, Tsp


def eos_thermo(Fp_fn, Fm_fn, T):
    """Return dict with p, e, w, s, cs2 for +/- and alpha_theta, alpha_bartheta, alpha_L, Psi."""
    h = 2e-4 * T
    def _d(fn):
        pts = [fn(T + k * h) for k in (-2, -1, 0, 1, 2)]
        if any(x is None for x in pts):
            return None
        fm2, fm1, f0, fp1, fp2 = pts
        df = (-fp2 + 8 * fp1 - 8 * fm1 + fm2) / (12 * h)
        d2f = (-fp2 + 16 * fp1 - 30 * f0 + 16 * fm1 - fm2) / (12 * h * h)
        p = -f0
        s = -df
        w = T * s
        e = f0 - T * df
        cs2 = df / (T * d2f) if abs(d2f) > 1e-30 else 1.0 / 3.0
        return p, e, w, s, cs2

    tp = _d(Fp_fn)
    tm = _d(Fm_fn)
    if tp is None or tm is None:
        return None
    pp, ep, wp, sp, csp2 = tp
    pm, em, wm, sm, csm2 = tm
    e_rad = (math.pi ** 2 / 30.0) * G_STAR_XSM * (T ** 4)
    alpha_theta = ((ep - 3.0 * pp) - (em - 3.0 * pm)) / (3.0 * wp)
    alpha_bartheta = ((ep - em) - (pp - pm) / max(csm2, 1e-4)) / (3.0 * wp)
    alpha_L = T * (sp - sm) / (4.0 * e_rad)
    return {
        "p_p": pp, "e_p": ep, "w_p": wp, "s_p": sp, "cs2_p": csp2,
        "p_m": pm, "e_m": em, "w_m": wm, "s_m": sm, "cs2_m": csm2,
        "alpha_theta": alpha_theta, "alpha_bartheta": alpha_bartheta, "alpha_L": alpha_L,
        "Psi": wm / wp,
    }


def compute_goldstone_det_3d(r_in, h_in, s_in, prm, l_max=60, n_r=400, r_max=None):
    """3 real Goldstone fluctuation determinant in Landau gauge (xi = 0) around 2-field LO bounce."""
    if r_max is None:
        r_max = float(r_in[-1])
    r0 = max(1e-3 * r_max, float(r_in[0]) if r_in[0] > 0 else 1e-3 * r_max)
    r_split = min(0.05 * r_max, 50.0 * r0)
    if r_split > r0 * 1.1:
        r_grid = np.unique(np.concatenate([np.geomspace(r0, r_split, 40), np.linspace(r_split, r_max, n_r)]))
    else:
        r_grid = np.linspace(r0, r_max, n_r)
    h_g = np.interp(r_grid, r_in, h_in)
    s_g = np.interp(r_grid, r_in, s_in)
    mG2_g = prm["mphi2_bar"] + prm["lam_bar"] * h_g ** 2 + 0.5 * prm["a2_bar"] * s_g ** 2
    mG2_inf = float(prm["mphi2_bar"] + 0.5 * prm["a2_bar"] * (s_in[-1] ** 2))
    if mG2_inf <= 0.0:
        return 0.0, False
    dm2 = mG2_g - mG2_inf
    r_wkb = np.linspace(0.0, r_max, max(n_r, 800))
    hw = np.interp(r_wkb, r_in, h_in)
    sw = np.interp(r_wkb, r_in, s_in)
    dm2_w = prm["mphi2_bar"] + prm["lam_bar"] * hw ** 2 + 0.5 * prm["a2_bar"] * sw ** 2 - mG2_inf
    M1 = float(integrate.simpson(r_wkb * dm2_w, x=r_wkb))
    M3 = float(integrate.simpson((r_wkb ** 3) * dm2_w * (dm2_w + 2.0 * mG2_inf), x=r_wkb))
    s_tot = 0.0
    for l in range(0, l_max + 1):
        nu = l + 0.5
        lr = _gy_ratio_1d(r_grid, dm2, mG2_inf, l)
        s_tot += (2 * l + 1) * (lr - M1 / (2.0 * nu) + M3 / (8.0 * nu ** 3))
    s_tot -= (math.pi ** 2 / 8.0) * M3
    return 3.0 * s_tot, True


def compute_bounce_and_rate_3d(pMZ, T, l_max=60, n_r=400, r_max_mult=1.0, compute_B1_xis=()):
    """Compute exact 2-field LO bounce, B0, coupled 2x2 GY scalar det, Goldstone det,
    transverse gauge det, A_dyn, and optional naive local B1_loc(xi) comparison."""
    prm = match_3d_eft(pMZ, T)
    if prm["mphi2_bar"] >= 0.0 or prm["mS2_bar"] >= 0.0:
        return None
    v0 = math.sqrt(-prm["mphi2_bar"] / prm["lam_bar"])
    x0 = math.sqrt(-prm["mS2_bar"] / prm["b4_bar"])
    mh2, mS2, lam, a2, b4 = prm["mphi2_bar"], prm["mS2_bar"], prm["lam_bar"], prm["a2_bar"], prm["b4_bar"]

    def V0_fn(h, s):
        return 0.5 * mh2 * h * h + 0.5 * mS2 * s * s + 0.25 * lam * h ** 4 + 0.25 * b4 * s ** 4 + 0.25 * a2 * h * h * s * s
    if V0_fn(v0, 0.0) >= V0_fn(0.0, x0):
        return None
    def dV0_fn(h, s):
        return (mh2 * h + lam * h ** 3 + 0.5 * a2 * h * s * s, mS2 * s + b4 * s ** 3 + 0.5 * a2 * h * h * s)

    res = find_2field_bounce(V0_fn, dV0_fn, phi_false=(0.0, x0), phi_true=(v0, 0.0), xtol=1e-5, phitol=1e-5, npoints=400, maxiter=30)
    B0 = float(res.action)
    if not math.isfinite(B0) or B0 <= 0.0:
        return None
    r_in = np.asarray(res.profile1D.R, dtype=float)
    phi_in = np.asarray(res.Phi, dtype=float)
    h_in, s_in = phi_in[:, 0], phi_in[:, 1]
    r_max = float(r_in[-1]) * r_max_mult
    if r_max_mult > 1.0:
        r_ext = np.linspace(float(r_in[-1]) * 1.001, r_max, 80)
        r_in = np.concatenate([r_in, r_ext])
        h_in = np.concatenate([h_in, np.zeros_like(r_ext)])
        s_in = np.concatenate([s_in, np.full_like(r_ext, x0)])

    def M2_fn(h, s):
        return np.array([
            [mh2 + 3.0 * lam * h * h + 0.5 * a2 * s * s, a2 * h * s],
            [a2 * h * s, mS2 + 3.0 * b4 * s * s + 0.5 * a2 * h * h],
        ])
    M2_f = M2_fn(0.0, x0)
    detS = compute_fluct_det_2field(r_in, h_in, s_in, M2_fn, M2_f, B0, l_max=l_max, n_r=n_r, r_max=r_max)
    ln_det_G, g_ok = compute_goldstone_det_3d(r_in, h_in, s_in, prm, l_max=l_max, n_r=n_r, r_max=r_max)
    ln_det_VT = compute_transverse_gauge_det_3d(r_in, h_in, prm["g2_bar"], prm["gp2_bar"], l_max=l_max, n_r=n_r, r_max=r_max)

    # Full 1-loop rate in GeV^4 (NO double counting with B1_loc!):
    #   Gamma = A_dyn * A_stat * (det_G/det_G^F)^{-1/2} * (det_T V / det_T^F V)^{-1/2} * exp(-B0)
    ln_A_dyn = math.log(max(detS["kappa0"], 1e-30) / (2.0 * math.pi))
    ln_A_tot = detS["ln_A_stat"] + ln_A_dyn - 0.5 * ln_det_G - 0.5 * ln_det_VT
    ln_gamma_exact = ln_A_tot - B0
    ln_gamma_lo = 4.0 * math.log(T) + 1.5 * math.log(B0 / (2.0 * math.pi)) - B0

    # Also evaluate optional local NLO insertion B1_loc(xi) = int d^3x [V1(h, s; xi) - V1(0, x0; xi)]
    # to test residual gauge dependence on a tree-level-barrier two-step bounce!
    B1_loc = {}
    if compute_B1_xis:
        for xi in compute_B1_xis:
            _, V1_f, _ = V3d_pieces(0.0, x0, prm, xi=xi)
            vals = np.array([V3d_pieces(float(hh), float(ss), prm, xi=xi)[1] - V1_f for hh, ss in zip(h_in, s_in)])
            B1_loc[str(xi)] = float(4.0 * math.pi * integrate.simpson((r_in ** 2) * vals, x=r_in))

    # EFT validity checks (at broken minimum v0*sqrt(T), x0*sqrt(T))
    v_4d = v0 * math.sqrt(T)
    x_4d = x0 * math.sqrt(T)
    mW_piT = math.sqrt(0.25 * prm["g2_bar"] * v0 * v0) / (math.pi * math.sqrt(T))
    # wait: mW_3D = 0.5 * g3 * v0 has dim GeV; pi T has dim GeV!
    mW_piT = math.sqrt(0.25 * prm["g2_bar"] * v0 * v0) / (math.pi * T)
    mt_piT = (prm["yt_4d"] * v_4d / math.sqrt(2.0)) / (math.pi * T) if "yt_4d" in prm else (0.94 * v_4d / math.sqrt(2.0)) / (math.pi * T)
    ms_piT = math.sqrt(max(0.0, 2.0 * prm["b4_bar"] * x0 * x0)) / (math.pi * T)
    # Dimension-6 HDO indicator delta_EFT ~ max(y_t^6/(4pi)^2 * (v/T)^2, a2^3/(4pi)^2 * (s/T)^2) (2103.07467 Sec 5)
    pT = run_params_4d(pMZ, M_Z, 4.0 * math.pi * math.exp(-0.5772156649) * T)
    d_eft_t = (pT["yt"] ** 2 * v_4d / (2.0 * math.pi * T)) ** 2
    d_eft_s = (pT["a2"] / (4.0 * math.pi)) ** 2 * (x_4d / T) ** 2
    return {
        "T": T, "B0": B0,
        "ln_det_S": detS["ln_det_tot"], "ln_det_G": ln_det_G, "ln_det_VT": ln_det_VT,
        "ln_A_stat_S": detS["ln_A_stat"], "ln_A_dyn": ln_A_dyn, "ln_A_tot": ln_A_tot,
        "ln_gamma_exact": ln_gamma_exact, "ln_gamma_lo": ln_gamma_lo,
        "B_eff": B0 - (ln_A_tot - 4.0 * math.log(T) - 1.5 * math.log(B0 / (2.0 * math.pi))),
        "lam_neg_over_T2": detS["lam_neg"] / (T * T) if detS["lam_neg"] is not None else None,
        "r_max_T": r_max * T, "g_ok": g_ok, "B1_loc": B1_loc,
        "v0_over_T": v_4d / T, "x0_over_T": x_4d / T,
        "mW_over_piT": mW_piT, "mt_over_piT": (pT["yt"] * v_4d / math.sqrt(2.0)) / (math.pi * T),
        "ms_over_piT": ms_piT, "delta_eft_proxy": max(d_eft_t, d_eft_s),
        "partial_sums_S": detS["partial_sums"],
    }


def conv_4d_daisy_point(pMZ, xi=0.0, mu_mode="MZ", mu_factor=1.0):
    """Compute T_c, T_n, alpha_theta(T_n), beta/H(T_n) for conventional 4D daisy 1-loop."""
    def p_at(T):
        if mu_mode == "MZ":
            mu = M_Z * mu_factor
        else:
            mu = mu_factor * T
        return run_params_4d(pMZ, M_Z, mu), mu

    def find_mins(T):
        p, mu = p_at(T)
        # EW min along s=0
        gh = np.linspace(5.0, 320.0, 100)
        vh = np.array([V4d_daisy(float(h), 0.0, T, p, xi=xi, mu=mu, include_rad=True) for h in gh])
        ih = int(np.argmin(vh))
        rh = optimize.minimize_scalar(lambda h: V4d_daisy(h, 0.0, T, p, xi=xi, mu=mu, include_rad=True),
                                      bounds=(float(gh[max(0, ih - 1)]), float(gh[min(99, ih + 1)])), method="bounded")
        # Singlet min along h=0
        gs = np.linspace(5.0, 260.0, 80)
        vs = np.array([V4d_daisy(0.0, float(s), T, p, xi=xi, mu=mu, include_rad=True) for s in gs])
        is_ = int(np.argmin(vs))
        rs = optimize.minimize_scalar(lambda s: V4d_daisy(0.0, s, T, p, xi=xi, mu=mu, include_rad=True),
                                      bounds=(float(gs[max(0, is_ - 1)]), float(gs[min(79, is_ + 1)])), method="bounded")
        return (float(rh.x), float(rh.fun)), (float(rs.x), float(rs.fun)), p, mu

    def dF(T):
        (vh, fh), (vs, fs), _, _ = find_mins(T)
        if vh < 20.0 or vs < 15.0:
            return np.nan
        return fh - fs

    Ts = np.linspace(35.0, 175.0, 71)
    vals = [dF(float(t)) for t in Ts]
    Tc = None
    for i in range(len(Ts) - 1):
        if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] <= 0.0 and vals[i + 1] >= 0.0:
            Tc = float(optimize.brentq(dF, Ts[i], Ts[i + 1], xtol=1e-3))
            break
    if Tc is None:
        return {"xi": xi, "mu_mode": mu_mode, "mu_factor": mu_factor, "Tc": None, "Tn": None}

    # Compute 2-field bounce S3/T scanning below Tc to locate S3/T = 140 (standard T_n proxy for comparison)
    # and d(S3/T)/d ln T = beta/H
    def S3_over_T(T):
        (vh, _), (vs, _), p, mu = find_mins(T)
        if vh < 20.0 or vs < 15.0:
            return None
        Vfn = lambda h, s: V4d_daisy(h, s, T, p, xi=xi, mu=mu, include_rad=False)
        def dVfn(h, s):
            dh = max(1e-3 * max(abs(h), 1.0), 0.02)
            ds = max(1e-3 * max(abs(s), 1.0), 0.02)
            return ((Vfn(h + dh, s) - Vfn(h - dh, s)) / (2 * dh), (Vfn(h, s + ds) - Vfn(h, s - ds)) / (2 * ds))
        if Vfn(vh, 0.0) >= Vfn(0.0, vs):
            return None
        try:
            r = find_2field_bounce(Vfn, dVfn, phi_false=(0.0, vs), phi_true=(vh, 0.0), xtol=1e-4, phitol=1e-4, npoints=250, maxiter=20)
            return float(r.action) / T
        except Exception:
            return None

    # Coarse scan downward
    scan_T = np.linspace(Tc * 0.96, max(25.0, Tc * 0.35), 22)
    pts = []
    for t in scan_T:
        b = S3_over_T(float(t))
        if b is not None and math.isfinite(b):
            pts.append((float(t), b))
            if b < 115.0:
                break
    Tn = None
    beta_H = None
    alpha_N = None
    for i in range(len(pts) - 1):
        t1, b1 = pts[i]
        t2, b2 = pts[i + 1]
        if (b1 - 140.0) * (b2 - 140.0) <= 0.0:
            Tn = t1 + (140.0 - b1) * (t2 - t1) / (b2 - b1)
            beta_H = Tn * (b1 - b2) / (t1 - t2)
            break
    if Tn is not None:
        th = eos_thermo(lambda t: find_mins(t)[1][1], lambda t: find_mins(t)[0][1], Tn)
        if th is not None:
            alpha_N = th["alpha_theta"]
    return {
        "xi": xi, "mu_mode": mu_mode, "mu_factor": mu_factor,
        "Tc": Tc, "Tn": Tn, "alpha_theta_Tn": alpha_N, "beta_over_H_Tn": beta_H,
        "S3T_min": min((b for _, b in pts), default=None),
    }


def run_single_a2(a2, b4=1.0, mh2=125.0, v_w=0.6, do_scales=False, do_conv=False, do_gy_conv=False):
    t0 = time.time()
    pMZ = sm_xsm_msbar_at_MZ(mh2, a2, b4, one_loop_bsm=True)
    tc_lo, tsp = find_Tc_Tsp_3d(pMZ, order="LO")
    tc_nlo, _ = find_Tc_Tsp_3d(pMZ, order="NLO")
    tc_nnlo, _ = find_Tc_Tsp_3d(pMZ, order="NNLO")
    print(f"\n=== a2={a2:.3f} (b4={b4}, Mh2={mh2}): Tc LO/NLO/NNLO = {tc_lo:.2f}/{tc_nlo:.2f}/{tc_nnlo:.2f} | Tsp={tsp} ===", flush=True)

    # 1. Explicit Nielsen-identity xi-invariance check at T_chk = 0.92 * Tc_nnlo
    T_chk = 0.92 * tc_nnlo
    xi_list = [0.0, 1.0, 5.0, 20.0]
    fm_nlo = [F_3d_phase("-", T_chk, pMZ, "NLO", xi=x) for x in xi_list]
    fm_nnlo = [F_3d_phase("-", T_chk, pMZ, "NNLO", xi=x) for x in xi_list]
    fp_nnlo = [F_3d_phase("+", T_chk, pMZ, "NNLO", xi=x) for x in xi_list]
    df_nlo = max(fm_nlo) - min(fm_nlo)
    df_nnlo = max(fm_nnlo) - min(fm_nnlo)
    rel_nnlo = df_nnlo / max(abs(fm_nnlo[0] - fp_nnlo[0]), 1.0)
    print(f"  Nielsen @ T={T_chk:.2f}: |dF_-(NLO)|={df_nlo:.2e}, |dF_-(NNLO)|={df_nnlo:.2e} (rel to |dF|={rel_nnlo:.2e})", flush=True)

    # 2. Sample LO bounce + exact GY 1-loop rate across T in [T_min_scan, T_max_scan]
    # Note: LO bounce exists strictly for T_sp(LO) < T < T_c(LO)!
    T_min_scan = max(22.0, (tsp * 1.002) if tsp is not None else 25.0)
    T_max_scan = tc_lo * 0.992
    if T_max_scan <= T_min_scan:
        print(f"  No LO bounce window (T_min={T_min_scan:.2f} >= T_max={T_max_scan:.2f})", flush=True)
        return {"a2": a2, "b4": b4, "Mh2": mh2, "Tc_LO": tc_lo, "Tc_NLO": tc_nlo, "Tc_NNLO": tc_nnlo, "Tsp": tsp, "nielsen_check": {"T": T_chk, "dF_minus_NLO": df_nlo, "dF_minus_NNLO": df_nnlo, "rel_NNLO": rel_nnlo}, "no_lo_bounce": True}
    T_scan = np.linspace(T_max_scan, T_min_scan, 20)
    b_rows = []
    n_err = 0
    for t in T_scan:
        try:
            br = compute_bounce_and_rate_3d(pMZ, float(t), l_max=100, n_r=400, compute_B1_xis=())
        except Exception as e:
            if n_err < 2:
                print(f"  [bounce warn T={t:.2f}]: {e}", flush=True)
            n_err += 1
            br = None
        if br is not None:
            b_rows.append(br)
            if br["B_eff"] < 30.0 and br["B0"] < 30.0:
                break
    if len(b_rows) < 3:
        print(f"  Bounces found: {len(b_rows)} (errors={n_err}, need >=3)", flush=True)
        return {"a2": a2, "b4": b4, "Mh2": mh2, "Tc_LO": tc_lo, "Tc_NLO": tc_nlo, "Tc_NNLO": tc_nnlo, "Tsp": tsp, "nielsen_check": {"T": T_chk, "dF_minus_NLO": df_nlo, "dF_minus_NNLO": df_nnlo, "rel_NNLO": rel_nnlo}, "no_lo_bounce": True}
    b_rows.sort(key=lambda r: r["T"])
    print(f"  Bounces found: {len(b_rows)} | T=[{b_rows[0]['T']:.2f}..{b_rows[-1]['T']:.2f}] | B0=[{b_rows[0]['B0']:.1f}..{b_rows[-1]['B0']:.1f}] | B_eff=[{b_rows[0]['B_eff']:.1f}..{b_rows[-1]['B_eff']:.1f}]", flush=True)

    # Run B1_loc(xi) gauge test at the temperature closest to B0 ~ 140 (or min B0)
    mid_row = min(b_rows, key=lambda r: abs(r["B0"] - 140.0))
    b1_test = compute_bounce_and_rate_3d(pMZ, mid_row["T"], l_max=100, n_r=400, compute_B1_xis=[0.0, 1.0, 5.0, 20.0])
    print(f"  B1_loc(xi) @ T={mid_row['T']:.2f} (B0={b1_test['B0']:.2f}, -lnA_corr={b1_test['B_eff']-b1_test['B0']:+.2f}):",
          {k: round(v, 2) for k, v in b1_test["B1_loc"].items()}, flush=True)

    # 3. Coupled Friedmann + JMAK ODE using NNLO gauge-independent EOS and exact GY rate!
    Ts_b = np.array([r["T"] for r in b_rows])
    lg_ex = np.array([r["ln_gamma_exact"] for r in b_rows])
    lg_lo = np.array([r["ln_gamma_lo"] for r in b_rows])
    lg_ex_spl = interpolate.PchipInterpolator(Ts_b, lg_ex, extrapolate=True)
    lg_lo_spl = interpolate.PchipInterpolator(Ts_b, lg_lo, extrapolate=True)

    def eos_fn(phase):
        def _e(T):
            fn = lambda tt: F_3d_phase(phase, tt, pMZ, "NNLO", xi=0.0)
            h = 2e-4 * T
            pts = [fn(T + k * h) for k in (-2, -1, 0, 1, 2)]
            if any(x is None for x in pts):
                fr = f_rad_xsm(T)
                return -fr, -3.0 * fr
            fm2, fm1, f0, fp1, fp2 = pts
            df = (-fp2 + 8 * fp1 - 8 * fm1 + fm2) / (12 * h)
            return -f0, f0 - T * df
        return _e

    T_fj_lo_min = max(20.0, min(Ts_b[0] * 0.99, tc_lo * 0.995))
    fj_lo = solve_friedmann_jmak(
        tc_lo, T_fj_lo_min,
        lambda T: (-F_3d_phase("+", T, pMZ, "LO"), F_3d_phase("+", T, pMZ, "LO") - T * (F_3d_phase("+", T + 0.01, pMZ, "LO") - F_3d_phase("+", T - 0.01, pMZ, "LO")) / 0.02),
        lambda T: (-F_3d_phase("-", T, pMZ, "LO"), F_3d_phase("-", T, pMZ, "LO") - T * (F_3d_phase("-", T + 0.01, pMZ, "LO") - F_3d_phase("-", T - 0.01, pMZ, "LO")) / 0.02),
        lambda T: float(lg_lo_spl(T)) if Ts_b[0] <= T <= Ts_b[-1] else -1e30,
        v_w=v_w, rtol=1e-8, atol=1e-10, n_out=3000,
    )
    # For NNLO EOS + exact 1L GY rate, ensure T_start > T_min (and note if LO bounce window lies above T_c_NNLO!)
    T_fj_ex_min = max(20.0, Ts_b[0] * 0.99)
    T_fj_ex_start = max(tc_nnlo, Ts_b[-1] * 1.005) if Ts_b[-1] >= tc_nnlo else tc_nnlo
    if Ts_b[0] >= tc_nnlo:
        print(f"  [note] LO bounce window [{Ts_b[0]:.2f},{Ts_b[-1]:.2f}] lies above Tc_NNLO={tc_nnlo:.2f}; using Tc_LO EOS for FJ_ex reference", flush=True)
        fj_ex = solve_friedmann_jmak(
            tc_lo, T_fj_lo_min,
            lambda T: (-F_3d_phase("+", T, pMZ, "LO"), F_3d_phase("+", T, pMZ, "LO") - T * (F_3d_phase("+", T + 0.01, pMZ, "LO") - F_3d_phase("+", T - 0.01, pMZ, "LO")) / 0.02),
            lambda T: (-F_3d_phase("-", T, pMZ, "LO"), F_3d_phase("-", T, pMZ, "LO") - T * (F_3d_phase("-", T + 0.01, pMZ, "LO") - F_3d_phase("-", T - 0.01, pMZ, "LO")) / 0.02),
            lambda T: float(lg_ex_spl(T)) if Ts_b[0] <= T <= Ts_b[-1] else -1e30,
            v_w=v_w, rtol=1e-8, atol=1e-10, n_out=4000,
        )
        fj_ex["eos_order_note"] = "LO_EOS_since_Tsb_above_TcNNLO"
    else:
        fj_ex = solve_friedmann_jmak(
            T_fj_ex_start, T_fj_ex_min,
            eos_fn("+"), eos_fn("-"),
            lambda T: float(lg_ex_spl(T)) if Ts_b[0] <= T <= Ts_b[-1] else -1e30,
            v_w=v_w, rtol=1e-8, atol=1e-10, n_out=4000,
        )
        fj_ex["eos_order_note"] = "NNLO_EOS"

    T_ref = fj_ex["T_p"] if fj_ex["T_p"] is not None else mid_row["T"]
    th_p = eos_thermo(lambda t: F_3d_phase("+", t, pMZ, "NNLO"), lambda t: F_3d_phase("-", t, pMZ, "NNLO"), T_ref)
    if fj_ex["completed"]:
        print(f"  FJ(exact 1L GY + NNLO EOS): Tn={fj_ex['T_n']:.2f} Tp={fj_ex['T_p']:.2f} Tf={fj_ex['T_f']:.2f} "
              f"a_th={th_p['alpha_theta']:.4f} a_bth={th_p['alpha_bartheta']:.4f} "
              f"b1p={fj_ex['beta1_p_over_Hp']:.1f} b2p={fj_ex['beta2_p_over_Hp']} beff={fj_ex['beta_eff_over_Hp']:.1f} "
              f"bnu={fj_ex['beta_nu_over_Hp']:.1f} (bnu/b1p={fj_ex['beta_nu_over_beta1p']:.3f}, werr={fj_ex['width_rel_err']:.3f})", flush=True)
    else:
        print(f"  FJ(exact 1L GY + NNLO EOS): INCOMPLETE h_final={fj_ex['h_final']:.3e} T_final={fj_ex['T_final']:.2f} w_min={fj_ex['w_min']:.3f}", flush=True)

    # 4. EFT validity at T_ref
    valid_row = min(b_rows, key=lambda r: abs(r["T"] - T_ref))

    # 5. Optional scale uncertainties (4D matching + 3D RG)
    scale_res = None
    if do_scales:
        s4d = {}
        for lab, fac in [("piT", math.pi / (4.0 * math.pi * math.exp(-0.5772156649))), ("center", 1.0), ("4piT", 4.0 * math.pi / (4.0 * math.pi * math.exp(-0.5772156649)))]:
            tc_s, _ = find_Tc_Tsp_3d(pMZ, "NNLO", mu4d_factor=fac, mu3d_factor=1.0)
            s4d[lab] = tc_s
        s3d = {}
        for lab, m_g2 in [("0.5g32", 0.5), ("1.0g32", 1.0), ("2.0g32", 2.0)]:
            tc_s, _ = find_Tc_Tsp_3d(pMZ, "NNLO", mu4d_factor=1.0, mu3d_g2_mult=m_g2)
            s3d[lab] = tc_s
        s3d["T"] = tc_nnlo
        scale_res = {"mu4d_Tc_NNLO": s4d, "mu3d_Tc_NNLO": s3d}
        print(f"  Scales Tc(NNLO): mu4d={ {k: round(v,2) if v else None for k,v in s4d.items()} } | mu3d={ {k: round(v,2) if v else None for k,v in s3d.items()} }", flush=True)

    # 6. Optional conventional 4D daisy 1-loop comparison
    conv_res = None
    if do_conv:
        conv_res = []
        for xi in [0.0, 1.0, 5.0, 20.0]:
            cr = conv_4d_daisy_point(pMZ, xi=xi, mu_mode="MZ", mu_factor=1.0)
            conv_res.append(cr)
            print(f"  Conv4D xi={xi:4.1f}: Tc={cr['Tc']} Tn={cr['Tn']} a_th={cr['alpha_theta_Tn']} b/H={cr['beta_over_H_Tn']}", flush=True)
        for lab, mf in [("piT", math.pi), ("4piT", 4.0 * math.pi)]:
            cr = conv_4d_daisy_point(pMZ, xi=0.0, mu_mode="T", mu_factor=mf)
            conv_res.append(cr)
            print(f"  Conv4D mu={lab}: Tc={cr['Tc']} Tn={cr['Tn']}", flush=True)

    # 7. Optional GY + ODE convergence studies
    conv_num = None
    if do_gy_conv:
        T_c_test = mid_row["T"]
        gy_l = {}
        for lm in [30, 60, 100, 150, 200]:
            g = compute_bounce_and_rate_3d(pMZ, T_c_test, l_max=lm, n_r=600)
            gy_l[str(lm)] = {"ln_det_S": g["ln_det_S"], "ln_det_G": g["ln_det_G"], "ln_det_VT": g["ln_det_VT"], "ln_A_tot": g["ln_A_tot"]}
        gy_nr = {}
        for nr in [300, 600, 1200]:
            g = compute_bounce_and_rate_3d(pMZ, T_c_test, l_max=60, n_r=nr)
            gy_nr[str(nr)] = {"ln_det_S": g["ln_det_S"], "ln_det_G": g["ln_det_G"], "ln_det_VT": g["ln_det_VT"], "ln_A_tot": g["ln_A_tot"]}
        gy_rmax = {}
        for rm in [1.0, 1.5, 2.0]:
            g = compute_bounce_and_rate_3d(pMZ, T_c_test, l_max=60, n_r=600, r_max_mult=rm)
            gy_rmax[str(rm)] = {"ln_det_S": g["ln_det_S"], "ln_det_G": g["ln_det_G"], "ln_det_VT": g["ln_det_VT"], "ln_A_tot": g["ln_A_tot"]}
        ode_tol = {}
        for tol in [1e-6, 1e-8, 1e-10]:
            fj_t = solve_friedmann_jmak(
                T_fj_ex_start, T_fj_ex_min, eos_fn("+"), eos_fn("-"),
                lambda T: float(lg_ex_spl(T)) if Ts_b[0] <= T <= Ts_b[-1] else -1e30,
                v_w=v_w, rtol=tol, atol=tol * 1e-2, n_out=4000,
            )
            ode_tol[f"{tol:.0e}"] = {k: fj_t.get(k) for k in ("T_n", "T_p", "T_f", "beta1_p_over_Hp", "beta_eff_over_Hp", "beta_nu_over_Hp", "width_rel_err", "n_steps")}
        conv_num = {"T_test": T_c_test, "gy_lmax": gy_l, "gy_nr": gy_nr, "gy_rmax": gy_rmax, "ode_tol": ode_tol}
        print(f"  GY conv @ T={T_c_test:.2f}: ln_A_tot(l_max)={ {k: round(v['ln_A_tot'],4) for k,v in gy_l.items()} }", flush=True)

    return {
        "a2": a2, "b4": b4, "Mh2": mh2, "runtime_s": round(time.time() - t0, 2),
        "Tc_LO": tc_lo, "Tc_NLO": tc_nlo, "Tc_NNLO": tc_nnlo, "Tsp": tsp,
        "nielsen_check": {"T": T_chk, "dF_minus_NLO": df_nlo, "dF_minus_NNLO": df_nnlo, "rel_NNLO": rel_nnlo},
        "B1_loc_test": {"T": mid_row["T"], "B0": b1_test["B0"], "B_eff": b1_test["B_eff"], "B1_loc": b1_test["B1_loc"], "ln_det_S": b1_test["ln_det_S"], "ln_det_G": b1_test["ln_det_G"], "ln_det_VT": b1_test["ln_det_VT"]},
        "fj_exact": fj_ex, "fj_lo": {k: fj_lo.get(k) for k in ("completed", "T_n", "T_p", "T_f", "beta1_p_over_Hp", "beta_eff_over_Hp", "beta_nu_over_Hp")},
        "thermo_Tp": th_p,
        "eft_validity": {k: valid_row[k] for k in ("v0_over_T", "x0_over_T", "mW_over_piT", "mt_over_piT", "ms_over_piT", "delta_eft_proxy")},
        "scales": scale_res,
        "conv_4d": conv_res,
        "conv_num": conv_num,
        "bounce_curve": [{k: r[k] for k in ("T", "B0", "B_eff", "ln_gamma_exact", "ln_gamma_lo", "ln_det_S", "ln_det_G", "ln_det_VT", "ln_A_dyn")} for r in b_rows],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a2-list", type=str, default="0.85,0.90,0.95,1.00,1.02,1.04,1.05,1.061,1.08,1.10,1.12,1.15")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()
    os.makedirs(DATA_DIR, exist_ok=True)
    a2s = [float(x) for x in args.a2_list.split(",")]
    if args.quick:
        a2s = [0.90, 1.00, 1.08]

    json_path = os.path.join(DATA_DIR, "xsm_sweep.json")
    results = []
    done = set()
    if args.resume and os.path.exists(json_path):
        with open(json_path) as f:
            results = json.load(f)
        done = {round(float(r["a2"]), 4) for r in results}
    for a2 in a2s:
        if round(a2, 4) in done:
            print(f"a2={a2:.3f}: loaded from checkpoint", flush=True)
            continue
        do_scales = a2 in (0.90, 0.95, 1.00, 1.05, 1.08, 1.12)
        do_conv = a2 in (0.95, 1.00, 1.06, 1.10)
        do_gy_conv = a2 in (1.00,)
        res = run_single_a2(a2, do_scales=do_scales, do_conv=do_conv, do_gy_conv=do_gy_conv)
        results.append(res)
        # Checkpoint after every point!
        results.sort(key=lambda r: r["a2"])
        with open(json_path, "w") as f:
            json.dump(results, f, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))

    # Save compact summary CSV
    csv_path = os.path.join(DATA_DIR, "xsm_sweep_summary.csv")
    fields = [
        "a2", "Tc_LO", "Tc_NLO", "Tc_NNLO", "Tsp", "completed", "T_n", "T_p", "T_f", "w_min",
        "alpha_theta_Tp", "alpha_bartheta_Tp", "alpha_L_Tp", "Psi_Tp", "cs2_p", "cs2_m",
        "beta1_n_Hp", "beta1_p_Hp", "beta2_p_Hp", "beta_eff_Hp", "beta_nu_Hp",
        "beta_nu_over_beta1p", "beta_eff_over_beta1p", "width_rel_err",
        "nielsen_rel_NNLO", "mW_over_piT", "mt_over_piT", "ms_over_piT", "delta_eft_proxy",
    ]
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in results:
            if r.get("no_lo_bounce"):
                w.writerow({"a2": r["a2"], "Tc_LO": r["Tc_LO"], "Tc_NLO": r["Tc_NLO"], "Tc_NNLO": r["Tc_NNLO"], "Tsp": r["Tsp"], "completed": False, "nielsen_rel_NNLO": r["nielsen_check"]["rel_NNLO"]})
                continue
            fj = r["fj_exact"]
            th = r["thermo_Tp"] or {}
            ev = r["eft_validity"]
            w.writerow({
                "a2": r["a2"], "Tc_LO": r["Tc_LO"], "Tc_NLO": r["Tc_NLO"], "Tc_NNLO": r["Tc_NNLO"], "Tsp": r["Tsp"],
                "completed": fj.get("completed"), "T_n": fj.get("T_n"), "T_p": fj.get("T_p"), "T_f": fj.get("T_f"), "w_min": fj.get("w_min"),
                "alpha_theta_Tp": th.get("alpha_theta"), "alpha_bartheta_Tp": th.get("alpha_bartheta"),
                "alpha_L_Tp": th.get("alpha_L"), "Psi_Tp": th.get("Psi"), "cs2_p": th.get("cs2_p"), "cs2_m": th.get("cs2_m"),
                "beta1_n_Hp": fj.get("beta1_n_over_Hp"), "beta1_p_Hp": fj.get("beta1_p_over_Hp"),
                "beta2_p_Hp": fj.get("beta2_p_over_Hp"), "beta_eff_Hp": fj.get("beta_eff_over_Hp"),
                "beta_nu_Hp": fj.get("beta_nu_over_Hp"), "beta_nu_over_beta1p": fj.get("beta_nu_over_beta1p"),
                "beta_eff_over_beta1p": fj.get("beta_eff_over_beta1p"), "width_rel_err": fj.get("width_rel_err"),
                "nielsen_rel_NNLO": r["nielsen_check"]["rel_NNLO"],
                "mW_over_piT": ev["mW_over_piT"], "mt_over_piT": ev["mt_over_piT"],
                "ms_over_piT": ev["ms_over_piT"], "delta_eft_proxy": ev["delta_eft_proxy"],
            })
    print(f"\nSaved {csv_path} and xsm_sweep.json ({len(results)} points)")


if __name__ == "__main__":
    main()

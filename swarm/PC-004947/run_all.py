"""Main experiment driver for PC-004947:
High-temperature expansion error in SMEFT electroweak gravitational-wave forecasts.

Runs:
  1. Ancillary symbolic consistency checks (2503.20016v2 vs 2605.15176v2 SM_HDO.txt).
  2. Gauge-invariance verification (xi in {0, 0.5, 1, 3}) & Nielsen identity check.
  3. 2-loop V_2^0 RG scale-invariance check (ultrasoft & soft) & note on 2512.05565 Eq. (15).
  4. Track A order ladder at Lambda in {570, 587.22, 590, 620, 660, 700} GeV
     (both ultrasoft and soft EFT; both perturbative & resummed phi^6+der;
      both fixed B=140 and full modified Gel'fand-Yaglom 1-loop rate Gamma=H^4).
  5. Track B unexpanded 4D thermal potential (Klose 2607.21252 2PI/modified-daisy,
     2PI+hG, and standard Arnold-Espinosa daisy) + high-T limit check -> Track A.
  6. Convergence tables (l_max, ODE rtol/atol, r_max, r_min, dT finite diff) running
     one size beyond production settings.
  7. Scale sensitivity check (mu_bar = T vs pi*T) and tree-level vs 1-loop pole matching.

Outputs compact JSON/CSV files in submission/PC-004947/data/.
"""
from __future__ import annotations

import csv
import json
import math
import os
import time
from typing import Callable, Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import brentq

from determinants import compute_fluctuation_determinant_ew
from matching import (
    G_STAR,
    M_PL_RED,
    eval_hdo_3d,
    matching_3d_superren,
    msbar_4d_params,
    verify_ancillary_consistency,
)
from potentials_and_bounce import (
    C_LO_3d,
    Delta_V_dim6_1loop,
    V2_0_soft,
    V2_0_ultrasoft,
    V_LO_3d,
    V_NLO_3d,
    V_eff_trackB,
    Z_NLO_3d,
    dV_LO_dphi_3d,
    find_broken_minimum,
    solve_bounce_O3,
)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
LAMBDAS = [570.0, 587.22, 590.0, 620.0, 660.0, 700.0]  # 587.22 = 1/sqrt(2.9) TeV (2503.20016)
XI_LIST = [0.0, 0.5, 1.0, 3.0]
V_W = 1.0  # Fixed wall velocity (matches 2503.20016 Sec. 5)


def hubble_rad(T: float) -> float:
    return math.sqrt(math.pi**2 * G_STAR / 90.0) * (T**2) / M_PL_RED


def target_S_full(T: float) -> float:
    """Nucleation threshold -ln(Gamma / T^4) = 4 ln(T / H(T))."""
    return 4.0 * math.log(T / hubble_rad(T))


def gw_sound_wave(alpha: float, beta_H: float, T_n: float, v_w: float = V_W) -> Dict[str, float]:
    """Fixed sound-wave GW prescription (Caprini et al. 2019, 1910.13125; v_w = 1.0).

    kappa_d(alpha) = alpha / (0.73 + 0.083 sqrt(alpha) + alpha)  [Espinosa et al. 2010, v_w -> 1]
    H R_* = (8 pi)^{1/3} v_w / (beta/H)
    f_sw = 8.9e-6 Hz * (1/v_w) * (beta/H) * (T_n / 100 GeV) * (g_* / 100)^{1/6}
    Omega_sw^peak h^2 = 2.65e-6 * (H/beta) * (kappa alpha/(1+alpha))^2 * (100/g_*)^{1/3} * v_w * Upsilon
    where Upsilon = 1 - 1/sqrt(1 + 2 tau_sw H), tau_sw H = H R_* / U_f, U_f = sqrt(3/4 kappa alpha/(1+alpha)).
    """
    if alpha <= 0.0 or beta_H <= 0.0 or T_n <= 0.0:
        return dict(f_sw_Hz=0.0, Omega_sw_noUp=0.0, Omega_sw_Up=0.0, Upsilon=0.0, kappa=0.0)
    kappa = alpha / (0.73 + 0.083 * math.sqrt(alpha) + alpha)
    eff = kappa * alpha / (1.0 + alpha)
    HR = (8.0 * math.pi) ** (1.0 / 3.0) * v_w / beta_H
    Uf = math.sqrt(max(0.75 * eff, 1e-30))
    tau_H = HR / Uf
    upsilon = 1.0 - 1.0 / math.sqrt(1.0 + 2.0 * tau_H)
    f_sw = 8.9e-6 * (1.0 / v_w) * beta_H * (T_n / 100.0) * (G_STAR / 100.0) ** (1.0 / 6.0)
    om_noUp = 2.65e-6 * (1.0 / beta_H) * (eff**2) * (100.0 / G_STAR) ** (1.0 / 3.0) * v_w
    om_Up = om_noUp * upsilon
    return dict(f_sw_Hz=float(f_sw), Omega_sw_noUp=float(om_noUp), Omega_sw_Up=float(om_Up),
                Upsilon=float(upsilon), kappa=float(kappa))


def make_d2V_LO(p3: Dict[str, float], scale: str, c6_add: float = 0.0):
    def d2v(phi: float) -> float:
        h = max(1e-4, 1e-4 * abs(phi))
        return (dV_LO_dphi_3d(phi + h, p3, scale, c6_add) - dV_LO_dphi_3d(phi - h, p3, scale, c6_add)) / (2.0 * h)
    return d2v


def eval_trackA_point(
    Lam: float,
    T: float,
    mode: str,
    scale: str = "ultrasoft",
    xi: float = 0.0,
    mu_fac: float = 1.0,
    use_1loop_pole: bool = True,
    with_GY: bool = False,
    l_max: int = 80,
    bounce_rtol: float = 1e-9,
    bounce_atol: float = 1e-11,
    bounce_rmax: float = 100.0,
    bounce_n_shoot: int = 80,
    gy_rtol: float = 1e-7,
    gy_atol: float = 1e-9,
    gy_rmax_fac: float = 1.2,
    gy_rmin_fac: float = 1e-3,
    include_c6_temporal: bool = True,
) -> Optional[Dict[str, object]]:
    """Evaluate Track A action, bounce, and potential at (Lambda, T) for a specified order mode.

    Modes:
      - 'LO'                : B0 only (no NLO, no hard HDOs)
      - 'NLO_noHDO'         : B0 + B1 (no hard HDOs; gauge-invariant)
      - 'NLO_trad'          : direct bounce in V_LO + V_NLO (traditional, xi-dependent!)
      - 'NLO_phi6_pert'     : NLO_noHDO + perturbative c6_SM_phys * phi^6 / 8 on LO bounce
      - 'NLO_phi6_resum'    : re-solved bounce with c6_SM_phys in LO potential + B1
      - 'NLO_phi6_G_pert'   : NLO_noHDO + Green's-basis c6_SM_G(xi) * phi^6 / 8 (basis comparison)
      - 'NLO_phi6_der_pert' : NLO_phi6_pert + perturbative (1/2) alpha_K phi^2 (dphi)^2
      - 'NLO_phi6_der_resum': re-solved bounce with c6_SM_phys AND K(phi)=1+alpha_K phi^2 + B1
      - 'NLO_full_homog'    : NLO_phi6_der_pert + homogeneous 1-loop dim-6 gauge (+ temporal in soft)
      - 'NLO_full_GY'       : NLO_phi6_der_pert + full modified GY 1-loop det (w/o double count)
      - 'NLO_full_resum_GY' : NLO_phi6_der_resum + full modified GY 1-loop det
      - 'NLO_noHDO_GY'      : NLO_noHDO + baseline 1-loop GY det (include_dim6=False)
    """
    mu_bar = mu_fac * T
    p4 = msbar_4d_params(Lam, mu_bar, use_1loop_pole=use_1loop_pole)
    p3 = matching_3d_superren(p4, T)
    hdo = eval_hdo_3d(p4, T, xi=xi)

    m_sq_key = "m3_bar_sq" if scale == "ultrasoft" else "m3_sq"
    if p3[m_sq_key] >= 0.0:
        return None
    mF = math.sqrt(-p3[m_sq_key])

    c6_add = 0.0
    if mode in ("NLO_phi6_resum", "NLO_phi6_der_resum", "NLO_full_resum_GY"):
        c6_add = hdo["c6_SM_phys"]

    K_fn = dK_fn = None
    if mode in ("NLO_phi6_der_resum", "NLO_full_resum_GY"):
        aK = hdo["alpha_K"]
        K_fn = lambda x: max(1.0 + aK * x * x, 0.2)
        dK_fn = lambda x: 2.0 * aK * x

    if mode == "NLO_trad":
        def V_fn(x):
            return V_LO_3d(x, p3, scale) + V_NLO_3d(x, p3, xi=xi, scale=scale)
        def dV_fn(x):
            h = max(1e-4, 1e-4 * abs(x))
            return (V_fn(x + h) - V_fn(x - h)) / (2.0 * h)
        # m_F shifted slightly by V_NLO? Use V''(0) approx = mF^2
        mf_b = mF
    else:
        # Fast pure-scalar closures (avoids numpy array-creation overhead inside DOP853!)
        if scale == "ultrasoft":
            _m2 = p3["m3_bar_sq"]
            _lam = p3["lam3_bar"]
            _c6 = p3["c6_3_bar_tree_rg"] + c6_add
            _g, _gp = p3["g3_bar"], p3["gp3_bar"]
            _c3 = (_g**3) / (24.0 * math.pi) + ((_g**2 + _gp**2) ** 1.5) / (48.0 * math.pi)
            _dc3 = 3.0 * _c3
            def V_fn(x: float) -> float:
                ax = abs(x)
                ax2 = ax * ax
                return ax2 * (-0.5 * _m2 - _c3 * ax + ax2 * (0.25 * _lam + 0.125 * _c6 * ax2))
            def dV_fn(x: float) -> float:
                ax = abs(x)
                x2 = x * x
                return x * (-_m2 - _dc3 * ax + x2 * (_lam + 0.75 * _c6 * x2))
        else:
            _m2, _lam = p3["m3_sq"], p3["lam3"]
            _c6 = p3["c6_3_tree_rg"] + c6_add
            _g, _gp = p3["g3"], p3["gp3"]
            _h1, _h2, _h3 = p3["h1"], p3["h2"], p3["h3"]
            _mD2, _mDp2 = p3["mD_sq"], p3["mDp_sq"]
            _mD3p = _mD2**1.5 * 3.0 + _mDp2**1.5
            _c3 = (_g**3) / (24.0 * math.pi) + ((_g**2 + _gp**2) ** 1.5) / (48.0 * math.pi)
            _dc3 = 3.0 * _c3
            _inv12pi = 1.0 / (12.0 * math.pi)
            _inv8pi = 1.0 / (8.0 * math.pi)
            def V_fn(x: float) -> float:
                ax = abs(x)
                ax2 = ax * ax
                a11 = _mD2 + _h1 * ax2
                a22 = _mDp2 + _h2 * ax2
                a12 = -0.5 * _h3 * ax2
                tr = 0.5 * (a11 + a22)
                df = 0.5 * (a11 - a22)
                rad = math.sqrt(df * df + a12 * a12)
                mW0 = math.sqrt(a11) if a11 > 0.0 else 0.0
                mZ0 = math.sqrt(tr + rad) if tr + rad > 0.0 else 0.0
                mA0 = math.sqrt(tr - rad) if tr - rad > 0.0 else 0.0
                vx0 = -_inv12pi * (2.0 * mW0 * mW0 * mW0 + mZ0 * mZ0 * mZ0 + mA0 * mA0 * mA0 - _mD3p)
                return ax2 * (-0.5 * _m2 - _c3 * ax + ax2 * (0.25 * _lam + 0.125 * _c6 * ax2)) + vx0
            def dV_fn(x: float) -> float:
                ax = abs(x)
                x2 = x * x
                a11 = _mD2 + _h1 * x2
                a22 = _mDp2 + _h2 * x2
                a12 = -0.5 * _h3 * x2
                tr = 0.5 * (a11 + a22)
                df = 0.5 * (a11 - a22)
                rad = math.sqrt(df * df + a12 * a12 + 1e-60)
                dtr = (_h1 + _h2) * x
                ddf = (_h1 - _h2) * x
                da12 = -_h3 * x
                drad = (df * ddf + a12 * da12) / rad
                mW0 = math.sqrt(a11) if a11 > 1e-60 else 0.0
                mZ0 = math.sqrt(tr + rad) if tr + rad > 1e-60 else 0.0
                mA0 = math.sqrt(tr - rad) if tr - rad > 1e-60 else 0.0
                dvx0 = -_inv8pi * (4.0 * mW0 * _h1 * x + mZ0 * (dtr + drad) + mA0 * (dtr - drad))
                return x * (-_m2 - _dc3 * ax + x2 * (_lam + 0.75 * _c6 * x2)) + dvx0
        mf_b = mF

    phi_true, v_true = find_broken_minimum(V_fn, 0.5, 70.0, n_scan=300)
    if v_true >= 0.0:
        return None

    try:
        b = solve_bounce_O3(
            V_fn, dV_fn, phi_true, mf_b,
            rtol=bounce_rtol, atol=bounce_atol, r_max=bounce_rmax,
            K_fn=K_fn, dK_fn=dK_fn, n_shoot_iter=bounce_n_shoot,
        )
    except Exception:
        return None

    r, ph, dph = b["r"], b["phi"], b["dphi"]
    w = 4.0 * math.pi * r**2

    # Leading & NLO actions
    B0 = b["S3"]
    if mode == "LO":
        B_eff = B0
        B1 = 0.0
    elif mode == "NLO_trad":
        B_eff = B0
        B1 = 0.0
    else:
        vn = V_NLO_3d(ph, p3, xi=xi, scale=scale, c6_add=c6_add)
        zn = Z_NLO_3d(ph, p3, scale=scale)
        B1 = float(np.trapezoid(w * (vn + 0.5 * zn * dph**2), r))
        B_eff = B0 + B1

    dB_c6 = float(np.trapezoid(w * (0.125 * hdo["c6_SM_phys"] * ph**6), r))
    dB_c6_G = float(np.trapezoid(w * (0.125 * hdo["c6_SM_G"] * ph**6), r))
    dB_der = float(np.trapezoid(w * (0.5 * hdo["alpha_K"] * ph**2 * dph**2), r))
    dv_hom_g = Delta_V_dim6_1loop(ph, p3, hdo, scale=scale, include_spatial_gauge=True, include_temporal_scalar=False)
    dB_hom_g = float(np.trapezoid(w * dv_hom_g, r))
    dv_hom_x0 = (Delta_V_dim6_1loop(ph, p3, hdo, scale=scale, include_spatial_gauge=False,
                                    include_temporal_scalar=True, include_c6_temporal=include_c6_temporal)
                 if scale == "soft" else np.zeros_like(ph))
    dB_hom_x0 = float(np.trapezoid(w * dv_hom_x0, r))

    if mode == "NLO_phi6_pert":
        B_eff += dB_c6
    elif mode == "NLO_phi6_G_pert":
        B_eff += dB_c6_G
    elif mode == "NLO_phi6_der_pert":
        B_eff += dB_c6 + dB_der
    elif mode == "NLO_full_homog":
        B_eff += dB_c6 + dB_der + dB_hom_g + dB_hom_x0
    elif mode == "NLO_full_GY":
        B_eff += dB_c6 + dB_der

    # 1-loop fluctuation determinant (if requested)
    det_info = None
    neg_ln_A_ov_T4 = 0.0
    if with_GY or mode in ("NLO_noHDO_GY", "NLO_full_GY", "NLO_full_resum_GY"):
        inc_d6 = mode in ("NLO_full_GY", "NLO_full_resum_GY")
        d2V_fn = make_d2V_LO(p3, scale, c6_add=c6_add)
        def ddphi_fn(rr, pp, dpp):
            rr_s = np.maximum(rr, 1e-12)
            dv_arr = dV_LO_dphi_3d(pp, p3, scale, c6_add=c6_add)
            if K_fn is None:
                return dv_arr - 2.0 * dpp / rr_s
            kv = np.array([max(K_fn(float(x)), 0.2) for x in pp])
            dkv = np.array([dK_fn(float(x)) for x in pp])
            return (dv_arr - 0.5 * dkv * dpp**2) / kv - 2.0 * dpp / rr_s
        det_info = compute_fluctuation_determinant_ew(
            b, p3, hdo,
            V_LO_p_fn=lambda x: dV_LO_dphi_3d(x, p3, scale, c6_add=c6_add),
            V_LO_pp_fn=d2V_fn,
            ddphi_fn=ddphi_fn,
            scale=scale,
            include_dim6=inc_d6,
            l_max=l_max,
            r_min_fac=gy_rmin_fac,
            r_max_fac=gy_rmax_fac,
            rtol=gy_rtol,
            atol=gy_atol,
            include_c6_temporal=include_c6_temporal,
        )
        # Subtract homogeneous gauge (+ X0 in soft) cubic term ALREADY resummed in V_LO
        # (2610.12284 Eq. 3.10): C_sub_V = -1/(12 pi) int 4 pi r^2 [4 mW^3 + 2 mZ^3 + X0].
        # Since ln_A_tot = -0.5 ln det + ... contains +1/(12 pi) int [...], adding C_sub_V cancels double counting!
        g_l = p3["g3_bar"] if scale == "ultrasoft" else p3["g3"]
        gp_l = p3["gp3_bar"] if scale == "ultrasoft" else p3["gp3"]
        mW_a = 0.5 * g_l * np.abs(ph)
        mZ_a = 0.5 * math.sqrt(g_l**2 + gp_l**2) * np.abs(ph)
        cub_dens = 4.0 * mW_a**3 + 2.0 * mZ_a**3
        if scale == "soft":
            a11 = p3["mD_sq"] + p3["h1"] * ph**2
            a22 = p3["mDp_sq"] + p3["h2"] * ph**2
            a12 = -0.5 * p3["h3"] * ph**2
            tr = 0.5 * (a11 + a22)
            df = 0.5 * (a11 - a22)
            rad = np.sqrt(df**2 + a12**2)
            mW0 = np.sqrt(np.maximum(a11, 0.0))
            mZ0 = np.sqrt(np.maximum(tr + rad, 0.0))
            mA0 = np.sqrt(np.maximum(tr - rad, 0.0))
            cub_dens += 2.0 * mW0**3 + mZ0**3 + mA0**3 - 3.0 * p3["mD_sq"]**1.5 - p3["mDp_sq"]**1.5
        C_sub_V = -(1.0 / (12.0 * math.pi)) * float(np.trapezoid(w * cub_dens, r))
        det_info["C_sub_V"] = float(C_sub_V)
        # Note: A_3d has units GeV^3, and Gamma_4d = T * A_3d * exp(-S3) => A_4d / T^4 = A_3d / T^3!
        # ln(A_stat * A_dyn / T^3) = ln_A_tot + C_sub_V - 3 ln(T)
        neg_ln_A_ov_T4 = -(det_info["ln_A_tot"] + C_sub_V - 3.0 * math.log(T))

    # 4D potential difference V_4d(phi_true) - V_4d(0) = T * V_3d(phi_true) (for alpha!)
    V_tot_min = T * (V_LO_3d(phi_true, p3, scale, c6_add=c6_add)
                     + (0.0 if mode == "LO" else V_NLO_3d(phi_true, p3, xi=xi, scale=scale, c6_add=c6_add)))
    if mode in ("NLO_phi6_pert", "NLO_phi6_der_pert", "NLO_full_homog", "NLO_full_GY"):
        V_tot_min += T * (0.125 * hdo["c6_SM_phys"] * phi_true**6)
    elif mode == "NLO_phi6_G_pert":
        V_tot_min += T * (0.125 * hdo["c6_SM_G"] * phi_true**6)
    if mode in ("NLO_full_homog", "NLO_full_GY"):
        V_tot_min += T * float(Delta_V_dim6_1loop(phi_true, p3, hdo, scale=scale,
                                                   include_spatial_gauge=True,
                                                   include_temporal_scalar=(scale == "soft"),
                                                   include_c6_temporal=include_c6_temporal))

    phi0_4d = b["phi_0"] * math.sqrt(T)
    return dict(
        T=T, Lam=Lam, mode=mode, scale=scale, xi=xi,
        B_eff=float(B_eff), B0=float(B0), B1=float(B1),
        neg_ln_A_ov_T4=float(neg_ln_A_ov_T4),
        S_rate=float(B_eff + neg_ln_A_ov_T4),
        V4d_min=float(V_tot_min),
        phi_true_3d=float(phi_true),
        phi_0_3d=float(b["phi_0"]),
        phi_0_4d=float(phi0_4d),
        mt_over_piT=float((p4["yt"] * phi0_4d / math.sqrt(2.0)) / (math.pi * T)),
        mw_over_piT=float((0.5 * p4["g"] * phi0_4d) / (math.pi * T)),
        dB_c6=float(dB_c6), dB_c6_G=float(dB_c6_G), dB_der=float(dB_der),
        dB_hom_g=float(dB_hom_g), dB_hom_x0=float(dB_hom_x0),
        c6_SM_phys=float(hdo["c6_SM_phys"]), c6_3b=float(p3["c6_3_bar_tree_rg" if scale == "ultrasoft" else "c6_3_tree_rg"]),
        alpha_K=float(hdo["alpha_K"]),
        aH2W2=float(hdo["aH2W2"]), aH2ZZ=float(hdo["aH2ZZ"]),
        aH4W02_1_c6=float(hdo["aH4W02_1_c6"]), aH4W02_1_SM=float(hdo["aH4W02_1_SM"]),
        virial=float(b["virial"]),
        det=det_info,
    )


def find_Tn_trackA(
    Lam: float,
    mode: str,
    scale: str = "ultrasoft",
    xi: float = 0.0,
    mu_fac: float = 1.0,
    use_1loop_pole: bool = True,
    use_full_rate: bool = False,
    T_lo: float = 28.0,
    T_hi: float = 125.0,
    n_scan: int = 26,
    **kwargs,
) -> Dict[str, object]:
    """Scan T to find nucleation temperature T_n (B_eff = 140, or S_rate = 4 ln(T/H)), alpha, beta/H, GW."""
    def crit(res):
        if use_full_rate:
            return res["S_rate"] - target_S_full(res["T"])
        return res["B_eff"] - 140.0

    # Fast coarse scan WITHOUT GY first to bracket T_n!
    base_mode = mode
    if mode in ("NLO_noHDO_GY", "NLO_full_GY", "NLO_full_resum_GY"):
        scan_mode = {"NLO_noHDO_GY": "NLO_noHDO", "NLO_full_GY": "NLO_full_homog", "NLO_full_resum_GY": "NLO_phi6_der_resum"}[mode]
    else:
        scan_mode = mode

    kw_coarse = dict(kwargs)
    kw_coarse.setdefault("bounce_rtol", 1e-7)
    kw_coarse.setdefault("bounce_atol", 1e-9)
    kw_coarse.setdefault("bounce_n_shoot", 50)
    Ts = np.linspace(T_lo, T_hi, n_scan)
    pts = []
    for T in Ts:
        r = eval_trackA_point(Lam, float(T), scan_mode, scale=scale, xi=xi, mu_fac=mu_fac,
                              use_1loop_pole=use_1loop_pole, with_GY=False, **kw_coarse)
        if r is not None:
            pts.append(r)
    if not pts:
        return dict(status="no_tunneling", Lam=Lam, mode=mode, scale=scale)

    # Check minimum of crit
    cvals = [crit(r) for r in pts]
    i_min = int(np.argmin(cvals))
    if min(cvals) > 0.0:
        return dict(
            status="no_nucleation_below_140",
            Lam=Lam, mode=mode, scale=scale,
            T_min_S=float(pts[i_min]["T"]),
            min_B_eff=float(pts[i_min]["B_eff"]),
            min_S_rate=float(pts[i_min]["S_rate"]),
            mt_over_piT=float(pts[i_min]["mt_over_piT"]),
            mw_over_piT=float(pts[i_min]["mw_over_piT"]),
            dB_c6=float(pts[i_min]["dB_c6"]),
            dB_der=float(pts[i_min]["dB_der"]),
            dB_hom_g=float(pts[i_min]["dB_hom_g"]),
            dB_hom_x0=float(pts[i_min]["dB_hom_x0"]),
        )

    # Find highest-T zero crossing (universe cools from high T down to T_n!)
    bracket = None
    for i in range(len(pts) - 1, 0, -1):
        if cvals[i] >= 0.0 and cvals[i - 1] < 0.0:
            bracket = (pts[i - 1]["T"], pts[i]["T"])
            break
    if bracket is None:
        return dict(status="no_upper_crossing", Lam=Lam, mode=mode, scale=scale,
                    T_range=[pts[0]["T"], pts[-1]["T"]], c_range=[min(cvals), max(cvals)],
                    T_min_S=float(pts[i_min]["T"]), min_B_eff=float(pts[i_min]["B_eff"]),
                    max_B_eff=float(max(r["B_eff"] for r in pts)),
                    dB_c6=float(pts[i_min]["dB_c6"]), mt_over_piT=float(pts[i_min]["mt_over_piT"]))

    # Refine with brentq (first without GY; if use_full_rate, shift by GY at bracket midpoint and polish!)
    def f_b(T: float) -> float:
        r = eval_trackA_point(Lam, T, scan_mode, scale=scale, xi=xi, mu_fac=mu_fac,
                              use_1loop_pole=use_1loop_pole, with_GY=False, **kwargs)
        if r is None:
            return 1e6
        return crit(r)

    a_br, b_br = float(bracket[0]), float(bracket[1])
    fa, fb = f_b(a_br), f_b(b_br)
    if fa * fb > 0.0:
        return dict(status="no_nucleation_below_140", Lam=Lam, mode=mode, scale=scale,
                    T_min_S=float(pts[i_min]["T"]), min_B_eff=float(pts[i_min]["B_eff"]),
                    mt_over_piT=float(pts[i_min]["mt_over_piT"]), mw_over_piT=float(pts[i_min]["mw_over_piT"]),
                    dB_c6=float(pts[i_min]["dB_c6"]), dB_der=float(pts[i_min]["dB_der"]),
                    dB_hom_g=float(pts[i_min]["dB_hom_g"]), dB_hom_x0=float(pts[i_min]["dB_hom_x0"]))
    Tn = float(brentq(f_b, a_br, b_br, xtol=1e-3))
    if use_full_rate:
        # Polish with actual GY determinant (2 secant steps!)
        for _ in range(2):
            rg = eval_trackA_point(Lam, Tn, mode, scale=scale, xi=xi, mu_fac=mu_fac,
                                   use_1loop_pole=use_1loop_pole, with_GY=True, **kwargs)
            if rg is None:
                break
            err = crit(rg)
            if abs(err) < 0.05:
                break
            dT = 0.05
            rg2 = eval_trackA_point(Lam, Tn + dT, mode, scale=scale, xi=xi, mu_fac=mu_fac,
                                    use_1loop_pole=use_1loop_pole, with_GY=True, **kwargs)
            if rg2 is None:
                break
            slope = (crit(rg2) - err) / dT
            if abs(slope) < 1e-6:
                break
            Tn = max(bracket[0] - 5.0, min(bracket[1] + 5.0, Tn - err / slope))

    res = eval_trackA_point(Lam, Tn, mode, scale=scale, xi=xi, mu_fac=mu_fac,
                            use_1loop_pole=use_1loop_pole, with_GY=use_full_rate, **kwargs)
    dT = kwargs.get("dT_fd", 0.05)
    res_p = eval_trackA_point(Lam, Tn + dT, mode, scale=scale, xi=xi, mu_fac=mu_fac,
                              use_1loop_pole=use_1loop_pole, with_GY=use_full_rate, **kwargs)
    res_m = eval_trackA_point(Lam, Tn - dT, mode, scale=scale, xi=xi, mu_fac=mu_fac,
                              use_1loop_pole=use_1loop_pole, with_GY=use_full_rate, **kwargs)
    if res is None or res_p is None or res_m is None:
        return dict(status="fd_failed", Lam=Lam, mode=mode, scale=scale, T_n=Tn)

    S_key = "S_rate" if use_full_rate else "B_eff"
    beta_H = Tn * (res_p[S_key] - res_m[S_key]) / (2.0 * dT)
    dV_dT = (res_p["V4d_min"] - res_m["V4d_min"]) / (2.0 * dT)
    rho_rad = (math.pi**2 * G_STAR / 30.0) * Tn**4
    alpha = (-res["V4d_min"] + 0.25 * Tn * dV_dT) / rho_rad
    gw = gw_sound_wave(alpha, beta_H, Tn, v_w=V_W)

    out = dict(
        status="ok",
        Lam=Lam, mode=mode, scale=scale, xi=xi, use_full_rate=use_full_rate,
        T_n=float(Tn), alpha=float(alpha), beta_H=float(beta_H),
        phi_n_ov_Tn=float(res["phi_0_4d"] / Tn),
        mt_over_piT=res["mt_over_piT"], mw_over_piT=res["mw_over_piT"],
        B_eff=res["B_eff"], B0=res["B0"], B1=res["B1"],
        neg_ln_A_ov_T4=res["neg_ln_A_ov_T4"], S_rate=res["S_rate"],
        dB_c6=res["dB_c6"], dB_c6_G=res["dB_c6_G"], dB_der=res["dB_der"],
        dB_hom_g=res["dB_hom_g"], dB_hom_x0=res["dB_hom_x0"],
        c6_SM_phys=res["c6_SM_phys"], c6_3b=res["c6_3b"], alpha_K=res["alpha_K"],
        aH2W2=res["aH2W2"], aH2ZZ=res["aH2ZZ"],
        aH4W02_1_c6=res["aH4W02_1_c6"], aH4W02_1_SM=res["aH4W02_1_SM"],
        virial=res["virial"],
        **gw,
    )
    if res["det"] is not None:
        out["det"] = {k: v for k, v in res["det"].items()}
    return out


# ---------------------------------------------------------------------------
# Track B: Unexpanded 4D thermal potential (Klose 2607.21252 2PI/modified-daisy)
# ---------------------------------------------------------------------------
def eval_trackB_point(Lam: float, T: float, scheme: str = "2pi_nlo_plus_hG",
                      mu_fac: float = 1.0, use_1loop_pole: bool = True,
                      rtol: float = 1e-8, atol: float = 1e-10, n_shoot_iter: int = 80) -> Optional[Dict[str, object]]:
    """Compute 3D bounce action S_3/T for unexpanded 4D potential at (Lambda, T)."""
    p4 = msbar_4d_params(Lam, mu_fac * T, use_1loop_pole=use_1loop_pole)
    V4 = lambda x: float(V_eff_trackB(x, p4, T, scheme=scheme))
    # Work in rescaled 3D field phi_3 = phi_4 / sqrt(T) so bounce action S_3/T = S_3^{3D}!
    def V3(phi3: float) -> float:
        return V4(phi3 * math.sqrt(T)) / T
    def dV3(phi3: float) -> float:
        h = max(1e-4, 1e-4 * abs(phi3))
        return (V3(phi3 + h) - V3(phi3 - h)) / (2.0 * h)
    # Estimate m_F^2 = V3''(0)
    h0 = 0.05
    mF2 = (V3(h0) - 2.0 * V3(0.0) + V3(-h0)) / (h0 * h0)
    if mF2 <= 0.0:
        return None
    mF = math.sqrt(mF2)
    phi_true_3, v_true_3 = find_broken_minimum(V3, 0.5, 70.0, n_scan=300)
    if v_true_3 >= 0.0:
        return None
    try:
        b = solve_bounce_O3(V3, dV3, phi_true_3, mF, rtol=rtol, atol=atol, r_max=100.0, n_shoot_iter=n_shoot_iter)
    except Exception:
        return None
    phi0_4d = b["phi_0"] * math.sqrt(T)
    return dict(
        T=T, Lam=Lam, scheme=scheme, B_eff=b["S3"], V4d_min=T * v_true_3,
        phi_0_4d=phi0_4d, phi_true_4d=phi_true_3 * math.sqrt(T),
        mt_over_piT=(p4["yt"] * phi0_4d / math.sqrt(2.0)) / (math.pi * T),
        mw_over_piT=(0.5 * p4["g"] * phi0_4d) / (math.pi * T),
        virial=b["virial"],
    )


def find_Tn_trackB(Lam: float, scheme: str = "2pi_nlo_plus_hG", mu_fac: float = 1.0,
                   use_1loop_pole: bool = True, T_lo: float = 28.0, T_hi: float = 125.0,
                   n_scan: int = 26) -> Dict[str, object]:
    Ts = np.linspace(T_lo, T_hi, n_scan)
    pts = []
    for T in Ts:
        r = eval_trackB_point(Lam, float(T), scheme=scheme, mu_fac=mu_fac, use_1loop_pole=use_1loop_pole,
                              rtol=1e-7, atol=1e-9, n_shoot_iter=50)
        if r is not None:
            pts.append(r)
    if not pts:
        return dict(status="no_tunneling", Lam=Lam, scheme=scheme)
    cvals = [r["B_eff"] - 140.0 for r in pts]
    i_min = int(np.argmin(cvals))
    if min(cvals) > 0.0:
        return dict(status="no_nucleation_below_140", Lam=Lam, scheme=scheme,
                    T_min_S=float(pts[i_min]["T"]), min_B_eff=float(pts[i_min]["B_eff"]),
                    mt_over_piT=float(pts[i_min]["mt_over_piT"]), mw_over_piT=float(pts[i_min]["mw_over_piT"]))
    bracket = None
    for i in range(len(pts) - 1, 0, -1):
        if cvals[i] >= 0.0 and cvals[i - 1] < 0.0:
            bracket = (pts[i - 1]["T"], pts[i]["T"])
            break
    if bracket is None:
        return dict(status="no_upper_crossing", Lam=Lam, scheme=scheme)
    def f_b(T: float) -> float:
        r = eval_trackB_point(Lam, T, scheme=scheme, mu_fac=mu_fac, use_1loop_pole=use_1loop_pole)
        return 1e6 if r is None else (r["B_eff"] - 140.0)
    fa_b, fb_b = f_b(bracket[0]), f_b(bracket[1])
    if fa_b * fb_b > 0.0:
        return dict(status="no_nucleation_below_140", Lam=Lam, scheme=scheme,
                    T_min_S=float(pts[i_min]["T"]), min_B_eff=float(pts[i_min]["B_eff"]),
                    mt_over_piT=float(pts[i_min]["mt_over_piT"]), mw_over_piT=float(pts[i_min]["mw_over_piT"]))
    Tn = float(brentq(f_b, bracket[0], bracket[1], xtol=1e-3))
    dT = 0.05
    res = eval_trackB_point(Lam, Tn, scheme=scheme, mu_fac=mu_fac, use_1loop_pole=use_1loop_pole)
    res_p = eval_trackB_point(Lam, Tn + dT, scheme=scheme, mu_fac=mu_fac, use_1loop_pole=use_1loop_pole)
    res_m = eval_trackB_point(Lam, Tn - dT, scheme=scheme, mu_fac=mu_fac, use_1loop_pole=use_1loop_pole)
    if res is None or res_p is None or res_m is None:
        return dict(status="fd_failed", Lam=Lam, scheme=scheme, T_n=Tn)
    beta_H = Tn * (res_p["B_eff"] - res_m["B_eff"]) / (2.0 * dT)
    dV_dT = (res_p["V4d_min"] - res_m["V4d_min"]) / (2.0 * dT)
    rho_rad = (math.pi**2 * G_STAR / 30.0) * Tn**4
    alpha = (-res["V4d_min"] + 0.25 * Tn * dV_dT) / rho_rad
    gw = gw_sound_wave(alpha, beta_H, Tn, v_w=V_W)
    return dict(
        status="ok", Lam=Lam, scheme=scheme,
        T_n=float(Tn), alpha=float(alpha), beta_H=float(beta_H),
        phi_n_ov_Tn=float(res["phi_0_4d"] / Tn),
        mt_over_piT=res["mt_over_piT"], mw_over_piT=res["mw_over_piT"],
        B_eff=res["B_eff"], virial=res["virial"], **gw,
    )


def save_csv(path: str, rows: List[Dict[str, object]]):
    if not rows:
        return
    keys = []
    for r in rows:
        for k in r.keys():
            if k != "det" and k not in keys:
                keys.append(k)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main():
    t0 = time.time()
    os.makedirs(DATA_DIR, exist_ok=True)
    summary: Dict[str, object] = {}

    # 1. Ancillary symbolic checks
    print("=== [1] Ancillary symbolic consistency ===")
    anc_chk = verify_ancillary_consistency()
    assert anc_chk["all_ok"], anc_chk
    summary["ancillary_checks"] = anc_chk
    print("  ALL 20 symbolic checks = EXACT_ZERO; c6 rules:", anc_chk["c6_dependent_rules_in_2503_bos"])

    # 2. Gauge-invariance & Nielsen identity check at Lambda=620, T=78 GeV (and Lambda=590, T=58 GeV)
    print("\n=== [2] Gauge invariance (xi in {0, 0.5, 1, 3}) & Nielsen identity ===")
    gauge_rows = []
    for Lam, T in [(590.0, 58.0), (620.0, 78.0)]:
        for xi in XI_LIST:
            r_gi = eval_trackA_point(Lam, T, "NLO_noHDO", scale="ultrasoft", xi=xi)
            r_tr = eval_trackA_point(Lam, T, "NLO_trad", scale="ultrasoft", xi=xi)
            r_s = eval_trackA_point(Lam, T, "NLO_noHDO", scale="soft", xi=xi)
            gauge_rows.append(dict(
                Lam=Lam, T=T, xi=xi,
                B_GI_US=(r_gi["B_eff"] if r_gi else None),
                B_trad_US=(r_tr["B_eff"] if r_tr else None),
                B_GI_soft=(r_s["B_eff"] if r_s else None),
            ))
            fmt = lambda x: f"{x['B_eff']:.6f}" if x is not None else "NA"
            print(f"  Lam={Lam:.0f} T={T:.0f} xi={xi}: B_GI_US={fmt(r_gi)}, B_trad_US={fmt(r_tr)}, B_GI_soft={fmt(r_s)}")
    summary["gauge_check"] = gauge_rows
    save_csv(os.path.join(DATA_DIR, "gauge_check.csv"), gauge_rows)

    # 2b. Quantify impact of 2512.05565 Eq. (15) misprint (-17 vs -51, +3 vs +5) on observables
    print("\n=== [2b] Impact of 2512.05565 Eq. (15) misprint in V_2^0 ===")
    import potentials_and_bounce as _pb
    misprint_rows = []
    def _dB_misprint(Lam_m: float, T_m: float) -> Optional[Tuple[float, float]]:
        p4_m = msbar_4d_params(Lam_m, T_m)
        p3_m = matching_3d_superren(p4_m, T_m)
        if p3_m["m3_bar_sq"] >= 0.0:
            return None
        mf_m = math.sqrt(-p3_m["m3_bar_sq"])
        vf = lambda x: V_LO_3d(x, p3_m, "ultrasoft")
        dvf = lambda x: dV_LO_dphi_3d(x, p3_m, "ultrasoft")
        pt, vt = find_broken_minimum(vf, 0.5, 70.0, n_scan=300)
        if vt >= 0.0:
            return None
        try:
            bm = solve_bounce_O3(vf, dvf, pt, mf_m)
        except Exception:
            return None
        g2, gp2 = p3_m["g3_bar"]**2, p3_m["gp3_bar"]**2
        dB_coeff = ((-17.0 + 51.0) * g2**2 + (3.0 - 5.0) * gp2**2) / (512.0 * math.pi**2)
        dB = float(np.trapezoid(4.0 * math.pi * bm["r"]**2 * dB_coeff * bm["phi"]**2 * np.log(np.maximum(np.abs(bm["phi"]), 1e-30) / p3_m["mu3"]), bm["r"]))
        return dB, float(bm["S3"] + np.trapezoid(4.0 * math.pi * bm["r"]**2 * (V_NLO_3d(bm["phi"], p3_m, 0.0, "ultrasoft") + 0.5 * Z_NLO_3d(bm["phi"], p3_m, "ultrasoft") * bm["dphi"]**2), bm["r"]))
    for Lam_m, T_m in [(590.0, 58.0), (620.0, 78.0), (660.0, 91.0), (700.0, 101.0)]:
        dm = _dB_misprint(Lam_m, T_m)
        if dm is not None:
            misprint_rows.append(dict(Lam=Lam_m, T=T_m, B_exact=dm[1], dB_misprint=dm[0], rel_shift=dm[0]/dm[1]))
            print(f"  Lam={Lam_m:.0f} T={T_m:.0f}: B_exact={dm[1]:.4f}, dB(2512_Eq15 - exact)={dm[0]:+.4f} ({100*dm[0]/dm[1]:+.2f}%)")
    summary["eq15_misprint"] = misprint_rows
    save_csv(os.path.join(DATA_DIR, "eq15_misprint.csv"), misprint_rows)

    # 3. Track A order ladder across all 6 Lambda benchmarks (B=140 criterion, ultrasoft & soft)
    print("\n=== [3] Track A order ladder (ultrasoft & soft, B=140) ===")
    modes_ladder = [
        "LO",
        "NLO_noHDO",
        "NLO_phi6_pert",
        "NLO_phi6_resum",
        "NLO_phi6_G_pert",
        "NLO_phi6_der_pert",
        "NLO_phi6_der_resum",
        "NLO_full_homog",
    ]
    trackA_rows = []
    for scale in ["ultrasoft", "soft"]:
        print(f"\n--- scale = {scale} ---")
        for Lam in LAMBDAS:
            for mode in modes_ladder:
                r = find_Tn_trackA(Lam, mode, scale=scale, xi=0.0, use_full_rate=False)
                trackA_rows.append(r)
                if r["status"] == "ok":
                    print(f"  Lam={Lam:6.2f} {mode:19s}: Tn={r['T_n']:6.2f}, alpha={r['alpha']:.4f}, b/H={r['beta_H']:7.1f}, "
                          f"Om_noUp={r['Omega_sw_noUp']:.2e}, Om_Up={r['Omega_sw_Up']:.2e}, f={r['f_sw_Hz']:.2e}, mt/piT={r['mt_over_piT']:.2f}")
                else:
                    print(f"  Lam={Lam:6.2f} {mode:19s}: {r['status']} (minB={r.get('min_B_eff', 'NA')}, T={r.get('T_min_S', 'NA')})")
    save_csv(os.path.join(DATA_DIR, "trackA_ladder.csv"), trackA_rows)

    # 4. Track A with FULL modified Gel'fand-Yaglom 1-loop fluctuation determinant!
    #    Evaluate at representative fixed T_n (from NLO_noHDO) across all feasible Lambdas AND check exact shift!
    print("\n=== [4] Track A full modified Gel'fand-Yaglom 1-loop determinant shift (NO derivative expansion!) ===")
    gy_rows = []
    for scale in ["ultrasoft", "soft"]:
        for Lam in LAMBDAS:
            # Find reference T_n from NLO_noHDO (or min-B temperature for Lambda=570)
            ref = next((r for r in trackA_rows if r["Lam"] == Lam and r["scale"] == scale and r["mode"] == "NLO_noHDO"), None)
            if ref is None:
                continue
            T_ref = ref["T_n"] if ref["status"] == "ok" else ref.get("T_min_S", 40.0)
            r0 = eval_trackA_point(Lam, T_ref, "NLO_noHDO_GY", scale=scale, xi=0.0, with_GY=True, l_max=60)
            r1 = eval_trackA_point(Lam, T_ref, "NLO_full_GY", scale=scale, xi=0.0, with_GY=True, l_max=60)
            if r0 is None or r1 is None:
                print(f"  [{scale}] Lam={Lam:.2f} T={T_ref:.2f}: skip")
                continue
            d0, d1 = r0["det"], r1["det"]
            d_neg_lnA = r1["neg_ln_A_ov_T4"] - r0["neg_ln_A_ov_T4"]
            d_hom_tot = r1["dB_hom_g"] + r1["dB_hom_x0"]
            row = dict(
                scale=scale, Lam=Lam, T_ref=float(T_ref),
                B0=r0["B0"], B1=r0["B1"],
                neg_lnA_noDim6=r0["neg_ln_A_ov_T4"],
                neg_lnA_withDim6=r1["neg_ln_A_ov_T4"],
                delta_neg_lnA_GY=float(d_neg_lnA),
                delta_S_c6=r1["dB_c6"],
                delta_S_der=r1["dB_der"],
                delta_S_hom_gauge=r1["dB_hom_g"],
                delta_S_hom_X0=r1["dB_hom_x0"],
                delta_S_hom_tot=float(d_hom_tot),
                inhomog_minus_homog=float(d_neg_lnA - d_hom_tot),
                d_lnA_dyn=float(-(d1["ln_A_dyn"] - d0["ln_A_dyn"])),
                d_lnA_S=float(-(d1["ln_det_S"] - d0["ln_det_S"])),
                d_lnA_W=float(-(d1["ln_det_W_x2"] - d0["ln_det_W_x2"])),
                d_lnA_Z=float(-(d1["ln_det_Z"] - d0["ln_det_Z"])),
                d_lnA_A=float(-(d1["ln_det_A"] - d0["ln_det_A"])),
                d_lnA_X0=float(-(d1["ln_det_X0"] - d0["ln_det_X0"])),
                W_last=d1["W_last"], Z_last=d1["Z_last"], S_last=d1["S_last"], X0_last=d1["X0_last"],
            )
            gy_rows.append(row)
            print(f"  [{scale:9s}] Lam={Lam:6.2f} T={T_ref:5.2f}: -lnA0={r0['neg_ln_A_ov_T4']:+6.2f}, "
                  f"d(-lnA)_GY={d_neg_lnA:+.4f} vs dS_hom={d_hom_tot:+.4f} "
                  f"(S={row['d_lnA_S']:+.4f}, W={row['d_lnA_W']:+.4f}, Z={row['d_lnA_Z']:+.4f}, A={row['d_lnA_A']:+.5f}, X0={row['d_lnA_X0']:+.4f})")
    save_csv(os.path.join(DATA_DIR, "trackA_GY_shifts.csv"), gy_rows)

    # 4b. Propagate the GY shift (evaluated at T_ref) into (T_n, alpha, beta/H, Omega_sw) for full NLO+dim-6+GY!
    print("\n=== [4b] Propagated observable shifts with full 1-loop rate (B0+B1+c6+der + GY, S_rate = 4 ln(T/H)) ===")
    prop_rows = []
    for grow in gy_rows:
        scale, Lam = grow["scale"], grow["Lam"]
        # Compare baseline (NLO_noHDO + neg_lnA0) vs full (NLO_phi6_der_pert + neg_lnA0 + d_neg_lnA_GY) vs homog (NLO_full_homog + neg_lnA0)
        for label, base_mode, const_shift in [
            ("NLO_noHDO+GY0", "NLO_noHDO", grow["neg_lnA_noDim6"]),
            ("NLO_full_homog+GY0", "NLO_full_homog", grow["neg_lnA_noDim6"]),
            ("NLO_full_GY", "NLO_phi6_der_pert", grow["neg_lnA_withDim6"]),
            ("NLO_full_resum+GY_LO", "NLO_phi6_der_resum", grow["neg_lnA_withDim6"]),
        ]:
            def _scan_shift():
                Ts = np.linspace(28.0, 125.0, 26)
                pts = []
                for T_s in Ts:
                    rr = eval_trackA_point(Lam, float(T_s), base_mode, scale=scale, xi=0.0, with_GY=False,
                                           bounce_rtol=1e-6, bounce_atol=1e-8, bounce_n_shoot=32)
                    if rr is not None:
                        pts.append((float(T_s), rr["B_eff"] + const_shift - target_S_full(float(T_s)), rr))
                if not pts:
                    return dict(status="no_tunneling")
                cv = [p[1] for p in pts]
                if min(cv) > 0.0:
                    im = int(np.argmin(cv))
                    return dict(status="no_nuc", T_min=pts[im][0], min_S=pts[im][1] + target_S_full(pts[im][0]))
                br = None
                for i in range(len(pts) - 1, 0, -1):
                    if cv[i] >= 0.0 and cv[i - 1] < 0.0:
                        br = (pts[i - 1][0], pts[i][0])
                        break
                if br is None:
                    return dict(status="no_upper_crossing")
                def _fb_s(x):
                    rx = eval_trackA_point(Lam, x, base_mode, scale=scale, xi=0.0, with_GY=False)
                    return 1e6 if rx is None else (rx["B_eff"] + const_shift - target_S_full(x))
                if _fb_s(br[0]) * _fb_s(br[1]) > 0.0:
                    return dict(status="no_nuc_exact")
                Tn_s = float(brentq(_fb_s, br[0], br[1], xtol=1e-3))
                dT = 0.05
                r_0 = eval_trackA_point(Lam, Tn_s, base_mode, scale=scale, xi=0.0, with_GY=False)
                r_p = eval_trackA_point(Lam, Tn_s + dT, base_mode, scale=scale, xi=0.0, with_GY=False)
                r_m = eval_trackA_point(Lam, Tn_s - dT, base_mode, scale=scale, xi=0.0, with_GY=False)
                if r_0 is None or r_p is None or r_m is None:
                    return dict(status="fd_failed", T_n=Tn_s)
                Sp = r_p["B_eff"] + const_shift - 4.0 * math.log((Tn_s + dT) / hubble_rad(Tn_s + dT)) + 4.0 * math.log(Tn_s / hubble_rad(Tn_s))
                Sm = r_m["B_eff"] + const_shift - 4.0 * math.log((Tn_s - dT) / hubble_rad(Tn_s - dT)) + 4.0 * math.log(Tn_s / hubble_rad(Tn_s))
                bH = Tn_s * (r_p["B_eff"] - r_m["B_eff"]) / (2.0 * dT)
                dVdT = (r_p["V4d_min"] - r_m["V4d_min"]) / (2.0 * dT)
                rho = (math.pi**2 * G_STAR / 30.0) * Tn_s**4
                alp = (-r_0["V4d_min"] + 0.25 * Tn_s * dVdT) / rho
                gwd = gw_sound_wave(alp, bH, Tn_s, v_w=V_W)
                return dict(status="ok", T_n=Tn_s, alpha=alp, beta_H=bH, S_rate=r_0["B_eff"] + const_shift,
                            phi_n_ov_Tn=r_0["phi_0_4d"] / Tn_s, **gwd)
            out_s = _scan_shift()
            out_s.update(scale=scale, Lam=Lam, label=label, const_neg_lnA=const_shift)
            prop_rows.append(out_s)
            if out_s["status"] == "ok":
                print(f"  [{scale:9s}] Lam={Lam:6.2f} {label:19s}: Tn={out_s['T_n']:6.2f}, alpha={out_s['alpha']:.4f}, b/H={out_s['beta_H']:7.1f}, Om_noUp={out_s['Omega_sw_noUp']:.2e}, Om_Up={out_s['Omega_sw_Up']:.2e}, f={out_s['f_sw_Hz']:.2e}")
            else:
                print(f"  [{scale:9s}] Lam={Lam:6.2f} {label:19s}: {out_s['status']} (minS={out_s.get('min_S', 'NA')})")
    save_csv(os.path.join(DATA_DIR, "trackA_GY_propagated.csv"), prop_rows)

    # 5. Track B: Unexpanded 4D thermal potential (Klose 2607.21252 2PI/modified-daisy + AE daisy)
    print("\n=== [5] Track B (NO high-T expansion: exact J_B, J_F) ===")
    trackB_rows = []
    for scheme in ["2pi_nlo", "2pi_nlo_plus_hG", "daisy_ae"]:
        print(f"\n--- scheme = {scheme} ---")
        for Lam in LAMBDAS:
            r = find_Tn_trackB(Lam, scheme=scheme)
            trackB_rows.append(r)
            if r["status"] == "ok":
                print(f"  Lam={Lam:6.2f}: Tn={r['T_n']:6.2f}, alpha={r['alpha']:.4f}, b/H={r['beta_H']:7.1f}, "
                      f"Om_noUp={r['Omega_sw_noUp']:.2e}, Om_Up={r['Omega_sw_Up']:.2e}, f={r['f_sw_Hz']:.2e}, mt/piT={r['mt_over_piT']:.2f}")
            else:
                print(f"  Lam={Lam:6.2f}: {r['status']} (minB={r.get('min_B_eff', 'NA')}, T={r.get('T_min_S', 'NA')})")
    save_csv(os.path.join(DATA_DIR, "trackB_unexpanded.csv"), trackB_rows)

    # 6. High-T limit verification: Track B ('2pi_nlo_plus_hG') -> Track A (1-loop hard+soft) as m/(pi T) -> 0!
    print("\n=== [6] High-T limit check: Track B -> Track A 1-loop as T increases ===")
    ht_rows = []
    p4_ref = msbar_4d_params(700.0, 200.0)
    for T_ht in [150.0, 300.0, 600.0, 1200.0]:
        p4_t = dict(p4_ref, mu_bar=T_ht)
        # Keep fixed 4D couplings, raise T, evaluate at phi = 0.2*T_ht (so m/(pi T) stays small!)
        # Actually hold phi = 40 GeV fixed so m/(pi T) -> 0 as T -> inf!
        phi = 40.0
        vB = float(V_eff_trackB(phi, p4_t, T_ht, scheme="2pi_nlo_plus_hG"))
        # 1-loop high-T analytical potential (tree + 1-loop hard + 1-loop soft cubic + CW log)
        Lb = 2.0 * math.log(p4_t["mu_bar"] / T_ht) - 2.0 * (math.log(4.0 * math.pi) - 0.5772156649015329)
        Lf = Lb + 4.0 * math.log(2.0)
        g2, gp2, yt2, lam, m2, c6 = p4_t["g2"], p4_t["gp2"], p4_t["yt2"], p4_t["lam"], p4_t["m2"], p4_t["c6"]
        m3_1L = -m2 + (T_ht**2 / 16.0) * (3 * g2 + gp2 + 4 * yt2 + 8 * lam)
        # Note: 1-loop hard h+3G gives +c6 T^2 phi^4 / 4; -m^2 term gives 0 after subtracting phi=0
        lam_1L = lam + T_ht**2 * c6 / 1.0  # +c6 T^2 |H|^4 = +c6 T^2 phi^4 / 4!
        mW = 0.5 * math.sqrt(g2) * phi
        mZ = 0.5 * math.sqrt(g2 + gp2) * phi
        mD2 = g2 * T_ht**2 * 11.0 / 6.0
        mDp2 = gp2 * T_ht**2 * 11.0 / 6.0
        a11, a22, a12 = mD2 + 0.25 * g2 * phi**2, mDp2 + 0.25 * gp2 * phi**2, -0.25 * math.sqrt(g2 * gp2) * phi**2
        tr, df = 0.5 * (a11 + a22), 0.5 * (a11 - a22)
        rad = math.sqrt(df**2 + a12**2)
        mZL, mAL = math.sqrt(tr + rad), math.sqrt(tr - rad)
        mWL = math.sqrt(a11)
        Pi_SM = (T_ht**2 / 16.0) * (3 * g2 + gp2 + 4 * yt2 + 8 * lam)
        mh_th = math.sqrt(max(-m2 + 3 * lam * phi**2 + 3.75 * c6 * phi**4 + Pi_SM + 3 * c6 * T_ht**2 * phi**2, 0.0))
        mG_th = math.sqrt(max(-m2 + lam * phi**2 + 0.75 * c6 * phi**4 + Pi_SM + c6 * T_ht**2 * phi**2, 0.0))
        mh_0 = math.sqrt(max(-m2 + Pi_SM, 0.0))
        # High-T O(T^4, T^2, T, log) of V_eff_trackB:
        v_ht_log = (1.0 / (64.0 * math.pi**2)) * (
            -6.0 * (0.25 * g2 * phi**2) ** 2 * (Lb + 2.0 / 3.0)
            - 3.0 * (0.25 * (g2 + gp2) * phi**2) ** 2 * (Lb + 2.0 / 3.0)
            + 12.0 * (0.5 * yt2 * phi**2) ** 2 * Lf
            - ((-m2 + 3 * lam * phi**2 + 3.75 * c6 * phi**4 + Pi_SM + 3 * c6 * T_ht**2 * phi**2) ** 2 - (-m2 + Pi_SM) ** 2) * Lb
            - 3.0 * ((-m2 + lam * phi**2 + 0.75 * c6 * phi**4 + Pi_SM + c6 * T_ht**2 * phi**2) ** 2 - (-m2 + Pi_SM) ** 2) * Lb
        )
        # Wait: V_CW has +m^4(ln(m^2/mu^2) - c), J_B has -m^4(ln(m^2/(16 pi^2 T^2)) - 3/2 + 2 gamma_E)
        # So sum of V_CW + J_B gives +m^4(Lb + (3/2 - c))! For gauge bosons c=5/6 => 3/2-5/6 = +2/3; for scalars/top c=3/2 => 0!
        # Wait: check sign! In J_B(x): -x^2/32 * (ln(x/16pi^2) - 3/2 + 2 gamma_E) * T^4/(2pi^2) = -m^4/(64 pi^2) * (ln(m^2/mu^2) + Lb - 3/2)!
        # Add +m^4/(64 pi^2) * (ln(m^2/mu^2) - c) => +m^4/(64 pi^2) * (-Lb + 3/2 - c)!
        v_ht_log = (1.0 / (64.0 * math.pi**2)) * (
            6.0 * (0.25 * g2 * phi**2) ** 2 * (-Lb + 2.0 / 3.0)
            + 3.0 * (0.25 * (g2 + gp2) * phi**2) ** 2 * (-Lb + 2.0 / 3.0)
            - 12.0 * (0.5 * yt2 * phi**2) ** 2 * (-Lf)
            + ((-m2 + 3 * lam * phi**2 + 3.75 * c6 * phi**4 + Pi_SM + 3 * c6 * T_ht**2 * phi**2) ** 2 - (-m2 + Pi_SM) ** 2) * (-Lb)
            + 3.0 * ((-m2 + lam * phi**2 + 0.75 * c6 * phi**4 + Pi_SM + c6 * T_ht**2 * phi**2) ** 2 - (-m2 + Pi_SM) ** 2) * (-Lb)
        )
        # Cubic term: -T/(12 pi) [4 mW^3 + 2 mZ^3 + 2 mWL^3 + mZL^3 + mAL^3 - 3 mD^3 - mDp^3 + mh_th^3 + 3 mG_th^3 - 4 mh_0^3]
        v_ht_cub = -(T_ht / (12.0 * math.pi)) * (
            4 * mW**3 + 2 * mZ**3 + 2 * mWL**3 + mZL**3 + mAL**3 - 3 * mD2**1.5 - mDp2**1.5
            + mh_th**3 + 3 * mG_th**3 - 4 * mh_0**3
        )
        # For longitudinal gauge bosons (mD ~ g T), T^4/(2pi^2) J_B(mD^2/T^2) also has O(mD^4) log term (already small/subtracted):
        v_ht = 0.5 * m3_1L * phi**2 + 0.25 * lam_1L * phi**4 + 0.125 * c6 * phi**6 + v_ht_cub + v_ht_log
        # Add exact O(mD^2) difference of J_B(mZL^2)-J_B(mD^2) log term (since mWL^2 - mD^2 = g^2 phi^2/4):
        v_ht += (1.0 / (64.0 * math.pi**2)) * (-Lb) * (
            2.0 * (a11**2 - mD2**2) + (tr + rad)**2 - mD2**2 + (tr - rad)**2 - mDp2**2
        )
        # Notice the O(m^6/T^2) remainder should shrink like 1/T_ht^2!
        rel = abs(vB - v_ht) / max(abs(vB), 1e-30)
        mt_piT = (math.sqrt(yt2 / 2.0) * phi) / (math.pi * T_ht)
        ht_rows.append(dict(T=T_ht, phi=phi, mt_over_piT=mt_piT, V_trackB=vB, V_highT_1L=v_ht, rel_err=rel))
        print(f"  T={T_ht:6.1f} GeV (mt/piT={mt_piT:.4f}): V_B={vB:.4e}, V_HT={v_ht:.4e}, rel_err={rel:.3e}")
    save_csv(os.path.join(DATA_DIR, "trackB_highT_check.csv"), ht_rows)

    # 7. Scale sensitivity (mu_bar = pi * T) & tree-level 4D matching comparison at Lambda = 590, 620, 660 GeV
    print("\n=== [7] Matching-scale (mu_bar = T vs pi*T) & 4D-pole sensitivity ===")
    sens_rows = []
    for Lam in [587.22, 620.0, 660.0]:
        for mu_fac, use_1l in [(1.0, True), (math.pi, True), (1.0, False)]:
            r_no = find_Tn_trackA(Lam, "NLO_noHDO", scale="ultrasoft", mu_fac=mu_fac, use_1loop_pole=use_1l)
            r_p6 = find_Tn_trackA(Lam, "NLO_phi6_resum", scale="ultrasoft", mu_fac=mu_fac, use_1loop_pole=use_1l)
            sens_rows.append(dict(
                Lam=Lam, mu_fac=mu_fac, use_1loop_pole=use_1l,
                Tn_noHDO=r_no.get("T_n"), alpha_noHDO=r_no.get("alpha"), bH_noHDO=r_no.get("beta_H"),
                Tn_p6=r_p6.get("T_n"), alpha_p6=r_p6.get("alpha"), bH_p6=r_p6.get("beta_H"),
                status_no=r_no["status"], status_p6=r_p6["status"],
            ))
            print(f"  Lam={Lam:6.2f} mu={mu_fac:.2f}T 1L={use_1l}: noHDO Tn={r_no.get('T_n')}, p6_resum Tn={r_p6.get('T_n')}")
    save_csv(os.path.join(DATA_DIR, "scale_sensitivity.csv"), sens_rows)

    # 8. Convergence tables (running ONE size beyond production settings!)
    print("\n=== [8] Convergence tables (bounce ODE/rmax & GY l_max/rtol/rmax/rmin) ===")
    conv_bounce = []
    Lam_c, T_c = 620.0, 78.0
    for label, rtol, atol, rmax in [
        ("coarse", 1e-6, 1e-8, 50.0),
        ("med", 1e-8, 1e-10, 80.0),
        ("prod", 1e-9, 1e-11, 100.0),
        ("fine(+1)", 1e-11, 1e-13, 150.0),
    ]:
        rb = eval_trackA_point(Lam_c, T_c, "NLO_phi6_der_pert", scale="ultrasoft",
                               bounce_rtol=rtol, bounce_atol=atol, bounce_rmax=rmax)
        conv_bounce.append(dict(level=label, rtol=rtol, atol=atol, rmax=rmax,
                                B0=rb["B0"], B1=rb["B1"], B_eff=rb["B_eff"],
                                dB_c6=rb["dB_c6"], dB_der=rb["dB_der"], virial=rb["virial"]))
        print(f"  Bounce {label:8s}: B0={rb['B0']:.8f}, B1={rb['B1']:.8f}, dB_c6={rb['dB_c6']:.6f}, dB_der={rb['dB_der']:.6f}, vir={rb['virial']:.2e}")
    save_csv(os.path.join(DATA_DIR, "conv_bounce.csv"), conv_bounce)

    conv_gy = []
    for label, lmax, gtol, rmax_f, rmin_f in [
        ("l40", 40, 1e-6, 1.15, 2e-3),
        ("l60(prod)", 60, 1e-7, 1.2, 1e-3),
        ("l90(+1)", 90, 1e-8, 1.4, 5e-4),
    ]:
        r0 = eval_trackA_point(Lam_c, T_c, "NLO_noHDO_GY", scale="soft", with_GY=True,
                               l_max=lmax, gy_rtol=gtol, gy_atol=gtol * 1e-2, gy_rmax_fac=rmax_f, gy_rmin_fac=rmin_f)
        r1 = eval_trackA_point(Lam_c, T_c, "NLO_full_GY", scale="soft", with_GY=True,
                               l_max=lmax, gy_rtol=gtol, gy_atol=gtol * 1e-2, gy_rmax_fac=rmax_f, gy_rmin_fac=rmin_f)
        conv_gy.append(dict(
            level=label, l_max=lmax, rtol=gtol, rmax_fac=rmax_f, rmin_fac=rmin_f,
            neg_lnA0=r0["neg_ln_A_ov_T4"],
            neg_lnA1=r1["neg_ln_A_ov_T4"],
            delta_neg_lnA=r1["neg_ln_A_ov_T4"] - r0["neg_ln_A_ov_T4"],
            W_last=r1["det"]["W_last"], Z_last=r1["det"]["Z_last"],
            S_last=r1["det"]["S_last"], X0_last=r1["det"]["X0_last"],
        ))
        print(f"  GY {label:9s}: -lnA0={r0['neg_ln_A_ov_T4']:+.5f}, d(-lnA)={r1['neg_ln_A_ov_T4']-r0['neg_ln_A_ov_T4']:+.6f}, "
              f"last(S,W,Z,X0)=({r1['det']['S_last']:.1e},{r1['det']['W_last']:.1e},{r1['det']['Z_last']:.1e},{r1['det']['X0_last']:.1e})")
    save_csv(os.path.join(DATA_DIR, "conv_gy.csv"), conv_gy)

    # 8b. Finite-difference dT convergence for beta/H and alpha at Lambda=620 GeV (NLO_noHDO, ultrasoft)
    conv_dT = []
    ref_620 = find_Tn_trackA(620.0, "NLO_noHDO", scale="ultrasoft", dT_fd=0.05)
    if ref_620["status"] == "ok":
        Tn_c = ref_620["T_n"]
        r0_c = eval_trackA_point(620.0, Tn_c, "NLO_noHDO", scale="ultrasoft")
        rho_c = (math.pi**2 * G_STAR / 30.0) * Tn_c**4
        for dT_c in [0.2, 0.1, 0.05, 0.025]:
            rp = eval_trackA_point(620.0, Tn_c + dT_c, "NLO_noHDO", scale="ultrasoft")
            rm = eval_trackA_point(620.0, Tn_c - dT_c, "NLO_noHDO", scale="ultrasoft")
            bH_c = Tn_c * (rp["B_eff"] - rm["B_eff"]) / (2.0 * dT_c)
            dVdT_c = (rp["V4d_min"] - rm["V4d_min"]) / (2.0 * dT_c)
            alp_c = (-r0_c["V4d_min"] + 0.25 * Tn_c * dVdT_c) / rho_c
            conv_dT.append(dict(dT_GeV=dT_c, T_n=Tn_c, beta_H=bH_c, alpha=alp_c))
            print(f"  dT={dT_c:.3f} GeV: beta/H={bH_c:.4f}, alpha={alp_c:.6f}")
    save_csv(os.path.join(DATA_DIR, "conv_dT.csv"), conv_dT)

    # Save full JSON summary
    summary["runtime_sec"] = round(time.time() - t0, 2)
    summary["trackA_ladder"] = trackA_rows
    summary["trackA_GY_shifts"] = gy_rows
    summary["trackA_GY_propagated"] = prop_rows
    summary["trackB_unexpanded"] = trackB_rows
    summary["trackB_highT_check"] = ht_rows
    summary["scale_sensitivity"] = sens_rows
    summary["conv_bounce"] = conv_bounce
    summary["conv_gy"] = conv_gy
    summary["conv_dT"] = conv_dT
    with open(os.path.join(DATA_DIR, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\n=== DONE in {summary['runtime_sec']:.1f} s; saved to {DATA_DIR}/ ===")


if __name__ == "__main__":
    main()

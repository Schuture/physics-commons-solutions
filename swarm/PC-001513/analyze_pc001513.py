#!/usr/bin/env python3
"""PC-001513 (partial): 1D steady-state Burrows-Goshy (1993) accretion-shock
and gain-layer hydrodynamics coupled self-consistently to multi-angle,
multi-energy FFC subgrid prescriptions.

Compares:
  - none          : no flavor conversion (baseline BG93)
  - akaho_bgk_3f  : Akaho et al. (2026, arXiv:2601.08269 Eqs. 1-5), 3f energy-indep BGK
  - ect_box_2f    : Xiong & Wu (2026, arXiv:2608.07773 Eq. 25), 2f energy-indep box ECT
  - ect_power_2f  : Xiong & Wu (2026, arXiv:2608.07773 Eq. 24), 2f energy-indep power-1/2 ECT
  - gt26_edep_2f  : Goimil-Garcia & Tamborra (2026, arXiv:2608.06464 Eqs. 14-15) flat low-E 2f
  - gt26_edep_3f  : 3-flavor flat low-E global-ELN analog (collapses identically to akaho_bgk_3f)
  - gt26_fd_2f    : crossing-scaled GT26 Eqs. (14)-(15), (17)-(20) smooth Fermi-Dirac low-E 2f
  - swap_tail_3f  : near-complete high-E swap ceiling (R_high = 0.05)

Primary outputs quantify BG93 critical-luminosity shifts Delta L_crit / L_crit directly
as a function of the source spectral ratios (L_{nu_x}/L_{nu_e}, <E_{nu_x}>/<E_{nu_e}>),
inner boundary condition (rho(R_nu) = 1e11 g/cm^3 vs tau_{nu_e}(R_nu) = 2/3), minor
crossing-sector angular weight W_min (baseline W_min = 0.35, varied over 0.10-0.70),
onset radius r_FFC, and crossing depth A/B, anchored against 33 angle-averaged 3D Fornax
snapshots (9M, 10M, 12M, 13M, 14M, 15M, 19M, 25M, 60M; Burrows et al. 2020; Vartanyan et al.
2019b). Also includes explicit L_x/L_e sensitivity sweeps at fixed Mdot, fixed-spectra
Mdot-invariance checks across BCs and r_FFC, W_min threshold/sign/Fornax sensitivity sweeps,
and the 5-point illustrative spectral trajectory.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import math
import os
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize_scalar

import physics_bg as pb

SCHEMES = [
    "none", "akaho_bgk_3f", "ect_box_2f", "ect_power_2f",
    "gt26_edep_2f", "gt26_edep_3f", "gt26_fd_2f", "swap_tail_3f",
]
SCHEME_LABELS = {
    "none": "No FFC",
    "akaho_bgk_3f": "Akaho+26 3f BGK (E-indep)",
    "ect_box_2f": "Xiong+26 2f ECT-box (E-indep)",
    "ect_power_2f": "Xiong+26 2f ECT-pow1/2 (E-indep)",
    "gt26_edep_2f": "GT26 Eq.15 2f (flat low-E)",
    "gt26_edep_3f": "GT26 3f (flat low-E = BGK)",
    "gt26_fd_2f": "GT26 2f (FD F(E,T_eff))",
    "swap_tail_3f": "High-E swap 3f (R_hi=0.05)",
}


def build_source_spectra(E, wE, L_e, L_eb, L_x, E_e, E_eb, E_x, alpha_e=2.3, alpha_eb=2.3, alpha_x=2.3):
    """Build normalized source number-flux distributions s_alpha(E) [s^-1 MeV^-1]
    such that int E * s_alpha(E) dE = L_alpha / MEV_TO_ERG (L_alpha in erg/s, single species).
    """
    def _one(L, Em, a):
        raw = pb.pinched_number_spectrum(E, L, Em, alpha_pinch=a)
        norm = float(np.sum(wE * E * raw)) * pb.MEV_TO_ERG
        return raw * (L / max(norm, 1e-99))
    return _one(L_e, E_e, alpha_e), _one(L_eb, E_eb, alpha_eb), _one(L_x, E_x, alpha_x)


def eval_gt26_fd_unscaled(s_e, s_eb, s_x, E, wE, T_nue_eff, eth_factor=5.4, Ye=0.5):
    """Literal isotropic (unscaled r_eff=1) 2608.06464v2 Eqs. (14)-(15), (17)-(20) diagnostic."""
    n_e = float(np.sum(wE * s_e))
    n_eb = float(np.sum(wE * s_eb))
    n_x = float(np.sum(wE * s_x))
    n_norm = max(n_e + n_x, 1e-30)
    ne_f = n_e / n_norm
    neb_f = n_eb / n_norm
    R_eq15 = float(np.clip((1.0 / 3.0) * (1.0 + (1.0 - ne_f) / max(2.0 - (ne_f - neb_f), 1e-6)), 1.0 / 3.0, 0.5))
    E_th = eth_factor * T_nue_eff
    hi_E = E > E_th
    lo_E = ~hi_E
    s_eb1 = R_eq15 * s_eb + (1.0 - R_eq15) * s_x
    s_e_hi1 = R_eq15 * s_e[hi_E] + (1.0 - R_eq15) * s_x[hi_E]
    dN_eb = float(np.sum(wE * (s_eb1 - s_eb)))
    N_e_lo_t = n_e + dN_eb - float(np.sum(wE[hi_E] * s_e_hi1))
    S_th_hi = float(s_e_hi1[0]) if np.any(hi_E) else float(s_e[-1])
    E_lo, wE_lo = E[lo_E], wE[lo_E]

    def _sh(Tv):
        return (E_lo ** 2) / (np.exp(np.clip(E_lo / Tv, -500.0, 500.0)) + 1.0)

    def _res(Tv):
        sh = _sh(Tv)
        norm = float(np.sum(wE_lo * sh))
        sh_th = (E_th ** 2) / (math.exp(min(E_th / Tv, 500.0)) + 1.0)
        return N_e_lo_t * (sh_th / max(norm, 1e-300)) - S_th_hi

    f_lo, f_hi = _res(0.5), _res(15.0)
    if f_lo * f_hi <= 0.0:
        T_eff = float(brentq(_res, 0.5, 15.0, xtol=1e-8, rtol=1e-8))
    else:
        T_eff = 0.5 if abs(f_lo) < abs(f_hi) else 15.0
    F_lo = _sh(T_eff)
    F_lo /= max(float(np.sum(wE_lo * F_lo)), 1e-300)
    s_e1 = np.empty_like(s_e)
    s_e1[hi_E] = s_e_hi1
    s_e1[lo_E] = N_e_lo_t * F_lo
    s_x1 = s_x + (s_e - s_e1)
    min_Sx_rel = float(s_x1[lo_E].min() / max(float(s_x.max()), 1e-300))
    q0 = pb.specific_heating_per_gram(E, wE, s_e * E * pb.MEV_TO_ERG, s_eb * E * pb.MEV_TO_ERG, Ye=Ye, use_wm=True)
    q1 = pb.specific_heating_per_gram(E, wE, s_e1 * E * pb.MEV_TO_ERG, s_eb1 * E * pb.MEV_TO_ERG, Ye=Ye, use_wm=True)
    return 100.0 * (q1 / max(q0, 1e-99) - 1.0), R_eq15, min_Sx_rel


def eval_ffc_radial_factor(
    s_e, s_eb, s_x, E, wE, mu, wmu, scheme, crossing_AB, R_nu,
    T_nue_eff=4.0, eth_factor=5.4, W_min=0.35, minor_at_forward=True,
    energy_dep_focus=False, Ye=0.5,
):
    """Precompute post-FFC angle-integrated energy density spectrum c*u_E(E)
    normalized to reference radius r_ref = 1 cm (scaled by 1/(4 pi r^2 * flux_factor(r))
    inside BG93 so that at r = r_eval = 2 R_nu it equals exact c * u_E(r_eval)).
    """
    r_eval = 2.0 * R_nu
    mu0_cone = math.sqrt(max(0.0, 1.0 - (R_nu / r_eval) ** 2))
    mu_ref_0 = 0.5 * (1.0 + mu0_cone)
    N_e = float(np.sum(wE * s_e))
    N_eb = float(np.sum(wE * s_eb))
    g_e, g_eb, g_x, cmeta = pb.build_crossing_angular_profiles(
        mu, wmu, R_nu, r_eval, N_e, N_eb, crossing_AB,
        W_min_target=W_min, minor_at_forward=minor_at_forward,
        E=E, E_ref=12.0, energy_dep_focus=energy_dep_focus,
    )
    if g_e.ndim == 2:
        mu_avg_e = np.sum(wmu[None, :] * mu[None, :] * g_e, axis=1, keepdims=True)
        mu_avg_eb = np.sum(wmu[None, :] * mu[None, :] * g_eb, axis=1, keepdims=True)
        mu_avg_x = np.sum(wmu[None, :] * mu[None, :] * g_x, axis=1, keepdims=True)
        f_e0 = s_e[:, None] * g_e / np.maximum(mu_avg_e, 1e-30)
        f_eb0 = s_eb[:, None] * g_eb / np.maximum(mu_avg_eb, 1e-30)
        f_x0 = s_x[:, None] * g_x / np.maximum(mu_avg_x, 1e-30)
    else:
        mu_avg_e = float(np.sum(wmu * mu * g_e))
        mu_avg_eb = float(np.sum(wmu * mu * g_eb))
        mu_avg_x = float(np.sum(wmu * mu * g_x))
        f_e0 = s_e[:, None] * (g_e / max(mu_avg_e, 1e-30))[None, :]
        f_eb0 = s_eb[:, None] * (g_eb / max(mu_avg_eb, 1e-30))[None, :]
        f_x0 = s_x[:, None] * (g_x / max(mu_avg_x, 1e-30))[None, :]
    f_xb0 = f_x0.copy()

    fe1, feb1, fx1, fxb1, info = pb.apply_ffc_prescription(
        f_e0, f_eb0, f_x0, f_xb0, E, wE, mu, wmu, scheme,
        T_nue_eff=T_nue_eff, eth_factor=eth_factor,
    )
    is_3f = scheme in ("akaho_bgk_3f", "gt26_edep_3f", "swap_tail_3f")
    cons = pb.check_conservation(f_e0, f_eb0, f_x0, f_xb0, fe1, feb1, fx1, fxb1, E, wE, wmu, is_3f=is_3f)
    if scheme != "gt26_fd_2f":
        assert cons["rel_N_err"] < 1e-11 and cons["rel_U_err"] < 1e-11 and cons["rel_ELN_err"] < 1e-11 and cons["min_f"] >= -1e-14, (
            f"Conservation failure in {scheme} (AB={crossing_AB}): {cons}"
        )
    else:
        assert cons["rel_N_err"] < 1e-11 and cons["rel_U_err"] < 1e-11 and cons["rel_ELN_err"] < 1e-11 and float(fe1.min()) >= -1e-14 and float(feb1.min()) >= -1e-14, (
            f"Conservation failure in {scheme} (AB={crossing_AB}): {cons}"
        )
    if scheme in ("gt26_edep_2f", "gt26_edep_3f", "swap_tail_3f", "gt26_fd_2f") and info.get("has_crossing", False) and not info.get("fallback", False):
        assert abs(info["P_e_hi_min"] - info["eta_minor"]) < 1e-12, f"High-E sector inverted in {scheme}: {info}"

    u_e_norm = np.sum(wmu[None, :] * fe1, axis=1) * E * pb.MEV_TO_ERG * mu_ref_0
    u_eb_norm = np.sum(wmu[None, :] * feb1, axis=1) * E * pb.MEV_TO_ERG * mu_ref_0
    u_e0 = np.sum(wmu[None, :] * f_e0, axis=1) * E * pb.MEV_TO_ERG * mu_ref_0
    u_eb0 = np.sum(wmu[None, :] * f_eb0, axis=1) * E * pb.MEV_TO_ERG * mu_ref_0

    def _obs(f):
        s_obs = np.sum(wmu[None, :] * mu[None, :] * f, axis=1)
        N = float(np.sum(wE * s_obs))
        L = float(np.sum(wE * E * s_obs)) * pb.MEV_TO_ERG
        E2 = float(np.sum(wE * E * E * s_obs))
        Em = L / max(N * pb.MEV_TO_ERG, 1e-99)
        Erms = math.sqrt(max(E2 / max(N, 1e-99), 0.0))
        return L, Em, Erms

    L_e_o, Em_e_o, Er_e_o = _obs(fe1)
    L_eb_o, Em_eb_o, Er_eb_o = _obs(feb1)
    L_x_o, Em_x_o, Er_x_o = _obs(fx1)
    q_ratio_1pt = (
        pb.specific_heating_per_gram(E, wE, u_e_norm, u_eb_norm, Ye=Ye, use_wm=True)
        / max(pb.specific_heating_per_gram(E, wE, u_e0, u_eb0, Ye=Ye, use_wm=True), 1e-99)
    )
    sig_e = pb.sigma_cc(E, "nue", use_wm=True)
    kap0 = (1.0 - Ye) / pb.M_U_G * float(np.sum(wE * u_e0 * sig_e)) / max(float(np.sum(wE * u_e0)), 1e-99)
    kap1 = (1.0 - Ye) / pb.M_U_G * float(np.sum(wE * u_e_norm * sig_e)) / max(float(np.sum(wE * u_e_norm)), 1e-99)
    return {
        "u_e_norm": u_e_norm,
        "u_eb_norm": u_eb_norm,
        "u_e0_norm": u_e0,
        "u_eb0_norm": u_eb0,
        "q_heat_ratio": float(q_ratio_1pt),
        "kap0": float(kap0),
        "kap1": float(kap1),
        "kap_ratio": float(kap1 / max(kap0, 1e-99)),
        "L_obs": (L_e_o, L_eb_o, L_x_o),
        "E_obs": (Em_e_o, Em_eb_o, Em_x_o),
        "Erms_obs": (Er_e_o, Er_eb_o, Er_x_o),
        "cons": cons,
        "info": info,
        "cmeta": {k: cmeta[k] for k in ("r_target", "r_actual", "capped", "W_min", "minor_at_forward")},
    }


def analytic_eindep_Lx_crit(E, wE, mu, wmu, R_nu, L_eb_ratio, E_e, E_eb, E_x, crossing_AB, W_min=0.35, minor_at_forward=True, Ye=0.5):
    """Exact closed-form (L_x / L_e)_crit for energy-independent BGK (akaho_bgk_3f)
    and ECT-box (ect_box_2f) on the exact crossing profile.
    """
    r_eval = 2.0 * R_nu
    s_e, s_eb, s_x1 = build_source_spectra(E, wE, 1.0, L_eb_ratio, 1.0, E_e, E_eb, E_x)
    N_e = float(np.sum(wE * s_e))
    N_eb = float(np.sum(wE * s_eb))
    g_e, g_eb, g_x, _ = pb.build_crossing_angular_profiles(
        mu, wmu, R_nu, r_eval, N_e, N_eb, crossing_AB, W_min_target=W_min, minor_at_forward=minor_at_forward
    )
    mu_e = float(np.sum(wmu * mu * g_e))
    mu_eb = float(np.sum(wmu * mu * g_eb))
    mu_x = float(np.sum(wmu * mu * g_x))
    G = (N_e * g_e / mu_e) - (N_eb * g_eb / mu_eb)
    pos, neg = G > 0.0, G < 0.0
    Ip = float(np.sum(wmu[pos] * G[pos]))
    In = float(abs(np.sum(wmu[neg] * G[neg])))
    is_min, is_maj = (neg, pos) if Ip >= In else (pos, neg)
    r_eff = min(Ip, In) / max(Ip, In, 1e-30)
    w_mix = np.where(is_min, 1.0, np.where(is_maj, r_eff, 0.0))
    we = float(np.sum(wmu * w_mix * g_e) / mu_e)
    web = float(np.sum(wmu * w_mix * g_eb) / mu_eb)
    wx = float(np.sum(wmu * w_mix * g_x) / mu_x)
    sig_e = pb.sigma_cc(E, "nue", use_wm=True)
    sig_eb = pb.sigma_cc(E, "nuebar", use_wm=True)
    Ke = float(np.sum(wE * s_e * E * sig_e))
    Keb = float(np.sum(wE * s_eb * E * sig_eb))
    Kxe = float(np.sum(wE * s_x1 * E * sig_e))
    Kxeb = float(np.sum(wE * s_x1 * E * sig_eb))
    num = (1.0 - Ye) * we * Ke + Ye * web * Keb
    den = wx * ((1.0 - Ye) * Kxe + Ye * Kxeb)
    return num / max(den, 1e-99)


def integrate_bg93_profile(
    Rs, M_pns, Mdot, R_nu, E, wE, ffc_pack, r_ffc_cm=None,
    n_r=400, Ye=0.5, dissoc_MeV=8.8, use_wm=True, smooth_width_cm=0.0,
    method="radau", rtol=1e-6, atol=1e-8,
):
    """Integrate 1D steady-state BG93 equations inward from Rs to R_nu in ln(r)."""
    rho2, v2_abs, P2, T2, rho1, v1_abs = pb.rankine_hugoniot_shock(Rs, M_pns, Mdot, dissoc_MeV_per_nuc=dissoc_MeV)

    scale_L = float(ffc_pack.get("scale_L", 1.0))
    q0_coeff = scale_L * ffc_pack["q0_coeff"] if "q0_coeff" in ffc_pack else pb.specific_heating_per_gram(E, wE, ffc_pack["u_e0_norm"], ffc_pack["u_eb0_norm"], Ye=Ye, use_wm=use_wm)
    q1_coeff = scale_L * ffc_pack["q1_coeff"] if "q1_coeff" in ffc_pack else pb.specific_heating_per_gram(E, wE, ffc_pack["u_e_norm"], ffc_pack["u_eb_norm"], Ye=Ye, use_wm=use_wm)
    if "kap0" in ffc_pack:
        kap0, kap1 = ffc_pack["kap0"], ffc_pack["kap1"]
    else:
        sig_e = pb.sigma_cc(E, "nue", use_wm=use_wm)
        L_e_0 = float(np.sum(wE * ffc_pack["u_e0_norm"]))
        L_e_1 = float(np.sum(wE * ffc_pack["u_e_norm"]))
        kap0 = (1.0 - Ye) / pb.M_U_G * float(np.sum(wE * ffc_pack["u_e0_norm"] * sig_e)) / max(L_e_0, 1e-99)
        kap1 = (1.0 - Ye) / pb.M_U_G * float(np.sum(wE * ffc_pack["u_e_norm"] * sig_e)) / max(L_e_1, 1e-99)

    def ffc_weight(r):
        if r_ffc_cm is None:
            return 1.0
        if smooth_width_cm <= 0.0:
            return 1.0 if r >= r_ffc_cm else 0.0
        return 0.5 * (1.0 + math.tanh((r - r_ffc_cm) / smooth_width_cm))

    def flux_factor(r):
        mu0 = math.sqrt(max(0.0, 1.0 - (R_nu / max(r, R_nu)) ** 2))
        return 0.5 * (1.0 + mu0)

    def eval_state(r, rho, T, wf_override=None):
        v_abs = Mdot / (4.0 * math.pi * r * r * rho)
        v = -v_abs
        P, eps, cs2, dP_drho, dP_dT, de_drho, de_dT = pb.eos_pressure_energy(rho, T, Ye=Ye)
        D = cs2 - v_abs * v_abs
        if D <= 1e-3 * cs2 or not math.isfinite(D):
            return None
        wf = ffc_weight(r) if wf_override is None else wf_override
        qc = (1.0 - wf) * q0_coeff + wf * q1_coeff
        qp = qc / (4.0 * math.pi * r * r * flux_factor(r))
        qm = pb.specific_cooling_per_gram_fast(T, Ye=Ye)
        qnet = qp - qm
        dlnrho_dlnr = r * (-pb.G_GRAV * M_pns / (r * r) + 2.0 * v_abs * v_abs / r - (dP_dT / (rho * de_dT)) * qnet / v) / D
        dT_dlnr = (1.0 / de_dT) * ((P / (rho * rho) - de_drho) * rho * dlnrho_dlnr + r * qnet / v)
        dlnT_dlnr = dT_dlnr / max(T, 1e-30)
        return (dlnrho_dlnr, dlnT_dlnr), qnet, qp, qm, wf, D / cs2

    if method == "radau":
        lr_eval = np.linspace(math.log(Rs), math.log(R_nu), max(n_r, 80))

        def _seg(lr_a, lr_b, y_init, wf_ov=None):
            def rhs(lr, y):
                if not (math.isfinite(y[0]) and math.isfinite(y[1]) and -20.0 < y[0] < 45.0 and -10.0 < y[1] < 10.0):
                    return [0.0, 0.0]
                out = eval_state(math.exp(lr), math.exp(y[0]), math.exp(y[1]), wf_override=wf_ov)
                if out is None:
                    return [0.0, 0.0]
                return [out[0][0], out[0][1]]
            sub_grid = lr_eval[(lr_eval <= lr_a) & (lr_eval >= lr_b)]
            if len(sub_grid) == 0 or sub_grid[0] < lr_a:
                sub_grid = np.concatenate([[lr_a], sub_grid])
            if sub_grid[-1] > lr_b:
                sub_grid = np.concatenate([sub_grid, [lr_b]])
            sol = solve_ivp(rhs, [lr_a, lr_b], y_init, method="Radau", t_eval=sub_grid, rtol=rtol, atol=atol)
            if not sol.success:
                return None
            return sol

        y0 = [math.log(rho2), math.log(T2)]
        if r_ffc_cm is not None and smooth_width_cm <= 0.0 and R_nu < r_ffc_cm < Rs:
            s1 = _seg(math.log(Rs), math.log(r_ffc_cm), y0, wf_ov=1.0)
            if s1 is None:
                return {"ok": False, "reason": "radau_seg1"}
            s2 = _seg(math.log(r_ffc_cm), math.log(R_nu), [float(s1.y[0, -1]), float(s1.y[1, -1])], wf_ov=0.0)
            if s2 is None:
                return {"ok": False, "reason": "radau_seg2"}
            lr_grid = np.concatenate([s1.t, s2.t[1:]])
            y_rho = np.concatenate([s1.y[0], s2.y[0, 1:]])
            y_T = np.concatenate([s1.y[1], s2.y[1, 1:]])
            wfs = np.concatenate([np.ones(len(s1.t)), np.zeros(len(s2.t) - 1)])
        else:
            s_all = _seg(math.log(Rs), math.log(R_nu), y0, wf_ov=None)
            if s_all is None:
                return {"ok": False, "reason": "radau"}
            lr_grid = s_all.t
            y_rho = s_all.y[0]
            y_T = s_all.y[1]
            wfs = np.array([ffc_weight(math.exp(float(x))) for x in lr_grid])
        if np.any(~np.isfinite(y_rho)) or np.any(~np.isfinite(y_T)) or np.max(y_rho) > math.log(1e18) or np.max(y_T) > math.log(80.0):
            return {"ok": False, "reason": "bounds"}
        rs = np.exp(lr_grid)
        rhos = np.exp(y_rho)
        Ts = np.exp(y_T)
        qnets = np.zeros(len(rs))
        min_mach_margin = 1.0
        for i in range(len(rs)):
            out = eval_state(float(rs[i]), float(rhos[i]), float(Ts[i]), wf_override=float(wfs[i]))
            if out is None:
                return {"ok": False, "reason": "sonic"}
            qnets[i] = out[1]
            min_mach_margin = min(min_mach_margin, out[5])
    else:
        lr_grid = np.linspace(math.log(Rs), math.log(R_nu), n_r)
        h = lr_grid[1] - lr_grid[0]
        rhos = np.zeros(n_r)
        Ts = np.zeros(n_r)
        qnets = np.zeros(n_r)
        wfs = np.zeros(n_r)
        rs = np.exp(lr_grid)
        y = np.array([math.log(rho2), math.log(T2)])
        min_mach_margin = 1.0
        for i in range(n_r):
            if not (-20.0 < y[0] < 45.0 and -10.0 < y[1] < 10.0):
                return {"ok": False, "reason": "bounds"}
            out0 = eval_state(float(rs[i]), math.exp(y[0]), math.exp(y[1]))
            if out0 is None:
                return {"ok": False, "reason": "sonic_or_nan"}
            k1 = np.array(out0[0])
            rhos[i], Ts[i], qnets[i], wfs[i] = math.exp(y[0]), math.exp(y[1]), out0[1], out0[4]
            min_mach_margin = min(min_mach_margin, out0[5])
            if i == n_r - 1:
                break
            ym = y + 0.5 * h * k1
            o2 = eval_state(math.exp(float(lr_grid[i]) + 0.5 * h), math.exp(ym[0]), math.exp(ym[1]))
            if o2 is None:
                return {"ok": False, "reason": "sonic_or_nan"}
            k2 = np.array(o2[0])
            ym2 = y + 0.5 * h * k2
            o3 = eval_state(math.exp(float(lr_grid[i]) + 0.5 * h), math.exp(ym2[0]), math.exp(ym2[1]))
            if o3 is None:
                return {"ok": False, "reason": "sonic_or_nan"}
            k3 = np.array(o3[0])
            ye_n = y + h * k3
            o4 = eval_state(math.exp(float(lr_grid[i]) + h), math.exp(ye_n[0]), math.exp(ye_n[1]))
            if o4 is None:
                return {"ok": False, "reason": "sonic_or_nan"}
            y = y + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + np.array(o4[0]))
            if y[0] > math.log(1e18) or y[1] > math.log(80.0) or y[1] < math.log(0.05):
                return {"ok": False, "reason": "bounds"}

    kaps = (1.0 - wfs) * kap0 + wfs * kap1
    tau_nue = float(np.trapezoid(rhos[::-1] * kaps[::-1], rs[::-1]))
    dm_shell = 4.0 * math.pi * (rs[::-1] ** 2) * rhos[::-1]
    Q_gain = float(np.trapezoid(np.maximum(qnets[::-1], 0.0) * dm_shell, rs[::-1]))
    Q_cool = float(np.trapezoid(np.maximum(-qnets[::-1], 0.0) * dm_shell, rs[::-1]))
    icool = int(np.argmin(qnets))
    outer_neg = np.where(qnets[: icool + 1] <= 0.0)[0]
    R_gain = float(rs[outer_neg[0]]) if len(outer_neg) > 0 else float(R_nu)
    return {
        "ok": True,
        "Rs": float(Rs),
        "rho_nu": float(rhos[-1]),
        "T_nu": float(Ts[-1]),
        "tau_nue": tau_nue,
        "R_gain": R_gain,
        "Q_gain_erg_s": Q_gain,
        "Q_cool_erg_s": Q_cool,
        "Q_net_erg_s": Q_gain - Q_cool,
        "min_mach_margin": float(min_mach_margin),
        "rs": rs,
        "rhos": rhos,
        "Ts": Ts,
        "qnets": qnets,
    }


def _integrate_bc_residual(
    Rs, M_pns, Mdot, R_nu, q0_coeff, q1_coeff, kap0, kap1,
    r_ffc_cm=None, n_r=300, bc_mode="rho_1e11", Ye=0.5, dissoc_MeV=8.8, rtol=1e-6, atol=1e-8,
):
    """Fast exact Radau IIA inner-BC residual evaluator (identical ODEs and EOS to
    integrate_bg93_profile, omitting the post-hoc qnet loop during root-finding).
    """
    rho2, _, _, T2, _, _ = pb.rankine_hugoniot_shock(Rs, M_pns, Mdot, dissoc_MeV_per_nuc=dissoc_MeV)
    GM = pb.G_GRAV * M_pns
    four_pi = 4.0 * math.pi
    g_eff_c = (11.0 / 4.0) * (math.pi ** 2 / 15.0) / (pb.HBAR_C ** 3)
    mu_inv = 1.0 / pb.M_U_G
    mev_erg = pb.MEV_TO_ERG
    if pb._COOL_TABLE is None:
        pb._init_cool_table()
    x0_c, x1_c, dx_c, imax_c, cem_c, cep_c = pb._COOL_TABLE
    inv_dx_c = 1.0 / dx_c

    def eval_rhs(r, rho, T, wf):
        v_abs = Mdot / (four_pi * r * r * rho)
        u_rp = g_eff_c * (T ** 4)
        P_rp = (u_rp / 3.0) * mev_erg
        P_b = (rho * mu_inv) * T * mev_erg
        P = P_b + P_rp
        dP_dT = (P_b + 4.0 * P_rp) / T
        dP_drho = P_b / rho
        de_dT = (1.5 * mu_inv + 4.0 * u_rp / (rho * T)) * mev_erg
        de_drho = -(u_rp / (rho * rho)) * mev_erg
        cs2 = dP_drho + (P / (rho * rho) - de_drho) * dP_dT / de_dT
        D = cs2 - v_abs * v_abs
        if D <= 1e-3 * cs2 or not math.isfinite(D):
            return None
        qc = (1.0 - wf) * q0_coeff + wf * q1_coeff
        rr = R_nu / (r if r > R_nu else R_nu)
        ff = 0.5 * (1.0 + math.sqrt(max(0.0, 1.0 - rr * rr)))
        qp = qc / (four_pi * r * r * ff)
        if T <= 0.02:
            qm = 0.0
        else:
            x = math.log(T)
            if x < x0_c or x > x1_c:
                qm = pb.specific_cooling_per_gram(T, Ye=Ye, use_wm=False)
            else:
                i = int((x - x0_c) * inv_dx_c)
                if i > imax_c:
                    i = imax_c
                u = x - (x0_c + i * dx_c)
                a0, a1, a2, a3 = cem_c[i]
                b0, b1, b2, b3 = cep_c[i]
                qm = Ye * math.exp(((a0 * u + a1) * u + a2) * u + a3) + (1.0 - Ye) * math.exp(((b0 * u + b1) * u + b2) * u + b3)
        qnet = qp - qm
        dlnrho = r * (-GM / (r * r) + 2.0 * v_abs * v_abs / r + (dP_dT / (rho * de_dT)) * qnet / v_abs) / D
        dT = (1.0 / de_dT) * ((P / (rho * rho) - de_drho) * rho * dlnrho - r * qnet / v_abs)
        return [dlnrho, dT / (T if T > 1e-30 else 1e-30)]

    lr_eval = np.linspace(math.log(Rs), math.log(R_nu), max(n_r, 80)) if bc_mode == "tau_23" else None

    def _seg(lr_a, lr_b, y_init, wf_ov):
        def rhs(lr, y):
            if not (math.isfinite(y[0]) and math.isfinite(y[1]) and -20.0 < y[0] < 45.0 and -10.0 < y[1] < 10.0):
                return [0.0, 0.0]
            out = eval_rhs(math.exp(lr), math.exp(y[0]), math.exp(y[1]), wf_ov)
            return out if out is not None else [0.0, 0.0]
        if lr_eval is not None:
            sub = lr_eval[(lr_eval <= lr_a) & (lr_eval >= lr_b)]
            if len(sub) == 0 or sub[0] < lr_a:
                sub = np.concatenate([[lr_a], sub])
            if sub[-1] > lr_b:
                sub = np.concatenate([sub, [lr_b]])
            sol = solve_ivp(rhs, [lr_a, lr_b], y_init, method="Radau", t_eval=sub, rtol=rtol, atol=atol)
        else:
            sol = solve_ivp(rhs, [lr_a, lr_b], y_init, method="Radau", rtol=rtol, atol=atol)
        return sol if sol.success else None

    y0 = [math.log(rho2), math.log(T2)]
    if r_ffc_cm is not None and R_nu < r_ffc_cm < Rs:
        s1 = _seg(math.log(Rs), math.log(r_ffc_cm), y0, 1.0)
        if s1 is None:
            return np.nan
        s2 = _seg(math.log(r_ffc_cm), math.log(R_nu), [float(s1.y[0, -1]), float(s1.y[1, -1])], 0.0)
        if s2 is None:
            return np.nan
        y_rho = np.concatenate([s1.y[0], s2.y[0, 1:]])
        y_T = np.concatenate([s1.y[1], s2.y[1, 1:]])
        lr_g = np.concatenate([s1.t, s2.t[1:]])
        wfs = np.concatenate([np.ones(len(s1.t)), np.zeros(len(s2.t) - 1)])
    else:
        wf_c = 1.0 if r_ffc_cm is None else (1.0 if Rs >= r_ffc_cm else 0.0)
        s = _seg(math.log(Rs), math.log(R_nu), y0, wf_c)
        if s is None:
            return np.nan
        y_rho, y_T, lr_g = s.y[0], s.y[1], s.t
        wfs = np.full(len(lr_g), wf_c)
    if np.any(~np.isfinite(y_rho)) or np.any(~np.isfinite(y_T)) or np.max(y_rho) > math.log(1e18) or np.max(y_T) > math.log(80.0):
        return np.nan
    rs = np.exp(lr_g)
    rhos = np.exp(y_rho)
    Ts = np.exp(y_T)
    v_abs = Mdot / (four_pi * rs * rs * rhos)
    u_rp = g_eff_c * (Ts ** 4)
    P_rp = (u_rp / 3.0) * mev_erg
    P_b = (rhos * mu_inv) * Ts * mev_erg
    P = P_b + P_rp
    dP_dT = (P_b + 4.0 * P_rp) / Ts
    dP_drho = P_b / rhos
    de_dT = (1.5 * mu_inv + 4.0 * u_rp / (rhos * Ts)) * mev_erg
    de_drho = -(u_rp / (rhos * rhos)) * mev_erg
    cs2 = dP_drho + (P / (rhos * rhos) - de_drho) * dP_dT / de_dT
    if np.any(cs2 - v_abs * v_abs <= 1e-3 * cs2):
        return np.nan
    if bc_mode == "tau_23":
        kaps = (1.0 - wfs) * kap0 + wfs * kap1
        tau = float(np.trapezoid(rhos[::-1] * kaps[::-1], rs[::-1]))
        return tau - 2.0 / 3.0
    return math.log10(float(rhos[-1])) - 11.0


def find_Lcrit_for_config(
    M_pns, Mdot, R_nu, E, wE, mu, wmu, scheme, crossing_AB,
    L_eb_ratio, L_x_ratio, E_e, E_eb, E_x, r_ffc_mode="decoupling",
    n_r=300, bc_mode="rho_1e11", dissoc_MeV=8.8, use_wm=True, L_hint=None,
    W_min=0.35,
):
    """Find Burrows-Goshy critical luminosity L_{nu_e, crit} by scanning Rs in [60, 200] km
    and measuring the maximum L_{nu_e} admitting a steady subsonic solution matching the
    inner boundary condition (bc_mode='tau_23' or 'rho_1e11').
    """
    se_u, seb_u, sx_u = build_source_spectra(E, wE, 1.0, L_eb_ratio, L_x_ratio, E_e, E_eb, E_x)
    pk_u = eval_ffc_radial_factor(se_u, seb_u, sx_u, E, wE, mu, wmu, scheme, crossing_AB, R_nu, T_nue_eff=E_e / 3.15, W_min=W_min)
    q0_u = pb.specific_heating_per_gram(E, wE, pk_u["u_e0_norm"], pk_u["u_eb0_norm"], Ye=0.5, use_wm=use_wm)
    q1_u = pb.specific_heating_per_gram(E, wE, pk_u["u_e_norm"], pk_u["u_eb_norm"], Ye=0.5, use_wm=use_wm)
    sig_e_k = pb.sigma_cc(E, "nue", use_wm=use_wm)
    Le0_u = float(np.sum(wE * pk_u["u_e0_norm"]))
    Le1_u = float(np.sum(wE * pk_u["u_e_norm"]))
    kap0 = 0.5 / pb.M_U_G * float(np.sum(wE * pk_u["u_e0_norm"] * sig_e_k)) / max(Le0_u, 1e-99)
    kap1 = 0.5 / pb.M_U_G * float(np.sum(wE * pk_u["u_e_norm"] * sig_e_k)) / max(Le1_u, 1e-99)
    base_pack = {"q0_coeff": q0_u, "q1_coeff": q1_u, "kap0": kap0, "kap1": kap1}

    last_L = [float(L_hint) if L_hint is not None else None]

    def solve_L_for_Rs(Rs, L_lo=0.2, L_hi=25.0):
        r_ffc = None if r_ffc_mode == "decoupling" else (1.5 * R_nu if r_ffc_mode == "mid" else 0.55 * Rs)

        def bc_res(L52):
            Le = L52 * 1.0e52
            return _integrate_bc_residual(
                Rs, M_pns, Mdot, R_nu, q0_u * Le, q1_u * Le, kap0, kap1,
                r_ffc_cm=r_ffc, n_r=n_r, bc_mode=bc_mode, dissoc_MeV=dissoc_MeV,
            )

        bracket = None
        if last_L[0] is not None:
            a0 = max(L_lo, last_L[0] * 0.78)
            b0 = min(L_hi, last_L[0] * 1.28)
            va, vb = bc_res(a0), bc_res(b0)
            if math.isfinite(va) and math.isfinite(vb) and va * vb <= 0.0:
                bracket = (a0, b0)
            elif math.isfinite(va) and va < 0.0 and a0 > L_lo:
                a2 = max(L_lo, a0 * 0.55)
                va2 = bc_res(a2)
                if math.isfinite(va2) and va2 * va <= 0.0:
                    bracket = (a2, a0)
            elif math.isfinite(vb) and vb > 0.0 and b0 < L_hi:
                b2 = min(L_hi, b0 * 1.65)
                vb2 = bc_res(b2)
                if math.isfinite(vb2) and vb * vb2 <= 0.0:
                    bracket = (b0, b2)
        if bracket is None:
            L_scan = np.geomspace(max(0.2, L_lo), L_hi, 14)
            vp = bc_res(float(L_scan[0]))
            for i in range(len(L_scan) - 1):
                vc = bc_res(float(L_scan[i + 1]))
                if math.isfinite(vp) and math.isfinite(vc) and vp * vc <= 0.0:
                    bracket = (float(L_scan[i]), float(L_scan[i + 1]))
                    break
                vp = vc
        if bracket is None:
            return None
        try:
            L_sol = float(brentq(bc_res, bracket[0], bracket[1], xtol=1e-4, rtol=1e-4))
            last_L[0] = L_sol
            return L_sol
        except Exception:
            return None

    Rs_grid = np.array([100, 115, 130, 145, 160, 180, 200], dtype=float) * 1e5
    best_L, best_Rs = None, None
    for Rs in Rs_grid:
        v = solve_L_for_Rs(float(Rs))
        if v is not None and (best_L is None or v > best_L):
            best_L, best_Rs = v, float(Rs)
    if best_Rs is None or best_Rs <= 100.5e5:
        for Rs in np.array([60, 80], dtype=float) * 1e5:
            v = solve_L_for_Rs(float(Rs))
            if v is not None and (best_L is None or v > best_L):
                best_L, best_Rs = v, float(Rs)
    if best_L is None:
        return None

    Rs_pk = best_Rs
    for Rs in np.linspace(max(55e5, Rs_pk * 0.80), min(205e5, Rs_pk * 1.20), 7):
        v = solve_L_for_Rs(float(Rs), L_lo=max(0.2, best_L - 2.0), L_hi=best_L + 4.0)
        if v is not None and v > best_L:
            best_L, best_Rs = v, float(Rs)

    # Full profile evaluation ONCE at converged (best_Rs, best_L)
    r_ffc = None if r_ffc_mode == "decoupling" else (1.5 * R_nu if r_ffc_mode == "mid" else 0.55 * best_Rs)
    Le = best_L * 1.0e52
    pk_full = dict(base_pack)
    pk_full["scale_L"] = Le
    sol = integrate_bg93_profile(best_Rs, M_pns, Mdot, R_nu, E, wE, pk_full, r_ffc_cm=r_ffc, n_r=n_r, dissoc_MeV=dissoc_MeV, use_wm=use_wm)
    if not sol["ok"]:
        return None
    L_obs = tuple(x * Le for x in pk_u["L_obs"])
    return {
        "L_crit_52": float(best_L),
        "Rs_crit_km": float(best_Rs / 1e5),
        "Q_gain_crit_51": float(sol["Q_gain_erg_s"] / 1e51),
        "Q_cool_crit_51": float(sol["Q_cool_erg_s"] / 1e51),
        "R_gain_crit_km": float(sol["R_gain"] / 1e5),
        "tau_nue_crit": float(sol["tau_nue"]),
        "rho_nu_crit": float(sol["rho_nu"]),
        "L_obs_52": tuple(x / 1e52 for x in L_obs),
        "E_obs_MeV": pk_u["E_obs"],
        "q_heat_ratio": float(pk_u["q_heat_ratio"]),
        "kap0": float(kap0),
        "kap1": float(kap1),
        "kap_ratio": float(kap1 / max(kap0, 1e-99)),
        "fallback": bool(pk_u["info"].get("fallback", False)),
    }


def _solve_L_eff_crit_tau23(M_pns, Mdot, R_nu, kap_val, q_unit, n_r=300, dissoc_MeV=8.8):
    """Find critical effective heating luminosity L_eff = L_e * q_coeff [erg g^-1 s^-1 * cm^2]
    matching tau_{nu_e} = kap_val * int rho dr = 2/3 for decoupling FFC (exact 1D function of kap!).
    """
    last_L = [7.7]

    def solve_Rs(Rs):
        def bc_res(L52):
            Le = L52 * 1e52
            return _integrate_bc_residual(
                Rs, M_pns, Mdot, R_nu, q_unit * Le, q_unit * Le, kap_val, kap_val,
                r_ffc_cm=None, n_r=n_r, bc_mode="tau_23", dissoc_MeV=dissoc_MeV,
            )
        br = None
        if last_L[0] is not None:
            a, b = max(0.05, last_L[0] * 0.78), min(1e4, last_L[0] * 1.28)
            va, vb = bc_res(a), bc_res(b)
            if math.isfinite(va) and math.isfinite(vb) and va * vb <= 0.0:
                br = (a, b)
        if br is None:
            Ls = np.geomspace(0.05, 500.0, 22)
            vp = bc_res(float(Ls[0]))
            for i in range(len(Ls) - 1):
                vc = bc_res(float(Ls[i + 1]))
                if math.isfinite(vp) and math.isfinite(vc) and vp * vc <= 0.0:
                    br = (float(Ls[i]), float(Ls[i + 1]))
                    break
                vp = vc
        if br is None:
            return None
        L = float(brentq(bc_res, br[0], br[1], xtol=1e-5, rtol=1e-5))
        last_L[0] = L
        return L

    best_L, best_Rs = None, None
    for Rs in np.array([115, 130, 145, 155, 160, 175, 190], dtype=float) * 1e5:
        v = solve_Rs(float(Rs))
        if v is not None and (best_L is None or v > best_L):
            best_L, best_Rs = v, float(Rs)
    for Rs in np.linspace(max(55e5, best_Rs * 0.80), min(205e5, best_Rs * 1.20), 7):
        v = solve_Rs(float(Rs))
        if v is not None and v > best_L:
            best_L, best_Rs = v, float(Rs)
    return float(best_L * 1e52 * q_unit)


def _worker_lcrit(job):
    """Multiprocessing worker for find_Lcrit_for_config."""
    key, kwargs = job
    R_nu = kwargs["R_nu"]
    E, wE = pb.build_energy_grid(100.0, 48)
    mu0_cone = math.sqrt(1.0 - (R_nu / (2.0 * R_nu)) ** 2)
    xm, wxm = np.polynomial.legendre.leggauss(32)
    mu = 0.5 * (1.0 - mu0_cone) * xm + 0.5 * (1.0 + mu0_cone)
    wmu = 0.5 * (1.0 - mu0_cone) * wxm
    res = find_Lcrit_for_config(
        kwargs["M_pns"], kwargs["Mdot"], R_nu, E, wE, mu, wmu,
        kwargs["scheme"], kwargs["AB"],
        kwargs["L_eb_ratio"], kwargs["L_x_ratio"],
        kwargs["E_e"], kwargs["E_eb"], kwargs["E_x"],
        r_ffc_mode=kwargs["r_ffc_mode"], n_r=kwargs.get("n_r", 300),
        bc_mode=kwargs["bc_mode"], L_hint=kwargs.get("L_hint"),
        W_min=kwargs.get("W_min", 0.35),
    )
    return key, res


def batch_solve_lcrit(job_dict, workers=2):
    """Deduplicated parallel execution of find_Lcrit_for_config jobs."""
    items = list(job_dict.items())
    if workers <= 1 or len(items) <= 1:
        return dict(_worker_lcrit(it) for it in items)
    with ProcessPoolExecutor(max_workers=workers) as ex:
        return dict(ex.map(_worker_lcrit, items))


def load_princeton_angave_snapshots(ang_dir):
    """Load real 3D Fornax angle-averaged neutrino luminosities and mean energies
    from bundled Princeton Angavedata_forPublic/ (9 models, 3 species: 0=nue, 1=nuebar, 2=single-species nux).
    """
    rows = []
    for m in ["9", "10", "12", "13", "14", "15", "19", "25", "60"]:
        p0 = os.path.join(ang_dir, f"d{m}M_inu0.time.lumi_lm0.Num_lm0.eave_lm0.dat")
        if not os.path.exists(p0):
            continue
        d0 = np.loadtxt(p0)
        d1 = np.loadtxt(os.path.join(ang_dir, f"d{m}M_inu1.time.lumi_lm0.Num_lm0.eave_lm0.dat"))
        d2 = np.loadtxt(os.path.join(ang_dir, f"d{m}M_inu2.time.lumi_lm0.Num_lm0.eave_lm0.dat"))
        for t_snap in [0.20, 0.30, 0.50, 0.70]:
            if t_snap > d0[-1, 0]:
                continue
            i0 = int(np.argmin(np.abs(d0[:, 0] - t_snap)))
            i1 = int(np.argmin(np.abs(d1[:, 0] - t_snap)))
            i2 = int(np.argmin(np.abs(d2[:, 0] - t_snap)))
            L_e = float(d0[i0, 1]) * 1e50
            L_eb = float(d1[i1, 1]) * 1e50
            L_x = float(d2[i2, 1]) * 1e50
            E_e = float(d0[i0, 3])
            E_eb = float(d1[i1, 3])
            E_x = float(d2[i2, 3])
            rows.append({
                "model": f"{m}M", "t_s": t_snap,
                "L_e_52": L_e / 1e52, "L_eb_52": L_eb / 1e52, "L_x_52": L_x / 1e52,
                "Lx_over_Le": L_x / max(L_e, 1e-30), "Leb_over_Le": L_eb / max(L_e, 1e-30),
                "E_e_MeV": E_e, "E_eb_MeV": E_eb, "E_x_MeV": E_x,
                "Ex_over_Ee": E_x / max(E_e, 1e-30),
            })
    return pd.DataFrame(rows)


def make_key(Mdot_msun, R_nu_km, scheme, AB, leb_r, lx_r, ee, eeb, ex, rmode, bc, W_min=0.35):
    return (
        round(float(Mdot_msun), 6), round(float(R_nu_km), 3), str(scheme),
        round(float(AB), 6), round(float(leb_r), 8), round(float(lx_r), 8),
        round(float(ee), 8), round(float(eeb), 8), round(float(ex), 8),
        str(rmode), str(bc), round(float(W_min), 6),
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--angave-dir", default="submission/data_angave")
    ap.add_argument("--out-dir", default="submission")
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()

    t0_wall = time.time()
    os.makedirs(args.out_dir, exist_ok=True)
    M_pns = 1.4 * pb.M_SUN
    R_nu = 4.0e6

    E, wE = pb.build_energy_grid(100.0, 48)
    mu0_cone = math.sqrt(1.0 - (R_nu / (2.0 * R_nu)) ** 2)
    xm, wxm = np.polynomial.legendre.leggauss(32)
    mu = 0.5 * (1.0 - mu0_cone) * xm + 0.5 * (1.0 + mu0_cone)
    wmu = 0.5 * (1.0 - mu0_cone) * wxm

    print("=== Stage 0: Analytic & Limiting-Case Checks ===")
    r2_nd, v2_nd, P2_nd, T2_nd, r1_nd, v1_nd = pb.rankine_hugoniot_shock(1.5e7, M_pns, 0.3 * pb.M_SUN, dissoc_MeV_per_nuc=0.0)
    print(f"  RH no-dissoc compression ratio: {r2_nd/r1_nd:.4f}")
    assert 4.0 < r2_nd / r1_nd < 7.0
    s_e, s_eb, s_x = build_source_spectra(E, wE, 3e52, 2.7e52, 2.0e52, 12.0, 15.0, 17.5)
    for sc in SCHEMES:
        pk = eval_ffc_radial_factor(s_e, s_eb, s_x, E, wE, mu, wmu, sc, 0.0, R_nu, T_nue_eff=12.0 / 3.15)
        assert abs(pk["q_heat_ratio"] - 1.0) < 1e-13, f"AB=0 failed for {sc}: {pk['q_heat_ratio']}"
    print("  AB=0 exact no-FFC recovery passed for all 8 schemes (<1e-13).")

    lx_ana = analytic_eindep_Lx_crit(E, wE, mu, wmu, R_nu, 0.90, 12.0, 14.5, 16.8, 0.4)
    def _num_q(sc, lx):
        se_, seb_, sx_ = build_source_spectra(E, wE, 3e52, 2.7e52, 3e52 * lx, 12.0, 14.5, 16.8)
        return eval_ffc_radial_factor(se_, seb_, sx_, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15)["q_heat_ratio"] - 1.0
    lx_bgk = float(brentq(lambda lx: _num_q("akaho_bgk_3f", lx), 0.2, 2.0, xtol=1e-12))
    lx_box = float(brentq(lambda lx: _num_q("ect_box_2f", lx), 0.2, 2.0, xtol=1e-12))
    ana_err = max(abs(lx_bgk - lx_ana), abs(lx_box - lx_ana)) / lx_ana
    print(f"  Analytic vs numeric (Lx/Le)_crit (Ex/Ee=1.40, AB=0.4): ana={lx_ana:.8f}, bgk={lx_bgk:.8f}, box={lx_box:.8f}, rel_err={ana_err:.2e}")
    assert ana_err < 1e-11

    se1, seb1, sx1 = build_source_spectra(E, wE, 1.0, 0.9, 2.0 / 3.0, 12.0, 15.0, 17.5)
    for sc in SCHEMES:
        p1 = eval_ffc_radial_factor(se1, seb1, sx1, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15)
        p2 = eval_ffc_radial_factor(s_e, s_eb, s_x, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15)
        assert abs(p1["q_heat_ratio"] - p2["q_heat_ratio"]) < 1e-12, f"Homogeneity failed for {sc}"
    print("  Scale invariance (L_e=1 vs 3e52) passed for all 8 schemes (<1e-12).")

    pk0 = eval_ffc_radial_factor(s_e, s_eb, s_x, E, wE, mu, wmu, "none", 0.4, R_nu, T_nue_eff=12.0 / 3.15)
    lum_rec_err = max(abs(pk0["L_obs"][0] / 3e52 - 1.0), abs(pk0["L_obs"][1] / 2.7e52 - 1.0), abs(pk0["L_obs"][2] / 2.0e52 - 1.0))
    print(f"  Unmixed radial luminosity recovery err (crossing AB=0.4): {lum_rec_err:.2e}")
    assert lum_rec_err < 1e-13

    # Stage 1: Heating-Rate Bifurcation Surface + tau_23 Bifurcation Curves
    print("\n=== Stage 1: Bifurcation Surface in (Lx/Le, Ex/Ee) at A/B=0.4 (rho_1e11 & tau_23) ===")
    Ex_grid = np.linspace(1.0, 1.9, 19)
    bif_rows = []
    bif_fallbacks = 0
    for sc in ["akaho_bgk_3f", "ect_box_2f", "ect_power_2f", "gt26_edep_2f", "gt26_edep_3f", "gt26_fd_2f", "swap_tail_3f"]:
        for Ex_r in Ex_grid:
            def _f(lx):
                se, seb, sx = build_source_spectra(E, wE, 3e52, 2.7e52, 3e52 * lx, 12.0, 14.5, 12.0 * Ex_r)
                pk = eval_ffc_radial_factor(se, seb, sx, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15)
                return pk["q_heat_ratio"] - 1.0
            f_lo, f_hi = _f(0.1), _f(3.0)
            lx_c = float(brentq(_f, 0.1, 3.0, xtol=1e-5)) if f_lo * f_hi <= 0.0 else np.nan
            if math.isfinite(lx_c):
                se, seb, sx = build_source_spectra(E, wE, 3e52, 2.7e52, 3e52 * lx_c, 12.0, 14.5, 12.0 * Ex_r)
                pk_c = eval_ffc_radial_factor(se, seb, sx, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15)
                if pk_c["info"].get("fallback", False):
                    bif_fallbacks += 1
            bif_rows.append({"scheme": sc, "AB": 0.4, "Ex_over_Ee": float(Ex_r), "Lx_over_Le_crit": lx_c})
    df_bif = pd.DataFrame(bif_rows)
    df_bif.to_csv(os.path.join(args.out_dir, "bifurcation_curves.csv"), index=False)

    # Exact tau_23 opacity factor curve L_eff_crit(kap) at reference Mdot=0.35 Msun/s (decoupling FFC):
    # Under decoupling FFC, L_crit^{tau=2/3}(FFC)/L_crit^{tau=2/3}(none) = (1/q_heat_ratio) * (L_eff(kap1)/L_eff(kap0)).
    se_ref, seb_ref, sx_ref = build_source_spectra(E, wE, 1.0, 0.90, 0.70, 12.0, 14.5, 16.2)
    pk_ref = eval_ffc_radial_factor(se_ref, seb_ref, sx_ref, E, wE, mu, wmu, "none", 0.4, R_nu, T_nue_eff=12.0 / 3.15)
    kap_ref0 = pk_ref["kap0"]
    q_ref0 = pb.specific_heating_per_gram(E, wE, pk_ref["u_e0_norm"], pk_ref["u_eb0_norm"], Ye=0.5, use_wm=True)
    kap_grid_mult = np.array([0.85, 0.95, 1.00, 1.10, 1.20, 1.30, 1.45, 1.65])
    kap_grid = kap_ref0 * kap_grid_mult
    Leff_vals = np.array([_solve_L_eff_crit_tau23(M_pns, 0.35 * pb.M_SUN, R_nu, float(kv), q_ref0) for kv in kap_grid])
    sp_Leff = CubicSpline(np.log(kap_grid), np.log(Leff_vals))
    beta_kap = float(np.polyfit(np.log(kap_grid_mult), np.log(Leff_vals / Leff_vals[2]), 1)[0])
    print(f"  tau_23 opacity scaling at Mdot=0.35: L_eff_crit ~ kap^{beta_kap:.4f} (kap0={kap_ref0:.4e} cm^2/g)")

    bif_tau_rows = []
    for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
        for Ex_r in Ex_grid:
            def _ftau(lx):
                se, seb, sx = build_source_spectra(E, wE, 1.0, 0.90, lx, 12.0, 14.5, 12.0 * Ex_r)
                pk = eval_ffc_radial_factor(se, seb, sx, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15)
                op_fac = math.exp(float(sp_Leff(math.log(pk["kap1"])) - sp_Leff(math.log(pk["kap0"]))))
                return (op_fac / pk["q_heat_ratio"]) - 1.0
            f_lo, f_hi = _ftau(0.15), _ftau(3.0)
            lx_c = float(brentq(_ftau, 0.15, 3.0, xtol=1e-5)) if f_lo * f_hi <= 0.0 else np.nan
            lx_rho = float(df_bif[(df_bif["scheme"] == sc) & (np.abs(df_bif["Ex_over_Ee"] - Ex_r) < 1e-6)]["Lx_over_Le_crit"].iloc[0])
            bif_tau_rows.append({
                "scheme": sc, "AB": 0.4, "Mdot_ref_Msun_s": 0.35, "Ex_over_Ee": float(Ex_r),
                "Lx_over_Le_crit_rho": lx_rho, "Lx_over_Le_crit_tau23": lx_c,
                "bc_band_width": lx_c - lx_rho if math.isfinite(lx_c) else np.nan,
            })
    df_bif_tau = pd.DataFrame(bif_tau_rows)
    df_bif_tau.to_csv(os.path.join(args.out_dir, "bifurcation_curves_tau23.csv"), index=False)
    print("  Critical (Lx/Le)_crit at Ex/Ee = 1.35 & 1.40 (A/B=0.4):")
    for ex_t in [1.35, 1.40]:
        for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
            r = df_bif_tau[(df_bif_tau["scheme"] == sc) & (np.abs(df_bif_tau["Ex_over_Ee"] - ex_t) < 1e-6)].iloc[0]
            print(f"    Ex/Ee={ex_t:.2f} {sc:13s}: rho_1e11={r['Lx_over_Le_crit_rho']:.4f} -> tau_23={r['Lx_over_Le_crit_tau23']:.4f} (band +{r['bc_band_width']:.4f})")

    # Stage 1B: Evaluate all 33 real 3D Fornax snapshots (exact rho_1e11 + opacity-factor tau_23 across all 33)
    print("\n=== Stage 1B: 33 Real 3D Fornax Angle-Averaged Snapshots (A/B=0.4) ===")
    kap_grid_fornax = kap_ref0 * np.array([0.70, 0.85, 1.00, 1.15, 1.30, 1.50, 1.75, 1.95])
    Leff_vals_fornax = np.array([_solve_L_eff_crit_tau23(M_pns, 0.35 * pb.M_SUN, R_nu, float(kv), q_ref0) for kv in kap_grid_fornax])
    sp_Leff_fornax = CubicSpline(np.log(kap_grid_fornax), np.log(Leff_vals_fornax))
    df_snap = load_princeton_angave_snapshots(args.angave_dir)
    snap_rows = []
    fornax_fallbacks = 0
    for _, row in df_snap.iterrows():
        se, seb, sx = build_source_spectra(
            E, wE, row["L_e_52"] * 1e52, row["L_eb_52"] * 1e52, row["L_x_52"] * 1e52,
            row["E_e_MeV"], row["E_eb_MeV"], row["E_x_MeV"],
        )
        rec = dict(row)
        for sc in ["akaho_bgk_3f", "ect_power_2f", "gt26_edep_2f", "gt26_edep_3f", "swap_tail_3f", "gt26_fd_2f"]:
            pk = eval_ffc_radial_factor(se, seb, sx, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=row["E_e_MeV"] / 3.15)
            if pk["info"].get("fallback", False):
                fornax_fallbacks += 1
            op_fac = math.exp(float(sp_Leff_fornax(math.log(pk["kap1"])) - sp_Leff_fornax(math.log(pk["kap0"]))))
            rec[f"dQ_pct_{sc}"] = 100.0 * (pk["q_heat_ratio"] - 1.0)
            rec[f"dL_crit_rho_pct_{sc}"] = 100.0 * (1.0 / pk["q_heat_ratio"] - 1.0)
            rec[f"dL_crit_tau23_decomp_pct_{sc}"] = 100.0 * (op_fac / pk["q_heat_ratio"] - 1.0)
            rec[f"dEe_MeV_{sc}"] = pk["E_obs"][0] - row["E_e_MeV"]
            rec[f"dLe_pct_{sc}"] = 100.0 * (pk["L_obs"][0] / (row["L_e_52"] * 1e52) - 1.0)
        dq_u, req_u, msx_u = eval_gt26_fd_unscaled(se, seb, sx, E, wE, row["E_e_MeV"] / 3.15)
        rec["dQ_pct_gt26_fd_unscaled"] = dq_u
        rec["R_eq15_gt26_unscaled"] = req_u
        rec["min_Sx_rel_gt26_fd_unscaled"] = msx_u
        snap_rows.append(rec)
    df_snap_out = pd.DataFrame(snap_rows)
    df_snap_out.to_csv(os.path.join(args.out_dir, "fornax_snapshots_heating_shift.csv"), index=False)

    n_flips = {}
    n_pos = {}
    n_pos_tau23 = {}
    for sc in ["akaho_bgk_3f", "ect_power_2f", "gt26_edep_2f", "gt26_edep_3f", "gt26_fd_2f", "swap_tail_3f", "gt26_fd_unscaled"]:
        n_pos[sc] = int(np.sum(df_snap_out[f"dQ_pct_{sc}"] > 0.0))
        if sc != "gt26_fd_unscaled":
            n_pos_tau23[sc] = int(np.sum(df_snap_out[f"dL_crit_tau23_decomp_pct_{sc}"] < 0.0))
        if sc != "akaho_bgk_3f" and sc != "ect_power_2f":
            n_flips[sc] = int(np.sum(np.sign(df_snap_out["dQ_pct_akaho_bgk_3f"]) != np.sign(df_snap_out[f"dQ_pct_{sc}"])))
    print(f"  Evaluated {len(df_snap_out)} Fornax snapshots (fallbacks={fornax_fallbacks}). Helping counts rho_1e11: {n_pos}; tau_23(decomp): {n_pos_tau23}")
    print(f"  Sign flips vs akaho_bgk_3f: {n_flips}")

    # NE=48/96/192 snapping check for gt26_fd_2f on 9M t=0.20 s and (Lx/Le=0.65, Ex/Ee=1.36)
    ne_snap_check = {}
    r9 = df_snap_out[(df_snap_out["model"] == "9M") & (np.abs(df_snap_out["t_s"] - 0.20) < 1e-6)].iloc[0]
    for nE_c in [48, 96, 192]:
        Ec, wEc = pb.build_energy_grid(100.0, nE_c)
        se9, seb9, sx9 = build_source_spectra(Ec, wEc, r9["L_e_52"] * 1e52, r9["L_eb_52"] * 1e52, r9["L_x_52"] * 1e52, r9["E_e_MeV"], r9["E_eb_MeV"], r9["E_x_MeV"])
        pk9 = eval_ffc_radial_factor(se9, seb9, sx9, Ec, wEc, mu, wmu, "gt26_fd_2f", 0.4, R_nu, T_nue_eff=r9["E_e_MeV"] / 3.15)
        se35, seb35, sx35 = build_source_spectra(Ec, wEc, 1.0, 0.90, 0.65, 12.5, 15.0, 17.0)
        pk35 = eval_ffc_radial_factor(se35, seb35, sx35, Ec, wEc, mu, wmu, "gt26_fd_2f", 0.4, R_nu, T_nue_eff=12.5 / 3.15)
        ne_snap_check[f"NE_{nE_c}"] = {
            "9M_t020_dQ_pct": 100.0 * (pk9["q_heat_ratio"] - 1.0),
            "9M_t020_Teff_MeV": pk9["info"]["T_eff_fd_MeV"],
            "9M_t020_min_fx_rel": pk9["info"]["min_fx_rel"],
            "Lx065_Ex136_dQ_pct": 100.0 * (pk35["q_heat_ratio"] - 1.0),
        }
    print("  [NE snapping check gt26_fd_2f]:", ne_snap_check)

    # Stage 1C: W_min (minor crossing-sector angular weight) sensitivity of thresholds & Fornax counts
    print("\n=== Stage 1C: Minor Crossing-Sector Angular Weight W_min Sensitivity (A/B=0.4) ===")
    w_grid_main = [0.10, 0.20, 0.35, 0.50, 0.70]
    w_schemes_all = ["akaho_bgk_3f", "ect_box_2f", "ect_power_2f", "gt26_edep_2f", "gt26_edep_3f", "gt26_fd_2f", "swap_tail_3f"]
    xm64, wxm64 = np.polynomial.legendre.leggauss(64)
    mu64 = 0.5 * (1.0 - mu0_cone) * xm64 + 0.5 * (1.0 + mu0_cone)
    wmu64 = 0.5 * (1.0 - mu0_cone) * wxm64
    sig_e_w = pb.sigma_cc(E, "nue", use_wm=True)
    sig_eb_w = pb.sigma_cc(E, "nuebar", use_wm=True)

    # Precompute Fornax helping counts and per-snapshot shifts across W_min_target
    wmin_fornax_counts = {}
    wmin_fornax_snap_rows = []
    wmin_fallbacks = 0
    for wt in w_grid_main:
        c_rho = {sc: 0 for sc in w_schemes_all}
        c_tau = {sc: 0 for sc in w_schemes_all}
        s_rho_map = {sc: [] for sc in w_schemes_all}
        s_tau_map = {sc: [] for sc in w_schemes_all}
        w_act_fornax = None
        for _, row in df_snap.iterrows():
            s0, s1, s2 = build_source_spectra(
                E, wE, row["L_e_52"] * 1e52, row["L_eb_52"] * 1e52, row["L_x_52"] * 1e52,
                row["E_e_MeV"], row["E_eb_MeV"], row["E_x_MeV"],
            )
            srec = {
                "W_min_target": wt, "W_min_actual": np.nan,
                "model": row["model"], "t_s": float(row["t_s"]),
                "Lx_over_Le": float(row["Lx_over_Le"]), "Ex_over_Ee": float(row["Ex_over_Ee"]),
            }
            for sc in w_schemes_all:
                pk = eval_ffc_radial_factor(s0, s1, s2, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=row["E_e_MeV"] / 3.15, W_min=wt)
                w_act_fornax = float(pk["cmeta"]["W_min"])
                if pk["info"].get("fallback", False):
                    wmin_fallbacks += 1
                op = math.exp(float(sp_Leff_fornax(math.log(pk["kap1"])) - sp_Leff_fornax(math.log(pk["kap0"]))))
                dL_r = 100.0 * (1.0 / pk["q_heat_ratio"] - 1.0)
                dL_t = 100.0 * (op / pk["q_heat_ratio"] - 1.0)
                if dL_r < 0.0:
                    c_rho[sc] += 1
                if dL_t < 0.0:
                    c_tau[sc] += 1
                s_rho_map[sc].append(-1 if dL_r < 0.0 else 1)
                s_tau_map[sc].append(-1 if dL_t < 0.0 else 1)
                if sc in ("akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"):
                    srec[f"dL_crit_rho_pct_{sc}"] = dL_r
                    srec[f"dL_crit_tau23_decomp_pct_{sc}"] = dL_t
            srec["W_min_actual"] = w_act_fornax
            wmin_fornax_snap_rows.append(srec)
        flips_r = {sc: int(sum(a != b for a, b in zip(s_rho_map["akaho_bgk_3f"], s_rho_map[sc]))) for sc in w_schemes_all}
        flips_t = {sc: int(sum(a != b for a, b in zip(s_tau_map["akaho_bgk_3f"], s_tau_map[sc]))) for sc in w_schemes_all}
        wmin_fornax_counts[wt] = {
            "W_act": w_act_fornax, "rho": c_rho, "tau": c_tau,
            "flips_rho": flips_r, "flips_tau": flips_t,
        }
    df_wmin_snaps = pd.DataFrame(wmin_fornax_snap_rows)
    df_wmin_snaps.to_csv(os.path.join(args.out_dir, "sensitivity_Wmin_fornax_snapshots.csv"), index=False)

    wmin_thr_rows = []
    wmin_iso_ref = {}
    wmin_formula_max_err = 0.0
    wmin_nmu64_check = {}
    for ex_r in [1.35, 1.40]:
        ex_v = 12.0 * ex_r
        se_i, seb_i, sx_i = build_source_spectra(E, wE, 1.0, 0.90, 1.0, 12.0, 14.5, ex_v)
        Ne_i, Neb_i = float(np.sum(wE * se_i)), float(np.sum(wE * seb_i))
        Ke_i = float(np.sum(wE * se_i * E * sig_e_w))
        Keb_i = float(np.sum(wE * seb_i * E * sig_eb_w))
        Kxe_i = float(np.sum(wE * sx_i * E * sig_e_w))
        Kxeb_i = float(np.sum(wE * sx_i * E * sig_eb_w))
        lx_iso_i = (Ke_i + Keb_i) / (Kxe_i + Kxeb_i)
        wmin_iso_ref[f"Ex_{ex_r:.2f}"] = float(lx_iso_i)
        for wt in w_grid_main:
            _, _, _, c32 = pb.build_crossing_angular_profiles(mu, wmu, R_nu, 2.0 * R_nu, Ne_i, Neb_i, 0.4, W_min_target=wt)
            w_act = float(c32["W_min"])
            lx_form = float(lx_iso_i * (Ke_i * Neb_i + Keb_i * Ne_i) / ((Ke_i + Keb_i) * (Neb_i + w_act * (Ne_i - Neb_i))))
            if abs(ex_r - 1.35) < 1e-6:
                _, _, _, c64 = pb.build_crossing_angular_profiles(mu64, wmu64, R_nu, 2.0 * R_nu, Ne_i, Neb_i, 0.4, W_min_target=wt)
                lx64 = float(analytic_eindep_Lx_crit(E, wE, mu64, wmu64, R_nu, 0.90, 12.0, 14.5, ex_v, 0.4, W_min=wt))
                wmin_nmu64_check[f"W_{wt:.2f}"] = {
                    "W_act_Nmu32": w_act, "W_act_Nmu64": float(c64["W_min"]), "Lx_crit_BGK_Nmu64": lx64,
                }
            for sc in w_schemes_all:
                def _fw_rho(lx):
                    s0, s1, s2 = build_source_spectra(E, wE, 1.0, 0.90, lx, 12.0, 14.5, ex_v)
                    return eval_ffc_radial_factor(s0, s1, s2, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15, W_min=wt)["q_heat_ratio"] - 1.0
                def _fw_tau(lx):
                    s0, s1, s2 = build_source_spectra(E, wE, 1.0, 0.90, lx, 12.0, 14.5, ex_v)
                    pk = eval_ffc_radial_factor(s0, s1, s2, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15, W_min=wt)
                    op = math.exp(float(sp_Leff_fornax(math.log(pk["kap1"])) - sp_Leff_fornax(math.log(pk["kap0"]))))
                    return op / pk["q_heat_ratio"] - 1.0
                lx_r = float(brentq(_fw_rho, 0.15, 2.5, xtol=1e-6))
                lx_t = float(brentq(_fw_tau, 0.15, 2.5, xtol=1e-6))
                if sc == "akaho_bgk_3f" and abs(ex_r - 1.35) < 1e-6:
                    wmin_formula_max_err = max(wmin_formula_max_err, abs(lx_form - lx_r))
                fc = wmin_fornax_counts[wt]
                wmin_thr_rows.append({
                    "Ex_over_Ee": ex_r, "AB": 0.4, "W_min_target": wt, "W_min_actual": w_act,
                    "scheme": sc, "Lx_crit_rho_1e11": lx_r, "Lx_crit_tau_23": lx_t,
                    "bc_band_width": lx_t - lx_r,
                    "Lx_crit_formula_Wact": lx_form if sc == "akaho_bgk_3f" else np.nan,
                    "fornax_helping_rho_1e11": fc["rho"][sc],
                    "fornax_helping_tau_23_decomp": fc["tau"][sc],
                    "fornax_flips_vs_bgk_rho": fc["flips_rho"][sc],
                    "fornax_flips_vs_bgk_tau23": fc["flips_tau"][sc],
                })
    df_wmin_thr = pd.DataFrame(wmin_thr_rows)
    df_wmin_thr.to_csv(os.path.join(args.out_dir, "sensitivity_Wmin_thresholds_fornax.csv"), index=False)
    assert wmin_fallbacks == 0, f"Unexpected W_min fallbacks: {wmin_fallbacks}"

    # Dense W_min curve at Ex/Ee=1.35 for fig4_wmin_sensitivity.png
    w_grid_plot = [0.05, 0.10, 0.15, 0.20, 0.25, 0.35, 0.45, 0.50, 0.60, 0.70, 0.80]
    wmin_curve_rows = []
    se_p, seb_p, _ = build_source_spectra(E, wE, 1.0, 0.90, 1.0, 12.0, 14.5, 16.2)
    Ne_p, Neb_p = float(np.sum(wE * se_p)), float(np.sum(wE * seb_p))
    for wt in w_grid_plot:
        _, _, _, cp = pb.build_crossing_angular_profiles(mu, wmu, R_nu, 2.0 * R_nu, Ne_p, Neb_p, 0.4, W_min_target=wt)
        w_act_p = float(cp["W_min"])
        for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
            def _fp_r(lx):
                s0, s1, s2 = build_source_spectra(E, wE, 1.0, 0.90, lx, 12.0, 14.5, 16.2)
                return eval_ffc_radial_factor(s0, s1, s2, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15, W_min=wt)["q_heat_ratio"] - 1.0
            def _fp_t(lx):
                s0, s1, s2 = build_source_spectra(E, wE, 1.0, 0.90, lx, 12.0, 14.5, 16.2)
                pk = eval_ffc_radial_factor(s0, s1, s2, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15, W_min=wt)
                op = math.exp(float(sp_Leff_fornax(math.log(pk["kap1"])) - sp_Leff_fornax(math.log(pk["kap0"]))))
                return op / pk["q_heat_ratio"] - 1.0
            wmin_curve_rows.append({
                "W_min_target": wt, "W_min_actual": w_act_p, "scheme": sc,
                "Lx_crit_rho_1e11": float(brentq(_fp_r, 0.15, 2.5, xtol=1e-6)),
                "Lx_crit_tau_23": float(brentq(_fp_t, 0.15, 2.5, xtol=1e-6)),
            })
    df_wmin_curve = pd.DataFrame(wmin_curve_rows)

    # W_min x A/B check and oblique minor_at_forward=False check (BGK, Ex/Ee=1.35)
    wmin_vs_AB = {}
    for ab_v in [0.15, 0.40, 0.80]:
        wmin_vs_AB[f"AB_{ab_v:.2f}"] = {
            f"W_{wt:.2f}": float(analytic_eindep_Lx_crit(E, wE, mu, wmu, R_nu, 0.90, 12.0, 14.5, 16.2, ab_v, W_min=wt))
            for wt in w_grid_main
        }
    wmin_oblique = {
        f"W_{wt:.2f}": float(analytic_eindep_Lx_crit(E, wE, mu, wmu, R_nu, 0.90, 12.0, 14.5, 16.2, 0.4, W_min=wt, minor_at_forward=False))
        for wt in w_grid_main
    }
    print(f"  W_min sensitivity (Ex/Ee=1.35, A/B=0.4, fallbacks={wmin_fallbacks}, formula_max_err={wmin_formula_max_err:.4f}):")
    for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
        sub = df_wmin_thr[(df_wmin_thr["Ex_over_Ee"] == 1.35) & (df_wmin_thr["scheme"] == sc)]
        parts = [f"W={r['W_min_target']:.2f}: rho={r['Lx_crit_rho_1e11']:.4f}({int(r['fornax_helping_rho_1e11'])}/33), tau={r['Lx_crit_tau_23']:.4f}({int(r['fornax_helping_tau_23_decomp'])}/33)" for _, r in sub.iterrows()]
        print(f"    {sc:13s} | " + " | ".join(parts))

    # =========================================================================
    # Build deduplicated master job queue for ALL BG93 find_Lcrit_for_config runs!
    # =========================================================================
    jobs = {}

    def queue_job(md, Rnu_km, sc, ab, leb_r, lx_r, ee, eeb, ex, rmode, bc, L_hint=None, W_min=0.35):
        k = make_key(md, Rnu_km, sc, ab, leb_r, lx_r, ee, eeb, ex, rmode, bc, W_min=W_min)
        if k not in jobs:
            jobs[k] = {
                "M_pns": M_pns, "Mdot": md * pb.M_SUN, "R_nu": Rnu_km * 1e5,
                "scheme": sc, "AB": ab, "L_eb_ratio": leb_r, "L_x_ratio": lx_r,
                "E_e": ee, "E_eb": eeb, "E_x": ex, "r_ffc_mode": rmode, "bc_mode": bc,
                "L_hint": L_hint, "W_min": W_min,
            }
        return k

    # --- A. Primary spectral-ratio 1D slice: Ex/Ee = 1.35 (Ee=12.0, Eeb=14.5, Ex=16.2, Leb/Le=0.90), ref Mdot=0.35 ---
    lx_slice = [0.40, 0.50, 0.55, 0.60, 0.65, 0.70, 0.85, 1.05]
    tau_schemes = ["none", "akaho_bgk_3f", "ect_power_2f", "gt26_edep_2f", "gt26_fd_2f", "swap_tail_3f"]
    queue_job(0.35, 40.0, "none", 0.4, 0.90, 0.70, 12.0, 14.5, 16.2, "decoupling", "rho_1e11", L_hint=7.9)
    queue_job(0.35, 40.0, "none", 0.4, 0.90, 0.70, 12.0, 14.5, 16.2, "decoupling", "tau_23", L_hint=7.7)
    for lx_r in lx_slice:
        for sc in SCHEMES:
            if sc != "none":
                queue_job(0.35, 40.0, sc, 0.4, 0.90, lx_r, 12.0, 14.5, 16.2, "decoupling", "rho_1e11", L_hint=7.9)
        for sc in tau_schemes:
            if sc != "none":
                queue_job(0.35, 40.0, sc, 0.4, 0.90, lx_r, 12.0, 14.5, 16.2, "decoupling", "tau_23", L_hint=7.9)

    # --- B. 2D spectral-ratio verification points (Ex/Ee = 1.20, 1.50 x Lx/Le = 0.50, 0.65, 0.85) under rho_1e11 & tau_23 ---
    for ex_r in [1.20, 1.50]:
        ex_v = 12.0 * ex_r
        for lx_r in [0.50, 0.65, 0.85]:
            for bc in ["rho_1e11", "tau_23"]:
                for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
                    queue_job(0.35, 40.0, sc, 0.4, 0.90, lx_r, 12.0, 14.5, ex_v, "decoupling", bc, L_hint=7.9)

    # --- C. Explicit Lx/Le sensitivity sweeps at fixed Mdot = 0.20 & 0.55 (reproducing & expanding reviewer's check) ---
    sens_lx_specs = [
        (0.20, 0.92, 12.0, 14.5, 16.5, [0.45, 0.55, 0.65, 0.75, 0.85, 0.95], 5.2),
        (0.55, 0.88, 13.0, 15.5, 17.5, [0.40, 0.50, 0.60, 0.70, 0.80], 9.7),
    ]
    for md, leb_r, ee, eeb, ex, lx_list, l_h in sens_lx_specs:
        for bc in ["rho_1e11", "tau_23"]:
            queue_job(md, 40.0, "none", 0.4, leb_r, lx_list[0], ee, eeb, ex, "decoupling", bc, L_hint=l_h)
            for lx_r in lx_list:
                for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
                    queue_job(md, 40.0, sc, 0.4, leb_r, lx_r, ee, eeb, ex, "decoupling", bc, L_hint=l_h)

    # --- D. Fixed-spectra Mdot-invariance check across Mdot=0.10-0.80 & 4 (bc, r_ffc) settings ---
    mdot_list = [0.10, 0.20, 0.35, 0.55, 0.80]
    l_hints_md = {0.10: 3.2, 0.20: 5.2, 0.35: 7.9, 0.55: 11.0, 0.80: 14.6}
    for md in mdot_list:
        lh = l_hints_md[md]
        for bc, rmode in [("rho_1e11", "decoupling"), ("tau_23", "decoupling"), ("rho_1e11", "mid"), ("rho_1e11", "gain")]:
            queue_job(md, 40.0, "none", 0.4, 0.90, 0.70, 12.0, 14.5, 16.2, "decoupling", bc, L_hint=lh)
            for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
                queue_job(md, 40.0, sc, 0.4, 0.90, 0.70, 12.0, 14.5, 16.2, rmode, bc, L_hint=lh)
        # Also remaining schemes for fixed_ratios_Lx070 (rho_1e11, decoupling) in bg93_Lcrit_curves.csv
        for sc in ["ect_box_2f", "ect_power_2f", "gt26_edep_2f", "gt26_edep_3f"]:
            queue_job(md, 40.0, sc, 0.4, 0.90, 0.70, 12.0, 14.5, 16.2, "decoupling", "rho_1e11", L_hint=lh)

    # --- E. Illustrative 5-point spectral trajectory (explicitly labeled illustrative!) + BC & R_nu checks ---
    illus_configs = [
        (0.10, 0.95, 1.05, 11.5, 14.0, 16.0, 3.4),
        (0.20, 0.92, 0.85, 12.0, 14.5, 16.5, 5.2),
        (0.35, 0.90, 0.65, 12.5, 15.0, 17.0, 7.4),
        (0.55, 0.88, 0.50, 13.0, 15.5, 17.5, 9.7),
        (0.80, 0.85, 0.40, 13.5, 16.0, 18.0, 12.2),
    ]
    for md, leb_r, lx_r, ee, eeb, ex, lh in illus_configs:
        for sc in SCHEMES:
            queue_job(md, 40.0, sc, 0.4, leb_r, lx_r, ee, eeb, ex, "decoupling", "rho_1e11", L_hint=lh)
    # tau_23 BC check at illustrative Mdot=0.35 (0.20 and 0.55 are already queued in C!)
    for sc in ["none", "akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
        queue_job(0.35, 40.0, sc, 0.4, 0.90, 0.65, 12.5, 15.0, 17.0, "decoupling", "tau_23", L_hint=7.3)
    # R_nu = 30 km invariance check at illustrative Mdot=0.35
    for sc in ["none", "akaho_bgk_3f"]:
        queue_job(0.35, 30.0, sc, 0.4, 0.90, 0.65, 12.5, 15.0, 17.0, "decoupling", "rho_1e11", L_hint=10.3)

    # --- F. r_ffc location & A/B depth sensitivity (at illustrative Mdot=0.20 & 0.55) ---
    for md, leb_r, lx_r, ee, eeb, ex, lh in [(0.20, 0.92, 0.85, 12.0, 14.5, 16.5, 5.2), (0.55, 0.88, 0.50, 13.0, 15.5, 17.5, 9.7)]:
        for ab in [0.15, 0.40, 0.80]:
            queue_job(md, 40.0, "none", ab, leb_r, lx_r, ee, eeb, ex, "decoupling", "rho_1e11", L_hint=lh)
            for rmode in ["decoupling", "mid", "gain"]:
                for sc in ["akaho_bgk_3f", "gt26_edep_3f", "gt26_fd_2f", "swap_tail_3f"]:
                    queue_job(md, 40.0, sc, ab, leb_r, lx_r, ee, eeb, ex, rmode, "rho_1e11", L_hint=lh)

    # --- G. Direct BG93 evaluation (rho_1e11 & tau_23) of all 11 swap-helping + 2 hindering 3D Fornax snapshots ---
    fornax_rep_list = [
        ("9M", 0.20), ("9M", 0.30), ("9M", 0.50), ("9M", 0.70),
        ("10M", 0.70), ("12M", 0.20), ("12M", 0.50), ("12M", 0.70),
        ("15M", 0.20), ("19M", 0.70), ("25M", 0.20), ("25M", 0.50), ("60M", 0.20),
    ]
    fornax_rep_rows = []
    for m_lbl, t_lbl in fornax_rep_list:
        rr = df_snap_out[(df_snap_out["model"] == m_lbl) & (np.abs(df_snap_out["t_s"] - t_lbl) < 1e-6)].iloc[0]
        fornax_rep_rows.append(rr)
        for bc in ["rho_1e11", "tau_23"]:
            for sc in ["none", "akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
                queue_job(
                    0.35, 40.0, sc, 0.4,
                    float(rr["Leb_over_Le"]), float(rr["Lx_over_Le"]),
                    float(rr["E_e_MeV"]), float(rr["E_eb_MeV"]), float(rr["E_x_MeV"]),
                    "decoupling", bc, L_hint=8.0,
                )

    # --- H. Direct BG93 verification for W_min = 0.10 & 0.70 at Ex/Ee = 1.35 (rho_1e11 & tau_23) ---
    for wt_dir in [0.10, 0.70]:
        for bc in ["rho_1e11", "tau_23"]:
            queue_job(0.35, 40.0, "none", 0.4, 0.90, 0.70, 12.0, 14.5, 16.2, "decoupling", bc, L_hint=7.9, W_min=wt_dir)
            for lx_r in lx_slice:
                for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
                    queue_job(0.35, 40.0, sc, 0.4, 0.90, lx_r, 12.0, 14.5, 16.2, "decoupling", bc, L_hint=7.9, W_min=wt_dir)

    # --- I. Direct BG93 tau_23 verification on 5 key/borderline Fornax snapshots at W_min = 0.10 & 0.70 ---
    fornax_wmin_border = [("9M", 0.20), ("9M", 0.30), ("12M", 0.50), ("12M", 0.70), ("60M", 0.20)]
    for m_lbl, t_lbl in fornax_wmin_border:
        rr = df_snap_out[(df_snap_out["model"] == m_lbl) & (np.abs(df_snap_out["t_s"] - t_lbl) < 1e-6)].iloc[0]
        for wt_dir in [0.10, 0.70]:
            for sc in ["none", "akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
                queue_job(
                    0.35, 40.0, sc, 0.4,
                    float(rr["Leb_over_Le"]), float(rr["Lx_over_Le"]),
                    float(rr["E_e_MeV"]), float(rr["E_eb_MeV"]), float(rr["E_x_MeV"]),
                    "decoupling", "tau_23", L_hint=8.0, W_min=wt_dir,
                )

    print(f"\n=== Running {len(jobs)} deduplicated BG93 L_crit solves across {args.workers} worker(s) ===")
    t_bg0 = time.time()
    cache = batch_solve_lcrit(jobs, workers=args.workers)
    print(f"  Completed {len(cache)} BG93 solves in {time.time() - t_bg0:.1f} s.")
    bg93_fallbacks = sum(1 for v in cache.values() if v is not None and v.get("fallback", False))
    assert bg93_fallbacks == 0, f"Unexpected BG93 fallbacks: {bg93_fallbacks}"

    def get_res(md, Rnu_km, sc, ab, leb_r, lx_r, ee, eeb, ex, rmode, bc, W_min=0.35):
        # For scheme=='none', L_crit depends neither on L_x/L_e (nor E_x) nor on r_ffc_mode; look up exact key or fallback
        k = make_key(md, Rnu_km, sc, ab, leb_r, lx_r, ee, eeb, ex, rmode, bc, W_min=W_min)
        return cache[k]

    # =========================================================================
    # Assemble & write all CSVs from cache
    # =========================================================================

    # 1. PRIMARY TABLE: spectral_ratio_Lcrit_grid.csv (Ex/Ee=1.35, Lx/Le=0.40..1.05, rho_1e11 & tau_23)
    print("\n=== Stage 2A: Primary Spectral-Ratio BG93 Table (Ex/Ee=1.35, ref Mdot=0.35) ===")
    spec_rows = []
    base_rho_s = get_res(0.35, 40.0, "none", 0.4, 0.90, 0.70, 12.0, 14.5, 16.2, "decoupling", "rho_1e11")
    base_tau_s = get_res(0.35, 40.0, "none", 0.4, 0.90, 0.70, 12.0, 14.5, 16.2, "decoupling", "tau_23")
    for lx_r in lx_slice:
        for bc, sc_list, base_r in [("rho_1e11", SCHEMES, base_rho_s), ("tau_23", tau_schemes, base_tau_s)]:
            for sc in sc_list:
                res = base_r if sc == "none" else get_res(0.35, 40.0, sc, 0.4, 0.90, lx_r, 12.0, 14.5, 16.2, "decoupling", bc)
                spec_rows.append({
                    "bc_mode": bc, "Mdot_ref_Msun_s": 0.35, "AB": 0.4, "r_ffc_mode": "decoupling",
                    "Lx_over_Le": lx_r, "Leb_over_Le": 0.90, "Ex_over_Ee": 1.35,
                    "E_e_MeV": 12.0, "E_eb_MeV": 14.5, "E_x_MeV": 16.2,
                    "scheme": sc,
                    "L_crit_52": res["L_crit_52"],
                    "dL_crit_pct": 100.0 * (res["L_crit_52"] / base_r["L_crit_52"] - 1.0),
                    "Rs_crit_km": res["Rs_crit_km"],
                    "R_gain_crit_km": res["R_gain_crit_km"],
                    "q_heat_ratio": res["q_heat_ratio"],
                    "kap_ratio": res["kap_ratio"],
                    "E_e_obs_MeV": res["E_obs_MeV"][0],
                    "dEe_obs_MeV": res["E_obs_MeV"][0] - 12.0,
                })
    df_spec = pd.DataFrame(spec_rows)
    df_spec.to_csv(os.path.join(args.out_dir, "spectral_ratio_Lcrit_grid.csv"), index=False)
    for lx_r in lx_slice:
        s_r = df_spec[(df_spec["Lx_over_Le"] == lx_r) & (df_spec["bc_mode"] == "rho_1e11")].set_index("scheme")["dL_crit_pct"]
        s_t = df_spec[(df_spec["Lx_over_Le"] == lx_r) & (df_spec["bc_mode"] == "tau_23")].set_index("scheme")["dL_crit_pct"]
        print(f"  Lx/Le={lx_r:.2f} | rho_1e11: BGK={s_r['akaho_bgk_3f']:+6.2f}% FD={s_r['gt26_fd_2f']:+6.2f}% Swap={s_r['swap_tail_3f']:+6.2f}% | "
              f"tau_23: BGK={s_t['akaho_bgk_3f']:+6.2f}% FD={s_t['gt26_fd_2f']:+6.2f}% Swap={s_t['swap_tail_3f']:+6.2f}%")

    # 2. 2D spectral-ratio surface (Ex/Ee in [1.20..1.50] x Lx/Le in [0.40..1.05]) + direct verification error
    surf_rows = []
    max_2d_rho_err_pp = 0.0
    max_2d_tau_err_pp = 0.0
    for ex_r in [1.20, 1.30, 1.35, 1.40, 1.50]:
        ex_v = 12.0 * ex_r
        for lx_r in lx_slice:
            se, seb, sx = build_source_spectra(E, wE, 1.0, 0.90, lx_r, 12.0, 14.5, ex_v)
            for sc in ["akaho_bgk_3f", "ect_power_2f", "gt26_edep_2f", "gt26_fd_2f", "swap_tail_3f"]:
                pk = eval_ffc_radial_factor(se, seb, sx, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15)
                dL_rho_exact = 100.0 * (1.0 / pk["q_heat_ratio"] - 1.0)
                op_fac = math.exp(float(sp_Leff(math.log(pk["kap1"])) - sp_Leff(math.log(pk["kap0"]))))
                dL_tau_semi = 100.0 * (op_fac / pk["q_heat_ratio"] - 1.0)
                k_rho = make_key(0.35, 40.0, sc, 0.4, 0.90, lx_r, 12.0, 14.5, ex_v, "decoupling", "rho_1e11")
                k_tau = make_key(0.35, 40.0, sc, 0.4, 0.90, lx_r, 12.0, 14.5, ex_v, "decoupling", "tau_23")
                dL_rho_dir = 100.0 * (cache[k_rho]["L_crit_52"] / base_rho_s["L_crit_52"] - 1.0) if k_rho in cache else np.nan
                dL_tau_dir = 100.0 * (cache[k_tau]["L_crit_52"] / base_tau_s["L_crit_52"] - 1.0) if k_tau in cache else np.nan
                if math.isfinite(dL_rho_dir):
                    max_2d_rho_err_pp = max(max_2d_rho_err_pp, abs(dL_rho_dir - dL_rho_exact))
                if math.isfinite(dL_tau_dir):
                    max_2d_tau_err_pp = max(max_2d_tau_err_pp, abs(dL_tau_dir - dL_tau_semi))
                surf_rows.append({
                    "Ex_over_Ee": ex_r, "Lx_over_Le": lx_r, "scheme": sc,
                    "q_heat_ratio": pk["q_heat_ratio"], "kap_ratio": pk["kap_ratio"],
                    "dL_rho_scaling_pct": dL_rho_exact, "dL_rho_direct_pct": dL_rho_dir,
                    "dL_tau23_decomp_pct": dL_tau_semi, "dL_tau23_direct_pct": dL_tau_dir,
                    "bc_shift_pp": (dL_tau_dir - dL_rho_dir) if (math.isfinite(dL_tau_dir) and math.isfinite(dL_rho_dir)) else (dL_tau_semi - dL_rho_exact),
                })
    df_surf = pd.DataFrame(surf_rows)
    df_surf.to_csv(os.path.join(args.out_dir, "spectral_ratio_2d_surface.csv"), index=False)
    print(f"  2D decomposition vs direct BG93 max diff: rho_1e11={max_2d_rho_err_pp:.4f} pp, tau_23={max_2d_tau_err_pp:.4f} pp")

    # 3. Direct Lx/Le sensitivity sweeps at fixed Mdot=0.20 & 0.55 (sensitivity_Lx_over_Le.csv)
    print("\n=== Stage 2B: Lx/Le Sensitivity at Fixed Mdot & Fixed-Spectra Mdot-Invariance ===")
    sens_lx_rows = []
    for md, leb_r, ee, eeb, ex, lx_list, _ in sens_lx_specs:
        for bc in ["rho_1e11", "tau_23"]:
            base_r = get_res(md, 40.0, "none", 0.4, leb_r, lx_list[0], ee, eeb, ex, "decoupling", bc)
            for lx_r in lx_list:
                for sc in ["none", "akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
                    res = base_r if sc == "none" else get_res(md, 40.0, sc, 0.4, leb_r, lx_r, ee, eeb, ex, "decoupling", bc)
                    sens_lx_rows.append({
                        "Mdot_Msun_s": md, "bc_mode": bc, "Lx_over_Le": lx_r,
                        "Leb_over_Le": leb_r, "Ex_over_Ee": ex / ee,
                        "E_e_MeV": ee, "E_eb_MeV": eeb, "E_x_MeV": ex,
                        "scheme": sc, "L_crit_52": res["L_crit_52"],
                        "dL_crit_pct": 100.0 * (res["L_crit_52"] / base_r["L_crit_52"] - 1.0),
                        "q_heat_ratio": res["q_heat_ratio"], "kap_ratio": res["kap_ratio"],
                    })
    df_sens_lx = pd.DataFrame(sens_lx_rows)
    df_sens_lx.to_csv(os.path.join(args.out_dir, "sensitivity_Lx_over_Le.csv"), index=False)
    for md in [0.20, 0.55]:
        print(f"  [Lx/Le sensitivity at fixed Mdot={md:.2f}, rho_1e11 & tau_23]:")
        sub = df_sens_lx[(df_sens_lx["Mdot_Msun_s"] == md) & (df_sens_lx["scheme"] != "none")]
        for lx_r in sorted(sub["Lx_over_Le"].unique()):
            sr = sub[(sub["Lx_over_Le"] == lx_r) & (sub["bc_mode"] == "rho_1e11")].set_index("scheme")["dL_crit_pct"]
            st = sub[(sub["Lx_over_Le"] == lx_r) & (sub["bc_mode"] == "tau_23")].set_index("scheme")["dL_crit_pct"]
            print(f"    Lx/Le={lx_r:.2f}: rho BGK={sr['akaho_bgk_3f']:+6.2f}% FD={sr['gt26_fd_2f']:+6.2f}% Swap={sr['swap_tail_3f']:+6.2f}% | "
                  f"tau23 BGK={st['akaho_bgk_3f']:+6.2f}% FD={st['gt26_fd_2f']:+6.2f}% Swap={st['swap_tail_3f']:+6.2f}%")

    # 4. Fixed-spectra Mdot-invariance check (mdot_invariance_check.csv)
    inv_rows = []
    for bc, rmode in [("rho_1e11", "decoupling"), ("tau_23", "decoupling"), ("rho_1e11", "mid"), ("rho_1e11", "gain")]:
        for md in mdot_list:
            base_r = get_res(md, 40.0, "none", 0.4, 0.90, 0.70, 12.0, 14.5, 16.2, "decoupling", bc)
            for sc in ["none", "akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
                res = base_r if sc == "none" else get_res(md, 40.0, sc, 0.4, 0.90, 0.70, 12.0, 14.5, 16.2, rmode, bc)
                inv_rows.append({
                    "bc_mode": bc, "r_ffc_mode": rmode, "Mdot_Msun_s": md,
                    "Lx_over_Le": 0.70, "Ex_over_Ee": 1.35, "scheme": sc,
                    "L_crit_52": res["L_crit_52"],
                    "dL_crit_pct": 100.0 * (res["L_crit_52"] / base_r["L_crit_52"] - 1.0),
                    "Rs_crit_km": res["Rs_crit_km"],
                    "q_heat_ratio": res["q_heat_ratio"], "kap_ratio": res["kap_ratio"],
                })
    df_inv = pd.DataFrame(inv_rows)
    df_inv.to_csv(os.path.join(args.out_dir, "mdot_invariance_check.csv"), index=False)
    print("  [Fixed-spectra Mdot-invariance summary (Lx/Le=0.70, Ex/Ee=1.35, Mdot=0.10-0.80)]:")
    for bc, rmode in [("rho_1e11", "decoupling"), ("tau_23", "decoupling"), ("rho_1e11", "mid"), ("rho_1e11", "gain")]:
        sub = df_inv[(df_inv["bc_mode"] == bc) & (df_inv["r_ffc_mode"] == rmode)]
        s_bgk = sub[sub["scheme"] == "akaho_bgk_3f"]["dL_crit_pct"]
        s_sw = sub[sub["scheme"] == "swap_tail_3f"]["dL_crit_pct"]
        print(f"    {bc:8s} {rmode:10s}: BGK=[{s_bgk.min():+.2f}%, {s_bgk.max():+.2f}%] (span {s_bgk.max()-s_bgk.min():.2f} pp) | "
              f"Swap=[{s_sw.min():+.2f}%, {s_sw.max():+.2f}%] (span {s_sw.max()-s_sw.min():.2f} pp)")

    # 5. Direct BG93 evaluation of 6 representative real 3D Fornax snapshots (fornax_bg93_tau23.csv)
    print("\n=== Stage 2C: Direct BG93 Evaluation of Representative Real 3D Fornax Snapshots ===")
    f_bg_rows = []
    for rr in fornax_rep_rows:
        for bc in ["rho_1e11", "tau_23"]:
            base_r = get_res(
                0.35, 40.0, "none", 0.4,
                float(rr["Leb_over_Le"]), float(rr["Lx_over_Le"]),
                float(rr["E_e_MeV"]), float(rr["E_eb_MeV"]), float(rr["E_x_MeV"]),
                "decoupling", bc,
            )
            for sc in ["none", "akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
                res = base_r if sc == "none" else get_res(
                    0.35, 40.0, sc, 0.4,
                    float(rr["Leb_over_Le"]), float(rr["Lx_over_Le"]),
                    float(rr["E_e_MeV"]), float(rr["E_eb_MeV"]), float(rr["E_x_MeV"]),
                    "decoupling", bc,
                )
                f_bg_rows.append({
                    "model": rr["model"], "t_s": float(rr["t_s"]), "bc_mode": bc,
                    "Mdot_ref_Msun_s": 0.35, "Lx_over_Le": float(rr["Lx_over_Le"]),
                    "Ex_over_Ee": float(rr["Ex_over_Ee"]), "scheme": sc,
                    "L_crit_52": res["L_crit_52"],
                    "dL_crit_pct": 100.0 * (res["L_crit_52"] / base_r["L_crit_52"] - 1.0),
                    "q_heat_ratio": res["q_heat_ratio"], "kap_ratio": res["kap_ratio"],
                })
    df_fbg = pd.DataFrame(f_bg_rows)
    df_fbg.to_csv(os.path.join(args.out_dir, "fornax_bg93_tau23.csv"), index=False)
    for m_lbl, t_lbl in fornax_rep_list:
        sub = df_fbg[(df_fbg["model"] == m_lbl) & (np.abs(df_fbg["t_s"] - t_lbl) < 1e-6)]
        sr = sub[sub["bc_mode"] == "rho_1e11"].set_index("scheme")["dL_crit_pct"]
        st = sub[sub["bc_mode"] == "tau_23"].set_index("scheme")["dL_crit_pct"]
        lx_v = float(sub["Lx_over_Le"].iloc[0]); ex_v = float(sub["Ex_over_Ee"].iloc[0])
        print(f"  {m_lbl:>3} t={t_lbl:.2f}s (Lx/Le={lx_v:.2f}, Ex/Ee={ex_v:.2f}): "
              f"rho BGK={sr['akaho_bgk_3f']:+6.2f}% Swap={sr['swap_tail_3f']:+6.2f}% | "
              f"tau23 BGK={st['akaho_bgk_3f']:+6.2f}% Swap={st['swap_tail_3f']:+6.2f}%")

    # 6. Illustrative 5-point trajectory & fixed_ratios_Lx070 (bg93_Lcrit_curves.csv)
    bg_rows = []
    for label, cfg_list in [
        ("illustrative_spectral_trajectory", [(md, leb, lx, ee, eeb, ex) for md, leb, lx, ee, eeb, ex, _ in illus_configs]),
        ("fixed_ratios_Lx070", [(md, 0.90, 0.70, 12.0, 14.5, 16.2) for md in mdot_list]),
    ]:
        for md, leb_r, lx_r, ee, eeb, ex in cfg_list:
            base = get_res(md, 40.0, "none", 0.4, leb_r, lx_r, ee, eeb, ex, "decoupling", "rho_1e11")
            for sc in SCHEMES:
                res = base if sc == "none" else get_res(md, 40.0, sc, 0.4, leb_r, lx_r, ee, eeb, ex, "decoupling", "rho_1e11")
                bg_rows.append({
                    "regime": label, "Mdot_Msun_s": md, "scheme": sc, "AB": 0.4, "r_ffc_mode": "decoupling",
                    "Lx_over_Le": lx_r, "Ex_over_Ee": ex / ee,
                    "L_crit_52": res["L_crit_52"],
                    "dL_crit_pct": 100.0 * (res["L_crit_52"] / base["L_crit_52"] - 1.0),
                    "Rs_crit_km": res["Rs_crit_km"],
                    "R_gain_crit_km": res["R_gain_crit_km"],
                    "Q_gain_crit_51": res["Q_gain_crit_51"],
                    "Q_cool_crit_51": res["Q_cool_crit_51"],
                    "q_heat_ratio": res["q_heat_ratio"],
                    "L_e_obs_52": res["L_obs_52"][0],
                    "L_eb_obs_52": res["L_obs_52"][1],
                    "L_x_obs_52": res["L_obs_52"][2],
                    "E_e_obs_MeV": res["E_obs_MeV"][0],
                    "E_eb_obs_MeV": res["E_obs_MeV"][1],
                    "E_x_obs_MeV": res["E_obs_MeV"][2],
                    "dEe_obs_MeV": res["E_obs_MeV"][0] - ee,
                })
    df_bg = pd.DataFrame(bg_rows)
    df_bg.to_csv(os.path.join(args.out_dir, "bg93_Lcrit_curves.csv"), index=False)
    sub_b = df_bg[(df_bg["regime"] == "fixed_ratios_Lx070") & (df_bg["scheme"] == "none")]
    alpha_bg93 = float(np.polyfit(np.log(sub_b["Mdot_Msun_s"]), np.log(sub_b["L_crit_52"]), 1)[0])
    print(f"\n  Benchmark base BG93 scaling (fixed spectra): L_crit ~ Mdot^{alpha_bg93:.3f}")

    # 7. r_ffc & A/B sensitivity (sensitivity_rffc_AB.csv)
    sens_rows = []
    for md, leb_r, lx_r, ee, eeb, ex in [(0.20, 0.92, 0.85, 12.0, 14.5, 16.5), (0.55, 0.88, 0.50, 13.0, 15.5, 17.5)]:
        for rmode in ["decoupling", "mid", "gain"]:
            for ab in [0.15, 0.40, 0.80]:
                base = get_res(md, 40.0, "none", ab, leb_r, lx_r, ee, eeb, ex, "decoupling", "rho_1e11")
                for sc in ["akaho_bgk_3f", "gt26_edep_3f", "gt26_fd_2f", "swap_tail_3f"]:
                    res = get_res(md, 40.0, sc, ab, leb_r, lx_r, ee, eeb, ex, rmode, "rho_1e11")
                    sens_rows.append({
                        "Mdot_Msun_s": md, "Lx_over_Le": lx_r, "Ex_over_Ee": ex / ee,
                        "r_ffc_mode": rmode, "AB": ab, "scheme": sc,
                        "L_crit_52": res["L_crit_52"],
                        "dL_crit_pct": 100.0 * (res["L_crit_52"] / base["L_crit_52"] - 1.0),
                        "Rs_crit_km": res["Rs_crit_km"],
                        "q_heat_ratio": res["q_heat_ratio"],
                    })
    df_sens = pd.DataFrame(sens_rows)
    df_sens.to_csv(os.path.join(args.out_dir, "sensitivity_rffc_AB.csv"), index=False)

    # 8. Stage 3: Fixed-(L, Mdot) stalled shock-radius response (fixed_L_shock_radius.csv)
    print("\n=== Stage 3: Stalled Shock-Radius Response Delta Rs/Rs at Fixed L ===")
    rs_rows = []
    for md, L_fix, leb_r, lx_r, ee, eeb, ex in [(0.20, 4.0e52, 0.92, 0.85, 12.0, 14.5, 16.5), (0.35, 5.8e52, 0.90, 0.65, 12.5, 15.0, 17.0)]:
        se, seb, sx = build_source_spectra(E, wE, L_fix, L_fix * leb_r, L_fix * lx_r, ee, eeb, ex)
        for sc in SCHEMES:
            pk = eval_ffc_radial_factor(se, seb, sx, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=ee / 3.15)
            def _rs_res(rs_km):
                sol = integrate_bg93_profile(rs_km * 1e5, M_pns, md * pb.M_SUN, R_nu, E, wE, pk, r_ffc_cm=None, n_r=150)
                return (math.log10(sol["rho_nu"]) - 11.0) if sol["ok"] else np.nan
            grid = np.linspace(55.0, 140.0, 18)
            vals = [_rs_res(float(g)) for g in grid]
            Rs_sol = np.nan
            for i in range(len(grid) - 1):
                if math.isfinite(vals[i]) and math.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] <= 0.0:
                    Rs_sol = float(brentq(_rs_res, float(grid[i]), float(grid[i + 1]), xtol=1e-3))
                    break
            rs_rows.append({
                "Mdot_Msun_s": md, "Lx_over_Le": lx_r, "Ex_over_Ee": ex / ee,
                "L_e_52": L_fix / 1e52, "scheme": sc, "Rs_km": Rs_sol,
                "q_heat_ratio": pk["q_heat_ratio"], "E_e_obs": pk["E_obs"][0], "L_e_obs_52": pk["L_obs"][0] / 1e52,
            })
    df_rs = pd.DataFrame(rs_rows)
    df_rs.to_csv(os.path.join(args.out_dir, "fixed_L_shock_radius.csv"), index=False)

    # 9. Stage 4: Clean Numerical Convergence Table + BC Summary + Extra Ablations
    print("\n=== Stage 4: Numerical Convergence Table & Physics Ablations ===")
    conv_rows = []
    se, seb, sx = build_source_spectra(E, wE, 4.0e52, 3.68e52, 3.40e52, 12.0, 14.5, 16.5)
    pk_b = eval_ffc_radial_factor(se, seb, sx, E, wE, mu, wmu, "akaho_bgk_3f", 0.4, R_nu, T_nue_eff=12.0 / 3.15)
    for label, kw in [
        ("Radau_1e-5", {"method": "radau", "rtol": 1e-5, "atol": 1e-7, "n_r": 150}),
        ("Radau_1e-6_prod", {"method": "radau", "rtol": 1e-6, "atol": 1e-8, "n_r": 300}),
        ("Radau_1e-9_ref", {"method": "radau", "rtol": 1e-9, "atol": 1e-11, "n_r": 600}),
        ("RK4_Nr=600_indep", {"method": "rk4", "n_r": 600}),
        ("RK4_Nr=1200_indep", {"method": "rk4", "n_r": 1200}),
    ]:
        sol = integrate_bg93_profile(1.2e7, M_pns, 0.20 * pb.M_SUN, R_nu, E, wE, pk_b, r_ffc_cm=None, **kw)
        conv_rows.append({
            "axis": "radial_ode", "setting": label,
            "rho_nu": sol["rho_nu"], "tau_nue": sol["tau_nue"], "Q_gain_51": sol["Q_gain_erg_s"] / 1e51,
            "q_akaho": pk_b["q_heat_ratio"], "q_gt26_edep_3f": pk_b["q_heat_ratio"],
            "q_gt26_fd_2f": np.nan, "q_swap_tail_3f": np.nan,
        })
        print(f"  [ODE] {label:18s}: rho_nu={sol['rho_nu']:.8e}  tau={sol['tau_nue']:.8f}  Qg={sol['Q_gain_erg_s']/1e51:.8f}")

    for nE, nMu in [(24, 32), (48, 32), (96, 32), (48, 16), (48, 64), (96, 64)]:
        Eg, wEg = pb.build_energy_grid(100.0, nE)
        xmg, wxmg = np.polynomial.legendre.leggauss(nMu)
        mg = 0.5 * (1.0 - mu0_cone) * xmg + 0.5 * (1.0 + mu0_cone)
        wmg = 0.5 * (1.0 - mu0_cone) * wxmg
        sg_e, sg_eb, sg_x = build_source_spectra(Eg, wEg, 4.0e52, 3.68e52, 3.40e52, 12.0, 14.5, 16.5)
        q_a = eval_ffc_radial_factor(sg_e, sg_eb, sg_x, Eg, wEg, mg, wmg, "akaho_bgk_3f", 0.4, R_nu, T_nue_eff=12.0 / 3.15)["q_heat_ratio"]
        q_g3 = eval_ffc_radial_factor(sg_e, sg_eb, sg_x, Eg, wEg, mg, wmg, "gt26_edep_3f", 0.4, R_nu, T_nue_eff=12.0 / 3.15)["q_heat_ratio"]
        q_fd = eval_ffc_radial_factor(sg_e, sg_eb, sg_x, Eg, wEg, mg, wmg, "gt26_fd_2f", 0.4, R_nu, T_nue_eff=12.0 / 3.15)["q_heat_ratio"]
        q_sw = eval_ffc_radial_factor(sg_e, sg_eb, sg_x, Eg, wEg, mg, wmg, "swap_tail_3f", 0.4, R_nu, T_nue_eff=12.0 / 3.15)["q_heat_ratio"]
        lbl = f"NE={nE}_Nmu={nMu}" + ("_prod" if (nE, nMu) == (48, 32) else ("_ref" if (nE, nMu) == (96, 64) else ""))
        conv_rows.append({
            "axis": "energy_angle", "setting": lbl,
            "rho_nu": np.nan, "tau_nue": np.nan, "Q_gain_51": np.nan,
            "q_akaho": q_a, "q_gt26_edep_3f": q_g3, "q_gt26_fd_2f": q_fd, "q_swap_tail_3f": q_sw,
        })
        print(f"  [E,m] {lbl:18s}: akaho={q_a:.6f}  gt26_3f={q_g3:.6f}  gt26_fd={q_fd:.6f}  swap={q_sw:.6f}")
    pd.DataFrame(conv_rows).to_csv(os.path.join(args.out_dir, "convergence_table.csv"), index=False)

    # BC checks at illustrative Mdot=0.20, 0.35, 0.55 + R_nu=30 km
    b_rho35 = get_res(0.35, 40.0, "none", 0.4, 0.90, 0.65, 12.5, 15.0, 17.0, "decoupling", "rho_1e11")
    a_rho35 = get_res(0.35, 40.0, "akaho_bgk_3f", 0.4, 0.90, 0.65, 12.5, 15.0, 17.0, "decoupling", "rho_1e11")
    b_tau35 = get_res(0.35, 40.0, "none", 0.4, 0.90, 0.65, 12.5, 15.0, 17.0, "decoupling", "tau_23")
    a_tau35 = get_res(0.35, 40.0, "akaho_bgk_3f", 0.4, 0.90, 0.65, 12.5, 15.0, 17.0, "decoupling", "tau_23")
    b_r30 = get_res(0.35, 30.0, "none", 0.4, 0.90, 0.65, 12.5, 15.0, 17.0, "decoupling", "rho_1e11")
    a_r30 = get_res(0.35, 30.0, "akaho_bgk_3f", 0.4, 0.90, 0.65, 12.5, 15.0, 17.0, "decoupling", "rho_1e11")
    bc_check = {
        "rho_1e11_R40": {"Lcrit_none": b_rho35["L_crit_52"], "dL_akaho_pct": 100.0 * (a_rho35["L_crit_52"] / b_rho35["L_crit_52"] - 1.0)},
        "tau_23_R40": {"Lcrit_none": b_tau35["L_crit_52"], "dL_akaho_pct": 100.0 * (a_tau35["L_crit_52"] / b_tau35["L_crit_52"] - 1.0)},
        "rho_1e11_R30": {"Lcrit_none": b_r30["L_crit_52"], "dL_akaho_pct": 100.0 * (a_r30["L_crit_52"] / b_r30["L_crit_52"] - 1.0)},
    }
    bc_check_all_mdot_tau23 = {}
    for md, leb_r, lx_r, ee, eeb, ex in [(0.20, 0.92, 0.85, 12.0, 14.5, 16.5), (0.35, 0.90, 0.65, 12.5, 15.0, 17.0), (0.55, 0.88, 0.50, 13.0, 15.5, 17.5)]:
        k_none = make_key(md, 40.0, "none", 0.4, leb_r, 0.45 if md == 0.20 else (0.40 if md == 0.55 else lx_r), ee, eeb, ex, "decoupling", "tau_23")
        bn = cache[k_none]
        for sc in ["none", "akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
            res = bn if sc == "none" else get_res(md, 40.0, sc, 0.4, leb_r, lx_r, ee, eeb, ex, "decoupling", "tau_23")
            bc_check_all_mdot_tau23[f"Mdot_{md:.2f}_{sc}"] = {
                "L_crit_52": res["L_crit_52"],
                "dL_crit_pct": 100.0 * (res["L_crit_52"] / bn["L_crit_52"] - 1.0),
            }

    # Extra physics ablations: oblique minor sector, non-separable R_nu(E), smooth r_ffc step
    se_a, seb_a, sx_a = build_source_spectra(E, wE, 4.0e52, 3.68e52, 3.40e52, 12.0, 14.5, 16.5)
    ab_extra = {}
    for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
        p_fwd = eval_ffc_radial_factor(se_a, seb_a, sx_a, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15, minor_at_forward=True, energy_dep_focus=False)
        p_obl = eval_ffc_radial_factor(se_a, seb_a, sx_a, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15, minor_at_forward=False, energy_dep_focus=False)
        p_nsep = eval_ffc_radial_factor(se_a, seb_a, sx_a, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15, minor_at_forward=True, energy_dep_focus=True)
        ab_extra[sc] = {
            "dQ_pct_fwd_sep": 100.0 * (p_fwd["q_heat_ratio"] - 1.0),
            "dQ_pct_oblique_sep": 100.0 * (p_obl["q_heat_ratio"] - 1.0),
            "dQ_pct_fwd_nonsep": 100.0 * (p_nsep["q_heat_ratio"] - 1.0),
        }
    sol_sharp = integrate_bg93_profile(1.2e7, M_pns, 0.20 * pb.M_SUN, R_nu, E, wE, pk_b, r_ffc_cm=1.5 * R_nu, n_r=300, smooth_width_cm=0.0)
    sol_sm5 = integrate_bg93_profile(1.2e7, M_pns, 0.20 * pb.M_SUN, R_nu, E, wE, pk_b, r_ffc_cm=1.5 * R_nu, n_r=300, smooth_width_cm=5.0e5)
    smooth_check = {
        "sharp_Q_gain_51": sol_sharp["Q_gain_erg_s"] / 1e51 if sol_sharp["ok"] else None,
        "smooth_5km_Q_gain_51": sol_sm5["Q_gain_erg_s"] / 1e51 if sol_sm5["ok"] else None,
        "sharp_tau": sol_sharp["tau_nue"] if sol_sharp["ok"] else None,
        "smooth_5km_tau": sol_sm5["tau_nue"] if sol_sm5["ok"] else None,
    }

    cons_audit = {}
    for sc in SCHEMES:
        pk = eval_ffc_radial_factor(s_e, s_eb, s_x, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15)
        cons_audit[sc] = pk["cons"]

    # Secondary-parameter sensitivity (L_eb/L_e and Y_e) & fine-Rs (0.2 km) tau_23 audit
    sec_and_rs = run_secondary_and_rs_checks(M_pns, R_nu, E, wE, mu, wmu)
    print("  [Secondary param sensitivity (Ex/Ee=1.35, AB=0.4)]:", sec_and_rs["secondary_param_sensitivity"])
    print("  [Fine-Rs (0.2 km) tau_23 audit]:", sec_and_rs["rs_grid_convergence_tau23"])

    # Extract key tau_23 bifurcation thresholds at Ex/Ee = 1.35 and 1.40
    bif_tau_summary = {}
    for ex_t in [1.35, 1.40]:
        sub_t = df_bif_tau[np.abs(df_bif_tau["Ex_over_Ee"] - ex_t) < 1e-6]
        bif_tau_summary[f"Ex_{ex_t:.2f}"] = {
            row["scheme"]: {
                "Lx_crit_rho_1e11": float(row["Lx_over_Le_crit_rho"]),
                "Lx_crit_tau_23": float(row["Lx_over_Le_crit_tau23"]),
                "bc_band_width": float(row["bc_band_width"]),
            }
            for _, row in sub_t.iterrows()
        }

    # Assemble Stage 2D: W_min critical-luminosity shifts (scaling/decomp + direct BG93 at W_min=0.10, 0.35, 0.70)
    print("\n=== Stage 2D: W_min Critical-Luminosity Shifts & Direct BG93 Verification ===")
    wmin_shift_rows = []
    wmin_dir_max_err_pp = {"rho_1e11": 0.0, "tau_23": 0.0}
    for wt in w_grid_main:
        b_rho_w = get_res(0.35, 40.0, "none", 0.4, 0.90, 0.70, 12.0, 14.5, 16.2, "decoupling", "rho_1e11", W_min=wt) if wt in (0.10, 0.35, 0.70) else None
        b_tau_w = get_res(0.35, 40.0, "none", 0.4, 0.90, 0.70, 12.0, 14.5, 16.2, "decoupling", "tau_23", W_min=wt) if wt in (0.10, 0.35, 0.70) else None
        for lx_r in lx_slice:
            se_w, seb_w, sx_w = build_source_spectra(E, wE, 1.0, 0.90, lx_r, 12.0, 14.5, 16.2)
            for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
                pk = eval_ffc_radial_factor(se_w, seb_w, sx_w, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15, W_min=wt)
                dL_r_sc = 100.0 * (1.0 / pk["q_heat_ratio"] - 1.0)
                op_f = math.exp(float(sp_Leff_fornax(math.log(pk["kap1"])) - sp_Leff_fornax(math.log(pk["kap0"]))))
                dL_t_dc = 100.0 * (op_f / pk["q_heat_ratio"] - 1.0)
                if wt in (0.10, 0.35, 0.70):
                    r_rho = get_res(0.35, 40.0, sc, 0.4, 0.90, lx_r, 12.0, 14.5, 16.2, "decoupling", "rho_1e11", W_min=wt)
                    r_tau = get_res(0.35, 40.0, sc, 0.4, 0.90, lx_r, 12.0, 14.5, 16.2, "decoupling", "tau_23", W_min=wt)
                    dL_r_dir = 100.0 * (r_rho["L_crit_52"] / b_rho_w["L_crit_52"] - 1.0)
                    dL_t_dir = 100.0 * (r_tau["L_crit_52"] / b_tau_w["L_crit_52"] - 1.0)
                    wmin_dir_max_err_pp["rho_1e11"] = max(wmin_dir_max_err_pp["rho_1e11"], abs(dL_r_dir - dL_r_sc))
                    wmin_dir_max_err_pp["tau_23"] = max(wmin_dir_max_err_pp["tau_23"], abs(dL_t_dir - dL_t_dc))
                else:
                    dL_r_dir, dL_t_dir = np.nan, np.nan
                wmin_shift_rows.append({
                    "W_min_target": wt, "W_min_actual": float(pk["cmeta"]["W_min"]),
                    "Mdot_ref_Msun_s": 0.35, "AB": 0.4, "Ex_over_Ee": 1.35, "Lx_over_Le": lx_r,
                    "scheme": sc, "q_heat_ratio": pk["q_heat_ratio"], "kap_ratio": pk["kap_ratio"],
                    "dL_rho_scaling_pct": dL_r_sc, "dL_rho_direct_pct": dL_r_dir,
                    "dL_tau23_decomp_pct": dL_t_dc, "dL_tau23_direct_pct": dL_t_dir,
                    "bc_shift_pp": (dL_t_dir - dL_r_dir) if math.isfinite(dL_t_dir) else (dL_t_dc - dL_r_sc),
                })
    df_wmin_shifts = pd.DataFrame(wmin_shift_rows)
    df_wmin_shifts.to_csv(os.path.join(args.out_dir, "sensitivity_Wmin_Lcrit_shifts.csv"), index=False)
    print(f"  Direct BG93 vs scaling/decomp max err across W_min in [0.10, 0.35, 0.70]: "
          f"rho_1e11={wmin_dir_max_err_pp['rho_1e11']:.5f} pp, tau_23={wmin_dir_max_err_pp['tau_23']:.4f} pp")

    # Direct BG93 tau_23 verification on 5 key/borderline Fornax snapshots at W_min = 0.10 & 0.70
    fornax_wmin_direct_tau23 = {}
    for m_lbl, t_lbl in fornax_wmin_border:
        rr = df_snap_out[(df_snap_out["model"] == m_lbl) & (np.abs(df_snap_out["t_s"] - t_lbl) < 1e-6)].iloc[0]
        rec_k = f"{m_lbl}_t{t_lbl:.2f}"
        fornax_wmin_direct_tau23[rec_k] = {}
        for wt_dir in [0.10, 0.70]:
            bn = get_res(
                0.35, 40.0, "none", 0.4,
                float(rr["Leb_over_Le"]), float(rr["Lx_over_Le"]),
                float(rr["E_e_MeV"]), float(rr["E_eb_MeV"]), float(rr["E_x_MeV"]),
                "decoupling", "tau_23", W_min=wt_dir,
            )
            w_d = {}
            for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
                rs = get_res(
                    0.35, 40.0, sc, 0.4,
                    float(rr["Leb_over_Le"]), float(rr["Lx_over_Le"]),
                    float(rr["E_e_MeV"]), float(rr["E_eb_MeV"]), float(rr["E_x_MeV"]),
                    "decoupling", "tau_23", W_min=wt_dir,
                )
                w_d[sc] = 100.0 * (rs["L_crit_52"] / bn["L_crit_52"] - 1.0)
            fornax_wmin_direct_tau23[rec_k][f"W_{wt_dir:.2f}"] = w_d
    print("  [Borderline Fornax direct BG93 tau_23 at W_min=0.10 & 0.70]:", fornax_wmin_direct_tau23)

    wmin_summary_ex135 = {}
    for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
        sub_w = df_wmin_thr[(df_wmin_thr["Ex_over_Ee"] == 1.35) & (df_wmin_thr["scheme"] == sc)]
        wmin_summary_ex135[sc] = {
            f"W_{r['W_min_target']:.2f}": {
                "W_act": float(r["W_min_actual"]),
                "Lx_crit_rho_1e11": float(r["Lx_crit_rho_1e11"]),
                "Lx_crit_tau_23": float(r["Lx_crit_tau_23"]),
                "bc_band_width": float(r["bc_band_width"]),
                "fornax_helping_rho_1e11": int(r["fornax_helping_rho_1e11"]),
                "fornax_helping_tau_23_decomp": int(r["fornax_helping_tau_23_decomp"]),
            }
            for _, r in sub_w.iterrows()
        }

    summary = {
        "problem_id": "PC-001513",
        "scope": "partial — 1D steady-state Burrows-Goshy (1993) accretion-shock + gain-layer hydrodynamics coupled to multi-angle, multi-energy FFC subgrid prescriptions with genuine ELN-XLN crossings (baseline A/B=0.4, W_min=0.35), quantified directly as a function of source spectral ratios (L_x/L_e, E_x/E_e), inner BC, minor crossing-sector angular weight W_min (0.10-0.70), r_FFC, and A/B. No 2D/3D fluid evolution, convection/SASI, or self-consistent ELN crossing generation.",
        "baseline_W_min_target": 0.35,
        "baseline_W_min_actual_Nmu32": float(wmin_fornax_counts[0.35]["W_act"]),
        "analytic_eindep_bif_check": {"lx_ana": lx_ana, "lx_bgk": lx_bgk, "lx_box": lx_box, "rel_err": ana_err},
        "unmixed_lum_recovery_err": lum_rec_err,
        "base_bg93_Mdot_exponent": alpha_bg93,
        "tau23_opacity_exponent_Mdot035": beta_kap,
        "spectral_2d_decomp_max_err_pp": {"rho_1e11": max_2d_rho_err_pp, "tau_23": max_2d_tau_err_pp},
        "bifurcation_thresholds_rho_vs_tau23": bif_tau_summary,
        "fornax_snapshots_count": int(len(df_snap_out)),
        "fornax_positive_counts": n_pos,
        "fornax_helping_counts_tau23_decomp": n_pos_tau23,
        "fornax_sign_flips_vs_akaho_bgk": n_flips,
        "wmin_sensitivity_Ex135": wmin_summary_ex135,
        "wmin_isotropic_ref": wmin_iso_ref,
        "wmin_analytic_formula_max_err": float(wmin_formula_max_err),
        "wmin_direct_bg93_max_err_pp": wmin_dir_max_err_pp,
        "wmin_vs_AB_check_BGK_Ex135": wmin_vs_AB,
        "wmin_oblique_check_BGK_Ex135": wmin_oblique,
        "wmin_Nmu64_check_BGK_Ex135": wmin_nmu64_check,
        "fornax_wmin_direct_tau23_borderline": fornax_wmin_direct_tau23,
        "ne_snapping_check_gt26_fd_2f": ne_snap_check,
        "bc_check_Mdot035": bc_check,
        "bc_check_all_mdot_tau23": bc_check_all_mdot_tau23,
        "extra_ablations": ab_extra,
        "smooth_rffc_check": smooth_check,
        "secondary_param_sensitivity": sec_and_rs["secondary_param_sensitivity"],
        "rs_grid_convergence_tau23": sec_and_rs["rs_grid_convergence_tau23"],
        "conservation_audit": cons_audit,
        "fallbacks": {"bifurcation": bif_fallbacks, "fornax": fornax_fallbacks, "wmin": wmin_fallbacks, "bg93": bg93_fallbacks},
        "runtime_sec": round(time.time() - t0_wall, 2),
    }
    with open(os.path.join(args.out_dir, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    make_figures(args.out_dir, df_bif, df_bif_tau, df_snap_out, df_spec, df_sens_lx, df_inv, df_sens, df_wmin_curve, df_wmin_thr, wmin_iso_ref["Ex_1.35"])
    print(f"\nDONE in {summary['runtime_sec']:.1f} s -> {args.out_dir}")


def run_secondary_and_rs_checks(M_pns, R_nu, E, wE, mu, wmu):
    """Audit (a) sensitivity of analytic BGK (L_x/L_e)_crit to L_eb/L_e and Y_e at E_x/E_e=1.35,
    and (b) fine-Rs (0.2 km) bounded peak resolution for tau_nue=2/3 around the 153.1 km cap corner.
    """
    sec = {}
    for leb, ye in [(0.85, 0.50), (0.90, 0.45), (0.90, 0.50), (0.90, 0.52), (0.95, 0.50)]:
        sec[f"Leb_{leb:.2f}_Ye_{ye:.2f}"] = float(
            analytic_eindep_Lx_crit(E, wE, mu, wmu, R_nu, leb, 12.0, 14.5, 16.2, 0.4, Ye=ye)
        )

    def _fine_lcrit_tau23(Mdot, sc, leb_r, lx_r, ee, eeb, ex):
        se_u, seb_u, sx_u = build_source_spectra(E, wE, 1.0, leb_r, lx_r, ee, eeb, ex)
        pk_u = eval_ffc_radial_factor(se_u, seb_u, sx_u, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=ee / 3.15)
        q0_u = pb.specific_heating_per_gram(E, wE, pk_u["u_e0_norm"], pk_u["u_eb0_norm"], Ye=0.5, use_wm=True)
        q1_u = pb.specific_heating_per_gram(E, wE, pk_u["u_e_norm"], pk_u["u_eb_norm"], Ye=0.5, use_wm=True)
        sig = pb.sigma_cc(E, "nue", use_wm=True)
        kap0 = 0.5 / pb.M_U_G * float(np.sum(wE * pk_u["u_e0_norm"] * sig)) / float(np.sum(wE * pk_u["u_e0_norm"]))
        kap1 = 0.5 / pb.M_U_G * float(np.sum(wE * pk_u["u_e_norm"] * sig)) / float(np.sum(wE * pk_u["u_e_norm"]))
        last = [None]

        def _solve_rs(rs_km):
            Rs = rs_km * 1e5
            f = lambda L52: _integrate_bc_residual(Rs, M_pns, Mdot, R_nu, q0_u * L52 * 1e52, q1_u * L52 * 1e52, kap0, kap1, bc_mode="tau_23")
            br = None
            if last[0] is not None:
                a, b = max(0.2, last[0] * 0.8), min(25.0, last[0] * 1.25)
                va, vb = f(a), f(b)
                if math.isfinite(va) and math.isfinite(vb) and va * vb <= 0.0:
                    br = (a, b)
            if br is None:
                Ls = np.geomspace(0.2, 25.0, 16)
                vp = f(float(Ls[0]))
                for i in range(len(Ls) - 1):
                    vc = f(float(Ls[i + 1]))
                    if math.isfinite(vp) and math.isfinite(vc) and vp * vc <= 0.0:
                        br = (float(Ls[i]), float(Ls[i + 1]))
                        break
                    vp = vc
            L = float(brentq(f, br[0], br[1], xtol=1e-5, rtol=1e-5))
            last[0] = L
            return L

        coarse = [110.0, 125.0, 138.0, 146.0, 151.0, 153.08, 155.0, 162.0, 175.0, 190.0]
        best_L, best_r = max((_solve_rs(r), r) for r in coarse)
        opt = minimize_scalar(lambda r: -_solve_rs(r), bounds=(max(100.0, best_r - 8.0), min(200.0, best_r + 8.0)), method="bounded", options={"xatol": 0.2})
        L_opt = -float(opt.fun)
        if L_opt > best_L:
            best_L, best_r = L_opt, float(opt.x)
        return best_L, best_r

    rs_conv = {}
    for md in [0.10, 0.20, 0.35, 0.55, 0.80]:
        L0, r0 = _fine_lcrit_tau23(md * pb.M_SUN, "none", 0.90, 0.70, 12.0, 14.5, 16.2)
        La, ra = _fine_lcrit_tau23(md * pb.M_SUN, "akaho_bgk_3f", 0.90, 0.70, 12.0, 14.5, 16.2)
        rs_conv[f"fixed_Lx070_Mdot_{md:.2f}"] = {
            "L0_52": L0, "Rs0_km": r0, "La_52": La, "Rsa_km": ra,
            "dL_bgk_pct": 100.0 * (La / L0 - 1.0),
        }
    L0i, r0i = _fine_lcrit_tau23(0.35 * pb.M_SUN, "none", 0.90, 0.65, 12.5, 15.0, 17.0)
    Lai, rai = _fine_lcrit_tau23(0.35 * pb.M_SUN, "akaho_bgk_3f", 0.90, 0.65, 12.5, 15.0, 17.0)
    rs_conv["illus_Mdot_0.35_Lx065_Ex136"] = {
        "L0_52": L0i, "Rs0_km": r0i, "La_52": Lai, "Rsa_km": rai,
        "dL_bgk_pct": 100.0 * (Lai / L0i - 1.0),
    }
    return {"secondary_param_sensitivity": sec, "rs_grid_convergence_tau23": rs_conv}


def make_figures(out_dir, df_bif, df_bif_tau, df_snap, df_spec, df_sens_lx, df_inv, df_sens, df_wmin_curve, df_wmin_thr, lx_iso_135):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})
    colors = {
        "none": "#222222", "akaho_bgk_3f": "#1f77b4", "ect_box_2f": "#9467bd",
        "ect_power_2f": "#8c564b", "gt26_edep_2f": "#2ca02c", "gt26_edep_3f": "#17becf",
        "gt26_fd_2f": "#ff7f0e", "swap_tail_3f": "#d62728",
    }

    # Fig 1: Bifurcation curves in (Ex/Ee, Lx/Le) for rho=1e11 (solid) & tau_nue=2/3 (dashed) + 33 Fornax snapshots
    fig, ax = plt.subplots(figsize=(8.6, 5.4))
    for sc in ["akaho_bgk_3f", "ect_power_2f", "gt26_edep_2f", "gt26_fd_2f", "swap_tail_3f"]:
        sub = df_bif[df_bif["scheme"] == sc].dropna()
        ax.plot(sub["Ex_over_Ee"], sub["Lx_over_Le_crit"], lw=2.0, color=colors[sc], label=f"{SCHEME_LABELS[sc]} ($\\rho=10^{{11}}$)")
    for sc in ["akaho_bgk_3f", "swap_tail_3f"]:
        sub_t = df_bif_tau[df_bif_tau["scheme"] == sc].dropna()
        ax.plot(sub_t["Ex_over_Ee"], sub_t["Lx_over_Le_crit_tau23"], lw=1.8, ls="--", color=colors[sc], label=f"{SCHEME_LABELS[sc]} ($\\tau_{{\\nu_e}}=2/3$)")
    # Shade inner-BC sign-flip band for BGK
    sub_bgk = df_bif_tau[df_bif_tau["scheme"] == "akaho_bgk_3f"].dropna()
    ax.fill_between(sub_bgk["Ex_over_Ee"], sub_bgk["Lx_over_Le_crit_rho"], sub_bgk["Lx_over_Le_crit_tau23"], color=colors["akaho_bgk_3f"], alpha=0.12, label="BGK inner-BC sign-flip band")
    for t_s, mk in [(0.20, "o"), (0.30, "s"), (0.50, "^"), (0.70, "D")]:
        ss = df_snap[df_snap["t_s"] == t_s]
        ax.scatter(ss["Ex_over_Ee"], ss["Lx_over_Le"], marker=mk, s=42, alpha=0.85, edgecolor="k", lw=0.5, label=f"Fornax 3D t={t_s:.2f} s")
    ax.set_xlabel(r"Mean energy ratio $\langle E_{\nu_x}\rangle / \langle E_{\nu_e}\rangle$")
    ax.set_ylabel(r"Single-species luminosity ratio $L_{\nu_x} / L_{\nu_e}$")
    ax.set_title(r"BG93 Critical-Luminosity Bifurcation ($A/B=0.4,\; W_{\min}=0.35$): Enhance Above, Suppress Below")
    ax.set_xlim(1.0, 1.85)
    ax.set_ylim(0.25, 1.55)
    ax.legend(fontsize=7.2, ncol=2, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig1_bifurcation_map_fornax.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Primary spectral-ratio dependence + Mdot-invariance vs Lx/Le-sensitivity diagnostic
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.0))
    ax = axes[0]
    sub_r = df_spec[df_spec["bc_mode"] == "rho_1e11"]
    sub_t = df_spec[df_spec["bc_mode"] == "tau_23"]
    for sc in ["akaho_bgk_3f", "ect_power_2f", "gt26_edep_2f", "gt26_fd_2f", "swap_tail_3f"]:
        s = sub_r[sub_r["scheme"] == sc].sort_values("Lx_over_Le")
        ax.plot(s["Lx_over_Le"], s["dL_crit_pct"], "o-", lw=1.9, ms=4.5, color=colors[sc], label=SCHEME_LABELS[sc])
    for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
        s = sub_t[sub_t["scheme"] == sc].sort_values("Lx_over_Le")
        ax.plot(s["Lx_over_Le"], s["dL_crit_pct"], "s--", lw=1.4, ms=3.5, alpha=0.85, color=colors[sc], label=f"{SCHEME_LABELS[sc]} ($\\tau=2/3$)")
    ax.axhline(0.0, color="k", lw=1.0, ls=":")
    ax.axvspan(0.42, 0.95, color="#cccccc", alpha=0.18, label="3D Fornax 33-snapshot $L_x/L_e$ range")
    ax.set_xlabel(r"Source luminosity ratio $L_{\nu_x} / L_{\nu_e}$ (at $\langle E_{\nu_x}\rangle/\langle E_{\nu_e}\rangle = 1.35$)")
    ax.set_ylabel(r"$\Delta L_{\nu_e,\mathrm{crit}} / L_{\nu_e,\mathrm{crit}}$ [%]  (<0 helps shock revival)")
    ax.set_title(r"Primary Dependence on $L_{\nu_x}/L_{\nu_e}$ & Inner BC ($A/B=0.4,\; W_{\min}=0.35$)")
    ax.legend(fontsize=6.7, loc="upper right", framealpha=0.92)

    ax = axes[1]
    for (bc, rm, ls, mk, lbl) in [
        ("rho_1e11", "decoupling", "-", "o", r"Fixed spectra ($L_x/L_e=0.70, E_x/E_e=1.35$): BGK, $\rho=10^{11}$"),
        ("tau_23", "decoupling", "--", "s", r"Fixed spectra ($0.70, 1.35$): BGK, $\tau_{\nu_e}=2/3$"),
        ("rho_1e11", "gain", ":", "^", r"Fixed spectra ($0.70, 1.35$): BGK, $\rho=10^{11}$, gain $r_{\mathrm{FFC}}$"),
    ]:
        s = df_inv[(df_inv["bc_mode"] == bc) & (df_inv["r_ffc_mode"] == rm) & (df_inv["scheme"] == "akaho_bgk_3f")].sort_values("Mdot_Msun_s")
        ax.plot(s["Mdot_Msun_s"], s["dL_crit_pct"], ls=ls, marker=mk, lw=1.8, color=colors["akaho_bgk_3f"], label=lbl)
    for md, col, xoff_lo, xoff_hi in [(0.20, "#d62728", 0.018, 0.018), (0.55, "#2ca02c", 0.018, -0.155)]:
        s = df_sens_lx[(df_sens_lx["Mdot_Msun_s"] == md) & (df_sens_lx["bc_mode"] == "rho_1e11") & (df_sens_lx["scheme"] == "akaho_bgk_3f")].sort_values("Lx_over_Le")
        ax.plot(np.full(len(s), md), s["dL_crit_pct"], "o-", lw=2.4, ms=5.5, color=col,
                label=rf"Varying $L_x/L_e \in [{s['Lx_over_Le'].min():.2f}, {s['Lx_over_Le'].max():.2f}]$ at fixed $\dot{{M}}={md:.2f}$")
        lo_r, hi_r = s.iloc[0], s.iloc[-1]
        ax.annotate(f"$L_x/L_e={lo_r['Lx_over_Le']:.2f}$", (md + xoff_lo, lo_r["dL_crit_pct"] - 0.5), fontsize=7.8, color=col)
        ax.annotate(f"$L_x/L_e={hi_r['Lx_over_Le']:.2f}$", (md + xoff_hi, hi_r["dL_crit_pct"] - 0.5), fontsize=7.8, color=col)
    ax.axhline(0.0, color="k", lw=1.0, ls=":")
    ax.set_xlabel(r"Mass accretion rate $\dot{M}$ [$M_\odot\,\mathrm{s}^{-1}$]")
    ax.set_ylabel(r"BGK $\Delta L_{\nu_e,\mathrm{crit}} / L_{\nu_e,\mathrm{crit}}$ [%]")
    ax.set_title(r"$\dot{M}$-Invariance at Fixed Spectra vs. $L_x/L_e$ Sign Reversal ($W_{\min}=0.35$)")
    ax.set_xlim(0.05, 0.88)
    ax.set_ylim(-23.5, 20.5)
    ax.legend(fontsize=6.8, loc="lower right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig2_bg93_Lcrit_bifurcation.png"), dpi=160)
    plt.close(fig)

    # Fig 3: r_ffc location sensitivity at enhancing vs suppressing spectral states
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.4), sharey=True)
    panel_meta = [
        (0.20, r"$L_x/L_e=0.85,\; E_x/E_e=1.375$ (illustrative $\dot{M}=0.20$, $A/B=0.4,\; W_{\min}=0.35$)"),
        (0.55, r"$L_x/L_e=0.50,\; E_x/E_e=1.346$ (illustrative $\dot{M}=0.55$, $A/B=0.4,\; W_{\min}=0.35$)"),
    ]
    for ax, (md, title) in zip(axes, panel_meta):
        ss = df_sens[(df_sens["Mdot_Msun_s"] == md) & (df_sens["AB"] == 0.40)]
        r_order = ["decoupling", "mid", "gain"]
        x = np.arange(len(r_order))
        w = 0.25
        for j, sc in enumerate(["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]):
            vals = [float(ss[(ss["r_ffc_mode"] == rm) & (ss["scheme"] == sc)]["dL_crit_pct"].iloc[0]) for rm in r_order]
            ax.bar(x + (j - 1) * w, vals, width=w, color=colors[sc], edgecolor="#333", label=SCHEME_LABELS[sc])
        ax.axhline(0.0, color="k", lw=0.9)
        ax.set_xticks(x)
        ax.set_xticklabels(["Decoupling\n(all r)", "Mid\n(r>=1.5 R_nu)", "Gain\n(r>=0.55 R_s)"])
        ax.set_title(title, fontsize=9.2)
        ax.legend(fontsize=7.5)
    axes[0].set_ylabel(r"$\Delta L_{\nu_e,\mathrm{crit}} / L_{\nu_e,\mathrm{crit}}$ [%]")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig3_rffc_sensitivity.png"), dpi=160)
    plt.close(fig)

    # Fig 4: Minor crossing-sector angular weight W_min sensitivity (thresholds + 3D Fornax helping counts)
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.8))
    ax = axes[0]
    for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
        s = df_wmin_curve[df_wmin_curve["scheme"] == sc].sort_values("W_min_target")
        ax.plot(s["W_min_target"], s["Lx_crit_rho_1e11"], "o-", lw=2.0, ms=4.5, color=colors[sc], label=f"{SCHEME_LABELS[sc]} ($\\rho=10^{{11}}$)")
        ax.plot(s["W_min_target"], s["Lx_crit_tau_23"], "s--", lw=1.5, ms=3.5, alpha=0.85, color=colors[sc], label=f"{SCHEME_LABELS[sc]} ($\\tau_{{\\nu_e}}=2/3$)")
    ax.axhline(lx_iso_135, color="#555555", lw=1.2, ls=":", label=rf"Isotropic mixing limit ($L_x/L_e={lx_iso_135:.3f}$)")
    ax.axvline(0.35, color="#888888", lw=1.1, ls="-.", alpha=0.7, label=r"Baseline $W_{\min}=0.35$")
    ax.set_xlabel(r"Minor crossing-sector angular weight $W_{\min}$ (target)")
    ax.set_ylabel(r"Zero-crossing threshold $(L_{\nu_x}/L_{\nu_e})_{\mathrm{crit}}$")
    ax.set_title(r"Zero-Crossing Threshold vs. $W_{\min}$ ($\langle E_{\nu_x}\rangle/\langle E_{\nu_e}\rangle=1.35,\; A/B=0.4$)")
    ax.set_xlim(0.03, 0.83)
    ax.set_ylim(0.49, 0.82)
    ax.legend(fontsize=6.9, loc="upper right", framealpha=0.92)

    ax = axes[1]
    sub_f = df_wmin_thr[df_wmin_thr["Ex_over_Ee"] == 1.35]
    for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
        s = sub_f[sub_f["scheme"] == sc].sort_values("W_min_target")
        ax.plot(s["W_min_target"], s["fornax_helping_rho_1e11"], "o-", lw=2.1, ms=5.5, color=colors[sc], label=f"{SCHEME_LABELS[sc]} ($\\rho=10^{{11}}$)")
        ax.plot(s["W_min_target"], s["fornax_helping_tau_23_decomp"], "s--", lw=1.6, ms=4.5, alpha=0.85, color=colors[sc], label=f"{SCHEME_LABELS[sc]} ($\\tau_{{\\nu_e}}=2/3$)")
    ax.axvline(0.35, color="#888888", lw=1.1, ls="-.", alpha=0.7, label=r"Baseline $W_{\min}=0.35$")
    ax.set_xlabel(r"Minor crossing-sector angular weight $W_{\min}$ (target)")
    ax.set_ylabel(r"Helping 3D Fornax snapshots (out of 33)")
    ax.set_title(r"3D Fornax Helping Count vs. $W_{\min}$ ($A/B=0.4$, both inner BCs)")
    ax.set_xlim(0.05, 0.75)
    ax.set_ylim(0, 23)
    ax.set_yticks(range(0, 24, 3))
    ax.legend(fontsize=7.1, loc="upper left", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig4_wmin_sensitivity.png"), dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()

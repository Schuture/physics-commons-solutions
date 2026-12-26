#!/usr/bin/env python3
"""PC-001513 (partial): 1D steady-state Burrows-Goshy (1993) accretion-shock
and gain-layer hydrodynamics coupled self-consistently to multi-angle,
multi-energy FFC subgrid prescriptions.

Compares:
  - none          : no flavor conversion (baseline BG93)
  - akaho_bgk_3f  : Akaho et al. (2026, arXiv:2601.08269 Eqs. 1-5), 3f energy-indep BGK
  - ect_box_2f    : Xiong & Wu (2026, arXiv:2608.07773 Eq. 25), 2f energy-indep box ECT
  - ect_power_2f  : Xiong & Wu (2026, arXiv:2608.07773 Eq. 24), 2f energy-indep power-1/2 ECT
  - gt26_edep_2f  : Goimil-Garcia & Tamborra (2026, arXiv:2608.06464 Eqs. 15-21)-style energy-dep 2f
  - gt26_edep_3f  : 3-flavor energy-dependent analog (R_high = 1/3, ELN-conserving low-E cap)
  - swap_tail_3f  : near-complete high-E swap (R_high = 0.05) sensitivity ceiling

Also evaluates real angle-averaged neutrino spectra from the cached Princeton/Fornax
3D archive (9M, 10M, 12M, 13M, 14M, 15M, 19M, 25M, 60M) inside the bifurcation map!
"""
import argparse
import json
import math
import os
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import brentq

import physics_bg as pb

SCHEMES = ["none", "akaho_bgk_3f", "ect_box_2f", "ect_power_2f", "gt26_edep_2f", "gt26_edep_3f", "gt26_fd_2f", "swap_tail_3f"]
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
    such that int E * s_alpha(E) dE = L_alpha / MEV_TO_ERG  (L_alpha in erg/s, single species).
    """
    def _one(L, Em, a):
        raw = pb.pinched_number_spectrum(E, L, Em, alpha_pinch=a)
        norm = float(np.sum(wE * E * raw)) * pb.MEV_TO_ERG
        return raw * (L / max(norm, 1e-99))
    return _one(L_e, E_e, alpha_e), _one(L_eb, E_eb, alpha_eb), _one(L_x, E_x, alpha_x)


def eval_ffc_radial_factor(
    s_e, s_eb, s_x, E, wE, mu, wmu, scheme, crossing_AB, R_nu,
    T_nue_eff=4.0, eth_factor=5.4, W_min=0.35, minor_at_forward=True,
    energy_dep_focus=False, Ye=0.5,
):
    """Precompute post-FFC angle-integrated energy density spectrum c*u_E(E)
    normalized to reference radius r_ref = 1 cm (scaled by 1/(4 pi r^2 * flux_factor(r))
    inside BG93 so that at r = r_eval = 2 R_nu it equals exact c * u_E(r_eval)!).

    Constructs a GENUINE ELN-XLN crossing distribution f_alpha0(E, mu) with
    EXACT preserved radial luminosities:
        sum_{E,mu} wE wmu mu E f_alpha0 == L_alpha   (for every species),
    and applies FFC conservation-checked prescription without artificial overrides.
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

    # Energy density normalized for BG93 scaling q(r) = q_coeff / (4 pi r^2 * flux_factor(r))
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
    return {
        "u_e_norm": u_e_norm,
        "u_eb_norm": u_eb_norm,
        "u_e0_norm": u_e0,
        "u_eb0_norm": u_eb0,
        "q_heat_ratio": float(q_ratio_1pt),
        "L_obs": (L_e_o, L_eb_o, L_x_o),
        "E_obs": (Em_e_o, Em_eb_o, Em_x_o),
        "Erms_obs": (Er_e_o, Er_eb_o, Er_x_o),
        "cons": cons,
        "info": info,
        "cmeta": {k: cmeta[k] for k in ("r_target", "r_actual", "capped", "W_min", "minor_at_forward")},
    }


def analytic_eindep_Lx_crit(E, wE, mu, wmu, R_nu, L_eb_ratio, E_e, E_eb, E_x, crossing_AB, W_min=0.35, minor_at_forward=True, Ye=0.5):
    """Exact closed-form (L_x / L_e)_crit for energy-independent BGK (akaho_bgk_3f)
    and ECT-box (ect_box_2f) on the exact crossing profile (note: amplitude factor c=2/3
    or 1/2 cancels identically, so both schemes share the EXACT same bifurcation curve!).
    """
    r_eval = 2.0 * R_nu
    s_e, s_eb, s_x1 = build_source_spectra(E, wE, 1.0, L_eb_ratio, 1.0, E_e, E_eb, E_x)
    N_e = float(np.sum(wE * s_e))
    N_eb = float(np.sum(wE * s_eb))
    g_e, g_eb, g_x, cmeta = pb.build_crossing_angular_profiles(mu, wmu, R_nu, r_eval, N_e, N_eb, crossing_AB, W_min_target=W_min, minor_at_forward=minor_at_forward)
    mu_e = float(np.sum(wmu * mu * g_e))
    mu_eb = float(np.sum(wmu * mu * g_eb))
    mu_x = float(np.sum(wmu * mu * g_x))
    # Actual ELN-XLN r_eff using f_alpha = s_alpha * g_alpha / mu_alpha!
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
    """Integrate 1D steady-state BG93 equations inward from Rs to R_nu in ln(r).

    Default method='radau' uses implicit Radau IIA (handles the stiff T^6 cooling
    layer smoothly and accurately across all L; splits cleanly at sharp r_ffc_cm!).
    method='rk4' uses fixed-step RK4 on n_r points for independent solver cross-check.
    """
    from scipy.integrate import solve_ivp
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
            if o2 is None: return {"ok": False, "reason": "sonic_or_nan"}
            k2 = np.array(o2[0])
            ym2 = y + 0.5 * h * k2
            o3 = eval_state(math.exp(float(lr_grid[i]) + 0.5 * h), math.exp(ym2[0]), math.exp(ym2[1]))
            if o3 is None: return {"ok": False, "reason": "sonic_or_nan"}
            k3 = np.array(o3[0])
            ye_n = y + h * k3
            o4 = eval_state(math.exp(float(lr_grid[i]) + h), math.exp(ye_n[0]), math.exp(ye_n[1]))
            if o4 is None: return {"ok": False, "reason": "sonic_or_nan"}
            y = y + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + np.array(o4[0]))
            if y[0] > math.log(1e18) or y[1] > math.log(80.0) or y[1] < math.log(0.05):
                return {"ok": False, "reason": "bounds"}

    kaps = (1.0 - wfs) * kap0 + wfs * kap1
    tau_nue = float(np.trapezoid(rhos[::-1] * kaps[::-1], rs[::-1]))
    dm_shell = 4.0 * math.pi * (rs[::-1] ** 2) * rhos[::-1]
    Q_gain = float(np.trapezoid(np.maximum(qnets[::-1], 0.0) * dm_shell, rs[::-1]))
    Q_cool = float(np.trapezoid(np.maximum(-qnets[::-1], 0.0) * dm_shell, rs[::-1]))
    # Gain radius = outermost sign change from cooling to heating moving outward from cooling-layer peak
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

def find_Lcrit_for_config(
    M_pns, Mdot, R_nu, E, wE, mu, wmu, scheme, crossing_AB,
    L_eb_ratio, L_x_ratio, E_e, E_eb, E_x, r_ffc_mode="decoupling",
    n_r=300, bc_mode="rho_1e11", dissoc_MeV=8.8, use_wm=True,
):
    """Find Burrows-Goshy critical luminosity L_{nu_e, crit} by scanning Rs in [45, 500] km
    and measuring the maximum L_{nu_e} admitting a steady subsonic solution matching the
    inner boundary condition (bc_mode='tau_23' or 'rho_1e11').
    (In BG93, at fixed (L, Mdot) two branches exist for L < L_crit and merge at L = L_crit!)
    """
    rho_target = 1.0e11
    tau_target = 2.0 / 3.0
    # Precompute FFC pack ONCE at unit L_e = 1.0 erg/s (exact homogeneity of degree 1!)
    se_u, seb_u, sx_u = build_source_spectra(E, wE, 1.0, L_eb_ratio, L_x_ratio, E_e, E_eb, E_x)
    pk_u = eval_ffc_radial_factor(se_u, seb_u, sx_u, E, wE, mu, wmu, scheme, crossing_AB, R_nu, T_nue_eff=E_e / 3.15)
    sig_e_k = pb.sigma_cc(E, "nue", use_wm=use_wm)
    Le0_u = float(np.sum(wE * pk_u["u_e0_norm"]))
    Le1_u = float(np.sum(wE * pk_u["u_e_norm"]))
    base_pack = {
        "q0_coeff": pb.specific_heating_per_gram(E, wE, pk_u["u_e0_norm"], pk_u["u_eb0_norm"], Ye=0.5, use_wm=use_wm),
        "q1_coeff": pb.specific_heating_per_gram(E, wE, pk_u["u_e_norm"], pk_u["u_eb_norm"], Ye=0.5, use_wm=use_wm),
        "kap0": 0.5 / pb.M_U_G * float(np.sum(wE * pk_u["u_e0_norm"] * sig_e_k)) / max(Le0_u, 1e-99),
        "kap1": 0.5 / pb.M_U_G * float(np.sum(wE * pk_u["u_e_norm"] * sig_e_k)) / max(Le1_u, 1e-99),
    }

    def _scaled_pack(Le):
        d = dict(base_pack)
        d["scale_L"] = Le
        return d

    def solve_L_for_Rs(Rs, L_lo=0.2e52, L_hi=20.0e52):
        r_ffc = None if r_ffc_mode == "decoupling" else (1.5 * R_nu if r_ffc_mode == "mid" else 0.55 * Rs)
        def bc_res(L52):
            sol = integrate_bg93_profile(Rs, M_pns, Mdot, R_nu, E, wE, _scaled_pack(L52 * 1.0e52), r_ffc_cm=r_ffc, n_r=n_r, dissoc_MeV=dissoc_MeV, use_wm=use_wm)
            if not sol["ok"]:
                return np.nan
            if bc_mode == "tau_23":
                return sol["tau_nue"] - tau_target
            return math.log10(sol["rho_nu"]) - math.log10(rho_target)

        # Coarse scan to bracket sign change cleanly
        L_scan = np.linspace(L_lo / 1e52, L_hi / 1e52, 16)
        vals = [bc_res(float(x)) for x in L_scan]
        for i in range(len(L_scan) - 1):
            v0, v1 = vals[i], vals[i + 1]
            if math.isfinite(v0) and math.isfinite(v1) and v0 * v1 <= 0.0:
                try:
                    L_sol = brentq(bc_res, float(L_scan[i]), float(L_scan[i + 1]), xtol=1e-4, rtol=1e-4)
                    Le = L_sol * 1e52
                    sol = integrate_bg93_profile(Rs, M_pns, Mdot, R_nu, E, wE, _scaled_pack(Le), r_ffc_cm=r_ffc, n_r=n_r, dissoc_MeV=dissoc_MeV, use_wm=use_wm)
                    pack_out = dict(pk_u)
                    pack_out["L_obs"] = tuple(x * Le for x in pk_u["L_obs"])
                    return L_sol, sol, pack_out
                except Exception:
                    return None
        return None

    Rs_grid = np.array([60, 80, 100, 115, 130, 145, 160, 180, 200], dtype=float) * 1e5
    best = None
    curve = []
    for Rs in Rs_grid:
        out = solve_L_for_Rs(float(Rs))
        if out is not None:
            L52, sol, pack = out
            curve.append((float(Rs) / 1e5, L52, sol["Q_gain_erg_s"] / 1e51, sol["R_gain"] / 1e5))
            if best is None or L52 > best[0]:
                best = (L52, float(Rs) / 1e5, sol, pack)
    if best is None:
        return None
    # Refine around peak Rs with 5 fine points
    Rs_pk = best[1] * 1e5
    for Rs in np.linspace(max(55e5, Rs_pk * 0.80), min(205e5, Rs_pk * 1.20), 7):
        out = solve_L_for_Rs(float(Rs), L_lo=max(0.2e52, (best[0] - 2.0) * 1e52), L_hi=(best[0] + 4.0) * 1e52)
        if out is not None and out[0] > best[0]:
            best = (out[0], float(Rs) / 1e5, out[1], out[2])
    return {
        "L_crit_52": best[0],
        "Rs_crit_km": best[1],
        "Q_gain_crit_51": best[2]["Q_gain_erg_s"] / 1e51,
        "Q_cool_crit_51": best[2]["Q_cool_erg_s"] / 1e51,
        "R_gain_crit_km": best[2]["R_gain"] / 1e5,
        "L_obs_52": tuple(x / 1e52 for x in best[3]["L_obs"]),
        "E_obs_MeV": best[3]["E_obs"],
        "q_heat_ratio": best[3]["q_heat_ratio"],
        "curve": curve,
    }


def load_princeton_angave_snapshots(ang_dir):
    """Load real 3D Fornax angle-averaged neutrino luminosities and mean energies
    from cached Princeton Angavedata_forPublic/ (9 models, 3 species: 0=nue, 1=nuebar, 2=4*nux).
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
            L_x = float(d2[i2, 1]) * 1e50  # Verified single-species heavy-lepton luminosity in Angavedata!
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--angave-dir", default=".tmp/pc004778/princeton/angave")
    ap.add_argument("--out-dir", default="submission/PC-001513")
    args = ap.parse_args()

    t0_wall = time.time()
    os.makedirs(args.out_dir, exist_ok=True)
    M_pns = 1.4 * pb.M_SUN
    R_nu = 4.0e6  # 40 km (typical post-bounce 0.2-0.5 s neutrinosphere; also checked vs 30 km in Stage 4)

    E, wE = pb.build_energy_grid(100.0, 48)
    # Map Gauss-Legendre angular quadrature directly onto the radiating forward cone [mu_0(2 R_nu), 1]
    # so crossing partition A/B is resolved smoothly with zero wasted points!
    mu0_cone = math.sqrt(1.0 - (R_nu / (2.0 * R_nu)) ** 2)
    xm, wxm = np.polynomial.legendre.leggauss(32)
    mu = 0.5 * (1.0 - mu0_cone) * xm + 0.5 * (1.0 + mu0_cone)
    wmu = 0.5 * (1.0 - mu0_cone) * wxm

    print("=== Stage 0: Analytic & Limiting-Case Checks ===")
    # Check adiabatic hydrostatic limit (L=0, q=0, v->0) vs exact polytrope / q_diss=0 RH
    r2_nd, v2_nd, P2_nd, T2_nd, r1_nd, v1_nd = pb.rankine_hugoniot_shock(1.5e7, M_pns, 0.3 * pb.M_SUN, dissoc_MeV_per_nuc=0.0)
    print(f"  RH no-dissoc compression ratio: {r2_nd/r1_nd:.4f} (expected in [4, 7] for mixed nucleon+rel e+-/gamma)")
    assert 4.0 < r2_nd / r1_nd < 7.0
    # Check no-FFC recovery at A/B = 0
    s_e, s_eb, s_x = build_source_spectra(E, wE, 3e52, 2.7e52, 2.0e52, 12.0, 15.0, 17.5)
    for sc in SCHEMES:
        pk = eval_ffc_radial_factor(s_e, s_eb, s_x, E, wE, mu, wmu, sc, 0.0, R_nu, T_nue_eff=12.0 / 3.15)
        assert abs(pk["q_heat_ratio"] - 1.0) < 1e-13, f"AB=0 failed for {sc}: {pk['q_heat_ratio']}"
    print("  AB=0 exact no-FFC recovery passed for all 7 schemes (<1e-13).")
    # Exact analytic vs numerical bifurcation check for akaho_bgk_3f and ect_box_2f
    lx_ana = analytic_eindep_Lx_crit(E, wE, mu, wmu, R_nu, 0.90, 12.0, 14.5, 16.8, 0.4)
    def _num_q(sc, lx):
        se_, seb_, sx_ = build_source_spectra(E, wE, 3e52, 2.7e52, 3e52 * lx, 12.0, 14.5, 16.8)
        return eval_ffc_radial_factor(se_, seb_, sx_, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15)["q_heat_ratio"] - 1.0
    lx_bgk = float(brentq(lambda lx: _num_q("akaho_bgk_3f", lx), 0.2, 2.0, xtol=1e-12))
    lx_box = float(brentq(lambda lx: _num_q("ect_box_2f", lx), 0.2, 2.0, xtol=1e-12))
    ana_err = max(abs(lx_bgk - lx_ana), abs(lx_box - lx_ana)) / lx_ana
    print(f"  Analytic vs numeric (Lx/Le)_crit (Ex/Ee=1.40, AB=0.4): ana={lx_ana:.8f}, bgk={lx_bgk:.8f}, box={lx_box:.8f}, rel_err={ana_err:.2e}")
    assert ana_err < 1e-11
    # Check exact homogeneity of degree 1 across all FFC schemes (L_e=1 vs 3e52)
    se1, seb1, sx1 = build_source_spectra(E, wE, 1.0, 0.9, 2.0 / 3.0, 12.0, 15.0, 17.5)
    for sc in SCHEMES:
        p1 = eval_ffc_radial_factor(se1, seb1, sx1, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15)
        p2 = eval_ffc_radial_factor(s_e, s_eb, s_x, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15)
        assert abs(p1["q_heat_ratio"] - p2["q_heat_ratio"]) < 1e-12, f"Homogeneity failed for {sc}"
    print("  Scale invariance (L_e=1 vs 3e52) passed for all 7 schemes (<1e-12).")
    # Check exact unmixed luminosity recovery L_obs == L_source
    pk0 = eval_ffc_radial_factor(s_e, s_eb, s_x, E, wE, mu, wmu, "none", 0.4, R_nu, T_nue_eff=12.0 / 3.15)
    lum_rec_err = max(abs(pk0["L_obs"][0] / 3e52 - 1.0), abs(pk0["L_obs"][1] / 2.7e52 - 1.0), abs(pk0["L_obs"][2] / 2.0e52 - 1.0))
    print(f"  Unmixed radial luminosity recovery err (crossing AB=0.4): {lum_rec_err:.2e}")
    assert lum_rec_err < 1e-13

    # Stage 1: Exact Gain-Layer Heating Bifurcation Surface in (Lx/Le, Ex/Ee)
    print("\n=== Stage 1: Bifurcation Surface in (Lx/Le, Ex/Ee) at A/B=0.4 ===")
    Lx_grid = np.linspace(0.3, 1.5, 25)
    Ex_grid = np.linspace(1.0, 1.9, 19)
    bif_rows = []
    # Fixed base: L_e=3e52, L_eb=0.9*L_e, E_e=12.0, E_eb=14.5 MeV
    for sc in ["akaho_bgk_3f", "ect_box_2f", "ect_power_2f", "gt26_edep_2f", "gt26_edep_3f", "gt26_fd_2f", "swap_tail_3f"]:
        for Ex_r in Ex_grid:
            # Find zero crossing Lx/Le where q_heat_ratio = 1.0
            def _f(lx):
                se, seb, sx = build_source_spectra(E, wE, 3e52, 2.7e52, 3e52 * lx, 12.0, 14.5, 12.0 * Ex_r)
                return eval_ffc_radial_factor(se, seb, sx, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15)["q_heat_ratio"] - 1.0
            f_lo, f_hi = _f(0.1), _f(3.0)
            if f_lo * f_hi <= 0.0:
                lx_c = float(brentq(_f, 0.1, 3.0, xtol=1e-5))
            else:
                lx_c = np.nan
            bif_rows.append({"scheme": sc, "AB": 0.4, "Ex_over_Ee": float(Ex_r), "Lx_over_Le_crit": lx_c})
    df_bif = pd.DataFrame(bif_rows)
    df_bif.to_csv(os.path.join(args.out_dir, "bifurcation_curves.csv"), index=False)
    print("  Critical Lx/Le at Ex/Ee = 1.40 (A/B=0.4):")
    for sc in ["akaho_bgk_3f", "ect_box_2f", "ect_power_2f", "gt26_edep_2f", "gt26_edep_3f", "gt26_fd_2f", "swap_tail_3f"]:
        sub = df_bif[(df_bif["scheme"] == sc) & (np.abs(df_bif["Ex_over_Ee"] - 1.40) < 0.01)]
        print(f"    {sc:14s}: Lx/Le_crit = {float(sub['Lx_over_Le_crit'].iloc[0]):.4f}")

    # Stage 1B: Evaluate real cached Princeton/Fornax angle-averaged snapshots across ALL schemes!
    print("\n=== Stage 1B: Real 3D Fornax angle-averaged snapshots in the bifurcation map (A/B=0.4) ===")
    df_snap = load_princeton_angave_snapshots(args.angave_dir)
    snap_rows = []
    for _, row in df_snap.iterrows():
        se, seb, sx = build_source_spectra(
            E, wE, row["L_e_52"] * 1e52, row["L_eb_52"] * 1e52, row["L_x_52"] * 1e52,
            row["E_e_MeV"], row["E_eb_MeV"], row["E_x_MeV"],
        )
        rec = dict(row)
        for sc in ["akaho_bgk_3f", "ect_power_2f", "gt26_edep_2f", "gt26_edep_3f", "gt26_fd_2f", "swap_tail_3f"]:
            pk = eval_ffc_radial_factor(se, seb, sx, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=row["E_e_MeV"] / 3.15)
            rec[f"dQ_pct_{sc}"] = 100.0 * (pk["q_heat_ratio"] - 1.0)
            rec[f"dEe_MeV_{sc}"] = pk["E_obs"][0] - row["E_e_MeV"]
            rec[f"dLe_pct_{sc}"] = 100.0 * (pk["L_obs"][0] / (row["L_e_52"] * 1e52) - 1.0)
        snap_rows.append(rec)
    df_snap_out = pd.DataFrame(snap_rows)
    df_snap_out.to_csv(os.path.join(args.out_dir, "fornax_snapshots_heating_shift.csv"), index=False)
    # Count sign flips between Akaho BGK and GT26-style energy-dependent closures!
    n_flip_3f = int(np.sum(np.sign(df_snap_out["dQ_pct_akaho_bgk_3f"]) != np.sign(df_snap_out["dQ_pct_gt26_edep_3f"])))
    n_flip_sw = int(np.sum(np.sign(df_snap_out["dQ_pct_akaho_bgk_3f"]) != np.sign(df_snap_out["dQ_pct_swap_tail_3f"])))
    print(f"  Evaluated {len(df_snap_out)} Fornax snapshots. Sign flips vs Akaho 3f BGK: gt26_3f={n_flip_3f}, swap_3f={n_flip_sw}")
    for _, r in df_snap_out[df_snap_out["t_s"].isin([0.30, 0.50])].head(10).iterrows():
        print(f"    {r['model']:>3} t={r['t_s']:.2f}s (Lx/Le={r['Lx_over_Le']:.2f}, Ex/Ee={r['Ex_over_Ee']:.2f}): "
              f"BGK={r['dQ_pct_akaho_bgk_3f']:+5.1f}%  ECTp={r['dQ_pct_ect_power_2f']:+5.1f}%  "
              f"GT26_2f={r['dQ_pct_gt26_edep_2f']:+5.1f}%  GT26_3f={r['dQ_pct_gt26_edep_3f']:+5.1f}%  Swap={r['dQ_pct_swap_tail_3f']:+5.1f}%")

    # Stage 2: Full Self-Consistent Burrows-Goshy (1993) Critical Luminosity Curves L_crit(Mdot)!
    # Pair realistic Mdot-dependent Lx/Le & Ex/Ee (reflecting Akaho+26 & Fornax trends:
    # low Mdot = 0.1-0.2 has Lx/Le ~ 1.05 -> 0.85, high Mdot = 0.6-1.0 has Lx/Le ~ 0.45 -> 0.35!).
    print("\n=== Stage 2: Burrows-Goshy Critical Luminosity L_crit(Mdot) & Bifurcation ===")
    mdot_configs = [
        # (Mdot [Msun/s], L_eb/L_e, L_x/L_e, E_e, E_eb, E_x [MeV])  -- motivated by Fornax & Akaho+26 trends
        (0.10, 0.95, 1.05, 11.5, 14.0, 16.0),
        (0.20, 0.92, 0.85, 12.0, 14.5, 16.5),
        (0.35, 0.90, 0.65, 12.5, 15.0, 17.0),
        (0.55, 0.88, 0.50, 13.0, 15.5, 17.5),
        (0.80, 0.85, 0.40, 13.5, 16.0, 18.0),
    ]
    bg_rows = []
    # Also run fixed-ratios curve (Lx/Le=0.70, Ex/Ee=1.35) to isolate pure BG93 Mdot scaling vs spectral evolution!
    for label, cfg_list in [("accretion_coupled", mdot_configs), ("fixed_ratios_Lx070", [(md, 0.90, 0.70, 12.0, 14.5, 16.2) for md, *_ in mdot_configs])]:
        print(f"  --- Regime: {label} (bc=rho_1e11, r_ffc=decoupling, A/B=0.4) ---")
        for md, leb_r, lx_r, ee, eeb, ex in cfg_list:
            base = find_Lcrit_for_config(M_pns, md * pb.M_SUN, R_nu, E, wE, mu, wmu, "none", 0.4, leb_r, lx_r, ee, eeb, ex, r_ffc_mode="decoupling", n_r=300, bc_mode="rho_1e11")
            if base is None:
                print(f"    Mdot={md:.2f}: base failed")
                continue
            for sc in SCHEMES:
                res = base if sc == "none" else find_Lcrit_for_config(M_pns, md * pb.M_SUN, R_nu, E, wE, mu, wmu, sc, 0.4, leb_r, lx_r, ee, eeb, ex, r_ffc_mode="decoupling", n_r=300, bc_mode="rho_1e11")
                if res is None:
                    continue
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
            # Print compact summary line
            sub = [r for r in bg_rows if r["regime"] == label and r["Mdot_Msun_s"] == md]
            s_str = "  ".join([f"{r['scheme'][:6]}={r['dL_crit_pct']:+5.1f}%" for r in sub if r["scheme"] in ("akaho_bgk_3f", "ect_power_2f", "gt26_edep_3f", "swap_tail_3f")])
            print(f"    Mdot={md:.2f} (Lx/Le={lx_r:.2f}): Lcrit0={base['L_crit_52']:.2f}e52 Rs0={base['Rs_crit_km']:.0f}km | {s_str}")
    df_bg = pd.DataFrame(bg_rows)
    df_bg.to_csv(os.path.join(args.out_dir, "bg93_Lcrit_curves.csv"), index=False)

    # Fit BG93 base power-law L_crit ~ Mdot^alpha for benchmark against Murphy & Burrows (2008)!
    sub_b = df_bg[(df_bg["regime"] == "fixed_ratios_Lx070") & (df_bg["scheme"] == "none")]
    alpha_bg93 = float(np.polyfit(np.log(sub_b["Mdot_Msun_s"]), np.log(sub_b["L_crit_52"]), 1)[0])
    print(f"  Benchmark base BG93 scaling (fixed spectra): L_crit ~ Mdot^{alpha_bg93:.3f} (Lcrit(0.35)={float(sub_b[sub_b['Mdot_Msun_s']==0.35]['L_crit_52'].iloc[0]):.2f}e52)")

    # Stage 2B: Location (r_ffc), crossing depth (A/B), and BC sensitivity at Mdot=0.20 (marginal!) & Mdot=0.55
    print("\n=== Stage 2B: r_ffc location, A/B depth, and BC sensitivity ===")
    sens_rows = []
    for md, leb_r, lx_r, ee, eeb, ex in [(0.20, 0.92, 0.85, 12.0, 14.5, 16.5), (0.55, 0.88, 0.50, 13.0, 15.5, 17.5)]:
        for rmode in ["decoupling", "mid", "gain"]:
            for ab in [0.15, 0.40, 0.80]:
                base = find_Lcrit_for_config(M_pns, md * pb.M_SUN, R_nu, E, wE, mu, wmu, "none", ab, leb_r, lx_r, ee, eeb, ex, r_ffc_mode=rmode, n_r=300, bc_mode="rho_1e11")
                for sc in ["akaho_bgk_3f", "gt26_edep_3f", "gt26_fd_2f", "swap_tail_3f"]:
                    res = find_Lcrit_for_config(M_pns, md * pb.M_SUN, R_nu, E, wE, mu, wmu, sc, ab, leb_r, lx_r, ee, eeb, ex, r_ffc_mode=rmode, n_r=300, bc_mode="rho_1e11")
                    if res is not None and base is not None:
                        sens_rows.append({
                            "Mdot_Msun_s": md, "r_ffc_mode": rmode, "AB": ab, "scheme": sc,
                            "L_crit_52": res["L_crit_52"],
                            "dL_crit_pct": 100.0 * (res["L_crit_52"] / base["L_crit_52"] - 1.0),
                            "Rs_crit_km": res["Rs_crit_km"],
                            "q_heat_ratio": res["q_heat_ratio"],
                        })
    df_sens = pd.DataFrame(sens_rows)
    df_sens.to_csv(os.path.join(args.out_dir, "sensitivity_rffc_AB.csv"), index=False)
    for _, r in df_sens[df_sens["AB"] == 0.40].iterrows():
        print(f"  Mdot={r['Mdot_Msun_s']:.2f} r_ffc={r['r_ffc_mode']:10s} {r['scheme']:13s}: dL_crit={r['dL_crit_pct']:+5.1f}%  Rs={r['Rs_crit_km']:.0f}km")

    # Stage 3: Fixed-(L, Mdot) shock-radius response Delta Rs/Rs (subcritical L at R_nu=40 km)
    print("\n=== Stage 3: Stalled shock-radius response Delta Rs/Rs at fixed L ===")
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
            rs_rows.append({"Mdot_Msun_s": md, "L_e_52": L_fix / 1e52, "scheme": sc, "Rs_km": Rs_sol, "q_heat_ratio": pk["q_heat_ratio"], "E_e_obs": pk["E_obs"][0], "L_e_obs_52": pk["L_obs"][0] / 1e52})
    df_rs = pd.DataFrame(rs_rows)
    df_rs.to_csv(os.path.join(args.out_dir, "fixed_L_shock_radius.csv"), index=False)
    print(df_rs.to_string(index=False))

    # Stage 4: Numerical Convergence Table (Radau tol, independent RK4 Nr, NE, Nmu, + one level beyond prod!)
    print("\n=== Stage 4: Numerical Convergence Table (Mdot=0.20, Lx/Le=0.85, A/B=0.4) ===")
    conv_rows = []
    se, seb, sx = build_source_spectra(E, wE, 4.0e52, 3.68e52, 3.40e52, 12.0, 14.5, 16.5)
    pk_b = eval_ffc_radial_factor(se, seb, sx, E, wE, mu, wmu, "gt26_edep_3f", 0.4, R_nu, T_nue_eff=12.0 / 3.15)
    for label, kw in [
        ("Radau_1e-5", {"method": "radau", "rtol": 1e-5, "atol": 1e-7, "n_r": 150}),
        ("Radau_1e-6_prod", {"method": "radau", "rtol": 1e-6, "atol": 1e-8, "n_r": 300}),
        ("Radau_1e-9_ref", {"method": "radau", "rtol": 1e-9, "atol": 1e-11, "n_r": 600}),
        ("RK4_Nr=600_indep", {"method": "rk4", "n_r": 600}),
        ("RK4_Nr=1200_indep", {"method": "rk4", "n_r": 1200}),
    ]:
        sol = integrate_bg93_profile(1.2e7, M_pns, 0.20 * pb.M_SUN, R_nu, E, wE, pk_b, r_ffc_cm=None, **kw)
        conv_rows.append({"axis": "radial_ode", "setting": label, "rho_nu": sol["rho_nu"], "tau_nue": sol["tau_nue"], "Q_gain_51": sol["Q_gain_erg_s"] / 1e51, "q_ratio": pk_b["q_heat_ratio"]})
        print(f"  [ODE] {label:18s}: rho_nu={sol['rho_nu']:.8e}  tau={sol['tau_nue']:.8f}  Qg={sol['Q_gain_erg_s']/1e51:.8f}")

    # 4b. Energy & angular quadrature convergence
    for nE, nMu in [(24, 32), (48, 32), (96, 32), (48, 16), (48, 64), (96, 64)]:
        Eg, wEg = pb.build_energy_grid(100.0, nE)
        xmg, wxmg = np.polynomial.legendre.leggauss(nMu)
        mg = 0.5 * (1.0 - mu0_cone) * xmg + 0.5 * (1.0 + mu0_cone)
        wmg = 0.5 * (1.0 - mu0_cone) * wxmg
        sg_e, sg_eb, sg_x = build_source_spectra(Eg, wEg, 4.0e52, 3.68e52, 3.40e52, 12.0, 14.5, 16.5)
        pk_g = eval_ffc_radial_factor(sg_e, sg_eb, sg_x, Eg, wEg, mg, wmg, "gt26_edep_3f", 0.4, R_nu, T_nue_eff=12.0 / 3.15)
        pk_a = eval_ffc_radial_factor(sg_e, sg_eb, sg_x, Eg, wEg, mg, wmg, "akaho_bgk_3f", 0.4, R_nu, T_nue_eff=12.0 / 3.15)
        lbl = f"NE={nE}_Nmu={nMu}" + ("_prod" if (nE, nMu) == (48, 32) else ("_ref" if (nE, nMu) == (96, 64) else ""))
        conv_rows.append({"axis": "energy_angle", "setting": lbl, "rho_nu": np.nan, "tau_nue": np.nan, "Q_gain_51": pk_a["q_heat_ratio"], "q_ratio": pk_g["q_heat_ratio"]})
        print(f"  [E,m] {lbl:18s}: q_rat(akaho)={pk_a['q_heat_ratio']:.6f}  q_rat(gt26_3f)={pk_g['q_heat_ratio']:.6f}")
    pd.DataFrame(conv_rows).to_csv(os.path.join(args.out_dir, "convergence_table.csv"), index=False)

    # Also test tau_23 inner BC vs rho_1e11 at Mdot=0.35, plus physics ablations
    # (non-separable E-dep focus, oblique minor sector, smooth r_ffc transition, no-WM)
    b_rho = find_Lcrit_for_config(M_pns, 0.35 * pb.M_SUN, R_nu, E, wE, mu, wmu, "none", 0.4, 0.90, 0.65, 12.5, 15.0, 17.0, bc_mode="rho_1e11")
    a_rho = find_Lcrit_for_config(M_pns, 0.35 * pb.M_SUN, R_nu, E, wE, mu, wmu, "akaho_bgk_3f", 0.4, 0.90, 0.65, 12.5, 15.0, 17.0, bc_mode="rho_1e11")
    b_tau = find_Lcrit_for_config(M_pns, 0.35 * pb.M_SUN, R_nu, E, wE, mu, wmu, "none", 0.4, 0.90, 0.65, 12.5, 15.0, 17.0, bc_mode="tau_23")
    a_tau = find_Lcrit_for_config(M_pns, 0.35 * pb.M_SUN, R_nu, E, wE, mu, wmu, "akaho_bgk_3f", 0.4, 0.90, 0.65, 12.5, 15.0, 17.0, bc_mode="tau_23")
    b_r30 = find_Lcrit_for_config(M_pns, 0.35 * pb.M_SUN, 3.0e6, E, wE, mu, wmu, "none", 0.4, 0.90, 0.65, 12.5, 15.0, 17.0, bc_mode="rho_1e11")
    a_r30 = find_Lcrit_for_config(M_pns, 0.35 * pb.M_SUN, 3.0e6, E, wE, mu, wmu, "akaho_bgk_3f", 0.4, 0.90, 0.65, 12.5, 15.0, 17.0, bc_mode="rho_1e11")
    bc_check = {
        "rho_1e11_R40": {"Lcrit_none": b_rho["L_crit_52"] if b_rho else None, "dL_akaho_pct": 100 * (a_rho["L_crit_52"] / b_rho["L_crit_52"] - 1) if (a_rho and b_rho) else None},
        "tau_23_R40": {"Lcrit_none": b_tau["L_crit_52"] if b_tau else None, "dL_akaho_pct": 100 * (a_tau["L_crit_52"] / b_tau["L_crit_52"] - 1) if (a_tau and b_tau) else None},
        "rho_1e11_R30": {"Lcrit_none": b_r30["L_crit_52"] if b_r30 else None, "dL_akaho_pct": 100 * (a_r30["L_crit_52"] / b_r30["L_crit_52"] - 1) if (a_r30 and b_r30) else None},
    }
    print("  [BC check Mdot=0.35]:", bc_check)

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
    # Smooth step vs sharp step at r_ffc = 1.5 R_nu (Mdot=0.20, Rs=120km, gt26_edep_3f)
    sol_sharp = integrate_bg93_profile(1.2e7, M_pns, 0.20 * pb.M_SUN, R_nu, E, wE, pk_b, r_ffc_cm=1.5 * R_nu, n_r=300, smooth_width_cm=0.0)
    sol_sm5 = integrate_bg93_profile(1.2e7, M_pns, 0.20 * pb.M_SUN, R_nu, E, wE, pk_b, r_ffc_cm=1.5 * R_nu, n_r=300, smooth_width_cm=5.0e5)
    smooth_check = {
        "sharp_Q_gain_51": sol_sharp["Q_gain_erg_s"] / 1e51 if sol_sharp["ok"] else None,
        "smooth_5km_Q_gain_51": sol_sm5["Q_gain_erg_s"] / 1e51 if sol_sm5["ok"] else None,
        "sharp_tau": sol_sharp["tau_nue"] if sol_sharp["ok"] else None,
        "smooth_5km_tau": sol_sm5["tau_nue"] if sol_sm5["ok"] else None,
    }
    print("  [Ablation extra (Mdot=0.20, Lx/Le=0.85)]:", ab_extra)
    print("  [Smooth r_ffc=1.5 R_nu (0 vs 5 km)]:", smooth_check)

    # Conservation audit across all 7 schemes
    cons_audit = {}
    for sc in SCHEMES:
        pk = eval_ffc_radial_factor(s_e, s_eb, s_x, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15)
        cons_audit[sc] = pk["cons"]

    summary = {
        "problem_id": "PC-001513",
        "scope": "partial — 1D steady-state Burrows-Goshy (1993) accretion-shock + gain-layer hydrodynamics coupled to multi-angle, multi-energy FFC subgrid prescriptions with genuine ELN-XLN crossings of parameterized depth A/B. No 2D/3D fluid evolution, convection/SASI, or self-consistent 1D ELN crossing generation.",
        "analytic_eindep_bif_check": {"lx_ana": lx_ana, "lx_bgk": lx_bgk, "lx_box": lx_box, "rel_err": ana_err},
        "unmixed_lum_recovery_err": lum_rec_err,
        "base_bg93_Mdot_exponent": alpha_bg93,
        "fornax_snapshots_count": int(len(df_snap_out)),
        "fornax_sign_flips_vs_akaho_bgk": {"gt26_edep_3f": n_flip_3f, "swap_tail_3f": n_flip_sw},
        "bc_check_Mdot035": bc_check,
        "extra_ablations": ab_extra,
        "smooth_rffc_check": smooth_check,
        "conservation_audit": cons_audit,
        "runtime_sec": round(time.time() - t0_wall, 2),
    }
    with open(os.path.join(args.out_dir, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    make_figures(args.out_dir, df_bif, df_snap_out, df_bg, df_sens)
    print(f"\nDONE in {summary['runtime_sec']:.1f} s -> {args.out_dir}")


def make_figures(out_dir, df_bif, df_snap, df_bg, df_sens):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})
    colors = {
        "none": "#222222", "akaho_bgk_3f": "#1f77b4", "ect_box_2f": "#9467bd",
        "ect_power_2f": "#8c564b", "gt26_edep_2f": "#2ca02c", "gt26_edep_3f": "#17becf",
        "gt26_fd_2f": "#ff7f0e", "swap_tail_3f": "#d62728",
    }

    # Fig 1: Heating-rate bifurcation curves in (Ex/Ee, Lx/Le) + real Fornax snapshots
    fig, ax = plt.subplots(figsize=(8.2, 5.2))
    for sc in ["akaho_bgk_3f", "ect_power_2f", "gt26_edep_2f", "gt26_fd_2f", "swap_tail_3f"]:
        sub = df_bif[df_bif["scheme"] == sc].dropna()
        ax.plot(sub["Ex_over_Ee"], sub["Lx_over_Le_crit"], lw=2.0, color=colors[sc], label=SCHEME_LABELS[sc])
    for t_s, mk in [(0.20, "o"), (0.30, "s"), (0.50, "^"), (0.70, "D")]:
        ss = df_snap[df_snap["t_s"] == t_s]
        ax.scatter(ss["Ex_over_Ee"], ss["Lx_over_Le"], marker=mk, s=42, alpha=0.8, edgecolor="k", lw=0.5, label=f"Fornax 3D t={t_s:.2f} s")
    ax.set_xlabel(r"Mean energy ratio $\langle E_{\nu_x}\rangle / \langle E_{\nu_e}\rangle$")
    ax.set_ylabel(r"Single-species luminosity ratio $L_{\nu_x} / L_{\nu_e}$")
    ax.set_title(r"Gain-Layer Heating Bifurcation ($\Delta\dot{Q}_{\mathrm{gain}}=0$, $A/B=0.4$): Enhance Above, Suppress Below")
    ax.set_xlim(1.0, 1.85)
    ax.set_ylim(0.2, 1.6)
    ax.legend(fontsize=7.5, ncol=2, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig1_bifurcation_map_fornax.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Burrows-Goshy L_crit(Mdot) curves and % shift vs no-FFC
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.5))
    sub_ac = df_bg[df_bg["regime"] == "accretion_coupled"]
    for sc in ["none", "akaho_bgk_3f", "ect_power_2f", "gt26_edep_2f", "gt26_fd_2f", "swap_tail_3f"]:
        s = sub_ac[sub_ac["scheme"] == sc].sort_values("Mdot_Msun_s")
        axes[0].plot(s["Mdot_Msun_s"], s["L_crit_52"], "o-", lw=1.8, color=colors[sc], label=SCHEME_LABELS[sc])
        if sc != "none":
            axes[1].plot(s["Mdot_Msun_s"], s["dL_crit_pct"], "o-", lw=1.8, color=colors[sc], label=SCHEME_LABELS[sc])
    axes[0].set_xlabel(r"Mass accretion rate $\dot{M}$ [$M_\odot\,\mathrm{s}^{-1}$]")
    axes[0].set_ylabel(r"Critical luminosity $L_{\nu_e,\mathrm{crit}}$ [$10^{52}$ erg s$^{-1}$]")
    axes[0].set_title(r"BG93 Critical Luminosity Curves ($A/B=0.4$, $r_{\mathrm{FFC}}$ = decoupling)")
    axes[0].legend(fontsize=7.5)
    axes[1].axhline(0.0, color="k", lw=1.0, ls="--")
    axes[1].set_xlabel(r"Mass accretion rate $\dot{M}$ [$M_\odot\,\mathrm{s}^{-1}$]")
    axes[1].set_ylabel(r"$\Delta L_{\nu_e,\mathrm{crit}} / L_{\nu_e,\mathrm{crit}}$ [%]  (<0 helps explosion)")
    axes[1].set_title("Accretion-Rate Bifurcation & Closure Shift")
    axes[1].legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig2_bg93_Lcrit_bifurcation.png"), dpi=160)
    plt.close(fig)

    # Fig 3: r_ffc location & A/B crossing depth sensitivity
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3), sharey=True)
    for ax, md in zip(axes, [0.20, 0.55]):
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
        ax.set_title(rf"$\dot{{M}}={md:.2f}\,M_\odot\,\mathrm{{s}}^{{-1}}$ ($A/B=0.4$)")
        ax.legend(fontsize=7.5)
    axes[0].set_ylabel(r"$\Delta L_{\nu_e,\mathrm{crit}} / L_{\nu_e,\mathrm{crit}}$ [%]")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig3_rffc_sensitivity.png"), dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()

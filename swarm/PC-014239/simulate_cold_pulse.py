#!/usr/bin/env python3
"""Time-dependent 1D quasilinear transport & turbulence-spreading study for PC-014239.

Tests whether local quasilinear ITG/TEM/ETG transport:
  - Model A: QLKNN-hyper-10D (van de Plassche et al., Phys. Plasmas 27, 022310, 2020; arXiv:1911.05617)
  - Model B: 4-field collisional toroidal fluid ITG/TEM (Nordman, Weiland & Jarmen, Nucl. Fusion 30, 983, 1990)
predicts the density threshold, reversal sign, amplitude, millisecond timing, and
core fluctuation dynamics of:
  1. Benchmark LBO cold pulse (C-Mod-like Ohmic LOC/SOC, mimicking Rodriguez-Fernandez et al. PRL 120, 075001, 2018)
  2. EAST SMBI #75609 (low ne, reversing) & #75592 (high ne, non-reversing) — Liu et al. 2018 (arXiv:1810.05352)
  3. HL-2A gas puff #37075 (low ne, reversing) & #37079 (high ne, non-reversing) — Shi et al. 2023 (arXiv:2311.05357)
  4. ADITYA-U gas puff #36136 — Alageshan et al. 2026 (arXiv:2602.19676)
Plus:
  - Coupled Fisher-KPP turbulence-spreading test for prompt core fluctuations
  - Explicit (N_r, dt) convergence table (one full refinement beyond baseline)
  - LHS uncertainty propagation over unmeasured Ohmic parameters (ati_fac, Ti/Te, Zeff, q0, chi_bg, pulse_amp)
  - Honest scope: pellet injection is NOT quantitatively simulated (no public time-resolved pellet profiles found).
"""
import json
import os
import time
import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator, CubicHermiteSpline
from scipy.linalg import solve_banded
from scipy.optimize import curve_fit

import qlknn_model as qm

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "results")
os.makedirs(OUT, exist_ok=True)


def tridiag_solve(lower, diag, upper, rhs):
    ab = np.zeros((3, len(diag)), dtype=np.float64)
    ab[0, 1:] = upper
    ab[1, :] = diag
    ab[2, :-1] = lower
    return solve_banded((1, 1), ab, rhs)


def compute_qlk_transport(r, a_m, R_m, B0_T, ne, Te, Ti, q, smag, Zeff=1.8, A_i=2.0,
                          qlk=None, clip_margin=0.0, q_sawtooth_proxy=True,
                          use_fluid=False, fluid=None, chi_floor_e=0.05, chi_floor_i=0.05,
                          An_override=None):
    r_f = 0.5 * (r[:-1] + r[1:])
    dr = np.diff(r)
    x_f = np.clip(r_f / a_m, 0.01, 0.99)
    ne_f = np.maximum(0.5 * (ne[:-1] + ne[1:]), 1e16)
    Te_f = np.maximum(0.5 * (Te[:-1] + Te[1:]), 5.0)
    Ti_f = np.maximum(0.5 * (Ti[:-1] + Ti[1:]), 5.0)
    q_f = 0.5 * (q[:-1] + q[1:])
    s_f = 0.5 * (smag[:-1] + smag[1:])

    dTe_dr = (Te[1:] - Te[:-1]) / dr
    dTi_dr = (Ti[1:] - Ti[:-1]) / dr
    dne_dr = (ne[1:] - ne[:-1]) / dr

    Ate = np.maximum(-R_m * dTe_dr / Te_f, 0.0)
    Ati = np.maximum(-R_m * dTi_dr / Ti_f, 0.0)
    An = An_override if An_override is not None else (-R_m * dne_dr / ne_f)

    nu_star, nu_ei = qm.calc_nu_star(ne_f, Te_f, q_f, R_m, r_f, Zeff=Zeff)
    c_gb = qm.calc_c_gb(Te_f, B0_T, a_m, A_i=A_i)
    Ti_Te = np.clip(Ti_f / Te_f, 0.1, 3.0)

    q_in = np.where(q_sawtooth_proxy & (q_f < 1.0), 1.0, q_f)
    s_in = np.where(q_sawtooth_proxy & (q_f < 1.0), 0.1, s_f)

    if use_fluid:
        c_s = np.sqrt(Te_f * qm.E_CHARGE / (A_i * qm.M_PROTON))
        out = fluid.predict(Ati, Ate, An, r_f / R_m, Ti_Te, nu_ei, R_m, c_s, a_m=a_m)
        qe_gb = out["qe_tot"]; qi_gb = out["qi_tot"]
        gam = out["gam_max_Rcs"]; tem_frac = out["tem_frac_e"]
        qe_tem = out["qe_tem"]; qe_itg = out["qe_itg"]; qe_etg = np.zeros_like(qe_gb)
        oob_frac = np.zeros(9)
        ate_denom = np.maximum(Ate, 0.5)
        ati_denom = np.maximum(Ati, 0.5)
    else:
        out = qlk.predict(Zeff, Ati, Ate, An, q_in, s_in, x_f, Ti_Te,
                          np.log10(np.maximum(nu_star, 1e-6)), clip_margin=clip_margin)
        qe_gb = out["qe_tot"]; qi_gb = out["qi_tot"]
        gam = out["gam_leq_gb"]; tem_frac = out["tem_frac_e"]
        qe_tem = out["qe_tem"]; qe_itg = out["qe_itg"]; qe_etg = out["qe_etg"]
        oob_frac = out["oob_frac_per_feat"]
        # Use clipped At in denominator when QLKNN clips input at 14.0, preventing
        # spurious negative d(chi)/d(At) = -q_frozen / At^2 thermal-barrier artifacts!
        ate_denom = np.clip(Ate, 0.5, 14.0)
        ati_denom = np.clip(Ati, 0.5, 14.0)

    chi_e_turb = np.clip(c_gb * (R_m / a_m) * qe_gb / ate_denom, 0.0, 40.0)
    chi_i_turb = np.clip(c_gb * (R_m / a_m) * qi_gb / ati_denom, 0.0, 40.0)
    chi_i_neo, chi_e_neo = qm.calc_chi_neo_banana_plateau(ne_f, Ti_f, Te_f, q_f, R_m, r_f, B0_T, Zeff=Zeff, A_i=A_i)
    return {
        "chi_e_turb": chi_e_turb, "chi_i_turb": chi_i_turb,
        "chi_e_neo": np.maximum(chi_e_neo, chi_floor_e),
        "chi_i_neo": np.maximum(chi_i_neo, chi_floor_i),
        "qe_gb": qe_gb, "qi_gb": qi_gb, "qe_tem": qe_tem, "qe_itg": qe_itg, "qe_etg": qe_etg,
        "gam": gam, "tem_frac": tem_frac, "Ate": Ate, "Ati": Ati, "An": An,
        "nu_star": nu_star, "nu_ei": nu_ei, "c_gb": c_gb, "oob_frac": oob_frac,
    }


def simulate_1d_transport(
    a_m, R_m, B0_T, I_p_A, r_bc_frac, Te0_fn, ne_fn, Ti0_fn=None, Ti_Te_0=0.55,
    q0=1.0, q95=5.0, Zeff=1.8, A_i=2.0,
    t_end_ms=100.0, dt_ms=0.25, N_r=60,
    Te_bc_fn=None, chi_bg_const=0.4, chi_saw_amp=0.0, r_saw_frac=0.25,
    mode="local", qlk=None, fluid=None, use_fluid=False,
    dndt_mode="enthalpy", ohmic_mode="fixed",
    spread_D_fac=0.0, spread_tau_ms=2.0,
    relax=0.35, n_picard=6, clip_margin=0.0,
    An_override_fn=None, chi_mult=1.0,
    edge_turb_boost=0.0, edge_turb_tau_ms=15.0,
):
    """Implicit Backward-Euler 1D coupled (Te, Ti) transport solver with exact t=0 balance.

    ohmic_mode:
      - 'fixed': P_ohm(r,t) = P_ohm0(r)
      - 'spitzer_const_Ip': global E_phi(t) adjusts so total Spitzer-weighted plasma current
        I_p = const (edge cooling drops sigma_edge, transiently raising V_loop(t) and core P_ohm).
      (Note: constant-E_phi Spitzer heating P_ohm ~ Te^{+3/2} is analytically thermally unstable!)
    """
    r_bc = r_bc_frac * a_m
    r = np.linspace(0.0, r_bc, N_r)
    dr = r[1] - r[0]
    r_f = 0.5 * (r[:-1] + r[1:])
    rho = r / a_m
    rho_f = r_f / a_m

    q = q0 + (q95 - q0) * (rho / 0.95) ** 2
    smag = np.gradient(np.log(q), np.maximum(rho, 1e-3)) * np.maximum(rho, 1e-3)
    smag[0] = 0.0

    Te0 = np.maximum(Te0_fn(rho), 10.0)
    Ti0 = np.maximum(Ti0_fn(rho), 10.0) if Ti0_fn is not None else np.maximum(Ti_Te_0 * Te0, 10.0)
    ne0 = np.maximum(ne_fn(rho, 0.0), 1e16)

    chi_saw = chi_saw_amp * np.exp(-0.5 * (rho_f / r_saw_frac) ** 4) if chi_saw_amp > 0 else 0.0
    An_ov0 = An_override_fn(rho_f, 0.0) if An_override_fn is not None else None
    tr0 = compute_qlk_transport(
        r, a_m, R_m, B0_T, ne0, Te0, Ti0, q, smag, Zeff=Zeff, A_i=A_i,
        qlk=qlk, clip_margin=clip_margin, use_fluid=use_fluid, fluid=fluid, An_override=An_ov0,
    )
    chi_e_bg = chi_bg_const + tr0["chi_e_neo"] + chi_saw
    chi_i_bg = chi_bg_const + tr0["chi_i_neo"] + chi_saw

    def flux_div(n_prof, chi_f, T_prof):
        n_f = 0.5 * (n_prof[:-1] + n_prof[1:])
        q_f = -n_f * chi_f * (T_prof[1:] - T_prof[:-1]) / dr
        div = np.zeros_like(T_prof)
        div[0] = (r_f[0] * q_f[0]) / (0.125 * dr * dr)
        div[1:-1] = (r_f[1:] * q_f[1:] - r_f[:-1] * q_f[:-1]) / (r[1:-1] * dr)
        return div

    chi_e0_tot = chi_mult * tr0["chi_e_turb"] + chi_e_bg
    chi_i0_tot = chi_mult * tr0["chi_i_turb"] + chi_i_bg
    _, nu_ei0 = qm.calc_nu_star(ne0, Te0, q, R_m, np.maximum(r, 1e-3), Zeff=Zeff)
    nu_eq0 = 1.5 * ne0 * (2.0 * qm.M_E / (A_i * qm.M_PROTON)) * nu_ei0
    Q_ei0 = nu_eq0 * (Te0 - Ti0)
    S_e0 = flux_div(ne0, chi_e0_tot, Te0) + Q_ei0
    S_i0 = flux_div(ne0, chi_i0_tot, Ti0) - Q_ei0

    vol_w = (2.0 * np.pi * R_m) * (2.0 * np.pi * r * dr)
    vol_w[0] = (2.0 * np.pi * R_m) * (np.pi * (0.5 * dr) ** 2)
    P_ohm0_MW = float(np.sum(np.maximum(S_e0, 0.0) * vol_w) * qm.E_CHARGE * 1e-6)
    S_e_pos = np.maximum(S_e0, 0.0)
    S_e_res = S_e0 - S_e_pos
    sig0_int = float(np.sum((Te0 ** 1.5) * r * dr))

    dt = dt_ms * 1e-3
    n_steps = int(round(t_end_ms / dt_ms))
    t_arr_ms = np.arange(n_steps + 1) * dt_ms

    Te = Te0.copy(); Ti = Ti0.copy(); ne_prev = ne0.copy()
    I_turb = np.ones(N_r - 1, dtype=np.float64)
    gam_ref = np.maximum(tr0["gam"], 0.02)

    Te_hist = np.zeros((n_steps + 1, N_r))
    Ti_hist = np.zeros((n_steps + 1, N_r))
    chi_e_hist = np.zeros((n_steps + 1, N_r - 1))
    gam_hist = np.zeros((n_steps + 1, N_r - 1))
    tem_hist = np.zeros((n_steps + 1, N_r - 1))
    itg_hist = np.zeros((n_steps + 1, N_r - 1))
    etg_hist = np.zeros((n_steps + 1, N_r - 1))
    I_hist = np.zeros((n_steps + 1, N_r - 1))
    An_hist = np.zeros((n_steps + 1, N_r - 1))
    Vloop_rel = np.ones(n_steps + 1)

    Te_hist[0] = Te0; Ti_hist[0] = Ti0; chi_e_hist[0] = chi_e0_tot
    gam_hist[0] = tr0["gam"]; tem_hist[0] = tr0["tem_frac"]
    itg_hist[0] = tr0["qe_itg"]; etg_hist[0] = tr0["qe_etg"]
    I_hist[0] = I_turb; An_hist[0] = tr0["An"]
    oob_acc = tr0["oob_frac"].copy()
    max_res = 0.0

    def solve_T(T_old, n_old, n_new, chi_f, S_src, nu_eq_o, T_other, T_bc_val):
        N = len(T_old)
        n_f = 0.5 * (n_new[:-1] + n_new[1:])
        coeff_f = n_f * chi_f / dr
        lower = np.zeros(N - 1); diag = np.zeros(N); upper = np.zeros(N - 1); rhs = np.zeros(N)
        cap = 1.5 * n_new / dt
        dndt = (n_new - n_old) / dt
        # dndt_mode:
        #   'none':     (3/2) n dT/dt = -div(q) + S - Q_ei  (fixed-n diagnostic)
        #   'dilution': (3/2) n dT/dt = -div(q) + S - Q_ei - (3/2) T dn/dt  (cold local source)
        #   'enthalpy': (3/2) n dT/dt = -div(q) + S - Q_ei + T dn/dt - (5/2) Gamma dT/dr
        #               where Gamma(r) = -(1/r) int_0^r r' (dn/dt) dr' from continuity (no core source!)
        if dndt_mode == "dilution":
            diag_dndt = 1.5 * dndt
            adv_rhs = np.zeros(N)
        elif dndt_mode == "enthalpy":
            diag_dndt = -1.0 * dndt  # +T dn/dt on RHS -> -T dn/dt on LHS
            # Radial particle flux Gamma_f at faces from continuity (1/r) d(r Gamma)/dr = -dn/dt
            int_r = np.zeros(N - 1)
            # cell 0 has area pi*(dr/2)^2 -> r_f[0]*Gamma_f[0] = -0.125*dr^2 * dndt[0]
            int_r[0] = -0.125 * dr * dr * dndt[0]
            if N > 2:
                int_r[1:] = int_r[0] - np.cumsum(r[1:-1] * dr * dndt[1:-1])
            Gamma_f = int_r / r_f
            # Upwind/central -(5/2) Gamma * dT/dr at interior nodes
            adv_rhs = np.zeros(N)
            dT_prev = np.gradient(T_old, dr)
            Gamma_n = np.interp(r, r_f, Gamma_f)
            adv_rhs[1:-1] = -2.5 * Gamma_n[1:-1] * dT_prev[1:-1]
        else:
            diag_dndt = np.zeros(N)
            adv_rhs = np.zeros(N)

        V0 = 0.125 * dr * dr
        c0 = r_f[0] * coeff_f[0] / V0
        diag[0] = cap[0] + c0 + nu_eq_o[0] + diag_dndt[0]
        upper[0] = -c0
        rhs[0] = cap[0] * T_old[0] + S_src[0] + nu_eq_o[0] * T_other[0] + adv_rhs[0]
        ri = r[1:-1]
        cl = r_f[:-1] * coeff_f[:-1] / (ri * dr)
        cr = r_f[1:] * coeff_f[1:] / (ri * dr)
        lower[:-1] = -cl; upper[1:] = -cr
        diag[1:-1] = cap[1:-1] + cl + cr + nu_eq_o[1:-1] + diag_dndt[1:-1]
        rhs[1:-1] = cap[1:-1] * T_old[1:-1] + S_src[1:-1] + nu_eq_o[1:-1] * T_other[1:-1] + adv_rhs[1:-1]
        diag[-1] = 1.0; lower[-1] = 0.0; rhs[-1] = T_bc_val
        return np.clip(tridiag_solve(lower, diag, upper, rhs), 5.0, 2e4)

    chi_i_cur = chi_i0_tot.copy()
    for k in range(1, n_steps + 1):
        t_ms = t_arr_ms[k]
        ne_new = np.maximum(ne_fn(rho, t_ms), 1e16)
        T_bc_e = float(Te_bc_fn(t_ms)) if Te_bc_fn is not None else float(Te0[-1])
        T_bc_i = float(Ti0[-1] * (T_bc_e / Te0[-1]))
        Te_old = Te.copy(); Ti_old = Ti.copy()
        Te_g = Te_old.copy(); Ti_g = Ti_old.copy()
        chi_e_prev = chi_e_hist[k - 1].copy()
        chi_i_prev = chi_i_cur.copy()
        An_ov = An_override_fn(rho_f, t_ms) if An_override_fn is not None else None

        for _ in range(n_picard):
            tr = compute_qlk_transport(
                r, a_m, R_m, B0_T, ne_new, Te_g, Ti_g, q, smag, Zeff=Zeff, A_i=A_i,
                qlk=qlk, clip_margin=clip_margin, use_fluid=use_fluid, fluid=fluid, An_override=An_ov,
            )
            if mode == "spreading":
                ratio_g = np.maximum(tr["gam"], 0.0) / gam_ref
                tau_s = spread_tau_ms * 1e-3
                D_I = spread_D_fac * (a_m ** 2) / tau_s
                Nf = len(I_turb)
                r_c = 0.5 * (r_f[:-1] + r_f[1:])
                lo_I = np.zeros(Nf - 1); up_I = np.zeros(Nf - 1); dg_I = np.zeros(Nf)
                rh_I = I_turb / dt
                c0 = r_c[0] * D_I / (r_f[0] * dr * dr)
                dg_I[0] = 1.0 / dt + c0 + (1.0 / tau_s) * I_turb[0]
                up_I[0] = -c0
                rh_I[0] += (1.0 / tau_s) * ratio_g[0] * I_turb[0]
                if Nf > 2:
                    cl_I = r_c[:-1] * D_I / (r_f[1:-1] * dr * dr)
                    cr_I = r_c[1:] * D_I / (r_f[1:-1] * dr * dr)
                    lo_I[:-1] = -cl_I; up_I[1:] = -cr_I
                    dg_I[1:-1] = 1.0 / dt + cl_I + cr_I + (1.0 / tau_s) * I_turb[1:-1]
                    rh_I[1:-1] += (1.0 / tau_s) * ratio_g[1:-1] * I_turb[1:-1]
                # Edge boundary driven by cooling-induced edge turbulence burst
                edge_bc = ratio_g[-1] + edge_turb_boost * (1.0 - np.exp(-t_ms / 1.0)) * np.exp(-t_ms / edge_turb_tau_ms)
                dg_I[-1] = 1.0; lo_I[-1] = 0.0; rh_I[-1] = np.clip(edge_bc, 0.5, 6.0)
                I_new = np.clip(tridiag_solve(lo_I, dg_I, up_I, rh_I), 0.05, 6.0)
                sp_fac = I_new
            else:
                I_new = I_turb; sp_fac = 1.0

            chi_e_cur = relax * (chi_mult * tr["chi_e_turb"] * sp_fac + chi_e_bg) + (1.0 - relax) * chi_e_prev
            chi_i_cur = relax * (chi_mult * tr["chi_i_turb"] * sp_fac + chi_i_bg) + (1.0 - relax) * chi_i_prev
            _, nu_ei_cur = qm.calc_nu_star(ne_new, Te_g, q, R_m, np.maximum(r, 1e-3), Zeff=Zeff)
            nu_eq = 1.5 * ne_new * (2.0 * qm.M_E / (A_i * qm.M_PROTON)) * nu_ei_cur

            if ohmic_mode == "fixed":
                S_e = S_e0; vl_rel = 1.0
            elif ohmic_mode == "spitzer_const_Ip":
                sig_int = float(np.sum((Te_g ** 1.5) * r * dr))
                vl_rel = np.clip(sig0_int / max(sig_int, 1e-6 * sig0_int), 0.5, 2.5)
                S_e = S_e_pos * ((Te_g / Te0) ** 1.5) * (vl_rel ** 2) + S_e_res
            else:
                raise ValueError(ohmic_mode)

            Te_next = solve_T(Te_old, ne_prev, ne_new, chi_e_cur, S_e, nu_eq, Ti_g, T_bc_e)
            Ti_next = solve_T(Ti_old, ne_prev, ne_new, chi_i_cur, S_i0, nu_eq, Te_next, T_bc_i)
            res = float(np.max(np.abs(Te_next - Te_g) / np.maximum(Te_g, 50.0)))
            Te_g = Te_next; Ti_g = Ti_next
            chi_e_prev = chi_e_cur; chi_i_prev = chi_i_cur
            if res < 1e-4:
                break

        max_res = max(max_res, res)
        Te = Te_g; Ti = Ti_g; ne_prev = ne_new
        if mode == "spreading":
            I_turb = I_new
        oob_acc += tr["oob_frac"]
        Te_hist[k] = Te; Ti_hist[k] = Ti; chi_e_hist[k] = chi_e_cur
        gam_hist[k] = tr["gam"]; tem_hist[k] = tr["tem_frac"]
        itg_hist[k] = tr["qe_itg"]; etg_hist[k] = tr["qe_etg"]
        I_hist[k] = I_turb; An_hist[k] = tr["An"]; Vloop_rel[k] = vl_rel

    return {
        "t_ms": t_arr_ms, "r": r, "rho": rho, "r_f": r_f, "rho_f": rho_f,
        "Te": Te_hist, "Ti": Ti_hist, "chi_e": chi_e_hist, "gam": gam_hist,
        "tem_frac": tem_hist, "qe_itg": itg_hist, "qe_etg": etg_hist,
        "I_turb": I_hist, "An": An_hist, "Vloop_rel": Vloop_rel,
        "P_ohm0_MW": P_ohm0_MW, "oob_frac_mean": (oob_acc / (n_steps + 1)).tolist(),
        "max_picard_res": max_res,
        "chi_e_t0_mid": float(chi_e0_tot[int(np.argmin(np.abs(rho_f - 0.45)))]),
    }


def make_smooth_east_profiles():
    df6 = pd.read_csv(os.path.join(DATA, "east_fig6_Te_profile.csv"))
    rho_d, Te_d = df6.rho_pre.values, df6.Te_pre_eV.values
    mod = lambda x, T0, a, b: T0 * np.maximum(1.0 - x ** a, 1e-4) ** b
    popt, _ = curve_fit(mod, rho_d, Te_d, p0=[1620, 1.6, 1.8], bounds=([1400, 1.0, 0.5], [1900, 4.0, 6.0]))
    rmse_Te = float(np.sqrt(np.mean((mod(rho_d, *popt) - Te_d) ** 2)))
    Te0_fn = lambda rho: mod(np.minimum(rho, 0.99), *popt)

    def make_Ti0_fn(ti_te_0=0.50, ati_fac=0.45):
        return lambda rho: ti_te_0 * popt[0] * np.maximum(1.0 - np.minimum(rho, 0.99) ** popt[1], 1e-4) ** (popt[2] * ati_fac)

    # Precomputed vector-extracted ne(rho, t) and a/Ln(rho, t) from EAST Fig. 3
    ne_rhos = np.array([0.0, 0.08, 0.28, 0.49, 0.72, 0.86])
    t_grid = np.linspace(-5.0, 105.0, 221)
    ne_curves = {}; aLn_curves = {}
    for rr in ne_rhos[1:]:
        df_n = pd.read_csv(os.path.join(DATA, f"east_fig3_ne_rho{rr:.2f}.csv"))
        vals_n = pd.Series(df_n.iloc[:, 1].values).rolling(5, center=True, min_periods=1).mean().values * 1e19
        ne_curves[rr] = np.interp(t_grid, df_n.t_ms.values, vals_n)
        df_a = pd.read_csv(os.path.join(DATA, f"east_fig3_aLn_rho{rr:.2f}.csv"))
        vals_a = pd.Series(df_a.iloc[:, 1].values).rolling(5, center=True, min_periods=1).mean().values
        # Convert EAST a/Ln (<0) -> QuaLiKiz An = -R/a * (a/Ln) (>0)
        aLn_curves[rr] = np.interp(t_grid, df_a.t_ms.values, -(1.87 / 0.45) * vals_a)

    ne_base = np.array([ne_curves[0.08][t_grid < 0].mean() * 1.005] +
                       [ne_curves[rr][t_grid < 0].mean() for rr in ne_rhos[1:]])
    ne_mat = np.vstack([ne_curves[0.08] * 1.005] + [ne_curves[rr] for rr in ne_rhos[1:]])
    # Smoothly anchor dne=0 for t <= 0 (eliminates step jump at t=0.25 ms from pre-puff jitter)
    dne_mat = ne_mat - ne_base[:, None]
    ramp = np.where(t_grid <= 0.0, 0.0, 1.0 - np.exp(-np.maximum(t_grid, 0.0) / 0.8))
    dne_mat = dne_mat * ramp[None, :]

    An_mat = np.vstack([np.zeros_like(t_grid)] + [aLn_curves[rr] for rr in ne_rhos[1:]])
    An_base = np.array([0.0] + [aLn_curves[rr][t_grid < 0].mean() for rr in ne_rhos[1:]])
    dAn_mat = (An_mat - An_base[:, None]) * ramp[None, :]

    def ne_fn_factory(scale_fac=1.0, use_pulse=True, pulse_amp=1.0):
        base_itp = PchipInterpolator(ne_rhos, ne_base, extrapolate=True)
        dne_itps = [PchipInterpolator(ne_rhos, dne_mat[:, j], extrapolate=True) for j in range(len(t_grid))]
        cache = {}
        def ne_fn(rho, t_ms):
            key = (len(rho), float(rho[-1]))
            if key not in cache:
                cache[key] = (base_itp(rho), np.vstack([itp(rho) for itp in dne_itps]))
            b_arr, d_arr = cache[key]
            base = scale_fac * b_arr
            if not use_pulse or t_ms <= 0:
                return np.maximum(base, 1e17)
            j = int(np.clip(np.searchsorted(t_grid, t_ms), 1, len(t_grid) - 1))
            w = (t_ms - t_grid[j - 1]) / (t_grid[j] - t_grid[j - 1])
            return np.maximum(base + scale_fac * pulse_amp * ((1.0 - w) * d_arr[j - 1] + w * d_arr[j]), 1e17)
        return ne_fn

    def An_override_factory(use_pulse=True):
        base_itp = PchipInterpolator(ne_rhos, An_base, extrapolate=True)
        dAn_itps = [PchipInterpolator(ne_rhos, dAn_mat[:, j], extrapolate=True) for j in range(len(t_grid))]
        cache = {}
        def fn(rho_f, t_ms):
            key = (len(rho_f), float(rho_f[-1]))
            if key not in cache:
                cache[key] = (base_itp(rho_f), np.vstack([itp(rho_f) for itp in dAn_itps]))
            b_arr, d_arr = cache[key]
            if not use_pulse or t_ms <= 0:
                return b_arr
            j = int(np.clip(np.searchsorted(t_grid, t_ms), 1, len(t_grid) - 1))
            w = (t_ms - t_grid[j - 1]) / (t_grid[j] - t_grid[j - 1])
            return b_arr + (1.0 - w) * d_arr[j - 1] + w * d_arr[j]
        return fn

    def make_Te_bc(rr):
        df = pd.read_csv(os.path.join(DATA, f"east_fig3_Te_rho{rr:.2f}.csv"))
        vals = pd.Series(df.iloc[:, 1].values).rolling(5, center=True, min_periods=1).mean().values
        base = vals[df.t_ms.values < 0].mean()
        t_v = df.t_ms.values
        T_ref = float(Te0_fn(rr))
        return lambda t_ms: T_ref if t_ms <= 0 else T_ref + float(np.interp(t_ms, t_v, vals - base))

    return Te0_fn, make_Ti0_fn, ne_fn_factory, An_override_factory, make_Te_bc(0.74), make_Te_bc(0.59), float(ne_base[0]), popt.tolist(), rmse_Te


def make_east_alt_reconstructions():
    """Alternative EAST #75609 density reconstructions matching Fig. 3's a/Ln knots:
      1. ne_hermite_factory: Cubic Hermite spline in ln(ne) matching BOTH all 5 Fig. 3 ne knots
         and all 5 Fig. 3 a/Ln knots identically (plus symmetry a/Ln(0)=0).
      2. ne_int_aLn_factory: Self-consistent ne(rho, t) obtained by integrating PCHIP of Fig. 3's
         a/Ln(rho, t) from rho=0.08 anchored at ne(0.08, t), preserving monotone a/Ln in (0.28, 0.49).
      Also returns exact Fundamental-Theorem-of-Calculus interval consistency diagnostics.
    """
    R_m, a_m = 1.87, 0.45
    rhos = np.array([0.08, 0.28, 0.49, 0.72, 0.86])
    R_vals = np.array([1.90, 2.00, 2.10, 2.20, 2.25])
    ne_rhos_0 = np.concatenate([[0.0], rhos])
    t_grid = np.linspace(-5.0, 105.0, 221)

    ne_raw = {}; aLn_raw = {}
    for rr in rhos:
        dfn = pd.read_csv(os.path.join(DATA, f"east_fig3_ne_rho{rr:.2f}.csv"))
        dfa = pd.read_csv(os.path.join(DATA, f"east_fig3_aLn_rho{rr:.2f}.csv"))
        vn = pd.Series(dfn.iloc[:, 1].values).rolling(5, center=True, min_periods=1).mean().values * 1e19
        va = pd.Series(dfa.iloc[:, 1].values).rolling(5, center=True, min_periods=1).mean().values
        ne_raw[rr] = np.interp(t_grid, dfn.t_ms.values, vn)
        aLn_raw[rr] = np.interp(t_grid, dfa.t_ms.values, va)

    ne_base_all = np.array([ne_raw[0.08][t_grid < 0].mean() * 1.005] + [ne_raw[rr][t_grid < 0].mean() for rr in rhos])
    aLn_base_all = np.array([0.0] + [aLn_raw[rr][t_grid < 0].mean() for rr in rhos])
    ne_mat = np.vstack([ne_raw[0.08] * 1.005] + [ne_raw[rr] for rr in rhos])
    aLn_mat = np.vstack([np.zeros_like(t_grid)] + [aLn_raw[rr] for rr in rhos])
    ramp = np.where(t_grid <= 0.0, 0.0, 1.0 - np.exp(-np.maximum(t_grid, 0.0) / 0.8))
    ne_ramped = ne_base_all[:, None] + (ne_mat - ne_base_all[:, None]) * ramp[None, :]
    aLn_ramped = aLn_base_all[:, None] + (aLn_mat - aLn_base_all[:, None]) * ramp[None, :]

    # Fundamental Theorem of Calculus audit on pre-puff profiles
    ftc = []
    ne_pre = ne_base_all[1:]; aLn_pre = aLn_base_all[1:]
    for k in range(len(rhos) - 1):
        dln_ne = float(np.log(ne_pre[k + 1] / ne_pre[k]))
        drho = float(rhos[k + 1] - rhos[k])
        dR_a = float((R_vals[k + 1] - R_vals[k]) / a_m)
        ftc.append({
            "interval": f"[{rhos[k]:.2f},{rhos[k+1]:.2f}]",
            "dln_ne": dln_ne,
            "trap_aLn_drho": float(0.5 * (aLn_pre[k] + aLn_pre[k + 1]) * drho),
            "secant_R_Ln_rho": float(-(R_m / a_m) * dln_ne / drho),
            "secant_R_Ln_Ra": float(-(R_m / a_m) * dln_ne / dR_a),
            "paper_R_Ln_left": float(-(R_m / a_m) * aLn_pre[k]),
            "paper_R_Ln_right": float(-(R_m / a_m) * aLn_pre[k + 1]),
        })
    base_int_aLn = PchipInterpolator(ne_rhos_0, aLn_base_all, extrapolate=True).antiderivative()
    ne_int_knots = ne_pre[0] * np.exp(base_int_aLn(rhos) - base_int_aLn(0.08))
    int_knot_err_pct = ((ne_int_knots / ne_pre) - 1.0) * 100.0
    ftc_info = {
        "intervals": ftc,
        "total_008_072_dln_ne": float(np.log(ne_pre[3] / ne_pre[0])),
        "total_008_072_int_aLn": float(base_int_aLn(0.72) - base_int_aLn(0.08)),
        "int_aLn_knot_err_pct": {f"rho_{r:.2f}": float(e) for r, e in zip(rhos, int_knot_err_pct)},
    }

    def ne_hermite_factory(scale_fac=1.0, use_pulse=True, pulse_amp=1.0, ne_knot_scale=None):
        nb = ne_base_all.copy()
        nm = ne_ramped.copy()
        if ne_knot_scale is not None:
            s = np.asarray(ne_knot_scale, dtype=np.float64)
            nb = nb * s
            nm = nm * s[:, None]
        nm = nb[:, None] + pulse_amp * (nm - nb[:, None])
        am = aLn_base_all[:, None] + pulse_amp * (aLn_ramped - aLn_base_all[:, None])
        base_itp = CubicHermiteSpline(ne_rhos_0, np.log(nb), aLn_base_all, extrapolate=True)
        itps = [CubicHermiteSpline(ne_rhos_0, np.log(nm[:, j]), am[:, j], extrapolate=True) for j in range(len(t_grid))]
        cache = {}
        def ne_fn(rho, t_ms):
            key = (len(rho), float(rho[-1]))
            if key not in cache:
                cache[key] = (np.exp(base_itp(rho)), np.vstack([np.exp(itp(rho)) for itp in itps]))
            b_arr, d_arr = cache[key]
            if not use_pulse or t_ms <= 0:
                return np.maximum(scale_fac * b_arr, 1e17)
            j = int(np.clip(np.searchsorted(t_grid, t_ms), 1, len(t_grid) - 1))
            w = (t_ms - t_grid[j - 1]) / (t_grid[j] - t_grid[j - 1])
            return np.maximum(scale_fac * ((1.0 - w) * d_arr[j - 1] + w * d_arr[j]), 1e17)
        return ne_fn

    def ne_int_aLn_factory(scale_fac=1.0, use_pulse=True, pulse_amp=1.0):
        nm = ne_base_all[:, None] + pulse_amp * (ne_ramped - ne_base_all[:, None])
        am = aLn_base_all[:, None] + pulse_amp * (aLn_ramped - aLn_base_all[:, None])
        base_itp = PchipInterpolator(ne_rhos_0, aLn_base_all, extrapolate=True).antiderivative()
        itps = [PchipInterpolator(ne_rhos_0, am[:, j], extrapolate=True).antiderivative() for j in range(len(t_grid))]
        cache = {}
        def ne_fn(rho, t_ms):
            key = (len(rho), float(rho[-1]))
            if key not in cache:
                b = ne_base_all[1] * np.exp(base_itp(rho) - base_itp(0.08))
                arr = np.vstack([nm[1, j] * np.exp(itps[j](rho) - itps[j](0.08)) for j in range(len(t_grid))])
                cache[key] = (b, arr)
            b_arr, d_arr = cache[key]
            if not use_pulse or t_ms <= 0:
                return np.maximum(scale_fac * b_arr, 1e17)
            j = int(np.clip(np.searchsorted(t_grid, t_ms), 1, len(t_grid) - 1))
            w = (t_ms - t_grid[j - 1]) / (t_grid[j] - t_grid[j - 1])
            return np.maximum(scale_fac * ((1.0 - w) * d_arr[j - 1] + w * d_arr[j]), 1e17)
        return ne_fn

    return ne_hermite_factory, ne_int_aLn_factory, ftc_info


def summarize_sim(sim, obs_rho=0.08, t_win=60.0):
    i_obs = int(np.argmin(np.abs(sim["rho"] - obs_rho)))
    dTe_pct = (sim["Te"][:, i_obs] - sim["Te"][0, i_obs]) / sim["Te"][0, i_obs] * 100.0
    dTe_0_eV = sim["Te"][:, 0] - sim["Te"][0, 0]
    dTe_0_pct = dTe_0_eV / sim["Te"][0, 0] * 100.0
    mw = sim["t_ms"] <= t_win
    imax = int(np.argmax(dTe_pct[mw])); imin = int(np.argmin(dTe_pct[mw]))
    i_43 = int(np.argmin(np.abs(sim["rho_f"] - 0.43)))
    i_18 = int(np.argmin(np.abs(sim["rho_f"] - 0.18)))
    i_66 = int(np.argmin(np.abs(sim["rho_f"] - 0.66)))
    i_15 = int(np.argmin(np.abs(sim["t_ms"] - 15.0)))
    i_28 = int(np.argmin(np.abs(sim["t_ms"] - min(28.0, sim["t_ms"][-1]))))
    m28_35 = (sim["t_ms"] >= 28.0) & (sim["t_ms"] <= 35.0)
    mean_28_35 = float(dTe_pct[m28_35].mean()) if np.any(m28_35) else None
    gam0 = np.maximum(sim["gam"][0], 1e-6)
    return {
        "max_dTe_pct": float(dTe_pct[mw][imax]),
        "mean_28_35_pct": mean_28_35,
        "max_dTe0_eV": float(dTe_0_eV[mw].max()),
        "max_dTe0_pct": float(dTe_0_pct[mw].max()),
        "t_peak_ms": float(sim["t_ms"][mw][imax]),
        "min_dTe_pct": float(dTe_pct[mw][imin]),
        "t_min_ms": float(sim["t_ms"][mw][imin]),
        "dTe_28ms_eV": float(sim["Te"][i_28, i_obs] - sim["Te"][0, i_obs]),
        "tem_frac_43_t0": float(sim["tem_frac"][0, i_43]),
        "tem_frac_43_t15": float(sim["tem_frac"][i_15, i_43]),
        "gam_43_t0": float(sim["gam"][0, i_43]),
        "gam_43_t15": float(sim["gam"][i_15, i_43]),
        "gam_core_t15_rel": float(sim["gam"][i_15, i_18] / gam0[i_18]),
        "gam_core_max_rel": float((sim["gam"][mw, i_18] / gam0[i_18]).max()),
        "gam_66_min_rel": float((sim["gam"][mw, i_66] / gam0[i_66]).min()),
        "I_core_t15_rel": float(sim["I_turb"][i_15, i_18]),
        "I_66_t15_rel": float(sim["I_turb"][i_15, i_66]),
        "Vloop_max_rel": float(sim["Vloop_rel"].max()),
        "P_ohm0_MW": sim["P_ohm0_MW"],
        "chi_e_t0_mid": sim["chi_e_t0_mid"],
        "oob_frac_max": float(np.max(sim["oob_frac_mean"])),
        "oob_nustar": float(sim["oob_frac_mean"][8]),
        "max_picard_res": sim["max_picard_res"],
    }


def run_benchmark_lbo_cmod(qlk):
    """Exp 1: C-Mod-like Ohmic LBO cold pulse (R=0.67, a=0.22, Bt=5.4 T, Ip=0.8 MA)."""
    print("=== EXP 1: Benchmark LBO Cold Pulse (C-Mod-like Ohmic LOC->SOC) ===")
    R_m, a_m, B0_T, I_p = 0.67, 0.22, 5.4, 0.8e6
    Te0_fn = lambda rho: 2200.0 * np.maximum(1.0 - rho ** 1.7, 1e-4) ** 2.0 + 80.0
    # Typical low-ne Ohmic plasma: Ti flatter than Te (ati_fac=0.45, Ti/Te(0)=0.65)
    Ti0_fn = lambda rho: 0.65 * 2200.0 * np.maximum(1.0 - rho ** 1.7, 1e-4) ** (2.0 * 0.45) + 80.0

    def make_ne_lbo(ne0):
        def ne_fn(rho, t_ms):
            # Peaked LOC-like Ohmic density profile (R/Ln ~ 4.5-5.5 at rho=0.45-0.55)
            base = ne0 * (1.0 - 0.88 * rho ** 2) ** 1.35 + 0.04 * ne0
            if t_ms <= 0:
                return base
            r_front = 0.65 - 0.045 * t_ms
            amp = 0.16 * ne0 * (1.0 - np.exp(-t_ms / 1.0)) * np.exp(-t_ms / 22.0)
            return base + amp * np.exp(-0.5 * ((rho - max(r_front, 0.05)) / 0.14) ** 2)
        return ne_fn

    Te_bc_lbo = lambda t_ms: Te0_fn(0.65) * (1.0 - 0.25 * (1.0 - np.exp(-max(t_ms, 0) / 1.0)) * np.exp(-max(t_ms, 0) / 14.0))
    res = {}
    for lbl, ne0 in [("low_0.5e20", 0.5e20), ("low_0.8e20", 0.8e20), ("mid_1.4e20", 1.4e20), ("high_2.5e20", 2.5e20)]:
        sim = simulate_1d_transport(
            a_m, R_m, B0_T, I_p, 0.65, Te0_fn, make_ne_lbo(ne0), Ti0_fn=Ti0_fn,
            q0=1.0, q95=4.0, Zeff=1.5, A_i=2.0, t_end_ms=40.0, dt_ms=0.25, N_r=45,
            Te_bc_fn=Te_bc_lbo, chi_bg_const=0.25, qlk=qlk, ohmic_mode="fixed", dndt_mode="enthalpy",
        )
        sm = summarize_sim(sim, obs_rho=0.05, t_win=40.0)
        res[lbl] = sm
        print(f"  [{lbl:12s}] max dTe0={sm['max_dTe0_pct']:+5.2f}%@{sm['t_peak_ms']:4.1f}ms, min={sm['min_dTe_pct']:+5.2f}%, "
              f"TEM(0.43)={sm['tem_frac_43_t0']:.2f}->{sm['tem_frac_43_t15']:.2f}, gam43={sm['gam_43_t0']:.3f}->{sm['gam_43_t15']:.3f}, P={sm['P_ohm0_MW']:.2f}MW")
    return res


def run_east_smbi(qlk, fluid):
    print("\n=== EXP 2: EAST SMBI #75609 (reversing) & #75592 (non-reversing) ===")
    Te0_fn, make_Ti0_fn, ne_fn_fac, An_ov_fac, Te_bc_74, Te_bc_59, ne0_base, popt, rmse_Te = make_smooth_east_profiles()
    R_m, a_m, B0_T, I_p = 1.87, 0.45, 2.24, 4.5e5
    print(f"  Smooth EAST Fig.6 fit: T0={popt[0]:.1f} eV, a={popt[1]:.3f}, b={popt[2]:.3f}, RMSE={rmse_Te:.1f} eV")

    # Calibrate single scalar C_QL of FluidITGTEM to match QLKNN10D qe_TEM at EAST rho=0.43, t=0 (ati_fac=0.45)
    # NOT tuned to any cold pulse!
    Ti0_ohmic = make_Ti0_fn(0.50, 0.45)
    r_tmp = np.linspace(0, 0.74 * a_m, 40); rho_tmp = r_tmp / a_m
    q_tmp = 1.0 + 4.55 * (rho_tmp / 0.95) ** 2
    s_tmp = np.gradient(np.log(q_tmp), np.maximum(rho_tmp, 1e-3)) * np.maximum(rho_tmp, 1e-3); s_tmp[0] = 0.0
    t_qlk0 = compute_qlk_transport(r_tmp, a_m, R_m, B0_T, ne_fn_fac(1.0, True)(rho_tmp, 0.0), Te0_fn(rho_tmp), Ti0_ohmic(rho_tmp), q_tmp, s_tmp, Zeff=1.8, qlk=qlk)
    t_fl0 = compute_qlk_transport(r_tmp, a_m, R_m, B0_T, ne_fn_fac(1.0, True)(rho_tmp, 0.0), Te0_fn(rho_tmp), Ti0_ohmic(rho_tmp), q_tmp, s_tmp, Zeff=1.8, use_fluid=True, fluid=qm.FluidITGTEM(C_QL=1.0))
    i43 = int(np.argmin(np.abs(0.5 * (rho_tmp[:-1] + rho_tmp[1:]) - 0.43)))
    c_ql_cal = float(t_qlk0["qe_gb"][i43] / max(t_fl0["qe_gb"][i43], 1e-6))
    fluid_cal = qm.FluidITGTEM(C_QL=c_ql_cal)
    print(f"  Calibrated FluidITGTEM C_QL = {c_ql_cal:.2f} (single-point match at EAST rho=0.43, t=0: QLK qe={t_qlk0['qe_gb'][i43]:.2f}, raw Fluid qe={t_fl0['qe_gb'][i43]:.3f})")

    configs = [
        ("ohmic_TEM_bc059_enth",      dict(ati=0.45, ti=0.50, om="fixed",            pulse=True,  dm="enthalpy", bc59=True)),
        ("ohmic_TEM_bc059_dil",       dict(ati=0.45, ti=0.50, om="fixed",            pulse=True,  dm="dilution", bc59=True)),
        ("ohmic_TEM_bc059_nodndt",    dict(ati=0.45, ti=0.50, om="fixed",            pulse=True,  dm="none",     bc59=True)),
        ("ohmic_TEM_bc059_constIp",   dict(ati=0.45, ti=0.50, om="spitzer_const_Ip", pulse=True,  dm="enthalpy", bc59=True)),
        ("ohmic_TEM_bc059_nopulse",   dict(ati=0.45, ti=0.50, om="fixed",            pulse=False, dm="none",     bc59=True)),
        ("ohmic_TEM_bc059_directAn",  dict(ati=0.45, ti=0.50, om="fixed",            pulse=True,  dm="enthalpy", bc59=True, direct_an=True)),
        ("ohmic_TEM_bc074_enth",      dict(ati=0.45, ti=0.50, om="fixed",            pulse=True,  dm="enthalpy", bc59=False)),
        ("ohmic_TEM_bc074_nopulse",   dict(ati=0.45, ti=0.50, om="fixed",            pulse=False, dm="none",     bc59=False)),
        ("mixed_ati060_bc059",        dict(ati=0.60, ti=0.55, om="fixed",            pulse=True,  dm="enthalpy", bc59=True)),
        ("itg_ati100_bc059",          dict(ati=1.00, ti=0.60, om="fixed",            pulse=True,  dm="enthalpy", bc59=True)),
        ("east75592_TEM_bc059_enth",  dict(ati=0.45, ti=0.50, om="fixed",            pulse=True,  dm="enthalpy", bc59=True, scale=1.6e19/ne0_base)),
        ("east75592_TEM_bc059_cIp",   dict(ati=0.45, ti=0.50, om="spitzer_const_Ip", pulse=True,  dm="enthalpy", bc59=True, scale=1.6e19/ne0_base)),
        ("fluid_TEM_bc059_enth",      dict(ati=0.45, ti=0.50, om="fixed",            pulse=True,  dm="enthalpy", bc59=True, uf=True)),
        ("spread_D02_boost2",         dict(ati=0.45, ti=0.50, om="fixed",            pulse=True,  dm="enthalpy", bc59=True, mode="spreading", spD=0.2, boost=2.0)),
        ("spread_D05_boost3",         dict(ati=0.45, ti=0.50, om="fixed",            pulse=True,  dm="enthalpy", bc59=True, mode="spreading", spD=0.5, boost=3.0)),
    ]
    cases = {}; saved_sims = {}
    for nm, cfg in configs:
        sc = cfg.get("scale", 1.0)
        rbc = 0.59 if cfg.get("bc59", True) else 0.74
        bc_fn = Te_bc_59 if cfg.get("bc59", True) else Te_bc_74
        an_ov = An_ov_fac(cfg["pulse"]) if cfg.get("direct_an", False) else None
        fl_use = fluid_cal if cfg.get("uf", False) else None
        sim = simulate_1d_transport(
            a_m, R_m, B0_T, I_p, rbc, Te0_fn,
            ne_fn_fac(scale_fac=sc, use_pulse=cfg["pulse"]),
            Ti0_fn=make_Ti0_fn(cfg["ti"], cfg["ati"]),
            q0=1.0, q95=5.55, Zeff=1.8, A_i=2.0,
            t_end_ms=75.0, dt_ms=0.25, N_r=45,
            Te_bc_fn=bc_fn, chi_bg_const=0.35,
            mode=cfg.get("mode", "local"), qlk=qlk, fluid=fl_use, use_fluid=cfg.get("uf", False),
            dndt_mode=cfg["dm"], ohmic_mode=cfg["om"],
            spread_D_fac=cfg.get("spD", 0.0), edge_turb_boost=cfg.get("boost", 0.0),
            An_override_fn=an_ov,
        )
        sm = summarize_sim(sim, obs_rho=0.08, t_win=65.0)
        cases[nm] = sm
        if nm in ("ohmic_TEM_bc059_enth", "ohmic_TEM_bc059_dil", "ohmic_TEM_bc059_nodndt",
                  "ohmic_TEM_bc059_constIp", "ohmic_TEM_bc059_nopulse", "east75592_TEM_bc059_enth",
                  "itg_ati100_bc059", "spread_D05_boost3"):
            saved_sims[nm] = sim
        print(f"  [{nm:25s}] dTe={sm['max_dTe_pct']:+5.2f}% ({sm['max_dTe0_eV']:+5.1f}eV)@{sm['t_peak_ms']:4.1f}ms, "
              f"min={sm['min_dTe_pct']:+5.2f}%, TEM43={sm['tem_frac_43_t0']:.2f}->{sm['tem_frac_43_t15']:.2f}, "
              f"g43={sm['gam_43_t0']:.3f}->{sm['gam_43_t15']:.3f}, gC15={sm['gam_core_t15_rel']:.2f}, "
              f"I15={sm['I_core_t15_rel']:.2f}, P={sm['P_ohm0_MW']:.2f}MW, VL={sm['Vloop_max_rel']:.2f}, oob={sm['oob_frac_max']:.2f}")

    # Density threshold scan (in-domain bc=0.59, enthalpy)
    print("\n  --- EAST #75609 -> #75592 density threshold scan (exp crit = 1.35 +/- 0.25 e19, bc=0.59) ---")
    ne_scan = np.linspace(0.6e19, 2.6e19, 11)
    scan_rows = []
    for ne_t in ne_scan:
        sc = ne_t / ne0_base
        s_t = summarize_sim(simulate_1d_transport(
            a_m, R_m, B0_T, I_p, 0.59, Te0_fn, ne_fn_fac(sc, True), Ti0_fn=make_Ti0_fn(0.50, 0.45),
            q0=1.0, q95=5.55, Zeff=1.8, t_end_ms=65.0, dt_ms=0.25, N_r=45,
            Te_bc_fn=Te_bc_59, chi_bg_const=0.35, qlk=qlk, ohmic_mode="fixed", dndt_mode="enthalpy",
        ), obs_rho=0.08, t_win=65.0)
        s_ip = summarize_sim(simulate_1d_transport(
            a_m, R_m, B0_T, I_p, 0.59, Te0_fn, ne_fn_fac(sc, True), Ti0_fn=make_Ti0_fn(0.50, 0.45),
            q0=1.0, q95=5.55, Zeff=1.8, t_end_ms=65.0, dt_ms=0.25, N_r=45,
            Te_bc_fn=Te_bc_59, chi_bg_const=0.35, qlk=qlk, ohmic_mode="spitzer_const_Ip", dndt_mode="enthalpy",
        ), obs_rho=0.08, t_win=65.0)
        s_nd = summarize_sim(simulate_1d_transport(
            a_m, R_m, B0_T, I_p, 0.59, Te0_fn, ne_fn_fac(sc, True), Ti0_fn=make_Ti0_fn(0.50, 0.45),
            q0=1.0, q95=5.55, Zeff=1.8, t_end_ms=65.0, dt_ms=0.25, N_r=45,
            Te_bc_fn=Te_bc_59, chi_bg_const=0.35, qlk=qlk, ohmic_mode="fixed", dndt_mode="none",
        ), obs_rho=0.08, t_win=65.0)
        scan_rows.append({
            "ne0_1e19": float(ne_t / 1e19),
            "enth_fixP_dTe_pct": s_t["max_dTe_pct"], "enth_fixP_tpeak": s_t["t_peak_ms"], "TEM43": s_t["tem_frac_43_t0"],
            "enth_constIp_dTe_pct": s_ip["max_dTe_pct"], "nodndt_fixP_dTe_pct": s_nd["max_dTe_pct"],
            "oob_nustar": s_t["oob_nustar"],
        })
        print(f"    ne0={ne_t/1e19:.2f}e19: enth={s_t['max_dTe_pct']:+5.2f}%@{s_t['t_peak_ms']:.1f}ms, "
              f"cIp={s_ip['max_dTe_pct']:+5.2f}%, nodndt={s_nd['max_dTe_pct']:+5.2f}%, TEM43={s_t['tem_frac_43_t0']:.2f}")

    # LHS uncertainty propagation (N=48, seed=42, in-domain bc=0.59, enthalpy)
    print("\n  --- EAST #75609 LHS uncertainty propagation (N=48, bc=0.59, enthalpy, fixedP) ---")
    rng = np.random.default_rng(42)
    N_lhs = 48
    u = np.column_stack([(rng.permutation(N_lhs) + rng.random(N_lhs)) / N_lhs for _ in range(6)])
    ati_s   = 0.35 + 0.55 * u[:, 0]
    tite_s  = 0.40 + 0.35 * u[:, 1]
    zeff_s  = 1.30 + 1.20 * u[:, 2]
    q0_s    = 0.85 + 0.35 * u[:, 3]
    chibg_s = 0.20 + 0.60 * u[:, 4]
    pamp_s  = 0.75 + 0.50 * u[:, 5]
    lhs_rows = []
    for i in range(N_lhs):
        sm = summarize_sim(simulate_1d_transport(
            a_m, R_m, B0_T, I_p, 0.59, Te0_fn, ne_fn_fac(1.0, True, pamp_s[i]),
            Ti0_fn=make_Ti0_fn(tite_s[i], ati_s[i]),
            q0=q0_s[i], q95=5.55, Zeff=zeff_s[i],
            t_end_ms=65.0, dt_ms=0.5, N_r=45, Te_bc_fn=Te_bc_59,
            chi_bg_const=chibg_s[i], qlk=qlk, ohmic_mode="fixed", dndt_mode="enthalpy",
        ), obs_rho=0.08, t_win=65.0)
        lhs_rows.append({
            "ati_fac": float(ati_s[i]), "ti_te_0": float(tite_s[i]), "Zeff": float(zeff_s[i]),
            "q0": float(q0_s[i]), "chi_bg": float(chibg_s[i]), "pulse_amp": float(pamp_s[i]),
            "max_dTe_pct": sm["max_dTe_pct"], "t_peak_ms": sm["t_peak_ms"],
            "tem_frac_43_t0": sm["tem_frac_43_t0"], "gam_43_ratio": sm["gam_43_t15"] / max(sm["gam_43_t0"], 1e-6),
            "gam_core_t15_rel": sm["gam_core_t15_rel"], "P_ohm0_MW": sm["P_ohm0_MW"],
        })
    df_lhs = pd.DataFrame(lhs_rows)
    df_lhs.to_csv(os.path.join(OUT, "east_lhs_uncertainty.csv"), index=False)
    print(f"    max_dTe_pct: med={df_lhs.max_dTe_pct.median():+.2f}%, IQR=[{df_lhs.max_dTe_pct.quantile(0.25):+.2f}, {df_lhs.max_dTe_pct.quantile(0.75):+.2f}], "
          f"range=[{df_lhs.max_dTe_pct.min():+.2f}, {df_lhs.max_dTe_pct.max():+.2f}]%, frac>1%={(df_lhs.max_dTe_pct>1.0).mean():.2f}")
    print(f"    t_peak_ms (among >1%): med={df_lhs[df_lhs.max_dTe_pct>1.0].t_peak_ms.median():.1f} ms")
    print(f"    gam_core(15ms) rel: med={df_lhs.gam_core_t15_rel.median():.2f}, max={df_lhs.gam_core_t15_rel.max():.2f} (vs EAST DBS 1.9-5.5x!)")
    print(f"    P_ohm0 MW: med={df_lhs.P_ohm0_MW.median():.2f} MW, IQR=[{df_lhs.P_ohm0_MW.quantile(0.25):.2f}, {df_lhs.P_ohm0_MW.quantile(0.75):.2f}]")

    pd.DataFrame(scan_rows).to_csv(os.path.join(OUT, "east_ne_threshold_scan.csv"), index=False)
    ref = saved_sims["ohmic_TEM_bc059_enth"]
    np.savez_compressed(
        os.path.join(OUT, "east_traces.npz"),
        t_ms=ref["t_ms"], rho=ref["rho"], rho_f=ref["rho_f"],
        Te_enth=ref["Te"], gam_enth=ref["gam"], tem_frac=ref["tem_frac"], chi_e_enth=ref["chi_e"], An_enth=ref["An"],
        Te_dil=saved_sims["ohmic_TEM_bc059_dil"]["Te"],
        Te_nodndt=saved_sims["ohmic_TEM_bc059_nodndt"]["Te"],
        Te_constIp=saved_sims["ohmic_TEM_bc059_constIp"]["Te"],
        Te_no_pulse=saved_sims["ohmic_TEM_bc059_nopulse"]["Te"],
        Te_high_ne=saved_sims["east75592_TEM_bc059_enth"]["Te"],
        Te_itg=saved_sims["itg_ati100_bc059"]["Te"],
        gam_itg=saved_sims["itg_ati100_bc059"]["gam"],
        Te_spread=saved_sims["spread_D05_boost3"]["Te"],
        I_spread=saved_sims["spread_D05_boost3"]["I_turb"],
    )
    return {
        "east_fig6_fit": {"T0": popt[0], "a": popt[1], "b": popt[2], "rmse_eV": rmse_Te},
        "fluid_C_QL_calibrated": c_ql_cal,
        "cases": cases,
        "ne_scan": scan_rows,
        "lhs_summary": {
            "N": N_lhs,
            "max_dTe_pct_med": float(df_lhs.max_dTe_pct.median()),
            "max_dTe_pct_q25": float(df_lhs.max_dTe_pct.quantile(0.25)),
            "max_dTe_pct_q75": float(df_lhs.max_dTe_pct.quantile(0.75)),
            "max_dTe_pct_min": float(df_lhs.max_dTe_pct.min()),
            "max_dTe_pct_max": float(df_lhs.max_dTe_pct.max()),
            "frac_gt_1pct": float((df_lhs.max_dTe_pct > 1.0).mean()),
            "frac_gt_3pct": float((df_lhs.max_dTe_pct > 3.0).mean()),
            "t_peak_ms_med_gt1": float(df_lhs[df_lhs.max_dTe_pct > 1.0].t_peak_ms.median()) if (df_lhs.max_dTe_pct > 1.0).any() else None,
            "gam_core_t15_med": float(df_lhs.gam_core_t15_rel.median()),
            "gam_core_t15_max": float(df_lhs.gam_core_t15_rel.max()),
            "P_ohm0_MW_med": float(df_lhs.P_ohm0_MW.median()),
            "P_ohm0_MW_q25": float(df_lhs.P_ohm0_MW.quantile(0.25)),
            "P_ohm0_MW_q75": float(df_lhs.P_ohm0_MW.quantile(0.75)),
        },
    }, fluid_cal


def run_hl2a_gaspuff(qlk):
    print("\n=== EXP 3: HL-2A Gas Puff (#37075 low ne vs #37079 high ne) ===")
    dfh = pd.read_csv(os.path.join(DATA, "hl2a_fig2b_Te_profiles.csv"))
    Te0_itp = PchipInterpolator(dfh.rho.values, dfh.Te_m2ms_keV.values * 1000.0, extrapolate=True)
    R_m, a_m, B0_T, I_p = 1.65, 0.40, 1.35, 1.7e5
    t_pts = np.array([0.0, 3.0, 14.0, 28.0, 45.0])
    T65_pts = np.array([
        np.interp(0.65, dfh.rho.values, dfh[col].values * 1000.0)
        for col in ["Te_m2ms_keV", "Te_3ms_keV", "Te_14ms_keV", "Te_28ms_keV", "Te_m2ms_keV"]
    ])
    Te_bc_65 = lambda t_ms: float(np.interp(t_ms, t_pts, T65_pts))

    def make_ne_hl2a(ne0, amp_frac=0.25, v_ms=25.0, r_dep=0.72, width=0.18):
        def ne_fn(rho, t_ms):
            base = ne0 * (1.0 - 0.82 * rho ** 2) ** 0.9 + 0.05e19
            if t_ms <= 0 or amp_frac <= 0:
                return base
            r_front = r_dep - (v_ms * t_ms * 1e-3) / a_m
            env = (1.0 - np.exp(-t_ms / 1.5)) * np.exp(-t_ms / 30.0)
            return base + amp_frac * ne0 * env * np.exp(-0.5 * ((rho - max(r_front, 0.08)) / width) ** 2)
        return ne_fn

    rows = []
    for ne_lbl, ne0 in [("low_1.05e19", 1.05e19), ("high_1.92e19", 1.92e19)]:
        for ati_fac in [0.45, 0.70]:
            Ti0_fn = lambda rho, af=ati_fac: 0.50 * 1055.0 * np.maximum(Te0_itp(rho) / 1055.0, 0.02) ** af
            for amp, v_ms in [(0.0, 25.0), (0.20, 15.0), (0.20, 40.0), (0.40, 25.0), (0.40, 50.0)]:
                sim = simulate_1d_transport(
                    a_m, R_m, B0_T, I_p, 0.65, Te0_itp, make_ne_hl2a(ne0, amp, v_ms),
                    Ti0_fn=Ti0_fn, q0=1.0, q95=4.0, Zeff=2.0, A_i=2.0,
                    t_end_ms=35.0, dt_ms=0.25, N_r=50, Te_bc_fn=Te_bc_65,
                    chi_bg_const=0.5, qlk=qlk, ohmic_mode="fixed",
                )
                sm = summarize_sim(sim, obs_rho=0.09, t_win=35.0)
                i_09 = int(np.argmin(np.abs(sim["rho_f"] - 0.09)))
                i_2 = int(round(2.0 / 0.25))
                t_on = float(sim["t_ms"][np.argmax(np.abs(sim["Te"][:, 0] - sim["Te"][0, 0]) / sim["Te"][0, 0] > 0.01)]) if np.any(np.abs(sim["Te"][:, 0] - sim["Te"][0, 0]) / sim["Te"][0, 0] > 0.01) else np.nan
                rows.append({
                    "ne_case": ne_lbl, "ati_fac": ati_fac, "amp_frac": amp, "v_ms": v_ms,
                    "max_dTe_pct": sm["max_dTe_pct"], "t_peak_ms": sm["t_peak_ms"],
                    "t_onset_1pct_ms": t_on, "tem_frac_43_t0": sm["tem_frac_43_t0"],
                    "gam_09_t2_rel": float(sim["gam"][i_2, i_09] / max(sim["gam"][0, i_09], 1e-6)),
                    "P_ohm0_MW": sm["P_ohm0_MW"],
                })
    # Also test constant-Ip global V_loop effect for low density
    Ti0_oh = lambda rho: 0.50 * 1055.0 * np.maximum(Te0_itp(rho) / 1055.0, 0.02) ** 0.45
    sim_ip = simulate_1d_transport(
        a_m, R_m, B0_T, I_p, 0.65, Te0_itp, make_ne_hl2a(1.05e19, 0.40, 25.0),
        Ti0_fn=Ti0_oh, q0=1.0, q95=4.0, Zeff=2.0, t_end_ms=35.0, dt_ms=0.25, N_r=50,
        Te_bc_fn=Te_bc_65, chi_bg_const=0.5, qlk=qlk, ohmic_mode="spitzer_const_Ip",
    )
    sm_ip = summarize_sim(sim_ip, obs_rho=0.09, t_win=35.0)
    df_hl = pd.DataFrame(rows)
    df_hl.to_csv(os.path.join(OUT, "hl2a_pulse_scan.csv"), index=False)
    print(df_hl.to_string(index=False))
    print(f"  [HL-2A constIp, ati=0.45, amp=0.40, v=25] max dTe(0.09)={sm_ip['max_dTe_pct']:+.2f}%@{sm_ip['t_peak_ms']:.1f}ms, VL={sm_ip['Vloop_max_rel']:.3f}")
    return {"scan": rows, "constIp_ati045_amp40_v25": sm_ip}


def run_aditya_gaspuff(qlk, fluid_cal):
    print("\n=== EXP 4: ADITYA-U #36136 Gas Puff (nu* = 1.4-2.6 > QLKNN ceiling!) ===")
    dfa = pd.read_csv(os.path.join(DATA, "aditya_fig1_profiles.csv"))
    R_m, a_m, B0_T, I_p = 0.75, 0.25, 1.2, 1.5e5
    Te0_itp = PchipInterpolator(dfa.rho.values, dfa.Te_before_eV.values, extrapolate=True)
    neb_itp = PchipInterpolator(dfa.rho.values, dfa.ne_before_1e19.values * 1e19, extrapolate=True)
    nea_itp = PchipInterpolator(dfa.rho.values, dfa.ne_after_1e19.values * 1e19, extrapolate=True)

    # Snapshot benchmark vs GTC (Alageshan et al. 2026: De drops 84%, mode peak shifts 0.5 -> 0.75 in psi/psiX ~ rho 0.7 -> 0.87)
    r = np.linspace(0.0, 0.88 * a_m, 45); rho = r / a_m
    Te = np.maximum(Te0_itp(rho), 10.0); Ti = Te / 3.0
    q = 1.0 + 3.0 * rho ** 2
    smag = np.gradient(np.log(q), np.maximum(rho, 1e-3)) * np.maximum(rho, 1e-3); smag[0] = 0.0
    snaps = {}
    for nm, uf, fl_use in [("QLKNN10D_clamped", False, None), ("FluidITGTEM_full_nustar", True, fluid_cal)]:
        tb = compute_qlk_transport(r, a_m, R_m, B0_T, neb_itp(rho), Te, Ti, q, smag, Zeff=2.0, A_i=1.0, qlk=qlk, fluid=fl_use, use_fluid=uf)
        ta = compute_qlk_transport(r, a_m, R_m, B0_T, nea_itp(rho), Te, Ti, q, smag, Zeff=2.0, A_i=1.0, qlk=qlk, fluid=fl_use, use_fluid=uf)
        rf = 0.5 * (rho[:-1] + rho[1:])
        mid = (rf >= 0.30) & (rf <= 0.70)
        red_pct = (1.0 - np.mean(ta["chi_e_turb"][mid]) / max(np.mean(tb["chi_e_turb"][mid]), 1e-9)) * 100.0
        snaps[nm] = {
            "chi_e_before_mid": float(np.mean(tb["chi_e_turb"][mid])),
            "chi_e_after_mid": float(np.mean(ta["chi_e_turb"][mid])),
            "chi_e_red_pct": float(red_pct),
            "gam_peak_rho_before": float(rf[np.argmax(tb["gam"])]),
            "gam_peak_rho_after": float(rf[np.argmax(ta["gam"])]),
            "oob_nustar_frac": float(tb["oob_frac"][8]),
        }
        print(f"  [Snapshot {nm:24s}] chi_e mid: {snaps[nm]['chi_e_before_mid']:.2f}->{snaps[nm]['chi_e_after_mid']:.2f} ({red_pct:+.1f}%), "
              f"peak rho: {snaps[nm]['gam_peak_rho_before']:.2f}->{snaps[nm]['gam_peak_rho_after']:.2f}, OOB nu*={snaps[nm]['oob_nustar_frac']:.2f}")

    # Time-dependent ADITYA-U: static before/after profiles (Fig. 1c) with ASSUMED temporal
    # evolution (exponential rise tau=0.5 ms to match ~1 ms central line-averaged rise,
    # assumed 8 ms exponential decay, linear profile interpolation, and assumed 25% edge Te drop
    # with 0.5 ms rise / 6 ms decay; these temporal forms are modeling choices, not measured).
    def ne_aditya(rho, t_ms):
        if t_ms <= 0:
            return neb_itp(rho)
        f = (1.0 - np.exp(-t_ms / 0.5)) * np.exp(-max(t_ms - 1.0, 0.0) / 8.0)
        return (1.0 - f) * neb_itp(rho) + f * nea_itp(rho)

    td = {}
    for nm, uf, om, fl_use in [
        ("QLKNN_fixedP",  False, "fixed",            None),
        ("QLKNN_constIp", False, "spitzer_const_Ip", None),
        ("Fluid_fixedP",  True,  "fixed",            fluid_cal),
        ("Fluid_constIp", True,  "spitzer_const_Ip", fluid_cal),
    ]:
        sim = simulate_1d_transport(
            a_m, R_m, B0_T, I_p, 0.85, Te0_itp, ne_aditya, Ti_Te_0=1.0 / 3.0,
            q0=1.0, q95=4.0, Zeff=2.0, A_i=1.0, t_end_ms=12.0, dt_ms=0.1, N_r=45,
            Te_bc_fn=lambda t: float(Te0_itp(0.85)) * (1.0 - 0.25 * (1.0 - np.exp(-max(t, 0) / 0.5)) * np.exp(-max(t, 0) / 6.0)),
            chi_bg_const=0.5, qlk=qlk, fluid=fl_use, use_fluid=uf, ohmic_mode=om,
        )
        sm = summarize_sim(sim, obs_rho=0.05, t_win=12.0)
        td[nm] = sm
        print(f"  [TD ADITYA {nm:14s}] max dTe0={sm['max_dTe0_pct']:+5.2f}% ({sm['max_dTe0_eV']:+5.1f}eV)@{sm['t_peak_ms']:.2f}ms, P={sm['P_ohm0_MW']:.2f}MW, VL={sm['Vloop_max_rel']:.2f}")
    return {"snapshot": snaps, "time_dependent": td}


def run_convergence(qlk):
    print("\n=== EXP 5: (N_r, dt) Convergence Study (EAST #75609 ohmic_TEM_bc059_enth) ===")
    Te0_fn, make_Ti0_fn, ne_fn_fac, _, _, Te_bc_59, _, _, _ = make_smooth_east_profiles()
    R_m, a_m, B0_T, I_p = 1.87, 0.45, 2.24, 4.5e5
    Ti0_fn = make_Ti0_fn(0.50, 0.45)

    ref = simulate_1d_transport(
        a_m, R_m, B0_T, I_p, 0.59, Te0_fn, ne_fn_fac(1.0, True), Ti0_fn=Ti0_fn,
        q0=1.0, q95=5.55, Zeff=1.8, t_end_ms=60.0, dt_ms=0.05, N_r=120,
        Te_bc_fn=Te_bc_59, chi_bg_const=0.35, qlk=qlk, ohmic_mode="fixed", dndt_mode="enthalpy",
    )
    ref_prof = ref["Te"][int(np.argmin(np.abs(ref["t_ms"] - 30.0)))]
    rows = []
    for Nr, dt_ms in [(25, 0.25), (45, 0.25), (70, 0.25), (45, 1.0), (45, 0.5), (45, 0.1), (120, 0.05)]:
        if (Nr, dt_ms) == (120, 0.05):
            sim = ref
        else:
            sim = simulate_1d_transport(
                a_m, R_m, B0_T, I_p, 0.59, Te0_fn, ne_fn_fac(1.0, True), Ti0_fn=Ti0_fn,
                q0=1.0, q95=5.55, Zeff=1.8, t_end_ms=60.0, dt_ms=dt_ms, N_r=Nr,
                Te_bc_fn=Te_bc_59, chi_bg_const=0.35, qlk=qlk, ohmic_mode="fixed", dndt_mode="enthalpy",
            )
        sm = summarize_sim(sim, obs_rho=0.08, t_win=60.0)
        p30 = np.interp(ref["rho"], sim["rho"], sim["Te"][int(np.argmin(np.abs(sim["t_ms"] - 30.0)))])
        l2 = float(np.sqrt(np.mean((p30 - ref_prof) ** 2)))
        rows.append({
            "N_r": Nr, "dt_ms": dt_ms,
            "max_dTe_pct": sm["max_dTe_pct"], "t_peak_ms": sm["t_peak_ms"],
            "dTe_28ms_eV": sm["dTe_28ms_eV"], "L2_30ms_vs_ref_eV": l2,
            "max_picard_res": sm["max_picard_res"],
        })
        print(f"  N_r={Nr:3d}, dt={dt_ms:4.2f}ms: dTe={sm['max_dTe_pct']:+6.3f}%@{sm['t_peak_ms']:5.2f}ms, "
              f"dTe28={sm['dTe_28ms_eV']:+6.2f}eV, L2={l2:.3f}eV, res={sm['max_picard_res']:.1e}")
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "convergence_east.csv"), index=False)
    return rows


def main():
    t0 = time.time()
    qlk = qm.QLKNN10D()
    exp1 = run_benchmark_lbo_cmod(qlk)
    exp2, fluid_cal = run_east_smbi(qlk, None)
    exp3 = run_hl2a_gaspuff(qlk)
    exp4 = run_aditya_gaspuff(qlk, fluid_cal)
    exp5 = run_convergence(qlk)
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump({
            "runtime_s": float(time.time() - t0),
            "exp1_lbo_cmod": exp1,
            "exp2_east_smbi": exp2,
            "exp3_hl2a_gaspuff": exp3,
            "exp4_aditya_gaspuff": exp4,
            "exp5_convergence": exp5,
        }, f, indent=2)
    print(f"\nDONE in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()

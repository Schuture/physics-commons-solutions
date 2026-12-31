#!/usr/bin/env python3
"""ADITYA-U #36136 amplitude-vs-timing trade-off, GTC-84% proxy, parameter sensitivity & sawtooth-clamped diffusion (~4 min).

Tests whether the ADITYA-U amplitude shortfall (+1.9-2.9% modelled vs ~10-13% Fig. 1b) or
timing miss under physical Ohmic feedback can be resolved by:
  1. Lowering the background diffusivity floor chi_bg from 0.50 down to 0.05 m^2/s (QLKNN10D &
     FluidITGTEM under both fixed-P and frozen-j0), revealing a strict amplitude-vs-timing trade-off.
  2. Eliminating the local models' inner eta_e-TEM artifact via a synthetic GTC-calibrated -84%
     outer-TEM diffusivity drop on rho in [0.45, 0.85] (fixed-P & frozen-j0).
  3. Adding core sawtooth diffusivity (chi_saw = 2-10 m^2/s inside rho < 0.30) and/or a measured-like
     +80% transient V_loop(t) edge boundary pulse to the coupled 1D Spitzer resistive current-diffusion PDE.
  4. Varying unmeasured ADITYA-U plasma parameters (B_T, Z_eff, Ti/Te, q95) under fixed-P and frozen-j0.
Generates results/aditya_chibg_and_gtc_audit.csv, results/aditya_diff_sawtooth_audit.csv,
results/aditya_param_sensitivity.csv, results/aditya_chibg_audit.json, and figures/fig6_aditya_chibg_tradeoff.png.
"""
import json
import os
import time
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator

import qlknn_model as qm
import simulate_cold_pulse as sc
import supplement_checks as sup

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "results")
FIGS = os.path.join(ROOT, "figures")
os.makedirs(OUT, exist_ok=True)
os.makedirs(FIGS, exist_ok=True)


def load_aditya_profiles():
    dfa = pd.read_csv(os.path.join(DATA, "aditya_fig1_profiles.csv"))
    Te0_a = PchipInterpolator(dfa.rho.values, dfa.Te_before_eV.values, extrapolate=True)
    neb_a = PchipInterpolator(dfa.rho.values, dfa.ne_before_1e19.values * 1e19, extrapolate=True)
    nea_a = PchipInterpolator(dfa.rho.values, dfa.ne_after_1e19.values * 1e19, extrapolate=True)

    def ne_a(rho, t_ms):
        if t_ms <= 0:
            return neb_a(rho)
        f = (1.0 - np.exp(-t_ms / 0.5)) * np.exp(-max(t_ms - 1.0, 0.0) / 8.0)
        return (1.0 - f) * neb_a(rho) + f * nea_a(rho)

    Tbc_a = lambda t: float(Te0_a(0.85)) * (1.0 - 0.25 * (1.0 - np.exp(-max(t, 0.0) / 0.5)) * np.exp(-max(t, 0.0) / 6.0))
    return Te0_a, neb_a, nea_a, ne_a, Tbc_a


def run_chibg_scan(qlk, fluid_cal):
    print("=== 1. ADITYA-U #36136 chi_bg Amplitude-vs-Timing & tau_Ee Audit ===")
    Te0_a, neb_a, _, ne_a, Tbc_a = load_aditya_profiles()
    R_a, a_a, B_a, Ip_a = 0.75, 0.25, 1.2, 1.5e5
    r = np.linspace(0.0, 0.85 * a_a, 45); dr = r[1] - r[0]; rho = r / a_a
    vol_w = (2.0 * np.pi * R_a) * (2.0 * np.pi * r * dr)
    vol_w[0] = (2.0 * np.pi * R_a) * (np.pi * (0.5 * dr) ** 2)
    W_e_J = float(np.sum(1.5 * neb_a(rho) * Te0_a(rho) * qm.E_CHARGE * vol_w))
    W_tot_J = float(np.sum(1.5 * neb_a(rho) * (Te0_a(rho) + Te0_a(rho) / 3.0) * qm.E_CHARGE * vol_w))
    m35 = rho <= 0.35

    rows = []
    traces = {}
    for mtag, uf, fl in [("QLKNN10D", False, None), ("FluidITGTEM", True, fluid_cal)]:
        for chi_bg in [0.05, 0.15, 0.30, 0.50]:
            s_fx = sc.simulate_1d_transport(
                a_a, R_a, B_a, Ip_a, 0.85, Te0_a, ne_a, Ti_Te_0=1.0 / 3.0,
                q0=1.0, q95=4.0, Zeff=2.0, A_i=1.0, t_end_ms=14.0, dt_ms=0.1, N_r=45,
                Te_bc_fn=Tbc_a, chi_bg_const=chi_bg, qlk=qlk, fluid=fl, use_fluid=uf,
                ohmic_mode="fixed", dndt_mode="enthalpy", n_picard=15, relax=0.25,
            )
            s_fj = sup.sim_frozen_j(
                a_a, R_a, B_a, 0.85, Te0_a, ne_a, lambda x: Te0_a(x) / 3.0,
                1.0, 4.0, 2.0, 1.0, 14.0, 0.1, 45, Tbc_a, chi_bg,
                qlk=qlk, fluid=fl, use_fluid=uf, dndt_mode="enthalpy", n_picard=15, relax=0.25,
            )
            tau_Ee = (W_e_J / max(s_fx["P_ohm0_MW"] * 1e6, 1.0)) * 1e3
            for om_lbl, s_obj in [("fixed", s_fx), ("frozen_j0", s_fj)]:
                T = s_obj["Te"]; t_ms = s_obj["t_ms"]
                d0 = (T[:, 0] / T[0, 0] - 1.0) * 100.0
                d35 = (T[:, m35].mean(axis=1) / T[0, m35].mean() - 1.0) * 100.0
                im = int(np.argmax(d0))
                row = {
                    "family": "chibg_scan", "model": mtag, "ohmic_mode": om_lbl,
                    "chi_bg": float(chi_bg), "chi_turb0": None,
                    "P_ohm0_MW": float(s_fx["P_ohm0_MW"]), "tau_Ee_ms": float(tau_Ee),
                    "max_dTe0_pct": float(d0[im]), "t_peak_ms": float(t_ms[im]),
                    "chord_035_max_pct": float(d35.max()), "chord_035_t_peak_ms": float(t_ms[np.argmax(d35)]),
                    "min_dTe0_pct": float(d0.min()),
                }
                rows.append(row)
                if mtag == "QLKNN10D" and chi_bg in (0.05, 0.50):
                    traces[f"QLK_{om_lbl}_bg{chi_bg:.2f}"] = (t_ms.copy(), d0.copy())
            print(f"  [{mtag:11s} chi_bg={chi_bg:.2f}] P={s_fx['P_ohm0_MW']:.3f}MW, tau_Ee={tau_Ee:.2f}ms | "
                  f"fixed: {rows[-2]['max_dTe0_pct']:+5.2f}%@{rows[-2]['t_peak_ms']:4.2f}ms | "
                  f"frozen_j0: {rows[-1]['max_dTe0_pct']:+5.2f}%@{rows[-1]['t_peak_ms']:4.2f}ms")
    return rows, traces, {"W_e_J": W_e_J, "W_tot_J": W_tot_J}


def run_gtc_proxy():
    print("\n=== 2. GTC-Calibrated -84% Outer-TEM Suppression Proxy (No Inner eta_e-TEM Artifact) ===")
    Te0_a, neb_a, _, ne_a, Tbc_a = load_aditya_profiles()
    R_a, a_a = 0.75, 0.25
    N_r = 45; dt_ms = 0.1; t_end_ms = 14.0
    r = np.linspace(0.0, 0.85 * a_a, N_r); dr = r[1] - r[0]; r_f = 0.5 * (r[:-1] + r[1:])
    rho = r / a_a; rho_f = r_f / a_a
    vol_w = (2.0 * np.pi * R_a) * (2.0 * np.pi * r * dr)
    vol_w[0] = (2.0 * np.pi * R_a) * (np.pi * (0.5 * dr) ** 2)
    Te0 = np.maximum(Te0_a(rho), 10.0); Ti0 = Te0 / 3.0; ne0 = neb_a(rho)
    W_e_J = float(np.sum(1.5 * ne0 * Te0 * qm.E_CHARGE * vol_w))
    q = 1.0 + 3.0 * (rho / 0.95) ** 2
    m35 = rho <= 0.35
    w_turb = np.exp(-0.5 * ((rho_f - 0.65) / 0.18) ** 2)
    mask_s = (rho_f >= 0.45) & (rho_f <= 0.85)

    def flux_div(np_, cf, Tp):
        nf = 0.5 * (np_[:-1] + np_[1:])
        qf = -nf * cf * (Tp[1:] - Tp[:-1]) / dr
        d = np.zeros_like(Tp)
        d[0] = (r_f[0] * qf[0]) / (0.125 * dr * dr)
        d[1:-1] = (r_f[1:] * qf[1:] - r_f[:-1] * qf[:-1]) / (r[1:-1] * dr)
        return d

    rows = []
    for chi_bg, chi_t0 in [(0.50, 0.8), (0.20, 1.5), (0.15, 2.5), (0.10, 3.5)]:
        chi_e0 = chi_bg + chi_t0 * w_turb
        chi_i0 = chi_bg + 0.15 * chi_t0 * w_turb
        _, nu_ei0 = qm.calc_nu_star(ne0, Te0, q, R_a, np.maximum(r, 1e-3), Zeff=2.0)
        nu_eq0 = 1.5 * ne0 * (2.0 * qm.M_E / (1.0 * qm.M_PROTON)) * nu_ei0
        S_e0 = flux_div(ne0, chi_e0, Te0) + nu_eq0 * (Te0 - Ti0)
        S_i0 = flux_div(ne0, chi_i0, Ti0) - nu_eq0 * (Te0 - Ti0)
        S_e_pos = np.maximum(S_e0, 0.0); S_e_res = S_e0 - S_e_pos
        P_MW = float(np.sum(S_e_pos * vol_w) * qm.E_CHARGE * 1e-6)
        tau_Ee = (W_e_J / max(P_MW * 1e6, 1.0)) * 1e3

        for om in ("fixed", "frozen_j0"):
            dt = dt_ms * 1e-3; n_steps = int(round(t_end_ms / dt_ms)); t_arr = np.arange(n_steps + 1) * dt_ms
            Te = Te0.copy(); Ti = Ti0.copy(); ne_prev = ne0.copy()
            Te_h = np.zeros((n_steps + 1, N_r)); Te_h[0] = Te0
            for k in range(1, n_steps + 1):
                t_ms = t_arr[k]
                ne_new = ne_a(rho, t_ms)
                f_t = (1.0 - np.exp(-t_ms / 0.5)) * np.exp(-max(t_ms - 1.0, 0.0) / 8.0)
                chi_e = chi_bg + chi_t0 * w_turb * np.where(mask_s, 1.0 - 0.84 * f_t, 1.0)
                chi_i = chi_bg + 0.15 * chi_t0 * w_turb * np.where(mask_s, 1.0 - 0.84 * f_t, 1.0)
                Tbc_e = float(Tbc_a(t_ms)); Tbc_i = float(Ti0[-1] * (Tbc_e / Te0[-1]))
                dndt = (ne_new - ne_prev) / dt; diag_dn = -dndt
                int_r = np.zeros(N_r - 1); int_r[0] = -0.125 * dr * dr * dndt[0]
                int_r[1:] = int_r[0] - np.cumsum(r[1:-1] * dr * dndt[1:-1])
                Gn = np.interp(r, r_f, int_r / r_f)
                adv_e = np.zeros(N_r); adv_e[1:-1] = -2.5 * Gn[1:-1] * np.gradient(Te, dr)[1:-1]
                adv_i = np.zeros(N_r); adv_i[1:-1] = -2.5 * Gn[1:-1] * np.gradient(Ti, dr)[1:-1]
                Te_g = Te.copy(); Ti_g = Ti.copy()
                for _ in range(10):
                    _, nu_ei = qm.calc_nu_star(ne_new, Te_g, q, R_a, np.maximum(r, 1e-3), Zeff=2.0)
                    nu_eq = 1.5 * ne_new * (2.0 * qm.M_E / (1.0 * qm.M_PROTON)) * nu_ei
                    S_e = S_e0 if om == "fixed" else (S_e_pos * np.clip((Te_g / Te0) ** -1.5, 0.2, 5.0) + S_e_res)
                    def step1(To, cf, S_, Toth, Tbc, adv):
                        nf = 0.5 * (ne_new[:-1] + ne_new[1:]); cf_ = nf * cf / dr
                        lo = np.zeros(N_r - 1); dg = np.zeros(N_r); up = np.zeros(N_r - 1); rh = np.zeros(N_r)
                        cap = 1.5 * ne_new / dt; c0 = r_f[0] * cf_[0] / (0.125 * dr * dr)
                        dg[0] = cap[0] + c0 + nu_eq[0] + diag_dn[0]; up[0] = -c0
                        rh[0] = cap[0] * To[0] + S_[0] + nu_eq[0] * Toth[0] + adv[0]
                        ri = r[1:-1]; cl = r_f[:-1] * cf_[:-1] / (ri * dr); cr = r_f[1:] * cf_[1:] / (ri * dr)
                        lo[:-1] = -cl; up[1:] = -cr; dg[1:-1] = cap[1:-1] + cl + cr + nu_eq[1:-1] + diag_dn[1:-1]
                        rh[1:-1] = cap[1:-1] * To[1:-1] + S_[1:-1] + nu_eq[1:-1] * Toth[1:-1] + adv[1:-1]
                        dg[-1] = 1.0; rh[-1] = Tbc
                        return np.clip(sc.tridiag_solve(lo, dg, up, rh), 5.0, 2e4)
                    Te_n = step1(Te, chi_e, S_e, Ti_g, Tbc_e, adv_e)
                    Ti_n = step1(Ti, chi_i, S_i0, Te_n, Tbc_i, adv_i)
                    Te_g = Te_n; Ti_g = Ti_n
                Te = Te_g; Ti = Ti_g; ne_prev = ne_new; Te_h[k] = Te
            d0 = (Te_h[:, 0] / Te_h[0, 0] - 1.0) * 100.0
            d35 = (Te_h[:, m35].mean(axis=1) / Te_h[0, m35].mean() - 1.0) * 100.0
            im = int(np.argmax(d0))
            row = {
                "family": "gtc_84pct_proxy", "model": "GTC_proxy", "ohmic_mode": om,
                "chi_bg": float(chi_bg), "chi_turb0": float(chi_t0),
                "P_ohm0_MW": P_MW, "tau_Ee_ms": float(tau_Ee),
                "max_dTe0_pct": float(d0[im]), "t_peak_ms": float(t_arr[im]),
                "chord_035_max_pct": float(d35.max()), "chord_035_t_peak_ms": float(t_arr[np.argmax(d35)]),
                "min_dTe0_pct": float(d0.min()),
            }
            rows.append(row)
            print(f"  [GTC-84% bg={chi_bg:.2f} turb={chi_t0:.1f} {om:9s}] Te(0)={row['max_dTe0_pct']:+5.2f}%@{row['t_peak_ms']:5.2f}ms | <Te>_[0,0.35]={row['chord_035_max_pct']:+5.2f}%@{row['chord_035_t_peak_ms']:5.2f}ms")
    return rows


def run_diff_sawtooth_audit(qlk):
    print("\n=== 3. Sawtooth-Clamped & V_loop-Driven 1D Resistive Current Diffusion (QLKNN10D) ===")
    Te0_a, neb_a, _, ne_a, Tbc_a = load_aditya_profiles()
    R_a, a_a, B_a = 0.75, 0.25, 1.2
    N_r = 45; dt_ms = 0.1; t_end_ms = 14.0; Zeff = 2.0
    r = np.linspace(0.0, 0.85 * a_a, N_r); dr = r[1] - r[0]; r_f = 0.5 * (r[:-1] + r[1:])
    rho = r / a_a; rho_f = r_f / a_a
    q = 1.0 + 3.0 * (rho / 0.95) ** 2
    smag = np.gradient(np.log(q), np.maximum(rho, 1e-3)) * np.maximum(rho, 1e-3); smag[0] = 0.0
    Te0 = np.maximum(Te0_a(rho), 10.0); Ti0 = Te0 / 3.0; ne0 = neb_a(rho)
    mu0 = 4.0e-7 * np.pi
    calc_sigma = lambda T: (np.maximum(T, 5.0) ** 1.5) / (5.2e-5 * Zeff * 15.0)
    sig0 = calc_sigma(Te0)

    def flux_div(np_, cf, Tp):
        nf = 0.5 * (np_[:-1] + np_[1:])
        qf = -nf * cf * (Tp[1:] - Tp[:-1]) / dr
        d = np.zeros_like(Tp)
        d[0] = (r_f[0] * qf[0]) / (0.125 * dr * dr)
        d[1:-1] = (r_f[1:] * qf[1:] - r_f[:-1] * qf[:-1]) / (r[1:-1] * dr)
        return d

    rows = []
    traces = {}
    specs = [
        ("constIp_saw0",     0.0, "constIp", 0.0),
        ("constIp_saw2",     2.0, "constIp", 0.0),
        ("constIp_saw5",     5.0, "constIp", 0.0),
        ("constIp_saw10",   10.0, "constIp", 0.0),
        ("vloop+80pct_saw0", 0.0, "vloop",   0.8),
        ("vloop+80pct_saw5", 5.0, "vloop",   0.8),
    ]
    for lbl, chi_saw_amp, bc_mode, vp in specs:
        tr0 = sc.compute_qlk_transport(r, a_a, R_a, B_a, ne0, Te0, Ti0, q, smag, Zeff=Zeff, A_i=1.0, qlk=qlk)
        chi_saw = chi_saw_amp * np.exp(-0.5 * (rho_f / 0.30) ** 4)
        chi_e_bg = 0.5 + tr0["chi_e_neo"] + chi_saw
        chi_i_bg = 0.5 + tr0["chi_i_neo"] + chi_saw
        chi_e0 = tr0["chi_e_turb"] + chi_e_bg; chi_i0 = tr0["chi_i_turb"] + chi_i_bg
        _, nu_ei0 = qm.calc_nu_star(ne0, Te0, q, R_a, np.maximum(r, 1e-3), Zeff=Zeff)
        nu_eq0 = 1.5 * ne0 * (2.0 * qm.M_E / (1.0 * qm.M_PROTON)) * nu_ei0
        S_e0 = flux_div(ne0, chi_e0, Te0) + nu_eq0 * (Te0 - Ti0)
        S_i0 = flux_div(ne0, chi_i0, Ti0) - nu_eq0 * (Te0 - Ti0)
        S_e_pos = np.maximum(S_e0, 0.0); S_e_res = S_e0 - S_e_pos
        E_rel = np.ones(N_r); j_rel = sig0 * E_rel
        dt = dt_ms * 1e-3; n_steps = int(round(t_end_ms / dt_ms)); t_arr = np.arange(n_steps + 1) * dt_ms
        Te = Te0.copy(); Ti = Ti0.copy(); ne_prev = ne0.copy()
        chi_e_cur = chi_e0.copy(); chi_i_cur = chi_i0.copy()
        Te_h = np.zeros((n_steps + 1, N_r)); Te_h[0] = Te0

        def solve_E_diff(j_prev, sig_new, t_ms):
            lo = np.zeros(N_r - 1); dg = np.zeros(N_r); up = np.zeros(N_r - 1); rh = np.zeros(N_r)
            cap = mu0 * sig_new / dt
            c0 = r_f[0] / (0.125 * dr * dr * dr)
            dg[0] = cap[0] + c0; up[0] = -c0; rh[0] = mu0 * j_prev[0] / dt
            ri = r[1:-1]; cl = r_f[:-1] / (ri * dr * dr); cr = r_f[1:] / (ri * dr * dr)
            lo[:-1] = -cl; up[1:] = -cr; dg[1:-1] = cap[1:-1] + cl + cr; rh[1:-1] = mu0 * j_prev[1:-1] / dt
            if bc_mode == "constIp":
                V_end = 0.5 * (r[-1] ** 2 - r_f[-1] ** 2); cend = r_f[-1] / (V_end * dr)
                lo[-1] = -cend; dg[-1] = cap[-1] + cend; rh[-1] = mu0 * j_prev[-1] / dt
            else:
                E_bc = 1.0 + vp * (1.0 - np.exp(-t_ms / 0.5)) * np.exp(-t_ms / 2.5)
                lo[-1] = 0.0; dg[-1] = 1.0; rh[-1] = E_bc
            return sc.tridiag_solve(lo, dg, up, rh)

        for k in range(1, n_steps + 1):
            t_ms = t_arr[k]
            ne_new = ne_a(rho, t_ms); Tbc_e = float(Tbc_a(t_ms)); Tbc_i = float(Ti0[-1] * (Tbc_e / Te0[-1]))
            Te_old = Te.copy(); Ti_old = Ti.copy(); Te_g = Te_old.copy(); Ti_g = Ti_old.copy()
            ce_p = chi_e_cur.copy(); ci_p = chi_i_cur.copy(); j_old = j_rel.copy()
            dndt = (ne_new - ne_prev) / dt; diag_dn = -dndt
            int_r = np.zeros(N_r - 1); int_r[0] = -0.125 * dr * dr * dndt[0]
            int_r[1:] = int_r[0] - np.cumsum(r[1:-1] * dr * dndt[1:-1])
            Gn = np.interp(r, r_f, int_r / r_f)
            adv_e = np.zeros(N_r); adv_e[1:-1] = -2.5 * Gn[1:-1] * np.gradient(Te_old, dr)[1:-1]
            adv_i = np.zeros(N_r); adv_i[1:-1] = -2.5 * Gn[1:-1] * np.gradient(Ti_old, dr)[1:-1]
            for _ in range(15):
                tr = sc.compute_qlk_transport(r, a_a, R_a, B_a, ne_new, Te_g, Ti_g, q, smag, Zeff=Zeff, A_i=1.0, qlk=qlk)
                chi_e_cur = 0.25 * (tr["chi_e_turb"] + chi_e_bg) + 0.75 * ce_p
                chi_i_cur = 0.25 * (tr["chi_i_turb"] + chi_i_bg) + 0.75 * ci_p
                _, nu_ei = qm.calc_nu_star(ne_new, Te_g, q, R_a, np.maximum(r, 1e-3), Zeff=Zeff)
                nu_eq = 1.5 * ne_new * (2.0 * qm.M_E / (1.0 * qm.M_PROTON)) * nu_ei
                sig_g = calc_sigma(Te_g)
                E_new = solve_E_diff(j_old, sig_g, t_ms)
                P_fac = np.clip((sig_g / sig0) * (E_new ** 2), 0.1, 10.0)
                S_e = S_e_pos * P_fac + S_e_res
                def step1(To, cf, S_, Toth, Tbc, adv):
                    nf = 0.5 * (ne_new[:-1] + ne_new[1:]); cf_ = nf * cf / dr
                    lo = np.zeros(N_r - 1); dg = np.zeros(N_r); up = np.zeros(N_r - 1); rh = np.zeros(N_r)
                    cap = 1.5 * ne_new / dt; c0 = r_f[0] * cf_[0] / (0.125 * dr * dr)
                    dg[0] = cap[0] + c0 + nu_eq[0] + diag_dn[0]; up[0] = -c0
                    rh[0] = cap[0] * To[0] + S_[0] + nu_eq[0] * Toth[0] + adv[0]
                    ri = r[1:-1]; cl = r_f[:-1] * cf_[:-1] / (ri * dr); cr = r_f[1:] * cf_[1:] / (ri * dr)
                    lo[:-1] = -cl; up[1:] = -cr; dg[1:-1] = cap[1:-1] + cl + cr + nu_eq[1:-1] + diag_dn[1:-1]
                    rh[1:-1] = cap[1:-1] * To[1:-1] + S_[1:-1] + nu_eq[1:-1] * Toth[1:-1] + adv[1:-1]
                    dg[-1] = 1.0; rh[-1] = Tbc
                    return np.clip(sc.tridiag_solve(lo, dg, up, rh), 5.0, 2e4)
                Te_n = step1(Te_old, chi_e_cur, S_e, Ti_g, Tbc_e, adv_e)
                Ti_n = step1(Ti_old, chi_i_cur, S_i0, Te_n, Tbc_i, adv_i)
                res = float(np.max(np.abs(Te_n - Te_g) / np.maximum(Te_g, 50.0)))
                Te_g = Te_n; Ti_g = Ti_n; ce_p = chi_e_cur; ci_p = chi_i_cur
                if res < 1e-4:
                    break
            Te = Te_g; Ti = Ti_g; ne_prev = ne_new; E_rel = E_new; j_rel = calc_sigma(Te) * E_rel
            Te_h[k] = Te
        d0 = (Te_h[:, 0] / Te_h[0, 0] - 1.0) * 100.0
        im = int(np.argmax(d0))
        row = {
            "case": lbl, "chi_saw_amp": float(chi_saw_amp), "bc_mode": bc_mode, "vloop_pulse_frac": float(vp),
            "max_dTe0_pct": float(d0[im]), "t_peak_ms": float(t_arr[im]),
            "dTe0_4ms_pct": float(d0[40]), "dTe0_8ms_pct": float(d0[80]), "dTe0_14ms_pct": float(d0[-1]),
        }
        rows.append(row)
        if lbl in ("constIp_saw0", "constIp_saw5", "vloop+80pct_saw5"):
            traces[lbl] = (t_arr.copy(), d0.copy())
        print(f"  [{lbl:18s}] max={row['max_dTe0_pct']:+6.2f}%@{row['t_peak_ms']:5.2f}ms | 4ms={row['dTe0_4ms_pct']:+5.2f}%, 8ms={row['dTe0_8ms_pct']:+5.2f}%")
    return rows, traces


def make_fig6(chibg_rows, chibg_traces, saw_traces):
    df = pd.DataFrame(chibg_rows)
    fig, axs = plt.subplots(1, 2, figsize=(12.6, 4.5))

    # Panel (a): Amplitude-vs-timing trade-off across chi_bg (0.50 -> 0.05 m^2/s)
    axs[0].axvspan(3.0, 4.0, color="gray", alpha=0.18, label="Measured peak window (3–4 ms)")
    axs[0].axhspan(10.0, 13.0, color="C3", alpha=0.14, label="Measured Fig. 1(b) $\\langle T_e\\rangle$ (+10–13%)")
    axs[0].add_patch(plt.Rectangle((3.0, 10.0), 1.0, 3.0, facecolor="C3", alpha=0.22, edgecolor="C3", lw=1.4, zorder=3))
    for mdl, mk, col in [("QLKNN10D", "o", "C0"), ("FluidITGTEM", "^", "C1")]:
        sf = df[(df.model == mdl) & (df.ohmic_mode == "fixed")].sort_values("chi_bg", ascending=False)
        sj = df[(df.model == mdl) & (df.ohmic_mode == "frozen_j0")].sort_values("chi_bg", ascending=False)
        axs[0].plot(sf.t_peak_ms, sf.max_dTe0_pct, f"{col}-{mk}", ms=6.2, lw=1.9,
                    label=f"{mdl} fixed-$P$ ($\\chi_{{\\rm bg}}=0.50\\to 0.05$)")
        axs[0].plot(sj.t_peak_ms, sj.max_dTe0_pct, f"{col}--{mk}", ms=6.2, mfc="white", mew=1.5, lw=1.7,
                    label=f"{mdl} frozen-$j_0$ ($\\chi_{{\\rm bg}}=0.50\\to 0.05$)")
    q_fx = df[(df.model == "QLKNN10D") & (df.ohmic_mode == "fixed")]
    for bg, dx, dy in [(0.50, -0.72, 0.55), (0.30, -0.85, 0.45), (0.15, -0.85, 0.45), (0.05, -0.95, 0.45)]:
        rr = q_fx[q_fx.chi_bg == bg].iloc[0]
        axs[0].annotate(f"$\\chi_{{\\rm bg}}={bg:.2f}$", (rr.t_peak_ms, rr.max_dTe0_pct),
                        xytext=(rr.t_peak_ms + dx, rr.max_dTe0_pct + dy), fontsize=6.6, color="C0")
    q_fj = df[(df.model == "QLKNN10D") & (df.ohmic_mode == "frozen_j0")]
    rr05 = q_fj[q_fj.chi_bg == 0.05].iloc[0]
    axs[0].annotate("frozen-$j_0$ cap\n($\\leq 3.4\\%$)", (rr05.t_peak_ms, rr05.max_dTe0_pct),
                    xytext=(rr05.t_peak_ms + 0.55, rr05.max_dTe0_pct - 1.35),
                    arrowprops=dict(arrowstyle="->", color="C0", lw=0.8), fontsize=6.6, color="C0")
    axs[0].text(3.05, 11.1, "Exp.\ntarget", fontsize=6.6, color="C3", fontweight="bold")
    axs[0].set_xlim(2.0, 10.3); axs[0].set_ylim(0.5, 14.0)
    axs[0].set_xlabel("Core $T_e(0)$ peak time $t_{\\rm peak}$ (ms)")
    axs[0].set_ylabel("Peak $\\Delta T_e(0)/T_{e0}$ (%)")
    axs[0].set_title("(a) ADITYA-U #36136: $\\chi_{\\rm bg}$ amplitude-vs-timing trade-off")
    axs[0].legend(fontsize=6.1, loc="upper right")

    # Panel (b): Time evolution across fixed-P, frozen-j0 & 1D current diffusion (sawtooth-clamped)
    axs[1].axvspan(3.0, 4.0, color="gray", alpha=0.18)
    axs[1].add_patch(plt.Rectangle((3.0, 10.0), 1.0, 3.0, facecolor="C3", alpha=0.22, edgecolor="C3", lw=1.4, label="Exp. peak target (3–4 ms, +10–13%)"))
    axs[1].axhline(0.0, color="gray", lw=0.6)
    plot_specs = [
        (chibg_traces["QLK_fixed_bg0.50"],   "C0-",  2.0, "QLKNN fixed-$P$ ($\\chi_{\\rm bg}=0.50$, +2.88% @ 3.8 ms)"),
        (chibg_traces["QLK_fixed_bg0.05"],   "C0--", 1.8, "QLKNN fixed-$P$ ($\\chi_{\\rm bg}=0.05$, +8.37% @ 9.2 ms)"),
        (chibg_traces["QLK_frozen_j0_bg0.50"], "C1-", 2.0, "QLKNN frozen-$j_0$ ($\\chi_{\\rm bg}=0.50$, +2.31% @ 4.9 ms)"),
        (chibg_traces["QLK_frozen_j0_bg0.05"], "C1--", 1.8, "QLKNN frozen-$j_0$ ($\\chi_{\\rm bg}=0.05$, +3.07% @ 7.2 ms)"),
        (saw_traces["constIp_saw0"],         "C2-",  1.8, "1D current diff. const-$I_p$ ($\\chi_{\\rm saw}=0$, no peak)"),
        (saw_traces["constIp_saw5"],         "C2--", 1.8, "1D current diff. const-$I_p$ ($\\chi_{\\rm saw}=5$, no peak)"),
        (saw_traces["vloop+80pct_saw5"],     "C4:",  1.9, "1D current diff. $+80\\%$ $V_{\\rm loop}$ ($\\chi_{\\rm saw}=5$)"),
    ]
    for (t_ms, d0), fmt, lw, lbl in plot_specs:
        axs[1].plot(t_ms, d0, fmt, lw=lw, label=lbl)
    axs[1].set_xlim(0.0, 14.0); axs[1].set_ylim(-9.5, 29.5)
    axs[1].set_xlabel("Time after gas puff (ms)")
    axs[1].set_ylabel("Core $\\Delta T_e(0)/T_{e0}$ (%)")
    axs[1].set_title("(b) ADITYA-U #36136: core $T_e(0)$ across Ohmic & $\\chi_{\\rm bg}$ models")
    axs[1].legend(fontsize=5.9, loc="upper left")

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig6_aditya_chibg_tradeoff.png"), dpi=160, bbox_inches="tight")
    plt.close()


def run_param_sensitivity(qlk, fluid_cal, chibg_rows, W_e_J):
    print("\n=== 4. ADITYA-U #36136 Unmeasured Background Parameter Sensitivity (B_T, Z_eff, Ti/Te, q95) ===")
    Te0_a, neb_a, _, ne_a, Tbc_a = load_aditya_profiles()
    R_a, a_a, Ip_a = 0.75, 0.25, 1.5e5
    r = np.linspace(0.0, 0.85 * a_a, 45); rho = r / a_a
    m35 = rho <= 0.35

    rows = []
    # Reuse baseline (chi_bg=0.50) from chibg_rows for exact consistency
    for r0 in chibg_rows:
        if abs(r0["chi_bg"] - 0.50) < 1e-9:
            rows.append({
                "case": "baseline_B1.2_Z2.0_Ti0.33_q4.0",
                "model": r0["model"], "ohmic_mode": r0["ohmic_mode"],
                "B_T": 1.2, "Z_eff": 2.0, "Ti_Te": 1.0 / 3.0, "q95": 4.0,
                "P_ohm0_MW": r0["P_ohm0_MW"], "tau_Ee_ms": r0["tau_Ee_ms"],
                "max_dTe0_pct": r0["max_dTe0_pct"], "t_peak_ms": r0["t_peak_ms"],
                "chord_035_max_pct": r0["chord_035_max_pct"],
                "chord_035_t_peak_ms": r0["chord_035_t_peak_ms"],
            })

    param_cases = [
        ("B_T_1.5T",   1.5, 2.0, 1.0 / 3.0, 4.0),
        ("Zeff_1.2",   1.2, 1.2, 1.0 / 3.0, 4.0),
        ("Zeff_3.0",   1.2, 3.0, 1.0 / 3.0, 4.0),
        ("TiTe_0.20",  1.2, 2.0, 0.20,      4.0),
        ("TiTe_0.50",  1.2, 2.0, 0.50,      4.0),
        ("q95_3.2",    1.2, 2.0, 1.0 / 3.0, 3.2),
        ("q95_5.2",    1.2, 2.0, 1.0 / 3.0, 5.2),
    ]
    for cname, B_a, Zeff, ti_te, q95 in param_cases:
        line = []
        for mtag, uf, fl in [("QLKNN10D", False, None), ("FluidITGTEM", True, fluid_cal)]:
            s_fx = sc.simulate_1d_transport(
                a_a, R_a, B_a, Ip_a, 0.85, Te0_a, ne_a, Ti_Te_0=ti_te,
                q0=1.0, q95=q95, Zeff=Zeff, A_i=1.0, t_end_ms=14.0, dt_ms=0.1, N_r=45,
                Te_bc_fn=Tbc_a, chi_bg_const=0.50, qlk=qlk, fluid=fl, use_fluid=uf,
                ohmic_mode="fixed", dndt_mode="enthalpy", n_picard=15, relax=0.25,
            )
            s_fj = sup.sim_frozen_j(
                a_a, R_a, B_a, 0.85, Te0_a, ne_a, lambda x, r_ti=ti_te: Te0_a(x) * r_ti,
                1.0, q95, Zeff, 1.0, 14.0, 0.1, 45, Tbc_a, 0.50,
                qlk=qlk, fluid=fl, use_fluid=uf, dndt_mode="enthalpy", n_picard=15, relax=0.25,
            )
            tau_Ee = (W_e_J / max(s_fx["P_ohm0_MW"] * 1e6, 1.0)) * 1e3
            for om_lbl, s_obj in [("fixed", s_fx), ("frozen_j0", s_fj)]:
                T = s_obj["Te"]; t_ms = s_obj["t_ms"]
                d0 = (T[:, 0] / T[0, 0] - 1.0) * 100.0
                d35 = (T[:, m35].mean(axis=1) / T[0, m35].mean() - 1.0) * 100.0
                im = int(np.argmax(d0))
                rows.append({
                    "case": cname, "model": mtag, "ohmic_mode": om_lbl,
                    "B_T": float(B_a), "Z_eff": float(Zeff), "Ti_Te": float(ti_te), "q95": float(q95),
                    "P_ohm0_MW": float(s_fx["P_ohm0_MW"]), "tau_Ee_ms": float(tau_Ee),
                    "max_dTe0_pct": float(d0[im]), "t_peak_ms": float(t_ms[im]),
                    "chord_035_max_pct": float(d35.max()),
                    "chord_035_t_peak_ms": float(t_ms[np.argmax(d35)]),
                })
                line.append(f"{mtag[:3]}_{om_lbl[:2]}={d0[im]:+5.2f}%@{t_ms[im]:4.2f}ms")
        print(f"  [{cname:12s}] " + " | ".join(line), flush=True)
    return rows


def main():
    t0 = time.time()
    qlk = qm.QLKNN10D()
    with open(os.path.join(OUT, "summary.json")) as f:
        summ = json.load(f)
    fluid_cal = qm.FluidITGTEM(C_QL=summ["exp2_east_smbi"]["fluid_C_QL_calibrated"])

    chibg_rows, chibg_traces, energy_meta = run_chibg_scan(qlk, fluid_cal)
    gtc_rows = run_gtc_proxy()
    saw_rows, saw_traces = run_diff_sawtooth_audit(qlk)
    param_rows = run_param_sensitivity(qlk, fluid_cal, chibg_rows, energy_meta["W_e_J"])

    pd.DataFrame(chibg_rows + gtc_rows).to_csv(os.path.join(OUT, "aditya_chibg_and_gtc_audit.csv"), index=False)
    pd.DataFrame(saw_rows).to_csv(os.path.join(OUT, "aditya_diff_sawtooth_audit.csv"), index=False)
    pd.DataFrame(param_rows).to_csv(os.path.join(OUT, "aditya_param_sensitivity.csv"), index=False)
    make_fig6(chibg_rows, chibg_traces, saw_traces)

    with open(os.path.join(OUT, "aditya_chibg_audit.json"), "w") as f:
        json.dump({
            "runtime_s": float(time.time() - t0),
            "stored_energy": energy_meta,
            "chibg_scan": chibg_rows,
            "gtc_84pct_proxy": gtc_rows,
            "diff_sawtooth_audit": saw_rows,
            "param_sensitivity": param_rows,
        }, f, indent=2)
    print(f"\nDONE aditya_chibg_audit + param_sensitivity + fig6 in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()

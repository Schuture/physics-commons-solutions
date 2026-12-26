#!/usr/bin/env python3
"""Targeted follow-up diagnostics & publication figures for PC-014239 (fast, ~30 s on 1 core).

Covers:
  1. C-Mod Ohmic LBO benchmark with verified active TEM at low ne (0.5e20) -> suppressed at high ne (2.5e20).
  2. Physically correct frozen-j0 Spitzer Ohmic scaling (P_ohm = eta j0^2 ~ Te^-3/2 for t << tau_R),
     plus exact Spitzer resistive diffusion times tau_R for EAST, HL-2A, ADITYA-U.
  3. ADITYA-U #36136 radial split snapshot ([0.30, 0.52] suppressed vs [0.55, 0.78] enhanced/outward shift)
     for both QLKNN10D (nu* clamped) and FluidITGTEM (full nu*).
  4. EAST #75609 vs #75592 with collisional Q_ei-coupled Ati/Ate ramp across LOC->SOC density scan.
  5. Quantitative EAST Fig. 5 DBS comparison: local gam_leq_gb vs Fisher-KPP I_spread across radii.
  6. Tighter Picard convergence check (n_picard=25) on EAST #75609.
  7. Generates figures/fig1_east_smbi.png, fig2_fluctuations_spreading.png, fig3_multidevice.png, fig4_convergence_lhs.png.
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
from scipy.optimize import curve_fit

import qlknn_model as qm
import simulate_cold_pulse as sc

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "results")
FIGS = os.path.join(ROOT, "figures")
os.makedirs(FIGS, exist_ok=True)


def calc_tau_R_ms(a_m, Te_avg_eV, Zeff=1.8):
    """Spitzer resistive skin time tau_R = mu0 * a^2 / eta_par [ms]."""
    mu0 = 4.0e-7 * np.pi
    lnL = 15.0
    # Spitzer parallel resistivity eta = 1.03e-4 * Zeff * lnL / Te_eV^1.5 [Ohm m] (NRL Formulary)
    # Wait: classic 0.51 * 1.03e-4 = 5.2e-5 * Zeff * lnL / Te_eV^1.5
    eta = 5.2e-5 * Zeff * lnL / (Te_avg_eV ** 1.5)
    return (mu0 * (a_m ** 2) / eta) * 1e3


def sim_frozen_j(a_m, R_m, B0_T, r_bc_frac, Te0_fn, ne_fn, Ti0_fn, q0, q95, Zeff, A_i,
                 t_end_ms, dt_ms, N_r, Te_bc_fn, chi_bg, qlk, fluid=None, use_fluid=False,
                 dndt_mode="enthalpy", n_picard=8, relax=0.35):
    """Same exact FV Backward-Euler solver, with frozen-j0 Spitzer feedback P_ohm ~ (Te/Te0)^(-3/2)."""
    r_bc = r_bc_frac * a_m
    r = np.linspace(0.0, r_bc, N_r)
    dr = r[1] - r[0]
    r_f = 0.5 * (r[:-1] + r[1:])
    rho = r / a_m; rho_f = r_f / a_m
    q = q0 + (q95 - q0) * (rho / 0.95) ** 2
    smag = np.gradient(np.log(q), np.maximum(rho, 1e-3)) * np.maximum(rho, 1e-3); smag[0] = 0.0
    Te0 = np.maximum(Te0_fn(rho), 10.0)
    Ti0 = np.maximum(Ti0_fn(rho), 10.0)
    ne0 = np.maximum(ne_fn(rho, 0.0), 1e16)
    tr0 = sc.compute_qlk_transport(r, a_m, R_m, B0_T, ne0, Te0, Ti0, q, smag, Zeff=Zeff, A_i=A_i,
                                   qlk=qlk, fluid=fluid, use_fluid=use_fluid)
    chi_e_bg = chi_bg + tr0["chi_e_neo"]
    chi_i_bg = chi_bg + tr0["chi_i_neo"]

    def flux_div(np_, cf, Tp):
        nf = 0.5 * (np_[:-1] + np_[1:])
        qf = -nf * cf * (Tp[1:] - Tp[:-1]) / dr
        d = np.zeros_like(Tp)
        d[0] = (r_f[0] * qf[0]) / (0.125 * dr * dr)
        d[1:-1] = (r_f[1:] * qf[1:] - r_f[:-1] * qf[:-1]) / (r[1:-1] * dr)
        return d

    chi_e0 = tr0["chi_e_turb"] + chi_e_bg
    chi_i0 = tr0["chi_i_turb"] + chi_i_bg
    _, nu_ei0 = qm.calc_nu_star(ne0, Te0, q, R_m, np.maximum(r, 1e-3), Zeff=Zeff)
    nu_eq0 = 1.5 * ne0 * (2.0 * qm.M_E / (A_i * qm.M_PROTON)) * nu_ei0
    S_e0 = flux_div(ne0, chi_e0, Te0) + nu_eq0 * (Te0 - Ti0)
    S_i0 = flux_div(ne0, chi_i0, Ti0) - nu_eq0 * (Te0 - Ti0)
    S_e_pos = np.maximum(S_e0, 0.0)
    S_e_res = S_e0 - S_e_pos
    dt = dt_ms * 1e-3
    n_steps = int(round(t_end_ms / dt_ms))
    t_arr = np.arange(n_steps + 1) * dt_ms
    Te = Te0.copy(); Ti = Ti0.copy(); ne_prev = ne0.copy()
    chi_e_cur = chi_e0.copy(); chi_i_cur = chi_i0.copy()
    Te_h = np.zeros((n_steps + 1, N_r)); Te_h[0] = Te0
    gam_h = np.zeros((n_steps + 1, N_r - 1)); gam_h[0] = tr0["gam"]
    tem_h = np.zeros((n_steps + 1, N_r - 1)); tem_h[0] = tr0["tem_frac"]

    for k in range(1, n_steps + 1):
        t_ms = t_arr[k]
        ne_new = np.maximum(ne_fn(rho, t_ms), 1e16)
        Tbc_e = float(Te_bc_fn(t_ms))
        Tbc_i = float(Ti0[-1] * (Tbc_e / Te0[-1]))
        Te_old = Te.copy(); Ti_old = Ti.copy()
        Te_g = Te_old.copy(); Ti_g = Ti_old.copy()
        ce_p = chi_e_cur.copy(); ci_p = chi_i_cur.copy()
        dndt = (ne_new - ne_prev) / dt
        if dndt_mode == "enthalpy":
            diag_dn = -dndt
            int_r = np.zeros(N_r - 1); int_r[0] = -0.125 * dr * dr * dndt[0]
            if N_r > 2:
                int_r[1:] = int_r[0] - np.cumsum(r[1:-1] * dr * dndt[1:-1])
            Gn = np.interp(r, r_f, int_r / r_f)
            adv_e = np.zeros(N_r); adv_e[1:-1] = -2.5 * Gn[1:-1] * np.gradient(Te_old, dr)[1:-1]
            adv_i = np.zeros(N_r); adv_i[1:-1] = -2.5 * Gn[1:-1] * np.gradient(Ti_old, dr)[1:-1]
        else:
            diag_dn = np.zeros(N_r); adv_e = np.zeros(N_r); adv_i = np.zeros(N_r)
        for _ in range(n_picard):
            tr = sc.compute_qlk_transport(r, a_m, R_m, B0_T, ne_new, Te_g, Ti_g, q, smag, Zeff=Zeff, A_i=A_i,
                                          qlk=qlk, fluid=fluid, use_fluid=use_fluid)
            chi_e_cur = relax * (tr["chi_e_turb"] + chi_e_bg) + (1.0 - relax) * ce_p
            chi_i_cur = relax * (tr["chi_i_turb"] + chi_i_bg) + (1.0 - relax) * ci_p
            _, nu_ei = qm.calc_nu_star(ne_new, Te_g, q, R_m, np.maximum(r, 1e-3), Zeff=Zeff)
            nu_eq = 1.5 * ne_new * (2.0 * qm.M_E / (A_i * qm.M_PROTON)) * nu_ei
            # Frozen current density j0(r): P_ohm = eta * j0^2 ~ (Te / Te0)^(-3/2) [stabilizing!]
            S_e = S_e_pos * np.clip((Te_g / Te0) ** -1.5, 0.2, 5.0) + S_e_res
            def step_one(T_o, cf, S_, To, Tbc, adv):
                nf = 0.5 * (ne_new[:-1] + ne_new[1:])
                cf_ = nf * cf / dr
                lo = np.zeros(N_r - 1); dg = np.zeros(N_r); up = np.zeros(N_r - 1); rh = np.zeros(N_r)
                cap = 1.5 * ne_new / dt
                c0 = r_f[0] * cf_[0] / (0.125 * dr * dr)
                dg[0] = cap[0] + c0 + nu_eq[0] + diag_dn[0]; up[0] = -c0
                rh[0] = cap[0] * T_o[0] + S_[0] + nu_eq[0] * To[0] + adv[0]
                ri = r[1:-1]; cl = r_f[:-1] * cf_[:-1] / (ri * dr); cr = r_f[1:] * cf_[1:] / (ri * dr)
                lo[:-1] = -cl; up[1:] = -cr
                dg[1:-1] = cap[1:-1] + cl + cr + nu_eq[1:-1] + diag_dn[1:-1]
                rh[1:-1] = cap[1:-1] * T_o[1:-1] + S_[1:-1] + nu_eq[1:-1] * To[1:-1] + adv[1:-1]
                dg[-1] = 1.0; rh[-1] = Tbc
                return np.clip(sc.tridiag_solve(lo, dg, up, rh), 5.0, 2e4)
            Tn_e = step_one(Te_old, chi_e_cur, S_e, Ti_g, Tbc_e, adv_e)
            Tn_i = step_one(Ti_old, chi_i_cur, S_i0, Tn_e, Tbc_i, adv_i)
            res = float(np.max(np.abs(Tn_e - Te_g) / np.maximum(Te_g, 50.0)))
            Te_g = Tn_e; Ti_g = Tn_i; ce_p = chi_e_cur; ci_p = chi_i_cur
            if res < 1e-4:
                break
        Te = Te_g; Ti = Ti_g; ne_prev = ne_new
        Te_h[k] = Te; gam_h[k] = tr["gam"]; tem_h[k] = tr["tem_frac"]
    return {"t_ms": t_arr, "rho": rho, "rho_f": rho_f, "Te": Te_h, "gam": gam_h, "tem": tem_h}


def main():
    t0 = time.time()
    qlk = qm.QLKNN10D()
    with open(os.path.join(OUT, "summary.json")) as f:
        summ = json.load(f)
    fluid_cal = qm.FluidITGTEM(C_QL=summ["exp2_east_smbi"]["fluid_C_QL_calibrated"])
    supp = {}

    # 1. Resistive skin times
    tau_R = {
        "EAST_75609": calc_tau_R_ms(0.45, 700.0, Zeff=1.8),
        "HL2A_37075": calc_tau_R_ms(0.40, 450.0, Zeff=2.0),
        "ADITYA_36136": calc_tau_R_ms(0.25, 160.0, Zeff=2.0),
    }
    print("=== 1. Spitzer resistive skin times tau_R [ms] ===")
    for k, v in tau_R.items():
        print(f"  {k}: {v:.1f} ms")
    supp["tau_R_ms"] = tau_R

    # 2. C-Mod Ohmic LBO benchmark with genuinely active TEM at low ne (verified profile!)
    print("\n=== 2. C-Mod LBO Benchmark (active TEM at low ne, suppressed at high ne) ===")
    R_c, a_c, B_c = 0.67, 0.22, 5.4
    Te0_c = lambda rho: 2300.0 * np.maximum(1.0 - 0.85 * rho ** 2, 1e-4) ** 1.6 + 80.0
    Ti0_c = lambda rho: 0.60 * 2300.0 * np.maximum(1.0 - 0.85 * rho ** 2, 1e-4) ** 0.70 + 80.0
    def make_ne_c(ne0):
        def ne_fn(rho, t_ms):
            # Exponentially peaked core-to-mid-radius profile: R/Ln ~ 4.5-5.0 at rho=0.45-0.55
            base = ne0 * np.exp(-1.55 * rho ** 2)
            if t_ms <= 0:
                return base
            r_front = 0.60 - 0.04 * t_ms
            amp = 0.16 * ne0 * (1.0 - np.exp(-t_ms / 1.0)) * np.exp(-t_ms / 20.0)
            return base + amp * np.exp(-0.5 * ((rho - max(r_front, 0.05)) / 0.15) ** 2)
        return ne_fn
    Tbc_c = lambda t: float(Te0_c(0.62)) * (1.0 - 0.22 * (1.0 - np.exp(-max(t, 0) / 1.0)) * np.exp(-max(t, 0) / 14.0))
    lbo_res = {}
    for lbl, ne0 in [("low_0.4e20", 0.4e20), ("low_0.7e20", 0.7e20), ("mid_1.2e20", 1.2e20), ("high_2.4e20", 2.4e20)]:
        sim = sc.simulate_1d_transport(
            a_c, R_c, B_c, 0.8e6, 0.62, Te0_c, make_ne_c(ne0), Ti0_fn=Ti0_c,
            q0=1.0, q95=4.0, Zeff=1.5, A_i=2.0, t_end_ms=35.0, dt_ms=0.25, N_r=45,
            Te_bc_fn=Tbc_c, chi_bg_const=0.25, qlk=qlk, ohmic_mode="fixed", dndt_mode="enthalpy",
        )
        sm = sc.summarize_sim(sim, obs_rho=0.05, t_win=35.0)
        # Also report max TEM fraction across domain at t=0
        tem_max0 = float(sim["tem_frac"][0].max())
        i_m = int(np.argmax(sim["tem_frac"][0])) if tem_max0 > 0 else len(sim["rho_f"]) // 2
        tem_after = float(sim["tem_frac"][int(round(8.0 / 0.25)), i_m])
        sm["tem_max_t0"] = tem_max0; sm["tem_rho_max"] = float(sim["rho_f"][i_m]); sm["tem_at_8ms"] = tem_after
        lbo_res[lbl] = sm
        print(f"  [{lbl:12s}] dTe0={sm['max_dTe0_pct']:+5.2f}%@{sm['t_peak_ms']:4.1f}ms, min={sm['min_dTe_pct']:+5.2f}%, "
              f"TEM_max={tem_max0:.2f}@{sim['rho_f'][i_m]:.2f}->{tem_after:.2f}, P={sm['P_ohm0_MW']:.2f}MW")
    supp["cmod_lbo_active_tem"] = lbo_res

    # 3. Frozen-j0 Spitzer feedback across all 3 devices (physically valid for t << tau_R!)
    print("\n=== 3. Frozen-j0 Spitzer Ohmic feedback (P_ohm ~ Te^-3/2, t << tau_R) ===")
    Te0_e, make_Ti0_e, ne_fac_e, _, _, Tbc59_e, ne0_e, _, _ = sc.make_smooth_east_profiles()
    fj_res = {}
    s_efj = sim_frozen_j(0.45, 1.87, 2.24, 0.59, Te0_e, ne_fac_e(1.0, True), make_Ti0_e(0.50, 0.45),
                         1.0, 5.55, 1.8, 2.0, 65.0, 0.25, 45, Tbc59_e, 0.35, qlk)
    dTe_efj = (s_efj["Te"][:, 6] / s_efj["Te"][0, 6] - 1.0) * 100.0
    fj_res["EAST_75609"] = {"max_dTe_pct": float(dTe_efj.max()), "t_peak_ms": float(s_efj["t_ms"][np.argmax(dTe_efj)]),
                            "min_dTe_pct": float(dTe_efj.min())}
    print(f"  EAST #75609 frozen-j0: max dTe(0.08)={dTe_efj.max():+.2f}%@{s_efj['t_ms'][np.argmax(dTe_efj)]:.1f}ms, min={dTe_efj.min():+.2f}%")

    dfa = pd.read_csv(os.path.join(DATA, "aditya_fig1_profiles.csv"))
    Te0_a = PchipInterpolator(dfa.rho.values, dfa.Te_before_eV.values, extrapolate=True)
    neb_a = PchipInterpolator(dfa.rho.values, dfa.ne_before_1e19.values * 1e19, extrapolate=True)
    nea_a = PchipInterpolator(dfa.rho.values, dfa.ne_after_1e19.values * 1e19, extrapolate=True)
    def ne_a(rho, t_ms):
        if t_ms <= 0: return neb_a(rho)
        f = (1.0 - np.exp(-t_ms / 0.5)) * np.exp(-max(t_ms - 1.0, 0.0) / 8.0)
        return (1.0 - f) * neb_a(rho) + f * nea_a(rho)
    Tbc_a = lambda t: float(Te0_a(0.85)) * (1.0 - 0.25 * (1.0 - np.exp(-max(t, 0) / 0.5)) * np.exp(-max(t, 0) / 6.0))
    for nm, uf, fl_ in [("ADITYA_QLKNN_frozenj", False, None), ("ADITYA_Fluid_frozenj", True, fluid_cal)]:
        s_a = sim_frozen_j(0.25, 0.75, 1.2, 0.85, Te0_a, ne_a, lambda r: Te0_a(r) / 3.0,
                           1.0, 4.0, 2.0, 1.0, 12.0, 0.1, 45, Tbc_a, 0.5, qlk, fluid=fl_, use_fluid=uf)
        dTe_a = (s_a["Te"][:, 0] / s_a["Te"][0, 0] - 1.0) * 100.0
        fj_res[nm] = {"max_dTe0_pct": float(dTe_a.max()), "max_dTe0_eV": float((s_a["Te"][:, 0] - s_a["Te"][0, 0]).max()),
                      "t_peak_ms": float(s_a["t_ms"][np.argmax(dTe_a)]), "min_dTe0_pct": float(dTe_a.min())}
        print(f"  {nm}: max dTe0={dTe_a.max():+.2f}% ({fj_res[nm]['max_dTe0_eV']:+.1f}eV)@{fj_res[nm]['t_peak_ms']:.2f}ms, min={dTe_a.min():+.2f}%")
    supp["frozen_j0_spitzer"] = fj_res

    # 4. ADITYA-U radial-split snapshot check (comparing GTC: suppressed mid-radius, shifted outward!)
    print("\n=== 4. ADITYA-U #36136 radial-split snapshot (inner [0.30,0.52] vs outer [0.55,0.78]) ===")
    r = np.linspace(0.0, 0.88 * 0.25, 45); rho = r / 0.25
    Te = np.maximum(Te0_a(rho), 10.0); Ti = Te / 3.0
    q = 1.0 + 3.0 * rho ** 2
    smag = np.gradient(np.log(q), np.maximum(rho, 1e-3)) * np.maximum(rho, 1e-3); smag[0] = 0.0
    rf = 0.5 * (rho[:-1] + rho[1:])
    ad_split = {}
    for nm, uf, fl_ in [("QLKNN10D_clamped", False, None), ("FluidITGTEM_full_nustar", True, fluid_cal)]:
        tb = sc.compute_qlk_transport(r, 0.25, 0.75, 1.2, neb_a(rho), Te, Ti, q, smag, Zeff=2.0, A_i=1.0, qlk=qlk, fluid=fl_, use_fluid=uf)
        ta = sc.compute_qlk_transport(r, 0.25, 0.75, 1.2, nea_a(rho), Te, Ti, q, smag, Zeff=2.0, A_i=1.0, qlk=qlk, fluid=fl_, use_fluid=uf)
        m_in = (rf >= 0.30) & (rf <= 0.52)
        m_out = (rf >= 0.55) & (rf <= 0.78)
        in_red = (1.0 - tb["chi_e_turb"][m_in].mean() * 0 - ta["chi_e_turb"][m_in].mean() / max(tb["chi_e_turb"][m_in].mean(), 1e-9)) * 100.0
        out_chg = (ta["chi_e_turb"][m_out].mean() / max(tb["chi_e_turb"][m_out].mean(), 1e-9) - 1.0) * 100.0
        # Also RMS weighted centroid of gam(rho)
        cb = float(np.sum(rf * tb["gam"]) / max(np.sum(tb["gam"]), 1e-9))
        ca = float(np.sum(rf * ta["gam"]) / max(np.sum(ta["gam"]), 1e-9))
        ad_split[nm] = {
            "inner_chi_before": float(tb["chi_e_turb"][m_in].mean()),
            "inner_chi_after": float(ta["chi_e_turb"][m_in].mean()),
            "inner_reduction_pct": float(in_red),
            "outer_chi_before": float(tb["chi_e_turb"][m_out].mean()),
            "outer_chi_after": float(ta["chi_e_turb"][m_out].mean()),
            "outer_change_pct": float(out_chg),
            "gam_centroid_before_rho": cb, "gam_centroid_after_rho": ca,
            "gam_inner_before": float(tb["gam"][m_in].mean()), "gam_inner_after": float(ta["gam"][m_in].mean()),
        }
        print(f"  [{nm:24s}] inner[0.30-0.52]: {ad_split[nm]['inner_chi_before']:.3f}->{ad_split[nm]['inner_chi_after']:.3f} ({in_red:+.1f}%), "
              f"outer[0.55-0.78]: {ad_split[nm]['outer_chi_before']:.3f}->{ad_split[nm]['outer_chi_after']:.3f} ({out_chg:+.1f}%), "
              f"centroid rho: {cb:.3f}->{ca:.3f}")
    supp["aditya_radial_split"] = ad_split

    # 5. EAST density scan WITH Q_ei-coupled LOC->SOC ion heating (ati_fac: 0.40 at 0.6e19 -> 0.85 at 2.2e19)
    print("\n=== 5. EAST LOC->SOC density scan WITH Q_ei-coupled Ati/Ate (realistic Ohmic coupling) ===")
    soc_rows = []
    for ne_t in [0.6e19, 0.8e19, 1.0e19, 1.1e19, 1.3e19, 1.5e19, 1.6e19, 1.9e19, 2.2e19]:
        sc_f = ne_t / ne0_e
        # Linear coupling proxy for stronger electron-ion equipartition Q_ei ~ ne^2:
        ati_eff = float(np.clip(0.40 + 0.30 * (ne_t / 1e19 - 0.6), 0.40, 0.90))
        tite_eff = float(np.clip(0.48 + 0.14 * (ne_t / 1e19 - 0.6), 0.48, 0.78))
        sim = sc.simulate_1d_transport(
            0.45, 1.87, 2.24, 4.5e5, 0.59, Te0_e, ne_fac_e(sc_f, True), Ti0_fn=make_Ti0_e(tite_eff, ati_eff),
            q0=1.0, q95=5.55, Zeff=1.8, t_end_ms=65.0, dt_ms=0.25, N_r=45,
            Te_bc_fn=Tbc59_e, chi_bg_const=0.35, qlk=qlk, ohmic_mode="fixed", dndt_mode="enthalpy",
        )
        sm = sc.summarize_sim(sim, obs_rho=0.08, t_win=65.0)
        soc_rows.append({"ne0_1e19": ne_t / 1e19, "ati_fac": ati_eff, "ti_te_0": tite_eff,
                         "max_dTe_pct": sm["max_dTe_pct"], "t_peak_ms": sm["t_peak_ms"],
                         "min_dTe_pct": sm["min_dTe_pct"], "TEM43_t0": sm["tem_frac_43_t0"]})
        print(f"  ne0={ne_t/1e19:.2f}e19 (ati={ati_eff:.2f}, Ti/Te={tite_eff:.2f}): dTe={sm['max_dTe_pct']:+5.2f}%@{sm['t_peak_ms']:4.1f}ms, min={sm['min_dTe_pct']:+5.2f}%, TEM43={sm['tem_frac_43_t0']:.2f}")
    supp["east_loc_soc_scan"] = soc_rows

    # 6. Tighter Picard convergence check (n_picard=25, relax=0.25) on EAST #75609 bc=0.59
    print("\n=== 6. Tighter Picard convergence check (n_picard=25, relax=0.25) ===")
    sp25 = sc.simulate_1d_transport(
        0.45, 1.87, 2.24, 4.5e5, 0.59, Te0_e, ne_fac_e(1.0, True), Ti0_fn=make_Ti0_e(0.50, 0.45),
        q0=1.0, q95=5.55, Zeff=1.8, t_end_ms=60.0, dt_ms=0.25, N_r=45,
        Te_bc_fn=Tbc59_e, chi_bg_const=0.35, qlk=qlk, ohmic_mode="fixed", dndt_mode="enthalpy",
        n_picard=25, relax=0.25,
    )
    smp25 = sc.summarize_sim(sp25, obs_rho=0.08, t_win=60.0)
    print(f"  N_r=45, dt=0.25, n_picard=25: dTe={smp25['max_dTe_pct']:+6.3f}%@{smp25['t_peak_ms']:5.2f}ms, dTe28={smp25['dTe_28ms_eV']:+6.2f}eV, res={smp25['max_picard_res']:.1e}")
    supp["picard25_check"] = smp25

    # 7. HL-2A #37075 smoothed-profile wiggle check (exact run_hl2a_gaspuff settings!)
    print("\n=== 7. HL-2A #37075 smoothed-profile check (exact run_hl2a_gaspuff settings) ===")
    dfh = pd.read_csv(os.path.join(DATA, "hl2a_fig2b_Te_profiles.csv"))
    def hl_prof(x, T0, a_, b_):
        return T0 * np.maximum(1.0 - np.clip(x, 0.0, 0.99) ** a_, 1e-4) ** b_
    popt_h, _ = curve_fit(hl_prof, dfh.rho.values, dfh.Te_m2ms_keV.values * 1000.0,
                          p0=[1060.0, 2.0, 1.5], bounds=([500.0, 0.8, 0.3], [1600.0, 6.0, 5.0]))
    rmse_h = float(np.sqrt(np.mean((hl_prof(dfh.rho.values, *popt_h) - dfh.Te_m2ms_keV.values * 1000.0) ** 2)))
    Te0_h_sm = lambda rho: hl_prof(rho, *popt_h)
    t_pts_h = np.array([0.0, 3.0, 14.0, 28.0, 45.0])
    T65_pts_h = np.array([
        np.interp(0.65, dfh.rho.values, dfh[col].values * 1000.0)
        for col in ["Te_m2ms_keV", "Te_3ms_keV", "Te_14ms_keV", "Te_28ms_keV", "Te_m2ms_keV"]
    ])
    Tbc_h_raw = lambda t_ms: float(np.interp(t_ms, t_pts_h, T65_pts_h))
    dT65_shift = float(Te0_h_sm(0.65)) - float(T65_pts_h[0])
    Tbc_h_shift = lambda t_ms: float(np.interp(t_ms, t_pts_h, T65_pts_h + dT65_shift))
    def make_ne_hl2a(ne0=1.05e19, amp_frac=0.40, v_ms=50.0, r_dep=0.72, width=0.18):
        def ne_fn(rho, t_ms):
            base = ne0 * (1.0 - 0.82 * rho ** 2) ** 0.9 + 0.05e19
            if t_ms <= 0 or amp_frac <= 0:
                return base
            r_front = r_dep - (v_ms * t_ms * 1e-3) / 0.40
            env = (1.0 - np.exp(-t_ms / 1.5)) * np.exp(-t_ms / 30.0)
            return base + amp_frac * ne0 * env * np.exp(-0.5 * ((rho - max(r_front, 0.08)) / width) ** 2)
        return ne_fn
    hl_sm_cases = {}
    for bc_lbl, bc_fn in [("raw_Tbc", Tbc_h_raw), ("shifted_Tbc", Tbc_h_shift)]:
        for af in [0.45, 0.70]:
            Ti0_h = lambda rho, af=af: 0.50 * 1055.0 * np.maximum(Te0_h_sm(rho) / 1055.0, 0.02) ** af
            sh = sc.simulate_1d_transport(
                0.40, 1.65, 1.35, 1.7e5, 0.65, Te0_h_sm, make_ne_hl2a(),
                Ti0_fn=Ti0_h, q0=1.0, q95=4.0, Zeff=2.0, A_i=2.0,
                t_end_ms=35.0, dt_ms=0.25, N_r=50, Te_bc_fn=bc_fn,
                chi_bg_const=0.5, qlk=qlk, ohmic_mode="fixed",
            )
            smh = sc.summarize_sim(sh, obs_rho=0.09, t_win=35.0)
            hl_sm_cases[f"{bc_lbl}_ati{af:.2f}"] = smh
            print(f"  {bc_lbl:11s} ati={af:.2f}: dTe(0.09)={smh['max_dTe_pct']:+.2f}%, dTe0={smh['max_dTe0_pct']:+.2f}%@{smh['t_peak_ms']:.2f}ms, P={smh['P_ohm0_MW']:.3f}MW, TEM43={smh['tem_frac_43_t0']:.2f}, oob_nu*={smh['oob_nustar']:.3f}")
    supp["hl2a_smoothed_check"] = {
        "fit_T0_eV": float(popt_h[0]), "fit_a": float(popt_h[1]), "fit_b": float(popt_h[2]),
        "rmse_eV": rmse_h, "settings": {"ne0": 1.05e19, "amp_frac": 0.40, "v_ms": 50.0, "r_dep": 0.72, "width": 0.18, "r_bc": 0.65, "N_r": 50, "dt_ms": 0.25, "t_end_ms": 35.0, "chi_bg": 0.5, "I_p": 1.7e5},
        "cases": hl_sm_cases,
    }

    with open(os.path.join(OUT, "supplement.json"), "w") as f:
        json.dump(supp, f, indent=2)

    # 7. Generate 4 crisp publication figures
    make_figures(summ, supp, qlk, fluid_cal, tb, ta, rf)
    print(f"\nDONE supplement + figures in {time.time() - t0:.1f} s.")


def make_figures(summ, supp, qlk, fluid_cal, ad_tb, ad_ta, ad_rf):
    tr = np.load(os.path.join(OUT, "east_traces.npz"))
    t = tr["t_ms"]; rho = tr["rho"]; rho_f = tr["rho_f"]
    i08 = int(np.argmin(np.abs(rho - 0.08)))
    df_e2 = pd.read_csv(os.path.join(DATA, "east_fig3_Te_rho0.08.csv"))
    e_base = df_e2[df_e2.t_ms < 0].iloc[:, 1].mean()
    e_dTe_pct = (df_e2.iloc[:, 1].values - e_base) / e_base * 100.0

    # Fig 1: EAST #75609 Te(rho=0.08, t) model vs experiment + ablation + LOC-SOC scan
    fig, axs = plt.subplots(1, 3, figsize=(14.5, 4.3))
    axs[0].plot(df_e2.t_ms, e_dTe_pct, "k-", lw=1.2, alpha=0.55, label="EAST #75609 exp. (Fig. 3)")
    axs[0].plot(t, (tr["Te_enth"][:, i08] / tr["Te_enth"][0, i08] - 1) * 100, "C0-", lw=2.0, label="QLKNN10D (enthalpy, fixed $P$)")
    axs[0].plot(t, (tr["Te_nodndt"][:, i08] / tr["Te_nodndt"][0, i08] - 1) * 100, "C0--", lw=1.5, label="QLKNN10D (no $\\partial_t n_e$)")
    axs[0].plot(t, (tr["Te_dil"][:, i08] / tr["Te_dil"][0, i08] - 1) * 100, "C3:", lw=1.8, label="QLKNN10D (cold dilution)")
    axs[0].plot(t, (tr["Te_no_pulse"][:, i08] / tr["Te_no_pulse"][0, i08] - 1) * 100, "C2-.", lw=1.5, label="Ablation: no $\\Delta n_e$ pulse")
    axs[0].plot(t, (tr["Te_itg"][:, i08] / tr["Te_itg"][0, i08] - 1) * 100, "C4-", lw=1.4, label="ITG regime ($A_{Ti}=A_{Te}$)")
    axs[0].set_xlim(-5, 65); axs[0].set_ylim(-6.5, 6.0); axs[0].axhline(0, color="gray", lw=0.6)
    axs[0].axvline(0, color="r", ls=":", lw=0.8)
    axs[0].set_xlabel("Time after SMBI (ms)"); axs[0].set_ylabel("$\\Delta T_e / T_{e0}$ at $\\rho=0.08$ (%)")
    axs[0].set_title("(a) EAST #75609 local QLKNN10D ($\\rho_{\\rm BC}=0.59$)")
    axs[0].legend(fontsize=7.2, loc="lower right")

    df_ns = pd.read_csv(os.path.join(OUT, "east_ne_threshold_scan.csv"))
    df_soc = pd.DataFrame(supp["east_loc_soc_scan"])
    axs[1].plot(df_ns.ne0_1e19, df_ns.enth_fixP_dTe_pct, "C0-o", ms=4, label="Fixed $A_{Ti}/A_{Te}=0.45$ (enthalpy)")
    axs[1].plot(df_ns.ne0_1e19, df_ns.nodndt_fixP_dTe_pct, "C0--s", ms=3.5, label="Fixed $A_{Ti}/A_{Te}=0.45$ (no $\\partial_t n_e$)")
    axs[1].plot(df_soc.ne0_1e19, df_soc.max_dTe_pct, "C1-^", ms=5, lw=2.0, label="$Q_{ei}$-coupled $A_{Ti}/A_{Te}$ ramp")
    axs[1].axvspan(1.10, 1.60, color="gray", alpha=0.22, label="Exp. $n_{e,\\rm crit}=1.35\\pm 0.25$")
    axs[1].set_xlabel("$n_{e0}$ ($10^{19}\\,\\mathrm{m}^{-3}$)"); axs[1].set_ylabel("Peak $\\Delta T_e / T_{e0}$ (%)")
    axs[1].set_title("(b) Density threshold scan")
    axs[1].legend(fontsize=7.2)

    # Panel (c): EAST Fig 5 DBS vs local QLKNN gam_leq_gb & Fisher-KPP I_spread
    for rr, col in [(0.04, "C3"), (0.10, "C1"), (0.24, "C0"), (0.66, "C2")]:
        dfd = pd.read_csv(os.path.join(DATA, f"east_fig5_dbs_rho{rr:.2f}.csv"))
        axs[2].plot(dfd.t_ms, dfd.dbs_norm, color=col, lw=1.3, alpha=0.8, label=f"DBS exp. $\\rho={rr}$")
    i18 = int(np.argmin(np.abs(rho_f - 0.18))); i43 = int(np.argmin(np.abs(rho_f - 0.43)))
    axs[2].plot(t, tr["gam_enth"][:, i43] / max(tr["gam_enth"][0, i43], 1e-6), "k--", lw=1.8, label="Local QLKNN $\\gamma/\\gamma_0$ ($\\rho=0.43$)")
    axs[2].plot(t, tr["I_spread"][:, i18], "m-", lw=2.0, label="Fisher-KPP $I/I_0$ ($\\rho=0.18$, $D_I\\!=\\!0.5$)")
    axs[2].set_xlim(-5, 65); axs[2].set_ylim(0, 6.0); axs[2].axvline(0, color="r", ls=":", lw=0.8)
    axs[2].set_xlabel("Time after SMBI (ms)"); axs[2].set_ylabel("Normalized fluctuation / $\\gamma$ ratio")
    axs[2].set_title("(c) Core fluctuations: local vs. spreading")
    axs[2].legend(fontsize=7.0, loc="upper right")
    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig1_east_smbi.png"), dpi=160)
    plt.close()

    # Fig 2: ADITYA-U #36136 radial snapshot (inner suppressed vs outer enhanced) + HL-2A pulse scan
    fig, axs = plt.subplots(1, 2, figsize=(10.8, 4.2))
    axs[0].plot(ad_rf, ad_tb["chi_e_turb"], "C0-", lw=2.0, label="Fluid ITG/TEM before")
    axs[0].plot(ad_rf, ad_ta["chi_e_turb"], "C0--", lw=2.0, label="Fluid ITG/TEM after")
    axs[0].axvspan(0.30, 0.52, color="C3", alpha=0.12, label="Inner $\\rho$: local $\\eta_e$-TEM rises (+1467%)")
    axs[0].axvspan(0.55, 0.78, color="C2", alpha=0.15, label="Outer $\\rho$: $\\nabla n_e$-TEM drops (-53.4%; GTC -84% $D_e$)")
    axs[0].set_xlim(0.15, 0.88); axs[0].set_xlabel("$\\rho = r/a$"); axs[0].set_ylabel("$\\chi_{e,\\rm turb}$ ($\\mathrm{m}^2/\\mathrm{s}$)")
    axs[0].set_title("(a) ADITYA-U #36136 snapshot ($\\nu^*=1.42\\text{–}2.85$, $\\rho\\in[0.25,0.81]$)")
    axs[0].legend(fontsize=7.2)

    df_hl = pd.read_csv(os.path.join(OUT, "hl2a_pulse_scan.csv"))
    for (nc, af), grp in df_hl.groupby(["ne_case", "ati_fac"]):
        lbl = f"{nc}, $A_{{Ti}}/A_{{Te}}={af}$"
        sub = grp[grp.amp_frac == 0.4]
        if len(sub):
            axs[1].plot(sub.v_ms, sub.max_dTe_pct, "-o", label=lbl + " (40% pulse)")
    axs[1].axhline(15.6, color="k", ls=":", lw=1.2, label="HL-2A #37075 exp. (+15.6–18%)")
    axs[1].set_xlabel("Assumed density-pulse front speed $v_n$ (m/s)")
    axs[1].set_ylabel("Peak $\\Delta T_e / T_{e0}$ at $\\rho=0.09$ (%)")
    axs[1].set_title("(b) HL-2A #37075/#37079 fixed-$P$ pulse scan")
    axs[1].legend(fontsize=7.2)
    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig2_aditya_hl2a.png"), dpi=160)
    plt.close()

    # Fig 3: Convergence & LHS uncertainty propagation (EAST #75609)
    fig, axs = plt.subplots(1, 2, figsize=(10.8, 4.2))
    df_c = pd.read_csv(os.path.join(OUT, "convergence_east.csv"))
    c_nr = df_c[df_c.dt_ms == 0.25].sort_values("N_r")
    c_dt = df_c[df_c.N_r == 45].sort_values("dt_ms")
    axs[0].plot(c_nr.N_r, c_nr.max_dTe_pct, "C0-o", label="Scan $N_r$ ($\\Delta t=0.25$ ms)")
    axs[0].axhline(df_c[df_c.N_r == 120].max_dTe_pct.values[0], color="k", ls="--", lw=1.0, label="Ref ($N_r=120,\\Delta t=0.05$ ms)")
    axs[0].set_xlabel("Radial grid points $N_r$"); axs[0].set_ylabel("Peak $\\Delta T_e/T_{e0}$ at $\\rho=0.08$ (%)")
    axs[0].set_title("(a) EAST #75609 spatial convergence"); axs[0].legend(fontsize=8)
    ax_t = axs[0].twiny()
    ax_t.plot(c_dt.dt_ms, c_dt.max_dTe_pct, "C1-s", label="Scan $\\Delta t$ ($N_r=45$)")
    ax_t.set_xlabel("Time step $\\Delta t$ (ms)", color="C1")
    ax_t.tick_params(axis="x", labelcolor="C1")

    df_l = pd.read_csv(os.path.join(OUT, "east_lhs_uncertainty.csv"))
    sc_plot = axs[1].scatter(df_l.ati_fac, df_l.max_dTe_pct, c=df_l.tem_frac_43_t0, cmap="viridis", s=38, edgecolors="k", lw=0.4)
    cb = plt.colorbar(sc_plot, ax=axs[1]); cb.set_label("Initial TEM fraction at $\\rho=0.43$")
    axs[1].axhline(3.2, color="r", ls=":", lw=1.2, label="EAST Fig. 3 core peak (~3.2%)")
    axs[1].set_xlabel("Assumed Ohmic $A_{Ti}/A_{Te}$"); axs[1].set_ylabel("Peak $\\Delta T_e/T_{e0}$ at $\\rho=0.08$ (%)")
    axs[1].set_title("(b) LHS uncertainty ($N=48$, 6 unmeasured params)"); axs[1].legend(fontsize=7.5)
    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig3_convergence_lhs.png"), dpi=160)
    plt.close()


if __name__ == "__main__":
    main()

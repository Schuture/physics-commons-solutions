"""
run_all.py — Complete reproducible calculation suite for PC-005117:
  Oxide exsolution rate at the top of Earth's core and its contribution
  to the early geodynamo (and exact Delta k_max for >= 3.4 Gyr dynamo).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
      python3 submission/PC-005117/run_all.py
"""
from __future__ import annotations
import csv
import json
import os
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq

import thermo_model as tm
import core_evolution as ce

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def linear_Q(Q0_TW: float, slope_TW_per_Gyr: float = 0.0):
    """Q_CMB(t_gyr) = (Q0 + slope * (-t_gyr)) * 1e12 W  (t_gyr in [-4.5, 0])."""
    return lambda t_gyr, T_cmb: (Q0_TW + slope_TW_per_Gyr * (-t_gyr)) * 1e12


def coupled_mantle_Q(T_m_init: float = 2500.0, f_visc: float = 5.0,
                     Q_cmb_scale: float = 1.0):
    """
    Simplified Driscoll & Bercovici (2014) lower-mantle boundary-layer Q_CMB(T_cmb, T_m)
    closure: Q_CMB = Q_ref * ((T_cmb - T_lm)/DT_ref)^(4/3) * (eta_ref/eta(T_lm))^(1/3).
    For a prescribed slowly cooling lower mantle T_lm(t) = 2320 + 110*(-t_gyr) K
    (Herzberg et al. 2010 ~100 K/Gyr, Katsura et al. 2010 present 2320 K) and
    Arrhenius viscosity with E_a = 300 kJ/mol, this captures the dynamic feedback
    where slower core cooling raises T_CMB and boosts Q_CMB!
    """
    T_lm_now = 2320.0
    DT_ref = 4000.0 - T_lm_now  # 1680 K
    Q_ref = 11.0e12 * Q_cmb_scale * (5.0 / f_visc) ** (1.0 / 3.0)
    E_a = 300e3
    R = 8.314462618

    def q_fn(t_gyr, T_cmb):
        T_lm = T_lm_now + 110.0 * (-t_gyr)
        dT = max(T_cmb - T_lm, 50.0)
        visc_ratio = np.exp((E_a / R) * (1.0 / T_lm - 1.0 / T_lm_now))  # <1 in hotter past
        return Q_ref * (dT / DT_ref) ** (4.0 / 3.0) * (1.0 / visc_ratio) ** (1.0 / 3.0)

    return q_fn


def run_benchmark_table(cs_L, cs_D):
    """Section 1: Verify core structure & thermodynamic fits against published opened papers."""
    p_fp = tm.build_default_params(o_si_source="hirose2017", sio2_model="hirose2017", mg_phase="fp")
    p_f15 = tm.build_default_params(o_si_source="fischer2015", sio2_model="fischer2015", mg_phase="fp")
    p_b1 = tm.build_default_params(o_si_source="hirose2017", sio2_model="hirose2017", mg_phase="b1")
    p_liq = tm.build_default_params(o_si_source="hirose2017", sio2_model="hirose2017", mg_phase="liq_pyr")
    p_w22 = tm.build_default_params(o_si_source="hirose2017", sio2_model="wilson2022_dft", mg_phase="fp")

    # Hirose (2017) static pre-ICN check at T_CMB = 4109 K
    Tref = 4109.0
    P_c = cs_L["c_c"] * cs_L["int_rho_fT"] / cs_L["f_T_cmb"] / ce.SEC_PER_GYR / 1e12
    P_sio2 = 1.117 * 4e-5 * cs_L["int_rho_mpsi_cum"][-1] / ce.SEC_PER_GYR / 1e12
    T_c_ref = Tref * cs_L["T_c_over_Tcmb"]
    Ek100_L = 100.0 * cs_L["Ek_tilde_full"] / 1e6
    Ek100_D = 100.0 * cs_D["Ek_tilde_full"] / 1e6
    Qad100_L = 100.0 * 4 * np.pi * ce.R_C**2 * abs(cs_L["dlnT_dr"][-1]) * Tref / 1e12
    Qad100_D = 100.0 * 4 * np.pi * ce.R_C**2 * abs(cs_D["dlnT_dr"][-1]) * Tref / 1e12

    # Hirose (2017) ED Fig. 4 reproduction RMSE vs digitized curves at 135 GPa
    digitized = [
        (3500, 2.0, 0.53), (3500, 4.0, 0.31), (3500, 6.0, 0.21),
        (4000, 2.0, 1.62), (4000, 4.0, 0.91), (4000, 6.0, 0.61),
        (4500, 2.0, 4.59), (4500, 4.0, 2.34), (4500, 6.0, 1.55),
        (5000, 4.0, 5.86), (5000, 6.0, 3.53), (5500, 6.0, 8.53),
    ]
    h17_errs = []
    for T, wsi, wo_obs in digitized:
        lk = tm.ln_ksp_sio2(135.0, T, p_fp)
        def f(wo):
            n = tm.wt_to_mol(0.0, wsi/100.0, wo/100.0)
            g = tm.uiff_ln_gamma(n[0], n[1], n[2], p_fp["eps"], T)
            return np.log(n[1] * n[2]**2) + g["Si"] + 2.0 * g["O"] - lk
        wo_pred = brentq(f, 0.02, 20.0)
        h17_errs.append((wo_pred - wo_obs) / wo_obs)

    # Landeau (2022) pre-ICN constant-rate benchmark (Q_CMB = 15 TW, Ej >= 0, labrosse2015)
    landeau_chk = {}
    for label, rate, alpha in [("thermal_only", 0.0, 1.11),
                               ("mgo_0.5e-5", 0.5e-5, tm.ALPHA_MGO_REF),
                               ("sio2_4e-5", 4.0e-5, tm.ALPHA_SIO2_H17)]:
        P_ex = alpha * rate * cs_L["int_rho_mpsi_cum"][-1] / ce.SEC_PER_GYR / 1e12
        dTdt = 15.0 / (P_c + P_ex)  # K/Gyr (L_ox = 0 like Landeau 2022)
        Es = (1.0/Tref - 1.0/T_c_ref) * P_c * dTdt * 1e12
        Eex = (1.0/Tref) * P_ex * dTdt * 1e12
        kmax = (Es + Eex) / cs_L["Ek_tilde_full"]
        landeau_chk[label] = {
            "dTdt_K_Gyr": round(dTdt, 2),
            "Es_MJK": round(Es/1e6, 1),
            "Eex_MJK": round(Eex/1e6, 1),
            "Qex_TW": round(P_ex * dTdt, 2),
            "k_max_WmK": round(kmax, 1),
        }

    # Check Wilson 2023 Table 3 Row 4 extrapolation from (135 GPa, 4500 K) to (364 GPa, 6500 K)
    g135 = tm.uiff_ln_gamma(0.0, 0.0, 6.0/153.0, p_fp["eps"], 4500.0)
    dmu0_135 = 4.76 - tm.KB_EV * 4500.0 * (g135["Mg"] + g135["O"])
    dmu0_364_extrap = dmu0_135 + 0.5*(0.0074 + 0.0023)*(364.0 - 135.0) - p_fp["dS0_B1"]*(6500.0 - 4500.0)

    # Check Gibbs-Duhem exactness
    nvec = np.array([0.02, 0.05, 0.08, 0.85])
    h = 1e-7
    def gex(nv):
        nt = nv.sum(); xv = nv / nt; s = tm.T_REF / 4200.0
        sp = ("Mg", "Si", "O")
        return nt * sum(0.5 * s * p_fp["eps"].get((i, j), p_fp["eps"].get((j, i), 0.0)) * xv[ii] * xv[jj]
                        for ii, i in enumerate(sp) for jj, j in enumerate(sp))
    xv = nvec / nvec.sum()
    gm = tm.uiff_ln_gamma(xv[0], xv[1], xv[2], p_fp["eps"], 4200.0)
    gd_err = max(abs((gex(nvec + h*np.eye(4)[k]) - gex(nvec - h*np.eye(4)[k]))/(2*h) - gm[nm])
                 for k, nm in enumerate(("Mg", "Si", "O", "Fe")))

    # Check thermodynamic stability (d ln a_i / dx_i > 0) at 4000 K up to 15 wt% O
    stab_min = np.inf
    for wo in [0.01, 0.03, 0.05, 0.08, 0.10, 0.12, 0.15]:
        n = tm.wt_to_mol(0.01, 0.04, wo)
        dx = 1e-5
        gp = tm.uiff_ln_gamma(n[0], n[1], n[2]+dx, p_fp["eps"], 4000.0)
        gm_ = tm.uiff_ln_gamma(n[0], n[1], n[2]-dx, p_fp["eps"], 4000.0)
        dlnao = (np.log(n[2]+dx) + gp["O"] - np.log(n[2]-dx) - gm_["O"]) / (2*dx)
        stab_min = min(stab_min, float(dlnao))

    # Badro (2016) 4100 K check
    logK_4100 = 1.23 - 18816.0 / 4100.0
    x_mgo_4100 = np.sqrt(0.50 * 10**logK_4100)
    w_mgo_4100 = 100.0 * x_mgo_4100 * tm.M_MGO / (x_mgo_4100 * tm.M_MGO + (1 - x_mgo_4100) * tm.M_FE)

    # Check Deng (2024) comparison: Fe-Mg-O (Si=0), B1 MgO vs fp (f_FeO = 1 and f_FeO = 5)
    deng_cmp = []
    for f_feo in [1.0, 5.0]:
        pf = tm.build_default_params(mg_phase="fp", f_FeO=f_feo)
        for wo_pct in [2.0, 4.0, 6.0]:
            row = {"f_FeO": f_feo, "w_O_wt": wo_pct}
            for T in [4000.0, 5000.0]:
                def res(lw):
                    wmg = np.exp(lw)
                    return tm.saturation_indices(wmg, 0.0, wo_pct/100.0, T, 135.0, pf)["(Mg,Fe)O(fp)"]
                try:
                    wmg = np.exp(brentq(res, np.log(1e-12), np.log(0.2)))
                    wp = np.exp(brentq(lambda lw: tm.saturation_indices(np.exp(lw), 0.0, wo_pct/100.0, T+5, 135.0, pf)["(Mg,Fe)O(fp)"], np.log(1e-12), np.log(0.2)))
                    wm = np.exp(brentq(lambda lw: tm.saturation_indices(np.exp(lw), 0.0, wo_pct/100.0, T-5, 135.0, pf)["(Mg,Fe)O(fp)"], np.log(1e-12), np.log(0.2)))
                    rate_mgo = ((wp - wm) / 10.0) * (tm.M_MGO / tm.M_MG)
                    si = tm.saturation_indices(wmg, 0.0, wo_pct/100.0, T, 135.0, pf)
                    row[f"wMg_{int(T)}"] = round(wmg*100, 5)
                    row[f"rate_{int(T)}"] = rate_mgo
                    row[f"FeO_wt_{int(T)}"] = round(tm.y_to_wt_feo(si["y_fp"]), 1)
                except ValueError:
                    pass
            deng_cmp.append(row)

    return {
        "wilson2023_fit_hirose_base": {
            "eps_Mg_O": round(p_fp["wilson2023_fit"]["eps_Mg_O"], 2),
            "se_eps_Mg_O": round(float(p_fp["wilson2023_fit"]["se_raw"][2]), 2),
            "eps_Mg_Si": round(p_fp["wilson2023_fit"]["eps_Mg_Si"], 2),
            "se_eps_Mg_Si": round(float(p_fp["wilson2023_fit"]["se_raw"][3]), 2),
            "dmu0_liq_pyr_124GPa_5500K_eV": round(p_fp["wilson2023_fit"]["dmu0_T2"], 3),
            "dmu0_B1_364GPa_6500K_eV": round(p_fp["wilson2023_fit"]["dmu0_T3"], 3),
            "dmu0_B1_364GPa_6500K_extrap_from_135GPa_eV": round(dmu0_364_extrap, 3),
            "dmu0_B1_135GPa_4500K_eV": round(dmu0_135, 3),
            "dH0_B1_eV": round(p_fp["dH0_B1"], 3),
            "dS0_B1_eV_per_1000K": round(p_fp["dS0_B1"]*1000, 3),
            "dH0_liq_pyr_eV": round(p_fp["dH0_T2"], 3),
            "dS0_liq_pyr_eV_per_1000K": round(p_fp["dS0_T2"]*1000, 3),
            "chi2": round(p_fp["wilson2023_fit"]["chi2"], 3),
            "dof": p_fp["wilson2023_fit"]["dof"],
        },
        "wilson2023_fit_fischer_base": {
            "eps_Mg_O": round(p_f15["wilson2023_fit"]["eps_Mg_O"], 2),
            "eps_Mg_Si": round(p_f15["wilson2023_fit"]["eps_Mg_Si"], 2),
        },
        "wilson2022_sio2_anchor": {
            "w22_a_ln": round(p_w22["w22_a"], 3),
            "w22_b_ln_K": round(p_w22["w22_b"], 1),
            "dH_SiO2_eV": round(-p_w22["w22_b"] * tm.KB_EV, 2),
        },
        "gibbs_duhem_max_err": float(gd_err),
        "stability_min_dln_aO_dxO_4000K_to_15wtO": round(stab_min, 3),
        "hirose2017_edfig4_rel_rms_pct": round(100.0 * float(np.sqrt(np.mean(np.array(h17_errs)**2))), 2),
        "badro2016_wMgO_4100K_wt_pct": round(w_mgo_4100, 3),
        "core_benchmarks": {
            "M_core_kg": cs_L["M_core"],
            "P_center_GPa": round(cs_L["P_liq"][0]/1e9, 1),
            "rho_CMB_kg_m3": round(cs_L["rho_liq"][-1], 1),
            "g_CMB_m_s2": round(cs_L["g_liq"][-1], 3),
            "P_c_labrosse_TW_Gyr_K": round(P_c, 4),
            "P_SiO2_4e-5_TW_Gyr_K": round(P_sio2, 4),
            "T_c_at_4109K_labrosse": round(T_c_ref, 0),
            "Ek_k100_labrosse_MJK": round(Ek100_L, 1),
            "Qad_k100_4109K_labrosse_TW": round(Qad100_L, 2),
            "Ek_k100_davies_MJK": round(Ek100_D, 1),
            "Qad_k100_4109K_davies_TW": round(Qad100_D, 2),
        },
        "landeau2022_static_benchmark_Q15_Ej0": landeau_chk,
        "deng2024_comparison": deng_cmp,
    }


def run_archetype_suite(cs_L):
    """
    Section 2: Canonical literature archetypes & full time-dependent Delta k_max
    reconciling Hirose (2017), Wilson (2022), Badro (2016), Wilson (2023), Du (2019),
    and Deng (2024) on a common coupled thermal evolution ODE (Q_CMB = 11 + 2.0*(-t) TW,
    anchored at r_ic(0) = 1221 km, dt = 5 Myr, labrosse2015 adiabat, Phi_min = 0 TW).
    """
    Q_fn = linear_Q(11.0, 2.0)  # 11 TW today -> 20 TW at -4.5 Gyr (17.8 TW at -3.4 Gyr)
    dt_myr = 5.0

    # Baseline no-exsolution reference (identical O=3 wt% melting depression -> fair reference)
    # Wait: run matched no-exsolution baseline for EACH archetype's post-dump O content!
    cases = [
        # (name, comp_wt_pct (Mg, Si, O), params_kwargs, mg_only, fixed_rate, fixed_alpha, fixed_onset_T)
        ("H17_S_SiO2_2Si_5O",     (0.0, 2.0, 5.0), dict(sio2_model="hirose2017", mg_phase="fp"), False, None, None, 9999),
        ("H17_F_SiO2_5Si_3O",     (0.0, 5.0, 3.0), dict(sio2_model="hirose2017", mg_phase="fp"), False, None, None, 9999),
        ("H17_R_SiO2_8.5Si_3O",   (0.0, 8.5, 3.0), dict(sio2_model="hirose2017", mg_phase="fp"), False, None, None, 9999),
        ("W22_lowO_4.3Si_1.1O",   (0.0, 4.3, 1.1), dict(sio2_model="wilson2022_dft", mg_phase="fp"), False, None, None, 9999),
        ("W22_hiO_2Si_5O",        (0.0, 2.0, 5.0), dict(sio2_model="wilson2022_dft", mg_phase="fp"), False, None, None, 9999),
        ("W22_modO_5Si_3O",       (0.0, 5.0, 3.0), dict(sio2_model="wilson2022_dft", mg_phase="fp"), False, None, None, 9999),
        ("Badro16_MgO_1.5Mg_5O",  (1.5, 0.0, 5.0), dict(sio2_model="hirose2017", mg_phase="badro2016"), False, None, None, 9999),
        ("W23_liqpyr_1Mg_5O",     (1.0, 0.0, 5.0), dict(sio2_model="hirose2017", mg_phase="liq_pyr"), False, None, None, 9999),
        ("W23_liqpyr_MgOnly",     (1.0, 0.0, 5.0), dict(sio2_model="hirose2017", mg_phase="liq_pyr"), True,  None, None, 9999),
        ("W23_B1_1Mg_5O",         (1.0, 0.0, 5.0), dict(sio2_model="hirose2017", mg_phase="b1"), False, None, None, 9999),
        ("FP_1Mg_2Si_5O",         (1.0, 2.0, 5.0), dict(sio2_model="hirose2017", mg_phase="fp"), False, None, None, 9999),
        ("FP_f5_1Mg_2Si_5O",      (1.0, 2.0, 5.0), dict(sio2_model="hirose2017", mg_phase="fp", f_FeO=5.0), False, None, None, 9999),
        ("FP_1Mg_5Si_3O",         (1.0, 5.0, 3.0), dict(sio2_model="hirose2017", mg_phase="fp"), False, None, None, 9999),
        ("FP_W22_1Mg_4.3Si_1.1O", (1.0, 4.3, 1.1), dict(sio2_model="wilson2022_dft", mg_phase="fp"), False, None, None, 9999),
        # Fixed-rate literature benchmarks (from Landeau 2022 / Du 2019 / Deng 2024 / Hirose 2017)
        ("Fixed_Deng24_1e-6",     (0.0, 0.0, 5.0), None, False, 1.0e-6, tm.alpha_fp(0.12), 9999),
        ("Fixed_Du19_5e-6",       (0.0, 0.0, 5.0), None, False, 5.0e-6, tm.ALPHA_MGO_REF,  9999),
        ("Fixed_DG21_1.5e-5",     (0.0, 0.0, 5.0), None, False, 1.5e-5, tm.ALPHA_MGO_REF,  9999),
        ("Fixed_W22Fig2_3e-5",    (0.0, 0.0, 1.1), None, False, 3.0e-5, tm.ALPHA_SIO2_H17, 9999),
        ("Fixed_H17_4e-5",        (0.0, 0.0, 5.0), None, False, 4.0e-5, tm.ALPHA_SIO2_H17, 9999),
        ("Fixed_H17_4e-5_Ts4500", (0.0, 0.0, 5.0), None, False, 4.0e-5, tm.ALPHA_SIO2_H17, 4500),
        ("Fixed_H17_4e-5_Ts4200", (0.0, 0.0, 5.0), None, False, 4.0e-5, tm.ALPHA_SIO2_H17, 4200),
    ]

    results = {}
    trajs = {}
    print(f"  Running {len(cases)} archetypes at dt={dt_myr} Myr...", flush=True)
    for name, comp_pct, pkw, mg_only, fr, fa, fon in cases:
        comp = tuple(c / 100.0 for c in comp_pct)
        tp = tm.build_default_params(**pkw) if pkw is not None else None
        kw_ex = dict(comp_init=comp, thermo_params=tp, dt_myr=dt_myr,
                     mg_only_mode=mg_only, exsol_enabled=True,
                     fixed_exsol_rate=fr, fixed_exsol_alpha=fa if fa else 1.11,
                     fixed_exsol_onset_T=fon, suppress_initial_dump=True)
        T0_ex, sim_ex = ce.shoot_T_cmb_init(cs_L, Q_fn, strict=True, **kw_ex)

        # Matched no-exsolution baseline starting at exact same initial post-dump oxygen content
        w_start = sim_ex["w"][0]
        comp_no = (float(w_start[0]), float(w_start[1]), float(w_start[2]))
        T0_no, sim_no = ce.shoot_T_cmb_init(cs_L, Q_fn, comp_init=comp_no,
                                            thermo_params=None, dt_myr=dt_myr,
                                            exsol_enabled=False, strict=True)

        k_ex_0 = ce.solve_k_max(sim_ex, Phi_min_TW=0.0, t_min_gyr=-3.4)
        k_no_0 = ce.solve_k_max(sim_no, Phi_min_TW=0.0, t_min_gyr=-3.4)
        k_ex_05 = ce.solve_k_max(sim_ex, Phi_min_TW=0.5, t_min_gyr=-3.4)
        k_no_05 = ce.solve_k_max(sim_no, Phi_min_TW=0.5, t_min_gyr=-3.4)

        # Mean pre-ICN (t in [-3.4, -icn_age]) stats
        m_pre = (sim_ex["t_gyr"] >= -3.4) & (sim_ex["t_gyr"] <= -sim_ex["icn_age_gyr"])
        r_pre_mean = float(np.mean(sim_ex["r_ox"][m_pre])) if m_pre.any() else 0.0
        Qex_pre_mean = float(np.mean(sim_ex["Q_ex"][m_pre]) / 1e12) if m_pre.any() else 0.0
        Fex_pre_mean = float(np.mean(sim_ex["F_ex"][m_pre])) if m_pre.any() else 0.0
        Eex_pre_mean = float(np.mean(sim_ex["E_ex"][m_pre]) / 1e6) if m_pre.any() else 0.0

        # First saturating phase at initial composition
        first_ph = tm.first_saturating_phase(comp[0], comp[1], comp[2], 135.0, tp) if tp is not None else {"phase": "fixed", "T_sat": np.nan}

        results[name] = {
            "comp_wt_pct": comp_pct,
            "first_phase": first_ph["phase"],
            "T_sat_K": None if not np.isfinite(first_ph["T_sat"]) else round(first_ph["T_sat"], 0),
            "T_cmb_init_K": round(T0_ex, 1),
            "T_cmb_now_K": round(sim_ex["T_cmb_now"], 1),
            "icn_age_ex_Gyr": round(sim_ex["icn_age_gyr"], 3),
            "icn_age_no_Gyr": round(sim_no["icn_age_gyr"], 3),
            "exsol_age_Gyr": round(sim_ex["exsol_age_gyr"], 3),
            "initial_dump_wt_pct": round(sim_ex["initial_dump_wt"], 3),
            "cum_sio2_wt_pct": round(sim_ex["cum_sio2_wt"], 3),
            "cum_mg_ox_wt_pct": round(sim_ex["cum_mg_wt"], 3),
            "r_ox_preICN_mean_per_K": r_pre_mean,
            "dm_ox_dT_preICN_kg_per_K": r_pre_mean * cs_L["M_core"],
            "r_ox_crit_per_K": k_ex_0["r_ox_crit"],
            "F_ex_preICN_mean_kg_s": Fex_pre_mean,
            "Q_ex_preICN_mean_TW": round(Qex_pre_mean, 3),
            "E_ex_preICN_mean_MJK": round(Eex_pre_mean, 1),
            "k_max_no_Ej0": round(k_no_0["k_max"], 2),
            "k_max_ex_Ej0": round(k_ex_0["k_max"], 2),
            "dk_max_Ej0": round(k_ex_0["k_max"] - k_no_0["k_max"], 2),
            "t_crit_Ej0_Gyr": round(k_ex_0["t_crit_gyr"], 3),
            "k_max_no_Phi05": round(k_no_05["k_max"], 2),
            "k_max_ex_Phi05": round(k_ex_05["k_max"], 2),
            "dk_max_Phi05": round(k_ex_05["k_max"] - k_no_05["k_max"], 2),
            "dm_sio2_ratio_crit": round(k_ex_0["E_ex_crit_MJK"] / max(k_ex_0["E_s_crit_MJK"], 1e-6), 3),
            "shoot_ok_ex": bool(sim_ex["shoot_ok"]),
            "shoot_ok_no": bool(sim_no["shoot_ok"]),
            "T_clamped_ex": bool(sim_ex["T_clamped"]),
            "T_clamped_no": bool(sim_no["T_clamped"]),
            "r_ic_err_km_ex": round(float(sim_ex["r_ic_err_km"]), 3),
        }
        if name in ("H17_F_SiO2_5Si_3O", "W22_lowO_4.3Si_1.1O", "Badro16_MgO_1.5Mg_5O",
                    "W23_liqpyr_1Mg_5O", "FP_1Mg_2Si_5O", "Fixed_Deng24_1e-6", "Fixed_H17_4e-5"):
            trajs[name] = (sim_ex, sim_no)
        print(f"  {name:24s}: ph={first_ph['phase']:13s} Tsat={results[name]['T_sat_K']} "
              f"k0={results[name]['k_max_no_Ej0']:6.1f} -> k={results[name]['k_max_ex_Ej0']:6.1f} "
              f"(dk={results[name]['dk_max_Ej0']:+6.1f} W/m/K) ICN={results[name]['icn_age_ex_Gyr']:.2f}Gyr "
              f"dump={results[name]['initial_dump_wt_pct']:.2f}% tcrit={results[name]['t_crit_Ej0_Gyr']:.2f}", flush=True)
    return results, trajs


def run_phase_grid(cs_L):
    """Section 3: 3D composition space (w_Mg, w_Si, w_O) -> first phase, T_sat, rate, dk_max."""
    p_fp = tm.build_default_params(sio2_model="hirose2017", mg_phase="fp")
    p_b1 = tm.build_default_params(sio2_model="hirose2017", mg_phase="b1")
    p_liq = tm.build_default_params(sio2_model="hirose2017", mg_phase="liq_pyr")
    p_w22 = tm.build_default_params(sio2_model="wilson2022_dft", mg_phase="fp")

    # Save CSV across (w_Mg, w_Si, w_O) grid
    w_mgs = [0.0, 0.2, 0.5, 1.0, 2.0]   # wt%
    w_sis = [0.0, 1.0, 2.0, 4.0, 6.0, 8.0]
    w_os  = [0.5, 1.0, 2.0, 3.0, 5.0, 8.0]
    Q_fn = linear_Q(11.0, 2.0)

    # First check full 2D slice at w_Mg = 1.0 wt% for fast ODE dk_max + full 3D static saturation table
    rows = []
    # Cache no-exsolution baselines by w_O
    base_cache = {}
    for wo in w_os:
        T0_no, sim_no = ce.shoot_T_cmb_init(cs_L, Q_fn, comp_init=(0.0, 0.0, wo/100.0),
                                            thermo_params=None, dt_myr=20.0, exsol_enabled=False)
        base_cache[wo] = (
            ce.solve_k_max(sim_no, Phi_min_TW=0.0, t_min_gyr=-3.4)["k_max"],
            bool(sim_no["shoot_ok"]), round(T0_no, 1), bool(sim_no["T_clamped"]),
        )

    for wmg in w_mgs:
        for wsi in w_sis:
            for wo in w_os:
                f_fp = tm.first_saturating_phase(wmg/100, wsi/100, wo/100, 135.0, p_fp)
                f_liq = tm.first_saturating_phase(wmg/100, wsi/100, wo/100, 135.0, p_liq)
                f_w22 = tm.first_saturating_phase(wmg/100, wsi/100, wo/100, 135.0, p_w22)
                s4 = tm.saturation_indices(wmg/100, wsi/100, wo/100, 4000.0, 135.0, p_fp)
                dk_fp = dk_liq = dk_w22 = np.nan
                r_ox_crit = np.nan
                t_sat_ok = False
                ok_fp = ok_no = ""
                T0_fp_val = T0_no_val = ""
                clamped_fp = clamped_no = ""
                if wmg in (0.0, 1.0):
                    T0_fp, sim_fp = ce.shoot_T_cmb_init(cs_L, Q_fn, comp_init=(wmg/100, wsi/100, wo/100),
                                                        thermo_params=p_fp, dt_myr=20.0, exsol_enabled=True,
                                                        suppress_initial_dump=True)
                    k_fp = ce.solve_k_max(sim_fp, 0.0, -3.4)
                    w0_o = float(sim_fp["w"][0, 2])
                    if wmg == 0.0:
                        k_base, b_ok, b_T0, b_cl = base_cache[wo]
                    else:
                        b_T0_f, s_b = ce.shoot_T_cmb_init(cs_L, Q_fn, comp_init=(0.0, 0.0, w0_o),
                                                          thermo_params=None, dt_myr=20.0, exsol_enabled=False)
                        k_base = ce.solve_k_max(s_b, 0.0, -3.4)["k_max"]
                        b_ok, b_T0, b_cl = bool(s_b["shoot_ok"]), round(b_T0_f, 1), bool(s_b["T_clamped"])
                    ok_fp, ok_no = int(sim_fp["shoot_ok"]), int(b_ok)
                    T0_fp_val, T0_no_val = round(T0_fp, 1), b_T0
                    clamped_fp, clamped_no = int(sim_fp["T_clamped"]), int(b_cl)
                    if ok_fp and ok_no:
                        dk_fp = k_fp["k_max"] - k_base
                        r_ox_crit = k_fp["r_ox_crit"]
                        t_sat_ok = (dk_fp >= 20.0)
                    if wmg == 1.0:
                        _, sim_liq = ce.shoot_T_cmb_init(cs_L, Q_fn, comp_init=(wmg/100, wsi/100, wo/100),
                                                         thermo_params=p_liq, dt_myr=20.0, exsol_enabled=True,
                                                         suppress_initial_dump=True)
                        w0_ol = float(sim_liq["w"][0, 2])
                        _, s_bl = ce.shoot_T_cmb_init(cs_L, Q_fn, comp_init=(0.0, 0.0, w0_ol),
                                                      thermo_params=None, dt_myr=20.0, exsol_enabled=False)
                        if sim_liq["shoot_ok"] and s_bl["shoot_ok"]:
                            dk_liq = ce.solve_k_max(sim_liq, 0.0, -3.4)["k_max"] - ce.solve_k_max(s_bl, 0.0, -3.4)["k_max"]
                        _, sim_w = ce.shoot_T_cmb_init(cs_L, Q_fn, comp_init=(wmg/100, wsi/100, wo/100),
                                                       thermo_params=p_w22, dt_myr=20.0, exsol_enabled=True,
                                                       suppress_initial_dump=True)
                        w0_ow = float(sim_w["w"][0, 2])
                        _, s_bw = ce.shoot_T_cmb_init(cs_L, Q_fn, comp_init=(0.0, 0.0, w0_ow),
                                                      thermo_params=None, dt_myr=20.0, exsol_enabled=False)
                        if sim_w["shoot_ok"] and s_bw["shoot_ok"]:
                            dk_w22 = ce.solve_k_max(sim_w, 0.0, -3.4)["k_max"] - ce.solve_k_max(s_bw, 0.0, -3.4)["k_max"]

                rows.append({
                    "w_Mg_wt": wmg, "w_Si_wt": wsi, "w_O_wt": wo,
                    "first_phase_fp_H17": f_fp["phase"],
                    "T_sat_fp_H17_K": "" if not np.isfinite(f_fp["T_sat"]) else round(f_fp["T_sat"], 1),
                    "first_phase_liqpyr_H17": f_liq["phase"],
                    "T_sat_liqpyr_H17_K": "" if not np.isfinite(f_liq["T_sat"]) else round(f_liq["T_sat"], 1),
                    "first_phase_fp_W22": f_w22["phase"],
                    "T_sat_fp_W22_K": "" if not np.isfinite(f_w22["T_sat"]) else round(f_w22["T_sat"], 1),
                    "lnS_SiO2_4000K": round(s4["SiO2"], 3),
                    "lnS_fp_4000K": round(s4["(Mg,Fe)O(fp)"], 3),
                    "y_fp_4000K": round(s4["y_fp"], 4),
                    "r_ox_crit_per_K": "" if not np.isfinite(r_ox_crit) else f"{r_ox_crit:.3e}",
                    "dk_max_fp_H17_WmK": "" if not np.isfinite(dk_fp) else round(dk_fp, 2),
                    "dk_max_liqpyr_H17_WmK": "" if not np.isfinite(dk_liq) else round(dk_liq, 2),
                    "dk_max_fp_W22_WmK": "" if not np.isfinite(dk_w22) else round(dk_w22, 2),
                    "shoot_ok_fp": ok_fp, "shoot_ok_no": ok_no,
                    "T0_fp_K": T0_fp_val, "T0_no_K": T0_no_val,
                    "T_clamped_fp": clamped_fp, "T_clamped_no": clamped_no,
                    "sig_ge20_WmK": int(t_sat_ok),
                })

    csv_path = os.path.join(OUT_DIR, "phase_grid.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # Also test MgSiO3 (bridgmanite/ppv) sensitivity at representative compositions
    mgsio3_sens = []
    for dG in [0.0, -0.1, -0.25, -0.5]:
        pm = tm.build_default_params(mg_phase="fp", dG_mgsio3_eV=dG)
        for wmg, wsi, wo in [(1.0, 2.0, 5.0), (1.0, 5.0, 3.0), (0.5, 4.0, 3.0), (0.2, 6.0, 2.0)]:
            fp = tm.first_saturating_phase(wmg/100, wsi/100, wo/100, 135.0, pm)
            mgsio3_sens.append({"dG_eV": dG, "comp": f"{wmg}/{wsi}/{wo}",
                                "first_phase": fp["phase"], "T_sat_K": round(fp["T_sat"], 0) if np.isfinite(fp["T_sat"]) else None})
    return rows, mgsio3_sens


def run_sensitivity_and_transport(cs_L, cs_D):
    """
    Section 4: Comprehensive sensitivity sweeps on Delta k_max:
      1. Adiabatic gradient (gamma_G = 1.3, 1.5, 1.7 + constant alpha = 1e-5 [davies2015])
      2. Radiogenic heating (K: 0, 100, 250, 500 ppm; U+Th: 0, 0.5, 1.0, 2.0 TW now)
      3. Q_CMB(t) history & inner-core age (constant 8, 10, 12, 15, 18 TW; linear +2.0, +2.9 TW/Gyr; coupled mantle)
      4. Ohmic dissipation threshold (Phi_min = 0, 0.1, 0.2, 0.5, 1.0 TW) & dynamo window (3.4, 3.5, 4.0 Gyr)
      5. Radial conductivity profile k(r) (uniform, low_cmb, high_cmb)
      6. Latent heat of oxide crystallization at CMB (L_ox = 0 vs 4.3 MJ/kg)
      7. Transport regime: equilibrium_bulk vs partial efficiency (0.5, 0.25, 0.1) vs diffusive/barodiffusive trapping
      8. Thermal stratification check (F_o + F_ex >= 0 threshold!)
    """
    Q_def = linear_Q(11.0, 2.0)
    # Test on 3 canonical rates/models: SiO2 (H17_F: 5 Si, 3 O), MgO-liqpyr (1 Mg, 5 O), and fixed MgO (5e-6) / Deng (1e-6) / SiO2 (4e-5)
    p_sio2 = tm.build_default_params(sio2_model="hirose2017", mg_phase="fp")
    p_liq  = tm.build_default_params(sio2_model="hirose2017", mg_phase="liq_pyr")

    def pair_dk(cs, Q_fn, rate=None, alpha=1.11, comp=(0.0, 0.0, 0.03), tp=None,
                Phi_min=0.0, t_min=-3.4, K_ppm=0.0, Q_UTh=0.0, L_ox=0.0,
                eff=1.0, dt_myr=10.0, mg_only=False):
        _, s_no = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=(0.0, 0.0, comp[2]), dt_myr=dt_myr,
                                      K_ppm=K_ppm, Q_UTh_now_TW=Q_UTh, exsol_enabled=False,
                                      T_lo=4400.0, T_hi=5800.0)
        _, s_ex = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=comp, thermo_params=tp, dt_myr=dt_myr,
                                      K_ppm=K_ppm, Q_UTh_now_TW=Q_UTh, L_ox_J_kg=L_ox,
                                      exsol_enabled=True, exsol_efficiency=eff,
                                      fixed_exsol_rate=rate, fixed_exsol_alpha=alpha,
                                      mg_only_mode=mg_only, suppress_initial_dump=True,
                                      T_lo=4200.0, T_hi=5800.0)
        kn = ce.solve_k_max(s_no, Phi_min, t_min)
        ke = ce.solve_k_max(s_ex, Phi_min, t_min)
        return {
            "k_no": round(kn["k_max"], 2), "k_ex": round(ke["k_max"], 2),
            "dk": round(ke["k_max"] - kn["k_max"], 2),
            "icn_no": round(s_no["icn_age_gyr"], 3), "icn_ex": round(s_ex["icn_age_gyr"], 3),
            "T_crit": round(ke["T_cmb_crit"], 0), "t_crit": round(ke["t_crit_gyr"], 2),
            "shoot_ok": bool(s_no["shoot_ok"] and s_ex["shoot_ok"]),
        }

    sens = {}

    # 1. Adiabatic gradient
    sens["adiabat"] = {}
    for nm, kw in [("gamma_1.3", dict(adiabat_mode="labrosse2015", gamma_G=1.3)),
                   ("gamma_1.5_ref", dict(adiabat_mode="labrosse2015", gamma_G=1.5)),
                   ("gamma_1.7", dict(adiabat_mode="labrosse2015", gamma_G=1.7)),
                   ("davies2015_alpha1e-5", dict(adiabat_mode="davies2015"))]:
        cs = ce.build_core_structure(n_r=1001, **kw)
        sens["adiabat"][nm] = {
            "Deng24_1e-6": pair_dk(cs, Q_def, rate=1e-6, alpha=tm.alpha_fp(0.12)),
            "Du19_5e-6": pair_dk(cs, Q_def, rate=5e-6, alpha=tm.ALPHA_MGO_REF),
            "H17_4e-5": pair_dk(cs, Q_def, rate=4e-5, alpha=tm.ALPHA_SIO2_H17),
            "H17_F_thermo": pair_dk(cs, Q_def, comp=(0.0, 0.05, 0.03), tp=p_sio2),
        }

    # 2. Radiogenic heating (K, U+Th)
    sens["radiogenic"] = {}
    for nm, Kp, QU in [("none", 0, 0.0), ("K_100ppm", 100, 0.0), ("K_250ppm", 250, 0.0),
                       ("K_500ppm", 500, 0.0), ("UTh_1TW_now", 0, 1.0), ("UTh_2TW_now", 0, 2.0)]:
        sens["radiogenic"][nm] = {
            "Du19_5e-6": pair_dk(cs_L, Q_def, rate=5e-6, alpha=tm.ALPHA_MGO_REF, K_ppm=Kp, Q_UTh=QU),
            "H17_4e-5": pair_dk(cs_L, Q_def, rate=4e-5, alpha=tm.ALPHA_SIO2_H17, K_ppm=Kp, Q_UTh=QU),
        }

    # 3. Q_CMB(t) & inner-core age
    sens["Q_cmb_histories"] = {}
    for nm, qf in [("const_8TW", linear_Q(8.0, 0.0)),
                   ("const_10TW", linear_Q(10.0, 0.0)),
                   ("const_12TW", linear_Q(12.0, 0.0)),
                   ("const_15TW", linear_Q(15.0, 0.0)),
                   ("const_18TW", linear_Q(18.0, 0.0)),
                   ("lin_11_p2.0", linear_Q(11.0, 2.0)),
                   ("lin_10_p2.9_L22", linear_Q(10.0, 2.9)),
                   ("lin_15_p2.9_L22", linear_Q(15.0, 2.9)),
                   ("coupled_mantle_f5", coupled_mantle_Q(f_visc=5.0))]:
        sens["Q_cmb_histories"][nm] = {
            "Deng24_1e-6": pair_dk(cs_L, qf, rate=1e-6, alpha=tm.alpha_fp(0.12)),
            "Du19_5e-6": pair_dk(cs_L, qf, rate=5e-6, alpha=tm.ALPHA_MGO_REF),
            "H17_4e-5": pair_dk(cs_L, qf, rate=4e-5, alpha=tm.ALPHA_SIO2_H17),
            "H17_F_thermo": pair_dk(cs_L, qf, comp=(0.0, 0.05, 0.03), tp=p_sio2),
        }

    # 4. Ohmic dissipation threshold & dynamo duration window
    sens["ohmic_threshold"] = {}
    for Phi in [0.0, 0.1, 0.2, 0.5, 1.0]:
        sens["ohmic_threshold"][f"Phi_{Phi}TW"] = {
            "Deng24_1e-6": pair_dk(cs_L, Q_def, rate=1e-6, alpha=tm.alpha_fp(0.12), Phi_min=Phi),
            "Du19_5e-6": pair_dk(cs_L, Q_def, rate=5e-6, alpha=tm.ALPHA_MGO_REF, Phi_min=Phi),
            "H17_4e-5": pair_dk(cs_L, Q_def, rate=4e-5, alpha=tm.ALPHA_SIO2_H17, Phi_min=Phi),
        }
    sens["dynamo_window"] = {}
    for tmin in [-3.4, -3.5, -4.0]:
        sens["dynamo_window"][f"{abs(tmin):.1f}Gyr"] = {
            "H17_F_thermo": pair_dk(cs_L, Q_def, comp=(0.0, 0.05, 0.03), tp=p_sio2, t_min=tmin),
            "Du19_5e-6": pair_dk(cs_L, Q_def, rate=5e-6, alpha=tm.ALPHA_MGO_REF, t_min=tmin),
        }

    # 5. Radial conductivity profile k(r)
    sens["k_profile"] = {}
    for kp in ["uniform", "low_cmb", "high_cmb"]:
        cs = ce.build_core_structure(n_r=1001, adiabat_mode="labrosse2015", k_profile=kp)
        sens["k_profile"][kp] = {
            "Du19_5e-6": pair_dk(cs, Q_def, rate=5e-6, alpha=tm.ALPHA_MGO_REF),
            "H17_4e-5": pair_dk(cs, Q_def, rate=4e-5, alpha=tm.ALPHA_SIO2_H17),
        }

    # 6. Latent heat of oxide crystallization at CMB
    sens["latent_heat_ox"] = {
        "L_0": pair_dk(cs_L, Q_def, rate=4e-5, alpha=tm.ALPHA_SIO2_H17, L_ox=0.0),
        "L_4.3MJ_kg_H17": pair_dk(cs_L, Q_def, rate=4e-5, alpha=tm.ALPHA_SIO2_H17, L_ox=4.3e6),
        "L_8.0MJ_kg_upper": pair_dk(cs_L, Q_def, rate=4e-5, alpha=tm.ALPHA_SIO2_H17, L_ox=8.0e6),
    }

    # 7. Transport regime: equilibrium bulk vs partial mixing vs diffusive/barodiffusive trapping
    sens["transport_efficiency"] = {}
    for eff in [1.0, 0.5, 0.25, 0.1, 0.01]:
        sens["transport_efficiency"][f"eff_{eff}"] = {
            "Du19_5e-6": pair_dk(cs_L, Q_def, rate=5e-6, alpha=tm.ALPHA_MGO_REF, eff=eff),
            "H17_4e-5": pair_dk(cs_L, Q_def, rate=4e-5, alpha=tm.ALPHA_SIO2_H17, eff=eff),
        }

    diff_tests = []
    for D in [1e-10, 1e-9, 1e-8]:
        for kP in [0.0, 1.0, 10.0, 16.0]:
            res = ce.solve_diffusive_trapping(D_m2_s=D, t_total_gyr=3.4, r_ox_eq=4e-5, dT_total=400.0,
                                              k_P=kP, n_z=400, n_t=400, eq_init=True, c0=0.05)
            diff_tests.append(res)
    sens["diffusive_barodiffusive_trapping"] = diff_tests

    # Zero-cooling equilibrium sanity check (must be ~0 identically for all k_P!)
    sens["diffusive_dT0_check"] = [
        ce.solve_diffusive_trapping(D_m2_s=1e-9, t_total_gyr=3.4, r_ox_eq=4e-5, dT_total=0.0,
                                    k_P=kP, n_z=400, n_t=400, eq_init=True, c0=0.05)
        for kP in [0.0, 1.0, 10.0, 16.0]
    ]

    # Uniform-IC barodiffusive pumping sensitivity (physically proportional to c0: 0.05 Si/O vs 0.001 Mg)
    diff_unif = []
    for c0_val in [0.05, 0.001]:
        for D in [1e-9, 1e-8]:
            for kP in [0.0, 1.0, 10.0, 16.0]:
                res = ce.solve_diffusive_trapping(D_m2_s=D, t_total_gyr=3.4, r_ox_eq=4e-5, dT_total=400.0,
                                                  k_P=kP, n_z=400, n_t=400, eq_init=False, c0=c0_val)
                diff_unif.append(res)
    sens["diffusive_uniform_ic_sensitivity"] = diff_unif

    # 8. Strictly super-adiabatic / unstratified top criterion: F_o + F_ex >= 0!
    strat_cmp = {}
    for nm, rate, alpha in [("no_exsol", 0.0, 1.11), ("Du19_5e-6", 5e-6, tm.ALPHA_MGO_REF), ("H17_4e-5", 4e-5, tm.ALPHA_SIO2_H17)]:
        _, sim = ce.shoot_T_cmb_init(cs_L, Q_def, comp_init=(0.0, 0.0, 0.03), dt_myr=10.0,
                                     exsol_enabled=(rate > 0), fixed_exsol_rate=rate if rate > 0 else None,
                                     fixed_exsol_alpha=alpha)
        mask = sim["t_gyr"] >= -3.4
        # F_o + F_ex >= 0 => k_CMB <= (Q_cmb + (c_c/alpha_cmb) * F_ex) / Q_ad_tilde
        k_nostrat = (sim["Q_cmb"][mask] + (cs_L["c_c"] / cs_L["alpha_cmb"]) * sim["F_ex"][mask]) / sim["Q_ad_tilde"][mask]
        strat_cmp[nm] = {"k_max_nostrat_WmK": round(float(np.min(k_nostrat)), 2),
                         "t_crit_gyr": round(float(sim["t_gyr"][mask][np.argmin(k_nostrat)]), 2)}
    sens["no_stratification_criterion"] = strat_cmp

    return sens


def run_monte_carlo(cs_L, n_samples: int = 2000, seed: int = 42):
    """
    Section 5: Propagate published thermodynamic parameter uncertainties
    (Hirose 2017 ED Table 1 sigma_a, sigma_c, sigma_eps; Wilson 2023 covariance)
    into T_sat, r_ox, and BOTH rate-only AND onset-aware (3.4 Gyr uninterrupted)
    Delta k_max for H17_F (5 Si, 3 O), FP (1 Mg, 0 Si, 5 O), and W23_liqpyr (1 Mg, 0 Si, 5 O).
    Uses a 2D (rate, T_sat) LUT evaluated by full ODE shooting (verified at N=2000 & 5000).
    """
    rng = np.random.default_rng(seed)
    p_base = tm.build_default_params(sio2_model="hirose2017", mg_phase="fp")
    fit = p_base["wilson2023_fit"]
    Q_fn = linear_Q(11.0, 2.0)

    _, sim_no3 = ce.shoot_T_cmb_init(cs_L, Q_fn, comp_init=(0.0, 0.0, 0.03), dt_myr=10.0, exsol_enabled=False)
    kn3 = ce.solve_k_max(sim_no3, 0.0, -3.4)
    k_no3 = kn3["k_max"]
    T_crit_ref = kn3["T_cmb_crit"]
    T_34_ref = float(np.interp(-3.4, sim_no3["t_gyr"], sim_no3["T_cmb"]))

    rates_grid = np.array([0.0, 1e-6, 5e-6, 1e-5, 2e-5, 3e-5, 4e-5, 6e-5, 8e-5])
    Tsat_grid = np.array([3900.0, 4200.0, 4400.0, 4600.0, 4800.0, 5000.0, 5200.0, 5600.0])
    dk_2d = np.zeros((len(rates_grid), len(Tsat_grid)))
    for i, rr in enumerate(rates_grid):
        if rr == 0.0:
            continue
        for j, Ts in enumerate(Tsat_grid):
            _, s = ce.shoot_T_cmb_init(cs_L, Q_fn, comp_init=(0.0, 0.0, 0.03), dt_myr=10.0,
                                       exsol_enabled=True, fixed_exsol_rate=rr,
                                       fixed_exsol_alpha=tm.ALPHA_SIO2_H17,
                                       fixed_exsol_onset_T=Ts)
            dk_2d[i, j] = ce.solve_k_max(s, 0.0, -3.4)["k_max"] - k_no3

    interp_onset = RegularGridInterpolator((rates_grid, Tsat_grid), dk_2d, bounds_error=False, fill_value=None)

    def sample_mc(N):
        dk_ro = np.zeros(N)
        dk_oa = np.zeros(N)
        r_sio2 = np.zeros(N)
        Tsat_sio2 = np.zeros(N)
        dk_fp = np.zeros(N)
        dk_liq = np.zeros(N)
        r_liq = np.zeros(N)
        cov_w = fit["cov_raw"]
        mu_w = np.array([fit["dmu0_T2"], fit["dmu0_T3"], fit["eps_Mg_O"], fit["eps_Mg_Si"]])
        w_draws = rng.multivariate_normal(mu_w, cov_w, size=N)
        for i in range(N):
            p = dict(p_base)
            p["si_a"] = 1.3 + rng.normal(0, 0.3)
            p["si_b"] = -13500.0 + rng.normal(0, 900.0)
            p["o_a_h17"] = 0.3009 + rng.normal(0, 0.1120)
            p["o_c_h17"] = -36.8332 + rng.normal(0, 5.5957)
            e_oo = -9.16 + rng.normal(0, 4.27)
            e_os = 7.73 + rng.normal(0, 4.53)
            p["eps"] = {("O", "O"): e_oo, ("O", "Si"): e_os, ("Si", "Si"): 0.0,
                        ("Mg", "O"): float(w_draws[i, 2]), ("Mg", "Si"): float(w_draws[i, 3]), ("Mg", "Mg"): 0.0}
            dmu135 = 4.76 + rng.normal(0, 0.06)
            dH135  = 6.27 + rng.normal(0, 0.50)
            g135 = tm.uiff_ln_gamma(0.0, 0.0, 6.0/153.0, p["eps"], 4500.0)
            da1 = tm.KB_EV * 4500.0 * (g135["Mg"] + g135["O"])
            p["dH0_B1"] = dH135 - da1
            p["dS0_B1"] = (dH135 - dmu135) / 4500.0
            gT2 = tm.uiff_ln_gamma(0.0, 0.0, 6.0/153.0, p["eps"], 5500.0)
            da2 = tm.KB_EV * 5500.0 * (gT2["Mg"] + gT2["O"])
            p["dH0_T2"] = (6.47 + rng.normal(0, 0.45)) - da2
            p["dS0_T2"] = (p["dH0_T2"] - float(w_draws[i, 0])) / 5500.0

            p["mg_phase"] = "fp"
            try:
                f_s = tm.first_saturating_phase(0.0, 0.05, 0.03, 135.0, p, T_min=3000.0, T_max=7000.0)
                Tsat_sio2[i] = f_s["T_sat"]
                if np.isfinite(f_s["T_sat"]) and f_s["T_sat"] > T_crit_ref:
                    m0 = np.array([0.0, 0.05, 0.03, 0.92])
                    meq, _ = tm.equilibrate_step(m0, T_crit_ref, 135.0, p)
                    _, info = tm.equilibrate_step(meq, T_crit_ref - 1.0, 135.0, p)
                    rr = float(info["dm_sio2"] / meq.sum())
                    r_sio2[i] = rr
                    r_cl = min(max(rr, 0.0), 8e-5)
                    dk_ro[i] = float(interp_onset((r_cl, 5600.0)))
                    Ts_cl = min(max(f_s["T_sat"], 3900.0), 5600.0)
                    dk_oa[i] = max(0.0, float(interp_onset((r_cl, Ts_cl))))
            except Exception:
                pass
            try:
                m_fp = np.array([0.01, 0.0, 0.05, 0.94])
                meq_f, _ = tm.equilibrate_step(m_fp, T_crit_ref, 135.0, p)
                _, info_f = tm.equilibrate_step(meq_f, T_crit_ref - 1.0, 135.0, p)
                rf = min(max(float(info_f["dm_mg_ox"] / meq_f.sum()), 0.0), 8e-5)
                dk_fp[i] = float(interp_onset((rf, 5600.0)))
            except Exception:
                pass
            p["mg_phase"] = "liq_pyr"
            try:
                m_lq = np.array([0.01, 0.0, 0.05, 0.94])
                meq_l, _ = tm.equilibrate_step(m_lq, T_crit_ref, 135.0, p)
                _, info_l = tm.equilibrate_step(meq_l, T_crit_ref - 1.0, 135.0, p)
                rl = float(info_l["dm_mg_ox"] / meq_l.sum())
                r_liq[i] = rl
                dk_liq[i] = float(interp_onset((min(max(rl, 0.0), 8e-5), 5600.0)))
            except Exception:
                pass
        return dk_ro, dk_oa, r_sio2, Tsat_sio2, dk_fp, dk_liq, r_liq

    def stats(arr):
        a = arr[np.isfinite(arr)]
        return {
            "median": round(float(np.median(a)), 3),
            "p16": round(float(np.percentile(a, 16)), 3),
            "p84": round(float(np.percentile(a, 84)), 3),
            "p05": round(float(np.percentile(a, 5)), 3),
            "p95": round(float(np.percentile(a, 95)), 3),
            "mean": round(float(np.mean(a)), 3),
            "frac_gt0": round(float(np.mean(a > 0)), 4),
            "frac_gt20": round(float(np.mean(a >= 20.0)), 4),
            "frac_gt50": round(float(np.mean(a >= 50.0)), 4),
        }

    # Convergence draws (500, 1000, 2000 [relied], 5000 [finer check])
    dk_ro_2k, dk_oa_2k, r_s_2k, Tsat_2k, dk_f_2k, dk_l_2k, r_l_2k = sample_mc(n_samples)
    dk_ro_5k, dk_oa_5k, _, _, dk_f_5k, dk_l_5k, _ = sample_mc(5000)

    return {
        "n_samples": n_samples,
        "T_crit_ref_K": round(T_crit_ref, 1),
        "T_3.4Gyr_ref_K": round(T_34_ref, 1),
        "rate_to_dkmax_lut": [[float(r), round(float(d), 2)] for r, d in zip(rates_grid, dk_2d[:, -1])],
        "H17_F_SiO2_Tsat_K": stats(Tsat_2k),
        "H17_F_SiO2_rate_per_K": stats(r_s_2k),
        "H17_F_SiO2_dk_max_onset_aware_WmK": stats(dk_oa_2k),
        "H17_F_SiO2_dk_max_rate_only_WmK": stats(dk_ro_2k),
        "onset_aware_N5000_check": stats(dk_oa_5k),
        "rate_only_N5000_check": stats(dk_ro_5k),
        "FP_1Mg_5O_dk_max_WmK": stats(dk_f_2k),
        "FP_1Mg_5O_N5000_check": stats(dk_f_5k),
        "W23_liqpyr_1Mg_5O_rate_per_K": stats(r_l_2k),
        "W23_liqpyr_1Mg_5O_dk_max_WmK": stats(dk_l_2k),
        "W23_liqpyr_N5000_check": stats(dk_l_5k),
    }, (dk_ro_2k, dk_oa_2k, dk_f_2k, dk_l_2k, sample_mc)


def run_convergence_checks():
    """
    Section 6: Explicit numerical convergence tables (including one finer level beyond relied on!):
      1. Radial grid N_r = 201, 501, 1001 (relied), 2001, 4001
      2. ODE time step dt = 20, 10, 5 (relied), 2, 1 Myr (both coupled thermo H17_F AND Fixed_H17_4e-5!)
      3. Diffusion PDE (N_z, N_t) = (100,100), (200,200), (400,400) (relied), (800,800) (k_P=0 & k_P=16)
      4. Nontrivial composition grid spacing N_g = 6, 11 (relied), 21, 41 (liq_pyr, w_Mg=0.2 wt%)
    """
    Q_fn = linear_Q(11.0, 2.0)
    p_sio2 = tm.build_default_params(sio2_model="hirose2017", mg_phase="fp")
    p_liq = tm.build_default_params(sio2_model="hirose2017", mg_phase="liq_pyr")
    rows = []

    # 1. Radial grid convergence
    for nr in [201, 501, 1001, 2001, 4001]:
        cs = ce.build_core_structure(n_r=nr, adiabat_mode="labrosse2015")
        Ek100 = 100.0 * cs["Ek_tilde_full"] / 1e6
        _, s = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=(0.0, 0.0, 0.03), dt_myr=10.0,
                                   exsol_enabled=True, fixed_exsol_rate=4e-5, fixed_exsol_alpha=1.117)
        km = ce.solve_k_max(s, 0.0, -3.4)["k_max"]
        rows.append({"study": "radial_Nr", "param": nr, "relied": int(nr == 1001),
                     "metric_name": "k_max_WmK", "metric_val": round(km, 5),
                     "aux_name": "Ek_k100_MJK", "aux_val": round(Ek100, 5)})

    # 2a. ODE time-step convergence (coupled nonlinear thermo H17_F)
    cs_L = ce.build_core_structure(n_r=1001, adiabat_mode="labrosse2015")
    for dt in [20.0, 10.0, 5.0, 2.0, 1.0]:
        _, s_f = ce.shoot_T_cmb_init(cs_L, Q_fn, comp_init=(0.0, 0.05, 0.03),
                                     thermo_params=p_sio2, dt_myr=dt, exsol_enabled=True,
                                     suppress_initial_dump=True, strict=True)
        km = ce.solve_k_max(s_f, 0.0, -3.4)["k_max"]
        rows.append({"study": "ode_dt_myr_thermo", "param": dt, "relied": int(dt == 5.0),
                     "metric_name": "k_max_WmK", "metric_val": round(km, 5),
                     "aux_name": "icn_age_Gyr", "aux_val": round(s_f["icn_age_gyr"], 5)})

    # 2b. ODE time-step convergence (Fixed_H17_4e-5, verifying zero bracket miss down to 1 Myr!)
    for dt in [20.0, 10.0, 5.0, 2.0, 1.0]:
        _, s_x = ce.shoot_T_cmb_init(cs_L, Q_fn, comp_init=(0.0, 0.0, 0.05),
                                     dt_myr=dt, exsol_enabled=True,
                                     fixed_exsol_rate=4e-5, fixed_exsol_alpha=tm.ALPHA_SIO2_H17,
                                     strict=True)
        km = ce.solve_k_max(s_x, 0.0, -3.4)["k_max"]
        rows.append({"study": "ode_dt_myr_fixed_4e5", "param": dt, "relied": int(dt == 5.0),
                     "metric_name": "k_max_WmK", "metric_val": round(km, 5),
                     "aux_name": "icn_age_Gyr", "aux_val": round(s_x["icn_age_gyr"], 5)})

    # 3. Diffusion PDE convergence (eq_init=True, k_P=0 against Carslaw & Jaeger + k_P=16 check)
    for nz in [100, 200, 400, 800]:
        d = ce.solve_diffusive_trapping(D_m2_s=1e-9, k_P=0.0, n_z=nz, n_t=nz, eq_init=True)
        rows.append({"study": "diff_pde_Nz_Nt", "param": nz, "relied": int(nz == 400),
                     "metric_name": "suppression_cum", "metric_val": round(d["suppression_cum_num"], 7),
                     "aux_name": "rel_err_vs_ana", "aux_val": round(d["rel_err_vs_ana"], 6)})
    for nz in [200, 400, 800]:
        d16 = ce.solve_diffusive_trapping(D_m2_s=1e-8, k_P=16.0, n_z=nz, n_t=nz, eq_init=True)
        rows.append({"study": "diff_pde_kP16_D1e8", "param": nz, "relied": int(nz == 400),
                     "metric_name": "suppression_cum", "metric_val": round(d16["suppression_cum_num"], 7),
                     "aux_name": "H_km", "aux_val": round(d16["H_m"]/1e3, 1)})

    # 4. Nontrivial composition grid spacing convergence (liq_pyr MgO vs H17 SiO2, w_Mg=0.2 wt%)
    for ng in [6, 11, 21, 41]:
        wsis = np.linspace(0.0, 8.0, ng)
        wos = np.linspace(0.5, 8.0, ng)
        n_sio2 = sum(
            1 for wsi in wsis for wo in wos
            if tm.first_saturating_phase(0.002, wsi/100.0, wo/100.0, 135.0, p_liq)["phase"] == "SiO2"
        )
        rows.append({"study": "comp_grid_ng_liqpyr_0.2Mg", "param": ng, "relied": int(ng == 11),
                     "metric_name": "frac_SiO2_first", "metric_val": round(n_sio2 / (ng*ng), 5),
                     "aux_name": "n_cells", "aux_val": ng*ng})

    csv_path = os.path.join(OUT_DIR, "convergence_checks.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    return rows


def make_figures(cs_L, phase_rows, trajs, sens, mc_arrays, mc_stats):
    """Generate 4 polished diagnostic & summary PNG figures from unified run outputs."""
    p_fp = tm.build_default_params(sio2_model="hirose2017", mg_phase="fp")
    p_liq = tm.build_default_params(sio2_model="hirose2017", mg_phase="liq_pyr")
    p_w22 = tm.build_default_params(sio2_model="wilson2022_dft", mg_phase="fp")

    # --- FIG 1 ---
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.4), sharey=True)
    wsis = np.linspace(0.05, 8.5, 60)
    wos = np.linspace(0.3, 8.0, 60)
    SI, OO = np.meshgrid(wsis, wos)

    Z1, T1 = np.zeros_like(SI), np.zeros_like(SI)
    for i in range(SI.shape[0]):
        for j in range(SI.shape[1]):
            res = tm.first_saturating_phase(0.0001, SI[i, j]/100, OO[i, j]/100, 135.0, p_fp, 3400.0, 6000.0)
            Z1[i, j] = 1.0 if res["phase"] == "SiO2" else (2.0 if "Mg" in res["phase"] else 0.0)
            T1[i, j] = res["T_sat"] if np.isfinite(res["T_sat"]) else 3400.0
    axes[0].contourf(SI, OO, Z1, levels=[-0.5, 0.5, 1.5, 2.5], colors=["#e8e8e8", "#5b9bd5", "#ed7d31"], alpha=0.6)
    c1 = axes[0].contour(SI, OO, T1, levels=[3800, 4100, 4500, 4800, 5000, 5300], colors="k", linewidths=0.85)
    axes[0].clabel(c1, fmt="%d K", fontsize=7.5)
    axes[0].set_title("(a) H17 SiO$_2$ vs B1 (Mg,Fe)O (Mg = 0.01 wt%)", fontsize=9.8)

    Z2, T2 = np.zeros_like(SI), np.zeros_like(SI)
    for i in range(SI.shape[0]):
        for j in range(SI.shape[1]):
            res = tm.first_saturating_phase(0.002, SI[i, j]/100, OO[i, j]/100, 135.0, p_liq, 3400.0, 6000.0)
            Z2[i, j] = 1.0 if res["phase"] == "SiO2" else (2.0 if "Mg" in res["phase"] else 0.0)
            T2[i, j] = res["T_sat"] if np.isfinite(res["T_sat"]) else 3400.0
    axes[1].contourf(SI, OO, Z2, levels=[-0.5, 0.5, 1.5, 2.5], colors=["#e8e8e8", "#5b9bd5", "#ed7d31"], alpha=0.6)
    c2 = axes[1].contour(SI, OO, T2, levels=[4500, 4800, 5000, 5200, 5400], colors="k", linewidths=0.85)
    axes[1].clabel(c2, fmt="%d K", fontsize=7.5)
    axes[1].set_title("(b) H17 SiO$_2$ vs liq-pyrolite MgO (Mg = 0.2 wt%)", fontsize=9.8)

    for ax in axes[:2]:
        for lbl, sx, ox in [("S", 2.0, 5.0), ("F", 5.0, 3.0), ("R", 8.5, 3.0), ("W22", 4.3, 1.1)]:
            ax.plot(min(sx, 8.4), ox, "ko", ms=4)
            ax.text(min(sx, 8.4) - (0.75 if sx > 8 else -0.12), ox + 0.14, lbl, fontsize=8, fontweight="bold")
        ax.set_xlabel("Initial Si (wt%)")
        ax.grid(alpha=0.22)

    prows = [r for r in phase_rows if float(r["w_Mg_wt"]) == 1.0]
    g_si = sorted({float(r["w_Si_wt"]) for r in prows})
    g_o = sorted({float(r["w_O_wt"]) for r in prows})
    DK = np.full((len(g_o), len(g_si)), np.nan)
    OK = np.zeros((len(g_o), len(g_si)), dtype=bool)
    for r in prows:
        ii = g_o.index(float(r["w_O_wt"]))
        jj = g_si.index(float(r["w_Si_wt"]))
        if r["shoot_ok_fp"] == 1 and r["shoot_ok_no"] == 1 and r["dk_max_fp_H17_WmK"] != "":
            DK[ii, jj] = float(r["dk_max_fp_H17_WmK"])
            OK[ii, jj] = True
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad(color="#d0d0d0")
    im = axes[2].pcolormesh(g_si, g_o, np.ma.masked_invalid(DK), cmap=cmap, shading="nearest", vmin=0, vmax=130)
    for ii, oy in enumerate(g_o):
        for jj, sx in enumerate(g_si):
            if OK[ii, jj]:
                val = DK[ii, jj]
                axes[2].text(sx, oy, f"{val:.0f}", ha="center", va="center",
                             color="white" if val < 65 else "black", fontsize=7.5, fontweight="bold")
            else:
                axes[2].text(sx, oy, "N/C", ha="center", va="center",
                             color="#800000", fontsize=6.5, fontweight="bold")
    cbar = fig.colorbar(im, ax=axes[2], fraction=0.046, pad=0.03)
    cbar.set_label(r"$\Delta k_{\max}$ (W m$^{-1}$ K$^{-1}$)")
    axes[2].set_xlabel("Initial Si (wt%)")
    axes[2].set_title(r"(c) ODE $\Delta k_{\max}$ (Mg=1.0 wt%, fp+H17 SiO$_2$)", fontsize=9.8)
    axes[0].set_ylabel("Initial O (wt%)")
    axes[0].legend(handles=[Patch(color="#5b9bd5", alpha=0.6, label="SiO$_2$ first"),
                            Patch(color="#ed7d31", alpha=0.6, label="Mg-oxide / fp first"),
                            Patch(color="#e8e8e8", alpha=0.8, label="Unsaturated >3400 K")],
                   fontsize=7.2, loc="lower left")
    fig.suptitle("Phase Saturation Order, Temperatures (135 GPa), and Exact $\\Delta k_{\\max}$ Map (Q$_{CMB}$ = 11+2|t| TW)", fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1_phase_saturation.png"), dpi=160)
    plt.close(fig)

    # --- FIG 2 ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.7))
    Ts = np.linspace(5500.0, 3600.0, 381)
    for lbl, comp, p, col, ls in [
        ("SiO$_2$ H17 (F: 5 Si, 3 O)", (0.0, 0.05, 0.03), p_fp, "#1f77b4", "-"),
        ("SiO$_2$ H17 (S: 2 Si, 5 O)", (0.0, 0.02, 0.05), p_fp, "#1f77b4", "--"),
        ("SiO$_2$ W22 raw DFT (4.3 Si, 1.1 O; T$_{sat}$=3419 K)", (0.0, 0.043, 0.011), p_w22, "#17becf", "-"),
        ("MgO liq-pyr (1 Mg, 5 O)", (0.01, 0.0, 0.05), p_liq, "#ff7f0e", "-"),
        ("B1 (Mg,Fe)O fp (0.2 Mg, 5 O, on-sat)", (0.002, 0.0, 0.05), p_fp, "#d62728", "-"),
    ]:
        tr = tm.cooling_trajectory_exsolution(comp[0], comp[1], comp[2], Ts, 135.0, p)
        r = tr["rate_tot_per_K"].copy()
        r[r <= 1e-12] = np.nan
        ax1.semilogy(Ts, r, color=col, ls=ls, lw=1.8, label=lbl)
    ax1.fill_between([3940, 4060], [0.2e-6, 0.2e-6], [1.0e-6, 1.0e-6], color="#d62728", alpha=0.25, label="Deng24 @4000 K (0.2–1e-6)")
    ax1.fill_between([4940, 5060], [1.4e-6, 1.4e-6], [5.6e-6, 5.6e-6], color="#ff7f0e", alpha=0.28, label="Deng24 @5000 K (1.4–5.6e-6)")
    ax1.axhline(4e-5, color="#1f77b4", ls=":", alpha=0.65, label="H17 avg (4e-5 K$^{-1}$)")
    ax1.annotate("FeO saturation\n(~3768 K, f$_{FeO}$=1)", xy=(3765, 3e-5), xytext=(3890, 2.5e-6),
                 arrowprops=dict(arrowstyle="->", color="#d62728", lw=0.9), fontsize=7.0, color="#a01010")
    ax1.set_xlim(5550, 3550)
    ax1.set_ylim(1e-8, 2e-4)
    ax1.set_xlabel("T$_{CMB}$ (K)")
    ax1.set_ylabel("Exsolution rate d$\\xi_{ox}$/dT$_{CMB}$ (K$^{-1}$)")
    ax1.set_title("(a) Equilibrium Exsolution Rate vs T$_{CMB}$ (135 GPa)")
    ax1.legend(fontsize=6.8, loc="lower left")
    ax1.grid(True, which="both", alpha=0.25)

    dt_eq = sens["diffusive_barodiffusive_trapping"]
    dt_un = sens["diffusive_uniform_ic_sensitivity"]
    for D, col in [(1e-10, "#9467bd"), (1e-9, "#2ca02c"), (1e-8, "#d62728")]:
        sub = [x for x in dt_eq if x["D_m2_s"] == D]
        ax2.semilogy([x["k_P"] for x in sub], [x["suppression_cum_num"] for x in sub],
                     "o-", color=col, lw=1.8, label=f"Eq-IC (pure cooling), D={D:.0e}")
    for D, col in [(1e-9, "#2ca02c"), (1e-8, "#d62728")]:
        sub_u = [x for x in dt_un if x["D_m2_s"] == D and x["c0"] == 0.05]
        ax2.semilogy([x["k_P"] for x in sub_u], [x["suppression_cum_num"] for x in sub_u],
                     "s--", color=col, lw=1.2, alpha=0.6, label=f"Unif-IC (c$_0$=0.05 pump), D={D:.0e}")
    ax2.axhline(1.0, color="k", ls="--", lw=1.2, label="Bulk equilibrium (1.0)")
    ax2.set_xlabel("Barodiffusion parameter $k_P$ (dimensionless)")
    ax2.set_ylabel("Cumulative yield / Bulk equilibrium (3.4 Gyr)")
    ax2.set_title("(b) Diffusive/Barodiffusive Trapping (Eq-IC vs Unif-IC)")
    ax2.legend(fontsize=6.8, loc="lower right")
    ax2.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_exsolution_rates_transport.png"), dpi=160)
    plt.close(fig)

    # --- FIG 3 ---
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))
    colors = {
        "H17_F_SiO2_5Si_3O": ("#1f77b4", "H17 SiO$_2$ (5 Si, 3 O)"),
        "W22_lowO_4.3Si_1.1O": ("#17becf", "W22 SiO$_2$ (4.3 Si, 1.1 O)"),
        "Badro16_MgO_1.5Mg_5O": ("#ff7f0e", "Badro16 MgO (1.5 Mg, 5 O)"),
        "W23_liqpyr_1Mg_5O": ("#2ca02c", "W23 liq-pyr MgO (1 Mg, 5 O)"),
        "FP_1Mg_2Si_5O": ("#d62728", "FP+H17 (1 Mg, 2 Si, 5 O)"),
    }
    for key, (col, lbl) in colors.items():
        if key not in trajs:
            continue
        s_ex, _ = trajs[key]
        t = s_ex["t_gyr"]
        axes[0].plot(t, s_ex["T_cmb"], color=col, lw=1.7, label=lbl)
        axes[1].plot(t, s_ex["r_ic"]/1e3, color=col, lw=1.7, label=lbl)
        E_tot = (s_ex["E_s"] + s_ex["E_r"] + s_ex["E_L"] + s_ex["E_g"] + s_ex["E_ex"]) / 1e6
        axes[2].plot(t, E_tot, color=col, lw=1.7, label=lbl)
    s_no_ref = trajs["H17_F_SiO2_5Si_3O"][1]
    axes[2].plot(s_no_ref["t_gyr"], (s_no_ref["E_s"]+s_no_ref["E_L"]+s_no_ref["E_g"])/1e6, "k--", lw=1.3, label="No exsol (3 wt% O)")
    axes[2].axhline(100.0 * cs_L["Ek_tilde_full"] / 1e6, color="grey", ls=":", lw=1.4, label="E$_k$ (k=100 W/m/K)")
    for ax in axes:
        ax.axvline(-3.4, color="k", ls=":", alpha=0.5)
        ax.set_xlabel("Time (Gyr; 0 = present)")
        ax.grid(alpha=0.25)
    axes[0].set_ylabel("T$_{CMB}$ (K)"); axes[0].set_title("(a) CMB Temperature")
    axes[1].set_ylabel("Inner-core radius (km)"); axes[1].set_title("(b) Inner-core Growth")
    axes[2].set_ylabel("Available entropy (MJ/K)"); axes[2].set_title("(c) Total Dynamo Entropy vs E$_k$")
    axes[2].set_ylim(0, 1800)
    axes[2].legend(fontsize=7.0, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig3_thermal_evolution_entropy.png"), dpi=160)
    plt.close(fig)

    # --- FIG 4 ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 4.7))
    labels = ["$\\gamma$=1.3", "$\\gamma$=1.5\n(ref)", "$\\gamma$=1.7", "Davies15\n$\\alpha$=1e-5",
              "K=250\nppm", "U+Th\n2 TW", "Q=8\nTW", "Q=15\nTW", "$\\Phi$=0.5\nTW", "k(r)\nlow$_{cmb}$", "eff=0.25"]
    dk_h17 = [
        sens["adiabat"]["gamma_1.3"]["H17_4e-5"]["dk"],
        sens["adiabat"]["gamma_1.5_ref"]["H17_4e-5"]["dk"],
        sens["adiabat"]["gamma_1.7"]["H17_4e-5"]["dk"],
        sens["adiabat"]["davies2015_alpha1e-5"]["H17_4e-5"]["dk"],
        sens["radiogenic"]["K_250ppm"]["H17_4e-5"]["dk"],
        sens["radiogenic"]["UTh_2TW_now"]["H17_4e-5"]["dk"],
        sens["Q_cmb_histories"]["const_8TW"]["H17_4e-5"]["dk"],
        sens["Q_cmb_histories"]["const_15TW"]["H17_4e-5"]["dk"],
        sens["ohmic_threshold"]["Phi_0.5TW"]["H17_4e-5"]["dk"],
        sens["k_profile"]["low_cmb"]["H17_4e-5"]["dk"],
        sens["transport_efficiency"]["eff_0.25"]["H17_4e-5"]["dk"],
    ]
    dk_du = [
        sens["adiabat"]["gamma_1.3"]["Du19_5e-6"]["dk"],
        sens["adiabat"]["gamma_1.5_ref"]["Du19_5e-6"]["dk"],
        sens["adiabat"]["gamma_1.7"]["Du19_5e-6"]["dk"],
        sens["adiabat"]["davies2015_alpha1e-5"]["Du19_5e-6"]["dk"],
        sens["radiogenic"]["K_250ppm"]["Du19_5e-6"]["dk"],
        sens["radiogenic"]["UTh_2TW_now"]["Du19_5e-6"]["dk"],
        sens["Q_cmb_histories"]["const_8TW"]["Du19_5e-6"]["dk"],
        sens["Q_cmb_histories"]["const_15TW"]["Du19_5e-6"]["dk"],
        sens["ohmic_threshold"]["Phi_0.5TW"]["Du19_5e-6"]["dk"],
        sens["k_profile"]["low_cmb"]["Du19_5e-6"]["dk"],
        sens["transport_efficiency"]["eff_0.25"]["Du19_5e-6"]["dk"],
    ]
    x = np.arange(len(labels))
    ax1.bar(x - 0.18, dk_h17, width=0.36, color="#1f77b4", label="SiO$_2$ (4e-5 K$^{-1}$, 3 wt% O)")
    ax1.bar(x + 0.18, dk_du, width=0.36, color="#ff7f0e", label="MgO (5e-6 K$^{-1}$, 3 wt% O)")
    ax1.set_xticks(x); ax1.set_xticklabels(labels, fontsize=7.0, rotation=25, ha="right")
    ax1.set_ylabel("$\\Delta k_{\\max}$ (W m$^{-1}$ K$^{-1}$)")
    ax1.set_title("(a) Sensitivity of $\\Delta k_{\\max}$ ($\\geq$3.4 Gyr; active from $t$=-4.5 Gyr)")
    ax1.legend(fontsize=7.6)
    ax1.grid(axis="y", alpha=0.25)

    dk_ro, dk_oa, dk_f, dk_l = mc_arrays
    bins = np.linspace(0, 180, 37)
    ax2.hist(dk_ro, bins=bins, alpha=0.45, color="#1f77b4", density=True,
             label=f"H17 F rate-only (med={mc_stats['H17_F_SiO2_dk_max_rate_only_WmK']['median']:.1f} W/m/K)")
    ax2.hist(dk_oa, bins=bins, alpha=0.65, color="#9467bd", density=True,
             label=f"H17 F onset-aware (med={mc_stats['H17_F_SiO2_dk_max_onset_aware_WmK']['median']:.1f}, P$\\geq$50={mc_stats['H17_F_SiO2_dk_max_onset_aware_WmK']['frac_gt50']*100:.1f}%)")
    ax2.hist(dk_l, bins=np.linspace(0, 30, 31), alpha=0.65, color="#2ca02c", density=True,
             label=f"W23 liq-pyr MgO (med={mc_stats['W23_liqpyr_1Mg_5O_dk_max_WmK']['median']:.1f} W/m/K)")
    ax2.hist(dk_f, bins=np.linspace(0, 30, 31), alpha=0.6, color="#d62728", density=True,
             label=f"B1/fp MgO (med={mc_stats['FP_1Mg_5O_dk_max_WmK']['median']:.1f} W/m/K)")
    ax2.set_xlabel("$\\Delta k_{\\max}$ (W m$^{-1}$ K$^{-1}$)")
    ax2.set_ylabel("Probability density")
    ax2.set_title(f"(b) Propagated Thermodynamic Uncertainty (N={mc_stats['n_samples']})")
    ax2.legend(fontsize=7.0, loc="upper right")
    ax2.set_ylim(0, 0.25)
    ax2.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_delta_kmax_sensitivity.png"), dpi=160)
    plt.close(fig)


def main():
    t0 = time.time()
    print("=== PC-005117: Oxide Exsolution & Early Geodynamo Suite ===")
    cs_L = ce.build_core_structure(n_r=1001, adiabat_mode="labrosse2015")
    cs_D = ce.build_core_structure(n_r=1001, adiabat_mode="davies2015")

    print("[1/6] Benchmarks & thermodynamic harmonization...")
    bench = run_benchmark_table(cs_L, cs_D)
    print(f"  Gibbs-Duhem max err = {bench['gibbs_duhem_max_err']:.2e}, ED Fig 4 rel RMS = {bench['hirose2017_edfig4_rel_rms_pct']}%")
    print(f"  Landeau 2022 static Q=15 TW: thermal={bench['landeau2022_static_benchmark_Q15_Ej0']['thermal_only']['k_max_WmK']}, "
          f"MgO(0.5e-5)={bench['landeau2022_static_benchmark_Q15_Ej0']['mgo_0.5e-5']['k_max_WmK']}, "
          f"SiO2(4e-5)={bench['landeau2022_static_benchmark_Q15_Ej0']['sio2_4e-5']['k_max_WmK']} W/m/K")

    print(f"[2/6] Literature archetype ODE runs...", flush=True)
    archetypes, trajs = run_archetype_suite(cs_L)

    print("[3/6] 3D composition phase grid...", flush=True)
    phase_rows, mgsio3_sens = run_phase_grid(cs_L)
    n_sig = sum(r["sig_ge20_WmK"] for r in phase_rows if r["w_Mg_wt"] == 1.0)
    print(f"  Saved {len(phase_rows)} grid rows; w_Mg=1.0 wt% slice has {n_sig}/36 compositions with Delta k_max >= 20 W/m/K", flush=True)

    print("[4/6] Sensitivity & transport sweeps...", flush=True)
    sens = run_sensitivity_and_transport(cs_L, cs_D)

    print("[5/6] Monte Carlo uncertainty propagation (N=2000 + N=5000 convergence check)...", flush=True)
    mc_stats, (dk_ro, dk_oa, dk_f, dk_l, sample_mc) = run_monte_carlo(cs_L, n_samples=2000, seed=42)
    mc_conv = []
    for nmc in [500, 1000, 2000, 5000]:
        ro_a, oa_a, _, _, _, l_a, _ = sample_mc(nmc)
        mc_conv.append({
            "study": "mc_samples", "param": nmc, "relied": int(nmc == 2000),
            "metric_name": "H17_F_onset_aware_med", "metric_val": round(float(np.median(oa_a)), 2),
            "aux_name": "H17_F_P_ge50_pct", "aux_val": round(100.0 * float(np.mean(oa_a >= 50.0)), 2),
        })
        mc_conv.append({
            "study": "mc_samples_rate_only", "param": nmc, "relied": int(nmc == 2000),
            "metric_name": "H17_F_rate_only_med", "metric_val": round(float(np.median(ro_a)), 2),
            "aux_name": "W23_liqpyr_med", "aux_val": round(float(np.median(l_a)), 2),
        })
    print(f"  MC H17_F rate-only   (N=2000): med={mc_stats['H17_F_SiO2_dk_max_rate_only_WmK']['median']:.1f} "
          f"[{mc_stats['H17_F_SiO2_dk_max_rate_only_WmK']['p16']:.1f}, {mc_stats['H17_F_SiO2_dk_max_rate_only_WmK']['p84']:.1f}] "
          f"(N=5000: {mc_stats['rate_only_N5000_check']['median']:.1f})")
    print(f"  MC H17_F onset-aware (N=2000): med={mc_stats['H17_F_SiO2_dk_max_onset_aware_WmK']['median']:.1f} "
          f"[{mc_stats['H17_F_SiO2_dk_max_onset_aware_WmK']['p16']:.1f}, {mc_stats['H17_F_SiO2_dk_max_onset_aware_WmK']['p84']:.1f}] "
          f"P>=50={mc_stats['H17_F_SiO2_dk_max_onset_aware_WmK']['frac_gt50']:.3f} "
          f"(N=5000: med={mc_stats['onset_aware_N5000_check']['median']:.1f}, P>=50={mc_stats['onset_aware_N5000_check']['frac_gt50']:.3f})")
    print(f"  MC W23 liq-pyr MgO: med={mc_stats['W23_liqpyr_1Mg_5O_dk_max_WmK']['median']:.2f} "
          f"[{mc_stats['W23_liqpyr_1Mg_5O_dk_max_WmK']['p16']:.2f}, {mc_stats['W23_liqpyr_1Mg_5O_dk_max_WmK']['p84']:.2f}] W/m/K")
    print(f"  MC B1/fp MgO: med={mc_stats['FP_1Mg_5O_dk_max_WmK']['median']:.2f} "
          f"[{mc_stats['FP_1Mg_5O_dk_max_WmK']['p16']:.2f}, {mc_stats['FP_1Mg_5O_dk_max_WmK']['p84']:.2f}] W/m/K")

    print("[6/6] Numerical convergence checks & figures...", flush=True)
    conv_rows = run_convergence_checks()
    with open(os.path.join(OUT_DIR, "convergence_checks.csv"), "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(conv_rows[0].keys()))
        w.writerows(mc_conv)
    conv_rows.extend(mc_conv)

    make_figures(cs_L, phase_rows, trajs, sens, (dk_ro, dk_oa, dk_f, dk_l), mc_stats)

    summary = {
        "benchmarks": bench,
        "archetypes": archetypes,
        "mgsio3_sensitivity": mgsio3_sens,
        "sensitivity": sens,
        "monte_carlo": mc_stats,
        "convergence": conv_rows,
        "runtime_s": round(time.time() - t0, 2),
    }
    with open(os.path.join(OUT_DIR, "results_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"=== DONE in {summary['runtime_s']:.1f} s ===")


if __name__ == "__main__":
    main()

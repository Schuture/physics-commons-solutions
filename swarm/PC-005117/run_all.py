"""
run_all.py — Complete reproducible calculation suite for PC-005117:
  Oxide exsolution rate at the top of Earth's core and its contribution
  to the early geodynamo (and exact Delta k_max for >= 3.4 Gyr dynamo).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
      python3 run_all.py
  (Set PC5117_WORKERS=1 for strictly single-core execution; defaults to min(2, cpu_count).)
"""
from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import os
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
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
    Arrhenius viscosity with E_a = 300 kJ/mol.
    """
    T_lm_now = 2320.0
    DT_ref = 4000.0 - T_lm_now  # 1680 K
    Q_ref = 11.0e12 * Q_cmb_scale * (5.0 / f_visc) ** (1.0 / 3.0)
    E_a = 300e3
    R = 8.314462618

    def q_fn(t_gyr, T_cmb):
        T_lm = T_lm_now + 110.0 * (-t_gyr)
        dT = max(T_cmb - T_lm, 50.0)
        visc_ratio = np.exp((E_a / R) * (1.0 / T_lm - 1.0 / T_lm_now))
        return Q_ref * (dT / DT_ref) ** (4.0 / 3.0) * (1.0 / visc_ratio) ** (1.0 / 3.0)

    return q_fn


def run_benchmark_table(cs_L, cs_D):
    """Section 1: Verify core structure & thermodynamic fits against published opened papers."""
    p_fp = tm.build_default_params(o_si_source="hirose2017", sio2_model="hirose2017", mg_phase="fp")
    p_f15 = tm.build_default_params(o_si_source="fischer2015", sio2_model="fischer2015", mg_phase="fp")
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
        dTdt = 15.0 / (P_c + P_ex)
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


def _record_archetype(cs_L, Q_fn, name, comp_pct, pkw, mg_only, fr, fa, fon, v_stoich, exact_drho, dt_myr=5.0):
    comp = tuple(c / 100.0 for c in comp_pct)
    tp = tm.build_default_params(**pkw) if pkw is not None else None
    kw_ex = dict(
        comp_init=comp, thermo_params=tp, dt_myr=dt_myr,
        mg_only_mode=mg_only, exsol_enabled=True,
        fixed_exsol_rate=fr, fixed_exsol_alpha=fa if fa else 1.11,
        fixed_exsol_onset_T=fon, fixed_exsol_stoich=v_stoich,
        fixed_exsol_exact_drho=exact_drho, suppress_initial_dump=True,
    )
    T0_ex, sim_ex = ce.shoot_T_cmb_init(cs_L, Q_fn, strict=True, **kw_ex)

    # Matched no-exsolution baseline starting at exact same initial post-dump composition
    w_start = sim_ex["w"][0]
    comp_no = (float(w_start[0]), float(w_start[1]), float(w_start[2]))
    _, sim_no = ce.shoot_T_cmb_init(
        cs_L, Q_fn, comp_init=comp_no, thermo_params=None,
        dt_myr=dt_myr, exsol_enabled=False, strict=True,
    )

    k_ex_0 = ce.solve_k_max(sim_ex, Phi_min_TW=0.0, t_min_gyr=-3.4)
    k_no_0 = ce.solve_k_max(sim_no, Phi_min_TW=0.0, t_min_gyr=-3.4)
    k_ex_05 = ce.solve_k_max(sim_ex, Phi_min_TW=0.5, t_min_gyr=-3.4)
    k_no_05 = ce.solve_k_max(sim_no, Phi_min_TW=0.5, t_min_gyr=-3.4)

    m_pre = (sim_ex["t_gyr"] >= -3.4) & (sim_ex["t_gyr"] <= -sim_ex["icn_age_gyr"])
    r_pre_mean = float(np.mean(sim_ex["r_ox"][m_pre])) if m_pre.any() else 0.0
    Qex_pre_mean = float(np.mean(sim_ex["Q_ex"][m_pre]) / 1e12) if m_pre.any() else 0.0
    Fex_pre_mean = float(np.mean(sim_ex["F_ex"][m_pre])) if m_pre.any() else 0.0
    Eex_pre_mean = float(np.mean(sim_ex["E_ex"][m_pre]) / 1e6) if m_pre.any() else 0.0

    if tp is not None:
        first_ph = tm.first_saturating_phase(comp[0], comp[1], comp[2], 135.0, tp)
        mode_lbl = "coupled_thermo"
        mass_cons = True
    elif v_stoich is not None:
        first_ph = {"phase": "fixed_stoich", "T_sat": float(fon) if fon < 9000 else np.nan}
        mode_lbl = "imposed_rate_mass_consistent"
        mass_cons = True
    else:
        first_ph = {"phase": "fixed_const_comp", "T_sat": float(fon) if fon < 9000 else np.nan}
        mode_lbl = "hypothetical_const_comp_rate_sensitivity"
        mass_cons = False

    w_fin = sim_ex["w"][-1]
    implied_wt = float(100.0 * fr * (sim_ex["T_cmb"][0] - sim_ex["T_cmb"][-1])) if (fr is not None and v_stoich is None) else None

    rec = {
        "mode": mode_lbl,
        "mass_consistent": mass_cons,
        "comp_wt_pct": list(comp_pct),
        "w_final_wt_pct": [round(float(w_fin[0]*100), 3), round(float(w_fin[1]*100), 3), round(float(w_fin[2]*100), 3)],
        "first_phase": first_ph["phase"],
        "T_sat_K": None if not np.isfinite(first_ph["T_sat"]) else round(first_ph["T_sat"], 0),
        "T_cmb_init_K": round(T0_ex, 1),
        "T_cmb_now_K": round(sim_ex["T_cmb_now"], 1),
        "icn_age_ex_Gyr": round(sim_ex["icn_age_gyr"], 3),
        "icn_age_no_Gyr": round(sim_no["icn_age_gyr"], 3),
        "exsol_age_Gyr": round(sim_ex["exsol_age_gyr"], 3),
        "exhausted_age_Gyr": None if sim_ex["exhausted_age_gyr"] is None else round(sim_ex["exhausted_age_gyr"], 3),
        "initial_dump_wt_pct": round(sim_ex["initial_dump_wt"], 3),
        "cum_sio2_wt_pct": round(sim_ex["cum_sio2_wt"], 3),
        "cum_mg_ox_wt_pct": round(sim_ex["cum_mg_wt"], 3),
        "cum_fixed_ox_wt_pct": round(sim_ex["cum_fixed_ox_wt"], 3),
        "implied_nondepleting_ox_wt_pct": None if implied_wt is None else round(implied_wt, 3),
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
    return rec, (sim_ex, sim_no)


def run_archetype_suite(cs_L):
    """
    Section 2: Canonical literature archetypes & full time-dependent Delta k_max
    reconciling Hirose (2017), Wilson (2022), Badro (2016), Wilson (2023), Du (2019),
    and Deng (2024) on a common coupled thermal evolution ODE (Q_CMB = 11 + 2.0*(-t) TW,
    anchored at r_ic(0) = 1221 km, dt = 5 Myr, labrosse2015 adiabat, Phi_min = 0 TW).

    Separates:
      (a) Coupled thermodynamic stoichiometric runs (15 cases, including FP_1Mg_5O),
      (b) Mass-consistent stoichiometric imposed-rate benchmarks (11 cases, depleting
          m_liq stoichiometrically with automatic halt on reactant exhaustion and exact
          residual-liquid buoyancy matching thermo_model.equilibrate_step), and
      (c) Hypothetical constant-composition (non-depleting) rate-sensitivity benchmarks
          (5 cases, explicitly labeled mass_consistent=False, showing how ignoring light-
          element depletion inflates Delta k_max relative to mass-consistent runs).
    """
    Q_fn = linear_Q(11.0, 2.0)
    dt_myr = 5.0
    v_fp12 = tm.stoich_fp(0.12)

    # (name, comp_wt_pct, pkw, mg_only, fr, fa, fon, v_stoich, exact_drho)
    cases = [
        # --- (a) Coupled thermodynamic stoichiometric runs ---
        ("H17_S_SiO2_2Si_5O",     (0.0, 2.0, 5.0), dict(sio2_model="hirose2017", mg_phase="fp"), False, None, None, 9999, None, False),
        ("H17_F_SiO2_5Si_3O",     (0.0, 5.0, 3.0), dict(sio2_model="hirose2017", mg_phase="fp"), False, None, None, 9999, None, False),
        ("H17_R_SiO2_8.5Si_3O",   (0.0, 8.5, 3.0), dict(sio2_model="hirose2017", mg_phase="fp"), False, None, None, 9999, None, False),
        ("W22_lowO_4.3Si_1.1O",   (0.0, 4.3, 1.1), dict(sio2_model="wilson2022_dft", mg_phase="fp"), False, None, None, 9999, None, False),
        ("W22_hiO_2Si_5O",        (0.0, 2.0, 5.0), dict(sio2_model="wilson2022_dft", mg_phase="fp"), False, None, None, 9999, None, False),
        ("W22_modO_5Si_3O",       (0.0, 5.0, 3.0), dict(sio2_model="wilson2022_dft", mg_phase="fp"), False, None, None, 9999, None, False),
        ("Badro16_MgO_1.5Mg_5O",  (1.5, 0.0, 5.0), dict(sio2_model="hirose2017", mg_phase="badro2016"), False, None, None, 9999, None, False),
        ("W23_liqpyr_1Mg_5O",     (1.0, 0.0, 5.0), dict(sio2_model="hirose2017", mg_phase="liq_pyr"), False, None, None, 9999, None, False),
        ("W23_liqpyr_MgOnly",     (1.0, 0.0, 5.0), dict(sio2_model="hirose2017", mg_phase="liq_pyr"), True,  None, None, 9999, None, False),
        ("W23_B1_1Mg_5O",         (1.0, 0.0, 5.0), dict(sio2_model="hirose2017", mg_phase="b1"), False, None, None, 9999, None, False),
        ("FP_1Mg_5O",             (1.0, 0.0, 5.0), dict(sio2_model="hirose2017", mg_phase="fp"), False, None, None, 9999, None, False),
        ("FP_1Mg_2Si_5O",         (1.0, 2.0, 5.0), dict(sio2_model="hirose2017", mg_phase="fp"), False, None, None, 9999, None, False),
        ("FP_f5_1Mg_2Si_5O",      (1.0, 2.0, 5.0), dict(sio2_model="hirose2017", mg_phase="fp", f_FeO=5.0), False, None, None, 9999, None, False),
        ("FP_1Mg_5Si_3O",         (1.0, 5.0, 3.0), dict(sio2_model="hirose2017", mg_phase="fp"), False, None, None, 9999, None, False),
        ("FP_W22_1Mg_4.3Si_1.1O", (1.0, 4.3, 1.1), dict(sio2_model="wilson2022_dft", mg_phase="fp"), False, None, None, 9999, None, False),
        # --- (b) Mass-consistent stoichiometric imposed-rate benchmarks ---
        ("MC_Deng24_1e-6_1Mg5O",    (1.0, 0.0, 5.0),   None, False, 1.0e-6, tm.alpha_fp(0.12), 9999, v_fp12,       True),
        ("MC_Du19_5e-6_1Mg5O",      (1.0, 0.0, 5.0),   None, False, 5.0e-6, tm.ALPHA_MGO_REF,  9999, tm.V_MGO,     True),
        ("MC_DG21_1.5e-5_1.5Mg5O",  (1.5, 0.0, 5.0),   None, False, 1.5e-5, tm.ALPHA_MGO_REF,  9999, tm.V_MGO,     True),
        ("MC_W22_SiOnly_1.4e-5",    (0.0, 4.3, 1.1),   None, False, 1.4e-5, tm.ALPHA_SI_H17,   9999, tm.V_SI_ONLY, True),
        ("MC_W22_SiOnly_D15a",      (0.0, 4.3, 1.1),   None, False, 1.4e-5, tm.ALPHA_SI_D15,   9999, tm.V_SI_ONLY, True),
        ("MC_W22_SiO2_3e-5_4.3_1.1",(0.0, 4.3, 1.1),   None, False, 3.0e-5, tm.ALPHA_SIO2_H17, 9999, tm.V_SIO2,    True),
        ("MC_H17_4e-5_2Si5O",       (0.0, 2.0, 5.0),   None, False, 4.0e-5, tm.ALPHA_SIO2_H17, 9999, tm.V_SIO2,    True),
        ("MC_H17_4e-5_5Si3O",       (0.0, 5.0, 3.0),   None, False, 4.0e-5, tm.ALPHA_SIO2_H17, 9999, tm.V_SIO2,    True),
        ("MC_H17_4e-5_2Si5O_Ts4700",(0.0, 2.0, 5.0),   None, False, 4.0e-5, tm.ALPHA_SIO2_H17, 4700, tm.V_SIO2,    True),
        ("MC_H17_4e-5_2Si5O_Ts4650",(0.0, 2.0, 5.0),   None, False, 4.0e-5, tm.ALPHA_SIO2_H17, 4650, tm.V_SIO2,    True),
        ("MC_H17_4e-5_2Si5O_Ts4200",(0.0, 2.0, 5.0),   None, False, 4.0e-5, tm.ALPHA_SIO2_H17, 4200, tm.V_SIO2,    True),
    ]

    # --- (c) Hypothetical constant-composition (non-depleting) rate-sensitivity reference ---
    hyp_cases = [
        ("HypConstComp_Deng24_1e-6_5O",   (0.0, 0.0, 5.0), None, False, 1.0e-6, tm.alpha_fp(0.12), 9999, None, False),
        ("HypConstComp_Du19_5e-6_5O",     (0.0, 0.0, 5.0), None, False, 5.0e-6, tm.ALPHA_MGO_REF,  9999, None, False),
        ("HypConstComp_DG21_1.5e-5_5O",   (0.0, 0.0, 5.0), None, False, 1.5e-5, tm.ALPHA_MGO_REF,  9999, None, False),
        ("HypConstComp_H17_4e-5_5O",      (0.0, 0.0, 5.0), None, False, 4.0e-5, tm.ALPHA_SIO2_H17, 9999, None, False),
        ("HypConstComp_H17_4e-5_3O",      (0.0, 0.0, 3.0), None, False, 4.0e-5, tm.ALPHA_SIO2_H17, 9999, None, False),
    ]

    results = {}
    trajs = {}
    print(f"  Running {len(cases)} coupled + mass-consistent archetypes at dt={dt_myr} Myr...", flush=True)
    for row in cases:
        name = row[0]
        rec, pair = _record_archetype(cs_L, Q_fn, *row, dt_myr=dt_myr)
        results[name] = rec
        if name in ("H17_F_SiO2_5Si_3O", "W22_lowO_4.3Si_1.1O", "Badro16_MgO_1.5Mg_5O",
                    "W23_liqpyr_1Mg_5O", "FP_1Mg_2Si_5O", "MC_Deng24_1e-6_1Mg5O", "MC_H17_4e-5_2Si5O"):
            trajs[name] = pair
        print(f"  {name:27s}: k0={rec['k_max_no_Ej0']:5.1f} -> k={rec['k_max_ex_Ej0']:5.1f} "
              f"(dk={rec['dk_max_Ej0']:+6.2f}) ICN={rec['icn_age_ex_Gyr']:.3f}/{rec['icn_age_no_Gyr']:.3f} "
              f"tcrit={rec['t_crit_Ej0_Gyr']:+.2f} ox={rec['cum_fixed_ox_wt_pct'] or rec['cum_sio2_wt_pct']+rec['cum_mg_ox_wt_pct']:.2f}% "
              f"exh={rec['exhausted_age_Gyr']}", flush=True)

    hyp_results = {}
    print(f"  Running {len(hyp_cases)} hypothetical constant-composition rate-sensitivity references...", flush=True)
    for row in hyp_cases:
        name = row[0]
        rec, _ = _record_archetype(cs_L, Q_fn, *row, dt_myr=dt_myr)
        hyp_results[name] = rec
        print(f"  {name:29s}: k0={rec['k_max_no_Ej0']:5.1f} -> k={rec['k_max_ex_Ej0']:5.1f} "
              f"(dk={rec['dk_max_Ej0']:+6.2f}) implied_ox={rec['implied_nondepleting_ox_wt_pct']:.2f}% [NON-DEPLETING]", flush=True)

    return results, hyp_results, trajs


def run_phase_grid(cs_L):
    """Section 3: 3D composition space (w_Mg, w_Si, w_O) -> first phase, T_sat, rate, dk_max."""
    p_fp = tm.build_default_params(sio2_model="hirose2017", mg_phase="fp")
    p_liq = tm.build_default_params(sio2_model="hirose2017", mg_phase="liq_pyr")
    p_w22 = tm.build_default_params(sio2_model="wilson2022_dft", mg_phase="fp")

    w_mgs = [0.0, 0.2, 0.5, 1.0, 2.0]
    w_sis = [0.0, 1.0, 2.0, 4.0, 6.0, 8.0]
    w_os  = [0.5, 1.0, 2.0, 3.0, 5.0, 8.0]
    Q_fn = linear_Q(11.0, 2.0)

    rows = []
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
                    T_g = 5800.0 - 13500.0 * (wo / 100.0)
                    T0_fp, sim_fp = ce.shoot_T_cmb_init(
                        cs_L, Q_fn, comp_init=(wmg/100, wsi/100, wo/100),
                        thermo_params=p_fp, dt_myr=20.0, exsol_enabled=True,
                        suppress_initial_dump=True, T_guess=T_g,
                    )
                    k_fp = ce.solve_k_max(sim_fp, 0.0, -3.4)
                    w0 = sim_fp["w"][0]
                    b_T0_f, s_b = ce.shoot_T_cmb_init(
                        cs_L, Q_fn, comp_init=(float(w0[0]), float(w0[1]), float(w0[2])),
                        thermo_params=None, dt_myr=20.0, exsol_enabled=False, T_guess=T_g,
                    )
                    k_base = ce.solve_k_max(s_b, 0.0, -3.4)["k_max"]
                    ok_fp, ok_no = int(sim_fp["shoot_ok"]), int(s_b["shoot_ok"])
                    T0_fp_val, T0_no_val = round(T0_fp, 1), round(b_T0_f, 1)
                    clamped_fp, clamped_no = int(sim_fp["T_clamped"]), int(s_b["T_clamped"])
                    if ok_fp and ok_no:
                        dk_fp = k_fp["k_max"] - k_base
                        r_ox_crit = k_fp["r_ox_crit"]
                        t_sat_ok = (dk_fp >= 20.0)
                    if wmg == 1.0:
                        _, sim_liq = ce.shoot_T_cmb_init(
                            cs_L, Q_fn, comp_init=(wmg/100, wsi/100, wo/100),
                            thermo_params=p_liq, dt_myr=20.0, exsol_enabled=True,
                            suppress_initial_dump=True, T_guess=T_g,
                        )
                        w0l = sim_liq["w"][0]
                        _, s_bl = ce.shoot_T_cmb_init(
                            cs_L, Q_fn, comp_init=(float(w0l[0]), float(w0l[1]), float(w0l[2])),
                            thermo_params=None, dt_myr=20.0, exsol_enabled=False, T_guess=T_g,
                        )
                        if sim_liq["shoot_ok"] and s_bl["shoot_ok"]:
                            dk_liq = ce.solve_k_max(sim_liq, 0.0, -3.4)["k_max"] - ce.solve_k_max(s_bl, 0.0, -3.4)["k_max"]
                        _, sim_w = ce.shoot_T_cmb_init(
                            cs_L, Q_fn, comp_init=(wmg/100, wsi/100, wo/100),
                            thermo_params=p_w22, dt_myr=20.0, exsol_enabled=True,
                            suppress_initial_dump=True, T_guess=T_g,
                        )
                        w0w = sim_w["w"][0]
                        _, s_bw = ce.shoot_T_cmb_init(
                            cs_L, Q_fn, comp_init=(float(w0w[0]), float(w0w[1]), float(w0w[2])),
                            thermo_params=None, dt_myr=20.0, exsol_enabled=False, T_guess=T_g,
                        )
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
    Section 4: Comprehensive sensitivity sweeps on Delta k_max using mass-consistent
    stoichiometric imposed-rate runs (Deng24 1e-6 on 1 Mg/3 O, Du19 5e-6 on 1 Mg/3 O,
    H17 4e-5 on 5 Si/3 O, exact residual-liquid buoyancy) and coupled H17_F (5 Si/3 O),
    with exact matched starting-composition no-exsolution controls.
    """
    Q_def = linear_Q(11.0, 2.0)
    p_sio2 = tm.build_default_params(sio2_model="hirose2017", mg_phase="fp")
    v_fp12 = tm.stoich_fp(0.12)

    def pair_dk(cs, Q_fn, rate=None, alpha=1.11, comp=(0.0, 0.05, 0.03), tp=None,
                v_stoich=None, exact_drho=True,
                Phi_min=0.0, t_min=-3.4, K_ppm=0.0, Q_UTh=0.0, L_ox=0.0,
                eff=1.0, dt_myr=10.0, mg_only=False):
        _, s_ex = ce.shoot_T_cmb_init(
            cs, Q_fn, comp_init=comp, thermo_params=tp, dt_myr=dt_myr,
            K_ppm=K_ppm, Q_UTh_now_TW=Q_UTh, L_ox_J_kg=L_ox,
            exsol_enabled=True, exsol_efficiency=eff,
            fixed_exsol_rate=rate, fixed_exsol_alpha=alpha,
            fixed_exsol_stoich=v_stoich, fixed_exsol_exact_drho=exact_drho,
            mg_only_mode=mg_only, suppress_initial_dump=True,
            T_ceil=9500.0, T_guess=5250.0,
        )
        w0 = s_ex["w"][0]
        _, s_no = ce.shoot_T_cmb_init(
            cs, Q_fn, comp_init=(float(w0[0]), float(w0[1]), float(w0[2])), dt_myr=dt_myr,
            K_ppm=K_ppm, Q_UTh_now_TW=Q_UTh, exsol_enabled=False,
            T_ceil=9500.0, T_guess=5350.0,
        )
        kn = ce.solve_k_max(s_no, Phi_min, t_min)
        ke = ce.solve_k_max(s_ex, Phi_min, t_min)
        return {
            "k_no": round(kn["k_max"], 2), "k_ex": round(ke["k_max"], 2),
            "dk": round(ke["k_max"] - kn["k_max"], 2),
            "icn_no": round(s_no["icn_age_gyr"], 3), "icn_ex": round(s_ex["icn_age_gyr"], 3),
            "T_crit": round(ke["T_cmb_crit"], 0), "t_crit": round(ke["t_crit_gyr"], 2),
            "cum_ox_wt_pct": round(s_ex["cum_fixed_ox_wt"] if v_stoich is not None else (s_ex["cum_sio2_wt"] + s_ex["cum_mg_wt"]), 3),
            "exhausted_age_Gyr": None if s_ex["exhausted_age_gyr"] is None else round(s_ex["exhausted_age_gyr"], 3),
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
            "Deng24_1e-6": pair_dk(cs, Q_def, rate=1e-6, alpha=tm.alpha_fp(0.12), comp=(0.01, 0.0, 0.03), v_stoich=v_fp12),
            "Du19_5e-6": pair_dk(cs, Q_def, rate=5e-6, alpha=tm.ALPHA_MGO_REF, comp=(0.01, 0.0, 0.03), v_stoich=tm.V_MGO),
            "H17_4e-5": pair_dk(cs, Q_def, rate=4e-5, alpha=tm.ALPHA_SIO2_H17, comp=(0.0, 0.05, 0.03), v_stoich=tm.V_SIO2),
            "H17_F_thermo": pair_dk(cs, Q_def, comp=(0.0, 0.05, 0.03), tp=p_sio2),
        }

    # 2. Radiogenic heating (K, U+Th)
    sens["radiogenic"] = {}
    for nm, Kp, QU in [("none", 0, 0.0), ("K_100ppm", 100, 0.0), ("K_250ppm", 250, 0.0),
                       ("K_500ppm", 500, 0.0), ("UTh_1TW_now", 0, 1.0), ("UTh_2TW_now", 0, 2.0)]:
        sens["radiogenic"][nm] = {
            "Du19_5e-6": pair_dk(cs_L, Q_def, rate=5e-6, alpha=tm.ALPHA_MGO_REF, comp=(0.01, 0.0, 0.03), v_stoich=tm.V_MGO, K_ppm=Kp, Q_UTh=QU),
            "H17_4e-5": pair_dk(cs_L, Q_def, rate=4e-5, alpha=tm.ALPHA_SIO2_H17, comp=(0.0, 0.05, 0.03), v_stoich=tm.V_SIO2, K_ppm=Kp, Q_UTh=QU),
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
            "Deng24_1e-6": pair_dk(cs_L, qf, rate=1e-6, alpha=tm.alpha_fp(0.12), comp=(0.01, 0.0, 0.03), v_stoich=v_fp12),
            "Du19_5e-6": pair_dk(cs_L, qf, rate=5e-6, alpha=tm.ALPHA_MGO_REF, comp=(0.01, 0.0, 0.03), v_stoich=tm.V_MGO),
            "H17_4e-5": pair_dk(cs_L, qf, rate=4e-5, alpha=tm.ALPHA_SIO2_H17, comp=(0.0, 0.05, 0.03), v_stoich=tm.V_SIO2),
            "H17_F_thermo": pair_dk(cs_L, qf, comp=(0.0, 0.05, 0.03), tp=p_sio2),
        }

    # 4. Ohmic dissipation threshold & dynamo duration window
    sens["ohmic_threshold"] = {}
    for Phi in [0.0, 0.1, 0.2, 0.5, 1.0]:
        sens["ohmic_threshold"][f"Phi_{Phi}TW"] = {
            "Deng24_1e-6": pair_dk(cs_L, Q_def, rate=1e-6, alpha=tm.alpha_fp(0.12), comp=(0.01, 0.0, 0.03), v_stoich=v_fp12, Phi_min=Phi),
            "Du19_5e-6": pair_dk(cs_L, Q_def, rate=5e-6, alpha=tm.ALPHA_MGO_REF, comp=(0.01, 0.0, 0.03), v_stoich=tm.V_MGO, Phi_min=Phi),
            "H17_4e-5": pair_dk(cs_L, Q_def, rate=4e-5, alpha=tm.ALPHA_SIO2_H17, comp=(0.0, 0.05, 0.03), v_stoich=tm.V_SIO2, Phi_min=Phi),
        }
    sens["dynamo_window"] = {}
    for tmin in [-3.4, -3.5, -4.0]:
        sens["dynamo_window"][f"{abs(tmin):.1f}Gyr"] = {
            "H17_F_thermo": pair_dk(cs_L, Q_def, comp=(0.0, 0.05, 0.03), tp=p_sio2, t_min=tmin),
            "Du19_5e-6": pair_dk(cs_L, Q_def, rate=5e-6, alpha=tm.ALPHA_MGO_REF, comp=(0.01, 0.0, 0.03), v_stoich=tm.V_MGO, t_min=tmin),
        }

    # 5. Radial conductivity profile k(r)
    sens["k_profile"] = {}
    for kp in ["uniform", "low_cmb", "high_cmb"]:
        cs = ce.build_core_structure(n_r=1001, adiabat_mode="labrosse2015", k_profile=kp)
        sens["k_profile"][kp] = {
            "Du19_5e-6": pair_dk(cs, Q_def, rate=5e-6, alpha=tm.ALPHA_MGO_REF, comp=(0.01, 0.0, 0.03), v_stoich=tm.V_MGO),
            "H17_4e-5": pair_dk(cs, Q_def, rate=4e-5, alpha=tm.ALPHA_SIO2_H17, comp=(0.0, 0.05, 0.03), v_stoich=tm.V_SIO2),
        }

    # 6. Latent heat of oxide crystallization at CMB
    sens["latent_heat_ox"] = {
        "L_0": pair_dk(cs_L, Q_def, rate=4e-5, alpha=tm.ALPHA_SIO2_H17, comp=(0.0, 0.05, 0.03), v_stoich=tm.V_SIO2, L_ox=0.0),
        "L_4.3MJ_kg_H17": pair_dk(cs_L, Q_def, rate=4e-5, alpha=tm.ALPHA_SIO2_H17, comp=(0.0, 0.05, 0.03), v_stoich=tm.V_SIO2, L_ox=4.3e6),
        "L_8.0MJ_kg_upper": pair_dk(cs_L, Q_def, rate=4e-5, alpha=tm.ALPHA_SIO2_H17, comp=(0.0, 0.05, 0.03), v_stoich=tm.V_SIO2, L_ox=8.0e6),
    }

    # 7. Transport regime: equilibrium bulk vs partial mixing vs diffusive/barodiffusive trapping
    sens["transport_efficiency"] = {}
    for eff in [1.0, 0.5, 0.25, 0.1, 0.01]:
        sens["transport_efficiency"][f"eff_{eff}"] = {
            "Du19_5e-6": pair_dk(cs_L, Q_def, rate=5e-6, alpha=tm.ALPHA_MGO_REF, comp=(0.01, 0.0, 0.03), v_stoich=tm.V_MGO, eff=eff),
            "H17_4e-5": pair_dk(cs_L, Q_def, rate=4e-5, alpha=tm.ALPHA_SIO2_H17, comp=(0.0, 0.05, 0.03), v_stoich=tm.V_SIO2, eff=eff),
        }

    diff_tests = []
    for D in [1e-10, 1e-9, 1e-8]:
        for kP in [0.0, 1.0, 10.0, 16.0]:
            res = ce.solve_diffusive_trapping(D_m2_s=D, t_total_gyr=3.4, r_ox_eq=4e-5, dT_total=400.0,
                                              k_P=kP, n_z=400, n_t=400, eq_init=True, c0=0.05)
            diff_tests.append(res)
    sens["diffusive_barodiffusive_trapping"] = diff_tests

    sens["diffusive_dT0_check"] = [
        ce.solve_diffusive_trapping(D_m2_s=1e-9, t_total_gyr=3.4, r_ox_eq=4e-5, dT_total=0.0,
                                    k_P=kP, n_z=400, n_t=400, eq_init=True, c0=0.05)
        for kP in [0.0, 1.0, 10.0, 16.0]
    ]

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
    for nm, rate, alpha, comp, vst in [
        ("no_exsol", 0.0, 1.11, (0.0, 0.05, 0.03), None),
        ("Du19_5e-6", 5e-6, tm.ALPHA_MGO_REF, (0.01, 0.0, 0.03), tm.V_MGO),
        ("H17_4e-5", 4e-5, tm.ALPHA_SIO2_H17, (0.0, 0.05, 0.03), tm.V_SIO2),
    ]:
        _, sim = ce.shoot_T_cmb_init(
            cs_L, Q_def, comp_init=comp, dt_myr=10.0,
            exsol_enabled=(rate > 0), fixed_exsol_rate=rate if rate > 0 else None,
            fixed_exsol_alpha=alpha, fixed_exsol_stoich=vst, fixed_exsol_exact_drho=True,
            T_guess=5250.0,
        )
        mask = sim["t_gyr"] >= -3.4
        k_nostrat = (sim["Q_cmb"][mask] + (cs_L["c_c"] / cs_L["alpha_cmb"]) * sim["F_ex"][mask]) / sim["Q_ad_tilde"][mask]
        strat_cmp[nm] = {"k_max_nostrat_WmK": round(float(np.min(k_nostrat)), 2),
                         "t_crit_gyr": round(float(sim["t_gyr"][mask][np.argmin(k_nostrat)]), 2)}
    sens["no_stratification_criterion"] = strat_cmp

    return sens


# =====================================================================
# Direct Coupled-ODE Monte Carlo Worker (top-level for multiprocessing)
# =====================================================================
_WORKER_CTX = {}


def _init_mc_worker(dt_myr: float):
    cs = ce.build_core_structure(n_r=1001, adiabat_mode="labrosse2015")
    Q_fn = linear_Q(11.0, 2.0)
    p_base = tm.build_default_params(sio2_model="hirose2017", mg_phase="fp")
    _, s_no_h17f = ce.shoot_T_cmb_init(
        cs, Q_fn, comp_init=(0.0, 0.05, 0.03), dt_myr=dt_myr,
        exsol_enabled=False, T_guess=5390.0,
    )
    k_no_h17f = ce.solve_k_max(s_no_h17f, 0.0, -3.4)["k_max"]
    _WORKER_CTX.clear()
    _WORKER_CTX.update(cs=cs, Q_fn=Q_fn, p_base=p_base, k_no_h17f=k_no_h17f, dt_myr=dt_myr)


def _eval_coupled_mc_draw(draw_vec):
    """
    Evaluate ONE thermodynamic parameter draw directly through the FULL COUPLED
    core thermal-entropy ODE solver (with matched post-dump no-exsolution baseline)
    for all 4 archetypes:
      1. H17_F (0 Mg, 5 Si, 3 O; SiO2 precipitation)
      2. W23_liqpyr (1 Mg, 0 Si, 5 O; liquid-pyrolite MgO)
      3. FP_1Mg_5O (1 Mg, 0 Si, 5 O; solid B1 (Mg,Fe)O ferropericlase, f_FeO=1)
      4. W23_B1_1Mg_5O (1 Mg, 0 Si, 5 O; pure solid B1 MgO)
    """
    cs = _WORKER_CTX["cs"]
    Q_fn = _WORKER_CTX["Q_fn"]
    p_base = _WORKER_CTX["p_base"]
    k_no_h17f = _WORKER_CTX["k_no_h17f"]
    dt_myr = _WORKER_CTX["dt_myr"]

    (si_a, si_b, o_a, o_c, e_oo, e_os, dmu0_T2, e_mo, e_ms, dmu135, dH135, dH_T2_raw) = draw_vec

    p = dict(p_base)
    p["si_a"] = float(si_a)
    p["si_b"] = float(si_b)
    p["o_a_h17"] = float(o_a)
    p["o_c_h17"] = float(o_c)
    p["eps"] = {
        ("O", "O"): float(e_oo), ("O", "Si"): float(e_os), ("Si", "Si"): 0.0,
        ("Mg", "O"): float(e_mo), ("Mg", "Si"): float(e_ms), ("Mg", "Mg"): 0.0,
    }
    g135 = tm.uiff_ln_gamma(0.0, 0.0, 6.0 / 153.0, p["eps"], 4500.0)
    da1 = tm.KB_EV * 4500.0 * (g135["Mg"] + g135["O"])
    p["dH0_B1"] = float(dH135) - da1
    p["dS0_B1"] = (float(dH135) - float(dmu135)) / 4500.0
    gT2 = tm.uiff_ln_gamma(0.0, 0.0, 6.0 / 153.0, p["eps"], 5500.0)
    da2 = tm.KB_EV * 5500.0 * (gT2["Mg"] + gT2["O"])
    p["dH0_T2"] = float(dH_T2_raw) - da2
    p["dS0_T2"] = (p["dH0_T2"] - float(dmu0_T2)) / 5500.0

    def run_one(comp, mg_phase, T_g, k_no_cached=None):
        p_loc = dict(p)
        p_loc["mg_phase"] = mg_phase
        _, s_ex = ce.shoot_T_cmb_init(
            cs, Q_fn, comp_init=comp, thermo_params=p_loc, dt_myr=dt_myr,
            exsol_enabled=True, suppress_initial_dump=True, T_guess=T_g,
        )
        if not s_ex["shoot_ok"]:
            return np.nan, np.nan, np.nan, np.nan, 0
        if k_no_cached is not None and s_ex["initial_dump_wt"] <= 1e-6:
            kn = k_no_cached
        else:
            w0 = s_ex["w"][0]
            T_gn = 5800.0 - 13500.0 * float(w0[2])
            _, s_no = ce.shoot_T_cmb_init(
                cs, Q_fn, comp_init=(float(w0[0]), float(w0[1]), float(w0[2])),
                dt_myr=dt_myr, exsol_enabled=False, T_guess=T_gn,
            )
            if not s_no["shoot_ok"]:
                return np.nan, np.nan, np.nan, np.nan, 0
            kn = ce.solve_k_max(s_no, 0.0, -3.4)["k_max"]
        ke = ce.solve_k_max(s_ex, 0.0, -3.4)["k_max"]
        m_pre = (s_ex["t_gyr"] >= -3.4) & (s_ex["t_gyr"] <= -s_ex["icn_age_gyr"])
        r_pre = float(np.mean(s_ex["r_ox"][m_pre])) if m_pre.any() else 0.0
        return float(ke - kn), r_pre, float(s_ex["exsol_age_gyr"]), float(s_ex["cum_sio2_wt"] + s_ex["cum_mg_wt"]), 1

    # 1. H17_F (0 Mg, 5 Si, 3 O): use mg_phase='b1' so Mg-free core precipitates only SiO2
    p_s = dict(p); p_s["mg_phase"] = "b1"
    f_s = tm.first_saturating_phase(0.0, 0.05, 0.03, 135.0, p_s, T_min=3000.0, T_max=7000.0)
    Tsat_h17 = float(f_s["T_sat"]) if np.isfinite(f_s["T_sat"]) else np.nan
    dk_h17, r_h17, onset_h17, _, ok_h17 = run_one((0.0, 0.05, 0.03), "b1", 5410.0, k_no_cached=k_no_h17f)

    # 2. W23_liqpyr (1 Mg, 0 Si, 5 O)
    dk_lp, r_lp, _, _, ok_lp = run_one((0.01, 0.0, 0.05), "liq_pyr", 5152.0)

    # 3. FP_1Mg_5O (1 Mg, 0 Si, 5 O; (Mg,Fe)O ferropericlase, f_FeO=1)
    dk_fp, r_fp, _, cum_fp, ok_fp = run_one((0.01, 0.0, 0.05), "fp", 5185.0)

    # 4. W23_B1_1Mg_5O (1 Mg, 0 Si, 5 O; pure B1 MgO)
    dk_b1, r_b1, _, _, ok_b1 = run_one((0.01, 0.0, 0.05), "b1", 5185.0)

    return (
        dk_h17, r_h17, Tsat_h17, onset_h17, ok_h17,
        dk_lp, r_lp, ok_lp,
        dk_fp, r_fp, cum_fp, ok_fp,
        dk_b1, r_b1, ok_b1,
    )


def _generate_mc_draws(p_base: dict, n_samples: int, seed: int) -> list[tuple]:
    """Generate deterministic per-draw parameter tuples from published uncertainties."""
    rng = np.random.default_rng(seed)
    fit = p_base["wilson2023_fit"]
    cov_w = fit["cov_raw"]
    mu_w = np.array([fit["dmu0_T2"], fit["dmu0_T3"], fit["eps_Mg_O"], fit["eps_Mg_Si"]])
    draws = []
    for _ in range(n_samples):
        w_d = rng.multivariate_normal(mu_w, cov_w)
        si_a = 1.3 + rng.normal(0.0, 0.3)
        si_b = -13500.0 + rng.normal(0.0, 900.0)
        o_a = 0.3009 + rng.normal(0.0, 0.1120)
        o_c = -36.8332 + rng.normal(0.0, 5.5957)
        e_oo = -9.16 + rng.normal(0.0, 4.27)
        e_os = 7.73 + rng.normal(0.0, 4.53)
        dmu135 = 4.76 + rng.normal(0.0, 0.06)
        dH135 = 6.27 + rng.normal(0.0, 0.50)
        dH_T2_raw = 6.47 + rng.normal(0.0, 0.45)
        draws.append((
            float(si_a), float(si_b), float(o_a), float(o_c), float(e_oo), float(e_os),
            float(w_d[0]), float(w_d[2]), float(w_d[3]), float(dmu135), float(dH135), float(dH_T2_raw),
        ))
    return draws


def _nominal_draw(p_base: dict) -> tuple:
    fit = p_base["wilson2023_fit"]
    return (
        1.3, -13500.0, 0.3009, -36.8332, -9.16, 7.73,
        float(fit["dmu0_T2"]), float(fit["eps_Mg_O"]), float(fit["eps_Mg_Si"]),
        4.76, 6.27, 6.47,
    )


def run_monte_carlo(cs_L, n_samples: int = 1000, seed: int = 42, n_workers: int = 2):
    """
    Section 5: Direct coupled-ODE Monte Carlo uncertainty propagation!
    Every single thermodynamic draw is evaluated directly through the full coupled
    1D thermal-entropy ODE solver (shoot_T_cmb_init + matched post-dump no-exsolution
    baseline) at dt = 20 Myr — zero fixed-rate lookup table or surrogate approximation.

    Also performs:
      - Exact nominal-parameter consistency check (MC worker vs coupled archetypes),
      - Direct dt = 20 Myr vs dt = 5 Myr validation across N_val = 40 MC draws, and
      - Sample-size convergence across N = 250, 500, 1000 + bootstrap 95% CIs on medians.
    """
    p_base = tm.build_default_params(sio2_model="hirose2017", mg_phase="fp")
    draws = _generate_mc_draws(p_base, n_samples, seed)

    # 1. Exact nominal-parameter check at dt=20 Myr
    _init_mc_worker(20.0)
    nom_res = _eval_coupled_mc_draw(_nominal_draw(p_base))
    nominal_check = {
        "H17_F_dk_max_WmK": round(nom_res[0], 2),
        "H17_F_Tsat_K": round(nom_res[2], 1),
        "W23_liqpyr_dk_max_WmK": round(nom_res[5], 2),
        "FP_1Mg_5O_dk_max_WmK": round(nom_res[8], 2),
        "W23_B1_1Mg_5O_dk_max_WmK": round(nom_res[12], 2),
    }
    print(f"  Nominal coupled MC check (dt=20 Myr): {nominal_check}", flush=True)

    # 2. Direct coupled ODE evaluation across all N draws
    t0 = time.time()
    if n_workers > 1:
        rows = []
        with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_mc_worker, initargs=(20.0,)) as ex:
            for idx_d, res_d in enumerate(ex.map(_eval_coupled_mc_draw, draws, chunksize=8), 1):
                rows.append(res_d)
                if idx_d % 200 == 0 or idx_d == n_samples:
                    print(f"    MC progress: {idx_d}/{n_samples} draws ({time.time()-t0:.1f} s)", flush=True)
    else:
        rows = []
        for idx_d, d in enumerate(draws, 1):
            rows.append(_eval_coupled_mc_draw(d))
            if idx_d % 200 == 0 or idx_d == n_samples:
                print(f"    MC progress: {idx_d}/{n_samples} draws ({time.time()-t0:.1f} s)", flush=True)
    el_mc = time.time() - t0
    print(f"  Evaluated N={n_samples} direct coupled-ODE draws (4 models each) in {el_mc:.1f} s ({n_workers} workers)", flush=True)

    arr = np.array(rows, dtype=float)
    dk_h17, r_h17, Tsat_h17, onset_h17, ok_h17 = arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3], arr[:, 4]
    dk_lp, r_lp, ok_lp = arr[:, 5], arr[:, 6], arr[:, 7]
    dk_fp, r_fp, cum_fp, ok_fp = arr[:, 8], arr[:, 9], arr[:, 10], arr[:, 11]
    dk_b1, r_b1, ok_b1 = arr[:, 12], arr[:, 13], arr[:, 14]

    # Save per-draw coupled MC results for full auditability
    mc_csv = os.path.join(OUT_DIR, "mc_coupled_draws.csv")
    with open(mc_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "draw", "H17_F_Tsat_K", "H17_F_onset_Gyr", "H17_F_r_preICN", "H17_F_dk_WmK", "H17_F_ok",
            "W23_liqpyr_r_preICN", "W23_liqpyr_dk_WmK", "W23_liqpyr_ok",
            "FP_1Mg_5O_r_preICN", "FP_1Mg_5O_cum_wt", "FP_1Mg_5O_dk_WmK", "FP_1Mg_5O_ok",
            "W23_B1_r_preICN", "W23_B1_dk_WmK", "W23_B1_ok",
        ])
        for idx_r in range(n_samples):
            w.writerow([
                idx_r,
                "" if not np.isfinite(Tsat_h17[idx_r]) else round(float(Tsat_h17[idx_r]), 1),
                "" if not np.isfinite(onset_h17[idx_r]) else round(float(onset_h17[idx_r]), 3),
                "" if not np.isfinite(r_h17[idx_r]) else f"{r_h17[idx_r]:.4e}",
                "" if not np.isfinite(dk_h17[idx_r]) else round(float(dk_h17[idx_r]), 3),
                int(ok_h17[idx_r]),
                "" if not np.isfinite(r_lp[idx_r]) else f"{r_lp[idx_r]:.4e}",
                "" if not np.isfinite(dk_lp[idx_r]) else round(float(dk_lp[idx_r]), 3),
                int(ok_lp[idx_r]),
                "" if not np.isfinite(r_fp[idx_r]) else f"{r_fp[idx_r]:.4e}",
                "" if not np.isfinite(cum_fp[idx_r]) else round(float(cum_fp[idx_r]), 3),
                "" if not np.isfinite(dk_fp[idx_r]) else round(float(dk_fp[idx_r]), 3),
                int(ok_fp[idx_r]),
                "" if not np.isfinite(r_b1[idx_r]) else f"{r_b1[idx_r]:.4e}",
                "" if not np.isfinite(dk_b1[idx_r]) else round(float(dk_b1[idx_r]), 3),
                int(ok_b1[idx_r]),
            ])

    # 3. Validation check: dt = 20 Myr vs dt = 5 Myr on first N_val = 40 draws
    n_val = min(40, n_samples)
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_mc_worker, initargs=(5.0,)) as ex:
            val_rows = list(ex.map(_eval_coupled_mc_draw, draws[:n_val], chunksize=2))
    else:
        _init_mc_worker(5.0)
        val_rows = [_eval_coupled_mc_draw(d) for d in draws[:n_val]]
    varr = np.array(val_rows, dtype=float)

    def val_cmp(a20, a5):
        m = np.isfinite(a20) & np.isfinite(a5)
        diff = a20[m] - a5[m]
        return {
            "n_valid": int(m.sum()),
            "med_dt20": round(float(np.median(a20[m])), 2),
            "med_dt5": round(float(np.median(a5[m])), 2),
            "med_diff_WmK": round(float(np.median(a20[m]) - np.median(a5[m])), 2),
            "mean_abs_diff_WmK": round(float(np.mean(np.abs(diff))), 2),
            "p90_abs_diff_WmK": round(float(np.percentile(np.abs(diff), 90)), 2),
        }

    dt_validation = {
        "n_val": n_val,
        "H17_F": val_cmp(dk_h17[:n_val], varr[:, 0]),
        "W23_liqpyr": val_cmp(dk_lp[:n_val], varr[:, 5]),
        "FP_1Mg_5O": val_cmp(dk_fp[:n_val], varr[:, 8]),
        "W23_B1_1Mg_5O": val_cmp(dk_b1[:n_val], varr[:, 12]),
    }
    print(f"  MC dt=20 vs dt=5 validation (N={n_val}): H17_F med {dt_validation['H17_F']['med_dt20']} vs {dt_validation['H17_F']['med_dt5']} "
          f"(MAD={dt_validation['H17_F']['mean_abs_diff_WmK']}), W23_liqpyr MAD={dt_validation['W23_liqpyr']['mean_abs_diff_WmK']}, "
          f"FP MAD={dt_validation['FP_1Mg_5O']['mean_abs_diff_WmK']}", flush=True)

    def stats(a, is_rate=False):
        v = a[np.isfinite(a)]
        if is_rate:
            return {
                "n_valid": int(len(v)),
                "median": float(np.median(v)),
                "p16": float(np.percentile(v, 16)),
                "p84": float(np.percentile(v, 84)),
                "p05": float(np.percentile(v, 5)),
                "p95": float(np.percentile(v, 95)),
                "mean": float(np.mean(v)),
            }
        # Bootstrap 95% CI on median
        brng = np.random.default_rng(7)
        idx = brng.integers(0, len(v), size=(2000, len(v)))
        bmed = np.median(v[idx], axis=1)
        def r2(x):
            val = round(float(x), 2)
            return 0.0 if val == 0.0 else val
        return {
            "n_valid": int(len(v)),
            "median": r2(np.median(v)),
            "median_ci95": [r2(np.percentile(bmed, 2.5)), r2(np.percentile(bmed, 97.5))],
            "p16": r2(np.percentile(v, 16)),
            "p84": r2(np.percentile(v, 84)),
            "p05": r2(np.percentile(v, 5)),
            "p95": r2(np.percentile(v, 95)),
            "mean": r2(np.mean(v)),
            "frac_gt0": round(float(np.mean(v > 0.0)), 4),
            "frac_gt20": round(float(np.mean(v >= 20.0)), 4),
            "frac_gt50": round(float(np.mean(v >= 50.0)), 4),
        }

    # Prefix convergence table (250, 500, 1000)
    mc_conv_rows = []
    for n_sub in [250, 500, n_samples]:
        if n_sub > n_samples:
            continue
        vh = dk_h17[:n_sub][np.isfinite(dk_h17[:n_sub])]
        vl = dk_lp[:n_sub][np.isfinite(dk_lp[:n_sub])]
        vf = dk_fp[:n_sub][np.isfinite(dk_fp[:n_sub])]
        mc_conv_rows.append({
            "study": "mc_coupled_H17_F", "param": n_sub, "relied": int(n_sub == n_samples),
            "metric_name": "median_dk_WmK", "metric_val": round(float(np.median(vh)), 2),
            "aux_name": "P_ge50_pct", "aux_val": round(100.0 * float(np.mean(vh >= 50.0)), 2),
        })
        mc_conv_rows.append({
            "study": "mc_coupled_MgO_fp", "param": n_sub, "relied": int(n_sub == n_samples),
            "metric_name": "W23_liqpyr_med_WmK", "metric_val": round(float(np.median(vl)), 2),
            "aux_name": "FP_1Mg_5O_med_WmK", "aux_val": round(float(np.median(vf)), 2),
        })

    h17_ok_mask = np.isfinite(dk_h17)
    frac_onset_ge34 = float(np.mean(onset_h17[h17_ok_mask] >= 3.4))
    fp_ok_mask = np.isfinite(dk_fp)
    frac_feo_sat = float(np.mean(cum_fp[fp_ok_mask] > 0.5))

    mc_stats = {
        "method": "direct_coupled_ode",
        "dt_myr": 20.0,
        "n_samples": n_samples,
        "seed": seed,
        "runtime_s": round(el_mc, 2),
        "shoot_ok_counts": {
            "H17_F": int(ok_h17.sum()),
            "W23_liqpyr": int(ok_lp.sum()),
            "FP_1Mg_5O": int(ok_fp.sum()),
            "W23_B1_1Mg_5O": int(ok_b1.sum()),
        },
        "nominal_coupled_check": nominal_check,
        "dt20_vs_dt5_validation": dt_validation,
        "H17_F_SiO2_Tsat_K": stats(Tsat_h17),
        "H17_F_SiO2_frac_onset_ge_3.4Gyr": round(frac_onset_ge34, 4),
        "H17_F_SiO2_rate_preICN_per_K": stats(r_h17, is_rate=True),
        "H17_F_SiO2_dk_max_WmK": stats(dk_h17),
        "W23_liqpyr_1Mg_5O_rate_preICN_per_K": stats(r_lp, is_rate=True),
        "W23_liqpyr_1Mg_5O_dk_max_WmK": stats(dk_lp),
        "FP_1Mg_5O_rate_preICN_per_K": stats(r_fp, is_rate=True),
        "FP_1Mg_5O_frac_FeO_bulk_sat": round(frac_feo_sat, 4),
        "FP_1Mg_5O_dk_max_WmK": stats(dk_fp),
        "W23_B1_1Mg_5O_rate_preICN_per_K": stats(r_b1, is_rate=True),
        "W23_B1_1Mg_5O_dk_max_WmK": stats(dk_b1),
    }

    mc_arrays = {
        "H17_F": dk_h17[np.isfinite(dk_h17)],
        "W23_liqpyr": dk_lp[np.isfinite(dk_lp)],
        "FP_1Mg_5O": dk_fp[np.isfinite(dk_fp)],
        "W23_B1_1Mg_5O": dk_b1[np.isfinite(dk_b1)],
    }
    return mc_stats, mc_arrays, mc_conv_rows


def run_convergence_checks():
    """
    Section 6: Explicit numerical convergence tables (including one finer level beyond relied on!):
      1. Radial grid N_r = 201, 501, 1001 (relied), 2001, 4001 (mass-consistent MC_H17_4e-5_5Si3O)
      2. ODE time step dt = 20, 10, 5 (relied), 2, 1 Myr (coupled thermo H17_F AND mass-consistent MC_H17_4e-5_2Si5O)
      3. Diffusion PDE (N_z, N_t) = (100,100), (200,200), (400,400) (relied), (800,800) (k_P=0 & k_P=16)
      4. Nontrivial composition grid spacing N_g = 6, 11 (relied), 21, 41 (liq_pyr, w_Mg=0.2 wt%)
    """
    Q_fn = linear_Q(11.0, 2.0)
    p_sio2 = tm.build_default_params(sio2_model="hirose2017", mg_phase="fp")
    p_liq = tm.build_default_params(sio2_model="hirose2017", mg_phase="liq_pyr")
    rows = []

    # 1. Radial grid convergence (mass-consistent 5 Si, 3 O, 4e-5 K^-1)
    for nr in [201, 501, 1001, 2001, 4001]:
        cs = ce.build_core_structure(n_r=nr, adiabat_mode="labrosse2015")
        Ek100 = 100.0 * cs["Ek_tilde_full"] / 1e6
        _, s = ce.shoot_T_cmb_init(
            cs, Q_fn, comp_init=(0.0, 0.05, 0.03), dt_myr=10.0,
            exsol_enabled=True, fixed_exsol_rate=4e-5, fixed_exsol_alpha=tm.ALPHA_SIO2_H17,
            fixed_exsol_stoich=tm.V_SIO2, fixed_exsol_exact_drho=True, T_guess=5150.0,
        )
        km = ce.solve_k_max(s, 0.0, -3.4)["k_max"]
        rows.append({"study": "radial_Nr", "param": nr, "relied": int(nr == 1001),
                     "metric_name": "k_max_WmK", "metric_val": round(km, 5),
                     "aux_name": "Ek_k100_MJK", "aux_val": round(Ek100, 5)})

    # 2a. ODE time-step convergence (coupled nonlinear thermo H17_F)
    cs_L = ce.build_core_structure(n_r=1001, adiabat_mode="labrosse2015")
    for dt in [20.0, 10.0, 5.0, 2.0, 1.0]:
        _, s_f = ce.shoot_T_cmb_init(
            cs_L, Q_fn, comp_init=(0.0, 0.05, 0.03),
            thermo_params=p_sio2, dt_myr=dt, exsol_enabled=True,
            suppress_initial_dump=True, strict=True, T_guess=5410.0,
        )
        km = ce.solve_k_max(s_f, 0.0, -3.4)["k_max"]
        rows.append({"study": "ode_dt_myr_thermo", "param": dt, "relied": int(dt == 5.0),
                     "metric_name": "k_max_WmK", "metric_val": round(km, 5),
                     "aux_name": "icn_age_Gyr", "aux_val": round(s_f["icn_age_gyr"], 5)})

    # 2b. ODE time-step convergence (mass-consistent MC_H17_4e-5_2Si5O)
    for dt in [20.0, 10.0, 5.0, 2.0, 1.0]:
        _, s_x = ce.shoot_T_cmb_init(
            cs_L, Q_fn, comp_init=(0.0, 0.02, 0.05), dt_myr=dt,
            exsol_enabled=True, fixed_exsol_rate=4e-5, fixed_exsol_alpha=tm.ALPHA_SIO2_H17,
            fixed_exsol_stoich=tm.V_SIO2, fixed_exsol_exact_drho=True,
            strict=True, T_guess=5030.0,
        )
        km = ce.solve_k_max(s_x, 0.0, -3.4)["k_max"]
        rows.append({"study": "ode_dt_myr_mc_4e5_2Si5O", "param": dt, "relied": int(dt == 5.0),
                     "metric_name": "k_max_WmK", "metric_val": round(km, 5),
                     "aux_name": "icn_age_Gyr", "aux_val": round(s_x["icn_age_gyr"], 5)})

    # 3. Diffusion PDE convergence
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

    # 4. Composition grid spacing convergence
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
    axes[2].plot(s_no_ref["t_gyr"], (s_no_ref["E_s"]+s_no_ref["E_L"]+s_no_ref["E_g"])/1e6, "k--", lw=1.3, label="No exsol (5 Si, 3 O)")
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

    # --- FIG 4 (Revised: mass-consistent sensitivities + direct coupled-ODE MC) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 4.9))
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
    ax1.bar(x - 0.18, dk_h17, width=0.36, color="#1f77b4", label="Mass-cons. SiO$_2$ (4e-5 K$^{-1}$; 5 Si, 3 O)")
    ax1.bar(x + 0.18, dk_du, width=0.36, color="#ff7f0e", label="Mass-cons. MgO (5e-6 K$^{-1}$; 1 Mg, 3 O)")
    ax1.set_xticks(x); ax1.set_xticklabels(labels, fontsize=7.0, rotation=25, ha="right")
    ax1.set_ylabel("$\\Delta k_{\\max}$ (W m$^{-1}$ K$^{-1}$)")
    ax1.set_title("(a) What-If Imposed-Rate Sensitivities (Mass-Cons., $\\geq$3.4 Gyr)")
    ax1.legend(fontsize=7.4)
    ax1.grid(axis="y", alpha=0.25)

    # Panel (b): Direct coupled-ODE Monte Carlo (H17_F main + inset for MgO/fp!)
    a_h17 = mc_arrays["H17_F"]
    a_lp  = mc_arrays["W23_liqpyr"]
    a_fp  = mc_arrays["FP_1Mg_5O"]
    a_b1  = mc_arrays["W23_B1_1Mg_5O"]
    nom = mc_stats["nominal_coupled_check"]
    s_h = mc_stats["H17_F_SiO2_dk_max_WmK"]
    s_l = mc_stats["W23_liqpyr_1Mg_5O_dk_max_WmK"]
    s_f = mc_stats["FP_1Mg_5O_dk_max_WmK"]
    s_b = mc_stats["W23_B1_1Mg_5O_dk_max_WmK"]

    bins_h = np.linspace(-10, 110, 49)
    p16_h = 0.0 if abs(s_h["p16"]) < 0.05 else s_h["p16"]
    ax2.hist(a_h17, bins=bins_h, alpha=0.65, color="#1f77b4", density=True,
             label=f"H17 F SiO$_2$ (5 Si, 3 O): med={s_h['median']:.1f} [{p16_h:.1f}, {s_h['p84']:.1f}], P$\\geq$50={s_h['frac_gt50']*100:.1f}%")
    ax2.axvline(nom["H17_F_dk_max_WmK"], color="#0b3c6f", ls="--", lw=1.4,
                label=f"H17 F nominal coupled ({nom['H17_F_dk_max_WmK']:.1f} W/m/K)")
    ax2.set_xlim(-10, 110)
    ax2.set_ylim(0, 0.105)
    ax2.set_xlabel("$\\Delta k_{\\max}$ (W m$^{-1}$ K$^{-1}$)")
    ax2.set_ylabel("Probability density")
    ax2.set_title(f"(b) Direct Coupled-ODE Monte Carlo (N={mc_stats['n_samples']})")
    ax2.legend(fontsize=6.9, loc="upper left")
    ax2.grid(alpha=0.25)

    # Zoomed inset for MgO / ferropericlase coupled-ODE posteriors
    ax_in = ax2.inset_axes([0.38, 0.34, 0.59, 0.44])
    bins_m = np.linspace(-4, 14, 37)
    ax_in.hist(a_lp, bins=bins_m, alpha=0.60, color="#2ca02c", density=True,
               label=f"W23 liq-pyr: {s_l['median']:.1f} [{s_l['p16']:.1f}, {s_l['p84']:.1f}]")
    ax_in.hist(a_fp, bins=bins_m, alpha=0.55, color="#d62728", density=True,
               label=f"(Mg,Fe)O fp: {s_f['median']:.1f} [{s_f['p16']:.1f}, {s_f['p84']:.1f}]")
    ax_in.hist(a_b1, bins=bins_m, alpha=0.45, color="#ff7f0e", density=True,
               label=f"W23 B1 MgO: {s_b['median']:.1f} [{s_b['p16']:.1f}, {s_b['p84']:.1f}]")
    ax_in.axvline(nom["W23_liqpyr_dk_max_WmK"], color="#145a14", ls="--", lw=1.1)
    ax_in.axvline(nom["FP_1Mg_5O_dk_max_WmK"], color="#8b0000", ls=":", lw=1.1)
    ax_in.set_xlim(-3, 14)
    ax_in.set_xlabel("$\\Delta k_{\\max}$ (W m$^{-1}$ K$^{-1}$)", fontsize=7.0)
    ax_in.set_title("MgO / fp (1 Mg, 5 O; dashed=nominal)", fontsize=7.3)
    ax_in.tick_params(labelsize=6.8)
    ax_in.legend(fontsize=6.2, loc="upper right")
    ax_in.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_delta_kmax_sensitivity.png"), dpi=160)
    plt.close(fig)


def main():
    t0 = time.time()
    n_workers = min(2, max(1, int(os.environ.get("PC5117_WORKERS", "2"))))
    print(f"=== PC-005117: Oxide Exsolution & Early Geodynamo Suite (workers={n_workers}) ===", flush=True)
    cs_L = ce.build_core_structure(n_r=1001, adiabat_mode="labrosse2015")
    cs_D = ce.build_core_structure(n_r=1001, adiabat_mode="davies2015")

    print("[1/6] Benchmarks & thermodynamic harmonization...", flush=True)
    bench = run_benchmark_table(cs_L, cs_D)
    print(f"  Gibbs-Duhem max err = {bench['gibbs_duhem_max_err']:.2e}, ED Fig 4 rel RMS = {bench['hirose2017_edfig4_rel_rms_pct']}%", flush=True)

    print("[2/6] Literature archetype + mass-consistent imposed-rate ODE runs...", flush=True)
    archetypes, hyp_rate_sens, trajs = run_archetype_suite(cs_L)

    print("[3/6] 3D composition phase grid...", flush=True)
    phase_rows, mgsio3_sens = run_phase_grid(cs_L)
    n_sig = sum(r["sig_ge20_WmK"] for r in phase_rows if r["w_Mg_wt"] == 1.0)
    print(f"  Saved {len(phase_rows)} grid rows; w_Mg=1.0 wt% slice has {n_sig}/36 compositions with Delta k_max >= 20 W/m/K", flush=True)

    print("[4/6] Mass-consistent sensitivity & transport sweeps...", flush=True)
    sens = run_sensitivity_and_transport(cs_L, cs_D)

    print("[5/6] Direct coupled-ODE Monte Carlo uncertainty propagation (N=1000 + dt=5 validation)...", flush=True)
    mc_stats, mc_arrays, mc_conv = run_monte_carlo(cs_L, n_samples=1000, seed=42, n_workers=n_workers)
    for lbl, key in [
        ("H17_F SiO2 (5 Si, 3 O)", "H17_F_SiO2_dk_max_WmK"),
        ("W23 liq-pyr MgO (1 Mg, 5 O)", "W23_liqpyr_1Mg_5O_dk_max_WmK"),
        ("FP (Mg,Fe)O (1 Mg, 5 O)", "FP_1Mg_5O_dk_max_WmK"),
        ("W23 B1 MgO (1 Mg, 5 O)", "W23_B1_1Mg_5O_dk_max_WmK"),
    ]:
        s = mc_stats[key]
        print(f"  MC {lbl:28s}: med={s['median']:.2f} (95%CI {s['median_ci95']}) "
              f"[{s['p16']:.2f}, {s['p84']:.2f}] (p05-p95: [{s['p05']:.2f}, {s['p95']:.2f}]) "
              f"P>=20={s['frac_gt20']*100:.1f}% P>=50={s['frac_gt50']*100:.1f}%", flush=True)

    print("[6/6] Numerical convergence checks & figures...", flush=True)
    conv_rows = run_convergence_checks()
    with open(os.path.join(OUT_DIR, "convergence_checks.csv"), "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(conv_rows[0].keys()))
        w.writerows(mc_conv)
    conv_rows.extend(mc_conv)

    make_figures(cs_L, phase_rows, trajs, sens, mc_arrays, mc_stats)

    summary = {
        "benchmarks": bench,
        "archetypes": archetypes,
        "hypothetical_const_comp_rate_sensitivity": hyp_rate_sens,
        "mgsio3_sensitivity": mgsio3_sens,
        "sensitivity": sens,
        "monte_carlo": mc_stats,
        "convergence": conv_rows,
        "runtime_s": round(time.time() - t0, 2),
    }
    with open(os.path.join(OUT_DIR, "results_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"=== DONE in {summary['runtime_s']:.1f} s ===", flush=True)


if __name__ == "__main__":
    main()

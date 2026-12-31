"""Reproducible end-to-end driver for PC-015422.

Generates all benchmark verifications, convergence tables, non-ideal MHD streamline maps,
parameter sweeps, critical open-poloidal field thresholds B_{p,crit}, geometric comparisons,
toroidal magnetic-tower bounds, energy-budget comparisons, boundary-layer radius (R_BL)
floor/threshold sweeps, and microphysics sensitivity tables into results.json and compact CSV tables.

Run: python3 run_all.py
Expected runtime: ~60-120 s on 1 CPU core.
"""
from __future__ import annotations

import csv
import json
import os
import sys
import time
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import eos_vapor
import ionization_nimhd as ion
import weber_davis as wd
import disk_wind_evolution as dwe


def save_csv(path: str, rows: list[dict]) -> None:
    if not rows:
        return
    keys: list[str] = []
    seen: set[str] = set()
    for r in rows:
        for k in r.keys():
            if k not in seen:
                keys.append(k)
                seen.add(k)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if isinstance(r.get(k, ""), (dict, list)) else r.get(k, "")) for k in keys})


def run_benchmarks() -> dict:
    res: dict = {}

    # 1. Pahlevan+2026 (arXiv:2603.05322) Table C2 rotating-disk Parker limit
    a_iso = 1320.0
    pah = []
    for G_idx, rc_pub, v0_pub, M0_pub in [
        (1.192, 273.0, 0.67, 4e-5),
        (1.182, 136.0, 5.23, 4e-3),
        (1.172, 88.0, 15.8, 0.011),
    ]:
        pk = wd.solve_parker_exact(G_idx, G_idx / 11.95, j0_over_jK0=1.0)
        v0_ms = pk["u0_vK0"] * a_iso * np.sqrt(11.95)
        pah.append({
            "G": G_idx, "rc_RE_calc": round(pk["rc_r0"] * 3.0, 2), "rc_RE_pub": rc_pub,
            "v0_ms_calc": round(v0_ms, 3), "v0_ms_pub": v0_pub,
            "M0_iso_calc": round(v0_ms / a_iso, 5), "M0_iso_pub": M0_pub,
        })
    res["pahlevan2026_tableC2"] = pah

    # 2. Weber & Davis (1967) isothermal solar wind + invariant & ODE verification
    G_N, M_sun, R_sun = 6.67430e-8, 1.989e33, 6.96e10
    vK_s = np.sqrt(G_N * M_sun / R_sun)
    f_s = 2.7e-6 * R_sun / vK_s
    a_iso_s = np.sqrt(ion.K_B * 1.5e6 / (0.6 * ion.M_P))
    th_s = (a_iso_s / vK_s) ** 2
    sig_s = (2.0**2 / (4.0 * np.pi * 1.7e-16)) / vK_s**2
    sol_s = wd.solve_weber_davis(1.0, 2.0, f_s, th_s, sig_s)
    tr_s = wd.trace_streamline(sol_s, np.geomspace(1.0, 215.0, 200))
    ode_s = wd.verify_ode_cross_check(sol_s)
    res["weber_davis_solar"] = {
        "r_s_Rsun": sol_s["rs_r0"], "r_A_Rsun": sol_s["rA_r0"], "r_f_Rsun": sol_s["rf_r0"],
        "u0_kms": sol_s["u0_vK0"] * vK_s / 1e5, "u_1AU_kms": float(tr_s["u_vK0"][-1] * vK_s / 1e5),
        "err_L": float(tr_s["err_L"]), "err_OmF": float(tr_s["err_OmF"]),
        "err_k": float(tr_s["err_k"]), "err_H": float(tr_s["err_H"]),
        "ode_cross_check_rel_err": ode_s,
    }

    # 3. Parker limit (B -> 0) and rigid-field Michel limit (B -> inf)
    pk_ref = wd.solve_parker_exact(1.15, 0.25, 0.0)
    wd_pk = wd.solve_weber_davis(1.15, 2.0, 1e-4, 0.25, 0.1)
    res["parker_limit_check"] = {
        "u0_parker": pk_ref["u0_vK0"], "u0_wd_sig01": wd_pk["u0_vK0"],
        "rel_diff_u0": abs(wd_pk["u0_vK0"] - pk_ref["u0_vK0"]) / pk_ref["u0_vK0"],
    }

    th_bl = 1.15 * ion.K_B * 6000.0 / (28.0 * ion.M_P * dwe.V_K_RE**2)
    rig = wd.solve_rigid_field_wind(1.15, 2.0, 0.65, th_bl)
    michel_rows = []
    for sig in [0.1, 1.0, 10.0, 100.0, 1e4]:
        s = wd.solve_weber_davis(1.15, 2.0, 0.65, th_bl, sig)
        michel_rows.append({
            "sigma0": sig, "r_s": s["rs_r0"], "r_A": s["rA_r0"], "r_f": s["rf_r0"],
            "u0_vK0": s["u0_vK0"], "u0_rigid": rig["u0_vK0"],
            "v_inf_vK0": s["v_inf_vK0"], "v_M_vK0": s["v_M_vK0"],
        })
    res["rigid_and_michel_limit"] = michel_rows

    # 4. Gammie+2016 Eqs. (27)-(28) exact similarity disk limit
    sc_g = {"L_tot_LEM": 1.0, "M_D0_ML": 5.0, "r_D0_RE": 3.0, "R_BL_RE": 1.0, "I_frac": 0.3308}
    Om0 = np.sqrt(dwe.G_N * dwe.M_E / (3.0 * dwe.R_E) ** 3)
    t0_s = 1.0 / (3.0 * 0.05 * 0.5**2 * Om0)
    t_end = 160.0 * dwe.SEC_HR
    rD_ex = 3.0 * (1.0 + t_end / t0_s) ** (2.0 / 3.0)
    MD_ex = 5.0 * (1.0 + t_end / t0_s) ** (-1.0 / 3.0)
    ev_g = dwe.evolve_disk_with_wind(sc_g, 0.0, alpha=0.05, h_disk=0.5, l_in_mode="zero",
                                     t_max_hr=160.0, max_step_hr=0.5, zero_wind=True)
    res["gammie2016_similarity"] = {
        "rD_exact": rD_ex, "rD_rk4": ev_g["r_D_end_RE"],
        "rel_err_rD": abs(ev_g["r_D_end_RE"] - rD_ex) / rD_ex,
        "MD_exact": MD_ex, "MD_rk4": ev_g["M_D_end_ML"],
        "rel_err_MD": abs(ev_g["M_D_end_ML"] - MD_ex) / MD_ex,
    }

    # 5. Gammie+2016 Eq. (24) pure-atomic Saha Re_M = 10^4 check + molecular/Born-SiO shift
    g24_rows = []
    for x in [1.0, 2.0, 4.0, 8.0]:
        Om = np.sqrt(dwe.G_N * dwe.M_E / (x * dwe.R_E) ** 3)
        for rho in [1e-6, 1e-4, 1e-3]:
            T_g = 5000.0 * ion.gammie2016_eq24_T5(rho, x)
            def rem(T_val: float, mode: str, sig: str = "atom") -> float:
                st = ion.compute_plasma_state(rho, T_val, mode=mode, sigma_en_atom=1e-15,
                                              sigma_sio_mode=sig, coulomb_log=4.0)
                return np.log10(max((ion.K_B * T_val / (44.0 * ion.M_P)) / (Om * st["eta_O"]), 1e-30)) - 4.0
            T_at = brentq(lambda t: rem(t, "atomic"), 1200.0, 8000.0, xtol=0.1)
            T_mol = brentq(lambda t: rem(t, "molecular", "born"), 1200.0, 8000.0, xtol=0.1)
            g24_rows.append({"x_RE": x, "rho": rho, "T_eq24_K": round(T_g, 1),
                             "T_atomic_K": round(T_at, 1), "diff_K": round(T_at - T_g, 1),
                             "T_mol_bornSiO_K": round(T_mol, 1)})
    res["gammie2016_eq24"] = g24_rows

    # 6. Calibration of fast lever-arm relation vs exact Weber-Davis
    res["lever_arm_calibration"] = dwe.calibrate_scaling_vs_exact_wd()["rows"]
    return res


def run_eos_diagnostics() -> dict:
    eos = eos_vapor.ForsteriteVaporEOS()
    bl_rows = []
    for R_mult in [1.0, 1.15, 1.30, 1.50, 1.75]:
        R = R_mult * dwe.R_E
        OmK = np.sqrt(dwe.G_N * dwe.M_E / R**3)
        P_K_hr = 2.0 * np.pi / OmK / dwe.SEC_HR
        for P_hr in [2.3, 3.0, 4.05, 5.0]:
            OmE = 2.0 * np.pi / (P_hr * dwe.SEC_HR)
            f_rot = OmE / OmK
            if f_rot >= 1.0:
                continue
            du = 0.5 * R**2 * (OmK - OmE) ** 2
            du_eV = du * ion.M_P / ion.EV_ERG
            T_from_3500 = eos.temp_after_delta_u(1e-3, 3500.0, du)
            T_from_5000 = eos.temp_after_delta_u(1e-3, 5000.0, du)
            bl_rows.append({
                "R_BL_RE": R_mult, "P_K_hr": round(P_K_hr, 2), "P_E_hr": P_hr,
                "f_rot": round(f_rot, 3), "du_MJkg": round(du / 1e10, 2),
                "du_eV_nuc": round(du_eV, 3),
                "T_BL_from_3500K": round(T_from_3500, 0),
                "T_BL_from_5000K": round(T_from_5000, 0),
                "barrier_dPhi": round(wd.bead_on_wire_barrier(f_rot), 4),
            })
    rgrid = np.logspace(-3, -9, 13)
    ad6000 = eos.trace_adiabat(1e-3, 6000.0, rgrid)
    ad8000 = eos.trace_adiabat(1e-3, 8000.0, rgrid)
    vapor_pts = []
    for T0 in [4000.0, 5000.0, 6000.0, 8000.0, 10000.0]:
        d = eos.gamma_ad_and_cs(1e-3, T0)
        vapor_pts.append({"rho": 1e-3, "T_K": T0, "P_bar": round(d["P_bar"], 2),
                          "gamma_ad": round(d["gamma_ad"], 3), "mu_eff": round(d["mu_eff_mp"], 2),
                          "cs_kms": round(d["cs_cm_s"] / 1e5, 2)})
    dh_10k_4k = []
    for rho_e in [1e-5, 1e-4, 1e-3, 1e-2]:
        P4, U4, _ = eos.eval(rho_e, 4000.0)
        P10, U10, _ = eos.eval(rho_e, 10000.0)
        h4 = float(np.asarray(U4 + P4 / rho_e).item()) / 1e10
        h10 = float(np.asarray(U10 + P10 / rho_e).item()) / 1e10
        dh_10k_4k.append({"rho": rho_e, "h_4kK_MJkg": round(h4, 2), "h_10kK_MJkg": round(h10, 2), "dh_EOS_MJkg": round(h10 - h4, 2)})
    return {
        "bl_heating_table": bl_rows,
        "vapor_gamma_table": vapor_pts,
        "dh_10k_4k_table": dh_10k_4k,
        "adiabat_6000K_gamma_eff": float(ad6000["gamma_eff_fit"]),
        "adiabat_8000K_gamma_eff": float(ad8000["gamma_eff_fit"]),
    }


def run_streamline_coupling_sweep() -> list[dict]:
    """Sub-question A1: exact 1D Weber-Davis streamline + non-ideal MHD decoupling map."""
    rows = []
    # Base corona densities spanning dense BL (1e-4) to tenuous wind base (1e-12)
    cases = [
        # Canonical slow spin (P=4.05 hr, R=1.0 -> f=0.347) - needs high T_BL >= 10kK to launch!
        (4.05, 1.0, 10000.0), (4.05, 1.0, 12000.0),
        # Fast spin (Cuk-Stewart P=2.3 hr, R=1.0 -> f=0.611)
        (2.3, 1.0, 5000.0), (2.3, 1.0, 6000.0), (2.3, 1.0, 8000.0), (2.3, 1.0, 10000.0),
        # Inflated fast proto-Earth (R=1.30, P=2.5 -> f=0.83)
        (2.5, 1.30, 4000.0), (2.5, 1.30, 6000.0), (2.5, 1.30, 8000.0),
    ]
    for P_hr, R_mult, T0 in cases:
        for rho0 in [1e-6, 1e-8, 1e-10]:
            for B0 in [10.0, 100.0, 1000.0, 8000.0]:
                # Run with adiabatic expansion AND with T_freeze=1600 K grain condensation cutoff
                r = dwe.analyze_wind_streamline(
                    B0_G=B0, T0_K=T0, rho0_g_cm3=rho0, P_rot_hr=P_hr,
                    R_BL_RE=R_mult, gamma=1.15, mu_mp=28.0, s=2.0,
                    ion_mode="molecular", sigma_sio_mode="born",
                    alkali_condense_T_K=1600.0, n_pts=100,
                )
                r_nofreeze = dwe.analyze_wind_streamline(
                    B0_G=B0, T0_K=T0, rho0_g_cm3=rho0, P_rot_hr=P_hr,
                    R_BL_RE=R_mult, gamma=1.15, mu_mp=28.0, s=2.0,
                    ion_mode="molecular", sigma_sio_mode="born",
                    alkali_condense_T_K=0.0, n_pts=100, init_wd=r.get("init_next"),
                ) if r.get("wd_ok") else None
                if r.get("wd_ok"):
                    rows.append({
                        "P_hr": P_hr, "R_BL_RE": R_mult, "f_rot": round(r["f_rot"], 3),
                        "T0_K": T0, "rho0": rho0, "B0_G": B0, "sigma0": round(r["sigma0"], 4),
                        "r_s": round(r["rs_r0"], 3), "r_A": round(r["rA_r0"], 3), "r_f": round(r["rf_r0"], 2),
                        "Mdot_ML_100hr": r["Mdot_full_ML_per_100hr"],
                        "v_inf_kms": round(r["v_inf_km_s"], 2),
                        "T_at_rA_K": round(r["T_at_rA_K"], 0) if np.isfinite(r["T_at_rA_K"]) else -1,
                        "y_e_at_rA_gas": r_nofreeze["y_e_at_rA"] if r_nofreeze else np.nan,
                        "ReM_O_rA_gas": r_nofreeze["ReM_O_at_rA"] if r_nofreeze else np.nan,
                        "H_over_O_rA_gas": r_nofreeze["H_over_O_at_rA"] if r_nofreeze else np.nan,
                        "A_over_O_rA_gas": r_nofreeze["A_over_O_at_rA"] if r_nofreeze else np.nan,
                        "ohm_over_ad_rA": r_nofreeze["ohm_over_ad_at_rA"] if r_nofreeze else np.nan,
                        "r_dec_freeze1600": round(r["r_dec_eff10"], 3),
                        "coupled_freeze1600": r["coupled_to_rA"],
                        "coupled_gas_only": r_nofreeze["coupled_to_rA"] if r_nofreeze else False,
                        "jw_ideal": round(r["jw_over_jK0"], 2),
                        "jw_eff_freeze1600": round(r["jw_eff_over_jK0"], 2),
                    })
                else:
                    rows.append({
                        "P_hr": P_hr, "R_BL_RE": R_mult, "f_rot": round(r["f_rot"], 3),
                        "T0_K": T0, "rho0": rho0, "B0_G": B0, "sigma0": round(r["sigma0"], 4),
                        "r_s": np.nan, "r_A": np.nan, "r_f": np.nan,
                        "Mdot_ML_100hr": 0.0, "v_inf_kms": np.nan,
                        "T_at_rA_K": np.nan, "y_e_at_rA_gas": np.nan,
                        "ReM_O_rA_gas": np.nan, "H_over_O_rA_gas": np.nan,
                        "A_over_O_rA_gas": np.nan, "ohm_over_ad_rA": np.nan,
                        "r_dec_freeze1600": np.nan, "coupled_freeze1600": False,
                        "coupled_gas_only": False, "jw_ideal": 0.0, "jw_eff_freeze1600": 0.0,
                        "fail_reason": r.get("reason", ""),
                    })
    return rows


def find_B_crit(scenario: str | dict, alpha: float, geometry: str, f_w: float,
                eps_w: float, gamma: float, T_BL_fixed: float | None,
                enforce_cutoff: bool, T_freeze: float, wind_origin: str = "bl",
                T_disk_dec_K: float = 4000.0, step_hr: float | None = None,
                t_max_hr: float | None = None, T_in_BL_K: float = 4000.0,
                energy_budget_mode: str = "enthalpy",
                I_E_over_I_pres: float | None = None) -> float:
    """Binary search log10(B_p0 [G]) for minimum field achieving L_end <= L_EM with M_D >= 1.0 M_L."""
    if step_hr is None:
        step_hr = min(max(0.5 * (0.05 / alpha), 1.0), 200.0)
    if t_max_hr is None:
        t_max_hr = max(2e3, 300.0 * (0.05 / alpha))

    def f(logB: float) -> float:
        ev = dwe.evolve_disk_with_wind(
            scenario, 10.0**logB, alpha=alpha, h_disk=0.5, f_wind_frac=f_w,
            geometry=geometry, eps_w=eps_w, gamma=gamma,
            T_BL_fixed_K=T_BL_fixed, T_in_BL_K=T_in_BL_K,
            enforce_coupling_cutoff=enforce_cutoff, T_freeze_K=T_freeze,
            wind_origin=wind_origin, T_disk_dec_K=T_disk_dec_K,
            t_max_hr=t_max_hr, max_step_hr=step_hr,
            energy_budget_mode=energy_budget_mode,
            I_E_over_I_pres=I_E_over_I_pres,
        )
        return 1.0 - ev["L_end_LEM"]  # >= 0 when L_end <= L_EM

    # Upper bracket 10^8.0 G = 100,000 kG resolves all 15 quadrupole gamma=1.05 runs cleanly
    # under the strict enthalpy energy budget (where quadrupole B_crit reaches ~11.5 MG at alpha=0.10).
    lo, hi = 2.0, 8.0
    if f(hi) < 0.0:
        return np.inf
    if f(lo) >= 0.0:
        return 10.0**lo
    logB_sol = brentq(f, lo, hi, xtol=1e-3, maxiter=45)
    return float(10.0**logB_sol)


def run_evolution_sweeps() -> dict:
    # 1. Main sweep: 4 scenarios x 3 geometries x B_p0 in [100, 1e6] G (alpha=0.05, f_w=0.5)
    grid_rows = []
    for sc in ["canonical", "cuk_stewart", "half_earths", "synestia"]:
        for geom in ["monopole_s2", "superradial_s3", "dipole"]:
            for B in [1e2, 1e3, 8e3, 3e4, 1e5, 3e5, 1e6]:
                for cut_label, en_cut, T_fix in [
                    ("eos_freeze1600", True, None),
                    ("fixed10kK_nocut", False, 10000.0),
                ]:
                    ev = dwe.evolve_disk_with_wind(
                        sc, B, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
                        geometry=geom, eps_w=1.0, gamma=1.15,
                        T_BL_fixed_K=T_fix, T_in_BL_K=4000.0,
                        enforce_coupling_cutoff=en_cut, T_freeze_K=1600.0,
                        t_max_hr=2000.0, max_step_hr=1.0,
                    )
                    grid_rows.append({
                        "scenario": sc, "R_BL_RE": ev["R_BL_RE"],
                        "I_E_over_I_pres": round(ev["I_E_over_I_pres"], 3),
                        "P_E0_hr": round(ev["P_E0_hr"], 2),
                        "geometry": geom, "model": cut_label,
                        "B_p0_G": B, "L_tot0_LEM": round(ev["L_tot0_LEM"], 3),
                        "L_end_LEM": round(ev["L_end_LEM"], 3),
                        "dL_LEM": round(ev["dL_LEM"], 3),
                        "dL_over_Ltot": round(ev["dL_over_Ltot"], 4),
                        "M_D_end_ML": round(ev["M_D_end_ML"], 3),
                        "M_w_tot_ML": round(ev["M_w_tot_ML"], 3),
                        "r_D_end_RE": round(ev["r_D_end_RE"], 2),
                        "P_E_end_hr": round(ev["P_E_end_hr"], 2),
                        "rA_mean_r0": round(ev["rA_mean_r0"], 2),
                        "t_end_hr": round(ev["t_end_hr"], 1),
                        "stop_reason": ev["stop_reason"],
                        "reaches_LEM": ev["reaches_LEM"],
                        "cons_err_L": ev["cons_err_L"],
                        "max_power_ratio": round(ev["max_power_ratio"], 6),
                    })

    # 2. Exact asymptotic floor L_floor (at B -> inf = 1e8 G? Use 1e4 kG? Better: report B=8,30,100,300,1000 kG + B_crit where reachable!)
    bcrit_rows = []
    for sc in ["cuk_stewart", "half_earths", "synestia"]:
        for alpha in [1e-4, 1e-3, 1e-2, 5e-2, 1e-1]:
            for geom in ["monopole_s2", "superradial_s3", "dipole", "quadrupole"]:
                bc_ideal = find_B_crit(sc, alpha, geom, f_w=0.5, eps_w=1.0, gamma=1.15,
                                       T_BL_fixed=10000.0, enforce_cutoff=False, T_freeze=0.0)
                bc_eos5k = find_B_crit(sc, alpha, geom, f_w=0.5, eps_w=1.0, gamma=1.15,
                                       T_BL_fixed=None, enforce_cutoff=True, T_freeze=1600.0, T_in_BL_K=5000.0)
                # Also record exact self-quenching ceiling L_end at B = 1000 kG (1e6 G) and at B = 8 kG (Mullen & Gammie 2020)!
                step_h = min(max(0.5 * (0.05 / alpha), 1.0), 200.0)
                tmax_h = max(2e3, 300.0 * (0.05 / alpha))
                ev_8k = dwe.evolve_disk_with_wind(sc, 8e3, alpha=alpha, f_wind_frac=0.5, geometry=geom,
                                                  T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
                                                  t_max_hr=tmax_h, max_step_hr=step_h)
                ev_1M = dwe.evolve_disk_with_wind(sc, 1e6, alpha=alpha, f_wind_frac=0.5, geometry=geom,
                                                  T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
                                                  t_max_hr=tmax_h, max_step_hr=step_h)
                ev_1M_g105 = dwe.evolve_disk_with_wind(sc, 1e6, alpha=alpha, f_wind_frac=0.5, geometry=geom,
                                                       gamma=1.05, T_BL_fixed_K=10000.0, enforce_coupling_cutoff=True,
                                                       T_freeze_K=1600.0, t_max_hr=tmax_h, max_step_hr=step_h)
                bc_g105 = find_B_crit(sc, alpha, geom, f_w=0.5, eps_w=1.0, gamma=1.05,
                                      T_BL_fixed=10000.0, enforce_cutoff=True, T_freeze=1600.0)
                bcrit_rows.append({
                    "scenario": sc, "R_BL_RE": dwe.IMPACT_SCENARIOS[sc]["R_BL_RE"],
                    "I_E_over_I_pres": round(ev_8k["I_E_over_I_pres"], 3),
                    "P_E0_hr": round(ev_8k["P_E0_hr"], 2),
                    "alpha": alpha, "geometry": geom,
                    "dL_8kG_10kK_LEM": round(ev_8k["dL_LEM"], 4),
                    "L_end_1000kG_10kK_LEM": round(ev_1M["L_end_LEM"], 3),
                    "L_end_1000kG_g105_LEM": round(ev_1M_g105["L_end_LEM"], 3),
                    "B_crit_10kK_g115_kG": round(bc_ideal / 1e3, 1) if np.isfinite(bc_ideal) else np.inf,
                    "B_crit_eos5k_g115_kG": round(bc_eos5k / 1e3, 1) if np.isfinite(bc_eos5k) else np.inf,
                    "B_crit_10kK_g105_kG": round(bc_g105 / 1e3, 1) if np.isfinite(bc_g105) else np.inf,
                })

    # 3. Toroidal magnetic-tower bound (Mullen & Gammie 2020: B_phi = 8 kG)
    tower_rows = []
    R_BL = 1.15 * dwe.R_E
    H_BL = 0.25 * R_BL
    for bp_ratio in [0.0, 1e-3, 1e-2, 0.1, 0.5, 1.0]:
        tau = dwe.toroidal_tower_torque(8000.0, bp_ratio, R_BL, H_BL)
        dL_200hr = tau * 200.0 * dwe.SEC_HR / dwe.L_EM
        dL_1yr = tau * dwe.SEC_YR / dwe.L_EM
        tower_rows.append({
            "B_phi_G": 8000.0, "B_p_over_B_phi": bp_ratio,
            "tau_dyn_cm": tau, "dL_200hr_LEM": round(dL_200hr, 5),
            "dL_1yr_LEM": round(dL_1yr, 4),
        })

    return {"grid": grid_rows, "B_crit": bcrit_rows, "toroidal_tower": tower_rows}


def run_energy_budget_comparison() -> list[dict]:
    """Compare strict enthalpy BL budget vs inflow-credited budgets and legacy barrier-only cap."""
    rows = []
    modes = [
        ("enthalpy", "strict full enthalpy h0 (default, BL-powered)"),
        ("enthalpy_credit_real_vapor", "4000 K real-vapor (Gamma_ad=1.20) inflow credit"),
        ("enthalpy_credit_inflow", "4000 K polytropic inflow enthalpy credit"),
        ("legacy_barrier", "barrier-only max(dPhi, 0.5*theta0) [requires external heat]"),
    ]
    for sc_name in ["cuk_stewart", "half_earths", "synestia"]:
        sc = dwe.IMPACT_SCENARIOS[sc_name]
        R_BL = sc["R_BL_RE"] * dwe.R_E
        I_E = sc["I_frac"] * dwe.M_E * R_BL**2
        J_D0 = sc["M_D0_ML"] * dwe.M_L * np.sqrt(dwe.G_N * dwe.M_E * sc["r_D0_RE"] * dwe.R_E)
        Om_K = np.sqrt(dwe.G_N * dwe.M_E / R_BL**3)
        vK = np.sqrt(dwe.G_N * dwe.M_E / R_BL)
        f0 = min(max(sc["L_tot_LEM"] * dwe.L_EM - J_D0, 0.0) / I_E, 0.98 * Om_K) / Om_K
        du_BL = 0.5 * vK**2 * (1.0 - f0) ** 2
        h0_115 = (1.15 / 0.15) * ion.K_B * 10000.0 / (28.0 * ion.M_P)
        h0_105 = (1.05 / 0.05) * ion.K_B * 10000.0 / (28.0 * ion.M_P)
        ratio_115 = 0.5 * h0_115 / du_BL
        ratio_105 = 0.5 * h0_105 / du_BL
        for mode, desc in modes:
            for geom in ["monopole_s2", "dipole", "superradial_s3", "quadrupole"]:
                ev_8k = dwe.evolve_disk_with_wind(
                    sc_name, 8e3, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
                    geometry=geom, eps_w=1.0, gamma=1.15, T_BL_fixed_K=10000.0,
                    enforce_coupling_cutoff=False, t_max_hr=2000.0, max_step_hr=1.0,
                    energy_budget_mode=mode,
                )
                ev_1m = dwe.evolve_disk_with_wind(
                    sc_name, 1e-3, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
                    geometry=geom, eps_w=1.0, gamma=1.15, T_BL_fixed_K=10000.0,
                    enforce_coupling_cutoff=False, t_max_hr=2000.0, max_step_hr=1.0,
                    energy_budget_mode=mode,
                )
                bc_g105 = find_B_crit(
                    sc_name, 0.05, geom, f_w=0.5, eps_w=1.0, gamma=1.05,
                    T_BL_fixed=10000.0, enforce_cutoff=True, T_freeze=1600.0,
                    energy_budget_mode=mode,
                )
                rows.append({
                    "scenario": sc_name, "R_BL_RE": sc["R_BL_RE"],
                    "I_E_over_I_pres": round(ev_8k["I_E_over_I_pres"], 3),
                    "P_E0_hr": round(ev_8k["P_E0_hr"], 2),
                    "geometry": geom, "energy_budget_mode": mode, "description": desc,
                    "fw_h0_over_duBL_init_g115": round(ratio_115, 2),
                    "fw_h0_over_duBL_init_g105": round(ratio_105, 2),
                    "dL_8kG_10kK_g115_LEM": round(ev_8k["dL_LEM"], 4),
                    "dL_1mG_10kK_g115_LEM": round(ev_1m["dL_LEM"], 4),
                    "mag_boost_8kG_LEM": round(ev_8k["dL_LEM"] - ev_1m["dL_LEM"], 4),
                    "M_w_8kG_ML": round(ev_8k["M_w_tot_ML"], 4),
                    "B_crit_10kK_g105_kG": round(bc_g105 / 1e3, 1) if np.isfinite(bc_g105) else np.inf,
                })
    return rows


def run_rbl_dependence() -> dict:
    """Quantify R_BL dependence of self-quenching floor L_floor, T_BL threshold, and B_crit across [1.0, 1.75] R_E."""
    rD_dec = 0.5**2 * dwe.G_N * dwe.M_E * (28.0 * ion.M_P) / (3.0 * ion.K_B * 4000.0)
    rows = []
    crossovers = {}
    for sc_name in ["cuk_stewart", "half_earths", "synestia"]:
        sc_nom = dwe.IMPACT_SCENARIOS[sc_name]
        I_E_nom = sc_nom["I_frac"] * dwe.M_E * (sc_nom["R_BL_RE"] * dwe.R_E) ** 2

        def _analytic_floor(rbl: float, T_K: float, gam: float, fix_I: bool = False, I_ratio_fixed: float | None = None) -> tuple[float, float, float, float, float]:
            R_BL = rbl * dwe.R_E
            if I_ratio_fixed is not None:
                I_E = I_ratio_fixed * dwe.I_E_PRESENT
            else:
                I_E = I_E_nom if fix_I else (sc_nom["I_frac"] * dwe.M_E * R_BL**2)
            vK = np.sqrt(dwe.G_N * dwe.M_E / R_BL)
            OmK = np.sqrt(dwe.G_N * dwe.M_E / R_BL**3)
            rD0 = sc_nom["r_D0_RE"] * dwe.R_E
            MD_dec = sc_nom["M_D0_ML"] * dwe.M_L * (np.sqrt(rD0) - np.sqrt(R_BL)) / (np.sqrt(rD_dec) - np.sqrt(R_BL))
            if MD_dec >= dwe.M_L:
                MD_end, rD_end = MD_dec, rD_dec
            else:
                MD_end = dwe.M_L
                rD_end = (np.sqrt(R_BL) + sc_nom["M_D0_ML"] * (np.sqrt(rD0) - np.sqrt(R_BL))) ** 2
            JD_end = MD_end * np.sqrt(dwe.G_N * dwe.M_E * rD_end) / dwe.L_EM
            h0 = (gam * ion.K_B * T_K / (28.0 * ion.M_P * vK**2)) / (gam - 1.0)
            fq = 0.0 if h0 >= 1.0 else float(brentq(lambda f: wd.bead_on_wire_barrier(f) - h0, 1e-9, 0.999999))
            JE_q = fq * OmK * I_E / dwe.L_EM
            return JE_q + JD_end, h0, fq, JE_q, JD_end

        # Exact crossover R_BL where L_floor(10 kK, gamma=1.15/1.20) = 1.0 L_EM (nominal I_frac*M*R^2 and fixed I=1.0, 1.4 I_pres)
        if _analytic_floor(1.0, 10000.0, 1.15)[0] > 1.0 > _analytic_floor(2.2, 10000.0, 1.15)[0]:
            crossovers[sc_name] = round(float(brentq(lambda r: _analytic_floor(r, 10000.0, 1.15)[0] - 1.0, 1.0, 2.2)), 4)
        else:
            crossovers[sc_name] = np.nan
        for Ir, tag in [(1.0, "I10"), (1.4, "I14")]:
            for g_c, gtag in [(1.15, "g115"), (1.20, "g120")]:
                k_cx = f"{sc_name}_{tag}_{gtag}"
                if _analytic_floor(1.0, 10000.0, g_c, I_ratio_fixed=Ir)[0] > 1.0 > _analytic_floor(2.2, 10000.0, g_c, I_ratio_fixed=Ir)[0]:
                    crossovers[k_cx] = round(float(brentq(lambda r: _analytic_floor(r, 10000.0, g_c, I_ratio_fixed=Ir)[0] - 1.0, 1.0, 2.2)), 4)
                else:
                    crossovers[k_cx] = np.nan

        for rbl in [1.00, 1.15, 1.30, 1.50, 1.75]:
            sc = dict(sc_nom)
            sc["R_BL_RE"] = rbl
            # RK4 verification at 1 MG, gamma=1.15, 10 kK (monopole, strict enthalpy cap)
            ev_1M = dwe.evolve_disk_with_wind(
                sc, 1e6, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
                geometry="monopole_s2", eps_w=1.0, gamma=1.15,
                T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
                t_max_hr=2000.0, max_step_hr=1.0, energy_budget_mode="enthalpy",
            )
            ev_8k = dwe.evolve_disk_with_wind(
                sc, 8e3, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
                geometry="monopole_s2", eps_w=1.0, gamma=1.15,
                T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
                t_max_hr=2000.0, max_step_hr=1.0, energy_budget_mode="enthalpy",
            )
            bc_g115 = find_B_crit(
                sc, 0.05, "monopole_s2", f_w=0.5, eps_w=1.0, gamma=1.15,
                T_BL_fixed=10000.0, enforce_cutoff=False, T_freeze=0.0,
                energy_budget_mode="enthalpy",
            )
            bc_g115_cut = find_B_crit(
                sc, 0.05, "monopole_s2", f_w=0.5, eps_w=1.0, gamma=1.15,
                T_BL_fixed=10000.0, enforce_cutoff=True, T_freeze=1600.0,
                energy_budget_mode="enthalpy",
            )
            bc_g115_dip = find_B_crit(
                sc, 0.05, "dipole", f_w=0.5, eps_w=1.0, gamma=1.15,
                T_BL_fixed=10000.0, enforce_cutoff=True, T_freeze=1600.0,
                energy_budget_mode="enthalpy",
            ) if np.isfinite(bc_g115_cut) else np.inf
            bc_g105_mono = find_B_crit(
                sc, 0.05, "monopole_s2", f_w=0.5, eps_w=1.0, gamma=1.05,
                T_BL_fixed=10000.0, enforce_cutoff=True, T_freeze=1600.0,
                energy_budget_mode="enthalpy",
            )
            for gam in [1.116, 1.15, 1.20]:
                Lf, h0, fq, JE_q, JD_end = _analytic_floor(rbl, 10000.0, gam, fix_I=False)
                Lf_fixI, _, _, _, _ = _analytic_floor(rbl, 10000.0, gam, fix_I=True)
                Lf_I10, _, _, _, _ = _analytic_floor(rbl, 10000.0, gam, I_ratio_fixed=1.0)
                Lf_I14, _, _, _, _ = _analytic_floor(rbl, 10000.0, gam, I_ratio_fixed=1.4)
                T_crit = float(brentq(lambda T: _analytic_floor(rbl, T, gam)[0] - 1.0, 100.0, 50000.0)) if JD_end < 1.0 else np.inf
                # Self-consistent EOS (from 4000 K and two-phase 3500 K) floors
                R_BL = rbl * dwe.R_E
                vK = np.sqrt(dwe.G_N * dwe.M_E / R_BL)
                OmK = np.sqrt(dwe.G_N * dwe.M_E / R_BL**3)
                I_E = sc_nom["I_frac"] * dwe.M_E * R_BL**2
                def _eos_bar(fv: float, T_in_v: float = 4000.0) -> float:
                    T_v = dwe._get_cached_eos_tbl(T_in_v, 0.5 * vK**2 * (1.0 - fv) ** 2)
                    return wd.bead_on_wire_barrier(fv) - (gam * ion.K_B * T_v / (28.0 * ion.M_P * vK**2)) / (gam - 1.0)
                fq_eos = 0.0 if _eos_bar(1e-6, 4000.0) <= 0 else (1.0 if _eos_bar(0.9999, 4000.0) >= 0 else float(brentq(lambda f: _eos_bar(f, 4000.0), 1e-6, 0.9999)))
                T_eos_q = dwe._get_cached_eos_tbl(4000.0, 0.5 * vK**2 * (1.0 - fq_eos) ** 2)
                Lf_eos = fq_eos * OmK * I_E / dwe.L_EM + JD_end
                fq_eos35 = 0.0 if _eos_bar(1e-6, 3500.0) <= 0 else (1.0 if _eos_bar(0.9999, 3500.0) >= 0 else float(brentq(lambda f: _eos_bar(f, 3500.0), 1e-6, 0.9999)))
                Lf_eos35 = fq_eos35 * OmK * I_E / dwe.L_EM + JD_end
                rows.append({
                    "scenario": sc_name, "is_nominal_RBL": bool(abs(rbl - sc_nom["R_BL_RE"]) < 1e-6),
                    "R_BL_RE": rbl, "I_E_over_I_pres": round(ev_1M["I_E_over_I_pres"], 3),
                    "P_E0_hr": round(ev_1M["P_E0_hr"], 2),
                    "gamma": gam,
                    "h0_10kK": round(h0, 4), "f_quench_10kK": round(fq, 4),
                    "J_E_quench_LEM": round(JE_q, 3), "J_D_end_LEM": round(JD_end, 3),
                    "L_floor_10kK_LEM": round(Lf, 3),
                    "L_floor_10kK_fixedI_LEM": round(Lf_fixI, 3),
                    "L_floor_10kK_I10_LEM": round(Lf_I10, 3),
                    "L_floor_10kK_I14_LEM": round(Lf_I14, 3),
                    "L_end_1MG_rk4_LEM": round(ev_1M["L_end_LEM"], 3) if abs(gam - 1.15) < 1e-9 else np.nan,
                    "M_D_end_1MG_ML": round(ev_1M["M_D_end_ML"], 3) if abs(gam - 1.15) < 1e-9 else np.nan,
                    "stop_1MG": ev_1M["stop_reason"] if abs(gam - 1.15) < 1e-9 else "",
                    "T_BL_crit_1LEM_K": round(T_crit, 0) if np.isfinite(T_crit) else np.inf,
                    "L_floor_EOS4kK_LEM": round(Lf_eos, 3),
                    "T_EOS_quench_K": round(T_eos_q, 0),
                    "L_floor_EOS3500K_LEM": round(Lf_eos35, 3),
                    "dL_8kG_10kK_LEM": round(ev_8k["dL_LEM"], 4) if abs(gam - 1.15) < 1e-9 else np.nan,
                    "B_crit_10kK_nocut_kG": (round(bc_g115 / 1e3, 1) if np.isfinite(bc_g115) else np.inf) if abs(gam - 1.15) < 1e-9 else np.nan,
                    "B_crit_10kK_freeze1600_kG": (round(bc_g115_cut / 1e3, 1) if np.isfinite(bc_g115_cut) else np.inf) if abs(gam - 1.15) < 1e-9 else np.nan,
                    "B_crit_10kK_dipole_kG": (round(bc_g115_dip / 1e3, 1) if np.isfinite(bc_g115_dip) else np.inf) if abs(gam - 1.15) < 1e-9 else np.nan,
                    "B_crit_10kK_g105_mono_kG": round(bc_g105_mono / 1e3, 1) if (abs(gam - 1.15) < 1e-9 and np.isfinite(bc_g105_mono)) else np.nan,
                })
    # Also check ambipolar coupling at inflated Cuk-Stewart (R_BL=1.50, 1.75) B_crit (gamma=1.15, 10 kK)
    inflated_cs_coupling = []
    for rbl_c, B_c in [(1.50, 73.7e3), (1.75, 61.7e3)]:
        sc_c = dict(dwe.IMPACT_SCENARIOS["cuk_stewart"])
        sc_c["R_BL_RE"] = rbl_c
        R_c = rbl_c * dwe.R_E
        I_c = sc_c["I_frac"] * dwe.M_E * R_c**2
        JD0_c = sc_c["M_D0_ML"] * dwe.M_L * np.sqrt(dwe.G_N * dwe.M_E * sc_c["r_D0_RE"] * dwe.R_E)
        Om0_c = (sc_c["L_tot_LEM"] * dwe.L_EM - JD0_c) / I_c
        P0_c = 2.0 * np.pi / Om0_c / dwe.SEC_HR
        for rho0_c in [1e-4, 1e-6, 1e-8]:
            rc = dwe.analyze_wind_streamline(
                B0_G=B_c, T0_K=10000.0, rho0_g_cm3=rho0_c, P_rot_hr=P0_c,
                R_BL_RE=rbl_c, gamma=1.15, mu_mp=28.0, s=2.0,
                ion_mode="molecular", sigma_sio_mode="born",
                alkali_condense_T_K=1600.0, n_pts=100,
            )
            inflated_cs_coupling.append({
                "R_BL_RE": rbl_c, "B0_G": B_c, "rho0": rho0_c, "wd_ok": rc["wd_ok"],
                "rA_r0": round(rc["rA_r0"], 2) if rc["wd_ok"] else np.nan,
                "T_at_rA_K": round(rc["T_at_rA_K"], 0) if rc["wd_ok"] else np.nan,
                "ReM_A_at_rA": rc.get("ReM_A_at_rA", np.nan),
                "r_dec_eff10": round(rc["r_dec_eff10"], 2) if rc["wd_ok"] else np.nan,
                "coupled_to_rA": rc.get("coupled_to_rA", False),
            })
    # Also check canonical (L_0=1.0 L_EM) across R_BL in [1.00, 1.75] R_E
    canonical_rbl = []
    for rbl_c in [1.00, 1.15, 1.30, 1.50, 1.75]:
        sc_can = dict(dwe.IMPACT_SCENARIOS["canonical"])
        sc_can["R_BL_RE"] = rbl_c
        ev8_c = dwe.evolve_disk_with_wind(
            sc_can, 8e3, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
            geometry="monopole_s2", eps_w=1.0, gamma=1.15,
            T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
            t_max_hr=2000.0, max_step_hr=1.0, energy_budget_mode="enthalpy",
        )
        ev1M_c = dwe.evolve_disk_with_wind(
            sc_can, 1e6, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
            geometry="monopole_s2", eps_w=1.0, gamma=1.15,
            T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
            t_max_hr=2000.0, max_step_hr=1.0, energy_budget_mode="enthalpy",
        )
        canonical_rbl.append({
            "R_BL_RE": rbl_c,
            "f_quench_10kK": round(ev1M_c["f_quench_theory"], 4),
            "dL_8kG_10kK_LEM": round(ev8_c["dL_LEM"], 4),
            "L_end_1MG_10kK_LEM": round(ev1M_c["L_end_LEM"], 3),
            "M_D_end_1MG_ML": round(ev1M_c["M_D_end_ML"], 3),
            "cons_err_L": ev1M_c["cons_err_L"],
        })
    return {
        "rows": rows,
        "crossover_R_BL_RE_g115_10kK": crossovers,
        "inflated_cs_g115_coupling": inflated_cs_coupling,
        "canonical_rbl_check": canonical_rbl,
    }


def run_sensitivity_and_convergence() -> dict:
    # 1. RK4 time-step convergence (including one finer step than relied on: 2.0 -> 1.0 -> 0.5 -> 0.25 hr)
    conv_rows = []
    for dt in [4.0, 2.0, 1.0, 0.5, 0.25]:
        ev = dwe.evolve_disk_with_wind("cuk_stewart", 1e5, alpha=0.05, h_disk=0.5,
                                       f_wind_frac=0.5, geometry="monopole_s2",
                                       T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
                                       t_max_hr=2000.0, max_step_hr=dt)
        conv_rows.append({
            "dt_hr": dt, "n_steps": ev["n_steps"], "dL_LEM": ev["dL_LEM"],
            "M_D_end_ML": ev["M_D_end_ML"], "r_D_end_RE": ev["r_D_end_RE"],
            "cons_err_L": ev["cons_err_L"],
        })
    ref = conv_rows[-1]
    for r in conv_rows:
        r["rel_err_dL_vs_finest"] = abs(r["dL_LEM"] - ref["dL_LEM"]) / max(ref["dL_LEM"], 1e-30)

    # 2. Microphysics sensitivity for plasma coupling (at f=0.65, T0=6000K, rho0=1e-8, B0=1000G, gamma=1.15)
    micro_rows = []
    base = dict(B0_G=1000.0, T0_K=6000.0, rho0_g_cm3=1e-8, P_rot_hr=2.3, R_BL_RE=1.0, gamma=1.15, mu_mp=28.0)
    configs = [
        ("baseline (mol+BornSiO, 1x Na/K, freeze 1600K)", dict(ion_mode="molecular", sigma_sio_mode="born", alkali_scale=1.0, droplet_scav=1.0, alkali_condense_T_K=1600.0)),
        ("no grain freeze-out (pure gas eq)", dict(ion_mode="molecular", sigma_sio_mode="born", alkali_scale=1.0, droplet_scav=1.0, alkali_condense_T_K=0.0)),
        ("pure atomic Saha (Gammie+2016)", dict(ion_mode="atomic", sigma_sio_mode="atom", alkali_scale=1.0, droplet_scav=1.0, alkali_condense_T_K=0.0)),
        ("alkali depleted 0.1x Na/K (gas eq)", dict(ion_mode="molecular", sigma_sio_mode="born", alkali_scale=0.1, droplet_scav=1.0, alkali_condense_T_K=0.0)),
        ("alkali enriched 10x Na/K (gas eq)", dict(ion_mode="molecular", sigma_sio_mode="born", alkali_scale=10.0, droplet_scav=1.0, alkali_condense_T_K=0.0)),
        ("high SiO cross section 3e-14 cm^2 (gas eq)", dict(ion_mode="molecular", sigma_sio_mode="high", alkali_scale=1.0, droplet_scav=1.0, alkali_condense_T_K=0.0)),
        ("droplet scavenging 1e-3 (gas eq)", dict(ion_mode="molecular", sigma_sio_mode="born", alkali_scale=1.0, droplet_scav=1e-3, alkali_condense_T_K=0.0)),
        ("droplet scavenging 1e-6 (gas eq)", dict(ion_mode="molecular", sigma_sio_mode="born", alkali_scale=1.0, droplet_scav=1e-6, alkali_condense_T_K=0.0)),
        ("latent-heat floor T>=2000K", dict(ion_mode="molecular", sigma_sio_mode="born", alkali_scale=1.0, droplet_scav=1.0, condensation_floor_K=2000.0, alkali_condense_T_K=1600.0)),
        ("gamma=1.116 (M-ANEOS adiabat, gas eq)", dict(gamma=1.116, ion_mode="molecular", sigma_sio_mode="born", alkali_scale=1.0, droplet_scav=1.0, alkali_condense_T_K=0.0)),
        ("gamma=1.20 (M-ANEOS vapor, gas eq)", dict(gamma=1.20, ion_mode="molecular", sigma_sio_mode="born", alkali_scale=1.0, droplet_scav=1.0, alkali_condense_T_K=0.0)),
        ("gamma=1.05 (near-isothermal, gas eq)", dict(gamma=1.05, ion_mode="molecular", sigma_sio_mode="born", alkali_scale=1.0, droplet_scav=1.0, alkali_condense_T_K=0.0)),
        ("H-rich volatile gas mu=12, gamma=1.16", dict(mu_mp=12.0, gamma=1.16, ion_mode="molecular", sigma_sio_mode="born", alkali_scale=1.0, droplet_scav=1.0, alkali_condense_T_K=0.0)),
    ]
    for label, kw in configs:
        params = dict(base)
        params.update(kw)
        r = dwe.analyze_wind_streamline(**params, n_pts=100)
        micro_rows.append({
            "case": label, "wd_ok": r["wd_ok"],
            "r_A": round(r.get("rA_r0", np.nan), 2),
            "T_rA_K": round(r.get("T_at_rA_K", np.nan), 0),
            "ReM_O_rA": r.get("ReM_O_at_rA", np.nan),
            "H_over_O_rA": r.get("H_over_O_at_rA", np.nan),
            "A_over_O_rA": r.get("A_over_O_at_rA", np.nan),
            "r_dec_eff10": round(r.get("r_dec_eff10", np.nan), 2),
            "coupled_to_rA": r.get("coupled_to_rA", False),
            "ohm_over_ad_rA": r.get("ohm_over_ad_at_rA", np.nan),
            "reason": r.get("reason", "ok"),
        })

    # 3. Evolution parameter sensitivity for cuk_stewart (monopole_s2, alpha=0.05, B=1e5 G)
    evo_sens = []
    ev_cases = [
        ("baseline (f_w=0.5, eps_w=1, gam=1.15, T_BL=10kK, nocut, BL, enthalpy)", dict(f_wind_frac=0.5, eps_w=1.0, gamma=1.15, T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False, wind_origin="bl", energy_budget_mode="enthalpy")),
        ("4000 K real-vapor inflow credit (Gamma_ad=1.20)", dict(f_wind_frac=0.5, eps_w=1.0, gamma=1.15, T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False, wind_origin="bl", energy_budget_mode="enthalpy_credit_real_vapor")),
        ("4000 K polytropic inflow credit", dict(f_wind_frac=0.5, eps_w=1.0, gamma=1.15, T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False, wind_origin="bl", energy_budget_mode="enthalpy_credit_inflow")),
        ("f_w=0.1", dict(f_wind_frac=0.1, eps_w=1.0, gamma=1.15, T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False)),
        ("f_w=1.0 (all accreted gas blown out)", dict(f_wind_frac=1.0, eps_w=1.0, gamma=1.15, T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False)),
        ("eps_w=0.1 (10% BL energy cap)", dict(f_wind_frac=0.5, eps_w=0.1, gamma=1.15, T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False)),
        ("gamma=1.05 (near-isothermal)", dict(f_wind_frac=0.5, eps_w=1.0, gamma=1.05, T_BL_fixed_K=10000.0, enforce_coupling_cutoff=True, T_freeze_K=1600.0)),
        ("gamma=1.116 + freeze 1600K", dict(f_wind_frac=0.5, eps_w=1.0, gamma=1.116, T_BL_fixed_K=10000.0, enforce_coupling_cutoff=True, T_freeze_K=1600.0)),
        ("gamma=1.20 + freeze 1600K", dict(f_wind_frac=0.5, eps_w=1.0, gamma=1.20, T_BL_fixed_K=10000.0, enforce_coupling_cutoff=True, T_freeze_K=1600.0)),
        ("EOS T_BL (from 4000K) + freeze 1600K", dict(f_wind_frac=0.5, eps_w=1.0, gamma=1.15, T_BL_fixed_K=None, T_in_BL_K=4000.0, enforce_coupling_cutoff=True, T_freeze_K=1600.0)),
        ("EOS T_BL (from 5000K) + freeze 1600K", dict(f_wind_frac=0.5, eps_w=1.0, gamma=1.15, T_BL_fixed_K=None, T_in_BL_K=5000.0, enforce_coupling_cutoff=True, T_freeze_K=1600.0)),
        ("BL-gated wind draining disk AM (wind_origin=disk; not Keplerian BP)", dict(f_wind_frac=0.5, eps_w=1.0, gamma=1.15, T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False, wind_origin="disk")),
        ("Disk decoupling at T_D=3000K (mol+SiO)", dict(f_wind_frac=0.5, eps_w=1.0, gamma=1.15, T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False, T_disk_dec_K=3000.0)),
    ]
    for label, kw in ev_cases:
        ev = dwe.evolve_disk_with_wind("cuk_stewart", 1e5, alpha=0.05, h_disk=0.5,
                                       geometry="monopole_s2", t_max_hr=2000.0, max_step_hr=1.0, **kw)
        evo_sens.append({
            "case": label, "dL_LEM": round(ev["dL_LEM"], 3),
            "dL_over_Ltot": round(ev["dL_over_Ltot"], 4),
            "M_D_end_ML": round(ev["M_D_end_ML"], 3),
            "rA_mean_r0": round(ev["rA_mean_r0"], 2),
            "stop_reason": ev["stop_reason"],
            "reaches_LEM": ev["reaches_LEM"],
        })

    # 4. Streamline spatial grid convergence (n_pts = 50, 100, 200, 400)
    grid_conv = []
    for np_g in [50, 100, 200, 400]:
        r = dwe.analyze_wind_streamline(1000.0, 6000.0, 1e-8, 2.3, 1.0, 1.15, 28.0, 2.0,
                                        alkali_condense_T_K=1600.0, n_pts=np_g)
        grid_conv.append({
            "n_pts": np_g, "r_dec_eff10": r["r_dec_eff10"],
            "ReM_O_at_rA": r["ReM_O_at_rA"], "err_L": r["err_L"], "err_H": r["err_H"],
        })

    # 5. Direct-disk-wind vs BL-wind B_crit & check alpha=0.05, T_BL=10kK
    # Also check exact Cuk-Stewart B_crit at f_w=1.0 and T_disk_dec_K=3000K
    extra_bcrit = {
        "cuk_stewart_a005_fw10_mono_10kK_nocut_G": find_B_crit("cuk_stewart", 0.05, "monopole_s2", 1.0, 1.0, 1.15, 10000.0, False, 0.0),
        "cuk_stewart_a005_fw05_mono_10kK_Tdec3k_G": find_B_crit("cuk_stewart", 0.05, "monopole_s2", 0.5, 1.0, 1.15, 10000.0, False, 0.0, T_disk_dec_K=3000.0),
        "cuk_stewart_a005_fw05_mono_10kK_diskwind_G": find_B_crit("cuk_stewart", 0.05, "monopole_s2", 0.5, 1.0, 1.15, 10000.0, False, 0.0, wind_origin="disk"),
        "cuk_stewart_a005_fw05_mono_gam105_freeze1600_G": find_B_crit("cuk_stewart", 0.05, "monopole_s2", 0.5, 1.0, 1.05, 10000.0, True, 1600.0),
        "synestia_a005_fw05_mono_gam105_freeze1600_G": find_B_crit("synestia", 0.05, "monopole_s2", 0.5, 1.0, 1.05, 10000.0, True, 1600.0),
        "cuk_stewart_a001_fw05_mono_10kK_Tdec3k_G": find_B_crit("cuk_stewart", 0.01, "monopole_s2", 0.5, 1.0, 1.15, 10000.0, False, 0.0, T_disk_dec_K=3000.0),
    }

    # 6. Pure mass-loss baseline (B=0) at CS and gamma=1.05 B_crit ambipolar check across rho0
    ev_b0 = dwe.evolve_disk_with_wind(
        "cuk_stewart", 0.0, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
        geometry="monopole_s2", eps_w=1.0, gamma=1.15,
        T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
        t_max_hr=2000.0, max_step_hr=1.0, zero_wind=False,
    )
    # Run unmagnetized mass-loss explicitly (r_A = 1.0, Mdot_w = f_w * Mdot_acc capped by BL power)
    sc_cs = dwe.IMPACT_SCENARIOS["cuk_stewart"]
    R_BL_cs = sc_cs["R_BL_RE"] * dwe.R_E
    ev_b0_nomag = dwe.evolve_disk_with_wind(
        "cuk_stewart", 1e-3, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
        geometry="monopole_s2", eps_w=1.0, gamma=1.15,
        T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
        t_max_hr=2000.0, max_step_hr=1.0, zero_wind=False,
    )
    ev_8k_cs = dwe.evolve_disk_with_wind(
        "cuk_stewart", 8e3, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
        geometry="monopole_s2", eps_w=1.0, gamma=1.15,
        T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
        t_max_hr=2000.0, max_step_hr=1.0, zero_wind=False,
    )
    g105_coupling = []
    B_crit_cs_g105 = float(extra_bcrit["cuk_stewart_a005_fw05_mono_gam105_freeze1600_G"])
    cs_nom_init = dwe.scenario_initial_state("cuk_stewart")
    cs_pres_init = dwe.scenario_initial_state("cuk_stewart", I_E_over_I_pres=1.0)
    B_crit_cs_g105_pres = find_B_crit("cuk_stewart", 0.05, "monopole_s2", 0.5, 1.0, 1.05, 10000.0, True, 1600.0, I_E_over_I_pres=1.0)
    for tag, B_val, P_val, I_rat in [
        ("nominal_1.44Ip", B_crit_cs_g105, cs_nom_init["P_E0_hr"], cs_nom_init["I_E_over_I_pres"]),
        ("present_1.00Ip", B_crit_cs_g105_pres, cs_pres_init["P_E0_hr"], 1.0),
    ]:
        for rho0_c in [1e-4, 1e-6, 1e-8]:
            r_c = dwe.analyze_wind_streamline(
                B0_G=B_val, T0_K=10000.0, rho0_g_cm3=rho0_c, P_rot_hr=P_val,
                R_BL_RE=1.15, gamma=1.05, mu_mp=28.0, s=2.0,
                ion_mode="molecular", sigma_sio_mode="born",
                alkali_condense_T_K=1600.0, n_pts=100,
            )
            g105_coupling.append({
                "inertia_case": tag,
                "I_E_over_I_pres": round(I_rat, 3),
                "P_E0_hr": round(P_val, 2),
                "B0_G": round(B_val, 1),
                "rho0": rho0_c, "wd_ok": r_c["wd_ok"],
                "ReM_A_at_rA": r_c.get("ReM_A_at_rA", np.nan),
                "ReM_O_at_rA": r_c.get("ReM_O_at_rA", np.nan),
                "coupled_to_rA": r_c.get("coupled_to_rA", False),
                "rA_r0": r_c.get("rA_r0", np.nan),
                "reason": r_c.get("reason", "ok"),
            })

    return {
        "rk4_convergence": conv_rows,
        "streamline_grid_convergence": grid_conv,
        "microphysics_sensitivity": micro_rows,
        "evolution_sensitivity": evo_sens,
        "extra_B_crit": extra_bcrit,
        "pure_mass_loss_baseline": {
            "dL_B1mG_LEM": round(ev_b0_nomag["dL_LEM"], 5),
            "M_w_B1mG_ML": round(ev_b0_nomag["M_w_tot_ML"], 4),
            "dL_B8kG_LEM": round(ev_8k_cs["dL_LEM"], 5),
            "mag_torque_boost_LEM": round(ev_8k_cs["dL_LEM"] - ev_b0_nomag["dL_LEM"], 5),
            "mag_torque_boost_frac_Ltot": round((ev_8k_cs["dL_LEM"] - ev_b0_nomag["dL_LEM"]) / 2.2, 5),
            "dL_B0_off_LEM": round(ev_b0["dL_LEM"], 5),
        },
        "gamma105_Bcrit_coupling": g105_coupling,
    }


def run_inertia_and_initial_state_dependence() -> dict:
    """Quantify dependence on proto-Earth moment of inertia I_E / I_E_PRESENT and impact initial states.

    Sweeps I_E / I_E_PRESENT from 1.0 (present Earth) through Lock & Stewart (2017) post-impact
    values (1.2-1.6, up to ~2.0-2.1 for hot unstratified vaporized bodies) to nominal I_frac*M_E*R_BL^2
    (1.359, 1.439, 1.941, 2.721), plus compact present-Earth baseline (R_BL=1.0 R_E, I_E=1.0 I_pres),
    present-Earth inflow-credited budgets, ambipolar streamline coupling at finite gamma=1.15 B_crit,
    fixed-inertia R_BL cross-section, and impact-case initial disk state (L_0, M_D0, r_D0) sensitivity.
    """
    rD_dec = 0.5**2 * dwe.G_N * dwe.M_E * (28.0 * ion.M_P) / (3.0 * ion.K_B * 4000.0)

    def _disk_end_JD(sc_d: dict) -> tuple[float, float, float]:
        R_BL = sc_d["R_BL_RE"] * dwe.R_E
        rD0 = sc_d["r_D0_RE"] * dwe.R_E
        MD_dec = sc_d["M_D0_ML"] * dwe.M_L * (np.sqrt(rD0) - np.sqrt(R_BL)) / (np.sqrt(rD_dec) - np.sqrt(R_BL))
        if MD_dec >= dwe.M_L:
            MD_end, rD_end = MD_dec, rD_dec
        else:
            MD_end = dwe.M_L
            rD_end = (np.sqrt(R_BL) + sc_d["M_D0_ML"] * (np.sqrt(rD0) - np.sqrt(R_BL))) ** 2
        JD_end = MD_end * np.sqrt(dwe.G_N * dwe.M_E * rD_end) / dwe.L_EM
        return MD_end / dwe.M_L, rD_end / dwe.R_E, JD_end

    def _floor_for_I(sc_d: dict, I_ratio: float, T_K: float, gam: float) -> tuple[float, float]:
        R_BL = sc_d["R_BL_RE"] * dwe.R_E
        vK = np.sqrt(dwe.G_N * dwe.M_E / R_BL)
        OmK = np.sqrt(dwe.G_N * dwe.M_E / R_BL**3)
        I_E = I_ratio * dwe.I_E_PRESENT
        _, _, JD_end = _disk_end_JD(sc_d)
        h0 = (gam * ion.K_B * T_K / (28.0 * ion.M_P * vK**2)) / (gam - 1.0)
        fq = 0.0 if h0 >= 1.0 else float(brentq(lambda f: wd.bead_on_wire_barrier(f) - h0, 1e-9, 0.999999))
        return fq * OmK * I_E / dwe.L_EM + JD_end, fq

    def _eos_floor_for_I(sc_d: dict, I_ratio: float, T_in_K: float, gam: float) -> tuple[float, float]:
        R_BL = sc_d["R_BL_RE"] * dwe.R_E
        vK = np.sqrt(dwe.G_N * dwe.M_E / R_BL)
        OmK = np.sqrt(dwe.G_N * dwe.M_E / R_BL**3)
        I_E = I_ratio * dwe.I_E_PRESENT
        _, _, JD_end = _disk_end_JD(sc_d)
        def bar(fv: float) -> float:
            Tv = dwe._get_cached_eos_tbl(T_in_K, 0.5 * vK**2 * (1.0 - fv) ** 2)
            return wd.bead_on_wire_barrier(fv) - (gam * ion.K_B * Tv / (28.0 * ion.M_P * vK**2)) / (gam - 1.0)
        fq = 0.0 if bar(1e-6) <= 0 else (1.0 if bar(0.9999) >= 0 else float(brentq(bar, 1e-6, 0.9999)))
        T_q = dwe._get_cached_eos_tbl(T_in_K, 0.5 * vK**2 * (1.0 - fq) ** 2)
        return fq * OmK * I_E / dwe.L_EM + JD_end, T_q

    # 1. Exact summary of nominal scenarios and crossover / breakup inertias
    scenario_summary = []
    crossovers: dict[str, dict] = {}
    for sc_name in ["canonical", "cuk_stewart", "half_earths", "synestia"]:
        sc_d = dwe.IMPACT_SCENARIOS[sc_name]
        in_nom = dwe.scenario_initial_state(sc_name)
        in_pres = dwe.scenario_initial_state(sc_name, I_E_over_I_pres=1.0)
        MD_end, _, JD_end = _disk_end_JD(sc_d)
        I_min_cap = (sc_d["L_tot_LEM"] * dwe.L_EM - in_nom["J_D0"]) / (0.98 * in_nom["Om_K_BL"]) / dwe.I_E_PRESENT
        scenario_summary.append({
            "scenario": sc_name,
            "L_tot0_LEM": sc_d["L_tot_LEM"],
            "M_D0_ML": sc_d["M_D0_ML"],
            "r_D0_RE": sc_d["r_D0_RE"],
            "R_BL_RE": sc_d["R_BL_RE"],
            "I_frac_nom": sc_d["I_frac"],
            "J_D0_LEM": round(in_nom["J_D0_LEM"], 3),
            "J_E0_nom_LEM": round(in_nom["J_E0_LEM"], 3),
            "J_D_end_LEM": round(JD_end, 3),
            "M_D_end_ML": round(MD_end, 3),
            "P_K_BL_hr": round(in_nom["P_K_hr"], 2),
            "I_nom_over_I_pres": round(in_nom["I_E_over_I_pres"], 3),
            "f_rot0_nom": round(in_nom["f_rot0"], 3),
            "P_E0_nom_hr": round(in_nom["P_E0_hr"], 2),
            "L_tot0_presI_LEM": round(in_pres["L_tot_actual_LEM"], 3),
            "f_rot0_presI": round(in_pres["f_rot0"], 3),
            "P_E0_presI_hr": round(in_pres["P_E0_hr"], 2),
            "hit_breakup_cap_presI": in_pres["hit_breakup_cap"],
            "I_min_uncapped_over_I_pres": round(I_min_cap, 3),
        })
        if sc_name != "canonical":
            cx = {"I_min_uncapped_over_I_pres": round(I_min_cap, 4)}
            R_BL = sc_d["R_BL_RE"] * dwe.R_E
            vK = np.sqrt(dwe.G_N * dwe.M_E / R_BL)
            OmK = np.sqrt(dwe.G_N * dwe.M_E / R_BL**3)
            for gam, key in [(1.116, "g1116_10kK"), (1.15, "g115_10kK"), (1.20, "g120_10kK")]:
                h0 = (gam * ion.K_B * 10000.0 / (28.0 * ion.M_P * vK**2)) / (gam - 1.0)
                fq = float(brentq(lambda f: wd.bead_on_wire_barrier(f) - h0, 1e-9, 0.999999))
                cx[key] = round(((1.0 - JD_end) * dwe.L_EM / (fq * OmK)) / dwe.I_E_PRESENT, 4)
            for gam, key in [(1.15, "g115_EOS4kK"), (1.20, "g120_EOS4kK")]:
                lf1, _ = _eos_floor_for_I(sc_d, 1.0, 4000.0, gam)
                JE_unit = lf1 - JD_end
                cx[key] = round((1.0 - JD_end) / JE_unit, 4)
            crossovers[sc_name] = cx

    # 2. Full inertia sweep table across scenarios
    sweep_grid = {
        "canonical":   [1.00, 1.20, 1.3594],
        "cuk_stewart": [1.00, 1.10, 1.20, 1.30, 1.40, 1.4394, 1.60],
        "half_earths": [1.00, 1.10, 1.20, 1.40, 1.60, 1.9412],
        "synestia":    [1.00, 1.1530, 1.20, 1.40, 1.60, 2.00, 2.7207],
    }
    inertia_rows = []
    for sc_name, ratios in sweep_grid.items():
        sc_d = dwe.IMPACT_SCENARIOS[sc_name]
        in_nom = dwe.scenario_initial_state(sc_name)
        nom_ratio = in_nom["I_E_over_I_pres"]
        for rat in ratios:
            is_nom = abs(rat - nom_ratio) < 2e-3
            I_use = nom_ratio if is_nom else rat
            st0 = dwe.scenario_initial_state(sc_name, I_E_over_I_pres=I_use)
            Lf115, fq115 = _floor_for_I(sc_d, I_use, 10000.0, 1.15)
            Lf120, _ = _floor_for_I(sc_d, I_use, 10000.0, 1.20)
            Lf_eos115, Tq_eos115 = _eos_floor_for_I(sc_d, I_use, 4000.0, 1.15)
            Lf_eos120, _ = _eos_floor_for_I(sc_d, I_use, 4000.0, 1.20)
            _, _, JD_end = _disk_end_JD(sc_d)
            Tcr115 = float(brentq(lambda T: _floor_for_I(sc_d, I_use, T, 1.15)[0] - 1.0, 100.0, 60000.0)) if JD_end < 1.0 else np.inf
            Tcr120 = float(brentq(lambda T: _floor_for_I(sc_d, I_use, T, 1.20)[0] - 1.0, 100.0, 60000.0)) if JD_end < 1.0 else np.inf

            ev1M = dwe.evolve_disk_with_wind(
                sc_name, 1e6, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
                geometry="monopole_s2", eps_w=1.0, gamma=1.15,
                T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
                t_max_hr=2000.0, max_step_hr=1.0, I_E_over_I_pres=I_use,
            )
            ev1M_eos = dwe.evolve_disk_with_wind(
                sc_name, 1e6, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
                geometry="monopole_s2", eps_w=1.0, gamma=1.15,
                T_BL_fixed_K=None, T_in_BL_K=4000.0, enforce_coupling_cutoff=True, T_freeze_K=1600.0,
                t_max_hr=2000.0, max_step_hr=1.0, I_E_over_I_pres=I_use,
            )
            ev8k = dwe.evolve_disk_with_wind(
                sc_name, 8e3, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
                geometry="monopole_s2", eps_w=1.0, gamma=1.15,
                T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
                t_max_hr=2000.0, max_step_hr=1.0, I_E_over_I_pres=I_use,
            )
            ev1m = dwe.evolve_disk_with_wind(
                sc_name, 1e-3, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
                geometry="monopole_s2", eps_w=1.0, gamma=1.15,
                T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
                t_max_hr=2000.0, max_step_hr=1.0, I_E_over_I_pres=I_use,
            )
            ev8k_eos = dwe.evolve_disk_with_wind(
                sc_name, 8e3, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
                geometry="monopole_s2", eps_w=1.0, gamma=1.15,
                T_BL_fixed_K=None, T_in_BL_K=4000.0, enforce_coupling_cutoff=True, T_freeze_K=1600.0,
                t_max_hr=2000.0, max_step_hr=1.0, I_E_over_I_pres=I_use,
            )

            if sc_name == "canonical":
                bc115_m = bc115_d = bc115_s3 = bc105_m = bc105_d = bc105_s3 = bc105_q = np.nan
            else:
                bc115_m = find_B_crit(sc_name, 0.05, "monopole_s2", 0.5, 1.0, 1.15, 10000.0, False, 0.0, I_E_over_I_pres=I_use) / 1e3
                bc115_d = (find_B_crit(sc_name, 0.05, "dipole", 0.5, 1.0, 1.15, 10000.0, False, 0.0, I_E_over_I_pres=I_use) / 1e3) if np.isfinite(bc115_m) else np.inf
                bc115_s3 = (find_B_crit(sc_name, 0.05, "superradial_s3", 0.5, 1.0, 1.15, 10000.0, False, 0.0, I_E_over_I_pres=I_use) / 1e3) if np.isfinite(bc115_m) else np.inf
                bc105_m = find_B_crit(sc_name, 0.05, "monopole_s2", 0.5, 1.0, 1.05, 10000.0, True, 1600.0, I_E_over_I_pres=I_use) / 1e3
                bc105_d = find_B_crit(sc_name, 0.05, "dipole", 0.5, 1.0, 1.05, 10000.0, True, 1600.0, I_E_over_I_pres=I_use) / 1e3
                bc105_s3 = find_B_crit(sc_name, 0.05, "superradial_s3", 0.5, 1.0, 1.05, 10000.0, True, 1600.0, I_E_over_I_pres=I_use) / 1e3
                bc105_q = find_B_crit(sc_name, 0.05, "quadrupole", 0.5, 1.0, 1.05, 10000.0, True, 1600.0, I_E_over_I_pres=I_use) / 1e3

            inertia_rows.append({
                "scenario": sc_name,
                "R_BL_RE": sc_d["R_BL_RE"],
                "is_nominal_I": is_nom,
                "I_E_over_I_pres": round(I_use, 4),
                "I_eff_over_MRBL2": round(st0["I_eff_over_MRBL2"], 4),
                "L_tot0_req_LEM": sc_d["L_tot_LEM"],
                "L_tot0_act_LEM": round(st0["L_tot_actual_LEM"], 3),
                "hit_breakup_cap": st0["hit_breakup_cap"],
                "f_rot0": round(st0["f_rot0"], 3),
                "P_E0_hr": round(st0["P_E0_hr"], 2),
                "L_floor_10kK_g115_LEM": round(Lf115, 3),
                "L_end_1MG_rk4_g115_LEM": round(ev1M["L_end_LEM"], 3),
                "L_floor_10kK_g120_LEM": round(Lf120, 3),
                "L_floor_EOS4kK_g115_LEM": round(Lf_eos115, 3),
                "L_end_1MG_rk4_EOS4kK_LEM": round(ev1M_eos["L_end_LEM"], 3),
                "L_floor_EOS4kK_g120_LEM": round(Lf_eos120, 3),
                "T_BL_crit_g115_K": round(Tcr115, 0) if np.isfinite(Tcr115) else np.inf,
                "T_BL_crit_g120_K": round(Tcr120, 0) if np.isfinite(Tcr120) else np.inf,
                "dL_8kG_10kK_g115_LEM": round(ev8k["dL_LEM"], 4),
                "f_rot_end_8kG": round(st0["P_K_hr"] / ev8k["P_E_end_hr"], 3) if np.isfinite(ev8k["P_E_end_hr"]) else 0.0,
                "exceeds_breakup_8kG": bool(np.isfinite(ev8k["P_E_end_hr"]) and (st0["P_K_hr"] / ev8k["P_E_end_hr"]) >= 1.0),
                "dL_1mG_10kK_g115_LEM": round(ev1m["dL_LEM"], 4),
                "mag_boost_8kG_LEM": round(ev8k["dL_LEM"] - ev1m["dL_LEM"], 4),
                "dL_8kG_EOS4kK_LEM": round(ev8k_eos["dL_LEM"], 4),
                "B_crit_10kK_g115_mono_kG": round(bc115_m, 1) if np.isfinite(bc115_m) else bc115_m,
                "B_crit_10kK_g115_dip_kG": round(bc115_d, 1) if np.isfinite(bc115_d) else bc115_d,
                "B_crit_10kK_g115_s3_kG": round(bc115_s3, 1) if np.isfinite(bc115_s3) else bc115_s3,
                "B_crit_10kK_g105_mono_kG": round(bc105_m, 1) if np.isfinite(bc105_m) else bc105_m,
                "B_crit_10kK_g105_dip_kG": round(bc105_d, 1) if np.isfinite(bc105_d) else bc105_d,
                "B_crit_10kK_g105_s3_kG": round(bc105_s3, 1) if np.isfinite(bc105_s3) else bc105_s3,
                "B_crit_10kK_g105_quad_kG": round(bc105_q, 1) if np.isfinite(bc105_q) else bc105_q,
                "P_E_end_1MG_hr": round(ev1M["P_E_end_hr"], 2),
                "M_D_end_1MG_ML": round(ev1M["M_D_end_ML"], 3),
                "cons_err_L_1MG": ev1M["cons_err_L"],
            })

    # 3. Compact present-Earth baseline (R_BL = 1.00 R_E AND I_E = 1.00 I_pres)
    compact_present_earth = []
    for sc_name in ["canonical", "cuk_stewart", "half_earths", "synestia"]:
        sc_c = dict(dwe.IMPACT_SCENARIOS[sc_name])
        sc_c["R_BL_RE"] = 1.00
        st0 = dwe.scenario_initial_state(sc_c, I_E_over_I_pres=1.0)
        Lf115, _ = _floor_for_I(sc_c, 1.0, 10000.0, 1.15)
        Lf120, _ = _floor_for_I(sc_c, 1.0, 10000.0, 1.20)
        Lf_eos115, _ = _eos_floor_for_I(sc_c, 1.0, 4000.0, 1.15)
        _, _, JD_end = _disk_end_JD(sc_c)
        Tcr115 = float(brentq(lambda T: _floor_for_I(sc_c, 1.0, T, 1.15)[0] - 1.0, 100.0, 60000.0)) if JD_end < 1.0 else np.inf
        Tcr120 = float(brentq(lambda T: _floor_for_I(sc_c, 1.0, T, 1.20)[0] - 1.0, 100.0, 60000.0)) if JD_end < 1.0 else np.inf
        ev1M = dwe.evolve_disk_with_wind(sc_c, 1e6, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
                                         geometry="monopole_s2", eps_w=1.0, gamma=1.15,
                                         T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
                                         t_max_hr=2000.0, max_step_hr=1.0, I_E_over_I_pres=1.0)
        ev8k = dwe.evolve_disk_with_wind(sc_c, 8e3, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
                                         geometry="monopole_s2", eps_w=1.0, gamma=1.15,
                                         T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
                                         t_max_hr=2000.0, max_step_hr=1.0, I_E_over_I_pres=1.0)
        bc105_m = np.nan if sc_name == "canonical" else find_B_crit(sc_c, 0.05, "monopole_s2", 0.5, 1.0, 1.05, 10000.0, True, 1600.0, I_E_over_I_pres=1.0) / 1e3
        compact_present_earth.append({
            "scenario": sc_name, "R_BL_RE": 1.00, "I_E_over_I_pres": 1.00,
            "L_tot0_act_LEM": round(st0["L_tot_actual_LEM"], 3),
            "hit_breakup_cap": st0["hit_breakup_cap"],
            "f_rot0": round(st0["f_rot0"], 3), "P_E0_hr": round(st0["P_E0_hr"], 2),
            "L_floor_10kK_g115_LEM": round(Lf115, 3), "L_end_1MG_rk4_g115_LEM": round(ev1M["L_end_LEM"], 3),
            "L_floor_10kK_g120_LEM": round(Lf120, 3), "L_floor_EOS4kK_g115_LEM": round(Lf_eos115, 3),
            "T_BL_crit_g115_K": round(Tcr115, 0), "T_BL_crit_g120_K": round(Tcr120, 0),
            "dL_8kG_10kK_g115_LEM": round(ev8k["dL_LEM"], 4),
            "B_crit_10kK_g105_mono_kG": round(bc105_m, 1) if np.isfinite(bc105_m) else bc105_m,
        })

    # 4. Present-Earth inertia (I_E = 1.0 I_pres) with 4000 K inflow-enthalpy credits
    presI_inflow_credits = []
    for sc_name in ["cuk_stewart", "half_earths", "synestia"]:
        for mode in ["enthalpy", "enthalpy_credit_real_vapor", "enthalpy_credit_inflow"]:
            ev8k = dwe.evolve_disk_with_wind(sc_name, 8e3, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
                                             geometry="monopole_s2", eps_w=1.0, gamma=1.15,
                                             T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
                                             t_max_hr=2000.0, max_step_hr=1.0,
                                             energy_budget_mode=mode, I_E_over_I_pres=1.0)
            bc115_m = find_B_crit(sc_name, 0.05, "monopole_s2", 0.5, 1.0, 1.15, 10000.0, False, 0.0,
                                  energy_budget_mode=mode, I_E_over_I_pres=1.0) / 1e3
            bc105_m = find_B_crit(sc_name, 0.05, "monopole_s2", 0.5, 1.0, 1.05, 10000.0, True, 1600.0,
                                  energy_budget_mode=mode, I_E_over_I_pres=1.0) / 1e3
            presI_inflow_credits.append({
                "scenario": sc_name, "energy_budget_mode": mode,
                "dL_8kG_10kK_g115_LEM": round(ev8k["dL_LEM"], 4),
                "B_crit_10kK_g115_mono_kG": round(bc115_m, 1),
                "B_crit_10kK_g105_mono_kG": round(bc105_m, 1),
            })

    # 5. Ambipolar streamline coupling at finite gamma=1.15 B_crit for low-inertia cases
    presI_g115_coupling = []
    for sc_name, I_rat in [("cuk_stewart", 1.0), ("half_earths", 1.0), ("synestia", 1.0), ("synestia", 1.2)]:
        sc_d = dwe.IMPACT_SCENARIOS[sc_name]
        st0 = dwe.scenario_initial_state(sc_name, I_E_over_I_pres=I_rat)
        bc_G = find_B_crit(sc_name, 0.05, "monopole_s2", 0.5, 1.0, 1.15, 10000.0, False, 0.0, I_E_over_I_pres=I_rat)
        for rho0_c in [1e-4, 1e-6, 1e-8]:
            rc = dwe.analyze_wind_streamline(
                B0_G=bc_G, T0_K=10000.0, rho0_g_cm3=rho0_c, P_rot_hr=st0["P_E0_hr"],
                R_BL_RE=sc_d["R_BL_RE"], gamma=1.15, mu_mp=28.0, s=2.0,
                ion_mode="molecular", sigma_sio_mode="born",
                alkali_condense_T_K=1600.0, n_pts=100,
            )
            presI_g115_coupling.append({
                "scenario": sc_name, "I_E_over_I_pres": I_rat, "P_E0_hr": round(st0["P_E0_hr"], 2),
                "B_crit_g115_kG": round(bc_G / 1e3, 1), "rho0": rho0_c, "wd_ok": rc["wd_ok"],
                "rA_r0": round(rc["rA_r0"], 2) if rc["wd_ok"] else np.nan,
                "r_dec_eff10": round(rc["r_dec_eff10"], 2) if rc["wd_ok"] else np.nan,
                "ReM_A_at_rA": rc.get("ReM_A_at_rA", np.nan),
                "coupled_to_rA": rc.get("coupled_to_rA", False),
            })

    # 6. Initial-state sensitivity (disk mass M_D0, radius r_D0, and L_tot0 within cited literature ranges)
    init_sens_rows = []
    init_cases = [
        ("cuk_stewart (nom: L=2.2, MD=2.5, rD=2.5)", "cuk_stewart", {}),
        ("CS low disk mass (MD=1.5 ML)", "cuk_stewart", {"M_D0_ML": 1.5}),
        ("CS high disk mass (MD=3.5 ML)", "cuk_stewart", {"M_D0_ML": 3.5}),
        ("CS compact disk (rD=2.0 R_E)", "cuk_stewart", {"r_D0_RE": 2.0}),
        ("CS extended disk (rD=3.0 R_E)", "cuk_stewart", {"r_D0_RE": 3.0}),
        ("CS lower AM (L=1.8 L_EM)", "cuk_stewart", {"L_tot_LEM": 1.8}),
        ("half_earths (nom: L=2.3, MD=4.0, rD=3.0)", "half_earths", {}),
        ("HE lower disk mass (MD=2.0 ML; Canup+2021 low)", "half_earths", {"M_D0_ML": 2.0}),
        ("HE higher disk mass (MD=5.0 ML; Canup+2021 high)", "half_earths", {"M_D0_ML": 5.0}),
        ("HE compact disk (rD=2.5 R_E)", "half_earths", {"r_D0_RE": 2.5}),
        ("synestia (nom: L=2.7, MD=5.0, rD=3.0)", "synestia", {}),
        ("Syn lower disk mass (MD=3.0 ML)", "synestia", {"M_D0_ML": 3.0}),
        ("Syn lower AM (L=2.2 L_EM)", "synestia", {"L_tot_LEM": 2.2}),
    ]
    for label, base_sc, overrides in init_cases:
        for I_tag, I_override in [("nominal_I", None), ("I_1.4_Ip", 1.4), ("I_1.0_Ip", 1.0)]:
            if I_tag == "I_1.4_Ip" and base_sc == "cuk_stewart":
                continue  # nominal CS is already 1.439 I_pres
            sc_c = dict(dwe.IMPACT_SCENARIOS[base_sc])
            sc_c.update(overrides)
            st0 = dwe.scenario_initial_state(sc_c, I_E_over_I_pres=I_override)
            I_rat = st0["I_E_over_I_pres"]
            Lf115, _ = _floor_for_I(sc_c, I_rat, 10000.0, 1.15)
            Lf120, _ = _floor_for_I(sc_c, I_rat, 10000.0, 1.20)
            MD_end, _, JD_end = _disk_end_JD(sc_c)
            Tcr115 = float(brentq(lambda T: _floor_for_I(sc_c, I_rat, T, 1.15)[0] - 1.0, 100.0, 60000.0)) if JD_end < 1.0 else np.inf
            ev8k = dwe.evolve_disk_with_wind(sc_c, 8e3, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
                                             geometry="monopole_s2", eps_w=1.0, gamma=1.15,
                                             T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
                                             t_max_hr=2000.0, max_step_hr=1.0, I_E_over_I_pres=I_override)
            bc115_m = find_B_crit(sc_c, 0.05, "monopole_s2", 0.5, 1.0, 1.15, 10000.0, False, 0.0, I_E_over_I_pres=I_override) / 1e3
            bc105_m = find_B_crit(sc_c, 0.05, "monopole_s2", 0.5, 1.0, 1.05, 10000.0, True, 1600.0, I_E_over_I_pres=I_override) / 1e3
            init_sens_rows.append({
                "case": label, "base_scenario": base_sc, "inertia_model": I_tag,
                "R_BL_RE": sc_c["R_BL_RE"], "I_E_over_I_pres": round(I_rat, 3),
                "L_tot0_act_LEM": round(st0["L_tot_actual_LEM"], 3),
                "hit_breakup_cap": st0["hit_breakup_cap"],
                "P_E0_hr": round(st0["P_E0_hr"], 2),
                "M_D0_ML": sc_c["M_D0_ML"], "r_D0_RE": sc_c["r_D0_RE"],
                "M_D_end_ML": round(MD_end, 3), "J_D_end_LEM": round(JD_end, 3),
                "L_floor_10kK_g115_LEM": round(Lf115, 3),
                "L_floor_10kK_g120_LEM": round(Lf120, 3),
                "T_BL_crit_g115_K": round(Tcr115, 0) if np.isfinite(Tcr115) else np.inf,
                "dL_8kG_10kK_g115_LEM": round(ev8k["dL_LEM"], 4),
                "B_crit_10kK_g115_mono_kG": round(bc115_m, 1) if np.isfinite(bc115_m) else np.inf,
                "B_crit_10kK_g105_mono_kG": round(bc105_m, 1) if np.isfinite(bc105_m) else np.inf,
            })

    # 7. Lock & Stewart (2017)-calibrated two-zone differentiated inertia I_LS(R_BL) across R_BL in [1.00, 1.75] R_E
    ls_twozone_rows = []
    ls_twozone_crossovers: dict[str, float] = {}
    for sc_name in ["cuk_stewart", "half_earths", "synestia"]:
        sc_nom = dwe.IMPACT_SCENARIOS[sc_name]
        def _lf_ls(rbl_v: float, T_K: float, gam: float) -> float:
            sc_t = dict(sc_nom)
            sc_t["R_BL_RE"] = rbl_v
            return _floor_for_I(sc_t, dwe.ls_twozone_inertia_ratio(rbl_v), T_K, gam)[0]
        for gam, gtag in [(1.15, "g115"), (1.20, "g120")]:
            k_cx = f"{sc_name}_{gtag}"
            if _lf_ls(1.0, 10000.0, gam) > 1.0 > _lf_ls(2.2, 10000.0, gam):
                ls_twozone_crossovers[k_cx] = round(float(brentq(lambda r: _lf_ls(r, 10000.0, gam) - 1.0, 1.0, 2.2)), 4)
            else:
                ls_twozone_crossovers[k_cx] = np.nan
        for rbl in [1.00, 1.15, 1.30, 1.50, 1.75]:
            I_ls = dwe.ls_twozone_inertia_ratio(rbl)
            sc_c = dict(sc_nom)
            sc_c["R_BL_RE"] = rbl
            st0 = dwe.scenario_initial_state(sc_c, I_E_over_I_pres=I_ls)
            MD_end, _, JD_end = _disk_end_JD(sc_c)
            Lf115, _ = _floor_for_I(sc_c, I_ls, 10000.0, 1.15)
            Lf120, _ = _floor_for_I(sc_c, I_ls, 10000.0, 1.20)
            Lf_eos115, _ = _eos_floor_for_I(sc_c, I_ls, 4000.0, 1.15)
            Tcr115 = float(brentq(lambda T: _floor_for_I(sc_c, I_ls, T, 1.15)[0] - 1.0, 100.0, 60000.0)) if JD_end < 1.0 else np.inf
            Tcr120 = float(brentq(lambda T: _floor_for_I(sc_c, I_ls, T, 1.20)[0] - 1.0, 100.0, 60000.0)) if JD_end < 1.0 else np.inf
            ev1M = dwe.evolve_disk_with_wind(sc_c, 1e6, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
                                             geometry="monopole_s2", eps_w=1.0, gamma=1.15,
                                             T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
                                             t_max_hr=2000.0, max_step_hr=1.0, I_E_over_I_pres=I_ls)
            ev8k = dwe.evolve_disk_with_wind(sc_c, 8e3, alpha=0.05, h_disk=0.5, f_wind_frac=0.5,
                                             geometry="monopole_s2", eps_w=1.0, gamma=1.15,
                                             T_BL_fixed_K=10000.0, enforce_coupling_cutoff=False,
                                             t_max_hr=2000.0, max_step_hr=1.0, I_E_over_I_pres=I_ls)
            bc115_m = find_B_crit(sc_c, 0.05, "monopole_s2", 0.5, 1.0, 1.15, 10000.0, False, 0.0, I_E_over_I_pres=I_ls) / 1e3
            bc115_d = (find_B_crit(sc_c, 0.05, "dipole", 0.5, 1.0, 1.15, 10000.0, False, 0.0, I_E_over_I_pres=I_ls) / 1e3) if np.isfinite(bc115_m) else np.inf
            bc105_m = find_B_crit(sc_c, 0.05, "monopole_s2", 0.5, 1.0, 1.05, 10000.0, True, 1600.0, I_E_over_I_pres=I_ls) / 1e3
            bc105_d = find_B_crit(sc_c, 0.05, "dipole", 0.5, 1.0, 1.05, 10000.0, True, 1600.0, I_E_over_I_pres=I_ls) / 1e3
            ls_twozone_rows.append({
                "scenario": sc_name, "is_nominal_RBL": bool(abs(rbl - sc_nom["R_BL_RE"]) < 1e-6),
                "R_BL_RE": rbl, "I_LS_over_I_pres": round(I_ls, 4),
                "I_LS_over_MRBL2": round(st0["I_eff_over_MRBL2"], 4),
                "L_tot0_act_LEM": round(st0["L_tot_actual_LEM"], 3),
                "hit_breakup_cap": st0["hit_breakup_cap"],
                "f_rot0": round(st0["f_rot0"], 3), "P_E0_hr": round(st0["P_E0_hr"], 2),
                "f_rot_end_8kG": round(st0["P_K_hr"] / ev8k["P_E_end_hr"], 3),
                "L_floor_10kK_g115_LEM": round(Lf115, 3),
                "L_end_1MG_rk4_g115_LEM": round(ev1M["L_end_LEM"], 3),
                "L_floor_10kK_g120_LEM": round(Lf120, 3),
                "L_floor_EOS4kK_g115_LEM": round(Lf_eos115, 3),
                "T_BL_crit_g115_K": round(Tcr115, 0), "T_BL_crit_g120_K": round(Tcr120, 0),
                "dL_8kG_10kK_g115_LEM": round(ev8k["dL_LEM"], 4),
                "B_crit_10kK_g115_mono_kG": round(bc115_m, 1) if np.isfinite(bc115_m) else np.inf,
                "B_crit_10kK_g115_dip_kG": round(bc115_d, 1) if np.isfinite(bc115_d) else np.inf,
                "B_crit_10kK_g105_mono_kG": round(bc105_m, 1) if np.isfinite(bc105_m) else np.inf,
                "B_crit_10kK_g105_dip_kG": round(bc105_d, 1) if np.isfinite(bc105_d) else np.inf,
            })

    # 8. Alpha scaling of finite gamma=1.15 B_crit at present-Earth inertia (1.0 I_pres)
    alpha_presI_rows = []
    for sc_name in ["cuk_stewart", "half_earths", "synestia"]:
        for alpha in [1e-4, 1e-3, 1e-2, 5e-2, 1e-1]:
            for geom in ["monopole_s2", "dipole"]:
                bc115 = find_B_crit(sc_name, alpha, geom, 0.5, 1.0, 1.15, 10000.0, False, 0.0, I_E_over_I_pres=1.0) / 1e3
                bc105 = find_B_crit(sc_name, alpha, geom, 0.5, 1.0, 1.05, 10000.0, True, 1600.0, I_E_over_I_pres=1.0) / 1e3
                alpha_presI_rows.append({
                    "scenario": sc_name, "R_BL_RE": dwe.IMPACT_SCENARIOS[sc_name]["R_BL_RE"],
                    "I_E_over_I_pres": 1.0, "alpha": alpha, "geometry": geom,
                    "B_crit_10kK_g115_kG": round(bc115, 1),
                    "B_crit_10kK_g105_kG": round(bc105, 1),
                })

    # 9. Rapid-rotation dipolar scaling check (Matt et al. 2012, arXiv:1206.2354 Eqs. 6-7)
    matt2012_rows = []
    for I_label, I_fn in [
        ("nominal", lambda s: None),
        ("present_1.0Ip", lambda s: 1.0),
        ("ls_twozone", lambda s: dwe.ls_twozone_inertia_ratio(dwe.IMPACT_SCENARIOS[s]["R_BL_RE"])),
    ]:
        for gamma_m, cut_m, Tfr_m in [(1.15, False, 0.0), (1.05, True, 1600.0)]:
            for sc_name in ["cuk_stewart", "half_earths", "synestia"]:
                I_use = I_fn(sc_name)
                st0 = dwe.scenario_initial_state(sc_name, I_E_over_I_pres=I_use)
                bc_mp08 = find_B_crit(sc_name, 0.05, "dipole", 0.5, 1.0, gamma_m, 10000.0,
                                      cut_m, Tfr_m, I_E_over_I_pres=I_use) / 1e3
                bc_m12 = find_B_crit(sc_name, 0.05, "dipole_matt2012", 0.5, 1.0, gamma_m, 10000.0,
                                     cut_m, Tfr_m, I_E_over_I_pres=I_use) / 1e3
                ratio = (bc_m12 / bc_mp08) if (np.isfinite(bc_mp08) and np.isfinite(bc_m12)) else np.nan
                matt2012_rows.append({
                    "inertia_model": I_label, "scenario": sc_name,
                    "R_BL_RE": dwe.IMPACT_SCENARIOS[sc_name]["R_BL_RE"],
                    "I_E_over_I_pres": round(st0["I_E_over_I_pres"], 4),
                    "f_rot0": round(st0["f_rot0"], 3),
                    "gamma": gamma_m,
                    "B_crit_MP08_kG": round(bc_mp08, 1) if np.isfinite(bc_mp08) else bc_mp08,
                    "B_crit_Matt2012_kG": round(bc_m12, 1) if np.isfinite(bc_m12) else bc_m12,
                    "ratio_Matt12_over_MP08": round(ratio, 2) if np.isfinite(ratio) else np.nan,
                })

    return {
        "scenario_initial_states": scenario_summary,
        "crossover_I_over_I_pres": crossovers,
        "inertia_sweep": inertia_rows,
        "compact_present_earth": compact_present_earth,
        "present_earth_inflow_credits": presI_inflow_credits,
        "present_earth_g115_coupling": presI_g115_coupling,
        "initial_state_sensitivity": init_sens_rows,
        "ls_twozone_rbl": ls_twozone_rows,
        "ls_twozone_crossovers_R_BL_RE": ls_twozone_crossovers,
        "alpha_scaling_present_earth": alpha_presI_rows,
        "matt2012_dipole_check": matt2012_rows,
    }


def main() -> None:
    t0 = time.time()
    print("[1/7] Running benchmarks...", flush=True)
    bench = run_benchmarks()
    print("[2/7] Running M-ANEOS forsterite vapor EOS diagnostics...", flush=True)
    eos_d = run_eos_diagnostics()
    print("[3/7] Running 1D Weber-Davis + non-ideal MHD streamline sweep...", flush=True)
    sl_rows = run_streamline_coupling_sweep()
    save_csv(os.path.join(HERE, "streamline_sweep.csv"), sl_rows)
    print(f"      -> {len(sl_rows)} streamline cases saved.", flush=True)
    print("[4/7] Running coupled evolution sweeps, B_crit tables, sensitivity & convergence...", flush=True)
    evo = run_evolution_sweeps()
    save_csv(os.path.join(HERE, "evolution_grid.csv"), evo["grid"])
    save_csv(os.path.join(HERE, "b_crit_table.csv"), evo["B_crit"])
    sc = run_sensitivity_and_convergence()
    save_csv(os.path.join(HERE, "microphysics_sensitivity.csv"), sc["microphysics_sensitivity"])
    save_csv(os.path.join(HERE, "evolution_sensitivity.csv"), sc["evolution_sensitivity"])
    print("[5/7] Running energy-budget comparison...", flush=True)
    eb_rows = run_energy_budget_comparison()
    save_csv(os.path.join(HERE, "energy_budget_comparison.csv"), eb_rows)
    print("[6/7] Running R_BL dependence sweep...", flush=True)
    rbl_d = run_rbl_dependence()
    save_csv(os.path.join(HERE, "rbl_dependence.csv"), rbl_d["rows"])
    print("[7/7] Running inertia & impact initial-state dependence sweeps...", flush=True)
    in_d = run_inertia_and_initial_state_dependence()
    save_csv(os.path.join(HERE, "inertia_dependence.csv"), in_d["inertia_sweep"])
    save_csv(os.path.join(HERE, "initial_state_sensitivity.csv"), in_d["initial_state_sensitivity"])
    save_csv(os.path.join(HERE, "ls_twozone_rbl.csv"), in_d["ls_twozone_rbl"])
    save_csv(os.path.join(HERE, "alpha_scaling_present_earth.csv"), in_d["alpha_scaling_present_earth"])

    all_out = {
        "runtime_sec": round(time.time() - t0, 2),
        "energy_budget_default": "enthalpy",
        "benchmarks": bench,
        "eos_diagnostics": eos_d,
        "streamline_sweep_count": len(sl_rows),
        "toroidal_tower": evo["toroidal_tower"],
        "convergence_and_sensitivity": {
            "rk4_convergence": sc["rk4_convergence"],
            "streamline_grid_convergence": sc["streamline_grid_convergence"],
            "extra_B_crit": sc["extra_B_crit"],
            "pure_mass_loss_baseline": sc["pure_mass_loss_baseline"],
            "gamma105_Bcrit_coupling": sc["gamma105_Bcrit_coupling"],
        },
        "b_crit_table": evo["B_crit"],
        "energy_budget_comparison": eb_rows,
        "rbl_dependence": rbl_d,
        "inertia_dependence": in_d,
    }
    out_json = os.path.join(HERE, "results.json")
    with open(out_json, "w") as f:
        json.dump(all_out, f, indent=2)
    print(f"DONE in {all_out['runtime_sec']:.2f} s. Wrote {out_json} and CSV tables.", flush=True)


if __name__ == "__main__":
    main()

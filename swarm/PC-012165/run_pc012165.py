"""
End-to-end production driver for PC-012165:
  Microphysical friction P_fric(v_w, gamma_w), IR-screening & thermal-mass
  uncertainty budget, WallGo->ballistic->transition-radiation bridging,
  spherical relativistic bubble-wall EOM, energy partition (kappa_wall vs
  kappa_fluid), WKB validity checks, and full convergence tables in Z2-xSM.

Usage:
  OMP_NUM_THREADS=1 python3 -u submission/PC-012165/run_pc012165.py
"""

from __future__ import annotations

import json
import math
import pathlib
import sys
import time
from typing import Any, Dict, List, Optional

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import WallGo
import xsm_model as xm
import wallgo_driver as wd
import transition_radiation as tr
import bubble_eom as beom


COLL_ROOT = pathlib.Path(".tmp/collisions")
G_STAR = 106.75


def json_clean(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {k: json_clean(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [json_clean(x) for x in obj]
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return v
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return json_clean(obj.tolist())
    return obj


def characterize_benchmark(
    name: str, mh2: float, lHS: float, lSS: float, T_n_override: float | None = None,
    daisy_resum: bool = False,
) -> Dict[str, Any]:
    inp = xm.standard_sm_inputs(mh2, lHS, lSS)
    model = xm.XSMModel(daisy_resum=daisy_resum)
    model.updateModel(inp)
    veff = model.getEffectivePotential()

    # T_c
    def dV(T: float) -> float:
        _, _, Vs, Vb = xm.find_minima_2step(veff, T)
        return Vs - Vb

    Ts = np.linspace(135.0, 15.0, 25)
    Tc = None
    pT, pD = float(Ts[0]), dV(float(Ts[0]))
    for T in Ts[1:]:
        dv = dV(float(T))
        if pD <= 0.0 and dv > 0.0:
            a, b = float(T), pT
            for _ in range(18):
                mid = 0.5 * (a + b)
                if dV(mid) > 0.0:
                    a = mid
                else:
                    b = mid
            Tc = 0.5 * (a + b)
            break
        pT, pD = float(T), dv

    if T_n_override is not None:
        Tn = T_n_override
        sm, bm, Vs, Vb = xm.find_minima_2step(veff, Tn)
        br = xm.compute_2field_bounce_S3(veff, sm, bm, Tn, n_path_iters=1)
    else:
        assert Tc is not None
        Tn = None
        best = None
        pT = Tc
        for f in [0.95, 0.90, 0.85, 0.80, 0.75, 0.70, 0.65, 0.60, 0.55, 0.50, 0.45, 0.40, 0.35, 0.30, 0.25]:
            T = Tc * f
            sm, bm, Vs, Vb = xm.find_minima_2step(veff, T)
            if sm[1] < 1.0 or bm[0] < 10.0 or Vb >= Vs:
                continue
            b = xm.compute_2field_bounce_S3(veff, sm, bm, T, n_path_iters=1)
            if 0.0 < b["S3_over_T"] < 140.0:
                lo, hi = T, pT
                for _ in range(10):
                    mid = 0.5 * (lo + hi)
                    smm, bmm, _, _ = xm.find_minima_2step(veff, mid)
                    bmr = xm.compute_2field_bounce_S3(veff, smm, bmm, mid, n_path_iters=1)
                    if bmr["S3_over_T"] > 140.0:
                        hi = mid
                    else:
                        lo = mid
                    best = (mid, smm, bmm, bmr)
                Tn = 0.5 * (lo + hi)
                break
            pT = T
        if best is None:
            raise RuntimeError(f"Could not find T_n for {name}")
        Tn, sm, bm, br = best

    dT = max(0.3, 0.01 * Tn)
    sm_p, bm_p, Vsp, Vbp = xm.find_minima_2step(veff, Tn + dT)
    sm_m, bm_m, Vsm, Vbm = xm.find_minima_2step(veff, Tn - dT)
    bp = xm.compute_2field_bounce_S3(veff, sm_p, bm_p, Tn + dT, n_path_iters=1)
    bm2 = xm.compute_2field_bounce_S3(veff, sm_m, bm_m, Tn - dT, n_path_iters=1)
    beta_H = Tn * (bp["S3_over_T"] - bm2["S3_over_T"]) / (2.0 * dT)
    ddVdT = ((Vsp - Vbp) - (Vsm - Vbm)) / (2.0 * dT)
    rho_rad = (math.pi**2 / 30.0) * G_STAR * Tn**4
    alpha_n = (br["Delta_V_eff"] - 0.25 * Tn * ddVdT) / (4.0 * rho_rad)
    V0s = float(np.asarray(np.real(veff.evaluate(xm.Fields([sm]), 0.0))).item())
    V0b = float(np.asarray(np.real(veff.evaluate(xm.Fields([bm]), 0.0))).item())
    dV0 = V0s - V0b

    species, channels, info = tr.build_xsm_spectrum_and_channels(
        model.modelParameters, float(bm[0]), float(sm[1]), Tn,
        include_thermal_mass_in_1to1=True, thermal_mass_mode="asymptotic",
    )
    species_m0, _, _ = tr.build_xsm_spectrum_and_channels(
        model.modelParameters, float(bm[0]), float(sm[1]), Tn,
        include_thermal_mass_in_1to1=False, thermal_mass_mode="asymptotic",
    )
    p_bm_lo = tr.P_BM_LO_asymptotic(species, Tn)
    p_ball_inf = tr.P_1to1_ballistic_total(species, 1e5, Tn, None, n_p=160, n_mu=80)
    p_ball_m0 = tr.P_1to1_ballistic_total(species_m0, 1e5, Tn, None, n_p=160, n_mu=80)

    # Also record WallGo top-only 1->1 ballistic contribution for exact matching!
    p_ball_top = tr.P_1to1_ballistic_species(species[0], 1e5, Tn, None, n_p=160, n_mu=80)

    return {
        "name": name,
        "mh2": mh2,
        "lHS": lHS,
        "lSS": lSS,
        "daisy_resum": daisy_resum,
        "Tc": float(Tc) if Tc is not None else None,
        "Tn": float(Tn),
        "v_h": float(bm[0]),
        "w_s": float(sm[1]),
        "v_h_over_Tn": float(bm[0] / Tn),
        "w_s_over_Tn": float(sm[1] / Tn),
        "rho_rad": float(rho_rad),
        "alpha_n": float(alpha_n),
        "Delta_V_eff": float(br["Delta_V_eff"]),
        "Delta_V_0": float(dV0),
        "P_BM_LO": float(p_bm_lo),
        "P_ball_inf_with_mth": float(p_ball_inf),
        "P_ball_inf_no_mth": float(p_ball_m0),
        "P_ball_top_inf": float(p_ball_top),
        "dV0_over_P_BM_LO": float(dV0 / p_bm_lo) if p_bm_lo > 0 else None,
        "dV0_over_P_ball": float(dV0 / p_ball_inf) if p_ball_inf > 0 else None,
        "sigma": float(br["sigma"]),
        "L_w": float(br["L_w"]),
        "L_w_Tn": float(br["L_w"] * Tn),
        "beta_over_H": float(beta_H),
        "S3_over_T": float(br["S3_over_T"]),
        "S3_over_T_straight": float(br["S3_over_T_straight"]),
        "params": {k: float(v) for k, v in model.modelParameters.items()},
        "spectrum_info": info,
        "species_table": [
            {"name": sp.name, "g": sp.g_dof, "is_fermion": sp.is_fermion,
             "m_sym": math.sqrt(sp.msq_sym), "m_brk": math.sqrt(sp.msq_brk),
             "dm2": sp.msq_brk - sp.msq_sym}
            for sp in species
        ],
    }


def run_wallgo_curve(
    bm: Dict[str, Any],
    coll_dir: Optional[pathlib.Path],
    N: int = 7,
    M: int = 30,
    thermal_mass_in_liouville: bool = False,
    thermal_mass_mode: str = "asymptotic",
    collision_multiplier: float = 1.0,
    include_off_eq: bool = True,
    v_deflag: List[float] | None = None,
    v_deton: List[float] | None = None,
    find_roots: bool = True,
    compute_lin_crit: bool = False,
) -> Dict[str, Any]:
    inp = xm.standard_sm_inputs(bm["mh2"], bm["lHS"], bm["lSS"])
    model = xm.XSMModel(
        include_gluon=False,
        include_W=False,
        thermal_mass_in_liouville=thermal_mass_in_liouville,
        thermal_mass_T=bm["Tn"],
        thermal_mass_mode=thermal_mass_mode,
        daisy_resum=bm["daisy_resum"],
    )
    model.updateModel(inp, T_n=bm["Tn"])
    sym_min = np.array([0.0, bm["w_s"]])
    brk_min = np.array([bm["v_h"], 0.0])

    mgr, solver = wd.setup_wallgo_manager(
        model, bm["Tn"], sym_min, brk_min, coll_dir,
        M=M, N=N, collision_multiplier=collision_multiplier,
        include_off_eq=include_off_eq,
        wall_thickness_guess=max(0.5, min(20.0, bm["L_w_Tn"])),
    )
    v_J = float(solver.eom.hydrodynamics.vJ)
    v_lte = None
    try:
        v_lte = float(mgr.wallSpeedLTE())
    except Exception:
        pass

    ws_settings = WallGo.WallSolverSettings(
        bIncludeOffEquilibrium=include_off_eq,
        meanFreePathScale=50.0,
        wallThicknessGuess=max(0.5, min(20.0, bm["L_w_Tn"])),
    )
    roots: Dict[str, Any] = {}
    if find_roots:
        try:
            r_def = mgr.solveWall(ws_settings)
            roots["deflag_vw"] = float(r_def.wallVelocity) if r_def.wallVelocity is not None else None
            roots["deflag_err"] = float(r_def.wallVelocityError) if r_def.wallVelocityError is not None else None
            roots["deflag_success"] = bool(r_def.success)
            roots["deflag_type"] = str(r_def.solutionType)
            roots["deflag_widths_Tn"] = [float(w * bm["Tn"]) for w in r_def.wallWidths] if r_def.wallWidths is not None else None
        except Exception as e:
            roots["deflag_error"] = str(e)
        try:
            r_det_list = mgr.solveWallDetonation(ws_settings, onlySmallest=False)
            roots["deton_solutions"] = [
                {
                    "vw": float(r.wallVelocity) if r.wallVelocity is not None else None,
                    "err": float(r.wallVelocityError) if r.wallVelocityError is not None else None,
                    "success": bool(r.success),
                    "type": str(r.solutionType),
                    "widths_Tn": [float(w * bm["Tn"]) for w in r.wallWidths] if r.wallWidths is not None else None,
                }
                for r in r_det_list
            ]
        except Exception as e:
            roots["deton_error"] = str(e)

    curve: List[Dict[str, Any]] = []
    wp_prev = None
    if v_deflag:
        for vw in v_deflag:
            if vw >= v_J - 0.005:
                continue
            try:
                rec, wp_prev = wd.eval_pressure_point(solver, vw, wp_prev, compute_lin_crit=compute_lin_crit)
                curve.append(rec)
            except Exception as e:
                curve.append({"v_w": float(vw), "error": str(e)})
    wp_prev = None
    if v_deton:
        for vw in v_deton:
            if vw <= v_J + 0.005:
                continue
            try:
                rec, wp_prev = wd.eval_pressure_point(solver, vw, wp_prev, compute_lin_crit=compute_lin_crit)
                curve.append(rec)
            except Exception as e:
                curve.append({"v_w": float(vw), "error": str(e)})

    return {
        "v_J": v_J,
        "v_lte": v_lte,
        "M": M,
        "N": N,
        "thermal_mass_in_liouville": thermal_mass_in_liouville,
        "thermal_mass_mode": thermal_mass_mode,
        "collision_multiplier": collision_multiplier,
        "include_off_eq": include_off_eq,
        "roots": roots,
        "curve": curve,
    }


def run_relativistic_bridge_and_eom(bm: Dict[str, Any], wg_curve: Dict[str, Any]) -> Dict[str, Any]:
    """
    Build the full friction curve P_fric(gamma_w) from v_w=0.15 to gamma_w=1e8
    bridging WallGo -> exact relativistic 1->1 ballistic -> resummed GJS/HKLTW
    transition radiation, and solve the spherical bubble-wall EOM.
    """
    Tn = bm["Tn"]
    params = bm["params"]
    v_h, w_s = bm["v_h"], bm["w_s"]
    dV0 = bm["Delta_V_0"]
    dV_eff = bm["Delta_V_eff"]
    sigma = bm["sigma"]
    L_w = bm["L_w"]
    rho_rad = bm["rho_rad"]

    species, channels, sp_info = tr.build_xsm_spectrum_and_channels(
        params, v_h, w_s, Tn, include_thermal_mass_in_1to1=True, thermal_mass_mode="asymptotic"
    )
    species_deb, channels_deb, _ = tr.build_xsm_spectrum_and_channels(
        params, v_h, w_s, Tn, include_thermal_mass_in_1to1=True, thermal_mass_mode="debye"
    )

    gamma_grid = np.geomspace(1.01, 1e8, 80)

    # Evaluate exact 1->1 ballistic (all species, and top-only for matching check)
    P_1to1_all = np.array([tr.P_1to1_ballistic_total(species, float(g), Tn, None, n_p=120, n_mu=64) for g in gamma_grid])
    P_1to1_top = np.array([tr.P_1to1_ballistic_species(species[0], float(g), Tn, None, n_p=120, n_mu=64) for g in gamma_grid])
    P_1to1_singlet = np.array([tr.P_1to1_ballistic_species(species[5], float(g), Tn, None, n_p=120, n_mu=64) for g in gamma_grid])

    # Evaluate transition-radiation prescriptions across gamma_grid
    def eval_tr(ch_list, ir_mode, L_w_use=None, step_refl=False, n_k=96, n_x=96):
        return np.array([
            tr.P_GJS_LL(ch_list, float(g), Tn, L_w_wall=L_w_use, ir_mode=ir_mode,
                        use_step_reflection=step_refl, n_k=n_k, n_x=n_x)["P_tot"]
            for g in gamma_grid
        ])

    P_gjs_sat_thin = eval_tr(channels, "max_mth_msat", L_w_use=None, step_refl=False)
    P_gjs_sat_Lw = eval_tr(channels, "max_mth_msat", L_w_use=L_w, step_refl=False)
    P_gjs_sat_step = eval_tr(channels, "max_mth_msat", L_w_use=None, step_refl=True)
    P_gjs_th = eval_tr(channels, "thermal", L_w_use=None, step_refl=False)
    P_gjs_ir_lo = eval_tr(channels, "double_thermal", L_w_use=None, step_refl=False)
    P_gjs_ir_hi = eval_tr(channels, "half_thermal", L_w_use=None, step_refl=False)
    P_gjs_debye = eval_tr(channels_deb, "max_mth_msat", L_w_use=None, step_refl=False)
    P_gjs_eq98 = np.array([tr.P_GJS_analytic_eq98(channels, float(g), Tn, kappa=4.0, ir_mode="max_mth_msat") for g in gamma_grid])
    P_hkltw = np.array([tr.P_HKLTW_2007_10343(params, float(g), Tn) for g in gamma_grid])

    # Independent MC shower spot-checks at gamma = 10, 100, 1e4, 1e6
    mc_checks = []
    for g_mc in [10.0, 100.0, 1e4, 1e6]:
        E_a = 3.0 * g_mc * Tn
        pR_tot_i = pT_tot_i = pR_tot_m = pT_tot_m = err2_R = err2_T = 0.0
        flux = g_mc * (Tn**3) * tr.ZETA3 / (math.pi**2)
        for ch in channels:
            mu = max(ch.m_c_sym, tr.m_sat_GJS(ch, g_mc, Tn))
            dpRi, dpTi = tr.gjs_avg_dp_channel(ch, E_a, mu, L_w_wall=None, n_k=120, n_x=120)
            dpRm, eRm, dpTm, eTm = tr.gjs_mc_shower_channel(ch, E_a, mu, n_events=200000, seed=101 + int(math.log10(g_mc)))
            pR_tot_i += flux * ch.sum_nu_g_C * dpRi
            pT_tot_i += flux * ch.sum_nu_g_C * dpTi
            pR_tot_m += flux * ch.sum_nu_g_C * dpRm
            pT_tot_m += flux * ch.sum_nu_g_C * dpTm
            err2_R += (flux * ch.sum_nu_g_C * eRm) ** 2
            err2_T += (flux * ch.sum_nu_g_C * eTm) ** 2
        mc_checks.append({
            "gamma_w": g_mc,
            "P_R_int": pR_tot_i, "P_T_int": pT_tot_i, "P_tot_int": pR_tot_i + pT_tot_i,
            "P_R_mc": pR_tot_m, "P_R_mc_err": math.sqrt(err2_R),
            "P_T_mc": pT_tot_m, "P_T_mc_err": math.sqrt(err2_T),
            "P_tot_mc": pR_tot_m + pT_tot_m,
            "P_tot_mc_err": math.sqrt(err2_R + err2_T),
        })

    # Extract WallGo detonation curve for matching check
    wg_pts = [pt for pt in wg_curve["curve"] if "pressure_wallgo" in pt and pt.get("v_w", 0) > wg_curve["v_J"]]
    wg_pts.sort(key=lambda x: x["gamma_w"])
    matching_checks = []
    if wg_pts:
        for pt in wg_pts:
            gw = pt["gamma_w"]
            p_ball_t = tr.P_1to1_ballistic_species(species[0], gw, Tn, None, n_p=120, n_mu=64)
            p_ball_a = tr.P_1to1_ballistic_total(species, gw, Tn, None, n_p=120, n_mu=64)
            p_net_wg = -pt["pressure_wallgo"]
            p_net_ball = dV0 - p_ball_a
            matching_checks.append({
                "v_w": pt["v_w"],
                "gamma_w": gw,
                "P_net_wallgo": p_net_wg,
                "P_eq_wallgo": pt["P_eq"],
                "P_out_wallgo": pt["P_out"],
                "P_1to1_top_ball": p_ball_t,
                "P_1to1_all_ball": p_ball_a,
                "P_net_ball_all": p_net_ball,
                "dV0_minus_P_ball_top_plus_P_eq": -pt["P_eq"] - p_ball_t,
                "diff_frac_of_rho": (p_net_wg - p_net_ball) / rho_rad,
            })

    # Spherical bubble-wall EOM for every transition-radiation prescription!
    R_0 = 2.0 * sigma / max(dV_eff, 1e-30)
    H_star = beom.hubble_rate_rad_plus_vac(Tn, G_STAR, dV0)
    beta_list = [max(5.0, bm["beta_over_H"]), 10.0, 100.0, 1000.0]

    def make_interp_P_net(P_tr_arr: np.ndarray):
        log_g = np.log(gamma_grid)
        P_net_arr = dV0 - P_1to1_all - P_tr_arr

        def P_net(g: float) -> float:
            g_c = max(1.0, float(g))
            if g_c <= gamma_grid[0]:
                return float(P_net_arr[0])
            if g_c <= gamma_grid[-1]:
                return float(np.interp(math.log(g_c), log_g, P_net_arr))
            # Linear extrapolation in gamma for GJS / quadratic for HKLTW at extreme gamma
            p_last = float(P_tr_arr[-1])
            p_prev = float(P_tr_arr[-2])
            slope = math.log(max(p_last, 1e-300) / max(p_prev, 1e-300)) / (log_g[-1] - log_g[-2])
            p_tr_ext = p_last * (g_c / float(gamma_grid[-1])) ** slope
            return float(dV0 - P_1to1_all[-1] - p_tr_ext)

        return P_net

    prescriptions = {
        "GJS_sat_thin": P_gjs_sat_thin,
        "GJS_sat_Lw": P_gjs_sat_Lw,
        "GJS_sat_step": P_gjs_sat_step,
        "GJS_thermal": P_gjs_th,
        "GJS_ir_lo_2mth": P_gjs_ir_lo,
        "GJS_ir_hi_0.5mth": P_gjs_ir_hi,
        "GJS_debye": P_gjs_debye,
        "GJS_eq98_k4": P_gjs_eq98,
        "HKLTW_gamma2_disputed": P_hkltw,
        "Ballistic_1to1_only": np.zeros_like(gamma_grid),
    }

    eom_results: Dict[str, Any] = {}
    for label, p_tr_arr in prescriptions.items():
        p_net_fn = make_interp_P_net(p_tr_arr)
        g_eq = beom.find_terminal_gamma(p_net_fn, g_lo=1.01, g_hi=1e20)
        b_runs = []
        for bH in beta_list:
            R_coll = beom.collision_radius(1.0, bH, H_star)
            if R_coll <= R_0 * 1.01:
                continue
            sol = beom.integrate_wall_eom_rk4(R_0, R_coll, sigma, p_net_fn, n_steps=2000)
            g_coll = sol["gamma_coll"]
            v_coll = sol["v_coll"]
            # Wall energy fraction kappa_wall = 3 sigma gamma_coll / (R_coll * Delta_V_0)
            # (valid when R_coll >> R_0)
            k_wall = min(1.0, 3.0 * sigma * g_coll / (R_coll * max(dV0, 1e-30)))
            k_fluid = wd.espinosa_kappa_v(bm["alpha_n"], v_coll)
            b_runs.append({
                "beta_over_H": float(bH),
                "R_0": R_0,
                "R_coll": R_coll,
                "R_coll_over_R_0": R_coll / R_0,
                "gamma_coll": g_coll,
                "v_coll": v_coll,
                "dgamma_dR_coll": sol["dgamma_dR_coll"],
                "R_dgamma_dR_over_gamma": sol["R_dgamma_dR_over_gamma"],
                "kappa_wall": k_wall,
                "kappa_fluid_espinosa": k_fluid,
                "is_still_accelerating": bool(sol["R_dgamma_dR_over_gamma"] > 0.1),
            })
        eom_results[label] = {
            "gamma_eq": g_eq,
            "beta_runs": b_runs,
        }

    # Convergence check for GJS quadrature, MC events, and EOM n_steps
    quad_conv = []
    for n_q in [48, 96, 160, 240]:
        val = tr.P_GJS_LL(channels, 1e4, Tn, L_w_wall=L_w, ir_mode="max_mth_msat", n_k=n_q, n_x=n_q)["P_tot"]
        quad_conv.append({"n_k_n_x": n_q, "P_GJS_1e4": val})

    mc_conv = []
    chW = channels[0]
    muW = max(chW.m_c_sym, tr.m_sat_GJS(chW, 1e4, Tn))
    for nev in [50000, 200000, 800000]:
        dR, eR, dT, eT = tr.gjs_mc_shower_channel(chW, 3.0e4 * Tn, muW, n_events=nev, seed=42)
        mc_conv.append({"n_events": nev, "dp_R": dR, "err_R": eR, "dp_T": dT, "err_T": eT})

    eom_conv = []
    p_net_ref = make_interp_P_net(P_gjs_sat_Lw)
    R_coll_ref = beom.collision_radius(1.0, max(5.0, bm["beta_over_H"]), H_star)
    if R_coll_ref > R_0 * 1.01:
        for ns in [500, 2000, 8000]:
            sol = beom.integrate_wall_eom_rk4(R_0, R_coll_ref, sigma, p_net_ref, n_steps=ns)
            eom_conv.append({"n_steps": ns, "gamma_coll": sol["gamma_coll"], "dgamma_dR_coll": sol["dgamma_dR_coll"]})

    # WKB validity metrics
    m_t_brk = math.sqrt(species[0].msq_brk)
    m_W_brk = math.sqrt(species[1].msq_brk)
    m_Z_brk = math.sqrt(species[2].msq_brk)
    wkb = {
        "L_w_Tn": L_w * Tn,
        "m_t_L_w": m_t_brk * L_w,
        "m_W_L_w": m_W_brk * L_w,
        "m_Z_L_w": m_Z_brk * L_w,
        "boltzmann_wkb_ok_Lt_gt_3": bool(L_w * Tn > 3.0),
        "thin_wall_TR_ok_mW_Lw_lt_1": bool(m_W_brk * L_w < 1.0),
    }

    return {
        "gamma_grid": gamma_grid.tolist(),
        "P_1to1_all": P_1to1_all.tolist(),
        "P_1to1_top": P_1to1_top.tolist(),
        "P_1to1_singlet": P_1to1_singlet.tolist(),
        "P_tr_curves": {k: v.tolist() for k, v in prescriptions.items()},
        "mc_checks": mc_checks,
        "matching_checks": matching_checks,
        "eom_results": eom_results,
        "quad_conv": quad_conv,
        "mc_conv": mc_conv,
        "eom_conv": eom_conv,
        "wkb": wkb,
        "H_star": H_star,
        "R_0": R_0,
        "spectrum_info": sp_info,
    }


def main():
    t_start = time.time()
    out_dir = HERE

    # Load curved_scan.json if present to choose strongest valid two-step benchmarks
    curved_path = out_dir / "curved_scan.json"
    curved = json.loads(curved_path.read_text()) if curved_path.exists() else []
    print(f"Loaded {len(curved)} curved-path benchmarks from {curved_path}")

    # Benchmark selection:
    # BM1_val: (120, 0.90, 1.0) at WallGo nominal Tn=100 GeV (literature cross-check)
    # BM1_Tn:  (120, 0.90, 1.0) at exact bounce Tn (~96.8 GeV)
    # BM2_mid: (100, 0.80, 1.0) at exact bounce Tn (~89.3 GeV, 2510.27691 BM:xSM1)
    # BM3_strong: strongest curved-scan point with dV0/P_ball > 1 (if any), else
    #             (120, 0.90, 1.0) straight-line / supercooled (100, 0.88, 1.0) checked!
    # Cache benchmark characterizations so reruns skip bounce bisections!
    cache_path = out_dir / "benchmarks_cache.json"
    if cache_path.exists():
        cached = json.loads(cache_path.read_text())
        bms = cached["bms"]
        bm1_daisy = cached["bm1_daisy"]
        print(f"Loaded {len(bms)} cached benchmarks from {cache_path}", flush=True)
    else:
        bms = [
            characterize_benchmark("BM1_WallGo_Tn100", 120.0, 0.90, 1.0, T_n_override=100.0),
            characterize_benchmark("BM1_xSM_120_0.90", 120.0, 0.90, 1.0, T_n_override=None),
            characterize_benchmark("BM2_xSM_100_0.80", 100.0, 0.80, 1.0, T_n_override=None),
            characterize_benchmark("BM3_xSM_100_0.85", 100.0, 0.85, 1.0, T_n_override=None),
            characterize_benchmark("BM4_xSM_100_0.87", 100.0, 0.87, 1.0, T_n_override=None),
            characterize_benchmark("BM5_xSM_100_0.88", 100.0, 0.88, 1.0, T_n_override=None),
        ]
        try:
            bm1_daisy = characterize_benchmark("BM1_daisy_120_0.90", 120.0, 0.90, 1.0, T_n_override=None, daisy_resum=True)
        except Exception as e:
            bm1_daisy = {"error": str(e)}
        cache_path.write_text(json.dumps(json_clean({"bms": bms, "bm1_daisy": bm1_daisy}), indent=2))
        print(f"Saved benchmark cache to {cache_path}", flush=True)

    for bm in bms:
        print(f"=== {bm['name']}: Tn={bm['Tn']:.2f}, v/T={bm['v_h_over_Tn']:.2f}, alpha={bm['alpha_n']:.4f}, "
              f"dV0/P_BM_LO={bm['dV0_over_P_BM_LO']:.3f}, dV0/P_ball={bm['dV0_over_P_ball']:.3f}, "
              f"beta/H={bm['beta_over_H']:.0f}, LwT={bm['L_w_Tn']:.2f} ===", flush=True)

    # Run WallGo friction curves & IR-screening sensitivity using cached QCD tables
    v_def_grid = [0.20, 0.35, 0.50, 0.60]
    v_det_grid = [0.75, 0.85, 0.92, 0.96, 0.98, 0.99]

    all_results: Dict[str, Any] = {"benchmarks": {}, "bm1_daisy_check": bm1_daisy}

    for bm in bms:
        print(f"\n--- Running WallGo + relativistic bridge for {bm['name']} ---", flush=True)
        wg_main = run_wallgo_curve(
            bm, COLL_ROOT / "qcd_asym_N7", N=7, M=30,
            thermal_mass_in_liouville=False, thermal_mass_mode="asymptotic",
            v_deflag=v_def_grid, v_deton=v_det_grid, find_roots=True, compute_lin_crit=True,
        )
        print(f"  v_J={wg_main['v_J']:.4f}, v_lte={wg_main['v_lte']}, roots={wg_main['roots']}", flush=True)

        # Bridge + EOM
        rel = run_relativistic_bridge_and_eom(bm, wg_main)
        print(f"  WKB: {rel['wkb']}", flush=True)
        for lbl in ["GJS_sat_Lw", "GJS_sat_thin", "GJS_thermal", "GJS_eq98_k4", "HKLTW_gamma2_disputed", "Ballistic_1to1_only"]:
            er = rel["eom_results"][lbl]
            b0 = er["beta_runs"][0] if er["beta_runs"] else {}
            print(f"  [{lbl:22s}] gamma_eq={er['gamma_eq']}, gamma_coll={b0.get('gamma_coll')}, kappa_w={b0.get('kappa_wall')}, kappa_f={b0.get('kappa_fluid_espinosa')}", flush=True)

        all_results["benchmarks"][bm["name"]] = {
            "meta": bm,
            "wallgo_main": wg_main,
            "relativistic": rel,
        }

    # Explicit IR-screening + thermal-mass-in-Liouville sensitivity on BM1_xSM_120_0.90!
    bm1 = bms[1]
    print(f"\n--- IR-screening & thermal-mass sweep on {bm1['name']} ---", flush=True)
    ir_sweep = {}
    configs = [
        ("ir_mag_N7_Loff",      COLL_ROOT / "qcd_irmag_N7",      7, False, "asymptotic", 1.0),
        ("ir_soft_N7_Loff",     COLL_ROOT / "qcd_irsoft_N7",     7, False, "asymptotic", 1.0),
        ("branchina_N7_Loff",   COLL_ROOT / "qcd_branchina_N7",  7, False, "branchina",  1.0),
        ("branchina_N7_Lon",    COLL_ROOT / "qcd_branchina_N7",  7, True,  "branchina",  1.0),
        ("asymptotic_N7_Loff",  COLL_ROOT / "qcd_asym_N7",       7, False, "asymptotic", 1.0),
        ("asymptotic_N7_Lon",   COLL_ROOT / "qcd_asym_N7",       7, True,  "asymptotic", 1.0),
        ("debye_N7_Loff",       COLL_ROOT / "qcd_debye_N7",      7, False, "debye",      1.0),
        ("debye_N7_Lon",        COLL_ROOT / "qcd_debye_N7",      7, True,  "debye",      1.0),
        ("ir_hard_N7_Loff",     COLL_ROOT / "qcd_irhard_N7",     7, False, "asymptotic", 1.0),
        ("mult_0.1_N7",         COLL_ROOT / "qcd_asym_N7",       7, False, "asymptotic", 0.1),
        ("mult_0.316_N7",       COLL_ROOT / "qcd_asym_N7",       7, False, "asymptotic", 0.316227766),
        ("mult_3.16_N7",        COLL_ROOT / "qcd_asym_N7",       7, False, "asymptotic", 3.16227766),
        ("mult_10.0_N7",        COLL_ROOT / "qcd_asym_N7",       7, False, "asymptotic", 10.0),
    ]
    for label, cdir, N, lon, tmode, mult in configs:
        if not cdir.exists():
            print(f"  SKIP {label} ({cdir} missing)")
            continue
        res = run_wallgo_curve(
            bm1, cdir, N=N, M=30, thermal_mass_in_liouville=lon,
            thermal_mass_mode=tmode, collision_multiplier=mult,
            v_deflag=[0.35, 0.50], v_deton=[0.95, 0.99], find_roots=True,
        )
        ir_sweep[label] = res
        print(f"  [{label:20s}] deflag_vw={res['roots'].get('deflag_vw')}, deton={res['roots'].get('deton_solutions')}", flush=True)
    all_results["ir_sweep_BM1"] = ir_sweep

    # Ballistic limit check: WallGo collisionMultiplier -> 0 at v_w = 0.95, 0.99 vs P_1to1_ball("top")
    print(f"\n--- Ballistic limit check (collisionMultiplier -> 0) on {bm1['name']} ---", flush=True)
    ball_check = []
    for mult in [1.0, 0.3, 0.1, 0.03, 0.01]:
        res = run_wallgo_curve(
            bm1, COLL_ROOT / "qcd_asym_N7", N=7, M=30,
            thermal_mass_in_liouville=False, collision_multiplier=mult,
            v_deflag=None, v_deton=[0.95, 0.99], find_roots=False,
        )
        ball_check.append({"collision_multiplier": mult, "curve": res["curve"]})
        for pt in res["curve"]:
            print(f"  mult={mult:5.2f} vw={pt['v_w']:.2f} P_eq={pt.get('P_eq')} P_out={pt.get('P_out')}", flush=True)
    all_results["ballistic_limit_check_BM1"] = ball_check

    # WallGo convergence table on BM1: N = 5, 7, 9, 11 (whichever exist); M = 15, 20, 30, 40; pmax = 20, 30
    print(f"\n--- WallGo convergence suite on {bm1['name']} ---", flush=True)
    conv_N = {}
    for N, cdir in [
        (5, COLL_ROOT / "qcd_asym_N5"),
        (7, COLL_ROOT / "qcd_asym_N7"),
        (9, COLL_ROOT / "qcd_asym_N9"),
        (11, COLL_ROOT / "qcd_asym_N11"),
    ]:
        if cdir.exists():
            r = run_wallgo_curve(bm1, cdir, N=N, M=30, v_deflag=[0.35, 0.50], v_deton=[0.95], find_roots=True)
            conv_N[f"N{N}"] = r
            print(f"  N={N:2d} M=30: deflag_vw={r['roots'].get('deflag_vw')}, err={r['roots'].get('deflag_err')}", flush=True)
    conv_M = {}
    for M in [15, 20, 30, 40]:
        r = run_wallgo_curve(bm1, COLL_ROOT / "qcd_asym_N7", N=7, M=M, v_deflag=[0.50], v_deton=[0.95], find_roots=True)
        conv_M[f"M{M}"] = r
        print(f"  N= 7 M={M:2d}: deflag_vw={r['roots'].get('deflag_vw')}, err={r['roots'].get('deflag_err')}", flush=True)
    conv_pmax = {}
    for pm, cdir in [(20, COLL_ROOT / "qcd_asym_N7"), (30, COLL_ROOT / "qcd_asym_pmax30_N7")]:
        if cdir.exists():
            r = run_wallgo_curve(bm1, cdir, N=7, M=30, v_deflag=[0.50], v_deton=[0.95], find_roots=True)
            conv_pmax[f"pmax{pm}"] = r
            print(f"  pmax={pm}: deflag_vw={r['roots'].get('deflag_vw')}", flush=True)

    all_results["wallgo_convergence_BM1"] = {"N": conv_N, "M": conv_M, "pmax": conv_pmax}
    all_results["wall_time_s"] = time.time() - t_start

    out_file = out_dir / "results_pc012165.json"
    out_file.write_text(json.dumps(json_clean(all_results), indent=2))
    print(f"\nDONE in {time.time()-t_start:.1f}s -> {out_file} ({out_file.stat().st_size/1024:.1f} KB)", flush=True)


if __name__ == "__main__":
    main()

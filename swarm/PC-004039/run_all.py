"""Main reproducible driver for PC-004039 (<=1 CPU core).

Modules:
  Stage 0: Analytic limits (Appendix A 0.2143, equilibrium -1/2.1 & -1/(2.1-alpha_g)),
           ODE tolerance convergence (smooth, envelope-stripping IM3D3Z9, Filippov 600 M_sun cliff),
           MC ensemble convergence (1e3, 1e4, 1e5) and dt convergence.
  Stage 1: Low-dimensional calibration to Rantala+2026 Fig. 5 (23 detected points) + Fig. 9 HD9Z1/Z2
           with Spitzer mass-segregation gate + two-layer (m_he, m_env) + Costa+2021 WR post-MS
           (tau_He = 0.35 Myr, f_He0 = 0.56 from Costa+2025); Leave-One-Metallicity-Out (LOZO) CV;
           full 45-cell IM3 detection & non-detection validation (23 det + 22 non-det from Figs. 3-5,
           including direct ablation vs unrevised f_He=1/no-post-MS baseline); 135-cell IM1-IM3 vs Eq. 9;
           and isolated single-star check vs Costa+2025 Tables F.1-F.2.
  Stage 2: Factorial decomposition of BIFROST Fig. B1 f_wind^-0.12 anomaly (60 exact points)
           + prediction for HD9Z1/HD9Z2 (where M >> 600 M_sun).
  Stage 3: Matched-metallicity Vergara+2025 vs Rantala+2026 re-evaluation (explicitly building on
           Rantala+2026 Sec. 4.2/Fig. 11/App. C's Z=0.01 Z_sun wind-cap test) and critical cap grid.
  Stage 4: Revised 325-cell collapse-fate phase maps (Sigma_h in [1e4, 1e7], Z in [1e-3, 1.0])
           validated against Rantala+2026 Eq. 9 non-detections, plus (f_R, C, f_He0, tau_He) sensitivity.
"""
import csv
import json
import os
import sys
import time
import numpy as np
from scipy.optimize import brentq, least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from vms_physics import (
    DEFAULT_F_HE0,
    DEFAULT_TAU_HE_MYR,
    bifrost_piecewise_Mbh,
    classify_remnant_fate,
    coll_loss_fraction_single,
    vink18_mdot,
)
from collision_model import integrate_vms_ode, run_poisson_mc, sample_segregated_secondaries

Z_GRID_BIFROST = [0.010, 0.018, 0.032, 0.056, 0.100, 0.178, 0.316, 0.562, 1.000]


def save_csv(path, rows):
    if not rows:
        return
    keys = []
    seen = set()
    for r in rows:
        for k in r.keys():
            if k not in seen:
                keys.append(k)
                seen.add(k)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def load_bifrost():
    with open(os.path.join(HERE, "bifrost_data.json")) as f:
        return json.load(f)


# ==============================================================================
# STAGE 0: Verification benchmarks & convergence
# ==============================================================================
def run_stage0_verification(params_ref):
    out = {}

    # 0A. Exact Appendix A cumulative collisional mass-loss limit (1000 -> 2000 M_sun, C=0.3, q<<1)
    C = 0.3
    exact_appA = (C / (1.0 - C)) * (1.0 - 1000.0 / 2000.0)  # 0.21428571...
    rng = np.random.default_rng(123)
    chain_res = {}
    for label, m2_const, mode, a_imf in [
        ("q_tiny_0p5Msun_both", 0.5, "both", None),
        ("kroupa_both", None, "both", 2.35),
        ("segregated_both", None, "both", 1.35),
        ("kroupa_sec_only", None, "secondary_only", 2.35),
        ("segregated_sec_only", None, "secondary_only", 1.35),
    ]:
        losses = []
        for _ in range(100):
            m = 1000.0
            ml_tot = 0.0
            while m < 2000.0:
                m2 = m2_const if m2_const is not None else float(sample_segregated_secondaries(rng, 1, 0.08, 150.0, a_imf)[0])
                ml, mr = coll_loss_fraction_single(m, m2, C=C, mode=mode)
                ml_tot += float(ml)
                m = float(mr)
            losses.append(ml_tot / m)
        chain_res[label] = {"mean": float(np.mean(losses)), "std": float(np.std(losses, ddof=1))}
    out["appendix_a"] = {
        "exact_q0_limit": float(exact_appA),
        "bifrost_paper_value": 0.214,
        "chains": chain_res,
        "rel_err_q_tiny": abs(chain_res["q_tiny_0p5Msun_both"]["mean"] - exact_appA) / exact_appA,
    }

    # 0B. Exact steady-state equilibrium wind-boost slope (-1/2.1 = -0.476190...)
    f_vals = np.array([0.125, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0])
    m_eq_const = []
    max_cons = 0.0
    g_const = 1e-3
    Z_test = 0.10
    for fw in f_vals:
        r = integrate_vms_ode(Z_test, 2.943e5, m0=150.0, t_life_myr=100.0,
                              wind_law="vink18", f_wind=fw, m_boost_min=0.0,
                              C_ej=0.0, res_cap_frac=1e9, const_supply_yr=g_const,
                              tau_he_myr=0.0, use_seg_gate=False,
                              rtol=1e-10, atol=1e-12)
        m_eq_const.append(r["m_final"])
        max_cons = max(max_cons, r["cons_err_msun"])
    s_const, _ = np.polyfit(np.log10(f_vals), np.log10(m_eq_const), 1)
    exact_m_eq_f1 = (g_const / vink18_mdot(1.0, Z_test)) ** (1.0 / 2.1)

    alpha_g = 0.5
    p_foc = {"A_seg": 1e-3, "alpha_Sigma": 0.0, "t_dec": 1e9, "p_dec": 0.0, "t_seg": 0.0,
             "gamma_m": alpha_g, "use_seg_gate": False}
    m_eq_foc = []
    for fw in f_vals:
        r = integrate_vms_ode(Z_test, 2.943e5, m0=150.0, t_life_myr=100.0,
                              params=p_foc, wind_law="vink18", f_wind=fw, m_boost_min=0.0,
                              C_ej=0.0, res_cap_frac=1e9, tau_he_myr=0.0, use_seg_gate=False,
                              rtol=1e-10, atol=1e-12)
        m_eq_foc.append(r["m_final"])
        max_cons = max(max_cons, r["cons_err_msun"])
    s_foc, _ = np.polyfit(np.log10(f_vals), np.log10(m_eq_foc), 1)

    out["steady_state_limit"] = {
        "exact_slope_const": -1.0 / 2.1,
        "ode_slope_const": float(s_const),
        "slope_abs_err_const": float(abs(s_const - (-1.0 / 2.1))),
        "exact_m_eq_f1": float(exact_m_eq_f1),
        "ode_m_eq_f1": float(m_eq_const[3]),
        "rel_err_m_eq_f1": float(abs(m_eq_const[3] - exact_m_eq_f1) / exact_m_eq_f1),
        "exact_slope_foc_0p5": -1.0 / (2.1 - alpha_g),
        "ode_slope_foc_0p5": float(s_foc),
        "slope_abs_err_foc": float(abs(s_foc - (-1.0 / (2.1 - alpha_g)))),
        "max_cons_err_msun": float(max_cons),
    }

    # 0C. ODE tolerance convergence (smooth I3D5Z5, stripping IM3D3Z9, Filippov 600 M_sun cliff)
    tol_rows = []
    for rtol, atol in [(1e-5, 1e-7), (1e-7, 1e-9), (1e-9, 1e-11), (1e-11, 1e-13)]:
        rs = integrate_vms_ode(0.10, 2.943e5, m0=150.0, t_life_myr=3.5, params=params_ref,
                               wind_law="vink18", f_wind=1.0, m_boost_min=0.0, C_ej=0.3,
                               rtol=rtol, atol=atol)
        rst = integrate_vms_ode(1.00, 6.34e4, m0=130.0, t_life_myr=3.5, params=params_ref,
                                wind_law="vink18", f_wind=1.0, m_boost_min=0.0, C_ej=0.3,
                                rtol=rtol, atol=atol)
        rc = integrate_vms_ode(0.10, 2.943e5, m0=150.0, t_life_myr=3.5, params=params_ref,
                               wind_law="vink18", f_wind=8.0, m_boost_min=600.0, C_ej=0.3,
                               tau_he_myr=0.0, rtol=rtol, atol=atol)
        rc_wr = integrate_vms_ode(0.10, 2.943e5, m0=150.0, t_life_myr=3.5, params=params_ref,
                                  wind_law="vink18", f_wind=8.0, m_boost_min=600.0, C_ej=0.3,
                                  tau_he_myr=DEFAULT_TAU_HE_MYR, rtol=rtol, atol=atol)
        tol_rows.append({
            "rtol": rtol, "atol": atol,
            "m_smooth_f1": rs["m_final"], "cons_smooth": rs["cons_err_msun"],
            "m_strip_IM3D3Z9": rst["m_final"], "cons_strip": rst["cons_err_msun"],
            "m_cliff_f8": rc["m_final"], "cons_cliff": rc["cons_err_msun"],
            "m_cliff_wr_f8": rc_wr["m_final"], "cons_cliff_wr": rc_wr["cons_err_msun"],
        })
    ref_s = tol_rows[-1]["m_smooth_f1"]
    ref_st = tol_rows[-1]["m_strip_IM3D3Z9"]
    ref_c = tol_rows[-1]["m_cliff_f8"]
    ref_cw = tol_rows[-1]["m_cliff_wr_f8"]
    for row in tol_rows:
        row["rel_err_smooth"] = abs(row["m_smooth_f1"] - ref_s) / ref_s
        row["rel_err_strip"] = abs(row["m_strip_IM3D3Z9"] - ref_st) / ref_st
        row["rel_err_cliff"] = abs(row["m_cliff_f8"] - ref_c) / ref_c
        row["rel_err_cliff_wr"] = abs(row["m_cliff_wr_f8"] - ref_cw) / ref_cw
    out["ode_tol_convergence"] = tol_rows

    # 0D. MC ensemble convergence (N_MC = 1e3, 1e4, 1e5) at I3D5Z5 f_wind=1 and f_wind=8
    mc_rows = []
    for n_mc in [1000, 10000, 100000]:
        t0 = time.time()
        r1 = run_poisson_mc(n_mc, 0.10, 2.943e5, M_cl=1.5e5, params=params_ref,
                            f_wind=1.0, m_boost_min=600.0, C_ej=0.3, dt_myr=0.01, seed=101)
        r8 = run_poisson_mc(n_mc, 0.10, 2.943e5, M_cl=1.5e5, params=params_ref,
                            f_wind=8.0, m_boost_min=600.0, C_ej=0.3, dt_myr=0.01, seed=202)
        dt_s = time.time() - t0
        mc_rows.append({
            "n_mc": n_mc, "runtime_s": round(dt_s, 2),
            "mean_f1": r1["mean"], "sem_f1": r1["sem"], "std_f1": r1["std"], "p95_f1": r1["p95"],
            "mean_f8": r8["mean"], "sem_f8": r8["sem"], "std_f8": r8["std"], "p95_f8": r8["p95"],
            "two_pt_slope": float(np.log10(r8["mean"] / r1["mean"]) / np.log10(8.0)),
            "cons_err_max": max(r1["cons_err_max"], r8["cons_err_max"]),
        })
    out["mc_convergence"] = mc_rows

    # 0E. MC dt convergence (dt = 0.02, 0.01, 0.005 Myr at N=2e4)
    mc_dt_rows = []
    for dt_m in [0.02, 0.01, 0.005]:
        r = run_poisson_mc(20000, 0.10, 2.943e5, M_cl=1.5e5, params=params_ref,
                           f_wind=8.0, m_boost_min=600.0, C_ej=0.3, dt_myr=dt_m, seed=303)
        mc_dt_rows.append({"dt_myr": dt_m, "mean": r["mean"], "sem": r["sem"], "p95": r["p95"]})
    out["mc_dt_convergence"] = mc_dt_rows
    return out


# ==============================================================================
# STAGE 1: Calibration, LOZO CV, 45-cell IM3 & 135-cell IM1-3 non-detection tests
# ==============================================================================
def get_fig5_dataset(bd):
    sigma_map = {"Sigma_6.34e4": 6.34e4, "Sigma_1.37e5": 1.366e5, "Sigma_2.94e5": 2.943e5}
    rows = []
    for k, pts in bd["fig_5"]["curves"].items():
        sh = sigma_map[k]
        for z, m in pts:
            z_snap = min(Z_GRID_BIFROST, key=lambda zz: abs(np.log10(zz / z)))
            rows.append({"Sigma_h": sh, "Z_rel": float(z_snap), "M_obs": float(m)})
    return rows


def run_stage1_calibration(bd):
    ds = get_fig5_dataset(bd)
    hd9_targets = [
        ("HD9Z1", 0.01, 15987.0, 6797.0, 5273.0),
        ("HD9Z2", 0.10, 19950.0, 4871.0, 2240.0),
    ]

    # ------------------------------------------------------------------
    # 1A. Primary 2-parameter unified calibration (A_seg, alpha_Sigma) with
    #     t_dec = 0.50 Myr (from BIFROST Fig. 10 decay), Spitzer segregation gate,
    #     two-layer f_He0 = 0.56 (Costa+2025), and Costa+2021 WR post-MS (tau_He = 0.35 Myr).
    # ------------------------------------------------------------------
    def unpack_u2(x):
        return {
            "A_seg": float(10.0 ** x[0]), "alpha_Sigma": float(x[1]), "alpha_M": 0.0,
            "t_dec": 0.50, "p_dec": 1.1, "t_seg": 0.08,
            "gamma_R": 0.0, "gamma_m": 0.0,
            "use_seg_gate": True, "t_seg_hd9": 0.09, "t_crit_seg": 2.5,
        }

    def res_u2(x):
        p = unpack_u2(x)
        rr = []
        for r in ds:
            out = integrate_vms_ode(r["Z_rel"], r["Sigma_h"], M_cl=1.5e5, m0=130.0,
                                    t_life_myr=3.5, params=p, wind_law="vink18", C_ej=0.3,
                                    rtol=1e-7, atol=1e-9)
            rr.append(np.log10(max(out["m_final"], 10.0)) - np.log10(r["M_obs"]))
        for _, zv, mg_o, mm_o, mf_o in hd9_targets:
            out = integrate_vms_ode(zv, 3.15e6, M_cl=2.5e5, m0=130.0,
                                    t_life_myr=3.8, params=p, wind_law="vink18", C_ej=0.3,
                                    rtol=1e-7, atol=1e-9)
            rr.extend([
                1.5 * (np.log10(max(out["m_gain"], 10.0)) - np.log10(mg_o)),
                1.5 * (np.log10(max(out["m_max"], 10.0)) - np.log10(mm_o)),
                1.5 * (np.log10(max(out["m_final"], 10.0)) - np.log10(mf_o)),
            ])
        return np.asarray(rr)

    sol_u2 = least_squares(res_u2, [-2.5, 0.88], bounds=([-4.5, 0.3], [-1.0, 1.8]), xtol=1e-6, ftol=1e-6)
    p_unified = unpack_u2(sol_u2.x)

    # Also fit legacy unrevised 3-param baseline (no seg gate, tau_he=0, f_He=1) for direct ablation!
    def unpack_leg(x):
        return {
            "A_seg": float(10.0 ** x[0]), "alpha_Sigma": float(x[1]), "alpha_M": 0.0,
            "t_dec": float(10.0 ** x[2]), "p_dec": 1.1, "t_seg": 0.08,
            "gamma_R": 0.0, "gamma_m": 0.0, "use_seg_gate": False,
        }

    def res_leg(x):
        p = unpack_leg(x)
        rr = []
        for r in ds:
            out = integrate_vms_ode(r["Z_rel"], r["Sigma_h"], M_cl=1.5e5, m0=150.0,
                                    t_life_myr=3.5, params=p, wind_law="vink18", C_ej=0.3,
                                    tau_he_myr=0.0, use_seg_gate=False, rtol=1e-7, atol=1e-9)
            rr.append(np.log10(max(out["m_final"], 10.0)) - np.log10(r["M_obs"]))
        for _, zv, mg_o, mm_o, mf_o in hd9_targets:
            out = integrate_vms_ode(zv, 3.15e6, M_cl=2.5e5, m0=130.0,
                                    t_life_myr=3.8, params=p, wind_law="vink18", C_ej=0.3,
                                    tau_he_myr=0.0, use_seg_gate=False, rtol=1e-7, atol=1e-9)
            rr.extend([
                1.5 * (np.log10(max(out["m_gain"], 10.0)) - np.log10(mg_o)),
                1.5 * (np.log10(max(out["m_max"], 10.0)) - np.log10(mm_o)),
                1.5 * (np.log10(max(out["m_final"], 10.0)) - np.log10(mf_o)),
            ])
        return np.asarray(rr)

    sol_leg = least_squares(res_leg, [-2.5, 0.98, -0.55], bounds=([-4.5, 0.3, -1.2], [-1.2, 1.8, 1.0]), xtol=1e-6, ftol=1e-6)
    p_legacy = unpack_leg(sol_leg.x)

    # Also fit MS+post-MS WR variant (wr_on_ms=True) to show boundary sensitivity at IM3D4Z9/IM3D5Z9
    def res_wrms(x):
        p = unpack_u2(x)
        rr = []
        for r in ds:
            out = integrate_vms_ode(r["Z_rel"], r["Sigma_h"], M_cl=1.5e5, m0=130.0,
                                    t_life_myr=3.5, params=p, wind_law="vink18", C_ej=0.3,
                                    wr_on_ms=True, rtol=1e-7, atol=1e-9)
            rr.append(np.log10(max(out["m_final"], 10.0)) - np.log10(r["M_obs"]))
        for _, zv, mg_o, mm_o, mf_o in hd9_targets:
            out = integrate_vms_ode(zv, 3.15e6, M_cl=2.5e5, m0=130.0,
                                    t_life_myr=3.8, params=p, wind_law="vink18", C_ej=0.3,
                                    wr_on_ms=True, rtol=1e-7, atol=1e-9)
            rr.extend([
                1.5 * (np.log10(max(out["m_gain"], 10.0)) - np.log10(mg_o)),
                1.5 * (np.log10(max(out["m_max"], 10.0)) - np.log10(mm_o)),
                1.5 * (np.log10(max(out["m_final"], 10.0)) - np.log10(mf_o)),
            ])
        return np.asarray(rr)

    sol_wrms = least_squares(res_wrms, [-2.4, 0.82], bounds=([-4.5, 0.3], [-1.0, 1.8]), xtol=1e-5, ftol=1e-5)
    p_wrms = unpack_u2(sol_wrms.x)

    # Also fit BIFROST Sec. 2.2.3 sub-/super-600 M_sun PARSEC hybrid
    # (Grafener+2011 Eqs. 8-9 + Vink+2001 Eq. 24 + Vink+2011 Gamma_e kink <=600 M_sun, Vink18 >600 M_sun)
    def res_parsec(x):
        p = unpack_u2(x)
        rr = []
        for r in ds:
            out = integrate_vms_ode(r["Z_rel"], r["Sigma_h"], M_cl=1.5e5, m0=130.0,
                                    t_life_myr=3.5, params=p, wind_law="parsec_hybrid", C_ej=0.3,
                                    rtol=1e-7, atol=1e-9)
            rr.append(np.log10(max(out["m_final"], 10.0)) - np.log10(r["M_obs"]))
        for _, zv, mg_o, mm_o, mf_o in hd9_targets:
            out = integrate_vms_ode(zv, 3.15e6, M_cl=2.5e5, m0=130.0,
                                    t_life_myr=3.8, params=p, wind_law="parsec_hybrid", C_ej=0.3,
                                    rtol=1e-7, atol=1e-9)
            rr.extend([
                1.5 * (np.log10(max(out["m_gain"], 10.0)) - np.log10(mg_o)),
                1.5 * (np.log10(max(out["m_max"], 10.0)) - np.log10(mm_o)),
                1.5 * (np.log10(max(out["m_final"], 10.0)) - np.log10(mf_o)),
            ])
        return np.asarray(rr)

    sol_ph = least_squares(res_parsec, [-2.5, 0.87], bounds=([-4.5, 0.3], [-1.0, 1.8]), xtol=1e-5, ftol=1e-5)
    p_parsec = unpack_u2(sol_ph.x)

    best_p = p_unified
    sel_name = "unified_seg_wr_2p"

    # Compute in-sample RMSE on Fig. 5
    errs_u = [np.log10(integrate_vms_ode(r["Z_rel"], r["Sigma_h"], 1.5e5, 130.0, 3.5, best_p,
                                         wind_law="vink18", C_ej=0.3)["m_final"] / r["M_obs"]) for r in ds]
    rmse_u = float(np.sqrt(np.mean(np.asarray(errs_u) ** 2)))
    max_u = float(np.max(np.abs(errs_u)))

    errs_ph = [np.log10(integrate_vms_ode(r["Z_rel"], r["Sigma_h"], 1.5e5, 130.0, 3.5, p_parsec,
                                          wind_law="parsec_hybrid", C_ej=0.3)["m_final"] / r["M_obs"]) for r in ds]
    rmse_ph = float(np.sqrt(np.mean(np.asarray(errs_ph) ** 2)))
    max_ph = float(np.max(np.abs(errs_ph)))

    errs_leg = [np.log10(integrate_vms_ode(r["Z_rel"], r["Sigma_h"], 1.5e5, 150.0, 3.5, p_legacy,
                                           wind_law="vink18", C_ej=0.3, tau_he_myr=0.0, use_seg_gate=False)["m_final"] / r["M_obs"]) for r in ds]
    rmse_leg = float(np.sqrt(np.mean(np.asarray(errs_leg) ** 2)))
    max_leg = float(np.max(np.abs(errs_leg)))

    # HD9Z1/HD9Z2 checks
    def eval_hd9(p, label, tau_h=DEFAULT_TAU_HE_MYR, sg=True, wrms=False):
        out = {}
        for z_lbl, z_val, m_obs_rng, max_rng, g_obs in [
            ("HD9Z1", 0.01, (4747, 5988), (6131, 7263), (13327, 17367)),
            ("HD9Z2", 0.10, (2118, 2302), (4496, 5414), (17849, 21622)),
        ]:
            r = integrate_vms_ode(z_val, 3.15e6, M_cl=2.5e5, m0=130.0, t_life_myr=3.8,
                                  params=p, wind_law="vink18", C_ej=0.3, res_cap_frac=0.5,
                                  tau_he_myr=tau_h, use_seg_gate=sg, wr_on_ms=wrms)
            out[z_lbl] = {
                "m_final_pred": round(r["m_final"], 1), "m_final_obs": m_obs_rng,
                "m_max_pred": round(r["m_max"], 1), "m_max_obs": max_rng,
                "m_gain_pred": round(r["m_gain"], 1), "m_gain_obs": g_obs,
                "m_coll_pred": round(r["m_coll"], 1), "m_wind_pred": round(r["m_wind"], 1),
            }
        return {"model": label, "params": p, "hd9": out}

    hd9_checks = [
        eval_hd9(best_p, "unified_seg_wr_2p", DEFAULT_TAU_HE_MYR, True, False),
        eval_hd9(p_wrms, "unified_seg_wrms_2p", DEFAULT_TAU_HE_MYR, True, True),
        eval_hd9(p_legacy, "legacy_unrevised_3p", 0.0, False, False),
    ]

    # ------------------------------------------------------------------
    # 1B. Leave-One-Metallicity-Out (LOZO) CV on the 23 detected Fig. 5 points
    # ------------------------------------------------------------------
    unique_Z = sorted(set(r["Z_rel"] for r in ds))
    lozo_rows = []
    for z_hold in unique_Z:
        train = [r for r in ds if abs(r["Z_rel"] - z_hold) > 1e-6]
        test = [r for r in ds if abs(r["Z_rel"] - z_hold) <= 1e-6]

        def res_l(x):
            pl = unpack_u2(x)
            rr = [np.log10(max(integrate_vms_ode(r["Z_rel"], r["Sigma_h"], 1.5e5, 130.0, 3.5, pl,
                                                 C_ej=0.3, rtol=1e-7, atol=1e-9)["m_final"], 10.0)) - np.log10(r["M_obs"])
                  for r in train]
            for _, zv, mg_o, mm_o, mf_o in hd9_targets:
                if abs(zv - z_hold) > 1e-6:
                    out = integrate_vms_ode(zv, 3.15e6, 2.5e5, 130.0, 3.8, pl, C_ej=0.3, rtol=1e-7, atol=1e-9)
                    rr.extend([
                        1.5 * (np.log10(max(out["m_gain"], 10.0)) - np.log10(mg_o)),
                        1.5 * (np.log10(max(out["m_max"], 10.0)) - np.log10(mm_o)),
                        1.5 * (np.log10(max(out["m_final"], 10.0)) - np.log10(mf_o)),
                    ])
            return np.asarray(rr)

        sol = least_squares(res_l, [-2.5, 0.88], bounds=([-4.5, 0.3], [-1.0, 1.8]), xtol=1e-5, ftol=1e-5)
        pl = unpack_u2(sol.x)
        for r in test:
            pred_out = integrate_vms_ode(r["Z_rel"], r["Sigma_h"], M_cl=1.5e5, m0=130.0,
                                         t_life_myr=3.5, params=pl, wind_law="vink18", C_ej=0.3)
            pred = pred_out["m_final"]
            err_dex = float(np.log10(pred / r["M_obs"]))
            lozo_rows.append({
                "Z_heldout": z_hold, "Sigma_h": r["Sigma_h"],
                "M_obs": round(r["M_obs"], 1), "M_pred_lozo": round(pred, 1),
                "err_dex": round(err_dex, 4), "rel_err": round((pred - r["M_obs"]) / r["M_obs"], 4),
            })

    fig5_fit_rows = []
    for r in ds:
        pred_out = integrate_vms_ode(r["Z_rel"], r["Sigma_h"], M_cl=1.5e5, m0=130.0,
                                     t_life_myr=3.5, params=best_p, wind_law="vink18", C_ej=0.3)
        pred = pred_out["m_final"]
        pred_b_eq = bifrost_piecewise_Mbh(r["Sigma_h"], r["Z_rel"])
        fig5_fit_rows.append({
            "Sigma_h": r["Sigma_h"], "Z_rel": r["Z_rel"], "M_obs": round(r["M_obs"], 1),
            "M_ode_pred": round(pred, 1), "M_he_pred": round(pred_out["m_he_final"], 1),
            "err_dex": round(float(np.log10(pred / r["M_obs"])), 4),
            "M_bifrost_eq9_10": round(pred_b_eq, 1),
        })

    z_hi_pts = [r for r in fig5_fit_rows if r["Sigma_h"] == 2.943e5 and r["Z_rel"] >= 0.095]
    xw = np.log10([r["Z_rel"] ** 0.74 for r in z_hi_pts])
    s_obs_Z, _ = np.polyfit(xw, np.log10([r["M_obs"] for r in z_hi_pts]), 1)
    s_ode_Z, _ = np.polyfit(xw, np.log10([r["M_ode_pred"] for r in z_hi_pts]), 1)
    lozo_rmse = float(np.sqrt(np.mean([r["err_dex"] ** 2 for r in lozo_rows])))

    # ------------------------------------------------------------------
    # 1C. Full 45-cell IM3 detection & non-detection validation (Figs. 3-5!)
    #     Includes ALL 23 detections + ALL 22 non-detections + legacy ablation + MC f_IMBH
    # ------------------------------------------------------------------
    f3_map = {}
    smap_f3 = {"Sigma_1.37e4": 1.37e4, "Sigma_2.94e4": 2.94e4, "Sigma_6.34e4": 6.34e4,
               "Sigma_1.37e5": 1.366e5, "Sigma_2.94e5": 2.943e5}
    for k, pts in bd["fig_3"]["curves"].items():
        sh = smap_f3[k]
        for zv, fv in pts:
            f3_map[(sh, zv)] = fv

    im3_rows = []
    cm_rev = {"TP": 0, "TN": 0, "FP": 0, "FN": 0}
    cm_ph = {"TP": 0, "TN": 0, "FP": 0, "FN": 0}
    cm_leg = {"TP": 0, "TN": 0, "FP": 0, "FN": 0}
    cm_wrms = {"TP": 0, "TN": 0, "FP": 0, "FN": 0}
    cm_eq9 = {"TP": 0, "TN": 0, "FP": 0, "FN": 0}

    for cell in bd["fig_4"]["im3_45_cells"]:
        sh = float(cell["Sigma_h"])
        zv = float(cell["Z_rel"])
        has_obs = bool(cell["has_runaway_imbh"])
        m_obs = float(cell["M_imbh_obs"])
        m_sbh = float(cell["M_stellar_bh_obs"])
        f_obs_300 = float(f3_map.get((sh, zv), 0.0))
        eq9_val = float(bifrost_piecewise_Mbh(sh, zv))

        # Revised unified model (Vink18 MS + Costa+2021 WR post-MS)
        r_rev = integrate_vms_ode(zv, sh, M_cl=1.5e5, m0=130.0, t_life_myr=3.5,
                                  params=best_p, wind_law="vink18", C_ej=0.3)
        ft_rev, mr_rev = classify_remnant_fate(r_rev["m_final"], zv, m_he=r_rev["m_he_final"])
        pred_rev = ft_rev in ("DC_IMBH", "GR_instab_SMS")

        # Sub-/super-600 M_sun PARSEC hybrid (Grafener+2011 + Vink+2001/2011 <=600, Vink18 >600)
        r_ph = integrate_vms_ode(zv, sh, M_cl=1.5e5, m0=130.0, t_life_myr=3.5,
                                 params=p_parsec, wind_law="parsec_hybrid", C_ej=0.3)
        ft_ph, mr_ph = classify_remnant_fate(r_ph["m_final"], zv, m_he=r_ph["m_he_final"])
        pred_ph = ft_ph in ("DC_IMBH", "GR_instab_SMS")

        # MS+post-MS WR ablation
        r_wm = integrate_vms_ode(zv, sh, M_cl=1.5e5, m0=130.0, t_life_myr=3.5,
                                 params=p_wrms, wind_law="vink18", C_ej=0.3, wr_on_ms=True)
        ft_wm, mr_wm = classify_remnant_fate(r_wm["m_final"], zv, m_he=r_wm["m_he_final"])
        pred_wm = ft_wm in ("DC_IMBH", "GR_instab_SMS")

        # Unrevised legacy baseline (f_He=1.0, tau_he=0, no seg gate, pi_high=130)
        r_leg = integrate_vms_ode(zv, sh, M_cl=1.5e5, m0=130.0, t_life_myr=4.0,
                                  params=p_legacy, wind_law="vink18", C_ej=0.3,
                                  tau_he_myr=0.0, use_seg_gate=False)
        ft_leg, mr_leg = classify_remnant_fate(r_leg["m_final"], zv, m_he=None, f_He=1.0, pi_high_he=130.0)
        pred_leg = ft_leg in ("DC_IMBH", "GR_instab_SMS")

        # Zero-collision single-star control (m0=130, A_seg=0)
        r_nc = integrate_vms_ode(zv, sh, M_cl=1.5e5, m0=130.0, t_life_myr=3.5,
                                 params={**best_p, "A_seg": 0.0}, wind_law="vink18", C_ej=0.3)
        ft_nc, mr_nc = classify_remnant_fate(r_nc["m_final"], zv, m_he=r_nc["m_he_final"])

        # Stochastic MC (N=2000) for f_IMBH comparison against Fig. 3
        mc_c = run_poisson_mc(2000, zv, sh, M_cl=1.5e5, params=best_p,
                              f_wind=1.0, C_ej=0.3, dt_myr=0.015, seed=1000 + len(im3_rows))

        for cm, pr in [(cm_rev, pred_rev), (cm_ph, pred_ph), (cm_leg, pred_leg), (cm_wrms, pred_wm), (cm_eq9, eq9_val > 0.0)]:
            if has_obs and pr:
                cm["TP"] += 1
            elif not has_obs and not pr:
                cm["TN"] += 1
            elif not has_obs and pr:
                cm["FP"] += 1
            else:
                cm["FN"] += 1

        im3_rows.append({
            "Sigma_h": sh, "Z_rel": zv,
            "BIFROST_has_IMBH": int(has_obs), "BIFROST_M_imbh": round(m_obs, 1),
            "BIFROST_M_stellar_bh": round(m_sbh, 1), "BIFROST_f_IMBH_gt300": round(f_obs_300, 2),
            "BIFROST_Eq9_Mbh": round(eq9_val, 1),
            "rev_m_tams": round(r_rev["m_tams"], 1), "rev_m_final": round(r_rev["m_final"], 1),
            "rev_m_he": round(r_rev["m_he_final"], 1), "rev_fate": ft_rev, "rev_m_rem": round(mr_rev, 1),
            "rev_match": int(pred_rev == has_obs),
            "parsec_hyb_m_final": round(r_ph["m_final"], 1), "parsec_hyb_m_he": round(r_ph["m_he_final"], 1),
            "parsec_hyb_fate": ft_ph, "parsec_hyb_match": int(pred_ph == has_obs),
            "mc_f_IMBH_135": round(mc_c["f_imbh_135"], 3), "mc_f_IMBH_gt300": round(mc_c["f_imbh_300"], 3),
            "wrms_m_final": round(r_wm["m_final"], 1), "wrms_fate": ft_wm,
            "legacy_m_final": round(r_leg["m_final"], 1), "legacy_fate": ft_leg,
            "legacy_match": int(pred_leg == has_obs),
            "nocoll_fate": ft_nc, "nocoll_m_rem": round(mr_nc, 1),
        })

    # ------------------------------------------------------------------
    # 1D. 135-cell IM1-IM3 Table 2 suite vs Rantala+2026 Eq. (9)
    # ------------------------------------------------------------------
    im13_setups = [
        ("IM1D1", 2.3e4, 123.1, 4.10e3),  ("IM1D2", 2.3e4, 123.1, 8.90e3),
        ("IM1D3", 2.3e4, 123.1, 1.91e4),  ("IM1D4", 2.3e4, 123.1, 4.11e4),
        ("IM1D5", 2.3e4, 123.1, 8.86e4),
        ("IM2D1", 5.9e4, 150.0, 7.50e3),  ("IM2D2", 5.9e4, 150.0, 1.62e4),
        ("IM2D3", 5.9e4, 150.0, 3.49e4),  ("IM2D4", 5.9e4, 150.0, 7.52e4),
        ("IM2D5", 5.9e4, 150.0, 1.62e5),
        ("IM3D1", 1.5e5, 150.0, 1.37e4),  ("IM3D2", 1.5e5, 150.0, 2.94e4),
        ("IM3D3", 1.5e5, 150.0, 6.34e4),  ("IM3D4", 1.5e5, 150.0, 1.366e5),
        ("IM3D5", 1.5e5, 150.0, 2.943e5),
    ]
    im13_rows = []
    cm_135 = {"TP": 0, "TN": 0, "FP": 0, "FN": 0}
    cm_135_ph = {"TP": 0, "TN": 0, "FP": 0, "FN": 0}
    for mdl, mcl, m0i, sh in im13_setups:
        for zv in Z_GRID_BIFROST:
            eq9 = float(bifrost_piecewise_Mbh(sh, zv))
            r = integrate_vms_ode(zv, sh, M_cl=mcl, m0=m0i, t_life_myr=3.5,
                                  params=best_p, wind_law="vink18", C_ej=0.3)
            ft, mr = classify_remnant_fate(r["m_final"], zv, m_he=r["m_he_final"])
            pr = ft in ("DC_IMBH", "GR_instab_SMS")
            r_ph = integrate_vms_ode(zv, sh, M_cl=mcl, m0=m0i, t_life_myr=3.5,
                                     params=p_parsec, wind_law="parsec_hybrid", C_ej=0.3)
            ft_ph, mr_ph = classify_remnant_fate(r_ph["m_final"], zv, m_he=r_ph["m_he_final"])
            pr_ph = ft_ph in ("DC_IMBH", "GR_instab_SMS")
            e9_has = eq9 > 0.0
            for cm_loc, pr_loc in [(cm_135, pr), (cm_135_ph, pr_ph)]:
                if e9_has and pr_loc:
                    cm_loc["TP"] += 1
                elif not e9_has and not pr_loc:
                    cm_loc["TN"] += 1
                elif not e9_has and pr_loc:
                    cm_loc["FP"] += 1
                else:
                    cm_loc["FN"] += 1
            im13_rows.append({
                "model": mdl, "M_cl": mcl, "m_max0": m0i, "Sigma_h": sh, "Z_rel": zv,
                "Eq9_Mbh": round(eq9, 1), "Eq9_has_IMBH": int(e9_has),
                "rev_m_final": round(r["m_final"], 1), "rev_m_he": round(r["m_he_final"], 1),
                "rev_fate": ft, "rev_m_rem": round(mr, 1), "agree_Eq9": int(pr == e9_has),
                "parsec_hyb_m_final": round(r_ph["m_final"], 1), "parsec_hyb_fate": ft_ph,
                "parsec_hyb_agree_Eq9": int(pr_ph == e9_has),
            })

    # ------------------------------------------------------------------
    # 1E. Single-star zero-collision benchmark vs Costa+2025 Tables F.1-F.2
    # ------------------------------------------------------------------
    # Exact published PARSEC v2.0 single-star benchmarks (Z_abs -> Z_rel = Z_abs/0.02)
    parsec_ref = [
        (0.005, 100, 3.15, 97.2, 32.8, "FSN"),   (0.005, 200, 2.51, 196.5, 113.2, "PISN"),
        (0.005, 300, 2.29, 291.8, 175.0, "DBH"), (0.005, 600, 2.01, 560.4, 359.8, "DBH"),
        (0.050, 100, 3.19, 75.1, 34.6, "PPISN"), (0.050, 200, 2.55, 157.6, 89.8, "PISN"),
        (0.050, 300, 2.31, 213.8, 174.6, "DBH"), (0.050, 600, 2.06, 439.8, 323.5, "DBH"),
        (0.300, 100, 3.17, 52.1, 51.6, "PPISN"), (0.300, 200, 2.54, 105.0, 103.9, "PISN"),
        (0.300, 300, 2.32, 158.2, 156.7, "DBH"), (0.300, 600, 2.07, 314.8, 311.7, "DBH"),
        (0.500, 100, 3.15, 38.5, 38.2, "PPISN"), (0.500, 200, 2.55, 73.6, 72.9, "PISN"),
        (0.500, 300, 2.33, 108.3, 107.3, "PISN"),(0.500, 400, 2.22, 141.5, 140.1, "DBH"),
        (0.500, 600, 2.10, 186.8, 185.0, "DBH"),
        (1.000, 100, 3.18, 17.4, 17.2, "FSN"),   (1.000, 200, 2.65, 25.1, 24.8, "FSN"),
        (1.000, 300, 2.44, 33.2, 32.9, "FSN"),   (1.000, 400, 2.35, 35.0, 34.6, "PPISN"),
        (1.000, 600, 2.32, 34.8, 34.4, "PPISN"),
    ]
    ss_rows = []
    for zr, m0s, tl_s, mp_ref, mhe_ref, ft_ref in parsec_ref:
        r = integrate_vms_ode(zr, 1e4, M_cl=1.5e5, m0=float(m0s), t_life_myr=tl_s,
                              params={"A_seg": 0.0, "use_seg_gate": False},
                              wind_law="vink18", C_ej=0.0, use_seg_gate=False)
        ft_m, mr_m = classify_remnant_fate(r["m_final"], zr, m_he=r["m_he_final"])
        r_ph = integrate_vms_ode(zr, 1e4, M_cl=1.5e5, m0=float(m0s), t_life_myr=tl_s,
                                 params={"A_seg": 0.0, "use_seg_gate": False},
                                 wind_law="parsec_hybrid", C_ej=0.0, use_seg_gate=False)
        ft_ph, mr_ph = classify_remnant_fate(r_ph["m_final"], zr, m_he=r_ph["m_he_final"])
        ss_rows.append({
            "Z_rel": zr, "M_ZAMS": m0s, "t_life_Myr": tl_s,
            "PARSEC_M_preSN": mp_ref, "PARSEC_M_He": mhe_ref, "PARSEC_fate": ft_ref,
            "model_M_preSN": round(r["m_final"], 1), "model_M_He": round(r["m_he_final"], 1),
            "model_fate": ft_m, "model_M_rem": round(mr_m, 1),
            "IMBH_match": int((ft_ref == "DBH") == (ft_m == "DC_IMBH")),
            "parsec_hyb_M_preSN": round(r_ph["m_final"], 1), "parsec_hyb_M_He": round(r_ph["m_he_final"], 1),
            "parsec_hyb_fate": ft_ph, "parsec_hyb_IMBH_match": int((ft_ref == "DBH") == (ft_ph == "DC_IMBH")),
        })
    ss_rmse_v18 = float(np.sqrt(np.mean([np.log10(r["model_M_preSN"] / r["PARSEC_M_preSN"]) ** 2 for r in ss_rows])))
    ss_rmse_ph = float(np.sqrt(np.mean([np.log10(r["parsec_hyb_M_preSN"] / r["PARSEC_M_preSN"]) ** 2 for r in ss_rows])))

    # 1F. Starting-mass m0 and pi_high_he=130 vs 135 robustness across all 45 IM3 cells
    m0_robustness = []
    for m0_test in [80.0, 100.0, 130.0, 150.0]:
        cm_m0 = {"TP": 0, "TN": 0, "FP": 0, "FN": 0}
        cm_m0_ph = {"TP": 0, "TN": 0, "FP": 0, "FN": 0}
        nc_false_imbh = 0
        d3z9_fate = ""
        d3z9_mhe = np.nan
        for cell in bd["fig_4"]["im3_45_cells"]:
            sh = float(cell["Sigma_h"])
            zv = float(cell["Z_rel"])
            has_obs = bool(cell["has_runaway_imbh"])
            r_t = integrate_vms_ode(zv, sh, M_cl=1.5e5, m0=m0_test, t_life_myr=3.5,
                                    params=best_p, wind_law="vink18", C_ej=0.3)
            ft_t, _ = classify_remnant_fate(r_t["m_final"], zv, m_he=r_t["m_he_final"])
            pr_t = ft_t in ("DC_IMBH", "GR_instab_SMS")
            r_tph = integrate_vms_ode(zv, sh, M_cl=1.5e5, m0=m0_test, t_life_myr=3.5,
                                      params=p_parsec, wind_law="parsec_hybrid", C_ej=0.3)
            ft_tph, _ = classify_remnant_fate(r_tph["m_final"], zv, m_he=r_tph["m_he_final"])
            pr_tph = ft_tph in ("DC_IMBH", "GR_instab_SMS")
            for cm_loc, pr_loc in [(cm_m0, pr_t), (cm_m0_ph, pr_tph)]:
                if has_obs and pr_loc:
                    cm_loc["TP"] += 1
                elif not has_obs and not pr_loc:
                    cm_loc["TN"] += 1
                elif not has_obs and pr_loc:
                    cm_loc["FP"] += 1
                else:
                    cm_loc["FN"] += 1
            if abs(sh - 6.34e4) < 1e3 and abs(zv - 1.0) < 1e-3:
                d3z9_fate = ft_t
                d3z9_mhe = round(r_t["m_he_final"], 1)
            r_nc0 = integrate_vms_ode(zv, sh, M_cl=1.5e5, m0=m0_test, t_life_myr=3.5,
                                      params={**best_p, "A_seg": 0.0}, wind_law="vink18", C_ej=0.3)
            ft_nc0, _ = classify_remnant_fate(r_nc0["m_final"], zv, m_he=r_nc0["m_he_final"])
            if ft_nc0 in ("DC_IMBH", "GR_instab_SMS"):
                nc_false_imbh += 1
        m0_robustness.append({
            "m0_Msun": m0_test, **cm_m0,
            "accuracy": round((cm_m0["TP"] + cm_m0["TN"]) / 45.0, 4),
            "parsec_hyb_acc": round((cm_m0_ph["TP"] + cm_m0_ph["TN"]) / 45.0, 4),
            "parsec_hyb_TN": cm_m0_ph["TN"],
            "IM3D3Z9_m_he": d3z9_mhe, "IM3D3Z9_fate": d3z9_fate,
            "nocoll_false_imbh_of_45": nc_false_imbh,
        })
    pi130_identical = all(
        classify_remnant_fate(r["rev_m_final"], r["Z_rel"], m_he=r["rev_m_he"], pi_high_he=130.0)[0] == r["rev_fate"]
        for r in im3_rows
    )

    return {
        "fits_comparison": [
            {"name": "unified_seg_wr_2p", "params": p_unified, "rmse_dex": rmse_u, "max_dex": max_u},
            {"name": "parsec_hybrid_2p", "params": p_parsec, "rmse_dex": rmse_ph, "max_dex": max_ph},
            {"name": "legacy_unrevised_3p", "params": p_legacy, "rmse_dex": rmse_leg, "max_dex": max_leg},
        ],
        "selected_model_name": sel_name,
        "selected_params": best_p,
        "parsec_hybrid_params": p_parsec,
        "legacy_params": p_legacy,
        "wrms_params": p_wrms,
        "lozo_rmse_dex": lozo_rmse,
        "lozo_rows": lozo_rows,
        "fig5_fit_rows": fig5_fit_rows,
        "hd9_extrapolations": hd9_checks,
        "high_Z_effective_wind_slope_I3D5": {
            "Z_range": "0.10-1.00 Z_sun",
            "bifrost_fig5_slope_vs_Z074": float(s_obs_Z),
            "ode_pred_slope_vs_Z074": float(s_ode_Z),
        },
        "im3_45cell_confusion": {
            "revised_unified": cm_rev,
            "parsec_hybrid": cm_ph,
            "revised_wrms_ablation": cm_wrms,
            "legacy_unrevised": cm_leg,
            "bifrost_eq9_reference": cm_eq9,
        },
        "im3_45cell_rows": im3_rows,
        "im3_m0_robustness": m0_robustness,
        "im3_pi130_vs_135_identical": bool(pi130_identical),
        "im13_135cell_confusion_vs_eq9": cm_135,
        "im13_135cell_parsec_hybrid_vs_eq9": cm_135_ph,
        "im13_135cell_rows": im13_rows,
        "single_star_parsec_rows": ss_rows,
        "single_star_imbh_agreement": f"{sum(r['IMBH_match'] for r in ss_rows)}/{len(ss_rows)}",
        "single_star_parsec_hyb_imbh_agreement": f"{sum(r['parsec_hyb_IMBH_match'] for r in ss_rows)}/{len(ss_rows)}",
        "single_star_rmse_dex": {"vink18_wr": round(ss_rmse_v18, 4), "parsec_hybrid": round(ss_rmse_ph, 4)},
    }


# ==============================================================================
# STAGE 2: Factorial decomposition of BIFROST Fig. B1 f_wind^-0.12 anomaly
# ==============================================================================
def run_stage2_fwind_anomaly(bd, params):
    f_vals = np.array([0.125, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0])
    b1 = bd["fig_b1"]
    obs_mean = np.array([r["mean"] for r in b1["summary_table"]])
    obs_max = np.array([r["max"] for r in b1["summary_table"]])

    def fit_s(y):
        s, it = np.polyfit(np.log10(f_vals), np.log10(y), 1)
        return float(s), float(it)

    ablation_rows = []
    curves = {}

    # A0: Steady state constant supply, C=0
    y_a0 = [integrate_vms_ode(0.10, 2.943e5, m0=150.0, t_life_myr=100.0, wind_law="vink18",
                              f_wind=f, C_ej=0.0, res_cap_frac=1e9, const_supply_yr=5e-4,
                              tau_he_myr=0.0, use_seg_gate=False)["m_final"] for f in f_vals]
    s, it = fit_s(y_a0)
    ablation_rows.append({"step": "A0_steady_state_const_C0", "slope": round(s, 4), "inter_log10": round(it, 4),
                          "M_f0125": round(y_a0[0], 1), "M_f1": round(y_a0[3], 1), "M_f8": round(y_a0[-1], 1)})
    curves["A0_steady_state"] = y_a0

    # A1: Steady state with naive constant-density gravitational focusing alpha_g = 1 + delta(0.1) = 1.686
    ablation_rows.append({"step": "A1_steady_focusing_analytic", "slope": round(-1.0 / (2.1 - 1.686), 4),
                          "inter_log10": np.nan, "M_f0125": np.nan, "M_f1": np.nan, "M_f8": np.nan})

    # A2: Finite lifetime + decaying supply + post-MS WR, C=0, uniform boost
    y_a2 = [integrate_vms_ode(0.10, 2.943e5, M_cl=1.5e5, m0=130.0, t_life_myr=3.5, params=params,
                              wind_law="vink18", f_wind=f, m_boost_min=0.0, C_ej=0.0)["m_final"] for f in f_vals]
    s, it = fit_s(y_a2)
    ablation_rows.append({"step": "A2_finite_life_decay_C0_uniform", "slope": round(s, 4), "inter_log10": round(it, 4),
                          "M_f0125": round(y_a2[0], 1), "M_f1": round(y_a2[3], 1), "M_f8": round(y_a2[-1], 1)})
    curves["A2_finite_decay_C0"] = y_a2

    # A3: + collisional ejecta (C=0.3 both), uniform boost
    y_a3 = [integrate_vms_ode(0.10, 2.943e5, M_cl=1.5e5, m0=130.0, t_life_myr=3.5, params=params,
                              wind_law="vink18", f_wind=f, m_boost_min=0.0, C_ej=0.3)["m_final"] for f in f_vals]
    s, it = fit_s(y_a3)
    ablation_rows.append({"step": "A3_plus_ejecta_C03_uniform", "slope": round(s, 4), "inter_log10": round(it, 4),
                          "M_f0125": round(y_a3[0], 1), "M_f1": round(y_a3[3], 1), "M_f8": round(y_a3[-1], 1)})
    curves["A3_ejecta_uniform"] = y_a3

    # A4: + exact Appendix B >600 M_sun wind-boost switch (ODE with Filippov sliding + post-MS WR)
    y_a4 = [integrate_vms_ode(0.10, 2.943e5, M_cl=1.5e5, m0=130.0, t_life_myr=3.5, params=params,
                              wind_law="vink18", f_wind=f, m_boost_min=600.0, C_ej=0.3)["m_final"] for f in f_vals]
    s, it = fit_s(y_a4)
    ablation_rows.append({"step": "A4_plus_600Msun_cliff_ODE", "slope": round(s, 4), "inter_log10": round(it, 4),
                          "M_f0125": round(y_a4[0], 1), "M_f1": round(y_a4[3], 1), "M_f8": round(y_a4[-1], 1)})
    curves["A4_cliff_ODE"] = y_a4

    # A5: Full stochastic Poisson-chain MC (N_MC = 20,000 per f_wind) WITH >600 M_sun cliff
    mc_cliff_rows = []
    y_a5_mean, y_a5_max10, y_a5_p05, y_a5_p95, y_a5_med = [], [], [], [], []
    for k, f in enumerate(f_vals):
        r = run_poisson_mc(20000, 0.10, 2.943e5, M_cl=1.5e5, params=params,
                           f_wind=float(f), m_boost_min=600.0, C_ej=0.3,
                           m0_range=(110.0, 150.0), t_life_range=(2.5, 4.0),
                           alpha_imf=1.35, m2_min=0.5, m2_max=150.0,
                           p_vms_merger=0.005, dt_myr=0.01, seed=500 + k)
        y_a5_mean.append(r["mean"])
        y_a5_med.append(r["median"])
        y_a5_max10.append(r["max_10"])
        y_a5_p05.append(r["p05"])
        y_a5_p95.append(r["p95"])
        mc_cliff_rows.append({"f_wind": float(f), **r})
    s_m, i_m = fit_s(y_a5_mean)
    s_x, i_x = fit_s(y_a5_max10)
    ablation_rows.append({"step": "A5_full_MC_cliff_mean", "slope": round(s_m, 4), "inter_log10": round(i_m, 4),
                          "M_f0125": round(y_a5_mean[0], 1), "M_f1": round(y_a5_mean[3], 1), "M_f8": round(y_a5_mean[-1], 1)})
    ablation_rows.append({"step": "A5_full_MC_cliff_max10", "slope": round(s_x, 4), "inter_log10": round(i_x, 4),
                          "M_f0125": round(y_a5_max10[0], 1), "M_f1": round(y_a5_max10[3], 1), "M_f8": round(y_a5_max10[-1], 1)})

    # A6: Full stochastic Poisson-chain MC WITHOUT >600 cliff
    y_a6_mean, y_a6_max10 = [], []
    for k, f in enumerate(f_vals):
        r = run_poisson_mc(20000, 0.10, 2.943e5, M_cl=1.5e5, params=params,
                           f_wind=float(f), m_boost_min=0.0, C_ej=0.3,
                           m0_range=(110.0, 150.0), t_life_range=(2.5, 4.0),
                           alpha_imf=1.35, m2_min=0.5, m2_max=150.0,
                           p_vms_merger=0.005, dt_myr=0.01, seed=700 + k)
        y_a6_mean.append(r["mean"])
        y_a6_max10.append(r["max_10"])
    s6m, i6m = fit_s(y_a6_mean)
    s6x, i6x = fit_s(y_a6_max10)
    ablation_rows.append({"step": "A6_full_MC_uniform_mean", "slope": round(s6m, 4), "inter_log10": round(i6m, 4),
                          "M_f0125": round(y_a6_mean[0], 1), "M_f1": round(y_a6_mean[3], 1), "M_f8": round(y_a6_mean[-1], 1)})
    ablation_rows.append({"step": "A6_full_MC_uniform_max10", "slope": round(s6x, 4), "inter_log10": round(i6x, 4),
                          "M_f0125": round(y_a6_max10[0], 1), "M_f1": round(y_a6_max10[3], 1), "M_f8": round(y_a6_max10[-1], 1)})

    # A7: Falsifiable prediction for ultra-dense HD9Z1 & HD9Z2 (M >> 600 M_sun -> no cliff hit)
    y_hd9z1 = [integrate_vms_ode(0.01, 3.15e6, M_cl=2.5e5, m0=130.0, t_life_myr=3.8, params=params,
                                 wind_law="vink18", f_wind=f, m_boost_min=600.0, C_ej=0.3)["m_final"] for f in f_vals]
    y_hd9z2 = [integrate_vms_ode(0.10, 3.15e6, M_cl=2.5e5, m0=130.0, t_life_myr=3.8, params=params,
                                 wind_law="vink18", f_wind=f, m_boost_min=600.0, C_ej=0.3)["m_final"] for f in f_vals]
    s7_1, i7_1 = fit_s(y_hd9z1)
    s7_2, i7_2 = fit_s(y_hd9z2)
    ablation_rows.append({"step": "A7_HD9Z1_prediction_600cliff", "slope": round(s7_1, 4), "inter_log10": round(i7_1, 4),
                          "M_f0125": round(y_hd9z1[0], 1), "M_f1": round(y_hd9z1[3], 1), "M_f8": round(y_hd9z1[-1], 1)})
    ablation_rows.append({"step": "A7_HD9Z2_prediction_600cliff", "slope": round(s7_2, 4), "inter_log10": round(i7_2, 4),
                          "M_f0125": round(y_hd9z2[0], 1), "M_f1": round(y_hd9z2[3], 1), "M_f8": round(y_hd9z2[-1], 1)})

    # A8: Illustrative delayed mass-delivery test (flat [2.0, 3.15] Myr MS window + 0.35 Myr post-MS)
    p_del = {"A_seg": 1.75e-3, "alpha_Sigma": 0.0, "alpha_M": 0.0, "t_dec": 1e6, "p_dec": 0.0,
             "t_seg": 0.05, "t_on": 2.0, "gamma_R": 0.0, "gamma_m": 0.0, "use_seg_gate": False}
    y_a8_ode = [integrate_vms_ode(0.10, 2.943e5, M_cl=1.5e5, m0=130.0, t_life_myr=3.5, params=p_del,
                                  wind_law="vink18", f_wind=f, m_boost_min=600.0, C_ej=0.3,
                                  use_seg_gate=False)["m_final"] for f in f_vals]
    s8o, i8o = fit_s(y_a8_ode)
    ablation_rows.append({"step": "A8_delayed_Fig2_ODE_cliff", "slope": round(s8o, 4), "inter_log10": round(i8o, 4),
                          "M_f0125": round(y_a8_ode[0], 1), "M_f1": round(y_a8_ode[3], 1), "M_f8": round(y_a8_ode[-1], 1)})
    y_a8_mean, y_a8_max10, y_a8_p05, y_a8_p95 = [], [], [], []
    for k, f in enumerate(f_vals):
        r = run_poisson_mc(20000, 0.10, 2.943e5, M_cl=1.5e5, params=p_del,
                           f_wind=float(f), m_boost_min=600.0, C_ej=0.3,
                           m0_range=(110.0, 150.0), t_life_range=(3.2, 4.0),
                           alpha_imf=1.35, m2_min=0.5, m2_max=150.0,
                           p_vms_merger=0.005, dt_myr=0.01, seed=900 + k, use_seg_gate=False)
        y_a8_mean.append(r["mean"])
        y_a8_max10.append(r["max_10"])
        y_a8_p05.append(r["p05"])
        y_a8_p95.append(r["p95"])
    s8m, i8m = fit_s(y_a8_mean)
    s8x, i8x = fit_s(y_a8_max10)
    ablation_rows.append({"step": "A8_delayed_Fig2_MC_mean", "slope": round(s8m, 4), "inter_log10": round(i8m, 4),
                          "M_f0125": round(y_a8_mean[0], 1), "M_f1": round(y_a8_mean[3], 1), "M_f8": round(y_a8_mean[-1], 1)})
    ablation_rows.append({"step": "A8_delayed_Fig2_MC_max10", "slope": round(s8x, 4), "inter_log10": round(i8x, 4),
                          "M_f0125": round(y_a8_max10[0], 1), "M_f1": round(y_a8_max10[3], 1), "M_f8": round(y_a8_max10[-1], 1)})

    y_a8u_mean = []
    for k, f in enumerate(f_vals):
        ru = run_poisson_mc(20000, 0.10, 2.943e5, M_cl=1.5e5, params=p_del,
                            f_wind=float(f), m_boost_min=600.0, C_ej=0.3,
                            m0_range=(110.0, 150.0), t_life_range=(2.5, 4.0),
                            alpha_imf=1.35, m2_min=0.5, m2_max=150.0,
                            p_vms_merger=0.005, dt_myr=0.01, seed=950 + k, use_seg_gate=False)
        y_a8u_mean.append(ru["mean"])
    s8um, i8um = fit_s(y_a8u_mean)
    ablation_rows.append({"step": "A8_delayed_Fig2_MC_t25_40_mean", "slope": round(s8um, 4), "inter_log10": round(i8um, 4),
                          "M_f0125": round(y_a8u_mean[0], 1), "M_f1": round(y_a8u_mean[3], 1), "M_f8": round(y_a8u_mean[-1], 1)})

    eq_diag = []
    for cl, m_typ, z_typ, t_eff in [
        ("I3D5Z5 (delayed Fig. 2)", 1143.0, 0.10, 1.0),
        ("I3D5Z5 (early decay)", 1143.0, 0.10, 3.0),
        ("HD9Z1 (Z=0.01)", 5273.0, 0.01, 2.8),
        ("HD9Z2 (Z=0.10)", 2240.0, 0.10, 3.0),
    ]:
        tau_w = m_typ / (float(vink18_mdot(m_typ, z_typ)) * 1e6)
        eq_diag.append({"cluster": cl, "m_typ": m_typ, "Z_rel": z_typ, "t_eff_Myr": t_eff,
                        "tau_wind_Myr": round(tau_w, 3), "ratio_teff_tauw": round(t_eff / tau_w, 3)})

    return {
        "f_vals": f_vals.tolist(),
        "bifrost_obs_mean": obs_mean.tolist(),
        "bifrost_obs_max": obs_max.tolist(),
        "bifrost_ols_mean": b1["ols_mean_log10"],
        "bifrost_ols_max": b1["ols_max_log10"],
        "ablation_rows": ablation_rows,
        "curves": curves,
        "mc_cliff": {
            "rows": mc_cliff_rows,
            "mean": y_a5_mean, "median": y_a5_med, "max_10": y_a5_max10,
            "p05": y_a5_p05, "p95": y_a5_p95,
        },
        "mc_uniform": {"mean": y_a6_mean, "max_10": y_a6_max10},
        "mc_delayed": {"mean": y_a8_mean, "max_10": y_a8_max10, "p05": y_a8_p05, "p95": y_a8_p95},
        "wind_eq_number": eq_diag,
        "hd9_fwind_curves": {"HD9Z1": y_hd9z1, "HD9Z2": y_hd9z2},
    }


# ==============================================================================
# STAGE 3: Matched-metallicity Vergara+2025 re-evaluation & wind-cap thresholds
# ==============================================================================
def find_mdot_cap_crit(Sigma_h, Z_rel, params, target_mass, M_cl=2.5e5, t_life_myr=4.0,
                       m0=130.0, C_ej=0.3, ej_mode="both", f_R=1.0, radius_mode="bifrost",
                       res_cap_frac=0.5):
    """Solve for critical wind cap mdot_max [M_sun/yr] giving m_final == target_mass."""
    def eval_m(log_cap):
        cap = 10.0 ** log_cap
        return integrate_vms_ode(
            Z_rel, Sigma_h, M_cl=M_cl, m0=m0, t_life_myr=t_life_myr, params=params,
            wind_law="vink18_capped", mdot_cap=cap, C_ej=C_ej, ej_mode=ej_mode,
            f_R=f_R, radius_mode=radius_mode, res_cap_frac=res_cap_frac,
            rtol=1e-7, atol=1e-9,
        )["m_final"] - target_mass

    hi_m = eval_m(-6.0)
    lo_m = eval_m(-0.5)
    if hi_m < 0.0:
        return np.nan
    if lo_m >= 0.0:
        return np.inf
    lc = brentq(eval_m, -6.0, -0.5, xtol=1e-3, maxiter=40)
    return float(10.0 ** lc)


def run_stage3_windcap_and_reconcile(bd, params):
    # 3A. Reproduce Rantala+2026 Sec. 4.2 / Fig. C1 Z=0.01 Z_sun benchmark (prior result!)
    hd9_uncap = integrate_vms_ode(0.01, 3.15e6, M_cl=2.5e5, m0=130.0, t_life_myr=4.0, params=params,
                                  wind_law="vink18", C_ej=0.3, res_cap_frac=0.5, record_history=True)
    hd9_cap = integrate_vms_ode(0.01, 3.15e6, M_cl=2.5e5, m0=130.0, t_life_myr=4.0, params=params,
                                wind_law="vink18_capped", mdot_cap=1.5e-4, C_ej=0.3, res_cap_frac=0.5, record_history=True)
    hd9_gieles = integrate_vms_ode(0.01, 3.15e6, M_cl=2.5e5, m0=130.0, t_life_myr=4.0, params=params,
                                   wind_law="gieles18", gieles_z_exp=0.0, C_ej=0.3, res_cap_frac=0.5, record_history=True)
    hd9_gieles_z = integrate_vms_ode(0.01, 3.15e6, M_cl=2.5e5, m0=130.0, t_life_myr=4.0, params=params,
                                     wind_law="gieles18", gieles_z_exp=0.8, C_ej=0.3, res_cap_frac=0.5, record_history=True)
    hd9_sabh = integrate_vms_ode(0.01, 3.15e6, M_cl=2.5e5, m0=130.0, t_life_myr=4.0, params=params,
                                 wind_law="sabhahit_kink", gieles_z_exp=0.8, C_ej=0.3, res_cap_frac=0.5, record_history=True)

    fig_c1_check = {
        "bifrost_c1_uncapped_max": [round(max(p[1] for p in c), 1) for c in bd["fig_c1"]["uncapped"]],
        "bifrost_c1_capped_t4": [round(c[-1][1], 1) for c in bd["fig_c1"]["capped"]],
        "ode_uncapped_m_max": round(hd9_uncap["m_max"], 1),
        "ode_uncapped_m_t4": round(hd9_uncap["m_final"], 1),
        "ode_capped_1p5e4_m_t4": round(hd9_cap["m_final"], 1),
        "ode_gieles18_unscaled_m_t4": round(hd9_gieles["m_final"], 1),
        "ode_gieles18_Z08_m_t4": round(hd9_gieles_z["m_final"], 1),
        "ode_sabhahit_kink_Z08_m_t4": round(hd9_sabh["m_final"], 1),
    }

    # 3B. Critical wind-cap threshold grid across extended 25x13 = 325 cells [1e4, 1e7] x [1e-3, 1.0]
    sig_grid = np.logspace(4.0, 7.0, 25)
    z_grid = np.logspace(-3.0, 0.0, 13)
    cap_rows = []
    for sh in sig_grid:
        for zv in z_grid:
            mcl = 2.5e5 if sh >= 1e6 else 1.5e5
            tl = 4.0 if sh >= 1e6 else 3.5
            c7 = find_mdot_cap_crit(sh, zv, params, 7000.0, M_cl=mcl, t_life_myr=tl)
            c25 = find_mdot_cap_crit(sh, zv, params, 25000.0, M_cl=mcl, t_life_myr=tl)
            m_unc = integrate_vms_ode(zv, sh, M_cl=mcl, m0=130.0, t_life_myr=tl, params=params,
                                      wind_law="vink18", C_ej=0.3)["m_final"]
            m_cap15 = integrate_vms_ode(zv, sh, M_cl=mcl, m0=130.0, t_life_myr=tl, params=params,
                                        wind_law="vink18_capped", mdot_cap=1.5e-4, C_ej=0.3)["m_final"]
            m_g0 = integrate_vms_ode(zv, sh, M_cl=mcl, m0=130.0, t_life_myr=tl, params=params,
                                     wind_law="gieles18", gieles_z_exp=0.0, C_ej=0.3)["m_final"]
            m_gz = integrate_vms_ode(zv, sh, M_cl=mcl, m0=130.0, t_life_myr=tl, params=params,
                                     wind_law="gieles18", gieles_z_exp=0.8, C_ej=0.3)["m_final"]
            cap_rows.append({
                "Sigma_h": float(sh), "Z_rel": float(zv), "M_cl": mcl,
                "mdot_crit_7k": c7, "mdot_crit_25k": c25,
                "M_uncapped": round(m_unc, 1), "M_cap_1p5e4": round(m_cap15, 1),
                "M_gieles18_unscaled": round(m_g0, 1), "M_gieles18_Z08": round(m_gz, 1),
            })

    # 3C. Matched-metallicity Vergara+2025 (absolute Z=0.01 -> 0.50 Z_sun for Z_sun=0.02,
    #     or 0.714 Z_sun for Z_sun=0.014) re-evaluation relative to Rantala+2026 Sec. 4.2/App. C
    sh_v25_eq11 = 6.99e4 * (5.86e5 / 1e5) ** (1.0 / 3.0) * (6.99e7 / 1e5) ** (2.0 / 3.0)
    sh_v25_scaled = 3.15e6 * (5.86 / 2.5) ** (1.0 / 3.0) * (6.99 / 4.74) ** (2.0 / 3.0)

    recon_cases = [
        ("V1_Vergara_like_Z050_cap_sec_lateR_t467", 0.50, sh_v25_scaled, 5.86e5, 4.67, "vink18_capped", 1.5e-4, 0.3, "secondary_only", "vergara_late", False),
        ("V2_drop_lateR_to_bifrostZAMS",           0.50, sh_v25_scaled, 5.86e5, 4.67, "vink18_capped", 1.5e-4, 0.3, "secondary_only", "bifrost",      False),
        ("V3_drop_tlife_467_to_400",               0.50, sh_v25_scaled, 5.86e5, 4.00, "vink18_capped", 1.5e-4, 0.3, "secondary_only", "bifrost",      False),
        ("V4_drop_cluster_to_HD9_scale",           0.50, 3.15e6,        2.50e5, 4.00, "vink18_capped", 1.5e-4, 0.3, "secondary_only", "bifrost",      False),
        ("V5_add_primary_ejecta_C03_both",         0.50, 3.15e6,        2.50e5, 4.00, "vink18_capped", 1.5e-4, 0.3, "both",           "bifrost",      False),
        ("V5b_cap_allwind_MATCHED_Z050",           0.50, 3.15e6,        2.50e5, 4.00, "vink18_capped", 1.5e-4, 0.3, "both",           "bifrost",      True),
        ("V6_remove_wind_cap_MATCHED_Z050",        0.50, 3.15e6,        2.50e5, 4.00, "vink18",        np.inf, 0.3, "both",           "bifrost",      False),
        ("V6b_remove_wind_cap_GENEC_Z071",         0.714,3.15e6,        2.50e5, 4.00, "vink18",        np.inf, 0.3, "both",           "bifrost",      False),
        ("V7_BIFROST_HD9Z1_mismatched_Z001_cap",   0.01, 3.15e6,        2.50e5, 4.00, "vink18_capped", 1.5e-4, 0.3, "both",           "bifrost",      False),
        ("V8_BIFROST_HD9Z1_mismatched_Z001_uncap", 0.01, 3.15e6,        2.50e5, 4.00, "vink18",        np.inf, 0.3, "both",           "bifrost",      False),
        ("V9_Vergara_with_Gieles18_Z050",          0.50, sh_v25_scaled, 5.86e5, 4.67, "gieles18",      np.inf, 0.3, "secondary_only", "vergara_late", False),
        ("V10_Vergara_with_uncapped_Vink18_Z050",  0.50, sh_v25_scaled, 5.86e5, 4.67, "vink18",        np.inf, 0.3, "secondary_only", "vergara_late", False),
    ]
    recon_rows = []
    for lbl, zv, sh, mcl, tl, wl, cap, cej, ejm, rmode, cwr in recon_cases:
        r_ode = integrate_vms_ode(zv, sh, M_cl=mcl, m0=130.6, t_life_myr=tl, params=params,
                                  wind_law=wl, mdot_cap=cap, C_ej=cej, ej_mode=ejm,
                                  radius_mode=rmode, res_cap_frac=0.5, cap_wr=cwr)
        p_f = {**params, "use_foc_sat": False, "late_r_boost": True,
               "gamma_R": 0.25 if rmode == "vergara_late" else 0.0}
        r_rad = integrate_vms_ode(zv, sh, M_cl=mcl, m0=130.6, t_life_myr=tl, params=p_f,
                                  wind_law=wl, mdot_cap=cap, C_ej=cej, ej_mode=ejm,
                                  radius_mode=rmode, res_cap_frac=0.5, cap_wr=cwr)
        vink_50k = float(vink18_mdot(50000.0, zv))
        m_hit_cap = float(10.0 ** ((np.log10(1.5e-4) + 9.13 - 0.74 * np.log10(zv)) / 2.1))
        recon_rows.append({
            "case": lbl, "Z_rel": zv, "Sigma_h": round(sh, 0), "M_cl": mcl, "t_life": tl,
            "wind_law": wl, "mdot_cap": cap, "ej_mode": ejm, "radius_mode": rmode,
            "m_final_base": round(r_ode["m_final"], 1), "m_max_base": round(r_ode["m_max"], 1),
            "m_gain_base": round(r_ode["m_gain"], 1), "m_wind_base": round(r_ode["m_wind"], 1),
            "m_final_radBoost025": round(r_rad["m_final"], 1),
            "m_hit_1p5e4_cap": round(m_hit_cap, 1),
            "vink18_at_50kMsun": round(vink_50k, 4),
        })

    ts_fig2a = {
        "t": hd9_uncap["t"].tolist(),
        "uncap_m": hd9_uncap["m_hist"].tolist(),
        "cap_t": hd9_cap["t"].tolist(),
        "cap_m": hd9_cap["m_hist"].tolist(),
        "gieles_t": hd9_gieles["t"].tolist(),
        "gieles_m": hd9_gieles["m_hist"].tolist(),
        "gieles_z_t": hd9_gieles_z["t"].tolist(),
        "gieles_z_m": hd9_gieles_z["m_hist"].tolist(),
        "sabh_t": hd9_sabh["t"].tolist(),
        "sabh_m": hd9_sabh["m_hist"].tolist(),
    }

    return {
        "fig_c1_check": fig_c1_check,
        "windcap_grid": cap_rows,
        "reconciliation": recon_rows,
        "sh_v25_eq11": float(sh_v25_eq11),
        "sh_v25_scaled": float(sh_v25_scaled),
        "ts_fig2a": ts_fig2a,
    }


# ==============================================================================
# STAGE 4: Revised 325-cell collapse-fate phase maps + sensitivity
# ==============================================================================
def run_stage4_collapse_fates(params, parsec_params=None):
    # 4A. Extended 25x13 = 325-cell grid covering Sigma_h in [1e4, 1e7] (including BIFROST's
    #     low-density and high-Z non-detection regimes!) and Z in [1e-3, 1.0].
    sig_grid = np.logspace(4.0, 7.0, 25)
    z_grid = np.logspace(-3.0, 0.0, 13)
    fate_rows = []
    eq9_cm = {"TP": 0, "TN": 0, "FP": 0, "FN": 0}
    eq9_cm_ph = {"TP": 0, "TN": 0, "FP": 0, "FN": 0}
    eq9_cm_sabh = {"TP": 0, "TN": 0, "FP": 0, "FN": 0}
    eq9_fps, eq9_fns = [], []

    p_ph = parsec_params if parsec_params is not None else params
    law_specs = [
        ("vink18", "vink18", np.inf, 0.0, False, params),
        ("parsec_hybrid", "parsec_hybrid", np.inf, 0.0, False, p_ph),
        ("cap1p5e4", "vink18_capped", 1.5e-4, 0.0, False, params),
        ("cap1p5e4_allwind", "vink18_capped", 1.5e-4, 0.0, True, params),
        ("gieles18", "gieles18", np.inf, 0.0, False, params),
        ("gieles18_Z08", "gieles18", np.inf, 0.8, False, params),
        ("sabhahit_kink_Z08", "sabhahit_kink", np.inf, 0.8, False, params),
    ]

    for sh in sig_grid:
        for zv in z_grid:
            mcl = 2.5e5 if sh >= 1e6 else 1.5e5
            tl = 4.0 if sh >= 1e6 else 3.5
            eq9_m = float(bifrost_piecewise_Mbh(sh, zv)) if zv >= 0.0099 else np.nan
            row = {"Sigma_h": float(sh), "Z_rel": float(zv), "M_cl": mcl,
                   "M_bifrost_eq9": round(eq9_m, 1) if np.isfinite(eq9_m) else np.nan}
            for wlbl, wl, cap, gz, cwr, p_use in law_specs:
                r = integrate_vms_ode(zv, sh, M_cl=mcl, m0=130.0, t_life_myr=tl, params=p_use,
                                      wind_law=wl, mdot_cap=cap, gieles_z_exp=gz, C_ej=0.3,
                                      cap_wr=cwr)
                fate, mrem = classify_remnant_fate(r["m_final"], zv, m_he=r["m_he_final"],
                                                   nu_loss_frac=0.0, gr_mode="nagele23_metal")
                row[f"m_{wlbl}"] = round(r["m_final"], 1)
                row[f"mhe_{wlbl}"] = round(r["m_he_final"], 1)
                row[f"fate_{wlbl}"] = fate
                row[f"mrem_{wlbl}"] = round(mrem, 1)
                if wlbl == "vink18" and zv >= 0.0099:
                    e9_has = eq9_m > 0.0
                    pr_has = fate in ("DC_IMBH", "GR_instab_SMS")
                    if e9_has and pr_has:
                        eq9_cm["TP"] += 1
                    elif not e9_has and not pr_has:
                        eq9_cm["TN"] += 1
                    elif not e9_has and pr_has:
                        eq9_cm["FP"] += 1
                        eq9_fps.append({"Sigma_h": round(float(sh)), "Z_rel": round(float(zv), 4),
                                        "m_final": round(r["m_final"], 1), "m_he": round(r["m_he_final"], 1)})
                    else:
                        eq9_cm["FN"] += 1
                        eq9_fns.append({"Sigma_h": round(float(sh)), "Z_rel": round(float(zv), 4),
                                        "Eq9_Mbh": round(eq9_m, 1), "m_final": round(r["m_final"], 1), "fate": fate})
                if wlbl == "parsec_hybrid" and zv >= 0.0099:
                    e9_has = eq9_m > 0.0
                    pr_has = fate in ("DC_IMBH", "GR_instab_SMS")
                    if e9_has and pr_has:
                        eq9_cm_ph["TP"] += 1
                    elif not e9_has and not pr_has:
                        eq9_cm_ph["TN"] += 1
                    elif not e9_has and pr_has:
                        eq9_cm_ph["FP"] += 1
                    else:
                        eq9_cm_ph["FN"] += 1
                if wlbl == "sabhahit_kink_Z08" and zv >= 0.0099:
                    e9_has = eq9_m > 0.0
                    pr_has = fate in ("DC_IMBH", "GR_instab_SMS")
                    if e9_has and pr_has:
                        eq9_cm_sabh["TP"] += 1
                    elif not e9_has and not pr_has:
                        eq9_cm_sabh["TN"] += 1
                    elif not e9_has and pr_has:
                        eq9_cm_sabh["FP"] += 1
                    else:
                        eq9_cm_sabh["FN"] += 1
            fate_rows.append(row)

    # 4B. Sensitivity sweep over radius inflation f_R and collisional mass-loss constant C
    fR_vals = [1.0, 3.0, 10.0, 30.0, 100.0]
    C_vals = [0.0, 0.15, 0.30, 0.60, 0.90]
    sens_rows = []
    for cl_name, sh, zv, mcl, tl, wl, cap in [
        ("I3D3Z1_uncap", 6.34e4, 0.01, 1.5e5, 3.5, "vink18", np.inf),
        ("I3D3Z9_uncap", 6.34e4, 1.00, 1.5e5, 3.5, "vink18", np.inf),
        ("I3D5Z5_uncap", 2.943e5, 0.10, 1.5e5, 3.5, "vink18", np.inf),
        ("HD9Z1_uncap",  3.15e6, 0.01, 2.5e5, 4.0, "vink18", np.inf),
        ("HD9Z1_cap1p5", 3.15e6, 0.01, 2.5e5, 4.0, "vink18_capped", 1.5e-4),
    ]:
        for fR in fR_vals:
            for Cv in C_vals:
                p_sens = {**params, "gamma_R": 0.35, "late_r_boost": True}
                r_foc = integrate_vms_ode(zv, sh, M_cl=mcl, m0=130.0, t_life_myr=tl, params=p_sens,
                                          wind_law=wl, mdot_cap=cap, C_ej=Cv, f_R=fR, res_cap_frac=0.5)
                r_sup = integrate_vms_ode(zv, sh, M_cl=mcl, m0=130.0, t_life_myr=tl, params={**params, "gamma_R": 0.0},
                                          wind_law=wl, mdot_cap=cap, C_ej=Cv, f_R=fR, res_cap_frac=0.5)
                f_foc, _ = classify_remnant_fate(r_foc["m_final"], zv, m_he=r_foc["m_he_final"], gr_mode="nagele23_metal")
                f_sup, _ = classify_remnant_fate(r_sup["m_final"], zv, m_he=r_sup["m_he_final"], gr_mode="nagele23_metal")
                sens_rows.append({
                    "cluster": cl_name, "f_R": fR, "C_ej": Cv,
                    "m_foc_gR035": round(r_foc["m_final"], 1), "mhe_foc": round(r_foc["m_he_final"], 1), "fate_foc": f_foc,
                    "m_supply_gR0": round(r_sup["m_final"], 1), "mhe_sup": round(r_sup["m_he_final"], 1), "fate_sup": f_sup,
                })

    # 4C. Core-fraction f_He0, post-MS tau_He, and PISN/GR threshold sensitivity
    fhe_rows = []
    for cl_name, sh, zv, mcl, tl, wl, cap in [
        ("I3D2Z1_uncap", 2.94e4, 0.01, 1.5e5, 3.5, "vink18", np.inf),
        ("I3D3Z1_uncap", 6.34e4, 0.01, 1.5e5, 3.5, "vink18", np.inf),
        ("I3D3Z9_uncap", 6.34e4, 1.00, 1.5e5, 3.5, "vink18", np.inf),
        ("I3D4Z8_uncap", 1.366e5, 0.562, 1.5e5, 3.5, "vink18", np.inf),
        ("HD9Z1_cap1p5", 3.15e6, 0.01, 2.5e5, 4.0, "vink18_capped", 1.5e-4),
        ("HD9Z1_fR10_cap", 3.15e6, 0.01, 2.5e5, 4.0, "vink18_capped", 1.5e-4),
    ]:
        fR_loc = 10.0 if "fR10" in cl_name else 1.0
        p_loc = {**params, "gamma_R": 0.35 if fR_loc > 1 else params["gamma_R"], "late_r_boost": (fR_loc > 1)}
        for f_he0 in [0.40, 0.56, 0.70, 1.00]:
            for tau_h in [0.0, DEFAULT_TAU_HE_MYR]:
                r = integrate_vms_ode(zv, sh, M_cl=mcl, m0=130.0, t_life_myr=tl, params=p_loc,
                                      wind_law=wl, mdot_cap=cap, C_ej=0.3, f_R=fR_loc, res_cap_frac=0.5,
                                      f_he0=f_he0, tau_he_myr=tau_h)
                for pi_hi in [130.0, 135.0]:
                    for gr_m in ["nagele23_metal", "nagele22_pop3"]:
                        ft, mr0 = classify_remnant_fate(r["m_final"], zv, m_he=r["m_he_final"],
                                                        nu_loss_frac=0.0, pi_high_he=pi_hi, gr_mode=gr_m)
                        _, mr10 = classify_remnant_fate(r["m_final"], zv, m_he=r["m_he_final"],
                                                        nu_loss_frac=0.10, pi_high_he=pi_hi, gr_mode=gr_m)
                        fhe_rows.append({
                            "cluster": cl_name, "f_He0": f_he0, "tau_He_Myr": tau_h,
                            "m_final": round(r["m_final"], 1), "m_he_final": round(r["m_he_final"], 1),
                            "pi_high_he": pi_hi, "gr_mode": gr_m,
                            "fate": ft, "m_rem_nu0": round(mr0, 1), "m_rem_nu10": round(mr10, 1),
                        })

    return {
        "fate_grid": fate_rows,
        "eq9_225cell_confusion": eq9_cm,
        "eq9_225cell_parsec_hybrid_confusion": eq9_cm_ph,
        "eq9_225cell_sabhahit_confusion": eq9_cm_sabh,
        "eq9_225cell_fps": eq9_fps,
        "eq9_225cell_fns": eq9_fns,
        "radius_ejecta_sensitivity": sens_rows,
        "threshold_sensitivity": fhe_rows,
    }


def main():
    t0 = time.time()
    bd = load_bifrost()

    print("[Stage 1] Calibrating unified model (Spitzer gate + Costa+2021 WR post-MS) + 45-cell IM3 & 135-cell IM1-3 tests...", flush=True)
    s1 = run_stage1_calibration(bd)
    p = s1["selected_params"]
    cm45 = s1["im3_45cell_confusion"]["revised_unified"]
    cm45_leg = s1["im3_45cell_confusion"]["legacy_unrevised"]
    cm135 = s1["im13_135cell_confusion_vs_eq9"]
    print(f"  -> selected={s1['selected_model_name']}, A={p['A_seg']:.3e}, aS={p['alpha_Sigma']:.3f}, t_dec={p['t_dec']}", flush=True)
    print(f"  -> Fig 5 LOZO RMSE={s1['lozo_rmse_dex']:.4f} dex", flush=True)
    print(f"  -> 45-cell IM3: revised={cm45}, parsec_hybrid={s1['im3_45cell_confusion']['parsec_hybrid']} vs legacy={cm45_leg}", flush=True)
    print(f"  -> 135-cell IM1-3 vs Eq9: vink18={cm135}, parsec_hybrid={s1['im13_135cell_parsec_hybrid_vs_eq9']}, SS={s1['single_star_imbh_agreement']} (RMSE={s1['single_star_rmse_dex']})", flush=True)
    save_csv(os.path.join(HERE, "fig5_fit_table.csv"), s1["fig5_fit_rows"])
    save_csv(os.path.join(HERE, "lozo_table.csv"), s1["lozo_rows"])
    save_csv(os.path.join(HERE, "im3_45cell_validation.csv"), s1["im3_45cell_rows"])
    save_csv(os.path.join(HERE, "im13_135cell_validation.csv"), s1["im13_135cell_rows"])
    save_csv(os.path.join(HERE, "single_star_parsec_check.csv"), s1["single_star_parsec_rows"])

    print("[Stage 0] Running verification benchmarks & convergence (incl. 1e5 MC)...", flush=True)
    s0 = run_stage0_verification(p)
    print(f"  -> AppA err={s0['appendix_a']['rel_err_q_tiny']:.4e}, SS slope err={s0['steady_state_limit']['slope_abs_err_const']:.2e}", flush=True)
    save_csv(os.path.join(HERE, "ode_tol_convergence.csv"), s0["ode_tol_convergence"])
    save_csv(os.path.join(HERE, "mc_convergence.csv"), s0["mc_convergence"])

    print("[Stage 2] Decomposing BIFROST Fig. B1 f_wind^-0.12 anomaly (factorial + MC)...", flush=True)
    s2 = run_stage2_fwind_anomaly(bd, p)
    for row in s2["ablation_rows"]:
        print(f"  -> {row['step']:32s}: slope={row['slope']}, M(f=1)={row['M_f1']}", flush=True)
    save_csv(os.path.join(HERE, "fwind_ablation.csv"), s2["ablation_rows"])
    save_csv(os.path.join(HERE, "mc_fwind_cliff.csv"), s2["mc_cliff"]["rows"])

    print("[Stage 3] Mapping wind-cap thresholds & matched-Z Vergara+2025 re-evaluation...", flush=True)
    s3 = run_stage3_windcap_and_reconcile(bd, p)
    print(f"  -> Fig C1 check: {s3['fig_c1_check']}", flush=True)
    save_csv(os.path.join(HERE, "windcap_grid.csv"), s3["windcap_grid"])
    save_csv(os.path.join(HERE, "vergara_rantala_reconciliation.csv"), s3["reconciliation"])

    print("[Stage 4] Computing revised 325-cell collapse-fate phase maps & sensitivity...", flush=True)
    s4 = run_stage4_collapse_fates(p, parsec_params=s1["parsec_hybrid_params"])
    save_csv(os.path.join(HERE, "collapse_fate_grid.csv"), s4["fate_grid"])
    save_csv(os.path.join(HERE, "radius_ejecta_sensitivity.csv"), s4["radius_ejecta_sensitivity"])
    save_csv(os.path.join(HERE, "threshold_sensitivity.csv"), s4["threshold_sensitivity"])

    elapsed = round(time.time() - t0, 2)
    fate_laws = ["vink18", "parsec_hybrid", "cap1p5e4", "cap1p5e4_allwind", "gieles18", "gieles18_Z08", "sabhahit_kink_Z08"]
    stage4_counts = {}
    for w in fate_laws:
        u, c = np.unique([r[f"fate_{w}"] for r in s4["fate_grid"]], return_counts=True)
        stage4_counts[w] = {str(k): int(v) for k, v in zip(u, c)}
        print(f"  -> 325-cell {w:18s}: {stage4_counts[w]}", flush=True)
    print(f"  -> 225-cell Eq9 (Z>=0.01) confusion: vink18={s4['eq9_225cell_confusion']}, parsec_hybrid={s4['eq9_225cell_parsec_hybrid_confusion']}, sabhahit={s4['eq9_225cell_sabhahit_confusion']}", flush=True)

    results = {
        "runtime_sec": elapsed,
        "stage0_verification": s0,
        "stage1_calibration": s1,
        "stage2_fwind_anomaly": s2,
        "stage3_windcap_and_reconcile": s3,
        "stage4_summary_counts": stage4_counts,
        "stage4_eq9_225cell_confusion": s4["eq9_225cell_confusion"],
        "stage4_eq9_225cell_parsec_hybrid_confusion": s4["eq9_225cell_parsec_hybrid_confusion"],
        "stage4_eq9_225cell_sabhahit_confusion": s4["eq9_225cell_sabhahit_confusion"],
        "stage4_eq9_225cell_fps": s4["eq9_225cell_fps"],
        "stage4_eq9_225cell_fns": s4["eq9_225cell_fns"],
    }

    with open(os.path.join(HERE, "results.json"), "w") as f:
        json.dump(results, f, indent=2)
    print(f"DONE in {elapsed:.2f} s. Wrote results.json and CSV tables in {HERE}.", flush=True)


if __name__ == "__main__":
    main()

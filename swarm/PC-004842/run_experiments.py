#!/usr/bin/env python3
"""
Master experiment & reconciliation suite for PC-004842 (self-consistent core
toroidal rotation in the 15 MA ITER baseline plasma).

Produces: data/rotation_results.json
Runtime: ~1-2 min on 1 CPU core.
"""
from __future__ import annotations
import json, os, sys
from dataclasses import asdict
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from iter_rotation_solver import (
    ITERGeometryAndData, SolverParams, solve_coupled, verify_solver,
    eval_chi_and_D,
    solve_momentum_integrating_factor, residual_stress_profile, M_DT,
    DATA_DIR,
)


def calibrate_baseline(gd: ITERGeometryAndData, cal_gE: float):
    """Calibrate smooth critical-gradient transport parameters to 2511.03336 QLK baseline."""
    g = gd.eval_grid(128)
    mask = (g["rho"] >= 0.12) & (g["rho"] <= 0.88)

    def resid(x):
        c_i0, c_is, c_e0, c_es, d_fac, c_n = x
        p = SolverParams(
            chi_i0=c_i0, chi_is=c_is, chi_e0=c_e0, chi_es=c_es, D_fac=d_fac, C_n=c_n,
            kappa_ci=3.8, kappa_ce=4.5,
            prescribed_Omega="qlk", N_rho=128, tol=1e-8, max_iter=200, relax=0.30,
        )
        r = solve_coupled(gd, p, cal_gE=cal_gE)
        eTi = (r["Ti"][mask] - g["Ti_qlk"][mask]) / g["Ti_qlk"][mask]
        eTe = (r["Te"][mask] - g["Te_qlk"][mask]) / g["Te_qlk"][mask]
        ene = (r["ne"][mask] - g["ne_qlk"][mask]) / g["ne_qlk"][mask]
        return np.concatenate([eTi, eTe, ene])

    x0 = [0.25, 0.85, 0.15, 0.50, 0.28, 0.85]
    lb = [0.02, 0.05, 0.02, 0.05, 0.05, 0.0]
    ub = [3.0,  10.0, 3.0,  10.0, 2.0,  4.0]
    sol = least_squares(resid, x0, bounds=(lb, ub), xtol=1e-4, ftol=1e-4, max_nfev=80)
    c_i0, c_is, c_e0, c_es, d_fac, c_n = [float(v) for v in sol.x]
    base_p = SolverParams(
        chi_i0=c_i0, chi_is=c_is, chi_e0=c_e0, chi_es=c_es, D_fac=d_fac, C_n=c_n,
        kappa_ci=3.8, kappa_ce=4.5,
        prescribed_Omega="qlk", N_rho=256, tol=1e-10, max_iter=350, relax=0.25,
    )
    res_b = solve_coupled(gd, base_p, cal_gE=cal_gE)
    gb = gd.eval_grid(256)
    mb = (gb["rho"] >= 0.12) & (gb["rho"] <= 0.88)
    cal_info = {
        "chi_i0": c_i0, "chi_is": c_is, "chi_e0": c_e0, "chi_es": c_es,
        "D_fac": d_fac, "C_n": c_n,
        "rms_Ti_pct": float(100 * np.sqrt(np.mean(((res_b["Ti"][mb] - gb["Ti_qlk"][mb]) / gb["Ti_qlk"][mb])**2))),
        "rms_Te_pct": float(100 * np.sqrt(np.mean(((res_b["Te"][mb] - gb["Te_qlk"][mb]) / gb["Te_qlk"][mb])**2))),
        "rms_ne_pct": float(100 * np.sqrt(np.mean(((res_b["ne"][mb] - gb["ne_qlk"][mb]) / gb["ne_qlk"][mb])**2))),
        "P_alpha_MW": res_b["P_alpha_MW"], "P_fus_MW": res_b["P_fus_MW"],
        "P_aux_MW": res_b["P_aux_MW"], "P_rad_MW": res_b["P_rad_MW"],
        "P_sep_MW": res_b["P_sep_MW"], "Q_fus": res_b["Q_fus"],
        "W_th_MJ": res_b["W_th_MJ"], "tau_E_s": res_b["tau_E_s"],
        "Ti0": res_b["Ti0"], "Te0": res_b["Te0"], "ne0_e20": res_b["ne0_e20"],
        "converged": res_b["converged"], "final_resid": res_b["final_resid"],
        "energy_cons_rel": res_b["energy_cons_rel"],
    }
    return base_p, cal_info, res_b


def compact(res, include_profiles=False):
    keys = [
        "converged", "iters", "final_resid", "P_alpha_MW", "P_fus_MW", "P_aux_MW",
        "P_rad_MW", "P_sep_MW", "P_sep_flux_MW", "Q_fus", "Ti0", "Te0", "ne0_e20",
        "Omega0_krad", "Omega_rho05_krad", "vtor0_km_s", "Mach0", "gE_rho05",
        "dOm_drho_max_krad", "max_dOm_drho_pos_krad", "is_hollow", "energy_cons_rel", "particle_cons_rel",
        "W_th_MJ", "L_phi_Nms", "tau_E_s", "tau_phi_s",
        "torque_rho085_calc_Nm", "torque_rho085_enc_Nm", "torque_rho085_rel",
        "torque_edge_Nm", "torque_target_Nm", "torque_edge_rel", "torque_face_max_rel",
    ]
    out = {k: res[k] for k in keys}
    if include_profiles:
        # Subsample to 65 points for clean JSON size
        idx = np.linspace(0, len(res["rho"]) - 1, 65).astype(int)
        for pk in ["rho", "Ti", "Te", "ne", "Omega", "vtor_km_s", "chi_i", "chi_phi", "F_E", "gE_csa",
                   "Pi_diff", "Pi_conv", "Pi_res", "T_calc_Nm", "T_enc_Nm", "S_area"]:
            out[pk] = np.round(res[pk][idx], 5).tolist()
    return out


def make_p(base_p: SolverParams, **kw):
    d = asdict(base_p)
    d.update(kw)
    return SolverParams(**d)


def main():
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    gd = ITERGeometryAndData()
    ver = verify_solver()
    cal_gE = ver["cal_gE_to_2511"]
    print(f"Verification: FVM orders={np.round(ver['fvm_orders'],3)}, IF orders={np.round(ver['if_orders'],3)}, "
          f"gE(0.5) cal QLK={ver['gE_rho05_qlk_cal']:.4f} vs 0.014, CHR={ver['gE_rho05_chr_cal']:.4f} vs 0.058")

    base_p, cal_info, res_qlk = calibrate_baseline(gd, cal_gE)
    print(f"Calibrated baseline: RMS Ti={cal_info['rms_Ti_pct']:.2f}% Te={cal_info['rms_Te_pct']:.2f}% ne={cal_info['rms_ne_pct']:.2f}% | "
          f"P_alpha={cal_info['P_alpha_MW']:.1f} MW P_fus={cal_info['P_fus_MW']:.1f} MW P_sep={cal_info['P_sep_MW']:.1f} MW Q={cal_info['Q_fus']:.2f} "
          f"res={cal_info['final_resid']:.2e}")

    # 1. Fixed-profile ES shift (2511.03336 Sec. 8) vs Coupled flux-matched (Chrystal & 2512.23682)
    g = gd.eval_grid(256)
    fixed_profile = []
    for g_lin in [0.28, 0.17, 0.09, 0.045]:
        for aE in [0.5, 1.0, 1.5]:
            pq = make_p(base_p, prescribed_Omega="qlk", gamma_lin_csa=g_lin, alpha_E=aE)
            pc = make_p(base_p, prescribed_Omega="chrystal", gamma_lin_csa=g_lin, alpha_E=aE)
            ci_q, ce_q, _, _, Fq, gEq, *_ = eval_chi_and_D(g, res_qlk["Ti"], res_qlk["Te"], res_qlk["ne"], g["Om_qlk_ref"], pq, cal_gE)
            ci_c, ce_c, _, _, Fc, gEc, *_ = eval_chi_and_D(g, res_qlk["Ti"], res_qlk["Te"], res_qlk["ne"], g["Om_chr_ref"], pc, cal_gE)
            qi_q = float(np.interp(0.5, g["rho"], ci_q)); qi_c = float(np.interp(0.5, g["rho"], ci_c))
            qe_q = float(np.interp(0.5, g["rho"], ce_q)); qe_c = float(np.interp(0.5, g["rho"], ce_c))
            # Coupled Chrystal vs QLK at same (g_lin, aE)
            rq = solve_coupled(gd, pq, cal_gE)
            rc = solve_coupled(gd, pc, cal_gE)
            fixed_profile.append({
                "gamma_lin_csa": g_lin, "alpha_E": aE,
                "fixed_dQi_rho05_pct": float(100 * (qi_c / qi_q - 1.0)),
                "fixed_dQe_rho05_pct": float(100 * (qe_c / qe_q - 1.0)),
                "coupled_dPfus_pct": float(100 * (rc["P_fus_MW"] / rq["P_fus_MW"] - 1.0)),
                "coupled_dPsep_pct": float(100 * (rc["P_sep_MW"] / rq["P_sep_MW"] - 1.0)),
                "coupled_dTi0_pct": float(100 * (rc["Ti0"] / rq["Ti0"] - 1.0)),
                "coupled_dne0_pct": float(100 * (rc["ne0_e20"] / rq["ne0_e20"] - 1.0)),
                "coupled_Q_qlk": rq["Q_fus"], "coupled_Q_chr": rc["Q_fus"],
                "coupled_Pfus_qlk": rq["P_fus_MW"], "coupled_Pfus_chr": rc["P_fus_MW"],
                "coupled_Psep_qlk": rq["P_sep_MW"], "coupled_Psep_chr": rc["P_sep_MW"],
                "coupled_dQi_rho05_pct": float(100 * (np.interp(0.5, g["rho"], rc["chi_i"] * np.gradient(rc["Ti"], g["rho"]) * rc["ne"]) /
                                                      np.interp(0.5, g["rho"], rq["chi_i"] * np.gradient(rq["Ti"], g["rho"]) * rq["ne"]) - 1.0)),
            })

    # 2. 2512.23682 reconciliation: true rigid shift vs multiplicative scaling (0, 10, 20, 30 krad/s)
    pub_2512 = gd.pub["arXiv_2512_23682"]["vector_measured"]["P_sep_rho1_MW"]
    scan_2512 = {"rigid": [], "mult": [], "mult_aE1p5": [], "mult_g010": []}
    for amp in [0, 10, 20, 30]:
        rr = solve_coupled(gd, make_p(base_p, prescribed_Omega=f"rigid_{amp}", alpha_E=1.0, gamma_lin_csa=0.17), cal_gE)
        rm = solve_coupled(gd, make_p(base_p, prescribed_Omega=f"mult_{amp}", alpha_E=1.0, gamma_lin_csa=0.17), cal_gE)
        rm15 = solve_coupled(gd, make_p(base_p, prescribed_Omega=f"mult_{amp}", alpha_E=1.5, gamma_lin_csa=0.17), cal_gE)
        rmg = solve_coupled(gd, make_p(base_p, prescribed_Omega=f"mult_{amp}", alpha_E=1.0, gamma_lin_csa=0.10), cal_gE)
        scan_2512["rigid"].append({"amp_krad": amp, **compact(rr)})
        scan_2512["mult"].append({"amp_krad": amp, "paper_Psep_MW": pub_2512[f"{amp}_krad"], **compact(rm)})
        scan_2512["mult_aE1p5"].append({"amp_krad": amp, **compact(rm15)})
        scan_2512["mult_g010"].append({"amp_krad": amp, **compact(rmg)})

    # 3. Self-consistent 4-channel: Omega_ped scan for 5 residual-stress levels (tau_res in Nm)
    res_qlk_sc = solve_coupled(gd, make_p(base_p, prescribed_Omega="", Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, tau_res_Nm=0.0), cal_gE)
    r_zero = solve_coupled(gd, make_p(base_p, prescribed_Omega="zero"), cal_gE)
    ped_scan = {}
    for tau_r in [-15.0, -6.0, 0.0, 6.0, 15.0]:
        rows = []
        for op in [0.0, 1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0]:
            r = solve_coupled(gd, make_p(base_p, prescribed_Omega="", Omega_ped_krad=op, Pr=1.0, C_pinch=2.0, tau_res_Nm=tau_r), cal_gE)
            rows.append({
                "Omega_ped_krad": op, "tau_res_Nm": tau_r,
                "dPfus_vs_zero_pct": float(100 * (r["P_fus_MW"] / r_zero["P_fus_MW"] - 1.0)),
                "dPsep_vs_zero_pct": float(100 * (r["P_sep_MW"] / r_zero["P_sep_MW"] - 1.0)),
                **compact(r),
            })
        ped_scan[f"tau_res_{tau_r:+.0f}"] = rows

    # 4. Self-consistent 2D (Pr, C_pinch) scan at Omega_ped=2.0 krad/s (incl. hybrid 50% MTM Pr_eff=0.52!)
    pr_cp_scan = []
    for Pr in [0.30, 0.52, 0.75, 1.0, 1.5, 2.0]:
        for Cp in [0.0, 1.0, 2.0, 3.5, 5.0]:
            r = solve_coupled(gd, make_p(base_p, prescribed_Omega="", Omega_ped_krad=2.0, Pr=Pr, C_pinch=Cp, tau_res_Nm=0.0), cal_gE)
            pr_cp_scan.append({
                "Pr": Pr, "C_pinch": Cp,
                "dPfus_vs_zero_pct": float(100 * (r["P_fus_MW"] / r_zero["P_fus_MW"] - 1.0)),
                "dPsep_vs_zero_pct": float(100 * (r["P_sep_MW"] / r_zero["P_sep_MW"] - 1.0)),
                **compact(r),
            })

    # 5. Residual-stress hollowing scan (tau_res in [-70, +15] N m across Omega_ped & C_pinch)
    hollow_scan = []
    for op in [0.0, 2.0, 5.0]:
        for Cp in [0.5, 2.0, 4.0]:
            for tau_r in [-70.0, -55.0, -45.0, -35.0, -25.0, -15.0, -6.0, 0.0, 15.0]:
                r = solve_coupled(gd, make_p(base_p, prescribed_Omega="", Omega_ped_krad=op, Pr=1.0, C_pinch=Cp, tau_res_Nm=tau_r), cal_gE)
                hollow_scan.append({
                    "Omega_ped_krad": op, "C_pinch": Cp, "tau_res_Nm": tau_r,
                    "dPfus_vs_zero_pct": float(100 * (r["P_fus_MW"] / r_zero["P_fus_MW"] - 1.0)),
                    "Omega0_krad": r["Omega0_krad"], "Omega_rho05_krad": r["Omega_rho05_krad"],
                    "vtor0_km_s": r["vtor0_km_s"], "gE_rho05": r["gE_rho05"],
                    "max_dOm_drho_pos_krad": r["max_dOm_drho_pos_krad"],
                    "is_hollow": r["is_hollow"], "P_fus_MW": r["P_fus_MW"], "Q_fus": r["Q_fus"],
                    "converged": r["converged"], "final_resid": r["final_resid"],
                    "torque_rho085_rel": r["torque_rho085_rel"], "torque_edge_rel": r["torque_edge_rel"],
                })

    # 6. Representative saved profiles for figures
    rep_profiles = {
        "zero": compact(r_zero, include_profiles=True),
        "qlk_prescribed": compact(res_qlk, include_profiles=True),
        "chrystal_prescribed": compact(solve_coupled(gd, make_p(base_p, prescribed_Omega="chrystal"), cal_gE), include_profiles=True),
        "sc_nom_Pr1_Cp2": compact(res_qlk_sc, include_profiles=True),
        "sc_co_tau15_Cp3p5": compact(solve_coupled(gd, make_p(base_p, prescribed_Omega="", Omega_ped_krad=5.0, Pr=1.0, C_pinch=3.5, tau_res_Nm=15.0), cal_gE), include_profiles=True),
        "sc_ctr_hollow_tauM45": compact(solve_coupled(gd, make_p(base_p, prescribed_Omega="", Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, tau_res_Nm=-45.0), cal_gE), include_profiles=True),
        "sc_hybMTM_Pr0p52": compact(solve_coupled(gd, make_p(base_p, prescribed_Omega="", Omega_ped_krad=2.0, Pr=0.52, C_pinch=2.0, tau_res_Nm=0.0), cal_gE), include_profiles=True),
        "sc_hybMTM_Pr0p52_lowg": compact(solve_coupled(gd, make_p(base_p, prescribed_Omega="", Omega_ped_krad=2.0, Pr=0.52, C_pinch=2.0, tau_res_Nm=0.0, gamma_lin_csa=0.045), cal_gE), include_profiles=True),
    }

    # 7. Thresholds: find Omega_ped & |dOmega/drho| for +5% and +15% P_fus vs zero-rotation (at nominal Pr=1, Cp=2, tau_res=0)
    thresholds = {}
    for g_lin, lbl in [(0.28, "ES_0.28"), (0.17, "EM_0.17"), (0.045, "lowky_0.045")]:
        rz_l = solve_coupled(gd, make_p(base_p, prescribed_Omega="zero", gamma_lin_csa=g_lin), cal_gE)
        ops = np.linspace(0.0, 25.0, 26)
        dpf = []; doms = []; gEs = []
        for op in ops:
            r = solve_coupled(gd, make_p(base_p, prescribed_Omega="", Omega_ped_krad=float(op), Pr=1.0, C_pinch=2.0, tau_res_Nm=0.0, gamma_lin_csa=g_lin), cal_gE)
            dpf.append(float(100 * (r["P_fus_MW"] / rz_l["P_fus_MW"] - 1.0)))
            doms.append(r["dOm_drho_max_krad"]); gEs.append(r["gE_rho05"])
        dpf = np.array(dpf); doms = np.array(doms); gEs = np.array(gEs)
        def cross(thr):
            idx = np.where(dpf >= thr)[0]
            if len(idx) == 0: return None
            i = int(idx[0])
            if i == 0: return {"Omega_ped_krad": float(ops[0]), "dOm_drho_krad": float(doms[0]), "gE_rho05": float(gEs[0])}
            f = (thr - dpf[i - 1]) / max(dpf[i] - dpf[i - 1], 1e-12)
            return {
                "Omega_ped_krad": float(ops[i - 1] + f * (ops[i] - ops[i - 1])),
                "dOm_drho_krad": float(doms[i - 1] + f * (doms[i] - doms[i - 1])),
                "gE_rho05": float(gEs[i - 1] + f * (gEs[i] - gEs[i - 1])),
            }
        thresholds[lbl] = {"max_dPfus_pct_at_25": float(dpf[-1]), "cross_5pct": cross(5.0), "cross_15pct": cross(15.0)}

    # 8. Sensitivity sweep (T_nbi, alpha_E, quench_power, use_flat_q, res_shape, cal_gE=1.0 vs 2.15)
    sens = []
    for lbl, kw, cg in [
        ("nom (Pr=1,Cp=2,Op=2,T=33)", dict(Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, T_nbi_Nm=33.0), cal_gE),
        ("T_nbi=20 Nm", dict(Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, T_nbi_Nm=20.0), cal_gE),
        ("T_nbi=40 Nm", dict(Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, T_nbi_Nm=40.0), cal_gE),
        ("alpha_E=0.5", dict(Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, alpha_E=0.5), cal_gE),
        ("alpha_E=1.5", dict(Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, alpha_E=1.5), cal_gE),
        ("quench_power=2 (Waltz^2)", dict(Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, quench_power=2.0), cal_gE),
        ("flat_q", dict(Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, use_flat_q=True), cal_gE),
        ("cylindrical gE (cal=1.0)", dict(Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0), 1.0),
        ("outer_core tau_res=+15", dict(Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, tau_res_Nm=15.0, res_shape="outer_core"), cal_gE),
        ("uniform tau_res=+15", dict(Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, tau_res_Nm=15.0, res_shape="uniform"), cal_gE),
        ("low_ky g=0.045, Pr=1", dict(Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, gamma_lin_csa=0.045), cal_gE),
        ("MTM Pr=0.04, g=0.045", dict(Omega_ped_krad=2.0, Pr=0.04, C_pinch=2.0, gamma_lin_csa=0.045), cal_gE),
        ("MTM Pr=0.04, g=0.17", dict(Omega_ped_krad=2.0, Pr=0.04, C_pinch=2.0, gamma_lin_csa=0.17), cal_gE),
    ]:
        r = solve_coupled(gd, make_p(base_p, prescribed_Omega="", **kw), cg)
        sens.append({"label": lbl, "dPfus_vs_zero_pct": float(100 * (r["P_fus_MW"] / r_zero["P_fus_MW"] - 1.0)), **compact(r)})

    # 9. Convergence & smoothing invariance suite (headline N=256 + 1 refinement N=512!)
    conv_grid = []
    for N in [64, 128, 256, 512]:
        r = solve_coupled(gd, make_p(base_p, prescribed_Omega="", Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, tau_res_Nm=10.0, N_rho=N, tol=1e-10, max_iter=400), cal_gE)
        conv_grid.append({"N_rho": N, **compact(r)})
    conv_tol = []
    for tol in [1e-6, 1e-8, 1e-10, 1e-12]:
        r = solve_coupled(gd, make_p(base_p, prescribed_Omega="", Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, tau_res_Nm=10.0, N_rho=256, tol=tol, max_iter=600), cal_gE)
        conv_tol.append({"tol": tol, **compact(r)})
    conv_smooth = []
    for wq, ws in [(0.05, 0.3), (0.10, 0.45), (0.15, 0.6), (0.25, 1.0)]:
        rlx = 0.10 if ws <= 0.35 else 0.25
        mit = 500 if ws <= 0.35 else 350
        r = solve_coupled(gd, make_p(base_p, prescribed_Omega="", Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, tau_res_Nm=10.0, N_rho=256, w_quench=wq, w_stiff=ws, relax=rlx, max_iter=mit), cal_gE)
        conv_smooth.append({"w_quench": wq, "w_stiff": ws, "relax": rlx, **compact(r)})

    # 10. Coupled cross-verification & robustness checks (IF vs FVM coupled, cold vs hot uniqueness,
    #     smooth PCHIP V', exact 2D Miller metrics, full D-T+He+Ne inertia)
    coupled_cross_checks = []
    for lbl, kw in [
        ("nom (Pr=1, Cp=2, Op=2, tr=0)", dict(Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, tau_res_Nm=0.0)),
        ("high_pinch (Pr=0.75, Cp=5)", dict(Omega_ped_krad=2.0, Pr=0.75, C_pinch=5.0, tau_res_Nm=0.0)),
        ("low_rot (Pr=2.0, Cp=0)", dict(Omega_ped_krad=2.0, Pr=2.0, C_pinch=0.0, tau_res_Nm=0.0)),
        ("hollow (Op=2, Cp=2, tr=-45)", dict(Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, tau_res_Nm=-45.0)),
        ("low_ky (g=0.045, Pr=1)", dict(Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, tau_res_Nm=0.0, gamma_lin_csa=0.045)),
        ("extreme_pinch (Pr=0.30, Cp=5)", dict(Omega_ped_krad=2.0, Pr=0.30, C_pinch=5.0, tau_res_Nm=0.0)),
    ]:
        p_cc = make_p(base_p, prescribed_Omega="", max_iter=400, **kw)
        r_if = solve_coupled(gd, p_cc, cal_gE, mom_solver="if", init_mode="default")
        r_fvm = solve_coupled(gd, p_cc, cal_gE, mom_solver="fvm", init_mode="default")
        r_cold = solve_coupled(gd, p_cc, cal_gE, mom_solver="if", init_mode="cold")
        r_hot = solve_coupled(gd, p_cc, cal_gE, mom_solver="if", init_mode="hot")
        coupled_cross_checks.append({
            "label": lbl,
            "if_Omega0_krad": r_if["Omega0_krad"],
            "fvm_Omega0_krad": r_fvm["Omega0_krad"],
            "if_Pfus_MW": r_if["P_fus_MW"],
            "fvm_Pfus_MW": r_fvm["P_fus_MW"],
            "if_is_hollow": r_if["is_hollow"],
            "fvm_is_hollow": r_fvm["is_hollow"],
            "if_vs_fvm_Omega_L2_rel": float(np.linalg.norm(r_if["Omega"] - r_fvm["Omega"]) / max(np.linalg.norm(r_if["Omega"]), 1e-12)),
            "if_vs_fvm_Pfus_rel": float(abs(r_if["P_fus_MW"] - r_fvm["P_fus_MW"]) / max(r_if["P_fus_MW"], 1e-9)),
            "cold_vs_hot_Omega_L2_rel": float(np.linalg.norm(r_cold["Omega"] - r_hot["Omega"]) / max(np.linalg.norm(r_cold["Omega"]), 1e-12)),
            "cold_vs_hot_Pfus_rel": float(abs(r_cold["P_fus_MW"] - r_hot["P_fus_MW"]) / max(r_cold["P_fus_MW"], 1e-9)),
            "cold_converged": r_cold["converged"],
            "hot_converged": r_hot["converged"],
            "fvm_converged": r_fvm["converged"],
        })

    # Geometry & inertia systematic robustness checks around nominal (Pr=1, Cp=2, Op=2, T=33 Nm)
    p_nom_sc = make_p(base_p, prescribed_Omega="", Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, tau_res_Nm=0.0)
    p_zero_sc = make_p(base_p, prescribed_Omega="zero")
    # (a) Smooth PCHIP V(rho) -> smooth V'(rho)
    g_pchip = gd.eval_grid(256)
    vp_pc = np.maximum(PchipInterpolator(gd.r_geom, gd.V_raw).derivative()(g_pchip["rho"]), 1.0)
    g_pchip["Vp"] = vp_pc
    g_pchip["S_area"] = vp_pc * g_pchip["grad1"]
    nbi_sh = g_pchip["Se_nbi"] + g_pchip["Si_nbi"]
    g_pchip["tau_unit"] = nbi_sh / max(float(np.sum(nbi_sh * vp_pc) * g_pchip["dr"]), 1e-30)
    r_pc_z = solve_coupled(gd, p_zero_sc, cal_gE, grid_override=g_pchip)
    r_pc_n = solve_coupled(gd, p_nom_sc, cal_gE, grid_override=g_pchip)

    # (b) Full D-T + 2% He + Ne mass-density inertia sum_s m_s n_s
    g_inert = gd.eval_grid(256)
    mass_ratio = (g_inert["f_DT"] * 2.5 + g_inert["f_He"] * 4.0 + g_inert["f_imp"] * 20.18) / (g_inert["f_DT"] * 2.5)
    g_inert["R2_avg"] = g_inert["R2_avg"] * mass_ratio
    r_in_n = solve_coupled(gd, p_nom_sc, cal_gE, grid_override=g_inert)

    # (c) Exact 2D Miller poloidal flux-surface averages (with Shafranov shift R0', kappa', delta')
    g_mil = gd.eval_grid(256)
    R0_sp = PchipInterpolator(gd.r_geom, gd.npz["geom_R0"])
    a_sp = PchipInterpolator(gd.r_geom, gd.npz["geom_a"])
    k_sp = PchipInterpolator(gd.r_geom, gd.npz["geom_kap"])
    d_sp = PchipInterpolator(gd.r_geom, gd.npz["geom_del"])
    dR0_sp, da_sp, dk_sp, dd_sp = R0_sp.derivative(), a_sp.derivative(), k_sp.derivative(), d_sp.derivative()
    th = np.linspace(0.0, 2.0 * np.pi, 256, endpoint=False)
    dth = 2.0 * np.pi / len(th)
    Vp_m, g1_m, g2_m, R2_m, R2g2_m, R2g1_m = [np.zeros(256) for _ in range(6)]
    for i, rr in enumerate(g_mil["rho"]):
        R0i, ai, ki, di = float(R0_sp(rr)), float(a_sp(rr)), float(k_sp(rr)), float(d_sp(rr))
        dR0i, dai, dki, ddi = float(dR0_sp(rr)), float(da_sp(rr)), float(dk_sp(rr)), float(dd_sp(rr))
        s_del = np.arcsin(np.clip(di, -0.99, 0.99))
        ds_del = ddi / np.sqrt(max(1.0 - di**2, 1e-6))
        ang = th + s_del * np.sin(th)
        R = R0i + ai * np.cos(ang)
        dR_dr = dR0i + dai * np.cos(ang) - ai * np.sin(ang) * ds_del * np.sin(th)
        dZ_dr = (dki * ai + ki * dai) * np.sin(th)
        dR_dt = -ai * np.sin(ang) * (1.0 + s_del * np.cos(th))
        dZ_dt = ki * ai * np.cos(th)
        J_pol = np.abs(dR_dr * dZ_dt - dZ_dr * dR_dt)
        J = R * J_pol
        grho = np.sqrt(dR_dt**2 + dZ_dt**2) / np.maximum(J_pol, 1e-30)
        Vp_m[i] = 2.0 * np.pi * np.sum(J) * dth
        w = J * dth / np.sum(J * dth)
        g1_m[i] = np.sum(w * grho)
        g2_m[i] = np.sum(w * grho**2)
        R2_m[i] = np.sum(w * R**2)
        R2g2_m[i] = np.sum(w * (R**2) * (grho**2))
        R2g1_m[i] = np.sum(w * (R**2) * grho)
    g_mil["Vp"] = Vp_m; g_mil["grad1"] = g1_m; g_mil["grad2"] = g2_m; g_mil["R2_avg"] = R2_m
    g_mil["R2_grad2"] = R2g2_m; g_mil["R2_grad1"] = R2g1_m; g_mil["S_area"] = Vp_m * g1_m
    g_mil["tau_unit"] = (g_mil["Se_nbi"] + g_mil["Si_nbi"]) / max(float(np.sum((g_mil["Se_nbi"] + g_mil["Si_nbi"]) * Vp_m) * g_mil["dr"]), 1e-30)
    r_mil_z = solve_coupled(gd, p_zero_sc, cal_gE, grid_override=g_mil)
    r_mil_n = solve_coupled(gd, p_nom_sc, cal_gE, grid_override=g_mil)

    # (d) Wavenumber-resolved (multi-ky) mixing-length quench check using real 2511.03336 spectra
    lin05 = gd.pub["arXiv_2511_03336"]["linear_rho05"]
    spec_checks = []
    for spec_lbl, ky_s, gam_s in [
        ("2511_ES_full", lin05["ky_es"], lin05["gamma_es"]),
        ("2511_EM_full", lin05["ky_em"], lin05["gamma_em"]),
    ]:
        ka, ga = np.array(ky_s, dtype=float), np.array(gam_s, dtype=float)
        for ky0 in [0.10, 0.20, 0.30]:
            W_k = np.gradient(ka) / (ka**2 + ky0**2)
            g_avg = float(np.sum(W_k * ga) / np.sum(W_k))
            ky_pk = float(ka[int(np.argmax(ga / (ka**2 + ky0**2)))])
            sq = {"ky": ky_s, "gamma": gam_s, "ky0": ky0}
            for aE in [0.5, 1.0]:
                rq_s = solve_coupled(gd, make_p(base_p, prescribed_Omega="qlk", alpha_E=aE), cal_gE, spec_quench=sq)
                rc_s = solve_coupled(gd, make_p(base_p, prescribed_Omega="chrystal", alpha_E=aE), cal_gE, spec_quench=sq)
                rn_s = solve_coupled(gd, make_p(base_p, prescribed_Omega="", Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, tau_res_Nm=0.0, alpha_E=aE), cal_gE, spec_quench=sq)
                spec_checks.append({
                    "spectrum": spec_lbl, "ky0": ky0, "ky_peak_transport": ky_pk,
                    "weighted_mean_gamma_csa": g_avg, "alpha_E": aE,
                    "qlk_to_chr_dPfus_pct": float(100 * (rc_s["P_fus_MW"] / rq_s["P_fus_MW"] - 1.0)),
                    "sc_nom_Omega0_krad": rn_s["Omega0_krad"],
                    "sc_nom_gE_rho05": rn_s["gE_rho05"],
                    "sc_nom_Pfus_MW": rn_s["P_fus_MW"],
                    "sc_nom_dPfus_vs_zero_pct": float(100 * (rn_s["P_fus_MW"] / r_zero["P_fus_MW"] - 1.0)),
                    "converged": bool(rq_s["converged"] and rc_s["converged"] and rn_s["converged"]),
                })

    # (e) Exact 3-component linear decomposition of nominal core rotation (fixed nominal chi_phi, n_i)
    ni_nom = g["f_DT"] * res_qlk_sc["ne"]
    chi_phi_nom = res_qlk_sc["chi_phi"]
    Vc_nom = -2.0 * chi_phi_nom / g["R0"]
    tau_nbi_nom = 33.0 * g["tau_unit"]
    z_arr = np.zeros(len(g["rho"]))
    Om_ped_part = solve_momentum_integrating_factor(g["rho"], g["Vp"], M_DT, ni_nom, g["R2_avg"], g["grad2"], g["grad1"], chi_phi_nom, Vc_nom, z_arr, z_arr, 2.0e3)
    Om_nbi_part = solve_momentum_integrating_factor(g["rho"], g["Vp"], M_DT, ni_nom, g["R2_avg"], g["grad2"], g["grad1"], chi_phi_nom, Vc_nom, z_arr, tau_nbi_nom, 0.0)
    Pi_res_15 = residual_stress_profile(g, 15.0, "mid_core")
    Om_res15_part = solve_momentum_integrating_factor(g["rho"], g["Vp"], M_DT, ni_nom, g["R2_avg"], g["grad2"], g["grad1"], chi_phi_nom, Vc_nom, Pi_res_15, z_arr, 0.0)
    nom_decomp = {
        "Omega0_total_krad": res_qlk_sc["Omega0_krad"],
        "Omega0_pinched_pedestal_krad": float(Om_ped_part[0] / 1e3),
        "pedestal_share_pct": float(100.0 * Om_ped_part[0] / res_qlk_sc["Omega"][0]),
        "pedestal_pinch_amplification": float(Om_ped_part[0] / 2.0e3),
        "Omega0_nbi_33Nm_krad": float(Om_nbi_part[0] / 1e3),
        "nbi_share_pct": float(100.0 * Om_nbi_part[0] / res_qlk_sc["Omega"][0]),
        "Omega0_add_res_p15Nm_krad": float(Om_res15_part[0] / 1e3),
    }

    # (f) Radially varying gamma_lin(rho) check interpolating rho=0.3 (lin03_nom_g) -> rho=0.5 (EM)
    l03 = gd.npz["lin03_nom_g"]
    g03_pk = float(l03[:, 1].max())
    W03 = np.gradient(l03[:, 0]) / (l03[:, 0] ** 2 + 0.20 ** 2)
    g03_ml = float(np.sum(W03 * l03[:, 1]) / np.sum(W03))
    W05_em = np.gradient(np.array(lin05["ky_em"])) / (np.array(lin05["ky_em"]) ** 2 + 0.20 ** 2)
    g05_em_ml = float(np.sum(W05_em * np.array(lin05["gamma_em"])) / np.sum(W05_em))
    radial_glin_checks = []
    for r_lbl, gc, gm in [
        ("radial_EM_peak_0.071_to_0.170", g03_pk, 0.170),
        ("radial_EM_mixlen_0.045_to_0.093", g03_ml, g05_em_ml),
    ]:
        g_prof = np.interp(g["rho"], [0.0, 0.30, 0.50, 0.90], [gc, gc, gm, gm])
        rq_r = solve_coupled(gd, make_p(base_p, prescribed_Omega="qlk", alpha_E=1.0), cal_gE, gamma_lin_profile=g_prof)
        rc_r = solve_coupled(gd, make_p(base_p, prescribed_Omega="chrystal", alpha_E=1.0), cal_gE, gamma_lin_profile=g_prof)
        rn_r = solve_coupled(gd, p_nom_sc, cal_gE, gamma_lin_profile=g_prof)
        radial_glin_checks.append({
            "label": r_lbl, "gamma_rho03": gc, "gamma_rho05": gm,
            "qlk_to_chr_dPfus_pct": float(100 * (rc_r["P_fus_MW"] / rq_r["P_fus_MW"] - 1.0)),
            "sc_nom_Omega0_krad": rn_r["Omega0_krad"],
            "sc_nom_gE_rho05": rn_r["gE_rho05"],
            "sc_nom_Pfus_MW": rn_r["P_fus_MW"],
            "sc_nom_dPfus_vs_zero_pct": float(100 * (rn_r["P_fus_MW"] / r_zero["P_fus_MW"] - 1.0)),
            "converged": bool(rq_r["converged"] and rc_r["converged"] and rn_r["converged"]),
        })

    # (g) Exact continuous hollow-profile threshold tau_res^crit(Omega_ped, C_p) via bisection (+-0.05 N m)
    hollow_crit = []
    for op in [0.0, 2.0, 5.0]:
        for Cp in [0.5, 2.0, 4.0]:
            lo, hi = -100.0, 0.0
            for _ in range(11):
                mid = 0.5 * (lo + hi)
                r_b = solve_coupled(gd, make_p(base_p, prescribed_Omega="", Omega_ped_krad=op, Pr=1.0, C_pinch=Cp, tau_res_Nm=mid, tol=1e-8), cal_gE)
                if r_b["is_hollow"]:
                    lo = mid
                else:
                    hi = mid
            tc = 0.5 * (lo + hi)
            hollow_crit.append({
                "Omega_ped_krad": op, "C_pinch": Cp,
                "tau_res_crit_Nm": float(tc),
                "abs_tau_over_Tnbi": float(abs(tc) / 33.0),
            })

    # (h) Inverse torque budget of 2511.03336 QLK & Chrystal/Luda profiles at rho=0.50
    res_chr_pres = solve_coupled(gd, make_p(base_p, prescribed_Omega="chrystal"), cal_gE)
    T_enc_arr = np.cumsum(33.0 * g["tau_unit"] * g["Vp"]) * g["dr"] - 0.5 * 33.0 * g["tau_unit"] * g["Vp"] * g["dr"]
    T_enc_05 = float(np.interp(0.50, g["rho"], T_enc_arr))
    inv_torque_budget = {"T_nbi_enc_rho050_Nm": T_enc_05, "profiles": {}}
    for p_name, r_ref in [("qlk", res_qlk), ("chrystal", res_chr_pres)]:
        ni_ref = g["f_DT"] * r_ref["ne"]
        ci_ref = r_ref["chi_i"]
        Om_ref = r_ref["Omega"]
        dOm_ref = np.gradient(Om_ref, g["rho"])
        rows_itb = []
        for Pr_v in [0.75, 1.0, 1.5]:
            for Cp_v in [0.0, 2.0, 4.0]:
                cp_v = Pr_v * ci_ref
                vc_v = -Cp_v * cp_v / g["R0"]
                td = g["Vp"] * (-M_DT * ni_ref * g["R2_avg"] * cp_v * g["grad2"] * dOm_ref)
                tc = g["Vp"] * (M_DT * ni_ref * g["R2_avg"] * vc_v * g["grad1"] * Om_ref)
                td5 = float(np.interp(0.50, g["rho"], td))
                tc5 = float(np.interp(0.50, g["rho"], tc))
                tn5 = td5 + tc5
                rows_itb.append({
                    "Pr": Pr_v, "C_pinch": Cp_v,
                    "T_diff_Nm": td5, "T_conv_Nm": tc5, "T_net_Nm": tn5,
                    "implied_T_res_enc_Nm": tn5 - T_enc_05,
                })
        inv_torque_budget["profiles"][p_name] = rows_itb

    # (i) Free-(kappa_ci, kappa_ce) tighter on-axis calibration sensitivity check
    g128_fk = gd.eval_grid(128)
    m128_fk = (g128_fk["rho"] >= 0.05) & (g128_fk["rho"] <= 0.88)
    def resid_fk(x):
        c_i0, c_is, k_ci, c_e0, c_es, k_ce, d_fac, c_n = x
        p_t = SolverParams(
            chi_i0=c_i0, chi_is=c_is, kappa_ci=k_ci, chi_e0=c_e0, chi_es=c_es, kappa_ce=k_ce,
            D_fac=d_fac, C_n=c_n, prescribed_Omega="qlk", N_rho=128, tol=1e-8, max_iter=300, relax=0.15,
        )
        r_t = solve_coupled(gd, p_t, cal_gE=cal_gE)
        return np.concatenate([
            (r_t["Ti"][m128_fk] - g128_fk["Ti_qlk"][m128_fk]) / g128_fk["Ti_qlk"][m128_fk],
            (r_t["Te"][m128_fk] - g128_fk["Te_qlk"][m128_fk]) / g128_fk["Te_qlk"][m128_fk],
            (r_t["ne"][m128_fk] - g128_fk["ne_qlk"][m128_fk]) / g128_fk["ne_qlk"][m128_fk],
        ])
    sol_fk = least_squares(
        resid_fk, [0.02, 0.33, 5.0, 0.02, 0.23, 6.0, 0.90, 0.75],
        bounds=([0.001, 0.05, 1.5, 0.001, 0.05, 1.5, 0.05, 0.0], [1.0, 5.0, 9.0, 1.0, 5.0, 9.0, 2.0, 4.0]),
        xtol=1e-4, ftol=1e-4, max_nfev=90,
    )
    fk_vals = [float(v) for v in sol_fk.x]
    p_fk_base = SolverParams(
        chi_i0=fk_vals[0], chi_is=fk_vals[1], kappa_ci=fk_vals[2],
        chi_e0=fk_vals[3], chi_es=fk_vals[4], kappa_ce=fk_vals[5],
        D_fac=fk_vals[6], C_n=fk_vals[7], prescribed_Omega="qlk",
        N_rho=256, tol=1e-10, max_iter=600, relax=0.12,
    )
    rfk_qlk = solve_coupled(gd, p_fk_base, cal_gE)
    rfk_zero = solve_coupled(gd, make_p(p_fk_base, prescribed_Omega="zero"), cal_gE)
    rfk_nom = solve_coupled(gd, make_p(p_fk_base, prescribed_Omega="", Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, tau_res_Nm=0.0), cal_gE)
    fk_chr = {}
    fk_all_conv = bool(rfk_qlk["converged"] and rfk_zero["converged"] and rfk_nom["converged"])
    for gl_fk in [0.28, 0.17, 0.045]:
        rq_fk = solve_coupled(gd, make_p(p_fk_base, prescribed_Omega="qlk", gamma_lin_csa=gl_fk, alpha_E=1.0), cal_gE)
        rc_fk = solve_coupled(gd, make_p(p_fk_base, prescribed_Omega="chrystal", gamma_lin_csa=gl_fk, alpha_E=1.0), cal_gE)
        fk_chr[f"g_{gl_fk}"] = float(100 * (rc_fk["P_fus_MW"] / rq_fk["P_fus_MW"] - 1.0))
        fk_all_conv = fk_all_conv and bool(rq_fk["converged"] and rc_fk["converged"])
    m_fk256 = (g["rho"] >= 0.12) & (g["rho"] <= 0.88)
    free_kappa_check = {
        "kappa_ci": fk_vals[2], "kappa_ce": fk_vals[5],
        "Ti0": rfk_qlk["Ti0"], "Te0": rfk_qlk["Te0"],
        "rms_Ti_pct": float(100 * np.sqrt(np.mean(((rfk_qlk["Ti"][m_fk256] - g["Ti_qlk"][m_fk256]) / g["Ti_qlk"][m_fk256]) ** 2))),
        "rms_Te_pct": float(100 * np.sqrt(np.mean(((rfk_qlk["Te"][m_fk256] - g["Te_qlk"][m_fk256]) / g["Te_qlk"][m_fk256]) ** 2))),
        "P_fus_qlk_MW": rfk_qlk["P_fus_MW"], "P_fus_zero_MW": rfk_zero["P_fus_MW"],
        "sc_nom_Omega0_krad": rfk_nom["Omega0_krad"], "sc_nom_gE_rho05": rfk_nom["gE_rho05"],
        "sc_nom_Pfus_MW": rfk_nom["P_fus_MW"],
        "sc_nom_dPfus_vs_zero_pct": float(100 * (rfk_nom["P_fus_MW"] / rfk_zero["P_fus_MW"] - 1.0)),
        "qlk_to_chr_dPfus_pct_alphaE1": fk_chr,
        "converged": fk_all_conv,
    }

    robustness_checks = {
        "coupled_if_vs_fvm_and_uniqueness": coupled_cross_checks,
        "pchip_smooth_Vp": {
            "Omega0_krad": r_pc_n["Omega0_krad"], "gE_rho05": r_pc_n["gE_rho05"],
            "P_fus_MW": r_pc_n["P_fus_MW"], "P_fus_zero_MW": r_pc_z["P_fus_MW"],
            "dPfus_vs_zero_pct": float(100 * (r_pc_n["P_fus_MW"] / r_pc_z["P_fus_MW"] - 1.0)),
            "torque_rho085_rel": r_pc_n["torque_rho085_rel"], "torque_face_max_rel": r_pc_n["torque_face_max_rel"],
        },
        "full_DT_He_Ne_inertia": {
            "mean_mass_ratio": float(np.mean(mass_ratio)),
            "Omega0_krad": r_in_n["Omega0_krad"], "gE_rho05": r_in_n["gE_rho05"],
            "P_fus_MW": r_in_n["P_fus_MW"],
            "dPfus_vs_zero_pct": float(100 * (r_in_n["P_fus_MW"] / r_zero["P_fus_MW"] - 1.0)),
            "torque_rho085_rel": r_in_n["torque_rho085_rel"],
        },
        "miller_2d_flux_surface_averages": {
            "Omega0_krad": r_mil_n["Omega0_krad"], "gE_rho05": r_mil_n["gE_rho05"],
            "P_fus_MW": r_mil_n["P_fus_MW"], "P_fus_zero_MW": r_mil_z["P_fus_MW"],
            "dPfus_vs_zero_pct": float(100 * (r_mil_n["P_fus_MW"] / r_mil_z["P_fus_MW"] - 1.0)),
            "torque_rho085_rel": r_mil_n["torque_rho085_rel"],
        },
        "multi_ky_spectrum_quench": spec_checks,
        "radial_gamma_lin_profile": radial_glin_checks,
        "hollow_critical_torque_Nm": hollow_crit,
        "nominal_rotation_decomposition": nom_decomp,
        "inverse_torque_budget_rho05": inv_torque_budget,
        "free_kappa_calibration_check": free_kappa_check,
    }

    # Quick printout of headline reconciliation numbers
    print("\n=== RECONCILIATION (Chrystal vs QLK across gamma_lin at fixed alpha_E) ===")
    for aE in [0.5, 1.0, 1.5]:
        rows_a = [x for x in fixed_profile if abs(x["alpha_E"] - aE) < 1e-6]
        s_str = " | ".join(f"g={x['gamma_lin_csa']:.3g}: dQi={x['fixed_dQi_rho05_pct']:+.1f}%, dPfus={x['coupled_dPfus_pct']:+.1f}%" for x in rows_a)
        print(f"  alpha_E={aE:.1f}: {s_str}")
    print("\n=== 2512.23682 RIGID vs MULT (P_sep MW) ===")
    for rr, rm in zip(scan_2512["rigid"], scan_2512["mult"]):
        print(f"  {rm['amp_krad']:2d} krad/s: rigid={rr['P_sep_MW']:.1f} MW | mult={rm['P_sep_MW']:.1f} MW | 2512_vec={rm['paper_Psep_MW']:.1f} MW | Pfus_mult={rm['P_fus_MW']:.1f} MW")
    print("\n=== NOMINAL SELF-CONSISTENT (Op=2, Pr=1, Cp=2, T=33 Nm) ===")
    print(f"  Om0={res_qlk_sc['Omega0_krad']:.2f} krad/s (v0={res_qlk_sc['vtor0_km_s']:.1f} km/s, Mach0={res_qlk_sc['Mach0']:.3f}), "
          f"gE(0.5)={res_qlk_sc['gE_rho05']:.4f}, Pfus={res_qlk_sc['P_fus_MW']:.1f} MW "
          f"(vs zero {r_zero['P_fus_MW']:.1f}, {(res_qlk_sc['P_fus_MW']/r_zero['P_fus_MW']-1)*100:+.2f}%), "
          f"tau_phi/tau_E={res_qlk_sc['tau_phi_s']/res_qlk_sc['tau_E_s']:.3f}")
    print(f"  Torque check @rho=0.85: calc={res_qlk_sc['torque_rho085_calc_Nm']:.4f} Nm vs enc={res_qlk_sc['torque_rho085_enc_Nm']:.4f} Nm "
          f"(rel={res_qlk_sc['torque_rho085_rel']:.2e}); edge={res_qlk_sc['torque_edge_Nm']:.4f} Nm (rel={res_qlk_sc['torque_edge_rel']:.2e})")
    print("\n=== THRESHOLDS ===")
    print(json.dumps(thresholds, indent=2))
    print("\n=== GRID CONVERGENCE ===")
    for c in conv_grid:
        print(f"  N={c['N_rho']:3d}: it={c['iters']:3d} res={c['final_resid']:.2e} Om0={c['Omega0_krad']:.4f} "
              f"Pfus={c['P_fus_MW']:.3f} Psep={c['P_sep_MW']:.3f} e_cons={c['energy_cons_rel']:.2e} "
              f"T85_rel={c['torque_rho085_rel']:.2e} Tedge_rel={c['torque_edge_rel']:.2e}")

    out = {
        "verification": ver,
        "calibration": cal_info,
        "reconciliation_fixed_vs_coupled": fixed_profile,
        "scan_2512_rigid_vs_mult": scan_2512,
        "pedestal_scan": ped_scan,
        "pr_cp_scan": pr_cp_scan,
        "hollow_scan": hollow_scan,
        "representative_profiles": rep_profiles,
        "thresholds": thresholds,
        "sensitivity": sens,
        "convergence": {"grid": conv_grid, "tol": conv_tol, "smoothing": conv_smooth},
        "robustness_checks": robustness_checks,
    }
    out_path = os.path.join(DATA_DIR, "rotation_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)} bytes)")


if __name__ == "__main__":
    main()

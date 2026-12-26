#!/usr/bin/env python3
"""
Master experiment & reconciliation suite for PC-004842 (self-consistent core
toroidal rotation in the 15 MA ITER baseline plasma).

Produces: submission/PC-004842/data/rotation_results.json
Runtime: ~10 s on 1 CPU core.
"""
from __future__ import annotations
import json, os, sys
from dataclasses import asdict
import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from iter_rotation_solver import (
    ITERGeometryAndData, SolverParams, solve_coupled, verify_solver,
    eval_chi_and_D, compute_gamma_E_csa, bosch_hale_dt, E_ALPHA, E_FUS,
    DATA_DIR, RHO_PED,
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
        "Omega0_krad", "Omega_rho05_krad", "vtor0_km_s", "gE_rho05",
        "dOm_drho_max_krad", "max_dOm_drho_pos_krad", "is_hollow", "energy_cons_rel",
        "W_th_MJ", "L_phi_Nms", "tau_E_s", "tau_phi_s",
        "torque_edge_Nm", "torque_target_Nm",
    ]
    out = {k: res[k] for k in keys}
    if include_profiles:
        # Subsample to 65 points for clean JSON size
        idx = np.linspace(0, len(res["rho"]) - 1, 65).astype(int)
        for pk in ["rho", "Ti", "Te", "ne", "Omega", "vtor_km_s", "chi_i", "chi_phi", "F_E", "gE_csa", "Pi_diff", "Pi_conv", "Pi_res"]:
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
        r = solve_coupled(gd, make_p(base_p, prescribed_Omega="", Omega_ped_krad=2.0, Pr=1.0, C_pinch=2.0, tau_res_Nm=10.0, N_rho=256, w_quench=wq, w_stiff=ws), cal_gE)
        conv_smooth.append({"w_quench": wq, "w_stiff": ws, **compact(r)})

    # Quick printout of headline reconciliation numbers
    print("\n=== RECONCILIATION (g_lin=0.17, alpha_E=1.0) ===")
    row_rec = [x for x in fixed_profile if x["gamma_lin_csa"] == 0.17 and x["alpha_E"] == 1.0][0]
    print(" ", row_rec)
    print("\n=== 2512.23682 RIGID vs MULT (P_sep MW) ===")
    for rr, rm in zip(scan_2512["rigid"], scan_2512["mult"]):
        print(f"  {rm['amp_krad']:2d} krad/s: rigid={rr['P_sep_MW']:.1f} MW | mult={rm['P_sep_MW']:.1f} MW | 2512_vec={rm['paper_Psep_MW']:.1f} MW | Pfus_mult={rm['P_fus_MW']:.1f} MW")
    print("\n=== NOMINAL SELF-CONSISTENT (Op=2, Pr=1, Cp=2, T=33 Nm) ===")
    print(f"  Om0={res_qlk_sc['Omega0_krad']:.2f} krad/s (v0={res_qlk_sc['vtor0_km_s']:.1f} km/s), gE(0.5)={res_qlk_sc['gE_rho05']:.4f}, "
          f"Pfus={res_qlk_sc['P_fus_MW']:.1f} MW (vs zero {r_zero['P_fus_MW']:.1f}, {(res_qlk_sc['P_fus_MW']/r_zero['P_fus_MW']-1)*100:+.2f}%)")
    print("\n=== THRESHOLDS ===")
    print(json.dumps(thresholds, indent=2))
    print("\n=== GRID CONVERGENCE ===")
    for c in conv_grid:
        print(f"  N={c['N_rho']:3d}: it={c['iters']:3d} res={c['final_resid']:.2e} Om0={c['Omega0_krad']:.4f} Pfus={c['P_fus_MW']:.3f} Psep={c['P_sep_MW']:.3f} e_cons={c['energy_cons_rel']:.2e}")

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
    }
    out_path = os.path.join(DATA_DIR, "rotation_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)} bytes)")


if __name__ == "__main__":
    main()

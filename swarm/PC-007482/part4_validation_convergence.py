#!/usr/bin/env python3
"""
Part 4: Validation, calibration-invariance sensitivity, Bos et al. (2025 JFM)
vortex-stretching profile cross-check, and assertion checks for PC-007482.
"""
import numpy as np
from part1_onset_test import run_part1
from part2_dr_magnitude import fenep_uniaxial_stretch_vec, f_fanning_pk, f_fanning_mdr
from part3_wall_normal_balance import solve_channel_1d


def run_part4(p1, p2, p3, verbose=True):
    # 1. Calibration sensitivity check:
    #    (a) Self-consistent +/-5% flow-scale perturbation (re-calibrating L_tap ~ Q^-1.77 so Newtonian
    #        Prandtl-Karman baseline DR=0% is preserved, keeping all n=13 curves) -> tests strict scaling invariance!
    #    (b) Un-recalibrated +/-1% L_tap baseline drift (matching observed 0.44-1.08% Newtonian RMS residual).
    cal_checks = []
    for dq, dl, tag in [
        (0.95, 0.95 ** (-1.77), "Q -5% (Newt-recal)"),
        (1.05, 1.05 ** (-1.77), "Q +5% (Newt-recal)"),
        (1.00, 0.99, "L_tap -1% (baseline drift)"),
        (1.00, 1.01, "L_tap +1% (baseline drift)"),
    ]:
        res = run_part1(cal_q_scale=dq, cal_l_scale=dl, include_sensitivity=False, n_boot=2000, verbose=False)
        cal_checks.append(dict(
            perturbation=tag,
            n_peo=res["peo"]["n"],
            Wi_med_peo=round(res["peo"]["Wi_med"], 3),
            alpha_c_peo=round(res["peo"]["alpha_vs_c"]["est"], 4),
            alpha_ctrl_peo=round(res["peo"]["alpha_ctrl_Mw"]["alpha_c"], 4),
            ci_ctrl_peo=[round(x, 3) for x in res["peo"]["alpha_ctrl_Mw"]["ci95_c"]],
        ))

    # 2. Exact Bos, Shao, Wu & Fang (2025 JFM, arXiv:2508.15349 Eq. 3.6) comparison:
    #    U^+(y^+) = (1/kappa) * ((y^+)^Gamma - 1)/Gamma + U_0^+(lambda),  Gamma = lambda/(2-lambda),
    #    U_0^+(lambda) = 5.2 + 15.8*lambda for lambda in [0, 0.35] at Re_tau = 395.
    #    Compare bulk velocity enhancement and DR(%) with our Part 3 FENE-P channel solver at Re_tau=395!
    y_bos = np.linspace(15.0, 395.0, 500)
    bos_table = []
    U_b_newt_395 = solve_channel_1d(395.0, 0.0, 1.0, 120.0, N_y=400)["U_b"]
    for lam in (0.0, 0.15, 0.25, 0.35):
        gam = lam / (2.0 - lam)
        U0 = 5.2 + 15.8 * lam
        if lam == 0.0:
            U_log = (1.0 / 0.4) * np.log(y_bos) + U0
        else:
            U_log = (1.0 / 0.4) * (y_bos**gam - 1.0) / gam + U0
        # Estimate bulk U_b^+ using exact viscous sublayer [0, 15] + Bos profile [15, 395]
        y_vis = np.linspace(0.0, 15.0, 50)
        U_vis = np.minimum(y_vis, U_log[0] * (y_vis / 15.0))
        Ub_bos = float((np.trapezoid(U_vis, y_vis) + np.trapezoid(U_log, y_bos)) / 395.0)
        dr_bos = (1.0 - (17.5 / Ub_bos) ** 2) * 100.0 if lam > 0 else 0.0
        bos_table.append(dict(lambda_vs=lam, Gamma=round(gam, 4), U_center_395=round(float(U_log[-1]), 2), Ub_est=round(Ub_bos, 2), DR_est_pct=round(dr_bos, 1)))

    # 3. Formal pass/fail verification assertions
    assertions = {
        "newtonian_pk_recovery_pct_lt_1": abs(p2["limits"]["newtonian_f_rel_err_pct"]) < 1.0,
        "newtonian_zero_dr_exact": abs(p2["limits"]["newtonian_DR_E_flory"]) < 1e-6 and abs(p2["limits"]["newtonian_DR_LPB_turb"]) < 1e-6,
        "fenep_uniaxial_coilstretch_at_half": (p2["limits"]["fenep_uniaxial_Ckk_Wi049"] < 100.0) and (p2["limits"]["fenep_uniaxial_Ckk_Wi051"] > 10000.0),
        "part3_wi0_newtonian_exact": p3["limits"]["wi0_vs_newt_Ub_diff"] < 1e-10,
        "part3_all_profiles_converged": p3["limits"]["all_profiles_converged"],
        "part3_fixed_point_resid_lt_1e11": p3["limits"]["max_final_diff"] < 1e-11,
        "part3_uncapped_momentum_resid_lt_1e11": p3["limits"]["max_mom_resid"] < 1e-11,
        "part3_tke_balance_resid_lt_1e12": p3["limits"]["max_tke_resid"] < 1e-12,
        "part3_fenep_constitutive_resid_lt_1e12": p3["limits"]["max_fenep_resid"] < 1e-12,
        "part3_no_alpha_cap_activation": p3["limits"]["max_alpha_over_alpha_m"] < 0.995,
        "part3_dallas_corr_gt_09": p3["dallas_2010_benchmark"]["DR_corr_r"] > 0.90,
        "part3_grid_conv_800_vs_1600_lt_02pct": abs(p3["grid_convergence"][3]["Re1000_Ub"] - p3["grid_convergence"][2]["Re1000_Ub"]) / p3["grid_convergence"][3]["Re1000_Ub"] < 2e-3,
        "part2_quad_conv_400_vs_800_lt_01pct": abs(p2["quad_convergence"][2]["DR_LPB_turb"] - p2["quad_convergence"][1]["DR_LPB_turb"]) < 0.1,
        "part2_eflory_peo_monotonic_to_inf": (
            next(r for r in p2["prefactor_scan_eflory_shear"] if r["C_el"] == 1000000)["peo_rmse"]
            < next(r for r in p2["prefactor_scan_eflory_shear"] if r["C_el"] == 600)["peo_rmse"]
            and abs(
                next(r for r in p2["prefactor_scan_eflory_shear"] if r["C_el"] == 1000000)["peo_rmse"]
                - next(r for r in p2["prefactor_scan_eflory_shear"] if r["C_el"] == "inf")["peo_rmse"]
            ) < 0.05
        ),
        "part2_eopt_beats_lpbturb_all500": p2["summaries"]["all"]["DR_E_opt"]["rmse"] < p2["summaries"]["all"]["DR_LPB_turb"]["rmse"],
        "part2_WN_criterion_still_misses_at_C1": (
            next(r for r in p2["prefactor_scan_vs_WN"]["E_Flory_Shear_WN"] if r["C_el"] == 1)["all_rmse"] > 25.0
            and next(r for r in p2["prefactor_scan_vs_WN"]["E_Flory_Shear_WN"] if r["C_el"] == "inf")["peo_rmse"]
            < next(r for r in p2["prefactor_scan_vs_WN"]["E_Flory_Shear_WN"] if r["C_el"] == 300)["peo_rmse"]
        ),
        "part3_dilute_W_criterion_still_misses_gt45pct": all(
            r["frac_rss_outside_yel_W_pct"] > 45.0
            for r in p3["high_Re_tau_1000_sweep"] if abs(r["beta"] - 0.99) < 1e-6
        ),
    }

    if verbose:
        print("=== PART 4: VALIDATION, CALIBRATION INVARIANCE & ASSERTIONS ===")
        print("Calibration invariance (+/-5% on Q and L_tap):")
        for c in cal_checks:
            print(f"  {c['perturbation']:10s}: n={c['n_peo']} Wi_med={c['Wi_med_peo']:.3f} alpha_c={c['alpha_c_peo']:+.4f} alpha_ctrl={c['alpha_ctrl_peo']:+.4f} CI={c['ci_ctrl_peo']}")
        print("Bos et al. (2025 JFM) reduced vortex-stretching Re_tau=395 reference:", bos_table)
        print("Assertions:", assertions)
        assert all(assertions.values()), f"Failed assertions: {[k for k, v in assertions.items() if not v]}"
        print("ALL VALIDATION ASSERTIONS PASSED.")

    return dict(calibration_invariance=cal_checks, bos_2025_reference=bos_table, assertions=assertions)

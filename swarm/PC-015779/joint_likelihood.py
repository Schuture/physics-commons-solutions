#!/usr/bin/env python3
"""
Joint Solar + Terrestrial Statistical Likelihood & Exclusion Synthesis
for a recent step in Newton's constant G (PC-015779).

Combines the self-consistent physics modules:
  1) solar_results.json       (1D Henyey OPAL+Saha+MLT Sun; Method B recalibrated to L_sun, R_sun)
  2) earth_moon_results.json  (PREM elastic/fluid Earth I(G) & eccentricity-clock tidal/rotation fit)
  3) paleoclimate_results.json (1D Budyko-Sellers EBM & PhanDA 85-stage physical/empirical audit)

Revision policy (addressing review points 1-3):
  - Climate is REMOVED from all quoted Gaussian delta-chi^2 significances and upper limits,
    because all four benchmarks (+4% to +11%) exceed the Kopparapu+2013 / Leconte+2013
    moist/runaway greenhouse threshold where linear-OLR EBM temperatures are invalid
    extrapolations. Paleoclimate is reported strictly as a separate physical/energetic
    and actual-PhanDA-data residual step consistency check.
  - The headline solar term uses Method B models recalibrated in (Y_0, alpha_MLT) to
    reproduce today's (L_sun, R_sun) to <0.1%, evaluated via the smooth turning-point
    frequency separation ratio r_02 (r >= 0.05 R_sun) calibrated against an (L_sun, R_sun)-
    recalibrated constant-G helioseismic age sequence (sigma = 0.30 Gyr Betrisey+2024 floor).
    The exact same solar model is used for both the benchmark table and the 2D upper limits.
  - The fiducial Earth-Moon rotation term uses the eccentricity clock (p_ecc ~ G^(1+3a_R-a_I))
    for all six cyclostratigraphic records (which use TimeOptMCMC or 405-kyr tuning without
    an independent SI-yr radioisotopic time base for p) plus de Winter et al. (2020) direct
    days/yr counting, with 2-bin free non-negative tidal dissipation and PDG variance scaling.
"""
import json
import math
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2_dist


T_SUN_GYR = 4.56730


def sigma_from_dchi2(dc2, dof=1):
    """Exact Gaussian-equivalent significance from delta-chi^2 (1-dof: sqrt(max(0,dc2)))."""
    if dc2 <= 0.0:
        return 0.0
    if dof == 1:
        return math.sqrt(dc2)
    p = float(chi2_dist.sf(dc2, dof))
    if p <= 0.0:
        return float("inf")
    from scipy.stats import norm
    return float(norm.isf(0.5 * p))


def run_all():
    here = os.path.dirname(os.path.abspath(__file__))
    out_dir = os.path.join(here, "outputs")
    with open(os.path.join(out_dir, "solar_results.json")) as f:
        sol = json.load(f)
    with open(os.path.join(out_dir, "earth_moon_results.json")) as f:
        em = json.load(f)
    with open(os.path.join(out_dir, "paleoclimate_results.json")) as f:
        ebm = json.load(f)
    df_rot = pd.read_csv(os.path.join(here, "data", "earth_rotation_data.csv"))
    df_p = pd.read_csv(os.path.join(here, "data", "PhanDA_GMSTandCO2_percentiles.csv"))

    gamma_L = sol["gamma_L_calibrated"]
    print(f"Loaded modules: solar gamma_L={gamma_L:.3f}, "
          f"dr02_cut05/dt(cal)={sol['dr02_cut05_dt_cal_per_Gyr']:.6f}/Gyr, "
          f"PREM alpha_R(BM3)={em['fluid_bm3_E2b']['alpha_R']:.5f}, "
          f"alpha_I(BM3)={em['fluid_bm3_E2b']['alpha_I']:.5f}, "
          f"EBM ECS={ebm['calibrated_ebm']['ECS_2xCO2']:.2f} C")

    benchmarks = [
        ("Null (const G)", 0.0, 0.0),
        ("EGSM (+4%, 73 Myr)", 0.04, 73.0),
        ("Banik min (+5%, 130 Myr)", 0.05, 130.0),
        ("PR25 (+5%, 150 Myr)", 0.05, 150.0),
        ("OGSM (+11%, 130 Myr)", 0.11, 130.0),
    ]

    # PDG scale factor for Earth cyclostratigraphy + de Winter (null chi2_2bQ / dof, dof = 7 - 2 = 5)
    chi2_null_2b = em["fit_table"]["Null (const G)"]["ecc_2binQ"]["chi2_total"]
    dof_2b = max(1, 7 - 2)
    pdg_scale_rot = max(1.0, chi2_null_2b / dof_2b)
    print(f"Earth 2-bin-Q (ecc clock) null chi2 = {chi2_null_2b:.2f} (dof={dof_2b}), PDG variance scale = {pdg_scale_rot:.2f}")

    # Assemble complete benchmark matrix (NO climate contribution in any Gaussian delta-chi^2!)
    summary = {}
    print("\n=== BENCHMARK EXCLUSION SUMMARY (Sun Method B + Earth ecc-clock; NO climate in chi^2) ===")
    for label, dg, ts in benchmarks:
        sB = sol["benchmarks_methodB_recal"][label]
        sB_lz = sol["benchmarks_methodB_lowZ"][label]
        sA = sol["benchmarks_methodA_uncalibrated_diagnostic"][label]
        er = em["fit_table"][label]
        pc = ebm["regime1"][label]

        # Solar tiers (ALL headline/model-based tiers use Method B reproducing L_sun, R_sun!)
        # 1. Headline fiducial: Method B (GS98 Z=0.0196) turning-point r_02(r>=0.05 R) linearized
        #    on the (L_sun, R_sun)-calibrated constant-G clock, sigma = 0.30 Gyr Betrisey+2024 floor.
        dt_B_r05_lin = sB["dt_seis_r02_cut05_lin_Gyr"] if dg != 0 else 0.0
        dt_B_r05_nl = sB["dt_seis_r02_cut05_nl_Gyr"] if dg != 0 else 0.0
        dt_B_Xc_nl = sB["dt_seis_Xc_nl_Gyr"] if dg != 0 else 0.0
        dc_sol_fid = (dt_B_r05_lin / 0.30) ** 2 if dg != 0 else 0.0
        dc_sol_fid_dz = (dt_B_r05_lin / 0.11) ** 2 if dg != 0 else 0.0
        dc_sol_B_Ys = sB["chi2_Ys_helio"] if dg != 0 else 0.0
        dc_sol_B_Ys_age = dc_sol_fid + dc_sol_B_Ys

        # 2. Conservative model-based: Method B low-Z (Z=0.015, AGSS09/AAG21-like), reproducing L_sun, R_sun!
        dt_lz_r05_lin = sB_lz["dt_seis_r02_cut05_lin_Gyr"] if dg != 0 else 0.0
        dc_sol_lowZ = (dt_lz_r05_lin / 0.30) ** 2 if dg != 0 else 0.0

        # 3. Phenomenological L ~ G^4 sensitivity floor (parametric fuel-burn scaling, NOT a calibrated
        #    stellar structure model since pure Thomson scattering fails to reproduce R_sun).
        t_pre_Gyr = T_SUN_GYR - ts / 1000.0
        if dg > 0:
            dt_g4 = max(0.0, t_pre_Gyr * ((1.0 + dg) ** 4.0 - 1.0) - 0.05)
        elif dg < 0:
            dt_g4 = t_pre_Gyr * ((1.0 + dg) ** 4.0 - 1.0)
        else:
            dt_g4 = 0.0
        dc_sol_G4 = (dt_g4 / 0.30) ** 2 if dg != 0 else 0.0

        # Earth-Moon rotation tiers (ALL justified on eccentricity clock p_ecc!)
        dc_rot_ecc_2b_raw = max(0.0, er["ecc_2binQ"]["dchi2"])
        dc_rot_ecc_2b_pdg = dc_rot_ecc_2b_raw / pdg_scale_rot
        dc_rot_ecc_2b_dw72_raw = max(0.0, er["ecc_2binQ_dw72"]["dchi2"])
        dc_rot_ecc_2b_dw72_pdg = dc_rot_ecc_2b_dw72_raw / pdg_scale_rot
        dc_rot_ecc_2b_nodw_raw = max(0.0, er["ecc_2binQ_nodw"]["dchi2"])
        # Diagnostic only (NOT applicable to TimeOptMCMC/405-kyr records)
        dc_rot_SI_2b_pdg_diag = max(0.0, er["SI_2binQ"]["dchi2"]) / pdg_scale_rot

        # Joint Gaussian delta-chi^2 (Sun + Earth-Moon ONLY; ZERO climate contribution!)
        dc_joint_fid = dc_sol_fid + dc_rot_ecc_2b_pdg
        dc_joint_fid_dw72 = dc_sol_fid + dc_rot_ecc_2b_dw72_pdg
        dc_joint_Ys_age = dc_sol_B_Ys_age + dc_rot_ecc_2b_pdg
        dc_joint_lowZ = dc_sol_lowZ + dc_rot_ecc_2b_dw72_pdg
        dc_joint_G4 = dc_sol_G4 + dc_rot_ecc_2b_dw72_pdg

        # Paleoclimate physical & actual-PhanDA diagnostics (NOT in Gaussian chi^2!)
        step_key = f"{int(ts)}Ma" if ts > 0 else "130Ma"
        emp_step_200 = ebm["phanda_actual_data_step_test"]["0_200Ma"]["steps"].get(step_key, {})

        summary[label] = {
            "dG_G": dg, "t_step_Myr": ts,
            "solar": {
                "B_L_end": sB["L_over_Lsun"], "B_R_end": sB["R_over_Rsun"],
                "B_Y0_recal": sB["Y_0"], "B_alpha_MLT": sB["alpha_MLT"],
                "B_dYs": sB["dY_s"], "B_dr_cz": sB["dr_cz"], "B_X_c": sB["X_c"],
                "B_r02_cut05": sB["r_02_cut05"], "B_r02_full": sB["r_02"],
                "B_dt_r02_cut05_lin_Gyr": dt_B_r05_lin,
                "B_dt_r02_cut05_nl_Gyr": dt_B_r05_nl,
                "B_dt_Xc_nl_Gyr": dt_B_Xc_nl,
                "B_dt_r02_full_lin_Gyr": sB["dt_seis_r02_full_lin_Gyr"] if dg != 0 else 0.0,
                "B_dchi2_fid_Betr30": dc_sol_fid,
                "B_sigma_fid_Betr30": sigma_from_dchi2(dc_sol_fid),
                "B_sigma_r05_nl_Betr30": sigma_from_dchi2((dt_B_r05_nl / 0.30) ** 2 if dg != 0 else 0.0),
                "B_sigma_Xc_nl_Betr30": sigma_from_dchi2((dt_B_Xc_nl / 0.30) ** 2 if dg != 0 else 0.0),
                "B_dchi2_fid_Dziemb11": dc_sol_fid_dz,
                "B_sigma_fid_Dziemb11": sigma_from_dchi2(dc_sol_fid_dz),
                "B_dchi2_Ys": dc_sol_B_Ys,
                "B_dchi2_Ys_plus_age30": dc_sol_B_Ys_age,
                "B_sigma_Ys_plus_age30": sigma_from_dchi2(dc_sol_B_Ys_age),
                "B_L_pre_over_L0": sB["L_pre_step"],
                "B_L_imm_post": sB["L_imm_post"],
                "B_L_min_post": sB["L_min_post"],
                "B_t_Lmin_post_Myr": sB["t_Lmin_post_Myr"],
                "B_below_BBN_Yp_with_settling": sB["below_BBN_Yp_with_settling"],
                "lowZ_B_L_end": sB_lz["L_over_Lsun"], "lowZ_B_R_end": sB_lz["R_over_Rsun"],
                "lowZ_B_dYs": sB_lz["dY_s"],
                "lowZ_B_dt_r02_cut05_lin_Gyr": dt_lz_r05_lin,
                "lowZ_B_dchi2_Betr30": dc_sol_lowZ,
                "lowZ_B_sigma_Betr30": sigma_from_dchi2(dc_sol_lowZ),
                "G4_phenom_dt_Gyr": dt_g4, "G4_phenom_dchi2": dc_sol_G4,
                "G4_phenom_sigma": sigma_from_dchi2(dc_sol_G4),
                "diagnostic_uncalibrated_methodA": {
                    "L_end": sA["L_over_Lsun"], "R_end": sA["R_over_Rsun"],
                    "X_c": sA["X_c"], "note": "Does NOT reproduce today's Sun; excluded from all significances.",
                },
            },
            "earth_moon": {
                "N_dy_jump_pct_BM3": em["benchmark_jumps"][label]["fluid_BM3_E2"]["N_dy_forward_jump_pct"],
                "N_dy_jump_pct_elastic": em["benchmark_jumps"][label]["elastic_E1"]["N_dy_forward_jump_pct"],
                "ecc_2binQ_dchi2_raw": dc_rot_ecc_2b_raw,
                "ecc_2binQ_PDG_dchi2": dc_rot_ecc_2b_pdg,
                "ecc_2binQ_PDG_sigma": sigma_from_dchi2(dc_rot_ecc_2b_pdg),
                "ecc_2binQ_dw72_dchi2_raw": dc_rot_ecc_2b_dw72_raw,
                "ecc_2binQ_dw72_PDG_dchi2": dc_rot_ecc_2b_dw72_pdg,
                "ecc_2binQ_dw72_PDG_sigma": sigma_from_dchi2(dc_rot_ecc_2b_dw72_pdg),
                "ecc_2binQ_nodw_dchi2_raw": dc_rot_ecc_2b_nodw_raw,
                "deWinter_75Ma_dchi2_constQ": max(0.0, er["SI_constQ"]["dchi2_dw"]),
                "deWinter_72Ma_dchi2_constQ": max(0.0, er["SI_dw72"]["dchi2_dw"]),
                "SI_2binQ_PDG_dchi2_hypothetical_diagnostic": dc_rot_SI_2b_pdg_diag,
            },
            "paleoclimate_physical_audit_not_in_chi2": {
                "S_pre_over_std_methodB": pc["methodB_ebm"]["S_pre_over_std"],
                "S_pre_over_std_G4": pc["fid_G4"]["S_pre_over_std"],
                "dASR_jump_Wm2_methodB": pc["methodB_ebm"]["dASR_jump_Wm2"],
                "dASR_jump_Wm2_G4": pc["fid_G4"]["dASR_jump_Wm2"],
                "co2_cancel_ppm_methodB": pc["methodB_ebm"]["co2_cancel_ppm"],
                "exceeds_Kopparapu_1.06_and_Leconte_1.10_runaway": bool(pc["methodB_ebm"]["S_pre_over_std"] > 1.10),
                "phanda_actual_dT_step_obs_0_200Ma_C": emp_step_200.get("dT_step_obs_C", None),
                "phanda_actual_se_AR1_0_200Ma_C": emp_step_200.get("se_AR1_C", None),
                "contribution_to_joint_chi2": 0.0,
            },
            "joint": {
                "fiducial_dchi2": dc_joint_fid,
                "fiducial_sigma_1dof": sigma_from_dchi2(dc_joint_fid),
                "fiducial_dw72_dchi2": dc_joint_fid_dw72,
                "fiducial_dw72_sigma_1dof": sigma_from_dchi2(dc_joint_fid_dw72),
                "methodB_Ys_age_dchi2": dc_joint_Ys_age,
                "methodB_Ys_age_sigma_1dof": sigma_from_dchi2(dc_joint_Ys_age),
                "lowZ_conservative_dchi2": dc_joint_lowZ,
                "lowZ_conservative_sigma_1dof": sigma_from_dchi2(dc_joint_lowZ),
                "phenom_G4_floor_dchi2": dc_joint_G4,
                "phenom_G4_floor_sigma_1dof": sigma_from_dchi2(dc_joint_G4),
            }
        }
        print(f"  {label:24s} | Sol(B r05): {sigma_from_dchi2(dc_sol_fid):5.2f}s | Sol(B Ys+r05): {sigma_from_dchi2(dc_sol_B_Ys_age):5.2f}s | "
              f"Sol(lowZ): {sigma_from_dchi2(dc_sol_lowZ):5.2f}s | Sol(G4p): {sigma_from_dchi2(dc_sol_G4):5.2f}s | "
              f"Rot(ecc,75,PDG): {sigma_from_dchi2(dc_rot_ecc_2b_pdg):4.2f}s | Rot(ecc,72,PDG): {sigma_from_dchi2(dc_rot_ecc_2b_dw72_pdg):4.2f}s | "
              f"JOINT fid={sigma_from_dchi2(dc_joint_fid):5.2f}s  lowZ={sigma_from_dchi2(dc_joint_lowZ):5.2f}s  G4floor={sigma_from_dchi2(dc_joint_G4):5.2f}s")

    # 2D exclusion map on common grid dg_grid x ts_grid using the EXACT SAME models as the benchmark table!
    sys.path.insert(0, here)
    import earth_moon_model as _emm
    dg_grid = np.round(np.linspace(-0.04, 0.14, 37), 4)
    ts_grid = np.array([20, 40, 55, 65, 73, 85, 100, 120, 130, 150, 175, 200, 250, 300], dtype=float)
    aR_bm3 = em["fluid_bm3_E2b"]["alpha_R"]
    aI_bm3 = em["fluid_bm3_E2b"]["alpha_I"]

    # Solar 2D: exact Method B turning-point r_02(r>=0.05 R) linearized dt_seis from scan_dG (at 130 Myr),
    # scaled linearly by pre-step lifetime (T_SUN - t_step)/(T_SUN - 0.130) for t_step in [20, 300] Myr!
    s_dg = np.array([r["dG_G"] for r in sol["scan_dG"]])
    s_dt_r05 = np.array([r["B_dt_seis_r02_cut05_lin_Gyr"] for r in sol["scan_dG"]])
    s_dYs = np.array([r["B_dYs"] for r in sol["scan_dG"]])
    dt_130 = np.interp(dg_grid, s_dg, s_dt_r05)
    dYs_130 = np.interp(dg_grid, s_dg, s_dYs)
    t_scale = (T_SUN_GYR - ts_grid[:, None] / 1000.0) / (T_SUN_GYR - 0.130)
    dt_sol_fid_2d = dt_130[None, :] * t_scale
    dc_sol_fid_2d = (dt_sol_fid_2d / 0.30) ** 2
    dc_sol_Ys_age_2d = dc_sol_fid_2d + ((dYs_130[None, :] * t_scale) / 0.0035) ** 2

    # Verify exact agreement between 2D solar grid and direct benchmark runs (73, 130, 150 Myr)!
    print("\n2D-grid vs direct-benchmark solar consistency check (Method B dt_r02_cut05_lin):")
    for label, dg, ts in benchmarks[1:]:
        i_t = int(np.argmin(np.abs(ts_grid - ts)))
        j_g = int(np.argmin(np.abs(dg_grid - dg)))
        dt_grid = float(dt_sol_fid_2d[i_t, j_g])
        dt_dir = float(summary[label]["solar"]["B_dt_r02_cut05_lin_Gyr"])
        rel = abs(dt_grid - dt_dir) / max(1e-6, abs(dt_dir))
        print(f"  {label:24s}: direct={dt_dir:.4f} Gyr, 2D-grid={dt_grid:.4f} Gyr (rel diff={100*rel:.2f}%)")

    # Phenomenological G^4 floor 2D (exact same formula as benchmark table!)
    t_pre_2d = T_SUN_GYR - ts_grid[:, None] / 1000.0
    dt_g4_2d = np.where(
        dg_grid[None, :] > 0,
        np.maximum(0.0, t_pre_2d * ((1.0 + dg_grid[None, :]) ** 4.0 - 1.0) - 0.05),
        np.where(dg_grid[None, :] < 0, t_pre_2d * ((1.0 + dg_grid[None, :]) ** 4.0 - 1.0), 0.0)
    )
    dc_sol_g4_2d = (dt_g4_2d / 0.30) ** 2

    # Earth-Moon 2D with 2-bin free non-negative Q on the ECCENTRICITY clock (p_ecc), PDG-scaled!
    # Matches the benchmark table identically!
    cyclo_sc = df_rot[(df_rot["observable_type"] == "p_arcsec_yr") & (df_rot["age_Ma"] > 0.0)
                      & (df_rot["age_Ma"] <= 600.0) & (df_rot["dataset"] != "Lucaogou(a)")]
    c_ages = cyclo_sc["age_Ma"].values
    c_vals = cyclo_sc["value"].values
    c_errs = cyclo_sc["err_plus"].values
    q_l_g = [0.0, 0.15, 0.35, 0.6, 1.0, 1.5, 2.5]
    q_e_g = [0.0, 0.15, 0.30, 0.50, 0.80]

    def best_2binQ(dg, ts, dw_age=75.0, pk="p_ecc"):
        def obj(ql, qe):
            tr = _emm.integrate_tidal_evolution(
                np.array([0.0, 520.0]), dG_G=float(dg), t_step_Myr=float(ts),
                alpha_R=aR_bm3, alpha_I=aI_bm3, tidal_mode="constQ",
                Q_scale_gap=float(ql), gap_range=(0.0, 250.0), Q_scale_early=float(qe),
                split_early_Myr=250.0, n_substeps=250
            )
            pc_ = _emm.eval_at_ages(tr, c_ages, prefer_pre=True)
            cc = float(np.sum(((pc_[pk] - c_vals) / c_errs) ** 2))
            pd_ = _emm.eval_at_ages(tr, np.array([dw_age]), prefer_pre=True)
            cd = float(((pd_["N_dy"][0] - 372.0) / 8.4) ** 2)
            return cc + cd

        best_val = 1e30
        best_q = (0.5, 0.3)
        for ql in q_l_g:
            for qe in q_e_g:
                v = obj(ql, qe)
                if v < best_val:
                    best_val = v
                    best_q = (ql, qe)
        res = minimize(lambda p: obj(p[0], p[1]), x0=list(best_q),
                       bounds=[(0.0, 5.0), (0.0, 3.0)], method="L-BFGS-B",
                       options={"maxiter": 15, "ftol": 1e-4})
        return float(min(best_val, res.fun))

    null_2b_ec75 = best_2binQ(0.0, 0.0, 75.0, "p_ecc")
    null_2b_ec72 = best_2binQ(0.0, 0.0, 72.0, "p_ecc")
    # Evaluate on every second dG (19 cols, step 1%) and interpolate intermediate 0.5% points cleanly
    dg_coarse_idx = np.arange(0, len(dg_grid), 2)
    dc_rot_fid_c = np.zeros((len(ts_grid), len(dg_coarse_idx)))
    dc_rot_dw72_c = np.zeros((len(ts_grid), len(dg_coarse_idx)))
    print("Computing 2D Earth-Moon ecc-clock 2-bin-Q exclusion grid (14 x 19)...")
    for i, ts in enumerate(ts_grid):
        for jj, j in enumerate(dg_coarse_idx):
            dg = float(dg_grid[j])
            if dg == 0.0:
                continue
            dc_rot_fid_c[i, jj] = max(0.0, best_2binQ(dg, ts, 75.0, "p_ecc") - null_2b_ec75) / pdg_scale_rot
            dc_rot_dw72_c[i, jj] = max(0.0, best_2binQ(dg, ts, 72.0, "p_ecc") - null_2b_ec72) / pdg_scale_rot
    dc_rot_fid_2d = np.array([np.interp(dg_grid, dg_grid[dg_coarse_idx], dc_rot_fid_c[i]) for i in range(len(ts_grid))])
    dc_rot_dw72_2d = np.array([np.interp(dg_grid, dg_grid[dg_coarse_idx], dc_rot_dw72_c[i]) for i in range(len(ts_grid))])
    print("  2D ecc-clock 2-bin-Q grid done (null_ec75=%.2f, null_ec72=%.2f)" % (null_2b_ec75, null_2b_ec72))

    # Joint 2D surfaces (ZERO climate contribution!)
    dc_joint_fid_2d = dc_sol_fid_2d + dc_rot_fid_2d
    dc_joint_fid_dw72_2d = dc_sol_fid_2d + dc_rot_dw72_2d
    dc_joint_Ys_age_2d = dc_sol_Ys_age_2d + dc_rot_fid_2d
    dc_joint_g4_2d = dc_sol_g4_2d + dc_rot_dw72_2d

    # Compute 2-sigma, 3-sigma, 5-sigma positive upper limits AND 2-sigma negative lower limits
    bounds_table = {}
    for ts_target in [73.0, 130.0, 150.0]:
        i_t = int(np.argmin(np.abs(ts_grid - ts_target)))
        pos = dg_grid >= 0.0
        neg = dg_grid <= 0.0
        dg_p = dg_grid[pos]
        dg_n = dg_grid[neg][::-1]  # 0.0 down to -0.04
        sig_fid_p = np.sqrt(dc_joint_fid_2d[i_t, pos])
        sig_fid_n = np.sqrt(dc_joint_fid_2d[i_t, neg])[::-1]
        sig_dw72_p = np.sqrt(dc_joint_fid_dw72_2d[i_t, pos])
        sig_ys_p = np.sqrt(dc_joint_Ys_age_2d[i_t, pos])
        sig_g4_p = np.sqrt(dc_joint_g4_2d[i_t, pos])
        sig_g4_n = np.sqrt(dc_joint_g4_2d[i_t, neg])[::-1]

        def get_lim(s_arr, x_arr, lvl):
            if s_arr.max() < lvl:
                return None
            # Find first crossing cleanly
            idx = int(np.argmax(s_arr >= lvl))
            if idx == 0:
                return float(x_arr[0])
            x0, x1 = x_arr[idx - 1], x_arr[idx]
            s0, s1 = s_arr[idx - 1], s_arr[idx]
            return float(x0 + (lvl - s0) / max(1e-12, s1 - s0) * (x1 - x0))

        bounds_table[f"{int(ts_target)}Myr"] = {
            "fiducial_2sig_upper": get_lim(sig_fid_p, dg_p, 2.0),
            "fiducial_3sig_upper": get_lim(sig_fid_p, dg_p, 3.0),
            "fiducial_5sig_upper": get_lim(sig_fid_p, dg_p, 5.0),
            "fiducial_2sig_lower": get_lim(sig_fid_n, dg_n, 2.0),
            "fiducial_dw72_2sig_upper": get_lim(sig_dw72_p, dg_p, 2.0),
            "fiducial_dw72_3sig_upper": get_lim(sig_dw72_p, dg_p, 3.0),
            "fiducial_dw72_5sig_upper": get_lim(sig_dw72_p, dg_p, 5.0),
            "methodB_Ys_age_2sig_upper": get_lim(sig_ys_p, dg_p, 2.0),
            "methodB_Ys_age_3sig_upper": get_lim(sig_ys_p, dg_p, 3.0),
            "methodB_Ys_age_5sig_upper": get_lim(sig_ys_p, dg_p, 5.0),
            "phenom_G4_2sig_upper": get_lim(sig_g4_p, dg_p, 2.0),
            "phenom_G4_3sig_upper": get_lim(sig_g4_p, dg_p, 3.0),
            "phenom_G4_5sig_upper": get_lim(sig_g4_p, dg_p, 5.0),
            "phenom_G4_2sig_lower": get_lim(sig_g4_n, dg_n, 2.0),
        }
    print("\n95% (2sig), 3sig, 5sig upper limits on positive dG/G0 (and 2sig negative lower limits):")
    fmtb = lambda x: f"{x:+.4f}" if x is not None else "beyond_grid"
    for k, v in bounds_table.items():
        print(f"  {k}: fid(2/3/5sig)={fmtb(v['fiducial_2sig_upper'])}/{fmtb(v['fiducial_3sig_upper'])}/{fmtb(v['fiducial_5sig_upper'])} "
              f"[neg 2sig={fmtb(v['fiducial_2sig_lower'])}] | "
              f"G4_floor(2/3/5sig)={fmtb(v['phenom_G4_2sig_upper'])}/{fmtb(v['phenom_G4_3sig_upper'])}/{fmtb(v['phenom_G4_5sig_upper'])}")

    # Save joint JSON
    joint_out = {
        "pdg_scale_rot": pdg_scale_rot,
        "chi2_null_rot_2binQ": chi2_null_2b,
        "climate_in_joint_chi2": False,
        "fiducial_definition": "Solar Method B (opal_gs98 Z=0.0196 recalibrated to L_sun, R_sun; turning-point r_02(r>=0.05 R) linearized on (L_sun, R_sun)-calibrated constant-G clock, sigma=0.30 Gyr Betrisey+2024 floor) + Earth-Moon eccentricity-clock 2-bin free Q>=0 (de Winter 75 Ma, PDG-scaled). Same models used for benchmarks and 2D upper limits. Climate excluded from Gaussian chi^2.",
        "benchmarks": summary,
        "upper_bounds_dG_G": bounds_table,
        "scan_2d": {
            "dg_grid": dg_grid.tolist(),
            "ts_grid": ts_grid.tolist(),
            "dc_sol_fid_2d": dc_sol_fid_2d.tolist(),
            "dc_rot_ecc_2b_pdg_2d": dc_rot_fid_2d.tolist(),
            "dc_rot_ecc_2b_dw72_pdg_2d": dc_rot_dw72_2d.tolist(),
            "dc_joint_fid_2d": dc_joint_fid_2d.tolist(),
            "dc_joint_fid_dw72_2d": dc_joint_fid_dw72_2d.tolist(),
            "dc_joint_Ys_age_2d": dc_joint_Ys_age_2d.tolist(),
            "dc_joint_g4_2d": dc_joint_g4_2d.tolist(),
        },
        "external_context_not_in_chi2": {
            "Lamine_2025_PR4_DESI_BBN_95CL": [-0.025, 0.048],
            "Sakstein_Desmond_2026_red_dwarfs": {"EGSM": 3.1, "OGSM": 4.0, "EGSM_noJ2343": 2.45, "OGSM_noJ2343": 1.90},
        },
    }
    with open(os.path.join(out_dir, "joint_results.json"), "w") as f:
        json.dump(joint_out, f, indent=2)

    make_figures(here, sol, em, ebm, df_rot, df_p, dg_grid, ts_grid,
                 dc_joint_fid_2d, dc_joint_g4_2d)
    print("Generated all 4 figures and outputs/joint_results.json")


def make_figures(here, sol, em, ebm, df_rot, df_p, dg_grid, ts_grid,
                 dc_joint_fid_2d, dc_joint_g4_2d):
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: Solar interior vs Model S, Method B L(t) step relaxation, Method B helioseismic age offsets
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    ms = pd.read_csv(os.path.join(here, "data", "modelS_ref.csv")).sort_values("r_over_R")
    prof = sol["ssm_profile_sample"]
    cs_ms = np.sqrt(ms["Gamma1"].values * ms["P_cgs"].values / ms["rho_cgs"].values)
    axes[0].plot(ms["r_over_R"], cs_ms / 1e7, "k-", lw=1.8, label="Model S (JCD+1996)")
    axes[0].plot(prof["r_over_R"], np.array(prof["c_s_cgs"]) / 1e7, "r--", lw=1.4, label="This work (OPAL+Saha)")
    axes[0].set_xlabel(r"$r/R_\odot$"); axes[0].set_ylabel(r"Sound speed $c_s$ ($10^7$ cm/s)")
    axes[0].set_title(f"SSM vs Model S (RMS {100*sol['ssm_calibration']['vs_ModelS_rms_cs']:.2f}%)")
    axes[0].legend(fontsize=8)

    for lbl, col in [("Null (const G)", "k"), ("EGSM (+4%, 73 Myr)", "C0"),
                     ("Banik min (+5%, 130 Myr)", "C1"), ("OGSM (+11%, 130 Myr)", "C3")]:
        hh = sol["step_histories_methodB"][lbl]
        tt = np.array([(r["t_Gyr"] - T_SUN_GYR) * 1000.0 for r in hh])
        LL = np.array([r["L_over_Lsun"] for r in hh])
        axes[1].plot(tt, LL, color=col, lw=1.5, label=lbl)
    axes[1].axhline(1.0, color="gray", ls=":", lw=0.8)
    axes[1].set_xlim(-220, 5)
    axes[1].set_ylim(0.85, 1.98)
    axes[1].set_xlabel(r"Lookback time $t - t_\odot$ (Myr)"); axes[1].set_ylabel(r"$L/L_\odot$")
    axes[1].set_title(r"Method B calibrated $L(t)$ across $G$-step")
    axes[1].legend(fontsize=7.5)

    sd = sol["scan_dG"]
    dgs = np.array([r["dG_G"] * 100 for r in sd])
    axes[2].plot(dgs, [r["B_dt_seis_r02_cut05_lin_Gyr"] for r in sd], "C0-o", ms=3.5,
                 label=r"Method B $r_{02}(r\geq 0.05R)$ (lin., headline)")
    axes[2].plot(dgs, [r["B_dt_seis_r02_cut05_nl_Gyr"] for r in sd], "C1--", lw=1.3,
                 label=r"Method B $r_{02}(r\geq 0.05R)$ (nonlin.)")
    axes[2].plot(dgs, [r["B_dt_seis_Xc_nl_Gyr"] for r in sd], "C2:", lw=1.5,
                 label=r"Method B core $X_c$ calibrated age")
    # Plot low-Z benchmarks as markers
    lz_b = sol["benchmarks_methodB_lowZ"]
    lz_x = [lz_b[k]["dG_G"] * 100 for k in ("EGSM (+4%, 73 Myr)", "Banik min (+5%, 130 Myr)", "OGSM (+11%, 130 Myr)")]
    lz_y = [lz_b[k]["dt_seis_r02_cut05_lin_Gyr"] for k in ("EGSM (+4%, 73 Myr)", "Banik min (+5%, 130 Myr)", "OGSM (+11%, 130 Myr)")]
    axes[2].plot(lz_x, lz_y, "k^", ms=5.5, label=r"Method B low-$Z$ ($Z=0.015$)")
    axes[2].axhspan(-0.30, 0.30, color="gray", alpha=0.22, label=r"$\pm 0.30$ Gyr (Bétrisey+24)")
    axes[2].axhline(0, color="k", lw=0.7)
    axes[2].set_xlabel(r"$\Delta G / G_0$ (%)"); axes[2].set_ylabel(r"Helioseismic age offset $\Delta t_{\rm seis}$ (Gyr)")
    axes[2].set_title(r"Calibrated Sun ($L_\odot, R_\odot$) age offset")
    axes[2].set_ylim(-1.8, 8.5); axes[2].legend(fontsize=7.0, loc="upper left")
    fig.tight_layout(); fig.savefig(os.path.join(here, "fig1_solar_gstep.png"), dpi=160); plt.close(fig)

    # Fig 2: Earth PREM I(G) & Phanerozoic rotation curves (eccentricity clock p_ecc + de Winter N_dy!)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    gs_plot = np.linspace(0.95, 1.15, 21)
    aR_el, aI_el = em["elastic_E1"]["alpha_R"], em["elastic_E1"]["alpha_I"]
    aR_fl, aI_fl = em["fluid_bm3_E2b"]["alpha_R"], em["fluid_bm3_E2b"]["alpha_I"]
    axes[0].plot((gs_plot - 1) * 100, (gs_plot ** aI_el - 1) * 100, "C0-", lw=1.6, label=f"PREM elastic ($\\alpha_I={aI_el:.3f}$)")
    axes[0].plot((gs_plot - 1) * 100, (gs_plot ** aI_fl - 1) * 100, "C1--", lw=1.6, label=f"PREM fluid BM3 ($\\alpha_I={aI_fl:.3f}$)")
    axes[0].plot((gs_plot - 1) * 100, (gs_plot ** (-2.0) - 1) * 100, "C3:", lw=1.8, label=r"Gas polytrope $n=3/2$ ($\alpha_I=-2.0$)")
    axes[0].set_xlabel(r"$\Delta G/G_0$ (%)"); axes[0].set_ylabel(r"$\Delta I_\oplus / I_{\oplus,0}$ (%)")
    axes[0].set_title(r"Earth moment of inertia $I_\oplus(G)$")
    axes[0].legend(fontsize=7.5)

    # Plot best-fit 2-bin-Q eccentricity-clock precession p_ecc trajectories!
    sys.path.insert(0, here)
    import earth_moon_model as _emm
    for lbl, col, dg_v, ts_v in [("Null (const G)", "k", 0.0, 0.0),
                                 ("EGSM (+4%, 73 Myr)", "C0", 0.04, 73.0),
                                 ("Banik min (+5%, 130 Myr)", "C1", 0.05, 130.0),
                                 ("OGSM (+11%, 130 Myr)", "C3", 0.11, 130.0)]:
        fit_e = em["fit_table"][lbl]["ecc_2binQ"]
        tr = _emm.integrate_tidal_evolution(
            np.array([0.0, 520.0]), dG_G=dg_v, t_step_Myr=ts_v,
            alpha_R=aR_fl, alpha_I=aI_fl, tidal_mode="constQ",
            Q_scale_gap=fit_e["best_Q_late"], gap_range=(0.0, 250.0),
            Q_scale_early=fit_e["best_Q_early"], split_early_Myr=250.0, n_substeps=500
        )
        axes[1].plot(tr["tau_Myr"], tr["p_ecc"], color=col, lw=1.4, label=lbl)
    cy = df_rot[(df_rot["observable_type"] == "p_arcsec_yr") & (df_rot["age_Ma"] <= 550) & (df_rot["dataset"] != "Lucaogou(a)")]
    axes[1].errorbar(cy["age_Ma"], cy["value"], yerr=cy["err_plus"], fmt="ko", ms=4, capsize=2, label="Cyclostratigraphy (1$\\sigma$)")
    axes[1].set_xlabel("Lookback time (Myr)"); axes[1].set_ylabel(r"Ecc.-clock precession $p_{\rm ecc}$ (arcsec/yr)")
    axes[1].set_title(r"Best-fit 2-bin-$Q$ $p_{\rm ecc}$ (justified clock)"); axes[1].set_ylim(48, 66)
    axes[1].legend(fontsize=7.2)

    for lbl, col in [("Null (const G)", "k"), ("EGSM (+4%, 73 Myr)", "C0"),
                     ("Banik min (+5%, 130 Myr)", "C1"), ("OGSM (+11%, 130 Myr)", "C3")]:
        tr = em["trajectories"][lbl]
        m = np.array(tr["tau_Myr"]) <= 200
        axes[2].plot(np.array(tr["tau_Myr"])[m], np.array(tr["N_dy"])[m], color=col, lw=1.4, label=lbl)
    axes[2].errorbar([75.0], [372.0], xerr=[3.0], yerr=[8.4], fmt="gs", ms=6, capsize=3, label="de Winter+2020 (372±8.4)")
    axes[2].set_xlabel("Lookback time (Myr)"); axes[2].set_ylabel("Solar days per year")
    axes[2].set_title("Days/year across Mesozoic–Cenozoic"); axes[2].set_xlim(0, 200); axes[2].set_ylim(290, 395)
    axes[2].legend(fontsize=7.5)
    fig.tight_layout(); fig.savefig(os.path.join(here, "fig2_earth_prem_rotation.png"), dpi=160); plt.close(fig)

    # Fig 3: Regime 2 EBM hysteresis (Method B drops) & Actual PhanDA GMST + valid non-runaway domain
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.2))
    hw = np.array(ebm["hysteresis_classic_850"]["warm_branch"])
    hc = np.array(ebm["hysteresis_classic_850"]["cold_branch"])
    axes[0].plot(hw[:, 0], hw[:, 1], "C3-", lw=1.8, label="Cooling branch (CO$_2$=850 ppm)")
    axes[0].plot(hc[:, 0], hc[:, 1], "C0--", lw=1.6, label="Warming branch (CO$_2$=850 ppm)")
    r2 = ebm["regime2_snowball"]
    axes[0].axvline(r2["EGSM (+4%, 73 Myr)"]["S_post_over_pre_methodB"], color="C0", ls=":", label="EGSM +4% (Method B)")
    axes[0].axvline(r2["Banik min (+5%, 130 Myr)"]["S_post_over_pre_methodB"], color="C1", ls=":", label="+5% (Method B)")
    axes[0].axvline(r2["OGSM (+11%, 130 Myr)"]["S_post_over_pre_methodB"], color="C3", ls=":", label="OGSM +11% (Method B)")
    axes[0].set_xlabel(r"$S_{\rm post} / S_{\rm pre}$"); axes[0].set_ylabel("GMST (°C)")
    axes[0].set_title("Regime 2: Snowball hysteresis (classic $B=2.09$)")
    axes[0].set_xlim(0.40, 1.48); axes[0].legend(fontsize=7.5)

    cp = ebm["curves_plot"]
    ag = np.array(cp["ages_Ma"]); m = ag <= 200
    axes[1].fill_between(ag[m], np.array(cp["GMST_16"])[m], np.array(cp["GMST_84"])[m], color="gray", alpha=0.30, label="PhanDA 16–84%")
    axes[1].plot(ag[m], np.array(cp["GMST_50"])[m], "k-", lw=1.5, label="PhanDA median")
    axes[1].plot(ag[m], np.array(cp["Null"])[m], "g--", lw=1.4, label="EBM Null (const $G$)")
    axes[1].fill_between(ag[m], np.array(cp["Null_minus_1pct_nonrunaway"])[m],
                         np.array(cp["Null_plus_1pct_nonrunaway"])[m],
                         color="C0", alpha=0.22, label=r"Valid EBM band ($|\Delta G/G|\leq 1\%$, $S\leq 1.09S_0$)")
    axes[1].axvline(73.0, color="C0", ls=":", lw=1.0)
    axes[1].axvline(130.0, color="C3", ls=":", lw=1.0)
    axes[1].text(102, 41.5, "EGSM/+5%/OGSM:\n$S_{\\rm pre}/S_{\\rm std}=1.39$–$2.32$\n(>1.10 runaway; excluded\nfrom Gaussian $\\chi^2$)",
                 fontsize=7.5, bbox=dict(boxstyle="round,pad=0.3", fc="mistyrose", ec="C3", alpha=0.9))
    axes[1].set_xlabel("Lookback time (Myr)"); axes[1].set_ylabel("GMST (°C)")
    axes[1].set_title(r"Actual PhanDA GMST vs valid EBM domain")
    axes[1].set_ylim(5, 52); axes[1].legend(fontsize=7.2, loc="lower right")
    fig.tight_layout(); fig.savefig(os.path.join(here, "fig3_paleoclimate_ebm.png"), dpi=160); plt.close(fig)

    # Fig 4: 2D exclusion map (Sun Method B + Earth ecc-clock ONLY; NO climate in chi^2!)
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4))
    X, Y = np.meshgrid(dg_grid * 100, ts_grid)
    for ax, Z_dc, title in [
        (axes[0], dc_joint_fid_2d, r"Fiducial Joint ($\sqrt{\Delta\chi^2}$: Method B Sun + $p_{\rm ecc}$ Rot)"),
        (axes[1], dc_joint_g4_2d, r"Phenom. $G^4$ Sensitivity Floor (No Climate in $\chi^2$)"),
    ]:
        sig = np.sqrt(np.maximum(0.0, Z_dc))
        cf = ax.contourf(X, Y, np.clip(sig, 0, 12), levels=np.linspace(0, 12, 25), cmap="viridis_r")
        cs = ax.contour(X, Y, sig, levels=[2, 3, 5, 8], colors=["white", "yellow", "orange", "red"], linewidths=1.3)
        ax.clabel(cs, fmt="%d$\\sigma$", fontsize=8)
        ax.axvspan(-2.5, 4.8, color="cyan", alpha=0.12, label="Lamine+25 CMB+BAO+BBN 95%")
        ax.plot([4.0], [73.0], "r*", ms=11, label="EGSM (+4%, 73 Myr)")
        ax.plot([5.0, 5.0], [130.0, 150.0], "mo", ms=6, label="+5%, 130–150 Myr")
        ax.plot([11.0], [130.0], "rD", ms=7, label="OGSM (+11%, 130 Myr)")
        ax.set_xlabel(r"$\Delta G / G_0$ (%)"); ax.set_ylabel(r"$t_{\rm step}$ (Myr)")
        ax.set_title(title); fig.colorbar(cf, ax=ax, label=r"$\sigma$")
        ax.legend(fontsize=7, loc="lower right")
    fig.tight_layout(); fig.savefig(os.path.join(here, "fig4_joint_exclusion_plane.png"), dpi=160); plt.close(fig)


if __name__ == "__main__":
    run_all()

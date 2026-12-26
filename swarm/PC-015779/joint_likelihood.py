#!/usr/bin/env python3
"""
Joint Solar + Terrestrial Statistical Likelihood & Exclusion Synthesis
for a recent step in Newton's constant G (PC-015779).

Combines the three self-consistent physics modules:
  1) solar_results.json       (1D Henyey OPAL+Saha+MLT Sun & helioseismic age)
  2) earth_moon_results.json  (PREM elastic/fluid Earth I(G) & tidal/rotation fit)
  3) paleoclimate_results.json (1D Budyko-Sellers EBM & PhanDA 85-stage fit)

Computes BOTH fiducial and ultra-conservative ("adversarial defense")
joint delta-chi^2 and exclusion significances across (dG/G0, t_step),
including:
  - EGSM (+4% at 73 Myr, Ruchika et al. 2024)
  - Banik min (+5% at 130 Myr, Banik et al. 2025)
  - PR25 (+5% at 150 Myr, Perivolaropoulos & Ruchika 2025/2026)
  - OGSM (+11% at 130 Myr, Marra & Perivolaropoulos 2021)
Generates summary JSON/CSV tables and 4 publication-quality figures.
"""
import json
import math
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import chi2 as chi2_dist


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

    # PDG scale factor for Earth cyclostratigraphy (null chi2_2bQ / dof, dof = 7 - 2 = 5)
    chi2_null_2b = em["fit_table"]["Null (const G)"]["SI_2binQ"]["chi2_total"]
    dof_2b = max(1, 7 - 2)
    pdg_scale_rot = max(1.0, chi2_null_2b / dof_2b)
    print(f"Earth 2-bin-Q null chi2 = {chi2_null_2b:.2f} (dof={dof_2b}), PDG variance scale = {pdg_scale_rot:.2f}")

    # Extra diagnostic: exact de Winter+2020 75 Ma dchi2 at q_late=0 (implied by SI_2binQ - SI_2binQ_dw72)
    # and at q_late=1 (SI_constQ). Saved per benchmark below.

    # Helper: maximally-correlated (N_eff=1) single-degree-of-freedom paleoclimate dchi2
    # Comparing mean T_pre(0..200 Ma) shift against mean stage uncertainty sigma_tot!
    ages_p = df_p["AverageAge"].values
    T_obs_p = df_p["GMST_50"].values
    T_sig_p = 0.5 * (df_p["GMST_84"].values - df_p["GMST_16"].values)
    co2_50 = df_p["CO2_50"].values
    co2_16 = df_p["CO2_16"].values
    co2_84 = df_p["CO2_84"].values
    dF_sig = 0.5 * (5.35 * np.log(co2_84 / 280.0) - 5.35 * np.log(co2_16 / 280.0))

    def phanda_neff1_dchi2(dg, ts, g_exp, B_val, sigma_sys_emp, max_age=200.0):
        """
        Ultra-conservative maximally-temporally-correlated climate test (N_eff = 1!):
        Even if ALL PhanDA stages share 100% correlated temperature/CO2 bias,
        a step jump in insolation shifts pre-step GMST by dT_jump ~ (S_pre/S_0 - 1)*Q0*(1-alpha)/B.
        Divided by the single-stage total uncertainty (including empirical scatter ~7.65 C + CO2 unc).
        """
        if dg <= 0.0:
            return 0.0, 0.0
        pre = (ages_p > ts) & (ages_p <= max_age)
        if not np.any(pre):
            pre = ages_p > ts
        S_std = 1.0 / (1.0 + 0.38 * ages_p[pre] / 4567.3)
        S_fac = (1.0 + dg) ** (g_exp + 2.0)
        dASR = (1361.0 / 4.0) * 0.70 * S_std * (S_fac - 1.0)
        dT_jump = float(np.mean(dASR)) / B_val
        sig_stage = float(np.mean(np.sqrt(T_sig_p[pre]**2 + (dF_sig[pre] / B_val)**2 + sigma_sys_emp**2)))
        # Even subtract the null residual (~0 C calibrated) conservatively; use dT_jump / sig_stage!
        return (dT_jump / sig_stage) ** 2, dT_jump

    # Assemble complete benchmark matrix
    summary = {}
    print("\n=== BENCHMARK EXCLUSION SUMMARY (delta-chi^2 and 1-dof Gaussian sigma) ===")
    for label, dg, ts in benchmarks:
        sA = sol["benchmarks_methodA_fixed"][label]
        sB = sol["benchmarks_methodB_recal"][label]
        er = em["fit_table"][label]
        pc = ebm["regime1"][label]

        # Solar tiers
        # Tier 1: Method A (fixed SSM comp), Dziembowski (1999) sigma=0.11 Gyr
        dc_sol_A_dz = (sA["dt_seis_r02_Gyr"] / 0.11) ** 2 if dg != 0 else 0.0
        # Tier 2: Method A with Betrisey et al. (2024) 0.30 Gyr systematic floor
        dc_sol_A_betr = (sA["dt_seis_r02_Gyr"] / 0.30) ** 2 if dg != 0 else 0.0
        # Tier 3: Method B (full Y0, alpha_MLT recalibration!) -> Y_s + r_cz + age(0.30 Gyr)
        dc_sol_B_Ys = sB["chi2_Ys_helio"] if dg != 0 else 0.0
        dc_sol_B_rcz = sB["chi2_rcz_helio"] if dg != 0 else 0.0
        dc_sol_B_age30 = sB["chi2_age_BetrSys"] if dg != 0 else 0.0
        dc_sol_B_tot = dc_sol_B_Ys + dc_sol_B_rcz + dc_sol_B_age30
        # Tier 4 (ultra-conservative lower bound): G^4 scaling on Method A + 0.30 Gyr + 0.05 Gyr CAI gap
        dt_g4 = max(0.0, 4.5673 * ((1.0 + dg) ** 4.0 - 1.0) - 0.05) if dg > 0 else 4.5673 * ((1.0 + dg) ** 4.0 - 1.0)
        dc_sol_G4_cons = (dt_g4 / 0.30) ** 2 if dg != 0 else 0.0

        # Earth tiers
        dc_rot_SI_2b = max(0.0, er["SI_2binQ"]["dchi2"])
        dc_rot_SI_2b_pdg = dc_rot_SI_2b / pdg_scale_rot
        dc_rot_ecc_2b = max(0.0, er["ecc_2binQ"]["dchi2"])
        dc_rot_ecc_2b_dw72 = max(0.0, er["ecc_2binQ_dw72"]["dchi2"])
        dc_rot_SI_2b_dw72 = max(0.0, er["SI_2binQ_dw72"]["dchi2"])
        dc_rot_SI_2b_dw78 = max(0.0, er["SI_2binQ_dw78"]["dchi2"])
        dc_rot_dw75_only = max(0.0, er["SI_constQ"]["dchi2_dw"])
        dc_rot_dw72_only = max(0.0, er["SI_dw72"]["dchi2_dw"])

        # Paleoclimate tiers (Regime 1: fixed present L_sun = 1)
        dc_cli_fid_all = max(0.0, pc["fid_gammaL"]["dchi2_all"])
        dc_cli_fid_200 = max(0.0, pc["fid_gammaL"]["dchi2_200"])
        dc_cli_cls_g4_200 = max(0.0, pc["classic_B209_G4"]["dchi2_200"])
        dc_cli_neff1_gL, dT_neff1_gL = phanda_neff1_dchi2(
            dg, ts, gamma_L, ebm["calibrated_ebm"]["B"], ebm["calibrated_ebm"]["sigma_sys_emp_C"]
        )
        dc_cli_neff1_G4, dT_neff1_G4 = phanda_neff1_dchi2(
            dg, ts, 4.0, 2.09, ebm["calibrated_ebm"]["sigma_sys_emp_C"]
        )

        # Combined scores (3 independent sectors: Sun + Earth-Moon + Paleoclimate)
        # Fiducial self-consistent (Solar Method A Betrisey-0.30Gyr + Earth SI-2binQ PDG-scaled + EBM Neff=1 calibrated gamma_L)
        dc_joint_fid = dc_sol_A_betr + dc_rot_SI_2b_pdg + dc_cli_neff1_gL
        # Recalibrated Sun joint (Solar Method B Y_s+r_cz+age + Earth SI-2binQ PDG-scaled + EBM Neff=1 gamma_L)
        dc_joint_recal = dc_sol_B_tot + dc_rot_SI_2b_pdg + dc_cli_neff1_gL
        # Ultra-conservative "adversarial escape-hatch" bound:
        # (Solar G^4 + 0.30 Gyr + 0.05 Gyr gap) + (Earth 405-kyr 2binQ + dw@72Ma) + (EBM B=2.09, G^4, Neff=1)
        dc_joint_ultra_cons = dc_sol_G4_cons + dc_rot_ecc_2b_dw72 + dc_cli_neff1_G4

        # Uncorrelated full-dataset score (for reference only, noting possible temporal correlation)
        dc_joint_uncorr = dc_sol_A_dz + dc_rot_SI_2b + dc_cli_fid_200

        summary[label] = {
            "dG_G": dg, "t_step_Myr": ts,
            "solar": {
                "A_dt_seis_r02_Gyr": sA["dt_seis_r02_Gyr"],
                "A_dt_seis_Xc_Gyr": sA["dt_seis_Xc_Gyr"],
                "A_dchi2_Dziemb_0.11": dc_sol_A_dz,
                "A_dchi2_Betrisey_0.30": dc_sol_A_betr,
                "A_sigma_Betrisey": sigma_from_dchi2(dc_sol_A_betr),
                "B_Y0_recal": sB["Y_0"], "B_dYs": sB["dY_s"], "B_dr_cz": sB["dr_cz"],
                "B_dt_seis_r02_Gyr": sB["dt_seis_r02_Gyr"],
                "B_dchi2_Ys": dc_sol_B_Ys, "B_dchi2_rcz": dc_sol_B_rcz,
                "B_dchi2_age30": dc_sol_B_age30, "B_dchi2_Ys_plus_age30": dc_sol_B_Ys + dc_sol_B_age30,
                "B_sigma_Ys_plus_age30": sigma_from_dchi2(dc_sol_B_Ys + dc_sol_B_age30),
                "B_dchi2_total": dc_sol_B_tot,
                "B_sigma_total": sigma_from_dchi2(dc_sol_B_tot),
                "G4_cons_dt_Gyr": dt_g4, "G4_cons_dchi2": dc_sol_G4_cons,
                "G4_cons_sigma": sigma_from_dchi2(dc_sol_G4_cons),
                "L_pre_over_L0_A": sA["L_pre_step"], "L_imm_post_A": sA["L_imm_post"],
                "L_min_post_A": sA.get("L_min_post", sA["L_imm_post"]),
                "t_Lmin_post_Myr_A": sA.get("t_Lmin_post_Myr", 0.0),
                "L_end_A": sA["L_over_Lsun"],
                "L_pre_over_L0_B": sB["L_pre_step"], "L_imm_post_B": sB["L_imm_post"],
                "L_min_post_B": sB.get("L_min_post", sB["L_imm_post"]),
                "below_BBN_Yp_B": sB.get("below_BBN_Yp", bool(sB["Y_0"] < 0.245)),
            },
            "earth_moon": {
                "N_dy_jump_pct_BM3": em["benchmark_jumps"][label]["fluid_BM3_E2"]["N_dy_forward_jump_pct"],
                "N_dy_jump_pct_elastic": em["benchmark_jumps"][label]["elastic_E1"]["N_dy_forward_jump_pct"],
                "SI_2binQ_dchi2": dc_rot_SI_2b,
                "SI_2binQ_PDG_dchi2": dc_rot_SI_2b_pdg,
                "SI_2binQ_PDG_sigma": sigma_from_dchi2(dc_rot_SI_2b_pdg),
                "SI_2binQ_dw72_dchi2": dc_rot_SI_2b_dw72,
                "SI_2binQ_dw78_dchi2": dc_rot_SI_2b_dw78,
                "ecc_2binQ_dchi2": dc_rot_ecc_2b,
                "ecc_2binQ_dw72_dchi2": dc_rot_ecc_2b_dw72,
                "ecc_2binQ_dw72_sigma": sigma_from_dchi2(dc_rot_ecc_2b_dw72),
                "deWinter_75Ma_dchi2": dc_rot_dw75_only,
                "deWinter_72Ma_dchi2": dc_rot_dw72_only,
            },
            "paleoclimate": {
                "S_pre_over_std_gammaL": pc["fid_gammaL"]["S_pre_over_std"],
                "T_pre_C_gammaL": pc["fid_gammaL"]["T_pre_next_stage_C"],
                "dchi2_fid_all": dc_cli_fid_all, "dchi2_fid_200": dc_cli_fid_200,
                "dchi2_cls_G4_200": dc_cli_cls_g4_200,
                "neff1_gammaL_dT_C": dT_neff1_gL, "neff1_gammaL_dchi2": dc_cli_neff1_gL,
                "neff1_gammaL_sigma": sigma_from_dchi2(dc_cli_neff1_gL),
                "neff1_G4_B209_dT_C": dT_neff1_G4, "neff1_G4_B209_dchi2": dc_cli_neff1_G4,
                "neff1_G4_B209_sigma": sigma_from_dchi2(dc_cli_neff1_G4),
                "co2_cancel_ppm_gammaL": pc["fid_gammaL"]["co2_cancel_ppm"],
            },
            "joint": {
                "fiducial_dchi2": dc_joint_fid, "fiducial_sigma_1dof": sigma_from_dchi2(dc_joint_fid),
                "recal_dchi2": dc_joint_recal, "recal_sigma_1dof": sigma_from_dchi2(dc_joint_recal),
                "ultra_cons_dchi2": dc_joint_ultra_cons, "ultra_cons_sigma_1dof": sigma_from_dchi2(dc_joint_ultra_cons),
                "uncorr_ref_dchi2": dc_joint_uncorr, "uncorr_ref_sigma_1dof": sigma_from_dchi2(dc_joint_uncorr),
            }
        }
        print(f"  {label:24s} | Sol(A,0.3): {sigma_from_dchi2(dc_sol_A_betr):5.2f}s | Sol(B): {sigma_from_dchi2(dc_sol_B_tot):5.2f}s | Sol(G4c): {sigma_from_dchi2(dc_sol_G4_cons):5.2f}s | "
              f"Rot(SI,PDG): {sigma_from_dchi2(dc_rot_SI_2b_pdg):5.2f}s | Rot(ecc,72): {sigma_from_dchi2(dc_rot_ecc_2b_dw72):5.2f}s | "
              f"Cli(Neff1,gL): {sigma_from_dchi2(dc_cli_neff1_gL):5.2f}s | Cli(Neff1,G4): {sigma_from_dchi2(dc_cli_neff1_G4):5.2f}s | "
              f"JOINT fid={sigma_from_dchi2(dc_joint_fid):5.2f}s  ultra_cons={sigma_from_dchi2(dc_joint_ultra_cons):5.2f}s")

    # 2D exclusion map (on common grid dg_grid x ts_grid, using 2-bin free Q consistent with benchmark table!)
    import sys as _sys
    _sys.path.insert(0, here)
    import earth_moon_model as _emm
    dg_grid = np.round(np.linspace(-0.04, 0.14, 19), 4)
    ts_grid = np.array([20, 40, 55, 65, 73, 85, 100, 120, 130, 150, 175, 200, 250, 300], dtype=float)
    aR_bm3 = em["fluid_bm3_E2b"]["alpha_R"]
    aI_bm3 = em["fluid_bm3_E2b"]["alpha_I"]

    # Interpolate solar scan onto dg_grid using recalibrated Method B dt_seis (strictly monotonic;
    # avoids Method A's X_c=0 subgiant turnaround artifact at dG/G >= +0.09!)
    s_dg = np.array([r["dG_G"] for r in sol["scan_dG"]])
    s_dt = np.array([r["B_dt_seis_r02_Gyr"] for r in sol["scan_dG"]])
    dt_interp = np.interp(dg_grid, s_dg, s_dt)
    dc_sol_2d = np.tile((dt_interp / 0.30) ** 2, (len(ts_grid), 1))
    # Ultra-conservative solar G^4 2D
    dt_g4_1d = np.where(dg_grid > 0, np.maximum(0.0, 4.5673 * ((1.0 + dg_grid) ** 4.0 - 1.0) - 0.05),
                        4.5673 * ((1.0 + dg_grid) ** 4.0 - 1.0))
    dc_sol_g4_2d = np.tile((dt_g4_1d / 0.30) ** 2, (len(ts_grid), 1))

    # Earth-Moon 2D with 2-bin free non-negative Q (q_late on [0,250] Ma, q_early on [250,520] Ma)
    # Matching the benchmark table exactly! (Uses compact grid search + 250 RK4 steps, verified vs table.)
    cyclo_sc = df_rot[(df_rot["observable_type"] == "p_arcsec_yr") & (df_rot["age_Ma"] > 0.0)
                      & (df_rot["age_Ma"] <= 600.0) & (df_rot["dataset"] != "Lucaogou(a)")]
    c_ages = cyclo_sc["age_Ma"].values
    c_vals = cyclo_sc["value"].values
    c_errs = cyclo_sc["err_plus"].values
    q_l_g = [0.0, 0.15, 0.35, 0.6, 1.0, 1.5, 2.5]
    q_e_g = [0.0, 0.15, 0.30, 0.50, 0.80]

    from scipy.optimize import minimize as _minimize
    def best_2binQ(dg, ts, dw_age=75.0, pk="p_SI"):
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
        res = _minimize(lambda p: obj(p[0], p[1]), x0=list(best_q),
                        bounds=[(0.0, 5.0), (0.0, 3.0)], method="L-BFGS-B",
                        options={"maxiter": 15, "ftol": 1e-4})
        return float(min(best_val, res.fun))

    null_2b_si = best_2binQ(0.0, 0.0, 75.0, "p_SI")
    null_2b_ec72 = best_2binQ(0.0, 0.0, 72.0, "p_ecc")
    dc_rot_2d = np.zeros((len(ts_grid), len(dg_grid)))
    dc_rot_ecc_2d = np.zeros((len(ts_grid), len(dg_grid)))
    print("Computing 2D Earth-Moon 2-bin-Q exclusion grid (14 x 19)...")
    for i, ts in enumerate(ts_grid):
        for j, dg in enumerate(dg_grid):
            if dg == 0.0:
                continue
            dc_rot_2d[i, j] = max(0.0, best_2binQ(dg, ts, 75.0, "p_SI") - null_2b_si) / pdg_scale_rot
            dc_rot_ecc_2d[i, j] = max(0.0, best_2binQ(dg, ts, 72.0, "p_ecc") - null_2b_ec72)
    print("  2D 2-bin-Q grid done (null_si=%.2f, null_ec72=%.2f)" % (null_2b_si, null_2b_ec72))

    # Paleoclimate 2D (Neff=1 calibrated gamma_L and ultra-conservative G^4 B=2.09)
    dc_cli_2d = np.zeros((len(ts_grid), len(dg_grid)))
    dc_cli_g4_2d = np.zeros((len(ts_grid), len(dg_grid)))
    for i, ts in enumerate(ts_grid):
        for j, dg in enumerate(dg_grid):
            dc_cli_2d[i, j], _ = phanda_neff1_dchi2(float(dg), float(ts), gamma_L, ebm["calibrated_ebm"]["B"], ebm["calibrated_ebm"]["sigma_sys_emp_C"])
            dc_cli_g4_2d[i, j], _ = phanda_neff1_dchi2(float(dg), float(ts), 4.0, 2.09, ebm["calibrated_ebm"]["sigma_sys_emp_C"])

    dc_joint_fid_2d = dc_sol_2d + dc_rot_2d + dc_cli_2d
    dc_joint_cons_2d = dc_sol_g4_2d + dc_rot_ecc_2d + dc_cli_g4_2d

    # Compute 2-sigma, 3-sigma, 5-sigma upper bounds on |dG/G| at t_step = 73, 130, 150 Myr
    bounds_table = {}
    for ts_target in [73.0, 130.0, 150.0]:
        i_t = int(np.argmin(np.abs(ts_grid - ts_target)))
        pos = dg_grid >= 0.0
        neg = dg_grid <= 0.0
        dg_p = dg_grid[pos]
        sig_fid_p = np.sqrt(dc_joint_fid_2d[i_t, pos])
        sig_cons_p = np.sqrt(dc_joint_cons_2d[i_t, pos])
        bounds_table[f"{int(ts_target)}Myr"] = {
            "fiducial_2sig_upper": float(np.interp(2.0, sig_fid_p, dg_p)) if sig_fid_p.max() >= 2.0 else None,
            "fiducial_3sig_upper": float(np.interp(3.0, sig_fid_p, dg_p)) if sig_fid_p.max() >= 3.0 else None,
            "fiducial_5sig_upper": float(np.interp(5.0, sig_fid_p, dg_p)) if sig_fid_p.max() >= 5.0 else None,
            "ultra_cons_2sig_upper": float(np.interp(2.0, sig_cons_p, dg_p)) if sig_cons_p.max() >= 2.0 else None,
            "ultra_cons_3sig_upper": float(np.interp(3.0, sig_cons_p, dg_p)) if sig_cons_p.max() >= 3.0 else None,
            "ultra_cons_5sig_upper": float(np.interp(5.0, sig_cons_p, dg_p)) if sig_cons_p.max() >= 5.0 else None,
        }
    print("\n95% (2sig), 3sig, 5sig upper limits on positive dG/G0:")
    fmtb = lambda x: f"{x:.4f}" if x is not None else ">0.14"
    for k, v in bounds_table.items():
        print(f"  {k}: fid(2/3/5sig)={fmtb(v['fiducial_2sig_upper'])}/{fmtb(v['fiducial_3sig_upper'])}/{fmtb(v['fiducial_5sig_upper'])}  "
              f"ultra_cons(2/3/5sig)={fmtb(v['ultra_cons_2sig_upper'])}/{fmtb(v['ultra_cons_3sig_upper'])}/{fmtb(v['ultra_cons_5sig_upper'])}")

    # Save joint JSON
    joint_out = {
        "pdg_scale_rot": pdg_scale_rot,
        "chi2_null_rot_2binQ": chi2_null_2b,
        "scan_2d_rot_model": "2binQ (q_late on [0,250] Ma, q_early on [250,520] Ma >= 0); SI PDG-scaled for fiducial, ecc+dw72 unscaled for ultra_cons (matches benchmark table!)",
        "benchmarks": summary,
        "upper_bounds_dG_G": bounds_table,
        "scan_2d": {
            "dg_grid": dg_grid.tolist(),
            "ts_grid": ts_grid.tolist(),
            "dc_sol_2d": dc_sol_2d.tolist(),
            "dc_rot_SI_2b_pdg_2d": dc_rot_2d.tolist(),
            "dc_rot_ecc_2b_dw72_2d": dc_rot_ecc_2d.tolist(),
            "dc_cli_neff1_gL_2d": dc_cli_2d.tolist(),
            "dc_joint_fid_2d": dc_joint_fid_2d.tolist(),
            "dc_joint_cons_2d": dc_joint_cons_2d.tolist(),
        },
        "external_context_not_in_chi2": {
            "Lamine_2025_PR4_DESI_BBN_95CL": [-0.025, 0.048],
            "Sakstein_Desmond_2026_red_dwarfs": {"EGSM": 3.1, "OGSM": 4.0, "EGSM_noJ2343": 2.45, "OGSM_noJ2343": 1.90},
        },
    }
    with open(os.path.join(out_dir, "joint_results.json"), "w") as f:
        json.dump(joint_out, f, indent=2)

    # Save clean figures in submission/PC-015779/
    make_figures(here, sol, em, ebm, df_rot, df_p, dg_grid, ts_grid,
                 dc_sol_2d, dc_rot_2d, dc_cli_2d, dc_joint_fid_2d, dc_joint_cons_2d)
    print("Generated all 4 figures and outputs/joint_results.json")


def make_figures(here, sol, em, ebm, df_rot, df_p, dg_grid, ts_grid,
                 dc_sol_2d, dc_rot_2d, dc_cli_2d, dc_joint_fid_2d, dc_joint_cons_2d):
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: Solar interior vs Model S, L(t) step relaxation, helioseismic age & Method B recalibration
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    ms = pd.read_csv(os.path.join(here, "data", "modelS_ref.csv")).sort_values("r_over_R")
    prof = sol["ssm_profile_sample"]
    cs_ms = np.sqrt(ms["Gamma1"].values * ms["P_cgs"].values / ms["rho_cgs"].values)
    axes[0].plot(ms["r_over_R"], cs_ms / 1e7, "k-", lw=1.8, label="Model S (JCD+1996)")
    axes[0].plot(prof["r_over_R"], np.array(prof["c_s_cgs"]) / 1e7, "r--", lw=1.4, label="This work (OPAL+Saha)")
    axes[0].set_xlabel(r"$r/R_\odot$"); axes[0].set_ylabel(r"Sound speed $c_s$ ($10^7$ cm/s)")
    axes[0].set_title(f"SSM vs Model S (RMS {100*sol['ssm_calibration']['vs_ModelS_rms_cs']:.2f}%)")
    axes[0].legend(fontsize=8)

    for lbl, col in [("Null (const G)", "k"), ("EGSM (+4%, 73 Myr)", "C0"), ("Banik min (+5%, 130 Myr)", "C1"), ("OGSM (+11%, 130 Myr)", "C3")]:
        hh = sol["step_histories"][lbl]
        tt = np.array([(r["t_Gyr"] - 4.5673) * 1000.0 for r in hh])
        LL = np.array([r["L_over_Lsun"] for r in hh])
        m = tt >= -220
        axes[1].plot(tt[m], LL[m], color=col, lw=1.5, label=lbl)
    axes[1].set_xlabel(r"Lookback time $t - t_\odot$ (Myr)"); axes[1].set_ylabel(r"$L/L_\odot$")
    axes[1].set_title(r"Solar luminosity across $G$-step (incl. $-T\,ds/dt$)")
    axes[1].legend(fontsize=7.5)

    sd = sol["scan_dG"]
    dgs = np.array([r["dG_G"] * 100 for r in sd])
    axes[2].plot(dgs, [r["A_dt_seis_r02_Gyr"] for r in sd], "C3-o", ms=3.5, label=r"Method A: $\Delta t_{\rm seis}$ ($r_{02}$; $X_c=0$ at $\geq 9\%$)")
    axes[2].plot(dgs, [r["A_dt_seis_Xc_Gyr"] for r in sd], "C1--", label=r"Method A: $\Delta t_{\rm seis}$ ($X_c$)")
    axes[2].plot(dgs, [r["B_dt_seis_r02_Gyr"] for r in sd], "C0-s", ms=3.0, label=r"Method B (recal. $Y_0,\alpha$): $\Delta t_{\rm seis}$")
    axes[2].axhspan(-0.30, 0.30, color="gray", alpha=0.2, label=r"$\pm 0.30$ Gyr (Bétrisey+24 bias)")
    axes[2].axhline(0, color="k", lw=0.7)
    axes[2].set_xlabel(r"$\Delta G / G_0$ (%)"); axes[2].set_ylabel(r"Helioseismic age offset $\Delta t_{\rm seis}$ (Gyr)")
    axes[2].set_title("Helioseismic age offset vs $\\Delta G/G_0$")
    axes[2].legend(fontsize=7.5)
    fig.tight_layout(); fig.savefig(os.path.join(here, "fig1_solar_gstep.png"), dpi=160); plt.close(fig)

    # Fig 2: Earth PREM R(G), I(G) & Phanerozoic rotation curves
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

    for lbl, col in [("Null (const G)", "k"), ("EGSM (+4%, 73 Myr)", "C0"), ("Banik min (+5%, 130 Myr)", "C1"), ("OGSM (+11%, 130 Myr)", "C3")]:
        tr = em["trajectories"][lbl]
        axes[1].plot(tr["tau_Myr"], tr["p_SI"], color=col, lw=1.4, label=lbl)
    cy = df_rot[(df_rot["observable_type"] == "p_arcsec_yr") & (df_rot["age_Ma"] <= 550) & (df_rot["dataset"] != "Lucaogou(a)")]
    axes[1].errorbar(cy["age_Ma"], cy["value"], yerr=cy["err_plus"], fmt="ko", ms=4, capsize=2, label="Cyclostratigraphy (1$\\sigma$)")
    axes[1].set_xlabel("Lookback time (Myr)"); axes[1].set_ylabel(r"Axial precession $p_{\rm SI}$ (arcsec/yr)")
    axes[1].set_title(r"Precession $p_{\rm SI}$ (SI-yr anchor) vs data"); axes[1].set_ylim(48, 100)
    axes[1].legend(fontsize=7.2)

    for lbl, col in [("Null (const G)", "k"), ("EGSM (+4%, 73 Myr)", "C0"), ("Banik min (+5%, 130 Myr)", "C1"), ("OGSM (+11%, 130 Myr)", "C3")]:
        tr = em["trajectories"][lbl]
        m = np.array(tr["tau_Myr"]) <= 200
        axes[2].plot(np.array(tr["tau_Myr"])[m], np.array(tr["N_dy"])[m], color=col, lw=1.4, label=lbl)
    axes[2].errorbar([75.0], [372.0], xerr=[3.0], yerr=[8.4], fmt="gs", ms=6, capsize=3, label="de Winter+2020 (372±8.4)")
    axes[2].set_xlabel("Lookback time (Myr)"); axes[2].set_ylabel("Solar days per year")
    axes[2].set_title("Days/year across Mesozoic–Cenozoic"); axes[2].set_xlim(0, 200); axes[2].set_ylim(290, 395)
    axes[2].legend(fontsize=7.5)
    fig.tight_layout(); fig.savefig(os.path.join(here, "fig2_earth_prem_rotation.png"), dpi=160); plt.close(fig)

    # Fig 3: EBM hysteresis & PhanDA GMST fit
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.2))
    hw = np.array(ebm["hysteresis_classic_850"]["warm_branch"])
    hc = np.array(ebm["hysteresis_classic_850"]["cold_branch"])
    axes[0].plot(hw[:, 0], hw[:, 1], "C3-", lw=1.8, label="Cooling branch (CO$_2$=850 ppm)")
    axes[0].plot(hc[:, 0], hc[:, 1], "C0--", lw=1.6, label="Warming branch (CO$_2$=850 ppm)")
    axes[0].axvline(1.04 ** -(sol["gamma_L_calibrated"] + 2.0), color="C0", ls=":", label="EGSM +4% post-step")
    axes[0].axvline(1.05 ** -(sol["gamma_L_calibrated"] + 2.0), color="C1", ls=":", label="+5% post-step")
    axes[0].axvline(1.11 ** -(sol["gamma_L_calibrated"] + 2.0), color="C3", ls=":", label="OGSM +11% post-step")
    axes[0].set_xlabel(r"$S / S_{\rm pre}$"); axes[0].set_ylabel("GMST (°C)")
    axes[0].set_title("Budyko-Sellers hysteresis (classic $B=2.09$)")
    axes[0].set_xlim(0.42, 1.48); axes[0].legend(fontsize=7.5)

    cp = ebm["curves_plot"]
    ag = np.array(cp["ages_Ma"]); m = ag <= 200
    axes[1].fill_between(ag[m], np.array(cp["GMST_16"])[m], np.array(cp["GMST_84"])[m], color="gray", alpha=0.3, label="PhanDA 16–84%")
    axes[1].plot(ag[m], np.array(cp["GMST_50"])[m], "k-", lw=1.4, label="PhanDA median")
    axes[1].plot(ag[m], np.array(cp["Null"])[m], "g--", lw=1.3, label="EBM Null (const $G$)")
    axes[1].plot(ag[m], np.array(cp["EGSM_73"])[m], "C0-", lw=1.4, label="EGSM (+4%, 73 Myr)")
    axes[1].plot(ag[m], np.array(cp["Banik_5_130"])[m], "C1-", lw=1.4, label="+5%, 130 Myr")
    axes[1].plot(ag[m], np.array(cp["OGSM_11_130"])[m], "C3-", lw=1.4, label="OGSM (+11%, 130 Myr)")
    axes[1].set_xlabel("Lookback time (Myr)"); axes[1].set_ylabel("GMST (°C)")
    axes[1].set_title("Regime 1: PhanDA vs $G$-step ($L(0)=L_\\odot$)")
    y_hi = max(220.0, float(np.max(np.array(cp["OGSM_11_130"])[m])) * 1.08)
    axes[1].set_ylim(0, y_hi); axes[1].legend(fontsize=7.5)
    fig.tight_layout(); fig.savefig(os.path.join(here, "fig3_paleoclimate_ebm.png"), dpi=160); plt.close(fig)

    # Fig 4: 2D exclusion map (dG/G0, t_step)
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4))
    X, Y = np.meshgrid(dg_grid * 100, ts_grid)
    for ax, Z_dc, title in [
        (axes[0], dc_joint_fid_2d, r"Joint Fiducial ($\sqrt{\Delta\chi^2}$: Sun+Rot+Climate)"),
        (axes[1], dc_joint_cons_2d, r"Ultra-Conservative Lower Bound ($\sqrt{\Delta\chi^2}$)"),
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

#!/usr/bin/env python3
"""
Joint Solar + Terrestrial Statistical Likelihood & Exclusion Synthesis
for a recent step in Newton's constant G (PC-015779).

Combines the self-consistent physics modules against REAL observational datasets:
  1) helioseismic_modes_results.json + solar_results.json
       (1D Henyey OPAL+Saha+MLT Sun recalibrated to L_sun, R_sun to <=0.1%;
        exact 4th-order Dziembowski adiabatic l=0,2 eigenmodes across 2.2-3.6 mHz
        compared directly to observed BiSON quiet-Sun Table 3 frequencies
        [Broomhall et al. 2009, arXiv:0903.5219], plus full comparison to
        published helioseismic solar ages in data/solar_age_data.json
        [Dziembowski et al. 1999: 4.66 Gyr; Betrisey et al. 2024: 4.72-5.06 Gyr]).
  2) earth_moon_results.json
       (PREM elastic/BM3 fluid Earth I(G) & justified eccentricity-clock p_ecc
        tidal/rotation fit with 2-bin free non-negative Q, PDG-scaled).
  3) paleoclimate_results.json
       (1D Budyko-Sellers EBM & PhanDA 85-stage physical/empirical audit;
        EXCLUDED from all Gaussian delta-chi^2 values).

Statistical policy (addressing Review Rounds 1 and 2):
  - Every quoted solar chi^2 compares our model prediction directly against an
    ACTUAL observed solar quantity and its total uncertainty (never assuming
    data == constant-G model).
  - Headline fiducial solar term: exact 4th-order r_02 compared directly to
    observed BiSON quiet-Sun Table 3 (r_02_obs = 0.069990 +/- 0.000074 stat),
    with total uncertainty sigma_r02_tot combining in quadrature:
      (i)   BiSON statistical error (0.000074),
      (ii)  Betrisey et al. (2024) 0.30 Gyr activity/surface floor mapped onto
            our converged 4th-order slope (0.002189),
      (iii) constant-G missing-settling frequency-tilt pair-by-pair RMS vs BiSON
            across n=15..25 (0.00119, capturing the settling error that partially
            cancels in the band mean), and
      (iv)  constant-G low-Z (Z_0=0.015) abundance model-data offset vs BiSON
            (0.00189).
    The exact same 4th-order BiSON r_02 observable and uncertainty drive BOTH
    the benchmark table and the 2D scan / upper limits.
  - Also computes full benchmarks and upper limits for:
      * Low-Z (Z_0=0.015) direct BiSON Table 3 r_02 comparison,
      * Published helioseismic solar ages in data/solar_age_data.json
        (4.66 Gyr Dziembowski+1999 through 4.72 / 4.89 / 5.06 Gyr Betrisey+2024,
         both at sigma = 0.30 Gyr and with our structural model systematic added
         in quadrature), and
      * Phenomenological L ~ G^4 sensitivity floor compared to observed solar ages
        (4.66 to 5.06 Gyr), NOT to the constant-G model.
  - Surface helium dY_s is NOT placed in a Gaussian delta-chi^2 against data
    because our no-settling model has Y_s(0) = 0.2876 vs observed 0.2485; it is
    retained strictly as a qualitative BBN Y_p consistency cross-check.
  - Climate remains excluded from all Gaussian delta-chi^2 (climate_in_joint_chi2=False).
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


def _chi2_diff(val, obs, sig, val0):
    """Return (chi2(val), chi2(val0), dchi2_vs_0 = max(0, chi2(val) - chi2(val0)))."""
    c = ((val - obs) / sig) ** 2
    c0 = ((val0 - obs) / sig) ** 2
    return float(c), float(c0), float(max(0.0, c - c0))


def run_all():
    here = os.path.dirname(os.path.abspath(__file__))
    out_dir = os.path.join(here, "outputs")
    with open(os.path.join(out_dir, "solar_results.json")) as f:
        sol = json.load(f)
    with open(os.path.join(out_dir, "helioseismic_modes_results.json")) as f:
        hm = json.load(f)
    with open(os.path.join(out_dir, "earth_moon_results.json")) as f:
        em = json.load(f)
    with open(os.path.join(out_dir, "paleoclimate_results.json")) as f:
        ebm = json.load(f)
    with open(os.path.join(here, "data", "solar_age_data.json")) as f:
        age_data = json.load(f)
    df_rot = pd.read_csv(os.path.join(here, "data", "earth_rotation_data.csv"))
    df_p = pd.read_csv(os.path.join(here, "data", "PhanDA_GMSTandCO2_percentiles.csv"))

    eb = hm["bison_error_budget"]
    r02_obs = eb["r02_obs_BiSON_lin"]
    r02_obs_med = eb["r02_obs_BiSON_med"]
    r02_obs_t2 = hm["bison_observations"]["interm_activity_table2"]["r_02_lin"]
    r02_obs_rv = hm["bison_observations"]["quiet_sun_table3"]["r_02_RV_mean"]
    r02_null = eb["r02_null_GS98_lin"]
    r02_null_lowZ = eb["r02_null_lowZ_lin"]
    r02_null_med = hm["r02_null_4th_order"]
    r02_null_rv = hm["benchmarks_methodB_4th_order"]["Null (const G)"].get("r_02_RV_mean")
    dr02_dt = eb["dr02_dt_4th_lin_per_Gyr"]
    sig_r02_fid = eb["sigma_r02_tot_fiducial"]
    sig_r02_tilt = eb["sigma_r02_tot_tilt_only"]
    sig_r02_maxZ = eb["sigma_r02_tot_maxZ"]
    sig_t_fid = eb["sigma_t_tot_fiducial_Gyr"]
    sig_t_mod = eb["sigma_t_mod_combined_Gyr"]
    sig_t_dz20_mod = math.hypot(0.20, sig_t_mod)

    # Published helioseismic ages from data/solar_age_data.json
    t_dz99 = float(age_data["helioseismic_ages"][0]["age_Gyr"])        # 4.66 Gyr
    t_betr_min = float(age_data["helioseismic_ages"][1]["age_min_Gyr"])  # 4.72 Gyr
    t_betr_mid = float(age_data["helioseismic_ages"][1]["age_mid_Gyr"])  # 4.89 Gyr
    t_betr_max = float(age_data["helioseismic_ages"][1]["age_max_Gyr"])  # 5.06 Gyr
    t_hg11 = float(age_data["additional_helioseismic_ages_context"][0]["age_Gyr"])  # 4.60 Gyr
    t_bf15 = float(age_data["additional_helioseismic_ages_context"][1]["age_Gyr"])  # 4.587 Gyr

    print(f"Loaded modules: BiSON r02_obs={r02_obs:.6f} (med {r02_obs_med:.6f}), "
          f"GS98 null={r02_null:.6f}, lowZ null={r02_null_lowZ:.6f}, ModelS={eb['r02_ModelS_lin']:.6f}")
    print(f"Error budget: sigma_r02_fid={sig_r02_fid:.5f} ({sig_t_fid:.3f} Gyr), "
          f"sigma_r02_tilt={sig_r02_tilt:.5f} ({eb['sigma_t_tot_tilt_only_Gyr']:.3f} Gyr), "
          f"sigma_r02_maxZ={sig_r02_maxZ:.5f} ({eb['sigma_t_tot_maxZ_Gyr']:.3f} Gyr), "
          f"sigma_t_mod={sig_t_mod:.3f} Gyr")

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

    summary = {}
    print("\n=== REAL-DATA BENCHMARK EXCLUSION SUMMARY (Observed BiSON r02 & Seismic Ages + Earth ecc-clock; NO climate) ===")
    for label, dg, ts in benchmarks:
        sB = sol["benchmarks_methodB_recal"][label]
        sB_lz = sol["benchmarks_methodB_lowZ"][label]
        sA = sol["benchmarks_methodA_uncalibrated_diagnostic"][label]
        mB = hm["benchmarks_methodB_4th_order"][label]
        mB_lz = hm["benchmarks_methodB_lowZ_4th_order"][label]
        er = em["fit_table"][label]
        pc = ebm["regime1"][label]

        # 1. HEADLINE FIDUCIAL SOLAR TERM: Direct BiSON Table 3 r_02 (exact 4th-order modes, GS98 Z=0.0196)
        r_m = mB["r_02_4th_lin"]
        r_m_med = mB["r_02_4th"]
        c_bis_fid, c0_bis_fid, dc_bis_fid = _chi2_diff(r_m, r02_obs, sig_r02_fid, r02_null)
        _, _, dc_bis_tilt = _chi2_diff(r_m, r02_obs, sig_r02_tilt, r02_null)
        _, _, dc_bis_maxZ = _chi2_diff(r_m, r02_obs, sig_r02_maxZ, r02_null)
        # Cross-check with median Delta_nu_0, BiSON Table 2 (interm. activity), and Roxburgh-Vorontsov r_02^RV
        sig_r02_med = sig_r02_fid * (r02_obs_med / r02_obs)
        _, _, dc_bis_med = _chi2_diff(r_m_med, r02_obs_med, sig_r02_med, r02_null_med)
        _, _, dc_bis_t2 = _chi2_diff(r_m, r02_obs_t2, sig_r02_fid, r02_null)
        r_m_rv = mB.get("r_02_RV_mean")
        if r_m_rv is not None and r02_obs_rv is not None and r02_null_rv is not None:
            sig_r02_rv = sig_r02_fid * (r02_obs_rv / r02_obs)
            _, _, dc_bis_rv = _chi2_diff(r_m_rv, r02_obs_rv, sig_r02_rv, r02_null_rv)
        else:
            dc_bis_rv = 0.0

        # 2. LOW-Z (Z=0.015) DIRECT BiSON Table 3 r_02
        r_lz = mB_lz["r_02_4th_lin"]
        c_lz_fid, c0_lz_fid, dc_lz_fid = _chi2_diff(r_lz, r02_obs, sig_r02_fid, r02_null_lowZ)
        c_lz_tilt, c0_lz_tilt, dc_lz_tilt = _chi2_diff(r_lz, r02_obs, sig_r02_tilt, r02_null_lowZ)

        # 3. PUBLISHED HELIOSEISMIC AGES (data/solar_age_data.json: 4.66 to 5.06 Gyr)
        # Primary age prediction from converged 4th-order linearized & nonlinear clock
        dt_4th_lin = mB["dt_4th_lin_Gyr"] if dg != 0 else 0.0
        dt_4th_nl = mB["dt_4th_nl_Gyr"] if dg != 0 else 0.0
        dt_asymp_lin = sB["dt_seis_r02_cut05_lin_Gyr"] if dg != 0 else 0.0
        t_pred_lin = T_SUN_GYR + dt_4th_lin
        t_pred_nl = T_SUN_GYR + dt_4th_nl
        t_pred_asymp = T_SUN_GYR + dt_asymp_lin

        # Dziembowski+1999 (4.66 Gyr)
        _, c0_dz_30, dc_dz_30 = _chi2_diff(t_pred_lin, t_dz99, 0.30, T_SUN_GYR)
        _, c0_dz_fid, dc_dz_fid = _chi2_diff(t_pred_lin, t_dz99, sig_t_fid, T_SUN_GYR)
        _, _, dc_dz_20mod = _chi2_diff(t_pred_lin, t_dz99, sig_t_dz20_mod, T_SUN_GYR)
        _, _, dc_dz_nl_fid = _chi2_diff(t_pred_nl, t_dz99, sig_t_fid, T_SUN_GYR)
        _, _, dc_dz_asymp_30 = _chi2_diff(t_pred_asymp, t_dz99, 0.30, T_SUN_GYR)

        # Betrisey+2024 (4.72, 4.89, 5.06 Gyr)
        _, c0_b472_30, dc_b472_30 = _chi2_diff(t_pred_lin, t_betr_min, 0.30, T_SUN_GYR)
        _, c0_b489_30, dc_b489_30 = _chi2_diff(t_pred_lin, t_betr_mid, 0.30, T_SUN_GYR)
        c_b506_30, c0_b506_30, dc_b506_30 = _chi2_diff(t_pred_lin, t_betr_max, 0.30, T_SUN_GYR)
        _, _, dc_b506_asymp_30 = _chi2_diff(t_pred_asymp, t_betr_max, 0.30, T_SUN_GYR)
        _, c0_b489_fid, dc_b489_fid = _chi2_diff(t_pred_lin, t_betr_mid, sig_t_fid, T_SUN_GYR)
        c_b506_fid, c0_b506_fid, dc_b506_fid = _chi2_diff(t_pred_lin, t_betr_max, sig_t_fid, T_SUN_GYR)

        # Additional literature solar ages (Houdek & Gough 2011: 4.60 Gyr; Bonanno & Frohlich 2015: 4.587 Gyr)
        _, _, dc_hg11_fid = _chi2_diff(t_pred_lin, t_hg11, sig_t_fid, T_SUN_GYR)
        _, _, dc_hg11_30 = _chi2_diff(t_pred_lin, t_hg11, 0.30, T_SUN_GYR)
        _, _, dc_bf15_fid = _chi2_diff(t_pred_lin, t_bf15, sig_t_fid, T_SUN_GYR)
        _, _, dc_bf15_30 = _chi2_diff(t_pred_lin, t_bf15, 0.30, T_SUN_GYR)

        # 4. PHENOMENOLOGICAL L ~ G^4 SENSITIVITY FLOOR compared to REAL OBSERVED SEISMIC AGES!
        t_pre_Gyr = T_SUN_GYR - ts / 1000.0
        if dg > 0:
            dt_g4 = max(0.0, t_pre_Gyr * ((1.0 + dg) ** 4.0 - 1.0) - 0.05)
        elif dg < 0:
            dt_g4 = t_pre_Gyr * ((1.0 + dg) ** 4.0 - 1.0)
        else:
            dt_g4 = 0.0
        t_pred_g4 = T_SUN_GYR + dt_g4
        _, _, dc_g4_dz30 = _chi2_diff(t_pred_g4, t_dz99, 0.30, T_SUN_GYR)
        _, _, dc_g4_dzfid = _chi2_diff(t_pred_g4, t_dz99, sig_t_fid, T_SUN_GYR)
        _, _, dc_g4_b489_30 = _chi2_diff(t_pred_g4, t_betr_mid, 0.30, T_SUN_GYR)
        _, _, dc_g4_b506_30 = _chi2_diff(t_pred_g4, t_betr_max, 0.30, T_SUN_GYR)

        # Round-1 forecast-only diagnostic (no solar data) for transparent comparison
        dc_r1_forecast = (dt_asymp_lin / 0.30) ** 2 if dg != 0 else 0.0

        # Earth-Moon rotation tiers (justified eccentricity clock p_ecc, PDG-scaled)
        dc_rot_ecc_2b_raw = max(0.0, er["ecc_2binQ"]["dchi2"])
        dc_rot_ecc_2b_pdg = dc_rot_ecc_2b_raw / pdg_scale_rot
        dc_rot_ecc_2b_dw72_raw = max(0.0, er["ecc_2binQ_dw72"]["dchi2"])
        dc_rot_ecc_2b_dw72_pdg = dc_rot_ecc_2b_dw72_raw / pdg_scale_rot
        dc_rot_ecc_2b_nodw_raw = max(0.0, er["ecc_2binQ_nodw"]["dchi2"])
        dc_rot_SI_2b_pdg_diag = max(0.0, er["SI_2binQ"]["dchi2"]) / pdg_scale_rot

        # JOINT GAUSSIAN DELTA-CHI^2 (Observed Solar + Earth-Moon ecc-clock; ZERO climate!)
        dc_joint_fid = dc_bis_fid + dc_rot_ecc_2b_pdg
        dc_joint_fid_dw72 = dc_bis_fid + dc_rot_ecc_2b_dw72_pdg
        dc_joint_tilt = dc_bis_tilt + dc_rot_ecc_2b_pdg
        dc_joint_maxZ = dc_bis_maxZ + dc_rot_ecc_2b_dw72_pdg
        dc_joint_lowZ = dc_lz_fid + dc_rot_ecc_2b_dw72_pdg
        dc_joint_lowZ_dw75 = dc_lz_fid + dc_rot_ecc_2b_pdg
        dc_joint_dz_fid = dc_dz_fid + dc_rot_ecc_2b_pdg
        dc_joint_dz_fid_dw72 = dc_dz_fid + dc_rot_ecc_2b_dw72_pdg
        dc_joint_dz_30 = dc_dz_30 + dc_rot_ecc_2b_pdg
        dc_joint_b489_30 = dc_b489_30 + dc_rot_ecc_2b_pdg
        dc_joint_b506_30 = dc_b506_30 + dc_rot_ecc_2b_dw72_pdg
        dc_joint_b489_fid = dc_b489_fid + dc_rot_ecc_2b_dw72_pdg
        dc_joint_b506_fid = dc_b506_fid + dc_rot_ecc_2b_dw72_pdg
        dc_joint_g4_dz30 = dc_g4_dz30 + dc_rot_ecc_2b_dw72_pdg
        dc_joint_g4_dzfid = dc_g4_dzfid + dc_rot_ecc_2b_dw72_pdg
        dc_joint_g4_b506 = dc_g4_b506_30 + dc_rot_ecc_2b_dw72_pdg

        step_key = f"{int(ts)}Ma" if ts > 0 else "130Ma"
        emp_step_200 = ebm["phanda_actual_data_step_test"]["0_200Ma"]["steps"].get(step_key, {})

        summary[label] = {
            "dG_G": dg, "t_step_Myr": ts,
            "solar": {
                "B_L_end": sB["L_over_Lsun"], "B_R_end": sB["R_over_Rsun"],
                "B_Y0_recal": sB["Y_0"], "B_alpha_MLT": sB["alpha_MLT"],
                "B_dYs": sB["dY_s"], "B_dr_cz": sB["dr_cz"], "B_X_c": sB["X_c"],
                "B_r02_4th_lin": r_m, "B_r02_4th_med": r_m_med,
                "B_dr02_vs_BiSON_lin": r_m - r02_obs,
                "B_chi2_BiSON_fid": c_bis_fid, "B_chi2_BiSON_null_fid": c0_bis_fid,
                "B_dchi2_BiSON_fid": dc_bis_fid, "B_sigma_BiSON_fid": sigma_from_dchi2(dc_bis_fid),
                "B_sigma_BiSON_abs": sigma_from_dchi2(c_bis_fid),
                "B_dchi2_BiSON_tilt_only": dc_bis_tilt, "B_sigma_BiSON_tilt_only": sigma_from_dchi2(dc_bis_tilt),
                "B_dchi2_BiSON_maxZ": dc_bis_maxZ, "B_sigma_BiSON_maxZ": sigma_from_dchi2(dc_bis_maxZ),
                "B_sigma_BiSON_med_check": sigma_from_dchi2(dc_bis_med),
                "B_sigma_BiSON_Table2_interm_solar": sigma_from_dchi2(dc_bis_t2),
                "B_sigma_BiSON_Table2_interm_joint": sigma_from_dchi2(dc_bis_t2 + dc_rot_ecc_2b_pdg),
                "B_r02_RV_mean": r_m_rv,
                "B_sigma_BiSON_RV_check": sigma_from_dchi2(dc_bis_rv),
                "lowZ_r02_4th_lin": r_lz, "lowZ_dr02_vs_BiSON_lin": r_lz - r02_obs,
                "lowZ_chi2_BiSON_fid": c_lz_fid, "lowZ_chi2_BiSON_null_fid": c0_lz_fid,
                "lowZ_dchi2_BiSON_fid": dc_lz_fid, "lowZ_sigma_BiSON_fid": sigma_from_dchi2(dc_lz_fid),
                "lowZ_sigma_BiSON_fid_abs": sigma_from_dchi2(c_lz_fid),
                "lowZ_sigma_BiSON_tilt_only": sigma_from_dchi2(dc_lz_tilt),
                "B_dt_4th_lin_Gyr": dt_4th_lin, "B_dt_4th_nl_Gyr": dt_4th_nl,
                "B_t_pred_4th_lin_Gyr": t_pred_lin, "B_t_pred_4th_nl_Gyr": t_pred_nl,
                "B_dt_asymp_r02_cut05_lin_Gyr": dt_asymp_lin,
                "age_Dziemb466_sig30_sigma": sigma_from_dchi2(dc_dz_30),
                "age_Dziemb466_sigFid_sigma": sigma_from_dchi2(dc_dz_fid),
                "age_Dziemb466_sig20mod_sigma": sigma_from_dchi2(dc_dz_20mod),
                "age_Dziemb466_nl_sigFid_sigma": sigma_from_dchi2(dc_dz_nl_fid),
                "age_Dziemb466_asymp_sig30_sigma": sigma_from_dchi2(dc_dz_asymp_30),
                "age_Betr472_sig30_sigma": sigma_from_dchi2(dc_b472_30),
                "age_Betr489_sig30_sigma": sigma_from_dchi2(dc_b489_30),
                "age_Betr506_sig30_sigma": sigma_from_dchi2(dc_b506_30),
                "age_Betr506_sig30_abs_sigma": sigma_from_dchi2(c_b506_30),
                "age_Betr506_asymp_sig30_sigma": sigma_from_dchi2(dc_b506_asymp_30),
                "age_Betr489_sigFid_sigma": sigma_from_dchi2(dc_b489_fid),
                "age_Betr506_sigFid_sigma": sigma_from_dchi2(dc_b506_fid),
                "age_Betr506_sigFid_abs_sigma": sigma_from_dchi2(c_b506_fid),
                "age_HG11_460_sigFid_sigma": sigma_from_dchi2(dc_hg11_fid),
                "age_HG11_460_sig30_sigma": sigma_from_dchi2(dc_hg11_30),
                "age_BF15_4587_sigFid_sigma": sigma_from_dchi2(dc_bf15_fid),
                "age_BF15_4587_sig30_sigma": sigma_from_dchi2(dc_bf15_30),
                "G4_phenom_dt_Gyr": dt_g4, "G4_phenom_t_pred_Gyr": t_pred_g4,
                "G4_vs_Dziemb466_sig30_sigma": sigma_from_dchi2(dc_g4_dz30),
                "G4_vs_Dziemb466_sigFid_sigma": sigma_from_dchi2(dc_g4_dzfid),
                "G4_vs_Betr489_sig30_sigma": sigma_from_dchi2(dc_g4_b489_30),
                "G4_vs_Betr506_sig30_sigma": sigma_from_dchi2(dc_g4_b506_30),
                "B_L_pre_over_L0": sB["L_pre_step"],
                "B_L_imm_post": sB["L_imm_post"],
                "B_L_min_post": sB["L_min_post"],
                "B_t_Lmin_post_Myr": sB["t_Lmin_post_Myr"],
                "B_below_BBN_Yp_with_settling": sB["below_BBN_Yp_with_settling"],
                "diagnostic_round1_forecast_no_data_sigma": sigma_from_dchi2(dc_r1_forecast),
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
                "fiducial_BiSON_dchi2": dc_joint_fid,
                "fiducial_BiSON_sigma_1dof": sigma_from_dchi2(dc_joint_fid),
                "fiducial_BiSON_dw72_dchi2": dc_joint_fid_dw72,
                "fiducial_BiSON_dw72_sigma_1dof": sigma_from_dchi2(dc_joint_fid_dw72),
                "BiSON_tilt_only_sigma_1dof": sigma_from_dchi2(dc_joint_tilt),
                "BiSON_maxZ_dw72_sigma_1dof": sigma_from_dchi2(dc_joint_maxZ),
                "lowZ_BiSON_dw72_dchi2": dc_joint_lowZ,
                "lowZ_BiSON_dw72_sigma_1dof": sigma_from_dchi2(dc_joint_lowZ),
                "lowZ_BiSON_dw75_sigma_1dof": sigma_from_dchi2(dc_joint_lowZ_dw75),
                "age_Dziemb466_sigFid_dchi2": dc_joint_dz_fid,
                "age_Dziemb466_sigFid_sigma_1dof": sigma_from_dchi2(dc_joint_dz_fid),
                "age_Dziemb466_sigFid_dw72_sigma_1dof": sigma_from_dchi2(dc_joint_dz_fid_dw72),
                "age_Dziemb466_sig30_sigma_1dof": sigma_from_dchi2(dc_joint_dz_30),
                "age_Betr489_sig30_sigma_1dof": sigma_from_dchi2(dc_joint_b489_30),
                "age_Betr506_sig30_dw72_sigma_1dof": sigma_from_dchi2(dc_joint_b506_30),
                "age_Betr489_sigFid_dw72_sigma_1dof": sigma_from_dchi2(dc_joint_b489_fid),
                "age_Betr506_sigFid_dw72_sigma_1dof": sigma_from_dchi2(dc_joint_b506_fid),
                "phenom_G4_Dziemb466_sig30_dchi2": dc_joint_g4_dz30,
                "phenom_G4_Dziemb466_sig30_sigma_1dof": sigma_from_dchi2(dc_joint_g4_dz30),
                "phenom_G4_Dziemb466_sigFid_sigma_1dof": sigma_from_dchi2(dc_joint_g4_dzfid),
                "phenom_G4_Betr506_sig30_sigma_1dof": sigma_from_dchi2(dc_joint_g4_b506),
            }
        }
        print(f"  {label:24s} | BiSON(GS98): {sigma_from_dchi2(dc_bis_fid):5.2f}s (joint {sigma_from_dchi2(dc_joint_fid):5.2f}s, dw72 {sigma_from_dchi2(dc_joint_fid_dw72):5.2f}s) | "
              f"lowZ(BiSON): {sigma_from_dchi2(dc_lz_fid):5.2f}s | Dz4.66(0.43/0.30): {sigma_from_dchi2(dc_dz_fid):4.2f}/{sigma_from_dchi2(dc_dz_30):5.2f}s | "
              f"Betr5.06(0.43/0.30): {sigma_from_dchi2(dc_b506_fid):4.2f}/{sigma_from_dchi2(dc_b506_30):5.2f}s | "
              f"G4(Dz4.66,0.30): {sigma_from_dchi2(dc_joint_g4_dz30):4.2f}s")

    # 2D exclusion map on common grid dg_grid x ts_grid using the EXACT SAME 4th-order BiSON r_02 model!
    sys.path.insert(0, here)
    import earth_moon_model as _emm
    dg_grid = np.round(np.linspace(-0.04, 0.14, 37), 4)
    ts_grid = np.array([20, 40, 55, 65, 73, 85, 100, 120, 130, 150, 175, 200, 250, 300], dtype=float)
    aR_bm3 = em["fluid_bm3_E2b"]["alpha_R"]
    aI_bm3 = em["fluid_bm3_E2b"]["alpha_I"]

    # Exact 4th-order r_02 from helioseismic_modes_results["scan_dG_4th_order"] (at 130 Myr),
    # scaled linearly in Delta r_02 by pre-step burning lifetime (T_SUN - t_step)/(T_SUN - 0.130).
    s_dg = np.array([r["dG_G"] for r in hm["scan_dG_4th_order"]])
    s_dr02 = np.array([r["dr_02_vs_null_lin"] for r in hm["scan_dG_4th_order"]])
    s_dt4 = np.array([r["dt_4th_lin_Gyr"] for r in hm["scan_dG_4th_order"]])
    dr02_130 = np.interp(dg_grid, s_dg, s_dr02)
    dt4_130 = np.interp(dg_grid, s_dg, s_dt4)
    t_scale = (T_SUN_GYR - ts_grid[:, None] / 1000.0) / (T_SUN_GYR - 0.130)

    r02_2d = r02_null + dr02_130[None, :] * t_scale
    t_pred_2d = T_SUN_GYR + dt4_130[None, :] * t_scale

    # Verify exact agreement between 2D solar grid and direct 4th-order benchmark runs (73, 130, 150 Myr)!
    print("\n2D-grid vs direct-benchmark solar consistency check (exact 4th-order r_02_lin):")
    consistency_check = {}
    for label, dg, ts in benchmarks[1:]:
        i_t = int(np.argmin(np.abs(ts_grid - ts)))
        j_g = int(np.argmin(np.abs(dg_grid - dg)))
        r_grid = float(r02_2d[i_t, j_g])
        r_dir = float(summary[label]["solar"]["B_r02_4th_lin"])
        rel = abs(r_grid - r_dir) / max(1e-6, abs(r_dir - r02_null))
        consistency_check[label] = {"direct_r02": r_dir, "grid_r02": r_grid, "rel_diff_dr02": float(rel)}
        print(f"  {label:24s}: direct={r_dir:.6f}, 2D-grid={r_grid:.6f} (rel diff in dr02={100*rel:.2f}%)")

    # Solar 2D delta-chi^2 surfaces (ALL compared directly to real solar observations!)
    c0_bis_2d = ((r02_null - r02_obs) / sig_r02_fid) ** 2
    dc_sol_bis_fid_2d = np.maximum(0.0, ((r02_2d - r02_obs) / sig_r02_fid) ** 2 - c0_bis_2d)

    c0_bis_tilt_2d = ((r02_null - r02_obs) / sig_r02_tilt) ** 2
    dc_sol_bis_tilt_2d = np.maximum(0.0, ((r02_2d - r02_obs) / sig_r02_tilt) ** 2 - c0_bis_tilt_2d)

    # Low-Z 2D surface: scale low-Z benchmark dr_02/dr_02_GS98 (~0.955 verified across EGSM/Banik/PR25/OGSM)
    lz_ratio = float(np.mean([
        (hm["benchmarks_methodB_lowZ_4th_order"][lbl]["r_02_4th_lin"] - r02_null_lowZ)
        / (hm["benchmarks_methodB_4th_order"][lbl]["r_02_4th_lin"] - r02_null)
        for lbl, _, _ in benchmarks[1:]
    ]))
    r02_lowZ_2d = r02_null_lowZ + (lz_ratio * dr02_130[None, :]) * t_scale
    for label, dg, ts in benchmarks[1:]:
        i_t = int(np.argmin(np.abs(ts_grid - ts)))
        j_g = int(np.argmin(np.abs(dg_grid - dg)))
        r_g_lz = float(r02_lowZ_2d[i_t, j_g])
        r_d_lz = float(summary[label]["solar"]["lowZ_r02_4th_lin"])
        rel_lz = abs(r_g_lz - r_d_lz) / max(1e-6, abs(r_d_lz - r02_null_lowZ))
        consistency_check[label]["lowZ_direct_r02"] = r_d_lz
        consistency_check[label]["lowZ_grid_r02"] = r_g_lz
        consistency_check[label]["lowZ_rel_diff_dr02"] = float(rel_lz)
        print(f"  [lowZ] {label:21s}: direct={r_d_lz:.6f}, 2D-grid={r_g_lz:.6f} (rel diff in dr02={100*rel_lz:.2f}%)")
    print("\nAdditional solar robustness cross-checks (solar-only sigma):")
    for label, _, _ in benchmarks[1:]:
        ss = summary[label]["solar"]
        print(f"  {label:24s} | RV={ss['B_sigma_BiSON_RV_check']:5.2f}s (r02_RV={ss['B_r02_RV_mean']:.6f}) | "
              f"BiSON_T2={ss['B_sigma_BiSON_Table2_interm_solar']:5.2f}s | "
              f"HG11(4.60)={ss['age_HG11_460_sigFid_sigma']:5.2f}s | BF15(4.587)={ss['age_BF15_4587_sigFid_sigma']:5.2f}s")
    c0_lz_2d = ((r02_null_lowZ - r02_obs) / sig_r02_fid) ** 2
    dc_sol_lowZ_vs0_2d = np.maximum(0.0, ((r02_lowZ_2d - r02_obs) / sig_r02_fid) ** 2 - c0_lz_2d)
    dc_sol_lowZ_abs_2d = ((r02_lowZ_2d - r02_obs) / sig_r02_fid) ** 2

    # Published seismic ages 2D surfaces (4.66 Gyr Dziembowski+99 & 5.06 Gyr Betrisey+24)
    dc_sol_dz_fid_2d = np.maximum(0.0, ((t_pred_2d - t_dz99) / sig_t_fid) ** 2 - ((T_SUN_GYR - t_dz99) / sig_t_fid) ** 2)
    dc_sol_dz_30_2d = np.maximum(0.0, ((t_pred_2d - t_dz99) / 0.30) ** 2 - ((T_SUN_GYR - t_dz99) / 0.30) ** 2)
    dc_sol_b506_30_2d = np.maximum(0.0, ((t_pred_2d - t_betr_max) / 0.30) ** 2 - ((T_SUN_GYR - t_betr_max) / 0.30) ** 2)
    dc_sol_b506_fid_2d = np.maximum(0.0, ((t_pred_2d - t_betr_max) / sig_t_fid) ** 2 - ((T_SUN_GYR - t_betr_max) / sig_t_fid) ** 2)

    # Phenomenological G^4 floor 2D compared to REAL observed solar age (Dziembowski+99 4.66 Gyr, sigma=0.30 Gyr)
    t_pre_2d = T_SUN_GYR - ts_grid[:, None] / 1000.0
    dt_g4_2d = np.where(
        dg_grid[None, :] > 0,
        np.maximum(0.0, t_pre_2d * ((1.0 + dg_grid[None, :]) ** 4.0 - 1.0) - 0.05),
        np.where(dg_grid[None, :] < 0, t_pre_2d * ((1.0 + dg_grid[None, :]) ** 4.0 - 1.0), 0.0)
    )
    t_pred_g4_2d = T_SUN_GYR + dt_g4_2d
    dc_sol_g4_dz30_2d = np.maximum(0.0, ((t_pred_g4_2d - t_dz99) / 0.30) ** 2 - ((T_SUN_GYR - t_dz99) / 0.30) ** 2)
    dc_sol_g4_dzfid_2d = np.maximum(0.0, ((t_pred_g4_2d - t_dz99) / sig_t_fid) ** 2 - ((T_SUN_GYR - t_dz99) / sig_t_fid) ** 2)

    # Earth-Moon 2D with 2-bin free non-negative Q on the ECCENTRICITY clock (p_ecc), PDG-scaled!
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

    # Joint 2D surfaces (Observed Solar + Earth ecc-clock; ZERO climate contribution!)
    dc_joint_fid_2d = dc_sol_bis_fid_2d + dc_rot_fid_2d
    dc_joint_fid_dw72_2d = dc_sol_bis_fid_2d + dc_rot_dw72_2d
    dc_joint_tilt_2d = dc_sol_bis_tilt_2d + dc_rot_fid_2d
    dc_joint_lowZ_2d = dc_sol_lowZ_vs0_2d + dc_rot_dw72_2d
    dc_joint_dz_fid_2d = dc_sol_dz_fid_2d + dc_rot_fid_2d
    dc_joint_dz_30_2d = dc_sol_dz_30_2d + dc_rot_fid_2d
    dc_joint_b506_30_2d = dc_sol_b506_30_2d + dc_rot_dw72_2d
    dc_joint_b506_fid_2d = dc_sol_b506_fid_2d + dc_rot_dw72_2d
    dc_joint_g4_dz30_2d = dc_sol_g4_dz30_2d + dc_rot_dw72_2d

    # Compute 2-sigma (95%), 3-sigma, 5-sigma positive upper limits AND 2-sigma negative lower limits
    bounds_table = {}
    for ts_target in [73.0, 130.0, 150.0]:
        i_t = int(np.argmin(np.abs(ts_grid - ts_target)))
        pos = dg_grid >= 0.0
        neg = dg_grid <= 0.0
        dg_p = dg_grid[pos]
        dg_n = dg_grid[neg][::-1]  # 0.0 down to -0.04

        def get_lim(s_arr, x_arr, lvl):
            if s_arr.max() < lvl:
                return None
            idx = int(np.argmax(s_arr >= lvl))
            if idx == 0:
                return float(x_arr[0])
            x0, x1 = x_arr[idx - 1], x_arr[idx]
            s0, s1 = s_arr[idx - 1], s_arr[idx]
            return float(x0 + (lvl - s0) / max(1e-12, s1 - s0) * (x1 - x0))

        def row_lims(Z):
            sp = np.sqrt(np.maximum(0.0, Z[i_t, pos]))
            sn = np.sqrt(np.maximum(0.0, Z[i_t, neg]))[::-1]
            return {
                "2sig_upper": get_lim(sp, dg_p, 2.0),
                "3sig_upper": get_lim(sp, dg_p, 3.0),
                "5sig_upper": get_lim(sp, dg_p, 5.0),
                "2sig_lower": get_lim(sn, dg_n, 2.0),
            }

        bounds_table[f"{int(ts_target)}Myr"] = {
            "fiducial_BiSON": row_lims(dc_joint_fid_2d),
            "fiducial_BiSON_dw72": row_lims(dc_joint_fid_dw72_2d),
            "BiSON_tilt_only": row_lims(dc_joint_tilt_2d),
            "lowZ_BiSON_dw72": row_lims(dc_joint_lowZ_2d),
            "age_Dziemb466_sigFid": row_lims(dc_joint_dz_fid_2d),
            "age_Dziemb466_sig30": row_lims(dc_joint_dz_30_2d),
            "age_Betr506_sig30_dw72": row_lims(dc_joint_b506_30_2d),
            "age_Betr506_sigFid_dw72": row_lims(dc_joint_b506_fid_2d),
            "phenom_G4_Dziemb466_sig30": row_lims(dc_joint_g4_dz30_2d),
        }

    print("\n95% (2sig), 3sig, 5sig upper limits on positive dG/G0 [and 2sig negative lower limits]:")
    fmtb = lambda x: f"{x:+.4f}" if x is not None else "beyond"
    for k, v in bounds_table.items():
        fb = v["fiducial_BiSON"]
        lz = v["lowZ_BiSON_dw72"]
        dz = v["age_Dziemb466_sigFid"]
        b5 = v["age_Betr506_sig30_dw72"]
        g4 = v["phenom_G4_Dziemb466_sig30"]
        print(f"  {k}: BiSON_fid={fmtb(fb['2sig_upper'])}/{fmtb(fb['3sig_upper'])}/{fmtb(fb['5sig_upper'])} [neg={fmtb(fb['2sig_lower'])}] | "
              f"lowZ={fmtb(lz['2sig_upper'])}/{fmtb(lz['3sig_upper'])}/{fmtb(lz['5sig_upper'])} | "
              f"Dz4.66(fid)={fmtb(dz['2sig_upper'])}/{fmtb(dz['3sig_upper'])}/{fmtb(dz['5sig_upper'])} | "
              f"Betr5.06(0.30)={fmtb(b5['2sig_upper'])}/{fmtb(b5['3sig_upper'])}/{fmtb(b5['5sig_upper'])} | "
              f"G4(Dz4.66)={fmtb(g4['2sig_upper'])}/{fmtb(g4['3sig_upper'])}/{fmtb(g4['5sig_upper'])}")

    joint_out = {
        "pdg_scale_rot": pdg_scale_rot,
        "chi2_null_rot_2binQ": chi2_null_2b,
        "climate_in_joint_chi2": False,
        "solar_observed_data_used": True,
        "fiducial_definition": (
            "Direct comparison of exact 4th-order Dziembowski adiabatic p-mode separation ratio "
            "r_02 (Method B opal_gs98 Z=0.0196 recalibrated to L_sun, R_sun; 11 pairs n=15..25) "
            "against observed BiSON quiet-Sun Table 3 (Broomhall+2009, r_02_obs=0.069990 +/- 0.000074 stat) "
            "with total uncertainty sigma_r02_tot = sqrt(stat^2 + Betrisey_0.30Gyr^2 + GS98_pair_tilt^2 + lowZ_offset^2) "
            f"= {sig_r02_fid:.5f} ({sig_t_fid:.3f} Gyr), combined with Earth-Moon eccentricity-clock 2-bin free Q>=0 "
            "(de Winter 75 Ma, PDG-scaled). Same model and data drive benchmarks and 2D upper limits. "
            "Climate and surface helium Y_s excluded from Gaussian delta-chi^2."
        ),
        "bison_error_budget": eb,
        "lowZ_dr02_scale_ratio": lz_ratio,
        "grid_vs_direct_consistency": consistency_check,
        "benchmarks": summary,
        "upper_bounds_dG_G": bounds_table,
        "scan_2d": {
            "dg_grid": dg_grid.tolist(),
            "ts_grid": ts_grid.tolist(),
            "dc_sol_BiSON_fid_2d": dc_sol_bis_fid_2d.tolist(),
            "dc_sol_lowZ_BiSON_2d": dc_sol_lowZ_vs0_2d.tolist(),
            "dc_rot_ecc_2b_pdg_2d": dc_rot_fid_2d.tolist(),
            "dc_rot_ecc_2b_dw72_pdg_2d": dc_rot_dw72_2d.tolist(),
            "dc_joint_fid_2d": dc_joint_fid_2d.tolist(),
            "dc_joint_fid_dw72_2d": dc_joint_fid_dw72_2d.tolist(),
            "dc_joint_lowZ_dw72_2d": dc_joint_lowZ_2d.tolist(),
            "dc_joint_dz_fid_2d": dc_joint_dz_fid_2d.tolist(),
            "dc_joint_b506_30_2d": dc_joint_b506_30_2d.tolist(),
            "dc_joint_g4_dz30_2d": dc_joint_g4_dz30_2d.tolist(),
        },
        "external_context_not_in_chi2": {
            "Lamine_2025_PR4_DESI_BBN_95CL": [-0.025, 0.048],
            "Sakstein_Desmond_2026_red_dwarfs": {"EGSM": 3.1, "OGSM": 4.0, "EGSM_noJ2343": 2.45, "OGSM_noJ2343": 1.90},
        },
    }
    with open(os.path.join(out_dir, "joint_results.json"), "w") as f:
        json.dump(joint_out, f, indent=2)

    make_figures(here, sol, hm, em, ebm, df_rot, df_p, dg_grid, ts_grid,
                 dc_joint_fid_2d, dc_joint_lowZ_2d, dc_joint_g4_dz30_2d)
    print("Generated all 4 figures and outputs/joint_results.json")


def make_figures(here, sol, hm, em, ebm, df_rot, df_p, dg_grid, ts_grid,
                 dc_joint_fid_2d, dc_joint_lowZ_2d, dc_joint_g4_dz30_2d):
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})
    eb = hm["bison_error_budget"]
    r_obs = eb["r02_obs_BiSON_lin"]
    sig_r = eb["sigma_r02_tot_fiducial"]

    # Fig 1: Solar interior vs Model S, Method B L(t) step relaxation, Direct 4th-order r_02 vs BiSON Table 3!
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.1))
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

    sd = hm["scan_dG_4th_order"]
    dgs = np.array([r["dG_G"] * 100 for r in sd])
    r4s = np.array([r["r_02_4th_lin"] for r in sd])
    axes[2].axhspan(r_obs - sig_r, r_obs + sig_r, color="green", alpha=0.22,
                    label=r"BiSON Table 3 $\pm 1\sigma_{\rm tot}$")
    axes[2].axhspan(r_obs - 2 * sig_r, r_obs + 2 * sig_r, color="green", alpha=0.09,
                    label=r"BiSON $\pm 2\sigma_{\rm tot}$")
    axes[2].axhline(r_obs, color="darkgreen", lw=1.3, ls="-", label=f"BiSON quiet Sun ({r_obs:.4f})")
    axes[2].plot([0.0], [eb["r02_ModelS_lin"]], "gs", ms=6.0, zorder=5, label=f"Model S 4th-order ({eb['r02_ModelS_lin']:.4f})")
    axes[2].plot(dgs, r4s, "C0-o", ms=3.5, lw=1.5, label=r"Method B $Z=0.0196$ (4th-order)")
    lz_b = hm["benchmarks_methodB_lowZ_4th_order"]
    lz_pts = [(0.0, "Null (const G)"), (4.0, "EGSM (+4%, 73 Myr)"),
              (5.0, "Banik min (+5%, 130 Myr)"), (11.0, "OGSM (+11%, 130 Myr)")]
    axes[2].plot([p[0] for p in lz_pts], [lz_b[p[1]]["r_02_4th_lin"] for p in lz_pts],
                 "k^--", ms=5.0, lw=1.1, label=r"Method B low-$Z$ ($Z=0.015$)")
    axes[2].set_xlabel(r"$\Delta G / G_0$ (%)"); axes[2].set_ylabel(r"4th-order separation ratio $r_{02}$")
    axes[2].set_title(r"Calibrated Sun vs observed BiSON $r_{02}$")
    axes[2].set_ylim(0.025, 0.088); axes[2].legend(fontsize=6.6, loc="lower left")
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

    # Fig 4: 2D real-data exclusion plane (Direct BiSON r_02 + Earth ecc-clock; NO climate!)
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.4))
    X, Y = np.meshgrid(dg_grid * 100, ts_grid)
    for ax, Z_dc, title in [
        (axes[0], dc_joint_fid_2d, r"Fiducial Real-Data Joint (BiSON $r_{02}$ + $p_{\rm ecc}$ Rot)"),
        (axes[1], dc_joint_lowZ_2d, r"Low-$Z$ ($Z_0=0.015$) BiSON $r_{02}$ + $p_{\rm ecc}$ (dw72)"),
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

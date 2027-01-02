#!/usr/bin/env python3
"""
run_all.py — Complete reproducible study & verification pipeline for PC-000332
(Quantitative radiative mechanism of single-bubble sonoluminescence).

Runs 4 work packages in parallel (<= 2 CPU cores, OMP_NUM_THREADS=1):
  WP1: Exact analytical limiting-case tests (including H- Milne/Kirchhoff detailed balance,
       negative-ion charge balance, and exact 5-channel additive identity) & 4-axis resolution
       convergence (one size beyond production).
  WP2: BHL RMP 2002 Sec. V.F error-cancellation factorial matrix (H2O vapor/dissociation vs
       dense-plasma IPL) with H-/O- radiative electron attachment and explicit attachment
       sensitivity ablations (0x, 0.5x, 1.0x, 1.0x + OH-).
  WP3: Water SBSL noble-gas (Ar, Xe, He) & acoustic drive 5-channel dominance map
       (with H-/O- attachment and cross-section threshold sweep s_crit + spectral shift),
       direct quantitative comparison against matched water-SBSL measurements of Hopkins
       et al. (PRL 95, 254301, 2005), and warm-water trapped-vapor sensitivity diagnostic.
  WP4: Nonaqueous 85% H2SO4 nominal drive sweep (documenting the 2.2 bar disagreement with
       Flannigan & Suslick PRL 2005), Mie-matched effective (R0, Pa_eff) and Fig. 1
       continuum-radiance-matched comparison against Flannigan & Suslick (PRL 2005),
       Flannigan et al. (PRL 96, 204301, 2006) & Hopkins et al. (PRL 95, 254301, 2005),
       and separate LTE vs imposed-T_e uniform-slab diagnostic scan with pure ionic Ar II contrast.

Outputs compact JSON + CSVs into the current submission folder and data/.
"""

import os, sys, json, math, time
from concurrent.futures import ProcessPoolExecutor

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import pandas as pd
import sbsl_model as sm

DATA_DIR = os.path.join(HERE, "data")
os.makedirs(DATA_DIR, exist_ok=True)
MAX_WORKERS = min(2, os.cpu_count() or 1)


def _run_case(item):
    tag, kw = item
    t0 = time.time()
    res = sm.simulate_sbsl_cycle(**kw)
    dt_s = time.time() - t0
    rec = {"tag": tag, "wall_s": round(dt_s, 3)}
    rec.update(res["params"])
    rec.update(res["hydro"])
    rec.update(res["radiation"])
    return tag, rec, res["arrays"]


def run_wp1_validation_and_convergence():
    print("[WP1] Running exact analytical limiting cases & 4-axis convergence table...")
    val = {}
    # 1. Kramers e-i constant vs textbook CGS 3.692e8 cm^5 = 3.692e-2 m^5
    c_k_nu = sm.C_KRAMERS * (sm.C_0**3)
    val["kramers_C_nu_SI"] = c_k_nu
    val["kramers_rel_err_vs_3p692e_2"] = abs(c_k_nu - 3.692e-2) / 3.692e-2

    # 2. Stewart-Pyatt exact low-density Debye-Huckel limit
    dI_dh, _ = sm.compute_ipl(15000.0, 1e16, 1e16, 0.0, 1e24, 0.0, "Ar", "DH")
    dI_sp_lo, _ = sm.compute_ipl(15000.0, 1e16, 1e16, 0.0, 1e24, 0.0, "Ar", "SP")
    val["SP_to_DH_rel_err"] = abs(dI_sp_lo - dI_dh) / dI_dh

    # 3. Ideal Saha check (dI = 0 exact, pure Ar)
    eq_id = sm.solve_plasma_equilibrium(15000.0, 1e27, 0.0, "Ar", False, "ideal", include_neg_ions=False)
    saha_exact = (2.0 * (4.0 + 2.0 * math.exp(-0.1775 * sm.EV_J / (sm.K_B * 15000.0)))
                  * ((2.0 * math.pi * sm.M_E * sm.K_B * 15000.0 / sm.H_P**2)**1.5)
                  * math.exp(-sm.GASES["Ar"]["I1"] / (sm.K_B * 15000.0)))
    val["ideal_saha_rel_err"] = abs((eq_id["n_e"] * eq_id["n_g1"] / eq_id["n_g0"]) - saha_exact) / saha_exact

    # 4. Negative-ion Saha charge neutrality & H- Milne-Kirchhoff detailed balance check
    eq_neg = sm.solve_plasma_equilibrium(11674.0, 9.6e27, 2.2e27, "Ar", True, "SP", alpha_d_override=0.195, include_neg_ions=True)
    n_pos = eq_neg["n_i1_tot"] + 2.0 * eq_neg["n_i2_tot"]
    n_neg = eq_neg["n_e"] + eq_neg["n_Hm"] + eq_neg["n_Om"] + eq_neg["n_OHm"]
    val["neg_ion_charge_neutrality_rel_err"] = abs(n_pos - n_neg) / n_pos

    T_m = 11000.0
    lam_m = np.array([250e-9, 400e-9, 600e-9, 800e-9])
    hnu = sm.H_P * sm.C_0 / lam_m
    E_e = hnu - sm.EA_H
    v_e = np.sqrt(2.0 * E_e / sm.M_E)
    sig_pd = sm.sigma_pd_Hminus(lam_m)
    sig_att = (1.0 / 4.0) * (2.0 * (hnu**2) / (sm.M_E**2 * sm.C_0**2 * v_e**2)) * sig_pd
    f_v = 4.0 * math.pi * ((sm.M_E / (2.0 * math.pi * sm.K_B * T_m))**1.5) * (v_e**2) * np.exp(-E_e / (sm.K_B * T_m))
    eq_H = sm.solve_plasma_equilibrium(T_m, 1e27, 1e27, "Ar", True, "ideal", include_neg_ions=True)
    j_milne = eq_H["n_e"] * eq_H["n_H"] * (hnu / (4.0 * math.pi)) * sig_att * f_v * (sm.H_P / sm.M_E) * (sm.C_0 / lam_m**2)
    stim = -np.expm1(-hnu / (sm.K_B * T_m))
    j_kirch = eq_H["n_Hm"] * sig_pd * stim * sm.planck_B_lambda(lam_m, T_m)
    val["Hminus_milne_kirchhoff_max_rel_err"] = float(np.max(np.abs(j_milne - j_kirch) / j_kirch))
    # O- Milne-Kirchhoff detailed balance check across 3P channel (400-800 nm)
    lam_o = np.array([400e-9, 532e-9, 650e-9, 800e-9])
    hnu_o = sm.H_P * sm.C_0 / lam_o
    E_eo = hnu_o - sm.EA_O
    v_eo = np.sqrt(2.0 * E_eo / sm.M_E)
    g_Om = 4.0 + 2.0 * math.exp(-254.8 / T_m)
    g_O  = 5.0 + 3.0 * math.exp(-227.7 / T_m) + math.exp(-326.6 / T_m) + 5.0 * math.exp(-22830.0 / T_m) + math.exp(-48620.0 / T_m)
    sig_pdo = sm.sigma_pd_Ominus(lam_o)
    sig_atto = (g_Om / (2.0 * g_O)) * (2.0 * (hnu_o**2) / (sm.M_E**2 * sm.C_0**2 * v_eo**2)) * sig_pdo
    f_vo = 4.0 * math.pi * ((sm.M_E / (2.0 * math.pi * sm.K_B * T_m))**1.5) * (v_eo**2) * np.exp(-E_eo / (sm.K_B * T_m))
    j_milne_o = eq_H["n_e"] * eq_H["n_O"] * (hnu_o / (4.0 * math.pi)) * sig_atto * f_vo * (sm.H_P / sm.M_E) * (sm.C_0 / lam_o**2)
    stim_o = -np.expm1(-hnu_o / (sm.K_B * T_m))
    j_kirch_o = eq_H["n_Om"] * sig_pdo * stim_o * sm.planck_B_lambda(lam_o, T_m)
    val["Ominus_milne_kirchhoff_max_rel_err"] = float(np.max(np.abs(j_milne_o - j_kirch_o) / j_kirch_o))
    val["Hminus_john_850nm_Mb"] = float(sm.sigma_pd_Hminus(850e-9) * 1e22)
    val["Hminus_ohmura_850nm_Mb"] = float(sm.sigma_pd_Hminus_ohmura(850e-9) * 1e22)
    val["Ominus_532nm_Mb"] = float(sm.sigma_pd_Ominus(532e-9) * 1e22)

    # 5. Spherical 5-channel ray-tracing exactness vs BHL Eq. (68), thin, thick BB, 5-ch sum
    lam = np.linspace(200e-9, 800e-9, 60)
    R_t = 0.5e-6
    r_ed = np.linspace(0.0, R_t, 21)
    T_sh = np.full(20, 15000.0)
    ray_tests = {}
    for name, k_val in [("thin_tau_2e_9", 2e-3), ("mid_tau_2", 2e6), ("thick_tau_2e4", 2e10)]:
        k1 = np.full((20, 60), 0.30 * k_val)
        k2 = np.full((20, 60), 0.25 * k_val)
        k3 = np.full((20, 60), 0.20 * k_val)
        ka = np.full((20, 60), 0.15 * k_val)
        k4 = np.full((20, 60), 0.10 * k_val)
        Lt, L1, L2, L3, La, L4, _, _ = sm.raytrace_sphere_5ch(r_ed, T_sh, lam, k1, k2, k3, ka, k4, n_rays=32)
        L_ex = sm.uniform_sphere_exact_L(R_t, 15000.0, lam, np.full(60, k_val))
        L_bb = 4.0 * math.pi**2 * R_t**2 * sm.planck_B_lambda(lam, 15000.0)
        L_th = (4.0 / 3.0) * math.pi * R_t**3 * 4.0 * math.pi * k_val * sm.planck_B_lambda(lam, 15000.0)
        ray_tests[name] = {
            "vs_Eq68_max_rel_err": float(np.max(np.abs(Lt - L_ex) / L_ex)),
            "ch5_sum_max_rel_err": float(np.max(np.abs((L1 + L2 + L3 + La + L4) - Lt) / Lt)),
            "vs_thin_max_rel_err": float(np.max(np.abs(Lt - L_th) / L_th)),
            "vs_BB_max_rel_err": float(np.max(np.abs(Lt - L_bb) / L_bb)),
        }
    val["raytrace_limits"] = ray_tests

    # 6. Adiabatic ideal-gas compression limit: T_max == T0 * (R0/R_min)^2
    ad = sm.simulate_sbsl_cycle(R0=4.5e-6, Pa_atm=1.18, freq=26.5e3, gas="Ar", adiabatic_test=True, rtol=1e-11, atol=1e-13)
    val["adiabatic_limit"] = {
        "T_num_K": ad["T_max"],
        "T_exact_K": ad["T_adiabatic_exact"],
        "rel_err": abs(ad["T_max"] - ad["T_adiabatic_exact"]) / ad["T_adiabatic_exact"],
    }

    assert val["kramers_rel_err_vs_3p692e_2"] < 2e-4
    assert val["SP_to_DH_rel_err"] < 1e-4
    assert val["ideal_saha_rel_err"] < 1e-11
    assert val["neg_ion_charge_neutrality_rel_err"] < 1e-11
    assert val["Hminus_milne_kirchhoff_max_rel_err"] < 1e-13
    assert val["Ominus_milne_kirchhoff_max_rel_err"] < 1e-13
    assert ray_tests["thin_tau_2e_9"]["vs_thin_max_rel_err"] < 1e-8
    assert ray_tests["mid_tau_2"]["vs_Eq68_max_rel_err"] < 1e-13
    assert ray_tests["thick_tau_2e4"]["vs_BB_max_rel_err"] < 1e-11
    assert ray_tests["mid_tau_2"]["ch5_sum_max_rel_err"] < 1e-14
    assert val["adiabatic_limit"]["rel_err"] < 1e-7

    # 7. Four-axis convergence table (production A5 with H-/O- attachment active, one size beyond production)
    base_kw = dict(R0=4.5e-6, Pa_atm=1.35, freq=26.5e3, gas="Ar", liquid="water",
                   enable_vapor=True, dissoc_mode="finite_rate", ipl_mode="SP",
                   enable_attachment=True, att_scale=1.0,
                   uniform_T=False, N_r=16, n_rays=20, N_lam=180, rtol=1e-8, atol=1e-11, n_flash_times=101)
    conv_items = [
        ("conv_prod_Nr16_Nb20_Nl180_rt1e8", dict(base_kw)),
        ("conv_Nr8",    dict(base_kw, N_r=8)),
        ("conv_Nr32",   dict(base_kw, N_r=32)),
        ("conv_Nr64",   dict(base_kw, N_r=64)),
        ("conv_Nb12",   dict(base_kw, n_rays=12)),
        ("conv_Nb32",   dict(base_kw, n_rays=32)),
        ("conv_Nl100",  dict(base_kw, N_lam=100)),
        ("conv_Nl360",  dict(base_kw, N_lam=360)),
        ("conv_rt1e7",  dict(base_kw, rtol=1e-7, atol=1e-10)),
        ("conv_rt1e9",  dict(base_kw, rtol=1e-9, atol=1e-12)),
        ("conv_nt201",  dict(base_kw, n_flash_times=201)),
    ]
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        conv_res = list(ex.map(_run_case, conv_items))
    conv_rows = [r for _, r, _ in conv_res]
    return val, conv_rows


def run_wp2_cancellation_matrix():
    print("[WP2] Running BHL RMP 2002 Sec. V.F error-cancellation factorial matrix (with H-/O- attachment & ablations)...")
    base = dict(R0=4.5e-6, Pa_atm=1.35, freq=26.5e3, gas="Ar", liquid="water",
                enable_attachment=True, att_scale=1.0,
                N_r=16, n_rays=20, N_lam=180, n_flash_times=101)
    items = [
        ("A0_HGL_pureAr_ideal_unif",     dict(base, enable_vapor=False, dissoc_mode="none",        ipl_mode="ideal",  uniform_T=True,  enable_attachment=False)),
        ("A1_pureAr_ideal_radial",       dict(base, enable_vapor=False, dissoc_mode="none",        ipl_mode="ideal",  uniform_T=False, enable_attachment=False)),
        ("A2_pureAr_SP_radial",          dict(base, enable_vapor=False, dissoc_mode="none",        ipl_mode="SP",     uniform_T=False, enable_attachment=False)),
        ("A3_vap_nodiss_ideal_radial",   dict(base, enable_vapor=True,  dissoc_mode="none",        ipl_mode="ideal",  uniform_T=False, enable_attachment=False)),
        ("A4_vap_kinDiss_ideal_radial",  dict(base, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="ideal",  uniform_T=False)),
        ("A4_noAtt_ideal_radial",        dict(base, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="ideal",  uniform_T=False, enable_attachment=False)),
        ("A5_vap_kinDiss_SP_radial",     dict(base, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="SP",     uniform_T=False)),
        ("A5_noAtt_SP_radial",           dict(base, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="SP",     uniform_T=False, enable_attachment=False)),
        ("A5_traceNeg_SP_radial",        dict(base, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="SP",     uniform_T=False, include_neg_ions=False)),
        ("A5_att0p5x_SP_radial",         dict(base, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="SP",     uniform_T=False, att_scale=0.5)),
        ("A5_att_plusOH_SP_radial",      dict(base, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="SP",     uniform_T=False, include_OH_att=True)),
        ("A6_vap_kinDiss_EK_radial",     dict(base, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="EK",     uniform_T=False)),
        ("A7_vap_kinDiss_SPpol_radial",  dict(base, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="SP+pol", uniform_T=False)),
        ("A8_vap_eqDiss_SP_radial",      dict(base, enable_vapor=True,  dissoc_mode="equilibrium", ipl_mode="SP",     uniform_T=False)),
        ("A9_coldWater_278K_SP_radial",  dict(base, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="SP",     uniform_T=False, T0_override=278.15, pv_override=872.0)),
        ("A9_noAtt_278K_SP_radial",      dict(base, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="SP",     uniform_T=False, T0_override=278.15, pv_override=872.0, enable_attachment=False)),
        # BHL RMP 2002 Fig. 44 operating point (R0=5um, Pa=1.30 atm, f=20kHz)
        ("B0_Fig44_HGL_pureAr_ideal",    dict(base, R0=5.0e-6, Pa_atm=1.30, freq=20.0e3, enable_vapor=False, dissoc_mode="none",        ipl_mode="ideal",  uniform_T=True, enable_attachment=False)),
        ("B1_Fig44_vap_kinDiss_SP",      dict(base, R0=5.0e-6, Pa_atm=1.30, freq=20.0e3, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="SP",     uniform_T=False)),
        ("B2_Fig44_vap_kinDiss_SPpol",   dict(base, R0=5.0e-6, Pa_atm=1.30, freq=20.0e3, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="SP+pol", uniform_T=False)),
    ]
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        res = list(ex.map(_run_case, items))
    rows = []
    saved_spec = {}
    for tag, rec, arr in res:
        rows.append(rec)
        if tag in ("A0_HGL_pureAr_ideal_unif", "A5_noAtt_SP_radial", "A5_vap_kinDiss_SP_radial", "A9_coldWater_278K_SP_radial"):
            saved_spec[tag] = arr
    return rows, saved_spec


def run_wp3_water_gas_drive_and_matched(wp2_rows):
    print("[WP3] Running water SBSL 5-channel gas/drive map, attachment s_crit sweep, matched Hopkins (PRL 2005) & vapor diagnostic...")
    base = dict(freq=26.5e3, liquid="water", enable_vapor=True, dissoc_mode="finite_rate",
                ipl_mode="SP", enable_attachment=True, att_scale=1.0,
                uniform_T=False, N_r=16, n_rays=20, N_lam=180, n_flash_times=101)
    items = [
        # Ar drive sweep (R0=4.5 um, plus R0=3.5 & 5.5 um)
        ("W_Ar_Pa1p25_R4p5", dict(base, gas="Ar", R0=4.5e-6, Pa_atm=1.25)),
        ("W_Ar_Pa1p30_R4p5", dict(base, gas="Ar", R0=4.5e-6, Pa_atm=1.30)),
        ("W_Ar_Pa1p35_R4p5", dict(base, gas="Ar", R0=4.5e-6, Pa_atm=1.35)),
        ("W_Ar_Pa1p40_R4p5", dict(base, gas="Ar", R0=4.5e-6, Pa_atm=1.40)),
        ("W_Ar_Pa1p45_R4p5", dict(base, gas="Ar", R0=4.5e-6, Pa_atm=1.45)),
        ("W_Ar_Pa1p35_R3p5", dict(base, gas="Ar", R0=3.5e-6, Pa_atm=1.35)),
        ("W_Ar_Pa1p35_R5p5", dict(base, gas="Ar", R0=5.5e-6, Pa_atm=1.35)),
        # Xe drive sweep
        ("W_Xe_Pa1p25_R4p5", dict(base, gas="Xe", R0=4.5e-6, Pa_atm=1.25)),
        ("W_Xe_Pa1p30_R4p5", dict(base, gas="Xe", R0=4.5e-6, Pa_atm=1.30)),
        ("W_Xe_Pa1p35_R4p5", dict(base, gas="Xe", R0=4.5e-6, Pa_atm=1.35)),
        ("W_Xe_Pa1p40_R4p5", dict(base, gas="Xe", R0=4.5e-6, Pa_atm=1.40)),
        ("W_Xe_Pa1p35_R4p5_cold", dict(base, gas="Xe", R0=4.5e-6, Pa_atm=1.35, T0_override=278.15, pv_override=872.0)),
        # He drive sweep + explicit attachment sensitivity checks on He 1.35 atm
        ("W_He_Pa1p35_R4p5",        dict(base, gas="He", R0=4.5e-6, Pa_atm=1.35)),
        ("W_He_Pa1p35_R4p5_noAtt",  dict(base, gas="He", R0=4.5e-6, Pa_atm=1.35, enable_attachment=False)),
        ("W_He_Pa1p35_R4p5_traceNeg", dict(base, gas="He", R0=4.5e-6, Pa_atm=1.35, include_neg_ions=False)),
        ("W_He_Pa1p35_R4p5_att0p5", dict(base, gas="He", R0=4.5e-6, Pa_atm=1.35, att_scale=0.5)),
        ("W_He_Pa1p35_R4p5_plusOH", dict(base, gas="He", R0=4.5e-6, Pa_atm=1.35, include_OH_att=True)),
        ("W_He_Pa1p45_R4p5",        dict(base, gas="He", R0=4.5e-6, Pa_atm=1.45)),
        ("W_He_Pa1p45_R4p5_cold",   dict(base, gas="He", R0=4.5e-6, Pa_atm=1.45, T0_override=278.15, pv_override=872.0)),
    ]
    # Matched experimental water-SBSL cases from Hopkins, Putterman, Kappus, Suslick & Camara (PRL 95, 254301, 2005 Figs. 1-3)
    matched_items = [
        ("Exp_Hopkins05_Xe_4torr_1C",  dict(base, gas="Xe", liquid="water_1C", R0=6.4e-6, Pa_atm=1.75, freq=39.7e3, t_window_ns=2.0)),
        ("Exp_Hopkins05_Xe_50torr_1C", dict(base, gas="Xe", liquid="water_1C", R0=7.8e-6, Pa_atm=1.53, freq=39.7e3, t_window_ns=2.5)),
        ("Exp_Hopkins05_Xe_4torr_20C", dict(base, gas="Xe", liquid="water",    R0=4.5e-6, Pa_atm=1.50, freq=39.5e3, t_window_ns=1.5)),
        ("Exp_Hopkins05_Xe_4torr_20C_noAtt", dict(base, gas="Xe", liquid="water", R0=4.5e-6, Pa_atm=1.50, freq=39.5e3, t_window_ns=1.5, enable_attachment=False)),
    ]
    # Attachment cross-section threshold sweep (reusing already-run s=0.5/1.0 points)
    att_extra_items = [
        ("Att_Ar135_s0p00",      dict(base, gas="Ar", R0=4.5e-6, Pa_atm=1.35, att_scale=0.0)),
        ("Att_Ar135_s0p25",      dict(base, gas="Ar", R0=4.5e-6, Pa_atm=1.35, att_scale=0.25)),
        ("Att_Ar135_s0p75",      dict(base, gas="Ar", R0=4.5e-6, Pa_atm=1.35, att_scale=0.75)),
        ("Att_He135_s0p00",      dict(base, gas="He", R0=4.5e-6, Pa_atm=1.35, att_scale=0.0)),
        ("Att_He135_s0p25",      dict(base, gas="He", R0=4.5e-6, Pa_atm=1.35, att_scale=0.25)),
        ("Att_He135_s0p75",      dict(base, gas="He", R0=4.5e-6, Pa_atm=1.35, att_scale=0.75)),
        ("Att_He145_s0p00",      dict(base, gas="He", R0=4.5e-6, Pa_atm=1.45, att_scale=0.0)),
        ("Att_He145_s0p25",      dict(base, gas="He", R0=4.5e-6, Pa_atm=1.45, att_scale=0.25)),
        ("Att_He145_s0p50",      dict(base, gas="He", R0=4.5e-6, Pa_atm=1.45, att_scale=0.50)),
        ("Att_He145_s0p75",      dict(base, gas="He", R0=4.5e-6, Pa_atm=1.45, att_scale=0.75)),
        ("Att_He145_278K_s0p00", dict(base, gas="He", R0=4.5e-6, Pa_atm=1.45, att_scale=0.0,  T0_override=278.15, pv_override=872.0)),
        ("Att_He145_278K_s0p50", dict(base, gas="He", R0=4.5e-6, Pa_atm=1.45, att_scale=0.50, T0_override=278.15, pv_override=872.0)),
        ("Att_He145_278K_s1p50", dict(base, gas="He", R0=4.5e-6, Pa_atm=1.45, att_scale=1.50, T0_override=278.15, pv_override=872.0)),
        ("Att_He145_278K_s2p00", dict(base, gas="He", R0=4.5e-6, Pa_atm=1.45, att_scale=2.00, T0_override=278.15, pv_override=872.0)),
    ]
    # Warm-water trapped-vapor diagnostic sensitivity (scaling p_v by fv in {0.50, 0.35, 0.25}; baseline fv=1.0 reused)
    vap_extra_items = [
        ("Vap_Xe20C_fv0p50", dict(base, gas="Xe", R0=4.5e-6, Pa_atm=1.50, freq=39.5e3, t_window_ns=1.5, pv_override=2338.0 * 0.50)),
        ("Vap_Xe20C_fv0p35", dict(base, gas="Xe", R0=4.5e-6, Pa_atm=1.50, freq=39.5e3, t_window_ns=1.5, pv_override=2338.0 * 0.35)),
        ("Vap_Xe20C_fv0p25", dict(base, gas="Xe", R0=4.5e-6, Pa_atm=1.50, freq=39.5e3, t_window_ns=1.5, pv_override=2338.0 * 0.25)),
        ("Vap_Ar20C_fv0p50", dict(base, gas="Ar", R0=4.5e-6, Pa_atm=1.35, freq=26.5e3, t_window_ns=1.2, pv_override=2338.0 * 0.50)),
        ("Vap_Ar20C_fv0p35", dict(base, gas="Ar", R0=4.5e-6, Pa_atm=1.35, freq=26.5e3, t_window_ns=1.2, pv_override=2338.0 * 0.35)),
        ("Vap_Ar20C_fv0p25", dict(base, gas="Ar", R0=4.5e-6, Pa_atm=1.35, freq=26.5e3, t_window_ns=1.2, pv_override=2338.0 * 0.25)),
    ]
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        res = list(ex.map(_run_case, items))
        res_m = list(ex.map(_run_case, matched_items))
        res_att = list(ex.map(_run_case, att_extra_items))
        res_vap = list(ex.map(_run_case, vap_extra_items))
    rows = []
    saved_spec = {}
    row_by_tag = {r["tag"]: r for r in wp2_rows}
    for tag, rec, arr in res:
        rows.append(rec)
        row_by_tag[tag] = rec
        if tag in ("W_Xe_Pa1p35_R4p5", "W_Xe_Pa1p35_R4p5_cold", "W_He_Pa1p35_R4p5", "W_He_Pa1p45_R4p5_cold"):
            saved_spec[tag] = arr
    matched_rows = []
    for tag, rec, arr in res_m:
        matched_rows.append(rec)
        row_by_tag[tag] = rec
        if tag in ("Exp_Hopkins05_Xe_4torr_1C", "Exp_Hopkins05_Xe_50torr_1C", "Exp_Hopkins05_Xe_4torr_20C"):
            saved_spec[tag] = arr
    for tag, rec, _ in res_att:
        row_by_tag[tag] = rec
    for tag, rec, _ in res_vap:
        row_by_tag[tag] = rec

    # Assemble clean ordered attachment sensitivity table + exact s_crit & spectral shift metrics
    def _clone_series(src_tag, new_tag, series_name):
        d = dict(row_by_tag[src_tag])
        d["tag"] = new_tag
        d["series"] = series_name
        d["P600_over_P300"] = d["P_600nm_W_nm"] / max(d["P_300nm_W_nm"], 1e-300)
        return d

    att_series_spec = [
        ("Ar_1p35_293K", [
            ("Att_Ar135_s0p00", "Att_Ar135_s0p00"),
            ("Att_Ar135_s0p25", "Att_Ar135_s0p25"),
            ("A5_att0p5x_SP_radial", "Att_Ar135_s0p50"),
            ("Att_Ar135_s0p75", "Att_Ar135_s0p75"),
            ("A5_vap_kinDiss_SP_radial", "Att_Ar135_s1p00"),
        ]),
        ("He_1p35_293K", [
            ("Att_He135_s0p00", "Att_He135_s0p00"),
            ("Att_He135_s0p25", "Att_He135_s0p25"),
            ("W_He_Pa1p35_R4p5_att0p5", "Att_He135_s0p50"),
            ("Att_He135_s0p75", "Att_He135_s0p75"),
            ("W_He_Pa1p35_R4p5", "Att_He135_s1p00"),
        ]),
        ("He_1p45_293K", [
            ("Att_He145_s0p00", "Att_He145_s0p00"),
            ("Att_He145_s0p25", "Att_He145_s0p25"),
            ("Att_He145_s0p50", "Att_He145_s0p50"),
            ("Att_He145_s0p75", "Att_He145_s0p75"),
            ("W_He_Pa1p45_R4p5", "Att_He145_s1p00"),
        ]),
        ("He_1p45_278K", [
            ("Att_He145_278K_s0p00", "Att_He145_278K_s0p00"),
            ("Att_He145_278K_s0p50", "Att_He145_278K_s0p50"),
            ("W_He_Pa1p45_R4p5_cold", "Att_He145_278K_s1p00"),
            ("Att_He145_278K_s1p50", "Att_He145_278K_s1p50"),
            ("Att_He145_278K_s2p00", "Att_He145_278K_s2p00"),
        ]),
    ]
    att_sens_rows = []
    att_thresholds = {}
    for sname, pairs in att_series_spec:
        srows = [_clone_series(src, nt, sname) for src, nt in pairs]
        att_sens_rows.extend(srows)
        s_arr = np.array([r["att_scale"] for r in srows])
        d_arr = np.array([r["f_fb_tot"] - r["f_en_ff"] for r in srows])
        idx = int(np.where(np.diff(np.sign(d_arr)) > 0)[0][0])
        s_interp = float(s_arr[idx] - d_arr[idx] * (s_arr[idx + 1] - s_arr[idx]) / (d_arr[idx + 1] - d_arr[idx]))
        r0 = srows[0]
        r1 = [r for r in srows if abs(r["att_scale"] - 1.0) < 1e-6][0]
        s_analytic = float((r1["f_en_ff"] - r1["f_ei_fb"]) / max(r1["f_att_fb"], 1e-30))
        att_thresholds[sname] = {
            "s_crit_analytic": round(s_analytic, 4),
            "s_crit_interp": round(s_interp, 4),
            "T_color_s0_K": r0["T_color_K"],
            "T_color_s1_K": r1["T_color_K"],
            "dT_color_K": r1["T_color_K"] - r0["T_color_K"],
            "P600_over_P300_s0": round(r0["P600_over_P300"], 4),
            "P600_over_P300_s1": round(r1["P600_over_P300"], 4),
        }

    # Assemble clean ordered trapped-vapor sensitivity table
    vap_sens_rows = []
    for series_name, src_tag, fv in [
        ("Hopkins05_Xe_4torr_20C", "Exp_Hopkins05_Xe_4torr_20C", 1.00),
        ("Hopkins05_Xe_4torr_20C", "Vap_Xe20C_fv0p50", 0.50),
        ("Hopkins05_Xe_4torr_20C", "Vap_Xe20C_fv0p35", 0.35),
        ("Hopkins05_Xe_4torr_20C", "Vap_Xe20C_fv0p25", 0.25),
        ("Warm_Ar_1p35atm_293K",   "A5_vap_kinDiss_SP_radial", 1.00),
        ("Warm_Ar_1p35atm_293K",   "Vap_Ar20C_fv0p50", 0.50),
        ("Warm_Ar_1p35atm_293K",   "Vap_Ar20C_fv0p35", 0.35),
        ("Warm_Ar_1p35atm_293K",   "Vap_Ar20C_fv0p25", 0.25),
    ]:
        d = dict(row_by_tag[src_tag])
        d["series"] = series_name
        d["pv_scale"] = fv
        vap_sens_rows.append(d)

    return rows, matched_rows, att_sens_rows, att_thresholds, vap_sens_rows, saved_spec


def run_wp4_h2so4_lines_and_lte_bound():
    print("[WP4] Running 85% H2SO4 nominal sweep, Mie-matched PRL 2005/2006 runs, & LTE/non-LTE Ar II slab scan...")
    # Nominal drive sweep (with unclipped flash windows and pure ionic Ar II contrast)
    base = dict(R0=14.0e-6, freq=28.0e3, gas="Ar", liquid="h2so4_85",
                enable_vapor=True, dissoc_mode="finite_rate", ipl_mode="SP",
                enable_attachment=True, att_scale=1.0,
                uniform_T=False, N_r=16, n_rays=20, N_lam=600, lam_min_nm=210.0, lam_max_nm=860.0,
                n_flash_times=91)
    items = [
        ("H2SO4_Ar_Pa1p25", dict(base, Pa_atm=1.25, t_window_ns=16.0)),
        ("H2SO4_Ar_Pa1p35", dict(base, Pa_atm=1.35, t_window_ns=12.0)),
        ("H2SO4_Ar_Pa1p45", dict(base, Pa_atm=1.45, t_window_ns=8.0)),
        ("H2SO4_Ar_Pa1p60", dict(base, Pa_atm=1.60, t_window_ns=6.0)),
        ("H2SO4_Ar_Pa1p80", dict(base, Pa_atm=1.80, t_window_ns=6.0)),
        ("H2SO4_Ar_Pa2p00", dict(base, Pa_atm=2.00, t_window_ns=6.0)),
        ("H2SO4_Ar_Pa2p20", dict(base, Pa_atm=2.20, t_window_ns=6.0)),
        ("H2SO4_Ar_Pa2p50", dict(base, Pa_atm=2.50, t_window_ns=6.0)),
        # Converging-shock hot-core LTE tests
        ("H2SO4_Ar_Pa1p45_core2x", dict(base, Pa_atm=1.45, core_boost=2.0, r_core_frac=0.22, t_window_ns=10.0)),
        ("H2SO4_Ar_Pa1p45_core3x", dict(base, Pa_atm=1.45, core_boost=3.0, r_core_frac=0.20, t_window_ns=12.0)),
        ("H2SO4_Ar_Pa2p20_core2x", dict(base, Pa_atm=2.20, core_boost=2.0, r_core_frac=0.22, t_window_ns=6.0)),
        # Nominal Xe in H2SO4 at Pa=1.70 atm
        ("H2SO4_Xe_Pa1p70", dict(base, gas="Xe", Pa_atm=1.70, t_window_ns=14.0)),
    ]

    # Mie-matched effective (R0, Pa_eff) runs from Flannigan et al. PRL 96, 204301 (2006) Fig. 3,
    # continuum-radiance-matched effective radial drive for Flannigan & Suslick PRL 95, 044301 (2005) Fig. 1 (~5.5 pW/nm at 450 nm),
    # and Hopkins et al. PRL 95, 254301 (2005) Figs. 1-3 (85% H2SO4: mu=25 mPa s, rho=1800, sigma=55 mN/m)
    base_m = dict(base, liquid="h2so4_85_hopkins")
    matched_sa_items = [
        ("Flannigan06_Ar_dim_1p4bar",      dict(base_m, gas="Ar", R0=13.0e-6, Pa_atm=1.40  / 1.01325, freq=28.0e3, t_window_ns=12.0)),
        ("Flannigan05_Fig1_radMatch_R14",  dict(base_m, gas="Ar", R0=14.0e-6, Pa_atm=1.50  / 1.01325, freq=28.0e3, t_window_ns=12.0)),
        ("Flannigan05_Fig1_radMatch_R15",  dict(base_m, gas="Ar", R0=15.0e-6, Pa_atm=1.505 / 1.01325, freq=28.0e3, t_window_ns=12.0)),
        ("Flannigan06_Ar_bright_1p7bar",   dict(base_m, gas="Ar", R0=17.0e-6, Pa_atm=1.70  / 1.01325, freq=28.0e3, t_window_ns=12.0)),
        ("Hopkins05_Xe_4torr_SA",          dict(base_m, gas="Xe", R0=5.5e-6,  Pa_atm=1.65,            freq=37.8e3, t_window_ns=4.0)),
        ("Hopkins05_Xe_50torr_SA",         dict(base_m, gas="Xe", R0=16.0e-6, Pa_atm=1.60,            freq=37.8e3, t_window_ns=24.0)),
    ]

    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        res = list(ex.map(_run_case, items))
        res_sa = list(ex.map(_run_case, matched_sa_items))

    rows = []
    saved_spec = {}
    for tag, rec, arr in res:
        rows.append(rec)
        if tag in ("H2SO4_Ar_Pa1p25", "H2SO4_Ar_Pa1p45", "H2SO4_Ar_Pa1p80", "H2SO4_Ar_Pa2p20", "H2SO4_Ar_Pa1p45_core3x"):
            saved_spec[tag] = arr
    matched_sa_rows = []
    for tag, rec, arr in res_sa:
        matched_sa_rows.append(rec)
        if tag in ("Flannigan06_Ar_dim_1p4bar", "Flannigan05_Fig1_radMatch_R14", "Flannigan06_Ar_bright_1p7bar", "Hopkins05_Xe_50torr_SA"):
            saved_spec[tag] = arr

    # Diagnostic uniform-slab LTE vs imposed-T_e Ar II (37.1 eV) sensitivity scan (fine 0.1 nm grid)
    lam_fine = np.concatenate([
        np.linspace(430.0, 495.0, 651),
        np.linspace(745.0, 825.0, 401),
    ]) * 1e-9
    lam_f_nm = lam_fine * 1e9
    m_ar2 = (lam_f_nm >= 430.0) & (lam_f_nm <= 495.0)
    m_ar1 = (lam_f_nm >= 745.0) & (lam_f_nm <= 825.0)

    lte_scan = []
    R_ref = 2.0e-6
    r_ed = np.linspace(0.0, R_ref, 17)
    N_r_l = 16
    for n_cm3 in [1.0e19, 1.0e20, 1.0e21]:
        n_m3 = n_cm3 * 1e6
        for T_k in [10000, 12000, 15000, 18000, 22000, 26000, 32000, 40000]:
            eq = sm.solve_plasma_equilibrium(float(T_k), n_m3, 0.0, gas="Ar", enable_dissoc=False, ipl_mode="SP", include_neg_ions=False)
            k1, k2, k3, ka, k4, k4i = sm.opacities_5channel(lam_fine, float(T_k), eq, gas="Ar", include_lines=True, enable_attachment=False)
            Lt, L1, L2, L3, La, L4, L4i, tauc = sm.raytrace_sphere_5ch(
                r_ed, np.full(N_r_l, float(T_k)), lam_fine,
                np.tile(k1, (N_r_l, 1)), np.tile(k2, (N_r_l, 1)),
                np.tile(k3, (N_r_l, 1)), np.tile(ka, (N_r_l, 1)),
                np.tile(k4, (N_r_l, 1)), k_bb_ion_s=np.tile(k4i, (N_r_l, 1)), n_rays=20
            )
            Lc = L1 + L2 + L3 + La
            lcr_1 = float(np.max(L4[m_ar1] / np.maximum(Lc[m_ar1], 1e-300)))
            lcr_2_tot = float(np.max(L4[m_ar2] / np.maximum(Lc[m_ar2], 1e-300)))
            lcr_2_ion = float(np.max(L4i[m_ar2] / np.maximum(Lc[m_ar2], 1e-300)))
            ne = eq["n_e"]
            fwhm_ar1_nm = 0.150 * (ne / 1e23) * ((T_k / 1e4)**0.2) + 0.085 * (eq["n_g0"] / 1e26) * ((T_k / 1e4)**0.3)
            fwhm_ar2_nm = 0.038 * (ne / 1e23) * ((T_k / 1e4)**0.2) + 0.045 * (eq["n_g0"] / 1e26) * ((T_k / 1e4)**0.3)
            g1_z = 4.0 + 2.0 * math.exp(-0.1775 * sm.EV_J / (sm.K_B * T_k))
            frac_ar2_4p = (eq["n_g1"] / n_m3) * (8.0 / g1_z) * math.exp(-21.14 * sm.EV_J / (sm.K_B * T_k))
            lte_scan.append({
                "n_Ar_cm3": n_cm3, "T_K": T_k, "ne_cm3": ne * 1e-6, "alpha_ion": eq["alpha_g"],
                "dI1_eV": eq["dI1_eV"], "tau_460nm": float(tauc[int(np.argmin(np.abs(lam_f_nm - 460.0)))]),
                "LCR_ArI_nir": lcr_1, "LCR_430_495": lcr_2_tot, "LCR_ArII_pure": lcr_2_ion,
                "fwhm_ArI_nm": fwhm_ar1_nm, "fwhm_ArII_nm": fwhm_ar2_nm,
                "frac_ArII_37eV": frac_ar2_4p,
            })

    # Imposed-T_e diagnostic sensitivity scan at T_gas = 15,000 K, n_Ar = 1e20 cm^-3 (both thin and exact RT)
    nonlte_scan = []
    n_m3_ref = 1.0e26
    eq_15k = sm.solve_plasma_equilibrium(15000.0, n_m3_ref, 0.0, gas="Ar", enable_dissoc=False, ipl_mode="SP", include_neg_ions=False)
    for T_e in [15000, 18000, 22000, 26000, 32000, 40000]:
        k1, k2, k3, ka, k4, k4i = sm.opacities_5channel(lam_fine, 15000.0, eq_15k, gas="Ar", include_lines=True, T_exc_lines=float(T_e), enable_attachment=False)
        B_gas = sm.planck_B_lambda(lam_fine, 15000.0)
        B_exc = sm.planck_B_lambda(lam_fine, float(T_e))
        k_cont = k1 + k2 + k3 + ka
        k_tot = k_cont + k4
        # Optically thin emissivity ratio
        j_cont = k_cont * B_gas
        j_line = k4 * B_exc
        j_ion  = k4i * B_exc
        lcr_1_thin = float(np.max(j_line[m_ar1] / np.maximum(j_cont[m_ar1], 1e-300)))
        lcr_2_thin = float(np.max(j_line[m_ar2] / np.maximum(j_cont[m_ar2], 1e-300)))
        lcr_2_ion_thin = float(np.max(j_ion[m_ar2] / np.maximum(j_cont[m_ar2], 1e-300)))
        # Exact uniform-sphere ray-traced excess line-to-continuum contrast with continuum source B_gas and line source B_exc
        def _f_esc(x_arr):
            return np.where(
                x_arr < 1e-4,
                (4.0 / 3.0) * x_arr - x_arr**2 + (8.0 / 15.0) * x_arr**3,
                1.0 + np.exp(-2.0 * x_arr) / np.maximum(x_arr, 1e-30) + np.expm1(-2.0 * x_arr) / np.maximum(2.0 * x_arr**2, 1e-30),
            )
        L_cont0 = B_gas * _f_esc(k_cont * R_ref)
        L_tot_rt = ((k_cont * B_gas + k4 * B_exc) / np.maximum(k_tot, 1e-300)) * _f_esc(k_tot * R_ref)
        k_tot_i = k_cont + k4i
        L_tot_i_rt = ((k_cont * B_gas + k4i * B_exc) / np.maximum(k_tot_i, 1e-300)) * _f_esc(k_tot_i * R_ref)
        lcr_1_rt = float(np.max((L_tot_rt[m_ar1] - L_cont0[m_ar1]) / np.maximum(L_cont0[m_ar1], 1e-300)))
        lcr_2_rt = float(np.max((L_tot_rt[m_ar2] - L_cont0[m_ar2]) / np.maximum(L_cont0[m_ar2], 1e-300)))
        lcr_2_ion_rt = float(np.max((L_tot_i_rt[m_ar2] - L_cont0[m_ar2]) / np.maximum(L_cont0[m_ar2], 1e-300)))
        tau_ar2_pk = float(np.max(2.0 * k4i[m_ar2] * R_ref))
        nonlte_scan.append({
            "T_gas_K": 15000, "T_e_exc_K": T_e, "n_Ar_cm3": 1e20,
            "ne_cm3": eq_15k["n_e"] * 1e-6,
            "tau_ArII_pk": tau_ar2_pk,
            "LCR_ArI_nir_thin": lcr_1_thin, "LCR_ArI_nir_RT": lcr_1_rt,
            "LCR_430_495_thin": lcr_2_thin, "LCR_430_495_RT": lcr_2_rt,
            "LCR_ArII_pure_thin": lcr_2_ion_thin, "LCR_ArII_pure_RT": lcr_2_ion_rt,
        })

    return rows, matched_sa_rows, saved_spec, lte_scan, nonlte_scan


def main():
    t_start = time.time()
    val, conv_rows = run_wp1_validation_and_convergence()
    wp2_rows, wp2_spec = run_wp2_cancellation_matrix()
    wp3_rows, wp3_matched, wp3_att_sens, wp3_att_thresh, wp3_vap_sens, wp3_spec = run_wp3_water_gas_drive_and_matched(wp2_rows)
    wp4_rows, wp4_matched, wp4_spec, lte_scan, nonlte_scan = run_wp4_h2so4_lines_and_lte_bound()

    # Save compact CSVs (preserving all original filenames + adding matched-experiment & sensitivity CSVs)
    pd.DataFrame(conv_rows).to_csv(os.path.join(DATA_DIR, "wp1_convergence.csv"), index=False)
    pd.DataFrame(wp2_rows).to_csv(os.path.join(DATA_DIR, "wp2_cancellation_matrix.csv"), index=False)
    pd.DataFrame(wp3_rows).to_csv(os.path.join(DATA_DIR, "wp3_water_gas_drive.csv"), index=False)
    pd.DataFrame(wp3_matched).to_csv(os.path.join(DATA_DIR, "wp3_water_matched_experiments.csv"), index=False)
    pd.DataFrame(wp3_att_sens).to_csv(os.path.join(DATA_DIR, "wp3_attachment_sensitivity.csv"), index=False)
    pd.DataFrame(wp3_vap_sens).to_csv(os.path.join(DATA_DIR, "wp3_vapor_sensitivity.csv"), index=False)
    pd.DataFrame(wp4_rows).to_csv(os.path.join(DATA_DIR, "wp4_h2so4_crossover.csv"), index=False)
    pd.DataFrame(wp4_matched).to_csv(os.path.join(DATA_DIR, "wp4_h2so4_matched.csv"), index=False)
    pd.DataFrame(lte_scan).to_csv(os.path.join(DATA_DIR, "wp4_lte_ar2_scan.csv"), index=False)
    pd.DataFrame(nonlte_scan).to_csv(os.path.join(DATA_DIR, "wp4_nonlte_ar2_scan.csv"), index=False)

    # Save representative spectral profiles (compact JSON)
    all_specs = {}
    for d in (wp2_spec, wp3_spec, wp4_spec):
        for k, arr in d.items():
            all_specs[k] = {
                "lam_nm": np.round(arr["lam_nm"], 2).tolist(),
                "E_tot":    [float(f"{x:.4e}") for x in arr["E_lam_tot"]],
                "E_ei":     [float(f"{x:.4e}") for x in arr["E_lam_ei"]],
                "E_en":     [float(f"{x:.4e}") for x in arr["E_lam_en"]],
                "E_fb_ei":  [float(f"{x:.4e}") for x in arr["E_lam_fb_ei"]],
                "E_att":    [float(f"{x:.4e}") for x in arr["E_lam_att"]],
                "E_bb":     [float(f"{x:.4e}") for x in arr["E_lam_bb"]],
                "P_W_nm":   [float(f"{x:.4e}") for x in arr["P_lam_W_nm"]],
            }
    with open(os.path.join(DATA_DIR, "representative_spectra.json"), "w") as f:
        json.dump(all_specs, f)

    summary = {
        "total_wall_s": round(time.time() - t_start, 2),
        "wp1_validation": val,
        "wp1_convergence": conv_rows,
        "wp2_cancellation_matrix": wp2_rows,
        "wp3_water_gas_drive": wp3_rows,
        "wp3_water_matched_experiments": wp3_matched,
        "wp3_attachment_sensitivity": wp3_att_sens,
        "wp3_attachment_thresholds": wp3_att_thresh,
        "wp3_vapor_sensitivity": wp3_vap_sens,
        "wp4_h2so4_crossover": wp4_rows,
        "wp4_h2so4_matched": wp4_matched,
        "wp4_lte_ar2_scan": lte_scan,
        "wp4_nonlte_ar2_scan": nonlte_scan,
    }
    with open(os.path.join(HERE, "results_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print(f"\n=== ALL 4 WORK PACKAGES COMPLETE IN {summary['total_wall_s']:.2f}s ===")
    print("\n--- WP1 CONVERGENCE ---")
    for r in conv_rows:
        print(f"  {r['tag']:32s} Tm={r['T_mean_max_K']:6.0f}K Tc={r['T_core_max_K']:6.0f}K Nph={r['N_photons']:.3e} FWHM={r['fwhm_vis_ps']:5.1f}ps f=(ei:{r['f_ei_ff']:.3f}, en:{r['f_en_ff']:.3f}, fb_ei:{r['f_ei_fb']:.3f}, att:{r['f_att_fb']:.3f}, fb_tot:{r['f_fb_tot']:.3f}, bb:{r['f_bb']:.3f})")

    print("\n--- WP2 ERROR-CANCELLATION MATRIX ---")
    for r in wp2_rows:
        print(f"  {r['tag']:28s} xw={r['x_H2O_collapse']:.3f} ad={r['alpha_diss1_pk']:.2f} Tm={r['T_mean_max_K']:5.0f}K Tc={r['T_core_max_K']:5.0f}K dI={r['dI1_max_eV']:.2f}eV ne={r['ne_core_max_cm3']:.2e} Nph={r['N_photons']:.2e} FWHM={r['fwhm_vis_ps']:4.0f}ps(R/UV={r['fwhm_red_over_uv']:.2f}) tau4={r['tau_400nm_pk']:.3f} f=(ei:{r['f_ei_ff']:.2f}, en:{r['f_en_ff']:.2f}, fb_ei:{r['f_ei_fb']:.2f}, att:{r['f_att_fb']:.2f}, fb_tot:{r['f_fb_tot']:.2f})")

    print("\n--- WP3 WATER GAS & DRIVE MAP ---")
    for r in wp3_rows:
        print(f"  {r['tag']:26s} Tc={r['T_core_max_K']:5.0f}K xw={r['x_H2O_collapse']:.3f} Nph={r['N_photons']:.2e} FWHM={r['fwhm_vis_ps']:4.0f}ps tau4={r['tau_400nm_pk']:.3f} f=(ei:{r['f_ei_ff']:.2f}, en:{r['f_en_ff']:.2f}, fb_ei:{r['f_ei_fb']:.2f}, att:{r['f_att_fb']:.2f}, fb_tot:{r['f_fb_tot']:.2f})")

    print("\n--- WP3 ATTACHMENT THRESHOLDS (s_crit) & SPECTRAL BLUESHIFT ---")
    for k, v in wp3_att_thresh.items():
        print(f"  {k:16s} s_crit_ana={v['s_crit_analytic']:.3f} s_crit_int={v['s_crit_interp']:.3f} Tcol={v['T_color_s0_K']:.0f}->{v['T_color_s1_K']:.0f}K ({v['dT_color_K']:+.0f}K) P600/P300={v['P600_over_P300_s0']:.3f}->{v['P600_over_P300_s1']:.3f}")

    print("\n--- WP3 MATCHED WATER EXPERIMENTS (HOPKINS ET AL. PRL 2005) ---")
    for r in wp3_matched:
        print(f"  {r['tag']:32s} Rm/R0={r['R_max_over_R0']:.2f} Tc={r['T_core_max_K']:5.0f}K xw={r['x_H2O_collapse']:.3f} Nph={r['N_photons']:.2e} FWHM={r['fwhm_vis_ps']:4.0f}ps P300={r['P_300nm_W_nm']:.2e} P400={r['P_400nm_W_nm']:.2e} P600={r['P_600nm_W_nm']:.2e} W/nm f=(en:{r['f_en_ff']:.2f}, fb_ei:{r['f_ei_fb']:.2f}, att:{r['f_att_fb']:.2f}, fb_tot:{r['f_fb_tot']:.2f})")

    print("\n--- WP3 WARM-WATER TRAPPED-VAPOR SENSITIVITY DIAGNOSTIC ---")
    for r in wp3_vap_sens:
        print(f"  {r['series']:24s} fv={r['pv_scale']:.2f} xw={r['x_H2O_collapse']:.3f} ad={r['alpha_diss1_pk']:.2f} Tc={r['T_core_max_K']:5.0f}K Nph={r['N_photons']:.3e} FWHM={r['fwhm_vis_ps']:5.1f}ps P400={r['P_400nm_W_nm']:.2e} f=(ei:{r['f_ei_ff']:.2f}, en:{r['f_en_ff']:.2f}, fb_ei:{r['f_ei_fb']:.2f}, att:{r['f_att_fb']:.2f}, fb_tot:{r['f_fb_tot']:.2f})")

    print("\n--- WP4 H2SO4 NOMINAL SWEEP ---")
    for r in wp4_rows:
        print(f"  {r['tag']:24s} Tc={r['T_core_max_K']:5.0f}K ne={r['ne_core_max_cm3']:.2e} Nph={r['N_photons']:.2e} FWHM={r['fwhm_vis_ps']:5.0f}ps(clip={r['fwhm_clipped']}) tau4={r['tau_400nm_pk']:.3f} f=(ei:{r['f_ei_ff']:.2f}, en:{r['f_en_ff']:.2f}, fb:{r['f_fb_tot']:.2f}, bb:{r['f_bb']:.2f}) LCR=(763:{r['LCR_ArI_763']:.3f}, 811:{r['LCR_ArI_811']:.3f}, XeI:{r['LCR_XeI_nir']:.2f}, 430-495:{r['LCR_430_495']:.2e}, ArII_pure:{r['LCR_ArII_pure']:.2e})")

    print("\n--- WP4 H2SO4 MIE- & RADIANCE-MATCHED EXPERIMENTS (FLANNIGAN PRL 2005/2006 / HOPKINS PRL 2005) ---")
    for r in wp4_matched:
        print(f"  {r['tag']:30s} Rm/R0={r['R_max_over_R0']:.2f} Rc={r['R_min_um']:.2f}um Tc={r['T_core_max_K']:5.0f}K Pmax={r['p_max_GPa']*1e4:5.0f}bar FWHM={r['fwhm_vis_ps']:5.0f}ps(clip={r['fwhm_clipped']}) P450={r['P_450nm_W_nm']:.2e} P763={r['P_763_peak_W_nm']:.2e} P811={r['P_811_peak_W_nm']:.2e} w763={r['fwhm_ArI_763_pk_nm']:.2f}nm LCR=(763:{r['LCR_ArI_763']:.2f}, 811:{r['LCR_ArI_811']:.2f}, XeI:{r['LCR_XeI_nir']:.2f}, ArII_pure:{r['LCR_ArII_pure']:.2e})")

    print("\n--- WP4 LTE Ar II SCAN (n_Ar = 1e20 cm^-3) ---")
    for r in lte_scan:
        if abs(r["n_Ar_cm3"] - 1e20) < 1e18:
            print(f"  T={r['T_K']:5d}K ne={r['ne_cm3']:.2e} tau460={r['tau_460nm']:.3f} fwhm1={r['fwhm_ArI_nm']:.2f}nm fwhm2={r['fwhm_ArII_nm']:.2f}nm LCR=(ArI:{r['LCR_ArI_nir']:.2e}, 430-495:{r['LCR_430_495']:.2e}, ArII_pure:{r['LCR_ArII_pure']:.2e})")

    print("\n--- WP4 NON-LTE HOT-ELECTRON SLAB DIAGNOSTIC (T_gas=15,000K, n_Ar=1e20 cm^-3) ---")
    for r in nonlte_scan:
        print(f"  T_e={r['T_e_exc_K']:5d}K tau_ArII={r['tau_ArII_pk']:.4f} LCR_ArI=(thin:{r['LCR_ArI_nir_thin']:.1f}, RT:{r['LCR_ArI_nir_RT']:.1f}) LCR_430_495=(thin:{r['LCR_430_495_thin']:.3f}, RT:{r['LCR_430_495_RT']:.3f}) LCR_ArII_pure=(thin:{r['LCR_ArII_pure_thin']:.3f}, RT:{r['LCR_ArII_pure_RT']:.3f})")


if __name__ == "__main__":
    main()

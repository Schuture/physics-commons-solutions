#!/usr/bin/env python3
"""
run_all.py — Complete reproducible study & verification pipeline for PC-000332
(Quantitative radiative mechanism of single-bubble sonoluminescence).

Runs 4 work packages in parallel (<= 3 CPU cores, OMP_NUM_THREADS=1):
  WP1: Exact analytical limiting-case tests & 4-axis resolution convergence (one size beyond production).
  WP2: BHL RMP 2002 Sec. V.F error-cancellation factorial matrix (H2O vapor/dissociation vs dense-plasma IPL).
  WP3: Water SBSL noble-gas (Ar, Xe, He) & acoustic drive dominance map vs published benchmarks.
  WP4: Nonaqueous 85% H2SO4 (Flannigan & Suslick PRL 2005) line-to-continuum crossover & LTE/non-LTE Ar II bound.

Outputs compact JSON + CSVs into submission/PC-000332/.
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
    print("[WP1] Running exact analytical limiting cases & convergence table...")
    val = {}
    # 1. Kramers e-i constant vs textbook CGS 3.692e8 cm^5 = 3.692e-2 m^5
    c_k_nu = sm.C_KRAMERS * (sm.C_0**3)
    val["kramers_C_nu_SI"] = c_k_nu
    val["kramers_rel_err_vs_3p692e_2"] = abs(c_k_nu - 3.692e-2) / 3.692e-2

    # 2. Stewart-Pyatt exact low-density Debye-Huckel & high-density ion-sphere limits
    dI_dh, _ = sm.compute_ipl(15000.0, 1e16, 1e16, 0.0, 1e24, 0.0, "Ar", "DH")
    dI_sp_lo, _ = sm.compute_ipl(15000.0, 1e16, 1e16, 0.0, 1e24, 0.0, "Ar", "SP")
    val["SP_to_DH_rel_err"] = abs(dI_sp_lo - dI_dh) / dI_dh
    # Ideal Saha check (dI = 0 exact)
    eq_id = sm.solve_plasma_equilibrium(15000.0, 1e27, 0.0, "Ar", False, "ideal")
    saha_exact = (2.0 * (4.0 + 2.0 * math.exp(-0.1775 * sm.EV_J / (sm.K_B * 15000.0)))
                  * ((2.0 * math.pi * sm.M_E * sm.K_B * 15000.0 / sm.H_P**2)**1.5)
                  * math.exp(-sm.GASES["Ar"]["I1"] / (sm.K_B * 15000.0)))
    val["ideal_saha_rel_err"] = abs((eq_id["n_e"] * eq_id["n_g1"] / eq_id["n_g0"]) - saha_exact) / saha_exact

    # 3. Spherical ray-tracing exactness vs BHL Eq. (68), thin (tau->0), thick blackbody (tau->inf), 4-ch sum
    lam = np.linspace(200e-9, 800e-9, 60)
    R_t = 0.5e-6
    r_ed = np.linspace(0.0, R_t, 21)
    T_sh = np.full(20, 15000.0)
    ray_tests = {}
    for name, k_val in [("thin_tau_2e_9", 2e-3), ("mid_tau_2", 2e6), ("thick_tau_2e4", 2e10)]:
        k1 = np.full((20, 60), 0.4 * k_val)
        k2 = np.full((20, 60), 0.3 * k_val)
        k3 = np.full((20, 60), 0.2 * k_val)
        k4 = np.full((20, 60), 0.1 * k_val)
        Lt, L1, L2, L3, L4, _ = sm.raytrace_sphere_4ch(r_ed, T_sh, lam, k1, k2, k3, k4, n_rays=32)
        L_ex = sm.uniform_sphere_exact_L(R_t, 15000.0, lam, np.full(60, k_val))
        L_bb = 4.0 * math.pi**2 * R_t**2 * sm.planck_B_lambda(lam, 15000.0)
        L_th = (4.0 / 3.0) * math.pi * R_t**3 * 4.0 * math.pi * k_val * sm.planck_B_lambda(lam, 15000.0)
        ray_tests[name] = {
            "vs_Eq68_max_rel_err": float(np.max(np.abs(Lt - L_ex) / L_ex)),
            "ch4_sum_max_rel_err": float(np.max(np.abs((L1 + L2 + L3 + L4) - Lt) / Lt)),
            "vs_thin_max_rel_err": float(np.max(np.abs(Lt - L_th) / L_th)),
            "vs_BB_max_rel_err": float(np.max(np.abs(Lt - L_bb) / L_bb)),
        }
    val["raytrace_limits"] = ray_tests

    # 4. Adiabatic ideal-gas compression limit: T_max == T0 * (R0/R_min)^2
    ad = sm.simulate_sbsl_cycle(R0=4.5e-6, Pa_atm=1.18, freq=26.5e3, gas="Ar", adiabatic_test=True, rtol=1e-11, atol=1e-13)
    val["adiabatic_limit"] = {
        "T_num_K": ad["T_max"],
        "T_exact_K": ad["T_adiabatic_exact"],
        "rel_err": abs(ad["T_max"] - ad["T_adiabatic_exact"]) / ad["T_adiabatic_exact"],
    }

    # Assertions on all analytical limiting cases
    assert val["kramers_rel_err_vs_3p692e_2"] < 2e-4
    assert val["SP_to_DH_rel_err"] < 1e-4
    assert val["ideal_saha_rel_err"] < 1e-11
    assert ray_tests["thin_tau_2e_9"]["vs_thin_max_rel_err"] < 1e-8
    assert ray_tests["mid_tau_2"]["vs_Eq68_max_rel_err"] < 1e-13
    assert ray_tests["thick_tau_2e4"]["vs_BB_max_rel_err"] < 1e-11
    assert ray_tests["mid_tau_2"]["ch4_sum_max_rel_err"] < 1e-14
    assert val["adiabatic_limit"]["rel_err"] < 1e-7

    # 5. Four-axis convergence table (one size beyond production: N_r=16->32, n_rays=20->32, N_lam=180->360, rtol=1e-8->1e-9)
    base_kw = dict(R0=4.5e-6, Pa_atm=1.35, freq=26.5e3, gas="Ar", liquid="water",
                   enable_vapor=True, dissoc_mode="finite_rate", ipl_mode="SP",
                   uniform_T=False, N_r=16, n_rays=20, N_lam=180, rtol=1e-8, atol=1e-11, n_flash_times=101)
    conv_items = [
        ("conv_prod_Nr16_Nb20_Nl180_rt1e8", dict(base_kw)),
        ("conv_Nr8",    dict(base_kw, N_r=8)),
        ("conv_Nr32",   dict(base_kw, N_r=32)),
        ("conv_Nb12",   dict(base_kw, n_rays=12)),
        ("conv_Nb32",   dict(base_kw, n_rays=32)),
        ("conv_Nl100",  dict(base_kw, N_lam=100)),
        ("conv_Nl360",  dict(base_kw, N_lam=360)),
        ("conv_rt1e7",  dict(base_kw, rtol=1e-7, atol=1e-10)),
        ("conv_rt1e9",  dict(base_kw, rtol=1e-9, atol=1e-12)),
        ("conv_nt201",  dict(base_kw, n_flash_times=201)),
    ]
    with ProcessPoolExecutor(max_workers=3) as ex:
        conv_res = list(ex.map(_run_case, conv_items))
    conv_rows = [r for _, r, _ in conv_res]
    return val, conv_rows


def run_wp2_cancellation_matrix():
    print("[WP2] Running BHL RMP 2002 Sec. V.F error-cancellation factorial matrix...")
    base = dict(R0=4.5e-6, Pa_atm=1.35, freq=26.5e3, gas="Ar", liquid="water",
                N_r=16, n_rays=20, N_lam=180, n_flash_times=101)
    items = [
        ("A0_HGL_pureAr_ideal_unif",     dict(base, enable_vapor=False, dissoc_mode="none",        ipl_mode="ideal",  uniform_T=True)),
        ("A1_pureAr_ideal_radial",       dict(base, enable_vapor=False, dissoc_mode="none",        ipl_mode="ideal",  uniform_T=False)),
        ("A2_pureAr_SP_radial",          dict(base, enable_vapor=False, dissoc_mode="none",        ipl_mode="SP",     uniform_T=False)),
        ("A3_vap_nodiss_ideal_radial",   dict(base, enable_vapor=True,  dissoc_mode="none",        ipl_mode="ideal",  uniform_T=False)),
        ("A4_vap_kinDiss_ideal_radial",  dict(base, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="ideal",  uniform_T=False)),
        ("A5_vap_kinDiss_SP_radial",     dict(base, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="SP",     uniform_T=False)),
        ("A6_vap_kinDiss_EK_radial",     dict(base, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="EK",     uniform_T=False)),
        ("A7_vap_kinDiss_SPpol_radial",  dict(base, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="SP+pol", uniform_T=False)),
        ("A8_vap_eqDiss_SP_radial",      dict(base, enable_vapor=True,  dissoc_mode="equilibrium", ipl_mode="SP",     uniform_T=False)),
        ("A9_coldWater_278K_SP_radial",  dict(base, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="SP",     uniform_T=False, T0_override=278.15, pv_override=872.0)),
        # Also BHL RMP 2002 Fig. 44 exact operating point (R0=5um, Pa=1.30 atm, f=20kHz)
        ("B0_Fig44_HGL_pureAr_ideal",    dict(base, R0=5.0e-6, Pa_atm=1.30, freq=20.0e3, enable_vapor=False, dissoc_mode="none",        ipl_mode="ideal",  uniform_T=True)),
        ("B1_Fig44_vap_kinDiss_SP",      dict(base, R0=5.0e-6, Pa_atm=1.30, freq=20.0e3, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="SP",     uniform_T=False)),
        ("B2_Fig44_vap_kinDiss_SPpol",   dict(base, R0=5.0e-6, Pa_atm=1.30, freq=20.0e3, enable_vapor=True,  dissoc_mode="finite_rate", ipl_mode="SP+pol", uniform_T=False)),
    ]
    with ProcessPoolExecutor(max_workers=3) as ex:
        res = list(ex.map(_run_case, items))
    rows = []
    saved_spec = {}
    for tag, rec, arr in res:
        rows.append(rec)
        if tag in ("A0_HGL_pureAr_ideal_unif", "A4_vap_kinDiss_ideal_radial", "A5_vap_kinDiss_SP_radial", "A7_vap_kinDiss_SPpol_radial", "A9_coldWater_278K_SP_radial"):
            saved_spec[tag] = arr
    return rows, saved_spec


def run_wp3_water_gas_drive_map():
    print("[WP3] Running water SBSL gas (Ar, Xe, He) & drive dominance map...")
    base = dict(freq=26.5e3, liquid="water", enable_vapor=True, dissoc_mode="finite_rate",
                ipl_mode="SP", uniform_T=False, N_r=16, n_rays=20, N_lam=180, n_flash_times=101)
    items = [
        # Ar drive sweep (R0=4.5 um)
        ("W_Ar_Pa1p25_R4p5", dict(base, gas="Ar", R0=4.5e-6, Pa_atm=1.25)),
        ("W_Ar_Pa1p30_R4p5", dict(base, gas="Ar", R0=4.5e-6, Pa_atm=1.30)),
        ("W_Ar_Pa1p35_R4p5", dict(base, gas="Ar", R0=4.5e-6, Pa_atm=1.35)),
        ("W_Ar_Pa1p40_R4p5", dict(base, gas="Ar", R0=4.5e-6, Pa_atm=1.40)),
        ("W_Ar_Pa1p45_R4p5", dict(base, gas="Ar", R0=4.5e-6, Pa_atm=1.45)),
        ("W_Ar_Pa1p35_R3p5", dict(base, gas="Ar", R0=3.5e-6, Pa_atm=1.35)),
        ("W_Ar_Pa1p35_R5p5", dict(base, gas="Ar", R0=5.5e-6, Pa_atm=1.35)),
        # Xe drive sweep (note BHL RMP 2002 Xe 336 nm peak & higher optical depth!)
        ("W_Xe_Pa1p25_R4p5", dict(base, gas="Xe", R0=4.5e-6, Pa_atm=1.25)),
        ("W_Xe_Pa1p30_R4p5", dict(base, gas="Xe", R0=4.5e-6, Pa_atm=1.30)),
        ("W_Xe_Pa1p35_R4p5", dict(base, gas="Xe", R0=4.5e-6, Pa_atm=1.35)),
        ("W_Xe_Pa1p40_R4p5", dict(base, gas="Xe", R0=4.5e-6, Pa_atm=1.40)),
        ("W_Xe_Pa1p35_R4p5_cold", dict(base, gas="Xe", R0=4.5e-6, Pa_atm=1.35, T0_override=278.15, pv_override=872.0)),
        # He drive sweep (high ionization potential 24.6 eV, high kappa -> faster/dimmer/hotter e-n dominated!)
        ("W_He_Pa1p35_R4p5", dict(base, gas="He", R0=4.5e-6, Pa_atm=1.35)),
        ("W_He_Pa1p45_R4p5", dict(base, gas="He", R0=4.5e-6, Pa_atm=1.45)),
        ("W_He_Pa1p45_R4p5_cold", dict(base, gas="He", R0=4.5e-6, Pa_atm=1.45, T0_override=278.15, pv_override=872.0)),
    ]
    with ProcessPoolExecutor(max_workers=3) as ex:
        res = list(ex.map(_run_case, items))
    rows = []
    saved_spec = {}
    for tag, rec, arr in res:
        rows.append(rec)
        if tag in ("W_Xe_Pa1p35_R4p5", "W_Xe_Pa1p35_R4p5_cold", "W_He_Pa1p45_R4p5_cold"):
            saved_spec[tag] = arr
    return rows, saved_spec


def run_wp4_h2so4_lines_and_lte_bound():
    print("[WP4] Running 85% H2SO4 (Flannigan & Suslick PRL 2005) line-to-continuum crossover & LTE Ar II bound...")
    # High-resolution wavelength grid (0.5 nm steps over 400-860 nm + UV 200-400 nm) to resolve narrow lines cleanly!
    base = dict(R0=14.0e-6, freq=28.0e3, gas="Ar", liquid="h2so4_85",
                enable_vapor=True, dissoc_mode="finite_rate", ipl_mode="SP",
                uniform_T=False, N_r=16, n_rays=20, N_lam=600, lam_min_nm=210.0, lam_max_nm=860.0,
                n_flash_times=81, t_window_ns=3.5)
    items = [
        ("H2SO4_Ar_Pa1p25", dict(base, Pa_atm=1.25)),
        ("H2SO4_Ar_Pa1p35", dict(base, Pa_atm=1.35)),
        ("H2SO4_Ar_Pa1p45", dict(base, Pa_atm=1.45)),
        ("H2SO4_Ar_Pa1p60", dict(base, Pa_atm=1.60)),
        ("H2SO4_Ar_Pa1p80", dict(base, Pa_atm=1.80)),
        ("H2SO4_Ar_Pa2p00", dict(base, Pa_atm=2.00)),
        ("H2SO4_Ar_Pa2p20", dict(base, Pa_atm=2.20)),
        ("H2SO4_Ar_Pa2p50", dict(base, Pa_atm=2.50)),
        # Converging-shock hot-core LTE tests at Pa=1.45 & 2.20 bar (core_boost=2.0, 3.0)
        ("H2SO4_Ar_Pa1p45_core2x", dict(base, Pa_atm=1.45, core_boost=2.0, r_core_frac=0.22)),
        ("H2SO4_Ar_Pa1p45_core3x", dict(base, Pa_atm=1.45, core_boost=3.0, r_core_frac=0.20)),
        ("H2SO4_Ar_Pa2p20_core2x", dict(base, Pa_atm=2.20, core_boost=2.0, r_core_frac=0.22)),
        # Xe in H2SO4 at Pa=1.7 bar (PRL 2005 Fig. 3!)
        ("H2SO4_Xe_Pa1p70", dict(base, gas="Xe", Pa_atm=1.70)),
    ]
    with ProcessPoolExecutor(max_workers=3) as ex:
        res = list(ex.map(_run_case, items))
    rows = []
    saved_spec = {}
    for tag, rec, arr in res:
        rows.append(rec)
        if tag in ("H2SO4_Ar_Pa1p25", "H2SO4_Ar_Pa1p45", "H2SO4_Ar_Pa1p80", "H2SO4_Ar_Pa2p20", "H2SO4_Ar_Pa1p45_core3x"):
            saved_spec[tag] = arr

    # Direct exact LTE vs non-LTE Ar II (37.1 eV) excitation threshold scan at representative H2SO4 shell density
    # (n_Ar = 1.0e26 m^-3 = 1e20 cm^-3, R = 2.0 um, fine wavelength grid 0.1 nm around Ar I 763/811 & Ar II 434-488 nm!)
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
    for n_cm3 in [1.0e19, 1.0e20, 1.0e21]:
        n_m3 = n_cm3 * 1e6
        for T_k in [10000, 12000, 15000, 18000, 22000, 26000, 32000, 40000]:
            eq = sm.solve_plasma_equilibrium(float(T_k), n_m3, 0.0, gas="Ar", enable_dissoc=False, ipl_mode="SP")
            k1, k2, k3, k4 = sm.opacities_4channel(lam_fine, float(T_k), eq, gas="Ar", include_lines=True)
            # Ray-trace uniform sphere of radius R_ref
            N_r_l = 16
            Lt, L1, L2, L3, L4, tauc = sm.raytrace_sphere_4ch(
                r_ed, np.full(N_r_l, float(T_k)), lam_fine,
                np.tile(k1, (N_r_l, 1)), np.tile(k2, (N_r_l, 1)),
                np.tile(k3, (N_r_l, 1)), np.tile(k4, (N_r_l, 1)), n_rays=20
            )
            Lc = L1 + L2 + L3
            lcr_1 = float(np.max(L4[m_ar1] / np.maximum(Lc[m_ar1], 1e-300)))
            lcr_2 = float(np.max(L4[m_ar2] / np.maximum(Lc[m_ar2], 1e-300)))
            # Ar I 811.5 nm Stark+vdW FWHM & Hummer-Mihalas w_k
            ne = eq["n_e"]
            fwhm_ar1_nm = 0.150 * (ne / 1e23) * ((T_k / 1e4)**0.2) + 0.085 * (eq["n_g0"] / 1e26) * ((T_k / 1e4)**0.3)
            fwhm_ar2_nm = 0.038 * (ne / 1e23) * ((T_k / 1e4)**0.2) + 0.045 * (eq["n_g0"] / 1e26) * ((T_k / 1e4)**0.3)
            # Ar II 4p Boltzmann+Saha upper state fraction n(ArII 4p) / n_Ar
            g1_z = 4.0 + 2.0 * math.exp(-0.1775 * sm.EV_J / (sm.K_B * T_k))
            frac_ar2_4p = (eq["n_g1"] / n_m3) * (8.0 / g1_z) * math.exp(-21.14 * sm.EV_J / (sm.K_B * T_k))
            lte_scan.append({
                "n_Ar_cm3": n_cm3, "T_K": T_k, "ne_cm3": ne * 1e-6, "alpha_ion": eq["alpha_g"],
                "dI1_eV": eq["dI1_eV"], "tau_460nm": float(tauc[int(np.argmin(np.abs(lam_f_nm - 460.0)))]),
                "LCR_ArI_nir": lcr_1, "LCR_ArII_vis": lcr_2,
                "fwhm_ArI_nm": fwhm_ar1_nm, "fwhm_ArII_nm": fwhm_ar2_nm,
                "frac_ArII_37eV": frac_ar2_4p,
            })

    # Non-LTE hot-electron temperature test at Flannigan & Suslick's measured T_gas = 15,000 K, n_Ar = 1e20 cm^-3
    nonlte_scan = []
    n_m3_ref = 1.0e26
    eq_15k = sm.solve_plasma_equilibrium(15000.0, n_m3_ref, 0.0, gas="Ar", enable_dissoc=False, ipl_mode="SP")
    for T_e in [15000, 18000, 22000, 26000, 32000, 40000]:
        # Background continuum at T_gas=15,000 K; Ar II upper-level excitation governed by T_e (hot tail electrons)
        k1, k2, k3, k4 = sm.opacities_4channel(lam_fine, 15000.0, eq_15k, gas="Ar", include_lines=True, T_exc_lines=float(T_e))
        # Line source function at T_e for non-LTE Kirchhoff emission j_line = k_line * B(T_e)
        B_gas = sm.planck_B_lambda(lam_fine, 15000.0)
        B_exc = sm.planck_B_lambda(lam_fine, float(T_e))
        j_cont = (k1 + k2 + k3) * B_gas
        j_line = k4 * B_exc
        # Optically thin/moderate emergent ratio over sphere radius R_ref
        lcr_1_nl = float(np.max(j_line[m_ar1] / np.maximum(j_cont[m_ar1], 1e-300)))
        lcr_2_nl = float(np.max(j_line[m_ar2] / np.maximum(j_cont[m_ar2], 1e-300)))
        nonlte_scan.append({
            "T_gas_K": 15000, "T_e_exc_K": T_e, "n_Ar_cm3": 1e20,
            "ne_cm3": eq_15k["n_e"] * 1e-6, "LCR_ArI_nir": lcr_1_nl, "LCR_ArII_vis": lcr_2_nl,
        })

    return rows, saved_spec, lte_scan, nonlte_scan


def main():
    t_start = time.time()
    val, conv_rows = run_wp1_validation_and_convergence()
    wp2_rows, wp2_spec = run_wp2_cancellation_matrix()
    wp3_rows, wp3_spec = run_wp3_water_gas_drive_map()
    wp4_rows, wp4_spec, lte_scan, nonlte_scan = run_wp4_h2so4_lines_and_lte_bound()

    # Save compact CSVs
    pd.DataFrame(conv_rows).to_csv(os.path.join(DATA_DIR, "wp1_convergence.csv"), index=False)
    pd.DataFrame(wp2_rows).to_csv(os.path.join(DATA_DIR, "wp2_cancellation_matrix.csv"), index=False)
    pd.DataFrame(wp3_rows).to_csv(os.path.join(DATA_DIR, "wp3_water_gas_drive.csv"), index=False)
    pd.DataFrame(wp4_rows).to_csv(os.path.join(DATA_DIR, "wp4_h2so4_crossover.csv"), index=False)
    pd.DataFrame(lte_scan).to_csv(os.path.join(DATA_DIR, "wp4_lte_ar2_scan.csv"), index=False)
    pd.DataFrame(nonlte_scan).to_csv(os.path.join(DATA_DIR, "wp4_nonlte_ar2_scan.csv"), index=False)

    # Save representative spectral profiles (compact JSON/CSV)
    all_specs = {}
    for d in (wp2_spec, wp3_spec, wp4_spec):
        for k, arr in d.items():
            all_specs[k] = {
                "lam_nm": np.round(arr["lam_nm"], 2).tolist(),
                "E_tot": [float(f"{x:.4e}") for x in arr["E_lam_tot"]],
                "E_ei":  [float(f"{x:.4e}") for x in arr["E_lam_ei"]],
                "E_en":  [float(f"{x:.4e}") for x in arr["E_lam_en"]],
                "E_fb":  [float(f"{x:.4e}") for x in arr["E_lam_fb"]],
                "E_bb":  [float(f"{x:.4e}") for x in arr["E_lam_bb"]],
            }
    with open(os.path.join(DATA_DIR, "representative_spectra.json"), "w") as f:
        json.dump(all_specs, f)

    summary = {
        "total_wall_s": round(time.time() - t_start, 2),
        "wp1_validation": val,
        "wp1_convergence": conv_rows,
        "wp2_cancellation_matrix": wp2_rows,
        "wp3_water_gas_drive": wp3_rows,
        "wp4_h2so4_crossover": wp4_rows,
        "wp4_lte_ar2_scan": lte_scan,
        "wp4_nonlte_ar2_scan": nonlte_scan,
    }
    with open(os.path.join(HERE, "results_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print(f"\n=== ALL 4 WORK PACKAGES COMPLETE IN {summary['total_wall_s']:.2f}s ===")
    print("\n--- WP1 CONVERGENCE ---")
    df_c = pd.DataFrame(conv_rows)
    for _, r in df_c.iterrows():
        print(f"  {r['tag']:32s} Tm={r['T_mean_max_K']:6.0f}K Tc={r['T_core_max_K']:6.0f}K Nph={r['N_photons']:.3e} FWHM={r['fwhm_vis_ps']:5.1f}ps f=({r['f_ei_ff']:.3f},{r['f_en_ff']:.3f},{r['f_fb']:.3f},{r['f_bb']:.3f})")

    print("\n--- WP2 ERROR-CANCELLATION MATRIX ---")
    for r in wp2_rows:
        print(f"  {r['tag']:28s} xw={r['x_H2O_collapse']:.3f} ad={r['alpha_diss1_pk']:.2f} Tm={r['T_mean_max_K']:5.0f}K Tc={r['T_core_max_K']:5.0f}K dI={r['dI1_max_eV']:.2f}eV ne={r['ne_core_max_cm3']:.2e} Nph={r['N_photons']:.2e} FWHM={r['fwhm_vis_ps']:4.0f}ps(R/UV={r['fwhm_red_over_uv']:.2f}) tau4={r['tau_400nm_pk']:.3f} Tcol={r['T_color_K']:5.0f}K f=({r['f_ei_ff']:.2f},{r['f_en_ff']:.2f},{r['f_fb']:.2f},{r['f_bb']:.2f})")

    print("\n--- WP3 WATER GAS & DRIVE MAP ---")
    for r in wp3_rows:
        print(f"  {r['tag']:24s} Tm={r['T_mean_max_K']:5.0f}K Tc={r['T_core_max_K']:5.0f}K xw={r['x_H2O_collapse']:.3f} dI={r['dI1_max_eV']:.2f}eV ne={r['ne_core_max_cm3']:.2e} Nph={r['N_photons']:.2e} FWHM={r['fwhm_vis_ps']:4.0f}ps(R/UV={r['fwhm_red_over_uv']:.2f}) tau4={r['tau_400nm_pk']:.3f} lpk={r['lam_peak_nm']:3.0f}nm f=({r['f_ei_ff']:.2f},{r['f_en_ff']:.2f},{r['f_fb']:.2f},{r['f_bb']:.2f})")

    print("\n--- WP4 H2SO4 CROSSOVER ---")
    for r in wp4_rows:
        print(f"  {r['tag']:24s} Tm={r['T_mean_max_K']:5.0f}K Tc={r['T_core_max_K']:5.0f}K dI={r['dI1_max_eV']:.2f}eV ne={r['ne_core_max_cm3']:.2e} Nph={r['N_photons']:.2e} FWHM={r['fwhm_vis_ps']:5.0f}ps tau4={r['tau_400nm_pk']:.3f} f=({r['f_ei_ff']:.2f},{r['f_en_ff']:.2f},{r['f_fb']:.2f},{r['f_bb']:.2f}) LCR=(ArI:{r['LCR_ArI_nir']:.2f}, ArII:{r['LCR_ArII_vis']:.2e})")

    print("\n--- WP4 LTE Ar II SCAN (n_Ar = 1e20 cm^-3) ---")
    for r in lte_scan:
        if abs(r["n_Ar_cm3"] - 1e20) < 1e18:
            print(f"  T={r['T_K']:5d}K ne={r['ne_cm3']:.2e} dI={r['dI1_eV']:.2f}eV tau460={r['tau_460nm']:.3f} fwhm1={r['fwhm_ArI_nm']:.2f}nm fwhm2={r['fwhm_ArII_nm']:.2f}nm LCR=(ArI:{r['LCR_ArI_nir']:.2e}, ArII:{r['LCR_ArII_vis']:.2e}) frac37eV={r['frac_ArII_37eV']:.2e}")

    print("\n--- WP4 NON-LTE HOT-ELECTRON SCAN (T_gas=15,000K, n_Ar=1e20 cm^-3) ---")
    for r in nonlte_scan:
        print(f"  T_e={r['T_e_exc_K']:5d}K LCR=(ArI:{r['LCR_ArI_nir']:.2e}, ArII:{r['LCR_ArII_vis']:.2e})")


if __name__ == "__main__":
    main()

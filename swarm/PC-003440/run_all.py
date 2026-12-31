"""
run_all.py
Master self-contained reproduction script for PC-003440:
"How hydrogen-localized plastic deformation initiates cracks in bulk metals:
transgranular vs intergranular/interface separation."

Runs:
  1. Exact discrete dislocation pileup verification & convergence tables
     (EFN single-plane N=10..400, BCS double-ended N_half=10..200,
      2D multi-plane finite-thickness slip band M=1..15, Np=40..80 vs exact continuum,
      H elastic shielding sweep eta_sh=0..0.35).
  2. Coupled 2D transient Scharfetter-Gummel H drift-diffusion + Oriani trapping PDE
     convergence tables (Ng=41..121, matched-dx_min R_dom=4..12 um, Nt=25..200,
     matrix gamma'' traps + PDZ fast channel, Pure Ni PDE run, strain-rate crossover Pi_diff).
  3. Passes the actual 2D PDE-computed normalized enrichment progress f_eq directly into
     polycrystal Monte Carlo convergence (N_MC=2000..80000) & mechanistically calibrated
     validation against Alloy 725 (PMC466962 + Lu & Wang micropillars), Pure Ni
     (arXiv:2512.02979), and conditional Alloy 718 vs Alloy 725 contrast (PMC11117190
     Sec. 2.3.3.2, Zhang et al. Acta Mater. 2016) under ONE unified Ni GB cohesive law
     (15.5 GPa, chi=0.50) and ONE unified HESIV law, mapping explicit triaxiality T and
     flaw-size a_flaw thresholds.
  4. Alloy 725 cumulative cracked-boundary cutoff sweep (f_crack_fail = 0.5-24%, measured
     PMC466962 per-H-level FOV cutoffs, and fixed-strain checks), channel friction-drop
     analysis (tau_f_pdz = 110-310 MPa), expanded 10- and 12-parameter one-at-a-time (OAT)
     and joint bounds, N_MC=40k verification of key OAT extremes, and 10D/12D Latin-Hypercube
     global sensitivity + standardized variance decomposition.
  5. Generates 6 publication-quality figures and writes full numeric tables to
     results_tables.json.

Repro command:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
    python3 run_all.py
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

import json
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from dataclasses import replace

from pileup_solver import (
    solve_single_ended_efn,
    solve_double_ended_bcs,
    solve_multiplane_pileup,
    evaluate_pileup_field,
    evaluate_continuum_finite_band,
    evaluate_band_head_metrics,
)
from h_transport_2d import (
    make_stretched_grid_1d,
    solve_transient_h_pileup,
    R_GAS,
)
from competition_model import (
    get_alloy725_params,
    get_pure_ni_params,
    get_alloy718_params,
    simulate_strain_race,
)
from scipy.interpolate import RegularGridInterpolator
from benchmarks import (
    run_alloy725_mc_ensemble,
    run_pure_ni_mc_ensemble,
    run_alloy718_vs_725_contrast,
    compute_alloy718_conditional_thresholds,
    run_alloy718_945x_polycrystal_mc,
    run_alloy725_lhs_global_sensitivity,
    run_alloy725_cutoff_sweep,
    run_alloy725_friction_drop_analysis,
    run_alloy725_lhs_12d_global_sensitivity,
    run_alloy725_round2_diagnostics,
)

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def run_pileup_convergence():
    print("[1/5] Running discrete dislocation pileup verification & convergence...")
    mu, nu, b, tau_eff = 78e9, 0.31, 0.250e-9, 350e6
    A0 = mu * b / (2.0 * np.pi * (1.0 - nu))

    efn_table = []
    for N in [10, 25, 50, 100, 200, 400]:
        r = solve_single_ended_efn(N, tau_eff, A0)
        r_test = 0.05 * r["L_continuum"]
        _, _, sxy_t, _ = evaluate_pileup_field(r["x"], np.zeros_like(r["x"]), -r_test, 0.0, A0, nu)
        tau_cont = -tau_eff * (np.sqrt((r["L_continuum"] + r_test) / r_test) - 1.0)
        efn_table.append({
            "N": N,
            "L_over_Lc": r["L_discrete"] / r["L_continuum"],
            "max_rel_pos_err_vs_Laguerre": r["max_rel_pos_err"],
            "max_rel_res": r["max_rel_res"],
            "F1_over_Ntau": r["tau_lead_over_Ntau"],
            "d12_over_asymp": r["d12"] / r["d12_asymp"],
            "sxy_at_0p05L_over_cont": float(sxy_t) / float(tau_cont),
        })

    bcs_table = []
    for Nh in [10, 25, 50, 100, 200]:
        rb = solve_double_ended_bcs(Nh, 40e-6, A0)
        bcs_table.append({
            "N_half": Nh,
            "max_rel_res": rb["max_rel_res"],
            "lead_force_over_BCS": rb["lead_force_ratio_to_bcs"],
            "iters": rb["iters"],
        })

    # 2D Multi-plane finite-thickness slip-band convergence (h_SB / L = 0.02 -> L=3.0 um, h_SB=60 nm)
    L_t = 3.0e-6
    h_t = 0.02 * L_t
    B_t = np.pi * (1.0 - nu) * tau_eff * L_t / mu
    K_II_t = tau_eff * np.sqrt(2.0 * np.pi * L_t)
    scale_t = K_II_t / np.sqrt(2.0 * np.pi * h_t)

    y_scan = np.linspace(-3.0 * h_t, 3.0 * h_t, 301)
    cont_quad_table = []
    for n_th, n_y in [(120, 24), (240, 48), (400, 80)]:
        sxx, syy, sxy, sh = evaluate_continuum_finite_band(
            np.full_like(y_scan, -1.0 * h_t), y_scan, L_t, tau_eff, nu, h_t, n_th=n_th, n_y=n_y
        )
        s1 = 0.5 * (sxx + syy) + np.sqrt(0.25 * (sxx - syy) ** 2 + sxy ** 2)
        cont_quad_table.append({
            "n_th": n_th, "n_y": n_y,
            "C_s1_at_minus1h": float(np.max(s1) / scale_t),
            "C_sh_at_minus1h": float(np.max(sh) / scale_t),
        })

    multiplane_table = []
    for M, Np in [(1, 60), (3, 40), (5, 40), (9, 40), (9, 80), (15, 60)]:
        b_eff = B_t / (M * Np)
        A_s = mu * b_eff / (2.0 * np.pi * (1.0 - nu))
        rm = solve_multiplane_pileup(M, Np, tau_eff, A_s, h_t)
        xd = rm["x"].ravel()
        yd = np.repeat(rm["y"], Np)
        m_val = evaluate_band_head_metrics(xd, yd, A_s, nu, h_t, K_II_t)
        multiplane_table.append({
            "M": M, "Np": Np, "N_tot": M * Np,
            "max_rel_res": rm["max_rel_res"],
            "L_over_Lc": rm["L_band"] / L_t,
            "C_s1_at_minus1h": m_val["C_s1_obs_1p0h"],
            "C_sh_at_minus1h": m_val["C_sh_obs_1p0h"],
            "C_s1_at_minus0p5h": m_val["C_s1_obs_0p5h"],
        })

    shielding_table = []
    L_fix = 45e-6
    for eta in [0.0, 0.10, 0.20, 0.35]:
        mu_eff = mu * (1.0 - eta)
        N_eq = np.pi * (1.0 - nu) * tau_eff * L_fix / (mu_eff * b)
        dt_um = N_eq * b * 1e6
        G_II = np.pi * (1.0 - nu) * (tau_eff ** 2) * L_fix / mu_eff
        d12_nm = (3.831706 ** 2 / 8.0) * (mu_eff * b / (2.0 * np.pi * (1.0 - nu))) / (N_eq * tau_eff) * 1e9
        shielding_table.append({
            "eta_sh": eta,
            "N_eq": float(N_eq),
            "Delta_dt_um": float(dt_um),
            "G_II_J_m2": float(G_II),
            "K_II_MPa_sqrtm": float(tau_eff * np.sqrt(2.0 * np.pi * L_fix) * 1e-6),
            "d12_single_plane_nm": float(d12_nm),
        })

    return {
        "efn_convergence": efn_table,
        "bcs_convergence": bcs_table,
        "continuum_band_quadrature": cont_quad_table,
        "multiplane_2d_convergence": multiplane_table,
        "elastic_shielding_sweep": shielding_table,
    }


def run_h_transport_convergence():
    print("[2/5] Running 2D transient Scharfetter-Gummel H drift-diffusion convergence...")
    mu, nu, tau_eff = 78e9, 0.31, 350e6
    B_tot = 0.50e-6
    h_SB = 60e-9
    L_cont = B_tot * mu / (np.pi * (1.0 - nu) * tau_eff)
    D_app_725 = 5.8e-12 / 3600.0
    D_lat_Ni = 1.54e-14
    theta_L0 = 39.4e-6
    t_load = 2000.0

    # Spatial convergence (fixed R_dom=8 um, stretch=4.2), matched-dx_min domain-size convergence
    # ((4,61,3.6), (8,81,4.2), (12,101,4.6)), and temporal convergence (Nt=25..200)!
    spatial_temporal_table = []
    sweep_cfg = [
        ("spatial", 41, 8.0e-6, 4.2, 50),
        ("spatial", 61, 8.0e-6, 4.2, 50),
        ("spatial", 81, 8.0e-6, 4.2, 50),
        ("spatial", 101, 8.0e-6, 4.2, 50),
        ("spatial", 121, 8.0e-6, 4.2, 50),
        ("domain_matched_dx", 61, 4.0e-6, 3.6, 50),
        ("domain_matched_dx", 81, 8.0e-6, 4.2, 50),
        ("domain_matched_dx", 101, 12.0e-6, 4.6, 50),
        ("temporal", 81, 8.0e-6, 4.2, 25),
        ("temporal", 81, 8.0e-6, 4.2, 100),
        ("temporal", 81, 8.0e-6, 4.2, 200),
    ]
    for kind, Ng, R_dom, stretch, Nt in sweep_cfg:
        xc, _, dx = make_stretched_grid_1d(Ng, R_dom, stretch=stretch)
        yc, _, dy = make_stretched_grid_1d(Ng, R_dom, stretch=stretch)
        XX, YY = np.meshgrid(xc, yc, indexing="ij")
        _, _, _, sh_raw = evaluate_continuum_finite_band(
            XX, YY, L_cont, tau_eff, nu, h_SB, n_th=120, n_y=24, core_reg=0.5 * h_SB
        )
        sh = 4.5e9 * np.tanh(sh_raw / 4.5e9)
        res = solve_transient_h_pileup(
            sh, xc, yc, dx, dy, D_app_725, theta_L0, t_load, Nt,
            V_H=2.0e-6, T=300.0, ramp_mode="linear", sigma_h_cap=10.0e9
        )
        spatial_temporal_table.append({
            "study": kind, "Ng": Ng, "R_dom_um": float(R_dom * 1e6), "stretch": stretch,
            "dx_min_nm": res["dx_min_nm"], "Nt": Nt,
            "ss_exact_rel_err": res["ss_exact_max_rel_err"],
            "peak_sh_GPa": res["peak_sigma_h_GPa"],
            "theta_tip_appm": float(res["theta_tip_hist"][-1] * 1e6),
            "enrichment_factor": float(res["theta_tip_hist"][-1] / theta_L0),
            "equil_ratio": res["equilibration_ratio_final"],
            "f_eq_enrichment": res["f_eq_enrichment_final"],
        })

    # Strain-rate kinetic crossover on production grid (Ng=81, R_dom=8 um, Nt=100)
    xc, _, dx = make_stretched_grid_1d(81, 8.0e-6, stretch=4.2)
    yc, _, dy = make_stretched_grid_1d(81, 8.0e-6, stretch=4.2)
    XX, YY = np.meshgrid(xc, yc, indexing="ij")
    _, _, _, sh_raw = evaluate_continuum_finite_band(
        XX, YY, L_cont, tau_eff, nu, h_SB, n_th=120, n_y=24, core_reg=0.5 * h_SB
    )
    sh = 4.5e9 * np.tanh(sh_raw / 4.5e9)

    strain_rate_table = []
    hist_for_plot = None
    f_eq_725_uniform = None
    for t_l in [20000.0, 2000.0, 200.0, 20.0, 2.0, 0.2]:
        res = solve_transient_h_pileup(
            sh, xc, yc, dx, dy, D_app_725, theta_L0, t_l, 100,
            V_H=2.0e-6, T=300.0, ramp_mode="linear", sigma_h_cap=10.0e9
        )
        psi_pk = res["peak_sigma_h_GPa"] * 1e9 * 2.0e-6 / (R_GAS * 300.0)
        r_lobe = 2.0 * h_SB
        pi_diff_2d = (D_app_725 * t_l) / ((r_lobe ** 2) * np.exp(psi_pk))
        strain_rate_table.append({
            "t_load_s": t_l,
            "eps_dot_per_s": float(0.08 / t_l),
            "Pi_diff_2D": float(pi_diff_2d),
            "theta_tip_appm": float(res["theta_tip_hist"][-1] * 1e6),
            "enrichment_factor": float(res["theta_tip_hist"][-1] / theta_L0),
            "equil_ratio": res["equilibration_ratio_final"],
            "f_eq_enrichment": res["f_eq_enrichment_final"],
        })
        if abs(t_l - 2000.0) < 1e-6:
            hist_for_plot = res
            f_eq_725_uniform = float(res["f_eq_enrichment_final"])

    # Explicit nonlinear Oriani trap + trap-free 60 nm CTB PDZ conduit run
    in_pdz = (XX >= 0.0) & (np.abs(YY) <= 0.5 * h_SB)
    nT_gamma_pp = np.where(in_pdz, 0.0, 3000e-6)
    K_gpp = float(np.exp(25000.0 / (R_GAS * 300.0)))
    nT_disl = np.where(in_pdz, 500e-6, 0.0)
    K_disl = float(np.exp(27000.0 / (R_GAS * 300.0)))
    res_oriani_pdz = solve_transient_h_pileup(
        sh, xc, yc, dx, dy, D_lat_Ni, theta_L0, 2000.0, 100,
        V_H=2.0e-6, T=300.0, ramp_mode="linear", sigma_h_cap=10.0e9,
        trap_list=[
            {"n_T": nT_gamma_pp, "K": K_gpp, "dynamic": False},
            {"n_T": nT_disl, "K": K_disl, "dynamic": True},
        ],
    )
    f_eq_725_pdz = float(res_oriani_pdz["f_eq_enrichment_final"])

    # Direct Module-1 -> Module-2 consistency check: feed the ACTUAL polygonized 2D discrete
    # multi-plane pileup hydrostatic field (M=9, Np=40) directly into h_transport_2d.py!
    b_eff_d = B_tot / (9 * 40)
    A_s_d = mu * b_eff_d / (2.0 * np.pi * (1.0 - nu))
    rm_d = solve_multiplane_pileup(9, 40, tau_eff, A_s_d, h_SB)
    _, _, _, sh_disc_raw = evaluate_pileup_field(
        rm_d["x"].ravel(), np.repeat(rm_d["y"], 40), XX, YY, A_s_d, nu, core_reg=0.5 * h_SB
    )
    sh_disc = 4.5e9 * np.tanh(sh_disc_raw / 4.5e9)
    res_disc_pde = solve_transient_h_pileup(
        sh_disc, xc, yc, dx, dy, D_app_725, theta_L0, 2000.0, 100,
        V_H=2.0e-6, T=300.0, ramp_mode="linear", sigma_h_cap=10.0e9
    )
    discrete_pileup_pde_check = {
        "M": 9, "Np": 40, "pileup_max_rel_res": rm_d["max_rel_res"],
        "L_band_um": float(rm_d["L_band"] * 1e6),
        "probe_sh_GPa": res_disc_pde["peak_sigma_h_GPa"],
        "theta_tip_appm": float(res_disc_pde["theta_tip_hist"][-1] * 1e6),
        "equil_ratio": res_disc_pde["equilibration_ratio_final"],
        "f_eq_enrichment": res_disc_pde["f_eq_enrichment_final"],
        "ss_exact_rel_err": res_disc_pde["ss_exact_max_rel_err"],
    }

    # Pure Ni 2D transient PDE run (D_lat = 1.54e-14 m^2/s, t_load = 2000 s, Prandtl cap 1.4 GPa, R_dom=12 um)
    xc_ni, _, dx_ni = make_stretched_grid_1d(81, 12.0e-6, stretch=4.2)
    yc_ni, _, dy_ni = make_stretched_grid_1d(81, 12.0e-6, stretch=4.2)
    XX_ni, YY_ni = np.meshgrid(xc_ni, yc_ni, indexing="ij")
    _, _, _, sh_ni_raw = evaluate_continuum_finite_band(
        XX_ni, YY_ni, 101e-6, 150e6, 0.30, h_SB, n_th=120, n_y=24, core_reg=0.5 * h_SB
    )
    sh_ni = 1.4e9 * np.tanh(sh_ni_raw / 1.4e9)
    res_ni_pde = solve_transient_h_pileup(
        sh_ni, xc_ni, yc_ni, dx_ni, dy_ni, D_lat_Ni, 228e-6, 2000.0, 100,
        V_H=2.0e-6, T=300.0, ramp_mode="linear", sigma_h_cap=10.0e9
    )
    f_eq_Ni_pde = float(res_ni_pde["f_eq_enrichment_final"])

    # Alloy 718-specific 2D PDE verification (h_SB=40 nm, t_load=800 s, N_T=4500 appm + 40 nm PDZ)
    mu718, nu718, tau718, B718, h718 = 79e9, 0.30, 508e6, 0.20e-6, 40e-9
    L718 = B718 * mu718 / (np.pi * (1.0 - nu718) * tau718)
    xc7, _, dx7 = make_stretched_grid_1d(81, 8.0e-6, stretch=4.4)
    yc7, _, dy7 = make_stretched_grid_1d(81, 8.0e-6, stretch=4.4)
    XX7, YY7 = np.meshgrid(xc7, yc7, indexing="ij")
    _, _, _, sh7_raw = evaluate_continuum_finite_band(
        XX7, YY7, L718, tau718, nu718, h718, n_th=120, n_y=24, core_reg=0.5 * h718
    )
    sh7 = 4.5e9 * np.tanh(sh7_raw / 4.5e9)
    res_718_unif = solve_transient_h_pileup(
        sh7, xc7, yc7, dx7, dy7, D_app_725, 21.7e-6, 800.0, 80,
        V_H=2.0e-6, T=300.0, ramp_mode="linear", sigma_h_cap=10.0e9
    )
    in_pdz7 = (XX7 >= 0.0) & (np.abs(YY7) <= 0.5 * h718)
    res_718_pdz = solve_transient_h_pileup(
        sh7, xc7, yc7, dx7, dy7, D_lat_Ni, 21.7e-6, 800.0, 80,
        V_H=2.0e-6, T=300.0, ramp_mode="linear", sigma_h_cap=10.0e9,
        trap_list=[
            {"n_T": np.where(in_pdz7, 0.0, 4500e-6), "K": K_gpp, "dynamic": False},
            {"n_T": np.where(in_pdz7, 500e-6, 0.0), "K": K_disl, "dynamic": True},
        ],
    )
    pt40 = np.array([[-40e-9, -40e-9]])
    sh40 = float(RegularGridInterpolator((xc7, yc7), sh7)(pt40)[0])
    psi40 = sh40 * 2.0e-6 / (R_GAS * 300.0)
    th40_u = float(RegularGridInterpolator((xc7, yc7), res_718_unif["theta_final"])(pt40)[0])
    th40_p = float(RegularGridInterpolator((xc7, yc7), res_718_pdz["theta_final"])(pt40)[0])
    f_eq_718_unif_40 = float((th40_u / 21.7e-6 - 1.0) / (np.exp(psi40) - 1.0))
    f_eq_718_pdz_40 = float((th40_p / 21.7e-6 - 1.0) / (np.exp(psi40) - 1.0))

    # Direct 2D Scharfetter-Gummel PDE verification around a Creager-Paris blunted flaw
    # (rho_eff = 260 nm, a_flaw = 2.5 & 4.5 um, Prandtl cap 2.5 GPa, probe at +rho_eff/2 = +130 nm)
    xc_fl, _, dx_fl = make_stretched_grid_1d(81, 12.0e-6, stretch=3.8)
    yc_fl, _, dy_fl = make_stretched_grid_1d(81, 12.0e-6, stretch=3.8)
    XX_fl, YY_fl = np.meshgrid(xc_fl, yc_fl, indexing="ij")
    rho_fl = 260e-9
    dx_focus = XX_fl + 0.5 * rho_fl
    r_fl = np.sqrt(dx_focus * dx_focus + YY_fl * YY_fl)
    th_fl = np.arctan2(YY_fl, dx_focus)
    probe_fl = np.array([[0.5 * rho_fl, 0.0]])
    blunted_flaw_pde_check = []
    for a_um, sig_MPa in [(2.5, 1100.0), (4.5, 950.0)]:
        K_I_fl = (sig_MPa * 1e6) * np.sqrt(np.pi * a_um * 1e-6)
        sh_fl_raw = (2.0 * (1.0 + nu) / 3.0) * (K_I_fl / np.sqrt(2.0 * np.pi * np.maximum(r_fl, 0.5 * rho_fl))) * np.cos(0.5 * th_fl)
        sh_fl_raw = np.where(XX_fl >= 0.0, sh_fl_raw, sh_fl_raw * np.exp(-((XX_fl / (0.5 * rho_fl)) ** 2)))
        sh_fl = 2.5e9 * np.tanh(sh_fl_raw / 2.5e9)
        sh_fl_p = float(RegularGridInterpolator((xc_fl, yc_fl), sh_fl)(probe_fl)[0])
        psi_fl_p = sh_fl_p * 2.0e-6 / (R_GAS * 300.0)
        times_out = []
        for t_s in [125.0, 500.0, 1125.0, 2000.0]:
            res_fl = solve_transient_h_pileup(
                sh_fl, xc_fl, yc_fl, dx_fl, dy_fl, D_app_725, 1089.4e-6, t_s, 80,
                V_H=2.0e-6, T=300.0, ramp_mode="linear", sigma_h_cap=10.0e9
            )
            th_fl_p = float(RegularGridInterpolator((xc_fl, yc_fl), res_fl["theta_final"])(probe_fl)[0])
            feq_fl_p = float((th_fl_p / 1089.4e-6 - 1.0) / (np.exp(psi_fl_p) - 1.0))
            times_out.append({
                "t_load_s": t_s,
                "eps_equiv": float(t_s * 4e-5),
                "ss_exact_rel_err": res_fl["ss_exact_max_rel_err"],
                "equil_ratio": float(th_fl_p / (1089.4e-6 * np.exp(psi_fl_p))),
                "f_eq_flaw": feq_fl_p,
            })
        blunted_flaw_pde_check.append({
            "a_flaw_um": a_um,
            "sigma_app_MPa": sig_MPa,
            "K_I_MPa_sqrtm": float(K_I_fl * 1e-6),
            "rho_eff_nm": 260.0,
            "probe_nm": [130.0, 0.0],
            "probe_sh_GPa": float(sh_fl_p * 1e-9),
            "probe_psi": float(psi_fl_p),
            "time_series": times_out,
        })

    return {
        "spatial_temporal_convergence": spatial_temporal_table,
        "strain_rate_kinetic_crossover": strain_rate_table,
        "nonlinear_oriani_trap_pdz_run": {
            "D_lat_m2_s": D_lat_Ni,
            "theta_L0_appm": float(theta_L0 * 1e6),
            "theta_tip_appm": float(res_oriani_pdz["theta_tip_hist"][-1] * 1e6),
            "enrichment_factor": float(res_oriani_pdz["theta_tip_hist"][-1] / theta_L0),
            "equil_ratio": res_oriani_pdz["equilibration_ratio_final"],
            "f_eq_enrichment": f_eq_725_pdz,
            "ss_exact_rel_err": res_oriani_pdz["ss_exact_max_rel_err"],
        },
        "pure_ni_2d_pde_run": {
            "D_lat_m2_s": D_lat_Ni,
            "t_load_s": 2000.0,
            "peak_sh_GPa": res_ni_pde["peak_sigma_h_GPa"],
            "theta_tip_appm": float(res_ni_pde["theta_tip_hist"][-1] * 1e6),
            "equil_ratio": res_ni_pde["equilibration_ratio_final"],
            "f_eq_enrichment": f_eq_Ni_pde,
            "ss_exact_rel_err": res_ni_pde["ss_exact_max_rel_err"],
        },
        "alloy718_2d_pde_check": {
            "h_SB_nm": 40.0,
            "t_load_s": 800.0,
            "L_cont_um": float(L718 * 1e6),
            "probe_nm": [-40.0, -40.0],
            "probe_sh_GPa": float(sh40 * 1e-9),
            "uniform_f_eq_at_minus1h": f_eq_718_unif_40,
            "uniform_ss_exact_rel_err": res_718_unif["ss_exact_max_rel_err"],
            "oriani_pdz_4500_f_eq_at_minus1h": f_eq_718_pdz_40,
            "oriani_pdz_ss_exact_rel_err": res_718_pdz["ss_exact_max_rel_err"],
        },
        "blunted_flaw_2d_pde_check": blunted_flaw_pde_check,
        "discrete_polygonized_pileup_2d_pde_check": discrete_pileup_pde_check,
        "coupled_f_eq_725_uniform": f_eq_725_uniform,
        "coupled_f_eq_725_pdz": f_eq_725_pdz,
        "coupled_f_eq_pure_ni": f_eq_Ni_pde,
        "_plot_cache": {
            "xc": xc, "yc": yc, "sh": sh, "res_2000s": hist_for_plot, "res_pdz": res_oriani_pdz,
        },
    }


def run_all_benchmarks_and_sensitivity(f_eq_725, f_eq_725_pdz, f_eq_Ni, sr_curve):
    print(f"[3/5] Running polycrystal MC convergence & benchmarks (coupled PDE f_eq_725={f_eq_725:.4f}, f_eq_Ni={f_eq_Ni:.4f})...")
    mc_conv_725 = []
    for n_mc in [2000, 10000, 40000, 80000]:
        r = run_alloy725_mc_ensemble(3972.0, N_MC=n_mc, seed=42, f_eq=f_eq_725, f_slip_obs=0.276)
        mc_conv_725.append({
            "N_MC": n_mc,
            "frac_IG_slip": r["frac_IG_slip"],
            "frac_IG_noslip": r["frac_IG_noslip"],
            "frac_angle_gt60": r["frac_angle_gt60"],
            "mean_dt_IGS_um": r["mean_dt_IGS_um"],
        })

    mc_conv_ni = []
    for n_mc in [2000, 10000, 40000, 80000]:
        r = run_pure_ni_mc_ensemble(8.18, N_MC=n_mc, seed=123, f_eq=f_eq_Ni)
        mc_conv_ni.append({
            "N_MC": n_mc,
            "A_IG_pred": r["A_IG_pred"],
            "eps_fail_pred": r["eps_fail_pred"],
            "frac_Sigma3": r["frac_Sigma3"],
            "frac_General": r["frac_General"],
        })

    a725_results = []
    for label, c_appm, fs in [
        ("H-free", 5.0, 0.25),
        ("Low", 1451.0, 0.25),
        ("Medium", 2824.0, 0.392),
        ("High", 3972.0, 0.276),
    ]:
        r = run_alloy725_mc_ensemble(c_appm, N_MC=40000, seed=42, f_eq=f_eq_725, f_slip_obs=fs)
        a725_results.append({"label": label, **r})

    pillar_sweep = []
    for D_um in [1.0, 2.0, 3.0, 4.0, 5.0, 7.5, 10.0, 15.0, 20.0, 30.0, 50.0, 80.0]:
        r = run_alloy725_mc_ensemble(3972.0, N_MC=20000, seed=42, f_eq=f_eq_725, L_cap=D_um * 1e-6)
        pillar_sweep.append({
            "D_um": D_um,
            "crack_prob": r["crack_prob_per_site"],
            "frac_IG_slip": r["frac_IG_slip"],
            "mean_dt_IGS_um": r["mean_dt_IGS_um"],
        })

    ni_results = []
    for label, wppm in [
        ("Uncharged (0 mobile)", 0.0),
        ("3.45 wppm (NaCl -15)", 3.45),
        ("3.91 wppm (NaCl -4)", 3.91),
        ("8.18 wppm (NaOH -4)", 8.18),
        ("14.47 wppm (NaOH -15)", 14.47),
    ]:
        r = run_pure_ni_mc_ensemble(wppm, N_MC=40000, seed=123, f_eq=f_eq_Ni)
        ni_results.append({"label": label, **r})

    contrast_718_725 = run_alloy718_vs_725_contrast(f_eq_725=f_eq_725)
    thresholds_718 = compute_alloy718_conditional_thresholds(f_eq_725=f_eq_725)
    poly_mc_718_945 = run_alloy718_945x_polycrystal_mc(f_eq_725=f_eq_725, N_MC=20000)

    print("[3b/5] Running Alloy 725 cumulative cutoff sweep, friction-drop & self-consistency diagnostics...")
    cutoff_analysis = run_alloy725_cutoff_sweep(f_eq=f_eq_725, N_MC=40000, seed=42)
    friction_analysis = run_alloy725_friction_drop_analysis(f_eq=f_eq_725, N_MC=40000, seed=42)
    r2_diagnostics = run_alloy725_round2_diagnostics(sr_curve=sr_curve, f_eq_static=f_eq_725, f_eq_ni=f_eq_Ni, seed=42)

    print("[4/5] Running expanded one-at-a-time (OAT), joint & 10D/12D global sensitivity sweeps (Alloy 725)...")
    base_725 = get_alloy725_params()
    sensitivity = []
    # (desc, sweep_group, mat_variant, shielding_override, f_eq_val, a_flaw_med_m, f_crack_fail)
    sweep_specs = [
        ("Baseline (PDE uniform f_eq, N_T=3000, chi=0.50, sc0=15.5, rho=260, h=60, f_cr=8%, tau_PDZ=110)", "baseline", base_725, None, f_eq_725, 2.5e-6, 0.08),
        ("Coupled PDE PDZ-conduit f_eq (0.5654)", "oat_fixed_flaw_sc0", base_725, None, f_eq_725_pdz, 2.5e-6, 0.08),
        ("N_T_precip = 2000 appm", "oat_fixed_flaw_sc0", replace(base_725, N_T_precip=2000e-6), None, f_eq_725, 2.5e-6, 0.08),
        ("N_T_precip = 4000 appm", "oat_fixed_flaw_sc0", replace(base_725, N_T_precip=4000e-6), None, f_eq_725, 2.5e-6, 0.08),
        ("chi_HEDE = 0.45", "oat_fixed_flaw_sc0", replace(base_725, chi_HEDE=0.45), None, f_eq_725, 2.5e-6, 0.08),
        ("chi_HEDE = 0.55", "oat_fixed_flaw_sc0", replace(base_725, chi_HEDE=0.55), None, f_eq_725, 2.5e-6, 0.08),
        ("h_SB = 40 nm", "oat_fixed_flaw_sc0", replace(base_725, h_SB=40e-9), None, f_eq_725, 2.5e-6, 0.08),
        ("h_SB = 80 nm", "oat_fixed_flaw_sc0", replace(base_725, h_SB=80e-9), None, f_eq_725, 2.5e-6, 0.08),
        ("Shielding OFF (eta_sh = 0.00)", "oat_fixed_flaw_sc0", base_725, 0.0, f_eq_725, 2.5e-6, 0.08),
        ("Shielding MAX (eta_sh = 0.35)", "oat_fixed_flaw_sc0", base_725, 0.35, f_eq_725, 2.5e-6, 0.08),
        # Expanded OAT sweeps: flaw geometry, clean GB cohesive strength, GB segregation & slip closure
        ("rho_flaw_eff = 200 nm", "oat_flaw_and_gb", replace(base_725, rho_flaw_eff=200e-9), None, f_eq_725, 2.5e-6, 0.08),
        ("rho_flaw_eff = 350 nm", "oat_flaw_and_gb", replace(base_725, rho_flaw_eff=350e-9), None, f_eq_725, 2.5e-6, 0.08),
        ("a_flaw_med = 2.0 um", "oat_flaw_and_gb", base_725, None, f_eq_725, 2.0e-6, 0.08),
        ("a_flaw_med = 3.0 um", "oat_flaw_and_gb", base_725, None, f_eq_725, 3.0e-6, 0.08),
        ("sigma_c0_GB = 14.0 GPa", "oat_flaw_and_gb", replace(base_725, sigma_c0_GB=14.0e9), None, f_eq_725, 2.5e-6, 0.08),
        ("sigma_c0_GB = 17.0 GPa", "oat_flaw_and_gb", replace(base_725, sigma_c0_GB=17.0e9), None, f_eq_725, 2.5e-6, 0.08),
        ("E_b_GB = 0.19 eV", "oat_flaw_and_gb", replace(base_725, E_b_GB_eV=0.190), None, f_eq_725, 2.5e-6, 0.08),
        ("E_b_GB = 0.23 eV", "oat_flaw_and_gb", replace(base_725, E_b_GB_eV=0.230), None, f_eq_725, 2.5e-6, 0.08),
        ("slip_conc_factor = 0.10", "oat_flaw_and_gb", replace(base_725, slip_conc_factor=0.10), None, f_eq_725, 2.5e-6, 0.08),
        ("slip_conc_factor = 0.18", "oat_flaw_and_gb", replace(base_725, slip_conc_factor=0.18), None, f_eq_725, 2.5e-6, 0.08),
        # Round-2 OAT additions: cumulative cracked-GB cutoff f_crack_fail & channel friction stress tau_f_pdz
        ("f_crack_fail = 4.0% (measured FOV lower bound)", "oat_cutoff_measured", base_725, None, f_eq_725, 2.5e-6, 0.04),
        ("f_crack_fail = 12.0% (measured FOV upper bound)", "oat_cutoff_measured", base_725, None, f_eq_725, 2.5e-6, 0.12),
        ("f_crack_fail = 0.5% (earliest cracked GBs)", "oat_cutoff_wide", base_725, None, f_eq_725, 2.5e-6, 0.005),
        ("f_crack_fail = 2.0% (early cumulative)", "oat_cutoff_wide", base_725, None, f_eq_725, 2.5e-6, 0.02),
        ("f_crack_fail = 24.0% (high-damage cumulative)", "oat_cutoff_wide", base_725, None, f_eq_725, 2.5e-6, 0.24),
        ("tau_f_pdz = 210 MPa (half friction drop)", "oat_friction_drop", replace(base_725, tau_f_pdz=210e6), None, f_eq_725, 2.5e-6, 0.08),
        ("tau_f_pdz = 310 MPa (no H friction drop)", "oat_friction_drop", replace(base_725, tau_f_pdz=310e6), None, f_eq_725, 2.5e-6, 0.08),
        # Joint two-parameter bounds (flaw root radius + clean GB strength shifted simultaneously)
        ("Joint benign (rho=350 nm, sigma_c0=17.0 GPa)", "joint_two_param", replace(base_725, rho_flaw_eff=350e-9, sigma_c0_GB=17.0e9), None, f_eq_725, 2.5e-6, 0.08),
        ("Joint severe (rho=200 nm, sigma_c0=14.0 GPa)", "joint_two_param", replace(base_725, rho_flaw_eff=200e-9, sigma_c0_GB=14.0e9), None, f_eq_725, 2.5e-6, 0.08),
    ]
    for desc, grp, m_var, sh_ov, feq_v, a_med, fcf_v in sweep_specs:
        r_lo = run_alloy725_mc_ensemble(1451.0, N_MC=15000, seed=42, mat=m_var, f_eq=feq_v, shielding_override=sh_ov, f_slip_obs=0.25, a_flaw_med=a_med, f_crack_fail=fcf_v)
        r_hi = run_alloy725_mc_ensemble(3972.0, N_MC=15000, seed=42, mat=m_var, f_eq=feq_v, shielding_override=sh_ov, f_slip_obs=0.276, a_flaw_med=a_med, f_crack_fail=fcf_v)
        sensitivity.append({
            "case": desc,
            "group": grp,
            "LowH_crack_prob": r_lo["crack_prob_per_site"],
            "LowH_frac_IG_slip": r_lo["frac_IG_slip"],
            "LowH_frac_TG_slip": r_lo["frac_TG_slip"],
            "LowH_frac_NoSlip": r_lo["frac_IG_noslip"],
            "LowH_dt_IGS_um": r_lo["mean_dt_IGS_um"],
            "HighH_crack_prob": r_hi["crack_prob_per_site"],
            "HighH_frac_IG_slip": r_hi["frac_IG_slip"],
            "HighH_frac_TG_slip": r_hi["frac_TG_slip"],
            "HighH_frac_NoSlip": r_hi["frac_IG_noslip"],
            "HighH_phi_gt60": r_hi["frac_angle_gt60"],
        })

    oat_fixed = [s["HighH_frac_NoSlip"] for s in sensitivity if s["group"] in ("baseline", "oat_fixed_flaw_sc0")]
    oat_all_10 = [s["HighH_frac_NoSlip"] for s in sensitivity if s["group"] in ("baseline", "oat_fixed_flaw_sc0", "oat_flaw_and_gb")]
    oat_all_12_meas = [s["HighH_frac_NoSlip"] for s in sensitivity if s["group"] in ("baseline", "oat_fixed_flaw_sc0", "oat_flaw_and_gb", "oat_cutoff_measured", "oat_friction_drop")]
    oat_all_12_wide = [s["HighH_frac_NoSlip"] for s in sensitivity if s["group"] in ("baseline", "oat_fixed_flaw_sc0", "oat_flaw_and_gb", "oat_cutoff_measured", "oat_cutoff_wide", "oat_friction_drop")]
    joint_all = [s["HighH_frac_NoSlip"] for s in sensitivity if s["group"] == "joint_two_param"]
    sensitivity_summary = {
        "oat_fixed_flaw_and_sigma_c0_range": [min(oat_fixed), max(oat_fixed)],
        "oat_expanded_all_10_params_range": [min(oat_all_10), max(oat_all_10)],
        "oat_12_params_measured_fov_cutoff_range": [min(oat_all_12_meas), max(oat_all_12_meas)],
        "oat_12_params_wide_cutoff_range": [min(oat_all_12_wide), max(oat_all_12_wide)],
        "joint_rho_and_sigma_c0_range": [min(joint_all), max(joint_all)],
    }

    # High-resolution N_MC=40,000 verification of the four key flaw-radius & clean-GB-strength OAT extremes
    oat_40k_check = []
    for desc, m_var in [
        ("rho_flaw_eff = 200 nm", replace(base_725, rho_flaw_eff=200e-9)),
        ("rho_flaw_eff = 350 nm", replace(base_725, rho_flaw_eff=350e-9)),
        ("sigma_c0_GB = 14.0 GPa", replace(base_725, sigma_c0_GB=14.0e9)),
        ("sigma_c0_GB = 17.0 GPa", replace(base_725, sigma_c0_GB=17.0e9)),
    ]:
        r_hi40 = run_alloy725_mc_ensemble(3972.0, N_MC=40000, seed=42, mat=m_var, f_eq=f_eq_725, f_slip_obs=0.276)
        oat_40k_check.append({
            "case": desc,
            "N_MC": 40000,
            "HighH_frac_IG_slip": r_hi40["frac_IG_slip"],
            "HighH_frac_TG_slip": r_hi40["frac_TG_slip"],
            "HighH_frac_NoSlip": r_hi40["frac_IG_noslip"],
            "HighH_phi_gt60": r_hi40["frac_angle_gt60"],
        })

    # 10D LHS (fixed f_crack=8%, tau_f_pdz=110 MPa) & 12D LHS (adding f_crack_fail & tau_f_pdz)
    lhs_global = run_alloy725_lhs_global_sensitivity(
        f_eq_uniform=f_eq_725, f_eq_pdz=f_eq_725_pdz, M_lhs=128, N_MC=5000, seed=2026
    )
    lhs_12d_measured = run_alloy725_lhs_12d_global_sensitivity(
        f_eq_uniform=f_eq_725, f_eq_pdz=f_eq_725_pdz, f_crack_bounds=(0.04, 0.12), M_lhs=128, N_MC=5000, seed=2026
    )
    lhs_12d_wide = run_alloy725_lhs_12d_global_sensitivity(
        f_eq_uniform=f_eq_725, f_eq_pdz=f_eq_725_pdz, f_crack_bounds=(0.005, 0.24), M_lhs=128, N_MC=5000, seed=2026
    )

    return {
        "mc_convergence_alloy725": mc_conv_725,
        "mc_convergence_pure_ni": mc_conv_ni,
        "benchmark1_alloy725": a725_results,
        "benchmark1b_micropillar_cutoff": pillar_sweep,
        "benchmark1c_alloy725_cutoff_sweep": cutoff_analysis,
        "benchmark1d_alloy725_friction_drop": friction_analysis,
        "benchmark1e_alloy725_diagnostics": r2_diagnostics,
        "benchmark2_pure_ni": ni_results,
        "benchmark3_alloy718_vs_725": contrast_718_725,
        "benchmark3_alloy718_thresholds": thresholds_718,
        "benchmark3_alloy718_945x_polycrystal_mc": poly_mc_718_945,
        "sensitivity_alloy725": sensitivity,
        "sensitivity_alloy725_summary": sensitivity_summary,
        "sensitivity_alloy725_oat_40k_check": oat_40k_check,
        "sensitivity_alloy725_lhs_10d": lhs_global,
        "sensitivity_alloy725_lhs_12d_measured_fov": lhs_12d_measured,
        "sensitivity_alloy725_lhs_12d_wide_cutoff": lhs_12d_wide,
    }


def make_figures(pileup_res, transport_res, bench_res):
    print("[5/5] Generating 6 publication-grade figures...")
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})
    f_eq_725 = transport_res["coupled_f_eq_725_uniform"]

    # --- Figure 1: Exact 2D Pileup Hydrostatic Field & Transient H-Transport Kinetics ---
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    pc = transport_res["_plot_cache"]
    xc_um = pc["xc"] * 1e6
    yc_um = pc["yc"] * 1e6
    sh_GPa = np.clip(pc["sh"] * 1e-9, -4.5, 4.5)
    ix = np.abs(xc_um) <= 0.8
    iy = np.abs(yc_um) <= 0.8
    im0 = axes[0].contourf(xc_um[ix], yc_um[iy], sh_GPa[np.ix_(ix, iy)].T, levels=25, cmap="RdBu_r", vmin=-4.5, vmax=4.5)
    axes[0].axvline(0.0, color="k", ls="--", lw=1.2, label="Obstacle / GB")
    axes[0].plot([0.0, 0.8], [0.0, 0.0], color="k", lw=2.5, label=r"Slip band ($h_{SB}=60$ nm)")
    axes[0].set_title(r"(a) Exact Pileup $\sigma_h(x,y)$ (GPa)")
    axes[0].set_xlabel(r"$x$ ($\mu$m)")
    axes[0].set_ylabel(r"$y$ ($\mu$m)")
    axes[0].legend(loc="upper right", fontsize=8)
    plt.colorbar(im0, ax=axes[0], shrink=0.85)

    th_rat = pc["res_2000s"]["theta_final"] / 39.4e-6
    im1 = axes[1].contourf(
        xc_um[ix], yc_um[iy], np.log10(np.maximum(0.05, th_rat[np.ix_(ix, iy)].T)),
        levels=25, cmap="inferno", vmin=-1.0, vmax=1.2
    )
    axes[1].axvline(0.0, color="w", ls="--", lw=1.2)
    axes[1].set_title(r"(b) Transient $\log_{10}(c_L / c_{L,0})$ at $t=2000$ s")
    axes[1].set_xlabel(r"$x$ ($\mu$m)")
    axes[1].set_ylabel(r"$y$ ($\mu$m)")
    plt.colorbar(im1, ax=axes[1], shrink=0.85)

    sr = transport_res["strain_rate_kinetic_crossover"]
    pi_vals = [d["Pi_diff_2D"] for d in sr]
    eq_vals = [d["equil_ratio"] for d in sr]
    feq_vals = [d["f_eq_enrichment"] for d in sr]
    axes[2].semilogx(pi_vals, eq_vals, "o-", color="#1f77b4", lw=2, ms=6, label=r"$c_L^{\mathrm{tip}} / c_{L,\mathrm{eq}}^{\mathrm{tip}}$")
    axes[2].semilogx(pi_vals, feq_vals, "s--", color="#d62728", lw=2, ms=6, label=r"Normalized $f_{\mathrm{eq}}$")
    axes[2].axvline(sr[1]["Pi_diff_2D"], color="gray", ls=":", lw=1.2)
    axes[2].text(sr[1]["Pi_diff_2D"] * 0.25, 0.72, "Alloy 725\n($4\\times10^{-5}$/s)", fontsize=8, ha="center")
    axes[2].set_xlabel(r"2D Damköhler Number $\Pi_{\mathrm{diff}} = D_{\mathrm{app}} t_{\mathrm{load}} / (r_{\mathrm{lobe}}^2 e^{\psi})$")
    axes[2].set_ylabel("Kinetic Equilibration Metric")
    axes[2].set_title("(c) Kinetic Drift-Diffusion Crossover")
    axes[2].set_ylim(-0.02, 0.88)
    axes[2].legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1_pileup_and_transport.png"), dpi=180)
    plt.close(fig)

    # --- Figure 2: Harmonized Alloy 725 Regime Map & Exact Three-Mode Phase Diagram ---
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 5.0))
    a725 = get_alloy725_params()
    c_grid = np.linspace(10.0, 4800.0, 55)
    L_grid = np.geomspace(1.5, 90.0, 50)
    mode_map = np.zeros((len(L_grid), len(c_grid)))
    mode_code = {"No-Crack": 0, "TG-Slip": 1, "IG-Slip": 2, "IG-NoSlip": 3}
    # Harmonized a_flaw = 4.5 um (upper-tail cuboidal carbide / FIB mark; capped at 0.04*L for small pillars)
    for i, L_um in enumerate(L_grid):
        for j, c_a in enumerate(c_grid):
            a_fl = min(a725.a_flaw_typ, 0.04 * L_um * 1e-6) if L_um < 12.0 else a725.a_flaw_typ
            r = simulate_strain_race(a725, c_a * 1e-6, L_um * 1e-6, f_eq=f_eq_725, a_flaw=a_fl, eps_max=0.14, n_eps=160)
            mode_map[i, j] = mode_code[r["winner"]]
    cmap = matplotlib.colors.ListedColormap(["#e0e0e0", "#2ca02c", "#1f77b4", "#d62728"])
    axes[0].pcolormesh(c_grid, L_grid, mode_map, cmap=cmap, vmin=-0.5, vmax=3.5, shading="auto", alpha=0.82)
    axes[0].set_yscale("log")
    axes[0].axhline(5.0, color="k", ls="--", lw=1.4, label=r"Lu & Wang pillar cutoff ($D < 5\,\mu$m)")
    for lbl, cx in [("H-free", 40), ("Low-H", 1451), ("Med-H", 2824), ("High-H", 3972)]:
        axes[0].plot(cx, 45.0, "ko", ms=7, mfc="yellow")
        axes[0].text(cx, 54.0, lbl, ha="center", fontsize=8, fontweight="bold")
    axes[0].plot(3000.0, 3.0, "ks", ms=7, mfc="white")
    axes[0].text(3000.0, 2.0, "Lu & Wang pillars\n(0 cracks)", ha="center", fontsize=8)
    axes[0].set_xlabel(r"Near-Surface Total H Concentration $c_{\mathrm{tot}}$ (appm)")
    axes[0].set_ylabel(r"Slip-Band / Specimen Length $L$ ($\mu$m)")
    axes[0].set_title(r"(a) Alloy 725 Regime Map ($a_{\mathrm{flaw}}=4.5\,\mu$m carbide/FIB)" + "\n(Gray: No-Crack, Blue: IG-Slip, Red: IG-NoSlip)")
    axes[0].legend(loc="lower left", fontsize=8)

    # Panel (b): Exact Orthogonal Three-Mode Phase Diagram (continuous Pi_slip/HEDE = R_NS(eps_slip))
    axes[1].fill_between([0.08, 1.0], 0.30, 1.0, color="#2ca02c", alpha=0.20)
    axes[1].fill_between([1.0, 6.0], 0.30, 1.0, color="#1f77b4", alpha=0.20)
    axes[1].fill_between([0.08, 6.0], 1.0, 2.8, color="#d62728", alpha=0.18)
    axes[1].plot([1.0, 1.0], [0.30, 1.0], "k-", lw=1.6)
    axes[1].axhline(1.0, color="k", lw=1.6)
    axes[1].text(0.28, 0.42, "Mode TG-Slip\n(Intragranular DSB\nHESIV / shear)", ha="center", fontsize=9, fontweight="bold", color="#1b5e20")
    axes[1].text(2.8, 0.42, "Mode IG-Slip\n(Arrested-slip\nGB / CTB decohesion)", ha="center", fontsize=9, fontweight="bold", color="#0d47a1")
    axes[1].text(0.36, 1.95, "Mode IG-NoSlip\n(Direct HEDE at flaws /\ninclusions / GB phases)", ha="center", fontsize=9, fontweight="bold", color="#b71c1c")

    c7_by_name = {d["case"]: d for d in bench_res["benchmark3_alloy718_vs_725"]}
    d_725_lo = c7_by_name["Alloy 725 (Low-H, 1451 appm, T=1/3, a=4.5 um)"]
    d_725_md = c7_by_name["Alloy 725 (Med-H, 2824 appm, T=1/3, a=4.5 um)"]
    d_725_hi = c7_by_name["Alloy 725 (High-H, 3972 appm, T=1/3, a=4.5 um)"]
    d_718_lo_uniax = c7_by_name["Alloy 718 (1500 appm, T=1/3, a=3.5 um)"]
    d_718_lo_hiT = c7_by_name["Alloy 718 (1500 appm, T=0.85, a=3.5 um)"]
    d_718_md_hiT_35 = c7_by_name["Alloy 718 (3000 appm, T=0.85, a=3.5 um)"]
    d_718_md_hiT_45 = c7_by_name["Alloy 718 (3000 appm, T=0.85, a=4.5 um)"]
    d_718_delta = c7_by_name["Alloy 718 + GB delta-phase (2500 appm, T=0.85, a=3.5 um)"]

    # Curved dashed arrow showing conditional shift in Alloy 718 (1500 appm) from T=1/3 -> T=0.85
    # Curves cleanly underneath the Alloy 725 Low-H circle marker
    axes[1].annotate(
        "",
        xy=(d_718_lo_hiT["Pi_IG_TG"] * 1.04, d_718_lo_hiT["Pi_slip_HEDE"] * 0.94),
        xytext=(d_718_lo_uniax["Pi_IG_TG"], d_718_lo_uniax["Pi_slip_HEDE"] * 0.93),
        arrowprops=dict(
            arrowstyle="->", color="#1b5e20", lw=1.5, ls="--",
            connectionstyle="arc3,rad=-0.26",
        ),
        zorder=4,
    )
    axes[1].text(
        1.45, 0.59, r"718 (1500): $T=1/3 \to 0.85$",
        fontsize=7.6, color="#1b5e20", ha="center", fontweight="bold",
        bbox=dict(facecolor="white", alpha=0.82, edgecolor="none", pad=1.2), zorder=7,
    )

    # Dotted arrow showing conditional flaw-size shift in Alloy 718 (3000 appm, T=0.85): a=3.5 -> 4.5 um
    axes[1].annotate(
        "",
        xy=(d_718_md_hiT_45["Pi_IG_TG"], d_718_md_hiT_45["Pi_slip_HEDE"] * 0.985),
        xytext=(d_718_md_hiT_35["Pi_IG_TG"], d_718_md_hiT_35["Pi_slip_HEDE"] * 1.015),
        arrowprops=dict(arrowstyle="->", color="#b71c1c", lw=1.4, ls=":"),
    )

    pts = [
        ("725 Low-H (T=1/3)", d_725_lo, "o", "#1f77b4", (0.94, 1.10), "center"),
        ("725 Med-H", d_725_md, "o", "#ff7f0e", (1.10, 0.98), "left"),
        ("725 High-H", d_725_hi, "o", "#d62728", (1.10, 1.02), "left"),
        ("718 (1500,\nT=1/3)", d_718_lo_uniax, "^", "#1f77b4", (1.12, 0.92), "left"),
        ("718 (1500,\nT=0.85, a=3.5)", d_718_lo_hiT, "^", "#2ca02c", (0.86, 0.89), "right"),
        ("718 (3000, T=0.85,\na=3.5 -> 4.5)", d_718_md_hiT_45, "s", "#d62728", (0.84, 1.04), "right"),
        ("", d_718_md_hiT_35, "s", "#2ca02c", (1.0, 1.0), "left"),
        ("718 + GB delta", d_718_delta, "D", "#9467bd", (0.96, 1.14), "center"),
    ]
    for lbl, d, mk, col, (fx_l, fy_l), ha_l in pts:
        px = np.clip(d["Pi_IG_TG"], 0.1, 5.5)
        py = np.clip(d["Pi_slip_HEDE"], 0.32, 2.6)
        axes[1].plot(px, py, mk, color=col, ms=8.5, mec="k", mew=0.8, zorder=5)
        if lbl:
            axes[1].text(px * fx_l, py * fy_l, lbl, fontsize=7.6, fontweight="bold", ha=ha_l, zorder=6)
    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].set_xlim(0.08, 6.0)
    axes[1].set_ylim(0.30, 2.8)
    axes[1].set_xlabel(r"$\Pi_{\mathrm{IG/TG}} = \Delta d_t^{\mathrm{TG}} / \Delta d_t^{\mathrm{IG}}$ (all plotted points satisfy $\Pi_{\mathrm{trans}} > 1$)")
    axes[1].set_ylabel(r"$\Pi_{\mathrm{slip/HEDE}} = R_{\mathrm{NS}}(\varepsilon_{\mathrm{slip}})$ (continuous)")
    axes[1].set_title("(b) Exact Three-Mode Dimensionless Phase Diagram")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_regime_diagrams.png"), dpi=180)
    plt.close(fig)

    # --- Figure 3: Alloy 725 4-Level H Validation (ALL 3 modes shown!) & Micropillar Cutoff ---
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    a7 = bench_res["benchmark1_alloy725"][1:]
    labels = [r["label"] for r in a7]
    x_pos = np.arange(len(labels))
    ig_s = [r["frac_IG_slip"] * 100 for r in a7]
    ig_ns = [r["frac_IG_noslip"] * 100 for r in a7]
    tg_s = [r["frac_TG_slip"] * 100 for r in a7]

    axes[0].bar(x_pos - 0.25, ig_s, width=0.24, color="#1f77b4", label="Mode IG-Slip")
    axes[0].bar(x_pos, ig_ns, width=0.24, color="#d62728", label="Mode IG-NoSlip")
    axes[0].bar(x_pos + 0.25, tg_s, width=0.24, color="#2ca02c", label="Mode TG-Slip")
    axes[0].set_xticks(x_pos)
    axes[0].set_xticklabels([f"{l}\n({int(r['c_tot_appm'])} appm)" for l, r in zip(labels, a7)])
    axes[0].set_ylabel("Cumulative Share of Cracked GBs (%)")
    axes[0].set_title("(a) Alloy 725 Cumulative Shares (8% Cracked GBs)")
    axes[0].legend(fontsize=8)
    axes[0].set_ylim(0, 100)

    ang_mod = [r["frac_angle_gt60"] * 100 for r in a7]
    ang_exp = [20.0, 20.0, 55.0]
    axes[1].plot(x_pos, ang_mod, "o-", color="#1f77b4", lw=2, ms=7, label="Model (3D->2D trace > 60°)")
    axes[1].plot(x_pos, ang_exp, "s--", color="k", lw=2, ms=7, label="PMC466962 Exp.")
    axes[1].set_xticks(x_pos)
    axes[1].set_xticklabels(labels)
    axes[1].set_ylabel(r"Cracks with Inclination $> 60^\circ$ (%)")
    axes[1].set_title("(b) Mode-I Angle Shift vs PMC466962")
    axes[1].set_ylim(0, 75)
    axes[1].legend(fontsize=8)

    ps = bench_res["benchmark1b_micropillar_cutoff"]
    Ds = [d["D_um"] for d in ps]
    Pcr = [d["crack_prob"] * 100 for d in ps]
    axes[2].semilogx(Ds, Pcr, "o-", color="#1f77b4", lw=2, ms=6, label="Predicted crack prob. (%)")
    axes[2].axvspan(1.0, 5.0, color="#2ca02c", alpha=0.18, label=r"Lu & Wang ($D < 5\,\mu$m: 0 cracks)")
    axes[2].axvline(5.0, color="#2ca02c", ls="--", lw=1.4)
    axes[2].set_xlabel(r"Specimen / Pillar Diameter $D$ ($\mu$m)")
    axes[2].set_ylabel("Initiated Crack Probability per GB (%)")
    axes[2].set_title("(c) Size-Effect Cutoff (High-H Alloy 725)")
    axes[2].legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig3_alloy725_and_micropillar.png"), dpi=180)
    plt.close(fig)

    # --- Figure 4: Pure Ni (Quan 2025) Unified-Cohesion Benchmark ---
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ni = bench_res["benchmark2_pure_ni"]
    wppms = [r["c_wppm"] for r in ni]
    aig_mod = [r["A_IG_pred"] * 100 for r in ni]
    aig_exp = [0.0, 25.0, 12.0, 58.0, 65.0]
    axes[0].plot(wppms, aig_mod, "o-", color="#1f77b4", lw=2, ms=7, label=r"Model $A_{\mathrm{IG}}$ (unified 15.5 GPa)")
    axes[0].plot(wppms, aig_exp, "s--", color="k", lw=1.8, ms=7, label="Quan et al. (2025) Fig. 5a")
    axes[0].set_xlabel("Bulk H Concentration (wppm)")
    axes[0].set_ylabel(r"Intergranular Fracture Share $A_{\mathrm{IG}}$ (%)")
    axes[0].set_title("(a) Pure Ni IG Crossover (4–14.5 wppm H)")
    axes[0].legend(fontsize=8.5)
    axes[0].set_ylim(-3, 80)

    cats = [r"$\Sigma 3$", r"$\Sigma$-low ($3<\Sigma\leq 29$)", "General HAGB"]
    base_f = [46.0, 3.0, 51.0]
    exp_f = [8.0, 24.0, 68.0]
    mod_f = [
        np.mean([r["frac_Sigma3"] for r in ni[1:]]) * 100,
        np.mean([r["frac_Sigma_low"] for r in ni[1:]]) * 100,
        np.mean([r["frac_General"] for r in ni[1:]]) * 100,
    ]
    xp = np.arange(3)
    axes[1].bar(xp - 0.25, base_f, width=0.24, color="#bdbdbd", label="Baseline microstructure")
    axes[1].bar(xp, mod_f, width=0.24, color="#1f77b4", label="Model (unified non-$\\Sigma 3$)")
    axes[1].bar(xp + 0.25, exp_f, width=0.24, color="#d62728", label="Quan et al. (349 cracks)")
    axes[1].set_xticks(xp)
    axes[1].set_xticklabels(cats)
    axes[1].set_ylabel("GB Fraction (%)")
    axes[1].set_title(r"(b) Pure Ni GB Character Resistance ($\Sigma 3$ vs HAGB)")
    axes[1].legend(fontsize=8)
    axes[1].set_ylim(0, 105)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_pure_ni_and_718.png"), dpi=180)
    plt.close(fig)

    # --- Figure 5: Alloy 725 Global Sensitivity Decomposition & Alloy 718 (T, a_flaw) Conditionality ---
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.8))

    # Panel (a): OAT Tornado Chart + 10D LHS Variance Decomposition (sorted by variance share)
    sens_map = {s["case"]: s["HighH_frac_NoSlip"] * 100.0 for s in bench_res["sensitivity_alloy725"]}
    base_ns = sens_map["Baseline (PDE uniform f_eq, N_T=3000, chi=0.50, sc0=15.5, rho=260, h=60, f_cr=8%, tau_PDZ=110)"]
    lhs = bench_res["sensitivity_alloy725_lhs_10d"]
    var_map = {d["param"]: d["variance_share_pct"] for d in lhs["variance_decomposition"]}

    tornado_rows = [
        ("rho_eff_nm",      r"$\rho_{\mathrm{eff}}$ (200–350 nm)",     sens_map["rho_flaw_eff = 350 nm"], sens_map["rho_flaw_eff = 200 nm"], "#d62728"),
        ("sigma_c0_GPa",    r"$\sigma_{c,0}^{\mathrm{GB}}$ (14–17 GPa)",sens_map["sigma_c0_GB = 17.0 GPa"], sens_map["sigma_c0_GB = 14.0 GPa"], "#d62728"),
        ("a_flaw_med_um",   r"$a_{\mathrm{flaw,med}}$ (2.0–3.0 $\mu$m)",sens_map["a_flaw_med = 2.0 um"], sens_map["a_flaw_med = 3.0 um"], "#d62728"),
        ("chi_HEDE",        r"$\chi_{\mathrm{HEDE}}$ (0.45–0.55)",     sens_map["chi_HEDE = 0.45"], sens_map["chi_HEDE = 0.55"], "#1f77b4"),
        ("N_T_precip_appm", r"$N_T^{\gamma''}$ (2000–4000 appm)",       sens_map["N_T_precip = 4000 appm"], sens_map["N_T_precip = 2000 appm"], "#1f77b4"),
        ("E_b_GB_eV",       r"$E_b^{\mathrm{GB}}$ (0.19–0.23 eV)",      sens_map["E_b_GB = 0.19 eV"], sens_map["E_b_GB = 0.23 eV"], "#ff7f0e"),
        ("lambda_SB",       r"$\lambda_{\mathrm{SB}}$ (0.10–0.18)",     sens_map["slip_conc_factor = 0.18"], sens_map["slip_conc_factor = 0.10"], "#ff7f0e"),
        ("h_SB_nm",         r"$h_{\mathrm{SB}}$ (40–80 nm)",            sens_map["h_SB = 40 nm"], sens_map["h_SB = 80 nm"], "#1f77b4"),
        ("eta_sh",          r"$\eta_{\mathrm{sh}}$ (0.00–0.35)",        sens_map["Shielding OFF (eta_sh = 0.00)"], sens_map["Shielding MAX (eta_sh = 0.35)"], "#1f77b4"),
        ("f_eq",            r"$f_{\mathrm{eq}}$ (0.441–0.565)",         base_ns, sens_map["Coupled PDE PDZ-conduit f_eq (0.5654)"], "#1f77b4"),
    ]
    tornado_rows.sort(key=lambda r: var_map[r[0]])  # bottom-to-top ascending so top is largest!
    y_idx = np.arange(len(tornado_rows))
    for yi, (pkey, lbl, lo_v, hi_v, col) in enumerate(tornado_rows):
        axes[0].barh(yi, hi_v - lo_v, left=lo_v, height=0.62, color=col, alpha=0.80, edgecolor="k", lw=0.6)
        axes[0].text(max(hi_v, base_ns) + 1.4, yi, f"{var_map[pkey]:.1f}%", va="center", ha="left", fontsize=8.0, fontweight="bold")
    l_base = axes[0].axvline(base_ns, color="k", ls="--", lw=1.2, label="Baseline (44.3%)")
    l_fix = axes[0].axvspan(26.7, 61.4, color="#1f77b4", alpha=0.08, label="Fixed-flaw OAT (26.7–61.4%)")
    p_red = Patch(facecolor="#d62728", edgecolor="k", lw=0.6, alpha=0.80, label="Flaw & clean GB")
    p_blu = Patch(facecolor="#1f77b4", edgecolor="k", lw=0.6, alpha=0.80, label="Original 5 OAT")
    p_org = Patch(facecolor="#ff7f0e", edgecolor="k", lw=0.6, alpha=0.80, label=r"$E_b^{\mathrm{GB}}$ & $\lambda_{\mathrm{SB}}$")
    axes[0].set_yticks(y_idx)
    axes[0].set_yticklabels([r[1] for r in tornado_rows], fontsize=8.3)
    axes[0].set_xlabel("High-H Alloy 725 No-Slip Share (%)  [labels: 10D var. share]")
    axes[0].set_xlim(12, 88)
    axes[0].set_title("(a) OAT Tornado & 10D Variance Share")
    axes[0].legend(handles=[p_red, p_blu, p_org, l_base, l_fix], loc="lower right", fontsize=6.9, framealpha=0.92)

    # Panel (b): 10D LHS Joint Low-H vs High-H Scatter (M = 128 simultaneous draws)
    lo_s = np.array(lhs["samples_low_H_NoSlip"]) * 100.0
    hi_s = np.array(lhs["samples_high_H_NoSlip"]) * 100.0
    axes[1].scatter(lo_s, hi_s, s=26, c="#1f77b4", alpha=0.72, edgecolors="k", linewidths=0.4, label=f"10D LHS (M={lhs['M_lhs']})")
    axes[1].plot([0, 100], [0, 100], "k--", lw=1.2, label="No-shift line (High = Low)")
    axes[1].plot(3.0, base_ns, "*", color="#d62728", ms=12, mec="k", mew=0.7, zorder=6, label="Baseline (3.0%, 44.3%)")
    p05, p95 = lhs["high_H_NoSlip_summary"]["p05_p95"]
    axes[1].axhspan(p05 * 100.0, p95 * 100.0, color="#ff7f0e", alpha=0.14, label=f"High-H 5–95%: {p05*100:.1f}–{p95*100:.1f}%")
    axes[1].text(
        0.52, 0.14,
        f"Monotonic rise:\n{lhs['monotonic_rise_count']}/{lhs['M_lhs']} (100%)\nLinear $R^2={lhs['linear_R2']*100:.1f}\\%$\nFlaw+$\\sigma_{{c,0}}$: {lhs['flaw_plus_sigma_c0_variance_share_pct']:.1f}% var.",
        transform=axes[1].transAxes, fontsize=8.0,
        bbox=dict(facecolor="white", alpha=0.88, edgecolor="#cccccc", pad=3.5),
    )
    axes[1].set_xlim(-1, 38)
    axes[1].set_ylim(0, 105)
    axes[1].set_xlabel("Low-H (1451 appm) No-Slip Share (%)")
    axes[1].set_ylabel("High-H (3972 appm) No-Slip Share (%)")
    axes[1].set_title("(b) 10D Joint LHS Global Uncertainty")
    axes[1].legend(loc="upper left", fontsize=7.4)

    # Panel (c): Alloy 718 (3000 appm) Conditional Mode Map in (T, a_flaw) Space
    a718 = get_alloy718_params()
    T_vec = np.linspace(1.0 / 3.0, 1.05, 45)
    a_vec = np.linspace(2.0, 5.2, 41)
    m_grid = np.zeros((len(a_vec), len(T_vec)))
    mc_map = {"No-Crack": 0, "TG-Slip": 1, "IG-Slip": 2, "IG-NoSlip": 3}
    for ia, a_u in enumerate(a_vec):
        for it, t_u in enumerate(T_vec):
            rr = simulate_strain_race(a718, 3000e-6, 45e-6, triaxiality=float(t_u), f_eq=f_eq_725, a_flaw=float(a_u) * 1e-6, eps_max=0.18, n_eps=200)
            m_grid[ia, it] = mc_map[rr["winner"]]
    cmap5 = matplotlib.colors.ListedColormap(["#e0e0e0", "#2ca02c", "#1f77b4", "#d62728"])
    axes[2].pcolormesh(T_vec, a_vec, m_grid, cmap=cmap5, vmin=-0.5, vmax=3.5, shading="auto", alpha=0.72)
    axes[2].axvline(0.828, color="k", ls="-", lw=1.4)
    axes[2].axvline(0.749, color="#1b5e20", ls="--", lw=1.3, label=r"1500 appm $T_{\mathrm{crit}}=0.749$")
    axes[2].axhline(3.87, color="k", ls="-", lw=1.4)
    # Key points
    axes[2].plot(1.0 / 3.0, 3.5, "o", color="white", mec="k", ms=8, mew=1.2, zorder=6)
    axes[2].text(0.355, 3.30, "Uniaxial T=1/3\n(IG-Slip)", fontsize=7.4, fontweight="bold", color="white")
    axes[2].plot(0.70, 3.5, "o", color="#ffdd57", mec="k", ms=6.5, mew=0.9, zorder=6, label=r"$T=0.70, 0.80$: IG-Slip")
    axes[2].plot(0.80, 3.5, "o", color="#ffdd57", mec="k", ms=6.5, mew=0.9, zorder=6)
    axes[2].plot(0.85, 3.5, "^", color="#7CFC00", mec="k", ms=8.5, mew=1.1, zorder=7)
    axes[2].text(0.865, 3.25, "(0.85, 3.5)\nTG-Slip", fontsize=7.4, fontweight="bold", color="k", bbox=dict(facecolor="white", alpha=0.75, edgecolor="none", pad=1.0))
    axes[2].plot(0.85, 4.5, "s", color="#ffcccc", mec="k", ms=8.0, mew=1.1, zorder=7)
    axes[2].text(0.865, 4.55, "(0.85, 4.5)\nIG-NoSlip", fontsize=7.4, fontweight="bold", color="white")
    axes[2].text(0.58, 2.58, "Mode IG-Slip", fontsize=9.0, fontweight="bold", color="white", ha="center")
    axes[2].text(0.94, 2.35, "TG-Slip", fontsize=9.0, fontweight="bold", color="white", ha="center")
    axes[2].text(0.535, 4.63, "Mode IG-NoSlip\n" + r"($a_{\mathrm{flaw}} \geq 3.87\,\mu$m at $T=0.85$)", fontsize=7.8, fontweight="bold", color="white", ha="center")
    axes[2].set_xlabel(r"Assumed Local Stress Triaxiality $T$")
    axes[2].set_ylabel(r"Flaw Half-Size $a_{\mathrm{flaw}}$ ($\mu$m)")
    axes[2].set_title("(c) Alloy 718 (3000 appm) Conditional Map")
    axes[2].legend(loc="lower left", fontsize=7.2, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig5_sensitivity_and_conditionality.png"), dpi=180)
    plt.close(fig)

    # --- Figure 6: Alloy 725 Cumulative Cutoff Dependence, Channel Friction Drop & 12D Variance ---
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.7))

    # Panel (a): Cumulative No-Slip Share vs Cracked-GB Cutoff f_crack_fail
    cs = bench_res["benchmark1c_alloy725_cutoff_sweep"]["cutoff_sweep"]
    fcs = [r["f_crack_fail"] * 100.0 for r in cs]
    lo_ns_c = [r["Low"]["frac_IG_noslip"] * 100.0 for r in cs]
    md_ns_c = [r["Med"]["frac_IG_noslip"] * 100.0 for r in cs]
    hi_ns_c = [r["High"]["frac_IG_noslip"] * 100.0 for r in cs]

    axes[0].axvspan(4.07, 11.84, color="#ff7f0e", alpha=0.12, label="PMC466962 FOV range (4.1–11.8%)")
    axes[0].axvline(8.0, color="k", ls="--", lw=1.2, label="Baseline cutoff (8%)")
    axes[0].plot(fcs, hi_ns_c, "o-", color="#d62728", lw=2.0, ms=5.5, label="High H (3972 appm)")
    axes[0].plot(fcs, md_ns_c, "s-", color="#ff7f0e", lw=2.0, ms=5.5, label="Med H (2824 appm)")
    axes[0].plot(fcs, lo_ns_c, "^-", color="#1f77b4", lw=2.0, ms=5.5, label="Low H (1451 appm)")
    # Mark measured per-level GB/n_GB5 points (5.0%, 7.84%, 10.53%)
    meas_ngb5 = bench_res["benchmark1c_alloy725_cutoff_sweep"]["measured_per_level_cutoffs"][1]["levels"]
    for lv, col in zip(meas_ngb5, ["#1f77b4", "#ff7f0e", "#d62728"]):
        axes[0].plot(lv["f_crack_target"] * 100.0, lv["frac_IG_noslip"] * 100.0, "*", color=col, mec="k", ms=11, mew=0.8, zorder=7)
    axes[0].plot([], [], "*", color="gray", mec="k", ms=10, label=r"Measured GB/$n_{\mathrm{GB5}}$ (5.0, 7.8, 10.5%)")
    axes[0].set_xscale("log")
    axes[0].set_xlim(0.45, 28.0)
    axes[0].set_ylim(-2, 106)
    axes[0].set_xticks([0.5, 1, 2, 4, 8, 12, 24])
    axes[0].get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    axes[0].set_xlabel(r"Cumulative Cracked-GB Cutoff $f_{\mathrm{crack,fail}}$ (%)")
    axes[0].set_ylabel("Cumulative Mode IG-NoSlip Share (%)")
    axes[0].set_title("(a) Cumulative Cutoff Dependence (Alloy 725)")
    axes[0].legend(loc="upper right", fontsize=6.7, framealpha=0.93)

    # Panel (b): Channel Friction Stress tau_f_pdz Sweep (110 -> 310 MPa)
    ft = bench_res["benchmark1d_alloy725_friction_drop"]["tau_f_pdz_sweep"]
    taus = [r["tau_f_pdz_MPa"] for r in ft]
    lo_igs_t = [r["Low"]["frac_IG_slip"] * 100.0 for r in ft]
    lo_ns_t = [r["Low"]["frac_IG_noslip"] * 100.0 for r in ft]
    hi_igs_t = [r["High"]["frac_IG_slip"] * 100.0 for r in ft]
    hi_ns_t = [r["High"]["frac_IG_noslip"] * 100.0 for r in ft]
    lo_pcr_t = [r["Low"]["crack_prob"] * 100.0 for r in ft]

    axes[1].plot(taus, lo_igs_t, "^-", color="#1f77b4", lw=2.0, ms=6, label="Low-H IG-Slip (%)")
    axes[1].plot(taus, lo_ns_t, "^--", color="#1f77b4", lw=1.8, ms=5.5, alpha=0.8, label="Low-H No-Slip (%)")
    axes[1].plot(taus, hi_igs_t, "o-", color="#d62728", lw=2.0, ms=6, label="High-H IG-Slip (%)")
    axes[1].plot(taus, hi_ns_t, "o--", color="#d62728", lw=1.8, ms=5.5, alpha=0.8, label="High-H No-Slip (%)")
    axes[1].set_xlabel(r"CTB Channel Friction Stress $\tau_f^{\mathrm{PDZ}}$ (MPa)")
    axes[1].set_ylabel("Cumulative Mode Share at 8% Cutoff (%)")
    axes[1].set_ylim(0, 114)
    axes[1].set_title(r"(b) Effect of H Friction Drop ($310 \to 110$ MPa)")
    ax1b = axes[1].twinx()
    ax1b.plot(taus, lo_pcr_t, "s:", color="#2ca02c", lw=2.0, ms=6, label=r"Low-H cracked GBs ($\varepsilon \leq 14\%$)")
    ax1b.set_ylabel("Low-H Cracked GBs by 14% Cap (%)", color="#1b5e20")
    ax1b.tick_params(axis="y", labelcolor="#1b5e20")
    ax1b.set_ylim(0, 11.4)
    ax1b.grid(False)
    h1, l1 = axes[1].get_legend_handles_labels()
    h2, l2 = ax1b.get_legend_handles_labels()
    axes[1].legend(h1 + h2, l1 + l2, loc="upper center", ncol=2, fontsize=6.4, framealpha=0.93)

    # Panel (c): 12D LHS Variance Decomposition (Measured FOV [4-12%] vs Wide [0.5-24%])
    lhs_m = bench_res["sensitivity_alloy725_lhs_12d_measured_fov"]
    lhs_w = bench_res["sensitivity_alloy725_lhs_12d_wide_cutoff"]
    vm = {d["param"]: d["variance_share_pct"] for d in lhs_m["variance_decomposition"]}
    vw = {d["param"]: d["variance_share_pct"] for d in lhs_w["variance_decomposition"]}
    order_12 = [
        ("f_crack_fail",    r"$f_{\mathrm{crack,fail}}$"),
        ("rho_eff_nm",      r"$\rho_{\mathrm{eff}}$"),
        ("a_flaw_med_um",   r"$a_{\mathrm{flaw,med}}$"),
        ("sigma_c0_GPa",    r"$\sigma_{c,0}^{\mathrm{GB}}$"),
        ("chi_HEDE",        r"$\chi_{\mathrm{HEDE}}$"),
        ("N_T_precip_appm", r"$N_T^{\gamma''}$"),
        ("tau_f_pdz_MPa",   r"$\tau_f^{\mathrm{PDZ}}$"),
        ("E_b_GB_eV",       r"$E_b^{\mathrm{GB}}$"),
    ]
    order_12.reverse()
    yy = np.arange(len(order_12))
    bar_h = 0.36
    axes[2].barh(yy + bar_h / 2, [vm[k] for k, _ in order_12], height=bar_h, color="#1f77b4", alpha=0.85, edgecolor="k", lw=0.5, label=f"12D Measured FOV [4–12%] ($R^2={lhs_m['linear_R2']*100:.0f}\\%$)")
    axes[2].barh(yy - bar_h / 2, [vw[k] for k, _ in order_12], height=bar_h, color="#ff7f0e", alpha=0.85, edgecolor="k", lw=0.5, label=f"12D Wide Cutoff [0.5–24%] ($R^2={lhs_w['linear_R2']*100:.0f}\\%$)")
    for yi, (k, _) in enumerate(order_12):
        axes[2].text(max(vm[k], vw[k]) + 0.8, yi, f"{vm[k]:.1f}% / {vw[k]:.1f}%", va="center", fontsize=7.4)
    axes[2].set_yticks(yy)
    axes[2].set_yticklabels([lbl for _, lbl in order_12], fontsize=8.5)
    axes[2].set_xlim(0, 62)
    axes[2].set_xlabel("High-H No-Slip Variance Share (%)")
    axes[2].set_title("(c) 12D LHS Global Variance Shares")
    axes[2].legend(loc="lower right", fontsize=6.9, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig6_cutoff_and_friction_dependence.png"), dpi=180)
    plt.close(fig)


def main():
    t0 = time.time()
    pileup_res = run_pileup_convergence()
    transport_res = run_h_transport_convergence()
    bench_res = run_all_benchmarks_and_sensitivity(
        f_eq_725=transport_res["coupled_f_eq_725_uniform"],
        f_eq_725_pdz=transport_res["coupled_f_eq_725_pdz"],
        f_eq_Ni=transport_res["coupled_f_eq_pure_ni"],
        sr_curve=transport_res["strain_rate_kinetic_crossover"],
    )

    transport_save = {k: v for k, v in transport_res.items() if k != "_plot_cache"}
    full_out = {
        "runtime_seconds": round(time.time() - t0, 2),
        "pileup": pileup_res,
        "h_transport_2d": transport_save,
        "benchmarks_and_sensitivity": bench_res,
    }
    out_path = os.path.join(OUT_DIR, "results_tables.json")
    with open(out_path, "w") as f:
        json.dump(full_out, f, indent=2)
    make_figures(pileup_res, transport_res, bench_res)
    full_out["runtime_seconds"] = round(time.time() - t0, 2)
    with open(out_path, "w") as f:
        json.dump(full_out, f, indent=2)
    print(f"\nDONE in {full_out['runtime_seconds']:.1f}s. Saved {out_path} and 6 PNG figures.")


if __name__ == "__main__":
    main()

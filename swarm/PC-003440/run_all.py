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
     (arXiv:2512.02979), and Alloy 718 / 945X vs Alloy 725 (PMC7524752, PMC11117190)
     under ONE unified Ni GB cohesive law (15.5 GPa, chi=0.50) and ONE unified HESIV law.
  4. Physical-parameter sensitivity sweeps (N_T_precip, chi_HEDE, h_SB, eta_sh, f_eq PDZ).
  5. Generates 4 publication-quality figures and writes full numeric tables to
     submission/PC-003440/results_tables.json.

Repro command:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
    python3 submission/PC-003440/run_all.py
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
from benchmarks import (
    run_alloy725_mc_ensemble,
    run_pure_ni_mc_ensemble,
    run_alloy718_vs_725_contrast,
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
        "coupled_f_eq_725_uniform": f_eq_725_uniform,
        "coupled_f_eq_725_pdz": f_eq_725_pdz,
        "coupled_f_eq_pure_ni": f_eq_Ni_pde,
        "_plot_cache": {
            "xc": xc, "yc": yc, "sh": sh, "res_2000s": hist_for_plot, "res_pdz": res_oriani_pdz,
        },
    }


def run_all_benchmarks_and_sensitivity(f_eq_725, f_eq_725_pdz, f_eq_Ni):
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

    print("[4/5] Running independent physical-parameter sensitivity sweeps...")
    base_725 = get_alloy725_params()
    sensitivity = []
    sweep_specs = [
        ("Baseline (PDE uniform f_eq, N_T=3000, chi=0.50, h=60nm)", base_725, None, f_eq_725),
        ("Coupled PDE PDZ-conduit f_eq", base_725, None, f_eq_725_pdz),
        ("N_T_precip = 2000 appm", replace(base_725, N_T_precip=2000e-6), None, f_eq_725),
        ("N_T_precip = 4000 appm", replace(base_725, N_T_precip=4000e-6), None, f_eq_725),
        ("chi_HEDE = 0.45", replace(base_725, chi_HEDE=0.45), None, f_eq_725),
        ("chi_HEDE = 0.55", replace(base_725, chi_HEDE=0.55), None, f_eq_725),
        ("h_SB = 40 nm", replace(base_725, h_SB=40e-9), None, f_eq_725),
        ("h_SB = 80 nm", replace(base_725, h_SB=80e-9), None, f_eq_725),
        ("Shielding OFF (eta_sh = 0.00)", base_725, 0.0, f_eq_725),
        ("Shielding MAX (eta_sh = 0.35)", base_725, 0.35, f_eq_725),
    ]
    for desc, m_var, sh_ov, feq_v in sweep_specs:
        r_lo = run_alloy725_mc_ensemble(1451.0, N_MC=15000, seed=42, mat=m_var, f_eq=feq_v, shielding_override=sh_ov, f_slip_obs=0.25)
        r_hi = run_alloy725_mc_ensemble(3972.0, N_MC=15000, seed=42, mat=m_var, f_eq=feq_v, shielding_override=sh_ov, f_slip_obs=0.276)
        sensitivity.append({
            "case": desc,
            "LowH_frac_IG_slip": r_lo["frac_IG_slip"],
            "LowH_frac_NoSlip": r_lo["frac_IG_noslip"],
            "LowH_dt_IGS_um": r_lo["mean_dt_IGS_um"],
            "HighH_frac_IG_slip": r_hi["frac_IG_slip"],
            "HighH_frac_NoSlip": r_hi["frac_IG_noslip"],
            "HighH_phi_gt60": r_hi["frac_angle_gt60"],
        })

    return {
        "mc_convergence_alloy725": mc_conv_725,
        "mc_convergence_pure_ni": mc_conv_ni,
        "benchmark1_alloy725": a725_results,
        "benchmark1b_micropillar_cutoff": pillar_sweep,
        "benchmark2_pure_ni": ni_results,
        "benchmark3_alloy718_vs_725": contrast_718_725,
        "sensitivity_alloy725": sensitivity,
    }


def make_figures(pileup_res, transport_res, bench_res):
    print("[5/5] Generating 4 publication-grade figures...")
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

    c7 = bench_res["benchmark3_alloy718_vs_725"]
    pts = [
        ("725 Low-H", c7[1], "o", "#1f77b4", (1.08, 0.96), "left"),
        ("725 Med-H", c7[2], "o", "#ff7f0e", (1.08, 0.97), "left"),
        ("725 High-H", c7[3], "o", "#d62728", (1.08, 1.02), "left"),
        ("718/945X\n(unified, Low-H)", c7[4], "^", "#2ca02c", (0.90, 0.90), "right"),
        ("718 + GB delta", c7[6], "D", "#9467bd", (0.98, 1.15), "center"),
    ]
    for lbl, d, mk, col, (fx_l, fy_l), ha_l in pts:
        px = np.clip(d["Pi_IG_TG"], 0.1, 5.5)
        py = np.clip(d["Pi_slip_HEDE"], 0.32, 2.6)
        axes[1].plot(px, py, mk, color=col, ms=9, mec="k", mew=0.8)
        axes[1].text(px * fx_l, py * fy_l, lbl, fontsize=8.3, fontweight="bold", ha=ha_l)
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
    axes[0].set_ylabel("Fraction of Initiated Cracks (%)")
    axes[0].set_title("(a) Alloy 725 Three-Mode Share vs H")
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


def main():
    t0 = time.time()
    pileup_res = run_pileup_convergence()
    transport_res = run_h_transport_convergence()
    bench_res = run_all_benchmarks_and_sensitivity(
        f_eq_725=transport_res["coupled_f_eq_725_uniform"],
        f_eq_725_pdz=transport_res["coupled_f_eq_725_pdz"],
        f_eq_Ni=transport_res["coupled_f_eq_pure_ni"],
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
    print(f"\nDONE in {full_out['runtime_seconds']:.1f}s. Saved {out_path} and 4 PNG figures.")


if __name__ == "__main__":
    main()

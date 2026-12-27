#!/usr/bin/env python3
"""
Run all analytical checks, published kglobal/PIC benchmarks, phase maps,
dual-definition comparisons, collisional thermalization separation, and
convergence tables for PC-007892 (single-threaded, <4 GB RAM).
"""
from __future__ import annotations

import json
import os
import time
import numpy as np

# Enforce 1-thread BLAS before importing numpy-heavy scipy routines
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(var, "1")

import fp_model as fp

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def run_analytical_checks() -> dict:
    """Test 1: Exact analytical limits & machine-precision conservation checks."""
    res = {}

    # 1a. Pure Fermi analytical comparison (nu_c=0, dT_dir=0, Phi_par=0, W_par=0)
    pure_fermi = []
    T_e0 = 0.0625
    W0 = 1.5 * T_e0
    for lam in [0.15, 0.25, 0.40, 0.55]:
        sol = fp.solve_1d_steady(N_E=1200, W_min=1e-5, W_max=400.0, T_e0=T_e0, Lambda=lam)
        W, dW, F = sol["W"], sol["dW"], sol["F"]
        F_ex = fp.exact_pure_fermi_F(W, T_e0, lam)
        L1_err = float(np.sum(np.abs(F - F_ex) * dW))
        p_ex = 1.0 + 1.0 / lam
        p_num = fp.measure_power_law_index(W, F, 10.0 * T_e0, 100.0 * T_e0)
        p_ana_meas = fp.measure_power_law_index(W, F_ex, 10.0 * T_e0, 100.0 * T_e0)
        W_ex = W0 / (1.0 - lam)
        pure_fermi.append({
            "Lambda": lam,
            "p_exact": p_ex,
            "p_exact_on_window": p_ana_meas,
            "p_num": p_num,
            "W_mean_exact": W_ex,
            "W_mean_num": sol["W_tot"],
            "W_rel_err": abs(sol["W_tot"] - W_ex) / W_ex,
            "L1_spec_err": L1_err,
            "particle_err": sol["particle_err"],
            "energy_err": sol["energy_err"],
            "top_bin_E_frac": sol["top_bin_energy_frac"],
        })
    res["pure_fermi"] = pure_fermi

    # 1b. Combined Fermi + distributed E_par, and pure E_par (Lambda -> 0, strong B_g limit)
    fermi_epar = []
    for lam, wpar in [(0.35, 0.05), (0.20, 0.10), (0.0, 0.10)]:
        sol = fp.solve_1d_steady(N_E=1200, W_min=1e-5, W_max=400.0, T_e0=T_e0, Lambda=lam, W_par=wpar)
        W, dW, F = sol["W"], sol["dW"], sol["F"]
        F_ex = fp.exact_fermi_epar_F(W, T_e0, lam, wpar, n_quad=128)
        L1_err = float(np.sum(np.abs(F - F_ex) * dW))
        W_ex = (W0 + wpar) / (1.0 - lam)
        fermi_epar.append({
            "Lambda": lam, "W_par": wpar,
            "W_mean_exact": W_ex, "W_mean_num": sol["W_tot"],
            "W_rel_err": abs(sol["W_tot"] - W_ex) / W_ex,
            "L1_spec_err": L1_err,
            "particle_err": sol["particle_err"],
            "energy_err": sol["energy_err"],
            "P_fermi": sol["P_fermi"], "P_epar": sol["P_epar"],
        })
    res["fermi_epar_and_strong_Bg"] = fermi_epar

    # 1c. Exact Coulomb Maxwellian equilibrium + closed-box thermalization conservation
    sol_eq = fp.solve_1d_steady(N_E=800, W_min=1e-5, W_max=20.0, T_e0=T_e0, Lambda=0.0, nu_c=10.0, T_bg=T_e0)
    Fm_eq = fp.maxwellian_F(sol_eq["W"], T_e0)
    Fm_eq /= np.sum(Fm_eq * sol_eq["dW"])
    res["coulomb_equilibrium"] = {
        "L1_err_vs_Maxwellian": float(np.sum(np.abs(sol_eq["F"] - Fm_eq) * sol_eq["dW"])),
        "W_rel_err": abs(sol_eq["W_tot"] - W0) / W0,
        "particle_err": sol_eq["particle_err"],
        "energy_err": sol_eq["energy_err"],
        "P_coll_to_bath": sol_eq["P_coll_to_bath"],
    }

    # Closed-box pure collisional relaxation of a power-law-tailed Fermi spectrum
    sol_src = fp.solve_1d_steady(N_E=800, W_min=1e-5, W_max=200.0, T_e0=T_e0, Lambda=0.45)
    td_rel = fp.solve_1d_timedep(
        N_E=800, W_min=1e-5, W_max=200.0, T_e0=T_e0, t_end=10.0, dt=0.02,
        nu_c_func=lambda t: 1.0, T_bg_func=lambda t: T_e0, closed_box=True, F_init=sol_src["F"],
    )
    Fm_rel = fp.maxwellian_F(td_rel["W"], T_e0)
    Fm_rel /= np.sum(Fm_rel * td_rel["dW"])
    res["coulomb_relaxation_conservation"] = {
        "W0_src": td_rel["W0"], "W_end": td_rel["W_end"],
        "cum_coll_to_bath": td_rel["cum_coll_to_bath"],
        "particle_err": td_rel["particle_err"],
        "energy_err": td_rel["energy_err"],
        "L1_dist_to_Tbg_at_t10": float(np.sum(np.abs(td_rel["F"] - Fm_rel) * td_rel["dW"])),
    }

    # 1d. High-beta_e thermal-bulk limit (fixed magnetic energy cap dW_cap = 0.05 per electron)
    high_beta = []
    dW_cap = 0.05
    for beta_e in [0.005, 0.02, 0.1, 0.5, 2.0, 10.0]:
        Te0 = 0.5 * beta_e
        W0_b = 1.5 * Te0
        # Energy-budget-limited steady state: firehose/free-energy cap Lambda_eff = Lambda0 * dW_cap / (dW_cap + W0_b)
        # Check exact time-dependent closed box with firehose_cap=0.10 (parallel energy cap 0.05) at t_end=6
        td_hb = fp.solve_1d_timedep(
            N_E=600, W_min=1e-5 * max(Te0 / 0.0625, 0.1), W_max=max(40.0, 40.0 * Te0),
            T_e0=Te0, t_end=6.0, dt=0.02,
            Lambda_func=lambda t: 0.445, bg_func=lambda t: 0.1,
            firehose_cap=0.10, closed_box=True,
        )
        diag_d = fp.fit_dual_maxwellian_kappa(td_hb["W"], td_hb["dW"], td_hb["F"], E0=W0_b)
        diag_m = fp.core_maxwellian_excess(td_hb["W"], td_hb["dW"], td_hb["F"], E0=W0_b)
        high_beta.append({
            "beta_e": beta_e, "W0": W0_b, "W_end": td_hb["W_end"],
            "dW_over_W0": (td_hb["W_end"] - W0_b) / W0_b,
            "f_nt_E_A21": diag_d["f_nt_E_A21"],
            "f_nt_E_Mtail": diag_m["f_nt_E_Mtail"],
            "f_nt_gain_net": diag_d["f_nt_gain_net_A21"],
            "energy_err": td_hb["energy_err"],
        })
    res["high_beta_limit"] = high_beta

    # 1e. 2D anisotropic-to-isotropic Fermi bridge
    bridge_2d = []
    lam_b = 0.20  # p_iso = 6.0, p_aniso = 2.67 (mean energy finite in iso, infinite if 3*lam>=1; use 0.20!)
    # exact zero-scattering integral on subset of grid
    sol_iso_1d = fp.solve_1d_steady(N_E=320, W_min=1e-4, W_max=200.0, T_e0=T_e0, Lambda=lam_b)
    W_1d = sol_iso_1d["W"]
    F_aniso_ex = fp.exact_aniso_fermi_F(W_1d, T_e0, lam_b, n_mu=96)
    F_iso_ex = fp.exact_pure_fermi_F(W_1d, T_e0, lam_b)
    p_aniso_ex = 1.0 + 1.0 / (3.0 * lam_b)
    p_iso_ex = 1.0 + 1.0 / lam_b
    for nu_sc in [0.0, 0.2, 1.0, 5.0, 20.0, 100.0]:
        s2 = fp.solve_2d_steady(N_E=240, N_mu=48, W_min=1e-4, W_max=200.0, T_e0=T_e0, Lambda=lam_b, nu_sc=nu_sc)
        p_fit = fp.measure_power_law_index(s2["W"], s2["F"], 8.0 * T_e0, 80.0 * T_e0)
        dd = fp.fit_dual_maxwellian_kappa(s2["W"], s2["dW"], s2["F"], E0=W0)
        dm = fp.core_maxwellian_excess(s2["W"], s2["dW"], s2["F"], E0=W0)
        # compare to exact limiting spectra on s2 grid
        err_aniso = float(np.sum(np.abs(s2["F"] - fp.exact_aniso_fermi_F(s2["W"], T_e0, lam_b, n_mu=64)) * s2["dW"])) if nu_sc == 0.0 else None
        err_iso = float(np.sum(np.abs(s2["F"] - fp.exact_pure_fermi_F(s2["W"], T_e0, lam_b)) * s2["dW"])) if nu_sc == 100.0 else None
        bridge_2d.append({
            "nu_sc": nu_sc, "p_num": p_fit,
            "p_aniso_exact": p_aniso_ex, "p_iso_exact": p_iso_ex,
            "W_tot": s2["W_tot"],
            "W_mean_aniso_exact": W0 * (2.0 / 3.0 + (1.0 / 3.0) / (1.0 - 3.0 * lam_b)),
            "W_mean_iso_exact": W0 / (1.0 - lam_b),
            "Tpar_over_Tperp": s2["Tpar_over_Tperp"],
            "f_nt_E_A21": dd["f_nt_E_A21"], "f_nt_E_Mtail": dm["f_nt_E_Mtail"],
            "f_nt_gain_net": dd["f_nt_gain_net_A21"],
            "L1_vs_aniso_exact": err_aniso, "L1_vs_iso_exact": err_iso,
            "particle_err": s2["particle_err"], "energy_err": s2["energy_err"],
        })
    res["bridge_2d_aniso_to_iso"] = bridge_2d

    # 1f. Exact scale-invariance of f_nt,E vs beta_e-dependence of f_nt,gain (fixed W/T_inj grid)
    gain_scaling = []
    lam_gs = 1.0 / 2.2
    dT_dir_gs = 0.03333
    dW_dir_gs = 1.5 * dT_dir_gs
    # Reference scale-invariant f_E, f_n at beta_e = 0.125 on dimensionless grid x = W/T_inj in [1e-4, 4e3]
    T_ref = 0.0625 + dT_dir_gs
    s_ref = fp.solve_1d_steady(N_E=1200, W_min=1e-4 * T_ref, W_max=4e3 * T_ref,
                               T_e0=0.0625, dT_dir=dT_dir_gs, Lambda=lam_gs)
    dp_ref = fp.fit_dual_maxwellian_kappa_pinned(s_ref["W"], s_ref["dW"], s_ref["F"], T_M_pin=T_ref, E0=1.5 * 0.0625)
    dd_ref = fp.fit_dual_maxwellian_kappa(s_ref["W"], s_ref["dW"], s_ref["F"], E0=1.5 * 0.0625)
    for beta_e in [0.005, 0.02, 0.05, 0.125, 0.30]:
        Te0 = 0.5 * beta_e
        W0_g = 1.5 * Te0
        T_inj_g = Te0 + dT_dir_gs
        s_g = fp.solve_1d_steady(N_E=1200, W_min=1e-4 * T_inj_g, W_max=4e3 * T_inj_g,
                                 T_e0=Te0, dT_dir=dT_dir_gs, Lambda=lam_gs)
        dp_g = fp.fit_dual_maxwellian_kappa_pinned(s_g["W"], s_g["dW"], s_g["F"], T_M_pin=T_inj_g, E0=W0_g)
        dd_g = fp.fit_dual_maxwellian_kappa(s_g["W"], s_g["dW"], s_g["F"], E0=W0_g)
        # Note: exact formula applies to exact energy-consistent ratio (using numerical Lambda_eff_num = 1 - W_inj/W_tot)
        lam_num = 1.0 - s_g["W_inj_mean"] / s_g["W_tot"]
        g_pin_exact = fp.exact_gain_partition(dp_ref["f_nt_E_pinned"], dp_ref["f_nt_n_pinned"], lam_gs, W0_g, dW_dir_gs)
        g_free_exact = fp.exact_gain_partition(dd_ref["f_nt_E_A21"], dd_ref["f_nt_n_A21"], lam_gs, W0_g, dW_dir_gs)
        gain_scaling.append({
            "beta_e": beta_e, "rho_W0_over_dWdir": W0_g / dW_dir_gs,
            "f_nt_E_pinned_pct": 100.0 * dp_g["f_nt_E_pinned"],
            "f_nt_n_pinned_pct": 100.0 * dp_g["f_nt_n_pinned"],
            "f_nt_gain_pinned_pct": 100.0 * dp_g["f_nt_gain_pinned"],
            "f_nt_gain_pinned_fit_pct": 100.0 * dp_g["f_nt_gain_pinned_fit"],
            "f_nt_gain_pinned_analytic_pct": 100.0 * g_pin_exact,
            "f_nt_E_free_pct": 100.0 * dd_g["f_nt_E_A21"],
            "f_nt_gain_free_pct": 100.0 * dd_g["f_nt_gain_net_A21"],
            "f_nt_gain_free_fit_pct": 100.0 * dd_g["f_nt_gain_net_A21_fit"],
            "f_nt_gain_free_analytic_pct": 100.0 * g_free_exact,
            "Lambda_num_effective": lam_num,
        })
    res["gain_partition_scaling"] = gain_scaling
    return res


def run_benchmarks() -> dict:
    """Test 2: Quantitative benchmarks against digitized Arnold+21, Da+26, and PIC/obs points."""
    with open(os.path.join(OUT_DIR, "digitized_benchmarks.json")) as f:
        bm = json.load(f)

    # 2a. Arnold+21 (2011.01147) guide-field scan at beta = 0.25 (beta_e = 0.125, T_e0 = 0.0625)
    # Two modes:
    #  (i) Pure analytical-theory Lambda(bg) = 1 / [2.2 * (1 + 2 bg^2)] with flat slow-shock W_th = 0.145
    #      (dW_dir = 0.05125, dT_dir = 0.03417, taken from Fig 4d median red curve), W_par = 0, nu_c = 0.
    #  (ii) Exact-delta' diagnostic: Lambda = 1 / (delta'_A21 - 1) and W_inj = W_th_A21,
    #       testing spectral shape & partition identity independent of the g(bg) law.
    #  (iii) 2D partial-anisotropy check (nu_sc * tau_esc = 5.0, same r_i/RL = 2.2) testing why bg=0.1 is harder!
    T_e0 = 0.0625
    W0 = 1.5 * T_e0  # 0.09375
    dT_dir_flat = (0.145 - W0) / 1.5  # 0.03417 (from Fig 4d flat thermal <W> ~ 0.145)
    a21_comp = []
    for row in bm["arnold2021_fig3_4"]:
        bg = row["Bg_B0"]
        # (i) Zero-tuned-slope 1D prediction (r_i/(RL)=2.2 directly from Arnold+21 Fig 3a)
        lam_th = fp.g_fermi(bg) / 2.2
        sol_th = fp.solve_1d_steady(N_E=1200, W_min=1e-5, W_max=400.0, T_e0=T_e0,
                                    dT_dir=dT_dir_flat, Lambda=lam_th)
        dd_th = fp.fit_dual_maxwellian_kappa(sol_th["W"], sol_th["dW"], sol_th["F"], E0=W0)
        dp_th = fp.fit_dual_maxwellian_kappa_pinned(sol_th["W"], sol_th["dW"], sol_th["F"], T_M_pin=T_e0 + dT_dir_flat, E0=W0)
        dm_th = fp.core_maxwellian_excess(sol_th["W"], sol_th["dW"], sol_th["F"], E0=W0, T_inj=T_e0 + dT_dir_flat)

        # (ii) Exact-delta' & W_th diagnostic
        lam_dp = 1.0 / (row["delta_p"] - 1.0)
        dT_row = (row["W_th"] - W0) / 1.5
        sol_dp = fp.solve_1d_steady(N_E=1200, W_min=1e-5, W_max=400.0, T_e0=T_e0,
                                    dT_dir=dT_row, Lambda=lam_dp)
        dd_dp = fp.fit_dual_maxwellian_kappa(sol_dp["W"], sol_dp["dW"], sol_dp["F"], E0=W0)
        dp_dp = fp.fit_dual_maxwellian_kappa_pinned(sol_dp["W"], sol_dp["dW"], sol_dp["F"], T_M_pin=T_e0 + dT_row, E0=W0)
        dm_dp = fp.core_maxwellian_excess(sol_dp["W"], sol_dp["dW"], sol_dp["F"], E0=W0, T_inj=T_e0 + dT_row)

        # (iii) Single-kappa observational upper-bound estimate 3/(2 kappa) with kappa = delta' - 0.5
        kap_obs = row["delta_p"] - 0.5
        f_1k_renorm = fp.single_kappa_nt_frac_renorm(kap_obs)
        f_1k_h23 = fp.single_kappa_nt_frac_h23(kap_obs)

        # (iv) 1D time-dependent check for weak Bg=0.1? No, steady-state already clean; add 2D nu_sc=5 check
        # Note: in steady 2D with lam_th = 0.445 at bg=0.1, if nu_sc=0 then 3*lam>1 diverges!
        # So run 2D at nu_sc=8.0 (moderate pitch-angle isotropization) for all bg
        s2 = fp.solve_2d_steady(N_E=200, N_mu=32, W_min=1e-4, W_max=400.0, T_e0=T_e0,
                                dT_dir=dT_dir_flat, Lambda=lam_th, nu_sc=8.0)
        p_2d = fp.measure_power_law_index(s2["W"], s2["F"], 1.5, 20.0)
        dd_2d = fp.fit_dual_maxwellian_kappa(s2["W"], s2["dW"], s2["F"], E0=W0)
        dp_2d = fp.fit_dual_maxwellian_kappa_pinned(s2["W"], s2["dW"], s2["F"], T_M_pin=T_e0 + dT_dir_flat, E0=W0)
        F_fh_2d = s2["Ppar_minus_Pperp_over_Bx2_4pi"] / (1.0 + bg * bg)

        # Derived Arnold+21 net energy-gain partition (subtracting initial W0 per particle from each component)
        n_nt_a = row["n_nt_pct"] / 100.0
        E_nt_a = (row["E_nt_pct"] / 100.0) * row["W_tot"]
        dE_tot_a = row["W_tot"] - W0
        f_nt_gain_a21_derived = (E_nt_a - n_nt_a * W0) / dE_tot_a if dE_tot_a > 1e-4 else 0.0

        a21_comp.append({
            "Bg_B0": bg,
            "A21_delta_p": row["delta_p"],
            "A21_E_nt_pct": row["E_nt_pct"],
            "A21_n_nt_pct": row["n_nt_pct"],
            "A21_W_tot": row["W_tot"],
            "A21_W_th": row["W_th"],
            "A21_f_nt_gain_derived_pct": 100.0 * f_nt_gain_a21_derived,
            "model_th_Lambda": lam_th,
            "model_th_delta_p": 1.0 + 1.0 / lam_th,
            "model_th_W_tot": sol_th["W_tot"],
            "model_th_f_nt_E_A21_pct": 100.0 * dd_th["f_nt_E_A21"],
            "model_th_f_nt_E_pinned_pct": 100.0 * dp_th["f_nt_E_pinned"],
            "model_th_f_nt_n_pinned_pct": 100.0 * dp_th["f_nt_n_pinned"],
            "model_th_f_nt_gain_pinned_pct": 100.0 * dp_th["f_nt_gain_pinned"],
            "model_th_f_nt_gain_pinned_fit_pct": 100.0 * dp_th["f_nt_gain_pinned_fit"],
            "model_th_f_nt_gain_H14_pinned_pct": 100.0 * dp_th["f_nt_gain_H14_pinned"],
            "model_th_E_fit_over_W_pinned": dp_th["E_fit_over_W_tot"],
            "model_th_f_nt_E_over_Tinj_pct": 100.0 * dm_th["f_nt_E_over_Tinj"],
            "model_th_f_nt_n_over_Tinj_pct": 100.0 * dm_th["f_nt_n_over_Tinj"],
            "model_th_f_nt_n_A21_pct": 100.0 * dd_th["f_nt_n_A21"],
            "model_th_f_nt_E_Mtail_pct": 100.0 * dm_th["f_nt_E_Mtail"],
            "model_th_f_nt_gain_net_pct": 100.0 * dd_th["f_nt_gain_net_A21"],
            "model_th_f_nt_gain_H14_pct": 100.0 * dd_th["f_nt_gain_H14_A21"],
            "model_th_T_M_free": dd_th["T_M"],
            "model_th_T_inj": T_e0 + dT_dir_flat,
            "model_th_kappa": dd_th["kappa"],
            "model_th_rms_log_err": dd_th["rms_log_err_dual"],
            "model_dp_Lambda": lam_dp,
            "model_dp_W_tot": sol_dp["W_tot"],
            "model_dp_f_nt_E_A21_pct": 100.0 * dd_dp["f_nt_E_A21"],
            "model_dp_f_nt_E_pinned_pct": 100.0 * dp_dp["f_nt_E_pinned"],
            "model_dp_f_nt_gain_pinned_pct": 100.0 * dp_dp["f_nt_gain_pinned"],
            "model_dp_f_nt_gain_pinned_fit_pct": 100.0 * dp_dp["f_nt_gain_pinned_fit"],
            "model_dp_E_fit_over_W_pinned": dp_dp["E_fit_over_W_tot"],
            "model_dp_f_nt_E_over_Tinj_pct": 100.0 * dm_dp["f_nt_E_over_Tinj"],
            "model_dp_f_nt_n_A21_pct": 100.0 * dd_dp["f_nt_n_A21"],
            "model_dp_f_nt_E_Mtail_pct": 100.0 * dm_dp["f_nt_E_Mtail"],
            "model_dp_f_nt_gain_net_pct": 100.0 * dd_dp["f_nt_gain_net_A21"],
            "single_kappa_renorm_pct": 100.0 * f_1k_renorm,
            "single_kappa_h23_pct": 100.0 * f_1k_h23,
            "model_2d_nusc8_p": p_2d,
            "model_2d_nusc8_W_tot": s2["W_tot"],
            "model_2d_nusc8_f_nt_E_pct": 100.0 * dd_2d["f_nt_E_A21"],
            "model_2d_nusc8_f_nt_gain_net_pct": 100.0 * dd_2d["f_nt_gain_net_A21"],
            "model_2d_nusc8_f_nt_E_pinned_pct": 100.0 * dp_2d["f_nt_E_pinned"],
            "model_2d_nusc8_f_nt_gain_pinned_pct": 100.0 * dp_2d["f_nt_gain_pinned"],
            "model_2d_nusc8_f_nt_gain_pinned_fit_pct": 100.0 * dp_2d["f_nt_gain_pinned_fit"],
            "model_2d_nusc8_Tpar_Tperp": s2["Tpar_over_Tperp"],
            "model_2d_nusc8_F_firehose_e": F_fh_2d,
        })

    # Compute RMSE of zero-knob model_th vs Arnold+21 (both total-energy and gain-partition!)
    d_p_rmse = float(np.sqrt(np.mean([(r["model_th_delta_p"] - r["A21_delta_p"])**2 for r in a21_comp])))
    w_tot_th_rmse = float(np.sqrt(np.mean([(r["model_th_W_tot"] - r["A21_W_tot"])**2 for r in a21_comp])))
    w_tot_dp_rmse = float(np.sqrt(np.mean([(r["model_dp_W_tot"] - r["A21_W_tot"])**2 for r in a21_comp])))
    w_tot_2d_rmse = float(np.sqrt(np.mean([(r["model_2d_nusc8_W_tot"] - r["A21_W_tot"])**2 for r in a21_comp])))
    f_nt_th_rmse = float(np.sqrt(np.mean([(r["model_th_f_nt_E_A21_pct"] - r["A21_E_nt_pct"])**2 for r in a21_comp])))
    f_nt_pin_rmse = float(np.sqrt(np.mean([(r["model_th_f_nt_E_pinned_pct"] - r["A21_E_nt_pct"])**2 for r in a21_comp])))
    f_nt_exc_rmse = float(np.sqrt(np.mean([(r["model_th_f_nt_E_over_Tinj_pct"] - r["A21_E_nt_pct"])**2 for r in a21_comp])))
    f_nt_dp_rmse = float(np.sqrt(np.mean([(r["model_dp_f_nt_E_A21_pct"] - r["A21_E_nt_pct"])**2 for r in a21_comp])))
    f_nt_dp_pin_rmse = float(np.sqrt(np.mean([(r["model_dp_f_nt_E_pinned_pct"] - r["A21_E_nt_pct"])**2 for r in a21_comp])))
    f_nt_2d_pin_rmse = float(np.sqrt(np.mean([(r["model_2d_nusc8_f_nt_E_pinned_pct"] - r["A21_E_nt_pct"])**2 for r in a21_comp])))
    f_gain_free_rmse = float(np.sqrt(np.mean([(r["model_th_f_nt_gain_net_pct"] - r["A21_f_nt_gain_derived_pct"])**2 for r in a21_comp])))
    f_gain_pin_rmse = float(np.sqrt(np.mean([(r["model_th_f_nt_gain_pinned_pct"] - r["A21_f_nt_gain_derived_pct"])**2 for r in a21_comp])))
    f_gain_pin_fit_rmse = float(np.sqrt(np.mean([(r["model_th_f_nt_gain_pinned_fit_pct"] - r["A21_f_nt_gain_derived_pct"])**2 for r in a21_comp])))
    f_gain_dp_pin_rmse = float(np.sqrt(np.mean([(r["model_dp_f_nt_gain_pinned_pct"] - r["A21_f_nt_gain_derived_pct"])**2 for r in a21_comp])))
    f_gain_dp_pin_fit_rmse = float(np.sqrt(np.mean([(r["model_dp_f_nt_gain_pinned_fit_pct"] - r["A21_f_nt_gain_derived_pct"])**2 for r in a21_comp])))
    f_gain_2d_pin_rmse = float(np.sqrt(np.mean([(r["model_2d_nusc8_f_nt_gain_pinned_pct"] - r["A21_f_nt_gain_derived_pct"])**2 for r in a21_comp])))

    # 2b. Da+26 (2609.12215) time-varying guide-field hot-onset run
    # T_e0 = 0.03125, t = 0..17 tau_A, reconnection starts at t = 4.5.
    # High-Bg phase (4.5..14.5): B_g/B_x ~ 0.70 (B_z=0.72, B_x=1.03 in Fig 1a)
    # Low-Bg phase (14.5..17.0): B_g/B_x ~ 0.16 (B_z=0.20, B_x=1.25 in Fig 1a)
    # Demonstrate TWO physical regimes cleanly:
    #  (i) Homogeneous closed box (exact theorem: uniform multiplicative alpha(t)*W maps Maxwellian -> Maxwellian, f_nt == 0!)
    #  (ii) Two-zone (active merging-sheet + inactive flux-rope storage) open-escape model, reproducing BOTH
    #       moderate T_e rise (~1.8x) AND rapid hot-onset-to-impulsive jump in tail fraction AND power-law formation!
    def da_bg(t):
        if t < 4.5:
            return 0.70
        return 0.70 - 0.5 * (0.70 - 0.16) * (1.0 + np.tanh((t - 14.5) / 0.5))

    def da_lam(t, alpha0=0.095):
        if t < 4.5:
            return 0.0
        return alpha0 * fp.g_fermi(da_bg(t))

    save_ts = [0.0, 4.5, 9.5, 13.5, 14.5, 15.5, 17.0]
    da_runs = {}

    # (i) Homogeneous closed box (exact theorem check: pure Fermi keeps distribution Maxwellian)
    td_hom = fp.solve_1d_timedep(
        N_E=800, W_min=1e-5, W_max=100.0, T_e0=0.03125, t_end=17.0, dt=0.02,
        Lambda_func=da_lam, closed_box=True, save_times=save_ts,
    )
    W_th_late_hom = td_hom["W_end"]
    rows_hom = []
    for ts in save_ts:
        Fs = td_hom["snapshots"][round(ts, 6)]
        Wm = float(np.sum(td_hom["W"] * Fs * td_hom["dW"]))
        Te = (2.0 / 3.0) * Wm
        tf = fp.threshold_fractions(td_hom["W"], td_hom["dW"], Fs, W_th_late_hom, mult=3.0)
        dd = fp.fit_dual_maxwellian_kappa(td_hom["W"], td_hom["dW"], Fs, E0=1.5 * 0.03125) if ts >= 9.5 else None
        dp = fp.fit_dual_maxwellian_kappa_pinned(td_hom["W"], td_hom["dW"], Fs, T_M_pin=Te, E0=1.5 * 0.03125) if ts >= 9.5 else None
        rows_hom.append({
            "t": ts, "Bg_Bx": da_bg(ts), "Te": Te, "Te_over_Te0": Te / 0.03125,
            "f_n_gt3Wlate": tf["f_n_gt_cut"],
            "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"] if dd else 0.0,
            "f_nt_E_pinned_pct": 100.0 * dp["f_nt_E_pinned"] if dp else 0.0,
            "f_nt_gain_pinned_pct": 100.0 * dp["f_nt_gain_pinned"] if dp else 0.0,
        })
    da_runs["homogeneous_closed_box"] = {
        "snapshots": rows_hom, "energy_err": td_hom["energy_err"],
        "particle_err": td_hom["particle_err"],
        "note": "Exact theorem: uniform multiplicative alpha(t)*W maps Maxwellian -> hotter Maxwellian (zero power-law tail).",
    }

    # (ii) Two-zone (active sheet + inactive island) Da+26 simulation with optional negative ambipolar E_par cooling
    # Active-zone electrons experience Fermi alpha_act(t) = 0.25 * g(bg(t)) (t >= 4.5) and escape at rate
    # r_esc = 0.35 tau_A^{-1} into the inactive flux-rope zone, continuously replenished by upstream T_e0=0.03125
    # (mimicking the growing separatrix volume / emission measure in Da+26 Fig 4c!).
    # Combine N_act(t) + N_inact(t) normalized to total heated separatrix plasma (starting at t=4.5).
    for label, trap_frac in [("two_zone_pure_fermi", 0.0), ("two_zone_ambipolar_trap", 0.25)]:
        N_E_d = 800
        W, edges, dW = fp.build_log_grid(N_E_d, 1e-5, 100.0)
        Finj = fp.maxwellian_F(W, 0.03125)
        Finj /= np.sum(Finj * dW)
        # Active zone fraction f_act = 0.35, inactive island accumulates escaped electrons
        dt_d = 0.02
        n_st = int(round(17.0 / dt_d))
        F_act = Finj.copy()
        F_inact = np.zeros(N_E_d)
        N_inact_mass = 0.0
        r_esc = 0.35
        I_mat = fp.sparse.eye(N_E_d, format="csc")
        snaps_2z = {0.0: (F_act.copy(), F_inact.copy(), 0.0)}
        save_idx = {int(round(ts / dt_d)): ts for ts in save_ts}
        for k in range(1, n_st + 1):
            t_m = (k - 0.5) * dt_d
            if t_m < 4.5:
                if k in save_idx:
                    snaps_2z[save_idx[k]] = (F_act.copy(), F_inact.copy(), 0.0)
                continue
            bg = da_bg(t_m)
            # In high-Bg (0.70): g=0.505 -> alpha_act = 0.26 * 0.505 = 0.131 (Lambda_act = 0.375)
            # In low-Bg (0.16):  g=0.951 -> alpha_act = 0.26 * 0.951 = 0.247 (Lambda_act = 0.707!)
            alpha_act = 0.26 * fp.g_fermi(bg)
            # Ambipolar trapping (Da+26 Fig 3a): negative parallel potential acting mainly on hot electrons
            # in the low-Bg phase; use smooth energy-proportional loss factor (zero pile-up at W_min!)
            low_w = 0.5 * (1.0 + np.tanh((t_m - 14.2) / 0.6))
            alpha_eff = alpha_act * (1.0 - trap_frac * (0.15 + 0.85 * low_w))
            M_act, _, _ = fp._build_1d_flux_matrix(W, edges, dW, alpha_eff, 0.0, 0.0, 0.03125, np.full(N_E_d, 1.0 / r_esc))
            F_act_new = fp.spsolve(I_mat + dt_d * M_act, F_act + dt_d * r_esc * Finj)
            # Escaped electrons accumulate in inactive flux rope
            F_inact = F_inact + dt_d * r_esc * F_act_new
            N_inact_mass += dt_d * r_esc
            F_act = F_act_new
            if k in save_idx:
                snaps_2z[save_idx[k]] = (F_act.copy(), F_inact.copy(), N_inact_mass)

        # Normalize total heated separatrix distribution F_sep(t) = (F_act + F_inact) / (1 + N_inact_mass)
        Fa_e, Fi_e, mi_e = snaps_2z[17.0]
        F_end = (Fa_e + Fi_e) / (1.0 + mi_e)
        W_th_late_2z = float(np.sum(W * F_end * dW))
        rows_2z = []
        for ts in save_ts:
            Fa, Fi, mi = snaps_2z[ts]
            Fs = (Fa + Fi) / (1.0 + mi)
            Wm = float(np.sum(W * Fs * dW))
            Te = (2.0 / 3.0) * Wm
            tf = fp.threshold_fractions(W, dW, Fs, W_th_late_2z, mult=3.0)
            dd = fp.fit_dual_maxwellian_kappa(W, dW, Fs, E0=1.5 * 0.03125) if ts >= 9.5 else None
            dp = fp.fit_dual_maxwellian_kappa_pinned(W, dW, Fs, T_M_pin=0.03125, E0=1.5 * 0.03125) if ts >= 9.5 else None
            dm = fp.core_maxwellian_excess(W, dW, Fs, E0=1.5 * 0.03125, T_inj=0.03125) if ts >= 9.5 else None
            rows_2z.append({
                "t": ts, "Bg_Bx": da_bg(ts), "Te": Te, "Te_over_Te0": Te / 0.03125,
                "f_n_gt3Wlate": tf["f_n_gt_cut"],
                "f_E_gt3Wlate": tf["f_E_gt_cut"],
                "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"] if dd else 0.0,
                "f_nt_E_pinned_pct": 100.0 * dp["f_nt_E_pinned"] if dp else 0.0,
                "f_nt_gain_pinned_pct": 100.0 * dp["f_nt_gain_pinned"] if dp else 0.0,
                "f_nt_gain_pinned_fit_pct": 100.0 * dp["f_nt_gain_pinned_fit"] if dp else 0.0,
                "f_nt_E_over_T0_pct": 100.0 * dm["f_nt_E_over_Tinj"] if dm else 0.0,
                "f_nt_E_Mtail_pct": 100.0 * dm["f_nt_E_Mtail"] if dm else 0.0,
                "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"] if dd else 0.0,
                "kappa": dd["kappa"] if dd else None,
            })
        da_runs[label] = {
            "snapshots": rows_2z,
            "W_late_sep": W_th_late_2z,
            "alpha0_act": 0.26, "r_esc": r_esc, "trap_frac": trap_frac,
            "Lambda_act_high_Bg": 0.26 * fp.g_fermi(0.70) / r_esc,
            "Lambda_act_low_Bg": 0.26 * fp.g_fermi(0.16) / r_esc,
            "Lambda_act_low_Bg_eff": 0.26 * (1.0 - trap_frac) * fp.g_fermi(0.16) / r_esc,
            "N_sep_end": float(np.sum(F_end * dW)),
        }

    # Check exact initial Maxwellian fraction > 3 * 1.5 * 0.0568 for Da+26 Fig 4b verification!
    from scipy.special import gammaincc
    x_da = 3.0 * 1.5 * 0.0568 / 0.03125
    maxw_tail_init_3W = float(gammaincc(1.5, x_da))
    x_da_T = 3.0 * 0.0568 / 0.03125
    maxw_tail_init_3T = float(gammaincc(1.5, x_da_T))

    # 2c. Cross-checks against Li+15, Li+19, Zhang+21, Allred+26, Luo+26, Hoshino+23
    cross_checks = {
        "Li2015_1505_02166": {
            "beta_e_low": 0.007, "n_nt_pct_paper": 66.0, "E_nt_pct_paper": 90.0,
            "beta_e_high": 0.2, "n_nt_pct_paper_high": 17.0,
            "note": "2D e-p PIC, weak/zero Bg; high-beta lacks power law.",
        },
        "Li2019_1909_01911": {
            "measured_inv_tau_esc_over_alpha": 3.0,
            "model_Lambda": 1.0 / 3.0,
            "model_p_exact": 1.0 + 3.0,
            "paper_p": 4.0,
        },
        "Zhang2021_2105_04521": {
            "beta": 0.02, "bg": 0.2,
            "reconnected_n_nt_pct": 20.0, "reconnected_E_nt_pct": 50.0,
            "eps_le_miVA2": 0.2,
            "note": "3D kink-instability PIC; E_nt/n_nt ~ 2.5 matches A21 bg=0.25 ratio 54.4/19.1 = 2.84.",
        },
        "Allred2026_2610_02149": {
            "beta": 0.1, "bg": 0.3, "paper_kappa": 2.9,
            "implied_p_kappa_plus_half": 3.4,
            "model_p_Lambda0_0p4545": 1.0 + 2.2 * (1.0 + 2.0 * 0.3**2),
        },
        "Luo2026_2511_14077_warm_target": {
            "kappa_HXR": 5.14, "kappa_DEM": 5.04,
            "single_kappa_renorm_pct_HXR": 100.0 * fp.single_kappa_nt_frac_renorm(5.14),
            "single_kappa_h23_pct_HXR": 100.0 * fp.single_kappa_nt_frac_h23(5.14),
            "single_kappa_oka13_pct_HXR": 100.0 * fp.single_kappa_nt_frac_oka13(5.14),
            "note": "At equivalent p=5.64 (bg~0.65), dual M+k source in A21 has only 9.8% NT energy vs 29.2% single-kappa!",
        },
        "Hoshino2023_2302_13517_pair_note": {
            "T0_over_mc2": 0.01, "Bg_B0": 0.0, "paper_eps_ene_pct": 30.0,
            "note": "Pair plasma (m_i=m_e), not e-p; used only for Eq. 12 vs Eq. 14 definition comparison.",
        },
    }

    return {
        "arnold2021_comparison": a21_comp,
        "arnold2021_rmse": {
            "delta_p_RMSE": d_p_rmse,
            "W_tot_th_RMSE": w_tot_th_rmse,
            "W_tot_dp_RMSE": w_tot_dp_rmse,
            "W_tot_2d_nusc8_RMSE": w_tot_2d_rmse,
            "f_nt_E_th_RMSE_pp": f_nt_th_rmse,
            "f_nt_E_pin_RMSE_pp": f_nt_pin_rmse,
            "f_nt_E_exc_RMSE_pp": f_nt_exc_rmse,
            "f_nt_E_dp_RMSE_pp": f_nt_dp_rmse,
            "f_nt_E_dp_pin_RMSE_pp": f_nt_dp_pin_rmse,
            "f_nt_E_2d_nusc8_pin_RMSE_pp": f_nt_2d_pin_rmse,
            "f_nt_gain_free_RMSE_pp": f_gain_free_rmse,
            "f_nt_gain_pin_RMSE_pp": f_gain_pin_rmse,
            "f_nt_gain_pin_fit_RMSE_pp": f_gain_pin_fit_rmse,
            "f_nt_gain_dp_pin_RMSE_pp": f_gain_dp_pin_rmse,
            "f_nt_gain_dp_pin_fit_RMSE_pp": f_gain_dp_pin_fit_rmse,
            "f_nt_gain_2d_nusc8_pin_RMSE_pp": f_gain_2d_pin_rmse,
        },
        "da2026_comparison": {
            "digitized_fig4": bm["da2026_fig4"],
            "maxwellian_init_frac_gt_3Wlate": maxw_tail_init_3W,
            "maxwellian_init_frac_gt_3Tlate": maxw_tail_init_3T,
            "runs": da_runs,
        },
        "cross_checks": cross_checks,
    }


def run_phase_maps() -> dict:
    """Test 3: Source partition phase diagrams, dual-def sensitivity, Coulomb thermalization, 2D."""
    maps = {}

    # 3a. 2D (beta_e, Bg/B0) map with fixed direct bulk heating dW_dir=0.05 (dT_dir=0.0333),
    #     tau_r/tau_esc = 2.2, nu_c = 0 (collisionless source), for Phi_par = 0 and 0.05.
    betas = [0.005, 0.02, 0.05, 0.125, 0.30, 1.0, 3.0]
    bgs = [0.0, 0.15, 0.30, 0.50, 0.75, 1.0, 1.5]
    grid_uncapped = []
    grid_firehose = []
    for beta_e in betas:
        Te0 = 0.5 * beta_e
        W0 = 1.5 * Te0
        dT_dir = 0.03333  # dW_dir = 0.05 m_i C_A0^2 (Arnold+21 Fig 4d)
        W_max_g = max(400.0, 800.0 * Te0)
        for bg in bgs:
            lam = fp.g_fermi(bg) / 2.2
            sol = fp.solve_1d_steady(N_E=800, W_min=1e-5 * min(1.0, Te0 / 0.0625), W_max=W_max_g,
                                     T_e0=Te0, dT_dir=dT_dir, Lambda=lam)
            dd = fp.fit_dual_maxwellian_kappa(sol["W"], sol["dW"], sol["F"], E0=W0)
            dp = fp.fit_dual_maxwellian_kappa_pinned(sol["W"], sol["dW"], sol["F"], T_M_pin=Te0 + dT_dir, E0=W0)
            dm = fp.core_maxwellian_excess(sol["W"], sol["dW"], sol["F"], E0=W0, T_inj=Te0 + dT_dir)
            # Energy-channel share of gain (Lagrangian decomposition!)
            dW_tot = sol["W_tot"] - W0
            fermi_share = sol["P_fermi"] / max(dW_tot, 1e-30)
            dir_share = sol["dW_dir"] / max(dW_tot, 1e-30)
            grid_uncapped.append({
                "beta_e": beta_e, "Bg_B0": bg, "Lambda": lam,
                "W_tot": sol["W_tot"], "dW_tot": dW_tot,
                "dW_Fermi": sol["P_fermi"],
                "dW_over_Bx2_budget": dW_tot / 0.50,
                "exceeds_firehose_cap": bool(sol["P_fermi"] > 0.25 * (1.0 + bg * bg)),
                "exceeds_Bx2_budget": bool(dW_tot > 0.50),
                "fermi_share_gain_pct": 100.0 * fermi_share,
                "direct_share_gain_pct": 100.0 * dir_share,
                "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
                "f_nt_E_pinned_pct": 100.0 * dp["f_nt_E_pinned"],
                "f_nt_n_pinned_pct": 100.0 * dp["f_nt_n_pinned"],
                "f_nt_gain_pinned_pct": 100.0 * dp["f_nt_gain_pinned"],
                "f_nt_gain_pinned_fit_pct": 100.0 * dp["f_nt_gain_pinned_fit"],
                "f_nt_gain_H14_pinned_pct": 100.0 * dp["f_nt_gain_H14_pinned"],
                "E_fit_over_W_pinned": dp["E_fit_over_W_tot"],
                "f_nt_E_over_Tinj_pct": 100.0 * dm["f_nt_E_over_Tinj"],
                "f_nt_gain_over_Tinj_pct": 100.0 * dm["f_nt_gain_over_Tinj"],
                "f_nt_n_A21_pct": 100.0 * dd["f_nt_n_A21"],
                "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
                "f_nt_gain_H14_pct": 100.0 * dd["f_nt_gain_H14_A21"],
                "f_nt_E_Mtail_pct": 100.0 * dm["f_nt_E_Mtail"],
                "f_nt_1k_renorm_pct": 100.0 * dd["f_nt_1k_renorm"],
                "f_nt_1k_h23_pct": 100.0 * dd["f_nt_1k_h23"],
                "kappa_dual": dd["kappa"],
                "kappa_single": dd["kappa_single"],
                "energy_err": sol["energy_err"],
            })

            # Firehose-regulated closed-box (t_end = 8 tau_esc, cap = 0.50 * (1 + bg^2))
            td_fh = fp.solve_1d_timedep(
                N_E=400, W_min=1e-5 * min(1.0, Te0 / 0.0625), W_max=max(80.0, 60.0 * Te0),
                T_e0=Te0, t_end=8.0, dt=0.04,
                Lambda_func=lambda t, l=lam: l,
                bg_func=lambda t, b=bg: b,
                firehose_cap=0.50, closed_box=True,
            )
            dd_f = fp.fit_dual_maxwellian_kappa(td_fh["W"], td_fh["dW"], td_fh["F"], E0=W0)
            dm_f = fp.core_maxwellian_excess(td_fh["W"], td_fh["dW"], td_fh["F"], E0=W0)
            grid_firehose.append({
                "beta_e": beta_e, "Bg_B0": bg,
                "W_end": td_fh["W_end"], "dW_over_W0": (td_fh["W_end"] - W0) / W0,
                "f_nt_E_A21_pct": 100.0 * dd_f["f_nt_E_A21"],
                "f_nt_E_Mtail_pct": 100.0 * dm_f["f_nt_E_Mtail"],
                "f_nt_gain_net_pct": 100.0 * dd_f["f_nt_gain_net_A21"],
                "energy_err": td_fh["energy_err"],
            })

    # Open-sheet steady-state with firehose/magnetic-energy cap:
    # (a) Firehose cap: dW_cap = 0.25 * (1 + bg^2)
    # (b) Pure reconnecting-field B_x^2 free-energy cap: dW_cap = 0.25 (independent of bg)
    grid_fh_steady = []
    grid_bx_steady = []
    for beta_e in betas:
        Te0 = 0.5 * beta_e
        W0 = 1.5 * Te0
        dT_dir = 0.03333
        W_inj = W0 + 1.5 * dT_dir
        for bg in bgs:
            dW_cap = 0.25 * (1.0 + bg * bg)
            lam_geo = fp.g_fermi(bg) / 2.2
            lam_cap = dW_cap / (W_inj + dW_cap)
            lam_eff = min(lam_geo, lam_cap)
            sol_s = fp.solve_1d_steady(
                N_E=800, W_min=1e-5 * min(1.0, Te0 / 0.0625), W_max=max(400.0, 800.0 * Te0),
                T_e0=Te0, dT_dir=dT_dir, Lambda=lam_eff,
            )
            dd_s = fp.fit_dual_maxwellian_kappa(sol_s["W"], sol_s["dW"], sol_s["F"], E0=W0)
            dp_s = fp.fit_dual_maxwellian_kappa_pinned(sol_s["W"], sol_s["dW"], sol_s["F"], T_M_pin=Te0 + dT_dir, E0=W0)
            dm_s = fp.core_maxwellian_excess(sol_s["W"], sol_s["dW"], sol_s["F"], E0=W0, T_inj=Te0 + dT_dir)
            dW_s = sol_s["W_tot"] - W0
            grid_fh_steady.append({
                "beta_e": beta_e, "Bg_B0": bg, "Lambda_geo": lam_geo, "Lambda_cap": lam_cap,
                "Lambda_eff": lam_eff, "p_eff": 1.0 + 1.0 / lam_eff,
                "firehose_active": bool(lam_cap < lam_geo),
                "W_tot": sol_s["W_tot"], "dW_tot": dW_s, "dW_Fermi": sol_s["P_fermi"],
                "dW_over_W0": dW_s / W0,
                "dW_over_Bx2_budget": dW_s / 0.50,
                "fermi_share_gain_pct": 100.0 * sol_s["P_fermi"] / max(dW_s, 1e-30),
                "direct_share_gain_pct": 100.0 * sol_s["dW_dir"] / max(dW_s, 1e-30),
                "f_nt_E_A21_pct": 100.0 * dd_s["f_nt_E_A21"],
                "f_nt_E_pinned_pct": 100.0 * dp_s["f_nt_E_pinned"],
                "f_nt_n_pinned_pct": 100.0 * dp_s["f_nt_n_pinned"],
                "f_nt_gain_pinned_pct": 100.0 * dp_s["f_nt_gain_pinned"],
                "f_nt_gain_pinned_fit_pct": 100.0 * dp_s["f_nt_gain_pinned_fit"],
                "f_nt_gain_H14_pinned_pct": 100.0 * dp_s["f_nt_gain_H14_pinned"],
                "E_fit_over_W_pinned": dp_s["E_fit_over_W_tot"],
                "f_nt_gain_net_pct": 100.0 * dd_s["f_nt_gain_net_A21"],
                "f_nt_gain_H14_pct": 100.0 * dd_s["f_nt_gain_H14_A21"],
                "f_nt_E_over_Tinj_pct": 100.0 * dm_s["f_nt_E_over_Tinj"],
                "f_nt_gain_over_Tinj_pct": 100.0 * dm_s["f_nt_gain_over_Tinj"],
                "energy_err": sol_s["energy_err"],
            })

            # Pure B_x^2 free-energy cap: dW_cap_Bx = 0.25 (half of B_x^2/(8 pi n) = 0.50, independent of bg)
            lam_bx = min(lam_geo, 0.25 / (W_inj + 0.25))
            if abs(lam_bx - lam_eff) < 1e-15:
                grid_bx_steady.append({
                    "beta_e": beta_e, "Bg_B0": bg, "Lambda_eff": lam_bx,
                    "p_eff": 1.0 + 1.0 / lam_bx, "cap_active": bool(0.25 / (W_inj + 0.25) < lam_geo),
                    "W_tot": sol_s["W_tot"], "dW_tot": dW_s,
                    "f_nt_E_pinned_pct": 100.0 * dp_s["f_nt_E_pinned"],
                    "f_nt_gain_pinned_pct": 100.0 * dp_s["f_nt_gain_pinned"],
                    "f_nt_gain_pinned_fit_pct": 100.0 * dp_s["f_nt_gain_pinned_fit"],
                    "f_nt_gain_net_pct": 100.0 * dd_s["f_nt_gain_net_A21"],
                })
            else:
                sol_b = fp.solve_1d_steady(
                    N_E=800, W_min=1e-5 * min(1.0, Te0 / 0.0625), W_max=max(400.0, 800.0 * Te0),
                    T_e0=Te0, dT_dir=dT_dir, Lambda=lam_bx,
                )
                dd_b = fp.fit_dual_maxwellian_kappa(sol_b["W"], sol_b["dW"], sol_b["F"], E0=W0)
                dp_b = fp.fit_dual_maxwellian_kappa_pinned(sol_b["W"], sol_b["dW"], sol_b["F"], T_M_pin=Te0 + dT_dir, E0=W0)
                grid_bx_steady.append({
                    "beta_e": beta_e, "Bg_B0": bg, "Lambda_eff": lam_bx,
                    "p_eff": 1.0 + 1.0 / lam_bx, "cap_active": bool(0.25 / (W_inj + 0.25) < lam_geo),
                    "W_tot": sol_b["W_tot"], "dW_tot": sol_b["W_tot"] - W0,
                    "f_nt_E_pinned_pct": 100.0 * dp_b["f_nt_E_pinned"],
                    "f_nt_gain_pinned_pct": 100.0 * dp_b["f_nt_gain_pinned"],
                    "f_nt_gain_pinned_fit_pct": 100.0 * dp_b["f_nt_gain_pinned_fit"],
                    "f_nt_gain_net_pct": 100.0 * dd_b["f_nt_gain_net_A21"],
                })

    maps["beta_bg_uncapped"] = grid_uncapped
    maps["beta_bg_firehose"] = grid_firehose
    maps["beta_bg_firehose_steady"] = grid_fh_steady
    maps["beta_bg_free_energy_cap_steady"] = grid_bx_steady
    maps["beta_e_firehose_crit_by_bg"] = {
        f"{bg:g}": fp.beta_e_firehose_crit(bg, tau_r_over_esc=2.2, dW_dir=0.05, c_fh=0.5)
        for bg in bgs
    }

    # Direct bulk-heating closure sensitivity (exact continuum spectrum at bg=0, Lambda=1/2.2)
    dwdir_sens = []
    lam0_s = 1.0 / 2.2
    for label, dW_fn in [
        ("zero_dW_dir", lambda be: 0.0),
        ("const_0.025", lambda be: 0.025),
        ("const_0.050_baseline", lambda be: 0.050),
        ("const_0.100", lambda be: 0.100),
        ("sqrt_beta_Yin25_like", lambda be: 0.050 * np.sqrt(be / 0.125)),
    ]:
        rows_s = []
        for be in [0.005, 0.05, 0.125, 0.30]:
            Te0 = 0.5 * be
            W0_s = 1.5 * Te0
            dWd = float(dW_fn(be))
            T_inj_s = Te0 + dWd / 1.5
            W_s, _, dW_s = fp.build_log_grid(2000, 1e-4 * T_inj_s, 4e3 * T_inj_s)
            F_ex_s = fp.exact_pure_fermi_F(W_s, T_inj_s, lam0_s)
            dp_s2 = fp.fit_dual_maxwellian_kappa_pinned(W_s, dW_s, F_ex_s, T_M_pin=T_inj_s, E0=W0_s)
            dd_s2 = fp.fit_dual_maxwellian_kappa(W_s, dW_s, F_ex_s, E0=W0_s)
            rows_s.append({
                "beta_e": be, "dW_dir": dWd,
                "f_nt_E_pinned_pct": 100.0 * dp_s2["f_nt_E_pinned"],
                "f_nt_gain_pinned_pct": 100.0 * dp_s2["f_nt_gain_pinned"],
                "f_nt_gain_pinned_fit_pct": 100.0 * dp_s2["f_nt_gain_pinned_fit"],
                "f_nt_gain_net_pct": 100.0 * dd_s2["f_nt_gain_net_A21"],
            })
        dwdir_sens.append({"closure": label, "points": rows_s})
    maps["dW_dir_closure_sensitivity"] = dwdir_sens

    # Merger-to-escape ratio (tau_r/tau_esc0) sensitivity of firehose threshold & capped high-beta_e collapse (bg=0)
    taur_fh_sens = []
    for tr_val in [1.8, 2.2, 3.0]:
        be_crit_tr = fp.beta_e_firehose_crit(0.0, tau_r_over_esc=tr_val, dW_dir=0.05, c_fh=0.5)
        pts_tr = []
        for be in [0.005, 0.125, 0.20, 0.30, 0.50, 1.0, 3.0]:
            Te0_t = 0.5 * be
            W0_t = 1.5 * Te0_t
            T_inj_t = Te0_t + 0.05 / 1.5
            lam_g = 1.0 / tr_val
            lam_c = 0.25 / (W0_t + 0.05 + 0.25)
            lam_e = min(lam_g, lam_c)
            s_t = fp.solve_1d_steady(
                N_E=800, W_min=1e-5 * min(1.0, Te0_t / 0.0625), W_max=max(400.0, 800.0 * Te0_t),
                T_e0=Te0_t, dT_dir=0.05 / 1.5, Lambda=lam_e,
            )
            dp_t = fp.fit_dual_maxwellian_kappa_pinned(s_t["W"], s_t["dW"], s_t["F"], T_M_pin=T_inj_t, E0=W0_t)
            dd_t = fp.fit_dual_maxwellian_kappa(s_t["W"], s_t["dW"], s_t["F"], E0=W0_t)
            pts_tr.append({
                "beta_e": be, "firehose_active": bool(lam_c < lam_g),
                "p_eff": 1.0 + 1.0 / lam_e, "dW_tot": s_t["W_tot"] - W0_t,
                "f_nt_gain_pinned_pct": 100.0 * dp_t["f_nt_gain_pinned"],
                "f_nt_gain_pinned_fit_pct": 100.0 * dp_t["f_nt_gain_pinned_fit"],
                "f_nt_gain_net_pct": 100.0 * dd_t["f_nt_gain_net_A21"],
                "f_nt_E_pinned_pct": 100.0 * dp_t["f_nt_E_pinned"],
                "energy_err": s_t["energy_err"],
            })
        taur_fh_sens.append({"tau_r_over_tau_esc0": tr_val, "beta_e_crit_0": be_crit_tr, "points": pts_tr})
    maps["taur_firehose_beta_sensitivity"] = taur_fh_sens

    # 3b. (Phi_par, Bg/B0) scan at beta_e = 0.02 and 0.125 (distinguishing entry potential drop vs distributed E_par)
    phi_scan = []
    for beta_e in [0.02, 0.125]:
        Te0 = 0.5 * beta_e
        W0 = 1.5 * Te0
        for bg in [0.1, 0.3, 0.6, 1.0]:
            lam = fp.g_fermi(bg) / 2.2
            for phi in [0.0, 0.02, 0.05, 0.10, 0.25]:
                # localized entry potential drop
                s_loc = fp.solve_1d_steady(N_E=800, W_min=1e-5, W_max=400.0, T_e0=Te0,
                                           dT_dir=0.0, Phi_par=phi, Lambda=lam)
                dd_loc = fp.fit_dual_maxwellian_kappa(s_loc["W"], s_loc["dW"], s_loc["F"], E0=W0)
                dm_loc = fp.core_maxwellian_excess(s_loc["W"], s_loc["dW"], s_loc["F"], E0=W0)
                # distributed E_par with same energy gain per tau_esc
                s_dis = fp.solve_1d_steady(N_E=800, W_min=1e-5, W_max=400.0, T_e0=Te0,
                                           dT_dir=0.0, Phi_par=0.0, W_par=phi, Lambda=lam)
                dd_dis = fp.fit_dual_maxwellian_kappa(s_dis["W"], s_dis["dW"], s_dis["F"], E0=W0)
                dm_dis = fp.core_maxwellian_excess(s_dis["W"], s_dis["dW"], s_dis["F"], E0=W0)
                phi_scan.append({
                    "beta_e": beta_e, "Bg_B0": bg, "Phi_par": phi,
                    "loc_W_tot": s_loc["W_tot"],
                    "loc_f_nt_E_A21_pct": 100.0 * dd_loc["f_nt_E_A21"],
                    "loc_f_nt_E_Mtail_pct": 100.0 * dm_loc["f_nt_E_Mtail"],
                    "loc_f_nt_gain_net_pct": 100.0 * dd_loc["f_nt_gain_net_A21"],
                    "dis_W_tot": s_dis["W_tot"],
                    "dis_f_nt_E_A21_pct": 100.0 * dd_dis["f_nt_E_A21"],
                    "dis_f_nt_E_Mtail_pct": 100.0 * dm_dis["f_nt_E_Mtail"],
                    "dis_f_nt_gain_net_pct": 100.0 * dd_dis["f_nt_gain_net_A21"],
                })
    maps["phi_bg_scan"] = phi_scan

    # 3c. (tau_r / tau_esc, Bg/B0) scan at beta_e = 0.125, plus escape_mode comparison
    taur_scan = []
    for ratio in [1.2, 1.8, 2.2, 3.0, 5.0, 10.0]:
        for bg in [0.1, 0.25, 0.5, 1.0]:
            lam = fp.g_fermi(bg) / ratio
            wmax_r = 2500.0 if ratio <= 1.3 else 600.0
            sol = fp.solve_1d_steady(N_E=1000 if ratio <= 1.3 else 800, W_min=1e-5, W_max=wmax_r, T_e0=0.0625,
                                     dT_dir=0.03333, Lambda=lam)
            dd = fp.fit_dual_maxwellian_kappa(sol["W"], sol["dW"], sol["F"], E0=0.09375)
            dp = fp.fit_dual_maxwellian_kappa_pinned(sol["W"], sol["dW"], sol["F"], T_M_pin=0.0625 + 0.03333, E0=0.09375)
            dm = fp.core_maxwellian_excess(sol["W"], sol["dW"], sol["F"], E0=0.09375)
            taur_scan.append({
                "tau_r_over_tau_esc": ratio, "Bg_B0": bg, "Lambda": lam,
                "p_exact": 1.0 + 1.0 / lam,
                "W_tot": sol["W_tot"],
                "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
                "f_nt_E_pinned_pct": 100.0 * dp["f_nt_E_pinned"],
                "f_nt_gain_pinned_pct": 100.0 * dp["f_nt_gain_pinned"],
                "f_nt_gain_pinned_fit_pct": 100.0 * dp["f_nt_gain_pinned_fit"],
                "f_nt_E_Mtail_pct": 100.0 * dm["f_nt_E_Mtail"],
                "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
                "top_bin_E_frac": sol["top_bin_energy_frac"],
            })
    maps["taur_bg_scan"] = taur_scan

    # Escape mode comparison (constant vs capped_streaming at E_esc_ref = 1.0, 4.0)
    esc_comp = []
    for mode, eref in [("constant", 1.0), ("capped_streaming", 4.0), ("capped_streaming", 1.0), ("free_streaming", 1.0)]:
        sol = fp.solve_1d_steady(N_E=800, W_min=1e-5, W_max=400.0, T_e0=0.0625,
                                 dT_dir=0.03333, Lambda=fp.g_fermi(0.1) / 2.2,
                                 escape_mode=mode, E_esc_ref=eref)
        dd = fp.fit_dual_maxwellian_kappa(sol["W"], sol["dW"], sol["F"], E0=0.09375)
        dp = fp.fit_dual_maxwellian_kappa_pinned(sol["W"], sol["dW"], sol["F"], T_M_pin=0.0625 + 0.03333, E0=0.09375)
        dm = fp.core_maxwellian_excess(sol["W"], sol["dW"], sol["F"], E0=0.09375)
        esc_comp.append({
            "escape_mode": mode, "E_esc_ref": eref, "W_tot": sol["W_tot"],
            "W_esc": sol["W_esc"], "energy_err": sol["energy_err"],
            "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
            "f_nt_E_pinned_pct": 100.0 * dp["f_nt_E_pinned"],
            "f_nt_gain_pinned_pct": 100.0 * dp["f_nt_gain_pinned"],
            "f_nt_E_Mtail_pct": 100.0 * dm["f_nt_E_Mtail"],
            "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
        })
    maps["escape_mode_comparison"] = esc_comp

    # 3d. Direct bulk heating vs Coulomb collisional thermalization!
    # (i) Steady-state source with increasing collisionality nu_c * tau_esc (T_bg = T_inj)
    nuc_source = []
    for bg in [0.10, 0.25]:
        lam = fp.g_fermi(bg) / 2.2
        for nuc in [0.0, 1e-3, 1e-2, 0.05, 0.1, 0.3, 1.0, 3.0, 10.0]:
            sol = fp.solve_1d_steady(N_E=800, W_min=1e-5, W_max=400.0, T_e0=0.0625,
                                     dT_dir=0.03333, Lambda=lam, nu_c=nuc, T_bg=0.0625 + 0.03333)
            dd = fp.fit_dual_maxwellian_kappa(sol["W"], sol["dW"], sol["F"], E0=0.09375)
            dp = fp.fit_dual_maxwellian_kappa_pinned(sol["W"], sol["dW"], sol["F"], T_M_pin=0.0625 + 0.03333, E0=0.09375)
            dm = fp.core_maxwellian_excess(sol["W"], sol["dW"], sol["F"], E0=0.09375)
            dW_in = sol["dW_dir"] + sol["P_fermi"]
            nuc_source.append({
                "Bg_B0": bg, "nu_c_tau_esc": nuc,
                "W_tot": sol["W_tot"],
                "P_fermi": sol["P_fermi"], "dW_dir": sol["dW_dir"],
                "P_coll_to_bath": sol["P_coll_to_bath"],
                "coll_reprocessed_frac_of_gain_pct": 100.0 * sol["P_coll_to_bath"] / max(dW_in, 1e-30),
                "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
                "f_nt_E_pinned_pct": 100.0 * dp["f_nt_E_pinned"],
                "f_nt_gain_pinned_pct": 100.0 * dp["f_nt_gain_pinned"],
                "f_nt_E_Mtail_pct": 100.0 * dm["f_nt_E_Mtail"],
                "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
                "energy_err": sol["energy_err"],
            })
    maps["coulomb_at_source"] = nuc_source

    # (ii) Post-release propagation thermalization of the collisionless source spectrum (Bg=0.10)
    #      evolving in a warm coronal background T_bg = T_inj = 0.09583 for t_prop = 0 .. 100 / nu_c
    T_inj_p = 0.0625 + 0.03333
    src_cl = fp.solve_1d_steady(N_E=800, W_min=1e-5, W_max=400.0, T_e0=0.0625,
                                dT_dir=0.03333, Lambda=fp.g_fermi(0.10) / 2.2)
    t_snaps = [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0]
    td_prop = fp.solve_1d_timedep(
        N_E=800, W_min=1e-5, W_max=400.0, T_e0=0.0625, t_end=100.0, dt=0.05,
        nu_c_func=lambda t: 1.0, T_bg_func=lambda t: T_inj_p,
        closed_box=True, F_init=src_cl["F"], save_times=t_snaps,
    )
    W0 = 0.09375
    dW_src_gain = td_prop["W0"] - W0
    dW_dir_src = 0.05
    F_inj_ref = fp.maxwellian_F(td_prop["W"], T_inj_p)
    E_nt_0 = float(np.sum(td_prop["W"] * np.maximum(0.0, src_cl["F"] - F_inj_ref) * td_prop["dW"]))
    prop_rows = []
    for ts in t_snaps:
        Fs = td_prop["snapshots"][round(ts, 6)]
        Wm = float(np.sum(td_prop["W"] * Fs * td_prop["dW"]))
        dd = fp.fit_dual_maxwellian_kappa(td_prop["W"], td_prop["dW"], Fs, E0=W0)
        dp = fp.fit_dual_maxwellian_kappa_pinned(td_prop["W"], td_prop["dW"], Fs, T_M_pin=T_inj_p, E0=W0)
        dm = fp.core_maxwellian_excess(td_prop["W"], td_prop["dW"], Fs, E0=W0, T_inj=T_inj_p)
        dW_to_bath = td_prop["W0"] - Wm
        dE_nt_pin = dp["E_nt_pinned"] - dp["N_nt_pinned"] * W0
        prop_rows.append({
            "nu_c_t_prop": ts,
            "W_remaining": Wm,
            "dW_coll_to_bath": dW_to_bath,
            "coll_heat_share_of_src_gain_pct": 100.0 * dW_to_bath / dW_src_gain,
            "direct_heat_share_of_src_gain_pct": 100.0 * dW_dir_src / dW_src_gain,
            "E_nt_over_Tinj_frac_of_init_pct": 100.0 * dm["E_nt_over_Tinj"] / max(E_nt_0, 1e-30),
            "remaining_f_nt_E_over_Tinj_pct": 100.0 * dm["f_nt_E_over_Tinj"],
            "remaining_f_nt_E_pinned_pct": 100.0 * dp["f_nt_E_pinned"],
            "remaining_f_nt_gain_pinned_pct": 100.0 * dp["f_nt_gain_pinned"],
            "remaining_tail_gain_pinned_of_src_gain_pct": 100.0 * dE_nt_pin / dW_src_gain,
            "remaining_f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
            "remaining_f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
            "remaining_f_nt_E_Mtail_pct": 100.0 * dm["f_nt_E_Mtail"],
        })
    maps["post_release_thermalization"] = {
        "source_W_tot": td_prop["W0"], "source_dW_gain": dW_src_gain,
        "source_dW_dir": dW_dir_src, "energy_err": td_prop["energy_err"],
        "snapshots": prop_rows,
    }

    # (iii) Multi-parameter post-release thermalization robustness (low beta_e=0.02 & moderate bg=0.50)
    prop_multi = {}
    for lbl, be_m, bg_m in [("beta0p02_bg0p10", 0.02, 0.10), ("beta0p125_bg0p50", 0.125, 0.50)]:
        Te0_m = 0.5 * be_m
        W0_m = 1.5 * Te0_m
        T_inj_m = Te0_m + 0.03333
        wmin_m = 1e-5 * min(1.0, Te0_m / 0.0625)
        src_m = fp.solve_1d_steady(N_E=800, W_min=wmin_m, W_max=400.0, T_e0=Te0_m,
                                   dT_dir=0.03333, Lambda=fp.g_fermi(bg_m) / 2.2)
        t_m = [0.0, 2.0, 5.0, 10.0, 50.0]
        td_m = fp.solve_1d_timedep(
            N_E=800, W_min=wmin_m, W_max=400.0, T_e0=Te0_m, t_end=50.0, dt=0.05,
            nu_c_func=lambda t: 1.0, T_bg_func=lambda t: T_inj_m,
            closed_box=True, F_init=src_m["F"], save_times=t_m,
        )
        dW_src_m = td_m["W0"] - W0_m
        rows_m = []
        for ts in t_m:
            Fs = td_m["snapshots"][round(ts, 6)]
            Wm = float(np.sum(td_m["W"] * Fs * td_m["dW"]))
            dd_m = fp.fit_dual_maxwellian_kappa(td_m["W"], td_m["dW"], Fs, E0=W0_m)
            dp_m = fp.fit_dual_maxwellian_kappa_pinned(td_m["W"], td_m["dW"], Fs, T_M_pin=T_inj_m, E0=W0_m)
            dW_bath = td_m["W0"] - Wm
            dE_nt_pin = dp_m["E_nt_pinned"] - dp_m["N_nt_pinned"] * W0_m
            rows_m.append({
                "nu_c_t_prop": ts,
                "coll_heat_share_of_src_gain_pct": 100.0 * dW_bath / dW_src_m,
                "direct_heat_share_of_src_gain_pct": 100.0 * 0.05 / dW_src_m,
                "remaining_tail_gain_pinned_of_src_gain_pct": 100.0 * dE_nt_pin / dW_src_m,
                "remaining_f_nt_gain_net_pct": 100.0 * dd_m["f_nt_gain_net_A21"],
                "remaining_f_nt_E_A21_pct": 100.0 * dd_m["f_nt_E_A21"],
            })
        prop_multi[lbl] = {
            "beta_e": be_m, "Bg_B0": bg_m, "source_dW_gain": dW_src_m,
            "energy_err": td_m["energy_err"], "snapshots": rows_m,
        }
    maps["post_release_thermalization_multi"] = prop_multi

    # (iv) Strictly energy-conserving isolated self-thermalizing coronal trap (P_coll(T_bg*(t)) == 0)
    td_iso = fp.solve_1d_self_thermalizing(
        src_cl["W"], src_cl["edges"], src_cl["dW"], src_cl["F"],
        t_end=100.0, dt=0.1, nu_c=1.0, save_times=t_snaps,
    )
    iso_rows = []
    for ts in t_snaps:
        tk = round(ts, 6)
        Fs = td_iso["snapshots"][tk]
        Wm = float(np.sum(td_iso["W"] * Fs * td_iso["dW"]))
        dd_i = fp.fit_dual_maxwellian_kappa(td_iso["W"], td_iso["dW"], Fs, E0=W0)
        dm_i = fp.core_maxwellian_excess(td_iso["W"], td_iso["dW"], Fs, E0=W0)
        iso_rows.append({
            "nu_c_t_prop": ts,
            "W_mean": Wm,
            "energy_err": abs(Wm - td_iso["W_target"]) / td_iso["W_target"],
            "T_bg_star": td_iso["Tbg_star"][tk],
            "T_M_free": dd_i["T_M"],
            "f_nt_E_A21_pct": 100.0 * dd_i["f_nt_E_A21"],
            "f_nt_gain_net_pct": 100.0 * dd_i["f_nt_gain_net_A21"],
            "f_nt_E_Mtail_pct": 100.0 * dm_i["f_nt_E_Mtail"],
            "f_nt_gain_Mtail_pct": 100.0 * dm_i["f_nt_gain_Mtail"],
        })
    maps["isolated_self_thermalization"] = {
        "W_target": td_iso["W_target"], "T_eq": td_iso["T_eq"],
        "max_energy_err": td_iso["max_energy_err"], "particle_err": td_iso["particle_err"],
        "snapshots": iso_rows,
    }

    # (iv-b) Post-release propagation into ambient unheated coronal loop (T_bg = T_e0 < T_inj)
    td_amb = fp.solve_1d_timedep(
        N_E=800, W_min=1e-5, W_max=400.0, T_e0=Te0, t_end=100.0, dt=0.05,
        nu_c_func=lambda t: 1.0, T_bg_func=lambda t: Te0,
        closed_box=True, F_init=src_cl["F"], save_times=t_snaps,
    )
    amb_rows = []
    for ts in t_snaps:
        Fs = td_amb["snapshots"][round(ts, 6)]
        Wm = float(np.sum(td_amb["W"] * Fs * td_amb["dW"]))
        dd_a = fp.fit_dual_maxwellian_kappa(td_amb["W"], td_amb["dW"], Fs, E0=W0)
        dW_bath_a = td_amb["W0"] - Wm
        amb_rows.append({
            "nu_c_t_prop": ts,
            "W_remaining": Wm,
            "coll_heat_share_of_src_gain_pct": 100.0 * dW_bath_a / dW_src_gain,
            "T_M_free": dd_a["T_M"],
            "remaining_f_nt_gain_net_pct": 100.0 * dd_a["f_nt_gain_net_A21"],
            "remaining_f_nt_E_A21_pct": 100.0 * dd_a["f_nt_E_A21"],
        })
    maps["post_release_ambient_Te0"] = {
        "T_bg": Te0, "source_dW_gain": dW_src_gain,
        "energy_err": td_amb["energy_err"], "snapshots": amb_rows,
    }

    # (v) Physical CGS coronal flare dimensional mapping & relativistic tail share (W > 128 keV = 0.25 m_e c^2)
    m_p_cgs = 1.67262192e-24
    m_e_cgs = 9.10938370e-28
    e_cgs = 4.8032047e-10
    keV_erg = 1.60217663e-9
    kB_keV_MK = 0.08617333
    lnL = 20.0
    coronal_rows = []
    for lbl_c, B0, ne_c, T_MK in [
        ("High-beta loop",     30.0, 1e10, 3.0),
        ("Moderate flare",     50.0, 1e10, 2.0),
        ("Typical impulsive", 100.0, 1e10, 2.0),
        ("Strong active",     100.0,  3e9, 2.0),
        ("Extreme B",         200.0,  3e9, 2.0),
    ]:
        CA0 = B0 / np.sqrt(4.0 * np.pi * ne_c * m_p_cgs)
        E_A_keV = (m_p_cgs * CA0 * CA0) / keV_erg
        Te0_keV = T_MK * kB_keV_MK
        be_c = 2.0 * Te0_keV / E_A_keV
        Tinj_keV = Te0_keV + 0.03333 * E_A_keV
        v_th = np.sqrt(2.0 * Tinj_keV * keV_erg / m_e_cgs)
        nu_c_phys = 4.0 * np.pi * ne_c * (e_cgs ** 4) * lnL / (m_e_cgs ** 2 * v_th ** 3)
        tau_island = 5e7 / CA0  # 500 km plasmoid crossing L_island / C_A0
        N_col_10 = ne_c * v_th * (10.0 / nu_c_phys)
        Te0_d = 0.5 * be_c
        s_c = fp.solve_1d_steady(
            N_E=800, W_min=1e-5 * min(1.0, Te0_d / 0.0625), W_max=max(400.0, 800.0 * Te0_d),
            T_e0=Te0_d, dT_dir=0.03333, Lambda=fp.g_fermi(0.10) / 2.2,
        )
        m_rel = s_c["W"] > (128.0 / E_A_keV)
        frac_rel = float(np.sum(s_c["W"][m_rel] * s_c["F"][m_rel] * s_c["dW"][m_rel]) / s_c["W_tot"])
        coronal_rows.append({
            "regime": lbl_c, "B0_G": B0, "n_e_cm3": ne_c, "T_e0_MK": T_MK,
            "C_A0_kms": CA0 / 1e5, "m_i_CA02_keV": E_A_keV, "beta_e": be_c,
            "T_inj_keV": Tinj_keV, "nu_c_s_inv": nu_c_phys,
            "tau_island_500km_s": tau_island, "nu_c_tau_island": nu_c_phys * tau_island,
            "N_col_nuc_t10_cm2": N_col_10, "E_gt_128keV_pct": 100.0 * frac_rel,
        })
    maps["coronal_dimensional_mapping"] = coronal_rows

    # (vi) Finite upper-energy cutoff W_cut sensitivity (Yin+26 L_0 limit, exact spectrum at bg=0.10, beta_e=0.125)
    W_ex_c, _, dW_ex_c = fp.build_log_grid(2000, 1e-5, 400.0)
    F_ex_c = fp.exact_pure_fermi_F(W_ex_c, T_inj_p, fp.g_fermi(0.10) / 2.2)
    wcut_rows = []
    for wcut in [1.0, 2.0, 5.0, 10.0, 25.0, 100.0, 400.0]:
        mc = W_ex_c <= wcut
        Wc, dWc, Fc = W_ex_c[mc], dW_ex_c[mc], F_ex_c[mc]
        Fc = Fc / np.sum(Fc * dWc)
        Wm_c = float(np.sum(Wc * Fc * dWc))
        dp_c = fp.fit_dual_maxwellian_kappa_pinned(Wc, dWc, Fc, T_M_pin=T_inj_p, E0=W0)
        dd_c = fp.fit_dual_maxwellian_kappa(Wc, dWc, Fc, E0=W0)
        wcut_rows.append({
            "W_cut": wcut, "W_cut_over_T_inj": wcut / T_inj_p,
            "W_mean": Wm_c, "dW_tot": Wm_c - W0,
            "f_nt_E_pinned_pct": 100.0 * dp_c["f_nt_E_pinned"],
            "f_nt_gain_pinned_pct": 100.0 * dp_c["f_nt_gain_pinned"],
            "f_nt_gain_pinned_fit_pct": 100.0 * dp_c["f_nt_gain_pinned_fit"],
            "f_nt_gain_net_pct": 100.0 * dd_c["f_nt_gain_net_A21"],
        })
    maps["finite_Wcut_sensitivity"] = wcut_rows

    # 3e. 2D Pitch-Angle + Betatron + Parallel-loss sensitivity
    p2d_sens = []
    lam2 = fp.g_fermi(0.25) / 2.2  # 0.404
    for bet in [-0.15, 0.0, 0.15]:
        for nu_sc in [1.0, 5.0, 20.0]:
            s2 = fp.solve_2d_steady(N_E=200, N_mu=32, W_min=1e-4, W_max=400.0, T_e0=0.0625,
                                    dT_dir=0.03333, Lambda=lam2, Lambda_bet=bet, nu_sc=nu_sc)
            dd = fp.fit_dual_maxwellian_kappa(s2["W"], s2["dW"], s2["F"], E0=0.09375)
            p_f = fp.measure_power_law_index(s2["W"], s2["F"], 1.5, 20.0)
            p2d_sens.append({
                "Lambda_bet": bet, "nu_sc": nu_sc, "escape_mode": "constant",
                "p_num": p_f, "W_tot": s2["W_tot"],
                "Tpar_over_Tperp": s2["Tpar_over_Tperp"],
                "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
                "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
                "particle_err": s2["particle_err"], "energy_err": s2["energy_err"],
            })
    # Also test parallel free-streaming escape in 2D
    for eref in [4.0, 1.0]:
        s2 = fp.solve_2d_steady(N_E=200, N_mu=32, W_min=1e-4, W_max=400.0, T_e0=0.0625,
                                dT_dir=0.03333, Lambda=lam2, Lambda_bet=0.0, nu_sc=5.0,
                                escape_mode="parallel_loss", E_esc_ref=eref)
        dd = fp.fit_dual_maxwellian_kappa(s2["W"], s2["dW"], s2["F"], E0=0.09375)
        p_f = fp.measure_power_law_index(s2["W"], s2["F"], 1.0, 10.0)
        p2d_sens.append({
            "Lambda_bet": 0.0, "nu_sc": 5.0, "escape_mode": f"parallel_loss(Eref={eref})",
            "p_num": p_f, "W_tot": s2["W_tot"],
            "Tpar_over_Tperp": s2["Tpar_over_Tperp"],
            "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
            "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
            "particle_err": s2["particle_err"], "energy_err": s2["energy_err"],
        })
    maps["sensitivity_2d"] = p2d_sens

    # 3f. 2D guiding-center firehose parameter F_e = (2 W_par - W_perp)/(1 + bg^2) & gain-partition beta_e scan
    fh_2d_scan = []
    lam_2d_01 = fp.g_fermi(0.10) / 2.2
    for nusc in [1.0, 2.0, 5.0, 8.0]:
        for be in [0.005, 0.05, 0.125, 0.30, 1.0]:
            Te0_2 = 0.5 * be
            W0_2 = 1.5 * Te0_2
            T_inj_2 = Te0_2 + 0.03333
            s2 = fp.solve_2d_steady(
                N_E=240, N_mu=32, W_min=1e-4 * min(1.0, Te0_2 / 0.0625), W_max=max(2000.0, 4000.0 * Te0_2),
                T_e0=Te0_2, dT_dir=0.03333, Lambda=lam_2d_01, nu_sc=nusc,
            )
            dp2 = fp.fit_dual_maxwellian_kappa_pinned(s2["W"], s2["dW"], s2["F"], T_M_pin=T_inj_2, E0=W0_2)
            F_fh = s2["Ppar_minus_Pperp_over_Bx2_4pi"] / (1.0 + 0.10**2)
            fh_2d_scan.append({
                "nu_sc": nusc, "beta_e": be, "Bg_B0": 0.10,
                "W_tot": s2["W_tot"], "dW_tot": s2["W_tot"] - W0_2,
                "Tpar_over_Tperp": s2["Tpar_over_Tperp"],
                "F_firehose_e": F_fh,
                "f_nt_E_pinned_pct": 100.0 * dp2["f_nt_E_pinned"],
                "f_nt_gain_pinned_pct": 100.0 * dp2["f_nt_gain_pinned"],
                "f_nt_gain_pinned_fit_pct": 100.0 * dp2["f_nt_gain_pinned_fit"],
                "top_bin_E_frac": s2["top_bin_energy_frac"],
                "particle_err": s2["particle_err"], "energy_err": s2["energy_err"],
            })
    maps["firehose_2d_beta_scan"] = fh_2d_scan

    # 3g. Finite-duration open-sheet transient equilibration of <W>(t) and f_nt,gain^pin(t)
    #     Starting from directly heated core F_M(T_inj) at t=0 (beta_e=0.125, dT_dir=0.03333)
    trans_open = {}
    T_e0_tr = 0.0625
    W0_tr = 1.5 * T_e0_tr
    dT_tr = 0.03333
    T_inj_tr = T_e0_tr + dT_tr
    W_inj_tr = 1.5 * T_inj_tr
    W_tr, _, dW_tr = fp.build_log_grid(800, 1e-5, 400.0)
    F0_tr = fp.maxwellian_F(W_tr, T_inj_tr)
    F0_tr /= np.sum(F0_tr * dW_tr)
    t_snaps_tr = [0.5, 1.0, 2.0, 4.0, 8.0, 16.0]
    for bg_tr in [0.10, 0.50, 1.00]:
        lam_tr = fp.g_fermi(bg_tr) / 2.2
        W_ss_ex = W_inj_tr / (1.0 - lam_tr)
        td_tr = fp.solve_1d_timedep(
            N_E=800, W_min=1e-5, W_max=400.0, T_e0=T_e0_tr, t_end=16.0, dt=0.02,
            Lambda_func=lambda t, l=lam_tr: l, dT_dir_func=lambda t: dT_tr,
            tau_esc=1.0, closed_box=False, F_init=F0_tr, save_times=t_snaps_tr,
        )
        ss_tr = fp.solve_1d_steady(N_E=800, W_min=1e-5, W_max=400.0, T_e0=T_e0_tr, dT_dir=dT_tr, Lambda=lam_tr)
        rows_tr = []
        for ts in t_snaps_tr:
            Fs = td_tr["snapshots"][round(ts, 6)]
            Wm = float(np.sum(td_tr["W"] * Fs * td_tr["dW"]))
            W_ana = W_ss_ex - (W_ss_ex - W_inj_tr) * np.exp(-(1.0 - lam_tr) * ts)
            dp_t = fp.fit_dual_maxwellian_kappa_pinned(td_tr["W"], td_tr["dW"], Fs, T_M_pin=T_inj_tr, E0=W0_tr)
            dd_t = fp.fit_dual_maxwellian_kappa(td_tr["W"], td_tr["dW"], Fs, E0=W0_tr)
            rows_tr.append({
                "t_over_tau_esc0": ts, "W_mean": Wm, "W_mean_analytic": W_ana,
                "fermi_gain_frac_of_ss_pct": 100.0 * (Wm - W_inj_tr) / max(ss_tr["W_tot"] - W_inj_tr, 1e-30),
                "f_nt_E_pinned_pct": 100.0 * dp_t["f_nt_E_pinned"],
                "f_nt_gain_pinned_pct": 100.0 * dp_t["f_nt_gain_pinned"],
                "f_nt_gain_pinned_fit_pct": 100.0 * dp_t["f_nt_gain_pinned_fit"],
                "f_nt_gain_net_pct": 100.0 * dd_t["f_nt_gain_net_A21"],
            })
        trans_open[f"bg_{bg_tr:.2f}"] = {
            "Bg_B0": bg_tr, "Lambda": lam_tr, "tau_eq_over_tau_esc0": 1.0 / (1.0 - lam_tr),
            "W_ss_exact": W_ss_ex, "snapshots": rows_tr,
        }
    maps["transient_open_sheet"] = trans_open
    return maps


def run_convergence() -> dict:
    """Test 4: Full convergence tables (with one refinement beyond headline!)."""
    conv = {}

    # 4a. 1D steady (collisional + E_par + Fermi: Bg=0.25, beta_e=0.125, dT_dir=0.03333, W_par=0.02, nu_c=0.1)
    lam_c = fp.g_fermi(0.25) / 2.2
    ne_rows = []
    for ne in [200, 400, 800, 1600]:
        s = fp.solve_1d_steady(N_E=ne, W_min=1e-5, W_max=200.0, T_e0=0.0625,
                               dT_dir=0.03333, Lambda=lam_c, W_par=0.02, nu_c=0.1)
        dd = fp.fit_dual_maxwellian_kappa(s["W"], s["dW"], s["F"], E0=0.09375)
        dm = fp.core_maxwellian_excess(s["W"], s["dW"], s["F"], E0=0.09375)
        ne_rows.append({
            "N_E": ne, "W_tot": s["W_tot"],
            "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
            "f_nt_E_Mtail_pct": 100.0 * dm["f_nt_E_Mtail"],
            "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
            "kappa": dd["kappa"], "energy_err": s["energy_err"], "particle_err": s["particle_err"],
        })
    conv["steady_1d_NE"] = ne_rows

    wmax_rows = []
    for wmax in [30.0, 100.0, 200.0, 600.0]:
        s = fp.solve_1d_steady(N_E=800, W_min=1e-5, W_max=wmax, T_e0=0.0625,
                               dT_dir=0.03333, Lambda=lam_c, W_par=0.02, nu_c=0.1)
        dd = fp.fit_dual_maxwellian_kappa(s["W"], s["dW"], s["F"], E0=0.09375)
        wmax_rows.append({
            "W_max": wmax, "W_tot": s["W_tot"],
            "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
            "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
            "top_bin_E_frac": s["top_bin_energy_frac"], "energy_err": s["energy_err"],
        })
    conv["steady_1d_Wmax"] = wmax_rows

    # 4a-bis. Convergence of headline firehose-capped gain partition (N_E = 400, 800, 1600)
    pm_conv_rows = []
    dT_dir_pm = 0.03333
    for bg in [0.0, 1.5]:
        for be in [0.005, 0.125, 0.30, 1.0, 3.0]:
            Te0 = 0.5 * be
            W0_p = 1.5 * Te0
            T_inj_p = Te0 + dT_dir_pm
            W_inj_p = W0_p + 1.5 * dT_dir_pm
            dW_cap_p = 0.25 * (1.0 + bg * bg)
            lam_eff_p = min(fp.g_fermi(bg) / 2.2, dW_cap_p / (W_inj_p + dW_cap_p))
            for ne in [400, 800, 1600]:
                sp = fp.solve_1d_steady(
                    N_E=ne, W_min=1e-5 * min(1.0, Te0 / 0.0625), W_max=max(400.0, 800.0 * Te0),
                    T_e0=Te0, dT_dir=dT_dir_pm, Lambda=lam_eff_p,
                )
                dpp = fp.fit_dual_maxwellian_kappa_pinned(sp["W"], sp["dW"], sp["F"], T_M_pin=T_inj_p, E0=W0_p)
                ddp = fp.fit_dual_maxwellian_kappa(sp["W"], sp["dW"], sp["F"], E0=W0_p)
                pm_conv_rows.append({
                    "Bg_B0": bg, "beta_e": be, "N_E": ne,
                    "dW_tot": sp["W_tot"] - W0_p,
                    "f_nt_E_pinned_pct": 100.0 * dpp["f_nt_E_pinned"],
                    "f_nt_gain_pinned_pct": 100.0 * dpp["f_nt_gain_pinned"],
                    "f_nt_gain_pinned_fit_pct": 100.0 * dpp["f_nt_gain_pinned_fit"],
                    "f_nt_gain_net_pct": 100.0 * ddp["f_nt_gain_net_A21"],
                    "energy_err": sp["energy_err"],
                })
    conv["phase_map_gain_NE"] = pm_conv_rows

    # 4a-ter. Exact continuum error separation: zero-flux BC offset vs 1st-order upwind error
    err_sep_rows = []
    for bg in [0.0, 1.5]:
        for be in [0.005, 0.125, 0.30, 1.0, 3.0]:
            Te0 = 0.5 * be
            W0_p = 1.5 * Te0
            T_inj_p = Te0 + dT_dir_pm
            W_inj_p = W0_p + 1.5 * dT_dir_pm
            dW_cap_p = 0.25 * (1.0 + bg * bg)
            lam_eff_p = min(fp.g_fermi(bg) / 2.2, dW_cap_p / (W_inj_p + dW_cap_p))
            wmin_p = 1e-5 * min(1.0, Te0 / 0.0625)
            wmax_p = max(400.0, 800.0 * Te0)
            s_zf = fp.solve_1d_steady(N_E=800, W_min=wmin_p, W_max=wmax_p, T_e0=Te0, dT_dir=dT_dir_pm, Lambda=lam_eff_p, inflow_bc=False)
            s_in8 = fp.solve_1d_steady(N_E=800, W_min=wmin_p, W_max=wmax_p, T_e0=Te0, dT_dir=dT_dir_pm, Lambda=lam_eff_p, inflow_bc=True)
            s_in16 = fp.solve_1d_steady(N_E=1600, W_min=wmin_p, W_max=wmax_p, T_e0=Te0, dT_dir=dT_dir_pm, Lambda=lam_eff_p, inflow_bc=True)
            F_ex_p = fp.exact_pure_fermi_F(s_zf["W"], T_inj_p, lam_eff_p)
            dp_zf = fp.fit_dual_maxwellian_kappa_pinned(s_zf["W"], s_zf["dW"], s_zf["F"], T_M_pin=T_inj_p, E0=W0_p)
            dp_in8 = fp.fit_dual_maxwellian_kappa_pinned(s_in8["W"], s_in8["dW"], s_in8["F"], T_M_pin=T_inj_p, E0=W0_p)
            dp_in16 = fp.fit_dual_maxwellian_kappa_pinned(s_in16["W"], s_in16["dW"], s_in16["F"], T_M_pin=T_inj_p, E0=W0_p)
            dp_ex = fp.fit_dual_maxwellian_kappa_pinned(s_zf["W"], s_zf["dW"], F_ex_p, T_M_pin=T_inj_p, E0=W0_p)
            g_zf = 100.0 * dp_zf["f_nt_gain_pinned"]
            g_in8 = 100.0 * dp_in8["f_nt_gain_pinned"]
            g_in16 = 100.0 * dp_in16["f_nt_gain_pinned"]
            g_ex = 100.0 * dp_ex["f_nt_gain_pinned"]
            err_sep_rows.append({
                "Bg_B0": bg, "beta_e": be,
                "zf800_gain_pct": g_zf, "inflow800_gain_pct": g_in8,
                "inflow1600_gain_pct": g_in16, "exact_continuum_gain_pct": g_ex,
                "exact_continuum_gain_fit_pct": 100.0 * dp_ex["f_nt_gain_pinned_fit"],
                "exact_continuum_E_pct": 100.0 * dp_ex["f_nt_E_pinned"],
                "BC_offset_pp": g_zf - g_in8,
                "upwind_err_NE800_pp": g_in8 - g_ex,
                "upwind_err_NE1600_pp": g_in16 - g_ex,
                "inflow800_energy_err": s_in8["energy_err"],
            })
    conv["exact_continuum_error_separation"] = err_sep_rows

    # 4b. Hardest tail pure-Fermi (Bg=0.10, Lambda=0.4456, p=3.244, nu_c=0) vs exact analytical!
    lam_h = fp.g_fermi(0.10) / 2.2
    W_ex_h = 0.09375 / (1.0 - lam_h)
    hard_rows = []
    for ne, wmax in [(400, 200.0), (800, 400.0), (1200, 400.0), (1600, 800.0), (2400, 1600.0)]:
        s = fp.solve_1d_steady(N_E=ne, W_min=1e-5, W_max=wmax, T_e0=0.0625, Lambda=lam_h)
        F_ex = fp.exact_pure_fermi_F(s["W"], 0.0625, lam_h)
        L1 = float(np.sum(np.abs(s["F"] - F_ex) * s["dW"]))
        p_num = fp.measure_power_law_index(s["W"], s["F"], 1.0, 20.0)
        hard_rows.append({
            "N_E": ne, "W_max": wmax, "W_tot": s["W_tot"], "W_exact": W_ex_h,
            "W_rel_err": abs(s["W_tot"] - W_ex_h) / W_ex_h,
            "p_num": p_num, "p_exact": 1.0 + 1.0 / lam_h,
            "L1_err": L1, "top_bin_E_frac": s["top_bin_energy_frac"],
        })
    conv["pure_fermi_hard_Bg0p1"] = hard_rows

    # 4c. 1D time-dependent (Da+26 transition, t_end=17.0) dt and N_E convergence
    def da_lam(t):
        if t < 4.5: return 0.0
        bg = 0.70 - 0.5 * (0.70 - 0.16) * (1.0 + np.tanh((t - 14.5) / 0.5))
        return 0.095 * fp.g_fermi(bg)

    dt_rows = []
    for dt in [0.10, 0.05, 0.02, 0.01]:
        td = fp.solve_1d_timedep(N_E=800, W_min=1e-5, W_max=100.0, T_e0=0.03125,
                                 t_end=17.0, dt=dt, Lambda_func=da_lam, closed_box=True)
        dd = fp.fit_dual_maxwellian_kappa(td["W"], td["dW"], td["F"], E0=1.5 * 0.03125)
        tf = fp.threshold_fractions(td["W"], td["dW"], td["F"], td["W_end"], mult=3.0)
        dt_rows.append({
            "dt": dt, "W_end": td["W_end"], "Te_end": (2.0 / 3.0) * td["W_end"],
            "f_n_gt3Wlate": tf["f_n_gt_cut"],
            "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
            "energy_err": td["energy_err"],
        })
    conv["timedep_1d_dt"] = dt_rows

    td_ne_rows = []
    for ne in [200, 400, 800, 1600]:
        td = fp.solve_1d_timedep(N_E=ne, W_min=1e-5, W_max=100.0, T_e0=0.03125,
                                 t_end=17.0, dt=0.02, Lambda_func=da_lam, closed_box=True)
        dd = fp.fit_dual_maxwellian_kappa(td["W"], td["dW"], td["F"], E0=1.5 * 0.03125)
        tf = fp.threshold_fractions(td["W"], td["dW"], td["F"], td["W_end"], mult=3.0)
        td_ne_rows.append({
            "N_E": ne, "W_end": td["W_end"], "Te_end": (2.0 / 3.0) * td["W_end"],
            "f_n_gt3Wlate": tf["f_n_gt_cut"],
            "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
            "energy_err": td["energy_err"],
        })
    conv["timedep_1d_NE"] = td_ne_rows

    # 4d. 2D pitch-angle convergence (N_E, N_mu) and W_max (with one refinement beyond headline)
    g2d_rows = []
    for ne, nmu in [(80, 16), (160, 32), (240, 48), (320, 64)]:
        s2 = fp.solve_2d_steady(N_E=ne, N_mu=nmu, W_min=1e-4, W_max=200.0, T_e0=0.0625,
                                dT_dir=0.03333, Lambda=lam_c, Lambda_bet=-0.05, nu_sc=5.0)
        dd = fp.fit_dual_maxwellian_kappa(s2["W"], s2["dW"], s2["F"], E0=0.09375)
        p_f = fp.measure_power_law_index(s2["W"], s2["F"], 1.5, 20.0)
        g2d_rows.append({
            "N_E": ne, "N_mu": nmu, "W_tot": s2["W_tot"],
            "Tpar_over_Tperp": s2["Tpar_over_Tperp"], "p_num": p_f,
            "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
            "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
            "particle_err": s2["particle_err"], "energy_err": s2["energy_err"],
            "top_bin_E_frac": s2["top_bin_energy_frac"],
        })
    conv["steady_2d_grid"] = g2d_rows

    wmax2d_rows = []
    for wmax in [40.0, 100.0, 200.0, 400.0]:
        s2 = fp.solve_2d_steady(N_E=240, N_mu=48, W_min=1e-4, W_max=wmax, T_e0=0.0625,
                                dT_dir=0.03333, Lambda=lam_c, Lambda_bet=-0.05, nu_sc=5.0)
        dd = fp.fit_dual_maxwellian_kappa(s2["W"], s2["dW"], s2["F"], E0=0.09375)
        wmax2d_rows.append({
            "W_max": wmax, "W_tot": s2["W_tot"],
            "Tpar_over_Tperp": s2["Tpar_over_Tperp"],
            "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
            "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
            "energy_err": s2["energy_err"],
            "top_bin_E_frac": s2["top_bin_energy_frac"],
        })
    conv["steady_2d_Wmax"] = wmax2d_rows

    # 4e. Post-release Coulomb thermalization convergence (dt, N_E, & 2nd-order Crank-Nicolson)
    from scipy import sparse as _sp
    from scipy.sparse.linalg import factorized as _factorized
    Te0_p = 0.0625; W0_p = 1.5 * Te0_p; dT_p = 0.03333; Tinj_p = Te0_p + dT_p
    lam_p = fp.g_fermi(0.10) / 2.2
    src800_p = fp.solve_1d_steady(N_E=800, W_min=1e-5, W_max=400.0, T_e0=Te0_p, dT_dir=dT_p, Lambda=lam_p)
    dW_src_p = src800_p["W_tot"] - W0_p
    pr_conv_rows = []
    for dt_p in [0.20, 0.05, 0.0125]:
        td_p = fp.solve_1d_timedep(
            N_E=800, W_min=1e-5, W_max=400.0, T_e0=Te0_p, t_end=50.0, dt=dt_p,
            nu_c_func=lambda t: 1.0, T_bg_func=lambda t: Tinj_p,
            closed_box=True, F_init=src800_p["F"], save_times=[10.0, 50.0],
        )
        row_p = {"scheme": "BE", "N_E": 800, "dt": dt_p, "energy_err": td_p["energy_err"]}
        for ts in [10.0, 50.0]:
            Fs = td_p["snapshots"][round(ts, 6)]
            Wm = float(np.sum(td_p["W"] * Fs * td_p["dW"]))
            dp = fp.fit_dual_maxwellian_kappa_pinned(td_p["W"], td_p["dW"], Fs, T_M_pin=Tinj_p, E0=W0_p)
            dd = fp.fit_dual_maxwellian_kappa(td_p["W"], td_p["dW"], Fs, E0=W0_p)
            tag = f"t{int(ts)}"
            row_p[f"coll_{tag}_pct"] = 100.0 * (src800_p["W_tot"] - Wm) / dW_src_p
            row_p[f"tail_{tag}_pct"] = 100.0 * (dp["E_nt_pinned"] - dp["N_nt_pinned"] * W0_p) / dW_src_p
            row_p[f"freeG_{tag}_pct"] = 100.0 * dd["f_nt_gain_net_A21"]
        pr_conv_rows.append(row_p)
    # Independent 2nd-order Crank-Nicolson time stepping at N_E=800, dt=0.05
    Wp, ep, dWp = src800_p["W"], src800_p["edges"], src800_p["dW"]
    Mp, _, _ = fp._build_1d_flux_matrix(Wp, ep, dWp, 0.0, 0.0, 1.0, Tinj_p, np.full(800, 1e300))
    Ip = _sp.eye(800, format="csc")
    solve_cn = _factorized((Ip + 0.025 * Mp).tocsc())
    R_cn = (Ip - 0.025 * Mp).tocsc()
    F_cn = src800_p["F"].copy()
    cn_sn = {}
    for k_cn in range(1, 1001):
        F_cn = solve_cn(R_cn @ F_cn)
        tc = round(k_cn * 0.05, 6)
        if tc in (10.0, 50.0):
            cn_sn[tc] = F_cn.copy()
    row_cn = {"scheme": "CN", "N_E": 800, "dt": 0.05, "energy_err": abs(float(np.sum(F_cn * dWp)) - 1.0)}
    for ts in [10.0, 50.0]:
        Fs = cn_sn[ts]
        Wm = float(np.sum(Wp * Fs * dWp))
        dp = fp.fit_dual_maxwellian_kappa_pinned(Wp, dWp, Fs, T_M_pin=Tinj_p, E0=W0_p)
        dd = fp.fit_dual_maxwellian_kappa(Wp, dWp, Fs, E0=W0_p)
        tag = f"t{int(ts)}"
        row_cn[f"coll_{tag}_pct"] = 100.0 * (src800_p["W_tot"] - Wm) / dW_src_p
        row_cn[f"tail_{tag}_pct"] = 100.0 * (dp["E_nt_pinned"] - dp["N_nt_pinned"] * W0_p) / dW_src_p
        row_cn[f"freeG_{tag}_pct"] = 100.0 * dd["f_nt_gain_net_A21"]
    pr_conv_rows.append(row_cn)
    for ne_p in [400, 1600]:
        src_n = fp.solve_1d_steady(N_E=ne_p, W_min=1e-5, W_max=400.0, T_e0=Te0_p, dT_dir=dT_p, Lambda=lam_p)
        dW_n = src_n["W_tot"] - W0_p
        td_n = fp.solve_1d_timedep(
            N_E=ne_p, W_min=1e-5, W_max=400.0, T_e0=Te0_p, t_end=50.0, dt=0.05,
            nu_c_func=lambda t: 1.0, T_bg_func=lambda t: Tinj_p,
            closed_box=True, F_init=src_n["F"], save_times=[10.0, 50.0],
        )
        row_n = {"scheme": "BE", "N_E": ne_p, "dt": 0.05, "energy_err": td_n["energy_err"]}
        for ts in [10.0, 50.0]:
            Fs = td_n["snapshots"][round(ts, 6)]
            Wm = float(np.sum(td_n["W"] * Fs * td_n["dW"]))
            dp = fp.fit_dual_maxwellian_kappa_pinned(td_n["W"], td_n["dW"], Fs, T_M_pin=Tinj_p, E0=W0_p)
            dd = fp.fit_dual_maxwellian_kappa(td_n["W"], td_n["dW"], Fs, E0=W0_p)
            tag = f"t{int(ts)}"
            row_n[f"coll_{tag}_pct"] = 100.0 * (src_n["W_tot"] - Wm) / dW_n
            row_n[f"tail_{tag}_pct"] = 100.0 * (dp["E_nt_pinned"] - dp["N_nt_pinned"] * W0_p) / dW_n
            row_n[f"freeG_{tag}_pct"] = 100.0 * dd["f_nt_gain_net_A21"]
        pr_conv_rows.append(row_n)
    conv["post_release_thermalization_conv"] = pr_conv_rows

    return conv


def main():
    t0 = time.time()
    print("[1/4] Analytical & conservation checks...")
    ana = run_analytical_checks()
    print(f"  done in {time.time()-t0:.1f}s")

    t1 = time.time()
    print("[2/4] Benchmarks against Arnold+21, Da+26, PIC/obs...")
    bm = run_benchmarks()
    print(f"  done in {time.time()-t1:.1f}s")

    t2 = time.time()
    print("[3/4] Phase maps, dual-definition sensitivity, Coulomb thermalization, 2D...")
    pm = run_phase_maps()
    print(f"  done in {time.time()-t2:.1f}s")

    t3 = time.time()
    print("[4/4] Convergence tables (with +1 refinement beyond headline)...")
    cv = run_convergence()
    print(f"  done in {time.time()-t3:.1f}s")

    out = {
        "meta": {
            "problem_id": "PC-007892",
            "runtime_s": time.time() - t0,
            "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS"),
        },
        "analytical_checks": ana,
        "benchmarks": bm,
        "phase_maps": pm,
        "convergence": cv,
    }
    path = os.path.join(OUT_DIR, "results.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)

    print(f"Saved {path} ({os.path.getsize(path)/1024:.1f} KB) in {time.time()-t0:.1f}s total")

    # Quick summary print
    print("\n--- ANALYTICAL CHECKS ---")
    for r in ana["pure_fermi"]:
        print(f"  Fermi L={r['Lambda']:.2f}: p={r['p_num']:.3f} (ex {r['p_exact']:.3f}), W_err={r['W_rel_err']:.2e}, L1={r['L1_spec_err']:.2e}, e_err={r['energy_err']:.2e}")
    for r in ana["fermi_epar_and_strong_Bg"]:
        print(f"  F+Epar L={r['Lambda']:.2f}, Wp={r['W_par']:.2f}: W_err={r['W_rel_err']:.2e}, L1={r['L1_spec_err']:.2e}, e_err={r['energy_err']:.2e}")
    print(f"  Coulomb eq: L1={ana['coulomb_equilibrium']['L1_err_vs_Maxwellian']:.2e}, e_err={ana['coulomb_equilibrium']['energy_err']:.2e}")
    print(f"  Coulomb relax: e_err={ana['coulomb_relaxation_conservation']['energy_err']:.2e}, p_err={ana['coulomb_relaxation_conservation']['particle_err']:.2e}")
    print("  2D bridge (L=0.20, p_aniso=2.667, p_iso=6.000):")
    for r in ana["bridge_2d_aniso_to_iso"]:
        print(f"    nu_sc={r['nu_sc']:5.1f}: p={r['p_num']:.3f}, W={r['W_tot']:.4f}, Tp/Tpr={r['Tpar_over_Tperp']:.2f}, fnt={100*r['f_nt_E_A21']:.1f}%, L1a={r['L1_vs_aniso_exact']}, L1i={r['L1_vs_iso_exact']}")

    print("\n--- ARNOLD+21 BENCHMARK ---")
    print("  RMSE:", bm["arnold2021_rmse"])
    for r in bm["arnold2021_comparison"]:
        print(f"  Bg={r['Bg_B0']:.2f}: dp A21={r['A21_delta_p']:.2f} vs th={r['model_th_delta_p']:.2f} | "
              f"W A21={r['A21_W_tot']:.3f} vs th={r['model_th_W_tot']:.3f}/dp={r['model_dp_W_tot']:.3f} | "
              f"fnt A21={r['A21_E_nt_pct']:5.1f}% vs th={r['model_th_f_nt_E_A21_pct']:5.1f}%/dp={r['model_dp_f_nt_E_A21_pct']:5.1f}% | "
              f"gain_net={r['model_th_f_nt_gain_net_pct']:5.1f}% | 1k={r['single_kappa_renorm_pct']:5.1f}%")

    print("\n--- DA+26 BENCHMARK ---")
    print(f"  Maxw init >3W_late={bm['da2026_comparison']['maxwellian_init_frac_gt_3Wlate']:.5f} vs >3T_late={bm['da2026_comparison']['maxwellian_init_frac_gt_3Tlate']:.5f}")
    for lbl, d in bm["da2026_comparison"]["runs"].items():
        print(f"  [{lbl}] (e_err={d.get('energy_err', '2-zone')}):")
        for r in d["snapshots"]:
            fn3 = r.get("f_n_gt3Wlate", r.get("f_n_gt3Wlate_sim", 0.0))
            fnt_p = r.get("f_nt_E_pinned_pct", 0.0)
            fnt_e = r.get("f_nt_E_over_T0_pct", 0.0)
            print(f"    t={r['t']:4.1f} bg={r['Bg_Bx']:.2f}: Te={r['Te']:.4f} ({r['Te_over_Te0']:.2f}x), fn>3W={fn3:.4f}, fnt_A21={r['f_nt_E_A21_pct']:5.1f}%, pin={fnt_p:5.1f}%, exc={fnt_e:5.1f}%")

    print("\n--- FIREHOSE-CAPPED GAIN PARTITION (bg=0.0, 0.5, 1.5) ---")
    for r in pm["beta_bg_firehose_steady"]:
        if r["Bg_B0"] in (0.0, 0.5, 1.5):
            tag = "CAP" if r["firehose_active"] else "geo"
            print(f"  bg={r['Bg_B0']:3.1f} beta={r['beta_e']:5.3f} [{tag}]: dW={r['dW_tot']:.4f}, p={r['p_eff']:5.2f}, "
                  f"pin_gain={r['f_nt_gain_pinned_pct']:5.1f}% (fit {r['f_nt_gain_pinned_fit_pct']:5.1f}%), "
                  f"free_gain={r['f_nt_gain_net_pct']:5.1f}%, pin_E={r['f_nt_E_pinned_pct']:5.1f}%")

    print("\n--- POST-RELEASE THERMALIZATION (Bg=0.10 source) ---")
    for r in pm["post_release_thermalization"]["snapshots"]:
        print(f"  nu_c*t={r['nu_c_t_prop']:5.1f}: coll_heat={r['coll_heat_share_of_src_gain_pct']:5.1f}%, direct_heat={r['direct_heat_share_of_src_gain_pct']:5.1f}%, "
              f"tail_gain_of_src={r['remaining_tail_gain_pinned_of_src_gain_pct']:5.1f}%, exc_rem={r['remaining_f_nt_E_over_Tinj_pct']:5.1f}%, A21_fit={r['remaining_f_nt_E_A21_pct']:5.1f}%")


if __name__ == "__main__":
    main()

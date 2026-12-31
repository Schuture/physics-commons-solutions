"""Master reproducible driver for PC-001774:
Joint temperature and ionization shot noise from discrete Cosmic Dawn X-ray sources.

Produces:
  - results_limits.json
  - results_theory.json, results_theory.npz
  - results_validation.json
  - fig1_spectra_and_rTx.png
  - fig2_duty_cycle_and_limits.png
  - fig3_sim_validation_and_convergence.png
  - fig4_breakdown_regime.png

Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 submission/run_all.py
"""
from __future__ import annotations

import json
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numba import njit, prange
from scipy.linalg import expm

from atomic_cosmo import (
    C_LIGHT,
    EV_TO_ERG,
    E_TH_HI,
    MPC_TO_CM,
    MYR_TO_S,
    Cosmology,
    XRaySpectrum,
    alpha_B_hui_gnedin,
    deposition_fractions_svs,
    eval_W_exact_zem,
    he_collisional_rates_cen,
    hi_collisional_rates_cen,
    integrate_unheated_background,
    sigma_hei_verner,
    sigma_hi_verner,
)
from propagator import (
    CosmicDawnModel,
    analytic_yukawa_telegraph_pk,
    filon_j0_integral,
    source_time_correlator,
)
from simulations import (
    _build_k_grid_unique,
    measure_power_spectra_3d,
    precompute_shell_kernels_k,
    rk4_step_grid,
    run_direct_realspace_simulation,
    run_fft_shell_simulation,
    sdirk2_step_grid,
)


def section(name: str) -> None:
    print(f"\n{'='*72}\n[{time.strftime('%H:%M:%S')}] {name}\n{'='*72}", flush=True)


def run_limits_and_consistency(cosmo: Cosmology, T35: float, x35: float) -> dict:
    section("1. Analytic limits & internal consistency checks")
    out: dict = {}

    # 1a. Cosmology & atomic physics sanity (including Cen 1992 H I & He collisional derivatives)
    aB_1e4, daB = alpha_B_hui_gnedin(1.0e4)
    eps = 1.0e-4
    aB_p, _ = alpha_B_hui_gnedin(1.0e4 + eps)
    aB_m, _ = alpha_B_hui_gnedin(1.0e4 - eps)
    lx_15, dlx_15, kc_15, dkc_15 = hi_collisional_rates_cen(1.5e4)
    lxp, _, kcp, _ = hi_collisional_rates_cen(1.5e4 + 1.0)
    lxm, _, kcm, _ = hi_collisional_rates_cen(1.5e4 - 1.0)
    fh, fi, dfh, dfi = deposition_fractions_svs(1.0e-3)
    fhp, fip, _, _ = deposition_fractions_svs(1.0e-3 + 1.0e-8)
    fhm, fim, _, _ = deposition_fractions_svs(1.0e-3 - 1.0e-8)
    unh = integrate_unheated_background(cosmo)
    out["cosmo_atomic"] = {
        "H0_km_s_Mpc": float(cosmo.H0 * MPC_TO_CM / 1.0e5),
        "f_He": float(cosmo.f_he),
        "n_H0_cm3": float(cosmo.n_h0),
        "z_of_t_inv_err": float(abs(cosmo.z_of_t(cosmo.t_of_z(20.0)) - 20.0)),
        "z_of_chi_inv_err": float(abs(cosmo.z_of_chi(cosmo.chi_of_z(20.0)) - 20.0)),
        "alpha_B_1e4K_cm3s": float(aB_1e4),
        "alpha_B_deriv_rel_err": float(abs(daB - (aB_p - aB_m) / (2 * eps)) / abs(daB)),
        "cen_lam_ex_15000K_erg_cm3_s": float(lx_15),
        "cen_k_ci_15000K_cm3_s": float(kc_15),
        "cen_dlam_ex_rel_err": float(abs(dlx_15 - (lxp - lxm) / 2.0) / abs(dlx_15)),
        "cen_dk_ci_rel_err": float(abs(dkc_15 - (kcp - kcm) / 2.0) / abs(dkc_15)),
        "svs_dfh_rel_err": float(abs(dfh - (fhp - fhm) / 2e-8) / abs(dfh)),
        "svs_dfi_rel_err": float(abs(dfi - (fip - fim) / 2e-8) / abs(dfi)),
        "unheated_z35": [float(v) for v in unh.sol(35.0)],
        "unheated_z20": [float(v) for v in unh.sol(20.0)],
        "unheated_z12": [float(v) for v in unh.sol(12.0)],
    }

    # 1b. Jacobian finite-diff (including local neutral-gas depletion), semigroup, and integrating-factor exact match
    spec = XRaySpectrum(E_min=200.0, E_max=3000.0, alpha_x=1.5, n_E=64)
    mod = CosmicDawnModel(
        cosmo, spec, z_on=35.0, z_min=10.0, T_k_init=T35, x_e_init=x35,
        n_tot_cMpc3=1.0e-3, L_mean_erg_s=1.0e41, f_d=1.0, r_min_cMpc=0.0,
        depletion_mode="coionized", n_z_table=160, n_t_int=120,
    )
    t15 = float(cosmo.t_of_z(15.0))
    Tb, xb = mod.bg_sol.sol(t15)
    epH15, prH15 = float(mod._eps_pe_HI_of_z(15.0)), float(mod._nprim_HI_of_z(15.0))
    epHe15, prHe15 = float(mod._eps_pe_He_of_z(15.0)), float(mod._nprim_He_of_z(15.0))
    ep, np_ = mod.absorbed_rates_from_rad(xb, epH15, prH15, epHe15, prHe15)
    A, B = mod.jacobian_AB(t15, Tb, xb, ep, np_)
    A_fd = np.zeros((2, 2))
    B_fd = np.zeros((2, 2))
    for j, d in enumerate([1e-4 * Tb, 1e-5 * xb]):
        yp = [Tb + (d if j == 0 else 0.0), xb + (d if j == 1 else 0.0)]
        ym = [Tb - (d if j == 0 else 0.0), xb - (d if j == 1 else 0.0)]
        A_fd[:, j] = (
            np.array(mod.rhs_full_rad(t15, yp[0], yp[1], epH15, prH15, epHe15, prHe15))
            - np.array(mod.rhs_full_rad(t15, ym[0], ym[1], epH15, prH15, epHe15, prHe15))
        ) / (2 * d)
    for j, d in enumerate([1e-5 * ep, 1e-5 * np_]):
        qp = [ep + (d if j == 0 else 0.0), np_ + (d if j == 1 else 0.0)]
        qm = [ep - (d if j == 0 else 0.0), np_ - (d if j == 1 else 0.0)]
        B_fd[:, j] = (np.array(mod.rhs_full(t15, Tb, xb, qp[0], qp[1])) - np.array(mod.rhs_full(t15, Tb, xb, qm[0], qm[1]))) / (2 * d)
    t25, t18, t12 = float(cosmo.t_of_z(25.0)), float(cosmo.t_of_z(18.0)), float(cosmo.t_of_z(12.0))
    G12_25 = mod.propagator(t12, t25)
    Gprod = mod.propagator(t12, t18) @ mod.propagator(t18, t25)
    semigroup_err = float(np.max(np.abs(G12_25 - Gprod) / np.maximum(np.abs(G12_25), 1e-30)))

    # Uncoupled integrating-factor check (no local depletion, no collisional cooling, constant f)
    mod_unc = CosmicDawnModel(
        cosmo, spec, z_on=35.0, z_min=10.0, T_k_init=T35, x_e_init=x35,
        n_tot_cMpc3=1.0e-3, L_mean_erg_s=1.0e41, dep_mode="const", depletion_mode="none",
        include_collisional=False, include_x_feedback_in_A=False,
        include_T_in_alphaB=False, include_mu_term=False,
        n_z_table=160, n_t_int=120,
    )
    G_unc = mod_unc.propagator(t12, t25)
    ts = np.linspace(t25, t12, 1000)
    zs = cosmo.z_of_t(ts)
    xbs = mod_unc.bg_sol.sol(ts)[1]
    Tbs = mod_unc.bg_sol.sol(ts)[0]
    gC_int = np.trapezoid(cosmo.gamma_compton(zs, xbs), ts)
    G_TT_ana = ((1.0 + 12.0) / (1.0 + 25.0)) ** 2 * np.exp(-gC_int)
    aB_vals, _ = alpha_B_hui_gnedin(Tbs)
    rec_int = np.trapezoid(2.0 * aB_vals * cosmo.n_h(zs) * xbs, ts)
    G_xx_ana = np.exp(-rec_int)
    out["propagator_checks"] = {
        "jacobian_A_rel_err": float(np.max(np.abs(A - A_fd) / np.maximum(np.abs(A), 1e-30))),
        "jacobian_B_rel_err": float(np.max(np.abs(B - B_fd) / np.maximum(np.abs(B), 1e-30))),
        "semigroup_rel_err": semigroup_err,
        "uncoupled_GTT_rel_err": float(abs(G_unc[0, 0] - G_TT_ana) / G_TT_ana),
        "uncoupled_Gxx_rel_err": float(abs(G_unc[1, 1] - G_xx_ana) / G_xx_ana),
        "uncoupled_GxT_abs": float(abs(G_unc[1, 0])),
    }

    # 1c. Linearized propagator vs nonlinear ODE perturbation (holding mean optical depth fixed)
    # Test BOTH fiducial z=15 (x_e=1.75e-3) AND high-x_e z=12 (x_e=0.44) for coionized & hi_only!
    from scipy.integrate import solve_ivp
    frac_eps = 1.0e-4

    def _check_lin_vs_nl(m_chk, z_chk):
        t_o = float(cosmo.t_of_z(z_chk))
        T_o, x_o = m_chk.bg_sol.sol(t_o)
        # Central FD of A at z_chk
        eH = float(m_chk._eps_pe_HI_of_z(z_chk)); pH = float(m_chk._nprim_HI_of_z(z_chk))
        eHe = float(m_chk._eps_pe_He_of_z(z_chk)); pHe = float(m_chk._nprim_He_of_z(z_chk))
        ep_o, pr_o = m_chk.absorbed_rates_from_rad(x_o, eH, pH, eHe, pHe)
        A_o, _ = m_chk.jacobian_AB(t_o, T_o, x_o, ep_o, pr_o)
        A_o_fd = np.zeros((2, 2))
        dT_c, dx_c = 1e-5 * T_o, 1e-6 * x_o
        A_o_fd[:, 0] = (np.array(m_chk.rhs_full_rad(t_o, T_o + dT_c, x_o, eH, pH, eHe, pHe)) - np.array(m_chk.rhs_full_rad(t_o, T_o - dT_c, x_o, eH, pH, eHe, pHe))) / (2 * dT_c)
        A_o_fd[:, 1] = (np.array(m_chk.rhs_full_rad(t_o, T_o, x_o + dx_c, eH, pH, eHe, pHe)) - np.array(m_chk.rhs_full_rad(t_o, T_o, x_o - dx_c, eH, pH, eHe, pHe))) / (2 * dx_c)
        A_err = float(np.max(np.abs(A_o - A_o_fd) / np.maximum(np.abs(A_o), 1e-30)))

        def rhs_pert(t, y):
            z = float(cosmo.z_of_t(t))
            T = max(y[0], 1e-2); x = np.clip(y[1], 1e-12, 1.0 - 1e-12)
            return list(m_chk.rhs_full_rad(
                t, T, x,
                float(m_chk._eps_pe_HI_of_z(z)) * (1.0 + frac_eps),
                float(m_chk._nprim_HI_of_z(z)) * (1.0 + frac_eps),
                float(m_chk._eps_pe_He_of_z(z)) * (1.0 + frac_eps),
                float(m_chk._nprim_He_of_z(z)) * (1.0 + frac_eps),
            ))
        sol_p = solve_ivp(rhs_pert, (m_chk.t_on, m_chk.t_end), [m_chk.T_k_init, m_chk.x_e_init], method="Radau", rtol=1e-10, atol=[1e-9, 1e-13], dense_output=True)
        dT_nl_c = float(sol_p.sol(t_o)[0] - T_o)
        dx_nl_c = float(sol_p.sol(t_o)[1] - x_o)
        s_g = np.unique(np.concatenate((
            np.linspace(0.0, t_o - m_chk.t_on, 600),
            np.geomspace(1e-6 * (t_o - m_chk.t_on), t_o - m_chk.t_on, 400),
        )))
        ts_p = t_o - s_g[::-1]
        zs_p = cosmo.z_of_t(ts_p)
        lin_vec = np.zeros((len(ts_p), 2))
        for i, tp in enumerate(ts_p):
            Tb_i, xb_i = m_chk.bg_sol.sol(tp)
            ep_i, pr_i = m_chk.absorbed_rates_from_rad(
                xb_i, float(m_chk._eps_pe_HI_of_z(zs_p[i])), float(m_chk._nprim_HI_of_z(zs_p[i])),
                float(m_chk._eps_pe_He_of_z(zs_p[i])), float(m_chk._nprim_He_of_z(zs_p[i])),
            )
            _, B_i = m_chk.jacobian_AB(tp, Tb_i, xb_i, ep_i, pr_i)
            lin_vec[i] = m_chk.propagator(t_o, tp) @ (B_i @ np.array([frac_eps * ep_i, frac_eps * pr_i]))
        dT_lin_c = float(np.trapezoid(lin_vec[:, 0], ts_p))
        dx_lin_c = float(np.trapezoid(lin_vec[:, 1], ts_p))
        return {
            "frac_eps": frac_eps, "z_obs": z_chk, "T_bg": float(T_o), "x_bg": float(x_o),
            "jacobian_A_rel_err": A_err,
            "dT_nl_K": dT_nl_c, "dT_lin_K": dT_lin_c,
            "dT_rel_err": float(abs(dT_lin_c - dT_nl_c) / abs(dT_nl_c)),
            "dx_nl": dx_nl_c, "dx_lin": dx_lin_c,
            "dx_rel_err": float(abs(dx_lin_c - dx_nl_c) / abs(dx_nl_c)),
        }

    out["linear_response_vs_nonlinear_ode"] = _check_lin_vs_nl(mod, 15.0)
    spec_euv_chk = XRaySpectrum(E_min=50.0, E_max=500.0, alpha_x=2.5, n_E=64)
    m_euv_co = CosmicDawnModel(cosmo, spec_euv_chk, z_on=35.0, z_min=11.5, T_k_init=T35, x_e_init=x35,
                               n_tot_cMpc3=1.0e-2, L_mean_erg_s=3.0e42, depletion_mode="coionized", n_z_table=160, n_t_int=120)
    m_euv_hi = CosmicDawnModel(cosmo, spec_euv_chk, z_on=35.0, z_min=11.5, T_k_init=T35, x_e_init=x35,
                               n_tot_cMpc3=1.0e-2, L_mean_erg_s=3.0e42, depletion_mode="hi_only", n_z_table=160, n_t_int=120)
    out["linear_response_high_xe_coionized"] = _check_lin_vs_nl(m_euv_co, 12.0)
    out["linear_response_high_xe_hi_only"] = _check_lin_vs_nl(m_euv_hi, 12.0)

    # Stiff propagator conditioning & direct adjoint vs forward integration check at z=12, x_e=0.42
    t12_c = float(cosmo.t_of_z(12.0))
    t121_c = float(cosmo.t_of_z(12.1))
    t15_c = float(cosmo.t_of_z(15.0))
    t25_c = float(cosmo.t_of_z(25.0))
    phi_sol_12, cond_phi_12 = m_euv_co.solve_fundamental_matrix_phi_diagnostic(t12_c)
    S_m12 = np.diag(m_euv_co._scale); S_i12 = np.diag(1.0 / m_euv_co._scale)
    P_12 = S_m12 @ phi_sol_12.sol(t12_c).reshape(2, 2) @ S_i12
    P_121 = S_m12 @ phi_sol_12.sol(t121_c).reshape(2, 2) @ S_i12
    G_phi_121 = P_12 @ np.linalg.inv(P_121)
    G_adj_121 = m_euv_co.propagator(t12_c, t121_c)
    G_fwd_121 = m_euv_co.propagator_forward_direct(t12_c, t121_c)
    G_adj_15 = m_euv_co.propagator(t12_c, t15_c)
    G_fwd_15 = m_euv_co.propagator_forward_direct(t12_c, t15_c)
    G_adj_25 = m_euv_co.propagator(t12_c, t25_c)
    G_sg_25 = m_euv_co.propagator(t12_c, t15_c) @ m_euv_co.propagator(t15_c, t25_c)
    A12_c, _ = m_euv_co._eval_bg_A_B(t12_c)
    out["stiff_propagator_diagnostics_z12"] = {
        "T_bg_K": float(m_euv_co.bg_sol.sol(t12_c)[0]),
        "x_bg": float(m_euv_co.bg_sol.sol(t12_c)[1]),
        "t_cool_lin_Myr": float(-1.0 / A12_c[0, 0] / MYR_TO_S),
        "legacy_Phi_sc_cond": cond_phi_12,
        "legacy_Phi_rel_err_at_z12p1": float(np.max(np.abs(G_phi_121 - G_fwd_121) / np.maximum(np.abs(G_fwd_121), 1e-30))),
        "adjoint_vs_forward_rel_err_z12p1": float(np.max(np.abs(G_adj_121 - G_fwd_121) / np.maximum(np.abs(G_fwd_121), 1e-30))),
        "adjoint_vs_forward_rel_err_z15": float(np.max(np.abs(G_adj_15 - G_fwd_15) / np.maximum(np.abs(G_fwd_15), 1e-30))),
        "adjoint_semigroup_rel_err_12_15_25": float(np.max(np.abs(G_adj_25 - G_sg_25) / np.maximum(np.abs(G_adj_25), 1e-30))),
    }

    # He line cooling & He I collisional ionization sensitivity check (Cen 1992 + He I 20 eV upper bound)
    m_euv_he = CosmicDawnModel(cosmo, spec_euv_chk, z_on=35.0, z_min=11.5, T_k_init=T35, x_e_init=x35,
                               n_tot_cMpc3=1.0e-1, L_mean_erg_s=3.0e42, f_d=0.1, tau_c_s=10.0 * MYR_TO_S,
                               depletion_mode="coionized", include_collisional=True, include_he_cooling_check=True,
                               n_z_table=160, n_t_int=120)
    m_euv_dc_ref = CosmicDawnModel(cosmo, spec_euv_chk, z_on=35.0, z_min=11.5, T_k_init=T35, x_e_init=x35,
                                   n_tot_cMpc3=1.0e-1, L_mean_erg_s=3.0e42, f_d=0.1, tau_c_s=10.0 * MYR_TO_S,
                                   depletion_mode="coionized", include_collisional=True, include_he_cooling_check=False,
                                   n_z_table=160, n_t_int=120)
    k_he_chk = np.array([0.005, 0.2, 1.0, 10.0])
    r_he_on = m_euv_he.compute_shot_noise_spectra(k_he_chk, z_obs=12.0, n_t_sub=160)
    r_he_off = m_euv_dc_ref.compute_shot_noise_spectra(k_he_chk, z_obs=12.0, n_t_sub=160)
    out["he_line_cooling_sensitivity_z12"] = {
        "T_bg_HI_only_K": r_he_off["T_bg"], "T_bg_HI_plus_He_ub_K": r_he_on["T_bg"],
        "x_bg_HI_only": r_he_off["x_bg"], "x_bg_HI_plus_He_ub": r_he_on["x_bg"],
        "max_rel_diff_T_bg": float(abs(r_he_on["T_bg"] - r_he_off["T_bg"]) / r_he_off["T_bg"]),
        "max_rel_diff_P_TT": float(np.max(np.abs(r_he_on["P_TT"] - r_he_off["P_TT"]) / r_he_off["P_TT"])),
        "max_rel_diff_P_xx": float(np.max(np.abs(r_he_on["P_xx"] - r_he_off["P_xx"]) / r_he_off["P_xx"])),
        "max_abs_diff_r_Tx": float(np.max(np.abs(r_he_on["r_Tx"] - r_he_off["r_Tx"]))),
    }

    # SDIRK2 vs Radau single-cell stiff ODE verification (cold z=15, 300x/3000x rare cores, z=12 x=0.42)
    fh_c, fi_c, _, _ = deposition_fractions_svs(2.0e-4, mode="svs")
    m15_st = CosmicDawnModel(cosmo, spec, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
                             n_tot_cMpc3=1.0, L_mean_erg_s=3.0e38, f_d=1.0, depletion_mode="coionized",
                             n_z_table=120, n_t_int=100)
    sdirk_chk = {}
    for tag, mod_c, z_o, boost, nt_c in [
        ("z15_cold_1x", m15_st, 15.0, 1.0, 24),
        ("z15_rare_300x", m15_st, 15.0, 300.0, 24),
        ("z15_extreme_3000x", m15_st, 15.0, 3000.0, 24),
        ("z12_soft_xe042", m_euv_co, 12.0, 1.0, 48),
    ]:
        t_o = float(cosmo.t_of_z(z_o))
        tg = np.linspace(mod_c.t_on, t_o, nt_c)
        zg = cosmo.z_of_t(tg)
        Hg = cosmo.H(zg); nHg = cosmo.n_h(zg); Tgg = cosmo.t_cmb(zg)
        pCg = np.array([cosmo.gamma_compton(float(zv), 1.0) * (2.0 + cosmo.f_he) for zv in zg])
        T_arr = np.array([T35]); x_arr = np.array([x35]); dum = np.zeros(1)
        Tr, xr = T35, x35
        from atomic_cosmo import K_BOLTZ
        for n in range(1, nt_c):
            zn = float(zg[n])
            e_tot = boost * (float(mod_c._eps_pe_HI_of_z(zn)) + float(mod_c._eps_pe_He_of_z(zn)))
            p_tot = boost * (float(mod_c._nprim_HI_of_z(zn)) + float(mod_c._nprim_He_of_z(zn)))
            dt_s = float(tg[n] - tg[n - 1])
            sdirk2_step_grid(
                T_arr, x_arr, np.array([e_tot]), np.array([p_tot]), dum, dum, 2,
                float(tg[n - 1]), dt_s, 2, float(zg[n - 1]), float(zg[n]),
                float(Hg[n - 1]), float(Hg[n]), float(nHg[n - 1]), float(nHg[n]),
                float(Tgg[n - 1]), float(Tgg[n]), float(pCg[n - 1]), float(pCg[n]),
                float(cosmo.f_he), False, float(fh_c), float(fi_c), True, True, True, True,
            )
            def _rhs_cell(t, y, t0_=tg[n-1], dt_=dt_s, H0_=Hg[n-1], H1_=Hg[n], n0_=nHg[n-1], n1_=nHg[n],
                          T0_=Tgg[n-1], T1_=Tgg[n], p0_=pCg[n-1], p1_=pCg[n], et_=e_tot, pt_=p_tot):
                u = (t - t0_) / dt_
                Hz_u = H0_ + u * (H1_ - H0_); nH_u = n0_ + u * (n1_ - n0_)
                Tg_u = T0_ + u * (T1_ - T0_); pC_u = p0_ + u * (p1_ - p0_)
                Tv = max(y[0], 1e-2); xv = np.clip(y[1], 1e-12, 1.0 - 1e-12)
                epv = (1.0 - xv) * et_; prv = (1.0 - xv) * pt_
                fhv, fiv, _, _ = deposition_fractions_svs(xv)
                aBv, _ = alpha_B_hui_gnedin(Tv)
                lxv, _, kcv, _ = hi_collisional_rates_cen(Tv)
                EH = E_TH_HI * EV_TO_ERG
                dxv = prv + fiv / (nH_u * EH) * epv + kcv * nH_u * xv * (1.0 - xv) - aBv * nH_u * xv * xv
                mu = 1.0 / (1.0 + cosmo.f_he + xv)
                dTv = -2.0 * Hz_u * Tv + 2.0 * fhv / (3.0 * K_BOLTZ * nH_u) * mu * epv - 2.0 * nH_u * xv * (1.0 - xv) / (3.0 * K_BOLTZ) * mu * (lxv + EH * kcv) + pC_u * xv * mu * (Tg_u - Tv) - Tv * mu * dxv
                return [dTv, dxv]
            sr = solve_ivp(_rhs_cell, (tg[n - 1], tg[n]), [Tr, xr], method="Radau", rtol=1e-10, atol=[1e-9, 1e-13])
            Tr, xr = float(sr.y[0, -1]), float(sr.y[1, -1])
        sdirk_chk[tag] = {
            "T_sdirk2_K": float(T_arr[0]), "T_radau_K": Tr,
            "T_rel_err": float(abs(T_arr[0] - Tr) / Tr),
            "x_sdirk2": float(x_arr[0]), "x_radau": xr,
            "x_rel_err": float(abs(x_arr[0] - xr) / xr),
        }
    out["sdirk2_vs_radau_cell_checks"] = sdirk_chk

    # 1d. Limit 1: Static single-energy Yukawa 1/r^2, f_d=1 (exact arctan(k*lam)/k)^2
    lam = 5.0
    R_t = np.concatenate(([0.0], np.geomspace(1e-5, 20.0, 120), np.linspace(20.0, 200.0, 161)[1:]))
    f_t = np.exp(-R_t / lam)
    k_t = np.array([0.0, 0.01, 0.05, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 50.0, 100.0])
    num = filon_j0_integral(R_t, f_t, k_t)
    exa = np.where(k_t == 0.0, lam, np.arctan(k_t * lam) / np.where(k_t == 0.0, 1.0, k_t))
    # Energy conservation: int_0^inf (1/lam) e^(-r/lam) dr = 1
    e_cons = float(np.trapezoid(f_t / lam, R_t))
    out["limit1_yukawa_fd1"] = {
        "lam": lam,
        "k": k_t.tolist(),
        "P_num": (num**2).tolist(),
        "P_exact": (exa**2).tolist(),
        "max_rel_err_P": float(np.max(np.abs(num**2 - exa**2) / (exa**2))),
        "high_k_ratio_to_pi2_4k2": float((num[-1] ** 2) / (np.pi**2 / (4.0 * k_t[-1] ** 2))),
        "energy_conservation_integral": e_cons,
    }

    # 1e. Limit 2: Static Yukawa telegraph duty cycle (exact k->0, tau_c->0, tau_c->inf)
    f_d = 0.1
    n_tot = 1.0
    P_act0 = lam**2  # n_act = 0.1, eps_bar = 0.1 -> eps_bar^2/n_act * lam^2 = 0.1 * lam^2
    ell_list = [0.01, 0.1, 0.5, 2.0, 5.0, 20.0, 200.0, np.inf]
    k_dc = np.array([0.0, 0.1, 0.5, 2.0])
    lim2_rows = []
    for ell_c in ell_list:
        p_dc = analytic_yukawa_telegraph_pk(k_dc, lam=lam, ell_c=ell_c, f_d=f_d, n_tot=n_tot, L=1.0)
        p0_exa = f_d**2 * lam**2 + f_d * (1.0 - f_d) * (lam**2 if np.isinf(ell_c) else lam**2 * ell_c / (lam + ell_c))
        lim2_rows.append({
            "ell_c_over_lam": "inf" if np.isinf(ell_c) else float(ell_c / lam),
            "P0_num": float(p_dc[0]),
            "P0_exact": float(p0_exa),
            "P0_rel_err": float(abs(p_dc[0] - p0_exa) / p0_exa),
            "P0_over_P_active": float(p_dc[0] / (f_d * P_act0)),
            "P_k": p_dc.tolist(),
        })
    # Also test boxcar vs telegraph low-k ratio for short bursts (ell_c << lam)
    # Wait: boxcar int_0^inf dr1 dr2 e^{-(r1+r2)/lam} max(0, 1-|r1-r2|/ell_c) at ell_c=0.5, lam=5.0:
    #   = 2 int_0^{ell_c} dd (1 - d/ell_c) e^{-d/lam} * (lam/2) = lam * (lam - (lam^2/ell_c)*(1-e^{-ell_c/lam})) -> lam*ell_c/2 as ell_c<<lam!
    ell_b = 0.2
    P0_box_exa = f_d**2 * lam**2 + f_d * lam * (lam - (lam**2 / ell_b) * (1.0 - np.exp(-ell_b / lam)))
    s_b = np.linspace(0.0, 60.0, 600)
    d_b = np.linspace(0.0, ell_b, 200)
    P0_box_num = f_d**2 * lam**2 + f_d * 2.0 * float(
        np.trapezoid(np.exp(-2 * s_b / lam), s_b)
        * np.trapezoid((1.0 - d_b / ell_b) * np.exp(-d_b / lam), d_b)
    )
    out["limit2_telegraph_and_boxcar"] = {
        "f_d": f_d, "lam": lam, "k": k_dc.tolist(),
        "telegraph_sweep": lim2_rows,
        "boxcar_ell02_num": P0_box_num,
        "boxcar_ell02_exact": float(P0_box_exa),
        "boxcar_rel_err": float(abs(P0_box_num - P0_box_exa) / P0_box_exa),
    }

    # 1f. Limit 3: Exact reduction to Lazare et al. (2026, arXiv:2607.20651) Eq. (19)
    # Direct double-(t', R) evaluation with Filon j_0 (zero aliasing!) and exact OU burst correlator.
    sigma_x = 1.0
    tau_ou = 25.0 * MYR_TO_S
    mod_ou = CosmicDawnModel(
        cosmo, spec, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
        n_tot_cMpc3=1.0e-3, L_mean_erg_s=1.0e41, dep_mode="const", depletion_mode="none",
        include_recomb=False, include_compton=False, include_collisional=False,
        include_x_feedback_in_A=False, include_T_in_alphaB=False, include_mu_term=False,
        duty_model=f"ou:{sigma_x}", tau_c_s=tau_ou, n_z_table=120, n_t_int=80,
    )
    k_ou = np.array([0.05, 0.2, 1.0])
    r_ou = mod_ou.compute_shot_noise_spectra(k_ou, z_obs=15.0, n_t_sub=80, n_r_log=80, n_r_lin=80)
    t_obs = float(cosmo.t_of_z(15.0))
    # Direct Eq. (19) double-integral over (t_1', t_2') and (R_1, R_2) using Filon-resolved R shells
    # (grouping emission epochs on a 64-bin t_e grid solely to evaluate P_shot(t_e1, t_e2) = exp(sigma_x^2 exp(-|dt|/tau)) cleanly):
    n_tp = 48
    n_te_b = 80
    t_p_arr = np.linspace(mod_ou.t_on, t_obs, n_tp)
    z_p_arr = cosmo.z_of_t(t_p_arr)
    w_tp = np.zeros(n_tp)
    w_tp[0] = 0.5 * (t_p_arr[1] - t_p_arr[0]); w_tp[-1] = 0.5 * (t_p_arr[-1] - t_p_arr[-2])
    w_tp[1:-1] = 0.5 * (t_p_arr[2:] - t_p_arr[:-2])
    chi_p_arr = cosmo.chi_of_z(z_p_arr)
    te_edges = np.linspace(mod_ou.t_on, t_obs, n_te_b + 1)
    te_mid = 0.5 * (te_edges[:-1] + te_edges[1:])
    ze_edges = cosmo.z_of_t(te_edges)
    chi_e_edges = cosmo.chi_of_z(ze_edges)
    fh0, _, _, _ = deposition_fractions_svs(2.0e-4, mode="svs")
    from atomic_cosmo import K_BOLTZ
    # W_eq19[k, m_e] = sum_{t_p > t_e} c1(t_p) * int_{R_lo}^{R_hi} dR j_0(kR) (1+z_p)^2 W_pe(z_p, z_e(R))
    W_eq19 = np.zeros((len(k_ou), n_te_b))
    k_ou_cm = k_ou / MPC_TO_CM
    for i in range(1, n_tp):
        zp = float(z_p_arr[i])
        chi_p = float(chi_p_arr[i])
        xb_i = float(mod_ou.bg_sol.sol(t_p_arr[i])[1])
        c1 = ((1.0 + 15.0) / (1.0 + zp)) ** 2 * (2.0 * fh0 / (3.0 * K_BOLTZ * cosmo.n_h(zp) * (1.0 + cosmo.f_he + xb_i))) * w_tp[i]
        for me in range(n_te_b):
            if te_edges[me] >= t_p_arr[i]:
                break
            R_hi = float(chi_e_edges[me] - chi_p)
            R_lo = max(float(chi_e_edges[me + 1] - chi_p), 0.0)
            if R_hi <= R_lo:
                continue
            Rq = np.concatenate(([0.0], np.geomspace(1e-5 * MPC_TO_CM, R_hi, 48))) if R_lo == 0.0 else np.linspace(R_lo, R_hi, 16)
            ze_q = np.clip(cosmo.z_of_chi(chi_p + Rq), zp, 35.0)
            wpe_q, _ = eval_W_exact_zem(mod_ou.kernels, cosmo, zp, ze_q)
            j_int = filon_j0_integral(Rq, ((1.0 + zp) ** 2) * wpe_q, k_ou_cm)
            W_eq19[:, me] += c1 * j_int
    C_ou = np.exp(sigma_x**2 * np.exp(-np.abs(te_mid[:, None] - te_mid[None, :]) / tau_ou))
    pref = mod_ou.n_tot_cm3 * mod_ou.L2_mean / (MPC_TO_CM**3)
    P_TT_eq19 = pref * np.einsum("ki,ij,kj->k", W_eq19, C_ou, W_eq19)
    out["limit3_eq19_2607_20651_match"] = {
        "sigma_x": sigma_x, "tau_ou_Myr": 25.0,
        "k": k_ou.tolist(),
        "P_TT_propagator": r_ou["P_TT"].tolist(),
        "P_TT_direct_eq19": P_TT_eq19.tolist(),
        "max_rel_diff": float(np.max(np.abs(r_ou["P_TT"] - P_TT_eq19) / P_TT_eq19)),
    }

    # 1g. Limit 4: Constant-coefficient coupled 2x2 matrix-exponential test (r_Tx != 1)
    A_c = np.array([[-1.0 / (80.0 * MYR_TO_S), 8000.0 / (200.0 * MYR_TO_S)],
                    [1.0e-6 / (200.0 * MYR_TO_S), -1.0 / (30.0 * MYR_TO_S)]])
    T_tot = 150.0 * MYR_TO_S
    ts_c = np.linspace(0.0, T_tot, 400)
    wt_c = np.gradient(ts_c)
    lam_h, lam_i = 2.0, 8.0
    # Suppose source emits 1/r^2 Yukawa with distinct lam_h (soft) vs lam_i (hard), B = I
    k_c = np.array([0.05, 0.2, 1.0, 3.0])
    R_c = np.concatenate(([0.0], np.geomspace(1e-4, 10.0, 80), np.linspace(10.0, 120.0, 120)[1:]))
    j_h = filon_j0_integral(R_c, np.exp(-R_c / lam_h) / lam_h, k_c)
    j_i = filon_j0_integral(R_c, np.exp(-R_c / lam_i) / lam_i, k_c)
    # Exact G(T_tot, t) = expm(A_c * (T_tot - t))
    G_int = np.zeros((2, 2))
    for t_v, wt_v in zip(ts_c, wt_c):
        G_int += expm(A_c * (T_tot - t_v)) * wt_v
    # Closed-form integrated propagator: A_c^-1 (expm(A_c * T_tot) - I)
    G_int_exa = np.linalg.inv(A_c) @ (expm(A_c * T_tot) - np.eye(2))
    Psi_c = np.empty((len(k_c), 2))
    for ik in range(len(k_c)):
        Psi_c[ik] = G_int_exa @ np.array([j_h[ik], j_i[ik]])
    P_TT_c = Psi_c[:, 0] ** 2
    P_xx_c = Psi_c[:, 1] ** 2
    # Wait: if single static source, rank-1 -> |r_Tx|=1; WITH telegraph switching tau_c=15 Myr:
    tau_c_4 = 15.0 * MYR_TO_S
    C_4 = 0.2**2 + 0.2 * 0.8 * np.exp(-np.abs(ts_c[:, None] - ts_c[None, :]) / tau_c_4)
    Cw_4 = C_4 * (wt_c[:, None] * wt_c[None, :])
    G_arr = np.array([expm(A_c * (T_tot - tv)) for tv in ts_c])  # (Nt, 2, 2)
    r_Tx_4 = []
    for ik in range(len(k_c)):
        sv = np.array([j_h[ik], j_i[ik]])
        pt = G_arr[:, 0, :] @ sv
        px = G_arr[:, 1, :] @ sv
        tt = float(pt @ Cw_4 @ pt)
        xx = float(px @ Cw_4 @ px)
        tx = float(pt @ Cw_4 @ px)
        r_Tx_4.append(float(tx / np.sqrt(tt * xx)))
    out["limit4_coupled_expm"] = {
        "G_int_rel_err": float(np.max(np.abs(G_int - G_int_exa) / np.max(np.abs(G_int_exa)))),
        "k": k_c.tolist(),
        "r_Tx_telegraph_15Myr": r_Tx_4,
    }

    # Print summary
    for sec_k, sec_v in out.items():
        print(f"  {sec_k}:", json.dumps({k: v for k, v in sec_v.items() if k not in ("telegraph_sweep", "P_num", "P_exact", "k")}, indent=None)[:220])
    with open(os.path.join(HERE, "results_limits.json"), "w") as f:
        json.dump(out, f, indent=2)
    return out


def run_theory_suite(cosmo: Cosmology, T35: float, x35: float):
    section("2. Full Cosmic Dawn theory suite (spectra, coupling decomp, duty cycle, r_min, quadrature conv)")
    spec_fid = XRaySpectrum(E_min=200.0, E_max=3000.0, alpha_x=1.5, n_E=64)
    mod_fid = CosmicDawnModel(
        cosmo, spec_fid, z_on=35.0, z_min=10.0, T_k_init=T35, x_e_init=x35,
        n_tot_cMpc3=1.0e-3, L_mean_erg_s=1.0e41, f_d=1.0, r_min_cMpc=0.0,
        n_z_table=180, n_t_int=160,
    )
    k_grid = np.geomspace(0.005, 10.0, 32)
    z_list = [25.0, 20.0, 15.0, 12.0, 10.0]

    # 2a. Spectra across redshift
    spectra_z = {}
    for z_o in z_list:
        r = mod_fid.compute_shot_noise_spectra(k_grid, z_obs=z_o, n_t_sub=180, n_r_log=96, n_r_lin=96)
        spectra_z[f"z{int(z_o)}"] = r

    # 2b. Quadrature convergence table at z=15
    conv_quad = []
    for nt, nrl, nrlin in [(60, 40, 40), (120, 80, 80), (180, 96, 96), (240, 128, 128), (360, 192, 192)]:
        r_q = mod_fid.compute_shot_noise_spectra(np.array([0.02, 0.2, 1.0, 5.0]), z_obs=15.0, n_t_sub=nt, n_r_log=nrl, n_r_lin=nrlin)
        conv_quad.append({"n_t": nt, "n_r_log": nrl, "n_r_lin": nrlin, "P_TT": r_q["P_TT"].tolist(), "P_xx": r_q["P_xx"].tolist()})

    # 2c. Coupling decomposition (fiducial z=15, high-x_e z=12 x_e~0.05, and soft EUV+X z=12 x_e~0.44)
    decomp_fid = {}
    decomp_hixe = {}
    configs = [
        ("full", dict(depletion_mode="coionized", include_collisional=True, include_recomb=True, include_compton=True, include_x_feedback_in_A=True, include_T_in_alphaB=True, include_mu_term=True)),
        ("no_collisional", dict(depletion_mode="coionized", include_collisional=False, include_recomb=True, include_compton=True, include_x_feedback_in_A=True, include_T_in_alphaB=True, include_mu_term=True)),
        ("hi_only_depletion", dict(depletion_mode="hi_only", include_collisional=True, include_recomb=True, include_compton=True, include_x_feedback_in_A=True, include_T_in_alphaB=True, include_mu_term=True)),
        ("no_local_depletion_same_bg", dict(depletion_mode="coionized", include_depletion_in_A=False, include_collisional=True, include_recomb=True, include_compton=True, include_x_feedback_in_A=True, include_T_in_alphaB=True, include_mu_term=True)),
        ("no_local_depletion", dict(depletion_mode="none", include_collisional=True, include_recomb=True, include_compton=True, include_x_feedback_in_A=True, include_T_in_alphaB=True, include_mu_term=True)),
        ("no_x_feedback", dict(depletion_mode="coionized", include_collisional=True, include_recomb=True, include_compton=True, include_x_feedback_in_A=False, include_T_in_alphaB=True, include_mu_term=True)),
        ("no_recomb", dict(depletion_mode="coionized", include_collisional=True, include_recomb=False, include_compton=True, include_x_feedback_in_A=True, include_T_in_alphaB=False, include_mu_term=True)),
        ("no_T_in_alphaB", dict(depletion_mode="coionized", include_collisional=True, include_recomb=True, include_compton=True, include_x_feedback_in_A=True, include_T_in_alphaB=False, include_mu_term=True)),
        ("no_compton", dict(depletion_mode="coionized", include_collisional=True, include_recomb=True, include_compton=False, include_x_feedback_in_A=True, include_T_in_alphaB=True, include_mu_term=True)),
        ("no_mu_term", dict(depletion_mode="coionized", include_collisional=True, include_recomb=True, include_compton=True, include_x_feedback_in_A=True, include_T_in_alphaB=True, include_mu_term=False)),
        ("uncoupled_const_f", dict(depletion_mode="none", dep_mode="const", include_collisional=False, include_recomb=False, include_compton=False, include_x_feedback_in_A=False, include_T_in_alphaB=False, include_mu_term=False)),
    ]
    k_dec = np.array([0.02, 0.2, 1.0, 5.0])
    for cname, kw in configs:
        m1 = CosmicDawnModel(cosmo, spec_fid, z_on=35.0, z_min=10.0, T_k_init=T35, x_e_init=x35,
                             n_tot_cMpc3=1.0e-3, L_mean_erg_s=1.0e41, r_min_cMpc=0.0, n_z_table=160, n_t_int=120, **kw)
        r1 = m1.compute_shot_noise_spectra(k_dec, z_obs=15.0, n_t_sub=140, n_r_log=80, n_r_lin=80)
        decomp_fid[cname] = {"T_bg": r1["T_bg"], "x_bg": r1["x_bg"], "P_TT": r1["P_TT"].tolist(), "P_xx": r1["P_xx"].tolist(), "r_Tx": r1["r_Tx"].tolist()}
        m2 = CosmicDawnModel(cosmo, spec_fid, z_on=35.0, z_min=10.0, T_k_init=T35, x_e_init=x35,
                             n_tot_cMpc3=1.0e-3, L_mean_erg_s=3.0e42, r_min_cMpc=0.0, n_z_table=160, n_t_int=120, **kw)
        r2 = m2.compute_shot_noise_spectra(k_dec, z_obs=12.0, n_t_sub=140, n_r_log=80, n_r_lin=80)
        decomp_hixe[cname] = {"T_bg": r2["T_bg"], "x_bg": r2["x_bg"], "P_TT": r2["P_TT"].tolist(), "P_xx": r2["P_xx"].tolist(), "r_Tx": r2["r_Tx"].tolist()}

    # Soft EUV+X high-x_e case (x_e ~ 0.423 with H I collisional cooling & ionization vs 0.444 without;
    # matched eps_bar = 3e40 erg/s/cMpc^3 for static and f_d=0.1 telegraph!).
    # Compute all three depletion modes WITH and WITHOUT collisional rates for exact comparison & bracketing!
    spec_euv = XRaySpectrum(E_min=50.0, E_max=500.0, alpha_x=2.5, n_E=64)
    soft_high_xe_modes = {}
    for dmode in ["coionized", "hi_only", "none"]:
        for icoll, sfx in [(True, ""), (False, "_no_coll")]:
            m_euv_st = CosmicDawnModel(cosmo, spec_euv, z_on=35.0, z_min=11.5, T_k_init=T35, x_e_init=x35,
                                       n_tot_cMpc3=1.0e-2, L_mean_erg_s=3.0e42, f_d=1.0,
                                       depletion_mode=dmode, include_collisional=icoll, n_z_table=160, n_t_int=120)
            m_euv_dc = CosmicDawnModel(cosmo, spec_euv, z_on=35.0, z_min=11.5, T_k_init=T35, x_e_init=x35,
                                       n_tot_cMpc3=1.0e-1, L_mean_erg_s=3.0e42, f_d=0.1, tau_c_s=10.0 * MYR_TO_S,
                                       depletion_mode=dmode, include_collisional=icoll, n_z_table=160, n_t_int=120)
            r_st = m_euv_st.compute_shot_noise_spectra(k_grid, z_obs=12.0, n_t_sub=180)
            r_dc = m_euv_dc.compute_shot_noise_spectra(k_grid, z_obs=12.0, n_t_sub=180)
            key = dmode + sfx
            soft_high_xe_modes[key] = {
                "T_bg": r_st["T_bg"], "x_bg": r_st["x_bg"],
                "P_TT_static": r_st["P_TT"].tolist(), "P_xx_static": r_st["P_xx"].tolist(), "r_Tx_static": r_st["r_Tx"].tolist(),
                "P_TT_dc_10Myr": r_dc["P_TT"].tolist(), "P_xx_dc_10Myr": r_dc["P_xx"].tolist(), "r_Tx_dc_10Myr": r_dc["r_Tx"].tolist(),
            }
            print(f"  Soft+high-xe ({key:18s}, z=12, T={r_st['T_bg']:7.1f} K, x_e={r_st['x_bg']:.4f}): "
                  f"P_TT(1)={float(np.interp(1.0, k_grid, r_dc['P_TT'])):.3e}, "
                  f"r_Tx(dc)@k=(0.005,0.2,1,7.8,10)={[round(float(np.interp(kv, k_grid, r_dc['r_Tx'])), 4) for kv in [0.005, 0.2, 1.0, 7.826, 10.0]]}", flush=True)
            if key == "coionized":
                # Also save stiff cooling-boundary-layer quadrature convergence for z=12 coionized
                stiff_quad_conv = []
                for nt_q in [120, 180, 280]:
                    rq = m_euv_dc.compute_shot_noise_spectra(np.array([0.005, 0.2, 1.0, 10.0]), z_obs=12.0, n_t_sub=nt_q)
                    stiff_quad_conv.append({
                        "n_t_sub": nt_q,
                        "P_TT": rq["P_TT"].tolist(), "P_xx": rq["P_xx"].tolist(), "r_Tx": rq["r_Tx"].tolist(),
                    })
    r_euv_hi = soft_high_xe_modes["coionized"]
    r_euv_dc = soft_high_xe_modes["coionized"]
    spec_soft = XRaySpectrum(E_min=50.0, E_max=1000.0, alpha_x=2.5, n_E=64)
    spec_hard = XRaySpectrum(E_min=500.0, E_max=5000.0, alpha_x=0.5, n_E=64)
    # Build two models sharing the mean background (approximate by evaluating W_pe/W_prim of each on fiducial bg)
    # Better: exact single-spectrum sweep + explicit mixed-spectrum r_Tx via same-bg Psi!
    m_soft = CosmicDawnModel(cosmo, spec_soft, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
                             n_tot_cMpc3=1.0e-3, L_mean_erg_s=1.0e41, n_z_table=160, n_t_int=120)
    m_hard = CosmicDawnModel(cosmo, spec_hard, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
                             n_tot_cMpc3=1.0e-3, L_mean_erg_s=1.0e41, n_z_table=160, n_t_int=120)
    r_soft = m_soft.compute_shot_noise_spectra(k_grid, z_obs=15.0, n_t_sub=140)
    r_hard = m_hard.compute_shot_noise_spectra(k_grid, z_obs=15.0, n_t_sub=140)
    # Exact 50/50 mixture with independent random spectrum per source on fixed background:
    # By Campbell's theorem, E_S[Psi_S Psi_S^T] = 0.5 * P_soft + 0.5 * P_hard (when sharing mean bg)!
    # Evaluate P_soft_on_mix, P_hard_on_mix cleanly by overwriting kernels in copies of m_soft? Even cleaner: report soft, hard, and monoenergetic!
    mono_sweep = {}
    for E0 in [100.0, 200.0, 500.0, 1000.0, 2000.0]:
        sp = XRaySpectrum(mono_energy=E0)
        mm = CosmicDawnModel(cosmo, sp, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
                             n_tot_cMpc3=1.0e-3, L_mean_erg_s=1.0e41, n_z_table=160, n_t_int=120)
        rr = mm.compute_shot_noise_spectra(k_grid, z_obs=15.0, n_t_sub=140)
        mono_sweep[f"E{int(E0)}"] = {"P_TT": rr["P_TT"].tolist(), "P_xx": rr["P_xx"].tolist(), "r_Tx": rr["r_Tx"].tolist(), "T_bg": rr["T_bg"], "x_bg": rr["x_bg"]}

    # 2e. Duty-cycle sweep at fixed mean emissivity (n_act = 1e-3, L = 1e41)
    dc_sweep = []
    for f_d in [1.0, 0.3, 0.1, 0.03]:
        tcs = [np.inf] if f_d == 1.0 else [1.0, 5.0, 10.0, 30.0, 100.0, np.inf]
        mod_dc = CosmicDawnModel(
            cosmo, spec_fid, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
            n_tot_cMpc3=1.0e-3 / f_d, L_mean_erg_s=1.0e41, f_d=f_d, tau_c_s=np.inf,
            n_z_table=160, n_t_int=140,
        )
        for tc_myr in tcs:
            r_dc = mod_dc.compute_shot_noise_spectra(
                k_grid, z_obs=15.0, f_d=f_d,
                tau_c_s=(np.inf if np.isinf(tc_myr) else tc_myr * MYR_TO_S),
                n_t_sub=160, n_r_log=96, n_r_lin=96,
            )
            dc_sweep.append({
                "f_d": f_d,
                "tau_c_Myr": "inf" if np.isinf(tc_myr) else tc_myr,
                "P_TT": r_dc["P_TT"].tolist(),
                "P_xx": r_dc["P_xx"].tolist(),
                "P_Tx": r_dc["P_Tx"].tolist(),
                "r_Tx": r_dc["r_Tx"].tolist(),
            })

    # 2f. r_min UV-cutoff & real-space variance divergence sigma^2 ~ r_min^-1
    rmin_list = [4.0, 2.0, 1.0, 0.5, 0.25, 0.125, 0.05, 0.0]
    rmin_rows = []
    k_var = np.geomspace(1.0e-3, 100.0, 80)
    for rm in rmin_list:
        m_rm = CosmicDawnModel(
            cosmo, spec_fid, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
            n_tot_cMpc3=1.0e-3, L_mean_erg_s=1.0e41, f_d=1.0, r_min_cMpc=rm,
            n_z_table=160, n_t_int=120,
        )
        r_rm = m_rm.compute_shot_noise_spectra(k_var, z_obs=15.0, n_t_sub=140, n_r_log=96, n_r_lin=96)
        # Integrate real-space variance up to k_max = pi / max(rm, 0.01)
        k_cap = np.pi / rm if rm > 0.0 else 100.0
        km = k_var <= k_cap
        var_T = float(np.trapezoid(k_var[km] ** 2 * r_rm["P_TT"][km] / (2.0 * np.pi**2), k_var[km]))
        var_T_fixed = float(np.trapezoid(k_var**2 * r_rm["P_TT"] / (2.0 * np.pi**2), k_var))
        rmin_rows.append({
            "r_min_cMpc": rm,
            "T_bg": r_rm["T_bg"],
            "P_TT_k01": float(np.interp(0.1, k_var, r_rm["P_TT"])),
            "P_TT_k1": float(np.interp(1.0, k_var, r_rm["P_TT"])),
            "var_T_kcap": var_T,
            "var_T_k100": var_T_fixed,
        })

    # Save propagator matrix G(10, z') for plotting
    t10 = float(cosmo.t_of_z(10.0))
    zp_arr = np.linspace(10.0, 35.0, 100)
    G_arr = np.array([mod_fid.propagator(t10, float(cosmo.t_of_z(zv))) for zv in zp_arr])

    # Save compact outputs
    np.savez(
        os.path.join(HERE, "results_theory.npz"),
        k_grid=k_grid,
        z_bg=mod_fid.z_of_t_grid,
        T_bg=mod_fid.T_bg,
        x_bg=mod_fid.x_bg,
        zp_prop=zp_arr,
        G_10_zp=G_arr,
        **{f"P_TT_{k}": v["P_TT"] for k, v in spectra_z.items()},
        **{f"P_xx_{k}": v["P_xx"] for k, v in spectra_z.items()},
        **{f"P_Tx_{k}": v["P_Tx"] for k, v in spectra_z.items()},
        **{f"r_Tx_{k}": v["r_Tx"] for k, v in spectra_z.items()},
        P_TT_soft=r_soft["P_TT"], P_xx_soft=r_soft["P_xx"], r_Tx_soft=r_soft["r_Tx"],
        P_TT_hard=r_hard["P_TT"], P_xx_hard=r_hard["P_xx"], r_Tx_hard=r_hard["r_Tx"],
    )
    summary = {
        "fiducial_params": {
            "z_on": 35.0, "n_tot_cMpc3": 1.0e-3, "L_mean_erg_s": 1.0e41,
            "E_min_eV": 200.0, "E_max_eV": 3000.0, "alpha_x": 1.5,
        },
        "bg_checkpoints": {
            f"z{int(zv)}": {"T_bg": spectra_z[f"z{int(zv)}"]["T_bg"], "x_bg": spectra_z[f"z{int(zv)}"]["x_bg"]}
            for zv in z_list
        },
        "quad_convergence": conv_quad,
        "coupling_decomp_fid_z15": decomp_fid,
        "coupling_decomp_hixe_z12": decomp_hixe,
        "monoenergetic_sweep_z15": mono_sweep,
        "duty_cycle_sweep_z15": dc_sweep,
        "rmin_variance_scaling": rmin_rows,
        "soft_hard_z15_bg": {"soft": [r_soft["T_bg"], r_soft["x_bg"]], "hard": [r_hard["T_bg"], r_hard["x_bg"]]},
        "soft_high_xe_decorrelation": {
            "T_bg": r_euv_hi["T_bg"], "x_bg": r_euv_hi["x_bg"],
            "k": k_grid.tolist(),
            "r_Tx_static": r_euv_hi["r_Tx_static"],
            "r_Tx_dc_10Myr": r_euv_dc["r_Tx_dc_10Myr"],
            "modes": soft_high_xe_modes,
            "stiff_quad_convergence": stiff_quad_conv,
        },
    }
    with open(os.path.join(HERE, "results_theory.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print("  Quad conv P_TT(k=1.0):", [round(row["P_TT"][2], 1) for row in conv_quad])
    print("  Fiducial decomp z=15 (x_e=%.4e) P_xx/full at k=0.2:" % decomp_fid["full"]["x_bg"],
          {k: round(v["P_xx"][1] / decomp_fid["full"]["P_xx"][1], 3) for k, v in decomp_fid.items()})
    print("  High-xe decomp z=12 (x_e=%.4f) r_Tx at k=0.2:" % decomp_hixe["full"]["x_bg"],
          {k: round(v["r_Tx"][1], 4) for k, v in decomp_hixe.items()})
    print("  r_min var_T_kcap:", [(r["r_min_cMpc"], round(r["var_T_kcap"], 1)) for r in rmin_rows if r["r_min_cMpc"] > 0])
    return summary, spectra_z, k_grid, mod_fid, zp_arr, G_arr, r_soft, r_hard


def _avg_sims(model, N, L_box, n_t, z_obs, n_real, n_bins=12, base_seed=100, use_f32=False, n_rk4=4, L_dist="const", L_rel_var=0.0, f_d=None, tau_c_s=None, n_r_bin=14, pre=None):
    runs = []
    for s in range(n_real):
        pk, pre = run_fft_shell_simulation(
            model, N=N, L_box_cMpc=L_box, n_t=n_t, z_obs=z_obs, n_rk4_sub=n_rk4,
            L_dist=L_dist, L_rel_var=L_rel_var, f_d=f_d, tau_c_s=tau_c_s,
            seed=base_seed + s, n_bins=n_bins, use_float32=use_f32,
            precomp_kernels=pre, n_r_bin=n_r_bin,
        )
        runs.append(pk)
    k = runs[0]["k_cMpc"]
    pTT = np.array([r["P_TT"] for r in runs])
    pxx = np.array([r["P_xx"] for r in runs])
    pTx = np.array([r["P_Tx"] for r in runs])
    rTx_mean = np.mean(pTx, 0) / np.sqrt(np.maximum(np.mean(pTT, 0) * np.mean(pxx, 0), 1e-300))
    return {
        "k_cMpc": k.tolist(),
        "n_modes": runs[0]["n_modes"].tolist(),
        "n_real": n_real,
        "P_TT_mean": np.mean(pTT, 0).tolist(),
        "P_TT_se": (np.std(pTT, 0, ddof=1) / np.sqrt(n_real) if n_real > 1 else np.zeros_like(k)).tolist(),
        "P_xx_mean": np.mean(pxx, 0).tolist(),
        "P_xx_se": (np.std(pxx, 0, ddof=1) / np.sqrt(n_real) if n_real > 1 else np.zeros_like(k)).tolist(),
        "P_Tx_mean": np.mean(pTx, 0).tolist(),
        "P_Tx_se": (np.std(pTx, 0, ddof=1) / np.sqrt(n_real) if n_real > 1 else np.zeros_like(k)).tolist(),
        "r_Tx_mean": rTx_mean.tolist(),
        "T_mean": float(np.mean([r["T_mean"] for r in runs])),
        "T_std_mean": float(np.mean([r["T_std"] for r in runs])),
        "T_median_mean": float(np.mean([r["T_median"] for r in runs])),
        "T_max_mean": float(np.mean([r["T_max"] for r in runs])),
        "x_mean": float(np.mean([r["x_mean"] for r in runs])),
        "x_std_mean": float(np.mean([r["x_std"] for r in runs])),
        "x_max_mean": float(np.mean([r["x_max"] for r in runs])),
        "T_bg_th": float(runs[0]["T_bg_th"]),
        "x_bg_th": float(runs[0]["x_bg_th"]),
        "gibbs_neg_max": float(np.max([r["gibbs_neg_frac"] for r in runs])),
        "eps_pe_ratio": float(np.mean([r["eps_pe_mean_end"] / r["eps_pe_th_end"] for r in runs])),
    }, pre


def _build_static_precomp(model, N, L_box, n_t, z_obs, r_min, n_r_bin=14):
    t_obs = float(model.cosmo.t_of_z(z_obs))
    t_grid = np.linspace(model.t_on, t_obs, n_t)
    k_unique, inv_idx = _build_k_grid_unique(N, L_box)
    K_pe, K_pr = precompute_shell_kernels_k(model, k_unique, t_grid, r_min, n_r_bin=n_r_bin)
    return (k_unique, inv_idx, K_pe, K_pr)


def run_validation_suite(cosmo: Cosmology, T35: float, x35: float) -> dict:
    section("3. 3D nonlinear validation, convergence (N=64,128,256), direct P2G & breakdown sweep")
    spec = XRaySpectrum(E_min=200.0, E_max=3000.0, alpha_x=1.5, n_E=48)
    eps_bar = 3.0e38  # erg s^-1 cMpc^-3 -> T_k(z=15) ~ 181 K, x_e(z=15) ~ 4.6e-3
    val: dict = {"eps_bar_erg_s_cMpc3": eps_bar}

    # Precompute static kernels on N=64, L=100, n_t=36, z=15, r_min=0 ONCE for breakdown sweep!
    t0 = time.time()
    m_base = CosmicDawnModel(
        cosmo, spec, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
        n_tot_cMpc3=1.0, L_mean_erg_s=eps_bar, f_d=1.0, r_min_cMpc=0.0,
        n_z_table=120, n_t_int=100,
    )
    pre_64_36 = _build_static_precomp(m_base, 64, 100.0, 48, 15.0, 0.0, n_r_bin=48)
    print(f"  Precomp N=64, n_t=48, n_r_bin=48 took {time.time()-t0:.2f}s", flush=True)

    # 3a. Perturbative breakdown sweep across active source density n_tot in [1e-4 .. 4.0] cMpc^-3
    n_list = [4.0, 1.0, 0.3, 0.1, 0.03, 0.01, 3e-3, 1e-3, 3e-4, 1e-4]
    breakdown = []
    for n_val in n_list:
        t1 = time.time()
        L_val = eps_bar / n_val
        mm = CosmicDawnModel(
            cosmo, spec, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
            n_tot_cMpc3=n_val, L_mean_erg_s=L_val, f_d=1.0, r_min_cMpc=0.0,
            n_z_table=120, n_t_int=100,
        )
        n_real = 8 if n_val >= 1e-2 else 12
        sim, _ = _avg_sims(mm, 64, 100.0, 48, 15.0, n_real=n_real, n_bins=12, base_seed=1000 + int(100 * abs(np.log10(n_val))), pre=pre_64_36, n_r_bin=48)
        k_s = np.array(sim["k_cMpc"])
        th = mm.compute_shot_noise_spectra(k_s, z_obs=15.0, n_t_sub=140, n_r_log=96, n_r_lin=96)
        row = {
            "n_cMpc3": n_val,
            "L_erg_s": L_val,
            "n_real": n_real,
            "sim": sim,
            "th_P_TT": th["P_TT"].tolist(),
            "th_P_xx": th["P_xx"].tolist(),
            "th_P_Tx": th["P_Tx"].tolist(),
            "th_r_Tx": th["r_Tx"].tolist(),
            "ratio_TT": (np.array(sim["P_TT_mean"]) / th["P_TT"]).tolist(),
            "ratio_xx": (np.array(sim["P_xx_mean"]) / th["P_xx"]).tolist(),
            "ratio_Tx": (np.array(sim["P_Tx_mean"]) / th["P_Tx"]).tolist(),
        }
        breakdown.append(row)
        print(
            f"  n={n_val:7.1e}: T={sim['T_mean']:6.1f}/{sim['T_bg_th']:5.1f} (sig/T={sim['T_std_mean']/sim['T_mean']:.3f}, med/mean={sim['T_median_mean']/sim['T_mean']:.3f}), "
            f"x={sim['x_mean']:.3e} (sig/x={sim['x_std_mean']/sim['x_mean']:.3f}), "
            f"TT@0.31={row['ratio_TT'][5]:.3f}, xx@0.31={row['ratio_xx'][5]:.3f}, rTx={sim['r_Tx_mean'][5]:.4f} ({time.time()-t1:.1f}s)",
            flush=True,
        )
    val["breakdown_density_sweep"] = breakdown

    # 3b. Duty-cycle & lognormal luminosity-scatter validation (N=64, 6 reals)
    t1 = time.time()
    m_dc = CosmicDawnModel(
        cosmo, spec, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
        n_tot_cMpc3=5.0, L_mean_erg_s=eps_bar, f_d=0.2, tau_c_s=20.0 * MYR_TO_S, r_min_cMpc=0.0,
        n_z_table=120, n_t_int=100,
    )
    sim_dc, _ = _avg_sims(m_dc, 64, 100.0, 48, 15.0, n_real=4, n_bins=12, base_seed=2100, pre=pre_64_36, n_r_bin=48)
    th_dc = m_dc.compute_shot_noise_spectra(np.array(sim_dc["k_cMpc"]), z_obs=15.0, n_t_sub=140, n_r_log=96, n_r_lin=96)
    val["duty_cycle_validation"] = {
        "f_d": 0.2, "tau_c_Myr": 20.0, "n_tot_cMpc3": 5.0,
        "sim": sim_dc,
        "th_P_TT": th_dc["P_TT"].tolist(), "th_P_xx": th_dc["P_xx"].tolist(), "th_P_Tx": th_dc["P_Tx"].tolist(), "th_r_Tx": th_dc["r_Tx"].tolist(),
        "ratio_TT": (np.array(sim_dc["P_TT_mean"]) / th_dc["P_TT"]).tolist(),
        "ratio_xx": (np.array(sim_dc["P_xx_mean"]) / th_dc["P_xx"]).tolist(),
    }
    print(f"  Duty cycle (f_d=0.2, tau_c=20 Myr): TT@0.31={val['duty_cycle_validation']['ratio_TT'][5]:.3f}, rTx sim={sim_dc['r_Tx_mean'][5]:.5f} th={th_dc['r_Tx'][5]:.5f} ({time.time()-t1:.1f}s)", flush=True)

    # Lognormal luminosity scatter (L_rel_var = 3.0 -> exact 4x boost!)
    m_ln = CosmicDawnModel(
        cosmo, spec, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
        n_tot_cMpc3=4.0, L_mean_erg_s=eps_bar / 4.0, L_rel_var=3.0, f_d=1.0, r_min_cMpc=0.0,
        n_z_table=120, n_t_int=100,
    )
    sim_ln, _ = _avg_sims(m_ln, 64, 100.0, 48, 15.0, n_real=4, n_bins=12, base_seed=2200, L_dist="lognormal", L_rel_var=3.0, pre=pre_64_36, n_r_bin=48)
    th_ln = m_ln.compute_shot_noise_spectra(np.array(sim_ln["k_cMpc"]), z_obs=15.0, n_t_sub=140, n_r_log=96, n_r_lin=96)
    val["lognormal_L_validation"] = {
        "L_rel_var": 3.0, "n_tot_cMpc3": 4.0, "sim": sim_ln,
        "th_P_TT": th_ln["P_TT"].tolist(), "th_P_xx": th_ln["P_xx"].tolist(),
        "ratio_TT": (np.array(sim_ln["P_TT_mean"]) / th_ln["P_TT"]).tolist(),
        "ratio_xx": (np.array(sim_ln["P_xx_mean"]) / th_ln["P_xx"]).tolist(),
    }
    print(f"  Lognormal L (Var/mean^2=3, 4x boost): TT@0.31={val['lognormal_L_validation']['ratio_TT'][5]:.3f}, xx@0.31={val['lognormal_L_validation']['ratio_xx'][5]:.3f}", flush=True)

    # 3c. High-x_e nonlinear saturation check (x_e ~ 0.12 at z=12)
    m_hx_lin = CosmicDawnModel(
        cosmo, spec, z_on=35.0, z_min=11.5, T_k_init=T35, x_e_init=x35,
        n_tot_cMpc3=1.0, L_mean_erg_s=1.0e40, f_d=1.0, r_min_cMpc=0.0,
        n_z_table=140, n_t_int=120,
    )
    pre_hx = _build_static_precomp(m_hx_lin, 64, 100.0, 48, 12.0, 0.0, n_r_bin=48)
    sim_hx, _ = _avg_sims(m_hx_lin, 64, 100.0, 48, 12.0, n_real=4, n_bins=12, base_seed=2300, pre=pre_hx, n_r_bin=48)
    th_hx = m_hx_lin.compute_shot_noise_spectra(np.array(sim_hx["k_cMpc"]), z_obs=12.0, n_t_sub=160, n_r_log=96, n_r_lin=96)
    val["high_xe_validation"] = {
        "n_tot_cMpc3": 1.0, "L_mean_erg_s": 1.0e40, "z_obs": 12.0, "sim": sim_hx,
        "th_P_TT": th_hx["P_TT"].tolist(), "th_P_xx": th_hx["P_xx"].tolist(), "th_r_Tx": th_hx["r_Tx"].tolist(),
        "ratio_TT": (np.array(sim_hx["P_TT_mean"]) / th_hx["P_TT"]).tolist(),
        "ratio_xx": (np.array(sim_hx["P_xx_mean"]) / th_hx["P_xx"]).tolist(),
    }
    print(f"  High-xe z=12 (x={sim_hx['x_mean']:.3f}, T={sim_hx['T_mean']:.0f} K): TT@0.31={val['high_xe_validation']['ratio_TT'][5]:.3f}, xx@0.31={val['high_xe_validation']['ratio_xx'][5]:.3f}, rTx sim={sim_hx['r_Tx_mean'][5]:.4f} th={th_hx['r_Tx'][5]:.4f}", flush=True)

    # 3d. Convergence table (N=64 -> 128 -> 256, n_t=24 -> 48 -> 96, L=50 -> 100 -> 200, n_rk4=2 -> 4 -> 8)
    m_conv = CosmicDawnModel(
        cosmo, spec, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
        n_tot_cMpc3=1.0, L_mean_erg_s=eps_bar, f_d=1.0, r_min_cMpc=0.0,
        n_z_table=120, n_t_int=100,
    )
    conv_rows = []
    # Grid N convergence (L=100, n_t=48)
    for N_c, nr, uf32 in [(64, 4, False), (128, 2, False), (256, 1, True)]:
        tc0 = time.time()
        pre_c = pre_64_36 if N_c == 64 else _build_static_precomp(m_conv, N_c, 100.0, 48, 15.0, 0.0, n_r_bin=48)
        sim_c, _ = _avg_sims(m_conv, N_c, 100.0, 48, 15.0, n_real=nr, n_bins=12, base_seed=3000, use_f32=uf32, pre=pre_c, n_r_bin=48)
        th_c = m_conv.compute_shot_noise_spectra(np.array(sim_c["k_cMpc"]), z_obs=15.0, n_t_sub=160, n_r_log=96, n_r_lin=96)
        # Extract matched modes near k=0.24, 0.56, 1.0 cMpc^-1
        ks = np.array(sim_c["k_cMpc"])
        rTT = np.array(sim_c["P_TT_mean"]) / th_c["P_TT"]
        rxx = np.array(sim_c["P_xx_mean"]) / th_c["P_xx"]
        rec = {
            "sweep": "N", "N": N_c, "L": 100.0, "n_t": 48, "n_rk4": 4, "n_real": nr,
            "wall_s": round(time.time() - tc0, 2),
            "T_mean": sim_c["T_mean"], "x_mean": sim_c["x_mean"],
            "ratio_TT_k024": float(np.interp(0.24, ks, rTT)),
            "ratio_TT_k056": float(np.interp(0.56, ks, rTT)),
            "ratio_TT_k100": float(np.interp(1.00, ks, rTT)),
            "ratio_xx_k024": float(np.interp(0.24, ks, rxx)),
            "ratio_xx_k056": float(np.interp(0.56, ks, rxx)),
            "ratio_xx_k100": float(np.interp(1.00, ks, rxx)),
        }
        conv_rows.append(rec)
        print(f"  Conv N={N_c:3d}: TT@0.56={rec['ratio_TT_k056']:.4f}, xx@0.56={rec['ratio_xx_k056']:.4f}, T={rec['T_mean']:.3f} ({rec['wall_s']}s)", flush=True)

    # Time-step n_t convergence (N=64, L=100, 4 reals)
    for nt_c in [24, 48, 96]:
        tc0 = time.time()
        pre_c = pre_64_36 if nt_c == 48 else _build_static_precomp(m_conv, 64, 100.0, nt_c, 15.0, 0.0, n_r_bin=48)
        sim_c, _ = _avg_sims(m_conv, 64, 100.0, nt_c, 15.0, n_real=4, n_bins=12, base_seed=3000, pre=pre_c, n_r_bin=48)
        th_c = m_conv.compute_shot_noise_spectra(np.array(sim_c["k_cMpc"]), z_obs=15.0, n_t_sub=160, n_r_log=96, n_r_lin=96)
        ks = np.array(sim_c["k_cMpc"])
        rTT = np.array(sim_c["P_TT_mean"]) / th_c["P_TT"]
        rxx = np.array(sim_c["P_xx_mean"]) / th_c["P_xx"]
        rec = {
            "sweep": "n_t", "N": 64, "L": 100.0, "n_t": nt_c, "n_rk4": 4, "n_real": 4,
            "wall_s": round(time.time() - tc0, 2),
            "T_mean": sim_c["T_mean"], "x_mean": sim_c["x_mean"],
            "ratio_TT_k024": float(np.interp(0.24, ks, rTT)),
            "ratio_TT_k056": float(np.interp(0.56, ks, rTT)),
            "ratio_TT_k100": float(np.interp(1.00, ks, rTT)),
            "ratio_xx_k024": float(np.interp(0.24, ks, rxx)),
            "ratio_xx_k056": float(np.interp(0.56, ks, rxx)),
            "ratio_xx_k100": float(np.interp(1.00, ks, rxx)),
        }
        conv_rows.append(rec)
        print(f"  Conv n_t={nt_c:2d}: TT@0.56={rec['ratio_TT_k056']:.4f}, xx@0.56={rec['ratio_xx_k056']:.4f}, T={rec['T_mean']:.3f} ({rec['wall_s']}s)", flush=True)

    # Box size L convergence (N=64 for L=50, 100; N=128 for L=200 to keep dx~1.56 cMpc!)
    for L_c, N_c, nr in [(50.0, 64, 4), (100.0, 64, 4), (200.0, 128, 2)]:
        tc0 = time.time()
        pre_c = pre_64_36 if (L_c == 100.0 and N_c == 64) else _build_static_precomp(m_conv, N_c, L_c, 48, 15.0, 0.0, n_r_bin=48)
        sim_c, _ = _avg_sims(m_conv, N_c, L_c, 48, 15.0, n_real=nr, n_bins=12, base_seed=3100, pre=pre_c, n_r_bin=48)
        th_c = m_conv.compute_shot_noise_spectra(np.array(sim_c["k_cMpc"]), z_obs=15.0, n_t_sub=160, n_r_log=96, n_r_lin=96)
        ks = np.array(sim_c["k_cMpc"])
        rTT = np.array(sim_c["P_TT_mean"]) / th_c["P_TT"]
        rxx = np.array(sim_c["P_xx_mean"]) / th_c["P_xx"]
        rec = {
            "sweep": "L_box", "N": N_c, "L": L_c, "n_t": 48, "n_rk4": 4, "n_real": nr,
            "wall_s": round(time.time() - tc0, 2),
            "T_mean": sim_c["T_mean"], "x_mean": sim_c["x_mean"],
            "ratio_TT_k024": float(np.interp(0.24, ks, rTT)),
            "ratio_TT_k056": float(np.interp(0.56, ks, rTT)),
            "ratio_TT_k100": float(np.interp(1.00, ks, rTT)),
            "ratio_xx_k024": float(np.interp(0.24, ks, rxx)),
            "ratio_xx_k056": float(np.interp(0.56, ks, rxx)),
            "ratio_xx_k100": float(np.interp(1.00, ks, rxx)),
        }
        conv_rows.append(rec)
        print(f"  Conv L={L_c:5.0f} (N={N_c}): TT@0.56={rec['ratio_TT_k056']:.4f}, xx@0.56={rec['ratio_xx_k056']:.4f} ({rec['wall_s']}s)", flush=True)

    # RK4 substep convergence (N=64, L=100, n_t=48)
    for nrk in [2, 4, 8]:
        sim_c, _ = _avg_sims(m_conv, 64, 100.0, 48, 15.0, n_real=2, n_bins=12, base_seed=3000, n_rk4=nrk, pre=pre_64_36, n_r_bin=48)
        th_c = m_conv.compute_shot_noise_spectra(np.array(sim_c["k_cMpc"]), z_obs=15.0, n_t_sub=160, n_r_log=96, n_r_lin=96)
        ks = np.array(sim_c["k_cMpc"])
        rTT = np.array(sim_c["P_TT_mean"]) / th_c["P_TT"]
        rxx = np.array(sim_c["P_xx_mean"]) / th_c["P_xx"]
        conv_rows.append({
            "sweep": "n_rk4", "N": 64, "L": 100.0, "n_t": 48, "n_rk4": nrk, "n_real": 2,
            "T_mean": sim_c["T_mean"], "x_mean": sim_c["x_mean"],
            "ratio_TT_k024": float(np.interp(0.24, ks, rTT)),
            "ratio_TT_k056": float(np.interp(0.56, ks, rTT)),
            "ratio_TT_k100": float(np.interp(1.00, ks, rTT)),
            "ratio_xx_k024": float(np.interp(0.24, ks, rxx)),
            "ratio_xx_k056": float(np.interp(0.56, ks, rxx)),
            "ratio_xx_k100": float(np.interp(1.00, ks, rxx)),
        })
    val["convergence_table"] = conv_rows

    # 3e. Independent direct real-space P2G 1/r^2 check (ZERO FFTs, ZERO j_0!)
    # z_on=20 -> z_obs=18 (R_max ~ 125 cMpc), L_box=100, n_img=1, n_tot=8e-4 (~800 sources), r_min=2.5 cMpc
    # Use N=32 (dx=3.125) and compare modes k <= 0.45 (well below k*r_min zero-crossing ~ 0.85 and k_Nyq=1.0)
    unh = integrate_unheated_background(cosmo)
    T20, x20 = unh.sol(20.0)
    m_dir = CosmicDawnModel(
        cosmo, spec, z_on=20.0, z_min=17.5, T_k_init=float(T20), x_e_init=float(x20),
        n_tot_cMpc3=4.0e-4, L_mean_erg_s=2.0e41, f_d=1.0, r_min_cMpc=2.5,
        n_z_table=100, n_t_int=80,
    )
    t_d0 = time.time()
    pTT_d, pxx_d, pTx_d, Tm_d, xm_d = [], [], [], [], []
    for s in range(4):
        pkd = run_direct_realspace_simulation(
            m_dir, N=32, L_box_cMpc=100.0, n_t=16, z_obs=18.0, r_min_cMpc=2.5, n_img=1, seed=4000 + s, n_bins=8
        )
        pTT_d.append(pkd["P_TT"]); pxx_d.append(pkd["P_xx"]); pTx_d.append(pkd["P_Tx"])
        Tm_d.append(pkd["T_mean"]); xm_d.append(pkd["x_mean"])
    k_d = pkd["k_cMpc"]
    th_d = m_dir.compute_shot_noise_spectra(k_d, z_obs=18.0, n_t_sub=120, n_r_log=96, n_r_lin=96)
    val["direct_realspace_p2g"] = {
        "N": 32, "L_box": 100.0, "z_on": 20.0, "z_obs": 18.0, "r_min_cMpc": 2.5, "n_real": 4,
        "wall_s": round(time.time() - t_d0, 2),
        "k_cMpc": k_d.tolist(),
        "T_mean": float(np.mean(Tm_d)), "T_bg_th": th_d["T_bg"],
        "x_mean": float(np.mean(xm_d)), "x_bg_th": th_d["x_bg"],
        "P_TT_mean": np.mean(pTT_d, 0).tolist(),
        "P_xx_mean": np.mean(pxx_d, 0).tolist(),
        "P_Tx_mean": np.mean(pTx_d, 0).tolist(),
        "th_P_TT": th_d["P_TT"].tolist(),
        "th_P_xx": th_d["P_xx"].tolist(),
        "th_P_Tx": th_d["P_Tx"].tolist(),
        "ratio_TT": (np.mean(pTT_d, 0) / th_d["P_TT"]).tolist(),
        "ratio_xx": (np.mean(pxx_d, 0) / th_d["P_xx"]).tolist(),
    }
    print(f"  Direct P2G (4 reals, {val['direct_realspace_p2g']['wall_s']}s): T={val['direct_realspace_p2g']['T_mean']:.2f}/{th_d['T_bg']:.2f}, TT/th[:5]={np.round(val['direct_realspace_p2g']['ratio_TT'][:5], 3)}", flush=True)

    # 3f. Inhomogeneous optical-depth delta_tau estimate (ray-traced check for 1 realization at low & high x_e)
    val["delta_tau_check"] = run_delta_tau_check(cosmo, spec, T35, x35)

    with open(os.path.join(HERE, "results_validation.json"), "w") as f:
        json.dump(val, f, indent=2)
    return val


@njit(parallel=True)
def _ray_tau_ratio(x_3d: np.ndarray, L_cm: float, z_obs: float, nH_obs: float, sig_eff: float, n_rays: int = 4096, n_samp: int = 32):
    """Compare exp(-tau_inhom) vs exp(-tau_mean) along random sightlines of length 20 cMpc."""
    N = x_3d.shape[0]
    dx = L_cm / N
    R_ray = 20.0 * MPC_TO_CM
    x_bar = 0.0
    for i in range(N):
        for j in range(N):
            for k in range(N):
                x_bar += x_3d[i, j, k]
    x_bar /= (N * N * N)
    tau_bar = nH_obs * (1.0 - x_bar) * sig_eff * (R_ray / (1.0 + z_obs))
    exp_bar = np.exp(-tau_bar)
    diffs = np.empty(n_rays)
    for r in prange(n_rays):
        # Deterministic pseudo-random starting cell and axis-aligned + diagonal directions
        ix0 = (r * 73) % N
        iy0 = (r * 137) % N
        iz0 = (r * 251) % N
        dir_id = r % 3
        xs = 0.0
        for s in range(n_samp):
            step = int((s + 0.5) * (R_ray / n_samp) / dx)
            if dir_id == 0:
                xs += x_3d[(ix0 + step) % N, iy0, iz0]
            elif dir_id == 1:
                xs += x_3d[ix0, (iy0 + step) % N, iz0]
            else:
                xs += x_3d[ix0, iy0, (iz0 + step) % N]
        xs /= n_samp
        tau_i = nH_obs * (1.0 - xs) * sig_eff * (R_ray / (1.0 + z_obs))
        diffs[r] = np.exp(-tau_i) / exp_bar - 1.0
    return x_bar, tau_bar, float(np.sqrt(np.mean(diffs * diffs)))


def run_delta_tau_check(cosmo, spec, T35, x35) -> dict:
    """Estimate neglected delta_tau optical-depth fluctuation amplitude at fiducial vs high x_e.

    Reports both H I-only optical depth and total (H I + co-ionized He I) optical depth at 500 eV over 20 cMpc.
    """
    from scipy.special import sici
    res = {}
    for label, n_v, L_v, z_o in [("fiducial_z15", 1.0e-3, 3.0e41, 15.0), ("high_xe_z12", 1.0e-2, 3.0e41, 12.0)]:
        mm = CosmicDawnModel(cosmo, spec, z_on=35.0, z_min=z_o - 0.2, T_k_init=T35, x_e_init=x35,
                             n_tot_cMpc3=n_v, L_mean_erg_s=L_v, r_min_cMpc=0.0,
                             depletion_mode="coionized", n_z_table=100, n_t_int=80)
        # Exact 3D isotropic line-segment average window:
        #   W_los(y) = (1/2) int_{-1}^{1} sinc^2(y mu / 2) dmu = 2 Si(y)/y - 2(1 - cos y)/y^2, y = k * L_ray.
        L_ray = 20.0
        sig_500_hi = float(sigma_hi_verner(500.0))
        sig_500_tot = sig_500_hi + cosmo.f_he * float(sigma_hei_verner(500.0))
        nH_o = float(cosmo.n_h(z_o))
        out = {}
        for k_tag, k_max in [("k2", 2.0), ("k10", 10.0)]:
            k_s = np.geomspace(0.01, k_max, 80 if k_max > 2.0 else 50)
            th = mm.compute_shot_noise_spectra(k_s, z_obs=z_o, n_t_sub=100)
            y = k_s * L_ray
            si, _ = sici(y)
            w_los = 2.0 * si / y - 2.0 * (1.0 - np.cos(y)) / (y * y)
            var_xe_los = float(np.trapezoid(k_s**2 * th["P_xx"] * w_los / (2.0 * np.pi**2), k_s))
            sig_xe_los = np.sqrt(max(var_xe_los, 0.0))
            tau_500_hi = nH_o * (1.0 - th["x_bg"]) * sig_500_hi * (L_ray * MPC_TO_CM / (1.0 + z_o))
            tau_500_tot = nH_o * (1.0 - th["x_bg"]) * sig_500_tot * (L_ray * MPC_TO_CM / (1.0 + z_o))
            rel_dtau_hi = tau_500_hi * sig_xe_los / max(1.0 - th["x_bg"], 1e-6)
            rel_dtau_tot = tau_500_tot * sig_xe_los / max(1.0 - th["x_bg"], 1e-6)
            out[k_tag] = {
                "x_bg": th["x_bg"], "sig_xe_20cMpc_los": float(sig_xe_los),
                "tau_500eV_20cMpc_HI": float(tau_500_hi),
                "tau_500eV_20cMpc_HI_HeI": float(tau_500_tot),
                "rms_delta_exp_minus_tau_500eV_HI": float(rel_dtau_hi),
                "rms_delta_exp_minus_tau_500eV_HI_HeI": float(rel_dtau_tot),
            }
        res[label] = {
            **out["k2"],
            "kmax_2_rms_delta_exp_minus_tau_500eV_HI": out["k2"]["rms_delta_exp_minus_tau_500eV_HI"],
            "kmax_2_rms_delta_exp_minus_tau_500eV_HI_HeI": out["k2"]["rms_delta_exp_minus_tau_500eV_HI_HeI"],
            "kmax_10_sig_xe_20cMpc_los": out["k10"]["sig_xe_20cMpc_los"],
            "kmax_10_rms_delta_exp_minus_tau_500eV_HI": out["k10"]["rms_delta_exp_minus_tau_500eV_HI"],
            "kmax_10_rms_delta_exp_minus_tau_500eV_HI_HeI": out["k10"]["rms_delta_exp_minus_tau_500eV_HI_HeI"],
        }
        print(f"  delta_tau {label}: x_bg={out['k2']['x_bg']:.4e}, tau_500(HI/tot)={out['k2']['tau_500eV_20cMpc_HI']:.3f}/{out['k2']['tau_500eV_20cMpc_HI_HeI']:.3f}, "
              f"rms_HI(k<=2/10)={out['k2']['rms_delta_exp_minus_tau_500eV_HI']:.4e}/{out['k10']['rms_delta_exp_minus_tau_500eV_HI']:.4e}, "
              f"rms_tot(k<=2/10)={out['k2']['rms_delta_exp_minus_tau_500eV_HI_HeI']:.4e}/{out['k10']['rms_delta_exp_minus_tau_500eV_HI_HeI']:.4e}", flush=True)
    return res


def make_figures(th_sum, spectra_z, k_grid, mod_fid, zp_arr, G_arr, r_soft, r_hard, val):
    section("4. Generating figures")
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

    # Fig 1: Auto/cross dimensionless spectra & Rank-1 breaking r_Tx(k) + propagator G(10, z')
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    colors = ["#440154", "#3b528b", "#21918c", "#5ec962", "#d95f02"]
    for c, zv in zip(colors, [25, 20, 15, 12, 10]):
        s = spectra_z[f"z{zv}"]
        dT2 = k_grid**3 * s["P_TT"] / (2 * np.pi**2) / (s["T_bg"] ** 2)
        dx2 = k_grid**3 * s["P_xx"] / (2 * np.pi**2) / (s["x_bg"] ** 2)
        axes[0, 0].loglog(k_grid, dT2, color=c, lw=1.8, label=f"$z={zv}$ ($T_k={s['T_bg']:.0f}$ K)")
        axes[0, 1].loglog(k_grid, dx2, color=c, lw=1.8, label=f"$z={zv}$ ($x_e={s['x_bg']:.1e}$)")
    axes[0, 0].set_ylabel(r"$\Delta^2_{T_k}(k) / \bar{T}_k^2$")
    axes[0, 0].set_xlabel(r"$k\;[\mathrm{cMpc}^{-1}]$")
    axes[0, 0].set_title(r"Kinetic-temperature shot noise ($\bar{n}=10^{-3}\,\mathrm{cMpc}^{-3}$)")
    axes[0, 0].legend(fontsize=8)
    axes[0, 1].set_ylabel(r"$\Delta^2_{x_e}(k) / \bar{x}_e^2$")
    axes[0, 1].set_xlabel(r"$k\;[\mathrm{cMpc}^{-1}]$")
    axes[0, 1].set_title("Free-electron-fraction shot noise")
    axes[0, 1].legend(fontsize=8)

    # Panel (1, 0): Rank-1 breaking r_Tx(k) including H I Ly-alpha cooling + collisional ionization & He I bracket
    axes[1, 0].axhline(1.0, color="k", ls=":", lw=1.4, label=r"Static, single SED (Rank-1: $r_{Tx}\equiv 1$)")
    dc_sub = [r for r in th_sum["duty_cycle_sweep_z15"] if r["f_d"] == 0.1 and r["tau_c_Myr"] in (10.0, 30.0, 100.0)]
    for col_d, r_d in zip(["#1b9e77", "#386cb0", "#7fc97f"], dc_sub):
        axes[1, 0].semilogx(k_grid, r_d["r_Tx"], color=col_d, lw=1.7,
                            label=rf"Fiducial $z=15$, $f_d=0.1$, $\tau_c={r_d['tau_c_Myr']:.0f}$ Myr")
    sh = th_sum["soft_high_xe_decorrelation"]
    k_sh = np.array(sh["k"])
    if "modes" in sh:
        axes[1, 0].semilogx(k_sh, sh["modes"]["coionized"]["r_Tx_dc_10Myr"], color="#d95f02", ls="-", lw=2.1,
                            label=r"Soft EUV+X ($x_e=0.42$, Ly$\alpha$+CI, co-ion.)")
        axes[1, 0].semilogx(k_sh, sh["modes"]["hi_only"]["r_Tx_dc_10Myr"], color="#e7298a", ls="-.", lw=1.7,
                            label=r"Soft EUV+X ($x_e=0.42$, Ly$\alpha$+CI, H I-only)")
        if "coionized_no_coll" in sh["modes"]:
            axes[1, 0].semilogx(k_sh, sh["modes"]["coionized_no_coll"]["r_Tx_dc_10Myr"], color="#d95f02", ls=":", lw=1.4, alpha=0.8,
                                label=r"Soft EUV+X (no Ly$\alpha$/CI, co-ion.)")
    else:
        axes[1, 0].semilogx(k_sh, sh["r_Tx_dc_10Myr"], color="#d95f02", ls="--", lw=2.0,
                            label=r"Soft EUV+X ($x_e=0.42$, $f_d=0.1$, $\tau_c=10$ Myr)")
    axes[1, 0].set_ylabel(r"$r_{T_k x_e}(k)$")
    axes[1, 0].set_xlabel(r"$k\;[\mathrm{cMpc}^{-1}]$")
    axes[1, 0].set_ylim(-0.02, 1.06)
    axes[1, 0].set_title(r"Rank-1 breaking: $T_k$–$x_e$ cross-correlation")
    axes[1, 0].legend(fontsize=6.5, loc="lower left", ncol=1, framealpha=0.92, bbox_to_anchor=(0.01, 0.01))

    # Propagator entries
    axes[1, 1].plot(zp_arr, G_arr[:, 0, 0], lw=1.8, label=r"$G_{TT}(10, z')$")
    axes[1, 1].plot(zp_arr, G_arr[:, 1, 1], lw=1.8, label=r"$G_{xx}(10, z')$")
    axes[1, 1].plot(zp_arr, G_arr[:, 0, 1] * 1e-4, lw=1.8, ls="--", label=r"$10^{-4}\,G_{Tx}(10, z')\;[\mathrm{K}]$")
    axes[1, 1].set_xlabel(r"Emission / impulse redshift $z'$")
    axes[1, 1].set_ylabel("Propagator amplitude")
    axes[1, 1].set_title(r"Coupled $2\times 2$ Green's function $\mathbf{G}(z=10, z')$")
    axes[1, 1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig1_spectra_and_rTx.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Duty cycle sweep + Yukawa telegraph + r_min variance divergence
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))
    ref_row = [r for r in th_sum["duty_cycle_sweep_z15"] if r["f_d"] == 1.0][0]
    ref_P = np.array(ref_row["P_TT"])
    sub = [r for r in th_sum["duty_cycle_sweep_z15"] if r["f_d"] == 0.1]
    for r in sub:
        lbl = r"$\tau_c = \infty$" if r["tau_c_Myr"] == "inf" else rf"$\tau_c = {r['tau_c_Myr']:.0f}$ Myr"
        axes[0].semilogx(k_grid, np.array(r["P_TT"]) / ref_P, lw=1.8, label=lbl)
    axes[0].axhline(0.1, color="k", ls=":", lw=1.2, label=r"Host floor ($f_d=0.1$)")
    axes[0].set_xlabel(r"$k\;[\mathrm{cMpc}^{-1}]$")
    axes[0].set_ylabel(r"$P_{T_k}(k) / P_{T_k}^{\rm active}(k)$")
    axes[0].set_title(r"Duty cycle $f_d=0.1$ at fixed $\bar{\varepsilon}_X$")
    axes[0].legend(fontsize=7.5)

    for r in sub:
        lbl = r"$\tau_c = \infty$" if r["tau_c_Myr"] == "inf" else rf"$\tau_c = {r['tau_c_Myr']:.0f}$ Myr"
        axes[1].semilogx(k_grid, r["r_Tx"], lw=1.8, label=lbl)
    axes[1].set_xlabel(r"$k\;[\mathrm{cMpc}^{-1}]$")
    axes[1].set_ylabel(r"$r_{T_k x_e}(k)$")
    axes[1].set_title(r"Telegraph decorrelation ($f_d=0.1$, $z=15$)")
    axes[1].legend(fontsize=7.5)

    rms = np.array([r["r_min_cMpc"] for r in th_sum["rmin_variance_scaling"] if r["r_min_cMpc"] > 0])
    vrs = np.array([r["var_T_kcap"] for r in th_sum["rmin_variance_scaling"] if r["r_min_cMpc"] > 0])
    axes[2].loglog(rms, vrs, "o-", lw=1.8, label=r"$\sigma^2_{T_k}(k \leq \pi/r_{\min})$")
    axes[2].loglog(rms, vrs[2] * (rms[2] / rms), "k--", lw=1.2, label=r"$\propto r_{\min}^{-1}$")
    axes[2].set_xlabel(r"Inner cutoff $r_{\min}\;[\mathrm{cMpc}]$")
    axes[2].set_ylabel(r"Real-space variance $\sigma_{T_k}^2\;[\mathrm{K}^2]$")
    axes[2].set_title(r"UV divergence of $\sigma_{T_k}^2$ vs $r_{\min}$")
    axes[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_duty_cycle_and_limits.png"), dpi=160)
    plt.close(fig)

    # Fig 3: 4-panel 3D FFT + Direct P2G + Grid convergence + O(dt) Richardson convergence
    fig, axes = plt.subplots(1, 4, figsize=(16.5, 4.1))
    b1 = [r for r in val["breakdown_density_sweep"] if r["n_cMpc3"] == 1.0][0]
    ks1 = np.array(b1["sim"]["k_cMpc"])
    axes[0].errorbar(ks1, b1["ratio_TT"], yerr=np.array(b1["sim"]["P_TT_se"]) / np.array(b1["th_P_TT"]), fmt="o-", ms=4, label=r"$P_{T_k}$ ($n=1, n_t=24$)")
    axes[0].errorbar(ks1, b1["ratio_xx"], yerr=np.array(b1["sim"]["P_xx_se"]) / np.array(b1["th_P_xx"]), fmt="s--", ms=4, label=r"$P_{x_e}$ ($n=1, n_t=24$)")
    dc = val["duty_cycle_validation"]
    axes[0].plot(dc["sim"]["k_cMpc"], dc["ratio_TT"], "^:", ms=4, label=r"$P_{T_k}$ ($f_d=0.2, \tau_c=20$ Myr)")
    axes[0].axhline(1.0, color="k", lw=1.0, ls=":")
    axes[0].set_xscale("log")
    axes[0].set_ylim(0.72, 1.28)
    axes[0].set_xlabel(r"$k\;[\mathrm{cMpc}^{-1}]$")
    axes[0].set_ylabel("Sim / Theory")
    axes[0].set_title(r"3D FFT sim vs propagator ($n_t=24$)")
    axes[0].legend(fontsize=7.2)

    dp = val["direct_realspace_p2g"]
    kd = np.array(dp["k_cMpc"])
    mask_d = kd <= 0.42
    axes[1].plot(kd[mask_d], np.array(dp["ratio_TT"])[mask_d], "o-", ms=4.5, label=r"$P_{T_k}$ direct $1/r^2$")
    axes[1].plot(kd[mask_d], np.array(dp["ratio_xx"])[mask_d], "s--", ms=4.5, label=r"$P_{x_e}$ direct $1/r^2$")
    axes[1].axhline(1.0, color="k", lw=1.0, ls=":")
    axes[1].set_xscale("log")
    axes[1].set_ylim(0.80, 1.38)
    axes[1].set_xlabel(r"$k\;[\mathrm{cMpc}^{-1}]$")
    axes[1].set_ylabel("Direct P2G / Theory")
    axes[1].set_title(r"Direct P2G ($N=28$, no FFT, $k\leq 0.40$)")
    axes[1].legend(fontsize=7.5)

    nc = [r for r in val["convergence_table"] if r["sweep"] == "N"]
    Ns = [r["N"] for r in nc]
    axes[2].plot(Ns, [r["ratio_TT_k056"] for r in nc], "o-", label=r"$P_{T_k}$ ($k=0.56$)")
    axes[2].plot(Ns, [r["ratio_xx_k056"] for r in nc], "s--", label=r"$P_{x_e}$ ($k=0.56$)")
    axes[2].plot(Ns, [r["ratio_TT_k100"] for r in nc], "^:", label=r"$P_{T_k}$ ($k=1.00$)")
    axes[2].axhline(1.0, color="k", lw=1.0, ls=":")
    axes[2].set_xticks(Ns)
    axes[2].set_ylim(0.85, 1.02)
    axes[2].set_xlabel(r"Grid size $N$ ($L=100$ cMpc, $n_t=24$)")
    axes[2].set_ylabel("Sim / Theory")
    axes[2].set_title(rf"Grid convergence (${Ns[0]}^3 \to {Ns[-1]}^3$)")
    axes[2].legend(fontsize=7.5)

    ntc = sorted([r for r in val["convergence_table"] if r["sweep"] == "n_t"], key=lambda r: r["n_t"])
    inv_nt = np.array([1.0 / r["n_t"] for r in ntc])
    yT = np.array([r["ratio_TT_k056"] for r in ntc])
    yx = np.array([r["ratio_xx_k056"] for r in ntc])
    rich_T = 2.0 * yT[-1] - yT[-2] if len(yT) >= 2 else yT[-1]
    rich_x = 2.0 * yx[-1] - yx[-2] if len(yx) >= 2 else yx[-1]
    axes[3].plot(inv_nt, yT, "o-", label=r"$P_{T_k}$ ($k=0.56$)")
    axes[3].plot(inv_nt, yx, "s--", label=r"$P_{x_e}$ ($k=0.56$)")
    axes[3].plot([0.0, inv_nt[-2]], [rich_T, yT[-2]], "k:", lw=1.2, label=rf"Rich. $P_T$: {rich_T:.4f}")
    axes[3].plot([0.0, inv_nt[-2]], [rich_x, yx[-2]], "r:", lw=1.2, label=rf"Rich. $P_x$: {rich_x:.4f}")
    axes[3].axhline(1.0, color="k", lw=0.9)
    axes[3].set_xlim(0.0, 0.045)
    axes[3].set_ylim(0.86, 1.02)
    axes[3].set_xlabel(r"$1/n_t$ ($n_t=96, 48, 24$)")
    axes[3].set_ylabel("Sim / Theory")
    axes[3].set_title(r"$\mathcal{O}(\Delta t)$ convergence to 1.000")
    axes[3].legend(fontsize=7.2, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_sim_validation_and_convergence.png"), dpi=160)
    plt.close(fig)

    # Fig 4: Perturbative breakdown regime (co-ionized primary + H I-only He-treatment bracket)
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.4))
    bd = val["breakdown_density_sweep"]
    ns = np.array([r["n_cMpc3"] for r in bd])
    sigT = np.array([r["sim"]["T_std_mean"] / r["sim"]["T_mean"] for r in bd])
    rTT_03 = np.array([r["ratio_TT"][5] for r in bd])
    rxx_03 = np.array([r["ratio_xx"][5] for r in bd])
    rTT_10 = np.array([r["ratio_TT"][9] for r in bd])
    rxx_10 = np.array([r["ratio_xx"][9] for r in bd])

    axes[0].loglog(ns, rTT_03, "o-", color="#1f77b4", label=r"$P_{T_k}$ ($k=0.31$, co-ion.)")
    axes[0].loglog(ns, rxx_03, "s--", color="#ff7f0e", label=r"$P_{x_e}$ ($k=0.31$, co-ion.)")
    axes[0].loglog(ns, rTT_10, "^-", color="#2ca02c", alpha=0.85, label=r"$P_{T_k}$ ($k=1.00$, co-ion.)")
    axes[0].loglog(ns, rxx_10, "v--", color="#d62728", alpha=0.85, label=r"$P_{x_e}$ ($k=1.00$, co-ion.)")
    if "breakdown_density_sweep_hi_only" in val:
        bdh = val["breakdown_density_sweep_hi_only"]
        nsh = np.array([r["n_cMpc3"] for r in bdh])
        rTT_10h = np.array([r["ratio_TT"][9] for r in bdh])
        rxx_10h = np.array([r["ratio_xx"][9] for r in bdh])
        axes[0].fill_between(ns, rTT_10, rTT_10h, color="#2ca02c", alpha=0.14, label=r"He I band ($k=1.00$)")
        axes[0].fill_between(ns, rxx_10, rxx_10h, color="#d62728", alpha=0.14)
        axes[0].loglog(nsh, rTT_10h, ":", color="#2ca02c", lw=1.2)
        axes[0].loglog(nsh, rxx_10h, ":", color="#d62728", lw=1.2)
    axes[0].axhline(1.0, color="k", ls=":", lw=1.0)
    axes[0].axhspan(0.8, 1.2, color="gray", alpha=0.12, label=r"$\pm 20\%$ accuracy band")
    axes[0].set_xlabel(r"Comoving source density $\bar{n}\;[\mathrm{cMpc}^{-3}]$")
    axes[0].set_ylabel("Nonlinear 3D sim / Linear theory")
    axes[0].set_title(r"Perturbative breakdown (depl. + Ly$\alpha$/CI, $z=15$)")
    axes[0].legend(fontsize=7.2, loc="lower right")

    axes[1].loglog(sigT, rTT_03, "o-", color="#1f77b4", label=r"$P_{T_k}$ ($k=0.31$, co-ion.)")
    axes[1].loglog(sigT, rxx_03, "s--", color="#ff7f0e", label=r"$P_{x_e}$ ($k=0.31$, co-ion.)")
    if "breakdown_density_sweep_hi_only" in val:
        sigTh = np.array([r["sim"]["T_std_mean"] / r["sim"]["T_mean"] for r in bdh])
        axes[1].loglog(sigTh, [r["ratio_TT"][5] for r in bdh], "o:", color="#1f77b4", alpha=0.6, ms=3.5, label=r"$P_{T_k}$ ($k=0.31$, H I-only)")
        axes[1].loglog(sigTh, [r["ratio_xx"][5] for r in bdh], "s:", color="#ff7f0e", alpha=0.6, ms=3.5, label=r"$P_{x_e}$ ($k=0.31$, H I-only)")
    axes[1].axhline(1.0, color="k", ls=":", lw=1.0)
    axes[1].axhspan(0.8, 1.2, color="gray", alpha=0.12)
    axes[1].set_xlabel(r"Real-space RMS fluctuation $\sigma_{T_k} / \langle T_k \rangle$")
    axes[1].set_ylabel("Nonlinear 3D sim / Linear theory")
    axes[1].set_title("Breakdown vs fluctuation amplitude")
    axes[1].legend(fontsize=7.5, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig4_breakdown_regime.png"), dpi=160)
    plt.close(fig)
    print("  Saved fig1..fig4 in", HERE, flush=True)


def main():
    t_start = time.time()
    cosmo = Cosmology()
    unh = integrate_unheated_background(cosmo)
    T35, x35 = float(unh.sol(35.0)[0]), float(unh.sol(35.0)[1])
    run_limits_and_consistency(cosmo, T35, x35)
    th_sum, spectra_z, k_grid, mod_fid, zp_arr, G_arr, r_soft, r_hard = run_theory_suite(cosmo, T35, x35)
    if "--theory-only" in sys.argv:
        print(f"\nLIMITS + THEORY DONE in {(time.time() - t_start)/60.0:.2f} min.", flush=True)
        return
    val = run_validation_suite(cosmo, T35, x35)
    make_figures(th_sum, spectra_z, k_grid, mod_fid, zp_arr, G_arr, r_soft, r_hard, val)
    print(f"\nALL DONE in {(time.time() - t_start)/60.0:.2f} min.", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Run all analytical checks, published kglobal/PIC benchmarks, phase maps,
dual-definition comparisons, collisional thermalization separation, grid-invariance
audits, and convergence tables for PC-007892 (single-threaded, <2 GB RAM).

All collisionless pure-Fermi headline fractions (phase maps, Arnold+21 1D
benchmark, Da+26 2-zone hot onset, open-sheet transient, closure & cap scans)
are computed directly from exact analytical continuum spectra using the
grid-independent, window-free, energy-conserving continuum Hellinger metric
H^2(p_E, q_E), and verified against converged 1D/2D Chang-Cooper M-matrix and
2nd-order PDE solvers.
"""
from __future__ import annotations

import json
import os
import time
import numpy as np
from scipy import sparse, special
from scipy.sparse.linalg import spsolve, factorized

# Enforce 1-thread BLAS before importing numpy-heavy scipy routines
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(var, "1")

import fp_model as fp

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)

DW_DIR_BASE = 0.05
DT_DIR_BASE = DW_DIR_BASE / 1.5
EXACT_NE = 2000
EXACT_WMIN_FAC = 1e-4
EXACT_WMAX_FAC = 2e4


def _exact_pure_fermi_quad(T_inj: float, lam: float, N_E: int = EXACT_NE,
                           wmin_fac: float = EXACT_WMIN_FAC,
                           wmax_fac: float = EXACT_WMAX_FAC):
    """Evaluate exact pure-Fermi spectrum on dimensionless scaled quadrature grid."""
    W, edges, dW = fp.build_log_grid(N_E, wmin_fac * T_inj, wmax_fac * T_inj)
    F = fp.exact_pure_fermi_F(W, T_inj, lam)
    N_q = float(np.sum(F * dW))
    W_q = float(np.sum(W * F * dW))
    return W, edges, dW, F, N_q, W_q


def _solve_coupled_second_order_xi(N_E: int, W_min: float, W_max: float,
                                   T_e0: float, dT_dir: float, lam: float,
                                   nu_c: float, W_par: float = 0.0) -> dict:
    """2nd-order centered-in-xi = ln(W) solver for steady coupled Fermi+E_par+Coulomb PDE."""
    T_inj = T_e0 + dT_dir
    xi_e = np.linspace(np.log(W_min), np.log(W_max), N_E + 1)
    dxi = xi_e[1] - xi_e[0]
    xi = 0.5 * (xi_e[:-1] + xi_e[1:])
    W = np.exp(xi)
    Wf = np.exp(xi_e[1:-1])
    x = W / T_inj
    G_inj = (2.0 / np.sqrt(np.pi)) * (x ** 1.5) * np.exp(-np.minimum(x, 700.0))
    G_inj /= np.sum(G_inj * dxi)
    D_f = 2.0 * nu_c * (T_inj ** 2.5) * (Wf ** -0.5) * (0.5 * special.gammainc(1.5, Wf / T_inj))
    A_f = D_f / (Wf * Wf)
    g_eq_xi = 1.5 - (W[1:] - W[:-1]) / (T_inj * dxi)
    B_f = (lam + W_par / Wf) + A_f * g_eq_xi
    cL = 0.5 * B_f + A_f / dxi
    cR = 0.5 * B_f - A_f / dxi
    diag = np.ones(N_E)
    diag[:-1] += cL / dxi
    diag[1:] -= cR / dxi
    M = sparse.diags([-cL / dxi, diag, cR / dxi], [-1, 0, 1], format="csc")
    G = spsolve(M, G_inj)
    W_m = float(np.sum(W * G * dxi))
    G_f = 0.5 * (G[:-1] + G[1:])
    dWc = W[1:] - W[:-1]
    P_F = float(np.sum(lam * G_f * dWc))
    J_c = A_f * (g_eq_xi * G_f - (G[1:] - G[:-1]) / dxi)
    P_coll = -float(np.sum(J_c * dWc))
    dW_in = 1.5 * dT_dir + P_F
    J_tot = cL * G[:-1] + cR * G[1:]
    e_err = abs(float(np.sum(W * G_inj * dxi)) + float(np.sum(dWc * J_tot)) - W_m) / max(W_m, 1e-30)
    return {
        "W_tot": W_m, "P_fermi": P_F, "P_coll_to_bath": P_coll,
        "coll_reprocessed_frac_of_gain_pct": 100.0 * P_coll / max(dW_in, 1e-30),
        "energy_err": e_err,
    }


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

    # Closed-box pure collisional relaxation of exact collisionless Fermi spectrum
    W_rel, _, dW_rel = fp.build_log_grid(800, 1e-5, 200.0)
    F_src_rel = fp.exact_pure_fermi_F(W_rel, T_e0, 0.45)
    td_rel = fp.solve_1d_timedep(
        N_E=800, W_min=1e-5, W_max=200.0, T_e0=T_e0, t_end=10.0, dt=0.02,
        nu_c_func=lambda t: 1.0, T_bg_func=lambda t: T_e0, closed_box=True, F_init=F_src_rel,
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

    # 1d. High-beta_e thermal-bulk limit (closed-box firehose-regulated, firehose_cap = 0.10)
    high_beta = []
    for beta_e in [0.005, 0.02, 0.1, 0.5, 2.0, 10.0]:
        Te0 = 0.5 * beta_e
        W0_b = 1.5 * Te0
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
    lam_b = 0.20
    p_aniso_ex = 1.0 + 1.0 / (3.0 * lam_b)
    p_iso_ex = 1.0 + 1.0 / lam_b
    for nu_sc in [0.0, 0.2, 1.0, 5.0, 20.0, 100.0]:
        s2 = fp.solve_2d_steady(N_E=240, N_mu=64, W_min=1e-4, W_max=200.0, T_e0=T_e0, Lambda=lam_b, nu_sc=nu_sc)
        p_fit = fp.measure_power_law_index(s2["W"], s2["F"], 8.0 * T_e0, 80.0 * T_e0)
        dd = fp.fit_dual_maxwellian_kappa(s2["W"], s2["dW"], s2["F"], E0=W0)
        dm = fp.core_maxwellian_excess(s2["W"], s2["dW"], s2["F"], E0=W0)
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

    # 1f. Exact scale-invariance of f_nt,E vs beta_e-dependence of f_nt,gain on exact continuum spectrum
    gain_scaling = []
    lam_gs = 1.0 / 2.2
    T_ref = 0.0625 + DT_DIR_BASE
    W_r, _, dW_r, F_r, _, _ = _exact_pure_fermi_quad(T_ref, lam_gs)
    dp_ref = fp.fit_dual_maxwellian_kappa_pinned(W_r, dW_r, F_r, T_M_pin=T_ref, E0=1.5 * 0.0625)
    dd_ref = fp.fit_dual_maxwellian_kappa(W_r, dW_r, F_r, E0=1.5 * 0.0625)
    for beta_e in [0.005, 0.02, 0.05, 0.125, 0.30]:
        Te0 = 0.5 * beta_e
        W0_g = 1.5 * Te0
        T_inj_g = Te0 + DT_DIR_BASE
        W_g, _, dW_g, F_g, _, _ = _exact_pure_fermi_quad(T_inj_g, lam_gs)
        dp_g = fp.fit_dual_maxwellian_kappa_pinned(W_g, dW_g, F_g, T_M_pin=T_inj_g, E0=W0_g)
        dd_g = fp.fit_dual_maxwellian_kappa(W_g, dW_g, F_g, E0=W0_g)
        g_pin_exact = fp.exact_gain_partition(dp_ref["f_nt_E_pinned"], dp_ref["f_nt_n_pinned"], lam_gs, W0_g, DW_DIR_BASE)
        g_free_exact = fp.exact_gain_partition(dd_ref["f_nt_E_A21"], dd_ref["f_nt_n_A21"], lam_gs, W0_g, DW_DIR_BASE)
        gain_scaling.append({
            "beta_e": beta_e, "rho_W0_over_dWdir": W0_g / DW_DIR_BASE,
            "f_nt_E_pinned_pct": 100.0 * dp_g["f_nt_E_pinned"],
            "f_nt_n_pinned_pct": 100.0 * dp_g["f_nt_n_pinned"],
            "f_nt_gain_pinned_pct": 100.0 * dp_g["f_nt_gain_pinned"],
            "f_nt_gain_pinned_analytic_pct": 100.0 * g_pin_exact,
            "f_nt_E_free_pct": 100.0 * dd_g["f_nt_E_A21"],
            "f_nt_gain_free_pct": 100.0 * dd_g["f_nt_gain_net_A21"],
            "f_nt_gain_free_analytic_pct": 100.0 * g_free_exact,
            "E_fit_over_W_pinned": dp_g["E_fit_over_W_tot"],
        })
    res["gain_partition_scaling"] = gain_scaling
    return res


def run_benchmarks() -> dict:
    """Test 2: Quantitative benchmarks against digitized Arnold+21, Da+26, and PIC/obs points."""
    with open(os.path.join(OUT_DIR, "digitized_benchmarks.json")) as f:
        bm = json.load(f)

    # 2a. Arnold+21 (2011.01147) guide-field scan at beta = 0.25 (beta_e = 0.125, T_e0 = 0.0625)
    # 1D th & dp evaluated on exact analytical pure-Fermi spectra (converged continuum);
    # 2D nu_sc=8 evaluated with 2D guiding-center PDE.
    T_e0 = 0.0625
    W0 = 1.5 * T_e0
    dT_dir_flat = (0.145 - W0) / 1.5
    T_inj_flat = T_e0 + dT_dir_flat
    a21_comp = []
    for row in bm["arnold2021_fig3_4"]:
        bg = row["Bg_B0"]
        # (i) Zero-tuned-slope 1D exact continuum prediction (tau_r/tau_esc0 = 2.2)
        lam_th = fp.g_fermi(bg) / 2.2
        W_th, _, dW_th, F_th, _, Wtot_th = _exact_pure_fermi_quad(T_inj_flat, lam_th)
        dd_th = fp.fit_dual_maxwellian_kappa(W_th, dW_th, F_th, E0=W0)
        dp_th = fp.fit_dual_maxwellian_kappa_pinned(W_th, dW_th, F_th, T_M_pin=T_inj_flat, E0=W0)
        dm_th = fp.core_maxwellian_excess(W_th, dW_th, F_th, E0=W0, T_inj=T_inj_flat)

        # (ii) Exact-delta' & W_th diagnostic (exact continuum spectrum)
        lam_dp = 1.0 / (row["delta_p"] - 1.0)
        T_inj_dp = row["W_th"] / 1.5
        W_dp, _, dW_dp, F_dp, _, Wtot_dp = _exact_pure_fermi_quad(T_inj_dp, lam_dp)
        dd_dp = fp.fit_dual_maxwellian_kappa(W_dp, dW_dp, F_dp, E0=W0)
        dp_dp = fp.fit_dual_maxwellian_kappa_pinned(W_dp, dW_dp, F_dp, T_M_pin=T_inj_dp, E0=W0)
        dm_dp = fp.core_maxwellian_excess(W_dp, dW_dp, F_dp, E0=W0, T_inj=T_inj_dp)

        # (iii) Single-kappa observational upper-bound estimate 3/(2 kappa) with kappa = delta' - 0.5
        kap_obs = row["delta_p"] - 0.5
        f_1k_renorm = fp.single_kappa_nt_frac_renorm(kap_obs)
        f_1k_h23 = fp.single_kappa_nt_frac_h23(kap_obs)

        # (iv) 2D partial-anisotropy check at nu_sc = 8.0 (2nd-order TVD, 240x48)
        s2 = fp.solve_2d_steady(N_E=240, N_mu=48, W_min=1e-4, W_max=400.0, T_e0=T_e0,
                                dT_dir=dT_dir_flat, Lambda=lam_th, nu_sc=8.0)
        p_2d = fp.measure_power_law_index(s2["W"], s2["F"], 1.5, 20.0)
        dd_2d = fp.fit_dual_maxwellian_kappa(s2["W"], s2["dW"], s2["F"], E0=W0)
        dp_2d = fp.fit_dual_maxwellian_kappa_pinned(s2["W"], s2["dW"], s2["F"], T_M_pin=T_inj_flat, E0=W0)
        F_fh_2d = s2["Ppar_minus_Pperp_over_Bx2_4pi"] / (1.0 + bg * bg)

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
            "model_th_W_tot": 0.145 / (1.0 - lam_th),
            "model_th_f_nt_E_A21_pct": 100.0 * dd_th["f_nt_E_A21"],
            "model_th_f_nt_E_pinned_pct": 100.0 * dp_th["f_nt_E_pinned"],
            "model_th_f_nt_n_pinned_pct": 100.0 * dp_th["f_nt_n_pinned"],
            "model_th_f_nt_gain_pinned_pct": 100.0 * dp_th["f_nt_gain_pinned"],
            "model_th_f_nt_gain_H14_pinned_pct": 100.0 * dp_th["f_nt_gain_H14_pinned"],
            "model_th_E_fit_over_W_pinned": dp_th["E_fit_over_W_tot"],
            "model_th_hellinger_E_pinned": dp_th["hellinger_E_pinned"],
            "model_th_f_nt_E_over_Tinj_pct": 100.0 * dm_th["f_nt_E_over_Tinj"],
            "model_th_f_nt_n_over_Tinj_pct": 100.0 * dm_th["f_nt_n_over_Tinj"],
            "model_th_f_nt_n_A21_pct": 100.0 * dd_th["f_nt_n_A21"],
            "model_th_f_nt_E_Mtail_pct": 100.0 * dm_th["f_nt_E_Mtail"],
            "model_th_f_nt_gain_net_pct": 100.0 * dd_th["f_nt_gain_net_A21"],
            "model_th_f_nt_gain_H14_pct": 100.0 * dd_th["f_nt_gain_H14_A21"],
            "model_th_T_M_free": dd_th["T_M"],
            "model_th_T_inj": T_inj_flat,
            "model_th_kappa_pinned": dp_th["kappa"],
            "model_th_kappa_free": dd_th["kappa"],
            "model_dp_Lambda": lam_dp,
            "model_dp_W_tot": row["W_th"] / (1.0 - lam_dp),
            "model_dp_f_nt_E_A21_pct": 100.0 * dd_dp["f_nt_E_A21"],
            "model_dp_f_nt_E_pinned_pct": 100.0 * dp_dp["f_nt_E_pinned"],
            "model_dp_f_nt_gain_pinned_pct": 100.0 * dp_dp["f_nt_gain_pinned"],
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
            "model_2d_nusc8_Tpar_Tperp": s2["Tpar_over_Tperp"],
            "model_2d_nusc8_F_firehose_e": F_fh_2d,
        })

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
    f_gain_dp_free_rmse = float(np.sqrt(np.mean([(r["model_dp_f_nt_gain_net_pct"] - r["A21_f_nt_gain_derived_pct"])**2 for r in a21_comp])))
    f_gain_dp_pin_rmse = float(np.sqrt(np.mean([(r["model_dp_f_nt_gain_pinned_pct"] - r["A21_f_nt_gain_derived_pct"])**2 for r in a21_comp])))
    f_gain_2d_pin_rmse = float(np.sqrt(np.mean([(r["model_2d_nusc8_f_nt_gain_pinned_pct"] - r["A21_f_nt_gain_derived_pct"])**2 for r in a21_comp])))

    # 2b. Da+26 (2609.12215) time-varying guide-field hot-onset run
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

    # (i) Homogeneous closed box (exact theorem: Maxwellian -> hotter Maxwellian, f_nt == 0;
    #     PDE run retained to show upwind numerical diffusion shrinking as O(N_E^-1))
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
        Fm_exact = fp.maxwellian_F(td_hom["W"], Te)
        Fm_exact /= np.sum(Fm_exact * td_hom["dW"])
        L1_to_M = float(np.sum(np.abs(Fs - Fm_exact) * td_hom["dW"]))
        tf = fp.threshold_fractions(td_hom["W"], td_hom["dW"], Fs, W_th_late_hom, mult=3.0)
        dd_ex = fp.fit_dual_maxwellian_kappa(td_hom["W"], td_hom["dW"], Fm_exact, E0=1.5 * 0.03125) if ts >= 9.5 else None
        rows_hom.append({
            "t": ts, "Bg_Bx": da_bg(ts), "Te": Te, "Te_over_Te0": Te / 0.03125,
            "f_n_gt3Wlate": tf["f_n_gt_cut"],
            "L1_pde_to_Maxwellian": L1_to_M,
            "f_nt_E_exact_theorem_pct": 100.0 * dd_ex["f_nt_E_A21"] if dd_ex else 0.0,
        })
    da_runs["homogeneous_closed_box"] = {
        "snapshots": rows_hom, "energy_err": td_hom["energy_err"],
        "particle_err": td_hom["particle_err"],
        "note": "Exact theorem: uniform multiplicative alpha(t)*W maps Maxwellian -> hotter Maxwellian (f_nt == 0 identically).",
    }

    # (ii) Exact continuum method-of-characteristics 2-zone model (pure Fermi & ambipolar trapping)
    W_da, _, dW_da = fp.build_log_grid(1600, 1e-5, 100.0)
    r_esc = 0.35
    for label, trap_frac in [("two_zone_pure_fermi", 0.0), ("two_zone_ambipolar_trap", 0.25)]:
        F_end = fp.exact_da26_2zone_F(W_da, 17.0, trap_frac=trap_frac, alpha0=0.26, r_esc=r_esc, T0=0.03125, n_quad=48)
        W_th_late_2z = float(np.sum(W_da * F_end * dW_da))
        rows_2z = []
        for ts in save_ts:
            Fs = fp.exact_da26_2zone_F(W_da, ts, trap_frac=trap_frac, alpha0=0.26, r_esc=r_esc, T0=0.03125, n_quad=48)
            Wm = float(np.sum(W_da * Fs * dW_da))
            Te = (2.0 / 3.0) * Wm
            tf = fp.threshold_fractions(W_da, dW_da, Fs, W_th_late_2z, mult=3.0)
            dd = fp.fit_dual_maxwellian_kappa(W_da, dW_da, Fs, E0=1.5 * 0.03125) if ts >= 9.5 else None
            dp = fp.fit_dual_maxwellian_kappa_pinned(W_da, dW_da, Fs, T_M_pin=0.03125, E0=1.5 * 0.03125) if ts >= 9.5 else None
            dm = fp.core_maxwellian_excess(W_da, dW_da, Fs, E0=1.5 * 0.03125, T_inj=0.03125) if ts >= 9.5 else None
            rows_2z.append({
                "t": ts, "Bg_Bx": da_bg(ts), "Te": Te, "Te_over_Te0": Te / 0.03125,
                "f_n_gt3Wlate": tf["f_n_gt_cut"],
                "f_E_gt3Wlate": tf["f_E_gt_cut"],
                "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"] if dd else 0.0,
                "f_nt_E_pinned_pct": 100.0 * dp["f_nt_E_pinned"] if dp else 0.0,
                "f_nt_gain_pinned_pct": 100.0 * dp["f_nt_gain_pinned"] if dp else 0.0,
                "f_nt_E_over_T0_pct": 100.0 * dm["f_nt_E_over_Tinj"] if dm else 0.0,
                "f_nt_E_Mtail_pct": 100.0 * dm["f_nt_E_Mtail"] if dm else 0.0,
                "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"] if dd else 0.0,
                "kappa_pinned": dp["kappa"] if dp else None,
                "kappa_free": dd["kappa"] if dd else None,
            })
        da_runs[label] = {
            "snapshots": rows_2z,
            "W_late_sep": W_th_late_2z,
            "alpha0_act": 0.26, "r_esc": r_esc, "trap_frac": trap_frac,
            "Lambda_act_high_Bg": 0.26 * fp.g_fermi(0.70) / r_esc,
            "Lambda_act_low_Bg": 0.26 * fp.g_fermi(0.16) / r_esc,
            "Lambda_act_low_Bg_eff": 0.26 * (1.0 - trap_frac) * fp.g_fermi(0.16) / r_esc,
            "N_sep_end": float(np.sum(F_end * dW_da)),
            "method": "exact_continuum_characteristics",
        }

    x_da = 3.0 * 1.5 * 0.0568 / 0.03125
    maxw_tail_init_3W = float(special.gammaincc(1.5, x_da))
    x_da_T = 3.0 * 0.0568 / 0.03125
    maxw_tail_init_3T = float(special.gammaincc(1.5, x_da_T))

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
            "note": "At equivalent p=5.64 (bg~0.65), dual M+k source in A21 has only 9.8% NT energy vs 29.2% single-kappa.",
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
            "f_nt_gain_dp_free_RMSE_pp": f_gain_dp_free_rmse,
            "f_nt_gain_dp_pin_RMSE_pp": f_gain_dp_pin_rmse,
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
    """Test 3: Source partition phase diagrams (exact continuum), dual-def, Coulomb thermalization, 2D."""
    maps = {}

    betas = [0.005, 0.02, 0.05, 0.125, 0.30, 1.0, 3.0]
    bgs = [0.0, 0.15, 0.30, 0.50, 0.75, 1.0, 1.5]
    grid_uncapped = []
    grid_fh_steady = []
    grid_bx_steady = []

    for beta_e in betas:
        Te0 = 0.5 * beta_e
        W0 = 1.5 * Te0
        T_inj = Te0 + DT_DIR_BASE
        W_inj = W0 + DW_DIR_BASE
        for bg in bgs:
            lam_geo = fp.g_fermi(bg) / 2.2
            W_u, _, dW_u, F_u, _, Wq_u = _exact_pure_fermi_quad(T_inj, lam_geo)
            W_ex_u = W_inj / (1.0 - lam_geo)
            dW_u_tot = W_ex_u - W0
            dW_u_fermi = lam_geo * W_ex_u
            dd_u = fp.fit_dual_maxwellian_kappa(W_u, dW_u, F_u, E0=W0)
            dp_u = fp.fit_dual_maxwellian_kappa_pinned(W_u, dW_u, F_u, T_M_pin=T_inj, E0=W0)
            dm_u = fp.core_maxwellian_excess(W_u, dW_u, F_u, E0=W0, T_inj=T_inj)
            grid_uncapped.append({
                "beta_e": beta_e, "Bg_B0": bg, "Lambda": lam_geo,
                "W_tot": W_ex_u, "dW_tot": dW_u_tot, "dW_Fermi": dW_u_fermi,
                "dW_over_Bx2_budget": dW_u_tot / 0.50,
                "exceeds_firehose_cap": bool(dW_u_fermi > 0.25 * (1.0 + bg * bg)),
                "exceeds_Bx2_budget": bool(dW_u_tot > 0.50),
                "fermi_share_gain_pct": 100.0 * dW_u_fermi / max(dW_u_tot, 1e-30),
                "direct_share_gain_pct": 100.0 * DW_DIR_BASE / max(dW_u_tot, 1e-30),
                "f_nt_E_A21_pct": 100.0 * dd_u["f_nt_E_A21"],
                "f_nt_E_pinned_pct": 100.0 * dp_u["f_nt_E_pinned"],
                "f_nt_n_pinned_pct": 100.0 * dp_u["f_nt_n_pinned"],
                "f_nt_gain_pinned_pct": 100.0 * dp_u["f_nt_gain_pinned"],
                "f_nt_gain_H14_pinned_pct": 100.0 * dp_u["f_nt_gain_H14_pinned"],
                "E_fit_over_W_pinned": dp_u["E_fit_over_W_tot"],
                "hellinger_E_pinned": dp_u["hellinger_E_pinned"],
                "f_nt_E_over_Tinj_pct": 100.0 * dm_u["f_nt_E_over_Tinj"],
                "f_nt_gain_over_Tinj_pct": 100.0 * dm_u["f_nt_gain_over_Tinj"],
                "f_nt_n_A21_pct": 100.0 * dd_u["f_nt_n_A21"],
                "f_nt_gain_net_pct": 100.0 * dd_u["f_nt_gain_net_A21"],
                "f_nt_gain_H14_pct": 100.0 * dd_u["f_nt_gain_H14_A21"],
                "f_nt_E_Mtail_pct": 100.0 * dm_u["f_nt_E_Mtail"],
                "f_nt_1k_renorm_pct": 100.0 * dd_u["f_nt_1k_renorm"],
                "f_nt_1k_h23_pct": 100.0 * dd_u["f_nt_1k_h23"],
                "kappa_pinned": dp_u["kappa"],
                "kappa_dual": dd_u["kappa"],
                "kappa_single": dd_u["kappa_single"],
                "quad_energy_err": abs(Wq_u - W_ex_u) / W_ex_u,
            })

            # Firehose-capped steady state: dW_cap = 0.25 * (1 + bg^2)
            dW_cap = 0.25 * (1.0 + bg * bg)
            lam_cap = dW_cap / (W_inj + dW_cap)
            lam_eff = min(lam_geo, lam_cap)
            if abs(lam_eff - lam_geo) < 1e-15:
                W_ex_s, dW_s, dW_s_f, Wq_s = W_ex_u, dW_u_tot, dW_u_fermi, Wq_u
                dd_s, dp_s, dm_s = dd_u, dp_u, dm_u
            else:
                W_s, _, dW_sg, F_s, _, Wq_s = _exact_pure_fermi_quad(T_inj, lam_eff)
                W_ex_s = W_inj / (1.0 - lam_eff)
                dW_s = W_ex_s - W0
                dW_s_f = lam_eff * W_ex_s
                dd_s = fp.fit_dual_maxwellian_kappa(W_s, dW_sg, F_s, E0=W0)
                dp_s = fp.fit_dual_maxwellian_kappa_pinned(W_s, dW_sg, F_s, T_M_pin=T_inj, E0=W0)
                dm_s = fp.core_maxwellian_excess(W_s, dW_sg, F_s, E0=W0, T_inj=T_inj)

            grid_fh_steady.append({
                "beta_e": beta_e, "Bg_B0": bg, "Lambda_geo": lam_geo, "Lambda_cap": lam_cap,
                "Lambda_eff": lam_eff, "p_eff": 1.0 + 1.0 / lam_eff,
                "firehose_active": bool(lam_cap < lam_geo),
                "W_tot": W_ex_s, "dW_tot": dW_s, "dW_Fermi": dW_s_f,
                "dW_over_W0": dW_s / W0,
                "dW_over_Bx2_budget": dW_s / 0.50,
                "fermi_share_gain_pct": 100.0 * dW_s_f / max(dW_s, 1e-30),
                "direct_share_gain_pct": 100.0 * DW_DIR_BASE / max(dW_s, 1e-30),
                "f_nt_E_A21_pct": 100.0 * dd_s["f_nt_E_A21"],
                "f_nt_E_pinned_pct": 100.0 * dp_s["f_nt_E_pinned"],
                "f_nt_n_pinned_pct": 100.0 * dp_s["f_nt_n_pinned"],
                "f_nt_gain_pinned_pct": 100.0 * dp_s["f_nt_gain_pinned"],
                "f_nt_gain_H14_pinned_pct": 100.0 * dp_s["f_nt_gain_H14_pinned"],
                "E_fit_over_W_pinned": dp_s["E_fit_over_W_tot"],
                "hellinger_E_pinned": dp_s["hellinger_E_pinned"],
                "kappa_pinned": dp_s["kappa"],
                "kappa_dual": dd_s["kappa"],
                "f_nt_gain_net_pct": 100.0 * dd_s["f_nt_gain_net_A21"],
                "f_nt_gain_H14_pct": 100.0 * dd_s["f_nt_gain_H14_A21"],
                "f_nt_E_over_Tinj_pct": 100.0 * dm_s["f_nt_E_over_Tinj"],
                "f_nt_gain_over_Tinj_pct": 100.0 * dm_s["f_nt_gain_over_Tinj"],
                "quad_energy_err": abs(Wq_s - W_ex_s) / W_ex_s,
            })

            # Pure B_x^2 free-energy cap: dW_cap_Bx = 0.25 (independent of bg)
            lam_bx = min(lam_geo, 0.25 / (W_inj + 0.25))
            if abs(lam_bx - lam_eff) < 1e-15:
                W_ex_b, dW_b, dp_b, dd_b = W_ex_s, dW_s, dp_s, dd_s
            else:
                W_b, _, dW_bg, F_b, _, _ = _exact_pure_fermi_quad(T_inj, lam_bx)
                W_ex_b = W_inj / (1.0 - lam_bx)
                dW_b = W_ex_b - W0
                dd_b = fp.fit_dual_maxwellian_kappa(W_b, dW_bg, F_b, E0=W0)
                dp_b = fp.fit_dual_maxwellian_kappa_pinned(W_b, dW_bg, F_b, T_M_pin=T_inj, E0=W0)
            grid_bx_steady.append({
                "beta_e": beta_e, "Bg_B0": bg, "Lambda_eff": lam_bx,
                "p_eff": 1.0 + 1.0 / lam_bx, "cap_active": bool(0.25 / (W_inj + 0.25) < lam_geo),
                "W_tot": W_ex_b, "dW_tot": dW_b,
                "f_nt_E_pinned_pct": 100.0 * dp_b["f_nt_E_pinned"],
                "f_nt_gain_pinned_pct": 100.0 * dp_b["f_nt_gain_pinned"],
                "f_nt_gain_net_pct": 100.0 * dd_b["f_nt_gain_net_A21"],
            })

    maps["beta_bg_uncapped"] = grid_uncapped
    maps["beta_bg_firehose_steady"] = grid_fh_steady
    maps["beta_bg_free_energy_cap_steady"] = grid_bx_steady
    maps["beta_e_firehose_crit_by_bg"] = {
        f"{bg:g}": fp.beta_e_firehose_crit(bg, tau_r_over_esc=2.2, dW_dir=DW_DIR_BASE, c_fh=0.5)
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
            Te0_s = 0.5 * be
            W0_s = 1.5 * Te0_s
            dWd = float(dW_fn(be))
            T_inj_s = Te0_s + dWd / 1.5
            W_s, _, dW_s, F_ex_s, _, _ = _exact_pure_fermi_quad(T_inj_s, lam0_s)
            dp_s2 = fp.fit_dual_maxwellian_kappa_pinned(W_s, dW_s, F_ex_s, T_M_pin=T_inj_s, E0=W0_s)
            dd_s2 = fp.fit_dual_maxwellian_kappa(W_s, dW_s, F_ex_s, E0=W0_s)
            rows_s.append({
                "beta_e": be, "dW_dir": dWd,
                "f_nt_E_pinned_pct": 100.0 * dp_s2["f_nt_E_pinned"],
                "f_nt_gain_pinned_pct": 100.0 * dp_s2["f_nt_gain_pinned"],
                "f_nt_gain_net_pct": 100.0 * dd_s2["f_nt_gain_net_A21"],
            })
        dwdir_sens.append({"closure": label, "points": rows_s})
    maps["dW_dir_closure_sensitivity"] = dwdir_sens

    # Merger-to-escape ratio (tau_r/tau_esc0) sensitivity of firehose threshold & capped collapse (bg=0, exact continuum)
    taur_fh_sens = []
    for tr_val in [1.8, 2.2, 3.0]:
        be_crit_tr = fp.beta_e_firehose_crit(0.0, tau_r_over_esc=tr_val, dW_dir=DW_DIR_BASE, c_fh=0.5)
        pts_tr = []
        for be in [0.005, 0.125, 0.20, 0.30, 0.50, 1.0, 3.0]:
            Te0_t = 0.5 * be
            W0_t = 1.5 * Te0_t
            T_inj_t = Te0_t + DT_DIR_BASE
            lam_g = 1.0 / tr_val
            lam_c = 0.25 / (W0_t + DW_DIR_BASE + 0.25)
            lam_e = min(lam_g, lam_c)
            W_t, _, dW_t, F_t, _, Wq_t = _exact_pure_fermi_quad(T_inj_t, lam_e)
            W_ex_t = (W0_t + DW_DIR_BASE) / (1.0 - lam_e)
            dp_t = fp.fit_dual_maxwellian_kappa_pinned(W_t, dW_t, F_t, T_M_pin=T_inj_t, E0=W0_t)
            dd_t = fp.fit_dual_maxwellian_kappa(W_t, dW_t, F_t, E0=W0_t)
            pts_tr.append({
                "beta_e": be, "firehose_active": bool(lam_c < lam_g),
                "p_eff": 1.0 + 1.0 / lam_e, "dW_tot": W_ex_t - W0_t,
                "f_nt_gain_pinned_pct": 100.0 * dp_t["f_nt_gain_pinned"],
                "f_nt_gain_net_pct": 100.0 * dd_t["f_nt_gain_net_A21"],
                "f_nt_E_pinned_pct": 100.0 * dp_t["f_nt_E_pinned"],
                "quad_energy_err": abs(Wq_t - W_ex_t) / W_ex_t,
            })
        taur_fh_sens.append({"tau_r_over_tau_esc0": tr_val, "beta_e_crit_0": be_crit_tr, "points": pts_tr})
    maps["taur_firehose_beta_sensitivity"] = taur_fh_sens

    # 3b. (Phi_par, Bg/B0) scan at beta_e = 0.02 and 0.125 (entry potential drop vs distributed E_par)
    phi_scan = []
    for beta_e in [0.02, 0.125]:
        Te0_p = 0.5 * beta_e
        W0_p = 1.5 * Te0_p
        for bg in [0.1, 0.3, 0.6, 1.0]:
            lam = fp.g_fermi(bg) / 2.2
            for phi in [0.0, 0.02, 0.05, 0.10, 0.25]:
                s_loc = fp.solve_1d_steady(N_E=1600, W_min=1e-5, W_max=400.0, T_e0=Te0_p,
                                           dT_dir=0.0, Phi_par=phi, Lambda=lam)
                dd_loc = fp.fit_dual_maxwellian_kappa(s_loc["W"], s_loc["dW"], s_loc["F"], E0=W0_p)
                dm_loc = fp.core_maxwellian_excess(s_loc["W"], s_loc["dW"], s_loc["F"], E0=W0_p)
                s_dis = fp.solve_1d_steady(N_E=1600, W_min=1e-5, W_max=400.0, T_e0=Te0_p,
                                           dT_dir=0.0, Phi_par=0.0, W_par=phi, Lambda=lam)
                dd_dis = fp.fit_dual_maxwellian_kappa(s_dis["W"], s_dis["dW"], s_dis["F"], E0=W0_p)
                dm_dis = fp.core_maxwellian_excess(s_dis["W"], s_dis["dW"], s_dis["F"], E0=W0_p)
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

    # 3c. (tau_r / tau_esc, Bg/B0) scan at beta_e = 0.125 (exact continuum)
    taur_scan = []
    T_inj_125 = 0.0625 + DT_DIR_BASE
    W0_125 = 1.5 * 0.0625
    for ratio in [1.2, 1.8, 2.2, 3.0, 5.0, 10.0]:
        for bg in [0.1, 0.25, 0.5, 1.0]:
            lam = fp.g_fermi(bg) / ratio
            wmax_f = 1e6 if lam > 0.65 else EXACT_WMAX_FAC
            ne_r = 2400 if lam > 0.65 else EXACT_NE
            W_r, _, dW_r, F_r, _, Wq_r = _exact_pure_fermi_quad(T_inj_125, lam, N_E=ne_r, wmax_fac=wmax_f)
            dd = fp.fit_dual_maxwellian_kappa(W_r, dW_r, F_r, E0=W0_125)
            dp = fp.fit_dual_maxwellian_kappa_pinned(W_r, dW_r, F_r, T_M_pin=T_inj_125, E0=W0_125)
            dm = fp.core_maxwellian_excess(W_r, dW_r, F_r, E0=W0_125)
            taur_scan.append({
                "tau_r_over_tau_esc": ratio, "Bg_B0": bg, "Lambda": lam,
                "p_exact": 1.0 + 1.0 / lam,
                "W_tot": (W0_125 + DW_DIR_BASE) / (1.0 - lam),
                "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
                "f_nt_E_pinned_pct": 100.0 * dp["f_nt_E_pinned"],
                "f_nt_gain_pinned_pct": 100.0 * dp["f_nt_gain_pinned"],
                "f_nt_E_Mtail_pct": 100.0 * dm["f_nt_E_Mtail"],
                "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
                "E_fit_over_W_pinned": dp["E_fit_over_W_tot"],
            })
    maps["taur_bg_scan"] = taur_scan

    # Escape mode comparison (converged N_E=1600, plus exact continuum constant escape)
    esc_comp = []
    lam_01 = fp.g_fermi(0.10) / 2.2
    for mode, eref in [("constant_exact", 1.0), ("constant", 1.0), ("capped_streaming", 4.0), ("capped_streaming", 1.0), ("free_streaming", 1.0)]:
        if mode == "constant_exact":
            W_e, _, dW_e, F_e, _, W_tot_e = _exact_pure_fermi_quad(T_inj_125, lam_01)
            W_esc_e = (W0_125 + DW_DIR_BASE) / (1.0 - lam_01)
            e_err = abs(W_tot_e - W_esc_e) / W_esc_e
        else:
            sol = fp.solve_1d_steady(N_E=1600, W_min=1e-4 * T_inj_125, W_max=2e4 * T_inj_125, T_e0=0.0625,
                                     dT_dir=DT_DIR_BASE, Lambda=lam_01, escape_mode=mode, E_esc_ref=eref)
            W_e, dW_e, F_e, W_tot_e, W_esc_e, e_err = sol["W"], sol["dW"], sol["F"], sol["W_tot"], sol["W_esc"], sol["energy_err"]
        dd = fp.fit_dual_maxwellian_kappa(W_e, dW_e, F_e, E0=W0_125)
        dp = fp.fit_dual_maxwellian_kappa_pinned(W_e, dW_e, F_e, T_M_pin=T_inj_125, E0=W0_125)
        dm = fp.core_maxwellian_excess(W_e, dW_e, F_e, E0=W0_125)
        esc_comp.append({
            "escape_mode": mode, "E_esc_ref": eref, "W_tot": W_tot_e,
            "W_esc": W_esc_e, "energy_err": e_err,
            "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
            "f_nt_E_pinned_pct": 100.0 * dp["f_nt_E_pinned"],
            "f_nt_gain_pinned_pct": 100.0 * dp["f_nt_gain_pinned"],
            "f_nt_E_Mtail_pct": 100.0 * dm["f_nt_E_Mtail"],
            "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
        })
    maps["escape_mode_comparison"] = esc_comp

    # 3d. Direct bulk heating vs Coulomb collisional thermalization
    # (i) Steady-state source with increasing collisionality nu_c * tau_esc0 (converged N_E=1600)
    nuc_source = []
    for bg in [0.10, 0.25]:
        lam = fp.g_fermi(bg) / 2.2
        for nuc in [0.0, 1e-3, 1e-2, 0.05, 0.1, 0.3, 1.0, 3.0, 10.0]:
            sol = fp.solve_1d_steady(N_E=1600, W_min=1e-4 * T_inj_125, W_max=2e4 * T_inj_125, T_e0=0.0625,
                                     dT_dir=DT_DIR_BASE, Lambda=lam, nu_c=nuc, T_bg=T_inj_125)
            dd = fp.fit_dual_maxwellian_kappa(sol["W"], sol["dW"], sol["F"], E0=W0_125)
            dp = fp.fit_dual_maxwellian_kappa_pinned(sol["W"], sol["dW"], sol["F"], T_M_pin=T_inj_125, E0=W0_125)
            dm = fp.core_maxwellian_excess(sol["W"], sol["dW"], sol["F"], E0=W0_125)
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

    # (ii) Post-release propagation thermalization starting from EXACT collisionless source
    #      at converged N_E=1600, dt=0.025 (b_g=0.10, beta_e=0.125, T_bg = T_inj)
    Te0_src = 0.0625
    W0_src = 1.5 * Te0_src
    T_inj_p = Te0_src + DT_DIR_BASE
    W_pr, e_pr, dW_pr, F_src_ex, _, _ = _exact_pure_fermi_quad(T_inj_p, lam_01, N_E=1600)
    F_src_ex = F_src_ex / np.sum(F_src_ex * dW_pr)
    t_snaps = [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0]
    td_prop = fp.solve_1d_timedep(
        N_E=1600, W_min=EXACT_WMIN_FAC * T_inj_p, W_max=EXACT_WMAX_FAC * T_inj_p,
        T_e0=Te0_src, t_end=100.0, dt=0.025,
        nu_c_func=lambda t: 1.0, T_bg_func=lambda t: T_inj_p,
        closed_box=True, F_init=F_src_ex, save_times=t_snaps,
    )
    dW_src_gain = td_prop["W0"] - W0_src
    F_inj_ref = fp.maxwellian_F(td_prop["W"], T_inj_p)
    E_nt_0 = float(np.sum(td_prop["W"] * np.maximum(0.0, F_src_ex - F_inj_ref) * td_prop["dW"]))
    prop_rows = []
    for ts in t_snaps:
        Fs = td_prop["snapshots"][round(ts, 6)]
        Wm = float(np.sum(td_prop["W"] * Fs * td_prop["dW"]))
        dd = fp.fit_dual_maxwellian_kappa(td_prop["W"], td_prop["dW"], Fs, E0=W0_src)
        dp = fp.fit_dual_maxwellian_kappa_pinned(td_prop["W"], td_prop["dW"], Fs, T_M_pin=T_inj_p, E0=W0_src)
        dm = fp.core_maxwellian_excess(td_prop["W"], td_prop["dW"], Fs, E0=W0_src, T_inj=T_inj_p)
        dW_to_bath = td_prop["W0"] - Wm
        dE_nt_pin = dp["E_nt_pinned"] - dp["N_nt_pinned"] * W0_src
        prop_rows.append({
            "nu_c_t_prop": ts,
            "W_remaining": Wm,
            "dW_coll_to_bath": dW_to_bath,
            "coll_heat_share_of_src_gain_pct": 100.0 * dW_to_bath / dW_src_gain,
            "direct_heat_share_of_src_gain_pct": 100.0 * DW_DIR_BASE / dW_src_gain,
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
        "source_dW_dir": DW_DIR_BASE, "energy_err": td_prop["energy_err"],
        "snapshots": prop_rows,
    }

    # (iii) Multi-parameter post-release thermalization robustness (exact sources, N_E=1200, dt=0.025)
    prop_multi = {}
    for lbl, be_m, bg_m in [("beta0p02_bg0p10", 0.02, 0.10), ("beta0p125_bg0p50", 0.125, 0.50)]:
        Te0_m = 0.5 * be_m
        W0_m = 1.5 * Te0_m
        T_inj_m = Te0_m + DT_DIR_BASE
        W_m, _, dW_m, F_src_m, _, _ = _exact_pure_fermi_quad(T_inj_m, fp.g_fermi(bg_m) / 2.2, N_E=1200)
        F_src_m = F_src_m / np.sum(F_src_m * dW_m)
        t_m = [0.0, 2.0, 5.0, 10.0, 50.0]
        td_m = fp.solve_1d_timedep(
            N_E=1200, W_min=EXACT_WMIN_FAC * T_inj_m, W_max=EXACT_WMAX_FAC * T_inj_m,
            T_e0=Te0_m, t_end=50.0, dt=0.025,
            nu_c_func=lambda t: 1.0, T_bg_func=lambda t: T_inj_m,
            closed_box=True, F_init=F_src_m, save_times=t_m,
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
                "direct_heat_share_of_src_gain_pct": 100.0 * DW_DIR_BASE / dW_src_m,
                "remaining_tail_gain_pinned_of_src_gain_pct": 100.0 * dE_nt_pin / dW_src_m,
                "remaining_f_nt_gain_net_pct": 100.0 * dd_m["f_nt_gain_net_A21"],
                "remaining_f_nt_E_A21_pct": 100.0 * dd_m["f_nt_E_A21"],
            })
        prop_multi[lbl] = {
            "beta_e": be_m, "Bg_B0": bg_m, "source_dW_gain": dW_src_m,
            "energy_err": td_m["energy_err"], "snapshots": rows_m,
        }
    maps["post_release_thermalization_multi"] = prop_multi

    # (iv) Strictly energy-conserving isolated self-thermalizing coronal trap (exact source, N_E=1200)
    W_i, e_i, dW_i, F_src_i, _, _ = _exact_pure_fermi_quad(T_inj_p, lam_01, N_E=1200)
    F_src_i = F_src_i / np.sum(F_src_i * dW_i)
    td_iso = fp.solve_1d_self_thermalizing(
        W_i, e_i, dW_i, F_src_i, t_end=100.0, dt=0.1, nu_c=1.0, save_times=t_snaps,
    )
    Fm_eq_i = fp.maxwellian_F(td_iso["W"], td_iso["T_eq"])
    Fm_eq_i /= np.sum(Fm_eq_i * td_iso["dW"])
    m_eq = Fm_eq_i > 1e-300
    S_eq_i = float(-np.sum(Fm_eq_i[m_eq] * np.log(Fm_eq_i[m_eq] / np.sqrt(td_iso["W"][m_eq])) * td_iso["dW"][m_eq]))
    iso_rows = []
    for ts in t_snaps:
        tk = round(ts, 6)
        Fs = td_iso["snapshots"][tk]
        Wm = float(np.sum(td_iso["W"] * Fs * td_iso["dW"]))
        m_s = Fs > 1e-300
        S_b = float(-np.sum(Fs[m_s] * np.log(Fs[m_s] / np.sqrt(td_iso["W"][m_s])) * td_iso["dW"][m_s]))
        dd_i = fp.fit_dual_maxwellian_kappa(td_iso["W"], td_iso["dW"], Fs, E0=W0_src)
        dm_i = fp.core_maxwellian_excess(td_iso["W"], td_iso["dW"], Fs, E0=W0_src)
        iso_rows.append({
            "nu_c_t_prop": ts,
            "W_mean": Wm,
            "energy_err": abs(Wm - td_iso["W_target"]) / td_iso["W_target"],
            "T_bg_star": td_iso["Tbg_star"][tk],
            "T_M_free": dd_i["T_M"],
            "boltzmann_S": S_b,
            "KL_to_eq": S_eq_i - S_b,
            "f_nt_E_A21_pct": 100.0 * dd_i["f_nt_E_A21"],
            "f_nt_gain_net_pct": 100.0 * dd_i["f_nt_gain_net_A21"],
            "f_nt_E_Mtail_pct": 100.0 * dm_i["f_nt_E_Mtail"],
            "f_nt_gain_Mtail_pct": 100.0 * dm_i["f_nt_gain_Mtail"],
        })
    maps["isolated_self_thermalization"] = {
        "W_target": td_iso["W_target"], "T_eq": td_iso["T_eq"], "S_eq": S_eq_i,
        "max_energy_err": td_iso["max_energy_err"], "particle_err": td_iso["particle_err"],
        "snapshots": iso_rows,
    }

    # (iv-b) Post-release propagation into ambient unheated coronal loop (T_bg = T_e0 < T_inj)
    td_amb = fp.solve_1d_timedep(
        N_E=1200, W_min=EXACT_WMIN_FAC * T_inj_p, W_max=EXACT_WMAX_FAC * T_inj_p,
        T_e0=Te0_src, t_end=100.0, dt=0.025,
        nu_c_func=lambda t: 1.0, T_bg_func=lambda t: Te0_src,
        closed_box=True, F_init=F_src_i, save_times=t_snaps,
    )
    dW_src_i = td_amb["W0"] - W0_src
    amb_rows = []
    for ts in t_snaps:
        Fs = td_amb["snapshots"][round(ts, 6)]
        Wm = float(np.sum(td_amb["W"] * Fs * td_amb["dW"]))
        dd_a = fp.fit_dual_maxwellian_kappa(td_amb["W"], td_amb["dW"], Fs, E0=W0_src)
        dW_bath_a = td_amb["W0"] - Wm
        amb_rows.append({
            "nu_c_t_prop": ts,
            "W_remaining": Wm,
            "coll_heat_share_of_src_gain_pct": 100.0 * dW_bath_a / dW_src_i,
            "T_M_free": dd_a["T_M"],
            "remaining_f_nt_gain_net_pct": 100.0 * dd_a["f_nt_gain_net_A21"],
            "remaining_f_nt_E_A21_pct": 100.0 * dd_a["f_nt_E_A21"],
        })
    maps["post_release_ambient_Te0"] = {
        "T_bg": Te0_src, "source_dW_gain": dW_src_i,
        "energy_err": td_amb["energy_err"], "snapshots": amb_rows,
    }

    # (v) Physical CGS coronal flare dimensional mapping & exact relativistic tail share (W > 128 keV)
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
        Tinj_keV = Te0_keV + DT_DIR_BASE * E_A_keV
        v_th = np.sqrt(2.0 * Tinj_keV * keV_erg / m_e_cgs)
        nu_c_phys = 4.0 * np.pi * ne_c * (e_cgs ** 4) * lnL / (m_e_cgs ** 2 * v_th ** 3)
        tau_island = 5e7 / CA0
        N_col_10 = ne_c * v_th * (10.0 / nu_c_phys)
        # Exact closed-form cumulative energy fraction above x_c = 128 keV / T_inj_keV
        xc_rel = 128.0 / Tinj_keV
        a_01 = 1.5 + 1.0 / lam_01
        P_rel = special.gammainc(a_01, xc_rel)
        gam_rel = float(np.exp(special.gammaln(a_01) + np.log(P_rel) - (1.0 / lam_01) * np.log(xc_rel)))
        frac_rel = float(special.gammaincc(2.5, xc_rel) + (4.0 / (3.0 * np.sqrt(np.pi))) * xc_rel * gam_rel)
        # Exact relativistic curvature-drift Fermi shift vs nonrelativistic spectrum (m_e c^2 = 510.99895 keV)
        mc2_c = 510.99895 / E_A_keV
        Te0_c = 0.5 * be_c; W0_c = 1.5 * Te0_c; T_inj_c = Te0_c + DT_DIR_BASE
        W_rc, _, dW_rc = fp.build_log_grid(2000, EXACT_WMIN_FAC * T_inj_c, EXACT_WMAX_FAC * T_inj_c)
        F_nr_c = fp.exact_pure_fermi_F(W_rc, T_inj_c, lam_01)
        F_rl_c = fp.exact_relativistic_fermi_F(W_rc, T_inj_c, lam_01, mc2_c, use_mj=False)
        F_mj_c = fp.exact_relativistic_fermi_F(W_rc, T_inj_c, lam_01, mc2_c, use_mj=True)
        W_nr_m = float(np.sum(W_rc * F_nr_c * dW_rc))
        W_rl_m = float(np.sum(W_rc * F_rl_c * dW_rc))
        dp_nr_c = fp.fit_dual_maxwellian_kappa_pinned(W_rc, dW_rc, F_nr_c, T_M_pin=T_inj_c, E0=W0_c)
        dp_rl_c = fp.fit_dual_maxwellian_kappa_pinned(W_rc, dW_rc, F_rl_c, T_M_pin=T_inj_c, E0=W0_c)
        dp_mj_c = fp.fit_dual_maxwellian_kappa_pinned(W_rc, dW_rc, F_mj_c, T_M_pin=T_inj_c, E0=W0_c)
        coronal_rows.append({
            "regime": lbl_c, "B0_G": B0, "n_e_cm3": ne_c, "T_e0_MK": T_MK,
            "C_A0_kms": CA0 / 1e5, "m_i_CA02_keV": E_A_keV, "beta_e": be_c,
            "T_inj_keV": Tinj_keV, "nu_c_s_inv": nu_c_phys,
            "tau_island_500km_s": tau_island, "nu_c_tau_island": nu_c_phys * tau_island,
            "N_col_nuc_t10_cm2": N_col_10, "E_gt_128keV_pct": 100.0 * frac_rel,
            "W_rel_shift_pct": 100.0 * (W_rl_m - W_nr_m) / W_nr_m,
            "nr_f_nt_gain_pinned_pct": 100.0 * dp_nr_c["f_nt_gain_pinned"],
            "rel_f_nt_gain_pinned_pct": 100.0 * dp_rl_c["f_nt_gain_pinned"],
            "rel_f_nt_gain_shift_pp": 100.0 * (dp_rl_c["f_nt_gain_pinned"] - dp_nr_c["f_nt_gain_pinned"]),
            "rel_mj_f_nt_gain_shift_pp": 100.0 * (dp_mj_c["f_nt_gain_pinned"] - dp_nr_c["f_nt_gain_pinned"]),
        })
    maps["coronal_dimensional_mapping"] = coronal_rows

    # (vi) Finite upper-energy cutoff W_cut sensitivity (exact spectrum at bg=0.10, beta_e=0.125)
    W_ex_c, _, dW_ex_c, F_ex_c, _, _ = _exact_pure_fermi_quad(T_inj_p, lam_01, N_E=2400)
    wcut_rows = []
    for wcut in [1.0, 2.0, 5.0, 10.0, 25.0, 100.0, 400.0, 1900.0]:
        mc = W_ex_c <= wcut
        Wc, dWc, Fc = W_ex_c[mc], dW_ex_c[mc], F_ex_c[mc]
        Fc = Fc / np.sum(Fc * dWc)
        Wm_c = float(np.sum(Wc * Fc * dWc))
        dp_c = fp.fit_dual_maxwellian_kappa_pinned(Wc, dWc, Fc, T_M_pin=T_inj_p, E0=W0_src)
        dd_c = fp.fit_dual_maxwellian_kappa(Wc, dWc, Fc, E0=W0_src)
        wcut_rows.append({
            "W_cut": wcut, "W_cut_over_T_inj": wcut / T_inj_p,
            "W_mean": Wm_c, "dW_tot": Wm_c - W0_src,
            "f_nt_E_pinned_pct": 100.0 * dp_c["f_nt_E_pinned"],
            "f_nt_gain_pinned_pct": 100.0 * dp_c["f_nt_gain_pinned"],
            "f_nt_gain_net_pct": 100.0 * dd_c["f_nt_gain_net_A21"],
        })
    maps["finite_Wcut_sensitivity"] = wcut_rows

    # 3e. 2D Pitch-Angle + Betatron + Parallel-loss sensitivity (2nd-order TVD, 240x48)
    p2d_sens = []
    lam2 = fp.g_fermi(0.25) / 2.2
    for bet in [-0.15, 0.0, 0.15]:
        for nu_sc in [1.0, 5.0, 20.0]:
            s2 = fp.solve_2d_steady(N_E=240, N_mu=48, W_min=1e-4, W_max=400.0, T_e0=0.0625,
                                    dT_dir=DT_DIR_BASE, Lambda=lam2, Lambda_bet=bet, nu_sc=nu_sc)
            dd = fp.fit_dual_maxwellian_kappa(s2["W"], s2["dW"], s2["F"], E0=W0_src)
            p_f = fp.measure_power_law_index(s2["W"], s2["F"], 1.5, 20.0)
            p2d_sens.append({
                "Lambda_bet": bet, "nu_sc": nu_sc, "escape_mode": "constant",
                "p_num": p_f, "W_tot": s2["W_tot"],
                "Tpar_over_Tperp": s2["Tpar_over_Tperp"],
                "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
                "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
                "particle_err": s2["particle_err"], "energy_err": s2["energy_err"],
            })
    for eref in [4.0, 1.0]:
        s2 = fp.solve_2d_steady(N_E=240, N_mu=48, W_min=1e-4, W_max=400.0, T_e0=0.0625,
                                dT_dir=DT_DIR_BASE, Lambda=lam2, Lambda_bet=0.0, nu_sc=5.0,
                                escape_mode="parallel_loss", E_esc_ref=eref)
        dd = fp.fit_dual_maxwellian_kappa(s2["W"], s2["dW"], s2["F"], E0=W0_src)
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

    # 3f. 2D guiding-center firehose parameter & gain-partition beta_e scan (2nd-order TVD, 240x48)
    fh_2d_scan = []
    for nusc in [1.0, 2.0, 5.0, 8.0]:
        for be in [0.005, 0.05, 0.125, 0.30, 1.0]:
            Te0_2 = 0.5 * be
            W0_2 = 1.5 * Te0_2
            T_inj_2 = Te0_2 + DT_DIR_BASE
            s2 = fp.solve_2d_steady(
                N_E=240, N_mu=48, W_min=1e-4 * T_inj_2, W_max=2e4 * T_inj_2,
                T_e0=Te0_2, dT_dir=DT_DIR_BASE, Lambda=lam_01, nu_sc=nusc,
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
                "top_bin_E_frac": s2["top_bin_energy_frac"],
                "particle_err": s2["particle_err"], "energy_err": s2["energy_err"],
            })
    maps["firehose_2d_beta_scan"] = fh_2d_scan

    # 3f-2. Energy-dependent 2D pitch-angle scattering nu_sc(W) = max(nu_floor, nu0*(W/T_inj)^{-alpha})
    edep_2d = []
    Te0_ed = 0.0625; W0_ed = 1.5 * Te0_ed; T_inj_ed = Te0_ed + DT_DIR_BASE
    def _local_slope(W_arr, F_arr, lo_fac, hi_fac):
        m = (W_arr >= lo_fac * T_inj_ed) & (W_arr <= hi_fac * T_inj_ed) & (F_arr > 1e-30)
        return float(-np.polyfit(np.log(W_arr[m]), np.log(F_arr[m]), 1)[0]) if int(np.sum(m)) >= 5 else float("nan")
    for bg_ed, nu0_ed, cases_ed in [
        (0.65, 5.0, [("const", 0.0, 0.0), ("Kolmogorov_1_6", 1.0 / 6.0, 0.0), ("whistler_1_2", 0.5, 0.0), ("Coulomb_3_2", 1.5, 0.0)]),
        (0.25, 8.0, [("const", 0.0, 0.0), ("Kolmogorov_1_6", 1.0 / 6.0, 0.0), ("whistler_1_2", 0.5, 0.0), ("Coulomb_3_2", 1.5, 0.0), ("Coulomb_3_2_floor0p5", 1.5, 0.5)]),
    ]:
        lam_ed = fp.g_fermi(bg_ed) / 2.2
        for lbl_ed, alp_ed, fl_ed in cases_ed:
            s_ed = fp.solve_2d_steady(
                N_E=240, N_mu=48, W_min=1e-4 * T_inj_ed, W_max=2000.0 * T_inj_ed,
                T_e0=Te0_ed, dT_dir=DT_DIR_BASE, Lambda=lam_ed,
                nu_sc=nu0_ed, nu_sc_alpha=alp_ed, nu_sc_floor=fl_ed,
            )
            dp_ed = fp.fit_dual_maxwellian_kappa_pinned(s_ed["W"], s_ed["dW"], s_ed["F"], T_M_pin=T_inj_ed, E0=W0_ed)
            dd_ed = fp.fit_dual_maxwellian_kappa(s_ed["W"], s_ed["dW"], s_ed["F"], E0=W0_ed)
            edep_2d.append({
                "Bg_B0": bg_ed, "Lambda": lam_ed, "nu0": nu0_ed, "label": lbl_ed,
                "alpha": alp_ed, "nu_floor": fl_ed,
                "W_tot": s_ed["W_tot"], "Tpar_over_Tperp": s_ed["Tpar_over_Tperp"],
                "p_mid": _local_slope(s_ed["W"], s_ed["F"], 8.0, 25.0),
                "p_hi": _local_slope(s_ed["W"], s_ed["F"], 60.0, 200.0),
                "f_nt_gain_pinned_pct": 100.0 * dp_ed["f_nt_gain_pinned"],
                "f_nt_gain_free_pct": 100.0 * dd_ed["f_nt_gain_net_A21"],
                "top_bin_E_frac": s_ed["top_bin_energy_frac"],
                "particle_err": s_ed["particle_err"], "energy_err": s_ed["energy_err"],
            })
    maps["energy_dep_scattering_2d"] = edep_2d

    # 3g. Finite-duration open-sheet transient equilibration (exact continuum characteristics)
    trans_open = {}
    W_inj_tr = 1.5 * T_inj_p
    W_tr, _, dW_tr = fp.build_log_grid(EXACT_NE, EXACT_WMIN_FAC * T_inj_p, EXACT_WMAX_FAC * T_inj_p)
    t_snaps_tr = [0.5, 1.0, 2.0, 4.0, 8.0, 16.0]
    for bg_tr in [0.10, 0.50, 1.00]:
        lam_tr = fp.g_fermi(bg_tr) / 2.2
        W_ss_ex = W_inj_tr / (1.0 - lam_tr)
        rows_tr = []
        for ts in t_snaps_tr:
            Fs = fp.exact_open_sheet_transient_F(W_tr, T_inj_p, lam_tr, ts, n_quad=64)
            Wm = float(np.sum(W_tr * Fs * dW_tr))
            W_ana = W_ss_ex - (W_ss_ex - W_inj_tr) * np.exp(-(1.0 - lam_tr) * ts)
            dp_t = fp.fit_dual_maxwellian_kappa_pinned(W_tr, dW_tr, Fs, T_M_pin=T_inj_p, E0=W0_src)
            dd_t = fp.fit_dual_maxwellian_kappa(W_tr, dW_tr, Fs, E0=W0_src)
            rows_tr.append({
                "t_over_tau_esc0": ts, "W_mean": Wm, "W_mean_analytic": W_ana,
                "fermi_gain_frac_of_ss_pct": 100.0 * (W_ana - W_inj_tr) / max(W_ss_ex - W_inj_tr, 1e-30),
                "f_nt_E_pinned_pct": 100.0 * dp_t["f_nt_E_pinned"],
                "f_nt_gain_pinned_pct": 100.0 * dp_t["f_nt_gain_pinned"],
                "f_nt_gain_net_pct": 100.0 * dd_t["f_nt_gain_net_A21"],
            })
        trans_open[f"bg_{bg_tr:.2f}"] = {
            "Bg_B0": bg_tr, "Lambda": lam_tr, "tau_eq_over_tau_esc0": 1.0 / (1.0 - lam_tr),
            "W_ss_exact": W_ss_ex, "snapshots": rows_tr,
        }
    maps["transient_open_sheet"] = trans_open
    return maps


def run_convergence() -> dict:
    """Test 4: Grid-invariance audit & full convergence tables (+1 refinement beyond headline)."""
    conv = {}

    # 4.0 Grid-invariance & continuum-metric audit (directly addressing W_min, W_max, N_E, non-uniform grid)
    wmin_audit = []
    for bg, be, cap in [
        (0.0, 0.005, False), (0.0, 0.30, False),
        (0.0, 1.0, True), (0.0, 3.0, True),
        (1.5, 0.005, False), (1.5, 0.30, False),
    ]:
        Te0 = 0.5 * be
        W0_a = 1.5 * Te0
        T_inj_a = Te0 + DT_DIR_BASE
        W_inj_a = W0_a + DW_DIR_BASE
        lam_a = fp.g_fermi(bg) / 2.2
        if cap:
            lam_a = min(lam_a, 0.25 * (1.0 + bg * bg) / (W_inj_a + 0.25 * (1.0 + bg * bg)))
        row_a = {"Bg_B0": bg, "beta_e": be, "capped": cap, "p_eff": 1.0 + 1.0 / lam_a, "by_wmin": {}}
        for wf in [1e-2, 1e-4, 1e-6]:
            W_a, _, dW_a, F_a, _, _ = _exact_pure_fermi_quad(T_inj_a, lam_a, N_E=2000, wmin_fac=wf, wmax_fac=EXACT_WMAX_FAC)
            dp_hE = fp.fit_dual_maxwellian_kappa_pinned(W_a, dW_a, F_a, T_M_pin=T_inj_a, E0=W0_a, objective="hellinger_E")
            dp_hNE = fp.fit_dual_maxwellian_kappa_pinned(W_a, dW_a, F_a, T_M_pin=T_inj_a, E0=W0_a, objective="hellinger_NE")
            dp_klE = fp.fit_dual_maxwellian_kappa_pinned(W_a, dW_a, F_a, T_M_pin=T_inj_a, E0=W0_a, objective="kl_E")
            dp_lE = fp.fit_dual_maxwellian_kappa_pinned(W_a, dW_a, F_a, T_M_pin=T_inj_a, E0=W0_a, objective="log_E")
            dp_lNE = fp.fit_dual_maxwellian_kappa_pinned(W_a, dW_a, F_a, T_M_pin=T_inj_a, E0=W0_a, objective="log_NE")
            dd_hE = fp.fit_dual_maxwellian_kappa(W_a, dW_a, F_a, E0=W0_a, objective="hellinger_E")
            row_a["by_wmin"][f"{wf:.0e}"] = {
                "hellinger_E_gain_pct": 100.0 * dp_hE["f_nt_gain_pinned"],
                "hellinger_E_fE_pct": 100.0 * dp_hE["f_nt_E_pinned"],
                "hellinger_NE_gain_pct": 100.0 * dp_hNE["f_nt_gain_pinned"],
                "kl_E_gain_pct": 100.0 * dp_klE["f_nt_gain_pinned"],
                "log_E_gain_pct": 100.0 * dp_lE["f_nt_gain_pinned"],
                "log_NE_gain_pct": 100.0 * dp_lNE["f_nt_gain_pinned"],
                "free_hellinger_E_gain_pct": 100.0 * dd_hE["f_nt_gain_net_A21"],
                "free_hellinger_E_fE_pct": 100.0 * dd_hE["f_nt_E_A21"],
            }
        wmin_audit.append(row_a)

    # W_max, N_E, non-uniform (piecewise linear+log), and infinite-domain (0, inf) Gauss-Legendre audit at bg=0, beta_e=0.30
    Te0_g = 0.15; W0_g = 1.5 * Te0_g; T_inj_g = Te0_g + DT_DIR_BASE; lam_g = 1.0 / 2.2
    grid_struct_audit = []
    for label_g, ne_g, wf_lo, wf_hi, gtype in [
        ("log_N400_[1e-4,4e3]",   400,  1e-4, 4e3, "log"),
        ("log_N800_[1e-4,2e4]",   800,  1e-4, 2e4, "log"),
        ("log_N2000_[1e-4,2e4]", 2000,  1e-4, 2e4, "log"),
        ("log_N2000_[1e-4,1e5]", 2000,  1e-4, 1e5, "log"),
        ("log_N2000_[1e-4,1e6]", 2000,  1e-4, 1e6, "log"),
        ("log_N3200_[1e-6,2e4]", 3200,  1e-6, 2e4, "log"),
        ("linlog_N1000_[1e-4,2e4]", 1000, 1e-4, 2e4, "linlog"),
        ("GL512_(0,inf)",         512,   0.0, np.inf, "gl_inf"),
    ]:
        if gtype == "log":
            W_gs, _, dW_gs, F_gs, _, _ = _exact_pure_fermi_quad(T_inj_g, lam_g, N_E=ne_g, wmin_fac=wf_lo, wmax_fac=wf_hi)
        elif gtype == "linlog":
            e_lin = np.linspace(wf_lo * T_inj_g, 10.0 * T_inj_g, 401)
            e_log = np.geomspace(10.0 * T_inj_g, wf_hi * T_inj_g, 601)[1:]
            ed = np.concatenate([e_lin, e_log])
            dW_gs = np.diff(ed)
            W_gs = 0.5 * (ed[:-1] + ed[1:])
            F_gs = fp.exact_pure_fermi_F(W_gs, T_inj_g, lam_g)
        else:
            nodes_gl, wts_gl = np.polynomial.legendre.leggauss(ne_g)
            u_gl = 0.5 * (nodes_gl + 1.0)
            wu_gl = 0.5 * wts_gl
            W_gs = T_inj_g * ((u_gl / (1.0 - u_gl)) ** 2)
            dW_gs = T_inj_g * wu_gl * 2.0 * u_gl / ((1.0 - u_gl) ** 3)
            F_gs = fp.exact_pure_fermi_F(W_gs, T_inj_g, lam_g)
        dp_gs = fp.fit_dual_maxwellian_kappa_pinned(W_gs, dW_gs, F_gs, T_M_pin=T_inj_g, E0=W0_g)
        dd_gs = fp.fit_dual_maxwellian_kappa(W_gs, dW_gs, F_gs, E0=W0_g)
        grid_struct_audit.append({
            "grid": label_g,
            "f_nt_gain_pinned_pct": 100.0 * dp_gs["f_nt_gain_pinned"],
            "f_nt_E_pinned_pct": 100.0 * dp_gs["f_nt_E_pinned"],
            "f_nt_gain_free_pct": 100.0 * dd_gs["f_nt_gain_net_A21"],
            "f_nt_E_free_pct": 100.0 * dd_gs["f_nt_E_A21"],
            "kappa_pinned": dp_gs["kappa"],
            "E_fit_over_W": dp_gs["E_fit_over_W_tot"],
        })
    conv["grid_invariance_audit"] = {"wmin_and_metric_scan": wmin_audit, "grid_structure_scan": grid_struct_audit}

    # 4a. 1D steady coupled PDE (Bg=0.25, beta_e=0.125, dW_dir=0.05, W_par=0.02, nu_c=0.1)
    lam_c = fp.g_fermi(0.25) / 2.2
    T_inj_125 = 0.0625 + DT_DIR_BASE
    W0_125 = 0.09375
    ne_rows = []
    for ne in [200, 400, 800, 1600]:
        s = fp.solve_1d_steady(N_E=ne, W_min=1e-5, W_max=200.0, T_e0=0.0625,
                               dT_dir=DT_DIR_BASE, Lambda=lam_c, W_par=0.02, nu_c=0.1)
        dd = fp.fit_dual_maxwellian_kappa(s["W"], s["dW"], s["F"], E0=W0_125)
        dp = fp.fit_dual_maxwellian_kappa_pinned(s["W"], s["dW"], s["F"], T_M_pin=T_inj_125, E0=W0_125)
        dm = fp.core_maxwellian_excess(s["W"], s["dW"], s["F"], E0=W0_125)
        ne_rows.append({
            "N_E": ne, "W_tot": s["W_tot"],
            "f_nt_gain_pinned_pct": 100.0 * dp["f_nt_gain_pinned"],
            "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
            "f_nt_E_Mtail_pct": 100.0 * dm["f_nt_E_Mtail"],
            "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
            "kappa": dd["kappa"], "energy_err": s["energy_err"], "particle_err": s["particle_err"],
        })
    conv["steady_1d_NE"] = ne_rows

    wmax_rows = []
    for wmax in [30.0, 100.0, 200.0, 600.0]:
        s = fp.solve_1d_steady(N_E=800, W_min=1e-5, W_max=wmax, T_e0=0.0625,
                               dT_dir=DT_DIR_BASE, Lambda=lam_c, W_par=0.02, nu_c=0.1)
        dd = fp.fit_dual_maxwellian_kappa(s["W"], s["dW"], s["F"], E0=W0_125)
        dp = fp.fit_dual_maxwellian_kappa_pinned(s["W"], s["dW"], s["F"], T_M_pin=T_inj_125, E0=W0_125)
        wmax_rows.append({
            "W_max": wmax, "W_tot": s["W_tot"],
            "f_nt_gain_pinned_pct": 100.0 * dp["f_nt_gain_pinned"],
            "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
            "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
            "top_bin_E_frac": s["top_bin_energy_frac"], "energy_err": s["energy_err"],
        })
    conv["steady_1d_Wmax"] = wmax_rows

    # 4a-coul. In-situ collisional thermalization convergence (2nd-order TVD+CC N_E=400..3200 vs 2nd-order-xi coupled PDE)
    coul_conv = []
    for bg in [0.10, 0.25]:
        lam_bg = fp.g_fermi(bg) / 2.2
        for ne in [400, 800, 1600, 3200]:
            s = fp.solve_1d_steady(N_E=ne, W_min=1e-4 * T_inj_125, W_max=2e4 * T_inj_125, T_e0=0.0625,
                                   dT_dir=DT_DIR_BASE, Lambda=lam_bg, nu_c=0.1, T_bg=T_inj_125, second_order=True)
            dW_in = s["dW_dir"] + s["P_fermi"]
            coul_conv.append({
                "Bg_B0": bg, "scheme": "TVD+CC", "N_E": ne,
                "W_tot": s["W_tot"], "P_coll_to_bath": s["P_coll_to_bath"],
                "coll_reprocessed_frac_of_gain_pct": 100.0 * s["P_coll_to_bath"] / dW_in,
                "energy_err": s["energy_err"],
            })
        s2 = _solve_coupled_second_order_xi(1600, 1e-5, 400.0, 0.0625, DT_DIR_BASE, lam_bg, 0.1)
        coul_conv.append({
            "Bg_B0": bg, "scheme": "2nd-order-xi", "N_E": 1600,
            "W_tot": s2["W_tot"], "P_coll_to_bath": s2["P_coll_to_bath"],
            "coll_reprocessed_frac_of_gain_pct": s2["coll_reprocessed_frac_of_gain_pct"],
            "energy_err": s2["energy_err"],
        })
    conv["coulomb_source_NE"] = coul_conv

    # 4a-bis & 4a-ter. PDE convergence & exact continuum error separation under Hellinger_E
    pm_conv_rows = []
    err_sep_rows = []
    for bg in [0.0, 1.5]:
        for be in [0.005, 0.125, 0.30, 1.0, 3.0]:
            Te0 = 0.5 * be
            W0_p = 1.5 * Te0
            T_inj_p = Te0 + DT_DIR_BASE
            W_inj_p = W0_p + DW_DIR_BASE
            dW_cap_p = 0.25 * (1.0 + bg * bg)
            lam_eff_p = min(fp.g_fermi(bg) / 2.2, dW_cap_p / (W_inj_p + dW_cap_p))
            wmin_p = EXACT_WMIN_FAC * T_inj_p
            wmax_p = EXACT_WMAX_FAC * T_inj_p
            for ne in [400, 800, 1600]:
                sp = fp.solve_1d_steady(
                    N_E=ne, W_min=wmin_p, W_max=wmax_p,
                    T_e0=Te0, dT_dir=DT_DIR_BASE, Lambda=lam_eff_p, second_order=True,
                )
                dpp = fp.fit_dual_maxwellian_kappa_pinned(sp["W"], sp["dW"], sp["F"], T_M_pin=T_inj_p, E0=W0_p)
                ddp = fp.fit_dual_maxwellian_kappa(sp["W"], sp["dW"], sp["F"], E0=W0_p)
                pm_conv_rows.append({
                    "Bg_B0": bg, "beta_e": be, "N_E": ne,
                    "dW_tot": sp["W_tot"] - W0_p,
                    "f_nt_E_pinned_pct": 100.0 * dpp["f_nt_E_pinned"],
                    "f_nt_gain_pinned_pct": 100.0 * dpp["f_nt_gain_pinned"],
                    "f_nt_gain_net_pct": 100.0 * ddp["f_nt_gain_net_A21"],
                    "energy_err": sp["energy_err"],
                })
            s_zf = fp.solve_1d_steady(N_E=800, W_min=wmin_p, W_max=wmax_p, T_e0=Te0, dT_dir=DT_DIR_BASE, Lambda=lam_eff_p, inflow_bc=False, second_order=False)
            s_in8 = fp.solve_1d_steady(N_E=800, W_min=wmin_p, W_max=wmax_p, T_e0=Te0, dT_dir=DT_DIR_BASE, Lambda=lam_eff_p, inflow_bc=True, second_order=False)
            s_in16 = fp.solve_1d_steady(N_E=1600, W_min=wmin_p, W_max=wmax_p, T_e0=Te0, dT_dir=DT_DIR_BASE, Lambda=lam_eff_p, inflow_bc=True, second_order=False)
            s_tvd8 = fp.solve_1d_steady(N_E=800, W_min=wmin_p, W_max=wmax_p, T_e0=Te0, dT_dir=DT_DIR_BASE, Lambda=lam_eff_p, inflow_bc=True, second_order=True)
            W_ex, _, dW_ex, F_ex_p, _, _ = _exact_pure_fermi_quad(T_inj_p, lam_eff_p)
            dp_zf = fp.fit_dual_maxwellian_kappa_pinned(s_zf["W"], s_zf["dW"], s_zf["F"], T_M_pin=T_inj_p, E0=W0_p)
            dp_in8 = fp.fit_dual_maxwellian_kappa_pinned(s_in8["W"], s_in8["dW"], s_in8["F"], T_M_pin=T_inj_p, E0=W0_p)
            dp_in16 = fp.fit_dual_maxwellian_kappa_pinned(s_in16["W"], s_in16["dW"], s_in16["F"], T_M_pin=T_inj_p, E0=W0_p)
            dp_tvd8 = fp.fit_dual_maxwellian_kappa_pinned(s_tvd8["W"], s_tvd8["dW"], s_tvd8["F"], T_M_pin=T_inj_p, E0=W0_p)
            dp_ex = fp.fit_dual_maxwellian_kappa_pinned(W_ex, dW_ex, F_ex_p, T_M_pin=T_inj_p, E0=W0_p)
            g_zf = 100.0 * dp_zf["f_nt_gain_pinned"]
            g_in8 = 100.0 * dp_in8["f_nt_gain_pinned"]
            g_in16 = 100.0 * dp_in16["f_nt_gain_pinned"]
            g_tvd8 = 100.0 * dp_tvd8["f_nt_gain_pinned"]
            g_ex = 100.0 * dp_ex["f_nt_gain_pinned"]
            err_sep_rows.append({
                "Bg_B0": bg, "beta_e": be,
                "zf800_gain_pct": g_zf, "inflow800_gain_pct": g_in8,
                "inflow1600_gain_pct": g_in16, "tvd800_gain_pct": g_tvd8,
                "exact_continuum_gain_pct": g_ex,
                "exact_continuum_E_pct": 100.0 * dp_ex["f_nt_E_pinned"],
                "BC_offset_pp": g_zf - g_in8,
                "upwind_err_NE800_pp": g_in8 - g_ex,
                "upwind_err_NE1600_pp": g_in16 - g_ex,
                "tvd_err_NE800_pp": g_tvd8 - g_ex,
                "inflow800_energy_err": s_in8["energy_err"],
                "tvd800_energy_err": s_tvd8["energy_err"],
            })
    conv["phase_map_gain_NE"] = pm_conv_rows
    conv["exact_continuum_error_separation"] = err_sep_rows

    # 4a-da26. Da+26 2-zone PDE convergence toward exact continuum characteristics
    da2z_conv = []
    def _da_bg(t):
        return 0.70 if t < 4.5 else 0.70 - 0.5 * (0.70 - 0.16) * (1.0 + np.tanh((t - 14.5) / 0.5))
    for ne_d in [800, 1600]:
        W_d, e_d, dW_d = fp.build_log_grid(ne_d, 1e-5, 100.0)
        Finj_d = fp.maxwellian_F(W_d, 0.03125); Finj_d /= np.sum(Finj_d * dW_d)
        F_act = Finj_d.copy(); F_inact = np.zeros(ne_d); mi = 0.0; r_esc = 0.35; dt_d = 0.02
        I_d = sparse.eye(ne_d, format="csc")
        sn_d = {}
        for k_d in range(1, int(round(17.0 / dt_d)) + 1):
            tm = (k_d - 0.5) * dt_d
            if tm >= 4.5:
                a_d = 0.26 * fp.g_fermi(_da_bg(tm))
                M_d, _, _ = fp._build_1d_flux_matrix(W_d, e_d, dW_d, a_d, 0.0, 0.0, 0.03125, np.full(ne_d, 1.0 / r_esc))
                F_act = spsolve(I_d + dt_d * M_d, F_act + dt_d * r_esc * Finj_d)
                F_inact += dt_d * r_esc * F_act
                mi += dt_d * r_esc
            if k_d in (int(round(13.5 / dt_d)), int(round(17.0 / dt_d))):
                sn_d[round(k_d * dt_d, 2)] = (F_act + F_inact) / (1.0 + mi)
        dp13 = fp.fit_dual_maxwellian_kappa_pinned(W_d, dW_d, sn_d[13.5], T_M_pin=0.03125, E0=1.5 * 0.03125)
        dp17 = fp.fit_dual_maxwellian_kappa_pinned(W_d, dW_d, sn_d[17.0], T_M_pin=0.03125, E0=1.5 * 0.03125)
        da2z_conv.append({
            "method": f"PDE_NE{ne_d}", "N_E": ne_d,
            "Te_13p5": (2.0 / 3.0) * float(np.sum(W_d * sn_d[13.5] * dW_d)),
            "Te_17p0": (2.0 / 3.0) * float(np.sum(W_d * sn_d[17.0] * dW_d)),
            "gain_13p5_pct": 100.0 * dp13["f_nt_gain_pinned"],
            "gain_17p0_pct": 100.0 * dp17["f_nt_gain_pinned"],
        })
    W_dc, _, dW_dc = fp.build_log_grid(1600, 1e-5, 100.0)
    F13_ex = fp.exact_da26_2zone_F(W_dc, 13.5, trap_frac=0.0)
    F17_ex = fp.exact_da26_2zone_F(W_dc, 17.0, trap_frac=0.0)
    dp13_ex = fp.fit_dual_maxwellian_kappa_pinned(W_dc, dW_dc, F13_ex, T_M_pin=0.03125, E0=1.5 * 0.03125)
    dp17_ex = fp.fit_dual_maxwellian_kappa_pinned(W_dc, dW_dc, F17_ex, T_M_pin=0.03125, E0=1.5 * 0.03125)
    da2z_conv.append({
        "method": "exact_continuum", "N_E": 1600,
        "Te_13p5": (2.0 / 3.0) * float(np.sum(W_dc * F13_ex * dW_dc)),
        "Te_17p0": (2.0 / 3.0) * float(np.sum(W_dc * F17_ex * dW_dc)),
        "gain_13p5_pct": 100.0 * dp13_ex["f_nt_gain_pinned"],
        "gain_17p0_pct": 100.0 * dp17_ex["f_nt_gain_pinned"],
    })
    conv["da26_2zone_NE"] = da2z_conv

    # 4b. Hardest tail pure-Fermi (Bg=0.10, Lambda=0.4456, p=3.244, nu_c=0) vs exact analytical: 2nd-order TVD & 1st-order upwind
    lam_h = fp.g_fermi(0.10) / 2.2
    W_ex_h = 0.09375 / (1.0 - lam_h)
    hard_rows = []
    for ne, wmax in [(400, 200.0), (800, 400.0), (1200, 400.0), (1600, 800.0), (2400, 1600.0)]:
        s = fp.solve_1d_steady(N_E=ne, W_min=1e-5, W_max=wmax, T_e0=0.0625, Lambda=lam_h, second_order=True)
        s1 = fp.solve_1d_steady(N_E=ne, W_min=1e-5, W_max=wmax, T_e0=0.0625, Lambda=lam_h, second_order=False)
        F_ex = fp.exact_pure_fermi_F(s["W"], 0.0625, lam_h)
        L1 = float(np.sum(np.abs(s["F"] - F_ex) * s["dW"]))
        L1_1st = float(np.sum(np.abs(s1["F"] - F_ex) * s1["dW"]))
        p_num = fp.measure_power_law_index(s["W"], s["F"], 1.0, 20.0)
        hard_rows.append({
            "N_E": ne, "W_max": wmax, "W_tot": s["W_tot"], "W_exact": W_ex_h,
            "W_rel_err": abs(s["W_tot"] - W_ex_h) / W_ex_h,
            "W_rel_err_1st": abs(s1["W_tot"] - W_ex_h) / W_ex_h,
            "p_num": p_num, "p_exact": 1.0 + 1.0 / lam_h,
            "L1_err": L1, "L1_err_1st": L1_1st, "top_bin_E_frac": s["top_bin_energy_frac"],
        })
    conv["pure_fermi_hard_Bg0p1"] = hard_rows

    # 4c. 1D time-dependent (Da+26 1-zone transition, t_end=17.0) dt and N_E convergence
    def da_lam(t):
        if t < 4.5: return 0.0
        bg = 0.70 - 0.5 * (0.70 - 0.16) * (1.0 + np.tanh((t - 14.5) / 0.5))
        return 0.095 * fp.g_fermi(bg)

    dt_rows = []
    for dt in [0.10, 0.05, 0.02, 0.01]:
        td = fp.solve_1d_timedep(N_E=800, W_min=1e-5, W_max=100.0, T_e0=0.03125,
                                 t_end=17.0, dt=dt, Lambda_func=da_lam, closed_box=True)
        Te_e = (2.0 / 3.0) * td["W_end"]
        Fm_e = fp.maxwellian_F(td["W"], Te_e); Fm_e /= np.sum(Fm_e * td["dW"])
        tf = fp.threshold_fractions(td["W"], td["dW"], td["F"], td["W_end"], mult=3.0)
        dt_rows.append({
            "dt": dt, "W_end": td["W_end"], "Te_end": Te_e,
            "f_n_gt3Wlate": tf["f_n_gt_cut"],
            "L1_to_Maxwellian": float(np.sum(np.abs(td["F"] - Fm_e) * td["dW"])),
            "energy_err": td["energy_err"],
        })
    conv["timedep_1d_dt"] = dt_rows

    td_ne_rows = []
    for ne in [200, 400, 800, 1600]:
        td = fp.solve_1d_timedep(N_E=ne, W_min=1e-5, W_max=100.0, T_e0=0.03125,
                                 t_end=17.0, dt=0.02, Lambda_func=da_lam, closed_box=True)
        Te_e = (2.0 / 3.0) * td["W_end"]
        Fm_e = fp.maxwellian_F(td["W"], Te_e); Fm_e /= np.sum(Fm_e * td["dW"])
        tf = fp.threshold_fractions(td["W"], td["dW"], td["F"], td["W_end"], mult=3.0)
        td_ne_rows.append({
            "N_E": ne, "W_end": td["W_end"], "Te_end": Te_e,
            "f_n_gt3Wlate": tf["f_n_gt_cut"],
            "L1_to_Maxwellian": float(np.sum(np.abs(td["F"] - Fm_e) * td["dW"])),
            "energy_err": td["energy_err"],
        })
    conv["timedep_1d_NE"] = td_ne_rows

    # 4d. 2D pitch-angle convergence (N_E, N_mu) and W_max
    g2d_rows = []
    for ne, nmu in [(80, 16), (160, 32), (240, 48), (320, 64)]:
        s2 = fp.solve_2d_steady(N_E=ne, N_mu=nmu, W_min=1e-4, W_max=200.0, T_e0=0.0625,
                                dT_dir=DT_DIR_BASE, Lambda=lam_c, Lambda_bet=-0.05, nu_sc=5.0)
        dd = fp.fit_dual_maxwellian_kappa(s2["W"], s2["dW"], s2["F"], E0=W0_125)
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
                                dT_dir=DT_DIR_BASE, Lambda=lam_c, Lambda_bet=-0.05, nu_sc=5.0)
        dd = fp.fit_dual_maxwellian_kappa(s2["W"], s2["dW"], s2["F"], E0=W0_125)
        wmax2d_rows.append({
            "W_max": wmax, "W_tot": s2["W_tot"],
            "Tpar_over_Tperp": s2["Tpar_over_Tperp"],
            "f_nt_E_A21_pct": 100.0 * dd["f_nt_E_A21"],
            "f_nt_gain_net_pct": 100.0 * dd["f_nt_gain_net_A21"],
            "energy_err": s2["energy_err"],
            "top_bin_E_frac": s2["top_bin_energy_frac"],
        })
    conv["steady_2d_Wmax"] = wmax2d_rows

    # 4e. Post-release Coulomb thermalization convergence from exact source (dt, N_E, & 2nd-order CN)
    Te0_p = 0.0625; W0_p = 1.5 * Te0_p; Tinj_p = Te0_p + DT_DIR_BASE
    lam_p = fp.g_fermi(0.10) / 2.2
    pr_conv_rows = []
    for ne_p, dt_p in [(800, 0.05), (1600, 0.05), (1600, 0.025), (1600, 0.0125), (3200, 0.025)]:
        Wp, ep, dWp, F0p, _, _ = _exact_pure_fermi_quad(Tinj_p, lam_p, N_E=ne_p)
        F0p = F0p / np.sum(F0p * dWp)
        W_src_p = float(np.sum(Wp * F0p * dWp))
        dW_src_p = W_src_p - W0_p
        td_p = fp.solve_1d_timedep(
            N_E=ne_p, W_min=EXACT_WMIN_FAC * Tinj_p, W_max=EXACT_WMAX_FAC * Tinj_p,
            T_e0=Te0_p, t_end=50.0, dt=dt_p,
            nu_c_func=lambda t: 1.0, T_bg_func=lambda t: Tinj_p,
            closed_box=True, F_init=F0p, save_times=[10.0, 50.0],
        )
        row_p = {"scheme": "BE", "N_E": ne_p, "dt": dt_p, "energy_err": td_p["energy_err"]}
        for ts in [10.0, 50.0]:
            Fs = td_p["snapshots"][round(ts, 6)]
            Wm = float(np.sum(td_p["W"] * Fs * td_p["dW"]))
            dp = fp.fit_dual_maxwellian_kappa_pinned(td_p["W"], td_p["dW"], Fs, T_M_pin=Tinj_p, E0=W0_p)
            dd = fp.fit_dual_maxwellian_kappa(td_p["W"], td_p["dW"], Fs, E0=W0_p)
            tag = f"t{int(ts)}"
            row_p[f"coll_{tag}_pct"] = 100.0 * (W_src_p - Wm) / dW_src_p
            row_p[f"tail_{tag}_pct"] = 100.0 * (dp["E_nt_pinned"] - dp["N_nt_pinned"] * W0_p) / dW_src_p
            row_p[f"freeG_{tag}_pct"] = 100.0 * dd["f_nt_gain_net_A21"]
        pr_conv_rows.append(row_p)

    # Independent 2nd-order Crank-Nicolson time stepping at N_E=1600, dt=0.025
    Wp, ep, dWp, F0p, _, _ = _exact_pure_fermi_quad(Tinj_p, lam_p, N_E=1600)
    F0p = F0p / np.sum(F0p * dWp)
    W_src_p = float(np.sum(Wp * F0p * dWp))
    dW_src_p = W_src_p - W0_p
    Mp, _, _ = fp._build_1d_flux_matrix(Wp, ep, dWp, 0.0, 0.0, 1.0, Tinj_p, np.full(1600, 1e300))
    Ip = sparse.eye(1600, format="csc")
    solve_cn = factorized((Ip + 0.0125 * Mp).tocsc())
    R_cn = (Ip - 0.0125 * Mp).tocsc()
    F_cn = F0p.copy()
    cn_sn = {}
    for k_cn in range(1, 2001):
        F_cn = solve_cn(R_cn @ F_cn)
        tc = round(k_cn * 0.025, 6)
        if tc in (10.0, 50.0):
            cn_sn[tc] = F_cn.copy()
    row_cn = {"scheme": "CN", "N_E": 1600, "dt": 0.025, "energy_err": abs(float(np.sum(F_cn * dWp)) - 1.0)}
    for ts in [10.0, 50.0]:
        Fs = cn_sn[ts]
        Wm = float(np.sum(Wp * Fs * dWp))
        dp = fp.fit_dual_maxwellian_kappa_pinned(Wp, dWp, Fs, T_M_pin=Tinj_p, E0=W0_p)
        dd = fp.fit_dual_maxwellian_kappa(Wp, dWp, Fs, E0=W0_p)
        tag = f"t{int(ts)}"
        row_cn[f"coll_{tag}_pct"] = 100.0 * (W_src_p - Wm) / dW_src_p
        row_cn[f"tail_{tag}_pct"] = 100.0 * (dp["E_nt_pinned"] - dp["N_nt_pinned"] * W0_p) / dW_src_p
        row_cn[f"freeG_{tag}_pct"] = 100.0 * dd["f_nt_gain_net_A21"]
    pr_conv_rows.append(row_cn)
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
    print("[4/4] Grid-invariance audit & convergence tables...")
    cv = run_convergence()
    print(f"  done in {time.time()-t3:.1f}s")

    out = {
        "meta": {
            "problem_id": "PC-007892",
            "runtime_s": time.time() - t0,
            "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS"),
            "fit_objective": "energy_conserving_continuum_Hellinger_E",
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

    print("\n--- GRID-INVARIANCE AUDIT (bg=0 & 1.5, W_min = 1e-2, 1e-4, 1e-6 T_inj) ---")
    for r in cv["grid_invariance_audit"]["wmin_and_metric_scan"]:
        vals = [f"{r['by_wmin'][k]['hellinger_E_gain_pct']:.2f}%" for k in ("1e-02", "1e-04", "1e-06")]
        fvals = [f"{r['by_wmin'][k]['free_hellinger_E_gain_pct']:.2f}%" for k in ("1e-02", "1e-04", "1e-06")]
        print(f"  bg={r['Bg_B0']:3.1f} be={r['beta_e']:5.3f}: pin={vals} | free={fvals}")

    print("\n--- ARNOLD+21 BENCHMARK ---")
    print("  RMSE:", bm["arnold2021_rmse"])

    print("\n--- FIREHOSE-CAPPED EXACT CONTINUUM GAIN PARTITION (bg=0.0, 0.5, 1.5) ---")
    for r in pm["beta_bg_firehose_steady"]:
        if r["Bg_B0"] in (0.0, 0.5, 1.5):
            tag = "CAP" if r["firehose_active"] else "geo"
            print(f"  bg={r['Bg_B0']:3.1f} beta={r['beta_e']:5.3f} [{tag}]: dW={r['dW_tot']:.4f}, p={r['p_eff']:5.2f}, "
                  f"pin_gain={r['f_nt_gain_pinned_pct']:5.2f}%, free_gain={r['f_nt_gain_net_pct']:5.2f}%, pin_E={r['f_nt_E_pinned_pct']:5.2f}%")

    print("\n--- POST-RELEASE THERMALIZATION (exact Bg=0.10 source, N_E=1600, dt=0.025) ---")
    for r in pm["post_release_thermalization"]["snapshots"]:
        print(f"  nu_c*t={r['nu_c_t_prop']:5.1f}: coll={r['coll_heat_share_of_src_gain_pct']:5.2f}%, "
              f"pin_tail={r['remaining_tail_gain_pinned_of_src_gain_pct']:5.2f}%, free_g={r['remaining_f_nt_gain_net_pct']:5.2f}%, free_E={r['remaining_f_nt_E_A21_pct']:5.2f}%")


if __name__ == "__main__":
    main()

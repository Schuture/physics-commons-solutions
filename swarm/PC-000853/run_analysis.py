#!/usr/bin/env python3
"""
Complete reproducible analysis pipeline for PC-000853:
"Escaping ionizing-photon budget of galaxies during hydrogen reionization."

Run (single CPU core, low RAM):
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
  python3 -u run_analysis.py
"""

from __future__ import annotations

import json
import os
import sys
import time
from itertools import product
from pathlib import Path
from typing import Any, Callable, Dict, List, Tuple

import numpy as np
from scipy import integrate
from scipy.stats import norm, qmc

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import reion_physics as rp
import obs_likelihoods as ol

RES_DIR = HERE / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

# Global numerical settings (validated in Module 8 + one step beyond)
DZ_FID = 0.02
DM_FID = 0.05
M_BRIGHT_FID = -24.0
NGH_FID = 0  # 0 = exact analytic closed-form piecewise-lognormal integral
Z_START = 20.0
Z_END_GRID = 4.0


def _weighted_quantiles(values: np.ndarray, weights: np.ndarray, qs=(0.16, 0.50, 0.84)) -> List[float]:
    w = weights / np.sum(weights)
    order = np.argsort(values)
    v = values[order]
    cw = np.cumsum(w[order])
    return [float(np.interp(q, cw, v)) for q in qs]


def _ess(weights: np.ndarray) -> float:
    s = np.sum(weights)
    if s <= 0.0:
        return 0.0
    wn = weights / s
    return float(1.0 / np.sum(wn**2))


def _eval_model(
    label: str,
    uvlf: str,
    xi_model: str,
    fesc_model: str,
    M_lim: float,
    C_val: float,
    T_K: float,
    case: str = "B",
    cosmo: rp.Cosmology = rp.COSMO_PLANCK18,
    he2_mode: str = "tanh_3.5",
    sigma_xi_dex: float = 0.0,
    sigma_xi_fn: Callable[[np.ndarray, float], np.ndarray] | None = None,
    xi0_escape_corr: bool = False,
    sigma_beta: float = 0.34,
    dz: float = DZ_FID,
    dM: float = DM_FID,
    minihalo_mode: str | None = None,
    minihalo_Gamma12: float = 0.15,
    minihalo_t100_min: float = 0.1,
    minihalo_delta_var: float = 1.0,
    direct_log_xifesc: float | None = None,
    eta_M: float = 0.0,
    gamma_z: float = 0.0,
    M_turn: float = -12.3,
    beta_turn: float = 0.0,
) -> Tuple[rp.ReionResult, Dict[str, Any]]:
    ndot_fn = lambda z: rp.compute_ndot_ion(
        z, uvlf=uvlf, xi_model=xi_model, fesc_model=fesc_model,
        M_lim=M_lim, M_bright=M_BRIGHT_FID, dM=dM,
        sigma_xi_dex=sigma_xi_dex, sigma_xi_fn=sigma_xi_fn, xi0_escape_corr=xi0_escape_corr,
        sigma_beta=sigma_beta, n_gh=NGH_FID,
        direct_log_xifesc=direct_log_xifesc, eta_M=eta_M, gamma_z=gamma_z,
        M_turn=M_turn, beta_turn=beta_turn,
    )
    res = rp.solve_reionization(
        ndot_fn, cosmo=cosmo, C_func=C_val, T_K=T_K, case=case,
        z_start=Z_START, z_end_grid=Z_END_GRID, dz=dz, he2_mode=he2_mode,
        minihalo_mode=minihalo_mode, minihalo_Gamma12=minihalo_Gamma12,
        minihalo_t100_min=minihalo_t100_min, minihalo_delta_var=minihalo_delta_var,
    )
    chi_dict = {}
    for lik in ol.ALL_LIKELIHOODS:
        cb = lik.chi2_breakdown(res.tau_e, res.z, res.x_HI, res.ndot_ion)
        chi_dict[lik.name] = {k: float(v) for k, v in cb.items()}

    def at_z(arr: np.ndarray, zv: float) -> float:
        return float(np.interp(zv, res.z[::-1], arr[::-1]))

    info = {
        "label": label,
        "uvlf": uvlf, "xi": xi_model, "fesc": fesc_model,
        "M_lim": M_lim, "C": C_val, "T_K": T_K, "case": case,
        "cosmo": cosmo.name, "sigma_xi_dex": sigma_xi_dex,
        "C_alpha_rec_1e12": float(C_val * rp.alpha_rec(T_K, case) * 1e12),
        "tau_e": float(res.tau_e),
        "z_50": float(res.z_50),
        "z_90": float(res.z_90),
        "z_end": float(res.z_end),
        "x_HI_z": {f"{z:.1f}": at_z(res.x_HI, z) for z in [5.5, 5.8, 6.0, 6.5, 7.0, 8.0, 9.0, 10.0, 12.0]},
        "log_ndot_z": {f"{z:.0f}": float(np.log10(max(at_z(res.ndot_ion, z), 1e-100))) for z in [5, 6, 7, 8, 9, 10, 12, 14]},
        "log_xifesc_eff_z5": float(np.log10(at_z(res.ndot_ion, 5.0) / rp.compute_rho_uv(5.0, uvlf=uvlf, M_lim=M_lim, M_bright=M_BRIGHT_FID, dM=dM))),
        "log_xifesc_eff_z7": float(np.log10(at_z(res.ndot_ion, 7.0) / rp.compute_rho_uv(7.0, uvlf=uvlf, M_lim=M_lim, M_bright=M_BRIGHT_FID, dM=dM))),
        "N_emit_z5.5": at_z(res.N_emit_per_H, 5.5),
        "N_rec_z5.5": at_z(res.N_rec_per_H, 5.5),
        "N_emit_zend": at_z(res.N_emit_per_H, res.z_end) if np.isfinite(res.z_end) else float("nan"),
        "chi2": chi_dict,
    }
    return res, info


# ---------------------------------------------------------------------------
# Module 1: Literature baselines & audits
# ---------------------------------------------------------------------------
def run_module1_audits() -> Dict[str, Any]:
    print("[Module 1] Baselines & literature audits...")
    out: Dict[str, Any] = {}

    # 1a. Munoz+24 (2404.07250) Table 1 + Fig 1 + Fig 3 (Munoz24 cosmo, C=3, T=2e4K, Case B, step HeII z=4)
    m24_specs = [
        ("R15_preJWST",         "B21_D24",  "R15",        "R15_20",         -13.0,  3.0, 2e4),
        ("M24_S24a_R15f20",     "B21_D24",  "Simmonds24a","R15_20",         -13.0,  3.0, 2e4),
        ("M24_fiducial",        "B21_D24",  "Simmonds24a","Ch22_ZF24_cap",     -13.0,  3.0, 2e4),
        ("M24_fid_postcap",     "B21_D24",  "Simmonds24a","Ch22_ZF24_postcap", -13.0,  3.0, 2e4),
        ("M24_fid_uncap",       "B21_D24",  "Simmonds24a","Ch22_ZF24_uncap",   -13.0,  3.0, 2e4),
        ("M24_fid_zcap9",       "B21_D24",  "Simmonds24a_zcap","Ch22_ZF24_cap",-13.0,  3.0, 2e4),
        ("M24_fid_C20",         "B21_D24",  "Simmonds24a","Ch22_ZF24_cap",     -13.0, 20.0, 2e4),
        ("M24_postcap_C20",     "B21_D24",  "Simmonds24a","Ch22_ZF24_postcap", -13.0, 20.0, 2e4),
        ("M24_Endsley23",       "B21_D24",  "Endsley23",  "Ch22_ZF24_cap",     -13.0,  3.0, 2e4),
        ("M24_Endsley23_postcap","B21_D24", "Endsley23",  "Ch22_ZF24_postcap", -13.0,  3.0, 2e4),
        ("M24_const_f10",       "B21_D24",  "Simmonds24a","const_10",          -13.0,  3.0, 2e4),
        ("M24_FB22_turn_post",  "FB22_D24", "Simmonds24a","Ch22_ZF24_postcap", -13.0,  3.0, 2e4),
        ("M24_FB22_turn_pre",   "FB22_D24", "Simmonds24a","Ch22_ZF24_cap",     -13.0,  3.0, 2e4),
        ("M24_Mlim11_f03",      "B21_D24",  "Simmonds24a","const_03",       -11.0,  3.0, 2e4),
        ("M24_xi25.5_M14",      "B21_D24",  "const_25.5", "Ch22_ZF24_cap",  -14.0,  3.0, 2e4),
        ("M24_VANDELS",         "B21_D24",  "Simmonds24a","VANDELS_ZF24_cap",-13.0, 3.0, 2e4),
    ]
    m24_paper_tau = {
        "R15_preJWST": 0.055, "M24_S24a_R15f20": 0.080, "M24_fiducial": 0.096,
        "M24_Endsley23": 0.074, "M24_const_f10": 0.070, "M24_FB22_turn_post": 0.076,
    }
    m24_rows = []
    for lbl, uvlf, xi, fe, ml, C, T in m24_specs:
        _, info = _eval_model(lbl, uvlf, xi, fe, ml, C, T, case="B", cosmo=rp.COSMO_MUNOZ24, he2_mode="step_4.0")
        info["munoz24_paper_tau"] = m24_paper_tau.get(lbl, None)
        m24_rows.append(info)
        pstr = f" (paper {m24_paper_tau[lbl]:.3f})" if lbl in m24_paper_tau else ""
        print(f"  {lbl:20s}: tau={info['tau_e']:.4f}{pstr}, z50={info['z_50']:.2f}, z_end={info['z_end']:.2f}")
    # Also exact M24 Fig. 3 black curve: M_lim=-17, f_esc=0.15
    res_f15 = rp.solve_reionization(
        lambda z: rp.compute_ndot_ion(z, "B21_D24", "Simmonds24a", "const_10", -17.0, eff_scale=1.5),
        cosmo=rp.COSMO_MUNOZ24, C_func=3.0, T_K=2e4, case="B", he2_mode="step_4.0",
    )
    m24_rows.append({"label": "M24_Mlim17_f15_exact", "tau_e": res_f15.tau_e, "z_50": res_f15.z_50, "z_end": res_f15.z_end})
    out["munoz24_reproduction"] = m24_rows

    # 1b. Giovinazzo+26 (2607.22834) Table 1 vs Table 2 audit + Pareto check
    g26_tab2 = [
        (5, 51.12, 0.00), (6, 51.05, 0.00), (7, 50.83, 0.51), (8, 50.64, 0.76),
        (9, 50.47, 0.88), (10, 50.27, 0.94), (11, 50.10, 0.97), (12, 49.88, 0.98),
        (13, 49.70, 0.99), (14, 49.41, 0.99), (15, 49.30, 1.00),
    ]
    imp_log_xf = []
    g26_audit_rows = []
    for z, lognd_tab2, xhi_tab2 in g26_tab2:
        rho = rp.compute_rho_uv(float(z), "GLIMPSE_G26", M_lim=-13.0, M_bright=-23.0, dM=0.05)
        lxf = lognd_tab2 - np.log10(rho)
        if 5 <= z <= 13:
            imp_log_xf.append(lxf)
        g26_audit_rows.append({"z": z, "log_rho_uv": float(np.log10(rho)), "log_ndot_tab2": lognd_tab2, "implied_log_xifesc": float(lxf), "xhi_tab2": xhi_tab2})
    mean_lxf = float(np.mean(imp_log_xf))
    std_lxf = float(np.std(imp_log_xf, ddof=1))
    # Run Giovinazzo+26 exact ODE (C=3, T=1e4K, Case B, cosmo h=0.7 Om=0.3 as in 2607.22834 Sec.1)
    res_g26, info_g26 = _eval_model(
        "G26_exact_C3_1e4K", "GLIMPSE_G26", "G26_mean", "const_10", -13.0, 3.0, 1e4,
        cosmo=rp.COSMO_MUNOZ24, he2_mode="tanh_3.5", direct_log_xifesc=mean_lxf,
    )
    res_g26_ind, info_g26_ind = _eval_model(
        "G26_indep_C3_1e4K", "GLIMPSE_G26", "G26_mean", "const_10", -13.0, 3.0, 1e4,
        cosmo=rp.COSMO_MUNOZ24, he2_mode="tanh_3.5",
    )
    # Pareto check on Exp(mu=0.10), truncated [0,1], and LogNormal matching P(>0.1)=0.20, frac=0.87
    u = np.linspace(0.0, 1.0, 200001)
    p_exp = np.exp(-u / 0.10)
    p_exp /= np.trapezoid(p_exp, u)
    m_exp = float(np.trapezoid(u * p_exp, u))
    gt_exp = float(np.trapezoid(p_exp[u >= 0.1], u[u >= 0.1]))
    fr_exp = float(np.trapezoid((u * p_exp)[u >= 0.1], u[u >= 0.1]) / m_exp)
    a_n = norm.ppf(0.80)
    b_n = norm.ppf(0.13)
    sig_ln = float(a_n - b_n)
    med_ln = float(0.1 * np.exp(-a_n * sig_ln))
    # Solve exact truncated [0,1] two-component exponential mixture matching (mean=0.10, P(>0.1)=0.20, frac=0.87)
    from scipy.optimize import root as _scipy_root
    def _exp_mix_stats(w: float, m1: float, m2: float):
        p1 = np.exp(-u / m1); p1 /= np.trapezoid(p1, u)
        p2 = np.exp(-u / m2); p2 /= np.trapezoid(p2, u)
        p = w * p1 + (1.0 - w) * p2
        mu_m = float(np.trapezoid(u * p, u))
        gt_m = float(np.trapezoid(p[u >= 0.1], u[u >= 0.1]))
        fr_m = float(np.trapezoid((u * p)[u >= 0.1], u[u >= 0.1]) / mu_m)
        return mu_m, gt_m, fr_m
    _sol = _scipy_root(
        lambda x: [v - t for v, t in zip(_exp_mix_stats(1.0 / (1.0 + np.exp(-x[0])), np.exp(x[1]), np.exp(x[2])), (0.10, 0.20, 0.87))],
        [-1.4, np.log(0.6), np.log(0.016)],
        method="hybr",
    )
    w_ex = float(1.0 / (1.0 + np.exp(-_sol.x[0])))
    m1_ex, m2_ex = float(np.exp(_sol.x[1])), float(np.exp(_sol.x[2]))
    mu_ex, gt_ex, fr_ex = _exp_mix_stats(w_ex, m1_ex, m2_ex)
    mu_pt, gt_pt, fr_pt = _exp_mix_stats(0.20, 0.435, 0.01625)
    out["giovinazzo26_audit"] = {
        "rows": g26_audit_rows,
        "implied_log_xifesc_z5_13_mean": mean_lxf,
        "implied_log_xifesc_z5_13_std": std_lxf,
        "indep_log_xifesc": 24.45,
        "covariance_plus_jensen_dex": float(mean_lxf - 24.45),
        "covariance_plus_jensen_factor": float(10.0 ** (mean_lxf - 24.45)),
        "tension_vs_BD24_z5_dex": float(mean_lxf - ol.BD24_LOG_XIFESC_Z5_M11.val),
        "tension_vs_BD24_z5_sigma": float((mean_lxf - ol.BD24_LOG_XIFESC_Z5_M11.val) / ol.BD24_LOG_XIFESC_Z5_M11.err_hi),
        "exact_model": info_g26,
        "indep_model": info_g26_ind,
        "pareto_exp_mu0.10_trunc01": {"mean": m_exp, "frac_sources_gt_0.1": gt_exp, "frac_photons_gt_0.1": fr_exp},
        "pareto_lognormal_match_20_87": {"sigma_ln": sig_ln, "sigma_dex": float(sig_ln / np.log(10.0)), "median": med_ln, "untrunc_mean": float(med_ln * np.exp(0.5 * sig_ln**2))},
        "pareto_2point_mass_illustrative": {"w_strong": 0.20, "f_strong": 0.435, "w_weak": 0.80, "f_weak": 0.01625, "mean": 0.10, "sep_dex": float(np.log10(0.435 / 0.01625)), "if_trunc_exp_instead": {"mean": mu_pt, "frac_sources_gt_0.1": gt_pt, "frac_photons_gt_0.1": fr_pt}},
        "pareto_2comp_trunc_exp_match_20_87": {"converged": bool(_sol.success), "w_strong": w_ex, "scale_strong": m1_ex, "w_weak": 1.0 - w_ex, "scale_weak": m2_ex, "mean": mu_ex, "frac_sources_gt_0.1": gt_ex, "frac_photons_gt_0.1": fr_ex},
    }
    print(f"  G26 implied log<xi*f> = {mean_lxf:.3f} +/- {std_lxf:.3f} (+{mean_lxf-24.45:.3f} dex vs 24.45), tau={info_g26['tau_e']:.4f}, z_end={info_g26['z_end']:.2f}")

    # 1c. Davies+24 vs Asthana+24 Clumping factor from Zhu+23 MFP + Davies+24/Gaikwad+23 Gamma_12
    c_rows = []
    # Match Zhu+23 redshifts with Davies+24 Table 1 (nearest z or G23 at z=5.08)
    pairs = [
        (5.08, 0.557, 0.218, 0.376, 9.33, 1.80, 2.06, "G23_G12 + Zhu23_MFP"),
        (5.31, 0.503, 0.074, 0.113, 5.40, 1.40, 1.47, "D24_G12 + Zhu23_MFP"),
        (5.65, 0.343, 0.055, 0.110, 3.31, 1.34, 2.74, "D24_G12 + Zhu23_MFP"),
        (5.93, 0.185, 0.035, 0.063, 0.81, 0.48, 0.73, "D24_G12 + Zhu23_MFP"),
    ]
    rng = np.random.default_rng(42)
    for z, G, Glo, Ghi, lp, llo, lhi, src in pairs:
        # Monte Carlo split-normal error propagation for C_obs
        n_mc = 20000
        u1, u2 = rng.standard_normal(n_mc), rng.standard_normal(n_mc)
        Gs = np.clip(G + np.where(u1 >= 0, u1 * Ghi, u1 * Glo), 0.01, None)
        lps = np.clip(lp + np.where(u2 >= 0, u2 * lhi, u2 * llo), 0.05, None)
        c_B1_a1 = np.array([rp.clumping_from_gamma_mfp(z, g, l, rp.COSMO_DAVIES24, 1.0, 1.0, 1e4, "B") for g, l in zip(Gs, lps)])
        c_A1_a1 = c_B1_a1 * rp.alpha_B(1e4) / rp.alpha_A(1e4)
        c_B1_a3 = np.array([rp.clumping_from_gamma_mfp(z, g, l, rp.COSMO_DAVIES24, 1.0, 3.0, 1e4, "B") for g, l in zip(Gs, lps)])
        c_A1_a3 = c_B1_a3 * rp.alpha_B(1e4) / rp.alpha_A(1e4)
        c_B2_a1 = c_B1_a1 * rp.alpha_B(1e4) / rp.alpha_B(2e4)
        q_D = np.quantile(c_B1_a1, [0.16, 0.50, 0.84])
        q_A3 = np.quantile(c_A1_a3, [0.16, 0.50, 0.84])
        c_rows.append({
            "z": z, "src": src, "Gamma12": G, "lam_pMpc": lp,
            "C_B_1e4_alam1_q": [float(v) for v in q_D],
            "C_B_1e4_alam1_med": float(q_D[1]),
            "C_A_1e4_alam1_med": float(np.median(c_A1_a1)),
            "C_B_1e4_alam3_med": float(np.median(c_B1_a3)),
            "C_A_1e4_alam3_q": [float(v) for v in q_A3],
            "C_B_2e4_alam1_med": float(np.median(c_B2_a1)),
            "C_alpha_1e12_alam1_med": float(q_D[1] * rp.alpha_B(1e4) * 1e12),
            "C_alpha_1e12_alam3_med": float(q_A3[1] * rp.alpha_A(1e4) * 1e12),
        })
    # Also scan (alpha_b, alpha_lam) sensitivity grid at z=5.65
    ab_grid = [0.0, 0.5, 1.0, 1.5, 2.0]
    al_grid = [0.0, 0.5, 1.0, 1.5, 2.0, 3.0]
    c_grid = np.zeros((len(ab_grid), len(al_grid)))
    for i, ab in enumerate(ab_grid):
        for j, al in enumerate(al_grid):
            c_grid[i, j] = rp.clumping_from_gamma_mfp(5.65, 0.343, 3.31, rp.COSMO_DAVIES24, ab, al, 1e4, "B")
    # Check local-source Gamma12 implied by Cain+25a & Giovinazzo+26 at z=5.0, 6.0
    lsa_checks = [
        {"z": 5.08, "ndot_src": "Cain25a_z5", "ndot": 8.70e50, "lam_pMpc": 9.33, "Gamma12_pred_as2_al1": rp.gamma12_from_ndot_mfp(5.08, 8.70e50, 9.33, 2.0, 1.0), "Gamma12_obs_G23": 0.508},
        {"z": 5.08, "ndot_src": "G26_z5",     "ndot": 10**51.12, "lam_pMpc": 9.33, "Gamma12_pred_as2_al1": rp.gamma12_from_ndot_mfp(5.08, 10**51.12, 9.33, 2.0, 1.0), "Gamma12_obs_G23": 0.508},
        {"z": 5.93, "ndot_src": "Cain25a_z6", "ndot": 17.67e50, "lam_pMpc": 0.81, "Gamma12_pred_as2_al1": rp.gamma12_from_ndot_mfp(5.93, 17.67e50, 0.81, 2.0, 1.0), "Gamma12_obs_D24": 0.185},
        {"z": 5.93, "ndot_src": "G26_z6",     "ndot": 10**51.05, "lam_pMpc": 0.81, "Gamma12_pred_as2_al1": rp.gamma12_from_ndot_mfp(5.93, 10**51.05, 0.81, 2.0, 1.0), "Gamma12_obs_D24": 0.185},
        {"z": 5.93, "ndot_src": "G23_z6",     "ndot": 7.01e50, "lam_pMpc": 0.81, "Gamma12_pred_as2_al1": rp.gamma12_from_ndot_mfp(5.93, 7.01e50, 0.81, 2.0, 1.0), "Gamma12_obs_D24": 0.185},
    ]
    # Also compute implied C_eff(z=5.65) in Case B(1e4) matching Gaikwad+23 MFP=22.96/0.674/6.6=5.16 pMpc
    lam_g23_z56 = 22.961 / 0.674 / 6.6
    out["clumping_audit"] = {
        "zhu23_rows": c_rows,
        "z56_G23_self_consistent_C_B1e4_al1": rp.clumping_from_gamma_mfp(5.6, 0.319, lam_g23_z56, rp.COSMO_PLANCK18, 1.0, 1.0, 1e4, "B"),
        "z56_G23_self_consistent_C_A1e4_al3": rp.clumping_from_gamma_mfp(5.6, 0.319, lam_g23_z56, rp.COSMO_PLANCK18, 1.0, 3.0, 1e4, "A"),
        "alpha_grid_z565": {"alpha_b": ab_grid, "alpha_lam": al_grid, "C_B_1e4": c_grid.tolist()},
        "lsa_gamma_checks": lsa_checks,
        "note_CaseA_vs_B": "Switching Case B -> Case A at fixed (Gamma, lam_mfp) lowers C by alpha_A/alpha_B = 1.658 at 1e4K without changing C*alpha_rec or t_rec; only alpha_lam=1->3 reduces physical C*alpha_rec by 1.88x.",
    }
    out["bosman_davies24_check"] = {
        "BD24_z5_M11": 24.28, "BD24_z5_M17": 24.46,
        "Munoz24_fid_z5_log_xifesc": float(m24_rows[2]["log_xifesc_eff_z5"]),
        "Munoz24_excess_vs_BD24_dex": float(m24_rows[2]["log_xifesc_eff_z5"] - 24.28),
        "Munoz24_excess_vs_BD24_factor": float(10.0 ** (m24_rows[2]["log_xifesc_eff_z5"] - 24.28)),
    }
    print(f"  Muñoz+24 fiducial at z=5: log<xi*f> = {m24_rows[2]['log_xifesc_eff_z5']:.3f} vs BD24 24.28 (+{m24_rows[2]['log_xifesc_eff_z5']-24.28:.3f} dex)")
    return out


# ---------------------------------------------------------------------------
# Module 2: Exact causal Gnedin (2023) mini-halo sink evaluation
# ---------------------------------------------------------------------------
def run_module2_minihalos() -> Dict[str, Any]:
    print("[Module 2] Causal Gnedin+23 (2312.00891) mini-halo sink...")
    # Evaluate on two representative histories: early (Munoz+24 fiducial) and late (GLIMPSE + Simmonds24b + const f=0.09)
    nd_early = lambda z: rp.compute_ndot_ion(z, "B21_D24", "Simmonds24a", "Ch22_ZF24_cap", -13.0)
    nd_late = lambda z: rp.compute_ndot_ion(z, "GLIMPSE_G26", "Simmonds24b_flat", "const_10", -13.0, eff_scale=0.90)

    # First baseline without mini-halos
    r_early_0 = rp.solve_reionization(nd_early, C_func=3.0, T_K=1e4, case="B")
    r_late_0 = rp.solve_reionization(nd_late, C_func=3.0, T_K=1e4, case="B")

    rows = []
    for hname, nd_fn, r0 in [("Early_M24", nd_early, r_early_0), ("Late_viable", nd_late, r_late_0)]:
        for mode in ["PL", "FID", "SAT"]:
            for g12 in [0.03, 0.15, 0.30, 1.00]:
                # Instantaneous rate derivative (0.45x constant-R_UNI) of Gnedin+23 Eq. (1)
                r_mh = rp.solve_reionization(
                    nd_fn, C_func=3.0, T_K=1e4, case="B",
                    minihalo_mode=mode, minihalo_Gamma12=g12, minihalo_t100_min=0.1, minihalo_delta_var=1.0,
                    minihalo_deriv_mode="const_rate",
                )
                dC, N_mh = rp.gnedin23_excess_deltaC(r_mh.z, r_mh.Q_HII, rp.COSMO_PLANCK18, g12, mode, 0.1, 1.0, deriv_mode="const_rate")
                idx6 = int(np.argmin(np.abs(r_mh.z - 6.0)))
                idx7 = int(np.argmin(np.abs(r_mh.z - 7.0)))
                rows.append({
                    "history": hname, "psi_mode": mode, "Gamma12": g12, "deriv_mode": "const_rate",
                    "tau_base": float(r0.tau_e), "tau_mh": float(r_mh.tau_e),
                    "dtau": float(r_mh.tau_e - r0.tau_e),
                    "z_end_base": float(r0.z_end), "z_end_mh": float(r_mh.z_end),
                    "dz_end": float(r_mh.z_end - r0.z_end),
                    "dC_mh_z7": float(dC[idx7]), "dC_mh_z6": float(dC[idx6]),
                    "N_mh_excess_z5.5": float(np.interp(5.5, r_mh.z[::-1], N_mh[::-1])),
                    "N_rec_base_z5.5": float(np.interp(5.5, r0.z[::-1], r0.N_rec_per_H[::-1])),
                })
    # Exact expanding-universe derivative check (lower bound: max(0, 1 - 0.55 R_bar/R(t)))
    exact_exp_checks = {}
    for hname, nd_fn, r0, g12 in [("Early_M24", nd_early, r_early_0, 0.30), ("Late_viable", nd_late, r_late_0, 0.15)]:
        r_ex = rp.solve_reionization(
            nd_fn, C_func=3.0, T_K=1e4, case="B",
            minihalo_mode="FID", minihalo_Gamma12=g12, minihalo_t100_min=0.1, minihalo_delta_var=1.0,
            minihalo_deriv_mode="exact_expanding",
        )
        dC_ex, N_ex = rp.gnedin23_excess_deltaC(r_ex.z, r_ex.Q_HII, rp.COSMO_PLANCK18, g12, "FID", 0.1, 1.0, deriv_mode="exact_expanding")
        exact_exp_checks[hname] = {
            "Gamma12": g12, "tau_base": float(r0.tau_e), "tau_mh": float(r_ex.tau_e),
            "dtau": float(r_ex.tau_e - r0.tau_e), "z_end_mh": float(r_ex.z_end),
            "dC_mh_z6": float(np.interp(6.0, r_ex.z[::-1], dC_ex[::-1])),
            "dC_mh_z7": float(np.interp(7.0, r_ex.z[::-1], dC_ex[::-1])),
            "N_mh_excess_z5.5": float(np.interp(5.5, r_ex.z[::-1], N_ex[::-1])),
        }
    # Also test t100_min sensitivity (note Eq. 1 in 2312.00891 breaks down for t100 < 1)
    t100_sens = []
    for tmin in [0.01, 0.05, 0.1, 0.2, 0.5, 1.0]:
        r_mh = rp.solve_reionization(nd_late, C_func=3.0, T_K=1e4, case="B", minihalo_mode="FID", minihalo_Gamma12=0.15, minihalo_t100_min=tmin, minihalo_deriv_mode="const_rate")
        dC, N_mh = rp.gnedin23_excess_deltaC(r_mh.z, r_mh.Q_HII, rp.COSMO_PLANCK18, 0.15, "FID", tmin, 1.0, deriv_mode="const_rate")
        t100_sens.append({
            "t100_min": tmin, "tau_e": float(r_mh.tau_e), "z_end": float(r_mh.z_end),
            "dC_z6": float(np.interp(6.0, r_mh.z[::-1], dC[::-1])),
            "N_mh_z5.5": float(np.interp(5.5, r_mh.z[::-1], N_mh[::-1])),
        })
    # Non-double-counting check: uniform medium (C_base=1.0) + Chan+23 instantaneous excess kernel
    r_late_u = rp.solve_reionization(nd_late, C_func=1.0, T_K=1e4, case="B")
    r_late_mh_tot = rp.solve_reionization(
        nd_late, C_func=1.0, T_K=1e4, case="B",
        minihalo_mode="FID", minihalo_Gamma12=0.15, minihalo_t100_min=0.1, minihalo_delta_var=1.0,
        minihalo_deriv_mode="const_rate",
    )
    dC_u, _ = rp.gnedin23_excess_deltaC(r_late_mh_tot.z, r_late_mh_tot.Q_HII, rp.COSMO_PLANCK18, 0.15, "FID", 0.1, 1.0, deriv_mode="const_rate")
    # Check Munoz+24 with FID Gamma=0.3 + delta_var=1.5 (Gnedin+23 extreme "up to 50% more")
    r_m24_mh_ext = rp.solve_reionization(nd_early, C_func=3.0, T_K=1e4, case="B", minihalo_mode="FID", minihalo_Gamma12=0.30, minihalo_t100_min=0.1, minihalo_delta_var=1.5, minihalo_deriv_mode="const_rate")
    print(f"  Early M24: C=3(1e4K) tau={r_early_0.tau_e:.4f} -> +Gnedin23(0.45x,FID,G=0.3,dv=1.5) tau={r_m24_mh_ext.tau_e:.4f}, z_end={r_m24_mh_ext.z_end:.2f}")
    print(f"  Late_viable C_base=1 + Chan23(0.45x,FID,G=0.15): C_tot(z=6)={1.0+float(np.interp(6.0, r_late_mh_tot.z[::-1], dC_u[::-1])):.2f}, tau={r_late_mh_tot.tau_e:.4f}")
    print(f"  Exact-expanding lower bound dC(z=6): Early={exact_exp_checks['Early_M24']['dC_mh_z6']:.2f}, Late={exact_exp_checks['Late_viable']['dC_mh_z6']:.2f}")
    return {
        "grid": rows,
        "exact_expanding_checks": exact_exp_checks,
        "t100_min_sensitivity": t100_sens,
        "late_total_from_uniform_C1": {"C_tot_z6": float(1.0 + np.interp(6.0, r_late_mh_tot.z[::-1], dC_u[::-1])), "tau_base_C1": float(r_late_u.tau_e), "tau_mh_tot": float(r_late_mh_tot.tau_e)},
        "early_M24_extreme_mh": {"tau_base": float(r_early_0.tau_e), "tau_mh": float(r_m24_mh_ext.tau_e), "z_end_base": float(r_early_0.z_end), "z_end_mh": float(r_m24_mh_ext.z_end)},
    }


# ---------------------------------------------------------------------------
# Module 3: 25-model literature matrix across all 5 likelihood suites
# ---------------------------------------------------------------------------
def run_module3_matrix() -> Dict[str, Any]:
    print("[Module 3] Literature model matrix (25 physically grounded models)...")
    specs = [
        # (label, uvlf, xi, fesc, M_lim, C, T_K, case, sigma_xi, direct_lxf, eta_M, gamma_z)
        ("01_Munoz24_crisis",        "B21_D24",       "Simmonds24a",      "Ch22_ZF24_cap",     -13.0,  3.0, 2e4, "B", 0.0, None, 0.0, 0.0),
        ("02_M24_Davies24_C12",      "B21_D24",       "Simmonds24a",      "Ch22_ZF24_cap",     -13.0, 12.0, 1e4, "B", 0.0, None, 0.0, 0.0),
        ("03_M24_Asthana24_CR4.5A",  "B21_D24",       "Simmonds24a",      "Ch22_ZF24_cap",     -13.0,  4.5, 1e4, "A", 0.0, None, 0.0, 0.0),
        ("04_M24_uncap_beta",        "B21_D24",       "Simmonds24a",      "Ch22_ZF24_uncap",   -13.0,  3.0, 2e4, "B", 0.0, None, 0.0, 0.0),
        ("05_M24_VANDELS_fesc",      "B21_D24",       "Simmonds24a",      "VANDELS_ZF24_cap",  -13.0,  3.0, 2e4, "B", 0.0, None, 0.0, 0.0),
        ("06_PreJWST_R15",           "B21_D24",       "R15",              "R15_20",            -13.0,  3.0, 2e4, "B", 0.0, None, 0.0, 0.0),
        ("07_S24b_Ch22_ZF24_C3",     "GLIMPSE_G26",   "Simmonds24b_flat", "Ch22_ZF24_cap",     -13.0,  3.0, 1e4, "B", 0.0, None, 0.0, 0.0),
        ("08_S24b_Ch22_ZF24_C12",    "GLIMPSE_G26",   "Simmonds24b_flat", "Ch22_ZF24_cap",     -13.0, 12.0, 1e4, "B", 0.0, None, 0.0, 0.0),
        ("09_S24b_Jecmen26_C3",      "GLIMPSE_G26",   "Simmonds24b_flat", "Jecmen26_SDPL",     -13.0,  3.0, 1e4, "B", 0.0, None, 0.0, 0.0),
        ("10_S24b_Jecmen26_C12",     "GLIMPSE_G26",   "Simmonds24b_flat", "Jecmen26_SDPL",     -13.0, 12.0, 1e4, "B", 0.0, None, 0.0, 0.0),
        ("11_S24bMUV_Jecmen26_C6",   "GLIMPSE_G26",   "Simmonds24b_MUV",  "Jecmen26_SDPL",     -13.0,  6.2, 1e4, "B", 0.0, None, 0.0, 0.0),
        ("12_S24b_G25f12_C12",       "GLIMPSE_G26",   "Simmonds24b_flat", "Giovinazzo25_tab3", -13.0, 12.0, 1e4, "B", 0.0, None, 0.0, 0.0),
        ("13_G26_joint_C3",          "GLIMPSE_G26",   "G26_mean",         "const_10",          -13.0,  3.0, 1e4, "B", 0.0, 24.666, 0.0, 0.0),
        ("14_G26_joint_C12",         "GLIMPSE_G26",   "G26_mean",         "const_10",          -13.0, 12.0, 1e4, "B", 0.0, 24.666, 0.0, 0.0),
        ("15_Papovich25_all_C3",     "GLIMPSE_G26",   "Papovich25",       "Papovich25_low",    -13.0,  3.0, 1e4, "B", 0.0, None, 0.0, 0.0),
        ("16_Papovich25_s03_C3",     "GLIMPSE_G26",   "Papovich25",       "Papovich25_low",    -13.0,  3.0, 1e4, "B", 0.3, None, 0.0, 0.0),
        ("17_Austin25_C6.2",         "GLIMPSE_G26",   "Austin25",         "Austin25_beta_Ch22",-13.0,  6.2, 1e4, "B", 0.0, None, 0.0, 0.0),
        ("18_Pahl26Calz_Jecmen_C12", "GLIMPSE_G26",   "Pahl26_Calzetti",  "Jecmen26_SDPL",     -13.0, 12.0, 1e4, "B", 0.0, None, 0.0, 0.0),
        ("19_Pahl26SMC_Jecmen_C12",  "GLIMPSE_G26",   "Pahl26_SMC",       "Jecmen26_SDPL",     -13.0, 12.0, 1e4, "B", 0.0, None, 0.0, 0.0),
        ("20_S24b_const10_C6.2",     "GLIMPSE_G26",   "Simmonds24b_flat", "const_10",          -13.0,  6.2, 1e4, "B", 0.0, None, 0.0, 0.0),
        ("21_GLIMPSEdir_S24b_Jec_C12","GLIMPSE_direct","Simmonds24b_flat","Jecmen26_SDPL",     -12.0, 12.0, 1e4, "B", 0.0, None, 0.0, 0.0),
        ("22_S24b_s035_Jec26_C3",    "GLIMPSE_G26",   "Simmonds24b_flat", "Jecmen26_SDPL",     -13.0,  3.0, 1e4, "B", 0.35, None, 0.0, 0.0),
        ("23_S24b_s035_Jec26_C6.2",  "GLIMPSE_G26",   "Simmonds24b_flat", "Jecmen26_SDPL",     -13.0,  6.2, 1e4, "B", 0.35, None, 0.0, 0.0),
        ("24_S24b_s035_G25f12_C6.2", "GLIMPSE_G26",   "Simmonds24b_flat", "Giovinazzo25_tab3", -13.0,  6.2, 1e4, "B", 0.35, None, 0.0, 0.0),
        ("25_Pahl26zevol_Jec_C12",   "GLIMPSE_G26",   "Pahl26_zevol",     "Jecmen26_SDPL",     -13.0, 12.0, 1e4, "B", 0.0, None, 0.0, 0.0),
    ]
    rows = []
    hist_save = {}
    for (lbl, uvlf, xi, fe, ml, C, T, case, sigxi, dlxf, em, gz) in specs:
        res, info = _eval_model(
            lbl, uvlf, xi, fe, ml, C, T, case=case, cosmo=rp.COSMO_PLANCK18,
            sigma_xi_dex=sigxi, direct_log_xifesc=dlxf, eta_M=em, gamma_z=gz,
        )
        rows.append(info)
        if lbl in {
            "01_Munoz24_crisis", "02_M24_Davies24_C12", "06_PreJWST_R15",
            "09_S24b_Jecmen26_C3", "10_S24b_Jecmen26_C12", "13_G26_joint_C3",
            "14_G26_joint_C12", "15_Papovich25_all_C3", "17_Austin25_C6.2",
            "22_S24b_s035_Jec26_C3",
        }:
            hist_save[f"{lbl}_xHI"] = res.x_HI
            hist_save[f"{lbl}_ndot"] = res.ndot_ion
            hist_save["z"] = res.z
        chi_b = info["chi2"]["Baseline_PR4_Cain25a"]
        print(f"  {lbl:28s}: tau={info['tau_e']:.4f}, z50={info['z_50']:.2f}, z_end={info['z_end']:.2f}, chi2={chi_b['total']:6.2f} (t={chi_b['tau']:.1f}, x={chi_b['xHI']:.1f}, n={chi_b['ndot']:.1f})")

    # 3b. Path A assumed lognormal xi_ion scatter sensitivity sweep (C=3, 1e4K, M_lim=-13, GLIMPSE_G26 + S24b_flat + Jecmen26_SDPL)
    print("  [Module 3b] Path A assumed sigma_xi sensitivity sweep...")
    sigma_sweep = []
    for sig in [0.00, 0.20, 0.25, 0.30, 0.35, 0.40]:
        _, sinfo = _eval_model(
            f"PathA_s{sig:.2f}", "GLIMPSE_G26", "Simmonds24b_flat", "Jecmen26_SDPL",
            -13.0, 3.0, 1e4, case="B", cosmo=rp.COSMO_PLANCK18, sigma_xi_dex=sig,
        )
        jfac = float(np.exp(0.5 * (sig * np.log(10.0)) ** 2))
        sinfo["jensen_factor"] = jfac
        sinfo["jensen_dex"] = float(np.log10(jfac))
        sigma_sweep.append(sinfo)
        cb = sinfo["chi2"]["Baseline_PR4_Cain25a"]
        print(f"    sigma_xi={sig:.2f} (x{jfac:.3f}, +{np.log10(jfac):.3f} dex): tau={sinfo['tau_e']:.4f}, z50={sinfo['z_50']:.2f}, z_end={sinfo['z_end']:.2f}, chi2={cb['total']:6.2f}")

    # Physical decomposition of Path A (1e4 K, S24b Eq. 4, Jecmen26 SDPL, M_lim=-13):
    #   (i) Simmonds+24b Sec. 6.1 xi_ion = xi_ion,0 / (1 - f_esc) conversion alone (sigma=0)
    #  (ii) Papovich+25 Table 3 measured (M_UV, z)-binned sigma_xi alone
    # (iii) Both together at C=3 and C=12
    print("  [Module 3b+] Path A physical decomposition (1/(1-f_esc) & Papovich+25 Table 3 sigma)...")
    phys_decomp = []
    for lbl, C_val, esc_corr, sfn in [
        ("PathA_xi0_escape_corr_C3",     3.0, True,  None),
        ("PathA_Pap25Tab3_sigma_C3",     3.0, False, rp.sigma_xi_papovich25_tab3),
        ("PathA_xi0corr_Pap25Tab3_C3",   3.0, True,  rp.sigma_xi_papovich25_tab3),
        ("PathA_xi0corr_Pap25Tab3_C12", 12.0, True,  rp.sigma_xi_papovich25_tab3),
    ]:
        _, pinfo = _eval_model(
            lbl, "GLIMPSE_G26", "Simmonds24b_flat", "Jecmen26_SDPL",
            -13.0, C_val, 1e4, case="B", cosmo=rp.COSMO_PLANCK18,
            sigma_xi_dex=0.0, sigma_xi_fn=sfn, xi0_escape_corr=esc_corr,
        )
        phys_decomp.append(pinfo)
        cb = pinfo["chi2"]["Baseline_PR4_Cain25a"]
        print(f"    {lbl:28s}: tau={pinfo['tau_e']:.4f}, z50={pinfo['z_50']:.2f}, z_end={pinfo['z_end']:.2f}, chi2={cb['total']:7.2f}")

    # 3c. Direct reproduction of Jecmen+26 (2601.19995 Sec. V.5) with ZERO assumed xi_ion scatter
    #     (C=3, T=2e4 K Case B from Munoz+24 code, Simmonds+24b Table 4 z~6.5 relation, M_lim=-12)
    #     plus breakdown at C=6.2 and C=12 (1e4 K Case B).
    print("  [Module 3c] Direct Jecmen+26 (2601.19995 Sec. V.5) reproduction & high-C breakdown (sigma_xi=0)...")
    jec26_specs = [
        ("Jec26_V5_G26_T2e4_M12_M24cos", "GLIMPSE_G26",    "Simmonds24b_z6.5_uncap", "Jecmen26_SDPL", -12.0,  3.0, 2e4, rp.COSMO_MUNOZ24,  "step_4.0"),
        ("Jec26_V5_G26_T2e4_M12_P18",    "GLIMPSE_G26",    "Simmonds24b_z6.5_uncap", "Jecmen26_SDPL", -12.0,  3.0, 2e4, rp.COSMO_PLANCK18, "tanh_3.5"),
        ("Jec26_V5_dir_T2e4_M12_M24cos", "GLIMPSE_direct", "Simmonds24b_z6.5_uncap", "Jecmen26_SDPL", -12.0,  3.0, 2e4, rp.COSMO_MUNOZ24,  "step_4.0"),
        ("Jec26_V5_dir_T2e4_M12_P18",    "GLIMPSE_direct", "Simmonds24b_z6.5_uncap", "Jecmen26_SDPL", -12.0,  3.0, 2e4, rp.COSMO_PLANCK18, "tanh_3.5"),
        ("Jec26_V5_dir_f14_T2e4_M12_P18","GLIMPSE_direct", "Simmonds24b_z6.5_uncap", "const_14",      -12.0,  3.0, 2e4, rp.COSMO_PLANCK18, "tanh_3.5"),
        ("Jec26_V5_G26_T1e4_M12_P18",    "GLIMPSE_G26",    "Simmonds24b_z6.5_uncap", "Jecmen26_SDPL", -12.0,  3.0, 1e4, rp.COSMO_PLANCK18, "tanh_3.5"),
        ("Jec26_V5_G26_C6.2_T1e4_M12",   "GLIMPSE_G26",    "Simmonds24b_z6.5_uncap", "Jecmen26_SDPL", -12.0,  6.2, 1e4, rp.COSMO_PLANCK18, "tanh_3.5"),
        ("Jec26_V5_G26_C12_T1e4_M12",    "GLIMPSE_G26",    "Simmonds24b_z6.5_uncap", "Jecmen26_SDPL", -12.0, 12.0, 1e4, rp.COSMO_PLANCK18, "tanh_3.5"),
    ]
    jec26_rows = []
    for lbl, uvlf, xi, fe, ml, C, T, cosmo, he2 in jec26_specs:
        res_j, jinfo = _eval_model(
            lbl, uvlf, xi, fe, ml, C, T, case="B", cosmo=cosmo, he2_mode=he2, sigma_xi_dex=0.0,
        )
        jec26_rows.append(jinfo)
        if lbl in {"Jec26_V5_G26_T2e4_M12_P18", "Jec26_V5_G26_C12_T1e4_M12"}:
            hist_save[f"{lbl}_xHI"] = res_j.x_HI
            hist_save[f"{lbl}_ndot"] = res_j.ndot_ion
        cb = jinfo["chi2"]["Baseline_PR4_Cain25a"]
        print(f"    {lbl:30s}: tau={jinfo['tau_e']:.4f}, z50={jinfo['z_50']:.2f}, z_end={jinfo['z_end']:.2f}, chi2={cb['total']:7.2f}")

    np.savez_compressed(RES_DIR / "model_histories.npz", **hist_save)
    return {
        "models": rows,
        "pathA_sigma_xi_sweep": sigma_sweep,
        "pathA_physical_decomp": phys_decomp,
        "jecmen26_secV5_reproduction": jec26_rows,
        "n_data_baseline": ol.LIK_BASELINE.n_data,
    }


# ---------------------------------------------------------------------------
# Module 4: Exact 2^5 & 2^4 Factorial + Shapley-Value Attribution
# ---------------------------------------------------------------------------
def _shapley_values(corner_vals: Dict[Tuple[int, ...], float], names: List[str]) -> Dict[str, float]:
    """Exact Shapley decomposition of f(1,...,1) - f(0,...,0) over all 2^K subsets."""
    import math
    K = len(names)
    phi = {n: 0.0 for n in names}
    fact_K = math.factorial(K)
    for i, n in enumerate(names):
        total = 0.0
        for mask in product([0, 1], repeat=K):
            if mask[i] == 1:
                continue
            s = sum(mask)
            w = math.factorial(s) * math.factorial(K - s - 1) / fact_K
            m1 = list(mask)
            m1[i] = 1
            total += w * (corner_vals[tuple(m1)] - corner_vals[mask])
        phi[n] = float(total)
    return phi


def run_module4_shapley() -> Dict[str, Any]:
    print("[Module 4] Exact 2^5 Factorial + Shapley-value attribution...")
    # Design A (2^5 = 32): Muñoz+24 crisis (all 0) -> 2025/2026 revised conservative consensus (all 1)
    #   0: xi_ion   : Simmonds24a       -> Simmonds24b_flat (mass-complete, JADES 14,652 gal)
    #   1: f_esc    : Ch22_ZF24_cap     -> Jecmen26_SDPL    (GLIMPSE beta flattening)
    #   2: UVLF     : B21_D24           -> GLIMPSE_G26      (GLIMPSE lensing-anchored DPL)
    #   3: M_lim    : -13.0             -> -15.0            (moderate cutoff sensitivity)
    #   4: Sink     : C=3, T=2e4K (B)   -> C=12, T=1e4K (B) (Davies+24 MFP-implied)
    names_A = ["xi_S24a_to_S24b", "fesc_Ch22ZF24_to_Jecmen26", "UVLF_B21D24_to_GLIMPSE", "Mlim_13_to_15", "Sink_C3T2e4_to_C12T1e4"]
    corners_A_tau, corners_A_chi, corners_A_zend, corners_A_lnd7 = {}, {}, {}, {}
    for bits in product([0, 1], repeat=5):
        xi = "Simmonds24b_flat" if bits[0] else "Simmonds24a"
        fe = "Jecmen26_SDPL" if bits[1] else "Ch22_ZF24_cap"
        uv = "GLIMPSE_G26" if bits[2] else "B21_D24"
        ml = -15.0 if bits[3] else -13.0
        C, T = (12.0, 1e4) if bits[4] else (3.0, 2e4)
        _, info = _eval_model(f"A_{bits}", uv, xi, fe, ml, C, T, case="B")
        corners_A_tau[bits] = info["tau_e"]
        corners_A_chi[bits] = info["chi2"]["Baseline_PR4_Cain25a"]["total"]
        corners_A_zend[bits] = info["z_end"] if np.isfinite(info["z_end"]) else 4.0
        corners_A_lnd7[bits] = info["log_ndot_z"]["7"]

    shap_A = {
        "names": names_A,
        "corner_00000": {"tau_e": corners_A_tau[(0,)*5], "chi2": corners_A_chi[(0,)*5], "z_end": corners_A_zend[(0,)*5], "log_ndot7": corners_A_lnd7[(0,)*5]},
        "corner_11111": {"tau_e": corners_A_tau[(1,)*5], "chi2": corners_A_chi[(1,)*5], "z_end": corners_A_zend[(1,)*5], "log_ndot7": corners_A_lnd7[(1,)*5]},
        "shapley_tau_e": _shapley_values(corners_A_tau, names_A),
        "shapley_chi2": _shapley_values(corners_A_chi, names_A),
        "shapley_z_end": _shapley_values(corners_A_zend, names_A),
        "shapley_log_ndot7": _shapley_values(corners_A_lnd7, names_A),
        "single_step_from_crisis": {
            names_A[i]: {
                "dtau": corners_A_tau[tuple(1 if j == i else 0 for j in range(5))] - corners_A_tau[(0,)*5],
                "dchi2": corners_A_chi[tuple(1 if j == i else 0 for j in range(5))] - corners_A_chi[(0,)*5],
                "dz_end": corners_A_zend[tuple(1 if j == i else 0 for j in range(5))] - corners_A_zend[(0,)*5],
                "dlog_ndot7": corners_A_lnd7[tuple(1 if j == i else 0 for j in range(5))] - corners_A_lnd7[(0,)*5],
            }
            for i in range(5)
        },
    }

    # Design B (2^4 = 16): KEEP M_lim = -13 fixed (consistent with Atek+26 GLIMPSE no-turnover!),
    # test Papovich+25 low f_esc (~3-6%) instead of Jecmen+26
    names_B = ["xi_S24a_to_S24b", "fesc_Ch22ZF24_to_Papovich25", "UVLF_B21D24_to_GLIMPSE", "Sink_C3T2e4_to_C12T1e4"]
    corners_B_tau, corners_B_chi, corners_B_zend = {}, {}, {}
    for bits in product([0, 1], repeat=4):
        xi = "Simmonds24b_flat" if bits[0] else "Simmonds24a"
        fe = "Papovich25_low" if bits[1] else "Ch22_ZF24_cap"
        uv = "GLIMPSE_G26" if bits[2] else "B21_D24"
        C, T = (12.0, 1e4) if bits[3] else (3.0, 2e4)
        _, info = _eval_model(f"B_{bits}", uv, xi, fe, -13.0, C, T, case="B")
        corners_B_tau[bits] = info["tau_e"]
        corners_B_chi[bits] = info["chi2"]["Baseline_PR4_Cain25a"]["total"]
        corners_B_zend[bits] = info["z_end"] if np.isfinite(info["z_end"]) else 4.0

    shap_B = {
        "names": names_B,
        "corner_0000": {"tau_e": corners_B_tau[(0,)*4], "chi2": corners_B_chi[(0,)*4], "z_end": corners_B_zend[(0,)*4]},
        "corner_1111": {"tau_e": corners_B_tau[(1,)*4], "chi2": corners_B_chi[(1,)*4], "z_end": corners_B_zend[(1,)*4]},
        "shapley_tau_e": _shapley_values(corners_B_tau, names_B),
        "shapley_chi2": _shapley_values(corners_B_chi, names_B),
        "shapley_z_end": _shapley_values(corners_B_zend, names_B),
    }

    # Design C (2^4 = 16): KEEP M_lim = -13 fixed, use Jecmen+26 (so pure observational no-cutoff resolution!)
    names_C = ["xi_S24a_to_S24b", "fesc_Ch22ZF24_to_Jecmen26", "UVLF_B21D24_to_GLIMPSE", "Sink_C3T2e4_to_C12T1e4"]
    corners_C_tau, corners_C_chi, corners_C_zend = {}, {}, {}
    for bits in product([0, 1], repeat=4):
        xi = "Simmonds24b_flat" if bits[0] else "Simmonds24a"
        fe = "Jecmen26_SDPL" if bits[1] else "Ch22_ZF24_cap"
        uv = "GLIMPSE_G26" if bits[2] else "B21_D24"
        C, T = (12.0, 1e4) if bits[3] else (3.0, 2e4)
        _, info = _eval_model(f"C_{bits}", uv, xi, fe, -13.0, C, T, case="B")
        corners_C_tau[bits] = info["tau_e"]
        corners_C_chi[bits] = info["chi2"]["Baseline_PR4_Cain25a"]["total"]
        corners_C_zend[bits] = info["z_end"] if np.isfinite(info["z_end"]) else 4.0

    shap_C = {
        "names": names_C,
        "corner_0000": {"tau_e": corners_C_tau[(0,)*4], "chi2": corners_C_chi[(0,)*4], "z_end": corners_C_zend[(0,)*4]},
        "corner_1111": {"tau_e": corners_C_tau[(1,)*4], "chi2": corners_C_chi[(1,)*4], "z_end": corners_C_zend[(1,)*4]},
        "shapley_tau_e": _shapley_values(corners_C_tau, names_C),
        "shapley_chi2": _shapley_values(corners_C_chi, names_C),
        "shapley_z_end": _shapley_values(corners_C_zend, names_C),
    }

    print("  Design C (no M_lim shift, M_lim=-13) Shapley d(tau_e):", {k: round(v, 4) for k, v in shap_C["shapley_tau_e"].items()})
    print("  Design C Shapley d(chi2):", {k: round(v, 2) for k, v in shap_C["shapley_chi2"].items()})
    print("  Design B (Papovich25 f_esc, M_lim=-13) Shapley d(tau_e):", {k: round(v, 4) for k, v in shap_B["shapley_tau_e"].items()})
    return {"design_A_2p5": shap_A, "design_B_2p4_Papovich": shap_B, "design_C_2p4_Jecmen_M13": shap_C}


# ---------------------------------------------------------------------------
# Fast precomputed luminosity-basis integrator for Modules 5 & 6
# ---------------------------------------------------------------------------
class FastBasis:
    """
    Precompute GLIMPSE_G26 (or B21_D24) UVLF * L_UV(M) on a fixed (z, M) grid so
    100,000+ model evaluations run in ~2 seconds on 1 CPU core.
    """
    def __init__(self, uvlf: str = "GLIMPSE_G26", dz: float = DZ_FID, dM: float = DM_FID, M_bright: float = M_BRIGHT_FID, M_faint_max: float = -10.0):
        self.uvlf = uvlf
        n_z = int(round((Z_START - Z_END_GRID) / dz))
        self.z_desc = np.linspace(Z_START, Z_END_GRID, n_z + 1)
        n_m = int(round((M_faint_max - M_bright) / dM))
        if n_m % 2 == 1:
            n_m += 1
        self.M = np.linspace(M_bright, M_faint_max, n_m + 1)
        self.dM = (M_faint_max - M_bright) / n_m
        # Trapezoidal weights (smooth, exact enough; verified against Simpson in Module 8)
        w = np.full(len(self.M), self.dM)
        w[0] *= 0.5
        w[-1] *= 0.5
        self.wM = w
        self.Luv = rp.M_UV_to_L_UV(self.M)
        self.phiL = np.zeros((len(self.z_desc), len(self.M)))
        for i, z in enumerate(self.z_desc):
            self.phiL[i] = rp.get_uvlf(uvlf, self.M, float(z)) * self.Luv
        self.phiLw = self.phiL * self.wM[None, :]  # (nz, nM)
        self.log10_zp1_7 = np.log10((1.0 + self.z_desc) / 7.0)  # (nz,)
        self.Mp17 = self.M + 17.0  # (nM,)

    def ndot_batch(
        self,
        log_xf: np.ndarray,
        eta_M: np.ndarray,
        gamma_z: np.ndarray,
        M_lim: np.ndarray,
        dlog_phi: np.ndarray | None = None,
        dalpha: np.ndarray | None = None,
        max_log_xf: float | None = 26.5,
    ) -> np.ndarray:
        """
        Evaluate ndot_ion(z) [N, nz] for vectorized parameters.
        log10 <xi*f>(M, z) = log_xf + eta_M*(M+17) + gamma_z*log10((1+z)/7),
        optionally capped at max_log_xf (default 26.5, matching compute_ndot_ion).
        Sharp cutoff at M <= M_lim (smooth linear partial-bin fraction for precision!).
        """
        N = len(log_xf)
        nz = len(self.z_desc)
        out = np.zeros((N, nz), dtype=float)
        # Process in chunks to keep RAM < 200 MB
        chunk = 1024
        for s in range(0, N, chunk):
            e = min(s + chunk, N)
            lxf = log_xf[s:e, None]      # (B, 1)
            em = eta_M[s:e, None]        # (B, 1)
            gz = gamma_z[s:e, None]      # (B, 1)
            ml = M_lim[s:e, None]        # (B, 1)
            # Soft partial-bin mask at faint edge: 1 if M+dM/2 <= M_lim, 0 if M-dM/2 >= M_lim
            mask = np.clip((ml - (self.M[None, :] - 0.5 * self.dM)) / self.dM, 0.0, 1.0)  # (B, nM)
            m_fac = np.minimum(10.0 ** (em * self.Mp17[None, :]), 1e10) * mask  # (B, nM)
            if dalpha is not None:
                m_fac = m_fac * 10.0 ** (0.4 * (-dalpha[s:e, None]) * self.Mp17[None, :])
            # Base integral over M: (B, nM) @ (nM, nz) -> (B, nz)
            integ = m_fac @ self.phiLw.T
            log_z_fac = lxf + gz * self.log10_zp1_7[None, :]
            if max_log_xf is not None:
                if np.all(em == 0.0):
                    # Exact fast path when log_xf is independent of M
                    z_mult = 10.0 ** np.minimum(log_z_fac, max_log_xf)
                else:
                    # Only check M range actually inside M_lim (incl. partial edge bin +0.5*dM)
                    em_max = np.maximum(em * self.Mp17[0], em * (ml + 0.5 * self.dM + 17.0))  # (B, 1)
                    could_cap = (log_z_fac + em_max) > max_log_xf
                    z_mult = 10.0 ** log_z_fac
                    if np.any(could_cap):
                        bi, zi = np.nonzero(could_cap)
                        cap_val = 10.0 ** max_log_xf
                        if dalpha is not None:
                            m_cap_base = cap_val * mask * (10.0 ** (0.4 * (-dalpha[s:e, None]) * self.Mp17[None, :]))
                        else:
                            m_cap_base = cap_val * mask
                        # Vectorized mini-batches over flat (row, iz) pairs with zero pow calls (keeps RAM < 50 MB)
                        pchunk = 2048
                        for ps in range(0, len(bi), pchunk):
                            pe = min(ps + pchunk, len(bi))
                            rb = bi[ps:pe]
                            rz = zi[ps:pe]
                            w_rm = np.minimum(m_fac[rb] * z_mult[rb, rz][:, None], m_cap_base[rb])
                            integ[rb, rz] = np.einsum("ij,ij->i", w_rm, self.phiLw[rz])
                        z_mult[could_cap] = 1.0
            else:
                z_mult = 10.0 ** log_z_fac
            if dlog_phi is not None:
                z_mult = z_mult * (10.0 ** dlog_phi[s:e, None])
            out[s:e] = integ * z_mult
        return out


# ---------------------------------------------------------------------------
# Module 5: Sobol' global variance decomposition (Saltelli estimator)
# ---------------------------------------------------------------------------
def _sobol_indices(fA: np.ndarray, fB: np.ndarray, fAB: List[np.ndarray], names: List[str]) -> Dict[str, Any]:
    """Jansen (1999) / Saltelli et al. (2010) estimators for S_i and S_Ti."""
    y_all = np.concatenate([fA, fB])
    var_y = float(np.var(y_all, ddof=1))
    if var_y <= 0.0:
        return {"var": 0.0, "S1": {n: 0.0 for n in names}, "ST": {n: 0.0 for n in names}}
    S1, ST = {}, {}
    for i, n in enumerate(names):
        s1 = float(np.mean(fB * (fAB[i] - fA)) / var_y)
        st = float(0.5 * np.mean((fA - fAB[i]) ** 2) / var_y)
        S1[n] = s1
        ST[n] = st
    return {"var": var_y, "mean": float(np.mean(y_all)), "std": float(np.sqrt(var_y)), "S1": S1, "ST": ST}


def run_module5_sobol() -> Dict[str, Any]:
    print("[Module 5] Sobol' global variance decomposition (Saltelli QMC)...")
    # 7-parameter empirical 2024-2026 systematic uncertainty box:
    #  0: log10 xi_ion(-17, z=7) in [25.20, 25.80]  (R15/S24b -> S24a/Pahl26-SMC)
    #  1: log10 f_esc(-17, z=7)  in [-1.60, -0.70]  (0.025 Papovich25 -> 0.20 R15/LzLCS)
    #  2: eta_M (slope of log10(xi*f) vs M_UV) in [-0.08, +0.12] (bright-driven -> faint-rising Ch22+S24a)
    #  3: gamma_z (d log10(xi*f) / d log10((1+z)/7)) in [-0.5, +1.5] (flat S24b/G26 -> Cain25a z=4-6 rise)
    #  4: M_lim in [-17.0, -11.0] (bright cutoff -> Kuhlen+FG12 -11)
    #  5: log10(C_eff) at T=1e4K Case B in [np.log10(2.0), np.log10(15.0)] (uniform-ish -> Davies+24 high C)
    #  6: dlog_phi (UVLF normalization/cosmic variance) in [-0.25, +0.25] (G26 Table 1 +/-0.25 dex)
    #  7: dalpha (UVLF faint-end slope tilt at -17) in [-0.15, +0.15] (G26 Table 1 +/-0.08..0.21)
    names = ["log_xi", "log_fesc", "eta_M", "gamma_z", "M_lim", "log_C", "dlog_phi", "dalpha"]
    bounds = np.array([
        [25.20, 25.80],
        [-1.60, -0.70],
        [-0.08,  0.12],
        [-0.50,  1.50],
        [-17.0, -11.0],
        [np.log10(2.0), np.log10(15.0)],
        [-0.25,  0.25],
        [-0.15,  0.15],
    ])
    d = len(names)
    basis = FastBasis("GLIMPSE_G26", dz=DZ_FID, dM=DM_FID)
    idx7 = int(np.argmin(np.abs(basis.z_desc - 7.0)))
    idx6 = int(np.argmin(np.abs(basis.z_desc - 6.0)))
    idx10 = int(np.argmin(np.abs(basis.z_desc - 10.0)))

    def eval_mat(U: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        X = bounds[:, 0] + U * (bounds[:, 1] - bounds[:, 0])
        n_tot = len(U)
        tau_out = np.zeros(n_tot)
        z50_out = np.full(n_tot, 4.0)
        lnd7_out = np.zeros(n_tot)
        fb7_out = np.zeros(n_tot)
        mask_b = (basis.M < -18.0).astype(float)
        phi_b = basis.phiLw[idx7] * mask_b
        phi_all = basis.phiLw[idx7]
        chunk = 4096
        for s in range(0, n_tot, chunk):
            e = min(s + chunk, n_tot)
            Xc = X[s:e]
            lxf = Xc[:, 0] + Xc[:, 1]
            em, gz, ml = Xc[:, 2], Xc[:, 3], Xc[:, 4]
            C_arr = 10.0 ** Xc[:, 5]
            dlp, da = Xc[:, 6], Xc[:, 7]
            nd = basis.ndot_batch(lxf, em, gz, ml, dlog_phi=dlp, dalpha=da, max_log_xf=26.5)
            Q, tau = rp.solve_reionization_fast_vec(nd, basis.z_desc, C_arr[:, None], rp.COSMO_PLANCK18, T_K=1e4, case="B")
            tau_out[s:e] = tau
            # Vectorized crossing redshift for Q >= 0.50
            hit = Q >= 0.50
            any_hit = np.any(hit, axis=1)
            idx_c = np.argmax(hit, axis=1)
            z50_c = np.full(e - s, 4.0)
            for k in np.where(any_hit)[0]:
                i0 = int(idx_c[k])
                if i0 == 0:
                    z50_c[k] = float(basis.z_desc[0])
                else:
                    q0, q1 = Q[k, i0 - 1], Q[k, i0]
                    z0, z1 = basis.z_desc[i0 - 1], basis.z_desc[i0]
                    z50_c[k] = float(z0 + (0.50 - q0) * (z1 - z0) / (q1 - q0)) if q1 != q0 else float(z1)
            z50_out[s:e] = z50_c
            lnd7_out[s:e] = np.log10(np.maximum(nd[:, idx7], 1e-100))
            mask_lim = np.clip((ml[:, None] - (basis.M[None, :] - 0.5 * basis.dM)) / basis.dM, 0.0, 1.0)
            mf = np.minimum(10.0 ** (em[:, None] * basis.Mp17[None, :]), 1e10) * mask_lim * 10.0 ** (0.4 * (-da[:, None]) * basis.Mp17[None, :])
            num = mf @ phi_b
            den = mf @ phi_all
            fb7_out[s:e] = np.where(den > 0, num / den, 0.0)
        return tau_out, z50_out, lnd7_out, fb7_out

    conv = []
    final_res = {}
    for N_base in [1024, 4096, 16384]:
        sampler = qmc.Sobol(d=2 * d, scramble=True, seed=12345)
        AB = sampler.random(N_base)
        A, B = AB[:, :d], AB[:, d:]
        tA, zA, nA, fA = eval_mat(A)
        tB, zB, nB, fB = eval_mat(B)
        tAB, zAB, nAB, fAB = [], [], [], []
        for i in range(d):
            Cmat = A.copy()
            Cmat[:, i] = B[:, i]
            ti, zi, ni, fi = eval_mat(Cmat)
            tAB.append(ti); zAB.append(zi); nAB.append(ni); fAB.append(fi)
        st_tau = _sobol_indices(tA, tB, tAB, names)
        st_z50 = _sobol_indices(zA, zB, zAB, names)
        st_nd7 = _sobol_indices(nA, nB, nAB, names)
        st_fb7 = _sobol_indices(fA, fB, fAB, names)
        conv.append({"N_base": N_base, "ST_tau": st_tau["ST"], "S1_tau": st_tau["S1"]})
        if N_base == 16384:
            final_res = {"tau_e": st_tau, "z_50": st_z50, "log_ndot_z7": st_nd7, "f_bright_z7": st_fb7}
        print(f"  N_base={N_base:5d}: ST(tau_e)={{fesc:{st_tau['ST']['log_fesc']:.3f}, xi:{st_tau['ST']['log_xi']:.3f}, C:{st_tau['ST']['log_C']:.3f}, Mlim:{st_tau['ST']['M_lim']:.3f}, gz:{st_tau['ST']['gamma_z']:.3f}, em:{st_tau['ST']['eta_M']:.3f}, phi:{st_tau['ST']['dlog_phi']:.3f}, a:{st_tau['ST']['dalpha']:.3f}}}")
    return {"names": names, "bounds": bounds.tolist(), "sobol_N16384": final_res, "convergence": conv}


# ---------------------------------------------------------------------------
# Module 6: Joint Bayesian Inference & Evidence-Based Model Comparison
# ---------------------------------------------------------------------------
def _run_qmc_bayesian_multi(
    name: str,
    basis: FastBasis,
    liks: List[ol.LikelihoodConfig],
    param_names: List[str],
    lo: np.ndarray,
    hi: np.ndarray,
    builder: Callable[[np.ndarray], Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray | None, np.ndarray | None]],
    n_samp: int = 65536,
    seed: int = 77,
    save_samples_for: str | None = None,
    max_log_xf: float | None = 26.5,
    return_full_weights: bool = False,
) -> Dict[str, Dict[str, Any]]:
    """
    Chunked exact QMC integration over uniform box prior [lo, hi]^d,
    evaluating ALL likelihoods in `liks` on the exact same ODE trajectories!
    Keeps RAM < 100 MB even for n_samp = 262,144+.
    """
    d = len(param_names)
    if d == 0:
        X = np.zeros((1, 0))
    else:
        sampler = qmc.Sobol(d=d, scramble=True, seed=seed)
        U = sampler.random(n_samp)
        X = lo + U * (hi - lo)
    n_tot = len(X)
    tau_all = np.zeros(n_tot)
    z50_all = np.full(n_tot, 4.0)
    zend_all = np.full(n_tot, 4.0)
    C_all = np.zeros(n_tot)
    z_evals_nd = [5, 6, 7, 8, 9, 10, 12]
    nd_evals = np.zeros((n_tot, len(z_evals_nd)))
    idx_nd = [int(np.argmin(np.abs(basis.z_desc - zv))) for zv in z_evals_nd]
    chi_store = {lik.name: {k: np.zeros(n_tot) for k in (["tau", "xHI", "ndot", "total"] + (["C_obs"] if lik.include_c_obs else []))} for lik in liks}

    # Optional thin buffer for posterior curves (only Baseline)
    keep_curves = save_samples_for is not None
    xhi_keep = []
    nd_keep = []
    tau_keep = []
    idx_keep = []
    rng_sub = np.random.default_rng(seed + 1)

    chunk = 4096
    for s in range(0, n_tot, chunk):
        e = min(s + chunk, n_tot)
        Xc = X[s:e]
        lxf, em, gz, ml, C_arr, dlp, da = builder(Xc)
        C_all[s:e] = C_arr
        nd = basis.ndot_batch(lxf, em, gz, ml, dlog_phi=dlp, dalpha=da, max_log_xf=max_log_xf)
        Q, tau = rp.solve_reionization_fast_vec(nd, basis.z_desc, C_arr[:, None], rp.COSMO_PLANCK18, T_K=1e4, case="B")
        xHI = 1.0 - Q
        tau_all[s:e] = tau
        nd_evals[s:e] = nd[:, idx_nd]
        # Vectorized crossings
        for lvl, arr_out in [(0.50, z50_all), (0.99, zend_all)]:
            hit = Q >= lvl
            any_hit = np.any(hit, axis=1)
            ic = np.argmax(hit, axis=1)
            zc = np.full(e - s, 4.0)
            for k in np.where(any_hit)[0]:
                i0 = int(ic[k])
                if i0 == 0:
                    zc[k] = float(basis.z_desc[0])
                else:
                    q0, q1 = Q[k, i0 - 1], Q[k, i0]
                    z0, z1 = basis.z_desc[i0 - 1], basis.z_desc[i0]
                    zc[k] = float(z0 + (lvl - q0) * (z1 - z0) / (q1 - q0)) if q1 != q0 else float(z1)
            arr_out[s:e] = zc

        for lik in liks:
            cb = lik.chi2_breakdown(tau, basis.z_desc, xHI, nd, C_z6_pred=C_arr)
            for k, v in cb.items():
                chi_store[lik.name][k][s:e] = v

        if keep_curves:
            # Keep only models with chi2 <= chi2_min_so_far + 25 for drawing curves later!
            c_b = chi_store[save_samples_for]["total"][s:e]
            loc = np.where(c_b < 45.0)[0]
            if len(loc) > 0:
                if len(loc) > 250:
                    loc = rng_sub.choice(loc, size=250, replace=False)
                idx_keep.append(s + loc)
                tau_keep.append(tau[loc])
                xhi_keep.append(xHI[loc])
                nd_keep.append(nd[loc])

    out_per_lik: Dict[str, Dict[str, Any]] = {}
    for lik in liks:
        cs = chi_store[lik.name]
        chi2 = cs["total"]
        ln_norm = (
            ol.datum_lognorm_const(lik.tau)
            + sum(ol.datum_lognorm_const(dd) for dd in lik.xhi_data)
            + sum(ol.datum_lognorm_const(dd) for dd in lik.ndot_data)
        )
        if lik.include_c_obs:
            ln_norm += -np.log(np.sqrt(2.0 * np.pi) * lik.c_obs_log_sig)
        logL = ln_norm - 0.5 * chi2
        m_max = float(np.max(logL))
        w_raw = np.exp(logL - m_max)
        w_mean = float(np.mean(w_raw))
        lnZ = float(m_max + np.log(w_mean))
        rel_se = float(np.std(w_raw, ddof=1) / (np.sqrt(len(w_raw)) * w_mean)) if len(w_raw) > 1 else 0.0
        ess = _ess(w_raw)
        wn = w_raw / np.sum(w_raw)
        best = int(np.argmax(logL))
        chi2_min = float(chi2[best])
        post = {}
        for j, pn in enumerate(param_names):
            q16, q50, q84 = _weighted_quantiles(X[:, j], wn)
            mu = float(np.sum(wn * X[:, j]))
            sd = float(np.sqrt(np.sum(wn * (X[:, j] - mu) ** 2)))
            post[pn] = {"q16": q16, "q50": q50, "q84": q84, "mean": mu, "std": sd, "map": float(X[best, j])}
        lnd_post = {
            str(zv): _weighted_quantiles(np.log10(np.maximum(nd_evals[:, jj], 1e-100)), wn)
            for jj, zv in enumerate(z_evals_nd)
        }
        rec = {
            "model": name, "n_params": d, "n_data": lik.n_data, "n_samp": n_tot,
            "lnZ": lnZ, "mcse_lnZ": rel_se, "ESS": ess,
            "chi2_min": chi2_min,
            "chi2_min_breakdown": {kk: float(vv[best]) for kk, vv in cs.items()},
            "AIC": float(chi2_min + 2 * d),
            "BIC": float(chi2_min + d * np.log(lik.n_data)),
            "posteriors": post,
            "derived": {
                "tau_e_q": _weighted_quantiles(tau_all, wn),
                "z_50_q": _weighted_quantiles(z50_all, wn),
                "z_end_q": _weighted_quantiles(zend_all, wn),
                "log_ndot_q": lnd_post,
            },
        }
        if keep_curves and lik.name == save_samples_for and len(idx_keep) > 0:
            ik = np.concatenate(idx_keep)
            wk = wn[ik]
            wk = wk / np.sum(wk)
            draw = rng_sub.choice(len(ik), size=min(1000, len(ik)), replace=True, p=wk)
            rec["_samples_X"] = (X[ik[draw]] if d > 0 else np.zeros((len(draw), 0))).astype(np.float32)
            rec["_samples_tau"] = np.concatenate(tau_keep)[draw].astype(np.float32)
            rec["_samples_xHI"] = np.concatenate(xhi_keep)[draw][:, ::4].astype(np.float32)
            rec["_samples_log_ndot"] = np.log10(np.maximum(np.concatenate(nd_keep)[draw][:, ::4], 1e40)).astype(np.float32)
        if return_full_weights:
            rec["_qmc_X"] = X
            rec["_qmc_wn"] = wn
        out_per_lik[lik.name] = rec
    return out_per_lik


def _run_qmc_bayesian(
    name: str,
    basis: FastBasis,
    lik: ol.LikelihoodConfig,
    param_names: List[str],
    lo: np.ndarray,
    hi: np.ndarray,
    builder: Callable[[np.ndarray], Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray | None, np.ndarray | None]],
    n_samp: int = 65536,
    seed: int = 77,
    max_log_xf: float | None = 26.5,
) -> Dict[str, Any]:
    return _run_qmc_bayesian_multi(name, basis, [lik], param_names, lo, hi, builder, n_samp=n_samp, seed=seed, max_log_xf=max_log_xf)[lik.name]


def run_module6_bayesian() -> Dict[str, Any]:
    print("[Module 6] Joint Bayesian inference & evidence-based model comparison...")
    basis_g26 = FastBasis("GLIMPSE_G26", dz=DZ_FID, dM=DM_FID)
    basis_b21 = FastBasis("B21_D24", dz=DZ_FID, dM=DM_FID)
    N_QMC = 65536  # power of 2 for Sobol balance; convergence tested up to 262,144 in Module 8

    # Model family (all with GLIMPSE_G26 UVLF, T=1e4K Case B, M_lim=-13 unless freed):
    #   H0: flat log10(xi*f) free, C=3 fixed
    #   H0_C12: flat log10(xi*f) free, C=12 fixed (Davies+24)
    #   H1: log10(xi*f) + eta_M (luminosity tilt) free, C=3 fixed
    #   H1_C12: log10(xi*f) + eta_M free, C=12 fixed
    #   H2: log10(xi*f) + gamma_z (redshift evolution) free, C=3 fixed
    #   H2_C12: log10(xi*f) + gamma_z free, C=12 fixed
    #   H3: log10(xi*f) + eta_M + gamma_z free, C=6.2 (Austin+25) fixed
    #   H4: log10(xi*f) + M_lim free (cutoff in [-19, -11]), C=3 fixed
    #   H5: log10(xi*f) + log10(C_eff) free (C in [1, 30])
    #   H6: FULL 5D: log10(xi*f), eta_M, gamma_z, M_lim, log10(C_eff)
    #   H_G26_fixed: fixed Giovinazzo+26 (log_xf=24.666, C=3)
    #   H_M24_fixed: fixed Muñoz+24 crisis on B21_D24 (evaluated separately)
    def mk_models():
        return [
            ("H0_flat_C3", ["log_xf"], np.array([23.5]), np.array([25.5]),
             lambda X: (X[:, 0], np.zeros(len(X)), np.zeros(len(X)), np.full(len(X), -13.0), np.full(len(X), 3.0), None, None), basis_g26),
            ("H0_flat_C6.2", ["log_xf"], np.array([23.5]), np.array([25.5]),
             lambda X: (X[:, 0], np.zeros(len(X)), np.zeros(len(X)), np.full(len(X), -13.0), np.full(len(X), 6.2), None, None), basis_g26),
            ("H0_flat_C12", ["log_xf"], np.array([23.5]), np.array([25.5]),
             lambda X: (X[:, 0], np.zeros(len(X)), np.zeros(len(X)), np.full(len(X), -13.0), np.full(len(X), 12.0), None, None), basis_g26),
            ("H1_Mslope_C3", ["log_xf", "eta_M"], np.array([23.5, -0.25]), np.array([25.5, 0.25]),
             lambda X: (X[:, 0], X[:, 1], np.zeros(len(X)), np.full(len(X), -13.0), np.full(len(X), 3.0), None, None), basis_g26),
            ("H1_Mslope_C12", ["log_xf", "eta_M"], np.array([23.5, -0.25]), np.array([25.5, 0.25]),
             lambda X: (X[:, 0], X[:, 1], np.zeros(len(X)), np.full(len(X), -13.0), np.full(len(X), 12.0), None, None), basis_g26),
            ("H2_zevol_C3", ["log_xf", "gamma_z"], np.array([23.5, -2.0]), np.array([25.5, 4.0]),
             lambda X: (X[:, 0], np.zeros(len(X)), X[:, 1], np.full(len(X), -13.0), np.full(len(X), 3.0), None, None), basis_g26),
            ("H2_zevol_C12", ["log_xf", "gamma_z"], np.array([23.5, -2.0]), np.array([25.5, 4.0]),
             lambda X: (X[:, 0], np.zeros(len(X)), X[:, 1], np.full(len(X), -13.0), np.full(len(X), 12.0), None, None), basis_g26),
            ("H3_Mz_C6.2", ["log_xf", "eta_M", "gamma_z"], np.array([23.5, -0.25, -2.0]), np.array([25.5, 0.25, 4.0]),
             lambda X: (X[:, 0], X[:, 1], X[:, 2], np.full(len(X), -13.0), np.full(len(X), 6.2), None, None), basis_g26),
            ("H4_Mlim_C3", ["log_xf", "M_lim"], np.array([23.5, -19.0]), np.array([25.5, -11.0]),
             lambda X: (X[:, 0], np.zeros(len(X)), np.zeros(len(X)), X[:, 1], np.full(len(X), 3.0), None, None), basis_g26),
            ("H5_freeC", ["log_xf", "log_C"], np.array([23.5, 0.0]), np.array([25.5, np.log10(30.0)]),
             lambda X: (X[:, 0], np.zeros(len(X)), np.zeros(len(X)), np.full(len(X), -13.0), 10.0 ** X[:, 1], None, None), basis_g26),
            ("H6_full5D", ["log_xf", "eta_M", "gamma_z", "M_lim", "log_C"],
             np.array([23.5, -0.25, -2.0, -18.0, 0.0]), np.array([25.5, 0.25, 4.0, -11.0, np.log10(30.0)]),
             lambda X: (X[:, 0], X[:, 1], X[:, 2], X[:, 3], 10.0 ** X[:, 4], None, None), basis_g26),
            ("H_G26_fixed_C3", [], np.array([]), np.array([]),
             lambda X: (np.array([24.666]), np.array([0.0]), np.array([0.0]), np.array([-13.0]), np.array([3.0]), None, None), basis_g26),
            ("H_G26_fixed_C12", [], np.array([]), np.array([]),
             lambda X: (np.array([24.666]), np.array([0.0]), np.array([0.0]), np.array([-13.0]), np.array([12.0]), None, None), basis_g26),
        ]

    # Run Baseline + Robustness likelihoods
    lik_sets = ol.ALL_LIKELIHOODS + [
        ol.LikelihoodConfig("AltE_Baseline_plus_D24_Cobs", ol.TAU_PLANCK_PR4, ol.LIK_BASELINE.xhi_data, ol.NDOT_CAIN25A, include_c_obs=True, c_obs_mean=12.4, c_obs_log_sig=0.22),
        ol.LikelihoodConfig("AltF_no_G23_z5.4", ol.TAU_PLANCK_PR4, [d for d in ol.LIK_BASELINE.xhi_data if d.name != "Gaikwad23_z5.4"], ol.NDOT_CAIN25A),
    ]
    all_out: Dict[str, List[Dict[str, Any]]] = {lik.name: [] for lik in lik_sets}
    post_npz = {}
    pop_cache: Dict[str, Any] = {}
    keep_alt = {"H0_flat_C3", "H0_flat_C12", "H2_zevol_C3", "H2_zevol_C12", "H5_freeC", "H6_full5D", "H_G26_fixed_C3"}
    save_set = {"H0_flat_C3", "H0_flat_C12", "H2_zevol_C3", "H2_zevol_C12", "H5_freeC", "H6_full5D"}
    cache_pop_models = {"H1_Mslope_C3", "H3_Mz_C6.2", "H4_Mlim_C3", "H6_full5D"}
    for mname, pnames, lo, hi, bldr, bas in mk_models():
        ns = 131072 if mname == "H6_full5D" else N_QMC
        target_liks = lik_sets if mname in keep_alt else [ol.LIK_BASELINE]
        res_map = _run_qmc_bayesian_multi(
            mname, bas, target_liks, pnames, lo, hi, bldr,
            n_samp=ns, seed=77,
            save_samples_for="Baseline_PR4_Cain25a" if mname in save_set else None,
            return_full_weights=(mname in cache_pop_models),
        )
        if mname in cache_pop_models:
            first_r = res_map[target_liks[0].name]
            pop_cache[mname] = {
                "X": first_r["_qmc_X"],
                "param_names": pnames,
                "weights": {lk.name: res_map[lk.name]["_qmc_wn"] for lk in target_liks},
            }
        for lik in target_liks:
            r = res_map[lik.name]
            if lik.name == "Baseline_PR4_Cain25a" and mname in save_set and "_samples_X" in r:
                post_npz[f"{mname}_X"] = r["_samples_X"]
                post_npz[f"{mname}_tau"] = r["_samples_tau"]
                post_npz[f"{mname}_xHI"] = r["_samples_xHI"]
                post_npz[f"{mname}_log_ndot"] = r["_samples_log_ndot"]
            r_clean = {k: v for k, v in r.items() if not k.startswith("_")}
            all_out[lik.name].append(r_clean)
    for lik in lik_sets:
        res_list = all_out[lik.name]
        lnZ_ref = next(x["lnZ"] for x in res_list if x["model"] == "H0_flat_C3")
        for r_clean in res_list:
            r_clean["lnB_vs_H0_C3"] = float(r_clean["lnZ"] - lnZ_ref)
        if lik.name in ("Baseline_PR4_Cain25a", "AltE_Baseline_plus_D24_Cobs"):
            print(f"  [{lik.name}]")
            for r_clean in res_list:
                print(f"    {r_clean['model']:16s}: lnZ={r_clean['lnZ']:6.2f} (lnB={r_clean['lnB_vs_H0_C3']:+5.2f}), chi2={r_clean['chi2_min']:5.2f}, ESS={r_clean['ESS']:7.0f}, tau={r_clean['derived']['tau_e_q'][1]:.4f}, z_end={r_clean['derived']['z_end_q'][1]:.2f}")

    # Also evaluate exact Muñoz+24 crisis model logL / lnZ on Baseline for direct Bayes factor!
    _, m24_info = _eval_model("M24_crisis", "B21_D24", "Simmonds24a", "Ch22_ZF24_cap", -13.0, 3.0, 2e4, case="B")
    ln_norm_b = ol.datum_lognorm_const(ol.LIK_BASELINE.tau) + sum(ol.datum_lognorm_const(dd) for dd in ol.LIK_BASELINE.xhi_data) + sum(ol.datum_lognorm_const(dd) for dd in ol.LIK_BASELINE.ndot_data)
    m24_lnZ = ln_norm_b - 0.5 * m24_info["chi2"]["Baseline_PR4_Cain25a"]["total"]
    h0_c3_lnZ = next(x["lnZ"] for x in all_out["Baseline_PR4_Cain25a"] if x["model"] == "H0_flat_C3")
    all_out["munoz24_crisis_baseline"] = {
        "chi2": m24_info["chi2"]["Baseline_PR4_Cain25a"],
        "lnZ": float(m24_lnZ),
        "lnB_H0C3_vs_M24": float(h0_c3_lnZ - m24_lnZ),
        "tau_e": m24_info["tau_e"],
    }
    print(f"  Muñoz+24 crisis vs H0_flat_C3: Delta chi2 = {m24_info['chi2']['Baseline_PR4_Cain25a']['total'] - next(x['chi2_min'] for x in all_out['Baseline_PR4_Cain25a'] if x['model']=='H0_flat_C3'):.2f}, ln B = {h0_c3_lnZ - m24_lnZ:+.2f}")

    post_npz["z"] = basis_g26.z_desc[::4].astype(np.float32)
    np.savez_compressed(RES_DIR / "bayesian_posteriors.npz", **post_npz)

    # 6b. Explicit (log_xf, log_C) and (log_xf, M_lim) 2D degeneracy slices (saved for Fig. 4)
    lxf_g = np.linspace(23.8, 25.0, 61)
    logC_g = np.linspace(0.0, np.log10(30.0), 61)
    LL_C = np.zeros((len(logC_g), len(lxf_g)))
    tau_C = np.zeros_like(LL_C)
    for i, lc in enumerate(logC_g):
        nd = basis_g26.ndot_batch(lxf_g, np.zeros_like(lxf_g), np.zeros_like(lxf_g), np.full_like(lxf_g, -13.0))
        Q, tau = rp.solve_reionization_fast_vec(nd, basis_g26.z_desc, np.full((len(lxf_g), 1), 10.0**lc), rp.COSMO_PLANCK18, 1e4, "B")
        cb = ol.LIK_BASELINE.chi2_breakdown(tau, basis_g26.z_desc, 1.0 - Q, nd)
        LL_C[i] = cb["total"]
        tau_C[i] = tau
    ml_g = np.linspace(-18.5, -11.0, 61)
    LL_M = np.zeros((len(ml_g), len(lxf_g)))
    for i, mlv in enumerate(ml_g):
        nd = basis_g26.ndot_batch(lxf_g, np.zeros_like(lxf_g), np.zeros_like(lxf_g), np.full_like(lxf_g, mlv))
        Q, tau = rp.solve_reionization_fast_vec(nd, basis_g26.z_desc, np.full((len(lxf_g), 1), 6.2), rp.COSMO_PLANCK18, 1e4, "B")
        cb = ol.LIK_BASELINE.chi2_breakdown(tau, basis_g26.z_desc, 1.0 - Q, nd)
        LL_M[i] = cb["total"]
    np.savez_compressed(RES_DIR / "degeneracy_grids.npz", lxf=lxf_g, logC=logC_g, chi2_lxf_C=LL_C, tau_lxf_C=tau_C, Mlim=ml_g, chi2_lxf_M=LL_M)
    # Also save exact chi2 correlation for fixed C=3, 6.2, 12 -> best log_xf (tight relation!)
    # Plus check Bayesian run with GLIMPSE_direct UVLF & with log-xi scatter=0.35 dex
    r_dir = _run_qmc_bayesian(
        "H0_GLIMPSE_direct_C12", FastBasis("GLIMPSE_direct", dz=DZ_FID, dM=DM_FID), ol.LIK_BASELINE,
        ["log_xf"], np.array([23.5]), np.array([25.5]),
        lambda X: (X[:, 0], np.zeros(len(X)), np.zeros(len(X)), np.full(len(X), -12.0), np.full(len(X), 12.0), None, None),
        n_samp=32768, seed=99,
    )
    all_out["sensitivity_GLIMPSE_direct_M12_C12"] = {k: v for k, v in r_dir.items() if not k.startswith("_")}

    # 6c. High-z physical cap sensitivity (log10(xi*f) <= cap) for H2_zevol_C12 & H6_full5D on AltE & Baseline
    lik_altE = next(lk for lk in lik_sets if lk.name == "AltE_Baseline_plus_D24_Cobs")
    cap_sens = {"H2_zevol_C12_AltE": [], "H2_zevol_C12_Baseline": [], "H6_full5D_AltE": []}
    for cap_val in [None, 26.5, 26.0, 25.8]:
        r_h2 = _run_qmc_bayesian_multi(
            "H2_zevol_C12", basis_g26, [ol.LIK_BASELINE, lik_altE],
            ["log_xf", "gamma_z"], np.array([23.5, -2.0]), np.array([25.5, 4.0]),
            lambda X: (X[:, 0], np.zeros(len(X)), X[:, 1], np.full(len(X), -13.0), np.full(len(X), 12.0), None, None),
            n_samp=65536, seed=77, max_log_xf=cap_val,
        )
        for lk_key, out_key in [("AltE_Baseline_plus_D24_Cobs", "H2_zevol_C12_AltE"), ("Baseline_PR4_Cain25a", "H2_zevol_C12_Baseline")]:
            rr = r_h2[lk_key]
            cap_sens[out_key].append({
                "max_log_xf": cap_val, "lnZ": rr["lnZ"], "chi2_min": rr["chi2_min"],
                "gamma_z_q": [rr["posteriors"]["gamma_z"][q] for q in ("q16", "q50", "q84")],
                "gamma_z_mean": rr["posteriors"]["gamma_z"]["mean"],
                "log_xf_q": [rr["posteriors"]["log_xf"][q] for q in ("q16", "q50", "q84")],
                "tau_e_q": rr["derived"]["tau_e_q"],
            })
        r_h6 = _run_qmc_bayesian(
            "H6_full5D", basis_g26, lik_altE,
            ["log_xf", "eta_M", "gamma_z", "M_lim", "log_C"],
            np.array([23.5, -0.25, -2.0, -18.0, 0.0]), np.array([25.5, 0.25, 4.0, -11.0, np.log10(30.0)]),
            lambda X: (X[:, 0], X[:, 1], X[:, 2], X[:, 3], 10.0 ** X[:, 4], None, None),
            n_samp=65536, seed=77, max_log_xf=cap_val,
        )
        cap_sens["H6_full5D_AltE"].append({
            "max_log_xf": cap_val, "lnZ": r_h6["lnZ"], "chi2_min": r_h6["chi2_min"],
            "gamma_z_q": [r_h6["posteriors"]["gamma_z"][q] for q in ("q16", "q50", "q84")],
            "log_C_q": [r_h6["posteriors"]["log_C"][q] for q in ("q16", "q50", "q84")],
            "tau_e_q": r_h6["derived"]["tau_e_q"],
        })
        print(f"    [6c] cap={cap_val}: H2_AltE lnZ={r_h2['AltE_Baseline_plus_D24_Cobs']['lnZ']:.4f}, H6_AltE lnZ={r_h6['lnZ']:.4f}")
    # Also compute exact exceedance fractions for H2_zevol_C12 (AltE) & H6_full5D (Baseline) using posterior draws
    h2_exc = {}
    h2_altE_post = next(x for x in all_out["AltE_Baseline_plus_D24_Cobs"] if x["model"] == "H2_zevol_C12")
    lxf_med = h2_altE_post["posteriors"]["log_xf"]["q50"]
    gz_med = h2_altE_post["posteriors"]["gamma_z"]["q50"]
    h2_exc["z_cross_fesc1_if_logxi25.5_med"] = float(7.0 * 10.0 ** ((25.5 - lxf_med) / gz_med) - 1.0)
    h2_exc["z_cross_fesc1_if_logxi25.8_med"] = float(7.0 * 10.0 ** ((25.8 - lxf_med) / gz_med) - 1.0)
    for zv in [10, 12, 15, 20]:
        h2_exc[f"med_log_xf_z{zv}"] = float(lxf_med + gz_med * np.log10((1.0 + zv) / 7.0))
    # Posterior exceedance using saved H2_zevol_C12 & H6_full5D samples on Baseline
    bp_exc = {}
    for mkey in ["H2_zevol_C12", "H6_full5D"]:
        Xm = post_npz[f"{mkey}_X"]
        sub_exc = {}
        for zv in [10, 12, 15, 20]:
            if mkey == "H2_zevol_C12":
                vals = Xm[:, 0] + Xm[:, 1] * np.log10((1.0 + zv) / 7.0)
            else:
                vals = Xm[:, 0] + Xm[:, 1] * (Xm[:, 3] + 17.0) + Xm[:, 2] * np.log10((1.0 + zv) / 7.0)
            sub_exc[f"z{zv}"] = {
                "q50": float(np.median(vals)),
                "frac_gt_25.8": float(np.mean(vals > 25.8)),
                "frac_gt_26.0": float(np.mean(vals > 26.0)),
                "frac_gt_26.3": float(np.mean(vals > 26.3)),
                "frac_gt_26.5": float(np.mean(vals > 26.5)),
            }
        bp_exc[mkey] = sub_exc
    cap_sens["H2_AltE_median_crossing"] = h2_exc
    cap_sens["baseline_saved_draw_exceedance"] = bp_exc
    all_out["highz_cap_sensitivity"] = cap_sens
    print(f"  Cap sensitivity H2_AltE lnZ: {[(c['max_log_xf'], round(c['lnZ'], 3)) for c in cap_sens['H2_zevol_C12_AltE']]}")

    # 6d. Apples-to-apples Bayesian evidence for Path A / Jecmen+26 Sec. V.5,
    #     1-parameter marginalization H_PathA_free_sigma (sigma_xi in [0, 0.45] dex),
    #     xi_ion-f_esc covariance check, and declining-C(z) Path B check.
    print("  [6d] Path A / Jecmen+26 Bayes factors, free-sigma_xi posterior, rho_{xi,f}, and declining C(z)...")
    def _lik_ln_norm(lk: ol.LikelihoodConfig) -> float:
        val = (
            ol.datum_lognorm_const(lk.tau)
            + sum(ol.datum_lognorm_const(dd) for dd in lk.xhi_data)
            + sum(ol.datum_lognorm_const(dd) for dd in lk.ndot_data)
        )
        if lk.include_c_obs:
            val += -float(np.log(np.sqrt(2.0 * np.pi) * lk.c_obs_log_sig))
        return float(val)

    h0_ref_map = {lk.name: next(x["lnZ"] for x in all_out[lk.name] if x["model"] == "H0_flat_C3") for lk in lik_sets}
    h2_ref_map = {lk.name: next(x["lnZ"] for x in all_out[lk.name] if x["model"] == "H2_zevol_C12") for lk in lik_sets}

    # (i) 0-parameter evidences for Path A & Jecmen+26 Sec. V.5 models across Baseline & AltE
    zero_param_models = [
        ("09_S24b_Jecmen26_C3",         "GLIMPSE_G26",    "Simmonds24b_flat",      "Jecmen26_SDPL", -13.0, 3.0, 1e4, 0.00, None, False),
        ("22_S24b_s035_Jec26_C3",       "GLIMPSE_G26",    "Simmonds24b_flat",      "Jecmen26_SDPL", -13.0, 3.0, 1e4, 0.35, None, False),
        ("PathA_xi0corr_Pap25Tab3_C3",  "GLIMPSE_G26",    "Simmonds24b_flat",      "Jecmen26_SDPL", -13.0, 3.0, 1e4, 0.00, rp.sigma_xi_papovich25_tab3, True),
        ("Jec26_V5_G26_T2e4_M12_P18",   "GLIMPSE_G26",    "Simmonds24b_z6.5_uncap","Jecmen26_SDPL", -12.0, 3.0, 2e4, 0.00, None, False),
        ("Jec26_V5_G26_T1e4_M12_P18",   "GLIMPSE_G26",    "Simmonds24b_z6.5_uncap","Jecmen26_SDPL", -12.0, 3.0, 1e4, 0.00, None, False),
        ("Jec26_V5_dir_T2e4_M12_P18",   "GLIMPSE_direct", "Simmonds24b_z6.5_uncap","Jecmen26_SDPL", -12.0, 3.0, 2e4, 0.00, None, False),
        ("Jec26_V5_dir_f14_T2e4_M12_P18","GLIMPSE_direct","Simmonds24b_z6.5_uncap","const_14",      -12.0, 3.0, 2e4, 0.00, None, False),
    ]
    pathA_0p_ev = []
    for lbl, uvlf, xi, fe, ml, C, T, sig, sfn, ec in zero_param_models:
        res_0, _ = _eval_model(
            lbl, uvlf, xi, fe, ml, C, T, case="B", cosmo=rp.COSMO_PLANCK18,
            sigma_xi_dex=sig, sigma_xi_fn=sfn, xi0_escape_corr=ec,
        )
        C_eq_1e4 = float(C * rp.alpha_B(T) / rp.alpha_B(1e4))
        ev_by_lik = {}
        for lk in lik_sets:
            cb = lk.chi2_breakdown(res_0.tau_e, res_0.z, res_0.x_HI, res_0.ndot_ion, C_z6_pred=np.array(C_eq_1e4))
            lnZ_0 = _lik_ln_norm(lk) - 0.5 * float(cb["total"])
            ev_by_lik[lk.name] = {
                "chi2": float(cb["total"]),
                "lnZ": float(lnZ_0),
                "lnB_vs_H0_C3": float(lnZ_0 - h0_ref_map[lk.name]),
                "lnB_vs_H2_C12": float(lnZ_0 - h2_ref_map[lk.name]),
            }
        pathA_0p_ev.append({"label": lbl, "C_eq_1e4K": C_eq_1e4, "tau_e": float(res_0.tau_e), "z_end": float(res_0.z_end), "evidences": ev_by_lik})

    # (ii) 1-parameter Bayesian marginalization H_PathA_free_sigma (sigma_xi ~ Uniform[0, 0.45] dex on Model 09)
    nd0_m09 = np.array([
        rp.compute_ndot_ion(float(z), "GLIMPSE_G26", "Simmonds24b_flat", "Jecmen26_SDPL", -13.0, M_BRIGHT_FID, DM_FID, n_gh=NGH_FID)
        for z in basis_g26.z_desc
    ])
    n_sig = 16384
    sig_grid = 0.45 * qmc.Sobol(d=1, scramble=True, seed=77).random(n_sig)[:, 0]
    jfac_s = np.exp(0.5 * (sig_grid * np.log(10.0)) ** 2)
    tau_s = np.zeros(n_sig)
    chi_s = {lk.name: np.zeros(n_sig) for lk in lik_sets}
    chunk_6d = 4096
    for cs in range(0, n_sig, chunk_6d):
        ce = min(cs + chunk_6d, n_sig)
        nd_c = jfac_s[cs:ce, None] * nd0_m09[None, :]
        Q_c, t_c = rp.solve_reionization_fast_vec(nd_c, basis_g26.z_desc, np.full((ce - cs, 1), 3.0), rp.COSMO_PLANCK18, 1e4, "B")
        tau_s[cs:ce] = t_c
        xHI_c = 1.0 - Q_c
        for lk in lik_sets:
            chi_s[lk.name][cs:ce] = lk.chi2_breakdown(t_c, basis_g26.z_desc, xHI_c, nd_c, C_z6_pred=np.full(ce - cs, 3.0))["total"]
    free_sig_out = {}
    for lk in lik_sets:
        chi2 = chi_s[lk.name]
        logL = _lik_ln_norm(lk) - 0.5 * chi2
        mmax = float(np.max(logL))
        w = np.exp(logL - mmax)
        lnZ_s = float(mmax + np.log(float(np.mean(w))))
        wn = w / np.sum(w)
        free_sig_out[lk.name] = {
            "lnZ": lnZ_s,
            "lnB_vs_H0_C3": float(lnZ_s - h0_ref_map[lk.name]),
            "lnB_vs_H2_C12": float(lnZ_s - h2_ref_map[lk.name]),
            "chi2_min": float(np.min(chi2)),
            "sigma_xi_q": _weighted_quantiles(sig_grid, wn),
            "tau_e_q": _weighted_quantiles(tau_s, wn),
        }
    print(f"    H_PathA_free_sigma Base: sigma_xi={free_sig_out['Baseline_PR4_Cain25a']['sigma_xi_q'][1]:.3f} [{free_sig_out['Baseline_PR4_Cain25a']['sigma_xi_q'][0]:.3f},{free_sig_out['Baseline_PR4_Cain25a']['sigma_xi_q'][2]:.3f}], lnB_H2={free_sig_out['Baseline_PR4_Cain25a']['lnB_vs_H2_C12']:+.2f} (AltE: {free_sig_out['AltE_Baseline_plus_D24_Cobs']['lnB_vs_H2_C12']:+.2f})")

    # (iii) xi_ion-f_esc lognormal covariance sensitivity on Model 22 (sigma_xi=0.35, sigma_logf_eff=0.30)
    cov_rows = []
    for rho in [-0.5, -0.3, -0.1, 0.0, 0.1, 0.3]:
        cov_fac = float(np.exp(rho * (0.35 * np.log(10.0)) * (0.30 * np.log(10.0))))
        nd_fn_c = lambda z, cf=cov_fac: rp.compute_ndot_ion(
            z, "GLIMPSE_G26", "Simmonds24b_flat", "Jecmen26_SDPL", -13.0, M_BRIGHT_FID, DM_FID,
            sigma_xi_dex=0.35, eff_scale=cf, n_gh=NGH_FID,
        )
        rc = rp.solve_reionization(nd_fn_c, cosmo=rp.COSMO_PLANCK18, C_func=3.0, T_K=1e4, case="B")
        cb = ol.LIK_BASELINE.chi2_breakdown(rc.tau_e, rc.z, rc.x_HI, rc.ndot_ion)
        cov_rows.append({
            "rho": rho, "cov_factor": cov_fac, "cov_dex": float(np.log10(cov_fac)),
            "tau_e": float(rc.tau_e), "z_50": float(rc.z_50), "z_end": float(rc.z_end),
            "chi2_baseline": float(cb["total"]),
        })

    # (iv) Declining C(z) = max(1.5, 12 * ((1+z)/7)^(-beta_C)) Path B check on AltE (chunked for low RAM)
    decl_C_rows = []
    n_dc = 32768
    U_dc = qmc.Sobol(d=2, scramble=True, seed=77).random(n_dc)
    lxf_dc = 23.5 + 2.0 * U_dc[:, 0]
    gz_dc = -2.0 + 6.0 * U_dc[:, 1]
    for beta_C in [0.0, 1.0, 1.5, 2.0]:
        C_z = np.maximum(1.5, 12.0 * ((1.0 + basis_g26.z_desc) / 7.0) ** (-beta_C))
        tau_dc = np.zeros(n_dc)
        chi_dc = np.zeros(n_dc)
        for cs in range(0, n_dc, chunk_6d):
            ce = min(cs + chunk_6d, n_dc)
            nd_c = basis_g26.ndot_batch(lxf_dc[cs:ce], np.zeros(ce - cs), gz_dc[cs:ce], np.full(ce - cs, -13.0))
            Q_c, t_c = rp.solve_reionization_fast_vec(
                nd_c, basis_g26.z_desc, np.broadcast_to(C_z[None, :], (ce - cs, len(C_z))), rp.COSMO_PLANCK18, 1e4, "B"
            )
            tau_dc[cs:ce] = t_c
            chi_dc[cs:ce] = lik_altE.chi2_breakdown(t_c, basis_g26.z_desc, 1.0 - Q_c, nd_c, C_z6_pred=np.full(ce - cs, 12.0))["total"]
        logL = _lik_ln_norm(lik_altE) - 0.5 * chi_dc
        mmax = float(np.max(logL))
        w = np.exp(logL - mmax)
        lnZ_dc = float(mmax + np.log(float(np.mean(w))))
        wn = w / np.sum(w)
        lxf_q = _weighted_quantiles(lxf_dc, wn)
        gz_q = _weighted_quantiles(gz_dc, wn)
        tau_q = _weighted_quantiles(tau_dc, wn)
        lxf_z10 = float(lxf_q[1] + gz_q[1] * np.log10(11.0 / 7.0))
        decl_C_rows.append({
            "beta_C": beta_C,
            "C_z10": float(np.interp(10.0, basis_g26.z_desc[::-1], C_z[::-1])),
            "lnZ": lnZ_dc,
            "lnB_vs_H0_C3": float(lnZ_dc - h0_ref_map[lik_altE.name]),
            "chi2_min": float(np.min(chi_dc)),
            "log_xf_q": lxf_q, "gamma_z_q": gz_q, "tau_e_q": tau_q,
            "med_log_xf_z10": lxf_z10,
            "f_esc_z10_logxi25.5": float(10.0 ** (lxf_z10 - 25.5)),
            "f_esc_z10_logxi25.8": float(10.0 ** (lxf_z10 - 25.8)),
        })

    all_out["pathA_vs_pathB_nuisance"] = {
        "zero_param_evidences": pathA_0p_ev,
        "H_PathA_free_sigma_0_0.45": free_sig_out,
        "Model22_covariance_rho_sweep": cov_rows,
        "PathB_declining_Cz_AltE": decl_C_rows,
    }
    all_out["_pop_cache"] = pop_cache
    return all_out


# ---------------------------------------------------------------------------
# Module 7: Population Attribution (Posterior Distributions + Conditional Viable Models)
# ---------------------------------------------------------------------------
POP_BINS_M = [(-24.0, -20.0), (-20.0, -18.0), (-18.0, -16.0), (-16.0, -14.0), (-14.0, -13.0), (-13.0, -11.0)]


def _bin_shares_batch(
    basis: FastBasis,
    z_val: float,
    log_xf: np.ndarray,
    eta_M: np.ndarray,
    gamma_z: np.ndarray,
    M_lim: np.ndarray,
    bins_M: List[Tuple[float, float]] = POP_BINS_M,
    max_log_xf: float | None = 26.5,
) -> np.ndarray:
    """Vectorized exact-grid fractional luminosity-bin shares at redshift z_val (matches Simpson dM=0.01 to <6e-5)."""
    iz = int(np.argmin(np.abs(basis.z_desc - z_val)))
    M = basis.M
    dM = basis.dM
    phiLw_z = basis.phiLw[iz]
    lzf_z = log_xf + gamma_z * basis.log10_zp1_7[iz]
    ov_mat = np.zeros((len(M), len(bins_M)))
    for j, (a, b) in enumerate(bins_M):
        lo_m = np.maximum(M - 0.5 * dM, a)
        hi_m = np.minimum(M + 0.5 * dM, b)
        ov_mat[:, j] = np.clip((hi_m - lo_m) / dM, 0.0, 1.0)
    N = len(log_xf)
    out = np.zeros((N, len(bins_M)), dtype=float)
    for s in range(0, N, 4096):
        e = min(s + 4096, N)
        mask_lim = np.clip((M_lim[s:e, None] - (M[None, :] - 0.5 * dM)) / dM, 0.0, 1.0)
        log_xf_M = lzf_z[s:e, None] + eta_M[s:e, None] * basis.Mp17[None, :]
        if max_log_xf is not None:
            log_xf_M = np.minimum(log_xf_M, max_log_xf)
        integ = (10.0 ** log_xf_M) * mask_lim * phiLw_z[None, :]
        out[s:e] = integ @ ov_mat
    return out / np.maximum(np.sum(out, axis=1, keepdims=True), 1e-100)


def _quartiles_z_batch(
    basis: FastBasis,
    z_val: float,
    log_xf: np.ndarray,
    eta_M: np.ndarray,
    gamma_z: np.ndarray,
    M_lim: np.ndarray,
    max_log_xf: float | None = 26.5,
) -> np.ndarray:
    """Vectorized cumulative ionizing-photon quartiles (Q25, Q50, Q75) in M_UV at redshift z_val."""
    iz = int(np.argmin(np.abs(basis.z_desc - z_val)))
    M = basis.M
    dM = basis.dM
    phiLw_z = basis.phiLw[iz]
    lzf_z = log_xf + gamma_z * basis.log10_zp1_7[iz]
    M_edges = np.concatenate([[M[0] - 0.5 * dM], M + 0.5 * dM])
    N = len(log_xf)
    qs = np.zeros((N, 3), dtype=float)
    for s in range(0, N, 2048):
        e = min(s + 2048, N)
        mask_lim = np.clip((M_lim[s:e, None] - (M[None, :] - 0.5 * dM)) / dM, 0.0, 1.0)
        log_xf_M = lzf_z[s:e, None] + eta_M[s:e, None] * basis.Mp17[None, :]
        if max_log_xf is not None:
            log_xf_M = np.minimum(log_xf_M, max_log_xf)
        wM = (10.0 ** log_xf_M) * mask_lim * phiLw_z[None, :]
        cum = np.cumsum(wM, axis=1)
        cum /= np.maximum(cum[:, -1:], 1e-100)
        for i in range(e - s):
            c_i = np.concatenate([[0.0], cum[i]])
            qs[s + i] = np.interp([0.25, 0.50, 0.75], c_i, M_edges)
    return qs


def _cum_emit_shares_batch(
    basis: FastBasis,
    log_xf: np.ndarray,
    eta_M: np.ndarray,
    gamma_z: np.ndarray,
    M_lim: np.ndarray,
    z_lo: float = 5.5,
    z_hi: float = 15.0,
    max_log_xf: float | None = 26.5,
) -> Tuple[np.ndarray, np.ndarray]:
    """Fractional shares of cumulative N_emit(z_lo <= z <= z_hi) in M_UV > -18 and [-18, -14]."""
    mask_z = (basis.z_desc >= z_lo - 1e-9) & (basis.z_desc <= z_hi + 1e-9)
    idx_z = np.where(mask_z)[0]
    zs = basis.z_desc[idx_z]  # descending
    # Trapezoid weights over z in ascending order (positive dt_dz * dz)
    dz_w = np.zeros(len(zs))
    z_asc = zs[::-1]
    dz_w[0] = 0.5 * (z_asc[1] - z_asc[0])
    dz_w[-1] = 0.5 * (z_asc[-1] - z_asc[-2])
    dz_w[1:-1] = 0.5 * (z_asc[2:] - z_asc[:-2])
    tw = (dz_w * rp.COSMO_PLANCK18.dt_dz(z_asc))[::-1]  # aligned with descending zs
    M = basis.M
    dM = basis.dM
    ov_gt18 = np.clip((np.minimum(M + 0.5 * dM, -10.0) - np.maximum(M - 0.5 * dM, -18.0)) / dM, 0.0, 1.0)
    ov_1814 = np.clip((np.minimum(M + 0.5 * dM, -14.0) - np.maximum(M - 0.5 * dM, -18.0)) / dM, 0.0, 1.0)
    N = len(log_xf)
    num_gt18 = np.zeros(N, dtype=float)
    num_1814 = np.zeros(N, dtype=float)
    den_tot = np.zeros(N, dtype=float)
    # Stride by 5 (dz=0.10) across [5.5, 15.0] -> 96 z-points, smooth and fast
    sub = np.arange(0, len(idx_z), 5)
    if sub[-1] != len(idx_z) - 1:
        sub = np.append(sub, len(idx_z) - 1)
    zs_s = zs[sub]
    za_s = zs_s[::-1]
    dz_s = np.zeros(len(za_s))
    dz_s[0] = 0.5 * (za_s[1] - za_s[0])
    dz_s[-1] = 0.5 * (za_s[-1] - za_s[-2])
    dz_s[1:-1] = 0.5 * (za_s[2:] - za_s[:-2])
    tw_s = (dz_s * rp.COSMO_PLANCK18.dt_dz(za_s))[::-1]
    iz_s = idx_z[sub]
    for s in range(0, N, 4096):
        e = min(s + 4096, N)
        mask_lim = np.clip((M_lim[s:e, None] - (M[None, :] - 0.5 * dM)) / dM, 0.0, 1.0)
        em_Mp = eta_M[s:e, None] * basis.Mp17[None, :]
        lxf_c = log_xf[s:e, None]
        gz_c = gamma_z[s:e, None]
        n_g = np.zeros(e - s)
        n_m = np.zeros(e - s)
        d_t = np.zeros(e - s)
        for k, iz in enumerate(iz_s):
            lxf_M = lxf_c + gz_c * basis.log10_zp1_7[iz] + em_Mp
            if max_log_xf is not None:
                lxf_M = np.minimum(lxf_M, max_log_xf)
            integ = (10.0 ** lxf_M) * mask_lim * basis.phiLw[iz][None, :]
            wt = tw_s[k]
            d_t += wt * np.sum(integ, axis=1)
            n_g += wt * (integ @ ov_gt18)
            n_m += wt * (integ @ ov_1814)
        num_gt18[s:e] = n_g
        num_1814[s:e] = n_m
        den_tot[s:e] = d_t
    return num_gt18 / np.maximum(den_tot, 1e-100), num_1814 / np.maximum(den_tot, 1e-100)


def _summarize_weighted_shares(
    sh_by_z: Dict[str, np.ndarray],
    qs7: np.ndarray,
    cum_gt18: np.ndarray | None,
    cum_1814: np.ndarray | None,
    weights: np.ndarray,
) -> Dict[str, Any]:
    w = weights / np.sum(weights)
    ess = _ess(w)
    fgt18_by_z, f1814_by_z, flt18_by_z, fgt14_by_z = {}, {}, {}, {}
    probs_by_z = {}
    bins_z7_q, bins_z10_q = {}, {}
    bin_labels = [f"[{a:.0f},{b:.0f}]" for a, b in POP_BINS_M]
    for zkey, sh in sh_by_z.items():
        fg = np.sum(sh[:, 2:], axis=1)
        fm = sh[:, 2] + sh[:, 3]
        fb = sh[:, 0] + sh[:, 1]
        fu = sh[:, 4] + sh[:, 5]
        fgt18_by_z[zkey] = {
            "q05_16_50_84_95": _weighted_quantiles(fg, w, (0.05, 0.16, 0.50, 0.84, 0.95)),
            "mean": float(np.sum(w * fg)),
        }
        f1814_by_z[zkey] = {
            "q05_16_50_84_95": _weighted_quantiles(fm, w, (0.05, 0.16, 0.50, 0.84, 0.95)),
            "mean": float(np.sum(w * fm)),
        }
        flt18_by_z[zkey] = {
            "q05_16_50_84_95": _weighted_quantiles(fb, w, (0.05, 0.16, 0.50, 0.84, 0.95)),
        }
        fgt14_by_z[zkey] = {
            "q16_50_84": _weighted_quantiles(fu, w, (0.16, 0.50, 0.84)),
        }
        probs_by_z[zkey] = {
            "P_fgt18_lt_0.68": float(np.sum(w[fg < 0.68])),
            "P_fgt18_gt_0.50": float(np.sum(w[fg > 0.50])),
            "P_bright_dom_lt18_gt_0.50": float(np.sum(w[fb > 0.50])),
        }
        if zkey == "7":
            bins_z7_q = {bl: _weighted_quantiles(sh[:, j], w, (0.16, 0.50, 0.84)) for j, bl in enumerate(bin_labels)}
        if zkey == "10":
            bins_z10_q = {bl: _weighted_quantiles(sh[:, j], w, (0.16, 0.50, 0.84)) for j, bl in enumerate(bin_labels)}
    rec: Dict[str, Any] = {
        "ESS": ess,
        "frac_faint_gt_M18_by_z": fgt18_by_z,
        "frac_M18_to_M14_by_z": f1814_by_z,
        "frac_bright_lt_M18_by_z": flt18_by_z,
        "frac_ultrafaint_gt_M14_by_z": fgt14_by_z,
        "probs_by_z": probs_by_z,
        "z7_bins_q16_50_84": bins_z7_q,
        "z10_bins_q16_50_84": bins_z10_q,
        "z7_quartiles_M_UV_q16_50_84": {
            "Q25": _weighted_quantiles(qs7[:, 0], w, (0.16, 0.50, 0.84)),
            "Q50": _weighted_quantiles(qs7[:, 1], w, (0.16, 0.50, 0.84)),
            "Q75": _weighted_quantiles(qs7[:, 2], w, (0.16, 0.50, 0.84)),
        },
    }
    if cum_gt18 is not None and cum_1814 is not None:
        rec["cum_Nemit_z5.5_15"] = {
            "frac_faint_gt_M18_q16_50_84": _weighted_quantiles(cum_gt18, w, (0.16, 0.50, 0.84)),
            "frac_M18_to_M14_q16_50_84": _weighted_quantiles(cum_1814, w, (0.16, 0.50, 0.84)),
            "P_bright_dom_lt18_gt_0.50": float(np.sum(w[cum_gt18 < 0.50])),
        }
    return rec


def run_module7_population(bayes_out: Dict[str, Any], pop_cache: Dict[str, Any]) -> Dict[str, Any]:
    print("[Module 7] Galaxy luminosity & redshift population attribution (full posteriors + conditional viable models)...")
    bins_M = POP_BINS_M
    bin_labels = [f"[{a:.0f},{b:.0f}]" for a, b in bins_M]
    z_evals = [5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0]
    basis_g26 = FastBasis("GLIMPSE_G26", dz=DZ_FID, dM=DM_FID)
    lik_altE = ol.LikelihoodConfig("AltE_Baseline_plus_D24_Cobs", ol.TAU_PLANCK_PR4, ol.LIK_BASELINE.xhi_data, ol.NDOT_CAIN25A, include_c_obs=True, c_obs_mean=12.4, c_obs_log_sig=0.22)

    # ------------------------------------------------------------------
    # Part A: Full QMC posterior distributions for free-luminosity / free-cutoff models
    # ------------------------------------------------------------------
    print("  [Module 7a] Full QMC posterior luminosity-share ranges (H6_full5D, H3, H1, H4, H6_Mlim13_4D, high-ESS shear-QMC)...")
    post_attr: Dict[str, Any] = {}

    # A1. H6_full5D across all 7 likelihood suites + prior + |eta_M| prior checks (exact Module 6 weights)
    X_h6 = pop_cache["H6_full5D"]["X"]
    h6_sh_by_z = {f"{zv:.0f}": _bin_shares_batch(basis_g26, zv, X_h6[:, 0], X_h6[:, 1], X_h6[:, 2], X_h6[:, 3]) for zv in z_evals}
    h6_qs7 = _quartiles_z_batch(basis_g26, 7.0, X_h6[:, 0], X_h6[:, 1], X_h6[:, 2], X_h6[:, 3])
    h6_cum_g, h6_cum_m = _cum_emit_shares_batch(basis_g26, X_h6[:, 0], X_h6[:, 1], X_h6[:, 2], X_h6[:, 3])
    post_attr["H6_full5D_prior"] = _summarize_weighted_shares(h6_sh_by_z, h6_qs7, h6_cum_g, h6_cum_m, np.ones(len(X_h6)))
    h6_by_lik: Dict[str, Any] = {}
    for lk_name, wn in pop_cache["H6_full5D"]["weights"].items():
        h6_by_lik[lk_name] = _summarize_weighted_shares(h6_sh_by_z, h6_qs7, h6_cum_g, h6_cum_m, wn)
        if lk_name in ("Baseline_PR4_Cain25a", "AltE_Baseline_plus_D24_Cobs"):
            r7g = h6_by_lik[lk_name]["frac_faint_gt_M18_by_z"]["7"]["q05_16_50_84_95"]
            r7m = h6_by_lik[lk_name]["frac_M18_to_M14_by_z"]["7"]["q05_16_50_84_95"]
            pr7 = h6_by_lik[lk_name]["probs_by_z"]["7"]
            print(f"    H6_full5D [{lk_name:28s}] ESS={h6_by_lik[lk_name]['ESS']:5.0f}: z=7 >-18={r7g[1]*100:.1f}-{r7g[3]*100:.1f}% (med {r7g[2]*100:.1f}%, P<68={pr7['P_fgt18_lt_0.68']*100:.1f}%, Pbr={pr7['P_bright_dom_lt18_gt_0.50']*100:.1f}%), [-18,-14]={r7m[1]*100:.1f}-{r7m[3]*100:.1f}%")
    post_attr["H6_full5D_by_likelihood"] = h6_by_lik

    # Prior-width sensitivity on |eta_M| <= 0.15, 0.10 (exact subset conditioning of H6_full5D QMC weights)
    eta_checks = {}
    for lk_name in ("Baseline_PR4_Cain25a", "AltE_Baseline_plus_D24_Cobs"):
        wn_base = pop_cache["H6_full5D"]["weights"][lk_name]
        sub_ec = {}
        for em_cap in (0.15, 0.10):
            m = np.abs(X_h6[:, 1]) <= em_cap
            wm = wn_base[m]
            fg7 = np.sum(h6_sh_by_z["7"][m, 2:], axis=1)
            fm7 = h6_sh_by_z["7"][m, 2] + h6_sh_by_z["7"][m, 3]
            sub_ec[f"abs_etaM_le_{em_cap:.2f}"] = {
                "ESS": _ess(wm),
                "z7_fgt18_q16_50_84": _weighted_quantiles(fg7, wm),
                "z7_f1814_q16_50_84": _weighted_quantiles(fm7, wm),
                "z7_P_fgt18_lt_0.68": float(np.sum((wm / np.sum(wm))[fg7 < 0.68])),
                "z7_P_bright_dom": float(np.sum((wm / np.sum(wm))[fg7 < 0.50])),
            }
        eta_checks[lk_name] = sub_ec
    post_attr["H6_full5D_eta_prior_checks"] = eta_checks

    # A2. Other free-luminosity / free-cutoff models from Module 6 (H3_Mz_C6.2, H1_Mslope_C3, H4_Mlim_C3)
    other_specs = [
        ("H3_Mz_C6.2",   lambda X: (X[:, 0], X[:, 1], X[:, 2], np.full(len(X), -13.0))),
        ("H1_Mslope_C3", lambda X: (X[:, 0], X[:, 1], np.zeros(len(X)), np.full(len(X), -13.0))),
        ("H4_Mlim_C3",   lambda X: (X[:, 0], np.zeros(len(X)), np.zeros(len(X)), X[:, 1])),
    ]
    for mname, unpack in other_specs:
        Xm = pop_cache[mname]["X"]
        lxf_m, em_m, gz_m, ml_m = unpack(Xm)
        sh_m = {f"{zv:.0f}": _bin_shares_batch(basis_g26, zv, lxf_m, em_m, gz_m, ml_m) for zv in z_evals}
        qs7_m = _quartiles_z_batch(basis_g26, 7.0, lxf_m, em_m, gz_m, ml_m)
        cg_m, cm_m = _cum_emit_shares_batch(basis_g26, lxf_m, em_m, gz_m, ml_m)
        wn_m = pop_cache[mname]["weights"]["Baseline_PR4_Cain25a"]
        post_attr[f"{mname}_Baseline"] = _summarize_weighted_shares(sh_m, qs7_m, cg_m, cm_m, wn_m)
        r7g = post_attr[f"{mname}_Baseline"]["frac_faint_gt_M18_by_z"]["7"]["q05_16_50_84_95"]
        r7m = post_attr[f"{mname}_Baseline"]["frac_M18_to_M14_by_z"]["7"]["q05_16_50_84_95"]
        pr7 = post_attr[f"{mname}_Baseline"]["probs_by_z"]["7"]
        print(f"    {mname:14s} [Baseline] ESS={post_attr[f'{mname}_Baseline']['ESS']:5.0f}: z=7 >-18={r7g[1]*100:.1f}-{r7g[3]*100:.1f}% (med {r7g[2]*100:.1f}%, Pbr={pr7['P_bright_dom_lt18_gt_0.50']*100:.1f}%), [-18,-14]={r7m[1]*100:.1f}-{r7m[3]*100:.1f}%")

    # A3. Fixed-M_lim=-13 4D diagnostic (H6_Mlim13_4D: fixes M_lim to GLIMPSE depth, frees log_xf, eta_M, gamma_z, log_C)
    ns_4d = 65536
    lo_4d = np.array([23.5, -0.25, -2.0, 0.0])
    hi_4d = np.array([25.5,  0.25,  4.0, np.log10(30.0)])
    X_4d = lo_4d + qmc.Sobol(d=4, scramble=True, seed=77).random(ns_4d) * (hi_4d - lo_4d)
    ml_4d = np.full(ns_4d, -13.0)
    c4_base = np.zeros(ns_4d)
    c4_altE = np.zeros(ns_4d)
    for s in range(0, ns_4d, 4096):
        e = min(s + 4096, ns_4d)
        Xc = X_4d[s:e]
        C_arr = 10.0 ** Xc[:, 3]
        nd = basis_g26.ndot_batch(Xc[:, 0], Xc[:, 1], Xc[:, 2], ml_4d[s:e], max_log_xf=26.5)
        Q, tau = rp.solve_reionization_fast_vec(nd, basis_g26.z_desc, C_arr[:, None], rp.COSMO_PLANCK18, 1e4, "B")
        xHI = 1.0 - Q
        c4_base[s:e] = ol.LIK_BASELINE.chi2_breakdown(tau, basis_g26.z_desc, xHI, nd, C_z6_pred=C_arr)["total"]
        c4_altE[s:e] = lik_altE.chi2_breakdown(tau, basis_g26.z_desc, xHI, nd, C_z6_pred=C_arr)["total"]
    sh_4d = {f"{zv:.0f}": _bin_shares_batch(basis_g26, zv, X_4d[:, 0], X_4d[:, 1], X_4d[:, 2], ml_4d) for zv in z_evals}
    qs7_4d = _quartiles_z_batch(basis_g26, 7.0, X_4d[:, 0], X_4d[:, 1], X_4d[:, 2], ml_4d)
    cg_4d, cm_4d = _cum_emit_shares_batch(basis_g26, X_4d[:, 0], X_4d[:, 1], X_4d[:, 2], ml_4d)
    for lk_lbl, c_arr_l in [("Baseline_PR4_Cain25a", c4_base), ("AltE_Baseline_plus_D24_Cobs", c4_altE)]:
        w4 = np.exp(-0.5 * (c_arr_l - np.min(c_arr_l)))
        post_attr[f"H6_Mlim13_4D_{lk_lbl}"] = _summarize_weighted_shares(sh_4d, qs7_4d, cg_4d, cm_4d, w4)
        post_attr[f"H6_Mlim13_4D_{lk_lbl}"]["chi2_min"] = float(np.min(c_arr_l))
        r7g = post_attr[f"H6_Mlim13_4D_{lk_lbl}"]["frac_faint_gt_M18_by_z"]["7"]["q05_16_50_84_95"]
        pr7 = post_attr[f"H6_Mlim13_4D_{lk_lbl}"]["probs_by_z"]["7"]
        print(f"    H6_Mlim13_4D [{lk_lbl:28s}] ESS={post_attr[f'H6_Mlim13_4D_{lk_lbl}']['ESS']:5.0f}: z=7 >-18={r7g[1]*100:.1f}-{r7g[3]*100:.1f}% (med {r7g[2]*100:.1f}%, Pbr={pr7['P_bright_dom_lt18_gt_0.50']*100:.1f}%)")

    # A4. High-ESS unit-Jacobian shear-QMC verification for H6_full5D (Baseline & AltE):
    #     Shear coordinate u0 = log10(ndot(z=6)) in [50.45, 51.45] -> det(J) = 1 exactly!
    ns_sh = 262144
    lo_s = np.array([50.45, -0.25, -2.0, -18.0, 0.0])
    hi_s = np.array([51.45,  0.25,  4.0, -11.0, np.log10(30.0)])
    Xs = lo_s + qmc.Sobol(d=5, scramble=True, seed=77).random(ns_sh) * (hi_s - lo_s)
    iz6 = int(np.argmin(np.abs(basis_g26.z_desc - 6.0)))
    log_rho6 = np.zeros(ns_sh)
    for s in range(0, ns_sh, 8192):
        e = min(s + 8192, ns_sh)
        mask_lim = np.clip((Xs[s:e, 3:4] - (basis_g26.M[None, :] - 0.5 * basis_g26.dM)) / basis_g26.dM, 0.0, 1.0)
        mf = np.minimum(10.0 ** (Xs[s:e, 1:2] * basis_g26.Mp17[None, :]), 1e10) * mask_lim
        log_rho6[s:e] = np.log10(np.maximum(mf @ basis_g26.phiLw[iz6], 1e-100))
    lxf_s = Xs[:, 0] - log_rho6
    in_box = (lxf_s >= 23.5) & (lxf_s <= 25.5)
    idx_in = np.where(in_box)[0]
    X_in = np.column_stack([lxf_s[idx_in], Xs[idx_in, 1], Xs[idx_in, 2], Xs[idx_in, 3], Xs[idx_in, 4]])
    cs_base = np.zeros(len(idx_in))
    cs_altE = np.zeros(len(idx_in))
    for s in range(0, len(idx_in), 4096):
        e = min(s + 4096, len(idx_in))
        Xc = X_in[s:e]
        C_arr = 10.0 ** Xc[:, 4]
        nd = basis_g26.ndot_batch(Xc[:, 0], Xc[:, 1], Xc[:, 2], Xc[:, 3], max_log_xf=26.5)
        Q, tau = rp.solve_reionization_fast_vec(nd, basis_g26.z_desc, C_arr[:, None], rp.COSMO_PLANCK18, 1e4, "B")
        xHI = 1.0 - Q
        cs_base[s:e] = ol.LIK_BASELINE.chi2_breakdown(tau, basis_g26.z_desc, xHI, nd, C_z6_pred=C_arr)["total"]
        cs_altE[s:e] = lik_altE.chi2_breakdown(tau, basis_g26.z_desc, xHI, nd, C_z6_pred=C_arr)["total"]
    sh_s = {f"{zv:.0f}": _bin_shares_batch(basis_g26, zv, X_in[:, 0], X_in[:, 1], X_in[:, 2], X_in[:, 3]) for zv in [7.0, 10.0]}
    qs7_s = _quartiles_z_batch(basis_g26, 7.0, X_in[:, 0], X_in[:, 1], X_in[:, 2], X_in[:, 3])
    shear_out: Dict[str, Any] = {"n_tot": ns_sh, "n_in_box": int(len(idx_in)), "log_ndot6_window": [50.45, 51.45]}
    for lk_obj, c_arr_s in [(ol.LIK_BASELINE, cs_base), (lik_altE, cs_altE)]:
        ln_norm = (
            ol.datum_lognorm_const(lk_obj.tau)
            + sum(ol.datum_lognorm_const(dd) for dd in lk_obj.xhi_data)
            + sum(ol.datum_lognorm_const(dd) for dd in lk_obj.ndot_data)
            + (-float(np.log(np.sqrt(2.0 * np.pi) * lk_obj.c_obs_log_sig)) if lk_obj.include_c_obs else 0.0)
        )
        logL = ln_norm - 0.5 * c_arr_s
        mm = float(np.max(logL))
        ws = np.exp(logL - mm)
        lnZ_s = float(mm + np.log(np.sum(ws) / ns_sh * ((hi_s[0] - lo_s[0]) / 2.0)))
        wn_s = ws / np.sum(ws)
        rec_s = _summarize_weighted_shares(sh_s, qs7_s, None, None, wn_s)
        rec_s["lnZ"] = lnZ_s
        rec_s["log_ndot6_q001_50_999"] = _weighted_quantiles(Xs[idx_in, 0], wn_s, (0.001, 0.50, 0.999))
        shear_out[lk_obj.name] = rec_s
        r7g = rec_s["frac_faint_gt_M18_by_z"]["7"]["q05_16_50_84_95"]
        r7m = rec_s["frac_M18_to_M14_by_z"]["7"]["q05_16_50_84_95"]
        pr7 = rec_s["probs_by_z"]["7"]
        print(f"    Shear-QMC [{lk_obj.name:28s}] ESS={rec_s['ESS']:5.0f} lnZ={lnZ_s:.4f}: z=7 >-18={r7g[1]*100:.1f}-{r7g[3]*100:.1f}% (med {r7g[2]*100:.1f}%, P<68={pr7['P_fgt18_lt_0.68']*100:.1f}%, Pbr={pr7['P_bright_dom_lt18_gt_0.50']*100:.1f}%), [-18,-14]={r7m[1]*100:.1f}-{r7m[3]*100:.1f}%")
    post_attr["H6_full5D_highESS_shearQMC"] = shear_out

    # A5. Strict physical ceiling (max_log_xf = 25.8, 25.5) and UVLF-family (GLIMPSE_direct, B21_D24)
    #     robustness checks on H6_full5D luminosity shares via unit-Jacobian shear-QMC (N=131,072).
    print("  [Module 7a+] Physical ceiling (25.8, 25.5) & UVLF-family (GLIMPSE_direct, B21_D24) shear-QMC checks...")
    rob_out: Dict[str, Any] = {}
    rob_specs = [
        ("GLIMPSE_G26_cap25.8", "GLIMPSE_G26",    25.8, 50.45, 51.45),
        ("GLIMPSE_G26_cap25.5", "GLIMPSE_G26",    25.5, 50.45, 51.45),
        ("GLIMPSE_direct",      "GLIMPSE_direct", 26.5, 50.40, 51.50),
        ("B21_D24",             "B21_D24",        26.5, 50.40, 51.50),
    ]
    ns_rob = 131072
    for rkey, uvlf_r, cap_r, nd_lo, nd_hi in rob_specs:
        bas_r = basis_g26 if uvlf_r == "GLIMPSE_G26" else FastBasis(uvlf_r, dz=DZ_FID, dM=DM_FID)
        lo_r = np.array([nd_lo, -0.25, -2.0, -18.0, 0.0])
        hi_r = np.array([nd_hi,  0.25,  4.0, -11.0, np.log10(30.0)])
        Xr = lo_r + qmc.Sobol(d=5, scramble=True, seed=77).random(ns_rob) * (hi_r - lo_r)
        iz6_r = int(np.argmin(np.abs(bas_r.z_desc - 6.0)))
        log_rho6_r = np.zeros(ns_rob)
        for s in range(0, ns_rob, 8192):
            e = min(s + 8192, ns_rob)
            mask_lim = np.clip((Xr[s:e, 3:4] - (bas_r.M[None, :] - 0.5 * bas_r.dM)) / bas_r.dM, 0.0, 1.0)
            mf = np.minimum(10.0 ** (Xr[s:e, 1:2] * bas_r.Mp17[None, :]), 1e10) * mask_lim
            log_rho6_r[s:e] = np.log10(np.maximum(mf @ bas_r.phiLw[iz6_r], 1e-100))
        lxf_r = Xr[:, 0] - log_rho6_r
        idx_r = np.where((lxf_r >= 23.5) & (lxf_r <= 25.5))[0]
        X_in_r = np.column_stack([lxf_r[idx_r], Xr[idx_r, 1], Xr[idx_r, 2], Xr[idx_r, 3], Xr[idx_r, 4]])
        cr_b = np.zeros(len(idx_r))
        cr_e = np.zeros(len(idx_r))
        for s in range(0, len(idx_r), 4096):
            e = min(s + 4096, len(idx_r))
            Xc = X_in_r[s:e]
            C_arr = 10.0 ** Xc[:, 4]
            nd = bas_r.ndot_batch(Xc[:, 0], Xc[:, 1], Xc[:, 2], Xc[:, 3], max_log_xf=cap_r)
            Q, tau = rp.solve_reionization_fast_vec(nd, bas_r.z_desc, C_arr[:, None], rp.COSMO_PLANCK18, 1e4, "B")
            xHI = 1.0 - Q
            cr_b[s:e] = ol.LIK_BASELINE.chi2_breakdown(tau, bas_r.z_desc, xHI, nd, C_z6_pred=C_arr)["total"]
            cr_e[s:e] = lik_altE.chi2_breakdown(tau, bas_r.z_desc, xHI, nd, C_z6_pred=C_arr)["total"]
        sh_r = {f"{zv:.0f}": _bin_shares_batch(bas_r, zv, X_in_r[:, 0], X_in_r[:, 1], X_in_r[:, 2], X_in_r[:, 3], max_log_xf=cap_r) for zv in [7.0, 10.0]}
        qs7_r = _quartiles_z_batch(bas_r, 7.0, X_in_r[:, 0], X_in_r[:, 1], X_in_r[:, 2], X_in_r[:, 3], max_log_xf=cap_r)
        sub_r: Dict[str, Any] = {"uvlf": uvlf_r, "max_log_xf": cap_r, "n_tot": ns_rob, "n_in_box": int(len(idx_r)), "log_ndot6_window": [nd_lo, nd_hi]}
        for lk_obj, c_arr_r in [(ol.LIK_BASELINE, cr_b), (lik_altE, cr_e)]:
            ln_norm = (
                ol.datum_lognorm_const(lk_obj.tau)
                + sum(ol.datum_lognorm_const(dd) for dd in lk_obj.xhi_data)
                + sum(ol.datum_lognorm_const(dd) for dd in lk_obj.ndot_data)
                + (-float(np.log(np.sqrt(2.0 * np.pi) * lk_obj.c_obs_log_sig)) if lk_obj.include_c_obs else 0.0)
            )
            logL = ln_norm - 0.5 * c_arr_r
            mm = float(np.max(logL))
            wr = np.exp(logL - mm)
            lnZ_r = float(mm + np.log(np.sum(wr) / ns_rob * ((nd_hi - nd_lo) / 2.0)))
            wn_r = wr / np.sum(wr)
            rec_r = _summarize_weighted_shares(sh_r, qs7_r, None, None, wn_r)
            rec_r["lnZ"] = lnZ_r
            rec_r["chi2_min"] = float(np.min(c_arr_r))
            rec_r["log_ndot6_q001_50_999"] = _weighted_quantiles(Xr[idx_r, 0], wn_r, (0.001, 0.50, 0.999))
            sub_r[lk_obj.name] = rec_r
            r7g = rec_r["frac_faint_gt_M18_by_z"]["7"]["q05_16_50_84_95"]
            r7m = rec_r["frac_M18_to_M14_by_z"]["7"]["q05_16_50_84_95"]
            pr7 = rec_r["probs_by_z"]["7"]
            print(f"    {rkey:20s} [{lk_obj.name[:8]:8s}] ESS={rec_r['ESS']:5.0f} chi2={rec_r['chi2_min']:4.2f}: z=7 >-18={r7g[1]*100:.1f}-{r7g[3]*100:.1f}% (med {r7g[2]*100:.1f}%, Pbr={pr7['P_bright_dom_lt18_gt_0.50']*100:.1f}%), [-18,-14]={r7m[1]*100:.1f}-{r7m[3]*100:.1f}%")
        rob_out[rkey] = sub_r
    post_attr["H6_full5D_cap_and_uvlf_robustness"] = rob_out

    # ------------------------------------------------------------------
    # Part B: Conditional fixed-relation models (ONLY viable models that fit the data,
    #         plus rejected Muñoz+24 crisis kept strictly separate for contrast)
    # ------------------------------------------------------------------
    print("  [Module 7b] Conditional luminosity shares for viable fixed-relation models (plus rejected Muñoz+24 contrast)...")
    h0_3 = next(x for x in bayes_out["Baseline_PR4_Cain25a"] if x["model"] == "H0_flat_C3")["posteriors"]["log_xf"]["q50"]
    h2_12 = next(x for x in bayes_out["Baseline_PR4_Cain25a"] if x["model"] == "H2_zevol_C12")["posteriors"]

    # Tuple: (sname, viable, uvlf, xi, fe, mb_tot, ml, C, T, sig_xi, sig_fn, esc_corr, dlxf, em, gz)
    cond_specs = [
        ("H0_flat_C3_G26",             True,  "GLIMPSE_G26",    "Simmonds24b_flat",       "const_10",      -24.0, -13.0,  3.0, 1e4, 0.00, None,                       False, h0_3,                    0.0, 0.0),
        ("H2_zevol_C12_G26",           True,  "GLIMPSE_G26",    "Simmonds24b_flat",       "const_10",      -24.0, -13.0, 12.0, 1e4, 0.00, None,                       False, h2_12["log_xf"]["q50"],  0.0, h2_12["gamma_z"]["q50"]),
        ("22_S24b_s035_Jec26_C3",      True,  "GLIMPSE_G26",    "Simmonds24b_flat",       "Jecmen26_SDPL", -24.0, -13.0,  3.0, 1e4, 0.35, None,                       False, None,                    0.0, 0.0),
        ("PathA_xi0corr_Pap25Tab3_C3", True,  "GLIMPSE_G26",    "Simmonds24b_flat",       "Jecmen26_SDPL", -24.0, -13.0,  3.0, 1e4, 0.00, rp.sigma_xi_papovich25_tab3, True,  None,                    0.0, 0.0),
        ("Jec26_V5_G26_T2e4_M12_P18",  True,  "GLIMPSE_G26",    "Simmonds24b_z6.5_uncap", "Jecmen26_SDPL", -24.0, -12.0,  3.0, 2e4, 0.00, None,                       False, None,                    0.0, 0.0),
        ("Jecmen26_SecV5_M22_M12",     True,  "GLIMPSE_direct", "Simmonds24b_z6.5_uncap", "Jecmen26_SDPL", -22.0, -12.0,  3.0, 2e4, 0.00, None,                       False, None,                    0.0, 0.0),
        ("Munoz24_crisis",             False, "B21_D24",        "Simmonds24a",            "Ch22_ZF24_cap", -24.0, -13.0,  3.0, 2e4, 0.00, None,                       False, None,                    0.0, 0.0),
    ]
    viable_out: Dict[str, Any] = {}
    contrast_out: Dict[str, Any] = {}
    for sname, is_viable, uvlf, xi, fe, mb_tot, ml, C, T, sig_xi, sig_fn, esc_corr, dlxf, em, gz in cond_specs:
        frac_z_M = {}
        frac_18_14 = {}
        frac_gt18 = {}
        for zv in z_evals:
            vals = []
            for a, b in bins_M:
                lo_b = max(a, mb_tot)
                hi_b = min(b, ml)
                if hi_b <= lo_b:
                    vals.append(0.0)
                    continue
                nd_b = rp.compute_ndot_ion(
                    zv, uvlf=uvlf, xi_model=xi, fesc_model=fe, M_lim=hi_b, M_bright=lo_b,
                    dM=0.025, sigma_xi_dex=sig_xi, sigma_xi_fn=sig_fn, xi0_escape_corr=esc_corr,
                    n_gh=NGH_FID, direct_log_xifesc=dlxf, eta_M=em, gamma_z=gz,
                )
                vals.append(nd_b)
            tot = sum(vals)
            fracs = [float(v / tot) if tot > 0 else 0.0 for v in vals]
            frac_z_M[f"{zv:.0f}"] = fracs
            frac_18_14[f"{zv:.0f}"] = float(fracs[2] + fracs[3])
            frac_gt18[f"{zv:.0f}"] = float(sum(fracs[2:]))

        # Cumulative quartiles (Q25, Q50, Q75) of n_dot_ion(z=7) over [mb_tot, ml]
        M_q = np.linspace(mb_tot, ml, int(round((ml - mb_tot) / 0.01)) + 1)
        phi_q = rp.get_uvlf(uvlf, M_q, 7.0)
        Luv_q = rp.M_UV_to_L_UV(M_q)
        if dlxf is not None:
            xf_q = np.minimum(10.0 ** (dlxf + em * (M_q + 17.0) + gz * np.log10(8.0 / 7.0)), 10.0 ** 26.5)
        else:
            xi_q = rp.get_xi_ion(xi, M_q, 7.0, sigma_dex=sig_xi)
            if sig_fn is not None:
                xi_q = xi_q * np.exp(0.5 * (np.asarray(sig_fn(M_q, 7.0), dtype=float) * np.log(10.0)) ** 2)
            fe_q = rp.get_fesc(fe, M_q, 7.0, n_gh=NGH_FID)
            if esc_corr:
                xi_q = xi_q / np.maximum(1.0 - fe_q, 1.0e-6)
            xf_q = xi_q * fe_q
        cum_q = np.zeros_like(M_q)
        cum_q[1:] = integrate.cumulative_trapezoid(phi_q * Luv_q * xf_q, M_q)
        cum_q /= cum_q[-1]
        z7_quartiles = [float(np.interp(qq, cum_q, M_q)) for qq in (0.25, 0.50, 0.75)]

        # Evaluate full history & chi2 (using M_bright=-24 for consistency with likelihood table except Jecmen26_SecV5_M22_M12 noted)
        res, minfo = _eval_model(
            sname, uvlf, xi, fe, ml, C, T, case="B",
            sigma_xi_dex=sig_xi, sigma_xi_fn=sig_fn, xi0_escape_corr=esc_corr,
            direct_log_xifesc=dlxf, eta_M=em, gamma_z=gz,
        )
        z_shells = [(4.0, 6.0), (6.0, 8.0), (8.0, 10.0), (10.0, 12.0), (12.0, 15.0), (15.0, 20.0)]
        tau_shells = {}
        emit_shells = {}
        z_asc = res.z[::-1]
        Q_asc = res.Q_HII[::-1]
        nd_asc = res.ndot_ion[::-1]
        dtau_dz_HHeI = rp.C_LIGHT_CM_S * rp.SIGMA_T_CM2 * rp.COSMO_PLANCK18.n_H0_cm3 * Q_asc * (1.0 + rp.COSMO_PLANCK18.y_He) * (1.0 + z_asc) ** 2 / rp.COSMO_PLANCK18.H(z_asc)
        tau_eor_total = float(np.trapezoid(dtau_dz_HHeI, z_asc))
        for za, zb in z_shells:
            mask = (z_asc >= za) & (z_asc <= zb)
            if np.sum(mask) >= 2:
                tau_shells[f"{za:.0f}-{zb:.0f}"] = float(np.trapezoid(dtau_dz_HHeI[mask], z_asc[mask]))
                emit_shells[f"{za:.0f}-{zb:.0f}"] = float(np.trapezoid((nd_asc[mask] / rp.COSMO_PLANCK18.n_H0_cMpc3) * rp.COSMO_PLANCK18.dt_dz(z_asc[mask]), z_asc[mask]))
        z_fine = np.linspace(5.5, 15.0, 96)
        emit_M = []
        for a, b in bins_M:
            lo_b = max(a, mb_tot)
            hi_b = min(b, ml)
            if hi_b <= lo_b:
                emit_M.append(0.0)
                continue
            arr = np.array([
                rp.compute_ndot_ion(
                    float(z), uvlf, xi, fe, M_lim=hi_b, M_bright=lo_b, dM=0.05,
                    sigma_xi_dex=sig_xi, sigma_xi_fn=sig_fn, xi0_escape_corr=esc_corr,
                    n_gh=NGH_FID, direct_log_xifesc=dlxf, eta_M=em, gamma_z=gz,
                )
                * rp.COSMO_PLANCK18.dt_dz(float(z)) / rp.COSMO_PLANCK18.n_H0_cMpc3
                for z in z_fine
            ])
            emit_M.append(float(np.trapezoid(arr, z_fine)))
        et = sum(emit_M)
        entry = {
            "viable": is_viable,
            "chi2_baseline": float(minfo["chi2"]["Baseline_PR4_Cain25a"]["total"]),
            "M_bins": bin_labels, "M_bright": float(mb_tot), "M_lim": float(ml), "C": float(C), "T_K": float(T),
            "frac_ndot_by_z_M": frac_z_M,
            "frac_M18_to_M14_by_z": frac_18_14,
            "frac_faint_gt_M18_by_z": frac_gt18,
            "z7_quartiles_M_UV": z7_quartiles,
            "frac_Nemit_z5.5_15_by_M": [float(v / et) if et > 0 else 0.0 for v in emit_M],
            "Nemit_z5.5_15_total_per_H": float(et),
            "tau_e_total": float(res.tau_e),
            "z_end": float(res.z_end),
            "tau_e_z_gt_4_HHeI": tau_eor_total,
            "tau_e_shells_HHeI": tau_shells,
            "Nemit_shells_per_H": emit_shells,
        }
        if is_viable:
            viable_out[sname] = entry
        else:
            contrast_out[sname] = entry
        tag = "VIABLE" if is_viable else "REJECTED"
        print(f"    [{tag:8s}] {sname:26s} chi2={entry['chi2_baseline']:6.2f}: z=7 [-18,-14]={frac_18_14['7']:.3f}, >-18={frac_gt18['7']:.3f}, Q25/50/75=({z7_quartiles[0]:.2f},{z7_quartiles[1]:.2f},{z7_quartiles[2]:.2f}), z=10 >-18={frac_gt18['10']:.3f}")

    return {
        "M_bins": bin_labels,
        "z_evals": [int(z) for z in z_evals],
        "posterior_population_attribution": post_attr,
        "conditional_viable_models": viable_out,
        "contrast_rejected_models": contrast_out,
    }


# ---------------------------------------------------------------------------
# Module 8: Analytic Limiting Cases & Full Convergence Tables (+1 step beyond)
# ---------------------------------------------------------------------------
def run_module8_verification() -> Dict[str, Any]:
    print("[Module 8] Analytic limiting cases & convergence tables (+1 step beyond)...")
    limits = {}

    # Limit 1: C = 0, constant ndot_ion -> exact Q(t) = min(1, ndot * (t - t0) / n_H0)
    nd0 = 1.0e51
    r_c0 = rp.solve_reionization(lambda z: nd0, C_func=0.0, z_start=15.0, z_end_grid=5.0, dz=0.01)
    t0 = rp.COSMO_PLANCK18.t_cosmic_s(15.0)
    Q_exact_c0 = np.clip(nd0 * (np.array([rp.COSMO_PLANCK18.t_cosmic_s(float(z)) for z in r_c0.z]) - t0) / rp.COSMO_PLANCK18.n_H0_cMpc3, 0.0, 1.0)
    limits["C0_const_ndot_max_abs_err"] = float(np.max(np.abs(r_c0.Q_HII - Q_exact_c0)))

    # Limit 2: Constant ndot, constant C, Einstein-de Sitter (Omega_m=1) -> exact RK4 vs scipy RK45(rtol=1e-11)
    eds = rp.Cosmology("EdS", h=0.70, Omega_m=1.0, Omega_b=0.049)
    r_rk4 = rp.solve_reionization(lambda z: 2.0e50, cosmo=eds, C_func=10.0, T_K=1e4, case="B", z_start=12.0, z_end_grid=5.0, dz=0.01)
    a_r = rp.alpha_B(1e4)
    def rhs_eds(z, y):
        q = float(np.clip(y[0], 0.0, 1.0))
        rec = 10.0 * a_r * eds.chi_e_HeI * eds.n_H0_cm3 * (1.0 + z) ** 3
        return [-float(eds.dt_dz(z)) * (2.0e50 / eds.n_H0_cMpc3 - q * rec)]
    sol_ivp = integrate.solve_ivp(rhs_eds, (12.0, 5.0), [0.0], t_eval=r_rk4.z, method="RK45", rtol=1e-10, atol=1e-12)
    limits["EdS_RK4_vs_RK45_max_abs_err"] = float(np.max(np.abs(r_rk4.Q_HII - sol_ivp.y[0])))

    # Limit 3: Fast vectorized exact-exponential integrator vs RK4 (realistic GLIMPSE model)
    nd_test = lambda z: rp.compute_ndot_ion(z, "GLIMPSE_G26", "Simmonds24b_flat", "Jecmen26_SDPL", -13.0)
    r_ref = rp.solve_reionization(nd_test, C_func=6.2, T_K=1e4, case="B", dz=DZ_FID)
    Q_vec, tau_vec = rp.solve_reionization_fast_vec(r_ref.ndot_ion[None, :], r_ref.z, np.array([[6.2]]), rp.COSMO_PLANCK18, 1e4, "B")
    limits["vec_vs_RK4_max_Q_err"] = float(np.max(np.abs(Q_vec[0] - r_ref.Q_HII)))
    limits["vec_vs_RK4_tau_err"] = float(abs(tau_vec[0] - r_ref.tau_e))

    # Limit 4: Recombination equilibrium asymptote at ultra-high C (C=500 -> t_rec ~ 9 Myr << H^-1)
    nd_low = 1.0e51
    r_eq = rp.solve_reionization(lambda z: nd_low, C_func=500.0, T_K=1e4, case="B", z_start=15.0, z_end_grid=4.0, dz=0.01)
    r_at_4 = 500.0 * a_r * rp.COSMO_PLANCK18.chi_e_HeI * rp.COSMO_PLANCK18.n_H0_cm3 * (5.0 ** 3)
    Q_eq_4 = (nd_low / rp.COSMO_PLANCK18.n_H0_cMpc3) / r_at_4
    limits["Q_eq_highC500_z4_rel_err"] = float(abs(r_eq.Q_HII[-1] - Q_eq_4) / Q_eq_4)

    # Limit 5: Instantaneous step reionization tau_e vs analytic integral
    z_step = 7.5
    zg = np.linspace(4.0, 20.0, 8001)
    Qg = (zg <= z_step).astype(float)
    tau_num, _ = rp.tau_e_integral(zg, Qg, rp.COSMO_PLANCK18, he2_mode="step_4.0")
    # Analytic integral for flat LCDM: c*sigma_T*nH0/(H0*Omega_m) * (2/3) * [E(z) - 1]
    def f_exact(z_hi):
        return (2.0 * rp.C_LIGHT_CM_S * rp.SIGMA_T_CM2 * rp.COSMO_PLANCK18.n_H0_cm3) / (3.0 * rp.COSMO_PLANCK18.H0_s * rp.COSMO_PLANCK18.Omega_m) * (rp.COSMO_PLANCK18.E(z_hi) - 1.0)
    tau_ana = (1.0 + rp.COSMO_PLANCK18.y_He) * f_exact(z_step) + rp.COSMO_PLANCK18.y_He * f_exact(4.0)
    limits["instant_step_tau_abs_err"] = float(abs(tau_num - tau_ana))

    # Limit 6: Gnedin+23 uniform limit (psi = 0 -> dC_mh = 0)
    r_g0 = rp.solve_reionization(nd_test, C_func=3.0, minihalo_mode="PL", minihalo_Gamma12=0.0, minihalo_delta_var=0.0)
    r_base = rp.solve_reionization(nd_test, C_func=3.0)
    limits["gnedin23_zero_limit_err"] = float(abs(r_g0.tau_e - r_base.tau_e))

    # Convergence Table 1: ODE dz (relied-upon 0.02, one step beyond: 0.01 and 0.005)
    conv_dz = []
    r_dz_best = rp.solve_reionization(nd_test, C_func=12.0, T_K=1e4, case="B", dz=0.005)
    for dz in [0.2, 0.1, 0.05, 0.02, 0.01, 0.005]:
        r = rp.solve_reionization(nd_test, C_func=12.0, T_K=1e4, case="B", dz=dz)
        conv_dz.append({"dz": dz, "tau_e": float(r.tau_e), "dtau_vs_finest": float(r.tau_e - r_dz_best.tau_e), "z_50": float(r.z_50), "z_end": float(r.z_end)})

    # Convergence Table 2: M_UV quadrature dM (relied-upon 0.05, one step beyond: 0.025 and 0.0125)
    conv_dM = []
    nd_best = rp.compute_ndot_ion(7.0, "B21_D24", "Simmonds24a", "Ch22_ZF24_cap", -13.0, -24.0, dM=0.0125, n_gh=41)
    for dM in [0.5, 0.2, 0.1, 0.05, 0.025, 0.0125]:
        v = rp.compute_ndot_ion(7.0, "B21_D24", "Simmonds24a", "Ch22_ZF24_cap", -13.0, -24.0, dM=dM, n_gh=41)
        conv_dM.append({"dM": dM, "ndot_z7": float(v), "rel_err_vs_finest": float((v - nd_best) / nd_best)})

    # Convergence Table 3: Bright integration bound M_bright
    conv_Mb = []
    v_mb_best = rp.compute_ndot_ion(7.0, "GLIMPSE_G26", "Simmonds24b_flat", "Jecmen26_SDPL", -13.0, -28.0, dM=0.05)
    for Mb in [-22.0, -23.0, -24.0, -26.0, -28.0]:
        v = rp.compute_ndot_ion(7.0, "GLIMPSE_G26", "Simmonds24b_flat", "Jecmen26_SDPL", -13.0, Mb, dM=0.05)
        conv_Mb.append({"M_bright": Mb, "ndot_z7": float(v), "rel_err_vs_28": float((v - v_mb_best) / v_mb_best)})

    # Convergence Table 4: Gauss-Hermite beta scatter order n_gh vs EXACT closed-form analytic integral (n_gh=0)
    conv_gh = []
    f_cap_exact = float(rp.fesc_from_beta_gauss(np.array([-2.543]), 1.3e-4, -1.22, 0.34, -2.7, n_gh=0)[0])
    f_uncap_exact = float(rp.fesc_from_beta_gauss(np.array([-2.147]), 1.3e-4, -1.22, 0.34, None, n_gh=0)[0])
    for ngh in [5, 11, 21, 41, 81, 101, 0]:
        fc = float(rp.fesc_from_beta_gauss(np.array([-2.543]), 1.3e-4, -1.22, 0.34, -2.7, n_gh=ngh)[0])
        fu = float(rp.fesc_from_beta_gauss(np.array([-2.147]), 1.3e-4, -1.22, 0.34, None, n_gh=ngh)[0])
        conv_gh.append({"n_gh": ngh, "f_cap": fc, "rel_err_cap_vs_exact": float((fc - f_cap_exact) / f_cap_exact), "f_uncap": fu, "rel_err_uncap_vs_exact": float((fu - f_uncap_exact) / f_uncap_exact)})

    # Limit 7: FastBasis bin-share accuracy vs exact Simpson quadrature (dM=0.01) over 20 random 5D draws
    basis = FastBasis("GLIMPSE_G26", dz=DZ_FID, dM=DM_FID)
    rng_b = np.random.default_rng(0)
    max_bin_err = 0.0
    for _ in range(20):
        lxf_r = float(rng_b.uniform(24.0, 25.2))
        em_r = float(rng_b.uniform(-0.25, 0.25))
        gz_r = float(rng_b.uniform(-1.0, 3.5))
        ml_r = float(rng_b.uniform(-17.8, -11.1))
        fb_r = _bin_shares_batch(basis, 7.0, np.array([lxf_r]), np.array([em_r]), np.array([gz_r]), np.array([ml_r]))[0]
        ex_r = []
        for a, b in POP_BINS_M:
            lo_b = max(a, M_BRIGHT_FID)
            hi_b = min(b, ml_r)
            if hi_b <= lo_b:
                ex_r.append(0.0)
            else:
                ex_r.append(rp.compute_ndot_ion(7.0, "GLIMPSE_G26", "Simmonds24b_flat", "const_10", M_lim=hi_b, M_bright=lo_b, dM=0.01, direct_log_xifesc=lxf_r, eta_M=em_r, gamma_z=gz_r))
        ex_arr = np.array(ex_r)
        ex_arr /= np.sum(ex_arr)
        max_bin_err = max(max_bin_err, float(np.max(np.abs(fb_r - ex_arr))))
    limits["fastbasis_vs_simpson_bin_shares_max_abs_err"] = max_bin_err

    # Convergence Table 5: Bayesian QMC evidence ln Z & z=7 luminosity-share convergence for H6_full5D (Baseline & AltE)
    lik_altE = ol.LikelihoodConfig("AltE_Baseline_plus_D24_Cobs", ol.TAU_PLANCK_PR4, ol.LIK_BASELINE.xhi_data, ol.NDOT_CAIN25A, include_c_obs=True, c_obs_mean=12.4, c_obs_log_sig=0.22)
    conv_qmc = []
    for ns in [4096, 16384, 65536, 131072, 262144]:
        rmap = _run_qmc_bayesian_multi(
            "H6_full5D", basis, [ol.LIK_BASELINE, lik_altE],
            ["log_xf", "eta_M", "gamma_z", "M_lim", "log_C"],
            np.array([23.5, -0.25, -2.0, -18.0, 0.0]), np.array([25.5, 0.25, 4.0, -11.0, np.log10(30.0)]),
            lambda X: (X[:, 0], X[:, 1], X[:, 2], X[:, 3], 10.0 ** X[:, 4], None, None),
            n_samp=ns, seed=77, return_full_weights=True,
        )
        r = rmap["Baseline_PR4_Cain25a"]
        re = rmap["AltE_Baseline_plus_D24_Cobs"]
        Xq = r["_qmc_X"]
        sh7_q = _bin_shares_batch(basis, 7.0, Xq[:, 0], Xq[:, 1], Xq[:, 2], Xq[:, 3])
        fg7_q = np.sum(sh7_q[:, 2:], axis=1)
        fm7_q = sh7_q[:, 2] + sh7_q[:, 3]
        wb = r["_qmc_wn"]
        we = re["_qmc_wn"]
        conv_qmc.append({
            "n_samp": ns, "lnZ": r["lnZ"], "mcse_lnZ": r["mcse_lnZ"], "ESS": r["ESS"],
            "chi2_min": r["chi2_min"], "log_xf_q50": r["posteriors"]["log_xf"]["q50"],
            "log_C_q50": r["posteriors"]["log_C"]["q50"], "gamma_z_q50": r["posteriors"]["gamma_z"]["q50"],
            "z7_fgt18_q_base": _weighted_quantiles(fg7_q, wb),
            "z7_f1814_q_base": _weighted_quantiles(fm7_q, wb),
            "z7_P_lt68_base": float(np.sum(wb[fg7_q < 0.68])),
            "lnZ_altE": re["lnZ"], "ESS_altE": re["ESS"],
            "z7_fgt18_q_altE": _weighted_quantiles(fg7_q, we),
            "z7_f1814_q_altE": _weighted_quantiles(fm7_q, we),
        })
        print(f"  QMC N={ns:6d}: lnZ={r['lnZ']:.4f}+/-{r['mcse_lnZ']:.4f}, ESS={r['ESS']:.0f} (AltE {re['ESS']:.0f}), z7 >-18 Base={[round(100*v,1) for v in conv_qmc[-1]['z7_fgt18_q_base']]}% AltE={[round(100*v,1) for v in conv_qmc[-1]['z7_fgt18_q_altE']]}%")

    # Convergence Table 6: HeII reionization prescription sensitivity & z_start sensitivity
    r_he_tanh = rp.solve_reionization(nd_test, C_func=12.0, T_K=1e4, he2_mode="tanh_3.5", z_start=20.0)
    r_he_step4 = rp.solve_reionization(nd_test, C_func=12.0, T_K=1e4, he2_mode="step_4.0", z_start=20.0)
    r_z25 = rp.solve_reionization(nd_test, C_func=12.0, T_K=1e4, he2_mode="tanh_3.5", z_start=25.0)
    r_res = rp.solve_reionization(nd_test, C_func=12.0, T_K=1e4, he2_mode="tanh_3.5", z_start=20.0, include_residual_xe=True)
    limits["nuisance_sensitivity"] = {
        "tau_he2_tanh3.5": float(r_he_tanh.tau_e),
        "tau_he2_step4.0": float(r_he_step4.tau_e),
        "dtau_he2": float(r_he_step4.tau_e - r_he_tanh.tau_e),
        "tau_zstart25": float(r_z25.tau_e),
        "dtau_zstart": float(r_z25.tau_e - r_he_tanh.tau_e),
        "tau_residual_xe": float(r_res.tau_e),
        "dtau_residual_xe": float(r_res.tau_e - r_he_tanh.tau_e),
    }

    return {
        "limits": limits,
        "conv_dz": conv_dz,
        "conv_dM": conv_dM,
        "conv_M_bright": conv_Mb,
        "conv_n_gh": conv_gh,
        "conv_qmc_H6": conv_qmc,
    }


def main():
    t0 = time.time()
    summary = {
        "meta": {"dz_fid": DZ_FID, "dM_fid": DM_FID, "M_bright_fid": M_BRIGHT_FID, "n_gh_fid": NGH_FID, "z_start": Z_START},
        "module1_audits": run_module1_audits(),
        "module2_minihalos": run_module2_minihalos(),
        "module3_matrix": run_module3_matrix(),
        "module4_shapley": run_module4_shapley(),
        "module5_sobol": run_module5_sobol(),
    }
    bayes_res = run_module6_bayesian()
    pop_cache = bayes_res.pop("_pop_cache")
    summary["module6_bayesian"] = bayes_res
    summary["module7_population"] = run_module7_population(summary["module6_bayesian"], pop_cache)
    del pop_cache
    summary["module8_verification"] = run_module8_verification()
    elapsed = time.time() - t0
    summary["meta"]["runtime_s"] = round(elapsed, 2)
    out_path = RES_DIR / "summary.json"
    out_path.write_text(json.dumps(summary, indent=2))
    print(f"\nDONE in {elapsed:.1f}s -> {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()

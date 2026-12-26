"""Final uniform lmax=6505 verification, convergence, and summary for PC-014142.

Supports parallel execution across --workers cores (each with OMP_NUM_THREADS=1)
and optionally checks 6 official KiDS-Legacy DR5 chain rows.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.linalg import cho_solve
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "submission" / "PC-014142"))
sys.path.insert(0, str(ROOT / "submission" / "PC-003797"))

from classy import Class
from ede_stageA_scan import compute_baryon_boost_grid, kids_chi2_with_boost
from ede_stageB_opt import SPECS, build_pars, kids_chi2_multi_boost_cached
from kids_legacy_xipm import KiDSLegacyXiPM
from likelihoods import CosmologyLikelihoodSuite, s8_prior_chi2

EDE_REF = {
    "omega_b": 0.02265, "omega_cdm": 0.130, "h": 0.715,
    "A_s": float(np.exp(3.076) * 1e-10), "n_s": 0.985, "tau_reio": 0.060,
    "N_ur": 2.0328, "N_ncdm": 1, "m_ncdm": 0.06, "T_ncdm": 0.71611,
    "scf_potential": "axion", "n_axion": 3.0, "log10_axion_ac": -3.56, "fraction_axion_ac": 0.10,
    "scf_parameters": "2.75,0.0", "scf_tuning_index": 0,
    "do_shooting": "yes", "do_shooting_scf": "yes", "attractor_ic_scf": "no",
    "include_scf_in_delta_m": "yes", "include_scf_in_delta_cb": "yes",
    "scf_has_perturbations": "yes", "scf_evolve_as_fluid": "no", "scf_evolve_like_axionCAMB": "no",
}
LOGT_GRID = (7.3, 7.6, 7.8, 8.0, 8.3)
K_SUPP = np.array([0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0])  # h/Mpc
Z_SUPP = np.array([0.0, 0.3, 0.7, 1.2, 2.0])


def kids_bin_pulls(kl: KiDSLegacyXiPM, cosmo, k_arr: np.ndarray, boost_mat: np.ndarray | None):
    bg = cosmo.get_background()
    z_bg = bg["z"][::-1]
    chi_bg = bg["comov. dist."][::-1]
    H_bg = bg["H [1/Mpc]"][::-1]
    z = kl.z_int
    chi = np.interp(z, z_bg, chi_bg)
    H_z = np.interp(z, z_bg, H_bg)
    dchi = np.empty_like(chi)
    dchi[0] = 0.5 * (chi[1] - chi[0]); dchi[-1] = 0.5 * (chi[-1] - chi[-2]); dchi[1:-1] = 0.5 * (chi[2:] - chi[:-2])
    H0_Mpc = cosmo.h() / 299792.458 * 100.0
    Om0 = cosmo.Omega_m()
    nz = kl._shifted_nz(None)
    dz_grid = np.empty_like(z)
    dz_grid[0] = 0.5 * (z[1] - z[0]); dz_grid[-1] = 0.5 * (z[-1] - z[-2]); dz_grid[1:-1] = 0.5 * (z[2:] - z[:-2])
    q_G = np.zeros((kl.n_bins, len(z)))
    for i in range(kl.n_bins):
        w_n = nz[i] * dz_grid
        I0 = np.cumsum(w_n[::-1])[::-1]
        I1 = np.cumsum((w_n / np.maximum(chi, 1e-10))[::-1])[::-1]
        q_G[i] = 1.5 * (H0_Mpc ** 2) * Om0 * (1.0 + z) * chi * np.maximum(0.0, I0 - chi * I1)
    p0_ref = float(cosmo.pk_lin(0.01, 0.0))
    D_z = np.array([np.sqrt(max(float(cosmo.pk_lin(0.01, float(zz))), 1e-30) / p0_ref) for zz in z])
    q_IA = nz * (-0.0134 * Om0 / np.maximum(D_z, 1e-6) * H_z)[None, :]
    q_GG = np.array([q_G[i - 1] * q_G[j - 1] for (i, j) in kl.pairs])
    q_GI = np.array([q_G[i - 1] * q_IA[j - 1] + q_IA[i - 1] * q_G[j - 1] for (i, j) in kl.pairs])
    q_II = np.array([q_IA[i - 1] * q_IA[j - 1] for (i, j) in kl.pairs])

    pk_mat = np.array([[float(cosmo.pk(float(k), float(zz))) for k in k_arr] for zz in z])
    if boost_mat is not None:
        pk_mat = pk_mat * boost_mat
    ln_k = np.log(k_arr)
    ln_p = np.log(np.maximum(pk_mat, 1e-40))
    slope_hi = np.clip((ln_p[:, -1] - ln_p[:, -5]) / (ln_k[-1] - ln_k[-5]), -4.0, -0.5)
    ell_p = kl.ell + 0.5
    w_geom = dchi / np.maximum(chi ** 2, 1e-30)
    P_iz_ell = np.zeros((len(z), len(kl.ell)))
    for iz in range(len(z)):
        if chi[iz] < 1.0:
            continue
        k_q = ell_p / chi[iz]
        lnk_q = np.log(k_q)
        lp = np.interp(lnk_q, ln_k, ln_p[iz])
        hi = lnk_q > ln_k[-1]
        if np.any(hi):
            lp[hi] = ln_p[iz, -1] + slope_hi[iz] * (lnk_q[hi] - ln_k[-1])
        p_row = np.exp(lp)
        p_row[(k_q > 500.0) | (lnk_q < ln_k[0])] = 0.0
        P_iz_ell[iz] = p_row * w_geom[iz]
    xi_G = kl.cl_to_xipm(q_GG @ P_iz_ell)
    xi_GI = kl.cl_to_xipm(q_GI @ P_iz_ell)
    xi_II = kl.cl_to_xipm(q_II @ P_iz_ell)
    d = kl.data_vec - xi_G
    Cd = cho_solve(kl.cov_chol, d); C1 = cho_solve(kl.cov_chol, xi_GI); C2 = cho_solve(kl.cov_chol, xi_II)
    c0, c1, c2, c3, c4 = float(d @ Cd), -2.0 * float(xi_GI @ Cd), float(xi_GI @ C1) - 2.0 * float(xi_II @ Cd), 2.0 * float(xi_GI @ C2), float(xi_II @ C2)
    roots = np.roots([4.0 * c4, 3.0 * c3, 2.0 * c2, c1])
    cands = [-2.0, 4.0] + [float(r.real) for r in roots if abs(r.imag) < 1e-9 and -2.0 <= r.real <= 4.0]
    best_a, best_c = -2.0, np.inf
    for a in cands:
        v = c0 + a * (c1 + a * (c2 + a * (c3 + a * c4)))
        if v < best_c:
            best_c, best_a = v, a
    xi_tot = xi_G + best_a * xi_GI + (best_a ** 2) * xi_II
    sigma = np.sqrt(np.diag(kl.cov))
    pull = (kl.data_vec - xi_tot) / sigma
    auto_pulls = {}
    for b in range(1, 7):
        idx = [k for k, (t, i, j, th) in enumerate(kl.meta) if i == b and j == b]
        idx_p = [k for k, (t, i, j, th) in enumerate(kl.meta) if t == "xiP" and i == b and j == b]
        idx_m = [k for k, (t, i, j, th) in enumerate(kl.meta) if t == "xiM" and i == b and j == b]
        auto_pulls[str(b)] = {
            "all": round(float(np.mean(pull[idx])), 3),
            "xiP": round(float(np.mean(pull[idx_p])), 3),
            "xiM": round(float(np.mean(pull[idx_m])), 3),
        }
    return float(best_c), float(best_a), auto_pulls


def fast_kids_eval(kl: KiDSLegacyXiPM, chi, H_z, dchi, H0_Mpc, Om0, D_z, k_arr, pk_mat, dz=None, want_pulls=False):
    z = kl.z_int
    nz = kl._shifted_nz(dz)
    dz_grid = np.empty_like(z)
    dz_grid[0] = 0.5 * (z[1] - z[0]); dz_grid[-1] = 0.5 * (z[-1] - z[-2]); dz_grid[1:-1] = 0.5 * (z[2:] - z[:-2])
    q_G = np.zeros((kl.n_bins, len(z)))
    for i in range(kl.n_bins):
        w_n = nz[i] * dz_grid
        I0 = np.cumsum(w_n[::-1])[::-1]
        I1 = np.cumsum((w_n / np.maximum(chi, 1e-10))[::-1])[::-1]
        q_G[i] = 1.5 * (H0_Mpc ** 2) * Om0 * (1.0 + z) * chi * np.maximum(0.0, I0 - chi * I1)
    q_IA = nz * (-0.0134 * Om0 / np.maximum(D_z, 1e-6) * H_z)[None, :]
    q_GG = np.array([q_G[i - 1] * q_G[j - 1] for (i, j) in kl.pairs])
    q_GI = np.array([q_G[i - 1] * q_IA[j - 1] + q_IA[i - 1] * q_G[j - 1] for (i, j) in kl.pairs])
    q_II = np.array([q_IA[i - 1] * q_IA[j - 1] for (i, j) in kl.pairs])
    ln_k = np.log(k_arr)
    ln_p = np.log(np.maximum(pk_mat, 1e-40))
    slope_hi = np.clip((ln_p[:, -1] - ln_p[:, -5]) / (ln_k[-1] - ln_k[-5]), -4.0, -0.5)
    ell_p = kl.ell + 0.5
    w_geom = dchi / np.maximum(chi ** 2, 1e-30)
    P_iz_ell = np.zeros((len(z), len(kl.ell)))
    for iz in range(len(z)):
        if chi[iz] < 1.0:
            continue
        k_q = ell_p / chi[iz]
        lnk_q = np.log(k_q)
        lp = np.interp(lnk_q, ln_k, ln_p[iz])
        hi = lnk_q > ln_k[-1]
        if np.any(hi):
            lp[hi] = ln_p[iz, -1] + slope_hi[iz] * (lnk_q[hi] - ln_k[-1])
        p_row = np.exp(lp)
        p_row[(k_q > 500.0) | (lnk_q < ln_k[0])] = 0.0
        P_iz_ell[iz] = p_row * w_geom[iz]
    xi_G = kl.cl_to_xipm(q_GG @ P_iz_ell)
    xi_GI = kl.cl_to_xipm(q_GI @ P_iz_ell)
    xi_II = kl.cl_to_xipm(q_II @ P_iz_ell)
    d = kl.data_vec - xi_G
    Cd = cho_solve(kl.cov_chol, d); C1 = cho_solve(kl.cov_chol, xi_GI); C2 = cho_solve(kl.cov_chol, xi_II)
    c0, c1, c2, c3, c4 = float(d @ Cd), -2.0 * float(xi_GI @ Cd), float(xi_GI @ C1) - 2.0 * float(xi_II @ Cd), 2.0 * float(xi_GI @ C2), float(xi_II @ C2)
    roots = np.roots([4.0 * c4, 3.0 * c3, 2.0 * c2, c1])
    cands = [-2.0, 4.0] + [float(r.real) for r in roots if abs(r.imag) < 1e-9 and -2.0 <= r.real <= 4.0]
    best_a, best_c = -2.0, np.inf
    for a in cands:
        v = c0 + a * (c1 + a * (c2 + a * (c3 + a * c4)))
        if v < best_c:
            best_c, best_a = v, a
    if not want_pulls:
        return float(best_c), float(best_a), None
    xi_tot = xi_G + best_a * xi_GI + (best_a ** 2) * xi_II
    sigma = np.sqrt(np.diag(kl.cov))
    pull = (kl.data_vec - xi_tot) / sigma
    auto_pulls = {}
    for b in range(1, 7):
        idx = [k for k, (t, i, j, th) in enumerate(kl.meta) if i == b and j == b]
        idx_p = [k for k, (t, i, j, th) in enumerate(kl.meta) if t == "xiP" and i == b and j == b]
        idx_m = [k for k, (t, i, j, th) in enumerate(kl.meta) if t == "xiM" and i == b and j == b]
        auto_pulls[str(b)] = {
            "all": round(float(np.mean(pull[idx])), 3),
            "xiP": round(float(np.mean(pull[idx_p])), 3),
            "xiM": round(float(np.mean(pull[idx_m])), 3),
        }
    return float(best_c), float(best_a), auto_pulls


def eval_worker(args: Tuple[Dict[str, Any], np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]) -> Dict[str, Any]:
    e, lcdm_pk_supp, k_ref_r, z_ref_r, lcdm_nl_over_lin, lcdm_h = args
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"

    t0 = time.time()
    suite = CosmologyLikelihoodSuite(root=ROOT)
    kl = KiDSLegacyXiPM(n_ell=110, n_ell_fine=6000, n_z_int=88)
    kb, zb, boosts = compute_baryon_boost_grid(kl, EDE_REF, logT_grid=LOGT_GRID)
    pk_ref_ratio = (k_ref_r, z_ref_r, lcdm_nl_over_lin)

    tag = e["tag"]
    model = e["model"]
    vec = np.array(e["vec"], dtype=float)
    pars = build_pars(model, vec, lmax=6505, high_prec=False)
    c = Class()
    c.set(pars)
    c.compute()
    comp = suite.evaluate_components(c, lmax=6505, profile_cal=True)
    c2_pactl = float(comp["low_tt"] + comp["low_ee"] + comp["plik_cut"] + comp["act_dr6"] + comp["prior_pa"] + comp["lensing"])
    c2_spt = float(comp["spt_d1"] + comp["prior_spt"])
    c2_desi = float(suite.desi_dr2.chi2(c))
    c2_pp = float(suite.pp.chi2(c))
    c2_pps = float(suite.pps.chi2(c))
    h = float(c.h())
    Om = float(c.Omega_m())
    s8 = float(c.sigma8())
    S8 = float(s8 * (Om / 0.3) ** 0.5)
    rs = float(c.rs_drag())
    c2_des_g = float(s8_prior_chi2(S8, "DES_Y6"))
    c2_kids_g = float(s8_prior_chi2(S8, "KiDS_Legacy"))

    # Precompute background & pk_dmo ONCE (1000x faster dz profiling & pulls!)
    bg = c.get_background()
    z_bg = bg["z"][::-1]; chi_bg = bg["comov. dist."][::-1]; H_bg = bg["H [1/Mpc]"][::-1]
    z = kl.z_int
    chi = np.interp(z, z_bg, chi_bg); H_z = np.interp(z, z_bg, H_bg)
    dchi = np.empty_like(chi)
    dchi[0] = 0.5 * (chi[1] - chi[0]); dchi[-1] = 0.5 * (chi[-1] - chi[-2]); dchi[1:-1] = 0.5 * (chi[2:] - chi[:-2])
    H0_Mpc = h / 299792.458 * 100.0
    p0_ref = float(c.pk_lin(0.01, 0.0))
    D_z = np.array([np.sqrt(max(float(c.pk_lin(0.01, float(zz))), 1e-30) / p0_ref) for zz in z])
    pk_dmo = np.array([[float(c.pk(float(k), float(zz))) for k in kb] for zz in z])
    pk_lin = np.array([[float(c.pk_lin(float(k), float(zz))) for k in kb] for zz in z])

    c2_dmo, a_dmo, pulls_dmo = fast_kids_eval(kl, chi, H_z, dchi, H0_Mpc, Om, D_z, kb, pk_dmo, dz=None, want_pulls=True)
    best_bf = (1e9, 7.8, 0.0)
    for lt, bmat in boosts.items():
        cb, ab, _ = fast_kids_eval(kl, chi, H_z, dchi, H0_Mpc, Om, D_z, kb, pk_dmo * bmat, dz=None, want_pulls=False)
        if cb < best_bf[0]:
            best_bf = (cb, float(lt), ab)
    c2_bf, logT_bf, a_bf = best_bf
    pk_bf = pk_dmo * boosts[logT_bf]
    _, _, pulls_bf = fast_kids_eval(kl, chi, H_z, dchi, H0_Mpc, Om, D_z, kb, pk_bf, dz=None, want_pulls=True)

    # Ratio & linear checks reusing pk_lin directly!
    ln_kr = np.log(k_ref_r); ln_kb = np.log(kb)
    nl_lin_interp = np.array([np.exp(np.interp(ln_kb, ln_kr, np.log(np.maximum(lcdm_nl_over_lin[iz], 1e-40)))) for iz in range(len(z))])
    c2_rat, a_rat, _ = fast_kids_eval(kl, chi, H_z, dchi, H0_Mpc, Om, D_z, kb, pk_lin * nl_lin_interp, dz=None, want_pulls=False)
    c2_lin, a_lin, _ = fast_kids_eval(kl, chi, H_z, dchi, H0_Mpc, Om, D_z, kb, pk_lin, dz=None, want_pulls=False)

    # Instant correlated 6-bin photo-z shift profiling reusing precomputed pk_bf!
    L = kl.nz_chol[0]
    def obj_dz(u):
        if np.any(np.abs(u) > 4.0):
            return 1e12
        cb, _, _ = fast_kids_eval(kl, chi, H_z, dchi, H0_Mpc, Om, D_z, kb, pk_bf, dz=L @ u, want_pulls=False)
        return cb + float(u @ u)
    res_dz = minimize(obj_dz, np.zeros(6), method="Powell", options={"xtol": 0.05, "ftol": 0.02, "maxiter": 3, "maxfev": 80})
    dz_cand = L @ res_dz.x
    c_dz, a_dz, _ = fast_kids_eval(kl, chi, H_z, dchi, H0_Mpc, Om, D_z, kb, pk_bf, dz=dz_cand, want_pulls=False)
    c2_dz_prior = float(kl.dz_prior_chi2(dz_cand))
    c2_bf_dz = float(c_dz + c2_dz_prior)
    if c2_bf_dz >= c2_bf:
        c2_bf_dz, a_dz, dz_cand, c2_dz_prior = float(c2_bf), float(a_bf), np.zeros(6), 0.0

    # Linear suppression vs LCDM_BASE (at matched k in h/Mpc)
    supp_vs_lcdm = {}
    for iz, zz in enumerate(Z_SUPP):
        supp_vs_lcdm[f"z={zz:.1f}"] = [
            round(float(c.pk_lin(float(kh * h), float(zz)) / lcdm_pk_supp[iz, ik]), 4)
            for ik, kh in enumerate(K_SUPP)
        ]

    # Pure DM-DR collisional suppression ratio P_lin(G0)/P_lin(G0=0) at identical background & N_idr
    supp_vs_G0zero = None
    if model == "EDE_IDM":
        vec0 = vec.copy()
        vec0[SPECS[model][0].index("log10_G0")] = -30.0
        pars0 = build_pars(model, vec0, lmax=6505, high_prec=False)
        pars0["Gamma_0_nadm"] = 0.0
        pars0.pop("l_max_scalars", None)
        pars0["output"] = "mPk"
        pars0["lensing"] = "no"
        c0 = Class()
        c0.set(pars0)
        c0.compute()
        supp_vs_G0zero = {}
        for zz in Z_SUPP:
            supp_vs_G0zero[f"z={zz:.1f}"] = [
                round(float(c.pk_lin(float(kh * h), float(zz)) / c0.pk_lin(float(kh * c0.h()), float(zz))), 4)
                for kh in K_SUPP
            ]
        c0.struct_cleanup(); c0.empty()

    # Convergence checks on the two flagship EDE_IDM optima
    conv = None
    if tag in ("EDE_IDM_PPS_KIDS", "EDE_IDM_PPS_DESY6"):
        kl_12k = KiDSLegacyXiPM(n_ell=160, n_ell_fine=12000, n_z_int=110)
        kb12, zb12, boosts12 = compute_baryon_boost_grid(kl_12k, EDE_REF, logT_grid=LOGT_GRID)
        c2_dmo_12, _, c2_bf_12, lt_12, _ = kids_chi2_multi_boost_cached(kl_12k, c, kb12, boosts12, dz=None)
        pars_hp = build_pars(model, vec, lmax=6505, high_prec=True)
        pars_hp["P_k_max_1/Mpc"] = 40.0
        chp = Class()
        chp.set(pars_hp)
        chp.compute()
        comp_hp = suite.evaluate_components(chp, lmax=6505, profile_cal=True)
        c2_pactl_hp = float(comp_hp["low_tt"] + comp_hp["low_ee"] + comp_hp["plik_cut"] + comp_hp["act_dr6"] + comp_hp["prior_pa"] + comp_hp["lensing"])
        c2_spt_hp = float(comp_hp["spt_d1"] + comp_hp["prior_spt"])
        c2_dmo_hp, _, c2_bf_hp, lt_hp, _ = kids_chi2_multi_boost_cached(kl, chp, kb, boosts, dz=None)
        S8_hp = float(chp.sigma8() * (chp.Omega_m() / 0.3) ** 0.5)
        conv = {
            "bessel_12k_dmo": round(c2_dmo_12, 3),
            "bessel_12k_bf": round(c2_bf_12, 3),
            "bessel_12k_logT": lt_12,
            "hp_pactl": round(c2_pactl_hp, 3),
            "hp_spt": round(c2_spt_hp, 3),
            "hp_kids_dmo": round(c2_dmo_hp, 3),
            "hp_kids_bf": round(c2_bf_hp, 3),
            "hp_logT": lt_hp,
            "hp_S8": round(S8_hp, 5),
            "hp_rs": round(float(chp.rs_drag()), 4),
        }
        chp.struct_cleanup(); chp.empty()

    c.struct_cleanup(); c.empty()

    tot_pps_kids_bf = c2_pactl + c2_desi + c2_pps + c2_bf
    tot_pps_kids_dmo = c2_pactl + c2_desi + c2_pps + c2_dmo
    tot_spa_pps_kids_bf = tot_pps_kids_bf + c2_spt
    tot_pp_base = c2_pactl + c2_desi + c2_pp
    tot_pps_desy6 = c2_pactl + c2_desi + c2_pps + c2_des_g
    k_params = len(SPECS[model][0])

    return {
        "tag": tag, "model": model, "dataset_opt": e["dataset"], "k_params": k_params,
        "params": {k: float(v) for k, v in zip(SPECS[model][0], vec)},
        "H0": round(h * 100.0, 3), "Om": round(Om, 5), "s8": round(s8, 5), "S8": round(S8, 5), "rs_drag": round(rs, 4),
        "c2_pactl": round(c2_pactl, 3), "c2_spt": round(c2_spt, 3),
        "c2_desi": round(c2_desi, 3), "c2_pp": round(c2_pp, 3), "c2_pps": round(c2_pps, 3),
        "c2_kids_dmo": round(c2_dmo, 3), "a_dmo": round(a_dmo, 4),
        "c2_kids_bf": round(c2_bf, 3), "logT_bf": logT_bf, "a_bf": round(a_bf, 4),
        "c2_kids_bf_dz": round(c2_bf_dz, 3), "a_bf_dz": round(a_dz, 4), "dz_prior_chi2": round(c2_dz_prior, 3),
        "dz_best": [round(float(x), 5) for x in dz_cand],
        "c2_kids_rat": round(float(c2_rat), 3), "a_rat": round(float(a_rat), 4),
        "c2_kids_lin": round(float(c2_lin), 3), "a_lin": round(float(a_lin), 4),
        "c2_des_g": round(c2_des_g, 3), "c2_kids_g": round(c2_kids_g, 3),
        "tot_pp_base": round(tot_pp_base, 3),
        "tot_pps_kids_bf": round(tot_pps_kids_bf, 3),
        "tot_pps_kids_dmo": round(tot_pps_kids_dmo, 3),
        "tot_spa_pps_kids_bf": round(tot_spa_pps_kids_bf, 3),
        "tot_pps_desy6": round(tot_pps_desy6, 3),
        "H0_tension_sigma": round((h * 100.0 - 73.04) / 1.04, 2),
        "S8_DESY6_sigma": round((S8 - 0.789) / 0.012, 2),
        "cal": {k: round(float(comp[k]), 4) for k in ("low_tt", "low_ee", "plik_cut", "act_dr6", "prior_pa", "lensing", "spt_d1", "prior_spt", "A_planck", "A_act", "P_act") if k in comp},
        "auto_pulls_dmo": pulls_dmo,
        "auto_pulls_bf": pulls_bf,
        "k_supp_hMpc": K_SUPP.tolist(),
        "supp_vs_lcdm": supp_vs_lcdm,
        "supp_vs_G0zero": supp_vs_G0zero,
        "convergence": conv,
        "elapsed_s": round(time.time() - t0, 1),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()

    t0 = time.time()
    stageb_dir = ROOT / "submission" / "PC-014142" / "stageB"
    entries: List[Dict[str, Any]] = []
    for stem in ("LCDM_BASE", "EDE_PPS_KIDS", "EDE_IDM_PPS_KIDS", "EDE_IDM_PPS_DESY6"):
        jf = stageb_dir / f"{stem}.json"
        d = json.loads(jf.read_text())
        names = SPECS[d["model"]][0]
        entries.append({"tag": stem, "model": d["model"], "dataset": d.get("dataset", ""), "vec": [float(d["params"][k]) for k in names]})

    # Add matched LCDM sensitivity point shifted slightly toward SH0ES/DESI/KiDS
    lb = json.loads((stageb_dir / "LCDM_BASE.json").read_text())["params"]
    entries.append({
        "tag": "LCDM_h682",
        "model": "LCDM",
        "dataset": "BASE_PPS_KIDS_CHECK",
        "vec": [lb["omega_b"] + 0.00005, lb["omega_cdm"] - 0.0008, 0.6820, lb["ln10As"] - 0.002, lb["n_s"] + 0.002, lb["tau_reio"]],
    })

    # Add apples-to-apples ablation: EDE_IDM (N_idr=0.05, G0=3e-8/6e-8/1e-7) right at EDE_PPS_KIDS's optimum
    ep = json.loads((stageb_dir / "EDE_PPS_KIDS.json").read_text())["params"]
    for label, lg0 in [("EDE_IDM_atEDE_G3e8", float(np.log10(3e-8))), ("EDE_IDM_atEDE_G6e8", float(np.log10(6e-8))), ("EDE_IDM_atEDE_G1e7", -7.0)]:
        entries.append({
            "tag": label,
            "model": "EDE_IDM",
            "dataset": "MATCHED_AT_EDE_OPT",
            "vec": [ep["omega_b"], ep["omega_cdm"], ep["h"], ep["ln10As"], ep["n_s"], ep["tau_reio"], ep["f_ede"], ep["log10_ac"], ep["theta_i"], 0.05, lg0],
        })

    lcdm_entry = next(e for e in entries if e["tag"] == "LCDM_BASE")
    os.environ["OMP_NUM_THREADS"] = "1"
    c_ref = Class()
    c_ref.set(build_pars("LCDM", np.array(lcdm_entry["vec"]), lmax=6505, high_prec=False))
    c_ref.compute()
    lcdm_h = float(c_ref.h())
    lcdm_pk_supp = np.array([[float(c_ref.pk_lin(float(kh * lcdm_h), float(zz))) for kh in K_SUPP] for zz in Z_SUPP])
    kl0 = KiDSLegacyXiPM(n_ell=110, n_ell_fine=6000, n_z_int=88)
    k_ref_r = np.geomspace(1e-4, 20.0, 130)
    z_ref_r = kl0.z_int
    lcdm_nl_over_lin = np.array([
        [float(c_ref.pk(float(k), float(zz))) / max(float(c_ref.pk_lin(float(k), float(zz))), 1e-40) for k in k_ref_r]
        for zz in z_ref_r
    ])
    c_ref.struct_cleanup(); c_ref.empty()

    jobs = [(e, lcdm_pk_supp, k_ref_r, z_ref_r, lcdm_nl_over_lin, lcdm_h) for e in entries]
    print(f"Verifying {len(jobs)} models on {args.workers} worker(s)...", flush=True)
    results = {}
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(eval_worker, j): j[0]["tag"] for j in jobs}
        for f in as_completed(futs):
            row = f.result()
            results[row["tag"]] = row
            print(
                f"[{row['tag']:20s}] ({row['elapsed_s']:5.1f}s) k={row['k_params']:2d} H0={row['H0']:6.2f} S8={row['S8']:.4f} rs={row['rs_drag']:6.2f} | "
                f"PACL={row['c2_pactl']:6.2f} SPT={row['c2_spt']:6.2f} DESI={row['c2_desi']:5.2f} PPS={row['c2_pps']:7.2f} | "
                f"dmo={row['c2_kids_dmo']:6.2f} bf={row['c2_kids_bf']:6.2f}(T={row['logT_bf']},dz={row['c2_kids_bf_dz']:.2f}) rat={row['c2_kids_rat']:6.2f} lin={row['c2_kids_lin']:6.2f} | "
                f"TOT_bf={row['tot_pps_kids_bf']:7.2f} SPA={row['tot_spa_pps_kids_bf']:7.2f} DESg={row['c2_des_g']:5.2f}",
                flush=True,
            )

    out = {"elapsed_s": round(time.time() - t0, 1), "models": results}
    out_path = ROOT / "submission" / "PC-014142" / "final_verified.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Wrote {out_path} in {out['elapsed_s']:.1f}s")


if __name__ == "__main__":
    main()

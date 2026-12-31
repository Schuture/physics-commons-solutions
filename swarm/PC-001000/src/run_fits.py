#!/usr/bin/env python3
"""
Master experiment pipeline for PC-001000 (revised for non-redundant ratios and
matched halo-extent bounds H, H1 <= 25 kpc):
  - Primary fit dataset (283 pts, non-redundant spanning tree on {Be, B, C, N, O}
    from the single 7-yr AMS-02 2021 Phys. Rep. release + 17 published pre-AMS
    10Be/9Be points): AMS_BeC (67), AMS_BO (66), AMS_CO (67), AMS_NO (66),
    ALL_10Be9Be (17). Redundant ratios AMS_BC (67) and AMS_BeB (66) are
    evaluated as derived checks (not double-counted in fit chi2/dof/AIC/BIC).
  - Stage 1: Unified head-to-head fits of (S0), (S1), (S1_H13p5), (B_H2_30),
             (B_H2_40), (B_H2_14 geometry-limited), (B_D2eq1), (B_chis04),
             (A_selfgen), (A_selfgen_freen0), (C_*), and (BC_hybrid).
             All 1D fits polished natively at NE=480, n_z_quad=32.
  - Stage 2: Correlated systematic covariance matrix sensitivity (ell = 0.5, 1.0, 2.0 dec)
  - Stage 3: Cross-section profile likelihood (5 nuisances) + one-at-a-time
             systematic variations (EPOS 10Be, Tripathi inel, McMillan Sigma_H,
             phi +- 100 MV, gamma_inj = 2.15/2.35) for S1_break, B_eROSITA_H2_30,
             and B_eROSITA_H2_14
  - Stage 4: Prospective 10Be/9Be and 10Be/7Be exact Sherman-Morrison forecasts
             (HELIX, AMS-02 future, NextGen 50 GeV/n)
  - Stage 5: Numerical convergence tables (one refinement beyond production)
             + 1D-vs-2D uniform-slab cross-code benchmark

Supports --part {all, 1d_and_a, 2d, merge} for optional 2-core execution while
remaining completely deterministic and offline-reproducible on 1 core (default: all).
"""
import argparse
import json
import math
import os
import time
import numpy as np
from scipy.optimize import least_squares

from cr_data import (
    DATA_DIR, DEFAULT_SOURCE_ABUND, CrossSectionTable,
    load_benchmark_datasets, R_from_T, T_from_R, solar_modulate,
    beta_gamma_from_T, ELEM_KEYS, ISOTOPES, ISO_IDX,
)
from transport_solvers import (
    solve_two_zone_1d, solve_selfgen_profile, solve_nuclei_on_1d_profile,
    solve_giant_halo_2d, model_observables,
)

# Primary non-redundant spanning tree (150 transport pts + 133 abundance-anchor pts = 283 pts)
FIT_KEYS = ["AMS_BeC", "AMS_BO", "ALL_10Be9Be", "AMS_CO", "AMS_NO"]
TRANSPORT_KEYS = ["AMS_BeC", "AMS_BO", "ALL_10Be9Be"]
# Redundant AMS-02 ratios evaluated as derived consistency checks (NOT fitted)
DERIVED_KEYS = ["AMS_BC", "AMS_BeB", "AMS_BeO"]
# External out-of-sample experiments
OOS_KEYS = ["DAMPE_BC", "CALET_BC", "VOY1_BC"]
# Legacy 6-ratio set (416 pts, kept only for reconciliation diagnostics)
LEGACY_REDUNDANT_KEYS = ["AMS_BC", "AMS_BeC", "AMS_BeB", "AMS_BO", "ALL_10Be9Be", "AMS_CO", "AMS_NO"]

# Matched upper bound on inner confinement halo extent for both single-zone and two-zone models
H_MAX_KPC = 25.0

# Ferriere (2001) / Schroer (2026) baseline local disk H surface density:
# mu_ISM = 2.40 mg/cm^2 = 1.4 * Sigma_H -> Sigma_H = 8.21 Msun/pc^2
SIGMA_H_FERRIERE = 8.21
SIGMA_H_MCMILLAN_LOC = 12.44


def build_cov_inv(datasets, keys, corr_len_dec=None):
    """
    Build inverse covariance matrices per dataset.
    If corr_len_dec is None: diagonal total error (stat^2 + syst^2).
    Else: Cov_ij = delta_ij * stat_i^2 + syst_i * syst_j * exp(-|log10(E_i/E_j)| / corr_len_dec).
    """
    cov_invs = {}
    for k in keys:
        d = datasets[k]
        if corr_len_dec is None:
            cov_invs[k] = ("diag", 1.0 / (d["err_tot"] ** 2))
        else:
            logE = np.log10(d["E"])
            if k == "ALL_10Be9Be":
                n = len(logE)
                C = np.diag(d["stat"] ** 2)
                for i in range(n):
                    for j in range(n):
                        if d["subexp"][i] == d["subexp"][j]:
                            C[i, j] += d["syst"][i] * d["syst"][j] * math.exp(-abs(logE[i] - logE[j]) / corr_len_dec)
                if np.all(np.diag(C) == 0):
                    C = np.diag(d["err_tot"] ** 2)
            else:
                dist = np.abs(logE[:, None] - logE[None, :])
                C = np.diag(d["stat"] ** 2) + np.outer(d["syst"], d["syst"]) * np.exp(-dist / corr_len_dec)
            cov_invs[k] = ("full", np.linalg.inv(C))
    return cov_invs


def eval_chi2(preds, datasets, cov_invs, keys=FIT_KEYS):
    per = {}
    tot = 0.0
    for k in keys:
        r = preds[k] - datasets[k]["val"]
        mode, mat = cov_invs[k]
        val = float(np.sum(r * r * mat)) if mode == "diag" else float(r @ mat @ r)
        per[k] = {"chi2": val, "n": len(r), "chi2_per_n": val / len(r)}
        tot += val
    return tot, per


def make_src_abund(qC, qN):
    ab = dict(DEFAULT_SOURCE_ABUND)
    ab["12C"] = qC
    ab["14N"] = qN
    return ab


def _ensure_chol(cov_invs):
    """Precompute Cholesky factors once for full inverse covariance matrices."""
    out = {}
    for k, (mode, mat) in cov_invs.items():
        if mode == "diag":
            out[k] = ("sqrt", np.sqrt(mat))
        else:
            out[k] = ("cholT", np.linalg.cholesky(mat).T)
    return out


def _whitened_vec(preds, datasets, chol_invs, keys=FIT_KEYS):
    chunks = []
    for k in keys:
        r = preds[k] - datasets[k]["val"]
        mode, mat = chol_invs[k]
        chunks.append(r * mat if mode == "sqrt" else mat @ r)
    return np.concatenate(chunks)


def eval_model_curves(res, phi_MV=600.0):
    """Evaluate smooth energy/rigidity curves for Stage 4 forecasts and figures."""
    E_grid = np.geomspace(0.05, 100.0, 60)
    R_grid = np.geomspace(2.0, 2000.0, 60)
    T = res["T"]
    I0 = res["I0"]

    def iso_at_E(key, E, phi):
        _, _, Z, A, _, _, _ = ISOTOPES[ISO_IDX[key]]
        Jm = solar_modulate(T, I0[key], Z, A, phi)
        return np.exp(np.interp(np.log(E), np.log(T), np.log(np.maximum(Jm, 1e-300))))

    def el_R(el, phi):
        tot = np.zeros_like(R_grid)
        for key in ELEM_KEYS[el]:
            _, _, Z, A, _, _, _ = ISOTOPES[ISO_IDX[key]]
            Jm = solar_modulate(T, I0[key], Z, A, phi)
            Tp = T_from_R(R_grid, Z, A)
            bp, _ = beta_gamma_from_T(Tp)
            tot += (Z / A) * bp * np.exp(np.interp(np.log(Tp), np.log(T), np.log(np.maximum(Jm, 1e-300))))
        return tot

    return {
        "E_grid": E_grid,
        "R_grid": R_grid,
        "10Be9Be_LIS": iso_at_E("10Be", E_grid, 0.0) / iso_at_E("9Be", E_grid, 0.0),
        "10Be9Be_TOA": iso_at_E("10Be", E_grid, phi_MV) / iso_at_E("9Be", E_grid, phi_MV),
        "10Be7Be_TOA": iso_at_E("10Be", E_grid, phi_MV) / iso_at_E("7Be", E_grid, phi_MV),
        "10B11B_TOA": iso_at_E("10B", E_grid, phi_MV) / iso_at_E("11B", E_grid, phi_MV),
        "BeB_R": el_R("Be", 678.6) / el_R("B", 678.6),
    }


def fit_1d_model(name, xs, ds, cov_invs, mode, Sigma_H=SIGMA_H_FERRIERE,
                 xs_kwargs=None, phi_override=None, source_grammage=0.0,
                 H2_kpc=30.0, H_max_kpc=H_MAX_KPC, D2_fixed_ratio=None,
                 gamma_inj=2.25, keys=FIT_KEYS, transport_keys=TRANSPORT_KEYS,
                 extra_starts=None, NE_warm=240, NE_polish=480):
    """
    Fit 1D models (S0, S1, B, B_D2eq1) with matched inner-halo upper bound
    H_max_kpc (default 25.0 kpc; for two-zone models H1 <= min(H_max_kpc, H2_kpc - 0.5)).
    Uses multi-start TRF at NE_warm followed by exact NE_polish=480, n_z_quad=32 TRF polish.
    """
    if xs_kwargs is None:
        xs_kwargs = {}
    chol_invs = _ensure_chol(cov_invs)
    h1_hi = min(H_max_kpc, H2_kpc - 0.5) if mode in ("B", "B_D2eq1") else H_max_kpc

    def unpack(theta):
        if mode == "S0":
            D0, dl, H1, u1, qC, qN = 10**theta[0], theta[1], theta[2], theta[3], theta[4], theta[5]
            return dict(D0_1e28=D0, delta1=dl, R_ref_GV=10.0, H1_kpc=H1, u1_kms=u1,
                        D2_ratio=1.0, H2_kpc=H1, u2_kms=u1, gamma_inj=gamma_inj,
                        source_abund=make_src_abund(qC, qN))
        elif mode == "S1":
            D0, dl, H1, u1 = 10**theta[0], theta[1], theta[2], theta[3]
            Rb, dhi, qC, qN = 10**theta[4], theta[5], theta[6], theta[7]
            return dict(D0_1e28=D0, delta1=dl, R_ref_GV=10.0, H1_kpc=H1, u1_kms=u1,
                        D2_ratio=1.0, H2_kpc=H1, u2_kms=u1, R_break_GV=Rb, delta_hi=dhi,
                        gamma_inj=gamma_inj, source_abund=make_src_abund(qC, qN))
        elif mode == "B":
            D0, dl, H1, u1 = 10**theta[0], theta[1], theta[2], theta[3]
            u2, d2r, qC, qN = 10**theta[4], 10**theta[5], theta[6], theta[7]
            return dict(D0_1e28=D0, delta1=dl, R_ref_GV=10.0, H1_kpc=H1, u1_kms=u1,
                        D2_ratio=d2r, H2_kpc=H2_kpc, u2_kms=u2,
                        gamma_inj=gamma_inj, source_abund=make_src_abund(qC, qN))
        elif mode == "B_D2eq1":
            D0, dl, H1, u1 = 10**theta[0], theta[1], theta[2], theta[3]
            u2, qC, qN = 10**theta[4], theta[5], theta[6]
            return dict(D0_1e28=D0, delta1=dl, R_ref_GV=10.0, H1_kpc=H1, u1_kms=u1,
                        D2_ratio=1.0 if D2_fixed_ratio is None else D2_fixed_ratio,
                        H2_kpc=H2_kpc, u2_kms=u2,
                        gamma_inj=gamma_inj, source_abund=make_src_abund(qC, qN))
        raise ValueError(mode)

    h_lo, h_up = 0.8, h1_hi
    bounds_map = {
        "S0": [(0.1, 1.6), (0.25, 0.85), (h_lo, h_up), (0.0, 45.0), (0.4, 1.3), (0.01, 0.25)],
        "S1": [(0.1, 1.6), (0.25, 0.85), (h_lo, h_up), (0.0, 45.0), (1.7, 3.0), (0.10, 0.55), (0.4, 1.3), (0.01, 0.25)],
        "B":  [(0.1, 1.6), (0.30, 0.90), (h_lo, h_up), (0.0, 45.0), (1.7, 3.4), (-3.5, 0.5), (0.4, 1.3), (0.01, 0.25)],
        "B_D2eq1": [(0.1, 1.6), (0.30, 0.90), (h_lo, h_up), (0.0, 45.0), (1.7, 3.4), (0.4, 1.3), (0.01, 0.25)],
    }
    starts_map = {
        "S0": [
            [0.82, 0.50, min(5.0, h_up), 5.0, 0.80, 0.068],
            [1.25, 0.56, min(18.0, h_up), 12.0, 0.80, 0.065],
        ],
        "S1": [
            [0.80, 0.55, min(5.0, h_up), 5.0, 2.45, 0.30, 0.80, 0.068],
            [1.25, 0.72, min(20.0, h_up), 20.0, 2.05, 0.36, 0.80, 0.064],
            [1.05, 0.62, min(12.0, h_up), 14.0, 2.25, 0.33, 0.80, 0.065],
        ],
        "B": [
            [0.82, 0.65, min(5.0, h_up), 9.0, 2.60, -1.1, 0.80, 0.068],
            [1.25, 0.80, min(21.0, h_up), 20.0, 2.48, -1.7, 0.80, 0.064],
            [1.10, 0.78, min(13.0, h_up), 19.0, 2.52, -2.5, 0.80, 0.064],
        ],
        "B_D2eq1": [
            [0.80, 0.65, min(5.0, h_up), 5.0, 2.65, 0.80, 0.068],
            [1.25, 0.55, min(18.0, h_up), 10.0, 1.75, 0.80, 0.065],
        ],
    }
    if extra_starts:
        starts_map[mode] = list(starts_map[mode]) + list(extra_starts)
    bnds = bounds_map[mode]
    lo_b = np.array([b[0] for b in bnds])
    hi_b = np.array([b[1] for b in bnds])
    names_map = {
        "S0": ["log10_D0", "delta", "H_kpc", "u1_kms", "qC", "qN"],
        "S1": ["log10_D0", "delta", "H_kpc", "u1_kms", "log10_Rb_GV", "delta_hi", "qC", "qN"],
        "B":  ["log10_D0", "delta1", "H1_kpc", "u1_kms", "log10_u2_kms", "log10_D2_ratio", "qC", "qN"],
        "B_D2eq1": ["log10_D0", "delta1", "H1_kpc", "u1_kms", "log10_u2_kms", "qC", "qN"],
    }

    T_warm = np.geomspace(0.015, 5000.0, NE_warm)
    T_pol = np.geomspace(0.015, 5000.0, NE_polish)

    def make_rfn(T_g, nq):
        def rfn(theta):
            res = solve_two_zone_1d(
                xs, Sigma_H_Msun_pc2=Sigma_H, source_grammage_gcm2=source_grammage,
                xs_kwargs=xs_kwargs, T_grid=T_g, n_z_quad=nq, **unpack(theta)
            )
            preds = model_observables(res, {k: ds[k] for k in keys}, phi_override_MV=phi_override)
            return _whitened_vec(preds, ds, chol_invs, keys)
        return rfn

    rfn_warm = make_rfn(T_warm, 24)
    best_x, best_f = None, 1e18
    for x0 in starts_map[mode]:
        x0_c = np.clip(x0, lo_b + 1e-6, hi_b - 1e-6)
        r = least_squares(rfn_warm, x0_c, bounds=(lo_b, hi_b), method="trf",
                          x_scale="jac", diff_step=1e-3, max_nfev=110, ftol=1e-7, xtol=1e-7)
        val = float(np.sum(r.fun ** 2))
        if val < best_f:
            best_f, best_x = val, r.x

    # Final polish natively at NE_polish=480, n_z_quad=32
    r_pol = least_squares(make_rfn(T_pol, 32), np.clip(best_x, lo_b + 1e-6, hi_b - 1e-6),
                          bounds=(lo_b, hi_b), method="trf", x_scale="jac",
                          diff_step=1e-3, max_nfev=90, ftol=1e-7, xtol=1e-7)
    best_x = r_pol.x

    res_full = solve_two_zone_1d(
        xs, Sigma_H_Msun_pc2=Sigma_H, source_grammage_gcm2=source_grammage,
        xs_kwargs=xs_kwargs, T_grid=T_pol, n_z_quad=32, **unpack(best_x)
    )
    preds_all = model_observables(res_full, ds, phi_override_MV=phi_override)
    chi2_fit, per_fit = eval_chi2(preds_all, ds, cov_invs, keys)
    chi2_tr, _ = eval_chi2(preds_all, ds, cov_invs, transport_keys)
    der_cov = build_cov_inv(ds, DERIVED_KEYS, None)
    _, per_der = eval_chi2(preds_all, ds, der_cov, DERIVED_KEYS)
    oos_cov = build_cov_inv(ds, OOS_KEYS, None)
    _, per_oos = eval_chi2(preds_all, ds, oos_cov, OOS_KEYS)
    n_fit = sum(len(ds[k]["E"]) for k in keys)
    k_par = len(best_x)
    return {
        "name": name,
        "mode": mode,
        "H2_kpc": H2_kpc if mode in ("B", "B_D2eq1") else None,
        "H_max_kpc": h1_hi,
        "k_params": k_par,
        "n_fit": n_fit,
        "dof": n_fit - k_par,
        "params": {nm: float(val) for nm, val in zip(names_map[mode], best_x)},
        "chi2_total": chi2_fit,
        "chi2_transport": chi2_tr,
        "chi2_per_dof": chi2_fit / (n_fit - k_par),
        "AIC": chi2_fit + 2 * k_par,
        "BIC": chi2_fit + k_par * math.log(n_fit),
        "per_dataset": per_fit,
        "derived_checks": per_der,
        "oos": per_oos,
        "res": res_full,
        "preds": preds_all,
        "theta": best_x.tolist(),
    }


def fit_selfgen_model(name, xs, ds, cov_invs, Sigma_H=SIGMA_H_FERRIERE, xs_kwargs=None,
                      phi_override=None, free_n0=False, keys=FIT_KEYS, transport_keys=TRANSPORT_KEYS,
                      R_d_kpc=10.0, H_box_prod=70.0):
    """
    Fit Model (A): coupled nonlinear Evoli+2018 CR + Alfven-wave PDEs using the
    converged conservative-FV + BDF2 + 1D flux-tube (R_d_kpc) solver.
    NO ad-hoc diffusion break and NO free halo height H!
    """
    if xs_kwargs is None:
        xs_kwargs = {}
    chol_invs = _ensure_chol(cov_invs)
    T_coarse = np.geomspace(0.015, 5000.0, 120)
    T_opt = np.geomspace(0.015, 5000.0, 180)
    T_prod = np.geomspace(0.015, 5000.0, 240)
    if free_n0:
        bnds = [(0.5, 8.0), (0.3, 5.0), (-5.5, -1.5), (0.005, 0.35), (5.0, 300.0), (-2.5, 0.5), (0.4, 1.3), (0.01, 0.25)]
        pnames = ["B0_uG", "z_gas_kpc", "log10_xi_W", "eps_CR", "vA_max_kms", "log10_n0_cm3", "qC", "qN"]
    else:
        bnds = [(0.5, 8.0), (0.3, 5.0), (-5.5, -1.5), (0.005, 0.35), (5.0, 300.0), (0.4, 1.3), (0.01, 0.25)]
        pnames = ["B0_uG", "z_gas_kpc", "log10_xi_W", "eps_CR", "vA_max_kms", "qC", "qN"]
    lo_b = np.array([b[0] for b in bnds])
    hi_b = np.array([b[1] for b in bnds])

    def eval_one(theta, Nz=64, Nk=84, H_box=50.0, max_iter=100, tol=1e-5, T_grid=T_opt, include_adv=True):
        if free_n0:
            B0, zg, lxi, eps, vAm, ln0, qC, qN = theta
            n0 = 10 ** ln0
        else:
            B0, zg, lxi, eps, vAm, qC, qN = theta
            n0 = 0.02
        sg = solve_selfgen_profile(
            B0_uG=B0, n0_cm3=n0, z_gas_kpc=zg, vA_max_kms=vAm,
            l0_pc=10.0, xi_W=10**lxi, eps_CR=eps, alpha_inj=4.2,
            H_box_kpc=H_box, Nz=Nz, Nk=Nk, max_iter=max_iter, tol=tol,
            R_d_kpc=R_d_kpc,
        )
        res = solve_nuclei_on_1d_profile(
            xs, sg["z_kpc"], sg["R_GV"], sg["D_kpc2_Myr"], sg["vA_kpc_Myr"],
            Sigma_H_Msun_pc2=Sigma_H, xs_kwargs=xs_kwargs,
            source_abund=make_src_abund(qC, qN), T_grid=T_grid,
            include_advection=include_adv, R_d_kpc=sg["R_d_kpc"],
        )
        return sg, res

    # Multi-start coarse scan covering low/moderate/high B0, vA_max, wave-injection regimes
    best_x, best_f = None, 1e18
    cands = []
    for B0 in [2.5, 5.5, 7.5]:
        for vAm in [18.0, 55.0]:
            for lxi, eps in [(-3.3, 0.05), (-2.9, 0.22)]:
                if free_n0:
                    cands.append([B0, 0.50, lxi, eps, vAm, -1.7, 0.80, 0.066])
                else:
                    cands.append([B0, 0.50, lxi, eps, vAm, 0.80, 0.066])
    for x in cands:
        _, res = eval_one(x, Nz=48, Nk=64, H_box=50.0, max_iter=60, tol=2e-4, T_grid=T_coarse)
        preds = model_observables(res, {k: ds[k] for k in keys}, phi_override_MV=phi_override)
        tot, _ = eval_chi2(preds, ds, cov_invs, keys)
        if tot < best_f:
            best_f, best_x = tot, x

    def res_fn_opt(theta):
        _, res = eval_one(theta, Nz=64, Nk=84, H_box=50.0, max_iter=100, tol=1e-5, T_grid=T_opt)
        preds = model_observables(res, {k: ds[k] for k in keys}, phi_override_MV=phi_override)
        return _whitened_vec(preds, ds, chol_invs, keys)

    r_trf = least_squares(res_fn_opt, np.clip(best_x, lo_b + 1e-4, hi_b - 1e-4),
                          bounds=(lo_b, hi_b), method="trf", x_scale="jac",
                          diff_step=6e-3, max_nfev=45, ftol=1e-5, xtol=1e-4)
    best_x = np.clip(r_trf.x, lo_b, hi_b)

    # Native polish on exact production grid (Nz_in=72, Nk=96, NE=240, H_box=70, tol=1e-6)
    def res_fn_prod(theta):
        _, res = eval_one(theta, Nz=72, Nk=96, H_box=H_box_prod, max_iter=120, tol=1e-6, T_grid=T_prod)
        preds = model_observables(res, {k: ds[k] for k in keys}, phi_override_MV=phi_override)
        return _whitened_vec(preds, ds, chol_invs, keys)

    r_pol = least_squares(res_fn_prod, np.clip(best_x, lo_b + 1e-5, hi_b - 1e-5),
                          bounds=(lo_b, hi_b), method="trf", x_scale="jac",
                          diff_step=4e-3, max_nfev=18, ftol=1e-6, xtol=1e-4)
    best_x = np.clip(r_pol.x, lo_b, hi_b)

    sg_full, res_full = eval_one(best_x, Nz=72, Nk=96, H_box=H_box_prod, max_iter=120, tol=1e-6, T_grid=T_prod)
    preds_all = model_observables(res_full, ds, phi_override_MV=phi_override)
    chi2_fit, per_fit = eval_chi2(preds_all, ds, cov_invs, keys)
    chi2_tr, _ = eval_chi2(preds_all, ds, cov_invs, transport_keys)
    der_cov = build_cov_inv(ds, DERIVED_KEYS, None)
    _, per_der = eval_chi2(preds_all, ds, der_cov, DERIVED_KEYS)
    oos_cov = build_cov_inv(ds, OOS_KEYS, None)
    _, per_oos = eval_chi2(preds_all, ds, oos_cov, OOS_KEYS)
    n_fit = sum(len(ds[k]["E"]) for k in keys)
    k_par = len(best_x)
    diag_R = {}
    for Rv in [1.0, 10.0, 100.0, 300.0, 1000.0]:
        j = int(np.argmin(np.abs(sg_full["R_GV"] - Rv)))
        diag_R[f"{Rv:.0f}GV"] = {
            "D_min_cms2": float(np.min(sg_full["D_cms2"][:36, j])),
            "z_c_kpc": float(sg_full["z_c_kpc"][j]),
            "alpha_eff": float(sg_full["alpha_eff"][j]),
            "alpha_outer": float(sg_full["alpha_outer"][j]),
        }
    return {
        "name": name,
        "mode": "A_selfgen_freen0" if free_n0 else f"A_selfgen_Rd{int(R_d_kpc)}",
        "R_d_kpc": float(R_d_kpc),
        "H_box_kpc": float(H_box_prod),
        "k_params": k_par,
        "n_fit": n_fit,
        "dof": n_fit - k_par,
        "params": {nm: float(val) for nm, val in zip(pnames, best_x)},
        "emergent_halo": diag_R,
        "wave_solver_iters": sg_full["n_iter"],
        "wave_solver_rel_chg": sg_full["final_rel_chg"],
        "chi2_total": chi2_fit,
        "chi2_transport": chi2_tr,
        "chi2_per_dof": chi2_fit / (n_fit - k_par),
        "AIC": chi2_fit + 2 * k_par,
        "BIC": chi2_fit + k_par * math.log(n_fit),
        "per_dataset": per_fit,
        "derived_checks": per_der,
        "oos": per_oos,
        "res": res_full,
        "preds": preds_all,
        "theta": best_x.tolist(),
        "sg": sg_full,
    }


def fit_giant_2d_model(name, xs, ds, cov_invs, gas_template="mcmillan", cgm_mode="maller_bullock",
                       with_break=False, with_outflow=False, R_H=250.0, z_H=250.0,
                       xs_kwargs=None, phi_override=None, gamma_inj=2.25, seed_theta=None,
                       keys=FIT_KEYS, transport_keys=TRANSPORT_KEYS):
    """Fit 2D cylindrical giant CGM halo models (Li & Taylor 2026 + extensions)."""
    if xs_kwargs is None:
        xs_kwargs = {}
    chol_invs = _ensure_chol(cov_invs)
    T_opt = np.geomspace(0.015, 5000.0, 44)
    T_prod = np.geomspace(0.015, 5000.0, 58)

    if with_outflow:
        pnames = ["log10_D0_1GV", "delta", "R_d_kpc", "H1_kpc", "log10_u2_kms", "qC", "qN"]
        bnds = [(0.2, 1.8), (0.25, 0.85), (8.0, 32.0), (1.5, 14.0), (1.5, 3.3), (0.4, 1.3), (0.01, 0.25)]
    elif with_break:
        pnames = ["log10_D0_1GV", "delta", "R_d_kpc", "log10_Rb_GV", "delta_hi", "qC", "qN"]
        bnds = [(0.2, 1.8), (0.25, 0.85), (8.0, 32.0), (1.7, 3.0), (0.10, 0.55), (0.4, 1.3), (0.01, 0.25)]
    else:
        pnames = ["log10_D0_1GV", "delta", "R_d_kpc", "qC", "qN"]
        bnds = [(0.2, 1.8), (0.25, 0.85), (8.0, 32.0), (0.4, 1.3), (0.01, 0.25)]
    lo_b = np.array([b[0] for b in bnds])
    hi_b = np.array([b[1] for b in bnds])

    def unpack(th):
        kw = dict(D0_1e28=10**th[0], delta=th[1], R_ref_GV=1.0, R_d_kpc=th[2],
                  R_H_kpc=R_H, z_H_kpc=z_H, gas_template=gas_template, cgm_mode=cgm_mode,
                  gamma_inj=gamma_inj, source_abund=make_src_abund(th[-2], th[-1]))
        if with_outflow:
            kw["H1_kpc"] = th[3]
            kw["u2_kms"] = 10**th[4]
        elif with_break:
            kw["R_break_GV"] = 10**th[3]
            kw["delta_hi"] = th[4]
        return kw

    # Fast coarse scan on (log10_D0, delta) at (NR=24, Nz=24, NE=36)
    best_x0, best_f0 = None, 1e18
    for lD0 in [0.70, 0.95, 1.15]:
        for dl in [0.40, 0.50, 0.60]:
            if with_outflow:
                x = [lD0, dl, 18.0, 4.0, 2.0, 0.80, 0.065]
            elif with_break:
                x = [lD0, dl, 16.0, 2.50, 0.25, 0.80, 0.065]
            else:
                x = [lD0, dl, 16.0, 0.80, 0.065]
            res = solve_giant_halo_2d(xs, NR=24, Nz=24, T_grid=np.geomspace(0.015, 5000.0, 36), xs_kwargs=xs_kwargs, **unpack(x))
            preds = model_observables(res, {k: ds[k] for k in keys}, phi_override_MV=phi_override)
            tot, _ = eval_chi2(preds, ds, cov_invs, keys)
            if tot < best_f0:
                best_f0, best_x0 = tot, np.array(x, dtype=float)

    starts = [best_x0]
    if seed_theta is not None:
        starts.append(np.clip(seed_theta, lo_b + 1e-4, hi_b - 1e-4))
    if with_outflow:
        starts.append(np.clip([0.80, 0.57, 28.0, 2.0, 1.55, 0.80, 0.065], lo_b + 1e-4, hi_b - 1e-4))

    def res_fn(th):
        res = solve_giant_halo_2d(xs, NR=30, Nz=30, T_grid=T_opt, xs_kwargs=xs_kwargs, **unpack(th))
        preds = model_observables(res, {k: ds[k] for k in keys}, phi_override_MV=phi_override)
        return _whitened_vec(preds, ds, chol_invs, keys)

    best_x, best_f = None, 1e18
    for x0 in starts:
        r = least_squares(res_fn, np.clip(x0, lo_b + 1e-4, hi_b - 1e-4),
                          bounds=(lo_b, hi_b), method="trf", x_scale="jac",
                          diff_step=0.012, max_nfev=80, ftol=1e-5, xtol=1e-4)
        val = float(np.sum(r.fun ** 2))
        if val < best_f:
            best_f, best_x = val, np.clip(r.x, lo_b, hi_b)

    res_full = solve_giant_halo_2d(xs, NR=38, Nz=38, T_grid=T_prod, xs_kwargs=xs_kwargs, **unpack(best_x))
    preds_all = model_observables(res_full, ds, phi_override_MV=phi_override)
    chi2_fit, per_fit = eval_chi2(preds_all, ds, cov_invs, keys)
    chi2_tr, _ = eval_chi2(preds_all, ds, cov_invs, transport_keys)
    der_cov = build_cov_inv(ds, DERIVED_KEYS, None)
    _, per_der = eval_chi2(preds_all, ds, der_cov, DERIVED_KEYS)
    oos_cov = build_cov_inv(ds, OOS_KEYS, None)
    _, per_oos = eval_chi2(preds_all, ds, oos_cov, OOS_KEYS)
    n_fit = sum(len(ds[k]["E"]) for k in keys)
    k_par = len(best_x)
    return {
        "name": name,
        "mode": f"C_{gas_template}_{cgm_mode}" + ("_outflow" if with_outflow else ("_break" if with_break else "")),
        "k_params": k_par,
        "n_fit": n_fit,
        "dof": n_fit - k_par,
        "params": {nm: float(val) for nm, val in zip(pnames, best_x)},
        "chi2_total": chi2_fit,
        "chi2_transport": chi2_tr,
        "chi2_per_dof": chi2_fit / (n_fit - k_par),
        "AIC": chi2_fit + 2 * k_par,
        "BIC": chi2_fit + k_par * math.log(n_fit),
        "per_dataset": per_fit,
        "derived_checks": per_der,
        "oos": per_oos,
        "res": res_full,
        "preds": preds_all,
        "theta": best_x.tolist(),
    }


def profile_xs_nuisances(model_name, best_res, xs, ds, cov_invs, Sigma_H=SIGMA_H_FERRIERE, keys=FIT_KEYS):
    """
    5-parameter XS profile likelihood (frag_scale, frag_delta, be_scale, be10_scale, be9_scale)
    at NE=480, n_z_quad=32 with Gaussian priors (0.10, 0.03, 0.10, 0.15, 0.15).
    Respects matched halo extent H_max_kpc (25.0 for S1 and B_H2_30; 13.5 for B_H2_14).
    """
    mode = best_res["mode"]
    th0 = best_res["theta"]
    if mode not in ("S1", "B"):
        return {}
    H2_val = best_res.get("H2_kpc", 30.0) if mode == "B" else None
    h_hi = min(H_MAX_KPC, H2_val - 0.5) if mode == "B" else H_MAX_KPC
    priors = np.array([0.10, 0.03, 0.10, 0.15, 0.15])
    centers = np.array([1.0, 0.0, 1.0, 1.0, 1.0])
    T_grid = np.geomspace(0.015, 5000.0, 480)
    chol_invs = _ensure_chol(cov_invs)

    def unpack_phys(th):
        if mode == "S1":
            return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                        D2_ratio=1.0, H2_kpc=th[2], u2_kms=th[3], R_break_GV=10**th[4], delta_hi=th[5],
                        gamma_inj=2.25, source_abund=make_src_abund(th[6], th[7]))
        return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                    D2_ratio=10**th[5], H2_kpc=H2_val, u2_kms=10**th[4],
                    gamma_inj=2.25, source_abund=make_src_abund(th[6], th[7]))

    lo_p = np.array([0.1, 0.25, 0.8, 0.0, 1.7, -3.5 if mode == "B" else 0.05, 0.4, 0.01, 0.5, -0.15, 0.5, 0.5, 0.5])
    hi_p = np.array([1.6, 0.90, h_hi, 50.0, 3.4 if mode == "B" else 3.0, 0.5 if mode == "B" else 0.60, 1.3, 0.25, 1.7, 0.15, 1.7, 1.7, 1.7])

    def res_prof(x):
        th_p, nu = x[:8], x[8:]
        xsk = dict(frag_scale=nu[0], frag_delta=nu[1], be_scale=nu[2], be10_scale=nu[3], be9_scale=nu[4])
        res = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=Sigma_H, xs_kwargs=xsk, T_grid=T_grid, n_z_quad=32, **unpack_phys(th_p))
        preds = model_observables(res, {k: ds[k] for k in keys})
        r_data = _whitened_vec(preds, ds, chol_invs, keys)
        r_prior = (nu - centers) / priors
        return np.concatenate([r_data, r_prior])

    x_init = np.concatenate([th0, centers])
    r = least_squares(res_prof, np.clip(x_init, lo_p + 1e-5, hi_p - 1e-5), bounds=(lo_p, hi_p),
                      method="trf", x_scale="jac", diff_step=1e-3, max_nfev=220, ftol=1e-7, xtol=1e-6)
    nu_opt = r.x[8:]
    th_opt = r.x[:8]
    xsk_opt = dict(frag_scale=float(nu_opt[0]), frag_delta=float(nu_opt[1]), be_scale=float(nu_opt[2]),
                   be10_scale=float(nu_opt[3]), be9_scale=float(nu_opt[4]))
    res_p = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=Sigma_H, xs_kwargs=xsk_opt, T_grid=T_grid, n_z_quad=32, **unpack_phys(th_opt))
    preds_p = model_observables(res_p, {k: ds[k] for k in keys})
    chi2_data, per_p = eval_chi2(preds_p, ds, cov_invs, keys)
    chi2_prior = float(np.sum(((nu_opt - centers) / priors) ** 2))
    return {
        "profile_chi2_data": chi2_data,
        "profile_chi2_prior": chi2_prior,
        "profile_chi2_total": chi2_data + chi2_prior,
        "nuisances_opt": xsk_opt,
        "H_kpc_shifted": float(th_opt[2]),
        "D0_1e28_shifted": float(10 ** th_opt[0]),
        "delta_shifted": float(th_opt[1]),
        "u1_kms_shifted": float(th_opt[3]),
        "u2_or_Rb_shifted": float(10 ** th_opt[4]),
        "per_dataset": per_p,
    }


def compute_stage4_from_npz(npz_path=None):
    """
    Exact Sherman-Morrison XS-marginalized 10Be/9Be and 10Be/7Be forecasts from model_curves.npz.
    Includes BOTH matched-extent B_eROSITA_H2_30 (primary) and geometry-limited B_eROSITA_H2_14.
    """
    if npz_path is None:
        npz_path = os.path.join(DATA_DIR, "model_curves.npz")
    cv = np.load(npz_path)
    E_grid = cv["E_grid"]
    model_names = ["S1_break", "A_selfgen", "B_eROSITA_H2_30", "B_eROSITA_H2_14", "C_McM_CGM_br", "BC_hybrid"]
    model_names = [nm for nm in model_names if f"{nm}__10Be9Be_TOA" in cv]
    curves_10_9 = {nm: cv[f"{nm}__10Be9Be_TOA"] for nm in model_names}
    curves_10_7 = {nm: cv[f"{nm}__10Be7Be_TOA"] for nm in model_names}

    surveys = {
        "HELIX_5pct":   (np.geomspace(0.2, 3.0, 8), 0.05),
        "HELIX_3pct":   (np.geomspace(0.2, 3.0, 8), 0.03),
        "AMS02_5pct":   (np.geomspace(0.4, 12.0, 12), 0.05),
        "AMS02_3pct":   (np.geomspace(0.4, 12.0, 12), 0.03),
        "AMS02_1.5pct": (np.geomspace(0.4, 12.0, 12), 0.015),
        "NextGen_50GeVn_3pct":   (np.geomspace(0.4, 50.0, 15), 0.03),
        "NextGen_50GeVn_1.5pct": (np.geomspace(0.4, 50.0, 15), 0.015),
    }
    pair_keys = [
        ("B_eROSITA_H2_30", "C_McM_CGM_br"),
        ("B_eROSITA_H2_30", "A_selfgen"),
        ("A_selfgen", "C_McM_CGM_br"),
        ("B_eROSITA_H2_30", "S1_break"),
        ("S1_break", "C_McM_CGM_br"),
        ("B_eROSITA_H2_30", "BC_hybrid"),
        ("B_eROSITA_H2_14", "S1_break"),
        ("B_eROSITA_H2_14", "C_McM_CGM_br"),
        ("B_eROSITA_H2_14", "A_selfgen"),
        ("B_eROSITA_H2_30", "B_eROSITA_H2_14"),
    ]

    def calc_table(curves):
        tab = {}
        for m1, m2 in pair_keys:
            if m1 not in curves or m2 not in curves:
                continue
            pk = f"{m1}_vs_{m2}"
            tab[pk] = {}
            for sname, (Es, rel_err) in surveys.items():
                r1 = np.interp(Es, E_grid, curves[m1])
                r2 = np.interp(Es, E_grid, curves[m2])
                diff = np.log(r2 / r1)
                w = np.full_like(Es, 1.0 / (rel_err ** 2))
                sw = float(np.sum(w))
                sd = float(np.sum(w * diff))
                raw = float(np.sum(w * diff * diff))
                row = {"sigXS_0pct": raw}
                for sxs in [0.05, 0.10, 0.20]:
                    val = raw - (sxs**2 * sd * sd) / (1.0 + sxs**2 * sw)
                    assert val >= -1e-10, f"Negative {pk} {sname} {sxs}: {val}"
                    row[f"sigXS_{int(sxs*100)}pct"] = max(val, 0.0)
                row["sigXS_inf_shape_only"] = max(raw - (sd * sd) / sw, 0.0)
                tab[pk][sname] = row
        return tab

    def calc_shapes(curves):
        sr = {}
        for nm, c in curves.items():
            v05, v2, v10, v40 = [float(np.interp(e, E_grid, c)) for e in (0.5, 2.0, 10.0, 40.0)]
            sr[nm] = {
                "val_0p5": v05, "val_2": v2, "val_10": v10, "val_40": v40,
                "slope_10_over_0p5": v10 / v05,
                "slope_40_over_2": v40 / v2,
            }
        return sr

    return {
        "shape_ratios": calc_shapes(curves_10_9),
        "shape_ratios_10Be7Be": calc_shapes(curves_10_7),
        "delta_chi2_10Be9Be": calc_table(curves_10_9),
        "delta_chi2_10Be7Be": calc_table(curves_10_7),
    }


def summarize_model(m):
    return {k: v for k, v in m.items() if k not in ("res", "preds", "sg")}


def run_part_1d_and_a(xs, ds):
    t0 = time.time()
    cov_diag = build_cov_inv(ds, FIT_KEYS, corr_len_dec=None)
    der_cov = build_cov_inv(ds, DERIVED_KEYS, None)
    models = {}
    out = {}

    print("=== Stage 1 (1D + Model A) on non-redundant 283-pt set, matched H,H1 <= 25 kpc ===")
    specs_1d = [
        ("S0_unbroken",           "S0",      {"H_max_kpc": H_MAX_KPC}),
        ("S1_break",              "S1",      {"H_max_kpc": H_MAX_KPC}),
        ("S1_break_H13p5",        "S1",      {"H_max_kpc": 13.5}),
        ("B_eROSITA_H2_30",       "B",       {"H2_kpc": 30.0, "H_max_kpc": H_MAX_KPC}),
        ("B_eROSITA_H2_40",       "B",       {"H2_kpc": 40.0, "H_max_kpc": H_MAX_KPC}),
        ("B_eROSITA_H2_14",       "B",       {"H2_kpc": 14.0, "H_max_kpc": H_MAX_KPC}),
        ("B_eROSITA_D2eq1",       "B_D2eq1", {"H2_kpc": 30.0, "H_max_kpc": H_MAX_KPC}),
        ("B_eROSITA_D2eq1_H2_14", "B_D2eq1", {"H2_kpc": 14.0, "H_max_kpc": H_MAX_KPC}),
        ("B_eROSITA_chis04",      "B",       {"H2_kpc": 30.0, "H_max_kpc": H_MAX_KPC, "source_grammage": 0.4}),
        ("B_eROSITA_chis04_H2_14","B",       {"H2_kpc": 14.0, "H_max_kpc": H_MAX_KPC, "source_grammage": 0.4}),
    ]
    for name, mode, extra in specs_1d:
        m = fit_1d_model(name, xs, ds, cov_diag, mode, **extra)
        models[name] = m
        hval = m["params"].get("H_kpc", m["params"].get("H1_kpc"))
        print(f"  {name:24s}: chi2={m['chi2_total']:6.1f}/{m['dof']} (red={m['chi2_per_dof']:.2f}), tr={m['chi2_transport']:5.1f}, AIC={m['AIC']:6.1f}, H={hval:5.2f}, 10Be={m['per_dataset']['ALL_10Be9Be']['chi2']:.1f} | der(BC={m['derived_checks']['AMS_BC']['chi2']:.1f}, BeB={m['derived_checks']['AMS_BeB']['chi2']:.1f})")

    # Schroer (2026) raw published parameters (H1=5, H2=14, u1=9, u2=360, D0=6.6, delta=0.7)
    r_pub = solve_two_zone_1d(xs, D0_1e28=6.6, delta1=0.70, R_ref_GV=10.0, H1_kpc=5.0, u1_kms=9.0,
                              D2_ratio=1.0 / 13.0, H2_kpc=14.0, u2_kms=360.0, gamma_inj=2.25,
                              Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, T_grid=np.geomspace(0.015, 5000.0, 480), n_z_quad=32)
    p_pub = model_observables(r_pub, ds)
    c_pub, per_pub = eval_chi2(p_pub, ds, cov_diag, FIT_KEYS)
    _, der_pub = eval_chi2(p_pub, ds, der_cov, DERIVED_KEYS)
    out["B_schroer2026_published_fixed"] = {"chi2_total": c_pub, "per_dataset": per_pub, "derived_checks": der_pub}
    print(f"  {'B_pub_fixed':24s}: chi2={c_pub:6.1f}/283, 10Be={per_pub['ALL_10Be9Be']['chi2']:.1f} | der(BC={der_pub['AMS_BC']['chi2']:.1f}, BeB={der_pub['AMS_BeB']['chi2']:.1f})")

    print("\n  Fitting Model (A) converged Evoli+2018 coupled nonlinear self-generated PDE (flux-tube Rd=10 kpc + Rd=20 kpc check)...")
    for nm, fn0, rdk in [("A_selfgen", False, 10.0), ("A_selfgen_freen0", True, 10.0), ("A_selfgen_Rd20", False, 20.0)]:
        mA = fit_selfgen_model(nm, xs, ds, cov_diag, free_n0=fn0, R_d_kpc=rdk, H_box_prod=70.0)
        models[nm] = mA
        print(f"  {nm:24s}: chi2={mA['chi2_total']:6.1f}/{mA['dof']} (red={mA['chi2_per_dof']:.2f}), tr={mA['chi2_transport']:5.1f}, AIC={mA['AIC']:6.1f}, 10Be={mA['per_dataset']['ALL_10Be9Be']['chi2']:.1f} | der(BC={mA['derived_checks']['AMS_BC']['chi2']:.1f}, BeB={mA['derived_checks']['AMS_BeB']['chi2']:.1f})")

    out["stage1_1d_a"] = {k: summarize_model(v) for k, v in models.items()}

    # Stage 2 correlated covariance (1D refits + Model A eval)
    print("\n=== Stage 2 (1D refits + Model A eval) under correlated systematics ===")
    corr_1d = {}
    for ell in [0.5, 1.0, 2.0]:
        cov_c = build_cov_inv(ds, FIT_KEYS, corr_len_dec=ell)
        row = {}
        for nm, md, extra in [
            ("S0_unbroken", "S0", {"H_max_kpc": H_MAX_KPC}),
            ("S1_break", "S1", {"H_max_kpc": H_MAX_KPC}),
            ("B_eROSITA_H2_30", "B", {"H2_kpc": 30.0, "H_max_kpc": H_MAX_KPC}),
            ("B_eROSITA_H2_14", "B", {"H2_kpc": 14.0, "H_max_kpc": H_MAX_KPC}),
        ]:
            mc = fit_1d_model(f"{nm}_corr{ell}", xs, ds, cov_c, md, extra_starts=[models[nm]["theta"]], **extra)
            row[nm] = {
                "chi2_total": mc["chi2_total"], "AIC": mc["AIC"], "params": mc["params"],
                "per_BeC": mc["per_dataset"]["AMS_BeC"]["chi2"],
                "per_BO": mc["per_dataset"]["AMS_BO"]["chi2"],
                "per_10Be9Be": mc["per_dataset"]["ALL_10Be9Be"]["chi2"],
            }
        ctA, ptA = eval_chi2(models["A_selfgen"]["preds"], ds, cov_c, FIT_KEYS)
        row["A_selfgen_eval"] = {
            "chi2_total": ctA, "AIC": ctA + 2 * models["A_selfgen"]["k_params"],
            "per_BeC": ptA["AMS_BeC"]["chi2"], "per_BO": ptA["AMS_BO"]["chi2"],
            "per_10Be9Be": ptA["ALL_10Be9Be"]["chi2"],
        }
        corr_1d[f"ell_{ell}_dec"] = row
        print(f"  ell={ell}: S0={row['S0_unbroken']['chi2_total']:.1f}, S1={row['S1_break']['chi2_total']:.1f} (H={row['S1_break']['params']['H_kpc']:.1f}), B_H2_30={row['B_eROSITA_H2_30']['chi2_total']:.1f} (H1={row['B_eROSITA_H2_30']['params']['H1_kpc']:.1f}), B_H2_14={row['B_eROSITA_H2_14']['chi2_total']:.1f}, A_eval={row['A_selfgen_eval']['chi2_total']:.1f}")
    out["stage2_1d_a"] = corr_1d

    # Stage 3 nuisance tests (S1_break, B_eROSITA_H2_30, B_eROSITA_H2_14)
    print("\n=== Stage 3: XS profiling + one-at-a-time systematic variations ===")
    nuis = {}
    for nm in ["S1_break", "B_eROSITA_H2_30", "B_eROSITA_H2_14"]:
        nuis[f"{nm}_profile_XS"] = profile_xs_nuisances(nm, models[nm], xs, ds, cov_diag)
        p = nuis[f"{nm}_profile_XS"]
        print(f"  {nm:16s} XS prof: data={p['profile_chi2_data']:.1f}, prior={p['profile_chi2_prior']:.1f}, tot={p['profile_chi2_total']:.1f}, H={p['H_kpc_shifted']:.2f}, nu={ {k:round(v,3) for k,v in p['nuisances_opt'].items()} }")

    xs_trip = CrossSectionTable(f_He=0.10, inel_model="tripathi")
    for label, xso, sigH, xsk, phio, ginj in [
        ("EPOS_10Be_shift", xs, SIGMA_H_FERRIERE, {"be10_epos_shift": 1.0}, None, 2.25),
        ("Tripathi_inel",   xs_trip, SIGMA_H_FERRIERE, {}, None, 2.25),
        ("McMillan_SigmaH", xs, SIGMA_H_MCMILLAN_LOC, {}, None, 2.25),
        ("phi_minus_100MV", xs, SIGMA_H_FERRIERE, {}, 536.6, 2.25),
        ("phi_plus_100MV",  xs, SIGMA_H_FERRIERE, {}, 736.6, 2.25),
        ("gamma_inj_2.15",  xs, SIGMA_H_FERRIERE, {}, None, 2.15),
        ("gamma_inj_2.35",  xs, SIGMA_H_FERRIERE, {}, None, 2.35),
    ]:
        row = {}
        for nm, md, extra in [
            ("S1_break", "S1", {"H_max_kpc": H_MAX_KPC}),
            ("B_eROSITA_H2_30", "B", {"H2_kpc": 30.0, "H_max_kpc": H_MAX_KPC}),
            ("B_eROSITA_H2_14", "B", {"H2_kpc": 14.0, "H_max_kpc": H_MAX_KPC}),
        ]:
            ms = fit_1d_model(f"{nm}_{label}", xso, ds, cov_diag, md, Sigma_H=sigH,
                              xs_kwargs=xsk, phi_override=phio, gamma_inj=ginj,
                              extra_starts=[models[nm]["theta"]], **extra)
            row[nm] = {"chi2_total": ms["chi2_total"], "AIC": ms["AIC"], "params": ms["params"],
                       "per_10Be9Be": ms["per_dataset"]["ALL_10Be9Be"]["chi2"]}
        nuis[label] = row
        print(f"  {label:16s}: S1={row['S1_break']['chi2_total']:.1f}, B30={row['B_eROSITA_H2_30']['chi2_total']:.1f}, B14={row['B_eROSITA_H2_14']['chi2_total']:.1f}")
    out["stage3_nuisance_tests"] = nuis

    # Stage 5 convergence for 1D B_eROSITA_H2_30 and Model A
    print("\n=== Stage 5 convergence (1D B_H2_30 + Model A) ===")
    thB = models["B_eROSITA_H2_30"]["theta"]
    b_list, refB = [], None
    for NE, nq in [(960, 48), (480, 32), (240, 24), (120, 24)]:
        rb = solve_two_zone_1d(xs, D0_1e28=10**thB[0], delta1=thB[1], R_ref_GV=10.0, H1_kpc=thB[2], u1_kms=thB[3],
                               D2_ratio=10**thB[5], H2_kpc=30.0, u2_kms=10**thB[4], gamma_inj=2.25,
                               Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=make_src_abund(thB[6], thB[7]),
                               T_grid=np.geomspace(0.015, 5000.0, NE), n_z_quad=nq)
        pb = model_observables(rb, {k: ds[k] for k in ["AMS_BO", "AMS_BeC", "AMS_BC", "AMS_BeB", "ALL_10Be9Be"]})
        if refB is None:
            refB = pb
        b_list.append({
            "NE": NE, "n_z_quad": nq,
            "max_rel_BO": float(np.max(np.abs(pb["AMS_BO"] - refB["AMS_BO"]) / refB["AMS_BO"])),
            "max_rel_BeC": float(np.max(np.abs(pb["AMS_BeC"] - refB["AMS_BeC"]) / refB["AMS_BeC"])),
            "max_rel_BC": float(np.max(np.abs(pb["AMS_BC"] - refB["AMS_BC"]) / refB["AMS_BC"])),
            "max_rel_BeB": float(np.max(np.abs(pb["AMS_BeB"] - refB["AMS_BeB"]) / refB["AMS_BeB"])),
            "max_rel_10Be9Be": float(np.max(np.abs(pb["ALL_10Be9Be"] - refB["ALL_10Be9Be"]) / refB["ALL_10Be9Be"])),
        })
    print("  1D B_H2_30:", b_list)

    thA = models["A_selfgen"]["theta"]
    def run_A_conv(Nz, Nk, Hb, tol, NE=240, R_d=10.0):
        sg = solve_selfgen_profile(B0_uG=thA[0], n0_cm3=0.02, z_gas_kpc=thA[1], vA_max_kms=thA[4],
                                   l0_pc=10.0, xi_W=10**thA[2], eps_CR=thA[3], alpha_inj=4.2,
                                   H_box_kpc=Hb, Nz=Nz, Nk=Nk, max_iter=150, tol=tol, R_d_kpc=R_d)
        r = solve_nuclei_on_1d_profile(xs, sg["z_kpc"], sg["R_GV"], sg["D_kpc2_Myr"], sg["vA_kpc_Myr"],
                                       Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=make_src_abund(thA[5], thA[6]),
                                       T_grid=np.geomspace(0.015, 5000.0, NE), R_d_kpc=sg["R_d_kpc"])
        p_all = model_observables(r, ds)
        chi2_a, _ = eval_chi2(p_all, ds, cov_diag, FIT_KEYS)
        cv_a = eval_model_curves(r)
        r_shape = float(np.interp(10.0, cv_a["E_grid"], cv_a["10Be9Be_TOA"]) / np.interp(0.5, cv_a["E_grid"], cv_a["10Be9Be_TOA"]))
        p = {k: p_all[k] for k in ["AMS_BO", "AMS_BeC", "AMS_BC", "AMS_BeB", "ALL_10Be9Be"]}
        return p, sg["n_iter"], sg["final_rel_chg"], chi2_a, r_shape

    refAg, _, _, _, _ = run_A_conv(108, 144, 70.0, 1e-7, NE=480, R_d=10.0)
    a_grid = []
    for Nz, Nk, tol, NE in [(108, 144, 1e-7, 480), (72, 96, 1e-6, 240), (48, 64, 1e-4, 120)]:
        p, it, rc, c2, rsh = run_A_conv(Nz, Nk, 70.0, tol, NE=NE, R_d=10.0)
        a_grid.append({"Nz_inner": Nz, "Nk": Nk, "NE": NE, "H_box_kpc": 70.0, "tol": tol, "iters": it, "final_rel_chg": rc,
                       "chi2_total": c2, "r_10_over_0p5": rsh,
                       "max_rel_BO": float(np.max(np.abs(p["AMS_BO"]-refAg["AMS_BO"])/refAg["AMS_BO"])),
                       "max_rel_BeC": float(np.max(np.abs(p["AMS_BeC"]-refAg["AMS_BeC"])/refAg["AMS_BeC"])),
                       "max_rel_BC": float(np.max(np.abs(p["AMS_BC"]-refAg["AMS_BC"])/refAg["AMS_BC"])),
                       "max_rel_BeB": float(np.max(np.abs(p["AMS_BeB"]-refAg["AMS_BeB"])/refAg["AMS_BeB"])),
                       "max_rel_10Be9Be": float(np.max(np.abs(p["ALL_10Be9Be"]-refAg["ALL_10Be9Be"])/refAg["ALL_10Be9Be"]))})
    refAb, _, _, _, _ = run_A_conv(72, 96, 120.0, 1e-6, NE=240, R_d=10.0)
    a_box = []
    for Hb in [120.0, 70.0, 45.0, 25.0]:
        p, it, rc, c2, rsh = run_A_conv(72, 96, Hb, 1e-6, NE=240, R_d=10.0)
        a_box.append({"Nz_inner": 72, "Nk": 96, "NE": 240, "H_box_kpc": Hb, "iters": it, "final_rel_chg": rc,
                      "chi2_total": c2, "r_10_over_0p5": rsh,
                      "max_rel_BO": float(np.max(np.abs(p["AMS_BO"]-refAb["AMS_BO"])/refAb["AMS_BO"])),
                      "max_rel_BeC": float(np.max(np.abs(p["AMS_BeC"]-refAb["AMS_BeC"])/refAb["AMS_BeC"])),
                      "max_rel_BC": float(np.max(np.abs(p["AMS_BC"]-refAb["AMS_BC"])/refAb["AMS_BC"])),
                      "max_rel_BeB": float(np.max(np.abs(p["AMS_BeB"]-refAb["AMS_BeB"])/refAb["AMS_BeB"])),
                      "max_rel_10Be9Be": float(np.max(np.abs(p["ALL_10Be9Be"]-refAb["ALL_10Be9Be"])/refAb["ALL_10Be9Be"]))})
    refAp, _, _, _, _ = run_A_conv(72, 96, 120.0, 1e-6, NE=240, R_d=None)
    a_planar = []
    for Hb in [120.0, 70.0, 45.0, 25.0]:
        p, it, rc, c2, rsh = run_A_conv(72, 96, Hb, 1e-6, NE=240, R_d=None)
        a_planar.append({"H_box_kpc": Hb, "chi2_total": c2, "r_10_over_0p5": rsh,
                         "max_rel_BO_vs_120": float(np.max(np.abs(p["AMS_BO"]-refAp["AMS_BO"])/refAp["AMS_BO"]))})
    out["stage5_1d_a"] = {"model_B_1D": b_list, "model_A_grid_H70": a_grid, "model_A_box_N72": a_box, "model_A_planar_box_diagnostic": a_planar}

    # Curves for 1D + Model A
    curves = {}
    for nm in ["S1_break", "B_eROSITA_H2_30", "B_eROSITA_H2_14", "A_selfgen", "A_selfgen_Rd20"]:
        c = eval_model_curves(models[nm]["res"])
        curves["E_grid"] = c["E_grid"]
        curves["R_grid"] = c["R_grid"]
        for ck in ("10Be9Be_LIS", "10Be9Be_TOA", "10Be7Be_TOA", "10B11B_TOA", "BeB_R"):
            curves[f"{nm}__{ck}"] = c[ck]
    out["runtime_1d_a_s"] = time.time() - t0
    return out, curves


def run_part_2d(xs, ds):
    t0 = time.time()
    cov_diag = build_cov_inv(ds, FIT_KEYS, corr_len_dec=None)
    models = {}
    out = {}

    print("=== Stage 1 (2D Giant CGM + BC_hybrid) on non-redundant 283-pt set ===")
    m_unbr = fit_giant_2d_model("C_McM_CGM_unbr", xs, ds, cov_diag, gas_template="mcmillan",
                                cgm_mode="maller_bullock", with_break=False, with_outflow=False)
    models["C_McM_CGM_unbr"] = m_unbr
    print(f"  {'C_McM_CGM_unbr':20s}: chi2={m_unbr['chi2_total']:6.1f}/{m_unbr['dof']} (red={m_unbr['chi2_per_dof']:.2f}), tr={m_unbr['chi2_transport']:5.1f}, 10Be={m_unbr['per_dataset']['ALL_10Be9Be']['chi2']:.1f}")
    th_u = m_unbr["theta"]
    seed_br = [th_u[0], th_u[1], th_u[2], 2.55, max(0.10, th_u[1] - 0.20), th_u[3], th_u[4]]
    seed_bc = [th_u[0], th_u[1], th_u[2], 3.0, 1.8, th_u[3], th_u[4]]
    for name, gt, cgm, br, outf, sd in [
        ("C_McM_CGM_br",   "mcmillan",  "maller_bullock", True,  False, seed_br),
        ("C_Nak_CGM_br",   "nakanishi", "maller_bullock", True,  False, None),
        ("C_McM_eROS_br",  "mcmillan",  "erosita_beta",   True,  False, seed_br),
        ("C_McM_noCGM_br", "mcmillan",  "none",           True,  False, None),
        ("BC_hybrid",      "mcmillan",  "maller_bullock", False, True,  seed_bc),
    ]:
        m = fit_giant_2d_model(name, xs, ds, cov_diag, gas_template=gt, cgm_mode=cgm,
                               with_break=br, with_outflow=outf, seed_theta=sd)
        models[name] = m
        print(f"  {name:20s}: chi2={m['chi2_total']:6.1f}/{m['dof']} (red={m['chi2_per_dof']:.2f}), tr={m['chi2_transport']:5.1f}, 10Be={m['per_dataset']['ALL_10Be9Be']['chi2']:.1f} | der(BC={m['derived_checks']['AMS_BC']['chi2']:.1f}, BeB={m['derived_checks']['AMS_BeB']['chi2']:.1f})")
    out["stage1_2d"] = {k: summarize_model(v) for k, v in models.items()}

    # Stage 2 correlated cov (eval at ell=0.5, 1.0, 2.0 + refit C_McM_CGM_br at ell=1.0)
    print("\n=== Stage 2 (2D evals + ell=1.0 refit) ===")
    corr_2d = {}
    for ell in [0.5, 1.0, 2.0]:
        cov_c = build_cov_inv(ds, FIT_KEYS, corr_len_dec=ell)
        row = {}
        for nm in ["C_McM_CGM_br", "BC_hybrid"]:
            ct, pt = eval_chi2(models[nm]["preds"], ds, cov_c, FIT_KEYS)
            row[nm + "_eval"] = {
                "chi2_total": ct, "AIC": ct + 2 * models[nm]["k_params"],
                "per_BeC": pt["AMS_BeC"]["chi2"], "per_BO": pt["AMS_BO"]["chi2"],
                "per_10Be9Be": pt["ALL_10Be9Be"]["chi2"],
            }
        if ell == 1.0:
            mc_c = fit_giant_2d_model("C_McM_CGM_br_corr1", xs, ds, cov_c, gas_template="mcmillan",
                                      cgm_mode="maller_bullock", with_break=True, seed_theta=models["C_McM_CGM_br"]["theta"])
            row["C_McM_CGM_br_refit"] = {
                "chi2_total": mc_c["chi2_total"], "AIC": mc_c["AIC"], "params": mc_c["params"],
                "per_BeC": mc_c["per_dataset"]["AMS_BeC"]["chi2"], "per_BO": mc_c["per_dataset"]["AMS_BO"]["chi2"],
                "per_10Be9Be": mc_c["per_dataset"]["ALL_10Be9Be"]["chi2"],
            }
        corr_2d[f"ell_{ell}_dec"] = row
        print(f"  ell={ell}: C_eval={row['C_McM_CGM_br_eval']['chi2_total']:.1f}, BC_eval={row['BC_hybrid_eval']['chi2_total']:.1f}")
    out["stage2_2d"] = corr_2d

    # Stage 5 convergence for 2D C_McM_CGM_br + cross-code 1D vs 2D uniform_slab
    print("\n=== Stage 5 convergence (2D C + cross-code 1D vs 2D) ===")
    thC = models["C_McM_CGM_br"]["theta"]
    kwC = dict(D0_1e28=10**thC[0], delta=thC[1], R_ref_GV=1.0, R_d_kpc=thC[2],
               R_break_GV=10**thC[3], delta_hi=thC[4], gas_template="mcmillan",
               cgm_mode="maller_bullock", gamma_inj=2.25, source_abund=make_src_abund(thC[5], thC[6]))
    c_list, refs_C = [], None
    for NR, Nz, NE, RH in [(50, 50, 76, 400.0), (38, 38, 58, 250.0), (30, 30, 44, 250.0), (26, 26, 38, 250.0)]:
        r = solve_giant_halo_2d(xs, NR=NR, Nz=Nz, R_H_kpc=RH, z_H_kpc=RH,
                                T_grid=np.geomspace(0.015, 5000.0, NE), **kwC)
        p = model_observables(r, {k: ds[k] for k in ["AMS_BO", "AMS_BeC", "AMS_BC", "AMS_BeB", "ALL_10Be9Be"]})
        if refs_C is None:
            refs_C = p
        c_list.append({
            "NR": NR, "Nz": Nz, "NE": NE, "R_H_kpc": RH,
            "max_rel_BO": float(np.max(np.abs(p["AMS_BO"] - refs_C["AMS_BO"]) / refs_C["AMS_BO"])),
            "max_rel_BeC": float(np.max(np.abs(p["AMS_BeC"] - refs_C["AMS_BeC"]) / refs_C["AMS_BeC"])),
            "max_rel_BC": float(np.max(np.abs(p["AMS_BC"] - refs_C["AMS_BC"]) / refs_C["AMS_BC"])),
            "max_rel_BeB": float(np.max(np.abs(p["AMS_BeB"] - refs_C["AMS_BeB"]) / refs_C["AMS_BeB"])),
            "max_rel_10Be9Be": float(np.max(np.abs(p["ALL_10Be9Be"] - refs_C["ALL_10Be9Be"]) / refs_C["ALL_10Be9Be"])),
        })
    r1 = solve_two_zone_1d(xs, D0_1e28=4.0, delta1=0.5, R_ref_GV=1.0, H1_kpc=5.0, u1_kms=0.0,
                           D2_ratio=1.0, H2_kpc=5.0, u2_kms=0.0, gamma_inj=2.35, Sigma_H_Msun_pc2=11.0,
                           include_losses=False, T_grid=np.geomspace(0.1, 1000.0, 50))
    r2 = solve_giant_halo_2d(xs, D0_1e28=4.0, delta=0.5, R_ref_GV=1.0, R_d_kpc=150.0, R_H_kpc=180.0,
                             z_H_kpc=5.0, NR=20, Nz=48, gas_template="uniform_slab", cgm_mode="none",
                             gamma_inj=2.35, uniform_Sigma_H=11.0, include_losses=False,
                             T_grid=np.geomspace(0.1, 1000.0, 50))
    p1 = model_observables(r1, {k: ds[k] for k in ["AMS_BC", "ALL_10Be9Be"]})
    p2 = model_observables(r2, {k: ds[k] for k in ["AMS_BC", "ALL_10Be9Be"]})
    out["stage5_2d"] = {
        "model_C_2D": c_list,
        "cross_code_1d_vs_2d_Nz48": {
            "max_rel_BC": float(np.max(np.abs(p1["AMS_BC"] - p2["AMS_BC"]) / p1["AMS_BC"])),
            "max_rel_10Be9Be": float(np.max(np.abs(p1["ALL_10Be9Be"] - p2["ALL_10Be9Be"]) / p1["ALL_10Be9Be"])),
        },
    }

    curves = {}
    for nm in ["C_McM_CGM_br", "BC_hybrid"]:
        c = eval_model_curves(models[nm]["res"])
        curves["E_grid"] = c["E_grid"]
        curves["R_grid"] = c["R_grid"]
        for ck in ("10Be9Be_LIS", "10Be9Be_TOA", "10Be7Be_TOA", "10B11B_TOA", "BeB_R"):
            curves[f"{nm}__{ck}"] = c[ck]
    out["runtime_2d_s"] = time.time() - t0
    return out, curves


def merge_parts(p1_dict, p1_curves, p2_dict, p2_curves):
    results = {
        "meta": {
            "fit_keys": FIT_KEYS,
            "transport_keys": TRANSPORT_KEYS,
            "derived_keys": DERIVED_KEYS,
            "oos_keys": OOS_KEYS,
            "H_max_kpc": H_MAX_KPC,
            "sigma_H_baseline_Msun_pc2": SIGMA_H_FERRIERE,
            "note": "Primary fit uses non-redundant spanning tree (283 pts) with matched H, H1 <= 25 kpc.",
        },
        "B_schroer2026_published_fixed": p1_dict["B_schroer2026_published_fixed"],
        "stage1_baseline_fits": {**p1_dict["stage1_1d_a"], **p2_dict["stage1_2d"]},
        "stage2_correlated_cov": {
            ek: {**p1_dict["stage2_1d_a"][ek], **p2_dict["stage2_2d"][ek]}
            for ek in ("ell_0.5_dec", "ell_1.0_dec", "ell_2.0_dec")
        },
        "stage3_nuisance_tests": p1_dict["stage3_nuisance_tests"],
        "stage5_convergence": {**p1_dict["stage5_1d_a"], **p2_dict["stage5_2d"]},
        "runtime_s": p1_dict["runtime_1d_a_s"] + p2_dict["runtime_2d_s"],
    }
    curves = {**p1_curves, **p2_curves}
    npz_path = os.path.join(DATA_DIR, "model_curves.npz")
    np.savez(npz_path, **curves)
    results["stage4_forecast"] = compute_stage4_from_npz(npz_path)
    out_path = os.path.join(DATA_DIR, "fit_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nMERGED -> {out_path} and {npz_path} (combined CPU runtime {results['runtime_s']:.1f} s)")
    for nm, sr in results["stage4_forecast"]["shape_ratios"].items():
        print(f"  Stage4 {nm:16s}: 10Be/9Be(0.5,2,10,40)=({sr['val_0p5']:.3f},{sr['val_2']:.3f},{sr['val_10']:.3f},{sr['val_40']:.3f}), r(10/0.5)={sr['slope_10_over_0p5']:.3f}")


def update_model_a_inplace(xs, ds):
    """Targeted recomputation of all Model A entries in fit_results.json and model_curves.npz."""
    t0 = time.time()
    fr_path = os.path.join(DATA_DIR, "fit_results.json")
    npz_path = os.path.join(DATA_DIR, "model_curves.npz")
    fr = json.load(open(fr_path))
    cv = dict(np.load(npz_path))
    cov_diag = build_cov_inv(ds, FIT_KEYS, corr_len_dec=None)

    models_a = {}
    print("=== Updating Model A (converged flux-tube FV+BDF2 solver) in fit_results.json ===")
    for nm, fn0, rdk in [("A_selfgen", False, 10.0), ("A_selfgen_freen0", True, 10.0), ("A_selfgen_Rd20", False, 20.0)]:
        mA = fit_selfgen_model(nm, xs, ds, cov_diag, free_n0=fn0, R_d_kpc=rdk, H_box_prod=70.0)
        models_a[nm] = mA
        fr["stage1_baseline_fits"][nm] = summarize_model(mA)
        print(f"  {nm:20s}: chi2={mA['chi2_total']:6.1f}/{mA['dof']} (red={mA['chi2_per_dof']:.2f}), tr={mA['chi2_transport']:5.1f}, AIC={mA['AIC']:6.1f}, 10Be={mA['per_dataset']['ALL_10Be9Be']['chi2']:.1f}, params={ {k:round(v,4) for k,v in mA['params'].items()} }")

    for ell in [0.5, 1.0, 2.0]:
        cov_c = build_cov_inv(ds, FIT_KEYS, corr_len_dec=ell)
        ctA, ptA = eval_chi2(models_a["A_selfgen"]["preds"], ds, cov_c, FIT_KEYS)
        fr["stage2_correlated_cov"][f"ell_{ell}_dec"]["A_selfgen_eval"] = {
            "chi2_total": ctA, "AIC": ctA + 2 * models_a["A_selfgen"]["k_params"],
            "per_BeC": ptA["AMS_BeC"]["chi2"], "per_BO": ptA["AMS_BO"]["chi2"],
            "per_10Be9Be": ptA["ALL_10Be9Be"]["chi2"],
        }
        print(f"  Stage 2 eval ell={ell}: A_selfgen_eval={ctA:.1f}")

    # Stage 5 Model A convergence (grid refinement + box height + planar saturation diagnostic)
    thA = models_a["A_selfgen"]["theta"]
    def run_A_conv(Nz, Nk, Hb, tol, NE=240, R_d=10.0):
        sg = solve_selfgen_profile(B0_uG=thA[0], n0_cm3=0.02, z_gas_kpc=thA[1], vA_max_kms=thA[4],
                                   l0_pc=10.0, xi_W=10**thA[2], eps_CR=thA[3], alpha_inj=4.2,
                                   H_box_kpc=Hb, Nz=Nz, Nk=Nk, max_iter=150, tol=tol, R_d_kpc=R_d)
        r = solve_nuclei_on_1d_profile(xs, sg["z_kpc"], sg["R_GV"], sg["D_kpc2_Myr"], sg["vA_kpc_Myr"],
                                       Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=make_src_abund(thA[5], thA[6]),
                                       T_grid=np.geomspace(0.015, 5000.0, NE), R_d_kpc=sg["R_d_kpc"])
        p_all = model_observables(r, ds)
        chi2_a, _ = eval_chi2(p_all, ds, cov_diag, FIT_KEYS)
        cv_a = eval_model_curves(r)
        r_shape = float(np.interp(10.0, cv_a["E_grid"], cv_a["10Be9Be_TOA"]) / np.interp(0.5, cv_a["E_grid"], cv_a["10Be9Be_TOA"]))
        p = {k: p_all[k] for k in ["AMS_BO", "AMS_BeC", "AMS_BC", "AMS_BeB", "ALL_10Be9Be"]}
        return p, sg["n_iter"], sg["final_rel_chg"], chi2_a, r_shape

    refAg, _, _, _, _ = run_A_conv(108, 144, 70.0, 1e-7, NE=480, R_d=10.0)
    a_grid = []
    for Nz, Nk, tol, NE in [(108, 144, 1e-7, 480), (72, 96, 1e-6, 240), (48, 64, 1e-4, 120)]:
        p, it, rc, c2, rsh = run_A_conv(Nz, Nk, 70.0, tol, NE=NE, R_d=10.0)
        a_grid.append({"Nz_inner": Nz, "Nk": Nk, "NE": NE, "H_box_kpc": 70.0, "tol": tol, "iters": it, "final_rel_chg": rc,
                       "chi2_total": c2, "r_10_over_0p5": rsh,
                       "max_rel_BO": float(np.max(np.abs(p["AMS_BO"]-refAg["AMS_BO"])/refAg["AMS_BO"])),
                       "max_rel_BeC": float(np.max(np.abs(p["AMS_BeC"]-refAg["AMS_BeC"])/refAg["AMS_BeC"])),
                       "max_rel_BC": float(np.max(np.abs(p["AMS_BC"]-refAg["AMS_BC"])/refAg["AMS_BC"])),
                       "max_rel_BeB": float(np.max(np.abs(p["AMS_BeB"]-refAg["AMS_BeB"])/refAg["AMS_BeB"])),
                       "max_rel_10Be9Be": float(np.max(np.abs(p["ALL_10Be9Be"]-refAg["ALL_10Be9Be"])/refAg["ALL_10Be9Be"]))})
        print(f"  A grid ({Nz},{Nk},NE={NE},tol={tol:.0e}): chi2={c2:.2f}, r={rsh:.4f}, max_rel(BO={100*a_grid[-1]['max_rel_BO']:.2f}%, BeC={100*a_grid[-1]['max_rel_BeC']:.2f}%, 10Be={100*a_grid[-1]['max_rel_10Be9Be']:.2f}%)")
    refAb, _, _, _, _ = run_A_conv(72, 96, 120.0, 1e-6, NE=240, R_d=10.0)
    a_box = []
    for Hb in [120.0, 70.0, 45.0, 25.0]:
        p, it, rc, c2, rsh = run_A_conv(72, 96, Hb, 1e-6, NE=240, R_d=10.0)
        a_box.append({"Nz_inner": 72, "Nk": 96, "NE": 240, "H_box_kpc": Hb, "iters": it, "final_rel_chg": rc,
                      "chi2_total": c2, "r_10_over_0p5": rsh,
                      "max_rel_BO": float(np.max(np.abs(p["AMS_BO"]-refAb["AMS_BO"])/refAb["AMS_BO"])),
                      "max_rel_BeC": float(np.max(np.abs(p["AMS_BeC"]-refAb["AMS_BeC"])/refAb["AMS_BeC"])),
                      "max_rel_BC": float(np.max(np.abs(p["AMS_BC"]-refAb["AMS_BC"])/refAb["AMS_BC"])),
                      "max_rel_BeB": float(np.max(np.abs(p["AMS_BeB"]-refAb["AMS_BeB"])/refAb["AMS_BeB"])),
                      "max_rel_10Be9Be": float(np.max(np.abs(p["ALL_10Be9Be"]-refAb["ALL_10Be9Be"])/refAb["ALL_10Be9Be"]))})
        print(f"  A box (H={Hb:5.1f} kpc): chi2={c2:.2f}, r={rsh:.4f}, max_rel(BO={100*a_box[-1]['max_rel_BO']:.3f}%, BeC={100*a_box[-1]['max_rel_BeC']:.3f}%, 10Be={100*a_box[-1]['max_rel_10Be9Be']:.3f}%)")
    refAp, _, _, _, _ = run_A_conv(72, 96, 120.0, 1e-6, NE=240, R_d=None)
    a_planar = []
    for Hb in [120.0, 70.0, 45.0, 25.0]:
        p, it, rc, c2, rsh = run_A_conv(72, 96, Hb, 1e-6, NE=240, R_d=None)
        a_planar.append({"H_box_kpc": Hb, "chi2_total": c2, "r_10_over_0p5": rsh,
                         "max_rel_BO_vs_120": float(np.max(np.abs(p["AMS_BO"]-refAp["AMS_BO"])/refAp["AMS_BO"]))})
    print("  A planar diagnostic (R_d=None):", [(d["H_box_kpc"], round(d["chi2_total"],1)) for d in a_planar])

    fr["stage5_convergence"].pop("model_A_grid_H25", None)
    fr["stage5_convergence"]["model_A_grid_H70"] = a_grid
    fr["stage5_convergence"]["model_A_box_N72"] = a_box
    fr["stage5_convergence"]["model_A_planar_box_diagnostic"] = a_planar

    for nm in ["A_selfgen", "A_selfgen_Rd20"]:
        c = eval_model_curves(models_a[nm]["res"])
        for ck in ("10Be9Be_LIS", "10Be9Be_TOA", "10Be7Be_TOA", "10B11B_TOA", "BeB_R"):
            cv[f"{nm}__{ck}"] = c[ck]
    np.savez(npz_path, **cv)
    fr["stage4_forecast"] = compute_stage4_from_npz(npz_path)
    with open(fr_path, "w") as f:
        json.dump(fr, f, indent=2)
    print(f"UPDATED Model A in {fr_path} & {npz_path} in {time.time()-t0:.1f}s")
    for nm, sr in fr["stage4_forecast"]["shape_ratios"].items():
        print(f"  Stage4 {nm:16s}: 10Be/9Be(0.5,2,10,40)=({sr['val_0p5']:.3f},{sr['val_2']:.3f},{sr['val_10']:.3f},{sr['val_40']:.3f}), r(10/0.5)={sr['slope_10_over_0p5']:.3f}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--part", choices=["all", "1d_and_a", "2d", "merge", "a_only"], default="all")
    parser.add_argument("--tmp-dir", default=DATA_DIR)
    args = parser.parse_args()

    xs = CrossSectionTable(f_He=0.10, inel_model="letaw")
    ds = load_benchmark_datasets()
    p1_j = os.path.join(args.tmp_dir, "_part_1d_a.json")
    p1_c = os.path.join(args.tmp_dir, "_part_1d_a_curves.npz")
    p2_j = os.path.join(args.tmp_dir, "_part_2d.json")
    p2_c = os.path.join(args.tmp_dir, "_part_2d_curves.npz")

    if args.part == "all":
        d1, c1 = run_part_1d_and_a(xs, ds)
        d2, c2 = run_part_2d(xs, ds)
        merge_parts(d1, c1, d2, c2)
    elif args.part == "a_only":
        update_model_a_inplace(xs, ds)
    elif args.part == "1d_and_a":
        d1, c1 = run_part_1d_and_a(xs, ds)
        with open(p1_j, "w") as f:
            json.dump(d1, f, indent=2)
        np.savez(p1_c, **c1)
    elif args.part == "2d":
        d2, c2 = run_part_2d(xs, ds)
        with open(p2_j, "w") as f:
            json.dump(d2, f, indent=2)
        np.savez(p2_c, **c2)
    elif args.part == "merge":
        d1 = json.load(open(p1_j))
        d2 = json.load(open(p2_j))
        c1 = dict(np.load(p1_c))
        c2 = dict(np.load(p2_c))
        merge_parts(d1, c1, d2, c2)
        for fp in (p1_j, p1_c, p2_j, p2_c):
            if os.path.exists(fp):
                os.remove(fp)


if __name__ == "__main__":
    main()

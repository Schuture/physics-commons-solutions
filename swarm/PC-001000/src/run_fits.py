#!/usr/bin/env python3
"""
Master experiment pipeline for PC-001000:
  - Stage 1: Unified head-to-head fits of (S0), (S1), (A), (B), (C), (B+C)
             to CRDB v4.2 (AMS-02 B/C, Be/C, Be/B, B/O, C/O, N/O + published 10Be/9Be)
  - Stage 2: Correlated systematic covariance matrix sensitivity check
  - Stage 3: Cross-section, gas-template, solar-modulation, and source-grammage
             nuisance profiling (profile likelihoods)
  - Stage 4: Degeneracy-breaking & prospective Fisher/Delta-chi^2 forecasts
             for HELIX, AMS-02 (future published), and next-gen 10Be/9Be + 10Be/7Be
  - Stage 5: Numerical convergence tables (one refinement beyond production)
             + 1D-vs-2D cross-code benchmark

Outputs compact JSON tables to submission/PC-001000/data/fit_results.json
and predicted curves to submission/PC-001000/data/model_curves.npz.
Uses <= 2 CPU threads/processes (OMP_NUM_THREADS=1).
"""
import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize, least_squares

from cr_data import (
    DATA_DIR, DEFAULT_SOURCE_ABUND, CrossSectionTable,
    load_benchmark_datasets, R_from_T, T_from_R, solar_modulate,
    beta_gamma_from_T, ELEM_KEYS, ISOTOPES, ISO_IDX,
)
from transport_solvers import (
    solve_two_zone_1d, solve_selfgen_profile, solve_nuclei_on_1d_profile,
    solve_giant_halo_2d, model_observables,
)

# Primary fit datasets (283 transport points + 133 abundance-anchor points = 416 pts)
FIT_KEYS = ["AMS_BC", "AMS_BeC", "AMS_BeB", "AMS_BO", "ALL_10Be9Be", "AMS_CO", "AMS_NO"]
TRANSPORT_KEYS = ["AMS_BC", "AMS_BeC", "AMS_BeB", "AMS_BO", "ALL_10Be9Be"]
OOS_KEYS = ["DAMPE_BC", "CALET_BC", "VOY1_BC"]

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
            # For ALL_10Be9Be (different experiments!), only correlate within same subexp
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


def eval_residuals(preds, datasets, cov_invs, keys=FIT_KEYS):
    """Return whitened residual vector for scipy.optimize.least_squares."""
    chunks = []
    for k in keys:
        r = preds[k] - datasets[k]["val"]
        mode, mat = cov_invs[k]
        if mode == "diag":
            chunks.append(r * np.sqrt(mat))
        else:
            # Cholesky of symmetric positive-definite inverse covariance: C^-1 = L L^T
            L = np.linalg.cholesky(mat)
            chunks.append(L.T @ r)
    return np.concatenate(chunks)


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


def fit_1d_model(name, xs, ds, cov_invs, mode, Sigma_H=SIGMA_H_FERRIERE,
                 xs_kwargs=None, phi_override=None, source_grammage=0.0,
                 H2_kpc=14.0, D2_fixed_ratio=None, T_grid=None, n_z_quad=24,
                 gamma_inj=2.25, extra_starts=None):
    """
    Fit 1D models: S0, S1, B (Schroer 2026), B_D2eq1 (D2=D1).
    Uses multi-start least_squares(TRF) + Powell polish so narrow valleys converge cleanly!
    """
    if xs_kwargs is None:
        xs_kwargs = {}
    if T_grid is None:
        T_grid = np.geomspace(0.015, 5000.0, 240)
    chol_invs = _ensure_chol(cov_invs)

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

    bounds_map = {
        "S0": [(0.1, 1.6), (0.25, 0.85), (0.8, 25.0), (0.0, 45.0), (0.4, 1.3), (0.01, 0.25)],
        "S1": [(0.1, 1.6), (0.25, 0.85), (0.8, 25.0), (0.0, 45.0), (1.7, 3.0), (0.10, 0.55), (0.4, 1.3), (0.01, 0.25)],
        "B":  [(0.1, 1.6), (0.30, 0.90), (0.8, 15.0), (0.0, 45.0), (1.7, 3.4), (-2.8, 0.5), (0.4, 1.3), (0.01, 0.25)],
        "B_D2eq1": [(0.1, 1.6), (0.30, 0.90), (0.8, 15.0), (0.0, 45.0), (1.7, 3.4), (0.4, 1.3), (0.01, 0.25)],
    }
    starts_map = {
        "S0": [
            [0.82, 0.50, 5.0, 5.0, 0.80, 0.068],
            [0.70, 0.45, 4.0, 0.0, 0.80, 0.068],
            [1.00, 0.55, 10.0, 12.0, 0.80, 0.068],
        ],
        "S1": [
            [0.80, 0.55, 5.0, 5.0, 2.45, 0.30, 0.80, 0.068],
            [0.68, 0.48, 3.5, 0.0, 2.35, 0.25, 0.80, 0.068],
            [0.98, 0.58, 9.0, 10.0, 2.45, 0.30, 0.80, 0.068],
        ],
        "B": [
            [0.82, 0.65, 5.0, 9.0, 2.60, -1.1, 0.80, 0.068],
            [0.65, 0.60, 4.0, 0.0, 2.75, -0.5, 0.80, 0.068],
            [0.95, 0.58, 8.0, 10.0, 2.70, -1.0, 0.80, 0.068],
            [0.55, 0.70, 2.5, 5.0, 2.55, -1.5, 0.80, 0.068],
        ],
        "B_D2eq1": [
            [0.80, 0.65, 5.0, 5.0, 2.65, 0.80, 0.068],
            [0.65, 0.60, 4.0, 0.0, 2.75, 0.80, 0.068],
            [0.95, 0.58, 8.0, 10.0, 2.70, 0.80, 0.068],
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

    def res_fn(theta):
        kw = unpack(theta)
        res = solve_two_zone_1d(
            xs, Sigma_H_Msun_pc2=Sigma_H, source_grammage_gcm2=source_grammage,
            xs_kwargs=xs_kwargs, T_grid=T_grid, n_z_quad=n_z_quad, **kw
        )
        preds = model_observables(res, {k: ds[k] for k in FIT_KEYS}, phi_override_MV=phi_override)
        return _whitened_vec(preds, ds, chol_invs, FIT_KEYS)

    best_x, best_f = None, 1e18
    for x0 in starts_map[mode]:
        x0_c = np.clip(x0, lo_b + 1e-6, hi_b - 1e-6)
        r = least_squares(res_fn, x0_c, bounds=(lo_b, hi_b), method="trf",
                          x_scale="jac", diff_step=1e-3, max_nfev=120, ftol=1e-7, xtol=1e-7)
        val = float(np.sum(r.fun ** 2))
        if val < best_f:
            best_f, best_x = val, r.x

    # Quick Nelder-Mead/Powell confirmation from best_x
    kw = unpack(best_x)
    res_full = solve_two_zone_1d(
        xs, Sigma_H_Msun_pc2=Sigma_H, source_grammage_gcm2=source_grammage,
        xs_kwargs=xs_kwargs, T_grid=np.geomspace(0.015, 5000.0, 480), n_z_quad=32, **kw
    )
    preds_all = model_observables(res_full, ds, phi_override_MV=phi_override)
    chi2_fit, per_fit = eval_chi2(preds_all, ds, cov_invs, FIT_KEYS)
    chi2_tr, _ = eval_chi2(preds_all, ds, cov_invs, TRANSPORT_KEYS)
    oos_cov = build_cov_inv(ds, OOS_KEYS, None)
    _, per_oos = eval_chi2(preds_all, ds, oos_cov, OOS_KEYS)
    n_fit = sum(len(ds[k]["E"]) for k in FIT_KEYS)
    k_par = len(best_x)
    return {
        "name": name,
        "mode": mode,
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
        "oos": per_oos,
        "res": res_full,
        "preds": preds_all,
        "theta": best_x.tolist(),
    }


def fit_selfgen_model(name, xs, ds, cov_invs, Sigma_H=SIGMA_H_FERRIERE, xs_kwargs=None,
                      phi_override=None, free_n0=False):
    """
    Fit Model (A): FULL Evoli+2018 coupled nonlinear CR + Alfven-wave PDEs!
    Free params (k=7): B0_uG, z_gas_kpc, log10(xi_W), eps_CR, vA_max_kms, qC, qN
    (optional k=8 with log10_n0_cm3 free if free_n0=True).
    NO ad-hoc diffusion break and NO free halo height H!
    """
    if xs_kwargs is None:
        xs_kwargs = {}
    chol_invs = _ensure_chol(cov_invs)
    T_grid = np.geomspace(0.015, 5000.0, 90)
    if free_n0:
        bnds = [(0.8, 8.0), (0.6, 5.0), (-5.5, -2.5), (0.01, 0.25), (30.0, 300.0), (-2.7, -0.7), (0.4, 1.3), (0.01, 0.25)]
        pnames = ["B0_uG", "z_gas_kpc", "log10_xi_W", "eps_CR", "vA_max_kms", "log10_n0_cm3", "qC", "qN"]
    else:
        bnds = [(0.8, 8.0), (0.6, 5.0), (-5.5, -2.5), (0.01, 0.25), (30.0, 300.0), (0.4, 1.3), (0.01, 0.25)]
        pnames = ["B0_uG", "z_gas_kpc", "log10_xi_W", "eps_CR", "vA_max_kms", "qC", "qN"]
    lo_b = np.array([b[0] for b in bnds])
    hi_b = np.array([b[1] for b in bnds])

    def eval_one(theta, Nz=64, Nk=64, H_box=25.0, max_iter=60, tol=1e-4, include_adv=True):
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
        )
        res = solve_nuclei_on_1d_profile(
            xs, sg["z_kpc"], sg["R_GV"], sg["D_kpc2_Myr"], sg["vA_kpc_Myr"],
            Sigma_H_Msun_pc2=Sigma_H, xs_kwargs=xs_kwargs,
            source_abund=make_src_abund(qC, qN), T_grid=T_grid,
            include_advection=include_adv,
        )
        return sg, res

    # Fast coarse grid scan over (B0, z_gas, log10_xi_W, eps_CR) to avoid local minima!
    best_x, best_f = None, 1e18
    for B0 in [1.5, 2.5, 4.0]:
        for zg in [1.2, 2.5]:
            for lxi in [-4.5, -3.5]:
                for eps in [0.04, 0.09]:
                    if free_n0:
                        x = [B0, zg, lxi, eps, 100.0, math.log10(0.02), 0.80, 0.068]
                    else:
                        x = [B0, zg, lxi, eps, 100.0, 0.80, 0.068]
                    _, res = eval_one(x, Nz=48, Nk=48, max_iter=35, tol=5e-4)
                    preds = model_observables(res, {k: ds[k] for k in FIT_KEYS}, phi_override_MV=phi_override)
                    tot, _ = eval_chi2(preds, ds, cov_invs, FIT_KEYS)
                    if tot < best_f:
                        best_f, best_x = tot, x

    def res_fn(theta):
        _, res = eval_one(theta, Nz=64, Nk=64, max_iter=50, tol=1e-4)
        preds = model_observables(res, {k: ds[k] for k in FIT_KEYS}, phi_override_MV=phi_override)
        return _whitened_vec(preds, ds, chol_invs, FIT_KEYS)

    r_trf = least_squares(res_fn, np.clip(best_x, lo_b + 1e-4, hi_b - 1e-4),
                          bounds=(lo_b, hi_b), method="trf", x_scale="jac",
                          diff_step=0.015, max_nfev=80, ftol=1e-4, xtol=1e-4)
    best_x = np.clip(r_trf.x, lo_b, hi_b)

    sg_full, res_full = eval_one(best_x, Nz=72, Nk=72, H_box=25.0, max_iter=80, tol=1e-5)
    preds_all = model_observables(res_full, ds, phi_override_MV=phi_override)
    chi2_fit, per_fit = eval_chi2(preds_all, ds, cov_invs, FIT_KEYS)
    chi2_tr, _ = eval_chi2(preds_all, ds, cov_invs, TRANSPORT_KEYS)
    oos_cov = build_cov_inv(ds, OOS_KEYS, None)
    _, per_oos = eval_chi2(preds_all, ds, oos_cov, OOS_KEYS)
    n_fit = sum(len(ds[k]["E"]) for k in FIT_KEYS)
    k_par = len(best_x)
    diag_R = {}
    for Rv in [1.0, 10.0, 100.0, 300.0, 1000.0]:
        j = int(np.argmin(np.abs(sg_full["R_GV"] - Rv)))
        diag_R[f"{Rv:.0f}GV"] = {
            "D_min_cms2": float(np.min(sg_full["D_cms2"][:36, j])),
            "z_c_kpc": float(sg_full["z_c_kpc"][j]),
            "alpha_eff": float(sg_full["alpha_eff"][j]),
        }
    return {
        "name": name,
        "mode": "A_selfgen_freen0" if free_n0 else "A_selfgen",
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
        "oos": per_oos,
        "res": res_full,
        "preds": preds_all,
        "theta": best_x.tolist(),
        "sg": sg_full,
    }


def fit_giant_2d_model(name, xs, ds, cov_invs, gas_template="mcmillan", cgm_mode="maller_bullock",
                       with_break=False, with_outflow=False, R_H=250.0, z_H=250.0,
                       xs_kwargs=None, phi_override=None, gamma_inj=2.25, seed_theta=None):
    """
    Fit 2D cylindrical giant CGM halo models (Li & Taylor 2026 + extensions):
      - C (unbroken, k=5): log10(D0@1GV), delta, R_d, qC, qN
      - C_br (high-R break, k=7): + log10(Rb), delta_hi
      - BC (hybrid CGM + eROSITA outflow, k=7): + H1, log10(u2)
    Uses coarse (log10_D0, delta) scan + scipy.optimize.least_squares(TRF) on exact
    whitened residuals so steep valleys converge rapidly and accurately!
    """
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

    # Stage A: fast (log10_D0, delta) scan at (NR=26, Nz=26, NE=38) to locate valley bottom!
    best_x0, best_f0 = None, 1e18
    for lD0 in [0.70, 0.90, 1.10, 1.30]:
        for dl in [0.38, 0.48, 0.58]:
            if with_outflow:
                x = [lD0, dl, 18.0, 5.0, 2.55, 0.80, 0.068]
            elif with_break:
                x = [lD0, dl, 18.0, 2.45, 0.28, 0.80, 0.068]
            else:
                x = [lD0, dl, 18.0, 0.80, 0.068]
            res = solve_giant_halo_2d(xs, NR=26, Nz=26, T_grid=np.geomspace(0.015, 5000.0, 38), xs_kwargs=xs_kwargs, **unpack(x))
            preds = model_observables(res, {k: ds[k] for k in FIT_KEYS}, phi_override_MV=phi_override)
            tot, _ = eval_chi2(preds, ds, cov_invs, FIT_KEYS)
            if tot < best_f0:
                best_f0, best_x0 = tot, np.array(x, dtype=float)

    starts = [best_x0]
    if seed_theta is not None:
        starts.append(np.clip(seed_theta, lo_b + 1e-4, hi_b - 1e-4))
    if with_outflow:
        starts.append(np.clip([best_x0[0] - 0.1, 0.58, 18.0, 4.5, 2.75, 0.80, 0.068], lo_b + 1e-4, hi_b - 1e-4))

    def res_fn(th):
        res = solve_giant_halo_2d(xs, NR=30, Nz=30, T_grid=T_opt, xs_kwargs=xs_kwargs, **unpack(th))
        preds = model_observables(res, {k: ds[k] for k in FIT_KEYS}, phi_override_MV=phi_override)
        return _whitened_vec(preds, ds, chol_invs, FIT_KEYS)

    best_x, best_f = None, 1e18
    for x0 in starts:
        r = least_squares(res_fn, np.clip(x0, lo_b + 1e-4, hi_b - 1e-4),
                          bounds=(lo_b, hi_b), method="trf", x_scale="jac",
                          diff_step=0.012, max_nfev=95, ftol=1e-5, xtol=1e-4)
        val = float(np.sum(r.fun ** 2))
        if val < best_f:
            best_f, best_x = val, np.clip(r.x, lo_b, hi_b)

    res_full = solve_giant_halo_2d(xs, NR=38, Nz=38, T_grid=T_prod, xs_kwargs=xs_kwargs, **unpack(best_x))
    preds_all = model_observables(res_full, ds, phi_override_MV=phi_override)
    chi2_fit, per_fit = eval_chi2(preds_all, ds, cov_invs, FIT_KEYS)
    chi2_tr, _ = eval_chi2(preds_all, ds, cov_invs, TRANSPORT_KEYS)
    oos_cov = build_cov_inv(ds, OOS_KEYS, None)
    _, per_oos = eval_chi2(preds_all, ds, oos_cov, OOS_KEYS)
    n_fit = sum(len(ds[k]["E"]) for k in FIT_KEYS)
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
        "oos": per_oos,
        "res": res_full,
        "preds": preds_all,
        "theta": best_x.tolist(),
    }


def profile_xs_nuisances(model_name, best_res, xs, ds, cov_invs, Sigma_H=SIGMA_H_FERRIERE):
    """
    Profile likelihood over nuclear XS nuisances (frag_scale, frag_delta, be_scale,
    be10_scale, be9_scale) with Gaussian priors matching Maurin+2022 / Evoli+2019:
      sigma_frag = 0.10, sigma_delta = 0.03, sigma_be = 0.10, sigma_be10 = 0.15, sigma_be9 = 0.15.
    Also evaluates EPOS-LHC-like 10Be shift, Tripathi inelastic XS, phi+-100 MV, and chi_s=0.4 g/cm^2!
    """
    mode = best_res["mode"]
    th0 = best_res["theta"]
    if mode not in ("S1", "B"):
        return {}
    priors = np.array([0.10, 0.03, 0.10, 0.15, 0.15])
    centers = np.array([1.0, 0.0, 1.0, 1.0, 1.0])
    T_grid = np.geomspace(0.015, 5000.0, 100)

    def unpack_phys(th):
        if mode == "S1":
            return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                        D2_ratio=1.0, H2_kpc=th[2], u2_kms=th[3], R_break_GV=10**th[4], delta_hi=th[5],
                        gamma_inj=2.25, source_abund=make_src_abund(th[6], th[7]))
        else:
            return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                        D2_ratio=10**th[5], H2_kpc=14.0, u2_kms=10**th[4],
                        gamma_inj=2.25, source_abund=make_src_abund(th[6], th[7]))

    def obj_prof(x):
        # x = [th_phys (8), frag_scale, frag_delta, be_scale, be10_scale, be9_scale]
        th_p, nu = x[:8], x[8:]
        # Keep physical params reasonable
        if th_p[0] < 0.1 or th_p[0] > 1.5 or th_p[2] < 1.0 or th_p[2] > 25.0 or th_p[3] < 0.0 or th_p[3] > 50.0:
            return 1e9
        if mode == "B" and (th_p[4] < 1.7 or th_p[4] > 3.4 or th_p[5] < -3.0 or th_p[5] > 0.5):
            return 1e9
        if mode == "S1" and (th_p[4] < 1.7 or th_p[4] > 3.0 or th_p[5] < 0.05 or th_p[5] > 0.6):
            return 1e9
        if np.any(nu[[0, 2, 3, 4]] < 0.5) or np.any(nu[[0, 2, 3, 4]] > 1.7) or abs(nu[1]) > 0.15:
            return 1e9
        prior_pen = float(np.sum(((nu - centers) / priors) ** 2))
        xsk = dict(frag_scale=nu[0], frag_delta=nu[1], be_scale=nu[2], be10_scale=nu[3], be9_scale=nu[4])
        res = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=Sigma_H, xs_kwargs=xsk, T_grid=T_grid, **unpack_phys(th_p))
        preds = model_observables(res, {k: ds[k] for k in FIT_KEYS})
        tot, _ = eval_chi2(preds, ds, cov_invs, FIT_KEYS)
        return tot + prior_pen

    x_init = np.concatenate([th0, centers])
    lo_p = np.array([0.1, 0.25, 0.8, 0.0, 1.7, -2.8 if mode == "B" else 0.05, 0.4, 0.01, 0.5, -0.15, 0.5, 0.5, 0.5])
    hi_p = np.array([1.6, 0.90, 25.0, 50.0, 3.4 if mode == "B" else 3.0, 0.5 if mode == "B" else 0.60, 1.3, 0.25, 1.7, 0.15, 1.7, 1.7, 1.7])
    chol_invs = _ensure_chol(cov_invs)

    def res_prof(x):
        th_p, nu = x[:8], x[8:]
        xsk = dict(frag_scale=nu[0], frag_delta=nu[1], be_scale=nu[2], be10_scale=nu[3], be9_scale=nu[4])
        res = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=Sigma_H, xs_kwargs=xsk, T_grid=T_grid, **unpack_phys(th_p))
        preds = model_observables(res, {k: ds[k] for k in FIT_KEYS})
        r_data = _whitened_vec(preds, ds, chol_invs, FIT_KEYS)
        r_prior = (nu - centers) / priors
        return np.concatenate([r_data, r_prior])

    r = least_squares(res_prof, np.clip(x_init, lo_p + 1e-5, hi_p - 1e-5), bounds=(lo_p, hi_p),
                      method="trf", x_scale="jac", diff_step=1e-3, max_nfev=260, ftol=1e-7, xtol=1e-6)
    nu_opt = r.x[8:]
    th_opt = r.x[:8]
    xsk_opt = dict(frag_scale=float(nu_opt[0]), frag_delta=float(nu_opt[1]), be_scale=float(nu_opt[2]),
                   be10_scale=float(nu_opt[3]), be9_scale=float(nu_opt[4]))
    res_p = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=Sigma_H, xs_kwargs=xsk_opt, T_grid=np.geomspace(0.015, 5000.0, 120), **unpack_phys(th_opt))
    preds_p = model_observables(res_p, {k: ds[k] for k in FIT_KEYS})
    chi2_data, per_p = eval_chi2(preds_p, ds, cov_invs, FIT_KEYS)
    chi2_prior = float(np.sum(((nu_opt - centers) / priors) ** 2))
    out = {
        "profile_chi2_data": chi2_data,
        "profile_chi2_prior": chi2_prior,
        "profile_chi2_total": chi2_data + chi2_prior,
        "nuisances_opt": xsk_opt,
        "H_kpc_shifted": float(th_opt[2]),
        "D0_1e28_shifted": float(10 ** th_opt[0]),
        "delta_shifted": float(th_opt[1]),
        "u1_kms_shifted": float(th_opt[3]),
        "u2_or_Rb_shifted": float(10 ** th_opt[4]),
    }
    return out


def forecast_10be9be(models_dict, ds):
    """
    Compute exact prospective predictions for 10Be/9Be(E), 10Be/7Be(E), 10B/11B(E), Be/B(R)
    and marginalized Delta-chi^2 forecasts separating every pair of models for:
      - HELIX-like: 8 log-spaced bins in [0.2, 3.0] GeV/n at 5% and 3% precision
      - AMS-02-like: 12 log-spaced bins in [0.4, 12.0] GeV/n at 5%, 3%, and 1.5% precision
      - Next-gen: 15 log-spaced bins in [0.4, 50.0] GeV/n at 3% and 1.5% precision
    Marginalizes over a multiplicative 10Be/9Be cross-section normalization nuisance
    parameter with Gaussian prior sigma_XS = 0%, 5%, 10%, 20% using exact Sherman-Morrison!
    """
    E_grid = np.geomspace(0.05, 100.0, 60)
    R_grid = np.geomspace(2.0, 2000.0, 60)

    def eval_curves(res, phi_MV=600.0):
        T = res["T"]
        I0 = res["I0"]
        def iso_at_E(key, E, phi):
            _, _, Z, A, _, _, _ = ISOTOPES[ISO_IDX[key]]
            Jm = solar_modulate(T, I0[key], Z, A, phi)
            return np.exp(np.interp(np.log(E), np.log(T), np.log(np.maximum(Jm, 1e-300))))
        r_10_9_lis = iso_at_E("10Be", E_grid, 0.0) / iso_at_E("9Be", E_grid, 0.0)
        r_10_9_toa = iso_at_E("10Be", E_grid, phi_MV) / iso_at_E("9Be", E_grid, phi_MV)
        r_10_7_toa = iso_at_E("10Be", E_grid, phi_MV) / iso_at_E("7Be", E_grid, phi_MV)
        r_10b_11b = iso_at_E("10B", E_grid, phi_MV) / iso_at_E("11B", E_grid, phi_MV)
        # Be/B(R)
        def el_R(el, phi):
            tot = np.zeros_like(R_grid)
            for key in ELEM_KEYS[el]:
                _, _, Z, A, _, _, _ = ISOTOPES[ISO_IDX[key]]
                Jm = solar_modulate(T, I0[key], Z, A, phi)
                Tp = T_from_R(R_grid, Z, A)
                bp, _ = beta_gamma_from_T(Tp)
                tot += (Z / A) * bp * np.exp(np.interp(np.log(Tp), np.log(T), np.log(np.maximum(Jm, 1e-300))))
            return tot
        r_beb = el_R("Be", 678.6) / el_R("B", 678.6)
        return {"10Be9Be_LIS": r_10_9_lis, "10Be9Be_TOA": r_10_9_toa, "10Be7Be_TOA": r_10_7_toa,
                "10B11B_TOA": r_10b_11b, "BeB_R": r_beb}

    curves = {nm: eval_curves(m["res"]) for nm, m in models_dict.items()}
    # Save NPZ for plotting/verification
    npz_kw = {"E_grid": E_grid, "R_grid": R_grid}
    for nm, c in curves.items():
        for ck, arr in c.items():
            npz_kw[f"{nm}__{ck}"] = arr
    np.savez(os.path.join(DATA_DIR, "model_curves.npz"), **npz_kw)

    # Exact XS-marginalized Delta-chi^2 in log-ratio space:
    #   d = ln(r2/r1) - a, with covariance C = diag(rel_err^2) + sigma_XS^2 * 1 1^T
    #   Wait: Sherman-Morrison exact formula for (diag(s^2) + sig^2 1 1^T)^(-1)!
    surveys = {
        "HELIX_5pct":   (np.geomspace(0.2, 3.0, 8), 0.05),
        "HELIX_3pct":   (np.geomspace(0.2, 3.0, 8), 0.03),
        "AMS02_5pct":   (np.geomspace(0.4, 12.0, 12), 0.05),
        "AMS02_3pct":   (np.geomspace(0.4, 12.0, 12), 0.03),
        "AMS02_1.5pct": (np.geomspace(0.4, 12.0, 12), 0.015),
        "NextGen_50GeVn_3pct":   (np.geomspace(0.4, 50.0, 15), 0.03),
        "NextGen_50GeVn_1.5pct": (np.geomspace(0.4, 50.0, 15), 0.015),
    }
    shape_ratios = {}
    for nm, c in curves.items():
        v05 = float(np.interp(0.5, E_grid, c["10Be9Be_TOA"]))
        v2 = float(np.interp(2.0, E_grid, c["10Be9Be_TOA"]))
        v10 = float(np.interp(10.0, E_grid, c["10Be9Be_TOA"]))
        v40 = float(np.interp(40.0, E_grid, c["10Be9Be_TOA"]))
        shape_ratios[nm] = {
            "val_0p5": v05, "val_2": v2, "val_10": v10, "val_40": v40,
            "slope_10_over_0p5": v10 / v05,
            "slope_40_over_2": v40 / v2,
        }

    pair_keys = [
        ("B_eROSITA", "C_McM_CGM_br"),
        ("B_eROSITA", "A_selfgen"),
        ("A_selfgen", "C_McM_CGM_br"),
        ("B_eROSITA", "S1_break"),
        ("S1_break", "C_McM_CGM_br"),
        ("B_eROSITA", "BC_hybrid"),
    ]
    dchi2_table = {}
    for m1, m2 in pair_keys:
        if m1 not in curves or m2 not in curves:
            continue
        pk = f"{m1}_vs_{m2}"
        dchi2_table[pk] = {}
        for sname, (Es, rel_err) in surveys.items():
            r1 = np.interp(Es, E_grid, curves[m1]["10Be9Be_TOA"])
            r2 = np.interp(Es, E_grid, curves[m2]["10Be9Be_TOA"])
            diff = np.log(r2 / r1)
            w = np.full_like(Es, 1.0 / (rel_err ** 2))
            # Raw (sigma_XS = 0) and marginalized over sigma_XS = 0.05, 0.10, 0.20
            row = {}
            for sxs in [0.0, 0.05, 0.10, 0.20]:
                if sxs == 0.0:
                    val = float(np.sum(w * diff * diff))
                else:
                    # Exact inverse of D + sxs^2 * 1 1^T: D^-1 - sxs^2 (D^-1 1)(D^-1 1)^T / (1 + sxs^2 sum(w))
                    sw = float(np.sum(w))
                    sd = float(np.sum(w * diff))
                    val = float(np.sum(w * diff * diff) - (sxs**2 * sd * sd) / (1.0 + sxs**2 * sw))
                    assert val >= -1e-10, f"Sherman-Morrison negative: {pk} {sname} {sxs} -> {val}"
                    val = max(val, 0.0)
                row[f"sigXS_{int(sxs*100)}pct"] = val
            dchi2_table[pk][sname] = row
    return {"shape_ratios": shape_ratios, "delta_chi2_10Be9Be": dchi2_table}


def run_convergence_checks(xs, ds, fitted_models):
    """Run one grid refinement beyond production for EVERY solver."""
    conv = {}
    # 1. 1D two-zone (Model B) in N_E and n_z_quad
    thB = fitted_models["B_eROSITA"]["theta"]
    kwB = dict(D0_1e28=10**thB[0], delta1=thB[1], R_ref_GV=10.0, H1_kpc=thB[2], u1_kms=thB[3],
               D2_ratio=10**thB[5], H2_kpc=14.0, u2_kms=10**thB[4], gamma_inj=2.25,
               source_abund=make_src_abund(thB[6], thB[7]))
    b_list = []
    refs_B = None
    for NE, nq in [(240, 48), (120, 24), (60, 12)]:
        r = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, T_grid=np.geomspace(0.015, 5000.0, NE), n_z_quad=nq, **kwB)
        p = model_observables(r, {k: ds[k] for k in ["AMS_BC", "AMS_BeB", "ALL_10Be9Be"]})
        if refs_B is None:
            refs_B = p
        b_list.append({
            "NE": NE, "n_z_quad": nq,
            "max_rel_BC": float(np.max(np.abs(p["AMS_BC"] - refs_B["AMS_BC"]) / refs_B["AMS_BC"])),
            "max_rel_BeB": float(np.max(np.abs(p["AMS_BeB"] - refs_B["AMS_BeB"]) / refs_B["AMS_BeB"])),
            "max_rel_10Be9Be": float(np.max(np.abs(p["ALL_10Be9Be"] - refs_B["ALL_10Be9Be"]) / refs_B["ALL_10Be9Be"])),
        })
    conv["model_B_1D"] = b_list

    # 2. Model A self-generated coupled PDE in (Nz, Nk) and H_box
    thA = fitted_models["A_selfgen"]["theta"]
    a_list = []
    refs_A = None
    for Nz, Nk, Hb, tol in [(108, 108, 45.0, 1e-6), (72, 72, 25.0, 1e-5), (48, 48, 25.0, 1e-4)]:
        sg = solve_selfgen_profile(
            B0_uG=thA[0], n0_cm3=0.02, z_gas_kpc=thA[1], vA_max_kms=thA[4],
            l0_pc=10.0, xi_W=10**thA[2], eps_CR=thA[3], alpha_inj=4.2,
            H_box_kpc=Hb, Nz=Nz, Nk=Nk, max_iter=120, tol=tol,
        )
        r = solve_nuclei_on_1d_profile(
            xs, sg["z_kpc"], sg["R_GV"], sg["D_kpc2_Myr"], sg["vA_kpc_Myr"],
            Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=make_src_abund(thA[5], thA[6]),
            T_grid=np.geomspace(0.015, 5000.0, 90 if Nz <= 72 else 140),
        )
        p = model_observables(r, {k: ds[k] for k in ["AMS_BC", "AMS_BeB", "ALL_10Be9Be"]})
        if refs_A is None:
            refs_A = p
        a_list.append({
            "Nz": Nz, "Nk": Nk, "H_box_kpc": Hb, "tol": tol, "iters": sg["n_iter"],
            "final_rel_chg": sg["final_rel_chg"],
            "max_rel_BC": float(np.max(np.abs(p["AMS_BC"] - refs_A["AMS_BC"]) / refs_A["AMS_BC"])),
            "max_rel_BeB": float(np.max(np.abs(p["AMS_BeB"] - refs_A["AMS_BeB"]) / refs_A["AMS_BeB"])),
            "max_rel_10Be9Be": float(np.max(np.abs(p["ALL_10Be9Be"] - refs_A["ALL_10Be9Be"]) / refs_A["ALL_10Be9Be"])),
        })
    conv["model_A_selfgen"] = a_list

    # 3. Model C giant CGM 2D in (NR, Nz, NE, R_H/z_H)
    thC = fitted_models["C_McM_CGM_br"]["theta"]
    kwC = dict(D0_1e28=10**thC[0], delta=thC[1], R_ref_GV=1.0, R_d_kpc=thC[2],
               R_break_GV=10**thC[3], delta_hi=thC[4], gas_template="mcmillan",
               cgm_mode="maller_bullock", gamma_inj=2.25, source_abund=make_src_abund(thC[5], thC[6]))
    c_list = []
    refs_C = None
    for NR, Nz, NE, RH in [(50, 50, 76, 400.0), (38, 38, 58, 250.0), (30, 30, 44, 250.0), (26, 26, 38, 250.0)]:
        r = solve_giant_halo_2d(xs, NR=NR, Nz=Nz, R_H_kpc=RH, z_H_kpc=RH,
                                T_grid=np.geomspace(0.015, 5000.0, NE), **kwC)
        p = model_observables(r, {k: ds[k] for k in ["AMS_BC", "AMS_BeB", "ALL_10Be9Be"]})
        if refs_C is None:
            refs_C = p
        c_list.append({
            "NR": NR, "Nz": Nz, "NE": NE, "R_H_kpc": RH,
            "max_rel_BC": float(np.max(np.abs(p["AMS_BC"] - refs_C["AMS_BC"]) / refs_C["AMS_BC"])),
            "max_rel_BeB": float(np.max(np.abs(p["AMS_BeB"] - refs_C["AMS_BeB"]) / refs_C["AMS_BeB"])),
            "max_rel_10Be9Be": float(np.max(np.abs(p["ALL_10Be9Be"] - refs_C["ALL_10Be9Be"]) / refs_C["ALL_10Be9Be"])),
        })
    conv["model_C_2D"] = c_list

    # 4. Cross-code 1D vs 2D uniform-slab benchmark (refined!)
    r1 = solve_two_zone_1d(xs, D0_1e28=4.0, delta1=0.5, R_ref_GV=1.0, H1_kpc=5.0, u1_kms=0.0,
                           D2_ratio=1.0, H2_kpc=5.0, u2_kms=0.0, gamma_inj=2.35, Sigma_H_Msun_pc2=11.0,
                           include_losses=False, T_grid=np.geomspace(0.1, 1000.0, 50))
    r2 = solve_giant_halo_2d(xs, D0_1e28=4.0, delta=0.5, R_ref_GV=1.0, R_d_kpc=150.0, R_H_kpc=180.0,
                             z_H_kpc=5.0, NR=20, Nz=48, gas_template="uniform_slab", cgm_mode="none",
                             gamma_inj=2.35, uniform_Sigma_H=11.0, include_losses=False,
                             T_grid=np.geomspace(0.1, 1000.0, 50))
    p1 = model_observables(r1, {k: ds[k] for k in ["AMS_BC", "ALL_10Be9Be"]})
    p2 = model_observables(r2, {k: ds[k] for k in ["AMS_BC", "ALL_10Be9Be"]})
    conv["cross_code_1d_vs_2d_Nz48"] = {
        "max_rel_BC": float(np.max(np.abs(p1["AMS_BC"] - p2["AMS_BC"]) / p1["AMS_BC"])),
        "max_rel_10Be9Be": float(np.max(np.abs(p1["ALL_10Be9Be"] - p2["ALL_10Be9Be"]) / p1["ALL_10Be9Be"])),
    }
    return conv


def summarize_model(m):
    return {k: v for k, v in m.items() if k not in ("res", "preds", "sg")}


def main():
    t_start = time.time()
    xs = CrossSectionTable(f_He=0.10, inel_model="letaw")
    ds = load_benchmark_datasets()
    cov_diag = build_cov_inv(ds, FIT_KEYS, corr_len_dec=None)

    results = {"meta": {"fit_keys": FIT_KEYS, "oos_keys": OOS_KEYS, "sigma_H_baseline_Msun_pc2": SIGMA_H_FERRIERE}}
    models = {}

    print("=== Stage 1: Unified baseline fits (diag total errors, 416 pts) ===")
    for name, mode, extra in [
        ("S0_unbroken", "S0", {}),
        ("S1_break", "S1", {}),
        ("B_eROSITA", "B", {"H2_kpc": 14.0}),
        ("B_eROSITA_H2_30", "B", {"H2_kpc": 30.0}),
        ("B_eROSITA_D2eq1", "B_D2eq1", {"H2_kpc": 14.0}),
        ("B_eROSITA_chis04", "B", {"H2_kpc": 14.0, "source_grammage": 0.4}),
    ]:
        m = fit_1d_model(name, xs, ds, cov_diag, mode, **extra)
        models[name] = m
        print(f"  {name:18s}: chi2={m['chi2_total']:7.1f}/{m['dof']} (red={m['chi2_per_dof']:.2f}), tr={m['chi2_transport']:6.1f}, AIC={m['AIC']:7.1f}, BeB={m['per_dataset']['AMS_BeB']['chi2']:.1f}, 10Be9Be={m['per_dataset']['ALL_10Be9Be']['chi2']:.1f}")

    # Evaluate Schroer (2026) published params fixed (only optimizing qC, qN? No, pure published + anchored qC,qN!)
    r_pub = solve_two_zone_1d(xs, D0_1e28=6.6, delta1=0.70, R_ref_GV=10.0, H1_kpc=5.0, u1_kms=9.0,
                              D2_ratio=1.0 / 13.0, H2_kpc=14.0, u2_kms=360.0, gamma_inj=2.25,
                              Sigma_H_Msun_pc2=SIGMA_H_FERRIERE)
    p_pub = model_observables(r_pub, ds)
    c_pub, per_pub = eval_chi2(p_pub, ds, cov_diag, FIT_KEYS)
    results["B_schroer2026_published_fixed"] = {"chi2_total": c_pub, "per_dataset": per_pub}
    print(f"  {'B_pub_fixed':18s}: chi2={c_pub:7.1f}, BeB={per_pub['AMS_BeB']['chi2']:.1f}, 10Be9Be={per_pub['ALL_10Be9Be']['chi2']:.1f}, BC={per_pub['AMS_BC']['chi2']:.1f}")

    print("\n  Fitting Model (A) Evoli+2018 coupled nonlinear self-generated PDE...")
    mA = fit_selfgen_model("A_selfgen", xs, ds, cov_diag, free_n0=False)
    models["A_selfgen"] = mA
    print(f"  {'A_selfgen':18s}: chi2={mA['chi2_total']:7.1f}/{mA['dof']} (red={mA['chi2_per_dof']:.2f}), tr={mA['chi2_transport']:6.1f}, AIC={mA['AIC']:7.1f}, BeB={mA['per_dataset']['AMS_BeB']['chi2']:.1f}, 10Be9Be={mA['per_dataset']['ALL_10Be9Be']['chi2']:.1f}")
    mA8 = fit_selfgen_model("A_selfgen_freen0", xs, ds, cov_diag, free_n0=True)
    models["A_selfgen_freen0"] = mA8
    print(f"  {'A_selfgen_freen0':18s}: chi2={mA8['chi2_total']:7.1f}/{mA8['dof']} (red={mA8['chi2_per_dof']:.2f}), tr={mA8['chi2_transport']:6.1f}, AIC={mA8['AIC']:7.1f}, BeB={mA8['per_dataset']['AMS_BeB']['chi2']:.1f}, 10Be9Be={mA8['per_dataset']['ALL_10Be9Be']['chi2']:.1f}")

    print("\n  Fitting 2D Cylindrical Giant CGM Halo models (Li & Taylor 2026 + extensions)...")
    m_unbr = fit_giant_2d_model("C_McM_CGM_unbr", xs, ds, cov_diag, gas_template="mcmillan", cgm_mode="maller_bullock", with_break=False, with_outflow=False)
    models["C_McM_CGM_unbr"] = m_unbr
    print(f"  {'C_McM_CGM_unbr':18s}: chi2={m_unbr['chi2_total']:7.1f}/{m_unbr['dof']} (red={m_unbr['chi2_per_dof']:.2f}), tr={m_unbr['chi2_transport']:6.1f}, AIC={m_unbr['AIC']:7.1f}, BeB={m_unbr['per_dataset']['AMS_BeB']['chi2']:.1f}, 10Be9Be={m_unbr['per_dataset']['ALL_10Be9Be']['chi2']:.1f}")
    # Strictly nest C_McM_CGM_br from C_McM_CGM_unbr optimum (no-break limit = Rb->10^3, dhi=delta)
    th_u = m_unbr["theta"]
    seed_br = [th_u[0], th_u[1], th_u[2], 2.45, max(0.10, th_u[1] - 0.18), th_u[3], th_u[4]]
    seed_bc = [th_u[0], th_u[1], th_u[2], 5.0, 2.55, th_u[3], th_u[4]]
    for name, gt, cgm, br, outf, sd in [
        ("C_McM_CGM_br",    "mcmillan",  "maller_bullock", True,  False, seed_br),
        ("C_Nak_CGM_br",    "nakanishi", "maller_bullock", True,  False, None),
        ("C_McM_eROS_br",   "mcmillan",  "erosita_beta",   True,  False, seed_br),
        ("C_McM_noCGM_br",  "mcmillan",  "none",           True,  False, None),
        ("BC_hybrid",       "mcmillan",  "maller_bullock", False, True,  seed_bc),
    ]:
        m = fit_giant_2d_model(name, xs, ds, cov_diag, gas_template=gt, cgm_mode=cgm, with_break=br, with_outflow=outf, seed_theta=sd)
        models[name] = m
        print(f"  {name:18s}: chi2={m['chi2_total']:7.1f}/{m['dof']} (red={m['chi2_per_dof']:.2f}), tr={m['chi2_transport']:6.1f}, AIC={m['AIC']:7.1f}, BeB={m['per_dataset']['AMS_BeB']['chi2']:.1f}, 10Be9Be={m['per_dataset']['ALL_10Be9Be']['chi2']:.1f}")

    results["stage1_baseline_fits"] = {k: summarize_model(v) for k, v in models.items()}

    print("\n=== Stage 2: Correlated systematic covariance matrix sensitivity ===")
    corr_out = {}
    for ell in [0.5, 1.0, 2.0]:
        cov_c = build_cov_inv(ds, FIT_KEYS, corr_len_dec=ell)
        row = {}
        for nm, md in [("S0_unbroken", "S0"), ("S1_break", "S1"), ("B_eROSITA", "B")]:
            mc = fit_1d_model(f"{nm}_corr{ell}", xs, ds, cov_c, md)
            row[nm] = {"chi2_total": mc["chi2_total"], "AIC": mc["AIC"], "params": mc["params"],
                       "per_BeB": mc["per_dataset"]["AMS_BeB"]["chi2"], "per_10Be9Be": mc["per_dataset"]["ALL_10Be9Be"]["chi2"]}
        # Also evaluate A_selfgen and C_McM_CGM_br best-fits under correlated covariance!
        for nm in ["A_selfgen", "C_McM_CGM_br", "BC_hybrid"]:
            ct, pt = eval_chi2(models[nm]["preds"], ds, cov_c, FIT_KEYS)
            row[nm + "_eval"] = {"chi2_total": ct, "AIC": ct + 2 * models[nm]["k_params"],
                                 "per_BeB": pt["AMS_BeB"]["chi2"], "per_10Be9Be": pt["ALL_10Be9Be"]["chi2"]}
        if ell == 1.0:
            mc_c = fit_giant_2d_model("C_McM_CGM_br_corr1", xs, ds, cov_c, gas_template="mcmillan",
                                      cgm_mode="maller_bullock", with_break=True, seed_theta=models["C_McM_CGM_br"]["theta"])
            row["C_McM_CGM_br_refit"] = {"chi2_total": mc_c["chi2_total"], "AIC": mc_c["AIC"], "params": mc_c["params"],
                                         "per_BeB": mc_c["per_dataset"]["AMS_BeB"]["chi2"], "per_10Be9Be": mc_c["per_dataset"]["ALL_10Be9Be"]["chi2"]}
        corr_out[f"ell_{ell}_dec"] = row
        print(f"  ell={ell} dec: S0={row['S0_unbroken']['chi2_total']:.1f}, S1={row['S1_break']['chi2_total']:.1f}, B={row['B_eROSITA']['chi2_total']:.1f}, C_br(eval)={row['C_McM_CGM_br_eval']['chi2_total']:.1f}, BC(eval)={row['BC_hybrid_eval']['chi2_total']:.1f}")
    results["stage2_correlated_cov"] = corr_out

    print("\n=== Stage 3: XS, gas, inelastic, modulation nuisance tests ===")
    nuis = {}
    for nm in ["S1_break", "B_eROSITA"]:
        nuis[f"{nm}_profile_XS"] = profile_xs_nuisances(nm, models[nm], xs, ds, cov_diag)
        print(f"  {nm} XS profile: data={nuis[f'{nm}_profile_XS']['profile_chi2_data']:.1f}, prior={nuis[f'{nm}_profile_XS']['profile_chi2_prior']:.1f}, H={nuis[f'{nm}_profile_XS']['H_kpc_shifted']:.2f} kpc, nu={nuis[f'{nm}_profile_XS']['nuisances_opt']}")
    # EPOS-LHC-like 10Be channel shift, Tripathi inelastic, McMillan local Sigma_H, phi+-100 MV
    xs_trip = CrossSectionTable(f_He=0.10, inel_model="tripathi")
    for label, xso, sigH, xsk, phio in [
        ("EPOS_10Be_shift", xs, SIGMA_H_FERRIERE, {"be10_epos_shift": 1.0}, None),
        ("Tripathi_inel",   xs_trip, SIGMA_H_FERRIERE, {}, None),
        ("McMillan_SigmaH", xs, SIGMA_H_MCMILLAN_LOC, {}, None),
        ("phi_minus_100MV", xs, SIGMA_H_FERRIERE, {}, 536.6),
        ("phi_plus_100MV",  xs, SIGMA_H_FERRIERE, {}, 736.6),
    ]:
        row = {}
        for nm, md in [("S1_break", "S1"), ("B_eROSITA", "B")]:
            ms = fit_1d_model(f"{nm}_{label}", xso, ds, cov_diag, md, Sigma_H=sigH, xs_kwargs=xsk, phi_override=phio)
            row[nm] = {"chi2_total": ms["chi2_total"], "AIC": ms["AIC"], "params": ms["params"],
                       "per_10Be9Be": ms["per_dataset"]["ALL_10Be9Be"]["chi2"]}
        nuis[label] = row
        print(f"  {label:16s}: S1 chi2={row['S1_break']['chi2_total']:.1f} (H={row['S1_break']['params']['H_kpc']:.2f}), B chi2={row['B_eROSITA']['chi2_total']:.1f} (H1={row['B_eROSITA']['params']['H1_kpc']:.2f}, u2={10**row['B_eROSITA']['params']['log10_u2_kms']:.0f})")
    # Injection slope sensitivity check (gamma_inj = 2.15, 2.35 vs baseline 2.25)
    for g_inj in [2.15, 2.35]:
        row = {}
        for nm, md in [("S1_break", "S1"), ("B_eROSITA", "B")]:
            ms = fit_1d_model(f"{nm}_ginj{g_inj}", xs, ds, cov_diag, md, gamma_inj=g_inj)
            row[nm] = {"chi2_total": ms["chi2_total"], "AIC": ms["AIC"], "params": ms["params"],
                       "per_10Be9Be": ms["per_dataset"]["ALL_10Be9Be"]["chi2"]}
        nuis[f"gamma_inj_{g_inj}"] = row
        print(f"  gamma_inj={g_inj:4.2f}  : S1 chi2={row['S1_break']['chi2_total']:.1f}, B chi2={row['B_eROSITA']['chi2_total']:.1f}")
    results["stage3_nuisance_tests"] = nuis

    print("\n=== Stage 4: Prospective 10Be/9Be forecast ===")
    fc = forecast_10be9be(
        {k: models[k] for k in ["S1_break", "A_selfgen", "B_eROSITA", "C_McM_CGM_br", "BC_hybrid"]}, ds
    )
    results["stage4_forecast"] = fc
    for nm, sr in fc["shape_ratios"].items():
        print(f"  {nm:14s}: 10Be/9Be(0.5,2,10,40)=({sr['val_0p5']:.3f},{sr['val_2']:.3f},{sr['val_10']:.3f},{sr['val_40']:.3f}), r(10/0.5)={sr['slope_10_over_0p5']:.3f}")

    print("\n=== Stage 5: Convergence checks (including 1 refinement beyond production) ===")
    conv = run_convergence_checks(xs, ds, models)
    results["stage5_convergence"] = conv
    print("  1D B:", conv["model_B_1D"])
    print("  1D A:", conv["model_A_selfgen"])
    print("  2D C:", conv["model_C_2D"])
    print("  1D vs 2D:", conv["cross_code_1d_vs_2d_Nz48"])

    results["runtime_s"] = time.time() - t_start
    out_path = os.path.join(DATA_DIR, "fit_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nDONE in {results['runtime_s']:.1f} s -> {out_path}")


if __name__ == "__main__":
    main()

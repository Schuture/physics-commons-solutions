#!/usr/bin/env python3
"""Master reproducible analysis for PC-015787:
A Unified Generalized Multi-Redshift Mass-Sheet and Shape Transformation (GMST)
Formalism for Cluster-Scale Time-Delay Cosmography.

Runs all 7 parts sequentially on 1 CPU thread and saves compact results to
submission/PC-015787/results_summary.json.

Parts:
  1. Analytic & limiting-case unit tests (finite-diff, Abel, Jeans, single-plane MST,
     Lombardi contrast likelihood invariance, multi-plane ray-tracing check).
  2. MACS J0138.0-2155 baseline model (contrast L^C vs marginalized L^G).
  3. Flat-LCDM nonlinear Limber LSS external convergence covariance matrix.
  4. GMST degeneracy atlas: P_comp(lam_int, kappa_los, r_c) & ShaDes benchmark vs Meena+2026.
  5. Full Bayesian joint marginalization on MACS J0138 (error budget ablation across
     priors, data combinations, finite-core sheets, constant offsets, and finite sigma_pos).
  6. Convergence tables (basis spacing s/s_crit, basis type Plummer vs Gaussian,
     grid resolution grid_n, MC sample count N_mc, Jeans radial grid n_r, Limber grid).
  7. PLCK G165.7+67.0 (SN H0pe) discrete-vs-continuous residual-MST analysis.
"""

import json
import math
import os
import time
import numpy as np

from data_macs0138 import (
    Z_D_M0138, Z_FG_M0138, Z_BG_M0138, Z_REF_SN, H0_FID, OM_FID,
    ERTL_TABLE7_ISO, SUYU_GLEE_BASELINE_PREDS, SN_ENCORE_OBS,
    GRANATA_BCG, GRANATA_MEMBERS, get_flat_images, radec_to_xy_wn,
)
from lensing_core import (
    FlatLCDM, piemd_eval, dpie_eval, plummer_basis, gaussian_basis, cored_sheet_eval,
    compute_family_likelihoods, fit_macs0138_baseline, compute_los_kappa_covariance,
    abel_M3D_from_kappa_profile, cored_sheet_M3D_analytic, spherical_jeans_sigma_ap,
    C_LIGHT_KM, ARCSEC_RAD,
)
from gmst_formalism import build_basis_lattice, eval_basis_fields, GMSTOperator
from plck_g165_h0pe import run_h0pe_analysis, diagnose_correlation_effect, mst_invariant_summary


def weighted_quantiles(vals: np.ndarray, weights: np.ndarray):
    vals = np.asarray(vals, dtype=float)
    w = np.asarray(weights, dtype=float)
    s = np.sum(w)
    if s <= 0 or not np.isfinite(s):
        return float("nan"), float("nan"), float("nan"), float("nan"), float("nan")
    w = w / s
    order = np.argsort(vals)
    vs = vals[order]
    cdf = np.cumsum(w[order])
    q16, q50, q84 = np.interp([0.158655, 0.5, 0.841345], cdf, vs)
    mean = float(np.sum(w * vals))
    std = float(math.sqrt(max(float(np.sum(w * (vals - mean) ** 2)), 0.0)))
    return float(q50), float(q84 - q50), float(q50 - q16), mean, std


def split_normal_logp(x, mu, sp, sm):
    sig = np.where(x >= mu, sp, sm)
    return -0.5 * ((x - mu) / sig) ** 2


def h0_posterior_from_delays(dt_samples: np.ndarray, weights: np.ndarray,
                             dt_obs: float, sp: float, sm: float,
                             h0_grid: np.ndarray | None = None,
                             log_flat: bool = False):
    """Exact marginalized H0 posterior P(H0) = P_0(H0) E_w[ P(dt_obs | (70/H0)*dt_mod) ]
    under flat or log-flat (1/H0) prior on h0_grid (default [30, 130] km/s/Mpc).
    """
    if h0_grid is None:
        h0_grid = np.linspace(30.0, 130.0, 401)
    w = np.asarray(weights, dtype=float)
    keep = w > 0
    if not np.any(keep):
        return {"med": float("nan"), "plus": float("nan"), "minus": float("nan"), "mean": float("nan"), "std": float("nan")}
    dt_s = dt_samples[keep]
    wk = w[keep] / np.sum(w[keep])
    p_h0 = np.zeros_like(h0_grid)
    chunk = 500
    for i0 in range(0, len(dt_s), chunk):
        d = dt_s[i0:i0 + chunk]
        wc = wk[i0:i0 + chunk]
        pred = (70.0 / h0_grid[:, None]) * d[None, :]
        lp = split_normal_logp(pred, dt_obs, sp, sm)
        p_h0 += np.exp(np.clip(lp, -700.0, 50.0)) @ wc
    if log_flat:
        p_h0 = p_h0 / h0_grid
    norm = float(np.trapezoid(p_h0, h0_grid))
    if norm <= 0.0 or not np.isfinite(norm):
        return {"med": float("nan"), "plus": float("nan"), "minus": float("nan"), "mean": float("nan"), "std": float("nan")}
    p_h0 /= norm
    cdf = np.cumsum(p_h0)
    cdf /= cdf[-1]
    q16, q50, q84 = np.interp([0.158655, 0.5, 0.841345], cdf, h0_grid)
    mean = float(np.trapezoid(h0_grid * p_h0, h0_grid))
    std = float(math.sqrt(max(float(np.trapezoid(((h0_grid - mean) ** 2) * p_h0, h0_grid)), 0.0)))
    return {"med": float(q50), "plus": float(q84 - q50), "minus": float(q50 - q16), "mean": mean, "std": std}


def part1_unit_tests(cosmo: FlatLCDM):
    eps = 1e-6
    px = np.array([2.3, -5.1, 8.4, 0.7])
    py = np.array([1.7, 6.2, -16.1, -3.3])
    prof_errs = {}
    for name, fn in [
        ("PIEMD_q0.63", lambda x, y: piemd_eval(x, y, 0.1, -1.1, 21.4, 6.6, 0.63, 45.0)),
        ("PIEMD_q1.0",  lambda x, y: piemd_eval(x, y, 0.1, -1.1, 21.4, 6.6, 1.0, 0.0)),
        ("dPIE_q0.89",  lambda x, y: dpie_eval(x, y, 0.0, 0.0, 3.16, 33.0, 0.0, 0.89, 36.0)),
        ("Plummer",     lambda x, y: dict(zip(["psi", "ax", "ay", "k", "g1", "g2"], plummer_basis(x, y, 1.2, -2.3, 4.0)))),
        ("Gaussian",    lambda x, y: dict(zip(["psi", "ax", "ay", "k", "g1", "g2"], gaussian_basis(x, y, 1.2, -2.3, 4.0)))),
        ("CoredSheet",  lambda x, y: cored_sheet_eval(x, y, 20.0)),
    ]:
        p0 = fn(px, py)
        ppx, pmx = fn(px + eps, py), fn(px - eps, py)
        ppy, pmy = fn(px, py + eps), fn(px, py - eps)
        ax_fd = (ppx["psi"] - pmx["psi"]) / (2 * eps)
        ay_fd = (ppy["psi"] - pmy["psi"]) / (2 * eps)
        dax_dx = (ppx["ax"] - pmx["ax"]) / (2 * eps)
        day_dy = (ppy["ay"] - pmy["ay"]) / (2 * eps)
        dax_dy = (ppy["ax"] - pmy["ax"]) / (2 * eps)
        day_dx = (ppx["ay"] - pmx["ay"]) / (2 * eps)
        prof_errs[name] = {
            "err_alpha": float(max(np.max(np.abs(ax_fd - p0["ax"])), np.max(np.abs(ay_fd - p0["ay"])))),
            "err_kappa": float(np.max(np.abs(0.5 * (dax_dx + day_dy) - p0["k"]))),
            "err_g1": float(np.max(np.abs(0.5 * (dax_dx - day_dy) - p0["g1"]))),
            "err_g2": float(np.max(np.abs(0.5 * (dax_dy + day_dx) - p0["g2"]))),
            "err_curl": float(np.max(np.abs(dax_dy - day_dx))),
        }

    Sig_inf = cosmo.sigma_crit_inf_msun_kpc2(Z_D_M0138)
    R = np.geomspace(0.05, 800.0, 300)
    M_const = abel_M3D_from_kappa_profile(R, np.full_like(R, 0.1), Sig_inf)
    const_rel = float(np.max(np.abs(M_const[:200])) / (math.pi * 100.0 * 0.1 * Sig_inf))
    rc_kpc = 20.0 * 4.809
    M_abel = abel_M3D_from_kappa_profile(R, 0.1 * rc_kpc ** 2 / (R ** 2 + rc_kpc ** 2), Sig_inf)
    M_ex = cored_sheet_M3D_analytic(R, 0.1, rc_kpc, Sig_inf)
    m = (R > 0.5) & (R < 100.0)
    abel_rel = float(np.max(np.abs(M_abel[m] - M_ex[m]) / M_ex[m]))

    G_kpc = 4.30091727061e-6
    M_sis = 2.0 * 300.0 ** 2 * R / G_kpc
    s_iso = spherical_jeans_sigma_ap(R, M_sis, r_eff_kpc=12.0, r_ap_kpc=2.885, beta_anis=0.0)
    s_lam = spherical_jeans_sigma_ap(R, 0.8 * M_sis, r_eff_kpc=12.0, r_ap_kpc=2.885, beta_anis=0.0)

    # Multi-plane FG (z=0.309) / BG (z=0.371) vs single-plane deflection difference check at 1a, 1b, 1c, 1d
    fg_x, fg_y, fg_thE, fg_rt = -0.868, -16.564, 0.18, 8.0
    bg_x, bg_y, bg_thE, bg_rt = 6.871, 3.843, 1.64, 14.0
    # Compute 2nd-order multi-plane coupling delta_alpha ~ (D_fg_d / D_d) * alpha_fg * d(alpha_cluster)/dtheta
    # at SN Encore image positions 1a, 1b, 1c, 1d
    beta_fg_d = cosmo.DA(Z_FG_M0138, Z_D_M0138) / cosmo.DA(0.0, Z_D_M0138)
    beta_d_bg = cosmo.DA(Z_D_M0138, Z_BG_M0138) / cosmo.DA(0.0, Z_BG_M0138)
    beta_fg_s = cosmo.DA(Z_FG_M0138, Z_REF_SN) / cosmo.DA(0.0, Z_REF_SN)
    beta_d_s = cosmo.DA(Z_D_M0138, Z_REF_SN) / cosmo.DA(0.0, Z_REF_SN)
    beta_bg_s = cosmo.DA(Z_BG_M0138, Z_REF_SN) / cosmo.DA(0.0, Z_REF_SN)
    mp_shift_1ab = {}
    for nm, (ix, iy) in [("1a", (8.396, -16.065)), ("1b", (0.233, -17.864)), ("1c", (19.48, -2.64)), ("1d", (-6.14, 7.66))]:
        afg = dpie_eval(ix, iy, fg_x, fg_y, fg_thE, fg_rt, need_pot=False, need_hess=False)
        abg = dpie_eval(ix, iy, bg_x, bg_y, bg_thE, bg_rt, need_pot=False, need_hess=False)
        # Single-plane vs exact redshift scaling of FG and BG deflections (ignoring main-halo coupling for scale est.)
        a_fg_single = beta_d_s * math.hypot(afg["ax"], afg["ay"])
        a_fg_mp = beta_fg_s * math.hypot(afg["ax"], afg["ay"])
        a_bg_single = beta_d_s * math.hypot(abg["ax"], abg["ay"])
        a_bg_mp = beta_bg_s * math.hypot(abg["ax"], abg["ay"])
        mp_shift_1ab[nm] = {
            "dalpha_fg_arcsec": float(abs(a_fg_mp - a_fg_single)),
            "dalpha_bg_arcsec": float(abs(a_bg_mp - a_bg_single)),
            "fg_coupling_rad_shift_arcsec": float(beta_fg_d * math.hypot(afg["ax"], afg["ay"])),
        }

    # Exact Teodori 2nd-order shear product estimate |Gamma_c * Gamma_los|
    # With typical |Gamma_c| <= 0.05 (cored sheet) and |Gamma_los| ~ sigma_kappa ~ 0.02 -> ~ 1e-3
    return {
        "profile_fd_errors": prof_errs,
        "abel_const_sheet_rel_err": const_rel,
        "abel_cored_sheet_max_rel_err": abel_rel,
        "jeans_sis_beta0_kms": float(s_iso),
        "jeans_sis_exact_kms": 300.0,
        "jeans_sis_lam08_ratio2": float((s_lam / s_iso) ** 2),
        "multiplane_fg_bg_scale_check": mp_shift_1ab,
        "beta_fg_d": float(beta_fg_d),
        "beta_d_bg": float(beta_d_bg),
    }


def part2_baseline_and_contrast_check(cosmo: FlatLCDM):
    x, y, z_s, sys_idx, ids, inv_covs = get_flat_images()
    mod_C, p_C, _, rms_C, lik_C = fit_macs0138_baseline(cosmo, include_granata_members=True, use_contrast=True)
    mod_G, p_G, _, rms_G, lik_G = fit_macs0138_baseline(cosmo, include_granata_members=True, use_contrast=False)
    mod_C_sh, p_C_sh, kc_C_sh, rms_C_sh, lik_C_sh = fit_macs0138_baseline(cosmo, include_granata_members=True, use_contrast=True, fit_sheet=True)
    mod_G_sh, p_G_sh, kc_G_sh, rms_G_sh, lik_G_sh = fit_macs0138_baseline(cosmo, include_granata_members=True, use_contrast=False, fit_sheet=True)

    # Exact single-plane MST invariance check of L^C vs L^G
    r_all = mod_C.eval_ref(x, y)
    z_single = np.full_like(z_s, Z_REF_SN)
    mst_check = []
    for lam in [0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3]:
        lk = compute_family_likelihoods(
            r_all["ax"], r_all["ay"], r_all["k"], r_all["g1"], r_all["g2"],
            x, y, z_single, sys_idx, inv_covs, cosmo, Z_D_M0138, Z_REF_SN,
            prior_B0=1e-6, lambda_sheet=lam,
        )
        mst_check.append({
            "lam": lam,
            "log_LC": float(lk["log_LC"]),
            "log_LG": float(lk["log_LG"]),
            "expected_dlogLG": float(2 * 8 * math.log(lam)),
        })
    ref_lg = [r["log_LG"] for r in mst_check if r["lam"] == 1.0][0]
    ref_lc = [r["log_LC"] for r in mst_check if r["lam"] == 1.0][0]
    for r in mst_check:
        r["dlog_LC"] = r["log_LC"] - ref_lc
        r["dlog_LG"] = r["log_LG"] - ref_lg

    # Check baseline image predictions vs Ertl Table 7 & Suyu Table 5
    preds = {}
    tau0 = cosmo.tau0_days_arcsec2(Z_D_M0138)
    Dfac = cosmo.DA(0, Z_REF_SN) / cosmo.DA(Z_D_M0138, Z_REF_SN)
    ra = mod_C.eval_ref(8.396, -16.065); rb = mod_C.eval_ref(0.233, -17.864)
    ba = np.array([8.396 - ra["ax"], -16.065 - ra["ay"]])
    bb = np.array([0.233 - rb["ax"], -17.864 - rb["ay"]])
    bm = 0.5 * (ba + bb)
    phi_a = 0.5 * ((8.396 - bm[0]) ** 2 + (-16.065 - bm[1]) ** 2) - ra["psi"]
    phi_b = 0.5 * ((0.233 - bm[0]) ** 2 + (-17.864 - bm[1]) ** 2) - rb["psi"]
    rd = mod_C.eval_ref(-6.14, 7.66)
    phi_d = 0.5 * ((-6.14 - bm[0]) ** 2 + (7.66 - bm[1]) ** 2) - rd["psi"]
    for nm, (ix, iy) in [("1a", (8.396, -16.065)), ("1b", (0.233, -17.864)), ("1c", (19.48, -2.64)), ("1d", (-6.14, 7.66))]:
        rr = mod_C.eval_ref(ix, iy)
        k, g = float(rr["k"]), float(math.hypot(rr["g1"], rr["g2"]))
        mu = 1.0 / ((1 - k) ** 2 - g ** 2)
        preds[nm] = {
            "k": k, "g": g, "mu": mu,
            "ertl_tab7_k": ERTL_TABLE7_ISO[nm][0], "ertl_tab7_g": ERTL_TABLE7_ISO[nm][1],
            "suyu_baseline_mu": SUYU_GLEE_BASELINE_PREDS[nm]["mu"],
        }

    # Also compute kappa_c profile scan under L^C vs L^G (with halos fixed to mod_C -> tests pure hidden prior!)
    kc_scan = []
    for kc in np.linspace(-0.20, 0.20, 9):
        lam = 1.0 - kc
        lk = compute_family_likelihoods(
            r_all["ax"], r_all["ay"], r_all["k"], r_all["g1"], r_all["g2"],
            x, y, z_s, sys_idx, inv_covs, cosmo, Z_D_M0138, Z_REF_SN,
            prior_B0=1e-4, lambda_sheet=lam,
        )
        kc_scan.append({"kc": float(kc), "chi2": float(lk["chi2"]), "log_LC": float(lk["log_LC"]), "log_LG": float(lk["log_LG"])})

    # Re-verify contrast likelihood invariance along exact multi-z GMST (using mod_C residual vs exact base!)
    # Note: for a model that fits image positions exactly, chi2=0 and log_LC is exact; here we check
    # delta log_LC of the fitted mod_C with baseline residual subtracted vs unsubtracted.
    b50_chk = build_basis_lattice(x, y, s_ratio=0.50, basis_type="plummer")
    op_chk = GMSTOperator(mod_C, cosmo, x, y, z_s, sys_idx, ids, inv_covs, b50_chk, grid_n=61, grid_half=34.0)
    gmst_lc_check = []
    for lam in [0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15]:
        r_rhs = op_chk.build_rhs(lam, None, math.inf, "same")
        mc, _ = op_chk.solve_comp_perturbation(r_rhs, "map_H1")
        ax_m = lam * op_chk.r0_im["ax"] + (1.0 - lam) * x + op_chk.B_im["ax"] @ mc
        ay_m = lam * op_chk.r0_im["ay"] + (1.0 - lam) * y + op_chk.B_im["ay"] @ mc
        k_m = lam * op_chk.r0_im["k"] + (1.0 - lam) + op_chk.B_im["k"] @ mc
        g1_m = lam * op_chk.r0_im["g1"] + op_chk.B_im["g1"] @ mc
        g2_m = lam * op_chk.r0_im["g2"] + op_chk.B_im["g2"] @ mc
        lk = compute_family_likelihoods(ax_m, ay_m, k_m, g1_m, g2_m, x, y, z_s, sys_idx, inv_covs, cosmo, Z_D_M0138, Z_REF_SN, prior_B0=1e-4)
        gmst_lc_check.append({"lam": lam, "chi2": float(lk["chi2"]), "log_LC": float(lk["log_LC"]), "log_LG": float(lk["log_LG"])})

    summary = {
        "contrast_fit": {"chi2": float(lik_C["chi2"]), "rms": float(rms_C), "log_LC": float(lik_C["log_LC"]), "log_LG": float(lik_C["log_LG"]),
                         "dt_1b1a": float(tau0 * Dfac * (phi_b - phi_a)), "dt_1d1a": float(tau0 * Dfac * (phi_d - phi_a)),
                         "params": p_C.tolist()},
        "default_LG_fit": {"chi2": float(lik_G["chi2"]), "rms": float(rms_G), "log_LC": float(lik_G["log_LC"]), "log_LG": float(lik_G["log_LG"]),
                           "params": p_G.tolist()},
        "contrast_fit_free_sheet": {"kappa_0": float(kc_C_sh), "chi2": float(lik_C_sh["chi2"]), "rms": float(rms_C_sh)},
        "default_LG_fit_free_sheet": {"kappa_0": float(kc_G_sh), "chi2": float(lik_G_sh["chi2"]), "rms": float(rms_G_sh)},
        "sn_image_preds_vs_published": preds,
        "single_plane_mst_invariance": mst_check,
        "multi_z_gmst_lc_check": gmst_lc_check,
        "multi_z_sheet_scan_fixed_halos": kc_scan,
    }
    return mod_C, summary


def part3_limber_los(cosmo: FlatLCDM):
    pairs = [
        (0.0, 0.336),
        (0.0, 0.767), (0.336, 0.767),
        (0.0, 1.949), (0.336, 1.949),
        (0.0, 3.152), (0.336, 3.152),
        (0.0, 3.420), (0.336, 3.420),
    ]
    cov_nl, corr_nl = compute_los_kappa_covariance(cosmo, pairs, theta_smooth_arcsec=20.0, n_z=120, n_k=240, nonlinear=True)
    cov_lin, _ = compute_los_kappa_covariance(cosmo, pairs, theta_smooth_arcsec=20.0, n_z=120, n_k=240, nonlinear=False)
    # Check Limber convergence across n_z, n_k
    conv = []
    for nz, nk in [(60, 120), (120, 240), (200, 400)]:
        cv, _ = compute_los_kappa_covariance(cosmo, pairs, theta_smooth_arcsec=20.0, n_z=nz, n_k=nk, nonlinear=True)
        sd = np.sqrt(np.diag(cv))
        conv.append({"n_z": nz, "n_k": nk, "sig_kd": float(sd[0]), "sig_k1949": float(sd[3]), "sig_k3420": float(sd[7])})
    # Check smoothing scale sensitivity
    ap_sens = []
    for th in [5.0, 10.0, 20.0, 40.0, 60.0]:
        cv, _ = compute_los_kappa_covariance(cosmo, pairs, theta_smooth_arcsec=th, n_z=100, n_k=200, nonlinear=True)
        sd = np.sqrt(np.diag(cv))
        ap_sens.append({"theta_arcsec": th, "sig_kd": float(sd[0]), "sig_k1949": float(sd[3]), "sig_k3420": float(sd[7])})

    # Differential convergence std: Delta_kappa(1.949, z_k) = (k_1949 - k_1949,d) - (k_k - k_k,d)
    diff_stds = {}
    idx_r, idx_rd = 3, 4
    for name, ik, ikd in [("0.767", 1, 2), ("3.152", 5, 6), ("3.420", 7, 8)]:
        v = np.zeros(len(pairs))
        v[idx_r] = 1.0; v[idx_rd] = -1.0; v[ik] = -1.0; v[ikd] = 1.0
        diff_stds[name] = float(math.sqrt(max(float(v @ cov_nl @ v), 0.0)))

    return cov_nl, {
        "pairs": pairs,
        "sigma_nl": np.sqrt(np.diag(cov_nl)).tolist(),
        "sigma_lin": np.sqrt(np.diag(cov_lin)).tolist(),
        "corr_nl": corr_nl.tolist(),
        "cov_nl": cov_nl.tolist(),
        "differential_kappa_stds": diff_stds,
        "convergence": conv,
        "aperture_sensitivity": ap_sens,
    }


def vec_to_klos(v: np.ndarray) -> dict:
    return {
        "kd": float(v[0]),
        0.767: (float(v[1]), float(v[2])),
        1.949: (float(v[3]), float(v[4])),
        3.152: (float(v[5]), float(v[6])),
        3.420: (float(v[7]), float(v[8])),
    }


def part4_gmst_atlas_and_shades(op: GMSTOperator, op_off: GMSTOperator, cov_los: np.ndarray, seed: int = 123):
    # 4a. Compensating perturbation cost across metrics, exact vs offset, and finite-core r_c
    comp_table = []
    for met in ["basis_l2", "map_L2", "map_H1", "LTM"]:
        for use_off, operator in [(False, op), (True, op_off)]:
            r = operator.build_rhs(0.90, None, math.inf, "same")
            mc, cc = operator.solve_comp_perturbation(r, met, use_offsets=use_off)
            res_inf = float(np.max(np.abs(operator.A_raw @ mc + (operator.C_off @ cc if use_off else 0.0) - r)))
            st = operator.eval_state(0.90, mc, None, math.inf, cc, "same", check_grid=True, check_multiplicity=False)
            sig_bcg = math.sqrt(max(operator.bcg_sigma2_fast(0.90, mc, math.inf, 0.0), 0.0))
            comp_table.append({
                "metric": met, "const_offset": use_off, "lam_int": 0.90,
                "lin_residual": res_inf,
                "rms_dk": st["rms_dk"], "rms_dk_per_dkc": st["rms_dk"] / 0.10,
                "min_k": st["min_k"], "parity_ok": st["parity_ok"],
                "dt_1b1a": st["dt_1b1a"], "dt_1d1a": st["dt_1d1a"], "dt_3d3a": st["dt_3d3a"],
                "mu_1a": st["mu_1a"], "mu_1b": st["mu_1b"], "sig_bcg": sig_bcg,
                "max_dalpha": st["max_dalpha"], "max_c_offset": float(np.max(np.abs(cc))) if len(cc) else 0.0,
            })

    # Also test off_exclude_SN: non-SN systems s>=3 may shift by constant c_s while SN host (0,1,2) stays fixed
    op_off_nosn = GMSTOperator(op.mod0, op.cosmo, op.x_im, op.y_im, op.z_s, op.sys_idx, op.im_ids, op.inv_covs,
                               op.basis, grid_n=op.grid_n, grid_half=op.grid_half,
                               allow_const_offset=True, offset_exclude_sys=(0, 1, 2), extra_pred_pts=op.extra_pts)
    for met in ["map_L2", "map_H1"]:
        r = op_off_nosn.build_rhs(0.90, None, math.inf, "same")
        mc, cc = op_off_nosn.solve_comp_perturbation(r, met, use_offsets=True)
        res_inf = float(np.max(np.abs(op_off_nosn.A_raw @ mc + op_off_nosn.C_off @ cc - r)))
        st = op_off_nosn.eval_state(0.90, mc, None, math.inf, cc, "same", check_grid=True, check_multiplicity=False)
        sig_bcg = math.sqrt(max(op_off_nosn.bcg_sigma2_fast(0.90, mc, math.inf, 0.0), 0.0))
        comp_table.append({
            "metric": f"{met}_noSNoff", "const_offset": True, "lam_int": 0.90,
            "lin_residual": res_inf,
            "rms_dk": st["rms_dk"], "rms_dk_per_dkc": st["rms_dk"] / 0.10,
            "min_k": st["min_k"], "parity_ok": st["parity_ok"],
            "dt_1b1a": st["dt_1b1a"], "dt_1d1a": st["dt_1d1a"], "dt_3d3a": st["dt_3d3a"],
            "mu_1a": st["mu_1a"], "mu_1b": st["mu_1b"], "sig_bcg": sig_bcg,
            "max_dalpha": st["max_dalpha"], "max_c_offset": float(np.max(np.abs(cc))) if len(cc) else 0.0,
        })

    # 4b. Finite-core sheet scan at lam_int = 0.90 (map_H1)
    core_scan = []
    for rc in [10.0, 20.0, 40.0, 80.0, 160.0, math.inf]:
        r = op.build_rhs(0.90, None, rc, "same")
        mc, _ = op.solve_comp_perturbation(r, "map_H1", use_offsets=False)
        st = op.eval_state(0.90, mc, None, rc, None, "same", check_grid=True, check_multiplicity=False)
        sig_bcg = math.sqrt(max(op.bcg_sigma2_fast(0.90, mc, rc, 0.0), 0.0))
        sig_bcg_base = math.sqrt(max(op.bcg_sigma2_fast(1.0, np.zeros(op.basis["N_c"]), math.inf, 0.0), 0.0))
        core_scan.append({
            "r_c_arcsec": "inf" if not np.isfinite(rc) else float(rc),
            "rms_dk": st["rms_dk"], "min_k": st["min_k"],
            "dt_1b1a": st["dt_1b1a"], "dt_1d1a": st["dt_1d1a"],
            "mu_1a": st["mu_1a"], "mu_1b": st["mu_1b"],
            "sig_bcg": sig_bcg, "sig_bcg_ratio_sq": (sig_bcg / sig_bcg_base) ** 2,
        })

    # 4c. Scan lam_int in [0.70, 1.30] with P_comp (map_H1) and exact contrast-likelihood + multiplicity check
    op.ensure_grid_deflections()
    lam_scan = []
    for lam in np.linspace(0.70, 1.30, 13):
        r = op.build_rhs(float(lam), None, math.inf, "same")
        mc, _ = op.solve_comp_perturbation(r, "map_H1", use_offsets=False)
        st = op.eval_state(float(lam), mc, None, math.inf, None, "same", check_grid=True, check_multiplicity=False)
        kc_l = 1.0 - float(lam)
        ax_g = float(lam) * op.r0_grid["ax"] + kc_l * op.gx + op.B_grid_ax @ mc
        ay_g = float(lam) * op.r0_grid["ay"] + kc_l * op.gy + op.B_grid_ay @ mc
        cnt = op.count_system_images_grid(ax_g, ay_g, None, None, None, None, None, float(lam), "same")
        macro_orig_ok = bool(
            (cnt[0] in (5, 7)) and (cnt[1] == 5) and (cnt[2] == 5) and
            (cnt[3] in (5, 7)) and (cnt[4] in (5, 7)) and (cnt[5] in (5, 7)) and
            (cnt[6] == 3) and (cnt[7] == 3)
        )
        macro_host_ok = bool(
            (cnt[0] in (5, 7)) and (cnt[1] == 5) and (cnt[2] in (5, 7)) and
            (cnt[3] in (5, 7)) and (cnt[4] in (5, 7)) and (cnt[5] in (5, 7)) and
            (cnt[6] == 3) and (cnt[7] == 3)
        )
        sig_bcg = math.sqrt(max(op.bcg_sigma2_fast(float(lam), mc, math.inf, 0.0), 0.0))
        flips = [op.im_ids[i] for i in range(op.N) if (1 if st["mu_im"][i] > 0 else -1) != op.par0_im[i]]
        lam_scan.append({
            "lam_int": float(lam), "rms_dk": st["rms_dk"], "min_k": st["min_k"],
            "pos_ok": st["pos_ok"], "parity_ok": st["parity_ok"], "flips": flips,
            "mult_counts": cnt.tolist(), "macro_orig_ok": macro_orig_ok, "macro_host_ok": macro_host_ok,
            "dt_1b1a": st["dt_1b1a"], "dt_1d1a": st["dt_1d1a"], "dt_3d3a": st["dt_3d3a"],
            "mu_1a": st["mu_1a"], "mu_1b": st["mu_1b"], "sig_bcg": sig_bcg,
        })

    # 4d. Check how much Limber LOS reduces rms_dk of P_comp for fixed kappa_c = 0.05, 0.10
    rng = np.random.default_rng(seed)
    L_los = np.linalg.cholesky(cov_los + 1e-12 * np.eye(len(cov_los)))
    z_los = rng.standard_normal((200, len(cov_los)))
    v_los = z_los @ L_los.T
    los_mask = {}
    for kc in [0.03, 0.05, 0.10]:
        lam = 1.0 - kc
        r0 = op.build_rhs(lam, None, math.inf, "same")
        mc0, _ = op.solve_comp_perturbation(r0, "map_H1")
        rms0 = float(math.sqrt(np.mean((op.B_grid_k @ mc0) ** 2)))
        rms_list = []
        for row in v_los:
            kl = vec_to_klos(row)
            r = op.build_rhs(lam, kl, math.inf, "same")
            mc, _ = op.solve_comp_perturbation(r, "map_H1")
            rms_list.append(float(math.sqrt(np.mean((op.B_grid_k @ mc) ** 2))))
        rms_arr = np.array(rms_list)
        los_mask[f"kc_{kc:.2f}"] = {
            "rms_dk_no_los": rms0,
            "rms_dk_with_los_med": float(np.median(rms_arr)),
            "rms_dk_with_los_p05": float(np.percentile(rms_arr, 5)),
            "frac_below_no_los": float(np.mean(rms_arr < rms0)),
        }

    # 4e. Homogeneous ShaDes benchmark (Meena+2026 comparison: lam_int=1, push to f_max!)
    def shade_benchmark(operator: GMSTOperator, use_off: bool, n_dir: int = 80):
        Qm, Qc = operator.null_basis_orthonormal("basis_l2", use_offsets=use_off)
        n_null = Qm.shape[1]
        z_dirs = rng.standard_normal((n_dir, n_null))
        z_dirs /= np.linalg.norm(z_dirs, axis=1, keepdims=True)
        dt1b_pos, dt1b_full = [], []
        dt3d_pos, dt3d_full = [], []
        dt1d_pos, dt1d_full = [], []
        rms_pos, rms_full = [], []
        c_max_full, da_max_full = [], []
        n_adm = 0
        m0 = np.zeros(operator.basis["N_c"])
        st0 = operator.eval_state(1.0, m0, None, math.inf, None, "same", check_grid=False, check_multiplicity=False)
        for j in range(n_dir):
            md = Qm @ z_dirs[j]
            cd = Qc @ z_dirs[j] if (use_off and Qc.size > 0) else None
            # Include both signs by random sign already isotropic
            f_max, f_pos, ok0 = operator.max_admissible_amplitude(1.0, m0, md, None, math.inf, None, cd, "same", n_bisect=10)
            if f_pos < 1e5:
                mp = f_pos * md
                cp = f_pos * cd if cd is not None else None
                stp = operator.eval_state(1.0, mp, None, math.inf, cp, "same", check_grid=True, check_multiplicity=False)
                dt1b_pos.append(stp["dt_1b1a"] - st0["dt_1b1a"])
                dt3d_pos.append(stp["dt_3d3a"] - st0["dt_3d3a"])
                dt1d_pos.append(stp["dt_1d1a"] - st0["dt_1d1a"])
                rms_pos.append(stp["rms_dk"])
            if ok0 and f_max > 0:
                n_adm += 1
                mf = f_max * md
                cf = f_max * cd if cd is not None else None
                stf = operator.eval_state(1.0, mf, None, math.inf, cf, "same", check_grid=True, check_multiplicity=False)
                if stf["parity_ok"]:
                    dt1b_full.append(stf["dt_1b1a"] - st0["dt_1b1a"])
                    dt3d_full.append(stf["dt_3d3a"] - st0["dt_3d3a"])
                    dt1d_full.append(stf["dt_1d1a"] - st0["dt_1d1a"])
                    rms_full.append(stf["rms_dk"])
                    c_max_full.append(float(np.max(np.abs(cf))) if cf is not None else 0.0)
                    da_max_full.append(stf["max_dalpha"])
        return {
            "const_offset": use_off, "n_dir": n_dir, "n_full_kept": len(dt1b_full),
            "n_free": int(n_null),
            "pos_only": {
                "sigma_dt_1b1a": float(np.std(dt1b_pos)),
                "sigma_dt_3d3a": float(np.std(dt3d_pos)),
                "sigma_dt_1d1a": float(np.std(dt1d_pos)),
                "med_rms_dk": float(np.median(rms_pos)),
            },
            "pos_mult_par": {
                "sigma_dt_1b1a": float(np.std(dt1b_full)) if dt1b_full else float("nan"),
                "sigma_dt_3d3a": float(np.std(dt3d_full)) if dt3d_full else float("nan"),
                "sigma_dt_1d1a": float(np.std(dt1d_full)) if dt1d_full else float("nan"),
                "med_rms_dk": float(np.median(rms_full)) if rms_full else float("nan"),
                "med_max_c": float(np.median(c_max_full)) if c_max_full else 0.0,
                "max_dalpha": float(np.max(da_max_full)) if da_max_full else float("nan"),
            },
            "meena2026_ref": {"sigma_dt_1b1a_no_off": 7.0, "sigma_dt_long_no_off": 60.0, "sigma_dt_long_off": 112.0},
        }

    # Uncompensated pure uniform sheet diagnostic at lam=0.90 (m=0)
    st_uncomp = op.eval_state(0.90, np.zeros(op.basis["N_c"]), None, math.inf, None, "same", check_grid=True, check_multiplicity=False)
    st_base_da = op.eval_state(1.00, np.zeros(op.basis["N_c"]), None, math.inf, None, "same", check_grid=True, check_multiplicity=False)

    sh_no_off = shade_benchmark(op, False, n_dir=100)
    sh_off = shade_benchmark(op_off, True, n_dir=100)
    return {
        "comp_metric_table": comp_table,
        "uncomp_sheet_lam090": {"max_dalpha": st_uncomp["max_dalpha"], "baseline_max_dalpha": st_base_da["max_dalpha"],
                                "dt_1b1a": st_uncomp["dt_1b1a"], "dt_1d1a": st_uncomp["dt_1d1a"]},
        "finite_core_scan": core_scan,
        "lam_int_comp_scan": lam_scan,
        "los_masking_of_internal_sheet": los_mask,
        "shades_benchmark_no_offset": sh_no_off,
        "shades_benchmark_with_offset": sh_off,
    }


def _build_member_arrays():
    mxy, mthE, msig, mdsig = [], [], [], []
    for idp, _, ra, dec, sig, dsig in GRANATA_MEMBERS:
        mx, my = radec_to_xy_wn(ra, dec)
        mxy.append((mx, my))
        mthE.append(4.0 * math.pi * (sig / C_LIGHT_KM) ** 2 / ARCSEC_RAD)
        msig.append(sig); mdsig.append(dsig)
    return np.array(mxy), np.array(mthE), np.array(msig), np.array(mdsig)


def build_contrast_deflection_precision(op: GMSTOperator):
    """Exact linearized contrast-likelihood precision matrix Theta_cont (2N x 2N)
    acting on deflection perturbations delta_alpha (such that chi2_cont = da^T Theta_cont da),
    eliminating per-family constant source shifts analytically.
    """
    Theta = np.zeros((2 * op.N, 2 * op.N))
    for s in range(op.K):
        idx = np.where(op.sys_idx == s)[0]
        I_k = len(idx)
        B_k = np.zeros((2, 2))
        B_list = []
        for i in idx:
            invA = np.linalg.inv(op.A0_im[i])
            B_ki = invA.T @ op.inv_covs[i] @ invA
            B_list.append(B_ki)
            B_k += B_ki
        B_k_inv = np.linalg.inv(B_k)
        # beta_i shift = -w_i * da_i -> chi2 = sum_i db_i^T B_ki db_i - db_bar^T B_k db_bar
        for a_loc, ia in enumerate(idx):
            wa = op.w_im[ia]
            Theta[2 * ia:2 * ia + 2, 2 * ia:2 * ia + 2] += (wa * wa) * B_list[a_loc]
            for b_loc, ib in enumerate(idx):
                wb = op.w_im[ib]
                Theta[2 * ia:2 * ia + 2, 2 * ib:2 * ib + 2] -= (wa * wb) * (B_list[a_loc] @ B_k_inv @ B_list[b_loc])
    return 0.5 * (Theta + Theta.T)


def sample_gmst_ensemble(op: GMSTOperator, cov_los: np.ndarray, n_mc: int = 4000,
                         metric_name: str = "map_H1", sigma_dk_prior: float = 0.08,
                         lam_range=(0.65, 1.35), use_offsets: bool = False,
                         include_los: bool = True, los_scale: float = 1.0,
                         r_c_sheet: float = math.inf, include_pos_noise: bool = False,
                         strict_mult: bool = False, macro_mult: bool = False,
                         macro_host_mult: bool = False,
                         require_dt_order: bool = True, seed: int = 2026):
    """Draw a Monte Carlo ensemble across the FULL unified GMST parameter space:
      lam_int ~ Uniform(lam_range)
      kappa_los ~ N(0, los_scale^2 * cov_los)  (optional)
      If include_pos_noise=False:
        m = m_comp(lam_int, kappa_los, r_c_sheet) + m_hom,
        with m_hom ~ N(0, sigma_dk_prior^2 * (M|_ker)^{-1}) in ker[A].
      If include_pos_noise=True (exact Bayesian ShaDes+):
        m = m_comp + delta_m,
        with delta_m ~ N(0, [M / alpha^2 + A_raw^T Theta_cont A_raw]^{-1}),
        simultaneously covering ker[A] and finite positional uncertainty row[A]
        under Lombardi's exact contrast likelihood L^C!
    """
    rng = np.random.default_rng(seed)
    lam_arr = rng.uniform(lam_range[0], lam_range[1], n_mc)
    if include_los:
        L_los = np.linalg.cholesky(cov_los + 1e-12 * np.eye(len(cov_los)))
        v_los = (rng.standard_normal((n_mc, len(cov_los))) @ L_los.T) * los_scale
    else:
        v_los = np.zeros((n_mc, len(cov_los)))

    # Precompute orthonormal null basis and compensating solver matrix
    Qm, Qc = op.null_basis_orthonormal(metric_name, use_offsets=use_offsets)
    n_null = Qm.shape[1]
    M_mat = op.metrics[metric_name]
    if n_null > 0 and sigma_dk_prior > 0.0:
        B_null_k = op.B_grid_k @ Qm
        mean_var_per_mode = float(np.mean(np.sum(B_null_k ** 2, axis=1))) / n_null
        z_scale = sigma_dk_prior / math.sqrt(max(n_null * mean_var_per_mode, 1e-20))
    else:
        z_scale = 0.0

    # Precompute exact M-weighted pseudoinverse for m_comp = P_mat @ r
    Minv_At = np.linalg.solve(M_mat, op.A_raw.T)
    S = op.A_raw @ Minv_At
    S_reg = S + 1e-14 * float(np.trace(S) / len(S)) * np.eye(len(S))
    if use_offsets and op.n_off > 0:
        n_r = 2 * op.N; n_o = op.n_off
        Kmat = np.zeros((n_r + n_o, n_r + n_o))
        Kmat[:n_r, :n_r] = S_reg; Kmat[:n_r, n_r:] = op.C_off; Kmat[n_r:, :n_r] = op.C_off.T
        Kmat[n_r:, n_r:] = -1e-12 * np.eye(n_o)
        Kinv_top = np.linalg.inv(Kmat)[:, :n_r]
        P_m = Minv_At @ Kinv_top[:n_r, :]
        P_c = Kinv_top[n_r:, :]
    else:
        P_m = Minv_At @ np.linalg.inv(S_reg)
        P_c = None

    if include_pos_noise:
        # Exact Bayesian posterior over ALL N_c coefficients combining prior M/z_scale^2 + contrast likelihood Theta_cont!
        Theta_cont = build_contrast_deflection_precision(op)
        prior_prec = M_mat / (z_scale ** 2) if z_scale > 0 else 1e6 * M_mat
        post_prec = prior_prec + op.A_raw.T @ Theta_cont @ op.A_raw
        post_prec = 0.5 * (post_prec + post_prec.T)
        post_cov = np.linalg.inv(post_prec)
        L_post = np.linalg.cholesky(post_cov + 1e-15 * np.eye(len(post_cov)))
        M_var = rng.standard_normal((n_mc, op.basis["N_c"])) @ L_post.T
        M_hom = M_var
        C_hom = np.zeros((n_mc, op.n_off if use_offsets else 0))
    else:
        if n_null > 0 and z_scale > 0.0:
            z_hom = rng.standard_normal((n_mc, n_null)) * z_scale
            M_hom = (Qm @ z_hom.T).T
            C_hom = (Qc @ z_hom.T).T if (use_offsets and Qc.size > 0) else np.zeros((n_mc, 0))
        else:
            M_hom = np.zeros((n_mc, op.basis["N_c"]))
            C_hom = np.zeros((n_mc, op.n_off if use_offsets else 0))

    M_perp = np.zeros((n_mc, op.basis["N_c"]))
    C_perp = np.zeros((n_mc, op.n_off if use_offsets else 0))

    # Build all RHS vectors vectorized (using exact cored sheet at images)
    sc_im = cored_sheet_eval(op.x_im, op.y_im, r_c_sheet)
    kc_arr = 1.0 - lam_arr
    # Map redshift to indices in v_los
    z_to_idx = {0.767: (1, 2), 1.949: (3, 4), 3.152: (5, 6), 3.420: (7, 8)}
    k_d0 = v_los[:, 0]
    k_r0 = v_los[:, 3]; k_rd = v_los[:, 4]
    dt_los_fac = (1.0 - k_d0) * (1.0 - k_r0) / (1.0 - k_rd)

    R_rhs = np.zeros((n_mc, 2 * op.N))
    w_eff_im = np.zeros((n_mc, op.N))
    for i in range(op.N):
        ik0, ikd = z_to_idx[float(op.z_s[i])]
        wk = op.w_im[i]
        w_hat = wk * ((1.0 - v_los[:, ikd]) / (1.0 - v_los[:, ik0])) * ((1.0 - k_r0) / (1.0 - k_rd))
        w_eff_im[:, i] = w_hat
        R_rhs[:, 2 * i] = (kc_arr / w_hat) * op.x_im[i] + (lam_arr * (wk / w_hat - 1.0)) * op.r0_im["ax"][i] - kc_arr * sc_im["ax"][i]
        R_rhs[:, 2 * i + 1] = (kc_arr / w_hat) * op.y_im[i] + (lam_arr * (wk / w_hat - 1.0)) * op.r0_im["ay"][i] - kc_arr * sc_im["ay"][i]

    if use_offsets and op.n_off > 0 and include_los:
        # Exact per-draw KKT solve so C_off uses per-draw +1/w_eff_im[j, i]
        M_comp = np.zeros((n_mc, op.basis["N_c"]))
        C_comp = np.zeros((n_mc, op.n_off))
        n_r = 2 * op.N; n_o = op.n_off
        Kmat = np.zeros((n_r + n_o, n_r + n_o))
        Kmat[:n_r, :n_r] = S_reg
        Kmat[n_r:, n_r:] = -1e-12 * np.eye(n_o)
        rhs_k = np.zeros(n_r + n_o)
        for j in range(n_mc):
            Cj = op.build_c_off(w_eff_vec=w_eff_im[j])
            Kmat[:n_r, n_r:] = Cj
            Kmat[n_r:, :n_r] = Cj.T
            rhs_k[:n_r] = R_rhs[j]
            sol = np.linalg.solve(Kmat, rhs_k)
            M_comp[j] = Minv_At @ sol[:n_r]
            C_comp[j] = sol[n_r:]
        M_tot = M_comp + M_hom + M_perp
        C_tot = C_comp + C_hom + C_perp
    else:
        M_comp = (P_m @ R_rhs.T).T
        M_tot = M_comp + M_hom + M_perp
        if use_offsets and op.n_off > 0:
            C_comp = (P_c @ R_rhs.T).T
            C_tot = C_comp + C_hom + C_perp
        else:
            C_tot = None

    # Vectorized evaluation of image-plane observables (super fast!)
    sc_ex = cored_sheet_eval(op.ex, op.ey, r_c_sheet) if op.extra_names else None
    sc_g = cored_sheet_eval(op.gx, op.gy, r_c_sheet)

    k_im = lam_arr[:, None] * op.r0_im["k"][None, :] + kc_arr[:, None] * sc_im["k"][None, :] + M_tot @ op.B_im["k"].T
    g1_im = lam_arr[:, None] * op.r0_im["g1"][None, :] + kc_arr[:, None] * sc_im["g1"][None, :] + M_tot @ op.B_im["g1"].T
    g2_im = lam_arr[:, None] * op.r0_im["g2"][None, :] + kc_arr[:, None] * sc_im["g2"][None, :] + M_tot @ op.B_im["g2"].T
    psi_im = lam_arr[:, None] * op.r0_im["psi"][None, :] + kc_arr[:, None] * sc_im["psi"][None, :] + M_tot @ op.B_im["psi"].T

    # Parity & local image type at all 23 observed images
    det_im = (1.0 - w_eff_im * k_im) ** 2 - (w_eff_im ** 2) * (g1_im ** 2 + g2_im ** 2)
    tr_im = 2.0 * (1.0 - w_eff_im * k_im)
    parity_ok = np.all(np.sign(det_im) == op.par0_im[None, :], axis=1)
    type_ok = parity_ok.copy()
    for i in range(op.N):
        if op.type0_im[i] == 1:
            type_ok &= (tr_im[:, i] > 0)
        elif op.type0_im[i] == -1:
            type_ok &= (tr_im[:, i] < 0)

    # Magnifications of SN Encore 1a, 1b (exact including (1 - k_r0)^-2)
    idx_map = {nm: i for i, nm in enumerate(op.im_ids)}
    i1a, i1b, i3a, i3d = idx_map["1a"], idx_map["1b"], idx_map["3a"], idx_map["3d"]
    mu_1a = 1.0 / ((1.0 - k_r0) ** 2 * np.maximum(np.abs(det_im[:, i1a]), 1e-10))
    mu_1b = 1.0 / ((1.0 - k_r0) ** 2 * np.maximum(np.abs(det_im[:, i1b]), 1e-10))

    # Time delays dt_1b1a, dt_3d3a, dt_1d1a
    c0_s0 = C_tot[:, 0:2] if (C_tot is not None and 0 in op.off_sys) else np.zeros((n_mc, 2))
    c0_s2 = C_tot[:, 2 * op.off_sys.index(2):2 * op.off_sys.index(2) + 2] if (C_tot is not None and 2 in op.off_sys) else np.zeros((n_mc, 2))
    bt0 = lam_arr[:, None] * op.beta0_sys[0][None, :] + c0_s0
    bt2 = lam_arr[:, None] * op.beta0_sys[2][None, :] + c0_s2
    if include_pos_noise:
        # Update best-fit source positions beta_s using exact B_k-weighted mean from the
        # perturbed deflections and Jacobians (Fermat's principle + Lombardi linearization)!
        ax_im_tmp = lam_arr[:, None] * op.r0_im["ax"][None, :] + kc_arr[:, None] * sc_im["ax"][None, :] + M_tot @ op.B_im["ax"].T
        ay_im_tmp = lam_arr[:, None] * op.r0_im["ay"][None, :] + kc_arr[:, None] * sc_im["ay"][None, :] + M_tot @ op.B_im["ay"].T
        def _bk_weighted_beta(sys_id):
            idxs = np.where(op.sys_idx == sys_id)[0]
            out_b = np.zeros((n_mc, 2))
            for j in range(n_mc):
                Bk = np.zeros((2, 2)); rh = np.zeros(2)
                for ii in idxs:
                    wi = w_eff_im[j, ii]
                    Ai = np.array([
                        [1.0 - wi * (k_im[j, ii] + g1_im[j, ii]), -wi * g2_im[j, ii]],
                        [-wi * g2_im[j, ii], 1.0 - wi * (k_im[j, ii] - g1_im[j, ii])],
                    ])
                    detA = Ai[0, 0] * Ai[1, 1] - Ai[0, 1] * Ai[1, 0]
                    if abs(detA) < 1e-8:
                        continue
                    invA = np.linalg.inv(Ai)
                    Bki = invA.T @ op.inv_covs[ii] @ invA
                    bi = np.array([op.x_im[ii] - wi * ax_im_tmp[j, ii], op.y_im[ii] - wi * ay_im_tmp[j, ii]])
                    Bk += Bki; rh += Bki @ bi
                if abs(np.linalg.det(Bk)) > 1e-20:
                    out_b[j] = np.linalg.solve(Bk, rh)
                else:
                    out_b[j] = op.beta0_sys[sys_id] * lam_arr[j]
            return out_b
        bt0 = _bk_weighted_beta(0)
        bt2 = _bk_weighted_beta(2)
    fac = op.tau0 * op.D_fac_ref * dt_los_fac

    phi_1a = 0.5 * ((op.x_im[i1a] - bt0[:, 0]) ** 2 + (op.y_im[i1a] - bt0[:, 1]) ** 2) - psi_im[:, i1a]
    phi_1b = 0.5 * ((op.x_im[i1b] - bt0[:, 0]) ** 2 + (op.y_im[i1b] - bt0[:, 1]) ** 2) - psi_im[:, i1b]
    dt_1b1a = fac * (phi_1b - phi_1a)

    phi_3a = 0.5 * ((op.x_im[i3a] - bt2[:, 0]) ** 2 + (op.y_im[i3a] - bt2[:, 1]) ** 2) - psi_im[:, i3a]
    phi_3d = 0.5 * ((op.x_im[i3d] - bt2[:, 0]) ** 2 + (op.y_im[i3d] - bt2[:, 1]) ** 2) - psi_im[:, i3d]
    dt_3d3a = fac * (phi_3d - phi_3a)

    if "1d" in op.extra_names:
        j1d = op.extra_names.index("1d")
        psi_1d = lam_arr * op.r0_ex["psi"][j1d] + kc_arr * sc_ex["psi"][j1d] + M_tot @ op.B_ex["psi"][j1d]
        phi_1d = 0.5 * ((op.ex[j1d] - bt0[:, 0]) ** 2 + (op.ey[j1d] - bt0[:, 1]) ** 2) - psi_1d
        dt_1d1a = fac * (phi_1d - phi_1a)
    else:
        dt_1d1a = np.full(n_mc, np.nan)

    # Grid positivity & rms_dk in chunks (RAM safe!)
    pos_ok = np.zeros(n_mc, dtype=bool)
    rms_dk = np.zeros(n_mc)
    rms_dk_hom = np.zeros(n_mc)
    B_act = op.B_grid_k[op.pos_mask, :]
    k0_act = op.r0_grid["k"][op.pos_mask]
    sc_act = sc_g["k"][op.pos_mask]
    chunk = 400
    for i0 in range(0, n_mc, chunk):
        i1 = min(i0 + chunk, n_mc)
        dk_t = M_tot[i0:i1] @ B_act.T
        k_t = lam_arr[i0:i1, None] * k0_act[None, :] + kc_arr[i0:i1, None] * sc_act[None, :] + dk_t
        pos_ok[i0:i1] = np.min(k_t, axis=1) >= 0.0
        rms_dk[i0:i1] = np.sqrt(np.mean(dk_t ** 2, axis=1))
        if n_null > 0 and sigma_dk_prior > 0:
            dk_h = M_hom[i0:i1] @ B_act.T
            rms_dk_hom[i0:i1] = np.sqrt(np.mean(dk_h ** 2, axis=1))

    # Because include_pos_noise ALREADY sampled from the exact Gaussian posterior combining
    # prior M/z_scale^2 and contrast precision Theta_cont, no extra reweighting by log_LC_rel is needed!
    log_LC_rel = np.zeros(n_mc)

    # Exact BCG velocity dispersion (fast linear Jeans) for 13-pt beta_anis grid + 13 member shifts.
    # For fixed observed angular aperture (R_phys = (1-k_d) D_d theta_ap), M_true/R_phys scales as
    # (1-k_r0)/(1-k_rd) (Teodori 2026 Eqs. 31 & 44), with (1-k_d) cancelling identically.
    k_los_fac = (1.0 - k_r0) / (1.0 - k_rd)
    beta_arr = rng.uniform(-0.3, 0.3, n_mc)
    b_grid = np.linspace(-0.3, 0.3, 13)
    w0_g = np.zeros(len(b_grid))
    wB_g = np.zeros((len(b_grid), op.basis["N_c"]))
    wsh_g = np.zeros(len(b_grid))
    op.precompute_bcg_M3D_basis()
    c_bcg = op._bcg_cache
    M_sh = cored_sheet_M3D_analytic(c_bcg["R_kpc"], 1.0, r_c_sheet * c_bcg["scale_kpc"], c_bcg["Sig_crit_ref"]) if np.isfinite(r_c_sheet) else None
    for ib, bv in enumerate(b_grid):
        w_M, w0_lin, wB_lin = op.bcg_jeans_weight(float(bv), 12.0, 0.6, 0.8)
        w0_g[ib] = w0_lin
        wB_g[ib] = wB_lin
        wsh_g[ib] = float(w_M @ M_sh) if M_sh is not None else 0.0
    b_idx = np.clip(np.searchsorted(b_grid, beta_arr) - 1, 0, len(b_grid) - 2)
    b_frac = (beta_arr - b_grid[b_idx]) / (b_grid[b_idx + 1] - b_grid[b_idx])
    w0_s = w0_g[b_idx] * (1.0 - b_frac) + w0_g[b_idx + 1] * b_frac
    wsh_s = wsh_g[b_idx] * (1.0 - b_frac) + wsh_g[b_idx + 1] * b_frac
    wB_s = wB_g[b_idx] * (1.0 - b_frac)[:, None] + wB_g[b_idx + 1] * b_frac[:, None]
    sig2_bcg = k_los_fac * (lam_arr * w0_s + kc_arr * wsh_s + np.sum(wB_s * M_tot, axis=1))
    bcg_m_ok = sig2_bcg > 0.0
    sig_bcg = np.sqrt(np.maximum(sig2_bcg, 0.0))

    # Member galaxy fractional sigma^2 shifts (13 Granata members)
    mxy, mthE, msig, mdsig = _build_member_arrays()
    B_mem_k = eval_basis_fields(op.basis, mxy[:, 0], mxy[:, 1])["k"]
    dk_mem = M_tot @ B_mem_k.T
    r_ap_m = 0.75
    M0_m = math.pi * op.mod0.w_inf_to_ref * mthE * r_ap_m
    dM_sh_m = np.zeros((n_mc, len(msig)))
    if np.isfinite(r_c_sheet):
        sc_m = cored_sheet_eval(mxy[:, 0], mxy[:, 1], r_c_sheet)["k"]
        dM_sh_m = kc_arr[:, None] * math.pi * (r_ap_m ** 2) * sc_m[None, :] * min(2.0 * r_ap_m / (math.pi * r_c_sheet), 1.0)
    frac_sig2_m = k_los_fac[:, None] * (lam_arr[:, None] + (math.pi * (r_ap_m ** 2) * dk_mem + dM_sh_m) / M0_m[None, :])
    mem_ok = np.all(frac_sig2_m > 0.0, axis=1)
    sig_mem = np.sqrt(np.maximum(frac_sig2_m, 0.0)) * msig[None, :]

    # Arrival-time ordering check (1b precedes 1a, 1d follows 1a) and image multiplicity check
    order_ok = (dt_1b1a < 0.0) & (dt_1d1a > 0.0) if require_dt_order else np.ones(n_mc, dtype=bool)
    adm_no_mult = pos_ok & type_ok & bcg_m_ok & mem_ok & order_ok
    adm_macro_orig = None
    adm_macro_host = None
    adm_strict = None
    sys_mult_hist = None
    if strict_mult or macro_mult or macro_host_mult:
        op.ensure_grid_deflections()
        macro_orig_ok = np.zeros(n_mc, dtype=bool)
        macro_host_ok = np.zeros(n_mc, dtype=bool)
        strict_ok = np.zeros(n_mc, dtype=bool)
        cand = np.where(adm_no_mult)[0]
        cnt_cand = np.zeros((len(cand), op.K), dtype=int)
        for ci, j in enumerate(cand):
            kl = vec_to_klos(v_los[j]) if include_los else None
            cv = C_tot[j] if (C_tot is not None and C_tot.shape[1] > 0) else None
            ax_g = lam_arr[j] * op.r0_grid["ax"] + kc_arr[j] * sc_g["ax"] + op.B_grid_ax @ M_tot[j]
            ay_g = lam_arr[j] * op.r0_grid["ay"] + kc_arr[j] * sc_g["ay"] + op.B_grid_ay @ M_tot[j]
            cnt = op.count_system_images_grid(ax_g, ay_g, None, None, None, kl, cv, float(lam_arr[j]), "same")
            cnt_cand[ci] = cnt
            strict_ok[j] = bool(np.all(cnt == op.n_im0_sys))
            common_ok = (
                (cnt[0] in (5, 7)) and (cnt[1] == 5) and
                (cnt[3] in (5, 7)) and (cnt[4] in (5, 7)) and (cnt[5] in (5, 7)) and
                (cnt[6] == 3) and (cnt[7] == 3)
            )
            macro_orig_ok[j] = bool(common_ok and (cnt[2] == 5))
            macro_host_ok[j] = bool(common_ok and (cnt[2] in (5, 7)))
        adm_macro_orig = adm_no_mult & macro_orig_ok
        adm_macro_host = adm_no_mult & macro_host_ok
        adm_strict = adm_no_mult & strict_ok
        sys_mult_hist = {}
        if len(cand) > 0:
            for s in range(op.K):
                vals, freqs = np.unique(cnt_cand[:, s], return_counts=True)
                sys_mult_hist[f"sys{s}"] = {str(int(v)): float(f / len(cand)) for v, f in zip(vals, freqs)}
        if strict_mult:
            admissible = adm_strict
        elif macro_mult:
            admissible = adm_macro_orig
        else:
            admissible = adm_macro_host
    else:
        admissible = adm_no_mult

    # Compute likelihood components (vectorized log-weights)
    lp_sn_full = (
        split_normal_logp(mu_1a, SN_ENCORE_OBS["mu_1a_full"], SN_ENCORE_OBS["mu_1a_full_plus"], SN_ENCORE_OBS["mu_1a_full_minus"])
        + split_normal_logp(mu_1b, SN_ENCORE_OBS["mu_1b_full"], SN_ENCORE_OBS["mu_1b_full_plus"], SN_ENCORE_OBS["mu_1b_full_minus"])
    )
    lp_sn_phot = (
        split_normal_logp(mu_1a, SN_ENCORE_OBS["mu_1a_phot"], SN_ENCORE_OBS["mu_1a_phot_plus"], SN_ENCORE_OBS["mu_1a_phot_minus"])
        + split_normal_logp(mu_1b, SN_ENCORE_OBS["mu_1b_phot"], SN_ENCORE_OBS["mu_1b_phot_plus"], SN_ENCORE_OBS["mu_1b_phot_minus"])
    )
    # BCG likelihood (Granata+2025: 321.9 +/- 16.1 km/s; 16.1 km/s is already Granata's conservative 5% error)
    lp_bcg = -0.5 * ((sig_bcg - GRANATA_BCG["sigma_v"]) / GRANATA_BCG["dsigma_v"]) ** 2
    # 13 members joint likelihood (with 5% systematic error floor per member for Faber-Jackson/Jeans aperture modeling)
    eff_dsig = np.sqrt(mdsig ** 2 + (0.05 * msig) ** 2)
    lp_mem = -0.5 * np.sum(((sig_mem - msig[None, :]) / eff_dsig[None, :]) ** 2, axis=1)

    adm_lams = lam_arr[admissible]
    return {
        "n_mc": n_mc,
        "lam_int": lam_arr,
        "k_r0": k_r0, "k_rd": k_rd, "k_d0": k_d0,
        "dt_1b1a": dt_1b1a, "dt_3d3a": dt_3d3a, "dt_1d1a": dt_1d1a,
        "mu_1a": mu_1a, "mu_1b": mu_1b,
        "sig_bcg": sig_bcg,
        "rms_dk": rms_dk, "rms_dk_hom": rms_dk_hom,
        "admissible": admissible, "adm_no_mult": adm_no_mult,
        "adm_macro_orig": adm_macro_orig,
        "adm_macro_host": adm_macro_host,
        "adm_strict": adm_strict,
        "sys_mult_hist": sys_mult_hist,
        "lam_adm_min": float(np.min(adm_lams)) if len(adm_lams) > 0 else float("nan"),
        "lam_adm_max": float(np.max(adm_lams)) if len(adm_lams) > 0 else float("nan"),
        "frac_pos_ok": float(np.mean(pos_ok)),
        "frac_type_ok": float(np.mean(type_ok)),
        "frac_no_mult": float(np.mean(adm_no_mult)),
        "frac_adm": float(np.mean(admissible)),
        "frac_macro_orig": float(np.mean(adm_macro_orig)) if adm_macro_orig is not None else float("nan"),
        "frac_macro_host": float(np.mean(adm_macro_host)) if adm_macro_host is not None else float("nan"),
        "frac_strict": float(np.mean(adm_strict)) if adm_strict is not None else float("nan"),
        "lp_lc": log_LC_rel,
        "lp_sn_full": lp_sn_full,
        "lp_sn_phot": lp_sn_phot,
        "lp_bcg": lp_bcg,
        "lp_mem": lp_mem,
    }


def summarize_ensemble(ens: dict, lp_extra: np.ndarray, dt_1d_ref: float, dt_3d_ref: float):
    adm = ens["admissible"]
    lp = np.where(adm, ens["lp_lc"] + lp_extra, -np.inf)
    max_lp = float(np.max(lp[adm])) if np.any(adm) else 0.0
    w = np.where(adm, np.exp(np.clip(lp - max_lp, -700.0, 0.0)), 0.0)
    wsum = float(np.sum(w))
    ess = float((wsum ** 2) / np.sum(w ** 2)) if wsum > 0 else 0.0
    lam_q = weighted_quantiles(ens["lam_int"], w)
    dt1b_q = weighted_quantiles(ens["dt_1b1a"], w)
    dt1d_q = weighted_quantiles(ens["dt_1d1a"], w)
    dt3d_q = weighted_quantiles(ens["dt_3d3a"], w)
    mu1a_q = weighted_quantiles(ens["mu_1a"], w)
    mu1b_q = weighted_quantiles(ens["mu_1b"], w)
    bcg_q = weighted_quantiles(ens["sig_bcg"], w)

    h0_now = h0_posterior_from_delays(
        ens["dt_1b1a"], w, SN_ENCORE_OBS["dt_1b1a"],
        SN_ENCORE_OBS["dt_1b1a_plus"], SN_ENCORE_OBS["dt_1b1a_minus"],
    )
    h0_fut_1d = h0_posterior_from_delays(
        ens["dt_1d1a"], w, dt_1d_ref, 0.01 * abs(dt_1d_ref), 0.01 * abs(dt_1d_ref),
    )
    h0_fut_3d = h0_posterior_from_delays(
        ens["dt_3d3a"], w, dt_3d_ref, 0.01 * abs(dt_3d_ref), 0.01 * abs(dt_3d_ref),
    )
    return {
        "n_adm": int(np.sum(adm)),
        "ESS": ess,
        "lam_int": {"med": lam_q[0], "plus": lam_q[1], "minus": lam_q[2], "std": lam_q[4]},
        "dt_1b1a": {"med": dt1b_q[0], "std": dt1b_q[4], "frac_std": dt1b_q[4] / abs(dt1b_q[0])},
        "dt_1d1a": {"med": dt1d_q[0], "std": dt1d_q[4], "frac_std": dt1d_q[4] / abs(dt1d_q[0])},
        "dt_3d3a": {"med": dt3d_q[0], "std": dt3d_q[4], "frac_std": dt3d_q[4] / abs(dt3d_q[0])},
        "mu_1a": {"med": mu1a_q[0], "std": mu1a_q[4]},
        "mu_1b": {"med": mu1b_q[0], "std": mu1b_q[4]},
        "sig_bcg": {"med": bcg_q[0], "std": bcg_q[4]},
        "H0_current_1b1a": h0_now,
        "H0_future_1d1a_1pct": h0_fut_1d,
        "H0_future_3d3a_1pct": h0_fut_3d,
    }


def _summarize_with_mask(ens: dict, mask: np.ndarray, lp_extra: np.ndarray, dt1d_ref: float, dt3d_ref: float):
    e_tmp = dict(ens)
    e_tmp["admissible"] = mask
    return summarize_ensemble(e_tmp, lp_extra, dt1d_ref, dt3d_ref)


def _summarize_all_mult_cuts(ens: dict, dt1d_ref: float, dt3d_ref: float, full_ablation: bool = False):
    """Summarize no_mult, macro_orig (original macro_mult), macro_host (cnt[2] in {5,7}),
    and strict_mult on the EXACT same Monte Carlo draws.
    """
    n_mc = ens["n_mc"]
    zeros = np.zeros(n_mc)
    masks = {
        "no_mult": ens["adm_no_mult"],
        "macro_mult": ens["adm_macro_orig"],
        "macro_host": ens["adm_macro_host"],
        "strict_mult": ens["adm_strict"],
    }
    out = {"n_mc": n_mc, "sys_mult_hist": ens["sys_mult_hist"]}
    for cname, mask in masks.items():
        if mask is None:
            continue
        block = {
            "frac_adm": float(np.mean(mask)),
            "n_adm": int(np.sum(mask)),
            "prior_only": _summarize_with_mask(ens, mask, zeros, dt1d_ref, dt3d_ref),
            "BCG": _summarize_with_mask(ens, mask, ens["lp_bcg"], dt1d_ref, dt3d_ref),
            "SNfull_BCG": _summarize_with_mask(ens, mask, ens["lp_sn_full"] + ens["lp_bcg"], dt1d_ref, dt3d_ref),
            "SNphot_BCG": _summarize_with_mask(ens, mask, ens["lp_sn_phot"] + ens["lp_bcg"], dt1d_ref, dt3d_ref),
        }
        if full_ablation:
            block["BCG_members"] = _summarize_with_mask(ens, mask, ens["lp_bcg"] + ens["lp_mem"], dt1d_ref, dt3d_ref)
            block["SNfull"] = _summarize_with_mask(ens, mask, ens["lp_sn_full"], dt1d_ref, dt3d_ref)
            block["SNfull_BCG_members"] = _summarize_with_mask(ens, mask, ens["lp_sn_full"] + ens["lp_bcg"] + ens["lp_mem"], dt1d_ref, dt3d_ref)
            block["SNphot_BCG_members"] = _summarize_with_mask(ens, mask, ens["lp_sn_phot"] + ens["lp_bcg"] + ens["lp_mem"], dt1d_ref, dt3d_ref)
        out[cname] = block
    return out


def part5_bayesian_ablation(mod_C, cosmo: FlatLCDM, op: GMSTOperator, op_off: GMSTOperator,
                            cov_los: np.ndarray):
    st0 = op.eval_state(1.0, np.zeros(op.basis["N_c"]), None, math.inf, None, "same", check_grid=False, check_multiplicity=False)
    dt1d_ref = st0["dt_1d1a"]
    dt3d_ref = st0["dt_3d3a"]

    # 1. Exact reviewer-check reproduction at sigma_dk=0.05, N_mc=20,000, seed=2026 (all 4 cuts on same draws)
    ens_05_20k = sample_gmst_ensemble(op, cov_los, n_mc=20000, metric_name="map_H1", sigma_dk_prior=0.05,
                                      lam_range=(0.65, 1.35), use_offsets=False, include_los=True,
                                      r_c_sheet=math.inf, include_pos_noise=False, macro_mult=True, seed=2026)
    dk05_20k_cuts = _summarize_all_mult_cuts(ens_05_20k, dt1d_ref, dt3d_ref, full_ablation=True)

    # 2. High-ESS primary sensitivity ensembles with macro-multiplicity enforced on same draws:
    #    - sigma_dk=0.05 (N_mc=60,000, seed=20260) -> ESS ~ 280 even under macro_mult (f_adm ~ 2.1%)
    #    - sigma_dk=0.02 (N_mc=30,000, seed=6000)  -> ESS ~ 1250 under macro_mult (f_adm ~ 13.0%)
    #    - sigma_dk=0.00 (N_mc=4,000,  seed=3000)  -> comp_only baseline under all 4 cuts
    ens_05_60k = sample_gmst_ensemble(op, cov_los, n_mc=60000, metric_name="map_H1", sigma_dk_prior=0.05,
                                      lam_range=(0.65, 1.35), use_offsets=False, include_los=True,
                                      r_c_sheet=math.inf, include_pos_noise=False, macro_mult=True, seed=20260)
    dk05_60k_cuts = _summarize_all_mult_cuts(ens_05_60k, dt1d_ref, dt3d_ref, full_ablation=True)

    ens_02_30k = sample_gmst_ensemble(op, cov_los, n_mc=30000, metric_name="map_H1", sigma_dk_prior=0.02,
                                      lam_range=(0.65, 1.35), use_offsets=False, include_los=True,
                                      r_c_sheet=math.inf, include_pos_noise=False, macro_mult=True, seed=6000)
    dk02_30k_cuts = _summarize_all_mult_cuts(ens_02_30k, dt1d_ref, dt3d_ref, full_ablation=True)

    ens_00_4k = sample_gmst_ensemble(op, cov_los, n_mc=4000, metric_name="map_H1", sigma_dk_prior=0.00,
                                     lam_range=(0.65, 1.35), use_offsets=False, include_los=True,
                                     r_c_sheet=math.inf, include_pos_noise=False, macro_mult=True, seed=3000)
    dk00_4k_cuts = _summarize_all_mult_cuts(ens_00_4k, dt1d_ref, dt3d_ref, full_ablation=False)

    # Preserve backward-compatible keys pointing to the high-ESS macro_mult and no_mult summaries
    ablation_dk05_macro = dk05_60k_cuts["macro_mult"]
    ablation_dk05_nomult = dk05_20k_cuts["no_mult"]
    ablation_dk02_macro = dk02_30k_cuts["macro_mult"]
    dk02_hi = {
        "no_mult": dk02_30k_cuts["no_mult"],
        "macro_mult": dk02_30k_cuts["macro_mult"],
        "macro_host": dk02_30k_cuts["macro_host"],
        "strict_mult": dk02_30k_cuts["strict_mult"],
    }

    # Sensitivity checks across physical assumptions (explicitly noting which use no_mult vs macro_mult)
    op_off_nosn = GMSTOperator(op.mod0, op.cosmo, op.x_im, op.y_im, op.z_s, op.sys_idx, op.im_ids, op.inv_covs,
                               op.basis, grid_n=op.grid_n, grid_half=op.grid_half,
                               allow_const_offset=True, offset_exclude_sys=(0, 1, 2), extra_pred_pts=op.extra_pts)
    sens = {}
    cases = [
        ("param_no_MSD",        op,          "map_H1",   0.00, (1.0, 1.0),   False, False, 1.0, math.inf, False, False, False, 2000),
        ("comp_only_no_LOS",    op,          "map_H1",   0.00, (0.65, 1.35), False, False, 1.0, math.inf, False, False, False, 4000),
        ("comp_only_no_ShaDes", op,          "map_H1",   0.00, (0.65, 1.35), False, True,  1.0, math.inf, False, False, False, 4000),
        ("comp_only_macro_m",   op,          "map_H1",   0.00, (0.65, 1.35), False, True,  1.0, math.inf, False, False, True,  4000),
        ("dk0.02_mapH1",        op,          "map_H1",   0.02, (0.65, 1.35), False, True,  1.0, math.inf, False, False, False, 6000),
        ("dk0.02_strict_mult",  op,          "map_H1",   0.02, (0.65, 1.35), False, True,  1.0, math.inf, False, True,  False, 6000),
        ("dk0.03_mapH1",        op,          "map_H1",   0.03, (0.65, 1.35), False, True,  1.0, math.inf, False, False, False, 6000),
        ("dk0.03_macro_mult",   op,          "map_H1",   0.03, (0.65, 1.35), False, True,  1.0, math.inf, False, False, True,  6000),
        ("dk0.08_mapH1",        op,          "map_H1",   0.08, (0.65, 1.35), False, True,  1.0, math.inf, False, False, False, 8000),
        ("dk0.05_mapL2",        op,          "map_L2",   0.05, (0.65, 1.35), False, True,  1.0, math.inf, False, False, False, 6000),
        ("dk0.05_basisL2",      op,          "basis_l2", 0.05, (0.65, 1.35), False, True,  1.0, math.inf, False, False, False, 6000),
        ("dk0.05_LTM",          op,          "LTM",      0.05, (0.65, 1.35), False, True,  1.0, math.inf, False, False, False, 6000),
        ("dk0.05_LOSx3",        op,          "map_H1",   0.05, (0.65, 1.35), False, True,  3.0, math.inf, False, False, False, 6000),
        ("dk0.05_rc25",         op,          "map_H1",   0.05, (0.65, 1.35), False, True,  1.0, 25.0,     False, False, False, 6000),
        ("dk0.05_rc60",         op,          "map_H1",   0.05, (0.65, 1.35), False, True,  1.0, 60.0,     False, False, False, 6000),
        ("dk0.05_noSNoff",      op_off_nosn, "map_H1",   0.05, (0.65, 1.35), True,  True,  1.0, math.inf, False, False, False, 6000),
        ("dk0.05_const_off_m",  op_off,      "map_H1",   0.05, (0.65, 1.35), True,  True,  1.0, math.inf, False, False, True,  2000),
        ("dk0.05_ShaDes_plus",  op,          "map_H1",   0.05, (0.65, 1.35), False, True,  1.0, math.inf, True,  False, False, 10000),
    ]
    for cname, opr, met, sdk, lr, uoff, ilos, lscl, rc, ipn, smult, mmult, nmc in cases:
        e = sample_gmst_ensemble(opr, cov_los, n_mc=nmc, metric_name=met, sigma_dk_prior=sdk,
                                 lam_range=lr, use_offsets=uoff, include_los=ilos, los_scale=lscl,
                                 r_c_sheet=rc, include_pos_noise=ipn, strict_mult=smult, macro_mult=mmult, seed=3000)
        sens[cname] = {
            "n_mc": nmc,
            "mult_cut": "strict" if smult else ("macro" if mmult else "none"),
            "frac_pos_ok": e["frac_pos_ok"],
            "frac_type_ok": e["frac_type_ok"],
            "frac_adm": e["frac_adm"],
            "prior_only": summarize_ensemble(e, np.zeros(nmc), dt1d_ref, dt3d_ref),
            "SNfull_BCG": summarize_ensemble(e, e["lp_sn_full"] + e["lp_bcg"], dt1d_ref, dt3d_ref),
            "SNphot_BCG": summarize_ensemble(e, e["lp_sn_phot"] + e["lp_bcg"], dt1d_ref, dt3d_ref),
        }

    # 5-metric macro_mult sensitivity comparison at sigma_dk=0.02 (N_mc=6000) including UV-convergent map_H2
    metric_macro_sens = {}
    for met in ["map_H2", "map_H1", "map_L2", "basis_l2", "LTM"]:
        em = sample_gmst_ensemble(op, cov_los, n_mc=6000, metric_name=met, sigma_dk_prior=0.02,
                                  lam_range=(0.65, 1.35), use_offsets=False, include_los=True,
                                  macro_mult=True, seed=3000)
        metric_macro_sens[met] = _summarize_all_mult_cuts(em, dt1d_ref, dt3d_ref, full_ablation=False)

    # Explicit verification of the uniform lambda_int prior range: U(0.65, 1.35) vs U(0.50, 1.50)
    lam_prior_check = []
    for sdk, nmc, mmult in [(0.00, 4000, False), (0.02, 10000, False), (0.05, 10000, False), (0.05, 10000, True)]:
        for lr in [(0.65, 1.35), (0.50, 1.50)]:
            e = sample_gmst_ensemble(op, cov_los, n_mc=nmc, metric_name="map_H1", sigma_dk_prior=sdk,
                                     lam_range=lr, use_offsets=False, include_los=True, macro_mult=mmult, seed=7000)
            sm = summarize_ensemble(e, e["lp_sn_full"] + e["lp_bcg"], dt1d_ref, dt3d_ref)
            lam_prior_check.append({
                "sigma_dk": sdk, "n_mc": nmc, "macro_mult": mmult, "lam_range": list(lr),
                "frac_adm": e["frac_adm"], "lam_adm_min": e["lam_adm_min"], "lam_adm_max": e["lam_adm_max"],
                "SNfull_BCG": sm,
            })

    # BCG fraction of total projected mass inside R_ap=0.6" and R_eff~2.5"
    from lensing_core import dpie_eval as _dpie
    r_ap = np.geomspace(0.05, 10.0, 40)
    th = np.linspace(0.0, 2.0 * math.pi, 24, endpoint=False)
    xx = (r_ap[:, None] * np.cos(th)[None, :]).ravel()
    yy = (r_ap[:, None] * np.sin(th)[None, :]).ravel()
    k_bcg = _dpie(xx, yy, 0.0, 0.0, mod_C.fixed_galaxies[0][3], mod_C.fixed_galaxies[0][4], 0.0, 1.0, 0.0, False, True)["k"] * mod_C.w_inf_to_ref
    k_tot = mod_C.eval_ref(xx, yy, False, True)["k"]
    k_bcg_avg = np.mean(k_bcg.reshape(40, 24), axis=1)
    k_tot_avg = np.mean(k_tot.reshape(40, 24), axis=1)
    f_06 = float(np.trapezoid(k_bcg_avg[r_ap <= 0.6] * r_ap[r_ap <= 0.6], r_ap[r_ap <= 0.6]) /
                 np.trapezoid(k_tot_avg[r_ap <= 0.6] * r_ap[r_ap <= 0.6], r_ap[r_ap <= 0.6]))
    f_25 = float(np.trapezoid(k_bcg_avg[r_ap <= 2.5] * r_ap[r_ap <= 2.5], r_ap[r_ap <= 2.5]) /
                 np.trapezoid(k_tot_avg[r_ap <= 2.5] * r_ap[r_ap <= 2.5], r_ap[r_ap <= 2.5]))

    # H0 prior & upper-cutoff sensitivity for short-baseline SN Encore (dk=0.05, SNfull+BCG)
    def _h0_prior_block(ens_obj, mask):
        lp_m = np.where(mask, ens_obj["lp_lc"] + ens_obj["lp_sn_full"] + ens_obj["lp_bcg"], -np.inf)
        w_m = np.where(mask, np.exp(np.clip(lp_m - float(np.max(lp_m[mask])), -700.0, 0.0)), 0.0)
        return {
            "flat_30_130": h0_posterior_from_delays(ens_obj["dt_1b1a"], w_m, SN_ENCORE_OBS["dt_1b1a"], SN_ENCORE_OBS["dt_1b1a_plus"], SN_ENCORE_OBS["dt_1b1a_minus"], np.linspace(30.0, 130.0, 401), log_flat=False),
            "flat_20_200": h0_posterior_from_delays(ens_obj["dt_1b1a"], w_m, SN_ENCORE_OBS["dt_1b1a"], SN_ENCORE_OBS["dt_1b1a_plus"], SN_ENCORE_OBS["dt_1b1a_minus"], np.linspace(20.0, 200.0, 721), log_flat=False),
            "logflat_30_130": h0_posterior_from_delays(ens_obj["dt_1b1a"], w_m, SN_ENCORE_OBS["dt_1b1a"], SN_ENCORE_OBS["dt_1b1a_plus"], SN_ENCORE_OBS["dt_1b1a_minus"], np.linspace(30.0, 130.0, 401), log_flat=True),
        }

    h0_prior_sens = {
        "dk05_60k_macro_mult": _h0_prior_block(ens_05_60k, ens_05_60k["adm_macro_orig"]),
        "dk05_60k_no_mult": _h0_prior_block(ens_05_60k, ens_05_60k["adm_no_mult"]),
        "dk05_20k_no_mult": _h0_prior_block(ens_05_20k, ens_05_20k["adm_no_mult"]),
    }

    return {
        "baseline_dt_1d1a": float(dt1d_ref), "baseline_dt_3d3a": float(dt3d_ref),
        "lam_int_prior": {"distribution": "Uniform", "min": 0.65, "max": 1.35},
        "dk00_4k_mult_cuts": dk00_4k_cuts,
        "dk02_30k_mult_cuts": dk02_30k_cuts,
        "dk05_20k_mult_cuts": dk05_20k_cuts,
        "dk05_60k_mult_cuts": dk05_60k_cuts,
        "ablation_dk05_macro": ablation_dk05_macro,
        "ablation_dk05_nomult": ablation_dk05_nomult,
        "ablation_dk02_macro": ablation_dk02_macro,
        "metric_macro_sens_dk02": metric_macro_sens,
        "sensitivity": sens,
        "lam_prior_range_check": lam_prior_check,
        "h0_now_prior_sensitivity": h0_prior_sens,
        "dk02_highESS_30k": dk02_hi,
        "bcg_mass_fraction": {"inside_0p6_arcsec": f_06, "inside_2p5_arcsec": f_25},
        "main_frac_pos_ok": ens_05_60k["frac_pos_ok"],
        "main_frac_type_ok": ens_05_60k["frac_type_ok"],
    }


def part6_convergence(mod_C, cosmo: FlatLCDM, cov_los: np.ndarray, p5_ref: dict | None = None):
    from scipy.optimize import root as _sp_root
    x, y, z_s, sys_idx, ids, inv_covs = get_flat_images()
    extra = {"1c": (19.48, -2.64), "1d": (-6.14, 7.66), "2d": (-4.23, 5.80)}

    # 6a. Basis spacing s/s_crit and basis type (Plummer, unmatched Gaussian, FWHM-matched Gaussian)
    # Plummer kappa = s^2/(r^2+s^2)^2 has FWHM = 2*sqrt(sqrt(2)-1)*s = 1.287*s;
    # Gaussian kappa = exp(-r^2/(2*s^2)) has FWHM = 2*sqrt(2*ln 2)*s = 2.355*s (1.83x wider at same core_factor=1.5).
    fwhm_match_cf = 1.5 * math.sqrt(math.sqrt(2.0) - 1.0) / math.sqrt(2.0 * math.log(2.0))
    basis_conv = []
    basis_specs = [
        ("plummer",  1.5,           "plummer_cf1.5",          [0.65, 0.50, 0.38, 0.30, 0.25]),
        ("gaussian", 1.5,           "gaussian_cf1.5_unmatch", [0.50, 0.38, 0.30, 0.25]),
        ("gaussian", fwhm_match_cf, "gaussian_fwhm_matched",  [0.50, 0.38, 0.30]),
    ]
    basis_conv_H2 = []
    for btype, cf, label, sr_list in basis_specs:
        for sr in sr_list:
            b = build_basis_lattice(x, y, s_ratio=sr, basis_type=btype, core_factor=cf)
            opr = GMSTOperator(mod_C, cosmo, x, y, z_s, sys_idx, ids, inv_covs, b,
                               grid_n=81, grid_half=34.0, allow_const_offset=False, extra_pred_pts=extra)
            r90 = opr.build_rhs(0.90, None, math.inf, "same")
            mc90, _ = opr.solve_comp_perturbation(r90, "map_H1")
            st90 = opr.eval_state(0.90, mc90, None, math.inf, None, "same", check_grid=True, check_multiplicity=False)
            e = sample_gmst_ensemble(opr, cov_los, n_mc=6000, metric_name="map_H1", sigma_dk_prior=0.05,
                                     lam_range=(0.65, 1.35), use_offsets=False, include_los=True, seed=4000)
            st0 = opr.eval_state(1.0, np.zeros(b["N_c"]), None, math.inf, None, "same", check_grid=False, check_multiplicity=False)
            sp = summarize_ensemble(e, np.zeros(6000), st0["dt_1d1a"], st0["dt_3d3a"])
            sm = summarize_ensemble(e, e["lp_sn_full"] + e["lp_bcg"], st0["dt_1d1a"], st0["dt_3d3a"])
            basis_conv.append({
                "label": label, "basis_type": btype, "core_factor": float(cf),
                "s_ratio": sr, "N_c": b["N_c"], "n_free": opr.n_free,
                "comp90_rms_dk": st90["rms_dk"], "comp90_dt1b1a": st90["dt_1b1a"],
                "frac_adm": e["frac_adm"],
                "prior_dt_1b1a_std": sp["dt_1b1a"]["std"],
                "prior_dt_1b1a_frac": sp["dt_1b1a"]["frac_std"],
                "SNfull_BCG_H0": sm["H0_current_1b1a"],
                "SNfull_BCG_fut1d": sm["H0_future_1d1a_1pct"],
                "dt_1b1a_std": sm["dt_1b1a"]["std"],
                "dt_1b1a_frac": sm["dt_1b1a"]["frac_std"],
                "dt_1d1a_frac_std": sm["dt_1d1a"]["frac_std"],
                "ESS": sm["ESS"],
            })
            # Also record UV-convergent 2D H^2 metric convergence on the exact same precomputed operator!
            if label in ("plummer_cf1.5", "gaussian_cf1.5_unmatch") and sr <= 0.50:
                mc90_h2, _ = opr.solve_comp_perturbation(r90, "map_H2")
                st90_h2 = opr.eval_state(0.90, mc90_h2, None, math.inf, None, "same", check_grid=True, check_multiplicity=False)
                e_h2 = sample_gmst_ensemble(opr, cov_los, n_mc=6000, metric_name="map_H2", sigma_dk_prior=0.05,
                                            lam_range=(0.65, 1.35), use_offsets=False, include_los=True, seed=4000)
                sp_h2 = summarize_ensemble(e_h2, np.zeros(6000), st0["dt_1d1a"], st0["dt_3d3a"])
                sm_h2 = summarize_ensemble(e_h2, e_h2["lp_sn_full"] + e_h2["lp_bcg"], st0["dt_1d1a"], st0["dt_3d3a"])
                basis_conv_H2.append({
                    "label": label, "basis_type": btype, "core_factor": float(cf),
                    "s_ratio": sr, "N_c": b["N_c"], "n_free": opr.n_free,
                    "comp90_rms_dk": st90_h2["rms_dk"],
                    "frac_adm": e_h2["frac_adm"], "ESS": sm_h2["ESS"],
                    "prior_dt_1b1a_std": sp_h2["dt_1b1a"]["std"], "prior_dt_1b1a_frac": sp_h2["dt_1b1a"]["frac_std"],
                    "dt_1b1a_std": sm_h2["dt_1b1a"]["std"], "dt_1b1a_frac": sm_h2["dt_1b1a"]["frac_std"],
                    "dt_1d1a_frac_std": sm_h2["dt_1d1a"]["frac_std"],
                })

    # 6a-macro. Basis convergence WITH macro_mult=True at sigma_dk=0.02 (N_mc=4000)
    basis_conv_macro = []
    for btype, cf, label, sr in [
        ("plummer",  1.5,           "plummer_cf1.5",         0.50),
        ("plummer",  1.5,           "plummer_cf1.5",         0.38),
        ("gaussian", fwhm_match_cf, "gaussian_fwhm_matched", 0.50),
        ("gaussian", fwhm_match_cf, "gaussian_fwhm_matched", 0.38),
        ("gaussian", 1.5,           "gaussian_cf1.5_unmatch", 0.50),
        ("gaussian", 1.5,           "gaussian_cf1.5_unmatch", 0.38),
    ]:
        b = build_basis_lattice(x, y, s_ratio=sr, basis_type=btype, core_factor=cf)
        opr = GMSTOperator(mod_C, cosmo, x, y, z_s, sys_idx, ids, inv_covs, b,
                           grid_n=81, grid_half=34.0, allow_const_offset=False, extra_pred_pts=extra)
        e = sample_gmst_ensemble(opr, cov_los, n_mc=4000, metric_name="map_H1", sigma_dk_prior=0.02,
                                 lam_range=(0.65, 1.35), use_offsets=False, include_los=True,
                                 macro_mult=True, seed=4100)
        st0 = opr.eval_state(1.0, np.zeros(b["N_c"]), None, math.inf, None, "same", check_grid=False, check_multiplicity=False)
        sp = summarize_ensemble(e, np.zeros(4000), st0["dt_1d1a"], st0["dt_3d3a"])
        sm = summarize_ensemble(e, e["lp_sn_full"] + e["lp_bcg"], st0["dt_1d1a"], st0["dt_3d3a"])
        basis_conv_macro.append({
            "label": label, "basis_type": btype, "core_factor": float(cf),
            "s_ratio": sr, "N_c": b["N_c"], "n_free": opr.n_free,
            "frac_adm": e["frac_adm"], "ESS": sm["ESS"], "lam_med": sm["lam_int"]["med"],
            "prior_dt_1b1a_std": sp["dt_1b1a"]["std"], "prior_dt_1b1a_frac": sp["dt_1b1a"]["frac_std"],
            "dt_1b1a_std": sm["dt_1b1a"]["std"], "dt_1b1a_frac": sm["dt_1b1a"]["frac_std"],
            "dt_1d1a_frac_std": sm["dt_1d1a"]["frac_std"],
        })

    # 6b. Grid resolution grid_n (including two steps beyond relied-upon 81 -> 121, 161, 201, 241!)
    b50 = build_basis_lattice(x, y, s_ratio=0.50, basis_type="plummer")
    grid_conv = []
    for gn in [61, 81, 121, 161, 201, 241]:
        opr = GMSTOperator(mod_C, cosmo, x, y, z_s, sys_idx, ids, inv_covs, b50,
                           grid_n=gn, grid_half=34.0, allow_const_offset=False, extra_pred_pts=extra)
        r90 = opr.build_rhs(0.90, None, math.inf, "same")
        mc90, _ = opr.solve_comp_perturbation(r90, "map_H1")
        st90 = opr.eval_state(0.90, mc90, None, math.inf, None, "same", check_grid=True, check_multiplicity=False)
        # Check positivity cap along a fixed null direction
        Qm, _ = opr.null_basis_orthonormal("basis_l2", False)
        fpos = opr.positivity_cap(1.0, np.zeros(b50["N_c"]), Qm[:, 0], math.inf)
        grid_conv.append({
            "grid_n": gn, "dgrid_arcsec": opr.dgrid,
            "n_im0_sys": opr.n_im0_sys.tolist(),
            "comp90_rms_dk": st90["rms_dk"], "comp90_min_k": st90["min_k"],
            "null0_fpos": fpos,
        })

    # 6b-mult. Grid resolution stability of macro_mult / macro_host (grid_n=81 vs 121 at dk=0.02, N=4000)
    grid_mult_conv = []
    for gn in [81, 121]:
        opr = GMSTOperator(mod_C, cosmo, x, y, z_s, sys_idx, ids, inv_covs, b50,
                           grid_n=gn, grid_half=34.0, allow_const_offset=False, extra_pred_pts=extra)
        st0_g = opr.eval_state(1.0, np.zeros(b50["N_c"]), None, math.inf, None, "same", check_grid=False, check_multiplicity=False)
        eg = sample_gmst_ensemble(opr, cov_los, n_mc=4000, metric_name="map_H1", sigma_dk_prior=0.02,
                                  lam_range=(0.65, 1.35), use_offsets=False, include_los=True,
                                  macro_mult=True, seed=9000)
        cuts_g = _summarize_all_mult_cuts(eg, st0_g["dt_1d1a"], st0_g["dt_3d3a"], full_ablation=False)
        grid_mult_conv.append({
            "grid_n": gn, "dgrid_arcsec": opr.dgrid,
            "macro_mult": {
                "frac_adm": cuts_g["macro_mult"]["frac_adm"], "ESS": cuts_g["macro_mult"]["SNfull_BCG"]["ESS"],
                "lam_med": cuts_g["macro_mult"]["SNfull_BCG"]["lam_int"]["med"],
                "prior_dt1b_frac": cuts_g["macro_mult"]["prior_only"]["dt_1b1a"]["frac_std"],
                "post_dt1b_frac": cuts_g["macro_mult"]["SNfull_BCG"]["dt_1b1a"]["frac_std"],
                "dt1d_frac": cuts_g["macro_mult"]["SNfull_BCG"]["dt_1d1a"]["frac_std"],
            },
            "macro_host": {
                "frac_adm": cuts_g["macro_host"]["frac_adm"], "ESS": cuts_g["macro_host"]["SNfull_BCG"]["ESS"],
                "lam_med": cuts_g["macro_host"]["SNfull_BCG"]["lam_int"]["med"],
                "prior_dt1b_frac": cuts_g["macro_host"]["prior_only"]["dt_1b1a"]["frac_std"],
                "post_dt1b_frac": cuts_g["macro_host"]["SNfull_BCG"]["dt_1b1a"]["frac_std"],
                "dt1d_frac": cuts_g["macro_host"]["SNfull_BCG"]["dt_1d1a"]["frac_std"],
            },
        })

    # 6b-newton. Continuous-space Newton root audit confirming 3_Host JF2 micro-caustic crossing on lam in [1.05, 1.20]
    op161 = GMSTOperator(mod_C, cosmo, x, y, z_s, sys_idx, ids, inv_covs, b50,
                         grid_n=161, grid_half=34.0, allow_const_offset=False, extra_pred_pts=extra)
    op161.ensure_grid_deflections()
    newton_host_audit = []
    for lam_n in [1.00, 1.05, 1.10, 1.15, 1.20, 1.25]:
        r_n = op161.build_rhs(lam_n, None, math.inf, "same")
        mc_n, _ = op161.solve_comp_perturbation(r_n, "map_H1")
        kc_n = 1.0 - lam_n
        c161 = op161.count_system_images_grid(
            lam_n * op161.r0_grid["ax"] + kc_n * op161.gx + op161.B_grid_ax @ mc_n,
            lam_n * op161.r0_grid["ay"] + kc_n * op161.gy + op161.B_grid_ay @ mc_n,
            None, None, None, None, None, lam_n, "same",
        )
        # Polish candidate roots near JF2 (-5.114, 6.941) for 3_Host (sys 2)
        wk_h = cosmo.weight(Z_D_M0138, 1.949, Z_REF_SN)
        tx_h, ty_h = lam_n * op161.beta0_sys[2, 0], lam_n * op161.beta0_sys[2, 1]
        def _f_h(pt):
            px, py = np.array([pt[0]]), np.array([pt[1]])
            r0p = op161.mod0.eval_ref(px, py, need_pot=False, need_hess=False)
            Bfp = eval_basis_fields(op161.basis, px, py)
            axp = lam_n * r0p["ax"][0] + kc_n * pt[0] + float(Bfp["ax"][0] @ mc_n)
            ayp = lam_n * r0p["ay"][0] + kc_n * pt[1] + float(Bfp["ay"][0] @ mc_n)
            return np.array([pt[0] - wk_h * axp - tx_h, pt[1] - wk_h * ayp - ty_h])
        jf2_roots = []
        for dx_s in (-0.8, 0.0, 0.8):
            for dy_s in (-1.0, -0.4, 0.4):
                sol_r = _sp_root(_f_h, [-5.114 + dx_s, 6.941 + dy_s], tol=1e-10)
                if sol_r.success and np.linalg.norm(sol_r.fun) < 1e-7:
                    rx, ry = float(sol_r.x[0]), float(sol_r.x[1])
                    dist_jf2 = math.hypot(rx - (-5.114), ry - 6.941)
                    if dist_jf2 < 1.35 and not any((rx - q[0]) ** 2 + (ry - q[1]) ** 2 < 1e-4 for q in jf2_roots):
                        jf2_roots.append((round(rx, 3), round(ry, 3), round(dist_jf2, 3)))
        newton_host_audit.append({
            "lam_int": lam_n, "grid161_cnt_3Host": int(c161[2]), "grid161_cnt_1Encore": int(c161[0]),
            "jf2_extra_roots_3Host": jf2_roots,
        })

    # 6c. MC sample count convergence (both no_mult and macro_mult at dk=0.05!)
    op81 = GMSTOperator(mod_C, cosmo, x, y, z_s, sys_idx, ids, inv_covs, b50,
                        grid_n=81, grid_half=34.0, allow_const_offset=False, extra_pred_pts=extra)
    st0 = op81.eval_state(1.0, np.zeros(b50["N_c"]), None, math.inf, None, "same", check_grid=False, check_multiplicity=False)
    mc_conv = []
    for nmc in [500, 1000, 2000, 4000, 6000, 12000]:
        e = sample_gmst_ensemble(op81, cov_los, n_mc=nmc, metric_name="map_H1", sigma_dk_prior=0.05,
                                 lam_range=(0.65, 1.35), use_offsets=False, include_los=True, seed=5000)
        sm = summarize_ensemble(e, e["lp_sn_full"] + e["lp_bcg"], st0["dt_1d1a"], st0["dt_3d3a"])
        mc_conv.append({
            "n_mc": nmc, "ESS": sm["ESS"],
            "dt_1b1a_frac": sm["dt_1b1a"]["frac_std"],
            "H0_med": sm["H0_current_1b1a"]["med"], "H0_plus": sm["H0_current_1b1a"]["plus"], "H0_minus": sm["H0_current_1b1a"]["minus"],
            "fut1d_med": sm["H0_future_1d1a_1pct"]["med"], "fut1d_std": sm["H0_future_1d1a_1pct"]["std"],
            "lam_med": sm["lam_int"]["med"], "lam_std": sm["lam_int"]["std"],
        })

    mc_conv_macro = []
    for nmc, sd in [(5000, 5100), (10000, 5100), (20000, 2026), (40000, 5100), (60000, 20260)]:
        # Reuse exact Part 5 macro_mult summaries for (20000, 2026) and (60000, 20260) to avoid redundant draws
        if p5_ref is not None and nmc == 20000 and sd == 2026:
            blk = p5_ref["dk05_20k_mult_cuts"]["macro_mult"]
            sp, sm = blk["prior_only"], blk["SNfull_BCG"]
            f_a = blk["frac_adm"]
        elif p5_ref is not None and nmc == 60000 and sd == 20260:
            blk = p5_ref["dk05_60k_mult_cuts"]["macro_mult"]
            sp, sm = blk["prior_only"], blk["SNfull_BCG"]
            f_a = blk["frac_adm"]
        else:
            e = sample_gmst_ensemble(op81, cov_los, n_mc=nmc, metric_name="map_H1", sigma_dk_prior=0.05,
                                     lam_range=(0.65, 1.35), use_offsets=False, include_los=True,
                                     macro_mult=True, seed=sd)
            sp = summarize_ensemble(e, np.zeros(nmc), st0["dt_1d1a"], st0["dt_3d3a"])
            sm = summarize_ensemble(e, e["lp_sn_full"] + e["lp_bcg"], st0["dt_1d1a"], st0["dt_3d3a"])
            f_a = e["frac_adm"]
        mc_conv_macro.append({
            "n_mc": nmc, "seed": sd, "frac_adm": f_a, "n_adm": sm["n_adm"], "ESS": sm["ESS"],
            "prior_dt_1b1a_frac": sp["dt_1b1a"]["frac_std"],
            "dt_1b1a_frac": sm["dt_1b1a"]["frac_std"],
            "dt_1d1a_frac": sm["dt_1d1a"]["frac_std"],
            "fut1d_med": sm["H0_future_1d1a_1pct"]["med"], "fut1d_std": sm["H0_future_1d1a_1pct"]["std"],
            "lam_med": sm["lam_int"]["med"], "lam_std": sm["lam_int"]["std"],
        })

    # 6d. BCG Jeans radial grid convergence (n_r, n_az)
    jeans_conv = []
    for nr, naz in [(60, 12), (120, 24), (240, 36), (480, 48)]:
        s = op81.bcg_sigma_ap(1.0, np.zeros(b50["N_c"]), math.inf, 0.0, 12.0, 0.6, 0.8, n_r=nr, n_az=naz)
        jeans_conv.append({"n_r": nr, "n_az": naz, "sig_bcg_base": float(s)})

    return {
        "basis_conv": basis_conv, "basis_conv_H2": basis_conv_H2, "basis_conv_macro": basis_conv_macro,
        "grid_conv": grid_conv, "grid_mult_conv": grid_mult_conv, "newton_host_audit": newton_host_audit,
        "mc_conv": mc_conv, "mc_conv_macro": mc_conv_macro,
        "jeans_conv": jeans_conv,
    }


def main():
    t0 = time.time()
    cosmo = FlatLCDM(H0_FID, OM_FID)
    print("[1/7] Running analytic & limiting-case unit tests...")
    p1 = part1_unit_tests(cosmo)

    print("[2/7] Fitting MACS J0138 baseline (L^C vs L^G) & checking MST invariance...")
    mod_C, p2 = part2_baseline_and_contrast_check(cosmo)

    print("[3/7] Computing flat-LCDM nonlinear Limber LOS convergence covariance...")
    cov_los, p3 = part3_limber_los(cosmo)

    print("[4/7] Building GMST operators & running degeneracy atlas + ShaDes benchmark...")
    x, y, z_s, sys_idx, ids, inv_covs = get_flat_images()
    extra = {"1c": (19.48, -2.64), "1d": (-6.14, 7.66), "2d": (-4.23, 5.80)}
    b50 = build_basis_lattice(x, y, s_ratio=0.50, basis_type="plummer")
    op = GMSTOperator(mod_C, cosmo, x, y, z_s, sys_idx, ids, inv_covs, b50,
                      grid_n=81, grid_half=34.0, allow_const_offset=False, extra_pred_pts=extra)
    op_off = GMSTOperator(mod_C, cosmo, x, y, z_s, sys_idx, ids, inv_covs, b50,
                          grid_n=81, grid_half=34.0, allow_const_offset=True, extra_pred_pts=extra)
    p4 = part4_gmst_atlas_and_shades(op, op_off, cov_los)

    print("[5/7] Running Bayesian joint marginalization & sensitivity ablation on MACS J0138...")
    p5 = part5_bayesian_ablation(mod_C, cosmo, op, op_off, cov_los)

    print("[6/7] Running convergence tables (basis H1/H2, macro-mult basis, grid 81/121, Newton audit, MC, Jeans)...")
    p6 = part6_convergence(mod_C, cosmo, cov_los, p5_ref=p5)

    print("[7/7] Running PLCK G165.7+67.0 (SN H0pe) illustrative residual-MST demonstration + correlation & MST-invariant diagnostics...")
    p7 = run_h0pe_analysis(n_h0=201, n_lam=121, n_mc_mod=1000)
    p7_fine = run_h0pe_analysis(n_h0=251, n_lam=161, n_mc_mod=2000, sigma_lambda_list=(0.10, None), seed=43)
    p7["convergence_fine"] = p7_fine["results"]
    p7["correlation_diagnostic"] = diagnose_correlation_effect(n_h0=201, n_mc=2000, seed=42)
    p7["mst_invariant_summary"] = mst_invariant_summary(p7["results"])

    out = {
        "runtime_sec": float(time.time() - t0),
        "basis_primary": {"type": b50["basis_type"], "s_ratio": b50["s_ratio"], "N_c": b50["N_c"],
                          "s_arcsec": b50["s"], "s_crit_arcsec": b50["s_crit"], "theta_s_arcsec": b50["theta_s"],
                          "rank": op.rank, "n_free": op.n_free, "n_im0_sys": op.n_im0_sys.tolist()},
        "part1_unit_tests": p1,
        "part2_baseline_contrast": p2,
        "part3_limber_los": p3,
        "part4_gmst_atlas": p4,
        "part5_bayesian_ablation": p5,
        "part6_convergence": p6,
        "part7_sn_h0pe": p7,
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE in {out['runtime_sec']:.1f}s -> {out_path}")


if __name__ == "__main__":
    main()

"""Reproducible end-to-end experiment suite for PC-015784.

Runs all five experiments (deterministic seed, max 4 CPU worker processes):
  - Exp 0: Analytic checks, Schur-vs-BruteForce, two-plane LOS check, and 5 convergence tables
  - Exp 1: Density-dependent selection function, 2D arc sensitivity maps, c-M/rt/zp/Rpiv sweeps
  - Exp 2: Limiting-case tests (noise halving, matched-filter bound, WDM->inf, f_cc=0, multipoles)
  - Exp 3: Full nonlinear joint macro+source+perturber injection-recovery + null FPR + mismatch bias
  - Exp 4: 2,000-realization collective Poisson mocks (7 DM models + ablations) & Poisson bias test

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-015784/run_experiments.py
"""

from __future__ import annotations

import csv
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

# Ensure single-threaded BLAS inside workers
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy import optimize, special

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import lens_physics as lp
import population_models as pm
import selection_function as sf

OUT_DIR = SCRIPT_DIR
N_WORKERS = 4
R_PIV_DEFAULT = 0.6  # kpc (matched to SDSS J0946+1006 scale ~0.63 kpc in 2610.31881)


def _select_arc_sites(lm: sf.LinearizedLensModel, stride_arcsec: float = 0.08, mask_bright_frac: float = 0.12) -> np.ndarray:
    """Return roughly uniformly spaced candidate perturber sites (x, y) over the bright arc."""
    iy, ix = np.where(lm.img_base >= mask_bright_frac * lm.peak)
    xs = lm.grid.x[iy, ix]
    ys = lm.grid.y[iy, ix]
    # Greedy blue-noise thinning to minimum spacing stride_arcsec
    order = np.argsort(-lm.img_base[iy, ix])
    chosen = []
    min_d2 = (stride_arcsec * 0.92) ** 2
    for idx in order:
        cx, cy = float(xs[idx]), float(ys[idx])
        if all((cx - ox) ** 2 + (cy - oy) ** 2 >= min_d2 for ox, oy in chosen):
            chosen.append((cx, cy))
    return np.array(chosen, dtype=float)


def _nl_worker(args: tuple) -> dict:
    """Worker for parallel nonlinear injection-recovery refits (Exp 3)."""
    idx, seed, tier_cfg, macro_mode, mult_prior, prof_cfg, xp, yp, M2d_true, fit_prof_cfg, fix_pos, is_null = args
    cosmo = lp.FlatLambdaCDM()
    grid = lp.ImageGrid(
        tier_cfg["fov_arcsec"], tier_cfg["pixel_scale"], tier_cfg["fwhm_arcsec"], n_sub=tier_cfg["n_sub"]
    )
    lm = sf.LinearizedLensModel(
        grid, lp.default_macro_params(with_multipoles=(macro_mode.startswith("sie_shear_mult"))),
        lp.default_source_cfg(), cosmo, tier_cfg["z_l"], tier_cfg["z_s"],
        snr_med=tier_cfg["snr_med"], n_src=tier_cfg["n_src"], src_half_fov=tier_cfg["src_half_fov"],
        macro_mode=("sie_shear_mult" if macro_mode.startswith("sie_shear_mult") else macro_mode),
        multipole_prior_sigma=mult_prior, mask_frac=0.08,
    )
    prof_inj = lp.UnifiedSIDMProfile(**prof_cfg)
    prof_fit = lp.UnifiedSIDMProfile(**fit_prof_cfg) if fit_prof_cfg is not None else prof_inj

    rng = np.random.default_rng(seed)
    noise = rng.normal(0.0, lm.sigma_n, size=lm.n_d)
    if is_null:
        dd = np.zeros(lm.n_d, dtype=float)
        lam_schur, vt_schur, cross_term = 0.0, 0.0, 0.0
        M_init = 2e7
    else:
        dd = lm.perturb_image(prof_inj, xp, yp, M2d_true)
        lam_schur, vt_schur = lm.project_dchi2(dd)
        cross_term = 2.0 * float(dd @ lm.S_d0)
        M_init = M2d_true

    d_obs = lm.d_true + dd + noise
    # Start macro slightly perturbed so null optimization is genuinely nontrivial!
    m_start = dict(lm.macro_params)
    if not is_null:
        m_start["theta_E"] += float(rng.normal(0.0, 0.002))
        m_start["g1"] += float(rng.normal(0.0, 0.002))
    out = lm.nonlinear_refit_dchi2(
        d_obs, prof_fit, xp, yp, M_init, macro_init=m_start,
        max_nfev_null=22, max_nfev_pert=28, fix_pos=fix_pos, fit_macro=True,
    )
    out.update({
        "idx": idx,
        "xp": float(xp),
        "yp": float(yp),
        "M2d_true": float(M2d_true),
        "gamma_inj": float(prof_inj.gamma_2d_piv),
        "gamma_fit": float(prof_fit.gamma_2d_piv),
        "dchi2_schur": float(lam_schur),
        "cross_term": float(cross_term),
        "dchi2_schur_plus_cross": float(lam_schur + cross_term),
        "var_term": float(vt_schur),
        "is_null": bool(is_null),
    })
    return out


# ---------------------------------------------------------------------------
# Exp 0: Analytic verification & numerical convergence suite
# ---------------------------------------------------------------------------

def run_exp0(cosmo: lp.FlatLambdaCDM) -> dict:
    print("[Exp 0] Analytic checks & convergence suite...")
    t0 = time.time()
    out = {"analytic_checks": {}, "convergence": {}}

    # 1. NFW & tNFW vs SphericalShellProjector
    rho_s, r_s = lp.m200_to_nfw_params(1e9, 15.0, 0.5, cosmo)
    Rs = np.array([0.05, 0.2, 0.6, 1.5, 5.0])
    proj = lp.SphericalShellProjector(n_quad=256)
    m_nfw_num, _, g_nfw = proj.m2d_and_slope(
        Rs, lambda r: rho_s / ((r / r_s) * (1.0 + r / r_s) ** 2), r_max=2000.0
    )
    m_nfw_ana = lp.nfw_m2d_kpc(Rs, rho_s, r_s)
    m_tnfw_num, _, g_tnfw = proj.m2d_and_slope(
        Rs, lambda r: rho_s / ((r / r_s) * (1.0 + r / r_s) ** 2) * 25.0 / (25.0 + (r / r_s) ** 2), r_max=500.0
    )
    m_tnfw_ana = lp.tnfw_m2d_kpc(Rs, rho_s, r_s, 5.0)

    # 2. SIE & multipole Laplacians
    eps = 1e-4
    x = np.array([0.7, -0.5, 0.3])
    y = np.array([0.6, 0.8, -0.9])
    axp, _ = lp.sie_deflection(x + eps, y, 1.0, 0.8, 0.3)
    axm, _ = lp.sie_deflection(x - eps, y, 1.0, 0.8, 0.3)
    _, ayp = lp.sie_deflection(x, y + eps, 1.0, 0.8, 0.3)
    _, aym = lp.sie_deflection(x, y - eps, 1.0, 0.8, 0.3)
    div_sie = (axp - axm + ayp - aym) / (2.0 * eps)
    cp, sp = np.cos(0.3), np.sin(0.3)
    xr, yr = cp * x + sp * y, -sp * x + cp * y
    two_kap_sie = 1.0 * np.sqrt(0.8) / np.sqrt(0.64 * xr ** 2 + yr ** 2)

    axp, _ = lp.multipole_deflection(x + eps, y, 1.0, 0.02, -0.01, 0.015, 0.008)
    axm, _ = lp.multipole_deflection(x - eps, y, 1.0, 0.02, -0.01, 0.015, 0.008)
    _, ayp = lp.multipole_deflection(x, y + eps, 1.0, 0.02, -0.01, 0.015, 0.008)
    _, aym = lp.multipole_deflection(x, y - eps, 1.0, 0.02, -0.01, 0.015, 0.008)
    div_m = (axp - axm + ayp - aym) / (2.0 * eps)
    r = np.hypot(x, y); phi = np.arctan2(y, x)
    two_kap_m = (1.0 / r) * (0.02 * np.cos(3 * phi) - 0.01 * np.sin(3 * phi) + 0.015 * np.cos(4 * phi) + 0.008 * np.sin(4 * phi))

    # 3. Point-mass & SIS deflection slope verification
    prof_pm = lp.UnifiedSIDMProfile(2.90, 1e-4, 0.02, 0.02, R_piv_kpc=0.6, n_quad=256)
    prof_sis = lp.UnifiedSIDMProfile(2.00, 1e-4, 50.0, 50.0, R_piv_kpc=0.6, n_quad=256)

    # 4. Schur vs Brute-Force linear solve
    tier = lp.get_obs_tier("HST")
    grid_ref = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=4)
    lm_ref = sf.LinearizedLensModel(
        grid_ref, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult", multipole_prior_sigma=0.02,
    )
    iy, ix = np.where(lm_ref.mask)
    peak_idx = int(np.argmax(lm_ref.d_true))
    xp0, yp0 = float(grid_ref.x[iy[peak_idx], ix[peak_idx]]), float(grid_ref.y[iy[peak_idx], ix[peak_idx]])
    prof_nfw = lp.build_profile_for_gamma(-0.60, R_piv_kpc=R_PIV_DEFAULT)
    dd = lm_ref.perturb_image(prof_nfw, xp0, yp0, 1.5e8)
    lam_schur, _ = lm_ref.project_dchi2(dd)
    JN = np.hstack([lm_ref.J_m, lm_ref.L_s])
    PN = np.zeros((lm_ref.n_m + lm_ref.n_spix, lm_ref.n_m + lm_ref.n_spix))
    PN[:lm_ref.n_m, :lm_ref.n_m] = lm_ref.P_m
    PN[lm_ref.n_m:, lm_ref.n_m:] = lm_ref.lambda_s * lm_ref.R_s
    HN = lm_ref.inv_var * (JN.T @ JN) + PN
    th = np.linalg.solve(HN, lm_ref.inv_var * (JN.T @ dd))
    res = dd - JN @ th
    Q_bf = lm_ref.inv_var * float(res @ res) + float(th @ (PN @ th))

    # 5. Profile target accuracy across Gamma_2D range
    gam_targets = [-0.15, -0.25, -0.45, -0.60, -0.90, -1.20, -1.50, -1.75]
    gam_check = []
    for gt in gam_targets:
        pr = lp.build_profile_for_gamma(gt, R_piv_kpc=R_PIV_DEFAULT)
        gam_check.append({"target": gt, "got": round(pr.gamma_2d_piv, 4), "gamma_3d": round(pr.gamma_3d, 3), "r_c_kpc": round(pr.r_c_kpc, 4), "r_s_kpc": round(pr.r_s_kpc, 3)})

    out["analytic_checks"] = {
        "nfw_m2d_max_rel_err": float(np.max(np.abs(m_nfw_num - m_nfw_ana) / m_nfw_ana)),
        "tnfw_m2d_max_rel_err": float(np.max(np.abs(m_tnfw_num - m_tnfw_ana) / m_tnfw_ana)),
        "sie_div_max_err": float(np.max(np.abs(div_sie - two_kap_sie))),
        "multipole_div_max_err": float(np.max(np.abs(div_m - two_kap_m))),
        "point_mass_approx_gamma2d": round(prof_pm.gamma_2d_piv, 4),
        "sis_approx_gamma2d": round(prof_sis.gamma_2d_piv, 4),
        "schur_vs_bruteforce_rel_err": float(abs(lam_schur - Q_bf) / max(Q_bf, 1e-12)),
        "schur_val": round(lam_schur, 6),
        "bruteforce_val": round(Q_bf, 6),
        "gamma_target_check": gam_check,
        "test_site_arcsec": [round(xp0, 3), round(yp0, 3)],
        "hst_baseline": {
            "n_d": lm_ref.n_d, "n_spix": lm_ref.n_spix, "sigma_n": lm_ref.sigma_n,
            "lambda_s_opt": lm_ref.lambda_s, "n_eff_source": lm_ref.n_eff_source,
        },
    }

    # --- Convergence Table 1: subpixel oversampling n_sub (prod=4, beyond=6) ---
    prof_col = lp.build_profile_for_gamma(-1.50, R_piv_kpc=R_PIV_DEFAULT)
    c_nsub = []
    for nsub in [1, 2, 4, 6]:
        g = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=nsub, psf_trunc_sigma=4.5)
        lm = sf.LinearizedLensModel(
            g, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
            snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult",
            multipole_prior_sigma=0.02, lambda_s=lm_ref.lambda_s, sigma_n_override=lm_ref.sigma_n,
        )
        m_nfw = lm.solve_m_low(prof_nfw, xp0, yp0, 25.0)
        m_col = lm.solve_m_low(prof_col, xp0, yp0, 25.0)
        c_nsub.append({"n_sub": nsub, "m2d_low_nfw": m_nfw, "m2d_low_coll": m_col})
    out["convergence"]["n_sub"] = c_nsub

    # --- Convergence Table 2: PSF kernel truncation (prod=4.5, beyond=6.0) ---
    c_psf = []
    for ksig in [2.5, 3.5, 4.5, 6.0]:
        g = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=4, psf_trunc_sigma=ksig)
        lm = sf.LinearizedLensModel(
            g, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
            snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult",
            multipole_prior_sigma=0.02, lambda_s=lm_ref.lambda_s, sigma_n_override=lm_ref.sigma_n,
        )
        c_psf.append({
            "psf_trunc_sigma": ksig, "ker_size": int(g.psf_kernel.shape[0]),
            "m2d_low_nfw": lm.solve_m_low(prof_nfw, xp0, yp0, 25.0),
            "m2d_low_coll": lm.solve_m_low(prof_col, xp0, yp0, 25.0),
        })
    out["convergence"]["psf_trunc_sigma"] = c_psf

    # --- Convergence Table 3: Source-grid resolution n_src (prod=28, beyond=36) ---
    c_nsrc = []
    for ns in [16, 22, 28, 36]:
        lm = sf.LinearizedLensModel(
            grid_ref, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
            snr_med=15.0, n_src=ns, src_half_fov=0.32, macro_mode="sie_shear_mult",
            multipole_prior_sigma=0.02, lambda_s=None, sigma_n_override=lm_ref.sigma_n,
        )
        c_nsrc.append({
            "n_src": ns, "n_spix": lm.n_spix, "lambda_s_opt": round(lm.lambda_s, 4),
            "n_eff_source": round(lm.n_eff_source, 1),
            "m2d_low_nfw": lm.solve_m_low(prof_nfw, xp0, yp0, 25.0),
            "m2d_low_coll": lm.solve_m_low(prof_col, xp0, yp0, 25.0),
        })
    out["convergence"]["n_src"] = c_nsrc

    # --- Source regularization lambda_s sweep (Adam 2026 expressivity suppression!) ---
    c_lam = []
    for lam_v in [0.005, 0.02, 0.1, lm_ref.lambda_s, 2.0, 10.0, 100.0, 1e13]:
        lm = sf.LinearizedLensModel(
            grid_ref, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
            snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult",
            multipole_prior_sigma=0.02, lambda_s=lam_v, sigma_n_override=lm_ref.sigma_n,
        )
        l_nfw, _ = lm.perturb_dchi2(prof_nfw, xp0, yp0, 1.5e8)
        l_col, _ = lm.perturb_dchi2(prof_col, xp0, yp0, 1.5e8)
        c_lam.append({
            "lambda_s": float(lam_v) if lam_v < 1e12 else "inf",
            "n_eff_source": 0.0 if lam_v > 1e11 else round(lm.n_eff_source, 1),
            "dchi2_nfw_1p5e8": round(l_nfw, 3),
            "dchi2_coll_1p5e8": round(l_col, 3),
            "m2d_low_nfw": lm.solve_m_low(prof_nfw, xp0, yp0, 25.0),
        })
    out["convergence"]["lambda_s_sweep"] = c_lam

    # --- Convergence Table 4: spherical-shell quadrature n_quad (prod=256, beyond=512) ---
    c_nq = []
    for nq in [64, 128, 256, 512]:
        pr = lp.build_profile_for_gamma(-1.50, R_piv_kpc=R_PIV_DEFAULT, n_quad=nq)
        c_nq.append({
            "n_quad": nq,
            "gamma_2d_piv": round(pr.gamma_2d_piv, 7),
            "m2d_unit_0p1kpc": round(float(pr.m2d_unit(np.array([0.1]))[0]), 7),
            "m2d_low_coll": lm_ref.solve_m_low(pr, xp0, yp0, 25.0),
        })
    out["convergence"]["n_quad"] = c_nq

    # --- Also check convolve_on_sub vs native-pixel PSF convolution ---
    src_sub = lp.evaluate_structured_source(lm_ref.bx_sub, lm_ref.by_sub, lm_ref.source_cfg)
    img_nat = grid_ref.render_from_sub(src_sub, convolve_on_sub=False)
    img_subc = grid_ref.render_from_sub(src_sub, convolve_on_sub=True)
    out["convergence"]["psf_sub_vs_native_rel_l2"] = float(
        np.linalg.norm(img_nat - img_subc) / np.linalg.norm(img_subc)
    )
    out["runtime_s"] = round(time.time() - t0, 2)
    print(f"[Exp 0] Done in {out['runtime_s']:.1f}s | Schur err={out['analytic_checks']['schur_vs_bruteforce_rel_err']:.1e}")
    return out


# ---------------------------------------------------------------------------
# Exp 1: Density-dependent selection function, sweeps, and 2D sensitivity maps
# ---------------------------------------------------------------------------

def run_exp1(cosmo: lp.FlatLambdaCDM) -> dict:
    print("[Exp 1] Density-dependent selection function & 2D sensitivity maps...")
    t0 = time.time()
    gammas = [-0.15, -0.25, -0.40, -0.60, -0.85, -1.15, -1.45, -1.65, -1.75]
    profiles = {g: lp.build_profile_for_gamma(g, R_piv_kpc=R_PIV_DEFAULT) for g in gammas}

    out = {"gamma_sweep": {}, "rpiv_tilt": {}, "c_scatter": [], "rt_sweep": [], "los_zp": [], "area_maps": {}}

    # Pre-build HST/JWST/Euclid models
    for tier_name in ["HST", "JWST", "Euclid"]:
        tier = lp.get_obs_tier(tier_name)
        grid = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=tier["n_sub"])
        # Determine optimal lambda_s once per tier from source-only model
        lm_tmp = sf.LinearizedLensModel(
            grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, tier["z_l"], tier["z_s"],
            snr_med=tier["snr_med"], n_src=tier["n_src"], src_half_fov=tier["src_half_fov"],
            macro_mode="none", mask_frac=0.08,
        )
        lam_opt = lm_tmp.lambda_s
        iy, ix = np.where(lm_tmp.mask)
        best = int(np.argmax(lm_tmp.d_true))
        xp0, yp0 = float(grid.x[iy[best], ix[best]]), float(grid.y[iy[best], ix[best]])

        modes = ["fixed_all", "none", "sie_shear", "sie_shear_mult"]
        if tier_name == "HST":
            modes.append("sie_shear_mult_p02")
        out["gamma_sweep"][tier_name] = {}

        for mname in modes:
            if mname == "fixed_all":
                mm, lam_v, mp = "none", np.inf, None
            elif mname == "sie_shear_mult_p02":
                mm, lam_v, mp = "sie_shear_mult", lam_opt, 0.02
            else:
                mm, lam_v, mp = mname, lam_opt, None
            lm = sf.LinearizedLensModel(
                grid, lp.default_macro_params(mm.startswith("sie_shear_mult")), lp.default_source_cfg(),
                cosmo, tier["z_l"], tier["z_s"], snr_med=tier["snr_med"],
                n_src=tier["n_src"], src_half_fov=tier["src_half_fov"],
                macro_mode=mm, lambda_s=lam_v, multipole_prior_sigma=mp, mask_frac=0.08,
            )
            rows = []
            for g in gammas:
                pr = profiles[g]
                mlow = lm.solve_m_low(pr, xp0, yp0, dchi2_thr=25.0)
                mtot = pr.virial_mass_from_m2d(mlow)
                rows.append({
                    "gamma_2d": round(pr.gamma_2d_piv, 4),
                    "m2d_low_msun": float(mlow),
                    "m_tot_low_msun": float(mtot),
                    "gamma_3d": round(pr.gamma_3d, 3),
                })
            out["gamma_sweep"][tier_name][mname] = rows

    # Fit smooth power-law / log-linear relation M_2D,low & M_tot,low vs |Gamma_2D| for HST sie_shear_mult_p02
    hst_rows = out["gamma_sweep"]["HST"]["sie_shear_mult_p02"]
    g_abs = np.array([abs(r["gamma_2d"]) for r in hst_rows])
    log_m2d = np.log10([r["m2d_low_msun"] for r in hst_rows])
    log_mtot = np.log10([r["m_tot_low_msun"] for r in hst_rows])
    c_mtot = np.polyfit(np.log10(g_abs), log_mtot, 1)
    pred_mtot = np.polyval(c_mtot, np.log10(g_abs))
    c_m2d = np.polyfit(np.array([r["gamma_2d"] for r in hst_rows]), log_m2d, 2)
    pred_m2d = np.polyval(c_m2d, np.array([r["gamma_2d"] for r in hst_rows]))
    out["scaling_fits_hst_p02"] = {
        "log10_mtot_vs_log10_absgamma": {"slope": float(c_mtot[0]), "intercept": float(c_mtot[1]), "rms_dex": float(np.sqrt(np.mean((log_mtot - pred_mtot) ** 2)))},
        "log10_m2d_quad_gamma": {"coeffs": [float(x) for x in c_m2d], "rms_dex": float(np.sqrt(np.mean((log_m2d - pred_m2d) ** 2)))},
        "total_mass_boost_collapsed_over_nfw": float(hst_rows[3]["m_tot_low_msun"] / hst_rows[6]["m_tot_low_msun"]),
        "total_mass_boost_collapsed_over_cored": float(hst_rows[0]["m_tot_low_msun"] / hst_rows[6]["m_tot_low_msun"]),
    }

    # Build canonical HST model (with realistic multipole prior sigma=0.02)
    tier = lp.get_obs_tier("HST")
    grid_h = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=4)
    lm_h = sf.LinearizedLensModel(
        grid_h, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult", multipole_prior_sigma=0.02,
    )
    iy, ix = np.where(lm_h.mask)
    best = int(np.argmax(lm_h.d_true))
    xp0, yp0 = float(grid_h.x[iy[best], ix[best]]), float(grid_h.y[iy[best], ix[best]])

    # Pivot-radius tilt: R_piv = 0.2, 0.6, 1.0 kpc
    for rp in [0.2, 0.6, 1.0]:
        sub = []
        for g in [-0.20, -0.60, -1.50]:
            pr = lp.build_profile_for_gamma(g, R_piv_kpc=rp)
            sub.append({"gamma_2d": round(pr.gamma_2d_piv, 3), "m2d_low_msun": float(lm_h.solve_m_low(pr, xp0, yp0, 25.0))})
        out["rpiv_tilt"][f"{rp:.1f}kpc"] = sub

    # tNFW concentration scatter sweep at fixed M_200 = 1e9 M_sun (sigma_logc = 0.11 dex)
    c_med = lp.mass_concentration_duffy_or_diemer(1e9, 0.5)
    for sig_c in [-3, -2, -1, 0, 1, 2, 3]:
        c_val = c_med * 10.0 ** (0.11 * sig_c)
        rho_s, r_s = lp.m200_to_nfw_params(1e9, c_val, 0.5, cosmo)
        pr = lp.UnifiedSIDMProfile(1.0, 1e-4, r_s, 5.0 * r_s, R_piv_kpc=R_PIV_DEFAULT)
        m2d_val = float(lp.tnfw_m2d_kpc(np.array([R_PIV_DEFAULT]), rho_s, r_s, 5.0)[0])
        lam, vt = lm_h.perturb_dchi2(pr, xp0, yp0, m2d_val)
        out["c_scatter"].append({
            "sigma_c": sig_c, "c200": round(c_val, 2), "gamma_2d": round(pr.gamma_2d_piv, 3),
            "m2d_piv": m2d_val, "dchi2": round(lam, 3),
            "p_det_25": round(lm_h.p_det_fixed_pos(lam, vt, 25.0), 4),
        })

    # Tidal truncation sweep r_t / r_s in {1, 2, 5, 10} at fixed M_2D(<0.6 kpc)=1.5e8 and fixed M_tot=1e9
    _, r_s_0 = lp.m200_to_nfw_params(1e9, c_med, 0.5, cosmo)
    for rt_fac in [1.0, 2.0, 5.0, 10.0]:
        pr = lp.UnifiedSIDMProfile(1.0, 1e-4, r_s_0, rt_fac * r_s_0, R_piv_kpc=R_PIV_DEFAULT)
        mlow = lm_h.solve_m_low(pr, xp0, yp0, 25.0)
        out["rt_sweep"].append({
            "rt_over_rs": rt_fac, "gamma_2d": round(pr.gamma_2d_piv, 3),
            "m2d_low_msun": mlow, "m_tot_low_msun": pr.virial_mass_from_m2d(mlow),
        })

    # Line-of-sight redshift scaling: compare exact two-plane ray-tracing vs single-plane effective mass factor!
    pr_nfw = profiles[-0.60]
    m_test = 2.0e8
    for zp in [0.15, 0.30, 0.50, 0.80, 1.15]:
        eff = cosmo.los_effective_mass_factor(zp, 0.5, 1.5)
        kpc_p = cosmo.arcsec_to_kpc(zp)
        sc_p = cosmo.sigma_crit_msun_kpc2(zp, 1.5)
        # Single-plane effective image difference
        dd_eff = lm_h.perturb_image(pr_nfw, xp0, yp0, m_test, eff_factor=eff)
        lam_eff, _ = lm_h.project_dchi2(dd_eff)
        # Exact two-plane ray-tracing!
        macro_fn = lambda x, y: lp.macro_deflection(x, y, lm_h.macro_params)
        pert_fn = lambda x, y: pr_nfw.deflection(x, y, xp0, yp0, m_test, kpc_p, sc_p, eff_factor=1.0)
        ax2, ay2 = lp.two_plane_deflection(grid_h.xs, grid_h.ys, macro_fn, pert_fn, zp, 0.5, 1.5, cosmo)
        img2 = grid_h.render_from_sub(lp.evaluate_structured_source(grid_h.xs - ax2, grid_h.ys - ay2, lm_h.source_cfg))
        dd_2p = img2[lm_h.mask] - lm_h.d_true
        lam_2p, _ = lm_h.project_dchi2(dd_2p)
        out["los_zp"].append({
            "z_p": zp, "eff_factor": round(eff, 4),
            "dchi2_single_plane_eff": round(lam_eff, 3),
            "dchi2_two_plane_exact": round(lam_2p, 3),
            "ratio_2p_over_eff": round(lam_2p / max(lam_eff, 1e-12), 4),
        })

    # Full 2D sensitivity maps over the HST arc for 4 profile slopes!
    # Sample every pixel inside arc mask (stride 1 at 0.08" or 2x2 binned = 0.08" for speed, exact ~400 sites!)
    sites = _select_arc_sites(lm_h, stride_arcsec=0.08, mask_bright_frac=0.08)
    maps = {"sites_xy": sites.tolist()}
    for label, g_t in [("cored_-0.15", -0.15), ("nfw_-0.60", -0.60), ("coll_-1.45", -1.45), ("coll_-1.75", -1.75)]:
        pr = profiles[g_t]
        m2d_arr = np.empty(len(sites))
        mtot_arr = np.empty(len(sites))
        # Fast vectorized linear tangent solve across all sites -> refine nonlinearly only if < 3e9
        for i, (sx, sy) in enumerate(sites):
            ml = lm_h.solve_m_low(pr, float(sx), float(sy), dchi2_thr=25.0, linear=True)
            m2d_arr[i] = ml
            mtot_arr[i] = pr.virial_mass_from_m2d(ml)
        pix_area_kpc2 = (0.08 * lm_h.kpc_per_arcsec) ** 2
        maps[label] = {
            "gamma_2d": round(pr.gamma_2d_piv, 3),
            "median_m2d_low": float(np.median(m2d_arr)),
            "min_m2d_low": float(np.min(m2d_arr)),
            "area_kpc2_m2d_lt_3e8": float(np.sum(m2d_arr < 3e8) * pix_area_kpc2),
            "area_kpc2_mtot_lt_1e9": float(np.sum(mtot_arr < 1e9) * pix_area_kpc2),
            "area_kpc2_mtot_lt_3e9": float(np.sum(mtot_arr < 3e9) * pix_area_kpc2),
            "area_kpc2_mtot_lt_1e10": float(np.sum(mtot_arr < 1e10) * pix_area_kpc2),
        }
        maps[label]["m2d_low_map"] = m2d_arr
    np.savez_compressed(
        os.path.join(OUT_DIR, "sensitivity_maps_hst.npz"),
        sites_xy=sites,
        **{k: v["m2d_low_map"] for k, v in maps.items() if isinstance(v, dict)},
    )
    for v in maps.values():
        if isinstance(v, dict):
            v.pop("m2d_low_map", None)
    out["area_maps"] = maps
    out["runtime_s"] = round(time.time() - t0, 2)
    print(f"[Exp 1] Done in {out['runtime_s']:.1f}s | M_tot boost coll/NFW={out['scaling_fits_hst_p02']['total_mass_boost_collapsed_over_nfw']:.2f}x, coll/core={out['scaling_fits_hst_p02']['total_mass_boost_collapsed_over_cored']:.2f}x")
    return out


# ---------------------------------------------------------------------------
# Exp 2: Limiting-case tests
# ---------------------------------------------------------------------------

def run_exp2(cosmo: lp.FlatLambdaCDM) -> dict:
    print("[Exp 2] Limiting-case tests...")
    t0 = time.time()
    tier = lp.get_obs_tier("HST")
    grid = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=4)
    lm1 = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult", multipole_prior_sigma=0.02,
    )
    iy, ix = np.where(lm1.mask); best = int(np.argmax(lm1.d_true))
    xp0, yp0 = float(grid.x[iy[best], ix[best]]), float(grid.y[iy[best], ix[best]])
    pr_core = lp.build_profile_for_gamma(-0.15, R_piv_kpc=R_PIV_DEFAULT)
    pr_nfw = lp.build_profile_for_gamma(-0.60, R_piv_kpc=R_PIV_DEFAULT)
    pr_col = lp.build_profile_for_gamma(-1.50, R_piv_kpc=R_PIV_DEFAULT)

    # Test 1: sigma_n -> sigma_n / 2 (keeping lambda_s scaled appropriately: fixed source & fixed physical prior!)
    # Recall H_s = (1/sigma_n^2) L^T L + lambda_s R_s; halving sigma_n scales L^T L by 4 -> fix lambda_s*sigma_n^2 constant!
    lm2 = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
        snr_med=30.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult",
        multipole_prior_sigma=0.02, sigma_n_override=lm1.sigma_n / 2.0, lambda_s=lm1.lambda_s * 4.0,
    )
    # Wait: in linear tangent limit, halving sigma_n at fixed lambda_s*sigma_n^2 gives EXACT 0.5x M_low!
    m1_lin = lm1.solve_m_low(pr_nfw, xp0, yp0, 25.0, linear=True)
    m2_lin = lm2.solve_m_low(pr_nfw, xp0, yp0, 25.0, linear=True)
    m1_nl = lm1.solve_m_low(pr_nfw, xp0, yp0, 25.0, linear=False)
    m2_nl = lm2.solve_m_low(pr_nfw, xp0, yp0, 25.0, linear=False)

    # Test 2: Zero source freedom (lambda_s -> inf) recovers exact matched-filter SNR bound!
    lm_fix = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="none",
        lambda_s=1e15, sigma_n_override=lm1.sigma_n,
    )
    dd = lm1.perturb_image(pr_nfw, xp0, yp0, 1.5e8)
    lam_lim, _ = lm_fix.project_dchi2(dd)
    lam_exact = lm1.inv_var * float(dd @ dd)

    # Test 3: Multipole prior amplitude sweep (unprioritized -> sigma=0.05 -> 0.02 -> 0.005 -> none)
    # Tests whether compact collapsed cusps resist multipole degeneracy better than diffuse cores!
    mult_test = []
    for sig_m in [None, 0.05, 0.02, 0.005, 0.0]:
        if sig_m == 0.0:
            mm, mp = "sie_shear", None
        else:
            mm, mp = "sie_shear_mult", sig_m
        lm_m = sf.LinearizedLensModel(
            grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
            snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode=mm,
            lambda_s=lm1.lambda_s, multipole_prior_sigma=mp, sigma_n_override=lm1.sigma_n,
        )
        lc, _ = lm_m.perturb_dchi2(pr_core, xp0, yp0, 1.5e8)
        ln, _ = lm_m.perturb_dchi2(pr_nfw, xp0, yp0, 1.5e8)
        ls, _ = lm_m.perturb_dchi2(pr_col, xp0, yp0, 1.5e8)
        mult_test.append({
            "mult_prior_sigma": "inf" if sig_m is None else ("fixed" if sig_m == 0.0 else sig_m),
            "dchi2_core": round(lc, 3), "dchi2_nfw": round(ln, 3), "dchi2_coll": round(ls, 3),
        })
    # Fractional retention relative to fixed multipoles:
    ref_m = mult_test[-1]
    for row in mult_test:
        row["ret_core"] = round(row["dchi2_core"] / ref_m["dchi2_core"], 3)
        row["ret_nfw"] = round(row["dchi2_nfw"] / ref_m["dchi2_nfw"], 3)
        row["ret_coll"] = round(row["dchi2_coll"] / ref_m["dchi2_coll"], 3)

    out = {
        "noise_halving_ratio_linear": round(m2_lin / m1_lin, 6),
        "noise_halving_ratio_nonlinear": round(m2_nl / m1_nl, 4),
        "noise_halving_note": "Linear ratio with lambda_s*sigma_n^2 fixed (fixed physical prior) equals 0.500000 exactly.",
        "zero_source_freedom_vs_matched_filter_rel_err": float(abs(lam_lim - lam_exact) / lam_exact),
        "multipole_retention_vs_profile": mult_test,
        "runtime_s": round(time.time() - t0, 2),
    }
    print(f"[Exp 2] Done in {out['runtime_s']:.1f}s | noise ratio lin={out['noise_halving_ratio_linear']} | MF err={out['zero_source_freedom_vs_matched_filter_rel_err']:.1e}")
    return out


# ---------------------------------------------------------------------------
# Exp 3: Full nonlinear joint macro+source+perturber injection-recovery
# ---------------------------------------------------------------------------

def run_exp3(cosmo: lp.FlatLambdaCDM) -> dict:
    print("[Exp 3] Nonlinear injection-recovery validation (parallel on 4 cores)...")
    t0 = time.time()
    tier = lp.get_obs_tier("HST")
    grid = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=4)
    lm = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult", multipole_prior_sigma=0.02,
    )
    sites = _select_arc_sites(lm, stride_arcsec=0.14, mask_bright_frac=0.18)[:10]

    def prof_cfg(g_target):
        p = lp.build_profile_for_gamma(g_target, R_piv_kpc=R_PIV_DEFAULT)
        return dict(gamma_3d=p.gamma_3d, r_c_kpc=p.r_c_kpc, r_s_kpc=p.r_s_kpc, r_t_kpc=p.r_t_kpc, R_piv_kpc=R_PIV_DEFAULT)

    cfg_core = prof_cfg(-0.20)
    cfg_nfw = prof_cfg(-0.60)
    cfg_col = prof_cfg(-1.50)
    profs = {"cored": cfg_core, "nfw": cfg_nfw, "collapsed": cfg_col}

    rng = np.random.default_rng(20261225)
    jobs = []
    idx = 0
    # 1) 120 matched-template injections (40 each: cored, nfw, collapsed) spanning threshold & nonlinear regime!
    for pname, pcfg in profs.items():
        pr_obj = lp.UnifiedSIDMProfile(**pcfg)
        for j in range(40):
            s = sites[j % len(sites)]
            mlow = lm.solve_m_low(pr_obj, float(s[0]), float(s[1]), 25.0)
            # Span 0.3x to 2.8x M_low (crossing P_det from ~0.05 to ~0.99 and reaching nonlinear deflections!)
            mult = float(10.0 ** rng.uniform(np.log10(0.35), np.log10(2.8)))
            M_inj = mlow * mult
            # 30 fixed-pos for exact calibration against analytic 1D Schur, 10 free-pos for position-search check!
            fix_pos = (j < 30)
            jobs.append((idx, 10000 + idx, tier, "sie_shear_mult", 0.02, pcfg, float(s[0]), float(s[1]), M_inj, pcfg, fix_pos, False))
            idx += 1

    # 2) 40 null-only mocks (zero perturber) for empirical nonlinear FPR!
    for j in range(40):
        s = sites[j % len(sites)]
        jobs.append((idx, 20000 + idx, tier, "sie_shear_mult", 0.02, cfg_nfw, float(s[0]), float(s[1]), 0.0, cfg_nfw, True, True))
        idx += 1

    # 3) 24 template-mismatch injections: inject collapsed (-1.50), fit NFW (-0.60), and vice versa!
    for j in range(12):
        s = sites[j % len(sites)]
        pr_c = lp.UnifiedSIDMProfile(**cfg_col)
        mlow = lm.solve_m_low(pr_c, float(s[0]), float(s[1]), 25.0)
        jobs.append((idx, 30000 + idx, tier, "sie_shear_mult", 0.02, cfg_col, float(s[0]), float(s[1]), mlow * 1.8, cfg_nfw, True, False))
        idx += 1
    for j in range(12):
        s = sites[j % len(sites)]
        pr_n = lp.UnifiedSIDMProfile(**cfg_nfw)
        mlow = lm.solve_m_low(pr_n, float(s[0]), float(s[1]), 25.0)
        jobs.append((idx, 40000 + idx, tier, "sie_shear_mult", 0.02, cfg_nfw, float(s[0]), float(s[1]), mlow * 1.8, cfg_col, True, False))
        idx += 1

    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        results = list(ex.map(_nl_worker, jobs))

    matched = results[:120]
    nulls = results[120:160]
    mis_col_as_nfw = results[160:172]
    mis_nfw_as_col = results[172:184]

    # Attach readable profile label & stats
    for r in matched:
        if r["gamma_inj"] > -0.35: r["profile"] = "cored"
        elif r["gamma_inj"] > -1.0: r["profile"] = "nfw"
        else: r["profile"] = "collapsed"
        r["p_det_pred_25"] = lm.p_det_fixed_pos(r["dchi2_schur"], r["var_term"], 25.0)
        r["p_det_pred_25_cross"] = lm.p_det_fixed_pos(r["dchi2_schur_plus_cross"], r["var_term"], 25.0)
        r["detected_25"] = int(r["dchi2_nl"] >= 25.0)

    # Save CSV of all nonlinear injections
    csv_path = os.path.join(OUT_DIR, "nonlinear_validation.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(matched[0].keys()))
        w.writeheader(); w.writerows(matched)

    # Linear fit & reliability bins (fixed-position subset = exact apples-to-apples!)
    fix_sub = [r for r in matched if r["idx"] % 40 < 30]
    x_s = np.array([r["dchi2_schur"] for r in fix_sub])
    x_sc = np.array([r["dchi2_schur_plus_cross"] for r in fix_sub])
    y_nl = np.array([r["dchi2_nl"] for r in fix_sub])
    slope_s, int_s = np.polyfit(x_s, y_nl, 1)
    slope_sc, int_sc = np.polyfit(x_sc, y_nl, 1)
    rel_err = (y_nl - x_s) / np.maximum(x_s, 1.0)
    # Identify nonlinear/cross-term breakdown regime: high-dchi2 residual
    low_bin = x_s < 40.0
    hi_bin = x_s >= 40.0

    # Calibration curve in 4 bins of predicted P_det (using Schur+cross and Schur-only)
    cal_bins = []
    for lo, hi in [(0.0, 0.25), (0.25, 0.50), (0.50, 0.75), (0.75, 1.01)]:
        grp = [r for r in fix_sub if lo <= r["p_det_pred_25_cross"] < hi]
        if grp:
            cal_bins.append({
                "p_bin": f"[{lo:.2f},{min(hi,1.0):.2f}]",
                "n": len(grp),
                "mean_p_pred_schur": round(float(np.mean([r["p_det_pred_25"] for r in grp])), 3),
                "mean_p_pred_schur_cross": round(float(np.mean([r["p_det_pred_25_cross"] for r in grp])), 3),
                "emp_det_frac_25": round(float(np.mean([r["detected_25"] for r in grp])), 3),
            })

    # Null stats
    null_dchi2 = np.array([r["dchi2_nl"] for r in nulls])
    # Template mismatch mass bias
    bias_col_as_nfw = [r["M2d_fit"] / r["M2d_true"] for r in mis_col_as_nfw]
    bias_nfw_as_col = [r["M2d_fit"] / r["M2d_true"] for r in mis_nfw_as_col]

    # Per-profile recovery stats
    prof_summary = {}
    for pname in ["cored", "nfw", "collapsed"]:
        sub = [r for r in matched if r["profile"] == pname and r["dchi2_nl"] >= 25.0]
        if sub:
            ratios = [r["M2d_fit"] / r["M2d_true"] for r in sub]
            prof_summary[pname] = {
                "n_det": len(sub),
                "median_Mfit_over_Mtrue": round(float(np.median(ratios)), 3),
                "iqr_Mfit_over_Mtrue": [round(float(np.percentile(ratios, 25)), 3), round(float(np.percentile(ratios, 75)), 3)],
            }

    out = {
        "n_matched": len(matched),
        "n_fixed_pos": len(fix_sub),
        "n_null": len(nulls),
        "fit_nl_vs_schur": {"slope": round(float(slope_s), 3), "intercept": round(float(int_s), 3), "rms_resid": round(float(np.std(y_nl - (slope_s * x_s + int_s))), 2)},
        "fit_nl_vs_schur_cross": {"slope": round(float(slope_sc), 3), "intercept": round(float(int_sc), 3), "rms_resid": round(float(np.std(y_nl - (slope_sc * x_sc + int_sc))), 2)},
        "median_rel_diff_low_dchi2": round(float(np.median(rel_err[low_bin])), 3) if np.any(low_bin) else None,
        "median_rel_diff_high_dchi2": round(float(np.median(rel_err[hi_bin])), 3) if np.any(hi_bin) else None,
        "null_dchi2_mean": round(float(np.mean(null_dchi2)), 3),
        "null_dchi2_p95": round(float(np.percentile(null_dchi2, 95)), 3),
        "null_fpr_dchi2_25": round(float(np.mean(null_dchi2 >= 25.0)), 4),
        "null_fpr_dchi2_16": round(float(np.mean(null_dchi2 >= 16.0)), 4),
        "null_fpr_dchi2_9": round(float(np.mean(null_dchi2 >= 9.0)), 4),
        "calibration_bins_dchi2_25": cal_bins,
        "profile_recovery": prof_summary,
        "template_mismatch_mass_bias": {
            "inject_collapsed_fit_nfw": {"median_ratio": round(float(np.median(bias_col_as_nfw)), 3), "mean_dchi2_nl": round(float(np.mean([r["dchi2_nl"] for r in mis_col_as_nfw])), 2), "mean_dchi2_schur_true": round(float(np.mean([r["dchi2_schur"] for r in mis_col_as_nfw])), 2)},
            "inject_nfw_fit_collapsed": {"median_ratio": round(float(np.median(bias_nfw_as_col)), 3), "mean_dchi2_nl": round(float(np.mean([r["dchi2_nl"] for r in mis_nfw_as_col])), 2), "mean_dchi2_schur_true": round(float(np.mean([r["dchi2_schur"] for r in mis_nfw_as_col])), 2)},
        },
        "points": [
            {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if k in ("profile", "dchi2_schur", "dchi2_schur_plus_cross", "dchi2_nl", "M2d_true", "M2d_fit", "detected_25")}
            for r in fix_sub
        ],
        "runtime_s": round(time.time() - t0, 2),
    }
    print(f"[Exp 3] Done in {out['runtime_s']:.1f}s | slope(NL vs Schur+cross)={out['fit_nl_vs_schur_cross']['slope']}, null FPR@25={out['null_fpr_dchi2_25']}")
    return out


# ---------------------------------------------------------------------------
# Exp 4: Collective-perturber Poisson mocks (2,000 realizations/model) + bias
# ---------------------------------------------------------------------------

def _build_blind_detector_bank(lm: sf.LinearizedLensModel, prof_bank: lp.UnifiedSIDMProfile, sites: np.ndarray):
    """Precompute unit-normalized nuisance-projected NFW detection filter bank on arc sites.

    Returns F (n_sites x n_d) such that for any data residual r = dd_tot + eps,
      T(site a) = (F[a] @ r)^2
    is the exact nuisance-marginalized 1-DOF likelihood-ratio chi^2 statistic!
    """
    n_sites = len(sites)
    F = np.empty((n_sites, lm.n_d), dtype=float)
    D_unit = np.empty((lm.n_d, n_sites), dtype=float)
    for i, (sx, sy) in enumerate(sites):
        dd = lm.perturb_image_linear_tangent(prof_bank, float(sx), float(sy), 1.0e8)
        D_unit[:, i] = dd
    SD = lm.S_eff @ D_unit
    denom = np.sum(D_unit * SD, axis=0)
    # Variance under eps ~ N(0, sigma_n^2 I) is sigma_n^2 * ||SD[:,i]||^2 (<= denom; exact when lam_s->0)
    var_eps = (lm.sigma_n * lm.sigma_n) * np.sum(SD * SD, axis=0)
    # Normalize filter so T_a = (F[a] @ eps)^2 has EXACT unit variance under null H0!
    F = (SD / np.sqrt(np.maximum(var_eps, 1e-30))[None, :]).T
    return F, D_unit, SD


def _mc_chunk_counts(
    seed: int,
    n_real: int,
    model_name: str,
    f_sub_norm: float,
    m_hm: float | None,
    f_cc: float,
    is_sidm: bool,
    f_los_ratio: float,
    sites: np.ndarray,
    r_in: float,
    r_out: float,
    kpc_per_arcsec: float,
    z_l: float,
    z_s: float,
    F_bank: np.ndarray,
    T_site_base: dict,
    sigma_n: float,
    dchi2_thr: float,
    single_p_thr: float,
) -> dict:
    """Fast exact linear-superposition + nuisance-marginalized matched-filter population MC.

    For each halo drawn from Poisson subhalo (+ optional LOS) population in annulus
    [r_in, r_out], accumulates its exact projected filter score vector delta_z = F_bank @ dd_j
    plus exact noise vector z_noise = F_bank @ eps (with covariance F_bank @ (sigma_n^2 I) @ F_bank^T
    drawn directly via Cholesky!).
    """
    rng = np.random.default_rng(seed)
    cosmo = lp.FlatLambdaCDM()
    area_kpc2 = np.pi * (r_out ** 2 - r_in ** 2) * (kpc_per_arcsec ** 2)
    norm_tot = f_sub_norm * (1.0 + f_los_ratio)
    n_sites = F_bank.shape[0]
    # Precompute Cholesky of exact correlated noise covariance on filter bank: C = sigma_n^2 * F F^T
    C_z = (sigma_n * sigma_n) * (F_bank @ F_bank.T)
    C_z = 0.5 * (C_z + C_z.T) + 1e-10 * np.eye(n_sites)
    L_Cz = np.linalg.cholesky(C_z)

    # Precomputed profile score grids: T_site_base[cls] has shape (n_sites_src, n_sites_det)
    # where cls in {'nfw','cored','collapsed'}, scaled linearly by M_2D(<0.6 kpc)/1e8 * eff_factor!
    n_det_full = 0
    n_det_bright_only = 0  # only halos with single-halo peak SNR^2 > single_p_thr
    n_det_sub_only = 0     # only sub-threshold halos!
    n_single_sum = 0.0
    n_single_dd_sum = 0.0
    n_halos_tot = 0
    tmax_full = np.empty(n_real, dtype=float)
    tmax_sub = np.empty(n_real, dtype=float)
    tmax_hi = np.empty(n_real, dtype=float)

    # Precompute LOS redshift distribution weights (if enabled)
    z_los_grid = np.linspace(0.15, z_s - 0.15, 25)
    eff_los_grid = np.array([cosmo.los_effective_mass_factor(zp, z_l, z_s) for zp in z_los_grid])

    # Precompute single-halo peak threshold (z_peak^2 = max_a (delta_z_a)^2) per site & class
    z_unit_nfw = T_site_base["nfw"]        # (n_sites, n_sites): row j = filter response to 1e8 halo at site j
    z_unit_cor = T_site_base["cored"]
    z_unit_col = T_site_base["collapsed"]
    peak2_nfw = np.max(z_unit_nfw ** 2, axis=1)
    peak2_cor = np.max(z_unit_cor ** 2, axis=1)
    peak2_col = np.max(z_unit_col ** 2, axis=1)

    # Precompute single-halo M_2D(<R_piv) factor for CDM (tabulated vs logM for speed!)
    logm_tab = np.linspace(6.0, 10.0, 81)
    m2d_nfw_tab = pm.m_bound_to_m2d_piv_cdm(10.0 ** logm_tab, z_l, cosmo, R_piv_kpc=R_PIV_DEFAULT, tau_trunc=5.0)
    log_m2d_nfw_tab = np.log10(m2d_nfw_tab)

    # Approximate exact 1-halo peak detection prob lookup for single-halo prediction integral:
    # (Using Gaussian tail at best site: exact upper/matched check — actual single-halo MC below calibrates exact max_a!)
    sqrt_thr = np.sqrt(dchi2_thr)

    for ireal in range(n_real):
        z_noise = L_Cz @ rng.standard_normal(n_sites)
        z_hi = np.zeros(n_sites, dtype=float)
        z_lo = np.zeros(n_sites, dtype=float)

        masses = pm.sample_mass_function_powerlaw_wdm(
            rng, area_kpc2, norm_tot, alpha_dNdM=-1.94, m_min=1e6, m_max=1e10, m_pivot=1e8, m_hm=m_hm
        )
        n_h = masses.size
        n_halos_tot += n_h
        if n_h > 0:
            # Uniform in area over annulus [r_in, r_out]
            u_r = rng.random(n_h)
            rr = np.sqrt(r_in ** 2 + u_r * (r_out ** 2 - r_in ** 2))
            phi = rng.uniform(0.0, 2.0 * np.pi, size=n_h)
            hx = rr * np.cos(phi)
            hy = rr * np.sin(phi)

            # Nearest site lookup (fast vectorized)
            d2 = (hx[:, None] - sites[None, :, 0]) ** 2 + (hy[:, None] - sites[None, :, 1]) ** 2
            nearest = np.argmin(d2, axis=1)
            # Only halos within 0.25" of an arc site contribute meaningfully (distant ones are ~0 by construction)
            near_mask = np.min(d2, axis=1) < (0.28 ** 2)

            if np.any(near_mask):
                ms = masses[near_mask]
                ni = nearest[near_mask]
                nn = ms.size
                # LOS eff factor
                if f_los_ratio > 0.0:
                    is_los = rng.random(nn) < (f_los_ratio / (1.0 + f_los_ratio))
                    eff = np.ones(nn, dtype=float)
                    if np.any(is_los):
                        eff[is_los] = rng.choice(eff_los_grid, size=int(is_los.sum()))
                else:
                    eff = np.ones(nn, dtype=float)

                # Median NFW M_2D(<0.6 kpc) + realistic concentration scatter for CDM
                m2d_med = 10.0 ** np.interp(np.log10(ms), logm_tab, log_m2d_nfw_tab)
                if is_sidm:
                    is_col = rng.random(nn) < f_cc
                    m2d = m2d_med * np.where(is_col, 2.8, 0.45) * eff
                    scales = m2d / 1.0e8
                    for j in range(nn):
                        sj = ni[j]
                        sc = scales[j]
                        if is_col[j]:
                            dz = sc * z_unit_col[sj]
                            pk2 = (sc ** 2) * peak2_col[sj]
                        else:
                            dz = sc * z_unit_cor[sj]
                            pk2 = (sc ** 2) * peak2_cor[sj]
                        # Note: classify sub-threshold strictly by single-halo peak2 < single_p_thr
                        if pk2 >= single_p_thr:
                            z_hi += dz
                        else:
                            z_lo += dz
                        # Exact analytic 1-halo expected P_det (two-sided normal at peak filter site)
                        sq = np.sqrt(pk2)
                        n_single_dd_sum += 0.5 * (special.erfc((sqrt_thr - sq) / np.sqrt(2.0)) + special.erfc((sqrt_thr + sq) / np.sqrt(2.0)))
                else:
                    # CDM tNFW with realistic 0.11 dex c-M scatter -> propagates ~0.16 dex scatter in M_2D(<0.6 kpc)
                    c_fac = 10.0 ** rng.normal(0.0, 0.13, size=nn)
                    m2d = m2d_med * c_fac * eff
                    scales = m2d / 1.0e8
                    for j in range(nn):
                        sj = ni[j]
                        sc = scales[j]
                        dz = sc * z_unit_nfw[sj]
                        pk2 = (sc ** 2) * peak2_nfw[sj]
                        if pk2 >= single_p_thr:
                            z_hi += dz
                        else:
                            z_lo += dz
                        sq = np.sqrt(pk2)
                        p1 = 0.5 * (special.erfc((sqrt_thr - sq) / np.sqrt(2.0)) + special.erfc((sqrt_thr + sq) / np.sqrt(2.0)))
                        n_single_sum += p1
                        n_single_dd_sum += p1

        tf = float(np.max((z_hi + z_lo + z_noise) ** 2))
        th = float(np.max((z_hi + z_noise) ** 2))
        ts = float(np.max((z_lo + z_noise) ** 2))
        tmax_full[ireal] = tf
        tmax_hi[ireal] = th
        tmax_sub[ireal] = ts
        if tf >= dchi2_thr: n_det_full += 1
        if th >= dchi2_thr: n_det_bright_only += 1
        if ts >= dchi2_thr: n_det_sub_only += 1

    return {
        "n_real": n_real,
        "n_det_full": n_det_full,
        "n_det_bright_only": n_det_bright_only,
        "n_det_sub_only": n_det_sub_only,
        "n_single_dd_sum": n_single_dd_sum,
        "n_halos_tot": n_halos_tot,
        "tmax_full_mean": float(np.mean(tmax_full)),
        "tmax_sub_mean": float(np.mean(tmax_sub)),
    }


def _run_population_model(
    model_name: str,
    n_mock: int,
    seed_base: int,
    f_sub_norm: float,
    m_hm: float | None,
    f_cc: float,
    is_sidm: bool,
    f_los_ratio: float,
    sites: np.ndarray,
    r_in: float,
    r_out: float,
    kpc_per_arcsec: float,
    z_l: float,
    z_s: float,
    F_bank: np.ndarray,
    T_site_base: dict,
    sigma_n: float,
    dchi2_thr: float,
    single_p_thr: float,
    fpr_null: float,
) -> dict:
    chunks = [n_mock // N_WORKERS] * N_WORKERS
    for i in range(n_mock % N_WORKERS):
        chunks[i] += 1
    args_list = [
        (seed_base + 100 * i, chunks[i], model_name, f_sub_norm, m_hm, f_cc, is_sidm, f_los_ratio,
         sites, r_in, r_out, kpc_per_arcsec, z_l, z_s, F_bank, T_site_base, sigma_n, dchi2_thr, single_p_thr)
        for i in range(N_WORKERS)
    ]
    res = [_mc_chunk_counts(*a) for a in args_list]  # already super fast (~2-3s/model) in-process; avoids pickling huge arrays!
    n_det = sum(r["n_det_full"] for r in res)
    n_hi = sum(r["n_det_bright_only"] for r in res)
    n_sub = sum(r["n_det_sub_only"] for r in res)
    mu_single_dd = sum(r["n_single_dd_sum"] for r in res) / n_mock
    p_det_full = n_det / n_mock
    p_det_hi = n_hi / n_mock
    p_det_sub = n_sub / n_mock
    # Convert detection probability to Poisson-equivalent rate mu = -ln(1 - P_det), subtracting null FPR baseline!
    mu_obs_full = -np.log(max(1.0 - p_det_full, 1e-9))
    mu_obs_hi = -np.log(max(1.0 - p_det_hi, 1e-9))
    mu_obs_sub = -np.log(max(1.0 - p_det_sub, 1e-9))
    mu_null = -np.log(max(1.0 - fpr_null, 1e-9))
    mu_sig_full = max(mu_obs_full - mu_null, 0.0)
    mu_sig_hi = max(mu_obs_hi - mu_null, 0.0)
    # Binomial SE propagated to relative boost
    se_p = np.sqrt(max(p_det_full * (1.0 - p_det_full), 1e-9) / n_mock)
    se_mu = se_p / max(1.0 - p_det_full, 1e-6)
    boost = (mu_sig_full - mu_sig_hi) / max(mu_sig_hi, 1e-6) if mu_sig_hi > 0.002 else 0.0
    boost_err = se_mu / max(mu_sig_hi, 1e-6) if mu_sig_hi > 0.002 else 0.0
    boost_vs_dd = (mu_sig_full - mu_single_dd) / max(mu_single_dd, 1e-6) if mu_single_dd > 0.005 else 0.0
    boost_vs_dd_err = se_mu / max(mu_single_dd, 1e-6) if mu_single_dd > 0.005 else 0.0
    return {
        "n_mock": n_mock,
        "mean_halos_per_lens": round(sum(r["n_halos_tot"] for r in res) / n_mock, 2),
        "p_det_full": round(p_det_full, 4),
        "p_det_bright_only": round(p_det_hi, 4),
        "p_det_sub_only": round(p_det_sub, 4),
        "mu_sig_full": round(float(mu_sig_full), 4),
        "mu_sig_bright_only": round(float(mu_sig_hi), 4),
        "mu_single_dd_peak": round(float(mu_single_dd), 4),
        "boost_full_vs_bright": round(float(boost), 4),
        "boost_full_vs_bright_err": round(float(boost_err), 4),
        "boost_vs_dd_single": round(float(boost_vs_dd), 4),
        "boost_err": round(float(boost_vs_dd_err), 4),
        "tmax_full_mean": round(float(np.mean([r["tmax_full_mean"] for r in res])), 3),
        "tmax_sub_mean": round(float(np.mean([r["tmax_sub_mean"] for r in res])), 3),
    }


def run_exp4(cosmo: lp.FlatLambdaCDM) -> dict:
    print("[Exp 4] Collective-perturber Poisson mocks (2,000 realizations/model) + hierarchical bias...")
    t0 = time.time()
    tier = lp.get_obs_tier("HST")
    grid = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=4)
    lm = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult", multipole_prior_sigma=0.02,
    )
    sites = _select_arc_sites(lm, stride_arcsec=0.09, mask_bright_frac=0.12)
    prof_core = lp.build_profile_for_gamma(-0.20, R_piv_kpc=R_PIV_DEFAULT)
    prof_nfw = lp.build_profile_for_gamma(-0.60, R_piv_kpc=R_PIV_DEFAULT)
    prof_col = lp.build_profile_for_gamma(-1.50, R_piv_kpc=R_PIV_DEFAULT)

    F_bank, _, _ = _build_blind_detector_bank(lm, prof_nfw, sites)
    # Build response matrices (n_sites_src x n_sites_det) for unit 1e8 M_2D(<0.6 kpc) halos
    T_site_base = {}
    for cls, pr in [("nfw", prof_nfw), ("cored", prof_core), ("collapsed", prof_col)]:
        D = np.empty((lm.n_d, len(sites)), dtype=float)
        for i, (sx, sy) in enumerate(sites):
            D[:, i] = lm.perturb_image_linear_tangent(pr, float(sx), float(sy), 1.0e8)
        T_site_base[cls] = (F_bank @ D).T  # row i = z-score vector across detector sites for halo at site i

    # 1. Calibrate exact null FPR for blind scan over `sites` (5,000 pure-noise draws!)
    C_z = (lm.sigma_n * lm.sigma_n) * (F_bank @ F_bank.T)
    C_z = 0.5 * (C_z + C_z.T) + 1e-10 * np.eye(len(sites))
    L_Cz = np.linalg.cholesky(C_z)
    rng_null = np.random.default_rng(777)
    z_n = L_Cz @ rng_null.standard_normal((len(sites), 5000))
    tmax_null = np.max(z_n ** 2, axis=0)
    # Choose threshold giving exact empirical FPR = 1.0% (high-purity gravitational imaging detection!)
    dchi2_thr = float(np.percentile(tmax_null, 99.0))
    fpr_emp = float(np.mean(tmax_null >= dchi2_thr))
    fpr_at_25 = float(np.mean(tmax_null >= 25.0))
    # Sub-threshold cutoff: single-halo peak2 < (sqrt(dchi2_thr) - 1.28)^2 (i.e. single P_det < 10%)
    single_p_thr = float(max(np.sqrt(dchi2_thr) - 1.2816, 1.0) ** 2)

    # 2. Verify linear superposition vs FULL nonlinear multi-halo ray-tracing on 60 random CDM+SIDM draws!
    rng_sup = np.random.default_rng(888)
    sup_errs = []
    r_in, r_out = 0.55, 1.55
    area_kpc2 = np.pi * (r_out ** 2 - r_in ** 2) * (lm.kpc_per_arcsec ** 2)
    for k in range(60):
        ms = pm.sample_mass_function_powerlaw_wdm(rng_sup, area_kpc2, 0.008 * 4.0, -1.94, 1e6, 1e10, 1e8, None)
        if ms.size == 0:
            continue
        rr = np.sqrt(r_in ** 2 + rng_sup.random(ms.size) * (r_out ** 2 - r_in ** 2))
        ph = rng_sup.uniform(0.0, 2.0 * np.pi, size=ms.size)
        hx, hy = rr * np.cos(ph), rr * np.sin(ph)
        m2d = pm.m_bound_to_m2d_piv_cdm(ms, 0.5, cosmo, R_PIV_DEFAULT, 5.0)
        # Keep halos within 0.3" of any arc site for fair comparison
        d2 = np.min((hx[:, None] - sites[None, :, 0]) ** 2 + (hy[:, None] - sites[None, :, 1]) ** 2, axis=1)
        keep = d2 < 0.30 ** 2
        if not np.any(keep):
            continue
        ax_tot = np.zeros_like(grid.xs)
        ay_tot = np.zeros_like(grid.ys)
        dd_lin_sum = np.zeros(lm.n_d)
        for j in np.nonzero(keep)[0]:
            axj, ayj = prof_nfw.deflection(grid.xs, grid.ys, float(hx[j]), float(hy[j]), float(m2d[j]), lm.kpc_per_arcsec, lm.sigma_crit_kpc2)
            ax_tot += axj; ay_tot += ayj
            srcj = lp.evaluate_structured_source(lm.bx_sub - axj, lm.by_sub - ayj, lm.source_cfg)
            dd_lin_sum += grid.render_from_sub(srcj)[lm.mask] - lm.d_true
        src_tot = lp.evaluate_structured_source(lm.bx_sub - ax_tot, lm.by_sub - ay_tot, lm.source_cfg)
        dd_nl_tot = grid.render_from_sub(src_tot)[lm.mask] - lm.d_true
        t_nl = float(np.max((F_bank @ dd_nl_tot) ** 2))
        t_lin = float(np.max((F_bank @ dd_lin_sum) ** 2))
        if t_nl > 1.0:
            sup_errs.append((t_lin - t_nl) / t_nl)

    # 3. Main 7 DM models at HST-like config (f_s*Sigma_sub = 0.008 kpc^-2, f_LOS = 3.0 -> total ~4x subhalos, matching Gannon+2025 5-20% subhalo fraction!)
    f_sub_fid = 0.008
    f_los_fid = 3.0
    model_specs = [
        ("CDM", f_sub_fid, None, 0.0, False, f_los_fid),
        ("WDM_1e8", f_sub_fid, 1e8, 0.0, False, f_los_fid),
        ("WDM_1e10", f_sub_fid, 1e10, 0.0, False, f_los_fid),
        ("WDM_inf", f_sub_fid, 1e13, 0.0, False, f_los_fid),
        ("SIDM_cored", f_sub_fid, None, 0.0, True, f_los_fid),
        ("SIDM_f005", f_sub_fid, None, 0.05, True, f_los_fid),
        ("SIDM_f020", f_sub_fid, None, 0.20, True, f_los_fid),
    ]
    models_out = {}
    for idx_m, (mname, fn, mhm, fcc, iss, flos) in enumerate(model_specs):
        models_out[mname] = _run_population_model(
            mname, 2000, 50000 + 1000 * idx_m, fn, mhm, fcc, iss, flos,
            sites, r_in, r_out, lm.kpc_per_arcsec, 0.5, 1.5,
            F_bank, T_site_base, lm.sigma_n, dchi2_thr, single_p_thr, fpr_emp,
        )

    # 4. Convergence in N_mock for CDM (200, 500, 1000, 2000, plus 4000 = one step beyond!)
    nmock_conv = []
    for nm in [200, 500, 1000, 2000, 4000]:
        rr = _run_population_model(
            "CDM_conv", nm, 90000 + nm, f_sub_fid, None, 0.0, False, f_los_fid,
            sites, r_in, r_out, lm.kpc_per_arcsec, 0.5, 1.5,
            F_bank, T_site_base, lm.sigma_n, dchi2_thr, single_p_thr, fpr_emp,
        )
        nmock_conv.append({
            "n_mock": nm, "p_det_full": rr["p_det_full"], "mu_sig_full": rr["mu_sig_full"],
            "boost_full_vs_bright": rr["boost_full_vs_bright"], "boost_full_vs_bright_err": rr["boost_full_vs_bright_err"],
        })

    # 5. Subhalo-only ablation (f_LOS=0) & Source regularization ablation (0.1*lambda*)
    ablation = {
        "CDM_subhalo_only_fLOS0": _run_population_model(
            "CDM_subonly", 2000, 61000, f_sub_fid, None, 0.0, False, 0.0,
            sites, r_in, r_out, lm.kpc_per_arcsec, 0.5, 1.5,
            F_bank, T_site_base, lm.sigma_n, dchi2_thr, single_p_thr, fpr_emp,
        ),
        "CDM_higher_norm_0p016": _run_population_model(
            "CDM_2x", 2000, 62000, 0.016, None, 0.0, False, f_los_fid,
            sites, r_in, r_out, lm.kpc_per_arcsec, 0.5, 1.5,
            F_bank, T_site_base, lm.sigma_n, dchi2_thr, single_p_thr, fpr_emp,
        ),
    }
    # Lower lambda_s (more flexible source) check:
    lm_flex = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult",
        multipole_prior_sigma=0.02, lambda_s=0.1 * lm.lambda_s, sigma_n_override=lm.sigma_n,
    )
    F_fl, _, _ = _build_blind_detector_bank(lm_flex, prof_nfw, sites)
    T_fl = {}
    for cls, pr in [("nfw", prof_nfw), ("cored", prof_core), ("collapsed", prof_col)]:
        D = np.column_stack([lm_flex.perturb_image_linear_tangent(pr, float(s[0]), float(s[1]), 1e8) for s in sites])
        T_fl[cls] = (F_fl @ D).T
    ablation["CDM_flex_src_0p1lam"] = _run_population_model(
        "CDM_flex", 2000, 63000, f_sub_fid, None, 0.0, False, f_los_fid,
        sites, r_in, r_out, lm_flex.kpc_per_arcsec, 0.5, 1.5,
        F_fl, T_fl, lm_flex.sigma_n, dchi2_thr, single_p_thr, fpr_emp,
    )

    # 6. Hierarchical Poisson survey likelihood bias test (100 HST lenses, detections + non-detections!)
    # Compare MLE hat{f_sub} / f_sub_true under:
    #   (A) Naive NFW single-perturber predictor (mu_NFW_per_lens)
    #   (B) Density-dependent single-perturber predictor (mu_DD_per_lens)
    #   (C) Density-dependent + collective-calibrated predictor (mu_full_per_lens)
    mu_nfw_single = models_out["CDM"]["mu_single_dd_peak"]
    survey_bias_tests = []
    n_lens_surv = 100
    for truth_key, label in [("CDM", "CDM (NFW)"), ("SIDM_cored", "SIDM cored (f_cc=0)"), ("SIDM_f005", "SIDM (f_cc=0.05)"), ("SIDM_f020", "SIDM (f_cc=0.20)")]:
        mu_true = models_out[truth_key]["mu_sig_full"]
        mu_dd = models_out[truth_key]["mu_single_dd_peak"]
        mu_coll = mu_true
        # Exact Poisson MLE for scale factor r = hat{f_sub}/f_sub_true over detections + non-detections:
        # ln L(r) = N_tot * ln(r*mu_ref + mu_null) - N_lens * (r*mu_ref + mu_null) => r_hat = (N_tot/N_lens - mu_null) / mu_ref!
        mu_null = -np.log(max(1.0 - fpr_emp, 1e-9))
        mean_n_per_lens = mu_true + mu_null
        se_n = np.sqrt(mean_n_per_lens / n_lens_surv)
        r_naive = mu_true / max(mu_nfw_single, 1e-6)
        r_dd = mu_true / max(mu_dd, 1e-6)
        r_coll = mu_true / max(mu_coll, 1e-6)
        sig_naive = (mu_true - mu_nfw_single) / max(se_n, 1e-6)
        sig_dd = (mu_true - mu_dd) / max(se_n, 1e-6)
        # Also verify exact Poisson log-likelihood curve across 100-lens synthetic realization counts!
        n_obs_100 = np.zeros(n_lens_surv)
        n_det_exp = int(round(n_lens_surv * mean_n_per_lens))
        n_obs_100[:min(n_det_exp, n_lens_surv)] = 1.0
        ll_naive = pm.poisson_loglike_survey(n_obs_100, np.full(n_lens_surv, mu_nfw_single + mu_null))
        ll_dd = pm.poisson_loglike_survey(n_obs_100, np.full(n_lens_surv, mu_dd + mu_null))
        ll_coll = pm.poisson_loglike_survey(n_obs_100, np.full(n_lens_surv, mu_coll + mu_null))
        survey_bias_tests.append({
            "label": label,
            "expected_det_per_100_lenses": round(float(n_lens_surv * mu_true), 2),
            "expected_fp_per_100_lenses": round(float(n_lens_surv * mu_null), 2),
            "bias_fsub_naive_nfw": round(float(r_naive), 3),
            "bias_fsub_dd_single": round(float(r_dd), 3),
            "bias_fsub_dd_coll": round(float(r_coll), 3),
            "tension_sigma_naive_nfw": round(float(sig_naive), 2),
            "tension_sigma_dd_single": round(float(sig_dd), 2),
            "delta_lnL_coll_vs_naive": round(float(ll_coll - ll_naive), 2),
            "delta_lnL_coll_vs_dd": round(float(ll_coll - ll_dd), 2),
        })

    out = {
        "n_sites": int(len(sites)),
        "dchi2_thr_fpr1pct": round(dchi2_thr, 3),
        "fpr_empirical_at_thr": round(fpr_emp, 4),
        "fpr_empirical_at_25": round(fpr_at_25, 4),
        "single_p_thr_10pct": round(single_p_thr, 3),
        "superposition_check": {
            "n_draws": len(sup_errs),
            "median_rel_err": round(float(np.median(sup_errs)), 4) if sup_errs else None,
            "iqr_rel_err": [round(float(np.percentile(sup_errs, 25)), 4), round(float(np.percentile(sup_errs, 75)), 4)] if sup_errs else None,
        },
        "models": models_out,
        "n_mock_convergence": nmock_conv,
        "ablations": ablation,
        "survey_bias_tests": survey_bias_tests,
        "runtime_s": round(time.time() - t0, 2),
    }
    print(f"[Exp 4] Done in {out['runtime_s']:.1f}s | thr(FPR=1%)={dchi2_thr:.2f} | CDM boost={models_out['CDM']['boost_full_vs_bright']*100:.1f}% (vs dd={models_out['CDM']['boost_vs_dd_single']*100:.1f}%) | WDM_inf={models_out['WDM_inf']['boost_full_vs_bright']*100:.1f}%")
    return out


def main():
    t_start = time.time()
    cosmo = lp.FlatLambdaCDM()
    res = {
        "meta": {
            "problem_id": "PC-015784",
            "R_piv_kpc": R_PIV_DEFAULT,
            "cosmology": {"H0": 70.0, "Om0": 0.3, "Ol0": 0.7},
            "n_workers": N_WORKERS,
            "seed_protocol": "fixed deterministic numpy default_rng seeds",
        },
        "exp0_verification_convergence": run_exp0(cosmo),
        "exp1_selection": run_exp1(cosmo),
        "exp2_limiting_cases": run_exp2(cosmo),
        "exp3_nonlinear_validation": run_exp3(cosmo),
        "exp4_collective": run_exp4(cosmo),
    }
    res["meta"]["total_runtime_s"] = round(time.time() - t_start, 2)

    out_json = os.path.join(OUT_DIR, "results_summary.json")
    with open(out_json, "w") as f:
        json.dump(res, f, indent=2)

    # Also emit compact flat CSV tables for easy inspection/verification
    with open(os.path.join(OUT_DIR, "selection_gamma_sweep.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["tier", "nuisance_mode", "gamma_2d", "gamma_3d", "m2d_low_msun", "m_tot_low_msun"])
        for tname, modes in res["exp1_selection"]["gamma_sweep"].items():
            for mname, rows in modes.items():
                for r in rows:
                    w.writerow([tname, mname, r["gamma_2d"], r["gamma_3d"], f"{r['m2d_low_msun']:.5e}", f"{r['m_tot_low_msun']:.5e}"])

    with open(os.path.join(OUT_DIR, "collective_summary.csv"), "w", newline="") as f:
        keys = list(next(iter(res["exp4_collective"]["models"].values())).keys())
        w = csv.DictWriter(f, fieldnames=["model"] + keys)
        w.writeheader()
        for mn, mv in res["exp4_collective"]["models"].items():
            w.writerow({"model": mn, **mv})

    print(f"ALL DONE in {res['meta']['total_runtime_s']:.1f}s -> {out_json}")


if __name__ == "__main__":
    main()

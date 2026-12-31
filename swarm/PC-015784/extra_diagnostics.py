"""Targeted follow-up diagnostics for PC-015784:
1. Ray-aligned exact two-plane LOS lensing vs single-plane effective mass scaling.
2. Multi-halo linear-superposition check AFTER macro theta_E/shear/centroid refit
   (isolating genuine nonlinear perturbations from the collective mean deflection sheet).
3. Per-profile nonlinear vs Schur-complement regression breakdown + Brier scores.
4. Multipole-suppression comparison against Kollmann et al. (arXiv:2510.17956):
   m=3,4 vs m=1,3,4 vs m=1,3,4+eta across pixelized and fixed/parametric sources,
   at both the arc peak and across 20 representative arc sites.
5. Position-dependent sensitivity and effective pivot-radius diagnostics across
   20 brightness-ordered arc sites, all 258 HST arc sites, 400-site sensitivity
   maps, nuisance modes, and JWST/Euclid tiers.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 extra_diagnostics.py
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 extra_diagnostics.py --kollmann-only
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 extra_diagnostics.py --deep-checks
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 extra_diagnostics.py --position-pivot
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 extra_diagnostics.py --position-robustness
"""

from __future__ import annotations

import csv
import json
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy import optimize

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import lens_physics as lp
import population_models as pm
import selection_function as sf


def _m1_deflection(x: np.ndarray, y: np.ndarray, theta_E: float, a1: float, b1: float) -> tuple[np.ndarray, np.ndarray]:
    """Circular m=1 multipole deflection: psi_1 = 0.5*theta_E*r*ln(r)*(a1 cos phi + b1 sin phi)."""
    r = np.hypot(x, y)
    rs = np.where(r > 1e-12, r, 1e-12)
    c, s = x / rs, y / rs
    ar = 0.5 * theta_E * (np.log(rs) + 1.0) * (a1 * c + b1 * s)
    at = 0.5 * theta_E * np.log(rs) * (-a1 * s + b1 * c)
    return ar * c - at * s, ar * s + at * c


def _schur_add(S_base: np.ndarray, J_ex: np.ndarray) -> np.ndarray:
    H = J_ex.T @ (S_base @ J_ex) + 1e-10 * np.eye(J_ex.shape[1])
    Y = np.linalg.solve(np.linalg.cholesky(H), J_ex.T @ S_base)
    S = S_base - Y.T @ Y
    return 0.5 * (S + S.T)


def run_kollmann_multipole_comparison() -> dict:
    """Compare multipole suppression vs Kollmann et al. (arXiv:2510.17956, Sec. 4.4).

    Evaluates m=3,4, m=1,3,4, and m=1,3,4+radial slope eta under both regularized
    pixelized sources and fixed/parametric sources, at the HST arc peak (linear
    tangent vs nonlinear at M_2D=1.5e8 M_sun) and across 20 representative arc sites.
    """
    cosmo = lp.FlatLambdaCDM()
    tier = lp.get_obs_tier("HST")
    grid = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=4)

    lm_ss = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear",
    )
    lm_sm = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult",
        lambda_s=lm_ss.lambda_s, sigma_n_override=lm_ss.sigma_n,
    )
    lm_ss_fix = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear",
        lambda_s=1e15, sigma_n_override=lm_ss.sigma_n,
    )
    lm_sm_fix = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult",
        lambda_s=1e15, sigma_n_override=lm_ss.sigma_n,
    )

    # Extra macro columns: m=1 (a1, b1) and elliptical radial slope eta around eta=2
    eps = 1e-4
    ax0, ay0 = lp.macro_deflection(grid.xs, grid.ys, lm_ss.macro_params)
    cols = []
    for a1, b1 in ((eps, 0.0), (0.0, eps)):
        d1x, d1y = _m1_deflection(grid.xs, grid.ys, lm_ss.macro_params["theta_E"], a1, b1)
        sp = lp.evaluate_structured_source(grid.xs - (ax0 + d1x), grid.ys - (ay0 + d1y), lm_ss.source_cfg)
        sm = lp.evaluate_structured_source(grid.xs - (ax0 - d1x), grid.ys - (ay0 - d1y), lm_ss.source_cfg)
        cols.append((grid.render_from_sub(sp)[lm_ss.mask] - grid.render_from_sub(sm)[lm_ss.mask]) / (2.0 * eps))
    cp, sp_ = np.cos(lm_ss.macro_params["phi"]), np.sin(lm_ss.macro_params["phi"])
    xr = cp * grid.xs + sp_ * grid.ys
    yr = -sp_ * grid.xs + cp * grid.ys
    q = lm_ss.macro_params["q"]
    r_ell = np.sqrt(q * xr * xr + yr * yr / q + 1e-12)
    ax_sie, ay_sie = lp.sie_deflection(grid.xs, grid.ys, lm_ss.macro_params["theta_E"], q, lm_ss.macro_params["phi"])
    lnr = np.log(r_ell / lm_ss.macro_params["theta_E"])
    d_etax, d_etay = -eps * ax_sie * lnr, -eps * ay_sie * lnr
    sp = lp.evaluate_structured_source(grid.xs - (ax0 + d_etax), grid.ys - (ay0 + d_etay), lm_ss.source_cfg)
    sm = lp.evaluate_structured_source(grid.xs - (ax0 - d_etax), grid.ys - (ay0 - d_etay), lm_ss.source_cfg)
    cols.append((grid.render_from_sub(sp)[lm_ss.mask] - grid.render_from_sub(sm)[lm_ss.mask]) / (2.0 * eps))
    J_m1 = np.column_stack(cols[:2])
    J_m1_eta = np.column_stack(cols)

    S_pix_m134 = _schur_add(lm_sm.S_eff, J_m1)
    S_pix_m134_eta = _schur_add(lm_sm.S_eff, J_m1_eta)
    S_fix_m134 = _schur_add(lm_sm_fix.S_eff, J_m1)
    S_fix_m134_eta = _schur_add(lm_sm_fix.S_eff, J_m1_eta)

    iy, ix = np.where(lm_ss.mask)
    best = int(np.argmax(lm_ss.d_true))
    xp0, yp0 = float(grid.x[iy[best], ix[best]]), float(grid.y[iy[best], ix[best]])

    # Arc peak comparison: our UnifiedSIDMProfile + Kollmann-like untruncated gNFW (M200=1e9, c=13.5)
    _, r_s_koll = lp.m200_to_nfw_params(1e9, 13.5, 0.5, cosmo)
    peak_profs = [
        ("cored_-0.15", lp.build_profile_for_gamma(-0.15, R_piv_kpc=0.6)),
        ("nfw_-0.60", lp.build_profile_for_gamma(-0.60, R_piv_kpc=0.6)),
        ("coll_-1.45", lp.build_profile_for_gamma(-1.45, R_piv_kpc=0.6)),
        ("coll_-1.50", lp.build_profile_for_gamma(-1.50, R_piv_kpc=0.6)),
        ("steep_-1.75", lp.build_profile_for_gamma(-1.75, R_piv_kpc=0.6)),
        ("koll_gnfw_b0.2", lp.UnifiedSIDMProfile(0.2, 1e-4, r_s_koll, 50.0 * r_s_koll, R_piv_kpc=0.6, n_quad=128)),
        ("koll_gnfw_b1.0", lp.UnifiedSIDMProfile(1.0, 1e-4, r_s_koll, 50.0 * r_s_koll, R_piv_kpc=0.6, n_quad=128)),
        ("koll_gnfw_b2.2", lp.UnifiedSIDMProfile(2.2, 1e-4, r_s_koll, 50.0 * r_s_koll, R_piv_kpc=0.6, n_quad=128)),
    ]
    arc_peak = []
    for name, pr in peak_profs:
        dd_lin = lm_ss.perturb_image_linear_tangent(pr, xp0, yp0, 1.0e8)
        l_mf = lm_ss.inv_var * float(dd_lin @ dd_lin)
        l_pss, _ = lm_ss.project_dchi2(dd_lin)
        l_p34, _ = lm_sm.project_dchi2(dd_lin)
        l_p134 = float(dd_lin @ (S_pix_m134 @ dd_lin))
        l_fss, _ = lm_ss_fix.project_dchi2(dd_lin)
        l_f34, _ = lm_sm_fix.project_dchi2(dd_lin)
        l_f134 = float(dd_lin @ (S_fix_m134 @ dd_lin))
        dd_nl = lm_ss.perturb_image(pr, xp0, yp0, 1.5e8)
        l_pss_nl, _ = lm_ss.project_dchi2(dd_nl)
        l_p34_nl, _ = lm_sm.project_dchi2(dd_nl)
        arc_peak.append({
            "profile": name,
            "gamma_2d": round(pr.gamma_2d_piv, 3),
            "r_s_kpc": round(pr.r_s_kpc, 3),
            "r_t_kpc": round(pr.r_t_kpc, 2),
            "m_tot_at_1p5e8_m2d": float(pr.virial_mass_from_m2d(1.5e8)),
            "pix_lin_ret_m34": round(l_p34 / l_pss, 3),
            "pix_lin_ret_m134": round(l_p134 / l_pss, 3),
            "pix_lin_ret_m134_vs_mf": round(l_p134 / l_mf, 4),
            "fixsrc_lin_ret_m34": round(l_f34 / l_fss, 3),
            "fixsrc_lin_ret_m134": round(l_f134 / l_fss, 3),
            "pix_nl_1p5e8_dchi2_ss": round(l_pss_nl, 2),
            "pix_nl_1p5e8_ret_m34": round(l_p34_nl / l_pss_nl, 3),
        })

    # 20-site arc-median linear-tangent retention (removes single-site & nonlinear artifacts)
    iy_b, ix_b = np.where(lm_ss.img_base >= 0.12 * lm_ss.peak)
    order = np.argsort(-lm_ss.img_base[iy_b, ix_b])
    chosen = []
    for idx in order:
        cx, cy = float(grid.x[iy_b[idx], ix_b[idx]]), float(grid.y[iy_b[idx], ix_b[idx]])
        if all((cx - ox) ** 2 + (cy - oy) ** 2 >= (0.09 * 0.92) ** 2 for ox, oy in chosen):
            chosen.append((cx, cy))
    sites = np.array(chosen, dtype=float)
    sub20 = sites[np.linspace(0, len(sites) - 1, 20, dtype=int)]

    arc_20site = []
    for name, g in (("cored_-0.15", -0.15), ("nfw_-0.60", -0.60), ("coll_-1.45", -1.45), ("steep_-1.75", -1.75)):
        pr = lp.build_profile_for_gamma(g, R_piv_kpc=0.6)
        r = {k: [] for k in ("ss_mf", "p34", "p134", "p134e", "pmf", "f34", "f134", "f134e")}
        for sx, sy in sub20:
            dd = lm_ss.perturb_image_linear_tangent(pr, float(sx), float(sy), 1.0e8)
            l_mf = lm_ss.inv_var * float(dd @ dd)
            l_pss, _ = lm_ss.project_dchi2(dd)
            l_p34, _ = lm_sm.project_dchi2(dd)
            l_p134 = float(dd @ (S_pix_m134 @ dd))
            l_p134e = float(dd @ (S_pix_m134_eta @ dd))
            l_fss, _ = lm_ss_fix.project_dchi2(dd)
            l_f34, _ = lm_sm_fix.project_dchi2(dd)
            l_f134 = float(dd @ (S_fix_m134 @ dd))
            l_f134e = float(dd @ (S_fix_m134_eta @ dd))
            r["ss_mf"].append(l_pss / l_mf)
            r["p34"].append(l_p34 / l_pss)
            r["p134"].append(l_p134 / l_pss)
            r["p134e"].append(l_p134e / l_pss)
            r["pmf"].append(l_p134 / l_mf)
            r["f34"].append(l_f34 / l_fss)
            r["f134"].append(l_f134 / l_fss)
            r["f134e"].append(l_f134e / l_fss)
        med = {k: float(np.median(v)) for k, v in r.items()}
        arc_20site.append({
            "profile": name,
            "gamma_2d": g,
            "pix_ss_over_mf_median": round(med["ss_mf"], 4),
            "pix_m34_over_ss_median": round(med["p34"], 3),
            "pix_m34_over_ss_iqr": [round(float(np.percentile(r["p34"], 25)), 3), round(float(np.percentile(r["p34"], 75)), 3)],
            "pix_m134_over_ss_median": round(med["p134"], 3),
            "pix_m134eta_over_ss_median": round(med["p134e"], 3),
            "pix_m134_over_mf_median": round(med["pmf"], 4),
            "fixsrc_m34_over_ss_median": round(med["f34"], 3),
            "fixsrc_m134_over_ss_median": round(med["f134"], 3),
            "fixsrc_m134eta_over_ss_median": round(med["f134e"], 3),
            "mlow_shift_pix_m134": round(1.0 / np.sqrt(med["p134"]), 2),
            "mlow_shift_fixsrc_m134eta": round(1.0 / np.sqrt(med["f134e"]), 2),
        })

    # Radial offset sweep from arc peak (reproducing Kollmann et al. Sec. 4.2/4.4 loss of multipole protection off-ring)
    r0 = np.hypot(xp0, yp0)
    ux, uy = xp0 / r0, yp0 / r0
    offset_sweep = []
    for name, g in (("nfw_-0.60", -0.60), ("coll_-1.45", -1.45), ("steep_-1.75", -1.75)):
        pr = lp.build_profile_for_gamma(g, R_piv_kpc=0.6)
        for dr in (0.0, 0.25, 0.50, 0.80, 1.00):
            xp, yp = xp0 + dr * ux, yp0 + dr * uy
            dd = lm_ss.perturb_image_linear_tangent(pr, xp, yp, 1.0e8)
            l_pss, _ = lm_ss.project_dchi2(dd)
            l_p34, _ = lm_sm.project_dchi2(dd)
            l_p134 = float(dd @ (S_pix_m134 @ dd))
            l_fss, _ = lm_ss_fix.project_dchi2(dd)
            l_f134 = float(dd @ (S_fix_m134 @ dd))
            m2d_low_lin = 1.0e8 * np.sqrt(25.0 / max(l_p134, 1e-18))
            offset_sweep.append({
                "profile": name,
                "gamma_2d": g,
                "dr_arcsec": dr,
                "pix_m34_over_ss": round(l_p34 / l_pss, 3),
                "pix_m134_over_ss": round(l_p134 / l_pss, 3),
                "fixsrc_m134_over_ss": round(l_f134 / l_fss, 3),
                "m_tot_low_pix_m134_lin": float(pr.virial_mass_from_m2d(m2d_low_lin)),
            })

    # Verify m=1 multipole Laplacian: div(alpha_1) == (theta_E / r) * (a1 cos phi + b1 sin phi)
    _x = np.array([0.7, -0.5, 0.3, -0.9])
    _y = np.array([0.6, 0.8, -0.9, -0.26])
    _e = 1e-5
    _axp, _ = _m1_deflection(_x + _e, _y, 1.0, 0.03, -0.02)
    _axm, _ = _m1_deflection(_x - _e, _y, 1.0, 0.03, -0.02)
    _, _ayp = _m1_deflection(_x, _y + _e, 1.0, 0.03, -0.02)
    _, _aym = _m1_deflection(_x, _y - _e, 1.0, 0.03, -0.02)
    _r = np.hypot(_x, _y); _phi = np.arctan2(_y, _x)
    m1_div_err = float(np.max(np.abs((_axp - _axm + _ayp - _aym) / (2.0 * _e) - (1.0 / _r) * (0.03 * np.cos(_phi) - 0.02 * np.sin(_phi)))))

    return {
        "m1_laplacian_max_abs_err": m1_div_err,
        "n_arc_sites_sampled": len(sub20),
        "arc_peak_site": [round(xp0, 3), round(yp0, 3)],
        "arc_peak_comparison": arc_peak,
        "arc_20site_median_comparison": arc_20site,
        "offset_radial_sweep": offset_sweep,
    }


def run_kollmann_nonlinear_multipole_refits() -> dict:
    """Full nonlinear variable-projection noise-free multipole refits (HST arc peak).

    Directly bridges our linearized Schur-complement comparison to Kollmann et al.
    (arXiv:2510.17956, Sec. 4.4) by fitting smooth macro+source models (SIE+shear,
    +m=3,4, +m=1,3,4 with Kollmann-like bounds) to noise-free perturbed images at
    both fixed total mass M_tot=3e9 M_sun and matched Delta chi^2_ss=50.
    """
    cosmo = lp.FlatLambdaCDM()
    tier = lp.get_obs_tier("HST")
    grid = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=4)
    lm_ss = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear",
    )
    iy, ix = np.where(lm_ss.mask)
    best = int(np.argmax(lm_ss.d_true))
    xp0, yp0 = float(grid.x[iy[best], ix[best]]), float(grid.y[iy[best], ix[best]])
    sqrt_lam_LT = np.sqrt(lm_ss.lambda_s) * lm_ss._chol_R().T
    m0 = dict(lm_ss.macro_params)

    def eval_obj(d_obs, p, a1=0.0, b1=0.0, profile=None, pert_tuple=None):
        axm, aym = lp.macro_deflection(grid.xs, grid.ys, p)
        if a1 != 0.0 or b1 != 0.0:
            d1x, d1y = _m1_deflection(grid.xs, grid.ys, p["theta_E"], a1, b1)
            axm = axm + d1x; aym = aym + d1y
        bx = grid.xs - axm; by = grid.ys - aym
        if profile is not None and pert_tuple is not None:
            xp, yp, M2d = pert_tuple
            axp, ayp = profile.deflection(grid.xs, grid.ys, xp, yp, M2d, lm_ss.kpc_per_arcsec, lm_ss.sigma_crit_kpc2)
            bx = bx - axp; by = by - ayp
        L = lp.build_bilinear_source_matrix(
            bx, by, grid, lm_ss.mask, lm_ss.psf_mat,
            src_half_fov=lm_ss.src_half_fov, n_src=lm_ss.n_src,
        )[:, lm_ss.src_active]
        A = lm_ss.inv_var * (L.T @ L) + lm_ss.lambda_s * lm_ss.R_s
        rhs = lm_ss.inv_var * (L.T @ d_obs)
        c = np.linalg.cholesky(A)
        s_hat = np.linalg.solve(c.T, np.linalg.solve(c, rhs))
        res_d = (d_obs - L @ s_hat) / lm_ss.sigma_n
        return np.concatenate([res_d, sqrt_lam_LT @ s_hat])

    def nl_smooth_fit(d_obs, mode):
        if mode == "sie_shear":
            keys = ("theta_E", "q", "phi", "xc", "yc", "g1", "g2")
        elif mode == "sie_shear_m34":
            keys = ("theta_E", "q", "phi", "xc", "yc", "g1", "g2", "a3", "b3", "a4", "b4")
        else:
            keys = ("theta_E", "q", "phi", "xc", "yc", "g1", "g2", "a3", "b3", "a4", "b4", "a1", "b1")
        x0, lb, ub = [], [], []
        for k in keys:
            v = 0.0 if k in ("a1", "b1") else m0[k]
            x0.append(v)
            if k == "theta_E": lb.append(v - 0.15); ub.append(v + 0.15)
            elif k == "q": lb.append(max(0.35, v - 0.25)); ub.append(min(0.99, v + 0.25))
            elif k == "phi": lb.append(v - 0.5); ub.append(v + 0.5)
            elif k in ("xc", "yc"): lb.append(v - 0.15); ub.append(v + 0.15)
            elif k in ("g1", "g2"): lb.append(v - 0.15); ub.append(v + 0.15)
            elif k in ("a1", "b1"): lb.append(-0.20); ub.append(0.20)
            else: lb.append(v - 0.10); ub.append(v + 0.10)
        def res_fn(vec):
            p = dict(m0); a1 = b1 = 0.0
            for k, val in zip(keys, vec):
                if k == "a1": a1 = float(val)
                elif k == "b1": b1 = float(val)
                else: p[k] = float(val)
            return eval_obj(d_obs, p, a1=a1, b1=b1)
        sol = optimize.least_squares(
            res_fn, np.array(x0), bounds=(np.array(lb), np.array(ub)),
            method="trf", ftol=1e-4, xtol=1e-4, gtol=1e-4, max_nfev=35,
        )
        return float(sol.fun @ sol.fun)

    rows = []
    for name, g in (("cored_-0.15", -0.15), ("nfw_-0.60", -0.60), ("coll_-1.45", -1.45), ("steep_-1.75", -1.75)):
        pr = lp.build_profile_for_gamma(g, R_piv_kpc=0.6)
        m2d_A = 3.0e9 / pr.virial_mass_from_m2d(1.0)
        m2d_B = lm_ss.solve_m_low(pr, xp0, yp0, 50.0, linear=False)
        for tag, m2d in (("fixed_Mtot_3e9", m2d_A), ("matched_dchi2_ss_50", m2d_B)):
            dd = lm_ss.perturb_image(pr, xp0, yp0, m2d)
            d_obs = lm_ss.d_true + dd
            r_true = eval_obj(d_obs, m0, profile=pr, pert_tuple=(xp0, yp0, m2d))
            Q_true = float(r_true @ r_true)
            dq_ss = nl_smooth_fit(d_obs, "sie_shear") - Q_true
            dq_34 = nl_smooth_fit(d_obs, "sie_shear_m34") - Q_true
            dq_134 = nl_smooth_fit(d_obs, "sie_shear_m134") - Q_true
            rows.append({
                "profile": name,
                "gamma_2d": g,
                "regime": tag,
                "m2d_msun": float(m2d),
                "m_tot_msun": float(pr.virial_mass_from_m2d(m2d)),
                "dQ_sie_shear": round(dq_ss, 2),
                "dQ_m34": round(dq_34, 2),
                "dQ_m134": round(dq_134, 2),
                "ret_m34": round(dq_34 / max(dq_ss, 1e-6), 3),
                "ret_m134": round(dq_134 / max(dq_ss, 1e-6), 3),
            })
    return {"arc_peak_site": [round(xp0, 3), round(yp0, 3)], "cases": rows}


def run_sidm_cored_superposition_check() -> dict:
    """10-draw nonlinear multi-halo superposition + macro refit check for SIDM_cored."""
    import exp4_collective as e4
    cosmo = lp.FlatLambdaCDM()
    tier = lp.get_obs_tier("HST")
    grid = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=4)
    lm = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, e4.Z_L, e4.Z_S,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult", multipole_prior_sigma=0.02,
    )
    sites = e4.select_arc_sites(lm, stride_arcsec=0.09, mask_bright_frac=0.12)
    profs, _ = e4.build_mass_binned_profiles(cosmo)
    F_bank = e4.build_blind_detector_bank(lm, profs["nfw"][2], sites)

    rng_s = np.random.default_rng(12345)
    r_in, r_out = 0.55, 1.55
    area = np.pi * (r_out ** 2 - r_in ** 2) * (lm.kpc_per_arcsec ** 2)
    logm_tab = np.linspace(6.0, 10.0, 81)
    log_m2d_nfw_tab = np.log10(pm.m_bound_to_m2d_piv_cdm(10.0 ** logm_tab, e4.Z_L, cosmo, e4.R_PIV, 5.0))
    eff_los_grid = np.array([cosmo.los_effective_mass_factor(zp, e4.Z_L, e4.Z_S) for zp in np.linspace(0.15, e4.Z_S - 0.15, 25)])

    rows = []
    for k in range(10):
        ms = pm.sample_mass_function_powerlaw_wdm(rng_s, area, 0.008 * 4.0, -1.94, 1e6, 1e10, 1e8, None)
        rr = np.sqrt(r_in ** 2 + rng_s.random(ms.size) * (r_out ** 2 - r_in ** 2))
        ph = rng_s.uniform(0.0, 2.0 * np.pi, size=ms.size)
        hx, hy = rr * np.cos(ph), rr * np.sin(ph)
        d2 = np.min((hx[:, None] - sites[None, :, 0]) ** 2 + (hy[:, None] - sites[None, :, 1]) ** 2, axis=1)
        idx_k = np.nonzero(d2 < 0.30 ** 2)[0]
        is_los = rng_s.random(idx_k.size) < 0.75
        eff = np.ones(idx_k.size)
        if np.any(is_los):
            eff[is_los] = rng_s.choice(eff_los_grid, size=int(is_los.sum()))
        ax_t = np.zeros_like(grid.xs); ay_t = np.zeros_like(grid.ys)
        dd_sum = np.zeros(lm.n_d)
        for ii, j in enumerate(idx_k):
            mb = float(ms[j])
            b = int(np.clip(np.searchsorted(e4.MASS_BIN_EDGES, mb) - 1, 0, 3))
            m2d_j = float(10.0 ** np.interp(np.log10(mb), logm_tab, log_m2d_nfw_tab)) * 0.45 * float(eff[ii])
            axj, ayj = profs["cored"][b].deflection(grid.xs, grid.ys, float(hx[j]), float(hy[j]), m2d_j, lm.kpc_per_arcsec, lm.sigma_crit_kpc2)
            ax_t += axj; ay_t += ayj
            srcj = lp.evaluate_structured_source(lm.bx_sub - axj, lm.by_sub - ayj, lm.source_cfg)
            dd_sum += grid.render_from_sub(srcj)[lm.mask] - lm.d_true
        dd_nl = grid.render_from_sub(lp.evaluate_structured_source(lm.bx_sub - ax_t, lm.by_sub - ay_t, lm.source_cfg))[lm.mask] - lm.d_true

        mp0 = lm.macro_params
        def res_macro(p):
            axm, aym = lp.sie_deflection(grid.xs, grid.ys, p[0], p[1], mp0["phi"], p[2], p[3])
            sgx, sgy = lp.shear_deflection(grid.xs, grid.ys, p[4], p[5], p[2], p[3])
            mx, my = lp.multipole_deflection(grid.xs, grid.ys, p[0], mp0["a3"], mp0["b3"], mp0["a4"], mp0["b4"], p[2], p[3])
            im = grid.render_from_sub(lp.evaluate_structured_source(grid.xs - (axm + sgx + mx), grid.ys - (aym + sgy + my), lm.source_cfg))
            return (lm.d_true + dd_nl - im[lm.mask]) / lm.sigma_n
        sol = optimize.least_squares(res_macro, [1.0, 0.8, 0.0, 0.0, 0.04, -0.03], ftol=1e-4, xtol=1e-4, max_nfev=25)
        r_post = sol.fun * lm.sigma_n
        t_nl_raw = float(np.max((F_bank @ dd_nl) ** 2))
        t_nl_post = float(np.max((F_bank @ r_post) ** 2))
        t_lin = float(np.max((F_bank @ dd_sum) ** 2))
        rows.append({
            "draw": k, "n_halos": int(idx_k.size),
            "theta_E_shift": round(float(sol.x[0] - 1.0), 5),
            "T_nl_raw": round(t_nl_raw, 3), "T_nl_post_macro": round(t_nl_post, 3),
            "T_lin": round(t_lin, 3),
            "rel_err_raw": round((t_lin - t_nl_raw) / max(t_nl_raw, 1e-6), 3),
            "rel_err_post": round((t_lin - t_nl_post) / max(t_nl_post, 1e-6), 3),
        })
    rp = [r["rel_err_post"] for r in rows]
    rr_ = [r["rel_err_raw"] for r in rows]
    return {
        "summary": {
            "theta_E_shift_median": round(float(np.median([r["theta_E_shift"] for r in rows])), 5),
            "median_rel_err_raw": round(float(np.median(rr_)), 3),
            "median_rel_err_post": round(float(np.median(rp)), 3),
            "iqr_rel_err_post": [round(float(np.percentile(rp, 25)), 3), round(float(np.percentile(rp, 75)), 3)],
            "minmax_rel_err_post": [round(float(np.min(rp)), 3), round(float(np.max(rp)), 3)],
        },
        "draws": rows,
    }


def run_girsanov_small_pk_verification() -> dict:
    """Exact Girsanov / Cameron-Martin verification of pk->0 quadratic law on 200k draws."""
    import exp4_collective as e4
    cosmo = lp.FlatLambdaCDM()
    tier = lp.get_obs_tier("HST")
    grid = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=4)
    lm = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, e4.Z_L, e4.Z_S,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult", multipole_prior_sigma=0.02,
    )
    sites = e4.select_arc_sites(lm, stride_arcsec=0.09, mask_bright_frac=0.12)
    n_sites = len(sites)
    profs, _ = e4.build_mass_binned_profiles(cosmo)
    F_bank = e4.build_blind_detector_bank(lm, profs["nfw"][2], sites)
    C_z = (lm.sigma_n * lm.sigma_n) * (F_bank @ F_bank.T)
    C_z = 0.5 * (C_z + C_z.T) + 1e-10 * np.eye(n_sites)
    L_Cz = np.linalg.cholesky(C_z)

    sub10 = sites[:10]
    U_dict, V_dict, uCu_dict, norm_summary = {}, {}, {}, {}
    for cls in ("nfw", "cored", "collapsed"):
        for b in range(4):
            D = np.column_stack([lm.perturb_image_linear_tangent(profs[cls][b], float(s[0]), float(s[1]), 1e8) for s in sub10])
            Z = (F_bank @ D).T
            pk = np.sqrt(np.max(Z ** 2, axis=1))
            U = Z / pk[:, None]
            V = np.linalg.solve(C_z, U.T).T
            uCu = np.sum(U * V, axis=1)
            U_dict[(cls, b)] = U; V_dict[(cls, b)] = V; uCu_dict[(cls, b)] = uCu
            norm_summary[f"{cls}_bin{b}"] = {"median_uCu": round(float(np.median(uCu)), 2), "max_uCu": round(float(np.max(uCu)), 2)}

    thr = 15.8416
    sq_thr = np.sqrt(thr)
    rng = np.random.default_rng(20261227)
    pks = [0.25, 0.50, 0.75, 1.00, 1.50]
    keys_chk = [("nfw", 2), ("nfw", 3), ("cored", 2), ("collapsed", 2)]
    girs_p = {k: np.zeros((10, len(pks))) for k in keys_chk}
    girs_c0 = {k: np.zeros(10) for k in keys_chk}
    dir_p = {k: np.zeros((10, len(pks))) for k in keys_chk}
    fpr_cnt = 0
    n_pairs = 100000

    for _ in range(20):
        Z = L_Cz @ rng.standard_normal((n_sites, 5000))
        tm = np.max(np.abs(Z), axis=0)
        hit0 = tm >= sq_thr
        fpr_cnt += int(np.sum(hit0))
        Z_tail = Z[:, hit0]
        for k in keys_chk:
            V = V_dict[k]; uCu = uCu_dict[k]; U = U_dict[k]
            if Z_tail.shape[1] > 0:
                vz = V @ Z_tail
                girs_c0[k] += np.sum(0.5 * (vz ** 2 - uCu[:, None]), axis=1)
                for ip, pk in enumerate(pks):
                    girs_p[k][:, ip] += np.sum(np.cosh(pk * vz) * np.exp(-0.5 * pk * pk * uCu[:, None]) - 1.0, axis=1)
            for ip, pk in enumerate(pks):
                act = tm >= (sq_thr - pk - 1e-12)
                za = Z[:, act]
                if za.shape[1] == 0:
                    continue
                for i in range(10):
                    dz = pk * U[i][:, None]
                    dir_p[k][i, ip] += int(np.sum(np.any(np.abs(za + dz) >= sq_thr, axis=0))) + int(np.sum(np.any(np.abs(za - dz) >= sq_thr, axis=0)))

    fpr = fpr_cnt / n_pairs
    curves = {}
    for k in keys_chk:
        c0_m = float(np.mean(girs_c0[k] / n_pairs))
        gp = np.mean(girs_p[k] / n_pairs, axis=0)
        dp = np.mean(dir_p[k] / (2.0 * n_pairs) - fpr, axis=0)
        curves[f"{k[0]}_bin{k[1]}"] = {
            "c0_girsanov_exact": round(c0_m, 5),
            "points": [
                {
                    "pk": pk,
                    "girsanov_p_net": round(float(gp[ip]), 6),
                    "girsanov_p_over_pk2": round(float(gp[ip] / pk ** 2), 5),
                    "direct_200k_p_net": round(float(dp[ip]), 6),
                }
                for ip, pk in enumerate(pks)
            ],
        }
    return {"thr": thr, "n_antithetic_draws": 2 * n_pairs, "fpr_sample": round(fpr, 5), "uCu_norms": norm_summary, "curves": curves}


def run_kollmann_fixed_src_epl_nonlinear() -> dict:
    """Full nonlinear EPL+shear+m1,3,4 fixed-source refits (exact analog of Kollmann+ Sec. 4.4)."""
    cosmo = lp.FlatLambdaCDM()
    tier = lp.get_obs_tier("HST")
    grid = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=4)
    lm = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear",
    )
    iy, ix = np.where(lm.mask); best = int(np.argmax(lm.d_true))
    xp0, yp0 = float(grid.x[iy[best], ix[best]]), float(grid.y[iy[best], ix[best]])
    r0 = np.hypot(xp0, yp0); ux, uy = xp0 / r0, yp0 / r0
    m0 = dict(lm.macro_params)

    def eval_fixed_src(d_obs, p, a1=0.0, b1=0.0, d_eta=0.0):
        axm, aym = lp.sie_deflection(grid.xs, grid.ys, p["theta_E"], p["q"], p["phi"], p["xc"], p["yc"])
        if abs(d_eta) > 1e-12:
            cp, sp_ = np.cos(p["phi"]), np.sin(p["phi"])
            xr = cp * (grid.xs - p["xc"]) + sp_ * (grid.ys - p["yc"])
            yr = -sp_ * (grid.xs - p["xc"]) + cp * (grid.ys - p["yc"])
            r_ell = np.sqrt(p["q"] * xr * xr + yr * yr / p["q"] + 1e-12)
            fac = (r_ell / p["theta_E"]) ** (-d_eta)
            axm = axm * fac; aym = aym * fac
        sgx, sgy = lp.shear_deflection(grid.xs, grid.ys, p["g1"], p["g2"], p["xc"], p["yc"])
        mx, my = lp.multipole_deflection(grid.xs, grid.ys, p["theta_E"], p["a3"], p["b3"], p["a4"], p["b4"], p["xc"], p["yc"])
        ax = axm + sgx + mx; ay = aym + sgy + my
        if a1 != 0.0 or b1 != 0.0:
            d1x, d1y = _m1_deflection(grid.xs - p["xc"], grid.ys - p["yc"], p["theta_E"], a1, b1)
            ax = ax + d1x; ay = ay + d1y
        im = grid.render_from_sub(lp.evaluate_structured_source(grid.xs - ax, grid.ys - ay, lm.source_cfg))
        return (d_obs - im[lm.mask]) / lm.sigma_n

    def nl_fit(d_obs, mode):
        if mode == "epl_shear":
            keys = ("theta_E", "q", "phi", "xc", "yc", "g1", "g2", "d_eta")
        elif mode == "epl_shear_m34":
            keys = ("theta_E", "q", "phi", "xc", "yc", "g1", "g2", "d_eta", "a3", "b3", "a4", "b4")
        else:
            keys = ("theta_E", "q", "phi", "xc", "yc", "g1", "g2", "d_eta", "a3", "b3", "a4", "b4", "a1", "b1")
        x0, lb, ub = [], [], []
        for k in keys:
            v = 0.0 if k in ("a1", "b1", "d_eta") else m0[k]
            x0.append(v)
            if k == "theta_E": lb.append(v - 0.15); ub.append(v + 0.15)
            elif k == "q": lb.append(max(0.35, v - 0.25)); ub.append(min(0.99, v + 0.25))
            elif k == "phi": lb.append(v - 0.5); ub.append(v + 0.5)
            elif k in ("xc", "yc"): lb.append(v - 0.15); ub.append(v + 0.15)
            elif k in ("g1", "g2"): lb.append(v - 0.15); ub.append(v + 0.15)
            elif k == "d_eta": lb.append(-0.5); ub.append(0.5)
            elif k in ("a1", "b1"): lb.append(-0.20); ub.append(0.20)
            else: lb.append(v - 0.10); ub.append(v + 0.10)
        def rfn(vec):
            p = dict(m0); a1 = b1 = d_eta = 0.0
            for k, val in zip(keys, vec):
                if k == "a1": a1 = float(val)
                elif k == "b1": b1 = float(val)
                elif k == "d_eta": d_eta = float(val)
                else: p[k] = float(val)
            return eval_fixed_src(d_obs, p, a1=a1, b1=b1, d_eta=d_eta)
        sol = optimize.least_squares(
            rfn, np.array(x0), bounds=(np.array(lb), np.array(ub)),
            method="trf", ftol=1e-5, xtol=1e-5, gtol=1e-5, max_nfev=60,
        )
        return float(sol.fun @ sol.fun)

    cases = []
    for name, g, dr in (
        ("cored_-0.15", -0.15, 0.0),
        ("nfw_-0.60", -0.60, 0.0),
        ("coll_-1.45", -1.45, 0.0),
        ("steep_-1.75", -1.75, 0.0),
        ("steep_-1.75", -1.75, 1.0),
    ):
        pr = lp.build_profile_for_gamma(g, R_piv_kpc=0.6)
        m2d = 3.0e9 / pr.virial_mass_from_m2d(1.0)
        d_obs = lm.d_true + lm.perturb_image(pr, xp0 + dr * ux, yp0 + dr * uy, m2d)
        q0 = nl_fit(d_obs, "epl_shear")
        q34 = nl_fit(d_obs, "epl_shear_m34")
        q134 = nl_fit(d_obs, "epl_shear_m134")
        cases.append({
            "profile": name, "gamma_2d": g, "dr_arcsec": dr, "m_tot_msun": 3.0e9,
            "Q_epl_shear": round(q0, 2), "Q_m34": round(q34, 2), "Q_m134": round(q134, 2),
            "ret_m34": round(q34 / max(q0, 1e-9), 3), "ret_m134": round(q134 / max(q0, 1e-9), 3),
        })
    return {"arc_peak_site": [round(xp0, 3), round(yp0, 3)], "cases": cases}


def _select_brightness_ordered_sites(
    lm: sf.LinearizedLensModel,
    stride_arcsec: float = 0.09,
    mask_bright_frac: float = 0.12,
) -> np.ndarray:
    """Select arc sites in descending brightness order with blue-noise spacing."""
    iy_b, ix_b = np.where(lm.img_base >= mask_bright_frac * lm.peak)
    order = np.argsort(-lm.img_base[iy_b, ix_b])
    chosen = []
    min_d2 = (stride_arcsec * 0.92) ** 2
    for idx in order:
        cx, cy = float(lm.grid.x[iy_b[idx], ix_b[idx]]), float(lm.grid.y[iy_b[idx], ix_b[idx]])
        if all((cx - ox) ** 2 + (cy - oy) ** 2 >= min_d2 for ox, oy in chosen):
            chosen.append((cx, cy))
    return np.array(chosen, dtype=float)


def _build_hst_p02_model(cosmo: lp.FlatLambdaCDM) -> sf.LinearizedLensModel:
    tier = lp.get_obs_tier("HST")
    grid = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=4)
    return sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult", multipole_prior_sigma=0.02,
    )


def _pos_pivot_worker(task: tuple):
    """Parallel worker for position-dependence and pivot-radius diagnostics."""
    kind, payload = task
    cosmo = lp.FlatLambdaCDM()

    if kind == "hst_258_nl":
        g = float(payload)
        lm = _build_hst_p02_model(cosmo)
        sites = _select_brightness_ordered_sites(lm, stride_arcsec=0.09, mask_bright_frac=0.12)
        pr = lp.build_profile_for_gamma(g, R_piv_kpc=0.6)
        vals = np.array([lm.solve_m_low(pr, float(sx), float(sy), 25.0, linear=False) for sx, sy in sites], dtype=float)
        return kind, g, vals

    if kind == "hst_258_lin":
        g_list = [float(x) for x in payload]
        lm = _build_hst_p02_model(cosmo)
        sites = _select_brightness_ordered_sites(lm, stride_arcsec=0.09, mask_bright_frac=0.12)
        res = {}
        for g in g_list:
            pr = lp.build_profile_for_gamma(g, R_piv_kpc=0.6)
            res[g] = np.array([lm.solve_m_low(pr, float(sx), float(sy), 25.0, linear=True) for sx, sy in sites], dtype=float)
        return kind, None, res

    if kind == "hst_20_nl_extra":
        g_list = [float(x) for x in payload]
        lm = _build_hst_p02_model(cosmo)
        sites = _select_brightness_ordered_sites(lm, stride_arcsec=0.09, mask_bright_frac=0.12)
        sub20 = sites[np.linspace(0, len(sites) - 1, 20, dtype=int)]
        res = {}
        for g in g_list:
            pr = lp.build_profile_for_gamma(g, R_piv_kpc=0.6)
            res[g] = np.array([lm.solve_m_low(pr, float(sx), float(sy), 25.0, linear=False) for sx, sy in sub20], dtype=float)
        return kind, None, res

    if kind == "hst_rpiv_and_modes":
        lm = _build_hst_p02_model(cosmo)
        sites = _select_brightness_ordered_sites(lm, stride_arcsec=0.09, mask_bright_frac=0.12)
        sub20 = sites[np.linspace(0, len(sites) - 1, 20, dtype=int)]
        # Method B: re-indexed R_piv tilt across 20 sites
        rpiv_b = {}
        for rp in (0.2, 0.6, 1.0, 1.2, 1.5):
            rows_rp = []
            for g in (-0.20, -0.60, -1.50):
                pr = lp.build_profile_for_gamma(g, R_piv_kpc=rp)
                a_nl = np.array([lm.solve_m_low(pr, float(sx), float(sy), 25.0, linear=False) for sx, sy in sub20])
                a_ln = np.array([lm.solve_m_low(pr, float(sx), float(sy), 25.0, linear=True) for sx, sy in sub20])
                rows_rp.append({
                    "gamma_2d": round(pr.gamma_2d_piv, 3),
                    "peak_nl": float(a_nl[0]),
                    "med20_nl": float(np.median(a_nl)),
                    "iqr20_nl": [float(np.percentile(a_nl, 25)), float(np.percentile(a_nl, 75))],
                    "peak_lin": float(a_ln[0]),
                    "med20_lin": float(np.median(a_ln)),
                })
            rpiv_b[f"{rp:.1f}kpc"] = {
                "rows": rows_rp,
                "ratio_m1p5_over_m0p2_peak_nl": round(rows_rp[2]["peak_nl"] / rows_rp[0]["peak_nl"], 3),
                "ratio_m1p5_over_m0p2_med20_nl": round(rows_rp[2]["med20_nl"] / rows_rp[0]["med20_nl"], 3),
                "ratio_m1p5_over_m0p2_med20_lin": round(rows_rp[2]["med20_lin"] / rows_rp[0]["med20_lin"], 3),
            }
        # Nuisance-mode dependence of 20-site linear M_2D(<0.6) and R*
        gammas9 = (-0.15, -0.25, -0.40, -0.60, -0.85, -1.15, -1.45, -1.65, -1.75)
        profs9 = {g: lp.build_profile_for_gamma(g, R_piv_kpc=0.6) for g in gammas9}
        modes_out = {}
        for mname, mm, lam_v, mp in (
            ("fixed_all", "none", np.inf, None),
            ("none", "none", lm.lambda_s, None),
            ("sie_shear", "sie_shear", lm.lambda_s, None),
            ("sie_shear_mult_p02", "sie_shear_mult", lm.lambda_s, 0.02),
        ):
            lm_m = sf.LinearizedLensModel(
                lm.grid, lp.default_macro_params(mm.startswith("sie_shear_mult")), lp.default_source_cfg(), cosmo, 0.5, 1.5,
                snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode=mm, lambda_s=lam_v, multipole_prior_sigma=mp,
                sigma_n_override=lm.sigma_n,
            )
            arr9 = np.zeros((len(gammas9), len(sub20)), dtype=float)
            for ig, g in enumerate(gammas9):
                pr = profs9[g]
                for j, (sx, sy) in enumerate(sub20):
                    arr9[ig, j] = lm_m.solve_m_low(pr, float(sx), float(sy), 25.0, linear=True)
            modes_out[mname] = {"peak_lin_9": arr9[:, 0].tolist(), "med20_lin_9": np.median(arr9, axis=1).tolist()}
        return kind, None, {"rpiv_method_b": rpiv_b, "nuisance_modes_lin": modes_out}

    if kind == "tier_20":
        tier_name, stride, g_list = payload
        tier = lp.get_obs_tier(tier_name)
        grid = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=tier["n_sub"])
        lm_tmp = sf.LinearizedLensModel(
            grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, tier["z_l"], tier["z_s"],
            snr_med=tier["snr_med"], n_src=tier["n_src"], src_half_fov=tier["src_half_fov"],
            macro_mode="none", mask_frac=0.08,
        )
        lm = sf.LinearizedLensModel(
            grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, tier["z_l"], tier["z_s"],
            snr_med=tier["snr_med"], n_src=tier["n_src"], src_half_fov=tier["src_half_fov"],
            macro_mode="sie_shear_mult", lambda_s=lm_tmp.lambda_s, mask_frac=0.08,
        )
        sites = _select_brightness_ordered_sites(lm, stride_arcsec=stride, mask_bright_frac=0.12)
        sub20 = sites[np.linspace(0, len(sites) - 1, 20, dtype=int)]
        out_t = {"n_sites_total": int(len(sites)), "arc_peak_site": [round(float(sub20[0, 0]), 3), round(float(sub20[0, 1]), 3)], "slopes": {}}
        for g in g_list:
            pr = lp.build_profile_for_gamma(float(g), R_piv_kpc=0.6)
            m_nl = np.array([lm.solve_m_low(pr, float(sx), float(sy), 25.0, linear=False) for sx, sy in sub20], dtype=float)
            m_ln = np.array([lm.solve_m_low(pr, float(sx), float(sy), 25.0, linear=True) for sx, sy in sub20], dtype=float)
            out_t["slopes"][float(g)] = {"m_nl": m_nl.tolist(), "m_lin": m_ln.tolist()}
        return kind, tier_name, out_t

    raise ValueError(f"Unknown task kind: {kind}")


def run_position_pivot_diagnostics() -> dict:
    """Comprehensive position-dependence and effective pivot-radius diagnostics.

    Addresses Review Round 2 Point 1 by quantifying:
      1. HST M_2D,low(<0.6 kpc) and M_tot,low across 20 brightness-ordered arc sites
         (all 9 slopes, both nonlinear and linear Schur) and across all 258 arc sites
         (linear all 9 slopes; nonlinear 4 key slopes), plus 400-site sensitivity_maps_hst.npz.
      2. Effective pivot radius R*(x_p) minimizing slope spread in log10 M_2D,low(<R)
         across positions, brightness quartiles, nuisance modes, and observational tiers,
         plus re-indexed R_piv tilt (Method B) at arc peak vs 20-site median.
      3. JWST and Euclid 20 brightness-ordered arc-site distributions (NL and LIN).
    """
    from concurrent.futures import ProcessPoolExecutor

    t0 = time.time()
    cosmo = lp.FlatLambdaCDM()
    lm = _build_hst_p02_model(cosmo)
    sites258 = _select_brightness_ordered_sites(lm, stride_arcsec=0.09, mask_bright_frac=0.12)
    sub20_idx = np.linspace(0, len(sites258) - 1, 20, dtype=int)
    gammas9 = [-0.15, -0.25, -0.40, -0.60, -0.85, -1.15, -1.45, -1.65, -1.75]
    gammas4 = [-0.15, -0.60, -1.45, -1.75]
    profs9 = {g: lp.build_profile_for_gamma(g, R_piv_kpc=0.6) for g in gammas9}
    mtot_fac = {g: float(profs9[g].virial_mass_from_m2d(1.0)) for g in gammas9}

    # Sample local brightness at each of the 258 sites
    I_258 = np.array([
        float(lm.img_base[int(np.argmin(np.abs(lm.grid.y[:, 0] - sy))), int(np.argmin(np.abs(lm.grid.x[0, :] - sx)))])
        for sx, sy in sites258
    ], dtype=float)

    tasks = [
        ("hst_258_nl", -0.15),
        ("hst_258_nl", -0.60),
        ("hst_258_nl", -1.45),
        ("hst_258_nl", -1.75),
        ("hst_258_lin", [-0.15, -0.25, -0.40, -0.60, -0.85]),
        ("hst_258_lin", [-1.15, -1.45, -1.65, -1.75]),
        ("hst_20_nl_extra", [-0.25, -0.40, -0.85, -1.15, -1.65]),
        ("hst_rpiv_and_modes", None),
        ("tier_20", ("JWST", 0.09, gammas9)),
        ("tier_20", ("Euclid", 0.12, gammas9)),
    ]

    M258_nl = {}
    M258_lin = {}
    M20_nl = {}
    rpiv_modes = None
    tiers_raw = {}

    with ProcessPoolExecutor(max_workers=2) as ex:
        for kind, key, val in ex.map(_pos_pivot_worker, tasks):
            if kind == "hst_258_nl":
                M258_nl[key] = val
                M20_nl[key] = val[sub20_idx]
            elif kind == "hst_258_lin":
                M258_lin.update(val)
            elif kind == "hst_20_nl_extra":
                M20_nl.update(val)
            elif kind == "hst_rpiv_and_modes":
                rpiv_modes = val
            elif kind == "tier_20":
                tiers_raw[key] = val

    def _quantiles(arr: np.ndarray) -> dict:
        return {
            "peak": float(arr[0]),
            "min": float(np.min(arr)),
            "p10": float(np.percentile(arr, 10)),
            "p25": float(np.percentile(arr, 25)),
            "median": float(np.median(arr)),
            "p75": float(np.percentile(arr, 75)),
            "p90": float(np.percentile(arr, 90)),
            "max": float(np.max(arr)),
        }

    # Build HST 20-site 9-slope summary
    hst20_rows = []
    for g in gammas9:
        a_nl = M20_nl[g]
        a_ln = M258_lin[g][sub20_idx]
        fac = mtot_fac[g]
        hst20_rows.append({
            "gamma_2d": g,
            "gamma_3d": round(profs9[g].gamma_3d, 3),
            "mtot_over_m2d": round(fac, 4),
            "m2d_nl": _quantiles(a_nl),
            "m2d_lin": _quantiles(a_ln),
            "mtot_nl": _quantiles(a_nl * fac),
            "mtot_lin": _quantiles(a_ln * fac),
            "nl_over_lin_median": round(float(np.median(a_nl / a_ln)), 3),
        })

    # Write flat CSV table for HST 20-site and 258-site thresholds
    csv_path = os.path.join(SCRIPT_DIR, "position_sensitivity_hst.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "gamma_2d", "gamma_3d",
            "peak_m2d_nl", "med20_m2d_nl", "p25_20_m2d_nl", "p75_20_m2d_nl", "min20_m2d_nl", "max20_m2d_nl",
            "peak_mtot_nl", "med20_mtot_nl", "p25_20_mtot_nl", "p75_20_mtot_nl",
            "med20_m2d_lin", "med258_m2d_lin", "p25_258_m2d_lin", "p75_258_m2d_lin", "med258_mtot_lin",
            "med258_m2d_nl", "med258_mtot_nl",
        ])
        for row in hst20_rows:
            g = row["gamma_2d"]
            a258_ln = M258_lin[g]
            fac = mtot_fac[g]
            m258_nl_med = f"{np.median(M258_nl[g]):.5e}" if g in M258_nl else ""
            mt258_nl_med = f"{np.median(M258_nl[g]) * fac:.5e}" if g in M258_nl else ""
            w.writerow([
                g, row["gamma_3d"],
                f"{row['m2d_nl']['peak']:.5e}", f"{row['m2d_nl']['median']:.5e}",
                f"{row['m2d_nl']['p25']:.5e}", f"{row['m2d_nl']['p75']:.5e}",
                f"{row['m2d_nl']['min']:.5e}", f"{row['m2d_nl']['max']:.5e}",
                f"{row['mtot_nl']['peak']:.5e}", f"{row['mtot_nl']['median']:.5e}",
                f"{row['mtot_nl']['p25']:.5e}", f"{row['mtot_nl']['p75']:.5e}",
                f"{row['m2d_lin']['median']:.5e}",
                f"{np.median(a258_ln):.5e}", f"{np.percentile(a258_ln, 25):.5e}", f"{np.percentile(a258_ln, 75):.5e}",
                f"{np.median(a258_ln) * fac:.5e}",
                m258_nl_med, mt258_nl_med,
            ])

    # Build HST 258-site summary (linear 9-slope + nonlinear 4-slope)
    hst258_lin_rows = []
    for g in gammas9:
        fac = mtot_fac[g]
        hst258_lin_rows.append({
            "gamma_2d": g, "m2d_lin": _quantiles(M258_lin[g]), "mtot_lin": _quantiles(M258_lin[g] * fac),
        })
    hst258_nl_rows = []
    for g in gammas4:
        fac = mtot_fac[g]
        hst258_nl_rows.append({
            "gamma_2d": g, "m2d_nl": _quantiles(M258_nl[g]), "mtot_nl": _quantiles(M258_nl[g] * fac),
            "nl_over_lin_median": round(float(np.median(M258_nl[g] / M258_lin[g])), 3),
        })

    # Method A effective pivot radius R* minimizing std(log10 M_2D,low(<R))
    R_grid = np.geomspace(0.10, 5.0, 180)
    unit9 = np.array([profs9[g].m2d_unit(R_grid) for g in gammas9])
    unit4 = np.array([profs9[g].m2d_unit(R_grid) for g in gammas4])

    def _best_r(m_vec: np.ndarray, unit_mat: np.ndarray) -> dict:
        M_R = m_vec[:, None] * unit_mat
        stds = np.std(np.log10(M_R), axis=0)
        spreads = np.max(M_R, axis=0) / np.min(M_R, axis=0)
        ib = int(np.argmin(stds))
        return {
            "R_star_kpc": round(float(R_grid[ib]), 3),
            "R_star_arcsec": round(float(R_grid[ib] / lm.kpc_per_arcsec), 3),
            "std_dex_at_R_star": round(float(stds[ib]), 4),
            "max_over_min_at_R_star": round(float(spreads[ib]), 3),
            "std_dex_at_0p6kpc": round(float(np.std(np.log10(m_vec))), 4),
            "max_over_min_at_0p6kpc": round(float(np.max(m_vec) / np.min(m_vec)), 3),
        }

    def _std_curve(m_vec: np.ndarray, unit_mat: np.ndarray, R_pts: np.ndarray) -> list[float]:
        M_R = m_vec[:, None] * np.array([profs9[g].m2d_unit(R_pts) for g in (gammas9 if len(m_vec) == 9 else gammas4)])
        return [round(float(x), 4) for x in np.std(np.log10(M_R), axis=0)]

    M20_nl_mat = np.array([M20_nl[g] for g in gammas9])
    M258_lin_mat = np.array([M258_lin[g] for g in gammas9])
    M258_nl4_mat = np.array([M258_nl[g] for g in gammas4])

    rstar_20_nl_sites = np.array([_best_r(M20_nl_mat[:, j], unit9)["R_star_kpc"] for j in range(20)])
    rstar_258_lin_sites = np.array([_best_r(M258_lin_mat[:, j], unit9)["R_star_kpc"] for j in range(len(sites258))])
    rstar_258_nl4_sites = np.array([_best_r(M258_nl4_mat[:, j], unit4)["R_star_kpc"] for j in range(len(sites258))])

    # Brightness quartiles across all 258 sites
    n258 = len(sites258)
    q_slices = [("Q1_brightest", slice(0, n258 // 4)), ("Q2", slice(n258 // 4, n258 // 2)),
                ("Q3", slice(n258 // 2, 3 * n258 // 4)), ("Q4_faintest", slice(3 * n258 // 4, n258))]
    quartiles = []
    for qname, sl in q_slices:
        med_lin9 = np.median(M258_lin_mat[:, sl], axis=1)
        med_nl4 = np.median(M258_nl4_mat[:, sl], axis=1)
        quartiles.append({
            "quartile": qname,
            "I_over_peak_range": [round(float(I_258[sl].min() / lm.peak), 3), round(float(I_258[sl].max() / lm.peak), 3)],
            "m2d_0p6_lin_4": {str(g): float(med_lin9[gammas9.index(g)]) for g in gammas4},
            "m2d_0p6_nl_4": {str(g): float(med_nl4[i]) for i, g in enumerate(gammas4)},
            "R_star_lin9_kpc": _best_r(med_lin9, unit9)["R_star_kpc"],
            "R_star_nl4_kpc": _best_r(med_nl4, unit4)["R_star_kpc"],
        })

    # Aperture-radius scan of HST 20-site NL median and 258-site LIN median
    R_eval_list = [0.2, 0.4, 0.6, 0.8, 1.0, 1.1, 1.2, 1.5, 2.0]
    med20_nl_vec = np.median(M20_nl_mat, axis=1)
    med258_lin_vec = np.median(M258_lin_mat, axis=1)
    aperture_scan = []
    for Re in R_eval_list:
        u_re = np.array([float(profs9[g].m2d_unit(np.array([Re]))[0]) for g in gammas9])
        v_nl = med20_nl_vec * u_re
        v_ln = med258_lin_vec * u_re
        aperture_scan.append({
            "R_kpc": Re,
            "hst_20med_nl_4": {str(g): float(v_nl[gammas9.index(g)]) for g in gammas4},
            "hst_20med_nl_9": {str(g): float(v_nl[i]) for i, g in enumerate(gammas9)},
            "hst_20med_nl_max_over_min": round(float(v_nl.max() / v_nl.min()), 3),
            "hst_20med_nl_std_dex": round(float(np.std(np.log10(v_nl))), 4),
            "hst_258med_lin_4": {str(g): float(v_ln[gammas9.index(g)]) for g in gammas4},
            "hst_258med_lin_9": {str(g): float(v_ln[i]) for i, g in enumerate(gammas9)},
            "hst_258med_lin_max_over_min": round(float(v_ln.max() / v_ln.min()), 3),
            "hst_258med_lin_std_dex": round(float(np.std(np.log10(v_ln))), 4),
        })

    # 400-site sensitivity_maps_hst.npz summary
    npz_path = os.path.join(SCRIPT_DIR, "sensitivity_maps_hst.npz")
    npz_summary = {}
    if os.path.exists(npz_path):
        d_npz = np.load(npz_path)
        med400 = []
        for lbl, g in (("cored_-0.15", -0.15), ("nfw_-0.60", -0.60), ("coll_-1.45", -1.45), ("coll_-1.75", -1.75)):
            arr = d_npz[lbl]
            fac = mtot_fac[g]
            med400.append(float(np.median(arr)))
            npz_summary[lbl] = {
                "gamma_2d": g, "n_sites": int(len(arr)),
                "m2d_lin": _quantiles(arr), "mtot_lin": _quantiles(arr * fac),
            }
        npz_summary["R_star_400med_lin4"] = _best_r(np.array(med400), unit4)

    # Nuisance-mode R* summary (HST 20-site linear 9-slope)
    nuis_summary = {}
    for mname, md in rpiv_modes["nuisance_modes_lin"].items():
        pk_v = np.array(md["peak_lin_9"])
        m20_v = np.array(md["med20_lin_9"])
        nuis_summary[mname] = {
            "peak_m2d_4": {str(g): float(pk_v[gammas9.index(g)]) for g in gammas4},
            "med20_m2d_4": {str(g): float(m20_v[gammas9.index(g)]) for g in gammas4},
            "R_star_peak_lin9": _best_r(pk_v, unit9),
            "R_star_med20_lin9": _best_r(m20_v, unit9),
        }

    # JWST & Euclid 20-site summary + 9-slope and 4-slope R*
    tiers_out = {}
    for tname, td in tiers_raw.items():
        t_rows = []
        pk_nl9, med_nl9, pk_ln9, med_ln9 = [], [], [], []
        pk_nl4, med_nl4, pk_ln4, med_ln4 = [], [], [], []
        for g in gammas9:
            sd = td["slopes"][g]
            a_nl = np.array(sd["m_nl"])
            a_ln = np.array(sd["m_lin"])
            fac = mtot_fac[g]
            t_rows.append({
                "gamma_2d": g,
                "m2d_nl": _quantiles(a_nl),
                "m2d_lin": _quantiles(a_ln),
                "mtot_nl": _quantiles(a_nl * fac),
                "nl_over_lin_peak": round(float(a_nl[0] / a_ln[0]), 3),
                "nl_over_lin_med20": round(float(np.median(a_nl / a_ln)), 3),
            })
            pk_nl9.append(float(a_nl[0])); med_nl9.append(float(np.median(a_nl)))
            pk_ln9.append(float(a_ln[0])); med_ln9.append(float(np.median(a_ln)))
            if g in gammas4:
                pk_nl4.append(float(a_nl[0])); med_nl4.append(float(np.median(a_nl)))
                pk_ln4.append(float(a_ln[0])); med_ln4.append(float(np.median(a_ln)))
        tiers_out[tname] = {
            "n_sites_total": td["n_sites_total"],
            "arc_peak_site": td["arc_peak_site"],
            "rows": t_rows,
            "R_star_peak_nl9": _best_r(np.array(pk_nl9), unit9),
            "R_star_med20_nl9": _best_r(np.array(med_nl9), unit9),
            "R_star_med20_lin9": _best_r(np.array(med_ln9), unit9),
            "R_star_peak_nl4": _best_r(np.array(pk_nl4), unit4),
            "R_star_med20_nl4": _best_r(np.array(med_nl4), unit4),
            "R_star_med20_lin4": _best_r(np.array(med_ln4), unit4),
        }

    # Compact curves for plotting std(log10 M_2D,low(<R)) vs R (all 9 slopes apples-to-apples!)
    R_plot = np.geomspace(0.15, 3.0, 60)
    jw_pk9 = np.array([r["m2d_nl"]["peak"] for r in tiers_out["JWST"]["rows"]])
    jw_md9 = np.array([r["m2d_nl"]["median"] for r in tiers_out["JWST"]["rows"]])
    eu_pk9 = np.array([r["m2d_nl"]["peak"] for r in tiers_out["Euclid"]["rows"]])
    eu_md9 = np.array([r["m2d_nl"]["median"] for r in tiers_out["Euclid"]["rows"]])

    # Summary ratios at HST arc peak vs 20-site median vs 258-site median
    def _ratios_from_map(m2d_by_g: dict) -> dict:
        mt = {g: m2d_by_g[g] * mtot_fac[g] for g in gammas4}
        return {
            "m2d_steep_over_cored": round(m2d_by_g[-1.75] / m2d_by_g[-0.15], 3),
            "m2d_coll_over_cored": round(m2d_by_g[-1.45] / m2d_by_g[-0.15], 3),
            "mtot_nfw_over_coll": round(mt[-0.60] / mt[-1.45], 3),
            "mtot_cored_over_coll": round(mt[-0.15] / mt[-1.45], 3),
            "mtot_cored_over_steep": round(mt[-0.15] / mt[-1.75], 3),
            "mtot_nfw_over_steep": round(mt[-0.60] / mt[-1.75], 3),
        }

    corr_r_lin = float(np.corrcoef(np.log(rstar_258_lin_sites), np.log(I_258))[0, 1])
    corr_rat_lin = float(np.corrcoef(np.log(M258_lin[-1.75] / M258_lin[-0.15]), np.log(I_258))[0, 1])
    corr_r_nl = float(np.corrcoef(np.log(rstar_258_nl4_sites), np.log(I_258))[0, 1])
    corr_rat_nl = float(np.corrcoef(np.log(M258_nl[-1.75] / M258_nl[-0.15]), np.log(I_258))[0, 1])
    corr_steep_nl = float(np.corrcoef(np.log(M258_nl[-1.75]), np.log(I_258))[0, 1])
    corr_core_nl = float(np.corrcoef(np.log(M258_nl[-0.15]), np.log(I_258))[0, 1])

    return {
        "arc_peak_site_hst": [round(float(sites258[0, 0]), 3), round(float(sites258[0, 1]), 3)],
        "n_sites_hst": int(len(sites258)),
        "sub20_indices": sub20_idx.tolist(),
        "hst_20site_9slope": hst20_rows,
        "hst_258site_lin_9slope": hst258_lin_rows,
        "hst_258site_nl_4slope": hst258_nl_rows,
        "hst_400site_npz_summary": npz_summary,
        "hst_summary_ratios": {
            "arc_peak_nl": _ratios_from_map({g: float(M20_nl[g][0]) for g in gammas4}),
            "med20_nl": _ratios_from_map({g: float(np.median(M20_nl[g])) for g in gammas4}),
            "med258_nl": _ratios_from_map({g: float(np.median(M258_nl[g])) for g in gammas4}),
            "med258_lin": _ratios_from_map({g: float(np.median(M258_lin[g])) for g in gammas4}),
        },
        "hst_brightness_quartiles": quartiles,
        "hst_258site_correlations": {
            "r_logRstar_lin_vs_logI": round(corr_r_lin, 3),
            "r_logRatioSteepCore_lin_vs_logI": round(corr_rat_lin, 3),
            "r_logRstar_nl4_vs_logI": round(corr_r_nl, 3),
            "r_logRatioSteepCore_nl4_vs_logI": round(corr_rat_nl, 3),
            "r_logM2dSteep_nl_vs_logI": round(corr_steep_nl, 3),
            "r_logM2dCore_nl_vs_logI": round(corr_core_nl, 3),
        },
        "pivot_radius_analysis": {
            "hst_peak_nl9": _best_r(M20_nl_mat[:, 0], unit9),
            "hst_peak_lin9": _best_r(M258_lin_mat[:, 0], unit9),
            "hst_med20_nl9": _best_r(med20_nl_vec, unit9),
            "hst_med20_lin9": _best_r(np.median(M258_lin_mat[:, sub20_idx], axis=1), unit9),
            "hst_med258_lin9": _best_r(med258_lin_vec, unit9),
            "hst_med258_nl4": _best_r(np.median(M258_nl4_mat, axis=1), unit4),
            "site_by_site_R_star_20_nl9": _quantiles(rstar_20_nl_sites),
            "site_by_site_R_star_258_lin9": _quantiles(rstar_258_lin_sites),
            "site_by_site_R_star_258_nl4": _quantiles(rstar_258_nl4_sites),
            "aperture_scan_hst": aperture_scan,
            "nuisance_modes_lin": nuis_summary,
            "method_b_reindexed_rpiv": rpiv_modes["rpiv_method_b"],
            "std_dex_curves_for_plot": {
                "R_kpc": [round(float(x), 4) for x in R_plot],
                "hst_peak_nl9": _std_curve(M20_nl_mat[:, 0], unit9, R_plot),
                "hst_med20_nl9": _std_curve(med20_nl_vec, unit9, R_plot),
                "hst_med258_lin9": _std_curve(med258_lin_vec, unit9, R_plot),
                "jwst_peak_nl9": _std_curve(jw_pk9, unit9, R_plot),
                "jwst_med20_nl9": _std_curve(jw_md9, unit9, R_plot),
                "euclid_peak_nl9": _std_curve(eu_pk9, unit9, R_plot),
                "euclid_med20_nl9": _std_curve(eu_md9, unit9, R_plot),
            },
        },
        "jwst_euclid_20site": tiers_out,
        "site_arrays_hst258": {
            "I_over_peak": [round(float(x), 4) for x in (I_258 / lm.peak)],
            "m2d_nl_4": {str(g): [round(float(x / 1e8), 4) for x in M258_nl[g]] for g in gammas4},
            "m2d_lin_4": {str(g): [round(float(x / 1e8), 4) for x in M258_lin[g]] for g in gammas4},
            "r_star_lin9_kpc": [round(float(x), 3) for x in rstar_258_lin_sites],
            "r_star_nl4_kpc": [round(float(x), 3) for x in rstar_258_nl4_sites],
        },
        "runtime_s": round(time.time() - t0, 2),
    }


def _pos_robust_worker(task: tuple):
    """Parallel worker for smooth-source, 20-site tidal-truncation, and 5-site full-VP checks."""
    kind, payload = task
    cosmo = lp.FlatLambdaCDM()
    gammas4 = (-0.15, -0.60, -1.45, -1.75)

    if kind == "smooth_20":
        tier = lp.get_obs_tier("HST")
        grid = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=4)
        smooth_src = {"components": [lp.default_source_cfg()["components"][0]]}
        lm_sm = sf.LinearizedLensModel(
            grid, lp.default_macro_params(True), smooth_src, cosmo, 0.5, 1.5,
            snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult", multipole_prior_sigma=0.02,
        )
        sites_sm = _select_brightness_ordered_sites(lm_sm, stride_arcsec=0.09, mask_bright_frac=0.12)
        sub20_sm = sites_sm[np.linspace(0, len(sites_sm) - 1, 20, dtype=int)]
        out = {
            "n_sites_total": int(len(sites_sm)),
            "arc_peak_site": [round(float(sub20_sm[0, 0]), 3), round(float(sub20_sm[0, 1]), 3)],
            "lambda_s_opt": round(float(lm_sm.lambda_s), 4),
            "slopes": {},
        }
        for g in gammas4:
            pr = lp.build_profile_for_gamma(g, R_piv_kpc=0.6)
            a_nl = np.array([lm_sm.solve_m_low(pr, float(sx), float(sy), 25.0, linear=False) for sx, sy in sub20_sm], dtype=float)
            a_ln = np.array([lm_sm.solve_m_low(pr, float(sx), float(sy), 25.0, linear=True) for sx, sy in sub20_sm], dtype=float)
            out["slopes"][g] = {"m_nl": a_nl.tolist(), "m_lin": a_ln.tolist()}
        return kind, None, out

    if kind == "lambda_20_lin":
        lm0 = _build_hst_p02_model(cosmo)
        sites258 = _select_brightness_ordered_sites(lm0, stride_arcsec=0.09, mask_bright_frac=0.12)
        sub20_h = sites258[np.linspace(0, len(sites258) - 1, 20, dtype=int)]
        profs4 = {g: lp.build_profile_for_gamma(g, R_piv_kpc=0.6) for g in gammas4}
        R_g = np.geomspace(0.10, 5.0, 180)
        u4 = np.array([profs4[g].m2d_unit(R_g) for g in gammas4])
        def _r4(v):
            MR = v[:, None] * u4
            ib = int(np.argmin(np.std(np.log10(MR), axis=0)))
            return round(float(R_g[ib]), 3)
        rows = []
        for lbl, lam_v in (("0.1_lam_opt", 0.1 * lm0.lambda_s), ("1.0_lam_opt", lm0.lambda_s), ("10_lam_opt", 10.0 * lm0.lambda_s), ("fixed_src_inf", 1e15)):
            lm = sf.LinearizedLensModel(
                lm0.grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
                snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult", multipole_prior_sigma=0.02,
                lambda_s=lam_v, sigma_n_override=lm0.sigma_n,
            )
            pk_v, md_v = [], []
            for g in gammas4:
                pr = profs4[g]
                arr = np.array([lm.solve_m_low(pr, float(sx), float(sy), 25.0, linear=True) for sx, sy in sub20_h], dtype=float)
                pk_v.append(float(arr[0])); md_v.append(float(np.median(arr)))
            rows.append({
                "label": lbl,
                "n_eff_source": 0.0 if lam_v > 1e11 else round(float(lm.n_eff_source), 1),
                "peak_m2d_lin_4": {str(g): pk_v[i] for i, g in enumerate(gammas4)},
                "med20_m2d_lin_4": {str(g): md_v[i] for i, g in enumerate(gammas4)},
                "ratio_steep_over_cored_med20": round(md_v[3] / md_v[0], 3),
                "R_star_peak_lin4_kpc": _r4(np.array(pk_v)),
                "R_star_med20_lin4_kpc": _r4(np.array(md_v)),
            })
        return kind, None, {"rows": rows}

    if kind == "los_20":
        lm_h = _build_hst_p02_model(cosmo)
        sites258 = _select_brightness_ordered_sites(lm_h, stride_arcsec=0.09, mask_bright_frac=0.12)
        sub20_h = sites258[np.linspace(0, len(sites258) - 1, 20, dtype=int)]
        prof_nfw = lp.build_profile_for_gamma(-0.60, R_piv_kpc=0.6)
        macro_fn = lambda x, y: lp.macro_deflection(x, y, lm_h.macro_params)
        m_test = 2.0e8
        Ds = cosmo.angular_diameter_distance_kpc(1.5)
        Dls = cosmo.angular_diameter_distance_kpc(0.5, 1.5)
        rows = []
        for zp in (0.15, 0.30, 0.50, 0.80, 1.15):
            eff = cosmo.los_effective_mass_factor(zp, 0.5, 1.5)
            kpc_p = cosmo.arcsec_to_kpc(zp)
            sc_p = cosmo.sigma_crit_msun_kpc2(zp, 1.5)
            Dp = cosmo.angular_diameter_distance_kpc(zp)
            b12 = (cosmo.angular_diameter_distance_kpc(0.5, zp) * Ds) / (Dp * Dls) if zp > 0.5 else 0.0
            ratios = []
            for sx, sy in sub20_h:
                sx, sy = float(sx), float(sy)
                if zp > 0.5:
                    amx, amy = macro_fn(np.array([sx]), np.array([sy]))
                    xp_al, yp_al = sx - b12 * float(amx[0]), sy - b12 * float(amy[0])
                else:
                    xp_al, yp_al = sx, sy
                dd_eff = lm_h.perturb_image(prof_nfw, sx, sy, m_test, eff_factor=eff)
                lam_eff, _ = lm_h.project_dchi2(dd_eff)
                pert_al = lambda x, y, xa=xp_al, ya=yp_al: prof_nfw.deflection(x, y, xa, ya, m_test, kpc_p, sc_p, eff_factor=1.0)
                ax2, ay2 = lp.two_plane_deflection(lm_h.grid.xs, lm_h.grid.ys, macro_fn, pert_al, zp, 0.5, 1.5, cosmo)
                img2 = lm_h.grid.render_from_sub(lp.evaluate_structured_source(lm_h.grid.xs - ax2, lm_h.grid.ys - ay2, lm_h.source_cfg))
                lam_2p, _ = lm_h.project_dchi2(img2[lm_h.mask] - lm_h.d_true)
                ratios.append(lam_2p / max(lam_eff, 1e-12))
            ratios = np.array(ratios, dtype=float)
            rows.append({
                "z_p": zp,
                "eff_factor": round(float(eff), 4),
                "peak_ratio": round(float(ratios[0]), 4),
                "med20_ratio": round(float(np.median(ratios)), 4),
                "iqr20_ratio": [round(float(np.percentile(ratios, 25)), 4), round(float(np.percentile(ratios, 75)), 4)],
                "minmax20_ratio": [round(float(ratios.min()), 4), round(float(ratios.max()), 4)],
            })
        return kind, None, {"rows": rows}

    if kind == "c_scatter_20":
        lm_h = _build_hst_p02_model(cosmo)
        sites258 = _select_brightness_ordered_sites(lm_h, stride_arcsec=0.09, mask_bright_frac=0.12)
        sub20_h = sites258[np.linspace(0, len(sites258) - 1, 20, dtype=int)]
        c_med = lp.mass_concentration_duffy_or_diemer(1e9, 0.5)
        rows = []
        for sig_c in (-3, -2, -1, 0, 1, 2, 3):
            c_val = c_med * 10.0 ** (0.11 * sig_c)
            rho_s, r_s = lp.m200_to_nfw_params(1e9, c_val, 0.5, cosmo)
            pr = lp.UnifiedSIDMProfile(1.0, 1e-4, r_s, 5.0 * r_s, R_piv_kpc=0.6)
            m2d = float(lp.tnfw_m2d_kpc(np.array([0.6]), rho_s, r_s, 5.0)[0])
            lams, p25s = [], []
            for sx, sy in sub20_h:
                lam, vt = lm_h.perturb_dchi2(pr, float(sx), float(sy), m2d)
                lams.append(lam)
                p25s.append(lm_h.p_det_fixed_pos(lam, vt, 25.0))
            lams = np.array(lams, dtype=float)
            p25s = np.array(p25s, dtype=float)
            rows.append({
                "sigma_c": sig_c,
                "c200": round(float(c_val), 2),
                "gamma_2d": round(float(pr.gamma_2d_piv), 3),
                "m2d_piv": m2d,
                "peak_dchi2": round(float(lams[0]), 3),
                "med20_dchi2": round(float(np.median(lams)), 3),
                "iqr20_dchi2": [round(float(np.percentile(lams, 25)), 3), round(float(np.percentile(lams, 75)), 3)],
                "peak_pdet25": round(float(p25s[0]), 4),
                "mean20_pdet25": round(float(np.mean(p25s)), 4),
            })
        return kind, None, {
            "rows": rows,
            "dchi2_ratio_p3_over_m3_peak": round(rows[-1]["peak_dchi2"] / rows[0]["peak_dchi2"], 2),
            "dchi2_ratio_p3_over_m3_med20": round(rows[-1]["med20_dchi2"] / rows[0]["med20_dchi2"], 2),
        }

    if kind == "rt_20":
        lm_h = _build_hst_p02_model(cosmo)
        sites258 = _select_brightness_ordered_sites(lm_h, stride_arcsec=0.09, mask_bright_frac=0.12)
        sub20_h = sites258[np.linspace(0, len(sites258) - 1, 20, dtype=int)]
        c_med = lp.mass_concentration_duffy_or_diemer(1e9, 0.5)
        _, r_s_0 = lp.m200_to_nfw_params(1e9, c_med, 0.5, cosmo)
        rows = []
        for rt_fac in (1.0, 2.0, 5.0, 10.0):
            pr = lp.UnifiedSIDMProfile(1.0, 1e-4, r_s_0, rt_fac * r_s_0, R_piv_kpc=0.6)
            a_nl = np.array([lm_h.solve_m_low(pr, float(sx), float(sy), 25.0, linear=False) for sx, sy in sub20_h], dtype=float)
            a_ln = np.array([lm_h.solve_m_low(pr, float(sx), float(sy), 25.0, linear=True) for sx, sy in sub20_h], dtype=float)
            fac = float(pr.virial_mass_from_m2d(1.0))
            rows.append({
                "rt_over_rs": rt_fac,
                "r_t_kpc": round(float(rt_fac * r_s_0), 3),
                "gamma_2d": round(float(pr.gamma_2d_piv), 3),
                "peak_m2d_nl": float(a_nl[0]),
                "med20_m2d_nl": float(np.median(a_nl)),
                "iqr20_m2d_nl": [float(np.percentile(a_nl, 25)), float(np.percentile(a_nl, 75))],
                "med20_m2d_lin": float(np.median(a_ln)),
                "peak_mtot_nl": float(a_nl[0] * fac),
                "med20_mtot_nl": float(np.median(a_nl) * fac),
            })
        return kind, None, {"r_s_kpc": round(float(r_s_0), 3), "rows": rows}

    if kind == "vp_site":
        pidx = int(payload)
        lm = _build_hst_p02_model(cosmo)
        sites258 = _select_brightness_ordered_sites(lm, stride_arcsec=0.09, mask_bright_frac=0.12)
        sub20 = sites258[np.linspace(0, len(sites258) - 1, 20, dtype=int)]
        sx, sy = float(sub20[pidx, 0]), float(sub20[pidx, 1])
        keys = lm.macro_keys
        m0 = dict(lm.macro_params)
        sqrt_lam_LT = np.sqrt(lm.lambda_s) * lm._chol_R().T
        mult_prior_idx = [j for j, k in enumerate(keys) if k in ("a3", "b3", "a4", "b4")]
        lb, ub = [], []
        for k in keys:
            v = m0[k]
            if k == "theta_E": lb.append(v - 0.15); ub.append(v + 0.15)
            elif k == "q": lb.append(max(0.35, v - 0.25)); ub.append(min(0.99, v + 0.25))
            elif k == "phi": lb.append(v - 0.5); ub.append(v + 0.5)
            elif k in ("xc", "yc"): lb.append(v - 0.15); ub.append(v + 0.15)
            elif k in ("g1", "g2"): lb.append(v - 0.12); ub.append(v + 0.12)
            else: lb.append(v - 0.06); ub.append(v + 0.06)
        lb, ub = np.array(lb, dtype=float), np.array(ub, dtype=float)
        x0_null = np.array([m0[k] for k in keys], dtype=float)

        def eval_dQ(pr, M):
            d_obs = lm.d_true + lm.perturb_image(pr, sx, sy, M)
            Q_true, _, _ = lm.eval_source_penalty_objective(d_obs, m0, profile=pr, pert_tuple=(sx, sy, M))
            def res_null(vec):
                p = dict(m0)
                for k, val in zip(keys, vec):
                    p[k] = float(val)
                _, r_d, s_h = lm.eval_source_penalty_objective(d_obs, p)
                pr_res = np.array([(vec[j] - m0[keys[j]]) / lm.multipole_prior_sigma for j in mult_prior_idx])
                return np.concatenate([r_d, sqrt_lam_LT @ s_h, pr_res])
            sol = optimize.least_squares(res_null, x0_null, bounds=(lb, ub), method="trf", ftol=1e-4, xtol=1e-4, gtol=1e-4, max_nfev=25)
            return float(sol.fun @ sol.fun) - Q_true

        def solve_vp(pr, M_init):
            M = float(M_init)
            hist = []
            lo_m, hi_m = None, None
            dq = 0.0
            for it in range(10):
                dq = eval_dQ(pr, M)
                hist.append((M, dq))
                if dq < 25.0:
                    lo_m = M if lo_m is None else max(lo_m, M)
                else:
                    hi_m = M if hi_m is None else min(hi_m, M)
                if abs(dq - 25.0) < 0.25:
                    return M, dq, it + 1
                if lo_m is not None and hi_m is not None and hi_m > lo_m * 1.001:
                    # Safeguarded log-secant inside strict bracket
                    m_prop = None
                    if len(hist) >= 2:
                        (m1, q1), (m2, q2) = hist[-2], hist[-1]
                        if q1 > 0.1 and q2 > 0.1 and abs(np.log(q2 / q1)) > 1e-3 and abs(np.log(m2 / m1)) > 1e-4:
                            slope = float(np.clip(np.log(q2 / q1) / np.log(m2 / m1), 0.5, 4.0))
                            cand = m2 * (25.0 / q2) ** (1.0 / slope)
                            if lo_m * 1.01 < cand < hi_m / 1.01:
                                m_prop = cand
                    M = float(m_prop if m_prop is not None else np.sqrt(lo_m * hi_m))
                elif len(hist) == 1 or dq <= 0.1:
                    M = M * float(np.clip(np.sqrt(25.0 / max(dq, 1.0)), 0.4, 2.5))
                else:
                    (m1, q1), (m2, q2) = hist[-2], hist[-1]
                    if q1 > 0.1 and q2 > 0.1 and abs(np.log(q2 / q1)) > 1e-3 and abs(np.log(m2 / m1)) > 1e-4:
                        slope = float(np.clip(np.log(q2 / q1) / np.log(m2 / m1), 0.6, 3.5))
                        M = m2 * (25.0 / q2) ** (1.0 / slope)
                    else:
                        M = m2 * np.sqrt(25.0 / max(q2, 1.0))
                M = float(np.clip(M, 1e6, 5e9))
            return M, dq, 10

        by_g = {}
        for g in gammas4:
            pr = lp.build_profile_for_gamma(g, R_piv_kpc=0.6)
            m_sch = lm.solve_m_low(pr, sx, sy, 25.0, linear=False)
            m_lin = lm.solve_m_low(pr, sx, sy, 25.0, linear=True)
            m_vp, dq_f, nit = solve_vp(pr, max(m_sch, m_lin))
            fac = float(pr.virial_mass_from_m2d(1.0))
            by_g[str(g)] = {
                "m2d_vp": float(m_vp),
                "mtot_vp": float(m_vp * fac),
                "m2d_schur_nl": float(m_sch),
                "m2d_schur_lin": float(m_lin),
                "vp_over_schur_nl": round(float(m_vp / m_sch), 3),
                "dq_final": round(float(dq_f), 2),
                "n_iter": int(nit),
            }
        return kind, pidx, {"sub20_index": pidx, "site_arcsec": [round(sx, 3), round(sy, 3)], "by_gamma": by_g}

    raise ValueError(f"Unknown robustness task: {kind}")


def run_position_robustness_checks() -> dict:
    """Robustness checks for position-dependent sensitivity and pivot-radius shift:
      1. Smooth single-component Sersic source control (20 HST sites, 4 slopes).
      2. Multi-site tidal-truncation sweep r_t/r_s in {1, 2, 5, 10} (20 HST sites).
      3. Exact noiseless variable-projection Q_null - Q_true == 25 across 5
         brightness-ordered HST arc sites (sub20 indices 0, 5, 10, 15, 19).
    """
    from concurrent.futures import ProcessPoolExecutor

    t0 = time.time()
    gammas4 = [-0.15, -0.60, -1.45, -1.75]
    profs4 = {g: lp.build_profile_for_gamma(g, R_piv_kpc=0.6) for g in gammas4}
    R_grid = np.geomspace(0.10, 5.0, 180)
    unit4 = np.array([profs4[g].m2d_unit(R_grid) for g in gammas4])

    def _best_r4(m_vec: np.ndarray) -> dict:
        M_R = m_vec[:, None] * unit4
        stds = np.std(np.log10(M_R), axis=0)
        spreads = np.max(M_R, axis=0) / np.min(M_R, axis=0)
        ib = int(np.argmin(stds))
        return {
            "R_star_kpc": round(float(R_grid[ib]), 3),
            "std_dex_at_R_star": round(float(stds[ib]), 4),
            "max_over_min_at_R_star": round(float(spreads[ib]), 3),
            "max_over_min_at_0p6kpc": round(float(np.max(m_vec) / np.min(m_vec)), 3),
        }

    tasks = [
        ("smooth_20", None),
        ("rt_20", None),
        ("c_scatter_20", None),
        ("los_20", None),
        ("lambda_20_lin", None),
        ("vp_site", 0),
        ("vp_site", 5),
        ("vp_site", 10),
        ("vp_site", 15),
        ("vp_site", 19),
    ]
    smooth_raw = None
    rt_out = None
    c_scat_out = None
    los20_out = None
    lam20_out = None
    vp_by_idx = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        for kind, key, val in ex.map(_pos_robust_worker, tasks):
            if kind == "smooth_20":
                smooth_raw = val
            elif kind == "rt_20":
                rt_out = val
            elif kind == "c_scatter_20":
                c_scat_out = val
            elif kind == "los_20":
                los20_out = val
            elif kind == "lambda_20_lin":
                lam20_out = val
            elif kind == "vp_site":
                vp_by_idx[key] = val

    # Summarize smooth single-Sersic source control
    sm_rows = []
    pk_nl, md_nl, pk_ln, md_ln = [], [], [], []
    for g in gammas4:
        a_nl = np.array(smooth_raw["slopes"][g]["m_nl"], dtype=float)
        a_ln = np.array(smooth_raw["slopes"][g]["m_lin"], dtype=float)
        fac = float(profs4[g].virial_mass_from_m2d(1.0))
        pk_nl.append(float(a_nl[0])); md_nl.append(float(np.median(a_nl)))
        pk_ln.append(float(a_ln[0])); md_ln.append(float(np.median(a_ln)))
        sm_rows.append({
            "gamma_2d": g,
            "peak_m2d_nl": float(a_nl[0]),
            "med20_m2d_nl": float(np.median(a_nl)),
            "iqr20_m2d_nl": [float(np.percentile(a_nl, 25)), float(np.percentile(a_nl, 75))],
            "min20_m2d_nl": float(np.min(a_nl)),
            "max20_m2d_nl": float(np.max(a_nl)),
            "peak_m2d_lin": float(a_ln[0]),
            "med20_m2d_lin": float(np.median(a_ln)),
            "med20_mtot_nl": float(np.median(a_nl) * fac),
        })
    smooth_out = {
        "n_sites_total": smooth_raw["n_sites_total"],
        "arc_peak_site": smooth_raw["arc_peak_site"],
        "lambda_s_opt": smooth_raw["lambda_s_opt"],
        "rows": sm_rows,
        "ratio_steep_over_cored_med20_nl": round(md_nl[3] / md_nl[0], 3),
        "ratio_steep_over_cored_med20_lin": round(md_ln[3] / md_ln[0], 3),
        "R_star_peak_nl4": _best_r4(np.array(pk_nl)),
        "R_star_med20_nl4": _best_r4(np.array(md_nl)),
        "R_star_peak_lin4": _best_r4(np.array(pk_ln)),
        "R_star_med20_lin4": _best_r4(np.array(md_ln)),
    }

    # Summarize 5-site full nonlinear variable-projection check
    vp_sites = []
    vp_mat = []
    sch_mat = []
    for pidx in (0, 5, 10, 15, 19):
        row = vp_by_idx[pidx]
        v_vp = np.array([row["by_gamma"][str(g)]["m2d_vp"] for g in gammas4], dtype=float)
        v_sc = np.array([row["by_gamma"][str(g)]["m2d_schur_nl"] for g in gammas4], dtype=float)
        vp_mat.append(v_vp); sch_mat.append(v_sc)
        row["ratio_steep_over_cored_vp"] = round(float(v_vp[3] / v_vp[0]), 3)
        row["ratio_steep_over_nfw_vp"] = round(float(v_vp[3] / v_vp[1]), 3)
        row["R_star_vp4"] = _best_r4(v_vp)
        row["R_star_schur_nl4"] = _best_r4(v_sc)
        vp_sites.append(row)
    vp_mat = np.array(vp_mat)
    vp_med = np.median(vp_mat, axis=0)
    vp_out = {
        "sites": vp_sites,
        "median_5site_m2d_vp": {str(g): float(vp_med[i]) for i, g in enumerate(gammas4)},
        "median_5site_R_star_vp4": _best_r4(vp_med),
        "ratio_steep_over_cored_5site_med_vp": round(float(vp_med[3] / vp_med[0]), 3),
    }

    return {
        "smooth_single_sersic_20site": smooth_out,
        "tidal_truncation_20site": rt_out,
        "c_scatter_20site": c_scat_out,
        "los_two_plane_20site": los20_out,
        "lambda_s_expressivity_20site_lin": lam20_out,
        "full_vp_noiseless_5site": vp_out,
        "runtime_s": round(time.time() - t0, 2),
    }


def _run_deep_task(which: str):
    if which == "nl_mult":
        return "kollmann_nonlinear_multipole_refits", run_kollmann_nonlinear_multipole_refits()
    if which == "fix_epl":
        return "kollmann_fixed_src_epl_nonlinear", run_kollmann_fixed_src_epl_nonlinear()
    if which == "sidm_sup":
        return "superposition_sidm_cored", run_sidm_cored_superposition_check()
    return "girsanov_small_pk_verification", run_girsanov_small_pk_verification()


def main():
    t0 = time.time()
    out_path = os.path.join(SCRIPT_DIR, "extra_diagnostics.json")
    existing = {}
    if os.path.exists(out_path):
        with open(out_path) as f:
            existing = json.load(f)

    if "--fixed-src-epl" in sys.argv:
        res = run_kollmann_fixed_src_epl_nonlinear()
        existing["kollmann_fixed_src_epl_nonlinear"] = res
        with open(out_path, "w") as f:
            json.dump(existing, f, indent=2)
        print(f"Fixed-src EPL nonlinear done in {time.time()-t0:.1f}s")
        return

    if "--deep-checks" in sys.argv:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=2) as ex:
            results = list(ex.map(_run_deep_task, ["nl_mult", "fix_epl", "sidm_sup", "girsanov"]))
        for k, v in results:
            existing[k] = v
        with open(out_path, "w") as f:
            json.dump(existing, f, indent=2)
        print(f"Deep checks done in {time.time()-t0:.1f}s")
        for k, v in results:
            print(f"  saved {k}")
        return

    if "--lambda-20" in sys.argv:
        _, _, lam20 = _pos_robust_worker(("lambda_20_lin", None))
        existing.setdefault("position_robustness_checks", {})["lambda_s_expressivity_20site_lin"] = lam20
        with open(out_path, "w") as f:
            json.dump(existing, f, indent=2)
        print(f"20-site lambda_s expressivity check done in {time.time()-t0:.1f}s")
        for r in lam20["rows"]:
            print(f"  {r['label']:14s} (n_eff={r['n_eff_source']:5.1f}): ratio={r['ratio_steep_over_cored_med20']:.2f}x, R*={r['R_star_peak_lin4_kpc']}->{r['R_star_med20_lin4_kpc']} kpc")
        return

    if "--los-20" in sys.argv:
        _, _, los20 = _pos_robust_worker(("los_20", None))
        existing.setdefault("position_robustness_checks", {})["los_two_plane_20site"] = los20
        with open(out_path, "w") as f:
            json.dump(existing, f, indent=2)
        print(f"20-site LOS two-plane check done in {time.time()-t0:.1f}s")
        for r in los20["rows"]:
            print(f"  z_p={r['z_p']:.2f}: peak={r['peak_ratio']:.3f}, med20={r['med20_ratio']:.3f}, iqr={r['iqr20_ratio']}")
        return

    if "--c-scatter-20" in sys.argv:
        _, _, c_scat = _pos_robust_worker(("c_scatter_20", None))
        existing.setdefault("position_robustness_checks", {})["c_scatter_20site"] = c_scat
        with open(out_path, "w") as f:
            json.dump(existing, f, indent=2)
        print(f"20-site c-M scatter done in {time.time()-t0:.1f}s | peak ratio={c_scat['dchi2_ratio_p3_over_m3_peak']}x, med20 ratio={c_scat['dchi2_ratio_p3_over_m3_med20']}x")
        return

    if "--position-robustness" in sys.argv:
        rob = run_position_robustness_checks()
        existing["position_robustness_checks"] = rob
        with open(out_path, "w") as f:
            json.dump(existing, f, indent=2)
        print(f"Position robustness checks done in {time.time()-t0:.1f}s")
        sm = rob["smooth_single_sersic_20site"]
        print("Smooth 20-site NL medians:", {r["gamma_2d"]: f"{r['med20_m2d_nl']:.3e}" for r in sm["rows"]},
              f"| R* pk={sm['R_star_peak_nl4']['R_star_kpc']} -> med20={sm['R_star_med20_nl4']['R_star_kpc']} kpc")
        rt = rob["tidal_truncation_20site"]
        print("Tidal truncation 20-site NL medians:", {r["rt_over_rs"]: f"{r['med20_m2d_nl']:.3e}" for r in rt["rows"]})
        vp = rob["full_vp_noiseless_5site"]
        print("Full-VP 5-site medians:", {k: f"{v:.3e}" for k, v in vp["median_5site_m2d_vp"].items()},
              f"| R*={vp['median_5site_R_star_vp4']['R_star_kpc']} kpc")
        return

    if "--position-pivot" in sys.argv:
        pos = run_position_pivot_diagnostics()
        existing["position_pivot_diagnostics"] = pos
        with open(out_path, "w") as f:
            json.dump(existing, f, indent=2)
        print(f"Position & pivot-radius diagnostics done in {time.time()-t0:.1f}s")
        print("HST 20-site NL medians (0.6 kpc):",
              {r["gamma_2d"]: f"{r['m2d_nl']['median']:.3e}" for r in pos["hst_20site_9slope"] if r["gamma_2d"] in (-0.15, -0.60, -1.45, -1.75)})
        print("HST 258-site NL medians (0.6 kpc):",
              {r["gamma_2d"]: f"{r['m2d_nl']['median']:.3e}" for r in pos["hst_258site_nl_4slope"]})
        print("HST 258-site LIN medians (0.6 kpc):",
              {r["gamma_2d"]: f"{r['m2d_lin']['median']:.3e}" for r in pos["hst_258site_lin_9slope"] if r["gamma_2d"] in (-0.15, -0.60, -1.45, -1.75)})
        print("Pivot R* summary:", {
            k: pos["pivot_radius_analysis"][k]
            for k in ("hst_peak_nl9", "hst_med20_nl9", "hst_med258_lin9", "hst_med258_nl4")
        })
        return

    if "--kollmann-only" in sys.argv:
        koll = run_kollmann_multipole_comparison()
        existing.pop("marked_poisson_cdm_vs_sidm_f020_100lenses", None)
        existing["kollmann_multipole_comparison"] = koll
        with open(out_path, "w") as f:
            json.dump(existing, f, indent=2)
        print(json.dumps(koll, indent=2))
        print(f"Kollmann multipole comparison done in {time.time()-t0:.1f}s")
        return

    cosmo = lp.FlatLambdaCDM()
    tier = lp.get_obs_tier("HST")
    grid = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=4)
    lm = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, 0.5, 1.5,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult", multipole_prior_sigma=0.02,
    )
    prof_nfw = lp.build_profile_for_gamma(-0.60, R_piv_kpc=0.6)
    iy, ix = np.where(lm.mask)
    best = int(np.argmax(lm.d_true))
    xp0, yp0 = float(grid.x[iy[best], ix[best]]), float(grid.y[iy[best], ix[best]])

    # 1. Ray-aligned two-plane LOS lensing (z_l=0.5, z_s=1.5, M_2D=2e8 M_sun)
    macro_fn = lambda x, y: lp.macro_deflection(x, y, lm.macro_params)
    m_test = 2.0e8
    los_aligned = []
    for zp in [0.15, 0.30, 0.50, 0.80, 1.15]:
        eff = cosmo.los_effective_mass_factor(zp, 0.5, 1.5)
        kpc_p = cosmo.arcsec_to_kpc(zp)
        sc_p = cosmo.sigma_crit_msun_kpc2(zp, 1.5)
        Ds = cosmo.angular_diameter_distance_kpc(1.5)
        Dp = cosmo.angular_diameter_distance_kpc(zp)
        Dls = cosmo.angular_diameter_distance_kpc(0.5, 1.5)
        if zp > 0.5:
            Dlp = cosmo.angular_diameter_distance_kpc(0.5, zp)
            b12 = (Dlp * Ds) / (Dp * Dls)
            amx, amy = macro_fn(np.array([xp0]), np.array([yp0]))
            xp_al, yp_al = xp0 - b12 * float(amx[0]), yp0 - b12 * float(amy[0])
        else:
            xp_al, yp_al = xp0, yp0
        dd_eff = lm.perturb_image(prof_nfw, xp0, yp0, m_test, eff_factor=eff)
        lam_eff, _ = lm.project_dchi2(dd_eff)
        pert_al = lambda x, y: prof_nfw.deflection(x, y, xp_al, yp_al, m_test, kpc_p, sc_p, eff_factor=1.0)
        ax2, ay2 = lp.two_plane_deflection(grid.xs, grid.ys, macro_fn, pert_al, zp, 0.5, 1.5, cosmo)
        img2 = grid.render_from_sub(lp.evaluate_structured_source(grid.xs - ax2, grid.ys - ay2, lm.source_cfg))
        lam_2p_al, _ = lm.project_dchi2(img2[lm.mask] - lm.d_true)
        los_aligned.append({
            "z_p": zp, "eff_factor": round(eff, 4),
            "xp_aligned": round(xp_al, 3), "yp_aligned": round(yp_al, 3),
            "dchi2_single_plane_eff": round(lam_eff, 3),
            "dchi2_two_plane_aligned": round(lam_2p_al, 3),
            "ratio_aligned_over_eff": round(lam_2p_al / max(lam_eff, 1e-12), 4),
        })

    # 2. Multi-halo superposition check WITH macro refit (theta_E, q, xc, yc, g1, g2)
    # Build same filter bank (~100 arc sites)
    order = np.argsort(-lm.img_base[iy, ix])
    chosen = []
    for idx in order:
        cx, cy = float(grid.x[iy[idx], ix[idx]]), float(grid.y[iy[idx], ix[idx]])
        if all((cx - ox) ** 2 + (cy - oy) ** 2 >= (0.11 * 0.92) ** 2 for ox, oy in chosen):
            chosen.append((cx, cy))
    sites = np.array(chosen, dtype=float)
    D_u = np.column_stack([lm.perturb_image_linear_tangent(prof_nfw, float(s[0]), float(s[1]), 1e8) for s in sites])
    SD = lm.S_eff @ D_u
    ve = (lm.sigma_n ** 2) * np.sum(SD ** 2, axis=0)
    F = (SD / np.sqrt(np.maximum(ve, 1e-30))[None, :]).T

    rng = np.random.default_rng(12345)
    r_in, r_out = 0.55, 1.55
    area = np.pi * (r_out ** 2 - r_in ** 2) * (lm.kpc_per_arcsec ** 2)
    sup_rows = []
    for k in range(10):
        ms = pm.sample_mass_function_powerlaw_wdm(rng, area, 0.008 * 4.0, -1.94, 1e6, 1e10, 1e8, None)
        rr = np.sqrt(r_in ** 2 + rng.random(ms.size) * (r_out ** 2 - r_in ** 2))
        ph = rng.uniform(0.0, 2.0 * np.pi, size=ms.size)
        hx, hy = rr * np.cos(ph), rr * np.sin(ph)
        m2d = pm.m_bound_to_m2d_piv_cdm(ms, 0.5, cosmo, 0.6, 5.0)
        d2 = np.min((hx[:, None] - sites[None, :, 0]) ** 2 + (hy[:, None] - sites[None, :, 1]) ** 2, axis=1)
        keep = d2 < 0.30 ** 2
        ax_t = np.zeros_like(grid.xs)
        ay_t = np.zeros_like(grid.ys)
        dd_sum = np.zeros(lm.n_d)
        for j in np.nonzero(keep)[0]:
            axj, ayj = prof_nfw.deflection(grid.xs, grid.ys, float(hx[j]), float(hy[j]), float(m2d[j]), lm.kpc_per_arcsec, lm.sigma_crit_kpc2)
            ax_t += axj; ay_t += ayj
            srcj = lp.evaluate_structured_source(lm.bx_sub - axj, lm.by_sub - ayj, lm.source_cfg)
            dd_sum += grid.render_from_sub(srcj)[lm.mask] - lm.d_true
        dd_nl = grid.render_from_sub(lp.evaluate_structured_source(lm.bx_sub - ax_t, lm.by_sub - ay_t, lm.source_cfg))[lm.mask] - lm.d_true

        # Refit macro (theta_E, q, xc, yc, g1, g2) holding true source fixed (isolates collective deflection sheet!)
        mp0 = lm.macro_params
        def res_macro(p):
            axm, aym = lp.sie_deflection(grid.xs, grid.ys, p[0], p[1], mp0["phi"], p[2], p[3])
            sgx, sgy = lp.shear_deflection(grid.xs, grid.ys, p[4], p[5], p[2], p[3])
            mx, my = lp.multipole_deflection(grid.xs, grid.ys, p[0], mp0["a3"], mp0["b3"], mp0["a4"], mp0["b4"], p[2], p[3])
            im = grid.render_from_sub(lp.evaluate_structured_source(grid.xs - (axm + sgx + mx), grid.ys - (aym + sgy + my), lm.source_cfg))
            return (lm.d_true + dd_nl - im[lm.mask]) / lm.sigma_n
        sol = optimize.least_squares(res_macro, [1.0, 0.8, 0.0, 0.0, 0.04, -0.03], ftol=1e-4, xtol=1e-4, max_nfev=25)
        r_post = sol.fun * lm.sigma_n
        t_nl_raw = float(np.max((F @ dd_nl) ** 2))
        t_nl_post = float(np.max((F @ r_post) ** 2))
        t_lin = float(np.max((F @ dd_sum) ** 2))
        l2_raw = float(np.linalg.norm(dd_sum - dd_nl) / max(np.linalg.norm(dd_nl), 1e-12))
        sup_rows.append({
            "draw": k, "n_halos": int(keep.sum()), "m_max": float(np.max(m2d[keep])),
            "theta_E_shift": round(float(sol.x[0] - 1.0), 5),
            "T_nl_raw": round(t_nl_raw, 3), "T_nl_post_macro": round(t_nl_post, 3),
            "T_lin": round(t_lin, 3), "l2_rel_diff": round(l2_raw, 4),
            "rel_err_post": round((t_lin - t_nl_post) / max(t_nl_post, 1e-6), 3),
        })

    # 3. Per-profile nonlinear vs Schur breakdown from nonlinear_validation.csv
    rows = list(csv.DictReader(open(os.path.join(SCRIPT_DIR, "nonlinear_validation.csv"))))
    fx = [r for r in rows if int(r["idx"]) % 40 < 30]
    per_prof = {}
    for prof in ("cored", "nfw", "collapsed"):
        sub = [r for r in fx if r["profile"] == prof]
        xs = np.array([float(r["dchi2_schur"]) for r in sub])
        xsc = np.array([float(r["dchi2_schur_plus_cross"]) for r in sub])
        yn = np.array([float(r["dchi2_nl"]) for r in sub])
        p_s = np.array([float(r["p_det_pred_25"]) for r in sub])
        p_sc = np.array([float(r["p_det_pred_25_cross"]) for r in sub])
        det = np.array([float(r["detected_25"]) for r in sub])
        sl_s, ic_s = np.polyfit(xs, yn, 1)
        sl_sc, ic_sc = np.polyfit(xsc, yn, 1)
        m80 = xs < 80.0
        sl80, ic80 = np.polyfit(xsc[m80], yn[m80], 1)
        per_prof[prof] = {
            "n": len(sub),
            "slope_vs_schur": round(float(sl_s), 3), "intercept_vs_schur": round(float(ic_s), 2),
            "r_vs_schur": round(float(np.corrcoef(xs, yn)[0, 1]), 3),
            "slope_vs_schur_cross": round(float(sl_sc), 3), "intercept_vs_schur_cross": round(float(ic_sc), 2),
            "r_vs_schur_cross": round(float(np.corrcoef(xsc, yn)[0, 1]), 3),
            "n_lt80": int(np.sum(m80)),
            "slope_lt80_schur_cross": round(float(sl80), 3), "intercept_lt80_schur_cross": round(float(ic80), 2),
            "brier_schur_25": round(float(np.mean((p_s - det) ** 2)), 3),
            "brier_schur_cross_25": round(float(np.mean((p_sc - det) ** 2)), 3),
        }

    koll = run_kollmann_multipole_comparison()
    pos_piv = run_position_pivot_diagnostics()
    pos_rob = run_position_robustness_checks()
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=2) as ex:
        deep_res = dict(ex.map(_run_deep_task, ["nl_mult", "fix_epl", "sidm_sup", "girsanov"]))
    out = dict(existing)
    out.pop("marked_poisson_cdm_vs_sidm_f020_100lenses", None)
    out.update({
        "los_two_plane_ray_aligned": los_aligned,
        "superposition_macro_refit": sup_rows,
        "superposition_summary": {
            "median_T_nl_raw": round(float(np.median([r["T_nl_raw"] for r in sup_rows])), 3),
            "median_T_nl_post_macro": round(float(np.median([r["T_nl_post_macro"] for r in sup_rows])), 3),
            "median_T_lin": round(float(np.median([r["T_lin"] for r in sup_rows])), 3),
            "median_theta_E_shift": round(float(np.median([r["theta_E_shift"] for r in sup_rows])), 5),
            "median_rel_err_post": round(float(np.median([r["rel_err_post"] for r in sup_rows])), 3),
        },
        "exp3_per_profile": per_prof,
        "kollmann_multipole_comparison": koll,
        "position_pivot_diagnostics": pos_piv,
        "position_robustness_checks": pos_rob,
        **deep_res,
        "runtime_s": round(time.time() - t0, 2),
    })
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()

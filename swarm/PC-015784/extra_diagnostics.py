"""Targeted follow-up diagnostics for PC-015784:
1. Ray-aligned exact two-plane LOS lensing vs single-plane effective mass scaling.
2. Multi-halo linear-superposition check AFTER macro theta_E/shear/centroid refit
   (isolating genuine nonlinear perturbations from the collective mean deflection sheet).
3. Per-profile nonlinear vs Schur-complement regression breakdown + Brier scores.
4. Multipole-suppression comparison against Kollmann et al. (arXiv:2510.17956):
   m=3,4 vs m=1,3,4 vs m=1,3,4+eta across pixelized and fixed/parametric sources,
   at both the arc peak and across 20 representative arc sites.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 extra_diagnostics.py
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 extra_diagnostics.py --kollmann-only
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 extra_diagnostics.py --deep-checks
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
        **deep_res,
        "runtime_s": round(time.time() - t0, 2),
    })
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()

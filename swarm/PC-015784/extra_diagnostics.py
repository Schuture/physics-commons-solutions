"""Targeted follow-up diagnostics for PC-015784:
1. Ray-aligned exact two-plane LOS lensing vs single-plane effective mass scaling.
2. Multi-halo linear-superposition check AFTER macro theta_E/shear/centroid refit
   (isolating genuine nonlinear perturbations from the collective mean deflection sheet).
3. Per-profile nonlinear vs Schur-complement regression breakdown + Brier scores.
4. Extra NFW-vs-collapsed marked-Poisson diagnostic for discriminating SIDM vs CDM.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-015784/extra_diagnostics.py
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


def main():
    t0 = time.time()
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

    # 4. Also check 1D analytic marked-Poisson separation (CDM vs SIDM_f020) when count alone nearly cancels!
    # At f_sub=0.008, CDM has mu=0.3845 (all NFW-like slopes), SIDM_f020 has mu=0.2978 (with ~0.18-0.25 from collapsed steep slopes!)
    # If detections have slope classification accuracy p_id=0.85, compute expected Delta ln L in 100 HST lenses:
    p_id = 0.85
    # Using Exp 4 values: SIDM_f020 has ~20% of halos collapsed with boost vs cored => ~80% of detectable halos are collapsed!
    # (Check exact fractions: mu_f005 - mu_cored = 0.0258 for 5% => 0.516 per unit f_cc => 0.20*0.516 = 0.103? Wait: exact (mu_020 - 0.8*mu_cor) = 0.2978 - 0.0678 = 0.230 -> ~77%!)
    mu_cdm_tot = 0.3845
    mu_f20_tot = 0.2978
    mu_f20_col_est = 0.2978 - 0.80 * 0.1373  # 0.1880 collapsed, 0.1098 cored (exact linear mix!)
    mu_f20_cor_est = 0.80 * 0.1373
    N_l = 100.0
    # True=SIDM_f020, classes=[steep(collapsed), non-steep(NFW/cored)], p_id=0.85
    k_steep = N_l * (p_id * mu_f20_col_est + (1.0 - p_id) * mu_f20_cor_est)
    k_shal = N_l * ((1.0 - p_id) * mu_f20_col_est + p_id * mu_f20_cor_est)
    # Predicted under CDM (all non-steep):
    m_cdm_steep = N_l * (1.0 - p_id) * mu_cdm_tot
    m_cdm_shal = N_l * p_id * mu_cdm_tot
    ll_true_2 = pm.marked_poisson_loglike(np.zeros(1), np.array([k_steep, k_shal]), np.array([k_steep, k_shal]))
    ll_cdm_2 = pm.marked_poisson_loglike(np.zeros(1), np.array([k_steep, k_shal]), np.array([m_cdm_steep, m_cdm_shal]))
    ll_true_cnt = pm.marked_poisson_loglike(np.zeros(1), np.array([k_steep + k_shal]), np.array([k_steep + k_shal]))
    ll_cdm_cnt = pm.marked_poisson_loglike(np.zeros(1), np.array([k_steep + k_shal]), np.array([N_l * mu_cdm_tot]))

    out = {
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
        "marked_poisson_cdm_vs_sidm_f020_100lenses": {
            "mu_f20_collapsed_est": round(mu_f20_col_est, 4),
            "mu_f20_cored_est": round(mu_f20_cor_est, 4),
            "p_slope_id": p_id,
            "delta_lnL_count_only": round(ll_true_cnt - ll_cdm_cnt, 2),
            "delta_lnL_marked_slope": round(ll_true_2 - ll_cdm_2, 2),
        },
        "runtime_s": round(time.time() - t0, 2),
    }
    out_path = os.path.join(SCRIPT_DIR, "extra_diagnostics.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()

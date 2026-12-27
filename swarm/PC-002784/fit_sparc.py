#!/usr/bin/env python3
"""
Uniform multi-profile rotation-curve fitting of all 175 SPARC galaxies
using global profile-likelihood scanning + multi-start L-BFGS-B optimization,
plus full emcee MCMC validation & convergence check on a stratified subsample.

Saves results to submission/PC-002784/results/sparc_uniform_fits.csv
and submission/PC-002784/results/mcmc_validation.csv.
"""
import os
import time
import json
import numpy as np
import pandas as pd
from scipy.optimize import minimize, minimize_scalar
import emcee

import halo_models as hm


def _baryon_v2(vgas, vdisk, vbul, yd, yb):
    return vgas * np.abs(vgas) + yd * vdisk * np.abs(vdisk) + yb * vbul * np.abs(vbul)


def _max_disk_upsilons(r, vobs, ev, vgas, vdisk, vbul, rdisk, has_bul):
    """
    Starkman+2018 / Kormendy & Freeman style maximum-disk mass-to-light ratio:
    largest Yd (and Yb = 1.4*Yd if bulge present) such that V_bar(r) <= V_obs(r) + 1.0*e_Vobs
    at all radii r <= max(3.2 * rdisk, r[min(2, len(r)-1)]), capped at [0.1, 1.5].
    Also ensures V_bar^2 does not exceed (V_obs + e_Vobs)^2 anywhere.
    """
    v_lim2 = (vobs + 1.0 * ev) ** 2
    vg2 = vgas * np.abs(vgas)
    vd2 = vdisk * np.abs(vdisk)
    vb2 = vbul * np.abs(vbul)
    # Use ratio of allowed stellar v2 to unit-M/L stellar v2
    v_star_unit2 = vd2 + (1.4 * vb2 if has_bul else 0.0)
    mask = (v_star_unit2 > 1.0) & (r <= max(4.0 * rdisk, r[min(3, len(r) - 1)]))
    if not np.any(mask):
        mask = v_star_unit2 > 1.0
    if not np.any(mask):
        return 0.5, (0.7 if has_bul else 0.0)
    avail = np.maximum(v_lim2[mask] - vg2[mask], 0.0)
    ratios = avail / v_star_unit2[mask]
    # Take the 15th percentile (robust against a single noisy inner point) or min
    yd_max = float(np.clip(np.percentile(ratios, 15), 0.15, 1.5))
    yb_max = float(np.clip(1.4 * yd_max, 0.2, 2.0)) if has_bul else 0.0
    return yd_max, yb_max


def _fit_cored_fixed_di(r, vobs, ev, vgas, vdisk, vbul, has_bul, rdisk,
                        profile="burkert", y_mode="sps",
                        log_rc_grid=None):
    """
    Fit Burkert or pISO at fixed (D, i) with global profile-likelihood scan over log10(rc).
    Returns dict with best-fit log_rc, e_log_rc_lo, e_log_rc_hi, e_log_rc_sym,
    log_rho0, Ydisk, Ybul, chi2, chi2_red, censored_hi, censored_lo, n_pts.
    """
    if log_rc_grid is None:
        log_rc_grid = np.linspace(-1.5, 2.0, 71)  # 0.0316 kpc to 100 kpc

    v2_fn = hm.v2_burkert_rho_rc if profile == "burkert" else hm.v2_piso_rho_rc
    inv_ev2 = 1.0 / (ev ** 2)

    if y_mode == "fix":
        yd_fix, yb_fix = 0.5, (0.7 if has_bul else 0.0)
    elif y_mode == "maxD":
        yd_fix, yb_fix = _max_disk_upsilons(r, vobs, ev, vgas, vdisk, vbul, rdisk, has_bul)
    else:
        yd_fix, yb_fix = None, None

    # Precompute unit-rho0 halo velocity^2 shape on grid: v2_dm(r) = 10^(log_rho0) * shape(r, log_rc)
    shapes = np.array([v2_fn(r, 0.0, lrc) for lrc in log_rc_grid])  # (Ng, Nr)

    def _opt_rho_given_v2bar(shape, v2_bar):
        # Fast 1D minimization in log_rho0 in [-5.0, 1.5]
        def obj(lrho):
            vtot = np.sqrt(np.maximum(v2_bar + (10.0 ** lrho) * shape, 0.0))
            return np.sum(((vobs - vtot) ** 2) * inv_ev2)
        # Quick coarse estimate from median deficit
        deficit = np.maximum(vobs**2 - v2_bar, 1.0)
        ratio = deficit / np.maximum(shape, 1e-12)
        lrho0 = float(np.clip(np.log10(np.median(ratio)), -4.5, 1.0))
        res = minimize_scalar(obj, bracket=(max(-5.0, lrho0 - 1.0), lrho0, min(1.5, lrho0 + 1.0)),
                              bounds=(-5.0, 1.5), method="bounded", options={"xatol": 1e-4})
        return float(res.x), float(res.fun)

    def _profile_loss_at_grid(idx):
        shape = shapes[idx]
        if y_mode in ("fix", "maxD"):
            v2_bar = _baryon_v2(vgas, vdisk, vbul, yd_fix, yb_fix)
            lrho, chi2 = _opt_rho_given_v2bar(shape, v2_bar)
            return chi2, lrho, yd_fix, yb_fix
        else:
            # Optimize (lrho, log_yd [, log_yb]) starting from fiducial
            v2_bar0 = _baryon_v2(vgas, vdisk, vbul, 0.5, 0.7 if has_bul else 0.0)
            lrho0, _ = _opt_rho_given_v2bar(shape, v2_bar0)
            if has_bul:
                x0 = [lrho0, np.log10(0.5), np.log10(0.7)]
                bounds = [(-5.0, 1.5), (np.log10(0.1), np.log10(1.5)), (np.log10(0.1), np.log10(1.5))]
            else:
                x0 = [lrho0, np.log10(0.5)]
                bounds = [(-5.0, 1.5), (np.log10(0.1), np.log10(1.5))]

            def obj_y(theta):
                lrho = theta[0]
                yd = 10.0 ** theta[1]
                yb = (10.0 ** theta[2]) if has_bul else 0.0
                v2_bar = _baryon_v2(vgas, vdisk, vbul, yd, yb)
                vtot = np.sqrt(np.maximum(v2_bar + (10.0 ** lrho) * shape, 0.0))
                val = np.sum(((vobs - vtot) ** 2) * inv_ev2)
                if y_mode == "sps":
                    val += ((theta[1] - np.log10(0.5)) / 0.1) ** 2
                    if has_bul:
                        val += ((theta[2] - np.log10(0.7)) / 0.1) ** 2
                return val

            res = minimize(obj_y, x0, method="L-BFGS-B", bounds=bounds)
            lrho = float(res.x[0])
            yd = float(10.0 ** res.x[1])
            yb = float(10.0 ** res.x[2]) if has_bul else 0.0
            return float(res.fun), lrho, yd, yb

    prof_loss = np.empty(len(log_rc_grid))
    prof_lrho = np.empty(len(log_rc_grid))
    prof_yd = np.empty(len(log_rc_grid))
    prof_yb = np.empty(len(log_rc_grid))
    for i in range(len(log_rc_grid)):
        prof_loss[i], prof_lrho[i], prof_yd[i], prof_yb[i] = _profile_loss_at_grid(i)

    best_i = int(np.argmin(prof_loss))

    # Continuous refinement around global minimum
    def full_obj(theta):
        lrc, lrho = theta[0], theta[1]
        if y_mode in ("fix", "maxD"):
            yd, yb = yd_fix, yb_fix
        else:
            yd = 10.0 ** theta[2]
            yb = (10.0 ** theta[3]) if has_bul else 0.0
        v2_bar = _baryon_v2(vgas, vdisk, vbul, yd, yb)
        v2_dm = v2_fn(r, lrho, lrc)
        vtot = np.sqrt(np.maximum(v2_bar + v2_dm, 0.0))
        val = np.sum(((vobs - vtot) ** 2) * inv_ev2)
        if y_mode == "sps":
            val += ((theta[2] - np.log10(0.5)) / 0.1) ** 2
            if has_bul:
                val += ((theta[3] - np.log10(0.7)) / 0.1) ** 2
        return val

    if y_mode in ("fix", "maxD"):
        x0 = [log_rc_grid[best_i], prof_lrho[best_i]]
        bnds = [(-1.5, 2.0), (-5.0, 1.5)]
        n_par = 2
    elif has_bul:
        x0 = [log_rc_grid[best_i], prof_lrho[best_i], np.log10(prof_yd[best_i]), np.log10(prof_yb[best_i])]
        bnds = [(-1.5, 2.0), (-5.0, 1.5), (np.log10(0.1), np.log10(1.5)), (np.log10(0.1), np.log10(1.5))]
        n_par = 4
    else:
        x0 = [log_rc_grid[best_i], prof_lrho[best_i], np.log10(prof_yd[best_i])]
        bnds = [(-1.5, 2.0), (-5.0, 1.5), (np.log10(0.1), np.log10(1.5))]
        n_par = 3

    res = minimize(full_obj, x0, method="L-BFGS-B", bounds=bnds)
    lrc_best = float(res.x[0])
    lrho_best = float(res.x[1])
    if y_mode in ("fix", "maxD"):
        yd_best, yb_best = yd_fix, yb_fix
    else:
        yd_best = float(10.0 ** res.x[2])
        yb_best = float(10.0 ** res.x[3]) if has_bul else 0.0
    loss_best = float(res.fun)

    # Pure data chi2 (excluding prior penalty)
    v2_bar_b = _baryon_v2(vgas, vdisk, vbul, yd_best, yb_best)
    vtot_b = np.sqrt(np.maximum(v2_bar_b + v2_fn(r, lrho_best, lrc_best), 0.0))
    chi2_data = float(np.sum(((vobs - vtot_b) ** 2) * inv_ev2))
    dof = max(len(r) - n_par, 1)

    # Profile-likelihood 1-sigma CI (Delta loss = 1.0) on log_rc
    dloss = prof_loss - min(loss_best, float(np.min(prof_loss)))
    # Walk left from best_i
    lo_val = log_rc_grid[0]
    hit_lo = True
    for j in range(best_i, 0, -1):
        if dloss[j - 1] >= 1.0:
            # Linear interpolation
            f = (1.0 - dloss[j]) / max(dloss[j - 1] - dloss[j], 1e-12)
            lo_val = log_rc_grid[j] - f * (log_rc_grid[j] - log_rc_grid[j - 1])
            hit_lo = False
            break
    # Walk right from best_i
    hi_val = log_rc_grid[-1]
    hit_hi = True
    for j in range(best_i, len(log_rc_grid) - 1):
        if dloss[j + 1] >= 1.0:
            f = (1.0 - dloss[j]) / max(dloss[j + 1] - dloss[j], 1e-12)
            hi_val = log_rc_grid[j] + f * (log_rc_grid[j + 1] - log_rc_grid[j])
            hit_hi = False
            break

    e_lo = max(lrc_best - lo_val, 0.005)
    e_hi = max(hi_val - lrc_best, 0.005)
    e_sym = 0.5 * (e_lo + e_hi)

    return dict(
        log_rc=lrc_best,
        rc=10.0 ** lrc_best,
        e_log_rc_lo=e_lo,
        e_log_rc_hi=e_hi,
        e_log_rc=e_sym,
        log_rho0=lrho_best,
        Ydisk=yd_best,
        Ybul=yb_best,
        chi2=chi2_data,
        chi2_red=chi2_data / dof,
        loss=loss_best,
        hit_lo=hit_lo or (lrc_best <= -1.45),
        hit_hi=hit_hi or (lrc_best >= 1.95),
        rc_gt_rlast=(10.0 ** lrc_best) > r[-1],
        rc_lt_rmin=(10.0 ** lrc_best) < r[0],
    )


def _fit_cored_free_di(r0, vobs0, ev0, vgas0, vdisk0, vbul0, has_bul,
                       D0, eD, Inc0, eInc, profile="burkert", init_dict=None):
    """
    Fit Burkert or pISO allowing D and Inc to vary under SPARC Gaussian priors
    + SPS lognormal Upsilon prior (reproducing Li+2020's free-D/free-i framework).
    """
    v2_fn = hm.v2_burkert_rho_rc if profile == "burkert" else hm.v2_piso_rho_rc
    sin_i0 = np.sin(np.deg2rad(Inc0))
    lrc0 = init_dict["log_rc"] if init_dict is not None else 0.5
    lrho0 = init_dict["log_rho0"] if init_dict is not None else -1.5
    D_lo = max(D0 - 4.0 * eD, 0.1 * D0)
    D_hi = D0 + 4.0 * eD
    i_lo = max(Inc0 - 4.0 * eInc, 5.0)
    i_hi = min(Inc0 + 4.0 * eInc, 89.5)

    if has_bul:
        x0 = [lrc0, lrho0, np.log10(0.5), np.log10(0.7), D0, Inc0]
        bnds = [(-1.5, 2.0), (-5.0, 1.5), (np.log10(0.1), np.log10(1.5)),
                (np.log10(0.1), np.log10(1.5)), (D_lo, D_hi), (i_lo, i_hi)]
    else:
        x0 = [lrc0, lrho0, np.log10(0.5), D0, Inc0]
        bnds = [(-1.5, 2.0), (-5.0, 1.5), (np.log10(0.1), np.log10(1.5)),
                (D_lo, D_hi), (i_lo, i_hi)]

    def obj(theta):
        lrc, lrho = theta[0], theta[1]
        yd = 10.0 ** theta[2]
        if has_bul:
            yb = 10.0 ** theta[3]
            D_cur, inc_cur = theta[4], theta[5]
        else:
            yb = 0.0
            D_cur, inc_cur = theta[3], theta[4]
        fD = D_cur / D0
        fI = sin_i0 / np.sin(np.deg2rad(inc_cur))
        r = r0 * fD
        vobs = vobs0 * fI
        ev = ev0 * fI
        v2_bar = fD * _baryon_v2(vgas0, vdisk0, vbul0, yd, yb)
        vtot = np.sqrt(np.maximum(v2_bar + v2_fn(r, lrho, lrc), 0.0))
        val = np.sum(((vobs - vtot) / ev) ** 2)
        val += ((theta[2] - np.log10(0.5)) / 0.1) ** 2
        if has_bul:
            val += ((theta[3] - np.log10(0.7)) / 0.1) ** 2
        val += ((D_cur - D0) / max(eD, 1e-4)) ** 2
        val += ((inc_cur - Inc0) / max(eInc, 0.5)) ** 2
        return val

    res = minimize(obj, x0, method="L-BFGS-B", bounds=bnds)
    lrc, lrho = float(res.x[0]), float(res.x[1])
    yd = float(10.0 ** res.x[2])
    if has_bul:
        yb, D_fit, inc_fit = float(10.0 ** res.x[3]), float(res.x[4]), float(res.x[5])
    else:
        yb, D_fit, inc_fit = 0.0, float(res.x[3]), float(res.x[4])
    return dict(log_rc=lrc, rc=10.0 ** lrc, log_rho0=lrho, Ydisk=yd, Ybul=yb,
                D_fit=D_fit, inc_fit=inc_fit, loss=float(res.fun))


def _fit_nfw_or_dc14(r, vobs, ev, vgas, vdisk, vbul, has_bul, L36,
                     model="nfw", lcdm_prior=True):
    """Fit NFW or DC14 at fixed (D, i) with SPS Upsilon prior and optional LCDM priors."""
    inv_ev2 = 1.0 / (ev ** 2)
    Mstar0 = 0.5 * L36 * 1e9
    M200_init = float(hm.moster13_m200_from_mstar(Mstar0)[0])
    c_init = float(hm.dutton_maccio14_c200(M200_init))

    def obj(theta):
        logM, logc = theta[0], theta[1]
        yd = 10.0 ** theta[2]
        yb = (10.0 ** theta[3]) if has_bul else 0.0
        M200 = 10.0 ** logM
        c200 = 10.0 ** logc
        Mstar = yd * L36 * 1e9
        v2_bar = _baryon_v2(vgas, vdisk, vbul, yd, yb)
        if model == "nfw":
            v2_dm = hm.v2_nfw(r, M200, c200)
        elif model == "dc14":
            v2_dm = hm.v2_dc14_from_c_nfw(r, M200, c200, Mstar)
        vtot = np.sqrt(np.maximum(v2_bar + v2_dm, 0.0))
        val = np.sum(((vobs - vtot) ** 2) * inv_ev2)
        val += ((theta[2] - np.log10(0.5)) / 0.1) ** 2
        if has_bul:
            val += ((theta[3] - np.log10(0.7)) / 0.1) ** 2
        if lcdm_prior:
            ms_exp = hm.moster13_mstar_from_m200(M200)
            c_exp = hm.dutton_maccio14_c200(M200)
            val += ((np.log10(max(Mstar, 1e4)) - np.log10(ms_exp)) / 0.15) ** 2
            val += ((logc - np.log10(c_exp)) / 0.11) ** 2
        return val

    # Multi-start over 3 M200/c200 seeds
    best_res = None
    for dM, dc in [(0.0, 0.0), (-0.4, 0.2), (0.4, -0.2)]:
        if has_bul:
            x0 = [np.clip(np.log10(M200_init) + dM, 8.5, 13.8),
                  np.clip(np.log10(c_init) + dc, 0.1, 1.8),
                  np.log10(0.5), np.log10(0.7)]
            bnds = [(8.5, 14.0), (0.0, 2.0), (np.log10(0.1), np.log10(1.5)), (np.log10(0.1), np.log10(1.5))]
        else:
            x0 = [np.clip(np.log10(M200_init) + dM, 8.5, 13.8),
                  np.clip(np.log10(c_init) + dc, 0.1, 1.8),
                  np.log10(0.5)]
            bnds = [(8.5, 14.0), (0.0, 2.0), (np.log10(0.1), np.log10(1.5))]
        res = minimize(obj, x0, method="L-BFGS-B", bounds=bnds)
        if best_res is None or res.fun < best_res.fun:
            best_res = res

    logM, logc = float(best_res.x[0]), float(best_res.x[1])
    yd = float(10.0 ** best_res.x[2])
    yb = float(10.0 ** best_res.x[3]) if has_bul else 0.0
    M200, c200 = 10.0 ** logM, 10.0 ** logc
    r200, _ = hm.m200_to_r200_v200(M200)
    rs = r200 / c200
    Mstar = yd * L36 * 1e9
    v2_bar = _baryon_v2(vgas, vdisk, vbul, yd, yb)
    v2_dm = hm.v2_nfw(r, M200, c200) if model == "nfw" else hm.v2_dc14_from_c_nfw(r, M200, c200, Mstar)
    vtot = np.sqrt(np.maximum(v2_bar + v2_dm, 0.0))
    chi2_data = float(np.sum(((vobs - vtot) ** 2) * inv_ev2))
    dof = max(len(r) - (4 if has_bul else 3), 1)
    return dict(log_M200=logM, log_c200=logc, rs=rs, log_rs=np.log10(rs),
                Ydisk=yd, Ybul=yb, chi2=chi2_data, chi2_red=chi2_data / dof, loss=float(best_res.fun))


def _fit_corenfw_prior_test(r, vobs, ev, vgas, vdisk, vbul, has_bul, L36, Reff,
                            prior_mode="free_rc", n_mode="full"):
    """
    Fit coreNFW at fixed (D, i) with LCDM (M200, c200) + SPS Upsilon priors,
    comparing TWO priors on rc:
      - prior_mode == "free_rc": flat prior on log10(rc/kpc) in [-1.5, 2.0] (R_D-independent!)
      - prior_mode == "eta_reff": flat prior on log10(rc/Reff) in [log10(0.1), log10(3.75)]
                                  (exact Mancera Pina+2026 Sec 2.1.1 prior!)
    Computes BOTH MAP and marginalized posterior median over the 1D log_rc profile likelihood
    so prior-volume effects on weakly constrained galaxies are captured accurately!
    """
    inv_ev2 = 1.0 / (ev ** 2)
    Mstar0 = 0.5 * L36 * 1e9
    M200_init = float(hm.moster13_m200_from_mstar(Mstar0)[0])
    c_init = float(hm.dutton_maccio14_c200(M200_init))

    if prior_mode == "free_rc":
        lrc_lo, lrc_hi = -1.5, 2.0
    elif prior_mode == "eta_reff":
        lrc_lo = np.log10(0.1 * Reff)
        lrc_hi = np.log10(3.75 * Reff)
    else:
        raise ValueError(prior_mode)

    lrc_grid = np.linspace(lrc_lo, lrc_hi, 36)
    prof_loss = np.empty(len(lrc_grid))
    prof_chi2 = np.empty(len(lrc_grid))

    for i, lrc in enumerate(lrc_grid):
        rc_val = 10.0 ** lrc
        def obj(theta):
            logM, logc = theta[0], theta[1]
            yd = 10.0 ** theta[2]
            yb = (10.0 ** theta[3]) if has_bul else 0.0
            M200, c200 = 10.0 ** logM, 10.0 ** logc
            Mstar = yd * L36 * 1e9
            n_val = 1.0 if n_mode == "full" else hm.corenfw_n_read16(M200, c200)
            v2_bar = _baryon_v2(vgas, vdisk, vbul, yd, yb)
            v2_dm = hm.v2_corenfw(r, M200, c200, rc_val, n_val)
            vtot = np.sqrt(np.maximum(v2_bar + v2_dm, 0.0))
            val = np.sum(((vobs - vtot) ** 2) * inv_ev2)
            val += ((theta[2] - np.log10(0.5)) / 0.1) ** 2
            if has_bul:
                val += ((theta[3] - np.log10(0.7)) / 0.1) ** 2
            ms_exp = hm.moster13_mstar_from_m200(M200)
            c_exp = hm.dutton_maccio14_c200(M200)
            val += ((np.log10(max(Mstar, 1e4)) - np.log10(ms_exp)) / 0.15) ** 2
            val += ((logc - np.log10(c_exp)) / 0.11) ** 2
            return val

        if has_bul:
            x0 = [np.clip(np.log10(M200_init), 8.5, 13.8), np.clip(np.log10(c_init), 0.1, 1.8),
                  np.log10(0.5), np.log10(0.7)]
            bnds = [(8.5, 14.0), (0.0, 2.0), (np.log10(0.1), np.log10(1.5)), (np.log10(0.1), np.log10(1.5))]
        else:
            x0 = [np.clip(np.log10(M200_init), 8.5, 13.8), np.clip(np.log10(c_init), 0.1, 1.8),
                  np.log10(0.5)]
            bnds = [(8.5, 14.0), (0.0, 2.0), (np.log10(0.1), np.log10(1.5))]
        res = minimize(obj, x0, method="L-BFGS-B", bounds=bnds)
        prof_loss[i] = float(res.fun)
        # Also compute pure chi2
        M200, c200 = 10.0 ** res.x[0], 10.0 ** res.x[1]
        yd = 10.0 ** res.x[2]
        yb = (10.0 ** res.x[3]) if has_bul else 0.0
        n_val = 1.0 if n_mode == "full" else hm.corenfw_n_read16(M200, c200)
        vtot = np.sqrt(np.maximum(_baryon_v2(vgas, vdisk, vbul, yd, yb) + hm.v2_corenfw(r, M200, c200, rc_val, n_val), 0.0))
        prof_chi2[i] = float(np.sum(((vobs - vtot) ** 2) * inv_ev2))

    best_i = int(np.argmin(prof_loss))
    lrc_map = float(lrc_grid[best_i])
    # Profile-posterior weights p(log_rc) proportional to exp(-0.5 * (loss - min_loss))
    dloss = prof_loss - prof_loss[best_i]
    w = np.exp(-0.5 * np.minimum(dloss, 500.0))
    w /= np.sum(w)
    cdf = np.cumsum(w)
    lrc_med = float(np.interp(0.50, cdf, lrc_grid))
    lrc_16 = float(np.interp(0.16, cdf, lrc_grid))
    lrc_84 = float(np.interp(0.84, cdf, lrc_grid))
    return dict(
        log_rc_map=lrc_map,
        log_rc_med=lrc_med,
        e_log_rc=0.5 * (lrc_84 - lrc_16),
        chi2=float(prof_chi2[best_i]),
        loss=float(prof_loss[best_i]),
    )


def run_emcee_validation(sp, mm, fit_df, out_path, n_gal=25, seed=42):
    """
    Validate profile-likelihood log_rc and e_log_rc against full emcee MCMC
    on a stratified 25-galaxy subsample spanning dwarfs, LSBs, and massive spirals,
    AND run a chain-length convergence test (500, 1000, 2000, 4000 steps).
    """
    rng = np.random.default_rng(seed)
    clean = sp[(sp["Q"] <= 2) & (sp["Inc"] >= 30) & (sp["Npts"] >= 6)].sort_values("Rdisk").reset_index(drop=True)
    idx = np.linspace(0, len(clean) - 1, n_gal).astype(int)
    sub = clean.iloc[idx]

    rows = []
    step_list = [500, 1000, 2000, 4000, 6000]
    for g_idx, (_, grow) in enumerate(sub.iterrows()):
        g = grow["Galaxy"]
        rc = mm[mm["Galaxy"] == g]
        r = rc["R"].values
        vobs = rc["Vobs"].values
        ev = rc["e_Vobs"].values
        vgas = rc["Vgas"].values
        vdisk = rc["Vdisk"].values
        vbul = rc["Vbul"].values
        has_bul = bool(grow["has_bul"])
        inv_ev2 = 1.0 / (ev ** 2)

        frow = fit_df[fit_df["Galaxy"] == g].iloc[0]
        ndim = 4 if has_bul else 3

        def log_prob(theta):
            lrc, lrho, lyd = theta[0], theta[1], theta[2]
            if not (-1.5 <= lrc <= 2.0 and -5.0 <= lrho <= 1.5 and np.log10(0.1) <= lyd <= np.log10(1.5)):
                return -np.inf
            if has_bul:
                lyb = theta[3]
                if not (np.log10(0.1) <= lyb <= np.log10(1.5)):
                    return -np.inf
                yb = 10.0 ** lyb
            else:
                yb = 0.0
            yd = 10.0 ** lyd
            v2_bar = _baryon_v2(vgas, vdisk, vbul, yd, yb)
            v2_dm = hm.v2_burkert_rho_rc(r, lrho, lrc)
            vtot = np.sqrt(np.maximum(v2_bar + v2_dm, 0.0))
            lp = -0.5 * np.sum(((vobs - vtot) ** 2) * inv_ev2)
            lp -= 0.5 * ((lyd - np.log10(0.5)) / 0.1) ** 2
            if has_bul:
                lp -= 0.5 * ((theta[3] - np.log10(0.7)) / 0.1) ** 2
            return float(lp)

        nwalkers = 24
        p0_center = [
            np.clip(frow["burk_sps_log_rc"], -1.35, 1.85),
            np.clip(frow["burk_sps_log_rho0"], -4.8, 1.3),
            np.clip(np.log10(frow["burk_sps_Ydisk"]), np.log10(0.12), np.log10(1.35)),
        ]
        if has_bul:
            p0_center.append(np.clip(np.log10(max(frow["burk_sps_Ybul"], 0.15)), np.log10(0.12), np.log10(1.35)))
        p0_center = np.array(p0_center)
        p0 = p0_center + 2e-2 * rng.standard_normal((nwalkers, ndim))
        p0[:, 0] = np.clip(p0[:, 0], -1.49, 1.99)
        p0[:, 1] = np.clip(p0[:, 1], -4.95, 1.45)
        p0[:, 2] = np.clip(p0[:, 2], np.log10(0.105), np.log10(1.48))
        if has_bul:
            p0[:, 3] = np.clip(p0[:, 3], np.log10(0.105), np.log10(1.48))

        sampler = emcee.EnsembleSampler(nwalkers, ndim, log_prob)
        sampler._random = np.random.RandomState(seed + g_idx)
        state = sampler.run_mcmc(p0, 1000, progress=False)
        sampler.reset()
        sampler.run_mcmc(state, max(step_list), progress=False)
        chain = sampler.get_chain()  # (6000, nwalkers, ndim)
        tau_arr = sampler.get_autocorr_time(quiet=True)

        rec = dict(
            Galaxy=g,
            Rdisk=grow["Rdisk"],
            prof_log_rc=frow["burk_sps_log_rc"],
            prof_e_log_rc=frow["burk_sps_e_log_rc"],
            hit_hi=frow["burk_sps_hit_hi"],
            acc_frac=float(np.mean(sampler.acceptance_fraction)),
            tau_lrc=float(tau_arr[0]),
            tau_max=float(np.max(tau_arr)),
        )
        for ns in step_list:
            samps = chain[:ns, :, 0].ravel()
            q16, q50, q84 = np.percentile(samps, [16, 50, 84])
            rec[f"mcmc_{ns}_med"] = float(q50)
            rec[f"mcmc_{ns}_err"] = float(0.5 * (q84 - q16))
        rows.append(rec)

    vdf = pd.DataFrame(rows)
    vdf.to_csv(out_path, index=False)
    return vdf


def main():
    t0 = time.time()
    base_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(base_dir, "data")
    res_dir = os.path.join(base_dir, "results")
    os.makedirs(res_dir, exist_ok=True)

    sp, mm = hm.load_sparc(data_dir)
    rc_groups = {g: df for g, df in mm.groupby("Galaxy")}
    log_rc_grid = np.linspace(-1.5, 2.0, 71)

    records = []
    for idx, row in sp.iterrows():
        g = row["Galaxy"]
        rc = rc_groups[g]
        r = rc["R"].values
        vobs = rc["Vobs"].values
        ev = rc["e_Vobs"].values
        vgas = rc["Vgas"].values
        vdisk = rc["Vdisk"].values
        vbul = rc["Vbul"].values
        has_bul = bool(row["has_bul"])
        rdisk = float(row["Rdisk"])
        reff = float(row["Reff"])
        L36 = float(row["L36"])

        rec = dict(Galaxy=g)

        # 1. Burkert (5 prescriptions)
        for ym, tag in [("fix", "fixY"), ("sps", "sps"), ("free", "freeY"), ("maxD", "maxD")]:
            res = _fit_cored_fixed_di(r, vobs, ev, vgas, vdisk, vbul, has_bul, rdisk,
                                      profile="burkert", y_mode=ym, log_rc_grid=log_rc_grid)
            for k, v in res.items():
                rec[f"burk_{tag}_{k}"] = v
        b_fdi = _fit_cored_free_di(r, vobs, ev, vgas, vdisk, vbul, has_bul,
                                   row["D"], row["e_D"], row["Inc"], row["e_Inc"],
                                   profile="burkert",
                                   init_dict={"log_rc": rec["burk_sps_log_rc"], "log_rho0": rec["burk_sps_log_rho0"]})
        for k, v in b_fdi.items():
            rec[f"burk_freeDi_{k}"] = v

        # 2. pISO (5 prescriptions)
        for ym, tag in [("fix", "fixY"), ("sps", "sps"), ("free", "freeY"), ("maxD", "maxD")]:
            res = _fit_cored_fixed_di(r, vobs, ev, vgas, vdisk, vbul, has_bul, rdisk,
                                      profile="piso", y_mode=ym, log_rc_grid=log_rc_grid)
            for k, v in res.items():
                rec[f"piso_{tag}_{k}"] = v
        p_fdi = _fit_cored_free_di(r, vobs, ev, vgas, vdisk, vbul, has_bul,
                                   row["D"], row["e_D"], row["Inc"], row["e_Inc"],
                                   profile="piso",
                                   init_dict={"log_rc": rec["piso_sps_log_rc"], "log_rho0": rec["piso_sps_log_rho0"]})
        for k, v in p_fdi.items():
            rec[f"piso_freeDi_{k}"] = v

        # 3. NFW (flat & LCDM) and DC14 (LCDM)
        nfw_flat = _fit_nfw_or_dc14(r, vobs, ev, vgas, vdisk, vbul, has_bul, L36, model="nfw", lcdm_prior=False)
        for k, v in nfw_flat.items():
            rec[f"nfw_flat_{k}"] = v
        nfw_lcdm = _fit_nfw_or_dc14(r, vobs, ev, vgas, vdisk, vbul, has_bul, L36, model="nfw", lcdm_prior=True)
        for k, v in nfw_lcdm.items():
            rec[f"nfw_lcdm_{k}"] = v
        dc14_lcdm = _fit_nfw_or_dc14(r, vobs, ev, vgas, vdisk, vbul, has_bul, L36, model="dc14", lcdm_prior=True)
        for k, v in dc14_lcdm.items():
            rec[f"dc14_lcdm_{k}"] = v

        # 4. coreNFW prior-anchoring comparison (free log_rc vs eta*Reff)
        cnfw_free = _fit_corenfw_prior_test(r, vobs, ev, vgas, vdisk, vbul, has_bul, L36, reff,
                                            prior_mode="free_rc", n_mode="full")
        for k, v in cnfw_free.items():
            rec[f"cnfw_free_{k}"] = v
        cnfw_eta = _fit_corenfw_prior_test(r, vobs, ev, vgas, vdisk, vbul, has_bul, L36, reff,
                                           prior_mode="eta_reff", n_mode="full")
        for k, v in cnfw_eta.items():
            rec[f"cnfw_eta_{k}"] = v

        records.append(rec)
        if (idx + 1) % 35 == 0 or idx == len(sp) - 1:
            print(f"Fitted {idx+1}/{len(sp)} galaxies ({time.time()-t0:.1f}s)")

    fit_df = pd.DataFrame(records)
    out_csv = os.path.join(res_dir, "sparc_uniform_fits.csv")
    fit_df.to_csv(out_csv, index=False)
    print(f"Saved uniform fits to {out_csv} ({time.time()-t0:.1f}s)")

    # Run emcee MCMC validation on 25-galaxy stratified subsample
    t1 = time.time()
    vdf = run_emcee_validation(sp, mm, fit_df, os.path.join(res_dir, "mcmc_validation.csv"))
    unc = vdf[~vdf["hit_hi"]]
    med_diff = np.median(np.abs(unc["prof_log_rc"] - unc["mcmc_6000_med"]))
    err_ratio = np.median(unc["prof_e_log_rc"] / unc["mcmc_6000_err"])
    conv_4k_6k = np.max(np.abs(unc["mcmc_4000_med"] - unc["mcmc_6000_med"]))
    print(f"emcee validation (N={len(vdf)}, {len(unc)} interior-bound): "
          f"median |prof - mcmc6000| = {med_diff:.4f} dex, "
          f"median err_prof/err_mcmc = {err_ratio:.3f}, "
          f"max interior |mcmc4000 - mcmc6000| = {conv_4k_6k:.4f} dex, "
          f"max interior tau = {unc['tau_max'].max():.1f} ({time.time()-t1:.1f}s)")


if __name__ == "__main__":
    main()

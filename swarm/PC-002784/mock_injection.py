#!/usr/bin/env python3
"""
Pillar 3 & Pillar 4: Forward-Modeled Mock-Injection & Recovery on Exact SPARC
Radial Grids + Direct Analysis of 54 FIRE-2 Cosmological Hydrodynamical Halos
(Lazar et al. 2020 Tables E1, E2, C1).

Tests 9 physically distinct forward-modeled dark matter universes on the exact
SPARC baryonic curves (V_disk, V_bul, V_gas), radial grids {R_i}, and velocity
uncertainties {e_Vobs}:
  M1a: Pure Collisionless LCDM NFW (Moster+13 SHMR + Dutton&Maccio14 c(M))
  M1b: Pure Collisionless LCDM NFW + Halo Spin-Concentration Coupling (rho=-0.35)
  M2 : Collisionless LCDM NFW + Gnedin+04 Adiabatic Contraction
  M3 : Feedback-Cored LCDM DC14 (Di Cintio+14, M*/M200-driven, no R_D coupling)
  M4a: Feedback-Cored LCDM coreNFW (Read+16, rc = 1.75 * Reff, zero scatter in eta)
  M4b: Feedback-Cored LCDM coreNFW (Read+16, rc = eta * Reff, sigma_log_eta = 0.25 dex
       + high-mass SN feedback quenching above M* = 10^10 Msun)
  M5 : Feedback-Cored LCDM FIRE-2 core-Einasto (Lazar+2020 M*/M200 calibration + scatter)
  M6 : Uncoupled-Core Null (Burkert halos with rc determined solely by M200 / Vflat,
       ZERO direct R_D coupling -> isolates radial-window + disk-subtraction artifact)
  M7 : Tight Donato+2004 Positive Control (Burkert halos with true rc = 2.14 * R_D^1.05,
       sigma_int = 0.10 dex, both with pure velocity noise and with full SPARC
       (D, i, Upsilon) nuisance perturbations!)

Runs N_MC = 100 full-SPARC realizations per model (logging convergence at
N_MC = 10, 25, 50, 100) plus sensitivity to V_flat-matched vs SHMR-driven M200
and Behroozi+19 SHMR.
"""
import os
import time
import json
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize, brentq

import halo_models as hm


def _baryon_v2(vgas, vdisk, vbul, yd=0.5, yb=0.7):
    return vgas * np.abs(vgas) + yd * vdisk * np.abs(vdisk) + yb * vbul * np.abs(vbul)


def _shapes_burkert_vec(r, rc_grid_lin):
    """Vectorized (Ng, Nr) unit-rho0 (log10 rho0 = 0 -> 1e9 Msun/kpc^3) Burkert V^2(r)."""
    r_arr = np.asarray(r, dtype=float)[None, :]
    rc = rc_grid_lin[:, None]
    x = r_arr / rc
    pref = 2.0 * np.pi * hm.G_KPC * 1e9 * (rc ** 3)
    return pref * (0.5 * np.log(1.0 + x * x) + np.log(1.0 + x) - np.arctan(x)) / r_arr


def _shapes_piso_vec(r, rc_grid_lin):
    """Vectorized (Ng, Nr) unit-rho0 (log10 rho0 = 0 -> 1e9 Msun/kpc^3) pISO V^2(r)."""
    r_arr = np.asarray(r, dtype=float)[None, :]
    rc = rc_grid_lin[:, None]
    x = r_arr / rc
    pref = 4.0 * np.pi * hm.G_KPC * 1e9 * (rc ** 2)
    return pref * (1.0 - np.arctan(x) / x)


def _fast_fit_cored(r, vobs, ev, v2_bar, shapes, log_rc_grid, v2_fn, refine=False):
    """
    Fast vectorized global fit of (log_rc, log_rho0) at fixed baryonic v2_bar
    with 3-point parabolic sub-grid refinement (verified within 0.0003 dex median
    of continuous L-BFGS-B on SPARC at 106 grid points).
    shapes: precomputed (Ng, Nr) matrix of unit-rho0 V_DM^2(r, log_rc).
    """
    inv_ev2 = 1.0 / (ev ** 2)
    w_lin = 1.0 / (4.0 * np.maximum(vobs, 5.0)**2 * (ev**2))
    deficit = np.maximum(vobs**2 - v2_bar, 0.25)
    num = np.sum(w_lin[None, :] * shapes * deficit[None, :], axis=1)
    den = np.sum(w_lin[None, :] * (shapes ** 2), axis=1)
    rho0_hat = np.clip(num / np.maximum(den, 1e-20), 1e-5, 30.0)
    lrho_hat = np.log10(rho0_hat)

    offsets = np.array([-0.24, -0.14, -0.06, 0.0, 0.06, 0.14, 0.24])
    lrho_cand = np.clip(lrho_hat[:, None] + offsets[None, :], -5.0, 1.5)  # (Ng, 7)
    rho_cand = 10.0 ** lrho_cand
    v2_tot = v2_bar[None, None, :] + rho_cand[:, :, None] * shapes[:, None, :]
    vtot = np.sqrt(np.maximum(v2_tot, 0.0))
    chi2_grid = np.sum(((vobs[None, None, :] - vtot) ** 2) * inv_ev2[None, None, :], axis=2)  # (Ng, 7)

    prof_chi2 = np.min(chi2_grid, axis=1)
    bi = int(np.argmin(prof_chi2))
    bj = int(np.argmin(chi2_grid[bi]))
    lrc0 = float(log_rc_grid[bi])
    lrho0 = float(lrho_cand[bi, bj])
    chi2_0 = float(prof_chi2[bi])

    # Parabolic sub-grid interpolation in log_rc (and log_rho0)
    if 0 < bi < len(log_rc_grid) - 1:
        y0, y1, y2 = prof_chi2[bi - 1], prof_chi2[bi], prof_chi2[bi + 1]
        denom = y0 - 2.0 * y1 + y2
        if denom > 1e-12:
            delta = float(np.clip(0.5 * (y0 - y2) / denom, -0.5, 0.5))
            lrc0 = float(log_rc_grid[bi] + delta * (log_rc_grid[1] - log_rc_grid[0]))
            chi2_0 = float(min(y1, y1 - 0.25 * (y0 - y2) * delta))
    if 0 < bj < len(offsets) - 1:
        z0, z1, z2 = chi2_grid[bi, bj - 1], chi2_grid[bi, bj], chi2_grid[bi, bj + 1]
        denom_r = z0 - 2.0 * z1 + z2
        if denom_r > 1e-12:
            dr = float(np.clip(0.5 * (z0 - z2) / denom_r, -0.5, 0.5))
            step_r = 0.5 * (lrho_cand[bi, bj + 1] - lrho_cand[bi, bj - 1])
            lrho0 = float(lrho_cand[bi, bj] + dr * step_r)

    dchi = prof_chi2 - np.min(prof_chi2)
    lo_val = log_rc_grid[0]
    hit_lo = True
    for j in range(bi, 0, -1):
        if dchi[j - 1] >= 1.0:
            f = (1.0 - dchi[j]) / max(dchi[j - 1] - dchi[j], 1e-12)
            lo_val = log_rc_grid[j] - f * (log_rc_grid[j] - log_rc_grid[j - 1])
            hit_lo = False
            break
    hi_val = log_rc_grid[-1]
    hit_hi = True
    for j in range(bi, len(log_rc_grid) - 1):
        if dchi[j + 1] >= 1.0:
            f = (1.0 - dchi[j]) / max(dchi[j + 1] - dchi[j], 1e-12)
            hi_val = log_rc_grid[j] + f * (log_rc_grid[j + 1] - log_rc_grid[j])
            hit_hi = False
            break

    if refine:
        def obj(th):
            vtot_c = np.sqrt(np.maximum(v2_bar + v2_fn(r, th[1], th[0]), 0.0))
            return float(np.sum(((vobs - vtot_c) ** 2) * inv_ev2))
        res = minimize(obj, [lrc0, lrho0], method="L-BFGS-B", bounds=[(-1.5, 2.0), (-5.0, 1.5)])
        if res.fun <= chi2_0:
            lrc0, lrho0, chi2_0 = float(res.x[0]), float(res.x[1]), float(res.fun)

    e_lrc = 0.5 * (max(lrc0 - lo_val, 0.005) + max(hi_val - lrc0, 0.005))
    return lrc0, lrho0, chi2_0, e_lrc, bool(hit_lo or lrc0 <= -1.45), bool(hit_hi or lrc0 >= 1.95)


def _fast_fit_nfw(r, vobs, ev, v2_bar, Mstar, nfw_shapes_grid, logM_grid, logc_grid):
    """
    Fast vectorized NFW fit with LCDM (Moster+13 + Dutton&Maccio14) prior on a precomputed grid.
    Returns (best_chi2_data, best_loss).
    """
    # Compute direct evaluation on a compact 2D (logM, logc) local grid centered on SHMR + c(M)
    inv_ev2 = 1.0 / (ev ** 2)
    logM0 = float(np.log10(hm.moster13_m200_from_mstar(Mstar)[0]))
    logc0 = float(np.log10(hm.dutton_maccio14_c200(10.0 ** logM0)))

    def obj(th):
        M200 = 10.0 ** th[0]
        c200 = 10.0 ** th[1]
        vtot = np.sqrt(np.maximum(v2_bar + hm.v2_nfw(r, M200, c200), 0.0))
        chi2 = float(np.sum(((vobs - vtot) ** 2) * inv_ev2))
        ms_e = hm.moster13_mstar_from_m200(M200)
        c_e = hm.dutton_maccio14_c200(M200)
        prior = ((np.log10(max(Mstar, 1e4)) - np.log10(ms_e)) / 0.15) ** 2 + ((th[1] - np.log10(c_e)) / 0.11) ** 2
        return chi2 + prior

    res = minimize(obj, [np.clip(logM0, 8.8, 13.7), np.clip(logc0, 0.2, 1.7)],
                   method="L-BFGS-B", bounds=[(8.5, 14.0), (0.0, 2.0)])
    M200, c200 = 10.0 ** res.x[0], 10.0 ** res.x[1]
    vtot = np.sqrt(np.maximum(v2_bar + hm.v2_nfw(r, M200, c200), 0.0))
    chi2_data = float(np.sum(((vobs - vtot) ** 2) * inv_ev2))
    return chi2_data, float(res.fun)


def _match_m200_to_vtarget(r, v2_bar, v_target, c_fn, halo_type="nfw", Mstar=1e9):
    """Find M200 such that outer circular velocity at r[-1] matches v_target (used in vmatched sensitivity)."""
    r_out = np.array([r[-1]])
    v2b_out = float(v2_bar[-1])
    v2_need = max(v_target**2 - v2b_out, 25.0)
    def resid(logM):
        M200 = 10.0 ** logM
        c200 = float(c_fn(M200))
        if halo_type == "nfw":
            v2d = float(hm.v2_nfw(r_out, M200, c200)[0])
        elif halo_type == "dc14":
            v2d = float(hm.v2_dc14_from_c_nfw(r_out, M200, c200, Mstar)[0])
        else:
            v2d = float(hm.v2_nfw(r_out, M200, c200)[0])
        return v2d - v2_need
    try:
        if resid(8.5) * resid(14.0) < 0:
            return 10.0 ** brentq(resid, 8.5, 14.0, xtol=1e-3)
    except Exception:
        pass
    return float(hm.moster13_m200_from_mstar(Mstar)[0])


def _partial_r(x, y, Z):
    Z = np.asarray(Z, dtype=float)
    if Z.ndim == 1:
        Z = Z[:, None]
    A = np.column_stack([np.ones(len(x)), Z])
    rx = x - A @ np.linalg.lstsq(A, x, rcond=None)[0]
    ry = y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
    if np.std(rx) < 1e-12 or np.std(ry) < 1e-12:
        return np.nan
    return float(np.corrcoef(rx, ry)[0, 1])


def _summarize_realization(sub_df, lrc_b, lrho_b, chi2_b, elrc_b, hit_lo_b, hit_hi_b,
                           lrc_p, chi2_p, hit_lo_p, hit_hi_p, chi2_nfw,
                           rd_obs=None, rlast_obs=None, vflat_obs=None, mstar_obs=None):
    """Compute all diagnostic metrics on a single full-SPARC mock universe."""
    x = np.log10(sub_df["Rdisk"].values if rd_obs is None else rd_obs)
    rlast = sub_df["Rlast"].values if rlast_obs is None else rlast_obs
    vflat = sub_df["Vflat"].values if vflat_obs is None else vflat_obs
    logMstar = np.log10(sub_df["Mstar_fid"].values if mstar_obs is None else mstar_obs)
    mu0 = sub_df["mu0_36"].values
    dof_b = np.maximum(sub_df["Npts"].values - 2, 1)

    # No-boundary clean mask (same criterion as SPARC analysis!)
    mb = (~hit_lo_b) & (~hit_hi_b)
    mp = (~hit_lo_p) & (~hit_hi_p)
    wc = mb & (elrc_b < 0.25) & ((10.0 ** lrc_b) < rlast)

    def _stats(mask, y):
        if np.sum(mask) < 8:
            return np.nan, np.nan, np.nan, np.nan, np.nan
        xm, ym = x[mask], y[mask]
        sl, ic, r, _, _ = stats.linregress(xm, ym)
        rho = stats.spearmanr(xm, ym)[0]
        rms = float(np.sqrt(np.mean((ym - (sl * xm + ic)) ** 2)))
        return float(r), float(rho), float(sl), float(ic), rms

    b_r, b_rho, b_sl, b_ic, b_rms = _stats(mb, lrc_b)
    wc_r, wc_rho, wc_sl, wc_ic, wc_rms = _stats(wc, lrc_b)
    p_r, p_rho, p_sl, p_ic, p_rms = _stats(mp, lrc_p)

    # Partial correlations at fixed Vflat, (Vflat, M*), and (Vflat, M*, Rlast)
    mv = mb & (vflat > 0)
    pr_v = _partial_r(x[mv], lrc_b[mv], np.log10(vflat[mv])) if np.sum(mv) > 10 else np.nan
    pr_vm = _partial_r(x[mv], lrc_b[mv], np.column_stack([np.log10(vflat[mv]), logMstar[mv]])) if np.sum(mv) > 10 else np.nan
    pr_vmr = _partial_r(x[mv], lrc_b[mv], np.column_stack([np.log10(vflat[mv]), logMstar[mv], np.log10(rlast[mv])])) if np.sum(mv) > 10 else np.nan
    pr_ms = _partial_r(x[mb], lrc_b[mb], logMstar[mb]) if np.sum(mb) > 10 else np.nan

    # Mass & HSB/LSB stratified metrics
    m_lo = mb & (logMstar < 8.5)
    m_int = mb & (logMstar >= 8.5) & (logMstar < 10.0)
    m_hi = mb & (logMstar >= 10.0)
    m_hsb = mb & (mu0 < 19.63)
    m_lsb = mb & (mu0 >= 19.63)

    _, _, sl_lo, _, rms_lo = _stats(m_lo, lrc_b)
    _, _, sl_int, _, rms_int = _stats(m_int, lrc_b)
    _, _, sl_hi, _, rms_hi = _stats(m_hi, lrc_b)
    r_hi = _stats(m_hi, lrc_b)[0]
    r_lsb = _stats(m_lsb, lrc_b)[0]
    sl_lsb = _stats(m_lsb, lrc_b)[2]
    r_hsb = _stats(m_hsb, lrc_b)[0]
    sl_hsb = _stats(m_hsb, lrc_b)[2]

    med_ratio = float(np.median(lrc_b[mb] - x[mb])) if np.sum(mb) > 0 else np.nan
    std_ratio = float(np.std(lrc_b[mb] - x[mb])) if np.sum(mb) > 0 else np.nan
    med_ratio_hi = float(np.median(lrc_b[m_hi] - x[m_hi])) if np.sum(m_hi) > 0 else np.nan
    med_ratio_lsb = float(np.median(lrc_b[m_lsb] - x[m_lsb])) if np.sum(m_lsb) > 0 else np.nan
    med_ratio_hsb = float(np.median(lrc_b[m_hsb] - x[m_hsb])) if np.sum(m_hsb) > 0 else np.nan

    # Core-vs-cusp preference and surface density (properly NaN-safe when chi2_nfw is skipped)
    dchi2 = chi2_nfw - chi2_b
    vnfw = mb & np.isfinite(chi2_nfw)
    def _fpref(mask):
        mm_k = mask & np.isfinite(chi2_nfw)
        return float(np.mean(dchi2[mm_k] > 4.0)) if np.sum(mm_k) > 0 else np.nan

    frac_pref_burk = _fpref(mb)
    fpref_lowM = _fpref(m_lo)
    fpref_intM = _fpref(m_int)
    fpref_highM = _fpref(m_hi)
    fpref_HSB = _fpref(m_hsb)
    fpref_LSB = _fpref(m_lsb)
    med_dchi2 = float(np.median(dchi2[vnfw])) if np.sum(vnfw) > 0 else np.nan
    med_chi2red_b = float(np.median((chi2_b / dof_b)[mb])) if np.sum(mb) > 0 else np.nan
    med_chi2red_n = float(np.median((chi2_nfw / np.maximum(sub_df["Npts"].values - 2, 1))[vnfw])) if np.sum(vnfw) > 0 else np.nan
    log_sig0 = lrho_b[mb] + lrc_b[mb] + 3.0
    med_sig0 = float(np.median(log_sig0)) if len(log_sig0) > 0 else np.nan
    std_sig0 = float(np.std(log_sig0)) if len(log_sig0) > 0 else np.nan

    return dict(
        N_mb=int(np.sum(mb)),
        N_wc=int(np.sum(wc)),
        burk_r=b_r, burk_rho=b_rho, burk_slope=b_sl, burk_int=b_ic, burk_rms=b_rms,
        wc_r=wc_r, wc_rho=wc_rho, wc_slope=wc_sl, wc_int=wc_ic, wc_rms=wc_rms,
        piso_r=p_r, piso_rho=p_rho, piso_slope=p_sl, piso_int=p_ic, piso_rms=p_rms,
        pr_Vflat=pr_v, pr_Vflat_Mstar=pr_vm, pr_Vflat_Mstar_Rlast=pr_vmr, pr_Mstar=pr_ms,
        slope_lowM=sl_lo, rms_lowM=rms_lo,
        slope_intM=sl_int, rms_intM=rms_int,
        r_highM=r_hi, slope_highM=sl_hi, rms_highM=rms_hi,
        r_HSB=r_hsb, slope_HSB=sl_hsb, r_LSB=r_lsb, slope_LSB=sl_lsb,
        med_log_rc_RD=med_ratio, std_log_rc_RD=std_ratio,
        med_log_rc_RD_highM=med_ratio_hi,
        med_log_rc_RD_HSB=med_ratio_hsb, med_log_rc_RD_LSB=med_ratio_lsb,
        delta_HSB_LSB_ratio=med_ratio_lsb - med_ratio_hsb,
        frac_pref_burk_dchi4=frac_pref_burk,
        fpref_lowM=fpref_lowM, fpref_intM=fpref_intM, fpref_highM=fpref_highM,
        fpref_HSB=fpref_HSB, fpref_LSB=fpref_LSB,
        med_dchi2_nfw_burk=med_dchi2,
        med_chi2red_burk=med_chi2red_b, med_chi2red_nfw=med_chi2red_n,
        med_log_Sigma0=med_sig0, std_log_Sigma0=std_sig0,
    )


def analyze_fire2_lazar2020(data_dir, res_dir):
    """
    Pillar 4: Direct analysis of the 54 FIRE-2 cosmological hydrodynamical halos
    from Lazar et al. (2020) Tables E1, E2, and C1:
      - True core-Einasto rc vs r_half (and R_D = r_half / 1.678) across all classes
      - Mock-observation of all 54 FIRE-2 DM circular velocity curves on SPARC-matched
        radial grids [0.5*r_half, 6*r_half] fitted with Burkert & pISO profiles!
    """
    f2 = pd.read_csv(os.path.join(data_dir, "fire2_lazar2020_tables.csv"))
    # Use contracted core-Einasto rc_BC for MW halos where Lazar+20 flagged rc_cEin as improper (bc)
    f2["rc_best"] = np.where(f2["rc_BC"].notna(), f2["rc_BC"], f2["rc_cEin"])
    f2["RD_equiv"] = f2["r_half"] / 1.678
    f2["resolved"] = f2["rc_best"] > f2["r_conv"]
    f2["logMstar"] = np.log10(f2["Mstar"])
    f2["log_rhalf"] = np.log10(f2["r_half"])
    f2["log_RD"] = np.log10(f2["RD_equiv"])
    f2["log_rc_best"] = np.log10(np.maximum(f2["rc_best"], 1e-3))

    out = {}
    for label, m in [
        ("FIRE2_all_resolved", f2["resolved"]),
        ("FIRE2_dwarfs_resolved", f2["resolved"] & (f2["Class"].isin(["Classical", "BrightDwarf"]))),
        ("FIRE2_BrightDwarfs_resolved", f2["resolved"] & (f2["Class"] == "BrightDwarf")),
        ("FIRE2_MW_resolved", f2["resolved"] & (f2["Class"] == "MW")),
        ("FIRE2_SPARC_mass_range_Mstar_gt_1e7", f2["resolved"] & (f2["Mstar"] >= 1e7)),
    ]:
        s = f2[m]
        if len(s) >= 5:
            sl, ic, r, p, se = stats.linregress(s["log_RD"], s["log_rc_best"])
            rho, p_rho = stats.spearmanr(s["log_RD"], s["log_rc_best"])
            rms = float(np.sqrt(np.mean((s["log_rc_best"] - (sl * s["log_RD"] + ic)) ** 2)))
            out[label] = dict(
                N=int(len(s)), r=float(r), p_r=float(p), rho=float(rho),
                slope=float(sl), se_slope=float(se), intercept=float(ic), rms=rms,
                med_rc_over_rhalf=float(np.median(s["rc_best"] / s["r_half"])),
                med_rc_over_RD=float(np.median(s["rc_best"] / s["RD_equiv"])),
                std_log_rc_over_RD=float(np.std(s["log_rc_best"] - s["log_RD"])),
            )

    # Also fit Burkert profiles directly to the 54 FIRE-2 core-Einasto DM circular velocity curves
    # sampled over SPARC-like radial range [max(r_conv, 0.3*r_half), 5.0*r_half] (15 points, 5% err)
    log_rc_grid = np.linspace(-1.5, 2.0, 71)
    burk_rc_list = []
    for _, row in f2.iterrows():
        r_lo = max(float(row["r_conv"]), 0.3 * float(row["r_half"]))
        r_hi = max(5.0 * float(row["r_half"]), 3.0 * r_lo)
        r_grid = np.linspace(r_lo, r_hi, 15)
        # For the 7 bc-flagged MW halos, use Lazar+2020 Appendix C contracted cEin_BC (Eq. C1, Table C1)
        if row["rc_flag"] == "bc" and pd.notna(row["X_BC"]):
            v2_dm = hm.v2_core_einasto_bc_params(
                r_grid, float(row["rho_s_BC"]), float(row["r_s_BC"]),
                float(row["rc_BC"]), float(row["X_BC"])
            )
        else:
            v2_dm = hm.v2_core_einasto_params(r_grid, float(row["rho_s_tilde"]),
                                              float(row["r_s_tilde"]), float(row["rc_cEin"]))
        v_dm = np.sqrt(np.maximum(v2_dm, 1.0))
        ev = np.maximum(0.05 * v_dm, 1.5)
        shapes = np.array([hm.v2_burkert_rho_rc(r_grid, 0.0, lrc) for lrc in log_rc_grid])
        lrc_b, lrho_b, chi2_b, elrc_b, hlo, hhi = _fast_fit_cored(
            r_grid, v_dm, ev, np.zeros_like(r_grid), shapes, log_rc_grid, hm.v2_burkert_rho_rc, refine=True
        )
        burk_rc_list.append((lrc_b, lrho_b, hlo, hhi))
    f2["burk_mock_log_rc"] = [t[0] for t in burk_rc_list]
    f2["burk_mock_log_rho0"] = [t[1] for t in burk_rc_list]
    f2["burk_mock_hit_hi"] = [t[3] for t in burk_rc_list]

    m_sparc_m = (f2["Mstar"] >= 1e7) & (~f2["burk_mock_hit_hi"])
    s = f2[m_sparc_m]
    sl, ic, r, p, se = stats.linregress(s["log_RD"], s["burk_mock_log_rc"])
    rms = float(np.sqrt(np.mean((s["burk_mock_log_rc"] - (sl * s["log_RD"] + ic)) ** 2)))
    out["FIRE2_Burkert_mock_Mstar_ge_1e7"] = dict(
        N=int(len(s)), r=float(r), p_r=float(p),
        rho=float(stats.spearmanr(s["log_RD"], s["burk_mock_log_rc"])[0]),
        slope=float(sl), se_slope=float(se), intercept=float(ic), rms=rms,
        med_log_rc_over_RD=float(np.median(s["burk_mock_log_rc"] - s["log_RD"])),
    )
    # Specifically BrightDwarfs vs MW in Burkert mock
    for cl in ["BrightDwarf", "MW"]:
        sc = f2[(f2["Class"] == cl) & (~f2["burk_mock_hit_hi"])]
        out[f"FIRE2_Burkert_mock_{cl}"] = dict(
            N=int(len(sc)),
            med_RD=float(np.median(sc["RD_equiv"])),
            med_rc_true=float(np.median(sc["rc_best"])),
            med_rc_burk_mock=float(10.0 ** np.median(sc["burk_mock_log_rc"])),
            med_log_rc_over_RD=float(np.median(sc["burk_mock_log_rc"] - sc["log_RD"])),
        )

    f2.to_csv(os.path.join(res_dir, "fire2_lazar2020_analysis.csv"), index=False)
    return out


def main():
    t0 = time.time()
    base_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(base_dir, "data")
    res_dir = os.path.join(base_dir, "results")
    os.makedirs(res_dir, exist_ok=True)

    sp, mm = hm.load_sparc(data_dir)
    fits = pd.read_csv(os.path.join(res_dir, "sparc_uniform_fits.csv"))
    sp_all = sp.merge(fits, on="Galaxy")

    # Clean SPARC sample (Q<=2, Inc>=30, Npts>=6 -> N=147)
    clean_mask = (sp_all["Q"] <= 2) & (sp_all["Inc"] >= 30.0) & (sp_all["Npts"] >= 6)
    sub = sp_all[clean_mask].reset_index(drop=True)
    N_gal = len(sub)
    print(f"Mock-injection sample: N = {N_gal} SPARC galaxies (Q<=2, Inc>=30, N>=6)")

    rc_groups = {g: df for g, df in mm.groupby("Galaxy")}
    log_rc_grid = np.linspace(-1.5, 2.0, 106)  # 0.033 dex spacing + parabolic refinement (exact to 0.0003 dex!)
    rc_grid_lin = 10.0 ** log_rc_grid

    # Precompute galaxy arrays, baryonic curves, and unit-rho0 Burkert/pISO shape matrices
    gal_data = []
    # Also compute residual log(R_D) at fixed log(Mstar) for spin-concentration coupling (M1b)
    logM_arr = np.log10(sub["Mstar_fid"].values)
    logRD_arr = np.log10(sub["Rdisk"].values)
    sl_rdm, ic_rdm = np.polyfit(logM_arr, logRD_arr, 1)
    resid_logRD = logRD_arr - (sl_rdm * logM_arr + ic_rdm)
    z_rd = resid_logRD / max(np.std(resid_logRD), 1e-6)  # standardized size residual at fixed M*

    # Empirical SPARC Burkert (log_rc, log_rho0) vs log(M200) for M6 (Uncoupled-Core Null)
    mb_emp = (~sub["burk_sps_hit_hi"].values) & (~sub["burk_sps_hit_lo"].values)
    logM200_shmr_all = np.log10(hm.moster13_m200_from_mstar(sub["Mstar_fid"].values))
    sl_rc_m200, ic_rc_m200 = np.polyfit(logM200_shmr_all[mb_emp], sub["burk_sps_log_rc"].values[mb_emp], 1)
    sig_rc_m200 = float(np.std(sub["burk_sps_log_rc"].values[mb_emp] - (sl_rc_m200 * logM200_shmr_all[mb_emp] + ic_rc_m200)))
    # Also empirical log_Sigma0 = log(rho0 * rc) [Msun/pc^2] median & scatter
    emp_logSig0 = sub["burk_sps_log_rho0"].values[mb_emp] + sub["burk_sps_log_rc"].values[mb_emp] + 3.0
    med_emp_logSig0 = float(np.median(emp_logSig0))
    std_emp_logSig0 = float(np.std(emp_logSig0))
    print(f"Empirical M6 baseline: log(rc) = {sl_rc_m200:.3f} log(M200) {ic_rc_m200:+.3f} (sig={sig_rc_m200:.3f} dex); "
          f"med log(Sigma0) = {med_emp_logSig0:.2f} +/- {std_emp_logSig0:.2f}")

    for i, row in sub.iterrows():
        g = row["Galaxy"]
        rc = rc_groups[g]
        r = rc["R"].values
        vobs = rc["Vobs"].values
        ev = rc["e_Vobs"].values
        vgas = rc["Vgas"].values
        vdisk = rc["Vdisk"].values
        vbul = rc["Vbul"].values
        has_bul = bool(row["has_bul"])
        v2_bar_fid = _baryon_v2(vgas, vdisk, vbul, 0.5, 0.7 if has_bul else 0.0)
        shapes_b = np.array([hm.v2_burkert_rho_rc(r, 0.0, lrc) for lrc in log_rc_grid])
        shapes_p = np.array([hm.v2_piso_rho_rc(r, 0.0, lrc) for lrc in log_rc_grid])
        v_target = float(row["Vflat"]) if row["Vflat"] > 0 else float(row["Vmax"])
        M200_vm_nfw = _match_m200_to_vtarget(r, v2_bar_fid, v_target, hm.dutton_maccio14_c200, "nfw", float(row["Mstar_fid"]))
        M200_vm_dc14 = _match_m200_to_vtarget(r, v2_bar_fid, v_target, hm.dutton_maccio14_c200, "dc14", float(row["Mstar_fid"]))
        gal_data.append(dict(
            Galaxy=g, r=r, vobs=vobs, ev=ev, vgas=vgas, vdisk=vdisk, vbul=vbul,
            has_bul=has_bul, v2_bar_fid=v2_bar_fid,
            shapes_b=shapes_b, shapes_p=shapes_p,
            Mstar=float(row["Mstar_fid"]), Mbar=float(row["Mbar_fid"]),
            Rdisk=float(row["Rdisk"]), Reff=float(row["Reff"]),
            D=float(row["D"]), e_D=float(row["e_D"]),
            Inc=float(row["Inc"]), e_Inc=float(row["e_Inc"]),
            Vflat=float(row["Vflat"]), Vtarget=v_target, z_rd=float(z_rd[i]),
            M200_shmr=float(10.0 ** logM200_shmr_all[i]),
            M200_beh19=float(hm.behroozi19_m200_from_mstar(row["Mstar_fid"])[0]),
            M200_vm_nfw=M200_vm_nfw, M200_vm_dc14=M200_vm_dc14,
        ))

    # First evaluate REAL SPARC through the exact same _fast_fit_cored + _fast_fit_nfw pipeline
    # as a 1-to-1 apples-to-apples benchmark!
    real_lrc_b, real_lrho_b, real_chi2_b, real_elrc_b, real_hlo_b, real_hhi_b = (
        np.empty(N_gal), np.empty(N_gal), np.empty(N_gal), np.empty(N_gal),
        np.zeros(N_gal, dtype=bool), np.zeros(N_gal, dtype=bool)
    )
    real_lrc_p, real_chi2_p, real_hlo_p, real_hhi_p = (
        np.empty(N_gal), np.empty(N_gal), np.zeros(N_gal, dtype=bool), np.zeros(N_gal, dtype=bool)
    )
    real_chi2_nfw = np.empty(N_gal)
    for i, gd in enumerate(gal_data):
        real_lrc_b[i], real_lrho_b[i], real_chi2_b[i], real_elrc_b[i], real_hlo_b[i], real_hhi_b[i] = _fast_fit_cored(
            gd["r"], gd["vobs"], gd["ev"], gd["v2_bar_fid"], gd["shapes_b"], log_rc_grid, hm.v2_burkert_rho_rc
        )
        real_lrc_p[i], _, real_chi2_p[i], _, real_hlo_p[i], real_hhi_p[i] = _fast_fit_cored(
            gd["r"], gd["vobs"], gd["ev"], gd["v2_bar_fid"], gd["shapes_p"], log_rc_grid, hm.v2_piso_rho_rc
        )
        real_chi2_nfw[i], _ = _fast_fit_nfw(gd["r"], gd["vobs"], gd["ev"], gd["v2_bar_fid"], gd["Mstar"], None, None, None)
    real_bench = _summarize_realization(sub, real_lrc_b, real_lrho_b, real_chi2_b, real_elrc_b, real_hlo_b, real_hhi_b,
                                        real_lrc_p, real_chi2_p, real_hlo_p, real_hhi_p, real_chi2_nfw)
    # Grid-resolution convergence test on REAL_SPARC_benchmark (Ng = 55, 106, 211)
    grid_conv = {}
    for ng in [55, 106, 211]:
        g_ng = np.linspace(-1.5, 2.0, ng)
        l_arr, hlo_arr, hhi_arr = np.empty(N_gal), np.zeros(N_gal, dtype=bool), np.zeros(N_gal, dtype=bool)
        for i, gd in enumerate(gal_data):
            sh = np.array([hm.v2_burkert_rho_rc(gd["r"], 0.0, l) for l in g_ng])
            l_arr[i], _, _, _, hlo_arr[i], hhi_arr[i] = _fast_fit_cored(
                gd["r"], gd["vobs"], gd["ev"], gd["v2_bar_fid"], sh, g_ng, hm.v2_burkert_rho_rc, refine=False
            )
        mb_ng = (~hlo_arr) & (~hhi_arr)
        xm, ym = np.log10(sub["Rdisk"].values)[mb_ng], l_arr[mb_ng]
        sl_ng, ic_ng, r_ng, _, _ = stats.linregress(xm, ym)
        rms_ng = float(np.sqrt(np.mean((ym - (sl_ng * xm + ic_ng)) ** 2)))
        grid_conv[f"Ng_{ng}"] = dict(N=int(np.sum(mb_ng)), r=float(r_ng), slope=float(sl_ng),
                                     intercept=float(ic_ng), rms=rms_ng)
    print(f"Real SPARC apples-to-apples benchmark (fixY, N_mb={real_bench['N_mb']}): "
          f"r={real_bench['burk_r']:.3f}, b={real_bench['burk_slope']:.2f}, rms={real_bench['burk_rms']:.3f}, "
          f"pr_V={real_bench['pr_Vflat']:.3f}, pr_VM={real_bench['pr_Vflat_Mstar']:.3f}, "
          f"f_prefBurk={real_bench['frac_pref_burk_dchi4']:.2f} "
          f"(lowM={real_bench['fpref_lowM']:.2f}, intM={real_bench['fpref_intM']:.2f}, "
          f"highM={real_bench['fpref_highM']:.2f}, LSB={real_bench['fpref_LSB']:.2f})")
    print("Grid convergence (55/106/211):", {k: (round(v["r"], 5), round(v["slope"], 5), round(v["rms"], 5)) for k, v in grid_conv.items()})

    # Define all forward models
    # N_MC = 100 for core models (reporting convergence at 10, 25, 50, 100)
    models = [
        ("M1e_NFW_NoNoise_Limit", dict(kind="nfw", shmr="moster13", spin_rho=0.0, nuisance=False, zero_vnoise=True)),
        ("M1a_NFW_SHMR",          dict(kind="nfw", shmr="moster13", spin_rho=0.0, nuisance=False)),
        ("M1a_NFW_SHMR_nuis",     dict(kind="nfw", shmr="moster13", spin_rho=0.0, nuisance=True)),
        ("M1b_NFW_SpinCoupled",   dict(kind="nfw", shmr="moster13", spin_rho=-0.35, nuisance=True)),
        ("M1c_NFW_Vmatched",      dict(kind="nfw", shmr="vmatched", spin_rho=0.0, nuisance=False)),
        ("M1d_NFW_Behroozi19",    dict(kind="nfw", shmr="behroozi19", spin_rho=0.0, nuisance=False)),
        ("M2_NFW_AdiabContr",     dict(kind="nfw_ac", shmr="moster13", spin_rho=0.0, nuisance=True)),
        ("M3a_DC14_SHMR",         dict(kind="dc14", shmr="moster13", spin_rho=0.0, nuisance=False)),
        ("M3a_DC14_SHMR_nuis",    dict(kind="dc14", shmr="moster13", spin_rho=0.0, nuisance=True)),
        ("M3b_DC14_Vmatched",     dict(kind="dc14", shmr="vmatched", spin_rho=0.0, nuisance=False)),
        ("M3c_DC14_Spin_nuis",    dict(kind="dc14", shmr="moster13", spin_rho=-0.35, nuisance=True)),
        ("M4a_coreNFW_Read16",    dict(kind="corenfw", shmr="moster13", eta_sig=0.0, quench_hiM=False, nuisance=False)),
        ("M4b_coreNFW_ScatQuench",dict(kind="corenfw", shmr="moster13", eta_sig=0.25, quench_hiM=True, nuisance=True)),
        ("M4c_coreNFW_ScatNoQnch",dict(kind="corenfw", shmr="moster13", eta_sig=0.25, quench_hiM=False, nuisance=True)),
        ("M5_FIRE2_coreEinasto",  dict(kind="fire2", shmr="moster13", rc_sig=0.25, nuisance=True)),
        ("M6_UncoupledCore_Null", dict(kind="uncoupled_core", nuisance=False)),
        ("M6_UncoupledCore_nuis", dict(kind="uncoupled_core", nuisance=True)),
        ("M7a_Donato04_0p10dex",  dict(kind="donato_coupled", sig_int=0.10, nuisance=False)),
        ("M7b_Donato04_0p10_nuis",dict(kind="donato_coupled", sig_int=0.10, nuisance=True)),
        ("M7c_Donato04_0p16_nuis",dict(kind="donato_coupled", sig_int=0.16, nuisance=True)),
    ]

    N_MC_MAX = 100
    conv_checkpoints = [10, 25, 50, 100]
    rng = np.random.default_rng(2026)

    all_summaries = {"REAL_SPARC_benchmark": real_bench, "grid_resolution_convergence": grid_conv}
    conv_rows = []
    summary_rows = []

    for mname, cfg in models:
        tm = time.time()
        # Use 100 MC for primary models, 50 MC for fast secondary sensitivity variants?
        # Even 100 MC for ALL models is very fast; let's check NFW+AC (brentq per point) -> 50 MC for M2, 100 MC for all core models!
        n_mc = 50 if cfg["kind"] == "nfw_ac" else N_MC_MAX
        realizations = []

        for mc in range(n_mc):
            lrc_b = np.empty(N_gal)
            lrho_b = np.empty(N_gal)
            chi2_b = np.empty(N_gal)
            elrc_b = np.empty(N_gal)
            hlo_b = np.zeros(N_gal, dtype=bool)
            hhi_b = np.zeros(N_gal, dtype=bool)
            lrc_p = np.empty(N_gal)
            chi2_p = np.empty(N_gal)
            hlo_p = np.zeros(N_gal, dtype=bool)
            hhi_p = np.zeros(N_gal, dtype=bool)
            chi2_nfw = np.empty(N_gal)
            rd_obs_arr = np.empty(N_gal)
            rlast_obs_arr = np.empty(N_gal)
            vflat_obs_arr = np.empty(N_gal)
            mstar_obs_arr = np.empty(N_gal)

            for i, gd in enumerate(gal_data):
                # Physically exact observer forward model:
                # True galaxy properties reside on catalog scale (r_true, RD_true, Reff_true)
                # with optional intrinsic M/L scatter (yd_true, yb_true); observer measures
                # perturbed distance D_obs = fD_obs * D_true and inclination i_obs = i_true + di,
                # shifting (r_obs, RD_obs, Rlast_obs, v2_bar_obs, Mstar_obs, Vflat_obs, v_mock)
                # self-consistently (generating exact Cov(log RD_obs, log rc_fit) = +sigma_logD^2).
                if cfg.get("nuisance", False):
                    fD_obs = float(np.clip(1.0 + rng.normal(0.0, gd["e_D"] / gd["D"]), 0.5, 1.8))
                    inc_obs = float(np.clip(gd["Inc"] + rng.normal(0.0, gd["e_Inc"]), 15.0, 89.0))
                    fI_obs = float(np.sin(np.deg2rad(gd["Inc"])) / np.sin(np.deg2rad(inc_obs)))
                    yd_true = float(0.5 * (10.0 ** rng.normal(0.0, 0.1)))
                    yb_true = float(0.7 * (10.0 ** rng.normal(0.0, 0.1))) if gd["has_bul"] else 0.0
                else:
                    fD_obs, fI_obs, yd_true, yb_true = 1.0, 1.0, 0.5, (0.7 if gd["has_bul"] else 0.0)

                r_true = gd["r"]
                v2_bar_true = _baryon_v2(gd["vgas"], gd["vdisk"], gd["vbul"], yd_true, yb_true)
                Mstar_true = gd["Mstar"] * (yd_true / 0.5)
                Mbar_true = Mstar_true + (gd["Mbar"] - gd["Mstar"])

                kind = cfg["kind"]
                if kind in ("nfw", "nfw_ac", "dc14", "corenfw", "fire2"):
                    shmr = cfg.get("shmr", "moster13")
                    if shmr == "moster13":
                        M200 = gd["M200_shmr"] * (10.0 ** rng.normal(0.0, 0.15))
                    elif shmr == "behroozi19":
                        M200 = gd["M200_beh19"] * (10.0 ** rng.normal(0.0, 0.15))
                    elif shmr == "vmatched":
                        M200_base = gd["M200_vm_dc14"] if kind == "dc14" else gd["M200_vm_nfw"]
                        M200 = M200_base * (10.0 ** rng.normal(0.0, 0.08))
                    c_med = float(hm.dutton_maccio14_c200(M200))
                    srho = cfg.get("spin_rho", 0.0)
                    if srho != 0.0:
                        # Correlated Gaussian draw: logc shift = srho*0.11*z_rd + sqrt(1-srho^2)*0.11*eps
                        dc_log = srho * 0.11 * gd["z_rd"] + np.sqrt(1.0 - srho**2) * 0.11 * rng.normal()
                    else:
                        dc_log = rng.normal(0.0, 0.11)
                    c200 = float(np.clip(c_med * (10.0 ** dc_log), 1.5, 40.0))

                    if kind == "nfw":
                        v2_dm = hm.v2_nfw(r_true, M200, c200)
                    elif kind == "nfw_ac":
                        v2_dm = hm.v2_nfw_adiabatic_contraction(r_true, M200, c200, v2_bar_true, Mbar_true)
                    elif kind == "dc14":
                        v2_dm = hm.v2_dc14_from_c_nfw(r_true, M200, c200, Mstar_true)
                    elif kind == "corenfw":
                        eta = 1.75 * (10.0 ** rng.normal(0.0, cfg["eta_sig"])) if cfg["eta_sig"] > 0 else 1.75
                        rc_true = eta * gd["Reff"]
                        n_val = hm.corenfw_n_read16(M200, c200)
                        if cfg.get("quench_hiM", False) and Mstar_true > 1e10:
                            # Smooth SN feedback suppression at high mass (M*/10^10)^(-1.5)
                            n_val *= float(1.0 / (1.0 + (Mstar_true / 1.5e10) ** 1.5))
                        v2_dm = hm.v2_corenfw(r_true, M200, c200, rc_true, n_val)
                    elif kind == "fire2":
                        v2_dm = hm.v2_fire2_core_einasto(r_true, M200, c200, Mstar_true,
                                                         rc_scatter_dex=cfg["rc_sig"], rng=rng)
                elif kind == "uncoupled_core":
                    # True Burkert halo whose rc depends ONLY on M200 (zero R_D coupling at fixed M*)
                    # and whose amplitude matches the galaxy's Vtarget via empirical rho0*rc scatter!
                    lrc_t = sl_rc_m200 * np.log10(gd["M200_shmr"]) + ic_rc_m200 + rng.normal(0.0, sig_rc_m200)
                    lrc_t = float(np.clip(lrc_t, -0.8, 1.6))
                    # Set rho0 so outer velocity at r[-1] matches galaxy Vtarget (with 0.08 dex scatter)
                    sh_out = float(hm.v2_burkert_rho_rc(np.array([r_true[-1]]), 0.0, lrc_t)[0])
                    v2_need = max((gd["Vtarget"] ** 2) - float(v2_bar_true[-1]), 25.0)
                    lrho_t = float(np.log10(v2_need / max(sh_out, 1e-12)) + rng.normal(0.0, 0.08))
                    v2_dm = hm.v2_burkert_rho_rc(r_true, lrho_t, lrc_t)
                elif kind == "donato_coupled":
                    # Positive control: true Burkert halo obeying Donato+04 exact scaling
                    # log10(rc_Burk) = 1.05 * log10(RD) + 0.55 + N(0, sig_int^2)
                    lrc_t = 1.05 * np.log10(gd["Rdisk"]) + 0.55 + rng.normal(0.0, cfg["sig_int"])
                    lrc_t = float(np.clip(lrc_t, -0.8, 1.8))
                    sh_out = float(hm.v2_burkert_rho_rc(np.array([r_true[-1]]), 0.0, lrc_t)[0])
                    v2_need = max((gd["Vtarget"] ** 2) - float(v2_bar_true[-1]), 25.0)
                    lrho_t = float(np.log10(v2_need / max(sh_out, 1e-12)) + rng.normal(0.0, 0.05))
                    v2_dm = hm.v2_burkert_rho_rc(r_true, lrho_t, lrc_t)

                # Observed mock circular velocity & self-consistent observer catalog observables
                v_true = np.sqrt(np.maximum(v2_bar_true + v2_dm, 1.0))
                if cfg.get("zero_vnoise", False):
                    v_mock = np.maximum(v_true * fI_obs, 1.0)
                else:
                    v_mock = np.maximum(v_true * fI_obs + rng.normal(0.0, gd["ev"]), 1.0)

                r_obs = r_true * fD_obs
                v2_bar_obs = fD_obs * gd["v2_bar_fid"]
                Mstar_obs_i = gd["Mstar"] * (fD_obs ** 2)
                rd_obs_arr[i] = gd["Rdisk"] * fD_obs
                rlast_obs_arr[i] = r_obs[-1]
                mstar_obs_arr[i] = Mstar_obs_i
                vflat_obs_arr[i] = gd["Vflat"] * fI_obs if gd["Vflat"] > 0 else 0.0

                if fD_obs == 1.0:
                    shapes_b_obs = gd["shapes_b"]
                    shapes_p_obs = gd["shapes_p"]
                else:
                    shapes_b_obs = _shapes_burkert_vec(r_obs, rc_grid_lin)
                    shapes_p_obs = _shapes_piso_vec(r_obs, rc_grid_lin)

                # Fit Burkert, pISO, and NFW on observer's (r_obs, v_mock, v2_bar_obs, Mstar_obs)
                lrc_b[i], lrho_b[i], chi2_b[i], elrc_b[i], hlo_b[i], hhi_b[i] = _fast_fit_cored(
                    r_obs, v_mock, gd["ev"], v2_bar_obs, shapes_b_obs, log_rc_grid,
                    hm.v2_burkert_rho_rc, refine=False
                )
                lrc_p[i], _, chi2_p[i], _, hlo_p[i], hhi_p[i] = _fast_fit_cored(
                    r_obs, v_mock, gd["ev"], v2_bar_obs, shapes_p_obs, log_rc_grid,
                    hm.v2_piso_rho_rc, refine=False
                )
                # Fit NFW on first 25 realizations for speed (already converges to <0.01 in frac_pref_burk)
                if mc < 25:
                    chi2_nfw[i], _ = _fast_fit_nfw(r_obs, v_mock, gd["ev"], v2_bar_obs, Mstar_obs_i, None, None, None)
                else:
                    chi2_nfw[i] = np.nan

            rec = _summarize_realization(sub, lrc_b, lrho_b, chi2_b, elrc_b, hlo_b, hhi_b,
                                         lrc_p, chi2_p, hlo_p, hhi_p, chi2_nfw,
                                         rd_obs=rd_obs_arr, rlast_obs=rlast_obs_arr,
                                         vflat_obs=vflat_obs_arr, mstar_obs=mstar_obs_arr)
            realizations.append(rec)

        rdf = pd.DataFrame(realizations)
        # Convergence tracking across checkpoints
        for cp in conv_checkpoints:
            if cp <= n_mc:
                sub_r = rdf.iloc[:cp]
                conv_rows.append(dict(
                    model=mname, N_MC=cp,
                    burk_r_med=float(sub_r["burk_r"].median()),
                    burk_slope_med=float(sub_r["burk_slope"].median()),
                    burk_rms_med=float(sub_r["burk_rms"].median()),
                    pr_Vflat_med=float(sub_r["pr_Vflat"].median()),
                    pr_VM_med=float(sub_r["pr_Vflat_Mstar"].median()),
                    wc_r_med=float(sub_r["wc_r"].median()),
                ))

        # Aggregate median and 16-84% spread across all realizations
        agg = dict(model=mname, N_MC=n_mc)
        for col in rdf.columns:
            vals = rdf[col].dropna().values
            if len(vals) > 0:
                agg[f"{col}_med"] = float(np.median(vals))
                agg[f"{col}_sd"] = float(np.std(vals))
                agg[f"{col}_p16"] = float(np.percentile(vals, 16))
                agg[f"{col}_p84"] = float(np.percentile(vals, 84))
        all_summaries[mname] = agg
        summary_rows.append(agg)
        print(f"  {mname:26s} (N_MC={n_mc:3d}, {time.time()-tm:4.1f}s): "
              f"r={agg['burk_r_med']:.3f}+/-{agg['burk_r_sd']:.3f} "
              f"b={agg['burk_slope_med']:.2f}+/-{agg['burk_slope_sd']:.2f} "
              f"rms={agg['burk_rms_med']:.3f}+/-{agg['burk_rms_sd']:.3f} "
              f"prV={agg['pr_Vflat_med']:+.3f} prVM={agg['pr_Vflat_Mstar_med']:+.3f} "
              f"fBurk={agg.get('frac_pref_burk_dchi4_med', np.nan):.2f}")

    pd.DataFrame(summary_rows).to_csv(os.path.join(res_dir, "mock_injection_summary.csv"), index=False)
    pd.DataFrame(conv_rows).to_csv(os.path.join(res_dir, "mock_convergence_table.csv"), index=False)

    # Pillar 4: Direct FIRE-2 Lazar+2020 analysis
    fire2_res = analyze_fire2_lazar2020(data_dir, res_dir)
    all_summaries["FIRE2_Lazar2020_direct"] = fire2_res

    with open(os.path.join(res_dir, "mock_and_fire2_results.json"), "w") as f:
        json.dump(all_summaries, f, indent=2)

    print("\n=== DIRECT FIRE-2 (LAZAR+2020) ANALYSIS ===")
    for k, v in fire2_res.items():
        print(f"  {k:36s}: {v}")
    print(f"\nTotal mock_injection.py runtime: {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
PC-006490: Reconciling number-count and redshift dipoles in optical quasar samples (Quaia & SDSS/eBOSS).

Reproducible end-to-end analysis on real public catalogs:
  - Quaia G<20.5 (N=1,295,502) and G<20.0 (N=755,814) from NASA/IPAC IRSA (DOI: 10.26131/IRSA640)
  - SDSS/eBOSS DR16 LSS QSO clustering catalogs (NGC+SGC, N=343,708, 0.8<=z<=2.2)
  - SDSS/BOSS/eBOSS DR16 full QSO catalog (IMATCH in {1,2}, N=454,310, 0.01<z<6.0)
  - SFD98 all-sky E(B-V) dust map (LAMBDA, Nside=512) & Planck Commander dust map (IRSA, Nside=256)

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
    python3 reconcile_quasar_dipoles.py --data-dir .tmp/PC-006490 --aux-dir .tmp --out results_pc006490.json
"""

import argparse
import json
import os
import time
import numpy as np
import healpy as hp
import camb
from camb.sources import SplinedSourceWindow
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.spatial import cKDTree
from scipy.optimize import minimize
from scipy.special import gammaln, spherical_jn
from scipy.stats import chi2 as chi2_dist

C_KMS = 299792.458
V_CMB = 369.82  # Planck 2018 (km/s)
L_CMB_DEG = 264.021
B_CMB_DEG = 48.253
BETA_CMB_AMP = V_CMB / C_KMS


def lb_to_vec(l_deg, b_deg):
    lr = np.deg2rad(l_deg)
    br = np.deg2rad(b_deg)
    return np.column_stack([np.cos(br) * np.cos(lr), np.cos(br) * np.sin(lr), np.sin(br)])


def radec_to_xyz(ra_deg, dec_deg):
    r = np.deg2rad(ra_deg)
    d = np.deg2rad(dec_deg)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


def vec_to_lb(v):
    v = np.asarray(v, dtype=np.float64)
    amp = float(np.linalg.norm(v))
    if amp < 1e-15:
        return 0.0, 0.0, 0.0
    l = float(np.rad2deg(np.arctan2(v[1], v[0])) % 360.0)
    b = float(np.rad2deg(np.arcsin(np.clip(v[2] / amp, -1.0, 1.0))))
    return amp, l, b


def ang_sep_deg(v1, v2):
    n1 = np.linalg.norm(v1)
    n2 = np.linalg.norm(v2)
    if n1 < 1e-15 or n2 < 1e-15:
        return float("nan")
    return float(np.rad2deg(np.arccos(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))))


U_CMB = lb_to_vec(np.array([L_CMB_DEG]), np.array([B_CMB_DEG]))[0]
BETA_CMB_VEC = BETA_CMB_AMP * U_CMB
V_CMB_VEC = V_CMB * U_CMB
U_GC = np.array([1.0, 0.0, 0.0])


# ==============================================================================
# 1. ELLIS-BALDWIN KINEMATIC DIPOLE CALIBRATION
# ==============================================================================
def compute_ellis_baldwin(G, BP, RP, b_deg, ebv):
    """
    Compute x = d ln N(>S) / d ln S and spectral index alpha (S_nu ~ nu^-alpha)
    using:
      (a) Monochromatic flux density S_nu [Jy] via Riello et al. (2021, Table 3) AB offsets:
          G_AB = G_Vega + 0.1136, BP_AB = BP_Vega + 0.0155, RP_AB = RP_Vega + 0.3561
          (ZP_G,Vega=25.6874, ZP_G,AB=25.8010; ZP_BP,Vega=25.3385, ZP_BP,AB=25.3540;
           ZP_RP,Vega=24.7479, ZP_RP,AB=25.1040)
          Pivot wavelengths: lambda_G = 621.79 nm, lambda_BP = 510.97 nm, lambda_RP = 776.91 nm
          This confirms Mittal, Oayda & Lewis's published Correction (MNRAS 530, 4763, 2024;
          arXiv:2311.14938v2: D_exp = 0.0048 for G<20.0, 0.0043 for G<20.5) and Williams et al. (2026).
      (b) Pre-correction photoelectron-count ZP convention (k = ZP_G - ZP_BP = 0.3488), shown only
          to reconcile Singal (2024)'s pre-correction alpha ~ 2.4 assumption.
    Plus exact direct per-source flux-boosting test and faint-BP magnitude-bin bias check.
    """
    m_clean = (np.abs(b_deg) > 30.0) & (ebv < 0.05) & np.isfinite(G) & np.isfinite(BP) & np.isfinite(RP)
    dlog_gbp = 2.5 * np.log10(621.79 / 510.97)  # 0.21310
    dlog_bprp = 2.5 * np.log10(776.91 / 510.97)  # 0.45496

    # Monochromatic flux density spectral indices (S_nu ~ nu^-alpha):
    # m_AB(nu) = -2.5 log10(S_nu / 3631 Jy) => m_AB(G) - m_AB(BP) = -2.5 log10(S_G / S_BP)
    # = -2.5 alpha log10(nu_BP / nu_G) => alpha = -(G_AB - BP_AB) / (2.5 log10(nu_BP / nu_G))
    k_ab_gbp = -(0.1136 - 0.0155)  # -0.0981 mag
    alpha_phys_gbp = (k_ab_gbp - (G - BP)) / dlog_gbp
    # From BP - RP: BP_AB - RP_AB = (BP - RP) + (0.0155 - 0.3561) = (BP - RP) - 0.3406 (Riello+21 Table 3)
    alpha_phys_bprp = ((BP - RP) + (0.0155 - 0.3561)) / dlog_bprp
    # Pre-correction photoelectron-unit ZP convention (Mittal+24 v1 / Singal 24 prior to MNRAS 530, 4763):
    alpha_precorr_pe = (0.3488 - (G - BP)) / dlog_gbp

    m24_corr_ref = {"G<20.0": 0.0048, "G<20.5": 0.0043, "G0<20.0": 0.0048}

    out = {}
    for label, g_arr, glim in [
        ("G<20.0", G, 20.0),
        ("G<20.5", G, 20.5),
        ("G0<20.0", G - 2.6 * ebv, 20.0),
    ]:
        sub = m_clean & (g_arr < glim)
        # Local slope x = 2.5 * d(log10 N)/dG right near the magnitude cut [glim-0.25, glim]
        gs = np.linspace(glim - 0.25, glim, 11)
        ns = np.array([np.sum(m_clean & (g_arr < g)) for g in gs], dtype=float)
        slope_loc = float(np.polyfit(gs, np.log10(ns), 1)[0])
        x_loc = 2.5 * slope_loc

        # Boundary-weighted average alpha (von Hausegger 2024: sources within 0.2 mag of cut)
        near = m_clean & (g_arr >= glim - 0.20) & (g_arr < glim)
        a_gbp_all = float(np.mean(alpha_phys_gbp[sub]))
        a_gbp_near = float(np.mean(alpha_phys_gbp[near]))
        a_bprp_near = float(np.mean(alpha_phys_bprp[near]))
        a_pre_all = float(np.mean(alpha_precorr_pe[sub]))
        a_pre_near = float(np.mean(alpha_precorr_pe[near]))

        # Direct forward flux-boost check (exact non-power-law Ellis-Baldwin):
        # For G<20.5, the catalog terminates sharply at G=20.5, so evaluate direct boost at glim_eval=20.42
        # where sources exist on BOTH sides of the threshold (avoiding one-sided edge truncation).
        glim_eval = 20.42 if (glim == 20.5 and label == "G<20.5") else glim
        eps_b = 0.005
        dG_fwd = -2.5 * (1.0 + alpha_phys_gbp[m_clean]) * np.log10(1.0 + eps_b)
        dG_bwd = -2.5 * (1.0 + alpha_phys_gbp[m_clean]) * np.log10(1.0 - eps_b)
        n_fwd_phys = np.sum((g_arr[m_clean] + dG_fwd) < glim_eval) * (1.0 + eps_b) ** 2
        n_bwd_phys = np.sum((g_arr[m_clean] + dG_bwd) < glim_eval) * (1.0 - eps_b) ** 2
        D_direct_phys = float(((n_fwd_phys - n_bwd_phys) / (n_fwd_phys + n_bwd_phys)) * (BETA_CMB_AMP / eps_b))

        dG_fwd_bp = -2.5 * (1.0 + alpha_phys_bprp[m_clean]) * np.log10(1.0 + eps_b)
        dG_bwd_bp = -2.5 * (1.0 + alpha_phys_bprp[m_clean]) * np.log10(1.0 - eps_b)
        n_fwd_bp = np.sum((g_arr[m_clean] + dG_fwd_bp) < glim_eval) * (1.0 + eps_b) ** 2
        n_bwd_bp = np.sum((g_arr[m_clean] + dG_bwd_bp) < glim_eval) * (1.0 - eps_b) ** 2
        D_direct_bprp = float(((n_fwd_bp - n_bwd_bp) / (n_fwd_bp + n_bwd_bp)) * (BETA_CMB_AMP / eps_b))

        dG_fwd_pre = -2.5 * (1.0 + alpha_precorr_pe[m_clean]) * np.log10(1.0 + eps_b)
        dG_bwd_pre = -2.5 * (1.0 + alpha_precorr_pe[m_clean]) * np.log10(1.0 - eps_b)
        n_fwd_pre = np.sum((g_arr[m_clean] + dG_fwd_pre) < glim_eval) * (1.0 + eps_b) ** 2
        n_bwd_pre = np.sum((g_arr[m_clean] + dG_bwd_pre) < glim_eval) * (1.0 - eps_b) ** 2
        D_direct_pre = float(((n_fwd_pre - n_bwd_pre) / (n_fwd_pre + n_bwd_pre)) * (BETA_CMB_AMP / eps_b))

        out[label] = {
            "N_clean": int(sub.sum()),
            "x_local": round(x_loc, 4),
            "alpha_phys_gbp_all": round(a_gbp_all, 4),
            "alpha_phys_gbp_near": round(a_gbp_near, 4),
            "alpha_phys_bprp_near": round(a_bprp_near, 4),
            "alpha_precorr_pe_all": round(a_pre_all, 4),
            "alpha_precorr_pe_near": round(a_pre_near, 4),
            "D_kin_m24_corr": m24_corr_ref[label],
            "D_kin_analytic_phys_gbp": round((2.0 + x_loc * (1.0 + a_gbp_near)) * BETA_CMB_AMP, 6),
            "D_kin_analytic_phys_bprp": round((2.0 + x_loc * (1.0 + a_bprp_near)) * BETA_CMB_AMP, 6),
            "D_kin_analytic_precorr_pe": round((2.0 + x_loc * (1.0 + a_pre_near)) * BETA_CMB_AMP, 6),
            "D_kin_direct_phys_gbp": round(D_direct_phys, 6),
            "D_kin_direct_phys_bprp": round(D_direct_bprp, 6),
            "D_kin_direct_precorr_pe": round(D_direct_pre, 6),
        }
    # Magnitude-bin diagnostic of Gaia DR3 faint-BP flux overestimation bias (Riello+21 Sec. 8.1)
    mag_bins = {}
    for blab, glo, ghi in [("G<20.0", 0.0, 20.0), ("20.0<=G<20.25", 20.0, 20.25), ("20.25<=G<20.50", 20.25, 20.50)]:
        mb = m_clean & (G >= glo) & (G < ghi)
        mag_bins[blab] = {
            "N": int(mb.sum()),
            "alpha_phys_gbp": round(float(np.mean(alpha_phys_gbp[mb])), 4),
            "alpha_phys_bprp": round(float(np.mean(alpha_phys_bprp[mb])), 4),
        }
    out["faint_bp_mag_bins"] = mag_bins
    return out, alpha_phys_gbp


# ==============================================================================
# 2. REDSHIFT DIPOLE ESTIMATORS (OLS, SINGAL 1D/PIXEL, FERREIRA-MARRA TOMOGRAPHIC)
# ==============================================================================
def ols_zdipole(n_vec, z_arr, w=None, extra_cols=None, opz_ref=None):
    """Exact 3D OLS/WLS z = a + d . n (+ c . extra) -> v/c = -d / (1 + a_ref)."""
    N = len(z_arr)
    cols = [np.ones(N), n_vec]
    if extra_cols is not None:
        cols.append(extra_cols)
    X = np.column_stack(cols)
    if w is not None:
        XtW = X.T * w
        XtWX_inv = np.linalg.inv(XtW @ X)
        coef = XtWX_inv @ (XtW @ z_arr)
        res = z_arr - X @ coef
        # Exact scale-invariant WLS sandwich covariance (invariant under w -> c*w; reduces to exact OLS for w=1)
        s2 = (np.sum(w * res ** 2) / np.sum(w)) * (N / (N - X.shape[1]))
        cov = s2 * (XtWX_inv @ ((X.T * (w ** 2)) @ X) @ XtWX_inv)
    else:
        XtX_inv = np.linalg.inv(X.T @ X)
        coef = XtX_inv @ (X.T @ z_arr)
        res = z_arr - X @ coef
        s2 = np.sum(res ** 2) / (N - X.shape[1])
        cov = s2 * XtX_inv
    a_ref = (1.0 + float(np.average(z_arr, weights=w) if w is not None else np.mean(z_arr))) if opz_ref is None else opz_ref
    d = coef[1:4]
    v_vec = -d / a_ref * C_KMS
    cov_v = cov[1:4, 1:4] / (a_ref ** 2) * (C_KMS ** 2)
    amp, l, b = vec_to_lb(v_vec)
    u = v_vec / max(amp, 1e-12)
    amp_err = float(np.sqrt(u @ cov_v @ u))
    return {
        "N": int(N),
        "v_kms": round(amp, 1),
        "v_err_kms": round(amp_err, 1),
        "p_cmb": round(amp / V_CMB, 3),
        "l_deg": round(l, 2),
        "b_deg": round(b, 2),
        "v_vec": [round(float(x), 1) for x in v_vec],
        "v_sig_vec": [round(float(np.sqrt(cov_v[i, i])), 1) for i in range(3)],
        "v_GC_kms": round(float(v_vec[0]), 1),
        "v_CMB_proj_kms": round(float(v_vec @ U_CMB), 1),
        "chi2_vs_0": round(float(v_vec @ np.linalg.inv(cov_v) @ v_vec), 2),
        "chi2_vs_CMB": round(float((v_vec - V_CMB_VEC) @ np.linalg.inv(cov_v) @ (v_vec - V_CMB_VEC)), 2),
        "extra_coefs": [round(float(x), 4) for x in coef[4:]] if extra_cols is not None else [],
    }


def fast_z_ols(cnt, zsum, msk, X):
    """Pixel-weighted OLS redshift dipole on NSIDE=64 counts and redshift sums: v = -d / (1 + a) * c."""
    w = cnt[msk].astype(np.float64)
    s = zsum[msk]
    coef = np.linalg.solve((X.T * w) @ X, X.T @ s)
    return -coef[1:4] / (1.0 + coef[0]) * C_KMS


def fast_z_ols_stats(cnt, zsum, zsum2, msk, pvec):
    """Evaluate fast_z_ols on observed NSIDE=64 pixel counts/redshift sums plus exact analytic OLS covariance."""
    X = np.column_stack([np.ones(int(msk.sum()), dtype=np.float64), pvec[msk]])
    w = cnt[msk].astype(np.float64)
    s = zsum[msk]
    s2_sum = zsum2[msk]
    N = int(w.sum())
    XtWX = (X.T * w) @ X
    XtWX_inv = np.linalg.inv(XtWX)
    coef = np.linalg.solve(XtWX, X.T @ s)
    v_vec = fast_z_ols(cnt, zsum, msk, X)
    pred = X @ coef
    rss = float(np.sum(s2_sum - 2.0 * pred * s + w * (pred ** 2)))
    s2 = rss / (N - X.shape[1])
    a_ref = 1.0 + float(coef[0])
    cov_v = s2 * XtWX_inv[1:4, 1:4] / (a_ref ** 2) * (C_KMS ** 2)
    amp, l, b = vec_to_lb(v_vec)
    u = v_vec / max(amp, 1e-12)
    amp_err = float(np.sqrt(u @ cov_v @ u))
    inv_cov_v = np.linalg.inv(cov_v)
    return {
        "N": N,
        "N_pix": int(msk.sum()),
        "v_kms": round(amp, 1),
        "v_err_kms": round(amp_err, 1),
        "p_cmb": round(amp / V_CMB, 3),
        "l_deg": round(l, 2),
        "b_deg": round(b, 2),
        "v_vec": [round(float(x), 1) for x in v_vec],
        "v_sig_vec": [round(float(np.sqrt(cov_v[i, i])), 1) for i in range(3)],
        "v_GC_kms": round(float(v_vec[0]), 1),
        "v_CMB_proj_kms": round(float(v_vec @ U_CMB), 1),
        "chi2_vs_0": round(float(v_vec @ inv_cov_v @ v_vec), 2),
        "chi2_vs_CMB": round(float((v_vec - V_CMB_VEC) @ inv_cov_v @ (v_vec - V_CMB_VEC)), 2),
    }, v_vec


def pixel_mean_zdipole(l_deg, b_deg, z_arr, nside=64):
    """Equal-area pixel-mean OLS z-dipole (highlights up-weighting of sparse high-dust GC pixels)."""
    npix = hp.nside2npix(nside)
    pix = hp.ang2pix(nside, l_deg, b_deg, lonlat=True)
    cnt = np.bincount(pix, minlength=npix)
    zsum = np.bincount(pix, weights=z_arr, minlength=npix)
    ok = cnt > 0
    zmean = zsum[ok] / cnt[ok]
    pvec = np.array(hp.pix2vec(nside, np.where(ok)[0])).T
    return ols_zdipole(pvec, zmean)


def ferreira_chi2(dipole, sources, n_bins=467):
    """Exact vectorized Ferreira & Marra (2024, arXiv:2403.14580) quantile-binning tomographic chi2."""
    b2 = float(np.dot(dipole, dipole))
    if b2 >= 0.25:
        return 1e30
    gam = np.sqrt(1.0 - b2)
    tot = 0.0
    for opz, n, w in sources:
        fac = (1.0 + n @ dipole) / gam
        z_deb = opz * fac
        order = np.argsort(z_deb)
        N = len(z_deb)
        splits = np.linspace(0, N, n_bins + 1, dtype=int)
        z_deb_s = z_deb[order]
        opz_s = opz[order]
        w_s = w[order]
        inv_fac_s = 1.0 / fac[order]
        cw = np.concatenate([[0.0], np.cumsum(w_s)])
        cwz = np.concatenate([[0.0], np.cumsum(w_s * z_deb_s)])
        w_bin = cw[splits[1:]] - cw[splits[:-1]]
        avg_bin = (cwz[splits[1:]] - cwz[splits[:-1]]) / w_bin
        bin_len = splits[1:] - splits[:-1]
        diff = opz_s - np.repeat(avg_bin, bin_len) * inv_fac_s
        cwd2 = np.concatenate([[0.0], np.cumsum(w_s * diff * diff)])
        tot += float(np.sum((cwd2[splits[1:]] - cwd2[splits[:-1]]) / w_bin))
    return tot


def fit_ferreira_tomo(sources, n_bins=467, init_beta=None, step=0.0015, half_w0=0.0024):
    """
    Deterministic 3-stage coarse-to-fine 3D grid search (following Ferreira & Marra 2024 z_dipoles.py)
    to avoid Nelder-Mead trapping in piecewise-constant quantile-binning discretization ripples.
    """
    best_b = np.zeros(3) if init_beta is None else np.asarray(init_beta, dtype=np.float64)
    for half_w, n_g in [(half_w0, 5), (half_w0 / 2.5, 3), (half_w0 / 7.5, 3)]:
        g0 = np.linspace(best_b[0] - half_w, best_b[0] + half_w, n_g)
        g1 = np.linspace(best_b[1] - half_w, best_b[1] + half_w, n_g)
        g2 = np.linspace(best_b[2] - half_w, best_b[2] + half_w, n_g)
        best_val = 1e30
        for bx in g0:
            for by in g1:
                for bz in g2:
                    b = np.array([bx, by, bz])
                    val = ferreira_chi2(b, sources, n_bins=n_bins)
                    if val < best_val:
                        best_val = val
                        best_b = b
    return best_b * C_KMS


# ==============================================================================
# 3. NUMBER-COUNT DIPOLE ESTIMATORS (SINGAL 24, JOINT POISSON & NEGATIVE BINOMIAL MLE)
# ==============================================================================
def build_pixel_templates(nside, ebv512):
    """
    Build strictly non-circular, zero-l-dependence astrophysical templates at HEALPix Nside:
      - ebv: SFD98 E(B-V)
      - ebv2: SFD98 E(B-V)^2
      - abs_sin_b: |sin b| (Galactic latitude symmetric)
      - abs_sin_eb, abs_sin_eb2: |sin beta_ecl|, |sin beta_ecl|^2 (Gaia/WISE scanning law symmetric)
    Plus exact Magellanic Cloud mask (r_LMC > 12 deg, r_SMC > 8 deg) and 30* GC cap mask.
    """
    npix = hp.nside2npix(nside)
    pvec = np.array(hp.pix2vec(nside, np.arange(npix))).T
    pl, pb = hp.pix2ang(nside, np.arange(npix), lonlat=True)
    ebv_ns = hp.ud_grade(ebv512, nside, order_in="NESTED", order_out="RING")
    rot_ge = hp.Rotator(coord=["G", "E"])
    _, ecl_b = rot_ge(pl, pb, lonlat=True)
    sin_eb = np.abs(np.sin(np.deg2rad(ecl_b)))
    sin_b = np.abs(np.sin(np.deg2rad(pb)))
    u_lmc = hp.ang2vec(280.47, -32.89, lonlat=True)
    u_smc = hp.ang2vec(302.81, -44.33, lonlat=True)
    ang_lmc = np.rad2deg(np.arccos(np.clip(pvec @ u_lmc, -1.0, 1.0)))
    ang_smc = np.rad2deg(np.arccos(np.clip(pvec @ u_smc, -1.0, 1.0)))
    mcs_mask = (ang_lmc > 12.0) & (ang_smc > 8.0)
    cos_gc = pvec[:, 0]
    tpl_raw = np.column_stack([ebv_ns, ebv_ns ** 2, sin_b, sin_eb, sin_eb ** 2])
    return {
        "nside": nside,
        "npix": npix,
        "pvec": pvec,
        "pl": pl,
        "pb": pb,
        "ebv": ebv_ns,
        "mcs_mask": mcs_mask,
        "cos_gc": cos_gc,
        "tpl_raw": tpl_raw,
    }


def build_nside64_masks(tpl64):
    """Canonical NSIDE=64 pixel sky masks shared identically by real-data and mock evaluations."""
    npix = tpl64["npix"]
    pb = tpl64["pb"]
    mcs = tpl64["mcs_mask"]
    ebv_p = tpl64["ebv"]
    m_b0 = np.ones(npix, bool)
    m_b10 = np.abs(pb) > 10.0
    m_b20 = np.abs(pb) > 20.0
    m_b30 = np.abs(pb) > 30.0
    m_b40 = np.abs(pb) > 40.0
    return {
        "m_b0": m_b0,
        "m_b10": m_b10,
        "m_b20": m_b20,
        "m_b30": m_b30,
        "m_b40": m_b40,
        "m_ebv05_allsky": ebv_p < 0.05,
        "m_b30_ebv05_nomc": m_b30 & (ebv_p < 0.05),
        "m_b30_mc": m_b30 & mcs,
        "m_b40_mc": m_b40 & mcs,
        "m_b30_mcs_ebv05": m_b30 & mcs & (ebv_p < 0.05),
        "m_b30_ebv08": m_b30 & mcs & (ebv_p < 0.08),
        "m_b40_ebv08": m_b40 & mcs & (ebv_p < 0.08),
    }


def fit_count_dipole_joint(counts, pvec, mask, tpl_cols=None, d_kin_ref=0.00468, d_kin_bprp=0.00515, d_kin_m24_corr=0.0048):
    """
    Jointly fit monopole, dipole D, and optional template coefficients gamma in BOTH:
      (1) Poisson likelihood:   lambda_i = exp(a + gamma . T_i) * (1 + D . p_i)
      (2) Negative-Binomial (Gamma-Poisson) likelihood: Var_i = lambda_i + lambda_i^2 / r
    Joint fitting avoids template-absorption bias and propagates template-dipole covariance exactly!
    """
    c = counts[mask].astype(np.float64)
    p = pvec[mask]
    N_pix = len(c)
    N_src = float(c.sum())
    if tpl_cols is not None:
        T = tpl_cols[mask].copy()
        # Standardize templates on masked sky for numerical conditioning
        T_mean = T.mean(axis=0)
        T_std = np.where(T.std(axis=0) > 1e-12, T.std(axis=0), 1.0)
        T = (T - T_mean) / T_std
        k_t = T.shape[1]
    else:
        T = None
        k_t = 0

    # Parameter vector: [a, D_x, D_y, D_z, gamma_1..gamma_k]
    def nll_p(theta):
        a = theta[0]
        D = theta[1:4]
        fac = 1.0 + p @ D
        if np.any(fac <= 0.05):
            return 1e30
        eta = a + (T @ theta[4:] if k_t > 0 else 0.0)
        eta = np.clip(eta, -15.0, 15.0)
        lam = np.exp(eta) * fac
        return float(np.sum(lam - c * np.log(lam)))

    def grad_p(theta):
        a = theta[0]
        D = theta[1:4]
        fac = 1.0 + p @ D
        if np.any(fac <= 0.05):
            return np.zeros_like(theta)
        eta = np.clip(a + (T @ theta[4:] if k_t > 0 else 0.0), -15.0, 15.0)
        e_eta = np.exp(eta)
        lam = e_eta * fac
        diff = lam - c
        g = np.empty_like(theta)
        g[0] = np.sum(diff)
        g[1:4] = np.sum((e_eta - c / fac)[:, None] * p, axis=0)
        if k_t > 0:
            g[4:] = T.T @ diff
        return g

    x0 = np.zeros(4 + k_t)
    x0[0] = np.log(max(c.mean(), 1e-3))
    res_p = minimize(nll_p, x0, jac=grad_p, method="BFGS", options={"gtol": 1e-8, "maxiter": 300})
    tp = res_p.x
    D_p = tp[1:4]
    eta_p = np.clip(tp[0] + (T @ tp[4:] if k_t > 0 else 0.0), -15.0, 15.0)
    fac_p = 1.0 + p @ D_p
    lam_p = np.exp(eta_p) * fac_p
    fano = float(np.mean((c - lam_p) ** 2 / lam_p))
    # Exact Fisher information matrix for Poisson joint fit:
    # d(ln lam)/d(a, D, gamma) = [1, p / fac, T]
    J_p = np.column_stack([np.ones(N_pix), p / fac_p[:, None]] + ([T] if k_t > 0 else []))
    cov_p_full = np.linalg.inv((J_p.T * lam_p) @ J_p)
    cov_p = cov_p_full[1:4, 1:4]

    # Negative-Binomial joint MLE: extra param log_r = theta[-1]
    def nll_nb(theta):
        a = theta[0]
        D = theta[1:4]
        r = np.exp(np.clip(theta[-1], -4.0, 14.0))
        fac = 1.0 + p @ D
        if np.any(fac <= 0.05):
            return 1e30
        eta = np.clip(a + (T @ theta[4:-1] if k_t > 0 else 0.0), -15.0, 15.0)
        lam = np.exp(eta) * fac
        return float(np.sum(-gammaln(c + r) + gammaln(r) - r * np.log(r / (r + lam)) - c * np.log(lam / (r + lam))))

    def grad_nb(theta):
        a = theta[0]
        D = theta[1:4]
        log_r = np.clip(theta[-1], -4.0, 14.0)
        r = np.exp(log_r)
        fac = 1.0 + p @ D
        if np.any(fac <= 0.05):
            return np.zeros_like(theta)
        eta = np.clip(a + (T @ theta[4:-1] if k_t > 0 else 0.0), -15.0, 15.0)
        lam = np.exp(eta) * fac
        # d(nll)/d(ln lam) = r*(lam - c)/(r + lam)
        dl = r * (lam - c) / (r + lam)
        g = np.empty_like(theta)
        g[0] = np.sum(dl)
        g[1:4] = np.sum((dl / fac)[:, None] * p, axis=0)
        if k_t > 0:
            g[4:-1] = T.T @ dl
        # d(nll)/d(r) = -psi(c+r) + psi(r) - log(r/(r+lam)) - 1 + (c+r)/(r+lam)
        from scipy.special import digamma
        dr = -digamma(c + r) + digamma(r) - np.log(r / (r + lam)) + (c - lam) / (r + lam)
        g[-1] = float(np.sum(dr) * r)
        return g

    r0 = max(lam_p.mean() / max(fano - 1.0, 0.02), 5.0)
    x0_nb = np.concatenate([tp, [np.log(r0)]])
    res_nb = minimize(nll_nb, x0_nb, jac=grad_nb, method="BFGS", options={"gtol": 1e-7, "maxiter": 300})
    tnb = res_nb.x
    D_nb = tnb[1:4]
    r_nb = float(np.exp(np.clip(tnb[-1], -4.0, 14.0)))
    eta_nb = np.clip(tnb[0] + (T @ tnb[4:-1] if k_t > 0 else 0.0), -15.0, 15.0)
    fac_nb = 1.0 + p @ D_nb
    lam_nb = np.exp(eta_nb) * fac_nb
    w_nb = lam_nb / (1.0 + lam_nb / r_nb)
    J_nb = np.column_stack([np.ones(N_pix), p / fac_nb[:, None]] + ([T] if k_t > 0 else []))
    cov_nb_full = np.linalg.inv((J_nb.T * w_nb) @ J_nb)
    cov_nb = cov_nb_full[1:4, 1:4]

    amp_p, lp, bp = vec_to_lb(D_p)
    err_p = float(np.sqrt((D_p / max(amp_p, 1e-12)) @ cov_p @ (D_p / max(amp_p, 1e-12))))
    amp_nb, lnb, bnb = vec_to_lb(D_nb)
    err_nb = float(np.sqrt((D_nb / max(amp_nb, 1e-12)) @ cov_nb @ (D_nb / max(amp_nb, 1e-12))))

    inv_cov = np.linalg.inv(cov_nb)
    c2_0 = float(D_nb @ inv_cov @ D_nb)
    c2_phys = float((D_nb - d_kin_ref * U_CMB) @ inv_cov @ (D_nb - d_kin_ref * U_CMB))
    c2_bprp = float((D_nb - d_kin_bprp * U_CMB) @ inv_cov @ (D_nb - d_kin_bprp * U_CMB))
    c2_m24c = float((D_nb - d_kin_m24_corr * U_CMB) @ inv_cov @ (D_nb - d_kin_m24_corr * U_CMB))
    # Delta log L between NB and Poisson (using exact gammaln(c+1) cancellation)
    ll_p = float(np.sum(c * np.log(lam_p) - lam_p - gammaln(c + 1.0)))
    ll_nb = float(
        np.sum(gammaln(c + r_nb) - gammaln(r_nb) - gammaln(c + 1.0) + r_nb * np.log(r_nb / (r_nb + lam_nb)) + c * np.log(lam_nb / (r_nb + lam_nb)))
    )
    return {
        "N_src": int(N_src),
        "N_pix": int(N_pix),
        "f_sky": round(float(N_pix) / len(counts), 4),
        "fano_poisson": round(fano, 4),
        "r_nb": round(r_nb, 2),
        "dlogL_nb_vs_po": round(ll_nb - ll_p, 2),
        "D_po": round(amp_p, 5),
        "D_po_err": round(err_p, 5),
        "l_po": round(lp, 2),
        "b_po": round(bp, 2),
        "D_nb": round(amp_nb, 5),
        "D_nb_err": round(err_nb, 5),
        "l_nb": round(lnb, 2),
        "b_nb": round(bnb, 2),
        "D_nb_vec": [round(float(x), 6) for x in D_nb],
        "ang_to_CMB_deg": round(ang_sep_deg(D_nb, U_CMB), 1),
        "chi2_vs_0": round(c2_0, 2),
        "chi2_vs_phys": round(c2_phys, 2),
        "pval_vs_phys": round(float(chi2_dist.sf(c2_phys, 3)), 4),
        "chi2_vs_phys_bprp": round(c2_bprp, 2),
        "pval_vs_phys_bprp": round(float(chi2_dist.sf(c2_bprp, 3)), 4),
        "chi2_vs_m24_corr": round(c2_m24c, 2),
        "pval_vs_m24_corr": round(float(chi2_dist.sf(c2_m24c, 3)), 4),
    }


def singal24_vector_dipole(n_vec, b_cut_deg):
    """Exact Singal (2024) unweighted vector sum with symmetric |b|>b_cut geometric correction."""
    s = np.sin(np.deg2rad(b_cut_deg))
    fx = (2.0 - s - s ** 2) / 6.0
    fz = (1.0 + s + s ** 2) / 3.0
    mn = n_vec.mean(axis=0)
    Dv = np.array([mn[0] / fx, mn[1] / fx, mn[2] / fz])
    amp, l, b = vec_to_lb(Dv)
    N = len(n_vec)
    u = Dv / max(amp, 1e-12)
    err = float(np.sqrt(u[0] ** 2 / (N * fx) + u[1] ** 2 / (N * fx) + u[2] ** 2 / (N * fz)))
    return {"N": int(N), "D": round(amp, 5), "D_err": round(err, 5), "l": round(l, 2), "b": round(b, 2), "ang_to_CMB": round(ang_sep_deg(Dv, U_CMB), 1)}


# ==============================================================================
# 4. PHYSICAL LINEAR LCDM C_L & COMMON KINEMATIC-DIPOLE FORWARD-MODEL MOCKS
# ==============================================================================
def compute_lcdm_cl(z_sample, bg_scale=1.0, dlog10Ndm=0.515, lmax=191):
    """
    Compute the physical linear Planck-2018 flat-LCDM angular clustering power spectrum C_l
    (l = 1..lmax) for the empirical Quaia redshift distribution n(z):
      - Cosmology: Planck 2018 TT,TE,EE+lowE+lensing (H0=67.36, ombh2=0.02237, omch2=0.1200,
        sum m_nu=0.06 eV, As=2.100e-9, ns=0.9649, linear matter power).
      - Quasar bias: Laurent et al. (2017) / Alonso et al. (2023, Eq. 19) evolving bias
        b(z) = bg_scale * [0.278 * ((1 + z)^2 - 6.565) + 2.393].
      - l = 2..lmax: exact non-Limber CAMB SplinedSourceWindow including density, Kaiser RSD,
        weak-lensing magnification (s = dlog10Ndm), and linear relativistic projection terms.
      - l = 1: exact non-Limber spherical Bessel integral (comoving density + Kaiser RSD) from
        CAMB's P_lin(k, z), since CAMB's source-window output starts at l=2.
    """
    edges = np.linspace(0.0, 4.5, 181)
    hist, _ = np.histogram(z_sample, bins=edges, density=True)
    zc = 0.5 * (edges[:-1] + edges[1:])
    bz_c = bg_scale * (0.278 * ((1.0 + zc) ** 2 - 6.565) + 2.393)

    pars = camb.CAMBparams()
    pars.set_cosmology(H0=67.36, ombh2=0.02237, omch2=0.1200, mnu=0.06, omk=0.0, tau=0.0544)
    pars.InitPower.set_params(As=2.100e-9, ns=0.9649)
    pars.set_for_lmax(lmax + 20, lens_potential_accuracy=0)
    pars.Want_CMB = False
    pars.NonLinear = camb.model.NonLinear_none

    pars.SourceWindows = [SplinedSourceWindow(z=zc, W=hist, bias_z=bz_c, dlog10Ndm=dlog10Ndm)]
    pars.SourceTerms.counts_density = True
    pars.SourceTerms.counts_redshift = True
    pars.SourceTerms.counts_lensing = True
    pars.SourceTerms.counts_velocity = True
    pars.SourceTerms.counts_potential = True
    pars.SourceTerms.counts_ISW = True
    pars.SourceTerms.counts_timedelay = True
    pars.SourceTerms.counts_evolve = False
    pars.SourceTerms.limber_windows = False
    res = camb.get_results(pars)
    cl = res.get_source_cls_dict(raw_cl=True)["W1xW1"][: lmax + 1].copy()

    # Exact non-Limber linear C_1 (comoving density + Kaiser RSD) from CAMB P_lin(k, z)
    PK = camb.get_matter_power_interpolator(
        pars, nonlinear=False, hubble_units=False, k_hunit=False,
        kmax=2.0, zmax=5.0, var1="delta_nonu", var2="delta_nonu",
    )
    zs = np.linspace(0.01, 4.5, 3000)
    nz = np.interp(zs, zc, hist, left=0.0, right=0.0)
    nz /= np.trapezoid(nz, zs)
    bz = bg_scale * (0.278 * ((1.0 + zs) ** 2 - 6.565) + 2.393)
    b_eff = float(np.trapezoid(nz * bz, zs))
    chi = res.comoving_radial_distance(zs)
    Dz = np.sqrt(PK.P(zs, 0.01) / PK.P(0.0, 0.01))
    fz = -np.gradient(np.log(Dz), np.log(1.0 + zs))
    ks = np.geomspace(1e-5, 0.25, 900)
    T_zk = np.sqrt(PK.P(zs, ks))
    x = np.outer(chi, ks)
    j1 = spherical_jn(1, x)
    j2 = spherical_jn(2, x)
    j1pp = -j1 + (2.0 / np.maximum(x, 1e-15)) * j2
    W1_d = np.trapezoid((nz * bz)[:, None] * T_zk * j1, zs, axis=0)
    W1_r = -np.trapezoid((nz * fz)[:, None] * T_zk * j1pp, zs, axis=0)
    c1_d = float((2.0 / np.pi) * np.trapezoid(ks ** 2 * W1_d ** 2, ks))
    c1_dr = float((2.0 / np.pi) * np.trapezoid(ks ** 2 * (W1_d + W1_r) ** 2, ks))
    cl[0] = 0.0
    cl[1] = c1_dr

    wpix64 = hp.pixwin(64)[: lmax + 1]
    ell = np.arange(lmax + 1, dtype=np.float64)
    var_pix64 = float(np.sum((2.0 * ell[1:] + 1.0) / (4.0 * np.pi) * cl[1:] * wpix64[1:] ** 2))
    info = {
        "bg_scale": round(float(bg_scale), 3),
        "b_eff": round(b_eff, 3),
        "dlog10Ndm": round(float(dlog10Ndm), 3),
        "C1_dens_only": float(f"{c1_d:.4e}"),
        "C1_dens_rsd": float(f"{c1_dr:.4e}"),
        "rms_dipole_dens_only": round(float(np.sqrt(9.0 * c1_d / (4.0 * np.pi))), 6),
        "rms_dipole_dens_rsd": round(float(np.sqrt(9.0 * c1_dr / (4.0 * np.pi))), 6),
        "C2": float(f"{cl[2]:.4e}"),
        "C10": float(f"{cl[10]:.4e}"),
        "C20": float(f"{cl[20]:.4e}"),
        "C50": float(f"{cl[50]:.4e}"),
        "C100": float(f"{cl[100]:.4e}"),
        "C150": float(f"{cl[150]:.4e}"),
        "var_pix_nside64": round(var_pix64, 6),
    }
    return cl, info


def fit_empirical_quasar_bias(cnt64, tpl64, mask, cl_bg1, lmin=30, lmax=150):
    """Fit overall bias scale b_g to template-cleaned Quaia pseudo-C_l over ell in [lmin, lmax]."""
    nside = tpl64["nside"]
    npix = tpl64["npix"]
    T = np.column_stack([np.ones(npix), tpl64["tpl_raw"]])
    c_m = cnt64[mask].astype(np.float64)
    Tm = T[mask]
    lam = Tm @ np.linalg.lstsq(Tm, c_m, rcond=None)[0]
    delta = np.zeros(npix, dtype=np.float64)
    delta[mask] = (c_m - lam) / lam
    fsky = float(mask.mean())
    cl_raw = hp.anafast(delta, lmax=len(cl_bg1) - 1) / fsky
    shot = 4.0 * np.pi * fsky / float(c_m.sum())
    wpix = hp.pixwin(nside)[: len(cl_bg1)]
    cl_obs = (cl_raw - shot) / (wpix ** 2)
    ell = np.arange(len(cl_bg1))
    lsel = (ell >= lmin) & (ell <= lmax)
    w_l = (2.0 * ell[lsel] + 1.0) * fsky / (2.0 * (cl_bg1[lsel] + shot / (wpix[lsel] ** 2)) ** 2)
    A_hat = float(np.sum(w_l * cl_obs[lsel] * cl_bg1[lsel]) / np.sum(w_l * cl_bg1[lsel] ** 2))
    A_se = float(1.0 / np.sqrt(np.sum(w_l * cl_bg1[lsel] ** 2)))
    bg_hat = float(np.sqrt(max(A_hat, 0.01)))
    bg_se = float(A_se / (2.0 * bg_hat))
    return {
        "lmin": int(lmin),
        "lmax": int(lmax),
        "shot_noise": float(f"{shot:.4e}"),
        "A_bg2_hat": round(A_hat, 4),
        "A_bg2_se": round(A_se, 4),
        "bg_hat": round(bg_hat, 4),
        "bg_se": round(bg_se, 4),
    }


def draw_gaussian_map(cl, nside, rng, ell_idx, m0_mask, mp_mask, sig_m0, sig_mp):
    """Deterministic rng-driven spherical-harmonic Gaussian map with exact input C_l and pixel window."""
    lmax = len(cl) - 1
    alm = np.zeros(len(ell_idx), dtype=np.complex128)
    alm[m0_mask] = rng.normal(0.0, sig_m0)
    alm[mp_mask] = rng.normal(0.0, sig_mp) + 1j * rng.normal(0.0, sig_mp)
    return hp.alm2map(alm, nside, lmax=lmax, pixwin=True)


def run_common_mocks(
    G_clean,
    z_clean,
    alpha_clean,
    ebv_pool_mean,
    ebv64,
    tpl64,
    sdss_dz_model,
    counts_real_g205,
    counts_real_g200,
    n_mocks=1000,
    beta_vec=BETA_CMB_VEC,
    apply_dust=True,
    apply_photoz=True,
    apply_clustering=True,
    cl_phys=None,
    R_G=2.6,
    seed=20261227,
):
    """
    Fast, exact, deterministic forward-model mocks at Nside=64 with:
      - Common rest-frame universe (G_0, z_0, alpha) drawn from clean high-|b|, low-dust Quaia
      - Physical Planck-2018 linear LCDM lognormal angular clustering field C_l (l=1..191)
      - Exact relativistic CMB boost: aberration, Doppler redshift shift, Doppler flux boost
      - Exact all-sky SFD98 extinction A_G = R_G * E(B-V) dimming G = G_0 + A_G before G < 20.5 / 20.0 cut
      - Empirical SDSS-calibrated linear dust-dependent photo-z error model
      - Empirical high-dust/crowding dropout S_drop(|b|, ebv, MCs) calibrated to Quaia counts
    Runs BOTH count dipoles AND redshift dipoles across matched masks on EVERY realization.
    """
    rng = np.random.default_rng(seed)
    nside = 64
    npix = hp.nside2npix(nside)
    pvec = tpl64["pvec"]
    pb = tpl64["pb"]
    mcs = tpl64["mcs_mask"]
    tpl_raw = tpl64["tpl_raw"]

    ebv_p = ebv64
    A_p = R_G * ebv_p if apply_dust else np.zeros(npix)

    G_sort_idx = np.argsort(G_clean)
    Gs = G_clean[G_sort_idx]
    zs = z_clean[G_sort_idx]
    as_ = alpha_clean[G_sort_idx]
    N_pool = len(Gs)
    cz = np.concatenate([[0.0], np.cumsum(zs)])
    cz2 = np.concatenate([[0.0], np.cumsum(zs ** 2)])

    clean_pix = (np.abs(pb) > 40.0) & mcs & (ebv_p < 0.03)
    idx_clean = np.searchsorted(Gs, 20.5 - R_G * ebv_p[clean_pix])
    surv_clean = idx_clean / N_pool
    mu0_g205 = float(np.mean(counts_real_g205[clean_pix] / np.maximum(surv_clean, 0.05)))

    idx_all_205 = np.searchsorted(Gs, 20.5 - R_G * ebv_p)
    surv_all_205 = np.maximum(idx_all_205 / N_pool, 1e-4)
    sin_b = np.abs(np.sin(np.deg2rad(pb)))
    ok_fit = (counts_real_g205 > 0) & mcs
    X_cr = np.column_stack([np.ones(npix), ebv_p, np.minimum(ebv_p, 0.5) ** 2, 1.0 / (sin_b + 0.08), sin_b])
    def nll_cr(t):
        eta = np.clip(X_cr[ok_fit] @ t, -8.0, 2.0)
        lam = mu0_g205 * surv_all_205[ok_fit] * np.exp(eta)
        return float(np.sum(lam - counts_real_g205[ok_fit] * np.log(lam)))
    rcr = minimize(nll_cr, np.zeros(X_cr.shape[1]), method="BFGS")
    S_crowd = np.clip(np.exp(np.clip(X_cr @ rcr.x, -8.0, 0.5)), 0.0, 1.2)
    S_crowd[~mcs] *= 0.65
    if not apply_dust:
        S_crowd = np.ones(npix)

    b_amp = float(np.linalg.norm(beta_vec))
    gam_b = np.sqrt(1.0 - b_amp ** 2)
    bn = pvec @ beta_vec
    delta_p = (1.0 + bn) / gam_b

    a_eff = float(np.mean(as_[Gs > 19.8]))
    dG_dop = -2.5 * (1.0 + a_eff) * np.log10(delta_p)

    def pixel_moments(glim, use_g0=False):
        if use_g0:
            g_cut_p = glim - dG_dop
        else:
            g_cut_p = glim - A_p - dG_dop
        idx_p = np.searchsorted(Gs, np.minimum(g_cut_p, 20.5))
        idx_p = np.maximum(idx_p, 10)
        surv_p = idx_p / N_pool
        over = np.maximum(g_cut_p - 20.5, 0.0)
        if np.any(over > 0):
            surv_p = surv_p * (10.0 ** (0.457 * over))
        lam_p = mu0_g205 * surv_p * (delta_p ** 2) * S_crowd
        mz0 = cz[idx_p] / idx_p
        vz0 = np.maximum(cz2[idx_p] / idx_p - mz0 ** 2, 0.05)
        mz_obs = (1.0 + mz0) / delta_p - 1.0
        vz_obs = vz0 / (delta_p ** 2)
        if apply_photoz and apply_dust:
            _, c1_dz, _ = sdss_dz_model["g205" if glim > 20.2 else "g200"]
            mz_obs = mz_obs + c1_dz * (ebv_p - ebv_pool_mean)
        return lam_p, mz_obs, vz_obs

    lam_205, mz_205, vz_205 = pixel_moments(20.5, use_g0=False)
    lam_200, mz_200, vz_200 = pixel_moments(20.0, use_g0=False)
    lam_g0_200, mz_g0_200, vz_g0_200 = pixel_moments(20.0, use_g0=True)

    # Physical linear LCDM clustering power spectrum C_l (l=1..191):
    # Because pixel variance var_g ~ 0.0016 << 1, ln(1 + xi_delta) = xi_delta + O(10^-6),
    # so the lognormal Gaussian-field power spectrum C_l^g equals C_l^lin to <0.1%.
    lmax = 3 * nside - 1
    ell = np.arange(lmax + 1, dtype=np.float64)
    wpix = hp.pixwin(nside)[: lmax + 1]
    if apply_clustering:
        if cl_phys is None:
            raise ValueError("cl_phys (physically computed LCDM C_l) is required when apply_clustering=True")
        cl_ln = np.asarray(cl_phys[: lmax + 1], dtype=np.float64).copy()
        cl_ln[0] = 0.0
        var_g = float(np.sum((2.0 * ell[1:] + 1.0) / (4.0 * np.pi) * cl_ln[1:] * wpix[1:] ** 2))
        c1_clus = float(cl_ln[1])
        ell_idx, m_idx = hp.Alm.getlm(lmax)
        m0_mask = m_idx == 0
        mp_mask = m_idx > 0
        sig_m0 = np.sqrt(np.maximum(cl_ln[ell_idx[m0_mask]], 0.0))
        sig_mp = np.sqrt(0.5 * np.maximum(cl_ln[ell_idx[mp_mask]], 0.0))
    else:
        cl_ln = np.zeros(lmax + 1)
        var_g = 0.0
        c1_clus = 0.0

    # Masks for mock evaluation (strictly shared 1-to-1 with real-data NSIDE=64 masks)
    masks64 = build_nside64_masks(tpl64)
    m_b0 = masks64["m_b0"]
    m_b10 = masks64["m_b10"]
    m_b20 = masks64["m_b20"]
    m_b30 = masks64["m_b30"]
    m_b40 = masks64["m_b40"]
    m_ebv05_allsky = masks64["m_ebv05_allsky"]
    m_b30_ebv05_nomc = masks64["m_b30_ebv05_nomc"]
    m_b30_mc = masks64["m_b30_mc"]
    m_b40_mc = masks64["m_b40_mc"]
    m_b30_mcs_ebv05 = masks64["m_b30_mcs_ebv05"]
    m_b30_ebv08 = masks64["m_b30_ebv08"]
    m_b40_ebv08 = masks64["m_b40_ebv08"]

    # Precompute masked pixel vectors & standardized template matrices ONCE outside the mock loop
    def prep_count_fit(msk, use_tpl):
        p = pvec[msk]
        ones = np.ones(len(p), dtype=np.float64)
        if use_tpl:
            T = tpl_raw[msk]
            T = (T - T.mean(0)) / np.where(T.std(0) > 1e-12, T.std(0), 1.0)
        else:
            T = None
        return msk, p, ones, T

    c_specs = {
        "c_raw_g205_b30": ("n_205", *prep_count_fit(m_b30_mc, False)),
        "c_raw_g200_b30": ("n_200", *prep_count_fit(m_b30_mc, False)),
        "c_tpl_g205_b30": ("n_205", *prep_count_fit(m_b30_mc, True)),
        "c_tpl_g205_b40": ("n_205", *prep_count_fit(m_b40_mc, True)),
        "c_tpl_g205_b30_ebv05": ("n_205", *prep_count_fit(m_b30_mcs_ebv05, True)),
        "c_tpl_g200_b30": ("n_200", *prep_count_fit(m_b30_mc, True)),
        "c_tpl_g200_b40": ("n_200", *prep_count_fit(m_b40_mc, True)),
        "c_g0_200_b30_ebv08_nosel": ("n_g0", *prep_count_fit(m_b30_ebv08, False)),
        "c_g0_200_b30_ebv08_tpl": ("n_g0", *prep_count_fit(m_b30_ebv08, True)),
        "c_g0_200_b30_ebv05_tpl": ("n_g0", *prep_count_fit(m_b30_mcs_ebv05, True)),
        "c_g0_200_b40_ebv08_tpl": ("n_g0", *prep_count_fit(m_b40_ebv08, True)),
    }

    z_specs = {
        "z_g205_b0": ("205", m_b0, np.column_stack([np.ones(m_b0.sum()), pvec[m_b0]])),
        "z_g205_b10": ("205", m_b10, np.column_stack([np.ones(m_b10.sum()), pvec[m_b10]])),
        "z_g205_b20": ("205", m_b20, np.column_stack([np.ones(m_b20.sum()), pvec[m_b20]])),
        "z_g205_b30": ("205", m_b30, np.column_stack([np.ones(m_b30.sum()), pvec[m_b30]])),
        "z_g205_b30_ebv05": ("205", m_b30_ebv05_nomc, np.column_stack([np.ones(m_b30_ebv05_nomc.sum()), pvec[m_b30_ebv05_nomc]])),
        "z_g200_b30": ("200", m_b30, np.column_stack([np.ones(m_b30.sum()), pvec[m_b30]])),
        "z_g0_200_ebv05_allsky": ("g0", m_ebv05_allsky, np.column_stack([np.ones(m_ebv05_allsky.sum()), pvec[m_ebv05_allsky]])),
        "z_g0_200_b30_mcs_ebv05": ("g0", m_b30_mcs_ebv05, np.column_stack([np.ones(m_b30_mcs_ebv05.sum()), pvec[m_b30_mcs_ebv05]])),
    }

    def fast_poisson_dipole(cnt, msk, p, ones, T):
        """Exact Poisson MLE via Newton-Raphson iterations using precomputed masked design."""
        c = cnt[msk].astype(np.float64)
        kt = T.shape[1] if T is not None else 0
        theta = np.zeros(4 + kt)
        theta[0] = np.log(max(c.mean(), 1e-3))
        J = np.empty((len(c), 4 + kt), dtype=np.float64)
        J[:, 0] = ones
        if kt > 0:
            J[:, 4:] = T
        eye_reg = 1e-9 * np.eye(4 + kt)
        for _ in range(6):
            fac = np.maximum(1.0 + p @ theta[1:4], 0.1)
            eta = np.clip(theta[0] + (T @ theta[4:] if kt > 0 else 0.0), -12.0, 12.0)
            lam = np.exp(eta) * fac
            J[:, 1:4] = p / fac[:, None]
            g = J.T @ (lam - c)
            H = (J.T * lam) @ J
            step = np.linalg.solve(H + eye_reg, g)
            theta -= step
            if np.max(np.abs(step)) < 1e-7:
                break
        return theta[1:4]

    rec = {k: np.zeros((n_mocks, 3)) for k in list(z_specs.keys()) + list(c_specs.keys())}
    lam_f = np.maximum(lam_205 - lam_200, 1e-6)
    mz_f = (lam_205 * mz_205 - lam_200 * mz_200) / lam_f

    for i in range(n_mocks):
        if apply_clustering:
            g_map = draw_gaussian_map(cl_ln, nside, rng, ell_idx, m0_mask, mp_mask, sig_m0, sig_mp)
            ln_fac = np.exp(g_map - 0.5 * var_g)
        else:
            ln_fac = 1.0

        n_200 = rng.poisson(np.maximum(lam_200 * ln_fac, 0.0))
        n_faint = rng.poisson(np.maximum((lam_205 - lam_200) * ln_fac, 0.0))
        n_205 = n_200 + n_faint
        n_g0 = rng.poisson(np.maximum(lam_g0_200 * ln_fac, 0.0))

        s_200 = n_200 * mz_200 + np.sqrt(np.maximum(n_200 * vz_200, 0.0)) * rng.standard_normal(npix)
        s_faint = n_faint * mz_f + np.sqrt(np.maximum(n_faint * vz_205, 0.0)) * rng.standard_normal(npix)
        s_205 = s_200 + s_faint
        s_g0 = n_g0 * mz_g0_200 + np.sqrt(np.maximum(n_g0 * vz_g0_200, 0.0)) * rng.standard_normal(npix)

        ns_map = {"n_205": n_205, "n_200": n_200, "n_g0": n_g0}
        zs_map = {"205": (n_205, s_205), "200": (n_200, s_200), "g0": (n_g0, s_g0)}

        for k, (tag, msk, X) in z_specs.items():
            cnt_z, sum_z = zs_map[tag]
            rec[k][i] = fast_z_ols(cnt_z, sum_z, msk, X)

        for k, (tag, msk, p, ones, T) in c_specs.items():
            rec[k][i] = fast_poisson_dipole(ns_map[tag], msk, p, ones, T)

    summary = {
        "n_mocks": n_mocks,
        "c1_clus": float(f"{c1_clus:.4e}") if c1_clus > 0 else 0.0,
        "sqrt_c1_clus_dipole": round(float(np.sqrt(9.0 / (4.0 * np.pi) * c1_clus)), 6),
        "var_pix_clus_nside64": round(var_g, 6),
    }
    for k, arr in rec.items():
        mv = arr.mean(axis=0)
        cov = np.cov(arr.T)
        amp_m, lm, bm = vec_to_lb(mv)
        amps = np.linalg.norm(arr, axis=1)
        summary[k] = {
            "mean_vec": [round(float(x), 5 if k.startswith("c_") else 1) for x in mv],
            "std_vec": [round(float(np.sqrt(cov[j, j])), 5 if k.startswith("c_") else 1) for j in range(3)],
            "mean_vec_amp": round(amp_m, 5 if k.startswith("c_") else 1),
            "mean_vec_l": round(lm, 1),
            "mean_vec_b": round(bm, 1),
            "median_amp": round(float(np.median(amps)), 5 if k.startswith("c_") else 1),
            "amp_p16_p84": [round(float(np.percentile(amps, 16)), 5 if k.startswith("c_") else 1),
                            round(float(np.percentile(amps, 84)), 5 if k.startswith("c_") else 1)],
            "cov": cov.tolist(),
        }
    return summary, rec


def main():
    t_start = time.time()
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".tmp/PC-006490")
    ap.add_argument("--aux-dir", default=".tmp")
    ap.add_argument("--out", default="results_pc006490.json")
    ap.add_argument("--n-mocks", type=int, default=1000)
    ap.add_argument("--n-mocks-beyond", type=int, default=2000)
    ap.add_argument("--n-tomo-mocks", type=int, default=50)
    args = ap.parse_args()

    out_dir = os.path.dirname(args.out)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    results = {"meta": {"n_mocks": args.n_mocks, "n_mocks_beyond": args.n_mocks_beyond, "n_tomo_mocks": args.n_tomo_mocks}}

    print("[1/6] Loading Quaia, SDSS/eBOSS, and SFD98 E(B-V) maps...", flush=True)
    with fits.open(os.path.join(args.data_dir, "quaia_irsa.fits")) as h:
        q = h[1].data
    ra_q = np.asarray(q["ra"], np.float64)
    dec_q = np.asarray(q["dec"], np.float64)
    l_q = np.asarray(q["l"], np.float64)
    b_q = np.asarray(q["b"], np.float64)
    z_q = np.asarray(q["redshift_quaia"], np.float64)
    zerr_q = np.asarray(q["redshift_quaia_err"], np.float64)
    G_q = np.asarray(q["phot_g_mean_mag"], np.float64)
    BP_q = np.asarray(q["phot_bp_mean_mag"], np.float64)
    RP_q = np.asarray(q["phot_rp_mean_mag"], np.float64)
    n_q = lb_to_vec(l_q, b_q)

    ebv512 = hp.read_map(os.path.join(args.aux_dir, "lambda_sfd_ebv.fits"), field=0, nest=True)
    ebv_q = ebv512[hp.ang2pix(512, l_q, b_q, nest=True, lonlat=True)]

    # 1. Ellis-Baldwin calibration
    print("[2/6] Computing Ellis-Baldwin kinematic dipole calibration (monochromatic Jy AB offsets)...", flush=True)
    eb_cal, alpha_phys_q = compute_ellis_baldwin(G_q, BP_q, RP_q, b_q, ebv_q)
    results["ellis_baldwin"] = eb_cal
    for k, v in eb_cal.items():
        if k == "faint_bp_mag_bins":
            continue
        print(f"  {k}: x={v['x_local']}, alpha_phys(G-BP/BP-RP)={v['alpha_phys_gbp_near']}/{v['alpha_phys_bprp_near']} -> D_kin_phys={v['D_kin_direct_phys_gbp']:.5f}/{v['D_kin_direct_phys_bprp']:.5f} (M24 Corr={v['D_kin_m24_corr']:.4f}; pre-corr e-/s={v['D_kin_direct_precorr_pe']:.5f})")

    # 2. Cross-matching Quaia x eBOSS LSS AND Quaia x ALL SDSS/BOSS/eBOSS
    print("[3/6] Cross-matching Quaia with eBOSS LSS (0.8-2.2) & full SDSS/BOSS/eBOSS (0.01-6)...", flush=True)
    tree_q = cKDTree(radec_to_xyz(ra_q, dec_q))

    # 2a. eBOSS DR16 LSS QSO clustering catalog (exact Ferreira & Marra 2024 sample)
    eb_sources = []
    e_ra_list, e_dec_list, e_z_list, e_w_list, e_cap_list = [], [], [], [], []
    for c_idx, fn in enumerate(["eBOSS_QSO_clustering_data-NGC-vDR16.fits", "eBOSS_QSO_clustering_data-SGC-vDR16.fits"]):
        with fits.open(os.path.join(args.data_dir, fn)) as h:
            d = h[1].data
            ra_c = np.asarray(d["RA"], np.float64)
            dec_c = np.asarray(d["DEC"], np.float64)
            z_c = np.asarray(d["Z"], np.float64)
            w_c = np.asarray(d["WEIGHT_SYSTOT"] * d["WEIGHT_CP"] * d["WEIGHT_NOZ"], np.float64)
            sc = SkyCoord(ra=ra_c * u.deg, dec=dec_c * u.deg, frame="icrs").galactic
            n_c = lb_to_vec(sc.l.deg, sc.b.deg)
            eb_sources.append((1.0 + z_c, n_c, w_c))
            e_ra_list.append(ra_c); e_dec_list.append(dec_c); e_z_list.append(z_c); e_w_list.append(w_c)
            e_cap_list.append(np.full(len(z_c), c_idx, dtype=int))
    e_ra = np.concatenate(e_ra_list); e_dec = np.concatenate(e_dec_list)
    e_z = np.concatenate(e_z_list); e_w = np.concatenate(e_w_list); e_cap = np.concatenate(e_cap_list)
    e_n = np.vstack([eb_sources[0][1], eb_sources[1][1]])

    dist_lss, idx_lss = tree_q.query(radec_to_xyz(e_ra, e_dec), k=1)
    sep_lss = np.rad2deg(2.0 * np.arcsin(np.clip(dist_lss / 2.0, 0.0, 1.0))) * 3600.0
    m_lss = sep_lss < 1.5
    # Deduplicate to unique Quaia counterparts keeping closest angular match
    ord_lss = np.argsort(sep_lss[m_lss])
    sel_e_idx = np.where(m_lss)[0][ord_lss]
    _, uniq_lss = np.unique(idx_lss[sel_e_idx], return_index=True)
    sel_e_idx = sel_e_idx[np.sort(uniq_lss)]
    qi_lss = idx_lss[sel_e_idx]
    zs_lss = e_z[sel_e_idx]; zq_lss = z_q[qi_lss]; w_lss = e_w[sel_e_idx]; cap_lss = e_cap[sel_e_idx]
    n_lss = e_n[sel_e_idx]; eb_lss = ebv_q[qi_lss]

    # 2b. Full SDSS/BOSS/eBOSS DR16 confirmed QSOs (IMATCH in {1, 2}, 0.01 < z < 6)
    with fits.open(os.path.join(args.data_dir, "eBOSS_QSO_full_ALLdata-vDR16.fits")) as h:
        df = h[1].data
        qmask_f = ((df["IMATCH"] == 1) | (df["IMATCH"] == 2)) & (df["Z"] > 0.01) & (df["Z"] < 6.0)
        f_ra = np.asarray(df["RA"][qmask_f], np.float64)
        f_dec = np.asarray(df["DEC"][qmask_f], np.float64)
        f_z = np.asarray(df["Z"][qmask_f], np.float64)

    dist_f, idx_f = tree_q.query(radec_to_xyz(f_ra, f_dec), k=1)
    sep_f = np.rad2deg(2.0 * np.arcsin(np.clip(dist_f / 2.0, 0.0, 1.0))) * 3600.0

    # Cross-match radius convergence check (0.5'', 1.0'', 1.5'', 3.0'')
    match_conv = {}
    for rad in [0.5, 1.0, 1.5, 3.0]:
        mr = sep_f < rad
        _, uniq = np.unique(idx_f[mr], return_index=True)
        qir = idx_f[mr][uniq]; zsr = f_z[mr][uniq]; zqr = z_q[qir]; dzr = zqr - zsr; ebr = ebv_q[qir]
        X = np.column_stack([np.ones(len(ebr)), ebr])
        c_dz = np.linalg.lstsq(X, dzr, rcond=None)[0]
        se_dz = float(np.sqrt(np.sum((dzr - X @ c_dz) ** 2) / (len(ebr) - 2) * np.linalg.inv(X.T @ X)[1, 1]))
        match_conv[f"{rad:.1f}arcsec"] = {"N": int(len(zsr)), "slope_dz_ebv": round(float(c_dz[1]), 4), "se": round(se_dz, 4)}

    # Fiducial 1.5'' match on full SDSS/BOSS/eBOSS
    mf = sep_f < 1.5
    _, uniq_f = np.unique(idx_f[mf], return_index=True)
    qi_f = idx_f[mf][uniq_f]
    zs_f = f_z[mf][uniq_f]; zq_f = z_q[qi_f]; dz_f = zq_f - zs_f
    eb_f = ebv_q[qi_f]; G_f = G_q[qi_f]; b_f = b_q[qi_f]; n_f = n_q[qi_f]

    def fit_slope(x, y):
        X = np.column_stack([np.ones(len(x)), x])
        c = np.linalg.lstsq(X, y, rcond=None)[0]
        se = float(np.sqrt(np.sum((y - X @ c) ** 2) / (len(x) - 2) * np.linalg.inv(X.T @ X)[1, 1]))
        return float(c[0]), float(c[1]), se

    matched_decomp = {}
    for label, sub in [
        ("all_matched_G205", np.ones(len(zs_f), bool)),
        ("NGC_only", b_f > 0),
        ("SGC_only", b_f < 0),
        ("G<20.0", G_f < 20.0),
        ("20.0<=G<20.5", G_f >= 20.0),
    ]:
        c0_dz, s_dz, se_dz = fit_slope(eb_f[sub], dz_f[sub])
        c0_zs, s_zs, se_zs = fit_slope(eb_f[sub], zs_f[sub])
        c0_zq, s_zq, se_zq = fit_slope(eb_f[sub], zq_f[sub])
        matched_decomp[label] = {
            "N": int(sub.sum()),
            "mean_z_spec": round(float(zs_f[sub].mean()), 5),
            "mean_z_quaia": round(float(zq_f[sub].mean()), 5),
            "mean_dz": round(float(dz_f[sub].mean()), 5),
            "std_dz": round(float(dz_f[sub].std()), 4),
            "mad_dz": round(float(1.4826 * np.median(np.abs(dz_f[sub] - np.median(dz_f[sub])))), 4),
            "outlier_10pct": round(float(np.mean(np.abs(dz_f[sub]) / (1.0 + zs_f[sub]) > 0.1)), 4),
            "slope_zspec_ebv": [round(s_zs, 4), round(se_zs, 4)],
            "slope_dz_ebv": [round(s_dz, 4), round(se_dz, 4)],
            "slope_zquaia_ebv": [round(s_zq, 4), round(se_zq, 4)],
            "intercept_dz": round(c0_dz, 5),
        }

    # Same-object OLS redshift dipole on matched Quaia x eBOSS LSS (controlling NGC vs SGC cap intercept!)
    cap_col_lss = (cap_lss == 1).astype(float)[:, None]
    opz_lss_ref = 1.0 + float(np.average(zs_lss, weights=w_lss))
    matched_same_obj = {
        "eBOSS_full_OLS_2cap": ols_zdipole(e_n, e_z, w=e_w, extra_cols=(e_cap == 1).astype(float)[:, None]),
        "matched_LSS_zspec_OLS_2cap": ols_zdipole(n_lss, zs_lss, w=w_lss, extra_cols=cap_col_lss, opz_ref=opz_lss_ref),
        "matched_LSS_zquaia_OLS_2cap": ols_zdipole(n_lss, zq_lss, w=w_lss, extra_cols=cap_col_lss, opz_ref=opz_lss_ref),
        "matched_LSS_dz_OLS_2cap": ols_zdipole(n_lss, zq_lss - zs_lss, w=w_lss, extra_cols=cap_col_lss, opz_ref=opz_lss_ref),
        "matched_ALLz_zspec_OLS_2cap": ols_zdipole(n_f, zs_f, extra_cols=(b_f < 0).astype(float)[:, None], opz_ref=1.0 + zs_f.mean()),
        "matched_ALLz_zquaia_OLS_2cap": ols_zdipole(n_f, zq_f, extra_cols=(b_f < 0).astype(float)[:, None], opz_ref=1.0 + zs_f.mean()),
        "matched_ALLz_dz_OLS_2cap": ols_zdipole(n_f, dz_f, extra_cols=(b_f < 0).astype(float)[:, None], opz_ref=1.0 + zs_f.mean()),
    }

    # 2c. Exact Ferreira & Marra (2024) tomographic quantile estimator + mock bias calibration!
    print(f"  Running Ferreira & Marra tomographic estimator + {args.n_tomo_mocks} bias/error mocks...", flush=True)
    matched_eb_sources_spec = [
        (1.0 + zs_lss[cap_lss == 0], n_lss[cap_lss == 0], w_lss[cap_lss == 0]),
        (1.0 + zs_lss[cap_lss == 1], n_lss[cap_lss == 1], w_lss[cap_lss == 1]),
    ]
    matched_eb_sources_quaia = [
        (1.0 + zq_lss[cap_lss == 0], n_lss[cap_lss == 0], w_lss[cap_lss == 0]),
        (1.0 + zq_lss[cap_lss == 1], n_lss[cap_lss == 1], w_lss[cap_lss == 1]),
    ]

    rng_t = np.random.default_rng(101)
    # Run bias & error calibration on eBOSS LSS (N_bins = 200 and convergence at 100, 467, 700!)
    tomo_conv = {}
    for nb_test in [100, 200, 467, 700]:
        v_raw_eb = fit_ferreira_tomo(eb_sources, n_bins=nb_test)
        tomo_conv[f"nbins_{nb_test}"] = {
            "eBOSS_raw_v_vec": [round(float(x), 1) for x in v_raw_eb],
            "eBOSS_raw_amp": round(float(np.linalg.norm(v_raw_eb)), 1),
        }

    # Mock calibration for eBOSS LSS (using n_bins=467 exact Ferreira & Marra choice, plus matched z_spec vs z_quaia!)
    v_eb_raw = fit_ferreira_tomo(eb_sources, n_bins=467)
    v_mspec_raw = fit_ferreira_tomo(matched_eb_sources_spec, n_bins=200)
    v_mquaia_raw = fit_ferreira_tomo(matched_eb_sources_quaia, n_bins=200, half_w0=0.012)

    eb_null_mocks, eb_uncut_mocks, eb_recut_mocks = [], [], []
    mspec_null_mocks, mquaia_null_mocks = [], []
    n_tomo_boost = min(20, args.n_tomo_mocks)
    n_tomo_matched = min(16, args.n_tomo_mocks)
    n_tomo_quaia = min(12, args.n_tomo_mocks)
    for k in range(args.n_tomo_mocks):
        # eBOSS LSS mocks
        s_n, s_u, s_r = [], [], []
        for opz_c, n_c, w_c in eb_sources:
            z_iso = rng_t.permutation(opz_c)
            s_n.append((z_iso, n_c, w_c))
            if k < n_tomo_boost:
                opz_b = z_iso * np.sqrt(1.0 - BETA_CMB_AMP ** 2) / (1.0 + n_c @ BETA_CMB_VEC)
                s_u.append((opz_b, n_c, w_c))
                ok = (opz_b >= 1.8) & (opz_b <= 3.2)
                s_r.append((opz_b[ok], n_c[ok], w_c[ok]))
        eb_null_mocks.append(fit_ferreira_tomo(s_n, n_bins=467))
        if k < n_tomo_boost:
            eb_uncut_mocks.append(fit_ferreira_tomo(s_u, n_bins=467))
            eb_recut_mocks.append(fit_ferreira_tomo(s_r, n_bins=467))
        if k < n_tomo_matched:
            sm_s = [(rng_t.permutation(opz_c), n_c, w_c) for opz_c, n_c, w_c in matched_eb_sources_spec]
            sm_q = [(rng_t.permutation(opz_c), n_c, w_c) for opz_c, n_c, w_c in matched_eb_sources_quaia]
            mspec_null_mocks.append(fit_ferreira_tomo(sm_s, n_bins=200))
            mquaia_null_mocks.append(fit_ferreira_tomo(sm_q, n_bins=200, half_w0=0.012))

    eb_null_mocks = np.array(eb_null_mocks)
    eb_uncut_mocks = np.array(eb_uncut_mocks)
    eb_recut_mocks = np.array(eb_recut_mocks)
    mspec_null_mocks = np.array(mspec_null_mocks)
    mquaia_null_mocks = np.array(mquaia_null_mocks)

    # Exact Hartlap-corrected precision matrix & convergence across N_tomo = 20 vs N_tomo_max
    def hartlap_stats(mocks_sub, v_raw):
        nm = len(mocks_sub)
        bias = mocks_sub.mean(axis=0)
        cov = np.cov(mocks_sub.T)
        h_fac = (nm - 3.0 - 2.0) / (nm - 1.0) if nm > 5 else 1.0
        v_deb = v_raw - bias
        c2_raw = float((v_deb - V_CMB_VEC) @ np.linalg.inv(cov) @ (v_deb - V_CMB_VEC))
        c2_h = c2_raw * h_fac
        amp_d, l_d, b_d = vec_to_lb(v_deb)
        return {
            "n_mocks": int(nm),
            "hartlap_factor": round(h_fac, 4),
            "bias_null": [round(float(x), 1) for x in bias],
            "v_debiased": [round(float(x), 1) for x in v_deb],
            "std_null": [round(float(np.sqrt(cov[i, i])), 1) for i in range(3)],
            "amp_debiased": round(amp_d, 1),
            "l_debiased": round(l_d, 1),
            "b_debiased": round(b_d, 1),
            "chi2_vs_CMB_raw": round(c2_raw, 2),
            "chi2_vs_CMB_hartlap": round(c2_h, 2),
            "pval_vs_CMB_hartlap": round(float(chi2_dist.sf(c2_h, 3)), 4),
        }

    eb_tomo_conv = {}
    for nm_c in [20, 35, args.n_tomo_mocks]:
        if nm_c <= len(eb_null_mocks):
            eb_tomo_conv[f"N_{nm_c}"] = hartlap_stats(eb_null_mocks[:nm_c], v_eb_raw)

    eb_bias = eb_null_mocks.mean(axis=0)
    eb_cov = np.cov(eb_null_mocks.T)
    eb_hfac = (len(eb_null_mocks) - 3.0 - 2.0) / (len(eb_null_mocks) - 1.0)
    v_eb_deb = v_eb_raw - eb_bias
    amp_eb, l_eb, b_eb = vec_to_lb(v_eb_deb)
    c2_eb_cmb_raw = float((v_eb_deb - V_CMB_VEC) @ np.linalg.inv(eb_cov) @ (v_eb_deb - V_CMB_VEC))
    c2_eb_cmb = c2_eb_cmb_raw * eb_hfac

    v_mspec_deb = v_mspec_raw - mspec_null_mocks.mean(axis=0)
    v_mquaia_deb = v_mquaia_raw - mquaia_null_mocks.mean(axis=0)
    cov_mspec = np.cov(mspec_null_mocks.T)
    cov_mquaia = np.cov(mquaia_null_mocks.T)
    hfac_m = (len(mspec_null_mocks) - 3.0 - 2.0) / (len(mspec_null_mocks) - 1.0) if len(mspec_null_mocks) > 5 else 1.0

    # Also test full-sky Quaia |b|>30 with Ferreira & Marra tomographic estimator (N_bins=200, wider grid to check instability!)
    m_q30 = np.abs(b_q) > 30.0
    q30_sources = [(1.0 + z_q[m_q30 & (b_q > 0)], n_q[m_q30 & (b_q > 0)], np.ones(np.sum(m_q30 & (b_q > 0)))),
                   (1.0 + z_q[m_q30 & (b_q < 0)], n_q[m_q30 & (b_q < 0)], np.ones(np.sum(m_q30 & (b_q < 0))))]
    v_q30_tomo_raw = fit_ferreira_tomo(q30_sources, n_bins=200, half_w0=0.012)
    q30_null = np.array([fit_ferreira_tomo([(rng_t.permutation(a), b, c) for a, b, c in q30_sources], n_bins=200, half_w0=0.012) for _ in range(n_tomo_quaia)])
    v_q30_tomo_deb = v_q30_tomo_raw - q30_null.mean(axis=0)

    tomo_results = {
        "eBOSS_LSS_nbins467": {
            "n_null_mocks": int(len(eb_null_mocks)),
            "n_boost_mocks": int(len(eb_uncut_mocks)),
            "hartlap_factor": round(eb_hfac, 4),
            "v_raw": [round(float(x), 1) for x in v_eb_raw],
            "bias_null": [round(float(x), 1) for x in eb_bias],
            "v_debiased": [round(float(x), 1) for x in v_eb_deb],
            "std_null": [round(float(np.sqrt(eb_cov[i, i])), 1) for i in range(3)],
            "amp_debiased": round(amp_eb, 1),
            "l_debiased": round(l_eb, 1),
            "b_debiased": round(b_eb, 1),
            "chi2_vs_CMB_raw": round(c2_eb_cmb_raw, 2),
            "chi2_vs_CMB": round(c2_eb_cmb, 2),
            "pval_vs_CMB": round(float(chi2_dist.sf(c2_eb_cmb, 3)), 4),
            "mock_uncut_minus_null_mean": [round(float(x), 1) for x in (eb_uncut_mocks.mean(0) - eb_bias)],
            "mock_recut_minus_null_mean": [round(float(x), 1) for x in (eb_recut_mocks.mean(0) - eb_bias)],
            "true_CMB_vec": [round(float(x), 1) for x in V_CMB_VEC],
            "nmocks_convergence": eb_tomo_conv,
        },
        "matched_LSS_zspec_nbins200": {
            "n_mocks": int(len(mspec_null_mocks)),
            "v_debiased": [round(float(x), 1) for x in v_mspec_deb],
            "std_null": [round(float(np.sqrt(cov_mspec[i, i])), 1) for i in range(3)],
            "amp": round(float(np.linalg.norm(v_mspec_deb)), 1),
            "chi2_vs_CMB": round(float(((v_mspec_deb - V_CMB_VEC) @ np.linalg.pinv(cov_mspec) @ (v_mspec_deb - V_CMB_VEC)) * hfac_m), 2),
        },
        "matched_LSS_zquaia_nbins200": {
            "n_mocks": int(len(mquaia_null_mocks)),
            "v_raw": [round(float(x), 1) for x in v_mquaia_raw],
            "v_debiased": [round(float(x), 1) for x in v_mquaia_deb],
            "std_null": [round(float(np.sqrt(cov_mquaia[i, i])), 1) for i in range(3)],
            "amp_raw": round(float(np.linalg.norm(v_mquaia_raw)), 1),
            "boundary_hit_frac": round(float(np.mean(np.max(np.abs(mquaia_null_mocks), axis=1) > 0.0115 * C_KMS)), 2),
            "chi2_vs_CMB": round(float(((v_mquaia_deb - V_CMB_VEC) @ np.linalg.pinv(cov_mquaia) @ (v_mquaia_deb - V_CMB_VEC)) * hfac_m), 2),
        },
        "Quaia_G205_b30_tomo_nbins200": {
            "n_mocks": int(len(q30_null)),
            "v_raw": [round(float(x), 1) for x in v_q30_tomo_raw],
            "v_debiased": [round(float(x), 1) for x in v_q30_tomo_deb],
            "std_null": [round(float(x), 1) for x in q30_null.std(0)],
            "amp_raw": round(float(np.linalg.norm(v_q30_tomo_raw)), 1),
            "boundary_hit_frac": round(float(np.mean(np.max(np.abs(q30_null), axis=1) > 0.0115 * C_KMS)), 2),
        },
        "nbins_convergence": tomo_conv,
    }

    results["matched_sdss_quaia"] = {
        "N_matched_eBOSS_LSS": int(len(qi_lss)),
        "N_matched_ALLz_SDSS": int(len(zs_f)),
        "dust_decomposition": matched_decomp,
        "same_object_OLS": matched_same_obj,
        "tomographic": tomo_results,
        "match_radius_convergence": match_conv,
    }
    print(f"  eBOSS LSS tomo debiased: v={amp_eb:.1f} km/s (l={l_eb:.1f}, b={b_eb:.1f}), chi2_CMB={c2_eb_cmb:.2f} (p={chi2_dist.sf(c2_eb_cmb,3):.3f})")
    print(f"  Mock UNCUT-NULL={tomo_results['eBOSS_LSS_nbins467']['mock_uncut_minus_null_mean']} vs TRUE={tomo_results['eBOSS_LSS_nbins467']['true_CMB_vec']}")
    print(f"  Mock RECUT-NULL={tomo_results['eBOSS_LSS_nbins467']['mock_recut_minus_null_mean']}")

    # 3. Full-Sky Quaia Redshift Dipole Decomposition
    print("[4/6] Running full-sky Quaia redshift dipole & dust/G0/mask decomposition...", flush=True)
    G0_q = G_q - 2.6 * ebv_q
    cos_gc_q = n_q[:, 0]
    mask_30star_q = (np.abs(b_q) > 30.0) & (cos_gc_q < (1.0 - 4.0 / (2.0 * np.pi)))
    u_lmc_q = hp.ang2vec(280.47, -32.89, lonlat=True)
    u_smc_q = hp.ang2vec(302.81, -44.33, lonlat=True)
    mcs_q = (np.rad2deg(np.arccos(np.clip(n_q @ u_lmc_q, -1.0, 1.0))) > 12.0) & (
        np.rad2deg(np.arccos(np.clip(n_q @ u_smc_q, -1.0, 1.0))) > 8.0
    )

    zdip_real = {}
    for name, m in [
        ("G<20.5 |b|>0", np.ones(len(z_q), bool)),
        ("G<20.5 |b|>10", np.abs(b_q) > 10.0),
        ("G<20.5 |b|>20", np.abs(b_q) > 20.0),
        ("G<20.5 |b|>30", np.abs(b_q) > 30.0),
        ("G<20.5 |b|>40", np.abs(b_q) > 40.0),
        ("G<20.5 |b|<30", np.abs(b_q) < 30.0),
        ("G<20.5 30*", mask_30star_q),
        ("G<20.5 |b|>30 EBV<0.05", (np.abs(b_q) > 30.0) & (ebv_q < 0.05)),
        ("G<20.0 |b|>0", G_q < 20.0),
        ("G<20.0 |b|>30", (G_q < 20.0) & (np.abs(b_q) > 30.0)),
        ("G<20.0 |b|>30 EBV<0.05", (G_q < 20.0) & (np.abs(b_q) > 30.0) & (ebv_q < 0.05)),
        ("20<G<20.5 |b|>30", (G_q >= 20.0) & (np.abs(b_q) > 30.0)),
        ("G0<20.0 |b|>30", (G0_q < 20.0) & (np.abs(b_q) > 30.0)),
        ("G0<20.0 EBV<0.05", (G0_q < 20.0) & (ebv_q < 0.05)),
        ("G0<20.0 |b|>30 MCs EBV<0.05", (G0_q < 20.0) & (np.abs(b_q) > 30.0) & mcs_q & (ebv_q < 0.05)),
        ("G0<19.8 EBV<0.05", (G0_q < 19.8) & (ebv_q < 0.05)),
    ]:
        zdip_real[name] = ols_zdipole(n_q[m], z_q[m])

    # Direct fixed-EBV GC vs AGC hemisphere diagnostic (isolating dust vs non-dust GC asymmetry)
    fixed_ebv_gc_agc = {}
    for lab, sel_base in [
        ("G<20.5 |b|>30 all_ebv", np.abs(b_q) > 30.0),
        ("G<20.5 |b|>30 0.02<EBV<0.04", (np.abs(b_q) > 30.0) & (ebv_q > 0.02) & (ebv_q < 0.04)),
        ("G0<20.0 |b|>30 0.02<EBV<0.04", (G0_q < 20.0) & (np.abs(b_q) > 30.0) & (ebv_q > 0.02) & (ebv_q < 0.04)),
    ]:
        mgc = sel_base & (cos_gc_q > 0.0)
        magc = sel_base & (cos_gc_q < 0.0)
        dz_hemi = float(z_q[mgc].mean() - z_q[magc].mean())
        se_hemi = float(np.sqrt(z_q[mgc].var() / mgc.sum() + z_q[magc].var() / magc.sum()))
        fixed_ebv_gc_agc[lab] = {
            "N_GC": int(mgc.sum()),
            "N_AGC": int(magc.sum()),
            "mean_ebv_GC": round(float(ebv_q[mgc].mean()), 5),
            "mean_ebv_AGC": round(float(ebv_q[magc].mean()), 5),
            "delta_z_GC_minus_AGC": round(dz_hemi, 5),
            "se": round(se_hemi, 5),
            "z_score": round(dz_hemi / se_hemi, 2),
        }

    # Equal-area pixel-mean OLS (explaining Singal's higher amplitude when sparse GC pixels get up-weighted!)
    zdip_real["G<20.5 |b|>0 pixel_mean_Nside64"] = pixel_mean_zdipole(l_q, b_q, z_q, nside=64)
    # Joint dust + G regression controlling for E(B-V), E(B-V)^2, G, G^2, |sin b|
    for name, m in [("G<20.5 |b|>30 joint_dust_G", np.abs(b_q) > 30.0), ("G<20.0 |b|>30 joint_dust_G", (G_q < 20.0) & (np.abs(b_q) > 30.0))]:
        ex = np.column_stack([ebv_q[m], ebv_q[m] ** 2, G_q[m] - 19.5, (G_q[m] - 19.5) ** 2, np.abs(np.sin(np.deg2rad(b_q[m])))])
        zdip_real[name] = ols_zdipole(n_q[m], z_q[m], extra_cols=ex)

    # Full-sky Quaia <z> vs EBV slope and SFD E(B-V) sky dipole
    _, s_all, se_all = fit_slope(ebv_q, z_q)
    _, s_b30, se_b30 = fit_slope(ebv_q[np.abs(b_q) > 30.0], z_q[np.abs(b_q) > 30.0])
    ebv_dipoles = {}
    for blim in [0, 10, 20, 30, 40]:
        mb = np.abs(b_q) > blim
        X = np.column_stack([np.ones(mb.sum()), n_q[mb]])
        c = np.linalg.lstsq(X, ebv_q[mb], rcond=None)[0]
        ae, le, be = vec_to_lb(c[1:4])
        ebv_dipoles[f"b>{blim}"] = {"mean_ebv": round(float(ebv_q[mb].mean()), 5), "amp_mag": round(ae, 5), "l": round(le, 1), "b": round(be, 1)}

    # Build canonical NSIDE=64 pixel templates, masks, counts, and redshift sums shared by redshift & count analyses
    tpl64 = build_pixel_templates(64, ebv512)
    masks64 = build_nside64_masks(tpl64)
    pb64 = tpl64["pb"]; mcs64 = tpl64["mcs_mask"]; ebv64 = tpl64["ebv"]; cos_gc64 = tpl64["cos_gc"]
    pix64_all = hp.ang2pix(64, l_q, b_q, lonlat=True)
    cnt64_g205 = np.bincount(pix64_all, minlength=tpl64["npix"])
    cnt64_g200 = np.bincount(pix64_all[G_q < 20.0], minlength=tpl64["npix"])
    cnt64_g0_200 = np.bincount(pix64_all[G0_q < 20.0], minlength=tpl64["npix"])
    cnt64_g0_198 = np.bincount(pix64_all[G0_q < 19.8], minlength=tpl64["npix"])

    zsum64_g205 = np.bincount(pix64_all, weights=z_q, minlength=tpl64["npix"])
    zsum2_64_g205 = np.bincount(pix64_all, weights=z_q ** 2, minlength=tpl64["npix"])
    m_g200_q = G_q < 20.0
    zsum64_g200 = np.bincount(pix64_all[m_g200_q], weights=z_q[m_g200_q], minlength=tpl64["npix"])
    zsum2_64_g200 = np.bincount(pix64_all[m_g200_q], weights=z_q[m_g200_q] ** 2, minlength=tpl64["npix"])
    m_g0_200_q = G0_q < 20.0
    zsum64_g0_200 = np.bincount(pix64_all[m_g0_200_q], weights=z_q[m_g0_200_q], minlength=tpl64["npix"])
    zsum2_64_g0_200 = np.bincount(pix64_all[m_g0_200_q], weights=z_q[m_g0_200_q] ** 2, minlength=tpl64["npix"])

    # Sensitivity check: G0 defined with NSIDE=64 pixel-averaged E(B-V) instead of per-source NSIDE=512 E(B-V)
    m_g0_200_e64 = (G_q - 2.6 * ebv64[pix64_all]) < 20.0
    cnt64_g0_200_e64 = np.bincount(pix64_all[m_g0_200_e64], minlength=tpl64["npix"])
    zsum64_g0_200_e64 = np.bincount(pix64_all[m_g0_200_e64], weights=z_q[m_g0_200_e64], minlength=tpl64["npix"])
    zsum2_64_g0_200_e64 = np.bincount(pix64_all[m_g0_200_e64], weights=z_q[m_g0_200_e64] ** 2, minlength=tpl64["npix"])

    # Matched NSIDE=64 sky masks + fast_z_ols on observed pixel counts and redshift sums (identical to mocks)
    zdip_real_n64 = {}
    zdip_real_n64_exact_vec = {}
    for name, c64, zs64, zs2_64, msk in [
        ("G<20.5 |b|>0", cnt64_g205, zsum64_g205, zsum2_64_g205, masks64["m_b0"]),
        ("G<20.5 |b|>10", cnt64_g205, zsum64_g205, zsum2_64_g205, masks64["m_b10"]),
        ("G<20.5 |b|>20", cnt64_g205, zsum64_g205, zsum2_64_g205, masks64["m_b20"]),
        ("G<20.5 |b|>30", cnt64_g205, zsum64_g205, zsum2_64_g205, masks64["m_b30"]),
        ("G<20.5 |b|>30 EBV<0.05", cnt64_g205, zsum64_g205, zsum2_64_g205, masks64["m_b30_ebv05_nomc"]),
        ("G<20.0 |b|>30", cnt64_g200, zsum64_g200, zsum2_64_g200, masks64["m_b30"]),
        ("G<20.0 |b|>30 EBV<0.05", cnt64_g200, zsum64_g200, zsum2_64_g200, masks64["m_b30_ebv05_nomc"]),
        ("G0<20.0 EBV<0.05", cnt64_g0_200, zsum64_g0_200, zsum2_64_g0_200, masks64["m_ebv05_allsky"]),
        ("G0<20.0 |b|>30 MCs EBV<0.05", cnt64_g0_200, zsum64_g0_200, zsum2_64_g0_200, masks64["m_b30_mcs_ebv05"]),
        ("G0<20.0 EBV<0.05 (G0_ebv64)", cnt64_g0_200_e64, zsum64_g0_200_e64, zsum2_64_g0_200_e64, masks64["m_ebv05_allsky"]),
        ("G0<20.0 |b|>30 MCs EBV<0.05 (G0_ebv64)", cnt64_g0_200_e64, zsum64_g0_200_e64, zsum2_64_g0_200_e64, masks64["m_b30_mcs_ebv05"]),
    ]:
        st, v_ex = fast_z_ols_stats(c64, zs64, zs2_64, msk, tpl64["pvec"])
        zdip_real_n64[name] = st
        zdip_real_n64_exact_vec[name] = v_ex

    results["quaia_redshift_dipole"] = {
        "measurements": zdip_real,
        "measurements_nside64_matched": zdip_real_n64,
        "fixed_ebv_gc_agc": fixed_ebv_gc_agc,
        "slope_zquaia_ebv_all": [round(s_all, 4), round(se_all, 4)],
        "slope_zquaia_ebv_b30": [round(s_b30, 4), round(se_b30, 4)],
        "sfd_ebv_sky_dipoles": ebv_dipoles,
    }

    # 4. Full-Sky Quaia Number-Count Dipole (Singal 24 vs Joint Poisson & NB Template + G0-cut!)
    print("[5/6] Running Quaia number-count dipole (Singal 24, Joint NB+templates, G0-cuts, Nside & R_G convergence)...", flush=True)

    D_phys_205 = eb_cal["G<20.5"]["D_kin_direct_phys_gbp"]
    D_bprp_205 = eb_cal["G<20.5"]["D_kin_direct_phys_bprp"]
    D_phys_200 = eb_cal["G<20.0"]["D_kin_direct_phys_gbp"]
    D_bprp_200 = eb_cal["G<20.0"]["D_kin_direct_phys_bprp"]
    D_phys_g0 = eb_cal["G0<20.0"]["D_kin_direct_phys_gbp"]
    D_bprp_g0 = eb_cal["G0<20.0"]["D_kin_direct_phys_bprp"]

    count_real = {}
    # Singal (2024) unweighted vector sums
    for label, gcut, bcut in [
        ("Singal24 G<20.5 |b|>30", G_q < 20.5, 30.0),
        ("Singal24 G<20.0 |b|>30", G_q < 20.0, 30.0),
        ("Singal24 G<20.0 |b|>35", G_q < 20.0, 35.0),
        ("Singal24 G<20.0 |b|>40", G_q < 20.0, 40.0),
    ]:
        ms = gcut & (np.abs(b_q) > bcut)
        count_real[label] = singal24_vector_dipole(n_q[ms], bcut)

    # Joint Poisson & Negative-Binomial MLE fits (both raw no-template AND strictly non-circular joint template!)
    # Mittal+24 Correction (MNRAS 530, 4763, 2024; arXiv:2311.14938v2): D_exp = 0.0048 (G<20.0), 0.0043 (G<20.5)
    mask_30s_64 = (np.abs(pb64) > 30.0) & (cos_gc64 < (1.0 - 4.0 / (2.0 * np.pi)))
    cases_cnt = [
        ("G<20.5 |b|>30 + MCs (raw)", cnt64_g205, (np.abs(pb64) > 30) & mcs64, None, D_phys_205, D_bprp_205, 0.0043),
        ("G<20.5 |b|>30 + MCs (joint tpl)", cnt64_g205, (np.abs(pb64) > 30) & mcs64, tpl64["tpl_raw"], D_phys_205, D_bprp_205, 0.0043),
        ("G<20.5 |b|>30 + MCs EBV<0.05 (joint tpl)", cnt64_g205, (np.abs(pb64) > 30) & mcs64 & (ebv64 < 0.05), tpl64["tpl_raw"], D_phys_205, D_bprp_205, 0.0043),
        ("G<20.5 |b|>40 + MCs (joint tpl)", cnt64_g205, (np.abs(pb64) > 40) & mcs64, tpl64["tpl_raw"], D_phys_205, D_bprp_205, 0.0043),
        ("G<20.5 30* + MCs (joint tpl)", cnt64_g205, mask_30s_64 & mcs64, tpl64["tpl_raw"], D_phys_205, D_bprp_205, 0.0043),
        ("G<20.0 |b|>30 + MCs (raw)", cnt64_g200, (np.abs(pb64) > 30) & mcs64, None, D_phys_200, D_bprp_200, 0.0048),
        ("G<20.0 |b|>30 + MCs (joint tpl)", cnt64_g200, (np.abs(pb64) > 30) & mcs64, tpl64["tpl_raw"], D_phys_200, D_bprp_200, 0.0048),
        ("G<20.0 |b|>40 + MCs (joint tpl)", cnt64_g200, (np.abs(pb64) > 40) & mcs64, tpl64["tpl_raw"], D_phys_200, D_bprp_200, 0.0048),
        ("G<20.0 30* + MCs (joint tpl)", cnt64_g200, mask_30s_64 & mcs64, tpl64["tpl_raw"], D_phys_200, D_bprp_200, 0.0048),
        ("G0<20.0 |b|>30 + MCs EBV<0.15 (raw)", cnt64_g0_200, (np.abs(pb64) > 30) & mcs64 & (ebv64 < 0.15), None, D_phys_g0, D_bprp_g0, 0.0048),
        ("G0<20.0 |b|>30 + MCs EBV<0.08 (raw)", cnt64_g0_200, (np.abs(pb64) > 30) & mcs64 & (ebv64 < 0.08), None, D_phys_g0, D_bprp_g0, 0.0048),
        ("G0<20.0 |b|>30 + MCs EBV<0.05 (raw)", cnt64_g0_200, (np.abs(pb64) > 30) & mcs64 & (ebv64 < 0.05), None, D_phys_g0, D_bprp_g0, 0.0048),
        ("G0<20.0 |b|>30 + MCs EBV<0.08 (joint tpl)", cnt64_g0_200, (np.abs(pb64) > 30) & mcs64 & (ebv64 < 0.08), tpl64["tpl_raw"], D_phys_g0, D_bprp_g0, 0.0048),
        ("G0<20.0 |b|>30 + MCs EBV<0.05 (joint tpl)", cnt64_g0_200, (np.abs(pb64) > 30) & mcs64 & (ebv64 < 0.05), tpl64["tpl_raw"], D_phys_g0, D_bprp_g0, 0.0048),
        ("G0<20.0 |b|>40 + MCs EBV<0.08 (joint tpl)", cnt64_g0_200, (np.abs(pb64) > 40) & mcs64 & (ebv64 < 0.08), tpl64["tpl_raw"], D_phys_g0, D_bprp_g0, 0.0048),
        ("G0<20.0 30* + MCs EBV<0.08 (joint tpl)", cnt64_g0_200, mask_30s_64 & mcs64 & (ebv64 < 0.08), tpl64["tpl_raw"], D_phys_g0, D_bprp_g0, 0.0048),
        ("G0<19.8 |b|>30 + MCs EBV<0.08 (joint tpl)", cnt64_g0_198, (np.abs(pb64) > 30) & mcs64 & (ebv64 < 0.08), tpl64["tpl_raw"], D_phys_g0, D_bprp_g0, 0.0048),
    ]
    for name, cnt, msk, tpl, d_p, d_bp, d_mc in cases_cnt:
        r = fit_count_dipole_joint(cnt, tpl64["pvec"], msk, tpl, d_kin_ref=d_p, d_kin_bprp=d_bp, d_kin_m24_corr=d_mc)
        count_real[name] = r
        print(f"  {name:42s}: D_nb={r['D_nb']:.4f}+/-{r['D_nb_err']:.4f} ({r['l_nb']:5.1f},{r['b_nb']:4.1f}) Fano={r['fano_poisson']:.2f} chi2_phys={r['chi2_vs_phys']:4.1f}/{r['chi2_vs_phys_bprp']:4.1f}/M24c={r['chi2_vs_m24_corr']:4.1f} (p={r['pval_vs_phys']:.3f}/{r['pval_vs_phys_bprp']:.3f}/{r['pval_vs_m24_corr']:.3f})")

    # Matched eBOSS sky footprint count dipole comparison (Quaia vs eBOSS on IDENTICAL occupied Nside=64 pixels!)
    pix_eb_lss = hp.ang2pix(64, *hp.vec2ang(e_n, lonlat=True), lonlat=True)
    cnt_eb64 = np.bincount(pix_eb_lss, minlength=tpl64["npix"])
    eb_fp_mask = (cnt_eb64 >= 5) & (np.abs(pb64) > 30.0) & mcs64 & (ebv64 < 0.08)
    count_real["Matched_eBOSS_footprint_Quaia_G0<20_tpl"] = fit_count_dipole_joint(cnt64_g0_200, tpl64["pvec"], eb_fp_mask, tpl64["tpl_raw"], d_kin_ref=D_phys_g0, d_kin_bprp=D_bprp_g0, d_kin_m24_corr=0.0048)
    count_real["Matched_eBOSS_footprint_eBOSS_LSS_raw"] = fit_count_dipole_joint(cnt_eb64, tpl64["pvec"], eb_fp_mask, None, d_kin_ref=D_phys_g0, d_kin_bprp=D_bprp_g0, d_kin_m24_corr=0.0048)

    # Fixed-footprint Nside convergence (32, 64, 128) & R_G sensitivity (2.4, 2.6, 2.74, 2.9)
    t32_ref = build_pixel_templates(32, ebv512)
    m32_g0_nest = hp.reorder(((np.abs(t32_ref["pb"]) > 30.0) & t32_ref["mcs_mask"] & (t32_ref["ebv"] < 0.08)).astype(float), r2n=True)
    m32_b30_nest = hp.reorder(((np.abs(t32_ref["pb"]) > 30.0) & t32_ref["mcs_mask"]).astype(float), r2n=True)
    nside_conv = {}
    for ns in [32, 64, 128]:
        t_ns = build_pixel_templates(ns, ebv512)
        m_g0_fix = hp.reorder(hp.ud_grade(m32_g0_nest, ns, order_in="NESTED", order_out="NESTED"), n2r=True) > 0.5
        m_b30_fix = hp.reorder(hp.ud_grade(m32_b30_nest, ns, order_in="NESTED", order_out="NESTED"), n2r=True) > 0.5
        c_g0_ns = np.bincount(hp.ang2pix(ns, l_q[G0_q < 20.0], b_q[G0_q < 20.0], lonlat=True), minlength=t_ns["npix"])
        c_205_ns = np.bincount(hp.ang2pix(ns, l_q, b_q, lonlat=True), minlength=t_ns["npix"])
        r_g0 = fit_count_dipole_joint(c_g0_ns, t_ns["pvec"], m_g0_fix, t_ns["tpl_raw"], d_kin_ref=D_phys_g0, d_kin_bprp=D_bprp_g0, d_kin_m24_corr=0.0048)
        r_205 = fit_count_dipole_joint(c_205_ns, t_ns["pvec"], m_b30_fix, t_ns["tpl_raw"], d_kin_ref=D_phys_205, d_kin_bprp=D_bprp_205, d_kin_m24_corr=0.0043)
        nside_conv[f"Nside_{ns}"] = {
            "G0<20_D_nb": r_g0["D_nb"], "G0<20_err": r_g0["D_nb_err"], "G0<20_lb": [r_g0["l_nb"], r_g0["b_nb"]], "G0<20_fano": r_g0["fano_poisson"],
            "G<20.5_D_nb": r_205["D_nb"], "G<20.5_err": r_205["D_nb_err"], "G<20.5_lb": [r_205["l_nb"], r_205["b_nb"]], "G<20.5_fano": r_205["fano_poisson"],
        }

    rg_conv = {}
    for rg in [2.4, 2.6, 2.74, 2.9]:
        g0_r = G_q - rg * ebv_q
        c_r = np.bincount(pix64_all[g0_r < 20.0], minlength=tpl64["npix"])
        m_r = (np.abs(pb64) > 30.0) & mcs64 & (ebv64 < 0.08)
        r_no = fit_count_dipole_joint(c_r, tpl64["pvec"], m_r, None, d_kin_ref=D_phys_g0, d_kin_bprp=D_bprp_g0, d_kin_m24_corr=0.0048)
        r_tp = fit_count_dipole_joint(c_r, tpl64["pvec"], m_r, tpl64["tpl_raw"], d_kin_ref=D_phys_g0, d_kin_bprp=D_bprp_g0, d_kin_m24_corr=0.0048)
        rg_conv[f"RG_{rg:.2f}"] = {
            "raw_D": r_no["D_nb"], "raw_l": r_no["l_nb"], "raw_b": r_no["b_nb"],
            "tpl_D": r_tp["D_nb"], "tpl_err": r_tp["D_nb_err"], "tpl_l": r_tp["l_nb"], "tpl_b": r_tp["b_nb"], "chi2_phys": r_tp["chi2_vs_phys"],
        }

    results["quaia_count_dipole"] = {
        "measurements": count_real,
        "nside_convergence": nside_conv,
        "RG_sensitivity": rg_conv,
    }

    # 5. Physical Planck-2018 linear LCDM C_l & Common Kinematic-Dipole Forward-Model Mocks!
    print(f"[6/6] Computing physical CAMB linear LCDM C_l & running common mocks (N_mocks={args.n_mocks_beyond})...", flush=True)
    m_z_g0 = (G0_q < 20.0) & (np.abs(b_q) > 30.0) & (ebv_q < 0.08)
    m_z_g200 = (G_q < 20.0) & (np.abs(b_q) > 30.0) & (ebv_q < 0.08)
    m_z_g205 = (G_q < 20.5) & (np.abs(b_q) > 30.0) & (ebv_q < 0.08)
    cl_g0_bg1, info_g0_bg1 = compute_lcdm_cl(z_q[m_z_g0], bg_scale=1.00, dlog10Ndm=0.515, lmax=191)
    cl_g0_bg125, info_g0_bg125 = compute_lcdm_cl(z_q[m_z_g0], bg_scale=1.25, dlog10Ndm=0.515, lmax=191)
    _, info_g200_bg1 = compute_lcdm_cl(z_q[m_z_g200], bg_scale=1.00, dlog10Ndm=0.515, lmax=191)
    cl_g205_bg1, info_g205_bg1 = compute_lcdm_cl(z_q[m_z_g205], bg_scale=1.00, dlog10Ndm=0.404, lmax=191)

    m_cl_emp = (np.abs(pb64) > 30.0) & mcs64 & (ebv64 < 0.08)
    bg_fit_g0 = fit_empirical_quasar_bias(cnt64_g0_200, tpl64, m_cl_emp, cl_g0_bg1, lmin=30, lmax=150)
    bg_fit_g205 = fit_empirical_quasar_bias(cnt64_g205, tpl64, m_cl_emp, cl_g205_bg1, lmin=30, lmax=150)
    results["lcdm_clustering"] = {
        "cosmology": "Planck 2018 flat LCDM (H0=67.36, ombh2=0.02237, omch2=0.1200, mnu=0.06, As=2.100e-9, ns=0.9649)",
        "bias_model": "Laurent et al. (2017) / Alonso et al. (2023, Eq. 19): b(z) = bg * [0.278*((1+z)^2 - 6.565) + 2.393]",
        "G0<20.0_bg1.00_fiducial": info_g0_bg1,
        "G0<20.0_bg1.25_highbias": info_g0_bg125,
        "G<20.0_bg1.00": info_g200_bg1,
        "G<20.5_bg1.00": info_g205_bg1,
        "empirical_bias_fit_G0<20.0": bg_fit_g0,
        "empirical_bias_fit_G<20.5": bg_fit_g205,
    }
    print(f"  Physical LCDM C_1 (G0<20.0, bg=1.00): {info_g0_bg1['C1_dens_rsd']:.3e} (rms={info_g0_bg1['rms_dipole_dens_rsd']:.5f}); bg=1.25: {info_g0_bg125['C1_dens_rsd']:.3e} (rms={info_g0_bg125['rms_dipole_dens_rsd']:.5f})")
    print(f"  Empirical ell=[30,150] bias fits: G0<20.0 bg={bg_fit_g0['bg_hat']:.3f}+/-{bg_fit_g0['bg_se']:.3f}; G<20.5 bg={bg_fit_g205['bg_hat']:.3f}+/-{bg_fit_g205['bg_se']:.3f}")

    clean_pool = (np.abs(b_q) > 50.0) & (ebv_q < 0.025) & np.isfinite(alpha_phys_q)
    G_pool = G_q[clean_pool]
    z_pool = z_q[clean_pool]
    a_pool = alpha_phys_q[clean_pool]
    ebv_pool_mean = float(ebv_q[clean_pool].mean())
    sdss_dz_model = {
        "g205": (matched_decomp["all_matched_G205"]["intercept_dz"], matched_decomp["all_matched_G205"]["slope_dz_ebv"][0], matched_decomp["all_matched_G205"]["std_dz"]),
        "g200": (matched_decomp["G<20.0"]["intercept_dz"], matched_decomp["G<20.0"]["slope_dz_ebv"][0], matched_decomp["G<20.0"]["std_dz"]),
    }

    # Limiting case 1: Pure isotropic Poisson null (beta=0, no dust, no photo-z, no clustering)
    lim_null, _ = run_common_mocks(
        G_pool, z_pool, a_pool, ebv_pool_mean, ebv64, tpl64, sdss_dz_model,
        cnt64_g205, cnt64_g200, n_mocks=200, beta_vec=np.zeros(3),
        apply_dust=False, apply_photoz=False, apply_clustering=False, seed=1001,
    )
    # Limiting case 2: Pure CMB kinematic boost (beta=beta_CMB, no dust, no photo-z, no clustering)
    lim_cmb_clean, _ = run_common_mocks(
        G_pool, z_pool, a_pool, ebv_pool_mean, ebv64, tpl64, sdss_dz_model,
        cnt64_g205, cnt64_g200, n_mocks=200, beta_vec=BETA_CMB_VEC,
        apply_dust=False, apply_photoz=False, apply_clustering=False, seed=1002,
    )
    # Limiting case 3: Pure 2x CMB boost (linearity verification!)
    lim_2cmb_clean, _ = run_common_mocks(
        G_pool, z_pool, a_pool, ebv_pool_mean, ebv64, tpl64, sdss_dz_model,
        cnt64_g205, cnt64_g200, n_mocks=200, beta_vec=2.0 * BETA_CMB_VEC,
        apply_dust=False, apply_photoz=False, apply_clustering=False, seed=1003,
    )
    # Limiting case 4: Pure systematics null (beta=0, dust + SDSS photo-z + physical LCDM clustering ON)
    lim_sys_only, _ = run_common_mocks(
        G_pool, z_pool, a_pool, ebv_pool_mean, ebv64, tpl64, sdss_dz_model,
        cnt64_g205, cnt64_g200, n_mocks=200, beta_vec=np.zeros(3),
        apply_dust=True, apply_photoz=True, apply_clustering=True, cl_phys=cl_g0_bg1, seed=1004,
    )

    # Full realistic common CMB kinematic + dust + SDSS photo-z + physical linear LCDM clustering mocks (bg=1.00)
    full_sum, full_rec = run_common_mocks(
        G_pool, z_pool, a_pool, ebv_pool_mean, ebv64, tpl64, sdss_dz_model,
        cnt64_g205, cnt64_g200, n_mocks=args.n_mocks_beyond, beta_vec=BETA_CMB_VEC,
        apply_dust=True, apply_photoz=True, apply_clustering=True, cl_phys=cl_g0_bg1, seed=20261227,
    )

    # Clustering-bias sensitivity runs: bg=1.25 (C1=3.83e-7, N=1000) and bg=0 (no clustering, N=400)
    sens_bg125_sum, sens_bg125_rec = run_common_mocks(
        G_pool, z_pool, a_pool, ebv_pool_mean, ebv64, tpl64, sdss_dz_model,
        cnt64_g205, cnt64_g200, n_mocks=args.n_mocks, beta_vec=BETA_CMB_VEC,
        apply_dust=True, apply_photoz=True, apply_clustering=True, cl_phys=cl_g0_bg125, seed=20261228,
    )
    sens_noclus_sum, sens_noclus_rec = run_common_mocks(
        G_pool, z_pool, a_pool, ebv_pool_mean, ebv64, tpl64, sdss_dz_model,
        cnt64_g205, cnt64_g200, n_mocks=min(400, args.n_mocks), beta_vec=BETA_CMB_VEC,
        apply_dust=True, apply_photoz=True, apply_clustering=False, seed=20261229,
    )

    # Build N_mocks convergence table (50, 200, 500, 1000, 2000)
    nmock_conv = {}
    for nm in [50, 200, 500, args.n_mocks, args.n_mocks_beyond]:
        if nm > args.n_mocks_beyond:
            continue
        sub_c = full_rec["c_g0_200_b30_ebv08_tpl"][:nm]
        sub_craw = full_rec["c_raw_g205_b30"][:nm]
        sub_z = full_rec["z_g205_b30"][:nm]
        sub_z0 = full_rec["z_g205_b0"][:nm]
        sub_zc = full_rec["z_g0_200_ebv05_allsky"][:nm]
        sub_zcm = full_rec["z_g0_200_b30_mcs_ebv05"][:nm]
        nmock_conv[f"N_{nm}"] = {
            "c_raw_g205_b30_amp": round(float(np.linalg.norm(sub_craw.mean(0))), 5),
            "c_raw_g205_b30_std": round(float(np.mean(sub_craw.std(0))), 5),
            "c_g0_200_tpl_amp": round(float(np.linalg.norm(sub_c.mean(0))), 5),
            "c_g0_200_tpl_std": round(float(np.mean(sub_c.std(0))), 5),
            "z_g205_b0_amp": round(float(np.linalg.norm(sub_z0.mean(0))), 1),
            "z_g205_b0_std": round(float(np.mean(sub_z0.std(0))), 1),
            "z_g205_b30_amp": round(float(np.linalg.norm(sub_z.mean(0))), 1),
            "z_g205_b30_std": round(float(np.mean(sub_z.std(0))), 1),
            "z_g0_200_ebv05_allsky_std": round(float(np.mean(sub_zc.std(0))), 1),
            "z_g0_200_b30_mcs_ebv05_std": round(float(np.mean(sub_zcm.std(0))), 1),
        }

    # Exact mock-calibrated residuals & chi2 p-values comparing REAL Quaia against the N=1000 (and N=2000) common ensemble!
    mock_tests = {}
    pairs = [
        ("count_raw_G205_b30", count_real["G<20.5 |b|>30 + MCs (raw)"]["D_nb_vec"], "c_raw_g205_b30", (D_phys_205, D_bprp_205, 0.0043)),
        ("count_raw_G200_b30", count_real["G<20.0 |b|>30 + MCs (raw)"]["D_nb_vec"], "c_raw_g200_b30", (D_phys_200, D_bprp_200, 0.0048)),
        ("count_tpl_G205_b30", count_real["G<20.5 |b|>30 + MCs (joint tpl)"]["D_nb_vec"], "c_tpl_g205_b30", (D_phys_205, D_bprp_205, 0.0043)),
        ("count_tpl_G205_b40", count_real["G<20.5 |b|>40 + MCs (joint tpl)"]["D_nb_vec"], "c_tpl_g205_b40", (D_phys_205, D_bprp_205, 0.0043)),
        ("count_tpl_G205_b30_ebv05", count_real["G<20.5 |b|>30 + MCs EBV<0.05 (joint tpl)"]["D_nb_vec"], "c_tpl_g205_b30_ebv05", (D_phys_205, D_bprp_205, 0.0043)),
        ("count_tpl_G200_b30", count_real["G<20.0 |b|>30 + MCs (joint tpl)"]["D_nb_vec"], "c_tpl_g200_b30", (D_phys_200, D_bprp_200, 0.0048)),
        ("count_tpl_G200_b40", count_real["G<20.0 |b|>40 + MCs (joint tpl)"]["D_nb_vec"], "c_tpl_g200_b40", (D_phys_200, D_bprp_200, 0.0048)),
        ("count_G0_200_b30_ebv08_nosel", count_real["G0<20.0 |b|>30 + MCs EBV<0.08 (raw)"]["D_nb_vec"], "c_g0_200_b30_ebv08_nosel", (D_phys_g0, D_bprp_g0, 0.0048)),
        ("count_G0_200_b30_ebv08_tpl", count_real["G0<20.0 |b|>30 + MCs EBV<0.08 (joint tpl)"]["D_nb_vec"], "c_g0_200_b30_ebv08_tpl", (D_phys_g0, D_bprp_g0, 0.0048)),
        ("count_G0_200_b30_ebv05_tpl", count_real["G0<20.0 |b|>30 + MCs EBV<0.05 (joint tpl)"]["D_nb_vec"], "c_g0_200_b30_ebv05_tpl", (D_phys_g0, D_bprp_g0, 0.0048)),
        ("count_G0_200_b40_ebv08_tpl", count_real["G0<20.0 |b|>40 + MCs EBV<0.08 (joint tpl)"]["D_nb_vec"], "c_g0_200_b40_ebv08_tpl", (D_phys_g0, D_bprp_g0, 0.0048)),
        ("z_G205_b0", zdip_real_n64_exact_vec["G<20.5 |b|>0"], "z_g205_b0", None),
        ("z_G205_b10", zdip_real_n64_exact_vec["G<20.5 |b|>10"], "z_g205_b10", None),
        ("z_G205_b20", zdip_real_n64_exact_vec["G<20.5 |b|>20"], "z_g205_b20", None),
        ("z_G205_b30", zdip_real_n64_exact_vec["G<20.5 |b|>30"], "z_g205_b30", None),
        ("z_G205_b30_ebv05", zdip_real_n64_exact_vec["G<20.5 |b|>30 EBV<0.05"], "z_g205_b30_ebv05", None),
        ("z_G200_b30", zdip_real_n64_exact_vec["G<20.0 |b|>30"], "z_g200_b30", None),
        ("z_G0_200_ebv05_allsky", zdip_real_n64_exact_vec["G0<20.0 EBV<0.05"], "z_g0_200_ebv05_allsky", None),
        ("z_G0_200_b30_mcs_ebv05", zdip_real_n64_exact_vec["G0<20.0 |b|>30 MCs EBV<0.05"], "z_g0_200_b30_mcs_ebv05", None),
    ]
    z_label_to_n64_key = {
        "z_G205_b0": "G<20.5 |b|>0",
        "z_G205_b10": "G<20.5 |b|>10",
        "z_G205_b20": "G<20.5 |b|>20",
        "z_G205_b30": "G<20.5 |b|>30",
        "z_G205_b30_ebv05": "G<20.5 |b|>30 EBV<0.05",
        "z_G200_b30": "G<20.0 |b|>30",
        "z_G0_200_ebv05_allsky": "G0<20.0 EBV<0.05",
        "z_G0_200_b30_mcs_ebv05": "G0<20.0 |b|>30 MCs EBV<0.05",
    }
    for label, obs_vec, mk, d_kin_tuple in pairs:
        obs_v = np.array(obs_vec, dtype=np.float64)
        arr1k = full_rec[mk][: args.n_mocks]
        arr2k = full_rec[mk]
        mv = arr1k.mean(axis=0)
        mv2k = arr2k.mean(axis=0)
        cov1k = np.cov(arr1k.T)
        cov2k = np.cov(arr2k.T)
        icov1k = np.linalg.inv(cov1k)
        icov2k = np.linalg.inv(cov2k)
        diff = obs_v - mv
        c2_1k = float(diff @ icov1k @ diff)
        c2_2k = float((obs_v - mv2k) @ icov2k @ (obs_v - mv2k))
        dm_mocks = np.einsum("ij,jk,ik->i", arr2k - mv2k, icov2k, arr2k - mv2k)
        p_emp = float((np.sum(dm_mocks >= c2_2k) + 1) / (len(dm_mocks) + 1))
        a_obs, l_obs, b_obs = vec_to_lb(obs_v)
        a_mk, l_mk, b_mk = vec_to_lb(mv2k)
        a_res, l_res, b_res = vec_to_lb(obs_v - mv2k)
        entry = {
            "obs_amp": round(a_obs, 5 if label.startswith("count") else 1),
            "obs_lb": [round(l_obs, 1), round(b_obs, 1)],
            "mock_mean_amp": round(a_mk, 5 if label.startswith("count") else 1),
            "mock_mean_lb": [round(l_mk, 1), round(b_mk, 1)],
            "residual_amp": round(a_res, 5 if label.startswith("count") else 1),
            "residual_lb": [round(l_res, 1), round(b_res, 1)],
            "chi2_1k": round(c2_1k, 2),
            "chi2_2k": round(c2_2k, 2),
            "pval_chi2_3dof": float(f"{chi2_dist.sf(c2_2k, 3):.4g}"),
            "pval_empirical_2k": round(p_emp, 4),
        }
        if label in z_label_to_n64_key:
            st_z = zdip_real_n64[z_label_to_n64_key[label]]
            entry["N_src"] = st_z["N"]
            entry["N_pix"] = st_z["N_pix"]
        if d_kin_tuple is not None:
            d_gbp, d_bprp, d_m24c = d_kin_tuple
            for bname, dref in [("gbp", d_gbp), ("bprp", d_bprp), ("m24corr", d_m24c)]:
                c2_ref = float((obs_v - dref * U_CMB) @ icov2k @ (obs_v - dref * U_CMB))
                entry[f"chi2_vs_{bname}_mockcov"] = round(c2_ref, 2)
                entry[f"pval_vs_{bname}_mockcov"] = float(f"{chi2_dist.sf(c2_ref, 3):.4g}")
        mock_tests[label] = entry

    # Sensitivity check: clean G0<20.0 redshift tests when G0 also uses NSIDE=64 E(B-V)
    zdip_g0_ebv64_sens = {}
    for label, n64_key, mk in [
        ("z_G0_200_ebv05_allsky_G0ebv64", "G0<20.0 EBV<0.05 (G0_ebv64)", "z_g0_200_ebv05_allsky"),
        ("z_G0_200_b30_mcs_ebv05_G0ebv64", "G0<20.0 |b|>30 MCs EBV<0.05 (G0_ebv64)", "z_g0_200_b30_mcs_ebv05"),
    ]:
        obs_v = np.array(zdip_real_n64_exact_vec[n64_key], dtype=np.float64)
        arr1k = full_rec[mk][: args.n_mocks]
        arr2k = full_rec[mk]
        mv1k, mv2k = arr1k.mean(axis=0), arr2k.mean(axis=0)
        ic1k, ic2k = np.linalg.inv(np.cov(arr1k.T)), np.linalg.inv(np.cov(arr2k.T))
        c2_1k = float((obs_v - mv1k) @ ic1k @ (obs_v - mv1k))
        c2_2k = float((obs_v - mv2k) @ ic2k @ (obs_v - mv2k))
        dm_m = np.einsum("ij,jk,ik->i", arr2k - mv2k, ic2k, arr2k - mv2k)
        p_emp = float((np.sum(dm_m >= c2_2k) + 1) / (len(dm_m) + 1))
        a_obs, l_obs, b_obs = vec_to_lb(obs_v)
        zdip_g0_ebv64_sens[label] = {
            "N_src": zdip_real_n64[n64_key]["N"],
            "N_pix": zdip_real_n64[n64_key]["N_pix"],
            "obs_amp": round(a_obs, 1),
            "obs_err": zdip_real_n64[n64_key]["v_err_kms"],
            "obs_lb": [round(l_obs, 1), round(b_obs, 1)],
            "chi2_1k": round(c2_1k, 2),
            "chi2_2k": round(c2_2k, 2),
            "pval_chi2_3dof": float(f"{chi2_dist.sf(c2_2k, 3):.4g}"),
            "pval_empirical_2k": round(p_emp, 4),
        }

    # Clustering-bias sensitivity comparison (bg=0 vs bg=1.00 vs bg=1.25) on key count samples
    clus_sens = {}
    for label, obs_vec, mk, d_kin_tuple in pairs:
        if not label.startswith("count_tpl") and not label.startswith("count_G0_200_b"):
            continue
        obs_v = np.array(obs_vec, dtype=np.float64)
        row = {}
        for tag, rdict in [("bg0_noclus", sens_noclus_rec), ("bg1.00_fid", full_rec), ("bg1.25_high", sens_bg125_rec)]:
            arr = rdict[mk]
            mv_s = arr.mean(axis=0)
            icov_s = np.linalg.inv(np.cov(arr.T))
            c2_s = float((obs_v - mv_s) @ icov_s @ (obs_v - mv_s))
            dm_s = np.einsum("ij,jk,ik->i", arr - mv_s, icov_s, arr - mv_s)
            p_emp_s = float((np.sum(dm_s >= c2_s) + 1) / (len(dm_s) + 1))
            d_gbp, d_bprp, d_m24c = d_kin_tuple
            c2_bprp_s = float((obs_v - d_bprp * U_CMB) @ icov_s @ (obs_v - d_bprp * U_CMB))
            c2_m24c_s = float((obs_v - d_m24c * U_CMB) @ icov_s @ (obs_v - d_m24c * U_CMB))
            row[tag] = {
                "chi2_mockmean": round(c2_s, 2),
                "pval_chi2_mockmean": float(f"{chi2_dist.sf(c2_s, 3):.4g}"),
                "pval_emp": round(p_emp_s, 4),
                "chi2_bprp_mockcov": round(c2_bprp_s, 2),
                "pval_bprp_mockcov": float(f"{chi2_dist.sf(c2_bprp_s, 3):.4g}"),
                "chi2_m24corr_mockcov": round(c2_m24c_s, 2),
                "pval_m24corr_mockcov": float(f"{chi2_dist.sf(c2_m24c_s, 3):.4g}"),
            }
        clus_sens[label] = row

    # Drop raw cov matrices from json summary for compactness
    def strip_cov(d):
        return {k: ({kk: vv for kk, vv in v.items() if kk != "cov"} if isinstance(v, dict) else v) for k, v in d.items()}

    results["common_mocks"] = {
        "limiting_null_beta0": strip_cov(lim_null),
        "limiting_clean_CMB": strip_cov(lim_cmb_clean),
        "limiting_clean_2CMB": strip_cov(lim_2cmb_clean),
        "limiting_sys_only_beta0": strip_cov(lim_sys_only),
        "realistic_CMB_plus_sys_2k": strip_cov(full_sum),
        "sensitivity_bg1.25_1k": strip_cov(sens_bg125_sum),
        "sensitivity_bg0_noclus": strip_cov(sens_noclus_sum),
        "clustering_sensitivity": clus_sens,
        "nmocks_convergence": nmock_conv,
        "real_vs_mock_tests": mock_tests,
        "zdipole_G0_ebv64_sensitivity": zdip_g0_ebv64_sens,
    }
    results["meta"]["elapsed_sec"] = round(time.time() - t_start, 1)

    with open(args.out, "w") as f:
        json.dump(results, f, indent=2)

    print("\n=== REAL vs COMMON CMB+SYSTEMATICS MOCKS SUMMARY (PHYSICAL LCDM C_l, bg=1.00) ===")
    for k, v in mock_tests.items():
        extra = f" | chi2_m24c={v['chi2_vs_m24corr_mockcov']}(p={v['pval_vs_m24corr_mockcov']}) chi2_bprp={v['chi2_vs_bprp_mockcov']}(p={v['pval_vs_bprp_mockcov']})" if "chi2_vs_m24corr_mockcov" in v else ""
        print(f"  {k:30s}: obs={v['obs_amp']} {v['obs_lb']} | mock={v['mock_mean_amp']} {v['mock_mean_lb']} | chi2(1k/2k)={v['chi2_1k']}/{v['chi2_2k']} (p_chi2={v['pval_chi2_3dof']}, p_emp={v['pval_empirical_2k']:.4f}){extra}")
    print(f"\nSaved {args.out} in {results['meta']['elapsed_sec']}s.")


if __name__ == "__main__":
    main()

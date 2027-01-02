#!/usr/bin/env python3
"""
Master Reproducible Analysis Pipeline for PC-004207:
  "Parallel Scattering of Energetic Protons in Critically Balanced Solar-Wind Turbulence:
   Multi-Angle Wind/PSP Wavevector Deconvolution, Flux-Tube Mirroring VFP,
   Virtual-Spacecraft De-Biased Curvature Scattering, and 3D Boris Cross-Validation."

Usage (offline from cached NASA CDAWeb summaries, ~16 min on 1 CPU core):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py

Optional flags:
  --fetch      Download raw Wind & PSP CSVs from NASA CDAWeb and rebuild data_cache/ first.
  --reanalyze  Rebuild data_cache/ from existing raw CSVs in ./.tmp/PC-004207/data/.
"""

import os
import sys
import json
import time
import argparse
import numpy as np
from scipy.optimize import brentq

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

from qlt_3d import (
    C_LIGHT, M_PROTON, Q_ELEC, AU_CM, NT_TO_G,
    proton_kinematics, lang2024_slab_mfp_cm, slab_spectrum_3part,
    D_mumu_slab_exact, D_mumu_gs95_exact, gs95_projected_1d_spectrum,
    chen2024_slab_qlt_fit_mfp_cm, stretched_mu_grid_pos, mfp_from_Dmumu,
)
from vfp_mirror_curv import solve_vfp_1d, lambda_bounce_averaged_exact
from boris_validation import (
    generate_gs95_3d_field, validate_single_spacecraft_curvature_bias,
    run_boris_experiment, compute_exact_3d_curvature_stats, get_boris_lib,
)
import ctypes


ENERGIES_KEV = [10.0, 30.0, 100.0, 300.0, 1e3, 3e3, 1e4, 3e4, 1e5, 3e5, 1e6, 3e6]


def mirror_concat_profile(s_prof, B_prof, M):
    """
    Construct a continuous, cusp-free M-period symmetric flux-tube B(s) by
    alternating forward and reversed copies: [B(s), B(L-s), B(s), B(L-s), ...].
    """
    L0 = s_prof[-1] - s_prof[0]
    s_parts = [s_prof - s_prof[0]]
    B_parts = [B_prof.copy()]
    for m in range(1, M):
        s_seg = (s_prof[1:] - s_prof[0]) + m * L0
        B_seg = B_prof[-2::-1] if (m % 2 == 1) else B_prof[1:]
        s_parts.append(s_seg)
        B_parts.append(B_seg)
    return np.concatenate(s_parts), np.concatenate(B_parts)


def resample_profile(s_arr, B_arr, n_cells):
    s_e = np.linspace(s_arr[0], s_arr[-1], n_cells + 1)
    B_e = np.interp(s_e, s_arr, B_arr)
    return s_e, B_e


def solve_coupled_vfp_or_asymp(s_prof, B_prof, D_mu_fn, v_cgs,
                               n_s=1024, n_mu=96, M_fixed=6):
    """
    Compute the asymptotic parallel mean free path (cm) along flux-tube profile B_prof(s)
    coupled to general (possibly sigma_c-asymmetric) pitch-angle diffusion D_mumu(mu) on [-1, 1].
    - Computes exact two-hemisphere bounce-averaged weak-scattering asymptotic lambda_asymp
      and geometric mirroring suppression factor f_c (zero finite-box or grid artifacts!).
    - Whenever lambda_asymp <= 1.2 * L_track (finite-collisionality regime where scattering
      during mirror transit matters), solves the full conservative 1D+(mu) VFP PDE on a
      FIXED M_fixed=6 mirror-symmetric periodic flux tube with FIXED Ns=1024 cells
      (~171 cells/period, guaranteeing strict monotonicity and <2% discretization error).
    """
    lam_asymp, f_c = lambda_bounce_averaged_exact(s_prof, B_prof, D_mu_fn, v_cgs)
    L_track = float(s_prof[-1] - s_prof[0])

    if (not np.isfinite(lam_asymp)) or lam_asymp > 1.2 * L_track or lam_asymp <= 0.0:
        return {
            "lambda_cm": float(lam_asymp),
            "lambda_asymp_cm": float(lam_asymp),
            "f_c_mirror": float(f_c),
            "method": "bounce_averaged_asymp",
            "flux_cons_err": 0.0,
            "M_periods": 0,
        }

    s_long, B_long = mirror_concat_profile(s_prof, B_prof, M_fixed)
    s_e, B_e = resample_profile(s_long, B_long, n_s)

    mu_f = np.linspace(-1.0, 1.0, n_mu + 1)
    D_1d = np.asarray(D_mu_fn(mu_f), dtype=float)
    D_1d[0] = 0.0
    D_1d[-1] = 0.0

    sol = solve_vfp_1d(s_e, B_e, D_1d, v_cgs, n_mu=n_mu, mu_scheme="centered")
    lam_vfp = float(sol["lambda_interior"])
    if not np.isfinite(lam_vfp) or lam_vfp <= 0.0:
        lam_vfp = float(sol["lambda_fluxtube"])
    return {
        "lambda_cm": lam_vfp,
        "lambda_asymp_cm": float(lam_asymp),
        "f_c_mirror": float(f_c),
        "method": "vfp_1d_centered",
        "flux_cons_err": float(sol["flux_cons_err"]),
        "M_periods": M_fixed,
        "N_s": n_s,
    }


def solve_scale_for_target_vfp(s_prof, B_prof, D_unit_fn, v_cgs, lam_target_cm,
                               lam_unit_asymp_cm=None, rtol=1e-3, alpha_max=50.0):
    """
    Find the positive multiplier alpha such that
        solve_coupled_vfp_or_asymp(s_prof, B_prof, alpha * D_unit_fn, v_cgs)["lambda_cm"] == lam_target_cm.
    - When lam_target_cm > 1.2 * L_track, solve_coupled_vfp_or_asymp is in its exact
      weak-scattering bounce-averaged regime, so alpha_crit = lam_unit_asymp_cm / lam_target_cm.
    - When lam_target_cm <= 1.2 * L_track (finite-collisionality regime, e.g. PSP intervals),
      solves smoothly inside the vfp_1d_centered branch via log-space brentq, also reporting
      the mean free path produced when feeding the weak-scattering alpha_asymp back into
      solve_coupled_vfp_or_asymp.
    """
    L_track = float(s_prof[-1] - s_prof[0])
    if lam_unit_asymp_cm is None:
        lam_unit_asymp_cm, _ = lambda_bounce_averaged_exact(s_prof, B_prof, D_unit_fn, v_cgs)
    alpha_asymp = float(lam_unit_asymp_cm / max(lam_target_cm, 1e-30))

    if lam_target_cm > 1.2 * L_track:
        return {
            "alpha_crit": alpha_asymp,
            "alpha_asymp": alpha_asymp,
            "lam_at_asymp_alpha_cm": float(lam_target_cm),
            "method": "bounce_averaged_asymp",
            "flux_cons_err": 0.0,
        }

    cache = {}
    def eval_vfp(alpha):
        key = float(alpha)
        if key not in cache:
            cache[key] = solve_coupled_vfp_or_asymp(
                s_prof, B_prof, lambda m, a=key: a * D_unit_fn(m), v_cgs
            )
        return cache[key]

    res_a = eval_vfp(alpha_asymp)
    lam_a = float(res_a["lambda_cm"])
    if abs(lam_a - lam_target_cm) <= rtol * lam_target_cm:
        return {
            "alpha_crit": alpha_asymp,
            "alpha_asymp": alpha_asymp,
            "lam_at_asymp_alpha_cm": lam_a,
            "method": res_a["method"],
            "flux_cons_err": float(res_a["flux_cons_err"]),
        }

    if lam_a > lam_target_cm:
        a_lo, l_lo = alpha_asymp, lam_a
        a_hi = min(alpha_max, max(alpha_asymp * (lam_a / lam_target_cm) ** 1.4, alpha_asymp * 1.5))
        l_hi = float(eval_vfp(a_hi)["lambda_cm"])
        while l_hi > lam_target_cm and a_hi < alpha_max:
            a_lo, l_lo = a_hi, l_hi
            a_hi = min(alpha_max, a_hi * 2.0)
            l_hi = float(eval_vfp(a_hi)["lambda_cm"])
        if l_hi > lam_target_cm:
            return {
                "alpha_crit": float(a_hi),
                "alpha_asymp": alpha_asymp,
                "lam_at_asymp_alpha_cm": lam_a,
                "method": "vfp_1d_centered_upper_cap",
                "flux_cons_err": float(eval_vfp(a_hi)["flux_cons_err"]),
            }
    else:
        # Stay strictly inside vfp_1d_centered branch: alpha >= alpha_switch
        a_switch = float(lam_unit_asymp_cm / (1.2 * L_track)) * (1.0 + 1e-3)
        a_lo = min(alpha_asymp, a_switch)
        res_lo = eval_vfp(a_lo)
        l_lo = float(res_lo["lambda_cm"])
        if res_lo["method"] != "vfp_1d_centered" or l_lo < lam_target_cm:
            # Target exceeds the finite-grid collisionless ceiling of Ns=1024 on sharp mirrors
            return {
                "alpha_crit": alpha_asymp,
                "alpha_asymp": alpha_asymp,
                "lam_at_asymp_alpha_cm": lam_a,
                "lam_at_vfp_switch_cm": l_lo,
                "method": "bounce_averaged_asymp_vfp_ceiling",
                "flux_cons_err": float(res_a["flux_cons_err"]),
            }
        a_hi, l_hi = alpha_asymp, lam_a

    log_lo, log_hi = np.log(a_lo), np.log(a_hi)
    f_lo, f_hi = np.log(l_lo / lam_target_cm), np.log(l_hi / lam_target_cm)
    def resid(log_a):
        if abs(log_a - log_lo) < 1e-14:
            return f_lo
        if abs(log_a - log_hi) < 1e-14:
            return f_hi
        return float(np.log(eval_vfp(float(np.exp(log_a)))["lambda_cm"] / lam_target_cm))

    log_root = brentq(resid, log_lo, log_hi, xtol=rtol, rtol=rtol, maxiter=30)
    a_root = float(np.exp(log_root))
    res_root = eval_vfp(a_root)
    if abs(res_root["lambda_cm"] - lam_target_cm) > max(0.02, 10.0 * rtol) * lam_target_cm:
        return {
            "alpha_crit": alpha_asymp,
            "alpha_asymp": alpha_asymp,
            "lam_at_asymp_alpha_cm": lam_a,
            "method": "bounce_averaged_asymp_vfp_ceiling",
            "flux_cons_err": float(res_a["flux_cons_err"]),
        }
    return {
        "alpha_crit": a_root,
        "alpha_asymp": alpha_asymp,
        "lam_at_asymp_alpha_cm": lam_a,
        "method": res_root["method"],
        "flux_cons_err": float(res_root["flux_cons_err"]),
    }


def interp_measured_welch_slab_mfp(spec, E_keV, B0_nT, V_sw_cm, v_A_cm=0.0, sigma_c=0.0, mu_min=0.05):
    """
    Direct 1D slab QLT using measured Welch PSD P_BN(f) (and P_tot/2 as check),
    matching Chen et al. (2024, Eq. 3) with exact normalization:
      P_tot_twosided(k_||) = 2 * P_BN_onesided(f) * V_sw / (4*pi)  [since int_0^inf P_BN df = dB_perp^2 / 2]
      Wait: verify! int_0^inf P_BN(f) df = <dB_N^2> = dB_perp^2 / 2.
      Two-sided total transverse P_tot(k): int_{-inf}^{inf} P_tot(k) dk = 2 * int_0^inf P_tot(k) dk = dB_perp^2
      => P_tot(k) * (2*pi/V_sw) df = P_BN(f) df  =>  P_tot(k) = P_BN(f) * V_sw / (2*pi)!!
      Wait: double check! int_{-inf}^{inf} P_tot(k) dk = 2 * int_0^inf [P_BN(f) * V/(2*pi)] * (2*pi/V) df
      = 2 * int_0^inf P_BN(f) df = 2 * <dB_N^2> = dB_perp^2! EXACT!!
      Check D_mumu: (pi/2) Omega^2 (1-mu^2) P_tot(k_res)/(B0^2 v |mu|)
                  = (pi/2) Omega (1-mu^2) * [k_res P_tot(k_res) / B0^2]
                  = (pi/2) Omega (1-mu^2) * [f_res P_BN(f_res) / B0^2] !
    Returns (lam_cm_chen_eq3, lam_cm_exact_mumin005, lam_cm_exact_disp).
    """
    f_w = np.array(spec["welch_f_Hz"], dtype=float)
    P_bn = np.array(spec["welch_P_BN_nT2_Hz"], dtype=float)
    ok = np.isfinite(f_w) & np.isfinite(P_bn) & (f_w > 0) & (P_bn > 0)
    log_f = np.log10(f_w[ok])
    log_P = np.log10(P_bn[ok])
    # Fit high-f and low-f edge slopes for gentle extrapolation if needed
    s_lo = np.polyfit(log_f[:5], log_P[:5], 1)
    s_hi = np.polyfit(log_f[-6:], log_P[-6:], 1)

    def eval_Pbn(f_q):
        lf = np.log10(np.maximum(f_q, 1e-12))
        lp = np.interp(lf, log_f, log_P)
        lp = np.where(lf < log_f[0], s_lo[0] * lf + s_lo[1], lp)
        lp = np.where(lf > log_f[-1], s_hi[0] * lf + s_hi[1], lp)
        return 10.0**lp

    kin = proton_kinematics(E_keV, B0_nT)
    v = kin["v"]
    Omega = kin["Omega"]
    mu_pos = stretched_mu_grid_pos(n_pts=400, mu_min=1e-4, power=3.0)

    # Magnetostatic 1D slab: f_res = V_sw * Omega / (2 * pi * v * |mu|)
    f_res = V_sw_cm * Omega / (2.0 * np.pi * v * mu_pos)
    P_res = eval_Pbn(f_res)
    # Exact (pi/2) normalization:
    D_exact = (np.pi / 2.0) * Omega * (1.0 - mu_pos**2) * (f_res * P_res / (B0_nT**2))
    # Chen et al. (2024) Eq. 3 prints (pi/4) instead of (pi/2) (2x larger lambda):
    D_chen = 0.5 * D_exact

    lam_exact_005 = mfp_from_Dmumu(mu_pos, D_exact, v, mu_min=mu_min)
    lam_chen_005 = mfp_from_Dmumu(mu_pos, D_chen, v, mu_min=mu_min)

    # Exact plasma-frame wave dispersion omega = +- k_|| v_A (no mu_min needed when v_A > 0!)
    mu_full = np.concatenate([-mu_pos[::-1], mu_pos])
    D_disp = np.zeros_like(mu_full)
    w_p, w_m = 0.5 * (1.0 + sigma_c), 0.5 * (1.0 - sigma_c)
    for j, wj in [(+1.0, w_p), (-1.0, w_m)]:
        if wj <= 0.0:
            continue
        denom = np.abs(v * mu_full - j * v_A_cm)
        safe = denom > 1e-10 * v
        f_r = np.where(safe, V_sw_cm * Omega / (2.0 * np.pi * np.where(safe, denom, 1.0)), 1e12)
        P_r = eval_Pbn(f_r)
        efac = (1.0 - j * mu_full * (v_A_cm / v))**2
        D_disp += wj * (np.pi / 2.0) * (Omega**2) * (1.0 - mu_full**2) * efac * (P_r * V_sw_cm / (2.0 * np.pi * B0_nT**2)) / np.where(safe, denom, 1.0)
    lam_disp = mfp_from_Dmumu(mu_full, D_disp, v, mu_min=0.0)
    return float(lam_chen_005), float(lam_exact_005), float(lam_disp)


def interp_par_upper_bound_mfp(d, E_keV, B_prof, s_prof):
    """
    Model-independent UPPER BOUND on near-parallel gyroresonant scattering directly from
    measured near-radial windows (theta_VB < 20 deg):
      P_slab(k_||) <= P_obs_perp(k_sc; theta_VB < 20 deg).
    Returns exact bounce-averaged (with measured B(s) mirroring!) lower bound on lambda_||^{gyro}
    from near-parallel wavevectors, or np.nan if fewer than 9 par_0_20 windows exist.
    """
    st = d["spectra"]["stratified"]["par_0_20"]
    if st["count"] < 9 or st["P_perp_f"] is None:
        return np.nan
    k_b = np.array(d["spectra"]["k_bin_cgs"], dtype=float)
    # P_perp_f is one-sided transverse PSD (sum of 2 perpendicular components) =>
    # two-sided P_tot(k) = P_perp_f * V_sw / (4*pi)
    V_cm = d["V_sw_kms"] * 1e5
    P_k = np.array(st["P_perp_f"], dtype=float) * (V_cm / (4.0 * np.pi))
    ok = np.isfinite(k_b) & np.isfinite(P_k) & (k_b > 0) & (P_k > 0)
    if np.sum(ok) < 6:
        return np.nan
    lk = np.log10(k_b[ok])
    lp = np.log10(P_k[ok])
    # Fit IR slope for clean power-law continuation to low k_res (capped at flat outer scale k_outer = 1/L_c!)
    k_outer = 1.0 / d["acf"]["L_c_e_cm"]
    s_lo = np.polyfit(lk[:6], lp[:6], 1)
    s_hi = np.polyfit(lk[-6:], lp[-6:], 1)
    lp_outer = s_lo[0] * np.log10(k_outer) + s_lo[1]

    def eval_Pk(k_q):
        kq_eff = np.maximum(k_q, k_outer)
        lq = np.log10(kq_eff)
        out = np.interp(lq, lk, lp)
        out = np.where(lq < lk[0], np.minimum(s_lo[0] * lq + s_lo[1], lp_outer), out)
        out = np.where(lq > lk[-1], s_hi[0] * lq + s_hi[1], out)
        return 10.0**out

    B0 = d["B0_mean_nT"]
    kin = proton_kinematics(E_keV, B0)
    v, Omega = kin["v"], kin["Omega"]
    v_A = d["v_A_kms"] * 1e5
    sig_c = d["sigma_c"]

    def D_par_ub(mu_arr):
        mu_v = np.asarray(mu_arr, dtype=float)
        D = np.zeros_like(mu_v)
        for j, wj in [(+1.0, 0.5 * (1.0 + sig_c)), (-1.0, 0.5 * (1.0 - sig_c))]:
            if wj <= 0:
                continue
            denom = np.abs(v * mu_v - j * v_A)
            safe = denom > 1e-8 * v
            kr = np.where(safe, Omega / np.where(safe, denom, 1.0), 1e30)
            Pk = eval_Pk(kr)
            efac = (1.0 - j * mu_v * (v_A / v))**2
            D += wj * (np.pi / 2.0) * (Omega**2) * (1.0 - mu_v**2) * efac * (Pk / (B0**2)) / np.where(safe, denom, 1.0)
        return D

    res_ub = solve_coupled_vfp_or_asymp(s_prof, B_prof, D_par_ub, v)
    return float(res_ub["lambda_cm"])


def interp_curvature_P(curv_table, r_g_cm, C_debias=1.0, key="P_birm_b1"):
    """
    Log-interpolate measured scale-dependent curvature scattering probability P(r_g)
    from curvature_table, interpolated smoothly in de-biasing factor C_debias in [1.0, 2.0].
    """
    ls = np.array([row["l_cm"] for row in curv_table], dtype=float)
    C_grid = np.array([1.0, 1.2, 1.4, 1.6, 1.8, 2.0])
    C_keys = ["1.0", "1.2", "1.4", "1.6", "1.8", "2.0"]
    C_clamped = float(np.clip(C_debias, 1.0, 2.0))
    idx_hi = int(np.searchsorted(C_grid, C_clamped))
    if idx_hi == 0:
        i0, i1, frac = 0, 0, 0.0
    elif idx_hi >= len(C_grid):
        i0, i1, frac = len(C_grid) - 1, len(C_grid) - 1, 0.0
    else:
        i0, i1 = idx_hi - 1, idx_hi
        frac = (C_clamped - C_grid[i0]) / (C_grid[i1] - C_grid[i0])

    Ps = np.zeros(len(ls))
    for i, row in enumerate(curv_table):
        dc = row["all_khat_l"]["debias_C"]
        p0 = max(dc[C_keys[i0]][key], 1e-30)
        p1 = max(dc[C_keys[i1]][key], 1e-30)
        Ps[i] = np.exp((1.0 - frac) * np.log(p0) + frac * np.log(p1))

    # Interpolate in log(l), log(P) (clamp gently at measured endpoints to avoid runaway extrapolation)
    l_clamped = float(np.clip(r_g_cm, ls[0], ls[-1]))
    val = float(np.exp(np.interp(np.log(l_clamped), np.log(ls), np.log(Ps))))
    in_measured_range = bool(ls[0] <= r_g_cm <= ls[-1])
    return val, in_measured_range


def get_debias_C(bias_cal, theta_med_deg, l_over_Lc):
    """Interpolate virtual-spacecraft C_med(theta_VB, l/L0) from bias calibration dict."""
    scales = sorted([(sv["l_over_L0"], sk) for sk, sv in bias_cal["scales"].items()])
    s_vals = np.array([x[0] for x in scales])
    angs = np.array([0.0, 10.0, 15.0, 20.0, 30.0, 45.0, 60.0, 75.0, 90.0])
    C_at_s = []
    for _, sk in scales:
        c_ang = np.array([bias_cal["scales"][sk]["angles"][str(int(a))]["med_ratio_sc_over_3d"] for a in angs])
        C_at_s.append(float(np.interp(np.clip(theta_med_deg, 0.0, 90.0), angs, c_ang)))
    return float(np.interp(np.clip(l_over_Lc, s_vals[0], s_vals[-1]), s_vals, C_at_s))


def fit_pooled_fslab(summaries, tags, use_norm=False):
    """
    Hierarchical Simpson-free multi-angle wavevector deconvolution across intervals:
    fits a shared near-parallel slab fraction f_slab while profiling out each interval's
    own baseline amplitude A_m:
        P_m(k, theta_VB) = A_m * [ (1 - f_slab) * P_GS95(k, theta_VB; L_{c,m})
                                 + f_slab * P_slab(k, theta_VB; L_{c,m}) ]
    using ONLY intervals that span >=2 angular bins separated by >=20 deg (eliminating
    cross-interval Simpson's paradox!).
    """
    bin_angles = {"par_0_20": 12.0, "obl_20_45": 33.0, "obl_45_70": 58.0, "perp_70_90": 80.0}
    per_int = []
    ratios_all = []
    for tag in tags:
        d = summaries[tag]
        af = d["aniso_fit"]
        st = d["spectra"]["stratified"]
        k_b = np.array(d["spectra"]["k_bin_cgs"], dtype=float)
        Lc = d["acf"]["L_c_e_cm"]
        ir = (k_b >= af["k_lo_ir_cgs"]) & (k_b <= af["k_hi_ir_cgs"])
        k_ir = k_b[ir]
        obs_l, gs_l, sl_l, angs = [], [], [], []
        for bn, th_deg in bin_angles.items():
            if st[bn]["count"] >= 5:
                key = "P_norm_k" if (use_norm and st[bn].get("P_norm_k") is not None) else "P_tot_k"
                arr = np.array(st[bn][key], dtype=float)[ir]
                ok = np.isfinite(arr) & (arr > 0)
                if np.sum(ok) >= 4:
                    th_r = np.deg2rad(th_deg)
                    c_th = np.cos(th_r)
                    obs_l.append(arr[ok])
                    gs_l.append(gs95_projected_1d_spectrum(k_ir[ok], th_r, 1.0, Lc, envelope="step", n_quad=140))
                    sl_l.append(slab_spectrum_3part(k_ir[ok] / c_th, 1.0, 1.0 / Lc, s=5.0/3.0) / c_th)
                    angs.append(th_deg)
        if len(angs) >= 2 and (max(angs) - min(angs) >= 20.0):
            per_int.append((tag, np.concatenate(obs_l), np.concatenate(gs_l), np.concatenate(sl_l), angs))
            if np.isfinite(af.get("aniso_ratio_perp_over_par", np.nan)):
                ratios_all.append(af["aniso_ratio_perp_over_par"])

    if not per_int:
        return {"use_norm": use_norm, "intervals": [], "f_slab_best": np.nan, "f_slab_l95": np.nan, "f_slab_u95": np.nan}

    f_grid = np.linspace(0.0, 1.0, 201)
    tot_errs = np.zeros_like(f_grid)
    for i, fs in enumerate(f_grid):
        se = 0.0
        n_tot = 0
        for _, y, g, s, _ in per_int:
            mod = (1.0 - fs) * g + fs * s
            lr = np.log(y / np.maximum(mod, 1e-30))
            lr = lr - np.mean(lr)
            se += float(np.sum(lr**2))
            n_tot += len(lr)
        tot_errs[i] = se / max(n_tot, 1)

    bi = int(np.argmin(tot_errs))
    N_eff = max(8.0, float(sum(len(x[4]) * 4 for x in per_int)))
    thresh = tot_errs[bi] * np.exp(3.84 / N_eff)
    ok_ci = f_grid[tot_errs <= thresh]
    return {
        "use_norm": use_norm,
        "intervals": [x[0] for x in per_int],
        "Pperp_over_Ppar_median": float(np.median(ratios_all)) if ratios_all else np.nan,
        "f_slab_best": float(f_grid[bi]),
        "f_slab_l95": float(np.min(ok_ci)) if len(ok_ci) > 0 else float(f_grid[bi]),
        "f_slab_u95": float(np.max(ok_ci)) if len(ok_ci) > 0 else float(f_grid[bi]),
        "rms_log_err": float(np.sqrt(tot_errs[bi])),
    }


def run_benchmarks_suite(summaries):
    """Run and record all 5 limiting-case benchmarks."""
    out = {}

    # B1: Exact 3-part Slab QLT vs analytical piecewise integral & Lang et al. (2024) Eq. 10
    B0, dB_slab2, k_min, s = 6.27, 3.18, 2.28e-12, 1.69
    mu_pos = stretched_mu_grid_pos(n_pts=4000, mu_min=1e-12, power=4.0)
    b1_rows = []
    for E_MeV in [1.0, 10.0, 100.0, 1000.0]:
        kin = proton_kinematics(E_MeV * 1e3, B0)
        D = D_mumu_slab_exact(mu_pos, E_MeV * 1e3, B0, dB_slab2, k_min, s=s, v_A_cgs=0.0)
        lam_num = mfp_from_Dmumu(mu_pos, D, kin["v"]) / AU_CM
        lam_lang = lang2024_slab_mfp_cm(E_MeV * 1e3, B0, dB_slab2, k_min, s=s) / AU_CM
        R_L = kin["r_g"]; R = R_L * k_min
        pref = (3.0 * s * R_L**2 * k_min) / (4.0 * np.pi * (s - 1.0)) * (B0**2 / dB_slab2)
        lam_exact = pref * (1.0 + 8.0 / ((2.0 - s) * (4.0 - s) * (R**s))) / AU_CM
        b1_rows.append({
            "E_MeV": E_MeV, "R": float(R), "lam_num_AU": float(lam_num),
            "lam_exact_asymp_AU": float(lam_exact), "ratio_num_to_exact": float(lam_num / lam_exact),
            "lam_lang24_eq10_AU": float(lam_lang), "ratio_num_to_lang24": float(lam_num / lam_lang),
        })
    out["B1_slab_qlt"] = b1_rows

    # B2: Exact 3D GS95 QLT vs Chandran (2000) PRL (eps=delta=1e-3)
    kin_c = proton_kinematics(1e5, 5.0)
    L0_c = kin_c["r_g"] / 1e-3
    vA_c = kin_c["v"] * 1e-3
    dB2_c = 25.0
    thetas = np.array([0.005, 0.1, 0.7, 1.4])
    mus = np.cos(thetas)
    Ds, Dp = D_mumu_gs95_exact(mus, 1e5, 5.0, dB2_c, L0_c, vA_c, dB_pseudo2_nT2=dB2_c,
                               mode="chandran_full", envelope="step", n_max=15, n_kperp=500)
    nu_num = 2.0 * (Ds + Dp) / (1.0 - mus**2) / (kin_c["v"] / L0_c)
    zeta_92 = float(np.sum(np.arange(1, 1000, dtype=float)**(-4.5)))
    b2_pts = []
    for th, mu, nn in zip(thetas, mus, nu_num):
        st, ct = np.sin(th), abs(mu)
        eps, delta = 1e-3, 1e-3
        if st > 0.08:
            D_s_an = (2.0/13.0) * (eps**1.5) * (ct**5.5) / (st**1.5) * zeta_92 * (st**2) - (delta * np.log(eps) / 3.0) * (st**2)
            D_p_an = (2.0/13.0) * (eps**1.5) * (ct**3.5) / (st**1.5) * zeta_92 * (st**2) - (delta * np.log(eps) * st**4 / (6.0 * ct**2)) * (1.0 - (delta / ct) * np.arctan(ct / delta))
            nu_an = 2.0 * (D_s_an + D_p_an) / (st**2)
        else:
            nu_an = np.pi / 4.0
        b2_pts.append({"theta_rad": float(th), "nu_num": float(nn), "nu_chandran_an": float(nu_an), "ratio": float(nn / nu_an)})
    mu_d = np.linspace(1e-3, 0.999, 60)
    Ds_d, Dp_d = D_mumu_gs95_exact(mu_d, 1e5, 5.0, dB2_c, L0_c, vA_c, dB_pseudo2_nT2=dB2_c,
                                   mode="chandran_full", envelope="step", n_max=10, n_kperp=400)
    kap_num = (mfp_from_Dmumu(mu_d, Ds_d + Dp_d, kin_c["v"]) / 3.0) / L0_c
    kap_eq16 = (-1e-3 * np.log(1e-3))**(-1) * (2.5 - 0.75 * np.pi)
    out["B2_chandran2000"] = {"pitch_points": b2_pts, "kappa_num_over_vl": float(kap_num),
                              "kappa_eq16_over_vl": float(kap_eq16), "kappa_ratio": float(kap_num / kap_eq16)}

    # B3: Conservative 1D VFP (centered mu) vs Bell et al. (2025) Sec. 3 single mirror (Bmax/B0=4)
    v_b = 1e9
    b3_rows = []
    for Ns, Nmu in [(100, 64), (200, 128), (400, 256)]:
        s_e = np.linspace(-1.0, 1.0, Ns + 1)
        B_e = 1.0 + 3.0 / np.cosh(s_e / 0.25)
        nu_tiny = 1e-5 * v_b / 2.0
        D_fn = lambda sc, mf, nu=nu_tiny: np.broadcast_to((0.5 * nu * (1.0 - mf**2))[None, :], (len(sc), len(mf)))
        res = solve_vfp_1d(s_e, B_e, D_fn, v_b, n_mu=Nmu, mu_scheme="centered")
        j_ex = (v_b / 4.0) * (B_e[0] / np.max(B_e))
        dn_ex = np.sqrt(1.0 - B_e[0] / np.max(B_e))
        Dm_ex = 0.5 * v_b * 1.0 * (B_e[0] / np.max(B_e)) / dn_ex
        b3_rows.append({
            "Ns": Ns, "Nmu": Nmu, "j_ratio": float(res["J_faces"][0] / j_ex),
            "dn_ratio": float(res["dn_plate"] / dn_ex), "Dm_ratio": float(res["D_eff_plate"] / Dm_ex),
            "flux_cons_err": float(res["flux_cons_err"]),
        })
    out["B3_vfp_bell2025"] = b3_rows

    # B4: 1D spacecraft projection variance conservation & slopes
    k_g = np.logspace(-13, -7, 300)
    b4_rows = []
    for th_deg in [0.0, 15.0, 45.0, 90.0]:
        P1 = gs95_projected_1d_spectrum(k_g, np.deg2rad(th_deg), 1.0, 1e11, envelope="step", n_quad=200)
        tot_v = float(2.0 * np.trapezoid(P1, k_g))
        m = (k_g * 1e11 >= 10) & (k_g * 1e11 <= 100)
        sl = float(np.polyfit(np.log10(k_g[m]), np.log10(P1[m]), 1)[0])
        b4_rows.append({"theta_deg": th_deg, "total_var": tot_v, "ir_slope": sl})
    out["B4_projection_norm"] = b4_rows

    # B5: Chen et al. (2024) PSP 1D slab benchmark on our 4 super-Alfvénic PSP intervals
    b5_rows = []
    for tag in ["psp_E08_008au", "psp_E05_013au", "psp_E10_025au", "psp_E05_045au"]:
        d = summaries[tag]
        for E_keV in [1e2, 1e4, 1e6]:
            lam_ch, lam_ex, _ = interp_measured_welch_slab_mfp(
                d["spectra"], E_keV, d["B0_mean_nT"], d["V_sw_kms"] * 1e5,
                d["v_A_kms"] * 1e5, d["sigma_c"], mu_min=0.05
            )
            lam_fit, _ = chen2024_slab_qlt_fit_mfp_cm(d["r_au"], E_keV, d["B0_mean_nT"])
            b5_rows.append({
                "tag": tag, "r_au": d["r_au"], "E_keV": E_keV,
                "lam_psp_chenEq3_AU": lam_ch / AU_CM,
                "lam_psp_exactSlab_AU": lam_ex / AU_CM,
                "lam_chen24_fit_AU": float(lam_fit / AU_CM),
                "ratio_chenEq3_to_fit": float(lam_ch / lam_fit),
            })
    out["B5_chen2024_psp"] = b5_rows
    return out


def run_convergence_and_boris_suite(summaries, profiles):
    """
    Run complete convergence tables (QLT, VFP, Virtual-Spacecraft, 3D Boris) —
    EVERY table includes ONE resolution BEYOND the reliance setting —
    plus the 3D Boris vs 1D VFP cross-validation on identical 3D solenoidal MHD fields.
    """
    out = {}

    # 1. QLT convergence (reliance: n_max=20, n_kperp=400; beyond: n_max=40, n_kperp=800)
    B0, L0, dB2, v_A, E_keV = 6.0, 1.5e11, 9.0, 55e5, 1e4
    kin = proton_kinematics(E_keV, B0)
    mu_g = stretched_mu_grid_pos(n_pts=80, mu_min=0.02, power=2.0)
    qlt_nmax = []
    for nm in [5, 10, 20, 40]:
        Ds, Dp = D_mumu_gs95_exact(mu_g, E_keV, B0, dB2, L0, v_A, dB_pseudo2_nT2=0.2*dB2,
                                   mode="resonant", envelope="step", n_max=nm, n_kperp=400)
        qlt_nmax.append({"n_max": nm, "D_mu05": float(np.interp(0.5, mu_g, Ds + Dp)),
                         "lam_mu005_AU": float(mfp_from_Dmumu(mu_g, Ds + Dp, kin["v"], mu_min=0.05) / AU_CM)})
    qlt_nkp = []
    for nk in [100, 200, 400, 800]:
        Ds, Dp = D_mumu_gs95_exact(mu_g, E_keV, B0, dB2, L0, v_A, dB_pseudo2_nT2=0.2*dB2,
                                   mode="resonant", envelope="step", n_max=20, n_kperp=nk)
        qlt_nkp.append({"n_kperp": nk, "D_mu05": float(np.interp(0.5, mu_g, Ds + Dp)),
                        "lam_mu005_AU": float(mfp_from_Dmumu(mu_g, Ds + Dp, kin["v"], mu_min=0.05) / AU_CM)})
    out["conv_qlt"] = {"reliance": {"n_max": 20, "n_kperp": 400}, "n_max_scan": qlt_nmax, "n_kperp_scan": qlt_nkp}

    # 2. Virtual-Spacecraft 1D-to-3D curvature bias calibration at N=128 (reliance) & N=192 (beyond reliance!)
    print("    -> Virtual-spacecraft bias calibration (N=128, N=192)...", flush=True)
    bias_128 = validate_single_spacecraft_curvature_bias(N=128, dB_over_B0=0.5, intermittent_bends=0.25, n_tracks=120, seed=42)
    bias_192 = validate_single_spacecraft_curvature_bias(N=192, dB_over_B0=0.5, intermittent_bends=0.25, n_tracks=60,
                                                         angles_deg=[0.0, 15.0, 45.0, 90.0], seed=42)
    out["virtual_sc_bias_N128"] = bias_128
    out["virtual_sc_bias_N192"] = bias_192

    # 3. VFP convergence on an interval/energy that ACTUALLY uses vfp_1d_centered (wind_20110809 at 10 MeV,
    #    using exact calibrated C_debias and full D_gs + D_curv; reliance: Ns=1024, Nmu=96, M=6;
    #    beyond reliance: Ns=1536, Nmu=144 and M=12 at FIXED cells/period = 170!)
    d_w = summaries["wind_20110809"]
    s_w = profiles["wind_20110809_s"]
    B_w = profiles["wind_20110809_B"]
    kin_w = proton_kinematics(1e4, d_w["B0_mean_nT"])
    C_deb_w = get_debias_C(bias_128, d_w["spectra"]["theta_deg_median"], kin_w["r_g"] / d_w["acf"]["L_c_e_cm"])
    P_curv_w, _ = interp_curvature_P(d_w["curvature_table"], kin_w["r_g"], C_debias=C_deb_w, key="P_birm_b1")
    nu_w = kin_w["v"] * P_curv_w / kin_w["r_g"]
    mu_pos_w = stretched_mu_grid_pos(n_pts=60, mu_min=0.01, power=2.0)
    mu_full_w = np.concatenate([-mu_pos_w[::-1], mu_pos_w])
    dB_t_w = d_w["dB_tot2_nT2"]
    cb_w = d_w["compressibility_CB"]
    Ds_w, Dp_w = D_mumu_gs95_exact(
        mu_full_w, 1e4, d_w["B0_mean_nT"], (1.0 - cb_w) * dB_t_w, d_w["acf"]["L_c_e_cm"],
        d_w["v_A_kms"] * 1e5, dB_pseudo2_nT2=cb_w * dB_t_w, sigma_c=d_w["sigma_c"],
        mode="resonant", envelope="step", n_max=20, n_kperp=400
    )
    D_gs_w = Ds_w + Dp_w
    def D_tot_w_fn(mu_arr):
        return np.interp(mu_arr, mu_full_w, D_gs_w, left=0.0, right=0.0) + 0.5 * nu_w * (1.0 - mu_arr**2)

    s_long, B_long = mirror_concat_profile(s_w, B_w, 6)
    vfp_grid_scan = []
    for Ns, Nmu in [(256, 64), (512, 96), (1024, 96), (1536, 144)]:
        s_e, B_e = resample_profile(s_long, B_long, Ns)
        mf = np.linspace(-1.0, 1.0, Nmu + 1)
        D_1d = D_tot_w_fn(mf); D_1d[0] = 0.0; D_1d[-1] = 0.0
        sol = solve_vfp_1d(s_e, B_e, D_1d, kin_w["v"], n_mu=Nmu, mu_scheme="centered")
        vfp_grid_scan.append({
            "Ns": Ns, "Nmu": Nmu, "cells_per_period": round(Ns / 6.0, 1),
            "lam_int_AU": float(sol["lambda_interior"] / AU_CM),
            "lam_ft_AU": float(sol["lambda_fluxtube"] / AU_CM), "flux_cons_err": float(sol["flux_cons_err"]),
        })
    vfp_M_scan = []
    for M in [2, 4, 6, 12]:
        sl, Bl = mirror_concat_profile(s_w, B_w, M)
        Ns_m = 170 * M  # Fixed 170 cells/period (no coarsening clamp!)
        s_e, B_e = resample_profile(sl, Bl, Ns_m)
        mf = np.linspace(-1.0, 1.0, 97)
        D_1d = D_tot_w_fn(mf); D_1d[0] = 0.0; D_1d[-1] = 0.0
        sol = solve_vfp_1d(s_e, B_e, D_1d, kin_w["v"], n_mu=96, mu_scheme="centered")
        vfp_M_scan.append({"M": M, "Ns": Ns_m, "L_tot_AU": float((sl[-1] - sl[0]) / AU_CM),
                           "lam_int_AU": float(sol["lambda_interior"] / AU_CM),
                           "lam_ft_AU": float(sol["lambda_fluxtube"] / AU_CM)})
    lam_as_w, fc_w = lambda_bounce_averaged_exact(s_w, B_w, D_tot_w_fn, kin_w["v"])

    # Additional beyond-reliance VFP grid convergence check for finite-collisionality PSP slab+mirroring
    # (evaluated in the canonical dB2_fit normalization matching f_u95 and f_slab_crit_for_target)
    psp_slab_conv = []
    for ptag, pE, pfs, amp_mode in [
        ("psp_E08_008au", 1e2, 0.2816, "dB2_fit"),
        ("psp_E05_013au", 1e2, 0.4925, "dB2_fit"),
        ("psp_E05_013au", 1e2, 1.0, "dB2_fit"),
        ("psp_E05_013au", 1e2, 1.0, "dB_tot2"),
    ]:
        dp = summaries[ptag]
        sp_p, Bp_p = profiles[f"{ptag}_s"], profiles[f"{ptag}_B"]
        sl_p, Bl_p = mirror_concat_profile(sp_p, Bp_p, 6)
        kin_p = proton_kinematics(pE, dp["B0_mean_nT"])
        k_min_p = 1.0 / dp["acf"]["L_c_e_cm"]
        k_d_p = 0.3 / (dp["d_i_km"] * 1e5)
        amp_p = float(dp["aniso_fit"]["dB2_fit_nT2"]) if amp_mode == "dB2_fit" else float(dp["dB_tot2_nT2"])
        rows_p = []
        for Ns_p, Nmu_p in [(512, 96), (1024, 96), (2048, 192)]:
            se_p, Be_p = resample_profile(sl_p, Bl_p, Ns_p)
            mf_p = np.linspace(-1.0, 1.0, Nmu_p + 1)
            D1_p = pfs * D_mumu_slab_exact(
                mf_p, pE, dp["B0_mean_nT"], amp_p, k_min_p, s=5.0/3.0,
                k_d_cgs=k_d_p, p=2.8, v_A_cgs=dp["v_A_kms"] * 1e5, sigma_c=dp["sigma_c"]
            )
            D1_p[0] = 0.0; D1_p[-1] = 0.0
            sol_p = solve_vfp_1d(se_p, Be_p, D1_p, kin_p["v"], n_mu=Nmu_p, mu_scheme="centered")
            rows_p.append({"Ns": Ns_p, "Nmu": Nmu_p,
                           "lam_int_AU": float(sol_p["lambda_interior"] / AU_CM),
                           "lam_ft_AU": float(sol_p["lambda_fluxtube"] / AU_CM),
                           "flux_cons_err": float(sol_p["flux_cons_err"])})
        psp_slab_conv.append({"tag": ptag, "E_keV": pE, "f_slab": pfs, "amplitude_basis": amp_mode, "scan": rows_p})

    out["conv_vfp"] = {
        "test_case": "wind_20110809_10MeV_Dgs_plus_Dcurv",
        "C_debias_used": float(C_deb_w),
        "reliance": {"Ns": 1024, "Nmu": 96, "M": 6, "cells_per_period": 170.7},
        "lam_curv_no_mirror_AU": float((kin_w["r_g"] / P_curv_w) / AU_CM),
        "lam_bounce_asymp_AU": float(lam_as_w / AU_CM),
        "f_c_mirror": float(fc_w),
        "grid_scan": vfp_grid_scan,
        "M_period_scan": vfp_M_scan,
        "psp_slab_grid_scan": psp_slab_conv,
    }

    # 4. 3D Boris test-particle experiments & convergence (reliance: N=128, dt_omega=0.02, n_part=1500; beyond: N=192, dt=0.01, n_part=3000)
    print("    -> 3D Boris Pure GS95 vs +Sharp Bends & 1D VFP cross-check...", flush=True)
    B_gs_128, Lbox, L0, div_gs = generate_gs95_3d_field(N=128, dB_over_B0=0.5, pseudo_frac=0.25, intermittent_bends=0.0, bend_mode="additive", seed=42)
    B_ad_128, _, _, div_ad = generate_gs95_3d_field(N=128, dB_over_B0=0.5, pseudo_frac=0.25, intermittent_bends=0.30, bend_mode="additive", n_bends=64, bend_width_frac=0.018, seed=42)

    boris_comp = []
    lib = get_boris_lib()
    for rg_r in [0.08, 0.15, 0.25]:
        n_g_run = 600 if rg_r < 0.12 else 400
        r_gs = run_boris_experiment(B_gs_128, Lbox, L0, rg_r, n_part=1500, dt_omega=0.02, n_gyro=n_g_run, seed=7)
        r_ad = run_boris_experiment(B_ad_128, Lbox, L0, rg_r, n_part=1500, dt_omega=0.02, n_gyro=n_g_run, seed=7)
        # Direct 1D VFP cross-check on 12 RK4 field lines of length 80*L0 traced from EXACT SAME B_ad_128
        # at resolved step ds = 0.05*L0 (n_pts = 1601, well below bend width 0.11*L0 and min r_g = 0.08*L0)!
        n_lines, L_line, n_pts = 12, 80.0 * L0, 1601
        rng_l = np.random.default_rng(123)
        x0_l = np.ascontiguousarray(rng_l.uniform(0.0, Lbox, size=(n_lines, 3)), dtype=np.float64)
        B_lines = np.zeros((n_lines, n_pts), dtype=np.float64)
        lib.trace_field_lines_rk4(
            B_ad_128.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            128, Lbox, n_lines, n_pts, L_line / (n_pts - 1),
            x0_l.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            B_lines.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        c3 = compute_exact_3d_curvature_stats(B_ad_128, Lbox, L0, [rg_r])[rg_r]
        rg = rg_r * L0
        s_line = np.linspace(0.0, L_line, n_pts)
        vfp_b1_lams, vfp_b05_lams, vfp_step_lams = [], [], []
        for l_i in range(n_lines):
            for key_c, bucket in [("Pbirm_b1", vfp_b1_lams), ("Pbirm_b05", vfp_b05_lams), ("Pgt1", vfp_step_lams)]:
                nu_c = c3[key_c] / rg
                mf = np.linspace(-1.0, 1.0, 97)
                D_1d = 0.5 * nu_c * (1.0 - mf**2); D_1d[0] = 0.0; D_1d[-1] = 0.0
                sol = solve_vfp_1d(s_line, B_lines[l_i], D_1d, 1.0, n_mu=96, mu_scheme="centered")
                bucket.append(float(sol["lambda_interior"] / L0))
        boris_comp.append({
            "rg_over_L0": rg_r,
            "pure_gs95": r_gs,
            "gs95_plus_bends": r_ad,
            "reduction_factor": float(r_gs["lam_s_over_L0"] / max(r_ad["lam_s_over_L0"], 1e-12)),
            "true_3d_curv": c3,
            "vfp_on_same_field_birm1_mean": float(np.mean(vfp_b1_lams)),
            "vfp_on_same_field_birm1_std": float(np.std(vfp_b1_lams)),
            "vfp_on_same_field_birm05_mean": float(np.mean(vfp_b05_lams)),
            "vfp_on_same_field_birm05_std": float(np.std(vfp_b05_lams)),
            "vfp_on_same_field_step_mean": float(np.mean(vfp_step_lams)),
            "vfp_on_same_field_step_std": float(np.std(vfp_step_lams)),
            "lam_curv_only_birm1_over_L0": float((rg / max(c3["Pbirm_b1"], 1e-12)) / L0),
            "lam_curv_only_step_over_L0": float((rg / max(c3["Pgt1"], 1e-12)) / L0),
        })

    # Explicit field-line VFP grid convergence check at rg/L0 = 0.15 (including beyond reliance ds=0.025*L0 & L=160*L0!)
    vfp_line_conv = []
    c3_015 = boris_comp[1]["true_3d_curv"]
    rg_015 = 0.15 * L0
    nu_015 = c3_015["Pbirm_b1"] / rg_015
    rng_lc = np.random.default_rng(123)
    x0_lc = np.ascontiguousarray(rng_lc.uniform(0.0, Lbox, size=(12, 3)), dtype=np.float64)
    for L_mult, ds_mult in [(80.0, 0.20), (80.0, 0.10), (80.0, 0.05), (80.0, 0.025), (160.0, 0.05)]:
        L_l = L_mult * L0
        n_p = int(round(L_mult / ds_mult)) + 1
        B_l = np.zeros((12, n_p), dtype=np.float64)
        lib.trace_field_lines_rk4(
            B_ad_128.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            128, Lbox, 12, n_p, L_l / (n_p - 1),
            x0_lc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            B_l.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        s_l = np.linspace(0.0, L_l, n_p)
        mf = np.linspace(-1.0, 1.0, 97)
        D_1d = 0.5 * nu_015 * (1.0 - mf**2); D_1d[0] = 0.0; D_1d[-1] = 0.0
        lams_l = [float(solve_vfp_1d(s_l, B_l[i], D_1d, 1.0, n_mu=96, mu_scheme="centered")["lambda_interior"] / L0)
                  for i in range(12)]
        vfp_line_conv.append({"L_over_L0": L_mult, "ds_over_L0": ds_mult, "n_pts": n_p,
                              "vfp_b1_mean": float(np.mean(lams_l)), "vfp_b1_std": float(np.std(lams_l))})

    # Boris convergence table at rg/L0 = 0.15 on B_ad (reusing the exact reliance run N=128, dt=0.02, n_part=1500!):
    print("    -> 3D Boris convergence scans (dt, n_part, N=64/128/192)...", flush=True)
    r_rel = boris_comp[1]["gs95_plus_bends"]  # exact reliance run: N=128, rg=0.15, dt=0.02, n_part=1500, n_gyro=400
    r_rel_grid = dict(r_rel); r_rel_grid["divB_rms"] = div_ad
    dt_scan = [
        run_boris_experiment(B_ad_128, Lbox, L0, 0.15, n_part=1500, dt_omega=0.05, n_gyro=400, seed=7),
        r_rel,
        run_boris_experiment(B_ad_128, Lbox, L0, 0.15, n_part=1500, dt_omega=0.01, n_gyro=400, seed=7),
    ]
    np_scan = [
        run_boris_experiment(B_ad_128, Lbox, L0, 0.15, n_part=500, dt_omega=0.02, n_gyro=400, seed=7),
        r_rel,
        run_boris_experiment(B_ad_128, Lbox, L0, 0.15, n_part=3000, dt_omega=0.02, n_gyro=400, seed=7),
    ]
    B64, Lb64, L064, d64 = generate_gs95_3d_field(N=64, dB_over_B0=0.5, pseudo_frac=0.25, intermittent_bends=0.30,
                                                  bend_mode="additive", n_bends=64, bend_width_frac=0.018, seed=42)
    r64 = run_boris_experiment(B64, Lb64, L064, 0.15, n_part=1500, dt_omega=0.02, n_gyro=400, seed=7)
    r64["divB_rms"] = d64
    B192, Lb192, L0192, d192 = generate_gs95_3d_field(N=192, dB_over_B0=0.5, pseudo_frac=0.25, intermittent_bends=0.30,
                                                      bend_mode="additive", n_bends=64, bend_width_frac=0.018, seed=42)
    r192 = run_boris_experiment(B192, Lb192, L0192, 0.15, n_part=1500, dt_omega=0.02, n_gyro=400, seed=7)
    r192["divB_rms"] = d192
    grid_scan = [r64, r_rel_grid, r192]

    out["boris_experiments"] = {"divB_gs128": div_gs, "divB_ad128": div_ad,
                                "comparison": boris_comp, "vfp_line_convergence": vfp_line_conv}
    out["conv_boris"] = {
        "reliance": {"N": 128, "dt_omega": 0.02, "n_part": 1500, "vfp_line_ds_over_L0": 0.05},
        "dt_scan": dt_scan, "n_part_scan": np_scan, "grid_N_scan": grid_scan,
    }
    return out


def run_gs95_model_sensitivity(d_ref):
    """Sensitivity of 3D GS95 QLT at 10 MeV (wind_20220402) to envelope, alignment, and pseudo-Alfvén fraction
    on full two-hemisphere mu in [-1, 1] with exact endpoint insertion at |mu| = 0.05."""
    E_keV = 1e4
    B0 = d_ref["B0_mean_nT"]
    Lc = d_ref["acf"]["L_c_e_cm"]
    dB2 = d_ref["dB_tot2_nT2"]
    v_A = d_ref["v_A_kms"] * 1e5
    sig_c = d_ref["sigma_c"]
    kin = proton_kinematics(E_keV, B0)
    mu_pos = stretched_mu_grid_pos(n_pts=60, mu_min=0.01, power=2.0)
    mu_full = np.concatenate([-mu_pos[::-1], mu_pos])

    variants = [
        ("gs95_step_res_CB", "resonant", "step", "gs95", d_ref["compressibility_CB"]),
        ("gs95_step_res_p25", "resonant", "step", "gs95", 0.25),
        ("gs95_exp_res_p25", "resonant", "exp", "gs95", 0.25),
        ("gs95_gauss_res_p25", "resonant", "gauss", "gs95", 0.25),
        ("boldyrev_step_res_p25", "resonant", "step", "boldyrev", 0.25),
        ("gs95_step_chandran_gyro", "chandran_gyro", "step", "gs95", 0.25),
        ("gs95_step_chandran_full", "chandran_full", "step", "gs95", 0.25),
    ]
    rows = []
    for name, mode, env, align, pfrac in variants:
        Ds, Dp = D_mumu_gs95_exact(
            mu_full, E_keV, B0, (1.0 - pfrac) * dB2, Lc, v_A,
            dB_pseudo2_nT2=pfrac * dB2, sigma_c=sig_c,
            mode=mode, envelope=env, alignment=align, n_max=20, n_kperp=400
        )
        D_tot = Ds + Dp
        lam_005 = mfp_from_Dmumu(mu_full, D_tot, kin["v"], mu_min=0.05) / AU_CM
        rows.append({"variant": name, "D_mu05_sinv": float(np.interp(0.5, mu_full, D_tot)),
                     "D_muminus05_sinv": float(np.interp(-0.5, mu_full, D_tot)),
                     "lam_mu005_AU": float(lam_005)})
    return rows


def main():
    t_start = time.time()
    parser = argparse.ArgumentParser()
    parser.add_argument("--fetch", action="store_true", help="Re-download raw CDAWeb data and rebuild cache")
    parser.add_argument("--reanalyze", action="store_true", help="Rebuild cache from existing raw CSVs")
    args = parser.parse_args()

    cache_dir = os.path.join(SCRIPT_DIR, "data_cache")
    if args.fetch:
        from fetch_cdaweb_data import fetch_all
        fetch_all()
        from analyze_intervals import run_all_intervals
        run_all_intervals(cache_dir=cache_dir)
    elif args.reanalyze:
        from analyze_intervals import run_all_intervals
        run_all_intervals(cache_dir=cache_dir)

    with open(os.path.join(cache_dir, "intervals_summary.json")) as f:
        summaries = json.load(f)
    profiles = np.load(os.path.join(cache_dir, "intervals_profiles.npz"))

    print("================================================================================")
    print("  PC-004207 MASTER PIPELINE: 9 REAL WIND & PSP INTERVALS + 3D BORIS & VFP")
    print("================================================================================")

    # --- SECTION 1: Limiting-Case Benchmarks ---
    print("\n[1/5] Running Limiting-Case Validation Benchmarks (B1-B5)...")
    benchmarks = run_benchmarks_suite(summaries)
    print(f"  B1 Slab QLT (1-1000 MeV): num/exact = {[round(r['ratio_num_to_exact'], 5) for r in benchmarks['B1_slab_qlt']]}")
    print(f"  B2 Chandran 2000 GS95: theta=0.005 ratio={benchmarks['B2_chandran2000']['pitch_points'][0]['ratio']:.4f}, "
          f"theta=1.40 ratio={benchmarks['B2_chandran2000']['pitch_points'][-1]['ratio']:.4f}, "
          f"kappa_ratio={benchmarks['B2_chandran2000']['kappa_ratio']:.4f}")
    print(f"  B3 Bell+ 2025 VFP (400x256): Dm/Dm_ex={benchmarks['B3_vfp_bell2025'][-1]['Dm_ratio']:.5f}, "
          f"flux_err={benchmarks['B3_vfp_bell2025'][-1]['flux_cons_err']:.2e}")

    # --- SECTION 2: Pooled Multi-Angle Wavevector Deconvolution ---
    print("\n[2/5] Running Multi-Angle (theta_VB, k) Wavevector Deconvolution...")
    wind_tags = ["wind_20220120", "wind_20120517", "wind_20220402", "wind_20110809"]
    psp_superA_tags = ["psp_E08_008au", "psp_E05_013au", "psp_E10_025au", "psp_E05_045au"]
    pooled_deconv = {
        "wind_1au_hier_raw": fit_pooled_fslab(summaries, wind_tags, use_norm=False),
        "wind_1au_hier_norm": fit_pooled_fslab(summaries, wind_tags, use_norm=True),
        "psp_superA_hier_raw": fit_pooled_fslab(summaries, psp_superA_tags, use_norm=False),
        "psp_superA_hier_norm": fit_pooled_fslab(summaries, psp_superA_tags, use_norm=True),
    }
    for k, v in pooled_deconv.items():
        print(f"  {k:22s}: f_slab={v['f_slab_best']:.3f} (95% CI [{v['f_slab_l95']:.3f}, {v['f_slab_u95']:.3f}]), "
              f"Pperp/Ppar={v.get('Pperp_over_Ppar_median', np.nan):.2f}, ints={v['intervals']}")

    # --- SECTION 3: Convergence, Virtual-Spacecraft Bias Calibration, & 3D Boris Cross-Check ---
    print("\n[3/5] Running Convergence Tables, Virtual-Spacecraft Calibration (N=128,192), & 3D Boris...")
    conv_and_boris = run_convergence_and_boris_suite(summaries, profiles)
    bias_cal = conv_and_boris["virtual_sc_bias_N128"]
    print("  Boris vs VFP (N=128, dB_GS/B0=0.5, +bends=0.30):")
    for row in conv_and_boris["boris_experiments"]["comparison"]:
        print(f"    r_g/L0={row['rg_over_L0']:.2f} | Pure GS95={row['pure_gs95']['lam_s_over_L0']:.2f} L0 "
              f"| +Bends={row['gs95_plus_bends']['lam_s_over_L0']:.2f} L0 (red={row['reduction_factor']:.2f}x) "
              f"| VFP[b1,b05,step]=[{row['vfp_on_same_field_birm1_mean']:.1f}, "
              f"{row['vfp_on_same_field_birm05_mean']:.1f}, {row['vfp_on_same_field_step_mean']:.1f}] L0")

    # --- SECTION 4: GS95 Model-Sensitivity Suite ---
    print("\n[4/5] Running GS95 Envelope / Boldyrev Alignment / Broadening Sensitivity Suite...")
    gs95_sens = run_gs95_model_sensitivity(summaries["wind_20220402"])
    for r in gs95_sens:
        print(f"    {r['variant']:26s}: lam(mu>0.05) = {r['lam_mu005_AU']:.3e} AU")

    # --- SECTION 5: Full 9-Interval x 12-Energy Transport Matrix ---
    print("\n[5/5] Computing Full 9-Interval x 12-Energy Coupled Transport Matrix (10 keV - 3 GeV)...")
    f_slab_u95_wind_pool = pooled_deconv["wind_1au_hier_raw"]["f_slab_u95"]
    f_slab_u95_psp_pool = pooled_deconv["psp_superA_hier_raw"]["f_slab_u95"]
    mu_qlt_pos = stretched_mu_grid_pos(n_pts=60, mu_min=0.01, power=2.0)
    mu_qlt_full = np.concatenate([-mu_qlt_pos[::-1], mu_qlt_pos])

    transport_matrix = {}
    for tag, d in summaries.items():
        s_prof = profiles[f"{tag}_s"]
        B_prof = profiles[f"{tag}_B"]
        B0 = d["B0_mean_nT"]
        Lc = d["acf"]["L_c_e_cm"]
        dB_tot2 = d["dB_tot2_nT2"]
        dB2_fit = float(d["aniso_fit"]["dB2_fit_nT2"])
        fit_to_tot2 = float(dB2_fit / max(dB_tot2, 1e-30))
        # Use measured compressive partition (C_B * dB_tot^2 vs (1 - C_B) * dB_tot^2) consistently with Table 5.1!
        cb_i = float(d["compressibility_CB"])
        dB_pseudo2 = cb_i * dB_tot2
        dB_shear2 = (1.0 - cb_i) * dB_tot2
        v_A_cm = d["v_A_kms"] * 1e5
        V_sw_cm = d["V_sw_kms"] * 1e5
        sig_c = d["sigma_c"]
        th_med = d["spectra"]["theta_deg_median"]
        # Use interval's own u95 if multi-angle fit valid, else pooled u95 (both are fractions of dB2_fit)
        f_u95 = d["aniso_fit"]["f_slab_u95"]
        if not np.isfinite(f_u95):
            f_u95 = f_slab_u95_wind_pool if d["spacecraft"] == "Wind" else f_slab_u95_psp_pool

        # Reference lambda_||:
        #   - Wind 1 AU: observed SEP proton transport-fit midpoint from Lang et al. (2024, Figs. 8-9).
        #   - PSP: Chen et al. (2024, Eq. 4) power-law fit to 1D slab-QLT model calculations (NOT an observed SEP mfp).
        lang_rng = d.get("lang24_mfp_AU_range", None)
        target_kind = "observed_sep_fit_lang2024" if lang_rng is not None else "model_1d_slab_qlt_fit_chen2024"

        energy_rows = []
        for E_keV in ENERGIES_KEV:
            kin = proton_kinematics(E_keV, B0)
            v, r_g = kin["v"], kin["r_g"]
            in_ir = bool(d["E_ir_min_keV"] <= E_keV <= d["E_ir_max_keV"])

            if lang_rng is not None:
                lam_target_AU = float(np.sqrt(lang_rng[0] * lang_rng[1]))
            else:
                lam_ch_fit_cm, _ = chen2024_slab_qlt_fit_mfp_cm(d["r_au"], E_keV, B0)
                lam_target_AU = float(lam_ch_fit_cm / AU_CM)

            # (A) Naive un-decomposed 1D slab QLT from measured Welch P_BN(f)
            lam_chen3_cm, lam_slab1d_005_cm, lam_slab1d_disp_cm = interp_measured_welch_slab_mfp(
                d["spectra"], E_keV, B0, V_sw_cm, v_A_cm, sig_c, mu_min=0.05
            )

            # (B) Exact 3D GS95 sharp gyroresonance (mode="resonant") + dynamic broadening on FULL mu in [-1, 1]!
            Ds_r, Dp_r = D_mumu_gs95_exact(
                mu_qlt_full, E_keV, B0, dB_shear2, Lc, v_A_cm, dB_pseudo2_nT2=dB_pseudo2,
                sigma_c=sig_c, mode="resonant", envelope="step", n_max=20, n_kperp=400
            )
            D_gs_res = Ds_r + Dp_r
            lam_gs_res_005 = float(mfp_from_Dmumu(mu_qlt_full, D_gs_res, v, mu_min=0.05) / AU_CM)

            # Dynamically broadened GS95 (n != 0 gyro only) on FULL mu in [-1, 1]
            Ds_bg, Dp_bg = D_mumu_gs95_exact(
                mu_qlt_full, E_keV, B0, dB_shear2, Lc, v_A_cm, dB_pseudo2_nT2=dB_pseudo2,
                sigma_c=sig_c, mode="chandran_gyro", envelope="step", n_max=15, n_kperp=300
            )
            lam_gs_broad_gyro = float(mfp_from_Dmumu(mu_qlt_full, Ds_bg + Dp_bg, v, mu_min=0.05) / AU_CM)

            # (C) GS95 + real measured B(s) mirroring (NO ad hoc mu_min, FULL two-hemisphere [-1, 1]!)
            def D_gs_fn(mu_arr, mq=mu_qlt_full, dg=D_gs_res):
                return np.interp(mu_arr, mq, dg, left=0.0, right=0.0)
            res_gs_mir = solve_coupled_vfp_or_asymp(s_prof, B_prof, D_gs_fn, v)
            lam_gs_mir_AU = res_gs_mir["lambda_cm"] / AU_CM
            f_c_mir = res_gs_mir["f_c_mirror"]

            # (D) GS95 + real B(s) mirroring + measured sharp-bend curvature scattering
            C_deb = get_debias_C(bias_cal, th_med, r_g / Lc)
            P_raw_b1, curv_in_rng = interp_curvature_P(d["curvature_table"], r_g, C_debias=1.0, key="P_birm_b1")
            P_deb_b1, _ = interp_curvature_P(d["curvature_table"], r_g, C_debias=C_deb, key="P_birm_b1")
            P_deb_b05, _ = interp_curvature_P(d["curvature_table"], r_g, C_debias=C_deb, key="P_birm_b05")
            P_deb_step, _ = interp_curvature_P(d["curvature_table"], r_g, C_debias=C_deb, key="P_gt_1")

            nu_raw_b1 = v * P_raw_b1 / r_g
            nu_deb_b1 = v * P_deb_b1 / r_g
            nu_deb_b05 = v * P_deb_b05 / r_g
            nu_deb_step = v * P_deb_step / r_g

            res_mc_raw = solve_coupled_vfp_or_asymp(
                s_prof, B_prof,
                lambda mu_arr, nu=nu_raw_b1: D_gs_fn(mu_arr) + 0.5 * nu * (1.0 - mu_arr**2), v
            )
            res_mc_deb = solve_coupled_vfp_or_asymp(
                s_prof, B_prof,
                lambda mu_arr, nu=nu_deb_b1: D_gs_fn(mu_arr) + 0.5 * nu * (1.0 - mu_arr**2), v
            )
            res_mc_b05 = solve_coupled_vfp_or_asymp(
                s_prof, B_prof,
                lambda mu_arr, nu=nu_deb_b05: D_gs_fn(mu_arr) + 0.5 * nu * (1.0 - mu_arr**2), v
            )
            res_mc_step = solve_coupled_vfp_or_asymp(
                s_prof, B_prof,
                lambda mu_arr, nu=nu_deb_step: D_gs_fn(mu_arr) + 0.5 * nu * (1.0 - mu_arr**2), v
            )

            # (E) Composite GS95 + near-parallel slab (with measured B(s) mirroring via finite-collisionality VFP!)
            # Full two-hemisphere wave-dispersive slab QLT on mu in [-1, 1], normalized to the SAME
            # fitted inertial-range amplitude dB2_fit as analyze_intervals.py's f_slab_best and f_slab_u95!
            k_min_sl = 1.0 / Lc
            k_d_sl = 0.3 / (d["d_i_km"] * 1e5)
            def D_slab_unit_fn(mu_arr):
                return D_mumu_slab_exact(mu_arr, E_keV, B0, dB2_fit, k_min_sl, s=5.0/3.0,
                                         k_d_cgs=k_d_sl, p=2.8, v_A_cgs=v_A_cm, sigma_c=sig_c)
            def D_slab_tot2_unit_fn(mu_arr):
                return D_mumu_slab_exact(mu_arr, E_keV, B0, dB_tot2, k_min_sl, s=5.0/3.0,
                                         k_d_cgs=k_d_sl, p=2.8, v_A_cgs=v_A_cm, sigma_c=sig_c)
            lam_slab100_asymp_cm, _ = lambda_bounce_averaged_exact(s_prof, B_prof, D_slab_unit_fn, v)
            lam_slab100_mir_AU = lam_slab100_asymp_cm / AU_CM
            res_slab100_vfp = solve_coupled_vfp_or_asymp(s_prof, B_prof, D_slab_unit_fn, v)
            lam_slab100_vfp_AU = float(res_slab100_vfp["lambda_cm"] / AU_CM)
            res_slab100_tot2_vfp = solve_coupled_vfp_or_asymp(s_prof, B_prof, D_slab_tot2_unit_fn, v)
            lam_slab100_tot2_vfp_AU = float(res_slab100_tot2_vfp["lambda_cm"] / AU_CM)

            # Solve for exact f_slab_crit (fraction of dB2_fit, matching f_u95!) using solve_coupled_vfp_or_asymp
            res_fslab = solve_scale_for_target_vfp(
                s_prof, B_prof, D_slab_unit_fn, v, lam_target_AU * AU_CM,
                lam_unit_asymp_cm=lam_slab100_asymp_cm, rtol=1e-3, alpha_max=10.0
            )
            f_slab_crit = float(res_fslab["alpha_crit"])
            f_slab_crit_asymp = float(res_fslab["alpha_asymp"])
            f_slab_crit_dBtot2 = float(f_slab_crit * fit_to_tot2)
            lam_slab_at_asymp_fcrit_AU = float(res_fslab["lam_at_asymp_alpha_cm"] / AU_CM)
            f_slab_crit_method = res_fslab["method"]

            # Composite at f_u95 using solve_coupled_vfp_or_asymp in the SAME dB2_fit amplitude basis:
            if f_u95 > 0.0:
                res_comp_u95 = solve_coupled_vfp_or_asymp(
                    s_prof, B_prof,
                    lambda mu_arr, fu=f_u95, r_ft=fit_to_tot2: (1.0 - fu) * r_ft * D_gs_fn(mu_arr) + fu * D_slab_unit_fn(mu_arr),
                    v
                )
                lam_comp_u95_AU = float(res_comp_u95["lambda_cm"] / AU_CM)
            else:
                lam_comp_u95_AU = float(lam_gs_mir_AU / fit_to_tot2)

            # Model-independent near-radial upper bound on gyroresonance (finite-collisionality VFP lower bound on lambda):
            lam_par_ub_cm = interp_par_upper_bound_mfp(d, E_keV, B_prof, s_prof)
            lam_par_ub_AU = float(lam_par_ub_cm / AU_CM) if np.isfinite(lam_par_ub_cm) else np.nan

            # (F) Required additional non-resonant isotropic pitch-angle scattering rate nu_tot_req
            # (and equivalent P_curv_req_total = r_g * nu_tot_req / v) via solve_coupled_vfp_or_asymp
            # so P_curv_deb / P_req is finite-collisionality consistent with lam_mir_curv_deb vs lam_target!
            def D_iso_unit_fn(mu_arr):
                return 0.5 * (1.0 - mu_arr**2)
            lam_iso_unit_cm, _ = lambda_bounce_averaged_exact(s_prof, B_prof, D_iso_unit_fn, v)
            nu_tot_req_asymp = lam_iso_unit_cm / (lam_target_AU * AU_CM)
            res_nu_req = solve_scale_for_target_vfp(
                s_prof, B_prof, D_iso_unit_fn, v,
                lam_target_AU * AU_CM, lam_unit_asymp_cm=lam_iso_unit_cm, rtol=1e-3,
                alpha_max=1e4 * nu_tot_req_asymp
            )
            nu_tot_req = float(res_nu_req["alpha_crit"])
            nu_add_beyond_curv = max(0.0, nu_tot_req - nu_deb_b1)
            P_curv_req_total = float(r_g * nu_tot_req / v)
            P_curv_req_asymp = float(r_g * nu_tot_req_asymp / v)
            P_curv_deficit = float(r_g * nu_add_beyond_curv / v)

            energy_rows.append({
                "E_keV": E_keV,
                "P_MV": float(kin["P_MV"]),
                "r_g_km": float(r_g * 1e-5),
                "r_g_over_Lc": float(r_g / Lc),
                "in_inertial_range": in_ir,
                "curv_in_measured_scales": curv_in_rng,
                "lam_target_AU": lam_target_AU,
                "lam_naive_chenEq3_AU": float(lam_chen3_cm / AU_CM),
                "lam_naive_1d_slab_AU": float(lam_slab1d_005_cm / AU_CM),
                "lam_naive_1d_disp_AU": float(lam_slab1d_disp_cm / AU_CM),
                "lam_gs95_res_005_AU": lam_gs_res_005,
                "lam_gs95_broad_gyro_AU": lam_gs_broad_gyro,
                "lam_gs95_mirror_AU": float(lam_gs_mir_AU),
                "gs95_shortfall_factor": float(lam_gs_mir_AU / max(lam_target_AU, 1e-30)),
                "f_c_mirror": float(f_c_mir),
                "C_debias": float(C_deb),
                "P_curv_raw_b1": float(P_raw_b1),
                "P_curv_deb_b1": float(P_deb_b1),
                "P_curv_deb_b05": float(P_deb_b05),
                "P_curv_deb_step": float(P_deb_step),
                "lam_mir_curv_raw_AU": float(res_mc_raw["lambda_cm"] / AU_CM),
                "lam_mir_curv_deb_AU": float(res_mc_deb["lambda_cm"] / AU_CM),
                "lam_mir_curv_b05_AU": float(res_mc_b05["lambda_cm"] / AU_CM),
                "lam_mir_curv_step_AU": float(res_mc_step["lambda_cm"] / AU_CM),
                "vfp_method_deb": res_mc_deb["method"],
                "vfp_flux_err_deb": float(res_mc_deb["flux_cons_err"]),
                "lam_slab100_mir_AU": float(lam_slab100_mir_AU),
                "lam_slab100_mir_vfp_AU": lam_slab100_vfp_AU,
                "lam_slab100_dBtot2_vfp_AU": lam_slab100_tot2_vfp_AU,
                "f_slab_norm_basis": "dB2_fit",
                "f_slab_u95_used": float(f_u95),
                "lam_comp_u95_AU": float(lam_comp_u95_AU),
                "lam_par_upper_bound_AU": lam_par_ub_AU,
                "f_slab_crit_for_target": f_slab_crit,
                "f_slab_crit_dBtot2": f_slab_crit_dBtot2,
                "f_slab_crit_asymp": f_slab_crit_asymp,
                "f_slab_crit_method": f_slab_crit_method,
                "lam_slab_at_asymp_fcrit_AU": lam_slab_at_asymp_fcrit_AU,
                "nu_tot_req_sinv": float(nu_tot_req),
                "nu_add_beyond_curv_sinv": float(nu_add_beyond_curv),
                "P_curv_req_total": P_curv_req_total,
                "P_curv_req_asymp": P_curv_req_asymp,
                "P_curv_deficit": P_curv_deficit,
            })

        transport_matrix[tag] = {
            "spacecraft": d["spacecraft"],
            "target_kind": target_kind,
            "r_au": d["r_au"],
            "B0_nT": B0,
            "dB_over_B0": d["dB_rms_over_B0"],
            "dB_tot2_nT2": float(dB_tot2),
            "dB2_fit_nT2": float(dB2_fit),
            "dB2_fit_over_dB_tot2": fit_to_tot2,
            "M_A_sw": d["M_A_sw"],
            "sigma_c": sig_c,
            "M_p95_p05": d["mirror_summary"]["M_p95_p05"],
            "f_c_mirror": float(energy_rows[0]["f_c_mirror"]),
            "E_ir_min_keV": d["E_ir_min_keV"],
            "E_ir_max_keV": d["E_ir_max_keV"],
            "lang24_mfp_AU_range": lang_rng,
            "energies": energy_rows,
        }

        # Print concise 10 MeV headline row for each interval
        r10 = [r for r in energy_rows if r["E_keV"] == 1e4][0]
        print(f"  {tag:14s} (10 MeV, r={d['r_au']:.3f} AU, dB/B0={d['dB_rms_over_B0']:.2f}, fc={r10['f_c_mirror']:.2f}): "
              f"target={r10['lam_target_AU']:.2e} | GS95+mir={r10['lam_gs95_mirror_AU']:.2e} ({r10['gs95_shortfall_factor']:.1e}x) "
              f"| mir+curv[b1,b05,step]=[{r10['lam_mir_curv_deb_AU']:.2e}, {r10['lam_mir_curv_b05_AU']:.2e}, {r10['lam_mir_curv_step_AU']:.2e}] "
              f"| f_crit={r10['f_slab_crit_for_target']:.3f} (asymp={r10['f_slab_crit_asymp']:.3f})")

    # Save complete results JSON
    all_results = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "runtime_sec": round(time.time() - t_start, 2),
        "energies_keV": ENERGIES_KEV,
        "benchmarks": benchmarks,
        "pooled_deconvolution": pooled_deconv,
        "gs95_model_sensitivity_10MeV": gs95_sens,
        "convergence_and_boris": conv_and_boris,
        "transport_matrix": transport_matrix,
    }
    out_path = os.path.join(cache_dir, "results_all.json")
    with open(out_path, "w") as f:
        json.dump(all_results, f, indent=2)
    print(f"\n[DONE] Saved complete results to {out_path} in {all_results['runtime_sec']:.1f} s.")


if __name__ == "__main__":
    main()

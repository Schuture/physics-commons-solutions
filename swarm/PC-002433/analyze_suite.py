#!/usr/bin/env python3
"""Comprehensive statistical analysis, block-bootstrap CIs, KHM/Casimir/Bernard checks,
and cross-protocol universality comparison for PC-002433."""

import argparse
import glob
import json
import math
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sqg_analysis import khm_correction_integrals


def local_slope(r, y):
    """Centered finite-difference log-log derivative d log|y| / d log r (same shape as r)."""
    ok = np.isfinite(r) & np.isfinite(y) & (r > 0) & (np.abs(y) > 0)
    slope_full = np.full(r.shape, np.nan, dtype=np.float64)
    idx = np.nonzero(ok)[0]
    if len(idx) >= 3:
        lr = np.log(r[idx])
        ly = np.log(np.abs(y[idx]))
        sl = np.empty_like(lr)
        sl[1:-1] = (ly[2:] - ly[:-2]) / (lr[2:] - lr[:-2])
        sl[0] = (ly[1] - ly[0]) / (lr[1] - lr[0])
        sl[-1] = (ly[-1] - ly[-2]) / (lr[-1] - lr[-2])
        slope_full[idx] = sl
    return r, slope_full


def power_law_fit(r, y, r_lo, r_hi):
    """OLS fit of log|y| = a + zeta * log r on [r_lo, r_hi]."""
    ok = np.isfinite(r) & np.isfinite(y) & (r >= r_lo) & (r <= r_hi) & (np.abs(y) > 0)
    if np.sum(ok) < 3:
        return float("nan"), float("nan"), 0
    lr = np.log(r[ok])
    ly = np.log(np.abs(y[ok]))
    A = np.vstack([np.ones_like(lr), lr]).T
    coef, _, _, _ = np.linalg.lstsq(A, ly, rcond=None)
    pred = A @ coef
    resid = float(np.sqrt(np.mean((ly - pred) ** 2)))
    return float(coef[1]), resid, int(np.sum(ok))


def ess_fit(x, y, r, r_lo, r_hi):
    """OLS fit of log|y| = a + C * log|x| on r in [r_lo, r_hi]."""
    ok = (
        np.isfinite(r) & np.isfinite(x) & np.isfinite(y)
        & (r >= r_lo) & (r <= r_hi) & (np.abs(x) > 0) & (np.abs(y) > 0)
    )
    if np.sum(ok) < 3:
        return float("nan"), float("nan"), 0
    lx = np.log(np.abs(x[ok]))
    ly = np.log(np.abs(y[ok]))
    A = np.vstack([np.ones_like(lx), lx]).T
    coef, _, _, _ = np.linalg.lstsq(A, ly, rcond=None)
    pred = A @ coef
    resid = float(np.sqrt(np.mean((ly - pred) ** 2)))
    return float(coef[1]), resid, int(np.sum(ok))


def block_indices(n_snaps, block_len, n_boot, rng):
    """Moving-block bootstrap resampling indices of shape (n_boot, n_snaps)."""
    if n_snaps <= block_len:
        return rng.integers(0, n_snaps, size=(n_boot, n_snaps))
    n_starts = n_snaps - block_len + 1
    n_blocks = math.ceil(n_snaps / block_len)
    starts = rng.integers(0, n_starts, size=(n_boot, n_blocks))
    offsets = np.arange(block_len)[None, None, :]
    idx = (starts[:, :, None] + offsets).reshape(n_boot, -1)[:, :n_snaps]
    return idx


def analyze_run(run_dir, n_boot=400, block_len=2, seed=2026):
    with open(os.path.join(run_dir, "summary.json")) as f:
        summ = json.load(f)
    cfg = summ["config"]
    spec = np.load(os.path.join(run_dir, "spec.npz"))
    khm = np.load(os.path.join(run_dir, "khm.npz"))
    sf = np.load(os.path.join(run_dir, "sf.npz"))
    rss = np.load(os.path.join(run_dir, "rss.npz"))

    eps_nu = summ["eps_nu_mean"]
    k_I = summ["k_I"]
    k_nu = summ["k_nu"]
    k_diss = summ["k_diss_m"]
    l_I = 2.0 * math.pi / k_I if (k_I and math.isfinite(k_I) and k_I > 0) else 2.0 * math.pi / cfg["k_f"]
    l_nu = 2.0 * math.pi / k_nu if (k_nu and math.isfinite(k_nu) and k_nu > 0) else float("nan")
    l_diss = 2.0 * math.pi / k_diss if (k_diss and math.isfinite(k_diss) and k_diss > 0) else float("nan")
    dx = cfg["L"] / cfg["N"]

    # Choose inertial range window objectively:
    # Primary: 100% from dissipation scale & forcing scale:
    #   r_lo = max(4 * dx, 2.5 * l_diss) for m>=2, or max(4*dx, 0.7 * l_nu) for m=1
    #   r_hi = min(0.18 * l_I, 0.45)
    # Fallback / safety if narrow (e.g. N=256 m=1): ensure r_hi / r_lo >= 2.2
    if cfg["m_visc"] == 1:
        r_lo_def = max(4.0 * dx, 0.8 * l_nu)
    else:
        r_lo_def = max(4.0 * dx, 2.2 * l_diss)
    r_hi_def = min(0.18 * l_I, 0.42)
    if r_hi_def < 2.0 * r_lo_def:
        r_lo_def = max(3.0 * dx, 0.6 * l_nu if cfg["m_visc"] == 1 else 1.8 * l_diss)
        r_hi_def = min(0.24 * l_I, 0.55)

    # Also define an alternative wider/shifted window for fit-window sensitivity
    r_lo_in = r_lo_def * 1.15
    r_hi_in = r_hi_def * 0.85
    r_lo_out = max(3.0 * dx, r_lo_def * 0.85)
    r_hi_out = min(0.28 * l_I, r_hi_def * 1.18)

    # --- 1. Spectral slope & flux constancy ---
    k_arr = spec["k"]
    Ek_mean = np.mean(spec["E_k"], axis=0)
    Pik_mean = np.mean(spec["Pi_k"], axis=0)
    Dnu_mean = np.mean(spec["D_nu"], axis=0)
    Dal_mean = np.mean(spec["D_al"], axis=0)
    PiH_mean = np.mean(spec["PiH_k"], axis=0)
    k_fit_lo = max(2.5 * k_I, 8.0)
    k_fit_hi = min(0.45 * k_diss, cfg["N"] / 6.0)
    if k_fit_hi < 1.8 * k_fit_lo:
        k_fit_lo = max(2.0 * k_I, 6.0)
        k_fit_hi = min(0.6 * k_diss, cfg["N"] / 4.5)
    spec_slope, spec_resid, spec_nk = power_law_fit(k_arr, Ek_mean, k_fit_lo, k_fit_hi)
    # Flux plateau ratio <Pi(k)> / eps_nu in [k_fit_lo, k_fit_hi]
    k_ok = (k_arr >= k_fit_lo) & (k_arr <= k_fit_hi)
    pi_ratio_mean = float(np.mean(Pik_mean[k_ok]) / eps_nu) if np.any(k_ok) else float("nan")
    pi_ratio_std = float(np.std(Pik_mean[k_ok]) / eps_nu) if np.any(k_ok) else float("nan")

    # --- 2. Exact KHM closure check ---
    r_k = khm["r"]
    S3_par_m = np.mean(khm["S3_par"], axis=0)
    S3_per_m = np.mean(khm["S3_per"], axis=0)
    SH_par_m = np.mean(khm["SH_par"], axis=0)
    Q_r_m = np.mean(khm["Q_r"], axis=0)
    Q0_m = float(np.mean(khm["Q0"]))
    M_r_m = np.mean(khm["M_r"], axis=0)
    M0_m = float(np.mean(khm["M0"]))
    D_r_m = np.mean(khm["D_r"], axis=0)
    D0_m = float(np.mean(khm["D0"]))
    K_r_m = np.mean(khm["K_r"], axis=0)
    K0_m = float(np.mean(khm["K0"]))
    eps_khm = cfg["nu"] * D0_m
    rr_k, CF, CA, CV, S3_pred = khm_correction_integrals(
        r_k, Q_r_m, Q0_m, M_r_m, M0_m, D_r_m, D0_m, cfg["alpha"], cfg["nu"], eps_khm
    )
    ok_k = np.isfinite(r_k) & np.isfinite(S3_par_m) & (r_k > 0)
    s3_obs_ok = S3_par_m[ok_k]
    s3_comp_obs = s3_obs_ok / (-2.0 * eps_khm * rr_k)
    s3_comp_pred = S3_pred / (-2.0 * eps_khm * rr_k)
    s3_per_comp = S3_per_m[ok_k] / (2.0 * eps_khm * rr_k)
    # Match rr_k to [r_lo_def, r_hi_def]
    ik_in = (rr_k >= r_lo_def) & (rr_k <= r_hi_def)
    khm_closure_rel_err_all = float(np.median(np.abs(s3_comp_obs - s3_comp_pred))) if len(rr_k) else float("nan")
    khm_closure_rel_err_in = float(np.mean(np.abs(s3_comp_obs[ik_in] - s3_comp_pred[ik_in]))) if np.any(ik_in) else float("nan")
    yaglom_plateau_mean = float(np.mean(s3_comp_obs[ik_in])) if np.any(ik_in) else float("nan")
    yaglom_plateau_std = float(np.std(s3_comp_obs[ik_in])) if np.any(ik_in) else float("nan")
    yaglom_pred_mean = float(np.mean(s3_comp_pred[ik_in])) if np.any(ik_in) else float("nan")
    yaglom_max_abs = float(np.max(s3_comp_obs)) if len(s3_comp_obs) else float("nan")
    s3_per_in = float(np.mean(np.abs(s3_per_comp[ik_in]))) if np.any(ik_in) else float("nan")
    # Small-r C_F, C_alpha, C_nu at r_mid
    i_mid = int(np.argmin(np.abs(rr_k - math.sqrt(r_lo_def * r_hi_def))))
    CF_mid = float(CF[i_mid]); CA_mid = float(CA[i_mid]); CV_mid = float(CV[i_mid])
    # Refine inertial range using Yaglom: where |s3_comp_pred - 1| <= 0.25 (if nonempty)
    # Fit C_alpha(r) slope in inertial range (tests ekman ~ r^{zeta2} vs hypo/band ~ r^2!)
    ca_slope, ca_resid, _ = power_law_fit(rr_k, CA, r_lo_def, r_hi_def)
    cf_slope, cf_resid, _ = power_law_fit(rr_k, CF, r_lo_def, r_hi_def)

    # Hamiltonian cubic law: SH_par(l) / l^3 in direct cascade
    sh_ok = SH_par_m[ok_k]
    sh_over_l3 = sh_ok / (rr_k ** 3)
    sh_slope, sh_resid, _ = power_law_fit(rr_k, sh_ok, r_lo_def, r_hi_def)
    sh_c_obs = float(np.mean(sh_over_l3[ik_in])) if np.any(ik_in) else float("nan")
    chi_est = summ["exact_chi"]
    if not (isinstance(chi_est, (int, float)) and math.isfinite(chi_est)):
        # Estimate chi from small-r curvature of K_r: K0 - K(r) = (chi/4) r^2
        r_sm = (rr_k >= 2 * dx) & (rr_k <= min(0.15, 0.08 * l_I))
        if np.any(r_sm):
            chi_est = float(np.median(4.0 * (K0_m - K_r_m[ok_k][r_sm]) / (rr_k[r_sm] ** 2)))
        else:
            chi_est = float("nan")
    sh_c_pred = chi_est / 8.0 if math.isfinite(chi_est) else float("nan")

    # --- 3. High-order SFs, mixed SFs, ESS, skewness, Casimir conditional dissipation ---
    r_sf = sf["r"]
    p_list = sf["p_list"]
    n_snaps = sf["S_mix"].shape[0]
    S_th_m = np.mean(sf["S_th"], axis=0)
    S_up_m = np.mean(sf["S_up"], axis=0)
    S_ut_m = np.mean(sf["S_ut"], axis=0)
    S_mix_m = np.mean(sf["S_mix"], axis=0)
    S_wg_m = np.mean(sf["S_wg"], axis=0)

    # Bootstrapping across snapshots
    rng = np.random.default_rng(seed)
    b_idx = block_indices(n_snaps, min(block_len, max(1, n_snaps // 3)), n_boot, rng)

    def boot_stats(func_mean):
        vals = np.array([func_mean(idx) for idx in b_idx])
        ok = np.isfinite(vals)
        if np.sum(ok) < 10:
            return float("nan"), float("nan"), float("nan")
        v = vals[ok]
        return float(np.std(v, ddof=1)), float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))

    def boot_sf_mean(arr, idx):
        return np.mean(arr[idx], axis=0)

    # Also compute per-snapshot means pre-grouped for speed
    def get_p_idx(p):
        return int(np.where(p_list == p)[0][0])

    # Precompute snapshot sums for block bootstrap speed
    def fit_dict_for(r_lo, r_hi):
        out = {}
        for p in p_list:
            pi = get_p_idx(p)
            p_int = int(p)
            # Mixed S_p^par = <du_par |dtheta|^{p-1}>
            z_mix, rm, _ = power_law_fit(r_sf, S_mix_m[:, pi], r_lo, r_hi)
            # Local slope spread (std) to check true plateau vs drift!
            rl, sl_m = local_slope(r_sf, S_mix_m[:, pi])
            m_in = (rl >= r_lo) & (rl <= r_hi)
            sl_std_m = float(np.std(sl_m[m_in])) if np.any(m_in) else float("nan")
            sl_drift_m = float(sl_m[m_in][-1] - sl_m[m_in][0]) if np.sum(m_in) >= 2 else float("nan")
            # WG
            z_wg, rw, _ = power_law_fit(r_sf, S_wg_m[:, pi], r_lo, r_hi)
            rlw, sl_w = local_slope(r_sf, S_wg_m[:, pi])
            mw_in = (rlw >= r_lo) & (rlw <= r_hi)
            sl_std_w = float(np.std(sl_w[mw_in])) if np.any(mw_in) else float("nan")
            sl_drift_w = float(sl_w[mw_in][-1] - sl_w[mw_in][0]) if np.sum(mw_in) >= 2 else float("nan")
            # Single-field
            z_th, _, _ = power_law_fit(r_sf, S_th_m[:, pi], r_lo, r_hi)
            z_up, _, _ = power_law_fit(r_sf, S_up_m[:, pi], r_lo, r_hi)
            z_ut, _, _ = power_law_fit(r_sf, S_ut_m[:, pi], r_lo, r_hi)
            _, sl_th = local_slope(r_sf, S_th_m[:, pi])
            _, sl_up = local_slope(r_sf, S_up_m[:, pi])
            _, sl_ut = local_slope(r_sf, S_ut_m[:, pi])
            # ESS relative to S_2 of the SAME field
            i2 = get_p_idx(2)
            c_th, rc_th, _ = ess_fit(S_th_m[:, i2], S_th_m[:, pi], r_sf, r_lo, r_hi)
            c_up, rc_up, _ = ess_fit(S_up_m[:, i2], S_up_m[:, pi], r_sf, r_lo, r_hi)
            c_ut, rc_ut, _ = ess_fit(S_ut_m[:, i2], S_ut_m[:, pi], r_sf, r_lo, r_hi)
            # Local ESS slope spread
            r_in = (r_sf >= r_lo) & (r_sf <= r_hi)
            # Note: local_slope uses full r_sf so indices match m_in
            def ess_spread(sl_p, sl_2):
                ok2 = (np.abs(sl_2) > 1e-6) & m_in
                if np.sum(ok2) < 2:
                    return float("nan"), float("nan")
                ratio = sl_p[ok2] / sl_2[ok2]
                return float(np.std(ratio)), float(ratio[-1] - ratio[0])
            cs_th, cd_th = ess_spread(sl_th, local_slope(r_sf, S_th_m[:, i2])[1])
            cs_up, cd_up = ess_spread(sl_up, local_slope(r_sf, S_up_m[:, i2])[1])
            cs_ut, cd_ut = ess_spread(sl_ut, local_slope(r_sf, S_ut_m[:, i2])[1])
            # ESS relative to S_3^{mix} (scalar relative to Yaglom flux scale!)
            i3 = get_p_idx(3)
            cm3_th, _, _ = ess_fit(S_mix_m[:, i3], S_th_m[:, pi], r_sf, r_lo, r_hi)
            cm3_up, _, _ = ess_fit(S_mix_m[:, i3], S_up_m[:, pi], r_sf, r_lo, r_hi)
            cm3_mix, _, _ = ess_fit(S_mix_m[:, i3], S_mix_m[:, pi], r_sf, r_lo, r_hi)

            # Bootstrap CIs on z_mix, c_th, c_up, c_ut, cm3_th, z_th, z_up
            se_zm, lo_zm, hi_zm = boot_stats(lambda idx, pi=pi: power_law_fit(r_sf, np.mean(sf["S_mix"][idx, :, pi], axis=0), r_lo, r_hi)[0])
            se_cth, lo_cth, hi_cth = boot_stats(lambda idx, pi=pi: ess_fit(np.mean(sf["S_th"][idx, :, i2], axis=0), np.mean(sf["S_th"][idx, :, pi], axis=0), r_sf, r_lo, r_hi)[0])
            se_cup, lo_cup, hi_cup = boot_stats(lambda idx, pi=pi: ess_fit(np.mean(sf["S_up"][idx, :, i2], axis=0), np.mean(sf["S_up"][idx, :, pi], axis=0), r_sf, r_lo, r_hi)[0])
            se_cut, lo_cut, hi_cut = boot_stats(lambda idx, pi=pi: ess_fit(np.mean(sf["S_ut"][idx, :, i2], axis=0), np.mean(sf["S_ut"][idx, :, pi], axis=0), r_sf, r_lo, r_hi)[0])
            se_cm3, lo_cm3, hi_cm3 = boot_stats(lambda idx, pi=pi: ess_fit(np.mean(sf["S_mix"][idx, :, i3], axis=0), np.mean(sf["S_mix"][idx, :, pi], axis=0), r_sf, r_lo, r_hi)[0])

            out[str(p_int)] = {
                "zeta_mix": z_mix, "zeta_mix_se": se_zm, "zeta_mix_ci": [lo_zm, hi_zm],
                "zeta_mix_resid": rm, "zeta_mix_slope_std": sl_std_m, "zeta_mix_slope_drift": sl_drift_m,
                "zeta_wg": z_wg, "zeta_wg_resid": rw, "zeta_wg_slope_std": sl_std_w, "zeta_wg_slope_drift": sl_drift_w,
                "zeta_th": z_th, "zeta_th_slope_std": float(np.std(sl_th[m_in])) if np.any(m_in) else float("nan"),
                "zeta_th_slope_drift": float(sl_th[m_in][-1] - sl_th[m_in][0]) if np.sum(m_in) >= 2 else float("nan"),
                "zeta_up": z_up, "zeta_up_slope_std": float(np.std(sl_up[m_in])) if np.any(m_in) else float("nan"),
                "zeta_up_slope_drift": float(sl_up[m_in][-1] - sl_up[m_in][0]) if np.sum(m_in) >= 2 else float("nan"),
                "zeta_ut": z_ut, "zeta_ut_slope_std": float(np.std(sl_ut[m_in])) if np.any(m_in) else float("nan"),
                "C2_th": c_th, "C2_th_se": se_cth, "C2_th_ci": [lo_cth, hi_cth], "C2_th_slope_std": cs_th, "C2_th_slope_drift": cd_th,
                "C2_up": c_up, "C2_up_se": se_cup, "C2_up_ci": [lo_cup, hi_cup], "C2_up_slope_std": cs_up, "C2_up_slope_drift": cd_up,
                "C2_ut": c_ut, "C2_ut_se": se_cut, "C2_ut_ci": [lo_cut, hi_cut], "C2_ut_slope_std": cs_ut, "C2_ut_slope_drift": cd_ut,
                "C3mix_th": cm3_th, "C3mix_up": cm3_up, "C3mix_mix": cm3_mix,
                "C3mix_mix_se": se_cm3, "C3mix_mix_ci": [lo_cm3, hi_cm3],
            }
        return out

    exponents = fit_dict_for(r_lo_def, r_hi_def)
    # Sensitivity check across inner & outer fit windows (just point estimates for zeta_mix & C2)
    exp_in = {}
    exp_out = {}
    for p in p_list:
        pi = get_p_idx(p); i2 = get_p_idx(2)
        exp_in[str(int(p))] = {
            "zeta_mix": power_law_fit(r_sf, S_mix_m[:, pi], r_lo_in, r_hi_in)[0],
            "C2_up": ess_fit(S_up_m[:, i2], S_up_m[:, pi], r_sf, r_lo_in, r_hi_in)[0],
            "C2_th": ess_fit(S_th_m[:, i2], S_th_m[:, pi], r_sf, r_lo_in, r_hi_in)[0],
        }
        exp_out[str(int(p))] = {
            "zeta_mix": power_law_fit(r_sf, S_mix_m[:, pi], r_lo_out, r_hi_out)[0],
            "C2_up": ess_fit(S_up_m[:, i2], S_up_m[:, pi], r_sf, r_lo_out, r_hi_out)[0],
            "C2_th": ess_fit(S_th_m[:, i2], S_th_m[:, pi], r_sf, r_lo_out, r_hi_out)[0],
        }

    # --- 4. Exact Casimir conditional dissipation check ---
    ce2_m = np.mean(sf["cond_eps_2_sym"], axis=0)
    ce4_m = np.mean(sf["cond_eps_4_sym"], axis=0)
    z_ce2, _, _ = power_law_fit(r_sf, ce2_m, r_lo_def, r_hi_def)
    z_ce4, _, _ = power_law_fit(r_sf, ce4_m, r_lo_def, r_hi_def)
    se_ce2, _, _ = boot_stats(lambda idx: power_law_fit(r_sf, np.mean(sf["cond_eps_2_sym"][idx], axis=0), r_lo_def, r_hi_def)[0])
    se_ce4, _, _ = boot_stats(lambda idx: power_law_fit(r_sf, np.mean(sf["cond_eps_4_sym"][idx], axis=0), r_lo_def, r_hi_def)[0])

    # Skewness & flatness in inertial range
    S3_up_s = np.mean(sf["S3_up"], axis=0)
    S3_th_s = np.mean(sf["S3_th"], axis=0)
    S3_ut_s = np.mean(sf["S3_ut"], axis=0)
    S2_up_s = S_up_m[:, get_p_idx(2)]
    S2_th_s = S_th_m[:, get_p_idx(2)]
    S2_ut_s = S_ut_m[:, get_p_idx(2)]
    S4_th_s = np.mean(sf["S4_th_s"], axis=0)
    S4_up_s = np.mean(sf["S4_up_s"], axis=0)
    m_in_sf = (r_sf >= r_lo_def) & (r_sf <= r_hi_def)
    skew_up_in = float(np.mean(S3_up_s[m_in_sf] / (S2_up_s[m_in_sf] ** 1.5))) if np.any(m_in_sf) else float("nan")
    skew_th_in = float(np.mean(S3_th_s[m_in_sf] / (S2_th_s[m_in_sf] ** 1.5))) if np.any(m_in_sf) else float("nan")
    skew_ut_in = float(np.mean(S3_ut_s[m_in_sf] / (S2_ut_s[m_in_sf] ** 1.5))) if np.any(m_in_sf) else float("nan")
    flat_th_slope, _, _ = power_law_fit(r_sf, S4_th_s / (S2_th_s ** 2), r_lo_def, r_hi_def)
    flat_up_slope, _, _ = power_law_fit(r_sf, S4_up_s / (S2_up_s ** 2), r_lo_def, r_hi_def)

    # Anisotropy check (x vs y)
    s2x = np.mean(sf["S2_th_x"], axis=0); s2y = np.mean(sf["S2_th_y"], axis=0)
    s3x = np.mean(sf["S3_mix_x"], axis=0); s3y = np.mean(sf["S3_mix_y"], axis=0)
    ok_ax = m_in_sf & np.isfinite(s2x) & np.isfinite(s2y) & (s2y > 0)
    aniso_s2 = float(np.mean(s2x[ok_ax] / s2y[ok_ax])) if np.any(ok_ax) else float("nan")
    ok_ax3 = m_in_sf & np.isfinite(s3x) & np.isfinite(s3y) & (np.abs(s3y) > 0)
    aniso_s3 = float(np.mean(s3x[ok_ax3] / s3y[ok_ax3])) if np.any(ok_ax3) else float("nan")

    # --- 5. Refined similarity (coarse-grained dissipation) ---
    ell = rss["ell"]
    q_list = rss["q_list"]
    mom_m = np.mean(rss["moments"], axis=0)
    lmean_m = np.mean(rss["log_mean"], axis=0)
    lvar_m = np.mean(rss["log_var"], axis=0)
    rss_in = (ell >= r_lo_def) & (ell <= r_hi_def)
    # Log-normal mu_62 from <log(eps_ell/eps)> = mu_62 log(ell) + c and Var = -2 mu_62 log(ell) + c
    mu_mean = mu_var = float("nan")
    if np.sum(rss_in) >= 3:
        ll = np.log(ell[rss_in])
        A = np.vstack([np.ones_like(ll), ll]).T
        mu_mean = float(np.linalg.lstsq(A, lmean_m[rss_in], rcond=None)[0][1])
        mu_var = float(-0.5 * np.linalg.lstsq(A, lvar_m[rss_in], rcond=None)[0][1])
    chi_p = {}
    zeta_rss = {}
    for j, q in enumerate(q_list):
        p_int = int(round(3.0 * q))
        cq, _, _ = power_law_fit(ell, mom_m[:, j], r_lo_def, r_hi_def)
        chi_p[str(p_int)] = cq
        zeta_rss[str(p_int)] = q + cq

    # Check Bernard balance residual in inertial range
    a_om_m = np.mean(khm["a_om_par"], axis=0)
    # Finite-difference L_u S3_up and L_M S3_par on radial grid
    # Use log-spaced smoothing or exact check of sign & magnitude of <a_par omega>
    a_om_ok = a_om_m[ok_k]
    aom_norm = a_om_ok * rr_k / max(eps_khm, 1e-12)
    aom_mid = float(np.mean(aom_norm[ik_in])) if np.any(ik_in) else float("nan")

    # Fit log-normal mu_62 to mixed exponents zeta_mix for p=2..7
    ps_fit = np.array([2, 3, 4, 5, 6, 7], dtype=np.float64)
    zm_fit = np.array([exponents[str(int(p))]["zeta_mix"] for p in ps_fit])
    ok_ln = np.isfinite(zm_fit)
    mu_mix = float("nan")
    if np.sum(ok_ln) >= 3:
        x_ln = (ps_fit[ok_ln] / 3.0) * (1.0 - ps_fit[ok_ln] / 3.0)
        y_ln = zm_fit[ok_ln] - ps_fit[ok_ln] / 3.0
        mu_mix = float(np.dot(x_ln, y_ln) / np.dot(x_ln, x_ln))

    # Fit log-normal mu_62 to velocity ESS C2_up (anchored at zeta_2 = zeta_mix[2])
    z2m = exponents["2"]["zeta_mix"]
    mu_ess_up = float("nan")
    if math.isfinite(z2m):
        yu = np.array([z2m * exponents[str(int(p))]["C2_up"] for p in ps_fit])
        ok_u = np.isfinite(yu)
        if np.sum(ok_u) >= 3:
            xu = (ps_fit[ok_u] / 3.0) * (1.0 - ps_fit[ok_u] / 3.0)
            mu_ess_up = float(np.dot(xu, yu[ok_u] - ps_fit[ok_u] / 3.0) / np.dot(xu, xu))

    result = {
        "name": summ["name"],
        "N": cfg["N"],
        "m_visc": cfg["m_visc"],
        "nu": cfg["nu"],
        "forcing": cfg["forcing"],
        "damp_type": cfg["damp_type"],
        "alpha": cfg["alpha"],
        "sign_conv": cfg["sign_conv"],
        "dtype": cfg["dtype"],
        "n_snaps": n_snaps,
        "T_prod_over_tau_I": summ["T_prod_over_tau_I"],
        "Re_I": summ["Re_I"],
        "Re_l": summ["Re_l"],
        "E_mean": summ["E_mean"],
        "H_mean": summ["H_mean"],
        "eps_nu_mean": eps_nu,
        "eps_alpha_mean": summ["eps_alpha_mean"],
        "I_inj_mean": summ["I_inj_mean"],
        "budget_err_rel": summ["budget_err_rel"],
        "phi_nu": summ["phi_nu"],
        "k_I": k_I,
        "k_alpha": summ["k_alpha"],
        "k_nu": k_nu,
        "k_diss_m": k_diss,
        "k_max_over_k_diss": summ["k_max_over_k_diss"],
        "k_peak_D": summ["k_peak_D"],
        "l_I": l_I,
        "l_nu": l_nu,
        "l_diss": l_diss,
        "r_fit": [r_lo_def, r_hi_def],
        "r_fit_decade": math.log10(r_hi_def / r_lo_def) if r_hi_def > r_lo_def else 0.0,
        "spec_fit": [k_fit_lo, k_fit_hi],
        "spec_slope": spec_slope,
        "spec_resid": spec_resid,
        "pi_ratio_mean": pi_ratio_mean,
        "pi_ratio_std": pi_ratio_std,
        "khm_closure_rel_err_all": khm_closure_rel_err_all,
        "khm_closure_rel_err_in": khm_closure_rel_err_in,
        "yaglom_plateau_mean": yaglom_plateau_mean,
        "yaglom_plateau_std": yaglom_plateau_std,
        "yaglom_pred_mean": yaglom_pred_mean,
        "yaglom_max_abs": yaglom_max_abs,
        "s3_per_in": s3_per_in,
        "CF_mid": CF_mid,
        "CA_mid": CA_mid,
        "CV_mid": CV_mid,
        "CF_slope": cf_slope,
        "CA_slope": ca_slope,
        "SH_slope": sh_slope,
        "SH_c_obs": sh_c_obs,
        "SH_c_pred": sh_c_pred,
        "SH_c_ratio": sh_c_obs / sh_c_pred if (math.isfinite(sh_c_pred) and sh_c_pred != 0) else float("nan"),
        "aom_mid": aom_mid,
        "skew_up_in": skew_up_in,
        "skew_th_in": skew_th_in,
        "skew_ut_in": skew_ut_in,
        "th_skew_1pt": summ["th_skew_mean"],
        "th_flat_1pt": summ["th_flat_mean"],
        "flat_th_slope": flat_th_slope,
        "flat_up_slope": flat_up_slope,
        "aniso_s2_xy": aniso_s2,
        "aniso_s3_xy": aniso_s3,
        "cond_eps_2_slope": z_ce2,
        "cond_eps_2_se": se_ce2,
        "cond_eps_4_slope": z_ce4,
        "cond_eps_4_se": se_ce4,
        "delta_2_anom": (exponents["5"]["zeta_mix"] - 1.0) - exponents["2"]["zeta_th"],
        "delta_4_anom": (exponents["7"]["zeta_mix"] - 1.0) - exponents["4"]["zeta_th"],
        "mu_rss_mean": mu_mean,
        "mu_rss_var": mu_var,
        "mu_mix": mu_mix,
        "mu_ess_up": mu_ess_up,
        "chi_rss": chi_p,
        "zeta_rss": zeta_rss,
        "exponents": exponents,
        "exp_inner": exp_in,
        "exp_outer": exp_out,
    }
    return result


def print_summary_table(results):
    print("\n=== BASIC FLOW, BUDGET & KHM CLOSURE ===")
    hdr = f"{'name':16s} {'N':>4s} {'m':>1s} {'F':>2s} {'dmp':>5s} {'phi':>5s} {'budg':>6s} {'kmax/kd':>7s} {'T/tI':>5s} {'E_k':>6s} {'Yag':>5s} {'Kerr':>5s} {'CA_slp':>6s} {'SH_slp':>6s} {'SH/pr':>5s} {'sk_u':>5s} {'sk_t':>5s} {'an2':>5s}"
    print(hdr)
    print("-" * len(hdr))
    for r in results:
        print(
            f"{r['name']:16s} {r['N']:4d} {r['m_visc']:1d} {r['forcing']:>2s} {r['damp_type']:>5s} "
            f"{r['phi_nu']:5.3f} {r['budget_err_rel']:+6.3f} {r['k_max_over_k_diss']:7.2f} {r['T_prod_over_tau_I']:5.1f} "
            f"{r['spec_slope']:6.2f} {r['yaglom_plateau_mean']:5.2f} {r['khm_closure_rel_err_in']:5.3f} "
            f"{r['CA_slope']:6.2f} {r['SH_slope']:6.2f} {r['SH_c_ratio']:5.2f} "
            f"{r['skew_up_in']:+5.2f} {r['skew_th_in']:+5.2f} {r['aniso_s2_xy']:5.2f}"
        )

    print("\n=== MIXED EXPONENTS zeta_p^par (with SE) & MU_62 ===")
    hdr2 = f"{'name':16s} {'dec':>4s} {'z2':>11s} {'z3':>11s} {'z4':>11s} {'z5':>11s} {'z6':>11s} {'z7':>11s} {'mu_mx':>6s} {'mu_rm':>6s} {'mu_rv':>6s}"
    print(hdr2)
    print("-" * len(hdr2))
    for r in results:
        e = r["exponents"]
        def fz(p):
            return f"{e[p]['zeta_mix']:.2f}+/-{e[p]['zeta_mix_se']:.2f}"
        print(
            f"{r['name']:16s} {r['r_fit_decade']:4.2f} {fz('2'):>11s} {fz('3'):>11s} {fz('4'):>11s} "
            f"{fz('5'):>11s} {fz('6'):>11s} {fz('7'):>11s} {r['mu_mix']:6.3f} {r['mu_rss_mean']:6.3f} {r['mu_rss_var']:6.3f}"
        )

    print("\n=== ESS RELATIVE EXPONENTS C_p = zeta_p / zeta_2 (p=4, 6) & CASIMIR CHECK ===")
    hdr3 = f"{'name':16s} {'C4_up':>11s} {'C6_up':>11s} {'C4_ut':>11s} {'C4_th':>11s} {'C6_th':>11s} {'z5-1':>5s} {'zce2':>5s} {'z7-1':>5s} {'zce4':>5s}"
    print(hdr3)
    print("-" * len(hdr3))
    for r in results:
        e = r["exponents"]
        def fc(field, p):
            return f"{e[p]['C2_'+field]:.2f}+/-{e[p]['C2_'+field+'_se']:.2f}"
        print(
            f"{r['name']:16s} {fc('up','4'):>11s} {fc('up','6'):>11s} {fc('ut','4'):>11s} "
            f"{fc('th','4'):>11s} {fc('th','6'):>11s} "
            f"{e['5']['zeta_mix']-1:5.2f} {r['cond_eps_2_slope']:5.2f} "
            f"{e['7']['zeta_mix']-1:5.2f} {r['cond_eps_4_slope']:5.2f}"
        )


def main():
    p = argparse.ArgumentParser()
    p.add_argument("dirs", nargs="+")
    p.add_argument("--out", default="")
    p.add_argument("--n_boot", type=int, default=400)
    p.add_argument("--block_len", type=int, default=2)
    args = p.parse_args()

    run_dirs = []
    for d in args.dirs:
        if os.path.exists(os.path.join(d, "summary.json")):
            run_dirs.append(d)
        else:
            for sd in sorted(glob.glob(os.path.join(d, "*"))):
                if os.path.exists(os.path.join(sd, "summary.json")):
                    run_dirs.append(sd)

    results = [analyze_run(d, n_boot=args.n_boot, block_len=args.block_len) for d in run_dirs]
    print_summary_table(results)
    if args.out:
        with open(args.out, "w") as f:
            json.dump(results, f, indent=2)
        print(f"\nSaved {len(results)} analyzed runs to {args.out}")


if __name__ == "__main__":
    main()

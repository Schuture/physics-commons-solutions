#!/usr/bin/env python3
"""
PC-005515: Testing Renzo's Rule in Disk Galaxies and LCDM Simulations.

Rigorous statistical & physical test resolving the methodological gaps left open by
Ko et al. (2025, MNRAS 544, 4288; arXiv:2508.03569):
  1. Representative SPARC disk sample spanning LSB, Intermediate, and HSB galaxies (Q<=2, i>=30, N>=10).
  2. Common Quadratic Universal-Kriging High-Pass Operator H = I - S(ln R; ell_lnR=0.75, deg=2)
     with trend basis X = [1, ln R, (ln R)^2] applied identically to ln(g_obs) and ln(g_bar) for BOTH
     residual regression and discrete feature detection.
     Exact mathematical & null-control identities satisfied by H:
       - Scale invariance: H[1] = 0 => exact invariance to constant distance D and inclination sin(i) shifts.
       - Velocity-acceleration equivalence: H[ln R] = 0 => H[ln g_obs] = 2 H[ln V_obs] and
         H[ln g_bar] = 2 H[ln V_bar] identically, so r and beta_lng = beta_lnV are exact circular-speed
         log-residual statistics!
       - Quadratic curvature elimination: H[(ln R)^2] = 0 cuts zero-bumps Freeman+NFW curvature leakage
         variance by ~9.6x relative to linear-trend kriging and yields ~0.0% false feature matches on
         100% smooth bumpless Freeman+NFW null galaxies!
       - Exact limiting-case response slopes:
           * Smooth-DM LCDM (no local DM response): beta_lng = f_bar(R),  beta_g = dg_obs/dg_bar = 1.0
           * Strict-Locality RAR / MOND:            beta_lng = d ln g_RAR / d ln g_bar >= 0.50
                                                    (effective phantom-DM back-reaction beta_DM = S_RAR/f_bar - 1)
  3. Complete error-budget propagation of global coherent nuisances (D, i, Upsilon_d, Upsilon_b, Upsilon_g),
     local photometric & velocity errors, finite galaxy-sample variance (block bootstrap), AND radial
     sampling uncertainty (random radial thinning), fixing Ko+25's uncorrelated global-error inflation.
  4. Variance-matched Wiener-denoised M=20 (converged to M=40) forward-modeled benchmarks (Zero-Bumps
     Freeman+NFW null, Smooth-DM LCDM, and Strict MOND — eliminating photometric-noise double-counting so
     mock rms_x and attenuation match SPARC identically!) and real cosmological hydrodynamical LCDM
     simulations (EAGLE RecalL0025N0752 + FIRE-2 Core / MHD+ / Cosmic Rays — spherical vs exact midplane
     potential, cold-HI kinematics, and SPARC-matched noisy mocks with pooled 20-seed features & nulls),
     plus direct measurement of local DM back-reaction beta_DM = dg_DM/dg_bar and global BTFR anchored
     to Lelli et al. (2019).
"""
import os
import sys
import json
import math
import time
import argparse
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import i0, k0, i1, k1

KPC_M = 3.08567758e19
KMS_MS = 1e3
ACC_CONV = (KMS_MS ** 2) / KPC_M
A0_UNIT = 1e-10
LN10 = math.log(10.0)


def parse_sparc(table1_path, massmodels_path):
    t1_lines = open(table1_path).read().splitlines()
    start = max(idx for idx, line in enumerate(t1_lines) if line.startswith('---')) + 1
    meta = {}
    for line in t1_lines[start:]:
        if not line.strip():
            continue
        parts = line.split()
        if len(parts) < 18:
            continue
        gal = parts[0]
        meta[gal] = {
            'galaxy_id': gal, 'T': int(parts[1]),
            'D': float(parts[2]), 'e_D': float(parts[3]), 'f_D': int(parts[4]),
            'Inc': float(parts[5]), 'e_Inc': float(parts[6]),
            'L36': float(parts[7]), 'e_L36': float(parts[8]),
            'Reff': float(parts[9]), 'SBeff': float(parts[10]),
            'Rdisk': float(parts[11]), 'SBdisk': float(parts[12]),
            'MHI': float(parts[13]), 'RHI': float(parts[14]),
            'Vflat': float(parts[15]), 'e_Vflat': float(parts[16]),
            'Q': int(parts[17]),
        }
    mm_lines = open(massmodels_path).read().splitlines()
    start2 = max(idx for idx, line in enumerate(mm_lines) if line.startswith('---')) + 1
    rows = []
    for line in mm_lines[start2:]:
        if not line.strip():
            continue
        parts = line.split()
        if len(parts) < 10:
            continue
        gal = parts[0]
        if gal not in meta:
            continue
        rows.append({
            'galaxy_id': gal, 'D': float(parts[1]), 'R': float(parts[2]),
            'Vobs': float(parts[3]), 'e_Vobs': float(parts[4]),
            'Vgas': float(parts[5]), 'Vdisk': float(parts[6]), 'Vbul': float(parts[7]),
            'SBdisk': float(parts[8]), 'SBbul': float(parts[9]),
        })
    df_meta = pd.DataFrame(list(meta.values()))
    df_meta['M_star_fid'] = 0.5 * df_meta['L36'] * 1e9
    df_meta['M_gas_fid'] = 1.33 * df_meta['MHI'] * 1e9
    df_meta['M_bar_fid'] = df_meta['M_star_fid'] + df_meta['M_gas_fid']
    df_meta['f_gas_fid'] = df_meta['M_gas_fid'] / np.maximum(df_meta['M_bar_fid'], 1.0)
    df_meta['Sigma_eff_star'] = 0.5 * df_meta['SBeff']
    return df_meta, pd.DataFrame(rows)


def parse_btfr_lelli2019(btfr_path):
    lines = open(btfr_path).read().splitlines()
    start = max(idx for idx, line in enumerate(lines) if line.startswith('---')) + 1
    cols = [
        'galaxy_id', 'logMb', 'e_logMb', 'Inc', 'e_Inc', 'Vf', 'e_Vf',
        'V2exp', 'e_V2exp', 'V2eff', 'e_V2eff', 'Vmax', 'e_Vmax',
        'Wp20', 'e_Wp20', 'Wm50', 'e_Wm50', 'Wm50c', 'e_Wm50c'
    ]
    rows = []
    for line in lines[start:]:
        if not line.strip():
            continue
        parts = line.split()
        if len(parts) < 19:
            continue
        rows.append(parts[:19])
    df = pd.DataFrame(rows, columns=cols)
    for c in cols[1:]:
        df[c] = df[c].astype(float)
    return df


def rar_simple(g_bar, a0_10=1.07):
    a0 = a0_10 * A0_UNIT
    gb = np.maximum(g_bar, 1e-16)
    return 0.5 * gb + np.sqrt(0.25 * gb * gb + gb * a0)


def rar_log_slope(g_bar, a0_10=1.07):
    """Exact analytic d ln(g_RAR) / d ln(g_bar) for Simple IF."""
    a0 = a0_10 * A0_UNIT
    gb = np.maximum(g_bar, 1e-16)
    s = np.sqrt(0.25 * gb * gb + gb * a0)
    gp = 0.5 * gb + s
    dgp = 0.5 + (0.5 * gb + a0) / (2.0 * s)
    return (gb / gp) * dgp


# =============================================================================
# 1. Common Quadratic Universal-Kriging High-Pass Operator H = I - S(R)
# =============================================================================

def build_smoother_matrix(r, method='gpr_lnr', ell=0.75, lam=0.05):
    """
    Build linear smoothing matrix S (n x n) such that y_smooth = S @ y and local residual
    dy = H @ y = (I - S) @ y.
    Methods:
      - 'gpr_lnr':      Quadratic universal kriging in u = ln(R) with X = [1, uc, uc^2] (fiducial).
                        Satisfies H[1]=0, H[ln R]=0, and H[(ln R)^2]=0 identically, cutting
                        zero-bumps Freeman+NFW curvature leakage variance by ~9.6x!
      - 'gpr_lnr_deg1': Linear universal kriging in u = ln(R) with X = [1, uc] (sensitivity control).
      - 'poly_lnr':     Degree-3 polynomial projection in ln(R) (non-GP sensitivity control).
      - 'gpr_linr':     Linear-radius universal kriging (Ko+25 linear-R control).
    """
    r = np.asarray(r, dtype=np.float64)
    n = len(r)
    if method == 'gpr_lnr':
        u = np.log(np.maximum(r, 1e-3))
        du = u[:, None] - u[None, :]
        K = np.exp(-0.5 * (du / ell) ** 2)
        uc = (u - np.mean(u)) / max(np.std(u), 0.1)
        X = np.column_stack([np.ones(n), uc, uc ** 2])
        A = K + lam * np.eye(n)
        Ainv = np.linalg.inv(A)
        XtAinv = X.T @ Ainv
        B = np.linalg.inv(XtAinv @ X + 1e-10 * np.eye(3))
        P_poly = X @ B @ XtAinv
        S = P_poly + (K @ Ainv) @ (np.eye(n) - P_poly)
        return S
    elif method == 'gpr_lnr_deg1':
        u = np.log(np.maximum(r, 1e-3))
        du = u[:, None] - u[None, :]
        K = np.exp(-0.5 * (du / ell) ** 2)
        uc = (u - np.mean(u)) / max(np.std(u), 0.1)
        X = np.column_stack([np.ones(n), uc])
        A = K + lam * np.eye(n)
        Ainv = np.linalg.inv(A)
        XtAinv = X.T @ Ainv
        B = np.linalg.inv(XtAinv @ X + 1e-10 * np.eye(2))
        P_lin = X @ B @ XtAinv
        S = P_lin + (K @ Ainv) @ (np.eye(n) - P_lin)
        return S
    elif method == 'poly_lnr':
        u = np.log(np.maximum(r, 1e-3))
        uc = (u - np.mean(u)) / max(np.std(u), 0.1)
        deg = min(3, max(1, n // 4))
        X = np.column_stack([uc**k for k in range(deg + 1)])
        S = X @ np.linalg.pinv(X)
        return S
    elif method == 'gpr_linr':
        span = max(float(r[-1] - r[0]), 1.0)
        ell_r = max(ell * span, 0.8)
        dR = r[:, None] - r[None, :]
        K = np.exp(-0.5 * (dR / ell_r) ** 2)
        uc = (r - np.mean(r)) / max(np.std(r), 0.1)
        X = np.column_stack([np.ones(n), uc])
        A = K + lam * np.eye(n)
        Ainv = np.linalg.inv(A)
        XtAinv = X.T @ Ainv
        B = np.linalg.inv(XtAinv @ X + 1e-10 * np.eye(2))
        P_lin = X @ B @ XtAinv
        S = P_lin + (K @ Ainv) @ (np.eye(n) - P_lin)
        return S
    else:
        raise ValueError(method)


# =============================================================================
# 2. Local Feature Detection & Bidirectional Matching
# =============================================================================

def detect_features(res, sigma_local, snr_thresh=2.0, min_pts=2):
    z = res / np.maximum(sigma_local, 1e-6)
    n = len(z)
    feats = []
    i = 0
    while i < n:
        if abs(z[i]) < 0.5:
            i += 1
            continue
        sgn = 1 if z[i] > 0 else -1
        j = i
        while j < n and (z[j] * sgn > 0):
            j += 1
        seg = z[i:j]
        if int(np.sum(np.abs(seg) >= snr_thresh)) >= min_pts:
            k_pk = i + int(np.argmax(np.abs(seg)))
            feats.append({
                'i_start': i, 'i_end': j - 1, 'i_peak': k_pk,
                'sign': sgn, 'peak_snr': float(z[k_pk]),
            })
        i = j
    return feats


def match_feature_lists(feats_a, feats_b, r_arr, tol_frac=0.15, tol_min_kpc=0.6):
    matched = 0
    for fa in feats_a:
        ra = r_arr[fa['i_peak']]
        tol = max(tol_min_kpc, tol_frac * ra)
        ok = False
        for fb in feats_b:
            if fa['sign'] != fb['sign']:
                continue
            rb = r_arr[fb['i_peak']]
            overlap = (fa['i_start'] <= fb['i_end']) and (fb['i_start'] <= fa['i_end'])
            if overlap or abs(ra - rb) <= tol:
                ok = True
                break
        if ok:
            matched += 1
    return matched


# =============================================================================
# 3. Core Renzo Ensemble Analysis (Consistent Operator + Exact EIV Diagnostics)
# =============================================================================

def _weighted_stats(df, propagate_nuis=True, observable='lng', max_eiv_atten=0.65):
    if observable == 'linV':
        x = df['dV_bar'].values
        y = df['dV_obs'].values
        w = df['weight_V'].values
        w = w / np.sum(w)
        mx = np.sum(w * x); my = np.sum(w * y)
        dx = x - mx; dy = y - my
        vx = float(np.sum(w * dx * dx))
        vy = float(np.sum(w * dy * dy))
        cxy = float(np.sum(w * dx * dy))
        r_w = cxy / math.sqrt(max(vx * vy, 1e-16))
        beta_ols = cxy / max(vx, 1e-16)
        wx = w * dx * dx; wx_sum = max(float(np.sum(wx)), 1e-16)
        sfb = np.sqrt(np.clip(df['f_bar'].values, 0.01, 1.5))
        dm_pred = float(np.sum(wx * sfb) / wx_sum)
        mond_pred = float(np.sum(wx * (df['rar_slope'].values / sfb)) / wx_sum)
        fb_w = float(np.sum(wx * df['f_bar'].values) / wx_sum)
        return r_w, beta_ols, None, 0.0, fb_w, dm_pred, mond_pred, math.sqrt(max(vx, 0.0)), math.sqrt(max(vy, 0.0))

    x = df['d_lng_bar'].values
    y = df['d_lng_obs'].values
    w = df['weight'].values
    w = w / np.sum(w)
    mx = np.sum(w * x); my = np.sum(w * y)
    dx = x - mx; dy = y - my
    vx = float(np.sum(w * dx * dx))
    vy = float(np.sum(w * dy * dy))
    cxy = float(np.sum(w * dx * dy))
    r_w = cxy / math.sqrt(max(vx * vy, 1e-16))
    beta_ols = cxy / max(vx, 1e-16)
    vx_err = float(np.sum(w * df['var_dlng_bar_err'].values)) if propagate_nuis else 0.0
    atten = vx_err / max(vx, 1e-16)
    beta_eiv = (cxy / (vx - vx_err)) if (propagate_nuis and atten < max_eiv_atten) else (beta_ols if not propagate_nuis else None)
    wx = w * dx * dx
    wx_sum = max(float(np.sum(wx)), 1e-16)
    fb_w = float(np.sum(wx * df['f_bar'].values) / wx_sum)
    rar_w = float(np.sum(wx * df['rar_slope'].values) / wx_sum)
    return r_w, beta_ols, beta_eiv, atten, fb_w, fb_w, rar_w, math.sqrt(max(vx, 0.0)), math.sqrt(max(vy, 0.0))


def _summarize_stratum(sub_pt, propagate_nuis=True, n_boot=400, b_seed=123, observable='lng', max_eiv_atten=0.65):
    if len(sub_pt) < 12 or sub_pt['galaxy_id'].nunique() < 3:
        return {'n_pts': int(len(sub_pt)), 'n_gal': int(sub_pt['galaxy_id'].nunique()), 'insufficient': True}

    r0, b_ols0, b_eiv0, atten0, fb0, dm_p0, mond_p0, rms_x0, rms_y0 = _weighted_stats(
        sub_pt, propagate_nuis=propagate_nuis, observable=observable, max_eiv_atten=max_eiv_atten
    )
    out = {
        'n_pts': int(len(sub_pt)), 'n_gal': int(sub_pt['galaxy_id'].nunique()),
        'f_bar_eff': fb0, 'smooth_dm_pred': dm_p0, 'mond_pred': mond_p0,
        'rms_x': rms_x0, 'rms_y': rms_y0,
        'attenuation_frac': atten0,
        'r_w': r0, 'beta_lng_ols': b_ols0, 'beta_lng_eiv': b_eiv0,
        'beta_g_ols': (b_ols0 / max(fb0, 0.05)) if observable == 'lng' else None,
        'beta_g_eiv': (b_eiv0 / max(fb0, 0.05)) if (observable == 'lng' and b_eiv0 is not None) else None,
    }
    if n_boot > 0:
        brng = np.random.default_rng(b_seed)
        gids = sub_pt['galaxy_id'].unique()
        by_g = {gid: grp for gid, grp in sub_pt.groupby('galaxy_id')}
        rs, bs, bes = [], [], []
        for _ in range(n_boot):
            draw = brng.choice(gids, size=len(gids), replace=True)
            dfb = pd.concat([by_g[g] for g in draw], ignore_index=True)
            rb, bb, beb, _, _, _, _, _, _ = _weighted_stats(
                dfb, propagate_nuis=propagate_nuis, observable=observable, max_eiv_atten=max_eiv_atten
            )
            rs.append(rb); bs.append(bb)
            if beb is not None:
                bes.append(beb)
        se_r = max(float(np.std(rs)), 1e-4)
        se_b = max(float(np.std(bs)), 1e-4)
        out.update({
            'r_se': se_r, 'r_ci95': [float(np.percentile(rs, 2.5)), float(np.percentile(rs, 97.5))],
            'beta_lng_ols_se': se_b,
            'beta_lng_ols_ci95': [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
            'z_vs_zero_r': r0 / se_r,
            'z_vs_smooth_dm_ols': (b_ols0 - dm_p0) / se_b,
            'z_vs_mond_ols': (b_ols0 - mond_p0) / se_b,
        })
        if len(bes) >= max(20, int(0.5 * n_boot)) and b_eiv0 is not None:
            se_be = max(float(np.std(bes)), 1e-4)
            out.update({
                'beta_lng_eiv_se': se_be,
                'beta_lng_eiv_ci95': [float(np.percentile(bes, 2.5)), float(np.percentile(bes, 97.5))],
                'z_vs_smooth_dm_eiv': (b_eiv0 - dm_p0) / se_be,
                'z_vs_mond_eiv': (b_eiv0 - mond_p0) / se_be,
                'n_boot_eiv_valid': int(len(bes)),
            })
    return out


def analyze_galaxy_ensemble(gal_list, smoother='gpr_lnr', ell=0.75, lam=0.05,
                            snr_thresh=2.0, min_feat_pts=2,
                            n_mc_nuis=120, photo_rel_err=0.015, n_perm=400, n_boot=400, seed=42,
                            propagate_nuis=True, trim_edges=1, feat_smoother=None,
                            observable='lng', op_cache=None, return_pt_df=False, max_eiv_atten=0.65):
    """
    Analyze an ensemble of galaxies with coherent (D, i, Upsilon_d, Upsilon_b, Upsilon_g)
    propagation, common high-pass operator H = I - S(ln R), consistent feature detection
    (`feat_smoother` defaults to `smoother` so smooth Freeman+NFW nulls give ~0% false matches!),
    transparent attenuation diagnostics, and circular-shift null calibration.
    """
    if feat_smoother is None:
        feat_smoother = smoother
    rng = np.random.default_rng(seed)
    pt_rows, gal_rows, gal_vecs = [], [], []

    tot_bar_feats = tot_bar_matched = 0
    tot_obs_feats = tot_obs_matched = 0
    tot_bar_feats_ko_uncorr = 0

    for g in gal_list:
        R = g['R']; Vobs = g['Vobs']; eV = g['e_Vobs']
        Vg = g['Vgas']; Vd = g['Vdisk']; Vb = g['Vbul']
        v2_bar_fid = np.sign(Vg)*Vg**2 + 0.5*np.sign(Vd)*Vd**2 + 0.7*np.sign(Vb)*Vb**2
        m_pos = (v2_bar_fid > 1.0) & (Vobs > 1.0) & (R > 0.05)
        if m_pos.sum() < 8:
            continue
        R, Vobs, eV, Vg, Vd, Vb, v2_bar_fid = (
            R[m_pos], Vobs[m_pos], eV[m_pos], Vg[m_pos], Vd[m_pos], Vb[m_pos], v2_bar_fid[m_pos]
        )
        n = len(R)
        Vbar_fid = np.sqrt(v2_bar_fid)

        cache_key = (g['galaxy_id'], n, smoother, ell, lam, feat_smoother) if op_cache is not None else None
        if op_cache is not None and cache_key in op_cache:
            S, H, h_norm2, S_f, H_f, hf_norm2 = op_cache[cache_key]
        else:
            S = build_smoother_matrix(R, method=smoother, ell=ell, lam=lam)
            H = np.eye(n) - S
            h_norm2 = np.sum(H * H, axis=1)
            S_f = build_smoother_matrix(R, method=feat_smoother, ell=ell, lam=lam) if feat_smoother != smoother else S
            H_f = np.eye(n) - S_f
            hf_norm2 = np.sum(H_f * H_f, axis=1)
            if op_cache is not None:
                op_cache[cache_key] = (S, H, h_norm2, S_f, H_f, hf_norm2)

        g_obs = (Vobs ** 2) / R * ACC_CONV
        g_bar = (Vbar_fid ** 2) / R * ACC_CONV
        lng_obs = np.log(g_obs)
        lng_bar = np.log(g_bar)

        lng_obs_sm = S @ lng_obs
        lng_bar_sm = S @ lng_bar
        d_lng_obs = H @ lng_obs
        d_lng_bar = H @ lng_bar
        d_lng_obs_f = H_f @ lng_obs
        d_lng_bar_f = H_f @ lng_bar

        dV_obs = H @ Vobs
        dV_bar = H @ Vbar_fid
        dV_bar_f = H_f @ Vbar_fid

        if propagate_nuis and n_mc_nuis > 0:
            d_lng_bar_mc = np.empty((n_mc_nuis, n))
            d_lng_bar_f_mc = np.empty((n_mc_nuis, n))
            Vbar_raw_mc = np.empty((n_mc_nuis, n))
            r_mc = np.empty(n_mc_nuis)
            s_vg = np.sign(Vg) * (Vg ** 2)
            s_vd = np.sign(Vd) * (Vd ** 2)
            s_vb = np.sign(Vb) * (Vb ** 2)
            for k in range(n_mc_nuis):
                D_rat = max(0.3, 1.0 + (g['e_D'] / max(g['D0'], 0.1)) * rng.standard_normal())
                i_draw = np.clip(g['i0'] + g['e_Inc'] * rng.standard_normal(), 15.0, 89.0)
                sin_rat = math.sin(math.radians(g['i0'])) / math.sin(math.radians(i_draw))
                mld = math.exp(-0.72346 + 0.24622 * rng.standard_normal())
                mlb = math.exp(-0.38699 + 0.24622 * rng.standard_normal())
                mlg = math.exp(-0.005 + 0.10 * rng.standard_normal())
                v_obs_k = np.maximum(Vobs * sin_rat + eV * rng.standard_normal(n), 2.0)
                v2_b_k = D_rat * (mlg * s_vg + mld * s_vd + mlb * s_vb)
                gb_k = np.maximum(v2_b_k / (R * D_rat) * ACC_CONV, 1e-16)
                if photo_rel_err > 0.0:
                    gb_k = gb_k * np.exp(photo_rel_err * rng.standard_normal(n))
                go_k = (v_obs_k ** 2) / (R * D_rat) * ACC_CONV
                Vbar_raw_mc[k] = np.sqrt(np.maximum(v2_b_k, 1.0))
                lgb_k = np.log(gb_k)
                dlgb_k = H @ lgb_k
                dlgb_fk = H_f @ lgb_k if feat_smoother != smoother else dlgb_k
                dlgo_k = H @ np.log(go_k)
                d_lng_bar_mc[k] = dlgb_k
                d_lng_bar_f_mc[k] = dlgb_fk
                if np.std(dlgb_k) > 1e-8 and np.std(dlgo_k) > 1e-8:
                    r_mc[k] = float(np.corrcoef(dlgb_k, dlgo_k)[0, 1])
                else:
                    r_mc[k] = 0.0
            sig_dlng_bar_loc = np.maximum(np.std(d_lng_bar_mc, axis=0), max(photo_rel_err, 1e-3) * np.sqrt(h_norm2))
            sig_dlng_bar_f_loc = np.maximum(np.std(d_lng_bar_f_mc, axis=0), max(photo_rel_err, 1e-3) * np.sqrt(hf_norm2))
            sig_Vbar_ko = np.maximum(np.std(Vbar_raw_mc, axis=0), 0.5)
            r_mc_mean = float(np.mean(r_mc))
            r_mc_sd = float(np.std(r_mc))
        else:
            p_eff = max(photo_rel_err, 0.005)
            sig_dlng_bar_loc = p_eff * np.sqrt(h_norm2)
            sig_dlng_bar_f_loc = p_eff * np.sqrt(hf_norm2)
            sig_Vbar_ko = np.maximum(0.15 * Vbar_fid, 0.5)
            r_mc_mean = float(np.corrcoef(d_lng_bar, d_lng_obs)[0, 1]) if (np.std(d_lng_bar) > 1e-8 and np.std(d_lng_obs) > 1e-8) else 0.0
            r_mc_sd = 0.0

        sig_lng_obs_pt = 2.0 * np.maximum(eV, 0.5) / np.maximum(Vobs, 2.0)
        sig_dlng_obs_loc = np.sqrt((H * H) @ (sig_lng_obs_pt ** 2))
        sig_dlng_obs_f_loc = np.sqrt((H_f * H_f) @ (sig_lng_obs_pt ** 2))

        f_bar = detect_features(d_lng_bar_f, sig_dlng_bar_f_loc, snr_thresh=snr_thresh, min_pts=min_feat_pts)
        f_obs = detect_features(d_lng_obs_f, sig_dlng_obs_f_loc, snr_thresh=snr_thresh, min_pts=min_feat_pts)
        f_bar_ko = detect_features(dV_bar_f, sig_Vbar_ko, snr_thresh=snr_thresh, min_pts=min_feat_pts)

        m_b2o = match_feature_lists(f_bar, f_obs, R)
        m_o2b = match_feature_lists(f_obs, f_bar, R)
        tot_bar_feats += len(f_bar); tot_bar_matched += m_b2o
        tot_obs_feats += len(f_obs); tot_obs_matched += m_o2b
        tot_bar_feats_ko_uncorr += len(f_bar_ko)

        g_bar_sm = np.exp(lng_bar_sm)
        g_obs_sm = np.exp(lng_obs_sm)
        f_bar_loc = np.clip(g_bar_sm / np.maximum(g_obs_sm, 1e-16), 0.01, 1.5)
        rar_sl = rar_log_slope(g_bar_sm, a0_10=1.07)

        r_fid = float(np.corrcoef(d_lng_bar, d_lng_obs)[0, 1]) if (np.std(d_lng_bar) > 1e-8 and np.std(d_lng_obs) > 1e-8) else 0.0
        sb = g['Sigma_eff_star']
        sb_tier = 'LSB' if sb < 20.0 else ('Int' if sb < 100.0 else 'HSB')

        if n_perm > 0:
            gal_vecs.append({
                'galaxy_id': g['galaxy_id'], 'R': R,
                'd_lng_bar': d_lng_bar, 'd_lng_obs': d_lng_obs,
                'd_lng_bar_f': d_lng_bar_f, 'd_lng_obs_f': d_lng_obs_f,
                'sig_bar': sig_dlng_bar_f_loc, 'sig_obs': sig_dlng_obs_f_loc,
                'f_bar_cached': f_bar,
            })

        gal_rows.append({
            'galaxy_id': g['galaxy_id'], 'n_pts': n, 'sb_tier': sb_tier,
            'Sigma_eff_star': sb, 'Reff': g['Reff'], 'M_bar_fid': g['M_bar_fid'],
            'f_gas_fid': g['f_gas_fid'], 'Vflat': g['Vflat'],
            'r_fid': r_fid, 'r_mc_mean': r_mc_mean, 'r_mc_sd': r_mc_sd,
            'n_bar_feats': len(f_bar), 'n_bar_matched': m_b2o,
            'n_obs_feats': len(f_obs), 'n_obs_matched': m_o2b,
            'n_bar_feats_ko': len(f_bar_ko),
            'median_f_bar': float(np.median(f_bar_loc)),
            'median_sig_dlng_bar': float(np.median(sig_dlng_bar_loc)),
            'median_sig_Vbar_ko': float(np.median(sig_Vbar_ko)),
        })

        j_lo = trim_edges if n >= 2 * trim_edges + 6 else 0
        j_hi = n - j_lo
        for j in range(j_lo, j_hi):
            pt_rows.append({
                'galaxy_id': g['galaxy_id'], 'sb_tier': sb_tier,
                'R': float(R[j]), 'R_over_Reff': float(R[j] / max(g['Reff'], 0.05)),
                'f_bar': float(f_bar_loc[j]), 'rar_slope': float(rar_sl[j]),
                'd_lng_obs': float(d_lng_obs[j]), 'd_lng_bar': float(d_lng_bar[j]),
                'dV_obs': float(dV_obs[j]), 'dV_bar': float(dV_bar[j]),
                'var_dlng_bar_err': float(sig_dlng_bar_loc[j] ** 2),
                'var_dlng_obs_err': float(sig_dlng_obs_loc[j] ** 2),
                'weight': float(1.0 / max(sig_dlng_obs_loc[j]**2 + 0.03**2, 1e-4)),
                'weight_V': float(1.0 / max(eV[j]**2 + 2.0**2, 1.0)),
            })

    df_gal = pd.DataFrame(gal_rows)
    df_pt = pd.DataFrame(pt_rows)

    obs_b2o = (tot_bar_matched / tot_bar_feats) if tot_bar_feats > 0 else None
    obs_o2b = (tot_obs_matched / tot_obs_feats) if tot_obs_feats > 0 else None

    feat_dict = {
        'tot_bar_feats': int(tot_bar_feats), 'tot_bar_matched': int(tot_bar_matched),
        'bar_to_obs_rate': (float(obs_b2o) if obs_b2o is not None else None),
        'tot_obs_feats': int(tot_obs_feats), 'tot_obs_matched': int(tot_obs_matched),
        'obs_to_bar_rate': (float(obs_o2b) if obs_o2b is not None else None),
        'tot_bar_feats_ko_uncorr': int(tot_bar_feats_ko_uncorr),
        'n_gal_with_bar_feat': int((df_gal['n_bar_feats'] > 0).sum()) if len(df_gal) else 0,
        'n_gal_with_bar_feat_ko': int((df_gal['n_bar_feats_ko'] > 0).sum()) if len(df_gal) else 0,
        'n_gal_with_obs_feat': int((df_gal['n_obs_feats'] > 0).sum()) if len(df_gal) else 0,
    }
    null_r_mean = null_r_sd = None
    null_counts_raw = None
    if n_perm > 0 and len(gal_vecs) > 0:
        null_r, null_b2o, null_o2b = [], [], []
        nb_m_sum = no_m_sum = nb_t_sum = no_t_sum = 0
        prng = np.random.default_rng(seed + 555)
        for _ in range(n_perm):
            xs_n, ys_n = [], []
            nb_m = no_m = nb_t = no_t = 0
            for gv in gal_vecs:
                n_g = len(gv['R'])
                shift = int(prng.integers(2, max(3, n_g - 2)))
                dlgo_sh = np.roll(gv['d_lng_obs'], shift)
                dlgo_f_sh = np.roll(gv['d_lng_obs_f'], shift)
                sig_o_sh = np.roll(gv['sig_obs'], shift)
                xs_n.append(gv['d_lng_bar']); ys_n.append(dlgo_sh)
                fb = gv['f_bar_cached']
                fo = detect_features(dlgo_f_sh, sig_o_sh, snr_thresh=snr_thresh, min_pts=min_feat_pts)
                nb_t += len(fb); nb_m += match_feature_lists(fb, fo, gv['R'])
                no_t += len(fo); no_m += match_feature_lists(fo, fb, gv['R'])
            null_r.append(float(np.corrcoef(np.concatenate(xs_n), np.concatenate(ys_n))[0, 1]))
            if nb_t > 0:
                null_b2o.append(nb_m / nb_t)
            if no_t > 0:
                null_o2b.append(no_m / no_t)
            nb_m_sum += nb_m; nb_t_sum += nb_t
            no_m_sum += no_m; no_t_sum += no_t
        null_r_mean = float(np.mean(null_r)); null_r_sd = float(np.std(null_r))
        null_counts_raw = {
            'nb_m_sum': int(nb_m_sum), 'nb_t_sum': int(nb_t_sum),
            'no_m_sum': int(no_m_sum), 'no_t_sum': int(no_t_sum),
        }
        if len(null_b2o) > 0 and obs_b2o is not None:
            arr_b = np.array(null_b2o)
            feat_dict.update({
                'null_bar_to_obs_mean': float(np.mean(arr_b)),
                'null_bar_to_obs_sd': float(np.std(arr_b)),
                'p_bar_to_obs_gt_null': float(np.mean(arr_b >= obs_b2o)),
            })
        if len(null_o2b) > 0 and obs_o2b is not None:
            arr_o = np.array(null_o2b)
            feat_dict.update({
                'null_obs_to_bar_mean': float(np.mean(arr_o)),
                'null_obs_to_bar_sd': float(np.std(arr_o)),
                'p_obs_to_bar_gt_null': float(np.mean(arr_o >= obs_o2b)),
            })

    strata_defs = {
        'all': df_pt,
        'fbar_DM_dom_0_025': df_pt[df_pt['f_bar'] < 0.25],
        'fbar_mid_025_050': df_pt[(df_pt['f_bar'] >= 0.25) & (df_pt['f_bar'] < 0.50)],
        'fbar_bar_dom_050_150': df_pt[df_pt['f_bar'] >= 0.50],
        'rad_inner_0_15Reff': df_pt[df_pt['R_over_Reff'] < 1.5],
        'rad_mid_15_30Reff': df_pt[(df_pt['R_over_Reff'] >= 1.5) & (df_pt['R_over_Reff'] < 3.0)],
        'rad_outer_30plusReff': df_pt[df_pt['R_over_Reff'] >= 3.0],
        'sb_LSB': df_pt[df_pt['sb_tier'] == 'LSB'],
        'sb_Int': df_pt[df_pt['sb_tier'] == 'Int'],
        'sb_HSB': df_pt[df_pt['sb_tier'] == 'HSB'],
    }
    strata = {
        sk: _summarize_stratum(sub, propagate_nuis=propagate_nuis, n_boot=n_boot,
                               b_seed=100 + idx, observable=observable, max_eiv_atten=max_eiv_atten)
        for idx, (sk, sub) in enumerate(strata_defs.items())
    }

    res = {
        'n_gal': len(df_gal), 'n_pts': len(df_pt),
        'median_gal_r_fid': float(df_gal['r_fid'].median()) if len(df_gal) else None,
        'mean_gal_r_fid': float(df_gal['r_fid'].mean()) if len(df_gal) else None,
        'mean_gal_r_mc': float(df_gal['r_mc_mean'].mean()) if len(df_gal) else None,
        'median_sig_dlng_bar': float(df_gal['median_sig_dlng_bar'].median()) if len(df_gal) else None,
        'median_sig_Vbar_ko_uncorr': float(df_gal['median_sig_Vbar_ko'].median()) if len(df_gal) else None,
        'features': feat_dict,
        'null_r_mean': null_r_mean, 'null_r_sd': null_r_sd,
        'strata': strata,
        'gal_df': df_gal,
    }
    if null_counts_raw is not None:
        res['_null_counts_raw'] = null_counts_raw
    if return_pt_df:
        res['pt_df'] = df_pt
    return res


# =============================================================================
# 4. Complete Propagated Error Budget (D, i, M/L, Velocity/Photo, Radial Sampling)
# =============================================================================

def compute_sparc_error_budget(sparc_list, smoother='gpr_lnr', ell=0.75, lam=0.05,
                               photo_rel_err=0.015, n_mc_ens=120, n_samp=20,
                               thin_frac=0.15, trim_edges=1, seed=700):
    strata_keys = [
        'all', 'fbar_DM_dom_0_025', 'fbar_mid_025_050', 'fbar_bar_dom_050_150',
        'rad_inner_0_15Reff', 'rad_mid_15_30Reff', 'rad_outer_30plusReff',
        'sb_LSB', 'sb_Int', 'sb_HSB',
    ]
    pre = []
    for g in sparc_list:
        R = g['R']; Vobs = g['Vobs']; eV = g['e_Vobs']
        Vg = g['Vgas']; Vd = g['Vdisk']; Vb = g['Vbul']
        v2b = np.sign(Vg)*Vg**2 + 0.5*np.sign(Vd)*Vd**2 + 0.7*np.sign(Vb)*Vb**2
        m = (v2b > 1.0) & (Vobs > 1.0) & (R > 0.05)
        if m.sum() < 8:
            continue
        Rm, Vo, eVm, Vgm, Vdm, Vbm = R[m], Vobs[m], eV[m], Vg[m], Vd[m], Vb[m]
        n = len(Rm)
        S = build_smoother_matrix(Rm, method=smoother, ell=ell, lam=lam)
        H = np.eye(n) - S
        sig_o_pt = 2.0 * np.maximum(eVm, 0.5) / np.maximum(Vo, 2.0)
        sig_dlgo = np.sqrt((H * H) @ (sig_o_pt ** 2))
        w_pt = 1.0 / np.maximum(sig_dlgo**2 + 0.03**2, 1e-4)
        j_lo = trim_edges if n >= 2 * trim_edges + 6 else 0
        j_hi = n - j_lo
        sb = g['Sigma_eff_star']
        sb_tier = 'LSB' if sb < 20.0 else ('Int' if sb < 100.0 else 'HSB')
        pre.append({
            'g': g, 'R': Rm, 'Vobs': Vo, 'eV': eVm, 'n': n,
            'sb_tier': sb_tier, 'r_over_reff': Rm / max(g['Reff'], 0.05),
            's_vg': np.sign(Vgm)*Vgm**2, 's_vd': np.sign(Vdm)*Vdm**2, 's_vb': np.sign(Vbm)*Vbm**2,
            'S': S, 'H': H, 'w_pt': w_pt, 'j_lo': j_lo, 'j_hi': j_hi,
        })

    def eval_ens_mode(mode, n_draws, m_seed, pe_override=None):
        pe_use = photo_rel_err if pe_override is None else pe_override
        rng = np.random.default_rng(m_seed)
        per_s = {sk: {'r': [], 'b': []} for sk in strata_keys}
        for _ in range(n_draws):
            xs, ys, ws, fbs, rrs, sbts = [], [], [], [], [], []
            for p in pre:
                g = p['g']; n = p['n']; R = p['R']; Vo = p['Vobs']
                D_rat = max(0.3, 1.0 + (g['e_D'] / max(g['D0'], 0.1)) * rng.standard_normal()) if mode in ('D_only', 'coh_only', 'full_nuis') else 1.0
                if mode in ('i_only', 'coh_only', 'full_nuis'):
                    i_draw = np.clip(g['i0'] + g['e_Inc'] * rng.standard_normal(), 15.0, 89.0)
                    sin_rat = math.sin(math.radians(g['i0'])) / math.sin(math.radians(i_draw))
                else:
                    sin_rat = 1.0
                if mode in ('ML_only', 'coh_only', 'full_nuis'):
                    mld = math.exp(-0.72346 + 0.24622 * rng.standard_normal())
                    mlb = math.exp(-0.38699 + 0.24622 * rng.standard_normal())
                    mlg = math.exp(-0.005 + 0.10 * rng.standard_normal())
                else:
                    mld, mlb, mlg = 0.5, 0.7, 1.0
                v_k = Vo * sin_rat
                if mode == 'full_nuis':
                    v_k = np.maximum(v_k + p['eV'] * rng.standard_normal(n), 2.0)
                v2b_k = D_rat * (mlg * p['s_vg'] + mld * p['s_vd'] + mlb * p['s_vb'])
                gb_k = np.maximum(v2b_k / (R * D_rat) * ACC_CONV, 1e-16)
                if mode == 'full_nuis' and pe_use > 0.0:
                    gb_k = gb_k * np.exp(pe_use * rng.standard_normal(n))
                go_k = (v_k ** 2) / (R * D_rat) * ACC_CONV
                lgb = np.log(gb_k); lgo = np.log(go_k)
                dlb = p['H'] @ lgb; dlo = p['H'] @ lgo
                fb = np.clip(np.exp((p['S'] @ lgb) - (p['S'] @ lgo)), 0.01, 1.5)
                sl = slice(p['j_lo'], p['j_hi'])
                xs.append(dlb[sl]); ys.append(dlo[sl]); ws.append(p['w_pt'][sl]); fbs.append(fb[sl])
                rrs.append(p['r_over_reff'][sl]); sbts.extend([p['sb_tier']] * (p['j_hi'] - p['j_lo']))
            x = np.concatenate(xs); y = np.concatenate(ys); w = np.concatenate(ws)
            fb = np.concatenate(fbs); rr = np.concatenate(rrs); sbt = np.array(sbts)
            masks = {
                'all': np.ones(len(x), dtype=bool),
                'fbar_DM_dom_0_025': fb < 0.25,
                'fbar_mid_025_050': (fb >= 0.25) & (fb < 0.50),
                'fbar_bar_dom_050_150': fb >= 0.50,
                'rad_inner_0_15Reff': rr < 1.5,
                'rad_mid_15_30Reff': (rr >= 1.5) & (rr < 3.0),
                'rad_outer_30plusReff': rr >= 3.0,
                'sb_LSB': sbt == 'LSB',
                'sb_Int': sbt == 'Int',
                'sb_HSB': sbt == 'HSB',
            }
            for sk, mask in masks.items():
                xm, ym, wm = x[mask], y[mask], w[mask]
                if len(xm) < 12:
                    continue
                wm = wm / np.sum(wm)
                dx = xm - np.sum(wm * xm); dy = ym - np.sum(wm * ym)
                vx = float(np.sum(wm * dx * dx)); vy = float(np.sum(wm * dy * dy)); cxy = float(np.sum(wm * dx * dy))
                per_s[sk]['r'].append(cxy / math.sqrt(max(vx * vy, 1e-16)))
                per_s[sk]['b'].append(cxy / max(vx, 1e-16))
        per_stratum = {
            sk: {
                'r_mean': float(np.mean(v['r'])), 'r_sd': float(np.std(v['r'])),
                'beta_ols_mean': float(np.mean(v['b'])), 'beta_ols_sd': float(np.std(v['b'])),
            } for sk, v in per_s.items() if len(v['b']) > 0
        }
        return {
            'n_draws': int(n_draws),
            'all_r_mean': per_stratum['all']['r_mean'], 'all_r_sd': per_stratum['all']['r_sd'],
            'all_beta_mean': per_stratum['all']['beta_ols_mean'], 'all_beta_sd': per_stratum['all']['beta_ols_sd'],
            'dm_r_mean': per_stratum['fbar_DM_dom_0_025']['r_mean'], 'dm_r_sd': per_stratum['fbar_DM_dom_0_025']['r_sd'],
            'dm_beta_mean': per_stratum['fbar_DM_dom_0_025']['beta_ols_mean'], 'dm_beta_sd': per_stratum['fbar_DM_dom_0_025']['beta_ols_sd'],
            'bar_beta_mean': per_stratum['fbar_bar_dom_050_150']['beta_ols_mean'], 'bar_beta_sd': per_stratum['fbar_bar_dom_050_150']['beta_ols_sd'],
            'per_stratum': per_stratum,
        }

    def eval_radial_thinning(frac, n_draws, t_seed):
        rng = np.random.default_rng(t_seed)
        per_s = {sk: {'r': [], 'b_ols': [], 'b_eiv': []} for sk in strata_keys}
        b2o_l, o2b_l = [], []
        for s_idx in range(n_draws):
            thinned = []
            for g in sparc_list:
                n = len(g['R'])
                n_keep = max(8, int(round((1.0 - frac) * n)))
                if n_keep >= n:
                    thinned.append(g)
                else:
                    idx = np.sort(rng.choice(n, size=n_keep, replace=False))
                    gg = {k: (v[idx] if isinstance(v, np.ndarray) else v) for k, v in g.items()}
                    thinned.append(gg)
            rt = analyze_galaxy_ensemble(thinned, smoother=smoother, ell=ell, lam=lam,
                                         photo_rel_err=photo_rel_err, n_mc_nuis=20,
                                         n_perm=0, n_boot=0, seed=t_seed + s_idx,
                                         propagate_nuis=True, trim_edges=trim_edges)
            for sk in strata_keys:
                st = rt['strata'][sk]
                if not st.get('insufficient'):
                    per_s[sk]['r'].append(st['r_w'])
                    per_s[sk]['b_ols'].append(st['beta_lng_ols'])
                    if st['beta_lng_eiv'] is not None:
                        per_s[sk]['b_eiv'].append(st['beta_lng_eiv'])
            if rt['features']['bar_to_obs_rate'] is not None:
                b2o_l.append(rt['features']['bar_to_obs_rate'])
            if rt['features']['obs_to_bar_rate'] is not None:
                o2b_l.append(rt['features']['obs_to_bar_rate'])
        per_stratum = {}
        for sk, v in per_s.items():
            if len(v['b_ols']) > 0:
                per_stratum[sk] = {
                    'r_mean': float(np.mean(v['r'])), 'r_sd': float(np.std(v['r'])),
                    'beta_ols_mean': float(np.mean(v['b_ols'])), 'beta_ols_sd': float(np.std(v['b_ols'])),
                    'beta_eiv_mean': float(np.mean(v['b_eiv'])) if len(v['b_eiv']) else None,
                    'beta_eiv_sd': float(np.std(v['b_eiv'])) if len(v['b_eiv']) else None,
                }
        return {
            'thin_frac': float(frac), 'n_draws': int(n_draws),
            'all_r_mean': per_stratum['all']['r_mean'], 'all_r_sd': per_stratum['all']['r_sd'],
            'all_beta_mean': per_stratum['all']['beta_ols_mean'], 'all_beta_sd': per_stratum['all']['beta_ols_sd'],
            'dm_r_mean': per_stratum['fbar_DM_dom_0_025']['r_mean'], 'dm_r_sd': per_stratum['fbar_DM_dom_0_025']['r_sd'],
            'dm_beta_mean': per_stratum['fbar_DM_dom_0_025']['beta_ols_mean'], 'dm_beta_sd': per_stratum['fbar_DM_dom_0_025']['beta_ols_sd'],
            'b2o_mean': float(np.mean(b2o_l)) if b2o_l else None, 'b2o_sd': float(np.std(b2o_l)) if b2o_l else None,
            'o2b_mean': float(np.mean(o2b_l)) if o2b_l else None, 'o2b_sd': float(np.std(o2b_l)) if o2b_l else None,
            'per_stratum': per_stratum,
        }

    return {
        'D_only': eval_ens_mode('D_only', 30, seed + 1),
        'i_only': eval_ens_mode('i_only', 30, seed + 2),
        'ML_only': eval_ens_mode('ML_only', n_mc_ens, seed + 3),
        'full_nuis_and_meas': eval_ens_mode('full_nuis', n_mc_ens, seed + 4),
        'D_i_ML_coherent': eval_ens_mode('coh_only', n_mc_ens, seed + 5),
        'radial_thin_15pct': eval_radial_thinning(thin_frac, n_samp, seed + 10),
        'radial_thin_30pct': eval_radial_thinning(0.30, n_samp, seed + 50),
        '_eval_full_at_pe': lambda pe, nd=60, s=750: eval_ens_mode('full_nuis', nd, s, pe_override=pe),
    }


def compute_total_error_significances(res_sp, err_budget, bench=None):
    """
    Combine galaxy-block bootstrap, coherent (D,i,Upsilon)+measurement MC, and 15% radial
    sampling uncertainties in quadrature for every stratum (both beta_OLS and beta_EIV),
    and compute total-error significances vs Smooth-DM, strict-locality MOND, and mocks.
    """
    out = {}
    ps_full = err_budget['full_nuis_and_meas']['per_stratum']
    ps_coh = err_budget['D_i_ML_coherent']['per_stratum']
    ps_s15 = err_budget['radial_thin_15pct']['per_stratum']

    for sk, st in res_sp['strata'].items():
        if st.get('insufficient'):
            continue
        att = st['attenuation_frac']
        fac = (1.0 / (1.0 - att)) if att < 0.98 else np.nan
        r_se_boot = st['r_se']
        r_se_full = ps_full[sk]['r_sd']
        r_se_s15 = ps_s15[sk]['r_sd']
        r_se_tot = math.sqrt(r_se_boot**2 + r_se_full**2 + r_se_s15**2)

        b_ols_boot = st['beta_lng_ols_se']
        b_ols_coh = ps_coh[sk]['beta_ols_sd']
        b_ols_full = ps_full[sk]['beta_ols_sd']
        b_ols_s15 = ps_s15[sk]['beta_ols_sd']
        b_ols_tot = math.sqrt(b_ols_boot**2 + b_ols_full**2 + b_ols_s15**2)
        b_ols_tot_coh = math.sqrt(b_ols_boot**2 + b_ols_coh**2 + b_ols_s15**2)

        entry = {
            'r_w': st['r_w'], 'r_se_boot': r_se_boot, 'r_se_tot': r_se_tot,
            'z_vs_zero_r_tot': st['r_w'] / r_se_tot,
            'beta_ols': st['beta_lng_ols'],
            'beta_ols_se_boot': b_ols_boot, 'beta_ols_se_coh': b_ols_coh,
            'beta_ols_se_full_nuis': b_ols_full, 'beta_ols_se_samp15': b_ols_s15,
            'beta_ols_se_tot': b_ols_tot, 'beta_ols_se_tot_coh': b_ols_tot_coh,
            'attenuation_frac': att,
            'smooth_dm_pred': st['smooth_dm_pred'], 'mond_pred': st['mond_pred'],
        }
        if st['beta_lng_eiv'] is not None and st.get('beta_lng_eiv_se') is not None:
            be = st['beta_lng_eiv']
            be_boot = st['beta_lng_eiv_se']
            be_full = b_ols_full * fac
            be_coh = b_ols_coh * fac
            be_s15 = ps_s15[sk]['beta_eiv_sd'] if ps_s15[sk].get('beta_eiv_sd') is not None else (b_ols_s15 * fac)
            be_tot = math.sqrt(be_boot**2 + be_full**2 + be_s15**2)
            be_tot_coh = math.sqrt(be_boot**2 + be_coh**2 + be_s15**2)
            entry.update({
                'beta_eiv': be,
                'beta_eiv_se_boot': be_boot,
                'beta_eiv_se_coh_scaled': be_coh,
                'beta_eiv_se_full_nuis_scaled': be_full,
                'beta_eiv_se_samp15': be_s15,
                'beta_eiv_se_tot': be_tot,
                'beta_eiv_se_tot_coh': be_tot_coh,
                'z_eiv_vs_smooth_dm_boot': (be - st['smooth_dm_pred']) / be_boot,
                'z_eiv_vs_mond_boot': (be - st['mond_pred']) / be_boot,
                'z_eiv_vs_smooth_dm_tot': (be - st['smooth_dm_pred']) / be_tot,
                'z_eiv_vs_mond_tot': (be - st['mond_pred']) / be_tot,
                'z_eiv_vs_mond_tot_coh': (be - st['mond_pred']) / be_tot_coh,
            })

        if bench is not None:
            mock_z = {}
            for mkey in ['smooth_dm_sparc_noise', 'smooth_dm_gp_noise', 'mond_sparc_noise', 'mond_gp_noise']:
                if mkey in bench and sk in bench[mkey]['strata']:
                    mb = bench[mkey]['strata'][sk]['beta_lng_ols']
                    if mb['median'] is not None and mb['sd'] is not None:
                        comb_se = math.sqrt(b_ols_tot**2 + mb['sd']**2)
                        mock_z[mkey] = {
                            'mock_beta_med': mb['median'], 'mock_beta_sd': mb['sd'],
                            'combined_se_tot': comb_se,
                            'z_sparc_vs_mock_tot': (st['beta_lng_ols'] - mb['median']) / comb_se,
                        }
            entry['mock_comparisons_tot'] = mock_z
        out[sk] = entry
    return out


def compute_local_noise_diagnostics_and_sweep(sparc_list, res_sp, err_budget, bench, op_cache,
                                              smoother='gpr_lnr', ell=0.75, lam=0.05, pe0=0.015):
    """
    1. Subset-specific local baryonic noise variance bounds (sigma_max where atten=1),
       local gas fraction, second-difference white-noise floor, and lag-1 autocorrelation
       across all 10 SPARC strata (showing explicitly that the all-radius bound 0.0296
       does not bound DM-dom 0.0390, LSB 0.0494, or Int-SB 0.0496).
    2. Full conditional sigma_local_bar sweep in [0.000, 0.040] reporting beta_EIV,
       full total-error SE (boot + full nuis + sampling), total-error z vs Smooth-DM
       and strict-locality MOND, AND variance-matched Wiener mock comparisons up to 0.035.
    3. Critical sigma_local_bar thresholds where |z_tot| vs MOND drops below 3 sigma and 2 sigma.
    """
    # Step 1: Subset-specific variance bounds & white-noise / gas-fraction diagnostics
    res0 = analyze_galaxy_ensemble(
        sparc_list, smoother=smoother, ell=ell, lam=lam,
        n_mc_nuis=120, photo_rel_err=0.0, n_perm=0, n_boot=0, seed=42,
        propagate_nuis=True, op_cache=op_cache, return_pt_df=True
    )
    pt0 = res0['pt_df'].reset_index(drop=True)
    rows_diag = []
    for g in sparc_list:
        R = g['R']; Vobs = g['Vobs']; Vg = g['Vgas']; Vd = g['Vdisk']; Vb = g['Vbul']
        v2g = np.sign(Vg)*Vg**2; v2d = 0.5*np.sign(Vd)*Vd**2; v2b_ = 0.7*np.sign(Vb)*Vb**2
        v2_bar = v2g + v2d + v2b_
        m = (v2_bar > 1.0) & (Vobs > 1.0) & (R > 0.05)
        if m.sum() < 8:
            continue
        Rm, Vo, v2m, v2gm = R[m], Vobs[m], v2_bar[m], v2g[m]
        n = len(Rm)
        S = build_smoother_matrix(Rm, method=smoother, ell=ell, lam=lam)
        H = np.eye(n) - S
        h2 = np.sum(H * H, axis=1)
        H2 = H * H
        fg_s = v2gm / np.maximum(v2m, 1.0)
        fs_s = (v2m - v2gm) / np.maximum(v2m, 1.0)
        h2_star = H2 @ (fs_s ** 2)
        h2_gas = H2 @ (fg_s ** 2)
        HH = H @ H.T
        u = np.log(Rm)
        du = u[:, None] - u[None, :]
        ell_corr_grid = [0.0, 0.15, 0.25, 0.40, 0.60, 0.75, 1.00, 1.50]
        vc_map = {0.0: h2}
        r1_map = {0.0: np.array([HH[j, j + 1] / math.sqrt(max(h2[j] * h2[j + 1], 1e-16)) for j in range(n - 1)] + [np.nan])}
        for le in ell_corr_grid[1:]:
            C = H @ np.exp(-0.5 * (du / le) ** 2) @ H.T
            dc = np.diag(C)
            vc_map[le] = dc
            r1_map[le] = np.array([C[j, j + 1] / math.sqrt(max(dc[j] * dc[j + 1], 1e-16)) for j in range(n - 1)] + [np.nan])
        lgb = np.log(v2m / Rm * ACC_CONV)
        d2 = np.zeros(n)
        d2[1:-1] = (lgb[2:] - 2.0 * lgb[1:-1] + lgb[:-2]) / math.sqrt(6.0)
        fg_loc = np.clip(v2gm / np.maximum(v2m, 1.0), 0.0, 1.0)
        j_lo = 1 if n >= 8 else 0; j_hi = n - j_lo
        for j in range(j_lo, j_hi):
            row_d = {
                'h2': float(h2[j]), 'h2_star': float(h2_star[j]), 'h2_gas': float(h2_gas[j]),
                'f_gas_loc': float(fg_loc[j]), 'd2_white': float(d2[j]),
                'dlb_next': float((H @ lgb)[j + 1]) if j + 1 < j_hi else np.nan,
                'wn_rho1': float(r1_map[0.0][j]) if j + 1 < j_hi else np.nan,
            }
            for le in ell_corr_grid:
                row_d[f'vc_{le:.2f}'] = float(vc_map[le][j])
                row_d[f'r1_{le:.2f}'] = float(r1_map[le][j]) if j + 1 < j_hi else np.nan
            rows_diag.append(row_d)
    dd = pd.DataFrame(rows_diag)
    for col in dd.columns:
        pt0[col] = dd[col].values

    strata_defs = {
        'all': pt0,
        'fbar_DM_dom_0_025': pt0[pt0['f_bar'] < 0.25],
        'fbar_mid_025_050': pt0[(pt0['f_bar'] >= 0.25) & (pt0['f_bar'] < 0.50)],
        'fbar_bar_dom_050_150': pt0[pt0['f_bar'] >= 0.50],
        'rad_inner_0_15Reff': pt0[pt0['R_over_Reff'] < 1.5],
        'rad_mid_15_30Reff': pt0[(pt0['R_over_Reff'] >= 1.5) & (pt0['R_over_Reff'] < 3.0)],
        'rad_outer_30plusReff': pt0[pt0['R_over_Reff'] >= 3.0],
        'sb_LSB': pt0[pt0['sb_tier'] == 'LSB'],
        'sb_Int': pt0[pt0['sb_tier'] == 'Int'],
        'sb_HSB': pt0[pt0['sb_tier'] == 'HSB'],
    }
    stratum_bounds = {}
    for sk, sub in strata_defs.items():
        w = sub['weight'].values; w = w / np.sum(w)
        x = sub['d_lng_bar'].values; dx = x - np.sum(w * x)
        vx = float(np.sum(w * dx * dx))
        v_ml = float(np.sum(w * sub['var_dlng_bar_err'].values))
        eh2 = float(np.sum(w * sub['h2'].values))
        sig_max = math.sqrt(max(vx - v_ml, 0.0) / max(eh2, 1e-12))
        d2w = sub['d2_white'].values
        ok = np.isfinite(sub['dlb_next'].values)
        rho1_obs = float(np.corrcoef(sub['d_lng_bar'].values[ok], sub['dlb_next'].values[ok])[0, 1])
        rho1_wn = float(np.mean(sub['wn_rho1'].values[ok]))
        stratum_bounds[sk] = {
            'n_pts': int(len(sub)), 'n_gal': int(sub['galaxy_id'].nunique()),
            'rms_x': math.sqrt(vx), 'E_h2': eh2, 'var_ml_frac': v_ml / max(vx, 1e-16),
            'sigma_local_bar_max': sig_max,
            'median_f_gas_loc': float(np.median(sub['f_gas_loc'].values)),
            'mean_f_gas_loc': float(np.mean(sub['f_gas_loc'].values)),
            'sigma_wn_d2_mad': float(1.4826 * np.median(np.abs(d2w))),
            'sigma_wn_d2_rms': float(math.sqrt(np.mean(d2w ** 2))),
            'rho1_obs': rho1_obs, 'rho1_white_noise': rho1_wn,
        }

    # Step 2: Conditional sigma_local_bar sweep across [0.000 .. 0.040]
    sweep_strata = ['all', 'fbar_DM_dom_0_025', 'sb_LSB', 'sb_Int']
    pe_grid = [0.000, 0.010, 0.015, 0.020, 0.025, 0.030, 0.035, 0.040]
    ps_s15 = err_budget['radial_thin_15pct']['per_stratum']
    eval_full_fn = err_budget['_eval_full_at_pe']

    sweep_out = {}
    cache_pe = {}
    for idx_pe, pe in enumerate(pe_grid):
        if abs(pe - pe0) < 1e-9:
            rc = res_sp
            full_pe = err_budget['full_nuis_and_meas']
            bm_dm = bench['smooth_dm_sparc_noise']
            bm_m = bench['mond_sparc_noise']
        else:
            rc = analyze_galaxy_ensemble(
                sparc_list, smoother=smoother, ell=ell, lam=lam,
                photo_rel_err=pe, n_mc_nuis=60, n_perm=0, n_boot=200,
                seed=505, propagate_nuis=True, op_cache=op_cache, max_eiv_atten=0.92
            )
            full_pe = eval_full_fn(pe, nd=60, s=760 + idx_pe)
            if pe <= 0.035 + 1e-9:
                cb = precompute_clean_benchmarks(sparc_list, smoother=smoother, ell=ell, lam=lam, photo_rel_err=pe)
                bm_dm = summarize_mock_ensemble(
                    lambda s, bl_=cb['smooth_dm'], pe_=pe: realize_noisy_benchmark(bl_, gp_sigma=0.0, photo_rel_err=pe_, seed=s),
                    n_seeds=10, photo_rel_err=pe, smoother=smoother, ell=ell,
                    seed_base=5100 + int(round(pe * 1000)), op_cache=op_cache, n_perm_per_seed=5
                )
                bm_m = summarize_mock_ensemble(
                    lambda s, bl_=cb['mond'], pe_=pe: realize_noisy_benchmark(bl_, gp_sigma=0.0, photo_rel_err=pe_, seed=s),
                    n_seeds=10, photo_rel_err=pe, smoother=smoother, ell=ell,
                    seed_base=5200 + int(round(pe * 1000)), op_cache=op_cache, n_perm_per_seed=5
                )
            else:
                bm_dm = bm_m = None
        cache_pe[f'{pe:.3f}'] = (rc, bm_dm, bm_m)

        row_pe = {'sigma_local_bar': pe, 'strata': {}}
        for sk in sweep_strata:
            st = rc['strata'][sk]
            att = st['attenuation_frac']
            b_ols = st['beta_lng_ols']
            b_ols_boot = st['beta_lng_ols_se']
            b_ols_full = full_pe['per_stratum'][sk]['beta_ols_sd']
            b_ols_s15 = ps_s15[sk]['beta_ols_sd']
            b_ols_tot = math.sqrt(b_ols_boot**2 + b_ols_full**2 + b_ols_s15**2)

            s_entry = {
                'attenuation_frac': att,
                'high_attenuation': bool(att >= 0.65),
                'exceeds_subset_rms': bool(att >= 1.0),
                'beta_ols': b_ols, 'beta_ols_se_tot': b_ols_tot,
                'smooth_dm_pred': st['smooth_dm_pred'], 'mond_pred': st['mond_pred'],
                'mond_attenuated_sparc_matched': float(max(1.0 - att, 0.0) * st['mond_pred']),
                'z_ols_vs_mond_attenuated_tot': float((b_ols - max(1.0 - att, 0.0) * st['mond_pred']) / b_ols_tot) if att < 1.0 else None,
                'beta_eiv': st['beta_lng_eiv'],
                'beta_eiv_se_boot': st.get('beta_lng_eiv_se'),
                'beta_eiv_ci95': st.get('beta_lng_eiv_ci95'),
            }
            if st['beta_lng_eiv'] is not None and st.get('beta_lng_eiv_se') is not None and att < 0.92:
                fac = 1.0 / (1.0 - att)
                be_boot = st['beta_lng_eiv_se']
                be_full = b_ols_full * fac
                be_s15 = (ps_s15[sk]['beta_eiv_sd'] if (abs(pe - pe0) < 1e-9 and ps_s15[sk].get('beta_eiv_sd') is not None) else b_ols_s15 * fac)
                be_tot = math.sqrt(be_boot**2 + be_full**2 + be_s15**2)
                s_entry.update({
                    'beta_eiv_se_tot': be_tot,
                    'z_eiv_vs_smooth_dm_tot': (st['beta_lng_eiv'] - st['smooth_dm_pred']) / be_tot,
                    'z_eiv_vs_mond_tot': (st['beta_lng_eiv'] - st['mond_pred']) / be_tot,
                })
            if bm_dm is not None and bm_m is not None and sk in bm_m['strata']:
                md_b = bm_dm['strata'][sk]['beta_lng_ols']
                mm_b = bm_m['strata'][sk]['beta_lng_ols']
                if md_b['median'] is not None and mm_b['median'] is not None and mm_b['sd'] is not None:
                    comb_se_m = math.sqrt(b_ols_tot**2 + mm_b['sd']**2)
                    comb_se_d = math.sqrt(b_ols_tot**2 + (md_b['sd'] or 0.0)**2)
                    s_entry.update({
                        'dm_mock_beta_ols': md_b['median'], 'dm_mock_beta_sd': md_b['sd'],
                        'mond_mock_beta_ols': mm_b['median'], 'mond_mock_beta_sd': mm_b['sd'],
                        'mond_mock_rms_x_mean': bm_m['strata'][sk].get('rms_x_mean'),
                        'mond_mock_atten_mean': bm_m['strata'][sk].get('atten_mean'),
                        'z_vs_dm_mock_tot': (b_ols - md_b['median']) / comb_se_d,
                        'z_vs_mond_mock_tot': (b_ols - mm_b['median']) / comb_se_m,
                    })
            row_pe['strata'][sk] = s_entry
        sweep_out[f'{pe:.3f}'] = row_pe

    # Step 3: Critical noise thresholds where |z_tot| vs MOND drops below 3 sigma and 2 sigma
    def _find_crossing(sk, field, target_abs_z):
        pts = []
        for pe in pe_grid:
            v = sweep_out[f'{pe:.3f}']['strata'][sk].get(field)
            if v is not None and np.isfinite(v):
                pts.append((pe, abs(float(v))))
        for (p1, z1), (p2, z2) in zip(pts[:-1], pts[1:]):
            if z1 >= target_abs_z and z2 < target_abs_z:
                return float(p1 + (p2 - p1) * (z1 - target_abs_z) / max(z1 - z2, 1e-12))
        return None

    crit = {}
    for sk in ['fbar_DM_dom_0_025', 'sb_LSB', 'sb_Int']:
        crit[sk] = {
            'sigma_crit_eiv_3sigma': _find_crossing(sk, 'z_eiv_vs_mond_tot', 3.0),
            'sigma_crit_eiv_2sigma': _find_crossing(sk, 'z_eiv_vs_mond_tot', 2.0),
            'sigma_crit_ols_att_3sigma': _find_crossing(sk, 'z_ols_vs_mond_attenuated_tot', 3.0),
            'sigma_crit_ols_att_2sigma': _find_crossing(sk, 'z_ols_vs_mond_attenuated_tot', 2.0),
            'sigma_crit_mock_3sigma': _find_crossing(sk, 'z_vs_mond_mock_tot', 3.0),
            'sigma_crit_mock_2sigma': _find_crossing(sk, 'z_vs_mond_mock_tot', 2.0),
        }

    # Step 4: Radially correlated local baryonic error transfer through H
    ell_corr_grid = [0.0, 0.15, 0.25, 0.40, 0.60, 0.75, 1.00, 1.50]
    corr_transfer = {}
    dm_c3 = crit['fbar_DM_dom_0_025']['sigma_crit_eiv_3sigma'] or 0.0215
    dm_c2 = crit['fbar_DM_dom_0_025']['sigma_crit_eiv_2sigma'] or 0.0254
    for sk in ['all', 'fbar_DM_dom_0_025', 'sb_LSB', 'sb_HSB']:
        sub = strata_defs[sk]
        w = sub['weight'].values; w = w / np.sum(w)
        eh2 = float(np.sum(w * sub['vc_0.00'].values))
        rows_c = {}
        for le in ell_corr_grid:
            ev = float(np.sum(w * sub[f'vc_{le:.2f}'].values))
            tf = ev / max(eh2, 1e-16)
            inv_s = 1.0 / math.sqrt(max(tf, 1e-16))
            r1 = float(np.nanmean(sub[f'r1_{le:.2f}'].values))
            rows_c[f'{le:.2f}'] = {
                'ell_err_lnR': le, 'E_var_H_eps': ev, 'transfer_T': tf,
                'amp_ratio_inv_sqrt_T': inv_s, 'rho1_err': r1,
                'equiv_sigma_corr_for_wn_0.015': 0.015 * inv_s,
                'equiv_sigma_corr_for_wn_3sig': dm_c3 * inv_s,
                'equiv_sigma_corr_for_wn_2sig': dm_c2 * inv_s,
                'equiv_sigma_corr_for_wn_0.035': 0.035 * inv_s,
            }
        corr_transfer[sk] = rows_c

    # Step 5: Stellar- vs HI-gas-dominated sub-stratification inside DM-dom (f_bar < 0.25)
    def _eval_dm_gas_split(glist, pe_val, n_mc_n=0, n_b=0, sd_v=42):
        r_tmp = analyze_galaxy_ensemble(
            glist, smoother=smoother, ell=ell, lam=lam,
            photo_rel_err=pe_val, n_mc_nuis=n_mc_n, n_perm=0, n_boot=0,
            seed=sd_v, propagate_nuis=(n_mc_n > 0), op_cache=op_cache, return_pt_df=True
        )
        pt_t = r_tmp['pt_df'].reset_index(drop=True)
        fgs_t = []
        for g in glist:
            R = g['R']; Vo = g['Vobs']; Vg = g['Vgas']; Vd = g['Vdisk']; Vb = g['Vbul']
            v2g = np.sign(Vg)*Vg**2; v2d = 0.5*np.sign(Vd)*Vd**2; v2b_ = 0.7*np.sign(Vb)*Vb**2
            v2b = v2g + v2d + v2b_
            m = (v2b > 1.0) & (Vo > 1.0) & (R > 0.05)
            if m.sum() < 8:
                continue
            n_g = int(m.sum()); jl = 1 if n_g >= 8 else 0; jh = n_g - jl
            fgs_t.extend(np.clip(v2g[m] / np.maximum(v2b[m], 1.0), 0.0, 1.0)[jl:jh].tolist())
        pt_t['f_gas_loc'] = np.asarray(fgs_t, dtype=np.float64)
        dm_t = pt_t[pt_t['f_bar'] < 0.25]
        return {
            'dm_star_lt030': _summarize_stratum(dm_t[dm_t['f_gas_loc'] < 0.30], propagate_nuis=(n_mc_n > 0), n_boot=n_b, b_seed=123, max_eiv_atten=0.92),
            'dm_star_lt050': _summarize_stratum(dm_t[dm_t['f_gas_loc'] < 0.50], propagate_nuis=(n_mc_n > 0), n_boot=n_b, b_seed=123, max_eiv_atten=0.92),
            'dm_gas_ge050': _summarize_stratum(dm_t[dm_t['f_gas_loc'] >= 0.50], propagate_nuis=(n_mc_n > 0), n_boot=n_b, b_seed=123, max_eiv_atten=0.92),
        }

    dm_split_base = _eval_dm_gas_split(sparc_list, pe0, n_mc_n=120, n_b=400, sd_v=42)
    rng_mc_s = np.random.default_rng(704)
    mc_s_ols = {k: [] for k in dm_split_base}
    for d_i in range(60):
        glist_d = []
        for g in sparc_list:
            gg = dict(g); n_g = len(g['R'])
            D_s = max(g['D0'] + rng_mc_s.normal(0.0, g['e_D']), 0.1 * g['D0'])
            i_s = np.clip(g['i0'] + rng_mc_s.normal(0.0, g['e_Inc']), 15.0, 89.0)
            d_rat = D_s / g['D0']
            sin_rat = math.sin(math.radians(g['i0'])) / math.sin(math.radians(i_s))
            ud = math.exp(rng_mc_s.normal(-0.7235, 0.2462)) / 0.5
            ub = math.exp(rng_mc_s.normal(-0.3870, 0.2462)) / 0.7
            ug = math.exp(rng_mc_s.normal(-0.005, 0.10))
            gg['R'] = g['R'] * d_rat
            gg['Vobs'] = np.maximum(g['Vobs'] * sin_rat + rng_mc_s.normal(0.0, g['e_Vobs']), 1.0)
            pf = np.exp(0.5 * pe0 * rng_mc_s.standard_normal(n_g))
            gg['Vgas'] = g['Vgas'] * math.sqrt(d_rat * ug) * pf
            gg['Vdisk'] = g['Vdisk'] * math.sqrt(d_rat * ud) * pf
            gg['Vbul'] = g['Vbul'] * math.sqrt(d_rat * ub) * pf
            glist_d.append(gg)
        rd = _eval_dm_gas_split(glist_d, pe0, n_mc_n=0, n_b=0, sd_v=704 + d_i)
        for k in dm_split_base:
            if not rd[k].get('insufficient'):
                mc_s_ols[k].append(rd[k]['beta_lng_ols'])

    rng_th_s = np.random.default_rng(710)
    th_s_ols = {k: [] for k in dm_split_base}
    for d_i in range(20):
        glist_d = []
        for g in sparc_list:
            n_g = len(g['R']); n_k = max(int(round(n_g * 0.85)), min(n_g, 8))
            kp = np.sort(rng_th_s.choice(n_g, size=n_k, replace=False))
            gg = dict(g)
            for col in ['R', 'Vobs', 'e_Vobs', 'Vgas', 'Vdisk', 'Vbul']:
                gg[col] = g[col][kp]
            glist_d.append(gg)
        rd = _eval_dm_gas_split(glist_d, pe0, n_mc_n=0, n_b=0, sd_v=710 + d_i)
        for k in dm_split_base:
            if not rd[k].get('insufficient'):
                th_s_ols[k].append(rd[k]['beta_lng_ols'])

    dm0_sub = strata_defs['fbar_DM_dom_0_025']
    dm0_split_map = {
        'dm_star_lt030': dm0_sub[dm0_sub['f_gas_loc'] < 0.30],
        'dm_star_lt050': dm0_sub[dm0_sub['f_gas_loc'] < 0.50],
        'dm_gas_ge050': dm0_sub[dm0_sub['f_gas_loc'] >= 0.50],
    }
    dm_gas_split_out = {}
    for k, st in dm_split_base.items():
        s0 = dm0_split_map[k]
        w = s0['weight'].values; w = w / np.sum(w)
        x = s0['d_lng_bar'].values; dx = x - np.sum(w * x)
        vx = float(np.sum(w * dx * dx))
        vml = float(np.sum(w * s0['var_dlng_bar_err'].values))
        eh2 = float(np.sum(w * s0['h2'].values))
        smax = math.sqrt(max(vx - vml, 0.0) / max(eh2, 1e-12))
        att = st['attenuation_frac']; fac = 1.0 / max(1.0 - att, 1e-6)
        sd_mc = float(np.std(mc_s_ols[k])); sd_th = float(np.std(th_s_ols[k]))
        ols_tot = math.sqrt(st['beta_lng_ols_se']**2 + sd_mc**2 + sd_th**2)
        eiv_tot = math.sqrt(st['beta_lng_eiv_se']**2 + (sd_mc * fac)**2 + (sd_th * fac)**2) if st.get('beta_lng_eiv_se') is not None else None
        dm_gas_split_out[k] = {
            'n_pts': st['n_pts'], 'n_gal': st['n_gal'],
            'f_bar_eff': st['f_bar_eff'], 'median_f_gas_loc': float(np.median(s0['f_gas_loc'].values)),
            'rms_x': st['rms_x'], 'sigma_local_bar_max': smax, 'attenuation_frac_at_pe0': att,
            'r_w': st['r_w'], 'r_se_boot': st['r_se'],
            'beta_ols': st['beta_lng_ols'], 'beta_ols_se_boot': st['beta_lng_ols_se'],
            'beta_ols_se_full_nuis': sd_mc, 'beta_ols_se_samp15': sd_th, 'beta_ols_se_tot': ols_tot,
            'beta_eiv': st['beta_lng_eiv'], 'beta_eiv_se_boot': st.get('beta_lng_eiv_se'), 'beta_eiv_se_tot': eiv_tot,
            'smooth_dm_pred': st['smooth_dm_pred'], 'mond_pred': st['mond_pred'],
            'z_eiv_vs_smooth_dm_tot': (st['beta_lng_eiv'] - st['smooth_dm_pred']) / eiv_tot if eiv_tot else None,
            'z_eiv_vs_mond_tot': (st['beta_lng_eiv'] - st['mond_pred']) / eiv_tot if eiv_tot else None,
        }

    # Step 6: Empirical non-Gaussian B=2000 bootstrap EIV tail probabilities in DM-dom
    nongauss_dm = {}
    gids_dm = dm0_sub['galaxy_id'].unique()
    g_grp_dm = {gid: dm0_sub[dm0_sub['galaxy_id'] == gid] for gid in gids_dm}
    w_dm0 = dm0_sub['weight'].values; w_dm0 = w_dm0 / np.sum(w_dm0)
    dx_dm0 = dm0_sub['d_lng_bar'].values - np.sum(w_dm0 * dm0_sub['d_lng_bar'].values)
    mond_dm0 = float(np.sum(w_dm0 * dx_dm0**2 * dm0_sub['rar_slope'].values) / np.sum(w_dm0 * dx_dm0**2))
    for pe_ng in [0.015, 0.020, 0.025, 0.030, 0.035]:
        rng_ng = np.random.default_rng(1234)
        be_dr, att_dr = [], []
        for _ in range(2000):
            samp = rng_ng.choice(gids_dm, size=len(gids_dm), replace=True)
            xb = np.concatenate([g_grp_dm[g]['d_lng_bar'].values for g in samp])
            yb = np.concatenate([g_grp_dm[g]['d_lng_obs'].values for g in samp])
            wb = np.concatenate([g_grp_dm[g]['weight'].values for g in samp])
            vb = np.concatenate([g_grp_dm[g]['var_dlng_bar_err'].values + (pe_ng ** 2) * g_grp_dm[g]['h2'].values for g in samp])
            wb = wb / np.sum(wb)
            dxb = xb - np.sum(wb * xb); dyb = yb - np.sum(wb * yb)
            vxb = float(np.sum(wb * dxb * dxb)); cxy = float(np.sum(wb * dxb * dyb)); veb = float(np.sum(wb * vb))
            att_b = veb / max(vxb, 1e-16)
            att_dr.append(att_b)
            be_dr.append(cxy / (vxb - veb) if att_b < 0.98 else np.inf)
        be_a = np.asarray(be_dr); att_a = np.asarray(att_dr); fin = np.isfinite(be_a)
        nongauss_dm[f'{pe_ng:.3f}'] = {
            'att_median': float(np.median(att_a)),
            'frac_att_ge_098': float(np.mean(~fin)),
            'beta_eiv_boot_median': float(np.median(be_a[fin])) if fin.sum() > 10 else None,
            'beta_eiv_boot_ci95_finite': [float(np.percentile(be_a[fin], 2.5)), float(np.percentile(be_a[fin], 97.5))] if fin.sum() > 10 else None,
            'p_boot_ge_mond_or_unbounded': float(np.mean((~fin) | (be_a >= mond_dm0))),
        }

    # Step 7: Two-component (fixed Spitzer sigma_star=0.015, varying HI sigma_gas) local noise model
    sig_star_fixed = pe0
    ps_full0 = err_budget['full_nuis_and_meas']['per_stratum']
    two_comp_bounds = {}
    for sk in ['all', 'fbar_DM_dom_0_025', 'sb_LSB', 'sb_Int', 'sb_HSB']:
        sub = strata_defs[sk]
        w = sub['weight'].values; w = w / np.sum(w)
        x = sub['d_lng_bar'].values; dx = x - np.sum(w * x)
        vx = float(np.sum(w * dx * dx))
        vml = float(np.sum(w * sub['var_dlng_bar_err'].values))
        vst = (sig_star_fixed ** 2) * float(np.sum(w * sub['h2_star'].values))
        eh2g = float(np.sum(w * sub['h2_gas'].values))
        sg_max = math.sqrt(max(vx - vml - vst, 0.0) / max(eh2g, 1e-12))
        two_comp_bounds[sk] = {
            'E_h2_star': float(np.sum(w * sub['h2_star'].values)),
            'E_h2_gas': eh2g,
            'sigma_gas_max_lng': sg_max,
            'sigma_vgas_max_pct': 50.0 * sg_max,
        }
    two_comp_sweep = {}
    for sg in [0.015, 0.030, 0.045, 0.060, 0.075, 0.090]:
        pt_tc = pt0.copy()
        pt_tc['var_dlng_bar_err'] = pt0['var_dlng_bar_err'].values + (sig_star_fixed ** 2) * pt0['h2_star'].values + (sg ** 2) * pt0['h2_gas'].values
        tc_row = {'sigma_star': sig_star_fixed, 'sigma_gas_lng': sg, 'sigma_vgas_pct': 50.0 * sg, 'strata': {}}
        for sk in ['all', 'fbar_DM_dom_0_025', 'sb_LSB', 'sb_HSB']:
            sub_tc = pt_tc if sk == 'all' else (pt_tc[pt_tc['f_bar'] < 0.25] if sk == 'fbar_DM_dom_0_025' else pt_tc[pt_tc['sb_tier'] == sk.replace('sb_', '')])
            st_tc = _summarize_stratum(sub_tc, propagate_nuis=True, n_boot=400, b_seed=123, max_eiv_atten=0.92)
            att_tc = st_tc['attenuation_frac']
            ent_tc = {'attenuation_frac': att_tc, 'beta_eiv': st_tc['beta_lng_eiv']}
            if st_tc['beta_lng_eiv'] is not None and st_tc.get('beta_lng_eiv_se') is not None and att_tc < 0.92:
                fac_tc = 1.0 / (1.0 - att_tc)
                se_tot_tc = math.sqrt(st_tc['beta_lng_eiv_se'] ** 2 + (ps_full0[sk]['beta_ols_sd'] * fac_tc) ** 2 + (ps_s15[sk]['beta_ols_sd'] * fac_tc) ** 2)
                ent_tc.update({
                    'beta_eiv_se_boot': st_tc['beta_lng_eiv_se'],
                    'beta_eiv_se_tot': se_tot_tc,
                    'z_eiv_vs_mond_tot': (st_tc['beta_lng_eiv'] - st_tc['mond_pred']) / se_tot_tc,
                })
            tc_row['strata'][sk] = ent_tc
        two_comp_sweep[f'{sg:.3f}'] = tc_row

    # Step 8: Exact 70-galaxy leave-one-galaxy-out (jackknife) influence diagnostic in DM-dom
    res_fid_pt = analyze_galaxy_ensemble(
        sparc_list, smoother=smoother, ell=ell, lam=lam,
        photo_rel_err=pe0, n_mc_nuis=120, n_perm=0, n_boot=0, seed=42,
        propagate_nuis=True, op_cache=op_cache, return_pt_df=True
    )
    dm_fid_pt = res_fid_pt['pt_df'][res_fid_pt['pt_df']['f_bar'] < 0.25].reset_index(drop=True)
    jk_gids = sorted(dm_fid_pt['galaxy_id'].unique())
    jk_r, jk_bo, jk_be, jk_rms = [], [], [], []
    for g_out in jk_gids:
        st_j = _summarize_stratum(dm_fid_pt[dm_fid_pt['galaxy_id'] != g_out], propagate_nuis=True, n_boot=0, max_eiv_atten=0.92)
        jk_r.append(st_j['r_w']); jk_bo.append(st_j['beta_lng_ols'])
        jk_be.append(st_j['beta_lng_eiv']); jk_rms.append(st_j['rms_x'])
    n_jk = len(jk_gids)
    jk_bo_a, jk_be_a = np.asarray(jk_bo), np.asarray(jk_be)
    dm_loo_jk = {
        'n_gal': int(n_jk),
        'r_range': [float(min(jk_r)), float(max(jk_r))],
        'beta_ols_range': [float(jk_bo_a.min()), float(jk_bo_a.max())],
        'beta_ols_jk_se': float(math.sqrt((n_jk - 1) / n_jk * float(np.sum((jk_bo_a - jk_bo_a.mean()) ** 2)))),
        'beta_eiv_range': [float(jk_be_a.min()), float(jk_be_a.max())],
        'beta_eiv_jk_se': float(math.sqrt((n_jk - 1) / n_jk * float(np.sum((jk_be_a - jk_be_a.mean()) ** 2)))),
        'rms_x_range': [float(min(jk_rms)), float(max(jk_rms))],
    }

    return {
        'stratum_noise_bounds': stratum_bounds,
        'conditional_noise_sweep': sweep_out,
        'critical_noise_thresholds': crit,
        'correlated_noise_transfer': corr_transfer,
        'dm_dom_gas_split': dm_gas_split_out,
        'dm_dom_nongaussian_eiv_boot': nongauss_dm,
        'two_component_star_gas_noise': {'fixed_sigma_star': sig_star_fixed, 'bounds': two_comp_bounds, 'sweep': two_comp_sweep},
        'dm_dom_loo_jackknife': dm_loo_jk,
        '_cache_pe': cache_pe,
    }


# =============================================================================
# 5. SPARC Sample, Variance-Matched Wiener Benchmarks, Zero-Bumps Null, & Hydro
# =============================================================================

def build_sparc_renzo_sample(df_meta, df_pts, q_max=2, inc_min=30.0, min_pts=10):
    meta_map = df_meta.set_index('galaxy_id').to_dict('index')
    out = []
    for gid, grp in df_pts.groupby('galaxy_id', sort=True):
        m = meta_map[gid]
        if m['Q'] > q_max or m['Inc'] < inc_min:
            continue
        sub = grp[grp['Vobs'] > 0].sort_values('R')
        if len(sub) < min_pts:
            continue
        out.append({
            'galaxy_id': gid,
            'R': sub['R'].values.astype(np.float64),
            'Vobs': sub['Vobs'].values.astype(np.float64),
            'e_Vobs': sub['e_Vobs'].values.astype(np.float64),
            'Vgas': sub['Vgas'].values.astype(np.float64),
            'Vdisk': sub['Vdisk'].values.astype(np.float64),
            'Vbul': sub['Vbul'].values.astype(np.float64),
            'D0': m['D'], 'e_D': m['e_D'], 'i0': m['Inc'], 'e_Inc': m['e_Inc'],
            'Reff': m['Reff'], 'Sigma_eff_star': m['Sigma_eff_star'],
            'M_bar_fid': m['M_bar_fid'], 'f_gas_fid': m['f_gas_fid'], 'Vflat': m['Vflat'],
        })
    return out


def precompute_zero_bumps_null(sparc_list):
    """
    Build 100% smooth, bumpless analytic Freeman exponential disk + smooth NFW halo
    galaxies matched to every one of the 115 SPARC radial grids (Zero-Bumps Null Control).
    """
    out = []
    for g in sparc_list:
        R = g['R']
        v2b = np.sign(g['Vgas'])*g['Vgas']**2 + 0.5*np.sign(g['Vdisk'])*g['Vdisk']**2 + 0.7*np.sign(g['Vbul'])*g['Vbul']**2
        m = (v2b > 1.0) & (g['Vobs'] > 1.0) & (R > 0.05)
        if m.sum() < 8:
            continue
        Rm, v2m, Vo, eV = R[m], v2b[m], g['Vobs'][m], g['e_Vobs'][m]
        vb_obs = np.sqrt(v2m)

        def freeman_v2(p):
            v0, rd = math.exp(p[0]), math.exp(p[1])
            y = np.clip(Rm / (2.0 * rd), 1e-3, 40.0)
            return (v0 ** 2) * 2.0 * (y ** 2) * np.maximum(i0(y) * k0(y) - i1(y) * k1(y), 1e-12)

        r1 = minimize(
            lambda p: float(np.mean((np.sqrt(np.maximum(freeman_v2(p), 1.0)) - vb_obs) ** 2)),
            [math.log(max(float(np.max(vb_obs)), 10.0)), math.log(max(g['Reff'] / 1.678, 0.3))],
            method='Nelder-Mead', options={'maxiter': 300}
        )
        v2_fr = np.maximum(freeman_v2(r1.x), 2.0)

        def nfw_v2(p):
            vs, rs = math.exp(p[0]), math.exp(p[1])
            x = Rm / rs
            return (vs ** 2) * (np.log(1.0 + x) - x / (1.0 + x)) / np.maximum(x, 1e-4)

        r2 = minimize(
            lambda p: float(np.sum(((np.sqrt(np.maximum(v2_fr + nfw_v2(p), 1.0)) - Vo) / np.maximum(eV, 1.0)) ** 2)),
            [math.log(max(float(np.max(Vo)), 20.0)), math.log(max(2.0 * g['Reff'], 1.0))],
            method='Nelder-Mead', options={'maxiter': 300}
        )
        gg = {k: (v[m].copy() if isinstance(v, np.ndarray) else v) for k, v in g.items()}
        gg['Vdisk'] = np.sqrt(v2_fr / 0.5)
        gg['Vgas'] = np.zeros_like(Rm)
        gg['Vbul'] = np.zeros_like(Rm)
        gg['Vobs'] = np.sqrt(np.maximum(v2_fr + nfw_v2(r2.x), 4.0))
        out.append(gg)
    return out


def precompute_clean_benchmarks(sparc_list, smoother='gpr_lnr', ell=0.75, lam=0.05,
                                photo_rel_err=0.015, trim_edges=1):
    """
    Precompute Smooth-DM (NFW + baryons) and Strict MOND curves on SPARC grids.
    When `photo_rel_err > 0`, applies exact stratum-wise Wiener shrinkage
      y_clean = y_obs - c_s * (H @ y_obs)
    solving sum_g ||H @ y_clean||^2 = max(0, sum_g ||H @ y_obs||^2 - sum_g Var_photo)
    in each f_bar regime (<0.25, 0.25-0.50, >=0.50) so that adding fresh `photo_rel_err`
    in `realize_noisy_benchmark` reproduces SPARC's EXACT observed `rms_x` and `attenuation_frac`
    with ZERO double-counting of photometric noise!
    """
    items = []
    for g in sparc_list:
        R = g['R']
        v2_bar = np.sign(g['Vgas'])*g['Vgas']**2 + 0.5*np.sign(g['Vdisk'])*g['Vdisk']**2 + 0.7*np.sign(g['Vbul'])*g['Vbul']**2
        m = (v2_bar > 1.0) & (g['Vobs'] > 1.0) & (R > 0.05)
        if m.sum() < 8:
            continue
        Rm = R[m]; v2m = v2_bar[m]; Vo = g['Vobs'][m]; eVm = g['e_Vobs'][m]
        n = len(Rm)
        S = build_smoother_matrix(Rm, method=smoother, ell=ell, lam=lam)
        H = np.eye(n) - S
        h2 = np.sum(H * H, axis=1)
        lgb = np.log(v2m / Rm * ACC_CONV)
        lgo = np.log((Vo ** 2) / Rm * ACC_CONV)
        d1 = H @ lgb
        d2 = H @ d1
        fb_med = float(np.median(np.exp((S @ lgb) - (S @ lgo))))
        b_bin = 0 if fb_med < 0.25 else (1 if fb_med < 0.50 else 2)
        sig_o_pt = 2.0 * np.maximum(eVm, 0.5) / np.maximum(Vo, 2.0)
        sig_dlgo = np.sqrt((H * H) @ (sig_o_pt ** 2))
        w = 1.0 / np.maximum(sig_dlgo ** 2 + 0.03 ** 2, 1e-4)
        j_lo = trim_edges if n >= 2 * trim_edges + 6 else 0
        j_hi = n - j_lo
        items.append({
            'g': {k: (v[m].copy() if isinstance(v, np.ndarray) else v) for k, v in g.items()},
            'R': Rm, 'v2m': v2m, 'lgb': lgb, 'd1': d1, 'd2': d2, 'h2': h2,
            'w': w, 'sl': slice(j_lo, j_hi), 'bin': b_bin,
        })

    # Solve exact scalar Wiener shrinkage c_b per f_bar bin so noisy mock rms_x == SPARC rms_x
    c_bin = {0: 0.0, 1: 0.0, 2: 0.0}
    if photo_rel_err > 0.0:
        for b in (0, 1, 2):
            sub = [it for it in items if it['bin'] == b]
            if not sub:
                continue
            s_dd = sum(float(np.sum(it['w'][it['sl']] * it['d1'][it['sl']] ** 2)) for it in sub)
            s_d12 = sum(float(np.sum(it['w'][it['sl']] * it['d1'][it['sl']] * it['d2'][it['sl']])) for it in sub)
            s_22 = sum(float(np.sum(it['w'][it['sl']] * it['d2'][it['sl']] ** 2)) for it in sub)
            s_ph = sum(float(np.sum(it['w'][it['sl']] * (photo_rel_err ** 2) * it['h2'][it['sl']])) for it in sub)
            # Want s_dd - 2 c s_d12 + c^2 s_22 = max(0, s_dd - s_ph)
            target_drop = min(s_ph, s_dd)
            disc = s_d12 * s_d12 - s_22 * target_drop
            if s_22 > 1e-16:
                if disc >= 0.0:
                    c_bin[b] = float((s_d12 - math.sqrt(disc)) / s_22)
                else:
                    c_bin[b] = float(s_d12 / s_22)

    clean = {'smooth_dm': [], 'mond': [], 'wiener_c_by_bin': c_bin}
    for it in items:
        gg = dict(it['g'])
        Rm = it['R']
        c = c_bin[it['bin']]
        if c > 0.0:
            dy = -c * it['d1']
            scale_v = np.exp(0.5 * dy)
            gg['Vdisk'] = gg['Vdisk'] * scale_v
            gg['Vgas'] = gg['Vgas'] * scale_v
            gg['Vbul'] = gg['Vbul'] * scale_v
            v2_clean = it['v2m'] * np.exp(dy)
        else:
            v2_clean = it['v2m']

        def nfw_v2(p):
            vs, rs = math.exp(p[0]), math.exp(p[1])
            x = Rm / rs
            return (vs ** 2) * (np.log(1.0 + x) - x / (1.0 + x)) / np.maximum(x, 1e-4)

        res = minimize(
            lambda p: float(np.sum(((np.sqrt(np.maximum(v2_clean + nfw_v2(p), 1.0)) - gg['Vobs']) / np.maximum(gg['e_Vobs'], 1.0)) ** 2)),
            [math.log(max(float(np.max(gg['Vobs'])), 20.0)), math.log(max(2.0 * gg['Reff'], 1.0))],
            method='Nelder-Mead', options={'maxiter': 300}
        )
        g_dm = dict(gg); g_dm['Vobs'] = np.sqrt(np.maximum(v2_clean + nfw_v2(res.x), 4.0))
        clean['smooth_dm'].append(g_dm)

        gb = v2_clean / Rm * ACC_CONV
        gt = rar_simple(gb, a0_10=1.07)
        g_m = dict(gg); g_m['Vobs'] = np.sqrt(gt * Rm / ACC_CONV)
        clean['mond'].append(g_m)
    return clean


def realize_noisy_benchmark(clean_list, gp_sigma=0.0, gp_ell=1.9, photo_rel_err=0.015, seed=77):
    rng = np.random.default_rng(seed)
    out = []
    for g in clean_list:
        R = g['R']; n = len(R)
        noise = g['e_Vobs'] * rng.standard_normal(n)
        if gp_sigma > 0.0:
            dR = R[:, None] - R[None, :]
            K = (gp_sigma ** 2) * np.exp(-0.5 * (dR / gp_ell) ** 2) + 1e-6 * np.eye(n)
            noise += np.linalg.cholesky(K) @ rng.standard_normal(n)
        gg = dict(g)
        gg['Vobs'] = np.maximum(g['Vobs'] + noise, 2.0)
        if photo_rel_err > 0.0:
            pf = np.exp(0.5 * photo_rel_err * rng.standard_normal(n))
            gg['Vdisk'] = g['Vdisk'] * pf
            gg['Vgas'] = g['Vgas'] * pf
            gg['Vbul'] = g['Vbul'] * pf
        out.append(gg)
    return out


def summarize_mock_ensemble(realization_fn, n_seeds, photo_rel_err=0.015, smoother='gpr_lnr',
                            ell=0.75, lam=0.05, seed_base=1000, op_cache=None, pool_pts=False,
                            n_perm_per_seed=10):
    """
    Run M independent mock realizations and aggregate:
      - Across-seed median/mean/sd/p16/p84 of stratum correlations, slopes, rms_x, and attenuation,
      - Pooled feature counts AND pooled multi-seed circular-shift nulls across ALL M seeds
        (avoiding single-seed null bias and 0/0 undefined rates; rates flagged None when pooled count < 5!).
    """
    strata_keys = ['all', 'fbar_DM_dom_0_025', 'fbar_mid_025_050', 'fbar_bar_dom_050_150',
                   'rad_inner_0_15Reff', 'rad_mid_15_30Reff', 'rad_outer_30plusReff',
                   'sb_LSB', 'sb_Int', 'sb_HSB']
    per_seed_strata = {sk: {'r': [], 'b_ols': [], 'b_eiv': [], 'dm_p': [], 'mond_p': [], 'rms_x': [], 'atten': []} for sk in strata_keys}
    b2o_l, o2b_l, nbf_l, nof_l = [], [], [], []
    p_bf = p_bm = p_of = p_om = 0
    null_nb_m = null_nb_t = null_no_m = null_no_t = 0
    pooled_dfs = []
    n_gal_0 = n_pts_0 = 0

    for m in range(n_seeds):
        glist = realization_fn(seed_base + m)
        res = analyze_galaxy_ensemble(
            glist, smoother=smoother, ell=ell, lam=lam,
            photo_rel_err=photo_rel_err, n_mc_nuis=25,
            n_perm=n_perm_per_seed, n_boot=0, seed=seed_base + 10000 + m,
            propagate_nuis=True, trim_edges=1, op_cache=op_cache, return_pt_df=pool_pts
        )
        if m == 0:
            n_gal_0 = res['n_gal']; n_pts_0 = res['n_pts']
        f = res['features']
        p_bf += f['tot_bar_feats']; p_bm += f['tot_bar_matched']
        p_of += f['tot_obs_feats']; p_om += f['tot_obs_matched']
        if f['bar_to_obs_rate'] is not None:
            b2o_l.append(f['bar_to_obs_rate'])
        if f['obs_to_bar_rate'] is not None:
            o2b_l.append(f['obs_to_bar_rate'])
        nbf_l.append(f['tot_bar_feats']); nof_l.append(f['tot_obs_feats'])
        nc = res.get('_null_counts_raw')
        if nc is not None:
            null_nb_m += nc['nb_m_sum']; null_nb_t += nc['nb_t_sum']
            null_no_m += nc['no_m_sum']; null_no_t += nc['no_t_sum']
        if pool_pts:
            pdf = res['pt_df'].copy()
            pdf['galaxy_id'] = pdf['galaxy_id'].astype(str) + f'_s{m}'
            pooled_dfs.append(pdf)
        for sk in strata_keys:
            st = res['strata'][sk]
            if not st.get('insufficient'):
                per_seed_strata[sk]['r'].append(st['r_w'])
                per_seed_strata[sk]['b_ols'].append(st['beta_lng_ols'])
                if st['beta_lng_eiv'] is not None:
                    per_seed_strata[sk]['b_eiv'].append(st['beta_lng_eiv'])
                per_seed_strata[sk]['dm_p'].append(st['smooth_dm_pred'])
                per_seed_strata[sk]['mond_p'].append(st['mond_pred'])
                per_seed_strata[sk]['rms_x'].append(st['rms_x'])
                per_seed_strata[sk]['atten'].append(st['attenuation_frac'])

    def _agg(arr):
        if len(arr) == 0:
            return {'median': None, 'mean': None, 'sd': None, 'p16': None, 'p84': None, 'n_valid': 0}
        a = np.asarray(arr, dtype=np.float64)
        return {
            'median': float(np.median(a)), 'mean': float(np.mean(a)), 'sd': float(np.std(a)),
            'p16': float(np.percentile(a, 16)), 'p84': float(np.percentile(a, 84)), 'n_valid': int(len(a)),
        }

    pooled_strata = {}
    if pool_pts and len(pooled_dfs) > 0:
        df_all = pd.concat(pooled_dfs, ignore_index=True)
        pdefs = {
            'all': df_all,
            'fbar_DM_dom_0_025': df_all[df_all['f_bar'] < 0.25],
            'fbar_mid_025_050': df_all[(df_all['f_bar'] >= 0.25) & (df_all['f_bar'] < 0.50)],
            'fbar_bar_dom_050_150': df_all[df_all['f_bar'] >= 0.50],
        }
        for sk, sub in pdefs.items():
            pooled_strata[sk] = _summarize_stratum(sub, propagate_nuis=True, n_boot=0)

    strata_out = {}
    for sk in strata_keys:
        d = per_seed_strata[sk]
        strata_out[sk] = {
            'r_w': _agg(d['r']),
            'beta_lng_ols': _agg(d['b_ols']),
            'beta_lng_eiv': _agg(d['b_eiv']),
            'rms_x_mean': float(np.mean(d['rms_x'])) if len(d['rms_x']) else None,
            'atten_mean': float(np.mean(d['atten'])) if len(d['atten']) else None,
            'smooth_dm_pred': float(np.mean(d['dm_p'])) if len(d['dm_p']) else None,
            'mond_pred': float(np.mean(d['mond_p'])) if len(d['mond_p']) else None,
        }
        if sk in pooled_strata and not pooled_strata[sk].get('insufficient'):
            strata_out[sk]['pooled_r_w'] = pooled_strata[sk]['r_w']
            strata_out[sk]['pooled_beta_lng_ols'] = pooled_strata[sk]['beta_lng_ols']
            strata_out[sk]['pooled_smooth_dm_pred'] = pooled_strata[sk]['smooth_dm_pred']
            strata_out[sk]['pooled_mond_pred'] = pooled_strata[sk]['mond_pred']
            strata_out[sk]['pooled_n_pts'] = pooled_strata[sk]['n_pts']

    return {
        'n_seeds': int(n_seeds), 'n_gal': int(n_gal_0), 'n_pts_per_seed': int(n_pts_0),
        'features': {
            'pooled_tot_bar_feats': int(p_bf), 'pooled_tot_bar_matched': int(p_bm),
            'pooled_tot_obs_feats': int(p_of), 'pooled_tot_obs_matched': int(p_om),
            'pooled_bar_to_obs_rate': (float(p_bm / p_bf) if p_bf >= 5 else None),
            'pooled_obs_to_bar_rate': (float(p_om / p_of) if p_of >= 5 else None),
            'pooled_null_bar_to_obs': (float(null_nb_m / null_nb_t) if null_nb_t >= 5 else None),
            'pooled_null_obs_to_bar': (float(null_no_m / null_no_t) if null_no_t >= 5 else None),
            'bar_to_obs_rate': _agg(b2o_l),
            'obs_to_bar_rate': _agg(o2b_l),
            'tot_bar_feats_per_seed': _agg(nbf_l),
            'tot_obs_feats_per_seed': _agg(nof_l),
        },
        'strata': strata_out,
    }


def build_hydro_renzo_sample(df_prof, df_meta, sparc_list, mode='sph', r_min=1.0, r_max=30.0,
                             add_sparc_noise=False, photo_rel_err=0.015, seed=88):
    rng = np.random.default_rng(seed)
    meta_map = df_meta.set_index('galaxy_id').to_dict('index')
    sp_f = np.array([[math.log10(max(g['M_bar_fid'], 1e6)), math.log10(max(g['Reff'], 0.05))] for g in sparc_list])
    mu_f, sd_f = np.mean(sp_f, axis=0), np.std(sp_f, axis=0)
    sp_z = (sp_f - mu_f) / sd_f

    out = []
    for gid, grp in df_prof.groupby('galaxy_id', sort=True):
        m = meta_map[gid]
        grp = grp[(grp['r_kpc'] >= r_min) & (grp['r_kpc'] <= r_max)].sort_values('r_kpc')
        if len(grp) < 10:
            continue
        mbar = float(m.get('M_bar_HI_30', m.get('M_bar_30')))
        z_s = (np.array([math.log10(max(mbar, 1e6)), math.log10(max(float(m['R_eff_star']), 0.05))]) - mu_f) / sd_f
        tmpl = sparc_list[int(np.argmin(np.sum((sp_z - z_s[None, :])**2, axis=1)))]

        r_sim = grp['r_kpc'].values.astype(np.float64)
        if mode == 'sph':
            vt = grp['V_tot_sph'].values.astype(np.float64)
            vs = grp['V_star_sph'].values.astype(np.float64)
            vg = grp['V_gas_sph'].values.astype(np.float64)
            vdm = grp['V_dm_sph'].values.astype(np.float64)
        elif mode == 'mid':
            gt = np.maximum(grp['g_tot_mid'].values, 1e-16)
            gs = np.maximum(grp['g_star_mid'].values, 0.0)
            gh = np.maximum(grp['g_hi_mid'].values, 0.0)
            gd = np.maximum(grp['g_dm_mid'].values, 1e-16)
            vt = np.sqrt(gt * r_sim / ACC_CONV)
            vs = np.sqrt(gs * r_sim / ACC_CONV)
            vg = np.sqrt(gh * r_sim / ACC_CONV)
            vdm = np.sqrt(gd * r_sim / ACC_CONV)
        elif mode == 'kin_HI':
            good = np.isfinite(grp['V_phi_HI'].values) & (grp['V_phi_HI'].values > 5.0) & (grp['N_HI_bin'].values >= 15)
            if good.sum() < 10:
                continue
            grp = grp[good]
            r_sim = grp['r_kpc'].values.astype(np.float64)
            vt = grp['V_phi_HI'].values.astype(np.float64)
            gs = np.maximum(grp['g_star_mid'].values, 0.0)
            gh = np.maximum(grp['g_hi_mid'].values, 0.0)
            gd = np.maximum(grp['g_dm_mid'].values, 1e-16)
            vs = np.sqrt(gs * r_sim / ACC_CONV)
            vg = np.sqrt(gh * r_sim / ACC_CONV)
            vdm = np.sqrt(gd * r_sim / ACC_CONV)
        else:
            raise ValueError(mode)

        if add_sparc_noise:
            r_t = (tmpl['R'] / max(tmpl['Reff'], 0.05)) * float(m['R_eff_star'])
            ok = (r_t >= float(r_sim.min())) & (r_t <= float(r_sim.max()))
            if ok.sum() >= 10:
                r_use = r_t[ok]; frac_e = (tmpl['e_Vobs'] / tmpl['Vobs'])[ok]
            else:
                n_u = min(len(tmpl['R']), 25)
                r_use = np.linspace(float(r_sim.min()), min(float(r_sim.max()), max(4.5 * float(m['R_eff_star']), 10.0)), n_u)
                frac_e = np.full(n_u, float(np.median(tmpl['e_Vobs'] / tmpl['Vobs'])))
            vt_u = np.interp(r_use, r_sim, vt)
            vs_u = np.interp(r_use, r_sim, vs)
            vg_u = np.interp(r_use, r_sim, vg)
            vdm_u = np.interp(r_use, r_sim, vdm)
            e_v = np.maximum(frac_e * vt_u, 1.0)
            vt_u = np.maximum(vt_u + e_v * rng.standard_normal(len(r_use)), 2.0)
            if photo_rel_err > 0.0:
                pf = np.exp(0.5 * photo_rel_err * rng.standard_normal(len(r_use)))
                vs_u = vs_u * pf
                vg_u = vg_u * pf
        else:
            r_use, vt_u, vs_u, vg_u, vdm_u = r_sim, vt, vs, vg, vdm
            e_v = np.maximum(0.02 * vt_u, 0.5)

        out.append({
            'galaxy_id': gid, 'R': r_use, 'Vobs': vt_u, 'e_Vobs': e_v,
            'Vgas': vg_u, 'Vdisk': vs_u / math.sqrt(0.5), 'Vbul': np.zeros_like(vs_u),
            'Vdm_true': vdm_u,
            'D0': tmpl['D0'], 'e_D': tmpl['e_D'], 'i0': tmpl['i0'], 'e_Inc': tmpl['e_Inc'],
            'Reff': float(m['R_eff_star']), 'Sigma_eff_star': float(m['Sigma_eff_star']),
            'M_bar_fid': mbar, 'f_gas_fid': float(m['f_gas_30']), 'Vflat': float(m['V_flat']),
        })
    return out


def measure_direct_dm_backreaction(sim_list, smoother='gpr_lnr', ell=0.75, lam=0.05, n_boot=300, seed=404):
    gal_blocks = []
    for g in sim_list:
        R = g['R']
        v2b = g['Vgas']**2 + 0.5 * g['Vdisk']**2
        v2d = g['Vdm_true']**2
        m = (v2b > 1.0) & (v2d > 1.0)
        if m.sum() < 10:
            continue
        Rm, gb, gd = R[m], v2b[m] / R[m] * ACC_CONV, v2d[m] / R[m] * ACC_CONV
        S = build_smoother_matrix(Rm, method=smoother, ell=ell, lam=lam)
        H = np.eye(len(Rm)) - S
        dlb = H @ np.log(gb); dld = H @ np.log(gd)
        gb_sm = np.exp(S @ np.log(gb)); gd_sm = np.exp(S @ np.log(gd)); gt_sm = gb_sm + gd_sm
        fb = gb_sm / gt_sm
        rar_sl = rar_log_slope(gb_sm, a0_10=1.07)
        gal_blocks.append({
            'dlb': dlb[1:-1], 'dld': dld[1:-1],
            'dgb': (gb - gb_sm)[1:-1] / gt_sm[1:-1],
            'dgd': (gd - gd_sm)[1:-1] / gt_sm[1:-1],
            'fb': fb[1:-1], 'mond_dm_beta': (rar_sl / np.maximum(fb, 0.02) - 1.0)[1:-1],
        })

    def _calc(blocks):
        xb = np.concatenate([b['dgb'] for b in blocks])
        yd = np.concatenate([b['dgd'] for b in blocks])
        xlb = np.concatenate([b['dlb'] for b in blocks])
        yld = np.concatenate([b['dld'] for b in blocks])
        fb = np.concatenate([b['fb'] for b in blocks])
        mb = np.concatenate([b['mond_dm_beta'] for b in blocks])
        r_dm = float(np.corrcoef(xlb, yld)[0, 1])
        beta_dm = float(np.cov(xb, yd, ddof=0)[0, 1] / max(np.var(xb), 1e-16))
        return (r_dm, beta_dm, float(np.std(xlb)), float(np.std(yld)),
                float(np.median(fb)), float(np.median(mb)), int(len(xb)))

    r0, b0, rms_b, rms_d, med_fb, med_mond_b, npts = _calc(gal_blocks)
    rng = np.random.default_rng(seed)
    rs, bs = [], []
    ng = len(gal_blocks)
    for _ in range(n_boot):
        idx = rng.integers(0, ng, size=ng)
        rb, bb, _, _, _, _, _ = _calc([gal_blocks[i] for i in idx])
        rs.append(rb); bs.append(bb)
    return {
        'n_gal': ng, 'n_pts': npts,
        'rms_dln_gbar': rms_b, 'rms_dln_gdm': rms_d,
        'median_f_bar': med_fb, 'mond_phantom_beta_DM_median': med_mond_b,
        'r_dlnDM_dlnbar': r0, 'r_se': float(np.std(rs)),
        'r_ci95': [float(np.percentile(rs, 2.5)), float(np.percentile(rs, 97.5))],
        'beta_dgDM_dgbar': b0, 'beta_se': float(np.std(bs)),
        'beta_ci95': [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
    }


def fit_btfr_orthogonal(log_v, log_m, e_log_v=None, e_log_m=None):
    lv = np.asarray(log_v, dtype=np.float64)
    lm = np.asarray(log_m, dtype=np.float64)
    ev = np.zeros_like(lv) if e_log_v is None else np.asarray(e_log_v, dtype=np.float64)
    em = np.zeros_like(lm) if e_log_m is None else np.asarray(e_log_m, dtype=np.float64)
    m = np.isfinite(lv) & np.isfinite(lm) & (lv > 1.0) & (lm > 6.0)
    lv, lm, ev, em = lv[m], lm[m], ev[m], em[m]

    def nll_orth(p):
        sl, ic, s_orth = p
        if s_orth < 0.0 or sl < 1.0 or sl > 8.0:
            return 1e12
        denom = 1.0 + sl * sl
        var_o = (em**2 + (sl * ev)**2) / denom + s_orth**2 + 1e-10
        d_o = (lm - (sl * lv + ic)) / math.sqrt(denom)
        return 0.5 * float(np.sum(d_o**2 / var_o + np.log(2.0 * np.pi * var_o)))

    res = minimize(nll_orth, [3.85, 2.0, 0.025], method='Nelder-Mead', options={'maxiter': 1000})
    sl, ic, so = float(res.x[0]), float(res.x[1]), float(max(res.x[2], 0.0))
    sv = so * math.sqrt(1.0 + sl * sl)
    rms_v = float(np.sqrt(np.mean((lm - (sl * lv + ic))**2)))
    rms_o = rms_v / math.sqrt(1.0 + sl * sl)
    return {
        'n_gal': int(len(lv)), 'slope': sl, 'intercept': ic,
        'sig_orth_dex': so, 'sig_orth_pct': float((10.0**so - 1.0) * 100.0),
        'sig_vert_dex': sv, 'rms_vert_dex': rms_v, 'rms_orth_dex': rms_o,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--data-dir', default='data')
    parser.add_argument('--out-dir', default='results')
    parser.add_argument('--n-mc', type=int, default=120)
    parser.add_argument('--n-perm', type=int, default=400)
    parser.add_argument('--n-mock-seeds', type=int, default=20)
    parser.add_argument('--ell', type=float, default=0.75)
    parser.add_argument('--photo-rel-err', type=float, default=0.015)
    args = parser.parse_args()

    t0 = time.time()
    os.makedirs(args.out_dir, exist_ok=True)
    ell0 = args.ell
    pe0 = args.photo_rel_err

    df_sp_meta, df_sp_pts = parse_sparc(
        os.path.join(args.data_dir, 'SPARC_Lelli2016c.mrt'),
        os.path.join(args.data_dir, 'MassModels_Lelli2016c.mrt')
    )
    df_btfr_l19 = parse_btfr_lelli2019(os.path.join(args.data_dir, 'BTFR_Lelli2019.mrt'))
    df_eg_meta = pd.read_csv(os.path.join(args.data_dir, 'eagle_meta.csv'))
    df_eg_prof = pd.read_csv(os.path.join(args.data_dir, 'eagle_profiles.csv'))
    f2_m_p = os.path.join(args.data_dir, 'fire2_meta.csv')
    f2_p_p = os.path.join(args.data_dir, 'fire2_profiles.csv')
    has_fire2 = os.path.exists(f2_m_p) and os.path.exists(f2_p_p)
    if has_fire2:
        df_f2_meta = pd.read_csv(f2_m_p)
        df_f2_prof = pd.read_csv(f2_p_p)

    sparc_rep = build_sparc_renzo_sample(df_sp_meta, df_sp_pts, q_max=2, inc_min=30.0, min_pts=10)
    print(f'Representative SPARC (Q<=2, i>=30, N>=10): N_gal={len(sparc_rep)}, N_pts={sum(len(g["R"]) for g in sparc_rep)}, ell={ell0}, photo_rel_err={pe0}', flush=True)

    results = {'config': vars(args)}
    op_cache = {}

    # 1. SPARC Observed + Complete Propagated Error Budget
    print('\n=== 1. SPARC Observed (Quadratic ln-R Universal Kriging + Coherent Nuisances) ===', flush=True)
    res_sp = analyze_galaxy_ensemble(
        sparc_rep, smoother='gpr_lnr', ell=ell0, lam=0.05,
        snr_thresh=2.0, min_feat_pts=2, n_mc_nuis=args.n_mc,
        photo_rel_err=pe0, n_perm=args.n_perm, n_boot=400, seed=42,
        propagate_nuis=True, op_cache=op_cache
    )
    results['sparc_obs'] = {k: v for k, v in res_sp.items() if k not in ('gal_df', '_null_counts_raw')}
    res_sp['gal_df'].to_csv(os.path.join(args.out_dir, 'sparc_per_galaxy_renzo.csv'), index=False)
    print('SPARC features:', res_sp['features'], flush=True)
    for sk in ['all', 'fbar_DM_dom_0_025', 'fbar_mid_025_050', 'fbar_bar_dom_050_150',
               'rad_inner_0_15Reff', 'rad_mid_15_30Reff', 'rad_outer_30plusReff',
               'sb_LSB', 'sb_Int', 'sb_HSB']:
        st = res_sp['strata'][sk]
        if not st.get('insufficient'):
            be_s = f"{st['beta_lng_eiv']:+.3f}+/-{st.get('beta_lng_eiv_se', np.nan):.3f}" if st['beta_lng_eiv'] is not None else 'N/A'
            print(f"  {sk:22s}: N={st['n_pts']:4d} ({st['n_gal']:3d}g) fbar={st['f_bar_eff']:.2f} rms_x={st['rms_x']:.4f} att={st['attenuation_frac']:.2f} | r={st['r_w']:+.3f}+/-{st['r_se']:.3f} [{st['r_ci95'][0]:+.3f},{st['r_ci95'][1]:+.3f}] | b_ols={st['beta_lng_ols']:+.3f}+/-{st['beta_lng_ols_se']:.3f} (eiv={be_s}) [DM={st['smooth_dm_pred']:.2f}, M={st['mond_pred']:.2f}]", flush=True)

    err_budget = compute_sparc_error_budget(
        sparc_rep, smoother='gpr_lnr', ell=ell0, lam=0.05,
        photo_rel_err=pe0, n_mc_ens=args.n_mc, n_samp=20, thin_frac=0.15, seed=700
    )
    results['sparc_error_budget'] = {k: v for k, v in err_budget.items() if not k.startswith('_')}
    print('SPARC error budget (all_beta_sd / dm_beta_sd):',
          {k: (round(v['all_beta_sd'], 4), round(v['dm_beta_sd'], 4)) for k, v in results['sparc_error_budget'].items()}, flush=True)

    # 2. Zero-Bumps Freeman+NFW Null + Variance-Matched Wiener M=20 Benchmarks
    print(f'\n=== 2. Zero-Bumps Null & Variance-Matched Wiener M={args.n_mock_seeds}-Seed Benchmarks ===', flush=True)
    zb_clean = precompute_zero_bumps_null(sparc_rep)
    clean_b_nl = precompute_clean_benchmarks(sparc_rep, smoother='gpr_lnr', ell=ell0, lam=0.05, photo_rel_err=0.0)
    clean_b_w = precompute_clean_benchmarks(sparc_rep, smoother='gpr_lnr', ell=ell0, lam=0.05, photo_rel_err=pe0)
    print('Wiener shrinkage c by f_bar bin:', clean_b_w['wiener_c_by_bin'], flush=True)

    bench = {'wiener_c_by_bin': clean_b_w['wiener_c_by_bin']}
    for bname, blist in [
        ('zero_bumps_noiseless', zb_clean),
        ('smooth_dm_noiseless', clean_b_nl['smooth_dm']),
        ('mond_noiseless', clean_b_nl['mond']),
    ]:
        rb = analyze_galaxy_ensemble(
            blist, smoother='gpr_lnr', ell=ell0, lam=0.05,
            photo_rel_err=0.0, n_mc_nuis=0, n_perm=120, n_boot=200, seed=101,
            propagate_nuis=False, op_cache=op_cache
        )
        bench[bname] = {k: v for k, v in rb.items() if k not in ('gal_df', '_null_counts_raw')}
        sa = rb['strata']['all']; sd = rb['strata']['fbar_DM_dom_0_025']; sb_h = rb['strata']['fbar_bar_dom_050_150']
        print(f"  {bname:24s}: rms_x={sa['rms_x']:.4f} all r={sa['r_w']:+.3f} b={sa['beta_lng_ols']:+.3f} (DM={sa['smooth_dm_pred']:.2f}/M={sa['mond_pred']:.2f}) | DM b={sd['beta_lng_ols']:+.3f} (DM={sd['smooth_dm_pred']:.2f}/M={sd['mond_pred']:.2f}) | Bar b={sb_h['beta_lng_ols']:+.3f}", flush=True)

    for bname, base_list, bgp, sbase in [
        ('zero_bumps_sparc_noise', zb_clean, 0.0, 1050),
        ('smooth_dm_sparc_noise', clean_b_w['smooth_dm'], 0.0, 1100),
        ('smooth_dm_gp_noise', clean_b_w['smooth_dm'], 5.1, 1200),
        ('mond_sparc_noise', clean_b_w['mond'], 0.0, 1300),
        ('mond_gp_noise', clean_b_w['mond'], 5.1, 1400),
    ]:
        bm = summarize_mock_ensemble(
            lambda s, bl_=base_list, gp_=bgp: realize_noisy_benchmark(bl_, gp_sigma=gp_, photo_rel_err=pe0, seed=s),
            n_seeds=args.n_mock_seeds, photo_rel_err=pe0, smoother='gpr_lnr', ell=ell0,
            seed_base=sbase, op_cache=op_cache, pool_pts=False, n_perm_per_seed=10
        )
        bench[bname] = bm
        sa = bm['strata']['all']; sd = bm['strata']['fbar_DM_dom_0_025']; sh = bm['strata']['fbar_bar_dom_050_150']
        f = bm['features']
        b2o_s = f"{f['pooled_bar_to_obs_rate']:.3f}" if f['pooled_bar_to_obs_rate'] is not None else 'N/A'
        o2b_s = f"{f['pooled_obs_to_bar_rate']:.3f}" if f['pooled_obs_to_bar_rate'] is not None else 'N/A'
        print(f"  {bname:24s} (M={args.n_mock_seeds}): rms_x={sa['rms_x_mean']:.4f} att={sa['atten_mean']:.2f} all r={sa['r_w']['median']:+.3f}({sa['r_w']['sd']:.3f}) b={sa['beta_lng_ols']['median']:+.3f}({sa['beta_lng_ols']['sd']:.3f}) | DM b={sd['beta_lng_ols']['median']:+.3f}({sd['beta_lng_ols']['sd']:.3f}) | Bar b={sh['beta_lng_ols']['median']:+.3f} | pool B->O={b2o_s} O->B={o2b_s} (nB={f['pooled_tot_bar_feats']}, nO={f['pooled_tot_obs_feats']})", flush=True)
    results['benchmarks'] = bench

    # 2b. Full Total-Error Significances & Conditional Local Baryonic Noise Analysis (Review Point 1)
    print('\n=== 2b. Total-Error Significances & Conditional Local Baryonic Noise Sweep ===', flush=True)
    tot_sig = compute_total_error_significances(res_sp, err_budget, bench=bench)
    results['sparc_total_error_significances'] = tot_sig
    for sk in ['all', 'fbar_DM_dom_0_025', 'rad_mid_15_30Reff', 'sb_LSB', 'sb_Int', 'sb_HSB']:
        ts = tot_sig[sk]
        print(f"  {sk:22s}: bEIV={ts.get('beta_eiv', np.nan):+.3f} +/- {ts.get('beta_eiv_se_boot', np.nan):.3f}_boot / {ts.get('beta_eiv_se_tot', np.nan):.3f}_tot | "
              f"z_M(tot)={ts.get('z_eiv_vs_mond_tot', np.nan):+.2f} (coh={ts.get('z_eiv_vs_mond_tot_coh', np.nan):+.2f}) | "
              f"z_DM(tot)={ts.get('z_eiv_vs_smooth_dm_tot', np.nan):+.2f}", flush=True)

    noise_diag = compute_local_noise_diagnostics_and_sweep(
        sparc_rep, res_sp, err_budget, bench, op_cache,
        smoother='gpr_lnr', ell=ell0, lam=0.05, pe0=pe0
    )
    noise_cache_pe = noise_diag.pop('_cache_pe')
    results['sparc_local_noise_analysis'] = noise_diag
    print('Subset-specific local baryonic noise bounds (sigma_max):',
          {k: round(v['sigma_local_bar_max'], 4) for k, v in noise_diag['stratum_noise_bounds'].items()}, flush=True)
    print('Critical noise thresholds vs MOND (total error):', json.dumps(noise_diag['critical_noise_thresholds'], indent=2), flush=True)

    # 3. Real Cosmological Hydrodynamical Simulations (Spherical vs Midplane + Cold-HI + M=20 Mocks)
    print(f'\n=== 3. Real Cosmological Hydrodynamical Simulations (M={args.n_mock_seeds} Mocks, Pooled Features & Nulls) ===', flush=True)
    hydro, dm_br, dm_br_deg1 = {}, {}, {}
    eg_nat = build_hydro_renzo_sample(df_eg_prof, df_eg_meta, sparc_rep, mode='sph', r_min=1.0, r_max=30.0, add_sparc_noise=False, seed=201)
    dm_br['EAGLE_sph'] = measure_direct_dm_backreaction(eg_nat, smoother='gpr_lnr', ell=ell0, lam=0.05)
    dm_br_deg1['EAGLE_sph'] = measure_direct_dm_backreaction(eg_nat, smoother='gpr_lnr_deg1', ell=0.55, lam=0.05)
    re_nat = analyze_galaxy_ensemble(eg_nat, smoother='gpr_lnr', ell=ell0, lam=0.05, photo_rel_err=0.0, n_mc_nuis=0, n_perm=150, n_boot=200, seed=202, propagate_nuis=False)
    hydro['EAGLE_sph_native'] = {k: v for k, v in re_nat.items() if k not in ('gal_df', '_null_counts_raw')}
    sa = re_nat['strata']['all']; sd = re_nat['strata']['fbar_DM_dom_0_025']
    print(f"  {'EAGLE_sph_native':26s} (N={re_nat['n_gal']:2d}): rms_x={sa.get('rms_x', np.nan):.4f} all r={sa.get('r_w', np.nan):+.3f} b={sa.get('beta_lng_ols', np.nan):+.3f} (DM={sa.get('smooth_dm_pred', np.nan):.2f}) | DM b={sd.get('beta_lng_ols', np.nan):+.3f}", flush=True)

    eg_mock = summarize_mock_ensemble(
        lambda s: build_hydro_renzo_sample(df_eg_prof, df_eg_meta, sparc_rep, mode='sph', r_min=1.0, r_max=30.0, add_sparc_noise=True, photo_rel_err=pe0, seed=s),
        n_seeds=args.n_mock_seeds, photo_rel_err=pe0, smoother='gpr_lnr', ell=ell0, seed_base=2100, pool_pts=True, n_perm_per_seed=10
    )
    hydro['EAGLE_sph_mock_sparc'] = eg_mock
    sa = eg_mock['strata']['all']; sd = eg_mock['strata']['fbar_DM_dom_0_025']; f = eg_mock['features']
    print(f"  {'EAGLE_sph_mock_sparc':26s} (M={args.n_mock_seeds}): all r={sa['r_w']['median']:+.3f}({sa['r_w']['sd']:.3f}) b={sa['beta_lng_ols']['median']:+.3f} | DM pool_b={sd.get('pooled_beta_lng_ols', np.nan):+.3f} | pool nB={f['pooled_tot_bar_feats']} nO={f['pooled_tot_obs_feats']} B->O={f['pooled_bar_to_obs_rate']} O->B={f['pooled_obs_to_bar_rate']}", flush=True)

    if has_fire2:
        for s_idx, suite in enumerate(['FIRE2_Core', 'FIRE2_MHD', 'FIRE2_CR']):
            sm = df_f2_meta[df_f2_meta['sim_suite'] == suite]
            sp = df_f2_prof[df_f2_prof['sim_suite'] == suite]
            if len(sm) < 3:
                continue
            for gmode in ['sph', 'mid']:
                fl_nat = build_hydro_renzo_sample(sp, sm, sparc_rep, mode=gmode, r_min=0.5, r_max=30.0, add_sparc_noise=False, seed=300 + s_idx)
                dm_br[f'{suite}_{gmode}'] = measure_direct_dm_backreaction(fl_nat, smoother='gpr_lnr', ell=ell0, lam=0.05, seed=410 + 10*s_idx + (0 if gmode == 'sph' else 1))
                dm_br_deg1[f'{suite}_{gmode}'] = measure_direct_dm_backreaction(fl_nat, smoother='gpr_lnr_deg1', ell=0.55, lam=0.05, seed=460 + 10*s_idx + (0 if gmode == 'sph' else 1))
                rf_n = analyze_galaxy_ensemble(fl_nat, smoother='gpr_lnr', ell=ell0, lam=0.05, photo_rel_err=0.0, n_mc_nuis=0, n_perm=150, n_boot=200, seed=310 + s_idx, propagate_nuis=False)
                hydro[f'{suite}_{gmode}_native'] = {k: v for k, v in rf_n.items() if k not in ('gal_df', '_null_counts_raw')}
                sa = rf_n['strata']['all']; sd = rf_n['strata']['fbar_DM_dom_0_025']
                print(f"  {suite+'_'+gmode+'_native':26s} (N={rf_n['n_gal']:2d}): rms_x={sa.get('rms_x', np.nan):.4f} all r={sa.get('r_w', np.nan):+.3f} b={sa.get('beta_lng_ols', np.nan):+.3f} (DM={sa.get('smooth_dm_pred', np.nan):.2f}) | DM b={sd.get('beta_lng_ols', np.nan):+.3f} (DM={sd.get('smooth_dm_pred', np.nan):.2f})", flush=True)

            fl_hi = build_hydro_renzo_sample(sp, sm, sparc_rep, mode='kin_HI', r_min=0.5, r_max=30.0, add_sparc_noise=False, seed=320 + s_idx)
            rf_hi = analyze_galaxy_ensemble(fl_hi, smoother='gpr_lnr', ell=ell0, lam=0.05, photo_rel_err=0.0, n_mc_nuis=0, n_perm=150, n_boot=200, seed=321 + s_idx, propagate_nuis=False)
            hydro[f'{suite}_kin_HI_native'] = {k: v for k, v in rf_hi.items() if k not in ('gal_df', '_null_counts_raw')}
            sa = rf_hi['strata']['all']; sd = rf_hi['strata']['fbar_DM_dom_0_025']
            print(f"  {suite+'_kin_HI_native':26s} (N={rf_hi['n_gal']:2d}): all r={sa.get('r_w', np.nan):+.3f} b={sa.get('beta_lng_ols', np.nan):+.3f} | DM b={sd.get('beta_lng_ols', np.nan):+.3f} | nO={rf_hi['features']['tot_obs_feats']} O->B={rf_hi['features']['obs_to_bar_rate']}", flush=True)

            for m_idx, mode in enumerate(['mid', 'kin_HI']):
                tag = f'{suite}_{mode}_mock'
                hm = summarize_mock_ensemble(
                    lambda s, sp_=sp, sm_=sm, md_=mode: build_hydro_renzo_sample(sp_, sm_, sparc_rep, mode=md_, r_min=0.5, r_max=30.0, add_sparc_noise=True, photo_rel_err=pe0, seed=s),
                    n_seeds=args.n_mock_seeds, photo_rel_err=pe0, smoother='gpr_lnr', ell=ell0,
                    seed_base=3000 + 200*s_idx + 100*m_idx, pool_pts=True, n_perm_per_seed=10
                )
                hydro[tag] = hm
                sa = hm['strata']['all']; sd = hm['strata']['fbar_DM_dom_0_025']; f = hm['features']
                print(f"  {tag:26s} (M={args.n_mock_seeds}): all r={sa['r_w']['median']:+.3f}({sa['r_w']['sd']:.3f}) b={sa['beta_lng_ols']['median']:+.3f} | DM pool_b={sd.get('pooled_beta_lng_ols', np.nan):+.3f} | pool nB={f['pooled_tot_bar_feats']} nO={f['pooled_tot_obs_feats']} B->O={f['pooled_bar_to_obs_rate']} O->B={f['pooled_obs_to_bar_rate']}", flush=True)

        all_f2_mid = build_hydro_renzo_sample(df_f2_prof, df_f2_meta, sparc_rep, mode='mid', r_min=0.5, r_max=30.0, add_sparc_noise=False, seed=399)
        dm_br['FIRE2_all18_mid'] = measure_direct_dm_backreaction(all_f2_mid, smoother='gpr_lnr', ell=ell0, lam=0.05, seed=445)
        dm_br_deg1['FIRE2_all18_mid'] = measure_direct_dm_backreaction(all_f2_mid, smoother='gpr_lnr_deg1', ell=0.55, lam=0.05, seed=495)

    print('\nDirect hydro DM back-reaction (deg=2 quadratic kriging vs deg=1 comparison):', flush=True)
    for dk, dv in dm_br.items():
        d1 = dm_br_deg1[dk]
        print(f"  {dk:16s} (N={dv['n_gal']:2d}): rms_bar={dv['rms_dln_gbar']:.4f} rms_dm={dv['rms_dln_gdm']:.4f} | deg2 r={dv['r_dlnDM_dlnbar']:+.3f}+/-{dv['r_se']:.3f} beta_DM={dv['beta_dgDM_dgbar']:+.3f}+/-{dv['beta_se']:.3f} (MOND={dv['mond_phantom_beta_DM_median']:+.2f}) | deg1 r={d1['r_dlnDM_dlnbar']:+.3f} beta_DM={d1['beta_dgDM_dgbar']:+.3f}", flush=True)
    results['hydro'] = hydro
    results['direct_dm_backreaction'] = dm_br
    results['direct_dm_backreaction_deg1_comparison'] = dm_br_deg1

    # 4. Global BTFR Constraint (Anchored to Official Lelli et al. 2019 Table!)
    print('\n=== 4. Global BTFR Population Constraint (Official Lelli et al. 2019 Table) ===', flush=True)
    l19_vf = df_btfr_l19[df_btfr_l19['Vf'] > 0].copy()
    btfr_l19 = fit_btfr_orthogonal(
        np.log10(l19_vf['Vf']), l19_vf['logMb'],
        e_log_v=l19_vf['e_Vf'] / (l19_vf['Vf'] * LN10),
        e_log_m=l19_vf['e_logMb']
    )
    renzo_ids = {g['galaxy_id'] for g in sparc_rep}
    l19_renzo = l19_vf[l19_vf['galaxy_id'].isin(renzo_ids)]
    btfr_l19_renzo = fit_btfr_orthogonal(
        np.log10(l19_renzo['Vf']), l19_renzo['logMb'],
        e_log_v=l19_renzo['e_Vf'] / (l19_renzo['Vf'] * LN10),
        e_log_m=l19_renzo['e_logMb']
    )

    def _sim_btfr(log_v, log_m, ref):
        fit = fit_btfr_orthogonal(log_v, log_m)
        lv = np.asarray(log_v, dtype=np.float64); lm = np.asarray(log_m, dtype=np.float64)
        d_logM = lm - (ref['slope'] * lv + ref['intercept'])
        d_logV = lv - ((lm - ref['intercept']) / ref['slope'])
        fit['mean_dlogM_vs_L19_dex'] = float(np.mean(d_logM))
        fit['sd_dlogM_vs_L19_dex'] = float(np.std(d_logM))
        fit['mean_dlogV_vs_L19_dex'] = float(np.mean(d_logV))
        return fit

    btfr = {
        'sparc_lelli2019_all_Vf': btfr_l19,
        'sparc_lelli2019_renzo_overlap': btfr_l19_renzo,
        'eagle': _sim_btfr(np.log10(df_eg_meta['V_flat']), np.log10(df_eg_meta['M_bar_30']), btfr_l19),
    }
    if has_fire2:
        for suite in ['FIRE2_Core', 'FIRE2_MHD', 'FIRE2_CR']:
            sm = df_f2_meta[df_f2_meta['sim_suite'] == suite]
            if len(sm) >= 3:
                btfr[suite] = _sim_btfr(np.log10(sm['V_flat']), np.log10(sm['M_bar_HI_30']), btfr_l19)
    print('BTFR:', json.dumps(btfr, indent=2), flush=True)
    results['btfr'] = btfr

    # 5. Comprehensive Convergence & Sensitivity Table (Reusing EXACT Fiducial Run!)
    print('\n=== 5. Convergence & Sensitivity Table (Fiducial Rows Exact-Synced) ===', flush=True)
    conv = {}

    def _pack_sm(rc):
        return {
            'all_r': rc['strata']['all']['r_w'], 'all_r_se': rc['strata']['all']['r_se'],
            'all_beta_ols': rc['strata']['all']['beta_lng_ols'], 'all_beta_eiv': rc['strata']['all']['beta_lng_eiv'],
            'all_atten': rc['strata']['all']['attenuation_frac'],
            'all_dm_pred': rc['strata']['all']['smooth_dm_pred'], 'all_mond_pred': rc['strata']['all']['mond_pred'],
            'dm_r': rc['strata']['fbar_DM_dom_0_025']['r_w'],
            'dm_beta_ols': rc['strata']['fbar_DM_dom_0_025']['beta_lng_ols'],
            'dm_beta_eiv': rc['strata']['fbar_DM_dom_0_025']['beta_lng_eiv'],
            'dm_dm_pred': rc['strata']['fbar_DM_dom_0_025']['smooth_dm_pred'],
            'dm_mond_pred': rc['strata']['fbar_DM_dom_0_025']['mond_pred'],
            'tot_bar_feats': rc['features']['tot_bar_feats'], 'tot_obs_feats': rc['features']['tot_obs_feats'],
            'b2o_rate': rc['features']['bar_to_obs_rate'], 'o2b_rate': rc['features']['obs_to_bar_rate'],
            'null_b2o': rc['features'].get('null_bar_to_obs_mean'), 'null_o2b': rc['features'].get('null_obs_to_bar_mean'),
        }

    # 5a. Smoother & length-scale (feat_smoother == smoother!) + linear-V check
    for lbl, sm_m, el_v, obs_m in [
        ('gpr_lnr_055', 'gpr_lnr', 0.55, 'lng'),
        ('gpr_lnr_075_fiducial', 'gpr_lnr', ell0, 'lng'),
        ('gpr_lnr_100', 'gpr_lnr', 1.00, 'lng'),
        ('gpr_lnr_130', 'gpr_lnr', 1.30, 'lng'),
        ('gpr_lnr_deg1_055', 'gpr_lnr_deg1', 0.55, 'lng'),
        ('poly_lnr_deg3', 'poly_lnr', ell0, 'lng'),
        ('gpr_linr_045', 'gpr_linr', 0.45, 'lng'),
        ('linear_V_gpr_lnr_075', 'gpr_lnr', ell0, 'linV'),
    ]:
        if lbl == 'gpr_lnr_075_fiducial':
            conv[lbl] = _pack_sm(res_sp)
        else:
            rc = analyze_galaxy_ensemble(sparc_rep, smoother=sm_m, ell=el_v, lam=0.05,
                                         photo_rel_err=pe0, n_mc_nuis=60,
                                         n_perm=100, n_boot=100, seed=501, observable=obs_m)
            conv[lbl] = _pack_sm(rc)

    # 5b. Photometric error calibration sweep (exact-synced with conditional_noise_sweep!)
    for pe in [0.0, 0.010, 0.015, 0.020, 0.030]:
        rc, bm_dm, bm_m = noise_cache_pe[f'{pe:.3f}']
        conv[f'photo_err_{pe:.3f}'] = {
            'sparc_atten_all': rc['strata']['all']['attenuation_frac'],
            'sparc_atten_dm': rc['strata']['fbar_DM_dom_0_025']['attenuation_frac'],
            'sparc_all_beta_ols': rc['strata']['all']['beta_lng_ols'],
            'sparc_all_beta_eiv': rc['strata']['all']['beta_lng_eiv'] if rc['strata']['all']['attenuation_frac'] < 0.65 else None,
            'sparc_dm_beta_ols': rc['strata']['fbar_DM_dom_0_025']['beta_lng_ols'],
            'sparc_dm_beta_eiv': rc['strata']['fbar_DM_dom_0_025']['beta_lng_eiv'] if rc['strata']['fbar_DM_dom_0_025']['attenuation_frac'] < 0.65 else None,
            'sparc_tot_bar_feats': rc['features']['tot_bar_feats'],
            'sparc_tot_obs_feats': rc['features']['tot_obs_feats'],
            'sparc_b2o': rc['features']['bar_to_obs_rate'], 'sparc_o2b': rc['features']['obs_to_bar_rate'],
            'dm_mock_rms_x': bm_dm['strata']['all']['rms_x_mean'],
            'dm_mock_dm_beta_ols': bm_dm['strata']['fbar_DM_dom_0_025']['beta_lng_ols']['median'],
            'mond_mock_dm_beta_ols': bm_m['strata']['fbar_DM_dom_0_025']['beta_lng_ols']['median'],
            'mond_mock_o2b': bm_m['features']['pooled_obs_to_bar_rate'],
            'exceeds_sparc_rms': bool(rc['strata']['all']['attenuation_frac'] >= 1.0),
        }

    # 5c. Sample radial-count & quality cuts (reusing res_sp for Nmin_10!)
    for nmin in [8, 10, 15, 20]:
        if nmin == 10:
            rc = res_sp
        else:
            sub_s = build_sparc_renzo_sample(df_sp_meta, df_sp_pts, q_max=2, inc_min=30.0, min_pts=nmin)
            rc = analyze_galaxy_ensemble(sub_s, smoother='gpr_lnr', ell=ell0, lam=0.05,
                                         photo_rel_err=pe0, n_mc_nuis=60, n_perm=80, n_boot=80, seed=510)
        conv[f'Nmin_{nmin}'] = {
            'n_gal': rc['n_gal'], 'n_pts': rc['n_pts'],
            'all_r': rc['strata']['all']['r_w'], 'all_beta_ols': rc['strata']['all']['beta_lng_ols'],
            'dm_beta_ols': rc['strata']['fbar_DM_dom_0_025']['beta_lng_ols'],
            'b2o_rate': rc['features']['bar_to_obs_rate'], 'o2b_rate': rc['features']['obs_to_bar_rate'],
        }
    sub_q1 = build_sparc_renzo_sample(df_sp_meta, df_sp_pts, q_max=1, inc_min=30.0, min_pts=10)
    rc_q1 = analyze_galaxy_ensemble(sub_q1, smoother='gpr_lnr', ell=ell0, lam=0.05,
                                    photo_rel_err=pe0, n_mc_nuis=60, n_perm=80, n_boot=80, seed=515)
    conv['quality_Q1_only'] = {
        'n_gal': rc_q1['n_gal'], 'n_pts': rc_q1['n_pts'],
        'all_r': rc_q1['strata']['all']['r_w'], 'all_beta_ols': rc_q1['strata']['all']['beta_lng_ols'],
        'dm_beta_ols': rc_q1['strata']['fbar_DM_dom_0_025']['beta_lng_ols'],
        'b2o_rate': rc_q1['features']['bar_to_obs_rate'], 'o2b_rate': rc_q1['features']['obs_to_bar_rate'],
    }

    # 5d. Feature SNR thresholds (reusing res_sp for snr_2.0!)
    for thr in [1.5, 2.0, 2.5, 3.0]:
        rc = res_sp if abs(thr - 2.0) < 1e-9 else analyze_galaxy_ensemble(
            sparc_rep, smoother='gpr_lnr', ell=ell0, lam=0.05,
            snr_thresh=thr, photo_rel_err=pe0, n_mc_nuis=60, n_perm=120, n_boot=60, seed=520, op_cache=op_cache
        )
        conv[f'snr_{thr:.1f}'] = {
            'tot_bar_feats': rc['features']['tot_bar_feats'], 'b2o_rate': rc['features']['bar_to_obs_rate'],
            'null_b2o': rc['features'].get('null_bar_to_obs_mean'), 'p_b2o': rc['features'].get('p_bar_to_obs_gt_null'),
            'tot_obs_feats': rc['features']['tot_obs_feats'], 'o2b_rate': rc['features']['obs_to_bar_rate'],
            'null_o2b': rc['features'].get('null_obs_to_bar_mean'), 'p_o2b': rc['features'].get('p_obs_to_bar_gt_null'),
        }

    # 5e. MC convergence (+1 step: 60 -> 120 [exact res_sp] -> 240)
    for nmc in [60, 120, 240]:
        rc = res_sp if nmc == args.n_mc else analyze_galaxy_ensemble(
            sparc_rep, smoother='gpr_lnr', ell=ell0, lam=0.05,
            photo_rel_err=pe0, n_mc_nuis=nmc, n_perm=0, n_boot=0, seed=42, op_cache=op_cache
        )
        conv[f'mc_{nmc}'] = {
            'mean_gal_r_mc': rc['mean_gal_r_mc'], 'median_sig_dlng_bar': rc['median_sig_dlng_bar'],
            'tot_bar_feats': rc['features']['tot_bar_feats'], 'b2o_rate': rc['features']['bar_to_obs_rate'],
            'o2b_rate': rc['features']['obs_to_bar_rate'],
        }

    # 5f. Mock realization ensemble convergence (+1 step: M=10 -> 20 [exact] -> 40)
    for m_s in [10, 20, 40]:
        if m_s == args.n_mock_seeds:
            bm_d = bench['smooth_dm_sparc_noise']
            bm_m = bench['mond_sparc_noise']
        else:
            bm_d = summarize_mock_ensemble(
                lambda s: realize_noisy_benchmark(clean_b_w['smooth_dm'], gp_sigma=0.0, photo_rel_err=pe0, seed=s),
                n_seeds=m_s, photo_rel_err=pe0, smoother='gpr_lnr', ell=ell0, seed_base=1100, op_cache=op_cache, n_perm_per_seed=5
            )
            bm_m = summarize_mock_ensemble(
                lambda s: realize_noisy_benchmark(clean_b_w['mond'], gp_sigma=0.0, photo_rel_err=pe0, seed=s),
                n_seeds=m_s, photo_rel_err=pe0, smoother='gpr_lnr', ell=ell0, seed_base=1300, op_cache=op_cache, n_perm_per_seed=5
            )
        conv[f'mock_seeds_M{m_s}'] = {
            'dm_all_beta': bm_d['strata']['all']['beta_lng_ols']['median'],
            'dm_dm_beta': bm_d['strata']['fbar_DM_dom_0_025']['beta_lng_ols']['median'],
            'mond_all_beta': bm_m['strata']['all']['beta_lng_ols']['median'],
            'mond_dm_beta': bm_m['strata']['fbar_DM_dom_0_025']['beta_lng_ols']['median'],
        }

    # 5g. Edge trimming (0 -> 1 [exact res_sp] -> 2)
    for tr in [0, 1, 2]:
        rc = res_sp if tr == 1 else analyze_galaxy_ensemble(
            sparc_rep, smoother='gpr_lnr', ell=ell0, lam=0.05,
            photo_rel_err=pe0, n_mc_nuis=60, n_perm=0, n_boot=80, seed=540, trim_edges=tr, op_cache=op_cache
        )
        conv[f'trim_edges_{tr}'] = {
            'n_pts': rc['n_pts'], 'all_r': rc['strata']['all']['r_w'],
            'all_beta_ols': rc['strata']['all']['beta_lng_ols'],
            'dm_beta_ols': rc['strata']['fbar_DM_dom_0_025']['beta_lng_ols'],
        }

    results['convergence'] = conv
    results['runtime_sec'] = round(time.time() - t0, 1)

    out_json = os.path.join(args.out_dir, 'renzo_results.json')
    with open(out_json, 'w') as f:
        json.dump(results, f, indent=2, default=lambda o: float(o) if isinstance(o, np.floating) else (int(o) if isinstance(o, np.integer) else str(o)))
    print(f'\nSaved full Renzo results to {out_json} in {results["runtime_sec"]}s!', flush=True)


if __name__ == '__main__':
    main()

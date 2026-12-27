#!/usr/bin/env python3
"""
PC-003198: The Radial Acceleration Relation and Its Intrinsic Scatter in LCDM Disk Galaxy Simulations.

End-to-end reproducible analysis comparing:
  1. Official SPARC late-type disks (Lelli et al. 2016; N=149 Desmond+23/McGaugh+16 cut + Q=1 gold + mass-matched subsets),
  2. Real cosmological hydrodynamical simulations spanning 4 distinct baryonic feedback prescriptions:
     - EAGLE RecalL0025N0752 (N=16 rotation-supported disks, thermal stochastic SN+AGN feedback),
     - FIRE-2 Core (bursty explicit SN feedback),
     - FIRE-2 MHD+ (matched-IC twins with MHD + anisotropic conduction/viscosity),
     - FIRE-2 Cosmic Rays (matched-IC twins with CR diffusion feedback),
     evaluated across spherical gravity, exact midplane disk+halo gravity, and cold-HI gas kinematics,
  3. Matched-N=149 semi-empirical LCDM halo-response ladder (NFW, Cautun+20 AC-NFW, Di Cintio+14 DC14, Read+16 coreNFW)
     to separate finite-sample variance from asymptotic population behavior,
  4. Synthetic zero-scatter (sigma_int=0) and known-scatter (sigma_int=0.060 dex) injection-recovery controls.

All datasets are passed through IDENTICAL SPARC-matched mock observation & joint hierarchical
Bayesian (D, i, L36, Upsilon_d, Upsilon_g, Upsilon_b) marginalization + correlated-noise GP inference.
"""
import os
import sys
import json
import math
import time
import argparse
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from scipy.optimize import minimize_scalar
from scipy.integrate import quad

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rar_inference import (
    parse_sparc, build_sparc_galaxies, rar_func, compute_exact_u_moments,
    fit_fixed_nuisance, fit_joint_hierarchical, fit_per_galaxy_a0_hierarchy,
    joint_log_likelihood, ACC_CONV, KPC_M, KMS_MS, LN10, A0_UNIT
)

G_KPC = 4.30091e-6  # kpc (km/s)^2 / Msun
RHO_CRIT_0 = 126.0  # Msun / kpc^3 (h=0.674)
F_BAR_COSMO = 0.157


# =============================================================================
# 1. Raw Simulation Variance Decomposition & Downward Hook Diagnostics
# =============================================================================

def analyze_raw_sim_suite(df_prof, df_meta, r_min=1.0, r_max=35.0,
                          g_tot_col='g_tot_sph', g_bar_col='g_bar_sph',
                          kind='simple'):
    """Measure true noiseless RAR shape, raw scatter, between- vs within-galaxy variance, and downward hooks."""
    sub = df_prof[(df_prof['r_kpc'] >= r_min) & (df_prof['r_kpc'] <= r_max)].copy()
    sub = sub[np.isfinite(sub[g_tot_col]) & np.isfinite(sub[g_bar_col]) & (sub[g_tot_col] > 0) & (sub[g_bar_col] > 0)]
    if len(sub) == 0:
        return None
    lgo = np.log10(sub[g_tot_col].values)
    gb = sub[g_bar_col].values

    # Fit best a0 (unweighted RMS; low floor 0.005 avoids boundary clipping for depressed HI kinematics)
    res = minimize_scalar(lambda a0: float(np.mean((lgo - np.log10(rar_func(gb, a0, kind=kind)))**2)),
                          bounds=(0.005, 12.0), method='bounded')
    a0_best = float(res.x)
    resid_best = lgo - np.log10(rar_func(gb, a0_best, kind=kind))
    resid_sparc = lgo - np.log10(rar_func(gb, 1.07, kind=kind))

    sub['resid_best'] = resid_best
    sub['resid_sparc'] = resid_sparc
    sub['log_gbar'] = np.log10(gb)

    gal_stats = []
    meta_map = df_meta.set_index('galaxy_id').to_dict('index')
    for gid, grp in sub.groupby('galaxy_id'):
        grp = grp.sort_values('r_kpc')
        rb = grp['resid_best'].values
        rs = grp['resid_sparc'].values
        lgb = grp['log_gbar'].values
        r_arr = grp['r_kpc'].values

        # Non-monotonic downward hook diagnostic:
        # Check if log_gbar rises to an interior maximum at index idx_pk (with at least 2 points inside & outside)
        # and measure delta_hook = resid(inner branch) - resid(outer branch) at matched log_gbar!
        idx_pk = int(np.argmax(lgb))
        has_turnover = (idx_pk >= 2) and (idx_pk <= len(lgb) - 3) and ((lgb[idx_pk] - lgb[0]) > 0.08)
        hook_depth = 0.0
        if has_turnover:
            # Interpolate outer branch resid_sparc at inner branch log_gbar values
            lgb_in = lgb[:idx_pk]; res_in = rs[:idx_pk]
            lgb_out = lgb[idx_pk:]; res_out = rs[idx_pk:]
            # Sort outer branch by ascending log_gbar for interpolation
            ord_o = np.argsort(lgb_out)
            lo_s = lgb_out[ord_o]; ro_s = res_out[ord_o]
            overlap = (lgb_in >= lo_s[0]) & (lgb_in <= lo_s[-1])
            if np.any(overlap):
                interp_out = np.interp(lgb_in[overlap], lo_s, ro_s)
                # Hook depth: minimum (most negative) of inner - outer at matched g_bar
                hook_depth = float(np.min(res_in[overlap] - interp_out))

        m = meta_map.get(gid, {})
        gal_stats.append({
            'galaxy_id': gid, 'n_pts': len(grp),
            'mean_resid_best': float(np.mean(rb)),
            'within_rms_best': float(np.sqrt(np.mean((rb - np.mean(rb))**2))),
            'mean_resid_sparc': float(np.mean(rs)),
            'within_rms_sparc': float(np.sqrt(np.mean((rs - np.mean(rs))**2))),
            'has_turnover': bool(has_turnover),
            'hook_depth': hook_depth,
            'has_hook_010': bool(has_turnover and (hook_depth < -0.10)),
            'Reff': float(m.get('R_eff_star', np.nan)),
            'Sigma_eff_star': float(m.get('Sigma_eff_star', np.nan)),
            'M_bar': float(m.get('M_bar_HI_30', m.get('M_bar_30', np.nan))),
            'M_star': float(m.get('M_star_30', np.nan)),
            'f_gas': float(m.get('f_gas_30', np.nan)),
            'Vflat': float(m.get('V_flat', np.nan)),
            'gamma_dm': float(m.get('gamma_dm_05_2kpc', m.get('gamma_dm_1_3kpc', np.nan))),
        })
    df_gs = pd.DataFrame(gal_stats)
    return {
        'n_gal': len(df_gs), 'n_pts': len(sub),
        'a0_best': a0_best,
        'rms_best': float(np.sqrt(np.mean(resid_best**2))),
        'rms_vs_sparc107': float(np.sqrt(np.mean(resid_sparc**2))),
        'mean_vs_sparc107': float(np.mean(resid_sparc)),
        'between_gal_std': float(df_gs['mean_resid_best'].std(ddof=1)) if len(df_gs) > 1 else 0.0,
        'median_within_rms': float(df_gs['within_rms_best'].median()),
        'mean_within_rms': float(np.sqrt(np.mean(df_gs['within_rms_best']**2))),
        'hook_frac_010': float(df_gs['has_hook_010'].mean()),
        'median_hook_depth': float(df_gs[df_gs['has_turnover']]['hook_depth'].median()) if df_gs['has_turnover'].any() else 0.0,
        'gal_df': df_gs,
    }


def pt_hook_survival(pt_df, resid_col='resid_post', gbar_col='log_gbar_post'):
    """Measure non-monotonic downward hook survival on point-summary table (before vs after MAP nuisance marginalization)."""
    rows = []
    for gid, grp in pt_df.groupby('galaxy_id'):
        grp = grp.sort_values('R')
        if len(grp) < 5:
            continue
        lgb = grp[gbar_col].values
        rs = grp[resid_col].values
        idx_pk = int(np.argmax(lgb))
        has_to = (idx_pk >= 2) and (idx_pk <= len(lgb) - 3) and ((lgb[idx_pk] - lgb[0]) > 0.08)
        depth = 0.0
        if has_to:
            lgb_in, res_in = lgb[:idx_pk], rs[:idx_pk]
            lgb_out, res_out = lgb[idx_pk:], rs[idx_pk:]
            ord_o = np.argsort(lgb_out)
            lo_s, ro_s = lgb_out[ord_o], res_out[ord_o]
            ov = (lgb_in >= lo_s[0]) & (lgb_in <= lo_s[-1])
            if np.any(ov):
                depth = float(np.min(res_in[ov] - np.interp(lgb_in[ov], lo_s, ro_s)))
        rows.append({'has_to': has_to, 'depth': depth, 'has_hook_010': bool(has_to and depth < -0.10)})
    if not rows:
        return {'n_gal': 0, 'turnover_frac': 0.0, 'hook_frac_010': 0.0, 'median_depth': 0.0}
    df = pd.DataFrame(rows)
    return {
        'n_gal': len(df),
        'turnover_frac': float(df['has_to'].mean()),
        'hook_frac_010': float(df['has_hook_010'].mean()),
        'median_depth': float(df[df['has_to']]['depth'].median()) if df['has_to'].any() else 0.0,
    }


def sparc_hook_diagnostic(gals, a0_ref=1.07, kind='simple'):
    """Apply the EXACT SAME non-monotonic downward hook diagnostic to SPARC galaxies."""
    rows = []
    for g in gals:
        gb = 1.0 * g['g_gas_u'] + 0.5 * g['g_disk_u'] + 0.7 * g['g_bul_u']
        m = gb > 0
        if m.sum() < 5:
            continue
        lgb = np.log10(gb[m])
        rs = g['log_gobs_nom'][m] - np.log10(rar_func(gb[m], a0_ref, kind=kind))
        idx_pk = int(np.argmax(lgb))
        has_turnover = (idx_pk >= 2) and (idx_pk <= len(lgb) - 3) and ((lgb[idx_pk] - lgb[0]) > 0.08)
        hook_depth = 0.0
        if has_turnover:
            lgb_in = lgb[:idx_pk]; res_in = rs[:idx_pk]
            lgb_out = lgb[idx_pk:]; res_out = rs[idx_pk:]
            ord_o = np.argsort(lgb_out)
            lo_s = lgb_out[ord_o]; ro_s = res_out[ord_o]
            overlap = (lgb_in >= lo_s[0]) & (lgb_in <= lo_s[-1])
            if np.any(overlap):
                hook_depth = float(np.min(res_in[overlap] - np.interp(lgb_in[overlap], lo_s, ro_s)))
        rows.append({
            'galaxy_id': g['galaxy_id'],
            'M_bar': g['M_bar_fid'], 'Sigma_eff_star': g['Sigma_eff_star'],
            'has_turnover': has_turnover, 'hook_depth': hook_depth,
            'has_hook_010': bool(has_turnover and (hook_depth < -0.10)),
        })
    df = pd.DataFrame(rows)
    return {
        'n_gal': len(df),
        'turnover_frac': float(df['has_turnover'].mean()),
        'hook_frac_010': float(df['has_hook_010'].mean()),
        'hook_frac_lowM': float(df[df['M_bar'] < 1e10]['has_hook_010'].mean()),
        'median_hook_depth': float(df[df['has_turnover']]['hook_depth'].median()) if df['has_turnover'].any() else 0.0,
    }


# =============================================================================
# 2. SPARC-Selection & Radial-Coverage Matching + Mock Observation Generator
# =============================================================================

def match_sparc_templates(sim_meta, sparc_gals, k_nn=5):
    """Find K nearest SPARC templates in standardized (log M_bar, log R_eff, log Sigma_eff) space."""
    sp_feats = np.array([
        [math.log10(max(g['M_bar_fid'], 1e6)),
         math.log10(max(g['Reff'], 0.05)),
         math.log10(max(g['Sigma_eff_star'], 0.05))]
        for g in sparc_gals
    ])
    mu = np.mean(sp_feats, axis=0)
    sd = np.std(sp_feats, axis=0)
    sp_z = (sp_feats - mu) / sd

    mapping = {}
    for _, row in sim_meta.iterrows():
        mbar = row.get('M_bar_HI_30', row.get('M_bar_30'))
        f_sim = np.array([
            math.log10(max(float(mbar), 1e6)),
            math.log10(max(float(row['R_eff_star']), 0.05)),
            math.log10(max(float(row['Sigma_eff_star']), 0.05)),
        ])
        z_sim = (f_sim - mu) / sd
        d2 = np.sum((sp_z - z_sim[None, :])**2, axis=1)
        idx = np.argsort(d2)[:k_nn]
        mapping[row['galaxy_id']] = [sparc_gals[int(i)] for i in idx]
    return mapping


def generate_mock_survey_from_sim(df_prof, df_meta, sparc_gals, rng,
                                  r_min=1.0, r_max=35.0,
                                  mode='sph', k_nn=5,
                                  inject_errors=True, gp_obs_sigma=0.0, gp_obs_ell=1.9,
                                  max_v_frac=0.10):
    """
    Generate ONE SPARC-matched mock survey from a hydrodynamical simulation suite.
    mode:
      - 'sph': g_tot_sph, g_star_sph, g_gas_sph (EAGLE & FIRE-2)
      - 'mid': g_tot_mid, g_star_mid, g_hi_mid (FIRE-2 exact disk midplane gravity + HI+He)
      - 'kin_HI': V_phi_HI^2/R vs g_star_mid + g_hi_mid (FIRE-2 actual cold-HI gas kinematics!)
    """
    mapping = match_sparc_templates(df_meta, sparc_gals, k_nn=k_nn)
    meta_map = df_meta.set_index('galaxy_id').to_dict('index')
    mock_gals = []

    for gid, grp in df_prof.groupby('galaxy_id', sort=True):
        grp = grp.sort_values('r_kpc')
        m = meta_map[gid]
        tmpl = mapping[gid][int(rng.integers(0, len(mapping[gid])))]
        r_sim = grp['r_kpc'].values.astype(np.float64)

        # Map SPARC template normalized radii R/Reff onto simulated galaxy R_eff_star
        r_target = (tmpl['R'] / max(tmpl['Reff'], 0.05)) * float(m['R_eff_star'])
        # Keep within simulation resolved range
        valid_r = (r_target >= r_min) & (r_target <= min(r_max, float(r_sim.max())))
        if valid_r.sum() < 4:
            # Fallback: use SPARC radial count spaced across [r_min, min(r_max, 5*Reff)]
            n_fb = max(6, min(len(tmpl['R']), 25))
            r_hi = min(r_max, float(r_sim.max()), max(4.5 * float(m['R_eff_star']), 8.0))
            r_target = np.linspace(r_min, r_hi, n_fb)
            frac_ev_tmpl = np.full(n_fb, float(np.median(tmpl['e_Vobs'] / tmpl['Vobs'])))
        else:
            r_target = r_target[valid_r]
            frac_ev_tmpl = (tmpl['e_Vobs'] / tmpl['Vobs'])[valid_r]

        # Interpolate true accelerations
        if mode == 'sph':
            g_tot_t = np.interp(r_target, r_sim, grp['g_tot_sph'].values)
            if 'g_star_sph' in grp.columns:
                g_st_arr = grp['g_star_sph'].values
                g_gs_arr = grp['g_gas_sph'].values
            else:
                g_st_arr = (grp['V_star_sph'].values ** 2) / r_sim * ACC_CONV
                g_gs_arr = (grp['V_gas_sph'].values ** 2) / r_sim * ACC_CONV
            g_st_t = np.interp(r_target, r_sim, g_st_arr)
            g_gs_t = np.interp(r_target, r_sim, g_gs_arr)
        elif mode == 'mid':
            g_tot_t = np.interp(r_target, r_sim, grp['g_tot_mid'].values)
            g_st_t = np.interp(r_target, r_sim, grp['g_star_mid'].values)
            g_gs_t = np.interp(r_target, r_sim, grp['g_hi_mid'].values)
        elif mode == 'kin_HI':
            # Only radii where cold HI rotation curve is well-sampled (N_HI_bin >= 15 and V_phi_HI > 5)
            good_hi = np.isfinite(grp['V_phi_HI'].values) & (grp['V_phi_HI'].values > 5.0) & (grp['N_HI_bin'].values >= 15)
            if good_hi.sum() < 4:
                continue
            r_hi_s = r_sim[good_hi]
            v_hi_s = grp['V_phi_HI'].values[good_hi]
            in_hi = (r_target >= max(r_min, float(r_hi_s.min()))) & (r_target <= float(r_hi_s.max()))
            if in_hi.sum() < 4:
                n_fb = max(5, min(len(r_target), 20))
                r_target = np.linspace(max(r_min, float(r_hi_s.min())), float(r_hi_s.max()), n_fb)
                frac_ev_tmpl = np.full(n_fb, float(np.median(tmpl['e_Vobs'] / tmpl['Vobs'])))
            else:
                r_target = r_target[in_hi]
                frac_ev_tmpl = frac_ev_tmpl[in_hi]
            v_rot_t = np.interp(r_target, r_hi_s, v_hi_s)
            g_tot_t = (v_rot_t ** 2) / r_target * ACC_CONV
            g_st_t = np.interp(r_target, r_sim, grp['g_star_mid'].values)
            g_gs_t = np.interp(r_target, r_sim, grp['g_hi_mid'].values)
        else:
            raise ValueError(mode)

        good = (g_tot_t > 1e-15) & ((g_st_t + g_gs_t) > 1e-15)
        if good.sum() < 4:
            continue
        r_target = r_target[good]; frac_ev_tmpl = frac_ev_tmpl[good]
        g_tot_t = g_tot_t[good]; g_st_t = g_st_t[good]; g_gs_t = g_gs_t[good]
        v_true = np.sqrt(g_tot_t * r_target / ACC_CONV)

        # Observational errors & coherent nuisance draws matching the SPARC template
        D0 = float(tmpl['D0']); eD = float(tmpl['e_D'])
        i0 = float(tmpl['i0']); ei = float(tmpl['e_Inc'])
        sig_ln_L = float(tmpl['sig_ln_L'])

        if inject_errors:
            # Draw true-vs-nominal distance D_true / D_obs from Nt(1, eD/D0; >0.05) and i_true from Nt(i0, ei; 1..179 deg)
            # aligned with compute_exact_u_moments (symmetric across edge-on i0 = 90 deg!)
            ratio_D = 1.0 + (eD / D0) * rng.standard_normal()
            while ratio_D <= 0.05:
                ratio_D = 1.0 + (eD / D0) * rng.standard_normal()
            i_true = i0 + ei * rng.standard_normal()
            while i_true <= 1.0 or i_true >= 179.0:
                i_true = i0 + ei * rng.standard_normal()

            # True stellar M/L (Lognormal(-0.72346, 0.24622)) & gas calibration (Lognormal(-0.005, 0.10))
            mld_true = math.exp(-0.72346 + 0.24622 * rng.standard_normal())
            mlg_true = math.exp(-0.005 + 0.10 * rng.standard_normal())
            L_ratio = max(0.5, 1.0 + sig_ln_L * rng.standard_normal())
            # Unit-M/L baryonic accelerations (distance-independent in surface brightness / flux space):
            g_disk_u = g_st_t / (mld_true * L_ratio)
            g_gas_u = g_gs_t / mlg_true

            # Physically separate distance error into nominal radius R_nom = r_true / ratio_D
            # and inclination error into nominal speed V_nom = v_true * sin(i_true) / sin(i0)
            # so g_obs_nom = V_nom^2 / R_nom = g_tot_t * ratio_D * (sin(i_true)/sin(i0))^2 (Desmond Eq. 9)
            r_nom = r_target / ratio_D
            v_nom_base = v_true * (math.sin(math.radians(i_true)) / math.sin(math.radians(i0)))
            sig_v = np.maximum(frac_ev_tmpl * v_nom_base, 0.5)
            noise_v = sig_v * rng.standard_normal(len(r_nom))
            if gp_obs_sigma > 0.0:
                dR = r_nom[:, None] - r_nom[None, :]
                K = (gp_obs_sigma**2) * np.exp(-0.5 * (dR / gp_obs_ell)**2) + 1e-6 * np.eye(len(r_nom))
                L = np.linalg.cholesky(K)
                noise_v += L @ rng.standard_normal(len(r_nom))
            v_obs_meas = np.maximum(v_nom_base + noise_v, 2.0)
            # Apply the EXACT same eV/V <= max_v_frac cut as SPARC!
            keep = (sig_v / v_obs_meas) <= max_v_frac
            if keep.sum() < 4:
                continue
            r_nom = r_nom[keep]; v_obs_meas = v_obs_meas[keep]; sig_v = sig_v[keep]
            g_disk_u = g_disk_u[keep]; g_gas_u = g_gas_u[keep]
            g_obs_nom = (v_obs_meas ** 2) / r_nom * ACC_CONV
            reff_nom = float(m['R_eff_star']) / ratio_D
        else:
            # Noiseless mock (still on exact SPARC-matched radial grid with SPARC template error weights)
            g_disk_u = g_st_t / 0.5
            g_gas_u = g_gs_t / 1.0
            r_nom = r_target
            v_obs_meas = v_true
            sig_v = np.maximum(frac_ev_tmpl * v_true, 0.5)
            g_obs_nom = g_tot_t
            reff_nom = float(m['R_eff_star'])

        mu_u, sig_u = compute_exact_u_moments(D0, eD, i0, ei)
        mbar = float(m.get('M_bar_HI_30', m.get('M_bar_30')))
        mock_gals.append({
            'galaxy_id': gid,
            'R': r_nom, 'Vobs': v_obs_meas, 'e_Vobs': sig_v,
            'g_obs_nom': g_obs_nom, 'log_gobs_nom': np.log10(g_obs_nom),
            'sig_log_gobs': (2.0 / LN10) * (sig_v / v_obs_meas),
            'g_gas_u': g_gas_u, 'g_disk_u': g_disk_u, 'g_bul_u': np.zeros_like(g_disk_u),
            'has_bul': False,
            'D0': D0, 'e_D': eD, 'i0': i0, 'e_Inc': ei,
            'L0': tmpl['L0'], 'e_L36': tmpl['e_L36'], 'sig_ln_L': sig_ln_L,
            'mu_u': mu_u, 'sig_u_lin': sig_u,
            'Reff': reff_nom, 'Rdisk': reff_nom / 1.678,
            'SBeff': float(m['Sigma_eff_star']) * 2.0,
            'Sigma_eff_star': float(m['Sigma_eff_star']),
            'M_bar_fid': mbar, 'M_star_fid': float(m['M_star_30']),
            'f_gas_fid': float(m['f_gas_30']), 'Vflat': float(m['V_flat']), 'Q': 1,
        })
    return mock_gals


# =============================================================================
# 3. Synthetic Calibration Controls & Large-N=149 Semi-Empirical LCDM Ladder
# =============================================================================

def generate_synthetic_rar_mock(sparc_gals, rng, a0_true=1.07, sig_int_true=0.0, kind='simple'):
    """Generate exact SPARC-structure mock from pure RAR with known (a0_true, sig_int_true)."""
    out = []
    for g in sparc_gals:
        D0, eD, i0, ei = g['D0'], g['e_D'], g['i0'], g['e_Inc']
        D_t = D0 + eD * rng.standard_normal()
        while D_t <= 0.05 * D0: D_t = D0 + eD * rng.standard_normal()
        i_t = i0 + ei * rng.standard_normal()
        while i_t <= 1.0 or i_t >= 179.0: i_t = i0 + ei * rng.standard_normal()
        L_r = max(0.5, 1.0 + g['sig_ln_L'] * rng.standard_normal())
        mld_t = math.exp(-0.72346 + 0.24622 * rng.standard_normal())
        mlg_t = math.exp(-0.005 + 0.10 * rng.standard_normal())
        mlb_t = math.exp(-0.38699 + 0.24622 * rng.standard_normal()) if g['has_bul'] else 0.7

        gb_t = mlg_t * g['g_gas_u'] + L_r * (mld_t * g['g_disk_u'] + mlb_t * g['g_bul_u'])
        if np.any(gb_t <= 1e-16):
            continue
        lgo_t = np.log10(rar_func(gb_t, a0_true, kind=kind)) + sig_int_true * rng.standard_normal(len(gb_t))
        ratio_D = D_t / D0
        r_nom = g['R'] / ratio_D
        v_true = np.sqrt((10.0 ** lgo_t) * g['R'] / ACC_CONV)
        v_nom_clean = v_true * (math.sin(math.radians(i_t)) / math.sin(math.radians(i0)))
        v_obs = np.maximum(v_nom_clean + g['e_Vobs'] * rng.standard_normal(len(gb_t)), 2.0)
        g_obs_nom = (v_obs ** 2) / r_nom * ACC_CONV
        gg = dict(g)
        gg['R'] = r_nom
        gg['Reff'] = g['Reff'] / ratio_D
        gg['Vobs'] = v_obs
        gg['g_obs_nom'] = g_obs_nom
        gg['log_gobs_nom'] = np.log10(g_obs_nom)
        gg['sig_log_gobs'] = (2.0 / LN10) * (g['e_Vobs'] / v_obs)
        out.append(gg)
    return out


def invert_moster13_m200(m_star):
    """Invert z=0 Moster et al. (2013) SMHM relation to get median M200 for given M_star."""
    N0, logM1, beta, gamma = 0.0351, 11.590, 1.376, 0.608
    def log_ms(lmh):
        x = 10.0 ** (lmh - logM1)
        return lmh + math.log10(2.0 * N0 / (x**(-beta) + x**gamma))
    target = math.log10(max(m_star, 1e6))
    # Monotonic bisection over logM200 in [9.0, 14.5]
    lo, hi = 9.0, 14.5
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if log_ms(mid) < target:
            lo = mid
        else:
            hi = mid
    return 10.0 ** (0.5 * (lo + hi))


def halo_g_dm(r_kpc, M200, c200, M_bar_enc, Reff, M_star, prescription='NFW'):
    """Exact spherical DM gravitational acceleration g_DM(r) [m/s^2] for 4 LCDM halo prescriptions."""
    R200 = (3.0 * M200 / (4.0 * math.pi * 200.0 * RHO_CRIT_0)) ** (1.0 / 3.0)
    rs = R200 / c200
    f_c = math.log(1.0 + c200) - c200 / (1.0 + c200)
    x = r_kpc / rs
    M_nfw = (1.0 - F_BAR_COSMO) * M200 * (np.log(1.0 + x) - x / (1.0 + x)) / f_c

    if prescription == 'NFW':
        M_dm = M_nfw
    elif prescription == 'AC_NFW':
        # Cautun et al. (2020) MNRAS 494, 4291 EAGLE/APOSTLE adiabatic contraction formula
        M_tot_dmo = M_nfw / (1.0 - F_BAR_COSMO)
        eta_bar = np.clip(M_bar_enc / np.maximum(F_BAR_COSMO * M_tot_dmo, 1e4), 0.0, 30.0)
        factor = 0.45 + 0.38 * ((eta_bar + 1.16) ** 0.53)
        M_dm = M_nfw * factor
    elif prescription == 'coreNFW':
        # Read et al. (2016) MNRAS 459, 2573 coreNFW: maximal core for M*/M200 > 1e-4, suppressed at high M*/M200
        rc = 1.75 * max(Reff, 0.3)
        X = math.log10(max(M_star / M200, 1e-5))
        # Core efficiency peaks at X ~ -2.5 (dwarfs/sub-L*) and drops at massive spirals (X > -1.6) & ultra-faints
        n_core = float(np.clip(math.exp(-0.5 * ((X + 2.55) / 0.75)**2), 0.05, 0.95))
        M_dm = M_nfw * (np.tanh(r_kpc / rc) ** n_core)
    elif prescription == 'DC14':
        # Di Cintio et al. (2014) MNRAS 441, 2986 exact (alpha, beta, gamma) profile vs X = log10(M*/M200)
        X = float(np.clip(math.log10(max(M_star / M200, 1e-5)), -4.1, -1.3))
        alpha = 2.94 - math.log10((10.0**(X + 2.33))**(-1.08) + (10.0**(X + 2.33))**2.29)
        beta = 4.23 + 1.34 * X + 0.26 * X * X
        gamma = min(1.0, -0.06 + math.log10((10.0**(X + 2.56))**(-0.68) + (10.0**(X + 2.56))))
        c_dc = c200 * (1.0 + 3e-5 * math.exp(3.4 * (X + 4.5)))
        r_m2 = R200 / c_dc
        rs_dc = r_m2 * (((2.0 - gamma) / max(beta - 2.0, 0.1)) ** (-1.0 / alpha))
        # Numerical integration of rho(r) * r^2 on fine log grid up to R200
        rg = np.geomspace(min(0.02, float(r_kpc.min()) * 0.5), R200, 400)
        u = rg / rs_dc
        integrand = (rg**2) / ((u**gamma) * ((1.0 + u**alpha) ** ((beta - gamma) / alpha)))
        # Cumulative trapezoid
        dr = np.diff(rg)
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (integrand[:-1] + integrand[1:]) * dr)])
        M_dm = (1.0 - F_BAR_COSMO) * M200 * np.interp(r_kpc, rg, cum) / cum[-1]
    else:
        raise ValueError(prescription)

    return G_KPC * M_dm / (r_kpc ** 2) * ACC_CONV


def generate_semiempirical_lcdm_mock(sparc_gals, rng, prescription='NFW', inject_errors=True):
    """Build large-N=149 SPARC-matched semi-empirical LCDM mock survey under specified halo feedback response."""
    out = []
    for g in sparc_gals:
        D0, eD, i0, ei = g['D0'], g['e_D'], g['i0'], g['e_Inc']
        # Draw true baryonic M/L around fiducial
        mld_t = math.exp(-0.72346 + 0.24622 * rng.standard_normal()) if inject_errors else 0.5
        mlg_t = math.exp(-0.005 + 0.10 * rng.standard_normal()) if inject_errors else 1.0
        mlb_t = math.exp(-0.38699 + 0.24622 * rng.standard_normal()) if (inject_errors and g['has_bul']) else 0.7
        L_r = max(0.5, 1.0 + g['sig_ln_L'] * rng.standard_normal()) if inject_errors else 1.0

        gb_t = mlg_t * g['g_gas_u'] + L_r * (mld_t * g['g_disk_u'] + mlb_t * g['g_bul_u'])
        if np.any(gb_t <= 1e-16):
            continue
        M_star_t = g['M_star_fid'] * (mld_t / 0.5) * L_r
        M200_med = invert_moster13_m200(M_star_t)
        # Cosmological SMHM scatter in M200 at fixed M_star (~0.18 dex)
        M200 = M200_med * (10.0 ** (0.18 * rng.standard_normal()))
        # Dutton & Maccio (2014) Planck c200-M200 with 0.11 dex scatter
        log_c_med = 0.905 - 0.101 * math.log10(M200 / (1e12 / 0.671))
        c200 = 10.0 ** (log_c_med + 0.11 * rng.standard_normal())

        M_bar_enc = gb_t * (g['R'] ** 2) / (G_KPC * ACC_CONV)
        g_dm_t = halo_g_dm(g['R'], M200, c200, M_bar_enc, g['Reff'], M_star_t, prescription=prescription)
        g_tot_t = gb_t + g_dm_t

        if inject_errors:
            D_t = D0 + eD * rng.standard_normal()
            while D_t <= 0.05 * D0: D_t = D0 + eD * rng.standard_normal()
            i_t = i0 + ei * rng.standard_normal()
            while i_t <= 1.0 or i_t >= 179.0: i_t = i0 + ei * rng.standard_normal()
            ratio_D = D_t / D0
            r_nom = g['R'] / ratio_D
            v_true = np.sqrt(g_tot_t * g['R'] / ACC_CONV)
            v_clean = v_true * (math.sin(math.radians(i_t)) / math.sin(math.radians(i0)))
            v_obs = np.maximum(v_clean + g['e_Vobs'] * rng.standard_normal(len(gb_t)), 2.0)
            g_obs_nom = (v_obs ** 2) / r_nom * ACC_CONV
            reff_nom = g['Reff'] / ratio_D
        else:
            r_nom = g['R']
            reff_nom = g['Reff']
            v_obs = np.sqrt(g_tot_t * g['R'] / ACC_CONV)
            g_obs_nom = g_tot_t

        gg = dict(g)
        gg['R'] = r_nom
        gg['Reff'] = reff_nom
        gg['Vobs'] = v_obs
        gg['g_obs_nom'] = g_obs_nom
        gg['log_gobs_nom'] = np.log10(g_obs_nom)
        gg['sig_log_gobs'] = (2.0 / LN10) * (g['e_Vobs'] / v_obs)
        out.append(gg)
    return out


# =============================================================================
# 4. Residual Correlation Analysis with Galaxy-Block Bootstrap CIs
# =============================================================================

def residual_correlations_bootstrap(pt_df, gal_df, resid_col='resid_fix', n_boot=600, seed=42, cluster_col='galaxy_id'):
    """
    Compute Spearman rho and OLS slope d(resid)/d(log10 X) for galaxy structural properties
    (Reff, M_bar, Sigma_eff, f_gas, R/Reff) using GALAXY-LEVEL BLOCK BOOTSTRAP 95% CIs
    clustered on `cluster_col` (the true underlying unique galaxy ID) so neither points within a
    galaxy nor repeated mock realizations of the same simulated halo ever inflate significance!
    """
    rng = np.random.default_rng(seed)
    c_col = cluster_col if cluster_col in pt_df.columns else 'galaxy_id'
    gids = pt_df[c_col].unique()
    n_g = len(gids)
    # Pre-split point indices by cluster_col for fast block resampling
    pt_df = pt_df.copy()
    pt_df['log_Reff'] = np.log10(np.maximum(pt_df['Reff'].values, 0.05))
    pt_df['log_Mbar'] = np.log10(np.maximum(pt_df['M_bar_fid'].values, 1e6))
    pt_df['log_SBeff'] = np.log10(np.maximum(pt_df['Sigma_eff_star'].values, 0.05))
    pt_df['log_R_Reff'] = np.log10(np.maximum(pt_df['R_over_Reff'].values, 0.05))
    by_g = {gid: grp for gid, grp in pt_df.groupby(c_col)}

    props = ['log_Reff', 'log_Mbar', 'log_SBeff', 'f_gas_fid', 'log_R_Reff']
    res = {}

    def calc_stats(df_sub, pcol):
        x = df_sub[pcol].values; y = df_sub[resid_col].values
        m = np.isfinite(x) & np.isfinite(y)
        if m.sum() < 8 or np.std(x[m]) < 1e-8:
            return np.nan, np.nan
        xm, ym = x[m], y[m]
        slope = float(np.cov(xm, ym, ddof=0)[0, 1] / np.var(xm))
        rho = float(spearmanr(xm, ym).statistic)
        return slope, rho

    # Observed values
    for p in props:
        sl, rh = calc_stats(pt_df, p)
        res[p] = {'slope': sl, 'rho': rh, 'slopes_b': [], 'rhos_b': []}

    for _ in range(n_boot):
        draw_g = rng.choice(gids, size=n_g, replace=True)
        dfb = pd.concat([by_g[g] for g in draw_g if g in by_g], ignore_index=True)
        for p in props:
            sl, rh = calc_stats(dfb, p)
            res[p]['slopes_b'].append(sl); res[p]['rhos_b'].append(rh)

    out = {}
    for p in props:
        sb = np.array([v for v in res[p]['slopes_b'] if np.isfinite(v)])
        rb = np.array([v for v in res[p]['rhos_b'] if np.isfinite(v)])
        out[p] = {
            'slope': res[p]['slope'],
            'slope_se': float(np.std(sb)) if len(sb) > 5 else np.nan,
            'slope_ci95': [float(np.percentile(sb, 2.5)), float(np.percentile(sb, 97.5))] if len(sb) > 5 else [np.nan, np.nan],
            'rho': res[p]['rho'],
            'rho_ci95': [float(np.percentile(rb, 2.5)), float(np.percentile(rb, 97.5))] if len(rb) > 5 else [np.nan, np.nan],
        }
    return out


# =============================================================================
# 5. Main End-to-End Orchestrator
# =============================================================================

def run_mc_mock_suite(name, df_prof, df_meta, sparc_gals, n_mc=20,
                      r_min=1.0, r_max=35.0, mode='sph', kind='simple',
                      k_nn=5, gp_obs_sigma=0.0, seed=101):
    """Run M_MC independent SPARC-matched mock realizations through IDENTICAL fixed + joint inference."""
    rng = np.random.default_rng(seed)
    a0_fix_l, rms_fix_l, sig_eiv_l = [], [], []
    a0_j_l, sig_j_l, sig_gp_l = [], [], []
    per_gal_a0_sd_ind, per_gal_beta_ind = [], []
    per_gal_a0_sd_gp, per_gal_beta_gp = [], []
    all_pt_fix, all_pt_post = [], []
    all_gal_sum = []

    for m_i in range(n_mc):
        mgals = generate_mock_survey_from_sim(
            df_prof, df_meta, sparc_gals, rng,
            r_min=r_min, r_max=r_max, mode=mode, k_nn=k_nn,
            inject_errors=True, gp_obs_sigma=gp_obs_sigma
        )
        if len(mgals) < 3:
            continue
        ff = fit_fixed_nuisance(mgals, kind=kind)
        fj = fit_joint_hierarchical(mgals, kind=kind, n_grid=0, compute_summaries=(m_i < 5))
        a0_fix_l.append(ff['a0_rms']); rms_fix_l.append(ff['rms_tot']); sig_eiv_l.append(ff['sigma_int_eiv'])
        a0_j_l.append(fj['a0_hat']); sig_j_l.append(fj['sig_int_hat'])
        # Save first 5 realizations' points/galaxies for pooled residual correlation audit
        # Preserve `cluster_id` = TRUE underlying simulated galaxy_id so bootstrap clusters on N_sim halos!
        if m_i < 5:
            pt = fj['pt_summary'].copy()
            pt['cluster_id'] = pt['galaxy_id']
            pt['galaxy_id'] = pt['galaxy_id'] + f'_m{m_i}'
            gs = fj['gal_summary'].copy()
            gs['cluster_id'] = gs['galaxy_id']
            gs['galaxy_id'] = gs['galaxy_id'] + f'_m{m_i}'
            all_pt_fix.append(pt); all_gal_sum.append(gs)
        # Run GP joint & per-galaxy a0 hierarchy on first 5 realizations (fast)
        if m_i < 5:
            fgp = fit_joint_hierarchical(mgals, kind=kind, gp_sigma=5.1, gp_ell=1.9, n_grid=0, compute_summaries=False)
            sig_gp_l.append(fgp['sig_int_hat'])
            hi = fit_per_galaxy_a0_hierarchy(mgals, kind=kind, gp_sigma=0.0)
            hg = fit_per_galaxy_a0_hierarchy(mgals, kind=kind, gp_sigma=5.1, gp_ell=1.9)
            per_gal_a0_sd_ind.append(hi['sigma_log_a0']); per_gal_beta_ind.append(hi['beta_SB'])
            per_gal_a0_sd_gp.append(hg['sigma_log_a0']); per_gal_beta_gp.append(hg['beta_SB'])

    # Also noiseless on exact SPARC-matched radial grids
    rng_nl = np.random.default_rng(seed + 999)
    nl_gals = generate_mock_survey_from_sim(
        df_prof, df_meta, sparc_gals, rng_nl,
        r_min=r_min, r_max=r_max, mode=mode, k_nn=k_nn, inject_errors=False
    )
    nl_fix = fit_fixed_nuisance(nl_gals, kind=kind) if len(nl_gals) >= 2 else {}
    nl_j = fit_joint_hierarchical(nl_gals, kind=kind, n_grid=0, compute_summaries=False) if len(nl_gals) >= 2 else {}

    res = {
        'suite': name, 'mode': mode, 'r_min': r_min, 'n_mc': len(a0_j_l),
        'n_gal_sim': int(df_meta['galaxy_id'].nunique()),
        'noiseless_a0': float(nl_fix.get('a0_rms', np.nan)),
        'noiseless_rms': float(nl_fix.get('rms_tot', np.nan)),
        'noiseless_joint_sig_int': float(nl_j.get('sig_int_hat', np.nan)),
        'mock_a0_fix_med': float(np.median(a0_fix_l)),
        'mock_rms_fix_med': float(np.median(rms_fix_l)),
        'mock_rms_fix_iqr': [float(np.percentile(rms_fix_l, 16)), float(np.percentile(rms_fix_l, 84))],
        'mock_sig_eiv_med': float(np.median(sig_eiv_l)),
        'mock_a0_joint_med': float(np.median(a0_j_l)),
        'mock_a0_joint_16_84': [float(np.percentile(a0_j_l, 16)), float(np.percentile(a0_j_l, 84))],
        'mock_sig_int_joint_med': float(np.median(sig_j_l)),
        'mock_sig_int_joint_mean': float(np.mean(sig_j_l)),
        'mock_sig_int_joint_sd': float(np.std(sig_j_l)),
        'mock_sig_int_joint_16_84': [float(np.percentile(sig_j_l, 16)), float(np.percentile(sig_j_l, 84))],
        'mock_sig_int_gp_med': float(np.median(sig_gp_l)) if sig_gp_l else np.nan,
        'mock_sigma_log_a0_ind_med': float(np.median(per_gal_a0_sd_ind)) if per_gal_a0_sd_ind else np.nan,
        'mock_sigma_log_a0_gp_med': float(np.median(per_gal_a0_sd_gp)) if per_gal_a0_sd_gp else np.nan,
        'mock_beta_SB_ind_med': float(np.median(per_gal_beta_ind)) if per_gal_beta_ind else np.nan,
        'mock_beta_SB_gp_med': float(np.median(per_gal_beta_gp)) if per_gal_beta_gp else np.nan,
    }
    if all_pt_fix:
        pt_cat = pd.concat(all_pt_fix, ignore_index=True)
        gs_cat = pd.concat(all_gal_sum, ignore_index=True)
        res['resid_corr_fix'] = residual_correlations_bootstrap(pt_cat, gs_cat, 'resid_fix', n_boot=400, seed=seed, cluster_col='cluster_id')
        res['resid_corr_post'] = residual_correlations_bootstrap(pt_cat, gs_cat, 'resid_post', n_boot=400, seed=seed+1, cluster_col='cluster_id')
        res['hooks_fix'] = pt_hook_survival(pt_cat, 'resid_fix', 'log_gbar_fix')
        res['hooks_post'] = pt_hook_survival(pt_cat, 'resid_post', 'log_gbar_post')
    nl_rms = res['noiseless_rms']
    if np.isfinite(nl_rms) and nl_rms > 1e-4:
        res['nuisance_absorption_frac'] = float(1.0 - (res['mock_sig_int_joint_med'] / nl_rms) ** 2)
    else:
        res['nuisance_absorption_frac'] = float('nan')
    return res


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--data-dir', default='submission/PC-003198/data')
    parser.add_argument('--out-dir', default='submission/PC-003198/results')
    parser.add_argument('--n-mc', type=int, default=20)
    parser.add_argument('--quick', action='store_true')
    args = parser.parse_args()

    t0 = time.time()
    os.makedirs(args.out_dir, exist_ok=True)
    n_mc = 6 if args.quick else args.n_mc

    # -------------------------------------------------------------------------
    # Load SPARC, EAGLE, FIRE-2
    # -------------------------------------------------------------------------
    df_sp_meta, df_sp_pts = parse_sparc(
        os.path.join(args.data_dir, 'SPARC_Lelli2016c.mrt'),
        os.path.join(args.data_dir, 'MassModels_Lelli2016c.mrt')
    )
    sparc_149 = build_sparc_galaxies(df_sp_meta, df_sp_pts, q_max=2, inc_min=30.0, max_v_frac=0.10)
    sparc_q1 = build_sparc_galaxies(df_sp_meta, df_sp_pts, q_max=1, inc_min=30.0, max_v_frac=0.10)
    sparc_q3 = build_sparc_galaxies(df_sp_meta, df_sp_pts, q_max=3, inc_min=30.0, max_v_frac=0.10)

    df_eg_meta = pd.read_csv(os.path.join(args.data_dir, 'eagle_meta.csv'))
    df_eg_prof = pd.read_csv(os.path.join(args.data_dir, 'eagle_profiles.csv'))

    f2_meta_path = os.path.join(args.data_dir, 'fire2_meta.csv')
    f2_prof_path = os.path.join(args.data_dir, 'fire2_profiles.csv')
    has_fire2 = os.path.exists(f2_meta_path) and os.path.exists(f2_prof_path)
    if has_fire2:
        df_f2_meta = pd.read_csv(f2_meta_path)
        df_f2_prof = pd.read_csv(f2_prof_path)
        print(f'Loaded FIRE-2: {len(df_f2_meta)} galaxies across suites {df_f2_meta["sim_suite"].value_counts().to_dict()}', flush=True)

    results = {'meta': {'n_mc': n_mc, 'sparc_n_gal': len(sparc_149), 'sparc_n_pts': sum(len(g['R']) for g in sparc_149)}}

    # -------------------------------------------------------------------------
    # A. SPARC Benchmarks & Mass-Matched Subsets
    # -------------------------------------------------------------------------
    print('\n=== A. SPARC Benchmarks ===', flush=True)
    sp_fix_sim = fit_fixed_nuisance(sparc_149, kind='simple')
    sp_fix_mls = fit_fixed_nuisance(sparc_149, kind='mls')
    sp_j_sim = fit_joint_hierarchical(sparc_149, kind='simple', n_grid=11)
    sp_j_mls = fit_joint_hierarchical(sparc_149, kind='mls', n_grid=11, compute_summaries=False)
    sp_j_gp = fit_joint_hierarchical(sparc_149, kind='simple', gp_sigma=5.1, gp_ell=1.9, n_grid=11, compute_summaries=False)
    sp_j_q1 = fit_joint_hierarchical(sparc_q1, kind='simple', n_grid=11, compute_summaries=False)
    sp_j_q3 = fit_joint_hierarchical(sparc_q3, kind='simple', n_grid=11, compute_summaries=False)

    # Mass-matched SPARC subsets matching EAGLE [5.9e8, 3e10] and FIRE-2 [1e8, 1.5e11]
    sparc_m_eagle = [g for g in sparc_149 if 5.9e8 <= g['M_bar_fid'] <= 3.0e10]
    sparc_m_fire2 = [g for g in sparc_149 if 1.0e8 <= g['M_bar_fid'] <= 1.5e11]
    sp_j_me = fit_joint_hierarchical(sparc_m_eagle, kind='simple', n_grid=11, compute_summaries=False)
    sp_j_mf = fit_joint_hierarchical(sparc_m_fire2, kind='simple', n_grid=11, compute_summaries=False)
    sp_h_ind = fit_per_galaxy_a0_hierarchy(sparc_149, kind='simple', gp_sigma=0.0)
    sp_h_gp = fit_per_galaxy_a0_hierarchy(sparc_149, kind='simple', gp_sigma=5.1, gp_ell=1.9)

    sp_rc_fix = residual_correlations_bootstrap(sp_j_sim['pt_summary'], sp_j_sim['gal_summary'], 'resid_fix', n_boot=600)
    sp_rc_post = residual_correlations_bootstrap(sp_j_sim['pt_summary'], sp_j_sim['gal_summary'], 'resid_post', n_boot=600)
    # Low-acc gas-dominated subset (Sosna 2026 regime)
    pt_low = sp_j_sim['pt_summary'][(sp_j_sim['pt_summary']['log_gbar_fix'] < -10.5) & (sp_j_sim['pt_summary']['f_gas_fid'] > 0.5)]
    gs_low = sp_j_sim['gal_summary'][sp_j_sim['gal_summary']['galaxy_id'].isin(pt_low['galaxy_id'].unique())]
    sp_rc_low_fix = residual_correlations_bootstrap(pt_low, gs_low, 'resid_fix', n_boot=600)
    sp_rc_low_post = residual_correlations_bootstrap(pt_low, gs_low, 'resid_post', n_boot=600)
    sp_hooks = sparc_hook_diagnostic(sparc_149, a0_ref=sp_j_sim['a0_hat'], kind='simple')
    sp_hooks_post = pt_hook_survival(sp_j_sim['pt_summary'], 'resid_post', 'log_gbar_post')

    results['sparc'] = {
        'fixed_simple': sp_fix_sim, 'fixed_mls': sp_fix_mls,
        'joint_simple': {k: v for k, v in sp_j_sim.items() if k not in ('gal_summary', 'pt_summary')},
        'joint_mls': {k: v for k, v in sp_j_mls.items() if k not in ('gal_summary', 'pt_summary')},
        'joint_gp': {k: v for k, v in sp_j_gp.items() if k not in ('gal_summary', 'pt_summary')},
        'joint_q1': {k: v for k, v in sp_j_q1.items() if k not in ('gal_summary', 'pt_summary')},
        'joint_q3': {k: v for k, v in sp_j_q3.items() if k not in ('gal_summary', 'pt_summary')},
        'joint_mass_matched_eagle': {k: v for k, v in sp_j_me.items() if k not in ('gal_summary', 'pt_summary')},
        'joint_mass_matched_fire2': {k: v for k, v in sp_j_mf.items() if k not in ('gal_summary', 'pt_summary')},
        'per_gal_a0_ind': {k: v for k, v in sp_h_ind.items() if k != 'per_gal'},
        'per_gal_a0_gp': {k: v for k, v in sp_h_gp.items() if k != 'per_gal'},
        'resid_corr_fix': sp_rc_fix, 'resid_corr_post': sp_rc_post,
        'resid_corr_lowacc_gas_fix': sp_rc_low_fix, 'resid_corr_lowacc_gas_post': sp_rc_low_post,
        'hooks': sp_hooks, 'hooks_post_map': sp_hooks_post,
    }
    print(f"SPARC Simple joint: a0={sp_j_sim['a0_mean']:.4f}+/-{sp_j_sim['a0_sd']:.4f}, sig_int={sp_j_sim['sig_int_mean']:.4f}+/-{sp_j_sim['sig_int_sd']:.4f}", flush=True)
    print(f"SPARC Q=1 joint:    a0={sp_j_q1['a0_mean']:.4f}+/-{sp_j_q1['a0_sd']:.4f}, sig_int={sp_j_q1['sig_int_mean']:.4f}+/-{sp_j_q1['sig_int_sd']:.4f}", flush=True)
    print(f"SPARC mass-EAGLE:   N={sp_j_me['n_gal']}, a0={sp_j_me['a0_mean']:.4f}, sig_int={sp_j_me['sig_int_mean']:.4f}", flush=True)
    print(f"SPARC hooks: {sp_hooks}", flush=True)

    # -------------------------------------------------------------------------
    # B. Synthetic Injection-Recovery Calibration (Zero-scatter & 0.060 dex)
    # -------------------------------------------------------------------------
    print('\n=== B. Synthetic Injection-Recovery Controls ===', flush=True)
    calib = {}
    for sig_true in [0.0, 0.035, 0.060]:
        rng_c = np.random.default_rng(500 + int(sig_true * 1000))
        a0s, sigs, rmss = [], [], []
        for _ in range(min(n_mc, 6)):
            mg = generate_synthetic_rar_mock(sparc_149, rng_c, a0_true=1.07, sig_int_true=sig_true, kind='simple')
            ff = fit_fixed_nuisance(mg, kind='simple')
            fj = fit_joint_hierarchical(mg, kind='simple', n_grid=0, compute_summaries=False)
            a0s.append(fj['a0_hat']); sigs.append(fj['sig_int_hat']); rmss.append(ff['rms_tot'])
        calib[f'sig_{sig_true:.3f}'] = {
            'sig_true': sig_true,
            'a0_rec_med': float(np.median(a0s)), 'a0_rec_sd': float(np.std(a0s)),
            'sig_rec_med': float(np.median(sigs)), 'sig_rec_sd': float(np.std(sigs)),
            'rms_fix_med': float(np.median(rmss)),
        }
        print(f"  True sig={sig_true:.3f} -> rec a0={np.median(a0s):.4f}+/-{np.std(a0s):.4f}, rec sig={np.median(sigs):.4f}+/-{np.std(sigs):.4f}, fixed rms={np.median(rmss):.4f}", flush=True)
    results['calibration'] = calib

    # -------------------------------------------------------------------------
    # C. Hydrodynamical Simulations: EAGLE RecalL0025N0752 & FIRE-2 (Core/MHD/CR)
    # -------------------------------------------------------------------------
    print('\n=== C. Hydrodynamical Simulation Suites ===', flush=True)
    raw_hydro = {}
    mock_hydro = {}

    raw_eg = analyze_raw_sim_suite(df_eg_prof, df_eg_meta, r_min=1.0, r_max=35.0, g_tot_col='g_tot_sph', g_bar_col='g_bar_sph', kind='simple')
    raw_hydro['EAGLE_Recal25_sph'] = {k: v for k, v in raw_eg.items() if k != 'gal_df'}
    mock_eg = run_mc_mock_suite('EAGLE_Recal25', df_eg_prof, df_eg_meta, sparc_149, n_mc=n_mc, r_min=1.0, r_max=35.0, mode='sph', kind='simple', seed=201)
    mock_hydro['EAGLE_Recal25_sph'] = mock_eg
    print(f"EAGLE_Recal25 (N=16): raw a0={raw_eg['a0_best']:.3f}, raw_rms={raw_eg['rms_best']:.4f} (between={raw_eg['between_gal_std']:.4f}, within={raw_eg['mean_within_rms']:.4f}) | mock joint a0={mock_eg['mock_a0_joint_med']:.3f}, sig_int={mock_eg['mock_sig_int_joint_med']:.4f} (16-84% {mock_eg['mock_sig_int_joint_16_84']})", flush=True)

    if has_fire2:
        # Explicit fixed deterministic integer seeds (zero PYTHONHASHSEED dependence!)
        SUITE_MODE_SEEDS = {
            'FIRE2_Core_sph': 301, 'FIRE2_Core_mid': 302, 'FIRE2_Core_kin_HI': 303,
            'FIRE2_MHD_sph': 311,  'FIRE2_MHD_mid': 312,  'FIRE2_MHD_kin_HI': 313,
            'FIRE2_CR_sph': 321,   'FIRE2_CR_mid': 322,   'FIRE2_CR_kin_HI': 323,
        }
        for suite in ['FIRE2_Core', 'FIRE2_MHD', 'FIRE2_CR']:
            sm = df_f2_meta[df_f2_meta['sim_suite'] == suite].copy()
            sp = df_f2_prof[df_f2_prof['sim_suite'] == suite].copy()
            if len(sm) == 0:
                continue
            for mode, gt_c, gb_c in [('sph', 'g_tot_sph', 'g_bar_sph'),
                                     ('mid', 'g_tot_mid', 'g_bar_hi_mid'),
                                     ('kin_HI', None, None)]:
                tag = f'{suite}_{mode}'
                if mode != 'kin_HI':
                    r_info = analyze_raw_sim_suite(sp, sm, r_min=0.5, r_max=35.0, g_tot_col=gt_c, g_bar_col=gb_c, kind='simple')
                    raw_hydro[tag] = {k: v for k, v in r_info.items() if k != 'gal_df'}
                else:
                    # Build raw kinematic HI table
                    sp_hi = sp[np.isfinite(sp['V_phi_HI']) & (sp['V_phi_HI'] > 5.0) & (sp['N_HI_bin'] >= 15)].copy()
                    sp_hi['g_hi_kin'] = (sp_hi['V_phi_HI'].values ** 2) / sp_hi['r_kpc'].values * ACC_CONV
                    r_info = analyze_raw_sim_suite(sp_hi, sm, r_min=0.5, r_max=35.0, g_tot_col='g_hi_kin', g_bar_col='g_bar_hi_mid', kind='simple')
                    raw_hydro[tag] = {k: v for k, v in r_info.items() if k != 'gal_df'} if r_info else {}
                m_info = run_mc_mock_suite(suite, sp, sm, sparc_149, n_mc=n_mc, r_min=0.5, r_max=35.0, mode=mode, kind='simple', seed=SUITE_MODE_SEEDS[tag])
                mock_hydro[tag] = m_info
                print(f"{tag:22s} (N={len(sm):2d}): raw a0={raw_hydro[tag].get('a0_best', np.nan):.3f}, raw_rms={raw_hydro[tag].get('rms_best', np.nan):.4f} (within={raw_hydro[tag].get('mean_within_rms', np.nan):.4f}) | mock joint a0={m_info['mock_a0_joint_med']:.3f}, sig_int={m_info['mock_sig_int_joint_med']:.4f} [{m_info['mock_sig_int_joint_16_84'][0]:.4f}-{m_info['mock_sig_int_joint_16_84'][1]:.4f}]", flush=True)

        # Explicit check excluding dispersion-dominated m11e_core (kappa_gas = 0.22) from FIRE2_Core_kin_HI
        sm_c7 = df_f2_meta[(df_f2_meta['sim_suite'] == 'FIRE2_Core') & (df_f2_meta['galaxy_id'] != 'm11e_core')].copy()
        sp_c7 = df_f2_prof[(df_f2_prof['sim_suite'] == 'FIRE2_Core') & (df_f2_prof['galaxy_id'] != 'm11e_core')].copy()
        sp_c7_hi = sp_c7[np.isfinite(sp_c7['V_phi_HI']) & (sp_c7['V_phi_HI'] > 5.0) & (sp_c7['N_HI_bin'] >= 15)].copy()
        sp_c7_hi['g_hi_kin'] = (sp_c7_hi['V_phi_HI'].values ** 2) / sp_c7_hi['r_kpc'].values * ACC_CONV
        r_c7 = analyze_raw_sim_suite(sp_c7_hi, sm_c7, r_min=0.5, r_max=35.0, g_tot_col='g_hi_kin', g_bar_col='g_bar_hi_mid', kind='simple')
        raw_hydro['FIRE2_Core_kin_HI_no_m11e'] = {k: v for k, v in r_c7.items() if k != 'gal_df'}
        m_c7 = run_mc_mock_suite('FIRE2_Core_no_m11e', sp_c7, sm_c7, sparc_149, n_mc=n_mc, r_min=0.5, r_max=35.0, mode='kin_HI', kind='simple', seed=304)
        mock_hydro['FIRE2_Core_kin_HI_no_m11e'] = m_c7
        print(f"{'FIRE2_Core_kin_HI_no_m11e':26s} (N={len(sm_c7):2d}): raw a0={r_c7['a0_best']:.3f}, raw_rms={r_c7['rms_best']:.4f} | mock joint a0={m_c7['mock_a0_joint_med']:.3f}, sig_int={m_c7['mock_sig_int_joint_med']:.4f} [{m_c7['mock_sig_int_joint_16_84'][0]:.4f}-{m_c7['mock_sig_int_joint_16_84'][1]:.4f}]", flush=True)

        # Matched-IC 3-way feedback triplet comparison (pure feedback effect, zero IC variance!)
        triplet_rows = []
        bases = sorted(df_f2_meta['halo_base'].unique())
        for hb in bases:
            sub_m = df_f2_meta[df_f2_meta['halo_base'] == hb]
            if set(sub_m['sim_suite']) >= {'FIRE2_Core', 'FIRE2_MHD', 'FIRE2_CR'}:
                for suite in ['FIRE2_Core', 'FIRE2_MHD', 'FIRE2_CR']:
                    rm = sub_m[sub_m['sim_suite'] == suite].iloc[0]
                    rp = df_f2_prof[(df_f2_prof['halo_base'] == hb) & (df_f2_prof['sim_suite'] == suite)]
                    r_mid = analyze_raw_sim_suite(rp, sub_m[sub_m['sim_suite'] == suite], r_min=0.5, r_max=25.0, g_tot_col='g_tot_mid', g_bar_col='g_bar_hi_mid', kind='simple')
                    gs_row = r_mid['gal_df'].iloc[0]
                    # Kinematic deficit log10(g_HI / g_tot_mid) where HI is present
                    rp_hi = rp[(rp['r_kpc'] >= 0.5) & (rp['r_kpc'] <= 25.0) & np.isfinite(rp['V_phi_HI']) & (rp['V_phi_HI'] > 5.0) & (rp['N_HI_bin'] >= 15)]
                    if len(rp_hi) >= 3:
                        g_hi_k = (rp_hi['V_phi_HI'].values**2) / rp_hi['r_kpc'].values * ACC_CONV
                        kin_bias = float(np.median(np.log10(g_hi_k / rp_hi['g_tot_mid'].values)))
                    else:
                        kin_bias = np.nan
                    triplet_rows.append({
                        'halo_base': hb, 'sim_suite': suite, 'feedback': rm['feedback'],
                        'M_star_30': float(rm['M_star_30']), 'M_HIHe_30': float(rm['M_HIHe_30']),
                        'R_eff_star': float(rm['R_eff_star']), 'Sigma_eff_star': float(rm['Sigma_eff_star']),
                        'V_flat': float(rm['V_flat']), 'kappa_gas': float(rm['kappa_gas']),
                        'gamma_dm_05_2kpc': float(rm['gamma_dm_05_2kpc']),
                        'mean_resid_vs_107': float(gs_row['mean_resid_sparc']),
                        'within_rms': float(gs_row['within_rms_sparc']),
                        'hook_depth': float(gs_row['hook_depth']),
                        'has_hook_010': bool(gs_row['has_hook_010']),
                        'kin_HI_bias_dex': kin_bias,
                    })
        df_trip = pd.DataFrame(triplet_rows)
        df_trip.to_csv(os.path.join(args.out_dir, 'matched_ic_triplets.csv'), index=False)
        results['matched_ic_triplets'] = triplet_rows
        print(f'\nMatched-IC 3-way feedback triplets ({len(df_trip)//3} halos):', flush=True)
        if len(df_trip) > 0:
            print(df_trip[['halo_base', 'sim_suite', 'M_star_30', 'gamma_dm_05_2kpc', 'mean_resid_vs_107', 'within_rms', 'hook_depth', 'kin_HI_bias_dex']].to_string(index=False), flush=True)

    results['raw_hydro'] = raw_hydro
    results['mock_hydro'] = mock_hydro

    # -------------------------------------------------------------------------
    # D. Large-N=149 Semi-Empirical LCDM Feedback Ladder (Population Variance Control)
    # -------------------------------------------------------------------------
    print('\n=== D. Large-N=149 Semi-Empirical LCDM Feedback Ladder ===', flush=True)
    LADDER_SEEDS = {'NFW': 701, 'AC_NFW': 702, 'DC14': 703, 'coreNFW': 704}
    ladder = {}
    for pres in ['NFW', 'AC_NFW', 'DC14', 'coreNFW']:
        rng_l = np.random.default_rng(LADDER_SEEDS[pres])
        # Noiseless true population
        nl = generate_semiempirical_lcdm_mock(sparc_149, rng_l, prescription=pres, inject_errors=False)
        ff_nl = fit_fixed_nuisance(nl, kind='simple')
        # Compute within- vs between-galaxy variance in noiseless population
        g_means, g_withins = [], []
        for g in nl:
            gb = g['g_gas_u'] + 0.5 * g['g_disk_u'] + 0.7 * g['g_bul_u']
            r = g['log_gobs_nom'] - np.log10(rar_func(gb, ff_nl['a0_rms'], kind='simple'))
            g_means.append(float(np.mean(r)))
            g_withins.append(float(np.sqrt(np.mean((r - np.mean(r))**2))))
        # Mock observed realizations
        a0_js, sig_js, rms_fs, a0_fs, sig_gps = [], [], [], [], []
        hi_sds, hi_bs, hg_sds, hg_bs = [], [], [], []
        pt_save, gs_save = None, None
        n_lad = min(n_mc, 5)
        for mi in range(n_lad):
            mg = generate_semiempirical_lcdm_mock(sparc_149, rng_l, prescription=pres, inject_errors=True)
            ff = fit_fixed_nuisance(mg, kind='simple')
            fj = fit_joint_hierarchical(mg, kind='simple', n_grid=0, compute_summaries=(mi == 0))
            a0_fs.append(ff['a0_rms']); rms_fs.append(ff['rms_tot'])
            a0_js.append(fj['a0_hat']); sig_js.append(fj['sig_int_hat'])
            if mi == 0:
                pt_save = fj['pt_summary']; gs_save = fj['gal_summary']
                fgp = fit_joint_hierarchical(mg, kind='simple', gp_sigma=5.1, gp_ell=1.9, n_grid=0, compute_summaries=False)
                sig_gps.append(fgp['sig_int_hat'])
                hi = fit_per_galaxy_a0_hierarchy(mg, kind='simple', gp_sigma=0.0)
                hg = fit_per_galaxy_a0_hierarchy(mg, kind='simple', gp_sigma=5.1, gp_ell=1.9)
                hi_sds.append(hi['sigma_log_a0']); hi_bs.append(hi['beta_SB'])
                hg_sds.append(hg['sigma_log_a0']); hg_bs.append(hg['beta_SB'])

        f_abs = 1.0 - (float(np.median(sig_js)) / max(ff_nl['rms_tot'], 1e-4))**2
        ladder[pres] = {
            'noiseless_a0': ff_nl['a0_rms'], 'noiseless_rms': ff_nl['rms_tot'],
            'noiseless_between_std': float(np.std(g_means)),
            'noiseless_within_rms': float(np.sqrt(np.mean(np.array(g_withins)**2))),
            'mock_a0_fix_med': float(np.median(a0_fs)), 'mock_rms_fix_med': float(np.median(rms_fs)),
            'mock_a0_joint_med': float(np.median(a0_js)),
            'mock_sig_int_joint_med': float(np.median(sig_js)),
            'mock_sig_int_joint_sd': float(np.std(sig_js)),
            'nuisance_absorption_frac': float(f_abs),
            'mock_sig_int_gp': float(sig_gps[0]),
            'sigma_log_a0_ind': float(hi_sds[0]), 'beta_SB_ind': float(hi_bs[0]),
            'sigma_log_a0_gp': float(hg_sds[0]), 'beta_SB_gp': float(hg_bs[0]),
            'resid_corr_fix': residual_correlations_bootstrap(pt_save, gs_save, 'resid_fix', n_boot=400, seed=77),
            'resid_corr_post': residual_correlations_bootstrap(pt_save, gs_save, 'resid_post', n_boot=400, seed=78),
        }
        print(f"  LCDM {pres:8s} (N=149): raw a0={ff_nl['a0_rms']:.3f}, raw_rms={ff_nl['rms_tot']:.4f} (bet={np.std(g_means):.4f}, wit={np.sqrt(np.mean(np.array(g_withins)**2)):.4f}) | mock joint a0={np.median(a0_js):.3f}, sig_int={np.median(sig_js):.4f} (f_abs={f_abs:.2f})", flush=True)
    results['semiempirical_ladder'] = ladder

    # -------------------------------------------------------------------------
    # E. Convergence & Sensitivity Tables (One Step Beyond Relied-On Values!)
    # -------------------------------------------------------------------------
    print('\n=== E. Convergence & Sensitivity Tables ===', flush=True)
    conv = {}
    # E1: Laplace vs IS (N_IS = 128, 512, 2048) on SPARC
    a0_opt, sig_opt = sp_j_sim['a0_hat'], sp_j_sim['sig_int_hat']
    ll_lap = joint_log_likelihood(sparc_149, a0_opt, sig_opt, kind='simple', use_is=False)
    is_checks = {}
    for nis in [128, 512, 2048]:
        ll_i = joint_log_likelihood(sparc_149, a0_opt, sig_opt, kind='simple', use_is=True, n_is=nis)
        is_checks[f'IS_{nis}'] = {'ll': ll_i, 'diff_per_gal': (ll_i - ll_lap) / len(sparc_149)}
    conv['laplace_vs_IS'] = {'laplace_ll': ll_lap, **is_checks}

    # E2: Posterior grid resolution (7x7, 11x11 [fiducial], 15x15 [+1 step beyond]) + exact 2D Hessian on SPARC
    grid_conv = {
        'hessian_exact': {
            'a0_mean': sp_j_sim['a0_hat'], 'a0_sd': sp_j_sim['a0_sd_hess'],
            'sig_mean': sp_j_sim['sig_int_hat'], 'sig_sd': sp_j_sim['sig_int_sd_hess'],
        },
        'grid_11': {
            'a0_mean': sp_j_sim['a0_mean'], 'a0_sd': sp_j_sim['a0_sd'],
            'sig_mean': sp_j_sim['sig_int_mean'], 'sig_sd': sp_j_sim['sig_int_sd'],
        },
    }
    for ng in [7, 15]:
        fj_g = fit_joint_hierarchical(sparc_149, kind='simple', n_grid=ng, compute_summaries=False)
        grid_conv[f'grid_{ng}'] = {'a0_mean': fj_g['a0_mean'], 'a0_sd': fj_g['a0_sd'], 'sig_mean': fj_g['sig_int_mean'], 'sig_sd': fj_g['sig_int_sd']}
    conv['grid_resolution'] = grid_conv

    # E3: SPARC eV/V cut sensitivity (0.05, 0.10, 0.20)
    ev_conv = {}
    for evc in [0.05, 0.10, 0.20]:
        gs_c = build_sparc_galaxies(df_sp_meta, df_sp_pts, q_max=2, inc_min=30.0, max_v_frac=evc)
        fj_c = fit_joint_hierarchical(gs_c, kind='simple', n_grid=0, compute_summaries=False)
        ev_conv[f'eV_{evc:.2f}'] = {'n_gal': fj_c['n_gal'], 'n_pts': fj_c['n_pts'], 'a0_hat': fj_c['a0_hat'], 'sig_int_hat': fj_c['sig_int_hat']}
    conv['sparc_ev_cut'] = ev_conv

    # E4: Inner radial cutoff sensitivity on EAGLE & FIRE-2 Core (r_min = 0.5, 1.0, 1.5, 2.0 kpc)
    rmin_conv = {}
    for rm in [0.5, 1.0, 1.5, 2.0]:
        re_r = analyze_raw_sim_suite(df_eg_prof, df_eg_meta, r_min=rm, r_max=35.0, g_tot_col='g_tot_sph', g_bar_col='g_bar_sph', kind='simple')
        me_r = run_mc_mock_suite('EAGLE_rmin', df_eg_prof, df_eg_meta, sparc_149, n_mc=min(n_mc, 10), r_min=rm, r_max=35.0, mode='sph', kind='simple', seed=400+int(rm*10))
        entry = {'eagle_raw_a0': re_r['a0_best'], 'eagle_raw_rms': re_r['rms_best'], 'eagle_mock_sig_int': me_r['mock_sig_int_joint_med']}
        if has_fire2:
            sm_c = df_f2_meta[df_f2_meta['sim_suite'] == 'FIRE2_Core']
            sp_c = df_f2_prof[df_f2_prof['sim_suite'] == 'FIRE2_Core']
            rf_r = analyze_raw_sim_suite(sp_c, sm_c, r_min=rm, r_max=35.0, g_tot_col='g_tot_mid', g_bar_col='g_bar_hi_mid', kind='simple')
            mf_r = run_mc_mock_suite('FIRE2_rmin', sp_c, sm_c, sparc_149, n_mc=min(n_mc, 10), r_min=rm, r_max=35.0, mode='mid', kind='simple', seed=450+int(rm*10))
            entry.update({'fire2_raw_a0': rf_r['a0_best'], 'fire2_raw_rms': rf_r['rms_best'], 'fire2_mock_sig_int': mf_r['mock_sig_int_joint_med']})
        rmin_conv[f'rmin_{rm:.1f}'] = entry
    conv['rmin_sensitivity'] = rmin_conv

    # E5: Mock realization count convergence (M_MC = 10, 20, 40) on EAGLE (one step BEYOND relied-on M=20!)
    mc_conv = {}
    for mm in ([5, 10] if args.quick else [10, 20, 40]):
        me_m = run_mc_mock_suite('EAGLE_mc', df_eg_prof, df_eg_meta, sparc_149, n_mc=mm, r_min=1.0, r_max=35.0, mode='sph', kind='simple', seed=888)
        mc_conv[f'M_{mm}'] = {
            'a0_med': me_m['mock_a0_joint_med'], 'sig_int_med': me_m['mock_sig_int_joint_med'],
            'sig_int_mean': me_m['mock_sig_int_joint_mean'], 'sig_int_sd': me_m['mock_sig_int_joint_sd'],
        }
    conv['mc_realizations_eagle'] = mc_conv

    # E6: Nearest-neighbor matching sensitivity K_nn = 3, 5, 10 on EAGLE
    knn_conv = {}
    for kk in [3, 5, 10]:
        me_k = run_mc_mock_suite('EAGLE_knn', df_eg_prof, df_eg_meta, sparc_149, n_mc=min(n_mc, 12), r_min=1.0, r_max=35.0, mode='sph', kind='simple', k_nn=kk, seed=910)
        knn_conv[f'K_{kk}'] = {'a0_med': me_k['mock_a0_joint_med'], 'sig_int_med': me_k['mock_sig_int_joint_med']}
    conv['knn_matching_eagle'] = knn_conv

    # E7: MLS vs Simple IF check on EAGLE & FIRE-2 Core
    if_conv = {}
    me_mls = run_mc_mock_suite('EAGLE_mls', df_eg_prof, df_eg_meta, sparc_149, n_mc=min(n_mc, 12), r_min=1.0, r_max=35.0, mode='sph', kind='mls', seed=920)
    if_conv['EAGLE_mls'] = {'a0_med': me_mls['mock_a0_joint_med'], 'sig_int_med': me_mls['mock_sig_int_joint_med']}
    if has_fire2:
        sm_c = df_f2_meta[df_f2_meta['sim_suite'] == 'FIRE2_Core']
        sp_c = df_f2_prof[df_f2_prof['sim_suite'] == 'FIRE2_Core']
        mf_mls = run_mc_mock_suite('FIRE2_mls', sp_c, sm_c, sparc_149, n_mc=min(n_mc, 12), r_min=0.5, r_max=35.0, mode='mid', kind='mls', seed=925)
        if_conv['FIRE2_Core_mls'] = {'a0_med': mf_mls['mock_a0_joint_med'], 'sig_int_med': mf_mls['mock_sig_int_joint_med']}
    conv['interpolating_func'] = if_conv

    results['convergence'] = conv
    results['runtime_sec'] = round(time.time() - t0, 1)

    out_json = os.path.join(args.out_dir, 'rar_results.json')
    with open(out_json, 'w') as f:
        json.dump(results, f, indent=2, default=lambda o: float(o) if isinstance(o, np.floating) else (int(o) if isinstance(o, np.integer) else str(o)))
    print(f'\nSaved full results to {out_json} in {results["runtime_sec"]}s!', flush=True)


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""
Targeted physical-mechanism & kinematic-regularity diagnostics for FIRE-2 HI RAR scatter
and matched-IC feedback triplet shifts (reproduces results/hi_mechanisms.json in ~3 min).

Computes:
  1. Exact counterfactual baryon-vs-DM decomposition of Core -> CR RAR shifts on all 5 matched-IC triplets
     (explaining why L* m12i stays parallel, why cored m11d/h/i rise, and why cuspy m11b drops by -0.137 dex).
  2. Non-equilibrium kinematic correlations across all 18 FIRE-2 disks linking post-AD HI residuals to
     radial bulk streaming |V_R|/V_mid, dispersion ratio sigma_iso/V_phi, and rotational support kappa_gas.
  3. SPARC-like kinematic regularity split comparing calm rotation-supported FIRE-2 disks (kappa_gas >= 0.75:
     N=11 pooled, N=5 Core) against disturbed bursty dwarfs (kappa_gas < 0.70, N=7) under midplane gravity
     and observable HI + asymmetric-drift modes (M_MC = 20).
  4. Laplace vs. Importance Sampling (N_IS = 1024) accuracy check on FIRE-2 Core kin_HI_AD mocks.
"""
import os
import sys
import json
import time
import argparse
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rar_inference import (
    parse_sparc, build_sparc_galaxies, rar_func,
    fit_joint_hierarchical, joint_log_likelihood, ACC_CONV
)
from run_rar_analysis import (
    prepare_fire2_hi_curve, generate_mock_survey_from_sim, _fire2_mode_worker, run_mc_mock_suite
)


def _sparc_sub_worker(job):
    lbl, sub = job
    fj = fit_joint_hierarchical(sub, kind='simple', n_grid=11, compute_summaries=False)
    fgp = fit_joint_hierarchical(sub, kind='simple', gp_sigma=5.1, gp_ell=1.9, n_grid=0, compute_summaries=False)
    return lbl, {
        'n_gal': fj['n_gal'], 'n_pts': fj['n_pts'],
        'a0_mean': fj['a0_mean'], 'a0_sd': fj['a0_sd'],
        'sig_int_mean': fj['sig_int_mean'], 'sig_int_sd': fj['sig_int_sd'],
        'sig_int_gp': fgp['sig_int_hat'],
    }


def _mls_hi_worker(job):
    tag, suite, sp, sm, sparc_gals, n_mc, mode, sd = job
    m_mls = run_mc_mock_suite(suite, sp, sm, sparc_gals, n_mc=n_mc, r_min=0.5, r_max=35.0, mode=mode, kind='mls', seed=sd, light=True)
    return tag, {
        'mock_a0_joint_med': m_mls['mock_a0_joint_med'],
        'mock_a0_joint_16_84': m_mls['mock_a0_joint_16_84'],
        'mock_sig_int_joint_med': m_mls['mock_sig_int_joint_med'],
        'mock_sig_int_joint_16_84': m_mls['mock_sig_int_joint_16_84'],
        'mock_sig_int_gp_med': m_mls['mock_sig_int_gp_med'],
    }


def compute_triplet_decomposition(df_prof, a0_ref=1.07):
    """Exact counterfactual Core -> CR decomposition: Delta_tot = Delta_bar + Delta_DM + cross."""
    rows = []
    for hb in ['m11b', 'm11d', 'm11h', 'm11i', 'm12i']:
        gc = df_prof[
            (df_prof['halo_base'] == hb) & (df_prof['sim_suite'] == 'FIRE2_Core')
            & (df_prof['r_kpc'] >= 0.5) & (df_prof['r_kpc'] <= 25.0)
        ].sort_values('r_kpc')
        gr = df_prof[
            (df_prof['halo_base'] == hb) & (df_prof['sim_suite'] == 'FIRE2_CR')
            & (df_prof['r_kpc'] >= 0.5) & (df_prof['r_kpc'] <= 25.0)
        ].sort_values('r_kpc')
        gb_c = gc['g_bar_hi_mid'].values; gt_c = gc['g_tot_mid'].values; gdm_c = gc['g_dm_mid'].values
        gb_r = gr['g_bar_hi_mid'].values; gt_r = gr['g_tot_mid'].values; gdm_r = gr['g_dm_mid'].values
        res_c = np.log10(gt_c) - np.log10(rar_func(gb_c, a0_ref, 'simple'))
        res_r = np.log10(gt_r) - np.log10(rar_func(gb_r, a0_ref, 'simple'))
        res_bar = np.log10(gb_r + gdm_c) - np.log10(rar_func(gb_r, a0_ref, 'simple'))
        res_dm = np.log10(gb_c + gdm_r) - np.log10(rar_func(gb_c, a0_ref, 'simple'))
        d_tot = float(np.mean(res_r) - np.mean(res_c))
        d_bar = float(np.mean(res_bar) - np.mean(res_c))
        d_dm = float(np.mean(res_dm) - np.mean(res_c))
        rows.append({
            'halo_base': hb,
            'mean_resid_core': float(np.mean(res_c)),
            'mean_resid_cr': float(np.mean(res_r)),
            'delta_tot': d_tot,
            'delta_bar': d_bar,
            'delta_dm': d_dm,
            'delta_cross': float(d_tot - d_bar - d_dm),
            'mean_dlog_gbar': float(np.mean(np.log10(gb_r / gb_c))),
            'mean_dlog_gdm': float(np.mean(np.log10(gdm_r / gdm_c))),
        })
    return rows


def compute_noneq_correlations(df_prof, df_meta):
    """Correlate post-AD HI residuals with kappa_gas, |V_R|/V_mid, and sigma_iso/V_phi across all 18 FIRE-2 disks."""
    rows = []
    for gid, grp in df_prof.groupby('galaxy_id', sort=False):
        rg, vg, idx = prepare_fire2_hi_curve(grp, sigma_hi_cut=1.0, use_hi_no_he=True, ad_mode='jeans_exp_iso')
        sub = grp.loc[idx]
        m = (rg >= 0.5) & (rg <= 35.0)
        if m.sum() < 4:
            continue
        gk = (vg[m] ** 2) / rg[m] * ACC_CONV
        gm = sub['g_tot_mid'].values[m]
        vm = np.sqrt(gm * rg[m] / ACC_CONV)
        s_iso = np.sqrt(
            (sub['sigma_R_HI'].values[m] ** 2 + sub['sigma_phi_HI'].values[m] ** 2 + sub['sigma_z_HI'].values[m] ** 2) / 3.0
        )
        vr = np.abs(sub['V_R_HI'].values[m])
        def_dex = np.log10(gk / gm)
        rows.append({
            'galaxy_id': gid,
            'sim_suite': str(sub['sim_suite'].iloc[0]),
            'med_def_AD': float(np.median(def_dex)),
            'rms_def_AD': float(np.sqrt(np.mean(def_dex ** 2))),
            'med_vr_over_vmid': float(np.median(vr / vm)),
            'med_sIso_over_vphi': float(np.median(s_iso / sub['V_phi_HI'].values[m])),
            'med_abs_vr': float(np.median(vr)),
        })
    df_c = pd.DataFrame(rows).merge(df_meta[['galaxy_id', 'kappa_gas', 'V_flat']], on='galaxy_id')
    corrs = {}
    for col in ['kappa_gas', 'med_vr_over_vmid', 'med_sIso_over_vphi']:
        r_med, p_med = spearmanr(df_c[col], df_c['med_def_AD'])
        r_rms, p_rms = spearmanr(df_c[col], df_c['rms_def_AD'])
        corrs[col] = {
            'med_def_rho': float(r_med), 'med_def_p': float(p_med),
            'rms_def_rho': float(r_rms), 'rms_def_p': float(p_rms),
        }
    return {
        'n_gal': len(df_c),
        'spearman': corrs,
        'per_galaxy': df_c.sort_values('kappa_gas').to_dict('records'),
    }


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    parser = argparse.ArgumentParser()
    parser.add_argument('--data-dir', default=os.path.join(base_dir, 'data'))
    parser.add_argument('--out-dir', default=os.path.join(base_dir, 'results'))
    parser.add_argument('--n-mc', type=int, default=20)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()

    t0 = time.time()
    os.makedirs(args.out_dir, exist_ok=True)
    workers = max(1, int(args.workers))

    df_sp_meta, df_sp_pts = parse_sparc(
        os.path.join(args.data_dir, 'SPARC_Lelli2016c.mrt'),
        os.path.join(args.data_dir, 'MassModels_Lelli2016c.mrt'),
    )
    sparc_149 = build_sparc_galaxies(df_sp_meta, df_sp_pts, q_max=2, inc_min=30.0, max_v_frac=0.10)
    df_f2_meta = pd.read_csv(os.path.join(args.data_dir, 'fire2_meta.csv'))
    df_f2_prof = pd.read_csv(os.path.join(args.data_dir, 'fire2_profiles.csv'))

    # 1. Counterfactual Core -> CR decomposition
    decomp = compute_triplet_decomposition(df_f2_prof, a0_ref=1.07)

    # 2. Non-equilibrium correlations across all 18 FIRE-2 disks
    noneq = compute_noneq_correlations(df_f2_prof, df_f2_meta)

    # 3. Kinematic regularity split: calm (kappa_gas >= 0.75) vs disturbed (kappa_gas < 0.70)
    subsets = [
        ('Calm_All_k075', df_f2_meta[df_f2_meta['kappa_gas'] >= 0.75].copy(), 371),
        ('Calm_Core_k075', df_f2_meta[(df_f2_meta['sim_suite'] == 'FIRE2_Core') & (df_f2_meta['kappa_gas'] >= 0.75)].copy(), 372),
        ('Disturbed_All_k070', df_f2_meta[df_f2_meta['kappa_gas'] < 0.70].copy(), 373),
    ]
    jobs = []
    for name, sm, sd in subsets:
        gids = set(sm['galaxy_id'])
        sp = df_f2_prof[df_f2_prof['galaxy_id'].isin(gids)].copy()
        for mode, gt_c, gb_c in [
            ('mid', 'g_tot_mid', 'g_bar_hi_mid'),
            ('kin_HI_obs', None, None),
            ('kin_HI_AD', None, None),
            ('kin_HI_AD_sigR', None, None),
            ('kin_HI_proxy', None, None),
        ]:
            jobs.append((f'{name}__{mode}', name, sp, sm, sparc_149, args.n_mc, mode, gt_c, gb_c, sd, None, True))

    if workers <= 1:
        job_res = [_fire2_mode_worker(j) for j in jobs]
    else:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            job_res = list(ex.map(_fire2_mode_worker, jobs))

    reg_split = {}
    for tag, raw_out, m_out in job_res:
        sname, mode = tag.split('__', 1)
        reg_split.setdefault(sname, {})[mode] = {
            'n_gal': m_out['n_gal_sim'],
            'raw_a0': raw_out.get('a0_best', float('nan')),
            'raw_rms': raw_out.get('rms_best', float('nan')),
            'mock_a0_joint_med': m_out['mock_a0_joint_med'],
            'mock_a0_joint_16_84': m_out['mock_a0_joint_16_84'],
            'mock_sig_int_joint_med': m_out['mock_sig_int_joint_med'],
            'mock_sig_int_joint_16_84': m_out['mock_sig_int_joint_16_84'],
            'mock_sig_int_gp_med': m_out['mock_sig_int_gp_med'],
        }

    # 4. Laplace vs Importance Sampling check on FIRE2_Core kin_HI_AD mock
    rng = np.random.default_rng(303)
    sm_c = df_f2_meta[df_f2_meta['sim_suite'] == 'FIRE2_Core'].copy()
    sp_c = df_f2_prof[df_f2_prof['sim_suite'] == 'FIRE2_Core'].copy()
    mg = generate_mock_survey_from_sim(sp_c, sm_c, sparc_149, rng, r_min=0.5, r_max=35.0, mode='kin_HI_AD', inject_errors=True)
    fj = fit_joint_hierarchical(mg, kind='simple', n_grid=0, compute_summaries=False)
    ll_lap = joint_log_likelihood(mg, fj['a0_hat'], fj['sig_int_hat'], kind='simple', use_is=False)
    ll_is = joint_log_likelihood(mg, fj['a0_hat'], fj['sig_int_hat'], kind='simple', use_is=True, n_is=1024)
    lap_check = {
        'n_gal': len(mg), 'a0_hat': fj['a0_hat'], 'sig_int_hat': fj['sig_int_hat'],
        'll_laplace': ll_lap, 'll_is_1024': ll_is,
        'diff_per_gal': (ll_is - ll_lap) / len(mg),
    }

    # 5. SPARC dwarf vs spiral benchmark (apples-to-apples dwarf-regime scatter target)
    sp_dwarf_m = [g for g in sparc_149 if g['M_bar_fid'] < 1e10]
    sp_dwarf_q1 = [g for g in sp_dwarf_m if g['Q'] == 1]
    sp_dwarf_v = [g for g in sparc_149 if 0 < g['Vflat'] <= 110.0]
    sp_spiral_m = [g for g in sparc_149 if g['M_bar_fid'] >= 1e10]
    sp_sub_jobs = [
        ('dwarfs_Mbar_lt_1e10', sp_dwarf_m),
        ('dwarfs_Q1_Mbar_lt_1e10', sp_dwarf_q1),
        ('dwarfs_Vflat_le_110', sp_dwarf_v),
        ('spirals_Mbar_ge_1e10', sp_spiral_m),
    ]
    if workers <= 1:
        sp_sub_res = [_sparc_sub_worker(j) for j in sp_sub_jobs]
    else:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            sp_sub_res = list(ex.map(_sparc_sub_worker, sp_sub_jobs))
    sparc_dwarf_bench = dict(sp_sub_res)

    # 6. MLS vs Simple interpolating function check on observable AD-corrected FIRE-2 HI modes
    mls_jobs = []
    for suite, sd in [('FIRE2_Core', 303), ('FIRE2_MHD', 313), ('FIRE2_CR', 323)]:
        sm_s = df_f2_meta[df_f2_meta['sim_suite'] == suite].copy()
        sp_s = df_f2_prof[df_f2_prof['sim_suite'] == suite].copy()
        for mode in ['kin_HI_AD', 'kin_HI_proxy']:
            mls_jobs.append((f'{suite}_{mode}_mls', suite, sp_s, sm_s, sparc_149, args.n_mc, mode, sd))
    if workers <= 1:
        mls_res = [_mls_hi_worker(j) for j in mls_jobs]
    else:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            mls_res = list(ex.map(_mls_hi_worker, mls_jobs))
    hi_mls_check = dict(mls_res)

    out = {
        'triplet_core_to_cr_decomposition': decomp,
        'nonequilibrium_hi_correlations': noneq,
        'kinematic_regularity_split': reg_split,
        'laplace_vs_is_hi_ad_check': lap_check,
        'sparc_dwarf_vs_spiral_benchmark': sparc_dwarf_bench,
        'fire2_hi_mls_if_check': hi_mls_check,
        'runtime_sec': round(time.time() - t0, 1),
    }
    out_path = os.path.join(args.out_dir, 'hi_mechanisms.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f'Saved {out_path} in {out["runtime_sec"]}s!', flush=True)


if __name__ == '__main__':
    main()

"""
Master reproducible analysis script for PC-007107:
  Decomposing the Milky Way Satellite Galaxy Pair Excess in 6D Phase Space

Run command:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 code/run_all.py

Outputs structured JSON + CSV files into results/ and prints a full summary.
"""
import os
import sys
import time
import json
import numpy as np
import pandas as pd

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = os.path.dirname(CODE_DIR)
DATA_DIR = os.path.join(BASE_DIR, 'data')
RES_DIR = os.path.join(BASE_DIR, 'results')
os.makedirs(RES_DIR, exist_ok=True)
sys.path.insert(0, CODE_DIR)

from coords_and_data import (
    load_mw_catalog, load_m31_catalog, galcen_to_helio_lb, galcen_to_icrs_radec,
    X_SUN_GALCEN, CLASSICAL_11_KEYS
)
from orbit_engine import (
    pot_params_tuple, integrate_mw_lmc_2body, integrate_particles_in_mw_lmc
)
from lmc_membership import compute_lmc_memberships, sample_obs_mc_6d
from clustering_nulls import (
    R_GC_TO_GAL, R_GC_TO_ICRS,
    compute_internal_nn_batch, compute_fixed_target_pvals, summarize_pair_stats_batch,
    fit_radial_sampler, _sample_directions_masked, sample_footprint_weighted,
    sample_vpos_footprint_combined, sample_orbplane_exact_radius, sample_orbdyn_phase_random,
    compute_vpos_inertia, calibrate_watson_kappa, evaluate_obs_vs_null,
    is_in_des_footprint, is_in_sdss_ngc
)
from pair_dynamics_audit import audit_candidate_pairs, classical_sibelius_comparison


def build_orbit_bank(df_6d, pot_name, t_span=5.0, dt=0.002, stride=5, b_cut_deg=15.0, r_max=350.0):
    """
    Integrate all satellites in df_6d both backward (-t_span) and forward (+t_span) in pot_name,
    collect MW-centric positions satisfying r <= r_max and heliocentric |b| > b_cut_deg
    (with fallback to r <= r_max if a satellite's orbit stays inside |b|<=b_cut_deg).
    Returns orbit_bank (N, T_max, 3), valid_counts (N,).
    """
    pp = pot_params_tuple(pot_name)
    lmc_row = df_6d[df_6d['key'] == 'lmc']
    if len(lmc_row) == 0:
        # Load LMC from full catalog
        full = load_mw_catalog(os.path.join(DATA_DIR, 'dwarf_mw_lvdb_v1.1.3.csv'))
        lmc_row = full[full['key'] == 'lmc']
    x_lmc0 = lmc_row.iloc[0][['X', 'Y', 'Z']].values.astype(np.float64)
    v_lmc0 = lmc_row.iloc[0][['VX', 'VY', 'VZ']].values.astype(np.float64)
    use_df = pp[10] > 0.0

    # Backward & forward 2-body MW+LMC
    tb, xmwb, _, xlmcb, _ = integrate_mw_lmc_2body(x_lmc0, v_lmc0, pp, -t_span, dt, use_df=use_df)
    tf, xmwf, _, xlmcf, _ = integrate_mw_lmc_2body(x_lmc0, v_lmc0, pp, +t_span, dt, use_df=use_df)

    x0 = df_6d[['X', 'Y', 'Z']].values.astype(np.float64)
    v0 = df_6d[['VX', 'VY', 'VZ']].values.astype(np.float64)

    pb, _ = integrate_particles_in_mw_lmc(x0, v0, xmwb, xlmcb, pp, tb[1] - tb[0], stride=stride)
    pf, _ = integrate_particles_in_mw_lmc(x0, v0, xmwf, xlmcf, pp, tf[1] - tf[0], stride=stride)

    # MW-centric coordinates along trajectory (concatenating backward[1:] and forward)
    rel_b = pb[:, 1:, :] - xmwb[::stride][None, 1:, :]
    rel_f = pf[:, :, :] - xmwf[::stride][None, :, :]
    rel_all = np.concatenate([rel_b, rel_f], axis=1)  # (N, T_tot, 3)

    N, T_tot, _ = rel_all.shape
    bank = np.zeros((N, T_tot, 3), dtype=np.float64)
    counts = np.zeros(N, dtype=np.int32)

    for i in range(N):
        pts = rel_all[i]
        r = np.linalg.norm(pts, axis=1)
        _, b_deg, _ = galcen_to_helio_lb(pts)
        ok = (r <= r_max) & (np.abs(b_deg) > b_cut_deg)
        if np.sum(ok) < 20:
            ok = (r <= r_max)
        if np.sum(ok) < 5:
            # Unbound/escaping satellite: keep closest 50 points to preserve radial scale
            idx_k = np.argsort(r)[:50]
            sel = pts[idx_k]
        else:
            sel = pts[ok]
        counts[i] = len(sel)
        bank[i, :len(sel), :] = sel
    return bank, counts


def run_part1_audit(df51, df56, dfm31, M=20000):
    """Part 1: Exact reproduction & stepwise methodological audit of Julio+2026 (2611.16687)."""
    print("\n" + "=" * 80)
    print("PART 1: METHODOLOGICAL AUDIT & REPRODUCTION OF JULIO+2026 (arXiv:2611.16687)")
    print("=" * 80)
    eye = np.eye(3)
    results = {}

    datasets = [
        ('MW_J26_51', df51, False),
        ('MW_Mstar4_25', df51[df51['mass_stellar'] >= 4.0].reset_index(drop=True), False),
        ('MW_LVDB56', df56, False),
        ('MW_LVDB56_bgt15', df56[df56['b_calc'].abs() > 15.0].reset_index(drop=True), False),
        ('M31_LVDB40', dfm31, True),
    ]

    for name, sub, is_m31 in datasets:
        coords = sub[['X', 'Y', 'Z']].values.astype(np.float64)
        radii = np.linalg.norm(coords, axis=1)
        N = len(coords)
        obs_d, obs_j = compute_internal_nn_batch(coords[None, :, :])
        obs_d, obs_j = obs_d[0], obs_j[0]

        rec = {'N': N}

        # Step 0: Exact will_it_pair baseline (K=N, GC |b|>15, spline)
        rmat = fit_radial_sampler(radii, 'spline', np.random.default_rng(100), (M, N))
        null0 = _sample_directions_masked(rmat, 15.0, 0 if is_m31 else 1, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 100)
        p0 = compute_fixed_target_pvals(coords, obs_d, null0)
        s0 = summarize_pair_stats_batch(p0[None, :], obs_j[None, :], obs_d[None, :], 0.25)
        rec['step0_will_it_pair_KN_GCb_spline'] = {
            'n_p_lt': int(s0[0][0]), 'n_assoc': int(s0[1][0]), 'eff': float(s0[2][0]), 'n_pairs': int(s0[3][0]),
            'mean_p': float(s0[4][0]), 'poisson_exp': 0.25 * N, 'poisson_sd': float(np.sqrt(0.25 * N))
        }

        # Step 1: Fix K = N-1 only (still GC |b|>15, spline)
        rmat1 = fit_radial_sampler(radii, 'spline', np.random.default_rng(101), (M, N - 1))
        null1 = _sample_directions_masked(rmat1, 15.0, 0 if is_m31 else 1, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 101)
        p1 = compute_fixed_target_pvals(coords, obs_d, null1)
        s1 = summarize_pair_stats_batch(p1[None, :], obs_j[None, :], obs_d[None, :], 0.25)
        rec['step1_fix_KNm1'] = {
            'n_p_lt': int(s1[0][0]), 'n_assoc': int(s1[1][0]), 'eff': float(s1[2][0]), 'n_pairs': int(s1[3][0]),
            'mean_p': float(s1[4][0])
        }

        # Step 2: Fix K = N-1 AND Heliocentric |b|>15 (spline)
        null2 = _sample_directions_masked(rmat1, 15.0, 0 if is_m31 else 2, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 102)
        p2 = compute_fixed_target_pvals(coords, obs_d, null2)
        s2 = summarize_pair_stats_batch(p2[None, :], obs_j[None, :], obs_d[None, :], 0.25)
        rec['step2_fix_KNm1_HelioB_spline'] = {
            'n_p_lt': int(s2[0][0]), 'n_assoc': int(s2[1][0]), 'eff': float(s2[2][0]), 'n_pairs': int(s2[3][0]),
            'mean_p': float(s2[4][0])
        }

        # Step 2b: Same with KDE radial sampler
        rmat_kde = fit_radial_sampler(radii, 'kde', np.random.default_rng(103), (M, N - 1))
        null2k = _sample_directions_masked(rmat_kde, 15.0, 0 if is_m31 else 2, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 103)
        p2k = compute_fixed_target_pvals(coords, obs_d, null2k)
        s2k = summarize_pair_stats_batch(p2k[None, :], obs_j[None, :], obs_d[None, :], 0.25)
        rec['step2b_fix_KNm1_HelioB_kde'] = {
            'n_p_lt': int(s2k[0][0]), 'n_assoc': int(s2k[1][0]), 'eff': float(s2k[2][0]), 'n_pairs': int(s2k[3][0]),
            'mean_p': float(s2k[4][0])
        }

        # Step 3: Exact observed radii + Heliocentric |b|>15 + exact correlated finite-sample MC null!
        rmat_ex = np.broadcast_to(radii[None, :], (M, N)).copy()
        null_ex = _sample_directions_masked(rmat_ex, 15.0, 0 if is_m31 else 2, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 104)
        ev_ex = evaluate_obs_vs_null(coords, null_ex)
        rec['step3_exactR_HelioB_corrMC'] = ev_ex['self_calibrated']

        # Step 3b: Also check spline-sampled correlated MC null (to isolate spline vs exactR in correlated framework)
        rmat_spN = fit_radial_sampler(radii, 'spline', np.random.default_rng(105), (M, N))
        null_sp = _sample_directions_masked(rmat_spN, 15.0, 0 if is_m31 else 2, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 105)
        ev_sp = evaluate_obs_vs_null(coords, null_sp)
        rec['step3b_spline_HelioB_corrMC'] = ev_sp['self_calibrated']

        # Step 4: Propagate heliocentric distance uncertainties properly (1000 MC catalog draws -> median/16/84 of Eff, mean_p)
        rng_d = np.random.default_rng(106)
        n_dmc = 1000
        # Sort null_ex NN distances once
        null_ex_d, _ = compute_internal_nn_batch(null_ex)
        null_ex_d_sorted = np.sort(null_ex_d, axis=0)
        eff_dmc = np.empty(n_dmc)
        nplt_dmc = np.empty(n_dmc)
        meanp_dmc = np.empty(n_dmc)
        sig_d = 0.5 * (sub['distance_ep'].values + sub['distance_em'].values)
        ra_v, dec_v, d_v = sub['ra'].values, sub['dec'].values, sub['distance'].values
        from coords_and_data import icrs_to_galcen_pos, M31_GALCEN
        d_draws = np.clip(d_v[None, :] + sig_d[None, :] * rng_d.standard_normal((n_dmc, N)), 1.0, None)
        pos_draws = icrs_to_galcen_pos(np.broadcast_to(ra_v[None, :], (n_dmc, N)),
                                       np.broadcast_to(dec_v[None, :], (n_dmc, N)), d_draws)
        if is_m31:
            pos_draws = pos_draws - M31_GALCEN[None, None, :]
        dd_mc, jj_mc = compute_internal_nn_batch(pos_draws)
        from clustering_nulls import compute_rank_pvals_against_reference
        pp_mc = compute_rank_pvals_against_reference(dd_mc, null_ex_d_sorted, is_self=False)
        st_dmc = summarize_pair_stats_batch(pp_mc, jj_mc, dd_mc, 0.25)
        rec['dist_err_mc'] = {
            'n_p_lt_med': float(np.median(st_dmc[0])), 'n_p_lt_16': float(np.percentile(st_dmc[0], 16)), 'n_p_lt_84': float(np.percentile(st_dmc[0], 84)),
            'eff_med': float(np.median(st_dmc[2])), 'eff_16': float(np.percentile(st_dmc[2], 16)), 'eff_84': float(np.percentile(st_dmc[2], 84)),
            'mean_p_med': float(np.median(st_dmc[4])), 'mean_p_16': float(np.percentile(st_dmc[4], 16)), 'mean_p_84': float(np.percentile(st_dmc[4], 84)),
        }

        # Save pair candidate list for step0 (J26) and step3 (exactR)
        pairs_step0 = []
        p_used = p0
        for i in range(N):
            if p_used[i] < 0.25:
                j = int(obs_j[i])
                if obs_j[j] == i and p_used[j] < 0.25 and i > j:
                    continue
                pairs_step0.append((sub.loc[i, 'key'], sub.loc[j, 'key'], float(obs_d[i]), float(p_used[i]), float(p_used[j])))
        pairs_step3 = []
        p_used3 = ev_ex['per_sat_p_self']
        for i in range(N):
            if p_used3[i] < 0.25:
                j = int(obs_j[i])
                if obs_j[j] == i and p_used3[j] < 0.25 and i > j:
                    continue
                pairs_step3.append((sub.loc[i, 'key'], sub.loc[j, 'key'], float(obs_d[i]), float(p_used3[i]), float(p_used3[j])))
        rec['pairs_step0'] = pairs_step0
        rec['pairs_step3'] = pairs_step3
        results[name] = rec

        sc = rec['step3_exactR_HelioB_corrMC']
        dm = rec['dist_err_mc']
        print(f"\n[{name} (N={N})]")
        print(f"  J26 baseline (K=N, GC|b|, spline): N_p={rec['step0_will_it_pair_KN_GCb_spline']['n_p_lt']:2d}, Eff={rec['step0_will_it_pair_KN_GCb_spline']['eff']*100:5.1f}%, N_pairs={rec['step0_will_it_pair_KN_GCb_spline']['n_pairs']:2d}")
        print(f"  Fix K=N-1 + Hel|b| + spline      : N_p={rec['step2_fix_KNm1_HelioB_spline']['n_p_lt']:2d}, Eff={rec['step2_fix_KNm1_HelioB_spline']['eff']*100:5.1f}%, N_pairs={rec['step2_fix_KNm1_HelioB_spline']['n_pairs']:2d}")
        print(f"  ExactR + Hel|b| + corrMC         : N_p={sc['n_p_lt']['obs']:2.0f} (null {sc['n_p_lt']['null_mean']:.1f}+/-{sc['n_p_lt']['null_sd']:.1f}, p={sc['n_p_lt']['p_emp']:.4f}), "
              f"Eff={sc['eff']['obs']*100:5.1f}% (null {sc['eff']['null_mean']*100:.1f}+/-{sc['eff']['null_sd']*100:.1f}%, p={sc['eff']['p_emp']:.4f}), "
              f"meanP={sc['mean_p']['obs']:.3f} (p={sc['mean_p']['p_emp']:.4f}), Fisher_p={sc['fisher_t']['p_emp']:.4f}, lnD_p={sc['mean_ln_d']['p_emp']:.4f}")
        print(f"  Dist-err MC (median [16,84]%)    : Eff={dm['eff_med']*100:5.1f}% [{dm['eff_16']*100:4.1f}, {dm['eff_84']*100:4.1f}], meanP={dm['mean_p_med']:.3f} [{dm['mean_p_16']:.3f}, {dm['mean_p_84']:.3f}]")

    return results


def run_part2_decomposition(df51, df56, lmc_df, M=20000):
    """
    Part 2: Full 4-way quantitative decomposition of the MW satellite pair excess:
      (A) LMC-infall group subtraction (nested definitions)
      (B) Hierarchy of nulls (Iso-exactR, VPOS-spatial, OrbPlane-exactR, OrbDyn-MW, OrbDyn-MWLMC)
      (C) Faint-end (M_V > -8) vs Bright (M_V <= -8) & Survey-footprint selection bias + Within-footprint tests
    """
    print("\n" + "=" * 80)
    print("PART 2: 4-WAY QUANTITATIVE DECOMPOSITION OF THE MW SATELLITE PAIR EXCESS")
    print("=" * 80)
    eye = np.eye(3)

    # Identify LMC satellite sets directly from our dynamical LMC membership table (lmc_df)
    # Core LMC: P_tid_M10_L15 >= 0.35 & P_long_M10_L15 >= 0.50 (plus LMC itself)
    lmc_core = {'lmc'} | set(lmc_df[(lmc_df['P_long_M10_L15'] >= 0.50) & (lmc_df['P_vir_M10_L15'] >= 0.70)]['key'])
    # Extended LMC (+ recently captured/strongly deflected LMC periphery: Tucana IV, Grus II, Tucana V, Reticulum III)
    lmc_recent_periph = {'tucana_4', 'grus_2', 'tucana_5', 'reticulum_3'}
    lmc_ext = lmc_core | lmc_recent_periph

    # Spatial cone within 35 deg of LMC on sky (extreme conservative LMC-region exclusion)
    lmc_row = df56[df56['key'] == 'lmc'].iloc[0]
    ra_l, dec_l = np.deg2rad(lmc_row['ra']), np.deg2rad(lmc_row['dec'])
    u_lmc = np.array([np.cos(dec_l)*np.cos(ra_l), np.cos(dec_l)*np.sin(ra_l), np.sin(dec_l)])
    ra_a, dec_a = np.deg2rad(df56['ra'].values), np.deg2rad(df56['dec'].values)
    u_all = np.column_stack([np.cos(dec_a)*np.cos(ra_a), np.cos(dec_a)*np.sin(ra_a), np.sin(dec_a)])
    sep_lmc_deg = np.rad2deg(np.arccos(np.clip(u_all @ u_lmc, -1.0, 1.0)))
    lmc_cone35 = set(df56.loc[sep_lmc_deg <= 35.0, 'key'])

    print(f"Dynamical LMC-core ({len(lmc_core)}): {sorted(lmc_core)}")
    print(f"LMC-extended (+4 recent/periphery, {len(lmc_ext)}): {sorted(lmc_ext)}")
    print(f"LMC 35-deg sky cone ({len(lmc_cone35)}): {sorted(lmc_cone35)}")

    # Precompute 6D orbit banks for all 55 6D satellites in MW_static and M10_L15 (T=5 Gyr)
    df55_6d = df56[df56['has_6d']].reset_index(drop=True)
    print("\nBuilding 6D integrated orbit banks (+/-5 Gyr, dt=2 Myr) for MW_static and M10_L15...")
    bank_mw, cnt_mw = build_orbit_bank(df55_6d, 'MW_static', t_span=5.0, dt=0.002, stride=5, b_cut_deg=15.0)
    bank_lmc, cnt_lmc = build_orbit_bank(df55_6d, 'M10_L15', t_span=5.0, dt=0.002, stride=5, b_cut_deg=15.0)
    key_to_6d_idx = {r['key']: i for i, r in df55_6d.iterrows()}

    # Define all samples for the hierarchy-of-nulls decomposition
    samples = [
        ('MW_J26_51_full',         df51,                                                       True),
        ('MW_J26_nonLMC_core',     df51[~df51['key'].isin(lmc_core)].reset_index(drop=True),   True),
        ('MW_J26_nonLMC_ext',      df51[~df51['key'].isin(lmc_ext)].reset_index(drop=True),    True),
        ('MW_LVDB56_full',         df56,                                                       False),
        ('MW_LVDB55_6D_full',      df55_6d,                                                    True),
        ('MW_LVDB55_nonLMC_core',  df55_6d[~df55_6d['key'].isin(lmc_core)].reset_index(drop=True), True),
        ('MW_LVDB55_nonLMC_ext',   df55_6d[~df55_6d['key'].isin(lmc_ext)].reset_index(drop=True),  True),
        ('MW_LVDB55_nonLMC_cone35',df55_6d[~df55_6d['key'].isin(lmc_cone35)].reset_index(drop=True), True),
        ('MW_Mstar4_25_full',      df55_6d[df55_6d['mass_stellar'] >= 4.0].reset_index(drop=True), True),
        ('MW_Mstar4_nonLMC_core',  df55_6d[(df55_6d['mass_stellar'] >= 4.0) & (~df55_6d['key'].isin(lmc_core))].reset_index(drop=True), True),
        ('MW_Bright_MVle-8',       df55_6d[df55_6d['M_V'] <= -8.0].reset_index(drop=True),     True),
        ('MW_Bright_nonLMC',       df55_6d[(df55_6d['M_V'] <= -8.0) & (~df55_6d['key'].isin(lmc_core))].reset_index(drop=True), True),
        ('MW_Faint_MVgt-8_all42',  df56[df56['M_V'] > -8.0].reset_index(drop=True),            False),
        ('MW_Faint_MVgt-8_6D41',   df55_6d[df55_6d['M_V'] > -8.0].reset_index(drop=True),      True),
        ('MW_Faint_nonLMC_core',   df55_6d[(df55_6d['M_V'] > -8.0) & (~df55_6d['key'].isin(lmc_core))].reset_index(drop=True), True),
        ('MW_Faint_nonLMC_ext',    df55_6d[(df55_6d['M_V'] > -8.0) & (~df55_6d['key'].isin(lmc_ext))].reset_index(drop=True),  True),
    ]

    decomp = {'lmc_sets': {'core': sorted(lmc_core), 'ext': sorted(lmc_ext), 'cone35': sorted(lmc_cone35)}, 'samples': {}}

    print("\n--- 2A & 2B: LMC Subtraction + Hierarchy of Dynamical/Geometric Nulls (M=20,000) ---")
    print(f"{'Sample':24s} {'N':>3s} {'c/a_r':>5s} | {'Eff_obs':>7s} {'Iso_eff':>11s} {'p_Iso':>6s} | {'VPOS_eff':>8s} {'p_VPOS':>6s} | {'OrbP_eff':>8s} {'p_OrbP':>6s} | {'DynMW_p':>7s} {'DynLMC_p':>8s} | {'meanP(pIso/pOrbP)':>17s}")
    for s_idx, (sname, sub, has_all_6d) in enumerate(samples):
        coords = sub[['X', 'Y', 'Z']].values.astype(np.float64)
        radii = np.linalg.norm(coords, axis=1)
        N = len(coords)
        rmat = np.broadcast_to(radii[None, :], (M, N)).copy()

        # Null 1: Iso-exactR (heliocentric |b|>15)
        null_iso = _sample_directions_masked(rmat, 15.0, 2, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 200 + s_idx * 10)
        ev_iso = evaluate_obs_vs_null(coords, null_iso)

        # Null 2: VPOS-spatial (calibrated Watson girdle)
        kappa, ca_obs, ca_sim, basis = calibrate_watson_kappa(coords, b_cut_deg=15.0, mask_mode=2, seed=201 + s_idx * 10)
        null_vpos = _sample_directions_masked(rmat, 15.0, 2, kappa, basis, X_SUN_GALCEN, R_GC_TO_GAL, 202 + s_idx * 10)
        ev_vpos = evaluate_obs_vs_null(coords, null_vpos, ref_coords_for_iso=null_iso)

        srec = {
            'N': N,
            'c_over_a_red': float(ca_obs),
            'watson_kappa': float(kappa),
            'iso': ev_iso['self_calibrated'],
            'vpos_self': ev_vpos['self_calibrated'],
            'vpos_on_iso_scale': ev_vpos['iso_scale'],
        }

        if has_all_6d:
            Lhat = sub[['Lhat_x', 'Lhat_y', 'Lhat_z']].values.astype(np.float64)
            # Null 3: OrbPlane-exactR
            null_orbp = sample_orbplane_exact_radius(coords, Lhat, M, 15.0, X_SUN_GALCEN, R_GC_TO_GAL, 203 + s_idx * 10)
            ev_orbp = evaluate_obs_vs_null(coords, null_orbp, ref_coords_for_iso=null_iso)

            # Null 4 & 5: OrbDyn-MW and OrbDyn-MWLMC
            idxs_6d = np.array([key_to_6d_idx[k] for k in sub['key']], dtype=np.int32)
            null_dyn_mw = sample_orbdyn_phase_random(bank_mw[idxs_6d], cnt_mw[idxs_6d], M, 204 + s_idx * 10)
            ev_dyn_mw = evaluate_obs_vs_null(coords, null_dyn_mw, ref_coords_for_iso=null_iso)

            null_dyn_lmc = sample_orbdyn_phase_random(bank_lmc[idxs_6d], cnt_lmc[idxs_6d], M, 205 + s_idx * 10)
            ev_dyn_lmc = evaluate_obs_vs_null(coords, null_dyn_lmc, ref_coords_for_iso=null_iso)

            srec['orbplane_self'] = ev_orbp['self_calibrated']
            srec['orbplane_on_iso_scale'] = ev_orbp['iso_scale']
            srec['orbdyn_mw_self'] = ev_dyn_mw['self_calibrated']
            srec['orbdyn_mw_on_iso_scale'] = ev_dyn_mw['iso_scale']
            srec['orbdyn_mwlmc_self'] = ev_dyn_lmc['self_calibrated']
            srec['orbdyn_mwlmc_on_iso_scale'] = ev_dyn_lmc['iso_scale']

            orbp_eff_iso = ev_orbp['iso_scale']['eff']['null_mean'] * 100
            p_orbp = ev_orbp['self_calibrated']['eff']['p_emp']
            p_dyn_mw = ev_dyn_mw['self_calibrated']['eff']['p_emp']
            p_dyn_lmc = ev_dyn_lmc['self_calibrated']['eff']['p_emp']
            mp_str = f"{ev_iso['self_calibrated']['mean_p']['obs']:.3f}({ev_iso['self_calibrated']['mean_p']['p_emp']:.4f}/{ev_orbp['self_calibrated']['mean_p']['p_emp']:.4f})"
        else:
            orbp_eff_iso = np.nan
            p_orbp = np.nan
            p_dyn_mw = np.nan
            p_dyn_lmc = np.nan
            mp_str = f"{ev_iso['self_calibrated']['mean_p']['obs']:.3f}({ev_iso['self_calibrated']['mean_p']['p_emp']:.4f}/  --  )"

        decomp['samples'][sname] = srec
        iso_sc = ev_iso['self_calibrated']
        vpos_eff_iso = ev_vpos['iso_scale']['eff']['null_mean'] * 100
        p_vpos = ev_vpos['self_calibrated']['eff']['p_emp']
        print(f"{sname:24s} {N:3d} {ca_obs:5.2f} | {iso_sc['eff']['obs']*100:6.1f}% "
              f"{iso_sc['eff']['null_mean']*100:4.1f}+/-{iso_sc['eff']['null_sd']*100:4.1f} {iso_sc['eff']['p_emp']:6.4f} | "
              f"{vpos_eff_iso:6.1f}% {p_vpos:6.4f} | {orbp_eff_iso:6.1f}% {p_orbp:6.4f} | "
              f"{p_dyn_mw:7.4f} {p_dyn_lmc:8.4f} | {mp_str:>17s}")

    # --- 2C: Empirical Footprint Sensitivity Sweep (Circular In-Sample FP2 Sensitivity Only) & Within-Zone Tests ---
    # Note: Independent survey selection-function nulls from Tan et al. (2025, arXiv:2509.12313) are evaluated
    # in decomposition_budget.py and official single-survey within-zone power tests in deep_dive_checks.py.
    print("\n--- 2C: Empirical Footprint Sensitivity Sweep (FP0-FP3; FP2 is in-sample sensitivity only) & Within-Zone Tests ---")
    # Verify exact sky area of updated DES polygon
    rng_a = np.random.default_rng(7)
    n_sky = 200000
    cz = rng_a.uniform(-1, 1, n_sky)
    phi = rng_a.uniform(0, 2 * np.pi, n_sky)
    pts_sky = np.column_stack([np.sqrt(1 - cz**2) * np.cos(phi), np.sqrt(1 - cz**2) * np.sin(phi), cz]) * 100.0
    _, b_sky, _ = galcen_to_helio_lb(pts_sky)
    ra_sky, dec_sky, _ = galcen_to_icrs_radec(pts_sky)
    z_areas = {'DES': 0, 'South_other': 0, 'SDSS_NGC': 0, 'North_other': 0}
    for ra, dec, b in zip(ra_sky, dec_sky, b_sky):
        if abs(b) <= 15.0: continue
        if is_in_des_footprint(ra, dec, b): z_areas['DES'] += 1
        elif is_in_sdss_ngc(ra, dec, b): z_areas['SDSS_NGC'] += 1
        elif dec < 0.0: z_areas['South_other'] += 1
        else: z_areas['North_other'] += 1
    deg2_map = {k: v / n_sky * 41252.96 for k, v in z_areas.items()}
    print("Calibrated survey zone sky areas (|b|>15 deg):", {k: round(v, 0) for k, v in deg2_map.items()})

    # Count actual faint & non-LMC faint dwarfs per zone
    faint_all = df56[df56['M_V'] > -8.0].reset_index(drop=True)
    faint_nolmc = df56[(df56['M_V'] > -8.0) & (~df56['key'].isin(lmc_core))].reset_index(drop=True)
    def count_zones(sub):
        c = {'DES': 0, 'South_other': 0, 'SDSS_NGC': 0, 'North_other': 0}
        for _, r in sub.iterrows():
            if abs(r['b_calc']) <= 15.0: continue
            if is_in_des_footprint(r['ra'], r['dec'], r['b_calc']): c['DES'] += 1
            elif is_in_sdss_ngc(r['ra'], r['dec'], r['b_calc']): c['SDSS_NGC'] += 1
            elif r['dec'] < 0.0: c['South_other'] += 1
            else: c['North_other'] += 1
        return c
    c_fa = count_zones(faint_all)
    c_fn = count_zones(faint_nolmc)
    dens_fn = {k: c_fn[k] / (deg2_map[k] / 1000.0) for k in deg2_map}
    print(f"Faint (N={len(faint_all)}) counts: {c_fa}")
    print(f"Non-LMC Faint (N={len(faint_nolmc)}) counts: {c_fn} -> density per 1000 deg^2: " +
          str({k: round(v, 2) for k, v in dens_fn.items()}))

    # Empirical density weights normalized to North_other = 1.0
    w_emp = {k: dens_fn[k] / max(dens_fn['North_other'], 0.1) for k in dens_fn}
    footprint_configs = [
        ('FP0_uniform_b15',     (1.0, 1.0, 1.0, 1.0)),
        ('FP1_moderate_2x',     (2.0, 1.2, 2.0, 1.0)),
        ('FP2_empirical_nonLMC',(w_emp['DES'], w_emp['South_other'], w_emp['SDSS_NGC'], w_emp['North_other'])),
        ('FP3_strong_5x',       (5.0, 1.5, 4.0, 1.0)),
    ]

    decomp['footprint_areas_deg2'] = deg2_map
    decomp['footprint_counts_faint'] = {'all': c_fa, 'nonLMC': c_fn, 'nonLMC_dens_per_1000deg2': dens_fn}
    decomp['footprint_sweep'] = {}

    for target_name, sub in [
        ('MW_LVDB56_full', df56),
        ('MW_Faint_MVgt-8_42', faint_all),
        ('MW_Faint_nonLMC_core_34', faint_nolmc),
        ('MW_Faint_nonLMC_ext_30', df56[(df56['M_V'] > -8.0) & (~df56['key'].isin(lmc_ext))].reset_index(drop=True)),
    ]:
        coords = sub[['X', 'Y', 'Z']].values.astype(np.float64)
        radii = np.linalg.norm(coords, axis=1)
        N = len(coords)
        rmat = np.broadcast_to(radii[None, :], (M, N)).copy()
        null_iso = _sample_directions_masked(rmat, 15.0, 2, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 500)
        kappa_t, _, _, basis_t = calibrate_watson_kappa(coords, b_cut_deg=15.0, mask_mode=2, seed=501)

        decomp['footprint_sweep'][target_name] = {}
        print(f"\n  Footprint sweep on {target_name} (N={N}):")
        for f_idx, (fname, (wd, ws, wsd, wn)) in enumerate(footprint_configs):
            null_fp = sample_footprint_weighted(rmat, 15.0, wd, ws, wsd, wn, X_SUN_GALCEN, R_GC_TO_GAL, R_GC_TO_ICRS, 510 + f_idx)
            ev_fp = evaluate_obs_vs_null(coords, null_fp, ref_coords_for_iso=null_iso)
            decomp['footprint_sweep'][target_name][fname] = {
                'weights': {'DES': wd, 'South_other': ws, 'SDSS_NGC': wsd, 'North_other': wn},
                'self': ev_fp['self_calibrated'],
                'on_iso_scale': ev_fp['iso_scale'],
            }
            sc = ev_fp['self_calibrated']
            is_eff = ev_fp['iso_scale']['eff']['null_mean'] * 100
            print(f"    {fname:22s}: Eff_obs(iso)={ev_fp['iso_scale']['eff']['obs']*100:5.1f}%, Null_eff(iso)={is_eff:5.1f}% | "
                  f"Self: Eff={sc['eff']['obs']*100:5.1f}% (null {sc['eff']['null_mean']*100:.1f}+/-{sc['eff']['null_sd']*100:.1f}%, p={sc['eff']['p_emp']:.4f}), "
                  f"meanP={sc['mean_p']['obs']:.3f} (p={sc['mean_p']['p_emp']:.4f}), lnD_p={sc['mean_ln_d']['p_emp']:.4f}")

        # Also test Jointly-Calibrated Combined VPOS + Empirical Footprint (FP2)!
        wd, ws, wsd, wn = footprint_configs[2][1]
        from clustering_nulls import calibrate_watson_kappa_with_fp
        kappa_joint, _, ca_joint_sim, basis_joint = calibrate_watson_kappa_with_fp(
            coords, wd, ws, wsd, wn, b_cut_deg=15.0, seed=554
        )
        null_comb = sample_vpos_footprint_combined(rmat, 15.0, kappa_joint, basis_joint, wd, ws, wsd, wn, X_SUN_GALCEN, R_GC_TO_GAL, R_GC_TO_ICRS, 555)
        ev_comb = evaluate_obs_vs_null(coords, null_comb, ref_coords_for_iso=null_iso)
        decomp['footprint_sweep'][target_name]['FP2_plus_VPOS_recal'] = {
            'kappa_joint': float(kappa_joint),
            'ca_red_sim': float(ca_joint_sim),
            'self': ev_comb['self_calibrated'],
            'on_iso_scale': ev_comb['iso_scale'],
        }
        sc = ev_comb['self_calibrated']
        print(f"    {'FP2+VPOS_recal':22s}: k={kappa_joint:.2f} (c/a_sim={ca_joint_sim:.3f}) | Eff_obs(iso)={ev_comb['iso_scale']['eff']['obs']*100:5.1f}%, Null_eff(iso)={ev_comb['iso_scale']['eff']['null_mean']*100:5.1f}% | "
              f"Self: Eff={sc['eff']['obs']*100:5.1f}% (null {sc['eff']['null_mean']*100:.1f}+/-{sc['eff']['null_sd']*100:.1f}%, p={sc['eff']['p_emp']:.4f}), "
              f"meanP={sc['mean_p']['obs']:.3f} (p={sc['mean_p']['p_emp']:.4f}), lnD_p={sc['mean_ln_d']['p_emp']:.4f}")

    # Within-Zone Stratified Tests (note: North/South hemispheres are multi-survey; see deep_dive_checks.py Check 7 for official DES/DELVE/PS1 footprints + statistical power)
    print("\n  Within-Zone Stratified Tests (exact radii inside each sky zone; see Check 7 for power & official survey masks):")
    decomp['within_footprint'] = {}
    north_all = df56[df56['b_calc'] > 15.0].reset_index(drop=True)
    north_faint = north_all[north_all['M_V'] > -8.0].reset_index(drop=True)
    sdss_ngc_all = df56[[is_in_sdss_ngc(r['ra'], r['dec'], r['b_calc']) for _, r in df56.iterrows()]].reset_index(drop=True)
    sdss_ngc_faint = sdss_ngc_all[sdss_ngc_all['M_V'] > -8.0].reset_index(drop=True)
    south_all = df56[df56['b_calc'] < -15.0].reset_index(drop=True)
    south_nolmc = south_all[~south_all['key'].isin(lmc_core)].reset_index(drop=True)
    south_nolmc_ext = south_all[~south_all['key'].isin(lmc_ext)].reset_index(drop=True)
    des_all = df56[[is_in_des_footprint(r['ra'], r['dec'], r['b_calc']) for _, r in df56.iterrows()]].reset_index(drop=True)
    des_nolmc = des_all[~des_all['key'].isin(lmc_core)].reset_index(drop=True)

    zone_tests = [
        ('North_bgt15_all',       north_all,       'north'),
        ('North_bgt15_faint',     north_faint,     'north'),
        ('SDSS_NGC_uniform_all',  sdss_ngc_all,    'sdss'),
        ('SDSS_NGC_uniform_faint',sdss_ngc_faint,  'sdss'),
        ('South_blt-15_all',      south_all,       'south'),
        ('South_blt-15_nonLMC',   south_nolmc,     'south'),
        ('South_blt-15_nonLMCext',south_nolmc_ext, 'south'),
        ('DES_uniform_all',       des_all,         'des'),
        ('DES_uniform_nonLMC',    des_nolmc,       'des'),
    ]
    for z_idx, (zname, sub, ztype) in enumerate(zone_tests):
        coords = sub[['X', 'Y', 'Z']].values.astype(np.float64)
        radii = np.linalg.norm(coords, axis=1)
        N = len(coords)
        rmat = np.broadcast_to(radii[None, :], (M, N)).copy()
        if ztype == 'north':
            null_z = _sample_directions_masked(rmat, 15.0, 3, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 600 + z_idx)
        elif ztype == 'south':
            null_z = _sample_directions_masked(rmat, 15.0, 4, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 600 + z_idx)
        elif ztype == 'des':
            null_z = sample_footprint_weighted(rmat, 15.0, 1.0, 0.0, 0.0, 0.0, X_SUN_GALCEN, R_GC_TO_GAL, R_GC_TO_ICRS, 600 + z_idx, des_only=True)
        elif ztype == 'sdss':
            null_z = sample_footprint_weighted(rmat, 15.0, 0.0, 0.0, 1.0, 0.0, X_SUN_GALCEN, R_GC_TO_GAL, R_GC_TO_ICRS, 600 + z_idx, des_only=False)
        ev_z = evaluate_obs_vs_null(coords, null_z)
        sc = ev_z['self_calibrated']
        decomp['within_footprint'][zname] = {'N': N, 'stats': sc}
        print(f"    {zname:24s} (N={N:2d}): Eff={sc['eff']['obs']*100:5.1f}% (null {sc['eff']['null_mean']*100:.1f}+/-{sc['eff']['null_sd']*100:.1f}%, p={sc['eff']['p_emp']:.4f}), "
              f"meanP={sc['mean_p']['obs']:.3f} (p={sc['mean_p']['p_emp']:.4f}), lnD_p={sc['mean_ln_d']['p_emp']:.4f}")

    return decomp


def run_part5_convergence(df55_6d, pair_audit_df):
    """
    Part 5: Explicit convergence tables (running ONE resolution/size beyond production!):
      (a) Null realization count M_null: 5,000 -> 20,000 (prod) -> 50,000 (beyond)
      (b) 6D MC error draws N_MC_stat: 2,000 -> 10,000 (prod) -> 25,000 (beyond)
      (c) Orbit integrator dt: 4.0 -> 2.0 (prod) -> 0.5 Myr (beyond) and T_span: 3 -> 5 (prod) -> 10 Gyr (beyond)
      (d) Sky-mask sensitivity: |b| > 10, 15 (prod), 20 deg + MC-perturbed orbital poles in OrbPlane-exactR
    """
    print("\n" + "=" * 80)
    print("PART 5: CONVERGENCE & SENSITIVITY VERIFICATION (ONE SIZE BEYOND PRODUCTION)")
    print("=" * 80)
    eye = np.eye(3)
    conv = {}

    coords = df55_6d[['X', 'Y', 'Z']].values.astype(np.float64)
    radii = np.linalg.norm(coords, axis=1)
    Lhat = df55_6d[['Lhat_x', 'Lhat_y', 'Lhat_z']].values.astype(np.float64)
    N = len(coords)

    # (a) M_null convergence: 5,000 -> 20,000 -> 50,000
    conv['M_null'] = {}
    print("\n(a) Null MC realization count convergence (MW_LVDB55_6D, Iso-exactR & OrbPlane-exactR):")
    for M_val in [5000, 20000, 50000]:
        rmat = np.broadcast_to(radii[None, :], (M_val, N)).copy()
        n_iso = _sample_directions_masked(rmat, 15.0, 2, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 900 + M_val)
        n_orb = sample_orbplane_exact_radius(coords, Lhat, M_val, 15.0, X_SUN_GALCEN, R_GC_TO_GAL, 901 + M_val)
        ev_i = evaluate_obs_vs_null(coords, n_iso)['self_calibrated']
        ev_o = evaluate_obs_vs_null(coords, n_orb, ref_coords_for_iso=n_iso)
        conv['M_null'][str(M_val)] = {
            'iso_eff_mean': ev_i['eff']['null_mean'], 'iso_eff_sd': ev_i['eff']['null_sd'],
            'iso_eff_p': ev_i['eff']['p_emp'], 'iso_meanp_p': ev_i['mean_p']['p_emp'],
            'orbp_eff_on_iso': ev_o['iso_scale']['eff']['null_mean'],
            'orbp_eff_p': ev_o['self_calibrated']['eff']['p_emp'],
            'orbp_meanp_p': ev_o['self_calibrated']['mean_p']['p_emp'],
        }
        print(f"  M={M_val:6d}: Iso Eff_null={ev_i['eff']['null_mean']*100:5.2f}+/-{ev_i['eff']['null_sd']*100:4.2f}% (p={ev_i['eff']['p_emp']:.4f}, meanP_p={ev_i['mean_p']['p_emp']:.4f}) | "
              f"OrbPlane Eff_iso={ev_o['iso_scale']['eff']['null_mean']*100:5.2f}% (p_self={ev_o['self_calibrated']['eff']['p_emp']:.4f}, meanP_p={ev_o['self_calibrated']['mean_p']['p_emp']:.4f})")

    # (b) Sky-mask |b| sensitivity + MC-perturbed orbital poles in OrbPlane-exactR
    conv['b_cut_sensitivity'] = {}
    print("\n(b) Sky-mask |b| sensitivity (MW_LVDB55_6D, M=20,000):")
    rmat20 = np.broadcast_to(radii[None, :], (20000, N)).copy()
    for bcut in [0.0, 10.0, 15.0, 20.0]:
        mmode = 0 if bcut == 0.0 else 2
        n_iso = _sample_directions_masked(rmat20, bcut, mmode, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 920 + int(bcut))
        ev_i = evaluate_obs_vs_null(coords, n_iso)['self_calibrated']
        conv['b_cut_sensitivity'][f'bgt{int(bcut)}'] = {
            'eff_obs': ev_i['eff']['obs'], 'eff_null': ev_i['eff']['null_mean'],
            'eff_p': ev_i['eff']['p_emp'], 'mean_p_obs': ev_i['mean_p']['obs'], 'mean_p_p': ev_i['mean_p']['p_emp']
        }
        print(f"  |b|>{bcut:4.1f} deg: Eff_obs={ev_i['eff']['obs']*100:5.1f}% (null {ev_i['eff']['null_mean']*100:4.1f}%, p={ev_i['eff']['p_emp']:.4f}), meanP={ev_i['mean_p']['obs']:.3f} (p={ev_i['mean_p']['p_emp']:.4f})")

    # MC-perturbed orbital poles in OrbPlane-exactR (propagating 6D PM+dist uncertainty into orbital plane normal!)
    rng_mc = np.random.default_rng(950)
    pos_mc, vel_mc, _, _ = sample_obs_mc_6d(df55_6d, 200, rng_mc)
    # Generate 20,000 realizations = 100 realizations per each of 200 MC pole draws!
    null_orbp_mc = np.empty((20000, N, 3), dtype=np.float64)
    for d_i in range(200):
        L_d = np.cross(pos_mc[:, d_i, :], vel_mc[:, d_i, :])
        L_d /= np.maximum(np.linalg.norm(L_d, axis=1, keepdims=True), 1e-12)
        null_orbp_mc[d_i * 100:(d_i + 1) * 100] = sample_orbplane_exact_radius(
            coords, L_d, 100, 15.0, X_SUN_GALCEN, R_GC_TO_GAL, 960 + d_i
        )
    n_iso20 = _sample_directions_masked(rmat20, 15.0, 2, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 955)
    ev_omc = evaluate_obs_vs_null(coords, null_orbp_mc, ref_coords_for_iso=n_iso20)
    conv['orbplane_mc_poles'] = {
        'self': ev_omc['self_calibrated'],
        'on_iso_scale': ev_omc['iso_scale'],
    }
    print(f"  OrbPlane-exactR (MC-perturbed 6D poles): Eff_on_iso={ev_omc['iso_scale']['eff']['null_mean']*100:5.2f}%, "
          f"p_eff={ev_omc['self_calibrated']['eff']['p_emp']:.4f}, p_meanP={ev_omc['self_calibrated']['mean_p']['p_emp']:.4f}")

    # (c) Orbit horizon T_span convergence for OrbDyn-MW (3 -> 5 -> 10 Gyr) & dt convergence (4 -> 2 -> 0.5 Myr)
    conv['orbdyn_horizon_dt'] = {}
    print("\n(c) OrbDyn-MW horizon & timestep convergence (MW_LVDB55_6D, M=20,000):")
    for tspan, dt_v, stride_v, tag in [
        (3.0, 0.002, 5, 'T3_dt2Myr'),
        (5.0, 0.004, 3, 'T5_dt4Myr'),
        (5.0, 0.002, 5, 'T5_dt2Myr_prod'),
        (5.0, 0.0005, 20, 'T5_dt0.5Myr_beyond'),
        (10.0, 0.002, 10, 'T10_dt2Myr_beyond'),
    ]:
        bk, cn = build_orbit_bank(df55_6d, 'MW_static', t_span=tspan, dt=dt_v, stride=stride_v, b_cut_deg=15.0)
        nd = sample_orbdyn_phase_random(bk, cn, 20000, 980)
        evd = evaluate_obs_vs_null(coords, nd, ref_coords_for_iso=n_iso20)
        conv['orbdyn_horizon_dt'][tag] = {
            'eff_obs_self': evd['self_calibrated']['eff']['obs'],
            'eff_p_self': evd['self_calibrated']['eff']['p_emp'],
            'meanp_obs_self': evd['self_calibrated']['mean_p']['obs'],
            'meanp_p_self': evd['self_calibrated']['mean_p']['p_emp'],
            'eff_on_iso': evd['iso_scale']['eff']['null_mean'],
        }
        print(f"  {tag:20s}: Eff_on_iso={evd['iso_scale']['eff']['null_mean']*100:5.2f}%, Eff_self={evd['self_calibrated']['eff']['obs']*100:5.1f}% (p={evd['self_calibrated']['eff']['p_emp']:.4f}), meanP_p={evd['self_calibrated']['mean_p']['p_emp']:.4f}")

    # (d) 6D pair-audit N_MC_stat convergence (2,000 -> 10,000 -> 25,000) on 5 benchmark pairs
    bench_pairs = [('grus_2', 'tucana_2'), ('leo_4', 'leo_5'), ('draco_1', 'ursa_minor_1'), ('lmc', 'smc'), ('pegasus_3', 'pisces_2')]
    conv['pair_mc_stat'] = {}
    print("\n(d) 6D pair-binding MC convergence (N_MC = 2,000 -> 10,000 -> 25,000):")
    for nmc in [2000, 10000, 25000]:
        pa = audit_candidate_pairs(df55_6d, bench_pairs, n_mc_stat=nmc, n_mc_orb=100, pot_names=('M10_L15',), seed=990)
        conv['pair_mc_stat'][str(nmc)] = {}
        row_s = []
        for _, r in pa.iterrows():
            conv['pair_mc_stat'][str(nmc)][r['pair']] = {
                'M_b3d_med': r['M_bound_3d_med'], 'P_bound_full': r['P_bound_full'], 'dtheta_med': r['dtheta_pole_med']
            }
            row_s.append(f"{r['k1']}-{r['k2']}: Mb3d={r['M_bound_3d_med']:.1f}, Pb={r['P_bound_full']:.3f}, dth={r['dtheta_pole_med']:.1f}deg")
        print(f"  N_MC={nmc:5d} | " + " ; ".join(row_s))

    return conv


def main():
    t0 = time.time()
    mw_csv = os.path.join(DATA_DIR, 'dwarf_mw_lvdb_v1.1.3.csv')
    m31_csv = os.path.join(DATA_DIR, 'dwarf_m31_lvdb_v1.1.3.csv')
    sib_npz = os.path.join(DATA_DIR, 'sibelius_dark_z0_classical.npz')

    df56 = load_mw_catalog(mw_csv, julio26_only=False)
    df51 = load_mw_catalog(mw_csv, julio26_only=True)
    df55_6d = df56[df56['has_6d']].reset_index(drop=True)
    dfm31 = load_m31_catalog(m31_csv)

    # Step 0: LMC memberships (N_MC = 1000 across 4 live potentials)
    print("Computing LMC satellite membership probabilities (N_MC=1000, 4 live MW+LMC potentials)...")
    lmc_df = compute_lmc_memberships(df56, n_mc=1000, t_back=-5.0, dt=0.002, stride=5, seed=42)
    lmc_df.to_csv(os.path.join(RES_DIR, 'lmc_membership.csv'), index=False)

    # Part 1: Methodological audit & reproduction of Julio+2026
    part1 = run_part1_audit(df51, df56, dfm31, M=20000)

    # Part 2: 4-way quantitative decomposition
    part2 = run_part2_decomposition(df51, df56, lmc_df, M=20000)

    # Part 3: Full 6D dynamical & binding audit of ALL candidate MW pairs (union of J26-51, LVDB-56, M*>=1e4-25)
    print("\n" + "=" * 80)
    print("PART 3: FULL 6D DYNAMICAL, ORBITAL-POLE & BINDING AUDIT OF ALL CANDIDATE MW PAIRS")
    print("=" * 80)
    pair_set = {}
    for src_name in ['MW_J26_51', 'MW_Mstar4_25', 'MW_LVDB56']:
        for step_key in ['pairs_step0', 'pairs_step3']:
            for k1, k2, dr, p1, p2 in part1[src_name][step_key]:
                canon = tuple(sorted([k1, k2]))
                if canon not in pair_set:
                    pair_set[canon] = set()
                pair_set[canon].add(f"{src_name}:{step_key}")
    # Also ensure known pairs from Julio+2026 Table 3 are included even if borderline
    for k1, k2 in [('bootes_1', 'bootes_3'), ('carina_2', 'lmc'), ('draco_1', 'ursa_minor_1'), ('lmc', 'smc')]:
        canon = tuple(sorted([k1, k2]))
        if canon not in pair_set:
            pair_set[canon] = {'J26_Table3_Mstar4'}

    pair_list = sorted(pair_set.keys())
    print(f"Auditing {len(pair_list)} unique candidate MW pairs (N_MC_stat=10,000, N_MC_orb=500 across 4 potentials)...")
    pair_df = audit_candidate_pairs(
        df56, pair_list, n_mc_stat=10000, n_mc_orb=500,
        pot_names=('MW_static', 'M10_L15', 'M08_L15', 'M10_L20'),
        t_back=-5.0, dt=0.002, stride=5, seed=123
    )
    pair_df['found_in'] = [','.join(sorted(pair_set[tuple(sorted([r['k1'], r['k2']]))])) for _, r in pair_df.iterrows()]
    pair_df.to_csv(os.path.join(RES_DIR, 'pair_6d_audit.csv'), index=False)

    cols_show = ['pair', 'dR_med', 'dv_los_med', 'dv_3d_med', 'M_bound_los_med', 'M_bound_3d_med',
                 'M_bound_3d_p05', 'M_halo_max', 'P_bound_full', 'dtheta_pole_med', 'p_pole_iso',
                 'dmin_past_M10_L15', 'tmin_past_M10_L15', 'vmin_past_M10_L15', 'P_coinfall_M10_L15']
    pd.set_option('display.max_columns', 25)
    pd.set_option('display.width', 240)
    print(pair_df[cols_show].to_string(index=False, float_format=lambda x: f'{x:6.2f}'))

    # Part 4: Classical (N=11) SIBELIUS-DARK comparison (202 LambdaCDM halos)
    print("\n" + "=" * 80)
    print("PART 4: CLASSICAL (N=11) COMPARISON AGAINST 202 SIBELIUS-DARK LAMBDACDM HALOS")
    print("=" * 80)
    part4 = classical_sibelius_comparison(df56, sib_npz, M_iso=20000, seed=777)
    mw11 = part4['mw_classical_11']
    print(f"MW Classical 11 (c/a={mw11['c_over_a']:.3f}, c/a_red={mw11['c_over_a_red']:.3f}): "
          f"Eff={mw11['vs_iso_allsky']['eff']['obs']*100:.1f}% (iso null {mw11['vs_iso_allsky']['eff']['null_mean']*100:.1f}+/-{mw11['vs_iso_allsky']['eff']['null_sd']*100:.1f}%, p={mw11['vs_iso_allsky']['eff']['p_emp']:.4f}), "
          f"meanP={mw11['vs_iso_allsky']['mean_p']['obs']:.3f} (p={mw11['vs_iso_allsky']['mean_p']['p_emp']:.4f})")
    for mode in ['complete_with_orphans', 'remnants_no_orphans']:
        s = part4[mode]
        print(f"  SIBELIUS {mode:22s}: Eff={s['eff_mean']*100:.1f}+/-{s['eff_sd']*100:.1f}% (frac>=MW: {s['frac_ge_mw_eff']*100:.1f}%), "
              f"meanP={s['mean_p_mean']:.3f} (frac<=MW: {s['frac_le_mw_mean_p']*100:.1f}%) | "
              f"Flat(c/a<0.25, n={s['n_flat_ca_lt025']}) Eff={s['eff_flat_mean']*100:.1f}% vs Round(c/a>=0.35) Eff={s['eff_round_mean']*100:.1f}%, r(c/a,Eff)={s['corr_ca_eff']:+.3f}")

    # Part 5: Convergence & Sensitivity
    part5 = run_part5_convergence(df55_6d, pair_df)

    # Save complete structured JSON summary
    summary = {
        'part1_audit': part1,
        'part2_decomposition': part2,
        'part4_sibelius_classical': part4,
        'part5_convergence': part5,
    }
    with open(os.path.join(RES_DIR, 'full_results.json'), 'w') as f:
        json.dump(summary, f, indent=2)

    print(f"\nALL PARTS COMPLETE in {time.time() - t0:.1f} s. Results saved to {RES_DIR}/")


if __name__ == '__main__':
    main()

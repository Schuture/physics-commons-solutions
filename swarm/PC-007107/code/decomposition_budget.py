"""
Unified decomposition budget on MW_LVDB55_6D (N=55), MW_LVDB54_noAntII (N=54), MW_J26_51 (N=51),
MW_J26_50_noAntII (N=50), DELVE_Census_46 (N=46), and DELVE_Footprint_43 (N=43), including:
  - Plane-only nulls (zero survey-depth weighting): Iso_exactR, OrbPlane_exR, VPOS_spatial
  - Independent observational selection-function nulls from Tan, Drlica-Wagner, Pace, Cerny,
    Nadler et al. (2025, arXiv:2509.12313; DES Y6 + DELVE DR3 + PS1 DR1):
      * Bright-satellite selection (Tan et al. 2025 Sec. IV): satellites with M_V < -12.5
        (LMC, SMC, Sagittarius, Fornax) are all-sky complete (p_det = 1 over 4*pi sr) in BOTH
        population-averaged and per-satellite modes (with DELVE_Footprint_43 also tested strictly
        footprint-only with allsky_mv_cut=None). Bright dwarfs with -12.5 <= M_V <= -8 inside the
        footprint remain unweighted in Mask_T25 (pop) or use exact XGBoost p_det,i (sat).
      * Antlia II (M_V = -9.73, b = +11.3 deg, Gaia DR2 discovery outside Mask_T25) is excluded
        from DELVE_Census_46 / DELVE_Footprint_43 and handled separately in the full catalog via
        both (a) separate all-sky Gaia-like support on MW_LVDB55_6D (with |b| > 10 deg sensitivity
        check) and (b) explicit exclusion in MW_LVDB54_noAntII / MW_J26_50_noAntII.
      * Mask_T25             : uniform inside unmasked survey footprint (27,726 deg^2) + bright rule
      * SF_T25_pop           : faint (M_V > -8) weighted by Tan+2025 empirical-model detectability
                               (DES:DELVE:PS1 = 4.29:2.46:1.00) + bright rule above
      * OrbP+SF_T25_pop      : individual exact-radius 6D orbital planes + SF_T25_pop
      * VPOS+SF_T25_pop_rec  : jointly recalibrated Watson VPOS + SF_T25_pop (matching obs c/a_red)
      * SF_T25_sat / OrbP+SF_T25_sat / VPOS+SF_T25_sat_rec : exact per-satellite p_det,i(alpha, delta)
  - Demoted circular in-sample sensitivity test (FP2_sens, OrbP+FP2_faint_sens, VPOS+FP2_recal_sens)
  - ONE single consistent definition of '% of Delta P_bar explained' in every row:
      pct_explained_self = 100 * (P_bar_self - P_bar_Full_Iso) / (0.500 - P_bar_Full_Iso)
                         = 100 * (1 - (0.500 - P_bar_self) / (0.500 - P_bar_Full_Iso))
  - Bright-end non-circularity control tests (Bright_14, Bright_13_noAntII, Bright_10_footprint)
  - Tan+2025 selection-function convergence & sensitivity checks (nside=32 vs 64, empirical prior
    vs faint-census-properties average, radius-conditioned popR, Antlia II |b|>10, M_null = 5k->50k)
  - LMC observational 6D uncertainty propagation check on LMC membership probabilities.
"""
import os
import sys
import json
import math
import time
import numpy as np
import pandas as pd
from numba import njit

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = os.path.dirname(CODE_DIR)
DATA_DIR = os.path.join(BASE_DIR, 'data')
RES_DIR = os.path.join(BASE_DIR, 'results')
sys.path.insert(0, CODE_DIR)

from coords_and_data import load_mw_catalog, X_SUN_GALCEN
from clustering_nulls import (
    R_GC_TO_GAL, R_GC_TO_ICRS,
    _sample_directions_masked, sample_footprint_weighted, sample_vpos_footprint_combined,
    sample_orbplane_exact_radius, calibrate_watson_kappa, calibrate_watson_kappa_with_fp,
    evaluate_obs_vs_null, helio_b_deg_single, helio_radec_single,
    is_in_des_footprint, is_in_sdss_ngc
)
from tan25_selection import Tan25SelectionTable
from orbit_engine import pot_params_tuple, integrate_mw_lmc_2body, integrate_particles_in_mw_lmc
from lmc_membership import sample_obs_mc_6d, evaluate_lmc_association


@njit
def sample_orbplane_footprint_combined(obs_pos, Lhat, is_faint, M, b_cut_deg,
                                       w_des, w_south_other, w_sdss_ngc, w_north_other,
                                       xsun, R_gc2gal, R_gc2icrs, seed):
    """
    Sensitivity test only: exact-radius individual 6D orbital planes + empirical FP2 zone weights.
    """
    np.random.seed(seed)
    N = obs_pos.shape[0]
    out = np.empty((M, N, 3), dtype=np.float64)
    w_max = max(max(w_des, w_south_other), max(w_sdss_ngc, w_north_other))

    u_vec = np.empty((N, 3), dtype=np.float64)
    v_vec = np.empty((N, 3), dtype=np.float64)
    r_mag = np.empty(N, dtype=np.float64)
    for i in range(N):
        px, py, pz = obs_pos[i, 0], obs_pos[i, 1], obs_pos[i, 2]
        r = math.sqrt(px * px + py * py + pz * pz)
        r_mag[i] = r
        ux, uy, uz = px / r, py / r, pz / r
        lx, ly, lz = Lhat[i, 0], Lhat[i, 1], Lhat[i, 2]
        vx = ly * uz - lz * uy
        vy = lz * ux - lx * uz
        vz = lx * uy - ly * ux
        vn = math.sqrt(vx * vx + vy * vy + vz * vz + 1e-12)
        u_vec[i, 0], u_vec[i, 1], u_vec[i, 2] = ux, uy, uz
        v_vec[i, 0], v_vec[i, 1], v_vec[i, 2] = vx / vn, vy / vn, vz / vn

    for m in range(M):
        for i in range(N):
            r = r_mag[i]
            ux, uy, uz = u_vec[i, 0], u_vec[i, 1], u_vec[i, 2]
            vx, vy, vz = v_vec[i, 0], v_vec[i, 1], v_vec[i, 2]
            faint_i = is_faint[i]
            tries = 0
            while True:
                phi = 2.0 * math.pi * np.random.random()
                cp, sp = math.cos(phi), math.sin(phi)
                x = r * (cp * ux + sp * vx)
                y = r * (cp * uy + sp * vy)
                z = r * (cp * uz + sp * vz)
                bdeg = helio_b_deg_single(x, y, z, xsun, R_gc2gal)
                if abs(bdeg) <= b_cut_deg and tries < 300:
                    tries += 1
                    continue
                if faint_i == 0:
                    break
                ra, dec = helio_radec_single(x, y, z, xsun, R_gc2icrs)
                if is_in_des_footprint(ra, dec, bdeg):
                    w = w_des
                elif is_in_sdss_ngc(ra, dec, bdeg):
                    w = w_sdss_ngc
                elif dec < 0.0:
                    w = w_south_other
                else:
                    w = w_north_other
                if np.random.random() * w_max < w or tries >= 300:
                    break
                tries += 1
            out[m, i, 0] = x
            out[m, i, 1] = y
            out[m, i, 2] = z
    return out


@njit
def null_geometry_diagnostics(pts_batch, xsun, R_gc2gal, R_gc2icrs):
    """Compute median reduced c/a and mean fraction of points inside SDSS_NGC across pts_batch (M, N, 3)."""
    M, N, _ = pts_batch.shape
    M_sub = min(M, 2000)
    ca_arr = np.empty(M_sub, dtype=np.float64)
    in_sdss_cnt = 0
    tot_cnt = M_sub * N
    for m in range(M_sub):
        t00 = t01 = t02 = t11 = t12 = t22 = 0.0
        for i in range(N):
            x, y, z = pts_batch[m, i, 0], pts_batch[m, i, 1], pts_batch[m, i, 2]
            r = math.sqrt(x * x + y * y + z * z + 1e-12)
            ux, uy, uz = x / r, y / r, z / r
            t00 += ux * ux; t01 += ux * uy; t02 += ux * uz
            t11 += uy * uy; t12 += uy * uz; t22 += uz * uz
            bdeg = helio_b_deg_single(x, y, z, xsun, R_gc2gal)
            ra, dec = helio_radec_single(x, y, z, xsun, R_gc2icrs)
            if is_in_sdss_ngc(ra, dec, bdeg):
                in_sdss_cnt += 1
        T = np.array([[t00, t01, t02], [t01, t11, t12], [t02, t12, t22]], dtype=np.float64) / float(N)
        evals = np.linalg.eigvalsh(T)
        c2 = evals[0] if evals[0] > 1e-12 else 1e-12
        a2 = evals[2] if evals[2] > 1e-12 else 1e-12
        ca_arr[m] = math.sqrt(c2 / a2)
    return float(np.median(ca_arr)), in_sdss_cnt / float(tot_cnt)


def eval_subset_nulls(sub, t25, wd, ws, wsd, wn, M=20000, include_fp2=True, p0_ref=None,
                      allsky_mv_cut=-12.5, antlia2_mode='allsky'):
    """Evaluate the complete hierarchy of plane-only, Tan+2025 independent SF, and FP2 sensitivity nulls."""
    eye = np.eye(3)
    coords = sub[['X', 'Y', 'Z']].values.astype(np.float64)
    Lhat = sub[['Lhat_x', 'Lhat_y', 'Lhat_z']].values.astype(np.float64)
    is_faint = (sub['M_V'].values > -8.0).astype(np.int8)
    radii = np.linalg.norm(coords, axis=1)
    N = len(coords)
    rmat = np.broadcast_to(radii[None, :], (M, N)).copy()
    obs_sdss_frac = sum(is_in_sdss_ngc(r['ra'], r['dec'], r['b_calc']) for _, r in sub.iterrows()) / float(N)

    # 1. Plane-only nulls (zero survey-depth weighting, |b| > 15 deg)
    n_iso = _sample_directions_masked(rmat, 15.0, 2, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 701)
    kappa_v, ca_r, _, basis_v = calibrate_watson_kappa(coords, 15.0, 2, seed=702)
    n_vpos = _sample_directions_masked(rmat, 15.0, 2, kappa_v, basis_v, X_SUN_GALCEN, R_GC_TO_GAL, 703)
    n_orbp = sample_orbplane_exact_radius(coords, Lhat, M, 15.0, X_SUN_GALCEN, R_GC_TO_GAL, 704)

    # 2. Independent Tan et al. (2025, arXiv:2509.12313) selection-function nulls
    kw = dict(allsky_mv_cut=allsky_mv_cut, antlia2_mode=antlia2_mode)
    n_mask = t25.sample_sky(sub, 'mask', M=M, seed=710, **kw)
    n_sf_pop = t25.sample_sky(sub, 'pop', M=M, seed=711, **kw)
    n_orbp_pop = t25.sample_orbplane(sub, 'pop', M=M, seed=712, **kw)
    k_pop, _, _, bas_pop, W_pop = t25.calibrate_kappa(sub, 'pop', seed=713, **kw)
    n_vpos_pop = t25.sample_sky(sub, 'pop', M=M, seed=714, kappa=k_pop, basis=bas_pop, W_precomp=W_pop, **kw)

    n_sf_sat = t25.sample_sky(sub, 'sat', M=M, seed=715, **kw)
    n_orbp_sat = t25.sample_orbplane(sub, 'sat', M=M, seed=716, **kw)
    k_sat, _, _, bas_sat, W_sat = t25.calibrate_kappa(sub, 'sat', seed=717, **kw)
    n_vpos_sat = t25.sample_sky(sub, 'sat', M=M, seed=718, kappa=k_sat, basis=bas_sat, W_precomp=W_sat, **kw)

    nulls = [
        ('Iso_exactR',          n_iso),
        ('OrbPlane_exR',        n_orbp),
        ('VPOS_spatial',        n_vpos),
        ('Mask_T25',            n_mask),
        ('SF_T25_pop',          n_sf_pop),
        ('OrbP+SF_T25_pop',     n_orbp_pop),
        ('VPOS+SF_T25_pop_rec', n_vpos_pop),
        ('SF_T25_sat',          n_sf_sat),
        ('OrbP+SF_T25_sat',     n_orbp_sat),
        ('VPOS+SF_T25_sat_rec', n_vpos_sat),
    ]

    # 3. Demoted circular empirical sensitivity test (FP2)
    k_fp2 = 0.0
    if include_fp2:
        n_fp = sample_footprint_weighted(rmat, 15.0, wd, ws, wsd, wn, X_SUN_GALCEN, R_GC_TO_GAL, R_GC_TO_ICRS, 705)
        n_orbp_fp_faint = sample_orbplane_footprint_combined(
            coords, Lhat, is_faint, M, 15.0, wd, ws, wsd, wn, X_SUN_GALCEN, R_GC_TO_GAL, R_GC_TO_ICRS, 706
        )
        k_fp2, _, _, bas_fp2 = calibrate_watson_kappa_with_fp(coords, wd, ws, wsd, wn, b_cut_deg=15.0, seed=709)
        n_vpos_fp_rec = sample_vpos_footprint_combined(
            rmat, 15.0, k_fp2, bas_fp2, wd, ws, wsd, wn, X_SUN_GALCEN, R_GC_TO_GAL, R_GC_TO_ICRS, 707
        )
        nulls.extend([
            ('FP2_sens',            n_fp),
            ('OrbP+FP2_faint_sens', n_orbp_fp_faint),
            ('VPOS+FP2_recal_sens', n_vpos_fp_rec),
        ])

    rec = {
        'N': N,
        'c_over_a_red': float(ca_r),
        'obs_frac_sdss': float(obs_sdss_frac),
        'kappa_vpos_only': float(kappa_v),
        'kappa_vpos_sf_pop': float(k_pop),
        'kappa_vpos_sf_sat': float(k_sat),
        'kappa_vpos_fp2_sens': float(k_fp2),
    }

    # Evaluate Iso_exactR first so p0_ref defaults to this subset's Iso_exactR if not provided
    ev_iso = evaluate_obs_vs_null(coords, n_iso, ref_coords_for_iso=n_iso)
    if p0_ref is None:
        p0_ref = float(ev_iso['self_calibrated']['mean_p']['obs'])
    dtot = max(0.5 - p0_ref, 1e-12)

    print(f"    {'Null model':20s} | {'c/a_sim':>7s} {'fSDSS':>6s} | {'SelfEff':>7s} {'p_Eff':>7s} | {'Null_mP':>7s} | {'Self_mP':>7s} {'p_mP':>7s} {'p_lnD':>7s} | {'%expl(self)':>11s}")
    for nname, narr in nulls:
        ev = ev_iso if nname == 'Iso_exactR' else evaluate_obs_vs_null(coords, narr, ref_coords_for_iso=n_iso)
        ca_sim, f_sdss = null_geometry_diagnostics(narr, X_SUN_GALCEN, R_GC_TO_GAL, R_GC_TO_ICRS)
        sc = ev['self_calibrated']
        ic = ev['iso_scale']
        # ONE unified definition of % explained in EVERY row:
        # fraction of initial isotropic offset (0.500 - P_bar_ref) eliminated in self-calibrated P_bar
        pct_self = 100.0 * (sc['mean_p']['obs'] - p0_ref) / dtot
        # Also record isotropic-scale additive shift separately for diagnostic reference
        pct_iso_comb = 100.0 * ((ic['mean_p']['obs'] - p0_ref) + (0.5 - ic['mean_p']['null_mean'])) / dtot
        rec[nname] = {
            'ca_red_sim': ca_sim,
            'frac_sdss_sim': f_sdss,
            'self': sc,
            'on_iso': ic,
            'pct_explained_self': float(pct_self),
            'pct_explained_iso_comb_diag': float(pct_iso_comb),
        }
        print(f"    {nname:20s} | {ca_sim:7.3f} {f_sdss*100:5.1f}% | {sc['eff']['obs']*100:6.1f}% {sc['eff']['p_emp']:7.4f} | "
              f"{ic['mean_p']['null_mean']:7.3f} | {sc['mean_p']['obs']:7.3f} {sc['mean_p']['p_emp']:7.4f} {sc['mean_ln_d']['p_emp']:7.4f} | "
              f"{pct_self:10.1f}%")
    return rec, p0_ref


def run_unified_budget(M=20000):
    t0 = time.time()
    df56 = load_mw_catalog(os.path.join(DATA_DIR, 'dwarf_mw_lvdb_v1.1.3.csv'), julio26_only=False)
    df55 = df56[df56['has_6d']].reset_index(drop=True)
    df51 = load_mw_catalog(os.path.join(DATA_DIR, 'dwarf_mw_lvdb_v1.1.3.csv'), julio26_only=True)

    t25_64 = Tan25SelectionTable(os.path.join(DATA_DIR, 'tan25_selection_nside64.npz'))
    t25_32 = Tan25SelectionTable(os.path.join(DATA_DIR, 'tan25_selection_nside32.npz'))
    df54_noAntII = df55[df55['key'] != 'antlia_2'].reset_index(drop=True)
    df50_noAntII = df51[df51['key'] != 'antlia_2'].reset_index(drop=True)
    df_cens = df55[df55['key'].isin(t25_64.delve_census_keys)].reset_index(drop=True)
    pix_cens = t25_64.icrs_pix_for_radec(df_cens['ra'].values, df_cens['dec'].values)
    df_fp43 = df_cens[t25_64.tot_frac[pix_cens] > 0.0].reset_index(drop=True)

    with open(os.path.join(RES_DIR, 'full_results.json')) as f:
        full = json.load(f)
    lmc_core = set(full['part2_decomposition']['lmc_sets']['core'])
    lmc_ext = set(full['part2_decomposition']['lmc_sets']['ext'])
    fp2 = full['part2_decomposition']['footprint_sweep']['MW_LVDB56_full']['FP2_empirical_nonLMC']['weights']
    wd, ws, wsd, wn = fp2['DES'], fp2['South_other'], fp2['SDSS_NGC'], fp2['North_other']

    # Compute exact Tan+2025 relative weights metadata
    md = float(t25_64.w_pop_faint[t25_64.desy6_frac > 0.5].mean())
    ml = float(t25_64.w_pop_faint[t25_64.delvedr3_frac > 0.5].mean())
    mp = float(t25_64.w_pop_faint[t25_64.ps1d_frac > 0.5].mean())
    md_c = float(t25_64.w_pop_faint_censprop[t25_64.desy6_frac > 0.5].mean())
    ml_c = float(t25_64.w_pop_faint_censprop[t25_64.delvedr3_frac > 0.5].mean())
    mp_c = float(t25_64.w_pop_faint_censprop[t25_64.ps1d_frac > 0.5].mean())

    budget = {
        'definition_pct_explained': '100 * (P_bar_self - P_bar_Full_Iso) / (0.500 - P_bar_Full_Iso) = 100 * (1 - (0.500 - P_bar_self) / Delta_P_bar_tot), applied identically to every row.',
        'tan25_metadata': {
            'survey_areas_deg2': {
                'DES_Y6': float(t25_64.survey_areas_deg2[0]),
                'DELVE_DR3': float(t25_64.survey_areas_deg2[1]),
                'PS1_DR1': float(t25_64.survey_areas_deg2[2]),
                'TOTAL': float(t25_64.survey_areas_deg2.sum()),
            },
            'pop_model_medians': {
                'beta': float(t25_64.pop_model_medians[0]),
                'rcore_kpc': float(t25_64.pop_model_medians[1]),
                'sigma': float(t25_64.pop_model_medians[2]),
                'zp': float(t25_64.pop_model_medians[3]),
                'sp': float(t25_64.pop_model_medians[4]),
            },
            'w_pop_faint_mean': {'DES_Y6': md, 'DELVE_DR3': ml, 'PS1_DR1': mp},
            'w_pop_faint_ratios_vs_PS1': {'DES_Y6': md / mp, 'DELVE_DR3': ml / mp, 'PS1_DR1': 1.0},
            'w_pop_censprop_ratios_vs_PS1': {'DES_Y6': md_c / mp_c, 'DELVE_DR3': ml_c / mp_c, 'PS1_DR1': 1.0},
        },
    }

    base_configs = [
        # (name, df, allsky_mv_cut, antlia2_mode, run_faint, run_bright)
        ('MW_LVDB55_6D',      df55,         -12.5, 'allsky', True,  True),
        ('MW_LVDB54_noAntII', df54_noAntII, -12.5, 'allsky', False, True),
        ('MW_J26_51',         df51,         -12.5, 'allsky', True,  False),
        ('MW_J26_50_noAntII', df50_noAntII, -12.5, 'allsky', False, False),
        ('DELVE_Census_46',   df_cens,      -12.5, 'allsky', True,  True),
        ('DELVE_Footprint_43',df_fp43,       None, 'mask',   False, True),
    ]

    for base_name, df_base, mv_cut, ant2_m, run_faint, run_bright in base_configs:
        print(f"\n================ UNIFIED BUDGET: {base_name} (N={len(df_base)}, M={M}, mv_cut={mv_cut}, ant2={ant2_m}) ================")
        budget[base_name] = {'allsky_mv_cut': mv_cut, 'antlia2_mode': ant2_m}

        # Primary decomposition subsets (all referenced to Full + Iso_exactR of this base sample)
        main_subs = [
            ('Full',        df_base),
            ('NonLMC_core', df_base[~df_base['key'].isin(lmc_core)].reset_index(drop=True)),
            ('NonLMC_ext',  df_base[~df_base['key'].isin(lmc_ext)].reset_index(drop=True)),
        ]
        p0_full = None
        for sub_name, sub in main_subs:
            print(f"\n  [{base_name} / {sub_name} (N={len(sub)})]")
            rec, p0_used = eval_subset_nulls(
                sub, t25_64, wd, ws, wsd, wn, M=M, include_fp2=True, p0_ref=p0_full,
                allsky_mv_cut=mv_cut, antlia2_mode=ant2_m
            )
            if sub_name == 'Full':
                p0_full = p0_used
            budget[base_name][sub_name] = rec

        # Magnitude-split subsets (Faint referenced to Faint_all Iso_exactR; Bright referenced to Bright_all Iso_exactR)
        if run_faint:
            faint_subs = [
                ('Faint_all',         df_base[df_base['M_V'] > -8.0].reset_index(drop=True)),
                ('Faint_nonLMC_core', df_base[(df_base['M_V'] > -8.0) & (~df_base['key'].isin(lmc_core))].reset_index(drop=True)),
                ('Faint_nonLMC_ext',  df_base[(df_base['M_V'] > -8.0) & (~df_base['key'].isin(lmc_ext))].reset_index(drop=True)),
            ]
            p0_faint = None
            for sub_name, sub in faint_subs:
                print(f"\n  [{base_name} / {sub_name} (N={len(sub)})]")
                rec, p0_used = eval_subset_nulls(
                    sub, t25_64, wd, ws, wsd, wn, M=M, include_fp2=True, p0_ref=p0_faint,
                    allsky_mv_cut=mv_cut, antlia2_mode=ant2_m
                )
                if sub_name == 'Faint_all':
                    p0_faint = p0_used
                budget[base_name][sub_name] = rec

        # Bright-end non-circularity control check
        if run_bright:
            bright_subs = [
                ('Bright_all',    df_base[df_base['M_V'] <= -8.0].reset_index(drop=True)),
                ('Bright_nonLMC', df_base[(df_base['M_V'] <= -8.0) & (~df_base['key'].isin(lmc_core))].reset_index(drop=True)),
            ]
            p0_br = None
            for sub_name, sub in bright_subs:
                print(f"\n  [{base_name} / {sub_name} (N={len(sub)}) -- Non-Circularity Control]")
                rec, p0_used = eval_subset_nulls(
                    sub, t25_64, wd, ws, wsd, wn, M=M, include_fp2=True, p0_ref=p0_br,
                    allsky_mv_cut=mv_cut, antlia2_mode=ant2_m
                )
                if sub_name == 'Bright_all':
                    p0_br = p0_used
                budget[base_name][sub_name] = rec

    # Dedicated convergence & sensitivity checks for the independent Tan+2025 selection function
    print("\n================ TAN+2025 SELECTION-FUNCTION CONVERGENCE & SENSITIVITY ================")
    conv_sf = {}
    # 1. Pixel resolution: nside=32 vs nside=64 on MW_LVDB55_6D Full, NonLMC_core, Faint_nonLMC_core
    conv_sf['nside_convergence'] = {}
    for slbl, sub in [
        ('Full_55', df55),
        ('NonLMC_core_45', df55[~df55['key'].isin(lmc_core)].reset_index(drop=True)),
        ('Faint_nonLMC_core_33', df55[(df55['M_V'] > -8.0) & (~df55['key'].isin(lmc_core))].reset_index(drop=True)),
    ]:
        coords = sub[['X', 'Y', 'Z']].values.astype(np.float64)
        conv_sf['nside_convergence'][slbl] = {}
        for ns_lbl, tbl in [('nside32', t25_32), ('nside64', t25_64)]:
            e_pop = evaluate_obs_vs_null(coords, tbl.sample_sky(sub, 'pop', M=M, seed=811))['self_calibrated']
            e_op = evaluate_obs_vs_null(coords, tbl.sample_orbplane(sub, 'pop', M=M, seed=812))['self_calibrated']
            e_sat = evaluate_obs_vs_null(coords, tbl.sample_sky(sub, 'sat', M=M, seed=813))['self_calibrated']
            conv_sf['nside_convergence'][slbl][ns_lbl] = {
                'SF_T25_pop': {'mean_p': e_pop['mean_p']['obs'], 'p_mP': e_pop['mean_p']['p_emp'], 'eff': e_pop['eff']['obs'], 'p_eff': e_pop['eff']['p_emp']},
                'OrbP+SF_T25_pop': {'mean_p': e_op['mean_p']['obs'], 'p_mP': e_op['mean_p']['p_emp'], 'eff': e_op['eff']['obs'], 'p_eff': e_op['eff']['p_emp']},
                'SF_T25_sat': {'mean_p': e_sat['mean_p']['obs'], 'p_mP': e_sat['mean_p']['p_emp'], 'eff': e_sat['eff']['obs'], 'p_eff': e_sat['eff']['p_emp']},
            }
            print(f"  {slbl:22s} {ns_lbl}: SF_pop mP={e_pop['mean_p']['obs']:.4f} (p={e_pop['mean_p']['p_emp']:.4f}) | "
                  f"OrbP+SF_pop mP={e_op['mean_p']['obs']:.4f} (p={e_op['mean_p']['p_emp']:.4f}) | "
                  f"SF_sat mP={e_sat['mean_p']['obs']:.4f} (p={e_sat['mean_p']['p_emp']:.4f})")

    # 2. Population-model prior sensitivity: Tan+2025 empirical model (pop) vs 33 faint census properties (pop_cens)
    conv_sf['pop_prior_sensitivity'] = {}
    p0_55 = budget['MW_LVDB55_6D']['Full']['Iso_exactR']['self']['mean_p']['obs']
    for slbl, sub in [
        ('Full_55', df55),
        ('NonLMC_core_45', df55[~df55['key'].isin(lmc_core)].reset_index(drop=True)),
        ('NonLMC_ext_41', df55[~df55['key'].isin(lmc_ext)].reset_index(drop=True)),
        ('Faint_nonLMC_core_33', df55[(df55['M_V'] > -8.0) & (~df55['key'].isin(lmc_core))].reset_index(drop=True)),
    ]:
        coords = sub[['X', 'Y', 'Z']].values.astype(np.float64)
        e_pc = evaluate_obs_vs_null(coords, t25_64.sample_sky(sub, 'pop_cens', M=M, seed=821))['self_calibrated']
        e_opc = evaluate_obs_vs_null(coords, t25_64.sample_orbplane(sub, 'pop_cens', M=M, seed=822))['self_calibrated']
        pct_pc = 100.0 * (e_pc['mean_p']['obs'] - p0_55) / (0.5 - p0_55) if not slbl.startswith('Faint') else None
        pct_opc = 100.0 * (e_opc['mean_p']['obs'] - p0_55) / (0.5 - p0_55) if not slbl.startswith('Faint') else None
        conv_sf['pop_prior_sensitivity'][slbl] = {
            'SF_T25_pop_cens': {'mean_p': e_pc['mean_p']['obs'], 'p_mP': e_pc['mean_p']['p_emp'], 'p_lnD': e_pc['mean_ln_d']['p_emp'], 'pct_self': pct_pc},
            'OrbP+SF_T25_pop_cens': {'mean_p': e_opc['mean_p']['obs'], 'p_mP': e_opc['mean_p']['p_emp'], 'p_lnD': e_opc['mean_ln_d']['p_emp'], 'pct_self': pct_opc},
        }
        print(f"  Pop-prior censprop {slbl:22s}: SF_pop_cens mP={e_pc['mean_p']['obs']:.4f} (p={e_pc['mean_p']['p_emp']:.4f}) | "
              f"OrbP+SF_pop_cens mP={e_opc['mean_p']['obs']:.4f} (p={e_opc['mean_p']['p_emp']:.4f})")

    # 2b. Radius-conditioned selection sensitivity: SF_T25_pop (radius-averaged) vs SF_T25_popR (exact d_sun(u, r_i))
    conv_sf['popR_radius_conditioned'] = {}
    p0_cens = budget['DELVE_Census_46']['Full']['Iso_exactR']['self']['mean_p']['obs']
    for tag, slbl, sub, p0_v in [
        ('MW_LVDB55_6D', 'Full_55', df55, p0_55),
        ('MW_LVDB55_6D', 'NonLMC_core_45', df55[~df55['key'].isin(lmc_core)].reset_index(drop=True), p0_55),
        ('MW_LVDB55_6D', 'NonLMC_ext_41', df55[~df55['key'].isin(lmc_ext)].reset_index(drop=True), p0_55),
        ('MW_LVDB55_6D', 'Faint_nonLMC_core_33', df55[(df55['M_V'] > -8.0) & (~df55['key'].isin(lmc_core))].reset_index(drop=True), None),
        ('DELVE_Census_46', 'Full_46', df_cens, p0_cens),
        ('DELVE_Census_46', 'NonLMC_core_37', df_cens[~df_cens['key'].isin(lmc_core)].reset_index(drop=True), p0_cens),
        ('DELVE_Census_46', 'NonLMC_ext_33', df_cens[~df_cens['key'].isin(lmc_ext)].reset_index(drop=True), p0_cens),
        ('DELVE_Census_46', 'Faint_nonLMC_core_26', df_cens[(df_cens['M_V'] > -8.0) & (~df_cens['key'].isin(lmc_core))].reset_index(drop=True), None),
    ]:
        coords = sub[['X', 'Y', 'Z']].values.astype(np.float64)
        e_pr = evaluate_obs_vs_null(coords, t25_64.sample_sky(sub, 'popR', M=M, seed=825))['self_calibrated']
        e_opr = evaluate_obs_vs_null(coords, t25_64.sample_orbplane(sub, 'popR', M=M, seed=826))['self_calibrated']
        pct_pr = 100.0 * (e_pr['mean_p']['obs'] - p0_v) / (0.5 - p0_v) if p0_v is not None else None
        pct_opr = 100.0 * (e_opr['mean_p']['obs'] - p0_v) / (0.5 - p0_v) if p0_v is not None else None
        conv_sf['popR_radius_conditioned'][f'{tag}_{slbl}'] = {
            'SF_T25_popR': {'mean_p': e_pr['mean_p']['obs'], 'p_mP': e_pr['mean_p']['p_emp'], 'p_lnD': e_pr['mean_ln_d']['p_emp'], 'eff': e_pr['eff']['obs'], 'p_eff': e_pr['eff']['p_emp'], 'pct_self': pct_pr},
            'OrbP+SF_T25_popR': {'mean_p': e_opr['mean_p']['obs'], 'p_mP': e_opr['mean_p']['p_emp'], 'p_lnD': e_opr['mean_ln_d']['p_emp'], 'eff': e_opr['eff']['obs'], 'p_eff': e_opr['eff']['p_emp'], 'pct_self': pct_opr},
        }
        print(f"  Radius-cond popR {tag}/{slbl:20s}: SF_popR mP={e_pr['mean_p']['obs']:.4f} (p={e_pr['mean_p']['p_emp']:.4f}) | "
              f"OrbP+SF_popR mP={e_opr['mean_p']['obs']:.4f} (p={e_opr['mean_p']['p_emp']:.4f})")

    # 2c. Antlia II separate-support sensitivity on MW_LVDB55_6D (all-sky vs |b| > 10 deg Gaia avoidance)
    conv_sf['antlia2_bgt10_sensitivity'] = {}
    for slbl, sub in [
        ('Full_55', df55),
        ('NonLMC_core_45', df55[~df55['key'].isin(lmc_core)].reset_index(drop=True)),
        ('NonLMC_ext_41', df55[~df55['key'].isin(lmc_ext)].reset_index(drop=True)),
    ]:
        coords = sub[['X', 'Y', 'Z']].values.astype(np.float64)
        e_m = evaluate_obs_vs_null(coords, t25_64.sample_sky(sub, 'mask', M=M, seed=827, antlia2_mode='bgt10'))['self_calibrated']
        e_p = evaluate_obs_vs_null(coords, t25_64.sample_sky(sub, 'pop', M=M, seed=828, antlia2_mode='bgt10'))['self_calibrated']
        e_op = evaluate_obs_vs_null(coords, t25_64.sample_orbplane(sub, 'pop', M=M, seed=829, antlia2_mode='bgt10'))['self_calibrated']
        k_b, _, _, bas_b, W_b = t25_64.calibrate_kappa(sub, 'pop', seed=829, antlia2_mode='bgt10')
        e_vp = evaluate_obs_vs_null(coords, t25_64.sample_sky(sub, 'pop', M=M, seed=829, kappa=k_b, basis=bas_b, W_precomp=W_b, antlia2_mode='bgt10'))['self_calibrated']
        conv_sf['antlia2_bgt10_sensitivity'][slbl] = {
            'Mask_T25': {'mean_p': e_m['mean_p']['obs'], 'pct_self': 100.0 * (e_m['mean_p']['obs'] - p0_55) / (0.5 - p0_55)},
            'SF_T25_pop': {'mean_p': e_p['mean_p']['obs'], 'p_mP': e_p['mean_p']['p_emp'], 'pct_self': 100.0 * (e_p['mean_p']['obs'] - p0_55) / (0.5 - p0_55)},
            'OrbP+SF_T25_pop': {'mean_p': e_op['mean_p']['obs'], 'p_mP': e_op['mean_p']['p_emp'], 'pct_self': 100.0 * (e_op['mean_p']['obs'] - p0_55) / (0.5 - p0_55)},
            'VPOS+SF_T25_pop_rec': {'mean_p': e_vp['mean_p']['obs'], 'p_mP': e_vp['mean_p']['p_emp'], 'pct_self': 100.0 * (e_vp['mean_p']['obs'] - p0_55) / (0.5 - p0_55)},
        }
        print(f"  Antlia II |b|>10 {slbl:18s}: SF_pop={e_p['mean_p']['obs']:.3f} ({100*(e_p['mean_p']['obs']-p0_55)/(0.5-p0_55):.1f}%), "
              f"OrbP+SF={e_op['mean_p']['obs']:.3f} ({100*(e_op['mean_p']['obs']-p0_55)/(0.5-p0_55):.1f}%), "
              f"VPOS+SF={e_vp['mean_p']['obs']:.3f} ({100*(e_vp['mean_p']['obs']-p0_55)/(0.5-p0_55):.1f}%)")

    # 3. M_null convergence on SF_T25_pop & OrbP+SF_T25_pop (5,000 -> 20,000 -> 50,000)
    conv_sf['M_null_tan25'] = {}
    coords55 = df55[['X', 'Y', 'Z']].values.astype(np.float64)
    for M_val in (5000, 20000, 50000):
        e1 = evaluate_obs_vs_null(coords55, t25_64.sample_sky(df55, 'pop', M=M_val, seed=830 + M_val))['self_calibrated']
        e2 = evaluate_obs_vs_null(coords55, t25_64.sample_orbplane(df55, 'pop', M=M_val, seed=831 + M_val))['self_calibrated']
        conv_sf['M_null_tan25'][str(M_val)] = {
            'SF_T25_pop_mP': e1['mean_p']['obs'], 'SF_T25_pop_p': e1['mean_p']['p_emp'],
            'OrbP_SF_T25_pop_mP': e2['mean_p']['obs'], 'OrbP_SF_T25_pop_p': e2['mean_p']['p_emp'],
        }
        print(f"  M={M_val:6d} (MW_LVDB55_6D): SF_T25_pop mP={e1['mean_p']['obs']:.4f} (p={e1['mean_p']['p_emp']:.4f}) | "
              f"OrbP+SF_T25_pop mP={e2['mean_p']['obs']:.4f} (p={e2['mean_p']['p_emp']:.4f})")
    budget['tan25_convergence'] = conv_sf

    # 4. LMC 6D observational error propagation check (M10_L15, 200 coupled LMC+sat draws)
    print("\n================ LMC 6D ERROR PROPAGATION CHECK (M10_L15, 200 coupled LMC+sat draws) ================")
    rng = np.random.default_rng(888)
    pos_mc, vel_mc, _, _ = sample_obs_mc_6d(df56, 200, rng)
    lmc_i = df56.index[df56['key'] == 'lmc'][0]
    pp = pot_params_tuple('M10_L15')
    check_keys = ['carina_2', 'carina_3', 'hydrus_1', 'pictor_2', 'smc', 'reticulum_2', 'delve_2', 'phoenix_2', 'horologium_1', 'tucana_4', 'grus_2']
    k2i = {r['key']: i for i, r in df56.iterrows()}
    counts_vir = {k: 0 for k in check_keys}
    counts_long = {k: 0 for k in check_keys}
    for m in range(200):
        t_arr, xmw, vmw, xlmc, vlmc = integrate_mw_lmc_2body(pos_mc[lmc_i, m], vel_mc[lmc_i, m], pp, -5.0, 0.004, use_df=True)
        dt_s = t_arr[1] - t_arr[0]
        x0_sub = np.array([pos_mc[k2i[k], m] for k in check_keys])
        v0_sub = np.array([vel_mc[k2i[k], m] for k in check_keys])
        pt, vt = integrate_particles_in_mw_lmc(x0_sub, v0_sub, xmw, xlmc, pp, dt_s, stride=3)
        xmw_s, xlmc_s, vlmc_s = xmw[::3], xlmc[::3], vlmc[::3]
        for idx_k, k in enumerate(check_keys):
            _, _, _, _, _, bv, _, b2 = evaluate_lmc_association(pt[idx_k:idx_k+1], vt[idx_k:idx_k+1], xmw_s, xlmc_s, vlmc_s, pp, 137.0)
            counts_vir[k] += int(bv[0])
            counts_long[k] += int(b2[0])

    lmc_err_check = {}
    for k in check_keys:
        lmc_err_check[k] = {'P_vir_with_LMCerr': counts_vir[k] / 200.0, 'P_long_with_LMCerr': counts_long[k] / 200.0}
        print(f"  {k:14s}: P_vir(with LMC err)={counts_vir[k]/200:.3f}, P_long(with LMC err)={counts_long[k]/200:.3f}")

    budget['lmc_obs_err_check'] = lmc_err_check
    with open(os.path.join(RES_DIR, 'unified_budget.json'), 'w') as f:
        json.dump(budget, f, indent=2)
    print(f"\nSaved results/unified_budget.json in {time.time() - t0:.1f} s")


if __name__ == '__main__':
    run_unified_budget(M=20000)

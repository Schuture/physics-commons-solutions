"""
Part 3 & Part 4:
  - Full 6D dynamical & binding audit of ALL MW candidate pairs (P < 0.25) across
    LVDB v1.1.3 (56 sat) and Julio+2026 (51 sat) + M* >= 1e4 Msun (25 sat):
      * 1D vs 3D minimum binding mass M_bound,los vs M_bound,3D (MC medians, 16-84%, 5th pct)
      * Exact Hill / tidal-radius test r_tidal / dR_3D using abundance-matching peak halo mass upper limits
      * Quantitative 3D orbital-pole separation Delta_theta_pole + exact isotropic null p-value
        + alignment with LMC orbital pole and MW VPOS normal
      * Specific energy & angular momentum separation (Delta E, Delta L)
      * Full 6D backward orbital integration (-5 Gyr, N_MC=1000/pair across MW_static & live MW+LMC potentials):
        past minimum pair separation d_min, t_min, v_rel(t_min), and common-infall probability P_coinfall
      * Direct comparison of every pair's 6D kinematics against 6D phase-randomized chance passages
  - Classical (N=11) LambdaCDM simulation comparison using Sawala+2023 202 SIBELIUS-DARK halos
    (with and without orphan disruption correction), testing spatial flattening c/a vs pairing efficiency!
"""
import os
import math
import json
import numpy as np
import pandas as pd
from numba import njit

from coords_and_data import (
    load_mw_catalog, G_KPC, CLASSICAL_11_KEYS
)
from orbit_engine import (
    pot_params_tuple, integrate_mw_lmc_2body, integrate_particles_in_mw_lmc,
    mw_enclosed_mass, specific_energy_mw
)
from lmc_membership import sample_obs_mc_6d
from clustering_nulls import (
    compute_internal_nn_batch, compute_vpos_inertia, _sample_directions_masked,
    evaluate_obs_vs_null, X_SUN_GALCEN, R_GC_TO_GAL
)


def max_plausible_halo_mass(log10_mstar):
    """
    Generous pre-infall peak halo mass upper limit M_halo,max(M_star) [Msun]
    from standard abundance matching + 2-sigma scatter (Behroozi+2019, Nadler+2020, Read+2017):
      - LMC-scale (log M* >= 8.5): 2.0e11 Msun
      - Classical dSph (log M* in [6.5, 8.5)): 3.0e10 Msun
      - Bright dSph (log M* in [5.0, 6.5)): 1.5e10 Msun
      - Ultra-faint (log M* < 5.0): 1.0e10 Msun (very generous upper bound; typical UFD halos are 1e8-3e9 Msun!)
    """
    if not np.isfinite(log10_mstar):
        return 1.0e10
    if log10_mstar >= 9.0:
        return 2.0e11
    elif log10_mstar >= 8.0:
        return 5.0e10
    elif log10_mstar >= 6.5:
        return 3.0e10
    elif log10_mstar >= 5.0:
        return 1.5e10
    else:
        return 1.0e10


@njit
def pair_past_closest_approach(p1, v1, p2, v2, t_arr):
    """
    p1, v1, p2, v2: (n_mc, n_t, 3) inertial trajectories.
    Returns per MC draw:
      d_min_all: min separation over all t <= 0
      d_min_past: min separation over t <= -0.1 Gyr (excluding present proximity)
      t_at_min_past: time of d_min_past [Gyr]
      v_at_min_past: 3D relative speed at t_at_min_past [km/s]
      frac_close_50: fraction of time in [-3, 0] Gyr with separation < 50 kpc
      frac_close_25: fraction of time in [-3, 0] Gyr with separation < 25 kpc
    """
    n_mc = p1.shape[0]
    n_t = p1.shape[1]
    d_min_all = np.empty(n_mc, dtype=np.float64)
    d_min_past = np.empty(n_mc, dtype=np.float64)
    t_min_past = np.empty(n_mc, dtype=np.float64)
    v_min_past = np.empty(n_mc, dtype=np.float64)
    frac_50 = np.empty(n_mc, dtype=np.float64)
    frac_25 = np.empty(n_mc, dtype=np.float64)

    for m in range(n_mc):
        dm_all = 1e9
        dm_past = 1e9
        best_k = 0
        c50 = 0
        c25 = 0
        n3 = 0
        for k in range(n_t):
            dx = p1[m, k, 0] - p2[m, k, 0]
            dy = p1[m, k, 1] - p2[m, k, 1]
            dz = p1[m, k, 2] - p2[m, k, 2]
            d = math.sqrt(dx * dx + dy * dy + dz * dz)
            if d < dm_all:
                dm_all = d
            if t_arr[k] <= -0.10:
                if d < dm_past:
                    dm_past = d
                    best_k = k
            if t_arr[k] >= -3.0:
                n3 += 1
                if d < 50.0:
                    c50 += 1
                if d < 25.0:
                    c25 += 1

        dvx = v1[m, best_k, 0] - v2[m, best_k, 0]
        dvy = v1[m, best_k, 1] - v2[m, best_k, 1]
        dvz = v1[m, best_k, 2] - v2[m, best_k, 2]
        d_min_all[m] = dm_all
        d_min_past[m] = dm_past
        t_min_past[m] = t_arr[best_k]
        v_min_past[m] = math.sqrt(dvx * dvx + dvy * dvy + dvz * dvz)
        frac_50[m] = c50 / float(max(1, n3))
        frac_25[m] = c25 / float(max(1, n3))

    return d_min_all, d_min_past, t_min_past, v_min_past, frac_50, frac_25


def audit_candidate_pairs(df, pair_list, n_mc_stat=10000, n_mc_orb=500,
                          pot_names=('MW_static', 'M10_L15', 'M08_L15', 'M10_L20'),
                          t_back=-5.0, dt=0.002, stride=5, seed=123):
    """
    Full 6D dynamical & binding audit for every (key1, key2) pair in pair_list.
    """
    rng = np.random.default_rng(seed)
    pos_mc, vel_mc, _, vlos_mc = sample_obs_mc_6d(df, n_mc_stat, rng)
    key_to_idx = {r['key']: i for i, r in df.iterrows()}

    # Reference poles: LMC orbital pole & classical VPOS normal
    lmc_i = key_to_idx['lmc']
    L_lmc = np.cross(df.loc[lmc_i, ['X', 'Y', 'Z']].values.astype(float),
                     df.loc[lmc_i, ['VX', 'VY', 'VZ']].values.astype(float))
    Lhat_lmc = L_lmc / np.linalg.norm(L_lmc)

    # Classical 11 VPOS normal (unweighted & reduced)
    cl_coords = df[df['key'].isin(CLASSICAL_11_KEYS)][['X', 'Y', 'Z']].values.astype(float)
    _, _, cl_basis = compute_vpos_inertia(cl_coords, reduced=False)
    n_vpos = cl_basis[2]
    # Orient n_vpos parallel to LMC pole (co-orbiting VPOS sense, l~169 deg, b~-3 deg)
    if np.dot(n_vpos, Lhat_lmc) < 0:
        n_vpos = -n_vpos

    # Pre-integrate MW+LMC trajectories for each potential
    x_lmc0 = df.loc[lmc_i, ['X', 'Y', 'Z']].values.astype(np.float64)
    v_lmc0 = df.loc[lmc_i, ['VX', 'VY', 'VZ']].values.astype(np.float64)
    mw_lmc_trajs = {}
    for pname in pot_names:
        pp = pot_params_tuple(pname)
        t_arr, xmw, vmw, xlmc, vlmc = integrate_mw_lmc_2body(x_lmc0, v_lmc0, pp, t_back, dt, use_df=(pp[10] > 0))
        mw_lmc_trajs[pname] = (pp, t_arr, xmw, xlmc)

    # Pre-integrate all unique satellites appearing in pair_list (first n_mc_orb draws)
    unique_keys = sorted({k for pair in pair_list for k in pair})
    sat_orbits = {pname: {} for pname in pot_names}
    for pname in pot_names:
        pp, t_arr, xmw, xlmc = mw_lmc_trajs[pname]
        dt_s = t_arr[1] - t_arr[0]
        for k in unique_keys:
            idx = key_to_idx[k]
            if not df.loc[idx, 'has_6d']:
                continue
            p_tr, v_tr = integrate_particles_in_mw_lmc(
                pos_mc[idx, :n_mc_orb], vel_mc[idx, :n_mc_orb], xmw, xlmc, pp, dt_s, stride=stride
            )
            sat_orbits[pname][k] = (p_tr, v_tr)

    p_fid = pot_params_tuple('M10_L15')
    records = []

    for k1, k2 in pair_list:
        i1, i2 = key_to_idx[k1], key_to_idx[k2]
        r1, r2 = df.loc[i1], df.loc[i2]
        if not (r1['has_6d'] and r2['has_6d']):
            continue

        p1, v1 = pos_mc[i1], vel_mc[i1]
        p2, v2 = pos_mc[i2], vel_mc[i2]

        dr_vec = p1 - p2
        dv_vec = v1 - v2
        dr_3d = np.linalg.norm(dr_vec, axis=1)
        dv_3d = np.linalg.norm(dv_vec, axis=1)
        dv_los = np.abs(vlos_mc[i1] - vlos_mc[i2])

        # Binding masses (in 10^9 Msun)
        M_b_los = (dr_3d * dv_los**2) / (2.0 * G_KPC) / 1e9
        M_b_3d = (dr_3d * dv_3d**2) / (2.0 * G_KPC) / 1e9

        # Generous abundance-matching halo mass upper bound for pair
        M_halo_max_sum = (max_plausible_halo_mass(r1['mass_stellar']) + max_plausible_halo_mass(r2['mass_stellar'])) / 1e9
        # Tidal radius (Hill sphere) at mean Galactocentric distance
        d_host_avg = 0.5 * (np.linalg.norm(p1, axis=1) + np.linalg.norm(p2, axis=1))
        M_mw_enc = np.array([
            mw_enclosed_mass(d, p_fid[0], p_fid[1], p_fid[2], p_fid[5], p_fid[6], p_fid[7], p_fid[8], p_fid[9])
            for d in d_host_avg
        ])
        # Max tidal radius if pair had mass M_halo_max_sum
        r_tid_max = d_host_avg * ((M_halo_max_sum * 1e9) / (3.0 * M_mw_enc))**(1.0 / 3.0)
        # Actual tidal radius required to match M_b_3d (Evslin 2014 check):
        r_tid_req = d_host_avg * ((M_b_3d * 1e9) / (3.0 * M_mw_enc))**(1.0 / 3.0)

        p_bound_energy_3d = float(np.mean(M_b_3d <= M_halo_max_sum))
        p_bound_tidal = float(np.mean(r_tid_max >= dr_3d))
        p_bound_full = float(np.mean((M_b_3d <= M_halo_max_sum) & (r_tid_max >= dr_3d)))

        # 3D orbital poles
        L1 = np.cross(p1, v1)
        L2 = np.cross(p2, v2)
        L1m = np.linalg.norm(L1, axis=1)
        L2m = np.linalg.norm(L2, axis=1)
        L1h = L1 / np.maximum(L1m[:, None], 1e-12)
        L2h = L2 / np.maximum(L2m[:, None], 1e-12)
        cos_th = np.clip(np.sum(L1h * L2h, axis=1), -1.0, 1.0)
        dtheta_pole = np.rad2deg(np.arccos(cos_th))
        # Exact isotropic probability of two random unit vectors being within dtheta_pole: (1 - cos(theta))/2
        p_pole_iso_med = float(0.5 * (1.0 - np.cos(np.deg2rad(np.median(dtheta_pole)))))
        p_pole_lt20 = float(np.mean(dtheta_pole < 20.0))
        p_pole_lt30 = float(np.mean(dtheta_pole < 30.0))

        # Angles to LMC pole & VPOS normal
        th1_lmc = float(np.median(np.rad2deg(np.arccos(np.clip(L1h @ Lhat_lmc, -1.0, 1.0)))))
        th2_lmc = float(np.median(np.rad2deg(np.arccos(np.clip(L2h @ Lhat_lmc, -1.0, 1.0)))))
        th1_vpos = float(np.median(np.rad2deg(np.arccos(np.clip(np.abs(L1h @ n_vpos), -1.0, 1.0)))))
        th2_vpos = float(np.median(np.rad2deg(np.arccos(np.clip(np.abs(L2h @ n_vpos), -1.0, 1.0)))))

        # Specific energy & angular momentum difference (in static fiducial MW potential)
        E1 = specific_energy_mw(p1, v1, p_fid)
        E2 = specific_energy_mw(p2, v2, p_fid)
        dE_kms2 = np.abs(E1 - E2) / 1e4  # in 10^4 (km/s)^2
        dL_frac = np.abs(L1m - L2m) / (0.5 * (L1m + L2m))

        rec = {
            'pair': f"{r1['name']} -- {r2['name']}",
            'k1': k1, 'k2': k2,
            'host1': r1['host'], 'host2': r2['host'],
            'M_V1': float(r1['M_V']), 'M_V2': float(r2['M_V']),
            'dR_med': float(np.median(dr_3d)),
            'dR_16': float(np.percentile(dr_3d, 16)),
            'dR_84': float(np.percentile(dr_3d, 84)),
            'dv_los_med': float(np.median(dv_los)),
            'dv_3d_med': float(np.median(dv_3d)),
            'dv_3d_16': float(np.percentile(dv_3d, 16)),
            'dv_3d_84': float(np.percentile(dv_3d, 84)),
            'M_bound_los_med': float(np.median(M_b_los)),
            'M_bound_3d_med': float(np.median(M_b_3d)),
            'M_bound_3d_p05': float(np.percentile(M_b_3d, 5)),
            'M_bound_3d_p16': float(np.percentile(M_b_3d, 16)),
            'M_bound_3d_p84': float(np.percentile(M_b_3d, 84)),
            'M_halo_max': float(M_halo_max_sum),
            'r_tid_max_med': float(np.median(r_tid_max)),
            'P_bound_3d': p_bound_energy_3d,
            'P_bound_tidal': p_bound_tidal,
            'P_bound_full': p_bound_full,
            'dtheta_pole_med': float(np.median(dtheta_pole)),
            'dtheta_pole_16': float(np.percentile(dtheta_pole, 16)),
            'dtheta_pole_84': float(np.percentile(dtheta_pole, 84)),
            'p_pole_iso': p_pole_iso_med,
            'P_pole_lt20': p_pole_lt20,
            'P_pole_lt30': p_pole_lt30,
            'th1_lmc': th1_lmc, 'th2_lmc': th2_lmc,
            'th1_vpos': th1_vpos, 'th2_vpos': th2_vpos,
            'dE_1e4_med': float(np.median(dE_kms2)),
            'dL_frac_med': float(np.median(dL_frac)),
        }

        # Backward orbital integration across potentials
        for pname in pot_names:
            t_s = mw_lmc_trajs[pname][1][::stride]
            pt1, vt1 = sat_orbits[pname][k1]
            pt2, vt2 = sat_orbits[pname][k2]
            dm_all, dm_past, tm_past, vm_past, f50, f25 = pair_past_closest_approach(pt1, vt1, pt2, vt2, t_s)
            rec[f'dmin_past_{pname}'] = float(np.median(dm_past))
            rec[f'tmin_past_{pname}'] = float(np.median(tm_past))
            rec[f'vmin_past_{pname}'] = float(np.median(vm_past))
            rec[f'P_coinfall_{pname}'] = float(np.mean((dm_past < 15.0) & (vm_past < 100.0)))
            rec[f'P_close25_{pname}'] = float(np.mean(dm_past < 25.0))
            rec[f'frac50_3gyr_{pname}'] = float(np.median(f50))

        records.append(rec)

    return pd.DataFrame(records)


def classical_sibelius_comparison(df56, sib_npz_path, M_iso=20000, seed=777):
    """
    Part 4: Compare the 11 classical MW satellites against 202 SIBELIUS-DARK LambdaCDM
    MW-analog halos (Sawala+2023) both WITH orphans (complete) and WITHOUT orphans (remnants),
    testing both overall pairing efficiency and whether flattened halos (c/a < 0.25) have higher pairing!
    """
    cl = df56[df56['key'].isin(CLASSICAL_11_KEYS)].reset_index(drop=True)
    cl_coords = cl[['X', 'Y', 'Z']].values.astype(np.float64)
    cl_r = np.linalg.norm(cl_coords, axis=1)
    cl_ca, _, _ = compute_vpos_inertia(cl_coords, reduced=False)
    cl_ca_red, _, _ = compute_vpos_inertia(cl_coords, reduced=True)

    # Evaluate observed classical 11 vs exact-radius isotropic (no sky mask since classical 11 are all-sky complete,
    # AND also check |b|>15 deg mask!)
    eye = np.eye(3)
    rmat = np.broadcast_to(cl_r[None, :], (M_iso, len(cl_r))).copy()
    null_iso_allsky = _sample_directions_masked(rmat, 0.0, 0, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, seed)
    null_iso_b15 = _sample_directions_masked(rmat, 15.0, 2, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, seed + 1)
    mw_allsky = evaluate_obs_vs_null(cl_coords, null_iso_allsky)['self_calibrated']
    mw_b15 = evaluate_obs_vs_null(cl_coords, null_iso_b15)['self_calibrated']

    # Now evaluate all 202 SIBELIUS-DARK halos (complete & remnants)
    sib = np.load(sib_npz_path)
    mw_pos = sib['mw_pos']  # (202, 3) Mpc

    out = {
        'mw_classical_11': {
            'c_over_a': float(cl_ca),
            'c_over_a_red': float(cl_ca_red),
            'vs_iso_allsky': mw_allsky,
            'vs_iso_b15': mw_b15,
        }
    }

    for mode, key in [('complete_with_orphans', 'sat_pos_complete'), ('remnants_no_orphans', 'sat_pos_remnants')]:
        # Relative positions in kpc
        rel = (sib[key] - mw_pos[:, None, :]) * 1000.0  # (202, 11, 3) kpc
        n_halos = rel.shape[0]
        ca_arr = np.empty(n_halos)
        ca_red_arr = np.empty(n_halos)
        eff_arr = np.empty(n_halos)
        np_arr = np.empty(n_halos)
        meanp_arr = np.empty(n_halos)

        M_h = 2000  # 2000 isotropic draws per halo (exact radii of that halo)
        for h in range(n_halos):
            hc = rel[h]
            ca_arr[h], _, _ = compute_vpos_inertia(hc, reduced=False)
            ca_red_arr[h], _, _ = compute_vpos_inertia(hc, reduced=True)
            hr = np.linalg.norm(hc, axis=1)
            h_rmat = np.broadcast_to(hr[None, :], (M_h, 11)).copy()
            h_null = _sample_directions_masked(h_rmat, 0.0, 0, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, seed + 100 + h)
            h_res = evaluate_obs_vs_null(hc, h_null)['self_calibrated']
            eff_arr[h] = h_res['eff']['obs']
            np_arr[h] = h_res['n_p_lt']['obs']
            meanp_arr[h] = h_res['mean_p']['obs']

        flat = ca_arr < 0.25
        round_h = ca_arr >= 0.35
        corr_ca_eff = float(np.corrcoef(ca_arr, eff_arr)[0, 1])
        corr_ca_meanp = float(np.corrcoef(ca_arr, meanp_arr)[0, 1])
        out[mode] = {
            'n_halos': int(n_halos),
            'eff_mean': float(np.mean(eff_arr)),
            'eff_sd': float(np.std(eff_arr, ddof=1)),
            'eff_med': float(np.median(eff_arr)),
            'frac_ge_mw_eff': float(np.mean(eff_arr >= mw_allsky['eff']['obs'])),
            'mean_p_mean': float(np.mean(meanp_arr)),
            'frac_le_mw_mean_p': float(np.mean(meanp_arr <= mw_allsky['mean_p']['obs'])),
            'n_flat_ca_lt025': int(np.sum(flat)),
            'eff_flat_mean': float(np.mean(eff_arr[flat])) if np.any(flat) else float('nan'),
            'eff_round_mean': float(np.mean(eff_arr[round_h])) if np.any(round_h) else float('nan'),
            'mean_p_flat': float(np.mean(meanp_arr[flat])) if np.any(flat) else float('nan'),
            'mean_p_round': float(np.mean(meanp_arr[round_h])) if np.any(round_h) else float('nan'),
            'corr_ca_eff': corr_ca_eff,
            'corr_ca_meanp': corr_ca_meanp,
        }
    return out

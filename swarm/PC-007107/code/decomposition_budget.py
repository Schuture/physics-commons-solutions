"""
Unified decomposition budget table on MW_LVDB55_6D (N=55) and MW_J26_51 (N=51),
including:
  - Combined OrbPlane-exactR + Survey Footprint null
  - Exact fractional accounting of both threshold-free Delta(mean_P) and Eff% across:
      (1) LMC-infall group (core 10 vs extended 14)
      (2) Shared individual 6D orbital planes (OrbPlane-exactR) vs global VPOS spatial flattening
      (3) Inhomogeneous UFD survey footprint (FP2)
      (4) Residual non-LMC phase-synchronized pairs
  - LMC observational 6D uncertainty propagation check on LMC membership probabilities.
"""
import os
import sys
import json
import math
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
from orbit_engine import pot_params_tuple, integrate_mw_lmc_2body, integrate_particles_in_mw_lmc
from lmc_membership import sample_obs_mc_6d, evaluate_lmc_association


@njit
def sample_orbplane_footprint_combined(obs_pos, Lhat, is_faint, M, b_cut_deg,
                                       w_des, w_south_other, w_sdss_ngc, w_north_other,
                                       xsun, R_gc2gal, R_gc2icrs, seed):
    """
    Combined exact-radius individual 6D orbital planes + optical survey footprint weighting:
    For each satellite i, samples phase phi along its exact orbital plane perp to Lhat_i.
    If is_faint[i] == 1, applies survey-zone weight w(ra, dec, b) * I(|b| > b_cut_deg);
    if is_faint[i] == 0 (all-sky complete bright dwarf), applies uniform |b| > b_cut_deg only.
    Pass is_faint = all-ones to apply FP weights to all satellites, or (M_V > -8) for faint-only.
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
        # Reduced inertia tensor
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


def run_unified_budget(M=20000):
    df56 = load_mw_catalog(os.path.join(DATA_DIR, 'dwarf_mw_lvdb_v1.1.3.csv'), julio26_only=False)
    df55 = df56[df56['has_6d']].reset_index(drop=True)
    df51 = load_mw_catalog(os.path.join(DATA_DIR, 'dwarf_mw_lvdb_v1.1.3.csv'), julio26_only=True)

    with open(os.path.join(RES_DIR, 'full_results.json')) as f:
        full = json.load(f)
    lmc_core = set(full['part2_decomposition']['lmc_sets']['core'])
    lmc_ext = set(full['part2_decomposition']['lmc_sets']['ext'])
    fp2 = full['part2_decomposition']['footprint_sweep']['MW_LVDB56_full']['FP2_empirical_nonLMC']['weights']
    wd, ws, wsd, wn = fp2['DES'], fp2['South_other'], fp2['SDSS_NGC'], fp2['North_other']

    eye = np.eye(3)
    budget = {}

    for base_name, df_base in [('MW_LVDB55_6D', df55), ('MW_J26_51', df51)]:
        print(f"\n================ UNIFIED BUDGET: {base_name} (N={len(df_base)}) ================")
        budget[base_name] = {}
        subsets = [
            ('Full',         df_base),
            ('NonLMC_core',  df_base[~df_base['key'].isin(lmc_core)].reset_index(drop=True)),
            ('NonLMC_ext',   df_base[~df_base['key'].isin(lmc_ext)].reset_index(drop=True)),
        ]
        for sub_name, sub in subsets:
            coords = sub[['X', 'Y', 'Z']].values.astype(float)
            Lhat = sub[['Lhat_x', 'Lhat_y', 'Lhat_z']].values.astype(float)
            is_faint = (sub['M_V'].values > -8.0).astype(np.int8)
            all_ones = np.ones(len(sub), dtype=np.int8)
            radii = np.linalg.norm(coords, axis=1)
            N = len(coords)
            rmat = np.broadcast_to(radii[None, :], (M, N)).copy()
            obs_sdss_frac = sum(is_in_sdss_ngc(r['ra'], r['dec'], r['b_calc']) for _, r in sub.iterrows()) / float(N)

            n_iso = _sample_directions_masked(rmat, 15.0, 2, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 701)
            kappa, ca_r, _, basis = calibrate_watson_kappa(coords, 15.0, 2, seed=702)
            n_vpos = _sample_directions_masked(rmat, 15.0, 2, kappa, basis, X_SUN_GALCEN, R_GC_TO_GAL, 703)
            n_orbp = sample_orbplane_exact_radius(coords, Lhat, M, 15.0, X_SUN_GALCEN, R_GC_TO_GAL, 704)
            n_fp = sample_footprint_weighted(rmat, 15.0, wd, ws, wsd, wn, X_SUN_GALCEN, R_GC_TO_GAL, R_GC_TO_ICRS, 705)
            # Physically consistent magnitude-split: bright M_V <= -8 unweighted in orbital planes, faint weighted by FP2!
            n_orbp_fp_faint = sample_orbplane_footprint_combined(coords, Lhat, is_faint, M, 15.0, wd, ws, wsd, wn, X_SUN_GALCEN, R_GC_TO_GAL, R_GC_TO_ICRS, 706)
            # Also all-satellites weighted (for comparison)
            n_orbp_fp_all = sample_orbplane_footprint_combined(coords, Lhat, all_ones, M, 15.0, wd, ws, wsd, wn, X_SUN_GALCEN, R_GC_TO_GAL, R_GC_TO_ICRS, 708)
            # Jointly calibrated VPOS + FP2 (zero over-flattening: kappa calibrated INSIDE FP2 sampler to match obs c/a_red!)
            kappa_j, _, _, basis_j = calibrate_watson_kappa_with_fp(coords, wd, ws, wsd, wn, b_cut_deg=15.0, seed=709)
            n_vpos_fp_recal = sample_vpos_footprint_combined(rmat, 15.0, kappa_j, basis_j, wd, ws, wsd, wn, X_SUN_GALCEN, R_GC_TO_GAL, R_GC_TO_ICRS, 707)

            nulls = [
                ('Iso_exactR',       n_iso),
                ('OrbPlane_exR',     n_orbp),
                ('VPOS_spatial',     n_vpos),
                ('FP2_survey',       n_fp),
                ('OrbP+FP2_faint',   n_orbp_fp_faint),
                ('OrbP+FP2_all',     n_orbp_fp_all),
                ('VPOS+FP2_recal',   n_vpos_fp_recal),
            ]
            budget[base_name][sub_name] = {'N': N, 'c_over_a_red': float(ca_r), 'obs_frac_sdss': float(obs_sdss_frac), 'kappa_vpos_only': float(kappa), 'kappa_vpos_fp_joint': float(kappa_j)}
            print(f"\n  [{sub_name} (N={N}, obs c/a_red={ca_r:.3f}, obs frac_SDSS={obs_sdss_frac*100:.1f}%, k_VPOS={kappa:.2f}, k_joint={kappa_j:.2f})]")
            print(f"    {'Null model':16s} | {'c/a_sim':>7s} {'fSDSS':>6s} | {'Eff_obs':>7s} {'NullEff':>7s} | {'SelfEff':>7s} {'p_Eff':>7s} | {'mP_iso':>6s} {'Null_mP':>7s} | {'Self_mP':>7s} {'p_mP':>7s} {'p_lnD':>7s}")
            for nname, narr in nulls:
                ev = evaluate_obs_vs_null(coords, narr, ref_coords_for_iso=n_iso)
                ca_sim, f_sdss = null_geometry_diagnostics(narr, X_SUN_GALCEN, R_GC_TO_GAL, R_GC_TO_ICRS)
                sc = ev['self_calibrated']
                ic = ev['iso_scale']
                budget[base_name][sub_name][nname] = {'ca_red_sim': ca_sim, 'frac_sdss_sim': f_sdss, 'self': sc, 'on_iso': ic}
                print(f"    {nname:16s} | {ca_sim:7.3f} {f_sdss*100:5.1f}% | {ic['eff']['obs']*100:6.1f}% {ic['eff']['null_mean']*100:6.1f}% | "
                      f"{sc['eff']['obs']*100:6.1f}% {sc['eff']['p_emp']:7.4f} | "
                      f"{ic['mean_p']['obs']:6.3f} {ic['mean_p']['null_mean']:7.3f} | "
                      f"{sc['mean_p']['obs']:7.3f} {sc['mean_p']['p_emp']:7.4f} {sc['mean_ln_d']['p_emp']:7.4f}")

    # Quick check: LMC's own 6D observational error propagation on LMC membership (M10_L15, 200 coupled LMC draws)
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
    print("\nSaved results/unified_budget.json")


if __name__ == '__main__':
    run_unified_budget(M=20000)

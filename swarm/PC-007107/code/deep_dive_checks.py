"""
Deep-dive physical & statistical checks for PC-007107:
  1. Disentangling SDSS NGC survey footprint vs Northern VPOS polar geometry
  2. Explaining OrbDyn-MW vs OrbPlane-exactR via pericenter-phase radial compression
  3. Non-LMC residual pair list & collective 6D kinematic coherence test vs chance close pairs
  4. Exact 3D velocity covariance chi^2 test (noise-unbiased) & halo-mass sensitivity for binding
  5. Exact statistical significance tests on 202 SIBELIUS-DARK halos (Flat vs Round)
"""
import os
import sys
import json
import numpy as np
import pandas as pd
from scipy.stats import chi2, spearmanr, pearsonr, mannwhitneyu

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = os.path.dirname(CODE_DIR)
DATA_DIR = os.path.join(BASE_DIR, 'data')
RES_DIR = os.path.join(BASE_DIR, 'results')
sys.path.insert(0, CODE_DIR)

from coords_and_data import (
    load_mw_catalog, galcen_to_helio_lb, galcen_to_icrs_radec,
    X_SUN_GALCEN, CLASSICAL_11_KEYS, G_KPC
)
from clustering_nulls import (
    R_GC_TO_GAL, R_GC_TO_ICRS,
    compute_internal_nn_batch, _sample_directions_masked, sample_orbplane_exact_radius,
    sample_footprint_weighted, sample_vpos_footprint_combined,
    compute_vpos_inertia, calibrate_watson_kappa, evaluate_obs_vs_null,
    is_in_des_footprint, is_in_sdss_ngc
)
from lmc_membership import sample_obs_mc_6d
from orbit_engine import pot_params_tuple, mw_enclosed_mass
from run_all import build_orbit_bank


def check1_north_sdss_vs_vpos(df56, M=20000):
    print("=" * 80)
    print("CHECK 1: DISENTANGLING SDSS NGC FOOTPRINT vs NORTHERN VPOS POLAR GEOMETRY")
    print("=" * 80)
    north = df56[df56['b_calc'] > 15.0].reset_index(drop=True)
    north_bright = north[north['M_V'] <= -8.0].reset_index(drop=True)
    north_faint = north[north['M_V'] > -8.0].reset_index(drop=True)

    for lbl, sub in [('North ALL (b>15)', north), ('North BRIGHT (M_V<=-8)', north_bright), ('North FAINT (M_V>-8)', north_faint)]:
        in_sdss = np.array([is_in_sdss_ngc(r['ra'], r['dec'], r['b_calc']) for _, r in sub.iterrows()])
        outside = sub.loc[~in_sdss, 'name'].tolist()
        print(f"  {lbl:24s}: N={len(sub):2d}, in SDSS_NGC={in_sdss.sum():2d} ({in_sdss.mean()*100:5.1f}%), outside={outside}")

    # What fraction of the Northern (b>15) VPOS plane falls inside SDSS_NGC?
    # Use classical 11 VPOS normal AND full-56 reduced VPOS normal
    cl_coords = df56[df56['key'].isin(CLASSICAL_11_KEYS)][['X', 'Y', 'Z']].values.astype(float)
    _, _, cl_basis = compute_vpos_inertia(cl_coords, reduced=False)
    kappa_56, ca56, _, basis56 = calibrate_watson_kappa(df56[['X', 'Y', 'Z']].values.astype(float), 15.0, 2, seed=42)

    # Monte Carlo area overlap: isotropic North vs VPOS-flattened North falling inside SDSS_NGC
    rmat_test = np.full((10000, 10), 100.0)
    pts_n_iso = _sample_directions_masked(rmat_test, 15.0, 3, 0.0, np.eye(3), X_SUN_GALCEN, R_GC_TO_GAL, 11).reshape(-1, 3)
    pts_n_vpos56 = _sample_directions_masked(rmat_test, 15.0, 3, kappa_56, basis56, X_SUN_GALCEN, R_GC_TO_GAL, 12).reshape(-1, 3)
    pts_n_vposcl = _sample_directions_masked(rmat_test, 15.0, 3, 4.0, cl_basis, X_SUN_GALCEN, R_GC_TO_GAL, 13).reshape(-1, 3)

    def frac_in_sdss(pts):
        _, b, _ = galcen_to_helio_lb(pts)
        ra, dec, _ = galcen_to_icrs_radec(pts)
        cnt = 0
        for r_i, d_i, b_i in zip(ra, dec, b):
            if is_in_sdss_ngc(r_i, d_i, b_i):
                cnt += 1
        return cnt / len(pts)

    f_iso = frac_in_sdss(pts_n_iso)
    f_v56 = frac_in_sdss(pts_n_vpos56)
    f_vcl = frac_in_sdss(pts_n_vposcl)
    print(f"\n  Geometric overlap with SDSS_NGC among b > +15 deg sky:")
    print(f"    Isotropic North (b>15)         : {f_iso*100:5.1f}% falls in SDSS_NGC")
    print(f"    VPOS-56 Watson girdle (k={kappa_56:.2f}): {f_v56*100:5.1f}% falls in SDSS_NGC")
    print(f"    Thin classical VPOS (k=4.0)    : {f_vcl*100:5.1f}% falls in SDSS_NGC")
    print(f"    Observed North Bright (N={len(north_bright)})    : {sum(is_in_sdss_ngc(r['ra'],r['dec'],r['b_calc']) for _,r in north_bright.iterrows())/len(north_bright)*100:5.1f}% in SDSS_NGC")
    print(f"    Observed North Faint  (N={len(north_faint)})   : {sum(is_in_sdss_ngc(r['ra'],r['dec'],r['b_calc']) for _,r in north_faint.iterrows())/len(north_faint)*100:5.1f}% in SDSS_NGC")

    # Test North ALL (25) and North FAINT (18) against:
    #   (i) North isotropic (b>15), (ii) North VPOS-flattened (b>15), (iii) North OrbPlane-exactR (b>15), (iv) SDSS_NGC uniform
    out = {'overlap': {'iso': f_iso, 'vpos56': f_v56, 'vpos_thin': f_vcl}}
    for lbl, sub in [('North_all_25', north), ('North_faint_18', north_faint)]:
        coords = sub[['X', 'Y', 'Z']].values.astype(float)
        radii = np.linalg.norm(coords, axis=1)
        Lhat = sub[['Lhat_x', 'Lhat_y', 'Lhat_z']].values.astype(float)
        rmat = np.broadcast_to(radii[None, :], (M, len(coords))).copy()
        n_iso = _sample_directions_masked(rmat, 15.0, 3, 0.0, np.eye(3), X_SUN_GALCEN, R_GC_TO_GAL, 21)
        k_n, ca_n, _, bas_n = calibrate_watson_kappa(coords, b_cut_deg=15.0, mask_mode=3, seed=22)
        n_vpos = _sample_directions_masked(rmat, 15.0, 3, k_n, bas_n, X_SUN_GALCEN, R_GC_TO_GAL, 23)
        # OrbPlane restricted to North (b>15)? Better: full |b|>15 vs North-only
        # Compute North-only OrbPlane manually
        ev_iso = evaluate_obs_vs_null(coords, n_iso)['self_calibrated']
        ev_vpos = evaluate_obs_vs_null(coords, n_vpos, ref_coords_for_iso=n_iso)
        print(f"\n  [{lbl} (N={len(coords)}, c/a_red={ca_n:.2f}, kappa={k_n:.2f})]:")
        print(f"    vs North Iso (b>15) : Eff={ev_iso['eff']['obs']*100:5.1f}% (null {ev_iso['eff']['null_mean']*100:4.1f}%, p={ev_iso['eff']['p_emp']:.4f}), meanP={ev_iso['mean_p']['obs']:.3f} (p={ev_iso['mean_p']['p_emp']:.4f})")
        print(f"    vs North VPOS (b>15): Null_eff(iso)={ev_vpos['iso_scale']['eff']['null_mean']*100:5.1f}%, Self Eff={ev_vpos['self_calibrated']['eff']['obs']*100:5.1f}% (p={ev_vpos['self_calibrated']['eff']['p_emp']:.4f}), meanP_p={ev_vpos['self_calibrated']['mean_p']['p_emp']:.4f}")
        out[lbl] = {'ca_red': ca_n, 'kappa': k_n, 'iso': ev_iso, 'vpos_self': ev_vpos['self_calibrated'], 'vpos_on_iso': ev_vpos['iso_scale']}
    return out


def check2_pericenter_bias_orbdyn(df55):
    print("\n" + "=" * 80)
    print("CHECK 2: PERICENTER-PHASE RADIAL COMPRESSION IN OrbDyn-MW vs OBSERVED RADII")
    print("=" * 80)
    bank_mw, cnt_mw = build_orbit_bank(df55, 'MW_static', t_span=5.0, dt=0.002, stride=5, b_cut_deg=15.0)
    r_obs = np.linalg.norm(df55[['X', 'Y', 'Z']].values.astype(float), axis=1)
    r_med_orb = np.array([np.median(np.linalg.norm(bank_mw[i, :cnt_mw[i]], axis=1)) for i in range(len(df55))])
    r_peri = np.array([np.min(np.linalg.norm(bank_mw[i, :cnt_mw[i]], axis=1)) for i in range(len(df55))])
    r_apo = np.array([np.max(np.linalg.norm(bank_mw[i, :cnt_mw[i]], axis=1)) for i in range(len(df55))])
    f_peri = (r_obs - r_peri) / np.maximum(r_apo - r_peri, 1e-6)
    ratio = r_obs / r_med_orb
    faint = df55['M_V'].values > -8.0
    bright = ~faint
    print(f"  All 55 6D sats  : median(r_obs)={np.median(r_obs):5.1f} kpc vs median(r_orb_med)={np.median(r_med_orb):5.1f} kpc | median(r_obs/r_orb)={np.median(ratio):.3f} | frac(r_obs < r_orb_med)={np.mean(ratio < 1):.3f} | median f_peri={np.median(f_peri):.3f}")
    print(f"  Bright (N={bright.sum():2d})   : median(r_obs)={np.median(r_obs[bright]):5.1f} kpc vs median(r_orb_med)={np.median(r_med_orb[bright]):5.1f} kpc | median(r_obs/r_orb)={np.median(ratio[bright]):.3f} | frac(r_obs < r_orb_med)={np.mean(ratio[bright] < 1):.3f}")
    print(f"  Faint  (N={faint.sum():2d})   : median(r_obs)={np.median(r_obs[faint]):5.1f} kpc vs median(r_orb_med)={np.median(r_med_orb[faint]):5.1f} kpc | median(r_obs/r_orb)={np.median(ratio[faint]):.3f} | frac(r_obs < r_orb_med)={np.mean(ratio[faint] < 1):.3f}")
    return {
        'all_med_r_obs': float(np.median(r_obs)), 'all_med_r_orb': float(np.median(r_med_orb)),
        'all_med_ratio': float(np.median(ratio)), 'all_frac_lt1': float(np.mean(ratio < 1)),
        'bright_med_ratio': float(np.median(ratio[bright])), 'faint_med_ratio': float(np.median(ratio[faint])),
        'faint_frac_lt1': float(np.mean(ratio[faint] < 1)), 'all_med_fperi': float(np.median(f_peri)),
    }


def check3_nonlmc_pairs_kinematic_coherence(df55, lmc_core, lmc_ext, M=20000):
    print("\n" + "=" * 80)
    print("CHECK 3: NON-LMC RESIDUAL PAIRS & COLLECTIVE 6D KINEMATIC COHERENCE TEST")
    print("=" * 80)
    out = {}
    for label, excl in [('NonLMC_core (N=45)', lmc_core), ('NonLMC_ext (N=41)', lmc_ext)]:
        sub = df55[~df55['key'].isin(excl)].reset_index(drop=True)
        coords = sub[['X', 'Y', 'Z']].values.astype(float)
        vels = sub[['VX', 'VY', 'VZ']].values.astype(float)
        Lhat = sub[['Lhat_x', 'Lhat_y', 'Lhat_z']].values.astype(float)
        radii = np.linalg.norm(coords, axis=1)
        N = len(sub)

        rmat = np.broadcast_to(radii[None, :], (M, N)).copy()
        n_iso = _sample_directions_masked(rmat, 15.0, 2, 0.0, np.eye(3), X_SUN_GALCEN, R_GC_TO_GAL, 301)
        n_orbp = sample_orbplane_exact_radius(coords, Lhat, M, 15.0, X_SUN_GALCEN, R_GC_TO_GAL, 302)
        ev_iso = evaluate_obs_vs_null(coords, n_iso)
        ev_orbp = evaluate_obs_vs_null(coords, n_orbp, ref_coords_for_iso=n_iso)

        obs_d, obs_j = ev_iso['obs_nn_dist'], ev_iso['obs_nn_idx']
        p_iso = ev_iso['per_sat_p_self']
        p_orbp = ev_orbp['per_sat_p_self']

        # List all unique pairs with P_iso < 0.25
        pairs = []
        seen = set()
        for i in range(N):
            if p_iso[i] < 0.25:
                j = int(obs_j[i])
                e = tuple(sorted([i, j]))
                if e in seen: continue
                seen.add(e)
                dv3 = float(np.linalg.norm(vels[i] - vels[j]))
                dth = float(np.rad2deg(np.arccos(np.clip(np.dot(Lhat[i], Lhat[j]), -1.0, 1.0))))
                pairs.append((sub.loc[e[0], 'name'], sub.loc[e[1], 'name'], float(obs_d[i]), float(min(p_iso[i], p_iso[j])), float(min(p_orbp[i], p_orbp[j])), dv3, dth, sub.loc[e[0], 'b_calc'], sub.loc[e[1], 'b_calc']))

        print(f"\n  [{label}] Unique P_iso < 0.25 pairs ({len(pairs)}):")
        for nm1, nm2, dr, pi, po, dv3, dth, b1, b2 in sorted(pairs, key=lambda x: x[3]):
            hemi = 'N' if (b1 > 0 and b2 > 0) else ('S' if (b1 < 0 and b2 < 0) else 'N/S')
            print(f"    {nm1:18s} -- {nm2:18s} [{hemi:3s}]: dR={dr:5.1f} kpc, P_iso={pi:.3f}, P_OrbP={po:.3f}, dv3D={dv3:5.1f} km/s, dth_pole={dth:5.1f} deg")

        # Collective 6D kinematic coherence test of these spatially close pairs!
        # Compare median dth_pole & median dv3D of the observed close pairs against:
        #   (a) All random pairs (i, j) among the SAME N non-LMC satellites! (Exact permutation / non-pair control)
        #   (b) Spatially close pairs (P_iso < 0.25) formed purely by chance in OrbPlane-exactR!
        obs_dth_list = np.array([x[6] for x in pairs])
        obs_dv3_list = np.array([x[5] for x in pairs])
        # Build all N*(N-1)/2 pairs' dth_pole and dv3D
        all_dth, all_dv3 = [], []
        for i in range(N):
            for j in range(i + 1, N):
                all_dth.append(np.rad2deg(np.arccos(np.clip(np.dot(Lhat[i], Lhat[j]), -1.0, 1.0))))
                all_dv3.append(np.linalg.norm(vels[i] - vels[j]))
        all_dth, all_dv3 = np.array(all_dth), np.array(all_dv3)

        # Permutation test: draw len(pairs) random pairs from all_dth / all_dv3
        rng = np.random.default_rng(333)
        n_perm = 20000
        k_p = len(pairs)
        perm_med_dth = np.median(rng.choice(all_dth, size=(n_perm, k_p), replace=True), axis=1)
        perm_med_dv3 = np.median(rng.choice(all_dv3, size=(n_perm, k_p), replace=True), axis=1)
        perm_frac_lt30 = np.mean(rng.choice(all_dth, size=(n_perm, k_p), replace=True) < 30.0, axis=1)

        obs_med_dth = float(np.median(obs_dth_list))
        obs_med_dv3 = float(np.median(obs_dv3_list))
        obs_frac_lt30 = float(np.mean(obs_dth_list < 30.0))

        p_dth = float((np.sum(perm_med_dth <= obs_med_dth) + 1) / (n_perm + 1))
        p_dv3 = float((np.sum(perm_med_dv3 <= obs_med_dv3) + 1) / (n_perm + 1))
        p_lt30 = float((np.sum(perm_frac_lt30 >= obs_frac_lt30) + 1) / (n_perm + 1))

        # Also check close pairs formed purely by chance in OrbPlane-exactR (using first 2000 realizations):
        # In OrbPlane-exactR, each satellite retains its exact orbital pole Lhat_i!
        # So when two satellites become P_iso < 0.25 nearest neighbors by chance along their orbital planes,
        # what is their median dth_pole?
        orb_d, orb_j = compute_internal_nn_batch(n_orbp[:2000])
        iso_d, _ = compute_internal_nn_batch(n_iso)
        iso_d_s = np.sort(iso_d, axis=0)
        from clustering_nulls import compute_rank_pvals_against_reference
        p_orb_on_iso = compute_rank_pvals_against_reference(orb_d, iso_d_s, is_self=False)
        chance_dths = []
        for m in range(2000):
            for i in range(N):
                if p_orb_on_iso[m, i] < 0.25:
                    j = int(orb_j[m, i])
                    chance_dths.append(np.rad2deg(np.arccos(np.clip(np.dot(Lhat[i], Lhat[j]), -1.0, 1.0))))
        chance_dths = np.array(chance_dths)

        print(f"  Collective 6D kinematic coherence of the {k_p} {label} spatial pairs:")
        print(f"    Observed pairs median dth_pole = {obs_med_dth:5.1f} deg (all-pair baseline {np.median(all_dth):5.1f} deg, p={p_dth:.4f}; OrbPlane chance-pair median={np.median(chance_dths):5.1f} deg)")
        print(f"    Observed pairs frac(dth<30deg) = {obs_frac_lt30*100:5.1f}% (all-pair baseline {np.mean(all_dth<30)*100:5.1f}%, p={p_lt30:.4f}; OrbPlane chance-pair={np.mean(chance_dths<30)*100:5.1f}%)")
        print(f"    Observed pairs median dv_3D    = {obs_med_dv3:5.1f} km/s (all-pair baseline {np.median(all_dv3):5.1f} km/s, p={p_dv3:.4f})")

        out[label] = {
            'n_pairs': k_p, 'obs_med_dth': obs_med_dth, 'all_med_dth': float(np.median(all_dth)),
            'orbplane_chance_med_dth': float(np.median(chance_dths)), 'p_dth': p_dth,
            'obs_frac_lt30': obs_frac_lt30, 'all_frac_lt30': float(np.mean(all_dth < 30)),
            'orbplane_chance_frac_lt30': float(np.mean(chance_dths < 30)), 'p_lt30': p_lt30,
            'obs_med_dv3': obs_med_dv3, 'all_med_dv3': float(np.median(all_dv3)), 'p_dv3': p_dv3,
            'pairs': [{'s1': x[0], 's2': x[1], 'dR': x[2], 'p_iso': x[3], 'p_orbp': x[4], 'dv3': x[5], 'dth': x[6]} for x in pairs],
        }
    return out


def local_tidal_radius(d_host, M_pair, pp):
    """
    Exact sphericalized local tidal radius r_tid = d_host * [M_pair / ((3 - dlnM/dlnR) * M_MW(<d_host))]^(1/3)
    using finite-difference log-slope d ln M_MW / d ln R (Accounts for extended NFW+disk mass profile,
    where 3 - dlnM/dlnR ~ 2.0-2.5 instead of Keplerian point-mass factor 3).
    """
    M_mw = mw_enclosed_mass(d_host, pp[0], pp[1], pp[2], pp[5], pp[6], pp[7], pp[8], pp[9])
    eps = 0.01 * d_host
    M_p = mw_enclosed_mass(d_host + eps, pp[0], pp[1], pp[2], pp[5], pp[6], pp[7], pp[8], pp[9])
    M_m = mw_enclosed_mass(d_host - eps, pp[0], pp[1], pp[2], pp[5], pp[6], pp[7], pp[8], pp[9])
    dlnM_dlnR = (np.log(M_p) - np.log(M_m)) / (np.log(d_host + eps) - np.log(d_host - eps))
    denom = max(3.0 - dlnM_dlnR, 0.5)
    r_kepler = d_host * (M_pair / (3.0 * M_mw))**(1.0 / 3.0)
    r_local = d_host * (M_pair / (denom * M_mw))**(1.0 / 3.0)
    return float(r_kepler), float(r_local), float(dlnM_dlnR)


def check4_unbiased_chi2_binding(df56, pair_csv):
    print("\n" + "=" * 80)
    print("CHECK 4: NOISE-UNBIASED 3D VELOCITY CHI^2 TEST & EXACT LOCAL TIDAL-TENSOR SENSITIVITY")
    print("=" * 80)
    pdf = pd.read_csv(pair_csv)
    rng = np.random.default_rng(444)
    pos_mc, vel_mc, _, _ = sample_obs_mc_6d(df56, 10000, rng)
    k2i = {r['key']: i for i, r in df56.iterrows()}
    p_m10 = pot_params_tuple('M10_L15')
    p_m08 = pot_params_tuple('M08_L15')

    rows = []
    print(f"  {'Pair':34s} | {'dv3_nom':>7s} {'sig_dv3':>7s} {'chi2_v0':>7s} {'p(v=0)':>7s} | {'Mb3_nom':>7s} {'rt_Kep':>6s} {'rt_M10':>6s} {'rt_M08':>6s} {'dR':>5s} | {'Status'}")
    for _, r in pdf.iterrows():
        i1, i2 = k2i[r['k1']], k2i[r['k2']]
        dv_nom = df56.loc[i1, ['VX', 'VY', 'VZ']].values.astype(float) - df56.loc[i2, ['VX', 'VY', 'VZ']].values.astype(float)
        dr_nom = float(np.linalg.norm(df56.loc[i1, ['X', 'Y', 'Z']].values.astype(float) - df56.loc[i2, ['X', 'Y', 'Z']].values.astype(float)))
        dv_samples = vel_mc[i1] - vel_mc[i2]
        cov_v = np.cov(dv_samples.T)
        chi2_v0 = float(dv_nom @ np.linalg.solve(cov_v, dv_nom))
        p_v0 = float(chi2.sf(chi2_v0, df=3))
        sig_dv = float(np.sqrt(np.trace(cov_v) / 3.0))
        dv_norm_nom = float(np.linalg.norm(dv_nom))
        mb3_nom = dr_nom * dv_norm_nom**2 / (2.0 * G_KPC) / 1e9

        d_host = 0.5 * (float(df56.loc[i1, 'd_gc_calc']) + float(df56.loc[i2, 'd_gc_calc']))
        M_hmax = float(r['M_halo_max']) * 1e9
        rt_kep_max, rt_loc_m10, slope_m10 = local_tidal_radius(d_host, M_hmax, p_m10)
        _, rt_loc_m08, _ = local_tidal_radius(d_host, M_hmax, p_m08)
        rt_kep_2e9, rt_loc_2e9, _ = local_tidal_radius(d_host, 2e9, p_m10)

        if r['P_bound_full'] >= 0.5:
            status = 'BOUND (LMC/SMC system)'
        elif p_v0 > 0.01:
            status = 'UNCONSTRAINED (large PM err)'
        elif r['P_bound_3d'] > 0.5 and r['P_bound_tidal'] < 0.1:
            status = 'TIDALLY UNBOUND (r > r_tid)'
        else:
            status = 'UNBOUND (>3sigma in 3D v)'

        print(f"  {r['pair']:34s} | {dv_norm_nom:7.1f} {sig_dv:7.1f} {chi2_v0:7.1f} {p_v0:7.4f} | {mb3_nom:7.1f} {rt_kep_max:6.1f} {rt_loc_m10:6.1f} {rt_loc_m08:6.1f} {dr_nom:5.1f} | {status}")
        rows.append({
            'pair': r['pair'], 'k1': r['k1'], 'k2': r['k2'],
            'dv3_nom': dv_norm_nom, 'sig_dv_1d': sig_dv, 'chi2_v0': chi2_v0, 'p_v0': p_v0,
            'M_bound_3d_nom': mb3_nom, 'M_halo_max': float(r['M_halo_max']),
            'r_tid_kep_max': rt_kep_max, 'r_tid_local_M10': rt_loc_m10, 'r_tid_local_M08': rt_loc_m08,
            'r_tid_kep_2e9': rt_kep_2e9, 'r_tid_local_2e9': rt_loc_2e9,
            'dlnM_dlnR_M10': slope_m10, 'dR_nom': dr_nom,
            'status': status
        })
    pd.DataFrame(rows).to_csv(os.path.join(RES_DIR, 'pair_chi2_binding.csv'), index=False)
    return rows


def check6_eff_baseline_mechanism(df56, M=20000):
    """
    Exact mathematical & MC test of why E[Eff] ~ 29% > 25% on the MW radial profile
    while E[Eff] == 25.00% identically on a constant-radius isotropic sphere!
    """
    print("\n" + "=" * 80)
    print("CHECK 6: EXACT MECHANISM OF THE ~29% vs 25% ISOTROPIC PAIRING EFFICIENCY BASELINE")
    print("=" * 80)
    eye = np.eye(3)
    N = len(df56)
    r_mw = np.linalg.norm(df56[['X', 'Y', 'Z']].values.astype(float), axis=1)
    r_const = np.full(N, 100.0)
    out = {}
    for lbl, r_vec, mmode in [('Const_Radius_Sphere', r_const, 0), ('MW_Radial_Profile_bgt15', r_mw, 2)]:
        rmat = np.broadcast_to(r_vec[None, :], (M, N)).copy()
        pts = _sample_directions_masked(rmat, 15.0 if mmode == 2 else 0.0, mmode, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 606)
        nn_d, nn_j = compute_internal_nn_batch(pts)
        nn_d_s = np.sort(nn_d, axis=0)
        from clustering_nulls import compute_rank_pvals_against_reference
        pvals = compute_rank_pvals_against_reference(nn_d, nn_d_s, is_self=True)

        # Count pulled-in partners: satellites i with P_i >= 0.25 that are NN of some j with P_j < 0.25
        tot_pulled = 0
        pulled_inner = 0
        pulled_mutual = 0
        tot_nonrecip_edges = 0
        tot_edges = 0
        eff_list = np.empty(M)
        for m in range(M):
            in_assoc = np.zeros(N, dtype=np.int8)
            p_lt = pvals[m] < 0.25
            for j in range(N):
                if p_lt[j]:
                    i = nn_j[m, j]
                    in_assoc[j] = 1
                    in_assoc[i] = 1
                    tot_edges += 1
                    if nn_j[m, i] != j:
                        tot_nonrecip_edges += 1
            eff_list[m] = np.mean(in_assoc)
            # Inspect pulled-in satellites (in_assoc == 1 and P_i >= 0.25)
            for i in range(N):
                if in_assoc[i] == 1 and not p_lt[i]:
                    tot_pulled += 1
                    # Find j that pulled i in (with P_j < 0.25 and nn_j[m, j] == i)
                    js = [j for j in range(N) if p_lt[j] and nn_j[m, j] == i]
                    if any(r_vec[i] < r_vec[j] for j in js):
                        pulled_inner += 1
                    if any(nn_j[m, i] == j for j in js):
                        pulled_mutual += 1
        frac_nonrecip = tot_nonrecip_edges / max(1, tot_edges)
        frac_inner = pulled_inner / max(1, tot_pulled)
        frac_mutual = pulled_mutual / max(1, tot_pulled)
        print(f"  {lbl:24s}: E[Eff]={np.mean(eff_list)*100:6.2f}+/-{np.std(eff_list,ddof=1)*100:4.2f}%, "
              f"nonrecip_edges={frac_nonrecip*100:5.1f}%, pulled_in_per_real={tot_pulled/M:5.2f}, "
              f"frac_pulled_inner(r_i<r_j)={frac_inner*100:5.1f}%, frac_pulled_mutual={frac_mutual*100:5.1f}%")
        out[lbl] = {
            'eff_mean': float(np.mean(eff_list)), 'eff_sd': float(np.std(eff_list, ddof=1)),
            'frac_nonrecip_edges': float(frac_nonrecip), 'pulled_in_per_real': float(tot_pulled / M),
            'frac_pulled_inner': float(frac_inner), 'frac_pulled_mutual': float(frac_mutual),
        }
    return out


def check5_sibelius_stats(sib_npz_path):
    print("\n" + "=" * 80)
    print("CHECK 5: EXACT STATISTICAL SIGNIFICANCE ON 202 SIBELIUS-DARK HALOS")
    print("=" * 80)
    sib = np.load(sib_npz_path)
    mw_pos = sib['mw_pos']
    eye = np.eye(3)
    out = {}
    for mode, key in [('complete_with_orphans', 'sat_pos_complete'), ('remnants_no_orphans', 'sat_pos_remnants')]:
        rel = (sib[key] - mw_pos[:, None, :]) * 1000.0
        n_h = rel.shape[0]
        ca_arr = np.empty(n_h)
        ca_red_arr = np.empty(n_h)
        eff_arr = np.empty(n_h)
        mp_arr = np.empty(n_h)
        for h in range(n_h):
            hc = rel[h]
            ca_arr[h], _, _ = compute_vpos_inertia(hc, reduced=False)
            ca_red_arr[h], _, _ = compute_vpos_inertia(hc, reduced=True)
            hr = np.linalg.norm(hc, axis=1)
            h_rmat = np.broadcast_to(hr[None, :], (2000, 11)).copy()
            h_null = _sample_directions_masked(h_rmat, 0.0, 0, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 877 + h)
            h_res = evaluate_obs_vs_null(hc, h_null)['self_calibrated']
            eff_arr[h] = h_res['eff']['obs']
            mp_arr[h] = h_res['mean_p']['obs']

        r_p, p_rp = pearsonr(ca_arr, eff_arr)
        rho_s, p_rs = spearmanr(ca_arr, eff_arr)
        r_mp, p_rmp = pearsonr(ca_arr, mp_arr)
        rho_mp, p_rsmp = spearmanr(ca_arr, mp_arr)
        r_red, p_rred = pearsonr(ca_red_arr, eff_arr)
        flat = ca_arr < 0.25
        rnd = ca_arr >= 0.35
        u_stat, p_mwu = mannwhitneyu(eff_arr[flat], eff_arr[rnd], alternative='greater')
        _, p_mwu_mp = mannwhitneyu(mp_arr[flat], mp_arr[rnd], alternative='less')
        print(f"  {mode:22s}:")
        print(f"    c/a vs Eff   : Pearson r={r_p:+.3f} (p={p_rp:.4f}), Spearman rho={rho_s:+.3f} (p={p_rs:.4f}), Flat vs Round MWU p={p_mwu:.4f}")
        print(f"    c/a vs meanP : Pearson r={r_mp:+.3f} (p={p_rmp:.4f}), Spearman rho={rho_mp:+.3f} (p={p_rsmp:.4f}), Flat vs Round MWU p={p_mwu_mp:.4f}")
        print(f"    c/a_red vs Eff: Pearson r={r_red:+.3f} (p={p_rred:.4f})")
        out[mode] = {
            'pearson_ca_eff': r_p, 'p_pearson_ca_eff': p_rp,
            'spearman_ca_eff': rho_s, 'p_spearman_ca_eff': p_rs,
            'pearson_ca_meanp': r_mp, 'p_pearson_ca_meanp': p_rmp,
            'spearman_ca_meanp': rho_mp, 'p_spearman_ca_meanp': p_rsmp,
            'mwu_flat_gt_round_eff_p': p_mwu, 'mwu_flat_lt_round_meanp_p': p_mwu_mp,
        }
    return out


if __name__ == '__main__':
    df56 = load_mw_catalog(os.path.join(DATA_DIR, 'dwarf_mw_lvdb_v1.1.3.csv'))
    df55 = df56[df56['has_6d']].reset_index(drop=True)
    with open(os.path.join(RES_DIR, 'full_results.json')) as f:
        full = json.load(f)
    lmc_core = set(full['part2_decomposition']['lmc_sets']['core'])
    lmc_ext = set(full['part2_decomposition']['lmc_sets']['ext'])

    c1 = check1_north_sdss_vs_vpos(df56, M=20000)
    c2 = check2_pericenter_bias_orbdyn(df55)
    c3 = check3_nonlmc_pairs_kinematic_coherence(df55, lmc_core, lmc_ext, M=20000)
    c4 = check4_unbiased_chi2_binding(df56, os.path.join(RES_DIR, 'pair_6d_audit.csv'))
    c5 = check5_sibelius_stats(os.path.join(DATA_DIR, 'sibelius_dark_z0_classical.npz'))
    c6 = check6_eff_baseline_mechanism(df56, M=20000)

    with open(os.path.join(RES_DIR, 'deep_dive_results.json'), 'w') as f:
        json.dump({'check1_north': c1, 'check2_pericenter': c2, 'check3_nonlmc_6d': c3, 'check5_sibelius': c5, 'check6_eff_mechanism': c6}, f, indent=2)
    print("\nDeep dive checks saved to results/deep_dive_results.json")

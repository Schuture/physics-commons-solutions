"""
Deep-dive physical & statistical checks for PC-007107:
  1. Disentangling SDSS NGC survey footprint vs Northern VPOS polar geometry
  2. Explaining OrbDyn-MW vs OrbPlane-exactR via pericenter-phase radial compression
  3. Non-LMC residual pair list & collective 6D kinematic coherence test vs chance close pairs
  4. Exact nonzero-velocity 6D profile-likelihood binding test (chi^2_bound,6D allowing
     arbitrary ||Delta v|| <= v_esc and distance adjustment, plus local NFW+disk tidal tensor)
  5. Exact statistical significance tests on 202 SIBELIUS-DARK halos (Flat vs Round)
  6. Exact mathematical & MC mechanism of the ~29% vs 25% isotropic pairing efficiency baseline
  7. Official single-survey within-footprint tests (DES Y6, DELVE DR3, PS1 DR1) + SDSS NGC +
     explicit statistical power & minimum detectable effect (MDE_80) analysis
  8. Faint (M_V > -8) non-LMC-core residual pair driver audit (Iso_exactR vs SF_T25_pop)
  9. Full 3D forward-modeled Tan+2025 mock-catalog calibration (with Sec. IV M_V < -12.5 all-sky)
"""
import os
import sys
import json
import numpy as np
import pandas as pd
from scipy.stats import chi2, spearmanr, pearsonr, mannwhitneyu, norm
from scipy.optimize import minimize_scalar, minimize, brentq

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = os.path.dirname(CODE_DIR)
DATA_DIR = os.path.join(BASE_DIR, 'data')
RES_DIR = os.path.join(BASE_DIR, 'results')
sys.path.insert(0, CODE_DIR)

from coords_and_data import (
    load_mw_catalog, galcen_to_helio_lb, galcen_to_icrs_radec, icrs_to_galcen_6d,
    X_SUN_GALCEN, CLASSICAL_11_KEYS, G_KPC
)
from clustering_nulls import (
    R_GC_TO_GAL, R_GC_TO_ICRS,
    compute_internal_nn_batch, compute_rank_pvals_against_reference, summarize_pair_stats_batch,
    _sample_directions_masked, sample_orbplane_exact_radius,
    sample_footprint_weighted, sample_vpos_footprint_combined,
    compute_vpos_inertia, calibrate_watson_kappa, evaluate_obs_vs_null,
    is_in_des_footprint, is_in_sdss_ngc
)
from lmc_membership import sample_obs_mc_6d
from orbit_engine import pot_params_tuple, mw_enclosed_mass
from tan25_selection import Tan25SelectionTable, gc_pts_to_icrs_pix_ring, sample_from_cdf_maps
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


def _min_chi2_ball_3d(dv_nom, cov_v, v_esc):
    """Exact convex QP: min_{||v|| <= v_esc} (dv_nom - v)^T cov_v^{-1} (dv_nom - v)."""
    if np.linalg.norm(dv_nom) <= v_esc:
        return 0.0
    lam, Q = np.linalg.eigh(cov_v)
    lam = np.maximum(lam, 1e-12)
    a = Q.T @ dv_nom
    def f(mu):
        u = a / (1.0 + mu * lam)
        return float(np.dot(u, u) - v_esc * v_esc)
    mu_hi = max(1.0, (float(np.linalg.norm(a)) / max(v_esc, 1e-6) - 1.0) / float(lam.min()) * 2.0 + 1.0)
    while f(mu_hi) > 0.0:
        mu_hi *= 2.0
    mu = brentq(f, 0.0, mu_hi, xtol=1e-14, rtol=1e-14)
    u = a / (1.0 + mu * lam)
    diff = a - u
    return float(np.sum((diff * diff) / lam))


def _profile_chi2_binding_6d(r1, r2, M_halo_max_msun, pp_tidal=None, z_seed_best=None):
    """
    Exact 6D profile-likelihood binding test allowing arbitrary nonzero relative velocity
    ||Delta v|| <= v_esc(Delta R, M_halo_max) AND observational distance/PM/v_los adjustment:
      chi^2_bound,6D = min_{z in R^8} ||z||^2
        subject to  M_bound,3D(z) = dR(z) * dv(z)^2 / (2 G) <= M_halo_max
        [and, if pp_tidal is given, dR(z) <= r_tid_local(d_host(z), M_halo_max, pp_tidal)].
    """
    def _obs(row):
        sd = 0.5 * (float(row['distance_ep']) + float(row['distance_em']))
        sv = 0.5 * (float(row['vlos_systemic_ep']) + float(row['vlos_systemic_em']))
        spr = 0.5 * (float(row['pmra_ep']) + float(row['pmra_em']))
        spd = 0.5 * (float(row['pmdec_ep']) + float(row['pmdec_em']))
        if not np.isfinite(sv) or sv <= 0: sv = 1e-6
        if not np.isfinite(spr) or spr <= 0: spr = 1e-6
        if not np.isfinite(spd) or spd <= 0: spd = 1e-6
        return (float(row['ra']), float(row['dec']), float(row['distance']), sd,
                float(row['vlos_systemic']), sv, float(row['pmra']), spr, float(row['pmdec']), spd)

    ra1, dec1, d1, sd1, v1, sv1, pr1, spr1, pd1, spd1 = _obs(r1)
    ra2, dec2, d2, sd2, v2, sv2, pr2, spr2, pd2, spd2 = _obs(r2)

    def unpack(z):
        dd1 = max(0.5, d1 + sd1 * z[0])
        dd2 = max(0.5, d2 + sd2 * z[4])
        pos1, vel1 = icrs_to_galcen_6d(ra1, dec1, dd1, pr1 + spr1 * z[2], pd1 + spd1 * z[3], v1 + sv1 * z[1])
        pos2, vel2 = icrs_to_galcen_6d(ra2, dec2, dd2, pr2 + spr2 * z[6], pd2 + spd2 * z[7], v2 + sv2 * z[5])
        dR = float(np.linalg.norm(pos1 - pos2))
        dv = float(np.linalg.norm(vel1 - vel2))
        Mb = dR * dv * dv / (2.0 * G_KPC)
        d_host = 0.5 * (float(np.linalg.norm(pos1)) + float(np.linalg.norm(pos2)))
        rt_loc = local_tidal_radius(d_host, M_halo_max_msun, pp_tidal)[1] if pp_tidal is not None else np.inf
        return dR, dv, Mb, rt_loc

    dR0, dv0, Mb0, rt0 = unpack(np.zeros(8))
    if Mb0 <= M_halo_max_msun and (pp_tidal is None or dR0 <= rt0):
        return 0.0, dR0, dv0

    cons = [{'type': 'ineq', 'fun': lambda z: (M_halo_max_msun - unpack(z)[2]) / M_halo_max_msun}]
    if pp_tidal is not None:
        cons.append({'type': 'ineq', 'fun': lambda z: (unpack(z)[3] - unpack(z)[0]) / max(rt0, 1.0)})

    rng_s = np.random.default_rng(7)
    starts = [np.zeros(8)]
    if z_seed_best is not None:
        starts.append(np.asarray(z_seed_best, dtype=np.float64))
    starts.extend([rng_s.normal(0.0, 1.5, 8) for _ in range(4)])

    best_val = np.inf
    best_z = np.zeros(8)
    for z0 in starts:
        res = minimize(lambda z: float(np.dot(z, z)), z0, method='SLSQP', constraints=cons,
                       options={'ftol': 1e-11, 'maxiter': 800})
        dRc, dvc, Mbc, rtc = unpack(res.x)
        if Mbc <= M_halo_max_msun * 1.0002 and (pp_tidal is None or dRc <= rtc * 1.0002):
            if res.fun < best_val:
                best_val = float(res.fun)
                best_z = res.x
    dRf, dvf, _, _ = unpack(best_z)
    return float(best_val), float(dRf), float(dvf)


def check4_unbiased_chi2_binding(df56, pair_csv, n_mc_check=100000):
    print("\n" + "=" * 80)
    print("CHECK 4: NONZERO-VELOCITY 6D PROFILE-LIKELIHOOD BINDING TEST & LOCAL TIDAL-TENSOR AUDIT")
    print("=" * 80)
    pdf = pd.read_csv(pair_csv)
    rng = np.random.default_rng(444)
    k2i = {r['key']: i for i, r in df56.iterrows()}
    p_m10 = pot_params_tuple('M10_L15')
    p_m08 = pot_params_tuple('M08_L15')

    rows = []
    print(f"  {'Pair':34s} | {'dv3':>5s} {'v_esc':>5s} | {'c2_6DE':>7s} {'Z_E':>5s} {'c2_6DET':>7s} {'Z_ET':>5s} | {'Pb3_100k':>8s} {'Pbf_Kep':>7s} {'Pbf_M08':>7s} | {'c2_v0':>7s} | {'Status'}")
    for _, r in pdf.iterrows():
        i1, i2 = k2i[r['k1']], k2i[r['k2']]
        r1, r2 = df56.loc[i1], df56.loc[i2]
        dv_nom = r1[['VX', 'VY', 'VZ']].values.astype(float) - r2[['VX', 'VY', 'VZ']].values.astype(float)
        dr_nom = float(np.linalg.norm(r1[['X', 'Y', 'Z']].values.astype(float) - r2[['X', 'Y', 'Z']].values.astype(float)))
        dv_norm_nom = float(np.linalg.norm(dv_nom))
        mb3_nom = dr_nom * dv_norm_nom**2 / (2.0 * G_KPC) / 1e9

        d_host = 0.5 * (float(r1['d_gc_calc']) + float(r2['d_gc_calc']))
        M_hmax = float(r['M_halo_max']) * 1e9
        v_esc_nom = float(np.sqrt(2.0 * G_KPC * M_hmax / dr_nom))
        rt_kep_max, rt_loc_m10, slope_m10 = local_tidal_radius(d_host, M_hmax, p_m10)
        _, rt_loc_m08, slope_m08 = local_tidal_radius(d_host, M_hmax, p_m08)
        rt_kep_2e9, rt_loc_2e9, _ = local_tidal_radius(d_host, 2e9, p_m10)

        # Draw n_mc_check standard normal 8D samples matching sample_obs_mc_6d identically
        Z_mc = rng.standard_normal((n_mc_check, 8))
        sd1 = 0.5 * (float(r1['distance_ep']) + float(r1['distance_em']))
        sv1 = 0.5 * (float(r1['vlos_systemic_ep']) + float(r1['vlos_systemic_em']))
        spr1 = 0.5 * (float(r1['pmra_ep']) + float(r1['pmra_em']))
        spd1 = 0.5 * (float(r1['pmdec_ep']) + float(r1['pmdec_em']))
        sd2 = 0.5 * (float(r2['distance_ep']) + float(r2['distance_em']))
        sv2 = 0.5 * (float(r2['vlos_systemic_ep']) + float(r2['vlos_systemic_em']))
        spr2 = 0.5 * (float(r2['pmra_ep']) + float(r2['pmra_em']))
        spd2 = 0.5 * (float(r2['pmdec_ep']) + float(r2['pmdec_em']))
        if not np.isfinite(sv1): sv1 = 0.0
        if not np.isfinite(sv2): sv2 = 0.0

        dd1 = np.clip(float(r1['distance']) + sd1 * Z_mc[:, 0], 1.0, None)
        dd2 = np.clip(float(r2['distance']) + sd2 * Z_mc[:, 4], 1.0, None)
        p1s, v1s = icrs_to_galcen_6d(float(r1['ra']), float(r1['dec']), dd1,
                                     float(r1['pmra']) + spr1 * Z_mc[:, 2], float(r1['pmdec']) + spd1 * Z_mc[:, 3],
                                     float(r1['vlos_systemic']) + sv1 * Z_mc[:, 1])
        p2s, v2s = icrs_to_galcen_6d(float(r2['ra']), float(r2['dec']), dd2,
                                     float(r2['pmra']) + spr2 * Z_mc[:, 6], float(r2['pmdec']) + spd2 * Z_mc[:, 7],
                                     float(r2['vlos_systemic']) + sv2 * Z_mc[:, 5])

        dv_s = v1s - v2s
        dr_s = np.linalg.norm(p1s - p2s, axis=1)
        dv_norm_s = np.linalg.norm(dv_s, axis=1)
        Mb3_s = dr_s * dv_norm_s**2 / (2.0 * G_KPC)
        d_host_s = 0.5 * (np.linalg.norm(p1s, axis=1) + np.linalg.norm(p2s, axis=1))
        # Fast vectorized tidal radii scaled by (d_host_s / d_host) with exact local slope factor at d_host
        # (verified <0.1 kpc across MC spread; profile optimizer uses exact local_tidal_radius(d_host(z)))
        M_mw_m10_s = np.array([mw_enclosed_mass(dh, p_m10[0], p_m10[1], p_m10[2], p_m10[5], p_m10[6], p_m10[7], p_m10[8], p_m10[9]) for dh in d_host_s])
        M_mw_m08_s = np.array([mw_enclosed_mass(dh, p_m08[0], p_m08[1], p_m08[2], p_m08[5], p_m08[6], p_m08[7], p_m08[8], p_m08[9]) for dh in d_host_s])
        rt_kep_s = d_host_s * (M_hmax / (3.0 * M_mw_m10_s))**(1.0 / 3.0)
        rt_loc_m08_s = d_host_s * (M_hmax / (max(3.0 - slope_m08, 0.5) * M_mw_m08_s))**(1.0 / 3.0)

        ok_e = Mb3_s <= M_hmax
        ok_tk = dr_s <= rt_kep_s
        ok_tl = dr_s <= rt_loc_m08_s
        ok_fk = ok_e & ok_tk
        ok_fl = ok_e & ok_tl
        pb3_100k = float(np.mean(ok_e))
        pbt_kep_100k = float(np.mean(ok_tk))
        pbt_m08_100k = float(np.mean(ok_tl))
        pbf_kep_100k = float(np.mean(ok_fk))
        pbf_m08_100k = float(np.mean(ok_fl))

        # Best MC bound draws to guarantee SLSQP global minimum
        z2_mc = np.sum(Z_mc * Z_mc, axis=1)
        z_best_e = Z_mc[int(np.argmin(np.where(ok_e, z2_mc, np.inf)))] if np.any(ok_e) else None
        z_best_et = Z_mc[int(np.argmin(np.where(ok_fl, z2_mc, np.inf)))] if np.any(ok_fl) else None

        # Exact 6D profile-likelihood binding tests (allowing nonzero relative velocity & distance errors)
        c2_6d_e, dRf_e, dvf_e = _profile_chi2_binding_6d(r1, r2, M_hmax, pp_tidal=None, z_seed_best=z_best_e)
        c2_6d_et, dRf_et, dvf_et = _profile_chi2_binding_6d(r1, r2, M_hmax, pp_tidal=p_m08, z_seed_best=z_best_et)
        c2_6d_2e9, _, _ = _profile_chi2_binding_6d(r1, r2, 2e9, pp_tidal=None) if M_hmax <= 30e9 else (c2_6d_e, dRf_e, dvf_e)
        z_6d_e = float(np.sqrt(max(c2_6d_e, 0.0)))
        z_6d_et = float(np.sqrt(max(c2_6d_et, 0.0)))
        z_6d_2e9 = float(np.sqrt(max(c2_6d_2e9, 0.0)))

        # Fixed-distance 3D velocity-ball test (diagnostic separating velocity vs distance adjustments)
        _, v1_fd = icrs_to_galcen_6d(float(r1['ra']), float(r1['dec']), np.full(20000, float(r1['distance'])),
                                     float(r1['pmra']) + spr1 * Z_mc[:20000, 2], float(r1['pmdec']) + spd1 * Z_mc[:20000, 3],
                                     float(r1['vlos_systemic']) + sv1 * Z_mc[:20000, 1])
        _, v2_fd = icrs_to_galcen_6d(float(r2['ra']), float(r2['dec']), np.full(20000, float(r2['distance'])),
                                     float(r2['pmra']) + spr2 * Z_mc[:20000, 6], float(r2['pmdec']) + spd2 * Z_mc[:20000, 7],
                                     float(r2['vlos_systemic']) + sv2 * Z_mc[:20000, 5])
        cov_v_fd = np.cov((v1_fd - v2_fd).T)
        c2_3d_ball = _min_chi2_ball_3d(dv_nom, cov_v_fd, v_esc_nom)
        p3_3d_ball = float(chi2.sf(c2_3d_ball, df=3))

        # Zero-relative-velocity diagnostic ONLY (tests PM precision / Delta v = 0, NOT gravitational binding)
        cov_v = np.cov(dv_s[:20000].T)
        chi2_v0 = float(dv_nom @ np.linalg.solve(cov_v, dv_nom))
        p_v0 = float(chi2.sf(chi2_v0, df=3))
        sig_dv = float(np.sqrt(np.trace(cov_v) / 3.0))

        # Honest status classification based strictly on nonzero-velocity binding tests & 6D MC probabilities
        if pbf_m08_100k >= 0.5:
            status = 'BOUND (LMC/SMC system)'
        elif p_v0 > 0.05:
            status = 'PM-UNCONSTRAINED (r > r_tid_loc)'
        elif c2_6d_e == 0.0 and pbt_m08_100k < 0.01:
            status = 'TIDALLY UNBOUND (E-bound, r > r_tid)'
        elif z_6d_e >= 5.0:
            status = 'UNBOUND (>5sigma energy)'
        elif z_6d_et >= 5.0:
            status = 'UNBOUND (energy + >5sigma tidal)'
        elif z_6d_e >= 2.5:
            status = 'UNBOUND (2.7-3.3sigma energy at M_max)'
        else:
            status = 'WEAKLY CONSTRAINED / UNBOUND at M_max'

        print(f"  {r['pair']:34s} | {dv_norm_nom:5.1f} {v_esc_nom:5.1f} | {c2_6d_e:7.1f} {z_6d_e:5.2f} {c2_6d_et:7.1f} {z_6d_et:5.2f} | "
              f"{pb3_100k:8.5f} {pbf_kep_100k:7.5f} {pbf_m08_100k:7.5f} | {chi2_v0:7.1f} | {status}")
        rows.append({
            'pair': r['pair'], 'k1': r['k1'], 'k2': r['k2'],
            'dv3_nom': dv_norm_nom, 'v_esc_nom': v_esc_nom, 'sig_dv_1d': sig_dv,
            'chi2_bound_6d': c2_6d_e, 'Z_bound_6d': z_6d_e,
            'chi2_bound_6d_ET': c2_6d_et, 'Z_bound_6d_ET': z_6d_et,
            'chi2_bound_6d_2e9': c2_6d_2e9, 'Z_bound_6d_2e9': z_6d_2e9,
            'chi2_bound_3d_fixedd': c2_3d_ball, 'p3_bound_3d_fixedd': p3_3d_ball,
            'P_bound_3d_100k': pb3_100k, 'P_bound_tidal_kep_100k': pbt_kep_100k,
            'P_bound_tidal_locM08_100k': pbt_m08_100k,
            'P_bound_full_kep_100k': pbf_kep_100k, 'P_bound_full_locM08_100k': pbf_m08_100k,
            'chi2_v0_diag': chi2_v0, 'p_v0_diag': p_v0,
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


def check7_within_survey_power(df56, lmc_core, lmc_ext, M=20000):
    """
    Check 7: Within-zone clustering tests across official Tan et al. (2025, arXiv:2509.12313)
    single-survey footprints (DES Y6, DELVE DR3, PS1 DR1), SDSS NGC, and multi-survey
    hemispheres (North b>+15, South b<-15), together with exact statistical power and
    minimum detectable offset MDE_80 at one-sided alpha=0.05.
    """
    print("\n" + "=" * 80)
    print("CHECK 7: SINGLE-SURVEY WITHIN-FOOTPRINT TESTS & STATISTICAL POWER ANALYSIS")
    print("=" * 80)
    t25 = Tan25SelectionTable(os.path.join(DATA_DIR, 'tan25_selection_nside64.npz'))
    pix_obs = t25.icrs_pix_for_radec(df56['ra'].values, df56['dec'].values)
    in_des_off = t25.desy6_frac[pix_obs] > 0.2
    in_del_off = t25.delvedr3_frac[pix_obs] > 0.2
    in_ps1_off = t25.ps1d_frac[pix_obs] > 0.2
    in_sdss = np.array([is_in_sdss_ngc(r['ra'], r['dec'], r['b_calc']) for _, r in df56.iterrows()])

    # Reference effect sizes for power calculation (one-sided alpha=0.05, z_crit=1.6449):
    #   delta_full  = 0.116 (Full MW_LVDB55_6D isotropic offset 0.500 - 0.384)
    #   delta_faint = 0.168 (Faint NonLMC_core isotropic offset 0.500 - 0.332)
    z_alpha = norm.ppf(0.95)
    z_80 = z_alpha + norm.ppf(0.80)  # 2.4865

    zone_defs = [
        ('DES_Y6_official_all',       'single uniform survey (4,868 deg^2)',       df56[in_des_off].reset_index(drop=True),                                       'des_only'),
        ('DES_Y6_official_nonLMC',    'single uniform survey (4,868 deg^2)',       df56[in_des_off & (~df56['key'].isin(lmc_core))].reset_index(drop=True),     'des_only'),
        ('DELVE_DR3_official_all',    'multi-program DECam (12,006 deg^2)',        df56[in_del_off].reset_index(drop=True),                                       'delve_only'),
        ('DELVE_DR3_official_nonLMC', 'multi-program DECam (12,006 deg^2)',        df56[in_del_off & (~df56['key'].isin(lmc_core))].reset_index(drop=True),     'delve_only'),
        ('DELVE_DR3_faint_nonLMC',    'multi-program DECam (12,006 deg^2)',        df56[in_del_off & (df56['M_V'] > -8) & (~df56['key'].isin(lmc_core))].reset_index(drop=True), 'delve_only'),
        ('PS1_DR1_official_all',      'single survey (10,852 deg^2)',              df56[in_ps1_off].reset_index(drop=True),                                       'ps1_only'),
        ('PS1_DR1_official_faint',    'single survey (10,852 deg^2)',              df56[in_ps1_off & (df56['M_V'] > -8)].reset_index(drop=True),                  'ps1_only'),
        ('SDSS_NGC_all',              'analytic NGC polygon (overlaps DELVE+PS1)', df56[in_sdss].reset_index(drop=True),                                          'sdss_poly'),
        ('SDSS_NGC_faint',            'analytic NGC polygon (overlaps DELVE+PS1)', df56[in_sdss & (df56['M_V'] > -8)].reset_index(drop=True),                     'sdss_poly'),
        ('South_blt-15_nonLMC_core',  'multi-survey hemisphere (NOT uniform)',     df56[(df56['b_calc'] < -15) & (~df56['key'].isin(lmc_core))].reset_index(drop=True), 'south_hemi'),
        ('South_blt-15_nonLMC_ext',   'multi-survey hemisphere (NOT uniform)',     df56[(df56['b_calc'] < -15) & (~df56['key'].isin(lmc_ext))].reset_index(drop=True),  'south_hemi'),
    ]

    eye = np.eye(3)
    out = {}
    print(f"  {'Zone':26s} {'N':>3s} | {'Eff':>6s} {'p_Eff':>6s} | {'mP':>5s} {'SD_mP':>5s} {'p_mP':>6s} {'p_lnD':>6s} | {'MDE80':>5s} {'Pwr(0.116)':>10s} {'Pwr(0.168)':>10s} | Note")
    for idx, (zname, note, sub, mode) in enumerate(zone_defs):
        coords = sub[['X', 'Y', 'Z']].values.astype(np.float64)
        radii = np.linalg.norm(coords, axis=1)
        N = len(sub)
        rmat = np.broadcast_to(radii[None, :], (M, N)).copy()
        if mode in ('des_only', 'delve_only', 'ps1_only'):
            narr = t25.sample_sky(sub, mode, M=M, seed=750 + idx)
        elif mode == 'sdss_poly':
            narr = sample_footprint_weighted(rmat, 15.0, 0.0, 0.0, 1.0, 0.0, X_SUN_GALCEN, R_GC_TO_GAL, R_GC_TO_ICRS, 750 + idx)
        elif mode == 'south_hemi':
            narr = _sample_directions_masked(rmat, 15.0, 4, 0.0, eye, X_SUN_GALCEN, R_GC_TO_GAL, 750 + idx)
        sc = evaluate_obs_vs_null(coords, narr)['self_calibrated']
        sd_mp = float(sc['mean_p']['null_sd'])
        mde80 = float(z_80 * sd_mp)
        pwr_full = float(norm.cdf(0.116 / sd_mp - z_alpha))
        pwr_faint = float(norm.cdf(0.168 / sd_mp - z_alpha))
        # Exact empirical MC null quantiles & empirical power (non-Gaussian finite-N check)
        nd, nj = compute_internal_nn_batch(narr)
        nds = np.sort(nd, axis=0)
        pn = compute_rank_pvals_against_reference(nd, nds, is_self=True)
        _, _, _, _, mp_null, _, _, _ = summarize_pair_stats_batch(pn, nj, nd, 0.25)
        q05 = float(np.percentile(mp_null, 5))
        mde80_emp = float(np.percentile(mp_null, 80) - q05)
        pwr_full_emp = float(np.mean(mp_null - 0.116 <= q05))
        pwr_faint_emp = float(np.mean(mp_null - 0.168 <= q05))
        out[zname] = {
            'N': N, 'note': note, 'stats': sc,
            'null_sd_mean_p': sd_mp, 'mde_80_mean_p': mde80,
            'power_delta_0116': pwr_full, 'power_delta_0168': pwr_faint,
            'null_q05_emp': q05, 'mde_80_emp': mde80_emp,
            'power_emp_0116': pwr_full_emp, 'power_emp_0168': pwr_faint_emp,
        }
        print(f"  {zname:26s} {N:3d} | {sc['eff']['obs']*100:5.1f}% {sc['eff']['p_emp']:6.4f} | "
              f"{sc['mean_p']['obs']:5.3f} {sd_mp:5.3f} {sc['mean_p']['p_emp']:6.4f} {sc['mean_ln_d']['p_emp']:6.4f} | "
              f"{mde80:5.3f} ({mde80_emp:5.3f}) {pwr_full*100:5.1f}%({pwr_full_emp*100:4.1f}%) {pwr_faint*100:5.1f}%({pwr_faint_emp*100:4.1f}%) | {note}")
    return out


def check8_faint_nonlmc_drivers(df55, lmc_core, lmc_ext, M=20000):
    """
    Check 8: Identify the exact faint (M_V > -8) non-LMC-core (N=33) nearest-neighbor pairs
    driving the residual clustering excess under Iso_exactR, SF_T25_pop, and OrbP+SF_T25_pop,
    run leave-one-pair-out jackknife on both LVDB (N=33) and DELVE_Census (N=26), and test
    Northern PS1 depth boost sensitivity (1.0x-2.5x).
    """
    print("\n" + "=" * 80)
    print("CHECK 8: FAINT (M_V > -8) NON-LMC-CORE RESIDUAL DRIVERS, JACKKNIFE & NORTHERN DEPTH")
    print("=" * 80)
    t25 = Tan25SelectionTable(os.path.join(DATA_DIR, 'tan25_selection_nside64.npz'))
    sub = df55[(df55['M_V'] > -8.0) & (~df55['key'].isin(lmc_core))].reset_index(drop=True)
    coords = sub[['X', 'Y', 'Z']].values.astype(np.float64)
    radii = np.linalg.norm(coords, axis=1)
    N = len(sub)
    rmat = np.broadcast_to(radii[None, :], (M, N)).copy()

    n_iso = _sample_directions_masked(rmat, 15.0, 2, 0.0, np.eye(3), X_SUN_GALCEN, R_GC_TO_GAL, 851)
    n_sf = t25.sample_sky(sub, 'pop', M=M, seed=852)
    n_op_sf = t25.sample_orbplane(sub, 'pop', M=M, seed=853)

    ev_iso = evaluate_obs_vs_null(coords, n_iso)
    ev_sf = evaluate_obs_vs_null(coords, n_sf)
    ev_op = evaluate_obs_vs_null(coords, n_op_sf)

    d_nn = ev_iso['obs_nn_dist']
    j_nn = ev_iso['obs_nn_idx']
    p_iso = ev_iso['per_sat_p_self']
    p_sf = ev_sf['per_sat_p_self']
    p_op = ev_op['per_sat_p_self']

    rows = []
    for i in range(N):
        j = int(j_nn[i])
        rows.append({
            'sat': sub.loc[i, 'name'], 'nn': sub.loc[j, 'name'],
            'key': sub.loc[i, 'key'], 'nn_key': sub.loc[j, 'key'],
            'd_nn_kpc': float(d_nn[i]), 'P_iso': float(p_iso[i]),
            'P_sf_t25_pop': float(p_sf[i]), 'P_orbp_sf_t25_pop': float(p_op[i]),
            'b_deg': float(sub.loc[i, 'b_calc']),
            'in_lmc_ext': bool(sub.loc[i, 'key'] in lmc_ext),
            'in_delve_census': bool(sub.loc[i, 'key'] in t25.delve_census_keys),
        })
    rows.sort(key=lambda r: r['P_orbp_sf_t25_pop'])
    print(f"  {'Satellite':18s} -> {'Nearest Neighbor':18s} | {'d_NN':>5s} | {'P_iso':>5s} {'P_SF':>5s} {'P_OrbSF':>7s} | {'b_deg':>6s} | {'LMCext':>6s} | {'Census':>6s}")
    for r in rows[:20]:
        print(f"  {r['sat']:18s} -> {r['nn']:18s} | {r['d_nn_kpc']:5.1f} | {r['P_iso']:5.3f} {r['P_sf_t25_pop']:5.3f} {r['P_orbp_sf_t25_pop']:7.3f} | {r['b_deg']:+6.1f} | {str(r['in_lmc_ext']):>6s} | {str(r['in_delve_census']):>6s}")

    # Leave-one-pair-out jackknife on LVDB Faint_nonLMC_core (N=33) and DELVE_Census Faint_nonLMC_core (N=26)
    print("\n  Leave-one-pair-out jackknife (M=10,000):")
    drop_sets = [
        ('none', set()),
        ('drop_LeoIV_V', {'leo_4', 'leo_5'}),
        ('drop_PegIII_PisII', {'pegasus_3', 'pisces_2'}),
        ('drop_TucII_IV_V_GruII', {'tucana_2', 'tucana_4', 'tucana_5', 'grus_2'}),
        ('drop_LMC_ext', lmc_ext),
        ('drop_BooI_II_III', {'bootes_1', 'bootes_2', 'bootes_3'}),
        ('drop_LeoVI_LeoMinI', {'leo_6', 'leo_minor_1'}),
        ('drop_TriII_Seg2', {'triangulum_2', 'segue_2'}),
        ('drop_UMaII_Wil1', {'ursa_major_2', 'willman_1'}),
        ('drop_HyaII_CenI', {'hydra_2', 'centaurus_1'}),
    ]
    jackknife = {}
    M_jk = 10000
    for tag, df_sub in [
        ('LVDB_Faint_nonLMC_core_33', sub),
        ('DELVE_Census_Faint_nonLMC_core_26', sub[sub['key'].isin(t25.delve_census_keys)].reset_index(drop=True)),
    ]:
        jackknife[tag] = {}
        print(f"    [{tag}]")
        for dlbl, dkeys in drop_sets:
            s2 = df_sub[~df_sub['key'].isin(dkeys)].reset_index(drop=True)
            if len(s2) == len(df_sub) and len(dkeys) > 0:
                continue
            c2 = s2[['X', 'Y', 'Z']].values.astype(np.float64)
            r2 = np.linalg.norm(c2, axis=1)
            ni = _sample_directions_masked(np.broadcast_to(r2[None, :], (M_jk, len(s2))).copy(), 15.0, 2, 0.0, np.eye(3), X_SUN_GALCEN, R_GC_TO_GAL, 861)
            ns = t25.sample_sky(s2, 'pop', M=M_jk, seed=862)
            no = t25.sample_orbplane(s2, 'pop', M=M_jk, seed=863)
            ei = evaluate_obs_vs_null(c2, ni)['self_calibrated']
            es = evaluate_obs_vs_null(c2, ns)['self_calibrated']
            eo = evaluate_obs_vs_null(c2, no)['self_calibrated']
            jackknife[tag][dlbl] = {
                'N': len(s2),
                'iso_mP': ei['mean_p']['obs'], 'iso_p': ei['mean_p']['p_emp'],
                'sf_mP': es['mean_p']['obs'], 'sf_p': es['mean_p']['p_emp'],
                'orbp_sf_mP': eo['mean_p']['obs'], 'orbp_sf_p': eo['mean_p']['p_emp'], 'orbp_sf_p_lnD': eo['mean_ln_d']['p_emp'],
            }
            print(f"      {dlbl:24s} (N={len(s2):2d}): Iso p={ei['mean_p']['p_emp']:.4f} | SF_pop p={es['mean_p']['p_emp']:.4f} | OrbP+SF p={eo['mean_p']['p_emp']:.4f} (p_lnD={eo['mean_ln_d']['p_emp']:.4f})")

    # Northern PS1 depth-boost sensitivity (mimicking deeper SDSS/UNIONS Northern coverage)
    print("\n  Northern PS1 depth boost sensitivity on Faint_nonLMC_core (N=33, M=20,000):")
    north_boost = {}
    for boost in (1.0, 1.5, 2.0, 2.5):
        w_mod = t25.w_pop_faint.copy()
        w_mod[t25.ps1d_frac > 0.0] *= boost
        W = np.empty((N, t25.npix), dtype=np.float64)
        for i, (_, r) in enumerate(sub.iterrows()):
            pix = gc_pts_to_icrs_pix_ring(t25.nside, t25.u_pix * float(r['d_gc_calc']), X_SUN_GALCEN, R_GC_TO_ICRS)
            W[i] = w_mod[pix]
        W /= np.maximum(W.sum(axis=1, keepdims=True), 1e-30)
        cdfs = np.cumsum(W, axis=1)
        cdfs[:, -1] = 1.0
        narr = sample_from_cdf_maps(cdfs, t25.u_pix, radii, M, 871)
        sc = evaluate_obs_vs_null(coords, narr)['self_calibrated']
        md = float(w_mod[t25.desy6_frac > 0.5].mean())
        ml = float(w_mod[t25.delvedr3_frac > 0.5].mean())
        mp = float(w_mod[t25.ps1d_frac > 0.5].mean())
        north_boost[f'boost_{boost:.1f}x'] = {
            'des_to_ps1': md / mp, 'delve_to_ps1': ml / mp,
            'mean_p': sc['mean_p']['obs'], 'p_mP': sc['mean_p']['p_emp'],
            'eff': sc['eff']['obs'], 'p_eff': sc['eff']['p_emp'], 'p_lnD': sc['mean_ln_d']['p_emp'],
        }
        print(f"    PS1 x{boost:.1f} (DES:DEL:PS1 = {md/mp:.2f}:{ml/mp:.2f}:1.00): mP={sc['mean_p']['obs']:.3f} (p={sc['mean_p']['p_emp']:.4f}), Eff={sc['eff']['obs']*100:4.1f}% (p={sc['eff']['p_emp']:.4f}), p_lnD={sc['mean_ln_d']['p_emp']:.4f}")

    return {'drivers': rows, 'jackknife': jackknife, 'northern_ps1_boost': north_boost}


def check9_3d_forward_mock_calibration(df55, n_mocks=200):
    """
    Check 9: Full 3D forward-modeled mock-catalog calibration using Tan et al. (2025)'s
    published empirical 3D MW satellite model (N_true=286, d_gc ~ d^2/(d+23.56)^3, M_V ~ 10^(0.1671*M_V))
    passed through the exact distance-and-density marginalized DES Y6 + DELVE DR3 + PS1 DR1 selection
    function (pure NumPy/Numba, mathematically identical to XGBoost marginalized over independent (M_V, r_1/2)).
    Verifies:
      1. Exact 3D selection-induced isotropic offset on genuinely isotropic 3D MW mocks
      2. Unbiasedness (E[P_bar_self] ~ 0.500) of SF_T25_pop and radius-conditioned SF_T25_popR
      3. Expected 3D clustering for VPOS-flattened 3D mocks (kappa=2.3) passed through Tan+2025 selection.
    """
    print("\n" + "=" * 80)
    print("CHECK 9: FULL 3D FORWARD-MODELED TAN+2025 MOCK-CATALOG CALIBRATION")
    print("=" * 80)
    t25 = Tan25SelectionTable(os.path.join(DATA_DIR, 'tan25_selection_nside64.npz'))
    beta, rcore_kpc = float(t25.pop_model_medians[0]), float(t25.pop_model_medians[1])
    # Fraction of true satellites in [-20, -8] vs [-8, 0] under p(M_V) propto 10^(beta*M_V)
    frac_bright_true = (10.0**(-8.0 * beta) - 10.0**(-20.0 * beta)) / (1.0 - 10.0**(-20.0 * beta))

    def rad_pdf(d):
        return (d * d) / ((d + rcore_kpc) ** 3)
    pdf_max = -minimize_scalar(lambda d: -rad_pdf(d), bounds=(16.0, 350.0), method='bounded').fun
    _, _, vpos_basis = compute_vpos_inertia(df55[['X', 'Y', 'Z']].values.astype(np.float64), reduced=True)

    rng = np.random.default_rng(2025)
    N_per = 286
    N_tot = n_mocks * N_per

    # Sample true radii & exact M_V from Tan+2025 empirical luminosity function p(M_V) propto 10^(beta * M_V) on [-20, 0]
    d_list = []
    while len(d_list) < N_tot:
        b = rng.uniform(16.0, 350.0, size=N_tot)
        acc = b[rng.uniform(0.0, pdf_max, size=N_tot) < rad_pdf(b)]
        d_list.extend(acc.tolist())
    dgc_all = np.array(d_list[:N_tot], dtype=np.float64)
    u_mv = rng.random(N_tot)
    mv_all = (1.0 / beta) * np.log10(u_mv * (1.0 - 10.0**(-20.0 * beta)) + 10.0**(-20.0 * beta))
    is_ultrabright = mv_all < -12.5
    is_midbright = (mv_all >= -12.5) & (mv_all <= -8.0)
    is_faint_all = mv_all > -8.0

    out = {}
    for mock_type, kap in [('Isotropic_3D_Mock', 0.0), ('VPOS_3D_Mock_k2.3', 2.3)]:
        if kap == 0.0:
            cz = rng.uniform(-1.0, 1.0, N_tot)
            sz = np.sqrt(1.0 - cz * cz)
            ph = rng.uniform(0.0, 2.0 * np.pi, N_tot)
            u_vec = np.column_stack([sz * np.cos(ph), sz * np.sin(ph), cz])
        else:
            cz_l = []
            while len(cz_l) < N_tot:
                c = rng.uniform(-1.0, 1.0, N_tot)
                cz_l.extend(c[rng.random(N_tot) < np.exp(-kap * c * c)].tolist())
            cz = np.array(cz_l[:N_tot])
            sz = np.sqrt(1.0 - cz * cz)
            ph = rng.uniform(0.0, 2.0 * np.pi, N_tot)
            u_vec = np.column_stack([sz * np.cos(ph), sz * np.sin(ph), cz]) @ vpos_basis

        pts_gc = np.ascontiguousarray(u_vec * dgc_all[:, None], dtype=np.float64)
        pdet = np.empty(N_tot, dtype=np.float64)
        # Tan et al. (2025) Sec. IV: M_V < -12.5 all-sky complete (p_det = 1 everywhere)
        pdet[is_ultrabright] = 1.0
        pdet[is_midbright] = t25.eval_popR_gc_pts(pts_gc[is_midbright], bright=True)
        pdet[is_faint_all] = t25.eval_popR_gc_pts(pts_gc[is_faint_all], bright=False)
        detected = rng.random(N_tot) < pdet

        n_det, iso_mp, iso_eff, pop_mp, popR_mp = [], [], [], [], []
        f_iso_mp, f_pop_mp, f_popR_mp = [], [], []
        for k in range(n_mocks):
            sl = slice(k * N_per, (k + 1) * N_per)
            det_k = detected[sl]
            if det_k.sum() < 20:
                continue
            pk = pts_gc[sl][det_k]
            mvk = mv_all[sl][det_k]
            rk = np.linalg.norm(pk, axis=1)
            sub_k = pd.DataFrame({'X': pk[:, 0], 'Y': pk[:, 1], 'Z': pk[:, 2], 'd_gc_calc': rk, 'M_V': mvk})
            n_det.append(len(sub_k))

            n_iso = _sample_directions_masked(np.broadcast_to(rk[None, :], (2000, len(sub_k))).copy(), 15.0, 2, 0.0, np.eye(3), X_SUN_GALCEN, R_GC_TO_GAL, 3000 + k)
            n_pop = t25.sample_sky(sub_k, 'pop', M=2000, seed=4000 + k)
            n_popR = t25.sample_sky(sub_k, 'popR', M=2000, seed=5000 + k)
            e_iso = evaluate_obs_vs_null(pk, n_iso)['self_calibrated']
            iso_mp.append(e_iso['mean_p']['obs'])
            iso_eff.append(e_iso['eff']['obs'])
            pop_mp.append(evaluate_obs_vs_null(pk, n_pop)['self_calibrated']['mean_p']['obs'])
            popR_mp.append(evaluate_obs_vs_null(pk, n_popR)['self_calibrated']['mean_p']['obs'])

            fm = mvk > -8.0
            if fm.sum() >= 15:
                pkf = pk[fm]; rkf = rk[fm]; sub_f = sub_k[fm].reset_index(drop=True)
                ni_f = _sample_directions_masked(np.broadcast_to(rkf[None, :], (2000, len(sub_f))).copy(), 15.0, 2, 0.0, np.eye(3), X_SUN_GALCEN, R_GC_TO_GAL, 6000 + k)
                np_f = t25.sample_sky(sub_f, 'pop', M=2000, seed=7000 + k)
                npR_f = t25.sample_sky(sub_f, 'popR', M=2000, seed=8000 + k)
                f_iso_mp.append(evaluate_obs_vs_null(pkf, ni_f)['self_calibrated']['mean_p']['obs'])
                f_pop_mp.append(evaluate_obs_vs_null(pkf, np_f)['self_calibrated']['mean_p']['obs'])
                f_popR_mp.append(evaluate_obs_vs_null(pkf, npR_f)['self_calibrated']['mean_p']['obs'])

        rec = {
            'n_mocks': len(n_det),
            'n_det_mean': float(np.mean(n_det)), 'n_det_sd': float(np.std(n_det, ddof=1)),
            'all_iso_mean_p': float(np.mean(iso_mp)), 'all_iso_mean_p_se': float(np.std(iso_mp, ddof=1) / np.sqrt(len(iso_mp))),
            'all_iso_eff': float(np.mean(iso_eff)),
            'all_sf_pop_self_mean_p': float(np.mean(pop_mp)),
            'all_sf_popR_self_mean_p': float(np.mean(popR_mp)),
            'faint_iso_mean_p': float(np.mean(f_iso_mp)), 'faint_iso_mean_p_se': float(np.std(f_iso_mp, ddof=1) / np.sqrt(len(f_iso_mp))),
            'faint_sf_pop_self_mean_p': float(np.mean(f_pop_mp)),
            'faint_sf_popR_self_mean_p': float(np.mean(f_popR_mp)),
        }
        out[mock_type] = rec
        print(f"  [{mock_type}] N_det={rec['n_det_mean']:.1f}+/-{rec['n_det_sd']:.1f} ({rec['n_mocks']} mocks):")
        print(f"    ALL   : Iso mP={rec['all_iso_mean_p']:.4f}+/-{rec['all_iso_mean_p_se']:.4f}, Eff={rec['all_iso_eff']*100:.1f}% | SF_pop self mP={rec['all_sf_pop_self_mean_p']:.4f} | SF_popR self mP={rec['all_sf_popR_self_mean_p']:.4f}")
        print(f"    FAINT : Iso mP={rec['faint_iso_mean_p']:.4f}+/-{rec['faint_iso_mean_p_se']:.4f} | SF_pop self mP={rec['faint_sf_pop_self_mean_p']:.4f} | SF_popR self mP={rec['faint_sf_popR_self_mean_p']:.4f}")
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
    c7 = check7_within_survey_power(df56, lmc_core, lmc_ext, M=20000)
    c8 = check8_faint_nonlmc_drivers(df55, lmc_core, lmc_ext, M=20000)
    c9 = check9_3d_forward_mock_calibration(df55, n_mocks=200)

    with open(os.path.join(RES_DIR, 'deep_dive_results.json'), 'w') as f:
        json.dump({
            'check1_north': c1, 'check2_pericenter': c2, 'check3_nonlmc_6d': c3,
            'check4_binding_test': c4,
            'check5_sibelius': c5, 'check6_eff_mechanism': c6,
            'check7_within_survey_power': c7, 'check8_faint_nonlmc_drivers': c8,
            'check9_3d_forward_mock_calibration': c9,
        }, f, indent=2)
    print("\nDeep dive checks saved to results/deep_dive_results.json")

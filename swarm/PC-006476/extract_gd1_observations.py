#!/usr/bin/env python3
"""
Standalone observational data & error calibration extractor for PC-006476.
Directly extracts the real GD-1 density, 2D morphology, and spatially resolved kinematic
data vectors and calibrated uncertainties from the public FITS catalogs:
  - Jarvis et al. (2026, arXiv:2604.20958), DESI DR2 + Gaia DR3 GD-1 release
    (Zenodo record 23599156: Jarvis_GD1_DESI_DR2_Zenodo.zip)
  - Bonaca et al. (2020, ApJL 892, L37, arXiv:2001.07215), MMT Hectochelle GD-1 spur catalog
    (https://raw.githubusercontent.com/abonaca/spur_rv/master/data/catalog.fits)
  - Nibauer et al. (2026, ApJ 1004, 62, arXiv:2510.02247), Table/Section 2 binary-marginalized
    3-bin radial-velocity dispersion: [1.7 +/- 1.2, 4.8 +0.7/-1.2, 3.7 +1.2/-1.8] km/s.

Also runs the seeded 500-draw N=952 Gaia finite-sample morphological error calibration on a
converged N_p=16,000 perturbed GD-1 stream and computes the Gaia DR3 Fourier binning/detrending
robustness grid (24/32/48 bins x poly deg 2/3/4).

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
      python3 extract_gd1_observations.py --catalog-dir /path/to/catalogs
  (Pass --download to automatically fetch public Zenodo & GitHub catalogs into --catalog-dir.)
"""
import argparse
import json
import math
import os
import sys
import urllib.request
import zipfile
import numpy as np
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from gd1_engine import (
    CONFIG_SPECS, W0_GD1_M25, galcen_to_gd1_obs, generate_chen25_ics,
    integrate_progenitor_orbit, make_mw_params, measure_density_morphology,
    read_fits_bintable, rs_cdm_hernquist, run_hybrid_sim
)

ZENODO_ZIP_URL = "https://zenodo.org/api/records/23599156/files/Jarvis_GD1_DESI_DR2_Zenodo.zip/content"
BONACA20_URL = "https://raw.githubusercontent.com/abonaca/spur_rv/master/data/catalog.fits"

# Fixed seeds for exact deterministic reproducibility
SEED_CALIB_IC = 202601
SEED_CALIB_SUB = 202602
SEED_CALIB_BOOT = 202603


def download_public_catalogs(cat_dir):
    os.makedirs(cat_dir, exist_ok=True)
    z_path = os.path.join(cat_dir, "Jarvis_GD1_DESI_DR2_Zenodo.zip")
    j_dir = os.path.join(cat_dir, "Jarvis_GD1_DESI_DR2_Zenodo")
    b_path = os.path.join(cat_dir, "bonaca20_catalog.fits")
    headers = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64)"}
    if not os.path.isdir(j_dir):
        if not os.path.isfile(z_path):
            print(f"Downloading Jarvis+26 Zenodo archive -> {z_path} ...")
            req = urllib.request.Request(ZENODO_ZIP_URL, headers=headers)
            with urllib.request.urlopen(req, timeout=120) as resp, open(z_path, "wb") as out:
                out.write(resp.read())
        with zipfile.ZipFile(z_path, "r") as zf:
            zf.extractall(cat_dir)
    if not os.path.isfile(b_path):
        print(f"Downloading Bonaca+20 MMT catalog -> {b_path} ...")
        req = urllib.request.Request(BONACA20_URL, headers=headers)
        with urllib.request.urlopen(req, timeout=60) as resp, open(b_path, "wb") as out:
            out.write(resp.read())


def infer_intrinsic_sigma(dv, verr, sig_prior=10.0):
    """
    Exact heteroskedastic Gaussian intrinsic-dispersion posterior with half-normal prior
    (sigma_prior = 10 km/s, matching Nibauer+26), analytically marginalized over bin mean mu
    under a flat prior.
    """
    dv = np.asarray(dv, dtype=np.float64)
    verr = np.asarray(verr, dtype=np.float64)
    m = np.isfinite(dv) & np.isfinite(verr) & (verr >= 0)
    dv, verr = dv[m], verr[m]
    if len(dv) < 3:
        return np.nan, np.nan, np.nan, np.nan
    sg = np.linspace(0.005, 20.0, 4000)
    v = sg[:, None] ** 2 + verr[None, :] ** 2
    w = 1.0 / v
    W = np.sum(w, axis=1)
    mu_hat = np.sum(w * dv[None, :], axis=1) / W
    chi2 = np.sum(w * (dv[None, :] - mu_hat[:, None]) ** 2, axis=1)
    logp = -0.5 * (np.sum(np.log(v), axis=1) + chi2 + np.log(W)) - 0.5 * (sg / sig_prior) ** 2
    logp -= logsumexp(logp)
    p = np.exp(logp)
    cdf = np.cumsum(p)
    cdf /= cdf[-1]
    q16, q50, q84 = np.interp([0.158655, 0.5, 0.841345], cdf, sg)
    w_med = 1.0 / (q50 ** 2 + verr ** 2)
    mu_med = float(np.sum(w_med * dv) / np.sum(w_med))
    return float(q50), float(q50 - q16), float(q84 - q50), mu_med


def calibrate_gaia952_morph_errors(gaia_dm, desi_dm, n_draws=500, n_gaia=952):
    """
    Empirical finite-sample morphological error calibration:
    Integrates a converged N_p=16,000 perturbed GD-1 stream (single M=1e8, Ar=0.2, b=0.25 kpc,
    t=-1.0 Gyr encounter in static MW) and draws n_draws=500 independent N=952 subsamples
    with fixed seed SEED_CALIB_BOOT to measure sigma_gaia952, then combines in quadrature
    with 0.5 * |Gaia - DESI_comp_corr| systematic difference.
    """
    p = make_mw_params('static')
    lmc0 = np.zeros((5001, 3))
    tg, po = integrate_progenitor_orbit(W0_GD1_M25, 5000.0, 1.0, p, lmc0)
    wic, sic = generate_chen25_ics(tg, po, 8000, 2.0e4, p, np.random.default_rng(SEED_CALIB_IC))
    empty = (np.zeros(0),) * 3 + (np.zeros(0, dtype=np.int64),) + (np.zeros(0),) * 2 + (np.zeros((0, 3)),) * 2
    wu = run_hybrid_sim(wic, sic, tg, p, lmc0, empty)
    p1u, p2u, _, _, _, vgu = galcen_to_gd1_obs(wu[:, :3], wu[:, 3:])
    mu = (p1u >= -70.0) & (p1u <= 10.0)
    pp2u = np.poly1d(np.polyfit(p1u[mu], p2u[mu], 4))
    pvu = np.poly1d(np.polyfit(p1u[mu], vgu[mu], 4))

    # Fixed perturber impact at t=-1000 Myr, phi1=-32 deg, b=0.25 kpc
    from generate_ensemble import sample_subhalo_impacts
    rs = 0.2 * rs_cdm_hernquist(1.0e8)
    sub = sample_subhalo_impacts(
        tg, po, wu, sic, p, lmc0,
        np.array([1.0e8]), np.array([rs]), np.array([5.0 * rs]),
        np.array([0], dtype=np.int64), np.array([1.0]), np.ones(len(tg)),
        np.random.default_rng(SEED_CALIB_SUB), sigma_kms=150.0,
        t_imp_forced=np.array([-1000.0]), phi1_imp_forced=np.array([-32.0]), b_forced=np.array([0.25])
    )
    wf = run_hybrid_sim(wic, sic, tg, p, lmc0, sub, m_split=1e7)
    p1, p2, _, _, _, vg = galcen_to_gd1_obs(wf[:, :3], wf[:, 3:])
    dv_u = vg - pvu(p1)
    dp2_u = p2 - pp2u(p1)
    in_r = (p1 >= -68.0) & (p1 <= 8.0) & (np.abs(dp2_u) < 4.0) & (np.abs(dv_u) < 35.0)
    dp2 = p2 - np.poly1d(np.polyfit(p1[in_r], p2[in_r], 4))(p1)
    m_d = (p1 >= -64.0) & (p1 < 0.0) & (np.abs(dp2) < 2.0) & (np.abs(dv_u) < 30.0)
    p1_d, dp2_d = p1[m_d], dp2[m_d]

    rng = np.random.default_rng(SEED_CALIB_BOOT)
    samples = {k: [] for k in ['log_P_lowk', 'log_P_midk', 'gap_depth', 'max_spur', 'wid_med', 'wiggle_rms', 'P_lowk', 'P_midk']}
    for _ in range(n_draws):
        idx = rng.choice(len(p1_d), size=n_gaia, replace=False)
        dm = measure_density_morphology(p1_d[idx], dp2_d[idx])
        samples['P_lowk'].append(dm['P_lowk'])
        samples['P_midk'].append(dm['P_midk'])
        samples['log_P_lowk'].append(math.log10(max(dm['P_lowk'] + 0.08, 0.01)))
        samples['log_P_midk'].append(math.log10(max(dm['P_midk'] + 0.08, 0.01)))
        samples['gap_depth'].append(dm['gap_depth'])
        samples['max_spur'].append(dm['max_spur'])
        samples['wid_med'].append(dm['wid_med'])
        samples['wiggle_rms'].append(dm['wiggle_rms'])

    g_vals = {
        'P_lowk': gaia_dm['P_lowk'], 'P_midk': gaia_dm['P_midk'],
        'log_P_lowk': math.log10(max(gaia_dm['P_lowk'] + 0.08, 0.01)),
        'log_P_midk': math.log10(max(gaia_dm['P_midk'] + 0.08, 0.01)),
        'gap_depth': gaia_dm['gap_depth'], 'max_spur': gaia_dm['max_spur'],
        'wid_med': gaia_dm['wid_med'], 'wiggle_rms': gaia_dm['wiggle_rms'],
    }
    d_vals = {
        'P_lowk': desi_dm['P_lowk'], 'P_midk': desi_dm['P_midk'],
        'log_P_lowk': math.log10(max(desi_dm['P_lowk'] + 0.08, 0.01)),
        'log_P_midk': math.log10(max(desi_dm['P_midk'] + 0.08, 0.01)),
        'gap_depth': desi_dm['gap_depth'], 'max_spur': desi_dm['max_spur'],
        'wid_med': desi_dm['wid_med'], 'wiggle_rms': desi_dm['wiggle_rms'],
    }
    cal = {}
    for k in samples:
        sig_g = float(np.nanstd(samples[k]))
        diff_gd = float(abs(g_vals[k] - d_vals[k]))
        cal[k] = {
            'sigma_gaia952': sig_g,
            'abs_gaia_desi_diff': diff_gd,
            'sigma_total': float(math.hypot(sig_g, 0.5 * diff_gd)),
        }
    return cal


def extract_all(cat_dir, out_dir):
    j_dir = os.path.join(cat_dir, "Jarvis_GD1_DESI_DR2_Zenodo")
    b_path = os.path.join(cat_dir, "bonaca20_catalog.fits")

    # 1. Gaia DR3 uniform member sample (Jarvis+26 Figure 4 top panel)
    _, gtab = read_fits_bintable(os.path.join(j_dir, "Figure4_phi2_top_stars.fits"), hdu=1)
    _, gtrk = read_fits_bintable(os.path.join(j_dir, "Figure4_phi2_top_track.fits"), hdu=1)
    p1_g = np.asarray(gtab['phi1'], dtype=np.float64)
    p2_g = np.asarray(gtab['phi2'], dtype=np.float64)
    dp2_g = p2_g - np.interp(p1_g, gtrk['phi1'], gtrk['phi2'])
    gaia_dm = measure_density_morphology(p1_g, dp2_g)

    # Gaia DR3 Fourier binning/detrending convergence grid
    fourier_gaia = []
    for nb in [24, 32, 48]:
        for pd in [2, 3, 4]:
            dm_f = measure_density_morphology(p1_g, dp2_g, nbins=nb, poly_deg=pd)
            fourier_gaia.append({
                'nbins': nb, 'poly_deg': pd,
                'P_lowk': dm_f['P_lowk'], 'P_midk': dm_f['P_midk'], 'P_shot': dm_f['P_shot'],
            })

    # 2. DESI DR2 completeness-corrected density/morphology (Table7_all + Figure15_2D_hist)
    _, t7 = read_fits_bintable(os.path.join(j_dir, "Table7_all.fits"), hdu=1)
    _, h15 = read_fits_bintable(os.path.join(j_dir, "Figure15_2D_hist.fits"), hdu=1)
    comp_map = np.asarray(h15['completeness'], dtype=np.float64)  # shape (99, 99): row=phi2[-10,10], col=phi1[-90,20]
    m_mem = (np.asarray(t7['P_THIN']) + np.asarray(t7['P_COCOON'])) > 0.5
    p1_d = np.asarray(t7['phi1'], dtype=np.float64)
    p2_d = np.asarray(t7['phi2'], dtype=np.float64)
    dp2_d = np.asarray(t7['DELTA_PHI2'], dtype=np.float64)
    dv_d = np.asarray(t7['DELTA_VGSR'], dtype=np.float64)
    verr_d = np.asarray(t7['V_ERR'], dtype=np.float64)
    rmag_d = np.asarray(t7['RMAG0'], dtype=np.float64)
    p_thin_d = np.asarray(t7['P_THIN'], dtype=np.float64)

    # Exact Jarvis+26 Eq. (1) completeness-defined range: 16 < r0 < 19, members in [-64, 0], |dp2| < 2
    m_cc = m_mem & (p1_d >= -64.0) & (p1_d < 0.0) & (np.abs(dp2_d) < 2.0) & (rmag_d > 16.0) & (rmag_d < 19.0)
    ix = np.clip(np.round((p1_d[m_cc] - (-90.0)) / 110.0 * 98.0).astype(int), 0, 98)
    iy = np.clip(np.round((p2_d[m_cc] - (-10.0)) / 20.0 * 98.0).astype(int), 0, 98)
    c_val = np.clip(comp_map[iy, ix], 0.10, 1.0)
    w_cc = 1.0 / np.where(np.isfinite(c_val), c_val, np.nanmedian(c_val))
    desi_dm = measure_density_morphology(p1_d[m_cc], dp2_d[m_cc], weights=w_cc)

    # 3. DESI DR2 10-deg radial-velocity dispersion profile (thin+spur)
    m_ts_base = m_mem & (dp2_d > -0.75) & (dp2_d < 2.0) & (np.abs(dv_d) < 30.0)
    desi_bin10 = []
    for a in range(-60, 0, 10):
        mb = m_ts_base & (p1_d >= a) & (p1_d < a + 10)
        sv, lo, hi, _ = infer_intrinsic_sigma(dv_d[mb], verr_d[mb])
        desi_bin10.append({'bin': [a, a + 10], 'N': int(np.sum(mb)), 'sv': sv, 'sv_lo': lo, 'sv_hi': hi})

    # 4. DESI DR2 3-bin kinematic selections across all 5 cuts
    selections = {
        'desi_thin_spur': m_mem & (dp2_d > -0.75) & (dp2_d < 2.0) & (np.abs(dv_d) < 30.0),
        'desi_thin_core': m_mem & (np.abs(dp2_d) < 0.75) & (np.abs(dv_d) < 30.0),
        'desi_thin_15':   m_mem & (np.abs(dp2_d) < 0.75) & (np.abs(dv_d) < 15.0),
        'desi_gmm_thin':  (p_thin_d > 0.5) & (np.abs(dv_d) < 30.0),
        'desi_all':       m_mem & (np.abs(dv_d) < 30.0),
    }
    desi_3bin = {}
    for sname, smask in selections.items():
        bins_out = []
        svs = []
        ntot = 0
        for a, b in [(-60.0, -40.0), (-40.0, -20.0), (-20.0, 0.0)]:
            mb = smask & (p1_d >= a) & (p1_d < b)
            sv, lo, hi, _ = infer_intrinsic_sigma(dv_d[mb], verr_d[mb])
            bins_out.append({
                'bin': [a, b], 'N': int(np.sum(mb)),
                'sv': sv, 'sv_lo': lo, 'sv_hi': hi, 'sv_err': 0.5 * (lo + hi),
            })
            svs.append(sv)
            ntot += int(np.sum(mb))
        desi_3bin[sname] = {
            'bins': bins_out,
            'R_loc': float(svs[1] / (0.5 * (svs[0] + svs[2]))),
            'N_tot': ntot,
        }

    # 5. Bonaca+20 MMT Hectochelle spur vs main kinematics
    _, btab = read_fits_bintable(b_path, hdu=1)
    mb_mem = np.asarray(btab['mem']) == ord('T')
    bp1 = np.asarray(btab['phi1'][mb_mem], dtype=np.float64)
    bp2 = np.asarray(btab['phi2'][mb_mem], dtype=np.float64)
    bdv = np.asarray(btab['delta_Vrad'][mb_mem], dtype=np.float64)
    bverr = np.asarray(btab['std_Vrad'][mb_mem], dtype=np.float64)
    bdp2 = bp2 - np.interp(bp1, gtrk['phi1'], gtrk['phi2'])
    ms_b = bdp2 > 0.55
    sv_sp, lo_sp, hi_sp, mu_sp = infer_intrinsic_sigma(bdv[ms_b], bverr[ms_b])
    sv_mn, lo_mn, hi_mn, mu_mn = infer_intrinsic_sigma(bdv[~ms_b], bverr[~ms_b])
    mmt_bonaca20 = {
        'N_mem': int(np.sum(mb_mem)),
        'med_verr': float(np.median(bverr)),
        'spur': {'N': int(np.sum(ms_b)), 'sv': sv_sp, 'sv_lo': lo_sp, 'sv_hi': hi_sp, 'mu_dv': mu_sp},
        'main': {'N': int(np.sum(~ms_b)), 'sv': sv_mn, 'sv_lo': lo_mn, 'sv_hi': hi_mn, 'mu_dv': mu_mn},
        'abs_delta_v_spur_main': float(abs(mu_sp - mu_mn)),
    }

    # 6. Empirical N=952 Gaia finite-sample + Gaia/DESI systematic error calibration
    morph_err_cal = calibrate_gaia952_morph_errors(gaia_dm, desi_dm, n_draws=500, n_gaia=952)

    def _pack_dm(dm):
        return {
            'N_range': dm['N_range'],
            'morph': {
                'gap_depth': dm['gap_depth'],
                'gap_narrow': dm['gap_narrow'],
                'gap_phi1': dm['gap_phi1'],
                'max_spur_asym': dm['max_spur'],
                'spur_phi1': dm['spur_phi1'],
                'gd1_spur_asym': dm['gd1_spur_asym'],
                'gd1_spur_pos_frac': dm['gd1_spur_pos_frac'],
                'gap_spur_sep_deg': float(abs(dm['gap_phi1'] - dm['spur_phi1'])),
                'widths_3bin_deg': dm['widths_3bin'],
                'wiggle_rms_deg': dm['wiggle_rms'],
                'core_frac_profile': dm['core_frac'],
                'core_phi1_centers': dm['core_cen'],
            },
            'freqs_deg_inv': dm['freqs'],
            'P_raw': dm['P_raw'],
            'P_sub': dm['P_sub'],
            'P_shot': dm['P_shot'],
            'P_lowk_sub': dm['P_lowk'],
            'P_lowk_1621_sub': dm['P_lowk_1621'],
            'P_midk_sub': dm['P_midk'],
            'P_lowk_raw': dm['P_lowk_raw'],
            'P_midk_raw': dm['P_midk_raw'],
        }

    obs_summary = {
        'metadata': {
            'sources': {
                'gaia_uniform': 'Jarvis+26 Zenodo 23599156 Figure4_phi2_top_stars.fits + Figure4_phi2_top_track.fits',
                'desi_dr2': 'Jarvis+26 Zenodo 23599156 Table7_all.fits + Figure15_2D_hist.fits',
                'mmt_bonaca20': 'Bonaca+20 GitHub abonaca/spur_rv data/catalog.fits',
                'nibauer26_3bin': 'Nibauer et al. (2026, ApJ 1004, 62, arXiv:2510.02247) Sec. 2 (160 stars, binary-marginalized)',
            },
            'N_desi_members_total': int(np.sum(m_mem)),
        },
        'gaia_uniform': _pack_dm(gaia_dm),
        'desi_comp_corr': _pack_dm(desi_dm),
        'desi_bin10': desi_bin10,
        'nibauer26_3bin': {
            'med': [1.7, 4.8, 3.7],
            'lo':  [1.2, 1.2, 1.8],
            'hi':  [1.2, 0.7, 1.2],
        },
        'fourier_gaia': fourier_gaia,
    }
    err_cal_out = {
        'metadata': {
            'calibration_seeds': {
                'ic_seed': SEED_CALIB_IC,
                'subhalo_seed': SEED_CALIB_SUB,
                'subsample_seed': SEED_CALIB_BOOT,
                'n_draws': 500,
                'n_gaia': 952,
            },
            'dispersion_estimator': 'Exact heteroskedastic Gaussian likelihood marginalized over flat-prior bin mean mu, half-normal(10 km/s) prior on sigma',
        },
        'desi_3bin': desi_3bin,
        'mmt_bonaca20': mmt_bonaca20,
        'morph_err_cal': morph_err_cal,
    }

    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, 'gd1_observed_summary.json'), 'w') as f:
        json.dump(obs_summary, f, indent=2)
    with open(os.path.join(out_dir, 'obs_errors_calibrated.json'), 'w') as f:
        json.dump(err_cal_out, f, indent=2)

    # Also update fourier_gaia inside convergence_tables.json if present
    conv_path = os.path.join(out_dir, 'convergence_tables.json')
    if os.path.isfile(conv_path):
        conv = json.load(open(conv_path))
        conv['fourier_gaia'] = fourier_gaia
        with open(conv_path, 'w') as f:
            json.dump(conv, f, indent=2)

    print("=== EXTRACTED GD-1 OBSERVATIONAL SUMMARY ===")
    print(f"  Gaia uniform (N={gaia_dm['N_range']}): P_lowk={gaia_dm['P_lowk']:.3f}, P_midk={gaia_dm['P_midk']:.3f} (shot={gaia_dm['P_shot']:.3f}), "
          f"gap={gaia_dm['gap_depth']:.3f} (@{gaia_dm['gap_phi1']:.0f}), spur={gaia_dm['max_spur']:.3f} (@{gaia_dm['spur_phi1']:.0f}), "
          f"wid_med={gaia_dm['wid_med']:.3f}, wig={gaia_dm['wiggle_rms']:.3f}")
    print(f"  DESI comp-corr (N={desi_dm['N_range']}): P_lowk={desi_dm['P_lowk']:.3f}, P_midk={desi_dm['P_midk']:.3f} (shot={desi_dm['P_shot']:.3f}), "
          f"gap={desi_dm['gap_depth']:.3f}, spur={desi_dm['max_spur']:.3f}, wid_med={desi_dm['wid_med']:.3f}, wig={desi_dm['wiggle_rms']:.3f}")
    for sname, sd in desi_3bin.items():
        svs = [f"{b['sv']:.2f}+/-{b['sv_err']:.2f}" for b in sd['bins']]
        print(f"  {sname:15s} (N={sd['N_tot']:3d}): {svs} | R_loc={sd['R_loc']:.2f}")
    print(f"  MMT Bonaca+20 (N={mmt_bonaca20['N_mem']}): spur={sv_sp:.2f}(-{lo_sp:.2f}/+{hi_sp:.2f}, N={mmt_bonaca20['spur']['N']}), "
          f"main={sv_mn:.2f}(-{lo_mn:.2f}/+{hi_mn:.2f}, N={mmt_bonaca20['main']['N']}), |dv|={mmt_bonaca20['abs_delta_v_spur_main']:.2f} km/s")
    print("  Calibrated morphological errors (sigma_gaia952 -> sigma_total):")
    for k, v in morph_err_cal.items():
        print(f"    {k:12s}: sig952={v['sigma_gaia952']:.4f}, |G-D|={v['abs_gaia_desi_diff']:.4f}, sig_tot={v['sigma_total']:.4f}")


def main():
    parser = argparse.ArgumentParser(description='Extract real GD-1 observables & calibrated errors from public FITS catalogs')
    parser.add_argument('--catalog-dir', default=os.path.join(HERE, '.catalogs'), help='Directory containing Jarvis+26 & Bonaca+20 catalogs')
    parser.add_argument('--out-dir', default=os.path.join(HERE, 'data'), help='Output data directory')
    parser.add_argument('--download', action='store_true', help='Download public catalogs from Zenodo/GitHub if missing')
    args = parser.parse_args()
    if args.download:
        download_public_catalogs(args.catalog_dir)
    extract_all(args.catalog_dir, args.out_dir)


if __name__ == '__main__':
    main()

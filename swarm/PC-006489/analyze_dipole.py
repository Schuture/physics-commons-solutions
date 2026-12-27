"""
End-to-end analysis for PC-006489:
  1. Reproduces Secrest+21 / Bashir+25 baseline CatWISE2020 selection
     (9.0 < W1_0 < 16.4, (W1-W2)_0 >= 0.8, Planck GNILC R2.01 dust correction
     with Wang & Chen 2019 Table 3 coefficients, |b|>30 deg + LMC/SMC/M31/M33 +
     2MASS bright-star mask, ecliptic bias correction).
  2. Reproduces Panwar+24 (arXiv:2405.16853) Tables 1-3 color-bin splits.
  3. Cross-matches with Gaia DR3 (IRSA gaia_dr3_source) + CatWISE2020 mid-IR
     proper motions + SDSS DR16 Stripe 82 spectroscopic ground truth.
  4. Maps contaminant density, dipole vector, Galactic-latitude & color
     dependence, and pseudo-C_l power spectrum.
  5. Refits the dipole via subtraction + joint linear-template regression +
     unmatched-contaminant systematic brackets.
  6. Recomputes P(D >= D_obs | CMB kinematic null) under Bashir+25 S0-S5
     (plus data-calibrated C_l) with full convergence tables.
"""
import os, sys, glob, gzip, json, time
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from healpix_utils import (
    dir2vec, vec2dir, equatorial_to_galactic, galactic_to_ecliptic,
    ang2pix_ring, pix2ang_ring, pix2vec_ring, nside2npix, ud_grade_ring,
    fit_dipole_lstsq, CMB_LON_DEG, CMB_LAT_DEG, CMB_BETA,
)
from bashir_sims import (
    compute_catwise_cl, estimate_cutsky_pseudo_cl,
    build_estimator_harmonic_cov, sample_dipole_pvalues, kinematic_dipole_vec,
)

# Wang & Chen (2019, arXiv:1904.04575, Table 3) relative extinction A_lambda / A_V
# with R_V = 3.1: A_W1/A_V = 0.039 +- 0.004, A_W2/A_V = 0.026 +- 0.004
A_W1_PER_EBV = 3.1 * 0.039  # 0.1209
A_W2_PER_EBV = 3.1 * 0.026  # 0.0806

# Major extended foregrounds masked following Secrest+21 (2009.14826) & GitHub repo
EXT_MASKS_GAL = [
    ('LMC', 280.465262, -32.888503, 11.5),
    ('SMC', 302.796991, -44.299311, 5.52),
    ('M31', 121.1743, -21.5733, 3.0),
    ('M33', 133.6102, -31.3308, 1.5),
    ('ForA', 240.16, -56.69, 1.5),
    ('CenA', 309.52, 19.42, 2.0),
]


def angular_sep_deg(ra1, dec1, ra2, dec2):
    """Exact haversine angular separation in degrees."""
    r1, d1 = np.deg2rad(ra1), np.deg2rad(dec1)
    r2, d2 = np.deg2rad(ra2), np.deg2rad(dec2)
    sd = np.sin(0.5 * (d2 - d1))
    sr = np.sin(0.5 * (r2 - r1))
    a = np.clip(sd * sd + np.cos(d1) * np.cos(d2) * sr * sr, 0.0, 1.0)
    return np.rad2deg(2.0 * np.arcsin(np.sqrt(a)))


def ang_angle_deg(lon1, lat1, lon2, lat2):
    v1 = dir2vec(lon1, lat1)
    v2 = dir2vec(lon2, lat2)
    return float(np.rad2deg(np.arccos(np.clip(np.dot(v1, v2), -1.0, 1.0))))


def build_sky_mask(nside, galcut=30.0, twomass_df=None, k_max=5.0, nside_hi=512):
    """
    Construct Secrest+21-style cut-sky mask on HEALPix RING grid:
      |b| > galcut, LMC/SMC/M31/M33/ForA/CenA, plus 2MASS bright-star circles
      log10(r/deg) = -0.134 * K - 0.471 (applied at high resolution if desired).
    """
    npix = nside2npix(nside)
    lon, lat = pix2ang_ring(nside)
    vec = dir2vec(lon, lat)
    mask = (np.abs(lat) > galcut).astype(np.float64)

    for _, ml, mb, mrad in EXT_MASKS_GAL:
        mv = dir2vec(ml, mb)
        cos_r = np.cos(np.deg2rad(mrad))
        mask[(vec @ mv) >= cos_r] = 0.0

    # Apply 2MASS bright stars mask directly on pixel centers or high-res downgraded
    if twomass_df is not None and k_max is not None:
        tm = twomass_df[twomass_df['k_m'] < k_max]
        tl, tb = equatorial_to_galactic(tm['ra'].values, tm['dec'].values)
        tvec = dir2vec(tl, tb)
        trad = 10.0 ** (-0.134 * tm['k_m'].values - 0.471)  # deg
        # Chord length = 2 sin(r/2)
        tree_pix = cKDTree(vec)
        if nside >= 64:
            # Mask pixel centers falling within max(rad, 0.5*pix_res) or rad
            pix_chord = 2.0 * np.sin(np.deg2rad(trad) / 2.0)
            for i in range(len(trad)):
                if abs(tb[i]) < galcut - 2.0:
                    continue
                hits = tree_pix.query_ball_point(tvec[i], pix_chord[i])
                if hits:
                    mask[hits] = 0.0
    return mask


def ecliptic_linear_weight(elon, elat, mask, nside, counts):
    """Fit Secrest+21 linear trend of source density vs |elat| and return per-pixel weight map."""
    good = mask > 0
    pix_lon, pix_lat = pix2ang_ring(nside)
    _, pix_elat = galactic_to_ecliptic(pix_lon, pix_lat)
    pix_area_deg2 = 41252.96125 / nside2npix(nside)
    dens = counts / pix_area_deg2
    abs_e = np.abs(pix_elat[good])
    y = dens[good]
    # Linear fit y = a + b * |elat|
    A = np.column_stack([np.ones_like(abs_e), abs_e])
    coef, _, _, _ = np.linalg.lstsq(A, y, rcond=None)
    intercept, slope = float(coef[0]), float(coef[1])
    model_all = intercept + slope * np.abs(pix_elat)
    # Weight = mean_model / model_all (normalizes ecliptic equator/pole bias)
    # Secrest+21 divides density by fitted linear function (equivalently multiplies by w)
    w_map = np.where(model_all > 0, intercept / model_all, 1.0)
    # Quadratic check
    Aq = np.column_stack([np.ones_like(abs_e), abs_e, abs_e ** 2])
    coefq, _, _, _ = np.linalg.lstsq(Aq, y, rcond=None)
    return {
        'intercept_deg2': intercept,
        'slope_deg2_per_deg': slope,
        'quad_coefs': [float(c) for c in coefq],
        'weight_map': w_map,
        'ecl_template_abs': np.abs(pix_elat) / 90.0,
    }


def load_gaia_nearest(gaia_dir, cw_ra, cw_dec, max_r_arcsec=3.0):
    """
    Load chunked gaia_chunk_*.csv.gz files and keep ONLY the nearest Gaia DR3
    match per CatWISE source (plus all neighbor counts within 3 arcsec).
    """
    files = sorted(glob.glob(os.path.join(gaia_dir, 'gaia_chunk_*.csv.gz')))
    print(f'Loading {len(files)} Gaia DR3 chunk files...', flush=True)
    n = len(cw_ra)
    best_sep = np.full(n, 999.0, dtype=np.float32)
    n_nbr = np.zeros(n, dtype=np.uint8)
    g_id = np.full(n, -1, dtype=np.int64)
    cols_f = [
        'phot_g_mean_mag', 'bp_rp', 'bp_g', 'g_rp', 'phot_bp_rp_excess_factor',
        'parallax', 'parallax_error',
        'pm', 'pmra', 'pmra_error', 'pmdec', 'pmdec_error', 'ruwe',
        'astrometric_excess_noise', 'astrometric_excess_noise_sig',
        'ipd_gof_harmonic_amplitude', 'ipd_frac_multi_peak',
        'classprob_dsc_combmod_star', 'classprob_dsc_combmod_quasar',
        'classprob_dsc_combmod_galaxy',
    ]
    cols_i = ['in_qso_candidates', 'in_galaxy_candidates', 'non_single_star']
    data_f = {c: np.full(n, np.nan, dtype=np.float32) for c in cols_f}
    data_i = {c: np.zeros(n, dtype=np.int8) for c in cols_i}

    for fn in files:
        with gzip.open(fn, 'rt') as f:
            df = pd.read_csv(f)
        if len(df) == 0:
            continue
        idx = df['cw_idx'].values.astype(np.int64)
        sep = angular_sep_deg(cw_ra[idx], cw_dec[idx], df['gra'].values, df['gdec'].values) * 3600.0
        keep = sep <= max_r_arcsec
        if not np.any(keep):
            continue
        df = df.iloc[keep].copy()
        idx = idx[keep]
        sep = sep[keep].astype(np.float32)
        np.add.at(n_nbr, idx, 1)
        # Sort by sep ascending, drop duplicates keeping nearest
        order = np.argsort(sep)
        idx_s = idx[order]
        sep_s = sep[order]
        _, first = np.unique(idx_s, return_index=True)
        idx_u = idx_s[first]
        sep_u = sep_s[first]
        row_u = order[first]
        better = sep_u < best_sep[idx_u]
        if np.any(better):
            iu = idx_u[better]
            ru = row_u[better]
            best_sep[iu] = sep_u[better]
            g_id[iu] = df['gaia_id'].values[ru].astype(np.int64)
            for c in cols_f:
                if c in df.columns:
                    data_f[c][iu] = pd.to_numeric(df[c].iloc[ru], errors='coerce').values.astype(np.float32)
            for c in cols_i:
                if c in df.columns:
                    data_i[c][iu] = pd.to_numeric(df[c].iloc[ru], errors='coerce').fillna(0).values.astype(np.int8)

    out = {'gaia_id': g_id, 'sep_arcsec': best_sep, 'n_nbr_3as': n_nbr}
    out.update(data_f)
    out.update(data_i)
    return out


def main():
    data_dir = '.tmp/PC-006489/data'
    out_dir = 'submission/PC-006489'
    os.makedirs(out_dir, exist_ok=True)
    results = {}

    # 1. Load CatWISE2020 + Planck dust + 2MASS bright stars
    t0 = time.time()
    parts = []
    for name in ['cw_north.csv', 'cw_south.csv', 'cw_midlat.csv']:
        p = os.path.join(data_dir, name)
        if os.path.exists(p):
            dfp = pd.read_csv(p, dtype={'source_id': str, 'ab_flags': str, 'cc_flags': str})
            print(f'Loaded {name}: {len(dfp)} rows', flush=True)
            parts.append(dfp)
    cw = pd.concat(parts, ignore_index=True).drop_duplicates(subset=['source_id']).reset_index(drop=True)
    print(f'Total unique CatWISE2020 (|b|>=19.5, pre-dust): {len(cw)} ({time.time()-t0:.1f}s)', flush=True)

    # Apply Planck GNILC R2.01 extinction correction
    ebv_data = np.load(os.path.join(data_dir, 'planck_gnilc_ebv.npz'))
    ebv_512 = ebv_data['ebv_512']
    pix512 = ang2pix_ring(512, cw['glon'].values, cw['glat'].values)
    ebv_src = ebv_512[pix512].astype(np.float64)
    cw['ebv'] = ebv_src
    cw['w1_0'] = cw['w1mpro'].values - A_W1_PER_EBV * ebv_src
    cw['w2_0'] = cw['w2mpro'].values - A_W2_PER_EBV * ebv_src
    cw['col_0'] = cw['w1_0'].values - cw['w2_0'].values
    cw['w1cov_ok'] = cw['w1cov'].values >= 80.0
    print(f'Post-extinction 9<W1_0<16.4 & col_0>=0.8 & w1cov>=80 at |b|>30: '
          f'{int(np.sum((cw["w1_0"]>9.0)&(cw["w1_0"]<16.4)&(cw["col_0"]>=0.8)&cw["w1cov_ok"]&(np.abs(cw["glat"])>30)))}',
          flush=True)
    print(f'Dropped by w1cov<80 (in |b|>30 cut): '
          f'{int(np.sum((cw["w1_0"]>9.0)&(cw["w1_0"]<16.4)&(cw["col_0"]>=0.8)&(~cw["w1cov_ok"])&(np.abs(cw["glat"])>30)))}',
          flush=True)

    # Filter to exact science superset (keep |b|>=20 for latitude tests, 9<W1_0<16.4, col_0>=0.8, w1cov>=80)
    sel_sup = (
        (cw['w1_0'] > 9.0) & (cw['w1_0'] < 16.4) &
        (cw['col_0'] >= 0.8) & cw['w1cov_ok'] &
        (np.abs(cw['glat']) >= 20.0)
    )
    cw = cw.loc[sel_sup].reset_index(drop=True)
    # CatWISE mid-IR proper motion SNR
    pm_cw = np.sqrt(cw['pmra'].values ** 2 + cw['pmdec'].values ** 2)
    sig_pm_cw = np.sqrt(
        (cw['pmra'].values * cw['sigpmra'].values) ** 2 +
        (cw['pmdec'].values * cw['sigpmdec'].values) ** 2
    ) / np.maximum(pm_cw, 1e-12)
    cw['cw_pm_arcsec_yr'] = pm_cw
    cw['cw_pm_snr'] = np.where(np.isfinite(pm_cw / sig_pm_cw), pm_cw / sig_pm_cw, 0.0)

    # Save index table for Gaia cross-match if not already done
    xmatch_in = os.path.join(data_dir, 'cw_for_gaia.npz')
    if not os.path.exists(xmatch_in):
        np.savez(xmatch_in, cw_idx=np.arange(len(cw), dtype=np.int64),
                 ra=cw['ra'].values, dec=cw['dec'].values)
    print(f'Saved {len(cw)} rows for Gaia cross-match -> {xmatch_in}', flush=True)

    # Check if Gaia chunks exist
    gaia_dir = os.path.join(data_dir, 'gaia_chunks')
    gaia_files = glob.glob(os.path.join(gaia_dir, 'gaia_chunk_*.csv.gz'))
    if not gaia_files:
        print('No Gaia chunks yet — run crossmatch_gaia.py first! Running baseline only.', flush=True)

    # 2. Build masks (nside = 32, 64, 128)
    tm = pd.read_csv(os.path.join(data_dir, 'twomass_bright.csv'))
    nside = 64
    mask64 = build_sky_mask(nside, galcut=30.0, twomass_df=tm, k_max=5.0)
    fsky64 = float(np.mean(mask64))
    pix64 = ang2pix_ring(nside, cw['glon'].values, cw['glat'].values)
    in_mask = mask64[pix64] > 0
    print(f'Mask Nside=64 f_sky = {fsky64:.4f} (Secrest+21: ~0.474), N_in_mask = {int(in_mask.sum())}', flush=True)

    # Also test mask without bright stars (|b|>30 + LMC/SMC/M31/M33)
    mask64_nobrt = build_sky_mask(nside, galcut=30.0, twomass_df=None)
    print(f'Mask no-2MASS f_sky = {float(np.mean(mask64_nobrt)):.4f}, N = {int((mask64_nobrt[pix64]>0).sum())}', flush=True)

    # 3. Baseline dipole & Panwar+24 color splits
    counts_raw = np.bincount(pix64, minlength=nside2npix(nside)).astype(np.float64)
    ecl_info = ecliptic_linear_weight(cw['elon'].values, cw['elat'].values, mask64, nside, counts_raw)
    w_ecl = ecl_info['weight_map']
    dens_corr = counts_raw * w_ecl
    print(f"Ecliptic linear fit: intercept={ecl_info['intercept_deg2']:.2f} deg^-2 (S21: 68.89), "
          f"slope={ecl_info['slope_deg2_per_deg']:.4f} deg^-3 (S21: -0.051)", flush=True)

    res_unw = fit_dipole_lstsq(counts_raw, mask64)
    res_ecl = fit_dipole_lstsq(dens_corr, mask64)
    res_ecl_q = fit_dipole_lstsq(dens_corr, mask64, lmax=2)
    res_ecl_qo = fit_dipole_lstsq(dens_corr, mask64, lmax=3)
    res_ecl_tmpl = fit_dipole_lstsq(counts_raw, mask64, templates={'ecl': ecl_info['ecl_template_abs']})

    for lbl, r in [('raw M+D', res_unw), ('ecl-corr M+D', res_ecl), ('ecl-corr M+D+Q', res_ecl_q),
                   ('ecl-corr M+D+Q+O', res_ecl_qo), ('ecl-tmpl M+D', res_ecl_tmpl)]:
        sep = ang_angle_deg(r['D_lon'], r['D_lat'], CMB_LON_DEG, CMB_LAT_DEG)
        print(f"BASELINE {lbl:18s}: D={r['D_amp']*1e3:.3f}+-{r['sigma_D_amp']*1e3:.3f}e-3, "
              f"(l,b)=({r['D_lon']:.1f}, {r['D_lat']:.1f}), sep_CMB={sep:.1f} deg, "
              f"cond={r['cond']:.2f}, chi2/dof={r['chi2_dof_poisson']:.3f}", flush=True)

    results['baseline'] = {
        'N_total_superset': int(len(cw)),
        'N_in_mask64': int(in_mask.sum()),
        'fsky64': fsky64,
        'ecliptic_fit': {k: v for k, v in ecl_info.items() if k not in ('weight_map', 'ecl_template_abs')},
        'fits': {
            lbl: {
                'D_amp': r['D_amp'], 'sigma_D_amp': r['sigma_D_amp'],
                'D_vec': r['D_vec'].tolist(), 'D_lon': r['D_lon'], 'D_lat': r['D_lat'],
                'sep_CMB_deg': ang_angle_deg(r['D_lon'], r['D_lat'], CMB_LON_DEG, CMB_LAT_DEG),
                'cond': r['cond'], 'chi2_dof_poisson': r['chi2_dof_poisson'],
            }
            for lbl, r in [('raw_MD', res_unw), ('ecl_corr_MD', res_ecl),
                           ('ecl_corr_MDQ', res_ecl_q), ('ecl_corr_MDQO', res_ecl_qo),
                           ('ecl_tmpl_MD', res_ecl_tmpl)]
        }
    }

    # Panwar+24 color-bin splits
    color_bins = [
        ('0.8-0.9', 0.8, 0.9), ('0.9-1.0', 0.9, 1.0), ('1.0-1.1', 1.0, 1.1),
        ('1.1-1.2', 1.1, 1.2), ('1.2-1.3', 1.2, 1.3), ('1.3-1.4', 1.3, 1.4),
        ('>=1.4', 1.4, 9.9), ('0.8-1.1', 0.8, 1.1), ('1.1-1.4', 1.1, 1.4),
        ('>=1.1', 1.1, 9.9),
    ]
    results['color_bins_baseline'] = {}
    for bname, clo, chi in color_bins:
        sel = (cw['col_0'].values >= clo) & (cw['col_0'].values < chi)
        cb = np.bincount(pix64[sel], minlength=nside2npix(nside)).astype(np.float64)
        eb = ecliptic_linear_weight(cw['elon'].values[sel], cw['elat'].values[sel], mask64, nside, cb)
        rb = fit_dipole_lstsq(cb * eb['weight_map'], mask64)
        results['color_bins_baseline'][bname] = {
            'N_in_mask': int(np.sum(sel & in_mask)),
            'D_amp': rb['D_amp'], 'sigma_D_amp': rb['sigma_D_amp'],
            'D_lon': rb['D_lon'], 'D_lat': rb['D_lat'],
            'sep_CMB_deg': ang_angle_deg(rb['D_lon'], rb['D_lat'], CMB_LON_DEG, CMB_LAT_DEG),
        }
        print(f"  COLOR [{bname:7s}]: N={int(np.sum(sel&in_mask)):7d}, "
              f"D={rb['D_amp']*1e3:.2f}+-{rb['sigma_D_amp']*1e3:.2f}e-3, "
              f"(l,b)=({rb['D_lon']:.1f}, {rb['D_lat']:.1f})", flush=True)

    with open(os.path.join(out_dir, 'baseline_check.json'), 'w') as f:
        json.dump(results, f, indent=2)
    print(f'Wrote baseline_check.json', flush=True)


if __name__ == '__main__':
    main()

"""
Complete, self-contained analysis pipeline for PC-006489 (v3 — post-review revision):
  "Effect of residual stellar and non-quasar contaminants on the CatWISE2020
   dipole amplitude and significance"

Key methodological revisions addressing review points:
  1. Revised galaxy contaminant selection with measured purity against BOTH
     SDSS QSOs and SDSS GALAXY(AGN/BROADLINE) hosts:
     - Excludes Gaia QSO candidates (`in_qso_candidates == 1`), eliminating the
       61% (S82) / ~64% (full-sky) overlap that was 85.3% QSOs (92.2% QSO+AGN).
     - Evaluates three purity-calibrated galaxy selections (all with uncensored
       per-pixel [1.5", 3.0"] chance-alignment annulus subtraction at r=0.6"):
         (a) `ggal_noqso`: `~ast5 & ((p_gal>=0.5) | in_gal==1) & in_qso==0`
         (b) `ggal_noqso_pgal05`: `~ast5 & in_gal==1 & in_qso==0 & p_gal>=0.5`
         (c) `cf_puregal_05`: pure-morphology coordinate-free HGBT (NO in_gal,
             NO in_qso, NO DSC priors, NO sky coords) trained strictly on
             non-AGN galaxies (`GALAXY` excl. `AGN/BROADLINE`).
     - Accounts quantitatively for residual QSO+AGN impurity via BOTH:
         * purity-weighted abundance / galaxy floor (`pi * N_net`) and subtraction,
         * two-component impurity-debiased galaxy map & dipole vector using the
           morphology-matched QSO-overlap proxy (`in_gal & in_qso`), propagating
           Beta/Jeffreys purity uncertainty and template dipole covariances.
     - Retains the old `ggal_old` selection ONLY as a named ablation, and
       explicitly verifies via 50 random binomial subsets of `counts_raw` that
       template regression against `counts_raw` yields `alpha ~ 1.20` even for
       pure random subsets (confirming `alpha ~ 1` is NOT a purity test).
     - Excludes overlap with BOTH `ast5` and `ggal_noqso` from `local_2mrs_5as`.
  2. Well-defined marginalized tail probabilities under stated hierarchical
     contamination models `H0 x pi(theta)` (retiring the ad-hoc `extra_C_D`
     covariance-inflation approximation):
     - Adopted headline: exact prior-predictive marginalized cleaned-amplitude
       probability `p_marg = E_theta[ P_{H0}(|D_q| >= |D_clean(theta)| | theta) ]`
       (with exact N_q = (1 - f_tot) N_tot shot-noise scaling, exact 2D grid +
       IS tail, direct joint MC cross-check, and conditional [16-84%]/[5-95%]
       ranges).
     - Complementary exact forward-generative uncleaned-amplitude probability
       `p_fwd = P_{H0,pi}(|(1 - f_tot) D_q + D_cont| >= |D_obs|)` and exact
       3D-vector Mahalanobis chi^2_3 probability `p_vec` reported alongside.

Outputs (written into script directory by default, e.g. `submission/`):
  - analysis_results.json
  - catwise_derived_maps_nside64.npz
  - summary_tables.csv
"""
import os, sys, glob, gzip, json, re, time
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score, precision_score, recall_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from healpix_utils import (
    dir2vec, vec2dir, equatorial_to_galactic, galactic_to_ecliptic,
    ang2pix_ring, pix2ang_ring, pix2vec_ring, nside2npix, ud_grade_ring,
    fit_dipole_lstsq, CMB_LON_DEG, CMB_LAT_DEG, CMB_BETA,
)
from bashir_sims import (
    compute_catwise_cl, estimate_cutsky_pseudo_cl,
    build_estimator_harmonic_cov, sample_dipole_pvalues, kinematic_dipole_vec,
    marginalized_contamination_pvalues, p_to_sigma,
)
from analyze_dipole import ecliptic_linear_weight, ang_angle_deg, angular_sep_deg, load_gaia_nearest

R_MATCH_FID = 0.6
R_BG_IN = 1.5
R_BG_OUT = 3.0
R_BG_ALT_IN = 2.0
R_GRID = (0.4, 0.5, 0.6, 0.75, 1.0, 1.5, 2.0, 3.0)
SNR_GRID = (3.0, 4.0, 5.0, 7.0, 10.0)
SEP_EDGES = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0])
COLOR_BINS = [
    ('0.8-0.9', 0.8, 0.9), ('0.9-1.0', 0.9, 1.0), ('1.0-1.1', 1.0, 1.1),
    ('1.1-1.2', 1.1, 1.2), ('1.2-1.3', 1.2, 1.3), ('1.3-1.4', 1.3, 1.4),
    ('>=1.4', 1.4, 99.0), ('0.8-1.1', 0.8, 1.1), ('1.1-1.4', 1.1, 1.4), ('>=1.1', 1.1, 99.0),
]
GLAT_BINS = [(30, 35), (35, 45), (45, 55), (55, 70), (70, 90)]


def annulus_scale(r_arcsec, r_in=R_BG_IN, r_out=R_BG_OUT):
    """Exact solid-angle ratio Omega(0..r) / Omega(r_in..r_out)."""
    om_ap = 1.0 - np.cos(np.deg2rad(r_arcsec / 3600.0))
    om_bg = np.cos(np.deg2rad(r_in / 3600.0)) - np.cos(np.deg2rad(r_out / 3600.0))
    return float(om_ap / om_bg)


def wilson_ci(k, n, z=1.0):
    """Wilson score interval for binomial proportion k/n (z=1.0 -> ~68% CI)."""
    if n <= 0:
        return (float('nan'), float('nan'), float('nan'), float('nan'))
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z / denom) * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)
    se = float(np.sqrt(p * (1.0 - p) / n))
    return float(p), se, float(max(0.0, center - half)), float(min(1.0, center + half))


def read_fits_table(path):
    with open(path, 'rb') as f:
        while True:
            h = f.read(2880)
            cs = [h[i:i+80].decode('ascii', 'replace') for i in range(0, 2880, 80)]
            if any(c.startswith('END') and c[3:4] in (' ', '') for c in cs):
                break
        cards = []
        while True:
            h = f.read(2880)
            cs = [h[i:i+80].decode('ascii', 'replace') for i in range(0, 2880, 80)]
            cards.extend(cs)
            if any(c.startswith('END') and c[3:4] in (' ', '') for c in cs):
                break
        meta = {}
        for c in cards:
            if '=' in c[:10]:
                meta[c[:8].strip()] = c[10:].split('/')[0].strip().strip("'").strip()
        naxis1 = int(meta['NAXIS1'])
        naxis2 = int(meta['NAXIS2'])
        tfields = int(meta['TFIELDS'])
        fmt = {
            'E': ('>f4', 4), 'D': ('>f8', 8), 'J': ('>i4', 4), 'I': ('>i2', 2),
            'K': ('>i8', 8), 'B': ('u1', 1), 'L': ('u1', 1), 'A': ('S1', 1),
        }
        names, dts, offs = [], [], []
        cur = 0
        for i in range(1, tfields + 1):
            m = re.match(r'(\d*)([A-Z])', meta[f'TFORM{i}'])
            cnt = int(m.group(1)) if m.group(1) else 1
            code = m.group(2)
            dt, sz = fmt[code]
            names.append(meta.get(f'TTYPE{i}', f'C{i}'))
            dts.append(np.dtype(f'S{cnt}') if code == 'A' else (np.dtype((dt, (cnt,))) if cnt > 1 else np.dtype(dt)))
            offs.append(cur)
            cur += cnt * sz
        raw = f.read(naxis1 * naxis2)
    return np.frombuffer(
        raw, dtype=np.dtype({'names': names, 'formats': dts, 'offsets': offs, 'itemsize': naxis1}), count=naxis2
    )


def build_secrest_mask(nside, mk_tbl, galcut=30.0, pad_factor=0.5):
    npix = nside2npix(nside)
    pl, pb = pix2ang_ring(nside)
    pvec = dir2vec(pl, pb)
    pix_rad = np.sqrt(4.0 * np.pi / npix) * 180.0 / np.pi
    mask = (np.abs(pb) >= galcut).astype(np.float64)
    ml, mb = equatorial_to_galactic(mk_tbl['ra'], mk_tbl['dec'])
    mvec = dir2vec(ml, mb)
    for i in range(len(mk_tbl)):
        r = mk_tbl['radius'][i] + pad_factor * pix_rad
        mask[(pvec @ mvec[i]) >= np.cos(np.deg2rad(r))] = 0.0
    return mask


def ensure_prepared_caches(data_dir):
    """Build cw_s21_masked.npz and cw_s21_b20_lite.npz from raw FITS if absent."""
    p_m = os.path.join(data_dir, 'cw_s21_masked.npz')
    p_b20 = os.path.join(data_dir, 'cw_s21_b20_lite.npz')
    if os.path.exists(p_m) and os.path.exists(p_b20):
        return
    tbl = read_fits_table(os.path.join(data_dir, 'catwise_agns.fits'))
    mk_tbl = read_fits_table(os.path.join(data_dir, 'exclude_master_revised.fits'))
    mask64 = build_secrest_mask(64, mk_tbl, galcut=30.0, pad_factor=0.5)
    sel32 = (
        (tbl['w1'] > np.float32(9.0)) & (tbl['w1'] < np.float32(16.4)) &
        (tbl['w12'] >= np.float32(0.8)) & (tbl['w1cov'] >= np.float32(80.0))
    )
    p64_all = ang2pix_ring(64, tbl['l'][sel32].astype(np.float64), tbl['b'][sel32].astype(np.float64))
    in_m = mask64[p64_all] > 0
    idx_m = np.where(sel32)[0][in_m]
    if not os.path.exists(p_m):
        np.savez(
            p_m,
            cw_idx=np.arange(len(idx_m), dtype=np.int64),
            ra=tbl['ra'][idx_m].astype(np.float64), dec=tbl['dec'][idx_m].astype(np.float64),
            l=tbl['l'][idx_m].astype(np.float64), b=tbl['b'][idx_m].astype(np.float64),
            elon=tbl['elon'][idx_m].astype(np.float64), elat=tbl['elat'][idx_m].astype(np.float64),
            w1=tbl['w1'][idx_m].astype(np.float64), w12=tbl['w12'][idx_m].astype(np.float64),
            ebv=tbl['ebv'][idx_m].astype(np.float64), alpha=tbl['alpha'][idx_m].astype(np.float64),
            mask64=mask64.astype(np.uint8),
        )
    if not os.path.exists(p_b20):
        mk_b20 = build_secrest_mask(64, mk_tbl, galcut=20.0, pad_factor=0.5)
        sel_b20 = sel32 & (np.abs(tbl['b']) >= np.float32(20.0))
        p_b = ang2pix_ring(64, tbl['l'][sel_b20].astype(np.float64), tbl['b'][sel_b20].astype(np.float64))
        idx_b20 = np.where(sel_b20)[0][mk_b20[p_b] > 0]
        np.savez(
            p_b20,
            l=tbl['l'][idx_b20].astype(np.float64), b=tbl['b'][idx_b20].astype(np.float64),
            elon=tbl['elon'][idx_b20].astype(np.float64), elat=tbl['elat'][idx_b20].astype(np.float64),
        )


def compute_astrom_snr_arrays(plx, plx_e, pm, pmra, pmra_e, pmdec, pmdec_e):
    plx = np.asarray(plx, dtype=np.float64)
    plx_e = np.asarray(plx_e, dtype=np.float64)
    plx_snr = np.where(np.isfinite(plx) & np.isfinite(plx_e) & (plx_e > 0), plx / plx_e, 0.0)
    pm = np.asarray(pm, dtype=np.float64)
    pmra = np.asarray(pmra, dtype=np.float64)
    pmra_e = np.asarray(pmra_e, dtype=np.float64)
    pmdec = np.asarray(pmdec, dtype=np.float64)
    pmdec_e = np.asarray(pmdec_e, dtype=np.float64)
    pm_e = np.where(
        np.isfinite(pm) & (pm > 0) & np.isfinite(pmra_e) & np.isfinite(pmdec_e),
        np.sqrt((pmra * pmra_e) ** 2 + (pmdec * pmdec_e) ** 2) / np.maximum(pm, 1e-12),
        np.nan,
    )
    pm_snr = np.where(np.isfinite(pm / pm_e), pm / pm_e, 0.0)
    return plx_snr, pm_snr


def build_pure_morph_features(G, bprp, bpg, grp, bprp_ex, w1, w12, pm, pm_snr, plx_snr,
                              ruwe, aen, aen_sig, ipd_amp, ipd_mp, sep):
    """
    Pure photometric + morphological + astrometric feature matrix.
    Excludes ALL sky coordinates, ALL Gaia DSC priors, and in_galaxy/in_qso flags.
    """
    return np.column_stack([
        G, bprp, bpg, grp, bprp_ex, G - w1, w1, w12,
        pm, pm_snr, plx_snr, ruwe, aen, aen_sig, ipd_amp, ipd_mp, sep,
    ])


def scan_gaia_chunks_uncensored(gaia_dir, cw_ra, cw_dec, cw_glat, cw_w1, cw_w12, pix64,
                                has_inner_06, clf_puregal=None, clf_allgal=None,
                                pix32=None, pix128=None):
    """
    Single uncensored pass over ALL rows of gaia_chunk_*.csv.gz (zero nearest-
    neighbor censoring!). Tracks revised purity-calibrated galaxy selections
    (`ggal_noqso`, `ggal_noqso_pgal05`, `ggal_overlap_qso`, `cf_puregal_05/07/soft`,
    `cf_allgal_05`) plus legacy `ggal_old` and `dsc08` ablations.
    """
    files = sorted(glob.glob(os.path.join(gaia_dir, 'gaia_chunk_*.csv.gz')))
    npix64 = nside2npix(64)
    n_sep = len(SEP_EDGES) - 1
    n_cb = len(COLOR_BINS)
    n_gb = len(GLAT_BINS)

    sep_keys = ('all', 'ast5', 'ast3', 'ggal_noqso', 'ggal_noqso_pgal05', 'ggal_overlap_qso',
                'ggal_old', 'gqso', 'dsc08', 'cf_pg05')
    sep_hist = {k: np.zeros(n_sep, dtype=np.int64) for k in sep_keys}
    shad_in = {k: 0 for k in ('all', 'ast5', 'ggal_noqso', 'ggal_old', 'gqso', 'dsc08')}
    shad_no = {k: 0 for k in ('all', 'ast5', 'ggal_noqso', 'ggal_old', 'gqso', 'dsc08')}

    keys_fid = (
        'all', 'ast5', 'ast3', 'ggal_noqso', 'ggal_noqso_pgal05', 'ggal_overlap_qso',
        'ggal_old', 'gqso', 'dsc08', 'cf_pg05', 'cf_pg07', 'cf_pg_soft',
        'cf_allgal05', 'cf_allgal_soft',
    )
    maps_in06 = {k: np.zeros(npix64, dtype=np.float64) for k in keys_fid}
    maps_bg15 = {k: np.zeros(npix64, dtype=np.float64) for k in keys_fid}
    maps_bg20 = {k: np.zeros(npix64, dtype=np.float64) for k in ('all', 'ast5', 'ggal_noqso', 'ggal_old', 'dsc08')}

    maps_ast5_r = {r: np.zeros(npix64, dtype=np.float64) for r in R_GRID}
    maps_ggal_noqso_r = {r: np.zeros(npix64, dtype=np.float64) for r in R_GRID}
    maps_ggal_old_r = {r: np.zeros(npix64, dtype=np.float64) for r in R_GRID}
    maps_dsc08_r = {r: np.zeros(npix64, dtype=np.float64) for r in R_GRID}

    maps_ast_snr_in = {s: np.zeros(npix64, dtype=np.float64) for s in SNR_GRID}
    maps_ast_snr_bg = {s: np.zeros(npix64, dtype=np.float64) for s in SNR_GRID}

    broad_bins = [('0.8-1.1', 0.8, 1.1), ('1.1-1.4', 1.1, 1.4), ('>=1.4', 1.4, 99.0)]
    maps_cb_ast5_in = {b[0]: np.zeros(npix64, dtype=np.float64) for b in broad_bins}
    maps_cb_ast5_bg = {b[0]: np.zeros(npix64, dtype=np.float64) for b in broad_bins}
    maps_cb_ggal_in = {b[0]: np.zeros(npix64, dtype=np.float64) for b in broad_bins}
    maps_cb_ggal_bg = {b[0]: np.zeros(npix64, dtype=np.float64) for b in broad_bins}

    prof_keys = ('all', 'ast5', 'ggal_noqso', 'ggal_noqso_pgal05', 'ggal_overlap_qso', 'ggal_old', 'dsc08', 'cf_pg05')
    cb_in = {k: np.zeros(n_cb, dtype=np.int64) for k in prof_keys}
    cb_bg = {k: np.zeros(n_cb, dtype=np.int64) for k in prof_keys}
    gb_in = {k: np.zeros(n_gb, dtype=np.int64) for k in prof_keys}
    gb_bg = {k: np.zeros(n_gb, dtype=np.int64) for k in prof_keys}

    pm_dts = (-0.6, -0.4, -1.0)
    pm_cross = {str(dt): {'all_in': 0, 'all_out': 0, 'ast5_in': 0, 'ast5_out': 0} for dt in pm_dts}
    m_ast5_prop06_in = np.zeros(npix64, dtype=np.float64)
    m_ast5_prop06_bg = np.zeros(npix64, dtype=np.float64)
    n_high_pm_rows = 0

    m32_ast5_in = np.zeros(nside2npix(32), dtype=np.float64) if pix32 is not None else None
    m32_ast5_bg = np.zeros(nside2npix(32), dtype=np.float64) if pix32 is not None else None
    m32_ggal_in = np.zeros(nside2npix(32), dtype=np.float64) if pix32 is not None else None
    m32_ggal_bg = np.zeros(nside2npix(32), dtype=np.float64) if pix32 is not None else None
    m128_ast5_in = np.zeros(nside2npix(128), dtype=np.float64) if pix128 is not None else None
    m128_ast5_bg = np.zeros(nside2npix(128), dtype=np.float64) if pix128 is not None else None
    m128_ggal_in = np.zeros(nside2npix(128), dtype=np.float64) if pix128 is not None else None
    m128_ggal_bg = np.zeros(nside2npix(128), dtype=np.float64) if pix128 is not None else None

    total_rows = 0
    for fn in files:
        with gzip.open(fn, 'rt') as f:
            df = pd.read_csv(f)
        if len(df) == 0:
            continue
        idx = df['cw_idx'].values.astype(np.int64)
        gra = df['gra'].values.astype(np.float64)
        gdec = df['gdec'].values.astype(np.float64)
        sep = angular_sep_deg(cw_ra[idx], cw_dec[idx], gra, gdec) * 3600.0
        keep = sep <= 3.0
        if not np.any(keep):
            continue
        df = df.iloc[keep]
        idx = idx[keep]
        gra = gra[keep]
        gdec = gdec[keep]
        sep = sep[keep]
        total_rows += len(sep)

        p = pix64[idx]
        plx_snr, pm_snr = compute_astrom_snr_arrays(
            df['parallax'], df['parallax_error'], df['pm'],
            df['pmra'], df['pmra_error'], df['pmdec'], df['pmdec_error']
        )
        max_snr = np.maximum(plx_snr, pm_snr)
        p_star = pd.to_numeric(df['classprob_dsc_combmod_star'], errors='coerce').values
        p_gal = pd.to_numeric(df['classprob_dsc_combmod_galaxy'], errors='coerce').values
        in_gal = pd.to_numeric(df['in_galaxy_candidates'], errors='coerce').fillna(0).values.astype(np.int8)
        in_qso = pd.to_numeric(df['in_qso_candidates'], errors='coerce').fillna(0).values.astype(np.int8)

        ast5 = max_snr >= 5.0
        ast3 = max_snr >= 3.0
        ggal_old = (~ast5) & ((np.isfinite(p_gal) & (p_gal >= 0.5)) | (in_gal == 1))
        ggal_noqso = ggal_old & (in_qso == 0)
        ggal_noqso_pgal05 = (~ast5) & (in_gal == 1) & (in_qso == 0) & np.isfinite(p_gal) & (p_gal >= 0.5)
        ggal_overlap_qso = ggal_old & (in_qso == 1)
        gqso = (~ast5) & (in_qso == 1)
        dsc08 = np.isfinite(p_star) & (p_star >= 0.8)

        if clf_puregal is not None or clf_allgal is not None:
            feat = build_pure_morph_features(
                pd.to_numeric(df['phot_g_mean_mag'], errors='coerce').values,
                pd.to_numeric(df['bp_rp'], errors='coerce').values,
                pd.to_numeric(df['bp_g'], errors='coerce').values if 'bp_g' in df.columns else np.full(len(sep), np.nan),
                pd.to_numeric(df['g_rp'], errors='coerce').values if 'g_rp' in df.columns else np.full(len(sep), np.nan),
                pd.to_numeric(df['phot_bp_rp_excess_factor'], errors='coerce').values if 'phot_bp_rp_excess_factor' in df.columns else np.full(len(sep), np.nan),
                cw_w1[idx], cw_w12[idx],
                pd.to_numeric(df['pm'], errors='coerce').values, pm_snr, plx_snr,
                pd.to_numeric(df['ruwe'], errors='coerce').values,
                pd.to_numeric(df['astrometric_excess_noise'], errors='coerce').values if 'astrometric_excess_noise' in df.columns else np.full(len(sep), np.nan),
                pd.to_numeric(df['astrometric_excess_noise_sig'], errors='coerce').values if 'astrometric_excess_noise_sig' in df.columns else np.full(len(sep), np.nan),
                pd.to_numeric(df['ipd_gof_harmonic_amplitude'], errors='coerce').values if 'ipd_gof_harmonic_amplitude' in df.columns else np.full(len(sep), np.nan),
                pd.to_numeric(df['ipd_frac_multi_peak'], errors='coerce').values if 'ipd_frac_multi_peak' in df.columns else np.full(len(sep), np.nan),
                sep,
            )
            p_pg = clf_puregal.predict_proba(feat)[:, 1] if clf_puregal is not None else np.zeros(len(sep))
            p_pg = np.where(ast5, 0.0, p_pg)
            cf_pg05 = p_pg >= 0.5
            cf_pg07 = p_pg >= 0.7
            p_ag = clf_allgal.predict_proba(feat)[:, 1] if clf_allgal is not None else np.zeros(len(sep))
            p_ag = np.where(ast5, 0.0, p_ag)
            cf_ag05 = p_ag >= 0.5
        else:
            p_pg = np.zeros(len(sep)); cf_pg05 = np.zeros(len(sep), dtype=bool); cf_pg07 = np.zeros(len(sep), dtype=bool)
            p_ag = np.zeros(len(sep)); cf_ag05 = np.zeros(len(sep), dtype=bool)

        flag_map = {
            'ast5': ast5, 'ast3': ast3,
            'ggal_noqso': ggal_noqso, 'ggal_noqso_pgal05': ggal_noqso_pgal05,
            'ggal_overlap_qso': ggal_overlap_qso, 'ggal_old': ggal_old,
            'gqso': gqso, 'dsc08': dsc08,
            'cf_pg05': cf_pg05, 'cf_pg07': cf_pg07, 'cf_allgal05': cf_ag05,
        }

        sep_hist['all'] += np.histogram(sep, bins=SEP_EDGES)[0]
        for k in sep_keys:
            if k == 'all':
                continue
            flg = flag_map[k]
            if np.any(flg):
                sep_hist[k] += np.histogram(sep[flg], bins=SEP_EDGES)[0]

        in06 = sep <= R_MATCH_FID
        bg15 = (sep > R_BG_IN) & (sep <= R_BG_OUT)
        bg20 = (sep > R_BG_ALT_IN) & (sep <= R_BG_OUT)

        hi = has_inner_06[idx]
        bg_hi = bg15 & hi
        bg_no = bg15 & (~hi)
        shad_in['all'] += int(np.sum(bg_hi))
        shad_no['all'] += int(np.sum(bg_no))
        for k in ('ast5', 'ggal_noqso', 'ggal_old', 'gqso', 'dsc08'):
            flg = flag_map[k]
            shad_in[k] += int(np.sum(bg_hi & flg))
            shad_no[k] += int(np.sum(bg_no & flg))

        np.add.at(maps_in06['all'], p[in06], 1.0)
        np.add.at(maps_bg15['all'], p[bg15], 1.0)
        np.add.at(maps_bg20['all'], p[bg20], 1.0)
        for k, flg in flag_map.items():
            m_i = in06 & flg
            m_b = bg15 & flg
            if np.any(m_i):
                np.add.at(maps_in06[k], p[m_i], 1.0)
            if np.any(m_b):
                np.add.at(maps_bg15[k], p[m_b], 1.0)
        np.add.at(maps_in06['cf_pg_soft'], p[in06], p_pg[in06])
        np.add.at(maps_bg15['cf_pg_soft'], p[bg15], p_pg[bg15])
        np.add.at(maps_in06['cf_allgal_soft'], p[in06], p_ag[in06])
        np.add.at(maps_bg15['cf_allgal_soft'], p[bg15], p_ag[bg15])
        for k in ('ast5', 'ggal_noqso', 'ggal_old', 'dsc08'):
            mb2 = bg20 & flag_map[k]
            if np.any(mb2):
                np.add.at(maps_bg20[k], p[mb2], 1.0)

        if pix32 is not None:
            p32 = pix32[idx]
            np.add.at(m32_ast5_in, p32[in06 & ast5], 1.0)
            np.add.at(m32_ast5_bg, p32[bg15 & ast5], 1.0)
            np.add.at(m32_ggal_in, p32[in06 & ggal_noqso], 1.0)
            np.add.at(m32_ggal_bg, p32[bg15 & ggal_noqso], 1.0)
        if pix128 is not None:
            p128 = pix128[idx]
            np.add.at(m128_ast5_in, p128[in06 & ast5], 1.0)
            np.add.at(m128_ast5_bg, p128[bg15 & ast5], 1.0)
            np.add.at(m128_ggal_in, p128[in06 & ggal_noqso], 1.0)
            np.add.at(m128_ggal_bg, p128[bg15 & ggal_noqso], 1.0)

        for r in R_GRID:
            mr = sep <= r
            if np.any(mr & ast5):
                np.add.at(maps_ast5_r[r], p[mr & ast5], 1.0)
            if np.any(mr & ggal_noqso):
                np.add.at(maps_ggal_noqso_r[r], p[mr & ggal_noqso], 1.0)
            if np.any(mr & ggal_old):
                np.add.at(maps_ggal_old_r[r], p[mr & ggal_old], 1.0)
            if np.any(mr & dsc08):
                np.add.at(maps_dsc08_r[r], p[mr & dsc08], 1.0)

        for s in SNR_GRID:
            fs = max_snr >= s
            if np.any(in06 & fs):
                np.add.at(maps_ast_snr_in[s], p[in06 & fs], 1.0)
            if np.any(bg15 & fs):
                np.add.at(maps_ast_snr_bg[s], p[bg15 & fs], 1.0)

        w12_r = cw_w12[idx]
        ab_r = np.abs(cw_glat[idx])
        for j, (bname, clo, chi) in enumerate(COLOR_BINS):
            sb = (w12_r >= clo) & (w12_r < chi)
            si, sbg = sb & in06, sb & bg15
            cb_in['all'][j] += int(np.sum(si))
            cb_bg['all'][j] += int(np.sum(sbg))
            for k in prof_keys:
                if k == 'all':
                    continue
                flg = flag_map[k]
                cb_in[k][j] += int(np.sum(si & flg))
                cb_bg[k][j] += int(np.sum(sbg & flg))
            if bname in maps_cb_ast5_in:
                if np.any(si & ast5): np.add.at(maps_cb_ast5_in[bname], p[si & ast5], 1.0)
                if np.any(sbg & ast5): np.add.at(maps_cb_ast5_bg[bname], p[sbg & ast5], 1.0)
                if np.any(si & ggal_noqso): np.add.at(maps_cb_ggal_in[bname], p[si & ggal_noqso], 1.0)
                if np.any(sbg & ggal_noqso): np.add.at(maps_cb_ggal_bg[bname], p[sbg & ggal_noqso], 1.0)
        for j, (blo, bhi) in enumerate(GLAT_BINS):
            sb = (ab_r >= blo) & (ab_r < bhi)
            si, sbg = sb & in06, sb & bg15
            gb_in['all'][j] += int(np.sum(si))
            gb_bg['all'][j] += int(np.sum(sbg))
            for k in prof_keys:
                if k == 'all':
                    continue
                flg = flag_map[k]
                gb_in[k][j] += int(np.sum(si & flg))
                gb_bg[k][j] += int(np.sum(sbg & flg))

        pmra = pd.to_numeric(df['pmra'], errors='coerce').values
        pmdec = pd.to_numeric(df['pmdec'], errors='coerce').values
        fin_pm = np.isfinite(pmra) & np.isfinite(pmdec)
        n_high_pm_rows += int(np.sum(fin_pm & (np.hypot(pmra, pmdec) > 100.0)))
        cosd = np.maximum(np.cos(np.deg2rad(gdec)), 1e-6)
        for dt in pm_dts:
            gra_p = np.where(fin_pm, gra + (pmra * dt) / (3.6e6 * cosd), gra)
            gdec_p = np.where(fin_pm, np.clip(gdec + (pmdec * dt) / 3.6e6, -90.0, 90.0), gdec)
            sep_p = angular_sep_deg(cw_ra[idx], cw_dec[idx], gra_p, gdec_p) * 3600.0
            in_p = sep_p <= R_MATCH_FID
            cin = (~in06) & in_p
            cout = in06 & (~in_p)
            d = pm_cross[str(dt)]
            d['all_in'] += int(np.sum(cin))
            d['all_out'] += int(np.sum(cout))
            d['ast5_in'] += int(np.sum(cin & ast5))
            d['ast5_out'] += int(np.sum(cout & ast5))
            if dt == -0.6:
                bg_p = (sep_p > R_BG_IN) & (sep_p <= R_BG_OUT)
                if np.any(in_p & ast5): np.add.at(m_ast5_prop06_in, p[in_p & ast5], 1.0)
                if np.any(bg_p & ast5): np.add.at(m_ast5_prop06_bg, p[bg_p & ast5], 1.0)

    return {
        'total_rows_3as': total_rows,
        'sep_hist': {k: v.tolist() for k, v in sep_hist.items()},
        'shad_in': shad_in, 'shad_no': shad_no,
        'maps_in06': maps_in06, 'maps_bg15': maps_bg15, 'maps_bg20': maps_bg20,
        'maps_ast5_r': maps_ast5_r, 'maps_ggal_noqso_r': maps_ggal_noqso_r,
        'maps_ggal_old_r': maps_ggal_old_r, 'maps_dsc08_r': maps_dsc08_r,
        'maps_ast_snr_in': maps_ast_snr_in, 'maps_ast_snr_bg': maps_ast_snr_bg,
        'maps_cb_ast5_in': maps_cb_ast5_in, 'maps_cb_ast5_bg': maps_cb_ast5_bg,
        'maps_cb_ggal_in': maps_cb_ggal_in, 'maps_cb_ggal_bg': maps_cb_ggal_bg,
        'cb_in': cb_in, 'cb_bg': cb_bg, 'gb_in': gb_in, 'gb_bg': gb_bg,
        'pm_cross': pm_cross, 'n_high_pm_gt100mas_yr': n_high_pm_rows,
        'm_ast5_prop06_in': m_ast5_prop06_in, 'm_ast5_prop06_bg': m_ast5_prop06_bg,
        'm32': (m32_ast5_in, m32_ast5_bg, m32_ggal_in, m32_ggal_bg),
        'm128': (m128_ast5_in, m128_ast5_bg, m128_ggal_in, m128_ggal_bg),
    }


def summarize_fit(r):
    return {
        'N0': float(r['N0']),
        'D_amp': float(r['D_amp']),
        'sigma_D_amp': float(r['sigma_D_amp']),
        'D_vec': [float(x) for x in r['D_vec']],
        'D_lon': float(r['D_lon']),
        'D_lat': float(r['D_lat']),
        'sep_CMB_deg': ang_angle_deg(r['D_lon'], r['D_lat'], CMB_LON_DEG, CMB_LAT_DEG),
        'cond': float(r['cond']),
        'chi2_dof_poisson': float(r['chi2_dof_poisson']),
        'npix_good': int(r['npix_good']),
        'template_coeffs': {k: float(v) for k, v in zip(r['names'], r['theta']) if k not in ('N0', 'Dx', 'Dy', 'Dz')},
        'template_errs': {k: float(np.sqrt(max(r['cov'][i, i], 0.0))) for i, k in enumerate(r['names']) if k not in ('N0', 'Dx', 'Dy', 'Dz')},
    }


def precompute_harmonic_cov_basis(nside, mask, cl_dict, lmax_proj=128):
    """Precompute linear covariance basis matrices once for fast exact S0-S5 evaluation."""
    lmax = 3 * nside - 1
    cl_one = np.ones(lmax + 1, dtype=np.float64)
    cl_one[0] = 0.0
    C_sn_unit, _, _, cond = build_estimator_harmonic_cov(nside, mask, cl_one, lmax_proj=min(lmax_proj, lmax))
    cl_zero = np.zeros(lmax + 1, dtype=np.float64)
    C_l1_unit, _, _, _ = build_estimator_harmonic_cov(nside, mask, cl_zero, cl_clus_dipole=1.0, lmax_proj=min(lmax_proj, lmax))
    C_clus_l2p = {}
    for cl_name, cl_clus in cl_dict.items():
        cl_eff = np.zeros(lmax + 1, dtype=np.float64)
        m = min(len(cl_clus), lmax + 1)
        cl_eff[2:m] = cl_clus[2:m]
        C_c, _, _, _ = build_estimator_harmonic_cov(nside, mask, cl_eff, lmax_proj=min(lmax_proj, lmax))
        C_clus_l2p[cl_name] = C_c
    return {'C_sn_unit': C_sn_unit, 'C_l1_unit': C_l1_unit, 'C_clus_l2p': C_clus_l2p, 'cond': cond}


def compute_all_scenarios(D_obs, D_kin_vec, nside, mask, n_tot, cl_dict,
                          cov_basis=None, D_clus_rms=0.81e-3, D_clus_2sig=1.48e-3,
                          n_sims=2_000_000, weights=None, templates=None,
                          fit_lmax=1, seed=42):
    fsky = float(np.mean(mask > 0))
    nbar = n_tot / (4.0 * np.pi * fsky)
    cl_sn = 1.0 / nbar
    lmax = 3 * nside - 1
    out = {'fsky': fsky, 'n_tot': float(n_tot), 'nbar_sr': nbar, 'C_SN': cl_sn}

    use_basis = (cov_basis is not None and weights is None and templates is None and fit_lmax == 1)
    if use_basis:
        C_s0 = cl_sn * cov_basis['C_sn_unit']
        cond = cov_basis['cond']
    else:
        cl_s0 = np.full(lmax + 1, cl_sn); cl_s0[0] = 0.0
        C_s0, _, _, cond = build_estimator_harmonic_cov(
            nside, mask, cl_s0, lmax_proj=min(128, lmax),
            weights=weights, templates=templates, fit_lmax=fit_lmax
        )
    out['cond'] = cond
    out['S0'] = sample_dipole_pvalues(D_obs, D_kin_vec, C_s0, n_sims=n_sims, seed=seed)
    out['S0']['diag_std'] = np.sqrt(np.diag(C_s0)).tolist()

    c1_clus = (4.0 * np.pi / 9.0) * (D_clus_rms ** 2)
    c1_clus_2sig = (4.0 * np.pi / 9.0) * (D_clus_2sig ** 2)

    for cl_name, cl_clus in cl_dict.items():
        if use_basis:
            C_c = cov_basis['C_clus_l2p'][cl_name]
            C_s1 = C_c + C_s0
            C_s2 = C_s1 + c1_clus * cov_basis['C_l1_unit']
            C_s4 = C_s1 + c1_clus_2sig * cov_basis['C_l1_unit']
        else:
            cl_eff = np.zeros(lmax + 1)
            m = min(len(cl_clus), lmax + 1)
            cl_eff[2:m] = cl_clus[2:m]
            cl_tot_s1 = cl_eff + cl_sn
            cl_tot_s1[0] = 0.0; cl_tot_s1[1] = cl_sn
            C_s1, _, _, _ = build_estimator_harmonic_cov(
                nside, mask, cl_tot_s1, lmax_proj=min(128, lmax),
                weights=weights, templates=templates, fit_lmax=fit_lmax
            )
            C_s2, _, _, _ = build_estimator_harmonic_cov(
                nside, mask, cl_tot_s1, cl_clus_dipole=c1_clus,
                lmax_proj=min(128, lmax), weights=weights, templates=templates, fit_lmax=fit_lmax
            )
            C_s4, _, _, _ = build_estimator_harmonic_cov(
                nside, mask, cl_tot_s1, cl_clus_dipole=c1_clus_2sig,
                lmax_proj=min(128, lmax), weights=weights, templates=templates, fit_lmax=fit_lmax
            )
        out[cl_name] = {
            'S1': sample_dipole_pvalues(D_obs, D_kin_vec, C_s1, n_sims=n_sims, seed=seed + 1),
            'S2': sample_dipole_pvalues(D_obs, D_kin_vec, C_s2, n_sims=n_sims, seed=seed + 2),
            'S3': sample_dipole_pvalues(D_obs, D_kin_vec, C_s1, n_sims=n_sims, seed=seed + 3, aligned_D_clus=D_clus_rms),
            'S4': sample_dipole_pvalues(D_obs, D_kin_vec, C_s4, n_sims=n_sims, seed=seed + 4),
            'S5': sample_dipole_pvalues(D_obs, D_kin_vec, C_s1, n_sims=n_sims, seed=seed + 5, aligned_D_clus=D_clus_2sig),
        }
        out[cl_name]['S1']['diag_std'] = np.sqrt(np.diag(C_s1)).tolist()
        out[cl_name]['S2']['diag_std'] = np.sqrt(np.diag(C_s2)).tolist()
    return out


def solve_f_req(D_base_vec, D_c_vec, D_target=7.21e-3):
    fs = np.linspace(0.0, 0.95, 95001)
    d = (D_base_vec[None, :] - fs[:, None] * D_c_vec[None, :]) / (1.0 - fs)[:, None]
    amp = np.linalg.norm(d, axis=1)
    imin = int(np.argmin(amp))
    below = np.where(amp <= D_target)[0]
    f_req = float(fs[below[0]]) if len(below) > 0 else None
    return f_req, float(amp[imin]), float(fs[imin])


def main():
    t_start = time.time()
    data_dir = os.environ.get('CW_DATA_DIR', '.tmp/PC-006489/data')
    out_dir = os.environ.get('CW_OUT_DIR', os.path.dirname(os.path.abspath(__file__)))
    os.makedirs(out_dir, exist_ok=True)
    ensure_prepared_caches(data_dir)

    # 1. Load Secrest+21/22 CatWISE2020 masked sample
    cw = np.load(os.path.join(data_dir, 'cw_s21_masked.npz'))
    ra, dec = cw['ra'], cw['dec']
    glon, glat = cw['l'], cw['b']
    elon, elat = cw['elon'], cw['elat']
    w1, w12, ebv, alpha = cw['w1'], cw['w12'], cw['ebv'], cw['alpha']
    mask64 = cw['mask64'].astype(np.float64)
    good64 = mask64 > 0
    npix64 = nside2npix(64)
    pix64 = ang2pix_ring(64, glon, glat)
    pix32 = ang2pix_ring(32, glon, glat)
    pix128 = ang2pix_ring(128, glon, glat)
    fsky64 = float(np.mean(good64))
    N_tot = len(ra)
    print(f'Loaded cw_s21_masked.npz: N={N_tot}, f_sky={fsky64:.4f}', flush=True)

    # 2. Load nearest Gaia DR3 cache (including enhanced morphology columns!)
    gaia_cache = os.path.join(data_dir, 'gaia_nearest_v3.npz')
    if os.path.exists(gaia_cache):
        gd = np.load(gaia_cache)
        gaia = {k: gd[k] for k in gd.files}
    else:
        gaia = load_gaia_nearest(os.path.join(data_dir, 'gaia_chunks'), ra, dec, max_r_arcsec=3.0)
        np.savez_compressed(gaia_cache, **gaia)
    plx_snr_n, pm_snr_n = compute_astrom_snr_arrays(
        gaia['parallax'], gaia['parallax_error'], gaia['pm'],
        gaia['pmra'], gaia['pmra_error'], gaia['pmdec'], gaia['pmdec_error']
    )
    max_snr_n = np.maximum(plx_snr_n, pm_snr_n)
    p_star_n = gaia['classprob_dsc_combmod_star']
    p_gal_n = gaia['classprob_dsc_combmod_galaxy']
    in_gal_n = gaia['in_galaxy_candidates'] == 1
    in_qso_n = gaia['in_qso_candidates'] == 1

    matched06 = gaia['sep_arcsec'] <= R_MATCH_FID
    matched20 = gaia['sep_arcsec'] <= 2.0
    is_ast5_06_n = matched06 & (max_snr_n >= 5.0)
    is_ast3_06_n = matched06 & (max_snr_n >= 3.0)
    is_ggal_old_06_n = matched06 & (~is_ast5_06_n) & ((np.isfinite(p_gal_n) & (p_gal_n >= 0.5)) | in_gal_n)
    is_ggal_noqso_06_n = is_ggal_old_06_n & (~in_qso_n)
    is_ggal_noqso_pgal05_06_n = matched06 & (~is_ast5_06_n) & in_gal_n & (~in_qso_n) & np.isfinite(p_gal_n) & (p_gal_n >= 0.5)
    is_ggal_overlap_06_n = is_ggal_old_06_n & in_qso_n
    is_dsc08_06_n = matched06 & np.isfinite(p_star_n) & (p_star_n >= 0.8)
    is_dsc05_06_n = matched06 & np.isfinite(p_star_n) & (p_star_n >= 0.5)
    is_gqso_06_n = matched06 & (~is_ast5_06_n) & in_qso_n

    is_ast5_20_n = matched20 & (max_snr_n >= 5.0)
    is_ggal_noqso_20_n = matched20 & (~is_ast5_20_n) & ((np.isfinite(p_gal_n) & (p_gal_n >= 0.5)) | in_gal_n) & (~in_qso_n)
    is_dsc08_20_n = matched20 & np.isfinite(p_star_n) & (p_star_n >= 0.8)

    # 3. Cross-match local NED/2MRS galaxies (51,132 sources); exclude overlap with ast5 AND ggal_noqso!
    loc = pd.read_csv(os.path.join(data_dir, 'local_sources_ned_2mrs.csv'))
    tree_loc = cKDTree(dir2vec(loc['ra'].values, loc['dec'].values))
    d_loc, _ = tree_loc.query(dir2vec(ra, dec), distance_upper_bound=2.0 * np.sin(np.deg2rad(5.0 / 3600.0) / 2.0))
    is_local_5as = np.isfinite(d_loc)
    is_local_2as = np.isfinite(d_loc) & (d_loc <= 2.0 * np.sin(np.deg2rad(2.0 / 3600.0) / 2.0))
    is_local_excl_ast5 = is_local_5as & (~is_ast5_06_n)
    is_local_excl_both = is_local_5as & (~is_ast5_06_n) & (~is_ggal_noqso_06_n)
    print(f'Local NED/2MRS 5": total={int(is_local_5as.sum())}, excl ast5={int(is_local_excl_ast5.sum())}, '
          f'excl ast5 & ggal_noqso={int(is_local_excl_both.sum())} (overlap with ggal_noqso={int((is_local_excl_ast5 & is_ggal_noqso_06_n).sum())})', flush=True)

    # 4. SDSS DR16 Stripe 82 ground truth + purity/recall calibration + pure-morphology HGBT
    sd = pd.read_csv(os.path.join(data_dir, 'sdss_s82_spec.csv'))
    in_s82 = ((ra >= 318.0) | (ra <= 45.0)) & (np.abs(dec) <= 1.26) & (np.abs(glat) > 30.0)
    idx_s82 = np.where(in_s82)[0]
    tree_sd = cKDTree(dir2vec(sd['ra'].values, sd['dec'].values))
    ds, nns = tree_sd.query(dir2vec(ra[idx_s82], dec[idx_s82]), distance_upper_bound=2.0 * np.sin(np.deg2rad(2.0 / 3600.0) / 2.0))
    hs = np.isfinite(ds)
    scls = np.full(len(idx_s82), 'UNSPEC', dtype=object)
    ssub = np.full(len(idx_s82), '', dtype=object)
    sz = np.full(len(idx_s82), np.nan, dtype=np.float64)
    szw = np.full(len(idx_s82), -1, dtype=np.int64)
    sptype = np.full(len(idx_s82), -1, dtype=np.int64)
    scls[hs] = sd['class'].values[nns[hs]].astype(str)
    ssub[hs] = sd['subClass'].fillna('').values[nns[hs]].astype(str)
    sz[hs] = pd.to_numeric(sd['z'].values[nns[hs]], errors='coerce')
    szw[hs] = pd.to_numeric(pd.Series(sd['zWarning'].values[nns[hs]]), errors='coerce').fillna(-1).astype(np.int64).values
    sptype[hs] = pd.to_numeric(pd.Series(sd['ptype'].values[nns[hs]]), errors='coerce').fillna(-1).astype(np.int64).values

    is_agn_gal_s82 = (scls == 'GALAXY') & pd.Series(ssub).str.contains('AGN|BROADLINE', case=False, regex=True).values
    is_pure_gal_s82 = (scls == 'GALAXY') & (~is_agn_gal_s82)
    is_qso_s82 = (scls == 'QSO')
    is_star_s82 = (scls == 'STAR')

    # Pure-morphology coordinate-free features (NO sky coords, NO DSC priors, NO in_gal/in_qso!)
    feat_morph = build_pure_morph_features(
        gaia['phot_g_mean_mag'], gaia['bp_rp'], gaia['bp_g'], gaia['g_rp'],
        gaia['phot_bp_rp_excess_factor'], w1, w12, gaia['pm'], pm_snr_n, plx_snr_n,
        gaia['ruwe'], gaia['astrometric_excess_noise'], gaia['astrometric_excess_noise_sig'],
        gaia['ipd_gof_harmonic_amplitude'], gaia['ipd_frac_multi_peak'], gaia['sep_arcsec']
    )
    tr_sel = hs & matched06[idx_s82]
    X_tr = feat_morph[idx_s82[tr_sel]]
    y_puregal = is_pure_gal_s82[tr_sel].astype(int)
    y_allgal = (scls[tr_sel] == 'GALAXY').astype(int)
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    oof_pg = np.zeros(len(y_puregal))
    oof_ag = np.zeros(len(y_allgal))
    for tr_i, va_i in skf.split(X_tr, y_puregal):
        c1 = HistGradientBoostingClassifier(max_iter=150, max_depth=4, learning_rate=0.05, random_state=42)
        c1.fit(X_tr[tr_i], y_puregal[tr_i])
        oof_pg[va_i] = c1.predict_proba(X_tr[va_i])[:, 1]
    for tr_i, va_i in skf.split(X_tr, y_allgal):
        c2 = HistGradientBoostingClassifier(max_iter=150, max_depth=4, learning_rate=0.05, random_state=42)
        c2.fit(X_tr[tr_i], y_allgal[tr_i])
        oof_ag[va_i] = c2.predict_proba(X_tr[va_i])[:, 1]
    auc_pg = float(roc_auc_score(y_puregal, oof_pg))
    auc_ag = float(roc_auc_score(y_allgal, oof_ag))
    oof_pg_s82 = np.zeros(len(idx_s82), dtype=np.float64)
    oof_pg_s82[tr_sel] = oof_pg
    oof_ag_s82 = np.zeros(len(idx_s82), dtype=np.float64)
    oof_ag_s82[tr_sel] = oof_ag

    clf_puregal = HistGradientBoostingClassifier(max_iter=150, max_depth=4, learning_rate=0.05, random_state=42)
    clf_puregal.fit(X_tr, y_puregal)
    clf_allgal = HistGradientBoostingClassifier(max_iter=150, max_depth=4, learning_rate=0.05, random_state=42)
    clf_allgal.fit(X_tr, y_allgal)

    # Out-of-fold predictions for spec-matched S82 rows, full-model for UNSPEC S82 rows (unbiased CV purity!)
    p_pg_06_s82 = np.zeros(len(idx_s82), dtype=np.float64)
    m_unsp_s82 = (~hs) & matched06[idx_s82]
    p_pg_06_s82[tr_sel] = oof_pg
    if np.any(m_unsp_s82):
        p_pg_06_s82[m_unsp_s82] = clf_puregal.predict_proba(feat_morph[idx_s82[m_unsp_s82]])[:, 1]
    p_pg_06_s82[is_ast5_06_n[idx_s82]] = 0.0

    p_ag_06_s82 = np.zeros(len(idx_s82), dtype=np.float64)
    p_ag_06_s82[tr_sel] = oof_ag
    if np.any(m_unsp_s82):
        p_ag_06_s82[m_unsp_s82] = clf_allgal.predict_proba(feat_morph[idx_s82[m_unsp_s82]])[:, 1]
    p_ag_06_s82[is_ast5_06_n[idx_s82]] = 0.0

    n_puregal_matched_s82 = int(np.sum(is_pure_gal_s82 & matched06[idx_s82]))
    n_puregal_all_s82 = int(np.sum(is_pure_gal_s82))

    def s82_tab(sel):
        vals, cnts = np.unique(scls[sel], return_counts=True)
        d = {str(k): int(v) for k, v in zip(vals, cnts)}
        d['total'] = int(np.sum(sel))
        n_sp = int(np.sum(sel & hs))
        d['n_spec'] = n_sp
        n_q = int(np.sum(sel & is_qso_s82))
        n_ag = int(np.sum(sel & is_agn_gal_s82))
        n_pg = int(np.sum(sel & is_pure_gal_s82))
        n_st = int(np.sum(sel & is_star_s82))
        d['gal_AGN_or_BL'] = n_ag
        d['gal_nonAGN'] = n_pg
        gs = sel & (scls == 'GALAXY')
        d['gal_SF_or_SB'] = int(np.sum(gs & pd.Series(ssub).str.contains('STARFORM|STARBURST', case=False, regex=True).values)) if np.any(gs) else 0
        if n_sp > 0:
            p_nq, se_nq, lo_nq, hi_nq = wilson_ci(n_ag + n_pg + n_st, n_sp)
            p_na, se_na, lo_na, hi_na = wilson_ci(n_pg + n_st, n_sp)
            p_pg_, se_pg_, lo_pg_, hi_pg_ = wilson_ci(n_pg, n_sp)
            d['purity_nonQSO'] = p_nq
            d['purity_nonQSO_se'] = se_nq
            d['purity_nonQSO_wilson68'] = [lo_nq, hi_nq]
            d['purity_nonAGN'] = p_na
            d['purity_nonAGN_se'] = se_na
            d['purity_nonAGN_wilson68'] = [lo_na, hi_na]
            d['purity_puregal_only'] = p_pg_
            d['purity_puregal_only_se'] = se_pg_
            d['purity_puregal_only_wilson68'] = [lo_pg_, hi_pg_]
            d['recall_puregal_gaia_matched'] = float(n_pg / max(n_puregal_matched_s82, 1))
            d['recall_puregal_all_s82'] = float(n_pg / max(n_puregal_all_s82, 1))
        if n_pg > 0:
            zz = sz[sel & is_pure_gal_s82]
            d['z_puregal_q10_50_90'] = [float(x) for x in np.nanpercentile(zz, [10, 50, 90])]
            d['n_puregal_z_lt_0p3'] = int(np.sum(zz < 0.3))
        if n_sp > 0:
            zw0 = sel & hs & (szw == 0)
            n_zw0 = int(np.sum(zw0))
            d['n_spec_zWarning0'] = n_zw0
            if n_zw0 > 0:
                d['purity_nonAGN_zWarning0'] = float(np.sum(zw0 & is_pure_gal_s82) / n_zw0)
                d['purity_nonQSO_zWarning0'] = float(np.sum(zw0 & (is_pure_gal_s82 | is_agn_gal_s82 | is_star_s82)) / n_zw0)
            pt_ok = sel & hs & (sptype > 0)
            if np.any(pt_ok):
                d['spec_ptype_counts'] = {str(int(k)): int(v) for k, v in zip(*np.unique(sptype[pt_ok], return_counts=True))}
        return d

    tab_ggal_noqso = s82_tab(is_ggal_noqso_06_n[idx_s82])
    tab_ggal_pgal05 = s82_tab(is_ggal_noqso_pgal05_06_n[idx_s82])
    tab_ggal_overlap = s82_tab(is_ggal_overlap_06_n[idx_s82])
    tab_ggal_old = s82_tab(is_ggal_old_06_n[idx_s82])
    tab_cf_pg05 = s82_tab(p_pg_06_s82 >= 0.5)
    tab_cf_pg07 = s82_tab(p_pg_06_s82 >= 0.7)
    tab_cf_ag05 = s82_tab(p_ag_06_s82 >= 0.5)

    # Soft-sum QSO-mass diagnostic (why unthresholded soft sum is QSO-dominated!)
    soft_sum_tot = float(np.sum(oof_pg))
    soft_sum_qso = float(np.sum(oof_pg[is_qso_s82[tr_sel]]))
    soft_sum_agn = float(np.sum(oof_pg[is_agn_gal_s82[tr_sel]]))
    soft_sum_pg = float(np.sum(oof_pg[is_pure_gal_s82[tr_sel]]))

    # Optional SDSS PhotoPrimary morphology verification of Gaia-matched UNSPEC objects
    photo_unspec_path = os.path.join(data_dir, 'sdss_s82_photo_unspec.csv')
    unsp_mat_mask = (~hs) & matched06[idx_s82]
    if not os.path.exists(photo_unspec_path):
        try:
            from fetch_sdss_s82 import fetch_photo_primary_for_coords
            idx_um = idx_s82[unsp_mat_mask]
            fetch_photo_primary_for_coords(ra[idx_um], dec[idx_um], out_csv=photo_unspec_path)
        except Exception as e:
            print(f'PhotoPrimary fetch skipped: {e}', flush=True)
    photo_primary_check = {}
    if os.path.exists(photo_unspec_path):
        p_df = pd.read_csv(photo_unspec_path)
        if len(p_df) > 0:
            tr_p = cKDTree(dir2vec(p_df['ra'].values, p_df['dec'].values))
            for plbl, psel in [
                ('all_gaia_matched_unspec', unsp_mat_mask),
                ('ggal_noqso_unspec', unsp_mat_mask & is_ggal_noqso_06_n[idx_s82]),
            ]:
                idx_p = idx_s82[psel]
                dp, ip = tr_p.query(dir2vec(ra[idx_p], dec[idx_p]), distance_upper_bound=2.0 * np.sin(np.deg2rad(2.0 / 3600.0) / 2.0))
                ok_p = np.isfinite(dp)
                t_arr = p_df['type'].values[ip[ok_p]].astype(int)
                mr_arr = pd.to_numeric(p_df['modelMag_r'].values[ip[ok_p]], errors='coerce')
                pr_arr = pd.to_numeric(p_df['psfMag_r'].values[ip[ok_p]], errors='coerce')
                photo_primary_check[plbl] = {
                    'n_total': int(len(idx_p)),
                    'n_matched_photo': int(np.sum(ok_p)),
                    'type_counts': {str(int(k)): int(v) for k, v in zip(*np.unique(t_arr, return_counts=True))},
                    'median_modelMag_r': float(np.nanmedian(mr_arr)) if len(mr_arr) > 0 else float('nan'),
                    'median_psf_minus_model_r': float(np.nanmedian(pr_arr - mr_arr)) if len(mr_arr) > 0 else float('nan'),
                }
            print('SDSS PhotoPrimary UNSPEC check:', photo_primary_check, flush=True)

    st_i = np.where(is_star_s82)[0]
    s82_cal = {
        'photo_primary_unspec_check': photo_primary_check,
        'r_match_fid_arcsec': R_MATCH_FID,
        'n_cw_s82': int(len(idx_s82)),
        'n_sdss_spec': int(np.sum(hs)),
        'frac_sdss_spec': float(np.mean(hs)),
        'n_gaia_matched_06': int(np.sum(matched06[idx_s82])),
        'frac_gaia_matched_06': float(np.mean(matched06[idx_s82])),
        'cv_auc_puregal_puremorph_06': auc_pg,
        'cv_auc_allgal_puremorph_06': auc_ag,
        'soft_sum_qso_mass_diagnostic': {
            'total_sum_p': soft_sum_tot,
            'frac_from_QSO': soft_sum_qso / max(soft_sum_tot, 1e-12),
            'frac_from_GAL_AGN': soft_sum_agn / max(soft_sum_tot, 1e-12),
            'frac_from_GAL_nonAGN': soft_sum_pg / max(soft_sum_tot, 1e-12),
        },
        'true_star_frac_s82_spec': float(np.mean(is_star_s82[hs])),
        'true_puregal_frac_s82_spec': float(np.mean(is_pure_gal_s82[hs])),
        'true_puregal_frac_s82_all': float(np.mean(is_pure_gal_s82)),
        'true_puregal_z_lt_0p3_frac_s82_all': float(np.mean(is_pure_gal_s82 & (sz < 0.3))),
        'true_puregal_z_lt_0p3_frac_s82_spec': float(np.mean(is_pure_gal_s82[hs] & (sz[hs] < 0.3))),
        'true_allgal_frac_s82_spec': float(np.mean(scls[hs] == 'GALAXY')),
        'true_gal_agn_frac_s82_spec': float(np.mean(is_agn_gal_s82[hs])),
        'all': s82_tab(np.ones(len(idx_s82), dtype=bool)),
        'at_0p6_arcsec': {
            'gaia_matched': s82_tab(matched06[idx_s82]),
            'gaia_unmatched': s82_tab(~matched06[idx_s82]),
            'astrom_star_5sig': s82_tab(is_ast5_06_n[idx_s82]),
            'astrom_star_3sig': s82_tab(is_ast3_06_n[idx_s82]),
            'ggal_noqso': tab_ggal_noqso,
            'ggal_noqso_pgal05': tab_ggal_pgal05,
            'ggal_overlap_qso': tab_ggal_overlap,
            'ggal_old_BIASED': tab_ggal_old,
            'cf_puregal_05_oof': tab_cf_pg05,
            'cf_puregal_07_oof': tab_cf_pg07,
            'cf_allgal_05_oof': tab_cf_ag05,
            'dsc_star_08_BIASED': s82_tab(is_dsc08_06_n[idx_s82]),
            'dsc_star_05_BIASED': s82_tab(is_dsc05_06_n[idx_s82]),
        },
        'at_2p0_arcsec_chance_trap': {
            'gaia_matched': s82_tab(matched20[idx_s82]),
            'astrom_star_5sig': s82_tab(is_ast5_20_n[idx_s82]),
            'ggal_noqso': s82_tab(is_ggal_noqso_20_n[idx_s82]),
            'dsc_star_08_BIASED': s82_tab(is_dsc08_20_n[idx_s82]),
        },
        'local_2mrs_5as': s82_tab(is_local_5as[idx_s82]),
        'local_2mrs_5as_excl_ast5_ggal': s82_tab(is_local_excl_both[idx_s82]),
        'sdss_spec_by_color_matched_spec': {
            bname: s82_tab(hs & (w12[idx_s82] >= clo) & (w12[idx_s82] < chi))
            for bname, clo, chi in [('0.8-1.1', 0.8, 1.1), ('1.1-1.4', 1.1, 1.4), ('>=1.4', 1.4, 99.0)]
        },
        'sdss_confirmed_stars_recall': {
            'n_total_sdss_stars': int(len(st_i)),
            'n_gaia_matched_06': int(np.sum(matched06[idx_s82[st_i]])),
            'n_astrom_5sig_06': int(np.sum(is_ast5_06_n[idx_s82[st_i]])),
            'n_astrom_3sig_06': int(np.sum(is_ast3_06_n[idx_s82[st_i]])),
            'n_dsc_star_08_06': int(np.sum(is_dsc08_06_n[idx_s82[st_i]])),
        },
    }

    pi_noqso_nonAGN = tab_ggal_noqso['purity_puregal_only']
    pi_noqso_nonQSO = tab_ggal_noqso['purity_nonQSO']
    k_noqso_nonAGN = tab_ggal_noqso['gal_nonAGN']
    k_noqso_nonQSO = tab_ggal_noqso['gal_nonAGN'] + tab_ggal_noqso['gal_AGN_or_BL']
    n_noqso_spec = tab_ggal_noqso['n_spec']

    pi_pgal05_nonAGN = tab_ggal_pgal05['purity_puregal_only']
    pi_pgal05_nonQSO = tab_ggal_pgal05['purity_nonQSO']

    pi_cfpg05_nonAGN = tab_cf_pg05['purity_puregal_only']
    pi_cfpg05_nonQSO = tab_cf_pg05['purity_nonQSO']
    k_cfpg05_nonAGN = tab_cf_pg05['gal_nonAGN']
    n_cfpg05_spec = tab_cf_pg05['n_spec']

    print(f'=== STRIPE 82 PURITY CALIBRATION (r <= 0.6") ===', flush=True)
    for nm, tb in [
        ('OLD ggal (BIASED)', tab_ggal_old),
        ('OVERLAP (in_gal & in_qso)', tab_ggal_overlap),
        ('REVISED ggal_noqso', tab_ggal_noqso),
        ('STRICT ggal_noqso_pgal05', tab_ggal_pgal05),
        ('PURE-MORPH cf_puregal_05', tab_cf_pg05),
        ('PURE-MORPH cf_puregal_07', tab_cf_pg07),
    ]:
        print(f"  {nm:28s}: tot={tb['total']:3d}, spec={tb['n_spec']:3d} | "
              f"QSO={tb.get('QSO',0):2d}, G_AGN={tb['gal_AGN_or_BL']:2d}, G_nonAGN={tb['gal_nonAGN']:2d} | "
              f"pi(nonQSO)={tb['purity_nonQSO']:.3f}+-{tb['purity_nonQSO_se']:.3f}, "
              f"pi(nonAGN)={tb['purity_puregal_only']:.3f}+-{tb['purity_puregal_only_se']:.3f}", flush=True)

    # 5. Uncensored scan of ALL 28 Gaia DR3 chunks!
    t_scan = time.time()
    print('Scanning ALL 28 Gaia DR3 chunk files (uncensored)...', flush=True)
    scan = scan_gaia_chunks_uncensored(
        os.path.join(data_dir, 'gaia_chunks'), ra, dec, glat, w1, w12, pix64,
        has_inner_06=matched06, clf_puregal=clf_puregal, clf_allgal=clf_allgal,
        pix32=pix32, pix128=pix128
    )
    print(f'Uncensored Gaia scan complete in {time.time()-t_scan:.1f}s: {scan["total_rows_3as"]} total pairs <=3.0"', flush=True)

    sc06_15 = annulus_scale(R_MATCH_FID, R_BG_IN, R_BG_OUT)
    sc06_20 = annulus_scale(R_MATCH_FID, R_BG_ALT_IN, R_BG_OUT)
    m_in = scan['maps_in06']
    m_bg = scan['maps_bg15']
    m_bg20 = scan['maps_bg20']

    m_ast5_in = m_in['ast5']
    m_ast5_bg = m_bg['ast5']
    m_ast5_net = m_ast5_in - sc06_15 * m_ast5_bg
    m_ast5_net_bg20 = m_ast5_in - sc06_20 * m_bg20['ast5']
    m_ast3_net = m_in['ast3'] - sc06_15 * m_bg['ast3']
    m_ast5_prop06_net = scan['m_ast5_prop06_in'] - sc06_15 * scan['m_ast5_prop06_bg']

    m_ggal_noqso_net = m_in['ggal_noqso'] - sc06_15 * m_bg['ggal_noqso']
    m_ggal_noqso_bg = m_bg['ggal_noqso']
    m_ggal_pgal05_net = m_in['ggal_noqso_pgal05'] - sc06_15 * m_bg['ggal_noqso_pgal05']
    m_ggal_overlap_net = m_in['ggal_overlap_qso'] - sc06_15 * m_bg['ggal_overlap_qso']
    m_ggal_old_net = m_in['ggal_old'] - sc06_15 * m_bg['ggal_old']
    m_gqso_net = m_in['gqso'] - sc06_15 * m_bg['gqso']
    m_dsc08_net = m_in['dsc08'] - sc06_15 * m_bg['dsc08']
    m_cf_pg05_net = m_in['cf_pg05'] - sc06_15 * m_bg['cf_pg05']
    m_cf_pg07_net = m_in['cf_pg07'] - sc06_15 * m_bg['cf_pg07']
    m_cf_pg_soft_net = m_in['cf_pg_soft'] - sc06_15 * m_bg['cf_pg_soft']
    m_cf_ag05_net = m_in['cf_allgal05'] - sc06_15 * m_bg['cf_allgal05']

    # Two-component impurity-debiased galaxy maps:
    # m_S = m_gal_pure + m_qso_contam -> m_gal_debiased = m_S - (1 - pi) * (N_S / N_qproxy) * m_qproxy
    N_ggal_noqso_net = float(np.sum(m_ggal_noqso_net[good64]))
    N_ggal_overlap_net = float(np.sum(m_ggal_overlap_net[good64]))
    N_gqso_net = float(np.sum(m_gqso_net[good64]))
    N_cf_pg05_net = float(np.sum(m_cf_pg05_net[good64]))

    m_ggal_debiased_ov = m_ggal_noqso_net - (1.0 - pi_noqso_nonAGN) * (N_ggal_noqso_net / N_ggal_overlap_net) * m_ggal_overlap_net
    m_ggal_debiased_qso = m_ggal_noqso_net - (1.0 - pi_noqso_nonAGN) * (N_ggal_noqso_net / N_gqso_net) * m_gqso_net
    m_ggal_debiased_nonQSO_ov = m_ggal_noqso_net - (1.0 - pi_noqso_nonQSO) * (N_ggal_noqso_net / N_ggal_overlap_net) * m_ggal_overlap_net
    m_cf_pg05_debiased_qso = m_cf_pg05_net - (1.0 - pi_cfpg05_nonAGN) * (N_cf_pg05_net / N_gqso_net) * m_gqso_net

    # Separation diagnostics
    bin_areas = np.pi * (SEP_EDGES[1:] ** 2 - SEP_EDGES[:-1] ** 2)
    sep_diag = {
        'sep_edges_arcsec': SEP_EDGES.tolist(),
        'annulus_area_arcsec2': bin_areas.tolist(),
        'counts': scan['sep_hist'],
        'density_per_arcsec2': {k: (np.array(v, dtype=float) / bin_areas).tolist() for k, v in scan['sep_hist'].items()},
        'bg_scale_06_from_15_30': sc06_15,
        'bg_scale_06_from_20_30': sc06_20,
        'shadowing_check_15_30': {},
        'annulus_consistency_15_30_vs_20_30': {},
    }
    n_hi = int(np.sum(matched06))
    n_no = int(np.sum(~matched06))
    area_15_30 = float(np.pi * (R_BG_OUT ** 2 - R_BG_IN ** 2))
    area_20_30 = float(np.pi * (R_BG_OUT ** 2 - R_BG_ALT_IN ** 2))
    for k in ('all', 'ast5', 'ggal_noqso', 'ggal_old', 'gqso', 'dsc08'):
        r_hi = scan['shad_in'][k] / (max(n_hi, 1) * area_15_30)
        r_no = scan['shad_no'][k] / (max(n_no, 1) * area_15_30)
        sep_diag['shadowing_check_15_30'][k] = {
            'cnt_with_inner06': int(scan['shad_in'][k]), 'cnt_no_inner06': int(scan['shad_no'][k]),
            'rate_per_cw_arcsec2_with_inner06': float(r_hi), 'rate_per_cw_arcsec2_no_inner06': float(r_no),
            'ratio_with_over_no': float(r_hi / max(r_no, 1e-30)),
        }
    for k in ('all', 'ast5', 'ggal_noqso', 'ggal_old', 'dsc08'):
        d15 = float(np.sum(m_bg[k][good64])) / (N_tot * area_15_30)
        d20 = float(np.sum(m_bg20[k][good64])) / (N_tot * area_20_30)
        sep_diag['annulus_consistency_15_30_vs_20_30'][k] = {
            'bg_cnt_15_30': float(np.sum(m_bg[k][good64])), 'bg_cnt_20_30': float(np.sum(m_bg20[k][good64])),
            'rate_15_30_per_cw_arcsec2': d15, 'rate_20_30_per_cw_arcsec2': d20,
            'ratio_15_30_over_20_30': float(d15 / max(d20, 1e-30)),
        }

    # 6. Build base, local, and combined purity-accounted maps
    def binc(wt=None):
        return np.bincount(pix64, weights=wt, minlength=npix64).astype(np.float64)

    m_raw = binc()
    m_loc_excl = binc(is_local_excl_both.astype(float))
    m_loc_excl_ast5 = binc(is_local_excl_ast5.astype(float))
    m_match06 = binc(matched06.astype(float))
    m_unm06 = binc((~matched06).astype(float))
    m_dust = np.load(os.path.join(data_dir, 'planck_gnilc_ebv.npz'))['ebv_64'].astype(np.float64)
    m_ast5_raw20 = binc(is_ast5_20_n.astype(float))
    m_dsc08_raw20 = binc(is_dsc08_20_n.astype(float))
    m_gqso_06 = binc(is_gqso_06_n.astype(float))

    # Primary purity-accounted combined contaminant maps:
    m_unb_pur_nonAGN = m_ast5_net + pi_noqso_nonAGN * m_ggal_noqso_net + m_loc_excl
    m_unb_debiased_nonAGN = m_ast5_net + m_ggal_debiased_ov + m_loc_excl
    m_unb_debiased_nonAGN_qso = m_ast5_net + m_ggal_debiased_qso + m_loc_excl
    m_unb_pur_nonQSO = m_ast5_net + pi_noqso_nonQSO * m_ggal_noqso_net + m_loc_excl
    m_unb_noqso_raw = m_ast5_net + m_ggal_noqso_net + m_loc_excl
    m_unb_cf_pg05_pur = m_ast5_net + pi_cfpg05_nonAGN * m_cf_pg05_net + m_loc_excl
    m_unb_old_BIASED = m_ast5_net + m_ggal_old_net + m_loc_excl_ast5

    ecl_base = ecliptic_linear_weight(elon, elat, mask64, 64, m_raw)
    w_ecl = ecl_base['weight_map']
    T_ecl = ecl_base['ecl_template_abs']
    ecl_primary = ecliptic_linear_weight(elon, elat, mask64, 64, m_raw - m_unb_pur_nonAGN)

    def net_entry(arr_in, arr_bg, sc=sc06_15, purity=None, purity_se=None):
        ni = float(np.sum(arr_in[good64]))
        nb = float(np.sum(arr_bg[good64]))
        nn = ni - sc * nb
        sig_n = float(np.sqrt(max(ni + sc * sc * nb, 0.0)))
        d = {
            'raw_in': ni, 'bg_scaled': sc * nb, 'bg_raw_annulus': nb,
            'net': nn, 'sigma_net': sig_n, 'frac_net': nn / N_tot, 'sigma_frac_net': sig_n / N_tot,
        }
        if purity is not None:
            npur = purity * nn
            sig_pur = float(np.sqrt((purity * sig_n) ** 2 + (nn * (purity_se or 0.0)) ** 2))
            d['purity'] = float(purity)
            d['purity_se'] = float(purity_se or 0.0)
            d['net_purity_corrected'] = float(npur)
            d['sigma_net_purity_corrected'] = sig_pur
            d['frac_purity_corrected'] = float(npur / N_tot)
            d['sigma_frac_purity_corrected'] = float(sig_pur / N_tot)
        return d

    census = {
        'gaia_matched_06_nearest': {'count': int(np.sum(matched06)), 'frac': float(np.mean(matched06))},
        'gaia_unmatched_06_nearest': {'count': int(np.sum(~matched06)), 'frac': float(np.mean(~matched06))},
        'all_gaia_pairs_net_06': net_entry(m_in['all'], m_bg['all']),
        'astrom_star_5sig_net_06': net_entry(m_ast5_in, m_ast5_bg),
        'astrom_star_5sig_net_06_bg20': net_entry(m_ast5_in, m_bg20['ast5'], sc=sc06_20),
        'astrom_star_5sig_prop06_net': net_entry(scan['m_ast5_prop06_in'], scan['m_ast5_prop06_bg']),
        'astrom_star_3sig_net_06': net_entry(m_in['ast3'], m_bg['ast3']),
        'ggal_noqso_net_06_strict_nonAGN': net_entry(
            m_in['ggal_noqso'], m_bg['ggal_noqso'],
            purity=pi_noqso_nonAGN, purity_se=tab_ggal_noqso['purity_puregal_only_se']
        ),
        'ggal_noqso_net_06_nonQSO': net_entry(
            m_in['ggal_noqso'], m_bg['ggal_noqso'],
            purity=pi_noqso_nonQSO, purity_se=tab_ggal_noqso['purity_nonQSO_se']
        ),
        'ggal_noqso_pgal05_net_06': net_entry(
            m_in['ggal_noqso_pgal05'], m_bg['ggal_noqso_pgal05'],
            purity=pi_pgal05_nonAGN, purity_se=tab_ggal_pgal05['purity_puregal_only_se']
        ),
        'ggal_overlap_qso_net_06': net_entry(m_in['ggal_overlap_qso'], m_bg['ggal_overlap_qso']),
        'ggal_old_BIASED_net_06': net_entry(
            m_in['ggal_old'], m_bg['ggal_old'],
            purity=tab_ggal_old['purity_puregal_only'], purity_se=tab_ggal_old['purity_puregal_only_se']
        ),
        'cf_puregal_05_net_06': net_entry(
            m_in['cf_pg05'], m_bg['cf_pg05'],
            purity=pi_cfpg05_nonAGN, purity_se=tab_cf_pg05['purity_puregal_only_se']
        ),
        'cf_puregal_07_net_06': net_entry(
            m_in['cf_pg07'], m_bg['cf_pg07'],
            purity=tab_cf_pg07['purity_puregal_only'], purity_se=tab_cf_pg07['purity_puregal_only_se']
        ),
        'cf_puregal_soft_net_06': net_entry(m_in['cf_pg_soft'], m_bg['cf_pg_soft']),
        'cf_allgal_05_net_06': net_entry(
            m_in['cf_allgal05'], m_bg['cf_allgal05'],
            purity=tab_cf_ag05['purity_nonQSO'], purity_se=tab_cf_ag05['purity_nonQSO_se']
        ),
        'local_2mrs_5as': {'count': int(np.sum(is_local_5as)), 'frac': float(np.mean(is_local_5as))},
        'local_2mrs_5as_excl_ast5': {'count': int(np.sum(is_local_excl_ast5)), 'frac': float(np.mean(is_local_excl_ast5))},
        'local_2mrs_5as_excl_ast5_ggal': {'count': int(np.sum(is_local_excl_both)), 'frac': float(np.mean(is_local_excl_both))},
        'primary_unbiased_pur_nonAGN_total': {
            'net': float(np.sum(m_unb_pur_nonAGN[good64])),
            'frac_net': float(np.sum(m_unb_pur_nonAGN[good64]) / N_tot),
        },
        'primary_unbiased_pur_nonQSO_total': {
            'net': float(np.sum(m_unb_pur_nonQSO[good64])),
            'frac_net': float(np.sum(m_unb_pur_nonQSO[good64]) / N_tot),
        },
        'primary_unbiased_noqso_raw_total': {
            'net': float(np.sum(m_unb_noqso_raw[good64])),
            'frac_net': float(np.sum(m_unb_noqso_raw[good64]) / N_tot),
        },
        'dsc_star_08_BIASED_net_06': net_entry(m_in['dsc08'], m_bg['dsc08']),
        'gaia_qso_cand_net_06': net_entry(m_in['gqso'], m_bg['gqso']),
        'astrom_star_5sig_raw_2as_TRAP': {'count': int(np.sum(is_ast5_20_n)), 'frac': float(np.mean(is_ast5_20_n))},
        'dsc_star_08_BIASED_raw_2as_TRAP': {'count': int(np.sum(is_dsc08_20_n)), 'frac': float(np.mean(is_dsc08_20_n))},
    }

    print('=== REVISED UNCENSORED FULL-SKY CENSUS (r_match = 0.6", bg = [1.5", 3.0"]) ===', flush=True)
    for k in ('astrom_star_5sig_net_06', 'ggal_noqso_net_06_strict_nonAGN', 'ggal_noqso_net_06_nonQSO',
              'ggal_noqso_pgal05_net_06', 'ggal_overlap_qso_net_06', 'ggal_old_BIASED_net_06',
              'cf_puregal_05_net_06', 'cf_puregal_07_net_06'):
        c = census[k]
        p_str = f" -> pure={c['net_purity_corrected']:7.1f}+-{c['sigma_net_purity_corrected']:5.1f} ({100*c['frac_purity_corrected']:.3f}%)" if 'net_purity_corrected' in c else ''
        print(f"  {k:34s}: net={c['net']:8.1f} ({100*c['frac_net']:6.3f}%){p_str}", flush=True)

    # Color & Galactic latitude profiles (using revised ggal_noqso!)
    census_by_color = {}
    for j, (bname, clo, chi) in enumerate(COLOR_BINS):
        sb = (w12 >= clo) & (w12 < chi)
        nb = int(np.sum(sb))
        n_ast = scan['cb_in']['ast5'][j] - sc06_15 * scan['cb_bg']['ast5'][j]
        n_g_nq = scan['cb_in']['ggal_noqso'][j] - sc06_15 * scan['cb_bg']['ggal_noqso'][j]
        n_g_old = scan['cb_in']['ggal_old'][j] - sc06_15 * scan['cb_bg']['ggal_old'][j]
        n_cf5 = scan['cb_in']['cf_pg05'][j] - sc06_15 * scan['cb_bg']['cf_pg05'][j]
        n_dsc = scan['cb_in']['dsc08'][j] - sc06_15 * scan['cb_bg']['dsc08'][j]
        n_loc = float(np.sum(is_local_excl_both[sb]))
        census_by_color[bname] = {
            'N': nb,
            'frac_matched_06': float(np.mean(matched06[sb])),
            'frac_astrom_5_net': float(n_ast / nb),
            'frac_ggal_noqso_net': float(n_g_nq / nb),
            'frac_ggal_noqso_pur_nonAGN': float(pi_noqso_nonAGN * n_g_nq / nb),
            'frac_ggal_old_BIASED_net': float(n_g_old / nb),
            'frac_cf_puregal_05_net': float(n_cf5 / nb),
            'frac_cf_puregal_05_pur_nonAGN': float(pi_cfpg05_nonAGN * n_cf5 / nb),
            'frac_local': float(n_loc / nb),
            'frac_unbiased_pur_nonAGN': float((n_ast + pi_noqso_nonAGN * n_g_nq + n_loc) / nb),
            'frac_dsc_star_08_BIASED_net': float(n_dsc / nb),
        }
    census_by_glat = {}
    ab = np.abs(glat)
    for j, (blo, bhi) in enumerate(GLAT_BINS):
        sb = (ab >= blo) & (ab < bhi)
        nb = int(np.sum(sb))
        n_ast = scan['gb_in']['ast5'][j] - sc06_15 * scan['gb_bg']['ast5'][j]
        n_g_nq = scan['gb_in']['ggal_noqso'][j] - sc06_15 * scan['gb_bg']['ggal_noqso'][j]
        n_g_ov = scan['gb_in']['ggal_overlap_qso'][j] - sc06_15 * scan['gb_bg']['ggal_overlap_qso'][j]
        n_g_old = scan['gb_in']['ggal_old'][j] - sc06_15 * scan['gb_bg']['ggal_old'][j]
        n_cf5 = scan['gb_in']['cf_pg05'][j] - sc06_15 * scan['gb_bg']['cf_pg05'][j]
        n_dsc = scan['gb_in']['dsc08'][j] - sc06_15 * scan['gb_bg']['dsc08'][j]
        n_loc = float(np.sum(is_local_excl_both[sb]))
        census_by_glat[f'{blo}-{bhi}'] = {
            'N': nb,
            'frac_matched_06': float(np.mean(matched06[sb])),
            'frac_astrom_5_net': float(n_ast / nb),
            'frac_ggal_noqso_net': float(n_g_nq / nb),
            'frac_ggal_noqso_pur_nonAGN': float(pi_noqso_nonAGN * n_g_nq / nb),
            'frac_ggal_overlap_qso_net': float(n_g_ov / nb),
            'frac_ggal_old_BIASED_net': float(n_g_old / nb),
            'frac_cf_puregal_05_net': float(n_cf5 / nb),
            'frac_cf_puregal_05_pur_nonAGN': float(pi_cfpg05_nonAGN * n_cf5 / nb),
            'frac_local': float(n_loc / nb),
            'frac_unbiased_pur_nonAGN': float((n_ast + pi_noqso_nonAGN * n_g_nq + n_loc) / nb),
            'frac_dsc_star_08_BIASED_net': float(n_dsc / nb),
        }

    # 7. Component map dipoles & dust-correlation checks
    contam_dipoles = {}
    contam_dust_check = {}
    print('=== COMPONENT MAP DIPOLES & DUST CORRELATIONS ===', flush=True)
    for k, mp in [
        ('astrom_star_5sig_net_06', m_ast5_net),
        ('astrom_star_5sig_net_06_bg20', m_ast5_net_bg20),
        ('astrom_star_5sig_bg_15_30', m_ast5_bg),
        ('astrom_star_5sig_prop06_net', m_ast5_prop06_net),
        ('astrom_star_5sig_raw_2as_TRAP', m_ast5_raw20),
        ('ggal_noqso_net_06', m_ggal_noqso_net),
        ('ggal_noqso_pgal05_net_06', m_ggal_pgal05_net),
        ('ggal_debiased_nonAGN_ov', m_ggal_debiased_ov),
        ('ggal_debiased_nonAGN_qso', m_ggal_debiased_qso),
        ('ggal_debiased_nonQSO_ov', m_ggal_debiased_nonQSO_ov),
        ('ggal_overlap_qso_net_06', m_ggal_overlap_net),
        ('ggal_old_BIASED_net_06', m_ggal_old_net),
        ('cf_puregal_05_net_06', m_cf_pg05_net),
        ('cf_puregal_05_debiased_qso', m_cf_pg05_debiased_qso),
        ('cf_puregal_07_net_06', m_cf_pg07_net),
        ('cf_puregal_soft_net_06', m_cf_pg_soft_net),
        ('local_2mrs_5as_excl', m_loc_excl),
        ('primary_unbiased_pur_nonAGN', m_unb_pur_nonAGN),
        ('dsc_star_08_BIASED_net_06', m_dsc08_net),
        ('gaia_qso_cand_net_06', m_gqso_net),
        ('gaia_matched_06_ecl', m_match06 * w_ecl),
        ('gaia_unmatched_06_ecl', m_unm06 * w_ecl),
        ('ebv_dust', m_dust),
    ]:
        rf = fit_dipole_lstsq(mp, mask64)
        contam_dipoles[k] = summarize_fit(rf)
        if k != 'ebv_dust':
            rd = fit_dipole_lstsq(mp, mask64, templates={'ecl': T_ecl, 'dust': m_dust})
            contam_dust_check[k] = summarize_fit(rd)
            a_d = rd['theta'][-1]; e_d = float(np.sqrt(max(rd['cov'][-1, -1], 0.0)))
            print(f"  {k:30s}: D={rf['D_amp']*1e3:7.2f}+-{rf['sigma_D_amp']*1e3:5.2f}e-3 ({rf['D_lon']:5.1f},{rf['D_lat']:+5.1f}) | "
                  f"+dust: D={rd['D_amp']*1e3:6.2f} a_ebv={a_d:+.3f}+-{e_d:.3f}", flush=True)

    # 8. Dust-extinction diagnostic: matched vs unmatched
    dust_diag = {
        'summary_stats': {
            'matched_06': {'N': int(np.sum(matched06)), 'mean_ebv': float(np.mean(ebv[matched06])), 'median_ebv': float(np.median(ebv[matched06])), 'median_w1': float(np.median(w1[matched06])), 'median_w12': float(np.median(w12[matched06]))},
            'unmatched_06': {'N': int(np.sum(~matched06)), 'mean_ebv': float(np.mean(ebv[~matched06])), 'median_ebv': float(np.median(ebv[~matched06])), 'median_w1': float(np.median(w1[~matched06])), 'median_w12': float(np.median(w12[~matched06]))},
        },
        'fits': {},
    }
    for nm, mp in [('all_cw', m_raw), ('gaia_matched_06', m_match06), ('gaia_unmatched_06', m_unm06)]:
        r0 = fit_dipole_lstsq(mp, mask64, templates={'ecl': T_ecl})
        rd = fit_dipole_lstsq(mp, mask64, templates={'ecl': T_ecl, 'dust': m_dust})
        dust_diag['fits'][nm] = {'ecl_only': summarize_fit(r0), 'ecl_plus_dust': summarize_fit(rd)}

    # 8b. Random-subset template null check (proving alpha ~ 1.2 is NOT a purity test!)
    rng_sub = np.random.default_rng(12345)
    rand_subset_check = {}
    for f_test, lbl in [(0.017026, 'f_1p70pct_old_ggal'), (float(N_ggal_noqso_net / N_tot), 'f_ggal_noqso'), (0.000597, 'f_ast5')]:
        al_list = []
        for _ in range(50):
            m_rnd = rng_sub.binomial(m_raw.astype(np.int64), f_test).astype(np.float64)
            rr = fit_dipole_lstsq(m_raw, mask64, templates={'ecl': T_ecl, 'rand': m_rnd})
            al_list.append(float(rr['theta'][-1]))
        rand_subset_check[lbl] = {
            'f_subset': f_test, 'n_draws': 50,
            'alpha_mean': float(np.mean(al_list)), 'alpha_std': float(np.std(al_list)),
            'alpha_min': float(np.min(al_list)), 'alpha_max': float(np.max(al_list)),
        }
    print('=== RANDOM-SUBSET TEMPLATE ARTIFACT CHECK (50 draws each) ===', flush=True)
    for lbl, rv in rand_subset_check.items():
        print(f"  {lbl:22s} (f={100*rv['f_subset']:.3f}%): alpha = {rv['alpha_mean']:.3f} +- {rv['alpha_std']:.3f} [{rv['alpha_min']:.3f}, {rv['alpha_max']:.3f}]", flush=True)

    # 9. Dipole refits (purity-accounted primary + sensitivity variants + explicit ablations)
    D_base_fit = fit_dipole_lstsq(m_raw * w_ecl, mask64)
    D_base = D_base_fit['D_vec']

    def reecl(m_in_):
        return m_in_ * ecliptic_linear_weight(elon, elat, mask64, 64, m_in_)['weight_map']

    variants = {
        'raw_no_ecl': (m_raw, None, 1, None),
        'baseline_ecl_MD': (m_raw * w_ecl, None, 1, None),
        'baseline_ecl_MDQ': (m_raw * w_ecl, None, 2, None),
        'baseline_ecl_MDQO': (m_raw * w_ecl, None, 3, None),
        'baseline_ecl_tmpl': (m_raw, {'ecl': T_ecl}, 1, None),
        'baseline_plus_dust': (m_raw, {'ecl': T_ecl, 'dust': m_dust}, 1, None),
        # Individual components
        'sub_ast5_net_reEcl': (reecl(m_raw - m_ast5_net), None, 1, None),
        'sub_ast5_net_bg20_reEcl': (reecl(m_raw - m_ast5_net_bg20), None, 1, None),
        'sub_ast5_prop06_net_reEcl': (reecl(m_raw - m_ast5_prop06_net), None, 1, None),
        'sub_local_5as_excl_reEcl': (reecl(m_raw - m_loc_excl), None, 1, None),
        'sub_ggal_noqso_pur_nonAGN_reEcl': (reecl(m_raw - pi_noqso_nonAGN * m_ggal_noqso_net), None, 1, None),
        'sub_ggal_noqso_debiased_ov_reEcl': (reecl(m_raw - m_ggal_debiased_ov), None, 1, None),
        'sub_ggal_noqso_debiased_qso_reEcl': (reecl(m_raw - m_ggal_debiased_qso), None, 1, None),
        'sub_ggal_noqso_pur_nonQSO_reEcl': (reecl(m_raw - pi_noqso_nonQSO * m_ggal_noqso_net), None, 1, None),
        'sub_ggal_noqso_raw_reEcl': (reecl(m_raw - m_ggal_noqso_net), None, 1, None),
        'sub_ggal_noqso_pgal05_pur_reEcl': (reecl(m_raw - pi_pgal05_nonAGN * m_ggal_pgal05_net), None, 1, None),
        'sub_ggal_noqso_pgal05_raw_reEcl': (reecl(m_raw - m_ggal_pgal05_net), None, 1, None),
        # Combined purity-accounted variants
        'sub_unbiased_pur_nonAGN_reEcl': (reecl(m_raw - m_unb_pur_nonAGN), None, 1, None),
        'sub_unbiased_pur_nonAGN_MDQ': (reecl(m_raw - m_unb_pur_nonAGN), None, 2, None),
        'sub_unbiased_pur_nonAGN_MDQO': (reecl(m_raw - m_unb_pur_nonAGN), None, 3, None),
        'sub_unbiased_pur_nonAGN_plus_dust': (m_raw - m_unb_pur_nonAGN, {'ecl': T_ecl, 'dust': m_dust}, 1, None),
        'sub_unbiased_debiased_nonAGN_ov_reEcl': (reecl(m_raw - m_unb_debiased_nonAGN), None, 1, None),
        'sub_unbiased_debiased_nonAGN_qso_reEcl': (reecl(m_raw - m_unb_debiased_nonAGN_qso), None, 1, None),
        'sub_unbiased_pur_nonQSO_reEcl': (reecl(m_raw - m_unb_pur_nonQSO), None, 1, None),
        'sub_unbiased_noqso_raw_reEcl': (reecl(m_raw - m_unb_noqso_raw), None, 1, None),
        # Pure-morphology coordinate-free HGBT (zero DSC prior!)
        'sub_cf_puregal_05_pur_reEcl': (reecl(m_raw - m_unb_cf_pg05_pur), None, 1, None),
        'sub_cf_puregal_05_raw_reEcl': (reecl(m_raw - m_ast5_net - m_cf_pg05_net - m_loc_excl), None, 1, None),
        'sub_cf_puregal_07_raw_reEcl': (reecl(m_raw - m_ast5_net - m_cf_pg07_net - m_loc_excl), None, 1, None),
        # Joint template regressions (reported with explicit caveat on binomial-subset alpha~1.2)
        'tmpl_ecl_ast5net_ggalnoqso_loc': (m_raw, {'ecl': T_ecl, 'ast5_net': m_ast5_net, 'ggal_noqso_net': m_ggal_noqso_net, 'loc': m_loc_excl}, 1, None),
        'tmpl_ecl_ast5net_ggalnoqso_loc_dust': (m_raw, {'ecl': T_ecl, 'ast5_net': m_ast5_net, 'ggal_noqso_net': m_ggal_noqso_net, 'loc': m_loc_excl, 'dust': m_dust}, 1, None),
        'tmpl_ecl_ast5net_cfpg05_loc': (m_raw, {'ecl': T_ecl, 'ast5_net': m_ast5_net, 'cf_pg05_net': m_cf_pg05_net, 'loc': m_loc_excl}, 1, None),
        # Matched / unmatched splits
        'gaia_qso_cand_06_ecl': (reecl(m_gqso_06), None, 1, None),
        'gaia_matched_06_ecl': (reecl(m_match06), None, 1, None),
        'gaia_matched_06_plus_dust': (m_match06, {'ecl': T_ecl, 'dust': m_dust}, 1, None),
        'gaia_unmatched_06_ecl': (reecl(m_unm06), None, 1, None),
        'gaia_unmatched_06_plus_dust': (m_unm06, {'ecl': T_ecl, 'dust': m_dust}, 1, None),
        # Explicit ablations / traps
        'ABLATION_sub_ggal_old_QSO_CONTAM': (reecl(m_raw - m_unb_old_BIASED), None, 1, None),
        'ABLATION_sub_ast5_raw_2as_CHANCE_TRAP': (reecl(m_raw - m_ast5_raw20), None, 1, None),
        'ABLATION_sub_dsc08_net_06_BIASED': (reecl(m_raw - m_dsc08_net), None, 1, None),
        'ABLATION_sub_dsc08_raw_2as_BIASED': (reecl(m_raw - m_dsc08_raw20), None, 1, None),
    }

    dipole_refits = {}
    print('=== REVISED DIPOLE REFITS (Nside=64, r_match=0.6" uncensored net) ===', flush=True)
    for vname, (ymap, tmpls, lmx, wts) in variants.items():
        rf = fit_dipole_lstsq(ymap, mask64, weights=wts, templates=tmpls, lmax=lmx)
        ds_ = summarize_fit(rf)
        ds_['delta_D_vec_vs_base'] = [float(x) for x in (rf['D_vec'] - D_base)]
        ds_['delta_D_amp_vs_base'] = float(rf['D_amp'] - np.linalg.norm(D_base))
        ds_['delta_D_norm_vs_base'] = float(np.linalg.norm(rf['D_vec'] - D_base))
        dipole_refits[vname] = ds_
        print(f"  {vname:40s}: D={rf['D_amp']*1e3:6.3f}+-{rf['sigma_D_amp']*1e3:.3f} "
              f"(dD={ds_['delta_D_amp_vs_base']*1e3:+6.3f}, |dD|={ds_['delta_D_norm_vs_base']*1e3:5.3f}) "
              f"({rf['D_lon']:5.1f},{rf['D_lat']:+5.1f}) sepCMB={ds_['sep_CMB_deg']:4.1f}", flush=True)

    # 10. Panwar+24 color-bin dipoles (before / after revised purity-corrected net / matched / unmatched)
    color_bins_ba = {}
    for bname, clo, chi in COLOR_BINS:
        sb = (w12 >= clo) & (w12 < chi)
        mb = binc(sb.astype(float))
        if bname in scan['maps_cb_ast5_in']:
            ma_net = scan['maps_cb_ast5_in'][bname] - sc06_15 * scan['maps_cb_ast5_bg'][bname]
            mg_net = scan['maps_cb_ggal_in'][bname] - sc06_15 * scan['maps_cb_ggal_bg'][bname]
            ml_b = binc((sb & is_local_excl_both).astype(float))
            mc = mb - ma_net - pi_noqso_nonAGN * mg_net - ml_b
        else:
            mc = mb - binc((sb & (is_ast5_06_n | is_local_excl_both)).astype(float)) - pi_noqso_nonAGN * binc((sb & is_ggal_noqso_06_n).astype(float))
        mm = binc((sb & matched06 & (~is_ast5_06_n) & (~is_ggal_noqso_06_n) & (~is_local_excl_both)).astype(float))
        mu = binc((sb & (~matched06)).astype(float))
        eb_b = ecliptic_linear_weight(elon, elat, mask64, 64, mb)
        rb = fit_dipole_lstsq(mb * eb_b['weight_map'], mask64)
        rc = fit_dipole_lstsq(reecl(mc), mask64)
        rm = fit_dipole_lstsq(reecl(mm), mask64)
        ru = fit_dipole_lstsq(reecl(mu), mask64)
        entry = {
            'N_before': int(np.sum(mb[good64])),
            'N_after_unbiased': float(np.sum(mc[good64])),
            'rel_ecl_slope_per_deg': float(eb_b['slope_deg2_per_deg'] / eb_b['intercept_deg2']),
            'before': summarize_fit(rb),
            'after_unbiased': summarize_fit(rc),
            'gaia_matched_clean': summarize_fit(rm),
            'gaia_unmatched': summarize_fit(ru),
        }
        if bname in ('0.8-1.1', '1.1-1.4', '>=1.4'):
            entry['before_plus_dust'] = summarize_fit(fit_dipole_lstsq(mb, mask64, templates={'ecl': T_ecl, 'dust': m_dust}))
            entry['matched_plus_dust'] = summarize_fit(fit_dipole_lstsq(mm, mask64, templates={'ecl': T_ecl, 'dust': m_dust}))
            entry['unmatched_plus_dust'] = summarize_fit(fit_dipole_lstsq(mu, mask64, templates={'ecl': T_ecl, 'dust': m_dust}))
        color_bins_ba[bname] = entry

    # 11. Pseudo-C_l power spectra (lmax=95)
    mb_e = m_raw * w_ecl
    mc_e = (m_raw - m_unb_pur_nonAGN) * ecl_primary['weight_map']
    db = (mb_e / np.mean(mb_e[good64])) - 1.0
    dc = (mc_e / np.mean(mc_e[good64])) - 1.0
    da = (m_ast5_net / max(np.mean(m_ast5_net[good64]), 1e-12)) - 1.0
    dg = (m_ggal_noqso_net / max(np.mean(m_ggal_noqso_net[good64]), 1e-12)) - 1.0
    dbg = (m_ast5_bg / max(np.mean(m_ast5_bg[good64]), 1e-12)) - 1.0
    pcl_b = estimate_cutsky_pseudo_cl(db, mask64, lmax=95)
    pcl_c = estimate_cutsky_pseudo_cl(dc, mask64, lmax=95)
    pcl_a = estimate_cutsky_pseudo_cl(da, mask64, lmax=95)
    pcl_g = estimate_cutsky_pseudo_cl(dg, mask64, lmax=95)
    pcl_bg = estimate_cutsky_pseudo_cl(dbg, mask64, lmax=95)
    cl_sn_b = 4.0 * np.pi * fsky64 / np.sum(m_raw[good64])
    cl_sn_c = 4.0 * np.pi * fsky64 / np.sum((m_raw - m_unb_pur_nonAGN)[good64])
    pseudo_cl = {
        'lmax': 95,
        'C_SN_before': float(cl_sn_b),
        'C_SN_after_unbiased': float(cl_sn_c),
        'before': pcl_b.tolist(),
        'after_unbiased': pcl_c.tolist(),
        'astrom_star_5sig_net': pcl_a.tolist(),
        'astrom_star_5sig_bg_15_30': pcl_bg.tolist(),
        'ggal_noqso_net': pcl_g.tolist(),
    }

    # 12. Converged C_l & Bashir+25 S0-S5 significance (fast precomputed basis!)
    lmax64 = 3 * 64 - 1
    cl_lcdm_norsd = compute_catwise_cl(lmax=lmax64, nz=1500, nk=750, kmax=0.15, include_rsd=False)
    cl_lcdm_rsd = compute_catwise_cl(lmax=lmax64, nz=1500, nk=750, kmax=0.15, include_rsd=True)
    cl_lcdm_rsd_half = compute_catwise_cl(lmax=60, nz=750, nk=375, kmax=0.15, include_rsd=True)
    cl_quad_maxrel = float(np.max(np.abs(cl_lcdm_rsd[1:61] - cl_lcdm_rsd_half[1:61]) / np.maximum(cl_lcdm_rsd[1:61], 1e-30)))

    cl_b25_cal = np.maximum(cl_lcdm_rsd, 0.0) * (1.07 * cl_sn_b / max(cl_lcdm_rsd[3], 1e-12))
    cl_data_sub = np.maximum(pcl_c - cl_sn_c, 0.0)
    cl_data_smooth = np.zeros(lmax64 + 1)
    med_tail = float(np.median(cl_data_sub[15:65]))
    cl_data_smooth[2:96] = cl_data_sub[2:96]
    cl_data_smooth[96:] = med_tail

    cl_dict = {
        'LCDM_noRSD': cl_lcdm_norsd,
        'LCDM_RSD': cl_lcdm_rsd,
        'Bashir25_C3cal': cl_b25_cal,
        'Data_pseudoCl': cl_data_smooth,
    }
    cov_basis = precompute_harmonic_cov_basis(64, mask64, cl_dict, lmax_proj=128)
    D_kin = kinematic_dipole_vec(x=1.7, alpha=1.26, beta=CMB_BETA)
    n_tot_b = float(np.sum(m_raw[good64]))

    p_specs = [
        ('bashir_lit_ref_15p54', 15.54e-3, 1_355_352.0, None),
        ('baseline_ecl_MD', dipole_refits['baseline_ecl_MD']['D_amp'], n_tot_b, None),
        ('sub_ast5_net_reEcl', dipole_refits['sub_ast5_net_reEcl']['D_amp'], float(np.sum((m_raw - m_ast5_net)[good64])), None),
        ('sub_ggal_noqso_pur_nonAGN_reEcl', dipole_refits['sub_ggal_noqso_pur_nonAGN_reEcl']['D_amp'], float(np.sum((m_raw - pi_noqso_nonAGN * m_ggal_noqso_net)[good64])), None),
        ('sub_unbiased_pur_nonAGN_reEcl', dipole_refits['sub_unbiased_pur_nonAGN_reEcl']['D_amp'], float(np.sum((m_raw - m_unb_pur_nonAGN)[good64])), None),
        ('sub_unbiased_debiased_nonAGN_ov_reEcl', dipole_refits['sub_unbiased_debiased_nonAGN_ov_reEcl']['D_amp'], float(np.sum((m_raw - m_unb_debiased_nonAGN)[good64])), None),
        ('sub_unbiased_debiased_nonAGN_qso_reEcl', dipole_refits['sub_unbiased_debiased_nonAGN_qso_reEcl']['D_amp'], float(np.sum((m_raw - m_unb_debiased_nonAGN_qso)[good64])), None),
        ('sub_unbiased_pur_nonQSO_reEcl', dipole_refits['sub_unbiased_pur_nonQSO_reEcl']['D_amp'], float(np.sum((m_raw - m_unb_pur_nonQSO)[good64])), None),
        ('sub_unbiased_noqso_raw_reEcl', dipole_refits['sub_unbiased_noqso_raw_reEcl']['D_amp'], float(np.sum((m_raw - m_unb_noqso_raw)[good64])), None),
        ('sub_cf_puregal_05_pur_reEcl', dipole_refits['sub_cf_puregal_05_pur_reEcl']['D_amp'], float(np.sum((m_raw - m_unb_cf_pg05_pur)[good64])), None),
        ('sub_cf_puregal_05_raw_reEcl', dipole_refits['sub_cf_puregal_05_raw_reEcl']['D_amp'], float(np.sum((m_raw - m_ast5_net - m_cf_pg05_net - m_loc_excl)[good64])), None),
        ('tmpl_ecl_ast5net_ggalnoqso_loc', dipole_refits['tmpl_ecl_ast5net_ggalnoqso_loc']['D_amp'], n_tot_b, {'ast5_net': m_ast5_net, 'ggal_noqso_net': m_ggal_noqso_net, 'loc': m_loc_excl}),
        ('gaia_matched_06_ecl', dipole_refits['gaia_matched_06_ecl']['D_amp'], float(np.sum(m_match06[good64])), None),
        ('gaia_unmatched_06_ecl', dipole_refits['gaia_unmatched_06_ecl']['D_amp'], float(np.sum(m_unm06[good64])), None),
        ('ABLATION_sub_ggal_old_QSO_CONTAM', dipole_refits['ABLATION_sub_ggal_old_QSO_CONTAM']['D_amp'], float(np.sum((m_raw - m_unb_old_BIASED)[good64])), None),
        ('ABLATION_sub_ast5_raw_2as_CHANCE_TRAP', dipole_refits['ABLATION_sub_ast5_raw_2as_CHANCE_TRAP']['D_amp'], float(np.sum((m_raw - m_ast5_raw20)[good64])), None),
        ('ABLATION_sub_dsc08_net_06_BIASED', dipole_refits['ABLATION_sub_dsc08_net_06_BIASED']['D_amp'], float(np.sum((m_raw - m_dsc08_net)[good64])), None),
    ]
    pvalues = {}
    print('=== BASHIR+25 HYPOTHESIS TESTS (2e6 direct MC + exact IS tail) ===', flush=True)
    for pname, dobs, ntt, tmpls in p_specs:
        pv = compute_all_scenarios(dobs, D_kin, 64, mask64, ntt, cl_dict, cov_basis=cov_basis, n_sims=2_000_000, templates=tmpls)
        pvalues[pname] = pv
        print(f"  {pname:40s}: D={dobs*1e3:6.3f} | S0={pv['S0']['sigma']:.2f} | "
              f"RSD S1={pv['LCDM_RSD']['S1']['sigma']:.2f} S3={pv['LCDM_RSD']['S3']['sigma']:.2f} | "
              f"B25 S1={pv['Bashir25_C3cal']['S1']['sigma']:.2f} S2={pv['Bashir25_C3cal']['S2']['sigma']:.2f} S3={pv['Bashir25_C3cal']['S3']['sigma']:.2f} S5={pv['Bashir25_C3cal']['S5']['sigma']:.2f} | "
              f"DataCl S1={pv['Data_pseudoCl']['S1']['sigma']:.2f}", flush=True)

    # 13. Well-defined marginalized contamination-uncertainty probabilities (Gaia-stratified 13.03%!)
    f_mat_sky = float(census['gaia_matched_06_nearest']['frac'])
    f_unm_sky = float(census['gaia_unmatched_06_nearest']['frac'])
    strat_bounds = compute_gaia_stratified_bounds(s82_cal, f_mat_sky, f_unm_sky)
    mc_models, Dg_deb_mean = run_stratified_marginalized_suite(
        D_base=D_base, D_kin=D_kin, mask64=mask64, fsky64=fsky64, N_tot=N_tot,
        cov_basis=cov_basis,
        m_ast5_net=m_ast5_net, m_ast5_bg=m_ast5_bg,
        m_ggal_noqso_net=m_ggal_noqso_net, m_ggal_overlap_net=m_ggal_overlap_net,
        m_cf_pg05_net=m_cf_pg05_net, m_loc_excl=m_loc_excl,
        m_unm06_ecl=m_unm06 * w_ecl,
        pi_noqso_nonAGN=pi_noqso_nonAGN, pi_noqso_nonQSO=pi_noqso_nonQSO,
        pi_cfpg05_nonAGN=pi_cfpg05_nonAGN,
        k_noqso_nonAGN=k_noqso_nonAGN, n_noqso_spec=n_noqso_spec,
        s82_cal=s82_cal, strat_bounds=strat_bounds, M_MC=200_000,
    )
    fit_ast5_net = fit_dipole_lstsq(m_ast5_net, mask64)
    fit_ast5_bg = fit_dipole_lstsq(m_ast5_bg, mask64)
    fit_ggal_noqso = fit_dipole_lstsq(m_ggal_noqso_net, mask64)
    fit_cf_pg05 = fit_dipole_lstsq(m_cf_pg05_net, mask64)
    fit_loc = fit_dipole_lstsq(m_loc_excl, mask64)
    f_star_floor = float(np.sum(m_ast5_net[good64]) / N_tot)
    f_ggal_noqso_raw = float(N_ggal_noqso_net / N_tot)
    f_gal_floor_nonAGN = float(pi_noqso_nonAGN * f_ggal_noqso_raw)
    f_gal_floor_nonQSO = float(pi_noqso_nonQSO * f_ggal_noqso_raw)
    f_gal_floor_cf_nonAGN = float(pi_cfpg05_nonAGN * N_cf_pg05_net / N_tot)
    f_loc_fixed = float(np.sum(m_loc_excl[good64]) / N_tot)
    D_s_vec = fit_ast5_net['D_vec']
    D_bg_vec = fit_ast5_bg['D_vec']
    D_gnq_vec = fit_ggal_noqso['D_vec']
    D_cf5_vec = fit_cf_pg05['D_vec']
    D_loc_vec = fit_loc['D_vec']
    rng = np.random.default_rng(42)

    # Exact f_req stress tests (including revised galaxy dipoles!)
    D_excess = D_base - D_kin
    u_ex = D_excess / np.linalg.norm(D_excess)
    D_aligned_unit = u_ex
    stress = {'f_req_to_reach_Dkin_7p21': {}, 'curves': {}, 'angles_to_D_excess_deg': {}}
    for cname, dcv in [
        ('measured_ast5_net', D_s_vec),
        ('measured_MW_foreground_bg_15_30', D_bg_vec),
        ('measured_ggal_noqso_net', D_gnq_vec),
        ('measured_ggal_debiased_nonAGN', Dg_deb_mean),
        ('measured_cf_puregal_05_net', D_cf5_vec),
        ('maximally_aligned_unit_D1', D_aligned_unit),
    ]:
        cl, cb = vec2dir(dcv)
        ang_ex = float(np.rad2deg(np.arccos(np.clip(np.dot(dcv / np.linalg.norm(dcv), u_ex), -1.0, 1.0))))
        freq, dmin, fmin = solve_f_req(D_base, dcv, D_target=float(np.linalg.norm(D_kin)))
        stress['angles_to_D_excess_deg'][cname] = ang_ex
        stress['f_req_to_reach_Dkin_7p21'][cname] = {
            'D_c_amp': float(np.linalg.norm(dcv)), 'D_c_lon': float(cl), 'D_c_lat': float(cb),
            'angle_to_D_excess_deg': ang_ex,
            'f_req': freq, 'D_min_along_ray': dmin, 'f_at_D_min': fmin,
        }
        pts = []
        for f_inv in (0.0, 0.0027, 0.005, 0.010, 0.015, 0.020, 0.030, 0.050):
            dc = (D_base - f_inv * dcv) / (1.0 - f_inv)
            da_ = float(np.linalg.norm(dc))
            dl_, db_ = vec2dir(dc)
            pts.append({'f': f_inv, 'D_clean_amp': da_, 'delta_D_amp': float(da_ - np.linalg.norm(D_base)), 'lon': float(dl_), 'lat': float(db_)})
        stress['curves'][cname] = pts
        print(f"Stress [{cname:32s}]: |Dc|={np.linalg.norm(dcv):.3f} ({cl:.1f},{cb:+.1f}), ang_ex={ang_ex:.1f}deg, f_req={freq}, D_min={dmin*1e3:.2f}e-3 @ f={fmin:.3f}", flush=True)

    # 14. Galactic latitude cuts & N/S hemispheres
    galcut_tests = {}
    mk_tbl = read_fits_table(os.path.join(data_dir, 'exclude_master_revised.fits'))
    b20 = np.load(os.path.join(data_dir, 'cw_s21_b20_lite.npz'))
    mk_b20 = build_secrest_mask(64, mk_tbl, galcut=20.0)
    pix_b20 = ang2pix_ring(64, b20['l'], b20['b'])
    m_b20 = np.bincount(pix_b20, minlength=npix64).astype(np.float64)
    eb_b20 = ecliptic_linear_weight(b20['elon'], b20['elat'], mk_b20, 64, m_b20)
    rb_b20 = fit_dipole_lstsq(m_b20 * eb_b20['weight_map'], mk_b20)
    galcut_tests['b_gt_20_no_gaia'] = {
        'fsky': float(np.mean(mk_b20)), 'N_before': int(np.sum(m_b20[mk_b20 > 0])),
        'before': summarize_fit(rb_b20), 'note': 'Gaia DR3 cross-match covers |b| >= 30 deg only.',
    }
    _, pb64 = pix2ang_ring(64)
    for gname, sel_pix in [
        ('b_gt_30', np.abs(pb64) >= 30.0),
        ('b_gt_40', np.abs(pb64) >= 40.0),
        ('b_gt_50', np.abs(pb64) >= 50.0),
        ('b_30_to_45', (np.abs(pb64) >= 30.0) & (np.abs(pb64) < 45.0)),
        ('b_45_to_90', np.abs(pb64) >= 45.0),
    ]:
        mg = mask64 * sel_pix.astype(float)
        eb = ecliptic_linear_weight(elon, elat, mg, 64, m_raw)
        ec = ecliptic_linear_weight(elon, elat, mg, 64, m_raw - m_unb_pur_nonAGN)
        rb = fit_dipole_lstsq(m_raw * eb['weight_map'], mg)
        rc = fit_dipole_lstsq((m_raw - m_unb_pur_nonAGN) * ec['weight_map'], mg)
        galcut_tests[gname] = {
            'fsky': float(np.mean(mg)),
            'N_before': int(np.sum(m_raw[mg > 0])),
            'N_after': float(np.sum((m_raw - m_unb_pur_nonAGN)[mg > 0])),
            'before': summarize_fit(rb),
            'after_unbiased': summarize_fit(rc),
        }
    hemisphere_sym = {}
    for hname, hsel in [('North_b_ge_30', pb64 >= 30.0), ('South_b_le_-30', pb64 <= -30.0)]:
        mh = good64 & hsel
        nr = float(np.sum(m_raw[mh]))
        hemisphere_sym[hname] = {
            'npix': int(np.sum(mh)), 'N_raw': nr,
            'mean_density_per_pix': float(np.mean(m_raw[mh])),
            'mean_ebv': float(np.mean(m_dust[mh])),
            'frac_ast5_net': float(np.sum(m_ast5_net[mh]) / nr),
            'frac_ggal_noqso_net': float(np.sum(m_ggal_noqso_net[mh]) / nr),
            'frac_ggal_noqso_pur_nonAGN': float(pi_noqso_nonAGN * np.sum(m_ggal_noqso_net[mh]) / nr),
            'frac_ggal_old_BIASED_net': float(np.sum(m_ggal_old_net[mh]) / nr),
            'frac_cf_puregal_05_net': float(np.sum(m_cf_pg05_net[mh]) / nr),
            'frac_dsc08_net_BIASED': float(np.sum(m_dsc08_net[mh]) / nr),
            'frac_matched_06': float(np.sum(m_match06[mh]) / nr),
        }

    # 15. Complete convergence checks (using revised purity-corrected ggal_noqso!)
    conv = {
        'cl_quadrature_maxrel_l1_60': cl_quad_maxrel,
        'nside_fixed_mask': {},
        'nside_native_mask': {},
        'r_match_raw_and_net': {},
        'bg_annulus': {},
        'astrom_snr_thr_net': {},
        'lmax_proj': {},
        'n_sims': {},
        'pixel_mc_check': {},
    }
    m32_a_in, m32_a_bg, m32_g_in, m32_g_bg = scan['m32']
    m128_a_in, m128_a_bg, m128_g_in, m128_g_bg = scan['m128']
    for ns, p_ns, ma_i, ma_b, mg_i, mg_b in [
        (32, pix32, m32_a_in, m32_a_bg, m32_g_in, m32_g_bg),
        (64, pix64, m_ast5_in, m_ast5_bg, m_in['ggal_noqso'], m_bg['ggal_noqso']),
        (128, pix128, m128_a_in, m128_a_bg, m128_g_in, m128_g_bg),
    ]:
        npix_ns = nside2npix(ns)
        mr = np.bincount(p_ns, minlength=npix_ns).astype(float)
        ml = np.bincount(p_ns[is_local_excl_both], minlength=npix_ns).astype(float)
        mc = mr - (ma_i - sc06_15 * ma_b) - pi_noqso_nonAGN * (mg_i - sc06_15 * mg_b) - ml
        mk_fix = (ud_grade_ring(mask64, ns) >= 0.999).astype(float) if ns == 32 else ud_grade_ring(mask64, ns)
        eb_f = ecliptic_linear_weight(elon, elat, mk_fix, ns, mr)
        ec_f = ecliptic_linear_weight(elon, elat, mk_fix, ns, mc)
        rb_f = fit_dipole_lstsq(mr * eb_f['weight_map'], mk_fix)
        rc_f = fit_dipole_lstsq(mc * ec_f['weight_map'], mk_fix)
        conv['nside_fixed_mask'][str(ns)] = {
            'fsky': float(np.mean(mk_fix)), 'D_before': float(rb_f['D_amp']), 'D_after': float(rc_f['D_amp']),
            'delta_D': float(rc_f['D_amp'] - rb_f['D_amp']), 'lon_after': float(rc_f['D_lon']), 'lat_after': float(rc_f['D_lat']),
        }
        mk_nat = build_secrest_mask(ns, mk_tbl)
        eb_n = ecliptic_linear_weight(elon, elat, mk_nat, ns, mr)
        ec_n = ecliptic_linear_weight(elon, elat, mk_nat, ns, mc)
        rb_n = fit_dipole_lstsq(mr * eb_n['weight_map'], mk_nat)
        rc_n = fit_dipole_lstsq(mc * ec_n['weight_map'], mk_nat)
        conv['nside_native_mask'][str(ns)] = {
            'fsky': float(np.mean(mk_nat)), 'D_before': float(rb_n['D_amp']), 'D_after': float(rc_n['D_amp']),
            'delta_D': float(rc_n['D_amp'] - rb_n['D_amp']), 'lon_after': float(rc_n['D_lon']), 'lat_after': float(rc_n['D_lat']),
        }

    for r in R_GRID:
        sc_r = annulus_scale(r, R_BG_IN, R_BG_OUT)
        ma_r_raw = scan['maps_ast5_r'][r]
        ma_r_net = ma_r_raw - sc_r * m_ast5_bg
        mg_r_raw = scan['maps_ggal_noqso_r'][r]
        mg_r_net = mg_r_raw - sc_r * m_ggal_noqso_bg
        md_r_raw = scan['maps_dsc08_r'][r]
        rc_ar = fit_dipole_lstsq(reecl(m_raw - ma_r_raw), mask64)
        rc_an = fit_dipole_lstsq(reecl(m_raw - ma_r_net), mask64)
        rc_un = fit_dipole_lstsq(reecl(m_raw - ma_r_net - pi_noqso_nonAGN * mg_r_net - m_loc_excl), mask64)
        conv['r_match_raw_and_net'][str(r)] = {
            'bg_scale': sc_r,
            'ast5_raw': float(np.sum(ma_r_raw[good64])),
            'ast5_bg_exp': float(sc_r * np.sum(m_ast5_bg[good64])),
            'ast5_net': float(np.sum(ma_r_net[good64])),
            'ggal_noqso_raw': float(np.sum(mg_r_raw[good64])),
            'ggal_noqso_net': float(np.sum(mg_r_net[good64])),
            'dsc08_raw_BIASED': float(np.sum(md_r_raw[good64])),
            'D_after_ast5_raw': float(rc_ar['D_amp']),
            'D_after_ast5_net': float(rc_an['D_amp']),
            'dD_ast5_net_vs_base': float(rc_an['D_amp'] - np.linalg.norm(D_base)),
            'D_after_unbiased_pur_net': float(rc_un['D_amp']),
            'dD_unbiased_pur_net_vs_base': float(rc_un['D_amp'] - np.linalg.norm(D_base)),
        }

    conv['bg_annulus'] = {
        '1.5_to_3.0': {'ast5_net': census['astrom_star_5sig_net_06']['net'], 'D_after_ast5': dipole_refits['sub_ast5_net_reEcl']['D_amp']},
        '2.0_to_3.0': {'ast5_net': census['astrom_star_5sig_net_06_bg20']['net'], 'D_after_ast5': dipole_refits['sub_ast5_net_bg20_reEcl']['D_amp']},
    }

    for s in SNR_GRID:
        ma_s_net = scan['maps_ast_snr_in'][s] - sc06_15 * scan['maps_ast_snr_bg'][s]
        mc_s = m_raw - ma_s_net - pi_noqso_nonAGN * m_ggal_noqso_net - m_loc_excl
        rc_s = fit_dipole_lstsq(reecl(mc_s), mask64)
        conv['astrom_snr_thr_net'][str(s)] = {
            'ast_raw': float(np.sum(scan['maps_ast_snr_in'][s][good64])),
            'ast_net': float(np.sum(ma_s_net[good64])),
            'frac_ast_net': float(np.sum(ma_s_net[good64]) / N_tot),
            'D_after_unbiased_pur_net': float(rc_s['D_amp']),
            'dD_vs_base': float(rc_s['D_amp'] - np.linalg.norm(D_base)),
        }

    n_tot_prim = float(np.sum((m_raw - m_unb_pur_nonAGN)[good64]))
    cl_sn_c0 = 4.0 * np.pi * fsky64 / n_tot_prim
    D_obs_c = dipole_refits['sub_unbiased_pur_nonAGN_reEcl']['D_amp']
    for lmp in (64, 128, 191):
        C_l, _, _, _ = build_estimator_harmonic_cov(64, mask64, cl_b25_cal + cl_sn_c0, lmax_proj=lmp)
        r_l = sample_dipole_pvalues(D_obs_c, D_kin, C_l, n_sims=1_000_000, seed=99)
        conv['lmax_proj'][str(lmp)] = {'diag_std': np.sqrt(np.diag(C_l)).tolist(), 'p_value': r_l['p_value'], 'sigma': r_l['sigma'], 'method': r_l['method']}
    C_ref = cov_basis['C_clus_l2p']['Bashir25_C3cal'] + cl_sn_c0 * cov_basis['C_sn_unit']
    for nsim in (100_000, 1_000_000, 5_000_000):
        rn = sample_dipole_pvalues(D_obs_c, D_kin, C_ref, n_sims=nsim, seed=101)
        conv['n_sims'][str(nsim)] = {'n_exceed': rn['n_exceed'], 'p_value': rn['p_value'], 'sigma': rn['sigma'], 'method': rn['method']}

    v64 = pix2vec_ring(64)[good64]
    X64 = np.column_stack([np.ones(v64.shape[0]), v64])
    Pest = np.linalg.inv(X64.T @ X64) @ X64.T
    lam = (n_tot_prim / v64.shape[0]) * (1.0 + v64 @ D_kin)
    mc_amps = np.empty(5000)
    for i in range(5000):
        th = Pest @ rng.poisson(lam)
        mc_amps[i] = np.linalg.norm(th[1:4] / th[0])
    s0_ex = pvalues['sub_unbiased_pur_nonAGN_reEcl']['S0']
    conv['pixel_mc_check'] = {
        'n_mc': 5000,
        'mc_mean_D': float(mc_amps.mean()), 'mc_std_D': float(mc_amps.std()),
        'exact_mean_D': float(s0_ex['mean_D']), 'exact_std_D': float(s0_ex['std_D']),
    }

    # Vector-mixture linearity check vs exact pixel-space subtraction + re-fitted w_ecl (up to 13.03%!)
    mix_lin_check = {}
    for gname, mg_map, fg_raw_, Dg_v in [
        ('ggal_noqso', m_ggal_noqso_net, f_ggal_noqso_raw, D_gnq_vec),
        ('cf_puregal_05', m_cf_pg05_net, float(N_cf_pg05_net / N_tot), D_cf5_vec),
    ]:
        rows_ml = {}
        for fg_t in (f_gal_floor_nonAGN, strat_bounds['f_gal_s82_gaia_strat_lowz_lt0p3'],
                     s82_cal['true_puregal_frac_s82_spec'], strat_bounds['f_gal_s82_gaia_strat_strict_nonAGN']):
            mc_ = m_raw - m_ast5_net - (fg_t / fg_raw_) * mg_map - m_loc_excl
            Dp_pix = fit_dipole_lstsq(reecl(mc_), mask64)['D_vec']
            Dp_mix = (D_base - f_star_floor * D_s_vec - fg_t * Dg_v - f_loc_fixed * D_loc_vec) / (1.0 - f_star_floor - fg_t - f_loc_fixed)
            rows_ml[f'{100*fg_t:.2f}pct'] = {
                'D_amp_pixel_e3': float(np.linalg.norm(Dp_pix) * 1e3),
                'D_amp_mixture_e3': float(np.linalg.norm(Dp_mix) * 1e3),
                'amp_abs_diff_e3': float(abs(np.linalg.norm(Dp_pix) - np.linalg.norm(Dp_mix)) * 1e3),
                'vec_norm_diff_e3': float(np.linalg.norm(Dp_pix - Dp_mix) * 1e3),
            }
        mix_lin_check[gname] = rows_ml
    conv['vector_mixture_linearity_check'] = mix_lin_check

    # 16. Assemble & save outputs
    results = {
        'meta': {
            'version': 'v4_gaia_stratified_marginalized',
            'N_total_masked': N_tot,
            'fsky64': fsky64,
            'mean_alpha': float(np.nanmean(alpha)),
            'median_w12': float(np.nanmedian(w12)),
            'r_match_fid_arcsec': R_MATCH_FID,
            'bg_annulus_arcsec': [R_BG_IN, R_BG_OUT],
            'bg_scale_06_from_15_30': sc06_15,
            'total_gaia_pairs_3as': scan['total_rows_3as'],
            'galaxy_floors': {
                'f_gal_floor_ggal_noqso_strict_nonAGN': f_gal_floor_nonAGN,
                'f_gal_floor_ggal_noqso_nonQSO': f_gal_floor_nonQSO,
                'f_gal_floor_ggal_noqso_raw': f_ggal_noqso_raw,
                'f_gal_floor_cf_puregal_05_nonAGN': f_gal_floor_cf_nonAGN,
                'f_gal_s82_confirmed_gaia_matched_nonAGN': float(n_puregal_matched_s82 / len(idx_s82)),
                'f_gal_s82_confirmed_lowz_lt0p3_nonAGN': s82_cal['true_puregal_z_lt_0p3_frac_s82_all'],
                'f_gal_s82_confirmed_allz_nonAGN': s82_cal['true_puregal_frac_s82_all'],
                'f_gal_s82_spec_strict_nonAGN': s82_cal['true_puregal_frac_s82_spec'],
                'f_gal_s82_spec_all_galaxy': s82_cal['true_allgal_frac_s82_spec'],
                **strat_bounds,
            },
            'cl_models': {
                'LCDM_noRSD_C1_C2_C3_C25_C26': [float(cl_lcdm_norsd[l]) for l in (1, 2, 3, 25, 26)],
                'LCDM_RSD_C1_C2_C3_C25_C26': [float(cl_lcdm_rsd[l]) for l in (1, 2, 3, 25, 26)],
                'Bashir25_C3cal_C3_clus': float(cl_b25_cal[3]),
                'Bashir25_C3cal_ratio_to_CSN': 1.07,
            },
        },
        'ecliptic_fit_baseline': {k: v for k, v in ecl_base.items() if k not in ('weight_map', 'ecl_template_abs')},
        'ecliptic_fit_primary': {k: v for k, v in ecl_primary.items() if k not in ('weight_map', 'ecl_template_abs')},
        'separation_diagnostics': sep_diag,
        'proper_motion_epoch_check': {
            'n_high_pm_gt100mas_yr_in_3as': scan['n_high_pm_gt100mas_yr'],
            'crossings_0p6_arcsec': scan['pm_cross'],
            'census_prop06_net': census['astrom_star_5sig_prop06_net'],
            'D_ast5_prop06_net': contam_dipoles['astrom_star_5sig_prop06_net'],
            'D_after_prop06_net': dipole_refits['sub_ast5_prop06_net_reEcl'],
        },
        'census': census,
        'census_by_color': census_by_color,
        'census_by_glat': census_by_glat,
        'sdss_s82_calibration': s82_cal,
        'contaminant_dipoles': contam_dipoles,
        'contaminant_dust_check': contam_dust_check,
        'random_subset_template_check': rand_subset_check,
        'dust_diagnostic_matched_vs_unmatched': dust_diag,
        'dipole_refits': dipole_refits,
        'color_bins_before_after': color_bins_ba,
        'pseudo_cl': pseudo_cl,
        'pvalues': pvalues,
        'contamination_uncertainty_marginalized': mc_models,
        'missing_contaminant_stress_tests': stress,
        'galcut_tests': galcut_tests,
        'hemisphere_symmetry': hemisphere_sym,
        'convergence': conv,
    }

    np.savez_compressed(
        os.path.join(out_dir, 'catwise_derived_maps_nside64.npz'),
        mask64=mask64.astype(np.uint8),
        counts_raw=m_raw.astype(np.float32),
        w_ecl=w_ecl.astype(np.float32),
        counts_ast5_in06=m_ast5_in.astype(np.float32),
        counts_ast5_bg15_30=m_ast5_bg.astype(np.float32),
        counts_ast5_net=m_ast5_net.astype(np.float32),
        counts_ggal_noqso_net=m_ggal_noqso_net.astype(np.float32),
        counts_ggal_noqso_bg15_30=m_ggal_noqso_bg.astype(np.float32),
        counts_ggal_debiased_ov=m_ggal_debiased_ov.astype(np.float32),
        counts_ggal_overlap_qso_net=m_ggal_overlap_net.astype(np.float32),
        counts_ggal_old_BIASED_net=m_ggal_old_net.astype(np.float32),
        counts_cf_puregal_05_net=m_cf_pg05_net.astype(np.float32),
        counts_local_2mrs=m_loc_excl.astype(np.float32),
        counts_unbiased_pur_nonAGN=m_unb_pur_nonAGN.astype(np.float32),
        counts_dsc_star_08_net_BIASED=m_dsc08_net.astype(np.float32),
        counts_matched_06=m_match06.astype(np.float32),
        counts_unmatched_06=m_unm06.astype(np.float32),
        ebv_64=m_dust.astype(np.float32),
    )

    rows = []
    for k, v in dipole_refits.items():
        pv = pvalues.get(k, {})
        rows.append({
            'variant': k,
            'D_amp_e3': v['D_amp'] * 1e3,
            'sigma_D_e3': v['sigma_D_amp'] * 1e3,
            'dD_amp_e3': v['delta_D_amp_vs_base'] * 1e3,
            'dD_norm_e3': v['delta_D_norm_vs_base'] * 1e3,
            'l_deg': v['D_lon'],
            'b_deg': v['D_lat'],
            'sep_CMB_deg': v['sep_CMB_deg'],
            'cond': v['cond'],
            'S0_sig': pv['S0']['sigma'] if 'S0' in pv else np.nan,
            'LCDM_RSD_S1_sig': pv['LCDM_RSD']['S1']['sigma'] if 'LCDM_RSD' in pv else np.nan,
            'B25_S1_sig': pv['Bashir25_C3cal']['S1']['sigma'] if 'Bashir25_C3cal' in pv else np.nan,
            'B25_S2_sig': pv['Bashir25_C3cal']['S2']['sigma'] if 'Bashir25_C3cal' in pv else np.nan,
            'B25_S3_sig': pv['Bashir25_C3cal']['S3']['sigma'] if 'Bashir25_C3cal' in pv else np.nan,
            'B25_S5_sig': pv['Bashir25_C3cal']['S5']['sigma'] if 'Bashir25_C3cal' in pv else np.nan,
            'DataCl_S1_sig': pv['Data_pseudoCl']['S1']['sigma'] if 'Data_pseudoCl' in pv else np.nan,
        })
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, 'summary_tables.csv'), index=False)

    with open(os.path.join(out_dir, 'analysis_results.json'), 'w') as f:
        json.dump(results, f, indent=2)
    print(f'COMPLETE in {time.time()-t_start:.1f}s -> {out_dir}/analysis_results.json', flush=True)


def compute_gaia_stratified_bounds(s82_cal, f_mat_sky, f_unm_sky):
    """Exact Gaia-stratified Stripe 82 galaxy & star upper bounds weighting matched/unmatched by full-sky shares."""
    gm = s82_cal['at_0p6_arcsec']['gaia_matched']
    gu = s82_cal['at_0p6_arcsec']['gaia_unmatched']
    rm_na, sem_na, _, _ = wilson_ci(gm['gal_nonAGN'], gm['n_spec'])
    ru_na, seu_na, _, _ = wilson_ci(gu['gal_nonAGN'], gu['n_spec'])
    f_strat_na = float(f_mat_sky * rm_na + f_unm_sky * ru_na)
    f_strat_na_se = float(np.sqrt((f_mat_sky * sem_na) ** 2 + (f_unm_sky * seu_na) ** 2))
    f_strat_loz = float(f_mat_sky * (gm['n_puregal_z_lt_0p3'] / gm['n_spec']) +
                        f_unm_sky * (gu['n_puregal_z_lt_0p3'] / gu['n_spec']))
    f_strat_hiz = float(f_strat_na - f_strat_loz)
    f_strat_mat = float(f_mat_sky * rm_na)
    f_strat_unm = float(f_unm_sky * ru_na)
    f_strat_allg = float(f_mat_sky * (gm['GALAXY'] / gm['n_spec']) + f_unm_sky * (gu['GALAXY'] / gu['n_spec']))
    f_strat_zw0 = float(f_mat_sky * gm['purity_nonAGN_zWarning0'] + f_unm_sky * gu['purity_nonAGN_zWarning0'])
    f_strat_star = float(f_mat_sky * (gm['STAR'] / gm['n_spec']) + f_unm_sky * (gu['STAR'] / gu['n_spec']))
    return {
        'f_gal_s82_gaia_strat_strict_nonAGN': f_strat_na,
        'f_gal_s82_gaia_strat_strict_nonAGN_se': f_strat_na_se,
        'f_gal_s82_gaia_strat_matched_contrib': f_strat_mat,
        'f_gal_s82_gaia_strat_unmatched_contrib': f_strat_unm,
        'f_gal_s82_gaia_strat_lowz_lt0p3': f_strat_loz,
        'f_gal_s82_gaia_strat_hiz_ge0p3': f_strat_hiz,
        'f_gal_s82_gaia_strat_all_galaxy': f_strat_allg,
        'f_gal_s82_gaia_strat_zWarning0': f_strat_zw0,
        'f_star_s82_gaia_strat': f_strat_star,
    }


def run_stratified_marginalized_suite(
    D_base, D_kin, mask64, fsky64, N_tot, cov_basis,
    m_ast5_net, m_ast5_bg, m_ggal_noqso_net, m_ggal_overlap_net,
    m_cf_pg05_net, m_loc_excl, m_unm06_ecl,
    pi_noqso_nonAGN, pi_noqso_nonQSO, pi_cfpg05_nonAGN,
    k_noqso_nonAGN, n_noqso_spec, s82_cal, strat_bounds,
    D1_hiz_rms=3.61252e-3, x_hiz_gal=1.624, alpha_hiz_gal=1.217, M_MC=200_000,
):
    """Recompute all Gaia-stratified (13.03%) single-population & two-population marginalized models."""
    good64 = mask64 > 0
    fit_ast5_net = fit_dipole_lstsq(m_ast5_net, mask64)
    fit_ast5_bg = fit_dipole_lstsq(m_ast5_bg, mask64)
    fit_ggal_noqso = fit_dipole_lstsq(m_ggal_noqso_net, mask64)
    fit_ggal_ov = fit_dipole_lstsq(m_ggal_overlap_net, mask64)
    fit_cf_pg05 = fit_dipole_lstsq(m_cf_pg05_net, mask64)
    fit_loc = fit_dipole_lstsq(m_loc_excl, mask64)
    fit_unm = fit_dipole_lstsq(m_unm06_ecl, mask64)

    f_star_floor = float(np.sum(m_ast5_net[good64]) / N_tot)
    f_ggal_noqso_raw = float(np.sum(m_ggal_noqso_net[good64]) / N_tot)
    f_gal_floor_nonAGN = float(pi_noqso_nonAGN * f_ggal_noqso_raw)
    f_gal_floor_nonQSO = float(pi_noqso_nonQSO * f_ggal_noqso_raw)
    f_gal_floor_cf_nonAGN = float(pi_cfpg05_nonAGN * np.sum(m_cf_pg05_net[good64]) / N_tot)
    f_loc_fixed = float(np.sum(m_loc_excl[good64]) / N_tot)

    f_g_strat = strat_bounds['f_gal_s82_gaia_strat_strict_nonAGN']
    f_g_loz = strat_bounds['f_gal_s82_gaia_strat_lowz_lt0p3']
    f_g_hiz = strat_bounds['f_gal_s82_gaia_strat_hiz_ge0p3']
    f_g_mat = strat_bounds['f_gal_s82_gaia_strat_matched_contrib']
    f_g_unm = strat_bounds['f_gal_s82_gaia_strat_unmatched_contrib']
    f_g_allg = strat_bounds['f_gal_s82_gaia_strat_all_galaxy']
    f_g_unstrat = float(s82_cal['true_puregal_frac_s82_spec'])

    D_s_vec, cov_Ds = fit_ast5_net['D_vec'], fit_ast5_net['cov_D']
    D_bg_vec, cov_Dbg = fit_ast5_bg['D_vec'], fit_ast5_bg['cov_D']
    D_gnq_vec, cov_Dgnq = fit_ggal_noqso['D_vec'], fit_ggal_noqso['cov_D']
    D_ov_vec, cov_Dov = fit_ggal_ov['D_vec'], fit_ggal_ov['cov_D']
    D_cf5_vec, cov_Dcf5 = fit_cf_pg05['D_vec'], fit_cf_pg05['cov_D']
    D_unm_vec, cov_Dunm = fit_unm['D_vec'], fit_unm['cov_D']
    D_loc_vec = fit_loc['D_vec']
    D_kin_hizgal = kinematic_dipole_vec(x=x_hiz_gal, alpha=alpha_hiz_gal)

    rng = np.random.default_rng(42)

    def sample_debiased_gal_dipole(D_S, cov_S, D_qp, cov_qp, k_succ, n_tr, n_draws, rng_):
        pi_d = rng_.beta(k_succ + 0.5, (n_tr - k_succ) + 0.5, size=n_draws)
        ds_ = rng_.multivariate_normal(D_S, cov_S, size=n_draws)
        dq_ = rng_.multivariate_normal(D_qp, cov_qp, size=n_draws)
        return (ds_ - (1.0 - pi_d)[:, None] * dq_) / pi_d[:, None], pi_d

    Dg_deb_sample, _ = sample_debiased_gal_dipole(
        D_gnq_vec, cov_Dgnq, D_ov_vec, cov_Dov, k_noqso_nonAGN, n_noqso_spec, 50_000, rng
    )
    Dg_deb_mean = np.mean(Dg_deb_sample, axis=0)

    c1_clus = (4.0 * np.pi / 9.0) * (0.81e-3 ** 2)
    scenario_defs = [
        ('S0', np.zeros((3, 3)), 0.0),
        ('LCDM_RSD_S1', cov_basis['C_clus_l2p']['LCDM_RSD'], 0.0),
        ('LCDM_RSD_S3', cov_basis['C_clus_l2p']['LCDM_RSD'], 0.81e-3),
        ('B25_S1', cov_basis['C_clus_l2p']['Bashir25_C3cal'], 0.0),
        ('B25_S2', cov_basis['C_clus_l2p']['Bashir25_C3cal'] + c1_clus * cov_basis['C_l1_unit'], 0.0),
        ('B25_S3', cov_basis['C_clus_l2p']['Bashir25_C3cal'], 0.81e-3),
        ('B25_S5', cov_basis['C_clus_l2p']['Bashir25_C3cal'], 1.48e-3),
        ('DataCl_S1', cov_basis['C_clus_l2p']['Data_pseudoCl'], 0.0),
    ]

    def eval_draws(label, meta_dict, f_tot_d, D_cont_d, seed_base):
        Dc = (D_base[None, :] - D_cont_d) / (1.0 - f_tot_d)[:, None]
        Dc_amp = np.linalg.norm(Dc, axis=1)
        d_med = float(np.median(Dc_amp))
        dl_m, db_m = vec2dir(np.median(Dc, axis=0))
        scen_out = {}
        for j_s, (sname, C_cl, al_d) in enumerate(scenario_defs):
            scen_out[sname] = marginalized_contamination_pvalues(
                D_base, D_kin, cov_basis['C_sn_unit'], C_cl, N_tot, fsky64,
                f_tot_d, D_cont_d, aligned_D_clus=al_d,
                n_grid_mc=600_000, n_joint_mc=M_MC, n_is=80_000, seed=seed_base + 10 * (j_s + 1)
            )
        out_m = {
            'label': label,
            **meta_dict,
            'f_loc_fixed': f_loc_fixed,
            'M_draws': M_MC,
            'D_clean_amp_median': d_med,
            'D_clean_amp_16_84': [float(x) for x in np.percentile(Dc_amp, [16, 84])],
            'D_clean_amp_5_95': [float(x) for x in np.percentile(Dc_amp, [5, 95])],
            'D_clean_median_dir_lb': [float(dl_m), float(db_m)],
            'delta_D_amp_median': float(d_med - np.linalg.norm(D_base)),
            'delta_D_amp_16_84': [float(x - np.linalg.norm(D_base)) for x in np.percentile(Dc_amp, [16, 84])],
            'delta_D_amp_5_95': [float(x - np.linalg.norm(D_base)) for x in np.percentile(Dc_amp, [5, 95])],
            'scenarios': scen_out,
        }
        s0, b1, b3, b5 = scen_out['S0'], scen_out['B25_S1'], scen_out['B25_S3'], scen_out['B25_S5']
        print(f"MARG [{label:36s}]: D={d_med*1e3:.3f} [{out_m['D_clean_amp_16_84'][0]*1e3:.3f},{out_m['D_clean_amp_16_84'][1]*1e3:.3f}] | "
              f"p_marg S0={s0['sigma_marg']:.2f} B25 S1={b1['sigma_marg']:.2f} S3={b3['sigma_marg']:.2f} S5={b5['sigma_marg']:.2f} | "
              f"p_fwd S0={s0['sigma_fwd']:.2f} B25 S1={b1['sigma_fwd']:.2f} | p_vec S0={s0['sigma_vec_chi2']:.2f}", flush=True)
        return out_m

    def run_singlepop(label, f_s_range, f_g_range, star_mode, gal_mode, seed_base):
        rng_m = np.random.default_rng(seed_base)
        fc_s = rng_m.uniform(f_s_range[0], f_s_range[1], M_MC)
        fc_g = rng_m.uniform(f_g_range[0], f_g_range[1], M_MC)
        Ds_d = rng_m.multivariate_normal(D_s_vec, cov_Ds, size=M_MC) if star_mode == 'ast5_net' else rng_m.multivariate_normal(D_bg_vec, cov_Dbg, size=M_MC)
        if gal_mode == 'ggal_noqso':
            Dg_d = rng_m.multivariate_normal(D_gnq_vec, cov_Dgnq, size=M_MC)
        elif gal_mode == 'ggal_noqso_debiased_ov':
            Dg_d, _ = sample_debiased_gal_dipole(D_gnq_vec, cov_Dgnq, D_ov_vec, cov_Dov, k_noqso_nonAGN, n_noqso_spec, M_MC, rng_m)
        elif gal_mode == 'cf_puregal_05':
            Dg_d = rng_m.multivariate_normal(D_cf5_vec, cov_Dcf5, size=M_MC)
        else:
            raise ValueError(gal_mode)
        ft = fc_s + fc_g + f_loc_fixed
        dc = fc_s[:, None] * Ds_d + fc_g[:, None] * Dg_d + (f_loc_fixed * D_loc_vec)[None, :]
        return eval_draws(label, {
            'model_type': 'single_population',
            'f_star_range': list(f_s_range), 'f_gal_range': list(f_g_range),
            'star_dipole_model': star_mode, 'gal_dipole_model': gal_mode,
        }, ft, dc, seed_base)

    def run_twopop(label, f_s_range, f_g1_range, f_g2_range, g1_mode, g2_mode, seed_base):
        rng_m = np.random.default_rng(seed_base)
        fc_s = rng_m.uniform(f_s_range[0], f_s_range[1], M_MC)
        fc_g1 = rng_m.uniform(f_g1_range[0], f_g1_range[1], M_MC)
        fc_g2 = rng_m.uniform(f_g2_range[0], f_g2_range[1], M_MC)
        Ds_d = rng_m.multivariate_normal(D_s_vec, cov_Ds, size=M_MC)
        Dg1 = rng_m.multivariate_normal(D_gnq_vec, cov_Dgnq, size=M_MC) if g1_mode == 'ggal_noqso' else rng_m.multivariate_normal(D_cf5_vec, cov_Dcf5, size=M_MC)
        if g2_mode == 'hiz_lcdm_kin':
            Dg2 = D_kin_hizgal[None, :] + rng_m.normal(0.0, D1_hiz_rms / np.sqrt(3.0), size=(M_MC, 3))
        elif g2_mode == 'emp_gaia_unmatched':
            Dg2 = rng_m.multivariate_normal(D_unm_vec, cov_Dunm, size=M_MC)
        else:
            raise ValueError(g2_mode)
        ft = fc_s + fc_g1 + fc_g2 + f_loc_fixed
        dc = fc_s[:, None] * Ds_d + fc_g1[:, None] * Dg1 + fc_g2[:, None] * Dg2 + (f_loc_fixed * D_loc_vec)[None, :]
        return eval_draws(label, {
            'model_type': 'two_population_stratified',
            'f_star_range': list(f_s_range),
            'f_gal_pop1_range': list(f_g1_range), 'f_gal_pop2_range': list(f_g2_range),
            'f_gal_total_max': float(f_g1_range[1] + f_g2_range[1]),
            'star_dipole_model': 'ast5_net', 'gal_pop1_dipole_model': g1_mode, 'gal_pop2_dipole_model': g2_mode,
        }, ft, dc, seed_base)

    print('=== EXACT MARGINALIZED CONTAMINATION-UNCERTAINTY PROBABILITIES (GAIA-STRATIFIED 13.03%) ===', flush=True)
    mc_models = {
        'strat_singlepop_13pct_ggal_noqso': run_singlepop(
            'strat_1pop_0.31-13.03%g_ggal', (f_star_floor, 0.005), (f_gal_floor_nonAGN, f_g_strat),
            'ast5_net', 'ggal_noqso', seed_base=100
        ),
        'strat_twopop_13pct_zsplit_ggal_hizLCDM': run_twopop(
            'strat_2pop_3.29%loz_9.74%hiz_ggal', (f_star_floor, 0.005),
            (f_gal_floor_nonAGN, f_g_loz), (0.0, f_g_hiz), 'ggal_noqso', 'hiz_lcdm_kin', seed_base=200
        ),
        'strat_twopop_13pct_zsplit_cf05_hizLCDM': run_twopop(
            'strat_2pop_3.29%loz_9.74%hiz_cf05', (f_star_floor, 0.005),
            (f_gal_floor_cf_nonAGN, f_g_loz), (0.0, f_g_hiz), 'cf_puregal_05', 'hiz_lcdm_kin', seed_base=300
        ),
        'strat_singlepop_13pct_puremorph_cf05': run_singlepop(
            'strat_1pop_0.58-13.03%g_cf05', (f_star_floor, 0.005), (f_gal_floor_cf_nonAGN, f_g_strat),
            'ast5_net', 'cf_puregal_05', seed_base=400
        ),
        'strat_singlepop_13pct_debiased_dipole': run_singlepop(
            'strat_1pop_13.03%g_debiased_ov', (f_star_floor, 0.005), (f_gal_floor_nonAGN, f_g_strat),
            'ast5_net', 'ggal_noqso_debiased_ov', seed_base=500
        ),
        'strat_mat_unm_13pct_empUnmDip': run_twopop(
            'strat_1.01%mat_12.02%unm_empUnm', (f_star_floor, 0.005),
            (f_gal_floor_nonAGN, f_g_mat), (0.0, f_g_unm), 'ggal_noqso', 'emp_gaia_unmatched', seed_base=600
        ),
        'strat_singlepop_14p9pct_allgal': run_singlepop(
            'strat_1pop_0.46-14.92%g_allgal', (f_star_floor, 0.005), (f_gal_floor_nonQSO, f_g_allg),
            'ast5_net', 'ggal_noqso', seed_base=700
        ),
        'strat_wide_browndwarf_13pct_Dast5': run_singlepop(
            'strat_wide_1.5%s_13.03%g_Dast5', (f_star_floor, 0.015), (f_gal_floor_nonAGN, f_g_strat),
            'ast5_net', 'ggal_noqso', seed_base=800
        ),
        'strat_wide_browndwarf_13pct_Dbg': run_singlepop(
            'strat_wide_1.5%s_13.03%g_DbgMW', (f_star_floor, 0.015), (f_gal_floor_nonAGN, f_g_strat),
            'mw_bg', 'ggal_noqso', seed_base=900
        ),
        'legacy_unstratified_6p77pct_ggal_noqso': run_singlepop(
            'legacy_unstrat_6.77%g_ggal_anchor', (f_star_floor, 0.005), (f_gal_floor_nonAGN, f_g_unstrat),
            'ast5_net', 'ggal_noqso', seed_base=1000
        ),
    }
    return mc_models, Dg_deb_mean


def recompute_marginalized_from_derived(out_dir=None):
    """Offline reproduction of Section 13 (Gaia-stratified 13.03% marginalized models & linearity check)."""
    t0 = time.time()
    if out_dir is None:
        out_dir = os.environ.get('CW_OUT_DIR', os.path.dirname(os.path.abspath(__file__)))
    res_path = os.path.join(out_dir, 'analysis_results.json')
    res = json.load(open(res_path))
    maps = np.load(os.path.join(out_dir, 'catwise_derived_maps_nside64.npz'))

    mask64 = maps['mask64'].astype(np.float64)
    good64 = mask64 > 0
    fsky64 = float(np.mean(good64))
    N_tot = float(np.sum(maps['counts_raw'][good64]))
    lmax64 = 3 * 64 - 1
    cl_sn_b = 4.0 * np.pi * fsky64 / N_tot

    cl_rsd = compute_catwise_cl(lmax=lmax64, nz=1500, nk=750, kmax=0.15, include_rsd=True)
    cl_b25 = np.maximum(cl_rsd, 0.0) * (1.07 * cl_sn_b / max(cl_rsd[3], 1e-12))
    pcl_c = np.array(res['pseudo_cl']['after_unbiased'])
    cl_sn_c = res['pseudo_cl']['C_SN_after_unbiased']
    cl_dsub = np.maximum(pcl_c - cl_sn_c, 0.0)
    cl_data = np.zeros(lmax64 + 1)
    cl_data[2:96] = cl_dsub[2:96]; cl_data[96:] = float(np.median(cl_dsub[15:65]))
    cov_basis = precompute_harmonic_cov_basis(64, mask64, {'LCDM_RSD': cl_rsd, 'Bashir25_C3cal': cl_b25, 'Data_pseudoCl': cl_data}, lmax_proj=128)

    s82_cal = res['sdss_s82_calibration']
    f_mat_sky = float(res['census']['gaia_matched_06_nearest']['frac'])
    f_unm_sky = float(res['census']['gaia_unmatched_06_nearest']['frac'])
    strat_bounds = compute_gaia_stratified_bounds(s82_cal, f_mat_sky, f_unm_sky)

    tab_g = s82_cal['at_0p6_arcsec']['ggal_noqso']
    tab_cf = s82_cal['at_0p6_arcsec']['cf_puregal_05_oof']
    D_base = np.array(res['dipole_refits']['baseline_ecl_MD']['D_vec'])
    D_kin = kinematic_dipole_vec(x=1.7, alpha=1.26, beta=CMB_BETA)

    m_raw = maps['counts_raw'].astype(np.float64)
    w_ecl = maps['w_ecl'].astype(np.float64)
    m_ast5_net = maps['counts_ast5_net'].astype(np.float64)
    m_ast5_bg = maps['counts_ast5_bg15_30'].astype(np.float64)
    m_ggal_noqso_net = maps['counts_ggal_noqso_net'].astype(np.float64)
    m_ggal_overlap_net = maps['counts_ggal_overlap_qso_net'].astype(np.float64)
    m_cf_pg05_net = maps['counts_cf_puregal_05_net'].astype(np.float64)
    m_loc_excl = maps['counts_local_2mrs'].astype(np.float64)
    m_unm06_ecl = maps['counts_unmatched_06'].astype(np.float64) * w_ecl

    mc_models, _ = run_stratified_marginalized_suite(
        D_base=D_base, D_kin=D_kin, mask64=mask64, fsky64=fsky64, N_tot=N_tot,
        cov_basis=cov_basis,
        m_ast5_net=m_ast5_net, m_ast5_bg=m_ast5_bg,
        m_ggal_noqso_net=m_ggal_noqso_net, m_ggal_overlap_net=m_ggal_overlap_net,
        m_cf_pg05_net=m_cf_pg05_net, m_loc_excl=m_loc_excl,
        m_unm06_ecl=m_unm06_ecl,
        pi_noqso_nonAGN=tab_g['purity_puregal_only'],
        pi_noqso_nonQSO=tab_g['purity_nonQSO'],
        pi_cfpg05_nonAGN=tab_cf['purity_puregal_only'],
        k_noqso_nonAGN=tab_g['gal_nonAGN'],
        n_noqso_spec=tab_g['n_spec'],
        s82_cal=s82_cal, strat_bounds=strat_bounds, M_MC=200_000,
    )

    # Also update vector-mixture linearity check up to 13.03% using saved maps
    lon64, lat64 = pix2ang_ring(64)
    elon64, elat64 = galactic_to_ecliptic(lon64, lat64)
    def reecl_pix(m_in_):
        return m_in_ * ecliptic_linear_weight(elon64, elat64, mask64, 64, m_in_)['weight_map']
    f_star_floor = float(np.sum(m_ast5_net[good64]) / N_tot)
    f_loc_fixed = float(np.sum(m_loc_excl[good64]) / N_tot)
    f_ggal_raw = float(np.sum(m_ggal_noqso_net[good64]) / N_tot)
    f_cf_raw = float(np.sum(m_cf_pg05_net[good64]) / N_tot)
    f_gal_floor_nonAGN = float(tab_g['purity_puregal_only'] * f_ggal_raw)
    D_s_vec = fit_dipole_lstsq(m_ast5_net, mask64)['D_vec']
    D_loc_vec = fit_dipole_lstsq(m_loc_excl, mask64)['D_vec']
    D_gnq_vec = fit_dipole_lstsq(m_ggal_noqso_net, mask64)['D_vec']
    D_cf5_vec = fit_dipole_lstsq(m_cf_pg05_net, mask64)['D_vec']
    mix_lin_check = {}
    for gname, mg_map, fg_raw_, Dg_v in [
        ('ggal_noqso', m_ggal_noqso_net, f_ggal_raw, D_gnq_vec),
        ('cf_puregal_05', m_cf_pg05_net, f_cf_raw, D_cf5_vec),
    ]:
        rows_ml = {}
        for fg_t in (f_gal_floor_nonAGN, strat_bounds['f_gal_s82_gaia_strat_lowz_lt0p3'],
                     s82_cal['true_puregal_frac_s82_spec'], strat_bounds['f_gal_s82_gaia_strat_strict_nonAGN']):
            mc_ = m_raw - m_ast5_net - (fg_t / fg_raw_) * mg_map - m_loc_excl
            Dp_pix = fit_dipole_lstsq(reecl_pix(mc_), mask64)['D_vec']
            Dp_mix = (D_base - f_star_floor * D_s_vec - fg_t * Dg_v - f_loc_fixed * D_loc_vec) / (1.0 - f_star_floor - fg_t - f_loc_fixed)
            rows_ml[f'{100*fg_t:.2f}pct'] = {
                'D_amp_pixel_e3': float(np.linalg.norm(Dp_pix) * 1e3),
                'D_amp_mixture_e3': float(np.linalg.norm(Dp_mix) * 1e3),
                'amp_abs_diff_e3': float(abs(np.linalg.norm(Dp_pix) - np.linalg.norm(Dp_mix)) * 1e3),
                'vec_norm_diff_e3': float(np.linalg.norm(Dp_pix - Dp_mix) * 1e3),
            }
        mix_lin_check[gname] = rows_ml

    res['meta']['version'] = 'v4_gaia_stratified_marginalized'
    res['meta']['galaxy_floors'].update(strat_bounds)
    res['contamination_uncertainty_marginalized'] = mc_models
    res['convergence']['vector_mixture_linearity_check'] = mix_lin_check
    with open(res_path, 'w') as f:
        json.dump(res, f, indent=2)
    print(f'Updated {res_path} in {time.time()-t0:.1f}s (vector-mixture linearity up to 13.03% checked!)', flush=True)


if __name__ == '__main__':
    if '--recompute-marginalized-only' in sys.argv:
        recompute_marginalized_from_derived()
    else:
        main()

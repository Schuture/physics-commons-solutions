"""
Complete, self-contained analysis pipeline for PC-006489:
  "Effect of residual stellar and non-quasar contaminants on the CatWISE2020
   dipole amplitude and significance"

Key methodological upgrades in v2:
  - Uncensored Gaia DR3 chance-alignment annulus subtraction directly from ALL
    rows in gaia_chunks/*.csv.gz (zero nearest-neighbor censoring bias!),
    with exact solid-angle annulus scaling and shadowing check.
  - Fiducial r_match = 0.6" (validated by separation density profile & SDSS
    DR16 Stripe 82 ground truth), contrasted directly with r_match = 2.0"
    (chance-alignment trap) and DSC p_star >= 0.8 (Galactic prior trap).
  - Proper-motion epoch propagation check (Delta t = -0.6, -0.4, -1.0 yr).
  - Coordinate-free HGBT trained at r_match = 0.6" with uncensored chance
    subtraction on SDSS DR16 Stripe 82.
  - Dust-extinction (Planck GNILC E(B-V)) matched vs unmatched diagnostic.
  - Fixed-mask and native-mask Nside=32,64,128 convergence + r_match (0.4"-3.0")
    + annulus ([1.5",3.0"] vs [2.0",3.0"]) + SNR threshold + lmax_proj + n_sims.
  - Converged exact Bessel + Kaiser RSD C_l (nz=1500, nk=750, k<=0.15 h/Mpc)
    and exponentially tilted importance sampling (finite p & sigma, zero inf!).
  - Exact missing-contaminant stress tests and f_req bounds.

Outputs (in submission/PC-006489/):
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


def scan_gaia_chunks_uncensored(gaia_dir, cw_ra, cw_dec, cw_glat, cw_w1, cw_w12, pix64,
                                has_inner_06, clf_cf=None, pix32=None, pix128=None):
    """
    Single uncensored pass over ALL rows of gaia_chunk_*.csv.gz (zero nearest-
    neighbor censoring!). Accumulates exact pair counts in inner apertures and
    background annuli [1.5",3.0"] & [2.0",3.0"], separation histograms, color &
    latitude profiles, shadowing check, and proper-motion epoch propagation.
    """
    files = sorted(glob.glob(os.path.join(gaia_dir, 'gaia_chunk_*.csv.gz')))
    npix64 = nside2npix(64)
    n_sep = len(SEP_EDGES) - 1
    n_cb = len(COLOR_BINS)
    n_gb = len(GLAT_BINS)

    # Separation histograms (all pairs, uncensored!)
    sep_hist = {k: np.zeros(n_sep, dtype=np.int64) for k in ('all', 'ast5', 'ast3', 'ggal', 'gqso', 'dsc08', 'cf05')}
    # Shadowing check on [1.5", 3.0"]
    shad_in = {k: 0 for k in ('all', 'ast5', 'ggal', 'gqso', 'dsc08')}
    shad_no = {k: 0 for k in ('all', 'ast5', 'ggal', 'gqso', 'dsc08')}

    # Per-pixel Nside=64 maps (all pairs, uncensored!)
    keys_fid = ('all', 'ast5', 'ast3', 'ggal', 'gqso', 'dsc08', 'cf_soft', 'cf_hard')
    maps_in06 = {k: np.zeros(npix64, dtype=np.float64) for k in keys_fid}
    maps_bg15 = {k: np.zeros(npix64, dtype=np.float64) for k in keys_fid}
    maps_bg20 = {k: np.zeros(npix64, dtype=np.float64) for k in ('all', 'ast5', 'ggal', 'dsc08')}

    # r_match grid maps
    maps_ast5_r = {r: np.zeros(npix64, dtype=np.float64) for r in R_GRID}
    maps_ggal_r = {r: np.zeros(npix64, dtype=np.float64) for r in R_GRID}
    maps_dsc08_r = {r: np.zeros(npix64, dtype=np.float64) for r in R_GRID}

    # SNR grid maps (r <= 0.6" and bg [1.5",3.0"])
    maps_ast_snr_in = {s: np.zeros(npix64, dtype=np.float64) for s in SNR_GRID}
    maps_ast_snr_bg = {s: np.zeros(npix64, dtype=np.float64) for s in SNR_GRID}

    # Broad color-bin maps for Panwar+24 net subtraction (0.8-1.1, 1.1-1.4, >=1.4)
    broad_bins = [('0.8-1.1', 0.8, 1.1), ('1.1-1.4', 1.1, 1.4), ('>=1.4', 1.4, 99.0)]
    maps_cb_ast5_in = {b[0]: np.zeros(npix64, dtype=np.float64) for b in broad_bins}
    maps_cb_ast5_bg = {b[0]: np.zeros(npix64, dtype=np.float64) for b in broad_bins}
    maps_cb_ggal_in = {b[0]: np.zeros(npix64, dtype=np.float64) for b in broad_bins}
    maps_cb_ggal_bg = {b[0]: np.zeros(npix64, dtype=np.float64) for b in broad_bins}

    # Fine color-bin and |b|-bin scalar counts (in 0.6" and bg [1.5",3.0"])
    cb_in = {k: np.zeros(n_cb, dtype=np.int64) for k in ('all', 'ast5', 'ggal', 'dsc08', 'cf05')}
    cb_bg = {k: np.zeros(n_cb, dtype=np.int64) for k in ('all', 'ast5', 'ggal', 'dsc08', 'cf05')}
    cb_cf_soft_in = np.zeros(n_cb, dtype=np.float64)
    cb_cf_soft_bg = np.zeros(n_cb, dtype=np.float64)
    gb_in = {k: np.zeros(n_gb, dtype=np.int64) for k in ('all', 'ast5', 'ggal', 'dsc08', 'cf05')}
    gb_bg = {k: np.zeros(n_gb, dtype=np.int64) for k in ('all', 'ast5', 'ggal', 'dsc08', 'cf05')}
    gb_cf_soft_in = np.zeros(n_gb, dtype=np.float64)
    gb_cf_soft_bg = np.zeros(n_gb, dtype=np.float64)

    # Proper-motion epoch propagation checks (dt in -0.6, -0.4, -1.0 yr)
    pm_dts = (-0.6, -0.4, -1.0)
    pm_cross = {str(dt): {'all_in': 0, 'all_out': 0, 'ast5_in': 0, 'ast5_out': 0} for dt in pm_dts}
    m_ast5_prop06_in = np.zeros(npix64, dtype=np.float64)
    m_ast5_prop06_bg = np.zeros(npix64, dtype=np.float64)
    n_high_pm_rows = 0

    # Extra Nside=32 / 128 maps for fixed-mask convergence of ast5_net and ggal_net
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
        ggal = (~ast5) & ((np.isfinite(p_gal) & (p_gal >= 0.5)) | (in_gal == 1))
        gqso = (~ast5) & (~ggal) & (in_qso == 1)
        dsc08 = np.isfinite(p_star) & (p_star >= 0.8)

        if clf_cf is not None:
            feat = np.column_stack([
                pd.to_numeric(df['phot_g_mean_mag'], errors='coerce').values,
                pd.to_numeric(df['bp_rp'], errors='coerce').values,
                cw_w1[idx],
                cw_w12[idx],
                pd.to_numeric(df['pm'], errors='coerce').values,
                pm_snr,
                plx_snr,
                pd.to_numeric(df['ruwe'], errors='coerce').values,
                sep,
                in_gal.astype(np.float64),
                in_qso.astype(np.float64),
            ])
            p_cf = clf_cf.predict_proba(feat)[:, 1]
            p_cf[ast5] = 1.0
            cf05 = p_cf >= 0.5
        else:
            p_cf = np.zeros(len(sep), dtype=np.float64)
            cf05 = np.zeros(len(sep), dtype=bool)

        # Separation histograms
        sep_hist['all'] += np.histogram(sep, bins=SEP_EDGES)[0]
        for k, flg in [('ast5', ast5), ('ast3', ast3), ('ggal', ggal), ('gqso', gqso), ('dsc08', dsc08), ('cf05', cf05)]:
            if np.any(flg):
                sep_hist[k] += np.histogram(sep[flg], bins=SEP_EDGES)[0]

        in06 = sep <= R_MATCH_FID
        bg15 = (sep > R_BG_IN) & (sep <= R_BG_OUT)
        bg20 = (sep > R_BG_ALT_IN) & (sep <= R_BG_OUT)

        # Shadowing check
        hi = has_inner_06[idx]
        bg_hi = bg15 & hi
        bg_no = bg15 & (~hi)
        shad_in['all'] += int(np.sum(bg_hi))
        shad_no['all'] += int(np.sum(bg_no))
        for k, flg in [('ast5', ast5), ('ggal', ggal), ('gqso', gqso), ('dsc08', dsc08)]:
            shad_in[k] += int(np.sum(bg_hi & flg))
            shad_no[k] += int(np.sum(bg_no & flg))

        # Fiducial Nside=64 maps
        np.add.at(maps_in06['all'], p[in06], 1.0)
        np.add.at(maps_bg15['all'], p[bg15], 1.0)
        np.add.at(maps_bg20['all'], p[bg20], 1.0)
        for k, flg in [('ast5', ast5), ('ast3', ast3), ('ggal', ggal), ('gqso', gqso), ('dsc08', dsc08), ('cf_hard', cf05)]:
            m_i = in06 & flg
            m_b = bg15 & flg
            if np.any(m_i):
                np.add.at(maps_in06[k], p[m_i], 1.0)
            if np.any(m_b):
                np.add.at(maps_bg15[k], p[m_b], 1.0)
        np.add.at(maps_in06['cf_soft'], p[in06], p_cf[in06])
        np.add.at(maps_bg15['cf_soft'], p[bg15], p_cf[bg15])
        for k, flg in [('ast5', ast5), ('ggal', ggal), ('dsc08', dsc08)]:
            mb2 = bg20 & flg
            if np.any(mb2):
                np.add.at(maps_bg20[k], p[mb2], 1.0)

        # Nside=32 / 128 maps
        if pix32 is not None:
            p32 = pix32[idx]
            np.add.at(m32_ast5_in, p32[in06 & ast5], 1.0)
            np.add.at(m32_ast5_bg, p32[bg15 & ast5], 1.0)
            np.add.at(m32_ggal_in, p32[in06 & ggal], 1.0)
            np.add.at(m32_ggal_bg, p32[bg15 & ggal], 1.0)
        if pix128 is not None:
            p128 = pix128[idx]
            np.add.at(m128_ast5_in, p128[in06 & ast5], 1.0)
            np.add.at(m128_ast5_bg, p128[bg15 & ast5], 1.0)
            np.add.at(m128_ggal_in, p128[in06 & ggal], 1.0)
            np.add.at(m128_ggal_bg, p128[bg15 & ggal], 1.0)

        # r_match grid
        for r in R_GRID:
            mr = sep <= r
            if np.any(mr & ast5):
                np.add.at(maps_ast5_r[r], p[mr & ast5], 1.0)
            if np.any(mr & ggal):
                np.add.at(maps_ggal_r[r], p[mr & ggal], 1.0)
            if np.any(mr & dsc08):
                np.add.at(maps_dsc08_r[r], p[mr & dsc08], 1.0)

        # SNR grid
        for s in SNR_GRID:
            fs = max_snr >= s
            if np.any(in06 & fs):
                np.add.at(maps_ast_snr_in[s], p[in06 & fs], 1.0)
            if np.any(bg15 & fs):
                np.add.at(maps_ast_snr_bg[s], p[bg15 & fs], 1.0)

        # Color bins & |b| bins
        w12_r = cw_w12[idx]
        ab_r = np.abs(cw_glat[idx])
        for j, (bname, clo, chi) in enumerate(COLOR_BINS):
            sb = (w12_r >= clo) & (w12_r < chi)
            si, sbg = sb & in06, sb & bg15
            cb_in['all'][j] += int(np.sum(si))
            cb_bg['all'][j] += int(np.sum(sbg))
            cb_cf_soft_in[j] += float(np.sum(p_cf[si]))
            cb_cf_soft_bg[j] += float(np.sum(p_cf[sbg]))
            for k, flg in [('ast5', ast5), ('ggal', ggal), ('dsc08', dsc08), ('cf05', cf05)]:
                cb_in[k][j] += int(np.sum(si & flg))
                cb_bg[k][j] += int(np.sum(sbg & flg))
            if bname in maps_cb_ast5_in:
                if np.any(si & ast5): np.add.at(maps_cb_ast5_in[bname], p[si & ast5], 1.0)
                if np.any(sbg & ast5): np.add.at(maps_cb_ast5_bg[bname], p[sbg & ast5], 1.0)
                if np.any(si & ggal): np.add.at(maps_cb_ggal_in[bname], p[si & ggal], 1.0)
                if np.any(sbg & ggal): np.add.at(maps_cb_ggal_bg[bname], p[sbg & ggal], 1.0)
        for j, (blo, bhi) in enumerate(GLAT_BINS):
            sb = (ab_r >= blo) & (ab_r < bhi)
            si, sbg = sb & in06, sb & bg15
            gb_in['all'][j] += int(np.sum(si))
            gb_bg['all'][j] += int(np.sum(sbg))
            gb_cf_soft_in[j] += float(np.sum(p_cf[si]))
            gb_cf_soft_bg[j] += float(np.sum(p_cf[sbg]))
            for k, flg in [('ast5', ast5), ('ggal', ggal), ('dsc08', dsc08), ('cf05', cf05)]:
                gb_in[k][j] += int(np.sum(si & flg))
                gb_bg[k][j] += int(np.sum(sbg & flg))

        # Proper-motion epoch propagation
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
        'maps_ast5_r': maps_ast5_r, 'maps_ggal_r': maps_ggal_r, 'maps_dsc08_r': maps_dsc08_r,
        'maps_ast_snr_in': maps_ast_snr_in, 'maps_ast_snr_bg': maps_ast_snr_bg,
        'maps_cb_ast5_in': maps_cb_ast5_in, 'maps_cb_ast5_bg': maps_cb_ast5_bg,
        'maps_cb_ggal_in': maps_cb_ggal_in, 'maps_cb_ggal_bg': maps_cb_ggal_bg,
        'cb_in': cb_in, 'cb_bg': cb_bg, 'cb_cf_soft_in': cb_cf_soft_in, 'cb_cf_soft_bg': cb_cf_soft_bg,
        'gb_in': gb_in, 'gb_bg': gb_bg, 'gb_cf_soft_in': gb_cf_soft_in, 'gb_cf_soft_bg': gb_cf_soft_bg,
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


def compute_all_scenarios(D_obs, D_kin_vec, nside, mask, n_tot, cl_dict,
                          D_clus_rms=0.81e-3, D_clus_2sig=1.48e-3,
                          n_sims=2_000_000, weights=None, templates=None,
                          fit_lmax=1, extra_C_D=None, seed=42):
    fsky = float(np.mean(mask > 0))
    nbar = n_tot / (4.0 * np.pi * fsky)
    cl_sn = 1.0 / nbar
    lmax = 3 * nside - 1
    out = {'fsky': fsky, 'n_tot': float(n_tot), 'nbar_sr': nbar, 'C_SN': cl_sn}

    cl_s0 = np.full(lmax + 1, cl_sn)
    cl_s0[0] = 0.0
    C_s0, _, _, cond = build_estimator_harmonic_cov(
        nside, mask, cl_s0, lmax_proj=min(128, lmax),
        weights=weights, templates=templates, fit_lmax=fit_lmax
    )
    if extra_C_D is not None:
        C_s0 = C_s0 + extra_C_D
    out['cond'] = cond
    out['S0'] = sample_dipole_pvalues(D_obs, D_kin_vec, C_s0, n_sims=n_sims, seed=seed)
    out['S0']['diag_std'] = np.sqrt(np.diag(C_s0)).tolist()

    c1_clus = (4.0 * np.pi / 9.0) * (D_clus_rms ** 2)
    c1_clus_2sig = (4.0 * np.pi / 9.0) * (D_clus_2sig ** 2)

    for cl_name, cl_clus in cl_dict.items():
        cl_eff = np.zeros(lmax + 1)
        m = min(len(cl_clus), lmax + 1)
        cl_eff[2:m] = cl_clus[2:m]
        cl_tot_s1 = cl_eff + cl_sn
        cl_tot_s1[0] = 0.0
        cl_tot_s1[1] = cl_sn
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
        if extra_C_D is not None:
            C_s1 = C_s1 + extra_C_D
            C_s2 = C_s2 + extra_C_D
            C_s4 = C_s4 + extra_C_D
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
    """
    Solve |(D_base - f * D_c) / (1 - f)| = D_target for f in [0, 0.99] along ray.
    Returns (f_req or None, D_min_along_ray, f_at_D_min).
    """
    fs = np.linspace(0.0, 0.95, 95001)
    d = (D_base_vec[None, :] - fs[:, None] * D_c_vec[None, :]) / (1.0 - fs)[:, None]
    amp = np.linalg.norm(d, axis=1)
    imin = int(np.argmin(amp))
    below = np.where(amp <= D_target)[0]
    f_req = float(fs[below[0]]) if len(below) > 0 else None
    return f_req, float(amp[imin]), float(fs[imin])


def main():
    t_start = time.time()
    data_dir = '.tmp/PC-006489/data'
    out_dir = 'submission/PC-006489'
    os.makedirs(out_dir, exist_ok=True)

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

    # 2. Load nearest Gaia DR3 cache (used for row-level matched/unmatched, SDSS S82 & HGBT training)
    gaia_cache = os.path.join(data_dir, 'gaia_nearest.npz')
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

    matched06 = gaia['sep_arcsec'] <= R_MATCH_FID
    matched20 = gaia['sep_arcsec'] <= 2.0
    is_ast5_06_n = matched06 & (max_snr_n >= 5.0)
    is_ast3_06_n = matched06 & (max_snr_n >= 3.0)
    is_ggal_06_n = matched06 & (~is_ast5_06_n) & ((np.isfinite(p_gal_n) & (p_gal_n >= 0.5)) | (gaia['in_galaxy_candidates'] == 1))
    is_dsc08_06_n = matched06 & np.isfinite(p_star_n) & (p_star_n >= 0.8)
    is_dsc05_06_n = matched06 & np.isfinite(p_star_n) & (p_star_n >= 0.5)

    is_ast5_20_n = matched20 & (max_snr_n >= 5.0)
    is_ggal_20_n = matched20 & (~is_ast5_20_n) & ((np.isfinite(p_gal_n) & (p_gal_n >= 0.5)) | (gaia['in_galaxy_candidates'] == 1))
    is_dsc08_20_n = matched20 & np.isfinite(p_star_n) & (p_star_n >= 0.8)
    is_dsc05_20_n = matched20 & np.isfinite(p_star_n) & (p_star_n >= 0.5)
    is_gqso_06_n = matched06 & (~is_ast5_06_n) & (~is_ggal_06_n) & (gaia['in_qso_candidates'] == 1)

    # 3. Cross-match local NED/2MRS galaxies (51,132 sources)
    loc = pd.read_csv(os.path.join(data_dir, 'local_sources_ned_2mrs.csv'))
    tree_loc = cKDTree(dir2vec(loc['ra'].values, loc['dec'].values))
    d_loc, _ = tree_loc.query(dir2vec(ra, dec), distance_upper_bound=2.0 * np.sin(np.deg2rad(5.0 / 3600.0) / 2.0))
    is_local_5as = np.isfinite(d_loc)
    is_local_2as = np.isfinite(d_loc) & (d_loc <= 2.0 * np.sin(np.deg2rad(2.0 / 3600.0) / 2.0))
    is_local = is_local_5as & (~is_ast5_06_n)

    # 4. SDSS DR16 Stripe 82 ground truth + coordinate-free HGBT trained at r_match = 0.6"
    sd = pd.read_csv(os.path.join(data_dir, 'sdss_s82_spec.csv'))
    in_s82 = ((ra >= 318.0) | (ra <= 45.0)) & (np.abs(dec) <= 1.26) & (np.abs(glat) > 30.0)
    idx_s82 = np.where(in_s82)[0]
    tree_sd = cKDTree(dir2vec(sd['ra'].values, sd['dec'].values))
    ds, nns = tree_sd.query(dir2vec(ra[idx_s82], dec[idx_s82]), distance_upper_bound=2.0 * np.sin(np.deg2rad(2.0 / 3600.0) / 2.0))
    hs = np.isfinite(ds)
    scls = np.full(len(idx_s82), 'UNSPEC', dtype=object)
    ssub = np.full(len(idx_s82), '', dtype=object)
    scls[hs] = sd['class'].values[nns[hs]].astype(str)
    ssub[hs] = sd['subClass'].fillna('').values[nns[hs]].astype(str)

    feat_n = np.column_stack([
        gaia['phot_g_mean_mag'], gaia['bp_rp'], w1, w12,
        gaia['pm'], pm_snr_n, plx_snr_n, gaia['ruwe'], gaia['sep_arcsec'],
        gaia['in_galaxy_candidates'].astype(np.float64),
        gaia['in_qso_candidates'].astype(np.float64),
    ])
    tr_sel = hs & matched06[idx_s82]
    X_tr = feat_n[idx_s82[tr_sel]]
    y_nq = (scls[tr_sel] != 'QSO').astype(int)
    y_gal = (scls[tr_sel] == 'GALAXY').astype(int)
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    oof_nq = np.zeros(len(y_nq))
    oof_gal = np.zeros(len(y_gal))
    for tr_i, va_i in skf.split(X_tr, y_nq):
        c1 = HistGradientBoostingClassifier(max_iter=150, max_depth=4, learning_rate=0.05, random_state=42)
        c1.fit(X_tr[tr_i], y_nq[tr_i])
        oof_nq[va_i] = c1.predict_proba(X_tr[va_i])[:, 1]
        c2 = HistGradientBoostingClassifier(max_iter=150, max_depth=4, learning_rate=0.05, random_state=42)
        c2.fit(X_tr[tr_i], y_gal[tr_i])
        oof_gal[va_i] = c2.predict_proba(X_tr[va_i])[:, 1]
    auc_nq = float(roc_auc_score(y_nq, oof_nq))
    auc_gal = float(roc_auc_score(y_gal, oof_gal))
    pred_nq05 = (oof_nq >= 0.5).astype(int)
    prec_nq = float(precision_score(y_nq, pred_nq05))
    rec_nq = float(recall_score(y_nq, pred_nq05))
    print(f'Coord-free HGBT 5-fold CV @ r=0.6" (N={len(y_nq)}): AUC(non-QSO)={auc_nq:.4f}, AUC(GAL)={auc_gal:.4f}, '
          f'P@0.5={prec_nq:.3f}, R@0.5={rec_nq:.3f}, mean_p={oof_nq.mean():.4f} vs true={y_nq.mean():.4f}', flush=True)

    clf_cf = HistGradientBoostingClassifier(max_iter=150, max_depth=4, learning_rate=0.05, random_state=42)
    clf_cf.fit(X_tr, y_nq)
    p_cf_06_n = np.zeros(N_tot, dtype=np.float64)
    p_cf_06_n[matched06] = clf_cf.predict_proba(feat_n[matched06])[:, 1]
    p_cf_06_n[is_ast5_06_n] = 1.0
    is_cf05_06_n = p_cf_06_n >= 0.5

    def s82_tab(sel):
        vals, cnts = np.unique(scls[sel], return_counts=True)
        d = {str(k): int(v) for k, v in zip(vals, cnts)}
        d['total'] = int(np.sum(sel))
        gs = sel & (scls == 'GALAXY')
        if np.any(gs):
            d['gal_AGN_or_BL'] = int(np.sum(gs & pd.Series(ssub).str.contains('AGN|BROADLINE', case=False, regex=True).values))
            d['gal_SF_or_SB'] = int(np.sum(gs & pd.Series(ssub).str.contains('STARFORM|STARBURST', case=False, regex=True).values))
        return d

    st_i = np.where(scls == 'STAR')[0]
    s82_cal = {
        'r_match_fid_arcsec': R_MATCH_FID,
        'n_cw_s82': int(len(idx_s82)),
        'n_sdss_spec': int(np.sum(hs)),
        'frac_sdss_spec': float(np.mean(hs)),
        'n_gaia_matched_06': int(np.sum(matched06[idx_s82])),
        'frac_gaia_matched_06': float(np.mean(matched06[idx_s82])),
        'n_gaia_matched_20': int(np.sum(matched20[idx_s82])),
        'frac_gaia_matched_20': float(np.mean(matched20[idx_s82])),
        'cv_auc_nonqso_coordfree_06': auc_nq,
        'cv_auc_galaxy_coordfree_06': auc_gal,
        'cv_precision_05_nonqso_06': prec_nq,
        'cv_recall_05_nonqso_06': rec_nq,
        'mean_p_nonqso_cf_s82_spec_06': float(np.mean(oof_nq)),
        'true_nonqso_frac_s82_gaia_spec_06': float(np.mean(y_nq)),
        'true_star_frac_s82_spec': float(np.mean(scls[hs] == 'STAR')),
        'true_gal_frac_s82_spec': float(np.mean(scls[hs] == 'GALAXY')),
        'all': s82_tab(np.ones(len(idx_s82), dtype=bool)),
        'at_0p6_arcsec': {
            'gaia_matched': s82_tab(matched06[idx_s82]),
            'gaia_unmatched': s82_tab(~matched06[idx_s82]),
            'astrom_star_5sig': s82_tab(is_ast5_06_n[idx_s82]),
            'astrom_star_3sig': s82_tab(is_ast3_06_n[idx_s82]),
            'gaia_gal': s82_tab(is_ggal_06_n[idx_s82]),
            'dsc_star_08_BIASED': s82_tab(is_dsc08_06_n[idx_s82]),
            'dsc_star_05_BIASED': s82_tab(is_dsc05_06_n[idx_s82]),
            'cf_nonqso_05': s82_tab(is_cf05_06_n[idx_s82]),
            'unmatched_08_11': s82_tab((~matched06[idx_s82]) & (w12[idx_s82] < 1.1)),
            'unmatched_11_14': s82_tab((~matched06[idx_s82]) & (w12[idx_s82] >= 1.1) & (w12[idx_s82] < 1.4)),
            'unmatched_ge14': s82_tab((~matched06[idx_s82]) & (w12[idx_s82] >= 1.4)),
        },
        'at_2p0_arcsec_chance_trap': {
            'gaia_matched': s82_tab(matched20[idx_s82]),
            'astrom_star_5sig': s82_tab(is_ast5_20_n[idx_s82]),
            'gaia_gal': s82_tab(is_ggal_20_n[idx_s82]),
            'dsc_star_08_BIASED': s82_tab(is_dsc08_20_n[idx_s82]),
        },
        'local_2mrs_5as': s82_tab(is_local_5as[idx_s82]),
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
            'details': [
                {
                    'subClass': str(ssub[k]),
                    'w1': float(w1[idx_s82[k]]), 'w12': float(w12[idx_s82[k]]),
                    'sep_arcsec': float(gaia['sep_arcsec'][idx_s82[k]]),
                    'gaia_matched_06': bool(matched06[idx_s82[k]]),
                    'G': None if not np.isfinite(gaia['phot_g_mean_mag'][idx_s82[k]]) else float(gaia['phot_g_mean_mag'][idx_s82[k]]),
                    'plx_snr': float(plx_snr_n[idx_s82[k]]), 'pm_snr': float(pm_snr_n[idx_s82[k]]),
                    'ast5_06': bool(is_ast5_06_n[idx_s82[k]]),
                    'p_dsc_star': None if not np.isfinite(p_star_n[idx_s82[k]]) else float(p_star_n[idx_s82[k]]),
                    'in_qso_cand': int(gaia['in_qso_candidates'][idx_s82[k]]),
                }
                for k in st_i
            ],
        },
    }
    print(f"SDSS S82 @ 0.6\": ast5={s82_cal['at_0p6_arcsec']['astrom_star_5sig']} | "
          f"@ 2.0\": ast5={s82_cal['at_2p0_arcsec_chance_trap']['astrom_star_5sig']}", flush=True)

    # 5. Uncensored scan of ALL 28 Gaia DR3 chunks!
    t_scan = time.time()
    print('Scanning ALL 28 Gaia DR3 chunk files (uncensored)...', flush=True)
    scan = scan_gaia_chunks_uncensored(
        os.path.join(data_dir, 'gaia_chunks'), ra, dec, glat, w1, w12, pix64,
        has_inner_06=matched06, clf_cf=clf_cf, pix32=pix32, pix128=pix128
    )
    print(f'Uncensored Gaia scan complete in {time.time()-t_scan:.1f}s: {scan["total_rows_3as"]} total pairs <=3.0"', flush=True)

    sc06_15 = annulus_scale(R_MATCH_FID, R_BG_IN, R_BG_OUT)
    sc06_20 = annulus_scale(R_MATCH_FID, R_BG_ALT_IN, R_BG_OUT)
    m_in = scan['maps_in06']
    m_bg = scan['maps_bg15']
    m_bg20 = scan['maps_bg20']

    # Build exact uncensored net maps (do NOT clip to 0 before linear dipole fit -> unbiased!)
    m_ast5_in = m_in['ast5']
    m_ast5_bg = m_bg['ast5']
    m_ast5_net = m_ast5_in - sc06_15 * m_ast5_bg
    m_ast5_net_bg20 = m_ast5_in - sc06_20 * m_bg20['ast5']
    m_ast3_net = m_in['ast3'] - sc06_15 * m_bg['ast3']
    m_ggal_in = m_in['ggal']
    m_ggal_bg = m_bg['ggal']
    m_ggal_net = m_ggal_in - sc06_15 * m_ggal_bg
    m_dsc08_net = m_in['dsc08'] - sc06_15 * m_bg['dsc08']
    m_gqso_net = m_in['gqso'] - sc06_15 * m_bg['gqso']
    m_cf_soft_net = m_in['cf_soft'] - sc06_15 * m_bg['cf_soft']
    m_cf_hard_net = m_in['cf_hard'] - sc06_15 * m_bg['cf_hard']
    m_ast5_prop06_net = scan['m_ast5_prop06_in'] - sc06_15 * scan['m_ast5_prop06_bg']

    # Separation-bin surface densities (pairs / arcsec^2 across all 1,358,734 CW sources!)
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
    for k in ('all', 'ast5', 'ggal', 'gqso', 'dsc08'):
        r_hi = scan['shad_in'][k] / (max(n_hi, 1) * area_15_30)
        r_no = scan['shad_no'][k] / (max(n_no, 1) * area_15_30)
        sep_diag['shadowing_check_15_30'][k] = {
            'cnt_with_inner06': int(scan['shad_in'][k]),
            'cnt_no_inner06': int(scan['shad_no'][k]),
            'rate_per_cw_arcsec2_with_inner06': float(r_hi),
            'rate_per_cw_arcsec2_no_inner06': float(r_no),
            'ratio_with_over_no': float(r_hi / max(r_no, 1e-30)),
        }
    for k in ('all', 'ast5', 'ggal', 'dsc08'):
        d15 = float(np.sum(m_bg[k][good64])) / (N_tot * area_15_30)
        d20 = float(np.sum(m_bg20[k][good64])) / (N_tot * area_20_30)
        sep_diag['annulus_consistency_15_30_vs_20_30'][k] = {
            'bg_cnt_15_30': float(np.sum(m_bg[k][good64])),
            'bg_cnt_20_30': float(np.sum(m_bg20[k][good64])),
            'rate_15_30_per_cw_arcsec2': d15,
            'rate_20_30_per_cw_arcsec2': d20,
            'ratio_15_30_over_20_30': float(d15 / max(d20, 1e-30)),
        }
    print('=== SHADOWING & ANNULUS CHECKS ===', flush=True)
    for k in ('all', 'ast5', 'ggal', 'dsc08'):
        sh = sep_diag['shadowing_check_15_30'][k]
        an = sep_diag['annulus_consistency_15_30_vs_20_30'][k]
        print(f"  {k:6s}: shad(inner/no)={sh['ratio_with_over_no']:.3f} | annulus(1.5-3/2-3)={an['ratio_15_30_over_20_30']:.3f}", flush=True)

    # 6. Build base & local HEALPix Nside=64 maps
    def binc(wt=None):
        return np.bincount(pix64, weights=wt, minlength=npix64).astype(np.float64)

    m_raw = binc()
    m_loc = binc(is_local.astype(float))
    m_unb_net = m_ast5_net + m_ggal_net + m_loc
    m_match06 = binc(matched06.astype(float))
    m_unm06 = binc((~matched06).astype(float))
    m_dust = np.load(os.path.join(data_dir, 'planck_gnilc_ebv.npz'))['ebv_64'].astype(np.float64)
    m_ast5_raw20 = binc(is_ast5_20_n.astype(float))
    m_dsc08_raw20 = binc(is_dsc08_20_n.astype(float))
    m_gqso_06 = binc(is_gqso_06_n.astype(float))

    ecl_base = ecliptic_linear_weight(elon, elat, mask64, 64, m_raw)
    w_ecl = ecl_base['weight_map']
    T_ecl = ecl_base['ecl_template_abs']
    ecl_unb = ecliptic_linear_weight(elon, elat, mask64, 64, m_raw - m_unb_net)

    # Exact uncensored census summary
    def net_entry(arr_in, arr_bg, sc=sc06_15):
        ni = float(np.sum(arr_in[good64]))
        nb = float(np.sum(arr_bg[good64]))
        nn = ni - sc * nb
        sig_n = float(np.sqrt(max(ni + sc * sc * nb, 0.0)))
        return {'raw_in': ni, 'bg_scaled': sc * nb, 'bg_raw_annulus': nb, 'net': nn, 'sigma_net': sig_n, 'frac_net': nn / N_tot, 'sigma_frac_net': sig_n / N_tot}

    census = {
        'gaia_matched_06_nearest': {'count': int(np.sum(matched06)), 'frac': float(np.mean(matched06))},
        'gaia_unmatched_06_nearest': {'count': int(np.sum(~matched06)), 'frac': float(np.mean(~matched06))},
        'gaia_matched_20_nearest': {'count': int(np.sum(matched20)), 'frac': float(np.mean(matched20))},
        'all_gaia_pairs_net_06': net_entry(m_in['all'], m_bg['all']),
        'astrom_star_5sig_net_06': net_entry(m_ast5_in, m_ast5_bg),
        'astrom_star_5sig_net_06_bg20': net_entry(m_ast5_in, m_bg20['ast5'], sc=sc06_20),
        'astrom_star_5sig_prop06_net': net_entry(scan['m_ast5_prop06_in'], scan['m_ast5_prop06_bg']),
        'astrom_star_3sig_net_06': net_entry(m_in['ast3'], m_bg['ast3']),
        'gaia_gal_net_06': net_entry(m_ggal_in, m_ggal_bg),
        'local_2mrs_5as': {'count': int(np.sum(is_local_5as)), 'frac': float(np.mean(is_local_5as))},
        'local_2mrs_5as_excl_ast5': {'count': int(np.sum(is_local)), 'frac': float(np.mean(is_local))},
        'local_2mrs_2as': {'count': int(np.sum(is_local_2as)), 'frac': float(np.mean(is_local_2as))},
        'unbiased_net_total': {
            'net': float(np.sum(m_unb_net[good64])),
            'frac_net': float(np.sum(m_unb_net[good64]) / N_tot),
        },
        'coordfree_nonqso_soft_net_06': net_entry(m_in['cf_soft'], m_bg['cf_soft']),
        'coordfree_nonqso_hard_net_06': net_entry(m_in['cf_hard'], m_bg['cf_hard']),
        'dsc_star_08_BIASED_net_06': net_entry(m_in['dsc08'], m_bg['dsc08']),
        'gaia_qso_cand_net_06': net_entry(m_in['gqso'], m_bg['gqso']),
        'astrom_star_5sig_raw_2as_TRAP': {'count': int(np.sum(is_ast5_20_n)), 'frac': float(np.mean(is_ast5_20_n))},
        'dsc_star_08_BIASED_raw_2as_TRAP': {'count': int(np.sum(is_dsc08_20_n)), 'frac': float(np.mean(is_dsc08_20_n))},
    }
    print('=== UNCENSORED FULL-SKY CENSUS (r_match = 0.6", bg = [1.5", 3.0"]) ===', flush=True)
    for k in ('astrom_star_5sig_net_06', 'astrom_star_5sig_net_06_bg20', 'astrom_star_5sig_prop06_net',
              'astrom_star_3sig_net_06', 'gaia_gal_net_06', 'coordfree_nonqso_soft_net_06',
              'coordfree_nonqso_hard_net_06', 'dsc_star_08_BIASED_net_06'):
        c = census[k]
        print(f"  {k:30s}: raw={c['raw_in']:8.1f}, bg={c['bg_scaled']:7.1f}, net={c['net']:8.1f}+-{c['sigma_net']:5.1f} ({100*c['frac_net']:6.3f}%)", flush=True)
    print(f"  {'local_2mrs_5as_excl_ast5':30s}: {census['local_2mrs_5as_excl_ast5']['count']:8d} ({100*census['local_2mrs_5as_excl_ast5']['frac']:6.3f}%)", flush=True)
    trap_lbl = 'TRAP ast5 raw @ 2.0"'
    print(f"  {trap_lbl:30s}: {census['astrom_star_5sig_raw_2as_TRAP']['count']:8d} ({100*census['astrom_star_5sig_raw_2as_TRAP']['frac']:6.3f}%)", flush=True)

    # Color & Galactic latitude uncensored net tables
    census_by_color = {}
    for j, (bname, clo, chi) in enumerate(COLOR_BINS):
        sb = (w12 >= clo) & (w12 < chi)
        nb = int(np.sum(sb))
        n_ast = scan['cb_in']['ast5'][j] - sc06_15 * scan['cb_bg']['ast5'][j]
        n_gal = scan['cb_in']['ggal'][j] - sc06_15 * scan['cb_bg']['ggal'][j]
        n_dsc = scan['cb_in']['dsc08'][j] - sc06_15 * scan['cb_bg']['dsc08'][j]
        n_cf = scan['cb_cf_soft_in'][j] - sc06_15 * scan['cb_cf_soft_bg'][j]
        n_loc = float(np.sum(is_local[sb]))
        census_by_color[bname] = {
            'N': nb,
            'frac_matched_06': float(np.mean(matched06[sb])),
            'frac_astrom_5_raw06': float(scan['cb_in']['ast5'][j] / nb),
            'frac_astrom_5_net': float(n_ast / nb),
            'frac_gaia_gal_net': float(n_gal / nb),
            'frac_local': float(n_loc / nb),
            'frac_unbiased_net': float((n_ast + n_gal + n_loc) / nb),
            'frac_cf_nonqso_soft_net': float(n_cf / nb),
            'frac_dsc_star_08_BIASED_net': float(n_dsc / nb),
        }
    census_by_glat = {}
    ab = np.abs(glat)
    for j, (blo, bhi) in enumerate(GLAT_BINS):
        sb = (ab >= blo) & (ab < bhi)
        nb = int(np.sum(sb))
        n_ast = scan['gb_in']['ast5'][j] - sc06_15 * scan['gb_bg']['ast5'][j]
        n_gal = scan['gb_in']['ggal'][j] - sc06_15 * scan['gb_bg']['ggal'][j]
        n_dsc = scan['gb_in']['dsc08'][j] - sc06_15 * scan['gb_bg']['dsc08'][j]
        n_cf = scan['gb_cf_soft_in'][j] - sc06_15 * scan['gb_cf_soft_bg'][j]
        n_loc = float(np.sum(is_local[sb]))
        census_by_glat[f'{blo}-{bhi}'] = {
            'N': nb,
            'frac_matched_06': float(np.mean(matched06[sb])),
            'frac_astrom_5_net': float(n_ast / nb),
            'frac_gaia_gal_net': float(n_gal / nb),
            'frac_local': float(n_loc / nb),
            'frac_unbiased_net': float((n_ast + n_gal + n_loc) / nb),
            'frac_cf_nonqso_soft_net': float(n_cf / nb),
            'frac_dsc_star_08_BIASED_net': float(n_dsc / nb),
        }

    # 7. Contaminant dipoles (uncensored net + bg foreground!)
    contam_dipoles = {}
    print('=== COMPONENT MAP DIPOLES (UNCENSORED NET & FOREGROUND BG) ===', flush=True)
    for k, mp in [
        ('astrom_star_5sig_net_06', m_ast5_net),
        ('astrom_star_5sig_net_06_bg20', m_ast5_net_bg20),
        ('astrom_star_5sig_raw_06', m_ast5_in),
        ('astrom_star_5sig_bg_15_30', m_ast5_bg),
        ('astrom_star_5sig_prop06_net', m_ast5_prop06_net),
        ('astrom_star_5sig_raw_2as_TRAP', m_ast5_raw20),
        ('gaia_gal_net_06', m_ggal_net),
        ('gaia_gal_bg_15_30', m_ggal_bg),
        ('local_2mrs_5as', m_loc),
        ('unbiased_net_total', m_unb_net),
        ('coordfree_nonqso_soft_net', m_cf_soft_net),
        ('dsc_star_08_BIASED_net_06', m_dsc08_net),
        ('gaia_matched_06_ecl', m_match06 * w_ecl),
        ('gaia_unmatched_06_ecl', m_unm06 * w_ecl),
        ('ebv_dust', m_dust),
    ]:
        rf = fit_dipole_lstsq(mp, mask64)
        contam_dipoles[k] = summarize_fit(rf)
        print(f"  {k:30s}: N0={rf['N0']:7.3f}, D={rf['D_amp']*1e3:7.2f}+-{rf['sigma_D_amp']*1e3:5.2f}e-3, (l,b)=({rf['D_lon']:5.1f},{rf['D_lat']:5.1f})", flush=True)

    # 8. Dust-extinction diagnostic: matched vs unmatched (explains the split!)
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
    print('=== DUST-EXTINCTION DIAGNOSTIC (r_match = 0.6") ===', flush=True)
    for nm in ('all_cw', 'gaia_matched_06', 'gaia_unmatched_06'):
        fd = dust_diag['fits'][nm]['ecl_plus_dust']
        print(f"  {nm:18s}: D={fd['D_amp']*1e3:6.2f}+-{fd['sigma_D_amp']*1e3:.2f}e-3 ({fd['D_lon']:5.1f},{fd['D_lat']:5.1f}) | "
              f"a_ebv={fd['template_coeffs']['dust']:+6.2f}+-{fd['template_errs']['dust']:.2f} "
              f"(a_ecl={fd['template_coeffs']['ecl']:+6.2f})", flush=True)

    # 9. Dipole refits (fiducial r_match = 0.6", uncensored chance-subtracted!)
    D_base_fit = fit_dipole_lstsq(m_raw * w_ecl, mask64)
    D_base = D_base_fit['D_vec']
    variants = {
        'raw_no_ecl': (m_raw, None, 1, None),
        'baseline_ecl_MD': (m_raw * w_ecl, None, 1, None),
        'baseline_ecl_MDQ': (m_raw * w_ecl, None, 2, None),
        'baseline_ecl_MDQO': (m_raw * w_ecl, None, 3, None),
        'baseline_ecl_tmpl': (m_raw, {'ecl': T_ecl}, 1, None),
        'baseline_plus_dust': (m_raw, {'ecl': T_ecl, 'dust': m_dust}, 1, None),
        'sub_ast5_net_reEcl': ((m_raw - m_ast5_net) * ecliptic_linear_weight(elon, elat, mask64, 64, m_raw - m_ast5_net)['weight_map'], None, 1, None),
        'sub_ast5_net_bg20_reEcl': ((m_raw - m_ast5_net_bg20) * ecliptic_linear_weight(elon, elat, mask64, 64, m_raw - m_ast5_net_bg20)['weight_map'], None, 1, None),
        'sub_ast5_raw06_reEcl': ((m_raw - m_ast5_in) * ecliptic_linear_weight(elon, elat, mask64, 64, m_raw - m_ast5_in)['weight_map'], None, 1, None),
        'sub_ast5_prop06_net_reEcl': ((m_raw - m_ast5_prop06_net) * ecliptic_linear_weight(elon, elat, mask64, 64, m_raw - m_ast5_prop06_net)['weight_map'], None, 1, None),
        'sub_ggal_net_reEcl': ((m_raw - m_ggal_net) * ecliptic_linear_weight(elon, elat, mask64, 64, m_raw - m_ggal_net)['weight_map'], None, 1, None),
        'sub_local_5as_reEcl': ((m_raw - m_loc) * ecliptic_linear_weight(elon, elat, mask64, 64, m_raw - m_loc)['weight_map'], None, 1, None),
        'sub_unbiased_net_reEcl': ((m_raw - m_unb_net) * ecl_unb['weight_map'], None, 1, None),
        'sub_unbiased_net_MDQ': ((m_raw - m_unb_net) * ecl_unb['weight_map'], None, 2, None),
        'sub_unbiased_net_MDQO': ((m_raw - m_unb_net) * ecl_unb['weight_map'], None, 3, None),
        'sub_unbiased_plus_dust': (m_raw - m_unb_net, {'ecl': T_ecl, 'dust': m_dust}, 1, None),
        'sub_cf_nonqso_soft_net_reEcl': ((m_raw - m_cf_soft_net) * ecliptic_linear_weight(elon, elat, mask64, 64, m_raw - m_cf_soft_net)['weight_map'], None, 1, None),
        'sub_cf_nonqso_hard_net_reEcl': ((m_raw - m_cf_hard_net) * ecliptic_linear_weight(elon, elat, mask64, 64, m_raw - m_cf_hard_net)['weight_map'], None, 1, None),
        'tmpl_ecl_ast5net_ggalnet_loc': (m_raw, {'ecl': T_ecl, 'ast5_net': m_ast5_net, 'ggal_net': m_ggal_net, 'loc': m_loc}, 1, None),
        'tmpl_ecl_ast5net_ggalnet_loc_W': (m_raw, {'ecl': T_ecl, 'ast5_net': m_ast5_net, 'ggal_net': m_ggal_net, 'loc': m_loc}, 1, 1.0 / np.maximum(m_raw, 1.0)),
        'tmpl_ecl_ast5net_ggalnet_loc_dust': (m_raw, {'ecl': T_ecl, 'ast5_net': m_ast5_net, 'ggal_net': m_ggal_net, 'loc': m_loc, 'dust': m_dust}, 1, None),
        'tmpl_ecl_cf_nonqso_soft_net': (m_raw, {'ecl': T_ecl, 'cf_nq_net': m_cf_soft_net}, 1, None),
        'tmpl_ecl_ast5net_cf_dust': (m_raw, {'ecl': T_ecl, 'ast5_net': m_ast5_net, 'cf_nq_net': m_cf_soft_net, 'dust': m_dust}, 1, None),
        'gaia_qso_cand_06_ecl': (m_gqso_06 * ecliptic_linear_weight(elon, elat, mask64, 64, m_gqso_06)['weight_map'], None, 1, None),
        'gaia_matched_06_ecl': (m_match06 * ecliptic_linear_weight(elon, elat, mask64, 64, m_match06)['weight_map'], None, 1, None),
        'gaia_matched_06_plus_dust': (m_match06, {'ecl': T_ecl, 'dust': m_dust}, 1, None),
        'gaia_unmatched_06_ecl': (m_unm06 * ecliptic_linear_weight(elon, elat, mask64, 64, m_unm06)['weight_map'], None, 1, None),
        'gaia_unmatched_06_plus_dust': (m_unm06, {'ecl': T_ecl, 'dust': m_dust}, 1, None),
        'ABLATION_sub_ast5_raw_2as_CHANCE_TRAP': ((m_raw - m_ast5_raw20) * ecliptic_linear_weight(elon, elat, mask64, 64, m_raw - m_ast5_raw20)['weight_map'], None, 1, None),
        'ABLATION_sub_dsc08_net_06_BIASED': ((m_raw - m_dsc08_net) * ecliptic_linear_weight(elon, elat, mask64, 64, m_raw - m_dsc08_net)['weight_map'], None, 1, None),
        'ABLATION_sub_dsc08_raw_2as_BIASED': ((m_raw - m_dsc08_raw20) * ecliptic_linear_weight(elon, elat, mask64, 64, m_raw - m_dsc08_raw20)['weight_map'], None, 1, None),
        'ABLATION_tmpl_dsc08_net_06_BIASED': (m_raw, {'ecl': T_ecl, 'dsc08_net': m_dsc08_net}, 1, None),
    }

    dipole_refits = {}
    print('=== DIPOLE REFITS (Nside=64, r_match=0.6" uncensored net) ===', flush=True)
    for vname, (ymap, tmpls, lmx, wts) in variants.items():
        rf = fit_dipole_lstsq(ymap, mask64, weights=wts, templates=tmpls, lmax=lmx)
        ds_ = summarize_fit(rf)
        ds_['delta_D_vec_vs_base'] = [float(x) for x in (rf['D_vec'] - D_base)]
        ds_['delta_D_amp_vs_base'] = float(rf['D_amp'] - np.linalg.norm(D_base))
        ds_['delta_D_norm_vs_base'] = float(np.linalg.norm(rf['D_vec'] - D_base))
        dipole_refits[vname] = ds_
        print(f"  {vname:37s}: D={rf['D_amp']*1e3:6.3f}+-{rf['sigma_D_amp']*1e3:.3f} "
              f"(dD={ds_['delta_D_amp_vs_base']*1e3:+6.3f}) ({rf['D_lon']:5.1f},{rf['D_lat']:5.1f}) "
              f"sepCMB={ds_['sep_CMB_deg']:4.1f} cond={rf['cond']:5.2f}", flush=True)

    # 10. Panwar+24 color-bin dipoles (before / after net unbiased / matched / unmatched / dust)
    color_bins_ba = {}
    print('=== COLOR BINS (Panwar+24 check, r=0.6" net cleaned) ===', flush=True)
    for bname, clo, chi in COLOR_BINS:
        sb = (w12 >= clo) & (w12 < chi)
        mb = binc(sb.astype(float))
        if bname in scan['maps_cb_ast5_in']:
            ma_net = scan['maps_cb_ast5_in'][bname] - sc06_15 * scan['maps_cb_ast5_bg'][bname]
            mg_net = scan['maps_cb_ggal_in'][bname] - sc06_15 * scan['maps_cb_ggal_bg'][bname]
            ml_b = binc((sb & is_local).astype(float))
            mc = mb - ma_net - mg_net - ml_b
        else:
            mc = mb - binc((sb & (is_ast5_06_n | is_ggal_06_n | is_local)).astype(float))
        mm = binc((sb & matched06 & (~is_ast5_06_n) & (~is_ggal_06_n) & (~is_local)).astype(float))
        mu = binc((sb & (~matched06)).astype(float))
        eb_b = ecliptic_linear_weight(elon, elat, mask64, 64, mb)
        rb = fit_dipole_lstsq(mb * eb_b['weight_map'], mask64)
        rc = fit_dipole_lstsq(mc * ecliptic_linear_weight(elon, elat, mask64, 64, mc)['weight_map'], mask64)
        rm = fit_dipole_lstsq(mm * ecliptic_linear_weight(elon, elat, mask64, 64, mm)['weight_map'], mask64)
        ru = fit_dipole_lstsq(mu * ecliptic_linear_weight(elon, elat, mask64, 64, mu)['weight_map'], mask64)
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
        print(f"  [{bname:7s}] bef={rb['D_amp']*1e3:5.2f}({rb['D_lon']:3.0f},{rb['D_lat']:2.0f}) | "
              f"aft={rc['D_amp']*1e3:5.2f}({rc['D_lon']:3.0f},{rc['D_lat']:2.0f}) | "
              f"mat={rm['D_amp']*1e3:5.2f}({rm['D_lon']:3.0f},{rm['D_lat']:2.0f}) | "
              f"unm={ru['D_amp']*1e3:5.2f}({ru['D_lon']:3.0f},{ru['D_lat']:2.0f})", flush=True)

    # 11. Pseudo-C_l power spectra (lmax=95)
    mb_e = m_raw * w_ecl
    mc_e = (m_raw - m_unb_net) * ecl_unb['weight_map']
    db = (mb_e / np.mean(mb_e[good64])) - 1.0
    dc = (mc_e / np.mean(mc_e[good64])) - 1.0
    da = (m_ast5_net / max(np.mean(m_ast5_net[good64]), 1e-12)) - 1.0
    dg = (m_ggal_net / max(np.mean(m_ggal_net[good64]), 1e-12)) - 1.0
    dbg = (m_ast5_bg / max(np.mean(m_ast5_bg[good64]), 1e-12)) - 1.0
    pcl_b = estimate_cutsky_pseudo_cl(db, mask64, lmax=95)
    pcl_c = estimate_cutsky_pseudo_cl(dc, mask64, lmax=95)
    pcl_a = estimate_cutsky_pseudo_cl(da, mask64, lmax=95)
    pcl_g = estimate_cutsky_pseudo_cl(dg, mask64, lmax=95)
    pcl_bg = estimate_cutsky_pseudo_cl(dbg, mask64, lmax=95)
    cl_sn_b = 4.0 * np.pi * fsky64 / np.sum(m_raw[good64])
    cl_sn_c = 4.0 * np.pi * fsky64 / np.sum((m_raw - m_unb_net)[good64])
    pseudo_cl = {
        'lmax': 95,
        'C_SN_before': float(cl_sn_b),
        'C_SN_after_unbiased': float(cl_sn_c),
        'before': pcl_b.tolist(),
        'after_unbiased': pcl_c.tolist(),
        'astrom_star_5sig_net': pcl_a.tolist(),
        'astrom_star_5sig_bg_15_30': pcl_bg.tolist(),
        'gaia_gal_net': pcl_g.tolist(),
    }

    # 12. Converged C_l & Bashir+25 S0-S5 significance (zero inf!)
    lmax64 = 3 * 64 - 1
    cl_lcdm_norsd = compute_catwise_cl(lmax=lmax64, nz=1500, nk=750, kmax=0.15, include_rsd=False)
    cl_lcdm_rsd = compute_catwise_cl(lmax=lmax64, nz=1500, nk=750, kmax=0.15, include_rsd=True)
    # Quadrature check at half resolution
    cl_lcdm_rsd_half = compute_catwise_cl(lmax=60, nz=750, nk=375, kmax=0.15, include_rsd=True)
    cl_quad_maxrel = float(np.max(np.abs(cl_lcdm_rsd[1:61] - cl_lcdm_rsd_half[1:61]) / np.maximum(cl_lcdm_rsd[1:61], 1e-30)))
    print(f'Converged LCDM C_l: C1_noRSD={cl_lcdm_norsd[1]:.4e}, C1_RSD={cl_lcdm_rsd[1]:.4e}, '
          f'C3_RSD={cl_lcdm_rsd[3]:.4e}, C25_RSD={cl_lcdm_rsd[25]:.4e}, C26_Limber={cl_lcdm_rsd[26]:.4e}, '
          f'quad_maxrel(750 vs 1500)={cl_quad_maxrel:.2e}', flush=True)

    # Bashir+25 calibrated C_l: Bashir+25 Sec VI reports S1 median(C1)/median(C3)=8.71
    # vs S0 = 18.01 => C3,clus ~ 1.07 * C_SN! Preserve LCDM_RSD shape scaled to C3,clus = 1.07*C_SN.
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
    D_kin = kinematic_dipole_vec(x=1.7, alpha=1.26, beta=CMB_BETA)
    n_tot_b = float(np.sum(m_raw[good64]))
    n_tot_unb = float(np.sum((m_raw - m_unb_net)[good64]))
    n_tot_ast = float(np.sum((m_raw - m_ast5_net)[good64]))
    n_tot_gal = float(np.sum((m_raw - m_ggal_net)[good64]))
    n_tot_cf = float(np.sum((m_raw - m_cf_soft_net)[good64]))
    n_tot_dsc = float(np.sum((m_raw - m_dsc08_net)[good64]))
    n_tot_dsc20 = float(np.sum((m_raw - m_dsc08_raw20)[good64]))
    n_tot_a20 = float(np.sum((m_raw - m_ast5_raw20)[good64]))

    p_specs = [
        ('bashir_lit_ref_15p54', 15.54e-3, 1_355_352, None),
        ('baseline_ecl_MD', dipole_refits['baseline_ecl_MD']['D_amp'], n_tot_b, None),
        ('sub_ast5_net_reEcl', dipole_refits['sub_ast5_net_reEcl']['D_amp'], n_tot_ast, None),
        ('sub_ggal_net_reEcl', dipole_refits['sub_ggal_net_reEcl']['D_amp'], n_tot_gal, None),
        ('sub_unbiased_net_reEcl', dipole_refits['sub_unbiased_net_reEcl']['D_amp'], n_tot_unb, None),
        ('sub_cf_nonqso_soft_net_reEcl', dipole_refits['sub_cf_nonqso_soft_net_reEcl']['D_amp'], n_tot_cf, None),
        ('tmpl_ecl_ast5net_ggalnet_loc', dipole_refits['tmpl_ecl_ast5net_ggalnet_loc']['D_amp'], n_tot_b, {'ast5_net': m_ast5_net, 'ggal_net': m_ggal_net, 'loc': m_loc}),
        ('gaia_matched_06_ecl', dipole_refits['gaia_matched_06_ecl']['D_amp'], float(np.sum(m_match06[good64])), None),
        ('gaia_unmatched_06_ecl', dipole_refits['gaia_unmatched_06_ecl']['D_amp'], float(np.sum(m_unm06[good64])), None),
        ('ABLATION_sub_ast5_raw_2as_CHANCE_TRAP', dipole_refits['ABLATION_sub_ast5_raw_2as_CHANCE_TRAP']['D_amp'], n_tot_a20, None),
        ('ABLATION_sub_dsc08_net_06_BIASED', dipole_refits['ABLATION_sub_dsc08_net_06_BIASED']['D_amp'], n_tot_dsc, None),
        ('ABLATION_sub_dsc08_raw_2as_BIASED', dipole_refits['ABLATION_sub_dsc08_raw_2as_BIASED']['D_amp'], n_tot_dsc20, None),
    ]
    pvalues = {}
    print('=== BASHIR+25 HYPOTHESIS TESTS (2e6 direct MC + exact IS tail) ===', flush=True)
    for pname, dobs, ntt, tmpls in p_specs:
        pv = compute_all_scenarios(dobs, D_kin, 64, mask64, ntt, cl_dict, n_sims=2_000_000, templates=tmpls)
        pvalues[pname] = pv
        print(f"  {pname:37s}: D={dobs*1e3:6.3f} | S0={pv['S0']['sigma']:.2f}({pv['S0']['method'][:2]}) | "
              f"RSD S1={pv['LCDM_RSD']['S1']['sigma']:.2f} S3={pv['LCDM_RSD']['S3']['sigma']:.2f} | "
              f"B25 S1={pv['Bashir25_C3cal']['S1']['sigma']:.2f} S2={pv['Bashir25_C3cal']['S2']['sigma']:.2f} S3={pv['Bashir25_C3cal']['S3']['sigma']:.2f} S5={pv['Bashir25_C3cal']['S5']['sigma']:.2f} | "
              f"DataCl S1={pv['Data_pseudoCl']['S1']['sigma']:.2f}", flush=True)

    # 13. Corrected contaminant uncertainty propagation & extreme f_req bounds!
    fit_ast5_net = fit_dipole_lstsq(m_ast5_net, mask64)
    fit_ast5_bg = fit_dipole_lstsq(m_ast5_bg, mask64)
    fit_ggal_net = fit_dipole_lstsq(m_ggal_net, mask64)
    rng = np.random.default_rng(42)

    f_star_net = float(np.sum(m_ast5_net[good64]) / N_tot)
    f_gal_net = float(np.sum(m_ggal_net[good64]) / N_tot)
    D_s_vec, cov_Ds = fit_ast5_net['D_vec'], fit_ast5_net['cov_D']
    D_bg_vec, cov_Dbg = fit_ast5_bg['D_vec'], fit_ast5_bg['cov_D']
    D_g_vec, cov_Dg = fit_ggal_net['D_vec'], fit_ggal_net['cov_D']

    def run_mc_bracket(f_s_lo, f_s_hi, f_g_lo, f_g_hi, Ds, cDs, label):
        n_mc = 30_000
        fc_s = rng.uniform(f_s_lo, f_s_hi, n_mc)
        fc_g = rng.uniform(f_g_lo, f_g_hi, n_mc)
        Ds_d = rng.multivariate_normal(Ds, cDs, size=n_mc)
        Dg_d = rng.multivariate_normal(D_g_vec, cov_Dg, size=n_mc)
        Dc = (D_base[None, :] - fc_s[:, None] * Ds_d - fc_g[:, None] * Dg_d) / (1.0 - fc_s - fc_g)[:, None]
        amp = np.linalg.norm(Dc, axis=1)
        ecov = np.cov(Dc.T)
        dmed = float(np.median(amp))
        pv_e = compute_all_scenarios(dmed, D_kin, 64, mask64, n_tot_unb, cl_dict, n_sims=2_000_000, extra_C_D=ecov)
        out_mc = {
            'label': label,
            'f_star_range': [f_s_lo, f_s_hi],
            'f_gal_range': [f_g_lo, f_g_hi],
            'D_clean_amp_median': dmed,
            'D_clean_amp_16_84': [float(x) for x in np.percentile(amp, [16, 84])],
            'D_clean_amp_5_95': [float(x) for x in np.percentile(amp, [5, 95])],
            'delta_D_amp_median': float(dmed - np.linalg.norm(D_base)),
            'delta_D_amp_5_95': [float(x - np.linalg.norm(D_base)) for x in np.percentile(amp, [5, 95])],
            'extra_cov_D_diag': np.diag(ecov).tolist(),
            'pvalues_with_extra_cov': pv_e,
        }
        print(f"MC [{label}]: D_clean={dmed*1e3:.3f} [{out_mc['D_clean_amp_16_84'][0]*1e3:.3f}, {out_mc['D_clean_amp_16_84'][1]*1e3:.3f}] "
              f"(5-95: [{out_mc['D_clean_amp_5_95'][0]*1e3:.3f}, {out_mc['D_clean_amp_5_95'][1]*1e3:.3f}]) | "
              f"S0={pv_e['S0']['sigma']:.2f}, B25 S1={pv_e['Bashir25_C3cal']['S1']['sigma']:.2f} S3={pv_e['Bashir25_C3cal']['S3']['sigma']:.2f}", flush=True)
        return out_mc

    mc_brackets = {
        'fiducial_sdss_cal': run_mc_bracket(f_star_net, 0.005, f_gal_net, 0.08, D_s_vec, cov_Ds, 'fid_0.07-0.5%_star_1.7-8%_gal'),
        'wide_browndwarf_Dast5': run_mc_bracket(f_star_net, 0.015, f_gal_net, 0.08, D_s_vec, cov_Ds, 'wide_0.07-1.5%_star_Dast5'),
        'wide_browndwarf_Dbg': run_mc_bracket(f_star_net, 0.015, f_gal_net, 0.08, D_bg_vec, cov_Dbg, 'wide_0.07-1.5%_star_DbgMW'),
    }

    # Exact f_req and invisible Galactic stress-test curve!
    D_excess = D_base - D_kin
    u_ex = D_excess / np.linalg.norm(D_excess)
    D_aligned_unit = u_ex  # unit dipole maximally aligned with observed excess
    stress = {'f_req_to_reach_Dkin_7p21': {}, 'curves': {}, 'angles_to_D_excess_deg': {}}
    for cname, dcv in [
        ('measured_ast5_net', D_s_vec),
        ('measured_MW_foreground_bg_15_30', D_bg_vec),
        ('measured_gaia_gal_net', D_g_vec),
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
        print(f"Stress [{cname:32s}]: |Dc|={np.linalg.norm(dcv):.3f} ({cl:.1f},{cb:.1f}), ang_ex={ang_ex:.1f}deg, f_req={freq}, D_min={dmin*1e3:.2f}e-3 @ f={fmin:.3f}", flush=True)

    # 14. Galactic latitude cuts (including |b|>20 deg from cw_s21_b20_lite.npz!) & N/S hemispheres
    galcut_tests = {}
    mk_tbl = read_fits_table(os.path.join(data_dir, 'exclude_master_revised.fits'))
    b20 = np.load(os.path.join(data_dir, 'cw_s21_b20_lite.npz'))
    mk_b20 = build_secrest_mask(64, mk_tbl, galcut=20.0)
    pix_b20 = ang2pix_ring(64, b20['l'], b20['b'])
    m_b20 = np.bincount(pix_b20, minlength=npix64).astype(np.float64)
    eb_b20 = ecliptic_linear_weight(b20['elon'], b20['elat'], mk_b20, 64, m_b20)
    rb_b20 = fit_dipole_lstsq(m_b20 * eb_b20['weight_map'], mk_b20)
    galcut_tests['b_gt_20_no_gaia'] = {
        'fsky': float(np.mean(mk_b20)),
        'N_before': int(np.sum(m_b20[mk_b20 > 0])),
        'before': summarize_fit(rb_b20),
        'note': 'Gaia DR3 cross-match covers |b| >= 30 deg only.',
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
        ec = ecliptic_linear_weight(elon, elat, mg, 64, m_raw - m_unb_net)
        rb = fit_dipole_lstsq(m_raw * eb['weight_map'], mg)
        rc = fit_dipole_lstsq((m_raw - m_unb_net) * ec['weight_map'], mg)
        galcut_tests[gname] = {
            'fsky': float(np.mean(mg)),
            'N_before': int(np.sum(m_raw[mg > 0])),
            'N_after': float(np.sum((m_raw - m_unb_net)[mg > 0])),
            'before': summarize_fit(rb),
            'after_unbiased': summarize_fit(rc),
        }
    # North vs South Galactic hemisphere contaminant & source density summary
    hemisphere_sym = {}
    for hname, hsel in [('North_b_ge_30', pb64 >= 30.0), ('South_b_le_-30', pb64 <= -30.0)]:
        mh = good64 & hsel
        nr = float(np.sum(m_raw[mh]))
        hemisphere_sym[hname] = {
            'npix': int(np.sum(mh)),
            'N_raw': nr,
            'mean_density_per_pix': float(np.mean(m_raw[mh])),
            'mean_ebv': float(np.mean(m_dust[mh])),
            'frac_ast5_net': float(np.sum(m_ast5_net[mh]) / nr),
            'frac_ggal_net': float(np.sum(m_ggal_net[mh]) / nr),
            'frac_dsc08_net_BIASED': float(np.sum(m_dsc08_net[mh]) / nr),
            'frac_matched_06': float(np.sum(m_match06[mh]) / nr),
        }

    # 15. Complete convergence checks!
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
    # Fixed-mask Nside = 32, 64, 128 (mask64 downgraded/upgraded!)
    m32_a_in, m32_a_bg, m32_g_in, m32_g_bg = scan['m32']
    m128_a_in, m128_a_bg, m128_g_in, m128_g_bg = scan['m128']
    for ns, p_ns, ma_i, ma_b, mg_i, mg_b in [
        (32, pix32, m32_a_in, m32_a_bg, m32_g_in, m32_g_bg),
        (64, pix64, m_ast5_in, m_ast5_bg, m_ggal_in, m_ggal_bg),
        (128, pix128, m128_a_in, m128_a_bg, m128_g_in, m128_g_bg),
    ]:
        npix_ns = nside2npix(ns)
        mr = np.bincount(p_ns, minlength=npix_ns).astype(float)
        ml = np.bincount(p_ns[is_local], minlength=npix_ns).astype(float)
        mc = mr - (ma_i - sc06_15 * ma_b) - (mg_i - sc06_15 * mg_b) - ml
        # Fixed mask from mask64 (for ns=32 keep only pixels where all 4 children unmasked -> >= 0.999)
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

    # r_match grid: raw AND per-pixel chance-subtracted!
    for r in R_GRID:
        sc_r = annulus_scale(r, R_BG_IN, R_BG_OUT)
        ma_r_raw = scan['maps_ast5_r'][r]
        ma_r_net = ma_r_raw - sc_r * m_ast5_bg
        mg_r_raw = scan['maps_ggal_r'][r]
        mg_r_net = mg_r_raw - sc_r * m_ggal_bg
        md_r_raw = scan['maps_dsc08_r'][r]
        mc_raw = m_raw - ma_r_raw
        mc_net = m_raw - ma_r_net
        mc_unb_net = m_raw - ma_r_net - mg_r_net - m_loc
        rc_ar = fit_dipole_lstsq(mc_raw * ecliptic_linear_weight(elon, elat, mask64, 64, mc_raw)['weight_map'], mask64)
        rc_an = fit_dipole_lstsq(mc_net * ecliptic_linear_weight(elon, elat, mask64, 64, mc_net)['weight_map'], mask64)
        rc_un = fit_dipole_lstsq(mc_unb_net * ecliptic_linear_weight(elon, elat, mask64, 64, mc_unb_net)['weight_map'], mask64)
        conv['r_match_raw_and_net'][str(r)] = {
            'bg_scale': sc_r,
            'ast5_raw': float(np.sum(ma_r_raw[good64])),
            'ast5_bg_exp': float(sc_r * np.sum(m_ast5_bg[good64])),
            'ast5_net': float(np.sum(ma_r_net[good64])),
            'ggal_raw': float(np.sum(mg_r_raw[good64])),
            'ggal_net': float(np.sum(mg_r_net[good64])),
            'dsc08_raw_BIASED': float(np.sum(md_r_raw[good64])),
            'D_after_ast5_raw': float(rc_ar['D_amp']),
            'D_after_ast5_net': float(rc_an['D_amp']),
            'dD_ast5_net_vs_base': float(rc_an['D_amp'] - np.linalg.norm(D_base)),
            'D_after_unbiased_net': float(rc_un['D_amp']),
            'dD_unbiased_net_vs_base': float(rc_un['D_amp'] - np.linalg.norm(D_base)),
        }

    # bg annulus sensitivity
    conv['bg_annulus'] = {
        '1.5_to_3.0': {'ast5_net': census['astrom_star_5sig_net_06']['net'], 'D_after_ast5': dipole_refits['sub_ast5_net_reEcl']['D_amp']},
        '2.0_to_3.0': {'ast5_net': census['astrom_star_5sig_net_06_bg20']['net'], 'D_after_ast5': dipole_refits['sub_ast5_net_bg20_reEcl']['D_amp']},
    }

    # astrom SNR threshold (net chance-subtracted)
    for s in SNR_GRID:
        ma_s_net = scan['maps_ast_snr_in'][s] - sc06_15 * scan['maps_ast_snr_bg'][s]
        mc_s = m_raw - ma_s_net - m_ggal_net - m_loc
        rc_s = fit_dipole_lstsq(mc_s * ecliptic_linear_weight(elon, elat, mask64, 64, mc_s)['weight_map'], mask64)
        conv['astrom_snr_thr_net'][str(s)] = {
            'ast_raw': float(np.sum(scan['maps_ast_snr_in'][s][good64])),
            'ast_net': float(np.sum(ma_s_net[good64])),
            'frac_ast_net': float(np.sum(ma_s_net[good64]) / N_tot),
            'D_after_unbiased_net': float(rc_s['D_amp']),
            'dD_vs_base': float(rc_s['D_amp'] - np.linalg.norm(D_base)),
        }

    cl_sn_c0 = 4.0 * np.pi * fsky64 / n_tot_unb
    D_obs_c = dipole_refits['sub_unbiased_net_reEcl']['D_amp']
    for lmp in (64, 128, 191):
        C_l, _, _, _ = build_estimator_harmonic_cov(64, mask64, cl_b25_cal + cl_sn_c0, lmax_proj=lmp)
        r_l = sample_dipole_pvalues(D_obs_c, D_kin, C_l, n_sims=1_000_000, seed=99)
        conv['lmax_proj'][str(lmp)] = {'diag_std': np.sqrt(np.diag(C_l)).tolist(), 'p_value': r_l['p_value'], 'sigma': r_l['sigma'], 'method': r_l['method']}
    C_ref, _, _, _ = build_estimator_harmonic_cov(64, mask64, cl_b25_cal + cl_sn_c0, lmax_proj=128)
    for nsim in (100_000, 1_000_000, 5_000_000):
        rn = sample_dipole_pvalues(D_obs_c, D_kin, C_ref, n_sims=nsim, seed=101)
        conv['n_sims'][str(nsim)] = {'n_exceed': rn['n_exceed'], 'p_value': rn['p_value'], 'sigma': rn['sigma'], 'method': rn['method']}

    # Independent pixel-space Poisson MC check on exact mask64
    v64 = pix2vec_ring(64)[good64]
    X64 = np.column_stack([np.ones(v64.shape[0]), v64])
    Pest = np.linalg.inv(X64.T @ X64) @ X64.T
    lam = (n_tot_unb / v64.shape[0]) * (1.0 + v64 @ D_kin)
    mc_amps = np.empty(5000)
    for i in range(5000):
        th = Pest @ rng.poisson(lam)
        mc_amps[i] = np.linalg.norm(th[1:4] / th[0])
    s0_ex = pvalues['sub_unbiased_net_reEcl']['S0']
    conv['pixel_mc_check'] = {
        'n_mc': 5000,
        'mc_mean_D': float(mc_amps.mean()), 'mc_std_D': float(mc_amps.std()),
        'exact_mean_D': float(s0_ex['mean_D']), 'exact_std_D': float(s0_ex['std_D']),
    }

    print('=== CONVERGENCE: r_match (raw vs uncensored net) ===', flush=True)
    for r in R_GRID:
        cr = conv['r_match_raw_and_net'][str(r)]
        print(f"  r={r:4.2f}\": ast5 raw={cr['ast5_raw']:6.0f}, bg={cr['ast5_bg_exp']:6.1f}, net={cr['ast5_net']:6.1f} | "
              f"D(-ast5_raw)={cr['D_after_ast5_raw']*1e3:6.3f}, D(-ast5_net)={cr['D_after_ast5_net']*1e3:6.3f}, D(-unb_net)={cr['D_after_unbiased_net']*1e3:6.3f}", flush=True)
    print('=== CONVERGENCE: Nside fixed vs native ===', flush=True)
    for ns in ('32', '64', '128'):
        cf, cn = conv['nside_fixed_mask'][ns], conv['nside_native_mask'][ns]
        print(f"  Nside={ns:3s} | FIX fsky={cf['fsky']:.4f} bef={cf['D_before']*1e3:6.3f} aft={cf['D_after']*1e3:6.3f} dD={cf['delta_D']*1e3:+6.3f} | "
              f"NAT fsky={cn['fsky']:.4f} bef={cn['D_before']*1e3:6.3f} aft={cn['D_after']*1e3:6.3f} dD={cn['delta_D']*1e3:+6.3f}", flush=True)

    # 16. Assemble & save outputs
    results = {
        'meta': {
            'version': 'v2_uncensored_chance_sub',
            'N_total_masked': N_tot,
            'fsky64': fsky64,
            'mean_alpha': float(np.nanmean(alpha)),
            'median_w12': float(np.nanmedian(w12)),
            'r_match_fid_arcsec': R_MATCH_FID,
            'bg_annulus_arcsec': [R_BG_IN, R_BG_OUT],
            'bg_scale_06_from_15_30': sc06_15,
            'total_gaia_pairs_3as': scan['total_rows_3as'],
            'source_catalog': 'catwise_agns.fits + exclude_master_revised.fits (Secrest+21/22 via MIT strykowski-lab/dipole-tensions; 6/6 spot-checked against live IRSA catwise_2020)',
            'external_catalogs': 'IRSA gaia_dr3_source (28/28 chunks, 100% matched <=3"), SDSS DR16 S82 SpecObj (311,023 spectra), NED/2MRS (51,132 local galaxies), Planck GNILC R2.01 E(B-V)',
            'cl_models': {
                'LCDM_noRSD_C1_C2_C3_C25_C26': [float(cl_lcdm_norsd[l]) for l in (1, 2, 3, 25, 26)],
                'LCDM_RSD_C1_C2_C3_C25_C26': [float(cl_lcdm_rsd[l]) for l in (1, 2, 3, 25, 26)],
                'Bashir25_C3cal_C3_clus': float(cl_b25_cal[3]),
                'Bashir25_C3cal_ratio_to_CSN': 1.07,
            },
        },
        'ecliptic_fit_baseline': {k: v for k, v in ecl_base.items() if k not in ('weight_map', 'ecl_template_abs')},
        'ecliptic_fit_unbiased': {k: v for k, v in ecl_unb.items() if k not in ('weight_map', 'ecl_template_abs')},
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
        'dust_diagnostic_matched_vs_unmatched': dust_diag,
        'dipole_refits': dipole_refits,
        'color_bins_before_after': color_bins_ba,
        'pseudo_cl': pseudo_cl,
        'pvalues': pvalues,
        'contamination_uncertainty_mc': mc_brackets,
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
        counts_ggal_net=m_ggal_net.astype(np.float32),
        counts_ggal_bg15_30=m_ggal_bg.astype(np.float32),
        counts_local_2mrs=m_loc.astype(np.float32),
        counts_unbiased_net=m_unb_net.astype(np.float32),
        counts_cf_nonqso_soft_net=m_cf_soft_net.astype(np.float32),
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


if __name__ == '__main__':
    main()

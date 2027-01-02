"""
Build compact, self-contained independent observational selection-function tables
from the DELVE Milky Way Satellite Census I public data release:
  Tan, Drlica-Wagner, Pace, Cerny, Nadler et al. (2025), arXiv:2509.12313
  https://github.com/delve-survey/delve_mw_census  (DOI: 10.5281/zenodo.18383157)

Generates:
  - data/tan25_selection_nside64.npz  (production ~0.9 deg angular resolution)
  - data/tan25_selection_nside32.npz  (convergence check ~1.8 deg resolution)

Each table stores:
  - nside, u_pix (Npix, 3) unit vectors in RING order
  - desy6_frac, delvedr3_frac, ps1d_frac: exact unmasked sky fraction per ICRS RING pixel
    (downsampled exactly from the official nside=4096 masks using BADBITS = EBV|ASSOC|STAR|FOOT|DENSITY)
  - w_pop_faint: independent population-averaged faint-satellite (M_V in [-8, 0]) detectability
    map on ICRS RING pixels, obtained by integrating the official DES Y6, DELVE DR3, and PS1 DR1
    XGBoost injection-recovery classifiers over Tan et al. (2025)'s published empirical MW satellite
    population model (mcmc_chain_delve_v4.npy posterior medians; ZERO use of observed sky positions)
  - w_pop_faint_censprop: sensitivity variant integrating over the intrinsic (d, M_V, r_1/2)
    properties of the 33 faint DELVE-census dwarfs (still zero use of sky coordinates)
  - sat_keys (56,), sat_pdet_gc_u16 (56, Npix): exact per-satellite detection probability maps
    evaluated on the Galactocentric unit-sphere RING grid at each satellite's exact Galactocentric
    radius (converting each GC direction to exact heliocentric RA, Dec, d_sun), quantized to uint16
    (precision 1/65535 = 1.5e-5)
  - delve_census_keys: list of LVDB keys with delve_census == True in Tan et al. (2025)
  - metadata: survey areas [deg^2], population model posterior medians, and DES:DELVE:PS1 ratios

Requires: xgboost==3.0.1, healpy, astropy, pyyaml (only needed to rebuild the .npz tables;
all downstream analysis scripts in code/ run purely on numpy, scipy, pandas, numba).

Usage:
  python3 code/build_tan25_selection_tables.py --download [--raw-dir raw_delve_mw_census]
"""
import os
import sys
import gc
import argparse
import warnings
import urllib.request
import yaml
import numpy as np
import pandas as pd
import healpy as hp
import xgboost as xgb
from astropy.io import fits
from scipy.optimize import minimize_scalar

warnings.filterwarnings('ignore')

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = os.path.dirname(CODE_DIR)
DATA_DIR = os.path.join(BASE_DIR, 'data')
sys.path.insert(0, CODE_DIR)

from coords_and_data import load_mw_catalog, galcen_to_icrs_radec

RAW_BASE_URL = 'https://raw.githubusercontent.com/delve-survey/delve_mw_census/main/data/'
REQUIRED_FILES = [
    'read_config.yaml',
    'offical_delve_census_refgalaxy_list.csv',
    'mcmc_chain_delve_v4.npy',
    'classifier_stellar_desy6_v0.model',
    'classifier_stellar_delvedr3_v0.model',
    'classifier_stellar_ps1_v13.0.1.model',
    'desy6_mask_v2.1.fits.gz',
    'delvedr3_mask_v2.1.fits.gz',
    'ps1d_mask_v2.1.fits.gz',
    'desy6_stellar_density_r22_n128_v0.fits.gz',
    'delvedr3_stellar_density_r22_n128_v0.fits.gz',
    'ps1_stellar_density_r22_equ_n128_v0.fits',
]


def ensure_raw_files(raw_dir, download=False):
    os.makedirs(raw_dir, exist_ok=True)
    for fn in REQUIRED_FILES:
        dst = os.path.join(raw_dir, fn)
        if not os.path.exists(dst):
            if not download:
                raise FileNotFoundError(f"Missing {dst}. Re-run with --download to fetch from GitHub.")
            print(f"Downloading {fn}...", flush=True)
            urllib.request.urlretrieve(RAW_BASE_URL + fn, dst)


def downsample_mask_streaming(fits_path, badbits, nside_out):
    """Stream nside=4096 FITS mask in chunks (<250 MB RAM) and compute exact unmasked fraction at nside_out (RING)."""
    npix_out = hp.nside2npix(nside_out)
    ratio = 4096 // nside_out
    shift = int(np.log2(ratio * ratio))
    good_cnt_nest = np.zeros(npix_out, dtype=np.int32)
    with fits.open(fits_path, memmap=False) as hdul:
        data = hdul[1].data
        nrows = len(data)
        chunk_rows = 8192  # 8192 * 1024 = 8.4M pix (~67 MB)
        for r0 in range(0, nrows, chunk_rows):
            r1 = min(nrows, r0 + chunk_rows)
            arr = data.field(0)[r0:r1].ravel()
            good = ((arr & badbits) == 0).astype(np.int32)
            idx_ring = np.arange(r0 * 1024, r1 * 1024, dtype=np.int64)
            p_nest = hp.ring2nest(4096, idx_ring) >> shift
            good_cnt_nest += np.bincount(p_nest, weights=good, minlength=npix_out).astype(np.int32)
    frac_ring = hp.reorder(good_cnt_nest.astype(np.float64) / float(ratio * ratio), n2r=True)
    return frac_ring.astype(np.float32)


def sample_tan25_faint_population(beta, rcore_kpc, sigma, zp, sp, n_syn=5000, seed=42):
    """
    Sample n_syn synthetic faint MW satellites (M_V in [-8, 0], d in [16, 350] kpc, r_1/2 in [15, 3000] pc)
    directly from Tan et al. (2025) Notebook 2 empirical population distributions.
    """
    rng = np.random.default_rng(seed)
    # 1. Luminosity function: p(M_V) propto 10^(beta * M_V) on [-8, 0]
    u = rng.random(n_syn)
    mv_min, mv_max = -8.0, 0.0
    mv = (1.0 / beta) * np.log10(u * (10.0**(beta * mv_max) - 10.0**(beta * mv_min)) + 10.0**(beta * mv_min))

    # 2. 3D cored NFW radial profile: p(d) propto d^2 / (d + rcore)^3 on [16, 350] kpc
    d_min, d_max = 16.0, 350.0
    def rad_pdf(d):
        return (d * d) / ((d + rcore_kpc) ** 3)
    res = minimize_scalar(lambda d: -rad_pdf(d), bounds=(d_min, d_max), method='bounded')
    pdf_max = -res.fun
    d_list = []
    while len(d_list) < n_syn:
        batch = rng.uniform(d_min, d_max, size=n_syn * 2)
        u_acc = rng.uniform(0.0, pdf_max, size=n_syn * 2)
        acc = batch[u_acc < rad_pdf(batch)]
        d_list.extend(acc.tolist())
    d_kpc = np.array(d_list[:n_syn], dtype=np.float64)

    # 3. Size-luminosity relation: log10(r_pc) ~ Normal(zp + sp * (M_V + 6), sigma), clipped to [15, 3000] pc
    mean_log_rpc = zp + sp * (mv + 6.0)
    log_rpc = np.clip(rng.normal(mean_log_rpc, sigma), np.log10(15.0), np.log10(3000.0))
    log_rkpc = log_rpc - 3.0
    return mv, d_kpc, log_rkpc


def build_table_for_nside(raw_dir, cfg, models, df56, ref_df, pop_params, nside_out):
    print(f"\n=== Building Tan+2025 selection table at nside={nside_out} ===", flush=True)
    BITS = cfg['maskbits']
    BADBITS = (BITS['EBV'] | BITS['ASSOC'] | BITS['STAR'] | BITS['FOOT'] | BITS['DENSITY'])
    npix = hp.nside2npix(nside_out)
    pix_area = 41252.96125 / float(npix)

    fracs = {}
    dens = {}
    for s in ('desy6', 'delvedr3', 'ps1d'):
        fracs[s] = downsample_mask_streaming(os.path.join(raw_dir, cfg[s]['mask']), BADBITS, nside_out)
        d128 = hp.read_map(os.path.join(raw_dir, cfg[s]['density']))
        dens[s] = hp.ud_grade(d128, nside_out).astype(np.float32)
        gc.collect()
        print(f"  {s:8s}: unmasked area = {fracs[s].sum() * pix_area:7.1f} deg^2", flush=True)

    f_des, f_del, f_ps1 = fracs['desy6'], fracs['delvedr3'], fracs['ps1d']
    d_des, d_del, d_ps1 = dens['desy6'], dens['delvedr3'], dens['ps1d']
    print(f"  TOTAL   : unmasked area = {(f_des + f_del + f_ps1).sum() * pix_area:7.1f} deg^2", flush=True)

    # Unit vectors of RING pixels
    th, ph = hp.pix2ang(nside_out, np.arange(npix))
    u_pix = np.column_stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)]).astype(np.float64)

    # 1. Population-averaged independent faint-satellite detectability map W_pop_faint (ICRS RING pixels)
    beta, rcore_kpc, sigma, zp, sp = pop_params
    mv_syn, d_syn, log_rkpc_syn = sample_tan25_faint_population(beta, rcore_kpc, sigma, zp, sp, n_syn=5000, seed=42)
    logd_syn = np.log10(d_syn)

    w_pop_faint = np.zeros(npix, dtype=np.float64)
    for s, f_arr, d_arr in [('desy6', f_des, d_des), ('delvedr3', f_del, d_del), ('ps1d', f_ps1, d_ps1)]:
        m_pos = f_arr > 0.0
        dvals = d_arr[m_pos]
        # Evaluate on 40 smooth density quantiles and linearly interpolate (accurate to <1e-4)
        qs = np.unique(np.percentile(dvals, np.linspace(0.0, 100.0, 40)))
        q_p = np.zeros(len(qs), dtype=np.float64)
        for qi, dv in enumerate(qs):
            x = np.column_stack([logd_syn, mv_syn, log_rkpc_syn, np.full(len(mv_syn), dv)])
            q_p[qi] = models[s].predict_proba(x)[:, 1].mean()
        p_interp = np.interp(dvals, qs, q_p)
        w_pop_faint[m_pos] += f_arr[m_pos] * p_interp

    # Sensitivity variant: averaged over intrinsic (d, M_V, r_1/2) of the 33 faint DELVE-census dwarfs (no sky coords)
    cens_keys = set(ref_df[ref_df['delve_census'] == True]['key'])
    faint_cens = df56[(df56['key'].isin(cens_keys)) & (df56['M_V'] > -8.0)].reset_index(drop=True)
    w_pop_censprop = np.zeros(npix, dtype=np.float64)
    for _, r in faint_cens.iterrows():
        ld, mv, lr = np.log10(r['distance']), r['M_V'], np.log10(r['rhalf_sph_physical'] / 1000.0)
        for s, f_arr, d_arr in [('desy6', f_des, d_des), ('delvedr3', f_del, d_del), ('ps1d', f_ps1, d_ps1)]:
            m_pos = f_arr > 0.0
            x = np.column_stack([np.full(m_pos.sum(), ld), np.full(m_pos.sum(), mv), np.full(m_pos.sum(), lr), d_arr[m_pos]])
            w_pop_censprop[m_pos] += f_arr[m_pos] * models[s].predict_proba(x)[:, 1]
    w_pop_censprop /= float(len(faint_cens))

    for lbl, wm in [('w_pop_faint (Tan+25 empirical model)', w_pop_faint), ('w_pop_faint_censprop (33 faint census)', w_pop_censprop)]:
        md = wm[f_des > 0.5].mean()
        ml = wm[f_del > 0.5].mean()
        mp = wm[f_ps1 > 0.5].mean()
        print(f"  {lbl:40s}: DES={md:.4f}, DELVE={ml:.4f}, PS1={mp:.4f} | DES:DELVE:PS1 = {md/mp:.2f} : {ml/mp:.2f} : 1.00", flush=True)

    # 1b. Radius-conditioned (d_sun, stellar_density) marginalized detectability grids
    #     for both faint (M_V in [-8, 0]) and bright (M_V in [-20, -8]) Tan+2025 empirical populations!
    #     Enables pure-NumPy/Numba radius-conditioned SF_T25_popR nulls & exact 3D forward-modeled mocks.
    logd_grid = np.linspace(np.log10(16.0), np.log10(360.0), 24)
    rng_br = np.random.default_rng(43)
    n_syn_br = 2000
    u_br = rng_br.random(n_syn_br)
    mv_br = (1.0 / beta) * np.log10(u_br * (10.0**(-8.0 * beta) - 10.0**(-20.0 * beta)) + 10.0**(-20.0 * beta))
    log_rkpc_br = np.clip(rng_br.normal(zp + sp * (mv_br + 6.0), sigma), np.log10(15.0), np.log10(3000.0)) - 3.0

    n_q = 16
    popR_qs = np.zeros((3, n_q), dtype=np.float64)
    popR_faint_tbl = np.zeros((3, len(logd_grid), n_q), dtype=np.float32)
    popR_bright_tbl = np.zeros((3, len(logd_grid), n_q), dtype=np.float32)
    mv_f_sub, lr_f_sub = mv_syn[:2000], log_rkpc_syn[:2000]
    for s_idx, (s, f_arr, d_arr) in enumerate([('desy6', f_des, d_des), ('delvedr3', f_del, d_del), ('ps1d', f_ps1, d_ps1)]):
        qs = np.percentile(d_arr[f_arr > 0.0], np.linspace(0.0, 100.0, n_q))
        popR_qs[s_idx] = qs
        for di, ld in enumerate(logd_grid):
            ld_f = np.full(len(mv_f_sub), ld)
            ld_b = np.full(len(mv_br), ld)
            for qi, dv in enumerate(qs):
                xf = np.column_stack([ld_f, mv_f_sub, lr_f_sub, np.full(len(mv_f_sub), dv)])
                popR_faint_tbl[s_idx, di, qi] = float(models[s].predict_proba(xf)[:, 1].mean())
                xb = np.column_stack([ld_b, mv_br, log_rkpc_br, np.full(len(mv_br), dv)])
                pb = models[s].predict_proba(xb)[:, 1]
                pb[mv_br < -12.5] = 1.0
                popR_bright_tbl[s_idx, di, qi] = float(pb.mean())

    # 2. Exact per-satellite selection-function maps on Galactocentric unit-sphere RING grid
    sat_pdet_u16 = np.zeros((len(df56), npix), dtype=np.uint16)
    for idx, r in df56.iterrows():
        r_gc = float(r['d_gc_calc'])
        mv = float(r['M_V'])
        rpc = float(r['rhalf_sph_physical'])
        pts_gc = u_pix * r_gc
        ra_p, dec_p, d_sun_p = galcen_to_icrs_radec(pts_gc)
        pix_icrs = hp.ang2pix(nside_out, ra_p, dec_p, lonlat=True)

        fd = f_des[pix_icrs].astype(np.float64)
        fl = f_del[pix_icrs].astype(np.float64)
        fp = f_ps1[pix_icrs].astype(np.float64)
        p_tot = np.zeros(npix, dtype=np.float64)

        if mv < -12.5:
            # Tan et al. (2025, arXiv:2509.12313) Sec. IV: all bright satellites with M_V < -12.5
            # (LMC, SMC, Sagittarius, Fornax) are assumed all-sky complete (p_det = 1 everywhere).
            p_tot = np.ones(npix, dtype=np.float64)
        else:
            logr = np.log10(rpc / 1000.0)
            logd = np.log10(np.clip(d_sun_p, 1.0, None))
            for s, frac, d_arr in [('desy6', fd, d_des), ('delvedr3', fl, d_del), ('ps1d', fp, d_ps1)]:
                m_pos = frac > 0.0
                if np.any(m_pos):
                    sd = d_arr[pix_icrs[m_pos]]
                    x = np.column_stack([logd[m_pos], np.full(m_pos.sum(), mv), np.full(m_pos.sum(), logr), sd])
                    p_tot[m_pos] += frac[m_pos] * models[s].predict_proba(x)[:, 1]
            p_tot[(d_sun_p < 16.0) | (d_sun_p > 400.0)] = 0.0

        sat_pdet_u16[idx] = np.round(np.clip(p_tot, 0.0, 1.0) * 65535.0).astype(np.uint16)

    out_path = os.path.join(DATA_DIR, f'tan25_selection_nside{nside_out}.npz')
    np.savez_compressed(
        out_path,
        nside=np.int32(nside_out),
        u_pix=u_pix.astype(np.float32),
        desy6_frac=f_des,
        delvedr3_frac=f_del,
        ps1d_frac=f_ps1,
        desy6_dens=d_des.astype(np.float16),
        delvedr3_dens=d_del.astype(np.float16),
        ps1d_dens=d_ps1.astype(np.float16),
        popR_logd_grid=logd_grid.astype(np.float64),
        popR_qs=popR_qs,
        popR_faint_tbl=popR_faint_tbl,
        popR_bright_tbl=popR_bright_tbl,
        w_pop_faint=w_pop_faint.astype(np.float32),
        w_pop_faint_censprop=w_pop_censprop.astype(np.float32),
        sat_keys=df56['key'].values.astype(str),
        sat_pdet_gc_u16=sat_pdet_u16,
        delve_census_keys=np.array(sorted(cens_keys), dtype=str),
        pop_model_medians=np.array(pop_params, dtype=np.float64),
        survey_areas_deg2=np.array([f_des.sum() * pix_area, f_del.sum() * pix_area, f_ps1.sum() * pix_area], dtype=np.float64),
    )
    print(f"  Saved {out_path} ({os.path.getsize(out_path) / 1e6:.2f} MB)", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--raw-dir', default=os.path.join(BASE_DIR, 'raw_delve_mw_census'))
    ap.add_argument('--download', action='store_true')
    args = ap.parse_args()

    ensure_raw_files(args.raw_dir, download=args.download)
    cfg = yaml.safe_load(open(os.path.join(args.raw_dir, 'read_config.yaml')))
    models = {}
    for s in ('desy6', 'delvedr3', 'ps1d'):
        m = xgb.XGBClassifier()
        m.load_model(os.path.join(args.raw_dir, cfg[s]['model']))
        m.set_params(n_jobs=2)
        models[s] = m

    chain = np.load(os.path.join(args.raw_dir, 'mcmc_chain_delve_v4.npy'))
    pop_params = [float(np.median(chain[:, i])) for i in range(5)]  # beta, rcore_kpc, sigma, zp, sp
    print("Tan+2025 empirical population posterior medians (beta, rcore_kpc, sigma, zp, sp):", [round(v, 4) for v in pop_params])

    df56 = load_mw_catalog(os.path.join(DATA_DIR, 'dwarf_mw_lvdb_v1.1.3.csv'))
    ref_df = pd.read_csv(os.path.join(args.raw_dir, 'offical_delve_census_refgalaxy_list.csv'))

    for nside_out in (64, 32):
        build_table_for_nside(args.raw_dir, cfg, models, df56, ref_df, pop_params, nside_out)


if __name__ == '__main__':
    main()

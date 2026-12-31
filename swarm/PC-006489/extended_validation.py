"""
Extended validation & sensitivity suite for PC-006489:
  1. Independent all-sky out-of-footprint SDSS DR16 + CatWISE2020 + Gaia DR3
     purity & spatial-invariance test (North vs South Galactic Caps and |b|
     bins strictly outside Stripe 82), plus out-of-footprint generalization of
     the Stripe-82-trained pure-morphology classifier `cf_puregal_05`.
  2. Physical Ellis-Baldwin (x_gal, alpha_gal) and exact linear LCDM + Kaiser
     RSD clustering dipole RMS D_{1,clus}(n_gal(z)) for low-z (Gaia-matched)
     vs high-z (Gaia-unmatched) non-AGN galaxies.
  3. Comprehensive marginalized-probability sensitivity suite for Review Point 2:
     - Prior shapes on (f_s, f_g): Uniform, Log-Uniform (Jeffreys), Floor-peaked
       Triangular, and Stripe-82-anchored Truncated Normal.
     - Physical two-population galaxy model (low-z local LSS + high-z LCDM/kinematic).
     - Isotropic unknown-direction unseen-contaminant models (identified purity-
       corrected sources fixed at measured vectors; unseen fractions isotropic).
     - Exact Bayesian posterior-predictive p_post (Gelman, Meng & Stern 1996)
       alongside prior-predictive p_marg, direction-blind p_fwd, and 3D p_vec.

Reads submission/analysis_results.json and submission/catwise_derived_maps_nside64.npz
(plus optional .tmp/ext/ all-sky SDSS+Gaia cache if present), writes
submission/extended_validation_results.json and submission/figures/extended_validation.png.
"""
import os, sys, glob, gzip, json, time
import numpy as np
import pandas as pd
from scipy.special import spherical_jn
from scipy.stats import chi2, gaussian_kde
from scipy.interpolate import RegularGridInterpolator
from sklearn.ensemble import HistGradientBoostingClassifier
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from healpix_utils import (
    dir2vec, vec2dir, fit_dipole_lstsq, CMB_BETA,
)
from bashir_sims import (
    compute_catwise_cl, kinematic_dipole_vec, p_to_sigma,
    exact_sphere_tail_is, ez, comoving_dist_Mpc_h, linear_growth_D,
    linear_pk_norm, OM_M,
)
from analyze_dipole import angular_sep_deg
from run_full_analysis import (
    wilson_ci, compute_astrom_snr_arrays, build_pure_morph_features,
    precompute_harmonic_cov_basis, R_MATCH_FID,
)


def compute_empirical_cl1_lcdm(z_samples, bias_mode='const1p5', zmax=3.0, nz=1000, nk=500, kmax=0.15):
    """Exact linear LCDM + Kaiser RSD dipole power C_1 and RMS D_1,clus from empirical z samples."""
    zs = np.asarray(z_samples, dtype=np.float64)
    zs = zs[np.isfinite(zs) & (zs > 0.005) & (zs < zmax)]
    z = np.linspace(0.005, zmax, nz)
    dz = z[1] - z[0]
    kde = gaussian_kde(zs, bw_method='scott')
    nz_raw = np.maximum(kde(z), 0.0)
    nz_pdf = nz_raw / np.trapezoid(nz_raw, z)

    if bias_mode == 'const1p5':
        bz = np.full_like(z, 1.5)
    elif bias_mode == 'evolving':
        bz = 1.0 + 0.8 * z
    elif bias_mode == 'qso_b25':
        bz = 1.54 + 0.53 * z + 0.50 * z * z
    else:
        raise ValueError(bias_mode)

    chi = comoving_dist_Mpc_h(z)
    Dz = linear_growth_D(z)
    om_mz = OM_M * ((1.0 + z) ** 3) / (ez(z) ** 2)
    fz = om_mz ** 0.545

    k = np.logspace(-4.5, np.log10(kmax), nk)
    pk0 = linear_pk_norm(k)
    wz_b = nz_pdf * bz * Dz * dz
    wz_f = nz_pdf * fz * Dz * dz
    wz_b[0] *= 0.5; wz_b[-1] *= 0.5
    wz_f[0] *= 0.5; wz_f[-1] *= 0.5

    kchi = k[:, None] * chi[None, :]
    j1 = spherical_jn(1, kchi)
    j1_p = spherical_jn(1, kchi, derivative=True)
    x_safe = np.maximum(kchi, 1e-8)
    j1_pp = -(2.0 / x_safe) * j1_p - (1.0 - 2.0 / (x_safe * x_safe)) * j1
    W1_norsd = j1 @ wz_b
    W1_rsd = W1_norsd - (j1_pp @ wz_f)
    c1_norsd = float((2.0 / np.pi) * np.trapezoid((k ** 3) * pk0 * W1_norsd * W1_norsd, np.log(k)))
    c1_rsd = float((2.0 / np.pi) * np.trapezoid((k ** 3) * pk0 * W1_rsd * W1_rsd, np.log(k)))
    return {
        'n_z': int(len(zs)),
        'z_median': float(np.median(zs)),
        'z_q10_90': [float(np.percentile(zs, 10)), float(np.percentile(zs, 90))],
        'bias_mode': bias_mode,
        'C1_noRSD': c1_norsd,
        'C1_RSD': c1_rsd,
        'D1_clus_rms_noRSD': float(np.sqrt(9.0 * c1_norsd / (4.0 * np.pi))),
        'D1_clus_rms_RSD': float(np.sqrt(9.0 * c1_rsd / (4.0 * np.pi))),
    }


ALLSKY_SDSS_PATCHES = [
    ('NGC_midb1',  'ra BETWEEN 145 AND 155 AND dec BETWEEN 18 AND 26'),
    ('NGC_midb2',  'ra BETWEEN 160 AND 170 AND dec BETWEEN 22 AND 30'),
    ('NGC_highb1', 'ra BETWEEN 190 AND 205 AND dec BETWEEN 25 AND 35'),
    ('NGC_highb2', 'ra BETWEEN 205 AND 220 AND dec BETWEEN 20 AND 30'),
    ('NGC_lowb1',  'ra BETWEEN 235 AND 248 AND dec BETWEEN 28 AND 40'),
    ('NGC_lowb2',  'ra BETWEEN 248 AND 260 AND dec BETWEEN 30 AND 44'),
    ('SGC_lowb1',  'ra BETWEEN 340 AND 355 AND dec BETWEEN 12 AND 24'),
    ('SGC_midb1',  'ra BETWEEN 10 AND 28 AND dec BETWEEN 10 AND 22'),
    ('SGC_midb2',  'ra BETWEEN 28 AND 42 AND dec BETWEEN 8 AND 20'),
    ('SGC_highb1', 'ra BETWEEN 2 AND 22 AND dec BETWEEN -11 AND -3'),
]


def fetch_allsky_sdss_and_gaia(ext_dir='.tmp/ext', data_dir='.tmp/PC-006489/data'):
    """Fetch 10-patch non-S82 SDSS DR16 SpecObj sample, match masked CatWISE, and query IRSA Gaia DR3."""
    import io, urllib.request, urllib.parse
    from scipy.spatial import cKDTree
    from crossmatch_gaia import run_chunk
    from run_full_analysis import ensure_prepared_caches

    os.makedirs(ext_dir, exist_ok=True)
    p_all = os.path.join(ext_dir, 'cw_sdss_allsky_matched.csv')
    p_s82 = os.path.join(ext_dir, 'cw_sdss_s82_matched.csv')
    g_dir = os.path.join(ext_dir, 'gaia_sdss')
    if os.path.exists(p_all) and os.path.exists(p_s82) and glob.glob(os.path.join(g_dir, 'gaia_chunk_*.csv.gz')):
        return

    ensure_prepared_caches(data_dir)
    cw = np.load(os.path.join(data_dir, 'cw_s21_masked.npz'))
    ra, dec, glon, glat = cw['ra'], cw['dec'], cw['l'], cw['b']
    w1, w12, alpha, ebv = cw['w1'], cw['w12'], cw['alpha'], cw['ebv']

    p_spec = os.path.join(ext_dir, 'sdss_allsky_spec.csv')
    if not os.path.exists(p_spec):
        base = 'https://skyserver.sdss.org/dr16/SkyServerWS/SearchTools/SqlSearch'
        dfs = []
        for pname, cond in ALLSKY_SDSS_PATCHES:
            sql = f'SELECT ra, dec, class, subClass, z, zWarning FROM SpecObj WHERE {cond} AND sciencePrimary = 1'
            u = base + '?' + urllib.parse.urlencode({'format': 'csv', 'cmd': sql})
            txt = urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'curl/8.0'}), timeout=60).read().decode('utf-8', 'replace')
            lines = [l for l in txt.splitlines() if l and not l.startswith('#')]
            if len(lines) > 1:
                dfp = pd.read_csv(io.StringIO('\n'.join(lines)))
                dfp['patch'] = pname
                dfs.append(dfp)
        pd.concat(dfs, ignore_index=True).to_csv(p_spec, index=False)

    sd_all = pd.read_csv(p_spec)
    tree_cw = cKDTree(dir2vec(ra, dec))
    d_sp, i_cw = tree_cw.query(dir2vec(sd_all['ra'].values, sd_all['dec'].values), distance_upper_bound=2.0 * np.sin(np.deg2rad(2.0 / 3600.0) / 2.0))
    ok = np.isfinite(d_sp)
    m_df = sd_all.loc[ok].copy().reset_index(drop=True)
    m_df['cw_idx'] = i_cw[ok]
    m_df['sep_sdss'] = 2.0 * np.rad2deg(np.arcsin(d_sp[ok] / 2.0)) * 3600.0
    m_df = m_df.sort_values('sep_sdss').drop_duplicates('cw_idx', keep='first').reset_index(drop=True)
    ci = m_df['cw_idx'].values
    m_df['cw_ra'] = ra[ci]; m_df['cw_dec'] = dec[ci]; m_df['glon'] = glon[ci]; m_df['glat'] = glat[ci]
    m_df['w1'] = w1[ci]; m_df['w12'] = w12[ci]; m_df['alpha'] = alpha[ci]; m_df['ebv'] = ebv[ci]
    m_df.to_csv(p_all, index=False)

    sd_s82 = pd.read_csv(os.path.join(data_dir, 'sdss_s82_spec.csv'))
    in_s82 = ((ra >= 318.0) | (ra <= 45.0)) & (np.abs(dec) <= 1.26) & (np.abs(glat) > 30.0)
    idx_s82 = np.where(in_s82)[0]
    tr_s82 = cKDTree(dir2vec(sd_s82['ra'].values, sd_s82['dec'].values))
    ds, nns = tr_s82.query(dir2vec(ra[idx_s82], dec[idx_s82]), distance_upper_bound=2.0 * np.sin(np.deg2rad(2.0 / 3600.0) / 2.0))
    hs = np.isfinite(ds)
    s82_df = pd.DataFrame({
        'cw_idx': idx_s82[hs], 'cw_ra': ra[idx_s82[hs]], 'cw_dec': dec[idx_s82[hs]],
        'glat': glat[idx_s82[hs]], 'w1': w1[idx_s82[hs]], 'w12': w12[idx_s82[hs]],
        'alpha': alpha[idx_s82[hs]], 'class': sd_s82['class'].values[nns[hs]].astype(str),
        'subClass': sd_s82['subClass'].fillna('').values[nns[hs]].astype(str),
        'z': pd.to_numeric(sd_s82['z'].values[nns[hs]], errors='coerce'),
        'zWarning': pd.to_numeric(pd.Series(sd_s82['zWarning'].values[nns[hs]]), errors='coerce').fillna(-1).astype(int).values,
    })
    s82_df.to_csv(p_s82, index=False)

    comb_idx = np.unique(np.concatenate([m_df['cw_idx'].values, s82_df['cw_idx'].values]))
    os.makedirs(g_dir, exist_ok=True)
    for cid, s in enumerate(range(0, len(comb_idx), 18000)):
        sl = comb_idx[s:s + 18000]
        run_chunk(cid, sl, ra[sl], dec[sl], g_dir)


def run_allsky_sdss_gaia_validation(ext_dir='.tmp/ext'):
    """Independent all-sky non-S82 SDSS DR16 + CatWISE2020 + Gaia DR3 purity check."""
    p_all = os.path.join(ext_dir, 'cw_sdss_allsky_matched.csv')
    p_s82 = os.path.join(ext_dir, 'cw_sdss_s82_matched.csv')
    g_files = sorted(glob.glob(os.path.join(ext_dir, 'gaia_sdss', 'gaia_chunk_*.csv.gz')))
    if not (os.path.exists(p_all) and os.path.exists(p_s82) and g_files):
        try:
            fetch_allsky_sdss_and_gaia(ext_dir=ext_dir)
            g_files = sorted(glob.glob(os.path.join(ext_dir, 'gaia_sdss', 'gaia_chunk_*.csv.gz')))
        except Exception as e:
            print(f'All-sky SDSS+Gaia fetch skipped: {e}', flush=True)
            return None
    if not (os.path.exists(p_all) and os.path.exists(p_s82) and g_files):
        return None

    df_all = pd.read_csv(p_all)
    df_s82 = pd.read_csv(p_s82)
    g_parts = []
    for fn in g_files:
        with gzip.open(fn, 'rt') as f:
            g_parts.append(pd.read_csv(f))
    gdf = pd.concat(g_parts, ignore_index=True)

    # Build lookup by cw_idx for ra, dec
    cw_ref = pd.concat([df_all[['cw_idx', 'cw_ra', 'cw_dec']], df_s82[['cw_idx', 'cw_ra', 'cw_dec']]]).drop_duplicates('cw_idx').set_index('cw_idx')
    idx_g = gdf['cw_idx'].values.astype(np.int64)
    in_ref = np.isin(idx_g, cw_ref.index.values)
    gdf = gdf.loc[in_ref].copy()
    idx_g = gdf['cw_idx'].values.astype(np.int64)
    cra = cw_ref.loc[idx_g, 'cw_ra'].values
    cdec = cw_ref.loc[idx_g, 'cw_dec'].values
    gdf['sep'] = angular_sep_deg(cra, cdec, gdf['gra'].values, gdf['gdec'].values) * 3600.0
    gdf = gdf[gdf['sep'] <= R_MATCH_FID].sort_values('sep').drop_duplicates('cw_idx', keep='first').set_index('cw_idx')

    def enrich(df_):
        d = df_.copy()
        d['subClass'] = d['subClass'].fillna('').astype(str)
        d['is_agn_gal'] = (d['class'] == 'GALAXY') & d['subClass'].str.contains('AGN|BROADLINE', case=False, regex=True)
        d['is_pure_gal'] = (d['class'] == 'GALAXY') & (~d['is_agn_gal'])
        d['is_qso'] = d['class'] == 'QSO'
        d['is_star'] = d['class'] == 'STAR'
        d['gaia_matched'] = d['cw_idx'].isin(gdf.index)
        m = d[d['gaia_matched']].copy().reset_index(drop=True)
        g = gdf.loc[m['cw_idx'].values].reset_index(drop=True)
        plx_snr, pm_snr = compute_astrom_snr_arrays(
            g['parallax'], g['parallax_error'], g['pm'],
            g['pmra'], g['pmra_error'], g['pmdec'], g['pmdec_error']
        )
        m['plx_snr'] = plx_snr; m['pm_snr'] = pm_snr
        m['ast5'] = np.maximum(plx_snr, pm_snr) >= 5.0
        p_gal = pd.to_numeric(g['classprob_dsc_combmod_galaxy'], errors='coerce').fillna(0).values
        in_gal = pd.to_numeric(g['in_galaxy_candidates'], errors='coerce').fillna(0).values == 1
        in_qso = pd.to_numeric(g['in_qso_candidates'], errors='coerce').fillna(0).values == 1
        m['ggal_old'] = (~m['ast5'].values) & ((p_gal >= 0.5) | in_gal)
        m['ggal_noqso'] = m['ggal_old'].values & (~in_qso)
        m['ggal_noqso_pgal05'] = (~m['ast5'].values) & in_gal & (~in_qso) & (p_gal >= 0.5)
        m['ggal_overlap_qso'] = m['ggal_old'].values & in_qso
        X = build_pure_morph_features(
            pd.to_numeric(g['phot_g_mean_mag'], errors='coerce').values,
            pd.to_numeric(g['bp_rp'], errors='coerce').values,
            pd.to_numeric(g['bp_g'], errors='coerce').values,
            pd.to_numeric(g['g_rp'], errors='coerce').values,
            pd.to_numeric(g['phot_bp_rp_excess_factor'], errors='coerce').values,
            m['w1'].values, m['w12'].values,
            pd.to_numeric(g['pm'], errors='coerce').values, pm_snr, plx_snr,
            pd.to_numeric(g['ruwe'], errors='coerce').values,
            pd.to_numeric(g['astrometric_excess_noise'], errors='coerce').values,
            pd.to_numeric(g['astrometric_excess_noise_sig'], errors='coerce').values,
            pd.to_numeric(g['ipd_gof_harmonic_amplitude'], errors='coerce').values,
            pd.to_numeric(g['ipd_frac_multi_peak'], errors='coerce').values,
            g['sep'].values,
        )
        return d, m, X

    d_s82, m_s82, X_s82 = enrich(df_s82)
    d_all, m_all, X_all = enrich(df_all)

    # Train pure-morphology HGBT strictly on Stripe 82, evaluate completely OUT-OF-FOOTPRINT on all-sky non-S82!
    clf = HistGradientBoostingClassifier(max_iter=150, max_depth=4, learning_rate=0.05, random_state=42)
    clf.fit(X_s82, m_s82['is_pure_gal'].values.astype(int))
    p_oof_all = clf.predict_proba(X_all)[:, 1]
    p_oof_all[m_all['ast5'].values] = 0.0
    m_all['cf_puregal_05'] = p_oof_all >= 0.5
    m_all['cf_puregal_07'] = p_oof_all >= 0.7

    def summarize_sel(df_m, flg):
        sub = df_m[flg]
        n = len(sub)
        nq = int(sub['is_qso'].sum())
        nag = int(sub['is_agn_gal'].sum())
        npg = int(sub['is_pure_gal'].sum())
        nst = int(sub['is_star'].sum())
        p_nq, se_nq, lo_nq, hi_nq = wilson_ci(nag + npg + nst, n)
        p_na, se_na, lo_na, hi_na = wilson_ci(npg, n)
        zw0 = sub[sub['zWarning'] == 0]
        p_na_zw0 = float(zw0['is_pure_gal'].mean()) if len(zw0) > 0 else float('nan')
        return {
            'n_spec': n, 'QSO': nq, 'GAL_AGN_BL': nag, 'GAL_nonAGN': npg, 'STAR': nst,
            'purity_nonQSO': p_nq, 'purity_nonQSO_se': se_nq, 'purity_nonQSO_w68': [lo_nq, hi_nq],
            'purity_nonAGN': p_na, 'purity_nonAGN_se': se_na, 'purity_nonAGN_w68': [lo_na, hi_na],
            'n_zWarning0': int(len(zw0)), 'purity_nonAGN_zWarning0': p_na_zw0,
            'z_med_nonAGN': float(np.nanmedian(sub.loc[sub['is_pure_gal'], 'z'])) if npg > 0 else float('nan'),
        }

    out = {
        'n_cw_sdss_allsky_nonS82': int(len(d_all)),
        'n_gaia_matched_06': int(len(m_all)),
        'n_north': int((d_all['glat'] >= 30).sum()),
        'n_south': int((d_all['glat'] <= -30).sum()),
        'selections_allsky_nonS82': {
            k: summarize_sel(m_all, m_all[k].values)
            for k in ('ggal_old', 'ggal_overlap_qso', 'ggal_noqso', 'ggal_noqso_pgal05', 'cf_puregal_05', 'cf_puregal_07')
        },
        'spatial_invariance_ggal_noqso': {
            'North_b_ge_30': summarize_sel(m_all, m_all['ggal_noqso'].values & (m_all['glat'].values >= 30)),
            'South_b_le_-30': summarize_sel(m_all, m_all['ggal_noqso'].values & (m_all['glat'].values <= -30)),
            'absb_30_45': summarize_sel(m_all, m_all['ggal_noqso'].values & (np.abs(m_all['glat'].values) < 45)),
            'absb_45_60': summarize_sel(m_all, m_all['ggal_noqso'].values & (np.abs(m_all['glat'].values) >= 45) & (np.abs(m_all['glat'].values) < 60)),
            'absb_60_90': summarize_sel(m_all, m_all['ggal_noqso'].values & (np.abs(m_all['glat'].values) >= 60)),
        },
        'spatial_invariance_cf_puregal_05': {
            'North_b_ge_30': summarize_sel(m_all, m_all['cf_puregal_05'].values & (m_all['glat'].values >= 30)),
            'South_b_le_-30': summarize_sel(m_all, m_all['cf_puregal_05'].values & (m_all['glat'].values <= -30)),
        },
        'lcdm_clustering_dipoles_from_nz': {
            's82_gaia_matched_nonAGN_b1p5': compute_empirical_cl1_lcdm(d_s82.loc[d_s82['gaia_matched'] & d_s82['is_pure_gal'], 'z'], 'const1p5'),
            's82_gaia_unmatched_nonAGN_b1p5': compute_empirical_cl1_lcdm(d_s82.loc[(~d_s82['gaia_matched']) & d_s82['is_pure_gal'], 'z'], 'const1p5'),
            's82_gaia_unmatched_nonAGN_bevol': compute_empirical_cl1_lcdm(d_s82.loc[(~d_s82['gaia_matched']) & d_s82['is_pure_gal'], 'z'], 'evolving'),
            'allsky_nonAGN_z_ge_0p3_b1p5': compute_empirical_cl1_lcdm(d_all.loc[d_all['is_pure_gal'] & (d_all['z'] >= 0.3), 'z'], 'const1p5'),
            'allsky_nonAGN_z_lt_0p3_b1p5': compute_empirical_cl1_lcdm(d_all.loc[d_all['is_pure_gal'] & (d_all['z'] < 0.3), 'z'], 'const1p5'),
        },
        'ellis_baldwin_gal_alpha': {
            's82_qso_mean_alpha': float(d_s82.loc[d_s82['is_qso'], 'alpha'].mean()),
            's82_puregal_zge03_mean_alpha': float(d_s82.loc[d_s82['is_pure_gal'] & (d_s82['z'] >= 0.3), 'alpha'].mean()),
            'allsky_qso_mean_alpha': float(d_all.loc[d_all['is_qso'], 'alpha'].mean()),
            'allsky_puregal_zge03_mean_alpha': float(d_all.loc[d_all['is_pure_gal'] & (d_all['z'] >= 0.3), 'alpha'].mean()),
        },
    }
    return out


def eval_marginalized_and_posterior(D_base, D_kin, C_sn_unit, C_clus, N_tot, fsky,
                                    f_tot, D_cont, aligned_D_clus=0.0, seed=42):
    """
    Compute exact prior-predictive p_marg, exact Bayesian posterior-predictive p_post
    (conditioning pi(theta) on D_obs under H0), exact direction-blind p_fwd, and
    exact 3D-vector p_vec + p_vec_post.
    """
    rng = np.random.default_rng(seed)
    mu = D_kin.copy()
    if aligned_D_clus > 0.0:
        mu = mu + aligned_D_clus * (D_kin / np.linalg.norm(D_kin))
    D_obs_amp = float(np.linalg.norm(D_base))

    M = len(f_tot)
    Dc = (D_base[None, :] - D_cont) / (1.0 - f_tot)[:, None]
    Dc_amp = np.linalg.norm(Dc, axis=1)

    # 1. Exact 2D grid + IS tail for conditional p_cond(theta)
    r_grid = np.linspace(max(1e-5, float(np.min(Dc_amp)) * 0.99), float(np.max(Dc_amp)) * 1.01, 45)
    f_lo, f_hi = float(np.min(f_tot)), float(np.max(f_tot))
    f_grid = np.linspace(f_lo - 1e-6, f_hi + 1e-6, 4) if (f_hi - f_lo) > 1e-9 else np.array([f_lo])
    logp_grid = np.empty((len(r_grid), len(f_grid)), dtype=np.float64)
    n_gmc = 500_000
    for jf, fv in enumerate(f_grid):
        c_sn = 4.0 * np.pi * fsky / ((1.0 - fv) * N_tot)
        C_jf = C_clus + c_sn * C_sn_unit
        L_jf = np.linalg.cholesky(C_jf)
        amps = np.sort(np.linalg.norm(mu[None, :] + rng.standard_normal((n_gmc, 3)) @ L_jf.T, axis=1))
        n_excs = n_gmc - np.searchsorted(amps, r_grid, side='left')
        for ir, rv in enumerate(r_grid):
            pv = (n_excs[ir] / n_gmc) if n_excs[ir] >= 100 else exact_sphere_tail_is(rv, mu, C_jf, n_is=80_000, rng=rng)
            logp_grid[ir, jf] = np.log(max(pv, 1e-300))
    if len(f_grid) == 1:
        p_cond = np.exp(np.interp(Dc_amp, r_grid, logp_grid[:, 0]))
    else:
        p_cond = np.exp(RegularGridInterpolator((r_grid, f_grid), logp_grid)(np.column_stack([Dc_amp, f_tot])))

    # 2. Direct joint MC for p_fwd & p_marg check
    c_sn_all = 4.0 * np.pi * fsky / ((1.0 - f_tot) * N_tot)
    C_all = C_clus[None, :, :] + c_sn_all[:, None, None] * C_sn_unit[None, :, :]
    L_all = np.linalg.cholesky(C_all)
    Dq = mu[None, :] + np.einsum('nij,nj->ni', L_all, rng.standard_normal((M, 3)))
    D_mock = (1.0 - f_tot)[:, None] * Dq + D_cont
    n_fwd = int(np.sum(np.linalg.norm(D_mock, axis=1) >= D_obs_amp))
    p_fwd = float(n_fwd / M) if n_fwd >= 50 else float(np.mean([
        exact_sphere_tail_is(D_obs_amp, (1.0 - f_tot[k]) * mu + D_cont[k], ((1.0 - f_tot[k]) ** 2) * C_all[k], n_is=10_000, rng=rng)
        for k in range(min(400, M))
    ]))

    # 3. Exact 3D vector chi2 & exact Bayesian posterior weights w_k proportional to p(D_obs | H0, theta_k)
    diff = Dc - mu[None, :]
    sol = np.linalg.solve(C_all, diff[:, :, None])[..., 0]
    chi2_vals = np.sum(diff * sol, axis=1)
    p_vec_cond = chi2.sf(chi2_vals, df=3)

    # log det(C_fwd) = 6 log(1 - f_tot) + log det(C_0) = 6 log(1 - f_tot) + 2 sum log diag(L_0)
    logdet_C0 = 2.0 * np.sum(np.log(np.diagonal(L_all, axis1=1, axis2=2)), axis=1)
    logdet_Cfwd = 6.0 * np.log(1.0 - f_tot) + logdet_C0
    logL = -0.5 * (logdet_Cfwd + chi2_vals)
    logw = logL - np.max(logL)
    w = np.exp(np.clip(logw, -700, 0))
    w /= np.sum(w)
    ess = float(1.0 / np.sum(w * w))

    p_marg = float(np.mean(p_cond))
    p_post = float(np.sum(w * p_cond))
    p_vec = float(np.mean(p_vec_cond))
    p_vec_post = float(np.sum(w * p_vec_cond))

    return {
        'p_marg': p_marg, 'sigma_marg': p_to_sigma(p_marg),
        'p_post': p_post, 'sigma_post': p_to_sigma(p_post), 'posterior_ess': ess,
        'p_fwd': p_fwd, 'sigma_fwd': p_to_sigma(p_fwd),
        'p_vec': p_vec, 'sigma_vec': p_to_sigma(p_vec),
        'p_vec_post': p_vec_post, 'sigma_vec_post': p_to_sigma(p_vec_post),
    }


def sample_isotropic_unit(n, rng):
    v = rng.standard_normal((n, 3))
    return v / np.linalg.norm(v, axis=1, keepdims=True)


def main():
    t0 = time.time()
    out_dir = os.environ.get('CW_OUT_DIR', os.path.dirname(os.path.abspath(__file__)))
    res = json.load(open(os.path.join(out_dir, 'analysis_results.json')))
    maps = np.load(os.path.join(out_dir, 'catwise_derived_maps_nside64.npz'))

    mask64 = maps['mask64'].astype(np.float64)
    good = mask64 > 0
    fsky = float(np.mean(good))
    N_tot = float(np.sum(maps['counts_raw'][good]))

    # 1. All-sky out-of-footprint SDSS+CatWISE+Gaia validation & LCDM n_gal(z)
    #    Preserve cached all-sky SDSS validation if raw catalogs are not present locally.
    ext_json_path = os.path.join(out_dir, 'extended_validation_results.json')
    prev_allsky = None
    if os.path.exists(ext_json_path):
        try:
            prev_allsky = json.load(open(ext_json_path)).get('allsky_sdss_gaia_validation')
        except Exception:
            prev_allsky = None
    allsky = run_allsky_sdss_gaia_validation('.tmp/ext')
    if allsky is None and prev_allsky is not None:
        allsky = prev_allsky
        print('Loaded preserved allsky_sdss_gaia_validation from existing extended_validation_results.json', flush=True)
    if allsky is not None:
        print('=== ALL-SKY OUT-OF-FOOTPRINT SDSS DR16 x CATWISE x GAIA VALIDATION ===', flush=True)
        print(f"Non-S82 matched: {allsky['n_cw_sdss_allsky_nonS82']} (Gaia<=0.6\": {allsky['n_gaia_matched_06']}, North={allsky['n_north']}, South={allsky['n_south']})")
        for k, v in allsky['selections_allsky_nonS82'].items():
            print(f"  {k:20s}: N_spec={v['n_spec']:4d} | Q={v['QSO']:3d}, GA={v['GAL_AGN_BL']:3d}, GN={v['GAL_nonAGN']:3d} | "
                  f"pi(nonQSO)={v['purity_nonQSO']:.3f}+-{v['purity_nonQSO_se']:.3f}, pi(nonAGN)={v['purity_nonAGN']:.3f}+-{v['purity_nonAGN_se']:.3f} (zw0:{v['purity_nonAGN_zWarning0']:.3f})")
        print('  Spatial invariance ggal_noqso:')
        for rk, rv in allsky['spatial_invariance_ggal_noqso'].items():
            print(f"    {rk:16s}: N={rv['n_spec']:3d}, pi(nonAGN)={rv['purity_nonAGN']:.3f}+-{rv['purity_nonAGN_se']:.3f}, pi(nonQSO)={rv['purity_nonQSO']:.3f}+-{rv['purity_nonQSO_se']:.3f}")
        print('  LCDM D1_clus_rms from empirical n_gal(z):')
        for lk, lv in allsky['lcdm_clustering_dipoles_from_nz'].items():
            print(f"    {lk:34s}: N={lv['n_z']:3d}, z_med={lv['z_median']:.3f}, D1_clus(RSD)={lv['D1_clus_rms_RSD']*1e3:.2f}e-3")

    # 2. Rebuild covariance basis from saved pseudo-Cl & LCDM Cl
    lmax64 = 3 * 64 - 1
    cl_sn_b = 4.0 * np.pi * fsky / N_tot
    cl_rsd = compute_catwise_cl(lmax=lmax64, nz=1500, nk=750, kmax=0.15, include_rsd=True)
    cl_b25 = np.maximum(cl_rsd, 0.0) * (1.07 * cl_sn_b / max(cl_rsd[3], 1e-12))
    pcl_c = np.array(res['pseudo_cl']['after_unbiased'])
    cl_sn_c = res['pseudo_cl']['C_SN_after_unbiased']
    cl_dsub = np.maximum(pcl_c - cl_sn_c, 0.0)
    cl_data = np.zeros(lmax64 + 1)
    cl_data[2:96] = cl_dsub[2:96]; cl_data[96:] = float(np.median(cl_dsub[15:65]))
    cov_basis = precompute_harmonic_cov_basis(64, mask64, {'LCDM_RSD': cl_rsd, 'Bashir25_C3cal': cl_b25, 'Data_pseudoCl': cl_data}, lmax_proj=128)

    D_base = np.array(res['dipole_refits']['baseline_ecl_MD']['D_vec'])
    D_kin = kinematic_dipole_vec(x=1.7, alpha=1.26)
    # High-z galaxy kinematic dipole using completeness-corrected Stripe 82 x_gal=1.624, alpha_gal=1.217 -> 6.91e-3
    D_kin_hizgal = kinematic_dipole_vec(x=1.624, alpha=1.217)
    D1_hiz_rms = allsky['lcdm_clustering_dipoles_from_nz']['s82_gaia_unmatched_nonAGN_b1p5']['D1_clus_rms_RSD'] if allsky else 3.61252e-3

    fit_a = fit_dipole_lstsq(maps['counts_ast5_net'].astype(float), mask64)
    fit_g = fit_dipole_lstsq(maps['counts_ggal_noqso_net'].astype(float), mask64)
    fit_cf = fit_dipole_lstsq(maps['counts_cf_puregal_05_net'].astype(float), mask64)
    fit_l = fit_dipole_lstsq(maps['counts_local_2mrs'].astype(float), mask64)
    f_s_lo = float(np.sum(maps['counts_ast5_net'][good]) / N_tot)
    f_g_lo = res['meta']['galaxy_floors']['f_gal_floor_ggal_noqso_strict_nonAGN']
    f_g_unstrat = res['meta']['galaxy_floors']['f_gal_s82_spec_strict_nonAGN']
    f_cf_lo = res['meta']['galaxy_floors']['f_gal_floor_cf_puregal_05_nonAGN']
    f_loc = float(np.sum(maps['counts_local_2mrs'][good]) / N_tot)

    # Exact Gaia-stratified Stripe 82 upper limits (51.38% matched * 133/6761 + 48.62% unmatched * 447/1808 = 13.030%)
    f_mat_sky = float(res['census']['gaia_matched_06_nearest']['frac'])
    f_unm_sky = float(res['census']['gaia_unmatched_06_nearest']['frac'])
    gm = res['sdss_s82_calibration']['at_0p6_arcsec']['gaia_matched']
    gu = res['sdss_s82_calibration']['at_0p6_arcsec']['gaia_unmatched']
    f_g_hi = float(f_mat_sky * (gm['gal_nonAGN'] / gm['n_spec']) + f_unm_sky * (gu['gal_nonAGN'] / gu['n_spec']))
    f_g_loz_hi = float(f_mat_sky * (gm['n_puregal_z_lt_0p3'] / gm['n_spec']) + f_unm_sky * (gu['n_puregal_z_lt_0p3'] / gu['n_spec']))
    f_g_hiz_hi = float(f_g_hi - f_g_loz_hi)

    D_s_v, c_Ds = fit_a['D_vec'], fit_a['cov_D']
    D_g_v, c_Dg = fit_g['D_vec'], fit_g['cov_D']
    D_cf_v, c_Dcf = fit_cf['D_vec'], fit_cf['cov_D']
    D_l_v = fit_l['D_vec']

    c1_clus = (4.0 * np.pi / 9.0) * (0.81e-3 ** 2)
    scens = [
        ('S0', np.zeros((3, 3)), 0.0),
        ('B25_S1', cov_basis['C_clus_l2p']['Bashir25_C3cal'], 0.0),
        ('B25_S2', cov_basis['C_clus_l2p']['Bashir25_C3cal'] + c1_clus * cov_basis['C_l1_unit'], 0.0),
        ('B25_S3', cov_basis['C_clus_l2p']['Bashir25_C3cal'], 0.81e-3),
        ('B25_S5', cov_basis['C_clus_l2p']['Bashir25_C3cal'], 1.48e-3),
        ('DataCl_S1', cov_basis['C_clus_l2p']['Data_pseudoCl'], 0.0),
    ]

    M = 150_000
    rng = np.random.default_rng(2026)

    def trunc_norm(mean, sd, lo, hi, n, rng_):
        out_ = np.empty(n)
        done = 0
        while done < n:
            x = rng_.normal(mean, sd, size=max(n - done, 10000) * 2)
            x = x[(x >= lo) & (x <= hi)]
            k = min(len(x), n - done)
            out_[done:done + k] = x[:k]
            done += k
        return out_

    # Construct 11 Gaia-stratified (13.03%) prior/physical sensitivity models + legacy 6.77% anchor
    models_spec = {}

    # 1. Stratified single-pop 13.03% Uniform (shared ggal_noqso dipole)
    fs = rng.uniform(f_s_lo, 0.005, M)
    fg = rng.uniform(f_g_lo, f_g_hi, M)
    Ds = rng.multivariate_normal(D_s_v, c_Ds, size=M)
    Dg = rng.multivariate_normal(D_g_v, c_Dg, size=M)
    models_spec['strat_1pop_13pct_uniform'] = (fs + fg + f_loc, fs[:, None] * Ds + fg[:, None] * Dg + (f_loc * D_l_v)[None, :])

    # 2. Stratified single-pop 13.03% Log-uniform (Jeffreys)
    fs_lu = np.exp(rng.uniform(np.log(f_s_lo), np.log(0.005), M))
    fg_lu = np.exp(rng.uniform(np.log(f_g_lo), np.log(f_g_hi), M))
    models_spec['strat_1pop_13pct_log_uniform'] = (fs_lu + fg_lu + f_loc, fs_lu[:, None] * Ds + fg_lu[:, None] * Dg + (f_loc * D_l_v)[None, :])

    # 3. Stratified single-pop 13.03% Floor-peaked triangular
    fs_tr = rng.triangular(f_s_lo, f_s_lo, 0.005, M)
    fg_tr = rng.triangular(f_g_lo, f_g_lo, f_g_hi, M)
    models_spec['strat_1pop_13pct_triangular'] = (fs_tr + fg_tr + f_loc, fs_tr[:, None] * Ds + fg_tr[:, None] * Dg + (f_loc * D_l_v)[None, :])

    # 4. Stratified single-pop 13.03% S82-anchored truncated Gaussian (centered at stratified midpoint 8.5%+-3.0%, stars 0.35%+-0.12%)
    fs_tn = trunc_norm(0.00348, 0.0012, f_s_lo, 0.005, M, rng)
    fg_tn = trunc_norm(0.085, 0.030, f_g_lo, f_g_hi, M, rng)
    models_spec['strat_1pop_13pct_truncnorm'] = (fs_tn + fg_tn + f_loc, fs_tn[:, None] * Ds + fg_tn[:, None] * Dg + (f_loc * D_l_v)[None, :])

    # 5. Stratified single-pop 13.03% Pure-morphology cf_puregal_05 (aligned dipole stress test)
    fg_cf = rng.uniform(f_cf_lo, f_g_hi, M)
    Dcf = rng.multivariate_normal(D_cf_v, c_Dcf, size=M)
    models_spec['strat_1pop_13pct_puremorph_cf05'] = (fs + fg_cf + f_loc, fs[:, None] * Ds + fg_cf[:, None] * Dcf + (f_loc * D_l_v)[None, :])

    # 6. Stratified single-pop 13.03% Isotropic unknown-direction unseen contaminants (at empirical low-z amplitude)
    Ds_iso = np.linalg.norm(Ds, axis=1)[:, None] * sample_isotropic_unit(M, rng)
    Dg_iso = np.linalg.norm(Dg, axis=1)[:, None] * sample_isotropic_unit(M, rng)
    D_id_fixed = f_s_lo * Ds + f_g_lo * Dg + (f_loc * D_l_v)[None, :]
    models_spec['strat_1pop_13pct_iso_unseen'] = (
        fs + fg + f_loc,
        D_id_fixed + (fs - f_s_lo)[:, None] * Ds_iso + (fg - f_g_lo)[:, None] * Dg_iso
    )

    # 7. Stratified physical two-population 13.03% (z<0.3 up to 3.29% w/ ggal_noqso + z>=0.3 up to 9.74% w/ high-z LCDM+kin)
    fg_loz = rng.uniform(f_g_lo, f_g_loz_hi, M)
    fg_hiz = rng.uniform(0.0, f_g_hiz_hi, M)
    Dg_hiz = D_kin_hizgal[None, :] + rng.normal(0.0, D1_hiz_rms / np.sqrt(3.0), size=(M, 3))
    models_spec['strat_2pop_13pct_ggal_hizLCDM'] = (
        fs + fg_loz + fg_hiz + f_loc,
        fs[:, None] * Ds + fg_loz[:, None] * Dg + fg_hiz[:, None] * Dg_hiz + (f_loc * D_l_v)[None, :]
    )

    # 8. Stratified physical two-population 13.03% with cf_puregal_05 for low-z (z<0.3 up to 3.29%) + high-z LCDM+kin (9.74%)
    fg_loz_cf = rng.uniform(f_cf_lo, f_g_loz_hi, M)
    models_spec['strat_2pop_13pct_cf05_hizLCDM'] = (
        fs + fg_loz_cf + fg_hiz + f_loc,
        fs[:, None] * Ds + fg_loz_cf[:, None] * Dcf + fg_hiz[:, None] * Dg_hiz + (f_loc * D_l_v)[None, :]
    )

    # 9. Stratified physical two-population 13.03% with isotropic unseen low-z + high-z LCDM+kin
    models_spec['strat_2pop_13pct_iso_loz_hizLCDM'] = (
        fs + fg_loz + fg_hiz + f_loc,
        D_id_fixed + (fs - f_s_lo)[:, None] * Ds_iso + (fg_loz - f_g_lo)[:, None] * Dg_iso + fg_hiz[:, None] * Dg_hiz
    )

    # 10. High-z systematic dipole stress test: low-z 3.29% ggal_noqso + high-z 9.74% with inflated 20e-3 isotropic RMS dipole
    Dg_hiz_sys20 = D_kin_hizgal[None, :] + rng.normal(0.0, 0.020 / np.sqrt(3.0), size=(M, 3))
    models_spec['strat_2pop_13pct_hiz_sys20e3_iso'] = (
        fs + fg_loz + fg_hiz + f_loc,
        fs[:, None] * Ds + fg_loz[:, None] * Dg + fg_hiz[:, None] * Dg_hiz_sys20 + (f_loc * D_l_v)[None, :]
    )

    # 11. Legacy unstratified 6.77% uniform anchor (Round 1 reference)
    fg_leg = rng.uniform(f_g_lo, f_g_unstrat, M)
    models_spec['legacy_unstrat_6p77pct_uniform'] = (fs + fg_leg + f_loc, fs[:, None] * Ds + fg_leg[:, None] * Dg + (f_loc * D_l_v)[None, :])

    print('\n=== EXTENDED MARGINALIZED & POSTERIOR-PREDICTIVE SENSITIVITY ===', flush=True)
    sens_out = {}
    for j_m, (mname, (ft, dc_sum)) in enumerate(models_spec.items()):
        Dc = (D_base[None, :] - dc_sum) / (1.0 - ft)[:, None]
        Dc_amp = np.linalg.norm(Dc, axis=1)
        mres = {
            'D_clean_med_e3': float(np.median(Dc_amp) * 1e3),
            'D_clean_16_84_e3': [float(x * 1e3) for x in np.percentile(Dc_amp, [16, 84])],
            'scenarios': {},
        }
        for j_s, (sname, C_cl, al_d) in enumerate(scens):
            mres['scenarios'][sname] = eval_marginalized_and_posterior(
                D_base, D_kin, cov_basis['C_sn_unit'], C_cl, N_tot, fsky,
                ft, dc_sum, aligned_D_clus=al_d, seed=3000 + 100 * j_m + j_s
            )
        sens_out[mname] = mres
        s0, b1, b3 = mres['scenarios']['S0'], mres['scenarios']['B25_S1'], mres['scenarios']['B25_S3']
        print(f"  {mname:28s} | D={mres['D_clean_med_e3']:5.2f} [{mres['D_clean_16_84_e3'][0]:5.2f},{mres['D_clean_16_84_e3'][1]:5.2f}] | "
              f"S0: marg={s0['sigma_marg']:.2f} post={s0['sigma_post']:.2f}(ESS={s0['posterior_ess']:.0f}) fwd={s0['sigma_fwd']:.2f} vec={s0['sigma_vec']:.2f} | "
              f"B25 S1: marg={b1['sigma_marg']:.2f} post={b1['sigma_post']:.2f} fwd={b1['sigma_fwd']:.2f} | B25 S3: marg={b3['sigma_marg']:.2f}", flush=True)

    full_out = {
        'allsky_sdss_gaia_validation': allsky,
        'marginalized_sensitivity_suite': sens_out,
        'D1_hiz_gal_rms_RSD_used': float(D1_hiz_rms),
        'runtime_sec': float(time.time() - t0),
    }
    with open(os.path.join(out_dir, 'extended_validation_results.json'), 'w') as f:
        json.dump(full_out, f, indent=2)

    # Generate Figure 5: All-sky purity spatial invariance + Marginalized sensitivity comparison!
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.2))

    if allsky is not None:
        s82_gg = res['sdss_s82_calibration']['at_0p6_arcsec']['ggal_noqso']
        s82_cf = res['sdss_s82_calibration']['at_0p6_arcsec']['cf_puregal_05_oof']
        s82_old = res['sdss_s82_calibration']['at_0p6_arcsec']['ggal_old_BIASED']
        as_sel = allsky['selections_allsky_nonS82']
        sp_inv = allsky['spatial_invariance_ggal_noqso']
        cats = [
            ('ggal_old\n(S82)', s82_old['purity_puregal_only'], s82_old['purity_puregal_only_wilson68'], s82_old['purity_nonQSO'], s82_old['purity_nonQSO_wilson68']),
            ('ggal_old\n(All-sky)', as_sel['ggal_old']['purity_nonAGN'], as_sel['ggal_old']['purity_nonAGN_w68'], as_sel['ggal_old']['purity_nonQSO'], as_sel['ggal_old']['purity_nonQSO_w68']),
            ('ggal_noqso\n(S82)', s82_gg['purity_puregal_only'], s82_gg['purity_puregal_only_wilson68'], s82_gg['purity_nonQSO'], s82_gg['purity_nonQSO_wilson68']),
            ('ggal_noqso\n(All-sky)', as_sel['ggal_noqso']['purity_nonAGN'], as_sel['ggal_noqso']['purity_nonAGN_w68'], as_sel['ggal_noqso']['purity_nonQSO'], as_sel['ggal_noqso']['purity_nonQSO_w68']),
            ('ggal_noqso\n(North)', sp_inv['North_b_ge_30']['purity_nonAGN'], sp_inv['North_b_ge_30']['purity_nonAGN_w68'], sp_inv['North_b_ge_30']['purity_nonQSO'], sp_inv['North_b_ge_30']['purity_nonQSO_w68']),
            ('ggal_noqso\n(South)', sp_inv['South_b_le_-30']['purity_nonAGN'], sp_inv['South_b_le_-30']['purity_nonAGN_w68'], sp_inv['South_b_le_-30']['purity_nonQSO'], sp_inv['South_b_le_-30']['purity_nonQSO_w68']),
            ('cf_puregal\n(S82 OOF)', s82_cf['purity_puregal_only'], s82_cf['purity_puregal_only_wilson68'], s82_cf['purity_nonQSO'], s82_cf['purity_nonQSO_wilson68']),
            ('cf_puregal\n(All-sky)', as_sel['cf_puregal_05']['purity_nonAGN'], as_sel['cf_puregal_05']['purity_nonAGN_w68'], as_sel['cf_puregal_05']['purity_nonQSO'], as_sel['cf_puregal_05']['purity_nonQSO_w68']),
        ]
        x = np.arange(len(cats))
        for i, (lbl, pna, ci_na, pnq, ci_nq) in enumerate(cats):
            axes[0].errorbar(i - 0.14, 100 * pna, yerr=[[100 * (pna - ci_na[0])], [100 * (ci_na[1] - pna)]],
                             fmt='o', color='navy', capsize=3.5, label='Strict non-AGN purity' if i == 0 else None)
            axes[0].errorbar(i + 0.14, 100 * pnq, yerr=[[100 * (pnq - ci_nq[0])], [100 * (ci_nq[1] - pnq)]],
                             fmt='s', color='teal', capsize=3.5, label='Non-QSO purity (incl. AGN/BL)' if i == 0 else None)
        axes[0].axvline(1.5, color='gray', ls=':', lw=0.9)
        axes[0].axvline(5.5, color='gray', ls=':', lw=0.9)
        axes[0].set_xticks(x); axes[0].set_xticklabels([c[0] for c in cats], fontsize=7.6)
        axes[0].set_ylabel('Spectroscopic Purity [%] (Wilson 68% CI)')
        axes[0].set_ylim(0, 105)
        axes[0].set_title('Stripe 82 vs Independent All-Sky SDSS DR16 Purity & Spatial Invariance')
        axes[0].legend(fontsize=7.6, loc='lower right'); axes[0].grid(alpha=0.3)

    # Panel B: Marginalized p_marg vs posterior-predictive p_post vs p_fwd across prior/physical models (B25 S1 & S0!)
    m_order = [
        ('strat_1pop_13pct_uniform', '1-pop 13%\nUniform'),
        ('strat_1pop_13pct_log_uniform', '1-pop 13%\nLog-unif.'),
        ('strat_1pop_13pct_triangular', '1-pop 13%\nTriangular'),
        ('strat_1pop_13pct_puremorph_cf05', '1-pop 13%\ncf_puregal'),
        ('strat_1pop_13pct_iso_unseen', '1-pop 13%\nIso. unseen'),
        ('strat_2pop_13pct_ggal_hizLCDM', '2-pop 13%\nlow-z+hi-z'),
        ('strat_2pop_13pct_cf05_hizLCDM', '2-pop 13%\ncf05+hi-z'),
        ('strat_2pop_13pct_iso_loz_hizLCDM', '2-pop 13%\niso+hi-z'),
        ('strat_2pop_13pct_hiz_sys20e3_iso', '2-pop 13%\nhi-z 20e-3'),
    ]
    xm = np.arange(len(m_order))
    w = 0.25
    axes[1].bar(xm - w, [sens_out[k]['scenarios']['B25_S1']['sigma_marg'] for k, _ in m_order], width=w, color='#1f77b4', label=r'Adopted prior-pred. $p_{\mathrm{marg}}$ (B25 S1)')
    axes[1].bar(xm,     [sens_out[k]['scenarios']['B25_S1']['sigma_post'] for k, _ in m_order], width=w, color='#2ca02c', label=r'Posterior-pred. $p_{\mathrm{post}}$ (B25 S1)')
    axes[1].bar(xm + w, [sens_out[k]['scenarios']['B25_S1']['sigma_fwd']  for k, _ in m_order], width=w, color='#ff7f0e', label=r'Dir.-blind raw $p_{\mathrm{fwd}}$ (B25 S1)')
    axes[1].plot(xm, [sens_out[k]['scenarios']['S0']['sigma_marg'] for k, _ in m_order], 'ko--', ms=4.5, lw=1.2, label=r'Adopted $p_{\mathrm{marg}}$ (S0, no clus.)')
    axes[1].axvline(4.5, color='gray', ls='--', lw=0.9, alpha=0.7)
    axes[1].axhline(3.0, color='black', ls=':', lw=0.8, alpha=0.6)
    axes[1].axhline(2.0, color='gray', ls=':', lw=0.8, alpha=0.5)
    axes[1].set_xticks(xm); axes[1].set_xticklabels([lbl for _, lbl in m_order], fontsize=6.7)
    axes[1].set_ylabel(r'One-sided Gaussian significance [$\sigma$]')
    axes[1].set_ylim(0, 6.0)
    axes[1].set_title(r'Gaia-Stratified 13.03% Sensitivity: 1-Pop vs Physical 2-Pop Models')
    axes[1].legend(fontsize=6.8, loc='upper center', ncol=2, frameon=True, framealpha=0.9)
    axes[1].grid(axis='y', alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, 'figures', 'extended_validation.png'), dpi=160)
    plt.close(fig)
    print(f'COMPLETE in {time.time()-t0:.1f}s -> {out_dir}/extended_validation_results.json & figures/extended_validation.png', flush=True)


def plot_only_from_json(out_dir=None):
    """Regenerate figures/extended_validation.png directly from saved JSONs."""
    if out_dir is None:
        out_dir = os.environ.get('CW_OUT_DIR', os.path.dirname(os.path.abspath(__file__)))
    res = json.load(open(os.path.join(out_dir, 'analysis_results.json')))
    ext = json.load(open(os.path.join(out_dir, 'extended_validation_results.json')))
    allsky = ext['allsky_sdss_gaia_validation']
    sens_out = ext['marginalized_sensitivity_suite']

    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.3))
    s82_gg = res['sdss_s82_calibration']['at_0p6_arcsec']['ggal_noqso']
    s82_cf = res['sdss_s82_calibration']['at_0p6_arcsec']['cf_puregal_05_oof']
    s82_old = res['sdss_s82_calibration']['at_0p6_arcsec']['ggal_old_BIASED']
    as_sel = allsky['selections_allsky_nonS82']
    sp_inv = allsky['spatial_invariance_ggal_noqso']
    cats = [
        ('ggal_old\n(S82)', s82_old['purity_puregal_only'], s82_old['purity_puregal_only_wilson68'], s82_old['purity_nonQSO'], s82_old['purity_nonQSO_wilson68']),
        ('ggal_old\n(All-sky)', as_sel['ggal_old']['purity_nonAGN'], as_sel['ggal_old']['purity_nonAGN_w68'], as_sel['ggal_old']['purity_nonQSO'], as_sel['ggal_old']['purity_nonQSO_w68']),
        ('ggal_noqso\n(S82)', s82_gg['purity_puregal_only'], s82_gg['purity_puregal_only_wilson68'], s82_gg['purity_nonQSO'], s82_gg['purity_nonQSO_wilson68']),
        ('ggal_noqso\n(All-sky)', as_sel['ggal_noqso']['purity_nonAGN'], as_sel['ggal_noqso']['purity_nonAGN_w68'], as_sel['ggal_noqso']['purity_nonQSO'], as_sel['ggal_noqso']['purity_nonQSO_w68']),
        ('ggal_noqso\n(North)', sp_inv['North_b_ge_30']['purity_nonAGN'], sp_inv['North_b_ge_30']['purity_nonAGN_w68'], sp_inv['North_b_ge_30']['purity_nonQSO'], sp_inv['North_b_ge_30']['purity_nonQSO_w68']),
        ('ggal_noqso\n(South)', sp_inv['South_b_le_-30']['purity_nonAGN'], sp_inv['South_b_le_-30']['purity_nonAGN_w68'], sp_inv['South_b_le_-30']['purity_nonQSO'], sp_inv['South_b_le_-30']['purity_nonQSO_w68']),
        ('cf_puregal\n(S82 OOF)', s82_cf['purity_puregal_only'], s82_cf['purity_puregal_only_wilson68'], s82_cf['purity_nonQSO'], s82_cf['purity_nonQSO_wilson68']),
        ('cf_puregal\n(All-sky)', as_sel['cf_puregal_05']['purity_nonAGN'], as_sel['cf_puregal_05']['purity_nonAGN_w68'], as_sel['cf_puregal_05']['purity_nonQSO'], as_sel['cf_puregal_05']['purity_nonQSO_w68']),
    ]
    x = np.arange(len(cats))
    for i, (lbl, pna, ci_na, pnq, ci_nq) in enumerate(cats):
        axes[0].errorbar(i - 0.14, 100 * pna, yerr=[[100 * (pna - ci_na[0])], [100 * (ci_na[1] - pna)]],
                         fmt='o', color='navy', capsize=3.5, label='Strict non-AGN purity' if i == 0 else None)
        axes[0].errorbar(i + 0.14, 100 * pnq, yerr=[[100 * (pnq - ci_nq[0])], [100 * (ci_nq[1] - pnq)]],
                         fmt='s', color='teal', capsize=3.5, label='Non-QSO purity (incl. AGN/BL)' if i == 0 else None)
    axes[0].axvline(1.5, color='gray', ls=':', lw=0.9)
    axes[0].axvline(5.5, color='gray', ls=':', lw=0.9)
    axes[0].set_xticks(x); axes[0].set_xticklabels([c[0] for c in cats], fontsize=7.6)
    axes[0].set_ylabel('Spectroscopic Purity [%] (Wilson 68% CI)')
    axes[0].set_ylim(0, 105)
    axes[0].set_title('Stripe 82 vs Independent All-Sky SDSS DR16 Purity & Spatial Invariance')
    axes[0].legend(fontsize=7.6, loc='lower right'); axes[0].grid(alpha=0.3)

    m_order = [
        ('strat_1pop_13pct_uniform', '1-pop 13%\nUniform'),
        ('strat_1pop_13pct_log_uniform', '1-pop 13%\nLog-unif.'),
        ('strat_1pop_13pct_triangular', '1-pop 13%\nTriangular'),
        ('strat_1pop_13pct_puremorph_cf05', '1-pop 13%\ncf_puregal'),
        ('strat_1pop_13pct_iso_unseen', '1-pop 13%\nIso. unseen'),
        ('strat_2pop_13pct_ggal_hizLCDM', '2-pop 13%\nlow-z+hi-z'),
        ('strat_2pop_13pct_cf05_hizLCDM', '2-pop 13%\ncf05+hi-z'),
        ('strat_2pop_13pct_iso_loz_hizLCDM', '2-pop 13%\niso+hi-z'),
        ('strat_2pop_13pct_hiz_sys20e3_iso', '2-pop 13%\nhi-z 20e-3'),
    ]
    xm = np.arange(len(m_order))
    w = 0.25
    axes[1].bar(xm - w, [sens_out[k]['scenarios']['B25_S1']['sigma_marg'] for k, _ in m_order], width=w, color='#1f77b4', label=r'Adopted prior-pred. $p_{\mathrm{marg}}$ (B25 S1)')
    axes[1].bar(xm,     [sens_out[k]['scenarios']['B25_S1']['sigma_post'] for k, _ in m_order], width=w, color='#2ca02c', label=r'Posterior-pred. $p_{\mathrm{post}}$ (B25 S1)')
    axes[1].bar(xm + w, [sens_out[k]['scenarios']['B25_S1']['sigma_fwd']  for k, _ in m_order], width=w, color='#ff7f0e', label=r'Dir.-blind raw $p_{\mathrm{fwd}}$ (B25 S1)')
    axes[1].plot(xm, [sens_out[k]['scenarios']['S0']['sigma_marg'] for k, _ in m_order], 'ko--', ms=4.5, lw=1.2, label=r'Adopted $p_{\mathrm{marg}}$ (S0, no clus.)')
    axes[1].axvline(4.5, color='gray', ls='--', lw=0.9, alpha=0.7)
    axes[1].axhline(3.0, color='black', ls=':', lw=0.8, alpha=0.6)
    axes[1].axhline(2.0, color='gray', ls=':', lw=0.8, alpha=0.5)
    axes[1].set_xticks(xm); axes[1].set_xticklabels([lbl for _, lbl in m_order], fontsize=6.7)
    axes[1].set_ylabel(r'One-sided Gaussian significance [$\sigma$]')
    axes[1].set_ylim(0, 6.0)
    axes[1].set_title(r'Gaia-Stratified 13.03% Sensitivity: 1-Pop vs Physical 2-Pop Models')
    axes[1].legend(fontsize=6.8, loc='upper center', ncol=2, frameon=True, framealpha=0.9)
    axes[1].grid(axis='y', alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, 'figures', 'extended_validation.png'), dpi=160)
    plt.close(fig)
    print('Regenerated', os.path.join(out_dir, 'figures', 'extended_validation.png'))


if __name__ == '__main__':
    main()

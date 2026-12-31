"""
Stripe 82 Gaia-stratification, spectroscopic-completeness, targeting-program
(`sourceType` / `eboss_target2`), W1-bin stratification, and SDSS PhotoPrimary
morphology audit for PC-006489 (Review Round 2 Point 1).

Reads cached Stripe 82 files in `.tmp/s82_diag/` (if present) or derives the
exact Gaia-stratified bounds directly from `analysis_results.json`.
Writes `s82_stratification_audit.json` into the submission directory.
"""
import os, sys, io, gzip, json, time, urllib.request, urllib.parse
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from healpix_utils import dir2vec
from analyze_dipole import angular_sep_deg
from run_full_analysis import wilson_ci
from extended_validation import compute_empirical_cl1_lcdm


def main():
    out_dir = os.environ.get('CW_OUT_DIR', os.path.dirname(os.path.abspath(__file__)))
    diag_dir = os.environ.get('CW_S82_DIAG_DIR', '.tmp/s82_diag')
    res = json.load(open(os.path.join(out_dir, 'analysis_results.json')))

    # 1. Exact Gaia-stratified rates from the primary analysis_results.json census & S82 calibration
    f_mat = float(res['census']['gaia_matched_06_nearest']['frac'])
    f_unm = float(res['census']['gaia_unmatched_06_nearest']['frac'])
    gm = res['sdss_s82_calibration']['at_0p6_arcsec']['gaia_matched']
    gu = res['sdss_s82_calibration']['at_0p6_arcsec']['gaia_unmatched']

    def strat_rate(k_m, n_m, k_u, n_u):
        pm, sem, _, _ = wilson_ci(k_m, n_m)
        pu, seu, _, _ = wilson_ci(k_u, n_u)
        r = f_mat * pm + f_unm * pu
        se = float(np.sqrt((f_mat * sem) ** 2 + (f_unm * seu) ** 2))
        return {
            'matched_rate': pm, 'matched_se': sem, 'matched_k': int(k_m), 'matched_n': int(n_m),
            'unmatched_rate': pu, 'unmatched_se': seu, 'unmatched_k': int(k_u), 'unmatched_n': int(n_u),
            'matched_contrib': float(f_mat * pm), 'unmatched_contrib': float(f_unm * pu),
            'stratified_rate': float(r), 'stratified_se': se,
        }

    s82_gm_f = gm['total'] / (gm['total'] + gu['total'])
    s82_gu_f = gu['total'] / (gm['total'] + gu['total'])
    strat = {
        'fullsky_gaia_matched_share': f_mat,
        'fullsky_gaia_unmatched_share': f_unm,
        's82_matched_spec_completeness': float(gm['n_spec'] / gm['total']),
        's82_unmatched_spec_completeness': float(gu['n_spec'] / gu['total']),
        'completeness_ratio_matched_over_unmatched': float((gm['n_spec'] / gm['total']) / (gu['n_spec'] / gu['total'])),
        'unstratified_pooled_strict_nonAGN': float((gm['gal_nonAGN'] + gu['gal_nonAGN']) / (gm['n_spec'] + gu['n_spec'])),
        'strict_nonAGN_gal': strat_rate(gm['gal_nonAGN'], gm['n_spec'], gu['gal_nonAGN'], gu['n_spec']),
        'strict_nonAGN_gal_s82_weights': float(s82_gm_f * (gm['gal_nonAGN'] / gm['n_spec']) + s82_gu_f * (gu['gal_nonAGN'] / gu['n_spec'])),
        'strict_nonAGN_gal_zWarning0': float(f_mat * gm['purity_nonAGN_zWarning0'] + f_unm * gu['purity_nonAGN_zWarning0']),
        'all_galaxy_incl_AGN_BL': strat_rate(gm['GALAXY'], gm['n_spec'], gu['GALAXY'], gu['n_spec']),
        'all_nonQSO': strat_rate(gm['GALAXY'] + gm['STAR'], gm['n_spec'], gu['GALAXY'] + gu['STAR'], gu['n_spec']),
        'strict_nonAGN_gal_lowz_lt_0p3': strat_rate(gm['n_puregal_z_lt_0p3'], gm['n_spec'], gu['n_puregal_z_lt_0p3'], gu['n_spec']),
        'strict_nonAGN_gal_hiz_ge_0p3': strat_rate(gm['gal_nonAGN'] - gm['n_puregal_z_lt_0p3'], gm['n_spec'],
                                                   gu['gal_nonAGN'] - gu['n_puregal_z_lt_0p3'], gu['n_spec']),
        'star': strat_rate(gm['STAR'], gm['n_spec'], gu['STAR'], gu['n_spec']),
    }

    out_path = os.path.join(out_dir, 's82_stratification_audit.json')
    prev_rich = None
    if os.path.exists(out_path):
        try:
            prev_rich = json.load(open(out_path)).get('rich_s82_unmatched_audit')
        except Exception:
            prev_rich = None

    audit = {'gaia_stratified_s82_rates': strat}

    # 2. Rich Stripe 82 targeting, W1-stratification, Ellis-Baldwin x_gal, and PhotoPrimary UNSPEC check
    cw_p = os.path.join(diag_dir, 'cw_s82_irsa.csv')
    sd_p = os.path.join(diag_dir, 'sdss_s82_spec_rich.csv')
    ga_p = os.path.join(diag_dir, 'gaia', 'gaia_chunk_000.csv.gz')
    if not (os.path.exists(cw_p) and os.path.exists(sd_p) and os.path.exists(ga_p)) and prev_rich is not None:
        audit['rich_s82_unmatched_audit'] = prev_rich
    if os.path.exists(cw_p) and os.path.exists(sd_p) and os.path.exists(ga_p):
        cw = pd.read_csv(cw_p)
        with gzip.open(ga_p, 'rt') as f:
            g = pd.read_csv(f)
        g['sep'] = angular_sep_deg(cw['ra'].values[g['cw_idx']], cw['dec'].values[g['cw_idx']], g['gra'], g['gdec']) * 3600.0
        g06 = g[g['sep'] <= 0.6].sort_values('sep').drop_duplicates('cw_idx', keep='first')
        cw['gaia_matched'] = cw['cw_idx'].isin(g06['cw_idx'])

        sd = pd.read_csv(sd_p)
        tr = cKDTree(dir2vec(sd['ra'].values, sd['dec'].values))
        ds, nns = tr.query(dir2vec(cw['ra'].values, cw['dec'].values), distance_upper_bound=2.0 * np.sin(np.deg2rad(2.0 / 3600.0) / 2.0))
        hs = np.isfinite(ds)
        cw['has_spec'] = hs
        for col in ['class', 'subClass', 'z', 'zWarning', 'survey', 'programname', 'sourceType', 'ptype', 'modelMag_r']:
            vals = pd.Series([np.nan] * len(cw), dtype='object')
            vals.loc[hs] = sd[col].values[nns[hs]]
            cw[col] = vals
        cw['z'] = pd.to_numeric(cw['z'], errors='coerce')
        cw['zWarning'] = pd.to_numeric(cw['zWarning'], errors='coerce')
        cw['ptype'] = pd.to_numeric(cw['ptype'], errors='coerce')
        cw['modelMag_r'] = pd.to_numeric(cw['modelMag_r'], errors='coerce')
        cw['subClass'] = cw['subClass'].fillna('').astype(str)
        cw['sourceType'] = cw['sourceType'].fillna('').astype(str)
        cw['is_agn_gal'] = (cw['class'] == 'GALAXY') & cw['subClass'].str.contains('AGN|BROADLINE', case=False, regex=True)
        cw['is_pure_gal'] = (cw['class'] == 'GALAXY') & (~cw['is_agn_gal'])

        u = cw[~cw.gaia_matched].copy()
        u_sp = u[u.has_spec]

        # W1-stratified unmatched rate
        bins_w1 = [9.0, 15.0, 15.5, 16.0, 16.2, 16.4]
        w1_bins_out = []
        r_w1_unm = 0.0
        r_w1_unm_loz = 0.0
        for lo, hi in zip(bins_w1[:-1], bins_w1[1:]):
            b = u[(u.w1 >= lo) & (u.w1 < hi)]
            bs = b[b.has_spec]
            wt = len(b) / len(u)
            rg = float(bs.is_pure_gal.mean())
            rl = float((bs.is_pure_gal & (bs.z < 0.3)).mean())
            r_w1_unm += wt * rg
            r_w1_unm_loz += wt * rl
            w1_bins_out.append({
                'w1_bin': f'{lo:.1f}-{hi:.1f}', 'n_tot': int(len(b)), 'share_unmatched': float(wt),
                'n_spec': int(len(bs)), 'spec_completeness': float(len(bs) / len(b)),
                'n_nonAGN_gal': int(bs.is_pure_gal.sum()), 'rate_nonAGN_gal': rg,
                'n_lowz_lt_0p3': int((bs.is_pure_gal & (bs.z < 0.3)).sum()), 'rate_lowz_lt_0p3': rl,
            })

        # Completeness-corrected Ellis-Baldwin x_gal = 2.5 * d(log10 N_corr)/dW1 over W1 in [15.0, 16.4]
        # Compute completeness per 0.2-mag W1 bin for unmatched & matched
        eb_bins = np.linspace(15.0, 16.4, 8)
        mids = 0.5 * (eb_bins[:-1] + eb_bins[1:])
        n_pg_hiz_corr = []
        n_qso_corr = []
        for lo, hi in zip(eb_bins[:-1], eb_bins[1:]):
            n_hiz_b = 0.0
            n_q_b = 0.0
            for flg in (cw.gaia_matched, ~cw.gaia_matched):
                sb = cw[flg & (cw.w1 >= lo) & (cw.w1 < hi)]
                sbs = sb[sb.has_spec]
                if len(sbs) > 0:
                    inv_comp = len(sb) / len(sbs)
                    n_hiz_b += inv_comp * float((sbs.is_pure_gal & (sbs.z >= 0.3)).sum())
                    n_q_b += inv_comp * float((sbs['class'] == 'QSO').sum())
            n_pg_hiz_corr.append(n_hiz_b)
            n_qso_corr.append(n_q_b)
        # Fit differential dN/dW1 ~ 10^(0.4 * x * W1) -> slope of log10(dN) vs W1 is 0.4 * x!
        sl_hiz, _ = np.polyfit(mids, np.log10(np.maximum(n_pg_hiz_corr, 1e-6)), 1)
        sl_qso, _ = np.polyfit(mids, np.log10(np.maximum(n_qso_corr, 1e-6)), 1)
        x_hiz_compcorr = float(2.5 * sl_hiz)
        x_qso_compcorr = float(2.5 * sl_qso)

        # Linear LCDM + RSD C1 for exact S82 z >= 0.3 non-AGN galaxies
        cl1_s82_hiz = compute_empirical_cl1_lcdm(cw.loc[cw.is_pure_gal & (cw.z >= 0.3), 'z'].values, 'const1p5')
        cl1_s82_loz = compute_empirical_cl1_lcdm(cw.loc[cw.is_pure_gal & (cw.z < 0.3), 'z'].values, 'const1p5')

        # Targeting breakdown of unmatched spec
        tgt_groups = {}
        for lbl, flg in [
            ('all_unmatched_spec', np.ones(len(u_sp), dtype=bool)),
            ('S82X_program', u_sp['sourceType'].str.contains('S82X', case=False)),
            ('ELG_LRG_GALAXY_targets', u_sp['sourceType'].isin(['ELG', 'ELG_DECALS_TEST1', 'LRG', 'GALAXY'])),
            ('QSO_TDSS_VAR_targets', u_sp['sourceType'].str.contains('QSO|TDSS|VAR', case=False)),
            ('NONLEGACY', u_sp['sourceType'] == 'NONLEGACY'),
        ]:
            s = u_sp[flg]
            tgt_groups[lbl] = {
                'n': int(len(s)),
                'n_QSO': int((s['class'] == 'QSO').sum()),
                'n_GAL_AGN_BL': int(s.is_agn_gal.sum()),
                'n_GAL_nonAGN': int(s.is_pure_gal.sum()),
                'rate_GAL_nonAGN': float(s.is_pure_gal.mean()),
                'z_med_nonAGN': float(np.nanmedian(s.loc[s.is_pure_gal, 'z'])) if s.is_pure_gal.sum() > 0 else float('nan'),
                'n_lowz_lt_0p3': int((s.is_pure_gal & (s.z < 0.3)).sum()),
            }

        # Morphology breakdown of unmatched spec
        morph_spec = {}
        for pt in (3, 6):
            s = u_sp[u_sp.ptype == pt]
            morph_spec[f'ptype_{pt}'] = {
                'n': int(len(s)),
                'n_QSO': int((s['class'] == 'QSO').sum()),
                'n_GAL_AGN_BL': int(s.is_agn_gal.sum()),
                'n_GAL_nonAGN': int(s.is_pure_gal.sum()),
                'rate_GAL_nonAGN': float(s.is_pure_gal.mean()),
                'rate_lowz_lt_0p3': float((s.is_pure_gal & (s.z < 0.3)).mean()),
            }

        # Cache & query SDSS PhotoPrimary on 400 random unmatched UNSPEC sources (deterministic seed=42)
        pp_cache = os.path.join(diag_dir, 'sdss_unmatched_unspec_photoprimary_400.csv')
        u_unsp = u[~u.has_spec].reset_index(drop=True)
        rng = np.random.default_rng(42)
        samp = u_unsp.iloc[rng.choice(len(u_unsp), size=400, replace=False)].reset_index(drop=True)
        if not os.path.exists(pp_cache):
            base = 'https://skyserver.sdss.org/dr16/SkyServerWS/SearchTools/SqlSearch'
            dfs = []
            for k in range(0, len(samp), 10):
                sl = samp.iloc[k:k + 10]
                conds = [f'(ra BETWEEN {r-0.0006:.6f} AND {r+0.0006:.6f} AND dec BETWEEN {d-0.0006:.6f} AND {d+0.0006:.6f})' for r, d in zip(sl['ra'], sl['dec'])]
                sql = 'SELECT ra, dec, type, modelMag_r, psfMag_r FROM PhotoPrimary WHERE ' + ' OR '.join(conds)
                url = base + '?' + urllib.parse.urlencode({'format': 'csv', 'cmd': sql})
                for _ in range(3):
                    try:
                        txt = urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'curl/8.0'}), timeout=25).read().decode('utf-8', 'replace')
                        lines = [l for l in txt.splitlines() if l and not l.startswith('#')]
                        if len(lines) > 1:
                            dfs.append(pd.read_csv(io.StringIO('\n'.join(lines))))
                        break
                    except Exception:
                        time.sleep(1)
            pd.concat(dfs, ignore_index=True).drop_duplicates(['ra', 'dec']).to_csv(pp_cache, index=False)
        pdf = pd.read_csv(pp_cache)
        tr_p = cKDTree(dir2vec(pdf['ra'].values, pdf['dec'].values))
        dp, ip = tr_p.query(dir2vec(samp['ra'].values, samp['dec'].values), distance_upper_bound=2.0 * np.sin(np.deg2rad(2.0 / 3600.0) / 2.0))
        ok = np.isfinite(dp)
        t_arr = pdf['type'].values[ip[ok]].astype(int)
        mr_arr = pd.to_numeric(pdf['modelMag_r'].values[ip[ok]], errors='coerce')

        # Also query S82X eboss_target2 bitmask (cached)
        s82x_cache = os.path.join(diag_dir, 'sdss_s82x_eboss_target2.csv')
        if not os.path.exists(s82x_cache):
            base = 'https://skyserver.sdss.org/dr16/SkyServerWS/SearchTools/SqlSearch'
            sql = ("SELECT ra, dec, class, subClass, z, zWarning, sourceType, eboss_target2 "
                   "FROM SpecObj WHERE (ra >= 318 OR ra <= 45) AND dec BETWEEN -1.26 AND 1.26 "
                   "AND sciencePrimary = 1 AND sourceType LIKE 'S82X%'")
            url = base + '?' + urllib.parse.urlencode({'format': 'csv', 'cmd': sql})
            txt = urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'curl/8.0'}), timeout=30).read().decode()
            lines = [l for l in txt.splitlines() if l and not l.startswith('#')]
            pd.read_csv(io.StringIO('\n'.join(lines))).to_csv(s82x_cache, index=False)
        s82x = pd.read_csv(s82x_cache)
        tr_x = cKDTree(dir2vec(s82x['ra'].values, s82x['dec'].values))
        dx, nnx = tr_x.query(dir2vec(u['ra'].values, u['dec'].values), distance_upper_bound=2.0 * np.sin(np.deg2rad(2.0 / 3600.0) / 2.0))
        okx = np.isfinite(dx)
        mx = s82x.iloc[nnx[okx]].copy().reset_index(drop=True)
        mx['subClass'] = mx['subClass'].fillna('').astype(str)
        mx['is_agn'] = (mx['class'] == 'GALAXY') & mx['subClass'].str.contains('AGN|BROADLINE', case=False, regex=True)
        mx['is_pg'] = (mx['class'] == 'GALAXY') & (~mx['is_agn'])
        t2 = mx['eboss_target2'].values.astype(np.int64)
        s82x_bits = {}
        for bit, bname in [(50, 'S82X_BRIGHT'), (51, 'S82X_XMM'), (52, 'S82X_WISE')]:
            fl = (t2 & (1 << bit)) != 0
            s = mx[fl]
            s82x_bits[bname] = {
                'n': int(len(s)), 'n_QSO': int((s['class'] == 'QSO').sum()),
                'n_GAL_AGN_BL': int(s.is_agn.sum()), 'n_GAL_nonAGN': int(s.is_pg.sum()),
                'rate_GAL_nonAGN': float(s.is_pg.mean()),
                'z_med_nonAGN': float(np.nanmedian(s.loc[s.is_pg, 'z'])),
            }

        audit['rich_s82_unmatched_audit'] = {
            'n_cw_s82_irsa': int(len(cw)),
            'n_unmatched': int(len(u)),
            'n_unmatched_spec': int(len(u_sp)),
            'w1_bins_unmatched': w1_bins_out,
            'w1_stratified_unmatched_nonAGN_rate': float(r_w1_unm),
            'w1_stratified_unmatched_lowz_rate': float(r_w1_unm_loz),
            'w1_plus_gaia_stratified_fullsky_nonAGN_rate': float(f_mat * (gm['gal_nonAGN'] / gm['n_spec']) + f_unm * r_w1_unm),
            'w1_plus_gaia_stratified_fullsky_lowz_rate': float(f_mat * (gm['n_puregal_z_lt_0p3'] / gm['n_spec']) + f_unm * r_w1_unm_loz),
            'unmatched_spec_by_sourceType': tgt_groups,
            's82x_eboss_target2_bits': s82x_bits,
            'unmatched_spec_by_ptype': morph_spec,
            'unmatched_unspec_photoprimary_400_sample': {
                'n_sample': 400,
                'n_sdss_detected': int(ok.sum()),
                'frac_sdss_detected': float(ok.mean()),
                'n_sdss_undetected': int((~ok).sum()),
                'frac_sdss_undetected': float((~ok).mean()),
                'n_type3_extended': int((t_arr == 3).sum()),
                'frac_type3_of_detected': float((t_arr == 3).mean()),
                'frac_type3_of_all_unspec': float((t_arr == 3).sum() / 400.0),
                'n_type6_point': int((t_arr == 6).sum()),
                'frac_type6_of_detected': float((t_arr == 6).mean()),
                'median_modelMag_r_detected': float(np.nanmedian(mr_arr)),
                'median_modelMag_r_unmatched_spec_all': float(np.nanmedian(u_sp.modelMag_r)),
                'median_modelMag_r_unmatched_spec_nonAGN': float(np.nanmedian(u_sp.loc[u_sp.is_pure_gal, 'modelMag_r'])),
            },
            'completeness_corrected_ellis_baldwin_x_15p0_to_16p4': {
                'x_hiz_nonAGN_gal_zge03': x_hiz_compcorr,
                'x_qso': x_qso_compcorr,
            },
            'lcdm_cl1_s82_nonAGN_zge03_b1p5': cl1_s82_hiz,
            'lcdm_cl1_s82_nonAGN_zlt03_b1p5': cl1_s82_loz,
        }

    out_path = os.path.join(out_dir, 's82_stratification_audit.json')
    with open(out_path, 'w') as f:
        json.dump(audit, f, indent=2)
    print('Saved', out_path)
    print(json.dumps({
        'strat_nonAGN': strat['strict_nonAGN_gal']['stratified_rate'],
        'strat_nonAGN_se': strat['strict_nonAGN_gal']['stratified_se'],
        'strat_loz': strat['strict_nonAGN_gal_lowz_lt_0p3']['stratified_rate'],
        'strat_hiz': strat['strict_nonAGN_gal_hiz_ge_0p3']['stratified_rate'],
        'strat_star': strat['star']['stratified_rate'],
        'x_hiz_compcorr': audit.get('rich_s82_unmatched_audit', {}).get('completeness_corrected_ellis_baldwin_x_15p0_to_16p4'),
        'D1_hiz_zge03_RSD_e3': audit.get('rich_s82_unmatched_audit', {}).get('lcdm_cl1_s82_nonAGN_zge03_b1p5', {}).get('D1_clus_rms_RSD', 0)*1e3,
        'D1_loz_zlt03_RSD_e3': audit.get('rich_s82_unmatched_audit', {}).get('lcdm_cl1_s82_nonAGN_zlt03_b1p5', {}).get('D1_clus_rms_RSD', 0)*1e3,
    }, indent=2))


if __name__ == '__main__':
    main()

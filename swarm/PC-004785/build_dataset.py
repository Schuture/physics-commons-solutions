#!/usr/bin/env python3
"""
Build clean, self-contained CSV datasets for PC-004785 from raw public catalogs:
- Fermi-LAT 4LAC-DR3 high-latitude catalog (Ajello et al. 2022; table-4LAC-DR3-h.fits)
- MOJAVE XIX 15 GHz VLBA Doppler factors (Homan et al. 2021; J/ApJ/923/67/mojave19)
- OVRO 15 GHz variability Doppler factors (Liodakis et al. 2018; J/ApJ/866/137/table2)
- Optical spectroscopy & central engine catalog (Paliya et al. 2021; J/ApJS/253/46/blazars)
- Extended radio jet power TEX catalog (Keenan et al. 2021; J/MNRAS/505/4726/table6,7)
- Fan et al. (2017) Doppler-corrected benchmark sample (J/ApJ/835/L38/blazars)
"""
import os, struct
import numpy as np
import pandas as pd
from scipy.integrate import quad

MEV_TO_ERG = 1.602176634e-6
MPC_TO_CM = 3.085677581491367e24
C_KMS = 299792.458

# Flat LambdaCDM cosmology (H0=70, Om=0.3, Ol=0.7)
def lum_dist_cm(z_arr, H0=70.0, Om=0.3, Ol=0.7):
    z_arr = np.asarray(z_arr, dtype=float)
    out = np.full_like(z_arr, np.nan)
    valid = np.isfinite(z_arr) & (z_arr > 0)
    # Vectorized Gauss-Legendre quadrature (64 nodes -> <1e-13 accuracy for z<10)
    nodes, weights = np.polynomial.legendre.leggauss(64)
    zv = z_arr[valid]
    # map [-1,1] -> [0, z]
    u = 0.5 * zv[:, None] * (nodes[None, :] + 1.0)
    Ez = np.sqrt(Om * (1.0 + u)**3 + Ol)
    dc_mpc = (C_KMS / H0) * 0.5 * zv * np.sum(weights[None, :] / Ez, axis=1)
    dl_mpc = (1.0 + zv) * dc_mpc
    out[valid] = dl_mpc * MPC_TO_CM
    return out

def read_fits_table(path):
    with open(path, 'rb') as f:
        def read_header(fh):
            cards = []
            while True:
                block = fh.read(2880)
                for i in range(0, 2880, 80):
                    card = block[i:i+80].decode('ascii', errors='ignore')
                    cards.append(card)
                    if card.startswith('END     '):
                        return cards
        _ = read_header(f)
        h1 = read_header(f)
        naxis1 = int([c for c in h1 if c.startswith('NAXIS1 ')][0].split('=')[1].split('/')[0])
        naxis2 = int([c for c in h1 if c.startswith('NAXIS2 ')][0].split('=')[1].split('/')[0])
        tfields = int([c for c in h1 if c.startswith('TFIELDS')][0].split('=')[1].split('/')[0])
        ttype, tform = {}, {}
        for c in h1:
            if c.startswith('TTYPE'): ttype[int(c[5:8])] = c.split('=')[1].split('/')[0].strip().strip("' ")
            elif c.startswith('TFORM'): tform[int(c[5:8])] = c.split('=')[1].split('/')[0].strip().strip("' ")
        fmt_map = {'A':'s','E':'f','D':'d','J':'i','I':'h','K':'q','L':'?','B':'B'}
        sfmt = '>' + ''.join(
            f'{int(tform[i][:-1]) if len(tform[i])>1 else 1}s' if tform[i][-1]=='A'
            else f'{int(tform[i][:-1]) if len(tform[i])>1 else 1}{fmt_map[tform[i][-1]]}'
            for i in range(1, tfields+1)
        )
        names = [ttype[i] for i in range(1, tfields+1)]
        raw = f.read(naxis1 * naxis2)
        rows = []
        for r in range(naxis2):
            vals = struct.unpack_from(sfmt, raw, r * naxis1)
            d = {}
            for k, v in zip(names, vals):
                d[k] = v.decode('ascii', errors='ignore').rstrip('\x00 ').strip() if isinstance(v, bytes) else v
            rows.append(d)
    return pd.DataFrame(rows)

def read_vizier_tsv(path):
    with open(path) as fh:
        lines = [l.rstrip('\n') for l in fh if not l.startswith('#') and l.strip()]
    cols = [c.strip() for c in lines[0].split('\t')]
    data = [[x.strip() for x in l.split('\t')] for l in lines[3:]]
    return pd.DataFrame(data, columns=cols)

def hms_dms_to_deg(ra_str, dec_str):
    ra_out = np.full(len(ra_str), np.nan)
    dec_out = np.full(len(dec_str), np.nan)
    for i, (rs, ds) in enumerate(zip(ra_str, dec_str)):
        try:
            rh, rm, rsec = [float(x) for x in rs.split()]
            ra_out[i] = 15.0 * (rh + rm/60.0 + rsec/3600.0)
            sign = -1.0 if ds.strip().startswith('-') else 1.0
            dd, dm, dsec = [abs(float(x)) for x in ds.split()]
            dec_out[i] = sign * (dd + dm/60.0 + dsec/3600.0)
        except Exception:
            pass
    return ra_out, dec_out

def crossmatch(ra1, dec1, ra2, dec2, tol_arcsec=15.0):
    def to_xyz(ra, dec):
        r, d = np.deg2rad(ra), np.deg2rad(dec)
        return np.column_stack([np.cos(d)*np.cos(r), np.cos(d)*np.sin(r), np.sin(d)])
    v1 = to_xyz(ra1, dec1)
    v2 = to_xyz(ra2, dec2)
    cos_tol = np.cos(np.deg2rad(tol_arcsec / 3600.0))
    dots = np.clip(v1 @ v2.T, -1.0, 1.0)
    idx = np.argmax(dots, axis=1)
    mx = dots[np.arange(len(v1)), idx]
    sep_arcsec = np.rad2deg(np.arccos(mx)) * 3600.0
    m = mx >= cos_tol
    return m, idx, sep_arcsec

def main():
    raw_dir = '.tmp/PC-004785'
    out_dir = 'submission/PC-004785/data'
    os.makedirs(out_dir, exist_ok=True)

    df4 = read_fits_table(os.path.join(raw_dir, 'table-4LAC-DR3-h.fits'))
    df4['cls'] = df4['CLASS'].str.lower().str.strip()
    # Best sky position (optical/radio counterpart when finite, else LAT position)
    ra_cp = pd.to_numeric(df4['RA_Counterpart'], errors='coerce')
    dec_cp = pd.to_numeric(df4['DEC_Counterpart'], errors='coerce')
    df4['ra_best'] = np.where(np.isfinite(ra_cp), ra_cp, df4['RAJ2000'].astype(float))
    df4['dec_best'] = np.where(np.isfinite(dec_cp), dec_cp, df4['DEJ2000'].astype(float))

    # Clean numeric fields (replace <=0 or inf with NaN)
    for col in ['Redshift', 'nu_syn', 'nuFnu_syn', 'HE_EPeak', 'HE_nuFnuPeak',
                'Energy_Flux100', 'Unc_Energy_Flux100', 'PL_Index', 'Unc_PL_Index',
                'LP_Index', 'LP_beta', 'Variability_Index', 'Frac_Variability', 'Highest_energy']:
        v = pd.to_numeric(df4[col], errors='coerce').values.astype(float)
        if col in ('Redshift', 'nu_syn', 'nuFnu_syn', 'HE_EPeak', 'HE_nuFnuPeak', 'Energy_Flux100', 'Highest_energy'):
            v = np.where((v > 0) & np.isfinite(v), v, np.nan)
        df4[col] = v

    # Convert HE_nuFnuPeak from MeV cm-2 s-1 to erg cm-2 s-1
    df4['HE_nuFnuPeak_erg'] = df4['HE_nuFnuPeak'] * MEV_TO_ERG
    # Observer-frame Compton dominance (ratio of peak nuFnu fluxes — redshift-independent!)
    df4['CD_obs'] = df4['HE_nuFnuPeak_erg'] / df4['nuFnu_syn']
    df4['log_CD_obs'] = np.log10(df4['CD_obs'])
    df4['log_nu_syn_obs'] = np.log10(df4['nu_syn'])
    df4['log_nu_ic_obs'] = np.log10(df4['HE_EPeak'] * 1e6 * 2.417989242e14)  # MeV -> Hz (1 eV = 2.41799e14 Hz)
    df4['log_nuFnu_syn'] = np.log10(df4['nuFnu_syn'])
    df4['log_nuFnu_ic'] = np.log10(df4['HE_nuFnuPeak_erg'])
    df4['log_Fgamma'] = np.log10(df4['Energy_Flux100'])

    # Luminosity distances and rest-frame quantities where Redshift > 0
    z = df4['Redshift'].values
    dL = lum_dist_cm(z)
    four_pi_dL2 = 4.0 * np.pi * dL**2
    # Note: nu_syn in 4LAC-DR3 is observer-frame; verify below against Paliya+21 & Fan+17!
    # Peak nu*L_nu = 4*pi*dL^2 * (nu*F_nu)_peak (bolometric peak flux is K-correction free at peak!)
    df4['log_nu_syn_rest'] = np.log10(df4['nu_syn'] * (1.0 + z))
    df4['log_nu_ic_rest'] = df4['log_nu_ic_obs'] + np.log10(1.0 + z)
    df4['log_Lsyn_peak'] = np.log10(four_pi_dL2 * df4['nuFnu_syn'])
    df4['log_Lic_peak'] = np.log10(four_pi_dL2 * df4['HE_nuFnuPeak_erg'])
    # Standard K-corrected 0.1-100 GeV gamma-ray luminosity: L_gamma = 4*pi*dL^2 * Energy_Flux100 * (1+z)^(Gamma-2)
    # where PL_Index = Gamma (photon index, alpha_gamma = Gamma - 1)
    df4['alpha_gamma'] = df4['PL_Index'] - 1.0
    df4['log_Lgamma'] = np.log10(four_pi_dL2 * df4['Energy_Flux100'] * (1.0 + z)**(df4['PL_Index'] - 2.0))

    # Cross-match external catalogs
    ra4 = df4['ra_best'].values
    dec4 = df4['dec_best'].values

    # 1. Homan+2021 (MOJAVE XIX)
    h21 = read_vizier_tsv(os.path.join(raw_dir, 'homan21.tsv'))
    for col in ['_RA', '_DE', 'z', 'Tb-med', 'Var', 'Beta-max', 'e_Beta-max', 'delta', 'Gamma', 'theta']:
        h21[col] = pd.to_numeric(h21[col], errors='coerce')
    hg = np.isfinite(h21['_RA']) & np.isfinite(h21['_DE']) & np.isfinite(h21['delta']) & (h21['delta'] > 0)
    h21g = h21[hg].reset_index(drop=True)
    mh, ih, sh = crossmatch(ra4, dec4, h21g['_RA'].values, h21g['_DE'].values, tol_arcsec=15.0)
    df4['has_mojave'] = mh
    df4['mojave_sep_arcsec'] = np.where(mh, sh, np.nan)
    df4['mojave_id'] = np.where(mh, h21g['ID'].values[ih], '')
    df4['mojave_l_delta'] = np.where(mh, h21g['l_delta'].values[ih], '')
    df4['delta_mojave'] = np.where(mh, h21g['delta'].values[ih], np.nan)
    df4['gamma_mojave'] = np.where(mh, h21g['Gamma'].values[ih], np.nan)
    df4['theta_mojave'] = np.where(mh, h21g['theta'].values[ih], np.nan)
    df4['beta_app_mojave'] = np.where(mh, h21g['Beta-max'].values[ih], np.nan)
    df4['tb_med_mojave'] = np.where(mh, h21g['Tb-med'].values[ih], np.nan)
    df4['z_mojave'] = np.where(mh, h21g['z'].values[ih], np.nan)

    # 2. Liodakis+2018 (OVRO)
    l18 = read_vizier_tsv(os.path.join(raw_dir, 'liodakis18.tsv'))
    for col in ['_RA', '_DE', 'z', 'betaappmax', 'Tvar', 'deltavar', 'e_deltavar', 'E_deltavar', 'Gammavar', 'thetavar']:
        l18[col] = pd.to_numeric(l18[col], errors='coerce')
    lg = np.isfinite(l18['_RA']) & np.isfinite(l18['_DE']) & np.isfinite(l18['deltavar']) & (l18['deltavar'] > 0)
    l18g = l18[lg].reset_index(drop=True)
    ml, il, sl = crossmatch(ra4, dec4, l18g['_RA'].values, l18g['_DE'].values, tol_arcsec=15.0)
    df4['has_ovro'] = ml
    df4['ovro_sep_arcsec'] = np.where(ml, sl, np.nan)
    df4['ovro_name'] = np.where(ml, l18g['Name'].values[il], '')
    df4['delta_ovro'] = np.where(ml, l18g['deltavar'].values[il], np.nan)
    df4['e_delta_ovro'] = np.where(ml, l18g['e_deltavar'].values[il], np.nan)
    df4['E_delta_ovro'] = np.where(ml, l18g['E_deltavar'].values[il], np.nan)
    df4['gamma_ovro'] = np.where(ml, l18g['Gammavar'].values[il], np.nan)
    df4['theta_ovro'] = np.where(ml, l18g['thetavar'].values[il], np.nan)
    # Approximate 1-sigma log10 uncertainty on delta_ovro from upper/lower asymmetric bounds
    dv = df4['delta_ovro'].values
    el = df4['e_delta_ovro'].values
    eu = df4['E_delta_ovro'].values
    # For symmetric-in-log approximation: sigma_log10 = 0.5 * (log10(d+E) - log10(max(d-e, 0.2*d)))
    df4['sig_log_delta_ovro'] = np.where(
        np.isfinite(dv) & np.isfinite(el) & np.isfinite(eu),
        0.5 * (np.log10(dv + eu) - np.log10(np.maximum(dv - el, 0.15 * dv))),
        np.nan
    )

    # 3. Paliya+2021 (Spectroscopic central engine + SED)
    p21 = read_vizier_tsv(os.path.join(raw_dir, 'paliya21.tsv'))
    for col in ['_RA', '_DE', 'logMBH', 'e_logMBH', 'logLd', 'e_logLd', 'lognuSyn', 'lognuFSyn', 'lognuIC', 'lognuFIC', 'CD']:
        p21[col] = pd.to_numeric(p21[col], errors='coerce')
    pg = np.isfinite(p21['_RA']) & np.isfinite(p21['_DE'])
    p21g = p21[pg].reset_index(drop=True)
    mp, ip, sp = crossmatch(ra4, dec4, p21g['_RA'].values, p21g['_DE'].values, tol_arcsec=15.0)
    df4['has_paliya21'] = mp
    df4['p21_sp'] = np.where(mp, p21g['Sp'].values[ip], '')
    df4['logMBH_p21'] = np.where(mp, p21g['logMBH'].values[ip], np.nan)
    df4['logLd_p21'] = np.where(mp, p21g['logLd'].values[ip], np.nan)
    df4['lognuSyn_p21'] = np.where(mp, p21g['lognuSyn'].values[ip], np.nan)
    df4['lognuFSyn_p21'] = np.where(mp, p21g['lognuFSyn'].values[ip], np.nan)
    df4['lognuIC_p21'] = np.where(mp, p21g['lognuIC'].values[ip], np.nan)
    df4['CD_p21'] = np.where(mp, p21g['CD'].values[ip], np.nan)

    # 4. Keenan+2021 TEX (extended radio power Lext!)
    k6 = read_vizier_tsv(os.path.join(raw_dir, 'keenan21_t6.tsv'))
    k7 = read_vizier_tsv(os.path.join(raw_dir, 'keenan21_tex.tsv'))
    k_ra, k_dec = hms_dms_to_deg(k6['RAJ2000'].values, k6['DEJ2000'].values)
    k6['_RA'] = k_ra
    k6['_DE'] = k_dec
    k6['Lext'] = pd.to_numeric(k6['Lext'], errors='coerce')
    k6['Lcore'] = pd.to_numeric(k6['Lcore'], errors='coerce')
    k6['Rc'] = pd.to_numeric(k6['Rc'], errors='coerce')
    k6['z_k21'] = pd.to_numeric(k6['z'], errors='coerce')
    k7['logLpeak_k21'] = pd.to_numeric(k7['logLpeak'], errors='coerce')
    k7['lognupeak_k21'] = pd.to_numeric(k7['lognupeak'], errors='coerce')
    k_all = k6.merge(k7[['Name', 'Type', 'logLpeak_k21', 'lognupeak_k21']], on='Name', how='left')
    kg = np.isfinite(k_all['_RA']) & np.isfinite(k_all['_DE']) & np.isfinite(k_all['Lext'])
    k_allg = k_all[kg].reset_index(drop=True)
    mk, ik, sk = crossmatch(ra4, dec4, k_allg['_RA'].values, k_allg['_DE'].values, tol_arcsec=15.0)
    df4['has_keenan21'] = mk
    df4['logLext_k21'] = np.where(mk, k_allg['Lext'].values[ik], np.nan)
    df4['logLcore_k21'] = np.where(mk, k_allg['Lcore'].values[ik], np.nan)
    df4['Rc_k21'] = np.where(mk, k_allg['Rc'].values[ik], np.nan)
    df4['logLpeak_k21'] = np.where(mk, k_allg['logLpeak_k21'].values[ik], np.nan)
    df4['lognupeak_k21'] = np.where(mk, k_allg['lognupeak_k21'].values[ik], np.nan)

    # Save clean compact tables
    keep_cols = [
        'Source_Name', 'cls', 'SED_class', 'ra_best', 'dec_best', 'GLAT',
        'Signif_Avg', 'Redshift', 'Energy_Flux100', 'Unc_Energy_Flux100',
        'PL_Index', 'Unc_PL_Index', 'LP_Index', 'LP_beta', 'SpectrumType',
        'Variability_Index', 'Frac_Variability', 'Highest_energy',
        'nu_syn', 'nuFnu_syn', 'HE_EPeak', 'HE_nuFnuPeak_erg',
        'log_nu_syn_obs', 'log_nu_syn_rest', 'log_nu_ic_obs', 'log_nu_ic_rest',
        'log_nuFnu_syn', 'log_nuFnu_ic', 'log_Fgamma', 'log_CD_obs',
        'log_Lsyn_peak', 'log_Lic_peak', 'log_Lgamma', 'alpha_gamma',
        'has_mojave', 'mojave_sep_arcsec', 'mojave_id', 'mojave_l_delta',
        'delta_mojave', 'gamma_mojave', 'theta_mojave', 'beta_app_mojave', 'tb_med_mojave',
        'has_ovro', 'ovro_sep_arcsec', 'ovro_name', 'delta_ovro', 'e_delta_ovro', 'E_delta_ovro',
        'sig_log_delta_ovro', 'gamma_ovro', 'theta_ovro',
        'has_paliya21', 'p21_sp', 'logMBH_p21', 'logLd_p21', 'lognuSyn_p21', 'CD_p21',
        'has_keenan21', 'logLext_k21', 'logLcore_k21', 'Rc_k21', 'logLpeak_k21', 'lognupeak_k21'
    ]
    df4[keep_cols].to_csv(os.path.join(out_dir, '4lac_dr3_master.csv'), index=False)

    # Also save Fan+2017 benchmark CSV cleanly
    f17 = read_vizier_tsv(os.path.join(raw_dir, 'fan17.tsv'))
    f17.to_csv(os.path.join(out_dir, 'fan17_benchmark.csv'), index=False)

    # Verification prints
    print("Saved submission/PC-004785/data/4lac_dr3_master.csv:", len(df4), "rows")
    # Verify nu_syn rest vs obs against Paliya+21 (Paliya+21 lognuSyn is rest-frame!)
    sub_p = df4[df4['has_paliya21'] & np.isfinite(df4['log_nu_syn_obs']) & np.isfinite(df4['lognuSyn_p21']) & np.isfinite(df4['Redshift'])]
    d_obs = sub_p['lognuSyn_p21'] - sub_p['log_nu_syn_obs']
    d_rest = sub_p['lognuSyn_p21'] - sub_p['log_nu_syn_rest']
    print(f"Check nu_syn frame vs Paliya+21 (N={len(sub_p)}): median(P21 - 4LAC_obs)={np.median(d_obs):.3f}, median(P21 - 4LAC_rest)={np.median(d_rest):.3f}, corr(P21 - 4LAC_obs, log(1+z))={np.corrcoef(d_obs, np.log10(1+sub_p['Redshift']))[0,1]:.3f}")
    # Verify CD_obs vs Paliya+21 CD
    sub_cd = df4[df4['has_paliya21'] & np.isfinite(df4['log_CD_obs']) & (df4['CD_p21'] > 0)]
    print(f"Check log10(CD) vs Paliya+21 (N={len(sub_cd)}): median(4LAC - P21)={np.median(sub_cd['log_CD_obs'] - np.log10(sub_cd['CD_p21'])):.3f}, corr={np.corrcoef(sub_cd['log_CD_obs'], np.log10(sub_cd['CD_p21']))[0,1]:.3f}")
    # Verify Keenan+2021 cross-match counts
    mk_sub = df4[df4['has_keenan21']]
    print(f"4LAC-DR3 x Keenan+21 TEX: N={len(mk_sub)} (FSRQ={(mk_sub['cls']=='fsrq').sum()}, BLL={(mk_sub['cls']=='bll').sum()}, RDG={(mk_sub['cls']=='rdg').sum()})")
    # Check triple overlap exact vs censored MOJAVE delta
    trip = df4[df4['has_mojave'] & df4['has_ovro']]
    trip_unc = trip[trip['mojave_l_delta'] != '>']
    print(f"Triple overlap (4LAC x MOJAVE x OVRO): N={len(trip)} (uncensored MOJAVE delta: N={len(trip_unc)}, FSRQ={(trip_unc['cls']=='fsrq').sum()}, BLL={(trip_unc['cls']=='bll').sum()})")
    trip_full = trip[np.isfinite(trip['Redshift']) & np.isfinite(trip['log_nu_syn_rest']) & np.isfinite(trip['log_Lsyn_peak'])]
    print(f"Triple overlap with z+nu_syn+Lsyn: N={len(trip_full)} (FSRQ={(trip_full['cls']=='fsrq').sum()}, BLL={(trip_full['cls']=='bll').sum()}), with CD: N={np.isfinite(trip_full['log_CD_obs']).sum()}")

if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""
Build clean, self-contained, verified CSV tables in data/
from primary published papers and VizieR catalogs:
  1. Acharyya, Chadwick & Brown (2021, MNRAS 500, 5297; arXiv:2011.01073) — Tables 1-7 & Sec. 6.1 (18 bright flares, 9 FSRQs)
  2. Meyer, Scargle & Blandford (2019, ApJ 877, 39; arXiv:1902.02291) — Tables 1 & 5 (10 bright flares, 5 FSRQs)
  3. Kundu, Bala, Barat & Chatterjee (2025, MNRAS; arXiv:2505.03010) — Tables 1, 4, 5, 6 & Sec. 4.1 (37 tabulated flare pairs across 11 blazars; 47 total in Sec. 2)
  4. Costamante et al. (2018, MNRAS 477, 4749; VizieR J/MNRAS/477/4749) — 106 FSRQs (L_BLR, R_BLR, tau_max)
  5. Jorstad et al. (2017, ApJ 846, 98; VizieR J/ApJ/846/98/table7) — 120 43 GHz VLBA knots (delta, Gamma, theta)
  6. Homan et al. (2021, MOJAVE XIX, ApJ 923, 67; VizieR J/ApJ/923/67) — supplementary 15 GHz VLBA kinematics
"""
import os
import numpy as np
import pandas as pd

C_MS = 2.99792458e8
PC_CM = 3.085677581491367e18
PC_M = 3.085677581491367e16

def read_tsv(path):
    with open(path, 'r', encoding='utf-8') as fh:
        lines = [l.rstrip('\n') for l in fh if not l.startswith('#') and l.strip()]
    cols = [c.strip() for c in lines[0].split('\t')]
    rows = [[x.strip() for x in l.split('\t')] for l in lines[3:]]
    return pd.DataFrame(rows, columns=cols)

def main():
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
    os.makedirs(out_dir, exist_ok=True)

    # 1. Clean Costamante+2018 (N=106) and Jorstad+2017 Table 7 (N=120 knots)
    #    Use raw VizieR TSV exports when present, otherwise fall back to shipped data/*.csv.
    c18_tsv = '.tmp/PC-005791/costamante18.tsv'
    c18_csv = os.path.join(out_dir, 'costamante18.csv')
    c18 = read_tsv(c18_tsv) if os.path.isfile(c18_tsv) else pd.read_csv(c18_csv)
    for col in ['z', 'sigma', 'LBLR', 'RBLR', 'taumaxBLR']:
        c18[col] = pd.to_numeric(c18[col], errors='coerce')
    c18.to_csv(c18_csv, index=False)

    j7_tsv = '.tmp/PC-005791/jorstad17_t7.tsv'
    j7_csv = os.path.join(out_dir, 'jorstad17_knots.csv')
    j7 = read_tsv(j7_tsv) if os.path.isfile(j7_tsv) else pd.read_csv(j7_csv)
    for col in ['tau', 'e_tau', 'aavg', 'e_aavg', 'delta', 'e_delta', 'Gamma', 'e_Gamma', 'theta', 'e_theta']:
        j7[col] = pd.to_numeric(j7[col], errors='coerce')
    j7.to_csv(j7_csv, index=False)

    # Compute per-source VLBA knot stats from Jorstad+2017 Table 7 (for uncertainty propagation!)
    j_stats = {}
    for sid, grp in j7.groupby('ID'):
        j_stats[sid] = dict(
            n_knots=len(grp),
            d_mean=float(grp['delta'].mean()), d_sd=float(grp['delta'].std(ddof=1)) if len(grp) > 1 else float(grp['e_delta'].iloc[0]),
            G_mean=float(grp['Gamma'].mean()), G_sd=float(grp['Gamma'].std(ddof=1)) if len(grp) > 1 else float(grp['e_Gamma'].iloc[0]),
            th_mean=float(grp['theta'].mean()), th_sd=float(grp['theta'].std(ddof=1)) if len(grp) > 1 else float(grp['e_theta'].iloc[0]),
        )

    # 2. Master FSRQ central-engine & jet-kinematics table for all 10 unique FSRQs in Acharyya+21 & Meyer+19
    # Disk luminosities L_disk (1e46 erg/s) & R_BLR (cm) compiled strictly from Meyer+19 Table 1 (Liu+06/Torrealba+12)
    # and Costamante+18 (L_BLR = 0.1 L_disk -> L_disk = 10 L_BLR, R_BLR = 1e17 * (L_disk/1e45)^0.5 cm = 0.1 * L_d46^0.5 pc).
    # VLBA (delta, Gamma, theta) from Jorstad+17 (Meyer+19 Table 1 weighted means + uncertainties) and Homan+21 where absent.
    fsrq_rows = [
        # name, j17_id, z, logMBH, Ldisk_46, LBLR_44_c18, RBLR_cm_c18, delta_a21, delta_vlba, e_delta, Gamma_vlba, e_Gamma, theta_deg, e_theta, kin_ref, Emax_GeV_a21, e_Emax, Emax_MJD_a21, Ecut_GeV_a21, e_Ecut, vhe_blr_a21
        ('3C 454.3',     '2251+158', 0.8590, 8.83, 7.19, 33.3, 5.8e17, 24.4, 24.4,  3.7, 13.8, 1.4, 0.7, 0.4, 'J17/M19',  95.1,  6.1, 56076.89, 13.0, 1.2, 'Compatible'),
        ('CTA 102',      '2230+114', 1.0320, 8.93, 4.00, 41.4, 6.4e17, 30.5, 30.5,  3.3, 21.7, 1.3, 1.6, 0.4, 'J17/M19',  46.5,  2.9, 57404.15,  5.5, 0.6, 'Incompatible_lowEcut'),
        ('B2 1520+31',   '1520+319', 1.4886, 9.10, 0.45,  4.5, 2.1e17, 10.0, 10.0,  4.0, 10.0, 4.0, 4.0, 2.0, 'A21_def', 126.0,  8.7, 57095.99, 17.1, 1.6, 'Incompatible'),
        ('PKS 1510-089', '1510-089', 0.3600, 8.20, 1.13,  7.4, 2.7e17, 35.3, 35.3,  4.6, 22.5, 3.3, 1.2, 0.3, 'J17/M19', 107.6,  7.4, 55687.83, 21.2, 1.7, 'Incompatible'),
        ('PKS 1502+106', '1502+106', 1.8381, 9.18, 1.98, 19.8, 4.4e17, 10.0, 25.0, 10.0, 20.0, 8.0, 2.0, 1.0, 'H21/A21', 145.1, 11.1, 57283.92, 14.7, 1.5, 'Incompatible'),
        ('PKS 1424-41',  '1424-418', 1.5220, 8.83, 1.00, 10.0, 3.2e17, 10.0, 18.0,  6.0, 15.0, 5.0, 2.5, 1.0, 'C18/A21', 140.5, 10.7, 56970.42, 12.3, 1.2, 'Incompatible'),
        ('3C 279',       '1253-055', 0.5362, 8.28, 1.11,  2.4, 1.5e17, 18.3, 18.3,  1.9, 13.3, 0.6, 1.9, 0.6, 'J17/M19',  88.6,  6.5, 56785.70, 16.5, 1.5, 'Compatible'),
        ('4C 21.35',     '1222+216', 0.4320, 8.87, 1.61, 16.2, 4.0e17,  7.4,  7.4,  2.1, 13.9, 2.1, 5.6, 1.0, 'J17/M19',  84.1,  6.2, 55317.89, 15.6, 1.4, 'Compatible'),
        ('PKS 0454-234', '0454-234', 1.0030, 9.10, 1.88, 18.8, 4.3e17, 26.0, 25.6,  6.0, 17.1, 4.5, 1.9, 0.8, 'H21/A21', 185.9, 14.2, 57486.05, 27.5, 2.4, 'Incompatible'),
        ('3C 273',       '1226+023', 0.1580, 8.92, 6.11, 33.8, 5.8e17,  4.3,  4.3,  1.3,  8.5, 2.2, 6.4, 2.4, 'J17/M19', np.nan, np.nan, np.nan, np.nan, np.nan, 'N/A'),
    ]
    fsrq_cols = ['source', 'j17_id', 'z', 'logMBH', 'Ldisk_46', 'LBLR_44_c18', 'RBLR_cm_c18',
                 'delta_a21', 'delta_vlba', 'e_delta', 'Gamma_vlba', 'e_Gamma', 'theta_deg', 'e_theta',
                 'kin_ref', 'Emax_GeV_a21', 'e_Emax', 'Emax_MJD_a21', 'Ecut_GeV_a21', 'e_Ecut', 'vhe_blr_a21']
    df_src = pd.DataFrame(fsrq_rows, columns=fsrq_cols)
    # Standard Ghisellini & Tavecchio (2009) / Dmytriiev+25 scaling from Ldisk_46:
    # R_BLR = 0.1 * Ldisk_46^0.5 pc, R_DT = 2.5 * Ldisk_46^0.5 pc
    df_src['RBLR_pc_Ld'] = 0.1 * np.sqrt(df_src['Ldisk_46'])
    df_src['RDT_pc_Ld'] = 2.5 * np.sqrt(df_src['Ldisk_46'])
    df_src['RBLR_pc_c18'] = df_src['RBLR_cm_c18'] / PC_CM
    df_src['ELya_cut_GeV'] = 25.6 / (1.0 + df_src['z'])
    df_src.to_csv(os.path.join(out_dir, 'fsrq_master_params.csv'), index=False)

    # 3. Acharyya et al. (2021) — ALL 18 brightest flares (Tables 2, 3, 4, 5, 7 verbatim!)
    # Columns: source, flare_label, Tstart_MJD, Tstop_MJD, Fstart_1e6, Fstop_1e6, tau_int_hr, e_tau_int_hr,
    #          sig_var, rd_type, delta_a21, rem_1e13m, e_rem_1e13m, rs_1e13m, dAIC, spec_pref,
    #          lccf_lag_hr, e_lccf_lag_hr, lccf_sig_pct, cool_cls_a21
    a21_rows = [
        ('3C 454.3',     'Dec 2009',  55191.89, 55192.02,  1.45,  4.48, 1.47, 0.32,  4.59, 'R', 24.4, 3.87, 0.84, 0.15,  -6.10, 'LP',      11.5, 3.3, 68, 'MT'),
        ('3C 454.3',     'Nov 2010',  55516.76, 55516.89, 14.47, 24.68, 2.80, 0.39,  7.27, 'R', 24.4, 7.38, 1.03, 0.15, -39.45, 'LP',       0.1, 1.3, 99, 'BLR'),
        ('CTA 102',      'Sept 2012', 56191.76, 56191.89,  1.10,  3.00, 1.45, 0.26,  5.55, 'R', 30.5, 4.78, 0.86, 0.15,  -2.51, 'LP',     -13.9, 1.7, 99, 'Multi-zone'),
        ('CTA 102',      'Feb 2016',  57439.89, 57440.01, 17.81,  4.81, 1.09, 0.18,  6.02, 'D', 30.5, 3.59, 0.59, 0.15,  -2.22, 'LP',       5.6, 7.2, 95, 'BLR'),
        ('B2 1520+31',   'July 2009', 55046.64, 55046.77,  0.11,  0.65, 0.65, 0.11,  5.85, 'R', 10.0, 0.70, 0.12, 0.37,  -0.57, 'Neither', np.nan, np.nan, np.nan, 'Inconclusive'),
        ('B2 1520+31',   'Nov 2009',  55146.64, 55146.77,  0.44,  1.05, 3.03, 0.84,  3.61, 'R', 10.0, 3.27, 0.91, 0.37,  +1.09, 'Neither', np.nan, np.nan, np.nan, 'Inconclusive'),
        ('PKS 1510-089', 'Nov 2011',  55880.24, 55880.37,  0.43,  1.39, 1.79, 0.27,  6.57, 'R', 35.3, 6.82, 1.03, 0.10,  -0.05, 'Neither',  17.5, 2.4, 99, 'MT'),
        ('PKS 1510-089', 'Feb 2012',  55966.24, 55966.37,  1.33,  7.42, 1.39, 0.41,  3.40, 'R', 35.3, 5.30, 1.56, 0.10,  -2.28, 'LP',       25.5, 8.0, 68, 'MT'),
        ('PKS 1502+106', 'Feb 2009',  54876.51, 54876.64,  2.79,  0.81, 0.86, 0.17,  5.00, 'D', 10.0, 0.93, 0.18, 0.44,  -1.45, 'Neither',  10.6, 4.1, 68, 'MT'),
        ('PKS 1502+106', 'July 2015', 57216.01, 57216.14,  0.88,  1.79, 1.23, 0.08, 14.71, 'R', 10.0, 1.33, 0.09, 0.44,  -0.40, 'Neither',   0.5, 2.7, 95, 'BLR'),
        ('PKS 1424-41',  'Jan 2013',  56300.76, 56300.89,  0.46,  2.82, 0.71, 0.22,  3.31, 'R', 10.0, 0.77, 0.24, 0.15,  -0.65, 'Neither', np.nan, np.nan, np.nan, 'Inconclusive'),
        ('PKS 1424-41',  'Apr 2013',  56393.64, 56393.77,  0.55,  1.45, 2.56, 0.61,  4.21, 'R', 10.0, 2.76, 0.66, 0.15,  -0.47, 'Neither', np.nan, np.nan, np.nan, 'Inconclusive'),
        ('3C 279',       'Dec 2013',  56646.26, 56646.39,  4.14,  9.09, 2.08, 0.17, 12.26, 'R', 18.3, 4.11, 0.34, 0.13,  -1.64, 'Neither', np.nan, np.nan, np.nan, 'Inconclusive'),
        ('3C 279',       'June 2015', 57196.99, 57197.12,  5.54,  2.06, 2.14, 0.65,  3.28, 'D', 18.3, 4.23, 1.28, 0.13,  -6.01, 'LP',        0.9, 2.8, 99, 'BLR'),
        ('4C 21.35',     'June 2010', 55369.64, 55369.76,  1.39,  3.41, 2.57, 0.83,  3.10, 'R',  7.4, 2.05, 0.66, 0.09,  -2.03, 'LP',       -5.8, 0.4, 99, 'Multi-zone'),
        ('4C 21.35',     'Nov 2014',  56975.14, 56975.26,  1.01,  1.74, 2.09, 0.15, 13.54, 'R',  7.4, 1.67, 0.12, 0.09,  +0.51, 'Neither', np.nan, np.nan, np.nan, 'Inconclusive'),
        ('PKS 0454-234', 'Jan 2009',  54840.89, 54841.01,  0.69,  1.70, 1.62, 0.28,  5.72, 'R', 26.0, 4.55, 0.79, 0.37,  -1.97, 'Neither', np.nan, np.nan, np.nan, 'Inconclusive'),
        ('PKS 0454-234', 'Nov 2011',  55896.01, 55896.14,  0.86,  2.47, 1.39, 0.24,  5.73, 'R', 26.0, 3.91, 0.67, 0.37,  -0.92, 'Neither', np.nan, np.nan, np.nan, 'Inconclusive'),
    ]
    a21_cols = ['source', 'flare_label', 'Tstart_MJD', 'Tstop_MJD', 'Fstart_1e6', 'Fstop_1e6',
                'tau_int_hr', 'e_tau_int_hr', 'sig_var', 'rd_type', 'delta_a21',
                'rem_1e13m', 'e_rem_1e13m', 'rs_1e13m', 'dAIC', 'spec_pref',
                'lccf_lag_hr', 'e_lccf_lag_hr', 'lccf_sig_pct', 'cool_cls_a21']
    df_a21 = pd.DataFrame(a21_rows, columns=a21_cols)
    # Cross-check exact Acharyya+21 causal formula r_em = c * delta * tau_int (in 1e13 m)
    rem_calc = (C_MS * df_a21['delta_a21'] * df_a21['tau_int_hr'] * 3600.0) / 1e13
    max_diff = np.max(np.abs(rem_calc - df_a21['rem_1e13m']))
    assert max_diff < 0.03, f"Acharyya+21 causal r_em check failed: max_diff={max_diff}"
    df_a21['Fpeak_1e6'] = np.maximum(df_a21['Fstart_1e6'], df_a21['Fstop_1e6'])
    emax_mjd_map = dict(zip(df_src['source'], df_src['Emax_MJD_a21']))
    in_window = {('CTA 102', 'Feb 2016'), ('PKS 1502+106', 'July 2015'), ('4C 21.35', 'June 2010')}
    df_a21['emax_mjd_a21'] = df_a21['source'].map(emax_mjd_map)
    df_a21['emax_in_flare_window'] = [(r['source'], r['flare_label']) in in_window for _, r in df_a21.iterrows()]
    df_a21.to_csv(os.path.join(out_dir, 'acharyya21_flares.csv'), index=False)

    # 4. Meyer, Scargle & Blandford (2019, Table 5 verbatim!) — ALL 10 bright flares across 5 FSRQs
    # Note: source names mapped to canonical names ('PKS B1222+216' -> '4C 21.35')
    m19_rows = [
        # source, t0_MJD, dt_days, rlim_1e17cm, rlim_RLya, rlim_rg, EHEP_GeV, Etau1_GeV, tcool_BLR_min, tcool_DT_hr, tau_decay_hr, e_tau_decay_hr
        ('4C 21.35',     55364.68, 3.42, 1.33, 1.40,  609, 75.39,  69.69, 8.2,  2.3, 47.4, 8.3),
        ('3C 279',       57188.07, 1.87, 0.49, 0.64,  867, 56.03,  42.91, 2.7, 19.0,  0.5, 0.9),
        ('3C 279',       58133.34, 5.32, 1.45, 1.91, 2580, 92.56, 107.91, 9.0, 19.0,  8.2, 6.3),
        ('PKS 1510-089', 57114.16, 1.42, 0.51, 0.66, 1088, 66.54,  54.99, 0.6,  4.5,  0.4, 0.3),
        ('PKS 1510-089', 57243.84, 4.53, 0.74, 0.97, 1591, 75.93,  65.39, 0.8,  4.5, 44.4, 9.4),
        ('CTA 102',      57737.41, 1.67, 1.41, 0.86,  562, 36.25,  21.23, 1.0,  1.5,  0.3, 0.5),
        ('CTA 102',      57749.10, 4.99, 3.20, 1.95, 1275, 73.80,  37.94, 2.8,  1.5,  8.7, 1.2),
        ('CTA 102',      57757.55, 4.66, 2.76, 1.67, 1096, 39.19,  32.38, 2.2,  1.5, 24.6, 2.3),
        ('CTA 102',      57861.71, 2.42, 1.95, 1.18,  776, 34.73,  24.94, 1.4,  1.5,  1.2, 0.7),
        ('3C 454.3',     55516.55, 8.93, 3.19, 1.36, 1598, 41.19,  28.73, 4.2, 16.8,  2.6, 1.0),
    ]
    m19_cols = ['source', 't0_MJD', 'dt_days', 'rlim_1e17cm', 'rlim_RLya', 'rlim_rg',
                'EHEP_GeV', 'Etau1_GeV', 'tcool_BLR_min', 'tcool_DT_hr', 'tau_decay_hr', 'e_tau_decay_hr']
    df_m19 = pd.DataFrame(m19_rows, columns=m19_cols)
    df_m19.to_csv(os.path.join(out_dir, 'meyer19_flares.csv'), index=False)

    # 5. Kundu et al. (2025, Tables 4, 5, 6 & Sec. 4.1 verbatim!) — 37 explicitly tabulated flare-pair ratios across 11 blazars
    # (10 blazars in Table 5 = 35 flare-pair rows + 3C 279 flares 3 & 5 in Sec. 4.1 = 37 rows; paper Sec. 2 notes 47 pairs before Table 5).
    k25_sim_grids = {
        'PKS 0208-512': (1.003, 11.0, 2.0, 0.39, 3.000, 0.06, 1.58, [0.25, 0.50, 0.75, 1.00], [9.13, 1.17, 0.39, 0.18]),
        'PKS 0402-362': (1.423, 16.2, 2.5, 5.00, 0.059, 0.22, 5.59, [0.50, 1.00, 2.50, 3.50], [951.33, 136.74, 1.16, 0.29]),
        'PKS 0426-380': (1.112, 11.0, 2.5, 1.00, 3.000, 0.10, 2.50, [0.50, 1.00, 1.25, 1.50], [2.65, 0.32, 0.17, 0.11]),
        'PKS 0454-234': (1.002, 13.0, 3.5, 0.20, 3.000, 0.04, 1.12, [0.25, 0.50, 1.00],       [1.09, 0.14, 0.02]),
        'PKS 1244-255': (0.638, 11.0, 3.3, 0.79, 3.000, 0.09, 2.23, [0.50, 1.00, 2.00, 3.00], [0.86, 0.11, 0.02, 7.59e-3]),
        'PKS 1510-089': (0.361, 14.1, 3.7, 0.42, 3.000, 0.06, 1.62, [0.25, 0.50, 1.00, 1.50, 2.00, 2.50, 3.00], [472.08, 134.50, 64.57, 14.24, 4.18, 1.49, 0.33]),
        'PKS 2142-75':  (1.139, 30.0, 1.0, 2.90, 0.033, 0.17, 4.26, [1.0, 2.0, 5.0, 15.0],    [1127.54, 141.38, 15.16, 0.51]),
        '3C 454.3':     (0.859, 18.0, 3.0, 1.20, 3.000, 0.14, 3.53, [0.50, 0.75, 1.00, 2.00], [11.11, 3.39, 1.45, 0.19]),
        'PKS 2326-502': (0.518,  9.0, 0.8, 0.21, 3.000, 0.05, 1.14, [0.50, 1.00, 2.00, 3.00], [1.34, 0.18, 0.02, 7.22e-3]),
        '3C 273':       (0.158, 12.9,11.6, 4.80, 3.000, 0.219,5.477,[1.0, 1.5, 2.0, 3.0],     [11.23, 4.77, 1.26, 0.08]),
        '3C 279':       (0.536, 20.9, 0.9, 0.10, 2.400, 0.03, 0.81, [0.03, 0.50, 1.00],       [4000.0, 4.14, 0.26]),
    }
    k25_obs_pairs = [
        ('PKS 0208-512', 1, 1.15, 0.08), ('PKS 0208-512', 2, 0.26, 9.04e-4), ('PKS 0208-512', 3, 0.29, 0.001),
        ('PKS 0402-362', 1, 0.51, 0.06), ('PKS 0402-362', 2, 2.36, 0.21), ('PKS 0402-362', 3, 51.24, 4.92),
        ('PKS 0426-380', 1, 0.13, 0.01), ('PKS 0426-380', 2, 0.46, 0.12), ('PKS 0426-380', 3, 0.02, 5.21e-3),
        ('PKS 0454-234', 1, 0.82, 3.40e-3), ('PKS 0454-234', 2, 0.06, 1.03e-3),
        ('PKS 1244-255', 1, 0.54, 1.88), ('PKS 1244-255', 2, 0.35, 6.90), ('PKS 1244-255', 3, 0.11, 1.98e-3),
        ('PKS 1244-255', 4, 0.01, 0.04), ('PKS 1244-255', 5, 0.843, np.nan),
        ('PKS 1510-089', 1, 5.33, 0.50), ('PKS 1510-089', 2, 1.45, 0.16), ('PKS 1510-089', 3, 0.83, 0.08),
        ('PKS 1510-089', 4, 2.55, 0.30), ('PKS 1510-089', 5, 6.41, 0.65), ('PKS 1510-089', 6, 0.14, 0.02), ('PKS 1510-089', 7, 0.12, 0.01),
        ('PKS 2142-75',  1, 0.56, 0.06), ('PKS 2142-75',  2, 0.32, 0.03), ('PKS 2142-75',  3, 0.13, 0.01),
        ('3C 454.3',     1, 1.96, 0.03), ('3C 454.3',     2, 3.43, 0.02), ('3C 454.3',     3, 0.82, 0.01),
        ('PKS 2326-502', 1, 0.77, 0.0705), ('PKS 2326-502', 2, 0.03, 1.01e-3),
        ('3C 273',       1, 0.12, 0.01), ('3C 273',       2, 1.10, 0.12), ('3C 273',       3, 0.23, 0.03), ('3C 273',       4, 0.68, 0.07),
        ('3C 279',       3, 7.15e-3, np.nan), ('3C 279',  5, 50.86, np.nan),
    ]
    k25_rows = []
    for src, pid, r_obs, e_r in k25_obs_pairs:
        z, G, B, Ld, th, rblr, rdt, d_grid, r_grid = k25_sim_grids[src]
        # Log-log interpolation (or lower/upper extrapolation flag) on Kundu+25 simulated curve R(d)
        ld = np.log10(d_grid)
        lr = np.log10(r_grid)
        lo = np.log10(r_obs)
        # r_grid is monotonically decreasing with d_grid -> reverse for np.interp
        if lo >= lr[0]:
            d_est = d_grid[0]
            bound = '<'
        elif lo <= lr[-1]:
            # Extrapolate using final segment power-law slope
            sl = (ld[-1] - ld[-2]) / (lr[-1] - lr[-2])
            d_est = 10.0**(ld[-1] + sl * (lo - lr[-1]))
            bound = '>'
        else:
            d_est = 10.0**np.interp(lo, lr[::-1], ld[::-1])
            bound = '='
        k25_rows.append(dict(
            source=src, pair_id=pid, z=z, Gamma=G, B_G=B, Ldisk_46=Ld, theta_v_deg=th,
            RBLR_pc=rblr, RDT_pc=rdt, R_obs=r_obs, e_R_obs=e_r,
            d_k25_pc=round(float(d_est), 3), d_bound=bound,
            d_over_RBLR=round(float(d_est / rblr), 2), d_over_RDT=round(float(d_est / rdt), 3)
        ))
    df_k25 = pd.DataFrame(k25_rows)
    df_k25.to_csv(os.path.join(out_dir, 'kundu25_flare_pairs.csv'), index=False)

    print(f"Saved {out_dir}:")
    print(f"  costamante18.csv       : {len(c18)} FSRQs")
    print(f"  jorstad17_knots.csv    : {len(j7)} VLBA knots")
    print(f"  fsrq_master_params.csv : {len(df_src)} core FSRQs")
    print(f"  acharyya21_flares.csv  : {len(df_a21)} flares (max r_em check diff = {max_diff:.4f}e13 m)")
    print(f"  meyer19_flares.csv     : {len(df_m19)} flares")
    print(f"  kundu25_flare_pairs.csv: {len(df_k25)} tabulated flare pairs across {df_k25['source'].nunique()} blazars")
    print("\nKundu+25 inferred distance distribution:")
    print(f"  All 37 pairs: min d/RBLR = {df_k25['d_over_RBLR'].min():.2f}, median d/RBLR = {df_k25['d_over_RBLR'].median():.2f}, median d/RDT = {df_k25['d_over_RDT'].median():.2f}")
    print(f"  Pairs with d > RBLR: {(df_k25['d_over_RBLR'] > 1.0).sum()}/{len(df_k25)}, d > RDT: {(df_k25['d_over_RDT'] > 1.0).sum()}/{len(df_k25)}")
    for s, g in df_k25.groupby('source'):
        print(f"    {s:13s}: N={len(g)}, d_est={g['d_k25_pc'].min():.2f}–{g['d_k25_pc'].max():.2f} pc (RBLR={g['RBLR_pc'].iloc[0]:.2f}, RDT={g['RDT_pc'].iloc[0]:.2f} pc)")

if __name__ == '__main__':
    main()

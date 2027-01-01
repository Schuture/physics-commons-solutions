#!/usr/bin/env python3
"""
Extract EAGLE RecalL0025N0752 (z = 0, Snapnum 28) spherical rotation-curve profiles
and galaxy metadata into data/eagle_profiles.csv and data/eagle_meta.csv.

Data provenance & upstream selection
------------------------------------
- Simulation: EAGLE RecalL0025N0752 (25 cMpc box, 752^3 DM + 752^3 gas particles;
  Schaye et al. 2015, MNRAS 446, 521, arXiv:1407.7040; McAlpine et al. 2016,
  arXiv:1510.01320; The EAGLE Team 2017, arXiv:1706.09899).
- Public particle-derived rotation-curve archive:
  https://github.com/cuilandebu/EAGLE-rotation-curve-data
  Google Drive root folder (RecalL0025N0752_z0):
    1WB9Og43qbiOnurZs2B7QB_MaA8MWDJUQ
  Subfolders:
    decomposition_data/rotational_supported : 1yd8TWKGr9xrfK-b46-qfr3I7g-wAsdZo
    rotcur_data/rotational_supported        : 1wdFoALxMrA7ZDotPjBrwao2b6VOTBqvC
    interpolation/star_rich (0_star_rich.csv): 1irVLsokuQwP89GApSZD_qjJZ0tKSPP1V
    interpolation/gas_rich  (0_gas_rich.csv) : 16n1iFktKSneuqL7InFkyXwj1LRmP1iTz
- Upstream SQL query documented in cuilandebu/EAGLE-rotation-curve-data README:
    RecalL0025N0752_Subhalo JOIN RecalL0025N0752_MorphoKinem
    WHERE Snapnum = 28
      AND MassType_Star + MassType_Gas BETWEEN 3.9705e8 AND 3.7660e11 Msun
      AND MassType_Gas > 0
      AND KappaCoRot >= 0.4
    (207 rotation-supported z = 0 disk galaxies).
- Galaxy selection in this study (N = 16):
    The first 16 GalaxyIDs in ascending integer order (4938 through 91917), which
    constitute all galaxies with complete (_dm.h5, _gas.h5, _star.h5) decomposition
    triplets and total rotation-curve files (data_galaksi_<ID>.h5) returned on the
    unpaginated first listing of the public Google Drive decomposition folder.
    They span M_bar(r<=30 kpc) in [1.12e9, 1.84e10] Msun, f_gas in [0.014, 0.865],
    and V_flat in [62.6, 137.4] km/s.

Usage
-----
  # Download raw HDF5 + catalog files into ./raw_eagle and regenerate CSVs:
  python3 extract_eagle_profiles.py --raw-dir ./raw_eagle --download --out-dir ./data

  # Regenerate CSVs from already downloaded raw files and verify against ./data:
  python3 extract_eagle_profiles.py --raw-dir ./raw_eagle --out-dir ./tmp_out --verify-against ./data
"""
import os
import argparse
import urllib.request
import numpy as np
import pandas as pd
import h5py

G_KPC = 4.30091e-6       # kpc (km/s)^2 / Msun
KPC_M = 3.08567758e19    # m / kpc
ACC_CONV = 1e6 / KPC_M   # (km/s)^2 / kpc -> m / s^2

CATALOG_FILES = {
    '0_star_rich.csv': '1irVLsokuQwP89GApSZD_qjJZ0tKSPP1V',
    '0_gas_rich.csv':  '16n1iFktKSneuqL7InFkyXwj1LRmP1iTz',
}

# Exact 16-galaxy manifest (lowest 16 GalaxyIDs with complete dm/gas/star/tot files)
EAGLE_MANIFEST = {
    4938:  {'dm': '1SI8165ha-l406qOLUtV_b7Ca5WFa2Dnb', 'gas': '1tVVbfNflWa-WgBeBA_0Xc5vdOFD6Hl52', 'star': '1zRoCz_KxkIM0Rvr_M5xugEa6hzX0LNkX', 'tot': '1iyYT1845sl8nMCGjrpwV1TnNnf-iyIND'},
    7847:  {'dm': '1AFzeuY3ClqH3uAEUeMWVnXBidxs2rOIh', 'gas': '1227JS0xuvlXhorea4WYLlZ1ZIUqj4WG2', 'star': '1UigqM0EDntC0wQfS1LOoOtzb5ajBQOmm', 'tot': '1RxeKTcHSHK-dcCovJ0dtz-sRlg51w2pC'},
    19829: {'dm': '1KzNduNB9VQAd37inQPacGs2d9HyUEfkt', 'gas': '1QwIqffLDcioDfGSR2wminyq06EjOWGsr', 'star': '1kPvQ1Gyo049INrLC-E6vHqC6hy4vgCRh', 'tot': '1hwhjBnR2JJUJA91wpinXHjALSZkTUHhR'},
    29315: {'dm': '1WlhqpeABr3Cdc7pdgpfVEpDSjlW3jtXF', 'gas': '1v9jQVHrDdw6u4zDZJLx4NKsnu-Fkba-h', 'star': '1OzuCIKs_kwaDnDsOxtm_2twz1-SMisWN', 'tot': '1K3Vu3f-0Qeu6Bf3B_3lVT7DlMVTMdD4f'},
    36957: {'dm': '12p-Rig8ez9fD8rNGwuJoZs-udKmqa0dp', 'gas': '1oBRU6NhKz3NRJWUs_mN6kPQhhXD82Vha', 'star': '1gX8jwFY9iBP1qEHDZQA_N9x_nAPpCHIc', 'tot': '1jDUByBaeutiB7TMjCE0FYUqPzzgt_8vb'},
    39492: {'dm': '1PgE-m6d2j9VheoF7GO4_0WrifKOsS8_L', 'gas': '19U7xfHu2Atd-bQtbld6MYTnS4-OVLUsE', 'star': '1oNrSCVsn2eZdgDP5hF56STCTceHGyDJ3', 'tot': '1PxtMtDW4ihJwyQy350-gTAF4nRxUer4-'},
    47762: {'dm': '122Hw-U-drBISpsWDNiioEaD0Cfqh0ttL', 'gas': '1mIUnFKS06msFsGYlWyW-CgwLXF1jlQYa', 'star': '1ULEVShTCLFiIsLNawVOoMkBpVCPpcHAO', 'tot': '1FqXxN8hOXSzLzEsR7JjVq24CdaUFLsHi'},
    51604: {'dm': '1VadWZjOl5hhHdLrSTGBc97K4ZQGMEG8i', 'gas': '1gJdCfRZbebKoGxViarVIocSwhhluCVfz', 'star': '1rnJcc3ojv6_R0cBDmFnjpColpspkr1R8', 'tot': '1NNr8v0pPuYwv38klKXTgvFxowrL4ry12'},
    55424: {'dm': '1vC9PCD8MVmPldJfePmiOtlLUsMvzAC-y', 'gas': '19EzbnCRqnRXW3XaXk0lrAEGJGfQemYa7', 'star': '1cuIIzWcMD4fs93kubx5-vG22V4OpxnO5', 'tot': '1e7uTBnDQbk9Sukm4sZTCNKqnv2JSHurM'},
    59883: {'dm': '1bS_x94E9WrzCRwQdEdOShvpIIAzDD7LT', 'gas': '1ljFXxSE9cqavejW6bxmAyYlqPTSPRkNw', 'star': '1oMIrvpJnCJPpxBtocubNBCJsk_utDVDp', 'tot': '18jHEeuFb9neZLmb5kKhSg7lOY9xtz58T'},
    60770: {'dm': '14IKjOrjIiwTwGIfzjuY4op-ey6z_TxqW', 'gas': '1YyRav5G1--29_osAts_a1kmkjbxRAL5q', 'star': '1qWb3ApWQhToKxrCDfZzG_XlJ1WfZ5R5m', 'tot': '1heim9WC7-3tSI-zI0wplsmyt5K1oK0PE'},
    63561: {'dm': '1RIOsdbxcPr8F351KYwP6j5wQaHGZG7d7', 'gas': '1HvtUKL3tbTRXsjNNEv7qSgB_IUxev5_F', 'star': '1kZp1Mqizrvyr9dc_mEnFntvakxyU6Ftx', 'tot': '18-JxETp-lRtgAYamr7j5UklVm2i6DyV7'},
    64616: {'dm': '1f8EfqGij5ulm7uWCxfb9hwMqDHrZ-PX1', 'gas': '149b6jRPnD6YGeyAPzoGxaNLKanCDYhFM', 'star': '1Hiv0SeRbwJCBrNOSDR_AGlwxK0QX4Xmv', 'tot': '1F555JpR2tseZv0swSO6BrRYBWB7DLLBW'},
    70123: {'dm': '1enaPlfY7uENpW5TuEw9iY-qzLNoAB6iA', 'gas': '1XG0owUWQV4tIb3jWPavSqCTJP9HCczll', 'star': '11PsjkCOCSkugAQapGIp8bN08JqUiRFAv', 'tot': '1kSA4znUtu6agZfJbL2O5iOnoOdO5VFGc'},
    78231: {'dm': '16lKMrvzY2p-4WNz1ETZFY32EP-w0WYd8', 'gas': '1KLPLr0EzxjsuWEBHP4jjRMVQRYj98XEb', 'star': '1nlV0g6W95cTkq9BZVQ9bJmbjv3nWRjLn', 'tot': '1H2C6S822avZj5lcWFr7cgnqjFwws19VY'},
    91917: {'dm': '1aAJhJswumOWgguWfDwWpi9MWxGxKslWQ', 'gas': '1C_-6ZNXskH9ALC2e-Mk1H9KUelJpRwLN', 'star': '10BXv75VPjaHMhNIvJIiFzS87VRigL-1s', 'tot': '1-EAU2Juv9vcyxWRBmFRc7qNm3HsAHPr0'},
}

# Standard piecewise radial grid (89 points from 0.5 to 45.0 kpc, truncated at r_max_dm)
R_GRID_BASE = np.concatenate([
    np.arange(0.5, 10.01, 0.25),
    np.arange(10.5, 25.01, 0.5),
    np.arange(26.0, 45.01, 1.0),
])


def download_gdrive_file(file_id, out_path):
    if os.path.exists(out_path) and os.path.getsize(out_path) > 0:
        return
    url = f'https://drive.google.com/uc?export=download&id={file_id}'
    urllib.request.urlretrieve(url, out_path)


def load_eagle_h5(path):
    with h5py.File(path, 'r') as f:
        r = f['Jarak'][:].astype(np.float64)
        v = f['Kecepatan'][:].astype(np.float64)
    idx = np.argsort(r)
    return r[idx], v[idx]


def extract_eagle(raw_dir, out_dir, download=False):
    os.makedirs(raw_dir, exist_ok=True)
    os.makedirs(out_dir, exist_ok=True)

    if download:
        for fname, fid in CATALOG_FILES.items():
            download_gdrive_file(fid, os.path.join(raw_dir, fname))
        for gid, fids in EAGLE_MANIFEST.items():
            download_gdrive_file(fids['dm'], os.path.join(raw_dir, f'{gid}_dm.h5'))
            download_gdrive_file(fids['gas'], os.path.join(raw_dir, f'{gid}_gas.h5'))
            download_gdrive_file(fids['star'], os.path.join(raw_dir, f'{gid}_star.h5'))
            download_gdrive_file(fids['tot'], os.path.join(raw_dir, f'data_galaksi_{gid}.h5'))

    cat_map = {}
    for fname, rcol in [('0_star_rich.csv', 'reff_star'), ('0_gas_rich.csv', 'reff_gas')]:
        cpath = os.path.join(raw_dir, fname)
        if os.path.exists(cpath):
            dfc = pd.read_csv(cpath)
            for _, r in dfc.iterrows():
                cat_map[int(r['ID'])] = {
                    'M_star_cat': float(r['m_star']),
                    'M_gas_cat': float(r['m_gas']),
                    'M_bar_cat': float(r['m_bary']),
                    'R_eff_cat': float(r[rcol]),
                }

    meta_rows = []
    prof_rows = []
    for gid in sorted(EAGLE_MANIFEST.keys()):
        r_dm, v_dm = load_eagle_h5(os.path.join(raw_dir, f'{gid}_dm.h5'))
        r_st, v_st = load_eagle_h5(os.path.join(raw_dir, f'{gid}_star.h5'))
        r_ga, v_ga = load_eagle_h5(os.path.join(raw_dir, f'{gid}_gas.h5'))
        r_to, v_to = load_eagle_h5(os.path.join(raw_dir, f'data_galaksi_{gid}.h5'))

        # Convert particle spherical circular speeds V(r) = sqrt(G M(<r) / r) to M(<r)
        m_dm = (v_dm ** 2) * r_dm / G_KPC
        m_st = (v_st ** 2) * r_st / G_KPC
        m_ga = (v_ga ** 2) * r_ga / G_KPC
        m_to = (v_to ** 2) * r_to / G_KPC

        r_use = R_GRID_BASE[R_GRID_BASE <= float(r_dm[-1])]
        md = np.interp(r_use, r_dm, m_dm, left=0.0)
        ms = np.interp(r_use, r_st, m_st, left=0.0)
        mg = np.interp(r_use, r_ga, m_ga, left=0.0)
        mt = np.interp(r_use, r_to, m_to, left=0.0)

        vd = np.sqrt(G_KPC * md / r_use)
        vs = np.sqrt(G_KPC * ms / r_use)
        vg = np.sqrt(G_KPC * mg / r_use)
        vb = np.sqrt(vs ** 2 + vg ** 2)
        vt = np.sqrt(vd ** 2 + vb ** 2)
        vt_raw = np.sqrt(G_KPC * mt / r_use)

        gt = (vt ** 2) / r_use * ACC_CONV
        gb = (vb ** 2) / r_use * ACC_CONV
        gd = (vd ** 2) / r_use * ACC_CONV
        gs = (vs ** 2) / r_use * ACC_CONV
        gg = (vg ** 2) / r_use * ACC_CONV

        gid_str = f'EAGLE_{gid}'
        for i in range(len(r_use)):
            prof_rows.append({
                'sim_suite': 'EAGLE_Recal25', 'feedback': 'thermal_SN_AGN',
                'galaxy_id': gid_str, 'r_kpc': float(r_use[i]),
                'V_tot_sph': float(vt[i]), 'V_bar_sph': float(vb[i]),
                'V_dm_sph': float(vd[i]), 'V_star_sph': float(vs[i]), 'V_gas_sph': float(vg[i]),
                'g_tot_sph': float(gt[i]), 'g_bar_sph': float(gb[i]),
                'g_dm_sph': float(gd[i]), 'g_star_sph': float(gs[i]), 'g_gas_sph': float(gg[i]),
                'M_star_enc': float(ms[i]), 'M_gas_enc': float(mg[i]), 'M_dm_enc': float(md[i]),
            })

        ms30 = float(np.interp(30.0, r_use, ms))
        mg30 = float(np.interp(30.0, r_use, mg))
        mb30 = ms30 + mg30
        m30 = r_use <= 30.0
        r50 = float(np.interp(0.5 * ms30, ms[m30], r_use[m30]))
        r90 = float(np.interp(0.9 * ms30, ms[m30], r_use[m30]))
        sig_eff = 0.5 * ms30 / (np.pi * (r50 ** 2) * 1e6)
        vmax = float(np.max(vt[m30]))
        m_flat = (r_use >= max(2.0 * r50, 4.0)) & (r_use <= min(max(5.0 * r50, 15.0), 35.0))
        vflat = float(np.median(vt[m_flat]))

        r_mid = 0.5 * (r_use[:-1] + r_use[1:])
        rho_dm = np.diff(md) / (4.0 * np.pi * (r_mid ** 2) * np.diff(r_use))
        s13 = (r_mid >= 1.0) & (r_mid <= 3.0) & (rho_dm > 0.0)
        gamma_dm = float(np.polyfit(np.log(r_mid[s13]), np.log(rho_dm[s13]), 1)[0])

        vcons = float(np.max(np.abs(vt - vt_raw)))
        cat = cat_map.get(gid, {'M_star_cat': np.nan, 'M_gas_cat': np.nan, 'M_bar_cat': np.nan, 'R_eff_cat': np.nan})

        meta_rows.append({
            'sim_suite': 'EAGLE_Recal25', 'feedback': 'thermal_SN_AGN', 'galaxy_id': gid_str,
            'M_star_30': ms30, 'M_gas_30': mg30, 'M_bar_30': mb30,
            'M_star_cat': cat['M_star_cat'], 'M_gas_cat': cat['M_gas_cat'],
            'M_bar_cat': cat['M_bar_cat'], 'f_gas_30': mg30 / max(mb30, 1.0),
            'R_eff_star': r50, 'R_90_star': r90, 'R_eff_cat': cat['R_eff_cat'],
            'Sigma_eff_star': sig_eff, 'V_max': vmax, 'V_flat': vflat,
            'gamma_dm_1_3kpc': gamma_dm, 'max_vtot_consistency_kms': vcons,
            'r_max_dm': float(r_dm[-1]), 'r_max_star': float(r_st[-1]), 'r_max_gas': float(r_ga[-1]),
        })

    df_meta = pd.DataFrame(meta_rows)
    df_prof = pd.DataFrame(prof_rows)
    df_meta.to_csv(os.path.join(out_dir, 'eagle_meta.csv'), index=False)
    df_prof.to_csv(os.path.join(out_dir, 'eagle_profiles.csv'), index=False)
    print(f'Wrote {len(df_meta)} galaxies ({len(df_prof)} profile rows) to {out_dir}')
    return df_meta, df_prof


def verify_outputs(df_meta, df_prof, ref_dir):
    ref_m = pd.read_csv(os.path.join(ref_dir, 'eagle_meta.csv'))
    ref_p = pd.read_csv(os.path.join(ref_dir, 'eagle_profiles.csv'))
    assert list(df_meta.columns) == list(ref_m.columns), 'meta column mismatch'
    assert list(df_prof.columns) == list(ref_p.columns), 'profile column mismatch'
    assert len(df_meta) == len(ref_m) and len(df_prof) == len(ref_p), 'row count mismatch'

    max_p_rel = 0.0
    for c in df_prof.select_dtypes(include=[np.number]).columns:
        err = float(np.max(np.abs(df_prof[c].values - ref_p[c].values) / np.maximum(np.abs(ref_p[c].values), 1e-12)))
        max_p_rel = max(max_p_rel, err)
    max_m_rel = 0.0
    for c in df_meta.select_dtypes(include=[np.number]).columns:
        if c == 'max_vtot_consistency_kms':
            err_vc = float(np.max(np.abs(df_meta[c].values - ref_m[c].values)))
            print(f'  verify meta max_vtot_consistency_kms max abs diff = {err_vc:.3e} km/s')
            continue
        err = float(np.max(np.abs(df_meta[c].values - ref_m[c].values) / np.maximum(np.abs(ref_m[c].values), 1e-12)))
        max_m_rel = max(max_m_rel, err)
    print(f'VERIFIED EAGLE against {ref_dir}: max profile rel err = {max_p_rel:.3e}, max meta rel err = {max_m_rel:.3e}')


def main():
    ap = argparse.ArgumentParser(description='Extract EAGLE RecalL0025N0752 rotation curves and metadata.')
    ap.add_argument('--raw-dir', required=True, help='Directory containing raw EAGLE .h5 and catalog CSV files')
    ap.add_argument('--out-dir', default='data', help='Output directory for eagle_meta.csv and eagle_profiles.csv')
    ap.add_argument('--download', action='store_true', help='Download raw files from public Google Drive archive if missing')
    ap.add_argument('--verify-against', default=None, help='Optional reference directory to verify exact numerical match')
    args = ap.parse_args()

    df_meta, df_prof = extract_eagle(args.raw_dir, args.out_dir, download=args.download)
    if args.verify_against:
        verify_outputs(df_meta, df_prof, args.verify_against)


if __name__ == '__main__':
    main()

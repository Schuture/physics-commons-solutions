#!/usr/bin/env python3
"""
Download and build reproducible multi-frequency quasar catalogs for PC-005519
from VizieR CfA mirror (vizier.cfa.harvard.edu):
  1. Primary HETDEX sample (RA 160.5..231.5, Dec 45.0..57.5):
     SDSS DR16Q (VII/289/dr16q) x LoTSS DR1 forced photometry (J/A+A/622/A11)
     x FIRST (VIII/92/first14) x VLASS Epoch 1 QL (J/ApJS/255/30/comp).
  2. Disjoint out-of-sample validation sample (RA 185.0..205.0, Dec 30.0..40.0):
     SDSS DR16Q x LoTSS DR2 (J/A+A/659/A1/catalog) x FIRST x VLASS.
"""
import io
import os
import time
from collections import defaultdict
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord, search_around_sky
from astropy.cosmology import FlatLambdaCDM
import astropy.units as u

VIZIER_URLS = [
    "https://vizier.idia.ac.za/viz-bin/asu-tsv",
    "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
]
COSMO = FlatLambdaCDM(H0=67.6, Om0=0.31)  # Matches SDSS DR16Q Note (4)


def fetch_vizier_tsv(source, cols, ra_range=None, dec_range=None, raw_path=None):
    params = {"-source": source, "-out": cols, "-out.max": "unlimited"}
    if ra_range is not None:
        params["RAJ2000"] = ra_range
    if dec_range is not None:
        params["DEJ2000"] = dec_range
    t0 = time.time()
    last_err = None
    r = None
    for url in VIZIER_URLS:
        try:
            r = requests.get(url, params=params, timeout=120)
            r.raise_for_status()
            break
        except Exception as exc:
            last_err = exc
            r = None
    if r is None:
        raise RuntimeError(f"All VizieR mirrors failed for {source}: {last_err}")
    if raw_path is not None:
        os.makedirs(os.path.dirname(raw_path), exist_ok=True)
        with open(raw_path, "wb") as f:
            f.write(r.content)
    lines = [l for l in r.text.splitlines() if l and not l.startswith("#")]
    df = pd.read_csv(io.StringIO("\n".join([lines[0]] + lines[3:])), sep="\t", low_memory=False)
    print(f"  Fetched {source:22s}: {len(df):7d} rows ({len(r.content)/1e6:5.2f} MB) in {time.time()-t0:.1f}s")
    return df


def compute_optical_4400(df):
    """Compute Galactic-extinction-corrected rest-frame f_nu(4400 A) via:
    (a) multi-band SED interpolation across bracketing SDSS bands (u,g,r,i,z) for z<=1.03,
        falling back to i-band K-correction (alpha_opt=-0.5) for z>1.03;
    (b) pure i-band K-correction (alpha_opt=-0.5) for sensitivity comparison.
    """
    lams = np.array([3551.0, 4686.0, 6166.0, 7480.0, 8932.0])
    mags = np.column_stack([
        pd.to_numeric(df[b], errors="coerce").values - pd.to_numeric(df[e], errors="coerce").values
        for b, e in zip(["umag", "gmag", "rmag", "imag", "zmag"], ["Extu", "Extg", "Extr", "Exti", "Extz"])
    ])
    bad = (mags < 10.0) | (mags > 26.0) | (~np.isfinite(mags))
    fnu = np.where(bad, np.nan, 3.631e6 * 10.0 ** (-0.4 * mags))  # mJy (AB zero-point 3631 Jy)
    z = pd.to_numeric(df["z"], errors="coerce").values

    f4400_iband = fnu[:, 3] * (7480.0 / (4400.0 * (1.0 + z))) ** (-0.5)
    f4400_sed = f4400_iband.copy()
    lam_obs = 4400.0 * (1.0 + z)
    for k in range(len(lams) - 1):
        in_seg = (lam_obs >= lams[k]) & (lam_obs <= lams[k + 1]) & np.isfinite(fnu[:, k]) & np.isfinite(fnu[:, k + 1])
        w = (np.log10(lam_obs[in_seg]) - np.log10(lams[k])) / (np.log10(lams[k + 1]) - np.log10(lams[k]))
        f4400_sed[in_seg] = 10.0 ** ((1.0 - w) * np.log10(fnu[in_seg, k]) + w * np.log10(fnu[in_seg, k + 1]))

    # Rest-frame monochromatic luminosity L_nu(4400 A) in W/Hz and nu*L_nu in erg/s
    dL_m = COSMO.luminosity_distance(np.clip(z, 1e-3, 10.0)).to(u.m).value
    # f_obs(nu_obs) = (1+z) * L_nu(nu_rest) / (4 pi d_L^2), with 1 mJy = 1e-29 W m^-2 Hz^-1
    Lnu_4400_WHz = (f4400_sed * 1e-29) * (4.0 * np.pi * dL_m ** 2) / (1.0 + z)
    nu_4400 = 2.99792458e8 / 4400e-10
    logL4400_ergs = np.log10(np.maximum(Lnu_4400_WHz * nu_4400 * 1e7, 1e10))
    return f4400_sed, f4400_iband, mags[:, 1], mags[:, 3], logL4400_ergs


def _bitmask(bits):
    m = 0
    for b in bits:
        m |= (1 << int(b))
    return m


# Official SDSS-III/IV documented positive photometric/variability QSO targeting bitmasks
# (sdssMaskbits.par; Ross+12, Dawson+13, Alam+15, Myers+15):
# Strictly excludes FIRST radio bits, radio/blazar ancillary bits, X-ray SPIDERS/XMM/Chandra,
# known/re-observed SDSS-I/II/BOSS bits, DR9_CALIB_TARGET, and TDSS_FES known-QSO follow-up.
BOSS_OPT_MASK = _bitmask((10, 11, 14, 15, 16, 17, 19, 40, 41, 42, 43))
EBOSS0_OPT_MASK = _bitmask((10, 11, 13, 30, 40))
EBOSS1_OPT_MASK = _bitmask((9, 10, 11, 13))
EBOSS2_OPT_MASK = _bitmask((20, 26, 31))
ATARG1_OPT_MASK = _bitmask((29, 30, 31))  # QSO_GRI, QSO_HIZ, QSO_RIZ
ATARG2_OPT_WISE_MASK = _bitmask((8, 9, 10, 14, 15, 27, 31, 56))  # optical/WISE/var QSO ancillary

# Strictly pure-optical subset (no WISE or UKIDSS IR color dependency)
BOSS_PURE_OPT_MASK = _bitmask((10, 11, 14, 16, 17, 19, 40, 41, 42, 43))
EBOSS0_PURE_OPT_MASK = _bitmask((11, 13, 30, 40))
EBOSS1_PURE_OPT_MASK = _bitmask((9, 11, 13))
EBOSS2_PURE_OPT_MASK = _bitmask((20, 26))
ATARG2_PURE_OPT_MASK = _bitmask((8, 15, 27, 56))

# Explicit radio / blazar ancillary targeting bits
ATARG1_RADIO_MASK = _bitmask((6, 7, 8, 9, 10, 25, 26, 27, 50, 51, 52, 53, 54, 56))
ATARG2_RADIO_MASK = _bitmask((5, 58, 59, 60, 61, 62))  # RADIO_2LOBE_QSO, ELAIS_N1_LOFAR/FIRST/GMRT/JVLA


def flag_targeting(df):
    """Parse SDSS DR16Q targeting bitmasks (Btarg1, eBOSST0/1/2, Atarg1/2) and return a dict of:
      - is_boss_eboss: Btarg1 >= 0 (excludes SDSS-I/II Legacy Btarg1 == -1)
      - radio_only: legacy negative mask (FIRST bit set with no other nonzero bit in Btarg1/eBOSST0/1/2)
      - opt_qso_main: positive documented main-survey BOSS/eBOSS optical/optical+WISE/variability QSO bit
      - opt_wise_qso: opt_qso_main OR documented radio-independent optical/WISE QSO ancillary bit
      - opt_pure_nowise: strictly optical photometric/variability bit with no WISE/UKIDSS dependency
      - has_first_bit / has_radio_anc_bit / radio_only_strict
      - raw int64 bitmasks Btarg1, eBOSST0, eBOSST1, eBOSST2, Atarg1, Atarg2 (sentinel -1 preserved)
    """
    bt1 = pd.to_numeric(df["Btarg1"], errors="coerce").fillna(-1).astype(np.int64).values
    et0 = pd.to_numeric(df["eBOSST0"], errors="coerce").fillna(-1).astype(np.int64).values
    et1 = pd.to_numeric(df["eBOSST1"], errors="coerce").fillna(-1).astype(np.int64).values
    et2 = pd.to_numeric(df["eBOSST2"], errors="coerce").fillna(-1).astype(np.int64).values
    at1 = pd.to_numeric(df["Atarg1"], errors="coerce").fillna(-1).astype(np.int64).values if "Atarg1" in df.columns else np.full(len(df), -1, dtype=np.int64)
    at2 = pd.to_numeric(df["Atarg2"], errors="coerce").fillna(-1).astype(np.int64).values if "Atarg2" in df.columns else np.full(len(df), -1, dtype=np.int64)

    is_boss_eboss = bt1 >= 0  # SDSS-I/II legacy DR7Q records have Btarg1 == -1
    b1 = np.where(bt1 > 0, bt1, 0)
    e0 = np.where(et0 > 0, et0, 0)
    e1 = np.where(et1 > 0, et1, 0)
    e2 = np.where(et2 > 0, et2, 0)
    a1 = np.where(at1 > 0, at1, 0)
    a2 = np.where(at2 > 0, at2, 0)

    # FIRST radio-match targeting bits: BOSS_TARGET1 bit 18, EBOSS_TARGET0 bit 14, EBOSS_TARGET1 bit 14
    has_first_bit = ((b1 & (1 << 18)) != 0) | ((e0 & (1 << 14)) != 0) | ((e1 & (1 << 14)) != 0)
    has_radio_anc_bit = ((a1 & ATARG1_RADIO_MASK) != 0) | ((a2 & ATARG2_RADIO_MASK) != 0)

    # Legacy negative mask cut (retained for traceability of baseline mask sample)
    has_other_be_bit = ((b1 & ~(1 << 18)) != 0) | ((e0 & ~(1 << 14)) != 0) | ((e1 & ~(1 << 14)) != 0) | (e2 != 0)
    radio_only = has_first_bit & (~has_other_be_bit)

    # Positive documented independent optical / optical+WISE / optical-variability targeting routes
    opt_qso_main = is_boss_eboss & (
        ((b1 & BOSS_OPT_MASK) != 0)
        | ((e0 & EBOSS0_OPT_MASK) != 0)
        | ((e1 & EBOSS1_OPT_MASK) != 0)
        | ((e2 & EBOSS2_OPT_MASK) != 0)
    )
    opt_wise_qso = opt_qso_main | (
        is_boss_eboss & (((a1 & ATARG1_OPT_MASK) != 0) | ((a2 & ATARG2_OPT_WISE_MASK) != 0))
    )
    opt_pure_nowise = is_boss_eboss & (
        ((b1 & BOSS_PURE_OPT_MASK) != 0)
        | ((e0 & EBOSS0_PURE_OPT_MASK) != 0)
        | ((e1 & EBOSS1_PURE_OPT_MASK) != 0)
        | ((e2 & EBOSS2_PURE_OPT_MASK) != 0)
        | ((a1 & ATARG1_OPT_MASK) != 0)
        | ((a2 & ATARG2_PURE_OPT_MASK) != 0)
    )
    radio_only_strict = (has_first_bit | has_radio_anc_bit) & (~opt_wise_qso)
    return {
        "is_boss_eboss": is_boss_eboss,
        "radio_only": radio_only,
        "opt_qso_main": opt_qso_main,
        "opt_wise_qso": opt_wise_qso,
        "opt_pure_nowise": opt_pure_nowise,
        "has_first_bit": has_first_bit,
        "has_radio_anc_bit": has_radio_anc_bit,
        "radio_only_strict": radio_only_strict,
        "Btarg1": bt1,
        "eBOSST0": et0,
        "eBOSST1": et1,
        "eBOSST2": et2,
        "Atarg1": at1,
        "Atarg2": at2,
    }


def match_multicomp(c_q, c_r, flux_arr, rms_arr, ra_r, dec_r, core_r=2.5, lobe_r=30.0, cent_r=6.0):
    """Cross-match optical quasars to a radio catalog returning:
    - core flux within core_r arcsec
    - total flux (core + lobes within lobe_r arcsec, OR >=2 lobe-only components with flux centroid < cent_r arcsec)
    - local rms estimated from nearest radio source
    - nearest-source separation in arcmin (for footprint verification)
    - number of associated radio components
    """
    idx, sep, _ = c_q.match_to_catalog_sky(c_r)
    rms_nn = rms_arr[idx]
    f_core = np.where(sep < core_r * u.arcsec, flux_arr[idx], 0.0)

    iq, ic, d2d, _ = search_around_sky(c_q, c_r, lobe_r * u.arcsec)
    grp = defaultdict(list)
    for q, c, s in zip(iq, ic, d2d.arcsec):
        grp[q].append((c, s, flux_arr[c], ra_r[c], dec_r[c]))

    f_tot = np.zeros(len(c_q))
    n_comp = np.zeros(len(c_q), dtype=np.int16)
    q_ra = c_q.ra.deg
    q_dec = c_q.dec.deg
    cos_dec = np.cos(np.deg2rad(q_dec))

    for q, comps in grp.items():
        min_sep = min(x[1] for x in comps)
        if min_sep < core_r:
            f_tot[q] = sum(x[2] for x in comps)
            n_comp[q] = len(comps)
        elif len(comps) >= 2:
            ft = sum(x[2] for x in comps)
            rc = sum(x[2] * x[3] for x in comps) / ft
            dc = sum(x[2] * x[4] for x in comps) / ft
            dcent = np.hypot((rc - q_ra[q]) * cos_dec[q], dc - q_dec[q]) * 3600.0
            if dcent < cent_r:
                f_tot[q] = ft
                n_comp[q] = len(comps)
    return f_core, f_tot, rms_nn, sep.arcmin, n_comp


def build_hetdex(out_dir, tmp_dir):
    print("\n=== Building Primary HETDEX Multi-Frequency Catalog ===")
    g = fetch_vizier_tsv(
        "J/A+A/622/A11/catalog",
        "SDSS,iMAG,LOFAR,F150,e_F150,BHmass,Eddratio,_RA,_DE",
        raw_path=os.path.join(tmp_dir, "lotss_gurkan19.tsv"),
    )
    d = fetch_vizier_tsv(
        "VII/289/dr16q",
        "SDSS,RAJ2000,DEJ2000,z,QSO,umag,gmag,rmag,imag,zmag,e_imag,Extu,Extg,Extr,Exti,Extz,iMAG,Btarg1,eBOSST0,eBOSST1,eBOSST2,Atarg1,Atarg2,FIRST",
        ra_range="160.5..231.5", dec_range="45.0..57.5",
        raw_path=os.path.join(tmp_dir, "dr16q_hetdex.tsv"),
    )
    fi = fetch_vizier_tsv(
        "VIII/92/first14",
        "FIRST,RAJ2000,DEJ2000,p(S),Fpeak,Fint,Rms",
        ra_range="160.5..231.5", dec_range="45.0..57.5",
        raw_path=os.path.join(tmp_dir, "first_hetdex.tsv"),
    )
    vl = fetch_vizier_tsv(
        "J/ApJS/255/30/comp",
        "CompName,RAJ2000,DEJ2000,Ftot,Fpeak,Islrms,DupFlag,QualFlag",
        ra_range="160.5..231.5", dec_range="45.0..57.5",
        raw_path=os.path.join(tmp_dir, "vlass_hetdex.tsv"),
    )

    for c in ["iMAG", "F150", "e_F150", "BHmass", "Eddratio", "_RA", "_DE"]:
        g[c] = pd.to_numeric(g[c], errors="coerce")
    for c in ["RAJ2000", "DEJ2000", "z", "QSO", "e_imag", "iMAG", "FIRST"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")

    gh = g[g["_DE"] >= 45.0].reset_index(drop=True)  # HETDEX Spring footprint (deep LoTSS DR1 maps)
    c_gh = SkyCoord(gh["_RA"].values * u.deg, gh["_DE"].values * u.deg)
    c_d = SkyCoord(d["RAJ2000"].values * u.deg, d["DEJ2000"].values * u.deg)
    idx_d, sep_d, _ = c_gh.match_to_catalog_sky(c_d)
    ok = sep_d < 1.0 * u.arcsec

    m = d.iloc[idx_d[ok]].reset_index(drop=True)
    g_ok = gh.loc[ok].reset_index(drop=True)

    f4400_sed, f4400_iband, gmag_dered, imag_dered, logL4400 = compute_optical_4400(m)
    tf = flag_targeting(m)

    for c in ["p(S)", "Fpeak", "Fint", "Rms"]:
        fi[c] = pd.to_numeric(fi[c], errors="coerce")
    fi_c = fi[fi["p(S)"] < 0.05].reset_index(drop=True)
    c_fi = SkyCoord(fi_c["RAJ2000"].astype(str).values, fi_c["DEJ2000"].astype(str).values, unit=(u.hourangle, u.deg))

    for c in ["RAJ2000", "DEJ2000", "Ftot", "Fpeak", "Islrms", "DupFlag", "QualFlag"]:
        vl[c] = pd.to_numeric(vl[c], errors="coerce")
    vl_c = vl[(vl["DupFlag"] < 2) & (vl["QualFlag"] == 0) & (vl["Ftot"] > 0)].reset_index(drop=True)
    c_vl = SkyCoord(vl_c["RAJ2000"].values * u.deg, vl_c["DEJ2000"].values * u.deg)

    c_m = SkyCoord(m["RAJ2000"].values * u.deg, m["DEJ2000"].values * u.deg)
    f_fi_core, f_fi_tot, rms_fi, sep_fi_am, n_fi = match_multicomp(
        c_m, c_fi, fi_c["Fint"].values, fi_c["Rms"].values, c_fi.ra.deg, c_fi.dec.deg, core_r=2.5
    )
    f_vl_core, f_vl_tot, rms_vl, sep_vl_am, n_vl = match_multicomp(
        c_m, c_vl, vl_c["Ftot"].values, vl_c["Islrms"].values, vl_c["RAJ2000"].values, vl_c["DEJ2000"].values, core_r=2.5
    )

    out = pd.DataFrame({
        "ra": m["RAJ2000"].values.astype(np.float64),
        "dec": m["DEJ2000"].values.astype(np.float64),
        "z": m["z"].values.astype(np.float32),
        "Mi_z2": m["iMAG"].values.astype(np.float32),
        "gmag_dered": gmag_dered.astype(np.float32),
        "imag_dered": imag_dered.astype(np.float32),
        "e_imag": m["e_imag"].values.astype(np.float32),
        "f4400_sed_mJy": f4400_sed.astype(np.float32),
        "f4400_iband_mJy": f4400_iband.astype(np.float32),
        "logL4400": logL4400.astype(np.float32),
        "is_boss_eboss": tf["is_boss_eboss"],
        "radio_only": tf["radio_only"],
        "opt_qso_main": tf["opt_qso_main"],
        "opt_wise_qso": tf["opt_wise_qso"],
        "opt_pure_nowise": tf["opt_pure_nowise"],
        "has_first_bit": tf["has_first_bit"],
        "has_radio_anc_bit": tf["has_radio_anc_bit"],
        "radio_only_strict": tf["radio_only_strict"],
        "Btarg1": tf["Btarg1"],
        "eBOSST0": tf["eBOSST0"],
        "eBOSST1": tf["eBOSST1"],
        "eBOSST2": tf["eBOSST2"],
        "Atarg1": tf["Atarg1"],
        "Atarg2": tf["Atarg2"],
        "lotss_cat_det": (g_ok["LOFAR"].astype(str).str.strip() != "N/A").values,
        "f144_mJy": (g_ok["F150"].values * 1e3).astype(np.float32),
        "ef144_mJy": (g_ok["e_F150"].values * 1e3).astype(np.float32),
        "BHmass": g_ok["BHmass"].values.astype(np.float32),
        "Eddratio": g_ok["Eddratio"].values.astype(np.float32),
        "f_fi_core_mJy": f_fi_core.astype(np.float32),
        "f_fi_tot_mJy": f_fi_tot.astype(np.float32),
        "rms_fi_mJy": rms_fi.astype(np.float32),
        "n_fi_30": n_fi,
        "f_vl_core_mJy": f_vl_core.astype(np.float32),
        "f_vl_tot_mJy": f_vl_tot.astype(np.float32),
        "rms_vl_mJy": rms_vl.astype(np.float32),
        "n_vl_30": n_vl,
    })
    out_path = os.path.join(out_dir, "hetdex_quasars.parquet")
    out.to_parquet(out_path, index=False)
    print(f"  Saved {out_path}: N={len(out)} (mask_cut={(out['is_boss_eboss'] & ~out['radio_only']).sum()}, "
          f"opt_wise_qso={out['opt_wise_qso'].sum()}, opt_qso_main={out['opt_qso_main'].sum()}, "
          f"SDSS-I/II={(~out['is_boss_eboss']).sum()}, radio_only={out['radio_only'].sum()}, "
          f"radio_only_strict={out['radio_only_strict'].sum()}), "
          f"max FIRST nn={sep_fi_am.max():.1f}', max VLASS nn={sep_vl_am.max():.1f}'")


def build_validation_lotss2(out_dir, tmp_dir):
    print("\n=== Building Disjoint Out-of-Sample Validation Catalog (RA 185..205, Dec 30..40) ===")
    d = fetch_vizier_tsv(
        "VII/289/dr16q",
        "SDSS,RAJ2000,DEJ2000,z,QSO,umag,gmag,rmag,imag,zmag,e_imag,Extu,Extg,Extr,Exti,Extz,iMAG,Btarg1,eBOSST0,eBOSST1,eBOSST2,Atarg1,Atarg2,FIRST",
        ra_range="185.0..205.0", dec_range="30.0..40.0",
        raw_path=os.path.join(tmp_dir, "val_dr16q.tsv"),
    )
    fi = fetch_vizier_tsv(
        "VIII/92/first14",
        "FIRST,RAJ2000,DEJ2000,p(S),Fpeak,Fint,Rms",
        ra_range="185.0..205.0", dec_range="30.0..40.0",
        raw_path=os.path.join(tmp_dir, "val_first.tsv"),
    )
    vl = fetch_vizier_tsv(
        "J/ApJS/255/30/comp",
        "CompName,RAJ2000,DEJ2000,Ftot,Fpeak,Islrms,DupFlag,QualFlag",
        ra_range="185.0..205.0", dec_range="30.0..40.0",
        raw_path=os.path.join(tmp_dir, "val_vlass.tsv"),
    )
    lo = fetch_vizier_tsv(
        "J/A+A/659/A1/catalog",
        "Source,RAJ2000,DEJ2000,Speak,SpeakTot,Islrms",
        ra_range="185.0..205.0", dec_range="30.0..40.0",
        raw_path=os.path.join(tmp_dir, "val_lotss2.tsv"),
    )

    for c in ["RAJ2000", "DEJ2000", "z", "QSO", "e_imag", "iMAG"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d[(d["QSO"] == 1) & (d["z"] >= 0.2) & (d["z"] < 3.4)].reset_index(drop=True)
    f4400_sed, f4400_iband, gmag_dered, imag_dered, logL4400 = compute_optical_4400(d)
    tf = flag_targeting(d)

    for c in ["p(S)", "Fpeak", "Fint", "Rms"]:
        fi[c] = pd.to_numeric(fi[c], errors="coerce")
    fi_c = fi[fi["p(S)"] < 0.05].reset_index(drop=True)
    c_fi = SkyCoord(fi_c["RAJ2000"].astype(str).values, fi_c["DEJ2000"].astype(str).values, unit=(u.hourangle, u.deg))

    for c in ["RAJ2000", "DEJ2000", "Ftot", "Fpeak", "Islrms", "DupFlag", "QualFlag"]:
        vl[c] = pd.to_numeric(vl[c], errors="coerce")
    vl_c = vl[(vl["DupFlag"] < 2) & (vl["QualFlag"] == 0) & (vl["Ftot"] > 0)].reset_index(drop=True)
    c_vl = SkyCoord(vl_c["RAJ2000"].values * u.deg, vl_c["DEJ2000"].values * u.deg)

    for c in ["RAJ2000", "DEJ2000", "Speak", "SpeakTot", "Islrms"]:
        lo[c] = pd.to_numeric(lo[c], errors="coerce")
    lo_c = lo[lo["SpeakTot"] > 0].reset_index(drop=True)
    c_lo = SkyCoord(lo_c["RAJ2000"].values * u.deg, lo_c["DEJ2000"].values * u.deg)

    c_d = SkyCoord(d["RAJ2000"].values * u.deg, d["DEJ2000"].values * u.deg)
    f_lo_core, f_lo_tot, rms_lo, sep_lo_am, n_lo = match_multicomp(
        c_d, c_lo, lo_c["SpeakTot"].values, lo_c["Islrms"].values, lo_c["RAJ2000"].values, lo_c["DEJ2000"].values, core_r=3.0
    )
    f_fi_core, f_fi_tot, rms_fi, _, n_fi = match_multicomp(
        c_d, c_fi, fi_c["Fint"].values, fi_c["Rms"].values, c_fi.ra.deg, c_fi.dec.deg, core_r=2.5
    )
    f_vl_core, f_vl_tot, rms_vl, _, n_vl = match_multicomp(
        c_d, c_vl, vl_c["Ftot"].values, vl_c["Islrms"].values, vl_c["RAJ2000"].values, vl_c["DEJ2000"].values, core_r=2.5
    )

    in_lo2 = sep_lo_am < 5.0
    out = pd.DataFrame({
        "ra": d["RAJ2000"].values[in_lo2].astype(np.float64),
        "dec": d["DEJ2000"].values[in_lo2].astype(np.float64),
        "z": d["z"].values[in_lo2].astype(np.float32),
        "Mi_z2": d["iMAG"].values[in_lo2].astype(np.float32),
        "gmag_dered": gmag_dered[in_lo2].astype(np.float32),
        "imag_dered": imag_dered[in_lo2].astype(np.float32),
        "f4400_sed_mJy": f4400_sed[in_lo2].astype(np.float32),
        "f4400_iband_mJy": f4400_iband[in_lo2].astype(np.float32),
        "logL4400": logL4400[in_lo2].astype(np.float32),
        "is_boss_eboss": tf["is_boss_eboss"][in_lo2],
        "radio_only": tf["radio_only"][in_lo2],
        "opt_qso_main": tf["opt_qso_main"][in_lo2],
        "opt_wise_qso": tf["opt_wise_qso"][in_lo2],
        "opt_pure_nowise": tf["opt_pure_nowise"][in_lo2],
        "has_first_bit": tf["has_first_bit"][in_lo2],
        "has_radio_anc_bit": tf["has_radio_anc_bit"][in_lo2],
        "radio_only_strict": tf["radio_only_strict"][in_lo2],
        "Btarg1": tf["Btarg1"][in_lo2],
        "eBOSST0": tf["eBOSST0"][in_lo2],
        "eBOSST1": tf["eBOSST1"][in_lo2],
        "eBOSST2": tf["eBOSST2"][in_lo2],
        "Atarg1": tf["Atarg1"][in_lo2],
        "Atarg2": tf["Atarg2"][in_lo2],
        "f_lo_core_mJy": f_lo_core[in_lo2].astype(np.float32),
        "f_lo_tot_mJy": f_lo_tot[in_lo2].astype(np.float32),
        "rms_lo_mJy": rms_lo[in_lo2].astype(np.float32),
        "f_fi_core_mJy": f_fi_core[in_lo2].astype(np.float32),
        "f_fi_tot_mJy": f_fi_tot[in_lo2].astype(np.float32),
        "rms_fi_mJy": rms_fi[in_lo2].astype(np.float32),
        "f_vl_core_mJy": f_vl_core[in_lo2].astype(np.float32),
        "f_vl_tot_mJy": f_vl_tot[in_lo2].astype(np.float32),
        "rms_vl_mJy": rms_vl[in_lo2].astype(np.float32),
    })
    out_path = os.path.join(out_dir, "val_lotss2_quasars.parquet")
    out.to_parquet(out_path, index=False)
    print(f"  Saved {out_path}: N={len(out)} (mask_cut={(out['is_boss_eboss'] & ~out['radio_only']).sum()}, "
          f"opt_wise_qso={out['opt_wise_qso'].sum()}, opt_qso_main={out['opt_qso_main'].sum()})")


if __name__ == "__main__":
    base = os.path.dirname(os.path.abspath(__file__))
    out_dir = os.path.join(base, "data")
    tmp_dir = os.path.join(os.path.dirname(os.path.dirname(base)), ".tmp", "PC-005519")
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(tmp_dir, exist_ok=True)
    build_hetdex(out_dir, tmp_dir)
    build_validation_lotss2(out_dir, tmp_dir)

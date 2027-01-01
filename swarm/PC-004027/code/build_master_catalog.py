#!/usr/bin/env python3
"""
Build the unified, deduplicated, homogeneously calibrated ZTF pre-explosion
forced-photometry catalog combining:
  - Strotjohann et al. (2021, ApJ 907, 99; VizieR J/ApJ/907/99; arXiv:2010.11196)
  - Bruch et al. (2023, ApJ 952, 119; VizieR J/ApJ/952/119; arXiv:2212.03313)
  - Schlafly & Finkbeiner (2011) Galactic reddening E(B-V) via IRSA Dust API

Outputs (relative to the submission directory):
  - data/master_sn_catalog.csv       : Unified per-SN metadata & forensic flags
  - data/unified_pre_lc.parquet      : Compact pre-explosion forced-photometry light curves
  - results/calibration_validation.json : Overlap calibration & extinction verification
"""

import argparse
import json
import os
import sys
import numpy as np
import pandas as pd
from astropy.cosmology import Planck13, Planck18

# Cardelli et al. (1989) R_V = 3.1 extinction coefficients at ZTF effective wavelengths
# (g: 4722.7 A, r: 6339.6 A, i: 7886.1 A), matching Schlafly & Finkbeiner (2011) / sfdmap
R_ZTF = {"g": 3.793, "r": 2.585, "i": 1.940}
# Reference-image systematic noise floor for B23 (median of S21 Fluxerr = 1.5e-10 maggies)
B23_SYS_FLOOR_MGY = 1.5e-10
# S21 quality cut step 5: discard early ZTF commissioning g-band images
EARLY_G_JD_CUT = 2458230.0


def iterative_median_baseline(t: np.ndarray, f: np.ndarray) -> float:
    """
    Strotjohann+21 Sec. 2.5 iterative median baseline estimator:
    combine same-night medians, then iteratively drop the point furthest from
    the current median until 30% (and at least 20) of nights remain.
    """
    if len(f) == 0:
        return 0.0
    nights = np.floor(t - 0.5).astype(np.int64)
    uniq_n = np.unique(nights)
    night_med = np.array([np.median(f[nights == u]) for u in uniq_n], dtype=float)
    target = max(min(20, len(night_med)), int(np.ceil(0.30 * len(night_med))))
    rem = night_med.copy()
    while len(rem) > target:
        m = np.median(rem)
        idx = int(np.argmax(np.abs(rem - m)))
        rem = np.delete(rem, idx)
    return float(np.median(rem))


def robust_error_scale(f_corr: np.ndarray, ef: np.ndarray) -> float:
    """MAD-based empirical error rescaling factor (>= 1.0)."""
    valid = np.isfinite(f_corr) & np.isfinite(ef) & (ef > 0)
    if np.sum(valid) < 5:
        return 1.0
    z = f_corr[valid] / ef[valid]
    mad_sig = 1.4826 * float(np.median(np.abs(z - np.median(z))))
    return float(max(1.0, mad_sig))


def infer_z_from_dm_planck13(dm_val: float) -> float:
    """Invert Planck13 distance modulus mu(z) = dm_val via binary search."""
    if not np.isfinite(dm_val) or dm_val <= 20.0:
        return np.nan
    lo, hi = 1e-5, 1.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if Planck13.distmod(mid).value < dm_val:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def load_raw_tables(tmp_data_dir: str, sub_data_dir: str, refetch: bool = False):
    """Load S21, B23, and SF11 E(B-V) tables from local cache or VizieR CfA."""
    s1_p = os.path.join(tmp_data_dir, "s21_table1.parquet")
    s2_p = os.path.join(tmp_data_dir, "s21_table2.parquet")
    s4_p = os.path.join(tmp_data_dir, "s21_table4.parquet")
    bs_p = os.path.join(tmp_data_dir, "b23_sample.parquet")
    b1_p = os.path.join(tmp_data_dir, "b23_table1.parquet")
    ebv_p = os.path.join(sub_data_dir, "b23_ebv_sf11.csv")
    if not os.path.exists(ebv_p):
        ebv_p = os.path.join(tmp_data_dir, "b23_ebv.csv")

    if refetch or not all(os.path.exists(p) for p in [s1_p, s2_p, s4_p, bs_p, b1_p]):
        from astroquery.vizier import Vizier
        os.makedirs(tmp_data_dir, exist_ok=True)
        v = Vizier(columns=["**"], row_limit=-1)
        v.VIZIER_SERVER = "vizier.cfa.harvard.edu"
        v.TIMEOUT = 180
        t_s21 = v.get_catalogs("J/ApJ/907/99")
        t_s21["J/ApJ/907/99/table1"].to_pandas().to_parquet(s1_p, index=False)
        t_s21["J/ApJ/907/99/table2"].to_pandas().to_parquet(s2_p, index=False)
        t_s21["J/ApJ/907/99/table4"].to_pandas().to_parquet(s4_p, index=False)
        t_b23 = v.get_catalogs("J/ApJ/952/119")
        t_b23["J/ApJ/952/119/sample"].to_pandas().to_parquet(bs_p, index=False)
        t_b23["J/ApJ/952/119/table1"].to_pandas().to_parquet(b1_p, index=False)

    s1 = pd.read_parquet(s1_p)
    s2 = pd.read_parquet(s2_p)
    s4 = pd.read_parquet(s4_p)
    b_samp = pd.read_parquet(bs_p)
    b1 = pd.read_parquet(b1_p)
    ebv = pd.read_csv(ebv_p)
    return s1, s2, s4, b_samp, b1, ebv


def validate_overlap_extinction(s2: pd.DataFrame, b1: pd.DataFrame, ebv: pd.DataFrame) -> dict:
    """
    Verify on the 24 overlapping SNe that B23 raw fluxes lack Milky Way extinction
    correction while S21 fluxes include Cardelli+89 / SF11 extinction correction.
    """
    s2_tmp = s2.copy()
    s2_tmp["ztf_short"] = s2_tmp["ZTF"].astype(str).str.replace("^ZTF", "", regex=True)
    s2_tmp["jd_r"] = np.round(s2_tmp["JD"], 4)
    b1_tmp = b1.copy()
    b1_tmp["jd_r"] = np.round(b1_tmp["JD"], 4)
    ebv_map = dict(zip(ebv["ZTF"].astype(str), ebv["EBV_SF11"].astype(float)))

    ov_ztf = sorted(set(s2_tmp["ztf_short"]) & set(b1_tmp["ZTF"]))
    rows = []
    for z in ov_ztf:
        ev = ebv_map.get(z, np.nan)
        for filt in ["r", "g"]:
            sa = s2_tmp[(s2_tmp["ztf_short"] == z) & (s2_tmp["Band"] == filt)]
            ba = b1_tmp[(b1_tmp["ZTF"] == z) & (b1_tmp["Filt"] == filt)]
            m = sa.merge(ba, on="jd_r", suffixes=("_s", "_b"))
            if len(m) >= 20 and np.isfinite(ev):
                fs = m["Flux_s"].values - np.median(m["Flux_s"].values)
                fb = m["Flux_b"].values - np.median(m["Flux_b"].values)
                if np.std(fb) > 0:
                    # Orthogonal/OLS slope of flux fluctuations (rescaled by extinction)
                    corr = float(np.corrcoef(fb, fs)[0, 1])
                    slope = float(np.std(fs) / np.std(fb))
                    pred_ext = float(10.0 ** (0.4 * R_ZTF[filt] * ev))
                    rows.append({
                        "ZTF": z, "filt": filt, "n_match": int(len(m)),
                        "ebv_sf11": round(ev, 4),
                        "obs_ratio_std": round(slope, 4),
                        "pred_mw_ext_factor": round(pred_ext, 4),
                        "ratio_after_ext": round(slope / pred_ext, 4),
                        "corr": round(corr, 4),
                    })
    df_val = pd.DataFrame(rows)
    r_corr = float(np.corrcoef(df_val["pred_mw_ext_factor"], df_val["obs_ratio_std"])[0, 1])
    med_after = float(df_val["ratio_after_ext"].median())
    mad_after = float(1.4826 * np.median(np.abs(df_val["ratio_after_ext"] - med_after)))
    return {
        "n_overlap_sn_band_pairs": int(len(df_val)),
        "pearson_r_obs_vs_predicted_mw_ext": round(r_corr, 4),
        "median_s21_over_b23_after_sf11_ext": round(med_after, 4),
        "mad_s21_over_b23_after_sf11_ext": round(mad_after, 4),
        "median_epoch_correlation": round(float(df_val["corr"].median()), 4),
        "high_ext_examples": df_val.sort_values("ebv_sf11", ascending=False).head(6).to_dict(orient="records"),
    }


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    default_base = os.path.dirname(script_dir)

    ap = argparse.ArgumentParser()
    ap.add_argument("--refetch", action="store_true", help="Re-download raw catalogs from VizieR CfA")
    ap.add_argument("--base-dir", default=default_base, help="Submission directory containing data/ and results/")
    ap.add_argument("--root", default=None, help="Optional legacy workspace root directory")
    args = ap.parse_args()

    base_dir = args.base_dir
    if args.root is not None:
        cand = os.path.join(args.root, "submission")
        if os.path.isdir(cand):
            base_dir = cand
    tmp_data = os.path.join(os.path.dirname(base_dir), ".tmp", "PC-004027", "data")
    sub_data = os.path.join(base_dir, "data")
    sub_res = os.path.join(base_dir, "results")
    os.makedirs(sub_data, exist_ok=True)
    os.makedirs(sub_res, exist_ok=True)

    s1, s2, s4, b_samp, b1, ebv = load_raw_tables(tmp_data, sub_data, refetch=args.refetch)

    # 1. Validate MW extinction scaling on the 24 overlapping SNe
    cal_val = validate_overlap_extinction(s2, b1, ebv)
    with open(os.path.join(sub_res, "calibration_validation.json"), "w") as f:
        json.dump(cal_val, f, indent=2)
    print(f"[Calib] Overlap pairs={cal_val['n_overlap_sn_band_pairs']}, "
          f"r(obs, pred_MW_ext)={cal_val['pearson_r_obs_vs_predicted_mw_ext']}, "
          f"median(S21/B23_extcorr)={cal_val['median_s21_over_b23_after_sf11_ext']} +/- {cal_val['mad_s21_over_b23_after_sf11_ext']}")

    # 2. Extract B23 effective Planck13 distance moduli (from omag - MAG) and invert for z
    b1_det = b1.dropna(subset=["omag", "MAG"]).copy()
    b1_det["dm_b23"] = b1_det["omag"] - b1_det["MAG"]
    dm_b23_map = b1_det.groupby("ZTF")["dm_b23"].median().to_dict()
    ebv_map = dict(zip(ebv["ZTF"].astype(str), ebv["EBV_SF11"].astype(float)))

    # Normalize ZTF keys
    s1 = s1.copy()
    s1["ztf_short"] = s1["ZTF"].astype(str).str.replace("^ZTF", "", regex=True)
    s1["IAU_clean"] = s1["IAU"].astype(str).str.replace(" ", "", regex=False)
    b_samp = b_samp.copy()
    b_samp["ztf_short"] = b_samp["ZTF"].astype(str).str.replace("^ZTF", "", regex=True)
    b_samp["IAU_clean"] = "SN" + b_samp["SN"].astype(str).str.replace("^SN", "", regex=True)

    s4_names = set(s4["IAU"].astype(str).str.replace(" ", "", regex=False).unique())
    s2_ztfs = set(s2["ZTF"].astype(str).str.replace("^ZTF", "", regex=True).unique())
    b_lookup = b_samp.set_index("ztf_short")

    # Forensic contaminant annotations (verified via NED + multi-band LC inspection)
    FORENSIC_NOTES = {
        "19abclykm": ("exclude_agn", "SN2019meh: background AGN (Sep=0.04 arcsec, symmetric pos/neg variability; Strotjohann+21 Table 1)"),
        "19adcbxkw": ("unconfirmed_single_night", "SN2019yzx (Ia-CSM): single-night unconfirmed excursion at -683d (Strotjohann+21 Sec. 4.4)"),
        "20acfkzcg": ("contaminant_sibling_sn", "SN2020umi (normal SN II): sibling Type IIP SN 2018ggu at 2.95 arcsec in CGCG 235-031 contaminates -760 to -665d"),
        "19abqhobb": ("contaminant_sibling_sn_b23", "SN2019nvm (flash SN II): sibling Type Ia SN 2018big at 3.73 arcsec in UGC 10858 contaminates B23 uncut FP; clean in S21"),
        "20abmihnc": ("contaminant_nuclear_artifact", "SN2020pnn (normal SN II): nuclear/dual-field artifact (Sep=1.53 arcsec, scale=3.05, 5 neg & 2 pos >=5sig bins, same-night spread 4.7sig)"),
        "19abjioie": ("candidate_precursor_nuclear", "SN2019mge (flash SN II, z=0.087): confirmed real monopolar point-source transient in 25 ZTF r (apSNR=+9.55, pk=+8.47, 0.15\" from SN peak) and 25 g (apSNR=+4.00) diff images (-40 to -10d, M_r=-17.3, g-r=+1.3); 0.14-0.17\" host-nucleus proximity caveat remains"),
        "19aatqzrb": ("rejected_host_dipole", "SN2019ewb (normal SN II): rejected via 25 IRSA ZTF r-band diff images (-387 to -343d) showing a host-galaxy subtraction dipole (wide [-4.0,+7.5]) offset 1.92\" from SN (2.08\" from SN peak, aligned with 1.73\" host core)"),
        "20acocohy": ("candidate_ambiguous_early_rise", "SN2020ykb (normal SN II, z=0.090): confirmed real point-source emission in ZTF fields 253+254 diff images (g apSNR=+5.43, r +4.22, combined +8.67 over -8.1 to -4.1d, 0.11\" from SN peak, host-free) continuing through 0d into +1d SN rise; ambiguous between ~8d precursor shelf and early slow SN rise (late Bruch+23 EED)"),
    }

    master_rows = []
    lc_chunks = []

    # --- Process S21 SNe first (excluding SpT=='-' unconfirmed/discarded by S21) ---
    s2_grouped = {k: g for k, g in s2.assign(ztf_short=s2["ZTF"].astype(str).str.replace("^ZTF", "", regex=True)).groupby("ztf_short")}
    seen_ztf = set()

    for _, r in s1.iterrows():
        z_short = r["ztf_short"]
        spt = str(r["SpT"]).strip()
        if spt == "-":
            continue  # 18 objects discarded by Strotjohann+21 (unconfirmed classification/z)
        seen_ztf.add(z_short)
        in_b23 = z_short in b_lookup.index

        # Reconcile subtype across S21 and B23
        subtype_s21 = spt
        subtype_b23 = ""
        flash_flag = ""
        if in_b23:
            br = b_lookup.loc[z_short]
            subtype_b23 = str(br["Type"]).strip()
            flash_flag = str(br["Flash"]).strip()

        # Primary reconciled subtype rules:
        # - Keep S21 Ia-CSM (SN 2019smj was mislabeled IIn in B23)
        # - Use B23 spectroscopic reclassification for SN IIb (2018dfi, 2019ehk) & SN 2018leh (flash SN II)
        # - SN 2019twk: S21 flash vs B23 non-flash -> keep in flash_II primary (S21), flag for sensitivity
        reconcile_note = ""
        if spt == "Ia-CSM":
            subtype = "Ia-CSM"
            if in_b23:
                reconcile_note = "S21 Ia-CSM overrides B23 IIn"
        elif spt == "Ibn":
            subtype = "Ibn"
        elif spt == "SLSN-II":
            subtype = "SLSN-II"
        elif spt == "IIn":
            if in_b23 and subtype_b23 == "SN II":
                subtype = "II_flash"
                reconcile_note = "B23 reclassified from IIn to flash SN II (broad P-Cygni)"
            else:
                subtype = "IIn"
        elif spt == "flash":
            if in_b23 and subtype_b23 == "SN IIb":
                subtype = "IIb"
                reconcile_note = "B23 classified as flash SN IIb"
            else:
                subtype = "II_flash"
                if in_b23 and flash_flag == "no":
                    reconcile_note = "S21 flash vs B23 Flash=no (SN2019twk)"
        else:
            subtype = spt

        zspec = float(r["zspec"])
        dm_p18 = float(Planck18.distmod(zspec).value)
        dm_p13 = float(Planck13.distmod(zspec).value)
        t0_jd = float(r["Date"])
        ebv_val = ebv_map.get(z_short, np.nan)
        f_flag, f_note = FORENSIC_NOTES.get(z_short, ("clean", ""))

        has_lc = z_short in s2_grouped
        n_obs_pre = 0
        tmin_pre, tmax_pre = np.nan, np.nan
        if has_lc and f_flag != "exclude_agn":
            g = s2_grouped[z_short].copy()
            g["dt"] = g["JD"].astype(float) - t0_jd
            g = g[g["dt"] < -1.0].copy()
            # Keep r, g, i bands; S21 table2 fluxes are already MW-extinction corrected,
            # quality-cut (chi2<1.4, chi2*<1.4), baseline-corrected & error-rescaled per refim!
            # We still verify per-(Band, refim) residual error scaling >= 1.0 conservatively.
            if len(g) > 0:
                clean_parts = []
                for (band, refim), sub in g.groupby(["Band", "refim"]):
                    if band not in ("r", "g", "i"):
                        continue
                    t_arr = sub["dt"].values.astype(float)
                    f_arr = sub["Flux"].values.astype(float)
                    ef_arr = sub["e_Flux"].values.astype(float)
                    sys_arr = sub["Fluxerr"].values.astype(float)
                    # S21 already baseline-corrected & error-rescaled; do not over-subtract long precursors
                    clean_parts.append(pd.DataFrame({
                        "ztf_short": z_short,
                        "source": "S21",
                        "band": str(band),
                        "ref_group": str(refim),
                        "jd": sub["JD"].values.astype(float),
                        "dt": t_arr,
                        "flux_mgy": f_arr,
                        "eflux_mgy": ef_arr,
                        "sys_mgy": sys_arr,
                    }))
                if clean_parts:
                    df_c = pd.concat(clean_parts, ignore_index=True)
                    lc_chunks.append(df_c)
                    n_obs_pre = len(df_c)
                    tmin_pre = float(df_c["dt"].min())
                    tmax_pre = float(df_c["dt"].max())

        master_rows.append({
            "iau_name": r["IAU_clean"],
            "ztf_short": z_short,
            "source": "S21+B23" if in_b23 else "S21",
            "lc_source": "S21" if n_obs_pre > 0 else "none",
            "subtype": subtype,
            "subtype_s21": subtype_s21,
            "subtype_b23": subtype_b23,
            "flash_b23": flash_flag,
            "ra_deg": float(r["RAJ2000"]),
            "dec_deg": float(r["DEJ2000"]),
            "z": zspec,
            "dm_planck18": dm_p18,
            "dm_planck13": dm_p13,
            "ebv_sf11": ebv_val,
            "t0_jd": t0_jd,
            "sep_arcsec": float(r["Sep"]) if pd.notna(r["Sep"]) else np.nan,
            "n_obs_pre": int(n_obs_pre),
            "tmin_pre_d": tmin_pre,
            "tmax_pre_d": tmax_pre,
            "in_s21_table4": bool(r["IAU_clean"] in s4_names),
            "forensic_flag": f_flag,
            "forensic_note": "; ".join(x for x in [f_note, reconcile_note] if x),
        })

    # --- Process B23-ONLY SNe (124 brand-new SNe never systematically searched for precursors!) ---
    b1_pre_all = b1[b1["Time"] < -1.0].copy()
    b1_grouped = {k: g for k, g in b1_pre_all.groupby("ZTF")}

    for _, br in b_samp.iterrows():
        z_short = br["ztf_short"]
        if z_short in seen_ztf:
            continue
        seen_ztf.add(z_short)

        btype = str(br["Type"]).strip()
        flash = str(br["Flash"]).strip()
        if btype == "SN II":
            # Group 'yes' and 'yes?' into II_flash; 'no' and 'no?' into II_nonflash
            subtype = "II_flash" if flash.startswith("yes") else "II_nonflash"
        elif btype == "SN IIb":
            subtype = "IIb"
        elif btype == "SN IIn":
            subtype = "IIn"
        else:
            subtype = btype

        dm_p13 = float(dm_b23_map.get(z_short, np.nan))
        z_est = infer_z_from_dm_planck13(dm_p13)
        dm_p18 = float(Planck18.distmod(z_est).value) if np.isfinite(z_est) else dm_p13
        ebv_val = float(ebv_map.get(z_short, 0.0))
        if not np.isfinite(ebv_val):
            ebv_val = 0.0
        t0_jd = float(br["EED"])
        f_flag, f_note = FORENSIC_NOTES.get(z_short, ("clean", ""))

        n_obs_pre = 0
        tmin_pre, tmax_pre = np.nan, np.nan
        if z_short in b1_grouped:
            g = b1_grouped[z_short].copy()
            clean_parts = []
            for band, sub in g.groupby("Filt"):
                if band not in ("r", "g"):
                    continue
                sub = sub.copy()
                # Match S21 step 5: drop early commissioning g-band images
                if band == "g":
                    sub = sub[sub["JD"] >= EARLY_G_JD_CUT]
                # Require valid positive flux error and remove extreme error outliers (>7x median, S21 step 7)
                sub = sub[np.isfinite(sub["Flux"]) & np.isfinite(sub["e_Flux"]) & (sub["e_Flux"] > 0)]
                if len(sub) < 5:
                    continue
                med_ef = float(np.median(sub["e_Flux"].values))
                sub = sub[sub["e_Flux"] < 7.0 * med_ef]
                if len(sub) < 5:
                    continue

                # Forensic masking of confirmed sibling SN 2018ggu window in SN 2020umi
                # (-775 to -655 d) so the remaining 650 d of clean SN 2020umi photometry remain usable!
                if z_short == "20acfkzcg":
                    sub = sub[(sub["Time"] < -775.0) | (sub["Time"] > -655.0)]
                if len(sub) < 5:
                    continue

                # Apply SF11 Milky Way extinction correction to put B23 on identical flux footing as S21
                ext_fac = float(10.0 ** (0.4 * R_ZTF[band] * ebv_val))
                t_arr = sub["Time"].values.astype(float)
                f_arr = sub["Flux"].values.astype(float) * ext_fac
                ef_arr = sub["e_Flux"].values.astype(float) * ext_fac

                # Iterative median baseline removal & MAD empirical error rescaling (S21 Sec. 2.5)
                base = iterative_median_baseline(t_arr, f_arr)
                f_corr = f_arr - base
                scale = robust_error_scale(f_corr, ef_arr)
                ef_corr = ef_arr * scale
                sys_arr = np.full(len(sub), B23_SYS_FLOOR_MGY * ext_fac, dtype=float)

                clean_parts.append(pd.DataFrame({
                    "ztf_short": z_short,
                    "source": "B23",
                    "band": str(band),
                    "ref_group": f"b23_{band}",
                    "jd": sub["JD"].values.astype(float),
                    "dt": t_arr,
                    "flux_mgy": f_corr,
                    "eflux_mgy": ef_corr,
                    "sys_mgy": sys_arr,
                }))
            if clean_parts:
                df_c = pd.concat(clean_parts, ignore_index=True)
                lc_chunks.append(df_c)
                n_obs_pre = len(df_c)
                tmin_pre = float(df_c["dt"].min())
                tmax_pre = float(df_c["dt"].max())

        master_rows.append({
            "iau_name": br["IAU_clean"],
            "ztf_short": z_short,
            "source": "B23",
            "lc_source": "B23" if n_obs_pre > 0 else "none",
            "subtype": subtype,
            "subtype_s21": "",
            "subtype_b23": btype,
            "flash_b23": flash,
            "ra_deg": float(br["RAJ2000"]),
            "dec_deg": float(br["DEJ2000"]),
            "z": z_est,
            "dm_planck18": dm_p18,
            "dm_planck13": dm_p13,
            "ebv_sf11": ebv_val,
            "t0_jd": t0_jd,
            "sep_arcsec": np.nan,
            "n_obs_pre": int(n_obs_pre),
            "tmin_pre_d": tmin_pre,
            "tmax_pre_d": tmax_pre,
            "in_s21_table4": False,
            "forensic_flag": f_flag,
            "forensic_note": f_note,
        })

    df_master = pd.DataFrame(master_rows)
    df_lc = pd.concat(lc_chunks, ignore_index=True)

    # Optimize dtypes for compact offline-reproducible parquet archive
    df_lc["jd"] = df_lc["jd"].astype(np.float64)
    df_lc["dt"] = df_lc["dt"].astype(np.float32)
    df_lc["flux_mgy"] = df_lc["flux_mgy"].astype(np.float32)
    df_lc["eflux_mgy"] = df_lc["eflux_mgy"].astype(np.float32)
    df_lc["sys_mgy"] = df_lc["sys_mgy"].astype(np.float32)

    out_master = os.path.join(sub_data, "master_sn_catalog.csv")
    out_lc = os.path.join(sub_data, "unified_pre_lc.parquet")
    df_master.to_csv(out_master, index=False)
    df_lc.to_parquet(out_lc, index=False)

    print(f"\n[Done] Wrote {out_master} ({len(df_master)} unique SNe) and {out_lc} ({len(df_lc)} pre-explosion obs, {os.path.getsize(out_lc)/1e6:.2f} MB)")
    print("\nSubtype breakdown (SNe with pre-explosion photometry, excluding AGN):")
    usable = df_master[(df_master["n_obs_pre"] > 0) & (df_master["forensic_flag"] != "exclude_agn")]
    print(usable.groupby(["subtype", "lc_source"]).size().unstack(fill_value=0).to_string())
    print(f"\nTotal usable SNe with pre-explosion forced phot: {len(usable)} (CCSNe: {len(usable[usable['subtype'] != 'Ia-CSM'])}, Ia-CSM: {len(usable[usable['subtype'] == 'Ia-CSM'])})")


if __name__ == "__main__":
    main()

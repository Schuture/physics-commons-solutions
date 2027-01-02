#!/usr/bin/env python3
"""
extract_petkova.py — Reproducible extraction of Petkova et al. (2019, Cell 176:844-855)
wild-type and maternal-mutant gap-gene profiles into empirical_data_compact.npz.

Data provenance:
  Petkova, M. D., Tkacik, G., Bialek, W., Wieschaus, E. F., & Gregor, T. (2019).
  "Optimal Decoding of Cellular Identities in a Genetic Network."
  Cell 176(4), 844-855.e15 (DOI: 10.1016/j.cell.2019.01.007; PMC6526179).
  Raw MATLAB files (`gap_data_raw_dorsal_*.mat`) mirrored in `petkova_raw/` from
  https://github.com/juliettelavoie/gapgenes_autoencoder/tree/master/DataPetkova/Data/Gap.

Key biological/data-structure requirement (Petkova et al. 2019 STAR Methods):
  Each mutant .mat file contains BOTH wild-type control embryos stained on the same
  slide (`genotype == 1`) AND maternal-mutant embryos (`genotype == 2`), all dorsal
  (`orient == 1`) in late nc14 (~38-49 min; narrow decoding subset 40-44 min).
  This script strictly separates `genotype == 2` (mutant embryos only) from
  `genotype == 1` (wild-type controls) and normalizes each mutant cohort to its
  simultaneous slide-WT [min, max] on [0.10, 0.90] EL following Petkova et al. (2019).

All Nikolic et al. (2024) arrays in `empirical_data_compact.npz` are preserved bit-for-bit.

Usage:
  python3 extract_petkova.py                # uses local petkova_raw/*.mat
  python3 extract_petkova.py --download     # downloads missing .mat files from GitHub first
"""
import argparse
import hashlib
import json
import os
import urllib.request
import numpy as np
import scipy.io

HERE = os.path.dirname(os.path.abspath(__file__))
RAW_DIR = os.path.join(HERE, "petkova_raw")
NPZ_PATH = os.path.join(HERE, "empirical_data_compact.npz")
SUMMARY_PATH = os.path.join(HERE, "petkova_extraction_summary.json")

BASE_URL = (
    "https://raw.githubusercontent.com/juliettelavoie/gapgenes_autoencoder/"
    "master/DataPetkova/Data/Gap/"
)

# (short_key, filename, is_wt_only, genetic_description)
FILES = [
    ("wt", "gap_data_raw_dorsal_wt.mat", True, "Oregon-R wild type"),
    ("etsl", "gap_data_raw_dorsal_wt_etsl.mat", False, "tsl4 (terminal loss)"),
    ("osk", "gap_data_raw_dorsal_wt_osk.mat", False, "osk166 (posterior/Nanos loss)"),
    ("bcdE1", "gap_data_raw_dorsal_wt_bcdE1.mat", False, "bcdE1 (anterior Bcd null)"),
    ("bcd_tsl", "gap_data_raw_dorsal_wt_bcd_tsl.mat", False, "bcdE1 etsl1 (Bcd + terminal null)"),
    ("bcd_osk", "gap_data_raw_dorsal_wt_bcd_osk.mat", False, "bcdE2 osk166 (Bcd + posterior null)"),
    (
        "bcd_only",
        "gap_data_raw_dorsal_wt_bcd_only_germline_clones.mat",
        False,
        "hbFB nosBN tsl4 germline clones (Bcd-only; lacks maternal hb, nos, tsl)",
    ),
    (
        "bcd_nos_tsl",
        "gap_data_raw_dorsal_wt_bcd_nos_tsl.mat",
        False,
        "bcdE1 nosBN etsl1 (triple maternal null control)",
    ),
]

# Gene order matches FlyEx / Manu et al. (2009): [Hb, Kr, Gt, Kni]
GENES = ["Hb", "Kr", "Gt", "Kni"]
XS_58 = np.linspace(0.35, 0.92, 58)
XS_1000 = (np.arange(1000) + 0.5) / 1000.0
XS_NORM = np.linspace(0.10, 0.90, 801)

NIKOLIC_KEYS = [
    "L_bcd", "P_bcd", "xs_bcd",
    "L_gap301", "age_gap301", "sess_gap301", "G301_90", "xs_gap",
    "L_gap609", "age_gap609", "sess_gap609", "G609_90",
]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_raw_files(raw_dir, download=False):
    os.makedirs(raw_dir, exist_ok=True)
    for _, fname, _, _ in FILES:
        fpath = os.path.join(raw_dir, fname)
        if not os.path.exists(fpath):
            if not download:
                raise FileNotFoundError(
                    f"Missing {fpath}. Re-run with --download or place the raw Petkova .mat files in {raw_dir}."
                )
            url = BASE_URL + fname
            print(f"Downloading {url} -> {fpath}")
            urllib.request.urlretrieve(url, fpath)


def extract_cohort(data, target_genotype, age_window=None):
    idx = []
    ages = []
    for i in range(len(data)):
        if int(data[i]["orient"]) != 1:
            continue
        if int(data[i]["genotype"]) != target_genotype:
            continue
        age = float(data[i]["age"])
        if age_window is not None and not (age_window[0] <= age <= age_window[1]):
            continue
        idx.append(i)
        ages.append(age)
    if not idx:
        return 0, np.full((4, 58), np.nan), np.full((4, len(XS_NORM)), np.nan), []

    arr58 = np.empty((4, 58), dtype=np.float64)
    arr_normgrid = np.empty((4, len(XS_NORM)), dtype=np.float64)
    for gi, gn in enumerate(GENES):
        vals58 = np.array(
            [np.interp(XS_58, XS_1000, np.asarray(data[i][gn], dtype=np.float64)) for i in idx]
        )
        vals_n = np.array(
            [np.interp(XS_NORM, XS_1000, np.asarray(data[i][gn], dtype=np.float64)) for i in idx]
        )
        assert not np.any(np.isnan(vals58)), f"Unexpected NaN in [0.35, 0.92] for {gn}"
        arr58[gi] = np.nanmean(vals58, axis=0)
        arr_normgrid[gi] = np.nanmean(vals_n, axis=0)
    return len(idx), arr58, arr_normgrid, ages


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-dir", default=RAW_DIR)
    ap.add_argument("--npz", default=NPZ_PATH)
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()

    ensure_raw_files(args.raw_dir, download=args.download)

    # Load existing Nikolic arrays so they are preserved bit-for-bit
    orig = np.load(args.npz)
    preserved = {}
    for k in NIKOLIC_KEYS:
        if k not in orig:
            raise KeyError(f"Expected Nikolic key {k} missing from {args.npz}")
        preserved[k] = orig[k].copy()
    orig.close()

    pet_arrays = {
        "pet_genes": np.array(GENES),
        "pet_xs": XS_58.astype(np.float64),
    }
    summary = {
        "source": "Petkova et al. (2019), Cell 176(4):844-855 (PMC6526179); raw .mat files from juliettelavoie/gapgenes_autoencoder DataPetkova/Data/Gap",
        "grid_xs": [float(XS_58[0]), float(XS_58[-1]), int(len(XS_58))],
        "genes": GENES,
        "normalization": "Per-slide simultaneous WT (genotype==1) mean min/max on [0.10, 0.90] EL",
        "cohorts": {},
    }

    wt_main_58 = None
    for key, fname, is_wt_only, desc in FILES:
        fpath = os.path.join(args.raw_dir, fname)
        mat = scipy.io.loadmat(fpath, squeeze_me=True)["data"]
        file_sha = sha256_file(fpath)

        # Simultaneous wild-type embryos (genotype == 1)
        n_wt, wt58, wt_ng, ages_wt = extract_cohort(mat, target_genotype=1, age_window=None)
        wmin = wt_ng.min(axis=1, keepdims=True)
        wmax = wt_ng.max(axis=1, keepdims=True)
        wt58_norm = (wt58 - wmin) / (wmax - wmin)

        # Narrow 40-44 min WT window
        n_wt40, wt40_58, wt40_ng, _ = extract_cohort(mat, target_genotype=1, age_window=(40.0, 44.0))
        wmin40 = wt40_ng.min(axis=1, keepdims=True)
        wmax40 = wt40_ng.max(axis=1, keepdims=True)

        if is_wt_only:
            wt_main_58 = wt58.copy()
            pet_arrays["pet_wt"] = wt58.astype(np.float32)
            pet_arrays["pet_wt_norm"] = wt58_norm.astype(np.float32)
            pet_arrays["pet_N_wt"] = np.int32(n_wt)
            pet_arrays["pet_40_44_wt_norm"] = ((wt40_58 - wmin40) / (wmax40 - wmin40)).astype(np.float32)
            pet_arrays["pet_N_40_44_wt"] = np.int32(n_wt40)

            summary["cohorts"][key] = {
                "file": fname,
                "sha256": file_sha,
                "description": desc,
                "N_total_file": int(len(mat)),
                "N_wt": int(n_wt),
                "N_mut": 0,
                "N_wt_40_44": int(n_wt40),
                "age_wt_min_max": [round(min(ages_wt), 2), round(max(ages_wt), 2)],
                "Hb_x035_wt_raw": round(float(wt58[0, 0]), 2),
                "max_wt_raw": [round(float(wt58[g].max()), 2) for g in range(4)],
            }
            print(f"[wt]          N_wt={n_wt:3d} (40-44m: {n_wt40:2d}) | Hb(0.35)={wt58[0,0]:6.1f}")
        else:
            # Mutant embryos ONLY (genotype == 2)
            n_mut, mut58, _, ages_mut = extract_cohort(mat, target_genotype=2, age_window=None)
            assert n_mut > 0, f"No genotype==2 mutant embryos found in {fname}"
            assert n_wt + n_mut == len(mat), f"Unexpected genotype codes in {fname}"
            mut58_norm = (mut58 - wmin) / (wmax - wmin)

            # Narrow 40-44 min mutant window normalized by 40-44 min slide-WT (consistent with wt 40-44 min)
            n_mut40, mut40_58, _, _ = extract_cohort(mat, target_genotype=2, age_window=(40.0, 44.0))
            mut40_norm = (mut40_58 - wmin40) / (wmax40 - wmin40)

            pet_arrays[f"pet_{key}"] = mut58.astype(np.float32)
            pet_arrays[f"pet_{key}_norm"] = mut58_norm.astype(np.float32)
            pet_arrays[f"pet_N_{key}"] = np.int32(n_mut)
            pet_arrays[f"pet_slidewt_{key}"] = wt58.astype(np.float32)
            pet_arrays[f"pet_slidewt_{key}_norm"] = wt58_norm.astype(np.float32)
            pet_arrays[f"pet_N_slidewt_{key}"] = np.int32(n_wt)
            pet_arrays[f"pet_40_44_{key}_norm"] = mut40_norm.astype(np.float32)
            pet_arrays[f"pet_N_40_44_{key}"] = np.int32(n_mut40)
            pet_arrays[f"pet_N_40_44_slidewt_{key}"] = np.int32(n_wt40)

            r_mut_slidewt = [round(float(np.corrcoef(wt58[g], mut58[g])[0, 1]), 4) for g in range(4)]
            r_mut_mainwt = [round(float(np.corrcoef(wt_main_58[g], mut58[g])[0, 1]), 4) for g in range(4)]
            r_slidewt_mainwt = [round(float(np.corrcoef(wt_main_58[g], wt58[g])[0, 1]), 4) for g in range(4)]

            summary["cohorts"][key] = {
                "file": fname,
                "sha256": file_sha,
                "description": desc,
                "N_total_file": int(len(mat)),
                "N_mut": int(n_mut),
                "N_wt_slide": int(n_wt),
                "N_mut_40_44": int(n_mut40),
                "N_wt_slide_40_44": int(n_wt40),
                "age_mut_min_max": [round(min(ages_mut), 2), round(max(ages_mut), 2)],
                "age_wt_slide_min_max": [round(min(ages_wt), 2), round(max(ages_wt), 2)],
                "Hb_x035_mut_raw": round(float(mut58[0, 0]), 2),
                "Hb_x035_slidewt_raw": round(float(wt58[0, 0]), 2),
                "mut_norm_min": [round(float(mut58_norm[g].min()), 3) for g in range(4)],
                "mut_norm_max": [round(float(mut58_norm[g].max()), 3) for g in range(4)],
                "mut_norm_std": [round(float(mut58_norm[g].std()), 3) for g in range(4)],
                "corr_mut_vs_slidewt": r_mut_slidewt,
                "mean_corr_mut_vs_slidewt": round(float(np.mean(r_mut_slidewt)), 4),
                "corr_mut_vs_mainwt": r_mut_mainwt,
                "mean_corr_mut_vs_mainwt": round(float(np.mean(r_mut_mainwt)), 4),
                "mean_corr_slidewt_vs_mainwt": round(float(np.mean(r_slidewt_mainwt)), 4),
            }
            print(
                f"[{key:11s}] N_mut={n_mut:2d}, N_slideWT={n_wt:2d} (40-44m mut={n_mut40:2d}) | "
                f"Hb(0.35) mut={mut58[0,0]:6.1f} vs slideWT={wt58[0,0]:6.1f} | "
                f"mean r(mut,slideWT)={np.mean(r_mut_slidewt):+.3f} | "
                f"mean r(slideWT,mainWT)={np.mean(r_slidewt_mainwt):.3f}"
            )

    # Biological sanity checks verifying genotype==2 separation
    assert summary["cohorts"]["bcdE1"]["Hb_x035_mut_raw"] < 250.0, "bcdE1 anterior Hb must be background!"
    assert summary["cohorts"]["bcdE1"]["mean_corr_mut_vs_slidewt"] < 0.0, "bcdE1 should not correlate positively with WT!"
    assert summary["cohorts"]["osk"]["mut_norm_max"][3] < 0.05, "osk Kni must be abolished!"
    assert summary["cohorts"]["bcd_nos_tsl"]["mut_norm_std"][2] < 0.01, "bcd_nos_tsl Gt must be flat!"
    for key, _, is_wt_only, _ in FILES:
        if not is_wt_only:
            assert summary["cohorts"][key]["mean_corr_slidewt_vs_mainwt"] > 0.98, f"Slide WT mismatch in {key}"

    # Write combined npz (preserving Nikolic arrays bit-for-bit)
    combined = {}
    combined.update(preserved)
    combined.update(pet_arrays)
    np.savez_compressed(args.npz, **combined)

    # Reload and verify bit-for-bit preservation of all Nikolic arrays
    reloaded = np.load(args.npz)
    for k in NIKOLIC_KEYS:
        assert np.array_equal(reloaded[k], preserved[k], equal_nan=True), f"Nikolic array {k} changed!"
    reloaded.close()

    with open(SUMMARY_PATH, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nUpdated {args.npz} (Nikolic arrays preserved bit-for-bit) and wrote {SUMMARY_PATH}.")


if __name__ == "__main__":
    main()

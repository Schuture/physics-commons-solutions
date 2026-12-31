#!/usr/bin/env python3
"""
PC-002789 (Revised after Review Round 1):
  1. Matched stellar-mass scale for the Local Group (MW, M31, and Local Volume dwarfs
     in Pace LVDB v1.1.3) calibrated directly to the color-based ELVES Into & Portinari (2013)
     scale (both luminosity-dependent M*(M_V, type) and constant median M/L_V = 1.321 ETG /
     0.730 LTG at M_V,sun = 4.83 [1.346 / 0.743 at 4.81]), with cross-checks against direct
     ELVES Table 9 MW/M31 entries and SAGA III Eq. 5 color-based masses.
  2. Recomputed Local Group satellite counts, unconditional & conditional posterior predictive
     probabilities across [6.0, 6.75), [6.75, 8.50), and [6.0, 8.50), and 3D-to-2D cylindrical
     interloper rates on the matched stellar-mass scale.
  3. Explicit validation audit of the SAGA DR3 forward selection model against SAGA III
     Table C.5 completeness targets (comparing the original C3/C4-anchored calibration and a
     revised binomial-deviance refit, demonstrating why the SAGA Participation-bin forward
     selection correction remains unvalidated without the unreleased Psat < 0.25 photometric
     catalog). Primary hierarchical Gamma-Poisson inference is therefore anchored on validated
     SAGA DR3 Gold (>= 10^7.5 M_sun, Table C.5 completeness) + complete SAGA-matched ELVES-14
     (10^6.0 - 10^10.5 M_sun), with ELVES-only variants and explicitly labeled unvalidated
     full-SAGA exploratory runs for full transparency.

Reproducible on self-contained public catalogs in ./data/ (SAGA DR3 Tables C1/C3/C4,
ELVES Carlsten+2022 Tables 9/10 + hosts, Pace LVDB v1.1.3 nearby dwarfs).
"""

import io
import json
import os
import time
import warnings
import numpy as np
import pandas as pd
from astropy.io import ascii
from scipy import optimize, stats, special
import emcee

warnings.filterwarnings("ignore", category=RuntimeWarning)
warnings.filterwarnings("ignore", category=FutureWarning)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
OUT_JSON = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_pc002789.json")

# 14 SAGA-matched ELVES hosts (SAGA III Footnote 8; Mao+2024 Sec 5.2)
SAGA14_ELVES = [
    "NGC253", "NGC628", "NGC891", "NGC1023", "NGC1291", "NGC2683", "NGC2903",
    "NGC3115", "NGC4258", "NGC4736", "NGC5055", "NGC5236", "NGC5457", "NGC6744",
]

# Analysis mass bins covering 10^6.0 to 10^10.5 M_sun (plus an extended true-mass buffer down to 5.5 for scatter)
MASS_BINS = [
    (6.000, 6.375),
    (6.375, 6.750),
    (6.750, 7.125),
    (7.125, 7.500),
    (7.500, 8.500),
    (8.500, 10.500),
]
TRUE_BINS = [(5.500, 6.000)] + MASS_BINS  # 7 true-mass bins -> 6 observed-mass bins

# SAGA III Table C.5 spectroscopic completeness targets (Uncorrected / Corrected) and binomial counts
# Exact Table C.5 0.375-dex bin values (Mao+2024, arXiv:2404.14498):
#   [6.375, 6.750) (6.56): SF 0.238/1.306 (9 / 49.5),   Q 0.079/3.071 (3 / 116.3)
#   [6.750, 7.125) (6.94): SF 0.950/1.218 (36 / 46.1),  Q 0.211/4.732 (8 / 179.2)
#   [7.125, 7.500) (7.31): SF 1.241/1.312 (47 / 49.7),  Q 0.686/1.798 (26 / 68.1)
#   [7.500, 8.500) (exact split of 7.69 + 8.06 + 2/3 of 8.44):
#       SF (1.399+1.135+2/3*0.818)/(1.417+1.135+2/3*0.818) = 0.9942 (116 / 116.7)
#       Q  (0.554+0.317+2/3*0.211)/(0.887+0.389+2/3*0.222) = 0.7104 (38.3 / 53.9; 40 confirmed in C3)
#   [8.500, 10.500) (1/3 of 8.44 + 8.81..10.31): SF 1.0000, Q 0.9833
SAGA_C5_TARGETS = [
    {"obs_bin": 1, "bin": "[6.375,6.750)", "sf_obs": 0.238 / 1.306, "sf_k": 9.0,   "sf_N": 1.306 * 101 * 0.375,
                                           "q_obs":  0.079 / 3.071, "q_k":  3.0,   "q_N":  3.071 * 101 * 0.375},
    {"obs_bin": 2, "bin": "[6.750,7.125)", "sf_obs": 0.950 / 1.218, "sf_k": 36.0,  "sf_N": 1.218 * 101 * 0.375,
                                           "q_obs":  0.211 / 4.732, "q_k":  8.0,   "q_N":  4.732 * 101 * 0.375},
    {"obs_bin": 3, "bin": "[7.125,7.500)", "sf_obs": 1.241 / 1.312, "sf_k": 47.0,  "sf_N": 1.312 * 101 * 0.375,
                                           "q_obs":  0.686 / 1.798, "q_k":  26.0,  "q_N":  1.798 * 101 * 0.375},
    {"obs_bin": 4, "bin": "[7.500,8.500)", "sf_obs": (1.399 + 1.135 + (2.0 / 3.0) * 0.818) / (1.417 + 1.135 + (2.0 / 3.0) * 0.818),
                                           "sf_k":   116.0, "sf_N": 116.0 / ((1.399 + 1.135 + (2.0 / 3.0) * 0.818) / (1.417 + 1.135 + (2.0 / 3.0) * 0.818)),
                                           "q_obs":  (0.554 + 0.317 + (2.0 / 3.0) * 0.211) / (0.887 + 0.389 + (2.0 / 3.0) * 0.222),
                                           "q_k":    40.0,  "q_N":  40.0 / ((0.554 + 0.317 + (2.0 / 3.0) * 0.211) / (0.887 + 0.389 + (2.0 / 3.0) * 0.222))},
]
SAGA_C5_GOLD_COMP = {
    "SF_75_85": SAGA_C5_TARGETS[3]["sf_obs"],
    "SF_85_105": 1.0000,
    "Q_75_85": SAGA_C5_TARGETS[3]["q_obs"],
    "Q_85_105": ((1.0 / 3.0) * 0.211 + 0.106 + 0.026 + 0.026 + 0.079 + 0.026)
                / ((1.0 / 3.0) * 0.222 + 0.107 + 0.027 + 0.026 + 0.079 + 0.026),
    "Q_75_85_rel_se": float(
        np.sqrt(SAGA_C5_TARGETS[3]["q_obs"] * (1.0 - SAGA_C5_TARGETS[3]["q_obs"]) / SAGA_C5_TARGETS[3]["q_N"])
        / SAGA_C5_TARGETS[3]["q_obs"]
    ),
}

# Precomputed Gauss-Legendre quadrature grids for fast, exact Schechter & sigmoid integration
_QUAD_XS, _QUAD_WS = np.polynomial.legendre.leggauss(16)
_TBIN_M = np.array([0.5 * (hi - lo) * _QUAD_XS + 0.5 * (hi + lo) for lo, hi in TRUE_BINS])
_TBIN_W = np.array([0.5 * (hi - lo) * _QUAD_WS for lo, hi in TRUE_BINS])
_TBIN_SMF_W0 = _TBIN_W * (10.0 ** (-0.43 * (_TBIN_M - _TBIN_M[:, :1])))
_TBIN_SMF_W0 = _TBIN_SMF_W0 / np.sum(_TBIN_SMF_W0, axis=1, keepdims=True)

# Quenched M31 dEs with trace HI (M_HI/M* < 10^-3, ETG=True in ELVES Table 9)
QUENCHED_TRACE_HI_DES = {"NGC 185", "NGC 205", "NGC 147", "M 32"}
# Transition dwarfs (dTrans) tracked separately in interloper breakdowns
DTRANS_NAMES = {"Phoenix", "LGS 3"}


def read_vizier_tsv(path):
    lines = [l for l in open(path) if not l.startswith("#") and l.strip()]
    header = [h.strip() for h in lines[0].rstrip("\n").split("\t")]
    df = pd.read_csv(io.StringIO("\n".join(lines[3:])), sep="\t", names=header)
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].astype(str).str.strip()
    return df


def load_all_data():
    t1 = ascii.read(os.path.join(DATA_DIR, "saga-dr3-tableC1.txt"), format="mrt").to_pandas()
    t3 = ascii.read(os.path.join(DATA_DIR, "saga-dr3-tableC3.txt"), format="mrt").to_pandas()
    t4 = ascii.read(os.path.join(DATA_DIR, "saga-dr3-tableC4.txt"), format="mrt").to_pandas()
    df3 = t3.merge(
        t1[["HOSTID", "Dist", "DistMod", "log(Mhalo)", "KsMag", "count-MW", "sep-MW", "log(M*)-1s"]],
        on="HOSTID", how="left",
    )
    df4 = t4.merge(
        t1[["HOSTID", "Dist", "DistMod", "log(Mhalo)", "KsMag", "count-MW", "sep-MW", "log(M*)-1s"]],
        on="HOSTID", how="left",
    )
    df3["Mr"] = df3["rmag"] - df3["DistMod"]
    df4["Mr"] = df4["rmag"] - df4["DistMod"]

    eh = pd.read_csv(os.path.join(DATA_DIR, "elves_hosts.csv"))
    e9 = read_vizier_tsv(os.path.join(DATA_DIR, "elves_table9.tsv"))
    e10 = read_vizier_tsv(os.path.join(DATA_DIR, "elves_table10.tsv"))
    for c in ["Rproj", "gmag", "rimag", "gMag", "VMag", "logMs", "e_logMs", "mu0V", "re", "Psat"]:
        e9[c] = pd.to_numeric(e9[c], errors="coerce")
    e9["ETG_bool"] = e9["ETG"].map({"True": True, "False": False})
    e9["Conf_bool"] = e9["Conf"].map({"True": True, "False": False})
    e10["NUVmag_num"] = pd.to_numeric(e10["NUVmag"], errors="coerce")
    e10["FUVmag_num"] = pd.to_numeric(e10["FUVmag"], errors="coerce")
    e10["NUV_det"] = (e10["l_NUVmag"] != ">") & e10["NUVmag_num"].notna()
    e10["FUV_det"] = (e10["l_FUVmag"] != ">") & e10["FUVmag_num"].notna()

    el = e9.merge(eh, on="Host", how="left").merge(
        e10[["Name", "Host", "NUV_det", "FUV_det", "NUVmag_num", "FUVmag_num"]],
        on=["Name", "Host"], how="left",
    )
    el_ext = el[~el["Host"].isin(["MW", "M31", "NGC3621"]) & (el["Rproj"] <= 300.0)].copy()
    col_raw = el_ext["gmag"] - el_ext["rimag"]
    el_ext["gr_est"] = np.where(
        el_ext["Filt"] == "gr", col_raw,
        np.where(el_ext["Filt"] == "gi", (col_raw + 0.032) / 1.53, np.nan),
    )
    # Exponential n=1: <mu>_e = mu_0 + 1.124; V - r = 0.15 + 0.4*(g - r)
    el_ext["sb_r_est"] = el_ext["mu0V"] + 1.124 - (0.15 + 0.4 * el_ext["gr_est"])
    # SAGA Eq. 5 mass evaluated on ELVES external galaxies (for cross-survey mass-scale harmonization check)
    el_ext["rMag_est"] = (el_ext["gMag"] - el_ext["gr_est"]).fillna(
        el_ext["VMag"] - (0.15 + 0.4 * el_ext["gr_est"])
    )
    el_ext["logMs_saga_eq5"] = 1.254 + 1.098 * el_ext["gr_est"] - 0.4 * el_ext["rMag_est"]

    # Harmonized UV quenching flag: SF if FUV detected OR (NUV detected & log sSFR_NUV > -10.5)
    el_ext["log_sfr_nuv"] = 2.591592 - 0.4 * el_ext["NUVmag_num"] + 2.0 * np.log10(el_ext["Dist"])
    el_ext["log_ssfr_nuv"] = el_ext["log_sfr_nuv"] - el_ext["logMs"]
    fuv_b = el_ext["FUV_det"].fillna(False).astype(bool)
    nuv_b = el_ext["NUV_det"].fillna(False).astype(bool)
    el_ext["Q_uv"] = np.where(
        el_ext["NUVmag_num"].isna(), np.nan,
        np.where(fuv_b | (nuv_b & (el_ext["log_ssfr_nuv"] > -10.5)), 0.0, 1.0),
    )

    lv = pd.read_csv(os.path.join(DATA_DIR, "lvdb_nearby_dwarfs.csv"))
    return t1, df3, df4, eh, e9, el_ext, lv


def calibrate_mass_scales(e9, el_ext, lv):
    """
    Calibrate color-based stellar-mass scales directly from the shipped ELVES external
    satellite table (Carlsten et al. 2022, Into & Portinari 2013 CMLR) and SAGA III Eq. 5,
    so the Local Group census and 3D-to-2D projection sit on the exact same stellar-mass
    scale as the fitted external samples (addressing Review Round 1, Points 1 & 2).
    """
    ext_m = e9[~e9["Host"].isin(["MW", "M31", "NGC3621"])].dropna(subset=["VMag", "logMs", "ETG_bool"]).copy()
    ext_m["mlv_483"] = 10.0 ** (ext_m["logMs"] + 0.4 * (ext_m["VMag"] - 4.83))
    ext_m["mlv_481"] = 10.0 ** (ext_m["logMs"] + 0.4 * (ext_m["VMag"] - 4.81))

    etg_sub = ext_m[ext_m["ETG_bool"] == True]
    ltg_sub = ext_m[ext_m["ETG_bool"] == False]
    etg_low = etg_sub[(etg_sub["logMs"] >= 6.0) & (etg_sub["logMs"] < 6.75)]
    ltg_low = ltg_sub[(ltg_sub["logMs"] >= 6.0) & (ltg_sub["logMs"] < 6.75)]

    p_elv_etg = np.polyfit(etg_sub["VMag"].values, etg_sub["logMs"].values, 1)
    p_elv_ltg = np.polyfit(ltg_sub["VMag"].values, ltg_sub["logMs"].values, 1)
    rms_elv_etg = float(np.sqrt(np.mean((etg_sub["logMs"].values - np.polyval(p_elv_etg, etg_sub["VMag"].values)) ** 2)))
    rms_elv_ltg = float(np.sqrt(np.mean((ltg_sub["logMs"].values - np.polyval(p_elv_ltg, ltg_sub["VMag"].values)) ** 2)))

    # Carlsten et al. (2022) exact published MW+M31 linear relation from elves_table9.tsv
    lg_e = e9[e9["Host"].isin(["MW", "M31"])].dropna(subset=["VMag", "logMs", "ETG_bool"])
    p_c22_etg = np.polyfit(lg_e.loc[lg_e["ETG_bool"] == True, "VMag"].values,
                           lg_e.loc[lg_e["ETG_bool"] == True, "logMs"].values, 1)
    p_c22_ltg = np.polyfit(lg_e.loc[lg_e["ETG_bool"] == False, "VMag"].values,
                           lg_e.loc[lg_e["ETG_bool"] == False, "logMs"].values, 1)

    # SAGA III Eq. 5 mass scale evaluated on external ELVES gr satellites
    ext_gr = el_ext[(el_ext["Filt"] == "gr") & el_ext["gr_est"].notna() & el_ext["gMag"].notna() & el_ext["VMag"].notna()].copy()
    ext_gr["rMag_g"] = ext_gr["gMag"] - ext_gr["gr_est"]
    ext_gr["logMs_saga"] = 1.254 + 1.098 * ext_gr["gr_est"] - 0.4 * ext_gr["rMag_g"]
    ext_gr["mlv_saga_483"] = 10.0 ** (ext_gr["logMs_saga"] + 0.4 * (ext_gr["VMag"] - 4.83))
    ext_gr["diff_saga_minus_elves"] = ext_gr["logMs_saga"] - ext_gr["logMs"]

    s_etg = ext_gr[ext_gr["ETG_bool"] == True]
    s_ltg = ext_gr[ext_gr["ETG_bool"] == False]
    p_saga_etg = np.polyfit(s_etg["VMag"].values, s_etg["logMs_saga"].values, 1)
    p_saga_ltg = np.polyfit(s_ltg["VMag"].values, s_ltg["logMs_saga"].values, 1)

    # Verify LVDB's own implied M/L_V (at M_V,sun = 4.83)
    lv_ok = lv.dropna(subset=["M_V", "mass_stellar"])
    lv_mlv = 10.0 ** (lv_ok["mass_stellar"].values + 0.4 * (lv_ok["M_V"].values - 4.83))

    return {
        "lvdb_implied_MLV_483": {
            "n": int(len(lv_mlv)), "mean": float(np.mean(lv_mlv)),
            "median": float(np.median(lv_mlv)), "std": float(np.std(lv_mlv, ddof=1)),
        },
        "elves_ext_MLV": {
            "ETG_n": int(len(etg_sub)),
            "ETG_med_483": float(etg_sub["mlv_483"].median()),
            "ETG_iqr_483": [float(etg_sub["mlv_483"].quantile(0.25)), float(etg_sub["mlv_483"].quantile(0.75))],
            "ETG_med_481": float(etg_sub["mlv_481"].median()),
            "ETG_low60_675_med_483": float(etg_low["mlv_483"].median()),
            "LTG_n": int(len(ltg_sub)),
            "LTG_med_483": float(ltg_sub["mlv_483"].median()),
            "LTG_iqr_483": [float(ltg_sub["mlv_483"].quantile(0.25)), float(ltg_sub["mlv_483"].quantile(0.75))],
            "LTG_med_481": float(ltg_sub["mlv_481"].median()),
            "LTG_low60_675_med_483": float(ltg_low["mlv_483"].median()),
        },
        "elves_ext_linear_logMs_vs_MV": {
            "ETG_slope": float(p_elv_etg[0]), "ETG_intercept": float(p_elv_etg[1]), "ETG_rms": rms_elv_etg,
            "LTG_slope": float(p_elv_ltg[0]), "LTG_intercept": float(p_elv_ltg[1]), "LTG_rms": rms_elv_ltg,
        },
        "elves_c22_lg_table9_linear": {
            "ETG_slope": float(p_c22_etg[0]), "ETG_intercept": float(p_c22_etg[1]),
            "LTG_slope": float(p_c22_ltg[0]), "LTG_intercept": float(p_c22_ltg[1]),
        },
        "saga_eq5_on_elves_gr": {
            "ETG_n": int(len(s_etg)),
            "ETG_med_MLV_483": float(s_etg["mlv_saga_483"].median()),
            "ETG_med_offset_dex": float(s_etg["diff_saga_minus_elves"].median()),
            "ETG_slope": float(p_saga_etg[0]), "ETG_intercept": float(p_saga_etg[1]),
            "LTG_n": int(len(s_ltg)),
            "LTG_med_MLV_483": float(s_ltg["mlv_saga_483"].median()),
            "LTG_med_offset_dex": float(s_ltg["diff_saga_minus_elves"].median()),
            "LTG_slope": float(p_saga_ltg[0]), "LTG_intercept": float(p_saga_ltg[1]),
        },
    }


def add_matched_mass_columns_to_lvdb(lv, mass_cal):
    """Attach matched stellar-mass columns and 3D galactocentric/M31 distances to LVDB."""
    lv = lv.copy()
    ra = np.deg2rad(lv["ra"].values)
    dec = np.deg2rad(lv["dec"].values)
    D = lv["distance"].values
    pos = np.column_stack([D * np.cos(dec) * np.cos(ra), D * np.cos(dec) * np.sin(ra), D * np.sin(dec)])

    ra_gc, dec_gc, D_gc = np.deg2rad(266.4168), np.deg2rad(-29.0078), 8.18
    pos_mw = np.array([D_gc * np.cos(dec_gc) * np.cos(ra_gc), D_gc * np.cos(dec_gc) * np.sin(ra_gc), D_gc * np.sin(dec_gc)])
    ra_m31, dec_m31, D_m31 = np.deg2rad(10.6847), np.deg2rad(41.2687), 776.0
    pos_m31 = np.array([D_m31 * np.cos(dec_m31) * np.cos(ra_m31), D_m31 * np.cos(dec_m31) * np.sin(ra_m31), D_m31 * np.sin(dec_m31)])

    lv["x_h"], lv["y_h"], lv["z_h"] = pos[:, 0], pos[:, 1], pos[:, 2]
    lv["r_mw"] = np.linalg.norm(pos - pos_mw, axis=1)
    lv["r_m31"] = np.linalg.norm(pos - pos_m31, axis=1)

    # Late-type / HI-bearing classification excluding quenched M31 dEs with trace HI (NGC 185, NGC 205)
    lv["is_hi_ltg"] = lv["mass_HI"].notna() & (~lv["name"].isin(QUENCHED_TRACE_HI_DES))
    log_Lv = -0.4 * (lv["M_V"].values - 4.83)

    em = mass_cal["elves_ext_MLV"]
    el = mass_cal["elves_ext_linear_logMs_vs_MV"]
    c2 = mass_cal["elves_c22_lg_table9_linear"]
    sg = mass_cal["saga_eq5_on_elves_gr"]

    # Primary matched scale: ELVES luminosity-dependent M*(M_V, type) (matching Carlsten+2022 Sec VI.1)
    lv["logM_elves_lin"] = np.where(
        lv["is_hi_ltg"],
        el["LTG_intercept"] + el["LTG_slope"] * lv["M_V"].values,
        el["ETG_intercept"] + el["ETG_slope"] * lv["M_V"].values,
    )
    # Constant ELVES median M/L_V (1.321 ETG / 0.730 LTG at M_V,sun = 4.83)
    lv["logM_elves_med"] = log_Lv + np.log10(np.where(lv["is_hi_ltg"], em["LTG_med_483"], em["ETG_med_483"]))
    # Same constant ELVES median M/L_V, but assigning dTrans (Phoenix, LGS 3) the ETG ratio (1.321)
    lv["logM_elves_med_dtransETG"] = log_Lv + np.log10(
        np.where(lv["is_hi_ltg"] & (~lv["name"].isin(DTRANS_NAMES)), em["LTG_med_483"], em["ETG_med_483"])
    )
    # Exact Carlsten+2022 Table 9 MW/M31 linear relation applied to Pace LVDB M_V
    lv["logM_elves_c22lg"] = np.where(
        lv["is_hi_ltg"],
        c2["LTG_intercept"] + c2["LTG_slope"] * lv["M_V"].values,
        c2["ETG_intercept"] + c2["ETG_slope"] * lv["M_V"].values,
    )
    # SAGA III Eq. 5 color-luminosity scale (linear & constant median M/L_V)
    lv["logM_saga_lin"] = np.where(
        lv["is_hi_ltg"],
        sg["LTG_intercept"] + sg["LTG_slope"] * lv["M_V"].values,
        sg["ETG_intercept"] + sg["ETG_slope"] * lv["M_V"].values,
    )
    lv["logM_saga_med"] = log_Lv + np.log10(np.where(lv["is_hi_ltg"], sg["LTG_med_MLV_483"], sg["ETG_med_MLV_483"]))
    # Original unmatched LVDB (M/L_V = 2.0) kept strictly for Round-1 comparison
    lv["logM_lvdb_orig"] = lv["mass_stellar"].values

    return lv, pos_mw, pos_m31


def compute_lg_census_all_scales(lv, e9):
    """Exact MW & M31 satellite inventories across [6.0,6.75), [6.75,8.50), [6.0,8.50) on all scales."""
    scale_cols = [
        "logM_elves_lin", "logM_elves_med", "logM_elves_med_dtransETG",
        "logM_elves_c22lg", "logM_saga_lin", "logM_saga_med", "logM_lvdb_orig",
    ]
    out = {}
    for col in scale_cols:
        out[col] = {}
        for lo, hi, btag in [(6.0, 6.75, "60_675"), (6.75, 8.50, "675_850"), (6.0, 8.50, "60_850")]:
            bdict = {}
            for hname, rcol in [("MW", "r_mw"), ("M31", "r_m31")]:
                s = lv[(lv[rcol] > 1.0) & (lv[rcol] <= 300.0) & (lv[col] >= lo) & (lv[col] < hi)].sort_values(col, ascending=False)
                sb_pass = s["surface_brightness_rhalf"].fillna(24.5).values < 27.5
                sf_flag = s["is_hi_ltg"].values
                bdict[hname] = {
                    "n_all": int(len(s)),
                    "n_sf_all": int(np.sum(sf_flag)),
                    "n_sb": int(np.sum(sb_pass)),
                    "n_sf_sb": int(np.sum(sf_flag & sb_pass)),
                    "members": [
                        {
                            "name": str(r["name"]), "r3d_kpc": round(float(r[rcol]), 1),
                            "M_V": round(float(r["M_V"]), 2), "logMs": round(float(r[col]), 3),
                            "sf": bool(r["is_hi_ltg"]),
                            "sb_rh": None if pd.isna(r["surface_brightness_rhalf"]) else round(float(r["surface_brightness_rhalf"]), 2),
                        }
                        for _, r in s.iterrows()
                    ],
                }
            bdict["LG"] = {
                "n_all": bdict["MW"]["n_all"] + bdict["M31"]["n_all"],
                "n_sf_all": bdict["MW"]["n_sf_all"] + bdict["M31"]["n_sf_all"],
                "n_sb": bdict["MW"]["n_sb"] + bdict["M31"]["n_sb"],
                "n_sf_sb": bdict["MW"]["n_sf_sb"] + bdict["M31"]["n_sf_sb"],
            }
            out[col][btag] = bdict

    # Also log direct ELVES Table 9 MW & M31 rows for verification
    direct_e9 = {}
    for lo, hi, btag in [(6.0, 6.75, "60_675"), (6.75, 8.50, "675_850"), (6.0, 8.50, "60_850")]:
        bdict = {}
        for h in ["MW", "M31"]:
            s = e9[(e9["Host"] == h) & (e9["logMs"] >= lo) & (e9["logMs"] < hi)].sort_values("logMs", ascending=False)
            sb_pass = s["mu0V"].fillna(24.0).values <= 26.5
            sf_flag = (s["ETG_bool"] == False).values
            bdict[h] = {
                "n_all": int(len(s)), "n_sf_all": int(np.sum(sf_flag)),
                "n_sb_mu0_le26p5": int(np.sum(sb_pass)), "n_sf_sb": int(np.sum(sf_flag & sb_pass)),
                "names": s["Name"].tolist(),
            }
        bdict["LG"] = {
            "n_all": bdict["MW"]["n_all"] + bdict["M31"]["n_all"],
            "n_sf_all": bdict["MW"]["n_sf_all"] + bdict["M31"]["n_sf_all"],
            "n_sb_mu0_le26p5": bdict["MW"]["n_sb_mu0_le26p5"] + bdict["M31"]["n_sb_mu0_le26p5"],
            "n_sf_sb": bdict["MW"]["n_sf_sb"] + bdict["M31"]["n_sf_sb"],
        }
        direct_e9[btag] = bdict
    out["elves_table9_direct"] = direct_e9

    # Explicit LGS 3 & Phoenix stellar masses across all scales
    key_dwarfs = {}
    for dname in ["LGS 3", "Phoenix", "Leo I", "Leo II", "Sculptor", "Antlia II",
                  "Andromeda I", "Andromeda II", "Andromeda III", "Andromeda VI",
                  "Andromeda XIX", "Andromeda XXIII", "Lacerta I", "IC 10", "Leo A", "Pegasus dIrr"]:
        r = lv[lv["name"] == dname]
        if len(r) == 1:
            r0 = r.iloc[0]
            key_dwarfs[dname] = {
                "M_V": round(float(r0["M_V"]), 2),
                "r_mw": round(float(r0["r_mw"]), 1),
                "r_m31": round(float(r0["r_m31"]), 1),
                "is_hi_ltg": bool(r0["is_hi_ltg"]),
                "sb_rh": None if pd.isna(r0["surface_brightness_rhalf"]) else round(float(r0["surface_brightness_rhalf"]), 2),
                "logM_lvdb_orig": round(float(r0["logM_lvdb_orig"]), 3),
                "logM_elves_lin": round(float(r0["logM_elves_lin"]), 3),
                "logM_elves_med": round(float(r0["logM_elves_med"]), 3),
                "logM_elves_med_dtransETG": round(float(r0["logM_elves_med_dtransETG"]), 3),
                "logM_elves_c22lg": round(float(r0["logM_elves_c22lg"]), 3),
                "logM_saga_lin": round(float(r0["logM_saga_lin"]), 3),
                "logM_saga_med": round(float(r0["logM_saga_med"]), 3),
            }
    out["key_dwarfs_masses"] = key_dwarfs
    return out


def calibrate_empirical_relations(df3, df4, el_ext, delta_sb_zp=0.0, use_saga_mass=False):
    elv_phot = {}
    mcol = "logMs_saga_eq5" if use_saga_mass else "logMs"
    for etg_v, lbl in [(False, "SF"), (True, "Q")]:
        s = el_ext[
            (el_ext["Conf_bool"] == True) & (el_ext["ETG_bool"] == etg_v)
            & (el_ext[mcol] >= 5.7) & (el_ext[mcol] <= 9.0)
        ].dropna(subset=["gr_est", "sb_r_est", mcol])
        s = s[(s["gr_est"] > -0.2) & (s["gr_est"] < 1.2)]
        x = s[mcol].values - 7.0
        p_gr = np.polyfit(x, s["gr_est"].values, 1)
        p_sb = np.polyfit(x, s["sb_r_est"].values + delta_sb_zp, 1)
        r_gr = s["gr_est"].values - np.polyval(p_gr, x)
        r_sb = (s["sb_r_est"].values + delta_sb_zp) - np.polyval(p_sb, x)
        cov = np.cov(r_gr, r_sb)
        elv_phot[lbl] = {
            "p_gr": p_gr.tolist(), "p_sb": p_sb.tolist(),
            "cov": cov.tolist(), "n_cal": int(len(s)),
        }

    comb = pd.concat([df3[["rmag", "rmag-fiber", "sb", "quenched"]], df4[["rmag", "rmag-fiber", "sb", "quenched"]]], ignore_index=True)
    X = np.column_stack([np.ones(len(comb)), comb["rmag"].values, comb["sb"].values])
    coef, _, _, _ = np.linalg.lstsq(X, comb["rmag-fiber"].values, rcond=None)
    sig_fib = float(np.std(comb["rmag-fiber"].values - X @ coef, ddof=3))
    rfib_rel = {"c0": float(coef[0]), "cr": float(coef[1]), "csb": float(coef[2]), "sigma": sig_fib}

    rfib_sep = {}
    for qv, lbl in [(0, "SF"), (1, "Q")]:
        sub = comb[comb["quenched"] == qv]
        Xs = np.column_stack([np.ones(len(sub)), sub["rmag"].values, sub["sb"].values])
        cs, _, _, _ = np.linalg.lstsq(Xs, sub["rmag-fiber"].values, rcond=None)
        sigs = float(np.std(sub["rmag-fiber"].values - Xs @ cs, ddof=3))
        rfib_sep[lbl] = {"c0": float(cs[0]), "cr": float(cs[1]), "csb": float(cs[2]), "sigma": sigs}

    zfail = {}
    for qv, lbl in [(0, "SF"), (1, "Q")]:
        rf3 = df3.loc[df3["quenched"] == qv, "rmag-fiber"].values
        rf4 = df4.loc[df4["quenched"] == qv, "rmag-fiber"].values
        w4 = df4.loc[df4["quenched"] == qv, "Psat"].values
        def nll(th):
            r50, logk = th
            k = np.exp(logk)
            lp3 = -np.logaddexp(0.0, k * (rf3 - r50))
            l1m4 = -np.logaddexp(0.0, -k * (rf4 - r50))
            return -(np.sum(lp3) + np.sum(w4 * l1m4))
        res = optimize.minimize(nll, [23.1, np.log(5.0)], method="BFGS")
        r50 = float(res.x[0])
        k = float(np.exp(res.x[1]))
        se_r50 = float(np.sqrt(max(1e-8, res.hess_inv[0, 0])))
        zfail[lbl] = {"r50": r50, "k": k, "se_r50": se_r50}

    el19 = el_ext[el_ext["rcover"] >= 300.0]
    rad_cov = {}
    for etg_v, lbl in [(False, "SF"), (True, "Q")]:
        s = el19[el19["ETG_bool"] == etg_v]
        w300 = float(s["Psat"].sum())
        w200 = float(s.loc[s["Rproj"] <= 200.0, "Psat"].sum())
        w150 = float(s.loc[s["Rproj"] <= 150.0, "Psat"].sum())
        rad_cov[lbl] = {"150": w150 / w300, "200": w200 / w300, "300": 1.0}

    return elv_phot, rfib_rel, rfib_sep, zfail, rad_cov


def simulate_saga_selection_bank(
    dms, elv_phot, rfib_rel, n_mc=200000, alpha_smf=-1.43,
    sigma_logm=0.20, seed=42, nonparametric_el=None, delta_sb_zp=0.0, d_scale=1.0,
    rfib_sep=None
):
    rng = np.random.default_rng(seed)
    a_slope = (alpha_smf + 1.0) * np.log(10.0)
    dm_eff = dms + 5.0 * np.log10(max(d_scale, 1e-6))

    bank = {}
    for tb_idx, (lo, hi) in enumerate(TRUE_BINS):
        bank[tb_idx] = {}
        u = rng.random(n_mc)
        if abs(a_slope) > 1e-6:
            m_true = np.log(np.exp(a_slope * lo) + u * (np.exp(a_slope * hi) - np.exp(a_slope * lo))) / a_slope
        else:
            m_true = lo + u * (hi - lo)
        host_idx = rng.integers(0, len(dms), size=n_mc)
        dm = dm_eff[host_idx]

        for lbl in ["SF", "Q"]:
            if nonparametric_el is None:
                p_gr = np.array(elv_phot[lbl]["p_gr"])
                p_sb = np.array(elv_phot[lbl]["p_sb"])
                cov = np.array(elv_phot[lbl]["cov"])
                eps = rng.multivariate_normal([0.0, 0.0], cov, size=n_mc)
                gr = np.polyval(p_gr, m_true - 7.0) + eps[:, 0]
                sb = np.polyval(p_sb, m_true - 7.0) + eps[:, 1]
            else:
                etg_flag = (lbl == "Q")
                pool = nonparametric_el[
                    (nonparametric_el["Conf_bool"] == True) & (nonparametric_el["ETG_bool"] == etg_flag)
                ].dropna(subset=["gr_est", "sb_r_est"])
                pool = pool[(pool["gr_est"] > -0.2) & (pool["gr_est"] < 1.2)]
                sub_p = pool[(pool["logMs"] >= max(5.6, lo - 0.25)) & (pool["logMs"] <= min(10.5, hi + 0.25))]
                if len(sub_p) < 8:
                    sub_p = pool
                idx_boot = rng.integers(0, len(sub_p), size=n_mc)
                gr = sub_p["gr_est"].values[idx_boot] + rng.normal(0, 0.02, size=n_mc)
                sb = sub_p["sb_r_est"].values[idx_boot] + delta_sb_zp + rng.normal(0, 0.05, size=n_mc)

            if sigma_logm > 0:
                sig_half = sigma_logm / np.sqrt(2.0)
                dm_lum = rng.normal(0.0, sig_half, size=n_mc)
                dm_col = rng.normal(0.0, sig_half, size=n_mc)
            else:
                dm_lum = np.zeros(n_mc)
                dm_col = np.zeros(n_mc)
            m_obs = m_true + dm_lum + dm_col
            Mr_true = 2.5 * (1.254 + 1.098 * gr - m_true)
            Mr = Mr_true - 2.5 * dm_lum
            ro = dm + Mr
            rr = rfib_sep[lbl] if rfib_sep is not None else rfib_rel
            rfib = (
                rr["c0"] + rr["cr"] * ro + rr["csb"] * sb
                + rng.normal(0.0, rr["sigma"], size=n_mc)
            )
            sig_gr = np.clip(0.02 * 10.0 ** (0.25 * (ro - 19.0)), 0.01, 0.15)
            sig_sb = np.clip(0.05 * 10.0 ** (0.25 * (ro - 19.0)), 0.02, 0.25)
            pass_3a = (sb + sig_sb - 0.7 * (ro - 14.0)) > 18.5
            pass_3b = (gr - sig_gr + 0.06 * (ro - 14.0)) < 0.9
            pass_mr = Mr <= -12.3
            p_cat = (1.0 / (1.0 + np.exp(np.clip(8.0 * (ro - 20.75), -50.0, 50.0)))) * (sb <= 27.5).astype(float)
            obs_bin = np.full(n_mc, -1, dtype=np.int8)
            for ob_i, (olo, ohi) in enumerate(MASS_BINS):
                obs_bin[(m_obs >= olo) & (m_obs < ohi)] = ob_i

            bank[tb_idx][lbl] = {
                "m_true": m_true, "m_obs": m_obs, "obs_bin": obs_bin, "host_idx": host_idx,
                "ro": ro, "Mr": Mr, "gr": gr, "sb": sb, "rfib": rfib,
                "pass_3a": pass_3a, "pass_3b": pass_3b, "pass_mr": pass_mr, "p_cat": p_cat,
            }
    return bank


def calibrate_and_audit_saga_selection(bank, zfail, df3, alpha_smf=-1.43):
    """
    Calibrate AND audit SAGA DR3 forward selection against SAGA III Table C.5 (Point 3):
      - 'original_c3c4_anchored': the Round-1 unweighted MSE + C3/C4-anchored zfail calibration
        (retained to document exact failure at [6.750, 7.125) Q: 0.152 vs 0.045 +/- 0.015).
      - 'revised_binom_deviance': proper binomial-deviance fit to Table C.5 freeing r50_sf,
        r50_q, k_t, f_sec, and adding a faint single-slit floor p_slit.
    Both are explicitly audited against Table C.5 binomial z-scores, relative errors vs the
    0.15 nuisance scale, and Table C3 observed photometry, establishing why the SAGA-side
    Participation selection correction must be labeled UNVALIDATED / exploratory.
    """
    tb_rel_w = np.array([
        (10.0 ** ((alpha_smf + 1.0) * hi) - 10.0 ** ((alpha_smf + 1.0) * lo)) / ((alpha_smf + 1.0) * np.log(10))
        for lo, hi in TRUE_BINS
    ])
    tb_rel_w /= tb_rel_w[3]

    ro_edges = np.linspace(14.0, 21.5, 61)
    rf_edges = np.linspace(17.5, 28.0, 71)
    ro_c = 0.5 * (ro_edges[:-1] + ro_edges[1:])
    rf_c = 0.5 * (rf_edges[:-1] + rf_edges[1:])
    pre_in = {}
    for item in SAGA_C5_TARGETS:
        ob_idx = item["obs_bin"]
        pre_in[ob_idx] = {}
        for lbl in ["SF", "Q"]:
            H_prim = np.zeros((60, 70))
            H_sec  = np.zeros((60, 70))
            H_p3b  = np.zeros((60, 70))
            H_f3b  = np.zeros((60, 70))
            w_cat_sum = 0.0
            for tb_idx in range(len(TRUE_BINS)):
                d = bank[tb_idx][lbl]
                m = (d["obs_bin"] == ob_idx) & (d["p_cat"] > 1e-4)
                if not np.any(m):
                    continue
                w = d["p_cat"][m] * tb_rel_w[tb_idx] / len(d["ro"])
                w_cat_sum += float(np.sum(w))
                ro = d["ro"][m]; rf = d["rfib"][m]
                pbox = (d["pass_3a"] & d["pass_3b"])[m]
                p3b = d["pass_3b"][m]
                if np.any(pbox):
                    H_prim += np.histogram2d(ro[pbox], rf[pbox], bins=[ro_edges, rf_edges], weights=w[pbox])[0]
                if np.any(~pbox):
                    H_sec  += np.histogram2d(ro[~pbox], rf[~pbox], bins=[ro_edges, rf_edges], weights=w[~pbox])[0]
                if np.any(p3b):
                    H_p3b  += np.histogram2d(ro[p3b], rf[p3b], bins=[ro_edges, rf_edges], weights=w[p3b])[0]
                if np.any(~p3b):
                    H_f3b  += np.histogram2d(ro[~p3b], rf[~p3b], bins=[ro_edges, rf_edges], weights=w[~p3b])[0]
            norm = max(1e-12, w_cat_sum)
            pre_in[ob_idx][lbl] = (H_prim / norm, H_sec / norm, H_p3b / norm, H_f3b / norm)

    def eval_p_spec(d, lbl, pars):
        in_box = (d["pass_3a"] & d["pass_3b"]) if pars.get("use_3a", True) else d["pass_3b"]
        p_ro = 1.0 / (1.0 + np.exp(np.clip(pars["k_t"] * (d["ro"] - pars["r50_t"]), -50.0, 50.0)))
        p_box = np.where(in_box, 1.0, pars["f_sec"])
        p_slit = pars.get("p_slit", 0.0)
        p_t = np.clip(p_slit + (pars["p_prim"] - p_slit) * p_ro * p_box, 0.0, 1.0)
        r50_f = pars["r50_sf"] if lbl == "SF" else pars["r50_q"]
        k_f = pars["k_sf"] if lbl == "SF" else pars["k_q"]
        p_zf = 1.0 / (1.0 + np.exp(np.clip(k_f * (d["rfib"] - r50_f), -50.0, 50.0)))
        return p_t * p_zf

    # 1. Original Round-1 C3/C4-anchored calibration (exact reproduction for audit)
    def fit_original():
        def loss(th):
            logit_pp, r50_t, log_kt, logit_fsec, r50_sf, r50_q = th
            pp = 0.88 + 0.11 / (1.0 + np.exp(-np.clip(logit_pp, -30, 30)))
            kt = 1.0 + 3.0 / (1.0 + np.exp(-np.clip(log_kt, -30, 30)))
            fsec = 0.03 + 0.45 / (1.0 + np.exp(-np.clip(logit_fsec, -30, 30)))
            if not (19.0 < r50_t < 20.8):
                return 1e6
            p_r_grid = pp / (1.0 + np.exp(np.clip(kt * (ro_c - r50_t), -50.0, 50.0)))
            err = 0.0
            for item in SAGA_C5_TARGETS:
                ob_idx = item["obs_bin"]
                for lbl, obs, r50_f, k_f in [
                    ("SF", item["sf_obs"], r50_sf, zfail["SF"]["k"]),
                    ("Q",  item["q_obs"],  r50_q,  zfail["Q"]["k"]),
                ]:
                    Hp, Hs, _, _ = pre_in[ob_idx][lbl]
                    p_zf_grid = 1.0 / (1.0 + np.exp(np.clip(k_f * (rf_c - r50_f), -50.0, 50.0)))
                    pred = float(np.sum((p_r_grid[:, None] * (Hp + fsec * Hs)) * p_zf_grid[None, :]))
                    err += (pred - obs) ** 2
            err += 0.02 * ((r50_sf - zfail["SF"]["r50"]) / zfail["SF"]["se_r50"]) ** 2
            err += 0.02 * ((r50_q - zfail["Q"]["r50"]) / zfail["Q"]["se_r50"]) ** 2
            err += 0.01 * ((pp - 0.96) / 0.03) ** 2
            return err

        res = optimize.minimize(
            loss, [1.0, 19.95, 0.5, -1.5, zfail["SF"]["r50"], zfail["Q"]["r50"]],
            method="Nelder-Mead", options={"maxiter": 6000},
        )
        logit_pp, r50_t, log_kt, logit_fsec, r50_sf, r50_q = res.x
        return {
            "p_prim": float(0.88 + 0.11 / (1.0 + np.exp(-np.clip(logit_pp, -30, 30)))),
            "r50_t": float(r50_t),
            "k_t": float(1.0 + 3.0 / (1.0 + np.exp(-np.clip(log_kt, -30, 30)))),
            "f_sec": float(0.03 + 0.45 / (1.0 + np.exp(-np.clip(logit_fsec, -30, 30)))),
            "p_slit": 0.0, "use_3a": True,
            "r50_sf": float(r50_sf), "k_sf": float(zfail["SF"]["k"]),
            "r50_q": float(r50_q),   "k_q": float(zfail["Q"]["k"]),
        }

    # 2. Revised binomial-deviance fit to SAGA III Table C.5 (freeing r50_sf, r50_q, k_t, f_sec, p_slit)
    def fit_revised_binom():
        def binom_dev(th):
            r50_t, kt, p_slit, fsec, r50_sf, r50_q = th
            p_ro = 1.0 / (1.0 + np.exp(np.clip(kt * (ro_c - r50_t), -50.0, 50.0)))
            dev = 0.0
            for item in SAGA_C5_TARGETS:
                ob_idx = item["obs_bin"]
                for lbl, k_c, N_c, r50_f, k_f in [
                    ("SF", item["sf_k"], item["sf_N"], r50_sf, zfail["SF"]["k"]),
                    ("Q",  item["q_k"],  item["q_N"],  r50_q,  zfail["Q"]["k"]),
                ]:
                    _, _, Hp3b, Hf3b = pre_in[ob_idx][lbl]
                    p_t_in  = np.clip(p_slit + (0.995 - p_slit) * p_ro, 0.0, 1.0)
                    p_t_out = np.clip(p_slit + (0.995 - p_slit) * p_ro * fsec, 0.0, 1.0)
                    p_zf = 1.0 / (1.0 + np.exp(np.clip(k_f * (rf_c - r50_f), -50.0, 50.0)))
                    pred = float(np.sum((p_t_in[:, None] * Hp3b + p_t_out[:, None] * Hf3b) * p_zf[None, :]))
                    pred = np.clip(pred, 1e-6, 1.0 - 1e-6)
                    phat = np.clip(k_c / N_c, 1e-6, 1.0 - 1e-6)
                    dev += 2.0 * (k_c * np.log(phat / pred) + (N_c - k_c) * np.log((1.0 - phat) / (1.0 - pred)))
            return dev

        res = optimize.minimize(
            binom_dev, [19.75, 4.0, 0.05, 0.30, 23.3, 22.5],
            method="L-BFGS-B",
            bounds=[(19.0, 20.5), (1.0, 8.0), (0.0, 0.25), (0.02, 0.80), (22.5, 24.0), (21.5, 23.2)],
        )
        r50_t, kt, p_slit, fsec, r50_sf, r50_q = res.x
        return {
            "p_prim": 0.995, "r50_t": float(r50_t), "k_t": float(kt),
            "f_sec": float(fsec), "p_slit": float(p_slit), "use_3a": False,
            "r50_sf": float(r50_sf), "k_sf": float(zfail["SF"]["k"]),
            "r50_q": float(r50_q),   "k_q": float(zfail["Q"]["k"]),
            "binom_deviance_G2": float(res.fun),
        }

    pars_orig = fit_original()
    pars_rev  = fit_revised_binom()

    def build_transfer_and_audit(pars):
        T = {"SF": np.zeros((101, 6, 7)), "Q": np.zeros((101, 6, 7))}
        rows = []
        edd_num = {"SF": np.zeros(2), "Q": np.zeros(2)}
        edd_den = {"SF": np.zeros(2), "Q": np.zeros(2)}
        phot_pool = {lbl: {"ro": [], "Mr": [], "gr": [], "sb": [], "rfib": [], "w": []} for lbl in ["SF", "Q"]}

        for tb_idx in range(len(TRUE_BINS)):
            for lbl in ["SF", "Q"]:
                d = bank[tb_idx][lbl]
                p_det = d["p_cat"] * eval_p_spec(d, lbl, pars)
                counts_h = np.bincount(d["host_idx"], minlength=101).astype(float)
                ob = d["obs_bin"]
                for ob_i in range(6):
                    m_ob = ob == ob_i
                    if np.any(m_ob):
                        sums_h = np.bincount(d["host_idx"][m_ob], weights=p_det[m_ob], minlength=101)
                        T[lbl][:, ob_i, tb_idx] = sums_h / np.maximum(1.0, counts_h)
                        if ob_i in (0, 1):
                            wc = float(np.sum(p_det[m_ob])) / len(d["ro"]) * tb_rel_w[tb_idx]
                            edd_den[lbl][ob_i] += wc
                            if tb_idx >= 3:
                                edd_num[lbl][ob_i] += wc
                            sel_idx = np.where(m_ob)[0][::5]
                            if len(sel_idx) > 0:
                                phot_pool[lbl]["ro"].append(d["ro"][sel_idx])
                                phot_pool[lbl]["Mr"].append(d["Mr"][sel_idx])
                                phot_pool[lbl]["gr"].append(d["gr"][sel_idx])
                                phot_pool[lbl]["sb"].append(d["sb"][sel_idx])
                                phot_pool[lbl]["rfib"].append(d["rfib"][sel_idx])
                                phot_pool[lbl]["w"].append(p_det[sel_idx] * tb_rel_w[tb_idx] / len(d["ro"]))

        p_ro_grid = 1.0 / (1.0 + np.exp(np.clip(pars["k_t"] * (ro_c - pars["r50_t"]), -50.0, 50.0)))
        p_slit = pars.get("p_slit", 0.0)
        p_t_in  = np.clip(p_slit + (pars["p_prim"] - p_slit) * p_ro_grid, 0.0, 1.0)
        p_t_out = np.clip(p_slit + (pars["p_prim"] - p_slit) * p_ro_grid * pars["f_sec"], 0.0, 1.0)
        c5_by_bin = {it["obs_bin"]: it for it in SAGA_C5_TARGETS}

        chi2_total = 0.0
        g2_total = 0.0
        for ob_i, (lo, hi) in enumerate(MASS_BINS):
            tb_i = ob_i + 1
            entry = {"bin": f"[{lo:.3f},{hi:.3f})"}
            for lbl in ["SF", "Q"]:
                d = bank[tb_i][lbl]
                in_box = (d["pass_3a"] & d["pass_3b"]) if pars.get("use_3a", True) else d["pass_3b"]
                p_det = d["p_cat"] * eval_p_spec(d, lbl, pars)
                entry[f"S_phot_{lbl}"] = float(np.mean(d["p_cat"]))
                entry[f"S_prim_box_{lbl}"] = float(np.mean(d["p_cat"] * in_box))
                entry[f"S_tot_truebin_{lbl}"] = float(np.mean(p_det))
                eff_obs = float(np.mean(T[lbl][:, ob_i, :] @ tb_rel_w) / tb_rel_w[tb_i])
                entry[f"S_eff_obsbin_{lbl}"] = eff_obs
                if ob_i in pre_in:
                    Hp, Hs, Hp3b, Hf3b = pre_in[ob_i][lbl]
                    H_in, H_out = (Hp, Hs) if pars.get("use_3a", True) else (Hp3b, Hf3b)
                    r50_f = pars["r50_sf"] if lbl == "SF" else pars["r50_q"]
                    k_f = pars["k_sf"] if lbl == "SF" else pars["k_q"]
                    p_zfc = 1.0 / (1.0 + np.exp(np.clip(k_f * (rf_c - r50_f), -50.0, 50.0)))
                    pred_c5 = float(np.sum((p_t_in[:, None] * H_in + p_t_out[:, None] * H_out) * p_zfc[None, :]))
                    entry[f"S_spec_given_cat_{lbl}"] = pred_c5
                    it = c5_by_bin[ob_i]
                    obs_c5 = it["sf_obs"] if lbl == "SF" else it["q_obs"]
                    k_c = it["sf_k"] if lbl == "SF" else it["q_k"]
                    N_c = it["sf_N"] if lbl == "SF" else it["q_N"]
                    se_c5 = float(np.sqrt(obs_c5 * (1.0 - obs_c5) / N_c))
                    entry[f"C5_obs_{lbl}"] = float(obs_c5)
                    entry[f"C5_se_{lbl}"] = se_c5
                    entry[f"C5_zscore_{lbl}"] = float((pred_c5 - obs_c5) / max(1e-6, se_c5))
                    entry[f"C5_log_ratio_{lbl}"] = float(np.log(max(1e-6, pred_c5) / obs_c5))
                    chi2_total += ((pred_c5 - obs_c5) / max(1e-6, se_c5)) ** 2
                    p_cl = np.clip(pred_c5, 1e-6, 1.0 - 1e-6)
                    phat = np.clip(k_c / N_c, 1e-6, 1.0 - 1e-6)
                    g2_total += 2.0 * (k_c * np.log(phat / p_cl) + (N_c - k_c) * np.log((1.0 - phat) / (1.0 - p_cl)))
            entry["odds_ratio_truebin"] = float(entry["S_tot_truebin_SF"] / max(1e-8, entry["S_tot_truebin_Q"]))
            entry["odds_ratio_obsbin"]  = float(entry["S_eff_obsbin_SF"]  / max(1e-8, entry["S_eff_obsbin_Q"]))
            rows.append(entry)

        # Combined [6.0, 6.75) effective completeness
        w0 = 10.0 ** (0.43 * 0.375)
        s_sf_part = (w0 * rows[0]["S_eff_obsbin_SF"] + rows[1]["S_eff_obsbin_SF"]) / (w0 + 1.0)
        s_q_part  = (w0 * rows[0]["S_eff_obsbin_Q"]  + rows[1]["S_eff_obsbin_Q"])  / (w0 + 1.0)
        part_summary = {
            "S_eff_SF_60_675": float(s_sf_part),
            "S_eff_Q_60_675": float(s_q_part),
            "odds_ratio_60_675": float(s_sf_part / max(1e-8, s_q_part)),
            "C5_chi2_8bins": float(chi2_total),
            "C5_binom_deviance_G2_8bins": float(g2_total),
            "C5_dof": 2,
            "C5_binom_deviance_p_dof2": float(stats.chi2.sf(g2_total, 2)),
        }

        val_phot = {}
        for lbl, qv in [("SF", 0), ("Q", 1)]:
            ro_a = np.concatenate(phot_pool[lbl]["ro"]); Mr_a = np.concatenate(phot_pool[lbl]["Mr"])
            gr_a = np.concatenate(phot_pool[lbl]["gr"]); sb_a = np.concatenate(phot_pool[lbl]["sb"])
            rf_a = np.concatenate(phot_pool[lbl]["rfib"]); w_a = np.concatenate(phot_pool[lbl]["w"])
            w_a /= max(1e-12, w_a.sum())
            def wmed(x, w):
                ii = np.argsort(x); cs = np.cumsum(w[ii])
                return float(x[ii[min(len(x) - 1, np.searchsorted(cs, 0.5))]])
            act = df3[(df3["log(M*)"] >= 6.0) & (df3["log(M*)"] < 6.75) & (df3["quenched"] == qv)]
            val_phot[lbl] = {
                "pred_med_ro": wmed(ro_a, w_a), "obs_med_ro": float(act["rmag"].median()),
                "pred_med_gr": wmed(gr_a, w_a), "obs_med_gr": float(act["gr"].median()),
                "pred_med_sb": wmed(sb_a, w_a), "obs_med_sb": float(act["sb"].median()),
                "pred_med_rfib": wmed(rf_a, w_a), "obs_med_rfib": float(act["rmag-fiber"].median()),
                "n_obs": int(len(act)),
                "eddington_frac_from_ge675_total": float(np.sum(edd_num[lbl]) / max(1e-12, np.sum(edd_den[lbl]))),
            }
        return rows, T, val_phot, part_summary

    rows_orig, T_orig, val_orig, sum_orig = build_transfer_and_audit(pars_orig)
    rows_rev,  T_rev,  val_rev,  sum_rev  = build_transfer_and_audit(pars_rev)
    return (pars_orig, rows_orig, T_orig, val_orig, sum_orig), (pars_rev, rows_rev, T_rev, val_rev, sum_rev)


def compute_empirical_saga_vs_elves_completeness(df3, eh, el_ext, rad_cov):
    """Model-independent ratio of SAGA C3 confirmed counts to ELVES-14 / ELVES-28 SMF per bin."""
    all28 = eh[~eh["Host"].isin(["MW", "M31", "NGC3621"]) & (eh["rcover"] > 0)]["Host"].tolist()
    def eff_h(hosts, lbl):
        tot = 0.0
        for _, r in eh[eh["Host"].isin(hosts)].iterrows():
            k = "150" if r["rcover"] <= 160 else ("200" if r["rcover"] <= 240 else "300")
            tot += rad_cov[lbl][k]
        return tot
    rows = []
    for lo, hi in MASS_BINS:
        dw = hi - lo
        row = {"bin": f"[{lo:.3f},{hi:.3f})"}
        for qv, etg, lbl in [(0, False, "SF"), (1, True, "Q")]:
            n_c3 = int(len(df3[(df3["log(M*)"] >= lo) & (df3["log(M*)"] < hi) & (df3["quenched"] == qv)]))
            phi_c3 = n_c3 / (101.0 * dw)
            w14 = float(el_ext[(el_ext["Host"].isin(SAGA14_ELVES)) & (el_ext["logMs"] >= lo) & (el_ext["logMs"] < hi) & (el_ext["ETG_bool"] == etg)]["Psat"].sum())
            w28 = float(el_ext[(el_ext["Host"].isin(all28)) & (el_ext["logMs"] >= lo) & (el_ext["logMs"] < hi) & (el_ext["ETG_bool"] == etg)]["Psat"].sum())
            phi_e14 = w14 / (eff_h(SAGA14_ELVES, lbl) * dw)
            phi_e28 = w28 / (eff_h(all28, lbl) * dw)
            row[f"C3_N_{lbl}"] = n_c3
            row[f"phi_C3_{lbl}"] = round(phi_c3, 4)
            row[f"phi_E14_{lbl}"] = round(phi_e14, 4)
            row[f"phi_E28_{lbl}"] = round(phi_e28, 4)
            row[f"emp_comp_E14_{lbl}"] = round(phi_c3 / phi_e14, 4) if phi_e14 > 0 else None
            row[f"emp_comp_E28_{lbl}"] = round(phi_c3 / phi_e28, 4) if phi_e28 > 0 else None
        rows.append(row)
    return rows


def build_host_count_matrices(t1, df3, eh, el_ext, rad_cov, elves_hosts_subset, use_uv=False, mass_col="logMs"):
    n_saga = len(t1)
    hid_to_i = {h: i for i, h in enumerate(t1["HOSTID"].values)}
    saga_sf = np.zeros((n_saga, 6), dtype=float)
    saga_q  = np.zeros((n_saga, 6), dtype=float)
    for _, r in df3.iterrows():
        i = hid_to_i[r["HOSTID"]]
        m = r["log(M*)"]
        for b_idx, (lo, hi) in enumerate(MASS_BINS):
            if lo <= m < hi:
                if r["quenched"] == 0:
                    saga_sf[i, b_idx] += 1.0
                else:
                    saga_q[i, b_idx] += 1.0
                break

    eh_sub = eh[eh["Host"].isin(elves_hosts_subset)].reset_index(drop=True)
    n_elv = len(eh_sub)
    elv_sf = np.zeros((n_elv, 6), dtype=float)
    elv_q  = np.zeros((n_elv, 6), dtype=float)
    elv_cov_sf = np.zeros(n_elv, dtype=float)
    elv_cov_q  = np.zeros(n_elv, dtype=float)
    for i, r in eh_sub.iterrows():
        h = r["Host"]
        rc = int(min(300, round(r["rcover"])))
        rc_key = "150" if rc <= 160 else ("200" if rc <= 240 else "300")
        elv_cov_sf[i] = rad_cov["SF"][rc_key]
        elv_cov_q[i]  = rad_cov["Q"][rc_key]
        s = el_ext[(el_ext["Host"] == h) & (el_ext["Rproj"] <= 300.0) & el_ext["ETG_bool"].notna()]
        for _, sat in s.iterrows():
            m = sat[mass_col]
            if not np.isfinite(m):
                continue
            w = float(sat["Psat"]) if np.isfinite(sat["Psat"]) else 0.0
            if use_uv and np.isfinite(sat["Q_uv"]):
                is_q = (sat["Q_uv"] > 0.5)
            else:
                is_q = bool(sat["ETG_bool"])
            for b_idx, (lo, hi) in enumerate(MASS_BINS):
                if lo <= m < hi:
                    if is_q:
                        elv_q[i, b_idx] += w
                    else:
                        elv_sf[i, b_idx] += w
                    break
    return saga_sf, saga_q, elv_sf, elv_q, elv_cov_sf, elv_cov_q


def smf_truebin_integrals(log_phi75, alpha, log_mc):
    phi75 = 10.0 ** log_phi75
    dndm = phi75 * (10.0 ** ((alpha + 1.0) * (_TBIN_M - 7.5))) * np.exp(-(10.0 ** (_TBIN_M - log_mc)))
    return np.sum(_TBIN_W * dndm, axis=1)


def host_gamma_poisson_ll(k_mat, gammaln_kp1, mu_mat, disp_r):
    mu_mat = np.maximum(mu_mat, 1e-12)
    if disp_r > 1e5:
        return float(np.sum(k_mat * np.log(mu_mat) - mu_mat - gammaln_kp1))
    r = disp_r
    K_h = np.sum(k_mat, axis=1)
    M_h = np.sum(mu_mat, axis=1)
    ll_h = (
        special.gammaln(K_h + r) - special.gammaln(r)
        + r * np.log(r) - (K_h + r) * np.log(r + M_h)
        + np.sum(k_mat * np.log(mu_mat) - gammaln_kp1, axis=1)
    )
    return float(np.sum(ll_h))


def run_hierarchical_mcmc(
    saga_sf, saga_q, T_sf, T_q,
    elv_sf, elv_q, elv_cov_sf, elv_cov_q,
    mode="saga_gold_elves", model="sigmoid", disp_mode="shared_host",
    n_walkers=32, n_steps=4000, burn_frac=0.35,
    seed=101, sel_sys_sigma=0.50, gold_q_sigma=None
):
    """
    Deterministic, converged hierarchical Bayesian DE-MCMC via emcee.
    Modes:
      - 'saga_gold_elves': VALIDATED primary mode. Uses SAGA Gold (>=10^7.5 M_sun, bins 4 & 5)
        with published SAGA III Table C.5 Gold completeness (99.4% SF, 71.0% +/- 6.0% Q in
        [7.5, 8.5); 100% SF, 98.3% Q in [8.5, 10.5)) + complete ELVES across [6.0, 10.5].
      - 'elves_only': Complete ELVES alone (zero SAGA data or selection assumptions).
      - 'joint_full_unvalidated': Exploratory sensitivity check including SAGA Silver+Participation
        with an unvalidated forward selection tensor and widened nuisance prior sel_sys_sigma.
      - 'saga_only_unvalidated': Exploratory SAGA-only fit (explicitly unvalidated below 10^6.75).
    """
    if gold_q_sigma is None:
        gold_q_sigma = SAGA_C5_GOLD_COMP["Q_75_85_rel_se"]

    use_saga_gold = (mode == "saga_gold_elves")
    use_saga_full = mode in ("joint_full_unvalidated", "saga_only_unvalidated")
    use_elv = mode in ("saga_gold_elves", "elves_only", "joint_full_unvalidated")

    n_nuis = 1 if use_saga_gold else (2 if (use_saga_full and sel_sys_sigma > 0) else 0)

    s_sf_use = saga_sf[:, 4:] if use_saga_gold else saga_sf
    s_q_use  = saga_q[:, 4:]  if use_saga_gold else saga_q
    T_sf_use = T_sf[:, 4:, :] if use_saga_gold else T_sf
    T_q_use  = T_q[:, 4:, :]  if use_saga_gold else T_q

    g_ssf = special.gammaln(s_sf_use + 1.0)
    g_sq  = special.gammaln(s_q_use  + 1.0)
    g_esf = special.gammaln(elv_sf   + 1.0)
    g_eq  = special.gammaln(elv_q    + 1.0)
    saga_both = np.concatenate([s_sf_use, s_q_use], axis=1)
    g_sboth   = np.concatenate([g_ssf, g_sq], axis=1)
    elv_both  = np.concatenate([elv_sf, elv_q], axis=1)
    g_eboth   = np.concatenate([g_esf, g_eq], axis=1)

    def get_fq_truebins(th):
        if model == "sigmoid":
            fmin, fmax, m50, log_dm = th[3], th[4], th[5], th[6]
            dm = np.exp(log_dm)
            fq_m = fmin + (fmax - fmin) / (1.0 + np.exp(np.clip((_TBIN_M - m50) / dm, -40.0, 40.0)))
            return np.sum(_TBIN_SMF_W0 * fq_m, axis=1)
        else:
            fq6 = th[3:9]
            return np.concatenate([[fq6[0]], fq6])

    def log_prob(th):
        log_phi75, alpha, log_mc = th[0], th[1], th[2]
        if not (-1.0 < log_phi75 < 1.5 and -2.1 < alpha < -0.9 and 8.5 < log_mc < 11.2):
            return -np.inf

        if model == "sigmoid":
            fmin, fmax, m50, log_dm, log_r = th[3], th[4], th[5], th[6], th[7]
            if not (0.0 <= fmin <= 0.6 and fmin <= fmax <= 1.0 and 6.2 < m50 < 9.0
                    and np.log(0.15) < log_dm < np.log(2.5) and -1.5 < log_r < 5.0):
                return -np.inf
            nuis = th[8:] if n_nuis else []
        else:
            fq_v = th[3:9]
            log_r = th[9]
            if np.any(fq_v < 0.0) or np.any(fq_v > 1.0) or not (-1.5 < log_r < 5.0):
                return -np.inf
            nuis = th[10:] if n_nuis else []

        lp = -0.5 * ((alpha - (-1.43)) / 0.25) ** 2
        nt = smf_truebin_integrals(log_phi75, alpha, log_mc)
        fq_true = get_fq_truebins(th)
        lam_q_true  = nt * fq_true
        lam_sf_true = nt * (1.0 - fq_true)
        disp_r = np.exp(log_r)

        if use_saga_gold:
            dls_qg = nuis[0]
            if abs(dls_qg) > 0.6:
                return -np.inf
            lp += -0.5 * (dls_qg / gold_q_sigma) ** 2
            mu_sf = np.einsum("hij,j->hi", T_sf_use, lam_sf_true)
            mu_q  = np.einsum("hij,j->hi", T_q_use,  lam_q_true) * np.array([np.exp(dls_qg), 1.0])[None, :]
            if disp_mode == "shared_host":
                lp += host_gamma_poisson_ll(saga_both, g_sboth, np.concatenate([mu_sf, mu_q], axis=1), disp_r)
            else:
                lp += host_gamma_poisson_ll(s_sf_use, g_ssf, mu_sf, disp_r)
                lp += host_gamma_poisson_ll(s_q_use,  g_sq,  mu_q,  disp_r)

        if use_saga_full:
            if n_nuis:
                dls_sf, dls_q = nuis[0], nuis[1]
                if abs(dls_sf) > 2.0 or abs(dls_q) > 2.0:
                    return -np.inf
                lp += -0.5 * (dls_sf / sel_sys_sigma) ** 2 - 0.5 * (dls_q / sel_sys_sigma) ** 2
                scale_sf = np.array([np.exp(dls_sf), np.exp(dls_sf), np.exp(0.5 * dls_sf), 1.0, 1.0, 1.0])
                scale_q  = np.array([np.exp(dls_q),  np.exp(dls_q),  np.exp(0.5 * dls_q),  1.0, 1.0, 1.0])
            else:
                scale_sf = np.ones(6); scale_q = np.ones(6)
            mu_sf = np.einsum("hij,j->hi", T_sf_use, lam_sf_true) * scale_sf[None, :]
            mu_q  = np.einsum("hij,j->hi", T_q_use,  lam_q_true)  * scale_q[None, :]
            if disp_mode == "shared_host":
                lp += host_gamma_poisson_ll(saga_both, g_sboth, np.concatenate([mu_sf, mu_q], axis=1), disp_r)
            else:
                lp += host_gamma_poisson_ll(s_sf_use, g_ssf, mu_sf, disp_r)
                lp += host_gamma_poisson_ll(s_q_use,  g_sq,  mu_q,  disp_r)

        if use_elv:
            mu_sf_e = elv_cov_sf[:, None] * lam_sf_true[None, 1:]
            mu_q_e  = elv_cov_q[:, None]  * lam_q_true[None, 1:]
            if disp_mode == "shared_host":
                lp += host_gamma_poisson_ll(elv_both, g_eboth, np.concatenate([mu_sf_e, mu_q_e], axis=1), disp_r)
            else:
                lp += host_gamma_poisson_ll(elv_sf, g_esf, mu_sf_e, disp_r)
                lp += host_gamma_poisson_ll(elv_q,  g_eq,  mu_q_e,  disp_r)

        return lp if np.isfinite(lp) else -np.inf

    if model == "sigmoid":
        p0_init = np.array([0.40, -1.43, 9.8, 0.12, 0.85, 7.35, np.log(0.45), np.log(5.0)])
        p0_sc   = np.array([0.03,  0.04, 0.08, 0.02, 0.04, 0.08, 0.08,         0.20])
    else:
        p0_init = np.array([0.40, -1.43, 9.8, 0.83, 0.78, 0.70, 0.55, 0.35, 0.15, np.log(5.0)])
        p0_sc   = np.array([0.03,  0.04, 0.08, 0.04, 0.04, 0.04, 0.04, 0.04, 0.03, 0.20])
    if n_nuis == 1:
        p0_init = np.concatenate([p0_init, [0.0]])
        p0_sc   = np.concatenate([p0_sc,   [0.02]])
    elif n_nuis == 2:
        p0_init = np.concatenate([p0_init, [0.0, 0.0]])
        p0_sc   = np.concatenate([p0_sc,   [0.04, 0.04]])

    res_map = optimize.minimize(
        lambda x: -log_prob(x) if np.isfinite(log_prob(x)) else 1e12,
        p0_init, method="Nelder-Mead", options={"maxiter": 1500},
    )
    center = res_map.x if np.isfinite(log_prob(res_map.x)) else p0_init

    ndim = len(center)
    rng = np.random.default_rng(seed)
    p0 = np.zeros((n_walkers, ndim))
    for w in range(n_walkers):
        cand = center + rng.normal(size=ndim) * (0.5 * p0_sc)
        tries = 0
        while not np.isfinite(log_prob(cand)):
            cand = center + rng.normal(size=ndim) * (0.15 * p0_sc)
            tries += 1
            if tries > 50:
                cand = center.copy()
                break
        p0[w] = cand

    # Seed emcee's internal RandomState for bit-for-bit reproducibility across runs
    np.random.seed(seed)
    moves = [(emcee.moves.DEMove(), 0.7), (emcee.moves.DESnookerMove(), 0.3)]
    sampler = emcee.EnsembleSampler(n_walkers, ndim, log_prob, moves=moves)
    sampler._random = np.random.mtrand.RandomState(seed)
    sampler.run_mcmc(p0, n_steps, progress=False)

    burn = int(burn_frac * n_steps)
    chain = sampler.get_chain(discard=burn)
    flat = chain.reshape(-1, ndim)

    half = chain.shape[0] // 2
    sub = np.concatenate([chain[:half], chain[half:2 * half]], axis=1)
    m_c = sub.mean(axis=0)
    v_c = sub.var(axis=0, ddof=1)
    W_var = v_c.mean(axis=0)
    B_var = half * m_c.var(axis=0, ddof=1)
    var_hat = ((half - 1.0) / half) * W_var + B_var / half
    rhat = np.sqrt(var_hat / np.maximum(1e-12, W_var))
    try:
        tau = sampler.get_autocorr_time(quiet=True)
        tau_max = float(np.nanmax(tau))
    except Exception:
        tau_max = float("nan")
    ess_min = float(flat.shape[0] / max(1.0, tau_max)) if np.isfinite(tau_max) else float(flat.shape[0] / 50.0)

    idx_sub = np.linspace(0, len(flat) - 1, min(4000, len(flat)), dtype=int)
    draws = flat[idx_sub]
    fq_60_675 = np.zeros(len(draws))
    lam_sf_60_675 = np.zeros(len(draws))
    lam_q_60_675 = np.zeros(len(draws))
    lam_sf_60_85 = np.zeros(len(draws))
    lam_q_60_85 = np.zeros(len(draws))
    fq_bins_all = np.zeros((len(draws), 6))
    lam_sf_all = np.zeros((len(draws), 6))
    lam_q_all  = np.zeros((len(draws), 6))
    disp_r_all = np.zeros(len(draws))

    for j, th in enumerate(draws):
        nt = smf_truebin_integrals(th[0], th[1], th[2])[1:]
        fqb = get_fq_truebins(th)[1:]
        lq = nt * fqb
        lsf = nt * (1.0 - fqb)
        fq_bins_all[j] = fqb
        lam_sf_all[j] = lsf
        lam_q_all[j] = lq
        lam_sf_60_675[j] = lsf[0] + lsf[1]
        lam_q_60_675[j]  = lq[0] + lq[1]
        fq_60_675[j] = lam_q_60_675[j] / (lam_q_60_675[j] + lam_sf_60_675[j])
        lam_sf_60_85[j] = np.sum(lsf[:5])
        lam_q_60_85[j]  = np.sum(lq[:5])
        disp_r_all[j] = np.exp(th[7] if model == "sigmoid" else th[9])

    def qsum(arr):
        p2, p16, p50, p84, p98 = np.percentile(arr, [2.5, 16.0, 50.0, 84.0, 97.5])
        return {"med": float(p50), "lo68": float(p16), "hi68": float(p84), "lo95": float(p2), "hi95": float(p98)}

    summary = {
        "mode": mode, "model": model, "disp_mode": disp_mode, "n_steps": n_steps, "n_walkers": n_walkers,
        "validated_low_mass": (mode in ("saga_gold_elves", "elves_only")),
        "accept_frac": float(np.mean(sampler.acceptance_fraction)),
        "max_rhat": float(np.max(rhat)), "tau_max": tau_max, "ess_min": ess_min,
        "log_phi75": qsum(draws[:, 0]), "alpha": qsum(draws[:, 1]), "log_mc": qsum(draws[:, 2]),
        "disp_r_nb": qsum(disp_r_all),
        "fq_60_675": qsum(fq_60_675),
        "lam_sf_60_675": qsum(lam_sf_60_675),
        "lam_q_60_675": qsum(lam_q_60_675),
        "lam_tot_60_675": qsum(lam_sf_60_675 + lam_q_60_675),
        "lam_sf_60_85": qsum(lam_sf_60_85),
        "lam_q_60_85": qsum(lam_q_60_85),
        "fq_bins": [qsum(fq_bins_all[:, b]) for b in range(6)],
        "lam_sf_bins": [qsum(lam_sf_all[:, b]) for b in range(6)],
        "lam_q_bins": [qsum(lam_q_all[:, b]) for b in range(6)],
    }
    if model == "sigmoid":
        summary["f_max"] = qsum(draws[:, 4])
        summary["f_min"] = qsum(draws[:, 3])
        summary["m50"]   = qsum(draws[:, 5])
    return summary, {
        "fq_60_675": fq_60_675, "lam_sf_60_675": lam_sf_60_675, "lam_q_60_675": lam_q_60_675,
        "lam_sf_bins": lam_sf_all, "lam_q_bins": lam_q_all, "fq_bins": fq_bins_all,
        "disp_r": disp_r_all,
    }


def run_lg_3d_projection(lv, pos_mw, pos_m31, mass_col="logM_elves_lin", n_view=100000, sigma_v=100.0, seed=2026):
    """3D-to-2D SAGA-cylinder mock observation of Pace LVDB v1.1.3 on the specified stellar-mass scale."""
    rng = np.random.default_rng(seed)
    u = rng.normal(size=(n_view, 3))
    u /= np.linalg.norm(u, axis=1, keepdims=True)

    out = {"mass_col": mass_col, "n_view": n_view, "sigma_v": sigma_v}
    for hname, hpos, rcol in [("MW", pos_mw, "r_mw"), ("M31", pos_m31, "r_m31")]:
        cand = lv[(lv[rcol] < 4500.0) & (lv[rcol] > 1.0) & (lv[mass_col] >= 6.0) & (lv[mass_col] < 6.75)].copy()
        rel = cand[["x_h", "y_h", "z_h"]].values - hpos[None, :]
        d_los = rel @ u.T
        r2 = np.sum(rel ** 2, axis=1)[:, None]
        r_proj = np.sqrt(np.maximum(0.0, r2 - d_los ** 2))
        dv_los = 0.070 * d_los + (rng.normal(0.0, sigma_v, size=d_los.shape) if sigma_v > 0 else 0.0)
        in_cyl = (r_proj < 300.0) & (np.abs(dv_los) < 275.0)

        is_3d = cand[rcol].values <= 300.0
        is_hi = cand["is_hi_ltg"].values
        is_active_sf = is_hi & (~cand["name"].isin(DTRANS_NAMES).values)
        is_sb = cand["surface_brightness_rhalf"].fillna(24.5).values < 27.5

        n_sf_hi = np.sum(in_cyl[is_hi], axis=0)
        n_sf_hi_int = np.sum(in_cyl[is_hi & (~is_3d)], axis=0)
        n_sf_act = np.sum(in_cyl[is_active_sf], axis=0)
        n_sf_act_int = np.sum(in_cyl[is_active_sf & (~is_3d)], axis=0)
        n_tot_sb = np.sum(in_cyl[is_sb], axis=0)
        n_sf_hi_sb = np.sum(in_cyl[is_hi & is_sb], axis=0)

        # Per-dwarf interloper probabilities for top HI contributors
        cand["p_cyl"] = np.mean(in_cyl, axis=1)
        top_hi = cand[cand["is_hi_ltg"]].sort_values("p_cyl", ascending=False).head(8)
        top_list = [
            {"name": str(r["name"]), "r3d_kpc": round(float(r[rcol]), 1),
             "logMs": round(float(r[mass_col]), 3), "p_cyl": round(float(r["p_cyl"]), 4)}
            for _, r in top_hi.iterrows()
        ]

        out[hname] = {
            "true_3d_tot": int(np.sum(is_3d)),
            "true_3d_tot_sb": int(np.sum(is_3d & is_sb)),
            "true_3d_sf_hi": int(np.sum(is_3d & is_hi)),
            "true_3d_sf_active": int(np.sum(is_3d & is_active_sf)),
            "cyl_mean_tot_sb": float(np.mean(n_tot_sb)),
            "cyl_mean_sf_hi": float(np.mean(n_sf_hi)),
            "cyl_mean_sf_hi_interloper": float(np.mean(n_sf_hi_int)),
            "cyl_p_ge1_sf_hi": float(np.mean(n_sf_hi >= 1)),
            "cyl_mean_sf_active": float(np.mean(n_sf_act)),
            "cyl_mean_sf_active_interloper": float(np.mean(n_sf_act_int)),
            "cyl_p_ge1_sf_active": float(np.mean(n_sf_act >= 1)),
            "cyl_fq_hi_sb": float(1.0 - np.sum(n_sf_hi_sb) / max(1, np.sum(n_tot_sb))),
            "top_hi_contributors": top_list,
        }
    return out


def run_lg_mass_scatter_mc(lv, pos_mw, pos_m31, mass_cal, n_census=20000, n_view=100000, sigma_v=100.0, seed=777):
    """
    Propagate the empirical external-ELVES color-M/L_V scatter (rms_ETG=0.162 dex,
    rms_LTG=0.211 dex) into both the [6.0, 6.75) Local Group census and the 3D-to-2D
    cylindrical interloper expectation.
    """
    rms_etg = mass_cal["elves_ext_linear_logMs_vs_MV"]["ETG_rms"]
    rms_ltg = mass_cal["elves_ext_linear_logMs_vs_MV"]["LTG_rms"]
    rng = np.random.default_rng(seed)

    census_out = {"rms_etg_dex": rms_etg, "rms_ltg_dex": rms_ltg, "n_census_draws": n_census}
    for hname, rcol in [("MW", "r_mw"), ("M31", "r_m31")]:
        sub = lv[(lv[rcol] > 1.0) & (lv[rcol] <= 300.0) & (lv["M_V"] <= -7.0)].copy()
        sb_ok = sub["surface_brightness_rhalf"].fillna(24.5).values < 27.5
        sf_f = sub["is_hi_ltg"].values
        mb = sub["logM_elves_lin"].values[:, None]
        sv = np.where(sf_f, rms_ltg, rms_etg)[:, None]
        m_draws = mb + rng.normal(0.0, 1.0, size=(len(sub), n_census)) * sv
        in_bin = (m_draws >= 6.0) & (m_draws < 6.75)
        n_tot_all = np.sum(in_bin, axis=0)
        n_tot_sb  = np.sum(in_bin & sb_ok[:, None], axis=0)
        n_sf_all  = np.sum(in_bin & sf_f[:, None], axis=0)
        entry = {
            "mean_n_tot_all": float(np.mean(n_tot_all)),
            "med_n_tot_all": float(np.median(n_tot_all)),
            "mean_n_tot_sb": float(np.mean(n_tot_sb)),
            "med_n_tot_sb": float(np.median(n_tot_sb)),
            "mean_n_sf": float(np.mean(n_sf_all)),
            "p_n_sf_eq_0": float(np.mean(n_sf_all == 0)),
        }
        if hname == "M31":
            idx_lgs = np.where(sub["name"].values == "LGS 3")[0][0]
            entry["p_LGS3_ge_6p0"] = float(np.mean(m_draws[idx_lgs] >= 6.0))
        census_out[hname] = entry

    u = rng.normal(size=(n_view, 3))
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    proj_out = {"n_view": n_view, "sigma_v": sigma_v, "rms_ltg_dex": rms_ltg}
    for hname, hpos, rcol in [("MW", pos_mw, "r_mw"), ("M31", pos_m31, "r_m31")]:
        cand = lv[(lv[rcol] > 1.0) & (lv[rcol] < 4500.0) & lv["is_hi_ltg"]
                  & (lv["logM_elves_lin"] >= 5.0) & (lv["logM_elves_lin"] <= 7.8)].copy()
        rel = cand[["x_h", "y_h", "z_h"]].values - hpos[None, :]
        d_los = rel @ u.T
        r_proj = np.sqrt(np.maximum(0.0, np.sum(rel ** 2, axis=1)[:, None] - d_los ** 2))
        dv_los = 0.070 * d_los + rng.normal(0.0, sigma_v, size=d_los.shape)
        in_cyl = (r_proj < 300.0) & (np.abs(dv_los) < 275.0)
        p_in_bin = (
            stats.norm.cdf((6.75 - cand["logM_elves_lin"].values) / rms_ltg)
            - stats.norm.cdf((6.00 - cand["logM_elves_lin"].values) / rms_ltg)
        )
        in_bin_draw = rng.random(size=in_cyl.shape) < p_in_bin[:, None]
        n_sf_scat = np.sum(in_cyl & in_bin_draw, axis=0)
        proj_out[hname] = {
            "cyl_mean_sf_scatter_marg": float(np.mean(n_sf_scat)),
            "cyl_p_ge1_sf_scatter_marg": float(np.mean(n_sf_scat >= 1)),
        }
    return {"census_scatter_mc": census_out, "projection_scatter_mc": proj_out}


def compute_field_interloper_analytic():
    R = 0.30
    L = 275.0 / 70.0
    V_cyl = np.pi * R ** 2 * (2.0 * L)
    r_grid = np.linspace(0.0, R, 400)
    z_grid = np.linspace(0.0, L, 1200)
    rr, zz = np.meshgrid(r_grid, z_grid, indexing="ij")
    d3 = np.sqrt(rr ** 2 + zz ** 2)
    mask = d3 > 0.30
    dr = r_grid[1] - r_grid[0]; dz = z_grid[1] - z_grid[0]
    dV = 2.0 * np.pi * rr * dr * dz * 2.0
    V_out = float(np.sum(dV[mask]))

    m_g = np.linspace(6.0, 6.75, 500)
    phi_field_lo = float(np.trapezoid(0.79e-3 * 10.0 ** (-0.44 * (m_g - 10.66)), m_g))
    phi_field_hi = float(np.trapezoid(np.log(10) * 0.79e-3 * 10.0 ** (-0.44 * (m_g - 10.66)), m_g))
    f_sf_field = 0.70

    res = {"V_cyl_Mpc3": float(V_cyl), "V_out_vir_Mpc3": V_out, "phi_field_lo": phi_field_lo, "phi_field_hi": phi_field_hi}
    for r0 in [0.0, 2.5, 3.5]:
        if r0 == 0.0:
            v_eff = V_out
        else:
            r_eff = np.sqrt(d3 ** 2 + 0.5 ** 2)
            xi = 0.65 * (r_eff / r0) ** (-1.8)
            v_eff = float(np.sum(dV[mask] * (1.0 + xi[mask])))
        res[f"r0_{r0:.1f}Mpc"] = {
            "V_eff_Mpc3": v_eff,
            "boost_factor": float(v_eff / V_out),
            "N_sf_interloper_lo": float(v_eff * phi_field_lo * f_sf_field),
            "N_sf_interloper_hi": float(v_eff * phi_field_hi * f_sf_field),
        }
    return res


def posterior_predictive_lg_tests(post_draws, rad_cov, lg_census, disp_mode="shared_host", seed=999):
    """
    Recomputed posterior predictive tests on the MATCHED Local Group stellar-mass scales
    (Review Round 1, Point 2). Evaluates exact counts directly from lg_census rather than
    hardcoding LVDB counts:
      - Primary ELVES-matched scale ('logM_elves_lin', identical to 'logM_elves_med' in [6.0,6.75)):
          [6.0, 6.75): MW 0/1 (all & SB), M31 0/5 all (0/4 SB), LG 0/6 all (0/5 SB) -> N_SF = 0!
          [6.75, 8.50): MW 0/3, M31 1/4 (IC 10), LG 1/7
          [6.00, 8.50): MW 0/4, M31 1/9 all (1/8 SB), LG 1/13 all (1/12 SB)
      - Also computes sensitivity checks for 'logM_saga_lin' (LG 0/6 in [6.0,6.75), 1/12 in [6.0,8.5))
        and direct ELVES Table 9 ('elves_table9_direct': LG 0/5 all / 0/4 SB in [6.0,6.75), 1/15 in [6.0,8.5)).
    """
    rng = np.random.default_rng(seed)
    n_rep = 20

    lam_sf_p = np.repeat(post_draws["lam_sf_60_675"], n_rep)
    lam_q_p  = np.repeat(post_draws["lam_q_60_675"], n_rep)
    fq_p     = np.repeat(post_draws["fq_60_675"], n_rep)
    r_nb     = np.repeat(post_draws["disp_r"], n_rep)

    g_h1 = rng.gamma(shape=r_nb, scale=1.0 / r_nb)
    g_h2 = rng.gamma(shape=r_nb, scale=1.0 / r_nb)
    if disp_mode == "separate_sf_q":
        g_q1 = rng.gamma(shape=r_nb, scale=1.0 / r_nb)
        g_q2 = rng.gamma(shape=r_nb, scale=1.0 / r_nb)
        p_sf_1h = (g_h1 * lam_sf_p) / np.maximum(1e-12, g_h1 * lam_sf_p + g_q1 * lam_q_p)
        p_sf_2h = ((g_h1 + g_h2) * lam_sf_p) / np.maximum(1e-12, (g_h1 + g_h2) * lam_sf_p + (g_q1 + g_q2) * lam_q_p)
    else:
        g_q1, g_q2 = g_h1, g_h2
        p_sf_1h = 1.0 - fq_p
        p_sf_2h = 1.0 - fq_p

    n_sf_1h_nb     = rng.poisson(lam_sf_p * g_h1)
    n_sf_2h_nb     = rng.poisson(lam_sf_p * (g_h1 + g_h2))
    n_sf_1h_pois   = rng.poisson(lam_sf_p)
    n_sf_2h_pois   = rng.poisson(2.0 * lam_sf_p)
    n_sf_1h_150_nb = rng.poisson(lam_sf_p * rad_cov["SF"]["150"] * g_h1)

    lam_sf_85 = np.repeat(np.sum(post_draws["lam_sf_bins"][:, :5], axis=1), n_rep)
    lam_q_85  = np.repeat(np.sum(post_draws["lam_q_bins"][:, :5], axis=1), n_rep)
    if disp_mode == "separate_sf_q":
        p_sf_85_1h = (g_h1 * lam_sf_85) / np.maximum(1e-12, g_h1 * lam_sf_85 + g_q1 * lam_q_85)
        p_sf_85_2h = ((g_h1 + g_h2) * lam_sf_85) / np.maximum(1e-12, (g_h1 + g_h2) * lam_sf_85 + (g_q1 + g_q2) * lam_q_85)
    else:
        p_sf_85_1h = lam_sf_85 / (lam_q_85 + lam_sf_85)
        p_sf_85_2h = p_sf_85_1h

    n_sf_85_1h_nb   = rng.poisson(lam_sf_85 * g_h1)
    n_sf_85_2h_nb   = rng.poisson(lam_sf_85 * (g_h1 + g_h2))
    n_sf_85_1h_pois = rng.poisson(lam_sf_85)
    n_sf_85_2h_pois = rng.poisson(2.0 * lam_sf_85)

    lam_sf_mid = np.repeat(np.sum(post_draws["lam_sf_bins"][:, 2:5], axis=1), n_rep)
    lam_q_mid  = np.repeat(np.sum(post_draws["lam_q_bins"][:, 2:5], axis=1), n_rep)
    if disp_mode == "separate_sf_q":
        p_sf_mid_1h = (g_h1 * lam_sf_mid) / np.maximum(1e-12, g_h1 * lam_sf_mid + g_q1 * lam_q_mid)
        p_sf_mid_2h = ((g_h1 + g_h2) * lam_sf_mid) / np.maximum(1e-12, (g_h1 + g_h2) * lam_sf_mid + (g_q1 + g_q2) * lam_q_mid)
    else:
        p_sf_mid_1h = lam_sf_mid / (lam_q_mid + lam_sf_mid)
        p_sf_mid_2h = p_sf_mid_1h
    n_sf_mid_1h_nb = rng.poisson(lam_sf_mid * g_h1)
    n_sf_mid_2h_nb = rng.poisson(lam_sf_mid * (g_h1 + g_h2))

    def cond_p(n_sf_obs, n_tot_obs, p_sf_arr):
        return float(np.mean(stats.binom.cdf(n_sf_obs, n_tot_obs, p_sf_arr)))

    # Pull exact counts from primary ELVES-matched scale ('logM_elves_lin')
    c_prim = lg_census["logM_elves_lin"]
    mw_60_sb,  mw_60_all  = c_prim["60_675"]["MW"]["n_sb"],  c_prim["60_675"]["MW"]["n_all"]
    m31_60_sb, m31_60_all = c_prim["60_675"]["M31"]["n_sb"], c_prim["60_675"]["M31"]["n_all"]
    lg_60_sb,  lg_60_all  = c_prim["60_675"]["LG"]["n_sb"],  c_prim["60_675"]["LG"]["n_all"]
    mw_mid_n,  lg_mid_n   = c_prim["675_850"]["MW"]["n_all"], c_prim["675_850"]["LG"]["n_all"]
    mw_85_sb,  mw_85_all  = c_prim["60_850"]["MW"]["n_sb"],  c_prim["60_850"]["MW"]["n_all"]
    lg_85_sb,  lg_85_all  = c_prim["60_850"]["LG"]["n_sb"],  c_prim["60_850"]["LG"]["n_all"]

    # Also SAGA-Eq5-matched scale ('logM_saga_lin') and direct ELVES Table 9 ('elves_table9_direct')
    c_saga = lg_census["logM_saga_lin"]
    c_e9   = lg_census["elves_table9_direct"]

    return {
        "disp_mode": disp_mode,
        "bin_60_675_matched_elves_lin": {
            "obs_counts": {"MW_sb": f"0/{mw_60_sb}", "MW_all": f"0/{mw_60_all}",
                           "M31_sb": f"0/{m31_60_sb}", "M31_all": f"0/{m31_60_all}",
                           "LG_sb": f"0/{lg_60_sb}", "LG_all": f"0/{lg_60_all}"},
            "MW_uncond_Nsf0_NB": float(np.mean(n_sf_1h_nb == 0)),
            "MW_uncond_Nsf0_Pois": float(np.mean(n_sf_1h_pois == 0)),
            "MW_cond_0of1_SB_and_all": cond_p(0, mw_60_sb, p_sf_1h),
            "M31_uncond_Nsf0_NB": float(np.mean(n_sf_1h_nb == 0)),
            "M31_cond_0of4_SB": cond_p(0, m31_60_sb, p_sf_1h),
            "M31_cond_0of5_all": cond_p(0, m31_60_all, p_sf_1h),
            "LG_2host_Nsf0_NB": float(np.mean(n_sf_2h_nb == 0)),
            "LG_2host_Nsf0_Pois": float(np.mean(n_sf_2h_pois == 0)),
            "LG_cond_0of5_SB": cond_p(0, lg_60_sb, p_sf_2h),
            "LG_cond_0of6_all": cond_p(0, lg_60_all, p_sf_2h),
            "LG_cond_0of4_elvesT9_SB": cond_p(0, c_e9["60_675"]["LG"]["n_sb_mu0_le26p5"], p_sf_2h),
            "LG_cond_0of5_elvesT9_all": cond_p(0, c_e9["60_675"]["LG"]["n_all"], p_sf_2h),
            "LG_cond_0of6_sagaEq5_SB": cond_p(0, c_saga["60_675"]["LG"]["n_sb"], p_sf_2h),
            "MW_cond_0of2_sagaEq5": cond_p(0, c_saga["60_675"]["MW"]["n_sb"], p_sf_1h),
            "MW_inner150_Nsf0_NB": float(np.mean(n_sf_1h_150_nb == 0)),
        },
        "bin_675_850_matched_elves_lin": {
            "obs_counts": {"MW": f"0/{mw_mid_n}", "LG": f"1/{lg_mid_n}"},
            "MW_uncond_Nsf0_NB": float(np.mean(n_sf_mid_1h_nb == 0)),
            "MW_cond_0of3": cond_p(0, mw_mid_n, p_sf_mid_1h),
            "LG_2host_Nsf_le1_NB": float(np.mean(n_sf_mid_2h_nb <= 1)),
            "LG_cond_1of7": cond_p(1, lg_mid_n, p_sf_mid_2h),
        },
        "bin_600_850_matched_elves_lin": {
            "obs_counts": {"MW": f"0/{mw_85_all}", "LG_sb": f"1/{lg_85_sb}", "LG_all": f"1/{lg_85_all}",
                           "LG_elvesT9": f"1/{c_e9['60_850']['LG']['n_all']}"},
            "MW_uncond_Nsf0_NB": float(np.mean(n_sf_85_1h_nb == 0)),
            "MW_uncond_Nsf0_Pois": float(np.mean(n_sf_85_1h_pois == 0)),
            "MW_cond_0of4": cond_p(0, mw_85_all, p_sf_85_1h),
            "LG_2host_Nsf_le1_NB": float(np.mean(n_sf_85_2h_nb <= 1)),
            "LG_2host_Nsf_le1_Pois": float(np.mean(n_sf_85_2h_pois <= 1)),
            "LG_cond_1of12_SB": cond_p(1, lg_85_sb, p_sf_85_2h),
            "LG_cond_1of13_all": cond_p(1, lg_85_all, p_sf_85_2h),
            "LG_cond_1of15_elvesT9": cond_p(1, c_e9["60_850"]["LG"]["n_all"], p_sf_85_2h),
        },
    }


def host_property_and_radial_tests(t1, df3, df4, eh, el_ext):
    r_saga_part_sf = df3.loc[(df3["log(M*)"] >= 6.0) & (df3["log(M*)"] < 6.75) & (df3["quenched"] == 0), "Rhost"].values
    r_elv_low_sf = el_ext.loc[(el_ext["Conf_bool"] == True) & (el_ext["logMs"] >= 6.0) & (el_ext["logMs"] < 6.75) & (el_ext["ETG_bool"] == False), "Rproj"].values
    r_elv_low_q  = el_ext.loc[(el_ext["Conf_bool"] == True) & (el_ext["logMs"] >= 6.0) & (el_ext["logMs"] < 6.75) & (el_ext["ETG_bool"] == True), "Rproj"].values

    ks_saga_unif = stats.kstest(r_saga_part_sf / 300.0, lambda x: x ** 2)
    ks_elv_sf_unif = stats.kstest(r_elv_low_sf / 300.0, lambda x: x ** 2)
    ks_elv_q_unif = stats.kstest(r_elv_low_q / 300.0, lambda x: x ** 2)
    mw_elv_sf_vs_q = stats.mannwhitneyu(r_elv_low_sf, r_elv_low_q, alternative="greater")
    mw_saga_sf_vs_elvq = stats.mannwhitneyu(r_saga_part_sf, r_elv_low_q, alternative="greater")
    mw_saga_vs_elvsf = stats.mannwhitneyu(r_saga_part_sf, r_elv_low_sf, alternative="two-sided")

    h = t1[["HOSTID", "Dist", "log(Mhalo)", "KsMag", "count-MW", "sep-MW", "log(M*)-1s"]].copy()
    for lo, hi, tag in [(6.0, 6.75, "part"), (6.75, 7.5, "silv"), (7.5, 8.5, "gold85")]:
        for qv, qtag in [(0, "sf"), (1, "q")]:
            cnt = df3[(df3["log(M*)"] >= lo) & (df3["log(M*)"] < hi) & (df3["quenched"] == qv)].groupby("HOSTID").size()
            h[f"{tag}_{qtag}"] = h["HOSTID"].map(cnt).fillna(0).astype(int)
    h["paired"] = (h["count-MW"] >= 1).astype(int)
    h["has_LMC"] = (h["log(M*)-1s"].fillna(0) >= 8.5).astype(int)

    saga_corr = {}
    for col in ["Dist", "log(Mhalo)", "KsMag", "paired", "has_LMC"]:
        saga_corr[col] = {}
        for ycol in ["part_sf", "silv_sf", "silv_q"]:
            r, p = stats.spearmanr(h[col], h[ycol])
            saga_corr[col][ycol] = {"rho": float(r), "p": float(p)}

    paired_sf = h.loc[h["paired"] == 1, "part_sf"]
    iso_sf = h.loc[h["paired"] == 0, "part_sf"]
    med_mh = float(h["log(Mhalo)"].median())
    hi_mh_sf = h.loc[h["log(Mhalo)"] >= med_mh, "part_sf"]
    lo_mh_sf = h.loc[h["log(Mhalo)"] < med_mh, "part_sf"]

    eh19 = eh[(~eh["Host"].isin(["MW", "M31", "NGC3621"])) & (eh["rcover"] >= 300.0)].copy()
    rows = []
    for _, r in eh19.iterrows():
        s = el_ext[(el_ext["Host"] == r["Host"]) & (el_ext["Rproj"] <= 300.0) & (el_ext["logMs"] >= 6.0) & (el_ext["logMs"] < 6.75) & el_ext["ETG_bool"].notna()]
        sf_w = float(s.loc[s["ETG_bool"] == False, "Psat"].sum())
        q_w  = float(s.loc[s["ETG_bool"] == True,  "Psat"].sum())
        sf_c = int(((s["ETG_bool"] == False) & (s["Conf_bool"] == True)).sum())
        rows.append({"Host": r["Host"], "MKs": r["MKs"], "MKs_grp": r["MKs_grp"], "logMs_host": r["logMs_host"],
                     "group_delta": r["MKs"] - r["MKs_grp"], "SF_wt": sf_w, "Q_wt": q_w, "SF_c": sf_c})
    e19_df = pd.DataFrame(rows)
    elv_corr = {}
    for col in ["MKs", "MKs_grp", "logMs_host", "group_delta"]:
        r1, p1 = stats.spearmanr(e19_df[col], e19_df["SF_wt"])
        r2, p2 = stats.spearmanr(e19_df[col], e19_df["Q_wt"])
        elv_corr[col] = {"SF_wt": {"rho": float(r1), "p": float(p1)}, "Q_wt": {"rho": float(r2), "p": float(p2)}}

    # Inner R<=150 kpc ELVES-19 quenched fraction in [6.0, 6.75)
    e19_in = el_ext[el_ext["Host"].isin(eh19["Host"]) & (el_ext["Rproj"] <= 150.0) & (el_ext["logMs"] >= 6.0) & (el_ext["logMs"] < 6.75) & el_ext["ETG_bool"].notna()]
    w_in_sf = float(e19_in.loc[e19_in["ETG_bool"] == False, "Psat"].sum())
    w_in_q  = float(e19_in.loc[e19_in["ETG_bool"] == True,  "Psat"].sum())

    return {
        "radial_tests": {
            "saga_part_sf_med_Rproj": float(np.median(r_saga_part_sf)),
            "saga_part_sf_frac_gt150": float(np.mean(r_saga_part_sf > 150.0)),
            "saga_part_sf_ks_vs_uniform_area_p": float(ks_saga_unif.pvalue),
            "elves_low_sf_med_Rproj": float(np.median(r_elv_low_sf)),
            "elves_low_sf_frac_gt150": float(np.mean(r_elv_low_sf > 150.0)),
            "elves_low_sf_ks_vs_uniform_area_p": float(ks_elv_sf_unif.pvalue),
            "elves_low_q_med_Rproj": float(np.median(r_elv_low_q)),
            "elves_low_q_frac_gt150": float(np.mean(r_elv_low_q > 150.0)),
            "elves_low_q_ks_vs_uniform_area_p": float(ks_elv_q_unif.pvalue),
            "mw_elves_sf_gt_q_p": float(mw_elv_sf_vs_q.pvalue),
            "mw_saga_sf_gt_elves_q_p": float(mw_saga_sf_vs_elvq.pvalue),
            "mw_saga_sf_vs_elves_sf_p": float(mw_saga_vs_elvsf.pvalue),
            "elves19_inner150_fq_60_675": float(w_in_q / max(1e-12, w_in_q + w_in_sf)),
            "elves19_inner150_lam_sf_60_675": float(w_in_sf / len(eh19)),
        },
        "saga_host_correlations": saga_corr,
        "saga_splits": {
            "paired_N": int(len(paired_sf)), "paired_part_SF_per_host": float(paired_sf.mean()),
            "isolated_N": int(len(iso_sf)), "isolated_part_SF_per_host": float(iso_sf.mean()),
            "paired_vs_iso_mwu_p": float(stats.mannwhitneyu(paired_sf, iso_sf).pvalue),
            "hi_Mhalo_part_SF_per_host": float(hi_mh_sf.mean()),
            "lo_Mhalo_part_SF_per_host": float(lo_mh_sf.mean()),
            "Mhalo_split_mwu_p": float(stats.mannwhitneyu(hi_mh_sf, lo_mh_sf).pvalue),
        },
        "elves19_host_stats": {
            "n_hosts": int(len(e19_df)),
            "frac_zero_SF_confirmed": float(np.mean(e19_df["SF_c"] == 0)),
            "n_zero_SF_confirmed": int(np.sum(e19_df["SF_c"] == 0)),
            "frac_zero_SF_weighted": float(np.mean(e19_df["SF_wt"] == 0)),
            "n_zero_SF_weighted": int(np.sum(e19_df["SF_wt"] == 0)),
            "mean_SF_wt": float(e19_df["SF_wt"].mean()),
            "var_SF_wt": float(e19_df["SF_wt"].var(ddof=1)),
            "mean_Q_wt": float(e19_df["Q_wt"].mean()),
            "var_Q_wt": float(e19_df["Q_wt"].var(ddof=1)),
        },
        "elves19_host_correlations": elv_corr,
    }


def compute_catalog_diagnostics(t1, df3, df4, eh, el_ext):
    c4_low = df4[df4["log(M*)"] < 7.5].copy()
    ro = c4_low["rmag"].values
    gr = c4_low["gr"].values
    sig_gr_mod = np.clip(0.02 * 10.0 ** (0.25 * (ro - 19.0)), 0.01, 0.15)
    sig_gr_er  = c4_low["e_rmag"].fillna(0.0).values
    c4_eq3b = {}
    for qv, lbl in [(1, "Q"), (0, "SF")]:
        m = (c4_low["quenched"].values == qv)
        n_tot = int(np.sum(m))
        f_mod = int(np.sum((gr[m] - sig_gr_mod[m] + 0.06 * (ro[m] - 14.0)) >= 0.9))
        f_raw = int(np.sum((gr[m] + 0.06 * (ro[m] - 14.0)) >= 0.9))
        f_er  = int(np.sum((gr[m] - sig_gr_er[m] + 0.06 * (ro[m] - 14.0)) >= 0.9))
        c4_eq3b[lbl] = {
            "n_below_7p5": n_tot,
            "fail_modeled_sigma_gr": f_mod, "frac_modeled_sigma_gr": float(f_mod / max(1, n_tot)),
            "fail_zero_sigma_gr": f_raw,    "frac_zero_sigma_gr": float(f_raw / max(1, n_tot)),
            "fail_ermag_sigma_gr": f_er,    "frac_ermag_sigma_gr": float(f_er / max(1, n_tot)),
        }

    c3_nuv = df3[(df3["f_NUVmag"] == 1) & df3["NUVmag"].notna() & df3["log(sfr)NUV"].notna()].copy()
    const_nuv = c3_nuv["log(sfr)NUV"].values + 0.4 * c3_nuv["NUVmag"].values - 2.0 * np.log10(c3_nuv["Dist"].values)
    nuv_cal = {
        "n_det": int(len(const_nuv)),
        "mean_const": float(np.mean(const_nuv)),
        "std_const": float(np.std(const_nuv, ddof=1)),
        "se_const": float(np.std(const_nuv, ddof=1) / np.sqrt(len(const_nuv))),
    }

    logm_eq5 = 1.254 + 1.098 * df3["gr"].values - 0.4 * df3["Mr"].values
    dm_eq5 = logm_eq5 - df3["log(M*)"].values
    eq5_check = {
        "n_c3": int(len(df3)),
        "mean_resid": float(np.mean(dm_eq5)),
        "rms_resid": float(np.sqrt(np.mean(dm_eq5 ** 2))),
        "max_abs_resid": float(np.max(np.abs(dm_eq5))),
    }

    el_low_uv = el_ext[
        (el_ext["logMs"] >= 6.0) & (el_ext["logMs"] < 6.75)
        & el_ext["ETG_bool"].notna() & el_ext["Q_uv"].notna()
    ].copy()
    nuv_det = el_low_uv["NUV_det"].fillna(False).astype(bool)
    raw_sf_nuv = nuv_det & (el_low_uv["log_ssfr_nuv"] > -11.0)
    etg_m = el_low_uv["ETG_bool"].values.astype(bool)
    q_uv_m = (el_low_uv["Q_uv"].values > 0.5)
    elves_uv_diag = {
        "n_with_galex_60_675": int(len(el_low_uv)),
        "n_etg": int(np.sum(etg_m)),
        "n_etg_misclassified_raw_ssfr_m11": int(np.sum(etg_m & raw_sf_nuv.values)),
        "n_harmonized_agree_with_morph": int(np.sum(etg_m == q_uv_m)),
        "frac_harmonized_agree_with_morph": float(np.mean(etg_m == q_uv_m)),
    }

    # ELVES low-mass [6.0, 6.75) photometric separation (color & SB)
    el_low = el_ext[(el_ext["Conf_bool"] == True) & (el_ext["logMs"] >= 6.0) & (el_ext["logMs"] < 6.75)].dropna(subset=["gr_est", "sb_r_est", "ETG_bool"])
    el_low = el_low[(el_low["gr_est"] > -0.2) & (el_low["gr_est"] < 1.2)]
    el_low_q  = el_low[el_low["ETG_bool"] == True]
    el_low_sf = el_low[el_low["ETG_bool"] == False]
    elves_phot_gap = {
        "n_Q": int(len(el_low_q)), "n_SF": int(len(el_low_sf)),
        "gr_Q_mean": float(el_low_q["gr_est"].mean()), "gr_Q_std": float(el_low_q["gr_est"].std(ddof=1)),
        "gr_SF_mean": float(el_low_sf["gr_est"].mean()), "gr_SF_std": float(el_low_sf["gr_est"].std(ddof=1)),
        "delta_gr_Q_minus_SF": float(el_low_q["gr_est"].mean() - el_low_sf["gr_est"].mean()),
        "sb_Q_mean": float(el_low_q["sb_r_est"].mean()), "sb_Q_std": float(el_low_q["sb_r_est"].std(ddof=1)),
        "sb_SF_mean": float(el_low_sf["sb_r_est"].mean()), "sb_SF_std": float(el_low_sf["sb_r_est"].std(ddof=1)),
        "delta_sb_Q_minus_SF": float(el_low_q["sb_r_est"].mean() - el_low_sf["sb_r_est"].mean()),
    }

    # SAGA III Eq. B1 exact verification against Table C4 Psat
    x4 = df4["rmag-fiber"].values - 0.65 * df4["rmag"].values
    psat_b1 = 0.75 / (1.0 + np.exp(-(-25.6 + 2.62 * x4 - 3.84 * df4["gr"].values)))
    b1_check = {
        "max_abs_diff_vs_C4_Psat": float(np.max(np.abs(psat_b1 - df4["Psat"].values))),
        "rms_diff_vs_C4_Psat": float(np.sqrt(np.mean((psat_b1 - df4["Psat"].values) ** 2))),
    }

    # SAGA C3 single-slit / PAL / COADD fraction among faint Q satellites
    c3_q_60_675 = df3[(df3["log(M*)"] >= 6.0) & (df3["log(M*)"] < 6.75) & (df3["quenched"] == 1)]
    c3_q_675_712 = df3[(df3["log(M*)"] >= 6.75) & (df3["log(M*)"] < 7.125) & (df3["quenched"] == 1)]
    c3_sf_60_675 = df3[(df3["log(M*)"] >= 6.0) & (df3["log(M*)"] < 6.75) & (df3["quenched"] == 0)]
    tel_diag = {
        "Q_60_675_total": int(len(c3_q_60_675)),
        "Q_60_675_PAL": int((c3_q_60_675["TELNAME"] == "PAL").sum()),
        "Q_675_7125_total": int(len(c3_q_675_712)),
        "Q_675_7125_PAL_or_COADD": int(c3_q_675_712["TELNAME"].isin(["PAL", "COADD"]).sum()),
        "SF_60_675_total": int(len(c3_sf_60_675)),
        "SF_60_675_PAL": int((c3_sf_60_675["TELNAME"] == "PAL").sum()),
        "Q_all_rfib_q95": float(df3.loc[df3["quenched"] == 1, "rmag-fiber"].quantile(0.95)),
        "SF_below7p5_rfib_max": float(df3.loc[(df3["quenched"] == 0) & (df3["log(M*)"] < 7.5), "rmag-fiber"].max()),
    }

    return {
        "saga_c4_eq3b_below_7p5": c4_eq3b,
        "saga_c3_nuv_calibration": nuv_cal,
        "saga_c3_eq5_check": eq5_check,
        "saga_c4_eqB1_check": b1_check,
        "saga_c3_spectrograph_diag": tel_diag,
        "elves_uv_harmonization_60_675": elves_uv_diag,
        "elves_lowmass_phot_gap": elves_phot_gap,
    }


def run_limiting_case_tests(t1, elv_phot, rfib_rel, lv):
    # Test 1: Zero selection bias (S_tot=1, no scatter) -> Beta(4, 16) analytic median for 3 Q / 18 total
    syn_sf = np.zeros((101, 1)); syn_q = np.zeros((101, 1))
    syn_sf[:15, 0] = 1.0; syn_q[:3, 0] = 1.0
    g_sf = special.gammaln(syn_sf + 1.0); g_q = special.gammaln(syn_q + 1.0)
    analytic_med = float(stats.beta.ppf(0.5, 4, 16))
    fq_g = np.linspace(0.001, 0.999, 2000)
    lam_tot = 18.0 / 101.0
    lp = np.array([
        host_gamma_poisson_ll(
            np.concatenate([syn_q, syn_sf], axis=1),
            np.concatenate([g_q, g_sf], axis=1),
            np.column_stack([np.full(101, lam_tot * f), np.full(101, lam_tot * (1.0 - f))]),
            1e6,
        )
        for f in fq_g
    ])
    p = np.exp(lp - lp.max()); cdf = np.cumsum(p) / np.sum(p)
    grid_med = float(fq_g[np.searchsorted(cdf, 0.5)])

    # Test 2: Near-zero distance (d_scale=0.01 -> DM shifted by -10 mag): flux cut S_mag -> 1.000
    bank_d0 = simulate_saga_selection_bank(
        t1["DistMod"].values, elv_phot, rfib_rel, n_mc=20000, sigma_logm=0.0, d_scale=0.01, seed=11
    )
    s_mag_d0_sf = float(np.mean(1.0 / (1.0 + np.exp(np.clip(8.0 * (bank_d0[1]["SF"]["ro"] - 20.75), -50.0, 50.0)))))
    s_mag_d0_q  = float(np.mean(1.0 / (1.0 + np.exp(np.clip(8.0 * (bank_d0[1]["Q"]["ro"] - 20.75), -50.0, 50.0)))))
    s_phot_d0_sf = float(np.mean(bank_d0[1]["SF"]["p_cat"]))
    s_phot_d0_q  = float(np.mean(bank_d0[1]["Q"]["p_cat"]))

    # Test 3: Host-level Gamma-Poisson exactness (Poisson limit + 2-cell normalization & covariance)
    k_t = np.array([[0.0, 1.0, 2.0, 5.0, 10.0]])
    mu_t = np.full((1, 5), 1.73)
    gp_pois_sum = host_gamma_poisson_ll(k_t, special.gammaln(k_t + 1.0), mu_t, 1e6)
    pois_sum = float(np.sum(stats.poisson.logpmf(k_t.astype(int), 1.73)))
    mu1, mu2, r_test = 1.2, 0.8, 5.0
    ks = np.arange(0, 45, dtype=float)
    k1g, k2g = np.meshgrid(ks, ks, indexing="ij")
    k_pairs = np.column_stack([k1g.ravel(), k2g.ravel()])
    mu_pairs = np.column_stack([np.full(k_pairs.shape[0], mu1), np.full(k_pairs.shape[0], mu2)])
    K_s = k_pairs.sum(axis=1); M_s = mu_pairs.sum(axis=1)
    logp = (
        special.gammaln(K_s + r_test) - special.gammaln(r_test)
        + r_test * np.log(r_test) - (K_s + r_test) * np.log(r_test + M_s)
        + np.sum(k_pairs * np.log(mu_pairs) - special.gammaln(k_pairs + 1.0), axis=1)
    )
    pmf = np.exp(logp)
    gp_norm_err = abs(float(np.sum(pmf)) - 1.0)
    mean1 = float(np.sum(pmf * k_pairs[:, 0]))
    mean2 = float(np.sum(pmf * k_pairs[:, 1]))
    cov12 = float(np.sum(pmf * (k_pairs[:, 0] - mean1) * (k_pairs[:, 1] - mean2)))
    gp_cov_err = abs(cov12 - (mu1 * mu2 / r_test))

    # Test 4: Analytic Eq. 5 mass boundary at M_r = -12.3
    m_cut_sf = 6.174 + 1.098 * 0.243
    m_cut_q  = 6.174 + 1.098 * 0.523

    # Test 5: LGS 3 exact mass-scale check (below 10^6 M_sun under EVERY ELVES/SAGA scale, even ETG ratio!)
    lgs3 = lv[lv["name"] == "LGS 3"].iloc[0]

    return {
        "test1_zero_bias_beta_med_analytic": analytic_med,
        "test1_zero_bias_likelihood_med": grid_med,
        "test1_abs_err": abs(analytic_med - grid_med),
        "test2_near_zero_dist_Smag_SF": s_mag_d0_sf,
        "test2_near_zero_dist_Smag_Q": s_mag_d0_q,
        "test2_near_zero_dist_Sphot_with_SBcut_SF": s_phot_d0_sf,
        "test2_near_zero_dist_Sphot_with_SBcut_Q": s_phot_d0_q,
        "test3a_poisson_limit_abs_err": abs(gp_pois_sum - pois_sum),
        "test3b_gamma_poisson_norm_err": gp_norm_err,
        "test3b_gamma_poisson_cov_analytic": mu1 * mu2 / r_test,
        "test3b_gamma_poisson_cov_exact": cov12,
        "test3b_gamma_poisson_cov_err": gp_cov_err,
        "test4_analytic_Mr12p3_logM_SF": m_cut_sf,
        "test4_analytic_Mr12p3_logM_Q": m_cut_q,
        "test4_delta_logM_Q_minus_SF": m_cut_q - m_cut_sf,
        "test5_LGS3_M_V": float(lgs3["M_V"]),
        "test5_LGS3_logM_lvdb": float(lgs3["logM_lvdb_orig"]),
        "test5_LGS3_logM_elves_lin": float(lgs3["logM_elves_lin"]),
        "test5_LGS3_logM_elves_med_LTG": float(lgs3["logM_elves_med"]),
        "test5_LGS3_logM_elves_med_ETG": float(lgs3["logM_elves_med_dtransETG"]),
        "test5_LGS3_all_matched_below_6": bool(
            max(lgs3["logM_elves_lin"], lgs3["logM_elves_med"], lgs3["logM_elves_med_dtransETG"], lgs3["logM_saga_lin"]) < 6.0
        ),
    }


def compute_saga_distance_scaling(t1, df3, df4):
    """
    Model-independent per-host distance-scaling diagnostic across SAGA DR3 Tables C1, C3, and C4
    (D in [25.00, 40.61] Mpc). Tests whether confirmed counts, Table C1 incompleteness corrections,
    and Table C4 Psat>=0.25 photometric reserves vary with host distance across exact host tertiles.
    """
    t1c = t1.copy()
    for col in ["nsat-G", "nsat-GS", "nsat-Gc", "nsat-GSc", "nsat-GSPc", "Dist"]:
        t1c[col] = pd.to_numeric(t1c[col], errors="coerce")

    c3 = df3.copy()
    c3["is_sf"] = c3["quenched"] == 0
    c3["is_q"] = c3["quenched"] == 1
    ht = t1c[["HOSTID", "Dist", "nsat-G", "nsat-GS", "nsat-Gc", "nsat-GSc", "nsat-GSPc"]].copy()

    for label, cond in [
        ("gold_sf",   (c3["log(M*)"] >= 7.5) & c3["is_sf"]),
        ("gold_q",    (c3["log(M*)"] >= 7.5) & c3["is_q"]),
        ("silv_sf",   (c3["log(M*)"] >= 6.75) & (c3["log(M*)"] < 7.5) & c3["is_sf"]),
        ("silv_q",    (c3["log(M*)"] >= 6.75) & (c3["log(M*)"] < 7.5) & c3["is_q"]),
        ("silv_q_lo", (c3["log(M*)"] >= 6.75) & (c3["log(M*)"] < 7.125) & c3["is_q"]),
        ("silv_q_hi", (c3["log(M*)"] >= 7.125) & (c3["log(M*)"] < 7.5) & c3["is_q"]),
        ("part_sf",   (c3["log(M*)"] >= 6.0) & (c3["log(M*)"] < 6.75) & c3["is_sf"]),
        ("part_q",    (c3["log(M*)"] >= 6.0) & (c3["log(M*)"] < 6.75) & c3["is_q"]),
    ]:
        cnt = c3[cond].groupby("HOSTID").size()
        ht[label] = ht["HOSTID"].map(cnt).fillna(0).astype(int)

    for label, cond in [
        ("c4_q_psat",      (df4["quenched"] == 1)),
        ("c4_sf_psat",     (df4["quenched"] == 0)),
        ("c4_silv_q_psat", (df4["quenched"] == 1) & (df4["log(M*)"] >= 6.75) & (df4["log(M*)"] < 7.5)),
        ("c4_part_q_psat", (df4["quenched"] == 1) & (df4["log(M*)"] < 6.75)),
    ]:
        s = df4[cond].groupby("HOSTID")["Psat"].sum()
        ht[label] = ht["HOSTID"].map(s).fillna(0.0)

    ht["incomp_G"] = ht["nsat-G"] - ht["nsat-Gc"]
    ht["incomp_GS"] = ht["nsat-GS"] - ht["nsat-GSc"]
    ht["incomp_S"] = ht["incomp_GS"] - ht["incomp_G"]

    q33, q67 = np.percentile(ht["Dist"].values, [100.0 / 3.0, 200.0 / 3.0])
    tert_edges = [
        ("near_tertile", 0.0, float(q33)),
        ("mid_tertile",  float(q33), float(q67)),
        ("far_tertile",  float(q67), 100.0),
    ]
    metrics = [
        "gold_sf", "gold_q", "silv_sf", "silv_q", "silv_q_lo", "silv_q_hi",
        "part_sf", "part_q", "incomp_G", "incomp_S", "incomp_GS",
        "c4_q_psat", "c4_silv_q_psat", "c4_part_q_psat",
    ]
    by_metric = {}
    for col in metrics:
        rho, pval = stats.spearmanr(ht["Dist"].values, ht[col].values)
        terts = {}
        for tname, lo, hi in tert_edges:
            sub = ht[(ht["Dist"] >= lo) & (ht["Dist"] < hi)]
            terts[tname] = {
                "n_hosts": int(len(sub)),
                "mean_per_host": float(sub[col].mean()),
                "sum": float(sub[col].sum()),
            }
        by_metric[col] = {
            "spearman_rho": float(rho),
            "spearman_p": float(pval),
            "tertiles": terts,
        }

    # Formal near+mid (<q67) vs far (>=q67) tests on Silver Q
    lo2 = ht[ht["Dist"] < q67]
    hi1 = ht[ht["Dist"] >= q67]
    k1, n1 = int(lo2["silv_q"].sum()), int(len(lo2))
    k2, n2 = int(hi1["silv_q"].sum()), int(len(hi1))
    a1, b1 = int((lo2["silv_q"] >= 1).sum()), int((lo2["silv_q"] == 0).sum())
    a2, b2 = int((hi1["silv_q"] >= 1).sum()), int((hi1["silv_q"] == 0).sum())
    p_pois_2s = float(stats.binomtest(k2, k1 + k2, n2 / (n1 + n2), alternative="two-sided").pvalue)
    p_mwu = float(stats.mannwhitneyu(lo2["silv_q"], hi1["silv_q"], alternative="two-sided").pvalue)
    p_fisher = float(stats.fisher_exact([[a1, b1], [a2, b2]]).pvalue)

    k1_lo = int(lo2["silv_q_lo"].sum())
    k2_lo = int(hi1["silv_q_lo"].sum())
    p_lo_pois = float(stats.binomtest(k2_lo, k1_lo + k2_lo, n2 / (n1 + n2), alternative="two-sided").pvalue)

    return {
        "n_hosts": int(len(ht)),
        "dist_min_Mpc": float(ht["Dist"].min()),
        "dist_max_Mpc": float(ht["Dist"].max()),
        "tertile_cut_q33_Mpc": float(q33),
        "tertile_cut_q67_Mpc": float(q67),
        "by_metric": by_metric,
        "silver_q_far_tertile_drop": {
            "cut_Mpc": float(q67),
            "near_mid_sum": k1, "near_mid_n_hosts": n1, "near_mid_per_host": float(k1 / n1),
            "near_mid_hosts_ge1": a1,
            "far_sum": k2, "far_n_hosts": n2, "far_per_host": float(k2 / n2),
            "far_hosts_ge1": a2,
            "rate_ratio_near_mid_over_far": float((k1 / n1) / max(1e-12, k2 / n2)),
            "exact_poisson_2sided_p": p_pois_2s,
            "mwu_2sided_p": p_mwu,
            "fisher_hosts_ge1_p": p_fisher,
            "bin_675_7125_near_mid_sum": k1_lo,
            "bin_675_7125_far_sum": k2_lo,
            "bin_675_7125_exact_poisson_2sided_p": p_lo_pois,
        },
    }


def run_lg_3d_projection_measured_vel(lv, pos_mw, pos_m31, mass_col="logM_elves_lin", n_view=100000, seed=777):
    """
    3D-to-2D SAGA-cylinder mock observation using ACTUAL MEASURED Galactocentric radial velocities
    (velocity_gsr in Pace LVDB v1.1.3, available for all 26/26 matched-scale HI dwarfs within 4.5 Mpc
    of MW or M31) + M31 radial approach velocity (-109.3 km/s, van der Marel et al. 2012, ApJ 753, 8)
    + isotropic transverse velocity dispersion sigma_perp in {0, 50, 100} km/s.
    """
    sub_lv = lv[(lv["is_hi_ltg"]) & (lv[mass_col] >= 6.0) & (lv[mass_col] < 6.75)].copy()
    pos = sub_lv[["x_h", "y_h", "z_h"]].values
    d_mw = np.linalg.norm(pos - pos_mw[None, :], axis=1)
    d_m31 = np.linalg.norm(pos - pos_m31[None, :], axis=1)
    near_any = (d_mw < 4500.0) | (d_m31 < 4500.0)
    n_near = int(np.sum(near_any))
    n_near_with_vgsr = int(sub_lv.loc[near_any, "velocity_gsr"].notna().sum())

    u_gal = (pos - pos_mw[None, :]) / np.maximum(d_mw[:, None], 1e-6)
    v_gsr = sub_lv["velocity_gsr"].values
    v_rad = np.where(np.isfinite(v_gsr), v_gsr, 0.070 * d_mw)
    v_rad_vec = v_rad[:, None] * u_gal

    ref = np.where(np.abs(u_gal[:, 2:3]) < 0.9, np.array([[0.0, 0.0, 1.0]]), np.array([[1.0, 0.0, 0.0]]))
    e1 = np.cross(u_gal, ref)
    e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(u_gal, e1)

    u_m31 = (pos_m31 - pos_mw) / np.linalg.norm(pos_m31 - pos_mw)
    v_m31_vec = -109.3 * u_m31  # van der Marel et al. (2012), ApJ 753, 8

    out = {
        "mass_col": mass_col,
        "n_view": int(n_view),
        "m31_v_rad_kms": -109.3,
        "n_hi_dwarfs_within_4p5Mpc": n_near,
        "n_with_measured_velocity_gsr": n_near_with_vgsr,
        "by_sigma_perp": {},
    }
    for sigma_perp in [0.0, 50.0, 100.0]:
        rng = np.random.default_rng(seed)
        nhat = rng.normal(size=(n_view, 3))
        nhat /= np.linalg.norm(nhat, axis=1, keepdims=True)

        sp_out = {}
        for hname, hpos, hv_base in [("MW", pos_mw, np.zeros(3)), ("M31", pos_m31, v_m31_vec)]:
            rel = pos - hpos[None, :]
            dist = np.linalg.norm(rel, axis=1)
            mask = (dist > 300.0) & (dist < 4500.0)
            rel_m = rel[mask]
            v_rad_m = v_rad_vec[mask]
            e1_m, e2_m = e1[mask], e2[mask]
            names_m = sub_lv["name"].values[mask]
            vgsr_m = v_gsr[mask]
            dist_m = dist[mask]

            dot = nhat @ rel_m.T
            r2 = np.sum(rel_m ** 2, axis=1)[None, :]
            rproj2 = np.maximum(r2 - dot ** 2, 0.0)
            in_cyl = (rproj2 < 300.0 ** 2)

            dv_rad = nhat @ (v_rad_m - hv_base[None, :]).T
            if sigma_perp > 0.0:
                ne1 = nhat @ e1_m.T
                ne2 = nhat @ e2_m.T
                proj_std = sigma_perp * np.sqrt(ne1 ** 2 + ne2 ** 2)
                dv_tot = dv_rad + rng.normal(0.0, 1.0, size=dv_rad.shape) * proj_std
            else:
                dv_tot = dv_rad

            hit = in_cyl & (np.abs(dv_tot) < 275.0)
            n_hit = np.sum(hit, axis=1)
            p_each = np.mean(hit, axis=0)
            order = np.argsort(-p_each)[:6]
            top_list = [
                {
                    "name": str(names_m[j]),
                    "r3d_kpc": round(float(dist_m[j]), 1),
                    "velocity_gsr_kms": round(float(vgsr_m[j]), 2),
                    "p_cyl": round(float(p_each[j]), 4),
                }
                for j in order
            ]
            sp_out[hname] = {
                "cyl_mean_sf_hi_interloper": float(np.mean(n_hit)),
                "cyl_p_ge1_sf_hi": float(np.mean(n_hit >= 1)),
                "top_hi_contributors": top_list,
            }
        out["by_sigma_perp"][f"sigma_perp_{int(sigma_perp)}"] = sp_out
    return out


def compute_model_free_elves_empirical_test(eh, el_ext, n_boot=10000, seed=2026):
    """
    Non-parametric, model-free host-level Poisson-binomial empirical test on complete ELVES hosts
    (rcover >= 300 kpc: SAGA-matched ELVES-10 and all ELVES-19) with zero Schechter SMF, sigmoid
    fq(M*), Gamma-Poisson, or radial-coverage modeling assumptions.
    """
    hosts_19 = sorted(eh[(eh["rcover"] >= 300.0) & (~eh["Host"].isin(["MW", "M31", "NGC3621"]))]["Host"].tolist())
    hosts_10 = [h for h in SAGA14_ELVES if h in hosts_19]

    rng = np.random.default_rng(seed)
    out = {
        "n_boot": int(n_boot),
        "elves10_hosts": hosts_10,
        "elves19_hosts": hosts_19,
        "results": {},
    }
    for mlo, mhi, btag in [(6.0, 6.75, "60_675"), (6.0, 8.50, "60_850")]:
        out["results"][btag] = {}
        for mode in ["ETG_LTG", "UV"]:
            out["results"][btag][mode] = {}
            for hlbl, hlist in [("ELVES10", hosts_10), ("ELVES19", hosts_19)]:
                p0_list, p1_list, conf_n_list, exp_n_list = [], [], [], []
                for h in hlist:
                    sub = el_ext[(el_ext["Host"] == h) & (el_ext["logMs"] >= mlo) & (el_ext["logMs"] < mhi)]
                    if mode == "ETG_LTG":
                        sf = sub[sub["ETG_bool"] == False]
                    else:
                        sf = sub[(sub["Q_uv"] == 0.0) | (sub["Q_uv"].isna() & (sub["ETG_bool"] == False))]
                    ps = np.where(sf["Conf_bool"].fillna(False).values, 1.0, sf["Psat"].fillna(0.0).values)
                    ps = np.clip(ps, 0.0, 1.0)
                    pmf = np.array([1.0])
                    for p_i in ps:
                        pmf = np.convolve(pmf, [1.0 - p_i, p_i])
                    p0_list.append(float(pmf[0]))
                    p1_list.append(float(pmf[1]) if len(pmf) > 1 else 0.0)
                    conf_n_list.append(int(np.sum(ps >= 0.999)))
                    exp_n_list.append(float(np.sum(ps)))

                p0_arr = np.array(p0_list)
                p1_arr = np.array(p1_list)
                nH = len(hlist)
                mean_p0 = float(np.mean(p0_arr))
                mean_p1 = float(np.mean(p1_arr))
                p00_wr = mean_p0 ** 2
                p00_wor = float((np.sum(p0_arr) ** 2 - np.sum(p0_arr ** 2)) / (nH * (nH - 1)))
                ple1_wr = mean_p0 ** 2 + 2.0 * mean_p0 * mean_p1
                ple1_wor = float(
                    ((np.sum(p0_arr) ** 2 - np.sum(p0_arr ** 2))
                     + 2.0 * (np.sum(p0_arr) * np.sum(p1_arr) - np.sum(p0_arr * p1_arr)))
                    / (nH * (nH - 1))
                )
                idx = rng.integers(0, nH, size=(n_boot, nH))
                b_p0 = p0_arr[idx].mean(axis=1)
                b_p1 = p1_arr[idx].mean(axis=1)
                q_p0 = np.percentile(b_p0, [16.0, 84.0])
                q_p00 = np.percentile(b_p0 ** 2, [16.0, 84.0])
                q_ple1 = np.percentile(b_p0 ** 2 + 2.0 * b_p0 * b_p1, [16.0, 84.0])

                out["results"][btag][mode][hlbl] = {
                    "n_hosts": nH,
                    "mean_expected_n_sf": float(np.mean(exp_n_list)),
                    "n_hosts_zero_confirmed_sf": int(sum(c == 0 for c in conf_n_list)),
                    "p_1host_eq0": mean_p0,
                    "p_1host_eq0_ci68": [float(q_p0[0]), float(q_p0[1])],
                    "p_2host_0_0_wr": float(p00_wr),
                    "p_2host_0_0_wr_ci68": [float(q_p00[0]), float(q_p00[1])],
                    "p_2host_0_0_wor": p00_wor,
                    "p_2host_le1_wr": float(ple1_wr),
                    "p_2host_le1_wr_ci68": [float(q_ple1[0]), float(q_ple1[1])],
                    "p_2host_le1_wor": ple1_wor,
                }
    return out


def compute_host_mks_and_loo_jackknife(t1, df3, eh, el_ext, rad_cov):
    """
    Host K_s luminosity matching summary (SAGA-101 vs. MW, M31, ELVES-14/10/19/28) and
    leave-one-host-out (LOO) jackknife of empirical radial-coverage-corrected f_q and
    lambda_SF in [6.0, 6.75) across ELVES-14, ELVES-10 (rcover>=300), and ELVES-19.
    """
    hosts_19 = sorted(eh[(eh["rcover"] >= 300.0) & (~eh["Host"].isin(["MW", "M31", "NGC3621"]))]["Host"].tolist())
    hosts_10 = [h for h in SAGA14_ELVES if h in hosts_19]
    hosts_28 = sorted(eh[(eh["rcover"] > 0.0) & (~eh["Host"].isin(["MW", "M31", "NGC3621"]))]["Host"].tolist())

    mks_summary = {
        "SAGA101": {
            "n": int(len(t1)),
            "median": float(t1["KsMag"].median()),
            "mean": float(t1["KsMag"].mean()),
            "min": float(t1["KsMag"].min()),
            "max": float(t1["KsMag"].max()),
        }
    }
    for lbl, hlist in [
        ("MW", ["MW"]), ("M31", ["M31"]),
        ("ELVES14", SAGA14_ELVES), ("ELVES10", hosts_10),
        ("ELVES19", hosts_19), ("ELVES28", hosts_28),
    ]:
        sub = eh[eh["Host"].isin(hlist)]["MKs"].values
        mks_summary[lbl] = {
            "n": int(len(sub)),
            "median": float(np.median(sub)),
            "mean": float(np.mean(sub)),
            "min": float(np.min(sub)),
            "max": float(np.max(sub)),
        }

    loo_out = {}
    for lbl, hlist in [("ELVES14", SAGA14_ELVES), ("ELVES10", hosts_10), ("ELVES19", hosts_19)]:
        _, _, esf, eq, csf, cq = build_host_count_matrices(t1, df3, eh, el_ext, rad_cov, hlist, use_uv=False)
        sf_h = esf[:, :2].sum(axis=1)
        q_h = eq[:, :2].sum(axis=1)
        lam_sf_all = float(sf_h.sum() / csf.sum())
        lam_q_all = float(q_h.sum() / cq.sum())
        fq_all = float(lam_q_all / (lam_q_all + lam_sf_all))
        loo_fq, loo_lsf, per_host = [], [], []
        for i, hname in enumerate(hlist):
            m = np.arange(len(hlist)) != i
            ls = float(sf_h[m].sum() / csf[m].sum())
            lq = float(q_h[m].sum() / cq[m].sum())
            fq_i = float(lq / (lq + ls))
            loo_fq.append(fq_i)
            loo_lsf.append(ls)
            per_host.append({"host": hname, "fq_without_host": round(fq_i, 4), "lam_sf_without_host": round(ls, 4)})
        fqs = np.array(loo_fq)
        lsfs = np.array(loo_lsf)
        n = len(hlist)
        jk_se_fq = float(np.sqrt((n - 1.0) / n * np.sum((fqs - fqs.mean()) ** 2)))
        jk_se_lsf = float(np.sqrt((n - 1.0) / n * np.sum((lsfs - lsfs.mean()) ** 2)))
        loo_out[lbl] = {
            "n_hosts": n,
            "empirical_fq_60_675": fq_all,
            "jackknife_se_fq": jk_se_fq,
            "loo_fq_min": float(fqs.min()),
            "loo_fq_max": float(fqs.max()),
            "empirical_lam_sf_60_675": lam_sf_all,
            "jackknife_se_lam_sf": jk_se_lsf,
            "loo_lam_sf_min": float(lsfs.min()),
            "loo_lam_sf_max": float(lsfs.max()),
            "per_host_loo": per_host,
        }

    return {"host_MKs_matching": mks_summary, "elves_loo_jackknife_60_675": loo_out}


def main():
    t0 = time.time()
    print("=== PC-002789 Revised Quantitative Analysis (Matched LG Mass Scale + Validated Gold+ELVES + SAGA Audit) ===")
    t1, df3, df4, eh, e9, el_ext, lv_raw = load_all_data()
    dms = t1["DistMod"].values

    # 1. Calibrate matched stellar-mass scales & Local Group census (Points 1 & 2)
    mass_cal = calibrate_mass_scales(e9, el_ext, lv_raw)
    lv, pos_mw, pos_m31 = add_matched_mass_columns_to_lvdb(lv_raw, mass_cal)
    lg_census = compute_lg_census_all_scales(lv, e9)
    print(f"  [Mass Scale] ELVES median M/L_V (4.83): ETG={mass_cal['elves_ext_MLV']['ETG_med_483']:.3f}, "
          f"LTG={mass_cal['elves_ext_MLV']['LTG_med_483']:.3f} | "
          f"LG [6.0,6.75) elves_lin: MW {lg_census['logM_elves_lin']['60_675']['MW']['n_sf_sb']}/{lg_census['logM_elves_lin']['60_675']['MW']['n_sb']} SB, "
          f"M31 {lg_census['logM_elves_lin']['60_675']['M31']['n_sf_sb']}/{lg_census['logM_elves_lin']['60_675']['M31']['n_sb']} SB "
          f"({lg_census['logM_elves_lin']['60_675']['LG']['n_sf_all']}/{lg_census['logM_elves_lin']['60_675']['LG']['n_all']} all)")

    # 2. Empirical photometric & radial coverage calibrations
    elv_phot, rfib_rel, rfib_sep, zfail, rad_cov = calibrate_empirical_relations(df3, df4, el_ext, delta_sb_zp=0.0)
    elv_phot_sm, _, _, _, _ = calibrate_empirical_relations(df3, df4, el_ext, delta_sb_zp=0.0, use_saga_mass=True)

    # 3. Audit SAGA DR3 forward selection model against SAGA III Table C.5 + MC convergence (Point 3)
    conv_mc = []
    orig_audit = rev_audit = None
    for n_mc in [10000, 50000, 200000, 1000000]:
        bk = simulate_saga_selection_bank(dms, elv_phot, rfib_rel, n_mc=n_mc, sigma_logm=0.20, seed=42)
        orig_res, rev_res = calibrate_and_audit_saga_selection(bk, zfail, df3)
        conv_mc.append({
            "N_mc": n_mc,
            "orig_S_eff_SF_60_675": orig_res[4]["S_eff_SF_60_675"],
            "orig_S_eff_Q_60_675": orig_res[4]["S_eff_Q_60_675"],
            "orig_odds_60_675": orig_res[4]["odds_ratio_60_675"],
            "orig_C5_bin2_Q": orig_res[1][2]["S_spec_given_cat_Q"],
            "rev_S_eff_SF_60_675": rev_res[4]["S_eff_SF_60_675"],
            "rev_S_eff_Q_60_675": rev_res[4]["S_eff_Q_60_675"],
            "rev_odds_60_675": rev_res[4]["odds_ratio_60_675"],
            "rev_C5_bin2_Q": rev_res[1][2]["S_spec_given_cat_Q"],
            "S_phot_SF_60_6375": orig_res[1][0]["S_phot_SF"],
            "S_phot_Q_60_6375": orig_res[1][0]["S_phot_Q"],
        })
        if n_mc == 200000:
            orig_audit, rev_audit = orig_res, rev_res
        print(f"  [Sel Audit N={n_mc:7d}] orig: bin2Q={orig_res[1][2]['S_spec_given_cat_Q']:.3f} (vs 0.045), odds={orig_res[4]['odds_ratio_60_675']:.1f}x | "
              f"rev: bin2Q={rev_res[1][2]['S_spec_given_cat_Q']:.3f}, bin1Q={rev_res[1][1]['S_spec_given_cat_Q']:.3f} (vs 0.026), odds={rev_res[4]['odds_ratio_60_675']:.1f}x")

    # Also test revised selection on SAGA-Eq5-aligned ELVES + separate SF/Q r_fiber
    bk_sm = simulate_saga_selection_bank(dms, elv_phot_sm, rfib_rel, n_mc=200000, sigma_logm=0.20, seed=42, rfib_sep=rfib_sep)
    _, rev_sm_audit = calibrate_and_audit_saga_selection(bk_sm, zfail, df3)
    emp_comp = compute_empirical_saga_vs_elves_completeness(df3, eh, el_ext, rad_cov)

    # 4. Build host count matrices (including ELVES-14 harmonized onto SAGA Eq. 5 mass scale)
    all28 = eh[~eh["Host"].isin(["MW", "M31", "NGC3621"]) & (eh["rcover"] > 0)]["Host"].tolist()
    rc300_19 = eh[(~eh["Host"].isin(["MW", "M31", "NGC3621"])) & (eh["rcover"] >= 300)]["Host"].tolist()
    saga10_300 = eh[eh["Host"].isin(SAGA14_ELVES) & (eh["rcover"] >= 300)]["Host"].tolist()

    el_ext_saga = el_ext.copy()
    sg_off = mass_cal["saga_eq5_on_elves_gr"]
    fallback_m = el_ext_saga["logMs"] + np.where(el_ext_saga["ETG_bool"] == True, sg_off["ETG_med_offset_dex"], sg_off["LTG_med_offset_dex"])
    el_ext_saga["logMs_saga_filled"] = el_ext_saga["logMs_saga_eq5"].fillna(fallback_m)

    saga_sf, saga_q, elv14_sf, elv14_q, c14_sf, c14_q = build_host_count_matrices(t1, df3, eh, el_ext, rad_cov, SAGA14_ELVES, use_uv=False)
    _, _, elv10_sf, elv10_q, c10_sf, c10_q = build_host_count_matrices(t1, df3, eh, el_ext, rad_cov, saga10_300, use_uv=False)
    _, _, elv14uv_sf, elv14uv_q, _, _ = build_host_count_matrices(t1, df3, eh, el_ext, rad_cov, SAGA14_ELVES, use_uv=True)
    _, _, elv14sm_sf, elv14sm_q, _, _ = build_host_count_matrices(t1, df3, eh, el_ext_saga, rad_cov, SAGA14_ELVES, use_uv=False, mass_col="logMs_saga_filled")
    _, _, elv28_sf, elv28_q, c28_sf, c28_q = build_host_count_matrices(t1, df3, eh, el_ext, rad_cov, all28, use_uv=False)
    _, _, elv19_sf, elv19_q, c19_sf, c19_q = build_host_count_matrices(t1, df3, eh, el_ext, rad_cov, rc300_19, use_uv=False)

    # Published SAGA III Table C.5 Gold completeness tensor (zero unvalidated forward model!)
    T_c5gold_sf = np.zeros((101, 6, 7)); T_c5gold_q = np.zeros((101, 6, 7))
    T_c5gold_sf[:, 4, 5] = SAGA_C5_GOLD_COMP["SF_75_85"]
    T_c5gold_sf[:, 5, 6] = SAGA_C5_GOLD_COMP["SF_85_105"]
    T_c5gold_q[:,  4, 5] = SAGA_C5_GOLD_COMP["Q_75_85"]
    T_c5gold_q[:,  5, 6] = SAGA_C5_GOLD_COMP["Q_85_105"]
    T_c5gold = {"SF": T_c5gold_sf, "Q": T_c5gold_q}

    # 5. Convergence Table 2: Primary Validated Hierarchical DE-MCMC (SAGA Table-C.5 Gold + ELVES-14)
    conv_mcmc = []
    fid_sum = fid_draws = None
    for n_st in [1000, 2000, 4000, 8000]:
        sm, dr = run_hierarchical_mcmc(
            saga_sf, saga_q, T_c5gold["SF"], T_c5gold["Q"],
            elv14_sf, elv14_q, c14_sf, c14_q,
            mode="saga_gold_elves", model="sigmoid", disp_mode="shared_host",
            n_walkers=32, n_steps=n_st, seed=101,
        )
        conv_mcmc.append({
            "n_steps": n_st, "max_rhat": sm["max_rhat"], "tau_max": sm["tau_max"], "ess_min": sm["ess_min"],
            "fq_60_675_med": sm["fq_60_675"]["med"],
            "fq_60_675_lo68": sm["fq_60_675"]["lo68"], "fq_60_675_hi68": sm["fq_60_675"]["hi68"],
            "lam_sf_60_675_med": sm["lam_sf_60_675"]["med"],
            "disp_r_nb_med": sm["disp_r_nb"]["med"],
        })
        if n_st == 4000:
            fid_sum, fid_draws = sm, dr
        print(f"  [Conv MCMC steps={n_st:5d}] Rhat={sm['max_rhat']:.4f}, tau={sm['tau_max']:.1f}, "
              f"fq={sm['fq_60_675']['med']:.4f} [{sm['fq_60_675']['lo68']:.4f},{sm['fq_60_675']['hi68']:.4f}], "
              f"lam_SF={sm['lam_sf_60_675']['med']:.3f}, r={sm['disp_r_nb']['med']:.2f}")

    # 6. Full Suite of Validated + Explicitly Labeled Unvalidated Exploratory MCMC Runs (4000 steps)
    mcmc_runs = {"saga_gold_elves14_sigmoid": fid_sum}
    all_draws = {"saga_gold_elves14_sigmoid": fid_draws}
    run_specs = [
        # Validated models (zero unvalidated SAGA low-mass selection assumptions)
        ("saga_gold_elves14_binned",          "saga_gold_elves",       "binned",  "shared_host",   T_c5gold,      elv14_sf,   elv14_q,   c14_sf, c14_q, 0.50),
        ("saga_gold_elves14_sep_gamma",       "saga_gold_elves",       "sigmoid", "separate_sf_q", T_c5gold,      elv14_sf,   elv14_q,   c14_sf, c14_q, 0.50),
        ("saga_gold_elves28_sigmoid",         "saga_gold_elves",       "sigmoid", "shared_host",   T_c5gold,      elv28_sf,   elv28_q,   c28_sf, c28_q, 0.50),
        ("saga_gold_elves14uv_sigmoid",       "saga_gold_elves",       "sigmoid", "shared_host",   T_c5gold,      elv14uv_sf, elv14uv_q, c14_sf, c14_q, 0.50),
        ("saga_gold_elves14_sagamass_sig",    "saga_gold_elves",       "sigmoid", "shared_host",   T_c5gold,      elv14sm_sf, elv14sm_q, c14_sf, c14_q, 0.50),
        ("saga_gold_elves10_300kpc_sig",      "saga_gold_elves",       "sigmoid", "shared_host",   T_c5gold,      elv10_sf,   elv10_q,   c10_sf, c10_q, 0.50),
        ("elves14_only_sigmoid",              "elves_only",            "sigmoid", "shared_host",   T_c5gold,      elv14_sf,   elv14_q,   c14_sf, c14_q, 0.50),
        ("elves14_only_binned",               "elves_only",            "binned",  "shared_host",   T_c5gold,      elv14_sf,   elv14_q,   c14_sf, c14_q, 0.50),
        ("elves14_only_sep_gamma",            "elves_only",            "sigmoid", "separate_sf_q", T_c5gold,      elv14_sf,   elv14_q,   c14_sf, c14_q, 0.50),
        ("elves14uv_only_sigmoid",            "elves_only",            "sigmoid", "shared_host",   T_c5gold,      elv14uv_sf, elv14uv_q, c14_sf, c14_q, 0.50),
        ("elves28_only_sigmoid",              "elves_only",            "sigmoid", "shared_host",   T_c5gold,      elv28_sf,   elv28_q,   c28_sf, c28_q, 0.50),
        ("elves19_300kpc_sigmoid",            "elves_only",            "sigmoid", "shared_host",   T_c5gold,      elv19_sf,   elv19_q,   c19_sf, c19_q, 0.50),
        # Explicitly UNVALIDATED exploratory sensitivity checks using full SAGA forward selection
        ("unvalidated_full_saga_orig_e14",    "joint_full_unvalidated","sigmoid", "shared_host",   orig_audit[2], elv14_sf,   elv14_q,   c14_sf, c14_q, 0.50),
        ("unvalidated_full_saga_rev_e14",     "joint_full_unvalidated","sigmoid", "shared_host",   rev_audit[2],  elv14_sf,   elv14_q,   c14_sf, c14_q, 0.50),
        ("unvalidated_saga_only_rev_sig",     "saga_only_unvalidated", "sigmoid", "shared_host",   rev_audit[2],  elv14_sf,   elv14_q,   c14_sf, c14_q, 0.50),
    ]
    for idx_r, (key, mode, model, dmode, T_use, esf, eq, csf, cq, ssig) in enumerate(run_specs):
        sm, dr = run_hierarchical_mcmc(
            saga_sf, saga_q, T_use["SF"], T_use["Q"],
            esf, eq, csf, cq, mode=mode, model=model, disp_mode=dmode,
            n_walkers=32, n_steps=4000, seed=102 + idx_r, sel_sys_sigma=ssig,
        )
        mcmc_runs[key] = sm
        all_draws[key] = dr
        tag = "VALID" if sm["validated_low_mass"] else "UNVAL"
        print(f"  [MCMC {tag} {key:32s}] fq={sm['fq_60_675']['med']:.3f} [{sm['fq_60_675']['lo68']:.3f},{sm['fq_60_675']['hi68']:.3f}] "
              f"| lam_SF={sm['lam_sf_60_675']['med']:.3f} | r={sm['disp_r_nb']['med']:.2f} | Rhat={sm['max_rhat']:.4f}")

    # 7. Convergence Table 3: Matched-Scale 3D->2D LG Projection (Point 2)
    conv_proj = []
    fid_proj = None
    for nv in [5000, 20000, 100000, 500000]:
        pr = run_lg_3d_projection(lv, pos_mw, pos_m31, mass_col="logM_elves_lin", n_view=nv, sigma_v=100.0, seed=2026)
        conv_proj.append({
            "N_view": nv,
            "MW_cyl_sf_hi": pr["MW"]["cyl_mean_sf_hi"],
            "MW_cyl_sf_active": pr["MW"]["cyl_mean_sf_active"],
            "MW_p_ge1_hi": pr["MW"]["cyl_p_ge1_sf_hi"],
            "M31_cyl_sf_hi": pr["M31"]["cyl_mean_sf_hi"],
            "M31_cyl_sf_active": pr["M31"]["cyl_mean_sf_active"],
            "M31_p_ge1_hi": pr["M31"]["cyl_p_ge1_sf_hi"],
        })
        if nv == 100000:
            fid_proj = pr
    proj_by_scale = {
        sc: run_lg_3d_projection(lv, pos_mw, pos_m31, mass_col=sc, n_view=100000, sigma_v=100.0, seed=2026)
        for sc in ["logM_elves_lin", "logM_elves_med", "logM_elves_med_dtransETG",
                   "logM_elves_c22lg", "logM_saga_lin", "logM_saga_med", "logM_lvdb_orig"]
    }
    proj_sigv = {
        f"sigma_v_{int(sv)}": run_lg_3d_projection(lv, pos_mw, pos_m31, mass_col="logM_elves_lin", n_view=100000, sigma_v=sv, seed=2026)
        for sv in [0.0, 50.0, 100.0, 150.0]
    }
    lg_scatter_mc = run_lg_mass_scatter_mc(lv, pos_mw, pos_m31, mass_cal, n_census=20000, n_view=100000, sigma_v=100.0, seed=777)

    field_int = compute_field_interloper_analytic()
    pp_keys = [
        "saga_gold_elves14_sigmoid", "saga_gold_elves14_binned", "saga_gold_elves14_sep_gamma",
        "saga_gold_elves28_sigmoid", "saga_gold_elves14uv_sigmoid", "saga_gold_elves14_sagamass_sig",
        "saga_gold_elves10_300kpc_sig", "elves14_only_sigmoid", "elves14_only_binned",
        "elves14_only_sep_gamma", "elves14uv_only_sigmoid", "elves28_only_sigmoid",
        "elves19_300kpc_sigmoid", "unvalidated_full_saga_orig_e14", "unvalidated_full_saga_rev_e14",
    ]
    pp_tests = {
        k: posterior_predictive_lg_tests(all_draws[k], rad_cov, lg_census, disp_mode=mcmc_runs[k]["disp_mode"])
        for k in pp_keys
    }

    host_rad = host_property_and_radial_tests(t1, df3, df4, eh, el_ext)
    cat_diag = compute_catalog_diagnostics(t1, df3, df4, eh, el_ext)
    lim_tests = run_limiting_case_tests(t1, elv_phot, rfib_rel, lv)
    saga_dist_scale = compute_saga_distance_scaling(t1, df3, df4)
    proj_meas_vel = run_lg_3d_projection_measured_vel(lv, pos_mw, pos_m31, mass_col="logM_elves_lin", n_view=100000, seed=777)
    mf_elves_test = compute_model_free_elves_empirical_test(eh, el_ext, n_boot=10000, seed=2026)
    mks_and_loo = compute_host_mks_and_loo_jackknife(t1, df3, eh, el_ext, rad_cov)

    results = {
        "runtime_sec": round(time.time() - t0, 2),
        "mass_scale_calibration": mass_cal,
        "lg_census_all_scales": lg_census,
        "catalog_diagnostics": cat_diag,
        "empirical_calibration": {
            "elves_photometry": elv_phot,
            "saga_rfiber_relation": rfib_rel,
            "saga_rfiber_separate": rfib_sep,
            "saga_zfail_mle_c3_vs_c4": zfail,
            "elves_radial_coverage": rad_cov,
            "saga_c5_gold_completeness": SAGA_C5_GOLD_COMP,
        },
        "saga_selection_audit_unvalidated": {
            "status": "UNVALIDATED_EXPLORATORY",
            "reason": "Neither the original C3/C4-anchored model (predicting 0.152 vs Table C.5 0.045 +/- 0.015 in [6.750, 7.125) Q) nor the revised binomial-deviance refit (predicting ~0.07 vs 0.045 and ~0.008 vs 0.026 in [6.375, 6.750) Q while hitting boundary slopes k_t=8, r50_sf=24 and shifting Participation median r_o brightward) reproduces all SAGA III Table C.5 targets within stated uncertainties without overfitting, and the extrapolated [6.0, 6.75) SF/Q odds ratio varies by >3x across calibrations.",
            "original_c3c4_anchored": {
                "params": orig_audit[0], "table": orig_audit[1],
                "validation_photometry": orig_audit[3], "summary": orig_audit[4],
            },
            "revised_binom_deviance": {
                "params": rev_audit[0], "table": rev_audit[1],
                "validation_photometry": rev_audit[3], "summary": rev_audit[4],
            },
            "revised_binom_deviance_sagamass_seprfib": {
                "params": rev_sm_audit[0], "table": rev_sm_audit[1],
                "validation_photometry": rev_sm_audit[3], "summary": rev_sm_audit[4],
            },
            "empirical_saga_c3_vs_elves": emp_comp,
            "per_host_distance_scaling": saga_dist_scale,
        },
        "mcmc_results": mcmc_runs,
        "lg_3d_projection": {
            "fiducial_elves_lin_100k_sig100": fid_proj,
            "by_mass_scale": proj_by_scale,
            "sigma_v_sensitivity_elves_lin": proj_sigv,
            "measured_velocity_elves_lin": proj_meas_vel,
            "mass_scatter_marginalized_mc": lg_scatter_mc,
            "field_interloper_analytic": field_int,
        },
        "posterior_predictive_lg_tests": pp_tests,
        "model_free_elves_empirical_test": mf_elves_test,
        "host_mks_and_loo_jackknife": mks_and_loo,
        "host_and_radial_tests": host_rad,
        "convergence_tables": {
            "mc_selection_audit": conv_mc,
            "primary_mcmc_steps": conv_mcmc,
            "lg_projection_views_matched": conv_proj,
        },
        "limiting_case_tests": lim_tests,
    }

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved complete revised results to {OUT_JSON} in {results['runtime_sec']}s")


if __name__ == "__main__":
    main()

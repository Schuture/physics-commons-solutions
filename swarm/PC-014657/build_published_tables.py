#!/usr/bin/env python3
"""
Compile and cross-verify published CMIP5/CMIP6 forcing, feedback, cloud-regime,
and historical-warming datasets into clean CSVs for PC-014657.

All source values come directly from opened peer-reviewed papers and public
GitHub repositories:
- Zelinka et al. (2023, ACP, 10.5194/acp-23-8879-2023) Tables 1 & 2
- Smith et al. (2020, ACP, 10.5194/acp-20-9591-2020) Tables 5, 6, & S6
- Zelinka et al. (2020, GRL) GitHub mzelinka/cmip56_forcing_feedback_ecs
- Zelinka et al. (2022) / WCRP GitHub mzelinka/assessed-cloud-fbks
- Smith GitHub chrisroadmap/cmip5-cmip6-forcing & CMIP5_CMIP6_FaIR_gsat_data
- Lutsko GitHub nicklutsko/Cloud_Adjustments_Feedbacks
"""
import os
import json
import urllib.request
import numpy as np
import pandas as pd

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)
CACHE_DIR = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".tmp", "clouds"))

# ---------------------------------------------------------------------------
# 1. Institutional Model Genealogy (CMIP5 & CMIP6)
#    Grouped by shared atmospheric physics / cloud microphysics lineages
#    (Knutti et al. 2013; Brunner et al. 2020; Zelinka et al. 2020)
# ---------------------------------------------------------------------------
MODEL_FAMILY = {
    # UK Met Office UM / HadGEM / ACCESS / KACE lineage
    "HadGEM2-A": "MetOffice-UM", "HadGEM2-ES": "MetOffice-UM",
    "ACCESS1-0": "MetOffice-UM", "ACCESS1-3": "MetOffice-UM",
    "HadGEM3-GC31-LL": "MetOffice-UM", "HadGEM3-GC31-MM": "MetOffice-UM",
    "UKESM1-0-LL": "MetOffice-UM", "ACCESS-CM2": "MetOffice-UM",
    "ACCESS-ESM1-5": "MetOffice-UM", "KACE-1-0-G": "MetOffice-UM",
    # NCAR CAM / CESM / NorESM / TaiESM / E3SM / CMCC / SAM0 / CIESM lineage
    # Note: E3SM diverged from CAM5; CESM2/NorESM2/TaiESM1 share CAM6/CAM5 lineage.
    # We keep primary atmospheric physics family and also test stricter CAM-superfamily!
    "CCSM4": "NCAR-CAM", "NorESM1-M": "NCAR-CAM",
    "CESM2": "NCAR-CAM", "CESM2-FV2": "NCAR-CAM", "CESM2-WACCM": "NCAR-CAM",
    "CESM2-WACCM-FV2": "NCAR-CAM", "NorESM2-LM": "NCAR-CAM",
    "NorESM2-MM": "NCAR-CAM", "NorCPM1": "NCAR-CAM",
    "TaiESM1": "NCAR-CAM", "SAM0-UNICON": "NCAR-CAM", "CIESM": "NCAR-CAM",
    "CMCC-CM2-SR5": "NCAR-CAM", "CMCC-ESM2": "NCAR-CAM",
    "E3SM-1-0": "DOE-E3SM", "E3SM-2-0": "DOE-E3SM",
    # GFDL AM3/AM4
    "GFDL-CM3": "GFDL", "GFDL-ESM2G": "GFDL", "GFDL-ESM2M": "GFDL",
    "GFDL-CM4": "GFDL", "GFDL-ESM4": "GFDL",
    # CNRM / CERFACS ARPEGE
    "CNRM-CM5": "CNRM", "CNRM-CM6-1": "CNRM", "CNRM-CM6-1-HR": "CNRM",
    "CNRM-ESM2-1": "CNRM",
    # IPSL LMDZ
    "IPSL-CM5A-LR": "IPSL", "IPSL-CM5A-MR": "IPSL", "IPSL-CM5B-LR": "IPSL",
    "IPSL-CM6A-LR": "IPSL", "IPSL-CM6A-LR-INCA": "IPSL", "IPSL-CM5A2-INCA": "IPSL",
    # CCCma CanAM/CanESM
    "CanESM2": "CCCma", "CanAM4": "CCCma", "CanESM5": "CCCma",
    # MIROC
    "MIROC5": "MIROC", "MIROC-ESM": "MIROC", "MIROC6": "MIROC", "MIROC-ES2L": "MIROC",
    # MRI
    "MRI-CGCM3": "MRI", "MRI-ESM2-0": "MRI",
    # MPI / ECHAM / AWI / NESM / CAMS
    "MPI-ESM-LR": "MPI-ECHAM", "MPI-ESM-MR": "MPI-ECHAM", "MPI-ESM-P": "MPI-ECHAM",
    "MPI-ESM1-2-LR": "MPI-ECHAM", "MPI-ESM1-2-HR": "MPI-ECHAM",
    "MPI-ESM-1-2-HAM": "MPI-ECHAM", "AWI-CM-1-1-MR": "MPI-ECHAM",
    "NESM3": "MPI-ECHAM", "CAMS-CSM1-0": "MPI-ECHAM",
    # GISS
    "GISS-E2-H": "GISS", "GISS-E2-R": "GISS",
    "GISS-E2-1-G": "GISS", "GISS-E2-1-G-p1": "GISS", "GISS-E2-1-G-p3": "GISS",
    "GISS-E2-1-H": "GISS", "GISS-E2-2-G": "GISS", "GISS-E2-2-H": "GISS",
    # BCC
    "bcc-csm1-1": "BCC", "bcc-csm1-1-m": "BCC", "BCC-CSM2-MR": "BCC", "BCC-ESM1": "BCC",
    # EC-Earth / IFS
    "EC-Earth3": "EC-Earth", "EC-Earth3-Veg": "EC-Earth",
    "EC-Earth3-Veg-LR": "EC-Earth", "EC-Earth3-AerChem": "EC-Earth", "EC-Earth3-CC": "EC-Earth",
    # FGOALS / CAS
    "FGOALS-s2": "CAS-FGOALS", "FGOALS-g2": "CAS-FGOALS",
    "FGOALS-g3": "CAS-FGOALS", "FGOALS-f3-L": "CAS-FGOALS",
    # CSIRO
    "CSIRO-Mk3-6-0": "CSIRO",
    # INM
    "inmcm4": "INM", "INM-CM4-8": "INM", "INM-CM5-0": "INM",
    # IITM
    "IITM-ESM": "IITM",
}

# ---------------------------------------------------------------------------
# 2. Zelinka et al. (2023, ACP) Tables 1 (CMIP5) and 2 (CMIP6)
#    Exact values transcribed from PDF page 12 (8890) and verified against
#    published Multi-Model Mean and 1-sigma!
# ---------------------------------------------------------------------------
Z23_COLS = [
    "model", "variant", "has_af_diag",
    "SW_ARI_scat", "SW_ARI_abs", "SW_ARI_sum",
    "SW_ACI_scat", "SW_ACI_abs", "SW_ACI_amt", "SW_ACI_sum", "SW_tot",
    "LW_ARI", "LW_ACI", "LW_tot",
    "Net_ARI", "Net_ACI", "Net_tot"
]

Z23_CMIP5_ROWS = [
    ("CSIRO-Mk3-6-0", "r1i1p1", False, -1.13, 0.49, -0.64, -0.76,  0.08,  0.00, -0.68, -1.33, -0.06, -0.21, -0.27, -0.70, -0.89, -1.59),
    ("CanESM2",       "r1i1p1", False, -0.58, 0.17, -0.41, -0.52,  0.01, -0.01, -0.51, -0.91,  0.06, -0.04,  0.02, -0.35, -0.55, -0.90),
    ("FGOALS-s2",     "r1i1p1", False, -0.77, 0.20, -0.57,  0.11,  0.01,  0.02,  0.14, -0.42,  0.05, -0.06, -0.01, -0.52,  0.08, -0.44),
    ("GFDL-CM3",      "r1i1p1", False, -0.91, 0.41, -0.50, -1.00, -0.04, -0.13, -1.17, -1.66,  0.02,  0.02,  0.04, -0.48, -1.15, -1.63),
    ("HadGEM2-A",     "r1i1p1", False, -0.53, 0.26, -0.27, -0.99,  0.06, -0.13, -1.06, -1.33,  0.07, -0.05,  0.02, -0.20, -1.11, -1.31),
    ("IPSL-CM5A-LR",  "r1i1p1", False, -0.66, 0.28, -0.38, -0.23, -0.01,  0.13, -0.11, -0.48, -0.05, -0.22, -0.27, -0.43, -0.33, -0.76),
    ("MIROC5",        "r1i1p1", False, -0.66, 0.16, -0.50, -0.93, -0.01, -0.28, -1.22, -1.72,  0.13,  0.27,  0.40, -0.37, -0.95, -1.32),
    ("MPI-ESM-LR",    "r1i1p1", False, -0.71, 0.49, -0.22,  0.10, -0.08, -0.01,  0.00, -0.22, -0.07, -0.10, -0.17, -0.29, -0.10, -0.39),
    ("MPI-ESM-LR",    "r1i1p2", False, -1.15, 0.68, -0.47,  0.13, -0.07,  0.04,  0.11, -0.36, -0.12, -0.17, -0.29, -0.59, -0.06, -0.65),
    ("MRI-CGCM3",     "r1i1p1", False, -0.11, 0.12,  0.01, -1.79, -0.09, -0.23, -2.12, -2.11,  0.03,  0.95,  0.98,  0.04, -1.17, -1.13),
    ("NorESM1-M",     "r1i1p1", False, -0.63, 0.29, -0.34, -0.80,  0.03,  0.18, -0.59, -0.93,  0.04, -0.17, -0.13, -0.30, -0.76, -1.06),
    ("bcc-csm1-1",    "r1i1p1", False, -0.93, 0.23, -0.71,  0.23,  0.01,  0.03,  0.26, -0.44, -0.01, -0.05, -0.06, -0.72,  0.21, -0.51),
]
# Note: in CMIP5, FGOALS-s2, MPI-ESM-LR, bcc-csm1-1 did NOT include aerosol indirect effects!
CMIP5_NO_AIE = {"FGOALS-s2", "MPI-ESM-LR", "bcc-csm1-1"}

Z23_CMIP6_ROWS = [
    ("ACCESS-CM2",        "r1i1p1f1", False, -0.84, 0.42, -0.42, -0.82, -0.01, -0.13, -0.96, -1.37, 0.17,  0.04,  0.21, -0.25, -0.92, -1.17),
    ("ACCESS-ESM1-5",     "r1i1p1f1", False, -0.44, 0.28, -0.16, -1.04,  0.05, -0.13, -1.12, -1.28, 0.09, -0.02,  0.07, -0.07, -1.14, -1.21),
    ("BCC-ESM1",          "r1i1p1f1", False, -1.13, 0.30, -0.83, -0.62, -0.09, -0.09, -0.79, -1.62, 0.03,  0.06,  0.09, -0.80, -0.73, -1.53),
    ("CESM2",             "r1i1p1f1", False, -0.26, 0.50,  0.23, -1.80,  0.04, -0.00, -1.76, -1.53, 0.09,  0.10,  0.19,  0.32, -1.66, -1.34),
    ("CNRM-CM6-1",        "r1i1p1f2", True,  -0.65, 0.29, -0.36, -0.83, -0.07,  0.05, -0.85, -1.20, 0.05, -0.05,  0.00, -0.31, -0.90, -1.21),
    ("CNRM-ESM2-1",       "r1i1p1f2", True,  -0.44, 0.25, -0.19, -0.53, -0.06, -0.03, -0.62, -0.81, 0.03, -0.02,  0.01, -0.16, -0.64, -0.80),
    ("CanESM5",           "r1i1p2f1", True,  -0.64, 0.76,  0.12, -0.91,  0.08, -0.14, -0.98, -0.86, 0.04, -0.08, -0.04,  0.16, -1.06, -0.90),
    ("GFDL-CM4",          "r1i1p1f1", True,  -0.68, 0.59, -0.09, -0.55,  0.00, -0.09, -0.64, -0.73, 0.05, -0.06, -0.01, -0.04, -0.70, -0.74),
    ("GFDL-ESM4",         "r1i1p1f1", True,  -0.68, 0.77,  0.09, -0.59,  0.01, -0.06, -0.64, -0.55, 0.00, -0.17, -0.17,  0.09, -0.81, -0.72),
    ("GISS-E2-1-G",       "r1i1p1f1", False, -0.94, 0.27, -0.67,  0.07,  0.02, -0.95, -0.86, -1.53, 0.12,  0.10,  0.22, -0.55, -0.76, -1.31),
    ("GISS-E2-1-G",       "r1i1p1f2", False, -0.88, 0.20, -0.68,  0.07,  0.03, -0.84, -0.74, -1.42, 0.06,  0.10,  0.16, -0.62, -0.64, -1.26),
    ("GISS-E2-1-G",       "r1i1p3f1", False, -0.99, 0.24, -0.75, -0.23, -0.01, -0.07, -0.30, -1.05, 0.12, -0.05,  0.07, -0.63, -0.35, -0.98),
    ("HadGEM3-GC31-LL",   "r1i1p1f3", False, -0.83, 0.42, -0.41, -0.78, -0.01, -0.07, -0.86, -1.26, 0.12, -0.00,  0.12, -0.29, -0.86, -1.15),
    ("IPSL-CM6A-LR-INCA", "r1i1p1f1", False, -0.69, 0.20, -0.49, -0.29, -0.01,  0.03, -0.28, -0.77, 0.02, -0.07, -0.05, -0.47, -0.35, -0.82),
    ("IPSL-CM6A-LR",      "r1i1p1f1", False, -0.63, 0.23, -0.40, -0.27, -0.01,  0.09, -0.19, -0.59, 0.00, -0.07, -0.07, -0.40, -0.26, -0.66),
    ("IPSL-CM6A-LR",      "r2i1p1f1", False, -0.63, 0.23, -0.40, -0.28, -0.01,  0.02, -0.28, -0.68, -0.03, -0.08, -0.11, -0.43, -0.36, -0.79),
    ("IPSL-CM6A-LR",      "r3i1p1f1", False, -0.63, 0.24, -0.39, -0.25, -0.02,  0.10, -0.16, -0.56, -0.02, -0.05, -0.07, -0.41, -0.21, -0.62),
    ("IPSL-CM6A-LR",      "r4i1p1f1", False, -0.63, 0.23, -0.40, -0.28, -0.01,  0.03, -0.26, -0.66, 0.00, -0.07, -0.07, -0.40, -0.33, -0.73),
    ("MIROC6",            "r11i1p1f1", False,-0.47, 0.12, -0.35, -1.13, -0.09, -0.03, -1.24, -1.59, 0.11,  0.41,  0.52, -0.24, -0.83, -1.07),
    ("MIROC6",            "r1i1p1f1", False, -0.48, 0.13, -0.35, -1.13, -0.08, -0.01, -1.22, -1.58, 0.10,  0.36,  0.46, -0.25, -0.86, -1.11),
    ("MPI-ESM-1-2-HAM",   "r1i1p1f1", True,  -0.26, 0.28,  0.01, -1.33,  0.03, -0.24, -1.54, -1.53, 0.05,  0.10,  0.15,  0.06, -1.44, -1.38),
    ("MRI-ESM2-0",        "r1i1p1f1", True,  -0.76, 0.27, -0.48, -1.73, -0.12, -0.38, -2.23, -2.71, 0.01,  1.48,  1.49, -0.47, -0.75, -1.22),
    ("NorESM2-LM",        "r1i1p1f1", True,  -0.43, 0.30, -0.13, -1.16, -0.00, -0.10, -1.27, -1.39, 0.07,  0.14,  0.21, -0.06, -1.13, -1.19),
    ("NorESM2-LM",        "r1i1p2f1", True,  -0.45, 0.31, -0.14, -1.32,  0.01, -0.19, -1.50, -1.64, 0.09,  0.16,  0.25, -0.05, -1.34, -1.39),
    ("NorESM2-MM",        "r1i1p1f1", True,  -0.42, 0.32, -0.10, -1.19,  0.02, -0.17, -1.34, -1.44, 0.11,  0.04,  0.15,  0.01, -1.30, -1.29),
    ("UKESM1-0-LL",       "r1i1p1f4", True,  -0.76, 0.48, -0.28, -0.85, -0.01, -0.10, -0.95, -1.23, 0.11, -0.01,  0.10, -0.17, -0.96, -1.13),
]

df_z23_5 = pd.DataFrame(Z23_CMIP5_ROWS, columns=Z23_COLS)
df_z23_5["has_aie"] = ~df_z23_5["model"].isin(CMIP5_NO_AIE)
df_z23_5["family"] = df_z23_5["model"].map(MODEL_FAMILY)
df_z23_6 = pd.DataFrame(Z23_CMIP6_ROWS, columns=Z23_COLS)
df_z23_6["family"] = df_z23_6["model"].map(MODEL_FAMILY)

# Verify exact match to Zelinka 2023 published Mean and 1-sigma (one member per model, GISS p1f1 & p3f1 separate)
z5_1m = df_z23_5.drop_duplicates(subset=["model"], keep="first")
print("Z23 CMIP5 check (11 models):")
print("  Computed Mean:", {c: round(z5_1m[c].mean(), 2) for c in ["SW_ARI_sum", "SW_ACI_sum", "LW_ACI", "Net_ARI", "Net_ACI", "Net_tot"]})
print("  Published Mean: {'SW_ARI_sum': -0.41, 'SW_ACI_sum': -0.64, 'LW_ACI': 0.03, 'Net_ARI': -0.39, 'Net_ACI': -0.61, 'Net_tot': -1.00}")
print("  Computed 1σ:  ", {c: round(z5_1m[c].std(ddof=0), 2) for c in ["SW_ARI_sum", "SW_ACI_sum", "LW_ACI", "Net_ARI", "Net_ACI", "Net_tot"]})
print("  Published 1σ:   {'SW_ARI_sum': 0.20, 'SW_ACI_sum': 0.68, 'LW_ACI': 0.32, 'Net_ARI': 0.21, 'Net_ACI': 0.48, 'Net_tot': 0.42}")

# CMIP6 1-member-per-model following Zelinka 2023 caption (GISS p1f1 and p3f1 kept separate, skip r2-4/r11/p1f2/p2f1 dups)
keep_idx = []
seen = set()
for idx, r in df_z23_6.iterrows():
    key = (r["model"], r["variant"][:6]) if r["model"] == "GISS-E2-1-G" else (r["model"], "")
    if r["model"] == "GISS-E2-1-G" and r["variant"] == "r1i1p1f2":
        continue
    if r["model"] == "MIROC6" and r["variant"] == "r11i1p1f1":
        continue
    if key not in seen:
        seen.add(key)
        keep_idx.append(idx)
z6_1m = df_z23_6.loc[keep_idx].copy()
print(f"Z23 CMIP6 check ({len(z6_1m)} models incl GISS p1/p3):")
print("  Computed Mean:", {c: round(z6_1m[c].mean(), 2) for c in ["SW_ARI_sum", "SW_ACI_sum", "LW_ACI", "Net_ARI", "Net_ACI", "Net_tot"]})
print("  Published Mean: {'SW_ARI_sum': -0.28, 'SW_ACI_sum': -0.97, 'LW_ACI': 0.09, 'Net_ARI': -0.21, 'Net_ACI': -0.88, 'Net_tot': -1.09}")
print("  Computed 1σ:  ", {c: round(z6_1m[c].std(ddof=0), 2) for c in ["SW_ARI_sum", "SW_ACI_sum", "LW_ACI", "Net_ARI", "Net_ACI", "Net_tot"]})
print("  Published 1σ:   {'SW_ARI_sum': 0.28, 'SW_ACI_sum': 0.49, 'LW_ACI': 0.34, 'Net_ARI': 0.28, 'Net_ACI': 0.34, 'Net_tot': 0.24}")

df_z23_5.to_csv(os.path.join(OUT_DIR, "zelinka2023_erf_cmip5.csv"), index=False)
df_z23_6.to_csv(os.path.join(OUT_DIR, "zelinka2023_erf_cmip6.csv"), index=False)

# ---------------------------------------------------------------------------
# 3. Smith et al. (2020, ACP) Tables 5, 6, and S6 (including ALWP, ACLT, RFaci!)
# ---------------------------------------------------------------------------
S20_ROWS = [
    # model, variant_tag, ERF_t5, IRF_t5, Adj_t5, cl_adj_t5, SW_ACI_scat_t6, SW_ACI_amt_t6, SW_ACI_sum_t6, LW_ACI_t6, Net_ACI_t6, Net_tot_t6, ALWP_s6, ACLT_s6, SW_adj_s6, LW_adj_s6, Net_adj_s6
    ("ACCESS-CM2",      "p1", -1.09, np.nan, np.nan, np.nan, -0.80, -0.12, -0.93,  0.04, -0.89, -1.11, np.nan, np.nan, np.nan, np.nan, np.nan),
    ("CanESM5",         "p1", -0.85, -0.51,  -0.34,  -0.28,  -0.88, -0.14, -0.96, -0.08, -1.04, -1.06, -0.06,  -0.14,  -0.19,  -0.09,  -0.28),
    ("CESM2",           "p1", -1.37, -1.43,   0.06,   0.05,  -1.70, -0.01, -1.68,  0.10, -1.57, -1.43, -0.10,  -0.01,  -0.11,   0.16,   0.05),
    ("CNRM-CM6-1",      "p1", -1.15, -1.19,   0.04,  -0.03,  -0.77,  0.05, -0.77, -0.05, -0.82, -1.08,  0.01,   0.05,   0.06,  -0.09,  -0.03),
    ("CNRM-ESM2-1",     "p1", -0.74, -0.75,   0.01,  -0.06,  -0.52, -0.03, -0.59, -0.02, -0.61, -0.75,  0.00,  -0.03,  -0.02,  -0.03,  -0.06),
    ("EC-Earth3",       "p1", -0.80, -0.66,  -0.14,  -0.14,  -0.34, -0.08, -0.46, -0.02, -0.48, -0.85, -0.04,  -0.08,  -0.12,  -0.02,  -0.14),
    ("GFDL-CM4",        "p1", -0.73, -0.56,  -0.17,  -0.17,  -0.54, -0.09, -0.62, -0.06, -0.68, -0.80, -0.04,  -0.09,  -0.13,  -0.04,  -0.17),
    ("GFDL-ESM4",       "p1", -0.70, -0.37,  -0.33,  -0.26,  -0.59, -0.06, -0.63, -0.17, -0.80, -0.86, -0.06,  -0.06,  -0.12,  -0.14,  -0.26),
    ("GISS-E2-1-G",     "p1", -1.32, -0.46,  -0.86,  -0.93,   0.06, -0.94, -0.87,  0.10, -0.77, -1.29, -0.07,  -0.94,  -1.01,   0.07,  -0.93),
    ("GISS-E2-1-G",     "p3", -0.93, -1.00,   0.07,  -0.01,  -0.25, -0.06, -0.32, -0.05, -0.37, -0.97,  0.00,  -0.06,  -0.07,  -0.02,  -0.09),
    ("HadGEM3-GC31-LL", "p1", -1.10, -1.04,  -0.06,  -0.14,  -0.75, -0.07, -0.83,  0.00, -0.83, -1.11, -0.02,  -0.07,  -0.09,  -0.05,  -0.14),
    ("IPSL-CM6A-LR",    "p1", -0.63, -0.60,  -0.03,  -0.03,  -0.26,  0.06, -0.21, -0.07, -0.28, -0.65,  0.00,   0.06,   0.06,  -0.09,  -0.03),
    ("MIROC6",          "p1", -1.04, -1.13,   0.10,  -0.02,  -1.04, -0.01, -1.12,  0.38, -0.73, -0.94,  0.01,  -0.01,   0.00,  -0.02,  -0.02),
    ("MRI-ESM2-0",      "p1", -1.21, -0.46,  -0.74,  -0.68,  -1.71, -0.38, -2.18,  1.47, -0.70, -1.16, -0.08,  -0.38,  -0.46,  -0.22,  -0.68),
    ("NorESM2-LM",      "p1", -1.21, -1.09,  -0.11,  -0.08,  -1.07, -0.10, -1.17,  0.14, -1.03, -1.17, -0.08,  -0.10,  -0.19,   0.06,  -0.12),
    ("NorESM2-MM",      "p1", -1.26, -1.10,  -0.16,  -0.19,  -1.10, -0.17, -1.25,  0.04, -1.20, -1.23, -0.12,  -0.17,  -0.29,   0.10,  -0.19),
    ("UKESM1-0-LL",     "p1", -1.11, -0.97,  -0.14,  -0.18,  -0.82, -0.10, -0.93, -0.01, -0.94, -1.13, -0.03,  -0.10,  -0.13,  -0.05,  -0.18),
]
S20_COLS = [
    "model", "variant_tag", "ERF_t5", "IRF_t5", "Adj_t5", "cl_adj_t5",
    "SW_ACI_scat_t6", "SW_ACI_amt_t6", "SW_ACI_sum_t6", "LW_ACI_t6", "Net_ACI_t6", "Net_tot_t6",
    "ALWP_s6", "ACLT_s6", "SW_adj_s6", "LW_adj_s6", "Net_adj_s6"
]
df_s20 = pd.DataFrame(S20_ROWS, columns=S20_COLS)
# Smith et al. (2020) Eq. (4): RFaci = ERFaci_SW - ALWP - ACLT
df_s20["RFaci_SW_s20"] = df_s20["SW_ACI_sum_t6"] - df_s20["ALWP_s6"] - df_s20["ACLT_s6"]
print("Smith 2020 check (17 models):")
print("  Computed Mean:", {c: round(df_s20[c].mean(), 2) for c in ["ERF_t5", "SW_ACI_sum_t6", "Net_ACI_t6", "ALWP_s6", "ACLT_s6", "SW_adj_s6", "Net_adj_s6"]})
print("  Published Mean: {'ERF_t5': -1.01, 'SW_ACI_sum_t6': -0.91, 'Net_ACI_t6': -0.81, 'ALWP_s6': -0.04, 'ACLT_s6': -0.13, 'SW_adj_s6': -0.17, 'Net_adj_s6': -0.20}")
df_s20.to_csv(os.path.join(OUT_DIR, "smith2020_erf_cmip6.csv"), index=False)

# ---------------------------------------------------------------------------
# 4. Zelinka et al. (2020) CMIP5 & CMIP6 Feedbacks + WCRP Assessed 6-Regime Feedbacks
# ---------------------------------------------------------------------------
z20 = json.load(open(os.path.join(CACHE_DIR, "zelinka2020.json")))
rows_fbk = []
for mip in ["CMIP5", "CMIP6"]:
    for mod, variants in z20[mip].items():
        # Average across variants if multiple, or pick primary r1i1p1f1
        v_keys = sorted(variants.keys())
        pref = [k for k in v_keys if k.startswith("r1i1p1")] or v_keys
        v0 = variants[pref[0]]
        row = {"mip": mip, "model": mod, "variant": pref[0], "family": MODEL_FAMILY.get(mod, mod)}
        for k, val in v0.items():
            row[k] = val
        rows_fbk.append(row)
df_fbk = pd.DataFrame(rows_fbk)

# Parse WCRP assessed cloud feedbacks (CMIP5 + CMIP6 amip-p4K)
wcrp_rows = []
for line in open(os.path.join(CACHE_DIR, "wcrp_fbks.txt")):
    line = line.strip()
    if len(line) > 5 and line[1] == ")" and line[0].isalpha():
        parts = line.split()
        mod = parts[1]
        var = parts[2]
        vals = [float(x.replace("*", "")) for x in parts[3:]]
        # Hi.Alt, Marine.Lo, Anvil, Land.Amt, Midlat.Amt, Hilat.Tau, Unassessed, Assessed, Total, RMSE, E_NET, ECS
        wcrp_rows.append({
            "model": mod, "wcrp_variant": var,
            "fbk_HiAlt": vals[0], "fbk_MarineLo": vals[1], "fbk_Anvil": vals[2],
            "fbk_LandAmt": vals[3], "fbk_MidlatAmt": vals[4], "fbk_HilatTau": vals[5],
            "fbk_Unassessed": vals[6], "fbk_Assessed": vals[7], "fbk_p4K_Total": vals[8],
            "wcrp_RMSE": vals[9], "E_NET_wcrp": vals[10], "ECS_wcrp": vals[11]
        })
df_wcrp = pd.DataFrame(wcrp_rows)
# Map CanAM4 -> CanESM2 for CMIP5 matching (same atmospheric model!)
df_wcrp["model_coupled"] = df_wcrp["model"].replace({"CanAM4": "CanESM2"})

# Parse CMIP6 amip cloud errors (Klein 2013 metrics) & amip-p4K detailed kernel feedbacks
errs6 = json.load(open(os.path.join(CACHE_DIR, "cmip6_cld_errs.json")))
err_rows = []
for mod, vdict in errs6.items():
    v0 = next(iter(vdict.values()))
    r = {"model": mod}
    for reg in ["eq90", "eq30", "30-60", "60-90"]:
        if reg in v0 and "all" in v0[reg] and "ALL" in v0[reg]["all"]:
            for k, val in v0[reg]["all"]["ALL"].items():
                r[f"{k}_{reg}"] = val
    err_rows.append(r)
df_err6 = pd.DataFrame(err_rows)

p4k6 = json.load(open(os.path.join(CACHE_DIR, "cmip6_p4k_fbks.json")))
p4k_rows = []
for mod, vdict in p4k6.items():
    v0 = next(iter(vdict.values()))
    r = {"model": mod}
    for reg in ["eq90", "eq30", "30-60", "60-90"]:
        if reg in v0 and "all" in v0[reg] and "ALL" in v0[reg]["all"]:
            for k in ["SWcld_tot", "SWcld_amt", "SWcld_tau", "SWcld_alt", "LWcld_tot", "LWcld_amt", "LWcld_tau", "LWcld_alt"]:
                if k in v0[reg]["all"]["ALL"]:
                    r[f"p4K_{k}_{reg}"] = v0[reg]["all"]["ALL"][k]
            if "LO680" in v0[reg]["all"]:
                for k in ["SWcld_tot", "SWcld_amt", "SWcld_tau"]:
                    if k in v0[reg]["all"]["LO680"]:
                        r[f"p4K_LO_{k}_{reg}"] = v0[reg]["all"]["LO680"][k]
    p4k_rows.append(r)
df_p4k6 = pd.DataFrame(p4k_rows)

df_fbk = df_fbk.merge(df_wcrp.drop(columns=["model"]), left_on="model", right_on="model_coupled", how="left").drop(columns=["model_coupled"])
df_fbk = df_fbk.merge(df_err6, on="model", how="left")
df_fbk = df_fbk.merge(df_p4k6, on="model", how="left")
df_fbk.to_csv(os.path.join(OUT_DIR, "cmip56_feedbacks_ecs.csv"), index=False)
print(f"Saved cmip56_feedbacks_ecs.csv: {len(df_fbk)} models ({(df_fbk['mip']=='CMIP5').sum()} CMIP5, {(df_fbk['mip']=='CMIP6').sum()} CMIP6)")

# ---------------------------------------------------------------------------
# 5. Historical Warming (HadCRUT5 + CMIP5 + CMIP6 from chrisroadmap repos)
# ---------------------------------------------------------------------------
had = pd.read_csv(os.path.join(CACHE_DIR, "hadcrut5.csv"))
had = had.rename(columns={"Time": "year", "Anomaly (deg C)": "tas"})
def calc_windows(df_yr_val):
    s = df_yr_val.set_index("year")["tas"]
    return {
        "dT_wang_1990_2014": s.loc[1990:2014].mean() - s.loc[1880:1909].mean(),
        "dT_1980_2014":      s.loc[1980:2014].mean() - s.loc[1850:1900].mean(),
        "dT_1950_2000":      s.loc[1950:2000].mean() - s.loc[1850:1900].mean(),
        "dT_1995_2014":      s.loc[1995:2014].mean() - s.loc[1850:1900].mean(),
    }
obs_w = calc_windows(had)
print("HadCRUT5 observed warming windows (K):", {k: round(v, 3) for k, v in obs_w.items()})

# CMIP5 GSAT from chrisroadmap/CMIP5_CMIP6_FaIR_gsat_data
yrs = pd.read_csv(os.path.join(CACHE_DIR, "years.csv"), header=None)[0].values
m5_names = pd.read_csv(os.path.join(CACHE_DIR, "models_CMIP5_hist_RCP85.csv"), header=None)[0].values
g5 = pd.read_csv(os.path.join(CACHE_DIR, "gsat_anom_model_ensemble_means_CMIP5_hist_RCP85.csv"), header=None).values
hist_rows = [{"mip": "OBS", "model": "HadCRUT5", "N_hist_1990_2014": np.nan, **obs_w}]
for i, m in enumerate(m5_names):
    dfm = pd.DataFrame({"year": yrs, "tas": g5[:, i]})
    w = calc_windows(dfm)
    hist_rows.append({"mip": "CMIP5", "model": m, "N_hist_1990_2014": np.nan, **w})

# CMIP6 historical tas + TOA net flux from chrisroadmap/cmip5-cmip6-forcing
# Use directory contents API to list ALL 49 models (recursive tree API can truncate)
mods_api = "https://api.github.com/repos/chrisroadmap/cmip5-cmip6-forcing/contents/data_output/cmip6"
all_mods = [x["name"] for x in json.loads(urllib.request.urlopen(mods_api, timeout=20).read()) if x["type"] == "dir"]
print(f"Downloading historical.csv for {len(all_mods)} CMIP6 models from chrisroadmap/cmip5-cmip6-forcing...")
base_raw = "https://raw.githubusercontent.com/chrisroadmap/cmip5-cmip6-forcing/main/"
for mod in sorted(all_mods):
    try:
        ripfs = [x["name"] for x in json.loads(urllib.request.urlopen(f"{mods_api}/{mod}", timeout=15).read()) if x["type"] == "dir"]
    except Exception:
        continue
    # Average across up to 5 ensemble members (preferring r1..r5) for clean forced signal
    dfs = []
    pi_path = None
    for ripf in sorted(ripfs)[:5]:
        p = f"data_output/cmip6/{mod}/{ripf}/historical.csv"
        try:
            d = pd.read_csv(base_raw + p)
            d["year"] = d["time"].astype(str).str[:4].astype(int)
            d["N_toa"] = d["rsdt"] - d["rsut"] - d["rlut"]
            dfs.append(d[["year", "tas", "N_toa"]])
            if pi_path is None:
                pi_path = f"data_output/cmip6/{mod}/{ripf}/piControl.csv"
        except Exception:
            pass
    if not dfs:
        continue
    dm = pd.concat(dfs).groupby("year", as_index=False).mean()
    w = calc_windows(dm)
    N_base = dm.set_index("year")["N_toa"].loc[1850:1900].mean()
    if pi_path is not None:
        try:
            dpi = pd.read_csv(base_raw + pi_path)
            N_base = (dpi["rsdt"] - dpi["rsut"] - dpi["rlut"]).mean()
        except Exception:
            pass
    N_hist = dm.set_index("year")["N_toa"].loc[1990:2014].mean() - N_base
    hist_rows.append({"mip": "CMIP6", "model": mod, "N_hist_1990_2014": N_hist, "n_ens_hist": len(dfs), **w})

df_hist = pd.DataFrame(hist_rows)
for k in ["dT_wang_1990_2014", "dT_1980_2014", "dT_1950_2000", "dT_1995_2014"]:
    df_hist["err_" + k] = df_hist[k] - obs_w[k]
    df_hist["abserr_" + k] = (df_hist[k] - obs_w[k]).abs()
df_hist.to_csv(os.path.join(OUT_DIR, "historical_warming_cmip56.csv"), index=False)
print(f"Saved historical_warming_cmip56.csv: {len(df_hist)} rows (CMIP5={(df_hist['mip']=='CMIP5').sum()}, CMIP6={(df_hist['mip']=='CMIP6').sum()})")

#!/usr/bin/env python3
"""
Build the verified, deduplicated local dynamical BH+NSC catalog for PC-004041.

Primary sources (all directly opened and verified):
- Neumayer, Seth & Boker (2020, A&ARv, arXiv:2001.03626; github.com/anilseth/nsc_review/bh_nsc_galmass.csv)
- Greene, Strader & Ho (2020, ARA&A 58:257, arXiv:1911.09678; Tables 1, 3, 5-7, 10)
- Kormendy & Ho (2013, ARA&A 51:511, arXiv:1304.7762; Table 1 Milky Way sigma_e)
- Neumayer & Walcher (2012, Adv. Astron., arXiv:1201.4950; Tables 1-2 for max vs best-fit M/L upper limits & sigma)
- De Lorenzi et al. (2013, MNRAS 429:2974, arXiv:1208.2161; NGC 4244)
- Nguyen et al. (2019, ApJ 872:104, arXiv:1901.05496; NGC 205, NGC 5102, NGC 5206)
- Davis et al. (2020, MNRAS 496:4061, arXiv:2007.05536; NGC 404 ALMA)
- Nguyen et al. (2022, MNRAS 509:2920, arXiv:2110.08476; NGC 3593 ALMA)
- Pechetti et al. (2022, ApJ 924:48, arXiv:2111.08720; B023-G078 stripped nucleus)
- Thater et al. (2023, A&A 674:A194, arXiv:2304.13310; FCC 47 / NGC 1336)
- Ashok et al. (2023, ApJ 958:100, arXiv:2308.03913; NGC 3368, NGC 3412, NGC 4501, NGC 4699)
"""

import csv
import os
import numpy as np

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_CSV = os.path.join(OUT_DIR, "bh_nsc_dynamical_catalog.csv")
SIGMA_CSV = os.path.join(OUT_DIR, "sigma_star_catalog.csv")

# Format:
# object, galtype (0=UCD, 1=LTG, 2=ETG), log_mstar (NaN for UCDs),
# log_mbh, err_log_mbh (1sigma dex; 0 for ULs), bh_ulimit (0/1),
# log_mnsc, err_log_mnsc (1sigma dex; 0 for ULs), nsc_ulimit (0/1),
# log_mbh_alt (NW12 best-fit M/L limit or alt IMF/unpub value; NaN if same),
# ul_type (det / ul_3sigma / ul_mlmin_max / ul_ml1p2 / nsc_ul_3sigma),
# in_nsb20 (1 if in Neumayer+2020 bh_nsc_galmass.csv), sources
ROWS = [
    # --- Coexisting dynamical BH + NSC detections (NSB20 base, deduplicated & corrected) ---
    ("MW",              1, 10.78, 6.62, 0.02, 0, 7.40, 0.15, 0, np.nan, "det", 1, "Gravity19;Schoedel14;Bland-Hawthorn16;NSB20"),
    ("M31",             1, 10.95, 8.15, 0.14, 0, 7.69, 0.15, 0, np.nan, "det", 1, "Bender05;Peng02;Williams17;GSH20;NSB20"),
    ("NGC205",          2,  9.03, 3.83, 0.51, 0, 6.30, 0.15, 0, np.nan, "det", 1, "Nguyen19(1901.05496);Nguyen18;NSB20"),
    ("M32",             2,  9.03, 6.40, 0.18, 0, 7.22, 0.15, 0, np.nan, "det", 1, "Nguyen18(1711.04314);GSH20;NSB20"),
    # NGC 404 updated from Davis20_unpub (5.58) to published Davis+2020 (2007.05536: 5.5^{+4.1}_{-3.8}e5 at 99% CL -> 5.74, 1sig~0.14)
    ("NGC404",          2,  8.86, 5.74, 0.14, 0, 7.08, 0.15, 0,  5.58,  "det", 1, "Davis20(2007.05536);Nguyen17;Seth10;NSB20"),
    ("NGC5102",         2,  9.84, 5.96, 0.03, 0, 7.87, 0.15, 0, np.nan, "det", 1, "Nguyen19(1901.05496);Nguyen18;NSB20"),
    ("NGC5206",         2,  9.40, 5.80, 0.09, 0, 7.18, 0.15, 0, np.nan, "det", 1, "Nguyen19(1901.05496);Nguyen18;NSB20"),
    ("NGC4395",         1,  8.90, 5.60, 0.30, 0, 6.30, 0.20, 0,  3.96,  "det", 1, "denBrok15;Reines15;GSH20;NSB20"),
    ("NGC4578",         2, 10.48, 7.54, 0.05, 0, 7.72, 0.20, 0, np.nan, "det", 1, "Krajnovic18;Cote06_der;Cappellari13;NSB20"),
    ("NGC1023",         2, 10.63, 7.64, 0.05, 0, 6.64, 0.20, 0, np.nan, "det", 1, "Bower01;Graham09;Reines15;GSH20;NSB20"),
    ("NGC3115",         2, 10.87, 8.96, 0.10, 0, 7.18, 0.20, 0, np.nan, "det", 1, "Emsellem99;Graham09;GSH20;NSB20"),
    ("NGC3384",         2, 10.46, 7.20, 0.15, 0, 7.34, 0.20, 0, np.nan, "det", 1, "Gebhardt03;Graham09;Reines15;GSH20;NSB20"),
    ("NGC4026",         2, 10.36, 8.26, 0.12, 0, 6.75, 0.20, 0, np.nan, "det", 1, "Gultekin09;Graham09;Saglia16;GSH20;NSB20"),
    ("NGC4697",         2, 10.63, 8.23, 0.11, 0, 7.44, 0.20, 0, np.nan, "det", 1, "Gebhardt03;Graham09;Reines15;GSH20;NSB20"),
    ("IC1459",          2, 11.40, 9.39, 0.06, 0, 7.69, 0.20, 0, np.nan, "det", 1, "Saglia16;Lauer05_der;GSH20;NSB20"),
    ("NGC4552",         2, 11.42, 8.70, 0.05, 0, 6.96, 0.20, 0, np.nan, "det", 1, "Saglia16;Lauer05_der;GSH20;NSB20"),
    # Corrected name typo from NSB20 CSV ("NGC4558/VCC1146" -> NGC4458/VCC1146, verified in GSH20 Table 10 & Pechetti+17)
    ("NGC4458/VCC1146", 2, 10.03, 8.30, 0.19, 0, 8.02, 0.20, 0, np.nan, "det", 1, "Pechetti17;Spengler17;Cappellari13;GSH20;NSB20"),

    # --- Post-2020 verified coexisting dynamical BH + NSC detections (intact galaxies) ---
    # FCC 47 / NGC 1336: Thater+2023 (2304.13310): M*=1.0e10, M_NSC=7.0e8 (8.85+-0.09), M_BH=4.4^{+1.2}_{-2.1}e7 (free-IMF, 7.64+-0.17; MW-IMF 7.85)
    ("NGC1336/FCC47",   2, 10.00, 7.64, 0.17, 0, 8.85, 0.09, 0,  7.85,  "det", 0, "Thater23(2304.13310);Fahrion19"),
    # NGC 3593: Nguyen+2022 (2110.08476): M*=1.5e10 (10.18), M_NSC=1.67+-0.48e7 (7.22+-0.13), M_BH=2.40^{+1.87}_{-1.05}e6 (3sig -> 1sig~0.09 dex)
    ("NGC3593",         2, 10.18, 6.38, 0.09, 0, 7.22, 0.13, 0, np.nan, "det", 0, "Nguyen22(2110.08476);Bertola96"),
    # Ashok+2023 (2308.03913, Table 0 & Table 3, Sec V.3) + Saglia+2016 dynamical BH masses
    ("NGC3368",         1, 11.01, 6.88, 0.15, 0, 7.69, 0.23, 0, np.nan, "det", 0, "Ashok23(2308.03913);Saglia16"),
    ("NGC3412",         2, 10.53, 6.85, 0.15, 0, 7.56, 0.19, 0, np.nan, "det", 0, "Ashok23(2308.03913);Saglia16"),
    ("NGC4501",         1, 10.86, 7.30, 0.15, 0, 8.72, 0.06, 0, np.nan, "det", 0, "Ashok23(2308.03913);Saglia16"),
    ("NGC4699",         1, 11.29, 8.24, 0.15, 0, 8.80, 0.07, 0, np.nan, "det", 0, "Ashok23(2308.03913);Saglia16"),

    # --- BH dynamical upper limits inside confirmed NSCs (intact galaxies) ---
    # Deduplicated NGC4474/VCC1242: kept tighter Krajnovic+18 limit (6.18), dropped redundant Pechetti+17 entry (7.68)
    ("M33",             1,  9.48, 3.18, 0.00, 1, 6.30, 0.20, 0, np.nan, "ul_3sigma",    1, "Gebhardt01;Graham09;McConnachie12;NSB20"),
    ("NGC4474/VCC1242", 2, 10.19, 6.18, 0.00, 1, 8.00, 0.20, 0, np.nan, "ul_3sigma",    1, "Krajnovic18;Spengler17;Cappellari13;NSB20"),
    ("NGC4551/VCC1630", 2, 10.26, 6.90, 0.00, 1, 7.64, 0.20, 0, np.nan, "ul_3sigma",    1, "Krajnovic18;Spengler17;Cappellari13;NSB20"),
    # 9 late-type spirals from Neumayer & Walcher (2012, arXiv:1201.4950): primary = M_BH^max (M/L_min), alt = M_BH^best (pop-synthesis M/L)
    ("NGC300",          1,  9.44, 5.00, 0.00, 1, 6.02, 0.20, 0,  2.00,  "ul_mlmin_max", 1, "Neumayer12(1201.4950);Walcher05;Nguyen18;NSB20"),
    ("NGC428",          1,  9.91, 4.84, 0.00, 1, 6.51, 0.20, 0,  4.48,  "ul_mlmin_max", 1, "Neumayer12(1201.4950);Walcher05;Nguyen18;NSB20"),
    ("NGC1042",         1,  9.18, 6.47, 0.00, 1, 6.51, 0.20, 0,  4.40,  "ul_mlmin_max", 1, "Neumayer12(1201.4950);Walcher05;Nguyen18;NSB20"),
    ("NGC1493",         1,  9.63, 5.90, 0.00, 1, 6.38, 0.20, 0,  5.40,  "ul_mlmin_max", 1, "Neumayer12(1201.4950);Walcher05;Nguyen18;NSB20"),
    ("NGC2139",         1, 10.30, 5.60, 0.00, 1, 5.92, 0.20, 0,  5.18,  "ul_mlmin_max", 1, "Neumayer12(1201.4950);Walcher05;Nguyen18;NSB20"),
    ("NGC3423",         1,  9.82, 5.85, 0.00, 1, 6.53, 0.20, 0,  5.18,  "ul_mlmin_max", 1, "Neumayer12(1201.4950);Walcher05;Nguyen18;NSB20"),
    ("NGC7418",         1, 10.08, 6.95, 0.00, 1, 7.78, 0.20, 0,  5.18,  "ul_mlmin_max", 1, "Neumayer12(1201.4950);Walcher05;Nguyen18;NSB20"),
    ("NGC7424",         1, 10.15, 5.60, 0.00, 1, 6.09, 0.20, 0,  5.18,  "ul_mlmin_max", 1, "Neumayer12(1201.4950);Walcher05;Nguyen18;NSB20"),
    ("NGC7793",         1,  9.66, 5.90, 0.00, 1, 6.89, 0.20, 0,  3.70,  "ul_mlmin_max", 1, "Neumayer12(1201.4950);Walcher05;Nguyen18;NSB20"),
    # NGC 4244 from De Lorenzi+2013 (1208.2161) & Greene+2020 Table 3 (missing from NSB20 CSV)
    ("NGC4244",         1,  9.30, 5.70, 0.00, 1, 7.20, 0.20, 0, np.nan, "ul_ml1p2",     0, "DeLorenzi13(1208.2161);GSH20(Table3)"),
    ("VCC1254",         2,  9.60, 6.95, 0.00, 1, 7.04, 0.20, 0, np.nan, "ul_3sigma",    1, "Geha02;Graham09;NSB20"),
    ("NGC3621",         1, 10.18, 6.50, 0.00, 1, 7.00, 0.20, 0, np.nan, "ul_3sigma",    1, "Barth09;Jarrett03_der;NSB20"),
    ("IC342",           1, 11.15, 5.50, 0.00, 1, 7.10, 0.20, 0, np.nan, "ul_3sigma",    1, "Boker99;Karachentsev13;NSB20"),
    ("NGC2778",         2, 10.50, 8.70, 0.00, 1, 7.36, 0.20, 0, np.nan, "ul_3sigma",    1, "Pechetti17;Lauer05_der;Cappellari13;NSB20"),
    ("NGC4379/VCC784",  2, 10.27, 8.55, 0.00, 1, 7.68, 0.20, 0, np.nan, "ul_3sigma",    1, "Pechetti17;Spengler17;Cappellari13;NSB20"),
    ("NGC4387/VCC828",  2, 10.18, 7.59, 0.00, 1, 7.54, 0.20, 0, np.nan, "ul_3sigma",    1, "Pechetti17;Spengler17;Cappellari13;NSB20"),
    ("NGC4612/VCC1883", 2, 10.27, 8.11, 0.00, 1, 6.95, 0.20, 0, np.nan, "ul_3sigma",    1, "Pechetti17;Spengler17;Cappellari13;NSB20"),
    ("NGC4623/VCC1913", 2, 10.17, 8.20, 0.00, 1, 8.11, 0.20, 0, np.nan, "ul_3sigma",    1, "Pechetti17;Cote06_der;Cappellari13;NSB20"),

    # --- NSC photometric upper limits around confirmed dynamical BHs (right-censored in M_BH/M_NSC) ---
    ("NGC4486",         2, 11.78, 9.80, 0.04, 0, 8.30, 0.00, 1, np.nan, "nsc_ul_3sigma", 1, "Gebhardt11;Neumayer12(1201.4950);NSB20"),
    ("NGC4374",         2, 11.56, 9.18, 0.05, 0, 7.80, 0.00, 1, np.nan, "nsc_ul_3sigma", 1, "Bower98;Neumayer12(1201.4950);NSB20"),
    ("NGC1332",         2, 11.69, 9.18, 0.06, 0, 7.14, 0.00, 1, np.nan, "nsc_ul_3sigma", 1, "Rusli11;Neumayer12(1201.4950);NSB20"),
    ("NGC3031",         1, 10.80, 7.90, 0.13, 0, 6.85, 0.00, 1, np.nan, "nsc_ul_3sigma", 1, "Devereux03;Neumayer12(1201.4950);Querejeta15;NSB20"),
    ("NGC4261",         2, 11.56, 8.70, 0.09, 0, 6.32, 0.00, 1, np.nan, "nsc_ul_3sigma", 1, "Ferrarese96;Neumayer12(1201.4950);NSB20"),
    ("NGC4649",         2, 11.69, 9.32, 0.10, 0, 6.30, 0.00, 1, np.nan, "nsc_ul_3sigma", 1, "Gebhardt03;Neumayer12(1201.4950);NSB20"),
    ("NGC3998",         2, 10.66, 8.38, 0.05, 0, 5.92, 0.00, 1, np.nan, "nsc_ul_3sigma", 1, "deFrancesco06;Neumayer12(1201.4950);NSB20"),
    ("NGC2787",         2, 10.14, 7.85, 0.06, 0, 6.28, 0.00, 1, np.nan, "nsc_ul_3sigma", 1, "Sarzi01;Neumayer12(1201.4950);NSB20"),
    ("NGC3379",         2, 10.83, 8.08, 0.11, 0, 4.15, 0.00, 1, np.nan, "nsc_ul_3sigma", 1, "Shapiro06;Neumayer12(1201.4950);NSB20"),
    ("NGC4342",         2, 11.11, 8.55, 0.19, 0, 6.40, 0.00, 1, np.nan, "nsc_ul_3sigma", 1, "Cretton99;Neumayer12(1201.4950);NSB20"),
    ("NGC4291",         2, 10.80, 8.51, 0.14, 0, 6.70, 0.00, 1, np.nan, "nsc_ul_3sigma", 1, "Gebhardt03;Neumayer12(1201.4950);NSB20"),

    # --- Stripped-nucleus UCDs (galtype=0, no intact host M_star; analyzed separately from intact galaxies) ---
    ("M60-UCD1",        0, np.nan, 7.32, 0.20, 0, 8.08, 0.15, 0, np.nan, "det",       1, "Seth14;GSH20;NSB20"),
    ("M59cO",           0, np.nan, 6.76, 0.07, 0, 7.92, 0.15, 0, np.nan, "det",       1, "Ahn17;GSH20;NSB20"),
    ("VUCD3",           0, np.nan, 6.64, 0.10, 0, 7.82, 0.15, 0, np.nan, "det",       1, "Ahn17;GSH20;NSB20"),
    ("M59-UCD3",        0, np.nan, 6.62, 0.21, 0, 8.27, 0.15, 0, np.nan, "det",       1, "Ahn18;GSH20;NSB20"),
    ("FUCD3",           0, np.nan, 6.52, 0.17, 0, 7.92, 0.15, 0, np.nan, "det",       1, "Afanasiev18;GSH20;NSB20"),
    ("B023-G078",       0, np.nan, 4.96, 0.13, 0, 6.79, 0.05, 0, np.nan, "det",       0, "Pechetti22(2111.08720)"),
    ("NGC4546-UCD1",    0, np.nan, 6.00, 0.00, 1, 7.50, 0.15, 0, np.nan, "ul_3sigma", 0, "GSH20(Table10)"),
    ("CenA-UCD330",     0, np.nan, 5.00, 0.00, 1, 6.80, 0.15, 0, np.nan, "ul_3sigma", 0, "GSH20(Table10)"),
    ("CenA-UCD320",     0, np.nan, 6.00, 0.00, 1, 6.50, 0.15, 0, np.nan, "ul_3sigma", 0, "GSH20(Table10)"),
]

HEADER = [
    "object", "galtype", "log_mstar",
    "log_mbh", "err_log_mbh", "bh_ulimit",
    "log_mnsc", "err_log_mnsc", "nsc_ulimit",
    "log_q", "log_mbh_alt", "ul_type", "in_nsb20", "sources"
]

# Verified 40-galaxy host velocity-dispersion table (15 LTGs + 25 ETGs) directly extracted
# from the opened primary papers of our catalog for deterministic OLS fitting of sigma_*(M_*, type)
# used in Proposition 2 and the coupled 3-channel co-evolution model.
# Format: object, galtype (1=LTG, 2=ETG), log_mstar, sigma_star_kms, sigma_source
SIGMA_ROWS = [
    # --- 15 Late-Type Galaxies (LTG, galtype=1) ---
    ("NGC300",          1,  9.44,  13.0, "NW12(1201.4950_Table0)"),
    ("NGC428",          1,  9.91,  24.4, "NW12(1201.4950_Table0)"),
    ("NGC1042",         1,  9.18,  32.0, "NW12(1201.4950_Table0)"),
    ("NGC1493",         1,  9.63,  25.0, "NW12(1201.4950_Table0)"),
    ("NGC2139",         1, 10.30,  17.0, "NW12(1201.4950_Table0)"),
    ("NGC3423",         1,  9.82,  30.0, "NW12(1201.4950_Table0)"),
    ("NGC7418",         1, 10.08,  34.0, "NW12(1201.4950_Table0)"),
    ("NGC7424",         1, 10.15,  16.0, "NW12(1201.4950_Table0)"),
    ("NGC7793",         1,  9.66,  25.0, "NW12(1201.4950_Table0)"),
    ("NGC4244",         1,  9.30,  28.0, "GSH20(1911.09678_Table3);DeLorenzi13(1208.2161)"),
    ("NGC3621",         1, 10.18,  43.0, "GSH20(1911.09678_Table3)"),
    ("IC342",           1, 11.15,  33.0, "GSH20(1911.09678_Table3)"),
    ("NGC3031",         1, 10.80, 142.9, "GSH20(1911.09678_Table5);NW12(1201.4950_Table1)"),
    ("M31",             1, 10.95, 169.0, "GSH20(1911.09678_Table7)"),
    ("MW",              1, 10.78, 105.0, "KH13(1304.7762_Table1)"),
    # --- 25 Early-Type Galaxies (ETG, galtype=2) ---
    ("NGC205",          2,  9.03,  40.0, "GSH20(1911.09678_Table1);Nguyen19(1901.05496)"),
    ("M32",             2,  9.03,  77.0, "GSH20(1911.09678_Table6)"),
    ("NGC404",          2,  8.86,  40.0, "GSH20(1911.09678_Table3)"),
    ("NGC5102",         2,  9.84,  42.3, "GSH20(1911.09678_Table1);Nguyen19(1901.05496)"),
    ("NGC5206",         2,  9.40,  35.4, "GSH20(1911.09678_Table1);Nguyen19(1901.05496)"),
    ("NGC1336/FCC47",   2, 10.00, 106.0, "Thater23(2304.13310_Table1_sigma0)"),
    ("NGC3593",         2, 10.18,  60.0, "Nguyen22(2110.08476_Sec6.1);Bertola96"),
    ("NGC4578",         2, 10.48, 107.0, "GSH20(1911.09678_Table5)"),
    ("NGC1023",         2, 10.63, 205.0, "GSH20(1911.09678_Table7)"),
    ("NGC3115",         2, 10.87, 230.0, "GSH20(1911.09678_Table7)"),
    ("NGC3384",         2, 10.46, 146.0, "GSH20(1911.09678_Table7)"),
    ("NGC4026",         2, 10.36, 180.0, "GSH20(1911.09678_Table7)"),
    ("NGC4697",         2, 10.63, 177.0, "GSH20(1911.09678_Table6)"),
    ("IC1459",          2, 11.40, 331.0, "GSH20(1911.09678_Table6)"),
    ("NGC4552",         2, 11.42, 251.8, "GSH20(1911.09678_Table5)"),
    ("NGC4486",         2, 11.78, 375.0, "NW12(1201.4950_Table1)"),
    ("NGC4374",         2, 11.56, 296.0, "NW12(1201.4950_Table1);GSH20(1911.09678_Table6)"),
    ("NGC1332",         2, 11.69, 321.0, "NW12(1201.4950_Table1)"),
    ("NGC4261",         2, 11.56, 315.0, "NW12(1201.4950_Table1)"),
    ("NGC4649",         2, 11.69, 385.0, "NW12(1201.4950_Table1)"),
    ("NGC3998",         2, 10.66, 305.0, "NW12(1201.4950_Table1)"),
    ("NGC2787",         2, 10.14, 189.0, "NW12(1201.4950_Table1)"),
    ("NGC3379",         2, 10.83, 206.0, "NW12(1201.4950_Table1);GSH20(1911.09678_Table6)"),
    ("NGC4342",         2, 11.11, 225.0, "NW12(1201.4950_Table1)"),
    ("NGC4291",         2, 10.80, 242.0, "NW12(1201.4950_Table1);GSH20(1911.09678_Table6)"),
]

SIGMA_HEADER = ["object", "galtype", "log_mstar", "sigma_star_kms", "sigma_source"]

def main():
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(HEADER)
        for r in ROWS:
            obj, gt, lm, lbh, ebh, bul, lnsc, ensc, nul, lbh_alt, ult, nsb, src = r
            lq = round(lbh - lnsc, 4)
            w.writerow([
                obj, gt, "" if np.isnan(lm) else f"{lm:.2f}",
                f"{lbh:.2f}", f"{ebh:.2f}", bul,
                f"{lnsc:.2f}", f"{ensc:.2f}", nul,
                f"{lq:.4f}", "" if np.isnan(lbh_alt) else f"{lbh_alt:.2f}",
                ult, nsb, src
            ])

    # Summary & benchmark verification
    intact = [r for r in ROWS if r[1] in (1, 2)]
    ucds = [r for r in ROWS if r[1] == 0]
    det_all = [r for r in ROWS if r[5] == 0 and r[8] == 0]
    det_nsb20 = [r for r in ROWS if r[5] == 0 and r[8] == 0 and r[11] == 1]
    det_intact = [r for r in intact if r[5] == 0 and r[8] == 0]
    ul_bh_intact = [r for r in intact if r[5] == 1 and r[8] == 0]
    ul_nsc_intact = [r for r in intact if r[5] == 0 and r[8] == 1]

    print(f"Wrote {len(ROWS)} unique systems to {OUT_CSV}")
    print(f"  Intact galaxies: {len(intact)} (BH+NSC det={len(det_intact)}, BH UL={len(ul_bh_intact)}, NSC UL={len(ul_nsc_intact)})")
    print(f"  Stripped UCDs:   {len(ucds)} (BH det={sum(r[5]==0 for r in ucds)}, BH UL={sum(r[5]==1 for r in ucds)})")

    # Benchmark 0: Exact Greene, Strader & Ho (2020, 1911.09678) Tables 1+10 detections (N=14)
    gsh20_q = [1.0, -0.1, -0.6, -0.3, -0.87, -0.8, -0.2, -0.6, -0.4, -1.4, -2.43, -0.89, -0.43, -0.70]
    print(f"\n[Benchmark 0] GSH20 Tables 1+10 detections (N={len(gsh20_q)}): median log(q) = {np.median(gsh20_q):.3f} -> q = {10**np.median(gsh20_q):.3f}")
    # Benchmark 1: NSB20 detection-only median (including UCDs, using original NGC404=5.58)
    q_nsb20 = [((5.58 if r[0]=="NGC404" else r[3]) - r[6]) for r in det_nsb20]
    print(f"[Benchmark 1] NSB20 all detections (N={len(q_nsb20)}, incl. 5 UCDs): median log(q) = {np.median(q_nsb20):.3f} -> q = {10**np.median(q_nsb20):.3f}")
    # Benchmark 2: Greene+2020 Fig 4 style (detections in NSB20 excluding massive ETGs >10^11? or GSH20 Table 1+10 detections)
    q_det_all = [r[3] - r[6] for r in det_all]
    q_det_intact = [r[3] - r[6] for r in det_intact]
    print(f"[Benchmark 2] Updated all detections (N={len(q_det_all)}): median log(q) = {np.median(q_det_all):.3f} -> q = {10**np.median(q_det_all):.3f}")
    print(f"[Benchmark 3] Updated intact-galaxy detections (N={len(q_det_intact)}): median log(q) = {np.median(q_det_intact):.3f} -> q = {10**np.median(q_det_intact):.3f}")

    # Low-mass bins
    for lo, hi in [(9.0, 10.0), (8.8, 10.0), (8.8, 10.3), (10.0, 11.0), (11.0, 12.0)]:
        sub = [r for r in intact if lo <= r[2] <= hi]
        sd = [r for r in sub if r[5] == 0 and r[8] == 0]
        sb = [r for r in sub if r[5] == 1 and r[8] == 0]
        sn = [r for r in sub if r[5] == 0 and r[8] == 1]
        ltg_d = sum(r[1]==1 for r in sd); etg_d = sum(r[1]==2 for r in sd)
        ltg_u = sum(r[1]==1 for r in sb); etg_u = sum(r[1]==2 for r in sb)
        med_d = np.median([r[3]-r[6] for r in sd]) if sd else np.nan
        med_u = np.median([r[3]-r[6] for r in sb]) if sb else np.nan
        print(f"  logM* in [{lo:.1f}, {hi:.1f}]: N={len(sub):2d} | det={len(sd):2d} (LTG={ltg_d},ETG={etg_d}) med_q={med_d:+.3f} (10^med={10**med_d if sd else np.nan:.4f}) | BH_UL={len(sb):2d} (LTG={ltg_u},ETG={etg_u}) med_ul={med_u:+.3f} | NSC_UL={len(sn):2d}")

    # Write verified 40-galaxy sigma_*(M_*, type) catalog & verify deterministic OLS fit
    with open(SIGMA_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(SIGMA_HEADER)
        for obj, gt, lm, sig, src in SIGMA_ROWS:
            w.writerow([obj, gt, f"{lm:.2f}", f"{sig:.1f}", src])
    print(f"\nWrote {len(SIGMA_ROWS)} verified host velocity dispersions to {SIGMA_CSV}")
    for gt, label in [(1, "LTG"), (2, "ETG")]:
        sub_s = [r for r in SIGMA_ROWS if r[1] == gt]
        x = np.array([r[2] - 10.0 for r in sub_s])
        y = np.log10([r[3] for r in sub_s])
        slope, intercept = np.polyfit(x, y, 1)
        scatter = float(np.std(y - (intercept + slope * x)))
        print(f"  OLS {label} (N={len(sub_s):2d}): log10(sigma) = {intercept:.4f} (sig10={10**intercept:.2f} km/s) + {slope:.4f}*(logM*-10), scatter={scatter:.4f} dex")

if __name__ == "__main__":
    main()

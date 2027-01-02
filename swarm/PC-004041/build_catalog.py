#!/usr/bin/env python3
"""
Build the verified, deduplicated local dynamical BH+NSC catalog and audited
like-for-like host velocity-dispersion catalogs for PC-004041.

Primary sources (all directly opened and verified):
- Neumayer, Seth & Boker (2020, A&ARv, arXiv:2001.03626; github.com/anilseth/nsc_review/bh_nsc_galmass.csv)
- Greene, Strader & Ho (2020, ARA&A 58:257, arXiv:1911.09678; Tables 2, 4, 6-9, 11)
- Kormendy & Ho (2013, ARA&A 51:511, arXiv:1304.7762; Table 1 Milky Way sigma_e)
- Cappellari et al. (2013, MNRAS 432:1709, arXiv:1208.3522; ATLAS3D Paper XV Table 1 host sigma_e)
- Saglia et al. (2016, ApJ 818:47, arXiv:1601.00974; host sigma_*)
- Neumayer & Walcher (2012, Adv. Astron., arXiv:1201.4950; Tables 1-2 for max vs best-fit M/L limits & massive ETG HyperLeda sigma)
- Barth et al. (2009, ApJ 690:1031, arXiv:0809.1066; NGC 3621 NSC dispersion audit)
- De Lorenzi et al. (2013, MNRAS 429:2974, arXiv:1208.2161; NGC 4244)
- Nguyen et al. (2018, ApJ 858:118, arXiv:1711.04314; NGC 205, M32, NGC 5102, NGC 5206)
- Nguyen et al. (2019, ApJ 872:104, arXiv:1901.05496; NGC 205, NGC 5102, NGC 5206)
- Davis et al. (2020, MNRAS 496:4061, arXiv:2007.05536; NGC 404 ALMA)
- Nguyen et al. (2022, MNRAS 509:2920, arXiv:2110.08476; NGC 3593 ALMA)
- Pechetti et al. (2022, ApJ 924:48, arXiv:2111.08720; B023-G078 stripped nucleus)
- Thater et al. (2023, A&A 674:A194, arXiv:2304.13310; FCC 47 / NGC 1336 Table 1 sigma_e)
- Ashok et al. (2023, ApJ 958:100, arXiv:2308.03913; Tables 1 & 3: NGC 3368, NGC 4501, NGC 4699; NGC 3412 excluded — see §1.1)
"""

import csv
import os
import numpy as np

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_CSV = os.path.join(OUT_DIR, "bh_nsc_dynamical_catalog.csv")
SIGMA_CSV = os.path.join(OUT_DIR, "sigma_star_catalog.csv")
GSH20_SIGMA_CSV = os.path.join(OUT_DIR, "gsh20_host_sigma_catalog.csv")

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
    # Corrected name typo from NSB20 CSV ("NGC4558/VCC1146" -> NGC4458/VCC1146, verified in GSH20 Table 11 & Pechetti+17)
    ("NGC4458/VCC1146", 2, 10.03, 8.30, 0.19, 0, 8.02, 0.20, 0, np.nan, "det", 1, "Pechetti17;Spengler17;Cappellari13;GSH20;NSB20"),

    # --- Post-2020 verified coexisting dynamical BH + NSC detections (intact galaxies) ---
    # FCC 47 / NGC 1336: Thater+2023 (2304.13310): M*=1.0e10, M_NSC=7.0e8 (8.85+-0.09), M_BH=4.4^{+1.2}_{-2.1}e7 (free-IMF, 7.64+-0.17; MW-IMF 7.85)
    ("NGC1336/FCC47",   2, 10.00, 7.64, 0.17, 0, 8.85, 0.09, 0,  7.85,  "det", 0, "Thater23(2304.13310);Fahrion19"),
    # NGC 3593: Nguyen+2022 (2110.08476): M*=1.5e10 (10.18), M_NSC=1.67+-0.48e7 (7.22+-0.13), M_BH=2.40^{+1.87}_{-1.05}e6 (3sig -> 1sig~0.09 dex)
    ("NGC3593",         2, 10.18, 6.38, 0.09, 0, 7.22, 0.13, 0, np.nan, "det", 0, "Nguyen22(2110.08476);Bertola96"),
    # Ashok+2023 (2308.03913, Tables 1 & 3, Sec V.3) paired with exact Saglia+2016 (1601.00974, Table 1)
    # dynamical BH masses & 1sigma errors (6.875+-0.076, 7.301+-0.080, 8.246+-0.052) and Ashok+2023 Table 3
    # NSC masses & symmetrized 1sigma errors (7.69+0.21/-0.25, 8.72+0.07/-0.03, 8.80+0.09/-0.03).
    # NGC 3412 is EXCLUDED: Ashok+2023 Table 1 & Sec V.3 list log(M_BH)=6.85 attributed to Saglia+2016,
    # but NGC 3412 does not appear in Saglia+2016 (nor in KH13, vdB16, or GSH20), whereas Saglia+2016 Table 1
    # gives 6.845+-0.074 for the barred lenticular NGC 4371 (absent from Ashok+2023 Table 1).
    ("NGC3368",         1, 11.01, 6.88, 0.08, 0, 7.69, 0.23, 0, np.nan, "det", 0, "Ashok23(2308.03913);Saglia16(Table1)"),
    ("NGC4501",         1, 10.86, 7.30, 0.08, 0, 8.72, 0.05, 0, np.nan, "det", 0, "Ashok23(2308.03913);Saglia16(Table1)"),
    ("NGC4699",         1, 11.29, 8.25, 0.05, 0, 8.80, 0.06, 0, np.nan, "det", 0, "Ashok23(2308.03913);Saglia16(Table1)"),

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
    # NGC 4244 from De Lorenzi+2013 (1208.2161) & Greene+2020 Table 4 (missing from NSB20 CSV)
    ("NGC4244",         1,  9.30, 5.70, 0.00, 1, 7.20, 0.20, 0, np.nan, "ul_ml1p2",     0, "DeLorenzi13(1208.2161);GSH20(Table4)"),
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
    ("NGC4546-UCD1",    0, np.nan, 6.00, 0.00, 1, 7.50, 0.15, 0, np.nan, "ul_3sigma", 0, "GSH20(Table11)"),
    ("CenA-UCD330",     0, np.nan, 5.00, 0.00, 1, 6.80, 0.15, 0, np.nan, "ul_3sigma", 0, "GSH20(Table11)"),
    ("CenA-UCD320",     0, np.nan, 6.00, 0.00, 1, 6.50, 0.15, 0, np.nan, "ul_3sigma", 0, "GSH20(Table11)"),
]

HEADER = [
    "object", "galtype", "log_mstar",
    "log_mbh", "err_log_mbh", "bh_ulimit",
    "log_mnsc", "err_log_mnsc", "nsc_ulimit",
    "log_q", "log_mbh_alt", "ul_type", "in_nsb20", "sources"
]

# Audited like-for-like HOST galaxy velocity-dispersion table (N=37 catalog galaxies: 6 LTGs + 31 ETGs).
# Explicitly EXCLUDES all 12 nuclear star cluster (NSC) velocity dispersions previously mixed in:
#   - 9 bulgeless spirals from Neumayer & Walcher (2012, Table 1: NGC 300, 428, 1042, 1493, 2139, 3423, 7418, 7424, 7793)
#   - NGC 3621 (43 km/s is NSC sigma; Barth+2009 arXiv:0809.1066)
#   - NGC 4244 (28 km/s is NSC sigma; De Lorenzi+2013 arXiv:1208.2161; GSH20 Table 4 "cluster or galaxy")
#   - IC 342 (33 km/s is NSC sigma; Boker+1999; GSH20 Table 4 "cluster or galaxy")
# Also excludes NGC 5102 (42.3 km/s) and NGC 5206 (35.4 km/s) whose Nguyen+2018 dispersions were
# co-added inside a central 1.5" FOV over the NSC (~23-25 pc) rather than 1 Re, and NGC 3412 (excluded
# from the dynamical BH catalog above).
# Adds verified host sigma_* for the 3 Ashok+2023/Saglia+2016 spirals (NGC 3368, 4501, 4699) and
# 8 ATLAS3D/GSH20 ETGs (NGC 4458, 4474, 4551, 4379, 4387, 4612, 4623, 2778), and uses
# FCC 47 sigma_e = 95.0 km/s (Thater+2023 Table 1) for aperture consistency.
# Format: object, galtype (1=LTG, 2=ETG), log_mstar, sigma_star_kms, sigma_kind, sigma_source
SIGMA_ROWS = [
    # --- 6 Late-Type Galaxies with genuine host/bulge sigma_* (all bulge-bearing massive spirals) ---
    ("MW",              1, 10.78, 105.0, "host_bulge", "KH13(1304.7762_Table1)"),
    ("M31",             1, 10.95, 169.0, "host_bulge", "GSH20(1911.09678_Table8)"),
    ("NGC3031",         1, 10.80, 142.9, "host_bulge", "GSH20(1911.09678_Table6);NW12(1201.4950_Table2)"),
    ("NGC3368",         1, 11.01, 125.0, "host_bulge", "GSH20(1911.09678_Table8);KH13"),
    ("NGC4501",         1, 10.86, 157.4, "host_bulge", "GSH20(1911.09678_Table6);Saglia16"),
    ("NGC4699",         1, 11.29, 181.1, "host_bulge", "GSH20(1911.09678_Table6);Saglia16"),
    # --- 31 Early-Type Galaxies with genuine host/spheroid sigma_* ---
    ("NGC205",          2,  9.03,  40.0, "host_dE",    "GSH20(1911.09678_Table2);Geha06;DeRijcke06"),
    ("M32",             2,  9.03,  77.0, "host_e",     "GSH20(1911.09678_Table7);KH13"),
    ("NGC404",          2,  8.86,  40.0, "host_bulge", "GSH20(1911.09678_Table4);Barth02;Nguyen17"),
    ("NGC1336/FCC47",   2, 10.00,  95.0, "host_e",     "Thater23(2304.13310_Table1_sigma_e)"),
    ("NGC3593",         2, 10.18,  60.0, "host_bulge", "Nguyen22(2110.08476_Sec6.1);Bertola96"),
    ("NGC4458/VCC1146", 2, 10.03,  88.5, "host_e",     "Cappellari13(1208.3522_Table1_log1.947)"),
    ("NGC4474/VCC1242", 2, 10.19,  85.1, "host_e",     "Cappellari13(1208.3522_Table1_log1.930)"),
    ("NGC4551/VCC1630", 2, 10.26,  93.5, "host_e",     "Cappellari13(1208.3522_Table1_log1.971)"),
    ("NGC4379/VCC784",  2, 10.27,  98.6, "host_e",     "Cappellari13(1208.3522_Table1_log1.994)"),
    ("NGC4387/VCC828",  2, 10.18,  99.5, "host_e",     "Cappellari13(1208.3522_Table1_log1.998)"),
    ("NGC4612/VCC1883", 2, 10.27,  86.1, "host_e",     "Cappellari13(1208.3522_Table1_log1.935)"),
    ("NGC4623/VCC1913", 2, 10.17,  76.6, "host_e",     "Cappellari13(1208.3522_Table1_log1.884)"),
    ("NGC2778",         2, 10.50, 175.0, "host_e",     "GSH20(1911.09678_Table7);KH13"),
    ("NGC4578",         2, 10.48, 107.0, "host_e",     "GSH20(1911.09678_Table6);Cappellari13"),
    ("NGC1023",         2, 10.63, 205.0, "host_e",     "GSH20(1911.09678_Table8)"),
    ("NGC3115",         2, 10.87, 230.0, "host_e",     "GSH20(1911.09678_Table8)"),
    ("NGC3384",         2, 10.46, 146.0, "host_e",     "GSH20(1911.09678_Table8)"),
    ("NGC4026",         2, 10.36, 180.0, "host_e",     "GSH20(1911.09678_Table8)"),
    ("NGC4697",         2, 10.63, 177.0, "host_e",     "GSH20(1911.09678_Table7)"),
    ("IC1459",          2, 11.40, 331.0, "host_e",     "GSH20(1911.09678_Table7)"),
    ("NGC4552",         2, 11.42, 251.8, "host_e",     "GSH20(1911.09678_Table6)"),
    ("NGC4486",         2, 11.78, 375.0, "host_e",     "NW12(1201.4950_Table2)"),
    ("NGC4374",         2, 11.56, 296.0, "host_e",     "NW12(1201.4950_Table2);GSH20(1911.09678_Table7)"),
    ("NGC1332",         2, 11.69, 321.0, "host_e",     "NW12(1201.4950_Table2)"),
    ("NGC4261",         2, 11.56, 315.0, "host_e",     "NW12(1201.4950_Table2)"),
    ("NGC4649",         2, 11.69, 385.0, "host_e",     "NW12(1201.4950_Table2)"),
    ("NGC3998",         2, 10.66, 305.0, "host_e",     "NW12(1201.4950_Table2)"),
    ("NGC2787",         2, 10.14, 189.0, "host_e",     "NW12(1201.4950_Table2)"),
    ("NGC3379",         2, 10.83, 206.0, "host_e",     "NW12(1201.4950_Table2);GSH20(1911.09678_Table7)"),
    ("NGC4342",         2, 11.11, 225.0, "host_e",     "NW12(1201.4950_Table2)"),
    ("NGC4291",         2, 10.80, 242.0, "host_e",     "NW12(1201.4950_Table2);GSH20(1911.09678_Table7)"),
]

SIGMA_HEADER = ["object", "galtype", "log_mstar", "sigma_star_kms", "sigma_kind", "sigma_source"]

# Complete deduplicated dynamical BH host sample from Greene, Strader & Ho (2020, arXiv:1911.09678)
# Supplemental Tables 6, 7, 8 (N=111 unique galaxies with both host sigma_* and M_*: 81 E/S0, 30 S).
# Archived here for independent like-for-like host sigma_*(M_*, type) cross-check in Proposition 2.
GSH20_HOST_ROWS = [
    ("IC4296",   "E",  11.7, 322.1, "Table6"),
    ("NGC0307",  "E",  10.9, 204.2, "Table6"),
    ("NGC0584",  "E",  10.9, 189.0, "Table6"),
    ("NGC1320",  "S",  10.9, 141.0, "Table6"),
    ("NGC1398",  "S",  11.4, 233.9, "Table6"),
    ("NGC1600",  "E",  11.7, 293.0, "Table6"),
    ("NGC2784",  "E",  10.7, 188.0, "Table6"),
    ("NGC2974",  "E",  10.9, 227.0, "Table6"),
    ("NGC3031",  "S",  10.8, 142.9, "Table6"),
    ("NGC3079",  "S",  10.8, 145.9, "Table6"),
    ("NGC3414",  "E",  11.0, 205.1, "Table6"),
    ("NGC3627",  "S",  10.9, 122.5, "Table6"),
    ("NGC3640",  "E",  11.1, 176.0, "Table6"),
    ("NGC3923",  "E",  11.3, 222.3, "Table6"),
    ("NGC4151",  "S",  10.8, 156.0, "Table6"),
    ("NGC4281",  "E",  10.9, 227.0, "Table6"),
    ("NGC4339",  "E",  10.2,  95.0, "Table6"),
    ("NGC4371",  "S",  10.7, 142.6, "Table6"),
    ("NGC4434",  "E",  10.3,  98.0, "Table6"),
    ("NGC4501",  "S",  11.2, 157.4, "Table6"),
    ("NGC4552",  "E",  10.9, 251.8, "Table6"),
    ("NGC4570",  "E",  10.6, 170.0, "Table6"),
    ("NGC4578",  "E",  10.3, 107.0, "Table6"),
    ("NGC4621",  "E",  11.1, 224.9, "Table6"),
    ("NGC4699",  "S",  11.2, 181.1, "Table6"),
    ("NGC4762",  "S",  11.0, 134.0, "Table6"),
    ("NGC5018",  "E",  11.4, 209.4, "Table6"),
    ("NGC5419",  "E",  11.8, 367.3, "Table6"),
    ("NGC5813",  "E",  11.4, 230.1, "Table6"),
    ("NGC5846",  "E",  11.3, 237.1, "Table6"),
    ("NGC7049",  "E",  11.4, 245.0, "Table6"),
    ("M32",      "E",   9.0,  77.0, "Table7"),
    ("NGC1332",  "E",  11.1, 328.0, "Table7"),
    ("NGC1374",  "E",  10.6, 167.0, "Table7"),
    ("NGC1399",  "E",  11.4, 315.0, "Table7"),
    ("NGC1407",  "E",  11.6, 276.0, "Table7"),
    ("NGC1550",  "E",  11.2, 270.0, "Table7"),
    ("NGC3091",  "E",  11.5, 297.0, "Table7"),
    ("NGC3377",  "E",  10.5, 145.0, "Table7"),
    ("NGC3379",  "E",  10.8, 206.0, "Table7"),
    ("NGC3608",  "E",  10.9, 182.0, "Table7"),
    ("NGC3842",  "E",  11.6, 270.0, "Table7"),
    ("NGC4291",  "E",  10.7, 242.0, "Table7"),
    ("NGC4374",  "E",  11.5, 296.0, "Table7"),
    ("NGC4472",  "E",  11.7, 300.0, "Table7"),
    ("NGC4473",  "E",  10.8, 190.0, "Table7"),
    ("M87",      "E",  11.6, 324.0, "Table7"),
    ("NGC4486B", "E",   9.5, 185.0, "Table7"),
    ("NGC4649",  "E",  11.5, 380.0, "Table7"),
    ("NGC4697",  "E",  10.9, 177.0, "Table7"),
    ("NGC4751",  "E",  11.0, 355.0, "Table7"),
    ("NGC4889",  "E",  11.9, 347.0, "Table7"),
    ("NGC5077",  "E",  11.2, 222.0, "Table7"),
    ("NGC5328",  "E",  11.5, 333.0, "Table7"),
    ("NGC5516",  "E",  11.4, 328.0, "Table7"),
    ("NGC5576",  "E",  10.9, 183.0, "Table7"),
    ("NGC5845",  "E",  10.4, 239.0, "Table7"),
    ("NGC6086",  "E",  11.5, 318.0, "Table7"),
    ("NGC6861",  "E",  11.1, 389.0, "Table7"),
    ("NGC7619",  "E",  11.5, 292.0, "Table7"),
    ("NGC7768",  "E",  11.6, 257.0, "Table7"),
    ("IC1459",   "E",  11.5, 331.0, "Table7"),
    ("NGC1316",  "E",  11.8, 226.0, "Table7"),
    ("NGC2960",  "E",  11.0, 166.0, "Table7"),
    ("NGC4382",  "E",  11.4, 182.0, "Table7"),
    ("NGC5128",  "E",  11.0, 150.0, "Table7"),
    ("NGC2778",  "E",  10.2, 175.0, "Table7"),
    ("NGC3607",  "E",  11.2, 229.0, "Table7"),
    ("NGC4261",  "E",  11.5, 315.0, "Table7"),
    ("NGC4459",  "E",  10.8, 167.0, "Table7"),
    ("NGC7052",  "E",  11.5, 266.0, "Table7"),
    ("A1836BCG", "E",  11.6, 288.0, "Table7"),
    ("A3565BCG", "E",  11.6, 322.0, "Table7"),
    ("NGC524",   "S0", 11.2, 247.0, "Table8"),
    ("NGC821",   "S0", 10.9, 209.0, "Table8"),
    ("NGC1023",  "S0", 10.8, 205.0, "Table8"),
    ("NGC1194",  "S0", 10.9, 148.0, "Table8"),
    ("NGC1277",  "S0", 11.1, 333.0, "Table8"),
    ("NGC2549",  "S0", 10.2, 145.0, "Table8"),
    ("NGC3115",  "S0", 10.9, 230.0, "Table8"),
    ("NGC3245",  "S0", 10.8, 205.0, "Table8"),
    ("NGC3585",  "S0", 11.2, 213.0, "Table8"),
    ("NGC3998",  "S0", 10.6, 275.0, "Table8"),
    ("NGC4026",  "S0", 10.5, 180.0, "Table8"),
    ("NGC4342",  "S0", 10.4, 225.0, "Table8"),
    ("NGC4526",  "S0", 11.1, 222.0, "Table8"),
    ("NGC4564",  "S0", 10.5, 162.0, "Table8"),
    ("NGC7457",  "S0", 10.2,  67.0, "Table8"),
    ("NGC3384",  "S0", 10.7, 146.0, "Table8"),
    ("NGC3945",  "S0", 10.8, 192.0, "Table8"),
    ("NGC4596",  "S0", 10.7, 136.0, "Table8"),
    ("M31",      "S",  10.8, 169.0, "Table8"),
    ("NGC4258",  "S",  10.8, 115.0, "Table8"),
    ("NGC4594",  "S",  11.4, 240.0, "Table8"),
    ("Circinus", "S",  10.3,  79.0, "Table8"),
    ("NGC1068",  "S",  11.3, 151.0, "Table8"),
    ("NGC1300",  "S",  10.9,  88.0, "Table8"),
    ("NGC2273",  "S",  10.8, 125.0, "Table8"),
    ("NGC2748",  "S",  10.5, 115.0, "Table8"),
    ("NGC2787",  "S",  10.1, 189.0, "Table8"),
    ("NGC3227",  "S",  10.9, 133.0, "Table8"),
    ("NGC3368",  "S",  10.8, 125.0, "Table8"),
    ("NGC3393",  "S",  11.0, 148.0, "Table8"),
    ("NGC3489",  "S",  10.5, 113.0, "Table8"),
    ("NGC4388",  "S",  10.5,  99.0, "Table8"),
    ("NGC4736",  "S",  10.6, 120.0, "Table8"),
    ("NGC4826",  "S",  10.8, 104.0, "Table8"),
    ("NGC4945",  "S",  10.6, 134.0, "Table8"),
    ("NGC7582",  "S",  11.0, 156.0, "Table8"),
    ("IC2560",   "S",  10.9, 141.0, "Table8"),
    ("UGC3789",  "S",  10.9, 107.0, "Table8"),
]

GSH20_SIGMA_HEADER = ["object", "galtype", "hubble_type", "log_mstar", "sigma_star_kms", "table_ref"]


def ols_common_slope(rows_xy_ltg):
    """Joint common-slope OLS: log10(sigma) = a_ETG + delta_LTG * 1_LTG + slope * (logM* - 10)."""
    x = np.array([r[0] - 10.0 for r in rows_xy_ltg], dtype=float)
    y = np.log10(np.array([r[1] for r in rows_xy_ltg], dtype=float))
    ltg = np.array([r[2] for r in rows_xy_ltg], dtype=float)
    X = np.vstack([np.ones(len(x)), ltg, x]).T
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    dof = max(len(x) - 3, 1)
    se = np.sqrt(np.diag(np.linalg.inv(X.T @ X) * float(np.sum(resid ** 2)) / dof))
    return beta, se, float(np.std(resid))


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

    # Benchmark 0: Exact Greene, Strader & Ho (2020, 1911.09678) Tables 2+11 detections (N=14)
    gsh20_q = [1.0, -0.1, -0.6, -0.3, -0.87, -0.8, -0.2, -0.6, -0.4, -1.4, -2.43, -0.89, -0.43, -0.70]
    print(f"\n[Benchmark 0] GSH20 Tables 2+11 detections (N={len(gsh20_q)}): median log(q) = {np.median(gsh20_q):.3f} -> q = {10**np.median(gsh20_q):.3f}")
    q_nsb20 = [((5.58 if r[0]=="NGC404" else r[3]) - r[6]) for r in det_nsb20]
    print(f"[Benchmark 1] NSB20 all detections (N={len(q_nsb20)}, incl. 5 UCDs): median log(q) = {np.median(q_nsb20):.3f} -> q = {10**np.median(q_nsb20):.3f}")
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

    # Write audited like-for-like host velocity dispersion catalog (N=37: 6 LTGs + 31 ETGs)
    with open(SIGMA_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(SIGMA_HEADER)
        for obj, gt, lm, sig, kind, src in SIGMA_ROWS:
            w.writerow([obj, gt, f"{lm:.2f}", f"{sig:.1f}", kind, src])
    b_cat, se_cat, rms_cat = ols_common_slope([(r[2], r[3], 1.0 if r[1] == 1 else 0.0) for r in SIGMA_ROWS])
    n_etg_cat = sum(1 for r in SIGMA_ROWS if r[1] == 2)
    n_ltg_cat = sum(1 for r in SIGMA_ROWS if r[1] == 1)
    print(f"\nWrote {len(SIGMA_ROWS)} audited like-for-like host velocity dispersions to {SIGMA_CSV}")
    print(f"  Catalog host-only common-slope OLS (ETG={n_etg_cat}, LTG={n_ltg_cat}): "
          f"sig10_ETG={10**b_cat[0]:.2f} km/s, sig10_LTG={10**(b_cat[0]+b_cat[1]):.2f} km/s, "
          f"Delta_log_sig={b_cat[1]:+.4f}+-{se_cat[1]:.4f} dex (4*Delta={4*b_cat[1]:+.2f}+-{4*se_cat[1]:.2f} dex), "
          f"slope={b_cat[2]:.4f}+-{se_cat[2]:.4f}, rms={rms_cat:.4f} dex")

    # Write Greene+2020 Tables 6-8 dynamical BH host dispersion catalog (N=111: 81 ETG + 30 LTG)
    with open(GSH20_SIGMA_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(GSH20_SIGMA_HEADER)
        for obj, ht, lm, sig, tref in GSH20_HOST_ROWS:
            gt = 1 if ht == "S" else 2
            w.writerow([obj, gt, ht, f"{lm:.1f}", f"{sig:.1f}", tref])
    b_gsh, se_gsh, rms_gsh = ols_common_slope([(r[2], r[3], 1.0 if r[1] == "S" else 0.0) for r in GSH20_HOST_ROWS])
    print(f"Wrote {len(GSH20_HOST_ROWS)} GSH20 Tables 6-8 host velocity dispersions to {GSH20_SIGMA_CSV}")
    print(f"  GSH20 Tables 6-8 common-slope OLS (ETG=81, LTG=30): "
          f"sig10_ETG={10**b_gsh[0]:.2f} km/s, sig10_LTG={10**(b_gsh[0]+b_gsh[1]):.2f} km/s, "
          f"Delta_log_sig={b_gsh[1]:+.4f}+-{se_gsh[1]:.4f} dex (4*Delta={4*b_gsh[1]:+.2f}+-{4*se_gsh[1]:.2f} dex), "
          f"slope={b_gsh[2]:.4f}+-{se_gsh[2]:.4f}, rms={rms_gsh:.4f} dex")


if __name__ == "__main__":
    main()

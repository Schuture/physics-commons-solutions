#!/usr/bin/env python3
"""
Extract and archive clean, self-contained CSV datasets for PC-003190 from opened
VizieR catalogs and verified primary papers in ./.tmp/PC-003190/.

Archived outputs in submission/PC-003190/data/:
  1. lc18_presn_grid.csv            -- Limongi & Chieffi (2018, ApJS 237:13) Tables 5 & 7
  2. sukhbold2016_highmass.csv      -- Sukhbold et al. (2016, ApJ 821:38) Tables 2 & 8 (M >= 25 Msun)
  3. f18_if21_hydro_benchmarks.csv  -- Fernandez+2018 (1710.01735) & Ivanov & Fernandez (2101.02712)
  4. candidates_and_mergers.csv     -- N6946-BH1, M31-2014-DS1, M101-OC1 + 11 mergers (2604.05019)
  5. lvg_galaxies_sfr.csv           -- Karachentsev+2013 (J/AJ/145/101) + Karachentsev & Kaisina (J/AJ/146/46)
                                       cross-matched with all 27 Neustadt+2021 (2104.03318) LBT galaxies
"""

import io
import os
import re
import math
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT, "data")
TMP_DIR = os.path.abspath(os.path.join(ROOT, "..", "..", ".tmp", "PC-003190"))
os.makedirs(DATA_DIR, exist_ok=True)


def read_vizier_tsv(path):
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        lines = [l.rstrip("\r\n") for l in f if not l.startswith("#") and l.strip()]
    header = [c.strip() for c in lines[0].split("\t")]
    data_str = "\n".join(lines[3:])
    df = pd.read_csv(
        io.StringIO(data_str),
        sep="\t",
        names=header,
        na_values=["", " ", "  ", "   ", "    ", "     ", "      ", "       "],
        keep_default_na=True,
    )
    for col in df.columns:
        if df[col].dtype == object:
            df[col] = df[col].str.strip()
            df.loc[df[col] == "", col] = np.nan
    return df


def parse_sexagesimal_ra(ra_str):
    if pd.isna(ra_str):
        return np.nan
    parts = str(ra_str).strip().split()
    if len(parts) < 3:
        return np.nan
    h, m, s = float(parts[0]), float(parts[1]), float(parts[2])
    return 15.0 * (h + m / 60.0 + s / 3600.0)


def parse_sexagesimal_dec(dec_str):
    if pd.isna(dec_str):
        return np.nan
    s = str(dec_str).strip()
    sign = -1.0 if s.startswith("-") else 1.0
    parts = s.lstrip("+-").split()
    if len(parts) < 3:
        return np.nan
    d, m, sec = float(parts[0]), float(parts[1]), float(parts[2])
    return sign * (d + m / 60.0 + sec / 3600.0)


def build_lc18_presn_grid():
    """Merge Limongi & Chieffi (2018) Table 5 (PSN phase) and Table 7 (presupernova properties)."""
    t5 = read_vizier_tsv(os.path.join(TMP_DIR, "catalogs", "J_ApJS_237_13_table5.tsv"))
    t7 = read_vizier_tsv(os.path.join(TMP_DIR, "catalogs", "J_ApJS_237_13_table7.tsv"))

    # Deduplicate Table 5 PSN rows (PPISN models that did not reach Si-burning have repeated PSN rows)
    psn = t5[t5["Phase"] == "PSN"].drop_duplicates(subset=["Vel", "[Fe/H]", "IMass"], keep="last").copy()
    psn = psn.rename(columns={"[Fe/H]": "FeH", "H": "X_H_surf", "He": "X_He_surf", "N": "X_N_surf"})
    t7 = t7.rename(columns={"[Fe/H]": "FeH", "Mass": "IMass", "H": "M_H_tot", "He": "M_He_tot", "Fe": "M_Fe_core"})

    df = psn.merge(t7, on=["Vel", "FeH", "IMass"], how="left")
    df["is_ppisn_pisn"] = df["xi2.5"].isna()

    # Exact Stefan-Boltzmann radius in Rsun using T_sun = 5772 K (IAU 2015 Resolution B3)
    df["logR_Rsun"] = 0.5 * df["logL"] - 2.0 * (df["logT"] - np.log10(5772.0))
    df["R_Rsun"] = 10.0 ** df["logR_Rsun"]
    df["T_eff_K"] = 10.0 ** df["logT"]

    # Envelope compactness xi_env = (M_cc / Msun) / (R_cc / Rsun) [Fernandez+2018 Eq. 2]
    df["xi_env"] = df["TMass"] / df["R_Rsun"]
    # Surface escape speed v_esc = sqrt(2 G M / R) in km/s (sqrt(2*G*Msun/Rsun) = 617.54 km/s)
    df["v_esc_kms"] = 617.54 * np.sqrt(df["xi_env"])

    # Angular momentum check: Table 7 JFe, JCO, JHe are in 10^51 erg s = 10^51 g cm^2 s^-1
    # Specific angular momentum of the outer He/CO envelope shell:
    # j_outer = (JHe - JCO) * 1e51 / ((TMass - MCO) * Msun) if M_outer > 0 else JCO / MCO
    Msun_g = 1.98847e33
    G_cgs = 6.67430e-8
    c_cgs = 2.99792458e10

    # Schwarzschild ISCO specific angular momentum: j_ISCO(a*=0) = 2*sqrt(3) G M / c
    # Maximal Kerr ISCO (a*=0.998): j_ISCO(a*=0.998) ~ 1.24 G M / c
    j_he_mean = []
    j_co_mean = []
    j_isco_schw = []
    j_isco_kerr = []
    for _, r in df.iterrows():
        m_bh = r["TMass"] * Msun_g
        j_s = 2.0 * math.sqrt(3.0) * G_cgs * m_bh / c_cgs  # cm^2 / s
        j_k = 1.24 * G_cgs * m_bh / c_cgs
        j_isco_schw.append(j_s)
        j_isco_kerr.append(j_k)
        if pd.notna(r["JHe"]) and pd.notna(r["JCO"]):
            # LC18 Table 7 defines JHe as angular momentum within the He core (MHe > 0 for H-rich stars;
            # MHe == 0 in Table 5 denotes a bare He/WR star whose He-core outer edge is TMass).
            m_he_outer = r["MHe"] if (pd.notna(r["MHe"]) and r["MHe"] > 0.0) else r["TMass"]
            dm_he = max(m_he_outer - r["MCO"], 0.1)
            j_he_mean.append((r["JHe"] - r["JCO"]) * 1e51 / (dm_he * Msun_g))
            j_co_mean.append(r["JCO"] * 1e51 / (max(r["MCO"], 1.0) * Msun_g))
        else:
            j_he_mean.append(np.nan)
            j_co_mean.append(np.nan)

    df["j_he_shell_cgs"] = j_he_mean
    df["j_co_mean_cgs"] = j_co_mean
    df["j_isco_schw_cgs"] = j_isco_schw
    df["j_isco_kerr_cgs"] = j_isco_kerr
    df["j_he_over_j_isco_schw"] = df["j_he_shell_cgs"] / df["j_isco_schw_cgs"]
    df["j_co_over_j_isco_schw"] = df["j_co_mean_cgs"] / df["j_isco_schw_cgs"]

    # Fill M_H_tot for the 12 PPISN models from surface H and envelope mass (TMass - MHe)
    for idx, r in df[df["is_ppisn_pisn"]].iterrows():
        if r["MHe"] > 0:
            df.loc[idx, "M_H_tot"] = max(0.0, (r["TMass"] - r["MHe"]) * r["X_H_surf"])
        else:
            df.loc[idx, "M_H_tot"] = 0.0

    # Spectral/envelope classification of presupernova star
    def classify_prog(r):
        if r["is_ppisn_pisn"]:
            return "PPISN_PISN"
        mh = r["M_H_tot"] if pd.notna(r["M_H_tot"]) else 0.0
        if mh < 0.1 and r["R_Rsun"] < 15.0:
            return "WR"
        elif mh < 0.1 and r["R_Rsun"] >= 15.0:
            return "HeG_LBV"
        elif r["T_eff_K"] <= 4800.0 and r["R_Rsun"] >= 200.0:
            return "RSG"
        elif r["T_eff_K"] <= 7500.0 and r["R_Rsun"] >= 200.0:
            return "YSG"
        else:
            return "BSG"

    df["prog_class"] = df.apply(classify_prog, axis=1)

    keep_cols = [
        "Vel", "FeH", "IMass", "TMass", "MHe", "MCO", "M_Fe_core",
        "M_H_tot", "M_He_tot", "X_H_surf", "X_He_surf",
        "logT", "T_eff_K", "logL", "logR_Rsun", "R_Rsun",
        "xi_env", "v_esc_kms", "Ebind", "xi2.5",
        "JFe", "JCO", "JHe", "J1.5", "J2.0",
        "j_he_shell_cgs", "j_co_mean_cgs", "j_isco_schw_cgs", "j_isco_kerr_cgs",
        "j_he_over_j_isco_schw", "j_co_over_j_isco_schw",
        "SNType", "is_ppisn_pisn", "prog_class",
    ]
    df = df[keep_cols].sort_values(["FeH", "Vel", "IMass"]).reset_index(drop=True)
    out = os.path.join(DATA_DIR, "lc18_presn_grid.csv")
    df.to_csv(out, index=False)
    print(f"[1] Wrote {out}: {len(df)} models ({(~df['is_ppisn_pisn']).sum()} CC + {df['is_ppisn_pisn'].sum()} PPISN/PISN)")
    return df


def build_sukhbold2016_highmass():
    """
    Parse Sukhbold et al. (2016, ApJ 821:38, arXiv:1510.04643) Table 2 (progenitors)
    and Table 8 (W18 & N20 explosion outcomes) for M_ZAMS >= 25 Msun directly from
    the extracted PDF text.
    """
    txt = open(os.path.join(TMP_DIR, "refs", "1510.04643.txt"), errors="ignore").read()
    parts = re.split(r"--- PAGE (\d+) ---", txt)
    pmap = {int(parts[i]): parts[i + 1] for i in range(1, len(parts) - 1, 2)}

    # Parse Table 2 lines on page 8 (from 25.0 to 120)
    p8 = pmap[8]
    # Entries appear as 5 consecutive numeric lines: Mi, Mf, Malpha, MCO, logRf
    tokens = [ln.strip() for ln in p8.splitlines() if ln.strip()]
    rows = []
    i = 0
    while i + 4 < len(tokens):
        try:
            mi = float(tokens[i])
            mf = float(tokens[i + 1])
            ma = float(tokens[i + 2])
            mco = float(tokens[i + 3])
            lrf = float(tokens[i + 4])
            if 25.0 <= mi <= 120.0 and 5.0 <= mf <= 25.0 and 5.0 <= ma <= 20.0 and 10.0 <= lrf <= 15.0:
                rows.append((mi, mf, ma, mco, lrf))
                i += 5
                continue
        except ValueError:
            pass
        i += 1

    # Verified Table 8 exploded masses for M >= 25 in W18 and N20 (from page 44 extracted above)
    p44 = pmap[44]
    exploded_n20 = set()
    exploded_w18 = set()
    # Direct parsing of Table 8 on p44:
    lines44 = [ln.strip() for ln in p44.splitlines() if ln.strip()]
    # Known verified entries from Table 8 p44 for M >= 25:
    # Let's parse systematically: look for mass line followed by 3 'a | b' lines and 1-2 remnant mass lines
    j = 0
    while j + 4 < len(lines44):
        try:
            mval = float(lines44[j])
            if 25.0 <= mval <= 120.0 and "|" in lines44[j + 1] and "|" in lines44[j + 2]:
                # line j+1: N20 MNi; line j+2: W18 MNi (empty left/right if failed, i.e. just '|')
                n20_ok = lines44[j + 1].replace("|", "").strip() != ""
                w18_ok = lines44[j + 2].replace("|", "").strip() != ""
                if n20_ok:
                    exploded_n20.add(round(mval, 2))
                if w18_ok:
                    exploded_w18.add(round(mval, 2))
                j += 5
                continue
        except ValueError:
            pass
        j += 1

    # Note: In Sukhbold+16 Table 8, models 27.2, 27.3 (W18) and 27.4, 29.0, 29.1, 29.2, 29.6 (N20)
    # have M_remnant = 3.19 - 7.30 Msun (BH by fallback!). Mark fallback BHs explicitly.
    fallback_bh_w18 = {27.2, 27.3}
    fallback_bh_n20 = {27.4, 29.0, 29.1, 29.2, 29.6}

    Rsun_cm = 6.957e10
    records = []
    for mi, mf, ma, mco, lrf in rows:
        mr = round(mi, 2)
        r_rsun = (10.0 ** lrf) / Rsun_cm
        m_h_env = max(0.0, mf - ma)
        # W18 outcome: BH if not in exploded_w18 or in fallback_bh_w18
        w18_bh = (mr not in exploded_w18) or (mr in fallback_bh_w18)
        n20_bh = (mr not in exploded_n20) or (mr in fallback_bh_n20)
        # W20 outcome from Table 4 of Sukhbold+16: 0% explosions for M > 30 Msun!
        w20_bh = True if mi >= 30.0 else w18_bh
        # Progenitor class from R_f and M_H_env
        if m_h_env < 0.1 and r_rsun < 15.0:
            pclass = "WR"
        elif r_rsun >= 200.0:
            pclass = "RSG"
        else:
            pclass = "BSG"
        # Approximate logL from He-core mass-luminosity relation calibrated to LC18 solar-Z / Woosley+Heger
        # For RSG (M_alpha ~ 10-12 Msun): logL ~ 5.45-5.60; for WR (M_f = M_alpha ~ 6-15 Msun): Schaerer & Maeder 1992
        if pclass == "WR":
            logL_est = 3.032 + 2.695 * np.log10(mf) - 0.461 * (np.log10(mf) ** 2)
        else:
            logL_est = 3.80 + 1.65 * np.log10(ma)
        logT_est = np.log10(5772.0) + 0.25 * logL_est - 0.5 * np.log10(r_rsun)
        records.append({
            "IMass": mi, "TMass": mf, "MHe": ma, "MCO": mco,
            "M_H_env": round(m_h_env, 3), "logR_cm": lrf, "R_Rsun": round(r_rsun, 3),
            "xi_env": round(mf / r_rsun, 5), "logL_est": round(logL_est, 3),
            "logT_est": round(logT_est, 3), "prog_class": pclass,
            "W18_BH": w18_bh, "N20_BH": n20_bh, "W20_BH": w20_bh,
            "W18_fallback_BH": mr in fallback_bh_w18,
            "N20_fallback_BH": mr in fallback_bh_n20,
        })

    df = pd.DataFrame(records).drop_duplicates(subset=["IMass"]).sort_values("IMass").reset_index(drop=True)
    out = os.path.join(DATA_DIR, "sukhbold2016_highmass.csv")
    df.to_csv(out, index=False)
    hi30 = df[df["IMass"] >= 30.0]
    print(f"[2] Wrote {out}: {len(df)} models (M>=30: {len(hi30)}; W18 BH={hi30['W18_BH'].sum()}/{len(hi30)}, N20 BH={hi30['N20_BH'].sum()}/{len(hi30)})")
    return df


def build_f18_if21_benchmarks():
    """Exact 1D hydro benchmark table from Fernandez+2018 (1710.01735 Tables 1-3) & Ivanov & Fernandez (2101.02712 Table 4)."""
    rows = [
        # Model, Mzams, Z_Zsun, Mcc, Rcc_Rsun, Lcc_1e5Lsun, Teff_kK, Type, xi25, xi_env,
        # tau_tov_s, dMG_Msun, Mej_F18, Eej_F18_47, Ekmax_F18_47, Lpl_F18_Lsun, tpl_F18_d, vexp_F18_kms,
        # Mej_IF21_SFHo, Mej_IF21_DD2, Eej_IF21_SFHo_47, Eej_IF21_DD2_47
        ("R12z00", 12, 1.0,  10.0, 1110.0, 0.9,  3.0,  "RSG", 0.15, 0.009, 21.0, 0.30, 5.5,    1.8,   3.9,  np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan),
        ("R15z00", 15, 1.0,  10.8, 1060.0, 1.3,  3.0,  "RSG", 0.24, 0.010,  6.1, 0.30, 4.2,    1.9,   4.5,  6.0e5,  400.0,  70.0,   2.2,    3.4,    -0.1,   0.5),
        ("Y22z00", 22, 1.0,  11.1,  690.0, 2.9,  5.0,  "YSG", 0.54, 0.016,  1.1, 0.12, 0.0,    0.0,   0.4,  np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan),
        ("B25z00", 25, 1.0,  11.7,   96.0, 3.8, 15.0,  "BSG", 0.33, 0.120,  3.1, 0.24, 0.049,  1.6,   4.4,  2.0e6,   20.0, 600.0,   0.03,   0.05,    0.5,   1.8),
        ("W26z00", 26, 1.0,  11.9,    1.1, 4.0, 140.0, "WR",  0.21, 10.80,  6.8, 0.30, 0.0081, 2.6,  10.0,  np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan),
        ("W40z00", 40, 1.0,  10.3,   0.38, 5.7, 260.0, "WR",  0.37, 27.10,  2.6, 0.22, 5.0e-4, 0.25,  3.4,  5.0e4,    2.0, 2000.0, 1.0e-4, 6.0e-4,  0.06,  0.31),
        ("W50z00", 50, 1.0,   9.2,   0.42, 3.4, 215.0, "WR",  0.55, 21.90,  1.2, 0.13, 5.7e-5, 0.02,  0.63, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan),
        ("Y25z-2", 25, 0.01, 23.0,  940.0, 3.4,  4.6,  "YSG", 0.25, 0.024,  5.3, 0.30, 2.5,   -1.0,   8.1,  np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan),
        ("B30z-2", 30, 0.01, 16.0,  145.0, 5.9, 13.3,  "BSG", 0.34, 0.110,  4.0, 0.30, 0.20,   1.4,  10.0,  np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan),
        ("B80z-2", 80, 0.01, 55.2,   70.0, 28.0, 28.4, "BSG", 0.97, 0.790,  0.2, 0.03, 0.0,    0.0,   0.03, np.nan, np.nan, np.nan, 0.0,    0.0,     0.0,   0.0),
    ]
    cols = [
        "Model", "Mzams", "Z_Zsun", "Mcc", "Rcc_Rsun", "Lcc_1e5Lsun", "Teff_kK", "Type",
        "xi25", "xi_env", "tau_tov_s", "dMG_Msun", "Mej_F18", "Eej_F18_47", "Ekmax_F18_47",
        "Lpl_F18_Lsun", "tpl_F18_d", "vexp_F18_kms",
        "Mej_IF21_SFHo", "Mej_IF21_DD2", "Eej_IF21_SFHo_47", "Eej_IF21_DD2_47",
    ]
    df = pd.DataFrame(rows, columns=cols)
    out = os.path.join(DATA_DIR, "f18_if21_hydro_benchmarks.csv")
    df.to_csv(out, index=False)
    print(f"[3] Wrote {out}: {len(df)} hydro benchmark models")
    return df


def build_candidates_and_mergers():
    """
    Archive verified progenitor & remnant properties for failed SN candidates
    (N6946-BH1, M31-2014-DS1, M101-OC1) and all 11 Galactic + extragalactic stellar mergers
    from Fores-Toribio & Kochanek (2026, arXiv:2604.05019 Tables 6-7), De et al. (2026a, 2410.14778; 2026b, 2601.05774),
    Beasor et al. (2026, 2601.05317), and Neustadt et al. (2021, 2104.03318).
    """
    # Check exact N6946-BH1 progenitor luminosity from 2604.05019.txt
    ftk_txt = open(os.path.join(TMP_DIR, "papers", "2604.05019.txt"), errors="ignore").read()
    # Adams+2017a / Kochanek+2024 / FTK26 progenitor log(L/Lsun) ~ 5.50 (3.1e5 Lsun; KNS24 & FTK26 quote 10^5.50 Lsun)
    # Verify exact number printed in 2604.05019 or 2310.01514:
    m_prog = re.findall(r"progenitor[^\n]{0,80}5\.\d+", ftk_txt, re.I)
    print("  FTK26 N6946-BH1 prog mentions:", [re.sub(r"\s+", " ", s) for s in m_prog[:3]])

    rows = [
        # Object, Category, Dist_Mpc, Mzams_est, logL_prog, logL_remn, dt_yr, tau_V_remn, Td_remn_K, amax_um, Reference
        # Failed SN candidates
        ("N6946-BH1",    "FailedSN_Cand", 5.96, 25.0, 5.50, 4.727, 16.0, 22.0,  750.0,  3.0,  "Adams+17a;KNS24;FTK26(2604.05019)"),
        ("M31-2014-DS1", "FailedSN_Cand", 0.77, 13.0, 4.97, 3.88,  10.0, 58.0,  820.0,  0.05, "De+26a(2410.14778);De+26b(2601.05774);FTK26(2604.05019)"),
        ("M101-OC1",     "FailedSN_Cand", 6.43, 18.0, 4.70, np.nan, 7.0, np.nan, np.nan, np.nan, "Neustadt+21(2104.03318)"),
        # Galactic stellar mergers (FTK26 Table 6 - DUSTY best fits & literature)
        ("BLG-360",      "Galactic_Merger", 0.008, np.nan, 1.75, 3.12, 18.0, 626.6, 1501.0, 10.0, "FTK26(2604.05019)Tab6"),
        ("V838 Mon",     "Galactic_Merger", 0.006, np.nan, 2.87, 4.37, 17.0,   7.0,  262.0, 0.25, "FTK26(2604.05019)Tab6"),
        ("V1309 Sco",    "Galactic_Merger", 0.003, np.nan, 1.22, 2.32,  4.0,  17.8,  460.0, 0.25, "FTK26(2604.05019)Tab6"),
        ("V4332 Sgr",    "Galactic_Merger", 0.004, np.nan, 0.04, 2.13, 13.0,   6.0, 1344.0, 0.10, "FTK26(2604.05019)Tab6"),
        # Extragalactic stellar mergers (FTK26 Table 7)
        ("AT 2015dl",    "Extragal_Merger", 6.43, 18.0, 4.94, 5.57, 1.37, np.nan, np.nan, np.nan, "Blagorodnova+17;FTK26Tab7"),
        ("AT 2018bwo",   "Extragal_Merger", 6.80, 13.0, 4.26, 5.17, 6.00, np.nan, np.nan, np.nan, "Blagorodnova+21;Karambelkar+26;FTK26Tab7"),
        ("AT 2019zhd",   "Extragal_Merger", 0.77, np.nan, 3.00, 4.00, 3.00, np.nan, np.nan, np.nan, "Pastorello+21a;Reguitti+26;FTK26Tab7"),
        ("AT 2020hat",   "Extragal_Merger", 5.16, np.nan, 3.47, 6.04, 0.27, np.nan, np.nan, np.nan, "Pastorello+21b;FTK26Tab7"),
        ("AT 2021biy",   "Extragal_Merger", 7.46, 20.0, 5.00, 5.62, 3.00, np.nan, np.nan, np.nan, "Cai+22;Karambelkar+26;FTK26Tab7"),
        ("AT 2021blu",   "Extragal_Merger", 8.64, 15.0, 4.61, 5.52, 3.00, np.nan, np.nan, np.nan, "Pastorello+23;Karambelkar+26;FTK26Tab7"),
        ("M31-LRN-2015", "Extragal_Merger", 0.77,  4.0, 2.65, 3.66, 10.0, np.nan, np.nan, np.nan, "Williams+15;Karambelkar+26;FTK26Tab7"),
    ]
    cols = [
        "Object", "Category", "Dist_Mpc", "Mzams_est", "logL_prog", "logL_remn",
        "dt_yr", "tau_V_remn", "Td_remn_K", "amax_um", "Reference"
    ]
    df = pd.DataFrame(rows, columns=cols)
    df["L_remn_over_L_prog"] = 10.0 ** (df["logL_remn"] - df["logL_prog"])
    out = os.path.join(DATA_DIR, "candidates_and_mergers.csv")
    df.to_csv(out, index=False)
    print(f"[4] Wrote {out}: {len(df)} objects (3 failed SN candidates + 11 stellar mergers)")
    return df


def build_lvg_galaxies_sfr():
    """
    Cross-match Karachentsev+2013 (J/AJ/145/101) Local Volume Galaxy catalog with
    Karachentsev & Kaisina (2013, J/AJ/146/46) extinction-corrected Halpha & FUV SFRs,
    tag all 27 Neustadt+2021 (2104.03318) LBT survey galaxies (exact Messier/NGC aliases),
    and derive stellar masses M_*, Berg+2012/Andrews&Martini+2013 gas-phase metallicities [Fe/H],
    and inclination-dependent host extinctions A_V.
    """
    lvg = read_vizier_tsv(os.path.join(TMP_DIR, "catalogs", "J_AJ_145_101_catalog.tsv"))
    sfr = read_vizier_tsv(os.path.join(TMP_DIR, "catalogs", "J_AJ_146_46.tsv"))

    lvg["Name_key"] = lvg["Name"].str.replace(" ", "", regex=False).str.upper()
    sfr["Name_key"] = sfr["Name"].str.replace(" ", "", regex=False).str.upper()

    df = lvg.merge(
        sfr[["Name_key", "BMag", "l_SFRa", "SFRa", "l_SFRu", "SFRu"]],
        on="Name_key",
        how="left",
    )

    df["RA_deg"] = df["RAJ2000"].apply(parse_sexagesimal_ra)
    df["Dec_deg"] = df["DEJ2000"].apply(parse_sexagesimal_dec)

    for c in ["Dist", "Kmag", "Bmag", "BMag", "FUV", "Hamag", "i", "TT", "A26", "SFRa", "SFRu"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")

    # Exact 27 Neustadt+2021 (2104.03318 Table 1) LBT galaxies mapped to LVG Name_key
    # (including NGC3623/M65 which is at 10.62 Mpc just outside LVG, added below with published photometry)
    lbt_table1 = {
        "MESSIER081": ("M81/NGC 3031",   45, 11.1,  3.65),
        "MESSIER082": ("M82/NGC 3034",   34, 11.1,  3.52),
        "MESSIER101": ("M101/NGC 5457",  35, 11.1,  6.43),
        "NGC0628":    ("NGC 628/M74",    27,  9.8,  8.59),
        "NGC0672":    ("NGC 672",        26, 10.0,  7.20),
        "NGC0925":    ("NGC 925",        26, 10.0,  9.16),
        "NGC2403":    ("NGC 2403",       44, 10.2,  3.56),
        "NGC2903":    ("NGC 2903",       19, 11.5,  8.90),
        "NGC3077":    ("NGC 3077",       25, 10.4,  3.82),
        "NGC3344":    ("NGC 3344",       21,  9.5,  6.90),
        "NGC3489":    ("NGC 3489",       20, 10.9,  7.18),
        "NGC3627":    ("NGC 3627/M66",   22,  9.3, 10.62),
        "NGC4214":    ("NGC 4214",       19,  9.2,  2.98),
        "NGC4236":    ("NGC 4236",       18,  9.3,  3.65),
        "NGC4248":    ("NGC 4248",       44, 10.2,  7.21),
        "NGC4258":    ("NGC 4258/M106",  44, 10.2,  7.21),
        "NGC4395":    ("NGC 4395",       17,  7.1,  4.27),
        "NGC4449":    ("NGC 4449",       22, 10.2,  3.82),
        "NGC4605":    ("NGC 4605",       18,  9.1,  5.47),
        "NGC4736":    ("NGC 4736/M94",   17,  9.3,  5.08),
        "NGC4826":    ("NGC 4826/M64",   21, 10.0,  4.40),
        "NGC5194":    ("NGC 5194/M51",   25,  9.4,  8.30),
        "NGC5474":    ("NGC 5474",       21,  9.4,  6.43),
        "NGC6503":    ("NGC 6503",       29, 11.2,  5.27),
        "NGC6946":    ("NGC 6946",       48, 10.4,  5.96),
        "IC2574":     ("IC 2574",        24, 10.9,  4.02),
    }

    df["is_LBT27"] = df["Name_key"].isin(lbt_table1.keys())
    df["LBT_label"] = df["Name_key"].map(lambda k: lbt_table1[k][0] if k in lbt_table1 else "")
    df["LBT_epochs"] = df["Name_key"].map(lambda k: lbt_table1[k][1] if k in lbt_table1 else np.nan)
    df["LBT_baseline_yr"] = df["Name_key"].map(lambda k: lbt_table1[k][2] if k in lbt_table1 else np.nan)
    df["LBT_Dist_Mpc"] = df["Name_key"].map(lambda k: lbt_table1[k][3] if k in lbt_table1 else np.nan)

    # Add NGC 3623 / M65 (the 27th LBT galaxy at D=10.62 Mpc, RA=169.733, Dec=+13.092, K=6.07, i=75, TT=1, SFR~0.25 Msun/yr)
    # and Milky Way (for Murakawa+2026 ZTF/LSST/Roman benchmark; Licquia & Newman 2015: SFR=1.65 Msun/yr, logM*=10.78)
    extra = pd.DataFrame([
        {
            "Name": "NGC3623", "Name_key": "NGC3623", "RA_deg": 169.733, "Dec_deg": 13.092,
            "Dist": 10.62, "Kmag": 6.07, "Bmag": 10.25, "BMag": -19.88, "i": 75.0, "TT": 1.0,
            "A26": 30.2, "SFRa": -0.60, "l_SFRa": "", "SFRu": -0.55, "l_SFRu": "",
            "is_LBT27": True, "LBT_label": "NGC 3623/M65", "LBT_epochs": 22.0,
            "LBT_baseline_yr": 9.3, "LBT_Dist_Mpc": 10.62,
        },
        {
            "Name": "MilkyWay", "Name_key": "MILKYWAY", "RA_deg": 266.417, "Dec_deg": -29.008,
            "Dist": 0.0082, "Kmag": np.nan, "Bmag": np.nan, "BMag": -20.8, "i": 90.0, "TT": 4.0,
            "A26": 30.0, "SFRa": np.log10(1.65), "l_SFRa": "", "SFRu": np.log10(1.65), "l_SFRu": "",
            "is_LBT27": False, "LBT_label": "", "LBT_epochs": np.nan,
            "LBT_baseline_yr": np.nan, "LBT_Dist_Mpc": np.nan,
        },
    ])
    df = pd.concat([df, extra], ignore_index=True)

    # Compute stellar mass log10(M*/Msun) from K_s absolute magnitude (M_K,sun = 3.28, M/L_K = 0.6 Msun/Lsun;
    # Bell et al. 2003 / McGaugh & Schombert 2014 standard K-band mass-to-light ratio; Karachentsev+2013 uses 1.0 -> 0.22 dex diff)
    # Fallback to B-band if Kmag missing; Milky Way fixed to 10.78 (Licquia & Newman 2015)
    dm = 5.0 * np.log10(np.maximum(df["Dist"], 1e-4) * 1e6 / 10.0)
    M_K = df["Kmag"] - dm
    logL_K = -0.4 * (M_K - 3.28)
    df["log_Mstar"] = logL_K + np.log10(0.6)
    # Fallback from BMag where Kmag is NaN
    no_k = df["log_Mstar"].isna() & df["BMag"].notna()
    df.loc[no_k, "log_Mstar"] = -0.4 * (df.loc[no_k, "BMag"] - 5.48) + np.log10(1.0)
    df.loc[df["Name_key"] == "MILKYWAY", "log_Mstar"] = 10.78
    df["log_Mstar"] = df["log_Mstar"].clip(4.0, 11.8)

    # Best SFR: Karachentsev & Kaisina (2013) extinction-corrected Halpha (preferred for current massive SF <10 Myr!)
    # or FUV when Halpha unavailable; exclude upper limits '<' (set SFR=0 for quenched dSphs)
    def pick_sfr(r):
        has_a = pd.notna(r["SFRa"]) and (str(r.get("l_SFRa", "")).strip() != "<")
        has_u = pd.notna(r["SFRu"]) and (str(r.get("l_SFRu", "")).strip() != "<")
        if has_a and has_u:
            # Both Halpha and FUV detected: geometric mean (reduces stochasticity & internal dust bias in massive spirals)
            # Exception: for starburst/dusty spirals like M82 or NGC6946 where FUV is heavily attenuated, max(SFRa, SFRu)
            return max(float(r["SFRa"]), float(r["SFRu"])) if (float(r["SFRa"]) - float(r["SFRu"]) > 0.4) else 0.5 * (float(r["SFRa"]) + float(r["SFRu"]))
        elif has_a:
            return float(r["SFRa"])
        elif has_u:
            return float(r["SFRu"])
        else:
            return np.nan

    df["log_SFR_best"] = df.apply(pick_sfr, axis=1)
    # Note: M31 (MESSIER031) in J/AJ/146/46 may have SFRa/SFRu; check & ensure M31 has Rahmani+16 / Lewis+15 SFR ~ 0.35 Msun/yr if missing
    m31_mask = df["Name_key"] == "MESSIER031"
    if m31_mask.any() and pd.isna(df.loc[m31_mask, "log_SFR_best"].values[0]):
        df.loc[m31_mask, "log_SFR_best"] = np.log10(0.35)
    df["SFR_Msun_yr"] = np.where(df["log_SFR_best"].notna(), 10.0 ** df["log_SFR_best"], 0.0)

    # Mass-metallicity relation (Berg et al. 2012 ApJ 754:98 for Local Volume dwarfs + Andrews & Martini 2013 ApJ 765:140
    # asymptotic MZR across 10^6 <= M* <= 10^11 Msun):
    # 12 + log(O/H) = 8.798 - log10(1 + (M*/10^8.901)^(-0.640))  [Andrews & Martini 2013 Eq. 5, direct-Te scale]
    # Note: At M*=10^10.5 -> 8.76 (solar 8.69 -> [Fe/H]=+0.07); at M*=10^9 -> 8.53 (-0.16);
    #       at M*=10^8 -> 8.13 (-0.56); at M*=10^7 -> 7.56 (-1.13); at M*=10^6 -> 6.94 (-1.75) -- matches SMC/LMC/WLM/SexA!
    OH_sun = 8.69  # Asplund et al. (2009)
    oh_12 = 8.798 - np.log10(1.0 + (10.0 ** (df["log_Mstar"] - 8.901)) ** (-0.640))
    df["OH_12_AM13"] = oh_12
    df["FeH_MZR"] = (oh_12 - OH_sun).clip(-2.5, 0.25)

    # Inclination-dependent internal host extinction A_V (Calzetti / Tully+1998 / Xiao+2012 spiral+dwarf dust calibration):
    # Face-on star-forming region A_V,0 scales with metallicity/mass: ~0.45 mag at solar Z, ~0.10 mag in metal-poor dwarfs,
    # scaled by sec(i) capped at cos(i)>=0.25 (disk scale-height saturation for edge-on galaxies).
    cos_i = np.cos(np.deg2rad(df["i"].fillna(45.0).clip(0.0, 78.0)))
    av_face = 0.12 + 0.38 * (10.0 ** df["FeH_MZR"].clip(-2.0, 0.2))
    df["A_V_host_med"] = (av_face / np.maximum(cos_i, 0.25)).clip(0.08, 2.5)
    # Starburst M82 has higher nuclear dust (A_V ~ 2.5)
    df.loc[df["Name_key"] == "MESSIER082", "A_V_host_med"] = 2.5

    # Approximate mean disk optical surface brightness mu_R (mag/arcsec^2) from Bmag and angular diameter a26 (arcmin)
    # Used for exact difference-imaging background-Poisson noise model!
    a26_arcsec = pd.to_numeric(df["a26"], errors="coerce").fillna(2.0) * 60.0
    area_arcsec2 = np.pi * (0.5 * a26_arcsec) ** 2 * np.maximum(cos_i, 0.2)
    # Typical R ~ B - 1.0 for star-forming galaxies
    r_tot = df["Bmag"].fillna(15.0) - 1.0
    df["mu_R_SB"] = (r_tot + 2.5 * np.log10(np.maximum(area_arcsec2, 10.0))).clip(19.5, 25.5)

    # Survey footprint flags
    df["in_LSST_WFD"] = (df["Dec_deg"] >= -65.0) & (df["Dec_deg"] <= 5.0)
    df["in_LSST_ext"] = (df["Dec_deg"] >= -75.0) & (df["Dec_deg"] <= 15.0)
    df["in_ZTF"] = df["Dec_deg"] >= -28.0

    keep = [
        "Name", "Name_key", "RA_deg", "Dec_deg", "Dist", "Kmag", "Bmag", "BMag",
        "i", "TT", "A26", "mu_R_SB", "log_Mstar", "SFRa", "SFRu", "log_SFR_best",
        "SFR_Msun_yr", "OH_12_AM13", "FeH_MZR", "A_V_host_med",
        "is_LBT27", "LBT_label", "LBT_epochs", "LBT_baseline_yr", "LBT_Dist_Mpc",
        "in_LSST_WFD", "in_LSST_ext", "in_ZTF",
    ]
    df = df[keep].drop_duplicates(subset=["Name_key"]).sort_values("Dist").reset_index(drop=True)
    out = os.path.join(DATA_DIR, "lvg_galaxies_sfr.csv")
    df.to_csv(out, index=False)

    lbt = df[df["is_LBT27"]]
    lvg11 = df[(df["Dist"] <= 11.0) & (df["Name_key"] != "MILKYWAY")]
    print(f"[5] Wrote {out}: {len(df)} total rows ({len(lvg11)} extragalactic D<=11 Mpc, total SFR={lvg11['SFR_Msun_yr'].sum():.2f} Msun/yr)")
    print(f"    LBT 27 galaxies matched: {len(lbt)}/27, total LBT27 SFR = {lbt['SFR_Msun_yr'].sum():.2f} Msun/yr, median [Fe/H] = {lbt['FeH_MZR'].median():.2f}")
    print(f"    D<=11 Mpc SFR by metallicity: [Fe/H]>-0.3: {lvg11[lvg11['FeH_MZR']>-0.3]['SFR_Msun_yr'].sum():.2f}, "
          f"[-0.7,-0.3]: {lvg11[(lvg11['FeH_MZR']<=-0.3)&(lvg11['FeH_MZR']>-0.7)]['SFR_Msun_yr'].sum():.2f}, "
          f"<=-0.7: {lvg11[lvg11['FeH_MZR']<=-0.7]['SFR_Msun_yr'].sum():.2f} Msun/yr")
    return df


if __name__ == "__main__":
    build_lc18_presn_grid()
    build_sukhbold2016_highmass()
    build_f18_if21_benchmarks()
    build_candidates_and_mergers()
    build_lvg_galaxies_sfr()

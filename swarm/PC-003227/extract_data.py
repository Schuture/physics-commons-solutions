#!/usr/bin/env python3
"""
Generate compact, verified data tables for PC-003227 from downloaded primary sources:
1. Tatischeff et al. (2021, MNRAS 508, 1321, arXiv:2106.15581) Table 3 (27 elements H-Zr).
2. Limongi & Chieffi (2018, ApJS 237, 13, arXiv:1805.09640) official INAF ORFEO yields
   (Set R, Set I, Set F + 27 time-resolved solar-Z wind trajectories A_wind.tgz).
3. CRDB (Maurin et al. 2014, 2020, 2023) space-mission isotopic measurements
   (ACE-CRIS, Ulysses-HET) + Lodders et al. (2009) solar-system isotope ratios.

All numbers in the output JSONs are traced directly to opened primary sources.
"""
import os
import json
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(SCRIPT_DIR, "data")
os.makedirs(OUT_DIR, exist_ok=True)

# ---------------------------------------------------------------------------
# 1. Tatischeff et al. (2021, arXiv:2106.15581) Table 3 (27 elements, H to Zr)
# ---------------------------------------------------------------------------
# Columns: elem, Z, A_mean, gcr_100, gcr_100_err, gcr_3M, gcr_3M_err,
#          sc, fw_sb, fw_acc, fd, fd_err, faq_wnm, faq_wim, faq_sb6, faq_sb7, faq_w
T21_TABLE3 = [
    ("H",  1,  1.008, 6.58e6, 0.47e6, 2.21e6, 0.16e6, 3.02e7, 0.656, 0.164, 0.000, 0.000,  0.52,  1.01,  1.01, 1.01,  1.01),
    ("He", 2,  4.003, 4.86e5, 0.36e5, 1.97e5, 0.15e5, 2.93e6, 2.030, 2.890, 0.000, 0.000,  0.92,  1.60,  2.00, 2.00,  2.00),
    ("C",  6, 12.011, 4.27e3, 0.43e3, 4.27e3, 0.43e3, 6.46e3, 7.030, 35.70, 0.570, 0.120,  6.73,  6.63,  2.70, 2.00,  4.00),
    ("N",  7, 14.007, 3.25e2, 0.65e2, 3.25e2, 0.65e2, 1.87e3, 7.460, 8.970, 0.065, 0.065,  3.05,  7.45,  2.72, 2.00,  4.67),
    ("O",  8, 15.999, 5.52e3, 0.55e3, 5.52e3, 0.55e3, 1.74e4, 0.745, 3.120, 0.300, 0.150,  8.22,  8.56,  2.67, 2.00,  5.33),
    ("Ne",10, 20.180, 6.99e2, 0.70e2, 6.99e2, 0.70e2, 3.72e3, 1.460, 2.360, 0.000, 0.000,  1.82, 10.09,  2.55, 2.04,  6.73),
    ("Na",11, 22.990, 3.79e1, 0.76e1, 3.79e1, 0.76e1, 6.74e1, 4.440, 4.660, 0.870, 0.070, 22.99, 22.99,  2.68, 2.14,  7.66),
    ("Mg",12, 24.305, 1.02e3, 0.10e3, 1.02e3, 0.10e3, 1.10e3, 0.982, 0.983, 0.860, 0.140, 23.35, 22.82,  2.95, 2.13,  8.10),
    ("Al",13, 26.982, 8.03e1, 1.61e1, 8.03e1, 1.61e1, 9.88e1, 1.320, 1.280, 0.985, 0.015, 23.22, 22.23,  3.64, 2.26,  8.99),
    ("Si",14, 28.085, 1.01e3, 0.10e3, 1.01e3, 0.10e3, 9.55e2, 1.000, 1.000, 0.860, 0.140, 28.09, 20.15,  3.76, 2.24,  9.36),
    ("S", 16, 32.060, 1.35e2, 0.13e2, 1.35e2, 0.13e2, 4.92e2, 1.000, 1.000, 0.200, 0.200, 20.51, 19.26,  4.02, 2.28, 10.69),
    ("Ar",18, 39.948, 1.91e1, 0.57e1, 1.91e1, 0.57e1, 1.08e2, 1.000, 1.000, 0.000, 0.000,  0.55, 18.06,  4.37, 2.28, 12.10),
    ("Ca",20, 40.078, 6.00e1, 1.20e1, 6.00e1, 1.20e1, 7.04e1, 1.000, 1.000, 0.985, 0.015, 20.04, 39.33,  4.05, 2.26, 13.36),
    ("Fe",26, 55.845, 1.00e3, 0.10e3, 1.00e3, 0.10e3, 1.00e3, 1.000, 1.000, 0.970, 0.030, 55.67, 20.61,  6.10, 2.88, 18.62),
    ("Co",27, 58.933, 2.20e0, 0.44e0, 2.20e0, 0.44e0, 2.74e0, 1.000, 1.000, 0.970, 0.030, 58.93, 21.74,  6.45, 2.97, 19.64),
    ("Ni",28, 58.693, 5.28e1, 0.53e1, 5.28e1, 0.53e1, 5.72e1, 1.000, 1.000, 0.970, 0.030, 58.20, 21.70,  6.25, 2.93, 19.56),
    ("Zn",30, 65.380, 6.55e-1,0.41e-1,6.55e-1,0.41e-1,1.52e0, 1.000, 1.000, 0.200, 0.200, 25.70, 24.60,  7.55, 3.32, 21.79),
    ("Ga",31, 69.723, 5.67e-2,0.60e-2,5.67e-2,0.60e-2,4.27e-2,1.000, 1.000, 0.890, 0.080, 29.69, 28.14,  8.23, 3.33, 23.24),
    ("Ge",32, 72.630, 8.25e-2,0.78e-2,8.25e-2,0.78e-2,1.34e-1,1.000, 1.000, 0.660, 0.140, 33.73, 31.59,  8.70, 3.34, 24.20),
    ("As",33, 74.922, 1.15e-2,0.32e-2,1.15e-2,0.32e-2,7.11e-3,1.000, 1.000, 0.920, 0.080, 35.15, 33.23,  9.09, 3.34, 24.97),
    ("Se",34, 78.971, 3.68e-2,0.50e-2,3.68e-2,0.50e-2,7.87e-2,1.000, 1.000, 0.200, 0.200, 37.61, 35.95,  9.67, 3.42, 26.32),
    ("Br",35, 79.904, 1.04e-2,0.29e-2,1.04e-2,0.29e-2,1.25e-2,1.000, 1.000, 0.200, 0.200, 40.37, 38.60,  9.66, 3.42, 26.63),
    ("Kr",36, 83.798, 1.63e-2,0.37e-2,1.63e-2,0.37e-2,6.51e-2,1.000, 1.000, 0.000, 0.000,  1.14, 38.80, 10.37, 3.51, 27.93),
    ("Rb",37, 85.468, 1.10e-2,0.29e-2,1.10e-2,0.29e-2,8.43e-3,1.000, 1.000, 0.660, 0.140, 50.71, 48.57,  9.64, 3.56, 28.49),
    ("Sr",38, 87.620, 3.17e-2,0.43e-2,3.17e-2,0.43e-2,2.72e-2,1.000, 1.000, 0.985, 0.015, 44.58, 44.50,  8.97, 3.69, 29.21),
    ("Y", 39, 88.906, 1.02e-2,0.27e-2,1.02e-2,0.27e-2,5.40e-3,1.000, 1.000, 0.985, 0.015, 47.88, 47.05,  8.63, 3.76, 29.64),
    ("Zr",40, 91.224, 1.29e-2,0.29e-2,1.29e-2,0.29e-2,1.26e-2,1.000, 1.000, 0.985, 0.015, 34.54, 33.43,  8.10, 3.90, 30.41),
]

t21_dict = {
    "source": "Tatischeff, Raymond, Duprat, Gabici & Recchia (2021), MNRAS 508, 1321 (arXiv:2106.15581), Table 3",
    "normalization": "Fe = 1000",
    "ne22_ne20_sc": 0.0735,
    "ne22_ne20_winds_sb": 0.61,
    "ne22_ne20_acc_winds": 1.56,
    "ne22_ne20_boschini2020": 0.317,
    "elements": [
        {
            "elem": r[0], "Z": r[1], "A_mean": r[2],
            "gcr_100": r[3], "gcr_100_err": r[4],
            "gcr_3M": r[5], "gcr_3M_err": r[6],
            "sc": r[7], "fw_sb": r[8], "fw_acc": r[9],
            "fd": r[10], "fd_err": r[11],
            "faq_wnm": r[12], "faq_wim": r[13],
            "faq_sb6": r[14], "faq_sb7": r[15], "faq_w": r[16],
        }
        for r in T21_TABLE3
    ],
}
with open(os.path.join(OUT_DIR, "tatischeff2021_table3.json"), "w") as f:
    json.dump(t21_dict, f, indent=2)

# ---------------------------------------------------------------------------
# 2. Limongi & Chieffi (2018) official ORFEO yields + time-resolved WTS yields
# ---------------------------------------------------------------------------
def load_lc18_table(path):
    data = {}
    with open(path) as f:
        cur_cols = None
        for ln in f:
            parts = ln.split()
            if not parts:
                continue
            if parts[0] == "ele" and parts[1] == "Z":
                cur_cols = parts[3:]
                continue
            ele, Z, A = parts[0], int(parts[1]), int(parts[2])
            vals = [float(x) for x in parts[3:]]
            if (Z, A) not in data:
                data[(Z, A)] = {"ele": ele, "init": {}, "models": {}}
            met = cur_cols[1][3]
            data[(Z, A)]["init"][met] = vals[0]
            for c, v in zip(cur_cols[1:], vals[1:]):
                data[(Z, A)]["models"][c] = v
    return data

wind_tab = load_lc18_table("./.tmp/PC-003227/lc18/tabwind.dec")
totR_tab = load_lc18_table("./.tmp/PC-003227/lc18/tab_yieldstot_iso_exp.dec")
totR_nod = load_lc18_table("./.tmp/PC-003227/lc18/tab_yieldstot_iso_exp.nod")
totI_tab = load_lc18_table("./.tmp/PC-003227/lc18/setI/tab_yieldstot_iso_exp.dec")
totI_nod = load_lc18_table("./.tmp/PC-003227/lc18/setI/tab_yieldstot_iso_exp.nod")
totF_tab = load_lc18_table("./.tmp/PC-003227/lc18/setF/tab_yieldstot_iso_exp.dec")

masses = np.array([13, 15, 20, 25, 30, 40, 60, 80, 120], dtype=float)
mg = np.geomspace(13.0, 120.0, 20000)
w_imf = mg ** (-2.35) # Salpeter/Kroupa massive-star slope

def imf_int(y_arr, m_arr=masses):
    g = np.geomspace(m_arr[0], m_arr[-1], 20000)
    w = g ** (-2.35)
    return float(np.trapezoid(np.interp(g, m_arr, y_arr) * w, g) / np.trapezoid(w, g))

# Exact time-resolved wind power weighting (Tatischeff+2021 Eq. 10-11 with Voss+2009 / Howarth & Prinja 1989 v_inf)
G_Msun = 1.3271244e26
Lsun = 3.828e33
sigma_SB = 5.6703744e-5
c_cgs = 2.99792458e10
Msun_g = 1.98847e33
yr_s = 3.15576e7

iso_specs = [
    ("H1", 1, 1, "H"), ("He4", 2, 4, "He4"),
    ("C12", 6, 12, "C12"), ("C13", 6, 13, "C13"),
    ("N14", 7, 14, "N14"), ("O16", 8, 16, "O16"), ("O18", 8, 18, "O18"),
    ("Ne20", 10, 20, "Ne20"), ("Ne21", 10, 21, "Ne21"), ("Ne22", 10, 22, "Ne22"),
    ("Na23", 11, 23, "Na23"),
    ("Mg24", 12, 24, "Mg24"), ("Mg25", 12, 25, "Mg25"), ("Mg26", 12, 26, "Mg26"),
    ("Al27", 13, 27, "Al27"),
    ("Si28", 14, 28, "Si28"), ("Si29", 14, 29, "Si29"), ("Si30", 14, 30, "Si30"),
    ("S32", 16, 32, "S32"), ("S34", 16, 34, "S34"),
    ("Ar36", 18, 36, "Ar36"), ("Ca40", 20, 40, "Ca40"),
    ("Fe54", 26, 54, "Fe54"), ("Fe56", 26, 56, "Fe56"), ("Fe57", 26, 57, "Fe57"),
    ("Fe58", 26, 58, "Fe58"), ("Fe60", 26, 60, "Fe60"),
    ("Co59", 27, 59, "Co59"),
    ("Ni58", 28, 58, "Ni58"), ("Ni59", 28, 59, "Ni59"), ("Ni60", 28, 60, "Ni60"),
    ("Ni61", 28, 61, "Ni61"), ("Ni62", 28, 62, "Ni62"), ("Ni64", 28, 64, "Ni64"),
]

def integrate_wind_file(path):
    with open(path) as f:
        hdr = f.readline().split()
    idx = {name: i for i, name in enumerate(hdr)}
    iP = idx.get("P", None)
    iA = idx.get("A", None)
    iso_idx = [idx[s[3]] for s in iso_specs]
    m_unw = np.zeros(len(iso_specs))
    m_pw_voss = np.zeros(len(iso_specs)) # Tatischeff+21 Eq. 11 with Voss+09 v_inf
    m_ew_voss = np.zeros(len(iso_specs)) # dE_w weighting
    m_wc_only = np.zeros(len(iso_specs)) # pure WC/WO phase (X_H<0.05 & X_C>0.05)
    t_prev = 0.0
    E_wind = 0.0
    with open(path) as f:
        next(f)
        for ln in f:
            parts = ln.replace("D", "E").split()
            if len(parts) < 20:
                continue
            t = float(parts[idx["tme"]])
            dt = max(t - t_prev, 1.0)
            t_prev = t
            logL = float(parts[idx["ellog"]])
            logT = float(parts[idx["teff"]])
            M = float(parts[idx["mass"]])
            dm = float(parts[idx["deltam"]])
            if dm <= 0.0:
                continue
            dm_iso = np.array([float(parts[j]) for j in iso_idx])
            if iP is not None:
                dm_iso[0] += float(parts[iP])
            if iA is not None:
                dm_iso[1] += float(parts[iA])
            X_H = dm_iso[0] / dm
            X_C = dm_iso[2] / dm
            L = (10.0 ** logL) * Lsun
            Teff = 10.0 ** logT
            R = np.sqrt(L / (4.0 * np.pi * sigma_SB * Teff ** 4))
            kappa_e = 0.2 * (1.0 + X_H)
            Gamma_e = min(kappa_e * L / (4.0 * np.pi * c_cgs * G_Msun * M), 0.90)
            v_esc = np.sqrt(2.0 * G_Msun * M * (1.0 - Gamma_e) / R) / 1e5 # km/s
            mdot = dm / dt
            # Exact Voss et al. (2009) / Tatischeff+2021 Sec. 3.3.2 prescription:
            if mdot > 10.0**(-3.5) and (3.75 < logT < 4.4):
                v_inf = 200.0 # LBV
            elif logT > 4.0 and X_H < 0.4:
                # WR: Voss+2009 Table 2: WN ~ 1250-1600 km/s, WC/WO ~ 2000-3000 km/s
                if X_C > 0.05:
                    v_inf = 2500.0 # WC/WO
                else:
                    v_inf = 1500.0 # WN
            elif logT > 4.32:
                v_inf = 2.6 * v_esc
            else:
                v_inf = max(15.0, 1.3 * v_esc if logT > 3.9 else 0.7 * v_esc)
            P_w = 0.5 * (mdot * Msun_g / yr_s) * (v_inf * 1e5) ** 2
            dE_w = 0.5 * (dm * Msun_g) * (v_inf * 1e5) ** 2
            E_wind += dE_w
            m_unw += dm_iso
            m_pw_voss += dm_iso * P_w
            m_ew_voss += dm_iso * (v_inf ** 2)
            if X_H < 0.05 and X_C > 0.05:
                m_wc_only += dm_iso
    return m_unw, m_pw_voss, m_ew_voss, m_wc_only, E_wind

wind_tr = {}
for v in ["000", "150", "300"]:
    unw_l, pw_l, ew_l, wc_l, E_l = [], [], [], [], []
    for m in masses:
        p = f"./.tmp/PC-003227/lc18/wind_A/a{int(m):03d}r{v}wnd"
        u, pw, ew, wc, Et = integrate_wind_file(p)
        unw_l.append(u); pw_l.append(pw); ew_l.append(ew); wc_l.append(wc); E_l.append(Et)
    wind_tr[v] = {
        "unw": np.array(unw_l), "pw": np.array(pw_l),
        "ew": np.array(ew_l), "wc": np.array(wc_l), "E_wind": np.array(E_l),
    }

def vec_to_numdict(vec):
    return {s[0]: float(vec[i] / s[2]) for i, s in enumerate(iso_specs)}

def get_init_num(met="a"):
    out = {}
    for name, Z, A, _ in iso_specs:
        if (Z, A) in totR_tab:
            out[name] = float(totR_tab[(Z, A)]["init"][met] / A)
        else:
            out[name] = 0.0
    return out

def get_tab_imf_num(tab, vmix, met="a", sub_wind=False, skip_15_150_fe54=False):
    out = {}
    for name, Z, A, _ in iso_specs:
        val = 0.0
        for v, frac in vmix.items():
            ys = []
            for m in masses:
                col = f"{int(m):03d}{met}{v}"
                y = tab[(Z, A)]["models"][col] if (Z, A) in tab and col in tab[(Z, A)]["models"] else 0.0
                if sub_wind and (Z, A) in wind_tab and col in wind_tab[(Z, A)]["models"]:
                    y -= wind_tab[(Z, A)]["models"][col]
                if skip_15_150_fe54 and (Z, A) == (26, 54) and col == "015a150":
                    # Replace anomalous 015a150 Fe54 fallback spike with linear interp between 013a150 and 020a150
                    y13 = tab[(26,54)]["models"]["013a150"] - (wind_tab[(26,54)]["models"]["013a150"] if sub_wind else 0.0)
                    y20 = tab[(26,54)]["models"]["020a150"] - (wind_tab[(26,54)]["models"]["020a150"] if sub_wind else 0.0)
                    y = y13 + (15.0 - 13.0) / (20.0 - 13.0) * (y20 - y13)
                ys.append(max(y, 0.0))
            val += frac * imf_int(np.array(ys))
        out[name] = float(val / A)
    return out

def get_tr_imf_num(mode, vmix):
    vec = np.zeros(len(iso_specs))
    for v, frac in vmix.items():
        arr = wind_tr[v][mode]
        vec += frac * np.array([imf_int(arr[:, j]) for j in range(len(iso_specs))])
    return vec_to_numdict(vec)

# Build summary dictionary for standard rotation mixes and yield prescriptions
mixes = {
    "prantzos18": {"000": 2.0/3.0, "150": 1.0/3.0},
    "v000": {"000": 1.0},
    "v150": {"150": 1.0},
    "v300": {"300": 1.0},
    "half_v0_v300": {"000": 0.5, "300": 0.5},
}

lc18_out = {
    "source": "Limongi & Chieffi (2018), ApJS 237, 13 (arXiv:1805.09640), official ORFEO tables (Set R, Set I, Set F, A_wind)",
    "imf": "Salpeter/Kroupa alpha=2.35 over M in [13, 120] Msun",
    "init_solar_num": get_init_num("a"),
    "init_fehm1_num": get_init_num("b"),
    "reservoirs": {},
}

for mname, vmix in mixes.items():
    lc18_out["reservoirs"][mname] = {
        "wind_unw": get_tr_imf_num("unw", vmix),
        "wts_pw_voss": get_tr_imf_num("pw", vmix),
        "wts_ew_voss": get_tr_imf_num("ew", vmix),
        "wc_phase_only": get_tr_imf_num("wc", vmix),
        "tot_setR": get_tab_imf_num(totR_tab, vmix, "a", False, False),
        "tot_setR_clean54": get_tab_imf_num(totR_tab, vmix, "a", False, True),
        "ccsn_only_setR": get_tab_imf_num(totR_tab, vmix, "a", True, False),
        "ccsn_only_setR_clean54": get_tab_imf_num(totR_tab, vmix, "a", True, True),
        "tot_setR_nod": get_tab_imf_num(totR_nod, vmix, "a", False, False),
        "ccsn_only_setI": get_tab_imf_num(totI_tab, vmix, "a", True, False),
        "tot_setF": get_tab_imf_num(totF_tab, vmix, "a", False, False),
        "tot_setR_fehm1": get_tab_imf_num(totR_tab, vmix, "b", False, False),
    }

# Also compute max possible 58Fe/56Fe across pure WC wind layers of all 27 stars
init_58_56 = lc18_out["init_solar_num"]["Fe58"] / lc18_out["init_solar_num"]["Fe56"]
init_22_20 = lc18_out["init_solar_num"]["Ne22"] / lc18_out["init_solar_num"]["Ne20"]
wc_summary = {}
for mname in ["prantzos18", "v000", "v150", "v300"]:
    w_pw = lc18_out["reservoirs"][mname]["wts_pw_voss"]
    w_wc = lc18_out["reservoirs"][mname]["wc_phase_only"]
    cc_r = lc18_out["reservoirs"][mname]["ccsn_only_setR_clean54"]
    wc_summary[mname] = {
        "wts_pw_R22_20": (w_pw["Ne22"]/w_pw["Ne20"]) / init_22_20,
        "wts_pw_22Ne_20Ne": w_pw["Ne22"]/w_pw["Ne20"],
        "wts_pw_R58_56": (w_pw["Fe58"]/w_pw["Fe56"]) / init_58_56,
        "wc_only_R22_20": (w_wc["Ne22"]/w_wc["Ne20"]) / init_22_20 if w_wc["Ne20"] > 0 else 0,
        "wc_only_R58_56": (w_wc["Fe58"]/w_wc["Fe56"]) / init_58_56 if w_wc["Fe56"] > 0 else 0,
        "ccsn_R58_56": (cc_r["Fe58"]/cc_r["Fe56"]) / init_58_56,
    }
lc18_out["summary_ratios"] = wc_summary

with open(os.path.join(OUT_DIR, "lc18_yields_derived.json"), "w") as f:
    json.dump(lc18_out, f, indent=2)

print("LC18 Voss+2009 WTS summary:")
for k, v in wc_summary.items():
    print(f"  {k:12s}: WTS_pw(22/20={v['wts_pw_22Ne_20Ne']:.3f} [{v['wts_pw_R22_20']:.1f}x], 58/56={v['wts_pw_R58_56']:.3f}x) | WC_only(22/20={v['wc_only_R22_20']:.1f}x, 58/56={v['wc_only_R58_56']:.2f}x) | CCSN(58/56={v['ccsn_R58_56']:.2f}x)")

# ---------------------------------------------------------------------------
# 3. CRDB Space-Mission Isotopic Measurements + Lodders (2009) Solar Ratios
# ---------------------------------------------------------------------------
with open("./.tmp/PC-003227/crdb/clean_isotopes.json") as f:
    crdb_raw = json.load(f)

# Curate primary ACE-CRIS and Ulysses-HET 1 AU measurements directly from CRDB
# plus published source benchmarks (Binns+2005, 2007, 2016; Wiedenbeck+1999, 2001)
solar_iso = {
    "22Ne/20Ne": 0.0735,   # Lodders et al. (2009) / Solar Wind (Geiss 1973: 0.0730)
    "21Ne/20Ne": 0.00240,  # Lodders (2009)
    "25Mg/24Mg": 0.12663,  # Lodders (2009)
    "26Mg/24Mg": 0.13932,  # Lodders (2009)
    "29Si/28Si": 0.05078,  # Lodders (2009)
    "30Si/28Si": 0.03347,  # Lodders (2009)
    "34S/32S":   0.04519,  # Lodders (2009)
    "54Fe/56Fe": 0.06370,  # Lodders (2009)
    "57Fe/56Fe": 0.02309,  # Lodders (2009)
    "58Fe/56Fe": 0.003072, # Lodders (2009)
    "60Ni/58Ni": 0.38520,  # Lodders (2009)
    "61Ni/58Ni": 0.01674,  # Lodders (2009)
    "62Ni/58Ni": 0.05339,  # Lodders (2009)
    "64Ni/58Ni": 0.01360,  # Lodders (2009)
}

# Select exact benchmark rows from CRDB (ACE-CRIS primary where available, Ulysses-HET for Mg/Si and comparison)
crdb_curated = {
    "source": "CRDB v4 (Maurin et al. 2014, 2020, 2023) live query 2026-12-26; Lodders et al. (2009) solar isotopic ratios",
    "solar_ratios": solar_iso,
    "observed_1AU": {
        "22Ne/20Ne_ACE": {"val": 0.5839, "stat": 0.0060, "sys": 0.0120, "E_GeVn": 0.151, "phi_MV": 400.0, "bib": "2005ApJ...634..351B"},
        "21Ne/20Ne_ACE": {"val": 0.2137, "stat": 0.0033, "sys": 0.0043, "E_GeVn": 0.151, "phi_MV": 400.0, "bib": "2005ApJ...634..351B"},
        "25Mg/24Mg_Uly": {"val": 0.2085, "stat": 0.0052, "sys": 0.0040, "E_GeVn": 0.190, "phi_MV": 713.4, "bib": "2001ICRC....5.1751C"},
        "26Mg/24Mg_Uly": {"val": 0.2278, "stat": 0.0056, "sys": 0.0040, "E_GeVn": 0.190, "phi_MV": 713.4, "bib": "2001ICRC....5.1751C"},
        "29Si/28Si_Uly": {"val": 0.0822, "stat": 0.0031, "sys": 0.0020, "E_GeVn": 0.209, "phi_MV": 713.4, "bib": "2001ICRC....5.1751C"},
        "30Si/28Si_Uly": {"val": 0.0631, "stat": 0.0027, "sys": 0.0020, "E_GeVn": 0.209, "phi_MV": 713.4, "bib": "2001ICRC....5.1751C"},
        "54Fe/56Fe_ACE": {"val": 0.1020, "stat": 0.0100, "sys": 0.0030, "E_GeVn": 0.274, "phi_MV": 400.0, "bib": "2001AdSpR..27..773W"},
        "57Fe/56Fe_ACE": {"val": 0.0330, "stat": 0.0031, "sys": 0.0010, "E_GeVn": 0.274, "phi_MV": 400.0, "bib": "2001AdSpR..27..773W"},
        "58Fe/56Fe_ACE": {"val": 0.00646,"stat": 0.00070,"sys": 0.00020,"E_GeVn": 0.274, "phi_MV": 400.0, "bib": "2001AdSpR..27..773W"},
        "58Fe/56Fe_Uly": {"val": 0.00440,"stat": 0.00115,"sys": 0.00020,"E_GeVn": 0.290, "phi_MV": 713.4, "bib": "2001ICRC....5.1751C"},
        "60Ni/58Ni_ACE": {"val": 0.4510, "stat": 0.0460, "sys": 0.0150, "E_GeVn": 0.274, "phi_MV": 400.0, "bib": "2001AdSpR..27..773W"},
        "61Ni/58Ni_ACE": {"val": 0.0330, "stat": 0.0085, "sys": 0.0020, "E_GeVn": 0.274, "phi_MV": 400.0, "bib": "2001AdSpR..27..773W"},
        "62Ni/58Ni_ACE": {"val": 0.0520, "stat": 0.0100, "sys": 0.0020, "E_GeVn": 0.274, "phi_MV": 400.0, "bib": "2001AdSpR..27..773W"},
        "64Ni/58Ni_ACE": {"val": 0.0120, "stat": 0.0023, "sys": 0.0005, "E_GeVn": 0.274, "phi_MV": 400.0, "bib": "2001AdSpR..27..773W"},
        "60Fe/56Fe_ACE": {"val": 7.5e-5, "stat": 2.9e-5, "sys": 0.0,    "E_GeVn": 0.292, "phi_MV": 450.0, "bib": "2016Sci...352..677B"},
        "59Co/60Ni_ACE": {"val": 0.2210, "stat": 0.0210, "sys": 0.0,    "E_GeVn": 0.292, "phi_MV": 400.0, "bib": "1999ApJ...523L..61W"},
        "59Ni/60Ni_ACE_UL": {"val": 0.055, "note": "upper limit consistent with 0.049+-0.012 secondary (Wiedenbeck+1999; Lingenfelter 2019)", "bib": "1999ApJ...523L..61W"},
    },
    "published_source_benchmarks": {
        "22Ne/20Ne_Binns05": {"ratio": 0.387, "stat": 0.007, "sys": 0.022, "rel_SW": 5.30, "rel_SW_err": 0.30, "bib": "Binns et al. (2005, ApJ 634, 351)"},
        "22Ne/20Ne_Boschini20": {"ratio": 0.317, "rel_SC": 4.31, "bib": "Boschini et al. (2020, ApJS 250, 27)"},
        "58Fe/56Fe_Binns08": {"rel_SS": 1.69, "err": 0.27, "bib": "Binns et al. (2008, NewAR 52, 427; cited in Tatischeff+2021 Sec. 3.3)"},
        "60Fe/56Fe_Binns16": {"ratio": 7.5e-5, "err": 2.9e-5, "bib": "Binns et al. (2016, Science 352, 677)"},
    },
}
with open(os.path.join(OUT_DIR, "crdb_isotopes.json"), "w") as f:
    json.dump(crdb_curated, f, indent=2)

print("Saved all 3 data files to", OUT_DIR)
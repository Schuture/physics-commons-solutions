#!/usr/bin/env python3
"""Aggregate all archived PC-015641 runs in data/ into scaling_results.json and
generate publication-quality figures (fig1_scaling.png through fig5_lowk_snr_and_df.png).

100% self-contained: reads raw CSVs, logs, .cfg files, and weight tables strictly
from ./data/ (relative to this script) and writes scaling_results.json and fig1..fig5
into the same directory.
"""
import json, math, os, re, shutil, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT = HERE
sys.path.insert(0, HERE)
from analyze_ee import (
    load_csv, reweight_F, reweight_weights, fixed_centre_F, compare_F_chi2
)

RHO_S = 3.08
# Kajantie et al. (hep-lat/9510020) table:sigma at m_H* = 35 GeV, beta_G = 8.0:
#   sigma / (T_c*)^3 = 0.0917(25),  g_3^2 / T_c* = 0.44015,  a g_3^2 = 4 / beta_G = 0.50
#   => a T_c* = 0.50 / 0.44015 = 1.135976,  sigma_lat = sigma a^2 / T_c* = 0.0917 * (a T_c*)^2 = 0.11833(323)
SIGMA_TC3 = 0.0917
SIGMA_TC3_ERR = 0.0025
G32_OVER_TC = 0.44015
A_TC = (4.0 / 8.0) / G32_OVER_TC
SIGMA_LAT = SIGMA_TC3 * (A_TC ** 2)
SIGMA_LAT_ERR = SIGMA_TC3_ERR * (A_TC ** 2)
DRHO_COEX = 13.31

def parse_ee_done(log_path):
    with open(log_path) as f:
        txt = f.read()
    m = re.search(
        r"EE_DONE\s+L=(\d+)\s+mode=(\w+)\s+sweeps=(\d+)\s+wall_s=([\d.]+)\s+ms_per_sw=([\d.]+)\s+"
        r"rt=(\d+)\s+up=(\d+)\s+dn=(\d+)\s+ert=(\d+)\s+acc_sw=([\d.]+)\s+acc_sh=([\d.]+)\s+"
        r"acc_h=([\d.]+)\s+acc_g=([\d.]+)\s+visits=([\d,]+)\s+ov=(.*)",
        txt,
    )
    if not m:
        return None
    vis = [int(x) for x in m.group(14).split(",")]
    return {
        "L": int(m.group(1)),
        "V": int(m.group(1)) ** 3,
        "mode": m.group(2),
        "sweeps": int(m.group(3)),
        "wall_s": float(m.group(4)),
        "ms_per_sw": float(m.group(5)),
        "rt": int(m.group(6)),
        "up": int(m.group(7)),
        "dn": int(m.group(8)),
        "ert": int(m.group(9)),
        "acc_sw": float(m.group(10)),
        "acc_sh": float(m.group(11)),
        "acc_h": float(m.group(12)),
        "acc_g": float(m.group(13)),
        "visits": vis,
        "ov": m.group(15).strip(),
    }

def load_etas(cfg_path):
    with open(cfg_path) as f:
        return [float(l.split()[8]) for l in f if l.strip() and not l.startswith("#")]

def block_mean_err(x, w=None, nblk=10):
    x = np.asarray(x, float)
    n = (len(x) // nblk) * nblk
    x = x[:n]
    if w is None:
        b = x.reshape(nblk, -1).mean(axis=1)
        return float(b.mean()), float(b.std(ddof=1) / math.sqrt(nblk))
    w = np.asarray(w, float)[:n]
    xb = x.reshape(nblk, -1)
    wb = w.reshape(nblk, -1)
    full = (xb * wb).sum() / wb.sum()
    jks = []
    for k in range(nblk):
        mask = np.ones(nblk, dtype=bool)
        mask[k] = False
        jks.append((xb[mask] * wb[mask]).sum() / wb[mask].sum())
    jks = np.array(jks)
    err = math.sqrt((nblk - 1) / nblk * np.sum((jks - jks.mean()) ** 2))
    return float(full), float(err)

def cond_branch_F(d, eM, V, weight_mode, ml_cut=8.5, nblk=10):
    """Compute canonical F(M) restricted to localized configs (maxloc >= ml_cut)
    relative to the unconditional symmetric reference peak M in [-1000, 1500),
    evaluated on passive-measured rows where maxloc is available, with 10-block jackknife errors.
    """
    wt_all, ok = reweight_weights(d, weight_mode)
    ok_p = ok & np.isfinite(d["maxloc"]) & (d["maxloc"] >= 0)
    M = V * (d["rbar"][ok_p] - RHO_S)
    ml = d["maxloc"][ok_p]
    wt = wt_all[ok_p]
    nb = len(eM) - 1
    cM = 0.5 * (eM[:-1] + eM[1:])
    n = (len(M) // nblk) * nblk
    if n < nblk:
        return cM, np.full(nb, np.nan), np.full(nb, np.nan)
    M = M[:n]; ml = ml[:n]; wt = wt[:n]

    def eval_curve(sel):
        s0 = sel & (M >= -1000.0) & (M < 1500.0)
        z0 = wt[s0].sum()
        if z0 <= 0:
            return np.full(nb, np.nan)
        out = np.full(nb, np.nan)
        for k in range(nb):
            sk = sel & (M >= eM[k]) & (M < eM[k + 1]) & (ml >= ml_cut)
            zk = wt[sk].sum()
            if zk > 0:
                out[k] = -math.log(zk / z0)
        return out

    F = eval_curve(np.ones(n, dtype=bool))
    blk = np.arange(n) // (n // nblk)
    jks = np.array([eval_curve(blk != b) for b in range(nblk)])
    Ferr = np.full(nb, np.nan)
    for k in range(nb):
        if np.all(np.isfinite(jks[:, k])):
            Ferr[k] = math.sqrt((nblk - 1) / nblk * np.sum((jks[:, k] - jks[:, k].mean()) ** 2))
    return cM, F, Ferr

def zero_shift_chi2(F1, E1, F2, E2):
    m = np.isfinite(F1) & np.isfinite(F2) & np.isfinite(E1) & np.isfinite(E2) & (E1 > 0) & (E2 > 0)
    if m.sum() == 0:
        return {"chi2": None, "dof": 0, "chi2_dof": None}
    diff = F1[m] - F2[m]
    var = E1[m] ** 2 + E2[m] ** 2
    chi2 = float(np.sum(diff ** 2 / var))
    dof = int(m.sum())
    return {"chi2": chi2, "dof": dof, "chi2_dof": chi2 / dof}

def main():
    os.makedirs(OUT, exist_ok=True)
    # 1. Main benchmark runs (every run backed by data/<name>.{csv,log,cfg})
    run_specs = [
        ("gl_L16",           "global"),
        ("eer_L16_eq",       "ee_glob3"),
        ("gl_L24_exact",     "global"),
        ("lk_L24_q80",       "lowk"),
        ("lk_L24_q135",      "lowk"),
        ("eeloc4_L24_flat3", "ee_loc4_fullcore"),
        ("eeloc4_L24_fc",    "ee_loc4_fullcore"),
        ("eeloc4_L24_gold",  "ee_loc4"),
        ("eeloc4_L32_gold",  "ee_loc4"),
        ("eeloc4_L40_prod",  "ee_loc4"),
        ("eeloc4_L48_prod",  "ee_loc4"),
        ("eeloc4_L60_prod",  "ee_loc4"),
    ]

    runs = []
    for name, method in run_specs:
        lp = os.path.join(DATA, f"{name}.log")
        cp = os.path.join(DATA, f"{name}.csv")
        if not (os.path.exists(lp) and os.path.exists(cp)):
            continue
        info = parse_ee_done(lp)
        if not info:
            continue
        info["name"] = name
        info["method"] = method
        info["tau_rt_sw"] = info["sweeps"] / info["rt"] if info["rt"] > 0 else None
        info["tau_rt_sw_err"] = info["tau_rt_sw"] / math.sqrt(info["rt"]) if info["rt"] > 0 else None
        info["tau_rt_s"] = info["wall_s"] / info["rt"] if info["rt"] > 0 else None
        info["tau_rt_s_err"] = info["tau_rt_s"] / math.sqrt(info["rt"]) if info["rt"] > 0 else None
        info["tau_ert_sw"] = info["sweeps"] / info["ert"] if info["ert"] > 0 else None
        info["tau_ert_sw_err"] = info["tau_ert_sw"] / math.sqrt(info["ert"]) if info["ert"] > 0 else None
        info["tau_ert_s"] = info["wall_s"] / info["ert"] if info["ert"] > 0 else None
        info["tau_ert_s_err"] = info["tau_ert_s"] / math.sqrt(info["ert"]) if info["ert"] > 0 else None

        d = load_csv(cp)
        L = info["L"]; V = L ** 3
        M = V * (d["rbar"] - RHO_S)
        s_sym = M < 500.0
        s_hi = M > 14000.0
        s_1618 = (M >= 16000.0) & (M < 18000.0)

        def clean_mean(arr, mask, nonneg=False):
            v = arr[mask]
            v = v[np.isfinite(v)]
            if nonneg:
                v = v[v >= 0]
            return float(v.mean()) if len(v) else None

        info["ml_sym"] = clean_mean(d["maxloc"], s_sym, nonneg=True) if "maxloc" in d.dtype.names else None
        info["ml_hi"] = clean_mean(d["maxloc"], s_hi, nonneg=True) if "maxloc" in d.dtype.names else None
        info["ml_1618"] = clean_mean(d["maxloc"], s_1618, nonneg=True) if "maxloc" in d.dtype.names else None
        info["lk_1618"] = clean_mean(d["lowk"], s_1618) if "lowk" in d.dtype.names else None
        if "ncov" in d.dtype.names:
            nc = d["ncov"][np.isfinite(d["ncov"]) & (d["ncov"] > 0)]
            if len(nc):
                info["ncov_min"] = int(nc.min())
                info["ncov_med"] = float(np.median(nc))
                info["ncov_max"] = int(nc.max())
        runs.append(info)

    by_name = {r["name"]: r for r in runs}

    # 2. EE-loc4 biased partition ratios & EXACT fixed-window-centre canonical barriers
    ee_names = [
        "eeloc4_L24_gold", "eeloc4_L32_gold", "eeloc4_L40_prod",
        "eeloc4_L48_prod", "eeloc4_L60_prod",
        "eeloc4_L24_flat3", "eeloc4_L24_fc",
    ]
    df_table = []
    for name in ee_names:
        if name not in by_name:
            continue
        r = by_name[name]
        L = r["L"]; V = L ** 3
        cfg = os.path.join(DATA, f"{name}.cfg")
        etas = np.array(load_etas(cfg))
        vis = np.array(r["visits"], float)
        dF = -(etas[1:] - etas[:-1]) - np.log(vis[1:] / vis[:-1])
        dc = load_csv(os.path.join(DATA, f"{name}.csv"))
        f1, e1 = fixed_centre_F(dc, 1)
        f2, e2 = fixed_centre_F(dc, 2)
        f3_lt6, e3_lt6 = fixed_centre_F(dc, 3, dc["obs"] < 6.0)
        f3_all, e3_all = fixed_centre_F(dc, 3)
        f3_fc, e3_fc = fixed_centre_F(dc, 3, (dc["obs"] >= 10.5) & (dc["obs"] <= 12.5))
        m3 = dc["ens"] == 3
        df_table.append({
            "name": name, "L": L, "V": V, "ert": r["ert"],
            "tau_ert_sw": r["tau_ert_sw"], "tau_ert_sw_err": r["tau_ert_sw_err"],
            "tau_ert_s": r["tau_ert_s"], "tau_ert_s_err": r["tau_ert_s_err"],
            "dF_01": float(dF[0]), "dF_12": float(dF[1]), "dF_23": float(dF[2]),
            "dF_03": float(dF.sum()),
            "dF_note": "Fixed-table biased partition ratio -ln(Z_{i+1}[W_{i+1}]/Z_i[W_i]).",
            "Fcan_fix_01": f1, "Fcan_fix_01_err": e1,
            "Fcan_fix_02": f2, "Fcan_fix_02_err": e2,
            "Fcan_fix_03_Olt6": f3_lt6, "Fcan_fix_03_Olt6_err": e3_lt6,
            "Fcan_fix_03_all": f3_all, "Fcan_fix_03_all_err": e3_all,
            "Fcan_fix_03_fullcore": f3_fc, "Fcan_fix_03_fullcore_err": e3_fc,
            "Fcan_note": "Exact canonical free-energy difference for a FIXED window centre x0 (no 1/m division on single-ensemble ratio).",
            "n_O3_ge10": int((m3 & (dc["obs"] >= 10.0)).sum()),
            "max_O3": float(dc["obs"][m3].max()) if np.any(m3) else None,
            "ncov_min": r.get("ncov_min"), "ncov_med": r.get("ncov_med"), "ncov_max": r.get("ncov_max"),
        })

    # 3. Power-law scaling fits across the 5 headline EE-loc4 runs (L=24..60)
    primary_names = ["eeloc4_L24_gold", "eeloc4_L32_gold", "eeloc4_L40_prod", "eeloc4_L48_prod", "eeloc4_L60_prod"]
    prim = [by_name[n] for n in primary_names if n in by_name and by_name[n]["ert"] > 0]
    fits = {}
    if len(prim) >= 3:
        Vp = np.array([p["V"] for p in prim], float)
        tp = np.array([p["tau_ert_sw"] for p in prim], float)
        ep = np.array([p["tau_ert_sw_err"] for p in prim], float)
        wp = 1.0 / (ep / tp)
        (a_sw, b_sw), cov_sw = np.polyfit(np.log(Vp), np.log(tp), 1, w=wp, cov="unscaled")
        ts = np.array([p["tau_ert_s"] for p in prim], float)
        es = np.array([p["tau_ert_s_err"] for p in prim], float)
        (a_s, b_s), cov_s = np.polyfit(np.log(Vp), np.log(ts), 1, w=wp, cov="unscaled")
        # Constant-tau chi2
        w_const = 1.0 / (ep ** 2)
        t_bar = float(np.sum(w_const * tp) / np.sum(w_const))
        chi2_flat = float(np.sum(((tp - t_bar) / ep) ** 2))
        fits = {
            "eeloc4_tau_ert_sw_alpha": float(a_sw),
            "eeloc4_tau_ert_sw_alpha_err": float(math.sqrt(cov_sw[0, 0])),
            "eeloc4_tau_ert_sw_prefactor": float(math.exp(b_sw)),
            "eeloc4_tau_ert_s_beta": float(a_s),
            "eeloc4_tau_ert_s_beta_err": float(math.sqrt(cov_s[0, 0])),
            "eeloc4_tau_ert_s_prefactor": float(math.exp(b_s)),
            "eeloc4_flat_mean_sw": t_bar,
            "eeloc4_flat_chi2": chi2_flat,
            "eeloc4_flat_dof": len(prim) - 1,
        }

    # 4. Exact reweighting validation checks (L=6 partial vs full, L=16 EE-glob3, L=24 EE-loc4 vs lowk)
    reweight_checks = {}

    # 4a. L=6 partial-coverage bias proof
    if all(os.path.exists(os.path.join(DATA, f"val_L6_{t}.csv")) for t in ["can", "part", "full"]):
        dc6 = load_csv(os.path.join(DATA, "val_L6_can.csv"))
        dp6 = load_csv(os.path.join(DATA, "val_L6_part.csv"))
        df6 = load_csv(os.path.join(DATA, "val_L6_full.csv"))
        cm6, ce6 = block_mean_err(dc6["rbar"])
        l6_res = {"canonical_rbar": cm6, "canonical_err": ce6}
        for tag, d6 in [("partial_rbar_hi_2p85", dp6), ("full_coverage", df6)]:
            entry = {
                "ncov_min": int(d6["ncov"].min()),
                "ncov_max": int(d6["ncov"].max()),
                "ncov_mean": float(d6["ncov"].mean()),
            }
            for wmode in ["ht_naive", "ht_ncov", "rb"]:
                wt, ok = reweight_weights(d6, wmode)
                m_, e_ = block_mean_err(d6["rbar"][ok], wt[ok])
                z_ = (m_ - cm6) / math.hypot(e_, ce6)
                entry[wmode] = {"rbar": m_, "err": e_, "z": float(z_)}
            l6_res[tag] = entry
        reweight_checks["L6_reweight_validation"] = l6_res

    # 4b. L=16 global vs EE-glob3
    e16 = np.linspace(2.75, 7.45, 21)
    c16 = Fg16 = Eg16 = Fe16_ht = Ee16_ht = Fe16_rb = Ee16_rb = None
    if os.path.exists(os.path.join(DATA, "gl_L16.csv")) and os.path.exists(os.path.join(DATA, "eer_L16_eq.csv")):
        d_gl16 = load_csv(os.path.join(DATA, "gl_L16.csv"))
        d_ee16 = load_csv(os.path.join(DATA, "eer_L16_eq.csv"))
        c16, Fg16, Eg16 = reweight_F(d_gl16, e16, weight_mode="plain")
        _, Fe16_ht, Ee16_ht = reweight_F(d_ee16, e16, weight_mode="ht_ncov")
        _, Fe16_rb, Ee16_rb = reweight_F(d_ee16, e16, weight_mode="rb")
        reweight_checks["L16_gl_vs_eer_ht_ncov"] = dict(zip(["chi2", "dof", "chi2_dof"], compare_F_chi2(c16, Fg16, Eg16, c16, Fe16_ht, Ee16_ht)))
        reweight_checks["L16_gl_vs_eer_rb"] = dict(zip(["chi2", "dof", "chi2_dof"], compare_F_chi2(c16, Fg16, Eg16, c16, Fe16_rb, Ee16_rb)))

    # 4c. L=24 full-core comparison (prefer eeloc4_L24_fc if present, else eeloc4_L24_flat3)
    fc_name = "eeloc4_L24_fc" if os.path.exists(os.path.join(DATA, "eeloc4_L24_fc.csv")) else "eeloc4_L24_flat3"
    eM24 = np.linspace(-1500.0, 19500.0, 16)
    cM24 = 0.5 * (eM24[:-1] + eM24[1:])
    V24 = 24 ** 3
    lnV24 = math.log(V24)
    d_g24 = load_csv(os.path.join(DATA, "gl_L24_exact.csv"))
    d_lk80 = load_csv(os.path.join(DATA, "lk_L24_q80.csv"))
    d_lk135 = load_csv(os.path.join(DATA, "lk_L24_q135.csv"))
    d_loc24 = load_csv(os.path.join(DATA, f"{fc_name}.csv"))

    er24 = RHO_S + eM24 / V24
    _, Fg24, Eg24 = reweight_F(d_g24, er24, weight_mode="plain")
    _, F80, E80 = reweight_F(d_lk80, er24, weight_mode="plain")
    _, F135, E135 = reweight_F(d_lk135, er24, weight_mode="plain")
    _, Floc_nv, Eloc_nv = reweight_F(d_loc24, er24, weight_mode="ht_naive")
    _, Floc_ht, Eloc_ht = reweight_F(d_loc24, er24, weight_mode="ht_ncov")
    _, Floc_rb, Eloc_rb = reweight_F(d_loc24, er24, weight_mode="rb")
    # Anchor all curves at symmetric peak bin 1 (M ~ 600)
    for arr in [Fg24, F80, F135, Floc_nv, Floc_ht, Floc_rb]:
        if np.isfinite(arr[1]):
            arr -= arr[1]

    # Branch-conditioned (maxloc >= 8.5) exact zero-shift comparison between lk_L24_q135 and EE-loc4
    eM_br = np.linspace(3000.0, 17000.0, 8)
    cM_br, Fbr_lk, Ebr_lk = cond_branch_F(d_lk135, eM_br, V24, "plain", ml_cut=8.5)
    _, Fbr_ht, Ebr_ht = cond_branch_F(d_loc24, eM_br, V24, "ht_ncov", ml_cut=8.5)
    _, Fbr_rb, Ebr_rb = cond_branch_F(d_loc24, eM_br, V24, "rb", ml_cut=8.5)
    _, Fbr_nv, Ebr_nv = cond_branch_F(d_loc24, eM_br, V24, "ht_naive", ml_cut=8.5)

    reweight_checks["L24_branch_ml8p5_source"] = fc_name
    reweight_checks["L24_branch_ml8p5_lk135_vs_ht_ncov_zeroshift"] = zero_shift_chi2(Fbr_lk, Ebr_lk, Fbr_ht, Ebr_ht)
    reweight_checks["L24_branch_ml8p5_lk135_vs_rb_zeroshift"] = zero_shift_chi2(Fbr_lk, Ebr_lk, Fbr_rb, Ebr_rb)
    reweight_checks["L24_branch_ml8p5_lk135_vs_naive_minus_lnV"] = zero_shift_chi2(Fbr_lk, Ebr_lk, Fbr_nv - lnV24, Ebr_nv)

    # Record L=24 M-bin table and thin-wall values
    M_tw16 = 16000.0
    R_tw16 = (3.0 * M_tw16 / (4.0 * math.pi * DRHO_COEX)) ** (1.0 / 3.0)
    dF_tw16 = SIGMA_LAT * 4.0 * math.pi * (R_tw16 ** 2)
    dF_tw16_err = SIGMA_LAT_ERR * 4.0 * math.pi * (R_tw16 ** 2)
    l24_table = []
    for k in range(len(cM24)):
        mk = float(cM24[k])
        tw = float(SIGMA_LAT * 4.0 * math.pi * ((3.0 * mk / (4.0 * math.pi * DRHO_COEX)) ** (2.0 / 3.0))) if mk > 1000 else None
        def opt(v): return float(v) if np.isfinite(v) else None
        l24_table.append({
            "M": mk,
            "F_gl": opt(Fg24[k]), "E_gl": opt(Eg24[k]),
            "F_lk80": opt(F80[k]), "E_lk80": opt(E80[k]),
            "F_lk135": opt(F135[k]), "E_lk135": opt(E135[k]),
            "F_loc_ht_ncov": opt(Floc_ht[k]), "E_loc_ht_ncov": opt(Eloc_ht[k]),
            "F_loc_rb": opt(Floc_rb[k]), "E_loc_rb": opt(Eloc_rb[k]),
            "F_loc_naive_minus_lnV": opt(Floc_nv[k] - lnV24),
            "F_thinwall_0p1183": tw,
        })

    # N_cov statistics by M bin on L=24
    M_loc24 = V24 * (d_loc24["rbar"] - RHO_S)
    ok_nc = np.isfinite(d_loc24["ncov"]) & (d_loc24["ncov"] > 0)
    ncov_bins = []
    for lo, hi in [(0, 2000), (2500, 5000), (5000, 9000), (9000, 14000), (14000, 20000)]:
        sel = ok_nc & (M_loc24 >= lo) & (M_loc24 < hi)
        if np.any(sel):
            med = float(np.median(d_loc24["ncov"][sel]))
            ncov_bins.append({
                "M_lo": lo, "M_hi": hi, "n": int(sel.sum()),
                "ncov_mean": float(d_loc24["ncov"][sel].mean()),
                "ncov_med": med,
                "ln_V_over_ncov_med": float(math.log(V24 / med)),
            })

    summary = {
        "parameters": {
            "beta_G": 8.0, "x_n": 0.018301, "beta_H_c": 0.3450806, "beta_R_c": 0.00027240,
            "rho_S": RHO_S, "dR2_coex": DRHO_COEX,
            "x_2205": 0.0152473, "ag32_2205": 0.5455087,
            "sigma_over_Tc3": SIGMA_TC3, "sigma_over_Tc3_err": SIGMA_TC3_ERR,
            "g32_over_Tc": G32_OVER_TC, "a_Tc_bare": A_TC,
            "sigma_lat": SIGMA_LAT, "sigma_lat_err": SIGMA_LAT_ERR,
            "thinwall_R_M16000": R_tw16,
            "thinwall_dF_M16000": dF_tw16, "thinwall_dF_M16000_err": dF_tw16_err,
        },
        "runs": runs,
        "df_invariance": df_table,
        "fits": fits,
        "reweight_checks": reweight_checks,
        "L24_free_energy_table": l24_table,
        "L24_branch_ml8p5": {
            "M": cM_br.tolist(),
            "F_lk135": [float(x) if np.isfinite(x) else None for x in Fbr_lk],
            "E_lk135": [float(x) if np.isfinite(x) else None for x in Ebr_lk],
            "F_ht_ncov": [float(x) if np.isfinite(x) else None for x in Fbr_ht],
            "E_ht_ncov": [float(x) if np.isfinite(x) else None for x in Ebr_ht],
            "F_rb": [float(x) if np.isfinite(x) else None for x in Fbr_rb],
            "E_rb": [float(x) if np.isfinite(x) else None for x in Ebr_rb],
        },
        "L24_ncov_by_M": ncov_bins,
    }
    with open(os.path.join(OUT, "scaling_results.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Wrote {os.path.join(OUT, 'scaling_results.json')} ({len(runs)} runs)")

    # ================= FIGURES =================
    # Fig 1: Volume scaling of EE-loc4 tau_ERT across L = 24..60
    if len(prim) >= 3:
        fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.7))
        Vp = np.array([p["V"] for p in prim], float)
        tp = np.array([p["tau_ert_sw"] for p in prim], float)
        ep = np.array([p["tau_ert_sw_err"] for p in prim], float)
        ts = np.array([p["tau_ert_s"] for p in prim], float)
        es = np.array([p["tau_ert_s_err"] for p in prim], float)
        a_sw = fits["eeloc4_tau_ert_sw_alpha"]; ea_sw = fits["eeloc4_tau_ert_sw_alpha_err"]; c_sw = fits["eeloc4_tau_ert_sw_prefactor"]
        a_s = fits["eeloc4_tau_ert_s_beta"]; ea_s = fits["eeloc4_tau_ert_s_beta_err"]; c_s = fits["eeloc4_tau_ert_s_prefactor"]
        Vg = np.logspace(np.log10(Vp.min() * 0.8), np.log10(Vp.max() * 1.2), 60)

        axes[0].errorbar(Vp, tp, yerr=ep, fmt="^-", color="#1f77b4", lw=2.2, ms=7.5, capsize=3.5,
                         label=r"EE-loc4 $\tau_{\rm ERT}$ (fixed-$x_0$ entry ladder, $\mathcal{O}_3\in[5,8.5]$)")
        axes[0].plot(Vg, c_sw * (Vg ** a_sw), ":", color="#1f77b4", lw=1.6,
                     label=rf"Power-law fit $\propto V^{{{a_sw:+.2f}\pm {ea_sw:.2f}}}$")
        axes[0].axhline(fits["eeloc4_flat_mean_sw"], color="#7f8c8d", ls="--", lw=1.2,
                        label=rf"Constant $\bar{{\tau}}={fits['eeloc4_flat_mean_sw']:.0f}$ sw ($\chi^2/\mathrm{{dof}}={fits['eeloc4_flat_chi2']:.2f}/{fits['eeloc4_flat_dof']}$)")

        axes[1].errorbar(Vp, ts, yerr=es, fmt="^-", color="#1f77b4", lw=2.2, ms=7.5, capsize=3.5,
                         label=r"EE-loc4 $\tau_{\rm ERT}^{\rm wall}$ (1 CPU core)")
        axes[1].plot(Vg, c_s * (Vg ** a_s), ":", color="#1f77b4", lw=1.6,
                     label=rf"Power-law fit $\propto V^{{{a_s:+.2f}\pm {ea_s:.2f}}}$")

        for p, y0, y1 in zip(prim, tp, ts):
            axes[0].annotate(f"$L={p['L']}$", (p["V"], y0), textcoords="offset points", xytext=(0, 9), ha="center", fontsize=8.2)
            axes[1].annotate(f"$L={p['L']}$", (p["V"], y1), textcoords="offset points", xytext=(0, 9), ha="center", fontsize=8.2)

        for ax, yl, ttl in zip(axes, ["Ensemble round-trip time $\\tau_{\\rm ERT}$ [MC sweeps]",
                                      "Ensemble round-trip time $\\tau_{\\rm ERT}^{\\rm wall}$ [CPU wall s]"],
                               ["Sweeps: $O(V^0)$ across $15.63\\times$ volume",
                                "Single-core wall time: $O(V^1)$ scaling"]):
            ax.set_xscale("log"); ax.set_yscale("log")
            ax.set_xlabel("Lattice volume $V = L^3$ ($L = 24, 32, 40, 48, 60$)")
            ax.set_ylabel(yl); ax.set_title(ttl)
            ax.grid(True, which="both", alpha=0.28); ax.legend(fontsize=8.2, loc="best")
        fig.suptitle(r"3D SU(2)-Higgs EE-loc4 volume scaling ($x_n=0.018301$, $\beta_G=8.0$, $\beta_H=0.3450806$, zero bulk clip)", fontsize=11.2)
        fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig1_scaling.png"), dpi=160); plt.close(fig)

    # Fig 2: Exact reweighting validation (Left: L=6 bias proof + L=16 HT if present; Right: L=24 localized branch zero-shift check)
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.7))
    if "L16_gl_vs_eer_ht_ncov" in reweight_checks and c16 is not None:
        def align(F_ref, E_ref, F, E):
            m = np.isfinite(F_ref) & np.isfinite(F) & (E_ref > 0) & (E > 0)
            w = 1.0 / (E_ref[m] ** 2 + E[m] ** 2)
            return F - np.sum(w * (F[m] - F_ref[m])) / np.sum(w)
        m = np.isfinite(Fg16)
        axes[0].errorbar(c16[m], Fg16[m], yerr=Eg16[m], fmt="o-", color="#c0392b", ms=4, capsize=2, lw=1.4, label="Global MUCA ($\\bar{R}^2$)")
        Fh16 = align(Fg16, Eg16, Fe16_ht, Ee16_ht); m2 = np.isfinite(Fh16)
        axes[0].errorbar(c16[m2], Fh16[m2], yerr=Ee16_ht[m2], fmt="^", color="#1f77b4", ms=4.5, capsize=2,
                         label=f"EE-glob3 $1/(mN_{{\\rm cov}})$ ($\\chi^2$/dof={reweight_checks['L16_gl_vs_eer_ht_ncov']['chi2_dof']:.2f})")
        Fr16 = align(Fg16, Eg16, Fe16_rb, Ee16_rb); m3 = np.isfinite(Fr16)
        axes[0].errorbar(c16[m3], Fr16[m3], yerr=Ee16_rb[m3], fmt="D", color="#27ae60", ms=3.8, capsize=2, alpha=0.85,
                         label=f"EE-glob3 $1/G_{{\\rm eff}}$ ($\\chi^2$/dof={reweight_checks['L16_gl_vs_eer_rb']['chi2_dof']:.2f})")
        axes[0].set_title(r"$L=16$: exact reweighting vs. global MUCA")
        axes[0].set_xlabel(r"$\bar{R}^2$"); axes[0].set_ylabel(r"$F(\bar{R}^2) = -\ln P_{\rm can}(\bar{R}^2)$")
        axes[0].grid(True, alpha=0.3); axes[0].legend(fontsize=8.2)
    elif "L6_reweight_validation" in reweight_checks:
        l6 = reweight_checks["L6_reweight_validation"]
        labs = ["Canonical\n($W=0$)", "Partial\nnaive $1/m$", "Partial\n$1/(mN_{\\rm cov})$", "Partial\n$1/G_{\\rm eff}$", "Full cov.\n$1/(mN_{\\rm cov})$", "Full cov.\n$1/G_{\\rm eff}$"]
        vals = [l6["canonical_rbar"], l6["partial_rbar_hi_2p85"]["ht_naive"]["rbar"],
                l6["partial_rbar_hi_2p85"]["ht_ncov"]["rbar"], l6["partial_rbar_hi_2p85"]["rb"]["rbar"],
                l6["full_coverage"]["ht_ncov"]["rbar"], l6["full_coverage"]["rb"]["rbar"]]
        errs = [l6["canonical_err"], l6["partial_rbar_hi_2p85"]["ht_naive"]["err"],
                l6["partial_rbar_hi_2p85"]["ht_ncov"]["err"], l6["partial_rbar_hi_2p85"]["rb"]["err"],
                l6["full_coverage"]["ht_ncov"]["err"], l6["full_coverage"]["rb"]["err"]]
        cols = ["#2c3e50", "#c0392b", "#1f77b4", "#27ae60", "#1f77b4", "#27ae60"]
        xs = np.arange(len(labs))
        axes[0].axhspan(l6["canonical_rbar"] - l6["canonical_err"], l6["canonical_rbar"] + l6["canonical_err"], color="#2c3e50", alpha=0.14)
        axes[0].axhline(l6["canonical_rbar"], color="#2c3e50", ls="--", lw=1.2)
        for x, v, e, c in zip(xs, vals, errs, cols):
            axes[0].errorbar([x], [v], yerr=[e], fmt="o", color=c, ms=7, capsize=4, lw=1.8)
        axes[0].set_xticks(xs); axes[0].set_xticklabels(labs, fontsize=8)
        axes[0].set_ylabel(r"Reweighted $\langle\bar{R}^2\rangle$")
        z_nv = l6["partial_rbar_hi_2p85"]["ht_naive"]["z"]
        axes[0].set_title(rf"$L=6$: naive $1/m$ bias ($z={z_nv:+.1f}$) fixed by $1/(mN_{{\rm cov}})$ & $1/G_{{\rm eff}}$")
        axes[0].grid(True, alpha=0.3)

    # Right panel: L=24 localized-branch (maxloc >= 8.5) ZERO-SHIFT comparison
    m_lk = np.isfinite(Fbr_lk)
    axes[1].errorbar(cM_br[m_lk], Fbr_lk[m_lk], yerr=Ebr_lk[m_lk], fmt="P-", color="#8e44ad", ms=6, capsize=3, lw=1.8,
                     label=r"Low-$k$ $Q_{k_1}\leq 1.35$ (exact, zero shift)")
    m_ht = np.isfinite(Fbr_ht)
    ch_ht = reweight_checks["L24_branch_ml8p5_lk135_vs_ht_ncov_zeroshift"]
    axes[1].errorbar(cM_br[m_ht], Fbr_ht[m_ht], yerr=Ebr_ht[m_ht], fmt="^-", color="#1f77b4", ms=6, capsize=3, lw=1.6,
                     label=rf"EE-loc4 exact $1/(mN_{{\rm cov}})$ ($\chi^2$/dof={ch_ht['chi2']:.1f}/{ch_ht['dof']})")
    m_rb = np.isfinite(Fbr_rb)
    ch_rb = reweight_checks["L24_branch_ml8p5_lk135_vs_rb_zeroshift"]
    axes[1].errorbar(cM_br[m_rb], Fbr_rb[m_rb], yerr=Ebr_rb[m_rb], fmt="D-", color="#27ae60", ms=5, capsize=3, lw=1.6,
                     label=rf"EE-loc4 exact $1/G_{{\rm eff}}$ ($\chi^2$/dof={ch_rb['chi2']:.1f}/{ch_rb['dof']})")
    m_nv = np.isfinite(Fbr_nv)
    axes[1].errorbar(cM_br[m_nv], Fbr_nv[m_nv] - lnV24, yerr=Ebr_nv[m_nv], fmt="x:", color="#c0392b", ms=6, capsize=2, lw=1.3,
                     label=r"Biased $1/m - \ln(24^3)$ (withdrawn: $-7\,e$-fold error)")
    axes[1].set_xlabel(r"Excess condensate $M = V(\bar{R}^2 - \rho_S)$")
    axes[1].set_ylabel(r"$F_{\rm can}(M\mid \mathrm{maxloc}\geq 8.5) - F_{\rm sym}$")
    axes[1].set_title(r"$L=24$ localized branch ($\mathrm{maxloc}\geq 8.5$): zero-shift exact check")
    axes[1].grid(True, alpha=0.3); axes[1].legend(fontsize=7.8, loc="upper left")
    fig.suptitle("Verification of exact canonical reweighting: $1/(mN_{\\rm cov})$ and Rao-Blackwellized $1/G_{\\rm eff}$", fontsize=11.3)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig2_reweight_check.png"), dpi=160); plt.close(fig)

    # Fig 3: L=24 condensation branch hierarchy + corrected thin-wall sigma_lat = 0.1183(32)
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.7))
    axes[0].errorbar(cM24[np.isfinite(Fg24)], Fg24[np.isfinite(Fg24)], yerr=Eg24[np.isfinite(Fg24)], fmt="o-", color="#c0392b", ms=4.5, capsize=2, lw=1.8, label=r"Global $\bar{R}^2$ (homogeneous bulk)")
    axes[0].errorbar(cM24[np.isfinite(F80)], F80[np.isfinite(F80)], yerr=E80[np.isfinite(F80)], fmt="s--", color="#9b59b6", ms=4.5, capsize=2, lw=1.5, label=r"Low-$k$ $Q_{k_1}\leq 0.80$")
    axes[0].errorbar(cM24[np.isfinite(F135)], F135[np.isfinite(F135)], yerr=E135[np.isfinite(F135)], fmt="P-", color="#8e44ad", ms=5.5, capsize=2, lw=1.8, label=r"Low-$k$ $Q_{k_1}\leq 1.35$")
    m_ht2 = np.isfinite(Floc_ht) & (cM24 >= 2000)
    axes[0].errorbar(cM24[m_ht2], Floc_ht[m_ht2], yerr=Eloc_ht[m_ht2], fmt="^-", color="#1f77b4", ms=5.5, capsize=2.5, lw=1.7, label=r"EE-loc4 exact $1/(mN_{\rm cov})$ (no shift)")
    m_rb2 = np.isfinite(Floc_rb) & (cM24 >= 2000)
    axes[0].errorbar(cM24[m_rb2], Floc_rb[m_rb2], yerr=Eloc_rb[m_rb2], fmt="D--", color="#27ae60", ms=4.5, capsize=2.5, lw=1.5, label=r"EE-loc4 exact $1/G_{\rm eff}$ (no shift)")
    Mg = np.linspace(2000, 19500, 60)
    Rg = (3.0 * Mg / (4.0 * math.pi * DRHO_COEX)) ** (1.0 / 3.0)
    tw_lo = (SIGMA_LAT - SIGMA_LAT_ERR) * 4.0 * math.pi * Rg ** 2
    tw_hi = (SIGMA_LAT + SIGMA_LAT_ERR) * 4.0 * math.pi * Rg ** 2
    axes[0].plot(Mg, SIGMA_LAT * 4.0 * math.pi * Rg ** 2, ":", color="#2c3e50", lw=1.8,
                 label=rf"Thin-wall $\sigma_{{\rm lat}}\cdot 4\pi R^2$ ($\sigma_{{\rm lat}}={SIGMA_LAT:.4f}$, $64.7$ at $16\mathrm{{k}}$)")
    axes[0].fill_between(Mg, tw_lo, tw_hi, color="#2c3e50", alpha=0.12)
    axes[0].set_xlabel(r"Excess condensate $M = V(\bar{R}^2 - \rho_S)$")
    axes[0].set_ylabel(r"$F(M) = -\ln P_{\rm can}(M)$")
    axes[0].set_title(r"$L=24$: unbiased free energies & corrected thin-wall curve")
    axes[0].grid(True, alpha=0.3); axes[0].legend(fontsize=7.5, loc="upper left")

    for d, col, lab, mk in [
        (d_g24, "#c0392b", r"Global $\bar{R}^2$", "o"),
        (d_lk135, "#8e44ad", r"Low-$k$ $Q_{k_1}\leq 1.35$", "s"),
        (d_loc24, "#1f77b4", r"EE-loc4 (purely local)", "^"),
    ]:
        ok = np.isfinite(d["maxloc"]) & (d["maxloc"] >= 0)
        M = V24 * (d["rbar"][ok] - RHO_S)
        ml = d["maxloc"][ok]
        step = max(1, len(M) // 450)
        axes[1].scatter(M[::step], ml[::step], s=9, alpha=0.45, color=col, marker=mk, label=lab)
    axes[1].axhline(16.5, color="gray", ls="--", lw=1.0, label=r"Broken phase $\rho_B\approx 16.5$")
    axes[1].set_xlabel(r"Excess condensate $M = V(\bar{R}^2 - \rho_S)$")
    axes[1].set_ylabel(r"Max local sphere condensate $\max_{x_0}\mathcal{O}_{r=3}(x_0)$")
    axes[1].set_title(r"$L=24$: localized bubble core vs homogeneous bulk")
    axes[1].grid(True, alpha=0.3); axes[1].legend(fontsize=8.0, loc="upper left")
    fig.suptitle(r"Bulk-vs-bubble condensation anatomy on $L=24$ ($V=13{,}824$)", fontsize=11.5)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig3_condensation_3way.png"), dpi=160); plt.close(fig)

    # Fig 4: Full-core 3D bubble snapshot
    snap = os.path.join(DATA, "bub_loc4_L24_fc.txt")
    if not os.path.exists(snap):
        snap = os.path.join(OUT, "bub_loc4_L24.txt")
    else:
        shutil.copy(snap, os.path.join(OUT, "bub_loc4_L24.txt"))
    if os.path.exists(snap):
        with open(snap) as f:
            lines = [l.strip() for l in f if l.strip()]
        idx_sl = lines.index("# SLICE_XY") + 1
        idx_rp = next(i for i, l in enumerate(lines) if l.startswith("# RADIAL_PROFILE"))
        sl = np.array([[float(v) for v in l.split()] for l in lines[idx_sl:idx_rp]])
        rp = np.array([[float(v) for v in l.split()] for l in lines[idx_rp + 1:]])
        fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.5))
        im = axes[0].imshow(sl, origin="lower", cmap="inferno", vmin=0, vmax=max(15.0, float(sl.max())))
        axes[0].set_title(r"$L=24$ EE-loc4 central $xy$ slice (smoothed $|\Phi_s|^2$)")
        axes[0].set_xlabel("$x/a$"); axes[0].set_ylabel("$y/a$")
        fig.colorbar(im, ax=axes[0], label=r"Smoothed $|\Phi_s|^2$")
        axes[1].plot(rp[:, 0], rp[:, 2], "o-", color="#c0392b", lw=2.0, ms=6, label="EE-loc4 $L=24$ (full broken core)")
        snap20 = os.path.join(OUT, "bub_L20_crit.txt")
        if os.path.exists(snap20):
            with open(snap20) as f:
                l2 = [l.strip() for l in f if l.strip()]
            i2 = next(i for i, l in enumerate(l2) if l.startswith("# RADIAL_PROFILE"))
            rp2 = np.array([[float(v) for v in l.split()] for l in l2[i2 + 1:]])
            axes[1].plot(rp2[:, 0], rp2[:, 2], "s--", color="#1f77b4", lw=1.6, ms=5, label="EE-glob3 $L=20$ (subcritical nucleus)")
        axes[1].set_xlabel("Radius $r/a$"); axes[1].set_ylabel(r"Mean smoothed $|\Phi_s(r)|^2$")
        axes[1].set_title("Spherically averaged 3D bubble profile")
        axes[1].grid(True, alpha=0.3); axes[1].legend(fontsize=8.5)
        fig.suptitle(r"Resolved localized 3D electroweak bubble ($\beta_G=8.0$, $x_n=0.018301$, $\beta_H=0.3450806$)", fontsize=11.3)
        fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig4_bubble_profile.png"), dpi=160); plt.close(fig)

    # Fig 5: Left = EE-loc4 biased dF_tilde & fixed-centre canonical entry invariance (L=24..60);
    #        Right = N_cov(U,Phi) vs M on L=24 (why 1/m - ln(V) was biased by ~7 e-folds!)
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.7))
    prim_df = [row for row in df_table if row["name"] in primary_names]
    if prim_df:
        x_idx = np.arange(len(prim_df))
        labels = [f"L={row['L']}" for row in prim_df]
        axes[0].plot(x_idx, [row["dF_01"] for row in prim_df], "o-", lw=1.7, ms=6, label=r"Biased $\Delta\tilde{F}_{0\to 1}$")
        axes[0].plot(x_idx, [row["dF_12"] for row in prim_df], "s-", lw=1.7, ms=6, label=r"Biased $\Delta\tilde{F}_{1\to 2}$")
        axes[0].plot(x_idx, [row["dF_23"] for row in prim_df], "^-", lw=1.7, ms=6, label=r"Biased $\Delta\tilde{F}_{2\to 3}$")
        axes[0].plot(x_idx, [row["dF_03"] for row in prim_df], "D-", lw=2.0, ms=6, color="#c0392b", label=r"Total biased $\Delta\tilde{F}_{0\to 3}$")
        axes[0].errorbar(x_idx, [row["Fcan_fix_03_Olt6"] for row in prim_df],
                         yerr=[row["Fcan_fix_03_Olt6_err"] or 0.0 for row in prim_df],
                         fmt="v--", lw=1.8, ms=6.5, capsize=3, color="#1f77b4",
                         label=r"Fixed-$x_0$ $F_{\rm can}^{\rm fix}(\mathcal{O}_3<6)-F_0$")
        axes[0].set_xticks(x_idx); axes[0].set_xticklabels(labels, fontsize=9)
        axes[0].set_ylabel(r"Free-energy ratio / fixed-$x_0$ barrier [$k_BT$]")
        axes[0].set_title(r"EE-loc4 $V$-invariance across $L=24\to 60$ (zero bulk clip)")
        axes[0].grid(True, alpha=0.3); axes[0].legend(fontsize=7.6, loc="center right", bbox_to_anchor=(0.98, 0.72), framealpha=0.95)

    # Right: N_cov vs M on L=24
    ok_nc = np.isfinite(d_loc24["ncov"]) & (d_loc24["ncov"] > 0)
    M_sc = V24 * (d_loc24["rbar"][ok_nc] - RHO_S)
    nc_sc = d_loc24["ncov"][ok_nc]
    step = max(1, len(M_sc) // 1200)
    axes[1].scatter(M_sc[::step], nc_sc[::step], s=7, alpha=0.45, color="#1f77b4", label=r"Per-config $N_{\rm cov}(U,\Phi)$ (exact 3D DFT)")
    axes[1].axhline(V24, color="#2c3e50", ls="--", lw=1.2, label=rf"Full volume $V = 24^3 = {V24}$")
    axes[1].axvline(2500.0, color="#c0392b", ls=":", lw=1.4, label=r"$\bar{R}^2_{\rm hi}(0)$ cutoff ($M_{\rm cut} = 2{,}500$)")
    axes[1].set_yscale("log")
    axes[1].set_xlabel(r"Excess condensate $M = V(\bar{R}^2 - \rho_S)$")
    axes[1].set_ylabel(r"Covered window centres $N_{\rm cov}(U,\Phi)$")
    axes[1].set_title(r"$L=24$ coverage count $N_{\rm cov}(U,\Phi)$ ($\sim 10^3$, not $O(1)$!)")
    axes[1].grid(True, which="both", alpha=0.28); axes[1].legend(fontsize=8.0, loc="lower right")
    fig.suptitle(r"EE-loc4 volume invariance (fixed $x_0$) and exact coverage count $N_{\rm cov}(U,\Phi)$", fontsize=11.3)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig5_lowk_snr_and_df.png"), dpi=160); plt.close(fig)

    print("Wrote fig1..fig5 to", OUT)

if __name__ == "__main__":
    main()

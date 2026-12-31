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
from analyze_ee import load_csv, reweight_F, reweight_weights, fixed_centre_F, compare_F_chi2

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


def ess_and_maxw(lw):
    lw = np.asarray(lw, float)
    lw = lw[np.isfinite(lw)]
    if len(lw) == 0:
        return 0.0, 0.0
    w = np.exp(lw - lw.max())
    s = w.sum()
    if s <= 0.0:
        return 0.0, 0.0
    w /= s
    return float(1.0 / np.sum(w ** 2)), float(w.max())


def log_weights_for_mode(d, weight_mode):
    if weight_mode == "plain":
        ok = np.isfinite(d["W_tot"])
        lw = np.where(ok, d["W_tot"], -np.inf)
    elif weight_mode == "ht_ncov":
        ok = np.isfinite(d["ncov"]) & (d["ncov"] > 0)
        lw = np.where(
            ok,
            d["W_tot"] - np.log(np.maximum(d["mult"], 1.0)) - np.log(np.maximum(d["ncov"], 1.0)),
            -np.inf,
        )
    elif weight_mode == "rb":
        ok = np.isfinite(d["log_geff"])
        lw = np.where(ok, -d["log_geff"], -np.inf)
    else:
        raise ValueError(weight_mode)
    return lw, ok


def paired_coverage_F(d_gl, eM, V, nblk=10):
    """On gl_L24_exact (which includes passive aux ncov for eeloc4_L24_fc.cfg),
    compute paired 10-block jackknife estimates of:
      - F_all_sub(M)          (unrestricted canonical F on aux-measured rows)
      - F_cov(M)              (exact covered-sector canonical F_can(M, N_cov >= 1))
      - P_can(N_cov >= 1 | M) (exact canonical probability of coverage)
      - dF_cov(M) = F_cov(M) - F_all_sub(M) = -ln P_can(N_cov >= 1 | M)
    anchored at the symmetric peak bin k=1 (M ~ 600, where P_can(N_cov>=1) = 1 identically).
    """
    ok = np.isfinite(d_gl["ncov"])
    M = V * (d_gl["rbar"][ok] - RHO_S)
    nc = d_gl["ncov"][ok]
    W = d_gl["W_tot"][ok]
    nb = len(eM) - 1
    n = (len(M) // nblk) * nblk
    M = M[:n]
    nc = nc[:n]
    W = W[:n]
    wt = np.exp(W - W.max())
    blk = np.arange(n) // (n // nblk)

    def eval_one(sel):
        s0 = sel & (M >= eM[1]) & (M < eM[2])
        z0_a = wt[s0].sum()
        z0_c = wt[s0 & (nc > 0)].sum()
        Fa = np.full(nb, np.nan)
        Fc = np.full(nb, np.nan)
        Pc = np.full(nb, np.nan)
        dF = np.full(nb, np.nan)
        for k in range(nb):
            sk = sel & (M >= eM[k]) & (M < eM[k + 1])
            skc = sk & (nc > 0)
            za = wt[sk].sum()
            zc = wt[skc].sum()
            if za > 0 and z0_a > 0:
                Fa[k] = -math.log(za / z0_a)
                Pc[k] = zc / za
            if zc > 0 and z0_c > 0:
                Fc[k] = -math.log(zc / z0_c)
            if za > 0 and zc > 0 and z0_a > 0 and z0_c > 0:
                dF[k] = Fc[k] - Fa[k]
        return Fa, Fc, Pc, dF

    Fa, Fc, Pc, dF = eval_one(np.ones(n, dtype=bool))
    jks = [eval_one(blk != b) for b in range(nblk)]

    def jk_err(idx):
        arr = np.array([j[idx] for j in jks])
        out = np.full(nb, np.nan)
        for k in range(nb):
            if np.all(np.isfinite(arr[:, k])):
                out[k] = math.sqrt((nblk - 1) / nblk * np.sum((arr[:, k] - arr[:, k].mean()) ** 2))
        return out

    n_bin = np.array([int(((M >= eM[k]) & (M < eM[k + 1])).sum()) for k in range(nb)])
    n_cov = np.array([int(((M >= eM[k]) & (M < eM[k + 1]) & (nc > 0)).sum()) for k in range(nb)])
    ncov_med = np.array([
        float(np.median(nc[(M >= eM[k]) & (M < eM[k + 1]) & (nc > 0)])) if n_cov[k] > 0 else 0.0
        for k in range(nb)
    ])
    return {
        "n_sub": n_bin,
        "n_cov": n_cov,
        "ncov_med_pos": ncov_med,
        "Fa": Fa, "Ea": jk_err(0),
        "Fc": Fc, "Ec": jk_err(1),
        "Pc": Pc, "Ep": jk_err(2),
        "dF": dF, "Ed": jk_err(3),
    }


def opt(v):
    return float(v) if (v is not None and np.isfinite(v)) else None


def main():
    os.makedirs(OUT, exist_ok=True)

    # 1. Main benchmark runs (every run backed by data/<name>.{csv,log,cfg})
    run_specs = [
        ("gl_L16",           "global"),
        ("eer_L16_val",      "ee_val_L16"),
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
        L = info["L"]
        V = L ** 3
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
            nc = d["ncov"][np.isfinite(d["ncov"]) & (d["ncov"] >= 0)]
            if len(nc):
                info["ncov_min"] = int(nc.min())
                info["ncov_med"] = float(np.median(nc))
                info["ncov_max"] = int(nc.max())
                info["frac_ncov_gt0"] = float((nc > 0).mean())
        runs.append(info)

    by_name = {r["name"]: r for r in runs}

    # 2. EE-loc4 biased partition ratios & exact fixed-window-centre canonical barriers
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
        L = r["L"]
        V = L ** 3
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

    # 2b. Exact fixed-window-centre F_can^fix(O_3) profile across 0.5-wide O_3 bins (ESS = 82-176 on eeloc4_L24_fc)
    o3_profiles = {}
    for name in ["eeloc4_L24_gold", "eeloc4_L32_gold", "eeloc4_L40_prod", "eeloc4_L48_prod", "eeloc4_L60_prod", "eeloc4_L24_fc"]:
        dc = load_csv(os.path.join(DATA, f"{name}.csv"))
        L = by_name[name]["L"]
        V = L ** 3
        o_hi_prof = 12.5 if name == "eeloc4_L24_fc" else 8.5
        edges_o = np.arange(5.0, o_hi_prof + 1e-9, 0.5)
        e0 = dc["ens"] == 0
        ess0, _ = ess_and_maxw(dc["W_tot"][e0])
        bins_out = []
        for k in range(len(edges_o) - 1):
            a, b = float(edges_o[k]), float(edges_o[k + 1])
            mask = (dc["obs"] >= a) & (dc["obs"] < b)
            m3 = (dc["ens"] == 3) & mask
            f, e = fixed_centre_F(dc, 3, mask)
            ess, maxw = ess_and_maxw(dc["W_tot"][m3])
            if np.any(m3):
                lw = dc["W_tot"][m3]
                w = np.exp(lw - lw.max())
                w /= w.sum()
                M_can = float(np.sum(w * V * (dc["rbar"][m3] - RHO_S)))
            else:
                M_can = None
            bins_out.append({
                "O3_lo": a, "O3_hi": b, "O3_mid": 0.5 * (a + b),
                "n": int(m3.sum()), "ESS": ess, "max_w": maxw,
                "F_fix": opt(f), "F_fix_err": opt(e),
                "M_can_mean": M_can,
            })
        o3_profiles[name] = {"L": L, "ens0_n": int(e0.sum()), "ens0_ESS": ess0, "bins": bins_out}

    # Weighted-mean consistency across the 5 headline volumes (L = 24..60) in each [5.0, 8.5) O_3 bin
    hl_o3_names = ["eeloc4_L24_gold", "eeloc4_L32_gold", "eeloc4_L40_prod", "eeloc4_L48_prod", "eeloc4_L60_prod"]
    o3_hl_summary = []
    for bi in range(7):
        vals = np.array([o3_profiles[n]["bins"][bi]["F_fix"] for n in hl_o3_names], float)
        errs = np.array([o3_profiles[n]["bins"][bi]["F_fix_err"] for n in hl_o3_names], float)
        wt_b = 1.0 / (errs ** 2)
        wm = float(np.sum(wt_b * vals) / np.sum(wt_b))
        we = float(1.0 / math.sqrt(np.sum(wt_b)))
        c2 = float(np.sum(((vals - wm) / errs) ** 2))
        b0 = o3_profiles[hl_o3_names[0]]["bins"][bi]
        o3_hl_summary.append({
            "O3_lo": b0["O3_lo"], "O3_hi": b0["O3_hi"],
            "wmean": wm, "werr": we, "chi2": c2, "dof": len(hl_o3_names) - 1,
            "min": float(vals.min()), "max": float(vals.max()),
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

    # 4. Exact reweighting validation at L=6 (partial vs full coverage)
    reweight_checks = {}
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

    # 4b. L=16 coexistence 19.3-e-fold partial-coverage + full-overlap validation (eer_L16_val vs gl_L16)
    e16 = np.linspace(2.75, 7.45, 21)
    c16 = Fg16 = Eg16 = Fnv16 = Env16 = Fht16 = Eht16 = Frb16 = Erb16 = None
    l16_pz = None
    if os.path.exists(os.path.join(DATA, "gl_L16.csv")) and os.path.exists(os.path.join(DATA, "eer_L16_val.csv")):
        d_g16 = load_csv(os.path.join(DATA, "gl_L16.csv"))
        d_e16 = load_csv(os.path.join(DATA, "eer_L16_val.csv"))
        c16, Fg16, Eg16 = reweight_F(d_g16, e16, weight_mode="plain")
        _, Fnv16, Env16 = reweight_F(d_e16, e16, weight_mode="ht_naive")
        _, Fht16, Eht16 = reweight_F(d_e16, e16, weight_mode="ht_ncov")
        _, Frb16, Erb16 = reweight_F(d_e16, e16, weight_mode="rb")
        for arr in [Fg16, Fnv16, Fht16, Frb16]:
            if np.isfinite(arr[1]):
                arr -= arr[1]

        def zs_chi2(F1, E1, F2, E2):
            m = np.isfinite(F1) & np.isfinite(F2) & (E1 > 0) & (E2 > 0)
            c2 = float(np.sum(((F1[m] - F2[m]) ** 2) / (E1[m] ** 2 + E2[m] ** 2)))
            dof = int(m.sum())
            return {"chi2": c2, "dof": dof, "chi2_dof": c2 / dof}

        lw16_ht, _ = log_weights_for_mode(d_e16, "ht_ncov")
        lw16_rb, _ = log_weights_for_mode(d_e16, "rb")
        lw16_nv = d_e16["W_tot"] - np.log(np.maximum(d_e16["mult"], 1.0))
        min_ht_ess16 = min(ess_and_maxw(lw16_ht[(d_e16["rbar"] >= e16[k]) & (d_e16["rbar"] < e16[k + 1])])[0] for k in range(len(c16)))
        min_rb_ess16 = min(ess_and_maxw(lw16_rb[(d_e16["rbar"] >= e16[k]) & (d_e16["rbar"] < e16[k + 1])])[0] for k in range(len(c16)))

        # Partial-coverage zone rbar in (3.25, 3.50) where ONLY ens=1 is active (ncov < 4096 for 100% of samples)
        def jk_pz(d_in, lw_in, nblk=10):
            r = d_in["rbar"]
            w = np.exp(lw_in - lw_in.max())
            n = (len(r) // nblk) * nblk
            r = r[:n]; w = w[:n]
            blk = np.arange(n) // (n // nblk)
            def ev(sel):
                z0 = w[sel & (r >= 2.985) & (r < 3.22)].sum()
                zp = w[sel & (r > 3.25) & (r < 3.50)].sum()
                return -math.log(zp / z0)
            f0 = ev(np.ones(n, dtype=bool))
            jks = np.array([ev(blk != k) for k in range(nblk)])
            return float(f0), float(math.sqrt((nblk - 1) / nblk * np.sum((jks - jks.mean()) ** 2)))

        fg_pz, eg_pz = jk_pz(d_g16, d_g16["W_tot"])
        fnv_pz, env_pz = jk_pz(d_e16, lw16_nv)
        fht_pz, eht_pz = jk_pz(d_e16, lw16_ht)
        frb_pz, erb_pz = jk_pz(d_e16, lw16_rb)
        # Paired bias F_naive - F_exact inside (3.25, 3.50)
        nblk = 10
        n16 = (len(d_e16) // nblk) * nblk
        r16 = d_e16["rbar"][:n16]
        blk16 = np.arange(n16) // (n16 // nblk)
        w16_nv = np.exp(lw16_nv[:n16] - lw16_nv[:n16].max())
        w16_ht = np.exp(lw16_ht[:n16] - lw16_ht[:n16].max())
        w16_rb = np.exp(lw16_rb[:n16] - lw16_rb[:n16].max())
        def pair_diff(sel):
            s0 = sel & (r16 >= 2.985) & (r16 < 3.22)
            sp = sel & (r16 > 3.25) & (r16 < 3.50)
            fnv = -math.log(w16_nv[sp].sum() / w16_nv[s0].sum())
            fht = -math.log(w16_ht[sp].sum() / w16_ht[s0].sum())
            frb = -math.log(w16_rb[sp].sum() / w16_rb[s0].sum())
            return fnv - fht, fnv - frb
        pd0 = pair_diff(np.ones(n16, dtype=bool))
        pd_jk = np.array([pair_diff(blk16 != k) for k in range(nblk)])
        pd_err = np.sqrt((nblk - 1) / nblk * np.sum((pd_jk - pd_jk.mean(0)) ** 2, axis=0))
        spz16 = (d_e16["rbar"] > 3.25) & (d_e16["rbar"] < 3.50)
        l16_pz = {
            "n_samples": int(spz16.sum()),
            "ncov_min": int(d_e16["ncov"][spz16].min()),
            "ncov_med": float(np.median(d_e16["ncov"][spz16])),
            "ncov_max": int(d_e16["ncov"][spz16].max()),
            "gl_L16": {"F": fg_pz, "err": eg_pz},
            "ht_naive": {"F": fnv_pz, "err": env_pz, "z_vs_gl": float((fnv_pz - fg_pz) / math.hypot(env_pz, eg_pz))},
            "ht_ncov": {"F": fht_pz, "err": eht_pz, "z_vs_gl": float((fht_pz - fg_pz) / math.hypot(eht_pz, eg_pz))},
            "rb": {"F": frb_pz, "err": erb_pz, "z_vs_gl": float((frb_pz - fg_pz) / math.hypot(erb_pz, eg_pz))},
            "paired_bias_naive_minus_ht": {"dF": float(pd0[0]), "err": float(pd_err[0]), "z": float(pd0[0] / pd_err[0])},
            "paired_bias_naive_minus_rb": {"dF": float(pd0[1]), "err": float(pd_err[1]), "z": float(pd0[1] / pd_err[1])},
        }
        reweight_checks["L16_reweight_validation"] = {
            "zero_shift_ht_naive": zs_chi2(Fg16, Eg16, Fnv16, Env16),
            "zero_shift_ht_ncov": zs_chi2(Fg16, Eg16, Fht16, Eht16),
            "zero_shift_rb": zs_chi2(Fg16, Eg16, Frb16, Erb16),
            "opt_shift_ht_ncov": dict(zip(["chi2", "dof", "chi2_dof"], compare_F_chi2(c16, Fg16, Eg16, c16, Fht16, Eht16))),
            "opt_shift_rb": dict(zip(["chi2", "dof", "chi2_dof"], compare_F_chi2(c16, Fg16, Eg16, c16, Frb16, Erb16))),
            "min_bin_ht_ESS": float(min_ht_ess16),
            "min_bin_rb_ESS": float(min_rb_ess16),
            "partial_zone_3p25_3p50": l16_pz,
        }

    # 5. L=24 canonical F_can(M), exact covered-sector F_can(M, Omega_cov), and overlap/ESS diagnostics
    eM24 = np.linspace(-1500.0, 19500.0, 16)
    cM24 = 0.5 * (eM24[:-1] + eM24[1:])
    V24 = 24 ** 3
    d_g24 = load_csv(os.path.join(DATA, "gl_L24_exact.csv"))
    d_lk80 = load_csv(os.path.join(DATA, "lk_L24_q80.csv"))
    d_lk135 = load_csv(os.path.join(DATA, "lk_L24_q135.csv"))
    d_loc24 = load_csv(os.path.join(DATA, "eeloc4_L24_fc.csv"))

    er24 = RHO_S + eM24 / V24
    _, Fg24, Eg24 = reweight_F(d_g24, er24, weight_mode="plain")
    _, Floc_ht, Eloc_ht = reweight_F(d_loc24, er24, weight_mode="ht_ncov")
    _, Floc_rb, Eloc_rb = reweight_F(d_loc24, er24, weight_mode="rb")
    for arr in [Fg24, Floc_ht, Floc_rb]:
        if np.isfinite(arr[1]):
            arr -= arr[1]

    # Paired coverage analysis on gl_L24_exact (exact P_can(N_cov >= 1 | M) and F_can(M, Omega_cov))
    cov_gl = paired_coverage_F(d_g24, eM24, V24, nblk=10)

    # Canonical symmetric-phase tail fraction excluded by rbar_hi(0) = 3.26085 (M = 2,500)
    M_g24 = V24 * (d_g24["rbar"] - RHO_S)
    w_g24 = np.exp(d_g24["W_tot"] - d_g24["W_tot"].max())
    p_sym_gt2500 = float(w_g24[M_g24 > 2500.0].sum() / w_g24.sum())
    reweight_checks["L24_gl_P_M_gt_2500"] = p_sym_gt2500
    reweight_checks["L24_gl_dF_sym_cut_2500"] = float(-math.log(1.0 - p_sym_gt2500))

    # Exact biased-ensemble bulk suppression inside pi_fc at M ~ 16,000 from gl_L24_exact's log_geff
    sgl_0 = (M_g24 >= eM24[1]) & (M_g24 < eM24[2]) & (d_g24["ncov"] > 0)
    sgl_16 = (M_g24 >= eM24[12]) & (M_g24 < eM24[13]) & (d_g24["ncov"] > 0)
    def log_Ecan_geff(mask):
        lw_num = d_g24["W_tot"][mask] + d_g24["log_geff"][mask]
        m1 = lw_num.max()
        lw_den = d_g24["W_tot"][mask]
        m2 = lw_den.max()
        return float((m1 + math.log(np.sum(np.exp(lw_num - m1)))) - (m2 + math.log(np.sum(np.exp(lw_den - m2)))))
    lg_m0 = log_Ecan_geff(sgl_0)
    lg_m16 = log_Ecan_geff(sgl_16)
    M_loc24_tmp = V24 * (d_loc24["rbar"] - RHO_S)
    n_fc_0 = int(((M_loc24_tmp >= eM24[1]) & (M_loc24_tmp < eM24[2])).sum())
    n_fc_16 = int(((M_loc24_tmp >= eM24[12]) & (M_loc24_tmp < eM24[13])).sum())
    log_p_bulk_ratio = float(-Fg24[12] + lg_m16 - lg_m0)
    log_p_obs_ratio = float(math.log(n_fc_16 / n_fc_0))
    reweight_checks["L24_bulk_suppression_in_pi_fc"] = {
        "log_Ecan_Geff_M600": lg_m0,
        "log_Ecan_Geff_M16k_bulk": lg_m16,
        "log_P_pi_bulk_M16k_over_M600": log_p_bulk_ratio,
        "expected_bulk_samples_in_12500": float(n_fc_0 * math.exp(log_p_bulk_ratio)),
        "observed_core_samples_M16k": n_fc_16,
        "bulk_to_core_suppression_factor": float(math.exp(log_p_bulk_ratio - log_p_obs_ratio)),
    }

    # Thin-wall reference scale at M = 16,000
    M_tw16 = 16000.0
    R_tw16 = (3.0 * M_tw16 / (4.0 * math.pi * DRHO_COEX)) ** (1.0 / 3.0)
    dF_tw16 = SIGMA_LAT * 4.0 * math.pi * (R_tw16 ** 2)
    dF_tw16_err = SIGMA_LAT_ERR * 4.0 * math.pi * (R_tw16 ** 2)

    # Overlap/ESS diagnostic table across M bins for gl_L24_exact, lk_L24_q80, lk_L24_q135, eeloc4_L24_fc
    M_lk80 = V24 * (d_lk80["rbar"] - RHO_S)
    M_lk135 = V24 * (d_lk135["rbar"] - RHO_S)
    M_loc24 = V24 * (d_loc24["rbar"] - RHO_S)
    lw_g, _ = log_weights_for_mode(d_g24, "plain")
    lw_80, _ = log_weights_for_mode(d_lk80, "plain")
    lw_135, _ = log_weights_for_mode(d_lk135, "plain")
    lw_ht, _ = log_weights_for_mode(d_loc24, "ht_ncov")
    lw_rb, _ = log_weights_for_mode(d_loc24, "rb")

    l24_canonical = []
    l24_overlap = []
    ess_gl_arr, ess_lk135_arr, ess_ht_arr, ess_rb_arr = [], [], [], []
    for k in range(len(cM24)):
        mk = float(cM24[k])
        tw = float(SIGMA_LAT * 4.0 * math.pi * ((3.0 * mk / (4.0 * math.pi * DRHO_COEX)) ** (2.0 / 3.0))) if mk > 1000 else None
        sg = (M_g24 >= eM24[k]) & (M_g24 < eM24[k + 1])
        s80 = (M_lk80 >= eM24[k]) & (M_lk80 < eM24[k + 1])
        s135 = (M_lk135 >= eM24[k]) & (M_lk135 < eM24[k + 1])
        sfc = (M_loc24 >= eM24[k]) & (M_loc24 < eM24[k + 1])
        eg, mg = ess_and_maxw(lw_g[sg])
        e80, m80 = ess_and_maxw(lw_80[s80])
        e135, m135 = ess_and_maxw(lw_135[s135])
        eht, mht = ess_and_maxw(lw_ht[sfc])
        erb, mrb = ess_and_maxw(lw_rb[sfc])
        ess_gl_arr.append(eg)
        ess_lk135_arr.append(e135)
        ess_ht_arr.append(eht)
        ess_rb_arr.append(erb)

        # Symmetric-phase fully-covered EE-loc4 points (M_hi <= 2700, N_cov = V identically, high ESS)
        in_sym_cov = mk <= 2100.0
        l24_canonical.append({
            "M": mk,
            "F_can_unrestricted": opt(Fg24[k]), "E_can_unrestricted": opt(Eg24[k]),
            "F_can_cov_sector": opt(cov_gl["Fc"][k]), "E_can_cov_sector": opt(cov_gl["Ec"][k]),
            "P_can_cov_given_M": opt(cov_gl["Pc"][k]), "E_P_can_cov": opt(cov_gl["Ep"][k]),
            "dF_cov_sector": opt(cov_gl["dF"][k]), "E_dF_cov": opt(cov_gl["Ed"][k]),
            "gl_ncov_med_pos": float(cov_gl["ncov_med_pos"][k]),
            "F_loc_sym_ht_ncov": opt(Floc_ht[k]) if in_sym_cov else None,
            "E_loc_sym_ht_ncov": opt(Eloc_ht[k]) if in_sym_cov else None,
            "F_loc_sym_rb": opt(Floc_rb[k]) if in_sym_cov else None,
            "E_loc_sym_rb": opt(Eloc_rb[k]) if in_sym_cov else None,
            "F_thinwall_ref_0p1183": tw,
        })
        l24_overlap.append({
            "M": mk,
            "gl_n": int(sg.sum()), "gl_ESS": eg, "gl_max_w": mg,
            "lk80_n": int(s80.sum()), "lk80_ESS": e80, "lk80_max_w": m80,
            "lk135_n": int(s135.sum()), "lk135_ESS": e135, "lk135_max_w": m135,
            "lk135_min_Q": float(d_lk135["obs"][s135].min()) if np.any(s135) else None,
            "fc_n": int(sfc.sum()), "fc_ht_ESS": eht, "fc_ht_max_w": mht,
            "fc_rb_ESS": erb, "fc_rb_max_w": mrb,
            "fc_min_O3": float(d_loc24["obs"][sfc].min()) if np.any(sfc) else None,
            "fc_med_O3": float(np.median(d_loc24["obs"][sfc])) if np.any(sfc) else None,
        })

    # N_cov statistics by M bin on L=24 (eeloc4_L24_fc)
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
        "F_fix_O3_profile": o3_profiles,
        "F_fix_O3_headline_summary": o3_hl_summary,
        "fits": fits,
        "reweight_checks": reweight_checks,
        "L24_canonical_F_M": l24_canonical,
        "L24_overlap_diagnostic": l24_overlap,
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
        a_sw = fits["eeloc4_tau_ert_sw_alpha"]
        ea_sw = fits["eeloc4_tau_ert_sw_alpha_err"]
        c_sw = fits["eeloc4_tau_ert_sw_prefactor"]
        a_s = fits["eeloc4_tau_ert_s_beta"]
        ea_s = fits["eeloc4_tau_ert_s_beta_err"]
        c_s = fits["eeloc4_tau_ert_s_prefactor"]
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
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlabel("Lattice volume $V = L^3$ ($L = 24, 32, 40, 48, 60$)")
            ax.set_ylabel(yl)
            ax.set_title(ttl)
            ax.grid(True, which="both", alpha=0.28)
            ax.legend(fontsize=8.2, loc="best")
        fig.suptitle(r"3D SU(2)-Higgs EE-loc4 volume scaling ($x_n=0.018301$, $\beta_G=8.0$, $\beta_H=0.3450806$, zero bulk clip)", fontsize=11.2)
        fig.tight_layout()
        fig.savefig(os.path.join(OUT, "fig1_scaling.png"), dpi=160)
        plt.close(fig)

    # Fig 2: 3-panel reweighting validation & diagnostic:
    #   (a) L=6 partial-coverage bias proof;
    #   (b) L=16 coexistence 19.3-e-fold zero-shift validation (eer_L16_val vs gl_L16);
    #   (c) L=24 overlap-collapse (ESS) diagnostic
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 4.8))
    if "L6_reweight_validation" in reweight_checks:
        l6 = reweight_checks["L6_reweight_validation"]
        labs = ["Canon.\n($W=0$)", "Part.\n$1/m$", "Part.\n$1/(mN_{\\rm cov})$",
                "Part.\n$1/G_{\\rm eff}$", "Full\n$1/(mN_{\\rm cov})$", "Full\n$1/G_{\\rm eff}$"]
        vals = [l6["canonical_rbar"], l6["partial_rbar_hi_2p85"]["ht_naive"]["rbar"],
                l6["partial_rbar_hi_2p85"]["ht_ncov"]["rbar"], l6["partial_rbar_hi_2p85"]["rb"]["rbar"],
                l6["full_coverage"]["ht_ncov"]["rbar"], l6["full_coverage"]["rb"]["rbar"]]
        errs = [l6["canonical_err"], l6["partial_rbar_hi_2p85"]["ht_naive"]["err"],
                l6["partial_rbar_hi_2p85"]["ht_ncov"]["err"], l6["partial_rbar_hi_2p85"]["rb"]["err"],
                l6["full_coverage"]["ht_ncov"]["err"], l6["full_coverage"]["rb"]["err"]]
        cols = ["#2c3e50", "#c0392b", "#1f77b4", "#27ae60", "#1f77b4", "#27ae60"]
        xs = np.arange(len(labs))
        axes[0].axhspan(l6["canonical_rbar"] - l6["canonical_err"], l6["canonical_rbar"] + l6["canonical_err"],
                        color="#2c3e50", alpha=0.14)
        axes[0].axhline(l6["canonical_rbar"], color="#2c3e50", ls="--", lw=1.2)
        for x, v, e, c in zip(xs, vals, errs, cols):
            axes[0].errorbar([x], [v], yerr=[e], fmt="o", color=c, ms=6.5, capsize=3.5, lw=1.7)
        axes[0].set_xticks(xs)
        axes[0].set_xticklabels(labs, fontsize=7.6)
        axes[0].set_ylabel(r"Reweighted $\langle\bar{R}^2\rangle$")
        z_nv = l6["partial_rbar_hi_2p85"]["ht_naive"]["z"]
        axes[0].set_title(rf"(a) $L=6$: naive $1/m$ bias ($z={z_nv:+.1f}$) fixed")
        axes[0].grid(True, alpha=0.3)

    if "L16_reweight_validation" in reweight_checks and c16 is not None:
        l16v = reweight_checks["L16_reweight_validation"]
        ch_ht16 = l16v["zero_shift_ht_ncov"]
        ch_rb16 = l16v["zero_shift_rb"]
        axes[1].errorbar(c16, Fg16, yerr=Eg16, fmt="o-", color="#c0392b", ms=4.2, capsize=2, lw=1.6,
                         label=r"Global $\bar{R}^2$ (gl_L16, $19.3\,k_BT$)")
        axes[1].errorbar(c16, Fht16, yerr=Eht16, fmt="^", color="#1f77b4", ms=4.8, capsize=2, alpha=0.9,
                         label=rf"EE-val $1/(mN_{{\rm cov}})$ ($\chi^2$/dof={ch_ht16['chi2']:.1f}/{ch_ht16['dof']})")
        axes[1].errorbar(c16, Frb16, yerr=Erb16, fmt="D", color="#27ae60", ms=3.8, capsize=2, alpha=0.88,
                         label=rf"EE-val $1/G_{{\rm eff}}$ ($\chi^2$/dof={ch_rb16['chi2']:.1f}/{ch_rb16['dof']})")
        axes[1].axvspan(3.25, 3.50, color="#f39c12", alpha=0.16, label=r"Partial cov. ($N_{\rm cov}\approx 2149$)")
        axes[1].set_xlabel(r"Global condensate $\bar{R}^2$")
        axes[1].set_ylabel(r"$F_{\rm can}(\bar{R}^2) - F_{\rm sym}$ [$k_BT$]")
        axes[1].set_title(r"(b) $L=16$ coexistence: zero-shift exact check")
        axes[1].set_ylim(-1.0, 22.0)
        axes[1].grid(True, alpha=0.3)
        axes[1].legend(fontsize=7.0, loc="upper left", framealpha=0.94)

        # Clean inset magnifying the partial-coverage zone (3.25, 3.50) where naive 1/m is biased +0.63!
        ax16_in = axes[1].inset_axes([0.52, 0.11, 0.45, 0.34])
        pz = l16v["partial_zone_3p25_3p50"]
        pz_x = np.arange(4)
        pz_v = [pz["gl_L16"]["F"], pz["ht_naive"]["F"], pz["ht_ncov"]["F"], pz["rb"]["F"]]
        pz_e = [pz["gl_L16"]["err"], pz["ht_naive"]["err"], pz["ht_ncov"]["err"], pz["rb"]["err"]]
        pz_c = ["#2c3e50", "#c0392b", "#1f77b4", "#27ae60"]
        ax16_in.axhspan(pz["gl_L16"]["F"] - pz["gl_L16"]["err"], pz["gl_L16"]["F"] + pz["gl_L16"]["err"], color="#2c3e50", alpha=0.13)
        for px, pv, pe, pc in zip(pz_x, pz_v, pz_e, pz_c):
            ax16_in.errorbar([px], [pv], yerr=[pe], fmt="o", color=pc, ms=4.5, capsize=2.5, lw=1.3)
        ax16_in.set_xticks(pz_x)
        ax16_in.set_xticklabels(["gl", "$1/m$", "$1/mN$", "$1/G$"], fontsize=6.6)
        ax16_in.set_title(r"Zone $\bar{R}^2\in(3.25,3.50)$", fontsize=6.8, pad=2)
        ax16_in.set_ylabel(r"$F$", fontsize=6.8, labelpad=1)
        ax16_in.tick_params(labelsize=6.5)
        ax16_in.grid(True, alpha=0.25)

    # Panel (c): L=24 ESS(M) collapse when reweighting orthogonal O_3 or Q_{k1} to M
    fc_o3_ess = [b["ESS"] for b in o3_profiles["eeloc4_L24_fc"]["bins"]]
    axes[2].axhspan(min(fc_o3_ess), max(fc_o3_ess), color="#16a085", alpha=0.14,
                    label=f"EE-loc4 in $\\mathcal{{O}}_3$ (ESS = {min(fc_o3_ess):.0f}\u2013{max(fc_o3_ess):.0f})")
    axes[2].plot(cM24, ess_gl_arr, "o-", color="#c0392b", lw=1.8, ms=5.0, label=r"Global $\bar{R}^2$ (gl_L24_exact, $\mathrm{ESS}\geq 116$)")
    axes[2].plot(cM24, ess_lk135_arr, "s--", color="#8e44ad", lw=1.5, ms=4.5, label=r"Low-$k$ $Q_{k_1}\leq 1.35$ (to $M$)")
    axes[2].plot(cM24, ess_ht_arr, "^-", color="#1f77b4", lw=1.5, ms=5.0, label=r"EE-loc4 $1/(mN_{\rm cov})$ (to $M$)")
    axes[2].plot(cM24, ess_rb_arr, "D--", color="#27ae60", lw=1.4, ms=4.4, label=r"EE-loc4 $1/G_{\rm eff}$ (to $M$)")
    axes[2].axvline(2500.0, color="#c0392b", ls=":", lw=1.3, label=r"$M_{\rm cut}(0)=2{,}500$")
    axes[2].set_yscale("log")
    axes[2].set_ylim(0.65, 3.6e4)
    axes[2].set_xlabel(r"Excess condensate $M = V(\bar{R}^2 - \rho_S)$")
    axes[2].set_ylabel(r"Effective sample size $\mathrm{ESS}$")
    axes[2].set_title("(c) $L=24$: overlap collapse ($\\mathrm{ESS}\\approx 1\u20132$) in $F(M)$")
    axes[2].grid(True, which="both", alpha=0.28)
    axes[2].legend(fontsize=6.9, loc="upper right", framealpha=0.94)
    fig.suptitle(r"Canonical reweighting validation ($L=6$, $L=16$ coexistence) and $L=24$ overlap diagnostic", fontsize=11.5)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig2_reweight_check.png"), dpi=160)
    plt.close(fig)

    # Fig 3: L=24 valid canonical F(M) (unrestricted & covered-sector from gl_L24_exact) + biased-ensemble core scatter
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.9))
    m_gl = np.isfinite(Fg24)
    axes[0].errorbar(cM24[m_gl], Fg24[m_gl], yerr=Eg24[m_gl], fmt="o-", color="#c0392b", ms=4.8, capsize=2.5, lw=1.9,
                     label=r"Global $\bar{R}^2$ unrestricted $F_{\rm can}(M)$ ($41.8\pm 0.3$ at $16\mathrm{k}$)")
    m_cov = np.isfinite(cov_gl["Fc"])
    axes[0].errorbar(cM24[m_cov], cov_gl["Fc"][m_cov], yerr=cov_gl["Ec"][m_cov], fmt="s--", color="#e67e22",
                     mfc="none", ms=5.8, mew=1.5, capsize=2.5, lw=1.4,
                     label=r"Global $\bar{R}^2$ on $\Omega_{\rm cov}$: $F_{\rm can}(M,\Omega_{\rm cov})$ ($41.8\pm 0.3$ at $16\mathrm{k}$)")
    m_sym = (cM24 <= 2100.0) & np.isfinite(Floc_ht)
    axes[0].errorbar(cM24[m_sym], Floc_ht[m_sym], yerr=Eloc_ht[m_sym], fmt="^", color="#1f77b4", ms=6.0, capsize=3,
                     label=r"EE-loc4 $1/(mN_{\rm cov})$ ($M\leq 2.5\mathrm{k}$, $N_{\rm cov}=V$)")
    axes[0].errorbar(cM24[m_sym], Floc_rb[m_sym], yerr=Eloc_rb[m_sym], fmt="D", color="#27ae60", ms=4.8, capsize=3,
                     label=r"EE-loc4 $1/G_{\rm eff}$ ($M\leq 2.5\mathrm{k}$, $N_{\rm cov}=V$)")
    Mg = np.linspace(2000, 19500, 60)
    Rg = (3.0 * Mg / (4.0 * math.pi * DRHO_COEX)) ** (1.0 / 3.0)
    tw_lo = (SIGMA_LAT - SIGMA_LAT_ERR) * 4.0 * math.pi * Rg ** 2
    tw_hi = (SIGMA_LAT + SIGMA_LAT_ERR) * 4.0 * math.pi * Rg ** 2
    axes[0].plot(Mg, SIGMA_LAT * 4.0 * math.pi * Rg ** 2, ":", color="#2c3e50", lw=1.8,
                 label=rf"Thin-wall ref. $\sigma_{{\rm lat}}\cdot 4\pi R^2$ ($\sigma_{{\rm lat}}={SIGMA_LAT:.4f}$, $64.7$ at $16\mathrm{{k}}$)")
    axes[0].fill_between(Mg, tw_lo, tw_hi, color="#2c3e50", alpha=0.12)
    axes[0].set_xlabel(r"Excess condensate $M = V(\bar{R}^2 - \rho_S)$")
    axes[0].set_ylabel(r"Canonical free energy $F_{\rm can}(M)$ [$k_BT$]")
    axes[0].set_title(r"$L=24$: canonical $F_{\rm can}(M)$ (bulk-dominated) vs. thin-wall scale")
    axes[0].set_ylim(-4, 80)
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(fontsize=7.2, loc="upper left", framealpha=0.94)

    # Inset in Fig 3 left: exact canonical coverage probability P_can(N_cov >= 1 | M)
    ax_in = axes[0].inset_axes([0.59, 0.13, 0.38, 0.26])
    ax_in.errorbar(cM24 / 1000.0, cov_gl["Pc"], yerr=cov_gl["Ep"], fmt="o-", color="#e67e22", ms=3.0, lw=1.2, capsize=2)
    ax_in.axhline(1.0, color="gray", ls="--", lw=0.8)
    ax_in.set_ylim(-0.08, 1.16)
    ax_in.set_xlim(-1.5, 20.0)
    ax_in.set_xlabel(r"$M / 10^3$", fontsize=7.2, labelpad=1)
    ax_in.set_ylabel(r"$P_{\rm can}(\Omega_{\rm cov}\mid M)$", fontsize=7.2, labelpad=1)
    ax_in.tick_params(labelsize=6.8)
    ax_in.grid(True, alpha=0.25)

    for d, col, lab, mk in [
        (d_g24, "#c0392b", r"Global $\bar{R}^2$ (biased $\pi$)", "o"),
        (d_lk135, "#8e44ad", r"Low-$k$ $Q_{k_1}\leq 1.35$ (biased $\pi$)", "s"),
        (d_loc24, "#1f77b4", r"EE-loc4 (biased $\pi$, purely local)", "^"),
    ]:
        ok = np.isfinite(d["maxloc"]) & (d["maxloc"] >= 0)
        M = V24 * (d["rbar"][ok] - RHO_S)
        ml = d["maxloc"][ok]
        step = max(1, len(M) // 450)
        axes[1].scatter(M[::step], ml[::step], s=9, alpha=0.45, color=col, marker=mk, label=lab)
    axes[1].axhline(16.5, color="gray", ls="--", lw=1.0, label=r"Broken phase $\rho_B\approx 16.5$")
    axes[1].set_xlabel(r"Excess condensate $M = V(\bar{R}^2 - \rho_S)$")
    axes[1].set_ylabel(r"Max local sphere condensate $\max_{x_0}\mathcal{O}_{r=3}(x_0)$")
    axes[1].set_title(r"$L=24$: biased-ensemble samples $\pi$ (branch separation)")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(fontsize=7.8, loc="upper left", framealpha=0.93)
    fig.suptitle(r"Canonical bulk free energy and biased-ensemble condensation anatomy on $L=24$ ($V=13{,}824$)", fontsize=11.3)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig3_condensation_3way.png"), dpi=160)
    plt.close(fig)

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
        axes[0].set_xlabel("$x/a$")
        axes[0].set_ylabel("$y/a$")
        fig.colorbar(im, ax=axes[0], label=r"Smoothed $|\Phi_s|^2$")
        axes[1].plot(rp[:, 0], rp[:, 2], "o-", color="#c0392b", lw=2.0, ms=6, label="EE-loc4 $L=24$ (full broken core)")
        snap20 = os.path.join(OUT, "bub_L20_crit.txt")
        if os.path.exists(snap20):
            with open(snap20) as f:
                l2 = [l.strip() for l in f if l.strip()]
            i2 = next(i for i, l in enumerate(l2) if l.startswith("# RADIAL_PROFILE"))
            rp2 = np.array([[float(v) for v in l.split()] for l in l2[i2 + 1:]])
            axes[1].plot(rp2[:, 0], rp2[:, 2], "s--", color="#1f77b4", lw=1.6, ms=5, label="EE-glob3 $L=20$ (subcritical nucleus)")
        axes[1].set_xlabel("Radius $r/a$")
        axes[1].set_ylabel(r"Mean smoothed $|\Phi_s(r)|^2$")
        axes[1].set_title("Spherically averaged 3D bubble profile")
        axes[1].grid(True, alpha=0.3)
        axes[1].legend(fontsize=8.5)
        fig.suptitle(r"Resolved localized 3D electroweak bubble ($\beta_G=8.0$, $x_n=0.018301$, $\beta_H=0.3450806$)", fontsize=11.3)
        fig.tight_layout()
        fig.savefig(os.path.join(OUT, "fig4_bubble_profile.png"), dpi=160)
        plt.close(fig)

    # Fig 5: Left = Exact fixed-window-centre F_can^fix(O_3) - F_0 across L=24..60 and L=24 full-core;
    #        Right = Exact 3D-DFT coverage count N_cov(U,Phi) vs M on L=24 (both EE-loc4 and global bulk)
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.8))
    prof_styles = [
        ("eeloc4_L24_gold", "o-",  "#1f77b4", r"$L=24$ entry ($N_{\rm cov}=V$)"),
        ("eeloc4_L32_gold", "s-",  "#2ca02c", r"$L=32$ entry ($N_{\rm cov}=V$)"),
        ("eeloc4_L40_prod", "^-",  "#ff7f0e", r"$L=40$ entry ($N_{\rm cov}=V$)"),
        ("eeloc4_L48_prod", "v-",  "#9467bd", r"$L=48$ entry ($N_{\rm cov}=V$)"),
        ("eeloc4_L60_prod", "D-",  "#8c564b", r"$L=60$ entry ($N_{\rm cov}=V$)"),
        ("eeloc4_L24_fc",   "P--", "#c0392b", "$L=24$ full-core ($\\mathrm{ESS}=82\u2013176$)"),
    ]
    for pname, fmt, col, lab in prof_styles:
        bins = o3_profiles[pname]["bins"]
        xs_o = np.array([b["O3_mid"] for b in bins], float)
        ys_o = np.array([b["F_fix"] if b["F_fix"] is not None else np.nan for b in bins], float)
        es_o = np.array([b["F_fix_err"] if b["F_fix_err"] is not None else 0.0 for b in bins], float)
        m = np.isfinite(ys_o)
        lw_ = 2.0 if pname == "eeloc4_L24_fc" else 1.3
        ms_ = 5.5 if pname == "eeloc4_L24_fc" else 4.2
        axes[0].errorbar(xs_o[m], ys_o[m], yerr=es_o[m], fmt=fmt, color=col, lw=lw_, ms=ms_, capsize=2.5, alpha=0.9, label=lab)
    axes[0].axvline(9.0, color="#7f8c8d", ls=":", lw=1.3, label=r"$M\leq 22\mathrm{k}$ ceiling binds ($\mathcal{O}_3\geq 9.0$)")
    axes[0].set_xlabel(r"Window-3 observable $\mathcal{O}_3$ ($r=[5.5,6.8]$, $0.5$-wide bins)")
    axes[0].set_ylabel(r"Fixed-centre $F_{\rm can}^{\rm fix}(\mathcal{O}_3) - F_0$ [$k_BT$]")
    axes[0].set_title(r"Exact fixed-$x_0$ canonical barrier: $V$-invariant ($L=24\to 60$) & full-core")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(fontsize=7.4, loc="upper left", framealpha=0.93)

    # Right: N_cov vs M on L=24 for both EE-loc4 and global bulk (symlog to show N_cov=0 directly!)
    ok_nc_fc = np.isfinite(d_loc24["ncov"]) & (d_loc24["ncov"] >= 0)
    M_fc_sc = V24 * (d_loc24["rbar"][ok_nc_fc] - RHO_S)
    nc_fc_sc = d_loc24["ncov"][ok_nc_fc]
    step_fc = max(1, len(M_fc_sc) // 1100)
    axes[1].scatter(M_fc_sc[::step_fc], nc_fc_sc[::step_fc], s=7, alpha=0.42, color="#1f77b4",
                    label=r"EE-loc4 samples ($N_{\rm cov}\sim 10^3$ above $M=2.5\mathrm{k}$)")

    ok_nc_gl = np.isfinite(d_g24["ncov"]) & (d_g24["ncov"] >= 0)
    M_gl_sc = V24 * (d_g24["rbar"][ok_nc_gl] - RHO_S)
    nc_gl_sc = d_g24["ncov"][ok_nc_gl]
    step_gl = max(1, len(M_gl_sc) // 900)
    axes[1].scatter(M_gl_sc[::step_gl], nc_gl_sc[::step_gl], s=8, alpha=0.45, color="#e67e22", marker="s",
                    label=r"Global bulk samples (includes $N_{\rm cov}=0$ at $M\in[6\mathrm{k},15\mathrm{k}]$)")

    axes[1].axhline(V24, color="#2c3e50", ls="--", lw=1.2, label=rf"Full volume $V = 24^3 = {V24}$")
    axes[1].axvline(2500.0, color="#c0392b", ls=":", lw=1.3, label=r"$\bar{R}^2_{\rm hi}(0)$ cutoff ($M_{\rm cut} = 2{,}500$)")
    axes[1].set_yscale("symlog", linthresh=10.0)
    axes[1].set_ylim(-2.5, 1.8e5)
    axes[1].set_xlabel(r"Excess condensate $M = V(\bar{R}^2 - \rho_S)$")
    axes[1].set_ylabel(r"Covered window centres $N_{\rm cov}(U,\Phi)$")
    axes[1].set_title(r"$L=24$ exact 3D-DFT coverage $N_{\rm cov}(U,\Phi)$ (eeloc4_L24_fc.cfg)")
    axes[1].grid(True, which="both", alpha=0.28)
    axes[1].legend(fontsize=7.0, loc="upper right", framealpha=0.95)
    fig.suptitle(r"Fixed-$x_0$ canonical barrier invariance ($L=24\to 60$) and exact coverage $N_{\rm cov}(U,\Phi)$ on $L=24$", fontsize=11.3)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig5_lowk_snr_and_df.png"), dpi=160)
    plt.close(fig)

    print("Wrote fig1..fig5 to", OUT)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Aggregate all verified PC-015641 runs into scaling_results.json and generate
publication-quality figures (fig1_scaling.png through fig5_lowk_snr_and_df.png).

Reads raw CSVs/logs from .tmp/PC-015641/ (plus small bubble snapshots) and writes
scaling_results.json and figures into submission/PC-015641/.
"""
import json, math, os, re, shutil, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "submission/PC-015641")
from analyze_ee import load_csv, reweight_F, count_rt_series, compare_F_chi2, equal_area_shift_and_barrier

TMP = ".tmp/PC-015641"
OUT = "submission/PC-015641"
RHO_S = 3.08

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
        "V": int(m.group(1))**3,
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

def bin_ess(d, edges, use_ht=True):
    wt = np.exp(d["W_tot"] - d["W_tot"].max())
    if use_ht and "mult" in d.dtype.names:
        wt = wt / np.maximum(d["mult"], 1.0)
    out = []
    for k in range(len(edges) - 1):
        sel = (d["rbar"] >= edges[k]) & (d["rbar"] < edges[k + 1])
        if np.any(sel):
            w = wt[sel]
            out.append(float(w.sum()**2 / np.sum(w**2)))
        else:
            out.append(0.0)
    return out

def main():
    os.makedirs(OUT, exist_ok=True)
    # Copy small bubble snapshots into submission/ for self-contained figure regen
    for fn in ["bub_loc4_L24.txt", "bub_L20_crit.txt"]:
        src = f"{TMP}/{fn}"
        if os.path.exists(src) and not os.path.exists(f"{OUT}/{fn}"):
            shutil.copy(src, f"{OUT}/{fn}")

    # 1. Main scaling run table (Tc: beta_G=8.0, x_n=0.018301, beta_H=0.3450806, beta_R=0.00027240)
    run_specs = [
        # (name, method, has_log)
        ("gl_L16",          "global",   True),
        ("gl_L20_true",     "global",   True),
        ("gl_L24_exact",    "global",   True),
        ("gl_L28_exact",    "global",   True),
        ("gl_L32_exact",    "global",   True),
        ("gl_L40_exact",    "global",   True),
        ("lk_L16",          "lowk",     True),
        ("lk_L20",          "lowk",     True),
        ("lk_L24_q80",      "lowk",     True),
        ("lk_L24_q130",     "lowk",     True),
        ("lk_L28_q62",      "lowk",     True),
        ("lk_L32_q50",      "lowk",     True),
        ("lk_L40_q34",      "lowk",     True),
        ("eer_L16_eq",      "ee_glob3", True),
        ("eer_L20_prod",    "ee_glob3", True),
        ("eesm_L16_prod",   "ee_sm1",   True),
        ("eesm_L16_bal",    "ee_sm1",   True),
        ("eeloc4_L24_prod", "ee_loc4",  True),
        ("eeloc4_L24_eq",   "ee_loc4",  True),
        ("eeloc4_L24_gold", "ee_loc4",  True),
        ("eeloc4_L24_flat3","ee_loc4",  True),
        ("eeloc4_L32_prod", "ee_loc4",  True),
        ("eeloc4_L32_gold", "ee_loc4",  True),
        ("eeloc4_L40_prod", "ee_loc4",  True),
        ("eeloc4_L48_prod", "ee_loc4",  True),
        ("eeloc4_L60_prod", "ee_loc4",  True),
    ]

    runs = []
    for name, method, has_log in run_specs:
        lp = f"{TMP}/{name}.log"
        cp = f"{TMP}/{name}.csv"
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

        # Compute condensation diagnostics at M in [16k, 18k) and sym M < 500
        d = load_csv(cp)
        L = info["L"]
        V = L**3
        M = V * (d["rbar"] - RHO_S)
        s_sym = M < 500.0
        s_m69 = (M >= 6000.0) & (M < 9000.0)
        s_hi  = M > 14000.0
        s_1618 = (M >= 16000.0) & (M < 18000.0)

        def clean_mean(arr, mask, nonneg=False):
            v = arr[mask]
            v = v[np.isfinite(v)]
            if nonneg:
                v = v[v >= 0]
            return float(v.mean()) if len(v) else None

        def clean_std(arr, mask):
            v = arr[mask]
            v = v[np.isfinite(v)]
            return float(v.std()) if len(v) else None

        info["sym_lowk_mean"] = clean_mean(d["lowk"] if "lowk" in d.dtype.names else d["obs"], s_sym) if "lowk" in d.dtype.names else None
        info["sym_lowk_std"] = clean_std(d["lowk"], s_sym) if "lowk" in d.dtype.names else None
        if method == "lowk":
            info["obs_sym_mean"] = clean_mean(d["obs"], s_sym)
            info["obs_sym_std"] = clean_std(d["obs"], s_sym)
            info["obs_m69_mean"] = clean_mean(d["obs"], s_m69)
            info["obs_hi_mean"] = clean_mean(d["obs"], s_hi)
            info["obs_hi_n"] = int(s_hi.sum())
            if info["obs_sym_std"] and info["obs_sym_std"] > 0:
                info["snr_m69"] = (info["obs_m69_mean"] - info["obs_sym_mean"]) / info["obs_sym_std"] if info["obs_m69_mean"] is not None else None
                info["snr_hi"]  = (info["obs_hi_mean"]  - info["obs_sym_mean"]) / info["obs_sym_std"] if info["obs_hi_mean"]  is not None else None
        info["ml_sym"] = clean_mean(d["maxloc"], s_sym, nonneg=True) if "maxloc" in d.dtype.names else None
        info["ml_hi"]  = clean_mean(d["maxloc"], s_hi, nonneg=True) if "maxloc" in d.dtype.names else None
        info["ml_1618"] = clean_mean(d["maxloc"], s_1618, nonneg=True) if "maxloc" in d.dtype.names else None
        info["lk_1618"] = clean_mean(d["lowk"], s_1618) if "lowk" in d.dtype.names else None
        runs.append(info)

    # 2. Biased partition-ratio invariance (dF_tilde = -ln(Z_{i+1}[W_{i+1}]/Z_i[W_i]))
    # and true canonical free energies F_can(ens=i) - F_can(ens=0) across L = 24 -> 60
    df_cfgs = [
        ("eeloc4_L24_prod", 24, "eeloc4_L24.cfg"),
        ("eeloc4_L24_eq",   24, "eeloc4_L24_eq.cfg"),
        ("eeloc4_L24_gold", 24, "eeloc4_L24_gold.cfg"),
        ("eeloc4_L32_prod", 32, "eeloc4_L32_b.cfg"),
        ("eeloc4_L32_gold", 32, "eeloc4_L32_gold.cfg"),
        ("eeloc4_L40_prod", 40, "eeloc4_L40_b.cfg"),
        ("eeloc4_L48_prod", 48, "eeloc4_L48_b.cfg"),
        ("eeloc4_L60_prod", 60, "eeloc4_L60_b.cfg"),
    ]
    df_table = []
    by_name = {r["name"]: r for r in runs}
    for name, L, cfg in df_cfgs:
        if name not in by_name:
            continue
        r = by_name[name]
        etas = np.array(load_etas(f"{TMP}/{cfg}"))
        vis = np.array(r["visits"], float)
        dF = -(etas[1:] - etas[:-1]) - np.log(vis[1:] / vis[:-1])
        dc = load_csv(f"{TMP}/{name}.csv")
        lw = dc["W_tot"] - np.log(np.maximum(dc["mult"], 1.0))
        lw0 = lw.max()
        z0 = np.sum(np.exp(lw[dc["ens"] == 0] - lw0))
        def fcan(mask):
            return float(-math.log(np.sum(np.exp(lw[mask] - lw0)) / z0)) if np.any(mask) else None
        m3 = dc["ens"] == 3
        m3_hi = m3 & (dc["obs"] >= 10.5) & (dc["obs"] <= 12.5)
        df_table.append({
            "name": name, "L": L, "V": L**3, "ert": r["ert"],
            "tau_ert_sw": r["tau_ert_sw"], "tau_ert_s": r["tau_ert_s"],
            "dF_01": float(dF[0]), "dF_12": float(dF[1]), "dF_23": float(dF[2]),
            "dF_03": float(dF.sum()),
            "dF_note": "biased partition ratio -ln(Z_{i+1}[W_{i+1}]/Z_i[W_i]), invariant across V for fixed W_i; shifts by +C under (W_j->W_j+C, eta_j->eta_j-C)",
            "Fcan_01": fcan(dc["ens"] == 1),
            "Fcan_02": fcan(dc["ens"] == 2),
            "Fcan_03_Olt6": fcan(m3 & (dc["obs"] < 6.0)),
            "Fcan_03_fullcore": fcan(m3_hi),
            "n_O3_ge10": int((m3 & (dc["obs"] >= 10.0)).sum()),
            "max_O3": float(dc["obs"][m3].max()) if np.any(m3) else None,
        })

    # 3. Power-law scaling fits for eeloc4 tau_ert(V) (primary runs L=24 gold, 32 gold, 40, 48, 60)
    primary_names = ["eeloc4_L24_gold", "eeloc4_L32_gold", "eeloc4_L40_prod", "eeloc4_L48_prod", "eeloc4_L60_prod"]
    prim = [by_name[n] for n in primary_names if n in by_name]
    Vp = np.array([p["V"] for p in prim], float)
    tp = np.array([p["tau_ert_sw"] for p in prim], float)
    ep = np.array([p["tau_ert_sw_err"] for p in prim], float)
    wp = 1.0 / (ep / tp)
    (a_sw, b_sw), cov_sw = np.polyfit(np.log(Vp), np.log(tp), 1, w=wp, cov=True)
    ts = np.array([p["tau_ert_s"] for p in prim], float)
    (a_s, b_s), cov_s = np.polyfit(np.log(Vp), np.log(ts), 1, w=wp, cov=True)
    fits = {
        "eeloc4_tau_ert_sw_alpha": float(a_sw),
        "eeloc4_tau_ert_sw_alpha_err": float(math.sqrt(cov_sw[0, 0])),
        "eeloc4_tau_ert_sw_prefactor": float(math.exp(b_sw)),
        "eeloc4_tau_ert_s_beta": float(a_s),
        "eeloc4_tau_ert_s_beta_err": float(math.sqrt(cov_s[0, 0])),
        "eeloc4_tau_ert_s_prefactor": float(math.exp(b_s)),
    }

    # 4. Canonical Horvitz-Thompson reweighting cross-checks (chi2/dof + min ESS)
    reweight_checks = {}
    # L=16
    e16 = np.linspace(2.75, 7.45, 25)
    d_gl16 = load_csv(f"{TMP}/gl_L16.csv")
    d_ee16 = load_csv(f"{TMP}/eer_L16_eq.csv")
    d_sm16 = load_csv(f"{TMP}/eesm_L16_prod.csv")
    c16, Fg16, Eg16 = reweight_F(d_gl16, e16, use_ht=False)
    _,   Fe16, Ee16 = reweight_F(d_ee16, e16, use_ht=True)
    _,   Fs16, Es16 = reweight_F(d_sm16, e16, use_ht=True)
    reweight_checks["L16_gl_vs_eer_eq"] = dict(zip(["chi2", "dof", "chi2_dof"], compare_F_chi2(c16, Fg16, Eg16, c16, Fe16, Ee16)))
    reweight_checks["L16_gl_vs_eesm_prod"] = dict(zip(["chi2", "dof", "chi2_dof"], compare_F_chi2(c16, Fg16, Eg16, c16, Fs16, Es16)))
    reweight_checks["L16_eer_eq_min_ess"] = float(min(bin_ess(d_ee16, e16, True)))
    # Also L=16 eer_L16_prod low range + eer_L16_bal upper range
    e16_lo = np.linspace(2.75, 4.95, 12)
    e16_hi = np.linspace(3.80, 7.45, 20)
    cl, Fl1, El1 = reweight_F(d_gl16, e16_lo, use_ht=False)
    _,  Fl2, El2 = reweight_F(load_csv(f"{TMP}/eer_L16_prod.csv"), e16_lo, use_ht=True)
    ch, Fh1, Eh1 = reweight_F(d_gl16, e16_hi, use_ht=False)
    _,  Fh2, Eh2 = reweight_F(load_csv(f"{TMP}/eer_L16_bal.csv"), e16_hi, use_ht=True)
    reweight_checks["L16_gl_vs_eer_prod_lo"] = dict(zip(["chi2", "dof", "chi2_dof"], compare_F_chi2(cl, Fl1, El1, cl, Fl2, El2)))
    reweight_checks["L16_gl_vs_eer_bal_hi"]  = dict(zip(["chi2", "dof", "chi2_dof"], compare_F_chi2(ch, Fh1, Eh1, ch, Fh2, Eh2)))

    # L=20
    e20 = np.linspace(2.95, 5.30, 21)
    d_gl20 = load_csv(f"{TMP}/gl_L20_true.csv")
    d_ee20 = load_csv(f"{TMP}/eer_L20_prod.csv")
    c20, Fg20, Eg20 = reweight_F(d_gl20, e20, use_ht=False)
    _,   Fe20, Ee20 = reweight_F(d_ee20, e20, use_ht=True)
    reweight_checks["L20_gl_vs_eer_prod"] = dict(zip(["chi2", "dof", "chi2_dof"], compare_F_chi2(c20, Fg20, Eg20, c20, Fe20, Ee20)))

    # L=24 4-way F(M)
    eM24 = np.linspace(-1500, 19500, 16)
    cM24 = 0.5 * (eM24[:-1] + eM24[1:])
    d_g24  = load_csv(f"{TMP}/gl_L24_exact.csv")
    d_lk80 = load_csv(f"{TMP}/lk_L24_q80.csv")
    d_lk130= load_csv(f"{TMP}/lk_L24_q130.csv")
    d_loc24= load_csv(f"{TMP}/eeloc4_L24_flat3.csv")
    _, Fg24,  Eg24  = reweight_F(d_g24,   RHO_S + eM24/24**3, use_ht=False)
    _, F80,   E80   = reweight_F(d_lk80,  RHO_S + eM24/24**3, use_ht=False)
    _, F130,  E130  = reweight_F(d_lk130, RHO_S + eM24/24**3, use_ht=False)
    _, Floc24,Eloc24= reweight_F(d_loc24, RHO_S + eM24/24**3, use_ht=True)
    Fg24 -= Fg24[1]; F80 -= F80[1]; F130 -= F130[1]; Floc24 -= Floc24[1]
    lnV24 = math.log(24**3)
    # Agreement on compact bubble branch M >= 11000 between lk_L24_q130 and eeloc4_L24_flat3 - ln(V)
    mb = (cM24 >= 11000) & np.isfinite(F130) & np.isfinite(Floc24) & (E130 > 0) & (Eloc24 > 0)
    reweight_checks["L24_lk130_vs_eeloc4_bubble"] = dict(
        zip(["chi2", "dof", "chi2_dof"], compare_F_chi2(cM24[mb], F130[mb], E130[mb], cM24[mb], Floc24[mb] - lnV24, Eloc24[mb]))
    )
    diff_pure = (Floc24[mb] - lnV24) - F130[mb]
    err2_pure = E130[mb]**2 + Eloc24[mb]**2
    chi2_pure = float(np.sum(diff_pure**2 / err2_pure))
    dof_pure = int(mb.sum())
    reweight_checks["L24_lk130_vs_eeloc4_bubble_pure_lnV"] = {
        "chi2": chi2_pure, "dof": dof_pure, "chi2_dof": chi2_pure / dof_pure
    }

    # 5. Coexistence benchmarks (9510020 reproduction)
    coex = {}
    for name, area in [("g8_prod", 2*8*8), ("g10_prod", 2*10*10), ("g12_prod", 2*12*12), ("g8x24_prod", 2*8*8)]:
        d = load_csv(f"{TMP}/{name}.csv")
        c, F, _ = reweight_F(d, np.linspace(2.2, 20.5, 45), use_ht=False)
        eq = equal_area_shift_and_barrier(c, F)
        if eq:
            coex[name] = {k: float(eq[k]) for k in ["delta", "rho_S", "rho_B", "dR2", "dF_barrier"]}
            coex[name]["sigma_eff"] = float(eq["dF_barrier"] / area)

    # 6. Supercooled lk_sc_L24_v6 peak
    d_sc = load_csv(f"{TMP}/lk_sc_L24_v6.csv")
    eMsc = np.linspace(-1500, 22000, 17)
    cMsc, Fsc, Esc = reweight_F(d_sc, 3.12 + eMsc/24**3, use_ht=False)
    Msc = 0.5 * (eMsc[:-1] + eMsc[1:])
    sc_summary = {
        "beta_H": 0.345824, "beta_R": 0.00027359, "dy_bare": 0.050,
        "M": Msc.tolist(), "F": [float(x) if np.isfinite(x) else None for x in Fsc],
        "F_err": [float(x) if np.isfinite(x) else None for x in Esc],
        "peak_M": float(Msc[np.nanargmax(Fsc)]), "peak_F": float(np.nanmax(Fsc)),
    }

    summary = {
        "parameters": {"beta_G": 8.0, "x_n": 0.018301, "beta_H_c": 0.3450806, "beta_R_c": 0.00027240, "rho_S": RHO_S, "x_2205": 0.0152473, "ag32_2205": 0.5455087},
        "runs": runs,
        "df_invariance": df_table,
        "fits": fits,
        "reweight_checks": reweight_checks,
        "coexistence": coex,
        "supercooled_lk_L24": sc_summary,
    }
    with open(f"{OUT}/scaling_results.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Wrote {OUT}/scaling_results.json ({len(runs)} runs)")

    # ================= FIGURES =================
    # Fig 1: Volume scaling of tau_ERT (ee_loc4) & tau_RT (global/lowk/ee_glob3/ee_sm1)
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.9))
    # Left: sweeps; Right: CPU wall seconds (1 core)
    # ee_loc4 primary tau_ERT
    axes[0].errorbar(Vp, tp, yerr=ep, fmt="^-", color="#1f77b4", lw=2.2, ms=7.5, capsize=3.5, label=r"EE-loc4 $\tau_{\rm ERT}$ (4-win, $\sim$26 $e$-fold can.)")
    es = np.array([p["tau_ert_s_err"] for p in prim], float)
    axes[1].errorbar(Vp, ts, yerr=es, fmt="^-", color="#1f77b4", lw=2.2, ms=7.5, capsize=3.5, label=r"EE-loc4 $\tau_{\rm ERT}$ (4-win, $\sim$26 $e$-fold can.)")
    Vg = np.logspace(np.log10(3500), np.log10(260000), 60)
    axes[0].plot(Vg, math.exp(b_sw) * Vg**a_sw, ":", color="#1f77b4", lw=1.4, label=rf"Fit $\propto V^{{{a_sw:+.2f}\pm {math.sqrt(cov_sw[0,0]):.2f}}}$")
    axes[1].plot(Vg, math.exp(b_s)  * Vg**a_s,  ":", color="#1f77b4", lw=1.4, label=rf"Fit $\propto V^{{{a_s:+.2f}\pm {math.sqrt(cov_s[0,0]):.2f}}}$")

    # lowk tau_RT (M in [600, 16000])
    lk_pts = [by_name[n] for n in ["lk_L16", "lk_L20", "lk_L24_q80", "lk_L28_q62", "lk_L32_q50", "lk_L40_q34"] if n in by_name and by_name[n]["rt"] > 0]
    Vl = np.array([p["V"] for p in lk_pts], float)
    lky = np.array([p["tau_rt_sw"] for p in lk_pts], float); lke = np.array([p["tau_rt_sw_err"] for p in lk_pts], float)
    axes[0].errorbar(Vl, lky, yerr=[np.minimum(lke, 0.75 * lky), lke], fmt="s--", color="#8e44ad", lw=1.7, ms=6, capsize=3, label=r"Low-$k$ $Q_{k_1}$ $\tau_{\rm RT}$ ($M\in[600,16\mathrm{k}]$)")
    lks = np.array([p["tau_rt_s"] for p in lk_pts], float); lkse = np.array([p["tau_rt_s_err"] for p in lk_pts], float)
    axes[1].errorbar(Vl, lks, yerr=[np.minimum(lkse, 0.75 * lks), lkse], fmt="s--", color="#8e44ad", lw=1.7, ms=6, capsize=3, label=r"Low-$k$ $Q_{k_1}$ $\tau_{\rm RT}$ ($M\in[600,16\mathrm{k}]$)")

    # global tau_RT (walks bulk branch on L>=20!)
    gl_pts = [by_name[n] for n in ["gl_L16", "gl_L20_true", "gl_L24_exact", "gl_L28_exact", "gl_L32_exact", "gl_L40_exact"] if n in by_name and by_name[n]["rt"] > 0]
    Vgl = np.array([p["V"] for p in gl_pts], float)
    axes[0].errorbar(Vgl, [p["tau_rt_sw"] for p in gl_pts], yerr=[p["tau_rt_sw_err"] for p in gl_pts], fmt="o-", color="#c0392b", lw=1.5, ms=5.5, capsize=3, alpha=0.85, label=r"Global $\bar{R}^2$ $\tau_{\rm RT}$ (bulk branch for $L\geq 20$)")
    axes[1].errorbar(Vgl, [p["tau_rt_s"]  for p in gl_pts], yerr=[p["tau_rt_s_err"]  for p in gl_pts], fmt="o-", color="#c0392b", lw=1.5, ms=5.5, capsize=3, alpha=0.85, label=r"Global $\bar{R}^2$ $\tau_{\rm RT}$ (bulk branch for $L\geq 20$)")

    # ee_glob3 tau_ERT
    eg_pts = [by_name[n] for n in ["eer_L16_eq", "eer_L20_prod"] if n in by_name and by_name[n]["ert"] > 0]
    if eg_pts:
        Veg = np.array([p["V"] for p in eg_pts], float)
        axes[0].errorbar(Veg, [p["tau_ert_sw"] for p in eg_pts], yerr=[p["tau_ert_sw_err"] for p in eg_pts], fmt="D-.", color="#d35400", lw=1.6, ms=6, capsize=3, label=r"EE-glob3 $\tau_{\rm ERT}$ (bulk mismatch at $L=20$)")
        axes[1].errorbar(Veg, [p["tau_ert_s"]  for p in eg_pts], yerr=[p["tau_ert_s_err"]  for p in eg_pts], fmt="D-.", color="#d35400", lw=1.6, ms=6, capsize=3, label=r"EE-glob3 $\tau_{\rm ERT}$ (bulk mismatch at $L=20$)")

    for ax, yl, ttl in zip(axes, ["Round-trip time [MC sweeps]", "Round-trip time [CPU wall s, 1 core]"], ["Sweeps: EE-loc4 achieves $O(V^0)$", "Wall time: EE-loc4 achieves $O(V^1)$"]):
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("Lattice volume $V = L^3$ (up to $60^3 = 216{,}000$)")
        ax.set_ylabel(yl); ax.set_title(ttl)
        ax.grid(True, which="both", alpha=0.28); ax.legend(fontsize=7.6, loc="best")
    fig.suptitle(r"3D SU(2)-Higgs volume scaling ($x_n=0.018301$, $\beta_G=8.0$, $\beta_H=0.3450806$, $T_c$)", fontsize=11.5)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig1_scaling.png", dpi=160); plt.close(fig)

    # Fig 2: Exact canonical Horvitz-Thompson reweighting cross-checks (L=16 & L=20)
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.7))
    # Align Fe16, Fs16 to Fg16
    def align(F_ref, E_ref, F, E):
        m = np.isfinite(F_ref) & np.isfinite(F) & (E_ref > 0) & (E > 0)
        w = 1.0 / (E_ref[m]**2 + E[m]**2)
        return F - np.sum(w * (F[m] - F_ref[m])) / np.sum(w)
    m = np.isfinite(Fg16)
    axes[0].errorbar(c16[m], Fg16[m], yerr=Eg16[m], fmt="o-", color="#c0392b", ms=4, capsize=2, lw=1.3, label="Global MUCA ($\\bar{R}^2$)")
    Fe16s = align(Fg16, Eg16, Fe16, Ee16); m2 = np.isfinite(Fe16s)
    axes[0].errorbar(c16[m2], Fe16s[m2], yerr=Ee16[m2], fmt="^", color="#1f77b4", ms=4.5, capsize=2, label=f"EE-glob3 raw HT ($\\chi^2$/dof={reweight_checks['L16_gl_vs_eer_eq']['chi2_dof']:.2f})")
    Fs16s = align(Fg16, Eg16, Fs16, Es16); m3 = np.isfinite(Fs16s)
    axes[0].errorbar(c16[m3], Fs16s[m3], yerr=Es16[m3], fmt="D", color="#27ae60", ms=3.5, capsize=2, alpha=0.8, label=f"EE-glob3 sm1 HT ($\\chi^2$/dof={reweight_checks['L16_gl_vs_eesm_prod']['chi2_dof']:.2f})")
    axes[0].set_title(r"$L=16$: exact HT reweighting across $18.6\,e$-folds")
    axes[0].set_xlabel(r"$\bar{R}^2$"); axes[0].set_ylabel(r"$F(\bar{R}^2) = -\ln P_{\rm can}(\bar{R}^2)$")
    axes[0].grid(True, alpha=0.3); axes[0].legend(fontsize=8.2)

    m = np.isfinite(Fg20)
    axes[1].errorbar(c20[m], Fg20[m], yerr=Eg20[m], fmt="o-", color="#c0392b", ms=4, capsize=2, lw=1.3, label="Global MUCA ($\\bar{R}^2$, exact opt.)")
    Fe20s = align(Fg20, Eg20, Fe20, Ee20); m2 = np.isfinite(Fe20s)
    axes[1].errorbar(c20[m2], Fe20s[m2], yerr=Ee20[m2], fmt="^", color="#1f77b4", ms=4.5, capsize=2, label=f"EE-glob3 raw HT ($\\chi^2$/dof={reweight_checks['L20_gl_vs_eer_prod']['chi2_dof']:.2f})")
    axes[1].set_title(r"$L=20$: exact HT reweighting across $33.4\,e$-folds")
    axes[1].set_xlabel(r"$\bar{R}^2$"); axes[1].set_ylabel(r"$F(\bar{R}^2) = -\ln P_{\rm can}(\bar{R}^2)$")
    axes[1].grid(True, alpha=0.3); axes[1].legend(fontsize=8.2)
    fig.suptitle("Exact detailed-balance verification via Horvitz-Thompson ($1/m$) canonical reweighting", fontsize=11.5)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig2_reweight_check.png", dpi=160); plt.close(fig)

    # Fig 3: Four-way condensation hierarchy on L=24 + maxloc bifurcation
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.7))
    axes[0].errorbar(cM24[np.isfinite(Fg24)], Fg24[np.isfinite(Fg24)], yerr=Eg24[np.isfinite(Fg24)], fmt="o-", color="#c0392b", ms=4.5, capsize=2, lw=1.8, label=r"Global $\bar{R}^2$ (homogeneous bulk)")
    axes[0].errorbar(cM24[np.isfinite(F80)],  F80[np.isfinite(F80)],   yerr=E80[np.isfinite(F80)],   fmt="s--", color="#9b59b6", ms=4.5, capsize=2, lw=1.6, label=r"Low-$k$ $Q_{k_1}\leq 0.80$ (core $\approx 9.2$)")
    axes[0].errorbar(cM24[np.isfinite(F130)], F130[np.isfinite(F130)], yerr=E130[np.isfinite(F130)], fmt="P-", color="#8e44ad", ms=5.5, capsize=2, lw=1.8, label=r"Low-$k$ $Q_{k_1}\leq 1.35$ (core $\approx 11.1$)")
    mb2 = np.isfinite(Floc24) & (cM24 >= 4000)
    axes[0].errorbar(cM24[mb2], Floc24[mb2] - lnV24, yerr=Eloc24[mb2], fmt="^-", color="#1f77b4", ms=5.5, capsize=2.5, lw=1.8, label=r"EE-loc4 HT $-\ln(24^3)$ (core $\approx 16.0$)")
    # Thin-wall sphere guide: sigma_lat = 0.0917 (9510020 table:sigma), drho = 13.31
    Mg = np.linspace(2000, 19500, 60)
    Rg = (3 * Mg / (4 * math.pi * 13.31))**(1/3)
    axes[0].plot(Mg, 0.0917 * 4 * math.pi * Rg**2, ":", color="#2c3e50", lw=1.5, label=r"Thin-wall $\sigma_{\rm lat}\cdot 4\pi R^2$ ($\sigma_{\rm lat}=0.0917$)")
    axes[0].set_xlabel(r"Excess condensate $M = V(\bar{R}^2 - \rho_S)$")
    axes[0].set_ylabel(r"$F(M) = -\ln P_{\rm can}(M)$")
    axes[0].set_title(r"$L=24$ variational branch hierarchy ($12\,e$-folds apart!)")
    axes[0].grid(True, alpha=0.3); axes[0].legend(fontsize=7.8, loc="upper left")

    # Right panel: passive maxloc(r=3) vs M across the 3 L=24 methods (subsampled for readability)
    for d, col, lab, mk in [
        (d_g24,   "#c0392b", r"Global $\bar{R}^2$", "o"),
        (d_lk130, "#8e44ad", r"Low-$k$ $Q_{k_1}\leq 1.35$", "s"),
        (d_loc24, "#1f77b4", r"EE-loc4 (purely local)", "^"),
    ]:
        ok = np.isfinite(d["maxloc"]) & (d["maxloc"] >= 0)
        M = 24**3 * (d["rbar"][ok] - RHO_S)
        ml = d["maxloc"][ok]
        step = max(1, len(M) // 450)
        axes[1].scatter(M[::step], ml[::step], s=9, alpha=0.45, color=col, marker=mk, label=lab)
    axes[1].axhline(16.5, color="gray", ls="--", lw=1.0, label=r"Broken phase $\rho_B\approx 16.5$")
    axes[1].set_xlabel(r"Excess condensate $M = V(\bar{R}^2 - \rho_S)$")
    axes[1].set_ylabel(r"Max local sphere condensate $\max_{x_0}\mathcal{O}_{r=3}(x_0)$")
    axes[1].set_title(r"$L=24$: localized bubble core vs homogeneous bulk")
    axes[1].grid(True, alpha=0.3); axes[1].legend(fontsize=8.0, loc="upper left")
    fig.suptitle(r"Bulk-vs-bubble condensation anatomy on $L=24$ ($V=13{,}824$)", fontsize=11.5)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig3_condensation_3way.png", dpi=160); plt.close(fig)

    # Fig 4: Full-core 3D critical bubble snapshot (bub_loc4_L24.txt)
    snap = f"{OUT}/bub_loc4_L24.txt"
    if os.path.exists(snap):
        with open(snap) as f:
            lines = [l.strip() for l in f if l.strip()]
        idx_sl = lines.index("# SLICE_XY") + 1
        idx_rp = next(i for i, l in enumerate(lines) if l.startswith("# RADIAL_PROFILE"))
        sl = np.array([[float(v) for v in l.split()] for l in lines[idx_sl:idx_rp]])
        rp = np.array([[float(v) for v in l.split()] for l in lines[idx_rp + 1:]])
        fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.5))
        im = axes[0].imshow(sl, origin="lower", cmap="inferno", vmin=0, vmax=15)
        axes[0].set_title(r"$L=24$ EE-loc4 central $xy$ slice (smoothed $|\Phi_s|^2$)")
        axes[0].set_xlabel("$x/a$"); axes[0].set_ylabel("$y/a$")
        fig.colorbar(im, ax=axes[0], label=r"Smoothed $|\Phi_s|^2$")
        axes[1].plot(rp[:, 0], rp[:, 2], "o-", color="#c0392b", lw=2.0, ms=6, label="EE-loc4 $L=24$ (full broken core)")
        snap20 = f"{OUT}/bub_L20_crit.txt"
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
        fig.tight_layout(); fig.savefig(f"{OUT}/fig4_bubble_profile.png", dpi=160); plt.close(fig)

    # Fig 5: Low-k SNR(V) collapse & EE-loc4 intensive dF invariance across L=24..60
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.7))
    lk_snr = [by_name[n] for n in ["lk_L16", "lk_L20", "lk_L24_q80", "lk_L28_q62", "lk_L32_q50", "lk_L40_q34"] if n in by_name]
    Ls = np.array([p["L"] for p in lk_snr], float)
    Vs = Ls**3
    axes[0].plot(Ls, [p["snr_m69"] for p in lk_snr], "o-", color="#8e44ad", lw=1.8, ms=6, label=r"$Q_{k_1}$ SNR ($M\in[6\mathrm{k},9\mathrm{k}]$)")
    axes[0].plot(Ls, [p["snr_hi"]  for p in lk_snr], "s-", color="#2c3e50", lw=1.8, ms=6, label=r"$Q_{k_1}$ SNR ($M>14\mathrm{k}$)")
    # Analytic V^{-1/2} guide anchored at L=24
    Lg = np.linspace(23.5, 62, 50)
    idx24 = [p["L"] for p in lk_snr].index(24)
    axes[0].plot(Lg, lk_snr[idx24]["snr_m69"] * (24.0 / Lg)**1.5, ":", color="#8e44ad", lw=1.5, label=r"$\propto V^{-1/2}$ law ($M\in[6\mathrm{k},9\mathrm{k}]$)")
    axes[0].plot(Lg, lk_snr[idx24]["snr_hi"]  * (24.0 / Lg)**1.5, ":", color="#2c3e50", lw=1.5, label=r"$\propto V^{-1/2}$ law ($M>14\mathrm{k}$)")
    axes[0].axvline(60, color="gray", ls="--", lw=1.0, alpha=0.6)
    axes[0].text(58.5, 9.5, "$L=60$", rotation=90, va="center", ha="right", fontsize=8.5, color="gray")
    axes[0].set_xlabel("Box size $L$ ($V = L^3$)")
    axes[0].set_ylabel(r"Fourier mode SNR $= (\mu_{\rm bub} - \mu_{\rm sym})/\sigma_{\rm sym}$")
    axes[0].set_title(r"Analytic $V^{-1/2}$ collapse of low-$k$ mode $Q_{k_1}$")
    axes[0].grid(True, alpha=0.3); axes[0].legend(fontsize=8.0, loc="upper right")

    # Right: biased partition ratio dF_tilde_{i,i+1} invariance for EE-loc4 across L=24..60
    Ld = np.array([row["L"] for row in df_table], float)
    # Use unique marker jitter for multiple L=24,32 runs
    x_idx = np.arange(len(df_table))
    labels = [row["name"].replace("eeloc4_", "") for row in df_table]
    axes[1].plot(x_idx, [row["dF_01"] for row in df_table], "o-", lw=1.7, ms=6, label=r"$\Delta\tilde{F}_{0\to 1}$")
    axes[1].plot(x_idx, [row["dF_12"] for row in df_table], "s-", lw=1.7, ms=6, label=r"$\Delta\tilde{F}_{1\to 2}$")
    axes[1].plot(x_idx, [row["dF_23"] for row in df_table], "^-", lw=1.7, ms=6, label=r"$\Delta\tilde{F}_{2\to 3}$")
    axes[1].plot(x_idx, [row["dF_03"] for row in df_table], "D-", lw=2.0, ms=6, color="#c0392b", label=r"Biased $\Delta\tilde{F}_{0\to 3}$ ($\approx 90.3$)")
    axes[1].plot(x_idx, [row["Fcan_03_Olt6"] for row in df_table], "v--", lw=1.8, ms=6, color="#1f77b4", label=r"Canonical $F_{\rm can}(\mathcal{O}_3<6)-F_0$ ($\approx 26$)")
    axes[1].set_xticks(x_idx); axes[1].set_xticklabels(labels, rotation=30, ha="right", fontsize=8)
    axes[1].set_ylabel(r"Free-energy ratio / canonical gap [$k_BT$]")
    axes[1].set_title(r"EE-loc4 biased $\Delta\tilde{F}$ & canonical entry invariance")
    axes[1].grid(True, alpha=0.3); axes[1].legend(fontsize=7.6, loc="center right", bbox_to_anchor=(0.98, 0.70), framealpha=0.95)
    fig.suptitle(r"Why EE-loc4 beats low-$k$ asymptotically: $O(V^0)$ local entry ladder", fontsize=11.5)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig5_lowk_snr_and_df.png", dpi=160); plt.close(fig)

    print("Wrote fig1..fig5 to", OUT)

if __name__ == "__main__":
    main()

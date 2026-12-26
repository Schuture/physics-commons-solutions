#!/usr/bin/env python3
"""
generate_all.py — Complete post-processing, statistical testing, and publication-grade
figures for PC-007487 (Latent-heat feedback on vortex- and strain-mediated cloud-droplet collisions).
Runs strictly on 1 core (OMP_NUM_THREADS=1).
"""
import os, json, math
import numpy as np
import pandas as pd
from scipy import stats as sps
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RUNS = "work/PC-007487/runs"
SUB = "submission/PC-007487"
OUT = os.path.join(SUB, "outputs")
FIG = os.path.join(SUB, "figures")
os.makedirs(OUT, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 11, "axes.titlesize": 11,
    "legend.fontsize": 8.5, "xtick.labelsize": 9.5, "ytick.labelsize": 9.5,
    "lines.linewidth": 1.8, "savefig.dpi": 160, "figure.facecolor": "white",
})

EV_COLS = ["t_tau", "dv_n", "dv_0", "cos_th", "Q", "Q0", "R2", "S2", "Qvort", "t_strain", "r_coll"]

def read_coll(prefix):
    p = f"{prefix}_coll.txt"
    if not os.path.exists(p): return None
    meta, hdv, hcos, hq, bt = {}, [], [], [], []
    with open(p) as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"): continue
            ps = s.split()
            if ps[0] == "HDV": hdv.append([float(x) for x in ps[1:]])
            elif ps[0] == "HCOS": hcos.append([float(x) for x in ps[1:]])
            elif ps[0] == "HQ": hq.append([float(x) for x in ps[1:]])
            elif ps[0] == "BT": bt.append([float(x) for x in ps[1:]])
            else: meta[ps[0]] = float(ps[1])
    return {
        "meta": meta,
        "hdv": np.array(hdv) if hdv else np.zeros((0, 4)),
        "hcos": np.array(hcos) if hcos else np.zeros((0, 3)),
        "hq": np.array(hq) if hq else np.zeros((0, 2)),
        "bt": np.array(bt) if bt else np.zeros((0, 10)),
    }

def read_ts(prefix):
    p = f"{prefix}_ts.csv"
    return pd.read_csv(p) if os.path.exists(p) else None

def read_ev(prefix, ts=None):
    p = f"{prefix}_events.txt"
    if not os.path.exists(p): return None
    try:
        arr = np.loadtxt(p)
    except Exception:
        return None
    if arr.size == 0: return None
    if arr.ndim == 1: arr = arr[None, :]
    ev = pd.DataFrame(arr, columns=EV_COLS)
    if ts is not None and len(ts) > 1:
        ev["tau_ratio"] = np.interp(ev["t_tau"], ts["t_tau"], ts["tau_eta"] / ts["tau_eta"].iloc[0])
        ev["St_eff"] = np.interp(ev["t_tau"], ts["t_tau"], ts["St_mean"])
        ev["ts_inst"] = np.where(ev["t_strain"] >= 0, ev["t_strain"] / np.maximum(ev["tau_ratio"], 1e-6), -1.0)
    return ev

def read_spec(prefix, target_step=None):
    p = f"{prefix}_spec.txt"
    if not os.path.exists(p): return None
    blocks, cur = [], None
    for line in open(p):
        if line.startswith("#"):
            hdr = {}
            for tok in line[1:].split():
                if "=" in tok:
                    k, v = tok.split("="); hdr[k] = float(v)
            cur = {"hdr": hdr, "rows": []}; blocks.append(cur)
        elif line.strip() and cur is not None:
            cur["rows"].append([float(x) for x in line.split()])
    if not blocks: return None
    if target_step is None:
        blk = blocks[len(blocks)//2]
    else:
        blk = min(blocks, key=lambda b: abs(b["hdr"].get("step", 0) - target_step))
    return blk["hdr"], np.array(blk["rows"])

def boot_se(x, n_boot=400, seed=7):
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n == 0: return np.nan, np.nan
    if n < 3: return float(x.mean()), np.nan
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    return float(x.mean()), float(x[idx].mean(axis=1).std(ddof=1))

def compute_k_over_st(ts, n_tot, t_lo=0.0, t_hi=None):
    """Integrate expected ST collisions over [t_lo, t_hi] if coll.txt doesn't split windows."""
    return np.nan

def analyze_run(prefix, label=None, t_lo=0.0, t_hi=1e9, qth=0.3):
    c = read_coll(prefix)
    ts = read_ts(prefix)
    if c is None or ts is None: return None
    m = c["meta"]
    ev = read_ev(prefix, ts)
    sub_ts = ts[(ts["t_tau"] >= t_lo) & (ts["t_tau"] <= t_hi)]
    if len(sub_ts) == 0: sub_ts = ts
    row = {
        "label": label or os.path.basename(prefix),
        "prefix": prefix,
        "t_lo": t_lo,
        "t_hi": min(t_hi, float(ts["t_tau"].iloc[-1])),
        "t_end_full": float(m.get("t_used_tau", ts["t_tau"].iloc[-1])),
        "n_tot_full": float(m.get("n_tot", np.nan)),
        "rate_over_ST_full": float(m.get("rate_over_ST", np.nan)),
        "E_0": float(ts["E"].iloc[0]),
        "E_end": float(sub_ts["E"].iloc[-1]),
        "eps_0": float(ts["eps"].iloc[0]),
        "eps_end": float(sub_ts["eps"].iloc[-1]),
        "eps_mean": float(sub_ts["eps"].mean()),
        "Re_lam_0": float(ts["Re_lam"].iloc[0]),
        "Re_lam_end": float(sub_ts["Re_lam"].iloc[-1]),
        "kmax_eta_min": float(sub_ts["kmax_eta"].min()),
        "th_rms_max": float(sub_ts["th_rms"].max()),
        "Pi_B_over_eps_max": float((sub_ts["Pi_B"] / np.maximum(sub_ts["eps"], 1e-30)).max()),
        "Pi_B_over_eps_mean": float((sub_ts["Pi_B"] / np.maximum(sub_ts["eps"], 1e-30)).mean()),
        "baro_over_stretch_max": float((sub_ts["baro_prod"] / np.maximum(sub_ts["stretching"], 1e-30)).max()),
        "th_Q_corr_min": float(sub_ts["th_Q_corr"].min()),
        "th_pos_peak": float(ts.loc[ts["th_rms"].idxmax(), "th_pos"]),
        "th_neg_peak": float(ts.loc[ts["th_rms"].idxmax(), "th_neg"]),
        "s_mean_end": float(sub_ts["s_mean"].iloc[-1]),
        "r_mean_end": float(sub_ts["r_mean"].iloc[-1]),
        "St_mean_avg": float(sub_ts["St_mean"].mean()),
        "enthalpy_drift": float((ts["th_mean"] + ts["qv_mean"]).max() - (ts["th_mean"] + ts["qv_mean"]).min()),
        "n_spos_ratio_mean": float(sub_ts["n_spos_ratio"].mean()),
        "n_sneg_ratio_mean": float(sub_ts["n_sneg_ratio"].mean()),
        "f_vol_spos_mean": float(sub_ts["f_vol_spos"].mean()),
        "f_vol_sneg_mean": float(sub_ts["f_vol_sneg"].mean()),
    }
    if ev is not None:
        sub = ev[(ev["t_tau"] >= t_lo) & (ev["t_tau"] <= t_hi)]
        n = len(sub)
        pos = sub[sub["Q"] > 0]; neg = sub[sub["Q"] < 0]
        sp = sub[sub["Q"] > qth]; sn = sub[sub["Q"] < -qth]
        row["n_coll"] = n
        row["n_pos"] = len(pos); row["n_neg"] = len(neg)
        row["n_spos"] = len(sp); row["n_sneg"] = len(sn)
        row["frac_pos"] = len(pos)/n if n else np.nan
        row["frac_neg"] = len(neg)/n if n else np.nan
        row["frac_spos"] = len(sp)/n if n else np.nan
        row["frac_sneg"] = len(sn)/n if n else np.nan
        row["frac_spos_se"] = math.sqrt((len(sp)/n)*(1-len(sp)/n)/n) if n else np.nan
        row["frac_sneg_se"] = math.sqrt((len(sn)/n)*(1-len(sn)/n)/n) if n else np.nan
        row["Q_mean"], row["Q_se"] = boot_se(sub["Q"].values)
        row["dv_tot"], row["dv_tot_se"] = boot_se(sub["dv_n"].values)
        row["dv0_tot"], row["dv0_tot_se"] = boot_se(sub["dv_0"].values)
        row["dv_pos"], row["dv_pos_se"] = boot_se(pos["dv_n"].values)
        row["dv_neg"], row["dv_neg_se"] = boot_se(neg["dv_n"].values)
        row["dv_spos"], row["dv_spos_se"] = boot_se(sp["dv_n"].values)
        row["dv_sneg"], row["dv_sneg_se"] = boot_se(sn["dv_n"].values)
        row["dv0_spos"], row["dv0_spos_se"] = boot_se(sp["dv_0"].values)
        row["dv0_sneg"], row["dv0_sneg_se"] = boot_se(sn["dv_0"].values)
        row["cos_spos"] = float(sp["cos_th"].mean()) if len(sp) else np.nan
        row["cos_sneg"] = float(sn["cos_th"].mean()) if len(sn) else np.nan
        row["ej3_tau0_sneg"] = float(((sn["t_strain"] >= 0) & (sn["t_strain"] <= 3.0)).mean()) if len(sn) else np.nan
        row["ej3_inst_sneg"] = float(((sn["ts_inst"] >= 0) & (sn["ts_inst"] <= 3.0)).mean()) if len(sn) else np.nan
        row["ej1_inst_sneg"] = float(((sn["ts_inst"] >= 0) & (sn["ts_inst"] <= 1.0)).mean()) if len(sn) else np.nan
        row["fast2_sneg"] = float((sn["dv_n"] > 2.0).mean()) if len(sn) else np.nan
        row["fast2_tot"] = float((sub["dv_n"] > 2.0).mean()) if n else np.nan
        row["r_coll_mean"] = float(sub["r_coll"].mean()) if n else np.nan
        row["St_eff_ev_mean"] = float(sub["St_eff"].mean()) if n else np.nan
    else:
        row["n_coll"] = int(m.get("n_tot", 0))
        row["frac_pos"] = m.get("frac_pos", np.nan); row["frac_neg"] = m.get("frac_neg", np.nan)
        row["frac_spos"] = m.get("frac_spos", np.nan); row["frac_sneg"] = m.get("frac_sneg", np.nan)
        row["Q_mean"] = m.get("Q_mean", np.nan); row["dv_tot"] = m.get("dv_tot_mean", np.nan)
        row["dv0_tot"] = m.get("dv0_tot_mean", np.nan); row["dv_spos"] = m.get("dv_spos_mean", np.nan)
        row["dv_sneg"] = m.get("dv_sneg_mean", np.nan); row["cos_spos"] = m.get("cos_spos_mean", np.nan)
        row["cos_sneg"] = m.get("cos_sneg_mean", np.nan)
    return row

def main():
    # 1. Scan all available runs
    all_rows = []
    for grp in sorted(os.listdir(RUNS)):
        gp = os.path.join(RUNS, grp)
        if not os.path.isdir(gp) or grp == "ic": continue
        prefs = sorted(set(f[:-9] for f in os.listdir(gp) if f.endswith("_coll.txt")))
        for nm in prefs:
            r = analyze_run(os.path.join(gp, nm), f"{grp}/{nm}", 0.0, 1e9)
            if r: all_rows.append(r)
    df_all = pd.DataFrame(all_rows)
    df_all.to_csv(os.path.join(OUT, "all_runs_full.csv"), index=False)
    print(f"Saved {len(df_all)} runs to {OUT}/all_runs_full.csv")

    # 2. Matched [0, 12] window on p128_s1
    s1_dir = os.path.join(RUNS, "p128_s1")
    s1_rows = []
    if os.path.isdir(s1_dir):
        for nm in ["FIXED_R", "OFF_air", "OFF_noLH", "ON_Ri0p04", "ON_Ri0p3", "ON_Ri1", "ON_Ri3", "ON_Ri6", "ON_fixed_r_Ri3", "ON_moist_Ri3"]:
            p = os.path.join(s1_dir, nm)
            if os.path.exists(f"{p}_coll.txt"):
                r = analyze_run(p, nm, 0.0, 12.0)
                if r: s1_rows.append(r)
    df_s1 = pd.DataFrame(s1_rows)
    df_s1.to_csv(os.path.join(OUT, "s1_matched_0_12.csv"), index=False)

    # 3. 3-seed paired table for ON_Ri3 vs OFF_air (s1, s2, s3)
    seed_pairs = []
    for sname in ["p128_s1", "p128_s2", "p128_s3"]:
        pon = os.path.join(RUNS, sname, "ON_Ri3")
        poff = os.path.join(RUNS, sname, "OFF_air")
        if os.path.exists(f"{pon}_coll.txt") and os.path.exists(f"{poff}_coll.txt"):
            ron = analyze_run(pon, f"{sname}_ON", 0.0, 20.0)
            roff = analyze_run(poff, f"{sname}_OFF", 0.0, 20.0)
            seed_pairs.append({"seed": sname, "ON": ron, "OFF": roff})
    if seed_pairs:
        sp_rows = []
        metrics = ["n_tot_full", "rate_over_ST_full", "frac_pos", "frac_spos", "frac_sneg",
                   "Q_mean", "dv_tot", "dv0_tot", "dv_pos", "dv_neg", "dv_spos", "dv_sneg",
                   "cos_spos", "cos_sneg", "ej3_tau0_sneg", "ej3_inst_sneg", "ej1_inst_sneg",
                   "fast2_sneg", "E_end", "eps_end", "Pi_B_over_eps_max", "baro_over_stretch_max",
                   "th_Q_corr_min", "n_spos_ratio_mean", "n_sneg_ratio_mean", "St_eff_ev_mean"]
        for m in metrics:
            vals_on = [sp["ON"].get(m, np.nan) for sp in seed_pairs]
            vals_off = [sp["OFF"].get(m, np.nan) for sp in seed_pairs]
            pcts = [100*(a/b - 1.0) if (b and not np.isnan(a) and not np.isnan(b)) else np.nan for a, b in zip(vals_on, vals_off)]
            diffs = [a - b for a, b in zip(vals_on, vals_off)]
            sp_rows.append({
                "metric": m,
                "n_seeds": len(seed_pairs),
                "OFF_mean": np.nanmean(vals_off), "OFF_se": np.nanstd(vals_off, ddof=1)/np.sqrt(len(vals_off)) if len(vals_off)>1 else np.nan,
                "ON_mean": np.nanmean(vals_on), "ON_se": np.nanstd(vals_on, ddof=1)/np.sqrt(len(vals_on)) if len(vals_on)>1 else np.nan,
                "diff_mean": np.nanmean(diffs), "diff_se": np.nanstd(diffs, ddof=1)/np.sqrt(len(diffs)) if len(diffs)>1 else np.nan,
                "pct_mean": np.nanmean(pcts), "pct_se": np.nanstd(pcts, ddof=1)/np.sqrt(len(pcts)) if len(pcts)>1 else np.nan,
                "pct_per_seed": str([round(float(x), 2) for x in pcts]),
            })
        df_sp = pd.DataFrame(sp_rows)
        df_sp.to_csv(os.path.join(OUT, "three_seed_paired_Ri3.csv"), index=False)
        print(f"Saved 3-seed paired summary ({len(seed_pairs)} seeds)")

    # 4. Threshold sensitivity Q_th = 0.1, 0.3, 0.5 on s1 ON_Ri3 vs OFF_air
    th_rows = []
    if os.path.exists(os.path.join(s1_dir, "ON_Ri3_events.txt")):
        for qth in [0.1, 0.3, 0.5]:
            ron = analyze_run(os.path.join(s1_dir, "ON_Ri3"), "ON_Ri3", 0.0, 20.0, qth=qth)
            roff = analyze_run(os.path.join(s1_dir, "OFF_air"), "OFF_air", 0.0, 20.0, qth=qth)
            th_rows.append({
                "Q_th": qth,
                "f_sp_OFF": roff["frac_spos"], "f_sp_ON": ron["frac_spos"],
                "f_sp_pct": 100*(ron["frac_spos"]/roff["frac_spos"]-1),
                "f_sn_OFF": roff["frac_sneg"], "f_sn_ON": ron["frac_sneg"],
                "f_sn_pct": 100*(ron["frac_sneg"]/roff["frac_sneg"]-1),
                "dv_sp_OFF": roff["dv_spos"], "dv_sp_ON": ron["dv_spos"],
                "dv_sp_pct": 100*(ron["dv_spos"]/roff["dv_spos"]-1),
                "dv_sn_OFF": roff["dv_sneg"], "dv_sn_ON": ron["dv_sneg"],
                "dv_sn_pct": 100*(ron["dv_sneg"]/roff["dv_sneg"]-1),
                "ej3i_OFF": roff["ej3_inst_sneg"], "ej3i_ON": ron["ej3_inst_sneg"],
                "ej3i_pct": 100*(ron["ej3_inst_sneg"]/roff["ej3_inst_sneg"]-1),
            })
        pd.DataFrame(th_rows).to_csv(os.path.join(OUT, "q_threshold_sensitivity.csv"), index=False)

    # 5. Figures!
    make_figures(df_s1, seed_pairs)
    print("All tables and figures written to", SUB)

def make_figures(df_s1, seed_pairs):
    s1 = os.path.join(RUNS, "p128_s1")
    if not os.path.exists(os.path.join(s1, "OFF_air_ts.csv")): return

    # --- Fig 1: Flow modification & vortex-evacuation thermal structure ---
    fig, ax = plt.subplots(2, 2, figsize=(10.5, 7.6))
    colors = {"OFF_air": "#222222", "ON_Ri0p04": "#6c757d", "ON_Ri0p3": "#2a9d8f",
              "ON_Ri1": "#e9a02a", "ON_Ri3": "#d62828", "ON_Ri6": "#6a040f", "ON_moist_Ri3": "#457b9d"}
    labels = {"OFF_air": "OFF_air (Ri0=0)", "ON_Ri0p04": "ON (Ri0=0.04, core)",
              "ON_Ri0p3": "ON (Ri0=0.3)", "ON_Ri1": "ON (Ri0=1.0)",
              "ON_Ri3": "ON (Ri0=3.0)", "ON_Ri6": "ON (Ri0=6.0, dt=0.008)",
              "ON_moist_Ri3": "ON moist (Ri0=3.0)"}
    for nm in ["OFF_air", "ON_Ri0p3", "ON_Ri1", "ON_Ri3", "ON_moist_Ri3", "ON_Ri6"]:
        ts = read_ts(os.path.join(s1, nm))
        if ts is None: continue
        ls = "--" if nm == "ON_moist_Ri3" else "-"
        ax[0, 0].plot(ts["t_tau"], ts["E"], color=colors[nm], ls=ls, label=labels[nm])
        ax[0, 1].plot(ts["t_tau"], ts["eps"], color=colors[nm], ls=ls, label=labels[nm])
        if nm != "OFF_air":
            ax[1, 0].plot(ts["t_tau"], ts["baro_prod"] / np.maximum(ts["stretching"], 1e-20), color=colors[nm], ls=ls, label=labels[nm])
    ts3 = read_ts(os.path.join(s1, "ON_Ri3"))
    ax[1, 1].plot(ts3["t_tau"], ts3["th_pos"], color="#1d3557", label=r"$\langle \theta' \mid Q>0 \rangle$ (vortex cores)")
    ax[1, 1].plot(ts3["t_tau"], ts3["th_neg"], color="#d62828", label=r"$\langle \theta' \mid Q<0 \rangle$ (strain zones)")
    ax[1, 1].axhline(0, color="k", lw=0.7, ls=":")
    ax1b = ax[1, 1].twinx()
    ax1b.plot(ts3["t_tau"], ts3["th_Q_corr"], color="#2a9d8f", ls="--", label=r"$\mathrm{corr}(\theta', Q)$")
    ax1b.set_ylabel(r"$\mathrm{corr}(\theta', Q)$", color="#2a9d8f")
    ax1b.tick_params(axis="y", labelcolor="#2a9d8f")
    ax[0, 0].set_ylabel(r"Turbulent kinetic energy $E$"); ax[0, 0].set_xlabel(r"$t/\tau_{\eta,0}$"); ax[0, 0].legend(frameon=False, ncol=1); ax[0, 0].set_title("(a) TKE evolution (zero external forcing)")
    ax[0, 1].set_ylabel(r"Dissipation rate $\varepsilon$"); ax[0, 1].set_xlabel(r"$t/\tau_{\eta,0}$"); ax[0, 1].set_title("(b) Dissipation amplification by latent heat")
    ax[1, 0].set_ylabel(r"$\mathcal{P}_{\mathrm{baro}} / \langle \omega_i S_{ij} \omega_j \rangle$"); ax[1, 0].set_xlabel(r"$t/\tau_{\eta,0}$"); ax[1, 0].set_title("(c) Buoyancy/baroclinic enstrophy production")
    ax[1, 1].set_ylabel(r"Conditional $\theta'$ (ON, $\mathrm{Ri}_{\eta,0}=3$)"); ax[1, 1].set_xlabel(r"$t/\tau_{\eta,0}$"); ax[1, 1].set_title("(d) Cold vortex cores & warm straining halos")
    h1, l1 = ax[1, 1].get_legend_handles_labels(); h2, l2 = ax1b.get_legend_handles_labels()
    ax[1, 1].legend(h1+h2, l1+l2, loc="lower right", frameon=False, fontsize=7.8)
    for a in ax.ravel(): a.grid(alpha=0.25)
    plt.tight_layout(); plt.savefig(os.path.join(FIG, "fig1_flow_and_baroclinic.png")); plt.close()

    # --- Fig 2: Ri_eta0 response curve (matched [0, 12] window!) ---
    if len(df_s1) > 0:
        sweep_names = ["OFF_air", "ON_Ri0p04", "ON_Ri0p3", "ON_Ri1", "ON_Ri3", "ON_Ri6"]
        ri_vals = [0.0, 0.04, 0.3, 1.0, 3.0, 6.0]
        sub = df_s1.set_index("label")
        present = [(r, n) for r, n in zip(ri_vals, sweep_names) if n in sub.index]
        ris = np.array([x[0] for x in present]); nms = [x[1] for x in present]
        ref = sub.loc["OFF_air"]
        fig, ax = plt.subplots(1, 3, figsize=(12.2, 3.9))
        y_n = [100*(sub.loc[n, "n_coll"]/ref["n_coll"]-1) for n in nms]
        y_kst = [100*(sub.loc[n, "rate_over_ST_full"]/ref["rate_over_ST_full"]-1) for n in nms]
        y_fsn = [100*(sub.loc[n, "frac_sneg"]/ref["frac_sneg"]-1) for n in nms]
        y_fsp = [100*(sub.loc[n, "frac_spos"]/ref["frac_spos"]-1) for n in nms]
        y_dv = [100*(sub.loc[n, "dv_tot"]/ref["dv_tot"]-1) for n in nms]
        y_dvsn = [100*(sub.loc[n, "dv_sneg"]/ref["dv_sneg"]-1) for n in nms]
        y_ej = [100*(sub.loc[n, "ej3_inst_sneg"]/ref["ej3_inst_sneg"]-1) for n in nms]
        ax[0].plot(ris, y_n, "o-", color="#d62828", label=r"Raw collision count $N_{[0,12]}$")
        ax[0].plot(ris, y_kst, "s--", color="#1d3557", label=r"Norm. $K / \Gamma_{\mathrm{ST}}$ (full run)")
        ax[0].axhline(0, color="k", lw=0.7, ls=":"); ax[0].set_xlabel(r"$\mathrm{Ri}_{\eta,0}$"); ax[0].set_ylabel("% change vs OFF_air"); ax[0].set_title("(a) Collision rate response"); ax[0].legend(frameon=False); ax[0].grid(alpha=0.25)
        ax[1].plot(ris, y_fsn, "o-", color="#1d3557", label=r"$f(Q<-0.3)$ (strain)")
        ax[1].plot(ris, y_fsp, "s-", color="#d62828", label=r"$f(Q>+0.3)$ (vortex)")
        ax[1].plot(ris, y_ej, "^--", color="#2a9d8f", label=r"Vortex eject. ($t_{\mathrm{str}}\leq 3\tau_\eta(t)$)")
        ax[1].axhline(0, color="k", lw=0.7, ls=":"); ax[1].set_xlabel(r"$\mathrm{Ri}_{\eta,0}$"); ax[1].set_ylabel("% change vs OFF_air"); ax[1].set_title("(b) Topology & ejection shift"); ax[1].legend(frameon=False, fontsize=7.8); ax[1].grid(alpha=0.25)
        ax[2].plot(ris, y_dv, "o-", color="#222222", label=r"All collisions $\langle \Delta v_\parallel/v_\eta\rangle$")
        ax[2].plot(ris, y_dvsn, "s--", color="#1d3557", label=r"Strain ($Q<-0.3$)")
        ax[2].axhline(0, color="k", lw=0.7, ls=":"); ax[2].set_xlabel(r"$\mathrm{Ri}_{\eta,0}$"); ax[2].set_ylabel("% change vs OFF_air"); ax[2].set_title("(c) Approach-speed response"); ax[2].legend(frameon=False); ax[2].grid(alpha=0.25)
        plt.tight_layout(); plt.savefig(os.path.join(FIG, "fig2_ri_sweep_matched0_12.png")); plt.close()

    # --- Fig 3: Conditional PDFs of dv_||/v_eta, |cos theta|, and Q (3-seed pooled if available!) ---
    evs_on, evs_off = [], []
    for sname in ["p128_s1", "p128_s2", "p128_s3"]:
        pon, poff = os.path.join(RUNS, sname, "ON_Ri3"), os.path.join(RUNS, sname, "OFF_air")
        e1 = read_ev(pon, read_ts(pon)); e2 = read_ev(poff, read_ts(poff))
        if e1 is not None and e2 is not None:
            evs_on.append(e1); evs_off.append(e2)
    if evs_on:
        eon = pd.concat(evs_on, ignore_index=True); eoff = pd.concat(evs_off, ignore_index=True)
        ns = len(evs_on)
        fig, ax = plt.subplots(1, 3, figsize=(12.6, 3.9))
        bins_v = np.linspace(0, 4.0, 41)
        for ev, ls, lbl_s in [(eoff, "--", "OFF_air"), (eon, "-", "ON (Ri0=3)")]:
            sn = ev[ev["Q"] < -0.3]["dv_n"].values
            sp = ev[ev["Q"] > 0.3]["dv_n"].values
            h_sn, _ = np.histogram(sn, bins=bins_v, density=True)
            h_sp, _ = np.histogram(sp, bins=bins_v, density=True)
            xc = 0.5*(bins_v[:-1]+bins_v[1:])
            ax[0].semilogy(xc, np.maximum(h_sn, 1e-4), color="#1d3557", ls=ls, label=f"{lbl_s}, Q<-0.3")
            ax[0].semilogy(xc, np.maximum(h_sp, 1e-4), color="#d62828", ls=ls, label=f"{lbl_s}, Q>+0.3")
        ax[0].set_xlabel(r"$\Delta v_\parallel / v_\eta$"); ax[0].set_ylabel("PDF"); ax[0].set_title(f"(a) Approach-speed PDF ({ns}-seed pooled)"); ax[0].legend(frameon=False, fontsize=7.5); ax[0].grid(alpha=0.25)

        bins_c = np.linspace(0, 1.0, 16); xcc = 0.5*(bins_c[:-1]+bins_c[1:])
        for ev, ls, lbl_s in [(eoff, "--", "OFF_air"), (eon, "-", "ON (Ri0=3)")]:
            h_sn, _ = np.histogram(ev[ev["Q"] < -0.3]["cos_th"].values, bins=bins_c, density=True)
            h_sp, _ = np.histogram(ev[ev["Q"] > 0.3]["cos_th"].values, bins=bins_c, density=True)
            ax[1].plot(xcc, h_sn, color="#1d3557", ls=ls, label=f"{lbl_s}, Q<-0.3")
            ax[1].plot(xcc, h_sp, color="#d62828", ls=ls, label=f"{lbl_s}, Q>+0.3")
        ax[1].set_xlabel(r"$|\cos\theta|$"); ax[1].set_ylabel("PDF"); ax[1].set_title("(b) Collision angle PDF"); ax[1].legend(frameon=False, fontsize=7.5); ax[1].grid(alpha=0.25)

        bins_q = np.linspace(-2.5, 1.5, 41); xcq = 0.5*(bins_q[:-1]+bins_q[1:])
        hq_off, _ = np.histogram(eoff["Q"].values, bins=bins_q, density=True)
        hq_on, _ = np.histogram(eon["Q"].values, bins=bins_q, density=True)
        ax[2].semilogy(xcq, np.maximum(hq_off, 1e-4), "--", color="#222222", label="OFF_air")
        ax[2].semilogy(xcq, np.maximum(hq_on, 1e-4), "-", color="#d62828", label="ON (Ri0=3)")
        ax[2].axvline(-0.3, color="#1d3557", ls=":", lw=0.9); ax[2].axvline(0.3, color="#d62828", ls=":", lw=0.9)
        ax[2].set_xlabel(r"$Q = (R^2 - S^2)/2$"); ax[2].set_ylabel("PDF"); ax[2].set_title("(c) Collision-location Q PDF"); ax[2].legend(frameon=False); ax[2].grid(alpha=0.25)
        plt.tight_layout(); plt.savefig(os.path.join(FIG, "fig3_conditional_pdfs.png")); plt.close()

        # --- Fig 4: Vortex-strain worm-roll backtracking (instantaneous tau_eta!) ---
        fig, ax = plt.subplots(1, 3, figsize=(12.2, 3.8))
        edges = np.array([0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0])
        xc = 0.5*(edges[:-1]+edges[1:])
        for ev, col, mk, lbl in [(eoff, "#222222", "s--", "OFF_air"), (eon, "#d62828", "o-", "ON (Ri0=3)")]:
            sub = ev[(ev["Q"] < -0.3) & (ev["ts_inst"] >= 0)]
            qv_m, qv_se, qc_m, qc_se, dv_m, dv_se = [], [], [], [], [], []
            for lo, hi in zip(edges[:-1], edges[1:]):
                b = sub[(sub["ts_inst"] >= lo) & (sub["ts_inst"] < hi)]
                qv_m.append(b["Qvort"].mean() if len(b)>=5 else np.nan)
                qv_se.append(b["Qvort"].std(ddof=1)/np.sqrt(len(b)) if len(b)>=5 else np.nan)
                qc_m.append(b["Q"].mean() if len(b)>=5 else np.nan)
                qc_se.append(b["Q"].std(ddof=1)/np.sqrt(len(b)) if len(b)>=5 else np.nan)
                dv_m.append(b["dv_n"].mean() if len(b)>=5 else np.nan)
                dv_se.append(b["dv_n"].std(ddof=1)/np.sqrt(len(b)) if len(b)>=5 else np.nan)
            ax[0].errorbar(xc, qv_m, yerr=qv_se, fmt=mk, color=col, capsize=3, label=lbl)
            ax[1].errorbar(xc, qc_m, yerr=qc_se, fmt=mk, color=col, capsize=3, label=lbl)
            ax[2].errorbar(xc, dv_m, yerr=dv_se, fmt=mk, color=col, capsize=3, label=lbl)
        ax[0].set_xlabel(r"$t_{\mathrm{strain}} / \tau_\eta(t)$"); ax[0].set_ylabel(r"$\langle Q_{\mathrm{vortex}} \rangle$"); ax[0].set_title(f"(a) Origin vortex strength ({ns}-seed)"); ax[0].legend(frameon=False); ax[0].grid(alpha=0.25)
        ax[1].set_xlabel(r"$t_{\mathrm{strain}} / \tau_\eta(t)$"); ax[1].set_ylabel(r"$\langle Q_{\mathrm{col}} \rangle$"); ax[1].set_title("(b) Collision strain intensity"); ax[1].grid(alpha=0.25)
        ax[2].set_xlabel(r"$t_{\mathrm{strain}} / \tau_\eta(t)$"); ax[2].set_ylabel(r"$\langle \Delta v_\parallel / v_\eta(t) \rangle$"); ax[2].set_title("(c) Approach speed vs ejection time"); ax[2].grid(alpha=0.25)
        plt.tight_layout(); plt.savefig(os.path.join(FIG, "fig4_wormroll_backtracking.png")); plt.close()

    # --- Fig 5: Energy spectrum ratio E_ON(k) / E_OFF(k) ---
    sp_off = read_spec(os.path.join(s1, "OFF_air"), target_step=400)
    if sp_off is not None:
        fig, ax = plt.subplots(1, 2, figsize=(10.2, 3.8))
        k_ref = sp_off[1][:, 0]; E_ref = sp_off[1][:, 1]
        ax[0].loglog(k_ref, E_ref, "--", color="#222222", label="OFF_air (t/tau=10)")
        for nm, col in [("ON_Ri0p3", "#2a9d8f"), ("ON_Ri1", "#e9a02a"), ("ON_Ri3", "#d62828")]:
            sp = read_spec(os.path.join(s1, nm), target_step=400)
            if sp is None: continue
            ax[0].loglog(sp[1][:, 0], sp[1][:, 1], color=col, label=nm)
            ax[1].semilogx(k_ref, sp[1][:, 1] / np.maximum(E_ref, 1e-30), color=col, label=nm)
        ax[1].axhline(1.0, color="k", ls=":", lw=0.8)
        ax[0].set_xlabel(r"$k$"); ax[0].set_ylabel(r"$E(k)$"); ax[0].set_title(r"(a) Energy spectra at $t/\tau_{\eta,0}=10$"); ax[0].legend(frameon=False); ax[0].grid(alpha=0.25, which="both")
        ax[1].set_xlabel(r"$k$"); ax[1].set_ylabel(r"$E_{\mathrm{ON}}(k)/E_{\mathrm{OFF}}(k)$"); ax[1].set_title("(b) Scale-by-scale amplification"); ax[1].legend(frameon=False); ax[1].grid(alpha=0.25, which="both")
        plt.tight_layout(); plt.savefig(os.path.join(FIG, "fig5_spectra_ratio.png")); plt.close()

if __name__ == "__main__":
    main()

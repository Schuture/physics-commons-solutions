#!/usr/bin/env python3
"""
analyze_submission.py — Self-contained post-processing for submission/PC-007487/.
Reads bundled compact data/ (coll.txt, ts.csv, spec.txt, and events.txt.gz) and
regenerates all summary CSV tables in outputs/ and all 6 figures in figures/.
"""
import os, gzip, math
import numpy as np
import pandas as pd
from scipy import stats as sps
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
SUB = os.path.dirname(HERE)
DATA = os.path.join(SUB, "data")
OUT = os.path.join(SUB, "outputs")
FIG = os.path.join(SUB, "figures")
os.makedirs(OUT, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 11, "axes.titlesize": 10.5,
    "legend.fontsize": 8.0, "xtick.labelsize": 9.0, "ytick.labelsize": 9.0,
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
    return {"meta": meta, "hdv": np.array(hdv), "hcos": np.array(hcos), "hq": np.array(hq), "bt": np.array(bt)}

def read_ts(prefix):
    p = f"{prefix}_ts.csv"
    return pd.read_csv(p) if os.path.exists(p) else None

def read_ev(prefix, ts=None):
    pg = f"{prefix}_events.txt.gz"
    pt = f"{prefix}_events.txt"
    path = pg if os.path.exists(pg) else (pt if os.path.exists(pt) else None)
    if path is None: return None
    ev = pd.read_csv(path, sep=r"\s+", comment="#", names=EV_COLS)
    if ts is not None and len(ts) > 1:
        ev["tau_ratio"] = np.interp(ev["t_tau"], ts["t_tau"], ts["tau_eta"] / ts["tau_eta"].iloc[0])
        ev["St_eff"] = np.interp(ev["t_tau"], ts["t_tau"], ts["St_mean"])
        ev["ts_inst"] = np.where(ev["t_strain"] >= 0, ev["t_strain"] / np.maximum(ev["tau_ratio"], 1e-6), -1.0)
    return ev

def read_spec(prefix, target_step=400):
    p = f"{prefix}_spec.txt"
    if not os.path.exists(p): return None
    blocks, cur = [], None
    with open(p) as fh:
        for line in fh:
            if line.startswith("#"):
                hdr = {tok.split("=")[0]: float(tok.split("=")[1]) for tok in line[1:].split() if "=" in tok}
                cur = {"hdr": hdr, "rows": []}; blocks.append(cur)
            elif line.strip() and cur is not None:
                cur["rows"].append([float(x) for x in line.split()])
    if not blocks: return None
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

def summarize(prefix, label, t_lo=0.0, t_hi=1e9, qth=0.3):
    c = read_coll(prefix); ts = read_ts(prefix)
    if c is None or ts is None: return None
    m = c["meta"]
    ev = read_ev(prefix, ts)
    sub_ts = ts[(ts["t_tau"] >= t_lo) & (ts["t_tau"] <= t_hi)]
    if len(sub_ts) == 0: sub_ts = ts
    r = {
        "label": label,
        "t_lo": t_lo, "t_hi": min(t_hi, float(ts["t_tau"].iloc[-1])),
        "t_end_full": float(m.get("t_used_tau", ts["t_tau"].iloc[-1])),
        "n_tot_full": float(m.get("n_tot", np.nan)),
        "rate_over_ST_full": float(m.get("rate_over_ST", np.nan)),
        "E_0": float(ts["E"].iloc[0]), "E_end": float(sub_ts["E"].iloc[-1]),
        "eps_0": float(ts["eps"].iloc[0]), "eps_end": float(sub_ts["eps"].iloc[-1]),
        "Re_lam_0": float(ts["Re_lam"].iloc[0]), "Re_lam_end": float(sub_ts["Re_lam"].iloc[-1]),
        "kmax_eta_min": float(sub_ts["kmax_eta"].min()),
        "th_rms_max": float(sub_ts["th_rms"].max()),
        "th_pos_peak": float(ts.loc[ts["th_rms"].idxmax(), "th_pos"]),
        "th_neg_peak": float(ts.loc[ts["th_rms"].idxmax(), "th_neg"]),
        "th_Q_corr_min": float(sub_ts["th_Q_corr"].min()),
        "Pi_B_over_eps_max": float((sub_ts["Pi_B"] / np.maximum(sub_ts["eps"], 1e-30)).max()),
        "baro_over_stretch_max": float((sub_ts["baro_prod"] / np.maximum(sub_ts["stretching"], 1e-30)).max()),
        "enthalpy_drift": float((ts["th_mean"] + ts["qv_mean"]).max() - (ts["th_mean"] + ts["qv_mean"]).min()),
        "n_spos_ratio_mean": float(sub_ts["n_spos_ratio"].mean()),
        "n_sneg_ratio_mean": float(sub_ts["n_sneg_ratio"].mean()),
        "f_vol_spos_mean": float(sub_ts["f_vol_spos"].mean()),
        "f_vol_sneg_mean": float(sub_ts["f_vol_sneg"].mean()),
        "s_mean_end": float(sub_ts["s_mean"].iloc[-1]),
        "r_mean_end": float(sub_ts["r_mean"].iloc[-1]),
        "St_mean_avg": float(sub_ts["St_mean"].mean()),
    }
    if ev is not None and len(ev) > 0:
        sub = ev[(ev["t_tau"] >= t_lo) & (ev["t_tau"] <= t_hi)]
        n = len(sub)
        pos = sub[sub["Q"] > 0]; neg = sub[sub["Q"] < 0]
        sp = sub[sub["Q"] > qth]; sn = sub[sub["Q"] < -qth]
        r["n_coll"] = n; r["n_pos"] = len(pos); r["n_neg"] = len(neg)
        r["n_spos"] = len(sp); r["n_sneg"] = len(sn)
        r["frac_pos"] = len(pos)/n; r["frac_neg"] = len(neg)/n
        r["frac_spos"] = len(sp)/n; r["frac_sneg"] = len(sn)/n
        r["frac_spos_se"] = math.sqrt(r["frac_spos"]*(1-r["frac_spos"])/n)
        r["frac_sneg_se"] = math.sqrt(r["frac_sneg"]*(1-r["frac_sneg"])/n)
        r["Q_mean"], r["Q_se"] = boot_se(sub["Q"].values)
        r["dv_tot"], r["dv_tot_se"] = boot_se(sub["dv_n"].values)
        r["dv0_tot"], r["dv0_tot_se"] = boot_se(sub["dv_0"].values)
        r["dv_pos"], r["dv_pos_se"] = boot_se(pos["dv_n"].values)
        r["dv_neg"], r["dv_neg_se"] = boot_se(neg["dv_n"].values)
        r["dv_spos"], r["dv_spos_se"] = boot_se(sp["dv_n"].values)
        r["dv_sneg"], r["dv_sneg_se"] = boot_se(sn["dv_n"].values)
        r["dv0_spos"], r["dv0_spos_se"] = boot_se(sp["dv_0"].values)
        r["dv0_sneg"], r["dv0_sneg_se"] = boot_se(sn["dv_0"].values)
        r["cos_spos"] = float(sp["cos_th"].mean()) if len(sp) else np.nan
        r["cos_sneg"] = float(sn["cos_th"].mean()) if len(sn) else np.nan
        r["ej3_tau0_sneg"] = float(((sn["t_strain"] >= 0) & (sn["t_strain"] <= 3.0)).mean()) if len(sn) else np.nan
        r["ej3_inst_sneg"] = float(((sn["ts_inst"] >= 0) & (sn["ts_inst"] <= 3.0)).mean()) if len(sn) else np.nan
        r["ej1_inst_sneg"] = float(((sn["ts_inst"] >= 0) & (sn["ts_inst"] <= 1.0)).mean()) if len(sn) else np.nan
        r["fast2_sneg"] = float((sn["dv_n"] > 2.0).mean()) if len(sn) else np.nan
        r["r_coll_mean"] = float(sub["r_coll"].mean())
        r["St_eff_ev_mean"] = float(sub["St_eff"].mean())
    else:
        sub_window = (t_hi < r["t_end_full"] - 1e-6) or (t_lo > 1e-6)
        if sub_window:
            r["n_coll"] = np.nan
            for k in ["frac_pos","frac_neg","frac_spos","frac_sneg","Q_mean",
                      "dv_tot","dv0_tot","dv_pos","dv_neg","dv_spos","dv_sneg",
                      "dv0_spos","dv0_sneg","cos_spos","cos_sneg","r_coll_mean"]:
                r[k] = np.nan
        else:
            for k in ["frac_pos","frac_neg","frac_spos","frac_sneg","Q_mean"]:
                r[k] = m.get(k, np.nan)
            r["cos_spos"] = m.get("cos_spos_mean", np.nan)
            r["cos_sneg"] = m.get("cos_sneg_mean", np.nan)
            r["n_coll"] = int(m.get("n_tot", 0))
            r["dv_tot"] = m.get("dv_tot_mean", np.nan)
            r["dv0_tot"] = m.get("dv0_tot_mean", np.nan)
            r["dv_pos"] = m.get("dv_pos_mean", np.nan)
            r["dv_neg"] = m.get("dv_neg_mean", np.nan)
            r["dv_spos"] = m.get("dv_spos_mean", np.nan)
            r["dv_sneg"] = m.get("dv_sneg_mean", np.nan)
            r["dv0_spos"] = m.get("dv0_spos_mean", np.nan)
            r["dv0_sneg"] = m.get("dv0_sneg_mean", np.nan)
            r["r_coll_mean"] = m.get("r_coll_mean", np.nan)
    return r

def main():
    # 1. All runs full table
    all_rows = []
    for grp in sorted(os.listdir(DATA)):
        gp = os.path.join(DATA, grp)
        if not os.path.isdir(gp): continue
        for f in sorted(os.listdir(gp)):
            if f.endswith("_coll.txt"):
                nm = f[:-9]
                r = summarize(os.path.join(gp, nm), f"{grp}/{nm}")
                if r: all_rows.append(r)
    df_all = pd.DataFrame(all_rows)
    df_all.to_csv(os.path.join(OUT, "all_runs_full.csv"), index=False)

    # 2. Matched [0, 12] on p128_s1
    s1_dir = os.path.join(DATA, "p128_s1")
    s1_order = ["FIXED_R","OFF_air","OFF_noLH","ON_Ri0p04","ON_Ri0p3","ON_Ri1","ON_Ri3","ON_Ri6","ON_fixed_r_Ri3","ON_moist_Ri3"]
    s1_rows = [summarize(os.path.join(s1_dir, nm), nm, 0.0, 12.0) for nm in s1_order if os.path.exists(os.path.join(s1_dir, f"{nm}_coll.txt"))]
    df_s1 = pd.DataFrame(s1_rows)
    df_s1.to_csv(os.path.join(OUT, "s1_matched_0_12.csv"), index=False)

    # 3. 3-seed paired ON_Ri3 vs OFF_air (p128_s1, s2, s3)
    pairs = []
    for sn in ["p128_s1","p128_s2","p128_s3"]:
        pon = os.path.join(DATA, sn, "ON_Ri3"); poff = os.path.join(DATA, sn, "OFF_air")
        if os.path.exists(f"{pon}_coll.txt") and os.path.exists(f"{poff}_coll.txt"):
            pairs.append((sn, summarize(pon, f"{sn}_ON", 0.0, 20.0), summarize(poff, f"{sn}_OFF", 0.0, 20.0)))
    metrics = ["n_tot_full","rate_over_ST_full","frac_pos","frac_spos","frac_sneg","Q_mean",
               "dv_tot","dv0_tot","dv_pos","dv_neg","dv_spos","dv_sneg","cos_spos","cos_sneg",
               "ej3_tau0_sneg","ej3_inst_sneg","ej1_inst_sneg","fast2_sneg",
               "E_end","eps_end","Pi_B_over_eps_max","baro_over_stretch_max",
               "n_spos_ratio_mean","n_sneg_ratio_mean","St_eff_ev_mean"]
    sp_rows = []
    for m in metrics:
        von = [p[1].get(m, np.nan) for p in pairs]
        voff = [p[2].get(m, np.nan) for p in pairs]
        pcts = [100*(a/b - 1.0) if (b and not np.isnan(a) and not np.isnan(b)) else np.nan for a, b in zip(von, voff)]
        sp_rows.append({
            "metric": m, "n_seeds": len(pairs),
            "OFF_mean": float(np.nanmean(voff)), "OFF_se": float(np.nanstd(voff, ddof=1)/math.sqrt(len(voff))) if len(voff)>1 else np.nan,
            "ON_mean": float(np.nanmean(von)), "ON_se": float(np.nanstd(von, ddof=1)/math.sqrt(len(von))) if len(von)>1 else np.nan,
            "pct_mean": float(np.nanmean(pcts)) if not all(np.isnan(pcts)) else np.nan,
            "pct_se": float(np.nanstd(pcts, ddof=1)/math.sqrt(len(pcts))) if len(pcts)>1 and not all(np.isnan(pcts)) else np.nan,
            "pct_per_seed": str([round(float(x), 2) if not np.isnan(x) else None for x in pcts]),
        })
    pd.DataFrame(sp_rows).to_csv(os.path.join(OUT, "three_seed_paired_Ri3.csv"), index=False)

    # 4. Pooled 3-seed matched St_eff comparison + KS tests + worm-roll curve
    eon_l, eoff_l = [], []
    for sn in ["p128_s1","p128_s2","p128_s3"]:
        pon = os.path.join(DATA, sn, "ON_Ri3"); poff = os.path.join(DATA, sn, "OFF_air")
        e1 = read_ev(pon, read_ts(pon)); e2 = read_ev(poff, read_ts(poff))
        if e1 is not None and e2 is not None:
            e1["seed"] = sn; e2["seed"] = sn
            eon_l.append(e1); eoff_l.append(e2)
    if not (eon_l and eoff_l):
        raise RuntimeError(
            "Missing per-collision event files for p128_s1..s3 (ON_Ri3/OFF_air). "
            "Run 'bash code/regenerate_data.sh --missing-only p128_3seed' first."
        )
    eon = pd.concat(eon_l, ignore_index=True); eoff = pd.concat(eoff_l, ignore_index=True)

    st_rows = []
    for lo, hi in [(0.45,0.52),(0.52,0.60),(0.60,0.68),(0.68,0.76)]:
        a = eon[(eon.St_eff>=lo)&(eon.St_eff<hi)]
        b = eoff[(eoff.St_eff>=lo)&(eoff.St_eff<hi)]
        if len(a) < 100 or len(b) < 100: continue
        asn, bsn = a[a.Q<-0.3], b[b.Q<-0.3]
        ap, bp = a[a.Q>0], b[b.Q>0]
        st_rows.append({
            "St_bin": f"[{lo:.2f},{hi:.2f})", "n_ON": len(a), "n_OFF": len(b),
            "f_pos_OFF": len(bp)/len(b), "f_pos_ON": len(ap)/len(a), "f_pos_pct": 100*((len(ap)/len(a))/(len(bp)/len(b))-1),
            "f_sn_OFF": len(bsn)/len(b), "f_sn_ON": len(asn)/len(a), "f_sn_pct": 100*((len(asn)/len(a))/(len(bsn)/len(b))-1),
            "dv_sn_OFF": bsn.dv_n.mean(), "dv_sn_ON": asn.dv_n.mean(), "dv_sn_pct": 100*(asn.dv_n.mean()/bsn.dv_n.mean()-1),
            "ej3i_OFF": ((bsn.ts_inst>=0)&(bsn.ts_inst<=3)).mean(),
            "ej3i_ON": ((asn.ts_inst>=0)&(asn.ts_inst<=3)).mean(),
            "ej3i_pct": 100*(((asn.ts_inst>=0)&(asn.ts_inst<=3)).mean()/((bsn.ts_inst>=0)&(bsn.ts_inst<=3)).mean()-1),
            "ks_dv_sn_p": float(sps.ks_2samp(asn.dv_n, bsn.dv_n).pvalue),
        })
    pd.DataFrame(st_rows).to_csv(os.path.join(OUT, "st_eff_matched_3seed.csv"), index=False)

    # Pooled worm-roll table
    wr_rows = []
    edges = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0]
    for lo, hi in zip(edges[:-1], edges[1:]):
        a = eon[(eon.Q<-0.3)&(eon.ts_inst>=lo)&(eon.ts_inst<hi)]
        b = eoff[(eoff.Q<-0.3)&(eoff.ts_inst>=lo)&(eoff.ts_inst<hi)]
        wr_rows.append({
            "ts_bin": f"[{lo:.1f},{hi:.1f})",
            "n_OFF": len(b), "n_ON": len(a),
            "Qv_OFF": b.Qvort.mean(), "Qv_ON": a.Qvort.mean(),
            "Qc_OFF": b.Q.mean(), "Qc_ON": a.Q.mean(),
            "dv_OFF": b.dv_n.mean(), "dv_ON": a.dv_n.mean(),
            "dv_OFF_se": b.dv_n.std(ddof=1)/math.sqrt(len(b)) if len(b)>1 else np.nan,
            "dv_ON_se": a.dv_n.std(ddof=1)/math.sqrt(len(a)) if len(a)>1 else np.nan,
        })
    pd.DataFrame(wr_rows).to_csv(os.path.join(OUT, "wormroll_3seed.csv"), index=False)

    # Q-threshold sensitivity (pooled 3-seed)
    qt_rows = []
    for qth in [0.1, 0.3, 0.5]:
        ao, bo = eon[eon.Q<-qth], eoff[eoff.Q<-qth]
        ap, bp = eon[eon.Q>qth], eoff[eoff.Q>qth]
        qt_rows.append({
            "Q_th": qth,
            "f_sp_OFF": len(bp)/len(eoff), "f_sp_ON": len(ap)/len(eon), "f_sp_pct": 100*((len(ap)/len(eon))/(len(bp)/len(eoff))-1),
            "f_sn_OFF": len(bo)/len(eoff), "f_sn_ON": len(ao)/len(eon), "f_sn_pct": 100*((len(ao)/len(eon))/(len(bo)/len(eoff))-1),
            "dv_sn_OFF": bo.dv_n.mean(), "dv_sn_ON": ao.dv_n.mean(), "dv_sn_pct": 100*(ao.dv_n.mean()/bo.dv_n.mean()-1),
            "ej3i_OFF": ((bo.ts_inst>=0)&(bo.ts_inst<=3)).mean(),
            "ej3i_ON": ((ao.ts_inst>=0)&(ao.ts_inst<=3)).mean(),
            "ej3i_pct": 100*(((ao.ts_inst>=0)&(ao.ts_inst<=3)).mean()/((bo.ts_inst>=0)&(bo.ts_inst<=3)).mean()-1),
        })
    pd.DataFrame(qt_rows).to_csv(os.path.join(OUT, "q_threshold_sensitivity_3seed.csv"), index=False)

    # Paired table for extra96 + p160 convergence
    conv_pairs = [
        ("96^3 base (dt=0.025, a=0.15, tri)", "extra96", "base_OFF", "base_ON_Ri3"),
        ("96^3 dt/2 (dt=0.0125)", "extra96", "dt2_OFF", "dt2_ON_Ri3"),
        ("96^3 dilute (a=0.10)", "extra96", "a010_OFF", "a010_ON_Ri3"),
        ("96^3 cubic interp", "extra96", "cub_OFF", "cub_ON_Ri3"),
        ("96^3 settling (Sv=0.5)", "extra96", "sv05_OFF", "sv05_ON_Ri3"),
        ("96^3 St0=0.25", "extra96", "st025_OFF", "st025_ON_Ri3"),
        ("96^3 St0=1.00", "extra96", "st10_OFF", "st10_ON_Ri3"),
        ("128^3 s1 (t in [0,12])", "p128_s1", "OFF_air", "ON_Ri3"),
        ("160^3 (kmax*eta>2.1, t in [0,12])", "p160", "OFF_air", "ON_Ri3"),
    ]
    cp_rows = []
    for lbl, grp, off_n, on_n in conv_pairs:
        po = os.path.join(DATA, grp, off_n); p1 = os.path.join(DATA, grp, on_n)
        if not (os.path.exists(f"{po}_coll.txt") and os.path.exists(f"{p1}_coll.txt")): continue
        t_hi = 12.0 if "12]" in lbl else 1e9
        ro = summarize(po, off_n, 0.0, t_hi); r1 = summarize(p1, on_n, 0.0, t_hi)
        ej_on = r1.get("ej3_inst_sneg", np.nan); ej_off = ro.get("ej3_inst_sneg", np.nan)
        ej_pct = 100*(ej_on/ej_off - 1) if (pd.notna(ej_on) and pd.notna(ej_off) and ej_off) else np.nan
        cp_rows.append({
            "case": lbl, "N_OFF": ro["n_coll"], "N_ON": r1["n_coll"],
            "N_pct": 100*(r1["n_coll"]/ro["n_coll"]-1),
            "KST_pct_full": 100*(r1["rate_over_ST_full"]/ro["rate_over_ST_full"]-1),
            "f_pos_pct": 100*(r1["frac_pos"]/ro["frac_pos"]-1),
            "f_sn_pct": 100*(r1["frac_sneg"]/ro["frac_sneg"]-1),
            "dv_pct": 100*(r1["dv_tot"]/ro["dv_tot"]-1),
            "dv_sn_pct": 100*(r1["dv_sneg"]/ro["dv_sneg"]-1),
            "ej3i_pct": ej_pct,
            "E_end_pct": 100*(r1["E_end"]/ro["E_end"]-1),
            "eps_end_pct": 100*(r1["eps_end"]/ro["eps_end"]-1),
            "kmax_eta_min": r1["kmax_eta_min"],
        })
    df_cp = pd.DataFrame(cp_rows)
    df_cp.to_csv(os.path.join(OUT, "convergence_and_sensitivity.csv"), index=False)

    # Make all 6 figures
    make_fig1(s1_dir)
    make_fig2(df_s1)
    make_fig3(eon, eoff)
    make_fig4(eon, eoff)
    make_fig5(s1_dir)
    make_fig6(df_s1, df_cp)
    n_ev_present = sum(
        os.path.exists(os.path.join(DATA, lbl + "_events.txt.gz")) or os.path.exists(os.path.join(DATA, lbl + "_events.txt"))
        for lbl in df_all["label"]
    )
    print(f"Done: {len(df_all)} runs ({n_ev_present} with bundled event files), {len(pairs)} 3-snapshot pairs, {len(df_cp)} conv/sens pairs, 6 figures.")
    if n_ev_present < len(df_all) - 4:
        print("Note: to regenerate the remaining optional *_events.txt.gz files from scratch, run 'bash code/regenerate_data.sh --missing-only'.")

def make_fig1(s1):
    fig, ax = plt.subplots(2, 2, figsize=(10.6, 7.5))
    colors = {"OFF_air":"#222222","ON_Ri0p3":"#2a9d8f","ON_Ri1":"#e9a02a","ON_Ri3":"#d62828","ON_moist_Ri3":"#457b9d","ON_Ri6":"#6a040f"}
    labels = {"OFF_air":"OFF_air (Ri0=0)","ON_Ri0p3":"ON (Ri0=0.3)","ON_Ri1":"ON (Ri0=1.0)","ON_Ri3":"ON (Ri0=3.0)","ON_moist_Ri3":"ON moist (Ri0=3.0)","ON_Ri6":"ON (Ri0=6.0, dt=0.008)"}
    for nm in ["OFF_air","ON_Ri0p3","ON_Ri1","ON_Ri3","ON_moist_Ri3","ON_Ri6"]:
        ts = read_ts(os.path.join(s1, nm))
        if ts is None: continue
        ls = "--" if nm=="ON_moist_Ri3" else "-"
        ax[0,0].plot(ts["t_tau"], ts["E"], color=colors[nm], ls=ls, label=labels[nm])
        ax[0,1].plot(ts["t_tau"], ts["eps"], color=colors[nm], ls=ls, label=labels[nm])
        if nm != "OFF_air":
            ax[1,0].plot(ts["t_tau"], ts["baro_prod"]/np.maximum(ts["stretching"],1e-20), color=colors[nm], ls=ls, label=labels[nm])
    ts3 = read_ts(os.path.join(s1, "ON_Ri3"))
    ax[1,1].plot(ts3["t_tau"], ts3["th_pos"], color="#1d3557", label=r"$\langle \theta' \mid Q>0 \rangle$ (vortex cores)")
    ax[1,1].plot(ts3["t_tau"], ts3["th_neg"], color="#d62828", label=r"$\langle \theta' \mid Q<0 \rangle$ (strain zones)")
    ax[1,1].axhline(0, color="k", lw=0.7, ls=":")
    ax1b = ax[1,1].twinx()
    ax1b.plot(ts3["t_tau"], ts3["th_Q_corr"], color="#2a9d8f", ls="--", label=r"$\mathrm{corr}(\theta', Q)$")
    ax1b.set_ylabel(r"$\mathrm{corr}(\theta', Q)$", color="#2a9d8f"); ax1b.tick_params(axis="y", labelcolor="#2a9d8f")
    ax[0,0].set_ylabel("TKE  $E$"); ax[0,0].set_xlabel(r"$t/\tau_{\eta,0}$"); ax[0,0].legend(frameon=False, fontsize=7.6); ax[0,0].set_title("(a) TKE evolution (zero external forcing)")
    ax[0,1].set_ylabel(r"Dissipation $\varepsilon$"); ax[0,1].set_xlabel(r"$t/\tau_{\eta,0}$"); ax[0,1].set_title("(b) Dissipation amplification by latent heat")
    ax[1,0].set_ylabel(r"$\mathcal{P}_{\mathrm{baro}}/\langle\omega_i S_{ij}\omega_j\rangle$"); ax[1,0].set_xlabel(r"$t/\tau_{\eta,0}$"); ax[1,0].set_title("(c) Buoyancy/baroclinic enstrophy production")
    ax[1,1].set_ylabel(r"Conditional $\theta'$ (ON, $\mathrm{Ri}_{\eta,0}=3$)"); ax[1,1].set_xlabel(r"$t/\tau_{\eta,0}$"); ax[1,1].set_title("(d) Cold vortex cores & warm straining halos")
    h1, l1 = ax[1,1].get_legend_handles_labels(); h2, l2 = ax1b.get_legend_handles_labels()
    ax[1,1].legend(h1+h2, l1+l2, loc="lower right", frameon=False, fontsize=7.4)
    for a in ax.ravel(): a.grid(alpha=0.25)
    plt.tight_layout(); plt.savefig(os.path.join(FIG, "fig1_flow_and_baroclinic.png")); plt.close()

def make_fig2(df_s1):
    sub = df_s1.set_index("label"); ref = sub.loc["OFF_air"]
    present = [(r, n) for r, n in [(0.0,"OFF_air"),(0.04,"ON_Ri0p04"),(0.3,"ON_Ri0p3"),(1.0,"ON_Ri1"),(3.0,"ON_Ri3"),(6.0,"ON_Ri6")] if n in sub.index]
    ris = np.array([x[0] for x in present]); nms = [x[1] for x in present]
    def pfin(a, ys, *args, **kwargs):
        arr = np.asarray(ys, dtype=float)
        m = np.isfinite(arr)
        if m.any(): a.plot(ris[m], arr[m], *args, **kwargs)
    fig, ax = plt.subplots(1, 3, figsize=(12.2, 3.8))
    pfin(ax[0], [100*(sub.loc[n,"n_coll"]/ref["n_coll"]-1) for n in nms], "o-", color="#d62828", label=r"Raw count $N_{[0,12]}$")
    pfin(ax[0], [100*(sub.loc[n,"rate_over_ST_full"]/ref["rate_over_ST_full"]-1) for n in nms], "s--", color="#1d3557", label=r"Norm. $K/\Gamma_{\mathrm{ST}}$ (full run)")
    ax[0].axhline(0, color="k", lw=0.7, ls=":"); ax[0].set_xlabel(r"$\mathrm{Ri}_{\eta,0}$"); ax[0].set_ylabel("% change vs OFF_air"); ax[0].set_title("(a) Collision rate response"); ax[0].legend(frameon=False); ax[0].grid(alpha=0.25)
    pfin(ax[1], [100*(sub.loc[n,"frac_sneg"]/ref["frac_sneg"]-1) for n in nms], "o-", color="#1d3557", label=r"$f(Q<-0.3)$ (strain)")
    pfin(ax[1], [100*(sub.loc[n,"frac_spos"]/ref["frac_spos"]-1) for n in nms], "s-", color="#d62828", label=r"$f(Q>+0.3)$ (vortex)")
    pfin(ax[1], [100*(sub.loc[n,"ej3_inst_sneg"]/ref["ej3_inst_sneg"]-1) if "ej3_inst_sneg" in sub.columns else np.nan for n in nms], "^--", color="#2a9d8f", label=r"Vortex eject. ($t_{\mathrm{str}}\leq 3\tau_\eta(t)$)")
    ax[1].axhline(0, color="k", lw=0.7, ls=":"); ax[1].set_xlabel(r"$\mathrm{Ri}_{\eta,0}$"); ax[1].set_ylabel("% change vs OFF_air"); ax[1].set_title("(b) Topology & ejection shift"); ax[1].legend(frameon=False, fontsize=7.6); ax[1].grid(alpha=0.25)
    pfin(ax[2], [100*(sub.loc[n,"dv_tot"]/ref["dv_tot"]-1) for n in nms], "o-", color="#222222", label=r"All $\langle \Delta v_\parallel/v_\eta\rangle$")
    pfin(ax[2], [100*(sub.loc[n,"dv_sneg"]/ref["dv_sneg"]-1) for n in nms], "s--", color="#1d3557", label=r"Strain ($Q<-0.3$)")
    ax[2].axhline(0, color="k", lw=0.7, ls=":"); ax[2].set_xlabel(r"$\mathrm{Ri}_{\eta,0}$"); ax[2].set_ylabel("% change vs OFF_air"); ax[2].set_title("(c) Approach-speed response"); ax[2].legend(frameon=False); ax[2].grid(alpha=0.25)
    plt.tight_layout(); plt.savefig(os.path.join(FIG, "fig2_ri_sweep_matched0_12.png")); plt.close()

def make_fig3(eon, eoff):
    fig, ax = plt.subplots(1, 3, figsize=(12.6, 3.8))
    bv = np.linspace(0, 4.0, 41); xc = 0.5*(bv[:-1]+bv[1:])
    for ev, ls, lbl in [(eoff,"--","OFF_air"),(eon,"-","ON (Ri0=3)")]:
        hsn, _ = np.histogram(ev[ev.Q<-0.3]["dv_n"], bins=bv, density=True)
        hsp, _ = np.histogram(ev[ev.Q>0.3]["dv_n"], bins=bv, density=True)
        ax[0].semilogy(xc, np.maximum(hsn, 1e-4), color="#1d3557", ls=ls, label=f"{lbl}, Q<-0.3")
        ax[0].semilogy(xc, np.maximum(hsp, 1e-4), color="#d62828", ls=ls, label=f"{lbl}, Q>+0.3")
    ax[0].set_xlabel(r"$\Delta v_\parallel / v_\eta$"); ax[0].set_ylabel("PDF"); ax[0].set_title("(a) Approach-speed PDF (3-seed pooled)"); ax[0].legend(frameon=False, fontsize=7.4); ax[0].grid(alpha=0.25)
    bc = np.linspace(0, 1.0, 16); xcc = 0.5*(bc[:-1]+bc[1:])
    for ev, ls, lbl in [(eoff,"--","OFF_air"),(eon,"-","ON (Ri0=3)")]:
        hsn, _ = np.histogram(ev[ev.Q<-0.3]["cos_th"], bins=bc, density=True)
        hsp, _ = np.histogram(ev[ev.Q>0.3]["cos_th"], bins=bc, density=True)
        ax[1].plot(xcc, hsn, color="#1d3557", ls=ls, label=f"{lbl}, Q<-0.3")
        ax[1].plot(xcc, hsp, color="#d62828", ls=ls, label=f"{lbl}, Q>+0.3")
    ax[1].set_xlabel(r"$|\cos\theta|$"); ax[1].set_ylabel("PDF"); ax[1].set_title("(b) Collision angle PDF"); ax[1].legend(frameon=False, fontsize=7.4); ax[1].grid(alpha=0.25)
    bq = np.linspace(-2.5, 1.5, 41); xcq = 0.5*(bq[:-1]+bq[1:])
    hqo, _ = np.histogram(eoff["Q"], bins=bq, density=True); hq1, _ = np.histogram(eon["Q"], bins=bq, density=True)
    ax[2].semilogy(xcq, np.maximum(hqo, 1e-4), "--", color="#222222", label="OFF_air")
    ax[2].semilogy(xcq, np.maximum(hq1, 1e-4), "-", color="#d62828", label="ON (Ri0=3)")
    ax[2].axvline(-0.3, color="#1d3557", ls=":", lw=0.9); ax[2].axvline(0.3, color="#d62828", ls=":", lw=0.9)
    ax[2].set_xlabel(r"$Q = (R^2 - S^2)/2$"); ax[2].set_ylabel("PDF"); ax[2].set_title("(c) Collision-location Q PDF"); ax[2].legend(frameon=False); ax[2].grid(alpha=0.25)
    plt.tight_layout(); plt.savefig(os.path.join(FIG, "fig3_conditional_pdfs.png")); plt.close()

def make_fig4(eon, eoff):
    fig, ax = plt.subplots(1, 3, figsize=(12.2, 3.8))
    edges = np.array([0.0,0.5,1.0,1.5,2.0,2.5,3.0,4.0]); xc = 0.5*(edges[:-1]+edges[1:])
    for ev, col, mk, lbl in [(eoff,"#222222","s--","OFF_air"),(eon,"#d62828","o-","ON (Ri0=3)")]:
        sub = ev[(ev.Q<-0.3)&(ev.ts_inst>=0)]
        qv_m, qv_s, qc_m, qc_s, dv_m, dv_s = [],[],[],[],[],[]
        for lo, hi in zip(edges[:-1], edges[1:]):
            b = sub[(sub.ts_inst>=lo)&(sub.ts_inst<hi)]
            ok = len(b) >= 5
            qv_m.append(b.Qvort.mean() if ok else np.nan); qv_s.append(b.Qvort.std(ddof=1)/math.sqrt(len(b)) if ok else np.nan)
            qc_m.append(b.Q.mean() if ok else np.nan); qc_s.append(b.Q.std(ddof=1)/math.sqrt(len(b)) if ok else np.nan)
            dv_m.append(b.dv_n.mean() if ok else np.nan); dv_s.append(b.dv_n.std(ddof=1)/math.sqrt(len(b)) if ok else np.nan)
        ax[0].errorbar(xc, qv_m, yerr=qv_s, fmt=mk, color=col, capsize=3, label=lbl)
        ax[1].errorbar(xc, qc_m, yerr=qc_s, fmt=mk, color=col, capsize=3, label=lbl)
        ax[2].errorbar(xc, dv_m, yerr=dv_s, fmt=mk, color=col, capsize=3, label=lbl)
    ax[0].set_xlabel(r"$t_{\mathrm{strain}}/\tau_\eta(t)$"); ax[0].set_ylabel(r"$\langle Q_{\mathrm{vortex}}\rangle$"); ax[0].set_title("(a) Origin vortex strength (3-seed)"); ax[0].legend(frameon=False); ax[0].grid(alpha=0.25)
    ax[1].set_xlabel(r"$t_{\mathrm{strain}}/\tau_\eta(t)$"); ax[1].set_ylabel(r"$\langle Q_{\mathrm{col}}\rangle$"); ax[1].set_title("(b) Collision strain intensity"); ax[1].grid(alpha=0.25)
    ax[2].set_xlabel(r"$t_{\mathrm{strain}}/\tau_\eta(t)$"); ax[2].set_ylabel(r"$\langle \Delta v_\parallel/v_\eta(t)\rangle$"); ax[2].set_title("(c) Approach speed vs ejection time"); ax[2].grid(alpha=0.25)
    plt.tight_layout(); plt.savefig(os.path.join(FIG, "fig4_wormroll_backtracking.png")); plt.close()

def make_fig5(s1):
    sp_off = read_spec(os.path.join(s1, "OFF_air"), target_step=400)
    if sp_off is None: return
    fig, ax = plt.subplots(1, 2, figsize=(10.2, 3.8))
    k_ref = sp_off[1][:,0]; E_ref = sp_off[1][:,1]
    ax[0].loglog(k_ref, E_ref, "--", color="#222222", label="OFF_air (t/tau=10)")
    for nm, col in [("ON_Ri0p3","#2a9d8f"),("ON_Ri1","#e9a02a"),("ON_Ri3","#d62828")]:
        sp = read_spec(os.path.join(s1, nm), target_step=400)
        if sp is None: continue
        ax[0].loglog(sp[1][:,0], sp[1][:,1], color=col, label=nm)
        ax[1].semilogx(k_ref, sp[1][:,1]/np.maximum(E_ref,1e-30), color=col, label=nm)
    ax[1].axhline(1.0, color="k", ls=":", lw=0.8)
    ax[0].set_xlabel(r"$k$"); ax[0].set_ylabel(r"$E(k)$"); ax[0].set_title(r"(a) Energy spectra at $t/\tau_{\eta,0}=10$"); ax[0].legend(frameon=False); ax[0].grid(alpha=0.25, which="both")
    ax[1].set_xlabel(r"$k$"); ax[1].set_ylabel(r"$E_{\mathrm{ON}}(k)/E_{\mathrm{OFF}}(k)$"); ax[1].set_title("(b) Scale-by-scale amplification"); ax[1].legend(frameon=False); ax[1].grid(alpha=0.25, which="both")
    plt.tight_layout(); plt.savefig(os.path.join(FIG, "fig5_spectra_ratio.png")); plt.close()

def make_fig6(df_s1, df_cp):
    fig, ax = plt.subplots(1, 2, figsize=(11.2, 4.0))
    # Panel (a): 4-way separation of effects relative to FIXED_R ([0, 12], s1)
    sub = df_s1.set_index("label")
    if "FIXED_R" in sub.index and np.isfinite(sub.loc["FIXED_R", "n_coll"]):
        ref = sub.loc["FIXED_R"]
        cand = [
            ("OFF_air", "Growth only\n(OFF_air)"),
            ("OFF_noLH", "Growth no-LH\n(OFF_noLH)"),
            ("ON_fixed_r_Ri3", "Airflow only\n(ON_fixed_r)"),
            ("ON_Ri3", "Full ON\n(Ri0=3)"),
            ("ON_moist_Ri3", "Full moist\n(Ri0=3)"),
        ]
        avail = [(c, l) for c, l in cand if c in sub.index and np.isfinite(sub.loc[c, "n_coll"])]
        if avail:
            cases = [c for c, _ in avail]; lbls = [l for _, l in avail]
            x = np.arange(len(cases)); w = 0.25
            ax[0].bar(x-w, [100*(sub.loc[c,"n_coll"]/ref["n_coll"]-1) for c in cases], w, color="#d62828", label=r"$N_{[0,12]}$")
            ax[0].bar(x,   [100*(sub.loc[c,"dv_sneg"]/ref["dv_sneg"]-1) for c in cases], w, color="#1d3557", label=r"$\Delta v_\parallel/v_\eta$ ($Q<-0.3$)")
            ax[0].bar(x+w, [100*(sub.loc[c,"frac_sneg"]/ref["frac_sneg"]-1) for c in cases], w, color="#2a9d8f", label=r"$f(Q<-0.3)$")
            ax[0].axhline(0, color="k", lw=0.7); ax[0].set_xticks(x); ax[0].set_xticklabels(lbls, fontsize=8.0)
            ax[0].set_ylabel("% change vs FIXED_R"); ax[0].set_title(r"(a) Separation of effects ($\mathrm{Ri}_{\eta,0}=3$, $t\leq 12\tau_{\eta,0}$)")
            ax[0].legend(frameon=False, fontsize=7.6); ax[0].grid(alpha=0.25, axis="y")
    # Panel (b): St0 and Sv sensitivity (96^3, ON_Ri3 vs OFF_air)
    st_cases = [("96^3 St0=0.25", "St0=0.25"), ("96^3 base (dt=0.025, a=0.15, tri)", "St0=0.60"),
                ("96^3 St0=1.00", "St0=1.00"), ("96^3 settling (Sv=0.5)", "St0=0.60\nSv=0.5")]
    dfc = df_cp.set_index("case")
    pres = [(k, l) for k, l in st_cases if k in dfc.index]
    if pres:
        x = np.arange(len(pres)); w = 0.21
        ax[1].bar(x-1.5*w, [dfc.loc[k,"N_pct"] for k,_ in pres], w, color="#d62828", label=r"$N_{\mathrm{coll}}$")
        ax[1].bar(x-0.5*w, [dfc.loc[k,"KST_pct_full"] for k,_ in pres], w, color="#e9a02a", label=r"$K/\Gamma_{\mathrm{ST}}$")
        ax[1].bar(x+0.5*w, [dfc.loc[k,"f_pos_pct"] for k,_ in pres], w, color="#6a040f", label=r"$f(Q>0)$")
        ax[1].bar(x+1.5*w, [dfc.loc[k,"f_sn_pct"] for k,_ in pres], w, color="#1d3557", label=r"$f(Q<-0.3)$")
        ax[1].axhline(0, color="k", lw=0.7); ax[1].set_xticks(x); ax[1].set_xticklabels([l for _,l in pres], fontsize=8.5)
        ax[1].set_ylabel("% change (ON_Ri3 vs OFF_air)"); ax[1].set_title(r"(b) Stokes & settling sensitivity ($96^3$, $\mathrm{Ri}_{\eta,0}=3$)")
        ax[1].legend(frameon=False, fontsize=7.6, ncol=2); ax[1].grid(alpha=0.25, axis="y")
    plt.tight_layout(); plt.savefig(os.path.join(FIG, "fig6_decomposition_and_sensitivity.png")); plt.close()

if __name__ == "__main__":
    main()

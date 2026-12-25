#!/usr/bin/env python3
"""Aggregate PC-002220 MD/FFS/committor outputs, compute CIs/regressions, and generate figures."""
import glob
import json
import math
import os
import re
import shutil
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = "submission/PC-002220"
DATA_DIR = os.path.join(OUT_DIR, "data")
FIG_DIR = os.path.join(OUT_DIR, "figures")
TMP = ".tmp/ice0"
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)


def wilson_ci(k, n, z=1.959963984540054):
    if n <= 0:
        return [0.0, 0.0, 0.0]
    p = k / n
    den = 1.0 + z * z / n
    ctr = (p + z * z / (2.0 * n)) / den
    hw = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / den
    return [float(p), float(max(0.0, ctr - hw)), float(min(1.0, ctr + hw))]


def boot_mean_ci(vals, n_boot=5000, seed=0):
    v = np.asarray(vals, dtype=float)
    v = v[np.isfinite(v)]
    if len(v) == 0:
        return [None, None, None]
    if len(v) == 1:
        return [float(v[0]), float(v[0]), float(v[0])]
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(v), size=(n_boot, len(v)))
    b = v[idx].mean(axis=1)
    return [float(v.mean()), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]


def cluster_boot_mean_ci(vals, clusters, n_boot=5000, seed=0):
    vals = np.asarray(vals, dtype=float)
    clusters = np.asarray(clusters)
    uniq = np.unique(clusters)
    nc = len(uniq)
    if nc == 0:
        return [None, None, None, 0]
    if nc == 1:
        m = float(vals.mean())
        return [m, m, m, 1]
    sums = np.array([vals[clusters == u].sum() for u in uniq])
    cnts = np.array([(clusters == u).sum() for u in uniq], dtype=float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, nc, size=(n_boot, nc))
    b = sums[idx].sum(axis=1) / cnts[idx].sum(axis=1)
    return [float(vals.mean()), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5)), int(nc)]


def ols_hc1(X, y):
    n, p = X.shape
    if n <= p + 1:
        return None
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    inv = np.linalg.pinv(X.T @ X)
    cov = (n / (n - p)) * inv @ (X.T @ (np.diag(resid ** 2) @ X)) @ inv
    se = np.sqrt(np.maximum(0.0, np.diag(cov)))
    tstat = np.divide(beta, se, out=np.zeros_like(beta), where=se > 1e-12)
    pval = 2.0 * stats.t.sf(np.abs(tstat), df=n - p)
    return {"beta": beta.tolist(), "se": se.tolist(), "t": tstat.tolist(), "p": pval.tolist()}


def analyze_stage_csv(path):
    df = pd.read_csv(path)
    out = {}
    for stg, g in df.groupby("stage"):
        row = {"n": int(len(g)), "n_succ": int((g.succ == 1).sum()),
               "P": float((g.succ == 1).mean()) if stg > 1 else None,
               "n_roots": int(g.root.nunique()) if "root" in g.columns else None}
        if "n_esurf_obs" in g.columns:
            es = g[g.n_esurf_obs > 0]
            if len(es):
                row["esurf_ring"] = cluster_boot_mean_ci(es.esurf_ring.values, es.root.values, seed=int(stg))
                row["esurf_qt08"] = cluster_boot_mean_ci(es.esurf_qt08.values, es.root.values, seed=int(stg) + 1)
                row["esurf_iso5"] = cluster_boot_mean_ci(es.esurf_iso5.values, es.root.values, seed=int(stg) + 2)
        if stg > 1 and (g.succ == 1).sum() >= 3 and (g.succ == 0).sum() >= 3:
            s1, s0 = g[g.succ == 1], g[g.succ == 0]
            row["t_succ_mean"] = float(s1.t_ps.mean())
            row["t_fail_mean"] = float(s0.t_ps.mean())
            y = (g.max_c0_q12.values >= 1).astype(float)
            X = np.column_stack([np.ones(len(g)), g.succ.values, np.log(np.maximum(1, g.n_obs.values))])
            r = ols_hc1(X, y)
            row["q12_ge1_succ"] = float((s1.max_c0_q12 >= 1).mean())
            row["q12_ge1_fail"] = float((s0.max_c0_q12 >= 1).mean())
            row["q12_ge1_dur_ctrl_beta"] = r["beta"][1] if r else None
            row["q12_ge1_dur_ctrl_se"] = r["se"][1] if r else None
        out[str(int(stg))] = row
    return out


def analyze_snaps_csv(csv_path, stage_filter=None):
    df = pd.read_csv(csv_path)
    df["stg"] = df["path"].str.extract(r"/(s\d+)_")
    if stage_filter:
        df = df[df.stg.isin(stage_filter)]
    res = {}
    for stg, g in df.groupby("stg"):
        n = len(g)
        fic = (g.n_Ic / np.maximum(1, g.n_I1_max)).values
        res[stg] = {
            "n": int(n),
            "n_I1_mean": float(g.n_I1_max.mean()),
            "n_Ic_mean": float(g.n_Ic.mean()),
            "n_Ih_mean": float(g.n_Ih.mean()),
            "f_Ic_mean": float(fic.mean()),
            "n_Q12_mean": float(g.n_Q12_max.mean()),
            "n_I0_r_int_mean": float(g.n_I0_ring_int.mean()),
            "n_I0_qt08_int_mean": float(g.n_I0_qt08_int.mean()),
            "n_I0_qt08_int_ge1": wilson_ci(int((g.n_I0_qt08_int >= 1).sum()), n),
            "n_I0_qt08_int_ge3": wilson_ci(int((g.n_I0_qt08_int >= 3).sum()), n),
            "n_I0_Q12_int_mean": float(g.n_I0_Q12_int.mean()),
            "n_I0_Q12_int_ge1": wilson_ci(int((g.n_I0_Q12_int >= 1).sum()), n),
            "inQ12_mean": float(g.n_I0_Q12_in_maxQ12.mean()),
            "inQ12_max": int(g.n_I0_Q12_in_maxQ12.max()),
            "inQ12_ge1": wilson_ci(int((g.n_I0_Q12_in_maxQ12 >= 1).sum()), n),
            "inQ12_ge2": wilson_ci(int((g.n_I0_Q12_in_maxQ12 >= 2).sum()), n),
            "inQ12_ge4": wilson_ci(int((g.n_I0_Q12_in_maxQ12 >= 4).sum()), n),
            "c0_Q12_max_ever": int(g.n_c0_Q12_max.max()),
            "c0_Q12_ge2": wilson_ci(int((g.n_c0_Q12_max >= 2).sum()), n),
            "c0_Q12_ge4": wilson_ci(int((g.n_c0_Q12_max >= 4).sum()), n),
            "c0_Q12_ge6": wilson_ci(int((g.n_c0_Q12_max >= 6).sum()), n),
            "c0_Q12_ge12": wilson_ci(int((g.n_c0_Q12_max >= 12).sum()), n),
            "c0_r_max_mean": float(g.n_c0_ring_max.mean()),
        }
    return res


def analyze_comm_csv(path, name):
    if not os.path.exists(path):
        return None
    df = pd.read_csv(path)
    df["n_dec"] = df.toB + df.toA
    df["f_Ic"] = df.n_Ic / np.maximum(1, df.n_I1)
    df["has_inQ12"] = (df.n_i0_q12_in_maxq >= 1).astype(int)
    hi = df[df.has_inQ12 == 1]
    lo = df[df.has_inQ12 == 0]
    hi2 = df[df.n_i0_q12_in_maxq >= 2]
    # Exact Fisher test on pooled shot outcomes (note: snapshots share structure, so report snap-level too!)
    t_hi_B, t_hi_A = int(hi.toB.sum()), int(hi.toA.sum())
    t_lo_B, t_lo_A = int(lo.toB.sum()), int(lo.toA.sum())
    _, fisher_p = stats.fisher_exact([[t_hi_B, t_hi_A], [t_lo_B, t_lo_A]])
    p_hi, hi_lo, hi_hi = wilson_ci(t_hi_B, t_hi_B + t_hi_A)
    p_lo, lo_lo, lo_hi = wilson_ci(t_lo_B, t_lo_B + t_lo_A)
    p_hi2, h2_lo, h2_hi = wilson_ci(int(hi2.toB.sum()), int(hi2.n_dec.sum())) if len(hi2) else [0, 0, 0]

    # Snapshot-level difference & HC1 regressions controlling for Q12 and I1!
    regs = {}
    for pred in ["n_i0_q12_in_maxq", "n_i0_q12_int", "n_i0_qt08_int", "n_i0_ring_int"]:
        if df[pred].std() < 1e-9:
            continue
        X_q = np.column_stack([np.ones(len(df)), df.n_Q12_max.values, df[pred].values])
        X_qi = np.column_stack([np.ones(len(df)), df.n_Q12_max.values, df.n_I1.values, df[pred].values])
        X_full = np.column_stack([np.ones(len(df)), df.n_Q12_max.values, df.n_I1.values, df.f_Ic.values, df[pred].values])
        regs[pred] = {
            "ctrl_Q12": ols_hc1(X_q, df.pB.values),
            "ctrl_Q12_I1": ols_hc1(X_qi, df.pB.values),
            "ctrl_Q12_I1_fIc": ols_hc1(X_full, df.pB.values),
        }
    return {
        "name": name, "n_snaps": int(len(df)), "n_shots_tot": int(df.n_dec.sum()), "n_undec": int(df.undec.sum()),
        "hi_Q12_ge1": {"n_snaps": int(len(hi)), "toB": t_hi_B, "toA": t_hi_A, "pB_wilson": [p_hi, hi_lo, hi_hi],
                       "pB_snap_mean": float(hi.pB.mean()), "Q12_mean": float(hi.n_Q12_max.mean()), "I1_mean": float(hi.n_I1.mean())},
        "hi_Q12_ge2": {"n_snaps": int(len(hi2)), "toB": int(hi2.toB.sum()), "toA": int(hi2.toA.sum()), "pB_wilson": [p_hi2, h2_lo, h2_hi]},
        "lo_Q12_eq0": {"n_snaps": int(len(lo)), "toB": t_lo_B, "toA": t_lo_A, "pB_wilson": [p_lo, lo_lo, lo_hi],
                       "pB_snap_mean": float(lo.pB.mean()), "Q12_mean": float(lo.n_Q12_max.mean()), "I1_mean": float(lo.n_I1.mean())},
        "delta_pB_pooled": float(p_hi - p_lo),
        "delta_pB_snap": float(hi.pB.mean() - lo.pB.mean()),
        "fisher_p_pooled": float(fisher_p),
        "mwu_p_snap": float(stats.mannwhitneyu(hi.pB.values, lo.pB.values, alternative="two-sided")[1]) if len(hi) and len(lo) else None,
        "welch_p_snap": float(stats.ttest_ind(hi.pB.values, lo.pB.values, equal_var=False)[1]) if len(hi) > 1 and len(lo) > 1 else None,
        "regressions": regs,
    }


def main():
    summary = {}
    # Copy compact CSVs to submission/PC-002220/data/
    copy_list = [
        "ffs_mw_200_n1k_stage_stats.csv", "ffs_mw_200_n1k_bg_segs.csv",
        "ffs_mlmw_206t_n1k_stage_stats.csv", "ffs_mlmw_206t_n1k_bg_segs.csv",
        "ffs_mlmw_206_n1k_stage_stats.csv", "ffs_mlmw_206_n1k_bg_segs.csv",
        "ffs_mlmw_196_n1k_stage_stats.csv", "ffs_mlmw_185_n1k_stage_stats.csv",
        "an_mw_200.csv", "an_mw_200_s6.csv", "an_mlmw_206t.csv", "an_mlmw_206t_s8.csv",
        "comm16_mw_committor.csv", "comm16_mlmw_committor.csv", "comm20_mlmw_s8_committor.csv",
        "sens_mw_3.3_13.csv", "sens_mw_3.5_13.csv", "sens_mw_3.7_13.csv",
        "sens_mw_3.5_11.csv", "sens_mw_3.5_12.csv",
        "sens_mlmw_s7_3.3.csv", "sens_mlmw_s7_3.5.csv", "sens_mlmw_s7_3.7.csv",
        "fss_mw_200_n2k_stage_stats.csv", "fss_mw_200_n4k_stage_stats.csv", "fss_mlmw_206_n2k_stage_stats.csv",
        "fss_mw_200_n2k_bg_segs.csv", "fss_mw_200_n4k_bg_segs.csv", "fss_mlmw_206_n2k_bg_segs.csv",
        "dt_check_mw_committor.csv",
    ]
    for fn in copy_list:
        src = os.path.join(TMP, fn)
        if os.path.exists(src):
            shutil.copy2(src, os.path.join(DATA_DIR, fn))

    # Stage stats
    summary["stages"] = {
        "mW_200_n1k": analyze_stage_csv(os.path.join(TMP, "ffs_mw_200_n1k_stage_stats.csv")),
        "MLmW_206t_n1k": analyze_stage_csv(os.path.join(TMP, "ffs_mlmw_206t_n1k_stage_stats.csv")),
    }
    for k, fn in [("mW_200_n2k", "fss_mw_200_n2k_stage_stats.csv"),
                  ("mW_200_n4k", "fss_mw_200_n4k_stage_stats.csv"),
                  ("MLmW_206_n2k", "fss_mlmw_206_n2k_stage_stats.csv")]:
        p = os.path.join(TMP, fn)
        if os.path.exists(p):
            summary["stages"][k] = analyze_stage_csv(p)

    # Snapshot Ice-0 stats
    dm = pd.concat([pd.read_csv(os.path.join(TMP, "an_mw_200.csv")),
                    pd.read_csv(os.path.join(TMP, "an_mw_200_s6.csv"))], ignore_index=True)
    dm.to_csv(os.path.join(DATA_DIR, "snaps_mw_200_all.csv"), index=False)
    dl = pd.concat([pd.read_csv(os.path.join(TMP, "an_mlmw_206t.csv")),
                    pd.read_csv(os.path.join(TMP, "sens_mlmw_s7_3.5.csv")),
                    pd.read_csv(os.path.join(TMP, "an_mlmw_206t_s8.csv"))], ignore_index=True)
    dl = dl.drop_duplicates("path")
    dl.to_csv(os.path.join(DATA_DIR, "snaps_mlmw_206t_all.csv"), index=False)
    summary["snaps"] = {
        "mW_200_n1k": analyze_snaps_csv(os.path.join(DATA_DIR, "snaps_mw_200_all.csv")),
        "MLmW_206t_n1k": analyze_snaps_csv(os.path.join(DATA_DIR, "snaps_mlmw_206t_all.csv")),
    }

    # Committor
    summary["committor"] = {}
    for k, fn in [("mW_200_comm16", "comm16_mw_committor.csv"),
                  ("MLmW_206_comm16", "comm16_mlmw_committor.csv"),
                  ("MLmW_206_s8_comm20", "comm20_mlmw_s8_committor.csv")]:
        r = analyze_comm_csv(os.path.join(TMP, fn), k)
        if r:
            summary["committor"][k] = r

    # Save exact liquid T-sweep data (from verified task-340, task-374, task-386, task-397 logs)
    liquid_eos = {
        "mW": [
            {"T": 190, "rho": 0.9824, "U": -10.9254, "I1": 7.81, "Q12": 0.06, "I0_ring": 79.8/512, "I0_qt08": 67.00/512, "I0_Q12": 0.0, "iso5": 206.6/512},
            {"T": 200, "rho": 0.9937, "U": -10.8134, "I1": 6.62, "Q12": 0.44, "I0_ring": 67.8/512, "I0_qt08": 53.12/512, "I0_Q12": 0.0, "iso5": 224.4/512},
            {"T": 205, "rho": 0.9917, "U": -10.7731, "I1": 5.31, "Q12": 0.12, "I0_ring": 71.2/512, "I0_qt08": 54.50/512, "I0_Q12": 0.0, "iso5": 228.6/512},
            {"T": 210, "rho": 1.0002, "U": -10.6295, "I1": 1.75, "Q12": 0.00, "I0_ring": 68.8/512, "I0_qt08": 49.56/512, "I0_Q12": 0.0, "iso5": 229.0/512},
            {"T": 215, "rho": 0.9949, "U": -10.6267, "I1": 2.12, "Q12": 0.00, "I0_ring": 72.1/512, "I0_qt08": 53.75/512, "I0_Q12": 0.0, "iso5": 217.3/512},
            {"T": 220, "rho": 0.9997, "U": -10.5956, "I1": 1.94, "Q12": 0.00, "I0_ring": 69.9/512, "I0_qt08": 49.06/512, "I0_Q12": 0.0, "iso5": 223.2/512},
            {"T": 230, "rho": 1.0010, "U": -10.5103, "I1": 1.38, "Q12": 0.00, "I0_ring": 67.0/512, "I0_qt08": 47.00/512, "I0_Q12": 0.0, "iso5": 226.1/512},
            {"T": 273, "rho": 1.0011, "U": -10.2118, "I1": 0.44, "Q12": 0.00, "I0_ring": 43.0/512, "I0_qt08": 24.56/512, "I0_Q12": 0.0, "iso5": 288.2/512},
        ],
        "ML-mW": [
            {"T": 200, "rho": 0.9676, "U": -10.4784, "I1": 2.19, "Q12": 0.00, "I0_ring": 78.8/512, "I0_qt08": 62.31/512, "I0_Q12": 0.0, "iso5": 200.7/512},
            {"T": 206, "rho": 0.9759, "U": -10.4209, "I1": 3.25, "Q12": 0.00, "I0_ring": 73.9/512, "I0_qt08": 58.69/512, "I0_Q12": 0.0, "iso5": 213.3/512},
            {"T": 211, "rho": 0.9779, "U": -10.3422, "I1": 2.00, "Q12": 0.00, "I0_ring": 67.1/512, "I0_qt08": 48.62/512, "I0_Q12": 0.0, "iso5": 226.8/512},
            {"T": 216, "rho": 0.9809, "U": -10.2932, "I1": 1.50, "Q12": 0.00, "I0_ring": 70.2/512, "I0_qt08": 50.38/512, "I0_Q12": 0.0, "iso5": 219.9/512},
            {"T": 221, "rho": 0.9743, "U": -10.3174, "I1": 2.81, "Q12": 0.12, "I0_ring": 67.5/512, "I0_qt08": 51.31/512, "I0_Q12": 0.0, "iso5": 224.6/512},
            {"T": 289, "rho": 0.9977, "U": -9.7935, "I1": 0.38, "Q12": 0.00, "I0_ring": 40.4/512, "I0_qt08": 22.06/512, "I0_Q12": 0.0, "iso5": 292.9/512},
            {"T": 298, "rho": 0.9956, "U": -9.7164, "I1": 0.19, "Q12": 0.00, "I0_ring": 37.6/512, "I0_qt08": 18.56/512, "I0_Q12": 0.0, "iso5": 298.2/512},
        ],
        "ML-BOP": [
            {"T": 150, "rho": 1.0005, "U": -9.2767, "I1": 1.38, "Q12": 0.25, "I0_ring": 61.0/512, "I0_qt08": 44.94/512, "I0_Q12": 0.0, "iso5": 251.1/512},
            {"T": 160, "rho": 1.0095, "U": -9.2255, "I1": 1.19, "Q12": 0.00, "I0_ring": 59.7/512, "I0_qt08": 43.06/512, "I0_Q12": 0.0, "iso5": 244.9/512},
            {"T": 170, "rho": 0.9954, "U": -9.1861, "I1": 2.00, "Q12": 0.06, "I0_ring": 56.7/512, "I0_qt08": 43.62/512, "I0_Q12": 0.0, "iso5": 263.2/512},
            {"T": 180, "rho": 1.0053, "U": -9.1278, "I1": 0.81, "Q12": 0.00, "I0_ring": 62.4/512, "I0_qt08": 47.12/512, "I0_Q12": 0.0, "iso5": 249.4/512},
            {"T": 190, "rho": 0.9993, "U": -9.0960, "I1": 0.69, "Q12": 0.06, "I0_ring": 54.1/512, "I0_qt08": 39.44/512, "I0_Q12": 0.0, "iso5": 267.5/512},
            {"T": 200, "rho": 0.9913, "U": -9.0629, "I1": 1.31, "Q12": 0.00, "I0_ring": 57.3/512, "I0_qt08": 42.81/512, "I0_Q12": 0.0, "iso5": 260.2/512},
            {"T": 205, "rho": 0.9913, "U": -9.0429, "I1": 1.44, "Q12": 0.00, "I0_ring": 48.5/512, "I0_qt08": 37.12/512, "I0_Q12": 0.0, "iso5": 282.2/512},
            {"T": 210, "rho": 1.0083, "U": -8.9876, "I1": 0.31, "Q12": 0.00, "I0_ring": 51.6/512, "I0_qt08": 37.94/512, "I0_Q12": 0.0, "iso5": 273.9/512},
            {"T": 215, "rho": 0.9986, "U": -8.9406, "I1": 0.38, "Q12": 0.00, "I0_ring": 45.6/512, "I0_qt08": 30.44/512, "I0_Q12": 0.0, "iso5": 285.3/512},
            {"T": 220, "rho": 0.9930, "U": -8.9782, "I1": 0.81, "Q12": 0.00, "I0_ring": 48.4/512, "I0_qt08": 34.25/512, "I0_Q12": 0.0, "iso5": 280.7/512},
            {"T": 230, "rho": 1.0053, "U": -8.8711, "I1": 0.75, "Q12": 0.00, "I0_ring": 44.0/512, "I0_qt08": 31.00/512, "I0_Q12": 0.0, "iso5": 291.8/512},
            {"T": 273, "rho": 0.9968, "U": -8.6333, "I1": 0.75, "Q12": 0.00, "I0_ring": 35.4/512, "I0_qt08": 21.25/512, "I0_Q12": 0.0, "iso5": 316.1/512},
        ],
    }
    summary["liquid_eos"] = liquid_eos

    # ---------------- FIGURE 1: Liquid Ice-0 false-positive hierarchy & model comparison ----------------
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.1))
    ax = axes[0]
    Tm = {"mW": 273.0, "ML-mW": 289.0, "ML-BOP": 273.0}
    cols = {"mW": "#1f77b4", "ML-mW": "#d62728", "ML-BOP": "#2ca02c"}
    for mdl in ["mW", "ML-mW", "ML-BOP"]:
        rows = liquid_eos[mdl]
        dT = [Tm[mdl] - r["T"] for r in rows]
        ax.plot(dT, [100 * r["I0_ring"] for r in rows], "-o", color=cols[mdl], ms=4, label=f"{mdl}: I0_ring (6/6)")
        ax.plot(dT, [100 * r["I0_qt08"] for r in rows], "--s", color=cols[mdl], ms=3.5, alpha=0.8, label=f"{mdl}: I0_qt08")
        ax.plot(dT, [100 * r["I0_Q12"] for r in rows], ":^", color=cols[mdl], ms=3.5, alpha=0.7)
    ax.axhline(52.1, color="#555555", ls="-.", lw=1.2, label="mW 200K: >=5/6-ring (52.1%)")
    ax.axhline(52.8, color="#8c564b", ls=":", lw=1.1, label="ML-mW 206K: >=5/6-ring (52.8%)")
    ax.set_xlabel(r"Supercooling $\Delta T = T_m - T$ (K)")
    ax.set_ylabel("Bulk liquid molecules flagged (%)")
    ax.set_title("(a) Ice-0 false-positive background (N=512, 1 bar)")
    ax.set_ylim(-2, 58)
    ax.legend(fontsize=7.0, ncol=2, loc="center right")

    ax = axes[1]
    for mdl in ["mW", "ML-mW", "ML-BOP"]:
        rows = liquid_eos[mdl]
        dT = [Tm[mdl] - r["T"] for r in rows]
        ax.plot(dT, [100 * r["I1"] / 512.0 for r in rows], "-o", color=cols[mdl], ms=4.5, label=f"{mdl} (CHILL+ I1)")
    ax.set_xlabel(r"Supercooling $\Delta T = T_m - T$ (K)")
    ax.set_ylabel("Pre-existing CHILL+ Ice-I fraction (%)")
    ax.set_title(r"(b) Pre-existing $I_1$ ordering & crystal $I_0$–$I_h$ gap")
    ax.text(0.03, 0.40,
            "Relaxed Ice-0 vs Ih (1 bar):\n"
            "  mW (210 K):     ΔH = +0.173 kcal/mol, Δρ = -3.7%\n"
            "  ML-mW (216 K):  ΔH = +0.180 kcal/mol, Δρ = -3.6%\n"
            "  ML-BOP (210 K): ΔH = +0.175 kcal/mol, Δρ = -3.3%\n"
            "Thermal Ice-0 recall: I0_Q12 = 216/216 (100%)",
            transform=ax.transAxes, fontsize=7.0,
            bbox=dict(boxstyle="round,pad=0.32", fc="#f8f8f8", ec="#cccccc", alpha=0.95))
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_validation_and_liquid_bg.png"), dpi=200)
    plt.close(fig)

    # ---------------- FIGURE 2: FFS curves, embedded I0_Q12, & interfacial enrichment ----------------
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0))
    ax = axes[0]
    mw_lams = [4, 7, 11, 16, 22, 30]
    mw_P = [1.0]
    for st in [2, 3, 4, 5, 6]:
        mw_P.append(mw_P[-1] * summary["stages"]["mW_200_n1k"][str(st)]["P"])
    ml_lams = [3, 5, 7, 10, 13, 16, 20, 25]
    ml_P = [1.0]
    for st in [2, 3, 4, 5, 6, 7, 8]:
        ml_P.append(ml_P[-1] * summary["stages"]["MLmW_206t_n1k"][str(st)]["P"])
    ax.semilogy(mw_lams, mw_P, "-o", color="#1f77b4", lw=2, label="mW 200 K (N=1000)")
    ax.semilogy(ml_lams, ml_P, "-s", color="#d62728", lw=2, label="ML-mW 206 K (N=1000)")
    # Overlay N=2000, N=4000 if available
    for key, lams_f, mk, col, lbl in [
        ("mW_200_n2k", [4, 8, 13, 20], "--^", "#4a90d9", "mW 200 K (N=2000)"),
        ("mW_200_n4k", [4, 8, 13, 20], ":v", "#0b3c6d", "mW 200 K (N=4000)"),
        ("MLmW_206_n2k", [3, 6, 10], "--D", "#ff7f0e", "ML-mW 206 K (N=2000)"),
    ]:
        if key in summary["stages"]:
            ps = [1.0]; l_ok = [lams_f[0]]
            for i_s in range(len(lams_f) - 1):
                sk = str(i_s + 2)
                if sk in summary["stages"][key] and summary["stages"][key][sk]["P"] is not None:
                    pk = summary["stages"][key][sk]["P"]
                    if pk <= 0:
                        break
                    ps.append(ps[-1] * pk)
                    l_ok.append(lams_f[i_s + 1])
            if len(l_ok) > 1:
                ax.semilogy(l_ok, ps, mk, color=col, ms=4.5, alpha=0.85, label=lbl)
    ax.set_xlabel(r"Largest $Q_{12}$ cluster size $\lambda$")
    ax.set_ylabel(r"Cumulative survival $P(\lambda \mid \lambda_1)$")
    ax.set_title("(a) Polymorph-neutral $Q_{12}$ FFS profiles")
    ax.legend(fontsize=7.3)

    ax = axes[1]
    mw_s = summary["snaps"]["mW_200_n1k"]
    ml_s = summary["snaps"]["MLmW_206t_n1k"]
    mw_x = [mw_s[k]["n_Q12_mean"] for k in sorted(mw_s)]
    mw_y1 = [100 * mw_s[k]["inQ12_ge1"][0] for k in sorted(mw_s)]
    mw_e1 = np.array([[max(0.0, 100 * (mw_s[k]["inQ12_ge1"][0] - mw_s[k]["inQ12_ge1"][1])),
                       max(0.0, 100 * (mw_s[k]["inQ12_ge1"][2] - mw_s[k]["inQ12_ge1"][0]))] for k in sorted(mw_s)]).T
    ml_x = [ml_s[k]["n_Q12_mean"] for k in sorted(ml_s)]
    ml_y1 = [100 * ml_s[k]["inQ12_ge1"][0] for k in sorted(ml_s)]
    ml_e1 = np.array([[max(0.0, 100 * (ml_s[k]["inQ12_ge1"][0] - ml_s[k]["inQ12_ge1"][1])),
                       max(0.0, 100 * (ml_s[k]["inQ12_ge1"][2] - ml_s[k]["inQ12_ge1"][0]))] for k in sorted(ml_s)]).T
    ax.errorbar(mw_x, mw_y1, yerr=mw_e1, fmt="-o", color="#1f77b4", capsize=3, label=r"mW (109.5°): $I_{0,Q12}\geq 1$")
    ax.errorbar(ml_x, ml_y1, yerr=ml_e1, fmt="-s", color="#d62728", capsize=3, label=r"ML-mW (106.2°): $I_{0,Q12}\geq 1$")
    ax.plot(mw_x, [100 * mw_s[k]["inQ12_ge2"][0] for k in sorted(mw_s)], "--o", color="#1f77b4", ms=3.5, alpha=0.75, label=r"mW: $\geq 2$")
    ax.plot(ml_x, [100 * ml_s[k]["inQ12_ge2"][0] for k in sorted(ml_s)], "--s", color="#d62728", ms=3.5, alpha=0.75, label=r"ML-mW: $\geq 2$")
    ax.plot(mw_x, [100 * mw_s[k]["c0_Q12_ge6"][0] for k in sorted(mw_s)], ":k", lw=1.3, label=r"Both: $n_{0,Q12}\geq 6$ (0%)")
    ax.set_xlabel(r"Mean $Q_{12}$ nucleus size")
    ax.set_ylabel("Snapshots containing motif (%)")
    ax.set_title(r"(b) Embedded crystalline $I_{0,Q12}$ (Wilson 95% CI)")
    ax.set_ylim(-3, 75)
    ax.legend(fontsize=7.3)

    ax = axes[2]
    cats = ["I0_ring\n(6/6)", "I0_qt08\n(q_tet≥0.8)", "iso_5ring\n(mixed)"]
    mw_es = [summary["stages"]["mW_200_n1k"]["5"]["esurf_ring"],
             summary["stages"]["mW_200_n1k"]["5"]["esurf_qt08"],
             summary["stages"]["mW_200_n1k"]["5"]["esurf_iso5"]]
    ml_es = [summary["stages"]["MLmW_206t_n1k"]["7"]["esurf_ring"],
             summary["stages"]["MLmW_206t_n1k"]["7"]["esurf_qt08"],
             summary["stages"]["MLmW_206t_n1k"]["7"]["esurf_iso5"]]
    xp = np.arange(len(cats)); w = 0.34
    ax.bar(xp - w/2, [e[0] for e in mw_es], w, color="#1f77b4",
           yerr=np.array([[max(0.0, e[0]-e[1]), max(0.0, e[2]-e[0])] for e in mw_es]).T, capsize=3, label="mW 200 K (S5)")
    ax.bar(xp + w/2, [e[0] for e in ml_es], w, color="#d62728",
           yerr=np.array([[max(0.0, e[0]-e[1]), max(0.0, e[2]-e[0])] for e in ml_es]).T, capsize=3, label="ML-mW 206 K (S7)")
    ax.axhline(1.0, color="k", ls="--", lw=1.0, label="Bulk random (1.0)")
    ax.set_xticks(xp); ax.set_xticklabels(cats)
    ax.set_ylabel(r"Interfacial enrichment $E_{\mathrm{surf}}$")
    ax.set_title(r"(c) $I_1$ surface enrichment vs bulk liquid")
    ax.set_ylim(0, 2.7)
    ax.legend(fontsize=7.3)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_ffs_and_pathway_contrast.png"), dpi=200)
    plt.close(fig)

    # ---------------- FIGURE 3: Committor shooting & r_hb / q12_min sensitivity ----------------
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.1))
    ax = axes[0]
    cm_mw = os.path.join(TMP, "comm16_mw_committor.csv")
    cm_ml = os.path.join(TMP, "comm20_mlmw_s8_committor.csv")
    if os.path.exists(cm_mw):
        dmc = pd.read_csv(cm_mw)
        for flag, mk, col, lbl in [(0, "o", "#1f77b4", "mW: inQ12=0"), (1, "D", "#0b3c6d", "mW: inQ12≥1")]:
            sub = dmc[(dmc.n_i0_q12_in_maxq >= 1).astype(int) == flag]
            ax.errorbar(sub.n_I1, sub.pB, yerr=sub.pB_se, fmt=mk, color=col, capsize=2.5, ms=6, alpha=0.85, label=lbl)
        s17 = dmc[dmc.path.str.contains("s6_17")]
        if len(s17):
            ax.annotate("s6_17 (inQ12=5)", (s17.n_I1.values[0], s17.pB.values[0]),
                        xytext=(s17.n_I1.values[0] - 4.0, 0.12), arrowprops=dict(arrowstyle="->", lw=0.8), fontsize=7.5)
    if os.path.exists(cm_ml):
        dlc = pd.read_csv(cm_ml)
        for flag, mk, col, lbl in [(0, "s", "#ff7f0e", "ML-mW s8: inQ12=0"), (1, "^", "#d62728", "ML-mW s8: inQ12≥1")]:
            sub = dlc[(dlc.n_i0_q12_in_maxq >= 1).astype(int) == flag]
            ax.errorbar(sub.n_I1, sub.pB, yerr=sub.pB_se, fmt=mk, color=col, capsize=2.5, ms=6, alpha=0.85, label=lbl)
    ax.set_xlabel(r"CHILL+ Ice-I core size $n_{I_1,\max}$")
    ax.set_ylabel(r"Committor $p_B$")
    ax.set_title("(a) Committor shooting (matched $Q_{12}$ pairs)")
    ax.set_ylim(-0.05, 0.85)
    if os.path.exists(cm_mw):
        s29 = dmc[dmc.path.str.contains("s6_29")]
        if len(s29):
            ax.annotate("s6_29 (inQ12=0)", (s29.n_I1.values[0], s29.pB.values[0]),
                        xytext=(s29.n_I1.values[0] - 8.0, 0.68), arrowprops=dict(arrowstyle="->", lw=0.8), fontsize=7.5)
    ax.legend(fontsize=7.3, loc="upper left")

    ax = axes[1]
    # Pooled committor comparison bar chart with Wilson 95% CI
    labels_b, vals_b, err_b, cols_b = [], [], [], []
    for key, lbl in [("mW_200_comm16", "mW 200K\n(16x16)"), ("MLmW_206_s8_comm20", "ML-mW s8\n(20x32)")]:
        if key not in summary["committor"]:
            continue
        cr = summary["committor"][key]
        for subk, subl, c in [("lo_Q12_eq0", "inQ12=0", "#4a90d9"),
                              ("hi_Q12_ge1", "inQ12≥1", "#d62728"),
                              ("hi_Q12_ge2", "inQ12≥2", "#7f0000")]:
            w = cr[subk]["pB_wilson"]
            labels_b.append(f"{lbl}\n{subl}")
            vals_b.append(w[0])
            err_b.append([max(0.0, w[0] - w[1]), max(0.0, w[2] - w[0])])
            cols_b.append(c)
    if vals_b:
        xb = np.arange(len(vals_b))
        ax.bar(xb, vals_b, color=cols_b, yerr=np.array(err_b).T, capsize=3, alpha=0.88)
        ax.set_xticks(xb); ax.set_xticklabels(labels_b, fontsize=7.5)
        ax.set_ylabel(r"Pooled committor $p_B$ (Wilson 95% CI)")
        ax.set_title("(b) Does embedded $I_{0,Q12}$ promote freezing?")
        ax.set_ylim(0, max(vals_b) + 0.08)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_committor_and_sensitivity.png"), dpi=200)
    plt.close(fig)

    with open(os.path.join(DATA_DIR, "summary_pc002220.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("Saved summary_pc002220.json and 3 figures.")


if __name__ == "__main__":
    main()

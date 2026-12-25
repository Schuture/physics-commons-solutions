#!/usr/bin/env python3
"""Statistical analysis & figure generator for PC-002220 (mW & ML-BOP Ice-0 nucleation)."""
import argparse
import glob
import json
import math
import os
import re
import numpy as np
import pandas as pd
from scipy import stats


def wilson_ci(k, n, z=1.959963984540054):
    if n <= 0:
        return (0.0, 0.0, 0.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return (p, max(0.0, center - half), min(1.0, center + half))


def cluster_boot_ci(vals, clusters, n_boot=4000, seed=0):
    vals = np.asarray(vals, dtype=float)
    clusters = np.asarray(clusters)
    uniq = np.unique(clusters)
    n_c = len(uniq)
    if n_c == 0:
        return (np.nan, np.nan, np.nan, 0)
    mean_obs = float(np.mean(vals))
    if n_c == 1:
        return (mean_obs, mean_obs, mean_obs, 1)
    by_c = [vals[clusters == u] for u in uniq]
    sums = np.array([a.sum() for a in by_c])
    cnts = np.array([len(a) for a in by_c], dtype=float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n_c, size=(n_boot, n_c))
    boot = sums[idx].sum(axis=1) / cnts[idx].sum(axis=1)
    lo, hi = np.percentile(boot, [2.5, 97.5])
    return (mean_obs, float(lo), float(hi), int(n_c))


def boot_mean_ci(vals, n_boot=4000, seed=0):
    vals = np.asarray(vals, dtype=float)
    vals = vals[np.isfinite(vals)]
    if len(vals) == 0:
        return (np.nan, np.nan, np.nan)
    if len(vals) == 1:
        return (float(vals[0]), float(vals[0]), float(vals[0]))
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(vals), size=(n_boot, len(vals)))
    boot = vals[idx].mean(axis=1)
    lo, hi = np.percentile(boot, [2.5, 97.5])
    return (float(vals.mean()), float(lo), float(hi))


def parse_ffs_log(log_path):
    res = {"stages": []}
    if not os.path.exists(log_path):
        return res
    txt = open(log_path).read()
    m0 = re.search(
        r"FFS_S0 (\S+) rc=(\S+) N=(\d+) T=([0-9.]+) lamA=(\d+) lam1=(\d+): "
        r"N0=(\d+) tA=([0-9.]+) ps V=([0-9.]+) A\^3 Phi0=([0-9.eE+-]+)",
        txt,
    )
    if m0:
        res["model"] = m0.group(1)
        res["rc"] = m0.group(2)
        res["N"] = int(m0.group(3))
        res["T"] = float(m0.group(4))
        res["lamA"] = int(m0.group(5))
        res["lam1"] = int(m0.group(6))
        res["N0"] = int(m0.group(7))
        res["tA_ps"] = float(m0.group(8))
        res["V_A3"] = float(m0.group(9))
        res["Phi0"] = float(m0.group(10))
    for ms in re.finditer(
        r"FFS_S(\d+) \S+ lam=(\d+)->(\d+): succ=(\d+)/(\d+) P=([0-9.]+) \(cum J=([0-9.eE+-]+)",
        txt,
    ):
        res["stages"].append({
            "stage": int(ms.group(1)),
            "lam_from": int(ms.group(2)),
            "lam_to": int(ms.group(3)),
            "succ": int(ms.group(4)),
            "shots": int(ms.group(5)),
            "P": float(ms.group(6)),
            "J_cum": float(ms.group(7)),
        })
    md = re.search(r"FFS_DONE \S+ N=\d+ T=[0-9.]+ J=([0-9.eE+-]+) m\^-3 s\^-1 \(rel_se=([0-9.]+)\)", txt)
    if md:
        res["J"] = float(md.group(1))
        res["J_rel_se"] = float(md.group(2))
    return res


def analyze_ffs_run(pref, log_path=None):
    out = {"prefix": pref}
    if log_path is None:
        log_path = pref + ".log"
    out["ffs_meta"] = parse_ffs_log(log_path)

    paths_f = pref + "_paths.csv"
    if os.path.exists(paths_f):
        df = pd.read_csv(paths_f)
        out["n_paths"] = int(len(df))
        out["n_roots"] = int(df["root_id"].nunique()) if len(df) else 0
        if len(df):
            roots = df["root_id"].values
            pf = {}
            for col, nmins in [
                ("max_c0_ring", [2, 3, 4, 6, 8, 12, 16, 24]),
                ("max_c0_ring_nonI1", [2, 4, 6, 8, 12, 16]),
                ("max_c0_qt08", [2, 3, 4, 6, 8, 12, 16]),
                ("max_c0_4a", [1, 2, 3, 4, 6]),
                ("max_c0_q12", [1, 2, 3, 4, 6, 8, 12]),
                ("max_c0_q12_pre", [1, 2, 3, 4]),
                ("max_c0_q12_i1eq0", [1, 2, 3]),
                ("max_i0_ring_int", [1, 3, 6, 10]),
                ("max_i0_qt08_int", [1, 3, 6, 10]),
                ("max_i0_4a_int", [1, 2, 4]),
                ("max_i0_q12_int", [1, 2, 4]),
                ("max_i0_q12_in_maxq", [1, 2, 4, 6]),
            ]:
                if col not in df.columns:
                    continue
                pf[col] = {}
                for nm in nmins:
                    ind = (df[col].values >= nm).astype(float)
                    k = int(ind.sum())
                    p, wlo, whi = wilson_ci(k, len(df))
                    cm, clo, chi, nc = cluster_boot_ci(ind, roots, n_boot=3000, seed=nm)
                    pf[col][str(nm)] = {
                        "k": k, "n": int(len(df)), "p": p,
                        "wilson_lo": wlo, "wilson_hi": whi,
                        "clust_lo": clo, "clust_hi": chi, "n_roots": nc,
                    }
            out["path_fractions"] = pf
            # Surface enrichment along reactive paths
            es = {}
            for ec in ["esurf_ring", "esurf_qt08", "esurf_q12", "esurf_iso5"]:
                if ec in df.columns:
                    vals = df[ec].values
                    cm, clo, chi, nc = cluster_boot_ci(vals, roots, n_boot=3000, seed=7)
                    es[ec] = {"mean": cm, "clust_lo": clo, "clust_hi": chi, "n_roots": nc}
            out["esurf_paths"] = es
            # End polymorph balance
            if "n_Ic_end" in df.columns and "n_Ih_end" in df.columns:
                tot = df["n_Ic_end"] + df["n_Ih_end"]
                valid = tot > 0
                if valid.any():
                    fic = (df.loc[valid, "n_Ic_end"] / tot[valid]).values
                    cm, clo, chi, nc = cluster_boot_ci(fic, roots[valid], n_boot=3000, seed=13)
                    out["f_Ic_end"] = {"mean": cm, "clust_lo": clo, "clust_hi": chi}
            # Time ordering of I0_Q12 >= 1 relative to I1_max >= 10
            if "dt_q12_1_i10" in df.columns:
                valid = df["dt_q12_1_i10"].values < 1e8
                out["q12_before_i10"] = {
                    "n_both": int(valid.sum()),
                    "n_before": int((df.loc[valid, "dt_q12_1_i10"] < 0).sum()),
                    "median_dt_ps": float(np.median(df.loc[valid, "dt_q12_1_i10"])) if valid.any() else None,
                }

    # Duration-matched Stage-1 vs A-basin background comparison
    stg_f = pref + "_stage_stats.csv"
    bg_f = pref + "_bg_segs.csv"
    if os.path.exists(stg_f):
        ds = pd.read_csv(stg_f)
        out["stage_branch_diff"] = {}
        for stg in sorted(ds["stage"].unique()):
            sub = ds[ds["stage"] == stg]
            if stg == 1:
                continue
            s1 = sub[sub["succ"] == 1]
            s0 = sub[sub["succ"] == 0]
            if len(s1) >= 3 and len(s0) >= 3:
                row = {"n_succ": int(len(s1)), "n_fail": int(len(s0))}
                for col in ["max_c0_q12", "max_c0_qt08", "max_i0_ring_int", "max_i0_qt08_int", "max_i0_q12_int", "esurf_ring", "esurf_qt08", "esurf_iso5"]:
                    if col not in sub.columns:
                        continue
                    v1 = s1[col].values
                    v0 = s0[col].values
                    if "esurf" in col:
                        v1 = v1[s1["n_esurf_obs"].values > 0]
                        v0 = v0[s0["n_esurf_obs"].values > 0]
                    if len(v1) >= 3 and len(v0) >= 3:
                        u, pv = stats.mannwhitneyu(v1, v0, alternative="two-sided")
                        row[col] = {
                            "mean_succ": float(v1.mean()),
                            "mean_fail": float(v0.mean()),
                            "diff": float(v1.mean() - v0.mean()),
                            "mwu_p": float(pv),
                        }
                out["stage_branch_diff"][str(int(stg))] = row

        if os.path.exists(bg_f):
            db = pd.read_csv(bg_f)
            s1 = ds[ds["stage"] == 1]
            if len(s1) and len(db):
                # Also create duration-matched subsample of bg_segs closest to median n_obs of stage 1
                med_obs = float(s1["n_obs"].median()) if "n_obs" in s1.columns else None
                cmp_res = {"n_cross": int(len(s1)), "n_bg": int(len(db))}
                if med_obs is not None and "n_obs" in db.columns:
                    cmp_res["s1_med_nobs"] = med_obs
                    cmp_res["bg_med_nobs"] = float(db["n_obs"].median())
                for col in ["max_c0_ring", "max_c0_qt08", "max_c0_4a", "max_c0_q12"]:
                    v1 = s1[col].values
                    v0 = db[col].values
                    _, pv = stats.mannwhitneyu(v1, v0, alternative="two-sided")
                    cmp_res[col] = {
                        "cross_mean": float(v1.mean()),
                        "bg_mean": float(v0.mean()),
                        "diff": float(v1.mean() - v0.mean()),
                        "mwu_p": float(pv),
                    }
                    if col == "max_c0_q12":
                        cmp_res["cross_q12_ge1"] = float((v1 >= 1).mean())
                        cmp_res["bg_q12_ge1"] = float((v0 >= 1).mean())
                out["s1_vs_bg"] = cmp_res
    return out


def analyze_committor(csv_path):
    if not os.path.exists(csv_path):
        return {}
    df = pd.read_csv(csv_path)
    df["n_dec"] = df["toB"] + df["toA"]
    df = df[df["n_dec"] > 0].copy()
    if len(df) == 0:
        return {}
    df["f_Ic"] = df["n_Ic"] / np.maximum(1, df["n_I1"])
    res = {"file": csv_path, "n_snaps": int(len(df)), "n_shots_med": int(df["n_dec"].median()),
           "n_undec_tot": int(df["undec"].sum()), "pB_range": [float(df["pB"].min()), float(df["pB"].max())]}

    # OLS with HC1 robust SE: pB ~ 1 + n_I1 + n_I1_surf + f_Ic + X
    def ols_hc1(X, y):
        n, p = X.shape
        if n <= p + 2:
            return None
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        resid = y - X @ beta
        xtx_inv = np.linalg.pinv(X.T @ X)
        meat = X.T @ (np.diag(resid ** 2) @ X)
        cov = (n / (n - p)) * xtx_inv @ meat @ xtx_inv
        se = np.sqrt(np.maximum(0.0, np.diag(cov)))
        tstat = np.divide(beta, se, out=np.zeros_like(beta), where=se > 1e-12)
        pval = 2.0 * stats.t.sf(np.abs(tstat), df=n - p)
        return {"beta": beta.tolist(), "se": se.tolist(), "t": tstat.tolist(), "p": pval.tolist()}

    # Transition-window subset (exclude saturated snaps where pB is stuck at 0 or 1 unless checking all)
    res["regressions_all"] = {}
    res["regressions_ctrl_surf"] = {}
    for pred in ["n_i0_ring_int", "n_i0_qt08_int", "n_i0_4a_int", "n_i0_q12_int", "n_c0_q12_max", "n_c0_ring_max"]:
        if pred not in df.columns or df[pred].std() < 1e-9:
            continue
        X1 = np.column_stack([np.ones(len(df)), df["n_I1"].values, df[pred].values])
        r1 = ols_hc1(X1, df["pB"].values)
        if r1:
            res["regressions_all"][pred] = {
                "slope": r1["beta"][2], "se": r1["se"][2], "p": r1["p"][2],
                "slope_nI1": r1["beta"][1], "x_mean": float(df[pred].mean()), "x_std": float(df[pred].std()),
            }
        X2 = np.column_stack([np.ones(len(df)), df["n_I1"].values, df["n_I1_surf"].values, df["f_Ic"].values, df[pred].values])
        r2 = ols_hc1(X2, df["pB"].values)
        if r2:
            res["regressions_ctrl_surf"][pred] = {
                "slope": r2["beta"][4], "se": r2["se"][4], "p": r2["p"][4],
                "slope_nI1": r2["beta"][1], "slope_surf": r2["beta"][2], "slope_fIc": r2["beta"][3],
            }

    # Matched narrow n_I1 bins (by stage, since FFS snapshots sit at exact lam_k!)
    bins = []
    if "stage" in df.columns:
        for stg, grp in df.groupby("stage"):
            if len(grp) < 6:
                continue
            for pred, thr in [("n_i0_qt08_int", None), ("n_i0_ring_int", None), ("n_i0_q12_int", 1)]:
                if pred not in grp.columns:
                    continue
                if thr is None:
                    med = float(grp[pred].median())
                    hi = grp[grp[pred] > med]
                    lo = grp[grp[pred] <= med]
                    label = f"{pred}>{med:.0f} vs <= {med:.0f}"
                else:
                    hi = grp[grp[pred] >= thr]
                    lo = grp[grp[pred] < thr]
                    label = f"{pred}>={thr} vs <{thr}"
                if len(hi) >= 2 and len(lo) >= 2:
                    m_hi, lo_hi, hi_hi = boot_mean_ci(hi["pB"].values, seed=1)
                    m_lo, lo_lo, hi_lo = boot_mean_ci(lo["pB"].values, seed=2)
                    se_diff = math.sqrt(hi["pB"].var(ddof=1) / len(hi) + lo["pB"].var(ddof=1) / len(lo))
                    bins.append({
                        "stage": int(stg), "nI1_range": [int(grp["n_I1"].min()), int(grp["n_I1"].max())],
                        "pred": pred, "split": label,
                        "n_hi": int(len(hi)), "n_lo": int(len(lo)),
                        "pB_hi": m_hi, "pB_lo": m_lo,
                        "delta_pB": m_hi - m_lo, "se_diff": se_diff,
                        "nI1_hi_mean": float(hi["n_I1"].mean()), "nI1_lo_mean": float(lo["n_I1"].mean()),
                    })
    res["matched_bins"] = bins
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ffs", nargs="*", default=[])
    ap.add_argument("--comm", nargs="*", default=[])
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    summary = {"ffs": {}, "committor": {}}
    for p in args.ffs:
        name = os.path.basename(p)
        summary["ffs"][name] = analyze_ffs_run(p)
    for c in args.comm:
        name = os.path.basename(c)
        summary["committor"][name] = analyze_committor(c)
    with open(args.out, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()

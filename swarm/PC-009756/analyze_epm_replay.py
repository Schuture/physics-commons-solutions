#!/usr/bin/env python3
"""
Analyze independent post-yield replay runs (epm2d_replay.c), post-yield noise
amplitude (lw) sweeps, and strictly unloaded Eshelby-nucleus precursors
(epm2d_unloaded_nuclei.c) against the original EPM failure strains.

Outputs:
  - results/epm_replay_forecast.csv          (19 ensembles across N, dist, l0 at lw=0.02)
  - results/epm_replay_lw_sweep.csv          (lw in {0.005..0.200} at N=128, l0=0.060, 0.075)
  - results/epm_unloaded_nuclei_forecast.csv (strict 5-fold CV for static unloaded Eshelby nuclei)
  - results/epm_horizon_forecast.csv         (pre-failure step horizon K_pre in {0..40})
"""
import glob
import os
import re
import sys
import numpy as np
import pandas as pd
from scipy import stats
from analyze_epm_deep import cv_forecast_full


def direct_r2(y, yhat):
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    return 1.0 - ss_res / max(ss_tot, 1e-18)


def boot_ci(y, yhat, fn, n_boot=1000, seed=123):
    rng = np.random.default_rng(seed)
    n = len(y)
    vals = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        idx = rng.integers(0, n, n)
        vals[b] = fn(y[idx], yhat[idx])
    lo, hi = np.quantile(vals, [0.025, 0.975])
    return float(lo), float(hi)


def bayes_r2_from_pair(y1, y2):
    v = float(np.var(y1))
    mse_half = 0.5 * float(np.mean((y1 - y2) ** 2))
    return 1.0 - mse_half / max(v, 1e-18)


def analyze_replays(epm_data_dir, res_dir):
    replay_files = sorted(glob.glob(os.path.join(epm_data_dir, "replay_N*.csv")))
    if not replay_files:
        print(f"No replay_N*.csv files found in {epm_data_dir}")
        return

    fdf_path = os.path.join(res_dir, "epm_forecast_deep.csv")
    fdf = pd.read_csv(fdf_path) if os.path.exists(fdf_path) else None

    dist_map = {0: "Gauss", 1: "Beta", 2: "Weibull"}
    rows = []
    for rf in replay_files:
        base = os.path.basename(rf)
        tag = base.replace("replay_", "epm_").replace(".csv", "")
        sf = os.path.join(epm_data_dir, f"{tag}_summary.csv")
        if not os.path.exists(sf):
            raise FileNotFoundError(f"Missing summary CSV {sf} for {rf}")
        orig = pd.read_csv(sf)
        rep = pd.read_csv(rf)
        m = orig[["sample", "seed", "gam_f", "np_before_f", "f_fail_in_1st"]].merge(
            rep, on=["sample", "seed"], how="inner"
        )
        if len(m) != len(orig):
            raise RuntimeError(f"Row mismatch for {tag}: orig={len(orig)}, merged={len(m)}")

        chk = m[m["gam_f_orig_check"] > 0]
        max_chk = float(np.max(np.abs(chk["gam_f"] - chk["gam_f_orig_check"]))) if len(chk) > 0 else np.nan
        if np.isfinite(max_chk) and max_chk > 1e-6:
            raise RuntimeError(f"Original replay check mismatch for {tag}: max_diff={max_chk}")

        y = m["gam_f"].values.astype(float)
        yr = m["gam_f_rerun"].values.astype(float)
        yd = m["gam_f_det0"].values.astype(float)

        N = int(m["N"].iloc[0])
        dist_id = int(m["dist"].iloc[0])
        dname = dist_map[dist_id]
        l0 = float(m["l0"].iloc[0])

        r2_re = direct_r2(y, yr)
        r2_re_lo, r2_re_hi = boot_ci(y, yr, direct_r2)
        r2_ba = bayes_r2_from_pair(y, yr)
        r2_ba_lo, r2_ba_hi = boot_ci(y, yr, bayes_r2_from_pair)
        rp = float(stats.pearsonr(y, yr).statistic)
        rs = float(stats.spearmanr(y, yr).statistic)
        mae_re = float(np.mean(np.abs(y - yr)))
        rmse_re = float(np.sqrt(np.mean((y - yr) ** 2)))
        frac_1e4 = float(np.mean(np.abs(y - yr) < 1e-4))

        mb = (y < 0.90) & (yr < 0.90)
        n_brittle = int(np.sum(mb))
        if n_brittle >= 10:
            r2_re_b = direct_r2(y[mb], yr[mb])
            rp_b = float(stats.pearsonr(y[mb], yr[mb]).statistic)
            rs_b = float(stats.spearmanr(y[mb], yr[mb]).statistic)
        else:
            r2_re_b = rp_b = rs_b = np.nan

        if dist_id != 2 and np.all(yd > 0):
            r2_det = direct_r2(y, yd)
            r2_det_lo, r2_det_hi = boot_ci(y, yd, direct_r2)
            r_det_p = float(stats.pearsonr(y, yd).statistic)
            bias_det = float(np.mean(yd - y))
        else:
            r2_det = r2_det_lo = r2_det_hi = r_det_p = bias_det = np.nan

        best_u_model = ""
        best_u_r2 = np.nan
        best_all_model = ""
        best_all_r2 = np.nan
        if fdf is not None:
            sub = fdf[fdf["tag"] == tag]
            if len(sub) > 0:
                ba = sub.sort_values("r2", ascending=False).iloc[0]
                best_all_model = str(ba["model"])
                best_all_r2 = float(ba["r2"])
                su = sub[sub["kind"] == "unloaded"]
                if len(su) > 0:
                    bu = su.sort_values("r2", ascending=False).iloc[0]
                    best_u_model = str(bu["model"])
                    best_u_r2 = float(bu["r2"])

        rows.append(
            dict(
                tag=tag,
                N=N,
                dist=dname,
                l0=l0,
                n=len(y),
                n_orig_verified=int(len(chk)),
                max_orig_check_diff=max_chk,
                f_1st=float(m["f_fail_in_1st"].mean()),
                np_bf_mean=float(m["np_before_f"].mean()),
                gam_f_mean=float(np.mean(y)),
                gam_f_std=float(np.std(y)),
                r2_rerun=r2_re,
                r2_rerun_lo=r2_re_lo,
                r2_rerun_hi=r2_re_hi,
                r_pearson=rp,
                rho_spearman=rs,
                r2_bayes_est=r2_ba,
                r2_bayes_lo=r2_ba_lo,
                r2_bayes_hi=r2_ba_hi,
                r2_det0=r2_det,
                r2_det0_lo=r2_det_lo,
                r2_det0_hi=r2_det_hi,
                r_det0_pearson=r_det_p,
                bias_det0=bias_det,
                mae_rerun=mae_re,
                rmse_rerun=rmse_re,
                frac_match_1e4=frac_1e4,
                n_brittle_pair=n_brittle,
                r2_rerun_brittle=r2_re_b,
                r_pearson_brittle=rp_b,
                rho_spearman_brittle=rs_b,
                best_unloaded_model=best_u_model,
                best_unloaded_r2=best_u_r2,
                best_overall_model=best_all_model,
                best_overall_r2=best_all_r2,
            )
        )

    out = pd.DataFrame(rows).sort_values(["dist", "N", "l0"]).reset_index(drop=True)
    out_path = os.path.join(res_dir, "epm_replay_forecast.csv")
    out.to_csv(out_path, index=False)
    print(f"Wrote {out_path} ({len(out)} ensembles)")
    cols = [
        "dist", "N", "l0", "n", "r2_rerun", "r2_rerun_lo", "r2_rerun_hi",
        "r_pearson", "r2_bayes_est", "r2_det0", "best_unloaded_r2", "best_overall_r2"
    ]
    print(out[cols].to_string(index=False))


def analyze_lw_sweep(epm_data_dir, res_dir):
    lw_files = sorted(glob.glob(os.path.join(epm_data_dir, "replay_lw_N128_G_*.csv")))
    if not lw_files:
        return
    rows = []
    # Include baseline lw=0.020 from standard replay files
    for l0_str in ["0.060", "0.075"]:
        sf = os.path.join(epm_data_dir, f"epm_N128_G_l{l0_str}_summary.csv")
        rf = os.path.join(epm_data_dir, f"replay_N128_G_l{l0_str}.csv")
        if os.path.exists(sf) and os.path.exists(rf):
            o = pd.read_csv(sf)
            r = pd.read_csv(rf)
            m = o[["sample", "gam_f"]].merge(r, on="sample")
            y = m["gam_f"].values.astype(float)
            yr = m["gam_f_rerun"].values.astype(float)
            yd = m["gam_f_det0"].values.astype(float)
            r2 = direct_r2(y, yr)
            lo, hi = boot_ci(y, yr, direct_r2)
            rows.append(dict(
                N=128, dist="Gauss", l0=float(l0_str), lw=0.020, n=len(y),
                r2_rerun=r2, r2_rerun_lo=lo, r2_rerun_hi=hi,
                r_pearson=float(stats.pearsonr(y, yr).statistic),
                rho_spearman=float(stats.spearmanr(y, yr).statistic),
                r2_bayes_est=bayes_r2_from_pair(y, yr),
                r2_det0=direct_r2(y, yd),
            ))
    pat = re.compile(r"replay_lw_N(\d+)_G_l([0-9.]+)_lw([0-9.]+)\.csv$")
    for lf in lw_files:
        mt = pat.search(os.path.basename(lf))
        if not mt:
            continue
        N = int(mt.group(1))
        l0 = float(mt.group(2))
        lw = float(mt.group(3))
        r = pd.read_csv(lf)
        y = r["gam_f_orig_check"].values.astype(float)
        yr = r["gam_f_rerun"].values.astype(float)
        yd = r["gam_f_det0"].values.astype(float)
        r2 = direct_r2(y, yr)
        lo, hi = boot_ci(y, yr, direct_r2)
        rows.append(dict(
            N=N, dist="Gauss", l0=l0, lw=lw, n=len(y),
            r2_rerun=r2, r2_rerun_lo=lo, r2_rerun_hi=hi,
            r_pearson=float(stats.pearsonr(y, yr).statistic),
            rho_spearman=float(stats.spearmanr(y, yr).statistic),
            r2_bayes_est=bayes_r2_from_pair(y, yr),
            r2_det0=direct_r2(y, yd),
        ))
    out = pd.DataFrame(rows).sort_values(["l0", "lw"]).reset_index(drop=True)
    out_path = os.path.join(res_dir, "epm_replay_lw_sweep.csv")
    out.to_csv(out_path, index=False)
    print(f"\nWrote {out_path} ({len(out)} rows)")
    print(out[["l0", "lw", "n", "r2_rerun", "r2_rerun_lo", "r2_rerun_hi", "r_pearson", "r2_bayes_est", "r2_det0"]].to_string(index=False))


def analyze_unloaded_nuclei(epm_data_dir, res_dir):
    nuc_files = sorted(glob.glob(os.path.join(epm_data_dir, "nuc_N128_G_l*.csv")))
    if not nuc_files:
        return
    rows = []
    for nf in nuc_files:
        base = os.path.basename(nf)
        tag = base.replace("nuc_", "epm_").replace(".csv", "")
        sf = os.path.join(epm_data_dir, f"{tag}_summary.csv")
        if not os.path.exists(sf):
            continue
        orig = pd.read_csv(sf)
        nuc = pd.read_csv(nf)
        m = orig[["sample", "seed", "gam_f"]].merge(nuc, on=["sample", "seed"])
        l0 = float(m["l0"].iloc[0])
        N = int(m["N"].iloc[0])
        for col in ["g1d_k2", "g1d_k4", "g1d_k8", "g1d_span", "g2d_k2", "g2d_k4", "g2d_k16", "g2d_span"]:
            m[col] = m[col].replace(-1.0, np.nan)
        for feat in ["g1d_k2", "g1d_k4", "g1d_span", "g2d_span"]:
            res = cv_forecast_full(m, [feat], "gam_f", model_kind="linear")
            if res is None:
                continue
            v = m[feat].notna()
            y = m.loc[v, "gam_f"].values.astype(float)
            x = m.loc[v, feat].values.astype(float)
            res.update(
                tag=tag, N=N, dist="Gauss", l0=l0, model=feat,
                r_pearson_raw=float(stats.pearsonr(y, x).statistic),
                bias_raw=float(np.mean(x - y)),
                r2_direct_0param=direct_r2(y, x),
                n_missing=int((~v).sum()),
            )
            rows.append(res)
    out = pd.DataFrame(rows).sort_values(["l0", "model"]).reset_index(drop=True)
    out_path = os.path.join(res_dir, "epm_unloaded_nuclei_forecast.csv")
    out.to_csv(out_path, index=False)
    print(f"\nWrote {out_path} ({len(out)} rows)")
    sub = out[out["model"].isin(["g1d_k4", "g2d_span"])]
    print(sub[["l0", "model", "n", "r2", "r2_lo", "r2_hi", "rho", "bias_raw"]].to_string(index=False))


def analyze_horizon(epm_data_dir, res_dir):
    h_files = sorted(glob.glob(os.path.join(epm_data_dir, "horizon_N128_G_l*.csv")))
    if not h_files:
        return
    rows = []
    for hf in h_files:
        base = os.path.basename(hf)
        tag = base.replace("horizon_", "epm_").replace(".csv", "")
        sf = os.path.join(epm_data_dir, f"{tag}_summary.csv")
        if not os.path.exists(sf):
            continue
        orig = pd.read_csv(sf)
        hor = pd.read_csv(hf)
        m = orig[["sample", "seed", "gam_f", "n_steps_before_f"]].merge(hor, on=["sample", "seed"])
        l0 = float(m["l0"].iloc[0])
        for K in [0, 1, 2, 5, 10, 20, 40]:
            col = f"g_K{K}"
            m[col] = m[col].replace(-1.0, np.nan)
            r_all = cv_forecast_full(m, [col], "gam_f", model_kind="linear")
            sub = m[m["n_steps_before_f"] >= K].copy()
            r_unf = cv_forecast_full(sub, [col], "gam_f", model_kind="linear") if len(sub) >= 35 else None
            v = m[col].notna()
            y = m.loc[v, "gam_f"].values.astype(float)
            x = m.loc[v, col].values.astype(float)
            rows.append(dict(
                tag=tag, N=128, dist="Gauss", l0=l0, K_pre=K,
                n_all=len(m),
                r2_all_cv=r_all["r2"] if r_all else np.nan,
                r2_all_0param=direct_r2(y, x),
                bias_all=float(np.mean(x - y)),
                n_unfailed_orig=len(sub),
                r2_unfailed_cv=r_unf["r2"] if r_unf else np.nan,
                median_steps_bf=float(m["n_steps_before_f"].median()),
            ))
    out = pd.DataFrame(rows).sort_values(["l0", "K_pre"]).reset_index(drop=True)
    out_path = os.path.join(res_dir, "epm_horizon_forecast.csv")
    out.to_csv(out_path, index=False)
    print(f"\nWrote {out_path} ({len(out)} rows)")
    print(out[["l0", "K_pre", "r2_all_cv", "r2_all_0param", "bias_all", "n_unfailed_orig", "r2_unfailed_cv"]].to_string(index=False))


def main(epm_data_dir, res_dir):
    os.makedirs(res_dir, exist_ok=True)
    analyze_replays(epm_data_dir, res_dir)
    analyze_lw_sweep(epm_data_dir, res_dir)
    analyze_unloaded_nuclei(epm_data_dir, res_dir)
    analyze_horizon(epm_data_dir, res_dir)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

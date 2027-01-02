#!/usr/bin/env python3
"""
compile_results.py
Self-contained analysis and aggregation script for PC-004613:
  Fluid mechanism of directed-percolation criticality in planar Waleffe flow.

Modes:
  python3 compile_results.py --offline  # reads strictly from data/ and rg_derivation.json, reproduces results_summary.json
"""
import argparse
import glob
import json
import math
import os
import re
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")

DP2D_DELTA = 0.4505
DP2D_BETA = 0.5834


def autocorr_times(t: np.ndarray, x: np.ndarray):
    if len(x) < 10 or np.std(x) < 1e-14:
        return {"tau_1e": None, "tau_int": None}
    dt_s = float(t[1] - t[0])
    xc = x - np.mean(x)
    ac = np.correlate(xc, xc, mode="full")[len(xc) - 1:]
    ac /= ac[0]
    z = np.where(ac <= 0)[0]
    cut = int(z[0]) if len(z) > 0 else len(ac) // 4
    tau_int = float(dt_s * (0.5 + np.sum(ac[1:cut])))
    e1 = np.where(ac <= math.exp(-1.0))[0]
    tau_1e = float(dt_s * e1[0]) if len(e1) > 0 else None
    return {"tau_1e": tau_1e, "tau_int": tau_int}


def analyze_waleffe_run(tag: str) -> dict:
    sum_p = os.path.join(DATA_DIR, f"{tag}_summary.json")
    ts_p = os.path.join(DATA_DIR, f"{tag}_ts.csv")
    km_p = os.path.join(DATA_DIR, f"{tag}_km.csv")
    sp_p = os.path.join(DATA_DIR, f"{tag}_spec.csv")
    if not os.path.exists(sum_p):
        return None
    d = json.load(open(sum_p))
    out = dict(d)
    out["tag"] = tag
    if os.path.exists(ts_p):
        ts = pd.read_csv(ts_p)
        t_burn = float(d.get("t_burn", 150.0))
        sub = ts[ts["t"] >= t_burn] if len(ts[ts["t"] >= t_burn]) >= 10 else ts
        out["t_max"] = float(ts["t"].max())
        out["n_ts"] = int(len(ts))
        out["Ep_init"] = float(ts["E_pert"].iloc[0])
        out["Ep_ts_mean"] = float(sub["E_pert"].mean())
        out["Ep_ts_std"] = float(sub["E_pert"].std())
        out["Eu0_ts_mean"] = float(sub["E_u0"].mean())
        out["Ft01_mean"] = float(sub["Ft_01"].mean())
        out["Ft01_std"] = float(sub["Ft_01"].std())
        out["Ft01_first_half"] = float(sub["Ft_01"].iloc[:len(sub)//2].mean())
        out["Ft01_second_half"] = float(sub["Ft_01"].iloc[len(sub)//2:].mean())
        out["Ep_first_half"] = float(sub["E_pert"].iloc[:len(sub)//2].mean())
        out["Ep_second_half"] = float(sub["E_pert"].iloc[len(sub)//2:].mean())
        out["autocorr_Ep"] = autocorr_times(sub["t"].values, sub["E_pert"].values)
        out["autocorr_Ft"] = autocorr_times(sub["t"].values, sub["Ft_01"].values)
    if os.path.exists(sp_p):
        sp = pd.read_csv(sp_p)
        sp_pos = sp[sp["k"] > 0]
        if len(sp_pos) >= 3:
            out["spec_lowk"] = {
                "k1": float(sp_pos["k"].iloc[0]),
                "Eu0_k1": float(sp_pos["E_u0"].iloc[0]),
                "Sq_k1": float(sp_pos["S_q"].iloc[0]),
                "Sres_k1": float(sp_pos["S_res"].iloc[0]),
                "Eu0_over_Sq_k1": float(sp_pos["E_u0"].iloc[0] / max(sp_pos["S_q"].iloc[0], 1e-30)),
                "k2": float(sp_pos["k"].iloc[1]),
                "Eu0_k2": float(sp_pos["E_u0"].iloc[1]),
                "Sres_ratio_k8_k1": float(sp_pos["S_res"].iloc[min(7, len(sp_pos)-1)] / max(sp_pos["S_res"].iloc[0], 1e-30)),
            }
    if os.path.exists(km_p):
        km = pd.read_csv(km_p)
        km_fits = []
        for (ell, dtau), g in km.groupby(["ell", "dtau"]):
            gp = g[(g["count"] >= 200) & (g["q_mean"] > 1e-4) & (g["M2_var"] > 0)].copy()
            if len(gp) < 5:
                continue
            q_lo = gp["q_mean"].quantile(0.05)
            q_hi = gp["q_mean"].quantile(0.65)
            gf = gp[(gp["q_mean"] >= q_lo) & (gp["q_mean"] <= q_hi)]
            if len(gf) < 4:
                gf = gp
            lx = np.log(gf["q_mean"].values)
            ly = np.log(gf["M2_var"].values)
            slope, intercept = np.polyfit(lx, ly, 1)
            resid = ly - (slope * lx + intercept)
            se_slope = float(math.sqrt(np.sum(resid**2) / max(len(lx) - 2, 1) / max(np.sum((lx - lx.mean())**2), 1e-30)))
            r2 = float(np.corrcoef(lx, ly)[0, 1]**2)
            lx_a = np.log(gp["q_mean"].values)
            ly_a = np.log(gp["M2_var"].values)
            slope_all, _ = np.polyfit(lx_a, ly_a, 1)
            q_arr = gp["q_mean"].values
            m1_arr = gp["M1"].values
            X = np.column_stack([q_arr, -q_arr**2])
            coef, *_ = np.linalg.lstsq(X, m1_arr, rcond=None)
            g_front = gp[(gp["q_mean"] >= 3e-4) & (gp["q_mean"] <= 1.5e-2)]
            g_core = gp[gp["q_mean"] >= 0.035]
            D_front = float(np.average(g_front["D_eff_est"], weights=g_front["count"])) if len(g_front) >= 2 else None
            D_front_std = float(g_front["D_eff_est"].std()) if len(g_front) >= 2 else None
            D_core = float(np.average(g_core["D_eff_est"], weights=g_core["count"])) if len(g_core) >= 1 else None
            D_all = float(np.average(gp["D_eff_est"], weights=gp["count"]))
            q_star = float(coef[0] / coef[1]) if coef[1] > 1e-9 else None
            km_fits.append({
                "ell": float(ell),
                "dtau": float(dtau),
                "n_bins": int(len(gp)),
                "short_lag_alpha_subsat": float(slope),
                "alpha_se": se_slope,
                "alpha_r2": r2,
                "alpha_full": float(slope_all),
                "M2_prefactor": float(math.exp(intercept)),
                "M2_prefactor_over_dtau": float(math.exp(intercept) / float(dtau)),
                "r_eff": float(coef[0]),
                "u_eff": float(coef[1]),
                "q_star": q_star,
                "D_front": D_front,
                "D_front_std": D_front_std,
                "D_core": D_core,
                "D_all": D_all,
                "note": "Short-lag dtau<=8 is ballistic (Var(dq) ~ dtau^2), NOT a diffusive white-noise regime; see lag_scaling_and_noise_separation.",
            })
        out["km_fits"] = km_fits
    return out


def _summarize_patch_subset(re_list, seed_filter_fn, horizon=300.0):
    rows = []
    for re_val in re_list:
        files = sorted(glob.glob(os.path.join(DATA_DIR, f"patch_Re{re_val}_s*_ts.csv")),
                       key=lambda p: int(re.search(r"_s(\d+)_ts\.csv$", p).group(1)))
        surv = 0
        decays = []
        ft0_list, ft_end_list, ep_end_list, growth_list, surv_ft_end = [], [], [], [], []
        n = 0
        for f in files:
            s_idx = int(re.search(r"_s(\d+)_ts\.csv$", f).group(1))
            if not seed_filter_fn(re_val, s_idx):
                continue
            sp = f.replace("_ts.csv", "_summary.json")
            assert os.path.exists(sp), f"Missing summary JSON for {f}; incomplete run!"
            meta = json.load(open(sp))
            df = pd.read_csv(f)
            t_end = float(df["t"].iloc[-1])
            t_target = float(meta["t_total"])
            assert t_end >= t_target - 1e-6 and t_target >= horizon - 1e-6, (
                f"Incomplete patch run {f}: t_end={t_end}, t_total={t_target}, horizon={horizon}"
            )
            n += 1
            ft0_list.append(float(df["Ft_01"].iloc[0]))
            ft_end_list.append(float(df["Ft_01"].iloc[-1]))
            ep_end_list.append(float(df["E_pert"].iloc[-1]))
            if float(df["E_pert"].iloc[-1]) > 1e-4:
                surv += 1
                surv_ft_end.append(float(df["Ft_01"].iloc[-1]))
                sub = df[(df["t"] >= 50.0) & (df["t"] <= 250.0)]
                if len(sub) >= 5:
                    sl, _ = np.polyfit(sub["t"].values, sub["Ft_01"].values, 1)
                    growth_list.append(float(sl))
            else:
                below = df[df["E_pert"] < 1e-4]
                assert len(below) > 0, f"Decayed run {f} never crossed 1e-4"
                decays.append(float(below["t"].iloc[0]))
        if n == 0:
            continue
        n_dec = len(decays)
        T_tot = float(sum(decays) + surv * horizon)
        lam_d = float(n_dec / T_tot) if T_tot > 0 else 0.0
        lam_d_se = float(math.sqrt(n_dec) / T_tot) if T_tot > 0 else 0.0
        rows.append({
            "Re": re_val,
            "n_seeds": n,
            "n_survived": surv,
            "surv_frac": float(surv / n),
            "n_decayed": n_dec,
            "t_horizon": float(horizon),
            "mean_decay_t": float(np.mean(decays)) if decays else None,
            "max_decay_t": float(np.max(decays)) if decays else None,
            "decay_times": [round(x, 1) for x in decays],
            "lambda_d": lam_d,
            "lambda_d_se": lam_d_se,
            "Ft0_mean": float(np.mean(ft0_list)),
            "Ft_end_mean": float(np.mean(ft_end_list)),
            "surv_Ft_end_min": float(min(surv_ft_end)) if surv_ft_end else None,
            "surv_Ft_end_max": float(max(surv_ft_end)) if surv_ft_end else None,
            "Ep_end_mean": float(np.mean(ep_end_list)),
            "dFt_dt_surv": float(np.mean(growth_list)) if growth_list else None,
        })
    return rows


def analyze_patches() -> dict:
    re_list = [60, 64, 68, 72, 76, 80, 84]
    # Primary expanded balanced ensemble: 32 complete seeds/Re (224 runs, s1..s32)
    p32 = _summarize_patch_subset(re_list, lambda r, s: 1 <= s <= 32)
    # Completed balanced 8-seed/Re ensemble (56 runs, s1..s8, with Re84 s7 completed and s8 added)
    p8 = _summarize_patch_subset(re_list, lambda r, s: 1 <= s <= 8)
    # Exact original 55-run indices with Re84 s7 completed to t=300
    p55 = _summarize_patch_subset(re_list, lambda r, s: (1 <= s <= 7) if r == 84 else (1 <= s <= 8))
    # Exact original 54 complete runs excluding the originally truncated Re84 s7
    p54 = _summarize_patch_subset(re_list, lambda r, s: (1 <= s <= 6) if r == 84 else (1 <= s <= 8))
    # Horizon T=600 & 4x-area L=96 patch sensitivity checks
    sens = []
    for f in sorted(glob.glob(os.path.join(DATA_DIR, "L48_T600_*_ts.csv")) + glob.glob(os.path.join(DATA_DIR, "L96_T300_*_ts.csv"))):
        sp = f.replace("_ts.csv", "_summary.json")
        meta = json.load(open(sp))
        df = pd.read_csv(f)
        assert df["t"].iloc[-1] >= meta["t_total"] - 1e-6, f"Incomplete sensitivity run {f}"
        sens.append({
            "run": os.path.basename(f).replace("_ts.csv", ""),
            "L": meta["Lx"], "N": meta["Nx"], "Re": meta["Re"], "t_total": meta["t_total"],
            "Ep_end": float(df["E_pert"].iloc[-1]), "Ft_end": float(df["Ft_01"].iloc[-1]),
            "survived": bool(float(df["E_pert"].iloc[-1]) > 1e-4),
        })
    return {
        "balanced_32seeds_224runs": p32,
        "balanced_8seeds_56runs": p8,
        "orig_55_with_Re84_s7_completed": p55,
        "orig_54_excluding_Re84_s7": p54,
        "horizon_and_domain_sensitivity": sens,
        "drop_ratio_Re60_to_Re84_32seeds": p32[0]["lambda_d"] / p32[-1]["lambda_d"],
        "drop_ratio_Re60_to_Re84_8seeds": p8[0]["lambda_d"] / p8[-1]["lambda_d"],
        "drop_ratio_Re60_to_Re84_orig54_excl_s7": p54[0]["lambda_d"] / p54[-1]["lambda_d"],
    }


def analyze_lag_scaling() -> dict:
    out = {}
    for key, fname in [
        ("wf_L80_Re74_long", "wf_L80_Re74_long_lags.json"),
        ("wf_L80_Re77_long", "wf_L80_Re77_long_lags.json"),
        ("wf_L128_N192_Re75_long", "wf_L128_N192_Re75_long_lags.json"),
        ("wf_L80_Re74_2field_u1", "wf_L80_Re74_2field_u1.json"),
        ("wf_L128_Re74_2field_u1", "wf_L128_Re74_2field_u1.json"),
        ("wf_area_Re74_q01", "wf_area_Re74_q01.json"),
        ("wf_area_Re74_q005", "wf_area_Re74_q005.json"),
        ("rft_area_ctrl", "rft_area_ctrl.json"),
        ("rft_ctrl_r380_dt1", "rft_ctrl_r380_lags.json"),
        ("rft_ctrl_r380_dt02", "rft_fine_dt02_lags.json"),
        ("deep_diagnostics", "deep_diagnostics.json"),
        ("synthetic_sde_controls", "synthetic_sde_controls.json"),
    ]:
        p = os.path.join(DATA_DIR, fname)
        if os.path.exists(p):
            out[key] = json.load(open(p))
    return out


def fit_rft_curve(path: str, tmin: float = 40.0, tmax: float = 500.0) -> dict:
    df = pd.read_csv(path)
    t_max = float(df["t"].max())
    t_hi = min(tmax, t_max)
    sub = df[(df["t"] >= tmin) & (df["t"] <= t_hi) & (df["q_mean"] > 1e-7)]
    if len(sub) >= 10:
        lt = np.log(sub["t"].values)
        lq = np.log(sub["q_mean"].values)
        sl, ic = np.polyfit(lt, lq, 1)
        resid = lq - (sl * lt + ic)
        se = float(math.sqrt(np.sum(resid**2) / max(len(lt) - 2, 1) / max(np.sum((lt - lt.mean())**2), 1e-30)))
        c2, c1, c0 = np.polyfit(lt, lq, 2)
        mid = tmin * math.sqrt(t_hi / tmin)
        s1 = sub[sub["t"] <= mid]
        s2 = sub[sub["t"] >= mid]
        d_early = float(-np.polyfit(np.log(s1["t"]), np.log(s1["q_mean"]), 1)[0]) if len(s1) >= 5 else None
        d_late = float(-np.polyfit(np.log(s2["t"]), np.log(s2["q_mean"]), 1)[0]) if len(s2) >= 5 else None
        delta_est = float(-sl)
        curv = float(c2)
    else:
        delta_est, se, curv, d_early, d_late = None, None, None, None, None
    tail = df[df["t"] >= 0.8 * t_max]
    return {
        "file": os.path.basename(path),
        "t_max": t_max,
        "delta": delta_est,
        "delta_se": se,
        "delta_early": d_early,
        "delta_late": d_late,
        "loglog_curv": curv,
        "q_late": float(tail["q_mean"].mean()),
        "q_end": float(df["q_mean"].iloc[-1]),
        "q_se_end": float(df["q_se"].iloc[-1]),
        "act_late": float(tail["active_frac"].mean()),
        "Eu0_late": float(tail["E_u0"].mean()),
        "Eu0_end": float(df["E_u0"].iloc[-1]),
    }


def analyze_rft() -> dict:
    scan = []
    for f in sorted(glob.glob(os.path.join(DATA_DIR, "rft2_L256_r*.csv"))):
        rval = float(os.path.basename(f).split("_r")[1].replace(".csv", ""))
        rec = fit_rft_curve(f, tmin=40.0, tmax=550.0)
        rec["r"] = rval
        scan.append(rec)
    scan.sort(key=lambda x: x["r"])

    cand = [x for x in scan if x["delta"] is not None and 0.350 <= x["r"] <= 0.370]
    best_crit = min(cand, key=lambda x: abs(x["loglog_curv"])) if cand else None
    rc_est = best_crit["r"] if best_crit else 0.361

    beta_fits = {}
    for rc_try in [0.356, 0.360, 0.361]:
        sup = [x for x in scan if x["r"] >= rc_try + 0.004 and x["q_late"] > 5e-3]
        if len(sup) >= 3:
            lx = np.log(np.array([x["r"] - rc_try for x in sup]))
            ly = np.log(np.array([x["q_late"] for x in sup]))
            b, ic = np.polyfit(lx, ly, 1)
            resid = ly - (b * lx + ic)
            se = float(math.sqrt(np.sum(resid**2) / max(len(lx) - 2, 1) / max(np.sum((lx - lx.mean())**2), 1e-30)))
            r2 = float(np.corrcoef(lx, ly)[0, 1]**2)
            beta_fits[f"rc={rc_try:.3f}"] = {"beta": float(b), "beta_se": se, "R2": r2, "n_pts": len(sup), "r_vals": [x["r"] for x in sup]}

    conv = {}
    for label, pat, tmax in [
        ("L128_dt02", "rft3_L128_r*.csv", 550.0),
        ("L512_dt02", "rft3_L512_r*.csv", 480.0),
        ("L256_dt01", "rft3_dt01_r*.csv", 480.0),
    ]:
        arr = []
        for f in sorted(glob.glob(os.path.join(DATA_DIR, pat))):
            rval = float(os.path.basename(f).split("_r")[1].replace(".csv", ""))
            rec = fit_rft_curve(f, tmin=40.0, tmax=tmax)
            rec["r"] = rval
            arr.append(rec)
        arr.sort(key=lambda x: x["r"])
        conv[label] = arr

    flow = {}
    for label, pat in [
        ("cflow4_a001", "rft3_flow4_a001_r*.csv"),
        ("cflow4_a000", "rft3_flow4_a000_r*.csv"),
        ("cflow2_a001", "rft3_flow2_a001_r*.csv"),
        ("cflow2_a000", "rft3_flow2_a000_r*.csv"),
    ]:
        arr = []
        for f in sorted(glob.glob(os.path.join(DATA_DIR, pat))):
            rval = float(os.path.basename(f).split("_r")[1].replace(".csv", ""))
            rec = fit_rft_curve(f, tmin=40.0, tmax=480.0)
            rec["r"] = rval
            arr.append(rec)
        arr.sort(key=lambda x: x["r"])
        flow[label] = arr

    return {
        "dp2d_exact": {"delta": DP2D_DELTA, "beta": DP2D_BETA},
        "rc_est": rc_est,
        "best_crit_L256": best_crit,
        "L256_scan": scan,
        "beta_fits": beta_fits,
        "convergence": conv,
        "coupled_flow": flow,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--offline", action="store_true", help="Read strictly from data/")
    args = ap.parse_args()

    rg = json.load(open(os.path.join(HERE, "rg_derivation.json")))
    laminar_txt = os.path.join(DATA_DIR, "laminar_T200.txt")
    laminar_lines = open(laminar_txt).read().strip().splitlines() if os.path.exists(laminar_txt) else []

    waleffe_runs = {}
    tags = [
        "wf_L80_Re66", "wf_L80_Re70", "wf_L80_Re72", "wf_L80_Re74",
        "wf_L80_Re77", "wf_L80_Re80", "wf_L80_Re74_a0zero", "wf_L128_N256_Re74",
        "wf_L80_Re74_long", "wf_L80_Re77_long", "wf_L128_N192_Re75_long",
        "conv_Re80_N96_dt025", "conv2_Re80_N128_dt025", "conv2_Re80_N128_dt0125", "conv2_Re80_N192_dt020",
    ]
    for tag in tags:
        rec = analyze_waleffe_run(tag)
        if rec is not None:
            waleffe_runs[tag] = rec

    baro_comp = {}
    if "wf_L80_Re74" in waleffe_runs and "wf_L80_Re74_a0zero" in waleffe_runs:
        r1 = waleffe_runs["wf_L80_Re74"]
        r0 = waleffe_runs["wf_L80_Re74_a0zero"]
        bm = rg["Re74_benchmark"]
        baro_comp = {
            "Re": 74.0, "L": 80.0,
            "Dz_viscous": bm["Dz_viscous"],
            "D_shear": bm["D_shear"],
            "Dx_eff": bm["Dx_eff"],
            "k_star_theta0_streamwise": bm["k_star_theta0_streamwise"],
            "k_star_theta45_diagonal": bm["k_star_theta45_diagonal"],
            "k_star_theta90_spanwise_kx0": bm["k_star_theta90_spanwise_kx0"],
            "linear_energy_ratio_k11_exact": bm["linear_energy_ratio_k11_exact"],
            "linear_energy_ratio_k11_lead": bm["linear_energy_ratio_k11_lead"],
            "Ft_a001": r1["Ft_mean"], "Ft_a000": r0["Ft_mean"],
            "Ep_a001": r1["Ep_mean"], "Ep_a000": r0["Ep_mean"],
            "Eu0_a001": r1["Eu0_mean"], "Eu0_a000": r0["Eu0_mean"],
            "Eu0_total_ratio": r0["Eu0_mean"] / r1["Eu0_mean"],
            "Eu0_k1_ratio": r0["spec_lowk"]["Eu0_k1"] / r1["spec_lowk"]["Eu0_k1"],
            "Eu0_over_Sq_k1_a001": r1["spec_lowk"]["Eu0_over_Sq_k1"],
            "Eu0_over_Sq_k1_a000": r0["spec_lowk"]["Eu0_over_Sq_k1"],
            "transfer_ratio_k1": r0["spec_lowk"]["Eu0_over_Sq_k1"] / r1["spec_lowk"]["Eu0_over_Sq_k1"],
            "linear_response_note": (
                "With +d_x u0 and +d_x w0 restored, static linear response at k=(0.0785,0.0785) predicts "
                "only 1.30x energy change on setting alpha_0=0 (since D_x*kx^2 ~ 0.071 >> alpha_0=0.01); "
                "the observed 2.73x shell-averaged E_u0(k1) increase reflects nonlinear/mixed-mode effects "
                "(higher Ft, nonlinearly forced kx=0 modes where shear dispersion vanishes, depleted mean shear)."
            ),
        }
        mode_p = os.path.join(DATA_DIR, "mode_L80_Re74_T2200_summary.json")
        if os.path.exists(mode_p):
            ms = json.load(open(mode_p))
            p_block = ms.get("pooled_2seeds", ms)
            m1, m0 = p_block["alpha0_001"], p_block["alpha0_000"]
            baro_comp["mode_resolved_T2200"] = ms
            baro_comp["mode_resolved_T2200_pooled_ratios"] = {
                "seeds": p_block.get("seeds", [42]),
                "shell1_Eu0_ratio": m0["shell1_Eu0"] / m1["shell1_Eu0"],
                "shell1_transfer_ratio": m0["shell1_Eu0_over_Sq"] / m1["shell1_Eu0_over_Sq"],
                "k11_Eu0_ratio": m0["modes"]["(1,1)"]["Eu0"] / m1["modes"]["(1,1)"]["Eu0"],
                "k11_transfer_ratio": m0["modes"]["(1,1)"]["Eu0_over_Sq"] / m1["modes"]["(1,1)"]["Eu0_over_Sq"],
                "k12_transfer_ratio": m0["modes"]["(1,2)"]["Eu0_over_Sq"] / m1["modes"]["(1,2)"]["Eu0_over_Sq"],
                "k01_Eu0_ratio": m0["modes"]["(0,1)"]["Eu0"] / m1["modes"]["(0,1)"]["Eu0"],
                "k01_transfer_ratio": m0["modes"]["(0,1)"]["Eu0_over_Sq"] / m1["modes"]["(0,1)"]["Eu0_over_Sq"],
                "anisotropy_12_over_21_Eu0_a001": m1["modes"]["(1,2)"]["Eu0"] / m1["modes"]["(2,1)"]["Eu0"],
                "anisotropy_12_over_21_Eu0_a000": m0["modes"]["(1,2)"]["Eu0"] / m0["modes"]["(2,1)"]["Eu0"],
                "anisotropy_12_over_21_transfer_a001": m1["modes"]["(1,2)"]["Eu0_over_Sq"] / m1["modes"]["(2,1)"]["Eu0_over_Sq"],
                "anisotropy_12_over_21_transfer_a000": m0["modes"]["(1,2)"]["Eu0_over_Sq"] / m0["modes"]["(2,1)"]["Eu0_over_Sq"],
                "u1_mean_a001": m1["u1_mean"],
                "u1_mean_a000": m0["u1_mean"],
            }

    patch_analysis = analyze_patches()
    lag_analysis = analyze_lag_scaling()
    rft = analyze_rft()

    summary = {
        "problem_id": "PC-004613",
        "rg_derivation": rg,
        "validation_benchmarks": {
            "inviscid_energy_32sq_T2": {"dt_0.005_rel_err": 1.059e-9, "dt_0.0025_rel_err": 2.645e-10, "ratio_O_dt2": 4.004},
            "rft_deterministic_logistic_T5": {"dt_0.02_rel_err": 2.139e-3, "dt_0.01_rel_err": 1.070e-3, "ratio_O_dt1": 1.999},
            "laminar_absorbing_T200": laminar_lines,
        },
        "waleffe_runs": waleffe_runs,
        "barotropic_comparison_Re74": baro_comp,
        "isolated_patches": patch_analysis["balanced_32seeds_224runs"],
        "isolated_patches_variants": patch_analysis,
        "lag_scaling_and_noise_separation": lag_analysis,
        "rft_dp_analysis": rft,
    }

    # Strict mathematical, data-integrity, and physical assertions
    assert rg["div0_residual"] == "0"
    assert rg["div1_residual"] == "0"
    assert abs(rg["Re74_benchmark"]["D_shear"] - 11.5358) < 1e-3
    assert abs(rg["Re74_benchmark"]["Dz_viscous"] - 1.0 / 74.0) < 1e-6
    assert abs(rg["Re74_benchmark"]["k_star_theta45_diagonal"] - 0.04159) < 1e-4
    assert abs(rg["Re74_benchmark"]["linear_energy_ratio_k11_exact"] - 1.3013) < 1e-3
    assert rg["galerkin_matrix_dispersion_check"]["max_eigenvalue_err"] < 1e-14
    if "mode_resolved_T2200_pooled_ratios" in baro_comp:
        mr = baro_comp["mode_resolved_T2200_pooled_ratios"]
        assert 1.0 <= mr["k11_transfer_ratio"] <= 1.5
        assert mr["k01_Eu0_ratio"] > 4.0
        assert mr["anisotropy_12_over_21_transfer_a001"] > 7.0
        assert mr["anisotropy_12_over_21_transfer_a000"] > 12.0
        ms_full = baro_comp["mode_resolved_T2200"]
        for src in (ms_full, ms_full.get("seed45", {})):
            for label in ("alpha0_001", "alpha0_000"):
                if label in src and "coherence" in src[label]:
                    for mk, cv in src[label]["coherence"].items():
                        assert cv["corr_psi0_q_re"] * cv["sgn_kx_kz"] > 0.4, f"Sign mismatch on {label} {mk}"
    assert rg["rg_dims_d2"]["u_DP_and_Gamma1_DP"] == 1.0
    assert rg["rg_dims_d2"]["Gamma2_multiplicative_q2"] == 0.0
    assert rg["rg_dims_d2"]["g_adv_a0_gt_0"] == -1.0
    assert rg["rg_dims_d2"]["g_adv_a0_eq_0_static"] == 1.0
    assert rg["rg_dims_d2"]["g_adv_a0_eq_0_dynamic"] == 1.0
    assert waleffe_runs["wf_L80_Re72"]["Ft_mean"] < 1e-4
    assert waleffe_runs["wf_L80_Re74"]["Ft_mean"] > 0.5
    assert baro_comp["Eu0_k1_ratio"] > 2.0

    # Patch data completeness assertions (every single patch run must finish to T=300)
    assert len(patch_analysis["balanced_32seeds_224runs"]) == 7
    assert all(r["n_seeds"] == 32 for r in patch_analysis["balanced_32seeds_224runs"])
    assert all(r["n_seeds"] == 8 for r in patch_analysis["balanced_8seeds_56runs"])
    assert abs(patch_analysis["orig_54_excluding_Re84_s7"][-1]["lambda_d"] - 4.5714e-3) < 1e-5

    # Lag-scaling / noise-separation assertions
    if "wf_L80_Re74_long" in lag_analysis:
        ell6 = lag_analysis["wf_L80_Re74_long"]["by_ell"]["6.0"]
        lags_map = {r["dtau"]: r for r in ell6["lags"]}
        assert lags_map[2.0]["gamma_raw_q4e2"] > 1.95
        assert lags_map[8.0]["gamma_raw_q4e2"] > 1.85
        assert ell6["r2_full"] < 0.05
        assert min(ell6["ac_R_sample"]) < -0.10
    if "rft_ctrl_r380_dt02" in lag_analysis:
        r6 = lag_analysis["rft_ctrl_r380_dt02"]["by_ell"]["6.0"]
        for row in r6["lags"]:
            if 0.4 <= row["dtau"] <= 9.6:
                assert 0.94 <= row["gamma_W_total"] <= 1.06
    if "synthetic_sde_controls" in lag_analysis:
        sc = lag_analysis["synthetic_sde_controls"]
        assert 0.95 <= sc["white_alpha1"]["lags"][0]["alpha"] <= 1.05
        assert 0.95 <= sc["white_alpha1"]["lags"][1]["gamma_lag"] <= 1.05
        assert 1.95 <= sc["white_alpha2"]["lags"][0]["alpha"] <= 2.05
        assert 0.95 <= sc["white_alpha2"]["lags"][1]["gamma_lag"] <= 1.05
        assert sc["colored_tau10_alpha2"]["lags"][1]["gamma_lag"] > 1.90

    out_path = os.path.join(HERE, "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)

    print("\n=== PC-004613 REVISED SUMMARY ===")
    print("Isolated Patches (32 complete seeds/Re, 224 runs, T=300):")
    for p in patch_analysis["balanced_32seeds_224runs"]:
        print(f"  Re={p['Re']:2d}: surv={p['n_survived']:2d}/{p['n_seeds']} ({p['surv_frac']:.3f}) "
              f"mean_t_dec={p['mean_decay_t']:5.1f} lam_d={p['lambda_d']:.4e}+/-{p['lambda_d_se']:.2e}")
    print("Isolated Patches (8 completed seeds/Re, 56 runs, T=300):")
    for p in patch_analysis["balanced_8seeds_56runs"]:
        print(f"  Re={p['Re']:2d}: surv={p['n_survived']:2d}/{p['n_seeds']} ({p['surv_frac']:.3f}) "
              f"lam_d={p['lambda_d']:.4e}+/-{p['lambda_d_se']:.2e}")
    print(f"  (Original 54 complete runs excluding truncated Re84 s7: Re=84 lam_d={patch_analysis['orig_54_excluding_Re84_s7'][-1]['lambda_d']:.4e})")
    if "wf_L80_Re74_long" in lag_analysis:
        e6 = lag_analysis["wf_L80_Re74_long"]["by_ell"]["6.0"]
        print(f"\nLag Scaling & Noise Separation (wf_L80_Re74_long, ell=6.0, T=2000):")
        print(f"  Det-RHS R^2={e6['r2_full']:.4f}, tau_q(1/e)={e6['tau_q']['tau_1e']}, tau_R(1/e)={e6['tau_R']['tau_1e']}, min(ac_R)={min(e6['ac_R_sample']):.3f}")
        for r in e6["lags"]:
            if r["dtau"] in (2.0, 4.0, 8.0, 16.0, 32.0, 48.0, 64.0, 96.0, 128.0, 192.0):
                print(f"  dtau={r['dtau']:5.1f}: alpha_raw={r['fit_raw_subsat']['alpha']:.3f} g_rawC={r['gamma_raw_q4e2']:.2f} g_raw5={r['gamma_raw_q5e3']:.2f} g_Wtot={r['gamma_W_total']:.2f}")
    print(f"\nWrote {out_path} cleanly.")


if __name__ == "__main__":
    main()

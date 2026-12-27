#!/usr/bin/env python3
"""
compile_results.py
Self-contained analysis and aggregation script for PC-004613:
  Fluid mechanism of directed-percolation criticality in planar Waleffe flow.

Modes:
  python3 compile_results.py            # stages compact data from .tmp/PC-004613/ -> data/ and computes results_summary.json
  python3 compile_results.py --offline  # reads strictly from data/ and rg_derivation.json, reproduces results_summary.json
"""
import argparse
import glob
import json
import math
import os
import shutil
import sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
TMP_DEFAULT = os.path.abspath(os.path.join(HERE, "..", "..", ".tmp", "PC-004613"))

DP2D_DELTA = 0.4505
DP2D_BETA = 0.5834


def stage_data(tmp_dir: str) -> None:
    os.makedirs(DATA_DIR, exist_ok=True)
    patterns = [
        "wf_L80_Re66_*", "wf_L80_Re70_*", "wf_L80_Re72_*", "wf_L80_Re74_*",
        "wf_L80_Re77_*", "wf_L80_Re80_*", "wf_L80_Re74_a0zero_*",
        "wf_L128_N256_Re74_*",
        "conv_Re80_N96_dt025_*", "conv2_Re80_N128_dt025_*",
        "conv2_Re80_N128_dt0125_*", "conv2_Re80_N192_dt020_*",
        "patch_Re*_ts.csv", "patch_Re*_summary.json",
        "rft2_L256_r*.csv", "rft3_L128_r*.csv", "rft3_L512_r*.csv",
        "rft3_dt01_r*.csv", "rft3_flow*.csv",
        "laminar_T200.txt",
    ]
    copied = 0
    for pat in patterns:
        for src in sorted(glob.glob(os.path.join(tmp_dir, pat))):
            dst = os.path.join(DATA_DIR, os.path.basename(src))
            shutil.copy2(src, dst)
            copied += 1
    print(f"Staged {copied} compact data files into {DATA_DIR}")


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
            # Sub-saturation range for clean power law M2_var = C * q^alpha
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
            # Full-range fit
            lx_a = np.log(gp["q_mean"].values)
            ly_a = np.log(gp["M2_var"].values)
            slope_all, _ = np.polyfit(lx_a, ly_a, 1)
            # Logistic drift fit M1 = r_eff * q - u_eff * q^2
            q_arr = gp["q_mean"].values
            m1_arr = gp["M1"].values
            X = np.column_stack([q_arr, -q_arr**2])
            coef, *_ = np.linalg.lstsq(X, m1_arr, rcond=None)
            # Front diffusivity (low-to-mid q: [3e-4, 1.5e-2]) vs bulk core (q > 0.035)
            g_front = gp[(gp["q_mean"] >= 3e-4) & (gp["q_mean"] <= 1.5e-2)]
            g_core = gp[gp["q_mean"] >= 0.035]
            D_front = float(np.average(g_front["D_eff_est"], weights=g_front["count"])) if len(g_front) >= 2 else None
            D_front_std = float(g_front["D_eff_est"].std()) if len(g_front) >= 2 else None
            D_core = float(np.average(g_core["D_eff_est"], weights=g_core["count"])) if len(g_core) >= 1 else None
            D_all = float(np.average(gp["D_eff_est"], weights=gp["count"]))
            # Zero crossing q* of M1 (turbulent saddle)
            q_star = float(coef[0] / coef[1]) if coef[1] > 1e-9 else None
            km_fits.append({
                "ell": float(ell),
                "dtau": float(dtau),
                "n_bins": int(len(gp)),
                "alpha_subsat": float(slope),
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
            })
        out["km_fits"] = km_fits
    return out


def analyze_patches() -> list:
    rows = []
    for re in [60, 64, 68, 72, 76, 80, 84]:
        files = sorted(glob.glob(os.path.join(DATA_DIR, f"patch_Re{re}_s*_ts.csv")))
        if not files:
            continue
        surv = 0
        decays = []
        ft0_list, ft_end_list, ep_end_list, growth_list = [], [], [], []
        for f in files:
            df = pd.read_csv(f)
            t_end = float(df["t"].iloc[-1])
            ft0_list.append(float(df["Ft_01"].iloc[0]))
            ft_end_list.append(float(df["Ft_01"].iloc[-1]))
            ep_end_list.append(float(df["E_pert"].iloc[-1]))
            if float(df["E_pert"].iloc[-1]) > 1e-4:
                surv += 1
                sub = df[(df["t"] >= 50.0) & (df["t"] <= 250.0)]
                if len(sub) >= 5:
                    sl, _ = np.polyfit(sub["t"].values, sub["Ft_01"].values, 1)
                    growth_list.append(float(sl))
            else:
                below = df[df["E_pert"] < 1e-4]
                if len(below) > 0:
                    decays.append(float(below["t"].iloc[0]))
        n = len(files)
        n_dec = len(decays)
        T_tot = float(sum(decays) + surv * 300.0)
        lam_d = float(n_dec / T_tot) if T_tot > 0 else 0.0
        lam_d_se = float(math.sqrt(n_dec) / T_tot) if T_tot > 0 else 0.0
        rows.append({
            "Re": re,
            "n_seeds": n,
            "n_survived": surv,
            "surv_frac": float(surv / n),
            "n_decayed": n_dec,
            "mean_decay_t": float(np.mean(decays)) if decays else None,
            "decay_times": [round(x, 1) for x in decays],
            "lambda_d": lam_d,
            "lambda_d_se": lam_d_se,
            "Ft0_mean": float(np.mean(ft0_list)),
            "Ft_end_mean": float(np.mean(ft_end_list)),
            "Ep_end_mean": float(np.mean(ep_end_list)),
            "dFt_dt_surv": float(np.mean(growth_list)) if growth_list else None,
        })
    return rows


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
        # Measure curvature via quadratic term in log-log
        c2, c1, c0 = np.polyfit(lt, lq, 2)
        # Early vs late local slope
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
    # 1. L=256 precision scan
    scan = []
    for f in sorted(glob.glob(os.path.join(DATA_DIR, "rft2_L256_r*.csv"))):
        rval = float(os.path.basename(f).split("_r")[1].replace(".csv", ""))
        rec = fit_rft_curve(f, tmin=40.0, tmax=550.0)
        rec["r"] = rval
        scan.append(rec)
    scan.sort(key=lambda x: x["r"])

    # Determine rc from minimum curvature / closest delta to DP2D_DELTA
    cand = [x for x in scan if x["delta"] is not None and 0.350 <= x["r"] <= 0.370]
    best_crit = min(cand, key=lambda x: abs(x["loglog_curv"])) if cand else None
    rc_est = best_crit["r"] if best_crit else 0.361

    # Fit beta_DP over supercritical points r >= rc_est + 0.004
    beta_fits = {}
    for rc_try in [round(rc_est - 0.002, 4), round(rc_est, 4), round(rc_est + 0.002, 4)]:
        sup = [x for x in scan if x["r"] >= rc_try + 0.004 and x["q_late"] > 5e-3]
        if len(sup) >= 3:
            lx = np.log(np.array([x["r"] - rc_try for x in sup]))
            ly = np.log(np.array([x["q_late"] for x in sup]))
            b, ic = np.polyfit(lx, ly, 1)
            resid = ly - (b * lx + ic)
            se = float(math.sqrt(np.sum(resid**2) / max(len(lx) - 2, 1) / max(np.sum((lx - lx.mean())**2), 1e-30)))
            r2 = float(np.corrcoef(lx, ly)[0, 1]**2)
            beta_fits[f"rc={rc_try:.3f}"] = {"beta": float(b), "beta_se": se, "R2": r2, "n_pts": len(sup), "r_vals": [x["r"] for x in sup]}

    # 2. Finite-size & dt convergence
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

    # 3. Coupled barotropic flow RG verification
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
    ap.add_argument("--offline", action="store_true", help="Read strictly from submission/PC-004613/data/")
    ap.add_argument("--tmp", default=TMP_DEFAULT)
    args = ap.parse_args()

    if not args.offline:
        stage_data(args.tmp)

    rg_path = os.path.join(HERE, "rg_derivation.json")
    rg = json.load(open(rg_path))

    # Validation checks (analytical benchmarks verified by waleffe4_sim & rft_dp)
    laminar_txt = os.path.join(DATA_DIR, "laminar_T200.txt")
    laminar_lines = open(laminar_txt).read().strip().splitlines() if os.path.exists(laminar_txt) else []

    waleffe_runs = {}
    tags = [
        "wf_L80_Re66", "wf_L80_Re70", "wf_L80_Re72", "wf_L80_Re74",
        "wf_L80_Re77", "wf_L80_Re80", "wf_L80_Re74_a0zero", "wf_L128_N256_Re74",
        "conv_Re80_N96_dt025", "conv2_Re80_N128_dt025", "conv2_Re80_N128_dt0125", "conv2_Re80_N192_dt020",
    ]
    for tag in tags:
        rec = analyze_waleffe_run(tag)
        if rec is not None:
            waleffe_runs[tag] = rec

    # Barotropic alpha0=0 vs alpha0=0.01 comparison at Re=74, L=80
    baro_comp = {}
    if "wf_L80_Re74" in waleffe_runs and "wf_L80_Re74_a0zero" in waleffe_runs:
        r1 = waleffe_runs["wf_L80_Re74"]
        r0 = waleffe_runs["wf_L80_Re74_a0zero"]
        baro_comp = {
            "Re": 74.0, "L": 80.0, "k_star_alpha001": math.sqrt(0.01 * 74.0),
            "Ft_a001": r1["Ft_mean"], "Ft_a000": r0["Ft_mean"],
            "Ep_a001": r1["Ep_mean"], "Ep_a000": r0["Ep_mean"],
            "Eu0_a001": r1["Eu0_mean"], "Eu0_a000": r0["Eu0_mean"],
            "Eu0_total_ratio": r0["Eu0_mean"] / r1["Eu0_mean"],
            "Eu0_k1_ratio": r0["spec_lowk"]["Eu0_k1"] / r1["spec_lowk"]["Eu0_k1"],
            "Eu0_over_Sq_k1_a001": r1["spec_lowk"]["Eu0_over_Sq_k1"],
            "Eu0_over_Sq_k1_a000": r0["spec_lowk"]["Eu0_over_Sq_k1"],
            "transfer_ratio_k1": r0["spec_lowk"]["Eu0_over_Sq_k1"] / r1["spec_lowk"]["Eu0_over_Sq_k1"],
        }

    patches = analyze_patches()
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
        "isolated_patches": patches,
        "rft_dp_analysis": rft,
    }

    # Built-in physical & mathematical assertions
    assert rg["div1_residual"] == "0"
    assert rg["rg_dims_d2"]["u_DP_and_Gamma1_DP"] == 1.0
    assert rg["rg_dims_d2"]["Gamma2_multiplicative_q2"] == 0.0
    assert rg["rg_dims_d2"]["g_adv_a0_gt_0"] == -1.0
    assert rg["rg_dims_d2"]["g_adv_a0_eq_0_static"] == 1.0
    assert rg["rg_dims_d2"]["g_adv_a0_eq_0_dynamic"] == 1.0
    assert waleffe_runs["wf_L80_Re72"]["Ft_mean"] < 1e-4
    assert waleffe_runs["wf_L80_Re74"]["Ft_mean"] > 0.5
    assert baro_comp["Eu0_k1_ratio"] > 2.0

    out_path = os.path.join(HERE, "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)

    # Print crisp console summary
    print("\n=== PC-004613 SUMMARY ===")
    print("Waleffe Re-sweep (L=80, N=128, a0=0.01):")
    for tag in ["wf_L80_Re66", "wf_L80_Re70", "wf_L80_Re72", "wf_L80_Re74", "wf_L80_Re77", "wf_L80_Re80", "wf_L80_Re74_a0zero", "wf_L128_N256_Re74"]:
        if tag in waleffe_runs:
            r = waleffe_runs[tag]
            print(f"  {tag:20s}: Ft={r['Ft_mean']:.4f} Ep={r['Ep_mean']:.4e} Eu0={r['Eu0_mean']:.4e} (t_max={r.get('t_max',0):.0f})")
    print("\nGrid/dt Convergence (L=64, Re=80):")
    for tag in ["conv_Re80_N96_dt025", "conv2_Re80_N128_dt025", "conv2_Re80_N128_dt0125", "conv2_Re80_N192_dt020"]:
        if tag in waleffe_runs:
            r = waleffe_runs[tag]
            km6 = [k for k in r.get("km_fits", []) if abs(k["ell"] - 6.0) < 0.1 and abs(k["dtau"] - 2.0) < 0.1]
            a_str = f"alpha={km6[0]['alpha_subsat']:.3f}" if km6 else "alpha=N/A"
            print(f"  {tag:24s}: Ft={r['Ft_mean']:.4f} Ep={r['Ep_mean']:.4e} Eu0={r['Eu0_mean']:.4e} Ep0={r.get('Ep_init',0):.3e} {a_str}")
    print("\nBarotropic Comparison (Re=74, L=80):", json.dumps(baro_comp, indent=2))
    print("\nIsolated Patches:")
    for p in patches:
        print(f"  Re={p['Re']}: surv={p['n_survived']}/{p['n_seeds']} lam_d={p['lambda_d']:.4e}+/-{p['lambda_d_se']:.2e} dFt/dt={p['dFt_dt_surv']}")
    print("\nRFT/DP L=256 Critical Point & Exponents:")
    print("  rc_est:", rft["rc_est"], "best_crit:", rft["best_crit_L256"])
    print("  beta_fits:", json.dumps(rft["beta_fits"], indent=2))
    for k, arr in rft["convergence"].items():
        print(f"  Conv {k}:", [(x["r"], round(x["delta"], 4) if x["delta"] else None, round(x["q_late"], 5)) for x in arr])
    for k, arr in rft["coupled_flow"].items():
        print(f"  Flow {k}:", [(x["r"], round(x["delta"], 4) if x["delta"] else None, round(x["q_late"], 5), round(x["Eu0_late"], 5)) for x in arr])
    print(f"\nWrote {out_path} cleanly.")


if __name__ == "__main__":
    main()

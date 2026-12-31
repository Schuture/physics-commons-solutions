#!/usr/bin/env python3
"""
Untested-assumption stress tests for PC-007145 static-vs-temporal mixtures:
  1. Bandpass oscillatory (lam=10 deg) static supergranular network + temporal (tau=2.5 hr)
     mixtures (testing whether positive temporal C_far masks negative bandpass C_far while
     keeping R_lo/me low).
  2. Two-scale broadband temporal variability (0.55*OU(1.5 hr) + 0.45*OU(5.0 hr),
     matching observed detNone C_me ~ 0.20, C_lo ~ 0.05, R_lo/me ~ 0.23, C_far ~ 0.19,
     and C_rev ~ 0 at f_stat = 0) + static (5 deg, 3 deg jitter) mixtures.
  3. Non-Gaussian intermittent static field (log10(0.05*exp(1.2*S) + 0.005)) + temporal
     (tau=2.5 hr) mixtures.
  4. Closed-form analytic mixture prediction vs N=40 Monte Carlo medians across tau_tm =
     1.5, 2.5, 3.5 hr, plus exact Clopper-Pearson 95% binomial CIs on rejection pass rates.
"""
import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.stats import beta as beta_dist

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

from analyze_pc007145_v2 import clean_json, prepare_df
from analytic_and_turnaround_tests import exact_static_ou_exp
from mixture_sensitivity import (
    _build_enc_arrays,
    _build_oos_precomp,
    fast_detnone_bands,
    fast_eval_oos,
)
from synthetic_validation import (
    ou_proc,
    revisit_14_28_fast,
    sample_bandpass,
    sample_powerlaw_1d,
    sample_rff,
)

_G_DF = None
_G_ENC_GROUPS = None
_G_ENC_ARRAYS = None
_G_OOS_PRECOMP = None
_G_OOS_SHIFT2 = None
_G_BOUNDS = None


def clopper_pearson_ci95(k, n):
    lo = 0.0 if k == 0 else float(beta_dist.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(0.975, k + 1, n - k))
    return [lo, hi]


def _init_worker(data_path, bounds):
    global _G_DF, _G_ENC_GROUPS, _G_ENC_ARRAYS, _G_OOS_PRECOMP, _G_OOS_SHIFT2, _G_BOUNDS
    cols_keep = [
        "enc", "t_ns", "t_hr", "r_rs", "lat_deg", "phi_eff", "vss_eff", "dphi_eff",
        "hcs_clean", "vr_near", "vbg24_kms", "dr_rs_hr", "VR_kms", "np_cm3", "Tp_K",
    ]
    df = prepare_df(pd.read_csv(data_path))
    _G_DF = df[cols_keep].copy()
    _G_ENC_GROUPS = {int(e): g.index.values for e, g in _G_DF.groupby("enc")}
    _G_ENC_ARRAYS = _build_enc_arrays(_G_DF, _G_ENC_GROUPS)
    _G_OOS_PRECOMP = _build_oos_precomp(_G_DF, _G_ENC_GROUPS)
    _G_OOS_SHIFT2 = _build_oos_precomp(_G_DF, _G_ENC_GROUPS, dphi_shift_deg=2.0)
    _G_BOUNDS = bounds


def _gen_stress_series(df_s, enc_groups, mode, f_stat, rng):
    """Generate one synthetic realization for bandpass, broadband-temporal, or log-exp static mixtures."""
    ys = np.full(len(df_s), np.nan, dtype=np.float64)
    t_all = df_s["t_hr"].values.astype(np.float64)
    lat_all = df_s["lat_deg"].values.astype(np.float64)
    phi_all = df_s["phi_eff"].values.astype(np.float64)
    f_meso = 0.45
    f_tm = max(f_meso - f_stat, 0.0)
    f_ar = 0.30
    f_w = 0.25

    for _, idx in enc_groups.items():
        t = t_all[idx]
        lat = lat_all[idx]
        phi_obs = phi_all[idx]
        ok = np.isfinite(phi_obs) & np.isfinite(lat)
        n_ok = int(ok.sum())
        if n_ok < 40:
            continue
        x = np.cos(np.radians(lat[ok])) * phi_obs[ok] + ou_proc(n_ok, 1.0 / 6.0, 3.0, 6.0, rng)
        y_tot = np.zeros(n_ok, dtype=np.float64)

        if f_stat > 0:
            if mode == "bandpass10_tm2.5":
                s = sample_bandpass(x, 10.0, sig_lnk=0.35, n_feat=300, rng=rng)
            elif mode == "twoscale_tm_sp5":
                s = sample_rff(x, t[ok], 5.0, np.inf, kernel="exp", n_feat=300, rng=rng)
            elif mode == "logexp_sp5_tm2.5":
                s = sample_rff(x, t[ok], 5.0, np.inf, kernel="exp", n_feat=300, rng=rng)
                s = np.log10(0.05 * np.exp(np.clip(1.2 * s, -6.0, 6.0)) + 0.005)
            else:
                raise ValueError(mode)
            s = (s - np.mean(s)) / max(np.std(s), 1e-9)
            y_tot = y_tot + np.sqrt(f_stat) * s

        if f_tm > 0:
            if mode == "twoscale_tm_sp5":
                # Two-scale broadband temporal process matching observed detNone ACF & C_lo
                yt = (
                    np.sqrt(0.55) * ou_proc(n_ok, 1.0 / 6.0, 1.0, 1.5, rng)
                    + np.sqrt(0.45) * ou_proc(n_ok, 1.0 / 6.0, 1.0, 5.0, rng)
                )
            else:
                yt = ou_proc(n_ok, 1.0 / 6.0, 1.0, 2.5, rng)
            y_tot = y_tot + np.sqrt(f_tm) * yt

        y_tot = y_tot + np.sqrt(f_ar) * ou_proc(n_ok, 1.0 / 6.0, 1.0, 0.4, rng)
        y_tot = y_tot + np.sqrt(f_w) * rng.normal(0.0, 1.0, n_ok)
        ys[idx[ok]] = y_tot
    return ys


def _run_stress_cell(spec):
    df_s = _G_DF.copy()
    enc_groups = _G_ENC_GROUPS
    enc_arrays = _G_ENC_ARRAYS
    oos_pre = _G_OOS_PRECOMP
    oos_sh2 = _G_OOS_SHIFT2
    rlm_hi = _G_BOUNDS["r_lo_me_ci95_hi"]
    cfar_lo = _G_BOUNDS["c_far_ci95_lo"]
    crev_hi = _G_BOUNDS["c_rev_14_28_ci95_hi"]
    roos_hi = _G_BOUNDS["r_oos_ci95_hi"]

    rng = np.random.default_rng(spec["seed"])
    n_real = spec["n_real"]
    f_stat = spec["f_stat"]
    mode = spec["mode"]

    c_me, c_lo, r_lm, c_far, c_rev, r_oos, r_oos2 = [], [], [], [], [], [], []
    for _ in range(n_real):
        y = _gen_stress_series(df_s, enc_groups, mode, f_stat, rng)
        df_s["y_sim"] = y
        bd = fast_detnone_bands(y, enc_arrays)
        cr = revisit_14_28_fast(df_s, enc_groups, col="y_sim")
        ro = fast_eval_oos(y, oos_pre)
        ro2 = fast_eval_oos(y, oos_sh2)
        c_me.append(bd["c_me"]); c_lo.append(bd["c_lo"])
        r_lm.append(bd["r_lo_me"]); c_far.append(bd["c_far"])
        c_rev.append(cr); r_oos.append(ro); r_oos2.append(ro2)

    a_rlm = np.array(r_lm, dtype=np.float64)
    a_cfar = np.array(c_far, dtype=np.float64)
    a_crev = np.array(c_rev, dtype=np.float64)
    a_roos = np.array(r_oos, dtype=np.float64)
    a_roos2 = np.array(r_oos2, dtype=np.float64)

    ok_rlm = np.isfinite(a_rlm) & (a_rlm <= rlm_hi)
    ok_cfar = np.isfinite(a_cfar) & (a_cfar >= cfar_lo)
    ok_crev = np.isfinite(a_crev) & (a_crev <= crev_hi)
    ok_roos = np.isfinite(a_roos) & (a_roos <= roos_hi)
    ok_roos2 = np.isfinite(a_roos2) & (a_roos2 <= roos_hi)

    p2 = ok_rlm & ok_cfar
    p3 = p2 & ok_crev
    p4 = p3 & ok_roos

    def summ(a):
        v = a[np.isfinite(a)]
        return {
            "med": float(np.median(v)),
            "iqr": [float(np.percentile(v, 25)), float(np.percentile(v, 75))],
        }

    k2, k3, ko, ko2, k4 = int(p2.sum()), int(p3.sum()), int(ok_roos.sum()), int(ok_roos2.sum()), int(p4.sum())
    row = {
        "mode": mode,
        "label": spec["label"],
        "f_stat_total": float(f_stat),
        "f_stat_meso_share": float(f_stat / 0.45),
        "n_real": int(n_real),
        "c_me": summ(np.array(c_me)),
        "c_lo": summ(np.array(c_lo)),
        "r_lo_me": summ(a_rlm),
        "c_far": summ(a_cfar),
        "c_rev_14_28": summ(a_crev),
        "r_oos": summ(a_roos),
        "r_oos_shift2": summ(a_roos2),
        "n_pass_rlm": int(ok_rlm.sum()),
        "n_pass_cfar": int(ok_cfar.sum()),
        "n_pass_2way": k2, "cp95_2way": clopper_pearson_ci95(k2, n_real),
        "n_pass_3way": k3, "cp95_3way": clopper_pearson_ci95(k3, n_real),
        "n_pass_oos": ko, "cp95_oos": clopper_pearson_ci95(ko, n_real),
        "n_pass_oos_shift2": ko2,
        "n_pass_4way": k4,
        "rejected_2way_lt5pct": bool(k2 / n_real < 0.05),
        "rejected_3way_lt5pct": bool(k3 / n_real < 0.05),
        "rejected_oos_lt5pct": bool(ko / n_real < 0.05),
    }
    print(
        f"  [{mode:18s}] f={f_stat*100:2.0f}% ({f_stat/0.45*100:3.0f}% meso): "
        f"Rlm={row['r_lo_me']['med']:+.2f} Cfar={row['c_far']['med']:+.3f} "
        f"Crev={row['c_rev_14_28']['med']:+.3f} rOOS={row['r_oos']['med']:+.3f} | "
        f"2w={k2:2d}/{n_real} 3w={k3:2d}/{n_real} OOS={ko:2d}/{n_real} (sh2={ko2:2d}/{n_real})",
        flush=True,
    )
    return row


def compute_analytic_vs_mc_comparison(an_path, mix_path):
    """Compare closed-form analytic mixture predictions against N=40 MC medians & compute Clopper-Pearson CIs."""
    an = json.load(open(an_path))
    mix = json.load(open(mix_path))

    # Extract exact pair-weighted mean (dth, dt) of the three detNone bands from analysis_results.json
    # Use the 2D bin counts & means
    th_m = np.array([[np.nan if v is None else v for v in r] for r in an["th_2d_mean"]], dtype=float)
    dt_m = np.array([[np.nan if v is None else v for v in r] for r in an["dt_2d_mean"]], dtype=float)
    cnt = np.array(an["cnt_2d"], dtype=float)

    def band_eval(mask, f_stat, tau_tm, dth0=5.0, sig=3.0, Terr=6.0, f_meso=0.45, f_ar=0.30):
        m = mask & np.isfinite(th_m) & np.isfinite(dt_m) & (cnt >= 120)
        w = cnt[m] / np.sum(cnt[m])
        ks = exact_static_ou_exp(th_m[m], dt_m[m], dth0, sig, Terr)
        f_tm = max(f_meso - f_stat, 0.0)
        c_pred = f_stat * ks + f_tm * np.exp(-dt_m[m] / tau_tm) + f_ar * np.exp(-dt_m[m] / 0.4)
        return float(np.sum(w * c_pred))

    m_me = (th_m < 1.3) & (dt_m >= 1.25) & (dt_m < 3.10)
    m_lo = (th_m < 1.3) & (dt_m >= 6.70) & (dt_m <= 14.01)
    m_far = (th_m >= 3.8) & (th_m < 7.0) & (dt_m >= 1.25) & (dt_m < 3.10)

    rows = []
    for c in mix["cells"]:
        if c["grid"] != "tau_sweep":
            continue
        f_st = c["f_stat_total"]
        tau = c["tau_tm_hr"]
        c_me_th = band_eval(m_me, f_st, tau)
        c_lo_th = band_eval(m_lo, f_st, tau)
        c_far_th = band_eval(m_far, f_st, tau)
        rlm_th = c_lo_th / c_me_th
        # Note: encounter-mean subtraction shifts raw ACF down by ~0.01-0.02 in finite 16-day encounters
        rows.append({
            "label": c["label"], "tau_tm_hr": tau,
            "f_stat_total": f_st, "f_stat_meso_share": c["f_stat_meso_share"],
            "analytic_c_me": c_me_th, "mc_c_me_med": c["c_me"]["med"],
            "analytic_r_lo_me": rlm_th, "mc_r_lo_me_med": c["r_lo_me"]["med"],
            "analytic_c_far": c_far_th, "mc_c_far_med": c["c_far"]["med"],
            "n_real": c["n_real"],
            "n_pass_2way": c["n_pass_2way"], "cp95_2way": clopper_pearson_ci95(c["n_pass_2way"], c["n_real"]),
            "n_pass_3way": c["n_pass_3way"], "cp95_3way": clopper_pearson_ci95(c["n_pass_3way"], c["n_real"]),
            "n_pass_oos": c["n_pass_oos"], "cp95_oos": clopper_pearson_ci95(c["n_pass_oos"], c["n_real"]),
        })
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=".tmp/pc007145/psp_10min_patch_E01_E28.csv.gz")
    ap.add_argument("--analysis", default="analysis_results.json")
    ap.add_argument("--extra", default="extra_discriminator_results.json")
    ap.add_argument("--mix", default="mixture_sensitivity_results.json")
    ap.add_argument("--out-json", default="mixture_stress_results.json")
    ap.add_argument("--n-real", type=int, default=24)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    t0 = time.time()

    an = json.load(open(args.analysis))
    ex = json.load(open(args.extra))
    uc = an["undetrended_corotation"]
    bci = uc["det_comparison"]["detNone"]["boot_ci95"]
    c14 = [r for r in uc["revisit_encsub"] if r["dt_lo_hr"] == 14.0][0]
    obs_oos = ex["oos_spatial_map_and_duty_cycle"]["oos_spatial_map_obs"]["lz_pk_rn"]
    bounds = {
        "r_lo_me_ci95_hi": float(bci["r_lo_me"]["ci95_hi"]),
        "c_far_ci95_lo": float(bci["c_far"]["ci95_lo"]),
        "c_rev_14_28_ci95_hi": float(c14["c_near_ci95"][1]),
        "r_oos_ci95_hi": float(obs_oos["ci95"][1]),
    }

    analytic_vs_mc = compute_analytic_vs_mc_comparison(args.analysis, args.mix)
    print("[analytic-vs-mc] Reference tau=2.5h comparison (Analytic vs N=40 MC median):", flush=True)
    for r in analytic_vs_mc:
        if abs(r["tau_tm_hr"] - 2.5) < 1e-6:
            print(
                f"  f={r['f_stat_total']*100:2.0f}% ({r['f_stat_meso_share']*100:3.0f}%): "
                f"Rlm an={r['analytic_r_lo_me']:.2f} vs mc={r['mc_r_lo_me_med']:.2f} | "
                f"Cfar an={r['analytic_c_far']:.2f} vs mc={r['mc_c_far_med']:.2f} | "
                f"3w={r['n_pass_3way']:2d}/40 CP95=[{100*r['cp95_3way'][0]:4.1f}%, {100*r['cp95_3way'][1]:4.1f}%]",
                flush=True,
            )

    specs = []
    sid = 88000
    for f_st in (0.10, 0.20, 0.25, 0.30, 0.35, 0.45):
        sid += 137
        specs.append(dict(mode="bandpass10_tm2.5", label=f"bp10_tm2.5_f{int(round(f_st*100)):02d}", f_stat=f_st, n_real=args.n_real, seed=sid))
    for f_st in (0.00, 0.10, 0.20, 0.25, 0.30, 0.35, 0.45):
        sid += 137
        specs.append(dict(mode="twoscale_tm_sp5", label=f"ts_tm_sp5_f{int(round(f_st*100)):02d}", f_stat=f_st, n_real=args.n_real, seed=sid))
    for f_st in (0.10, 0.20, 0.25, 0.30, 0.35, 0.45):
        sid += 137
        specs.append(dict(mode="logexp_sp5_tm2.5", label=f"logexp_sp5_f{int(round(f_st*100)):02d}", f_stat=f_st, n_real=args.n_real, seed=sid))

    print(f"\n[stress] Running {len(specs)} untested-assumption mixture cells ({len(specs)*args.n_real} realizations) on {args.workers} workers...", flush=True)
    with ProcessPoolExecutor(max_workers=args.workers, initializer=_init_worker, initargs=(args.data, bounds)) as pool:
        cells = list(pool.map(_run_stress_cell, specs))

    out = {
        "obs_ci_bounds": bounds,
        "analytic_vs_mc_tau_sweep": analytic_vs_mc,
        "stress_cells": cells,
    }
    with open(args.out_json, "w") as f:
        json.dump(clean_json(out), f, indent=2)
    print(f"\n[done] Wrote {args.out_json} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Additional independent discriminators for PC-007145 (revision round):
  1. Exact analytic closed-form Static(3-10 deg) + OU Jitter + Short-Lag AR Noise
     profile fit & 28-fold LOEO-CV on the un-detrended (detNone) 2D ACF, plus
     synthetic recovery sanity check (mirror-image inversion vs real PSP data).
  2. Paired opposite-leg corotation-turnaround revisits comparing switchbacks
     (lz_pk_rn) against radially-normalized solar-wind speed (vr_rn), mass-flux
     density (r^2 * n_p), and proton temperature (tp_rn) on IDENTICAL (t1, t2)
     revisit pairs, plus a 16-32 hr longitude-offset shift scan (dphi in [-6, +6] deg).
  3. Radial-shell ballistic-error sign test (r=18-35 Rs vs r>=35 Rs) and
     equal-encounter / r>=18 Rs / solar-cycle invariance checks on R_lo/me.
  4. Raw 1-minute un-detrended near-corotation ACF (v_ss < 0.25 deg/hr) out to 24 hr
     with zero 10-min binning and zero encounter-mean subtraction.
  5. Synthetic paired-turnaround & radial-shell controls, plus non-Gaussian (log-exp,
     relu2), multiscale-jitter, and non-stationary Poisson-jump boundary stress tests.
  6. Model-free data-space out-of-sample opposite-leg static spatial-map kernel
     prediction (dt >= 12 hr) and high-amplitude switchback duty-cycle (z>0.25, z>0.50)
     un-detrended persistence tests.
"""
import argparse
import json
import os
import time

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import erfcx
from scipy.stats import binomtest, wilcoxon

from analyze_pc007145_v2 import (
    agg_enc,
    build_pair_stats,
    clean_json,
    compute_revisit_curve,
    corr_mat,
    eval_pred,
    extract_corot_bands,
    fit_2d_global,
    prepare_df,
    radial_normalize,
)
from synthetic_validation import generate_series, ou_proc, sample_rff


def exact_static_ou_exp(dth, dt, dth0, sig_phi, T_err):
    """Overflow-safe exact E[exp(-|dth + xi|/dth0)] for xi ~ N(0, 2*sig_phi^2*(1-exp(-dt/T_err)))."""
    a = 1.0 / dth0
    s = np.maximum(sig_phi * np.sqrt(2.0 * np.maximum(1.0 - np.exp(-dt / T_err), 1e-12)), 1e-6)
    x = np.abs(dth)

    def term(sign):
        z = (a * s * s + sign * x) / (np.sqrt(2.0) * s)
        out = np.empty_like(z, dtype=np.float64)
        pos = z >= 0.0
        out[pos] = np.exp(-x[pos] ** 2 / (2.0 * s[pos] ** 2)) * erfcx(z[pos])
        neg = ~pos
        out[neg] = (
            2.0 * np.exp(0.5 * (a * s[neg]) ** 2 + sign * a * x[neg])
            - np.exp(-x[neg] ** 2 / (2.0 * s[neg] ** 2)) * erfcx(-z[neg])
        )
        return out

    return 0.5 * (term(-1.0) + term(+1.0))


def exact_static_ou_gauss(dth, dt, dth0, sig_phi, T_err):
    """Exact E[exp(-(dth + xi)^2 / dth0^2)] for Gaussian OU mapping error."""
    s2 = 2.0 * (sig_phi ** 2) * np.maximum(1.0 - np.exp(-dt / T_err), 1e-12)
    den = dth0 ** 2 + 2.0 * s2
    return (dth0 / np.sqrt(den)) * np.exp(-(dth ** 2) / den)


def fit_static_ou(th, dt, c_obs, w, sig_cap=3.0, tf_cap=0.6, c0_bounds=(-0.03, 0.15), kernel="exp"):
    m = np.isfinite(c_obs) & np.isfinite(th) & np.isfinite(dt) & (w > 0)
    th_v, dt_v, c_v, w_v = th[m], dt[m], c_obs[m], w[m] / np.sum(w[m])
    ss_tot = float(np.sum(w_v * (c_v - np.sum(w_v * c_v)) ** 2))
    kfn = exact_static_ou_exp if kernel == "exp" else exact_static_ou_gauss

    def obj(p):
        Af, tf, As, dth0, sig, Terr, c0 = p
        pr = Af * np.exp(-dt_v / tf) + As * kfn(th_v, dt_v, dth0, sig, Terr) + c0
        return float(np.sum(w_v * (c_v - pr) ** 2))

    bounds = [(0.0, 1.2), (0.05, tf_cap), (0.0, 1.2), (3.0, 10.0), (0.1, sig_cap), (0.5, 48.0), c0_bounds]
    best = None
    for d0 in (3.0, 5.0, 10.0):
        for te in (2.0, 6.0, 18.0):
            res = minimize(obj, [0.4, min(0.4, tf_cap), 0.35, d0, sig_cap * 0.9, te, 0.0], method="L-BFGS-B", bounds=bounds)
            if best is None or res.fun < best.fun:
                best = res
    sse = float(best.fun)
    names = ["Af", "tf", "As", "dth0", "sig_phi", "T_err", "c0"]
    return {
        "kernel": kernel,
        "sig_cap_deg": float(sig_cap),
        "tf_cap_hr": float(tf_cap),
        "c0_bounds": [float(c0_bounds[0]), float(c0_bounds[1])],
        "w_rmse": float(np.sqrt(sse)),
        "w_r2": float(1.0 - sse / ss_tot),
        "params": dict(zip(names, map(float, best.x))),
        "x": best.x,
    }


def run_analytic_profile_and_loeo(df, enc_groups):
    peN, _ = build_pair_stats(df, col="lz_pk_rn", sigma_det_hr=None, dt_min_hr=0.33, dt_max_hr=14.0, stride=2)
    el = sorted(peN.keys())
    agN = agg_enc(peN, el)
    cN = corr_mat(agN["sp2"], agN["sxx2"], agN["syy2"], agN["cnt2"], min_cnt=120)
    with np.errstate(invalid="ignore", divide="ignore"):
        thN = agN["sth2"] / agN["cnt2"]
        dtN = agN["sdt2"] / agN["cnt2"]

    ref_t2 = fit_2d_global(thN, dtN, cN, agN["cnt2"], "temporal_2comp")
    ref_m2 = fit_2d_global(thN, dtN, cN, agN["cnt2"], "mixed_2comp")

    prof_phys, prof_free, prof_extra = [], [], []
    for sc in (1.5, 2.0, 3.0, 5.0, 6.0, 8.0, 15.0, 50.0):
        f1 = fit_static_ou(thN, dtN, cN, agN["cnt2"], sig_cap=sc, tf_cap=0.6, c0_bounds=(-0.03, 0.15), kernel="exp")
        prof_phys.append({k: v for k, v in f1.items() if k != "x"})
        f2 = fit_static_ou(thN, dtN, cN, agN["cnt2"], sig_cap=sc, tf_cap=0.6, c0_bounds=(-0.50, 0.20), kernel="exp")
        prof_free.append({k: v for k, v in f2.items() if k != "x"})
    for lbl, kw in [
        ("exp_sig3_tf0.8", dict(sig_cap=3.0, tf_cap=0.8, c0_bounds=(-0.03, 0.15), kernel="exp")),
        ("gau_sig3_tf0.6", dict(sig_cap=3.0, tf_cap=0.6, c0_bounds=(-0.03, 0.15), kernel="gauss")),
        ("gau_sig6_tf0.6", dict(sig_cap=6.0, tf_cap=0.6, c0_bounds=(-0.03, 0.15), kernel="gauss")),
    ]:
        fe = fit_static_ou(thN, dtN, cN, agN["cnt2"], **kw)
        fe["label"] = lbl
        prof_extra.append({k: v for k, v in fe.items() if k != "x"})

    # 28-fold LOEO-CV on detNone
    sse = {k: 0.0 for k in ("temporal_2comp", "mixed_2comp", "static_ou_3", "static_ou_6", "static_ou_15")}
    wt = 0.0
    for hold in el:
        tr = [e for e in el if e != hold]
        atr = agg_enc(peN, tr)
        ate = agg_enc(peN, [hold])
        ctr = corr_mat(atr["sp2"], atr["sxx2"], atr["syy2"], atr["cnt2"], min_cnt=120)
        cte = corr_mat(ate["sp2"], ate["sxx2"], ate["syy2"], ate["cnt2"], min_cnt=15)
        with np.errstate(invalid="ignore", divide="ignore"):
            thtr = atr["sth2"] / atr["cnt2"]; dttr = atr["sdt2"] / atr["cnt2"]
            thte = ate["sth2"] / ate["cnt2"]; dtte = ate["sdt2"] / ate["cnt2"]
        mt = np.isfinite(cte) & np.isfinite(thte) & np.isfinite(dtte)
        if mt.sum() < 5:
            continue
        w_te = ate["cnt2"][mt]
        wt += float(np.sum(w_te))
        for m in ("temporal_2comp", "mixed_2comp"):
            fm = fit_2d_global(thtr, dttr, ctr, atr["cnt2"], m)
            pr = eval_pred(m, fm["x"], thte[mt], dtte[mt])
            sse[m] += float(np.sum(w_te * (cte[mt] - pr) ** 2))
        for sc, k in [(3.0, "static_ou_3"), (6.0, "static_ou_6"), (15.0, "static_ou_15")]:
            fs = fit_static_ou(thtr, dttr, ctr, atr["cnt2"], sig_cap=sc, tf_cap=0.6, c0_bounds=(-0.03, 0.15), kernel="exp")
            Af, tf, As, dth0, sig, Terr, c0 = fs["x"]
            pr = Af * np.exp(-dtte[mt] / tf) + As * exact_static_ou_exp(thte[mt], dtte[mt], dth0, sig, Terr) + c0
            sse[k] += float(np.sum(w_te * (cte[mt] - pr) ** 2))
    loeo = {k: float(np.sqrt(v / wt)) for k, v in sse.items()}

    # Synthetic sanity check (N=4 realizations of comb_sp5_jit3_ar40_w25)
    cols_keep = ["enc", "t_ns", "t_hr", "r_rs", "lat_deg", "phi_eff", "vss_eff", "dphi_eff",
                 "hcs_clean", "vr_near", "vbg24_kms", "dr_rs_hr", "VR_kms"]
    df_s = df[cols_keep].copy()
    syn_check = {"r2_t2": [], "rmse_t2": [], "r2_m2": [], "rmse_m2": [], "r2_so": [], "rmse_so": [], "dth0_rec": [], "Terr_rec": []}
    for k in range(4):
        rng = np.random.default_rng(108 + k * 31)
        df_s["y"] = generate_series(
            df_s, enc_groups, 5.0, np.inf, kernel="exp",
            phi_jitter_deg=3.0, T_err_hr=6.0, sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.25, rng=rng,
        )
        pe_s, _ = build_pair_stats(df_s, col="y", sigma_det_hr=None, stride=2)
        ag_s = agg_enc(pe_s, sorted(pe_s.keys()))
        cs = corr_mat(ag_s["sp2"], ag_s["sxx2"], ag_s["syy2"], ag_s["cnt2"], min_cnt=120)
        with np.errstate(invalid="ignore", divide="ignore"):
            ths = ag_s["sth2"] / ag_s["cnt2"]; dts = ag_s["sdt2"] / ag_s["cnt2"]
        ft2 = fit_2d_global(ths, dts, cs, ag_s["cnt2"], "temporal_2comp")
        fm2 = fit_2d_global(ths, dts, cs, ag_s["cnt2"], "mixed_2comp")
        fso = fit_static_ou(ths, dts, cs, ag_s["cnt2"], sig_cap=3.5, tf_cap=0.6, c0_bounds=(-0.03, 0.15), kernel="exp")
        syn_check["r2_t2"].append(ft2["w_r2"]); syn_check["rmse_t2"].append(ft2["w_rmse"])
        syn_check["r2_m2"].append(fm2["w_r2"]); syn_check["rmse_m2"].append(fm2["w_rmse"])
        syn_check["r2_so"].append(fso["w_r2"]); syn_check["rmse_so"].append(fso["w_rmse"])
        syn_check["dth0_rec"].append(fso["params"]["dth0"]); syn_check["Terr_rec"].append(fso["params"]["T_err"])
    syn_summary = {k: float(np.median(v)) for k, v in syn_check.items()}

    print(f"[analytic] OBS detNone: temp_2comp R2={ref_t2['w_r2']:.4f} (LOEO={loeo['temporal_2comp']:.4f}), "
          f"static_ou(sig<=3) R2={prof_phys[2]['w_r2']:.4f} (LOEO={loeo['static_ou_3']:.4f}), "
          f"static_ou(sig<=6) R2={prof_phys[4]['w_r2']:.4f} (LOEO={loeo['static_ou_6']:.4f})")
    print(f"[analytic] SYN comb_sp5_jit3_ar40_w25 (N=4 med): temp_2comp R2={syn_summary['r2_t2']:.4f}, "
          f"static_ou(sig<=3.5) R2={syn_summary['r2_so']:.4f} (rec dth0={syn_summary['dth0_rec']:.2f} deg, T_err={syn_summary['Terr_rec']:.2f} h)")

    return {
        "ref_temporal_2comp": {k: v for k, v in ref_t2.items() if k != "x"},
        "ref_mixed_2comp": {k: v for k, v in ref_m2.items() if k != "x"},
        "profile_physical_c0": prof_phys,
        "profile_free_c0": prof_free,
        "profile_extra_variants": prof_extra,
        "loeo_cv_detNone": loeo,
        "synthetic_sanity_sp5_jit3_ar40_w25": syn_summary,
    }


def run_paired_turnarounds(df, B_boot=1000, seed=77):
    d = df.copy()
    ok_r = (~d["hcs_clean"].values) & np.isfinite(d["VR_kms"].values) & np.isfinite(d["np_cm3"].values)
    r = d["r_rs"].values
    d["vr_rn"] = radial_normalize(d["VR_kms"].values, r, ok_r, log_eps=None, min_sd=5.0)
    d["r2np_rn"] = radial_normalize(d["np_cm3"].values * (r ** 2), r, ok_r, log_eps=1.0)
    d["tp_rn"] = radial_normalize(d["Tp_K"].values, r, ok_r, log_eps=100.0)

    el = sorted(d["enc"].unique())
    lag_bands = [(3.0, 8.0), (8.0, 16.0), (16.0, 32.0), (32.0, 60.0)]
    dphi_bins = np.array([-7.0, -5.0, -3.0, -1.0, 1.0, 3.0, 5.0, 7.0])
    dphi_cent = 0.5 * (dphi_bins[:-1] + dphi_bins[1:])
    cols_p = ["lz_pk_rn", "vr_rn", "r2np_rn", "tp_rn"]
    pe_t = {c: {e: {k: np.zeros(len(lag_bands)) for k in ("sp", "sx", "sy", "cn")} for e in el} for c in cols_p}
    pe_sh = {c: {e: {k: np.zeros(len(dphi_cent)) for k in ("sp", "sx", "sy", "cn")} for e in el} for c in cols_p}

    for e in el:
        sub = d[d["enc"] == e].sort_values("t_ns").reset_index(drop=True)
        hc = sub["hcs_clean"].values.astype(bool)
        ok_base = (~hc) & np.isfinite(sub["phi_eff"].values) & np.isfinite(sub["lat_deg"].values)
        for c in cols_p:
            ok_base = ok_base & np.isfinite(sub[c].values)
        if ok_base.sum() < 100:
            continue
        ys_map = {
            c: np.where(ok_base, (sub[c].values - np.mean(sub[c].values[ok_base])) / max(np.std(sub[c].values[ok_base]), 1e-9), np.nan)
            for c in cols_p
        }
        hcs_cs = np.concatenate([[0], np.cumsum(hc.astype(np.int32))])
        si = np.arange(0, len(sub), 3)
        t = sub["t_hr"].values[si]; phi = sub["phi_eff"].values[si]
        lat = sub["lat_deg"].values[si]; dp_dt = sub["dphi_eff"].values[si]
        ok_s = ok_base[si]
        for lag in range(6, min(len(t), 122)):
            dt = t[lag:] - t[:-lag]
            no_hcs = (hcs_cs[si[lag:] + 1] - hcs_cs[si[:-lag]]) == 0
            opp = (dp_dt[:-lag] * dp_dt[lag:]) < 0
            m = ok_s[:-lag] & ok_s[lag:] & no_hcs & opp & (dt >= 3.0) & (dt < 60.0)
            if not m.any():
                continue
            dt_m = dt[m]
            cosl = np.cos(np.radians(0.5 * (lat[lag:][m] + lat[:-lag][m])))
            sdphi = cosl * (phi[lag:][m] - phi[:-lag][m])
            dlat = lat[lag:][m] - lat[:-lag][m]
            dth = np.sqrt(sdphi ** 2 + dlat ** 2)
            for c in cols_p:
                a = ys_map[c][si[:-lag]][m]
                b = ys_map[c][si[lag:]][m]
                for k, (d0, d1) in enumerate(lag_bands):
                    mb = (dt_m >= d0) & (dt_m < d1) & (dth < 1.5)
                    if mb.any():
                        pe_t[c][e]["sp"][k] += (a[mb] * b[mb]).sum()
                        pe_t[c][e]["sx"][k] += (a[mb] ** 2).sum()
                        pe_t[c][e]["sy"][k] += (b[mb] ** 2).sum()
                        pe_t[c][e]["cn"][k] += mb.sum()
                ms = (dt_m >= 16.0) & (dt_m < 32.0) & (sdphi >= dphi_bins[0]) & (sdphi < dphi_bins[-1]) & (np.abs(dlat) < 2.0)
                if ms.any():
                    ib = np.searchsorted(dphi_bins, sdphi[ms], side="right") - 1
                    pe_sh[c][e]["sp"] += np.bincount(ib, weights=a[ms] * b[ms], minlength=len(dphi_cent))
                    pe_sh[c][e]["sx"] += np.bincount(ib, weights=a[ms] ** 2, minlength=len(dphi_cent))
                    pe_sh[c][e]["sy"] += np.bincount(ib, weights=b[ms] ** 2, minlength=len(dphi_cent))
                    pe_sh[c][e]["cn"] += np.bincount(ib, minlength=len(dphi_cent))

    rng = np.random.default_rng(seed)
    out = {"lag_bands_hr": [list(x) for x in lag_bands], "shift_centers_deg": dphi_cent.tolist(), "series": {}}
    for c in cols_p:
        tot = {k: sum(pe_t[c][e][k] for e in el) for k in ("sp", "sx", "sy", "cn")}
        r_est = tot["sp"] / np.sqrt(tot["sx"] * tot["sy"])
        b_arr = []
        for _ in range(B_boot):
            dr = rng.choice(el, size=len(el), replace=True)
            uq, mc = np.unique(dr, return_counts=True)
            bt = {k: sum(m * pe_t[c][int(e)][k] for e, m in zip(uq, mc)) for k in ("sp", "sx", "sy")}
            b_arr.append(bt["sp"] / np.maximum(np.sqrt(bt["sx"] * bt["sy"]), 1e-12))
        b_arr = np.array(b_arr)
        tsh = {k: sum(pe_sh[c][e][k] for e in el) for k in ("sp", "sx", "sy", "cn")}
        r_sh = np.where(tsh["cn"] >= 100, tsh["sp"] / np.sqrt(np.maximum(tsh["sx"] * tsh["sy"], 1e-12)), np.nan)
        b_sh = []
        for _ in range(B_boot):
            dr = rng.choice(el, size=len(el), replace=True)
            uq, mc = np.unique(dr, return_counts=True)
            bt = {k: sum(m * pe_sh[c][int(e)][k] for e, m in zip(uq, mc)) for k in ("sp", "sx", "sy", "cn")}
            b_sh.append(np.where(bt["cn"] >= 50, bt["sp"] / np.maximum(np.sqrt(bt["sx"] * bt["sy"]), 1e-12), np.nan))
        b_sh = np.array(b_sh)
        out["series"][c] = {
            "by_lag": [
                {
                    "dt_lo": float(lag_bands[k][0]), "dt_hi": float(lag_bands[k][1]),
                    "n_pairs": int(tot["cn"][k]), "r": float(r_est[k]),
                    "ci95": [float(np.percentile(b_arr[:, k], 2.5)), float(np.percentile(b_arr[:, k], 97.5))],
                }
                for k in range(len(lag_bands))
            ],
            "shift_16_32h": [
                {
                    "dphi_deg": float(dphi_cent[i]), "n_pairs": int(tsh["cn"][i]),
                    "r": float(r_sh[i]) if np.isfinite(r_sh[i]) else None,
                    "ci95": [
                        float(np.nanpercentile(b_sh[:, i], 2.5)),
                        float(np.nanpercentile(b_sh[:, i], 97.5)),
                    ] if np.isfinite(b_sh[:, i]).sum() >= 50 else [None, None],
                }
                for i in range(len(dphi_cent))
            ],
        }
        print(f"[turnaround] {c:8s} 16-32h (n={int(tot['cn'][2])}): r={r_est[2]:+.3f} [{np.percentile(b_arr[:,2],2.5):+.3f}, {np.percentile(b_arr[:,2],97.5):+.3f}]")

    # Orbit-by-orbit non-parametric Wilcoxon test across encounters with >=50 pairs at 16-32h
    valid_e = [e for e in el if pe_t["lz_pk_rn"][e]["cn"][2] >= 50]
    orb_r = {c: np.array([pe_t[c][e]["sp"][2] / np.sqrt(pe_t[c][e]["sx"][2] * pe_t[c][e]["sy"][2]) for e in valid_e]) for c in cols_p}
    orb_tests = {"n_enc": int(len(valid_e)), "lz_pk_rn_orbit_med": float(np.median(orb_r["lz_pk_rn"]))}
    for c in ("r2np_rn", "vr_rn", "tp_rn"):
        diff = orb_r[c] - orb_r["lz_pk_rn"]
        _, pw = wilcoxon(diff, alternative="greater")
        orb_tests[c] = {
            "orbit_med": float(np.median(orb_r[c])),
            "n_enc_gt_sb": int(np.sum(diff > 0)),
            "wilcoxon_p_gt_sb": float(pw),
        }
    out["orbit_wilcoxon_16_32h"] = orb_tests
    print(f"[turnaround-orbit] N_enc={len(valid_e)}: r2np p={orb_tests['r2np_rn']['wilcoxon_p_gt_sb']:.4g}, "
          f"vr p={orb_tests['vr_rn']['wilcoxon_p_gt_sb']:.4g}, tp p={orb_tests['tp_rn']['wilcoxon_p_gt_sb']:.4g}")
    return out


def run_radial_and_weighting_checks(df, B_boot=1000, seed=2026):
    pe_all, _ = build_pair_stats(df, col="lz_pk_rn", sigma_det_hr=None, stride=2)
    pe18, _ = build_pair_stats(df, col="lz_pk_rn", sigma_det_hr=None, r_range=(18.0, 35.0), stride=2)
    pe35, _ = build_pair_stats(df, col="lz_pk_rn", sigma_det_hr=None, r_range=(35.0, 80.0), stride=2)
    pe_ge18, _ = build_pair_stats(df, col="lz_pk_rn", sigma_det_hr=None, r_range=(18.0, 80.0), stride=2)

    el_all = sorted(pe_all.keys())
    el18 = sorted(pe18.keys())
    el35 = sorted(pe35.keys())
    el_ge18 = sorted(pe_ge18.keys())

    b18 = extract_corot_bands(agg_enc(pe18, el18), min_cnt=100)
    b35 = extract_corot_bands(agg_enc(pe35, el35), min_cnt=100)
    b_ge18 = extract_corot_bands(agg_enc(pe_ge18, el_ge18), min_cnt=100)

    rng = np.random.default_rng(seed)
    r18_b, r35_b, diff_b, rge18_b = [], [], [], []
    for _ in range(B_boot):
        dr = rng.choice(el_all, size=len(el_all), replace=True)
        uq, mc = np.unique(dr, return_counts=True)
        ag18 = {k: sum(m * pe18[int(e)][k] for e, m in zip(uq, mc) if int(e) in pe18) for k in ("sp2", "sxx2", "syy2", "cnt2", "sth2", "sdt2")}
        ag35 = {k: sum(m * pe35[int(e)][k] for e, m in zip(uq, mc) if int(e) in pe35) for k in ("sp2", "sxx2", "syy2", "cnt2", "sth2", "sdt2")}
        agge = {k: sum(m * pe_ge18[int(e)][k] for e, m in zip(uq, mc) if int(e) in pe_ge18) for k in ("sp2", "sxx2", "syy2", "cnt2", "sth2", "sdt2")}
        x18 = extract_corot_bands(ag18, min_cnt=80)["r_lo_me"]
        x35 = extract_corot_bands(ag35, min_cnt=100)["r_lo_me"]
        xge = extract_corot_bands(agge, min_cnt=100)["r_lo_me"]
        if np.isfinite(x18) and np.isfinite(x35):
            r18_b.append(x18); r35_b.append(x35); diff_b.append(x18 - x35)
        if np.isfinite(xge):
            rge18_b.append(xge)

    # Equal-encounter weighting (28/28 encounters) + non-parametric Wilcoxon & sign test vs Bochner 0.45
    enc_rlms, enc_cmes, enc_clos = [], [], []
    for e in el_all:
        bd = extract_corot_bands(pe_all[e], min_cnt=20)
        if np.isfinite(bd["c_me"]) and np.isfinite(bd["c_lo"]) and bd["c_me"] > 0.05:
            enc_cmes.append(bd["c_me"]); enc_clos.append(bd["c_lo"]); enc_rlms.append(bd["c_lo"] / bd["c_me"])
    enc_rlms = np.array(enc_rlms)
    n_lt_045 = int(np.sum(enc_rlms < 0.45))
    _, p_wilc_045 = wilcoxon(enc_rlms - 0.45, alternative="less")
    p_sign_045 = float(binomtest(n_lt_045, len(enc_rlms), 0.5, alternative="greater").pvalue)

    # Constant-radius (|dr| < 3 Rs) near-corotation persistence check
    sp_me = sx_me = sy_me = cn_me = 0.0
    sp_lo = sx_lo = sy_lo = cn_lo = 0.0
    for e, sub in df.groupby("enc"):
        sub = sub.sort_values("t_ns").reset_index(drop=True)
        hc = sub["hcs_clean"].values.astype(bool)
        ok = (~hc) & np.isfinite(sub["lz_pk_rn"].values) & np.isfinite(sub["phi_eff"].values) & np.isfinite(sub["lat_deg"].values)
        if ok.sum() < 100:
            continue
        y = np.where(ok, (sub["lz_pk_rn"].values - np.mean(sub["lz_pk_rn"].values[ok])) / max(np.std(sub["lz_pk_rn"].values[ok]), 1e-9), np.nan)
        hcs_cs = np.concatenate([[0], np.cumsum(hc.astype(np.int32))])
        si = np.arange(0, len(sub), 2)
        t = sub["t_hr"].values[si]; phi = sub["phi_eff"].values[si]; lat = sub["lat_deg"].values[si]; rr = sub["r_rs"].values[si]; ok_s = ok[si]
        for lag in range(3, min(len(t), 45)):
            dt = t[lag:] - t[:-lag]
            m = ok_s[:-lag] & ok_s[lag:] & ((hcs_cs[si[lag:] + 1] - hcs_cs[si[:-lag]]) == 0) & (np.abs(rr[lag:] - rr[:-lag]) < 3.0)
            if not m.any():
                continue
            cosl = np.cos(np.radians(0.5 * (lat[lag:][m] + lat[:-lag][m])))
            dth = np.sqrt((cosl * (phi[lag:][m] - phi[:-lag][m])) ** 2 + (lat[lag:][m] - lat[:-lag][m]) ** 2)
            a, b = y[si[:-lag]][m], y[si[lag:]][m]
            m_me = (dth < 1.3) & (dt[m] >= 1.25) & (dt[m] < 3.1)
            m_lo = (dth < 1.3) & (dt[m] >= 6.7) & (dt[m] < 14.0)
            if m_me.any():
                sp_me += (a[m_me] * b[m_me]).sum(); sx_me += (a[m_me] ** 2).sum(); sy_me += (b[m_me] ** 2).sum(); cn_me += m_me.sum()
            if m_lo.any():
                sp_lo += (a[m_lo] * b[m_lo]).sum(); sx_lo += (a[m_lo] ** 2).sum(); sy_lo += (b[m_lo] ** 2).sum(); cn_lo += m_lo.sum()
    c_me_dr3 = float(sp_me / np.sqrt(sx_me * sy_me))
    c_lo_dr3 = float(sp_lo / np.sqrt(sx_lo * sy_lo))
    rlm_dr3 = float(c_lo_dr3 / c_me_dr3)

    # Solar-cycle splits
    sc_out = {}
    for lab, sub_e in [("E01_E12", [e for e in el_all if e <= 12]), ("E13_E28", [e for e in el_all if e >= 13])]:
        bd = extract_corot_bands(agg_enc(pe_all, sub_e), min_cnt=100)
        rb = []
        for _ in range(B_boot):
            dr = rng.choice(sub_e, size=len(sub_e), replace=True)
            uq, mc = np.unique(dr, return_counts=True)
            ag = {k: sum(m * pe_all[int(e)][k] for e, m in zip(uq, mc)) for k in ("sp2", "sxx2", "syy2", "cnt2", "sth2", "sdt2")}
            x = extract_corot_bands(ag, min_cnt=80)["r_lo_me"]
            if np.isfinite(x):
                rb.append(x)
        sc_out[lab] = {"r_lo_me": bd["r_lo_me"], "ci95": [float(np.percentile(rb, 2.5)), float(np.percentile(rb, 97.5))], "c_far": bd["c_far"]}

    print(f"[radial] r=18-35 Rlm={b18['r_lo_me']:+.3f} vs r>=35 Rlm={b35['r_lo_me']:+.3f}, diff={b18['r_lo_me']-b35['r_lo_me']:+.3f} "
          f"[{np.percentile(diff_b,2.5):+.3f},{np.percentile(diff_b,97.5):+.3f}] | r>=18 Rlm={b_ge18['r_lo_me']:+.3f} [{np.percentile(rge18_b,2.5):+.3f},{np.percentile(rge18_b,97.5):+.3f}]")
    print(f"[equal-enc] {len(enc_rlms)}/28 valid: med Rlm={np.median(enc_rlms):.3f}, mean(Clo)/mean(Cme)={np.mean(enc_clos)/np.mean(enc_cmes):.3f}, "
          f"n<0.45={n_lt_045}/{len(enc_rlms)} (Wilcoxon p={p_wilc_045:.4g}) | |dr|<3Rs: Rlm={rlm_dr3:.3f} (n_lo={int(cn_lo)})")

    return {
        "r_18_35_r_lo_me": {"est": b18["r_lo_me"], "ci95": [float(np.percentile(r18_b, 2.5)), float(np.percentile(r18_b, 97.5))]},
        "r_ge_35_r_lo_me": {"est": b35["r_lo_me"], "ci95": [float(np.percentile(r35_b, 2.5)), float(np.percentile(r35_b, 97.5))]},
        "diff_18_35_minus_ge_35": {
            "est": float(b18["r_lo_me"] - b35["r_lo_me"]),
            "ci95": [float(np.percentile(diff_b, 2.5)), float(np.percentile(diff_b, 97.5))],
            "p_gt_0": float(np.mean(np.array(diff_b) > 0.0)),
        },
        "r_ge_18_r_lo_me": {"est": b_ge18["r_lo_me"], "ci95": [float(np.percentile(rge18_b, 2.5)), float(np.percentile(rge18_b, 97.5))]},
        "equal_encounter_weighting": {
            "n_valid_enc": int(len(enc_rlms)),
            "med_r_lo_me": float(np.median(enc_rlms)),
            "iqr_r_lo_me": [float(np.percentile(enc_rlms, 25)), float(np.percentile(enc_rlms, 75))],
            "ratio_of_means": float(np.mean(enc_clos) / np.mean(enc_cmes)),
            "n_lt_045": int(n_lt_045),
            "frac_lt_045": float(np.mean(enc_rlms < 0.45)),
            "wilcoxon_p_lt_045": float(p_wilc_045),
            "sign_p_lt_045": float(p_sign_045),
        },
        "const_radius_dr_lt_3rs": {
            "c_me": c_me_dr3, "n_me": int(cn_me), "c_lo": c_lo_dr3, "n_lo": int(cn_lo), "r_lo_me": rlm_dr3,
        },
        "solar_cycle_splits": sc_out,
    }


def run_1min_corot_24hr(m1_path, B_boot=500, seed=99):
    """Raw 1-minute un-detrended near-corotation ACF (v_ss < 0.25 deg/hr) out to 24 hr, zero enc-mean sub."""
    z1 = np.load(m1_path)
    enc = z1["enc"]; r = z1["r_rs"]; zp = z1["z_parker"]; hc = z1["hcs_6h"]; v = z1["vss24_dhr"]
    hc_clean = hc | (zp > 0.85) | (~np.isfinite(zp))
    ok = (~hc_clean) & np.isfinite(v)
    y = np.where(ok, radial_normalize(zp, r, ok, log_eps=0.005), np.nan)

    lags_min = np.array([1, 10, 30, 60, 120, 240, 360, 600, 720, 1080, 1440])
    nl = len(lags_min)
    encs = np.unique(enc)
    pe = {int(e): (np.zeros(nl), np.zeros(nl), np.zeros(nl), np.zeros(nl)) for e in encs}
    for e in encs:
        me = (enc == e)
        ye = y[me]; ve = v[me]; hce = hc_clean[me]
        oke = np.isfinite(ye) & (~hce) & np.isfinite(ve)
        if oke.sum() < 500:
            continue
        sp, sx, sy, cn = pe[int(e)]
        hcs_cs = np.concatenate([[0], np.cumsum(hce.astype(np.int32))])
        for k, L in enumerate(lags_min):
            if L >= len(ye):
                continue
            vm = 0.5 * (ve[:-L] + ve[L:])
            m = oke[:-L] & oke[L:] & ((hcs_cs[L + 1:] - hcs_cs[:-L - 1]) == 0) & (vm < 0.25)
            if not m.any():
                continue
            a, b = ye[:-L][m], ye[L:][m]
            sp[k] += (a * b).sum(); sx[k] += (a * a).sum(); sy[k] += (b * b).sum(); cn[k] += m.sum()

    tot_sp = sum(pe[int(e)][0] for e in encs)
    tot_sx = sum(pe[int(e)][1] for e in encs)
    tot_sy = sum(pe[int(e)][2] for e in encs)
    tot_cn = sum(pe[int(e)][3] for e in encs)
    c_est = tot_sp / np.maximum(np.sqrt(tot_sx * tot_sy), 1e-12)

    rng = np.random.default_rng(seed)
    bc = []
    for _ in range(B_boot):
        dr = rng.choice(encs, size=len(encs), replace=True)
        uq, mc = np.unique(dr, return_counts=True)
        bsp = sum(m * pe[int(e)][0] for e, m in zip(uq, mc))
        bsx = sum(m * pe[int(e)][1] for e, m in zip(uq, mc))
        bsy = sum(m * pe[int(e)][2] for e, m in zip(uq, mc))
        bc.append(bsp / np.maximum(np.sqrt(bsx * bsy), 1e-12))
    bc = np.array(bc)

    rows = []
    for k, L in enumerate(lags_min):
        rows.append({
            "lag_min": int(L), "lag_hr": float(L / 60.0), "n_pairs": int(tot_cn[k]),
            "c": float(c_est[k]),
            "ci95": [float(np.percentile(bc[:, k], 2.5)), float(np.percentile(bc[:, k], 97.5))],
        })
    r_12_2 = float(c_est[8] / c_est[4])
    b_r = bc[:, 8] / np.maximum(bc[:, 4], 1e-6)
    print(f"[1min-24h] v_ss<0.25 (NO enc-mean): C(2h)={c_est[4]:.3f}, C(10h)={c_est[7]:.3f}, C(12h)={c_est[8]:.3f}, C(24h)={c_est[10]:+.3f} | C(12h)/C(2h)={r_12_2:.3f} [{np.percentile(b_r,2.5):.3f},{np.percentile(b_r,97.5):.3f}]")
    return {
        "rows": rows,
        "ratio_12h_over_2h": {"est": r_12_2, "ci95": [float(np.percentile(b_r, 2.5)), float(np.percentile(b_r, 97.5))]},
    }


def run_synthetic_turnaround_and_radial_controls(df, enc_groups, n_real=8):
    """Benchmark paired opposite-leg 16-32 hr turnarounds and r=18-35 vs >=35 Rs R_lo/me on controls."""
    cols_keep = ["enc", "t_ns", "t_hr", "r_rs", "lat_deg", "phi_eff", "vss_eff", "dphi_eff",
                 "hcs_clean", "vr_near", "vbg24_kms", "dr_rs_hr", "VR_kms"]
    df_s = df[cols_keep].copy()
    el = sorted(df["enc"].unique())

    def paired_turn_16_32(df_in, col):
        sp = sx = sy = cn = 0.0
        for e in el:
            sub = df_in[df_in["enc"] == e].sort_values("t_ns").reset_index(drop=True)
            hc = sub["hcs_clean"].values.astype(bool)
            ok = (~hc) & np.isfinite(sub["phi_eff"].values) & np.isfinite(sub["lat_deg"].values) & np.isfinite(sub[col].values) & np.isfinite(sub["VR_kms"].values)
            if ok.sum() < 100:
                continue
            ys = np.where(ok, (sub[col].values - np.mean(sub[col].values[ok])) / max(np.std(sub[col].values[ok]), 1e-9), np.nan)
            hcs_cs = np.concatenate([[0], np.cumsum(hc.astype(np.int32))])
            si = np.arange(0, len(sub), 3)
            t = sub["t_hr"].values[si]; phi = sub["phi_eff"].values[si]
            lat = sub["lat_deg"].values[si]; dp = sub["dphi_eff"].values[si]
            ok_s = ok[si]
            for lag in range(32, min(len(t), 66)):
                dt = t[lag:] - t[:-lag]
                m = ok_s[:-lag] & ok_s[lag:] & ((hcs_cs[si[lag:] + 1] - hcs_cs[si[:-lag]]) == 0) & ((dp[:-lag] * dp[lag:]) < 0) & (dt >= 16.0) & (dt < 32.0)
                if not m.any():
                    continue
                cosl = np.cos(np.radians(0.5 * (lat[lag:][m] + lat[:-lag][m])))
                dth = np.sqrt((cosl * (phi[lag:][m] - phi[:-lag][m])) ** 2 + (lat[lag:][m] - lat[:-lag][m]) ** 2)
                mn = dth < 1.5
                if mn.any():
                    a, b = ys[si[:-lag]][m][mn], ys[si[lag:]][m][mn]
                    sp += (a * b).sum(); sx += (a * a).sum(); sy += (b * b).sum(); cn += mn.sum()
        return float(sp / np.sqrt(sx * sy)) if cn >= 100 else np.nan

    cases = [
        ("comb_sp5_jit3_ar40_w25",  dict(dth0=5.0, tau0=np.inf, phi_jitter_deg=3.0, sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.25)),
        ("comb_sp5_V50_ar40_w25",   dict(dth0=5.0, tau0=np.inf, ball_sig_v=50.0,    sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.25)),
        ("comb_sp5_V100_T4_a35w25", dict(dth0=5.0, tau0=np.inf, ball_sig_v=100.0, T_err_hr=4.0, sb_ar_frac=0.35, sb_ar_tau_hr=0.4, white_frac=0.25)),
        ("comb_sp5_empDV_ar40_w25", dict(dth0=5.0, tau0=np.inf, emp_dv=True,        sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.25)),
        ("comb_sp3_jit3_ar40_w20",  dict(dth0=3.0, tau0=np.inf, phi_jitter_deg=3.0, sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.20)),
        ("mix_sp5_tau3.5_a35w25",   dict(dth0=5.0, tau0=3.5,    phi_jitter_deg=0.0, sb_ar_frac=0.35, sb_ar_tau_hr=0.4, white_frac=0.25)),
    ]
    rows = []
    for nm, kw in cases:
        r_turn, r18, r35, diff = [], [], [], []
        for k in range(n_real):
            rng = np.random.default_rng(8100 + k * 29)
            df_s["y"] = generate_series(df_s, enc_groups, rng=rng, **kw)
            r_turn.append(paired_turn_16_32(df_s, "y"))
            pe18, _ = build_pair_stats(df_s, col="y", sigma_det_hr=None, r_range=(18.0, 35.0), stride=2)
            pe35, _ = build_pair_stats(df_s, col="y", sigma_det_hr=None, r_range=(35.0, 80.0), stride=2)
            x18 = extract_corot_bands(agg_enc(pe18, sorted(pe18.keys())), min_cnt=100)["r_lo_me"]
            x35 = extract_corot_bands(agg_enc(pe35, sorted(pe35.keys())), min_cnt=100)["r_lo_me"]
            r18.append(x18); r35.append(x35); diff.append(x18 - x35)
        row = {
            "scenario": nm, "n_real": int(n_real),
            "turn_16_32h_med": float(np.median(r_turn)),
            "turn_16_32h_iqr": [float(np.percentile(r_turn, 25)), float(np.percentile(r_turn, 75))],
            "r_lo_me_18_35_med": float(np.median(r18)),
            "r_lo_me_ge_35_med": float(np.median(r35)),
            "diff_18_35_minus_ge_35_med": float(np.median(diff)),
        }
        rows.append(row)
        print(f"[syn-turn-rad] {nm:25s}: turn16-32={row['turn_16_32h_med']:+.3f} | Rlm(18-35)={row['r_lo_me_18_35_med']:+.3f} Rlm(>=35)={row['r_lo_me_ge_35_med']:+.3f}")
    return rows


def run_nongaussian_and_multiscale_controls(df, enc_groups, n_real=8, rlm_hi=0.35307, cfar_lo=0.11807):
    """Test non-Gaussian static fields, two-scale OU jitter, and non-stationary Poisson connectivity jumps."""
    cols_keep = ["enc", "t_ns", "t_hr", "r_rs", "lat_deg", "phi_eff", "vss_eff", "dphi_eff",
                 "hcs_clean", "vr_near", "vbg24_kms", "dr_rs_hr", "VR_kms"]
    df_s = df[cols_keep].copy()
    t_all = df_s["t_hr"].values.astype(np.float64)
    lat_all = df_s["lat_deg"].values.astype(np.float64)
    phi_all = df_s["phi_eff"].values.astype(np.float64)

    def gen_custom(mode, rng):
        ys = np.full(len(df_s), np.nan, dtype=np.float64)
        for _, idx in enc_groups.items():
            t = t_all[idx]; lat = lat_all[idx]; phi_obs = phi_all[idx]
            ok = np.isfinite(phi_obs) & np.isfinite(lat)
            n_ok = int(ok.sum())
            if n_ok < 40:
                continue
            x = np.cos(np.radians(lat[ok])) * phi_obs[ok]
            if mode in ("logexp", "relu2"):
                x = x + ou_proc(n_ok, 1.0 / 6.0, 3.0, 6.0, rng)
            elif mode == "multiscale_jit":
                x = x + ou_proc(n_ok, 1.0 / 6.0, 2.0, 1.0, rng) + ou_proc(n_ok, 1.0 / 6.0, 3.0, 12.0, rng)
            elif mode == "poisson_jump":
                jumps = rng.random(n_ok) < (1.0 / 36.0)  # mean interval 6 hr at 10-min cadence
                step = np.where(jumps, rng.normal(0.0, 8.0, n_ok), 0.0)
                x = x + np.cumsum(step)
            s = sample_rff(x, t[ok], 5.0, np.inf, kernel="exp", n_feat=300, rng=rng)
            if mode == "logexp":
                s = np.log10(0.05 * np.exp(np.clip(1.2 * s, -6.0, 6.0)) + 0.005)
            elif mode == "relu2":
                s = np.maximum(s + 0.3, 0.0) ** 2
            s = (s - np.mean(s)) / max(np.std(s), 1e-9)
            ar = ou_proc(n_ok, 1.0 / 6.0, 1.0, 0.4, rng)
            wh = rng.normal(0.0, 1.0, n_ok)
            y = np.sqrt(0.35) * s + np.sqrt(0.40) * ar + np.sqrt(0.25) * wh
            ys[idx[ok]] = (y - np.mean(y)) / max(np.std(y), 1e-9)
        return ys

    specs = [
        ("ng_logexp_sp5_jit3_ar40w25", "logexp"),
        ("ng_relu2_sp5_jit3_ar40w25", "relu2"),
        ("ms_jit2_1h_3_12h_sp5_ar40w25", "multiscale_jit"),
        ("jump_poisson_8deg_6h_sp5_ar40w25", "poisson_jump"),
    ]
    rows = []
    for nm, mode in specs:
        rlms, cfars, crevs, n_pass = [], [], [], 0
        for k in range(n_real):
            rng = np.random.default_rng(9200 + k * 41)
            df_s["y"] = gen_custom(mode, rng)
            pe, _ = build_pair_stats(df_s, col="y", sigma_det_hr=None, stride=2)
            bd = extract_corot_bands(agg_enc(pe, sorted(pe.keys())), min_cnt=120)
            rv = compute_revisit_curve(df_s, col="y", enc_sub=True, stride=3, B_boot=0)
            c14_28 = [r["c_near"] for r in rv if r["dt_lo_hr"] == 14.0][0]
            rlms.append(bd["r_lo_me"]); cfars.append(bd["c_far"]); crevs.append(c14_28)
            if np.isfinite(bd["r_lo_me"]) and np.isfinite(bd["c_far"]) and (bd["r_lo_me"] <= rlm_hi) and (bd["c_far"] >= cfar_lo):
                n_pass += 1
        row = {
            "scenario": nm, "n_real": int(n_real),
            "r_lo_me_med": float(np.median(rlms)),
            "r_lo_me_iqr": [float(np.percentile(rlms, 25)), float(np.percentile(rlms, 75))],
            "c_far_med": float(np.median(cfars)),
            "c_rev_14_28_med": float(np.median(crevs)),
            "n_pass_joint": int(n_pass),
        }
        rows.append(row)
        print(f"[ng-ms-jump] {nm:32s}: Rlm={row['r_lo_me_med']:.3f} [{row['r_lo_me_iqr'][0]:.2f},{row['r_lo_me_iqr'][1]:.2f}] "
              f"Cfar={row['c_far_med']:+.3f} Crev={row['c_rev_14_28_med']:+.3f} pass={n_pass}/{n_real}")
    return rows


def run_oos_spatial_map_and_duty_cycle(df, enc_groups, n_real=8, B_boot=1000, seed=42):
    """Model-free data-space opposite-leg static spatial-map prediction (dt>=12 hr) + z>0.25/0.50 detNone check."""
    d = df.copy()
    ok_p = (~d["hcs_clean"].values) & np.isfinite(d["VR_kms"].values) & np.isfinite(d["np_cm3"].values)
    r = d["r_rs"].values
    d["vr_rn"] = radial_normalize(d["VR_kms"].values, r, ok_p, log_eps=None, min_sd=5.0)
    d["r2np_rn"] = radial_normalize(d["np_cm3"].values * (r ** 2), r, ok_p, log_eps=1.0)
    d["tp_rn"] = radial_normalize(d["Tp_K"].values, r, ok_p, log_eps=100.0)
    ok_sb = (~d["hcs_clean"].values) & np.isfinite(d["sb_frac_025"].values)
    d["sbf25_rn"] = radial_normalize(d["sb_frac_025"].values, r, ok_sb, log_eps=None, min_sd=0.01)
    d["sbf50_rn"] = radial_normalize(d["sb_frac_05"].values, r, ok_sb, log_eps=None, min_sd=0.005)

    # 1. High-amplitude switchback duty cycles (z>0.25, z>0.50) under detNone
    duty_out = {}
    for col in ("sbf25_rn", "sbf50_rn"):
        pe, _ = build_pair_stats(d, col=col, sigma_det_hr=None, stride=2)
        bd = extract_corot_bands(agg_enc(pe, sorted(pe.keys())), min_cnt=120)
        rv = compute_revisit_curve(d, col=col, enc_sub=True, B_boot=min(500, B_boot), stride=3)
        c14 = [row for row in rv if row["dt_lo_hr"] == 14.0][0]
        duty_out[col] = {
            "c_me": bd["c_me"], "c_lo": bd["c_lo"], "r_lo_me": bd["r_lo_me"], "c_far": bd["c_far"],
            "c_rev_14_28": c14["c_near"], "c_rev_14_28_ci95": c14["c_near_ci95"],
        }
        print(f"[duty-detNone] {col:10s}: R_lo/me={bd['r_lo_me']:.3f}, C_far={bd['c_far']:+.3f}, C_rev(14-28h)={c14['c_near']:+.3f} {c14['c_near_ci95']}")

    # 2. Data-space out-of-sample opposite-leg static spatial-map prediction (dt >= 12 hr, ell = 3 deg, dth <= 2 deg)
    def eval_oos(df_in, col, boot_B=0):
        yt_all, yp_all, eids = [], [], []
        for e, sub in df_in.groupby("enc"):
            sub = sub.sort_values("t_ns").reset_index(drop=True)
            hc = sub["hcs_clean"].values.astype(bool)
            ok = (~hc) & np.isfinite(sub["phi_eff"].values) & np.isfinite(sub["lat_deg"].values) & np.isfinite(sub[col].values) & np.isfinite(sub["VR_kms"].values) & np.isfinite(sub["np_cm3"].values) & np.isfinite(sub["Tp_K"].values)
            if ok.sum() < 100:
                continue
            y = (sub[col].values - np.mean(sub[col].values[ok])) / max(np.std(sub[col].values[ok]), 1e-9)
            hcs_cs = np.concatenate([[0], np.cumsum(hc.astype(np.int32))])
            idx = np.where(ok)[0][::2]
            if len(idx) < 40:
                continue
            t = sub["t_hr"].values[idx]; phi = sub["phi_eff"].values[idx]; lat = sub["lat_deg"].values[idx]
            dp = sub["dphi_eff"].values[idx]; yv = y[idx]
            dt = np.abs(t[:, None] - t[None, :])
            opp = (dp[:, None] * dp[None, :]) < 0
            no_hcs = (hcs_cs[np.maximum(idx[:, None], idx[None, :]) + 1] - hcs_cs[np.minimum(idx[:, None], idx[None, :])]) == 0
            cosl = np.cos(np.radians(0.5 * (lat[:, None] + lat[None, :])))
            dth = np.sqrt((cosl * (phi[:, None] - phi[None, :])) ** 2 + (lat[:, None] - lat[None, :]) ** 2)
            w = np.where(opp & no_hcs & (dt >= 12.0) & (dth <= 2.0), np.exp(-dth / 3.0), 0.0)
            ws = w.sum(axis=1)
            v = ws > 0.0
            if v.sum() < 10:
                continue
            yt_all.append(yv[v]); yp_all.append((w[v] @ yv) / ws[v]); eids.append(np.full(int(v.sum()), int(e)))
        yt = np.concatenate(yt_all); yp = np.concatenate(yp_all); eids = np.concatenate(eids)
        r_oos = float(np.corrcoef(yt, yp)[0, 1])
        encs = np.unique(eids)
        res = {"n_samples": int(len(yt)), "n_enc": int(len(encs)), "r_oos": r_oos}
        if boot_B > 0:
            rng_b = np.random.default_rng(seed)
            sl = {int(e): (yt[eids == e], yp[eids == e]) for e in encs}
            rb = [
                float(np.corrcoef(
                    np.concatenate([sl[int(e)][0] for e in dr]),
                    np.concatenate([sl[int(e)][1] for e in dr]),
                )[0, 1])
                for dr in (rng_b.choice(encs, size=len(encs), replace=True) for _ in range(boot_B))
            ]
            res["ci95"] = [float(np.percentile(rb, 2.5)), float(np.percentile(rb, 97.5))]
        return res

    obs_oos = {}
    for col in ("r2np_rn", "vr_rn", "tp_rn", "lz_pk_rn", "sbf25_rn", "sbf50_rn"):
        obs_oos[col] = eval_oos(d, col, boot_B=B_boot)
        print(f"[oos-map] OBS {col:10s} (n={obs_oos[col]['n_samples']}, E={obs_oos[col]['n_enc']}): r_OOS={obs_oos[col]['r_oos']:+.3f} [{obs_oos[col]['ci95'][0]:+.3f}, {obs_oos[col]['ci95'][1]:+.3f}]")

    cols_keep = ["enc", "t_ns", "t_hr", "r_rs", "lat_deg", "phi_eff", "vss_eff", "dphi_eff",
                 "hcs_clean", "vr_near", "vbg24_kms", "dr_rs_hr", "VR_kms", "np_cm3", "Tp_K"]
    df_s = d[cols_keep].copy()
    syn_oos = []
    for nm, kw in [
        ("comb_sp5_jit3_ar40_w25",  dict(dth0=5.0, tau0=np.inf, phi_jitter_deg=3.0, sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.25)),
        ("comb_sp5_V50_ar40_w25",   dict(dth0=5.0, tau0=np.inf, ball_sig_v=50.0,    sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.25)),
        ("comb_sp5_empDV_ar40_w25", dict(dth0=5.0, tau0=np.inf, emp_dv=True,        sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.25)),
        ("comb_sp3_jit3_ar40_w20",  dict(dth0=3.0, tau0=np.inf, phi_jitter_deg=3.0, sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.20)),
        ("mix_sp5_tau3.5_a35w25",   dict(dth0=5.0, tau0=3.5,    phi_jitter_deg=0.0, sb_ar_frac=0.35, sb_ar_tau_hr=0.4, white_frac=0.25)),
    ]:
        vals = []
        for k in range(n_real):
            rng_s = np.random.default_rng(5500 + k * 37)
            df_s["y"] = generate_series(df_s, enc_groups, rng=rng_s, **kw)
            vals.append(eval_oos(df_s, "y", boot_B=0)["r_oos"])
        row = {
            "scenario": nm, "n_real": int(n_real),
            "r_oos_med": float(np.median(vals)),
            "r_oos_iqr": [float(np.percentile(vals, 25)), float(np.percentile(vals, 75))],
            "r_oos_minmax": [float(np.min(vals)), float(np.max(vals))],
            "n_in_obs_ci": int(sum(v <= obs_oos["lz_pk_rn"]["ci95"][1] for v in vals)),
        }
        syn_oos.append(row)
        print(f"[oos-map] SYN {nm:25s}: med={row['r_oos_med']:+.3f} min/max=[{row['r_oos_minmax'][0]:+.3f},{row['r_oos_minmax'][1]:+.3f}] pass={row['n_in_obs_ci']}/{n_real}")
    return {"duty_cycle_detNone": duty_out, "oos_spatial_map_obs": obs_oos, "oos_spatial_map_syn": syn_oos}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=".tmp/pc007145/psp_10min_patch_E01_E28.csv.gz")
    ap.add_argument("--m1-npz", default=".tmp/pc007145/psp_1min_patch_E01_E28.npz")
    ap.add_argument("--out-json", default="extra_discriminator_results.json")
    ap.add_argument("--boot-B", type=int, default=1000)
    args = ap.parse_args()
    t0 = time.time()

    df = prepare_df(pd.read_csv(args.data))
    enc_groups = {int(e): g.index.values for e, g in df.groupby("enc")}

    out = {
        "analytic_static_ou_profile": run_analytic_profile_and_loeo(df, enc_groups),
        "paired_turnarounds": run_paired_turnarounds(df, B_boot=args.boot_B),
        "radial_and_weighting": run_radial_and_weighting_checks(df, B_boot=args.boot_B),
        "acf_1min_corot_24hr": run_1min_corot_24hr(args.m1_npz, B_boot=min(500, args.boot_B)),
        "synthetic_turnaround_and_radial": run_synthetic_turnaround_and_radial_controls(df, enc_groups, n_real=8),
        "nongaussian_multiscale_and_jump_controls": run_nongaussian_and_multiscale_controls(df, enc_groups, n_real=8),
        "oos_spatial_map_and_duty_cycle": run_oos_spatial_map_and_duty_cycle(df, enc_groups, n_real=8, B_boot=args.boot_B),
    }
    with open(args.out_json, "w") as f:
        json.dump(clean_json(out), f, indent=2)
    print(f"[done] Wrote {args.out_json} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()

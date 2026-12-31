#!/usr/bin/env python3
"""
Expanded static-vs-temporal mixture sensitivity analysis for PC-007145 (Review Round 2).

Evaluates static variance share f_stat (quoted both as % of total variance and as
f_stat / f_meso, the % share of the non-short-lag mesoscale signal) across:
  1. Temporal timescale sweep (tau_tm = 1.5, 2.5, 3.5 hr) at the reference static
     configuration (dth0 = 5 deg, sigma_phi = 3 deg OU, T_err = 6 hr, f_meso = 0.45),
     with N = 40 realizations per cell.
  2. Static spatial-scale & mapping-error sweep (tau_tm = 2.5 hr, f_meso = 0.45, N = 24)
     across 7 static configurations: (5 deg, 2 deg jit), (5 deg, empirical dV),
     (5 deg, V50), (5 deg, 6 deg jit), (3 deg, 3 deg jit), (10 deg, 3 deg jit),
     and (2D isotropic 5 deg, 3 deg 2D jit).
  3. Noise-split sensitivity check (f_meso = 0.40 and 0.50 at 5 deg, 3 deg jit,
     tau_tm = 2.5 hr, N = 24) and mapping-error timescale sweep (T_err = 2, 18 hr,
     N = 24), plus a +2 deg systematic opposite-leg longitude-shift check on r_OOS.
  4. Exact analytic 2D ACF additive-mixture profile and encounter-cluster bootstrap
     on the observed detNone 2D ACF (C = Af*exp(-dt/tf) + As*K_OU + At*exp(-dt/tp) + c0).

For every synthetic realization, evaluates four observed 95% encounter-bootstrap bounds:
  - 2-way ACF pincer:  R_lo/me <= 0.35307 AND C_far >= +0.11807
  - 3-way (+ revisit): 2-way AND C_rev(14-28 hr) <= +0.06182
  - OOS spatial map:   r_OOS(dt >= 12 hr) <= +0.05619
  - 4-way combined:    3-way AND r_OOS <= +0.05619

Rejection rule: a tested static fraction is classified as rejected at the <5%
realization pass-rate level when pass_rate < 0.05 (<= 1/40 for N=40, <= 1/24 for N=24).
"""
import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.optimize import minimize

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

from analyze_pc007145_v2 import (
    agg_enc,
    build_pair_stats,
    clean_json,
    corr_mat,
    extract_corot_bands,
    prepare_df,
)
from analytic_and_turnaround_tests import exact_static_ou_exp
from synthetic_validation import generate_series, revisit_14_28_fast

# Global worker state initialized once per worker process
_G_DF = None
_G_ENC_GROUPS = None
_G_ENC_ARRAYS = None
_G_OOS_PRECOMP = None
_G_OOS_SHIFT2 = None
_G_BOUNDS = None


def _build_enc_arrays(df, enc_groups):
    """Pre-extract per-encounter arrays for fast bit-exact detNone 2D pair binning."""
    out = {}
    for e, gidx in enc_groups.items():
        sub = df.iloc[gidx]
        hc = sub["hcs_clean"].values.astype(bool)
        phi = sub["phi_eff"].values.astype(np.float64)
        lat = sub["lat_deg"].values.astype(np.float64)
        t_hr = sub["t_hr"].values.astype(np.float64)
        vss = sub["vss_eff"].values.astype(np.float64)
        ok_geom = (~hc) & np.isfinite(phi) & np.isfinite(vss)
        hcs_cs = np.concatenate([[0], np.cumsum(hc.astype(np.int32))])
        idx = np.arange(0, len(sub), 2)
        out[int(e)] = {
            "gidx": gidx,
            "hc": hc,
            "ok_geom": ok_geom,
            "hcs_cs": hcs_cs,
            "idx": idx,
            "t_s": t_hr[idx],
            "phi_s": phi[idx],
            "lat_s": lat[idx],
        }
    return out


def _build_oos_precomp(df, enc_groups, require_lz=False, dphi_shift_deg=0.0):
    """Precompute exact opposite-leg kernel matrices matching analytic_and_turnaround_tests.py."""
    precomp = []
    for e, gidx in enc_groups.items():
        sub = df.iloc[gidx]
        hc = sub["hcs_clean"].values.astype(bool)
        ok = (
            (~hc)
            & np.isfinite(sub["phi_eff"].values)
            & np.isfinite(sub["lat_deg"].values)
            & np.isfinite(sub["VR_kms"].values)
            & np.isfinite(sub["np_cm3"].values)
            & np.isfinite(sub["Tp_K"].values)
        )
        if require_lz:
            ok = ok & np.isfinite(sub["lz_pk_rn"].values)
        if ok.sum() < 100:
            continue
        hcs_cs = np.concatenate([[0], np.cumsum(hc.astype(np.int32))])
        idx = np.where(ok)[0][::2]
        if len(idx) < 40:
            continue
        t = sub["t_hr"].values[idx]
        phi = sub["phi_eff"].values[idx]
        lat = sub["lat_deg"].values[idx]
        dp = sub["dphi_eff"].values[idx]
        dt = np.abs(t[:, None] - t[None, :])
        opp = (dp[:, None] * dp[None, :]) < 0
        no_hcs = (
            hcs_cs[np.maximum(idx[:, None], idx[None, :]) + 1]
            - hcs_cs[np.minimum(idx[:, None], idx[None, :])]
        ) == 0
        cosl = np.cos(np.radians(0.5 * (lat[:, None] + lat[None, :])))
        dth = np.sqrt((cosl * (phi[:, None] - phi[None, :]) + dphi_shift_deg) ** 2 + (lat[:, None] - lat[None, :]) ** 2)
        w = np.where(opp & no_hcs & (dt >= 12.0) & (dth <= 2.0), np.exp(-dth / 3.0), 0.0)
        ws = w.sum(axis=1)
        v = ws > 0.0
        if v.sum() < 10:
            continue
        W_norm = w[v] / ws[v, None]
        precomp.append((int(e), gidx, ok, idx, v, W_norm))
    return precomp


def fast_detnone_bands(y_all, enc_arrays):
    """Bit-exact equivalent of build_pair_stats(..., sigma_det_hr=None, stride=2) + extract_corot_bands."""
    th_edges = np.array([0.0, 0.25, 0.5, 0.85, 1.3, 1.9, 2.7, 3.8, 5.2, 7.0, 9.5, 13.0, 18.0, 26.0, 36.0])
    dt_edges = np.array([0.33, 0.55, 0.85, 1.25, 1.75, 2.35, 3.1, 4.0, 5.2, 6.7, 8.6, 11.0, 14.01])
    nth, ndt = len(th_edges) - 1, len(dt_edges) - 1
    sp2 = np.zeros((nth, ndt))
    sxx2 = np.zeros((nth, ndt))
    syy2 = np.zeros((nth, ndt))
    cnt2 = np.zeros((nth, ndt))
    sth2 = np.zeros((nth, ndt))
    sdt2 = np.zeros((nth, ndt))
    max_lag_idx = int(np.ceil(14.0 * 6.0 / 2)) + 1

    for ea in enc_arrays.values():
        raw_y = np.where(~ea["hc"], y_all[ea["gidx"]], np.nan)
        n_fin = int(np.isfinite(raw_y).sum())
        if n_fin <= 20:
            continue
        y_det = raw_y - np.nanmean(raw_y)
        ok = np.isfinite(y_det) & ea["ok_geom"]
        if ok.sum() < 40:
            continue
        mu = np.mean(y_det[ok])
        sd = np.std(y_det[ok])
        if not np.isfinite(sd) or sd <= 1e-12:
            continue
        ys = np.where(ok, (y_det - mu) / sd, np.nan)
        idx = ea["idx"]
        t_s = ea["t_s"]
        phi_s = ea["phi_s"]
        lat_s = ea["lat_s"]
        hcs_cs = ea["hcs_cs"]
        y_s = ys[idx]
        ok_s = np.isfinite(y_s)
        n_s = len(t_s)
        for lag in range(1, min(max_lag_idx, n_s)):
            dt = t_s[lag:] - t_s[:-lag]
            no_hcs = (hcs_cs[idx[lag:] + 1] - hcs_cs[idx[:-lag]]) == 0
            m = ok_s[:-lag] & ok_s[lag:] & no_hcs & (dt <= 14.0)
            if not np.any(m):
                continue
            dt_m = dt[m]
            dphi = phi_s[lag:][m] - phi_s[:-lag][m]
            dlat = lat_s[lag:][m] - lat_s[:-lag][m]
            cosl = np.cos(np.radians(0.5 * (lat_s[lag:][m] + lat_s[:-lag][m])))
            dth = np.sqrt((cosl * dphi) ** 2 + dlat ** 2)
            m2 = (dt_m >= dt_edges[0]) & (dt_m < dt_edges[-1]) & (dth < th_edges[-1])
            if not np.any(m2):
                continue
            y1 = y_s[:-lag][m][m2]
            y2 = y_s[lag:][m][m2]
            ith = np.searchsorted(th_edges, dth[m2], side="right") - 1
            idt = np.searchsorted(dt_edges, dt_m[m2], side="right") - 1
            fl = ith * ndt + idt
            sp2.ravel()[:] += np.bincount(fl, weights=y1 * y2, minlength=nth * ndt)
            sxx2.ravel()[:] += np.bincount(fl, weights=y1 * y1, minlength=nth * ndt)
            syy2.ravel()[:] += np.bincount(fl, weights=y2 * y2, minlength=nth * ndt)
            cnt2.ravel()[:] += np.bincount(fl, minlength=nth * ndt)
            sth2.ravel()[:] += np.bincount(fl, weights=dth[m2], minlength=nth * ndt)
            sdt2.ravel()[:] += np.bincount(fl, weights=dt_m[m2], minlength=nth * ndt)

    ag = {"sp2": sp2, "sxx2": sxx2, "syy2": syy2, "cnt2": cnt2, "sth2": sth2, "sdt2": sdt2}
    return extract_corot_bands(ag, min_cnt=120)


def fast_eval_oos(y_all, oos_precomp):
    """Exact data-space opposite-leg static spatial-map prediction r_OOS (dt >= 12 hr)."""
    yt_all, yp_all = [], []
    for _, gidx, ok, idx, v, W_norm in oos_precomp:
        ye = y_all[gidx]
        ok_y = ok & np.isfinite(ye)
        mu = np.mean(ye[ok_y])
        sd = max(np.std(ye[ok_y]), 1e-9)
        yv = (ye[idx] - mu) / sd
        yt_all.append(yv[v])
        yp_all.append(W_norm @ yv)
    return float(np.corrcoef(np.concatenate(yt_all), np.concatenate(yp_all))[0, 1])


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


def _run_cell(spec):
    """Run one mixture cell (N realizations) and return summary statistics & pass counts."""
    df_s = _G_DF.copy()
    enc_groups = _G_ENC_GROUPS
    enc_arrays = _G_ENC_ARRAYS
    oos_precomp = _G_OOS_PRECOMP
    oos_shift2 = _G_OOS_SHIFT2
    rlm_hi = _G_BOUNDS["r_lo_me_ci95_hi"]
    cfar_lo = _G_BOUNDS["c_far_ci95_lo"]
    crev_hi = _G_BOUNDS["c_rev_14_28_ci95_hi"]
    roos_hi = _G_BOUNDS["r_oos_ci95_hi"]

    rng = np.random.default_rng(spec["seed"])
    n_real = spec["n_real"]
    f_stat = spec["f_stat"]
    f_meso = spec["f_meso"]
    f_tm = max(f_meso - f_stat, 0.0)
    f_ar = spec["sb_ar_frac"]
    f_w = spec["white_frac"]

    c_me, c_lo, r_lm, c_far, c_rev, r_oos, r_oos2 = [], [], [], [], [], [], []
    for _ in range(n_real):
        y = generate_series(
            df_s, enc_groups,
            dth0=spec["dth0"], tau0=np.inf, kernel=spec["kernel"],
            ball_sig_v=spec.get("ball_sig_v", 0.0),
            emp_dv=spec.get("emp_dv", False),
            phi_jitter_deg=spec.get("phi_jitter_deg", 0.0),
            lat_jitter_deg=spec.get("lat_jitter_deg", 0.0),
            T_err_hr=spec.get("T_err_hr", 6.0),
            sb_ar_frac=f_ar, sb_ar_tau_hr=0.4, white_frac=f_w,
            mix_tm_frac=f_tm, mix_tm_tau_hr=spec["tau_tm"],
            rng=rng,
        )
        df_s["y_sim"] = y
        bd = fast_detnone_bands(y, enc_arrays)
        cr = revisit_14_28_fast(df_s, enc_groups, col="y_sim")
        ro = fast_eval_oos(y, oos_precomp)
        ro2 = fast_eval_oos(y, oos_shift2)
        c_me.append(bd["c_me"])
        c_lo.append(bd["c_lo"])
        r_lm.append(bd["r_lo_me"])
        c_far.append(bd["c_far"])
        c_rev.append(cr)
        r_oos.append(ro)
        r_oos2.append(ro2)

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

    def summ(arr):
        v = arr[np.isfinite(arr)]
        if len(v) == 0:
            return {"med": None, "iqr": [None, None], "min": None, "max": None}
        return {
            "med": float(np.median(v)),
            "iqr": [float(np.percentile(v, 25)), float(np.percentile(v, 75))],
            "min": float(np.min(v)),
            "max": float(np.max(v)),
        }

    res = {
        "grid": spec["grid"],
        "label": spec["label"],
        "static_model": spec["static_model"],
        "tau_tm_hr": float(spec["tau_tm"]),
        "f_meso": float(f_meso),
        "f_stat_total": float(f_stat),
        "f_stat_meso_share": float(f_stat / f_meso),
        "f_tm_total": float(f_tm),
        "sb_ar_frac": float(f_ar),
        "white_frac": float(f_w),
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
        "n_pass_crev": int(ok_crev.sum()),
        "n_pass_2way": int(p2.sum()),
        "n_pass_3way": int(p3.sum()),
        "n_pass_oos": int(ok_roos.sum()),
        "n_pass_oos_shift2": int(ok_roos2.sum()),
        "n_pass_4way": int(p4.sum()),
        "rate_2way": float(p2.mean()),
        "rate_3way": float(p3.mean()),
        "rate_oos": float(ok_roos.mean()),
        "rate_oos_shift2": float(ok_roos2.mean()),
        "rate_4way": float(p4.mean()),
        "rejected_2way_lt5pct": bool(p2.mean() < 0.05),
        "rejected_3way_lt5pct": bool(p3.mean() < 0.05),
        "rejected_oos_lt5pct": bool(ok_roos.mean() < 0.05),
        "rejected_4way_lt5pct": bool(p4.mean() < 0.05),
        "raw_r_lo_me": [float(x) if np.isfinite(x) else None for x in a_rlm],
        "raw_c_far": [float(x) if np.isfinite(x) else None for x in a_cfar],
        "raw_c_rev_14_28": [float(x) if np.isfinite(x) else None for x in a_crev],
        "raw_r_oos": [float(x) if np.isfinite(x) else None for x in a_roos],
    }
    print(
        f"  [{spec['grid']:12s}] {spec['label']:28s} (N={n_real:2d}): "
        f"f={f_stat*100:4.0f}% ({f_stat/f_meso*100:5.1f}% meso) | "
        f"Rlm={res['r_lo_me']['med']:+.2f} Cfar={res['c_far']['med']:+.2f} "
        f"Crev={res['c_rev_14_28']['med']:+.3f} rOOS={res['r_oos']['med']:+.3f} | "
        f"2w={res['n_pass_2way']:2d}/{n_real} 3w={res['n_pass_3way']:2d}/{n_real} "
        f"OOS={res['n_pass_oos']:2d}/{n_real} 4w={res['n_pass_4way']:2d}/{n_real}",
        flush=True,
    )
    return res


def run_analytic_mixture_analysis(df, B_boot=400, seed=2029):
    """Exact analytic additive-mixture profile and encounter bootstrap on observed detNone 2D ACF."""
    peN, _ = build_pair_stats(df, col="lz_pk_rn", sigma_det_hr=None, dt_min_hr=0.33, dt_max_hr=14.0, stride=2)
    el = sorted(peN.keys())
    agN = agg_enc(peN, el)
    cN = corr_mat(agN["sp2"], agN["sxx2"], agN["syy2"], agN["cnt2"], min_cnt=120)
    with np.errstate(invalid="ignore", divide="ignore"):
        thN = agN["sth2"] / agN["cnt2"]
        dtN = agN["sdt2"] / agN["cnt2"]

    m = np.isfinite(cN) & np.isfinite(thN) & np.isfinite(dtN) & (agN["cnt2"] > 0)
    th_v, dt_v, c_v, w_v = thN[m], dtN[m], cN[m], agN["cnt2"][m] / np.sum(agN["cnt2"][m])
    ss_tot = float(np.sum(w_v * (c_v - np.sum(w_v * c_v)) ** 2))

    def fit_fixed_alpha(th_a, dt_a, c_a, w_a, alpha_s, dth0, sig, Terr, c0_bounds=(-0.03, 0.15)):
        Ks = exact_static_ou_exp(th_a, dt_a, dth0, sig, Terr)
        def obj(p):
            Af, tf, Am, tp, c0 = p
            pr = Af * np.exp(-dt_a / tf) + Am * (alpha_s * Ks + (1.0 - alpha_s) * np.exp(-dt_a / tp)) + c0
            return float(np.sum(w_a * (c_a - pr) ** 2))
        bounds = [(0.0, 1.2), (0.05, 0.6), (0.0, 1.2), (0.8, 20.0), c0_bounds]
        best = None
        for tp0 in (1.8, 3.8):
            res = minimize(obj, [0.4, 0.4, 0.35, tp0, 0.0], method="L-BFGS-B", bounds=bounds)
            if best is None or res.fun < best.fun:
                best = res
        return best

    def fit_free_alpha(th_a, dt_a, c_a, w_a, dth0, sig, Terr, c0_bounds=(-0.03, 0.15)):
        Ks = exact_static_ou_exp(th_a, dt_a, dth0, sig, Terr)
        def obj(p):
            Af, tf, As, At, tp, c0 = p
            pr = Af * np.exp(-dt_a / tf) + As * Ks + At * np.exp(-dt_a / tp) + c0
            return float(np.sum(w_a * (c_a - pr) ** 2))
        bounds = [(0.0, 1.2), (0.05, 0.6), (0.0, 1.2), (0.0, 1.2), (0.8, 20.0), c0_bounds]
        best = None
        for s0, t0 in [(0.02, 0.35), (0.15, 0.20)]:
            res = minimize(obj, [0.4, 0.4, s0, t0, 3.8, 0.0], method="L-BFGS-B", bounds=bounds)
            if best is None or res.fun < best.fun:
                best = res
        return best

    # 1. Profile over alpha_s for (5 deg, 3 deg, 6 hr) including 28-fold LOEO-CV
    alphas = [0.0, 2.0 / 9.0, 1.0 / 3.0, 4.0 / 9.0, 5.0 / 9.0, 2.0 / 3.0, 7.0 / 9.0, 8.0 / 9.0, 1.0]
    prof_rows = []
    for alpha_s in alphas:
        best = fit_fixed_alpha(th_v, dt_v, c_v, w_v, alpha_s, 5.0, 3.0, 6.0)
        Af, tf, Am, tp, c0 = best.x
        # 28-fold LOEO-CV at this alpha_s
        sse_loeo = 0.0
        wt_loeo = 0.0
        for hold in el:
            tr = [e for e in el if e != hold]
            atr = agg_enc(peN, tr)
            ate = agg_enc(peN, [hold])
            ctr = corr_mat(atr["sp2"], atr["sxx2"], atr["syy2"], atr["cnt2"], min_cnt=120)
            cte = corr_mat(ate["sp2"], ate["sxx2"], ate["syy2"], ate["cnt2"], min_cnt=15)
            with np.errstate(invalid="ignore", divide="ignore"):
                thtr = atr["sth2"] / atr["cnt2"]
                dttr = atr["sdt2"] / atr["cnt2"]
                thte = ate["sth2"] / ate["cnt2"]
                dtte = ate["sdt2"] / ate["cnt2"]
            mtr = np.isfinite(ctr) & np.isfinite(thtr) & np.isfinite(dttr) & (atr["cnt2"] > 0)
            mte = np.isfinite(cte) & np.isfinite(thte) & np.isfinite(dtte)
            if mte.sum() < 5:
                continue
            ftr = fit_fixed_alpha(thtr[mtr], dttr[mtr], ctr[mtr], atr["cnt2"][mtr] / atr["cnt2"][mtr].sum(), alpha_s, 5.0, 3.0, 6.0)
            p_Af, p_tf, p_Am, p_tp, p_c0 = ftr.x
            Ks_te = exact_static_ou_exp(thte[mte], dtte[mte], 5.0, 3.0, 6.0)
            pr_te = p_Af * np.exp(-dtte[mte] / p_tf) + p_Am * (alpha_s * Ks_te + (1.0 - alpha_s) * np.exp(-dtte[mte] / p_tp)) + p_c0
            w_te = ate["cnt2"][mte]
            sse_loeo += float(np.sum(w_te * (cte[mte] - pr_te) ** 2))
            wt_loeo += float(np.sum(w_te))
        row = {
            "alpha_s_meso": float(alpha_s),
            "f_stat_equiv_at_045": float(0.45 * alpha_s),
            "w_r2": float(1.0 - best.fun / ss_tot),
            "w_rmse": float(np.sqrt(best.fun)),
            "loeo_cv": float(np.sqrt(sse_loeo / wt_loeo)),
            "params": {"Af": float(Af), "tf": float(tf), "Am": float(Am), "tp": float(tp), "c0": float(c0)},
        }
        prof_rows.append(row)
        print(
            f"  [analytic-mix] alpha_s={alpha_s:.3f} (f_tot~{0.45*alpha_s:.2f}): "
            f"R2={row['w_r2']:.4f} RMSE={row['w_rmse']:.4f} LOEO={row['loeo_cv']:.4f} tp={tp:.2f} c0={c0:+.4f}",
            flush=True,
        )

    # 2. Free alpha_s fits across 4 (dth0, sig_phi) static templates + encounter bootstrap on reference (5, 3, 6)
    free_models = {}
    for lbl, (d0, sg, te) in [
        ("sp5_jit3_T6", (5.0, 3.0, 6.0)),
        ("sp5_jit6_T6", (5.0, 6.0, 6.0)),
        ("sp3_jit3_T6", (3.0, 3.0, 6.0)),
        ("sp10_jit3_T6", (10.0, 3.0, 6.0)),
    ]:
        fb = fit_free_alpha(th_v, dt_v, c_v, w_v, d0, sg, te)
        Af, tf, As, At, tp, c0 = fb.x
        free_models[lbl] = {
            "dth0": d0, "sig_phi": sg, "T_err": te,
            "w_r2": float(1.0 - fb.fun / ss_tot),
            "w_rmse": float(np.sqrt(fb.fun)),
            "As": float(As), "At": float(At),
            "alpha_s_meso": float(As / max(As + At, 1e-12)),
            "tp": float(tp), "c0": float(c0),
        }

    # Encounter-cluster bootstrap for free alpha_s at (5 deg, 3 deg, 6 hr)
    rng = np.random.default_rng(seed)
    b_alpha, b_as = [], []
    for _ in range(B_boot):
        dr = rng.choice(el, size=len(el), replace=True)
        uq, mc = np.unique(dr, return_counts=True)
        agb = {k: sum(m_ * peN[int(e)][k] for e, m_ in zip(uq, mc)) for k in ("sp2", "sxx2", "syy2", "cnt2", "sth2", "sdt2")}
        cb = corr_mat(agb["sp2"], agb["sxx2"], agb["syy2"], agb["cnt2"], min_cnt=120)
        with np.errstate(invalid="ignore", divide="ignore"):
            thb = agb["sth2"] / agb["cnt2"]
            dtb = agb["sdt2"] / agb["cnt2"]
        mb = np.isfinite(cb) & np.isfinite(thb) & np.isfinite(dtb) & (agb["cnt2"] > 0)
        fb = fit_free_alpha(thb[mb], dtb[mb], cb[mb], agb["cnt2"][mb] / agb["cnt2"][mb].sum(), 5.0, 3.0, 6.0)
        _, _, As, At, _, _ = fb.x
        b_alpha.append(float(As / max(As + At, 1e-12)))
        b_as.append(float(As))
    b_alpha = np.array(b_alpha)
    b_as = np.array(b_as)
    boot_summary = {
        "B": int(B_boot),
        "alpha_s_meso_est": free_models["sp5_jit3_T6"]["alpha_s_meso"],
        "alpha_s_meso_med": float(np.median(b_alpha)),
        "alpha_s_meso_ci95": [float(np.percentile(b_alpha, 2.5)), float(np.percentile(b_alpha, 97.5))],
        "alpha_s_meso_p95": float(np.percentile(b_alpha, 95.0)),
        "As_est": free_models["sp5_jit3_T6"]["As"],
        "As_ci95": [float(np.percentile(b_as, 2.5)), float(np.percentile(b_as, 97.5))],
        "As_p95": float(np.percentile(b_as, 95.0)),
    }
    print(
        f"  [analytic-boot] FREE (5deg,3deg,6h) alpha_s={boot_summary['alpha_s_meso_est']:.3f} "
        f"med={boot_summary['alpha_s_meso_med']:.3f} 95%CI={boot_summary['alpha_s_meso_ci95']} "
        f"(p95={boot_summary['alpha_s_meso_p95']:.3f}); As={boot_summary['As_est']:.3f} p95={boot_summary['As_p95']:.3f}",
        flush=True,
    )
    return {
        "profile_sp5_jit3_T6": prof_rows,
        "free_models": free_models,
        "boot_free_sp5_jit3_T6": boot_summary,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=".tmp/pc007145/psp_10min_patch_E01_E28.csv.gz")
    ap.add_argument("--analysis", default="analysis_results.json")
    ap.add_argument("--extra", default="extra_discriminator_results.json")
    ap.add_argument("--out-json", default="mixture_sensitivity_results.json")
    ap.add_argument("--n-primary", type=int, default=40)
    ap.add_argument("--n-secondary", type=int, default=24)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    t0 = time.time()

    # Load exact observed 95% encounter-bootstrap bounds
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
    print(f"[init] Observed 95% CI bounds: {bounds}", flush=True)

    # Sanity verify bit-exactness of fast_detnone_bands vs build_pair_stats on real data
    df = prepare_df(pd.read_csv(args.data))
    enc_groups = {int(e): g.index.values for e, g in df.groupby("enc")}
    ea = _build_enc_arrays(df, enc_groups)
    bd_fast = fast_detnone_bands(df["lz_pk_rn"].values, ea)
    bd_orig = uc["det_comparison"]["detNone"]["bands"]
    max_diff = max(abs(bd_fast[k] - bd_orig[k]) for k in ("c_sh", "c_me", "c_lo", "r_lo_me", "c_far"))
    assert max_diff < 1e-12, f"fast_detnone_bands mismatch: {max_diff}"
    oos_pre = _build_oos_precomp(df, enc_groups, require_lz=True)
    roos_fast = fast_eval_oos(df["lz_pk_rn"].values, oos_pre)
    assert abs(roos_fast - obs_oos["r_oos"]) < 1e-12, f"fast_eval_oos mismatch: {roos_fast} vs {obs_oos['r_oos']}"
    print(f"[verify] Bit-exact helper checks passed (max_diff={max_diff:.2e}, r_OOS={roos_fast:+.6f})", flush=True)

    # 1. Analytic mixture profile & bootstrap
    print("\n[analytic] Running analytic 2D ACF mixture profile & bootstrap...", flush=True)
    analytic_mix = run_analytic_mixture_analysis(df, B_boot=400, seed=2029)

    # 2. Build synthetic mixture grids
    specs = []
    seed_id = 10000

    # Grid 1: Temporal timescale sweep at reference (5 deg, 3 deg jitter, T_err=6 hr, f_meso=0.45)
    f_list_1 = [0.00, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45]
    for tau_tm in (1.5, 2.5, 3.5):
        for f_st in f_list_1:
            seed_id += 137
            specs.append(dict(
                grid="tau_sweep",
                label=f"sp5_jit3_tau{tau_tm:.1f}_f{int(round(f_st*100)):02d}",
                static_model="sp5_jit3_T6",
                dth0=5.0, kernel="exp", phi_jitter_deg=3.0, T_err_hr=6.0,
                tau_tm=tau_tm, f_meso=0.45, f_stat=f_st, sb_ar_frac=0.30, white_frac=0.25,
                n_real=args.n_primary, seed=seed_id,
            ))

    # Grid 2: Static spatial scale & mapping error sweep at tau_tm = 2.5 hr, f_meso = 0.45
    static_models = [
        ("sp5_jit2_T6",    dict(dth0=5.0,  kernel="exp",   phi_jitter_deg=2.0, T_err_hr=6.0)),
        ("sp5_empDV",      dict(dth0=5.0,  kernel="exp",   emp_dv=True)),
        ("sp5_V50_T6",     dict(dth0=5.0,  kernel="exp",   ball_sig_v=50.0, T_err_hr=6.0)),
        ("sp5_jit6_T6",    dict(dth0=5.0,  kernel="exp",   phi_jitter_deg=6.0, T_err_hr=6.0)),
        ("sp3_jit3_T6",    dict(dth0=3.0,  kernel="exp",   phi_jitter_deg=3.0, T_err_hr=6.0)),
        ("sp10_jit3_T6",   dict(dth0=10.0, kernel="exp",   phi_jitter_deg=3.0, T_err_hr=6.0)),
        ("sp5_2D_jit3_T6", dict(dth0=5.0,  kernel="exp2d", phi_jitter_deg=3.0, lat_jitter_deg=3.0, T_err_hr=6.0)),
    ]
    f_list_2 = [0.10, 0.20, 0.25, 0.30, 0.35, 0.45]
    for sm_name, sm_kw in static_models:
        for f_st in f_list_2:
            seed_id += 137
            row_spec = dict(
                grid="model_sweep",
                label=f"{sm_name}_tau2.5_f{int(round(f_st*100)):02d}",
                static_model=sm_name,
                tau_tm=2.5, f_meso=0.45, f_stat=f_st, sb_ar_frac=0.30, white_frac=0.25,
                n_real=args.n_secondary, seed=seed_id,
            )
            row_spec.update(sm_kw)
            specs.append(row_spec)

    # Grid 3: Noise-split sensitivity (f_meso = 0.40 and 0.50) at reference (5 deg, 3 deg jit, tau=2.5 hr)
    for f_meso, f_ar, f_w in [(0.40, 0.35, 0.25), (0.50, 0.30, 0.20)]:
        for share in (4.0 / 9.0, 2.0 / 3.0, 7.0 / 9.0, 1.0):
            f_st = round(f_meso * share, 4)
            seed_id += 137
            specs.append(dict(
                grid="noise_split",
                label=f"fmeso{int(round(f_meso*100))}_sh{int(round(share*100)):03d}",
                static_model="sp5_jit3_T6",
                dth0=5.0, kernel="exp", phi_jitter_deg=3.0, T_err_hr=6.0,
                tau_tm=2.5, f_meso=f_meso, f_stat=f_st, sb_ar_frac=f_ar, white_frac=f_w,
                n_real=args.n_secondary, seed=seed_id,
            ))

    # Grid 4: Mapping-error correlation timescale sweep (T_err = 2 hr and 18 hr) at (5 deg, 3 deg jit, tau=2.5 hr)
    for terr in (2.0, 18.0):
        for f_st in (0.20, 0.30, 0.35, 0.45):
            seed_id += 137
            specs.append(dict(
                grid="terr_sweep",
                label=f"sp5_jit3_T{int(terr):02d}_tau2.5_f{int(round(f_st*100)):02d}",
                static_model=f"sp5_jit3_T{int(terr)}",
                dth0=5.0, kernel="exp", phi_jitter_deg=3.0, T_err_hr=terr,
                tau_tm=2.5, f_meso=0.45, f_stat=f_st, sb_ar_frac=0.30, white_frac=0.25,
                n_real=args.n_secondary, seed=seed_id,
            ))

    n_tot_reals = sum(s["n_real"] for s in specs)
    print(f"\n[mc] Running {len(specs)} mixture cells ({n_tot_reals} realizations) on {args.workers} workers...", flush=True)
    with ProcessPoolExecutor(max_workers=args.workers, initializer=_init_worker, initargs=(args.data, bounds)) as ex_pool:
        cells = list(ex_pool.map(_run_cell, specs))

    out = {
        "obs_ci_bounds": bounds,
        "rejection_rule": "Reject a tested static variance fraction when empirical realization pass rate < 5% (<=1/40 for N=40 primary sweep, <=1/24 for N=24 secondary sweeps).",
        "analytic_mixture_detNone": analytic_mix,
        "cells": cells,
    }
    with open(args.out_json, "w") as f:
        json.dump(clean_json(out), f, indent=2)
    print(f"\n[done] Wrote {args.out_json} ({len(cells)} cells, {n_tot_reals} realizations) in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

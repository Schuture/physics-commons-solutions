#!/usr/bin/env python3
"""
PC-007145 v2: Rigorous spatiotemporal separation of PSP switchback-patch modulation
across ALL 28 encounters (E01-E28, 2018-11 to 2026-06, r = 9.8-74.3 Rs, v_ss = 0.04-5.14 deg/hr).

Key methodological fixes over v1 (documented in solution.md):
  1. Removes the perihelion U-shaped z(r) dip artifact via empirical radial mean+std
     normalization (and log transform), plus masks the 4-hr E26 polarity blip (z_parker>0.85).
  2. Retains r < 17 Rs ultra-fast perihelion cuts (v_ss = 2.0-5.14 deg/hr) where COHO1HR
     omits VR (since r_dot ~ 0 makes v_ss agree with pure orbital v_sc to <0.2%).
  3. Multi-seed global grid optimization prevents L-BFGS-B sticking at seed values.
  4. Separates fast (<30 min) Alfvén/individual-SB decorrelation from mesoscale patch
     modulation using BOTH 1-min ACF ratios C(120m)/C(30m), C(60m)/C(10m) AND a 2-component
     2D space-time ACF fit, plus direct 48-hr PSD P(f) vs P(k_phi) invariance tests.
  5. Fixes gauss_detrend_1d kernel-length edge case for short benchmark windows (Shi+2022).
"""
import argparse
import json
import os
import time

import numpy as np
import pandas as pd
from scipy.optimize import minimize

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")


def gauss_detrend_1d(x, sigma_pts, min_weight=0.25):
    """NaN-aware Gaussian high-pass filter; handles len(x) < kernel length safely."""
    n = len(x)
    if n == 0:
        return x.copy()
    m = np.isfinite(x).astype(np.float64)
    v = np.where(np.isfinite(x), x, 0.0)
    hw = min(int(np.ceil(3.0 * sigma_pts)), max(n - 1, 1))
    k = np.arange(-hw, hw + 1, dtype=np.float64)
    w = np.exp(-0.5 * (k / sigma_pts) ** 2)
    w /= w.sum()
    num = np.convolve(v, w, mode="full")[hw:hw + n]
    den = np.convolve(m, w, mode="full")[hw:hw + n]
    with np.errstate(invalid="ignore", divide="ignore"):
        base = num / den
    base[den < min_weight] = np.nan
    return x - base


def smooth_1d_nan(x, sigma_pts, min_weight=0.5):
    if sigma_pts <= 0:
        return x.copy()
    n = len(x)
    m = np.isfinite(x).astype(np.float64)
    v = np.where(np.isfinite(x), x, 0.0)
    hw = min(int(np.ceil(3.0 * sigma_pts)), max(n - 1, 1))
    k = np.arange(-hw, hw + 1, dtype=np.float64)
    w = np.exp(-0.5 * (k / sigma_pts) ** 2)
    w /= w.sum()
    num = np.convolve(v, w, mode="full")[hw:hw + n]
    den = np.convolve(m, w, mode="full")[hw:hw + n]
    with np.errstate(invalid="ignore", divide="ignore"):
        out = num / den
    out[den < min_weight] = np.nan
    return out


def radial_normalize(values, r_rs, ok_mask, log_eps=None, min_sd=0.02):
    """Empirical radial mean/std standardization using smooth bin interpolation."""
    raw = np.log10(np.maximum(values, 0.0) + log_eps) if log_eps is not None else values.astype(np.float64)
    rb = np.array([9.0, 11.0, 13.0, 15.0, 17.0, 20.0, 24.0, 29.0, 35.0, 42.0, 50.0, 60.0, 76.0])
    rm = 0.5 * (rb[:-1] + rb[1:])
    mu = np.full(len(rm), np.nan)
    sd = np.full(len(rm), np.nan)
    for i in range(len(rm)):
        sel = ok_mask & np.isfinite(raw) & (r_rs >= rb[i]) & (r_rs < rb[i + 1])
        if sel.sum() >= 30:
            mu[i] = np.mean(raw[sel])
            sd[i] = np.std(raw[sel])
    good = np.isfinite(mu) & np.isfinite(sd)
    mu_i = np.interp(r_rs, rm[good], mu[good])
    sd_i = np.maximum(np.interp(r_rs, rm[good], sd[good]), min_sd)
    return (raw - mu_i) / sd_i


def prepare_df(df):
    """Attach clean HCS mask, orbital-fallback phi_ss/v_ss, and radial-normalized indicators."""
    d = df.sort_values(["enc", "t_ns"]).reset_index(drop=True).copy()
    # Clean HCS mask: exclude 4-hr E26 brief polarity inversion (z_parker > 0.85) as well
    d["hcs_clean"] = d["hcs_6h"].values.astype(bool) | (d["z_parker"].values > 0.85)
    # Fallback phi_ss / v_ss for r < 17 Rs where COHO1HR drops VR (r_dot~0 => agrees to <0.2%!)
    d["phi_eff"] = np.where(np.isfinite(d["phi_ss24_deg"].values), d["phi_ss24_deg"].values, d["phi_ss_c350_deg"].values)
    d["vss_eff"] = np.where(np.isfinite(d["vss24_dhr"].values), d["vss24_dhr"].values, d["vsc_dhr"].values)
    d["dphi_eff"] = np.where(np.isfinite(d["dphi_ss24_dhr"].values), d["dphi_ss24_dhr"].values, d["dphi_sc_dhr"].values)

    ok_r = (~d["hcs_clean"].values) & np.isfinite(d["z_parker"].values)
    r = d["r_rs"].values
    d["lz_pk_rn"] = radial_normalize(d["z_parker"].values, r, ok_r, log_eps=0.005)
    d["lz_pk_eps4_rn"] = radial_normalize(d["z_parker"].values, r, ok_r, log_eps=1e-4)
    d["z_pk_rn"] = radial_normalize(d["z_parker"].values, r, ok_r, log_eps=None, min_sd=0.01)
    d["ldB_pk_rn"] = radial_normalize(d["dB_parker"].values, r, ok_r, log_eps=0.05)
    d["z_m24_rn"] = radial_normalize(d["z_mode24"].values, r, ok_r, log_eps=None, min_sd=0.01)
    d["lz_m24_rn"] = radial_normalize(d["z_mode24"].values, r, ok_r, log_eps=0.005)
    d["sb025_rn"] = radial_normalize(d["sb_frac_025"].values, r, ok_r, log_eps=None, min_sd=0.02)
    d["sb05_rn"] = radial_normalize(d["sb_frac_05"].values, r, ok_r, log_eps=None, min_sd=0.01)
    d["z_rad_rn"] = radial_normalize(d["z_radial"].values, r, ok_r, log_eps=0.005)
    d["dBmag_rn"] = radial_normalize(d["dBmag_rel"].values, r, ok_r, log_eps=0.01)
    return d


def build_pair_stats(
    df, col="lz_pk_rn", hcs_col="hcs_clean", phi_col="phi_eff", v_col="vss_eff",
    sigma_det_hr=20.0, sigma_sm_min=0.0, dt_min_hr=0.33, dt_max_hr=14.0,
    stride=2, require_vr=False, enc_subset=None, r_range=None, leg=None,
    v_edges=None,
):
    th_edges = np.array([0.0, 0.25, 0.5, 0.85, 1.3, 1.9, 2.7, 3.8, 5.2, 7.0, 9.5, 13.0, 18.0, 26.0, 36.0])
    dt_edges = np.array([0.33, 0.55, 0.85, 1.25, 1.75, 2.35, 3.1, 4.0, 5.2, 6.7, 8.6, 11.0, 14.01])
    if dt_min_hr > 0.33:
        dt_edges = np.concatenate([[dt_min_hr], dt_edges[dt_edges > dt_min_hr]])

    sphi_edges = np.linspace(-18.0, 18.0, 37)
    sdt_edges = np.array([0.33, 0.75, 1.35, 2.2, 3.3, 4.8, 6.8, 9.5, 14.01])
    if v_edges is None:
        v_edges = np.array([0.0, 0.15, 0.30, 0.55, 1.00, 1.80, 3.00, 5.60])
    vdt_edges = np.array([0.16, 0.34, 0.55, 0.85, 1.25, 1.75, 2.35, 3.2, 4.5, 6.5, 9.5, 13.0])

    nth, ndt = len(th_edges) - 1, len(dt_edges) - 1
    nsph, nsdt = len(sphi_edges) - 1, len(sdt_edges) - 1
    nv, nvdt = len(v_edges) - 1, len(vdt_edges) - 1

    per_enc = {}
    max_lag_idx = int(np.ceil(dt_max_hr * 6.0 / stride)) + 1
    encs = sorted(df["enc"].unique())
    if enc_subset is not None:
        encs = [e for e in encs if e in enc_subset]

    for enc in encs:
        sub = df[df["enc"] == enc].sort_values("t_ns").reset_index(drop=True)
        hcs = sub[hcs_col].values.astype(bool)
        raw_y = sub[col].values.astype(np.float64)
        if sigma_sm_min > 0:
            raw_y = smooth_1d_nan(np.where(~hcs, raw_y, np.nan), sigma_sm_min / 10.0)
        raw_y = np.where(~hcs, raw_y, np.nan)
        if sigma_det_hr is not None and np.isfinite(sigma_det_hr):
            y_det = gauss_detrend_1d(raw_y, sigma_det_hr * 6.0)
        else:
            y_det = raw_y - np.nanmean(raw_y) if np.isfinite(raw_y).sum() > 20 else np.full_like(raw_y, np.nan)

        ok = np.isfinite(y_det) & (~hcs) & np.isfinite(sub[phi_col].values) & np.isfinite(sub[v_col].values)
        if require_vr:
            ok = ok & sub["vr_near"].values.astype(bool)
        if r_range is not None:
            ok = ok & (sub["r_rs"].values >= r_range[0]) & (sub["r_rs"].values < r_range[1])
        if leg == "in":
            ok = ok & (sub["dr_rs_hr"].values < 0)
        elif leg == "out":
            ok = ok & (sub["dr_rs_hr"].values > 0)
        elif leg == "pro":
            ok = ok & (sub["dphi_eff"].values > 0.25)
        elif leg == "ret":
            ok = ok & (sub["dphi_eff"].values < -0.10)
        if ok.sum() < 40:
            continue

        # Standardize per encounter (wait: do NOT inflate r<17 variance separately; already radial-normalized!)
        mu = np.mean(y_det[ok])
        sd = np.std(y_det[ok])
        if not np.isfinite(sd) or sd <= 1e-12:
            continue
        ys = np.where(ok, (y_det - mu) / sd, np.nan)
        hcs_cs = np.concatenate([[0], np.cumsum(hcs.astype(np.int32))])

        idx = np.arange(0, len(sub), stride)
        t_s = sub["t_hr"].values[idx].astype(np.float64)
        phi_s = sub[phi_col].values[idx].astype(np.float64)
        lat_s = sub["lat_deg"].values[idx].astype(np.float64)
        r_s = sub["r_rs"].values[idx].astype(np.float64)
        v_s = sub[v_col].values[idx].astype(np.float64)
        y_s = ys[idx]
        ok_s = np.isfinite(y_s)

        sp2 = np.zeros((nth, ndt)); sxx2 = np.zeros((nth, ndt)); syy2 = np.zeros((nth, ndt))
        cnt2 = np.zeros((nth, ndt)); sth2 = np.zeros((nth, ndt)); sdt2 = np.zeros((nth, ndt)); sr2 = np.zeros((nth, ndt))
        sps = np.zeros((nsph, nsdt)); sxxs = np.zeros((nsph, nsdt)); syys = np.zeros((nsph, nsdt)); cnts = np.zeros((nsph, nsdt))
        spv = np.zeros((nv, nvdt)); sxxv = np.zeros((nv, nvdt)); syyv = np.zeros((nv, nvdt)); cntv = np.zeros((nv, nvdt))
        sv_sum = np.zeros(nv); svr_sum = np.zeros(nv); sv_cnt = np.zeros(nv)

        n_s = len(t_s)
        for lag in range(1, min(max_lag_idx, n_s)):
            dt = t_s[lag:] - t_s[:-lag]
            no_hcs = (hcs_cs[idx[lag:] + 1] - hcs_cs[idx[:-lag]]) == 0
            m = ok_s[:-lag] & ok_s[lag:] & no_hcs & (dt <= dt_max_hr)
            if not np.any(m):
                continue
            dt_m = dt[m]
            y1 = y_s[:-lag][m]; y2 = y_s[lag:][m]
            prod = y1 * y2; xx = y1 * y1; yy = y2 * y2
            dphi = phi_s[lag:][m] - phi_s[:-lag][m]
            dlat = lat_s[lag:][m] - lat_s[:-lag][m]
            cosl = np.cos(np.radians(0.5 * (lat_s[lag:][m] + lat_s[:-lag][m])))
            dth = np.sqrt((cosl * dphi) ** 2 + dlat ** 2)
            rm = 0.5 * (r_s[:-lag][m] + r_s[lag:][m])
            vm = 0.5 * (v_s[:-lag][m] + v_s[lag:][m])

            m2 = (dt_m >= dt_edges[0]) & (dt_m < dt_edges[-1]) & (dth < th_edges[-1])
            if np.any(m2):
                ith = np.searchsorted(th_edges, dth[m2], side="right") - 1
                idt = np.searchsorted(dt_edges, dt_m[m2], side="right") - 1
                fl = ith * ndt + idt
                sp2.ravel()[:] += np.bincount(fl, weights=prod[m2], minlength=nth * ndt)
                sxx2.ravel()[:] += np.bincount(fl, weights=xx[m2], minlength=nth * ndt)
                syy2.ravel()[:] += np.bincount(fl, weights=yy[m2], minlength=nth * ndt)
                cnt2.ravel()[:] += np.bincount(fl, minlength=nth * ndt)
                sth2.ravel()[:] += np.bincount(fl, weights=dth[m2], minlength=nth * ndt)
                sdt2.ravel()[:] += np.bincount(fl, weights=dt_m[m2], minlength=nth * ndt)
                sr2.ravel()[:] += np.bincount(fl, weights=rm[m2], minlength=nth * ndt)

            sdphi = cosl * dphi
            ms = (sdphi >= sphi_edges[0]) & (sdphi < sphi_edges[-1]) & (dt_m >= sdt_edges[0]) & (dt_m < sdt_edges[-1])
            if np.any(ms):
                isph = np.searchsorted(sphi_edges, sdphi[ms], side="right") - 1
                isdt = np.searchsorted(sdt_edges, dt_m[ms], side="right") - 1
                fs = isph * nsdt + isdt
                sps.ravel()[:] += np.bincount(fs, weights=prod[ms], minlength=nsph * nsdt)
                sxxs.ravel()[:] += np.bincount(fs, weights=xx[ms], minlength=nsph * nsdt)
                syys.ravel()[:] += np.bincount(fs, weights=yy[ms], minlength=nsph * nsdt)
                cnts.ravel()[:] += np.bincount(fs, minlength=nsph * nsdt)

            mv = (vm >= v_edges[0]) & (vm < v_edges[-1]) & (dt_m >= vdt_edges[0]) & (dt_m < vdt_edges[-1])
            if np.any(mv):
                iv = np.searchsorted(v_edges, vm[mv], side="right") - 1
                ivdt = np.searchsorted(vdt_edges, dt_m[mv], side="right") - 1
                fv = iv * nvdt + ivdt
                spv.ravel()[:] += np.bincount(fv, weights=prod[mv], minlength=nv * nvdt)
                sxxv.ravel()[:] += np.bincount(fv, weights=xx[mv], minlength=nv * nvdt)
                syyv.ravel()[:] += np.bincount(fv, weights=yy[mv], minlength=nv * nvdt)
                cntv.ravel()[:] += np.bincount(fv, minlength=nv * nvdt)
                sv_sum += np.bincount(iv, weights=vm[mv], minlength=nv)
                svr_sum += np.bincount(iv, weights=rm[mv], minlength=nv)
                sv_cnt += np.bincount(iv, minlength=nv)

        per_enc[int(enc)] = {
            "sp2": sp2, "sxx2": sxx2, "syy2": syy2, "cnt2": cnt2, "sth2": sth2, "sdt2": sdt2, "sr2": sr2,
            "sps": sps, "sxxs": sxxs, "syys": syys, "cnts": cnts,
            "spv": spv, "sxxv": sxxv, "syyv": syyv, "cntv": cntv, "sv_sum": sv_sum, "svr_sum": svr_sum, "sv_cnt": sv_cnt,
        }

    meta = {
        "th_edges": th_edges, "dt_edges": dt_edges,
        "sphi_edges": sphi_edges, "sdt_edges": sdt_edges,
        "sphi_cent": 0.5 * (sphi_edges[:-1] + sphi_edges[1:]),
        "sdt_cent": 0.5 * (sdt_edges[:-1] + sdt_edges[1:]),
        "v_edges": v_edges, "vdt_edges": vdt_edges,
        "vdt_cent": 0.5 * (vdt_edges[:-1] + vdt_edges[1:]),
    }
    return per_enc, meta


def agg_enc(per_enc, enc_list):
    keys = list(next(iter(per_enc.values())).keys())
    ag = {k: np.zeros_like(per_enc[enc_list[0]][k]) for k in keys}
    for e in enc_list:
        for k in keys:
            ag[k] += per_enc[e][k]
    return ag


def corr_mat(sp, sx, sy, cnt, min_cnt=120):
    with np.errstate(invalid="ignore", divide="ignore"):
        c = sp / np.sqrt(sx * sy)
    c[cnt < min_cnt] = np.nan
    return c


def fit_2d_global(th, dt, c_obs, w, model="mixed_exp"):
    """Global multi-seed L-BFGS-B fit avoiding local minima in flat dth0 direction."""
    m = np.isfinite(c_obs) & np.isfinite(th) & np.isfinite(dt) & (w > 0)
    th, dt, c, w = th[m], dt[m], c_obs[m], w[m] / np.sum(w[m])
    ss_tot = float(np.sum(w * (c - np.sum(w * c)) ** 2))

    def pred(p):
        if model == "spatial_exp":
            A, d, c0 = p
            return A * np.exp(-th / d) + c0
        elif model == "temporal_exp":
            A, t, c0 = p
            return A * np.exp(-dt / t) + c0
        elif model == "mixed_exp":
            A, d, t, c0 = p
            return A * np.exp(-th / d - dt / t) + c0
        elif model == "mixed_gauss":
            A, d, t, c0 = p
            return A * np.exp(-(th / d) ** 2 - (dt / t) ** 2) + c0
        elif model == "mixed_sep_str":
            A, d, t, pw, c0 = p
            return A * np.exp(-((th / d) ** pw + (dt / t) ** pw)) + c0
        elif model == "mixed_ell":
            A, d, t, pw, c0 = p
            return A * np.exp(-(((th / d) ** 2 + (dt / t) ** 2) ** (0.5 * pw))) + c0
        elif model == "mixed_2comp":
            Af, tf, Ap, d, tp, c0 = p
            return Af * np.exp(-dt / tf) + Ap * np.exp(-th / d - dt / tp) + c0
        elif model == "temporal_2comp":
            Af, tf, Ap, tp, c0 = p
            return Af * np.exp(-dt / tf) + Ap * np.exp(-dt / tp) + c0
        raise ValueError(model)

    def obj(p):
        r = c - pred(p)
        return float(np.sum(w * r * r))

    if model == "spatial_exp":
        names = ["A", "dth0", "c0"]
        bounds = [(0.05, 1.5), (0.2, 200.0), (-0.2, 0.2)]
        seeds = [[0.5, 1.0, 0.0], [0.5, 5.0, 0.0], [0.5, 15.0, 0.0]]
    elif model == "temporal_exp":
        names = ["A", "tau0", "c0"]
        bounds = [(0.05, 1.5), (0.2, 200.0), (-0.2, 0.2)]
        seeds = [[0.5, 1.0, 0.0], [0.5, 2.5, 0.0], [0.5, 6.0, 0.0]]
    elif model in ("mixed_exp", "mixed_gauss"):
        names = ["A", "dth0", "tau0", "c0"]
        bounds = [(0.05, 1.5), (0.3, 200.0), (0.2, 200.0), (-0.2, 0.2)]
        seeds = [[0.5, d0, t0, -0.02] for d0 in (2.0, 6.0, 15.0, 60.0) for t0 in (1.0, 2.5)]
    elif model in ("mixed_sep_str", "mixed_ell"):
        names = ["A", "dth0", "tau0", "p", "c0"]
        bounds = [(0.05, 1.5), (0.3, 200.0), (0.2, 200.0), (0.3, 3.0), (-0.2, 0.2)]
        seeds = [[0.6, d0, 1.5, pw, -0.02] for d0 in (3.0, 10.0, 50.0) for pw in (0.6, 1.0, 1.5)]
    elif model == "mixed_2comp":
        names = ["Af", "tf", "Ap", "dth0", "tp", "c0"]
        bounds = [(0.0, 1.2), (0.05, 1.0), (0.0, 1.2), (0.5, 200.0), (0.8, 30.0), (-0.2, 0.2)]
        seeds = [[0.4, 0.3, 0.3, d0, tp, -0.02] for d0 in (3.0, 10.0, 50.0) for tp in (2.0, 5.0)]
    elif model == "temporal_2comp":
        names = ["Af", "tf", "Ap", "tp", "c0"]
        bounds = [(0.0, 1.2), (0.05, 1.0), (0.0, 1.2), (0.8, 30.0), (-0.2, 0.2)]
        seeds = [[0.4, 0.3, 0.3, tp, -0.02] for tp in (2.0, 4.0, 7.0)]

    best = None
    for s in seeds:
        res = minimize(obj, s, method="L-BFGS-B", bounds=bounds)
        if best is None or res.fun < best.fun:
            best = res
    sse = float(best.fun)
    return {
        "model": model,
        "params": dict(zip(names, map(float, best.x))),
        "w_rmse": float(np.sqrt(sse)),
        "w_r2": float(1.0 - sse / ss_tot) if ss_tot > 0 else np.nan,
        "n_cells": int(len(c)),
        "x": best.x,
    }


def eval_pred(model, x, th, dt):
    if model == "spatial_exp":
        return x[0] * np.exp(-th / x[1]) + x[2]
    if model == "temporal_exp":
        return x[0] * np.exp(-dt / x[1]) + x[2]
    if model == "mixed_exp":
        return x[0] * np.exp(-th / x[1] - dt / x[2]) + x[3]
    if model == "mixed_gauss":
        return x[0] * np.exp(-(th / x[1]) ** 2 - (dt / x[2]) ** 2) + x[3]
    if model == "mixed_sep_str":
        return x[0] * np.exp(-((th / x[1]) ** x[3] + (dt / x[2]) ** x[3])) + x[4]
    if model == "mixed_ell":
        return x[0] * np.exp(-(((th / x[1]) ** 2 + (dt / x[2]) ** 2) ** (0.5 * x[3]))) + x[4]
    if model == "mixed_2comp":
        return x[0] * np.exp(-dt / x[1]) + x[2] * np.exp(-th / x[3] - dt / x[4]) + x[5]
    if model == "temporal_2comp":
        return x[0] * np.exp(-dt / x[1]) + x[2] * np.exp(-dt / x[3]) + x[4]
    raise ValueError(model)


def run_loeo(per_enc, enc_list, models, min_cnt=120):
    sse_tot = {m: 0.0 for m in models}
    w_tot = {m: 0.0 for m in models}
    for hold in enc_list:
        tr = [e for e in enc_list if e != hold]
        atr = agg_enc(per_enc, tr)
        ate = agg_enc(per_enc, [hold])
        ctr = corr_mat(atr["sp2"], atr["sxx2"], atr["syy2"], atr["cnt2"], min_cnt=min_cnt)
        cte = corr_mat(ate["sp2"], ate["sxx2"], ate["syy2"], ate["cnt2"], min_cnt=max(20, min_cnt // 8))
        with np.errstate(invalid="ignore", divide="ignore"):
            thtr = atr["sth2"] / atr["cnt2"]; dttr = atr["sdt2"] / atr["cnt2"]
            thte = ate["sth2"] / ate["cnt2"]; dtte = ate["sdt2"] / ate["cnt2"]
        mt = np.isfinite(cte) & np.isfinite(thte) & np.isfinite(dtte)
        if mt.sum() < 5:
            continue
        for m in models:
            f = fit_2d_global(thtr, dttr, ctr, atr["cnt2"], model=m)
            pr = eval_pred(m, f["x"], thte[mt], dtte[mt])
            sse_tot[m] += float(np.sum(ate["cnt2"][mt] * (cte[mt] - pr) ** 2))
            w_tot[m] += float(np.sum(ate["cnt2"][mt]))
    return {m: float(np.sqrt(sse_tot[m] / w_tot[m])) for m in models}


def boot_2d(per_enc, enc_list, model="mixed_exp", B=1000, seed=2026, min_cnt=120):
    rng = np.random.default_rng(seed)
    n_e = len(enc_list)
    store = {}
    keys = ("sp2", "sxx2", "syy2", "cnt2", "sth2", "sdt2")
    for _ in range(B):
        draw = rng.choice(enc_list, size=n_e, replace=True)
        uq, mc = np.unique(draw, return_counts=True)
        ag = {k: np.zeros_like(per_enc[enc_list[0]][k]) for k in keys}
        for e, m in zip(uq, mc):
            for k in keys:
                ag[k] += m * per_enc[int(e)][k]
        cc = corr_mat(ag["sp2"], ag["sxx2"], ag["syy2"], ag["cnt2"], min_cnt=min_cnt)
        with np.errstate(invalid="ignore", divide="ignore"):
            th = ag["sth2"] / ag["cnt2"]; dt = ag["sdt2"] / ag["cnt2"]
        f = fit_2d_global(th, dt, cc, ag["cnt2"], model=model)
        for k, v in f["params"].items():
            store.setdefault(k, []).append(v)
    out = {}
    for k, arr in store.items():
        a = np.array(arr)
        out[k] = {
            "mean": float(np.mean(a)),
            "median": float(np.median(a)),
            "se": float(np.std(a, ddof=1)),
            "ci95_lo": float(np.percentile(a, 2.5)),
            "ci95_hi": float(np.percentile(a, 97.5)),
            "p_gt_20": float(np.mean(a > 20.0)),
            "p_gt_50": float(np.mean(a > 50.0)),
        }
    return out


def compute_1min_acf_table(m1_path, B_boot=1000, seed=42):
    """Exact 1-minute ACF table from 1 min to 6 hr across v_ss = 0.08..5.14 deg/hr with enc. bootstrap."""
    z1 = np.load(m1_path)
    enc = z1["enc"]; r = z1["r_rs"]; zp = z1["z_parker"]; hc = z1["hcs_6h"]; v = z1["vss24_dhr"]
    hc_clean = hc | (zp > 0.85) | (~np.isfinite(zp))
    ok = (~hc_clean) & np.isfinite(v)
    lz = np.log10(np.maximum(zp, 0.0) + 0.005)
    y = np.where(ok, radial_normalize(zp, r, ok, log_eps=0.005), np.nan)

    v_edges = np.array([0.0, 0.15, 0.30, 0.55, 1.00, 1.80, 3.00, 5.60])
    lags = np.array([1, 3, 5, 10, 20, 30, 60, 90, 120, 180, 240, 360])  # min
    nv, nl = len(v_edges) - 1, len(lags)
    encs = np.unique(enc)
    pe = {int(e): (np.zeros((nv, nl)), np.zeros((nv, nl)), np.zeros((nv, nl)), np.zeros((nv, nl)), np.zeros(nv), np.zeros(nv), np.zeros(nv)) for e in encs}

    for e in encs:
        me = (enc == e)
        ye = y[me]; ve = v[me]; re = r[me]; hce = hc_clean[me]
        oke = np.isfinite(ye) & (~hce) & np.isfinite(ve)
        if oke.sum() < 200:
            continue
        sp, sx, sy, cn, vsum, rsum, vcn = pe[int(e)]
        hcs_cs = np.concatenate([[0], np.cumsum(hce.astype(np.int32))])
        for k, L in enumerate(lags):
            vm = 0.5 * (ve[:-L] + ve[L:])
            rm = 0.5 * (re[:-L] + re[L:])
            m = oke[:-L] & oke[L:] & ((hcs_cs[L + 1:] - hcs_cs[:-L - 1]) == 0) & (vm < v_edges[-1])
            if not np.any(m):
                continue
            iv = np.searchsorted(v_edges, vm[m], side="right") - 1
            a = ye[:-L][m]; b = ye[L:][m]
            sp[:, k] += np.bincount(iv, weights=a * b, minlength=nv)
            sx[:, k] += np.bincount(iv, weights=a * a, minlength=nv)
            sy[:, k] += np.bincount(iv, weights=b * b, minlength=nv)
            cn[:, k] += np.bincount(iv, minlength=nv)
            if k == 0:
                vsum += np.bincount(iv, weights=vm[m], minlength=nv)
                rsum += np.bincount(iv, weights=rm[m], minlength=nv)
                vcn += np.bincount(iv, minlength=nv)

    rng = np.random.default_rng(seed)
    rows = []
    # Also collect ratio fits across bootstrap for spatial decay constant dth0!
    k10, k30, k60, k120 = 3, 5, 6, 8
    boot_r60 = [[] for _ in range(nv)]
    boot_r120 = [[] for _ in range(nv)]
    tot_sp = sum(pe[int(e)][0] for e in encs)
    tot_sx = sum(pe[int(e)][1] for e in encs)
    tot_sy = sum(pe[int(e)][2] for e in encs)
    tot_cn = sum(pe[int(e)][3] for e in encs)
    tot_vs = sum(pe[int(e)][4] for e in encs)
    tot_rs = sum(pe[int(e)][5] for e in encs)
    tot_vc = sum(pe[int(e)][6] for e in encs)

    for _ in range(B_boot):
        dr = rng.choice(encs, size=len(encs), replace=True)
        uq, mc = np.unique(dr, return_counts=True)
        bsp = sum(m * pe[int(e)][0] for e, m in zip(uq, mc))
        bsx = sum(m * pe[int(e)][1] for e, m in zip(uq, mc))
        bsy = sum(m * pe[int(e)][2] for e, m in zip(uq, mc))
        bc = bsp / np.maximum(np.sqrt(bsx * bsy), 1e-12)
        for iv in range(nv):
            if bc[iv, k10] > 0.03:
                boot_r60[iv].append(bc[iv, k60] / bc[iv, k10])
            if bc[iv, k30] > 0.02:
                boot_r120[iv].append(bc[iv, k120] / bc[iv, k30])

    # Fit exact C(120m)/C(30m) = exp(-1.5/tau0 - 1.5*v/dth0) and C(60m)/C(10m) = exp(-0.833/tau0 - 0.833*v/dth0)
    def fit_ratio(vs, rs, dt_diff_hr):
        vs, rs = np.array(vs), np.array(rs)
        m = np.isfinite(rs) & (rs > 0.05)
        vs, rs = vs[m], rs[m]
        y = np.log(rs)
        # Linear OLS: y = -dt_diff*(1/tau0) - dt_diff*(1/dth0)*v
        X = np.column_stack([-dt_diff_hr * np.ones_like(vs), -dt_diff_hr * vs])
        b, *_ = np.linalg.lstsq(X, y, rcond=None)
        inv_t, inv_d = b[0], b[1]
        return float(inv_t), float(inv_d)

    for iv in range(nv):
        c_row = tot_sp[iv] / np.maximum(np.sqrt(tot_sx[iv] * tot_sy[iv]), 1e-12)
        c_row[tot_cn[iv] < 200] = np.nan
        vm = float(tot_vs[iv] / max(tot_vc[iv], 1))
        rm = float(tot_rs[iv] / max(tot_vc[iv], 1))
        r60 = float(c_row[k60] / c_row[k10]) if c_row[k10] > 0.03 else np.nan
        r120 = float(c_row[k120] / c_row[k30]) if c_row[k30] > 0.02 else np.nan
        rows.append({
            "v_lo": float(v_edges[iv]), "v_hi": float(v_edges[iv + 1]),
            "v_mean": vm, "r_mean": rm, "n_1m": int(tot_cn[iv, 0]),
            "c_vals": [None if not np.isfinite(x) else float(x) for x in c_row],
            "r60_10": r60, "r60_10_ci95": [float(np.percentile(boot_r60[iv], 2.5)), float(np.percentile(boot_r60[iv], 97.5))] if boot_r60[iv] else [None, None],
            "r120_30": r120, "r120_30_ci95": [float(np.percentile(boot_r120[iv], 2.5)), float(np.percentile(boot_r120[iv], 97.5))] if boot_r120[iv] else [None, None],
        })

    # Bootstrap slope 1/dth0 from C(120m)/C(30m) and C(60m)/C(10m)
    vs_all = [r["v_mean"] for r in rows]
    it120, id120 = fit_ratio(vs_all, [r["r120_30"] for r in rows], 1.5)
    it60, id60 = fit_ratio(vs_all, [r["r60_10"] for r in rows], 50.0 / 60.0)
    # Enc-level bootstrap on (inv_tau, inv_dth)
    bid120, bit120, bid60, bit60 = [], [], [], []
    for _ in range(B_boot):
        dr = rng.choice(encs, size=len(encs), replace=True)
        uq, mc = np.unique(dr, return_counts=True)
        bsp = sum(m * pe[int(e)][0] for e, m in zip(uq, mc))
        bsx = sum(m * pe[int(e)][1] for e, m in zip(uq, mc))
        bsy = sum(m * pe[int(e)][2] for e, m in zip(uq, mc))
        bc = bsp / np.maximum(np.sqrt(bsx * bsy), 1e-12)
        rs120 = [bc[iv, k120] / bc[iv, k30] if bc[iv, k30] > 0.02 else np.nan for iv in range(nv)]
        rs60 = [bc[iv, k60] / bc[iv, k10] if bc[iv, k10] > 0.03 else np.nan for iv in range(nv)]
        try:
            a, b = fit_ratio(vs_all, rs120, 1.5)
            bit120.append(a); bid120.append(b)
            a2, b2 = fit_ratio(vs_all, rs60, 50.0 / 60.0)
            bit60.append(a2); bid60.append(b2)
        except Exception:
            pass
    # Also compute implied f_spatial at v = 0.3, 1.0, 4.0 deg/hr from C(120m)/C(30m)
    def summarize_rate(val, arr):
        a = np.array(arr)
        return {"est": val, "se": float(np.std(a, ddof=1)), "ci95_lo": float(np.percentile(a, 2.5)), "ci95_hi": float(np.percentile(a, 97.5))}

    return {
        "lags_min": lags.tolist(),
        "rows": rows,
        "ratio_fit_120_30": {
            "inv_tau0_hr": summarize_rate(it120, bit120),
            "inv_dth0_deg": summarize_rate(id120, bid120),
            "tau0_est_hr": float(1.0 / it120) if it120 > 0 else None,
            "dth0_est_deg": float(1.0 / id120) if id120 > 0 else None,
            "dth0_ci95_lo_deg": float(1.0 / np.percentile(bid120, 97.5)) if np.percentile(bid120, 97.5) > 0 else None,
        },
        "ratio_fit_60_10": {
            "inv_tau0_hr": summarize_rate(it60, bit60),
            "inv_dth0_deg": summarize_rate(id60, bid60),
            "tau0_est_hr": float(1.0 / it60) if it60 > 0 else None,
            "dth0_est_deg": float(1.0 / id60) if id60 > 0 else None,
            "dth0_ci95_lo_deg": float(1.0 / np.percentile(bid60, 97.5)) if np.percentile(bid60, 97.5) > 0 else None,
        },
    }


def compute_psd_invariance(df, col="lz_pk_rn", W_hr=48.0, B_boot=1000, seed=7):
    """48-hr window PSD P(f) vs P(k_phi) invariance test across 5 scan-speed bins with enc bootstrap."""
    W = int(round(W_hr * 6))
    step = max(W // 3, 24)
    segs = []
    for e in sorted(df["enc"].unique()):
        s = df[df["enc"] == e].sort_values("t_ns").reset_index(drop=True)
        y = s[col].values.astype(np.float64)
        hc = s["hcs_clean"].values.astype(bool)
        v = s["vss_eff"].values.astype(np.float64)
        ok = np.isfinite(y) & (~hc) & np.isfinite(v)
        for i0 in range(0, len(s) - W, step):
            sl = slice(i0, i0 + W)
            if ok[sl].mean() < 0.85:
                continue
            ys = y[sl].copy()
            xm = np.arange(W)
            g = np.isfinite(ys)
            ys = np.interp(xm, xm[g], ys[g])
            ys = ys - np.polyval(np.polyfit(xm, ys, 1), xm)
            sd = np.std(ys)
            if sd < 1e-6:
                continue
            ys = (ys / sd) * np.hanning(W)
            p = np.abs(np.fft.rfft(ys)) ** 2
            segs.append((int(e), float(np.nanmedian(v[sl])), float(np.nanmedian(s["r_rs"].values[sl])), p))
    freqs = np.fft.rfftfreq(W, d=1.0 / 6.0)
    mf = (freqs >= 1.0 / 24.0) & (freqs <= 1.0)
    ms = (freqs >= 0.05) & (freqs <= 1.0)
    v_bins = [(0.0, 0.2), (0.2, 0.4), (0.4, 0.7), (0.7, 1.4), (1.4, 5.5)]
    rng = np.random.default_rng(seed)
    out = []
    for vl, vh in v_bins:
        g = [x for x in segs if vl <= x[1] < vh]
        if len(g) < 3:
            continue
        encs = np.unique([x[0] for x in g])
        p_mean = np.mean([x[3] for x in g], axis=0)
        fp = freqs[mf] * p_mean[mf]
        f_pk = float(freqs[mf][np.argmax(fp)])
        f_cent = float(np.exp(np.sum(fp * np.log(freqs[mf])) / np.sum(fp)))
        slp = float(np.polyfit(np.log10(freqs[ms]), np.log10(p_mean[ms]), 1)[0])
        vm = float(np.median([x[1] for x in g]))
        rm = float(np.median([x[2] for x in g]))
        # Check whether any 3-8 hr spectral bump exists above power-law fit
        p_fit = 10 ** np.polyval(np.polyfit(np.log10(freqs[ms]), np.log10(p_mean[ms]), 1), np.log10(freqs[mf]))
        m_bump = (freqs[mf] >= 1 / 8.0) & (freqs[mf] <= 1 / 3.0)
        bump_ratio = float(np.max(p_mean[mf][m_bump] / p_fit[m_bump]))
        # Encounter bootstrap on T_cent and slope
        bt_T, bt_s = [], []
        by_e = {int(e): [x[3] for x in g if x[0] == e] for e in encs}
        for _ in range(B_boot):
            dr = rng.choice(encs, size=len(encs), replace=True)
            ps = [p for e in dr for p in by_e[int(e)]]
            pm = np.mean(ps, axis=0)
            fpb = freqs[mf] * pm[mf]
            fcb = np.exp(np.sum(fpb * np.log(freqs[mf])) / np.sum(fpb))
            bt_T.append(1.0 / fcb)
            bt_s.append(np.polyfit(np.log10(freqs[ms]), np.log10(pm[ms]), 1)[0])
        out.append({
            "v_lo": vl, "v_hi": vh, "n_seg": len(g), "n_enc": int(len(encs)),
            "v_med": vm, "r_med": rm,
            "T_fP_peak_hr": 1.0 / f_pk,
            "T_cent_hr": 1.0 / f_cent,
            "T_cent_ci95": [float(np.percentile(bt_T, 2.5)), float(np.percentile(bt_T, 97.5))],
            "lam_cent_deg": vm / f_cent,
            "lam_cent_ci95": [float(vm * np.percentile(bt_T, 2.5)), float(vm * np.percentile(bt_T, 97.5))],
            "slope": slp,
            "slope_ci95": [float(np.percentile(bt_s, 2.5)), float(np.percentile(bt_s, 97.5))],
            "bump_ratio_3_8h": bump_ratio,
            "freqs_cph": freqs[mf].tolist(),
            "fP_norm": (fp / np.sum(fp)).tolist(),
        })
    return out


def compute_wavelet_benchmark(df, t_start_iso, t_end_iso, col="lz_pk_rn"):
    ts = pd.to_datetime(df["t_ns"], utc=True)
    m = (ts >= pd.Timestamp(t_start_iso, tz="UTC")) & (ts <= pd.Timestamp(t_end_iso, tz="UTC"))
    sub = df[m].sort_values("t_ns")
    if len(sub) < 60:
        return None
    y = sub[col].values.astype(np.float64)
    if np.isfinite(y).mean() < 0.7:
        return None
    x = np.arange(len(y))
    ok = np.isfinite(y)
    yi = np.interp(x, x[ok], y[ok])
    yi = gauss_detrend_1d(yi, 12.0 * 6.0)
    ok2 = np.isfinite(yi)
    yi = np.where(ok2, yi - np.nanmean(yi), 0.0)
    dt = 1.0 / 6.0
    n = len(yi)
    nfft = int(2 ** np.ceil(np.log2(n * 2)))
    freqs = np.fft.rfftfreq(nfft, d=dt)
    Yf = np.fft.rfft(yi, n=nfft)
    periods = np.geomspace(0.75, 16.0, 48)
    w0 = 6.0
    pwr = np.zeros(len(periods))
    for k, per in enumerate(periods):
        s = per * (w0 + np.sqrt(2 + w0 ** 2)) / (4 * np.pi)
        w = 2 * np.pi * freqs
        psi_f = (np.pi ** -0.25) * np.exp(-0.5 * (s * w - w0) ** 2) * (w > 0)
        coef = np.fft.irfft(Yf * psi_f, n=nfft)[:n]
        coi = int(np.ceil(np.sqrt(2) * s / dt))
        pwr[k] = np.mean(np.abs(coef[coi:n - coi]) ** 2) if (n - 2 * coi > 20) else np.mean(np.abs(coef) ** 2)
    pk = int(np.argmax(pwr))
    cosl = np.cos(np.radians(sub["lat_deg"].median()))
    dphi_tot = abs(float(sub["phi_eff"].iloc[-1] - sub["phi_eff"].iloc[0]))
    dur_tot = float(sub["t_hr"].iloc[-1] - sub["t_hr"].iloc[0])
    v_mean = dphi_tot * cosl / max(dur_tot, 1e-6)
    return {
        "n_10m": int(len(sub)), "dur_tot_hr": round(dur_tot, 1),
        "dphi_ss_deg": round(dphi_tot * cosl, 2), "v_mean_dhr": round(v_mean, 3),
        "r_med_rs": round(float(sub["r_rs"].median()), 2),
        "T_peak_hr": round(float(periods[pk]), 2),
        "dth_at_Tpeak_deg": round(float(periods[pk] * v_mean), 2),
    }


def detect_patches(df, col="lz_pk_rn", sigma_sm_min=20.0, sigma_det_hr=12.0, z_thr=0.5, min_dur_min=30.0, merge_gap_min=30.0):
    rows = []
    for enc in sorted(df["enc"].unique()):
        sub = df[df["enc"] == enc].sort_values("t_ns").reset_index(drop=True)
        hc = sub["hcs_clean"].values.astype(bool)
        sm = smooth_1d_nan(np.where(~hc, sub[col].values.astype(np.float64), np.nan), sigma_sm_min / 10.0)
        yd = gauss_detrend_1d(sm, sigma_det_hr * 6.0) if (sigma_det_hr is not None and np.isfinite(sigma_det_hr)) else sm
        ok = np.isfinite(yd) & (~hc) & np.isfinite(sub["vss_eff"].values)
        if ok.sum() < 100:
            continue
        zs = (yd - np.mean(yd[ok])) / max(np.std(yd[ok]), 1e-12)
        above = ok & (zs >= z_thr)
        mg = int(round(merge_gap_min / 10.0))
        if mg > 0:
            ia = np.where(above)[0]
            for k in range(len(ia) - 1):
                if 0 < ia[k + 1] - ia[k] - 1 <= mg and np.all(ok[ia[k] + 1:ia[k + 1]]):
                    above[ia[k] + 1:ia[k + 1]] = True
        pad = np.concatenate([[False], above, [False]])
        st = np.where(~pad[:-1] & pad[1:])[0]
        en = np.where(pad[:-1] & ~pad[1:])[0]
        prev_t = prev_ph = prev_lt = np.nan
        for s, e in zip(st, en):
            dur = (e - s) / 6.0
            if dur * 60.0 < min_dur_min or s == 0 or e >= len(sub) or not ok[s - 1] or not ok[e]:
                continue
            seg = zs[s:e]; pk_i = s + int(np.argmax(seg)); hv = 0.5 * seg.max()
            lo = pk_i
            while lo > s and zs[lo] >= hv:
                lo -= 1
            hi = pk_i
            while hi < e - 1 and zs[hi] >= hv:
                hi += 1
            fwhm = max((hi - lo) / 6.0, 1.0 / 6.0)
            cosl = np.cos(np.radians(sub["lat_deg"].iloc[pk_i]))
            dth = float(np.sqrt((cosl * (sub["phi_eff"].iloc[e - 1] - sub["phi_eff"].iloc[s])) ** 2 + (sub["lat_deg"].iloc[e - 1] - sub["lat_deg"].iloc[s]) ** 2))
            vm = float(np.nanmedian(sub["vss_eff"].iloc[s:e]))
            rm = float(np.nanmedian(sub["r_rs"].iloc[s:e]))
            tp = float(sub["t_hr"].iloc[pk_i]); php = float(sub["phi_eff"].iloc[pk_i]); ltp = float(sub["lat_deg"].iloc[pk_i])
            cad = tp - prev_t if np.isfinite(prev_t) and (tp - prev_t) <= 24.0 else np.nan
            dcad = float(np.sqrt((cosl * (php - prev_ph)) ** 2 + (ltp - prev_lt) ** 2)) if np.isfinite(cad) else np.nan
            prev_t, prev_ph, prev_lt = tp, php, ltp
            rows.append({
                "enc": int(enc), "r_rs": rm, "vss_dhr": vm,
                "dur_hr": dur, "fwhm_hr": fwhm, "dth_deg": dth,
                "cad_hr": cad, "dth_cad_deg": dcad,
            })
    return pd.DataFrame(rows)


def extract_corot_bands(ag, min_cnt=120):
    """Summary persistence & spatial-sign diagnostics from aggregated 2D pair stats."""
    cc = corr_mat(ag["sp2"], ag["sxx2"], ag["syy2"], ag["cnt2"], min_cnt=min_cnt)
    with np.errstate(invalid="ignore", divide="ignore"):
        th = ag["sth2"] / ag["cnt2"]
        dt = ag["sdt2"] / ag["cnt2"]
    w = ag["cnt2"]

    def bm(mask):
        m = mask & np.isfinite(cc)
        return float(np.sum(w[m] * cc[m]) / np.sum(w[m])) if m.any() else np.nan

    c_sh = bm((th < 1.3) & (dt >= 0.33) & (dt < 0.85))
    c_me = bm((th < 1.3) & (dt >= 1.25) & (dt < 3.10))
    c_lo = bm((th < 1.3) & (dt >= 6.70) & (dt <= 14.01))
    c_lo_far = bm((th >= 3.8) & (dt >= 6.70) & (dt <= 14.01))
    c_far = bm((th >= 3.8) & (th < 7.0) & (dt >= 1.25) & (dt < 3.10))
    msl = (th >= 1.9) & (th < 9.5) & (dt >= 0.85) & (dt < 3.10) & np.isfinite(cc)
    c_min = float(np.nanmin(cc[msl])) if msl.any() else np.nan
    r_lo_me = float(c_lo / c_me) if (np.isfinite(c_lo) and np.isfinite(c_me) and c_me > 0.02) else np.nan
    return {
        "c_sh": c_sh, "c_me": c_me, "c_lo": c_lo, "c_lo_far": c_lo_far,
        "r_lo_me": r_lo_me, "c_far": c_far, "c_min_sp": c_min,
        "d_lo_sp": float(c_lo - c_lo_far) if (np.isfinite(c_lo) and np.isfinite(c_lo_far)) else np.nan,
    }


def compute_revisit_curve(df, col="lz_pk_rn", enc_sub=True, B_boot=1000, seed=77, stride=3):
    """Un-detrended same-longitude (|dth|<1.5 deg) vs far (|dth|>=5 deg) revisit correlation out to 54 hr."""
    lag_bins = [(0.33, 0.85), (0.85, 1.75), (1.75, 3.5), (3.5, 6.7), (6.7, 14.0), (14.0, 28.0), (28.0, 54.0)]
    nb = len(lag_bins)
    encs = sorted(df["enc"].unique())
    pe = {int(e): {k: np.zeros(nb) for k in ("sp_n", "sx_n", "sy_n", "cn_n", "sp_f", "sx_f", "sy_f", "cn_f")} for e in encs}

    for e in encs:
        sub = df[df["enc"] == e].sort_values("t_ns").reset_index(drop=True)
        hc = sub["hcs_clean"].values.astype(bool)
        y = np.where(~hc, sub[col].values.astype(np.float64), np.nan)
        ok = np.isfinite(y) & np.isfinite(sub["phi_eff"].values) & np.isfinite(sub["lat_deg"].values)
        if ok.sum() < 100:
            continue
        ys = np.where(ok, (y - np.mean(y[ok])) / max(np.std(y[ok]), 1e-9), np.nan) if enc_sub else np.where(ok, y, np.nan)
        hcs_cs = np.concatenate([[0], np.cumsum(hc.astype(np.int32))])
        idx = np.arange(0, len(sub), stride)
        t = sub["t_hr"].values[idx]
        phi = sub["phi_eff"].values[idx]
        lat = sub["lat_deg"].values[idx]
        y_s = ys[idx]
        ok_s = np.isfinite(y_s)
        max_lag = min(len(t), int(np.ceil(54.5 * 6.0 / stride)) + 1)
        for lag in range(1, max_lag):
            dt = t[lag:] - t[:-lag]
            no_hcs = (hcs_cs[idx[lag:] + 1] - hcs_cs[idx[:-lag]]) == 0
            m = ok_s[:-lag] & ok_s[lag:] & no_hcs & (dt >= 0.33) & (dt < 54.0)
            if not m.any():
                continue
            dt_m = dt[m]
            dphi = phi[lag:][m] - phi[:-lag][m]
            dlat = lat[lag:][m] - lat[:-lag][m]
            cosl = np.cos(np.radians(0.5 * (lat[lag:][m] + lat[:-lag][m])))
            dth = np.sqrt((cosl * dphi) ** 2 + dlat ** 2)
            y1 = y_s[:-lag][m]
            y2 = y_s[lag:][m]
            for k, (d0, d1) in enumerate(lag_bins):
                mb = (dt_m >= d0) & (dt_m < d1)
                if not mb.any():
                    continue
                mn = mb & (dth < 1.5)
                mf = mb & (dth >= 5.0)
                if mn.any():
                    pe[e]["sp_n"][k] += (y1[mn] * y2[mn]).sum()
                    pe[e]["sx_n"][k] += (y1[mn] ** 2).sum()
                    pe[e]["sy_n"][k] += (y2[mn] ** 2).sum()
                    pe[e]["cn_n"][k] += mn.sum()
                if mf.any():
                    pe[e]["sp_f"][k] += (y1[mf] * y2[mf]).sum()
                    pe[e]["sx_f"][k] += (y1[mf] ** 2).sum()
                    pe[e]["sy_f"][k] += (y2[mf] ** 2).sum()
                    pe[e]["cn_f"][k] += mf.sum()

    tot = {k: sum(pe[e][k] for e in encs) for k in pe[encs[0]]}
    with np.errstate(invalid="ignore", divide="ignore"):
        cn = np.where(tot["cn_n"] >= 100, tot["sp_n"] / np.sqrt(tot["sx_n"] * tot["sy_n"]), np.nan)
        cf = np.where(tot["cn_f"] >= 100, tot["sp_f"] / np.sqrt(tot["sx_f"] * tot["sy_f"]), np.nan)

    bn, bf = [], []
    if B_boot > 0:
        rng = np.random.default_rng(seed)
        for _ in range(B_boot):
            dr = rng.choice(encs, size=len(encs), replace=True)
            uq, mc = np.unique(dr, return_counts=True)
            bt = {k: sum(m * pe[int(e)][k] for e, m in zip(uq, mc)) for k in tot}
            with np.errstate(invalid="ignore", divide="ignore"):
                bn.append(np.where(bt["cn_n"] >= 50, bt["sp_n"] / np.sqrt(bt["sx_n"] * bt["sy_n"]), np.nan))
                bf.append(np.where(bt["cn_f"] >= 50, bt["sp_f"] / np.sqrt(bt["sx_f"] * bt["sy_f"]), np.nan))
        bn, bf = np.array(bn), np.array(bf)

    rows = []
    for k, (d0, d1) in enumerate(lag_bins):
        row = {
            "dt_lo_hr": float(d0), "dt_hi_hr": float(d1), "dt_mid_hr": float(np.sqrt(d0 * d1)),
            "n_near": int(tot["cn_n"][k]), "c_near": float(cn[k]) if np.isfinite(cn[k]) else None,
            "n_far": int(tot["cn_f"][k]), "c_far": float(cf[k]) if np.isfinite(cf[k]) else None,
        }
        if B_boot > 0:
            vn = bn[:, k][np.isfinite(bn[:, k])]
            vf = bf[:, k][np.isfinite(bf[:, k])]
            row["c_near_ci95"] = [float(np.percentile(vn, 2.5)), float(np.percentile(vn, 97.5))] if len(vn) >= 20 else [None, None]
            row["c_far_ci95"] = [float(np.percentile(vf, 2.5)), float(np.percentile(vf, 97.5))] if len(vf) >= 20 else [None, None]
        rows.append(row)
    return rows


def boot_corot_and_r2(per_enc, enc_list, B_band=1000, B_fit=400, seed=2028, min_cnt=120):
    """Encounter-cluster bootstrap for corotation persistence bands AND temporal/mixed R^2."""
    rng = np.random.default_rng(seed)
    keys = ("sp2", "sxx2", "syy2", "cnt2", "sth2", "sdt2")
    st_b = {k: [] for k in ("c_sh", "c_me", "c_lo", "r_lo_me", "c_far", "d_lo_sp")}
    st_f = {k: [] for k in ("r2_t", "r2_m", "tau0", "dth0")}
    for b in range(B_band):
        dr = rng.choice(enc_list, size=len(enc_list), replace=True)
        uq, mc = np.unique(dr, return_counts=True)
        ag = {k: sum(m * per_enc[int(e)][k] for e, m in zip(uq, mc)) for k in keys}
        bd = extract_corot_bands(ag, min_cnt=min_cnt)
        for k in st_b:
            if np.isfinite(bd[k]):
                st_b[k].append(bd[k])
        if b < B_fit:
            cc = corr_mat(ag["sp2"], ag["sxx2"], ag["syy2"], ag["cnt2"], min_cnt=min_cnt)
            with np.errstate(invalid="ignore", divide="ignore"):
                th = ag["sth2"] / ag["cnt2"]
                dt = ag["sdt2"] / ag["cnt2"]
            ft = fit_2d_global(th, dt, cc, ag["cnt2"], model="temporal_exp")
            fm = fit_2d_global(th, dt, cc, ag["cnt2"], model="mixed_exp")
            st_f["r2_t"].append(ft["w_r2"])
            st_f["r2_m"].append(fm["w_r2"])
            st_f["tau0"].append(fm["params"]["tau0"])
            st_f["dth0"].append(fm["params"]["dth0"])

    def summ(arr):
        a = np.array(arr)
        return {"median": float(np.median(a)), "ci95_lo": float(np.percentile(a, 2.5)), "ci95_hi": float(np.percentile(a, 97.5))} if len(a) >= 20 else None

    out = {k: summ(v) for k, v in st_b.items()}
    out.update({k: summ(v) for k, v in st_f.items()})
    return out


def clean_json(obj):
    if isinstance(obj, dict):
        return {k: clean_json(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [clean_json(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        return None if not np.isfinite(obj) else float(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, np.ndarray):
        return clean_json(obj.tolist())
    return obj


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=".tmp/pc007145/psp_10min_patch_E01_E28.csv.gz")
    ap.add_argument("--m1-npz", default=".tmp/pc007145/psp_1min_patch_E01_E28.npz")
    ap.add_argument("--out-json", default="analysis_results.json")
    ap.add_argument("--boot-B", type=int, default=1000)
    args = ap.parse_args()
    t0 = time.time()

    raw_df = pd.read_csv(args.data)
    df = prepare_df(raw_df)
    print(f"[load] {len(df)} 10-min rows, E={df['enc'].nunique()}, E26-blip+HCS masked={(df['hcs_clean']).mean()*100:.1f}%")

    # 1. Baseline 2D ACF on radial-normalized log(z_parker + 0.005), ALL r=9.8-74 Rs!
    pe, meta = build_pair_stats(df, col="lz_pk_rn", sigma_det_hr=20.0, dt_min_hr=0.33, dt_max_hr=14.0)
    el = sorted(pe.keys())
    ag = agg_enc(pe, el)
    c2 = corr_mat(ag["sp2"], ag["sxx2"], ag["syy2"], ag["cnt2"], min_cnt=120)
    with np.errstate(invalid="ignore", divide="ignore"):
        thm = ag["sth2"] / ag["cnt2"]; dtm = ag["sdt2"] / ag["cnt2"]

    models = ["spatial_exp", "temporal_exp", "mixed_exp", "mixed_gauss", "mixed_sep_str", "mixed_ell", "temporal_2comp", "mixed_2comp"]
    fits_2d = {}
    for m in models:
        f = fit_2d_global(thm, dtm, c2, ag["cnt2"], model=m)
        fits_2d[m] = {k: v for k, v in f.items() if k != "x"}
        print(f"  [{m:14s}] rmse={f['w_rmse']:.4f} R2={f['w_r2']:.4f} { {k: round(v, 3) for k, v in f['params'].items()} }")

    loeo = run_loeo(pe, el, ["spatial_exp", "temporal_exp", "mixed_exp", "mixed_sep_str", "mixed_ell", "temporal_2comp", "mixed_2comp"])
    print("[loeo]", {k: round(v, 4) for k, v in loeo.items()})

    # Signed drift check
    csgn = corr_mat(ag["sps"], ag["sxxs"], ag["syys"], ag["cnts"], min_cnt=120)
    SP, SD = np.meshgrid(meta["sphi_cent"], meta["sdt_cent"], indexing="ij")
    ms = np.isfinite(csgn)
    sp_v, sd_v, y_v, w_v = SP[ms], SD[ms], csgn[ms], ag["cnts"][ms] / np.sum(ag["cnts"][ms])
    r0 = minimize(lambda p: float(np.sum(w_v * (y_v - (p[0] * np.exp(-np.abs(sp_v) / p[1] - sd_v / p[2]) + p[3])) ** 2)), [0.5, 10.0, 1.5, 0.0], bounds=[(0.05, 1.5), (0.5, 200.0), (0.2, 50.0), (-0.2, 0.2)])
    r1 = minimize(lambda p: float(np.sum(w_v * (y_v - (p[0] * np.exp(-np.abs(sp_v - p[4] * sd_v) / p[1] - sd_v / p[2]) + p[3])) ** 2)), [0.5, 10.0, 1.5, 0.0, 0.02], bounds=[(0.05, 1.5), (0.5, 200.0), (0.2, 50.0), (-0.2, 0.2), (-2.0, 2.0)])
    drift = {
        "nodrift": {"rmse": float(np.sqrt(r0.fun)), "params": dict(zip(["A", "dth0", "tau0", "c0"], map(float, r0.x)))},
        "drift": {"rmse": float(np.sqrt(r1.fun)), "params": dict(zip(["A", "dth0", "tau0", "c0", "u_d_dhr"], map(float, r1.x)))},
    }
    print("[drift]", drift)

    # Bootstrap convergence (B=250, boot_B, 2000)
    boot_conv = {}
    for B in sorted(set([250, args.boot_B, 2000])):
        bc = boot_2d(pe, el, model="mixed_exp", B=B, seed=2026)
        boot_conv[f"B_{B}"] = bc
        print(f"  [boot mixed_exp B={B:4d}] dth0 med={bc['dth0']['median']:.2f} [{bc['dth0']['ci95_lo']:.2f},{bc['dth0']['ci95_hi']:.2f}] P>50={bc['dth0']['p_gt_50']:.2f} | tau0={bc['tau0']['median']:.2f} [{bc['tau0']['ci95_lo']:.2f},{bc['tau0']['ci95_hi']:.2f}]")

    boot_2c = boot_2d(pe, el, model="mixed_2comp", B=min(500, args.boot_B), seed=2027)
    print(f"  [boot 2comp] dth0 med={boot_2c['dth0']['median']:.2f} [{boot_2c['dth0']['ci95_lo']:.2f},{boot_2c['dth0']['ci95_hi']:.2f}] | tp={boot_2c['tp']['median']:.2f} [{boot_2c['tp']['ci95_lo']:.2f},{boot_2c['tp']['ci95_hi']:.2f}]")

    # 2. Exact 1-min ACF table & ratio fits (C(120)/C(30) and C(60)/C(10))
    print("[1min-acf] Computing 1-min ACF across E01-E28 (v_ss = 0.08..5.14 deg/hr)...")
    acf_1m = compute_1min_acf_table(args.m1_npz, B_boot=args.boot_B, seed=42)
    print("  1min C(120m)/C(30m) fit:", acf_1m["ratio_fit_120_30"])
    print("  1min C(60m)/C(10m)  fit:", acf_1m["ratio_fit_60_10"])
    for row in acf_1m["rows"]:
        print(f"  v=[{row['v_lo']:.2f},{row['v_hi']:.2f}) vm={row['v_mean']:.2f} rm={row['r_mean']:4.1f} n={row['n_1m']:6d} C1m={row['c_vals'][0]:.2f} C10m={row['c_vals'][3]:.2f} C30m={row['c_vals'][5]:.2f} C60m={row['c_vals'][6]:.2f} C120m={row['c_vals'][8]:.2f} | r60/10={row['r60_10']:.3f} r120/30={row['r120_30']:.3f}")

    # 3. 48-hr PSD P(f) vs P(k_phi) invariance test!
    print("[psd] Computing 48-hr PSD invariance across 5 v_ss bins...")
    psd_48 = compute_psd_invariance(df, col="lz_pk_rn", W_hr=48.0, B_boot=args.boot_B, seed=7)
    for row in psd_48:
        print(f"  v=[{row['v_lo']:.1f},{row['v_hi']:.1f}) n={row['n_seg']:3d}(E={row['n_enc']:2d}) vm={row['v_med']:.2f} rm={row['r_med']:4.1f} | T_cent={row['T_cent_hr']:.2f} [{row['T_cent_ci95'][0]:.2f},{row['T_cent_ci95'][1]:.2f}] lam={row['lam_cent_deg']:.2f}deg slope={row['slope']:+.2f} bump3-8h={row['bump_ratio_3_8h']:.2f}")

    # 4. (r, v_ss) 2D stratification table (eliminates r-v confounder!)
    rv_table = []
    for r0, r1 in [(9, 14), (14, 19), (19, 28), (28, 42), (42, 76)]:
        for vl, vh in [(0.0, 0.25), (0.25, 0.6), (0.6, 1.5), (1.5, 5.6)]:
            num = np.zeros(3); sxx = np.zeros(3); syy = np.zeros(3); cnt = np.zeros(3)
            for e in el:
                s = df[df["enc"] == e].sort_values("t_ns")
                hc = s["hcs_clean"].values; v = s["vss_eff"].values; r = s["r_rs"].values
                yd = gauss_detrend_1d(np.where(~hc, s["lz_pk_rn"].values, np.nan), 120.0)
                ok = np.isfinite(yd) & (~hc) & np.isfinite(v)
                if ok.sum() < 40:
                    continue
                ys = np.where(ok, (yd - np.mean(yd[ok])) / np.std(yd[ok]), np.nan)
                hcs_cs = np.concatenate([[0], np.cumsum(hc.astype(int))])
                for k, L in enumerate([1, 6, 12]):
                    vm = 0.5 * (v[:-L] + v[L:]); rm = 0.5 * (r[:-L] + r[L:])
                    m = ok[:-L] & ok[L:] & (vm >= vl) & (vm < vh) & (rm >= r0) & (rm < r1) & ((hcs_cs[L + 1:] - hcs_cs[:-L - 1]) == 0)
                    if m.any():
                        a, b = ys[:-L][m], ys[L:][m]
                        num[k] += (a * b).sum(); sxx[k] += (a * a).sum(); syy[k] += (b * b).sum(); cnt[k] += m.sum()
            if cnt[0] >= 150:
                c10, c60, c120 = [float(num[k] / np.sqrt(sxx[k] * syy[k])) if cnt[k] >= 100 else None for k in range(3)]
                rv_table.append({"r_lo": r0, "r_hi": r1, "v_lo": vl, "v_hi": vh, "n": int(cnt[0]), "c10m": c10, "c1h": c60, "c2h": c120, "c1h_over_c10m": (c60 / c10 if c10 and c60 else None)})

    # 5. Sensitivity suite (25+ checks!)
    print("[sensitivity] Running 26 robustness checks...")
    sens_specs = [
        ("ind_lz_pk_eps4", dict(col="lz_pk_eps4_rn")),
        ("ind_z_pk_linear", dict(col="z_pk_rn")),
        ("ind_ldB_parker", dict(col="ldB_pk_rn")),
        ("ind_lz_mode24_rn", dict(col="lz_m24_rn")),
        ("ind_z_mode24_rn", dict(col="z_m24_rn")),
        ("ind_sb_frac_025", dict(col="sb025_rn")),
        ("ind_sb_frac_05", dict(col="sb05_rn")),
        ("ind_z_radial", dict(col="z_rad_rn")),
        ("sm_20min", dict(sigma_sm_min=20.0)),
        ("sm_30min", dict(sigma_sm_min=30.0)),
        ("det_10hr", dict(sigma_det_hr=10.0)),
        ("det_40hr", dict(sigma_det_hr=40.0)),
        ("det_none_rad_only", dict(sigma_det_hr=None)),
        ("dt_min_1.0hr", dict(dt_min_hr=1.0)),
        ("dt_min_2.0hr", dict(dt_min_hr=2.0)),
        ("hcs_3h", dict(hcs_col="hcs_3h")),
        ("hcs_12h", dict(hcs_col="hcs_12h")),
        ("vr_near_only", dict(require_vr=True)),
        ("ball_Vbg12", dict(phi_col="phi_ss12_deg", v_col="vss12_dhr", require_vr=True)),
        ("ball_const350", dict(phi_col="phi_ss_c350_deg", v_col="vss_c350_dhr")),
        ("ball_parker_acc", dict(phi_col="phi_ss_pk_deg", v_col="vss_pk_dhr", require_vr=True)),
        ("pure_orbital_sc", dict(phi_col="phi_sc_deg", v_col="vsc_dhr")),
        ("r_lt_18Rs", dict(r_range=(9.0, 18.0))),
        ("r_18_35Rs", dict(r_range=(18.0, 35.0))),
        ("r_ge_35Rs", dict(r_range=(35.0, 80.0))),
        ("epoch_E01_E12_min", dict(enc_subset=set(range(1, 13)))),
        ("epoch_E13_E28_max", dict(enc_subset=set(range(13, 29)))),
        ("leg_inbound", dict(leg="in")),
        ("leg_outbound", dict(leg="out")),
        ("leg_prograde", dict(leg="pro")),
        ("leg_retrograde", dict(leg="ret")),
        ("plasma_VR_microstream", dict(col="VR_kms", sigma_det_hr=20.0, require_vr=True)),
        ("plasma_np", dict(col="np_cm3", sigma_det_hr=20.0, require_vr=True)),
        ("plasma_dBmag_rel", dict(col="dBmag_rn", sigma_det_hr=20.0)),
    ]
    sens = {}
    for name, kw in sens_specs:
        pe_s, _ = build_pair_stats(df, **kw)
        if len(pe_s) < 3:
            continue
        el_s = sorted(pe_s.keys())
        ag_s = agg_enc(pe_s, el_s)
        cs = corr_mat(ag_s["sp2"], ag_s["sxx2"], ag_s["syy2"], ag_s["cnt2"], min_cnt=100)
        with np.errstate(invalid="ignore", divide="ignore"):
            ths = ag_s["sth2"] / ag_s["cnt2"]; dts = ag_s["sdt2"] / ag_s["cnt2"]
        fm = fit_2d_global(ths, dts, cs, ag_s["cnt2"], model="mixed_exp")
        fs = fit_2d_global(ths, dts, cs, ag_s["cnt2"], model="spatial_exp")
        ft = fit_2d_global(ths, dts, cs, ag_s["cnt2"], model="temporal_exp")
        bt = boot_2d(pe_s, el_s, model="mixed_exp", B=300, seed=101, min_cnt=100) if name in (
            "ind_z_pk_linear", "ind_ldB_parker", "ind_lz_mode24_rn", "ind_sb_frac_025",
            "det_none_rad_only", "pure_orbital_sc", "r_lt_18Rs", "r_18_35Rs", "r_ge_35Rs",
            "epoch_E01_E12_min", "epoch_E13_E28_max", "plasma_VR_microstream"
        ) else None
        sens[name] = {
            "n_enc": len(el_s), "mixed_exp": fm["params"], "w_r2": fm["w_r2"],
            "rmse_mixed": fm["w_rmse"], "rmse_spatial": fs["w_rmse"], "rmse_temporal": ft["w_rmse"], "boot": bt,
        }
        print(f"  {name:24s} (E={len(el_s):2d}): dth0={fm['params']['dth0']:6.2f} tau0={fm['params']['tau0']:5.2f} R2={fm['w_r2']:.3f} rmse(m/s/t)={fm['w_rmse']:.3f}/{fs['w_rmse']:.3f}/{ft['w_rmse']:.3f}")

    # 6. Discrete patches on radial-normalized lz_pk_rn (both det12 and detNone)
    print("[discrete] Detecting patches on radial-normalized lz_pk_rn...")
    disc = {}
    for zth in (0.25, 0.50, 0.75):
        pdf = detect_patches(df, col="lz_pk_rn", sigma_sm_min=20.0, sigma_det_hr=12.0, z_thr=zth)
        ve = np.array([0.0, 0.2, 0.4, 0.7, 1.3, 2.5, 6.0])
        bins = []
        for iv in range(len(ve) - 1):
            sl = pdf[(pdf["vss_dhr"] >= ve[iv]) & (pdf["vss_dhr"] < ve[iv + 1])]
            if len(sl) < 10:
                continue
            bins.append({
                "v_lo": float(ve[iv]), "v_hi": float(ve[iv + 1]),
                "v_med": float(sl["vss_dhr"].median()), "n": int(len(sl)),
                "r_med": float(sl["r_rs"].median()),
                "dur_med_hr": float(sl["dur_hr"].median()),
                "fwhm_med_hr": float(sl["fwhm_hr"].median()),
                "dth_med_deg": float(sl["dth_deg"].median()),
                "cad_med_hr": float(sl["cad_hr"].median()) if sl["cad_hr"].notna().any() else None,
                "dth_cad_med_deg": float(sl["dth_cad_deg"].median()) if sl["dth_cad_deg"].notna().any() else None,
            })
        disc[f"zthr_{zth:.2f}"] = {
            "n_total": int(len(pdf)),
            "all_dur_med_hr": float(pdf["dur_hr"].median()),
            "all_fwhm_med_hr": float(pdf["fwhm_hr"].median()),
            "all_cad_med_hr": float(pdf["cad_hr"].median()) if pdf["cad_hr"].notna().any() else None,
            "bins": bins,
        }
        if zth == 0.50:
            print("  z_thr=0.50 (det12) ALL:", round(disc["zthr_0.50"]["all_dur_med_hr"], 2), round(disc["zthr_0.50"]["all_fwhm_med_hr"], 2), round(disc["zthr_0.50"]["all_cad_med_hr"], 2))
            print("  z_thr=0.50 bins:", [(round(b["v_med"], 2), b["n"], round(b["r_med"], 1), round(b["dur_med_hr"], 2), round(b["fwhm_med_hr"], 2), round(b["cad_med_hr"], 2), round(b["dth_med_deg"], 2)) for b in bins])

    pdf_nodet = detect_patches(df, col="lz_pk_rn", sigma_sm_min=20.0, sigma_det_hr=None, z_thr=0.50)
    disc["zthr_0.50_nodet"] = {
        "n_total": int(len(pdf_nodet)),
        "all_dur_med_hr": float(pdf_nodet["dur_hr"].median()),
        "all_fwhm_med_hr": float(pdf_nodet["fwhm_hr"].median()),
        "all_cad_med_hr": float(pdf_nodet["cad_hr"].median()) if pdf_nodet["cad_hr"].notna().any() else None,
        "slow_lt02_dur_hr": float(pdf_nodet[pdf_nodet["vss_dhr"] < 0.2]["dur_hr"].median()),
        "fast_gt13_dur_hr": float(pdf_nodet[pdf_nodet["vss_dhr"] > 1.3]["dur_hr"].median()),
    }

    # 6b. Un-detrended near-corotation persistence, revisit curve (out to 54 hr), & VR residual diagnostics!
    print("[corot-persist] Computing det20/det40/detNone persistence bands, bootstrap CIs & 54-hr revisits...")
    undet_summary = {}
    for dlab, sdet in [("det20", 20.0), ("det40", 40.0), ("detNone", None)]:
        pe_u = pe if dlab == "det20" else build_pair_stats(df, col="lz_pk_rn", sigma_det_hr=sdet, dt_min_hr=0.33, dt_max_hr=14.0, stride=2)[0]
        el_u = sorted(pe_u.keys())
        ag_u = agg_enc(pe_u, el_u)
        cu = corr_mat(ag_u["sp2"], ag_u["sxx2"], ag_u["syy2"], ag_u["cnt2"], min_cnt=120)
        with np.errstate(invalid="ignore", divide="ignore"):
            thu = ag_u["sth2"] / ag_u["cnt2"]; dtu = ag_u["sdt2"] / ag_u["cnt2"]
        fu = {}
        for m in ("spatial_exp", "temporal_exp", "mixed_exp", "mixed_2comp"):
            fm_u = fit_2d_global(thu, dtu, cu, ag_u["cnt2"], model=m)
            fu[m] = {k: v for k, v in fm_u.items() if k != "x"}
        bands = extract_corot_bands(ag_u, min_cnt=120)
        bci = boot_corot_and_r2(pe_u, el_u, B_band=args.boot_B, B_fit=min(400, args.boot_B), seed=2028 + len(dlab), min_cnt=120)
        undet_summary[dlab] = {"fits": fu, "bands": bands, "boot_ci95": bci}
        print(f"  {dlab:7s}: R2(m/t/s)={fu['mixed_exp']['w_r2']:.3f}/{fu['temporal_exp']['w_r2']:.3f}/{fu['spatial_exp']['w_r2']:.3f} "
              f"tau0={fu['mixed_exp']['params']['tau0']:.2f} | Cme={bands['c_me']:.3f} Clo={bands['c_lo']:+.3f} "
              f"Rlm={bands['r_lo_me']:.3f} [{bci['r_lo_me']['ci95_lo']:.3f},{bci['r_lo_me']['ci95_hi']:.3f}] "
              f"Cfar={bands['c_far']:+.3f} [{bci['c_far']['ci95_lo']:+.3f},{bci['c_far']['ci95_hi']:+.3f}]")

    revisit_encsub = compute_revisit_curve(df, col="lz_pk_rn", enc_sub=True, B_boot=args.boot_B, seed=77, stride=3)
    revisit_nosub = compute_revisit_curve(df, col="lz_pk_rn", enc_sub=False, B_boot=args.boot_B, seed=78, stride=3)
    print("  Revisit (enc-mean, |dth|<1.5 deg):", [(f"{r['dt_lo_hr']:.0f}-{r['dt_hi_hr']:.0f}h", round(r["c_near"], 3), [round(x, 3) for x in r["c_near_ci95"]]) for r in revisit_encsub[4:]])

    # Un-detrended robustness across indicators, mappings, radii, and VR positive control
    detnone_robust = {}
    dn_specs = [
        ("lz_pk_rn", dict(col="lz_pk_rn")),
        ("lz_pk_eps4_rn", dict(col="lz_pk_eps4_rn")),
        ("z_pk_rn_linear", dict(col="z_pk_rn")),
        ("ldB_pk_rn", dict(col="ldB_pk_rn")),
        ("lz_m24_rn", dict(col="lz_m24_rn")),
        ("ball_Vbg12", dict(col="lz_pk_rn", phi_col="phi_ss12_deg", v_col="vss12_dhr", require_vr=True)),
        ("ball_const350", dict(col="lz_pk_rn", phi_col="phi_ss_c350_deg", v_col="vss_c350_dhr")),
        ("ball_parker_acc", dict(col="lz_pk_rn", phi_col="phi_ss_pk_deg", v_col="vss_pk_dhr", require_vr=True)),
        ("pure_orbital_sc", dict(col="lz_pk_rn", phi_col="phi_sc_deg", v_col="vsc_dhr")),
        ("r_18_35Rs", dict(col="lz_pk_rn", r_range=(18.0, 35.0))),
        ("r_ge_35Rs", dict(col="lz_pk_rn", r_range=(35.0, 80.0))),
        ("plasma_VR_control", dict(col="VR_kms", require_vr=True)),
    ]
    for nm, kw in dn_specs:
        pe_r, _ = build_pair_stats(df, sigma_det_hr=None, stride=2, **kw)
        ag_r = agg_enc(pe_r, sorted(pe_r.keys()))
        cr = corr_mat(ag_r["sp2"], ag_r["sxx2"], ag_r["syy2"], ag_r["cnt2"], min_cnt=100)
        with np.errstate(invalid="ignore", divide="ignore"):
            thr = ag_r["sth2"] / ag_r["cnt2"]; dtr = ag_r["sdt2"] / ag_r["cnt2"]
        fm_r = fit_2d_global(thr, dtr, cr, ag_r["cnt2"], model="mixed_exp")
        ft_r = fit_2d_global(thr, dtr, cr, ag_r["cnt2"], model="temporal_exp")
        bd_r = extract_corot_bands(ag_r, min_cnt=100)
        detnone_robust[nm] = {
            "tau0": fm_r["params"]["tau0"], "dth0": fm_r["params"]["dth0"],
            "r2_mixed": fm_r["w_r2"], "r2_temporal": ft_r["w_r2"],
            **bd_r,
        }

    # Empirical VR - Vbg24 hourly residual statistics
    lags_v = [1, 2, 4, 6, 12, 24]
    spv_r = np.zeros(len(lags_v)); sxv_r = np.zeros(len(lags_v)); syv_r = np.zeros(len(lags_v))
    all_dv_hr = []
    for e in el:
        gh = df[df["enc"] == e].sort_values("t_ns").iloc[::6].reset_index(drop=True)
        ok_v = (~gh["hcs_clean"].values) & np.isfinite(gh["VR_kms"].values) & np.isfinite(gh["vbg24_kms"].values)
        dv = np.where(ok_v, gh["VR_kms"].values - gh["vbg24_kms"].values, np.nan)
        all_dv_hr.append(dv[ok_v])
        for k, L in enumerate(lags_v):
            mv = ok_v[:-L] & ok_v[L:]
            if mv.any():
                a, b = dv[:-L][mv], dv[L:][mv]
                spv_r[k] += (a * b).sum(); sxv_r[k] += (a * a).sum(); syv_r[k] += (b * b).sum()
    all_dv_hr = np.concatenate(all_dv_hr)
    vr_resid_stats = {
        "n_hr": int(len(all_dv_hr)),
        "std_kms": float(np.std(all_dv_hr)),
        "iqr_sigma_kms": float((np.percentile(all_dv_hr, 75) - np.percentile(all_dv_hr, 25)) / 1.34898),
        "p10_p90_kms": [float(np.percentile(all_dv_hr, 10)), float(np.percentile(all_dv_hr, 90))],
        "acf_hr": {str(L): float(spv_r[k] / np.sqrt(sxv_r[k] * syv_r[k])) for k, L in enumerate(lags_v)},
    }
    print("[vr-resid]", vr_resid_stats)

    # 7. Shi et al. (2022) benchmarks
    shi = {
        "E01_corot": compute_wavelet_benchmark(df, "2018-11-02T06:00:00Z", "2018-11-04T00:00:00Z", col="lz_pk_rn"),
        "E06_fast": compute_wavelet_benchmark(df, "2020-09-25T18:00:00Z", "2020-09-28T12:00:00Z", col="lz_pk_rn"),
        "E10_corot": compute_wavelet_benchmark(df, "2021-11-18T00:00:00Z", "2021-11-20T00:00:00Z", col="lz_pk_rn"),
    }
    print("[shi2022]", shi)

    # 8. Zero-lag cross-correlations
    xcorr = {}
    for pc in ["VR_kms", "np_cm3", "Tp_K", "dBmag_rel", "z_mode24", "sb_frac_025"]:
        zs, ps = [], []
        for e in el:
            s = df[df["enc"] == e].sort_values("t_ns")
            hc = s["hcs_clean"].values
            z1 = gauss_detrend_1d(np.where(~hc, s["lz_pk_rn"].values, np.nan), 120.0)
            p1 = gauss_detrend_1d(np.where(~hc, s[pc].values, np.nan), 120.0)
            ok = np.isfinite(z1) & np.isfinite(p1) & (~hc)
            if ok.sum() > 20 and np.std(p1[ok]) > 0:
                zs.append(z1[ok] / np.std(z1[ok])); ps.append(p1[ok] / np.std(p1[ok]))
        if zs:
            xcorr[pc] = float(np.corrcoef(np.concatenate(zs), np.concatenate(ps))[0, 1])
    print("[xcorr]", {k: round(v, 3) for k, v in xcorr.items()})

    out = {
        "n_rows_10m": int(len(df)), "n_enc": int(len(el)),
        "meta": {k: v.tolist() for k, v in meta.items()},
        "c_2d_obs": c2, "cnt_2d": ag["cnt2"],
        "th_2d_mean": np.where(ag["cnt2"] >= 120, thm, np.nan),
        "dt_2d_mean": np.where(ag["cnt2"] >= 120, dtm, np.nan),
        "c_sgn_obs": csgn, "cnt_sgn": ag["cnts"],
        "fits_2d": fits_2d, "loeo_cv": loeo, "drift": drift,
        "boot_conv": boot_conv, "boot_2comp": boot_2c,
        "acf_1min": acf_1m, "psd_48hr": psd_48, "rv_table": rv_table,
        "sensitivity": sens, "discrete": disc, "shi2022_benchmarks": shi,
        "zero_lag_xcorr": xcorr,
        "undetrended_corotation": {
            "det_comparison": undet_summary,
            "revisit_encsub": revisit_encsub,
            "revisit_nosub": revisit_nosub,
            "detnone_robustness": detnone_robust,
            "vr_resid_stats": vr_resid_stats,
        },
    }
    with open(args.out_json, "w") as f:
        json.dump(clean_json(out), f, indent=2)
    print(f"[done] Wrote {args.out_json} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()

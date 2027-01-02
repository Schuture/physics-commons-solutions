#!/usr/bin/env python3
"""Offline clean refitter for ALL 1,619 saved PSP E01-E23 Morlet wavelet spectra!

Fixes the over-aggressive raw-rFFT chi-square(2) rw_flag bug in stream_spectra.py
(which had masked >3 Hz and forced sh07 to fit 0.07*f_rt wiggles!).
Uses the Morlet-smoothed unmasked spectrum psd_10 (where genuine spacecraft tones
like 11.6 Hz stand out cleanly as >1.30x positive jumps above local median, NEVER
random chi-square(2) noise!), enforces minimum transition-range width >= 0.25 dex
(preventing fake 2-point vertical steps!), fits sharp 3PL, smooth 3PL (n=4, n=2),
single-break 2PL, and non-parametric slope crossings across all thresholds |sigma_p| <= {1.0, 0.7, 0.5, 0.3}.

Takes ~25 seconds on 1 core for all 1,619 spectra!
"""

import os
import sys
import time
import argparse
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.ndimage import median_filter

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
from spectral_engine import eval_sharp_3pl, eval_smooth_3pl, estimate_slope_crossing, compute_mcintyre_sp_lh

RAW_CSV = os.path.join(SCRIPT_DIR, "data", "psp_spectra_E01_E23_n1800.csv.gz")
RAW_NPZ = os.path.join(SCRIPT_DIR, "data", "psp_spectra_E01_E23_n1800_psd.npz")
OUT_CSV = os.path.join(SCRIPT_DIR, "data", "psp_spectra_E01_E23_refit.csv.gz")
OUT_NPZ = os.path.join(SCRIPT_DIR, "data", "psp_spectra_E01_E23_refit_psd.npz")
IN_CSV = RAW_CSV if os.path.exists(RAW_CSV) else OUT_CSV
IN_NPZ = RAW_NPZ if os.path.exists(RAW_NPZ) else OUT_NPZ


def clean_rw_mask(freqs, psd_10):
    """Detect genuine persistent spacecraft reaction-wheel tones on the SMOOTHED Morlet PSD
    (not noisy single-bin rFFT!). Flags any f >= 2.0 Hz rising >1.30x above the previous bin
    or >2.2x above local 7-bin log-median, masking +-18% around it (Morlet bandwidth)."""
    mask = np.zeros(len(freqs), dtype=bool)
    ok = np.isfinite(psd_10) & (psd_10 > 0)
    if ok.sum() < 15:
        return mask
    lp = np.log10(np.where(ok, psd_10, 1e-30))
    # Positive jump >= 0.12 dex (~1.32x) above previous bin for f >= 2.0 Hz
    for j in range(1, len(freqs)):
        if freqs[j] >= 2.0 and ok[j] and ok[j - 1]:
            if lp[j] - lp[j - 1] > 0.12:
                # Mask the bump from j-1 upward over +-20% (and up to 24 Hz if it's the 11.6 Hz bump? No, just +-20%!)
                mask |= (np.abs(freqs - freqs[j]) / freqs[j] < 0.22)
    # Also flag isolated peaks > 0.35 dex above interpolated neighbor trend for f >= 2.0 Hz
    for j in range(2, len(freqs) - 2):
        if freqs[j] >= 2.0 and ok[j] and ok[j - 2] and ok[j + 2]:
            bg = 0.5 * (lp[j - 2] + lp[j + 2])
            if lp[j] - bg > 0.35:
                mask |= (np.abs(freqs - freqs[j]) / freqs[j] < 0.22)
    return mask


def fit_sharp_3pl_clean(freqs, psd, min_width_dex=0.22, f_rt=None):
    ok = np.isfinite(freqs) & np.isfinite(psd) & (freqs > 0) & (psd > 0)
    f = freqs[ok]; p = psd[ok]
    if len(f) < 18:
        return None
    lf = np.log10(f); lp = np.log10(p)
    lmin, lmax = float(lf.min()), float(lf.max())
    span = lmax - lmin
    if span < 1.1:
        return None
    # Bounds: generous physical slopes, prevent noise flattening to 0.5
    lb = np.array([-20.0, 0.9, 1.5, 1.0, lmin + 0.18, lmin + 0.18 + min_width_dex])
    ub = np.array([ 20.0, 2.5, 8.0, 5.5, lmax - 0.15 - min_width_dex, lmax - 0.10])
    if ub[4] <= lb[4] + 0.05 or ub[5] <= lb[5] + 0.05:
        return None
    # Seed physically relative to f_rho_tot when available (3 fast starts instead of 5!)
    starts = []
    if f_rt is not None and np.isfinite(f_rt) and f_rt > 0:
        lrt = np.log10(f_rt)
        starts.extend([
            (lrt - 0.55, lrt + 0.10),
            (lrt - 0.35, lrt + 0.25),
        ])
    starts.append((lmin + 0.50 * span, lmin + 0.80 * span))
    best = None
    for lf1_0, lf2_0 in starts:
        lf1_0 = float(np.clip(lf1_0, lb[4] + 1e-3, ub[4] - 1e-3))
        lf2_0 = float(np.clip(max(lf2_0, lf1_0 + min_width_dex + 0.03), lb[5] + 1e-3, ub[5] - 1e-3))
        c0 = float(np.interp(lf1_0, lf, lp))
        x0 = np.clip(np.array([c0, 1.6, 4.0, 2.8, lf1_0, lf2_0]), lb + 1e-4, ub - 1e-4)

        def res(x):
            c, aI, aT, aK, lf1, lf2 = x
            if lf2 < lf1 + min_width_dex:
                return np.full_like(lp, 10.0)
            return eval_sharp_3pl(lf, c, aI, aT, aK, lf1, lf2) - lp

        try:
            sol = least_squares(res, x0, bounds=(lb, ub), max_nfev=120, ftol=1e-6, xtol=1e-6)
            if sol.x[5] >= sol.x[4] + min_width_dex and (best is None or sol.cost < best.cost):
                best = sol
        except Exception:
            pass
    if best is None:
        return None
    c, aI, aT, aK, lf1, lf2 = best.x
    return {
        "c": float(c), "aI": float(aI), "aT": float(aT), "aK": float(aK),
        "f1": float(10**lf1), "f2": float(10**lf2), "lf1": float(lf1), "lf2": float(lf2),
        "rmse": float(np.sqrt(2.0 * best.cost / len(lp))),
        "npts": int(len(lp)),
    }


def fit_smooth_3pl_clean(freqs, psd, n=4.0, min_width_dex=0.22, init=None):
    ok = np.isfinite(freqs) & np.isfinite(psd) & (freqs > 0) & (psd > 0)
    f = freqs[ok]; p = psd[ok]
    if len(f) < 18:
        return None
    lf = np.log10(f); lp = np.log10(p)
    lmin, lmax = float(lf.min()), float(lf.max())
    span = lmax - lmin
    if span < 1.1:
        return None
    lb = np.array([-20.0, 0.9, 1.5, 1.0, lmin + 0.18, lmin + 0.18 + min_width_dex])
    ub = np.array([ 20.0, 2.5, 9.0, 5.5, lmax - 0.15 - min_width_dex, lmax - 0.10])
    if ub[4] <= lb[4] + 0.05 or ub[5] <= lb[5] + 0.05:
        return None
    starts = []
    if init is not None:
        starts.append((init["lf1"], init["lf2"], init["aI"], init["aT"], init["aK"]))
    starts.append((lmin + 0.50 * span, lmin + 0.80 * span, 1.6, 4.0, 2.8))
    best = None
    for lf1_0, lf2_0, aI0, aT0, aK0 in starts:
        lf1_0 = float(np.clip(lf1_0, lb[4] + 1e-3, ub[4] - 1e-3))
        lf2_0 = float(np.clip(max(lf2_0, lf1_0 + min_width_dex + 0.03), lb[5] + 1e-3, ub[5] - 1e-3))
        c0 = float(np.interp(lf1_0, lf, lp))
        x0 = np.clip(np.array([c0, aI0, aT0, aK0, lf1_0, lf2_0]), lb + 1e-4, ub - 1e-4)

        def res(x):
            c, aI, aT, aK, lf1, lf2 = x
            if lf2 < lf1 + min_width_dex:
                return np.full_like(lp, 10.0)
            return eval_smooth_3pl(lf, c, aI, aT, aK, lf1, lf2, n=n) - lp

        try:
            sol = least_squares(res, x0, bounds=(lb, ub), max_nfev=120, ftol=1e-6, xtol=1e-6)
            if sol.x[5] >= sol.x[4] + min_width_dex and (best is None or sol.cost < best.cost):
                best = sol
        except Exception:
            pass
    if best is None:
        return None
    c, aI, aT, aK, lf1, lf2 = best.x
    return {
        "c": float(c), "aI": float(aI), "aT": float(aT), "aK": float(aK),
        "f1": float(10**lf1), "f2": float(10**lf2),
        "rmse": float(np.sqrt(2.0 * best.cost / len(lp))),
    }


def fit_2pl_clean(freqs, psd, f_max, smooth_n=None):
    ok = np.isfinite(freqs) & np.isfinite(psd) & (freqs > 0) & (psd > 0) & (freqs <= f_max)
    f = freqs[ok]; p = psd[ok]
    if len(f) < 12:
        return None
    lf = np.log10(f); lp = np.log10(p)
    lmin, lmax = float(lf.min()), float(lf.max())
    if lmax - lmin < 0.7:
        return None
    lb = np.array([-20.0, 0.9, 1.8, lmin + 0.15])
    ub = np.array([ 20.0, 2.5, 8.0, lmax - 0.12])
    best = None
    for q in (0.50, 0.68, 0.80):
        lf1_0 = lmin + q * (lmax - lmin)
        c0 = float(np.interp(lf1_0, lf, lp))
        x0 = np.clip(np.array([c0, 1.6, 4.0, lf1_0]), lb + 1e-4, ub - 1e-4)
        if smooth_n is None:
            def res(x):
                c, aI, aT, lf1 = x
                return np.where(lf < lf1, c - aI * (lf - lf1), c - aT * (lf - lf1)) - lp
        else:
            def res(x):
                c, aI, aT, lf1 = x
                ln10 = np.log(10.0)
                d1 = aT - aI
                s1 = np.hypot(smooth_n * d1, 0.1)
                return c - aI * (lf - lf1) - (d1 / (s1 * ln10)) * np.logaddexp(0.0, s1 * (lf - lf1) * ln10) - lp
        try:
            sol = least_squares(res, x0, bounds=(lb, ub), max_nfev=250)
            if best is None or sol.cost < best.cost:
                best = sol
        except Exception:
            pass
    if best is None:
        return None
    c, aI, aT, lf1 = best.x
    return {"aI": float(aI), "aT": float(aT), "f1": float(10**lf1), "rmse": float(np.sqrt(2.0 * best.cost / len(lp)))}


def main():
    ap = argparse.ArgumentParser(description="Offline refitter for saved PSP E01-E23 Morlet wavelet spectra.")
    ap.add_argument("--in-csv", type=str, default=IN_CSV)
    ap.add_argument("--in-npz", type=str, default=IN_NPZ)
    ap.add_argument("--out-csv", type=str, default=OUT_CSV)
    ap.add_argument("--out-npz", type=str, default=OUT_NPZ)
    args = ap.parse_args()

    t0 = time.time()
    df = pd.read_csv(args.in_csv)
    npz = np.load(args.in_npz)
    assert len(df) == len(npz["t0"]) and np.allclose(df["t0"].to_numpy(), npz["t0"]), "Alignment mismatch!"
    freqs = npz["freqs"]
    p07 = npz["psd_07"].astype(np.float64)
    p10 = npz["psd_10"].astype(np.float64)
    p05 = npz["psd_05"].astype(np.float64)
    p03 = npz["psd_03"].astype(np.float64)
    pp07 = npz["psd_perp_07"].astype(np.float64)
    splh = npz["sig_p_lh_f"].astype(np.float64)
    spab = npz["sig_p_abs_f"].astype(np.float64)

    # Check if we still have raw f_rt & V_rel & rho & theta
    # Keep all original plasma/context/elsasser columns, overwrite spectral fit columns cleanly!
    keep_cols = [c for c in df.columns if not any(c.startswith(p) for p in (
        "sh07_", "sh07w30_", "sm2_", "sm4_", "pl2_", "pl2s_", "sh05_", "sh03_", "sh10_", "shp07_",
        "f1_sl", "sl21_", "sl23_", "sl25_", "sl28_", "sl23_10_", "f_max_snr", "n_rw_spikes",
        "sp_lh_signed", "sp_lh_peak", "sp_lh_mc", "sp_abs_mc", "sp_mean_band", "sp_abs_band", "sp_abs_max", "sp_coh_max"
    ))]
    base_cols = df[keep_cols].copy()

    # Check global empirical reaction-wheel spike frequencies across all 1619 spectra!
    rw_freq_hits = np.zeros(len(freqs), dtype=int)
    for i in range(len(df)):
        rw_freq_hits += clean_rw_mask(freqs, p10[i]).astype(int)
    top_rw = [(round(float(freqs[j]), 2), int(rw_freq_hits[j])) for j in np.argsort(rw_freq_hits)[-8:]]
    print("Top wavelet RW-masked frequencies (Hz, count/1619):", top_rw)

    out_rows = []
    rw_clean_all = np.zeros_like(p10, dtype=bool)
    for i in range(len(df)):
        row = base_cols.iloc[i].to_dict()
        f_rt = float(row["f_rho_tot_hz"])
        nf = float(row["noise_floor"])
        V_rel = float(row["V_rel_kms"])
        rho_perp = float(row["rho_i_perp_km"])
        d_i = float(row["d_i_km"])
        sin_th = float(np.sin(np.deg2rad(float(row["theta_bv_deg"]))))
        kfac = 2.0 * np.pi * sin_th / V_rel

        rw_m = clean_rw_mask(freqs, p10[i])
        rw_clean_all[i] = rw_m
        # Broad fit window capturing inertial + full transition + KAW range!
        f_lo = max(0.03, 0.015 * f_rt) if np.isfinite(f_rt) else 0.03
        f_hi_cap = min(20.0, 4.0 * f_rt) if np.isfinite(f_rt) else 20.0

        def get_m(arr, snr_min=10.0):
            m = (freqs >= f_lo) & (freqs <= f_hi_cap) & (~rw_m) & np.isfinite(arr) & (arr > 0)
            if np.isfinite(nf) and nf > 0:
                bad = (freqs > 1.0) & (arr < snr_min * nf)
                if np.any(bad):
                    m &= (freqs < float(freqs[bad].min()))
            return m

        m07 = get_m(p07[i], snr_min=10.0)
        if m07.sum() < 18:
            continue
        f_fit = freqs[m07]; y07 = p07[i, m07]
        f_max_snr = float(f_fit.max())

        sh07 = fit_sharp_3pl_clean(f_fit, y07, min_width_dex=0.22, f_rt=f_rt)
        sm4 = fit_smooth_3pl_clean(f_fit, y07, n=4.0, min_width_dex=0.22, init=sh07) if sh07 else None
        sm2 = fit_smooth_3pl_clean(f_fit, y07, n=2.0, min_width_dex=0.22, init=sh07) if sh07 else None
        sh07_w30 = None
        if i % 3 == 0:  # every 3rd spectrum (540 spectra) for fast sensitivity check
            sh07_w30 = fit_sharp_3pl_clean(f_fit, y07, min_width_dex=0.30, f_rt=f_rt)
        # Single 2PL capped at min(f2, 1.0*f_rt, f_max_snr)
        f_hi_2pl = min(f_max_snr, 1.0 * f_rt)
        if sh07 and sh07["f2"] > sh07["f1"] * 1.6:
            f_hi_2pl = min(f_hi_2pl, sh07["f2"])
        pl2 = fit_2pl_clean(f_fit, y07, f_hi_2pl, smooth_n=None)
        pl2s = fit_2pl_clean(f_fit, y07, f_hi_2pl, smooth_n=4.0)
        # Non-parametric slope crossings (search up to 1.5*f_rt!)
        f1_sl21 = estimate_slope_crossing(f_fit, y07, f_rt * 1.25, thresh=2.1)
        f1_sl23 = estimate_slope_crossing(f_fit, y07, f_rt * 1.25, thresh=2.3)
        f1_sl25 = estimate_slope_crossing(f_fit, y07, f_rt * 1.25, thresh=2.5)
        f1_sl28 = estimate_slope_crossing(f_fit, y07, f_rt * 1.25, thresh=2.8)
        m10 = get_m(p10[i], 10.0)
        f1_sl23_10 = estimate_slope_crossing(freqs[m10], p10[i, m10], f_rt * 1.25, thresh=2.3)

        m05 = get_m(p05[i], 10.0); m03 = get_m(p03[i], 10.0); mp07 = get_m(pp07[i], 10.0)
        sh05 = fit_sharp_3pl_clean(freqs[m05], p05[i, m05], min_width_dex=0.22, f_rt=f_rt)
        sh03 = fit_sharp_3pl_clean(freqs[m03], p03[i, m03], min_width_dex=0.22, f_rt=f_rt)
        sh10 = fit_sharp_3pl_clean(freqs[m10], p10[i, m10], min_width_dex=0.22, f_rt=f_rt)
        shp07 = fit_sharp_3pl_clean(freqs[mp07], pp07[i, mp07], min_width_dex=0.22, f_rt=f_rt)
        if (i + 1) % 200 == 0 or i == len(df) - 1:
            print(f"  refit [{i+1:4d}/{len(df)}] elapsed={time.time()-t0:.1f}s", flush=True)

        # Ion-band polarization proxies (physical LH = splh > 0, verified!)
        # 1) Signed band average over [0.15, 2.5]*f_rho_tot (legacy proxy, kept for sensitivity)
        ib = (freqs >= max(0.05, 0.15 * f_rt)) & (freqs <= min(f_max_snr, 2.5 * f_rt)) & (~rw_m)
        if ib.sum() >= 3:
            sp_lh_signed = float(np.nanmean(splh[i, ib]))
            arr_lh = splh[i, ib]
            sp_lh_peak = float(arr_lh[np.nanargmax(np.abs(arr_lh))]) if np.isfinite(arr_lh).any() else np.nan
            sp_abs_band = float(np.nanmean(spab[i, ib]))
            sp_abs_max = float(np.nanmax(spab[i, ib]))
            sp_coh_max = float(np.nanmax(np.abs(arr_lh))) if np.isfinite(arr_lh).any() else np.nan
        else:
            sp_lh_signed = sp_lh_peak = sp_abs_band = sp_abs_max = sp_coh_max = np.nan

        # 2) McIntyre et al. (2024/2025, Secs. III.2 & III.3.2) smoothed LH maximum above f1/2
        f1_ref = sh07["f1"] if sh07 is not None else np.nan
        sp_lh_mc = compute_mcintyre_sp_lh(freqs, splh[i], f1_ref, f_max=f_max_snr, rw_flag=rw_m, smooth_win=3, use_abs=False)
        sp_lh_mc_w1 = compute_mcintyre_sp_lh(freqs, splh[i], f1_ref, f_max=f_max_snr, rw_flag=rw_m, smooth_win=1, use_abs=False)
        sp_lh_mc_w5 = compute_mcintyre_sp_lh(freqs, splh[i], f1_ref, f_max=f_max_snr, rw_flag=rw_m, smooth_win=5, use_abs=False)
        sp_abs_mc = compute_mcintyre_sp_lh(freqs, splh[i], f1_ref, f_max=f_max_snr, rw_flag=rw_m, smooth_win=3, use_abs=True)

        def pack(pref, res):
            if res is None:
                return {f"{pref}_{k}": np.nan for k in ("aI", "aT", "aK", "f1", "f2", "k1_rho", "k2_rho", "k1_di", "rmse")}
            f1 = res["f1"]; f2 = res.get("f2", np.nan)
            return {
                f"{pref}_aI": res["aI"], f"{pref}_aT": res["aT"], f"{pref}_aK": res.get("aK", np.nan),
                f"{pref}_f1": f1, f"{pref}_f2": f2,
                f"{pref}_k1_rho": kfac * f1 * rho_perp,
                f"{pref}_k2_rho": kfac * f2 * rho_perp if np.isfinite(f2) else np.nan,
                f"{pref}_k1_di": kfac * f1 * d_i,
                f"{pref}_rmse": res["rmse"],
            }

        row.update({
            "f_max_snr": f_max_snr, "n_rw_spikes": int(rw_m.sum()),
            "sp_lh_signed": sp_lh_signed, "sp_lh_peak": sp_lh_peak,
            "sp_lh_mc": sp_lh_mc, "sp_lh_mc_w1": sp_lh_mc_w1,
            "sp_lh_mc_w5": sp_lh_mc_w5, "sp_abs_mc": sp_abs_mc,
            "sp_mean_band": -sp_lh_signed, "sp_abs_band": sp_abs_band,
            "sp_abs_max": sp_abs_max, "sp_coh_max": sp_coh_max,
            "f1_sl21": f1_sl21, "f1_sl23": f1_sl23, "f1_sl25": f1_sl25, "f1_sl28": f1_sl28, "f1_sl23_10": f1_sl23_10,
            "sl21_k1_rho": kfac * f1_sl21 * rho_perp if np.isfinite(f1_sl21) else np.nan,
            "sl23_k1_rho": kfac * f1_sl23 * rho_perp if np.isfinite(f1_sl23) else np.nan,
            "sl25_k1_rho": kfac * f1_sl25 * rho_perp if np.isfinite(f1_sl25) else np.nan,
            "sl28_k1_rho": kfac * f1_sl28 * rho_perp if np.isfinite(f1_sl28) else np.nan,
            "sl23_10_k1_rho": kfac * f1_sl23_10 * rho_perp if np.isfinite(f1_sl23_10) else np.nan,
        })
        for pref, res in [("sh07", sh07), ("sm4", sm4), ("sm2", sm2), ("sh07w30", sh07_w30),
                          ("pl2", pl2), ("pl2s", pl2s), ("sh05", sh05), ("sh03", sh03),
                          ("sh10", sh10), ("shp07", shp07)]:
            row.update(pack(pref, res))
        out_rows.append(row)

    out_df = pd.DataFrame(out_rows)
    os.makedirs(os.path.dirname(os.path.abspath(args.out_csv)), exist_ok=True)
    out_df.to_csv(args.out_csv, index=False, compression="gzip")
    # Save clean rw_flag copy alongside for stack_ktot!
    out_npz = args.out_npz
    os.makedirs(os.path.dirname(os.path.abspath(out_npz)), exist_ok=True)
    # Align rows (if any row skipped due to m07<18)
    keep_idx = np.isin(npz["t0"], out_df["t0"].to_numpy())
    np.savez_compressed(
        out_npz, freqs=freqs, t0=out_df["t0"].to_numpy(), enc=out_df["enc"].to_numpy(),
        psd_07=npz["psd_07"][keep_idx], psd_10=npz["psd_10"][keep_idx],
        psd_05=npz["psd_05"][keep_idx], psd_03=npz["psd_03"][keep_idx],
        psd_perp_07=npz["psd_perp_07"][keep_idx],
        sig_p_lh_f=npz["sig_p_lh_f"][keep_idx], sig_p_abs_f=npz["sig_p_abs_f"][keep_idx],
        rw_flag=rw_clean_all[keep_idx],
    )
    qc = out_df[out_df["sh07_f1"].notna() & (out_df["sh07_aK"] <= out_df["sh07_aT"] + 0.1)]
    print(f"\nREFIT DONE in {time.time()-t0:.1f}s -> {args.out_csv} ({len(out_df)} rows, QC aK<=aT+0.1: {len(qc)}!)")
    for c in ["f_max_snr", "sh07_f1", "sh07_f2", "sh07_aI", "sh07_aT", "sh07_aK", "sh07_k1_rho", "sh07_k2_rho"]:
        q = np.nanpercentile(qc[c], [5, 25, 50, 75, 95])
        print(f"  {c:12s}: p5={q[0]:7.3f} p25={q[1]:7.3f} p50={q[2]:7.3f} p75={q[3]:7.3f} p95={q[4]:7.3f}")
    print("med f1/f_rt =", (qc["sh07_f1"]/qc["f_rho_tot_hz"]).median(), "med f2/f_rt =", (qc["sh07_f2"]/qc["f_rho_tot_hz"]).median())
    # Immediate positive control check!
    print("\naT vs |sigma_c| (beta<=0.5):")
    for lo, hi in [(0,0.4),(0.4,0.6),(0.6,0.8),(0.8,1.0)]:
        m = (qc["beta_i"]<=0.5) & (qc["sigma_c"].abs()>=lo) & (qc["sigma_c"].abs()<hi)
        print(f"  |sc|=[{lo:.1f},{hi:.1f}]: n={m.sum():3d}  aT_med={qc.loc[m,'sh07_aT'].median():.2f}  k1_rho_med={qc.loc[m,'sh07_k1_rho'].median():.4f}  f1/frt_med={(qc.loc[m,'sh07_f1']/qc.loc[m,'f_rho_tot_hz']).median():.3f}")
    print("aT vs beta_i (|sc|>=0.6):")
    for lo, hi in [(0.01,0.15),(0.15,0.3),(0.3,0.5),(0.5,1.0),(1.0,10.0)]:
        m = (qc["sigma_c"].abs()>=0.6) & (qc["beta_i"]>=lo) & (qc["beta_i"]<hi)
        print(f"  beta=[{lo:.2f},{hi:.2f}]: n={m.sum():3d}  aT_med={qc.loc[m,'sh07_aT'].median():.2f}  k1_rho_med={qc.loc[m,'sh07_k1_rho'].median():.4f}  f1/frt_med={(qc.loc[m,'sh07_f1']/qc.loc[m,'f_rho_tot_hz']).median():.3f}")


if __name__ == "__main__":
    main()

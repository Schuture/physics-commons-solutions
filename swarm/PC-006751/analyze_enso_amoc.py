#!/usr/bin/env python3
"""Reproducible ENSO & AMOC analysis for PC-006751 using extracted CEDA NAHosMIP + CMIP6 piControl data.

Usage (from this submission directory):
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 analyze_enso_amoc.py \
        --data-dir data --out-dir .
"""
import argparse
import json
import os
import zlib
import numpy as np
from scipy import signal, stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def load_npz(data_dir, key):
    p = os.path.join(data_dir, key.replace("/", "__") + ".npz")
    if not os.path.exists(p):
        return None
    return np.load(p, allow_pickle=False)


def get_tp_array(ds):
    """Return 3D tropical Pacific SST array (nt, ny, nx) from either raw 'tp' or compact SVD fields."""
    if "tp" in ds.files:
        return ds["tp"]
    tp_lats = ds["tp_lats"]
    clim = ds["tp_clim"].astype(np.float64)
    slope = ds["tp_slope"].astype(np.float64).ravel()
    valid = ds["tp_valid"].ravel()
    x_mean = ds["tp_xmean"].astype(np.float64)
    Us = ds["tp_Us_q"].T.astype(np.float64) * float(ds["tp_Us_scale"])
    Vt = ds["tp_Vt_q"].astype(np.float64) * float(ds["tp_Vt_scale"])
    n = Us.shape[0]
    ny, nx = clim.shape[1], clim.shape[2]
    w = np.sqrt(np.cos(np.deg2rad(tp_lats)))[:, None] * np.ones((1, nx))
    w_flat = w.ravel()[valid]
    flat = np.full((n, ny * nx), np.nan, dtype=np.float64)
    t = np.arange(n, dtype=np.float64)
    t = t - t.mean()
    flat[:, valid] = (Us @ Vt + x_mean[None, :]) / w_flat[None, :] + np.outer(t, slope[valid])
    return (flat.reshape(-1, 12, ny, nx) + clim[None, :, :, :]).reshape(n, ny, nx).astype(np.float32)


def make_full_years(x, time_yr=None):
    n = (len(x) // 12) * 12
    return np.asarray(x[:n], dtype=np.float64), (np.asarray(time_yr[:n], dtype=np.float64) if time_yr is not None else None)


def anomalies(x, mode="lin"):
    """Remove own 12-month climatology, then apply detrending mode ('raw', 'lin', 'quad', 'bp').
    Returns (anom, clim_12, seas_amp).
    """
    x, _ = make_full_years(x)
    x2 = x.reshape(-1, 12)
    clim = np.nanmean(x2, axis=0)
    seas_amp = float(np.nanmax(clim) - np.nanmin(clim))
    a = (x2 - clim).ravel()
    ok = np.isfinite(a)
    if ok.sum() < 24:
        return a, clim, seas_amp
    t = np.arange(len(a), dtype=np.float64)
    if mode == "raw":
        out = a
    elif mode == "lin":
        c = np.polyfit(t[ok], a[ok], 1)
        out = a - np.polyval(c, t)
    elif mode == "quad":
        c = np.polyfit(t[ok], a[ok], 2)
        out = a - np.polyval(c, t)
    elif mode == "bp":
        c = np.polyfit(t[ok], a[ok], 1)
        al = a - np.polyval(c, t)
        al_f = np.where(np.isfinite(al), al, 0.0)
        # 1.5-yr to 8-yr Butterworth bandpass (dt=1/12 yr, fs=12 cyc/yr, nyq=6)
        sos = signal.butter(3, [1.0 / 8.0, 1.0 / 1.5], btype="bandpass", fs=12.0, output="sos")
        out = signal.sosfiltfilt(sos, al_f)
        out = np.where(ok, out, np.nan)
    else:
        raise ValueError(mode)
    out = out - np.nanmean(out)
    return out, clim, seas_amp


def anomalies_2d(arr, mode="lin"):
    """arr: (nt, ny, nx). Own 12-month climatology removed at each cell, optional linear detrend."""
    n = (arr.shape[0] // 12) * 12
    a = np.asarray(arr[:n], dtype=np.float64)
    ny, nx = a.shape[1], a.shape[2]
    a2 = a.reshape(-1, 12, ny, nx)
    clim = np.full((12, ny, nx), np.nan, dtype=np.float64)
    for m in range(12):
        subm = a2[:, m]
        ok = np.any(np.isfinite(subm), axis=0)
        if ok.any():
            clim[m, ok] = np.nanmean(subm[:, ok], axis=0)
    out = (a2 - clim).reshape(n, ny, nx)
    if mode == "lin":
        t = np.arange(n, dtype=np.float64)
        t = t - t.mean()
        denom = np.sum(t * t)
        flat = out.reshape(n, -1)
        valid = np.all(np.isfinite(flat), axis=0)
        if valid.any():
            slope = (t @ flat[:, valid]) / denom
            flat[:, valid] -= np.outer(t, slope)
        out = flat.reshape(n, ny, nx)
    return out, clim


def distinct_events(anom, thresh, positive=True, min_sep=9):
    """Count distinct threshold-crossing events separated by at least min_sep months.
    Each event is attributed to its peak within the active cluster.
    """
    x = np.asarray(anom, dtype=np.float64)
    hits = (x > thresh) if positive else (x < -abs(thresh))
    idx = np.where(hits & np.isfinite(x))[0]
    if len(idx) == 0:
        return []
    clusters = [[idx[0]]]
    for i in idx[1:]:
        if i - clusters[-1][-1] <= min_sep:
            clusters[-1].append(i)
        else:
            clusters.append([i])
    peaks = []
    for cl in clusters:
        vals = x[cl]
        pk = cl[int(np.argmax(vals) if positive else np.argmin(vals))]
        peaks.append((int(pk), float(x[pk])))
    return peaks


def ar1_decomp(anom):
    """Monthly AR(1) fit x_{t+1} = r1 x_t + eps_t -> r1, lambda = ln(r1) [mo^-1], sigma_eps, damping time [mo]."""
    a = anom[np.isfinite(anom)]
    x0, x1 = a[:-1], a[1:]
    r1 = float(np.corrcoef(x0, x1)[0, 1])
    sig = float(np.std(a, ddof=1))
    sig_eps = float(sig * np.sqrt(max(0.0, 1.0 - r1 * r1)))
    lam = float(np.log(r1)) if r1 > 0 else np.nan
    tau = float(-1.0 / lam) if (r1 > 0 and r1 < 1) else np.nan
    return dict(r1=r1, lam_mo=lam, tau_mo=tau, sigma_eps=sig_eps, sigma=sig)


def psd_stats(anom):
    a = np.where(np.isfinite(anom), anom, 0.0)
    nperseg = min(len(a), 360)  # 30-yr segments
    if nperseg < 120:
        nperseg = len(a)
    freqs, psd = signal.welch(a, fs=12.0, nperseg=nperseg, detrend=False)  # cyc/yr
    # Exclude zero freq
    m = freqs > 0
    f, p = freqs[m], psd[m]
    _trapz = getattr(np, "trapezoid", None) or np.trapz
    tot = _trapz(p, f)
    def band(pmin, pmax):
        bm = (f >= 1.0 / pmax) & (f <= 1.0 / pmin)
        return float(_trapz(p[bm], f[bm]) / tot) if bm.sum() >= 2 and tot > 0 else np.nan
    # Peak in 1.2 - 12 yr band
    em = (f >= 1.0 / 12.0) & (f <= 1.0 / 1.2)
    peak_per = float(1.0 / f[em][np.argmax(p[em])]) if em.any() else np.nan
    return dict(peak_period_yr=peak_per, frac_1_2yr=band(1.0, 2.0), frac_2_7yr=band(2.0, 7.0), frac_7_15yr=band(7.0, 15.0))


def mbb_indices(n, block_len, rng):
    nb = int(np.ceil(n / block_len))
    starts = rng.integers(0, n - block_len + 1, size=nb)
    idx = np.concatenate([np.arange(s, s + block_len) for s in starts])[:n]
    return idx


def _skew_batch(arr2d):
    """Unbiased sample skewness along axis=1 for shape (B, N)."""
    m = arr2d.mean(axis=1, keepdims=True)
    d = arr2d - m
    n = arr2d.shape[1]
    m2 = np.mean(d * d, axis=1)
    m3 = np.mean(d * d * d, axis=1)
    g1 = m3 / np.maximum(m2, 1e-30) ** 1.5
    return np.sqrt(n * (n - 1)) / (n - 2) * g1


def bootstrap_ratio(x_state, x_ctrl, block_len=36, nboot=4000, seed=42):
    """Vectorized moving-block bootstrap CI for std(x_state)/std(x_ctrl), delta_std, delta_skew, and two-sided p-value."""
    rng = np.random.default_rng(seed)
    xs = x_state[np.isfinite(x_state)]
    xc = x_ctrl[np.isfinite(x_ctrl)]
    ns, nc = len(xs), len(xc)
    bs = max(6, min(block_len, ns // 3))
    bc = max(6, min(block_len, nc // 3))
    obs_s, obs_c = float(np.std(xs, ddof=1)), float(np.std(xc, ddof=1))
    obs_ratio = obs_s / obs_c
    obs_skew_diff = float(stats.skew(xs, bias=False) - stats.skew(xc, bias=False))

    def draw_batch(x, n_out, blk, B):
        nb = int(np.ceil(n_out / blk))
        nx = len(x)
        starts = rng.integers(0, nx - blk + 1, size=(B, nb))
        offs = np.arange(blk)[None, None, :]
        idx = (starts[:, :, None] + offs).reshape(B, -1)[:, :n_out]
        return x[idx]

    ratios = np.empty(nboot)
    dstds = np.empty(nboot)
    dskews = np.empty(nboot)
    null_ratios = np.empty(nboot)
    chunk = 500
    for s in range(0, nboot, chunk):
        e = min(nboot, s + chunk)
        B = e - s
        sb = draw_batch(xs, ns, bs, B)
        cb = draw_batch(xc, nc, bc, B)
        nb_mat = draw_batch(xc, ns, bc, B)
        ss = sb.std(axis=1, ddof=1)
        sc = cb.std(axis=1, ddof=1)
        ratios[s:e] = ss / sc
        dstds[s:e] = ss - sc
        dskews[s:e] = _skew_batch(sb) - _skew_batch(cb)
        null_ratios[s:e] = nb_mat.std(axis=1, ddof=1) / obs_c

    p_null = float(np.mean(np.abs(np.log(null_ratios)) >= abs(np.log(obs_ratio))))
    return dict(
        std_state=obs_s, std_ctrl=obs_c, ratio=obs_ratio,
        ratio_ci95=[float(np.percentile(ratios, 2.5)), float(np.percentile(ratios, 97.5))],
        delta_std=obs_s - obs_c,
        delta_std_ci95=[float(np.percentile(dstds, 2.5)), float(np.percentile(dstds, 97.5))],
        delta_skew=obs_skew_diff,
        delta_skew_ci95=[float(np.percentile(dskews, 2.5)), float(np.percentile(dskews, 97.5))],
        ctrl_null_p05_p95=[float(np.percentile(null_ratios, 5.0)), float(np.percentile(null_ratios, 95.0))],
        ctrl_null_p025_p975=[float(np.percentile(null_ratios, 2.5)), float(np.percentile(null_ratios, 97.5))],
        p_vs_ctrl_null=p_null,
    )


def ctrl_window_spread(x_ctrl, win_yr, mode="lin"):
    """Non-overlapping and sliding (step 5 yr) windows of length win_yr in piControl."""
    x, _ = make_full_years(x_ctrl)
    a_full, _, _ = anomalies(x, mode=mode)
    s_full = float(np.nanstd(a_full, ddof=1))
    wm = win_yr * 12
    non_ov = []
    for s in range(0, len(x) - wm + 1, wm):
        a, _, sc = anomalies(x[s:s + wm], mode=mode)
        non_ov.append(float(np.nanstd(a, ddof=1)) / s_full)
    sliding = []
    for s in range(0, len(x) - wm + 1, 60):
        a, _, _ = anomalies(x[s:s + wm], mode=mode)
        sliding.append(float(np.nanstd(a, ddof=1)) / s_full)
    return dict(
        win_yr=win_yr,
        n_nonov=len(non_ov),
        nonov_ratios=non_ov,
        nonov_minmax=[float(min(non_ov)), float(max(non_ov))],
        sliding_p05_p95=[float(np.percentile(sliding, 5)), float(np.percentile(sliding, 95))],
        sliding_minmax=[float(min(sliding)), float(max(sliding))],
    )


def neff_bretherton(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    xx, yy = x[ok], y[ok]
    n = len(xx)
    if n < 10:
        return float(n)
    rx = np.corrcoef(xx[:-1], xx[1:])[0, 1]
    ry = np.corrcoef(yy[:-1], yy[1:])[0, 1]
    denom = 1.0 + max(0.0, rx * ry)
    return float(n * (1.0 - max(0.0, rx * ry)) / denom)


def ols_with_neff(x, y):
    n_com = min(len(x), len(y))
    x, y = x[:n_com], y[:n_com]
    ok = np.isfinite(x) & np.isfinite(y)
    xx, yy = x[ok], y[ok]
    if len(xx) < 10 or np.std(xx) == 0:
        return dict(slope=np.nan, se=np.nan, r=np.nan, p=np.nan, neff=0.0, n=int(len(xx)))
    res = stats.linregress(xx, yy)
    neff = max(4.0, neff_bretherton(xx, yy))
    # rescale SE from n-2 to neff-2
    s_err = res.stderr * np.sqrt(max(1.0, (len(xx) - 2) / (neff - 2)))
    tval = res.slope / s_err if s_err > 0 else np.nan
    pval = float(2.0 * stats.t.sf(abs(tval), df=max(2.0, neff - 2)))
    return dict(slope=float(res.slope), se=float(s_err), r=float(res.rvalue), p=pval, neff=float(neff), n=int(len(xx)))


def compute_eof_ec_basis(tp_ctrl, lats, lons, lat_lim=15.0, total_ss=None):
    """Compute first 2 EOFs of control tropical Pacific SST anomalies (area-weighted) and Takahashi E/C rotation."""
    lm = np.abs(lats) <= lat_lim
    lonm = (lons >= 120.0) & (lons <= 280.0)
    sub = tp_ctrl[:, lm, :][:, :, lonm]
    sub_a, _ = anomalies_2d(sub, mode="lin")
    w = np.sqrt(np.cos(np.deg2rad(lats[lm])))[:, None] * np.ones((1, lonm.sum()))
    sw = sub_a * w[None, :, :]
    flat = sw.reshape(sw.shape[0], -1)
    good = np.all(np.isfinite(flat), axis=0)
    X = flat[:, good]
    X = X - X.mean(axis=0, keepdims=True)
    U, S, Vt = np.linalg.svd(X, full_matrices=False)
    denom_ss = float(total_ss) if total_ss is not None else float(np.sum(S ** 2))
    var_exp = (S ** 2) / denom_ss
    # Orient EOF1 positive in eastern equatorial Pacific (lon > 210), EOF2 positive in central Pacific
    la_sub = lats[lm]
    lo_sub = lons[lonm]
    LO, LA = np.meshgrid(lo_sub, la_sub)
    ep_flag = (np.abs(LA) < 5) & (LO >= 210) & (LO <= 270)
    cp_flag = (np.abs(LA) < 5) & (LO >= 170) & (LO <= 210)
    ep_g = ep_flag.ravel()[good]
    cp_g = cp_flag.ravel()[good]

    e1, e2 = Vt[0].copy(), Vt[1].copy()
    p1, p2 = X @ e1, X @ e2
    if np.mean(e1[ep_g]) < 0:
        e1, p1 = -e1, -p1
    # Standardize PC1, PC2 to unit std in control
    s1, s2 = np.std(p1, ddof=1), np.std(p2, ddof=1)
    p1, p2 = p1 / s1, p2 / s2
    # Takahashi et al. (2011): orient PC2 so that PC1+PC2 peaks in EP and PC1-PC2 peaks in CP
    if np.mean((e1 * s1 + e2 * s2)[ep_g]) < np.mean((e1 * s1 - e2 * s2)[ep_g]):
        e2, p2 = -e2, -p2
    return dict(lm=lm, lonm=lonm, w=w, good=good, e1=e1, e2=e2, s1=float(s1), s2=float(s2),
                var_exp=[float(var_exp[0]), float(var_exp[1]), float(var_exp[2])],
                la_sub=la_sub, lo_sub=lo_sub)


def project_ec(tp_state, basis):
    sub = tp_state[:, basis["lm"], :][:, :, basis["lonm"]]
    sub_a, _ = anomalies_2d(sub, mode="lin")
    sw = sub_a * basis["w"][None, :, :]
    X = sw.reshape(sw.shape[0], -1)[:, basis["good"]]
    # Handle isolated NaNs if any (e.g. mask edge)
    X = np.where(np.isfinite(X), X, 0.0)
    pc1 = (X @ basis["e1"]) / basis["s1"]
    pc2 = (X @ basis["e2"]) / basis["s2"]
    E = (pc1 - pc2) / np.sqrt(2.0)  # Eastern Pacific index (sign/assignment verified below)
    C = (pc1 + pc2) / np.sqrt(2.0)  # Central Pacific index
    # Auto-verify which of (pc1-pc2)/sqrt2 vs (pc1+pc2)/sqrt2 correlates higher with Nino1+2 (EP)!
    LO, LA = np.meshgrid(basis["lo_sub"], basis["la_sub"])
    ep_g = ((np.abs(LA) < 5) & (LO >= 230) & (LO <= 275)).ravel()[basis["good"]]
    cp_g = ((np.abs(LA) < 5) & (LO >= 165) & (LO <= 205)).ravel()[basis["good"]]
    ep_ts = X[:, ep_g].mean(axis=1)
    cp_ts = X[:, cp_g].mean(axis=1)
    if abs(np.corrcoef(C, ep_ts)[0, 1]) > abs(np.corrcoef(E, ep_ts)[0, 1]):
        E, C = C, E
    if np.corrcoef(E, ep_ts)[0, 1] < 0:
        E = -E
    if np.corrcoef(C, cp_ts)[0, 1] < 0:
        C = -C
    return dict(std_pc1=float(np.std(pc1, ddof=1)), std_pc2=float(np.std(pc2, ddof=1)),
                std_E=float(np.std(E, ddof=1)), std_C=float(np.std(C, ddof=1)),
                r_E_ep=float(np.corrcoef(E, ep_ts)[0, 1]), r_C_cp=float(np.corrcoef(C, cp_ts)[0, 1]),
                E_skew=float(stats.skew(E, bias=False)), C_skew=float(stats.skew(C, bias=False)),
                E_ratio_C=float(np.std(E, ddof=1) / max(1e-9, np.std(C, ddof=1))))


def annual_mean(x):
    n = (len(x) // 12) * 12
    return np.nanmean(x[:n].reshape(-1, 12), axis=1)


def djf_mean(x):
    """DJF seasonal mean: year y uses Dec(y-1), Jan(y), Feb(y)."""
    n = (len(x) // 12) * 12
    ny = n // 12
    out = []
    for y in range(1, ny):
        out.append(np.nanmean([x[12 * y - 1], x[12 * y], x[12 * y + 1]]))
    return np.array(out, dtype=np.float64)


def itcz_centroid(zm_pr, zm_lats):
    """Precipitation-weighted latitude centroid in [15S, 15N]."""
    m = (zm_lats >= -15.0) & (zm_lats <= 15.0)
    p = np.nanmean(zm_pr[:, m], axis=0)
    p = np.maximum(p, 0.0)
    return float(np.sum(p * zm_lats[m]) / np.sum(p)) if np.sum(p) > 0 else np.nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    D = args.data_dir
    O = args.out_dir

    results = {"models": {}, "cross_checks": {}, "meta": {"rho0_amoc": 1025.0, "bootstrap_n": 4000, "block_len_mo": 36}}

    # 1. Cross-check Amon/ts vs Omon/tos
    for mod, kts, ktos in [("MM", "MM/u03-hos/ts", "MM/u03-hos/tos_chk"), ("LL", "LL/u03-hos/ts", "LL/u03-hos/tos")]:
        a, b = load_npz(D, kts), load_npz(D, ktos)
        if a is None or b is None:
            continue
        n = min(len(a["time_yr"]), len(b["time_yr"]))
        cc = {}
        for bn in ["nino12", "nino3", "nino34", "nino4", "ep_w", "ep_e", "tna", "tsa", "spna"]:
            x, y = np.asarray(a[f"box_{bn}"][:n], float), np.asarray(b[f"box_{bn}"][:n], float)
            ok = np.isfinite(x) & np.isfinite(y)
            xa, _, _ = anomalies(x, "lin")
            ya, _, _ = anomalies(y, "lin")
            cc[bn] = dict(
                n_mo=int(ok.sum()),
                r=float(np.corrcoef(x[ok], y[ok])[0, 1]),
                bias_C=float(np.mean(x[ok] - y[ok])),
                rmse_C=float(np.sqrt(np.mean((x[ok] - y[ok]) ** 2))),
                std_ratio=float(np.nanstd(xa, ddof=1) / np.nanstd(ya, ddof=1)),
            )
        results["cross_checks"][f"{mod}_ts_vs_tos"] = cc

    # Model specs: (code, label, sst_var, windows)
    model_specs = [
        ("MM", "HadGEM3-GC31-MM (0.25° ocean, persistent weak in u03-r50)", "ts", [
            ("piCtrl",      "piCtrl",  slice(None),      "control"),
            ("g01-y31_100", "g01-hos", slice(360, 1200), "active_greenland_hosing"),
            ("u03-y1_30",   "u03-hos", slice(0, 360),    "active_hosing_spinup"),
            ("u03-y31_100", "u03-hos", slice(360, 1200), "active_hosing_weak"),
            ("u03-y51_100", "u03-hos", slice(600, 1200), "active_hosing_late"),
            ("r50-full",    "u03-r50", slice(0, 1200),   "sustained_weak_unforced"),
            ("r50-y1_50",   "u03-r50", slice(0, 600),    "sustained_weak_early"),
            ("r50-y51_100", "u03-r50", slice(600, 1200), "sustained_weak_late"),
        ]),
        ("LL", "HadGEM3-GC31-LL (1° ocean, recovers in u03-r50)", "tos", [
            ("piCtrl",      "piCtrl",  slice(None),      "control"),
            ("g01-y31_99",  "g01-hos", slice(360, 1188), "active_greenland_hosing"),
            ("u03-y1_30",   "u03-hos", slice(0, 360),    "active_hosing_spinup"),
            ("u03-y31_100", "u03-hos", slice(360, 1200), "active_hosing_weak"),
            ("u03-y51_100", "u03-hos", slice(600, 1200), "active_hosing_late"),
            ("r50-full",    "u03-r50", slice(0, 792),    "recovering_unforced"),
            ("r50-y1_33",   "u03-r50", slice(0, 396),    "recovering_early"),
            ("r50-y34_66",  "u03-r50", slice(396, 792),  "recovering_late"),
        ]),
        ("ECE", "EC-Earth3 (1° ocean, recovers in u03-r50)", "tos", [
            ("piCtrl",      "piCtrl",  slice(None),      "control"),
            ("g01-y1_50",   "g01-hos", slice(0, 600),    "active_greenland_hosing"),
            ("u03-y1_30",   "u03-hos", slice(0, 360),    "active_hosing_spinup"),
            ("u03-y31_100", "u03-hos", slice(360, 1200), "active_hosing_weak"),
            ("u03-y51_100", "u03-hos", slice(600, 1200), "active_hosing_late"),
            ("r50-full",    "u03-r50", slice(0, 1200),   "recovering_unforced"),
            ("r50-y1_50",   "u03-r50", slice(0, 600),    "recovering_early"),
            ("r50-y51_100", "u03-r50", slice(600, 1200), "recovering_late"),
        ]),
    ]

    for mcode, mlabel, sst_var, wins in model_specs:
        sst_ctrl = load_npz(D, f"{mcode}/piCtrl/{sst_var}")
        if sst_ctrl is None:
            ctrl_fn = os.path.join(D, f"{mcode}__piCtrl__{sst_var}.npz")
            raise FileNotFoundError(f"Missing required piControl file for {mcode}: {ctrl_fn}")
        mres = {"label": mlabel, "sst_var": sst_var, "amoc": {}, "windows": {}, "ctrl_null": {}, "mechanisms": {}, "eof_basis": {}}

        # AMOC summary
        for exp in ["piCtrl", "g01-hos", "u03-hos", "u03-r50", "u03-r100"]:
            am = load_npz(D, f"{mcode}/{exp}/msftyz")
            if am is None:
                continue
            a = np.asarray(am["26p5N"], float)
            ny = len(a) // 12
            ann = a[:ny * 12].reshape(ny, 12).mean(axis=1)
            ann35 = np.asarray(am["35N"][:ny * 12], float).reshape(ny, 12).mean(axis=1)
            ann45 = np.asarray(am["45N"][:ny * 12], float).reshape(ny, 12).mean(axis=1)
            d26 = np.asarray(am["depth_26p5N"][:ny * 12], float).reshape(ny, 12).mean(axis=1)
            mres["amoc"][exp] = dict(
                ny=int(ny), t0=float(am["time_yr"][0]), t1=float(am["time_yr"][-1]),
                mean_26p5N=float(np.nanmean(ann)), std_26p5N=float(np.nanstd(ann, ddof=1)),
                first10_26p5N=float(np.nanmean(ann[:10])), last10_26p5N=float(np.nanmean(ann[-10:])),
                last50_26p5N=float(np.nanmean(ann[-50:])) if ny >= 50 else float(np.nanmean(ann)),
                mean_35N=float(np.nanmean(ann35)), mean_45N=float(np.nanmean(ann45)),
                mean_depth_26p5N=float(np.nanmean(d26)),
                annual_26p5N=[round(float(v), 3) for v in ann],
                decadal_26p5N=[round(float(ann[i:i + 10].mean()), 3) for i in range(0, ny, 10)],
            )

        # Control EOF basis & empirical window-length null distributions
        tp_lats = sst_ctrl["tp_lats"]
        tp_lons = sst_ctrl["tp_lons"]
        eq_lons = sst_ctrl["eq_lons"]
        ctrl_tp = get_tp_array(sst_ctrl)
        ctrl_total_ss = float(sst_ctrl["tp_total_ss"]) if "tp_total_ss" in sst_ctrl.files else None
        eof_basis = compute_eof_ec_basis(ctrl_tp, tp_lats, tp_lons, lat_lim=15.0, total_ss=ctrl_total_ss)
        tp_cache = {"piCtrl": ctrl_tp}
        mres["eof_basis"]["var_exp_123"] = eof_basis["var_exp"]
        for bn in ["nino3", "nino34", "nino4", "nino12"]:
            mres["ctrl_null"][bn] = {
                str(w): ctrl_window_spread(sst_ctrl[f"box_{bn}"], w, mode="lin")
                for w in (50, 70, 100) if len(sst_ctrl[f"box_{bn}"]) >= w * 12
            }

        # Control reference anomalies & stds for thresholds
        ctrl_anom_lin = {}
        ctrl_std_lin = {}
        ctrl_clim = {}
        for bn in ["nino12", "nino3", "nino34", "nino4", "ep_w", "ep_c", "ep_e"]:
            aa, cc, sc = anomalies(sst_ctrl[f"box_{bn}"], "lin")
            ctrl_anom_lin[bn] = aa
            ctrl_std_lin[bn] = float(np.nanstd(aa, ddof=1))
            ctrl_clim[bn] = cc

        # Analyze each window
        for wname, exp, sl, role in wins:
            ds = load_npz(D, f"{mcode}/{exp}/{sst_var}")
            if ds is None:
                continue
            tyr = ds["time_yr"][sl]
            ny = len(tyr) // 12
            wres = {"exp": exp, "role": role, "t0": float(tyr[0]), "t1": float(tyr[-1]), "ny": int(ny), "indices": {}, "detrend_sens": {}, "events": {}, "seasonal": {}, "ar1": {}, "psd": {}, "mean_state": {}}

            # Mean state (SST)
            for bn in ["nino12", "nino3", "nino34", "nino4", "ep_w", "ep_c", "ep_e", "eq_pac", "tna", "tsa", "atl3", "spna", "nh", "sh", "glob"]:
                wres["mean_state"][f"sst_{bn}"] = float(np.nanmean(ds[f"box_{bn}"][sl]))
            wres["mean_state"]["sst_grad_we"] = wres["mean_state"]["sst_ep_w"] - wres["mean_state"]["sst_ep_e"]
            wres["mean_state"]["sst_atl_dip"] = wres["mean_state"]["sst_tna"] - wres["mean_state"]["sst_tsa"]
            wres["mean_state"]["sst_nh_sh"] = wres["mean_state"]["sst_nh"] - wres["mean_state"]["sst_sh"]
            if exp in mres["amoc"] and len(mres["amoc"][exp]["annual_26p5N"]) > 0:
                y0_idx = int((sl.start or 0) // 12)
                y1_idx = y0_idx + ny
                wres["mean_state"]["amoc_26p5N"] = float(np.mean(mres["amoc"][exp]["annual_26p5N"][y0_idx:y1_idx]))

            # Equatorial longitudinal std profile & peak longitude
            eq_arr = ds["eq"][sl][:ny * 12]
            eq_a, _ = anomalies_2d(eq_arr[:, None, :], mode="lin")
            eq_std = np.nanstd(eq_a[:, 0, :], axis=0, ddof=1)
            wres["eq_std_profile"] = [round(float(v), 4) for v in eq_std]
            wres["eq_peak_lon"] = float(eq_lons[int(np.nanargmax(eq_std))])

            # EOF / Takahashi E & C projection onto control basis
            if exp not in tp_cache:
                tp_cache[exp] = get_tp_array(ds)
            tp_sub = tp_cache[exp][sl][:ny * 12]
            wres["ec_indices"] = project_ec(tp_sub, eof_basis)

            # Primary indices (lin detrend + bootstrap vs control)
            for bn in ["nino12", "nino3", "nino34", "nino4"]:
                raw_x = np.asarray(ds[f"box_{bn}"][sl][:ny * 12], float)
                a_lin, clim, seas_amp = anomalies(raw_x, "lin")
                # Bootstrapping (skip self-vs-self for piCtrl)
                if wname == "piCtrl":
                    bci = dict(std_state=float(np.nanstd(a_lin, ddof=1)), std_ctrl=ctrl_std_lin[bn], ratio=1.0,
                               ratio_ci95=[1.0, 1.0], delta_std=0.0, delta_std_ci95=[0.0, 0.0],
                               delta_skew=0.0, delta_skew_ci95=[0.0, 0.0],
                               ctrl_null_p05_p95=[1.0, 1.0], ctrl_null_p025_p975=[1.0, 1.0], p_vs_ctrl_null=1.0)
                else:
                    seed_val = 100 + (zlib.crc32(f"{mcode}_{wname}_{bn}".encode()) % 10000)
                    bci = bootstrap_ratio(a_lin, ctrl_anom_lin[bn], block_len=36, nboot=4000, seed=seed_val)
                # Block-length sensitivity (24, 48 mo) for nino3 and nino34
                if bn in ("nino3", "nino34") and wname != "piCtrl":
                    b24 = bootstrap_ratio(a_lin, ctrl_anom_lin[bn], block_len=24, nboot=2000, seed=202)
                    b48 = bootstrap_ratio(a_lin, ctrl_anom_lin[bn], block_len=48, nboot=2000, seed=404)
                    bci["ci95_L24"] = b24["ratio_ci95"]
                    bci["ci95_L48"] = b48["ratio_ci95"]
                djf = djf_mean(a_lin)
                m_stds = [float(np.nanstd(a_lin.reshape(-1, 12)[:, m], ddof=1)) for m in range(12)]
                wres["indices"][bn] = dict(
                    **bci,
                    iqr=float(np.nanpercentile(a_lin, 75) - np.nanpercentile(a_lin, 25)),
                    skew=float(stats.skew(a_lin[np.isfinite(a_lin)], bias=False)),
                    ex_kurt=float(stats.kurtosis(a_lin[np.isfinite(a_lin)], bias=False)),
                    djf_std=float(np.nanstd(djf, ddof=1)),
                    djf_skew=float(stats.skew(djf[np.isfinite(djf)], bias=False)),
                    max_anom=float(np.nanmax(a_lin)),
                    min_anom=float(np.nanmin(a_lin)),
                )
                wres["seasonal"][bn] = dict(
                    clim_12=[round(float(v), 3) for v in clim],
                    seas_amp=float(seas_amp),
                    seas_amp_ratio_ctrl=float(seas_amp / (np.nanmax(ctrl_clim[bn]) - np.nanmin(ctrl_clim[bn]))),
                    monthly_std=[round(v, 3) for v in m_stds],
                    peak_std_month=int(np.argmax(m_stds) + 1),
                    phase_lock_ratio=float(max(m_stds) / max(1e-9, min(m_stds))),
                )
                wres["ar1"][bn] = ar1_decomp(a_lin)
                wres["psd"][bn] = psd_stats(a_lin)

                # Detrending sensitivity
                if bn in ("nino3", "nino34", "nino4"):
                    dsens = {}
                    for dm in ("raw", "lin", "quad", "bp"):
                        ad, _, _ = anomalies(raw_x, dm)
                        ac, _, _ = anomalies(sst_ctrl[f"box_{bn}"], dm)
                        dsens[dm] = dict(std=float(np.nanstd(ad, ddof=1)),
                                         ratio_ctrl=float(np.nanstd(ad, ddof=1) / np.nanstd(ac, ddof=1)))
                    wres["detrend_sens"][bn] = dsens

                # Distinct extreme event rates (per 100 yr)
                if bn in ("nino3", "nino34"):
                    sc_own = float(np.nanstd(a_lin, ddof=1))
                    sc_ctrl = ctrl_std_lin[bn]
                    ev = {}
                    for tag, thr, pos in [
                        ("el_gt_1p5C", 1.5, True), ("el_gt_2p0C", 2.0, True), ("el_gt_2p5C", 2.5, True),
                        ("el_gt_1p5sC", 1.5 * sc_ctrl, True), ("el_gt_2p0sC", 2.0 * sc_ctrl, True),
                        ("el_gt_1p5sO", 1.5 * sc_own, True), ("el_gt_2p0sO", 2.0 * sc_own, True),
                        ("la_lt_m1p5C", 1.5, False), ("la_lt_m2p0C", 2.0, False),
                    ]:
                        ev_list = distinct_events(a_lin, thr, positive=pos, min_sep=9)
                        cnt = len(ev_list)
                        ev[tag] = dict(count=cnt, per_100yr=float(cnt * 100.0 / ny))
                    wres["events"][bn] = ev

            # Mechanisms (winds, PSL/Walker/SOI, ZOS, tauuo, thetao/D20, pr/ITCZ)
            mech = {}
            n3_a, _, _ = anomalies(ds["box_nino3"][sl][:ny * 12], "lin")
            n34_a, _, _ = anomalies(ds["box_nino34"][sl][:ny * 12], "lin")
            n3_ann = annual_mean(n3_a)
            n34_ann = annual_mean(n34_a)

            # PSL: Walker gradient (ep_e - ep_w) and SOI (tahiti - darwin)
            psl = load_npz(D, f"{mcode}/{exp}/psl")
            if psl is not None:
                n_m = min(ny * 12, len(psl["box_ep_e"][sl]))
                pe = np.asarray(psl["box_ep_e"][sl][:n_m], float) / 100.0  # hPa
                pw = np.asarray(psl["box_ep_w"][sl][:n_m], float) / 100.0
                pt = np.asarray(psl["box_tahiti"][sl][:n_m], float) / 100.0
                pd = np.asarray(psl["box_darwin"][sl][:n_m], float) / 100.0
                walk = pe - pw
                soi = pt - pd
                wa, _, _ = anomalies(walk, "lin")
                sa, _, _ = anomalies(soi, "lin")
                mech["psl_walker_hPa_mean"] = float(np.nanmean(walk))
                mech["psl_soi_hPa_mean"] = float(np.nanmean(soi))
                mech["reg_walker_on_nino3"] = ols_with_neff(n3_a, wa)
                mech["reg_soi_on_nino3"] = ols_with_neff(n3_a, sa)

            # sfcWind (10m wind speed, monthly)
            sw = load_npz(D, f"{mcode}/{exp}/sfcWind")
            if sw is not None:
                n_m = min(ny * 12, len(sw["box_ep_w"][sl]))
                for bn in ("ep_w", "ep_c", "ep_e", "nino4", "nino3"):
                    wx = np.asarray(sw[f"box_{bn}"][sl][:n_m], float)
                    mech[f"sfcWind_{bn}_mean"] = float(np.nanmean(wx))
                    if bn in ("ep_w", "ep_c", "nino4"):
                        wa, _, _ = anomalies(wx, "lin")
                        mech[f"reg_sfcWind_{bn}_on_nino3"] = ols_with_neff(n3_a, wa)

            # zos (monthly SSH thermocline proxy)
            zos = load_npz(D, f"{mcode}/{exp}/zos")
            if zos is not None:
                n_m = min(ny * 12, len(zos["box_ep_e"][sl]))
                zw = np.asarray(zos["box_ep_w"][sl][:n_m], float)
                zc = np.asarray(zos["box_ep_c"][sl][:n_m], float)
                ze = np.asarray(zos["box_ep_e"][sl][:n_m], float)
                mech["zos_tilt_we_m_mean"] = float(np.nanmean(zw - ze))
                mech["zos_e_m_mean"] = float(np.nanmean(ze))
                mech["zos_w_m_mean"] = float(np.nanmean(zw))
                zea, _, _ = anomalies(ze, "lin")
                zta, _, _ = anomalies(zw - ze, "lin")
                mech["zos_e_std_m"] = float(np.nanstd(zea, ddof=1))
                mech["reg_zos_e_on_nino3"] = ols_with_neff(n3_a, zea)
                mech["reg_nino3_on_zos_e"] = ols_with_neff(zea, n3_a)
                mech["reg_zos_tilt_on_nino3"] = ols_with_neff(n3_a, zta)

            # tauuo (annual in u03-hos/u03-r50; monthly in LL piCtrl -> average to annual for apples-to-apples!)
            tu = load_npz(D, f"{mcode}/{exp}/tauuo")
            if tu is not None:
                is_monthly = len(tu["time_yr"]) > 150 and np.median(np.diff(tu["time_yr"])) < 0.2
                y0_idx = int((sl.start or 0) // 12)
                for bn in ("ep_w", "ep_c", "ep_e", "nino4", "nino34"):
                    tx = np.asarray(tu[f"box_{bn}"], float)
                    if is_monthly:
                        tx_ann = annual_mean(tx)[y0_idx:y0_idx + ny]
                    else:
                        tx_ann = tx[y0_idx:y0_idx + ny]
                    mech[f"tauuo_{bn}_mean_Pa"] = float(np.nanmean(tx_ann))
                    if bn in ("ep_w", "ep_c", "nino4", "nino34") and len(tx_ann) >= 20:
                        t_lin = tx_ann - np.polyval(np.polyfit(np.arange(len(tx_ann)), tx_ann, 1), np.arange(len(tx_ann)))
                        mech[f"reg_tauuo_{bn}_on_nino3_ann"] = ols_with_neff(n3_ann, t_lin)

            # pr (ITCZ centroid in equatorial Pacific / global zonal mean)
            pr = load_npz(D, f"{mcode}/{exp}/pr")
            if pr is not None:
                n_m = min(ny * 12, len(pr["zm"][sl]))
                p_sub = pr["zm"][sl][:n_m] * 86400.0  # kg/m2/s -> mm/day
                mech["itcz_zm_lat_deg"] = itcz_centroid(p_sub, pr["zm_lats"])
                # Also Pacific TP precipitation mean & reg on Nino3
                if "tp_pr" in pr or "tp" in pr:
                    tp_pr = pr["tp"][sl][:n_m] * 86400.0
                    tp_lats_p, tp_lons_p = pr["tp_lats"], pr["tp_lons"]
                    pm = (tp_lons_p >= 140.0) & (tp_lons_p <= 260.0)
                    pm_lat = (tp_lats_p >= -15.0) & (tp_lats_p <= 15.0)
                    pprof = np.nanmean(tp_pr[:, pm_lat, :][:, :, pm], axis=(0, 2))
                    pl_arr = tp_lats_p[pm_lat]
                else:
                    pprof = np.nanmean(pr["pac_pr_lat"][sl][:n_m] * 86400.0, axis=0)
                    pl_arr = pr["pac_lats"]
                mech["itcz_pac_lat_deg"] = float(np.sum(np.maximum(pprof, 0) * pl_arr) / np.sum(np.maximum(pprof, 0)))
                pe_pr = np.asarray(pr["box_nino3"][sl][:n_m], float) * 86400.0
                mech["pr_nino3_mmday_mean"] = float(np.nanmean(pe_pr))
                pea, _, _ = anomalies(pe_pr, "lin")
                mech["reg_pr_nino3_on_nino3"] = ols_with_neff(n3_a, pea)

            # thetao (D20 thermocline depth in LL u03-hos / u03-r50, annual)
            th = load_npz(D, f"{mcode}/{exp}/thetao")
            if th is not None:
                y0_idx = int((sl.start or 0) // 12)
                d20 = np.asarray(th["d20"][y0_idx:y0_idx + ny], float)
                el = th["eq_lons"]
                wm = (el >= 140.0) & (el <= 170.0)
                cm = (el >= 180.0) & (el <= 220.0)
                em = (el >= 220.0) & (el <= 270.0)
                d20_w = np.nanmean(d20[:, wm], axis=1)
                d20_c = np.nanmean(d20[:, cm], axis=1)
                d20_e = np.nanmean(d20[:, em], axis=1)
                mech["d20_w_m_mean"] = float(np.nanmean(d20_w))
                mech["d20_c_m_mean"] = float(np.nanmean(d20_c))
                mech["d20_e_m_mean"] = float(np.nanmean(d20_e))
                mech["d20_tilt_we_m_mean"] = float(np.nanmean(d20_w - d20_e))
                mech["d20_e_std_m"] = float(np.nanstd(d20_e, ddof=1))
                # Upper stratification: T(0-20m) - T(150-250m) in Nino3 lon band (210-270)
                lev = th["lev"]
                nm = (el >= 210.0) & (el <= 270.0)
                sec = np.asarray(th["sec"][y0_idx:y0_idx + ny], float)
                t_top = np.nanmean(sec[:, lev <= 25.0, :][:, :, nm], axis=(1, 2))
                t_sub = np.nanmean(sec[:, (lev >= 150.0) & (lev <= 250.0), :][:, :, nm], axis=(1, 2))
                mech["strat_nino3_C"] = float(np.nanmean(t_top - t_sub))
                if len(d20_e) == ny:
                    ok = np.isfinite(d20_e)
                    if ok.sum() > 10:
                        de_lin = d20_e - np.polyval(np.polyfit(np.arange(ny)[ok], d20_e[ok], 1), np.arange(ny))
                        mech["reg_d20_e_on_nino3_ann"] = ols_with_neff(n3_ann, de_lin)
                        mech["reg_nino3_on_d20_e_ann"] = ols_with_neff(de_lin, n3_ann)

            wres["mechanisms"] = mech
            mres["windows"][wname] = wres

        results["models"][mcode] = mres

    # Write JSON summary
    json_path = os.path.join(O, "results_summary.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"[SAVED] {json_path} ({os.path.getsize(json_path)/1e3:.1f} KB)")

    # Print crisp console summary
    print("\n================ PC-006751 SUMMARY ================")
    for mcode, mres in results["models"].items():
        print(f"\n--- {mcode}: {mres['label']} ---")
        if mres["amoc"]:
            for exp, am in mres["amoc"].items():
                print(f"  AMOC {exp:8s}: {am['ny']:3d}y mean={am['mean_26p5N']:.2f} Sv (first10={am['first10_26p5N']:.2f}, last10={am['last10_26p5N']:.2f})")
        print(f"  EOF var_exp (ctrl): {np.round(mres['eof_basis']['var_exp_123'], 3)}")
        for bn in ["nino3", "nino34"]:
            cn = mres["ctrl_null"][bn]
            s = " | ".join([f"{w}y:[{v['nonov_minmax'][0]:.3f},{v['nonov_minmax'][1]:.3f}]" for w, v in cn.items()])
            print(f"  piCtrl non-ov null ({bn}): {s}")
        for wn, w in mres["windows"].items():
            n3 = w["indices"]["nino3"]
            n34 = w["indices"]["nino34"]
            s3 = w["seasonal"]["nino3"]
            s34 = w["seasonal"]["nino34"]
            e3 = w["events"]["nino3"]
            ec = w["ec_indices"]
            print(f"  {wn:12s} ({w['ny']:3d}y) | N3 r={n3['ratio']:.3f} [{n3['ratio_ci95'][0]:.2f},{n3['ratio_ci95'][1]:.2f}] p={n3['p_vs_ctrl_null']:.3f} sc={s3['seas_amp']:.2f} | "
                  f"N34 r={n34['ratio']:.3f} [{n34['ratio_ci95'][0]:.2f},{n34['ratio_ci95'][1]:.2f}] p={n34['p_vs_ctrl_null']:.3f} sc={s34['seas_amp']:.2f} | "
                  f"El>2C={e3['el_gt_2p0C']['per_100yr']:.1f}/100y | pk={w['eq_peak_lon']:.0f}E | E/C={ec['E_ratio_C']:.2f}")

    # Generate diagnostic figures
    make_figures(D, O, results)


def make_figures(D, O, results):
    # Fig 1: AMOC trajectories & Niño-3 / Niño-3.4 σ ratio vs piControl null
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.5))
    colors = {"piCtrl": "#333333", "g01-hos": "#2ca02c", "u03-hos": "#d62728", "u03-r50": "#1f77b4", "u03-r100": "#9467bd"}
    for ci, mcode in enumerate(["MM", "LL", "ECE"]):
        ax = axes[0, ci]
        mres = results["models"][mcode]
        if mres["amoc"]:
            for exp, am in mres["amoc"].items():
                if exp == "piCtrl":
                    ax.axhline(am["mean_26p5N"], color=colors[exp], ls="--", lw=1.3, label=f"piCtrl ({am['mean_26p5N']:.1f} Sv)")
                    ax.axhspan(am["mean_26p5N"] - am["std_26p5N"], am["mean_26p5N"] + am["std_26p5N"], color=colors[exp], alpha=0.12)
                else:
                    x0 = 50 if exp == "u03-r50" else (100 if exp == "u03-r100" else 0)
                    yrs = np.arange(len(am["annual_26p5N"])) + x0
                    ax.plot(yrs, am["annual_26p5N"], color=colors.get(exp, "gray"), lw=1.2, alpha=0.85, label=exp)
            ax.set_ylabel("AMOC at 26.5°N (Sv, ρ₀=1025)")
        else:
            # EC-Earth3: plot Subpolar North Atlantic SST as AMOC fingerprint
            for exp in ["piCtrl", "g01-hos", "u03-hos", "u03-r50"]:
                ds = load_npz(D, f"ECE/{exp}/tos")
                if ds is None: continue
                ann = annual_mean(ds["box_spna"])
                if exp == "piCtrl":
                    ax.axhline(np.nanmean(ann), color=colors[exp], ls="--", lw=1.3, label=f"piCtrl ({np.nanmean(ann):.1f}°C)")
                    ax.axhspan(np.nanmean(ann) - np.nanstd(ann), np.nanmean(ann) + np.nanstd(ann), color=colors[exp], alpha=0.12)
                else:
                    x0 = 50 if exp == "u03-r50" else 0
                    ax.plot(np.arange(len(ann)) + x0, ann, color=colors[exp], lw=1.2, label=exp)
            ax.set_ylabel("SPNA SST 45–65°N (proxy, °C)")
        ax.set_title(f"{mcode}: {'AMOC' if mres['amoc'] else 'SPNA SST (AMOC proxy)'}")
        ax.set_xlabel("Model year from hosing onset")
        ax.legend(fontsize=8, loc="best")
        ax.grid(alpha=0.25)

        # Row 2: Nino-3 and Nino-3.4 ratio vs piCtrl 5-95% null band
        ax2 = axes[1, ci]
        show_wins = [w for w in mres["windows"].keys() if w != "piCtrl" and "y1_30" not in w]
        xs = np.arange(len(show_wins))
        # plot 50-yr & 100-yr sliding null band for Nino-3
        n50 = mres["ctrl_null"]["nino3"].get("50", {})
        n100 = mres["ctrl_null"]["nino3"].get("100", {})
        if n50:
            ax2.axhspan(n50["sliding_p05_p95"][0], n50["sliding_p05_p95"][1], color="#bbbbbb", alpha=0.28, label="piCtrl 50y 5–95%")
        if n100:
            ax2.axhspan(n100["sliding_p05_p95"][0], n100["sliding_p05_p95"][1], color="#666666", alpha=0.20, label="piCtrl 100y 5–95%")
        ax2.axhline(1.0, color="k", ls="--", lw=1.0)
        for dx, bn, col, mk in [(-0.14, "nino3", "#d62728", "o"), (0.14, "nino34", "#1f77b4", "s")]:
            rs = [mres["windows"][w]["indices"][bn]["ratio"] for w in show_wins]
            lo = [r - mres["windows"][w]["indices"][bn]["ratio_ci95"][0] for r, w in zip(rs, show_wins)]
            hi = [mres["windows"][w]["indices"][bn]["ratio_ci95"][1] - r for r, w in zip(rs, show_wins)]
            ax2.errorbar(xs + dx, rs, yerr=[lo, hi], fmt=mk, color=col, capsize=3, ms=5.5, lw=1.3, label=bn)
        ax2.set_xticks(xs)
        ax2.set_xticklabels(show_wins, rotation=32, ha="right", fontsize=8)
        ax2.set_ylabel("σ_state / σ_piCtrl (95% MBB CI)")
        ax2.set_title(f"{mcode}: ENSO amplitude ratio (own clim, lin detrend)")
        ax2.set_ylim(0.65, 1.45)
        ax2.legend(fontsize=7.5, loc="upper left")
        ax2.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(O, "fig1_amoc_enso_ratios.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Equatorial Pacific SST seasonal cycle, longitudinal std profile, and spatial mean-state shifts
    fig, axes = plt.subplots(2, 3, figsize=(15, 8))
    months = np.arange(1, 13)
    for ci, mcode in enumerate(["MM", "LL", "ECE"]):
        mres = results["models"][mcode]
        ax = axes[0, ci]
        for wn, col, ls in [("piCtrl", "#222222", "-"), ("u03-y51_100", "#d62728", "-"), ("r50-full", "#1f77b4", "--"), ("r50-y51_100", "#1f77b4", ":")]:
            if wn not in mres["windows"]:
                continue
            sc = mres["windows"][wn]["seasonal"]["nino34"]
            c = np.array(sc["clim_12"])
            c = c - c.mean()
            ax.plot(months, c, color=col, ls=ls, lw=1.8, label=f"{wn} (amp={sc['seas_amp']:.2f}°C)")
        ax.set_title(f"{mcode}: Niño-3.4 seasonal cycle (anom from mean)")
        ax.set_xticks(months)
        ax.set_xlabel("Month")
        ax.set_ylabel("SST (°C)")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.25)

        ax2 = axes[1, ci]
        eq_lons = load_npz(D, f"{mcode}/piCtrl/{mres['sst_var']}")["eq_lons"]
        for wn, col, ls in [("piCtrl", "#222222", "-"), ("u03-y51_100", "#d62728", "-"), ("r50-full", "#1f77b4", "--"), ("r50-y51_100", "#1f77b4", ":")]:
            if wn not in mres["windows"]:
                continue
            ax2.plot(eq_lons, mres["windows"][wn]["eq_std_profile"], color=col, ls=ls, lw=1.8, label=wn)
        ax2.set_title(f"{mcode}: Equatorial Pacific (5°S–5°N) SST σ(lon)")
        ax2.set_xlabel("Longitude (°E)")
        ax2.set_ylabel("Monthly anomaly σ (°C)")
        ax2.legend(fontsize=8)
        ax2.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(O, "fig2_seasonal_and_zonal_std.png"), dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()

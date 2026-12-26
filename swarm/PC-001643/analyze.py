#!/usr/bin/env python3
"""
Analysis & statistical fitting utilities for PC-001643:
- Integrated autocorrelation time (Sokal window) & block-bootstrap CIs
- Power-law fitting A_m = c * |x - x_c|^beta with shared x_c and window sensitivity
- Local effective exponent d ln A / d ln |x - x_c|
- Active fraction scaling f_2 ~ delta^theta vs conditional amplitude A_on ~ delta^gamma
- Temporal PDF exponent S(mu) and off-phase waiting-time statistics
- Velocity-gradient noise spectrum slope rho estimation
"""
import sys, json, glob, os
import numpy as np
import pandas as pd
from scipy.optimize import least_squares, curve_fit


def autocorr_time(x, max_lag_frac=0.25):
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n < 20:
        return 1.0
    mu = np.mean(x)
    v = np.var(x)
    if v <= 0:
        return 1.0
    y = x - mu
    # FFT autocorrelation
    nfft = 1 << int(np.ceil(np.log2(2 * n)))
    fy = np.fft.rfft(y, nfft)
    ac = np.fft.irfft(fy * np.conj(fy), nfft)[:n] / (v * np.arange(n, 0, -1))
    # Sokal automatic windowing (c=5)
    max_lag = max(5, int(max_lag_frac * n))
    tau = 0.5
    for m in range(1, max_lag):
        if ac[m] <= 0:
            break
        tau += ac[m]
        if m >= 5.0 * tau:
            break
    return max(1.0, 2.0 * tau)


def block_stats(x, n_boot=500, seed=0):
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n == 0:
        return np.nan, np.nan, 1.0, 0.0
    m = float(np.mean(x))
    if np.std(x) == 0:
        return m, 0.0, 1.0, 0.0
    tau = autocorr_time(x)
    blk = max(1, int(np.ceil(2.0 * tau)))
    nb = n // blk
    if nb < 4:
        blk = max(1, n // 4)
        nb = n // blk
    bmeans = np.array([np.mean(x[i * blk:(i + 1) * blk]) for i in range(nb)])
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, nb, size=(n_boot, nb))
    bstar = bmeans[idx].mean(axis=1)
    se = float(np.std(bstar, ddof=1))
    # Half-split drift (relative difference between first half and second half)
    h = n // 2
    drift = abs(np.mean(x[h:]) - np.mean(x[:h])) / max(abs(m), 1e-30)
    return m, se, float(tau), float(drift)


def fit_power_law_joint(x, y1, e1, y2, e2, sign=1.0, xc_init=None, xc_fixed=None,
                        mask=None, n_boot=300, seed=0):
    """Fit y1 = c1 * (sign*(x-xc))^b1 and y2 = c2 * (sign*(x-xc))^b2 jointly."""
    x = np.asarray(x, float)
    y1, e1 = np.asarray(y1, float), np.asarray(e1, float)
    y2, e2 = np.asarray(y2, float), np.asarray(e2, float)
    if mask is None:
        mask = (y2 > 0) & np.isfinite(y1) & np.isfinite(y2)
    xm, y1m, e1m, y2m, e2m = x[mask], y1[mask], e1[mask], y2[mask], e2[mask]
    # Relative error floor to prevent tiny points from dominating
    r1 = np.maximum(e1m / np.maximum(y1m, 1e-30), 0.02)
    r2 = np.maximum(e2m / np.maximum(y2m, 1e-30), 0.02)
    if len(xm) < 4:
        return None
    if xc_fixed is not None:
        d = sign * (xm - xc_fixed)
        ok = d > 0
        if np.sum(ok) < 3:
            return None
        d, y1o, r1o, y2o, r2o = d[ok], y1m[ok], r1[ok], y2m[ok], r2[ok]
        def wlin(lx, ly, lr):
            w = 1.0 / (lr ** 2)
            X = np.vstack([np.ones_like(lx), lx]).T
            XtWX = (X.T * w) @ X
            coef = np.linalg.solve(XtWX, (X.T * w) @ ly)
            cov = np.linalg.inv(XtWX)
            res = (ly - X @ coef) / lr
            chi2 = float(np.sum(res ** 2))
            return coef, cov, chi2
        c1, v1, ch1 = wlin(np.log(d), np.log(y1o), r1o)
        c2, v2, ch2 = wlin(np.log(d), np.log(y2o), r2o)
        dof = max(1, 2 * len(d) - 4)
        return dict(xc=float(xc_fixed), b1=float(c1[1]), b1_se=float(np.sqrt(v1[1, 1])),
                    b2=float(c2[1]), b2_se=float(np.sqrt(v2[1, 1])),
                    c1=float(np.exp(c1[0])), c2=float(np.exp(c2[0])),
                    chi2_red=float((ch1 + ch2) / dof), npts=int(len(d)))
    else:
        if xc_init is None:
            xc_init = (np.min(xm) - 0.05 * (np.max(xm) - np.min(xm))) if sign > 0 else (np.max(xm) + 0.05 * (np.max(xm) - np.min(xm)))
        # Bounds for xc so all points remain strictly positive
        if sign > 0:
            xc_lo, xc_hi = np.min(xm) - 2.0 * (np.max(xm) - np.min(xm)), np.min(xm) - 1e-6 * max(1.0, abs(np.min(xm)))
        else:
            xc_lo, xc_hi = np.max(xm) + 1e-6 * max(1.0, abs(np.max(xm))), np.max(xm) + 2.0 * (np.max(xm) - np.min(xm))
        xc_init = np.clip(xc_init, xc_lo + 1e-4, xc_hi - 1e-4)

        def res_fn(p):
            xc, lc1, b1, lc2, b2 = p
            d = sign * (xm - xc)
            if np.any(d <= 0):
                return np.full(2 * len(xm), 1e6)
            ld = np.log(d)
            return np.concatenate([(np.log(y1m) - (lc1 + b1 * ld)) / r1,
                                   (np.log(y2m) - (lc2 + b2 * ld)) / r2])
        p0 = [xc_init, np.log(np.median(y1m)), 1.5, np.log(np.median(y2m)), 2.0]
        sol = least_squares(res_fn, p0, bounds=([xc_lo, -50, 0.1, -50, 0.1], [xc_hi, 50, 8.0, 50, 8.0]),
                            max_nfev=2000)
        dof = max(1, 2 * len(xm) - 5)
        chi2_red = float(np.sum(sol.fun ** 2) / dof)
        # Parametric Monte Carlo resampling for uncertainties (respecting error bars!)
        rng = np.random.default_rng(seed)
        ps = []
        for _ in range(n_boot):
            y1b = y1m * np.exp(rng.normal(0, r1))
            y2b = y2m * np.exp(rng.normal(0, r2))
            def rb(p):
                xc, lc1, b1, lc2, b2 = p
                d = sign * (xm - xc)
                if np.any(d <= 0):
                    return np.full(2 * len(xm), 1e6)
                ld = np.log(d)
                return np.concatenate([(np.log(y1b) - (lc1 + b1 * ld)) / r1,
                                       (np.log(y2b) - (lc2 + b2 * ld)) / r2])
            sb = least_squares(rb, sol.x, bounds=([xc_lo, -50, 0.1, -50, 0.1], [xc_hi, 50, 8.0, 50, 8.0]),
                               max_nfev=800)
            ps.append(sb.x)
        ps = np.array(ps)
        return dict(xc=float(sol.x[0]), xc_se=float(np.std(ps[:, 0], ddof=1)),
                    b1=float(sol.x[2]), b1_se=float(np.std(ps[:, 2], ddof=1)),
                    b2=float(sol.x[4]), b2_se=float(np.std(ps[:, 4], ddof=1)),
                    c1=float(np.exp(sol.x[1])), c2=float(np.exp(sol.x[3])),
                    chi2_red=chi2_red, npts=int(len(xm)))


def fit_single_power_law(x, y, e, sign=1.0, xc_fixed=None, mask=None):
    x, y, e = np.asarray(x, float), np.asarray(y, float), np.asarray(e, float)
    if mask is None:
        mask = (y > 0) & np.isfinite(y)
    d = sign * (x[mask] - xc_fixed)
    ok = d > 0
    d, yo, eo = d[ok], y[mask][ok], e[mask][ok]
    if len(d) < 3:
        return None
    lr = np.maximum(eo / np.maximum(yo, 1e-30), 0.02)
    w = 1.0 / (lr ** 2)
    lx = np.log(d)
    ly = np.log(yo)
    X = np.vstack([np.ones_like(lx), lx]).T
    XtWX = (X.T * w) @ X
    coef = np.linalg.solve(XtWX, (X.T * w) @ ly)
    cov = np.linalg.inv(XtWX)
    return float(coef[1]), float(np.sqrt(cov[1, 1])), float(np.exp(coef[0]))


def pdf_tail_exponent(E, q_lo=1e-4, q_hi=0.1):
    """Estimate S in P(E) ~ E^S over [q_lo * max, q_hi * mean] using log-spaced bins."""
    E = np.asarray(E, float)
    E = E[E > 0]
    if len(E) < 200:
        return np.nan, np.nan
    lo = max(np.min(E), np.mean(E) * q_lo)
    hi = np.mean(E) * q_hi
    if hi <= 3 * lo:
        return np.nan, np.nan
    bins = np.geomspace(lo, hi, 18)
    hist, edges = np.histogram(E, bins=bins, density=True)
    centers = np.sqrt(edges[:-1] * edges[1:])
    ok = hist >= 3 / (len(E) * np.diff(edges))
    if np.sum(ok) < 5:
        return np.nan, np.nan
    c, cov = np.polyfit(np.log(centers[ok]), np.log(hist[ok]), 1, cov=True)
    return float(c[0]), float(np.sqrt(cov[0, 0]))


def off_phase_times(t, E, thresh_frac=0.05):
    t, E = np.asarray(t, float), np.asarray(E, float)
    th = thresh_frac * np.mean(E)
    off = E < th
    durs = []
    start = None
    for i, flag in enumerate(off):
        if flag and start is None:
            start = t[i]
        elif not flag and start is not None:
            durs.append(t[i] - start)
            start = None
    return np.array(durs)


if __name__ == "__main__":
    print("analyze.py loaded successfully.")

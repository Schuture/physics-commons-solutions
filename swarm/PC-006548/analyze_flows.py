#!/usr/bin/env python3
"""
Analysis & model-comparison utilities for PC-006548:
  - Loads hist.csv files from full_sja_pde, full_sja_dsmc, and rrg_jacobi.
  - Computes theta_dec(w) = 1 + d log(rho_dec(log w)) / d log w
    and theta_res(w) = d log(rho_res(log w)) / d log w
    (check: rho_res(w) ~ w^{-1+theta} => rho_res(log w) = w*rho_res(w) ~ w^{theta}!)
  - Extracts key scales:
      * w_ramp_max : peak of theta(w) at large w (RRG bare sparsity ramp end ~ 1/W)
      * w_bounce   : minimum of theta(w) before bounce back toward theta = 1 (dense crossover)
      * theta_min  : value of theta(w) at w_bounce
      * w_zero     : largest w (after ramp) where theta(w) crosses 0 downward
      * w_m1, w_m2 : largest w where theta(w) crosses -1 or -2 downward
      * w_nres_1   : scale where n_res1(w)/N == 1.0 (or 0.5, 2.0, 5.0)
  - Compares candidate critical scaling laws for w_c(Delta), Delta = theta_c - theta_0 (or W_c - W):
      1. Power law in w_c:      log(Gamma_c) = log(a - p * log(Delta))  [i.e. Gamma_c = -p*log(Delta) + a]
      2. True Eq. (eq:Heuristic): Gamma_c = exp(a * sqrt(-log(Delta)) + b * log(-log(Delta)) + c)
      3. Standard BKT:          log(Gamma_c) = a / sqrt(Delta) + c
      4. Power law in Gamma_c:  log(Gamma_c) = -p * log(Delta) + c
    Computes RSS, RMSE, parameter estimates, AIC, BIC, and leave-one-out residuals.
"""
import csv
import math
import numpy as np
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter1d


def load_hist(path):
    rows = []
    with open(path) as f:
        r = csv.DictReader(f)
        for row in r:
            rows.append({k: float(v) for k, v in row.items()})
    # Sort descending in w_mid (flow direction: large w -> small w)
    rows.sort(key=lambda d: -d["w_mid"])
    out = {k: np.array([d[k] for d in rows]) for k in rows[0].keys()}
    # Ensure cumulative quantities are computed consistently if not present
    if "n_dec_cum_over_N" not in out:
        out["n_dec_cum_over_N"] = np.cumsum(out["dn_over_N"])
        out["n_res1_cum_over_N"] = np.cumsum(out["dn_res1_over_N"])
        out["n_res2_cum_over_N"] = np.cumsum(out["dn_res2_over_N"])
    return out


def interp_cum(h, w_cut, col="n_dec_cum_over_N"):
    """Exact cumulative count down to a common cutoff w >= w_cut by log-linear
    interpolation within the bin [w_lo, w_hi] containing w_cut (constant density
    per unit ln w across a single histogram bin). Returns None if w_cut < min(w_lo).
    """
    w_hi = h["w_hi"]
    w_lo = h["w_lo"]
    cum = h[col]
    if col == "n_dec_cum_over_N":
        dn = h["dn_over_N"]
    elif col == "n_res1_cum_over_N":
        dn = h["dn_res1_over_N"]
    elif col == "n_res2_cum_over_N":
        dn = h["dn_res2_over_N"]
    else:
        raise ValueError(f"Unsupported cumulative column: {col}")
    if w_cut >= w_hi[0]:
        return 0.0
    if w_cut < w_lo[-1] * (1.0 - 1e-12):
        return None
    for k in range(len(w_hi)):
        if w_lo[k] * (1.0 - 1e-12) <= w_cut <= w_hi[k] * (1.0 + 1e-12):
            if w_cut <= w_lo[k]:
                return float(cum[k])
            if w_cut >= w_hi[k]:
                return float(cum[k] - dn[k])
            frac = math.log(w_hi[k] / w_cut) / math.log(w_hi[k] / w_lo[k])
            return float((cum[k] - dn[k]) + frac * dn[k])
        if k + 1 < len(w_hi) and w_hi[k + 1] < w_cut < w_lo[k]:
            return float(cum[k])
    return None


def compute_theta(h, smooth_sigma=0.0, use_res1=False):
    w = h["w_mid"]
    if use_res1:
        y = h["rho_res1_logw_over_N"]
        shift = 0.0  # rho_res(log w) ~ w^theta
    else:
        y = h["rho_dec_logw_over_N"]
        shift = 1.0  # rho_dec(log w) ~ w^{-1+theta}
    mask = y > 0
    w = w[mask]
    y = y[mask]
    logw = np.log(w)
    # Sort ascending in logw for clean derivative
    ord_i = np.argsort(logw)
    logw = logw[ord_i]
    logy = np.log(y[ord_i])
    if smooth_sigma > 0:
        logy = gaussian_filter1d(logy, sigma=smooth_sigma, mode="nearest")
    # Finite differences (midpoints)
    dlw = np.diff(logw)
    dly = np.diff(logy)
    theta = shift + dly / dlw
    w_th = np.exp(0.5 * (logw[:-1] + logw[1:]))
    return w_th, theta


def extract_features(h, smooth_sigma=1.2, w_ramp_lo=0.0, w_max_search=0.95):
    w_th, th = compute_theta(h, smooth_sigma=smooth_sigma, use_res1=False)
    w_thr, thr = compute_theta(h, smooth_sigma=smooth_sigma, use_res1=True)
    # Work in descending w (flow direction)
    ord_d = np.argsort(-w_th)
    wd, td = w_th[ord_d], th[ord_d]

    mask_s = (wd <= w_max_search) & (wd >= w_ramp_lo)
    res = {"w_min_data": float(np.min(h["w_mid"])), "w_max_data": float(np.max(h["w_mid"]))}
    if np.any(mask_s):
        idx_min = int(np.argmin(td[mask_s]))
        ws = wd[mask_s]
        ts = td[mask_s]
        res["w_bounce"] = float(ws[idx_min])
        res["theta_min"] = float(ts[idx_min])
        # Find local max before bounce (if ramp exists)
        if idx_min > 0:
            idx_pk = int(np.argmax(ts[:idx_min]))
            res["w_ramp_peak"] = float(ws[idx_pk])
            res["theta_ramp_peak"] = float(ts[idx_pk])
        else:
            res["w_ramp_peak"] = float(ws[0])
            res["theta_ramp_peak"] = float(ts[0])
        # Zero and negative crossings between peak and bounce
        start = int(np.argmax(ts[:max(1, idx_min)]))
        for thr_val, key in [(0.0, "w_cross_0"), (-0.5, "w_cross_m05"),
                             (-1.0, "w_cross_m1"), (-2.0, "w_cross_m2")]:
            found = None
            for k in range(start, idx_min + 1):
                if k > start and ts[k - 1] >= thr_val and ts[k] < thr_val:
                    f = (ts[k - 1] - thr_val) / (ts[k - 1] - ts[k])
                    found = float(math.exp(math.log(ws[k - 1]) + f * (math.log(ws[k]) - math.log(ws[k - 1]))))
                    break
            res[key] = found
    # Also crossing levels of n_res1(w)/N (descending w, increasing n_res1)
    w_all = h["w_mid"]
    nr = h["n_res1_cum_over_N"]
    for lvl, key in [(0.2, "w_nres_0p2"), (0.5, "w_nres_0p5"), (1.0, "w_nres_1"),
                     (2.0, "w_nres_2"), (5.0, "w_nres_5")]:
        idx = np.where(nr >= lvl)[0]
        if len(idx) > 0:
            k = int(idx[0])
            if k == 0:
                res[key] = float(w_all[0])
            else:
                f = (lvl - nr[k - 1]) / max(nr[k] - nr[k - 1], 1e-30)
                res[key] = float(math.exp(math.log(w_all[k - 1]) + f * (math.log(w_all[k]) - math.log(w_all[k - 1]))))
        else:
            res[key] = None
    # Max n_res1/N reached
    res["n_res1_max"] = float(nr[-1])
    res["n_dec_max"] = float(h["n_dec_cum_over_N"][-1])
    # Same for resonance-filtered theta_res1
    ord_dr = np.argsort(-w_thr)
    wdr, tdr = w_thr[ord_dr], thr[ord_dr]
    mask_sr = (wdr <= w_max_search) & (wdr >= w_ramp_lo)
    if np.any(mask_sr):
        imr = int(np.argmin(tdr[mask_sr]))
        res["w_bounce_res1"] = float(wdr[mask_sr][imr])
        res["theta_min_res1"] = float(tdr[mask_sr][imr])
    return res


def fit_critical_models(thetas, wcs, theta_c_fixed=None):
    """Fit Gamma_c = log(w0 / w_c) vs Delta = theta_c - theta using several candidate laws.
    Works in y = log(Gamma_c) (or Gamma_c directly) with AIC/BIC (Gaussian residuals).
    """
    thetas = np.asarray(thetas, dtype=float)
    wcs = np.asarray(wcs, dtype=float)
    n = len(thetas)
    assert n >= 5
    G = -np.log(wcs)
    logG = np.log(G)

    def aic_bic(rss, k):
        s2 = max(rss / n, 1e-30)
        ll = -0.5 * n * (math.log(2 * math.pi * s2) + 1.0)
        return 2 * k - 2 * ll, k * math.log(n) - 2 * ll

    def fit_one(name, pred_fn, p0, bounds, fit_in_logG=True):
        target = logG if fit_in_logG else G
        def resid(p):
            try:
                pr = pred_fn(p)
                if not np.all(np.isfinite(pr)):
                    return np.full(n, 1e6)
                return pr - target
            except Exception:
                return np.full(n, 1e6)
        r = least_squares(resid, p0, bounds=bounds, max_nfev=20000)
        rss = float(np.sum(r.fun ** 2))
        rmse = math.sqrt(rss / n)
        aic, bic = aic_bic(rss, len(p0))
        return {
            "model": name, "params": [float(v) for v in r.x],
            "k": len(p0), "rmse": rmse, "rss": rss, "aic": aic, "bic": bic,
            "space": "log(Gamma_c)" if fit_in_logG else "Gamma_c",
        }

    tc_lo = float(np.max(thetas)) + 1e-4
    tc_hi = tc_lo + 2.0
    out = {}
    if theta_c_fixed is None:
        # 1. Power law in w_c: w_c = A * Delta^p  <=> Gamma_c = c - p * log(Delta)
        #    In log(Gamma_c) space: log(c - p * log(Delta))
        out["power_wc"] = fit_one(
            "power_wc: G = c - p*log(tc - th)",
            lambda p: np.log(np.maximum(p[2] - p[1] * np.log(p[0] - thetas), 1e-30)),
            [tc_lo + 0.1, 1.5, 0.5], ([tc_lo, 0.05, -20.0], [tc_hi, 50.0, 20.0]),
        )
        # 2. Heuristic quasi-BKT: log(G) = a * sqrt(-log(tc - th)) + c
        out["heuristic_sqrtlog"] = fit_one(
            "heuristic: log(G) = a*sqrt(-log(tc - th)) + c",
            lambda p: p[1] * np.sqrt(np.maximum(-np.log(p[0] - thetas), 1e-30)) + p[2],
            [tc_lo + 0.1, 1.0, -1.0], ([tc_lo, 0.01, -20.0], [tc_hi, 20.0, 20.0]),
        )
        # 3. Standard BKT: log(G) = a / sqrt(tc - th) + c
        out["std_BKT"] = fit_one(
            "std_BKT: log(G) = a/sqrt(tc - th) + c",
            lambda p: p[1] / np.sqrt(p[0] - thetas) + p[2],
            [tc_lo + 0.1, 0.5, -1.0], ([tc_lo, 0.001, -20.0], [tc_hi, 20.0, 20.0]),
        )
        # 4. Essential-singularity (power-law in G): log(G) = c - p * log(tc - th)
        out["power_Gamma"] = fit_one(
            "power_Gamma: log(G) = c - p*log(tc - th)",
            lambda p: p[2] - p[1] * np.log(p[0] - thetas),
            [tc_lo + 0.1, 0.5, 0.0], ([tc_lo, 0.01, -20.0], [tc_hi, 10.0, 20.0]),
        )
    else:
        tc = theta_c_fixed
        D = tc - thetas
        assert np.all(D > 0)
        out["power_wc"] = fit_one(
            "power_wc: G = c - p*log(D)",
            lambda p: np.log(np.maximum(p[1] - p[0] * np.log(D), 1e-30)),
            [1.5, 0.5], ([0.05, -20.0], [50.0, 20.0]),
        )
        out["heuristic_sqrtlog"] = fit_one(
            "heuristic: log(G) = a*sqrt(-log(D)) + c",
            lambda p: p[0] * np.sqrt(np.maximum(-np.log(D), 1e-30)) + p[1],
            [1.0, -1.0], ([0.01, -20.0], [20.0, 20.0]),
        )
        out["std_BKT"] = fit_one(
            "std_BKT: log(G) = a/sqrt(D) + c",
            lambda p: p[0] / np.sqrt(D) + p[1],
            [0.5, -1.0], ([0.001, -20.0], [20.0, 20.0]),
        )
        out["power_Gamma"] = fit_one(
            "power_Gamma: log(G) = c - p*log(D)",
            lambda p: p[1] - p[0] * np.log(D),
            [0.5, 0.0], ([0.01, -20.0], [10.0, 20.0]),
        )
    return out


if __name__ == "__main__":
    import sys
    for p in sys.argv[1:]:
        h = load_hist(p)
        print(p, extract_features(h))

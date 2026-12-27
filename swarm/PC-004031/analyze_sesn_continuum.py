#!/usr/bin/env python3
"""
PC-004031: Discrete physical classes vs continuous envelope-stripping sequence
across stripped-envelope supernovae (IIb, Ib, Ic, Ic-bl).

Reproducible statistical, phase-matched, error-deconvolved, censored, and
radiative-transfer forward-modeling analysis across five public SESN catalogs:
  - Rodriguez, Maoz & Nakar (2023, ApJ 955, 71; VizieR J/ApJ/955/71): N=191 SESNe
  - Liu et al. (2016, ApJ 827, 90; VizieR J/ApJ/827/90): 52 SESNe, 584/555 spectra
  - Modjaz et al. (2016, ApJ 832, 108; VizieR J/ApJ/832/108): 40 Ic/Ic-bl, 390 spectra
  - Taddia et al. (2018, A&A 609, A136; Table 8): 33 CSP-I SESNe (Arnett+Hydro+56Ni mix)
  - Barbarino et al. (2021, A&A 651, A81; Tables 5-6): 42 iPTF SNe Ic
  - Taddia et al. (2015, A&A 574, A60; VizieR J/A+A/574/A60): 21 SDSS-II SESNe

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 analyze_sesn_continuum.py --boot 2000 --seed 42 --out results_summary.json
"""
import argparse
import json
import os
import re
import time
import warnings
import numpy as np
import pandas as pd
from scipy import stats, optimize, special
import diptest
try:
    from numba import njit
except ImportError:
    def njit(*a, **kw):
        return lambda f: f

warnings.filterwarnings("ignore", category=RuntimeWarning)


# =============================================================================
# 1. Core Statistical Primitives (Error-Deconvolved, Censored, Unimodality)
# =============================================================================

def kde_nmodes(x, h, ngrid=256):
    """Exact fast Gaussian KDE mode count using linear binning + FFT (Silverman 1982)."""
    xmin, xmax = float(x.min()), float(x.max())
    pad = 3.5 * h
    lo, hi = xmin - pad, xmax + pad
    dx = (hi - lo) / (ngrid - 1)
    # Linear binning onto grid (order-2 accuracy, exact for h >> dx)
    pos = (x - lo) / dx
    idx = np.floor(pos).astype(int)
    frac = pos - idx
    counts = np.zeros(ngrid, dtype=float)
    np.add.at(counts, np.clip(idx, 0, ngrid - 1), 1.0 - frac)
    np.add.at(counts, np.clip(idx + 1, 0, ngrid - 1), frac)
    # Exact Gaussian kernel in Fourier space (zero-padded to avoid wrap-around)
    nfft = 2 * ngrid
    freqs = np.fft.rfftfreq(nfft, d=dx)
    kern_f = np.exp(-2.0 * (np.pi * h * freqs) ** 2)
    dens = np.fft.irfft(np.fft.rfft(counts, n=nfft) * kern_f, n=nfft)[:ngrid]
    peaks = np.where((dens[1:-1] > dens[:-2]) & (dens[1:-1] > dens[2:]))[0] + 1
    return int(len(peaks))


def critical_bandwidth(x, k=1, tol=1e-4, ngrid=256):
    sd = np.std(x, ddof=1)
    lo = 0.01 * sd
    hi = 2.0 * sd
    while kde_nmodes(x, hi, ngrid=ngrid) > k:
        hi *= 1.5
    for _ in range(36):
        mid = 0.5 * (lo + hi)
        if kde_nmodes(x, mid, ngrid=ngrid) <= k:
            hi = mid
        else:
            lo = mid
        if (hi - lo) / hi < tol:
            break
    return float(hi)


def silverman_hy_test(x, B=1000, seed=42, lam_hy=1.13, ngrid=256):
    """
    Silverman (1981) critical bandwidth test and Hall & York (2001) calibrated
    test for H0: number of modes == 1 vs H1: modes >= 2.
    In Hall & York (2001, Statistica Sinica 11, 515), raw Silverman is conservative;
    rescaling the test threshold to lam_hy * h1 (lam_hy ~ 1.13 for alpha=0.05)
    calibrates the Type I error rate.
    """
    x = np.asarray(x, dtype=float)
    n = len(x)
    sd_x = np.std(x, ddof=1)
    h1 = critical_bandwidth(x, k=1, ngrid=ngrid)
    rng = np.random.default_rng(seed)
    scale = np.sqrt(1.0 + (h1 / sd_x) ** 2)
    cnt_raw = 0
    cnt_hy = 0
    for _ in range(B):
        idx = rng.integers(0, n, size=n)
        xb = (x[idx] + h1 * rng.standard_normal(n)) / scale
        if kde_nmodes(xb, h1, ngrid=ngrid) > 1:
            cnt_raw += 1
        if kde_nmodes(xb, lam_hy * h1, ngrid=ngrid) > 1:
            cnt_hy += 1
    return {
        "h1": float(h1),
        "p_silverman": float((cnt_raw + 1) / (B + 1)),
        "p_hall_york": float((cnt_hy + 1) / (B + 1)),
    }


def gmm1d_ed_fit(x, e=None, k=2, n_init=10, max_iter=200, tol=1e-7, seed=42, min_var_frac=0.01):
    """
    1D Extreme Deconvolution (heteroscedastic measurement-error-convolved GMM):
      x_i ~ sum_{j=1}^k w_j N(mu_j, v_j + e_i^2)
    Solved via EM updates (Bovy, Hogg & Roweis 2011).
    """
    x = np.asarray(x, dtype=float)
    n = len(x)
    if e is None:
        e2 = np.zeros(n)
    else:
        e2 = np.asarray(e, dtype=float) ** 2
    var_x = float(np.var(x))
    min_var = max(1e-7, min_var_frac * var_x)

    if k == 1:
        if e is None or np.all(e2 == 0.0):
            mu = float(np.mean(x))
            v = max(var_x, min_var)
            ll = float(-0.5 * n * (np.log(2.0 * np.pi * v) + var_x / v))
            return ll, np.array([1.0]), np.array([mu]), np.array([v])
        mu = float(np.mean(x))
        v = max(var_x - float(np.mean(e2)), min_var)
        for _ in range(40):
            vt = v + e2
            b_i = (v * x + e2 * mu) / vt
            B_i = (v * e2) / vt
            mu_new = float(np.mean(b_i))
            v_new = max(float(np.mean((b_i - mu_new) ** 2 + B_i)), min_var)
            if abs(v_new - v) < 1e-8 and abs(mu_new - mu) < 1e-8:
                mu, v = mu_new, v_new
                break
            mu, v = mu_new, v_new
        vt = v + e2
        ll = float(-0.5 * np.sum(np.log(2.0 * np.pi * vt) + (x - mu) ** 2 / vt))
        return ll, np.array([1.0]), np.array([mu]), np.array([v])

    rng = np.random.default_rng(seed)
    best = (-np.inf, None, None, None)
    qs = np.linspace(0.20, 0.80, k)
    for it_init in range(n_init):
        if it_init == 0:
            mus = np.quantile(x, qs).astype(float)
        elif it_init == 1:
            mus = np.quantile(x, np.linspace(0.10, 0.90, k)).astype(float)
        else:
            mus = rng.choice(x, size=k, replace=False).astype(float)
        vs = np.full(k, max(0.3 * var_x, min_var))
        ws = np.full(k, 1.0 / k)
        prev_ll = -np.inf
        for _ in range(max_iter):
            vt = vs[None, :] + e2[:, None]  # (n, k)
            log_p = np.log(ws + 1e-300)[None, :] - 0.5 * (np.log(2.0 * np.pi * vt) + (x[:, None] - mus[None, :]) ** 2 / vt)
            m = np.max(log_p, axis=1, keepdims=True)
            lse = m + np.log(np.sum(np.exp(log_p - m), axis=1, keepdims=True))
            ll = float(np.sum(lse))
            r = np.exp(log_p - lse)  # responsibilities (n, k)
            nk = np.sum(r, axis=0)
            if np.any(nk < 1.5):
                break
            # Conditional posterior mean & variance of latent y_i given x_i, component j:
            # b_ij = (v_j * x_i + e_i^2 * mu_j) / (v_j + e_i^2)
            # B_ij = (v_j * e_i^2) / (v_j + e_i^2)
            b_ij = (vs[None, :] * x[:, None] + e2[:, None] * mus[None, :]) / vt
            B_ij = (vs[None, :] * e2[:, None]) / vt
            ws = nk / n
            mus = np.sum(r * b_ij, axis=0) / nk
            vs = np.maximum(np.sum(r * ((b_ij - mus[None, :]) ** 2 + B_ij), axis=0) / nk, min_var)
            if abs(ll - prev_ll) < tol:
                break
            prev_ll = ll
        if ll > best[0]:
            order = np.argsort(mus)
            best = (ll, ws[order].copy(), mus[order].copy(), vs[order].copy())
    return best


def check_bimodality_gmm(ws, mus, vs):
    """Exact mode count and trough depth of a 2-component Gaussian mixture density."""
    s0, s1 = np.sqrt(vs[0]), np.sqrt(vs[-1])
    grid = np.linspace(mus[0] - 0.5 * s0, mus[-1] + 0.5 * s1, 500)
    dens = np.zeros_like(grid)
    for w, mu, v in zip(ws, mus, vs):
        dens += w / np.sqrt(2.0 * np.pi * v) * np.exp(-0.5 * (grid - mu) ** 2 / v)
    peaks = np.where((dens[1:-1] > dens[:-2]) & (dens[1:-1] > dens[2:]))[0] + 1
    if len(peaks) >= 2:
        trough = float(np.min(dens[peaks[0]:peaks[-1] + 1]))
        depth = float(1.0 - trough / min(dens[peaks[0]], dens[peaks[-1]]))
        return True, int(len(peaks)), depth
    return False, int(len(peaks)), 0.0


def fit_skewnorm_ed(x, e=None, fast_init=None):
    """
    Error-convolved Skew-Normal fit via exact analytical convolution identity:
    If Y ~ SN(xi, omega, alpha) and eps ~ N(0, e_i^2), then X = Y + eps is ALSO
    exactly Skew-Normal (Azzalini 2013, Prop. 2.4).
    """
    x = np.asarray(x, dtype=float)
    if e is None:
        e2 = np.zeros(len(x))
    else:
        e2 = np.asarray(e, dtype=float) ** 2
    sd_x = max(float(np.std(x)), 1e-4)

    log_const = np.log(2.0) - 0.5 * np.log(2.0 * np.pi)

    def nll(p):
        alpha, xi, lomega = p
        omega = np.exp(lomega)
        if abs(alpha) > 25.0 or omega < 1e-4 or omega > 30.0 * sd_x + 1.0:
            return 1e12
        delta = alpha / np.sqrt(1.0 + alpha * alpha)
        omega_i = np.sqrt(omega * omega + e2)
        delta_i = delta * omega / omega_i
        alpha_i = delta_i / np.sqrt(np.maximum(1.0 - delta_i * delta_i, 1e-12))
        z = (x - xi) / omega_i
        lp = log_const - np.log(omega_i) - 0.5 * z * z + special.log_ndtr(alpha_i * z)
        if not np.all(np.isfinite(lp)):
            return 1e12
        return -float(np.sum(lp))

    best = (1e12, None)
    if fast_init is not None:
        res = optimize.minimize(
            nll, fast_init, method="L-BFGS-B",
            bounds=[(-20.0, 20.0), (float(x.min()) - 2.0 * sd_x, float(x.max()) + 2.0 * sd_x), (np.log(1e-3), np.log(20.0 * sd_x + 1.0))],
            options={"maxiter": 80},
        )
        alpha, xi, lomega = res.x
        return -float(res.fun), (float(alpha), float(xi), float(np.exp(lomega)))
    a0, loc0, sc0 = stats.skewnorm.fit(x)
    a0 = float(np.clip(a0, -10.0, 10.0))
    inits = [[a0, loc0, np.log(max(sc0, 1e-3))], [0.0, float(np.mean(x)), np.log(sd_x)],
             [2.5, float(np.quantile(x, 0.25)), np.log(sd_x)], [-2.5, float(np.quantile(x, 0.75)), np.log(sd_x)]]
    for init in inits:
        res = optimize.minimize(nll, init, method="Nelder-Mead", options={"maxiter": 1500})
        if res.fun < best[0]:
            best = (res.fun, res.x)
    alpha, xi, lomega = best[1]
    return -float(best[0]), (float(alpha), float(xi), float(np.exp(lomega)))


@njit(cache=True)
def _gmm1d_ed_boot_numba(X, e2, n_init, max_iter, min_var_frac):
    """Exact 1D Extreme Deconvolution K=1 vs K=2 EM compiled via Numba (~0.1s for B=2000!)."""
    B, n = X.shape
    lrts = np.zeros(B)
    log2pi = np.log(2.0 * np.pi)
    has_err = np.any(e2 > 0.0)
    mean_e2 = np.mean(e2)
    q_a = np.array([0.25, 0.15, 0.35])
    q_b = np.array([0.75, 0.85, 0.65])
    for b in range(B):
        xb = X[b]
        # Mean and variance
        mu_x = 0.0
        for i in range(n):
            mu_x += xb[i]
        mu_x /= n
        vx = 0.0
        for i in range(n):
            d = xb[i] - mu_x
            vx += d * d
        vx /= n
        min_v = max(1e-7, min_var_frac * vx)
        # K=1
        if not has_err:
            v1 = max(vx, min_v)
            ll1 = -0.5 * n * (log2pi + np.log(v1) + vx / v1)
        else:
            m1 = mu_x
            v1 = max(vx - mean_e2, min_v)
            for _ in range(30):
                sm = 0.0
                for i in range(n):
                    vt = v1 + e2[i]
                    sm += (v1 * xb[i] + e2[i] * m1) / vt
                m1_new = sm / n
                sv = 0.0
                for i in range(n):
                    vt = v1 + e2[i]
                    bi = (v1 * xb[i] + e2[i] * m1) / vt
                    Bi = (v1 * e2[i]) / vt
                    dd = bi - m1_new
                    sv += dd * dd + Bi
                v1_new = max(sv / n, min_v)
                if abs(v1_new - v1) < 1e-8 and abs(m1_new - m1) < 1e-8:
                    m1, v1 = m1_new, v1_new
                    break
                m1, v1 = m1_new, v1_new
            ll1 = 0.0
            for i in range(n):
                vt = v1 + e2[i]
                dd = xb[i] - m1
                ll1 += -0.5 * (log2pi + np.log(vt) + dd * dd / vt)
        # Sorted copy for quantile starts
        xs = np.sort(xb)
        best_ll2 = ll1
        for it0 in range(n_init):
            i0 = int(q_a[it0 % 3] * (n - 1))
            i1 = int(q_b[it0 % 3] * (n - 1))
            mu0, mu1 = xs[i0], xs[i1]
            v0, v1c = max(0.3 * vx, min_v), max(0.3 * vx, min_v)
            w0, w1 = 0.5, 0.5
            prev_ll = -1e30
            for _ in range(max_iter):
                n0 = 0.0; n1 = 0.0
                sb0 = 0.0; sb1 = 0.0
                sb0_2 = 0.0; sb1_2 = 0.0
                ll = 0.0
                lw0 = np.log(w0 + 1e-300)
                lw1 = np.log(w1 + 1e-300)
                if not has_err:
                    lv0 = log2pi + np.log(v0)
                    lv1 = log2pi + np.log(v1c)
                    inv_v0 = 1.0 / v0
                    inv_v1 = 1.0 / v1c
                    for i in range(n):
                        xi = xb[i]
                        d0 = xi - mu0; d1 = xi - mu1
                        lp0 = lw0 - 0.5 * (lv0 + d0 * d0 * inv_v0)
                        lp1 = lw1 - 0.5 * (lv1 + d1 * d1 * inv_v1)
                        mx = lp0 if lp0 > lp1 else lp1
                        lse = mx + np.log(np.exp(lp0 - mx) + np.exp(lp1 - mx))
                        ll += lse
                        r0 = np.exp(lp0 - lse); r1 = 1.0 - r0
                        n0 += r0; n1 += r1
                        sb0 += r0 * xi; sb1 += r1 * xi
                        x2 = xi * xi
                        sb0_2 += r0 * x2; sb1_2 += r1 * x2
                else:
                    for i in range(n):
                        xi = xb[i]; e2i = e2[i]
                        vt0 = v0 + e2i; vt1 = v1c + e2i
                        d0 = xi - mu0; d1 = xi - mu1
                        lp0 = lw0 - 0.5 * (log2pi + np.log(vt0) + d0 * d0 / vt0)
                        lp1 = lw1 - 0.5 * (log2pi + np.log(vt1) + d1 * d1 / vt1)
                        mx = lp0 if lp0 > lp1 else lp1
                        lse = mx + np.log(np.exp(lp0 - mx) + np.exp(lp1 - mx))
                        ll += lse
                        r0 = np.exp(lp0 - lse); r1 = 1.0 - r0
                        n0 += r0; n1 += r1
                        b0 = (v0 * xi + e2i * mu0) / vt0; B0 = (v0 * e2i) / vt0
                        b1 = (v1c * xi + e2i * mu1) / vt1; B1 = (v1c * e2i) / vt1
                        sb0 += r0 * b0; sb1 += r1 * b1
                        sb0_2 += r0 * (b0 * b0 + B0); sb1_2 += r1 * (b1 * b1 + B1)
                if n0 < 1.5 or n1 < 1.5:
                    break
                mu0_n = sb0 / n0; mu1_n = sb1 / n1
                w0 = n0 / n; w1 = n1 / n
                v0 = max(sb0_2 / n0 - mu0_n * mu0_n, min_v)
                v1c = max(sb1_2 / n1 - mu1_n * mu1_n, min_v)
                mu0 = mu0_n; mu1 = mu1_n
                if abs(ll - prev_ll) < 1e-5:
                    break
                prev_ll = ll
            if prev_ll > best_ll2:
                best_ll2 = prev_ll
        val = 2.0 * (best_ll2 - ll1)
        lrts[b] = val if val > 0.0 else 0.0
    return lrts


def gmm1d_ed_boot_lrt_batch(mu0, v0, e_vec, B, seed=42, n_init=2, max_iter=50, min_var_frac=0.01):
    """Numba-accelerated parametric bootstrap of 1D Extreme Deconvolution K=2 vs K=1 LRT."""
    rng = np.random.default_rng(seed)
    n = len(e_vec)
    e2 = np.ascontiguousarray(e_vec ** 2, dtype=np.float64)
    sd_tot = np.sqrt(v0 + e2)
    X = np.ascontiguousarray(rng.normal(mu0, sd_tot[None, :], size=(B, n)), dtype=np.float64)
    return _gmm1d_ed_boot_numba(X, e2, n_init, max_iter, min_var_frac)


def full_1d_modality_suite(x, e=None, B=1000, seed=42, run_sn_boot=True):
    """
    Complete 1D modality test suite with measurement-error deconvolution:
      - Hartigan's Dip Test
      - Silverman & Hall-York (2001) critical-bandwidth tests
      - Error-deconvolved GMM K=1 vs K=2 (and K=3) LRT, dBIC, parametric bootstrap p-value
      - Error-deconvolved Skew-Normal vs GMM K=2 LRT & parametric bootstrap p-value
      - Exact bimodality check on the error-deconvolved K=2 latent density
    """
    x = np.asarray(x, dtype=float)
    if e is not None:
        e = np.asarray(e, dtype=float)
        m = np.isfinite(x) & np.isfinite(e)
        x, e = x[m], e[m]
    else:
        m = np.isfinite(x)
        x = x[m]
    n = len(x)
    dip_stat, p_dip = diptest.diptest(x)
    silv = silverman_hy_test(x, B=B, seed=seed)

    ll1, _, m1, v1 = gmm1d_ed_fit(x, e, k=1, seed=seed)
    ll2, w2, m2, v2 = gmm1d_ed_fit(x, e, k=2, n_init=12, seed=seed)
    ll3, w3, m3, v3 = gmm1d_ed_fit(x, e, k=3, n_init=12, seed=seed)
    lrt21 = max(0.0, 2.0 * (ll2 - ll1))
    lrt32 = max(0.0, 2.0 * (ll3 - ll2))
    dbic21 = lrt21 - 3.0 * np.log(n)
    dbic32 = lrt32 - 3.0 * np.log(n)
    ashman_D = float(np.sqrt(2.0) * abs(m2[1] - m2[0]) / np.sqrt(v2[0] + v2[1]))
    is_bim, n_modes, trough_depth = check_bimodality_gmm(w2, m2, v2)

    ll_sn, sn_params = fit_skewnorm_ed(x, e)
    lrt_g2_sn = float(2.0 * (ll2 - ll_sn))
    dbic_g2_sn = lrt_g2_sn - 2.0 * np.log(n)

    # Fast batch-vectorized parametric bootstrap under H0 = error-convolved Normal (K=1)
    e_vec = np.zeros(n) if e is None else e
    null_lrt_n = gmm1d_ed_boot_lrt_batch(m1[0], v1[0], e_vec, B=B, seed=seed + 101)
    p_lrt_n = float((np.sum(null_lrt_n >= lrt21) + 1) / (B + 1))

    # Parametric bootstrap under H0 = error-convolved Skew-Normal (unimodal skewed!)
    rng = np.random.default_rng(seed + 202)
    p_lrt_sn = None
    if run_sn_boot and lrt_g2_sn > 2.0:
        B_sn = min(B, 300)
        a_sn, xi_sn, om_sn = sn_params
        finit = [a_sn, xi_sn, float(np.log(om_sn))]
        Y_sn = stats.skewnorm.rvs(a_sn, loc=xi_sn, scale=om_sn, size=(B_sn, n), random_state=rng)
        X_sn = np.ascontiguousarray(Y_sn + rng.normal(0.0, e_vec[None, :], size=(B_sn, n)), dtype=np.float64)
        e2_sn = np.ascontiguousarray(e_vec ** 2, dtype=np.float64)
        # Fast Numba K=2 vs K=1 LRT on X_sn -> recover ll2 from ll1 + 0.5*lrt
        lrts_sn = _gmm1d_ed_boot_numba(X_sn, e2_sn, 2, 50, 0.01)
        null_lrt_sn = np.empty(B_sn)
        for b in range(B_sn):
            xb = X_sn[b]
            b_ll1, _, _, _ = gmm1d_ed_fit(xb, e, k=1)
            b_ll2 = b_ll1 + 0.5 * lrts_sn[b]
            b_llsn, _ = fit_skewnorm_ed(xb, e, fast_init=finit)
            null_lrt_sn[b] = 2.0 * (b_ll2 - b_llsn)
        p_lrt_sn = float((np.sum(null_lrt_sn >= lrt_g2_sn) + 1) / (B_sn + 1))
    elif run_sn_boot:
        p_lrt_sn = 1.0

    return {
        "N": int(n),
        "dip": float(dip_stat),
        "p_dip": float(p_dip),
        "h1": silv["h1"],
        "p_silverman": silv["p_silverman"],
        "p_hall_york": silv["p_hall_york"],
        "mu1": float(m1[0]),
        "sd1_deconv": float(np.sqrt(v1[0])),
        "LRT_2v1": float(lrt21),
        "p_LRT_2v1": p_lrt_n,
        "dBIC_2v1": float(dbic21),
        "LRT_3v2": float(lrt32),
        "dBIC_3v2": float(dbic32),
        "LRT_G2vSN": float(lrt_g2_sn),
        "p_LRT_G2vSN": p_lrt_sn,
        "dBIC_G2vSN": float(dbic_g2_sn),
        "Ashman_D": ashman_D,
        "bimodal_latent": bool(is_bim),
        "trough_depth": float(trough_depth),
        "gmm2_means": [float(m2[0]), float(m2[1])],
        "gmm2_sds": [float(np.sqrt(v2[0])), float(np.sqrt(v2[1]))],
        "gmm2_weights": [float(w2[0]), float(w2[1])],
    }


def censored_gmm_1d(df, val_col, lim_col, err_col=None, log10=True, B=500, seed=42):
    """
    Error-deconvolved censored 1D likelihood for Rodriguez+2023 (handling exact '=',
    upper limits '<', and lower limits '>') with parametric bootstrap LRT.
    """
    sub = df[df[val_col].notna()].copy()
    y = np.log10(sub[val_col].values.astype(float)) if log10 else sub[val_col].values.astype(float)
    lim = sub[lim_col].fillna("=").values if (lim_col and lim_col in sub.columns) else np.full(len(sub), "=")
    if err_col and err_col in sub.columns:
        er = sub[err_col].values.astype(float)
        e = er / (sub[val_col].values.astype(float) * np.log(10.0)) if log10 else er
        pos = np.isfinite(e) & (e > 0)
        e = np.where(pos, e, float(np.nanmedian(e[pos])) if np.any(pos) else 0.05)
    else:
        e = np.full(len(sub), 0.04 if log10 else 0.0)
    m_eq, m_lt, m_gt = (lim == "="), (lim == "<"), (lim == ">")

    c_pdf = -0.5 * np.log(2.0 * np.pi)
    inv_sqrt2pi = 1.0 / np.sqrt(2.0 * np.pi)

    def fit_1_2(y_in, e_in, meq, mlt, mgt):
        e2_in = e_in * e_in
        y_eq, e2_eq = y_in[meq], e2_in[meq]
        y_lt, e2_lt = y_in[mlt], e2_in[mlt]
        y_gt, e2_gt = y_in[mgt], e2_in[mgt]
        has_eq, has_lt, has_gt = len(y_eq) > 0, len(y_lt) > 0, len(y_gt) > 0

        def nll1(p):
            mu, ls = p
            s = np.exp(ls)
            if not (0.01 < s < 3.0):
                return 1e12
            s2 = s * s
            ll = 0.0
            if has_eq:
                sd = np.sqrt(s2 + e2_eq)
                z = (y_eq - mu) / sd
                ll += float(np.sum(c_pdf - np.log(sd) - 0.5 * z * z))
            if has_lt:
                sd = np.sqrt(s2 + e2_lt)
                ll += float(np.sum(special.log_ndtr((y_lt - mu) / sd)))
            if has_gt:
                sd = np.sqrt(s2 + e2_gt)
                ll += float(np.sum(special.log_ndtr((mu - y_gt) / sd)))
            return -ll

        def nll2(p):
            lw, m1, m2, ls1, ls2 = p
            w = 1.0 / (1.0 + np.exp(-lw))
            s1, s2 = np.exp(ls1), np.exp(ls2)
            if not (0.04 < w < 0.96 and 0.02 < s1 < 2.0 and 0.02 < s2 < 2.0):
                return 1e12
            v1, v2 = s1 * s1, s2 * s2
            ll = 0.0
            if has_eq:
                sd1, sd2 = np.sqrt(v1 + e2_eq), np.sqrt(v2 + e2_eq)
                z1, z2 = (y_eq - m1) / sd1, (y_eq - m2) / sd2
                d = w * (inv_sqrt2pi / sd1) * np.exp(-0.5 * z1 * z1) + (1.0 - w) * (inv_sqrt2pi / sd2) * np.exp(-0.5 * z2 * z2)
                ll += float(np.sum(np.log(np.maximum(d, 1e-300))))
            if has_lt:
                sd1, sd2 = np.sqrt(v1 + e2_lt), np.sqrt(v2 + e2_lt)
                d = w * special.ndtr((y_lt - m1) / sd1) + (1.0 - w) * special.ndtr((y_lt - m2) / sd2)
                ll += float(np.sum(np.log(np.maximum(d, 1e-300))))
            if has_gt:
                sd1, sd2 = np.sqrt(v1 + e2_gt), np.sqrt(v2 + e2_gt)
                d = w * special.ndtr((m1 - y_gt) / sd1) + (1.0 - w) * special.ndtr((m2 - y_gt) / sd2)
                ll += float(np.sum(np.log(np.maximum(d, 1e-300))))
            return -ll

        mu0 = float(np.median(y_in[meq]))
        sd0 = max(float(np.std(y_in[meq])), 0.05)
        r1 = optimize.minimize(nll1, [mu0, np.log(sd0)], method="L-BFGS-B", bounds=[(mu0 - 2.0, mu0 + 2.0), (np.log(0.02), np.log(2.0))])
        q25, q75 = np.quantile(y_in[meq], [0.25, 0.75])
        best2 = (1e12, None)
        bnds2 = [(-3.0, 3.0), (y_in.min() - 0.5, y_in.max() + 0.5), (y_in.min() - 0.5, y_in.max() + 0.5),
                 (np.log(0.025), np.log(1.5)), (np.log(0.025), np.log(1.5))]
        for init in [
            [0.0, q25, q75, np.log(0.6 * sd0), np.log(0.6 * sd0)],
            [1.0, q25, q75 + 0.15, np.log(0.5 * sd0), np.log(0.6 * sd0)],
        ]:
            rr = optimize.minimize(nll2, init, method="L-BFGS-B", bounds=bnds2)
            if rr.fun < best2[0]:
                best2 = (rr.fun, rr.x)
        return -float(r1.fun), r1.x, -float(best2[0]), best2[1]

    ll1, p1, ll2, p2 = fit_1_2(y, e, m_eq, m_lt, m_gt)
    lrt = max(0.0, 2.0 * (ll2 - ll1))
    dbic = lrt - 3.0 * np.log(len(y))
    lw, mu1, mu2, ls1, ls2 = p2
    w = 1.0 / (1.0 + np.exp(-lw))
    s1, s2 = float(np.exp(ls1)), float(np.exp(ls2))
    if mu1 > mu2:
        mu1, mu2, s1, s2, w = mu2, mu1, s2, s1, 1.0 - w
    D = float(np.sqrt(2.0) * abs(mu2 - mu1) / np.sqrt(s1 * s1 + s2 * s2))

    # Parametric bootstrap preserving censoring mechanism
    rng = np.random.default_rng(seed)
    mu_h0, sd_h0 = float(p1[0]), float(np.exp(p1[1]))
    null_lrt = np.empty(B)
    for b in range(B):
        yb = rng.normal(mu_h0, np.sqrt(sd_h0 ** 2 + e ** 2))
        # Preserve censoring pattern: for '<' rows draw censoring threshold >= yb, for '>' rows <= yb
        # Conservative approach: keep same censoring masks & observed thresholds on censored rows,
        # or resample censored status by comparing yb against empirical limit quantiles:
        y_sim = yb.copy()
        if np.any(m_lt):
            # True value < C -> draw C = yb + |offset| matching empirical margin
            y_sim[m_lt] = yb[m_lt] + np.abs(rng.normal(0.0, 0.10, size=m_lt.sum()))
        if np.any(m_gt):
            y_sim[m_gt] = yb[m_gt] - np.abs(rng.normal(0.0, 0.10, size=m_gt.sum()))
        bll1, _, bll2, _ = fit_1_2(y_sim, e, m_eq, m_lt, m_gt)
        null_lrt[b] = max(0.0, 2.0 * (bll2 - bll1))
    p_boot = float((np.sum(null_lrt >= lrt) + 1) / (B + 1))

    return {
        "N": int(len(y)),
        "N_exact": int(m_eq.sum()),
        "N_upper": int(m_lt.sum()),
        "N_lower": int(m_gt.sum()),
        "mu1": float(mu_h0),
        "sd1": float(sd_h0),
        "LRT_2v1": float(lrt),
        "p_LRT_2v1": p_boot,
        "dBIC_2v1": float(dbic),
        "Ashman_D": D,
        "gmm2_means": [float(mu1), float(mu2)],
        "gmm2_sds": [s1, s2],
        "gmm2_weights": [float(w), float(1.0 - w)],
    }


# =============================================================================
# 2. Phase-Matching Engine (Bracketed Linear, Nearest, and GP Interpolation)
# =============================================================================

def phase_match_series(df, id_col, type_col, phase_col, val_col, err_col, t0=0.0, half_win=7.0, method="linear"):
    """
    Estimate spectral observable at matched fiducial phase t0 (days from V_max).
    Methods:
      - 'linear': bracketed linear interpolation (bracket <= max(12, 1.5*half_win)) else nearest within half_win
      - 'nearest': strictly nearest spectrum within |Phase - t0| <= half_win
      - 'gp': 1D Gaussian Process (RBF kernel lengthscale=12d) conditioned on all SN epochs,
              accepted if at least one observation lies within |Phase - t0| <= max(half_win, 10)
    """
    rows = []
    max_gap = max(12.0, 1.7 * half_win)
    for sn, g in df.groupby(id_col):
        g = g[g[val_col].notna() & g[phase_col].notna()].sort_values(phase_col)
        if len(g) == 0:
            continue
        t_raw = g[phase_col].values.astype(float)
        y_raw = np.abs(g[val_col].values.astype(float))
        if err_col and err_col in g.columns:
            e_raw = g[err_col].values.astype(float)
            pos = np.isfinite(e_raw) & (e_raw > 0)
            med_e = float(np.nanmedian(e_raw[pos])) if np.any(pos) else 0.05 * float(np.median(y_raw))
            e_raw = np.where(pos, e_raw, med_e)
        else:
            e_raw = 0.05 * y_raw
        # Collapse duplicate phases by inverse-variance mean
        ut = np.unique(t_raw)
        t, y, e = [], [], []
        for u in ut:
            m = t_raw == u
            w = 1.0 / (e_raw[m] ** 2)
            t.append(u)
            y.append(float(np.sum(w * y_raw[m]) / np.sum(w)))
            e.append(float(1.0 / np.sqrt(np.sum(w))))
        t, y, e = np.array(t), np.array(y), np.array(e)
        stype = g[type_col].iloc[0]

        if method == "nearest":
            idx = int(np.argmin(np.abs(t - t0)))
            if abs(t[idx] - t0) <= half_win:
                rows.append((sn, stype, y[idx], e[idx], "nearest", float(abs(t[idx] - t0))))
            continue

        if method == "gp":
            # Require data reasonably close to t0
            dt_min = float(np.min(np.abs(t - t0)))
            bracketed = np.any(t <= t0) and np.any(t >= t0) and (
                (t0 - t[t <= t0][-1] <= max_gap) and (t[t >= t0][0] - t0 <= max_gap)
            )
            if not (bracketed or dt_min <= half_win):
                continue
            if len(t) == 1:
                rows.append((sn, stype, y[0], e[0], "single", dt_min))
                continue
            # GP with linear mean (OLS if >=2 pts inside [-15,+30]) + RBF kernel
            m_y = float(np.mean(y))
            sig_f = max(float(np.std(y)), 0.15 * m_y, 1.0)
            ell = 14.0
            K = (sig_f ** 2) * np.exp(-0.5 * ((t[:, None] - t[None, :]) / ell) ** 2) + np.diag(e ** 2 + (0.02 * m_y) ** 2)
            k_star = (sig_f ** 2) * np.exp(-0.5 * ((t - t0) / ell) ** 2)
            try:
                alpha = np.linalg.solve(K, y - m_y)
                v_gp = np.linalg.solve(K, k_star)
                val = float(m_y + np.dot(k_star, alpha))
                var_pred = max(float(sig_f ** 2 - np.dot(k_star, v_gp)), float(np.min(e) ** 2))
                if val > 0:
                    rows.append((sn, stype, val, float(np.sqrt(var_pred)), "gp", dt_min))
            except np.linalg.LinAlgError:
                pass
            continue

        # Default: 'linear'
        if np.any(t <= t0) and np.any(t >= t0):
            i0 = int(np.where(t <= t0)[0][-1])
            i1 = int(np.where(t >= t0)[0][0])
            if (t0 - t[i0] <= max_gap) and (t[i1] - t0 <= max_gap):
                if i0 == i1:
                    val, err, mtag = y[i0], e[i0], "exact"
                else:
                    f = (t0 - t[i0]) / (t[i1] - t[i0])
                    val = float((1.0 - f) * y[i0] + f * y[i1])
                    err = float(np.sqrt(((1.0 - f) * e[i0]) ** 2 + (f * e[i1]) ** 2))
                    mtag = "interp"
                rows.append((sn, stype, val, err, mtag, float(min(abs(t[i0] - t0), abs(t[i1] - t0)))))
                continue
        idx = int(np.argmin(np.abs(t - t0)))
        if abs(t[idx] - t0) <= half_win:
            rows.append((sn, stype, y[idx], e[idx], "nearest", float(abs(t[idx] - t0))))
    return pd.DataFrame(rows, columns=["SN", "Type", "val", "err", "method", "dt_min"])


# =============================================================================
# 3. Radiative-Transfer Forward Models (Ib-Ic Sobolev & IIb-Ib Si II Floor)
# =============================================================================

def fit_normalized_censored_bimodal(w_det, e_det, n_ic, w_lim=15.0):
    """
    Exact normalized left-censored 2-component likelihood:
      P(W < w_lim) = f_Ic + (1 - f_Ic) * Phi((w_lim - mu_Ib) / sqrt(sig_Ib^2 + e_med^2))
      p(W_i | det) * P(det) = (1 - f_Ic) * N(W_i | mu_Ib, sig_Ib^2 + e_i^2)
    Integrates to 1 over (-inf, +inf) exactly, eliminating sub-normalization bias.
    """
    w_det = np.asarray(w_det, dtype=float)
    e_det = np.asarray(e_det, dtype=float)
    n_det = len(w_det)
    n_tot = n_det + n_ic
    e2_det = e_det * e_det
    med_e2 = float(np.median(e_det)) ** 2
    c_pdf = -0.5 * np.log(2.0 * np.pi)

    def nll_bim(params):
        logit_f, mu_ib, lsig_ib = params
        f_ic = 1.0 / (1.0 + np.exp(-np.clip(logit_f, -20.0, 20.0)))
        sig_ib = np.exp(lsig_ib)
        v_ib = sig_ib * sig_ib
        p_tail = float(special.ndtr((w_lim - mu_ib) / np.sqrt(v_ib + med_e2)))
        p_cens = f_ic + (1.0 - f_ic) * p_tail
        if p_cens <= 1e-15 or (1.0 - f_ic) <= 1e-15:
            return 1e12
        vt = v_ib + e2_det
        ll_det = float(np.sum(c_pdf - 0.5 * np.log(vt) - 0.5 * (w_det - mu_ib) ** 2 / vt))
        ll = n_ic * np.log(p_cens) + n_det * np.log(1.0 - f_ic) + ll_det
        return -ll

    f0 = np.clip(n_ic / max(n_tot, 1), 0.02, 0.98)
    mu0 = float(np.clip(np.mean(w_det), 20.0, 160.0))
    sd0 = float(np.clip(np.std(w_det), 4.0, 50.0))
    bnds = [(-12.0, 12.0), (15.0, 180.0), (np.log(2.0), np.log(80.0))]
    best = (1e12, None)
    for init in [
        [float(np.log(f0 / (1.0 - f0))), mu0, float(np.log(sd0))],
        [float(np.log(max(f0 * 0.8, 0.01) / (1.0 - max(f0 * 0.8, 0.01)))), mu0 * 0.95, float(np.log(sd0 * 1.2))],
    ]:
        res = optimize.minimize(nll_bim, init, method="L-BFGS-B", bounds=bnds, options={"maxiter": 200})
        if res.fun < best[0]:
            best = (res.fun, res.x)
    lf, mu_ib, ls_ib = best[1]
    return -float(best[0]), float(1.0 / (1.0 + np.exp(-lf))), float(mu_ib), float(np.exp(ls_ib))


def run_ib_ic_sobolev_test(w_ib, e_ib, n_ic, w_lim=15.0, gamma=1.0, sig_cap=1.0,
                           n_trans_inject=0, n_grid=700, seed=42):
    """
    Censored multiplicative-scatter Sobolev curve-of-growth test for Ib <-> Ic (He I 5876):
      Latent u = log10(M_He / M_thresh) ~ N(mu, sig^2)  [unimodal continuum H0]
      W_true(u) = W_sat * (1 - exp(-10^(gamma * u)))
      Observed W_obs ~ N(W_true(u), (f_rel * W_true(u))^2 + e_i^2)
      SNe Ic are left-censored at W_obs < w_lim.
    Optional adversarial test: inject n_trans_inject hypothetical omitted Ib/c
    transitional SNe uniformly across [w_lim, min(w_ib)].
    """
    w_ib = np.asarray(w_ib, dtype=float)
    e_ib = np.asarray(e_ib, dtype=float)
    if n_trans_inject > 0:
        # Place deterministic quantiles uniformly in the empty desert [w_lim+2, min(w_ib)-2]
        w_min_orig = float(w_ib.min())
        w_inj = np.linspace(w_lim + 2.0, w_min_orig - 2.0, n_trans_inject)
        e_inj = np.full(n_trans_inject, float(np.median(e_ib)))
        w_det = np.concatenate([w_ib, w_inj])
        e_det = np.concatenate([e_ib, e_inj])
    else:
        w_det, e_det = w_ib, e_ib

    n_det = len(w_det)
    n_tot = n_det + n_ic
    u_grid = np.linspace(-8.0, 6.0, n_grid)
    du = u_grid[1] - u_grid[0]
    med_e = float(np.median(e_det))

    def nll_cont(params):
        mu, lsig, W_sat, lfrel = params
        sig = np.exp(lsig)
        frel = np.exp(lfrel)
        if not (25.0 < W_sat < 200.0 and 0.08 <= sig <= sig_cap and 0.02 < frel < 0.60 and -6.0 < mu < 4.0):
            return 1e12
        pu = stats.norm.pdf(u_grid, mu, sig) * du
        s_pu = np.sum(pu)
        if s_pu <= 0:
            return 1e12
        pu /= s_pu
        W_g = W_sat * (1.0 - np.exp(-10.0 ** (gamma * u_grid)))
        sig_c = np.sqrt((frel * W_g) ** 2 + med_e ** 2)
        p_cens = float(np.clip(np.sum(pu * stats.norm.cdf((w_lim - W_g) / sig_c)), 1e-12, 1.0 - 1e-12))
        sig_i = np.sqrt((frel * W_g[None, :]) ** 2 + e_det[:, None] ** 2)
        dens_i = np.clip(np.sum(pu[None, :] * stats.norm.pdf(w_det[:, None], W_g[None, :], sig_i), axis=1), 1e-300, None)
        return -(n_ic * np.log(p_cens) + float(np.sum(np.log(dens_i))))

    best = (1e12, None)
    w0_init = float(np.clip(np.median(w_det) * 1.05, 35.0, 150.0))
    for mu0 in [-0.5, 0.0, 0.5]:
        for s0 in [min(0.6, 0.85 * sig_cap), 0.98 * sig_cap]:
            res = optimize.minimize(
                nll_cont, [mu0, np.log(s0), w0_init, np.log(0.18)],
                method="Nelder-Mead", options={"maxiter": 3500}
            )
            if res.fun < best[0]:
                best = (res.fun, res.x)

    ll_cont = -float(best[0])
    mu, lsig, W_sat, lfrel = best[1]
    sig, frel = float(np.exp(lsig)), float(np.exp(lfrel))
    pu = stats.norm.pdf(u_grid, mu, sig) * du
    pu /= np.sum(pu)
    W_g = W_sat * (1.0 - np.exp(-10.0 ** (gamma * u_grid)))
    sig_c = np.sqrt((frel * W_g) ** 2 + med_e ** 2)
    p_cens = float(np.sum(pu * stats.norm.cdf((w_lim - W_g) / sig_c)))
    desert_hi = float(w_ib.min())
    p_desert = float(np.sum(pu * (stats.norm.cdf((desert_hi - W_g) / sig_c) - stats.norm.cdf((w_lim - W_g) / sig_c))))
    e_desert = float(n_tot * p_desert)
    p0_desert = float((1.0 - p_desert) ** n_tot)

    # Exact normalized left-censored bimodal alternative (f_Ic, mu_Ib, sig_Ib)
    ll_bim, f_ic_bim, mu_ib_bim, sig_ib_bim = fit_normalized_censored_bimodal(w_det, e_det, n_ic, w_lim=w_lim)
    lrt_bim = float(2.0 * (ll_bim - ll_cont))
    # Conservatively compare against a 5-param 2-component latent model (+1 extra param over unimodal)
    dbic_cons = float(lrt_bim - 1.0 * np.log(n_tot))

    return {
        "n_det": int(n_det),
        "n_ic": int(n_ic),
        "w_lim": float(w_lim),
        "gamma": float(gamma),
        "sig_cap": float(sig_cap),
        "n_trans_inject": int(n_trans_inject),
        "n_grid": int(n_grid),
        "mu_u": float(mu),
        "sig_u": sig,
        "W_sat": float(W_sat),
        "f_rel": frel,
        "p_cens": p_cens,
        "desert_range": [float(w_lim), desert_hi],
        "E_desert": e_desert,
        "P_zero_desert": p0_desert,
        "ll_cont": ll_cont,
        "ll_bim": ll_bim,
        "LRT_bim_vs_cont": lrt_bim,
        "dBIC_cons": dbic_cons,
    }


def run_iib_ib_ha_si_model(w, e, sig_cap=1.5, n_grid=600):
    """
    IIb <-> Ib H-alpha + Si II 6355 blending floor forward model:
      Model C (Continuous unimodal log10 M_H + additive Si II floor):
        W_obs = W_Si + W_Ha_sat * (1 - exp(-10^u)) + noise, u ~ N(mu, sig^2)
      Model G1 (Single error-deconvolved Gaussian on W_obs)
      Model G2 (2-component error-deconvolved GMM on W_obs, same 5 parameters as Model C!)
    """
    w = np.asarray(w, dtype=float)
    e = np.asarray(e, dtype=float)
    n = len(w)
    u_grid = np.linspace(-6.0, 5.0, n_grid)
    du = u_grid[1] - u_grid[0]

    def nll_cont(params):
        mu, lsig, W_Si, lsSi, W_Ha = params
        sig, sSi = np.exp(lsig), np.exp(lsSi)
        if not (5.0 < W_Si < 50.0 and 1.0 < sSi < 25.0 and 60.0 < W_Ha < 260.0 and 0.1 < sig <= sig_cap):
            return 1e12
        pu = stats.norm.pdf(u_grid, mu, sig) * du
        pu /= np.sum(pu)
        W_g = W_Si + W_Ha * (1.0 - np.exp(-10.0 ** u_grid))
        sig_i = np.sqrt(sSi ** 2 + (0.15 * (W_g[None, :] - W_Si)) ** 2 + e[:, None] ** 2)
        dens = np.clip(np.sum(pu[None, :] * stats.norm.pdf(w[:, None], W_g[None, :], sig_i), axis=1), 1e-300, None)
        return -float(np.sum(np.log(dens)))

    best_c = (1e12, None)
    for init in [
        [-0.5, np.log(0.9), 26.0, np.log(6.0), 155.0],
        [0.0, np.log(1.2), 22.0, np.log(5.0), 170.0],
        [-1.0, np.log(1.1), 28.0, np.log(4.0), 140.0],
    ]:
        rc = optimize.minimize(nll_cont, init, method="Nelder-Mead", options={"maxiter": 4000})
        if rc.fun < best_c[0]:
            best_c = (rc.fun, rc.x)

    ll1, _, m1, v1 = gmm1d_ed_fit(w, e, k=1)
    ll2, w2, m2, v2 = gmm1d_ed_fit(w, e, k=2, n_init=15)
    ll_c = -float(best_c[0])
    mu, lsig, WSi, lsSi, WHa = best_c[1]
    return {
        "N": int(n),
        "ll_gmm1": float(ll1),
        "ll_cont_si_floor": ll_c,
        "ll_gmm2": float(ll2),
        "two_dLL_G2_vs_G1": float(2.0 * (ll2 - ll1)),
        "two_dLL_Cont_vs_G1": float(2.0 * (ll_c - ll1)),
        "two_dLL_G2_vs_Cont": float(2.0 * (ll2 - ll_c)),
        "W_SiII": float(WSi),
        "sd_SiII": float(np.exp(lsSi)),
        "W_Ha_sat": float(WHa),
        "mu_u": float(mu),
        "sig_u": float(np.exp(lsig)),
    }


# =============================================================================
# 4. Multivariate 2D/3D GMM + Cross-Validated Class Separation
# =============================================================================

def gmm_nd_bic_lrt(X, B=500, seed=42):
    """Standardized multivariate Gaussian Mixture Model K=1,2,3 LRT & BIC."""
    from sklearn.mixture import GaussianMixture
    Xs = (X - np.mean(X, axis=0)) / np.std(X, axis=0)
    n, d = Xs.shape
    fits = {}
    for k in [1, 2, 3]:
        g = GaussianMixture(k, covariance_type="full", random_state=seed, n_init=15, reg_covar=1e-4).fit(Xs)
        fits[k] = (float(g.score(Xs) * n), float(g.bic(Xs)), float(g.aic(Xs)), g)
    lrt21 = max(0.0, 2.0 * (fits[2][0] - fits[1][0]))
    lrt32 = max(0.0, 2.0 * (fits[3][0] - fits[2][0]))
    dbic21 = fits[1][1] - fits[2][1]
    dbic32 = fits[2][1] - fits[3][1]
    # Parametric bootstrap for 2 vs 1
    rng = np.random.default_rng(seed)
    mu1 = fits[1][3].means_[0]
    cov1 = fits[1][3].covariances_[0]
    nulls = np.empty(B)
    for b in range(B):
        Xb = rng.multivariate_normal(mu1, cov1, size=n)
        g1 = GaussianMixture(1, covariance_type="full", random_state=seed + b, n_init=1, reg_covar=1e-4).fit(Xb)
        g2 = GaussianMixture(2, covariance_type="full", random_state=seed + b, n_init=3, reg_covar=1e-4).fit(Xb)
        nulls[b] = max(0.0, 2.0 * (g2.score(Xb) - g1.score(Xb)) * n)
    p21 = float((np.sum(nulls >= lrt21) + 1) / (B + 1))
    return {
        "N": int(n),
        "dim": int(d),
        "LRT_2v1": float(lrt21),
        "p_LRT_2v1": p21,
        "dBIC_2v1": float(dbic21),
        "LRT_3v2": float(lrt32),
        "dBIC_3v2": float(dbic32),
        "weights_k2": [float(w) for w in fits[2][3].weights_],
    }


# =============================================================================
# 5. Main Pipeline
# =============================================================================

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="data")
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default="results_summary.json")
    args = ap.parse_args()

    t_start = time.time()
    dd = args.data_dir
    if not os.path.exists(dd):
        dd = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")

    # Load all audited catalogs
    rod = pd.read_csv(os.path.join(dd, "rodriguez2023_snsamp.csv"))
    rod["Type_clean"] = rod["Type"].replace({"Ic (BL)": "Ic-bl"})
    rod["logMej"] = np.log10(rod["Mej"])
    rod["logvpk"] = np.log10(rod["vpk"])
    rod["logEk"] = np.log10(rod["Ek"])
    rod["log_Ek_Mej"] = np.log10(rod["Ek"] / rod["Mej"])
    rod["logtLpk"] = np.log10(rod["tLpk"])
    rod["logtesc"] = np.log10(rod["tesc"])
    rod["log_MNi_Mej"] = rod["logMNi"] - rod["logMej"]
    rod["e_logMej"] = rod["e_Mej"] / (rod["Mej"] * np.log(10.0))
    rod["e_logEk"] = rod["e_Ek"] / (rod["Ek"] * np.log(10.0))
    rod["e_logtLpk"] = rod["e_tLpk"] / (rod["tLpk"] * np.log(10.0))

    liu_v = pd.read_csv(os.path.join(dd, "liu2016_table3.csv"))
    liu_ew = pd.read_csv(os.path.join(dd, "liu2016_table4.csv"))
    mod_v = pd.read_csv(os.path.join(dd, "modjaz2016_table3.csv"))
    mod_sn = pd.read_csv(os.path.join(dd, "modjaz2016_sne.csv"))
    mod_v = mod_v.merge(mod_sn[["SN", "Name", "Type"]], on="SN", how="left")
    liu_v["Type"] = liu_v["Type"].replace({"IB": "Ib", "IIB": "IIb"})
    liu_ew["Type"] = liu_ew["Type"].replace({"IB": "Ib", "IIB": "IIb"})

    t18 = pd.read_csv(os.path.join(dd, "taddia2018_table8.csv"))
    b21 = pd.read_csv(os.path.join(dd, "barbarino2021_t56.csv"))
    t15 = pd.read_csv(os.path.join(dd, "taddia2015_table6.csv"))

    # Combine Liu+2016 (IIb, Ib, non-overlapping Ic) + Modjaz+2016 (Ic, Ic-bl) Fe II 5169
    l_fe = liu_v[["ID", "Type", "Phase", "VFeII", "e_VFeII"]].rename(columns={"ID": "SN", "VFeII": "v", "e_VFeII": "ev"})
    l_fe["SN_key"] = l_fe["SN"].str.replace("SN", "", case=False).str.strip().str.lower()
    l_fe["v"] = np.abs(l_fe["v"])
    m_fe = mod_v[["SN", "Type", "Phase", "vabs", "E_vabs", "e_vabs"]].copy()
    m_fe["v"] = np.abs(m_fe["vabs"])
    m_fe["ev"] = 0.5 * (m_fe["E_vabs"].fillna(0.0) + m_fe["e_vabs"].fillna(0.0))
    m_fe["SN_key"] = m_fe["SN"].str.replace("sn", "", case=False).str.strip().str.lower()
    comb_fe = pd.concat([
        l_fe[l_fe["Type"].isin(["IIb", "Ib"])][["SN_key", "Type", "Phase", "v", "ev"]],
        m_fe[["SN_key", "Type", "Phase", "v", "ev"]],
        l_fe[(l_fe["Type"] == "Ic") & (~l_fe["SN_key"].isin(m_fe["SN_key"]))][["SN_key", "Type", "Phase", "v", "ev"]],
    ], ignore_index=True)

    results = {"meta": {"boot": args.boot, "seed": args.seed}, "sections": {}}

    # -------------------------------------------------------------------------
    # SECTION A: Bulk Ejecta Mass, Gamma-Ray Escape, & Arnett vs Hydro Bias
    # -------------------------------------------------------------------------
    print("\n================ SECTION A: BULK EJECTA MASS & 56Ni MIXING ================")
    rod_meas = rod[rod["l_vpk"].isna() & rod["Mej"].notna()].copy()
    sec_a = {}
    # 1. Exact measured Rodriguez+2023
    for sname, df in [("all_meas", rod_meas), ("normal_meas", rod_meas[rod_meas["Type_clean"] != "Ic-bl"])]:
        sec_a[f"rod_{sname}_logMej"] = full_1d_modality_suite(df["logMej"].values, df["e_logMej"].values, B=args.boot, seed=args.seed)
        sec_a[f"rod_{sname}_logEk"] = full_1d_modality_suite(df["logEk"].values, df["e_logEk"].values, B=args.boot, seed=args.seed + 1)
    # 2. Full N=191 tLpk, logMNi, and N=67 tesc (model-independent gamma-ray trapping!)
    for sname, df in [("all_full", rod), ("normal_full", rod[rod["Type_clean"] != "Ic-bl"])]:
        sec_a[f"rod_{sname}_logtLpk"] = full_1d_modality_suite(df["logtLpk"].values, df["e_logtLpk"].values, B=args.boot, seed=args.seed + 2)
        sec_a[f"rod_{sname}_logMNi"] = full_1d_modality_suite(df["logMNi"].values, df["e_logMNi"].values, B=args.boot, seed=args.seed + 3)
        dt_esc = df[df["tesc"].notna()]
        e_tesc = 0.5 * (np.abs(dt_esc["tesc16"].fillna(-5.0)) + np.abs(dt_esc["tesc84"].fillna(5.0))) / (dt_esc["tesc"] * np.log(10.0))
        sec_a[f"rod_{sname}_logtesc"] = full_1d_modality_suite(dt_esc["logtesc"].values, e_tesc.values, B=args.boot, seed=args.seed + 4)

    # 3. Censored Rodriguez+2023 (N=176 including 57 < and > limits!)
    sec_a["rod_cens_all_logMej"] = censored_gmm_1d(rod, "Mej", "l_Mej", "e_Mej", True, B=min(args.boot, 200), seed=args.seed + 5)
    sec_a["rod_cens_normal_logMej"] = censored_gmm_1d(rod[rod["Type_clean"] != "Ic-bl"], "Mej", "l_Mej", "e_Mej", True, B=min(args.boot, 200), seed=args.seed + 6)
    sec_a["rod_cens_all_logvpk"] = censored_gmm_1d(rod, "vpk", "l_vpk", None, True, B=min(args.boot, 200), seed=args.seed + 7)
    sec_a["rod_cens_normal_logvpk"] = censored_gmm_1d(rod[rod["Type_clean"] != "Ic-bl"], "vpk", "l_vpk", None, True, B=min(args.boot, 200), seed=args.seed + 8)

    # 4. Barbarino+2021 iPTF Ic + Taddia+2018 CSP-I Hydro & Arnett + Taddia+2015 SDSS-II
    b21_m = b21[b21["Mej"].notna()]
    sec_a["barbarino2021_Ic_logMej"] = full_1d_modality_suite(
        np.log10(b21_m["Mej"].values), b21_m["e_Mej"].values / (b21_m["Mej"].values * np.log(10.0)), B=args.boot, seed=args.seed + 9
    )
    t18_h = t18[t18["Mej_hydro"].notna()]
    sec_a["taddia2018_hydro_logMej"] = full_1d_modality_suite(np.log10(t18_h["Mej_hydro"].values), None, B=args.boot, seed=args.seed + 10)
    t15_m = t15[t15["Mej"].notna()]
    sec_a["taddia2015_logMej"] = full_1d_modality_suite(np.log10(t15_m["Mej"].values), None, B=args.boot, seed=args.seed + 11)

    # 5. Subtype comparison: Arnett vs Hydro Mej, t_esc, and 56Ni mixing!
    def subtype_kw_mw(df, col, type_col="Type"):
        g_iib = df[df[type_col] == "IIb"][col].dropna().values
        g_ib = df[df[type_col] == "Ib"][col].dropna().values
        g_ic = df[df[type_col] == "Ic"][col].dropna().values
        _, p_kw = stats.kruskal(g_iib, g_ib, g_ic)
        _, p_iib_ib = stats.mannwhitneyu(g_iib, g_ib)
        _, p_ib_ic = stats.mannwhitneyu(g_ib, g_ic)
        _, p_iib_ic = stats.mannwhitneyu(g_iib, g_ic)
        return {
            "med_IIb": float(np.median(g_iib)), "N_IIb": int(len(g_iib)),
            "med_Ib": float(np.median(g_ib)), "N_Ib": int(len(g_ib)),
            "med_Ic": float(np.median(g_ic)), "N_Ic": int(len(g_ic)),
            "p_KW_IIb_Ib_Ic": float(p_kw),
            "p_MW_IIb_Ib": float(p_iib_ib),
            "p_MW_Ib_Ic": float(p_ib_ic),
            "p_MW_IIb_Ic": float(p_iib_ic),
        }

    rod_meas["MNi_over_Mej"] = rod_meas["MNi"] / rod_meas["Mej"]
    rod_meas["tau_gamma_proxy"] = (rod_meas["Mej"] / 2.4) / (rod_meas["vpk"] / 8500.0) ** 2
    sec_a["subtype_tests"] = {
        "t18_Ni56_mix": subtype_kw_mw(t18, "Ni56_mix"),
        "t18_Mej_arnett": subtype_kw_mw(t18, "Mej_arnett"),
        "t18_Mej_hydro": subtype_kw_mw(t18, "Mej_hydro"),
        "t18_Ek_hydro": subtype_kw_mw(t18, "Ek_hydro"),
        "t18_MNi_hydro": subtype_kw_mw(t18, "MNi_hydro"),
        "rod_Mej_meas": subtype_kw_mw(rod_meas, "Mej", "Type_clean"),
        "rod_tesc": subtype_kw_mw(rod, "tesc", "Type_clean"),
        "rod_tLpk_full": subtype_kw_mw(rod, "tLpk", "Type_clean"),
        "rod_MNi_full": subtype_kw_mw(rod, "MNi", "Type_clean"),
        "rod_MNi_over_Mej_meas": subtype_kw_mw(rod_meas, "MNi_over_Mej", "Type_clean"),
        "rod_tau_gamma_proxy": subtype_kw_mw(rod_meas, "tau_gamma_proxy", "Type_clean"),
    }
    # Quantization artifact demonstration on Rodriguez vpk (71.4% multiples of 1000 km/s)
    v_norm_rod = rod_meas[rod_meas["Type_clean"] != "Ic-bl"]["vpk"].values
    dip_raw, p_dip_raw = diptest.diptest(np.log10(v_norm_rod))
    rng_q = np.random.default_rng(args.seed)
    p_jit_list = []
    for _ in range(200):
        vj = v_norm_rod + rng_q.uniform(-500.0, 500.0, size=len(v_norm_rod))
        _, pj = diptest.diptest(np.log10(np.maximum(vj, 1000.0)))
        p_jit_list.append(pj)
    sec_a["vpk_rounding_audit"] = {
        "frac_mult_1000": float(np.mean((rod_meas["vpk"].values % 1000.0) == 0)),
        "normal_raw_dip": float(dip_raw),
        "normal_raw_p_dip": float(p_dip_raw),
        "normal_dejittered_median_p_dip": float(np.median(p_jit_list)),
        "normal_dejittered_iqr_p_dip": [float(np.quantile(p_jit_list, 0.25)), float(np.quantile(p_jit_list, 0.75))],
    }
    results["sections"]["A_bulk_mass_and_mixing"] = sec_a
    for k, v in sec_a.items():
        if isinstance(v, dict) and "LRT_2v1" in v:
            print(f"  {k:28s} N={v['N']:3d} | dip p={v.get('p_dip', np.nan):.3f} HY p={v.get('p_hall_york', np.nan):.3f} | LRT={v['LRT_2v1']:5.2f} (p={v['p_LRT_2v1']:.3f}) dBIC={v['dBIC_2v1']:+5.1f}")
    print("  56Ni_mix (T18): Ib med=%.2f vs Ic med=%.2f (MW p=%.4f, KW p=%.4f)" % (
        sec_a["subtype_tests"]["t18_Ni56_mix"]["med_Ib"], sec_a["subtype_tests"]["t18_Ni56_mix"]["med_Ic"],
        sec_a["subtype_tests"]["t18_Ni56_mix"]["p_MW_Ib_Ic"], sec_a["subtype_tests"]["t18_Ni56_mix"]["p_KW_IIb_Ib_Ic"]))
    print("  MNi/Mej  (R23): Ib med=%.4f vs Ic med=%.4f (MW p=%.4f)" % (
        sec_a["subtype_tests"]["rod_MNi_over_Mej_meas"]["med_Ib"], sec_a["subtype_tests"]["rod_MNi_over_Mej_meas"]["med_Ic"],
        sec_a["subtype_tests"]["rod_MNi_over_Mej_meas"]["p_MW_Ib_Ic"]))
    print("  vpk rounding audit: %.1f%% mult-1000; Normal raw dip p=%.4f -> dejittered med p=%.3f" % (
        100 * sec_a["vpk_rounding_audit"]["frac_mult_1000"], p_dip_raw, sec_a["vpk_rounding_audit"]["normal_dejittered_median_p_dip"]))

    # -------------------------------------------------------------------------
    # SECTION B: Phase-Matched Photospheric Velocity v_FeII (IIb/Ib/Ic vs Ic-bl)
    # -------------------------------------------------------------------------
    print("\n================ SECTION B: PHASE-MATCHED v_FeII KINEMATICS ================")
    sec_b = {}
    for t0 in [0.0, 10.0, 15.0]:
        pm = phase_match_series(comb_fe, "SN_key", "Type", "Phase", "v", "ev", t0=t0, half_win=7.0, method="linear")
        pm["logv"] = np.log10(pm["val"])
        pm["e_logv"] = pm["err"] / (pm["val"] * np.log(10.0))
        by_t = {}
        for tp in ["IIb", "Ib", "Ic", "Ic-bl"]:
            g = pm[pm["Type"] == tp]["val"].values
            by_t[tp] = {"N": int(len(g)), "med": float(np.median(g)), "q25": float(np.quantile(g, 0.25)), "q75": float(np.quantile(g, 0.75))}
        # Pairwise MW among normal types and Ic vs Ic-bl
        _, p_iib_ib = stats.mannwhitneyu(pm[pm["Type"] == "IIb"]["val"], pm[pm["Type"] == "Ib"]["val"])
        _, p_ib_ic = stats.mannwhitneyu(pm[pm["Type"] == "Ib"]["val"], pm[pm["Type"] == "Ic"]["val"])
        _, p_ic_bl = stats.mannwhitneyu(pm[pm["Type"] == "Ic"]["val"], pm[pm["Type"] == "Ic-bl"]["val"])
        res_all = full_1d_modality_suite(pm["logv"].values, pm["e_logv"].values, B=args.boot, seed=args.seed + int(t0) + 20)
        pm_norm = pm[pm["Type"] != "Ic-bl"]
        res_norm = full_1d_modality_suite(pm_norm["logv"].values, pm_norm["e_logv"].values, B=args.boot, seed=args.seed + int(t0) + 30)
        pm_norm_no12 = pm[(pm["Type"] != "Ic-bl") & (pm["SN"] != "ptf12gzk")]
        res_norm_no12 = full_1d_modality_suite(pm_norm_no12["logv"].values, pm_norm_no12["e_logv"].values, B=args.boot, seed=args.seed + int(t0) + 40)
        sec_b[f"t_{int(t0):+d}d"] = {
            "by_type": by_t,
            "p_MW_IIb_Ib": float(p_iib_ib), "p_MW_Ib_Ic": float(p_ib_ic), "p_MW_Ic_Icbl": float(p_ic_bl),
            "all": res_all, "normal": res_norm, "normal_no_12gzk": res_norm_no12,
        }
        print(f"  t={t0:+3.0f}d | IIb={by_t['IIb']['med']:.0f}, Ib={by_t['Ib']['med']:.0f}, Ic={by_t['Ic']['med']:.0f}, Ic-bl={by_t['Ic-bl']['med']:.0f} km/s (Ic vs Ic-bl p={p_ic_bl:.2e})")
        for tag, d in [("ALL", res_all), ("Normal", res_norm), ("Normal(-12gzk)", res_norm_no12)]:
            print(f"    {tag:16s} N={d['N']:2d} | dip p={d['p_dip']:.3f} HY p={d['p_hall_york']:.3f} | LRT(2v1)={d['LRT_2v1']:5.2f}(p={d['p_LRT_2v1']:.3f}) dBIC={d['dBIC_2v1']:+5.1f} | LRT(G2vSN)={d['LRT_G2vSN']:5.2f}(p={d['p_LRT_G2vSN']:.3f}) | D={d['Ashman_D']:.2f} bim={d['bimodal_latent']}(d={d['trough_depth']:.2f})")
    results["sections"]["B_phase_matched_vFeII"] = sec_b

    # -------------------------------------------------------------------------
    # SECTION C: IIb <-> Ib H-alpha + Si II 6355 Blending Floor Forward Model
    # -------------------------------------------------------------------------
    print("\n================ SECTION C: IIb <-> Ib H-alpha + Si II 6355 FLOOR ================")
    sec_c = {}
    for t0 in [0.0, 10.0, 15.0]:
        pm_ha = phase_match_series(liu_ew, "ID", "Type", "Phase", "EWHa", "e_EWHa", t0=t0, half_win=7.0, method="linear")
        pm_vha = phase_match_series(liu_v, "ID", "Type", "Phase", "VHa", "e_VHa", t0=t0, half_win=7.0, method="linear")
        mod_lin = full_1d_modality_suite(pm_ha["val"].values, pm_ha["err"].values, B=args.boot, seed=args.seed + int(t0) + 50)
        mod_log = full_1d_modality_suite(np.log10(pm_ha["val"].values), pm_ha["err"].values / (pm_ha["val"].values * np.log(10.0)), B=args.boot, seed=args.seed + int(t0) + 60)
        si_mod = run_iib_ib_ha_si_model(pm_ha["val"].values, pm_ha["err"].values)
        _, p_mw_ha = stats.mannwhitneyu(pm_ha[pm_ha["Type"] == "IIb"]["val"], pm_ha[pm_ha["Type"] == "Ib"]["val"])
        sec_c[f"t_{int(t0):+d}d"] = {
            "N_IIb": int((pm_ha["Type"] == "IIb").sum()), "med_IIb": float(pm_ha[pm_ha["Type"] == "IIb"]["val"].median()),
            "N_Ib": int((pm_ha["Type"] == "Ib").sum()), "med_Ib": float(pm_ha[pm_ha["Type"] == "Ib"]["val"].median()),
            "p_MW_IIb_Ib": float(p_mw_ha),
            "v6200_med_IIb": float(pm_vha[pm_vha["Type"] == "IIb"]["val"].median()),
            "v6200_med_Ib": float(pm_vha[pm_vha["Type"] == "Ib"]["val"].median()),
            "linear_modality": mod_lin,
            "log10_modality": mod_log,
            "continuous_si_floor_model": si_mod,
        }
        print(f"  t={t0:+3.0f}d N={len(pm_ha):2d} | IIb={sec_c[f't_{int(t0):+d}d']['med_IIb']:.1f}A vs Ib={sec_c[f't_{int(t0):+d}d']['med_Ib']:.1f}A | log10 dip p={mod_log['p_dip']:.4f} HY p={mod_log['p_hall_york']:.3f} | Cont+SiII(WSi={si_mod['W_SiII']:.1f}+-{si_mod['sd_SiII']:.1f}A) vs GMM2: 2dLL={si_mod['two_dLL_G2_vs_Cont']:+.2f}")
    results["sections"]["C_IIb_Ib_Halpha_SiII"] = sec_c

    # -------------------------------------------------------------------------
    # SECTION D: Ib <-> Ic He I 5876 Censored Sobolev Curve-of-Growth Test
    # -------------------------------------------------------------------------
    print("\n================ SECTION D: Ib <-> Ic He I 5876 SOBOLEV CENSORING ================")
    sec_d = {"baseline_grid": [], "adversarial_trans_injection": [], "he_lines_IIb_Ib": {}}
    for t0 in [0.0, 10.0, 15.0]:
        pm_he = phase_match_series(liu_ew, "ID", "Type", "Phase", "EWHeI5", "e_EWHeI5", t0=t0, half_win=7.0, method="linear")
        sec_d["he_lines_IIb_Ib"][f"t_{int(t0):+d}d"] = full_1d_modality_suite(
            pm_he["val"].values, pm_he["err"].values, B=args.boot, seed=args.seed + int(t0) + 70, run_sn_boot=False
        )
        ib = pm_he[pm_he["Type"] == "Ib"]
        # Use exact same phase-matching window (half_win=7.0 d, bracketed <=12 d) for Ic as for Ib
        pm_ic = phase_match_series(liu_v[liu_v["Type"] == "Ic"], "ID", "Type", "Phase", "VHa", "e_VHa", t0=t0, half_win=7.0, method="linear")
        n_ic = int(len(pm_ic))
        if t0 in [0.0, 10.0]:
            for sig_cap in [0.6, 0.8, 1.0, 1.5, 2.5]:
                for gamma in [1.0, 1.5, 2.0]:
                    res_s = run_ib_ic_sobolev_test(ib["val"].values, ib["err"].values, n_ic, w_lim=15.0, gamma=gamma, sig_cap=sig_cap)
                    res_s["epoch"] = float(t0)
                    sec_d["baseline_grid"].append(res_s)
                    if gamma in [1.0, 2.0] and sig_cap in [0.8, 1.0, 1.5, 2.5]:
                        print(f"  t={t0:+3.0f}d sig<={sig_cap:.1f} gam={gamma:.1f} | E[desert]={res_s['E_desert']:.2f} (P0={res_s['P_zero_desert']:.4f}) | LRT_bim={res_s['LRT_bim_vs_cont']:5.2f} dBIC={res_s['dBIC_cons']:+5.1f}")
            # Adversarial injection of N_trans = 0,1,2,3,4,6 omitted Ib/c objects (for sig_cap=1.0, gamma=1.0)
            for n_inj in [0, 1, 2, 3, 4, 6]:
                res_inj = run_ib_ic_sobolev_test(ib["val"].values, ib["err"].values, n_ic, w_lim=15.0, gamma=1.0, sig_cap=1.0, n_trans_inject=n_inj)
                res_inj["epoch"] = float(t0)
                sec_d["adversarial_trans_injection"].append(res_inj)
                print(f"  [Adversarial t={t0:+3.0f}d] inject N_trans={n_inj} ({100*n_inj/(len(ib)+n_ic+n_inj):.1f}%) | LRT_bim={res_inj['LRT_bim_vs_cont']:5.2f} dBIC={res_inj['dBIC_cons']:+5.1f}")
            # Also test with Rodriguez unbiased Ic/(Ib+Ic) = 70/120 ratio
            n_ic_unb = int(round(len(ib) * 70.0 / 50.0))
            res_unb = run_ib_ic_sobolev_test(ib["val"].values, ib["err"].values, n_ic_unb, w_lim=15.0, gamma=1.0, sig_cap=1.0)
            res_unb["epoch"] = float(t0)
            res_unb["note"] = "unbiased_Ic_frac_58.3pct"
            sec_d["baseline_grid"].append(res_unb)
            print(f"  [Unbiased Ic=58.3% t={t0:+3.0f}d] N_Ic={n_ic_unb} | E[desert]={res_unb['E_desert']:.2f} (P0={res_unb['P_zero_desert']:.4f}) | LRT_bim={res_unb['LRT_bim_vs_cont']:5.2f}")

    # O I 7774 Ib vs Ic check
    pm_oi0 = phase_match_series(liu_ew, "ID", "Type", "Phase", "EWOI", "e_EWOI", t0=0.0, half_win=7.0)
    pm_oi10 = phase_match_series(liu_ew, "ID", "Type", "Phase", "EWOI", "e_EWOI", t0=10.0, half_win=7.0)
    sec_d["OI7774_t0"] = {
        "N_Ib": int((pm_oi0["Type"] == "Ib").sum()), "med_Ib": float(pm_oi0[pm_oi0["Type"] == "Ib"]["val"].median()),
        "N_Ic": int((pm_oi0["Type"] == "Ic").sum()), "med_Ic": float(pm_oi0[pm_oi0["Type"] == "Ic"]["val"].median()),
        "p_MW": float(stats.mannwhitneyu(pm_oi0[pm_oi0["Type"] == "Ib"]["val"], pm_oi0[pm_oi0["Type"] == "Ic"]["val"])[1]),
        "modality": full_1d_modality_suite(pm_oi0["val"].values, pm_oi0["err"].values, B=args.boot, seed=args.seed + 80, run_sn_boot=False),
    }
    results["sections"]["D_Ib_Ic_HeI_Sobolev"] = sec_d

    # -------------------------------------------------------------------------
    # SECTION E: Multivariate Joint Clustering (Rodriguez 2D/3D + Cross-Match)
    # -------------------------------------------------------------------------
    print("\n================ SECTION E: MULTIVARIATE JOINT SPACE ================")
    sec_e = {}
    X_all_2d = rod_meas[["logMej", "logvpk"]].values
    X_norm_2d = rod_meas[rod_meas["Type_clean"] != "Ic-bl"][["logMej", "logvpk"]].values
    X_all_3d = rod_meas[["logMej", "logvpk", "logMNi"]].values
    X_norm_3d = rod_meas[rod_meas["Type_clean"] != "Ic-bl"][["logMej", "logvpk", "logMNi"]].values
    sec_e["rod_2D_all"] = gmm_nd_bic_lrt(X_all_2d, B=min(args.boot, 400), seed=args.seed + 90)
    sec_e["rod_2D_normal"] = gmm_nd_bic_lrt(X_norm_2d, B=min(args.boot, 400), seed=args.seed + 91)
    sec_e["rod_3D_all"] = gmm_nd_bic_lrt(X_all_3d, B=min(args.boot, 400), seed=args.seed + 92)
    sec_e["rod_3D_normal"] = gmm_nd_bic_lrt(X_norm_3d, B=min(args.boot, 400), seed=args.seed + 93)
    for k, v in sec_e.items():
        print(f"  {k:16s} N={v['N']:3d} d={v['dim']} | LRT(2v1)={v['LRT_2v1']:5.2f} (p={v['p_LRT_2v1']:.3f}) dBIC={v['dBIC_2v1']:+5.1f} | dBIC(3v2)={v['dBIC_3v2']:+5.1f}")
    results["sections"]["E_multivariate"] = sec_e

    # -------------------------------------------------------------------------
    # SECTION F: Convergence & Sensitivity Tables (One Step Beyond Baseline!)
    # -------------------------------------------------------------------------
    print("\n================ SECTION F: CONVERGENCE & SENSITIVITY TABLES ================")
    conv = {"phase_window_and_method_vFeII_t10": [], "bootstrap_convergence": [], "sobolev_grid_and_wlim_convergence": []}
    # F1: Phase-matching window & interpolation method convergence on v_FeII at t=+10d
    for meth in ["nearest", "linear", "gp"]:
        for hw in [3.0, 5.0, 7.0, 10.0]:
            pm = phase_match_series(comb_fe, "SN_key", "Type", "Phase", "v", "ev", t0=10.0, half_win=hw, method=meth)
            if len(pm) < 20:
                continue
            lv = np.log10(pm["val"].values)
            elv = pm["err"].values / (pm["val"].values * np.log(10.0))
            ll1, _, m1, v1 = gmm1d_ed_fit(lv, elv, k=1)
            ll2, w2, m2, v2 = gmm1d_ed_fit(lv, elv, k=2, n_init=12)
            ll_sn, _ = fit_skewnorm_ed(lv, elv)
            lrt21 = 2.0 * (ll2 - ll1)
            lrt_sn = 2.0 * (ll2 - ll_sn)
            D = float(np.sqrt(2.0) * abs(m2[1] - m2[0]) / np.sqrt(v2[0] + v2[1]))
            # Normal subset (-12gzk)
            pmn = pm[(pm["Type"] != "Ic-bl") & (pm["SN"] != "ptf12gzk")]
            lvn = np.log10(pmn["val"].values)
            elvn = pmn["err"].values / (pmn["val"].values * np.log(10.0))
            n_ll1, _, _, _ = gmm1d_ed_fit(lvn, elvn, k=1)
            n_ll2, _, _, _ = gmm1d_ed_fit(lvn, elvn, k=2, n_init=12)
            n_llsn, _ = fit_skewnorm_ed(lvn, elvn)
            row = {
                "method": meth, "half_win": float(hw), "N_all": int(len(pm)), "N_norm": int(len(pmn)),
                "LRT_all_2v1": float(lrt21), "dBIC_all_2v1": float(lrt21 - 3 * np.log(len(pm))),
                "LRT_all_G2vSN": float(lrt_sn), "Ashman_D_all": D,
                "LRT_norm_2v1": float(2 * (n_ll2 - n_ll1)), "LRT_norm_G2vSN": float(2 * (n_ll2 - n_llsn)),
            }
            conv["phase_window_and_method_vFeII_t10"].append(row)
            print(f"  vFeII(+10d) {meth:7s} hw={hw:4.1f}d N={len(pm):2d}/{len(pmn):2d} | ALL LRT={lrt21:5.2f} vsSN={lrt_sn:5.2f} D={D:.2f} | NORM vsSN={2*(n_ll2-n_llsn):5.2f}")

    # F2: Bootstrap convergence B = 500, 1000, 2000, 5000 (one step beyond baseline B=2000!)
    pm10 = phase_match_series(comb_fe, "SN_key", "Type", "Phase", "v", "ev", t0=10.0, half_win=7.0, method="linear")
    lv10 = np.log10(pm10["val"].values)
    elv10 = pm10["err"].values / (pm10["val"].values * np.log(10.0))
    ll1_10, _, m1_10, v1_10 = gmm1d_ed_fit(lv10, elv10, k=1)
    ll2_10, _, _, _ = gmm1d_ed_fit(lv10, elv10, k=2, n_init=12)
    lrt_obs_10 = 2.0 * (ll2_10 - ll1_10)
    for Bb in [500, 1000, 2000, 5000]:
        s_fe = silverman_hy_test(lv10, B=Bb, seed=args.seed)
        s_mej = silverman_hy_test(rod_meas["logMej"].values, B=Bb, seed=args.seed)
        null_10 = gmm1d_ed_boot_lrt_batch(m1_10[0], v1_10[0], elv10, B=Bb, seed=args.seed + 777)
        p_lrt_b = float((np.sum(null_10 >= lrt_obs_10) + 1) / (Bb + 1))
        conv["bootstrap_convergence"].append({
            "B": int(Bb),
            "vFeII_t10_p_LRT": p_lrt_b,
            "vFeII_t10_p_HY": s_fe["p_hall_york"],
            "rod_logMej_p_HY": s_mej["p_hall_york"],
        })
        print(f"  Boot B={Bb:4d} | vFeII(+10d) p_LRT={p_lrt_b:.4f}, p_HY={s_fe['p_hall_york']:.4f} | logMej p_HY={s_mej['p_hall_york']:.4f}")

    # F3: Sobolev quadrature grid & w_lim convergence (N_grid = 200, 400, 700, 1400; w_lim = 5, 10, 15, 20 A)
    pm_he0 = phase_match_series(liu_ew, "ID", "Type", "Phase", "EWHeI5", "e_EWHeI5", t0=0.0, half_win=7.0, method="linear")
    ib0 = pm_he0[pm_he0["Type"] == "Ib"]
    pm_ic0 = phase_match_series(liu_v[liu_v["Type"] == "Ic"], "ID", "Type", "Phase", "VHa", "e_VHa", t0=0.0, half_win=7.0, method="linear")
    n_ic0 = int(len(pm_ic0))
    for ng in [200, 400, 700, 1400]:
        rs = run_ib_ic_sobolev_test(ib0["val"].values, ib0["err"].values, n_ic0, w_lim=15.0, gamma=1.0, sig_cap=1.0, n_grid=ng)
        conv["sobolev_grid_and_wlim_convergence"].append({"scan": "n_grid", "n_grid": ng, "w_lim": 15.0, "E_desert": rs["E_desert"], "P0": rs["P_zero_desert"], "LRT_bim": rs["LRT_bim_vs_cont"]})
    for wl in [5.0, 10.0, 15.0, 20.0]:
        rs = run_ib_ic_sobolev_test(ib0["val"].values, ib0["err"].values, n_ic0, w_lim=wl, gamma=1.0, sig_cap=1.0, n_grid=700)
        conv["sobolev_grid_and_wlim_convergence"].append({"scan": "w_lim", "n_grid": 700, "w_lim": wl, "E_desert": rs["E_desert"], "P0": rs["P_zero_desert"], "LRT_bim": rs["LRT_bim_vs_cont"]})
        print(f"  Sobolev conv w_lim={wl:4.0f}A | E[desert]={rs['E_desert']:.2f} (P0={rs['P_zero_desert']:.5f}) | LRT_bim={rs['LRT_bim_vs_cont']:.2f}")

    # F4: Limiting-case sanity checks (synthetic pure unimodal Gaussian vs separated bimodal Gaussian)
    rng_s = np.random.default_rng(123)
    x_uni = rng_s.normal(0.0, 1.0, size=100)
    x_bim = np.concatenate([rng_s.normal(-2.2, 0.5, size=50), rng_s.normal(2.2, 0.5, size=50)])
    conv["limiting_cases"] = {
        "synthetic_unimodal_N100": full_1d_modality_suite(x_uni, None, B=500, seed=123, run_sn_boot=False),
        "synthetic_bimodal_N100": full_1d_modality_suite(x_bim, None, B=500, seed=124, run_sn_boot=False),
    }
    print(f"  Limiting check: Uni p_dip={conv['limiting_cases']['synthetic_unimodal_N100']['p_dip']:.3f} p_LRT={conv['limiting_cases']['synthetic_unimodal_N100']['p_LRT_2v1']:.3f} | Bim p_dip={conv['limiting_cases']['synthetic_bimodal_N100']['p_dip']:.4f} p_LRT={conv['limiting_cases']['synthetic_bimodal_N100']['p_LRT_2v1']:.4f}")

    results["sections"]["F_convergence_and_checks"] = conv
    results["meta"]["runtime_sec"] = round(time.time() - t_start, 2)

    with open(args.out, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nDONE in {results['meta']['runtime_sec']}s -> wrote {args.out}")


if __name__ == "__main__":
    main()

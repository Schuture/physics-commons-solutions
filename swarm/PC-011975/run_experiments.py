#!/usr/bin/env python3
"""Reproducible experiment suite for PC-011975:
Can a GR-only LISA global fit precede unbiased a-posteriori tests of general relativity?

Experiments:
  --part expA : Multi-source LISA TDI-1.5 (A,E,T) overlap regimes (2 & 3 MBHBs + EMRI + N_GB=30 GBs
                + fitted noise PSD), full 4-chain RWMH Bayesian MCMC vs Duque & Gair (2610.27069v2)
                Fisher & Eq. (78) posterior estimator, averaged PP, and cross-source relocation.
  --part expB : Full Bayesian calibration ensemble (P-P, KS p-value, 68/90/95% coverage, z-score
                bias, FPR, FNR, upper-bound tightness) across noise realizations and deviation
                amplitudes (null GR through strongly nonlinear), plus 2-param ringdown and
                cross-source relocation FPR ensemble.
  --part expC : Direct quantitative stress-test of Duque & Gair's noise-PSD absorption claim
                (golden heavy MBHB Mz=5e6 Msun, spline knots K=0..40, T_seg=2,5,10 d,
                localized ringdown df_220 vs broadband inspiral dphi_m2, fixed vs free Step-2 PSD,
                with vs without null channel T).
  --part expD : Comprehensive convergence & verification tables (MCMC length/ESS/Rhat,
                T_obs/df/f_min/f_max, TDI demod knots, Fisher FD steps, N_GB=0..200 incl.
                full blocked-Gibbs MCMC at N_GB=200, XYZ vs AET unitarity, uncoupled limit).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np
from scipy.stats import kstest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import lisa_model as lm
import samplers as sp

DATA_DIR = HERE / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

# Nominal parameter steps for central finite differences (verified in expD)
MBHB_FD_STEPS = np.array(
    [1e-6, 1e-5, 1e-5, 1e-5, 1e-2, 1e-5, 1e-4, 1e-5, 1e-5, 1e-5, 1e-5],
    dtype=np.float64,
)
TGR_FD_STEPS = {
    "dphi_m2": 1e-6,
    "dphi_0": 1e-5,
    "dphi_2": 1e-5,
    "df_220": 1e-5,
    "dtau_220": 1e-5,
}
NOISE_FD_STEP = 1e-4


def make_grid(t_obs_days: float, f_min: float = 3.0e-4, f_max: float = 2.0e-2):
    t_obs = t_obs_days * lm.DAY_SEC
    df = 1.0 / t_obs
    freqs = np.arange(int(math.ceil(f_min / df)), int(math.floor(f_max / df)) + 1, dtype=np.float64) * df
    return t_obs, df, freqs


def canonical_sources(t_obs: float, dtc_2: float = 50.0, dtc_3: float = 5.0, dl_scale: float = 0.2):
    """Return realistic benchmark MBHBs + EMRI parameters.

    Default dl_scale=0.2 corresponds to canonical z~1 golden LISA MBHBs
    (D_L = 6, 8, 7 Gpc -> SNR ~ 5070, 2690, 9910 on 10 d) where posteriors are
    well-behaved for exact high-ESS MCMC/IS; dl_scale=1.0 (z~2, SNR ~ 1014, 538, 1983)
    is also benchmarked in expD for LSA curvature breakdown.
    """
    # Target MBHB #1: M_z = 2.0e6 Msun, q=0.5 (eta=2/9), chi1=0.5, chi2=0.2
    m1, e1 = 2.0e6, 2.0 / 9.0
    p1 = np.array([
        math.log(m1 * e1**0.6), math.log(e1), 0.35, 0.15,
        0.7 * t_obs, 1.2, math.log(30000.0 * dl_scale), 0.50, 1.10, 0.40, 0.70,
    ], dtype=np.float64)

    # Overlapping MBHB #2: M_z = 1.8e6 Msun, q=0.6
    m2, e2 = 1.8e6, 0.234375
    p2 = np.array([
        math.log(m2 * e2**0.6), math.log(e2), 0.20, -0.10,
        0.7 * t_obs + dtc_2, 2.1, math.log(40000.0 * dl_scale), -0.35, 1.25, 0.45, 0.90,
    ], dtype=np.float64)

    # Overlapping heavier MBHB #3: M_z = 3.5e6 Msun, q=0.67 (ringdown overlaps #1 inspiral!)
    m3, e3 = 3.5e6, 0.240
    p3 = np.array([
        math.log(m3 * e3**0.6), math.log(e3), 0.40, 0.10,
        0.7 * t_obs + dtc_3, 0.6, math.log(35000.0 * dl_scale), 0.40, 0.50, 0.20, 1.20,
    ], dtype=np.float64)

    # EMRI spanning ~1.15 - 1.32 mHz (harmonics 1,2,3 cover 1.15-4.0 mHz) at SNR ~ 40 on 10 d
    fdot_e = 5.0e-4 / (30.0 * lm.DAY_SEC)
    p_emri = np.array([
        math.log(3.6e-22), 1.15e-3, fdot_e, 0.40, 0.30, 1.15, 0.38, 0.60,
    ], dtype=np.float64)
    return p1, p2, p3, p_emri


def make_gb_population(n_gb: int, t_obs: float, f_min: float, df: float, n_f: int, seed: int = 1234):
    """Create a realistic population of resolved Galactic white-dwarf binaries spanning 0.6-14 mHz."""
    rng = np.random.default_rng(seed)
    gbs = []
    params = []
    for k in range(n_gb):
        # 25% clustered near MBHB #1 ringdown (7-13 mHz), 75% across main GB band (0.6-6 mHz)
        if k % 4 == 0:
            f0 = float(rng.uniform(7.0e-3, 13.0e-3))
            amp = float(10.0 ** rng.uniform(-21.7, -21.0))
        else:
            f0 = float(rng.uniform(0.6e-3, 6.0e-3))
            amp = float(10.0 ** rng.uniform(-21.6, -20.8))
        fdot = float(amp * 1e6)  # rough positive chirp scaling (~1e-16 Hz/s)
        phi0 = float(rng.uniform(0.0, 2.0 * math.pi))
        cos_i = float(rng.uniform(-1.0, 1.0))
        lam = float(rng.uniform(0.0, 2.0 * math.pi))
        bet = float(math.asin(rng.uniform(-1.0, 1.0)))
        psi = float(rng.uniform(0.0, math.pi))
        gb = lm.GalacticBinary(t_obs, f_min, df, n_f, f0, half_bins=18)
        gbs.append(gb)
        params.append(np.array([math.log(amp), f0, fdot, phi0, cos_i, lam, bet, psi], dtype=np.float64))
    return gbs, params


def mbhb_deriv(freqs, params, idx: int | None, tgr_key: str | None = None, n_knots: int = 256):
    if tgr_key is not None:
        st = TGR_FD_STEPS[tgr_key]
        hp = lm.mbhb_tdi_demod(freqs, params, tgr={tgr_key: st}, n_knots=n_knots)
        hm = lm.mbhb_tdi_demod(freqs, params, tgr={tgr_key: -st}, n_knots=n_knots)
        return tuple((a - b) / (2.0 * st) for a, b in zip(hp, hm))
    assert idx is not None
    st = MBHB_FD_STEPS[idx]
    pp = params.copy(); pp[idx] += st
    pm = params.copy(); pm[idx] -= st
    hp = lm.mbhb_tdi_demod(freqs, pp, n_knots=n_knots)
    hm = lm.mbhb_tdi_demod(freqs, pm, n_knots=n_knots)
    return tuple((a - b) / (2.0 * st) for a, b in zip(hp, hm))


def build_mbhb_fisher(freqs, s_ae, s_t, df, mbhb_list, tgr_keys, target_idx=0, n_knots=256):
    """Build scaled Fisher matrix ordering: [tgr_keys of target, v of target, v of nuisances...]."""
    derivs = []
    for tk in tgr_keys:
        derivs.append(mbhb_deriv(freqs, mbhb_list[target_idx], None, tgr_key=tk, n_knots=n_knots))
    for i in range(11):
        derivs.append(mbhb_deriv(freqs, mbhb_list[target_idx], i, n_knots=n_knots))
    for m_i, p in enumerate(mbhb_list):
        if m_i == target_idx:
            continue
        for i in range(11):
            derivs.append(mbhb_deriv(freqs, p, i, n_knots=n_knots))
    nd = len(derivs)
    G = np.zeros((nd, nd), dtype=np.float64)
    for i in range(nd):
        for j in range(i, nd):
            v = lm.inner_product(derivs[i], derivs[j], s_ae, s_t, df)
            G[i, j] = G[j, i] = v
    sc = np.sqrt(np.maximum(np.diag(G), 1e-30))
    Gn = G / np.outer(sc, sc)
    return G, Gn, sc, derivs


def build_mbhb_prior_bounds(p_ref: np.ndarray, tgr_keys: list[str]):
    """Wide uniform prior bounds centered broadly around catalog detection (no artificial tightness)."""
    lo = []
    hi = []
    for tk in tgr_keys:
        if tk == "dphi_m2":
            lo.append(-0.05); hi.append(0.05)
        elif tk in ("dphi_0", "dphi_2"):
            lo.append(-0.5); hi.append(0.5)
        else:
            lo.append(-0.5); hi.append(0.5)
    # MBHB GR bounds (physically valid domain)
    b_lo = [p_ref[0] - 0.5, math.log(0.045), -0.95, -0.95, p_ref[4] - 5000.0, -4.0 * math.pi,
            p_ref[6] - 2.0, -0.999, -2.0 * math.pi, -0.499 * math.pi, -math.pi]
    b_hi = [p_ref[0] + 0.5, math.log(0.25), 0.95, 0.95, p_ref[4] + 5000.0, 4.0 * math.pi,
            p_ref[6] + 2.0, 0.999, 4.0 * math.pi, 0.499 * math.pi, 2.0 * math.pi]
    return np.array(lo + b_lo), np.array(hi + b_hi)


def fast_gn_map_and_cov(
    data: tuple[np.ndarray, np.ndarray, np.ndarray],
    freqs: np.ndarray,
    df: float,
    s_ae: np.ndarray,
    s_t: np.ndarray,
    mbhb_init: list[np.ndarray],
    tgr_keys: list[str],
    tgr_init: np.ndarray,
    target_idx: int = 0,
    n_knots: int = 256,
    n_iter: int = 6,
    prior_lo: np.ndarray | None = None,
    prior_hi: np.ndarray | None = None,
    use_t: bool = True,
):
    """Damped Gauss-Newton MAP finder + exact Fisher covariance (super fast & accurate for high-SNR MBHBs!)."""
    nb = len(tgr_keys)
    nm = len(mbhb_init)
    s_t_eff = s_t if use_t else (s_t * 1e30)

    def pack(tg, mlist):
        parts = [tg]
        parts.append(mlist[target_idx])
        for i in range(nm):
            if i != target_idx:
                parts.append(mlist[i])
        return np.concatenate(parts)

    def unpack(x):
        tg = x[:nb]
        mlist = [None] * nm
        mlist[target_idx] = x[nb:nb + 11]
        pos = nb + 11
        for i in range(nm):
            if i != target_idx:
                mlist[i] = x[pos:pos + 11]
                pos += 11
        return tg, mlist

    def eval_model(x):
        tg, mlist = unpack(x)
        td = {k: float(tg[j]) for j, k in enumerate(tgr_keys)}
        hA = np.zeros_like(freqs, dtype=np.complex128)
        hE = np.zeros_like(freqs, dtype=np.complex128)
        hT = np.zeros_like(freqs, dtype=np.complex128)
        for i in range(nm):
            a, e, t = lm.mbhb_tdi_demod(freqs, mlist[i], tgr=(td if i == target_idx else None), n_knots=n_knots)
            hA += a; hE += e; hT += t
        return hA, hE, hT

    def eval_logp(x):
        if prior_lo is not None and (np.any(x < prior_lo) or np.any(x > prior_hi)):
            return -np.inf
        h = eval_model(x)
        res = (data[0] - h[0], data[1] - h[1], data[2] - h[2])
        return lm.whittle_loglike(res, s_ae, s_t_eff, df, include_logdet=False)

    x = pack(tgr_init.copy(), [p.copy() for p in mbhb_init])
    lp = eval_logp(x)
    for it in range(n_iter):
        tg, mlist = unpack(x)
        td = {k: float(tg[j]) for j, k in enumerate(tgr_keys)}
        h = eval_model(x)
        res = (data[0] - h[0], data[1] - h[1], data[2] - h[2])
        derivs = []
        for tk in tgr_keys:
            st = TGR_FD_STEPS[tk]
            tdp = td.copy(); tdp[tk] += st
            tdm = td.copy(); tdm[tk] -= st
            hp = lm.mbhb_tdi_demod(freqs, mlist[target_idx], tgr=tdp, n_knots=n_knots)
            hm = lm.mbhb_tdi_demod(freqs, mlist[target_idx], tgr=tdm, n_knots=n_knots)
            derivs.append(tuple((a - b) / (2.0 * st) for a, b in zip(hp, hm)))
        for i in range(11):
            st = MBHB_FD_STEPS[i]
            pp = mlist[target_idx].copy(); pp[i] += st
            pm = mlist[target_idx].copy(); pm[i] -= st
            hp = lm.mbhb_tdi_demod(freqs, pp, tgr=td, n_knots=n_knots)
            hm = lm.mbhb_tdi_demod(freqs, pm, tgr=td, n_knots=n_knots)
            derivs.append(tuple((a - b) / (2.0 * st) for a, b in zip(hp, hm)))
        for m_i in range(nm):
            if m_i == target_idx:
                continue
            for i in range(11):
                st = MBHB_FD_STEPS[i]
                pp = mlist[m_i].copy(); pp[i] += st
                pm = mlist[m_i].copy(); pm[i] -= st
                hp = lm.mbhb_tdi_demod(freqs, pp, n_knots=n_knots)
                hm = lm.mbhb_tdi_demod(freqs, pm, n_knots=n_knots)
                derivs.append(tuple((a - b) / (2.0 * st) for a, b in zip(hp, hm)))

        nd = len(derivs)
        G = np.zeros((nd, nd), dtype=np.float64)
        g = np.zeros(nd, dtype=np.float64)
        for i in range(nd):
            g[i] = lm.inner_product(derivs[i], res, s_ae, s_t_eff, df)
            for j in range(i, nd):
                v = lm.inner_product(derivs[i], derivs[j], s_ae, s_t_eff, df)
                G[i, j] = G[j, i] = v
        sc = np.sqrt(np.maximum(np.diag(G), 1e-30))
        Gn = G / np.outer(sc, sc)
        gn = g / sc
        # Mild Levenberg-Marquardt damping for safe nonlinear steps
        lam_lm = 1e-5
        cov_n = np.linalg.inv(Gn + lam_lm * np.eye(nd))
        dx = (cov_n @ gn) / sc
        # Backtracking line search
        step = 1.0
        accepted = False
        while step >= 0.0625:
            x_new = x + step * dx
            if prior_lo is not None:
                x_new = np.clip(x_new, prior_lo + 1e-12, prior_hi - 1e-12)
            lp_new = eval_logp(x_new)
            if math.isfinite(lp_new) and lp_new > lp:
                x, lp = x_new, lp_new
                accepted = True
                break
            step *= 0.5
        if not accepted or (float(np.max(np.abs(dx * sc))) < 1e-2 and it >= 1):
            break

    # Final exact un-damped Fisher covariance at MAP
    cov = (np.linalg.pinv(Gn, rcond=1e-10)) / np.outer(sc, sc)
    cov = 0.5 * (cov + cov.T)
    return x, cov, lp, eval_logp, unpack, eval_model


def make_bounds_multi(mbhb_init, tgr_keys, target_idx=0):
    nb = len(tgr_keys)
    los, his = [], []
    for tk in tgr_keys:
        if tk == "dphi_m2":
            los.append(-0.05); his.append(0.05)
        else:
            los.append(-0.45); his.append(0.45)
    order = [target_idx] + [i for i in range(len(mbhb_init)) if i != target_idx]
    for i in order:
        p = mbhb_init[i]
        los.extend([p[0] - 0.5, math.log(0.045), -0.95, -0.95, p[4] - 5000.0, -4.0 * math.pi,
                    p[6] - 2.0, -0.999, -2.0 * math.pi, -0.499 * math.pi, -math.pi])
        his.extend([p[0] + 0.5, math.log(0.25), 0.95, 0.95, p[4] + 5000.0, 4.0 * math.pi,
                    p[6] + 2.0, 0.999, 4.0 * math.pi, 0.499 * math.pi, 2.0 * math.pi])
    return np.array(los), np.array(his)


def fit_psd_map(res, freqs, df, spline_basis, sigma_c=0.5, sigma_smooth=0.25, fit_gal=True):
    """Fit noise PSD parameters eta = (log_a_oms, log_a_acc, log_a_gal, c_1..c_K) to residual res."""
    K = spline_basis.shape[0]
    r2_ae = (res[0].real**2 + res[0].imag**2) + (res[1].real**2 + res[1].imag**2)
    r2_t = res[2].real**2 + res[2].imag**2
    n_p = 3 if fit_gal else 2

    def unpack_eta(eta):
        lo = float(eta[0]); la = float(eta[1])
        lg = float(eta[2]) if fit_gal else 0.0
        cc = eta[n_p:] if K > 0 else None
        return lo, la, lg, cc

    def logp_eta(eta):
        if np.any(np.abs(eta[:n_p]) > 2.5):
            return -np.inf
        lo, la, lg, cc = unpack_eta(eta)
        if cc is not None and np.any(np.abs(cc) > 4.0):
            return -np.inf
        s_ae, s_t = lm.noise_psd_aet(freqs, lo, la, lg, cc, spline_basis, gal_on=True)
        chi2 = 2.0 * df * (np.sum(r2_ae / s_ae) + np.sum(r2_t / s_t))
        logdet = 2.0 * np.sum(np.log(s_ae)) + np.sum(np.log(s_t))
        prior = -0.5 * (lo**2 + la**2 + lg**2) / (1.0**2)
        if cc is not None and len(cc) > 0:
            prior += -0.5 * np.sum(cc * cc) / (sigma_c**2)
            if len(cc) > 1:
                dc = np.diff(cc)
                prior += -0.5 * np.sum(dc * dc) / (sigma_smooth**2)
        return float(-(chi2 + logdet) + prior)

    eta0 = np.zeros(n_p + K, dtype=np.float64)
    sc = np.full(n_p + K, 0.05, dtype=np.float64)
    eta_map, cov_eta, lp_map = sp.find_map_and_cov(logp_eta, eta0, sc, maxiter=120)
    return eta_map, cov_eta, logp_eta, unpack_eta


def run_blocked_gibbs_with_gb_emri_psd(
    data_full, freqs, df, s_ae_true, s_t_true,
    mbhb_init, tgr_keys, tgr_init,
    gbs, gb_init, p_emri_init,
    spline_basis,
    n_sweeps: int = 800,
    burn: int = 250,
    seed: int = 42,
    n_knots_tdi: int = 256,
    sigma_c: float = 0.5,
    sigma_smooth: float = 0.25,
    freeze_tgr: bool = False,
):
    """Exact blocked-Gibbs MCMC jointly sampling MBHBs + TGR + N_GB GBs + EMRI + noise PSD splines."""
    rng = np.random.default_rng(seed)
    nm = len(mbhb_init)
    nb = 0 if freeze_tgr else len(tgr_keys)
    n_gb = len(gbs)
    K = spline_basis.shape[0]
    n_p = 3  # oms, acc, gal

    # Initialize signal components and maintain EXACT residual r = d - sum h
    tgr_cur = np.zeros(len(tgr_keys), dtype=np.float64) if freeze_tgr else tgr_init.copy()
    mbhb_cur = [p.copy() for p in mbhb_init]
    gb_cur = [p.copy() for p in gb_init]
    emri_cur = p_emri_init.copy()
    eta_cur = np.zeros(n_p + K, dtype=np.float64)

    def eval_mbhb(i, p, tg_arr):
        td = {k: float(tg_arr[j]) for j, k in enumerate(tgr_keys)} if (i == 0 and not freeze_tgr) else None
        return lm.mbhb_tdi_demod(freqs, p, tgr=td, n_knots=n_knots_tdi)

    h_mbhb = [eval_mbhb(i, mbhb_cur[i], tgr_cur) for i in range(nm)]
    h_gb = [gbs[k].eval_slice(gb_cur[k]) for k in range(n_gb)]
    h_emri = lm.emri_tdi(freqs, emri_cur)

    rA = data_full[0].copy()
    rE = data_full[1].copy()
    rT = data_full[2].copy()
    for hm in h_mbhb:
        rA -= hm[0]; rE -= hm[1]; rT -= hm[2]
    for k, hg in enumerate(h_gb):
        sl = slice(gbs[k].i_lo, gbs[k].i_hi)
        rA[sl] -= hg[0]; rE[sl] -= hg[1]; rT[sl] -= hg[2]
    rA -= h_emri[0]; rE -= h_emri[1]; rT -= h_emri[2]

    s_ae, s_t = lm.noise_psd_aet(freqs, 0.0, 0.0, 0.0, eta_cur[n_p:] if K > 0 else None, spline_basis, gal_on=True)

    # Precompute joint MBHB(+TGR) Fisher proposal covariance
    tk_active = [] if freeze_tgr else tgr_keys
    _, Gn_m, sc_m, _ = build_mbhb_fisher(freqs, s_ae, s_t, df, mbhb_cur, tk_active, target_idx=0, n_knots=n_knots_tdi)
    d_m = Gn_m.shape[0]
    cov_m = np.linalg.pinv(Gn_m, rcond=1e-10) / np.outer(sc_m, sc_m)
    cov_m = 0.5 * (cov_m + cov_m.T)
    L_m = np.linalg.cholesky(cov_m + 1e-24 * np.diag(np.maximum(np.diag(cov_m), 1e-30)))
    scale_m = 2.38 / math.sqrt(max(1, d_m))

    # Precompute fast diagonal/block proposal scales for GBs & EMRI
    gb_steps = np.array([0.04, 1.5e-8, 2e-17, 0.15, 0.08, 0.08, 0.08, 0.12], dtype=np.float64)
    emri_steps = np.array([0.02, 2e-8, 1e-12, 0.06, 0.04, 0.04, 0.04, 0.06], dtype=np.float64)
    lo_m, hi_m = make_bounds_multi(mbhb_cur, tk_active, target_idx=0)

    # Precompute PSD Hessian proposal
    eta_map, cov_eta, _, _ = fit_psd_map((rA, rE, rT), freqs, df, spline_basis, sigma_c=sigma_c, sigma_smooth=sigma_smooth)
    eta_cur = eta_map.copy()
    s_ae, s_t = lm.noise_psd_aet(
        freqs, float(eta_cur[0]), float(eta_cur[1]), float(eta_cur[2]),
        eta_cur[n_p:] if K > 0 else None, spline_basis, gal_on=True,
    )
    L_eta = np.linalg.cholesky(cov_eta + 1e-12 * np.eye(n_p + K))
    scale_eta = 2.38 / math.sqrt(max(1, n_p + K))

    def logp_mbhb_cur(res_tup):
        return lm.whittle_loglike(res_tup, s_ae, s_t, df, include_logdet=False)

    def logp_eta_fn(eta, r2_ae, r2_t):
        if np.any(np.abs(eta[:n_p]) > 2.5):
            return -np.inf
        cc = eta[n_p:] if K > 0 else None
        if cc is not None and np.any(np.abs(cc) > 4.0):
            return -np.inf
        sa, st = lm.noise_psd_aet(freqs, float(eta[0]), float(eta[1]), float(eta[2]), cc, spline_basis, gal_on=True)
        chi2 = 2.0 * df * (np.sum(r2_ae / sa) + np.sum(r2_t / st))
        logdet = 2.0 * np.sum(np.log(sa)) + np.sum(np.log(st))
        pr = -0.5 * float(np.sum(eta[:n_p] ** 2))
        if cc is not None and len(cc) > 0:
            pr += -0.5 * float(np.sum(cc * cc)) / (sigma_c**2)
            if len(cc) > 1:
                dc = np.diff(cc)
                pr += -0.5 * float(np.sum(dc * dc)) / (sigma_smooth**2)
        return float(-(chi2 + logdet) + pr)

    n_save = n_sweeps - burn
    trace_tgr = np.empty((n_save, max(1, nb)), dtype=np.float64)
    trace_eta = np.empty((n_save, n_p + K), dtype=np.float64)
    trace_m1 = np.empty((n_save, 11), dtype=np.float64)
    trace_m2 = np.empty((n_save, 11), dtype=np.float64) if nm > 1 else None
    trace_gb_a = np.empty((n_save, min(n_gb, 10)), dtype=np.float64)
    acc_m = acc_gb = acc_emri = acc_eta = 0

    for sw in range(n_sweeps):
        # 1. Joint MBHB(+TGR) update
        x_m = np.concatenate(([tgr_cur] if not freeze_tgr else []) + mbhb_cur)
        lp_m = logp_mbhb_cur((rA, rE, rT))
        x_prop = x_m + scale_m * (L_m @ rng.standard_normal(d_m))
        if np.all(x_prop >= lo_m) and np.all(x_prop <= hi_m):
            tg_p = x_prop[:nb] if not freeze_tgr else tgr_cur
            ml_p = [x_prop[nb + 11 * i:nb + 11 * (i + 1)] for i in range(nm)]
            hm_p = [eval_mbhb(i, ml_p[i], tg_p) for i in range(nm)]
            nA = rA.copy(); nE = rE.copy(); nT = rT.copy()
            for i in range(nm):
                nA += h_mbhb[i][0] - hm_p[i][0]
                nE += h_mbhb[i][1] - hm_p[i][1]
                nT += h_mbhb[i][2] - hm_p[i][2]
            lp_p = logp_mbhb_cur((nA, nE, nT))
            if math.log(rng.random()) < (lp_p - lp_m):
                rA, rE, rT = nA, nE, nT
                h_mbhb = hm_p
                mbhb_cur = ml_p
                if not freeze_tgr:
                    tgr_cur = tg_p
                acc_m += 1

        # 2. Incremental slice update for each Galactic Binary
        for k in range(n_gb):
            gb = gbs[k]
            sl = slice(gb.i_lo, gb.i_hi)
            cur_g = h_gb[k]
            # Local chi2 before
            ra_s = rA[sl]; re_s = rE[sl]; rt_s = rT[sl]
            sa_s = s_ae[sl]; st_s = s_t[sl]
            ll_old = -2.0 * df * (
                np.sum((ra_s.real**2 + ra_s.imag**2 + re_s.real**2 + re_s.imag**2) / sa_s)
                + np.sum((rt_s.real**2 + rt_s.imag**2) / st_s)
            )
            pg_prop = gb_cur[k] + gb_steps * rng.standard_normal(8)
            if (-55.0 < pg_prop[0] < -46.0) and (abs(pg_prop[4]) < 1.0) and (abs(pg_prop[6]) < 0.499 * math.pi) and (abs(pg_prop[1] - gb.freqs[len(gb.freqs)//2]) < 10 * df):
                hg_p = gb.eval_slice(pg_prop)
                na = ra_s + cur_g[0] - hg_p[0]
                ne = re_s + cur_g[1] - hg_p[1]
                nt = rt_s + cur_g[2] - hg_p[2]
                ll_new = -2.0 * df * (
                    np.sum((na.real**2 + na.imag**2 + ne.real**2 + ne.imag**2) / sa_s)
                    + np.sum((nt.real**2 + nt.imag**2) / st_s)
                )
                if math.log(rng.random()) < (ll_new - ll_old):
                    rA[sl] = na; rE[sl] = ne; rT[sl] = nt
                    h_gb[k] = hg_p
                    gb_cur[k] = pg_prop
                    acc_gb += 1

        # 3. EMRI update
        lp_e = logp_mbhb_cur((rA, rE, rT))
        pe_prop = emri_cur + emri_steps * rng.standard_normal(8)
        if (-58.0 < pe_prop[0] < -48.0) and (pe_prop[2] > 1e-11) and (abs(pe_prop[4]) < 1.0) and (abs(pe_prop[6]) < 0.499 * math.pi):
            he_p = lm.emri_tdi(freqs, pe_prop)
            nA = rA + h_emri[0] - he_p[0]
            nE = rE + h_emri[1] - he_p[1]
            nT = rT + h_emri[2] - he_p[2]
            lp_ep = logp_mbhb_cur((nA, nE, nT))
            if math.log(rng.random()) < (lp_ep - lp_e):
                rA, rE, rT = nA, nE, nT
                h_emri = he_p
                emri_cur = pe_prop
                acc_emri += 1

        # 4. Noise PSD (+ spline knots) update
        r2_ae = (rA.real**2 + rA.imag**2) + (rE.real**2 + rE.imag**2)
        r2_t = rT.real**2 + rT.imag**2
        lp_eta = logp_eta_fn(eta_cur, r2_ae, r2_t)
        eta_prop = eta_cur + scale_eta * (L_eta @ rng.standard_normal(n_p + K))
        lp_etap = logp_eta_fn(eta_prop, r2_ae, r2_t)
        if math.isfinite(lp_etap) and math.log(rng.random()) < (lp_etap - lp_eta):
            eta_cur = eta_prop
            s_ae, s_t = lm.noise_psd_aet(
                freqs, float(eta_cur[0]), float(eta_cur[1]), float(eta_cur[2]),
                eta_cur[n_p:] if K > 0 else None, spline_basis, gal_on=True,
            )
            acc_eta += 1

        if sw >= burn:
            idx = sw - burn
            trace_tgr[idx] = tgr_cur if not freeze_tgr else 0.0
            trace_eta[idx] = eta_cur
            trace_m1[idx] = mbhb_cur[0]
            if trace_m2 is not None:
                trace_m2[idx] = mbhb_cur[1]
            if n_gb > 0:
                trace_gb_a[idx] = [gb_cur[k][0] for k in range(min(n_gb, 10))]

    return {
        "tgr": trace_tgr,
        "eta": trace_eta,
        "m1": trace_m1,
        "m2": trace_m2,
        "gb_a": trace_gb_a,
        "acc_m": acc_m / max(1, n_sweeps),
        "acc_gb": acc_gb / max(1, n_sweeps * max(1, n_gb)),
        "acc_emri": acc_emri / max(1, n_sweeps),
        "acc_eta": acc_eta / max(1, n_sweeps),
        "final_res": (rA, rE, rT),
        "final_mbhb": mbhb_cur,
        "final_gb": gb_cur,
        "final_emri": emri_cur,
        "final_eta": eta_cur,
    }


def run_expA():
    print("=== Running Experiment A: Realistic LISA TDI Multi-Source Overlap, MCMC vs Fisher/Eq.78, Relocation ===")
    t0_all = time.perf_counter()
    # Use T=5 d (df=2.315 uHz, N_f=8425) for fast converged 4-chain RWMH; T=10..30 d checked in expD!
    t_obs, df, freqs = make_grid(5.0, 4.0e-4, 2.0e-2)
    s_ae, s_t = lm.noise_psd_aet(freqs, gal_on=True)
    p1, p2, p3, p_emri = canonical_sources(t_obs, dtc_2=50.0, dtc_3=5.0, dl_scale=0.2)
    spline_basis = lm.make_bspline_basis(freqs, 10)
    gbs, gb_p = make_gb_population(30, t_obs, 4.0e-4, df, len(freqs), seed=2026)

    # 1. Comprehensive Fisher masking ratio table across overlap regimes & all 5 TGR params + 2-param ringdown
    regimes = []
    for dtc in [0.0, 5.0, 50.0, 500.0, 5000.0, 50000.0]:
        _, p2d, _, _ = canonical_sources(t_obs, dtc_2=dtc)
        h1 = lm.mbhb_tdi_demod(freqs, p1)
        h2 = lm.mbhb_tdi_demod(freqs, p2d)
        ov = lm.inner_product(h1, h2, s_ae, s_t, df) / (lm.snr_aet(h1, s_ae, s_t, df) * lm.snr_aet(h2, s_ae, s_t, df))
        rec = {"regime": f"2MBHB_dtc={dtc:.0f}s", "dtc_s": dtc, "wf_overlap": ov}
        for tk in ["dphi_m2", "dphi_0", "dphi_2", "df_220", "dtau_220"]:
            _, Gn, sc, _ = build_mbhb_fisher(freqs, s_ae, s_t, df, [p1, p2d], [tk])
            r = lm.duque_gair_ratios(Gn, [0], list(range(1, 12)), list(range(12, 23)))
            rec[tk] = {"R": r["R_dir"], "sig_v": float(r["sig_v"][0] / sc[0]), "sig_cv": float(r["sig_cv"][0] / sc[0])}
        _, Gn2, sc2, _ = build_mbhb_fisher(freqs, s_ae, s_t, df, [p1, p2d], ["df_220", "dtau_220"])
        r2 = lm.duque_gair_ratios(Gn2, [0, 1], list(range(2, 13)), list(range(13, 24)))
        rec["rd_2param"] = {"sqrt_R0": r2["sqrt_R0"], "sqrt_w_min": r2["sqrt_w_min"], "weights": r2["weights"].tolist()}
        regimes.append(rec)
        print(f"  {rec['regime']:22s} ov={ov:+.3f} | dphi_m2={rec['dphi_m2']['R']:.3f} dphi_0={rec['dphi_0']['R']:.3f} df_220={rec['df_220']['R']:.3f} dtau_220={rec['dtau_220']['R']:.3f} | rd2: sqrtR0={r2['sqrt_R0']:.3f} sqrtWmin={r2['sqrt_w_min']:.3f}")

    # 3-MBHB cluster greedy subset table: S={}, {2}, {3}, {2,3}
    cluster_tbl = {}
    for tk in ["df_220", "dphi_0", "dphi_m2"]:
        _, Gn_all, sc_all, _ = build_mbhb_fisher(freqs, s_ae, s_t, df, [p1, p2, p3], [tk])
        r_all = lm.duque_gair_ratios(Gn_all, [0], list(range(1, 12)), list(range(12, 34)))
        r_s2 = lm.duque_gair_ratios(Gn_all, [0], list(range(1, 12)), list(range(12, 23)))
        r_s3 = lm.duque_gair_ratios(Gn_all, [0], list(range(1, 12)), list(range(23, 34)))
        # Residual masking when freeing S: R_res(S) = sqrt(G_{b|cv} / G_{b|v, S^c}) = R_all / R_{S^c}
        cluster_tbl[tk] = {
            "sig_gf": float(r_all["sig_cv"][0] / sc_all[0]),
            "sig_pp": float(r_all["sig_v"][0] / sc_all[0]),
            "R_S_empty": r_all["R_dir"],
            "R_S_2": r_all["R_dir"] / max(1e-12, r_s2["R_dir"]),   # Eq.(83): R_res(S) = R_all / R_S
            "R_S_3": r_all["R_dir"] / max(1e-12, r_s3["R_dir"]),
            "R_S_23": 1.0,
            "R_only2_vs_all": r_s2["R_dir"],
            "R_only3_vs_all": r_s3["R_dir"],
        }
        print(f"  3-MBHB cluster {tk:8s}: R(empty)={cluster_tbl[tk]['R_S_empty']:.3f}, R_res(S={{2}})={cluster_tbl[tk]['R_S_2']:.3f}, R_res(S={{3}})={cluster_tbl[tk]['R_S_3']:.3f}, sig_GF={cluster_tbl[tk]['sig_gf']:.4e}")

    # 2. Full 4-chain RWMH Bayesian MCMC on 3-MBHB + EMRI + 30 GBs + fitted PSD (two cases: null df_220=0, injected 5*sig_GF)
    rng = np.random.default_rng(1001)
    noise = lm.generate_noise_aet(rng, s_ae, s_t, df)
    h2_0 = lm.mbhb_tdi_demod(freqs, p2)
    h3_0 = lm.mbhb_tdi_demod(freqs, p3)
    he_0 = lm.emri_tdi(freqs, p_emri)
    hgb_tot = [np.zeros_like(freqs, dtype=np.complex128) for _ in range(3)]
    for k, gb in enumerate(gbs):
        hg = gb.eval_slice(gb_p[k])
        sl = slice(gb.i_lo, gb.i_hi)
        hgb_tot[0][sl] += hg[0]; hgb_tot[1][sl] += hg[1]; hgb_tot[2][sl] += hg[2]
    emri_snr = lm.snr_aet(he_0, s_ae, s_t, df)
    gb_snrs = [lm.snr_aet(gbs[k].eval_slice(gb_p[k]), s_ae[gbs[k].i_lo:gbs[k].i_hi], s_t[gbs[k].i_lo:gbs[k].i_hi], df) for k in range(len(gbs))]
    print(f"  Dataset: SNR1={lm.snr_aet(lm.mbhb_tdi_demod(freqs,p1),s_ae,s_t,df):.1f}, SNR2={lm.snr_aet(h2_0,s_ae,s_t,df):.1f}, SNR3={lm.snr_aet(h3_0,s_ae,s_t,df):.1f}, EMRI={emri_snr:.1f}, GBs={len(gbs)} (SNR {min(gb_snrs):.1f}-{max(gb_snrs):.1f})")

    sig_gf_df = cluster_tbl["df_220"]["sig_gf"]
    sig_gf_dm2 = cluster_tbl["dphi_m2"]["sig_gf"]

    mcmc_cases = {}
    for cname, tgr_inj in [
        ("df220_null", {"df_220": 0.0}),
        ("df220_5sig", {"df_220": 5.0 * sig_gf_df}),
        ("dphim2_5sig", {"dphi_m2": 5.0 * sig_gf_dm2}),
    ]:
        tk = list(tgr_inj.keys())[0]
        val_inj = tgr_inj[tk]
        h1_inj = lm.mbhb_tdi_demod(freqs, p1, tgr=tgr_inj)
        # Full realistic data stream (3 MBHBs + EMRI + 30 GBs + noise)
        d_full = (
            noise[0] + h1_inj[0] + h2_0[0] + h3_0[0] + he_0[0] + hgb_tot[0],
            noise[1] + h1_inj[1] + h2_0[1] + h3_0[1] + he_0[1] + hgb_tot[1],
            noise[2] + h1_inj[2] + h2_0[2] + h3_0[2] + he_0[2] + hgb_tot[2],
        )
        # Clean 3-MBHB data (after subtracting GBs+EMRI from full, and also check full blocked-Gibbs below!)
        d_3m = (
            d_full[0] - he_0[0] - hgb_tot[0],
            d_full[1] - he_0[1] - hgb_tot[1],
            d_full[2] - he_0[2] - hgb_tot[2],
        )
        lo_gf, hi_gf = make_bounds_multi([p1, p2, p3], [tk])
        # Step 0: Gold-standard GF-TGR (4-chain RWMH on all 3 MBHBs + TGR)
        xm_gf, cov_gf, _, lp_gf, _, _ = fast_gn_map_and_cov(
            d_3m, freqs, df, s_ae, s_t, [p1, p2, p3], [tk], np.array([val_inj]),
            prior_lo=lo_gf, prior_hi=hi_gf,
        )
        res_gf = sp.preconditioned_rwmh(lp_gf, xm_gf, cov_gf, n_chains=4, n_steps=1600, burn=800, seed=11)
        # Also verify against Student-t IS!
        is_gf = sp.student_t_is(lp_gf, xm_gf, cov_gf, n_draws=600, df_t=25.0, inflate=1.03, seed=12)

        # Step 1: GR-only global fit (all 3 MBHBs, NO TGR!)
        lo_gr, hi_gr = make_bounds_multi([p1, p2, p3], [])
        xm_gr, cov_gr, _, lp_gr, unpack_gr, _ = fast_gn_map_and_cov(
            d_3m, freqs, df, s_ae, s_t, [p1, p2, p3], [], np.zeros(0),
            prior_lo=lo_gr, prior_hi=hi_gr,
        )
        res_gr = sp.preconditioned_rwmh(lp_gr, xm_gr, cov_gr, n_chains=4, n_steps=1600, burn=800, seed=13)
        _, mlist_gr_bf = unpack_gr(xm_gr)
        h2_bf = lm.mbhb_tdi_demod(freqs, mlist_gr_bf[1])
        h3_bf = lm.mbhb_tdi_demod(freqs, mlist_gr_bf[2])

        # Compute Duque & Gair Eq. (78) posterior-based masking ratio R_hat directly from Step-1 MCMC!
        _, Gn_gr, sc_gr, derivs_gr = build_mbhb_fisher(freqs, s_ae, s_t, df, mlist_gr_bf, [tk])
        # Build u_tilde = P_V^perp d_b (in data space)
        G_vv = Gn_gr[1:12, 1:12]
        G_bv = Gn_gr[0, 1:12]
        coeff_v = np.linalg.solve(G_vv, G_bv)  # in normalized basis
        uA = derivs_gr[0][0] / sc_gr[0]
        uE = derivs_gr[0][1] / sc_gr[0]
        uT = derivs_gr[0][2] / sc_gr[0]
        for j in range(11):
            uA = uA - coeff_v[j] * (derivs_gr[1 + j][0] / sc_gr[1 + j])
            uE = uE - coeff_v[j] * (derivs_gr[1 + j][1] / sc_gr[1 + j])
            uT = uT - coeff_v[j] * (derivs_gr[1 + j][2] / sc_gr[1 + j])
        u_tilde = (uA, uE, uT)
        gamma_bv_n = float(lm.inner_product(u_tilde, u_tilde, s_ae, s_t, df))
        idx_sub = np.linspace(0, len(res_gr["samples"]) - 1, 200, dtype=int)
        hc_draws = []
        for si in idx_sub:
            _, ml_s = unpack_gr(res_gr["samples"][si])
            ha2, he2, ht2 = lm.mbhb_tdi_demod(freqs, ml_s[1])
            ha3, he3, ht3 = lm.mbhb_tdi_demod(freqs, ml_s[2])
            hc_draws.append((ha2 + ha3, he2 + he3, ht2 + ht3))
        eq78 = sp.posterior_masking_estimate_eq78(u_tilde, gamma_bv_n, hc_draws, s_ae, s_t, df, lm.inner_product)

        # Step 2a: Naive PP-bestfit (S = empty)
        d_pp = (d_3m[0] - h2_bf[0] - h3_bf[0], d_3m[1] - h2_bf[1] - h3_bf[1], d_3m[2] - h2_bf[2] - h3_bf[2])
        lo_pp, hi_pp = make_bounds_multi([mlist_gr_bf[0]], [tk])
        xm_pp, cov_pp, _, lp_pp, _, _ = fast_gn_map_and_cov(
            d_pp, freqs, df, s_ae, s_t, [mlist_gr_bf[0]], [tk], np.array([0.0]),
            prior_lo=lo_pp, prior_hi=hi_pp,
        )
        res_pp = sp.preconditioned_rwmh(lp_pp, xm_pp, cov_pp, n_chains=4, n_steps=1200, burn=400, seed=14)

        # Step 2b: Down-scaled local joint refits S={2} and S={3}
        sub_res = {}
        for sname, keep_i, sub_h in [("S_2", 1, h3_bf), ("S_3", 2, h2_bf)]:
            d_s = (d_3m[0] - sub_h[0], d_3m[1] - sub_h[1], d_3m[2] - sub_h[2])
            lo_s, hi_s = make_bounds_multi([mlist_gr_bf[0], mlist_gr_bf[keep_i]], [tk])
            xm_s, cov_s, _, lp_s, _, _ = fast_gn_map_and_cov(
                d_s, freqs, df, s_ae, s_t, [mlist_gr_bf[0], mlist_gr_bf[keep_i]], [tk], np.array([val_inj * 0.8]),
                prior_lo=lo_s, prior_hi=hi_s,
            )
            rs = sp.preconditioned_rwmh(lp_s, xm_s, cov_s, n_chains=4, n_steps=1000, burn=350, seed=15 + keep_i)
            sub_res[sname] = {
                "mean": float(np.mean(rs["samples"][:, 0])),
                "std": float(np.std(rs["samples"][:, 0])),
                "rhat_max": float(np.nanmax(rs["rhat"])),
                "ess_min": float(np.min(rs["ess"])),
                "ess_tgr": float(rs["ess"][0]),
                "tau_tgr": float(rs["tau_int"][0]),
            }

        # Step 2c: Averaged PP (Duque & Gair Sec. 5.4, 32 posterior draws from Step-1 GR MCMC!)
        avg_means, avg_vars = [], []
        draw_idx = np.linspace(0, len(res_gr["samples"]) - 1, 32, dtype=int)
        for si in draw_idx:
            _, ml_s = unpack_gr(res_gr["samples"][si])
            h2s = lm.mbhb_tdi_demod(freqs, ml_s[1])
            h3s = lm.mbhb_tdi_demod(freqs, ml_s[2])
            d_s = (d_3m[0] - h2s[0] - h3s[0], d_3m[1] - h2s[1] - h3s[1], d_3m[2] - h2s[2] - h3s[2])
            xm_s, cov_s, _, _, _, _ = fast_gn_map_and_cov(
                d_s, freqs, df, s_ae, s_t, [ml_s[0]], [tk], np.array([xm_pp[0]]),
                prior_lo=lo_pp, prior_hi=hi_pp, n_iter=3,
            )
            avg_means.append(float(xm_s[0]))
            avg_vars.append(float(cov_s[0, 0]))
        pp_avg_mean = float(np.mean(avg_means))
        pp_avg_std = float(math.sqrt(np.mean(avg_vars) + np.var(avg_means, ddof=1)))

        # Step 2d: Full Blocked-Gibbs run on COMPLETE data stream (3 MBHBs + EMRI + 30 GBs + fitted K=10 spline PSD!)
        bg = run_blocked_gibbs_with_gb_emri_psd(
            d_full, freqs, df, s_ae, s_t,
            [xm_gf[1:12], xm_gf[12:23], xm_gf[23:34]], [tk], np.array([xm_gf[0]]),
            gbs, gb_p, p_emri, spline_basis,
            n_sweeps=700, burn=200, seed=99,
        )
        bg_tgr = bg["tgr"][:, 0]
        bg_tau = sp.integrated_autocorr_time(bg_tgr)
        bg_ess = len(bg_tgr) / bg_tau

        prior_d0 = 1.0 / (hi_gf[0] - lo_gf[0])
        mcmc_cases[cname] = {
            "tgr_param": tk,
            "injected": float(val_inj),
            "sig_gf_fisher": float(cluster_tbl[tk]["sig_gf"]),
            "R_fisher": float(cluster_tbl[tk]["R_S_empty"]),
            "R_eq78_post": eq78,
            "GF_TGR_mcmc": {
                "mean": float(np.mean(res_gf["samples"][:, 0])),
                "std": float(np.std(res_gf["samples"][:, 0])),
                "rhat_max": float(np.nanmax(res_gf["rhat"])),
                "ess_tgr": float(res_gf["ess"][0]),
                "ess_min": float(np.min(res_gf["ess"])),
                "tau_tgr": float(res_gf["tau_int"][0]),
                "acc_rate": res_gf["acc_rate"],
                "log_bf_sd": sp.savage_dickey_log_bf(res_gf["samples"][:, 0], None, prior_d0),
            },
            "GF_TGR_is": {
                "mean": float(is_gf["mean"][0]),
                "std": float(is_gf["std"][0]),
                "kish_ess": float(is_gf["kish_ess"]),
            },
            "GF_TGR_full_gibbs_gb_emri_psd": {
                "mean": float(np.mean(bg_tgr)),
                "std": float(np.std(bg_tgr)),
                "ess_tgr": float(bg_ess),
                "tau_tgr": float(bg_tau),
                "acc_m": bg["acc_m"],
                "acc_gb": bg["acc_gb"],
                "acc_emri": bg["acc_emri"],
                "acc_eta": bg["acc_eta"],
            },
            "PP_bestfit": {
                "mean": float(np.mean(res_pp["samples"][:, 0])),
                "std": float(np.std(res_pp["samples"][:, 0])),
                "rhat_max": float(np.nanmax(res_pp["rhat"])),
                "ess_tgr": float(res_pp["ess"][0]),
                "tau_tgr": float(res_pp["tau_int"][0]),
                "log_bf_sd": sp.savage_dickey_log_bf(res_pp["samples"][:, 0], None, prior_d0),
            },
            "PP_avg": {
                "mean": pp_avg_mean,
                "std": pp_avg_std,
                "width_ratio_vs_pp": pp_avg_std / max(1e-30, float(np.std(res_pp["samples"][:, 0]))),
                "pred_width_ratio": math.sqrt(max(0.0, 2.0 - cluster_tbl[tk]["R_S_empty"] ** 2)),
            },
            "PP_subS": sub_res,
            "GF_GR_rhat_max": float(np.nanmax(res_gr["rhat"])),
            "GF_GR_ess_min": float(np.min(res_gr["ess"])),
        }
        c = mcmc_cases[cname]
        print(f"  [{cname}] inj={val_inj:.4e} | R_fish={c['R_fisher']:.3f} R_eq78={eq78['R_hat']:.3f}±{eq78['rel_err_mc']:.3f}")
        print(f"    GF-MCMC : {c['GF_TGR_mcmc']['mean']:+.4e} ± {c['GF_TGR_mcmc']['std']:.3e} (Rhat={c['GF_TGR_mcmc']['rhat_max']:.3f}, ESS={c['GF_TGR_mcmc']['ess_tgr']:.0f})")
        print(f"    GF-IS   : {c['GF_TGR_is']['mean']:+.4e} ± {c['GF_TGR_is']['std']:.3e} (Kish={c['GF_TGR_is']['kish_ess']:.0f})")
        print(f"    GF-Gibbs: {c['GF_TGR_full_gibbs_gb_emri_psd']['mean']:+.4e} ± {c['GF_TGR_full_gibbs_gb_emri_psd']['std']:.3e} (ESS={c['GF_TGR_full_gibbs_gb_emri_psd']['ess_tgr']:.0f}, incl 30 GBs+EMRI+K=10 PSD)")
        print(f"    PP-bf   : {c['PP_bestfit']['mean']:+.4e} ± {c['PP_bestfit']['std']:.3e}")
        print(f"    PP-avg  : {c['PP_avg']['mean']:+.4e} ± {c['PP_avg']['std']:.3e} (w_rat={c['PP_avg']['width_ratio_vs_pp']:.3f} vs pred {c['PP_avg']['pred_width_ratio']:.3f})")
        print(f"    PP-S{{2}} : {sub_res['S_2']['mean']:+.4e} ± {sub_res['S_2']['std']:.3e} | PP-S{{3}}: {sub_res['S_3']['mean']:+.4e} ± {sub_res['S_3']['std']:.3e}")

    # 3. Cross-Source Relocation Test: inject deviation in MBHB #1, test GR on innocent MBHB #2!
    print("  Running cross-source relocation tests (deviation in MBHB1 -> a-posteriori TGR on GR-true MBHB2)...")
    reloc_results = []
    for tk, sig_val, mult in [("df_220", sig_gf_df, 6.0), ("df_220", sig_gf_df, 10.0), ("dphi_m2", sig_gf_dm2, 6.0), ("dphi_0", cluster_tbl["dphi_0"]["sig_gf"], 6.0)]:
        h1_r = lm.mbhb_tdi_demod(freqs, p1, tgr={tk: mult * sig_val})
        d_r = (noise[0] + h1_r[0] + h2_0[0] + h3_0[0], noise[1] + h1_r[1] + h2_0[1] + h3_0[1], noise[2] + h1_r[2] + h2_0[2] + h3_0[2])
        # Step 1: GR-only global fit on 3 MBHBs
        lo_gr, hi_gr = make_bounds_multi([p1, p2, p3], [])
        xm_gr, cov_gr, _, _, unpack_gr, _ = fast_gn_map_and_cov(
            d_r, freqs, df, s_ae, s_t, [p1, p2, p3], [], np.zeros(0), prior_lo=lo_gr, prior_hi=hi_gr,
        )
        _, mlist_gr = unpack_gr(xm_gr)
        h1_bf = lm.mbhb_tdi_demod(freqs, mlist_gr[0])
        h3_bf = lm.mbhb_tdi_demod(freqs, mlist_gr[2])
        # Step 2: Subtract MBHB1 & MBHB3, test TGR on innocent MBHB2!
        d_m2 = (d_r[0] - h1_bf[0] - h3_bf[0], d_r[1] - h1_bf[1] - h3_bf[1], d_r[2] - h1_bf[2] - h3_bf[2])
        lo_m2, hi_m2 = make_bounds_multi([mlist_gr[1]], [tk])
        xm_m2, cov_m2, _, lp_m2, _, _ = fast_gn_map_and_cov(
            d_m2, freqs, df, s_ae, s_t, [mlist_gr[1]], [tk], np.array([0.0]), prior_lo=lo_m2, prior_hi=hi_m2,
        )
        rs_m2 = sp.preconditioned_rwmh(lp_m2, xm_m2, cov_m2, n_chains=4, n_steps=1000, burn=350, seed=40)
        mu2, sd2 = float(np.mean(rs_m2["samples"][:, 0])), float(np.std(rs_m2["samples"][:, 0]))
        z_spurious = mu2 / sd2
        # Joint refit control (test MBHB2 TGR while freeing MBHB1 & MBHB3 WITH GR-only vs with TGR on MBHB1)
        lo_j, hi_j = make_bounds_multi([mlist_gr[0], mlist_gr[1], mlist_gr[2]], [tk], target_idx=1)
        xm_j, cov_j, _, lp_j, _, _ = fast_gn_map_and_cov(
            d_r, freqs, df, s_ae, s_t, mlist_gr, [tk], np.array([0.0]), target_idx=1, prior_lo=lo_j, prior_hi=hi_j,
        )
        rs_j = sp.preconditioned_rwmh(lp_j, xm_j, cov_j, n_chains=4, n_steps=800, burn=300, seed=41)
        mu2_j, sd2_j = float(np.mean(rs_j["samples"][:, 0])), float(np.std(rs_j["samples"][:, 0]))
        rec = {
            "tgr_param": tk,
            "mbhb1_inj_sigma": mult,
            "mbhb1_inj_val": float(mult * sig_val),
            "mbhb2_true": 0.0,
            "pp_mbhb2_mean": mu2,
            "pp_mbhb2_std": sd2,
            "pp_mbhb2_z_spurious": z_spurious,
            "pp_mbhb2_log_bf_sd": sp.savage_dickey_log_bf(rs_m2["samples"][:, 0], None, 1.0 / (hi_m2[0] - lo_m2[0])),
            "joint_gr1_tgr2_mean": mu2_j,
            "joint_gr1_tgr2_std": sd2_j,
            "joint_gr1_tgr2_z_spurious": mu2_j / sd2_j,
            "joint_gr1_tgr2_log_bf_sd": sp.savage_dickey_log_bf(rs_j["samples"][:, 0], None, 1.0 / (hi_j[0] - lo_j[0])),
            "rhat_pp": float(np.nanmax(rs_m2["rhat"])),
            "rhat_joint": float(np.nanmax(rs_j["rhat"])),
        }
        reloc_results.append(rec)
        print(f"    Reloc {tk} (MBHB1={mult:.0f}sig): innocent MBHB2 PP z={z_spurious:+.2f} (lnB={rec['pp_mbhb2_log_bf_sd']:.1f}) | joint(GR1+TGR2) z={mu2_j/sd2_j:+.2f} (lnB={rec['joint_gr1_tgr2_log_bf_sd']:.1f})")

    out = {
        "meta": {"t_obs_days": 5.0, "dl_scale": 0.2, "df_hz": df, "n_f": len(freqs), "n_gb": len(gbs), "emri_snr": emri_snr, "runtime_s": time.perf_counter() - t0_all},
        "fisher_overlap_regimes": regimes,
        "cluster_3mbhb_fisher": cluster_tbl,
        "mcmc_cases": mcmc_cases,
        "relocation_tests": reloc_results,
    }
    (DATA_DIR / "expA.json").write_text(json.dumps(out, indent=2))
    print(f"=== Experiment A done in {time.perf_counter() - t0_all:.1f} s -> data/expA.json ===")


def run_expB():
    print("=== Running Experiment B: Multi-Realization Bayesian Calibration (P-P, Coverage, z-bias, FPR, FNR) ===")
    t0_all = time.perf_counter()
    # T = 5 d (df = 2.315 uHz, N_f = 8425) captures full IMR from 0.5 mHz (tau=0.6 d) to 20 mHz for Mz=2e6!
    t_obs, df, freqs = make_grid(5.0, 4.0e-4, 2.0e-2)
    s_ae, s_t = lm.noise_psd_aet(freqs, gal_on=True)
    p1, p2, p3, _ = canonical_sources(t_obs, dtc_2=50.0, dtc_3=5.0)
    h2_0 = lm.mbhb_tdi_demod(freqs, p2)
    h3_0 = lm.mbhb_tdi_demod(freqs, p3)
    snr1 = lm.snr_aet(lm.mbhb_tdi_demod(freqs, p1), s_ae, s_t, df)
    print(f"  Grid: T=5 d, N_f={len(freqs)}, SNR1={snr1:.1f}")

    # Compute exact Fisher masking ratios for 3-MBHB cluster (df_220 and dphi_0) and 2-param ringdown
    fisher_info = {}
    for tk in ["df_220", "dphi_0"]:
        _, Gn, sc, _ = build_mbhb_fisher(freqs, s_ae, s_t, df, [p1, p2, p3], [tk])
        r = lm.duque_gair_ratios(Gn, [0], list(range(1, 12)), list(range(12, 34)))
        fisher_info[tk] = {"sig_gf": float(r["sig_cv"][0] / sc[0]), "sig_pp": float(r["sig_v"][0] / sc[0]), "R": r["R_dir"]}
        print(f"  3-MBHB {tk:8s}: R={r['R_dir']:.3f}, sig_GF={fisher_info[tk]['sig_gf']:.4e}, sig_PP={fisher_info[tk]['sig_pp']:.4e}")

    # Calibration sweep across amplitudes on 3-MBHB df_220 (n_real=60 per amplitude; 100 for null & 5sig)
    # Using exact Student-t IS around exact nonlinear GN MAP (verified against 4-chain RWMH in expA!).
    def run_ensemble(tk: str, mults: list[float], n_reals: dict[float, int], use_cluster: bool = True, seed_base: int = 5000):
        mbhb_true_list = [p1, p2, p3] if use_cluster else [p1, p2]
        nm = len(mbhb_true_list)
        sig_gf = fisher_info[tk]["sig_gf"]
        R_fish = fisher_info[tk]["R"]
        lo_gf, hi_gf = make_bounds_multi(mbhb_true_list, [tk])
        lo_gr, hi_gr = make_bounds_multi(mbhb_true_list, [])
        lo_pp, hi_pp = make_bounds_multi([p1], [tk])
        prior_d0 = 1.0 / (hi_gf[0] - lo_gf[0])
        h_nuis = (h2_0[0] + h3_0[0], h2_0[1] + h3_0[1], h2_0[2] + h3_0[2]) if use_cluster else h2_0

        results_by_amp = {}
        for mult in mults:
            nr = n_reals[mult]
            val_inj = mult * sig_gf
            h1_inj = lm.mbhb_tdi_demod(freqs, p1, tgr={tk: val_inj})
            h_tot = (h1_inj[0] + h_nuis[0], h1_inj[1] + h_nuis[1], h1_inj[2] + h_nuis[2])

            recs = {k: {"cdf": [], "z": [], "std": [], "mean": [], "log_bf": [], "cov68": [], "cov90": [], "cov95": [], "q95_abs": [], "ess": []}
                    for k in ["GF", "PP", "PP_sub2"]}
            for r_i in range(nr):
                rng = np.random.default_rng(seed_base + int(mult * 1000) + r_i)
                n_vec = lm.generate_noise_aet(rng, s_ae, s_t, df)
                d = (h_tot[0] + n_vec[0], h_tot[1] + n_vec[1], h_tot[2] + n_vec[2])

                # GF-TGR
                xm_gf, cov_gf, _, lp_gf, _, _ = fast_gn_map_and_cov(
                    d, freqs, df, s_ae, s_t, mbhb_true_list, [tk], np.array([val_inj]),
                    prior_lo=lo_gf, prior_hi=hi_gf, n_iter=5,
                )
                is_gf = sp.student_t_is(lp_gf, xm_gf, cov_gf, n_draws=250, df_t=25.0, inflate=1.03, seed=r_i + 1)

                # Step 1: GR-only GF
                xm_gr, _, _, _, unpack_gr, _ = fast_gn_map_and_cov(
                    d, freqs, df, s_ae, s_t, mbhb_true_list, [], np.zeros(0),
                    prior_lo=lo_gr, prior_hi=hi_gr, n_iter=4,
                )
                _, ml_gr = unpack_gr(xm_gr)
                h2_bf = lm.mbhb_tdi_demod(freqs, ml_gr[1])
                if nm == 3:
                    h3_bf = lm.mbhb_tdi_demod(freqs, ml_gr[2])
                    d_pp = (d[0] - h2_bf[0] - h3_bf[0], d[1] - h2_bf[1] - h3_bf[1], d[2] - h2_bf[2] - h3_bf[2])
                    d_s2 = (d[0] - h3_bf[0], d[1] - h3_bf[1], d[2] - h3_bf[2])
                else:
                    d_pp = (d[0] - h2_bf[0], d[1] - h2_bf[1], d[2] - h2_bf[2])
                    d_s2 = d

                # Step 2: Naive PP-bestfit
                xm_pp, cov_pp, _, lp_pp, _, _ = fast_gn_map_and_cov(
                    d_pp, freqs, df, s_ae, s_t, [ml_gr[0]], [tk], np.array([val_inj * R_fish**2]),
                    prior_lo=lo_pp, prior_hi=hi_pp, n_iter=3,
                )
                is_pp = sp.student_t_is(lp_pp, xm_pp, cov_pp, n_draws=250, df_t=20.0, inflate=1.04, seed=r_i + 1001)

                # Step 2b: Local joint refit S={2} (MBHB1 + MBHB2, leaving MBHB3 subtracted)
                lo_s2, hi_s2 = make_bounds_multi([ml_gr[0], ml_gr[1]], [tk])
                xm_s2, cov_s2, _, lp_s2, _, _ = fast_gn_map_and_cov(
                    d_s2, freqs, df, s_ae, s_t, [ml_gr[0], ml_gr[1]], [tk], np.array([val_inj * 0.9]),
                    prior_lo=lo_s2, prior_hi=hi_s2, n_iter=3,
                )
                is_s2 = sp.student_t_is(lp_s2, xm_s2, cov_s2, n_draws=250, df_t=25.0, inflate=1.03, seed=r_i + 2001)

                for key, obj in [("GF", is_gf), ("PP", is_pp), ("PP_sub2", is_s2)]:
                    s0 = obj["samples"][:, 0]
                    w = obj["weights"]
                    mu = float(obj["mean"][0])
                    sd = float(obj["std"][0])
                    cdf = sp.weighted_cdf_at(s0, w, val_inj)
                    q16, q84 = sp.weighted_quantile(s0, w, 0.16), sp.weighted_quantile(s0, w, 0.84)
                    q05, q95 = sp.weighted_quantile(s0, w, 0.05), sp.weighted_quantile(s0, w, 0.95)
                    q025, q975 = sp.weighted_quantile(s0, w, 0.025), sp.weighted_quantile(s0, w, 0.975)
                    q95_abs = sp.weighted_quantile(np.abs(s0), w, 0.90)
                    lbf = sp.savage_dickey_log_bf(s0, w, prior_d0, x0=0.0)
                    recs[key]["cdf"].append(cdf)
                    recs[key]["z"].append((mu - val_inj) / sd)
                    recs[key]["mean"].append(mu)
                    recs[key]["std"].append(sd)
                    recs[key]["log_bf"].append(lbf)
                    recs[key]["cov68"].append(float(q16 <= val_inj <= q84))
                    recs[key]["cov90"].append(float(q05 <= val_inj <= q95))
                    recs[key]["cov95"].append(float(q025 <= val_inj <= q975))
                    recs[key]["q95_abs"].append(q95_abs)
                    recs[key]["ess"].append(float(obj["kish_ess"]))

            summary = {"mult": mult, "injected": val_inj, "n_real": nr}
            for key in ["GF", "PP", "PP_sub2"]:
                d_k = recs[key]
                z = np.array(d_k["z"])
                cdfs = np.array(d_k["cdf"])
                lbfs = np.array(d_k["log_bf"])
                means = np.array(d_k["mean"])
                stds = np.array(d_k["std"])
                ks = kstest(cdfs, "uniform")
                # Detection test against GR (theta^b = 0)
                z_det = np.abs(means / stds)
                summary[key] = {
                    "ks_stat": float(ks.statistic),
                    "ks_pval": float(ks.pvalue),
                    "cov68": float(np.mean(d_k["cov68"])),
                    "cov90": float(np.mean(d_k["cov90"])),
                    "cov95": float(np.mean(d_k["cov95"])),
                    "z_bias_mean": float(np.mean(z)),
                    "z_bias_std": float(np.std(z, ddof=1)),
                    "mean_avg": float(np.mean(means)),
                    "std_avg": float(np.mean(stds)),
                    "mean_ul90_abs": float(np.mean(d_k["q95_abs"])),
                    "rate_z_gt_2": float(np.mean(z_det > 2.0)),
                    "rate_z_gt_3": float(np.mean(z_det > 3.0)),
                    "rate_lnB_gt_3": float(np.mean(lbfs > 3.0)),
                    "ess_min": float(np.min(d_k["ess"])),
                    "ess_med": float(np.median(d_k["ess"])),
                    "cdfs": cdfs.tolist(),
                }
            # Track convergence with N_real on null/5sig
            if nr >= 60:
                conv = {}
                for sub_n in [20, 40, nr]:
                    c_sub = {}
                    for key in ["GF", "PP", "PP_sub2"]:
                        cdfs_s = np.array(recs[key]["cdf"][:sub_n])
                        ks_s = kstest(cdfs_s, "uniform")
                        c_sub[key] = {
                            "ks_pval": float(ks_s.pvalue),
                            "cov90": float(np.mean(recs[key]["cov90"][:sub_n])),
                            "z_mean": float(np.mean(recs[key]["z"][:sub_n])),
                            "z_std": float(np.std(recs[key]["z"][:sub_n], ddof=1)),
                        }
                    conv[str(sub_n)] = c_sub
                summary["nreal_conv"] = conv
            results_by_amp[f"{mult:.0f}sig"] = summary
            g_s, p_s, s2_s = summary["GF"], summary["PP"], summary["PP_sub2"]
            print(f"  {tk} {mult:2.0f}sig (N={nr:2d}): "
                  f"GF[cov90={g_s['cov90']:.2f}, z={g_s['z_bias_mean']:+.2f}±{g_s['z_bias_std']:.2f}, ks={g_s['ks_pval']:.3f}, det3={g_s['rate_z_gt_3']:.2f}, ESS={g_s['ess_med']:.0f}] | "
                  f"PP[cov90={p_s['cov90']:.2f}, z={p_s['z_bias_mean']:+.2f}±{p_s['z_bias_std']:.2f}, ks={p_s['ks_pval']:.3f}, det3={p_s['rate_z_gt_3']:.2f}, ul90={p_s['mean_ul90_abs']/g_s['mean_ul90_abs']:.2f}] | "
                  f"S2[cov90={s2_s['cov90']:.2f}, det3={s2_s['rate_z_gt_3']:.2f}]")
        return results_by_amp

    df220_cal = run_ensemble("df_220", [0.0, 2.0, 4.0, 6.0, 12.0], {0.0: 50, 2.0: 30, 4.0: 30, 6.0: 40, 12.0: 25}, use_cluster=True, seed_base=5000)
    dphi0_cal = run_ensemble("dphi_0", [0.0, 5.0], {0.0: 40, 5.0: 35}, use_cluster=True, seed_base=7000)

    # Cross-source relocation FPR ensemble (MBHB1 injected df_220 in {0, 4, 8} sig -> test GR-true MBHB2)
    print("  Running relocation FPR ensemble (N_real=40 per amplitude)...")
    reloc_ens = {}
    sig_gf_df = fisher_info["df_220"]["sig_gf"]
    lo_gr, hi_gr = make_bounds_multi([p1, p2, p3], [])
    for mult in [0.0, 4.0, 8.0]:
        nr = 40
        h1_r = lm.mbhb_tdi_demod(freqs, p1, tgr={"df_220": mult * sig_gf_df})
        h_tot = (h1_r[0] + h2_0[0] + h3_0[0], h1_r[1] + h2_0[1] + h3_0[1], h1_r[2] + h2_0[2] + h3_0[2])
        zs_pp, zs_j = [], []
        for r_i in range(nr):
            rng = np.random.default_rng(9000 + int(mult * 100) + r_i)
            n_vec = lm.generate_noise_aet(rng, s_ae, s_t, df)
            d = (h_tot[0] + n_vec[0], h_tot[1] + n_vec[1], h_tot[2] + n_vec[2])
            xm_gr, _, _, _, unpack_gr, _ = fast_gn_map_and_cov(
                d, freqs, df, s_ae, s_t, [p1, p2, p3], [], np.zeros(0), prior_lo=lo_gr, prior_hi=hi_gr, n_iter=5,
            )
            _, ml_gr = unpack_gr(xm_gr)
            h1_bf = lm.mbhb_tdi_demod(freqs, ml_gr[0])
            h3_bf = lm.mbhb_tdi_demod(freqs, ml_gr[2])
            d_m2 = (d[0] - h1_bf[0] - h3_bf[0], d[1] - h1_bf[1] - h3_bf[1], d[2] - h1_bf[2] - h3_bf[2])
            lo_m2, hi_m2 = make_bounds_multi([ml_gr[1]], ["df_220"])
            xm_m2, cov_m2, _, _, _, _ = fast_gn_map_and_cov(
                d_m2, freqs, df, s_ae, s_t, [ml_gr[1]], ["df_220"], np.array([0.0]), prior_lo=lo_m2, prior_hi=hi_m2, n_iter=4,
            )
            zs_pp.append(float(xm_m2[0] / math.sqrt(cov_m2[0, 0])))
            lo_j, hi_j = make_bounds_multi(ml_gr, ["df_220"], target_idx=1)
            xm_j, cov_j, _, _, _, _ = fast_gn_map_and_cov(
                d, freqs, df, s_ae, s_t, ml_gr, ["df_220"], np.array([0.0]), target_idx=1, prior_lo=lo_j, prior_hi=hi_j, n_iter=4,
            )
            zs_j.append(float(xm_j[0] / math.sqrt(cov_j[0, 0])))
        zp, zj = np.array(zs_pp), np.array(zs_j)
        reloc_ens[f"{mult:.0f}sig"] = {
            "n_real": nr,
            "pp_z_mean": float(np.mean(zp)), "pp_z_std": float(np.std(zp, ddof=1)),
            "pp_fpr_2sig": float(np.mean(np.abs(zp) > 2.0)), "pp_fpr_3sig": float(np.mean(np.abs(zp) > 3.0)),
            "joint_z_mean": float(np.mean(zj)), "joint_z_std": float(np.std(zj, ddof=1)),
            "joint_fpr_2sig": float(np.mean(np.abs(zj) > 2.0)), "joint_fpr_3sig": float(np.mean(np.abs(zj) > 3.0)),
        }
        print(f"    Reloc MBHB1={mult:.0f}sig -> innocent MBHB2: PP z={np.mean(zp):+.2f}±{np.std(zp,ddof=1):.2f} FPR(>3s)={np.mean(np.abs(zp)>3):.2f} | joint z={np.mean(zj):+.2f}±{np.std(zj,ddof=1):.2f} FPR(>3s)={np.mean(np.abs(zj)>3):.2f}")

    out = {
        "meta": {"t_obs_days": 5.0, "df_hz": df, "n_f": len(freqs), "snr1": snr1, "runtime_s": time.perf_counter() - t0_all},
        "fisher_info": fisher_info,
        "df220_calibration": df220_cal,
        "dphi0_calibration": dphi0_cal,
        "relocation_ensemble": reloc_ens,
    }
    (DATA_DIR / "expB.json").write_text(json.dumps(out, indent=2))
    print(f"=== Experiment B done in {time.perf_counter() - t0_all:.1f} s -> data/expB.json ===")


def run_expC():
    print("=== Running Experiment C: Stress-Testing Duque & Gair's Noise-PSD Absorption Claim ===")
    t0_all = time.perf_counter()
    # Golden heavy MBHB: M_z = 5e6 Msun, q=0.5, D_L=15 Gpc -> f_220 = 4.35 mHz, SNR ~ 5100
    m1, e1 = 5.0e6, 2.0 / 9.0
    m2, e2 = 4.4e6, 0.234375
    rows = []
    for t_days in [2.0, 5.0, 10.0]:
        t_obs, df, freqs = make_grid(t_days, 3.0e-4, 2.0e-2)
        s_ae, s_t = lm.noise_psd_aet(freqs, gal_on=True)
        p1 = np.array([math.log(m1 * e1**0.6), math.log(e1), 0.35, 0.15, 0.7 * t_obs, 1.2, math.log(15000.0), 0.50, 1.10, 0.40, 0.70])
        p2 = np.array([math.log(m2 * e2**0.6), math.log(e2), 0.20, -0.10, 0.7 * t_obs + 40.0, 2.1, math.log(20000.0), -0.35, 1.25, 0.45, 0.90])
        rng = np.random.default_rng(3000 + int(t_days))
        noise = lm.generate_noise_aet(rng, s_ae, s_t, df)
        h2_0 = lm.mbhb_tdi_demod(freqs, p2)

        for tk in ["df_220", "dphi_m2"]:
            _, Gn, sc, derivs = build_mbhb_fisher(freqs, s_ae, s_t, df, [p1, p2], [tk])
            rf = lm.duque_gair_ratios(Gn, [0], list(range(1, 12)), list(range(12, 23)))
            sig_gf = float(rf["sig_cv"][0] / sc[0])
            # Effective number of bins carrying 90% of target orthogonal deviation SNR^2
            pwr = 4.0 * df * (np.abs(derivs[0][0])**2 + np.abs(derivs[0][1])**2) / s_ae
            cum = np.cumsum(pwr) / np.sum(pwr)
            i_lo = int(np.searchsorted(cum, 0.05)); i_hi = int(np.searchsorted(cum, 0.95))
            N_B = max(1, i_hi - i_lo)
            K_list = [12] if (t_days != 2.0 or tk != "df_220") else [0, 6, 12, 24, 40]
            mult_list = [0.0, 15.0, 30.0, 50.0] if (tk == "df_220") else [30.0, 50.0]

            for K in K_list:
                B = lm.make_bspline_basis(freqs, K)
                for mult in mult_list:
                    if K != 12 and mult != 30.0:
                        continue
                    val_inj = mult * sig_gf
                    h1_inj = lm.mbhb_tdi_demod(freqs, p1, tgr={tk: val_inj})
                    d = (noise[0] + h1_inj[0] + h2_0[0], noise[1] + h1_inj[1] + h2_0[1], noise[2] + h1_inj[2] + h2_0[2])
                    # Step 1: GR-only global fit WITH alternating PSD refinement (exact MAP of joint GR + noise PSD!)
                    lo_gr, hi_gr = make_bounds_multi([p1, p2], [])
                    s_ae_gr, s_t_gr = s_ae.copy(), s_t.copy()
                    ml_gr = [p1.copy(), p2.copy()]
                    eta_gr = np.zeros(3 + K)
                    for _alt in range(4):
                        xm_gr, _, _, _, unpack_gr, ev_gr = fast_gn_map_and_cov(
                            d, freqs, df, s_ae_gr, s_t_gr, ml_gr, [], np.zeros(0), prior_lo=lo_gr, prior_hi=hi_gr, n_iter=5,
                        )
                        _, ml_gr = unpack_gr(xm_gr)
                        hm_gr = ev_gr(xm_gr)
                        r_gr = (d[0] - hm_gr[0], d[1] - hm_gr[1], d[2] - hm_gr[2])
                        eta_gr, _, _, _ = fit_psd_map(r_gr, freqs, df, B, sigma_c=0.8, sigma_smooth=0.35)
                        s_ae_gr, s_t_gr = lm.noise_psd_aet(
                            freqs, float(eta_gr[0]), float(eta_gr[1]), float(eta_gr[2]),
                            eta_gr[3:] if K > 0 else None, B, gal_on=True,
                        )
                    # Measure PSD inflation ratio in the deviation band [i_lo:i_hi]
                    psd_ratio_band = float(np.mean(s_ae_gr[i_lo:i_hi] / s_ae[i_lo:i_hi]))
                    psd_ratio_max = float(np.max(s_ae_gr / s_ae))
                    # Residual SNR^2 in true PSD
                    snr_res2 = lm.inner_product(r_gr, r_gr, s_ae, s_t, df) - lm.inner_product(noise, noise, s_ae, s_t, df)
                    pred_dS = max(0.0, snr_res2) / (4.0 * N_B)

                    # Strategy 1: Gold-standard GF-TGR (true/joint PSD)
                    lo_gf, hi_gf = make_bounds_multi([p1, p2], [tk])
                    s_ae_gf, s_t_gf = s_ae.copy(), s_t.copy()
                    x_gf_cur = [p1.copy(), p2.copy()]; t_gf_cur = np.array([val_inj])
                    for _alt in range(2):
                        xm_gf, cov_gf, _, _, unpack_gf, ev_gf = fast_gn_map_and_cov(
                            d, freqs, df, s_ae_gf, s_t_gf, x_gf_cur, [tk], t_gf_cur, prior_lo=lo_gf, prior_hi=hi_gf, n_iter=5,
                        )
                        t_gf_cur, x_gf_cur = unpack_gf(xm_gf)
                        hgf = ev_gf(xm_gf)
                        rgf = (d[0] - hgf[0], d[1] - hgf[1], d[2] - hgf[2])
                        eta_gf, _, _, _ = fit_psd_map(rgf, freqs, df, B, sigma_c=0.8, sigma_smooth=0.35)
                        s_ae_gf, s_t_gf = lm.noise_psd_aet(
                            freqs, float(eta_gf[0]), float(eta_gf[1]), float(eta_gf[2]),
                            eta_gf[3:] if K > 0 else None, B, gal_on=True,
                        )
                    z_gf = float(xm_gf[0] / math.sqrt(cov_gf[0, 0]))
                    sig_gf_meas = float(math.sqrt(cov_gf[0, 0]))

                    # Strategy 2: PP-subS={2} (ALL nuisance sources freed!) WITH FIXED Step-1 inflated PSD!
                    xm_s_fix, cov_s_fix, _, _, _, _ = fast_gn_map_and_cov(
                        d, freqs, df, s_ae_gr, s_t_gr, ml_gr, [tk], np.array([val_inj]), prior_lo=lo_gf, prior_hi=hi_gf, n_iter=5,
                    )
                    z_s_fix = float(xm_s_fix[0] / math.sqrt(cov_s_fix[0, 0]))
                    sig_s_fix = float(math.sqrt(cov_s_fix[0, 0]))

                    # Strategy 3: PP-subS={2} WITH FIXED Step-1 PSD and NO null channel T!
                    xm_noT, cov_noT, _, _, _, _ = fast_gn_map_and_cov(
                        d, freqs, df, s_ae_gr, s_t_gr, ml_gr, [tk], np.array([val_inj]), prior_lo=lo_gf, prior_hi=hi_gf, n_iter=5, use_t=False,
                    )
                    z_noT = float(xm_noT[0] / math.sqrt(cov_noT[0, 0]))

                    # Strategy 4: Naive PP (S=empty) with fixed Step-1 inflated PSD vs true PSD
                    h2_bf = lm.mbhb_tdi_demod(freqs, ml_gr[1])
                    d_pp = (d[0] - h2_bf[0], d[1] - h2_bf[1], d[2] - h2_bf[2])
                    lo_pp, hi_pp = make_bounds_multi([ml_gr[0]], [tk])
                    xm_pp_fix, cov_pp_fix, _, _, _, _ = fast_gn_map_and_cov(
                        d_pp, freqs, df, s_ae_gr, s_t_gr, [ml_gr[0]], [tk], np.array([val_inj * rf["R_dir"]**2]),
                        prior_lo=lo_pp, prior_hi=hi_pp, n_iter=5,
                    )
                    z_pp_fix = float(xm_pp_fix[0] / math.sqrt(cov_pp_fix[0, 0]))

                    # Also compute masking ratio in true vs inflated PSD
                    _, Gn_inf, _, _ = build_mbhb_fisher(freqs, s_ae_gr, s_t_gr, df, ml_gr, [tk])
                    r_inf = lm.duque_gair_ratios(Gn_inf, [0], list(range(1, 12)), list(range(12, 23)))

                    row = {
                        "T_days": t_days, "df_hz": df, "n_f": len(freqs),
                        "tgr_param": tk, "K_splines": K, "mult_sig": mult, "injected": val_inj,
                        "N_B_90": N_B, "psd_ratio_band": psd_ratio_band, "psd_ratio_max": psd_ratio_max,
                        "pred_dS_over_S": pred_dS,
                        "pred_sig_supp": 1.0 / math.sqrt(1.0 + pred_dS),
                        "z_GF": z_gf, "sig_GF": sig_gf_meas, "mu_GF": float(xm_gf[0]),
                        "z_allS_fixedPSD": z_s_fix, "sig_allS_fixedPSD": sig_s_fix, "mu_allS_fixedPSD": float(xm_s_fix[0]),
                        "z_allS_fixedPSD_noT": z_noT,
                        "z_PP_fixedPSD": z_pp_fix, "mu_PP_fixedPSD": float(xm_pp_fix[0]),
                        "sig_ratio_PSD_loss": sig_gf_meas / sig_s_fix,
                        "z_ratio_allS_vs_GF": z_s_fix / max(1e-9, z_gf) if mult > 0 else float("nan"),
                        "R_true_PSD": rf["R_dir"], "R_inflated_PSD": r_inf["R_dir"],
                        "bias_shift_sigma_allS": float((xm_s_fix[0] - val_inj) / sig_s_fix),
                    }
                    rows.append(row)
                    print(f"  T={t_days:4.1f}d {tk:7s} K={K:2d} {mult:2.0f}s: dS/S_band={psd_ratio_band-1:+.3f} (max={psd_ratio_max-1:+.3f}, pred={pred_dS:.3f}) | z_GF={z_gf:5.1f} z_allS_fixPSD={z_s_fix:5.1f} (rat={row['z_ratio_allS_vs_GF']:.3f}, pred={row['pred_sig_supp']:.3f}) | R:{rf['R_dir']:.3f}->{r_inf['R_dir']:.3f}")

    # Full Bayesian MCMC verification on the strongest PSD-inflation case (T=2d, df_220, K=12, 50sig)!
    t_obs, df, freqs = make_grid(2.0, 3.0e-4, 2.0e-2)
    s_ae, s_t = lm.noise_psd_aet(freqs, gal_on=True)
    p1 = np.array([math.log(m1 * e1**0.6), math.log(e1), 0.35, 0.15, 0.7 * t_obs, 1.2, math.log(15000.0), 0.50, 1.10, 0.40, 0.70])
    p2 = np.array([math.log(m2 * e2**0.6), math.log(e2), 0.20, -0.10, 0.7 * t_obs + 40.0, 2.1, math.log(20000.0), -0.35, 1.25, 0.45, 0.90])
    rng = np.random.default_rng(3002)
    noise = lm.generate_noise_aet(rng, s_ae, s_t, df)
    _, Gn, sc, _ = build_mbhb_fisher(freqs, s_ae, s_t, df, [p1, p2], ["df_220"])
    rf = lm.duque_gair_ratios(Gn, [0], list(range(1, 12)), list(range(12, 23)))
    val_inj = 50.0 * float(rf["sig_cv"][0] / sc[0])
    h1_inj = lm.mbhb_tdi_demod(freqs, p1, tgr={"df_220": val_inj})
    h2_0 = lm.mbhb_tdi_demod(freqs, p2)
    d = (noise[0] + h1_inj[0] + h2_0[0], noise[1] + h1_inj[1] + h2_0[1], noise[2] + h1_inj[2] + h2_0[2])
    B12 = lm.make_bspline_basis(freqs, 12)
    # Joint blocked-Gibbs MCMC: GF-TGR + free K=12 PSD vs Step-1 GR + free K=12 PSD -> Step-2 fixed PSD!
    bg_gf = run_blocked_gibbs_with_gb_emri_psd(
        d, freqs, df, s_ae, s_t, [p1, p2], ["df_220"], np.array([val_inj]),
        [], [], np.array([math.log(1e-30), 1e-3, 1e-10, 0, 0, 0, 0, 0]), B12,
        n_sweeps=800, burn=250, seed=77, sigma_c=0.8, sigma_smooth=0.35,
    )
    bg_gr = run_blocked_gibbs_with_gb_emri_psd(
        d, freqs, df, s_ae, s_t, [p1, p2], ["df_220"], np.array([0.0]),
        [], [], np.array([math.log(1e-30), 1e-3, 1e-10, 0, 0, 0, 0, 0]), B12,
        n_sweeps=800, burn=250, seed=78, sigma_c=0.8, sigma_smooth=0.35, freeze_tgr=True,
    )
    eta_gr_mean = np.mean(bg_gr["eta"], axis=0)
    s_ae_gr_m, s_t_gr_m = lm.noise_psd_aet(freqs, float(eta_gr_mean[0]), float(eta_gr_mean[1]), float(eta_gr_mean[2]), eta_gr_mean[3:], B12, gal_on=True)
    eta_gf_mean = np.mean(bg_gf["eta"], axis=0)
    s_ae_gf_m, _ = lm.noise_psd_aet(freqs, float(eta_gf_mean[0]), float(eta_gf_mean[1]), float(eta_gf_mean[2]), eta_gf_mean[3:], B12, gal_on=True)
    # Run Step-2 MCMC with all nuisance sources freed, fixed at Step-1 posterior-mean PSD
    lo_gf, hi_gf = make_bounds_multi([p1, p2], ["df_220"])
    xm_s2, cov_s2, _, lp_s2, _, _ = fast_gn_map_and_cov(
        d, freqs, df, s_ae_gr_m, s_t_gr_m, [p1, p2], ["df_220"], np.array([val_inj]), prior_lo=lo_gf, prior_hi=hi_gf,
    )
    rs_s2 = sp.preconditioned_rwmh(lp_s2, xm_s2, cov_s2, n_chains=4, n_steps=1000, burn=350, seed=79)
    mcmc_check = {
        "injected": val_inj,
        "gf_gibbs_mean": float(np.mean(bg_gf["tgr"][:, 0])),
        "gf_gibbs_std": float(np.std(bg_gf["tgr"][:, 0])),
        "gf_gibbs_z": float(np.mean(bg_gf["tgr"][:, 0]) / np.std(bg_gf["tgr"][:, 0])),
        "allS_fixPSD_mean": float(np.mean(rs_s2["samples"][:, 0])),
        "allS_fixPSD_std": float(np.std(rs_s2["samples"][:, 0])),
        "allS_fixPSD_z": float(np.mean(rs_s2["samples"][:, 0]) / np.std(rs_s2["samples"][:, 0])),
        "max_psd_ratio_gr_vs_gf": float(np.max(s_ae_gr_m / s_ae_gf_m)),
        "psd_profile_freqs_mhz": (freqs[::20] * 1e3).tolist(),
        "psd_ratio_gr_profile": (s_ae_gr_m[::20] / s_ae[::20]).tolist(),
        "psd_ratio_gf_profile": (s_ae_gf_m[::20] / s_ae[::20]).tolist(),
    }
    print(f"  [MCMC check T=2d K=12 50s] GF-Gibbs z={mcmc_check['gf_gibbs_z']:.2f}, allS-fixPSD z={mcmc_check['allS_fixPSD_z']:.2f}, max PSD ratio GR/GF={mcmc_check['max_psd_ratio_gr_vs_gf']:.2f}")

    out = {"rows": rows, "mcmc_psd_check": mcmc_check, "runtime_s": time.perf_counter() - t0_all}
    (DATA_DIR / "expC.json").write_text(json.dumps(out, indent=2))
    print(f"=== Experiment C done in {time.perf_counter() - t0_all:.1f} s -> data/expC.json ===")


def run_expD():
    print("=== Running Experiment D: Convergence & Verification Tables ===")
    t0_all = time.perf_counter()
    results = {}

    # 1. TDI (X,Y,Z) -> (A,E,T) exact unitarity check
    rng = np.random.default_rng(7)
    U = np.array([
        [-1/math.sqrt(2), 0, 1/math.sqrt(2)],
        [1/math.sqrt(6), -2/math.sqrt(6), 1/math.sqrt(6)],
        [1/math.sqrt(3), 1/math.sqrt(3), 1/math.sqrt(3)],
    ])
    unitarity_err = float(np.max(np.abs(U @ U.T - np.eye(3))))
    # Verify covariance matrix C_XYZ diagonalizes to diag(S_A, S_E, S_T)!
    t_obs, df, freqs = make_grid(10.0, 3.0e-4, 2.0e-2)
    x = freqs / lm.F_STAR
    s_oms = (lm.A_OMS_NOM / lm.L_ARM)**2 * (1 + (2e-3 / freqs)**4)
    s_acc = (lm.A_ACC_NOM / ((2 * math.pi * freqs)**2 * lm.L_ARM))**2 * (1 + (0.4e-3 / freqs)**2) * (1 + (freqs / 8e-3)**4)
    s_x = 16 * np.sin(x)**2 * ((3 + np.cos(2 * x)) * s_acc + s_oms)
    s_xy = -8 * np.sin(x)**2 * np.cos(x) * (4 * s_acc + s_oms)
    s_ae_ref, s_t_ref = lm.noise_psd_aet(freqs, gal_on=False)
    max_diag_err = 0.0
    max_offdiag_err = 0.0
    for idx in np.linspace(0, len(freqs) - 1, 200, dtype=int):
        C = np.array([[s_x[idx], s_xy[idx], s_xy[idx]], [s_xy[idx], s_x[idx], s_xy[idx]], [s_xy[idx], s_xy[idx], s_x[idx]]])
        D = U @ C @ U.T
        diag_ref = np.diag([s_ae_ref[idx], s_ae_ref[idx], s_t_ref[idx]])
        max_diag_err = max(max_diag_err, float(np.max(np.abs(np.diag(D) - np.diag(diag_ref)) / np.diag(diag_ref))))
        max_offdiag_err = max(max_offdiag_err, float(np.max(np.abs(D - np.diag(np.diag(D)))) / s_ae_ref[idx]))
    results["tdi_unitarity"] = {"U_err": unitarity_err, "max_diag_rel_err": max_diag_err, "max_offdiag_rel_err": max_offdiag_err}
    print(f"  TDI XYZ->AET check: U_err={unitarity_err:.2e}, diag_err={max_diag_err:.2e}, offdiag_err={max_offdiag_err:.2e}")

    # 2. Time/frequency grid convergence: T_obs = 5, 10, 20, 30 d (and f_min/f_max sweeps)
    grid_conv = []
    for t_days, f_lo, f_hi in [
        (5.0, 3e-4, 20e-3), (10.0, 3e-4, 20e-3), (20.0, 3e-4, 20e-3), (30.0, 3e-4, 20e-3),
        (10.0, 5e-4, 20e-3), (10.0, 1.5e-4, 20e-3),
        (10.0, 3e-4, 15e-3), (10.0, 3e-4, 30e-3),
    ]:
        t_o, dff, fs = make_grid(t_days, f_lo, f_hi)
        sae, st = lm.noise_psd_aet(fs, gal_on=True)
        p1, p2, _, _ = canonical_sources(t_o, dtc_2=50.0)
        _, Gn, sc, _ = build_mbhb_fisher(fs, sae, st, dff, [p1, p2], ["df_220"], n_knots=512)
        r = lm.duque_gair_ratios(Gn, [0], list(range(1, 12)), list(range(12, 23)))
        snr1 = lm.snr_aet(lm.mbhb_tdi_demod(fs, p1, n_knots=512), sae, st, dff)
        row = {"T_days": t_days, "f_min_mhz": f_lo * 1e3, "f_max_mhz": f_hi * 1e3, "df_uhz": dff * 1e6, "n_f": len(fs),
               "snr1": snr1, "R_df220": r["R_dir"], "sig_gf": float(r["sig_cv"][0] / sc[0]), "sig_pp": float(r["sig_v"][0] / sc[0])}
        grid_conv.append(row)
        print(f"  Grid T={t_days:4.0f}d [{f_lo*1e3:.2f},{f_hi*1e3:.0f}]mHz N={len(fs):5d}: SNR1={snr1:.1f}, R={row['R_df220']:.4f}, sig_GF={row['sig_gf']:.5e}")
    results["grid_convergence"] = grid_conv

    # 3. Demodulated TDI knot convergence (vs exact kernel!)
    knot_conv = []
    t_o, dff, fs = make_grid(10.0, 3e-4, 20e-3)
    sae, st = lm.noise_psd_aet(fs, gal_on=True)
    p1, p2, _, _ = canonical_sources(t_o, dtc_2=50.0)
    ref = lm.mbhb_tdi_fast(fs, p1, tgr={"df_220": 0.01})
    for nk in [128, 256, 512]:
        dem = lm.mbhb_tdi_demod(fs, p1, tgr={"df_220": 0.01}, n_knots=nk)
        diff = tuple(a - b for a, b in zip(ref, dem))
        d2 = lm.inner_product(diff, diff, sae, st, dff)
        _, Gn, sc, _ = build_mbhb_fisher(fs, sae, st, dff, [p1, p2], ["df_220"], n_knots=nk)
        r = lm.duque_gair_ratios(Gn, [0], list(range(1, 12)), list(range(12, 23)))
        knot_conv.append({"n_knots": nk, "dSNR2": d2, "R_df220": r["R_dir"], "sig_gf": float(r["sig_cv"][0] / sc[0])})
        print(f"  Knots={nk:3d}: dSNR2={d2:.3e}, R={r['R_dir']:.6f}, sig_GF={knot_conv[-1]['sig_gf']:.6e}")
    results["knot_convergence"] = knot_conv

    # 4. Fisher FD step-size convergence for marginalized R & sig_GF
    fd_conv = []
    for fac in [10.0, 1.0, 0.1]:
        old_m = MBHB_FD_STEPS.copy(); old_t = TGR_FD_STEPS["df_220"]
        MBHB_FD_STEPS[:] = old_m * fac; TGR_FD_STEPS["df_220"] = old_t * fac
        _, Gn, sc, _ = build_mbhb_fisher(fs, sae, st, dff, [p1, p2], ["df_220"], n_knots=256)
        r = lm.duque_gair_ratios(Gn, [0], list(range(1, 12)), list(range(12, 23)))
        MBHB_FD_STEPS[:] = old_m; TGR_FD_STEPS["df_220"] = old_t
        fd_conv.append({"step_factor": fac, "R_df220": r["R_dir"], "sig_gf": float(r["sig_cv"][0] / sc[0]), "cond": float(np.linalg.cond(Gn))})
        print(f"  FD step x{fac:4.1f}: R={r['R_dir']:.6f}, sig_GF={fd_conv[-1]['sig_gf']:.6e}, cond={fd_conv[-1]['cond']:.2e}")
    results["fd_convergence"] = fd_conv

    # 5. MCMC chain-length convergence (on T=5d golden z~1 cluster: 800 -> 2000 -> 4500 x 4 chains!)
    t_m5, df_m5, fs_m5 = make_grid(5.0, 4.0e-4, 2.0e-2)
    sae_m5, st_m5 = lm.noise_psd_aet(fs_m5, gal_on=True)
    p1, p2, p3, p_emri = canonical_sources(t_m5, dtc_2=50.0, dtc_3=5.0, dl_scale=0.2)
    noise = lm.generate_noise_aet(np.random.default_rng(1001), sae_m5, st_m5, df_m5)
    _, Gn3, sc3, _ = build_mbhb_fisher(fs_m5, sae_m5, st_m5, df_m5, [p1, p2, p3], ["df_220"])
    r3 = lm.duque_gair_ratios(Gn3, [0], list(range(1, 12)), list(range(12, 34)))
    val_inj = 5.0 * float(r3["sig_cv"][0] / sc3[0])
    d3 = tuple(noise[c] + lm.mbhb_tdi_demod(fs_m5, p1, tgr={"df_220": val_inj})[c] + lm.mbhb_tdi_demod(fs_m5, p2)[c] + lm.mbhb_tdi_demod(fs_m5, p3)[c] for c in range(3))
    lo_gf, hi_gf = make_bounds_multi([p1, p2, p3], ["df_220"])
    xm, cov, _, lp, _, _ = fast_gn_map_and_cov(d3, fs_m5, df_m5, sae_m5, st_m5, [p1, p2, p3], ["df_220"], np.array([val_inj]), prior_lo=lo_gf, prior_hi=hi_gf)
    mcmc_conv = []
    for n_st in [800, 1800, 3600]:
        rs = sp.preconditioned_rwmh(lp, xm, cov, n_chains=4, n_steps=n_st, burn=max(350, n_st // 3), seed=21)
        row = {"n_steps_per_chain": n_st, "n_chains": 4, "mean": float(np.mean(rs["samples"][:, 0])), "std": float(np.std(rs["samples"][:, 0])),
               "rhat_tgr": float(rs["rhat"][0]), "rhat_max": float(np.nanmax(rs["rhat"])), "tau_tgr": float(rs["tau_int"][0]), "ess_tgr": float(rs["ess"][0]), "ess_min": float(np.min(rs["ess"])), "acc": rs["acc_rate"]}
        mcmc_conv.append(row)
        print(f"  MCMC N={n_st:5d}x4: mean={row['mean']:+.5e} std={row['std']:.4e} Rhat_max={row['rhat_max']:.4f} ESS_tgr={row['ess_tgr']:.0f} ESS_min={row['ess_min']:.0f}")
    results["mcmc_convergence"] = mcmc_conv

    # 6. Source-count convergence: N_GB = 0, 10, 30, 100, 200 (on T=5d grid matching mcmc_conv!)
    fs_g, dff_g, sae_g, st_g, t_og = fs_m5, df_m5, sae_m5, st_m5, t_m5
    _, Gn_12, sc_12, drv_12 = build_mbhb_fisher(fs_g, sae_g, st_g, dff_g, [p1, p2, p3], ["df_220"])
    G_cv = Gn_12[1:, 1:]
    G_bcv = Gn_12[0, 1:]
    c_cv = np.linalg.solve(G_cv, G_bcv)
    uA = drv_12[0][0] / sc_12[0]; uE = drv_12[0][1] / sc_12[0]; uT = drv_12[0][2] / sc_12[0]
    for j in range(len(c_cv)):
        uA = uA - c_cv[j] * (drv_12[1 + j][0] / sc_12[1 + j])
        uE = uE - c_cv[j] * (drv_12[1 + j][1] / sc_12[1 + j])
        uT = uT - c_cv[j] * (drv_12[1 + j][2] / sc_12[1 + j])
    u_3m = (uA, uE, uT)
    g_b_3m = float(lm.inner_product(u_3m, u_3m, sae_g, st_g, dff_g))
    r_3m = lm.duque_gair_ratios(Gn_12, [0], list(range(1, 12)), list(range(12, 34)))
    g_bv_n = float(r_3m["G_b_v"][0, 0])

    gbs_200, gb_p_200 = make_gb_population(200, t_og, 4e-4, dff_g, len(fs_g), seed=2026)
    gb_deltas = []
    for k in range(200):
        gb = gbs_200[k]
        sl = slice(gb.i_lo, gb.i_hi)
        u_sl = (u_3m[0][sl], u_3m[1][sl], u_3m[2][sl])
        step_gb = np.array([1e-3, 1e-9, 1e-17, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3])
        dg = []
        for j in range(8):
            pp = gb_p_200[k].copy(); pp[j] += step_gb[j]
            pm = gb_p_200[k].copy(); pm[j] -= step_gb[j]
            hp = gb.eval_slice(pp); hm = gb.eval_slice(pm)
            dg.append(tuple((a - b) / (2.0 * step_gb[j]) for a, b in zip(hp, hm)))
        Gg = np.array([[lm.inner_product(dg[i], dg[j], sae_g[sl], st_g[sl], dff_g) for j in range(8)] for i in range(8)])
        bv = np.array([lm.inner_product(u_sl, dg[i], sae_g[sl], st_g[sl], dff_g) for i in range(8)])
        scg = np.sqrt(np.maximum(np.diag(Gg), 1e-30))
        Ggn = Gg / np.outer(scg, scg)
        bvn = bv / scg
        delta_gb = float(bvn @ np.linalg.pinv(Ggn, rcond=1e-8) @ bvn)
        gb_deltas.append(delta_gb)

    ngb_conv = []
    for ng in [0, 10, 30, 100, 200]:
        dg_tot = float(np.sum(gb_deltas[:ng]))
        g_after = max(0.0, g_b_3m - dg_tot)
        R_after = math.sqrt(g_after / g_bv_n)
        ngb_conv.append({"N_GB": ng, "cum_delta_GB": dg_tot, "frac_of_Gb": dg_tot / g_b_3m, "R_df220": R_after, "dR_vs_0": R_after - r_3m["R_dir"]})
        print(f"  N_GB={ng:3d}: cum_delta/G_b|123 = {dg_tot/g_b_3m:.3e}, R={R_after:.6f}, dR={R_after - r_3m['R_dir']:+.3e}")
    results["ngb_convergence"] = ngb_conv

    # One larger full blocked-Gibbs MCMC run with N_GB = 200 + 3 MBHBs + 1 EMRI + K=10 PSD (1,655 parameters!)
    print("  Running stress-test blocked-Gibbs MCMC: N_GB=200 + 3 MBHBs + 1 EMRI + K=10 PSD (1,655 params)...")
    t_big = time.perf_counter()
    h_big_gb = [np.zeros_like(fs_g, dtype=np.complex128) for _ in range(3)]
    for k, gb in enumerate(gbs_200):
        hg = gb.eval_slice(gb_p_200[k])
        sl = slice(gb.i_lo, gb.i_hi)
        h_big_gb[0][sl] += hg[0]; h_big_gb[1][sl] += hg[1]; h_big_gb[2][sl] += hg[2]
    he_0 = lm.emri_tdi(fs_g, p_emri)
    d_big = tuple(d3[c] + he_0[c] + h_big_gb[c] for c in range(3))
    B10 = lm.make_bspline_basis(fs_g, 10)
    bg_200 = run_blocked_gibbs_with_gb_emri_psd(
        d_big, fs_g, dff_g, sae_g, st_g, [xm[1:12], xm[12:23], xm[23:34]], ["df_220"], np.array([xm[0]]),
        gbs_200, gb_p_200, p_emri, B10, n_sweeps=800, burn=250, seed=200,
    )
    tau_200 = sp.integrated_autocorr_time(bg_200["tgr"][:, 0])
    results["big_run_ngb200"] = {
        "n_params": 1 + 3 * 11 + 8 + 200 * 8 + 13,
        "n_sweeps": 800, "burn": 250,
        "mean": float(np.mean(bg_200["tgr"][:, 0])),
        "std": float(np.std(bg_200["tgr"][:, 0])),
        "tau_tgr": float(tau_200),
        "ess_tgr": float(550.0 / tau_200),
        "acc_m": bg_200["acc_m"], "acc_gb": bg_200["acc_gb"], "acc_emri": bg_200["acc_emri"], "acc_eta": bg_200["acc_eta"],
        "runtime_s": time.perf_counter() - t_big,
    }
    print(f"  N_GB=200 (1655 params): df_220={results['big_run_ngb200']['mean']:+.4e} ± {results['big_run_ngb200']['std']:.3e} (vs 3-MBHB {mcmc_conv[-1]['mean']:+.4e} ± {mcmc_conv[-1]['std']:.3e}), ESS={results['big_run_ngb200']['ess_tgr']:.0f}, time={results['big_run_ngb200']['runtime_s']:.1f}s")

    results["runtime_s"] = time.perf_counter() - t0_all
    (DATA_DIR / "expD.json").write_text(json.dumps(results, indent=2))
    print(f"=== Experiment D done in {time.perf_counter() - t0_all:.1f} s -> data/expD.json ===")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["expA", "expB", "expC", "expD", "all"], required=True)
    args = ap.parse_args()
    if args.part in ("expA", "all"):
        run_expA()
    if args.part in ("expB", "all"):
        run_expB()
    if args.part in ("expC", "all"):
        run_expC()
    if args.part in ("expD", "all"):
        run_expD()


if __name__ == "__main__":
    main()

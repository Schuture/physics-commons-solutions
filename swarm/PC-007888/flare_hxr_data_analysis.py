#!/usr/bin/env python3
"""
PC-007888 Pillar 1: Multi-Spacecraft High-Cadence Nonthermal HXR Structure
Functions, Deterministic-Shape Null Tests, and Time-Rescaled Burst Organization
(Fermi/GBM CTIME + Solar Orbiter STIX L1 SCI Cross-Validation).

Revised after Review Round 1:
  1. Reproduces the sharp-rise FRED false-positive failure of the original
     wide-kernel phase-randomized Gaussian surrogate (50/50 flagged at p<=0.01
     for a smooth 2 s Gaussian rise, 30 s decay FRED, peak 600 over bkg 85) and
     fixes the original run_null_validation() n_surr=80 bug (where min p = 1/81
     could never reach <=0.01).
  2. Implements exact analytical-gradient Poisson-MLE deterministic smooth-pulse
     nulls: single/multi-FRED (Gaussian rise + exponential decay, min rise
     tr >= 1.0 s and tr >= 0.5 s) and C^infty-smooth single/multi-Norris (2005)
     superpositions (up to 12 pulses, n_surr = 199), plus SymPy-verified exact
     unbiased residual structure functions for fixed (data-independent) profiles
     (applied descriptively to in-sample Multi-Norris fits). Validated against sharp 2 s/30 s
     FREDs, slow 20 s/55 s FREDs, 3-pulse smooth FREDs, and out-of-family sharp
     lognormal, Norris, and power-law-decay pulses, then rerun on all 54 flares.
  3. Redoes Solar Orbiter STIX L1 SCI cross-validation strictly on flares from
     the 54-flare catalog, on exact matched main-catalog impulsive core windows
     and exact matched lags (removing all 5 non-catalog flares and the wide-
     window fallback that inflated 2410250728 and 2411060304), adding matched
     smooth-pulse null checks and cross-spacecraft residual correlations.

Outputs strict RFC-8259 JSON/CSV/NPZ into this script's directory (submission/):
  - flare_hxr_catalog_stats.csv
  - stix_gbm_crossval.csv
  - pillar1_obs_results.json
  - obs_pooled_arrays.npz
"""

import os
import re
import ssl
import json
import math
import time
import glob
import struct
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import numpy as np
import pandas as pd
from scipy import stats, signal, optimize

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
TMP_DIR = os.path.join(os.getcwd(), '.tmp', 'PC-007888')
T2001 = datetime(2001, 1, 1, tzinfo=timezone.utc).timestamp()
CTX = ssl.create_default_context()

# Exact deterministic list of the 41 UTC dates hosting the 54 pure-solar catalog flares
CATALOG_DATES_54 = [
    '2022-04-18', '2022-09-30', '2022-11-11', '2023-02-12', '2023-02-24',
    '2023-03-29', '2023-11-05', '2024-02-04', '2024-02-09', '2024-02-10',
    '2024-03-18', '2024-03-20', '2024-03-22', '2024-03-23', '2024-03-24',
    '2024-09-05', '2024-10-16', '2024-10-17', '2024-10-25', '2024-10-26',
    '2024-10-28', '2024-11-06', '2024-11-18', '2024-12-08', '2024-12-13',
    '2024-12-22', '2024-12-23', '2024-12-29', '2025-01-04', '2025-02-02',
    '2025-02-03', '2025-02-04', '2025-04-13', '2025-09-27', '2025-09-29',
    '2025-10-14', '2025-10-18', '2025-11-03', '2025-11-04', '2025-11-05',
    '2025-12-10',
]


def sanitize_json(obj):
    """Recursively convert NaN/Inf and numpy scalars for strict RFC-8259 JSON."""
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return v if math.isfinite(v) else None
    return obj


# =============================================================================
# PART 1: PURE-PYTHON FITS BINTABLE PARSERS (FERMI GBM CTIME & STIX L1 SCI)
# =============================================================================

def read_fits_hdus(path):
    with open(path, 'rb') as f:
        data = f.read()
    pos = 0
    hdus = {}
    while pos < len(data):
        hdr = {}
        while pos < len(data):
            block = data[pos:pos+2880].decode('ascii', errors='replace')
            pos += 2880
            ended = False
            for i in range(0, 2880, 80):
                card = block[i:i+80]
                if card.startswith('END     '):
                    ended = True
                    break
                if '=' in card[:10]:
                    k, v = card.split('=', 1)
                    hdr[k.strip()] = v.split('/')[0].strip().strip("'").strip()
            if ended:
                break
        naxis = int(hdr.get('NAXIS', 0))
        bitpix = abs(int(hdr.get('BITPIX', 8))) // 8
        pcount = int(hdr.get('PCOUNT', 0))
        gcount = int(hdr.get('GCOUNT', 1))
        sz = 1
        for ax in range(1, naxis + 1):
            sz *= int(hdr.get(f'NAXIS{ax}', 0))
        nbytes = bitpix * gcount * (pcount + sz) if naxis > 0 else 0
        hdus[hdr.get('EXTNAME', 'PRIMARY')] = (hdr, data[pos:pos+nbytes])
        pos += ((nbytes + 2879) // 2880) * 2880
    return hdus


def parse_gbm_ctime(path):
    hdus = read_fits_hdus(path)
    sp_hdr, sp_buf = hdus['SPECTRUM']
    raw = np.frombuffer(
        sp_buf,
        dtype=np.dtype([('C', '>8i2'), ('E', '>f4'), ('Q', '>i2'), ('T', '>f8'), ('ET', '>f8')])
    )
    tzero_c = int(float(sp_hdr.get('TZERO1', '0')))
    tzero_t = float(sp_hdr.get('TZERO4', '0'))
    counts = raw['C'].astype(np.int32) + tzero_c
    t0 = T2001 + tzero_t + raw['T'].astype(np.float64) - 5.0
    t1 = T2001 + tzero_t + raw['ET'].astype(np.float64) - 5.0
    t_mid = 0.5 * (t0 + t1)
    dt = (t1 - t0).astype(np.float64)
    exp = raw['E'].astype(np.float64)
    qual = raw['Q'].astype(np.int32)
    return t_mid, dt, exp, counts, t0, t1, qual


def parse_stix_cpd(path, exclude_bkg_cfl=True):
    """
    Parse Solar Orbiter STIX L1 SCI CPD FITS directly from BINTABLEs.
    Excludes detector indices 8 (CFL) and 9 (BKG, Ba-133 calibration monitor)
    when exclude_bkg_cfl=True so only the 30 imaging solar detectors are summed.
    """
    hdus = read_fits_hdus(path)
    pri_hdr, _ = hdus['PRIMARY']
    t_beg = pd.Timestamp(pri_hdr['DATE-BEG']).tz_localize('UTC').timestamp()
    ear_tdel_hdr = float(pri_hdr.get('EAR_TDEL', '0.0'))
    en_hdr, en_buf = hdus['ENERGIES']
    n_en = int(en_hdr['NAXIS2'])
    en_row = int(en_hdr['NAXIS1'])
    e_lo = np.empty(n_en)
    e_hi = np.empty(n_en)
    for r in range(n_en):
        _, e_lo[r], e_hi[r] = struct.unpack('>Bff', en_buf[r*en_row:(r+1)*en_row])
    dh, db = hdus['DATA']
    nf = int(dh['TFIELDS'])
    fmap = {'B': 'u1', 'I': '>i2', 'J': '>i4', 'K': '>i8', 'E': '>f4', 'D': '>f8', 'A': 'S1'}
    fields = []
    tzeros = {}
    for c in range(1, nf + 1):
        name = dh[f'TTYPE{c}']
        form = dh[f'TFORM{c}']
        m = re.match(r'(\d*)([A-Z])', form)
        cnt = int(m.group(1)) if m.group(1) else 1
        fields.append((name, fmap[m.group(2)]) if cnt == 1 else (name, fmap[m.group(2)], (cnt,)))
        if f'TZERO{c}' in dh:
            tzeros[name] = int(float(dh[f'TZERO{c}']))
    arr = np.frombuffer(db, dtype=np.dtype(fields))
    t_raw = arr['time'].astype(np.int64) + tzeros.get('time', 0)
    dt_raw = arr['timedel'].astype(np.int64) + tzeros.get('timedel', 0)
    t_sec = t_beg + t_raw.astype(np.float64) * 1e-2
    dt_sec = dt_raw.astype(np.float64) * 1e-2
    rcr = arr['rcr'].astype(np.int32)
    cts = arr['counts'].astype(np.int64) + tzeros.get('counts', 0)
    ce = arr['counts_comp_err'].astype(np.float64)
    n_rows = len(arr)
    if cts.shape[1] == 32 * 12 * n_en and exclude_bkg_cfl:
        det_mask = np.ones(32, dtype=bool)
        det_mask[8] = False
        det_mask[9] = False
        cts_4d = cts.reshape((n_rows, 32, 12, n_en))[:, det_mask, :, :]
        ce_4d = ce.reshape((n_rows, 32, 12, n_en))[:, det_mask, :, :]
        cts_e = cts_4d.sum(axis=(1, 2))
        comp_var_e = (ce_4d * ce_4d).sum(axis=(1, 2))
    else:
        cts_e = cts.reshape((n_rows, -1, n_en)).sum(axis=1)
        comp_var_e = (ce.reshape((n_rows, -1, n_en)) ** 2).sum(axis=1)
    return t_sec, dt_sec, rcr, ear_tdel_hdr, e_lo, e_hi, cts_e, comp_var_e


def rebin_gbm_native_0256(t0, t1, dt, exp, qual, cts_all, w_lo, w_hi):
    """Hardware-clock-aligned 0.256 s GBM CTIME rebinning (sums exact groups of 4 x 0.064 s)."""
    m = (t0 >= w_lo) & (t1 <= w_hi) & (qual == 0) & (exp > 0.0)
    idx = np.where(m)[0]
    if len(idx) < 40:
        return None
    out_t, out_dt, out_exp, out_c = [], [], [], []
    i = 0
    n = len(idx)
    while i < n:
        k = idx[i]
        d = dt[k]
        if abs(d - 0.256) < 0.004:
            out_t.append(0.5 * (t0[k] + t1[k]))
            out_dt.append(d)
            out_exp.append(exp[k])
            out_c.append(cts_all[k])
            i += 1
        elif abs(d - 0.064) < 0.003 and i + 3 < n:
            ks = idx[i:i+4]
            if np.all(np.abs(dt[ks] - 0.064) < 0.003) and abs((t1[ks[3]] - t0[ks[0]]) - 0.256) < 0.005:
                out_t.append(0.5 * (t0[ks[0]] + t1[ks[3]]))
                out_dt.append(t1[ks[3]] - t0[ks[0]])
                out_exp.append(float(np.sum(exp[ks])))
                out_c.append(np.sum(cts_all[ks], axis=0))
                i += 4
            else:
                i += 1
        else:
            i += 1
    if len(out_t) < 40:
        return None
    tg = np.array(out_t, dtype=np.float64)
    dtg = np.array(out_dt, dtype=np.float64)
    expg = np.array(out_exp, dtype=np.float64)
    ctsg = np.array(out_c, dtype=np.float64)
    valid_step = np.ones(len(tg), dtype=bool)
    valid_step[1:] = np.abs(np.diff(tg) - 0.256) < 0.015
    valid_exp = (expg >= 0.65 * dtg) & (expg <= 1.05 * dtg)
    return tg, dtg, expg, ctsg, valid_step, valid_exp


def bin_gbm_to_edges(t_mid, exp, cts_1d, t_edges):
    """Assign fine GBM integer count bins directly into target STIX native bin edges."""
    n_out = len(t_edges) - 1
    idx = np.searchsorted(t_edges, t_mid, side='right') - 1
    m = (idx >= 0) & (idx < n_out) & (exp > 0.0)
    c_out = np.bincount(idx[m], weights=cts_1d[m].astype(np.float64), minlength=n_out)
    e_out = np.bincount(idx[m], weights=exp[m], minlength=n_out)
    return c_out, e_out


# =============================================================================
# PART 2: EXACT POISSON-DECONVOLVED STRUCTURE FUNCTIONS (SINGLE & VECTORIZED)
# =============================================================================

def exact_poisson_deconvolved_sf(C, lags, extra_var=None):
    """
    Exact unbiased Poisson shot-noise-deconvolved structure functions:
      S2_true = <(C_j - C_i)^2 - (C_j + C_i)>
      S3_true = <dC^3 - 3*dC*S + 2*dC>
      S4_true = <dC^4 - 6*dC^2*S + 3*S^2 + 8*dC^2 - 6*S>
      K_true  = S4_true / S2_true^2
    Strictly gated by S2_z = S2_true / SE_shot >= 4.0 to eliminate ratio-estimator bias.
    """
    C = np.asarray(C, dtype=np.float64)
    ev = np.zeros_like(C) if extra_var is None else np.asarray(extra_var, dtype=np.float64)
    n_l = len(lags)
    S2 = np.full(n_l, np.nan)
    S3 = np.full(n_l, np.nan)
    S4 = np.full(n_l, np.nan)
    K = np.full(n_l, np.nan)
    S2_z = np.full(n_l, np.nan)
    for i, k in enumerate(lags):
        if k >= len(C) - 5:
            continue
        dC = C[k:] - C[:-k]
        S = C[k:] + C[:-k]
        V_ex = ev[k:] + ev[:-k]
        dC2 = dC * dC
        s2_t = float(np.mean(dC2 - S - V_ex))
        s3_t = float(np.mean(dC * dC2 - 3.0 * dC * S + 2.0 * dC))
        s4_raw = dC2 * dC2 - 6.0 * dC2 * S + 3.0 * S * S + 8.0 * dC2 - 6.0 * S
        if extra_var is not None:
            s4_raw = s4_raw - 6.0 * np.maximum(dC2 - S, 0.0) * V_ex - 3.0 * V_ex * V_ex
        s4_t = float(np.mean(s4_raw))
        se_shot = float(np.sqrt(2.0 * np.mean((S + V_ex) ** 2) / len(dC)))
        S2[i] = s2_t
        S3[i] = s3_t
        S4[i] = s4_t
        S2_z[i] = s2_t / max(se_shot, 1e-12)
        if s2_t > 0.0 and s4_t > 0.0:
            K[i] = s4_t / (s2_t * s2_t)
    return S2, S3, S4, K, S2_z


def exact_poisson_deconvolved_sf_batch(C_batch, lags, extra_var=None):
    """Vectorized batch evaluation over shape (M, N) surrogate arrays -> (M, n_lags)."""
    C_batch = np.asarray(C_batch, dtype=np.float64)
    M, N = C_batch.shape
    ev = None if extra_var is None else np.asarray(extra_var, dtype=np.float64)
    n_l = len(lags)
    S2 = np.full((M, n_l), np.nan)
    S4 = np.full((M, n_l), np.nan)
    K = np.full((M, n_l), np.nan)
    S2_z = np.full((M, n_l), np.nan)
    for i, k in enumerate(lags):
        if k >= N - 5:
            continue
        dC = C_batch[:, k:] - C_batch[:, :-k]
        S = C_batch[:, k:] + C_batch[:, :-k]
        dC2 = dC * dC
        if ev is not None:
            V_ex = (ev[k:] + ev[:-k])[None, :]
            s2_t = np.mean(dC2 - S - V_ex, axis=1)
            s4_raw = (dC2 * dC2 - 6.0 * dC2 * S + 3.0 * S * S + 8.0 * dC2 - 6.0 * S
                      - 6.0 * np.maximum(dC2 - S, 0.0) * V_ex - 3.0 * V_ex * V_ex)
            se_shot = np.sqrt(2.0 * np.mean((S + V_ex) ** 2, axis=1) / dC.shape[1])
        else:
            s2_t = np.mean(dC2 - S, axis=1)
            s4_raw = dC2 * dC2 - 6.0 * dC2 * S + 3.0 * S * S + 8.0 * dC2 - 6.0 * S
            se_shot = np.sqrt(2.0 * np.mean(S * S, axis=1) / dC.shape[1])
        s4_t = np.mean(s4_raw, axis=1)
        S2[:, i] = s2_t
        S4[:, i] = s4_t
        S2_z[:, i] = s2_t / np.maximum(se_shot, 1e-12)
        ok = (s2_t > 0.0) & (s4_t > 0.0)
        K[ok, i] = s4_t[ok] / (s2_t[ok] * s2_t[ok])
    return S2, S4, K, S2_z


def compute_psd_slope(C, dt, f_lo=0.03, f_hi=0.80):
    """White-noise-subtracted Hann-windowed power spectral slope beta (P(f) ~ f^-beta)."""
    x = np.asarray(C, dtype=np.float64) - np.mean(C)
    n = len(x)
    if n < 64:
        return np.nan
    win = np.hanning(n)
    psd = (np.abs(np.fft.rfft(x * win)) ** 2) / np.sum(win * win)
    freqs = np.fft.rfftfreq(n, d=dt)
    wn = float(np.mean(C))
    p_net = psd - wn
    m = (freqs >= f_lo) & (freqs <= min(f_hi, 0.45 / dt)) & (p_net > 0.5 * wn)
    if np.sum(m) < 5:
        return np.nan
    return float(-np.polyfit(np.log(freqs[m]), np.log(p_net[m]), 1)[0])


def phase_random_gaussian_surrogates_batch(C, n_surr, rng):
    """
    LEGACY phase-randomized Gaussian+Poisson surrogate (diagnostic only).
    Retained solely to quantify its sharp-rise false-positive failure (50/50 on
    2 s/30 s FREDs) and allow direct side-by-side comparison with deterministic
    smooth-pulse nulls.
    """
    n = len(C)
    sig = max(8.0, min(50.0, n / 7.0))
    half = int(min(n // 2 - 1, round(3.0 * sig)))
    kx = np.arange(-half, half + 1)
    kern = np.exp(-0.5 * (kx / sig) ** 2)
    kern /= kern.sum()
    lam_env = np.convolve(np.pad(C, half, mode='reflect'), kern, mode='valid')
    lam_env = np.maximum(lam_env, 0.5)

    res = C - lam_env
    f_res = np.fft.rfft(res)
    psd = np.abs(f_res) ** 2
    noise_floor = n * np.mean(lam_env)
    wiener = np.maximum(1.0 - noise_floor / np.maximum(psd, 1e-12), 0.0)
    amp = np.sqrt(wiener) * np.abs(f_res)

    rand_ph = rng.uniform(0.0, 2.0 * np.pi, size=(n_surr, len(f_res)))
    rand_ph[:, 0] = 0.0
    if n % 2 == 0:
        rand_ph[:, -1] = 0.0
    delta_lat = np.fft.irfft(amp[None, :] * np.exp(1j * rand_ph), n=n, axis=1)
    act = np.maximum(lam_env - np.percentile(lam_env, 10), 0.0)
    w_act = np.sqrt(act / max(np.mean(act), 1e-6))
    w_norm = w_act / max(np.sqrt(np.mean(w_act ** 2)), 1e-6)
    lam_surr = np.maximum(lam_env[None, :] + delta_lat * w_norm[None, :], 0.1)
    return rng.poisson(lam_surr).astype(np.float64)


# =============================================================================
# PART 2B: DETERMINISTIC SMOOTH-PULSE (FRED & NORRIS 2005) POISSON NULLS + FIXED-PROFILE RESIDUAL SF
# =============================================================================

def exact_residual_sf(C, mu, lags):
    """
    SymPy-verified exact unbiased Poisson-deconvolved residual structure functions
    for C_i ~ Poisson(mu_i + delta_i) given a FIXED (data-independent) profile mu_i:
      X  = (C_j - C_i) - (mu_j - mu_i), S = C_j + C_i, dC = C_j - C_i
      S2_res = <X^2 - S>                             (exact E = <(delta_j - delta_i)^2>)
      S3_res = <X^3 - 3*X*S + 2*dC>                  (exact E = <(delta_j - delta_i)^3>)
      S4_res = <X^4 - 6*X^2*S + 3*S^2 + 8*X*dC - 6*S> (exact E = <(delta_j - delta_i)^4>)
    Note: When mu_i is fitted in-sample to the same counts C (e.g., Multi-Norris),
    exact unbiasedness and nominal SE calibration do not hold; outputs are descriptive.
    """
    C = np.asarray(C, dtype=np.float64)
    mu = np.asarray(mu, dtype=np.float64)
    n_l = len(lags)
    S2 = np.full(n_l, np.nan); S3 = np.full(n_l, np.nan)
    S4 = np.full(n_l, np.nan); K = np.full(n_l, np.nan); S2_z = np.full(n_l, np.nan)
    for i, k in enumerate(lags):
        if k >= len(C) - 5:
            continue
        dC = C[k:] - C[:-k]
        X = dC - (mu[k:] - mu[:-k])
        S = C[k:] + C[:-k]
        X2 = X * X
        s2_t = float(np.mean(X2 - S))
        s3_t = float(np.mean(X * X2 - 3.0 * X * S + 2.0 * dC))
        s4_t = float(np.mean(X2 * X2 - 6.0 * X2 * S + 3.0 * S * S + 8.0 * X * dC - 6.0 * S))
        se_shot = float(np.sqrt(2.0 * np.mean(S * S) / len(dC)))
        S2[i] = s2_t; S3[i] = s3_t; S4[i] = s4_t
        S2_z[i] = s2_t / max(se_shot, 1e-12)
        if s2_t > 0.0 and s4_t > 0.0:
            K[i] = s4_t / (s2_t * s2_t)
    return S2, S3, S4, K, S2_z


def norris_val_and_grad(tr_rel, dt_bin, C, p, m, n_sub=1):
    """Exact Poisson deviance and analytical gradient for C^infty Norris (2005) pulse sum."""
    if n_sub > 1:
        offs = (np.arange(n_sub) + 0.5) / n_sub - 0.5
        t_eval = tr_rel[:, None] + offs[None, :] * dt_bin
    else:
        t_eval = tr_rel[:, None]
    b = p[0]
    lam_sub = np.full_like(t_eval, b, dtype=np.float64)
    comps = []
    for k in range(m):
        A = p[1 + 4 * k]
        tp = p[2 + 4 * k]
        t1 = np.exp(p[3 + 4 * k])
        t2 = np.exp(p[4 + 4 * k])
        s = np.sqrt(t1 * t2)
        u = t_eval - (tp - s)
        pos_u = u > 1e-6
        f = np.zeros_like(t_eval)
        if np.any(pos_u):
            up = u[pos_u]
            expo = 2.0 * np.sqrt(t1 / t2) - t1 / up - up / t2
            f[pos_u] = np.exp(np.clip(expo, -500.0, 50.0))
        lam_sub += A * f
        comps.append((A, t1, t2, s, u, pos_u, f))
    lam = np.mean(lam_sub, axis=1)
    lam_safe = np.maximum(lam, 1e-9)
    pos_c = C > 0
    dev = 2.0 * float(np.sum(lam_safe - C) + np.sum(C[pos_c] * np.log(C[pos_c] / lam_safe[pos_c])))
    w = (2.0 * (1.0 - C / lam_safe))[:, None] / float(n_sub)
    g = np.empty_like(p)
    g[0] = np.sum(w) * n_sub
    for k, (A, t1, t2, s, u, pos_u, f) in enumerate(comps):
        wf = w * f
        g[1 + 4 * k] = np.sum(wf)
        if np.any(pos_u):
            up = u[pos_u]
            wfp = wf[pos_u]
            dexpo_du = t1 / (up * up) - 1.0 / t2
            g[2 + 4 * k] = A * np.sum(wfp * (-dexpo_du))
            g[3 + 4 * k] = A * np.sum(wfp * (np.sqrt(t1 / t2) - t1 / up + dexpo_du * (0.5 * s)))
            g[4 + 4 * k] = A * np.sum(wfp * (-np.sqrt(t1 / t2) + up / t2 + dexpo_du * (0.5 * s)))
        else:
            g[2 + 4 * k] = g[3 + 4 * k] = g[4 + 4 * k] = 0.0
    return dev, g


def eval_norris_p(tr_rel, dt_bin, p, m, n_sub=1):
    if n_sub > 1:
        offs = (np.arange(n_sub) + 0.5) / n_sub - 0.5
        t_eval = tr_rel[:, None] + offs[None, :] * dt_bin
    else:
        t_eval = tr_rel[:, None]
    lam_sub = np.full_like(t_eval, p[0], dtype=np.float64)
    for k in range(m):
        A, tp, t1, t2 = p[1+4*k], p[2+4*k], np.exp(p[3+4*k]), np.exp(p[4+4*k])
        u = t_eval - (tp - np.sqrt(t1 * t2))
        pos_u = u > 1e-6
        if np.any(pos_u):
            up = u[pos_u]
            lam_sub[pos_u] += A * np.exp(np.clip(2.0 * np.sqrt(t1 / t2) - t1 / up - up / t2, -500.0, 50.0))
    return np.maximum(np.mean(lam_sub, axis=1), 1e-3)


def fit_single_norris(t, C, dt_bin=0.256, min_t1=0.1, min_t2=0.5):
    n_sub = 1 if dt_bin <= 0.35 else 5
    tr_rel = t - t[0]
    dur = float(tr_rel[-1])
    bkg0 = max(1.0, float(np.percentile(C, 15)))
    sm_k = 5 if len(C) >= 50 else 3
    sm = np.convolve(C, np.ones(sm_k) / sm_k, mode='same')
    ipk = int(np.argmax(sm))
    A0 = max(10.0, float(sm[ipk] - bkg0))
    tp0 = float(tr_rel[ipk])
    cmax = float(np.max(C))
    bounds = [
        (0.5, max(bkg0 * 3.0, 50.0)), (1.0, cmax * 3.0), (0.0, dur),
        (np.log(min_t1), np.log(max(dur * 4.0, 20.0))),
        (np.log(min_t2), np.log(max(dur * 2.0, 20.0))),
    ]
    best = None
    for t1_0, t2_0 in [(1.5, 20.0), (0.5, 8.0), (6.0, 30.0), (20.0, 10.0)]:
        x0 = np.array([bkg0, A0, tp0, np.log(max(t1_0, min_t1)), np.log(max(t2_0, min_t2))])
        res = optimize.minimize(
            lambda p: norris_val_and_grad(tr_rel, dt_bin, C, p, 1, n_sub),
            x0, jac=True, method='L-BFGS-B', bounds=bounds
        )
        if best is None or res.fun < best.fun:
            best = res
    return eval_norris_p(tr_rel, dt_bin, best.x, 1, n_sub), float(best.fun), best.x


def fit_multi_norris(t, C, dt_bin=0.256, max_pulses=12, min_t1=0.25, min_t2=0.8, bic_margin=10.0):
    """Greedy-initialized + joint analytical-gradient Poisson-MLE C^infty multi-Norris fit with BIC."""
    n_sub = 1 if dt_bin <= 0.35 else 5
    tr_rel = t - t[0]
    dur = float(tr_rel[-1])
    n = len(C)
    bkg0 = max(1.0, float(np.percentile(C, 15)))
    cmax = float(np.max(C))
    sm_k = 5 if n >= 50 else 1

    lam, dev, p_cur = fit_single_norris(t, C, dt_bin=dt_bin, min_t1=min_t1, min_t2=min_t2)
    m_cur = 1
    bic = dev + (1 + 4 * m_cur) * np.log(n)
    max_p_eff = min(max_pulses, max(1, (n - 4) // 5))

    for m in range(2, max_p_eff + 1):
        resid = C - lam
        sm_r = np.convolve(resid, np.ones(sm_k) / sm_k, mode='same') if sm_k > 1 else resid
        ipk = int(np.argmax(sm_r))
        if sm_r[ipk] <= 2.0 * np.sqrt(max(lam[ipk], 1.0) / sm_k):
            break
        x0 = np.concatenate([p_cur, [max(5.0, float(sm_r[ipk])), float(tr_rel[ipk]),
                                     np.log(max(1.5, min_t1)), np.log(max(4.0, min_t2))]])
        bounds = [(0.5, max(bkg0 * 3.0, 50.0))] + [
            (0.5, cmax * 3.0), (0.0, dur),
            (np.log(min_t1), np.log(max(dur * 4.0, 20.0))),
            (np.log(min_t2), np.log(max(dur * 2.0, 20.0))),
        ] * m
        res = optimize.minimize(
            lambda p: norris_val_and_grad(tr_rel, dt_bin, C, p, m, n_sub),
            x0, jac=True, method='L-BFGS-B', bounds=bounds, options={'maxiter': 200}
        )
        new_bic = float(res.fun) + (1 + 4 * m) * np.log(n)
        if new_bic < bic - bic_margin:
            p_cur = res.x
            m_cur = m
            dev = float(res.fun)
            bic = new_bic
            lam = eval_norris_p(tr_rel, dt_bin, p_cur, m_cur, n_sub)
        else:
            break
    return lam, dev, p_cur, m_cur


def fred_val_and_grad(tr_rel, dt_bin, C, p, m, n_sub=1):
    """Exact Poisson deviance and analytical gradient for b + sum_k A_k * FRED(t; tp_k, tr_k, td_k)."""
    if n_sub > 1:
        offs = (np.arange(n_sub) + 0.5) / n_sub - 0.5
        t_eval = tr_rel[:, None] + offs[None, :] * dt_bin
    else:
        t_eval = tr_rel[:, None]
    b = p[0]
    lam_sub = np.full_like(t_eval, b, dtype=np.float64)
    comps = []
    for k in range(m):
        A = p[1 + 4 * k]
        tp = p[2 + 4 * k]
        tr = np.exp(p[3 + 4 * k])
        td = np.exp(p[4 + 4 * k])
        dt = t_eval - tp
        neg = dt < 0.0
        z = np.empty_like(dt)
        u_neg = dt[neg] / tr
        z[neg] = -0.5 * np.minimum(u_neg * u_neg, 500.0)
        z[~neg] = -np.minimum(dt[~neg] / td, 500.0)
        f = np.exp(z)
        lam_sub += A * f
        comps.append((A, tr, td, dt, neg, f))

    lam = np.mean(lam_sub, axis=1)
    lam_safe = np.maximum(lam, 1e-9)
    pos = C > 0
    dev = 2.0 * float(np.sum(lam_safe - C) + np.sum(C[pos] * np.log(C[pos] / lam_safe[pos])))
    w = (2.0 * (1.0 - C / lam_safe))[:, None] / float(n_sub)

    g = np.empty_like(p)
    g[0] = np.sum(w) * n_sub
    for k, (A, tr, td, dt, neg, f) in enumerate(comps):
        wf = w * f
        g[1 + 4 * k] = np.sum(wf)
        df_dtp = np.where(neg, dt / (tr * tr), 1.0 / td)
        g[2 + 4 * k] = A * np.sum(wf * df_dtp)
        g[3 + 4 * k] = A * np.sum(wf[neg] * (dt[neg] / tr) ** 2)
        g[4 + 4 * k] = A * np.sum(wf[~neg] * (dt[~neg] / td))
    return dev, g


def eval_fred_p(tr_rel, dt_bin, p, m, n_sub=1):
    if n_sub > 1:
        offs = (np.arange(n_sub) + 0.5) / n_sub - 0.5
        t_eval = tr_rel[:, None] + offs[None, :] * dt_bin
    else:
        t_eval = tr_rel[:, None]
    lam_sub = np.full_like(t_eval, p[0], dtype=np.float64)
    for k in range(m):
        A, tp, tr, td = p[1+4*k], p[2+4*k], np.exp(p[3+4*k]), np.exp(p[4+4*k])
        dt = t_eval - tp
        neg = dt < 0.0
        z = np.empty_like(dt)
        z[neg] = -0.5 * np.minimum((dt[neg] / tr) ** 2, 500.0)
        z[~neg] = -np.minimum(dt[~neg] / td, 500.0)
        lam_sub += A * np.exp(z)
    return np.maximum(np.mean(lam_sub, axis=1), 1e-3)


def fit_single_fred(t, C, dt_bin=0.256, min_tr=0.25, min_td=0.5):
    n_sub = 1 if dt_bin <= 0.35 else 5
    tr_rel = t - t[0]
    dur = float(tr_rel[-1])
    bkg0 = max(1.0, float(np.percentile(C, 15)))
    sm_k = 5 if len(C) >= 50 else 3
    sm = np.convolve(C, np.ones(sm_k) / sm_k, mode='same')
    ipk = int(np.argmax(sm))
    A0 = max(10.0, float(sm[ipk] - bkg0))
    tp0 = float(tr_rel[ipk])
    cmax = float(np.max(C))
    bounds = [
        (0.5, max(bkg0 * 3.0, 50.0)),
        (1.0, cmax * 3.0),
        (0.0, dur),
        (np.log(min_tr), np.log(max(dur, 10.0))),
        (np.log(min_td), np.log(max(dur * 2.0, 20.0))),
    ]
    best = None
    for tr0, td0 in [(1.5, 15.0), (5.0, 35.0), (0.8, 5.0), (12.0, 12.0)]:
        x0 = np.array([bkg0, A0, tp0, np.log(max(tr0, min_tr)), np.log(max(td0, min_td))])
        res = optimize.minimize(
            lambda p: fred_val_and_grad(tr_rel, dt_bin, C, p, 1, n_sub),
            x0, jac=True, method='L-BFGS-B', bounds=bounds
        )
        if best is None or res.fun < best.fun:
            best = res
    lam = eval_fred_p(tr_rel, dt_bin, best.x, 1, n_sub)
    return lam, float(best.fun), best.x


def fit_multi_fred(t, C, dt_bin=0.256, max_pulses=12, min_tr=1.0, min_td=1.5, bic_margin=10.0):
    """Greedy-initialized + joint analytical-gradient Poisson-MLE multi-FRED fit with BIC selection."""
    n_sub = 1 if dt_bin <= 0.35 else 5
    tr_rel = t - t[0]
    dur = float(tr_rel[-1])
    n = len(C)
    bkg0 = max(1.0, float(np.percentile(C, 15)))
    cmax = float(np.max(C))
    sm_k = 5 if n >= 50 else 1

    lam, dev, p_cur = fit_single_fred(t, C, dt_bin=dt_bin, min_tr=min_tr, min_td=min_td)
    m_cur = 1
    bic = dev + (1 + 4 * m_cur) * np.log(n)
    max_p_eff = min(max_pulses, max(1, (n - 4) // 5))

    for m in range(2, max_p_eff + 1):
        resid = C - lam
        sm_r = np.convolve(resid, np.ones(sm_k) / sm_k, mode='same') if sm_k > 1 else resid
        ipk = int(np.argmax(sm_r))
        if sm_r[ipk] <= 2.0 * np.sqrt(max(lam[ipk], 1.0) / sm_k):
            break
        A_new = max(5.0, float(sm_r[ipk]))
        tp_new = float(tr_rel[ipk])
        x0 = np.concatenate([p_cur, [A_new, tp_new, np.log(max(1.5, min_tr)), np.log(max(4.0, min_td))]])
        bounds = [(0.5, max(bkg0 * 3.0, 50.0))] + [
            (0.5, cmax * 3.0),
            (0.0, dur),
            (np.log(min_tr), np.log(max(dur, 10.0))),
            (np.log(min_td), np.log(max(dur * 2.0, 20.0))),
        ] * m
        res = optimize.minimize(
            lambda p: fred_val_and_grad(tr_rel, dt_bin, C, p, m, n_sub),
            x0, jac=True, method='L-BFGS-B', bounds=bounds, options={'maxiter': 200}
        )
        new_bic = float(res.fun) + (1 + 4 * m) * np.log(n)
        if new_bic < bic - bic_margin:
            p_cur = res.x
            m_cur = m
            dev = float(res.fun)
            bic = new_bic
            lam = eval_fred_p(tr_rel, dt_bin, p_cur, m_cur, n_sub)
        else:
            break
    return lam, dev, p_cur, m_cur


def eval_surrogate_batch_stats(C_batch, lags, taus, dur_imp, dt, idx_test, K_test, ess_obs,
                               extra_var=None):
    """Evaluate K_null, gamma_K_null, ESS_null, p_K, and p_ess from a batch of surrogates."""
    S2s, S4s, Ks, S2zs = exact_poisson_deconvolved_sf_batch(C_batch, lags, extra_var=extra_var)
    ok_k = (S2zs[:, idx_test] >= 3.0) & np.isfinite(Ks[:, idx_test])
    K_vals = Ks[ok_k, idx_test]
    if np.isfinite(K_test) and len(K_vals) >= 15:
        K_med = float(np.median(K_vals))
        p_K = float((1 + np.sum(K_vals >= K_test)) / (1 + len(K_vals)))
    else:
        K_med = np.nan
        p_K = np.nan

    t_mask = (taus >= max(0.25, dt)) & (taus <= min(8.5, dur_imp / 5.0))
    log_t = np.log(taus)
    ess_vals, gK_vals = [], []
    for r in range(C_batch.shape[0]):
        mk = (S2zs[r] >= 3.0) & np.isfinite(Ks[r]) & (Ks[r] > 0.5) & t_mask
        if np.sum(mk) >= 3:
            gK_vals.append(float(-np.polyfit(log_t[mk], np.log(Ks[r, mk]), 1)[0]))
        ms = (S2zs[r] >= 3.0) & np.isfinite(S2s[r]) & np.isfinite(S4s[r]) & (S2s[r] > 0) & (S4s[r] > 0) & t_mask
        if np.sum(ms) >= 3:
            ess_vals.append(float(np.polyfit(np.log(S2s[r, ms]), np.log(S4s[r, ms]), 1)[0]))

    gK_med = float(np.median(gK_vals)) if len(gK_vals) >= 15 else np.nan
    ess_med = float(np.median(ess_vals)) if len(ess_vals) >= 15 else np.nan
    p_ess = (
        float((1 + np.sum(np.array(ess_vals) <= ess_obs)) / (1 + len(ess_vals)))
        if (np.isfinite(ess_obs) and len(ess_vals) >= 15) else np.nan
    )
    return {
        'K_med': K_med, 'p_K': p_K, 'n_valid_K': int(len(K_vals)),
        'gK_med': gK_med, 'ess_med': ess_med, 'p_ess': p_ess,
    }


# =============================================================================
# PART 3: LOCAL-PROMINENCE BURST DETECTION, L_V, TIME-RESCALING & EXCESS-INTERVAL DIAGNOSTICS
# =============================================================================

def detect_bursts_local_poisson(t_grid, C, dt, z_thr=3.5, smooth_bins=3, wlen_s=25.0, min_sep_s=1.2, bkg_cts=None):
    """Local-prominence two-sample Poisson burst detector (0.000 mean FP on flat Poisson)."""
    if bkg_cts is None:
        bkg_cts = float(np.percentile(C, 15))
    if smooth_bins > 1:
        C_s = np.convolve(C, np.ones(smooth_bins), mode='same')
        bkg_s = bkg_cts * smooth_bins
    else:
        C_s = C.copy()
        bkg_s = bkg_cts
    wlen = max(7, int(round(wlen_s / dt)))
    min_sep = max(smooth_bins, int(round(min_sep_s / dt)))
    pks, props = signal.find_peaks(C_s, distance=min_sep, prominence=1.0, wlen=wlen)
    if len(pks) == 0:
        return np.array([]), np.array([]), np.array([], dtype=int), np.array([])
    proms = props['prominences']
    B_tr = np.maximum(C_s[pks] - proms, 0.0)
    z_loc = proms / np.sqrt(np.maximum(C_s[pks] + B_tr, 1.0))
    z_bkg = (C_s[pks] - bkg_s) / np.sqrt(np.maximum(C_s[pks] + bkg_s, 1.0))
    keep = (z_loc >= z_thr) & (z_bkg >= 4.0)
    pk = pks[keep]
    if len(pk) == 0:
        return np.array([]), np.array([]), np.array([], dtype=int), np.array([])
    fwhms = signal.peak_widths(C_s, pk, rel_height=0.5)[0] * dt
    return t_grid[pk], proms[keep] / (smooth_bins * dt), pk, fwhms


def local_variation_LV(raw_dt):
    """Shinomoto et al. (2003) bandwidth-free Local Variation (E[L_V] == 1.000 exactly for homogeneous Poisson; approximate in locally stationary inhomogeneous limit)."""
    if len(raw_dt) < 3:
        return np.nan
    d1, d2 = raw_dt[:-1], raw_dt[1:]
    return float(3.0 * np.mean(((d1 - d2) / np.maximum(d1 + d2, 1e-12)) ** 2))


def time_rescale_bursts(t_pk, t_lo, t_hi, bw_s=None, bw_mult=3.5):
    """Descriptive time-rescaling using adaptive wide Gaussian-reflected KDE and per-flare unit-mean normalization."""
    if len(t_pk) < 6:
        return None
    raw_dt = np.diff(t_pk)
    dt_med = float(np.median(raw_dt))
    lv = local_variation_LV(raw_dt)
    dur = t_hi - t_lo
    bw_use = float(bw_s) if bw_s is not None else max(60.0, bw_mult * dt_med, 0.25 * dur)

    n_g = max(500, int(dur / 0.25))
    tg = np.linspace(t_lo, t_hi, n_g)
    t_aug = np.concatenate([2.0 * t_lo - t_pk, t_pk, 2.0 * t_hi - t_pk])
    diff = (tg[:, None] - t_aug[None, :]) / bw_use
    lam = np.sum(np.exp(-0.5 * diff * diff), axis=1) / (np.sqrt(2.0 * np.pi) * bw_use)
    lam = np.maximum(lam, 1e-12)
    Lam = np.zeros_like(tg)
    Lam[1:] = np.cumsum(0.5 * (lam[:-1] + lam[1:]) * np.diff(tg))
    Lam_pk = np.interp(t_pk, tg, Lam)
    tau = np.diff(Lam_pk)
    tau = tau / np.mean(tau)

    cv = float(np.std(tau, ddof=1) / np.mean(tau))
    B = (cv - 1.0) / (cv + 1.0)
    if len(tau) >= 4:
        t1, t2 = tau[:-1], tau[1:]
        s1, s2 = np.std(t1, ddof=1), np.std(t2, ddof=1)
        M = float(np.mean((t1 - np.mean(t1)) * (t2 - np.mean(t2))) / (s1 * s2)) if (s1 > 0 and s2 > 0) else np.nan
    else:
        M = np.nan
    return {
        'raw_dt': raw_dt, 'tau': tau, 'n_bursts': len(t_pk),
        'dt_med_s': dt_med, 'dt_mean_s': float(np.mean(raw_dt)),
        'bw_used_s': round(bw_use, 1),
        'L_V': lv, 'CV': cv, 'B': float(B), 'M': M,
    }


def left_truncated_memorylessness_table(tau_all, cuts=(0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.25, 1.5)):
    """Descriptive left-truncated excess-interval summary for tau' = tau - tau_cut | tau > tau_cut (nominal uncalibrated KS vs. Exponential)."""
    x = np.asarray(tau_all, dtype=np.float64)
    rows = []
    for c in cuts:
        sub = x[x > c] - c
        if len(sub) >= 25:
            cv_ex = float(np.std(sub, ddof=1) / np.mean(sub))
            ks = stats.kstest(sub / np.mean(sub), 'expon')
            rows.append({
                'tau_cut': float(c), 'n_excess': int(len(sub)),
                'CV_excess': round(cv_ex, 4),
                'KS_D_vs_Exp': round(float(ks.statistic), 4),
                'KS_p_vs_Exp': float(ks.pvalue),
            })
    return rows


def fit_wtd_models(tau_all):
    x = np.asarray(tau_all, dtype=np.float64)
    x = x[x > 1e-6]
    n = len(x)
    fits = {}

    scale_e = float(np.mean(x))
    ll_e = float(np.sum(stats.expon.logpdf(x, loc=0.0, scale=scale_e)))
    ks_e = stats.kstest(x, 'expon', args=(0.0, scale_e))
    fits['Exponential'] = {
        'k': 1, 'params': {'scale': round(scale_e, 4)}, 'logL': round(ll_e, 2),
        'AIC': round(2 - 2*ll_e, 2), 'BIC': round(np.log(n) - 2*ll_e, 2),
        'KS_D': round(float(ks_e.statistic), 4), 'KS_p': float(ks_e.pvalue),
    }

    a_g, _, sc_g = stats.gamma.fit(x, floc=0.0)
    ll_g = float(np.sum(stats.gamma.logpdf(x, a_g, loc=0.0, scale=sc_g)))
    ks_g = stats.kstest(x, 'gamma', args=(a_g, 0.0, sc_g))
    fits['Gamma'] = {
        'k': 2, 'params': {'shape_a': round(float(a_g), 4), 'scale': round(float(sc_g), 4)}, 'logL': round(ll_g, 2),
        'AIC': round(4 - 2*ll_g, 2), 'BIC': round(2*np.log(n) - 2*ll_g, 2),
        'KS_D': round(float(ks_g.statistic), 4), 'KS_p': float(ks_g.pvalue),
    }

    c_w, _, sc_w = stats.weibull_min.fit(x, floc=0.0)
    ll_w = float(np.sum(stats.weibull_min.logpdf(x, c_w, loc=0.0, scale=sc_w)))
    ks_w = stats.kstest(x, 'weibull_min', args=(c_w, 0.0, sc_w))
    fits['Weibull'] = {
        'k': 2, 'params': {'shape_c': round(float(c_w), 4), 'scale': round(float(sc_w), 4)}, 'logL': round(ll_w, 2),
        'AIC': round(4 - 2*ll_w, 2), 'BIC': round(2*np.log(n) - 2*ll_w, 2),
        'KS_D': round(float(ks_w.statistic), 4), 'KS_p': float(ks_w.pvalue),
    }

    s_ln, _, sc_ln = stats.lognorm.fit(x, floc=0.0)
    ll_ln = float(np.sum(stats.lognorm.logpdf(x, s_ln, loc=0.0, scale=sc_ln)))
    ks_ln = stats.kstest(x, 'lognorm', args=(s_ln, 0.0, sc_ln))
    fits['LogNormal'] = {
        'k': 2, 'params': {'sigma': round(float(s_ln), 4), 'scale': round(float(sc_ln), 4)}, 'logL': round(ll_ln, 2),
        'AIC': round(4 - 2*ll_ln, 2), 'BIC': round(2*np.log(n) - 2*ll_ln, 2),
        'KS_D': round(float(ks_ln.statistic), 4), 'KS_p': float(ks_ln.pvalue),
    }

    c_lm, _, sc_lm = stats.lomax.fit(x, floc=0.0)
    ll_lm = float(np.sum(stats.lomax.logpdf(x, c_lm, loc=0.0, scale=sc_lm)))
    ks_lm = stats.kstest(x, 'lomax', args=(c_lm, 0.0, sc_lm))
    fits['Lomax_PowerLaw'] = {
        'k': 2, 'params': {'alpha_tail': round(float(c_lm + 1.0), 4), 'scale': round(float(sc_lm), 4)}, 'logL': round(ll_lm, 2),
        'AIC': round(4 - 2*ll_lm, 2), 'BIC': round(2*np.log(n) - 2*ll_lm, 2),
        'KS_D': round(float(ks_lm.statistic), 4), 'KS_p': float(ks_lm.pvalue),
    }

    min_aic = min(v['AIC'] for v in fits.values())
    for v in fits.values():
        v['dAIC'] = round(v['AIC'] - min_aic, 2)
    return fits


# =============================================================================
# PART 4: RIGOROUS NULL VALIDATIONS (INCLUDING SHARP-RISE DETERMINISTIC PROFILES)
# =============================================================================

def run_null_validation():
    rng = np.random.default_rng(20261227)
    dt = 0.256
    lags = np.array([1, 2, 3, 4, 6, 9, 14, 21])
    taus = lags * dt
    n_surr = 199  # min p = 1/200 = 0.005 <= 0.01 (fixes original n_surr=80 bug!)

    # (a) Constant-rate Poisson unbiasedness for S2, S3, S4
    s2_c, s3_c, s4_c = [], [], []
    for _ in range(300):
        C = rng.poisson(100.0, size=2000).astype(np.float64)
        s2, s3, s4, _, _ = exact_poisson_deconvolved_sf(C, np.array([1, 4]))
        s2_c.append(s2[0]); s3_c.append(s3[0]); s4_c.append(s4[0])

    # (b) Flat Poisson burst-detector FP (100 realizations)
    t = np.arange(800) * dt  # 204.8 s
    fp_flat_peaks = []
    for _ in range(100):
        C_flat = rng.poisson(85.0, size=800).astype(np.float64)
        tp_f, _, _, _ = detect_bursts_local_poisson(t, C_flat, dt, z_thr=3.5, bkg_cts=85.0)
        fp_flat_peaks.append(len(tp_f))

    # (c) Sharp-rise & smooth deterministic profile suite (50 trials each, n_surr=199)
    # 1. Reviewer's exact sharp FRED (2 s Gaussian rise, 30 s decay, peak 600 over bkg 85)
    lam_rev = 85.0 + 600.0 * np.where(t < 30.0, np.exp(-0.5 * ((t - 30.0) / 2.0) ** 2), np.exp(-(t - 30.0) / 30.0))
    # Exact noiseless SF of reviewer FRED on its active core (~105 s) and full 204.8 s window
    m_rev_core = (t >= 20.0) & (t <= 125.0)
    S2_ex = np.array([np.mean((lam_rev[m_rev_core][k:] - lam_rev[m_rev_core][:-k]) ** 2) for k in lags])
    S4_ex = np.array([np.mean((lam_rev[m_rev_core][k:] - lam_rev[m_rev_core][:-k]) ** 4) for k in lags])
    K_ex = S4_ex / (S2_ex ** 2)
    rev_noiseless_core = {
        'K_1s_exact': round(float(K_ex[3]), 3),
        'gamma_K_exact': round(float(-np.polyfit(np.log(taus), np.log(K_ex), 1)[0]), 4),
        'ess_42_exact': round(float(np.polyfit(np.log(S2_ex), np.log(S4_ex), 1)[0]), 4),
    }

    # 2. Original slow FRED (20 s rise, 55 s decay, peak 1200 over bkg 85)
    lam_slow = 85.0 + 1200.0 * np.where(t < 60.0, np.exp(-0.5 * ((t - 60.0) / 20.0) ** 2), np.exp(-(t - 60.0) / 55.0))
    # 3. Three-pulse smooth deterministic FRED superposition
    lam_3fred = (
        85.0
        + 500.0 * np.where(t < 25.0, np.exp(-0.5 * ((t - 25.0) / 1.5) ** 2), np.exp(-(t - 25.0) / 15.0))
        + 800.0 * np.where(t < 65.0, np.exp(-0.5 * ((t - 65.0) / 2.0) ** 2), np.exp(-(t - 65.0) / 25.0))
        + 400.0 * np.where(t < 110.0, np.exp(-0.5 * ((t - 110.0) / 1.0) ** 2), np.exp(-(t - 110.0) / 12.0))
    )
    # 4. Out-of-family sharp skewed lognormal pulse
    u = np.maximum(t - 20.0, 1e-6)
    ln_raw = np.where(t > 20.0, np.exp(-0.5 * ((np.log(u) - np.log(8.0)) / 0.8) ** 2) / u, 0.0)
    lam_lognorm = 85.0 + 600.0 * ln_raw / np.max(ln_raw)
    # 5. Out-of-family extreme sharp-onset Norris (2005) pulse
    norris_raw = np.where(t > 20.0, np.exp(-1.5 / u - u / 25.0), 0.0)
    lam_norris = 85.0 + 600.0 * norris_raw / np.max(norris_raw)
    # 6. Out-of-family sharp fast-rise power-law-decay pulse (neither Gaussian-rise FRED nor Norris)
    pl_raw = np.where(t > 20.0, ((u / 3.0) ** 2) / (1.0 + (u / 12.0) ** 3), 0.0)
    lam_powerlaw = 85.0 + 600.0 * pl_raw / np.max(pl_raw)

    profile_suite = {}
    n_tr = 50
    for pname, lam_true, use_core in [
        ('reviewer_sharp_FRED_2s_30s_full', lam_rev, False),
        ('reviewer_sharp_FRED_2s_30s_core', lam_rev, True),
        ('slow_FRED_20s_55s', lam_slow, False),
        ('three_smooth_FREDs', lam_3fred, False),
        ('out_of_family_lognormal_sharp', lam_lognorm, False),
        ('out_of_family_norris_sharp', lam_norris, False),
        ('out_of_family_powerlaw_sharp', lam_powerlaw, False),
    ]:
        fp_leg, fp_1f, fp_mf1, fp_mf05, fp_1n, fp_mn = 0, 0, 0, 0, 0, 0
        extra_pks, K_obs_l, K_leg_l, ess_obs_l = [], [], [], []
        for _ in range(n_tr):
            C_full = rng.poisson(lam_true).astype(np.float64)
            tp_b, _, _, _ = detect_bursts_local_poisson(t, C_full, dt, z_thr=3.5, bkg_cts=85.0)
            if pname != 'three_smooth_FREDs':
                extra_pks.append(max(0, len(tp_b) - 1))
            else:
                extra_pks.append(max(0, len(tp_b) - 3))
            if use_core:
                ti, Ci = extract_contiguous_impulsive_core(t, C_full, 85.0, dt=dt)
                if ti is None:
                    ti, Ci = t, C_full
            else:
                ti, Ci = t, C_full
            dur_i = len(Ci) * dt
            S2, _, S4, K_t, S2_z = exact_poisson_deconvolved_sf(Ci, lags)
            idx_1s = 3
            valid_z = np.where((S2_z >= 4.0) & np.isfinite(K_t))[0]
            idx_test = idx_1s if (S2_z[idx_1s] >= 4.0 and np.isfinite(K_t[idx_1s])) else (int(valid_z[0]) if len(valid_z) > 0 else idx_1s)
            K_test = float(K_t[idx_test]) if (S2_z[idx_test] >= 4.0 and np.isfinite(K_t[idx_test])) else np.nan
            ms = (S2_z >= 4.0) & np.isfinite(S2) & np.isfinite(S4) & (S2 > 0) & (S4 > 0) & (taus <= min(8.5, dur_i / 5.0))
            ess_obs = float(np.polyfit(np.log(S2[ms]), np.log(S4[ms]), 1)[0]) if np.sum(ms) >= 3 else np.nan
            K_obs_l.append(K_test)
            ess_obs_l.append(ess_obs)

            # Legacy phase-randomized surrogate (n_surr=199)
            Cb_leg = phase_random_gaussian_surrogates_batch(Ci, n_surr, rng)
            st_leg = eval_surrogate_batch_stats(Cb_leg, lags, taus, dur_i, dt, idx_test, K_test, ess_obs)
            K_leg_l.append(st_leg['K_med'])
            if np.isfinite(st_leg['p_K']) and st_leg['p_K'] <= 0.01 and K_test > 4.0:
                fp_leg += 1

            # 1-FRED + Poisson
            l1, _, _ = fit_single_fred(ti, Ci, dt_bin=dt, min_tr=0.25, min_td=0.5)
            st_1f = eval_surrogate_batch_stats(rng.poisson(np.maximum(l1[None, :], 0.1), size=(n_surr, len(Ci))).astype(np.float64),
                                               lags, taus, dur_i, dt, idx_test, K_test, ess_obs)
            if np.isfinite(st_1f['p_K']) and st_1f['p_K'] <= 0.01 and K_test > 4.0:
                fp_1f += 1

            # Multi-FRED (tr >= 1.0 s) + Poisson
            lM1, _, _, _ = fit_multi_fred(ti, Ci, dt_bin=dt, max_pulses=8, min_tr=1.0, min_td=1.5)
            st_mf1 = eval_surrogate_batch_stats(rng.poisson(np.maximum(lM1[None, :], 0.1), size=(n_surr, len(Ci))).astype(np.float64),
                                                lags, taus, dur_i, dt, idx_test, K_test, ess_obs)
            if np.isfinite(st_mf1['p_K']) and st_mf1['p_K'] <= 0.01 and K_test > 4.0:
                fp_mf1 += 1

            # Multi-FRED (tr >= 0.5 s) + Poisson
            lM05, _, _, _ = fit_multi_fred(ti, Ci, dt_bin=dt, max_pulses=8, min_tr=0.5, min_td=0.8)
            st_mf05 = eval_surrogate_batch_stats(rng.poisson(np.maximum(lM05[None, :], 0.1), size=(n_surr, len(Ci))).astype(np.float64),
                                                 lags, taus, dur_i, dt, idx_test, K_test, ess_obs)
            if np.isfinite(st_mf05['p_K']) and st_mf05['p_K'] <= 0.01 and K_test > 4.0:
                fp_mf05 += 1

            # C^infty 1-Norris (2005) + Poisson
            ln1, _, _ = fit_single_norris(ti, Ci, dt_bin=dt, min_t1=0.1, min_t2=0.5)
            st_1n = eval_surrogate_batch_stats(rng.poisson(np.maximum(ln1[None, :], 0.1), size=(n_surr, len(Ci))).astype(np.float64),
                                               lags, taus, dur_i, dt, idx_test, K_test, ess_obs)
            if np.isfinite(st_1n['p_K']) and st_1n['p_K'] <= 0.01 and K_test > 4.0:
                fp_1n += 1

            # C^infty Multi-Norris (2005) + Poisson
            lnM, _, _, _ = fit_multi_norris(ti, Ci, dt_bin=dt, max_pulses=8, min_t1=0.25, min_t2=0.8)
            st_mn = eval_surrogate_batch_stats(rng.poisson(np.maximum(lnM[None, :], 0.1), size=(n_surr, len(Ci))).astype(np.float64),
                                               lags, taus, dur_i, dt, idx_test, K_test, ess_obs)
            if np.isfinite(st_mn['p_K']) and st_mn['p_K'] <= 0.01 and K_test > 4.0:
                fp_mn += 1

        profile_suite[pname] = {
            'trials': n_tr,
            'K_obs_median': round(float(np.nanmedian(K_obs_l)), 3),
            'K_legacy_surr_median': round(float(np.nanmedian(K_leg_l)), 3),
            'ess_obs_median': round(float(np.nanmedian(ess_obs_l)), 4),
            'fp_p01_legacy_phase_rand': int(fp_leg),
            'fp_p01_1fred_poisson': int(fp_1f),
            'fp_p01_mfred1_poisson': int(fp_mf1),
            'fp_p01_mfred05_poisson': int(fp_mf05),
            'fp_p01_1norris_poisson': int(fp_1n),
            'fp_p01_mnorris_poisson': int(fp_mn),
            'burst_detector_mean_extra_peaks': round(float(np.mean(extra_pks)), 4),
            'burst_detector_frac_ge2_extra': round(float(np.mean([x >= 2 for x in extra_pks])), 4),
        }

    # (d) Red-noise f^-2 Gaussian+Poisson check with fixed n_surr=199
    freqs = np.fft.rfftfreq(len(t), d=dt)
    spec_amp = np.where(freqs > 0, (np.maximum(freqs, 0.02)) ** (-1.0), 0.0)
    fp_rn_leg = 0
    for _ in range(50):
        ph = rng.uniform(0, 2 * np.pi, size=len(freqs)); ph[0] = 0.0; ph[-1] = 0.0
        g_rn = np.fft.irfft(spec_amp * np.exp(1j * ph), n=len(t))
        g_rn /= max(np.std(g_rn), 1e-9)
        act = np.maximum(lam_slow - 85.0, 0.0)
        lam = np.maximum(lam_slow + 0.25 * act * g_rn, 10.0)
        C = rng.poisson(lam).astype(np.float64)
        S2, _, S4, K_t, S2_z = exact_poisson_deconvolved_sf(C, lags)
        if S2_z[3] >= 4.0 and np.isfinite(K_t[3]):
            Cb = phase_random_gaussian_surrogates_batch(C, n_surr, rng)
            st = eval_surrogate_batch_stats(Cb, lags, taus, len(C)*dt, dt, 3, float(K_t[3]), np.nan)
            if np.isfinite(st['p_K']) and st['p_K'] <= 0.01 and K_t[3] > 4.0:
                fp_rn_leg += 1

    # (e) Idealized inhomogeneous-Poisson point-process check for L_V and adaptive CV_tau (no pulse blending/detection)
    cal = {}
    for tag, lam_peak in [('dense_N35', 0.30), ('sparse_N12', 0.10)]:
        lvs, cvs, ms = [], [], []
        for _ in range(250):
            t_cand = np.cumsum(rng.exponential(1.0 / (lam_peak + 0.04), size=400))
            t_cand = t_cand[t_cand < 300.0]
            lam_t = 0.03 + lam_peak * np.exp(-((t_cand - 120.0) / 55.0) ** 2)
            t_ev = t_cand[rng.random(len(t_cand)) < lam_t / (lam_peak + 0.04)]
            res = time_rescale_bursts(t_ev, 0.0, 300.0, bw_s=None, bw_mult=3.5)
            if res is not None:
                lvs.append(res['L_V']); cvs.append(res['CV'])
                if np.isfinite(res['M']): ms.append(res['M'])
        cal[tag] = {
            'L_V_mean': round(float(np.mean(lvs)), 4), 'L_V_med': round(float(np.median(lvs)), 4),
            'CV_mean': round(float(np.mean(cvs)), 4), 'CV_med': round(float(np.median(cvs)), 4),
            'M_mean': round(float(np.mean(ms)), 4),
        }

    return {
        'const_poisson_mean_S2_norm': round(float(np.mean(s2_c) / 100.0), 5),
        'const_poisson_mean_S3_norm': round(float(np.mean(s3_c) / (100.0 ** 1.5)), 5),
        'const_poisson_mean_S4_norm': round(float(np.mean(s4_c) / (100.0 ** 2)), 5),
        'burst_detector_z3p5_flat_mean_fp_peaks': round(float(np.mean(fp_flat_peaks)), 4),
        'burst_detector_z3p5_flat_frac_ge6': round(float(np.mean([x >= 6 for x in fp_flat_peaks])), 4),
        'reviewer_sharp_FRED_noiseless_core': rev_noiseless_core,
        'smooth_profile_null_suite': profile_suite,
        'rednoise_f2_legacy_phase_rand_fp_p01_50trials': int(fp_rn_leg),
        'n_surr_null_suite': n_surr,
        'inhom_poisson_calibration': cal,
    }


# =============================================================================
# PART 5: LIVE DATA ACCESS & SINGLE-FLARE ANALYZER
# =============================================================================

def download_gbm_day(date_str, det='n5', out_dir=None):
    if out_dir is None:
        out_dir = os.path.join(TMP_DIR, 'gbm')
    os.makedirs(out_dir, exist_ok=True)
    y, m, d = date_str.split('-')
    yymmdd = y[2:] + m + d
    existing = glob.glob(os.path.join(out_dir, f'glg_ctime_{det}_{yymmdd}_v*.pha'))
    if existing:
        return sorted(existing)[-1]
    base = f'https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/daily/{y}/{m}/{d}/current/'
    try:
        req = urllib.request.Request(base, headers={'User-Agent': 'Mozilla/5.0'})
        html = urllib.request.urlopen(req, timeout=20, context=CTX).read().decode('utf-8', errors='replace')
        matches = re.findall(rf'href="(glg_ctime_{det}_{yymmdd}_v\d+\.pha)"', html)
        if not matches:
            return None
        fn = sorted(matches)[-1]
        out_path = os.path.join(out_dir, fn)
        req2 = urllib.request.Request(base + fn, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req2, timeout=45, context=CTX) as r:
            open(out_path, 'wb').write(r.read())
        return out_path
    except Exception:
        return None


def ensure_stix_files_for_flares(df_flares, df_cat):
    """Ensure science-cadence STIX L1 SCI CPD FITS files overlapping the 54 catalog flares are cached."""
    stix_dir = os.path.join(TMP_DIR, 'stix')
    os.makedirs(stix_dir, exist_ok=True)
    if len(glob.glob(os.path.join(stix_dir, '*.fits'))) >= 25:
        return sorted(glob.glob(os.path.join(stix_dir, '*.fits')))
    fids = set(df_flares['flare_id'].astype(str))
    sub = df_cat[df_cat['flare_id'].astype(str).isin(fids)].copy()
    dates = sorted(sub['start_UTC'].str[:10].unique())

    def list_day(date_str):
        y, m, d = date_str.split('-')
        url = f'https://pub099.cs.technik.fhnw.ch/data/fits/L1/{y}/{m}/{d}/SCI/'
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
            html = urllib.request.urlopen(req, timeout=15, context=CTX).read().decode('utf-8', errors='replace')
            return (date_str, url, sorted(set(re.findall(r'href="(solo_L1_stix-sci-xray-cpd_[^"]+\.fits)"', html))))
        except Exception:
            return (date_str, url, [])

    with ThreadPoolExecutor(max_workers=4) as ex:
        day_map = {d: (u, fls) for d, u, fls in ex.map(list_day, dates)}
    to_dl = set()
    for _, row in sub.iterrows():
        t_pk = pd.Timestamp(row['peak_UTC']).tz_localize('UTC').timestamp()
        for ds in sorted(set([row['start_UTC'][:10], row['peak_UTC'][:10], row['end_UTC'][:10]])):
            if ds not in day_map:
                continue
            url, fls = day_map[ds]
            for fn in fls:
                m = re.search(r'_(\d{8}T\d{6})-(\d{8}T\d{6})_', fn)
                if not m:
                    continue
                fs = pd.Timestamp(m.group(1), tz='UTC').timestamp()
                fe = pd.Timestamp(m.group(2), tz='UTC').timestamp()
                # Skip coarse 60 s multi-hour background orbit files (> 10,000 s span)
                if fs <= t_pk + 60 and fe >= t_pk - 60 and (fe - fs) < 10000:
                    to_dl.add((url + fn, fn))

    def dl_one(item):
        url, fn = item
        out = os.path.join(stix_dir, fn)
        if os.path.exists(out) and os.path.getsize(out) > 1000:
            return out
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
            with urllib.request.urlopen(req, timeout=45, context=CTX) as r:
                open(out, 'wb').write(r.read())
            return out
        except Exception:
            return None

    with ThreadPoolExecutor(max_workers=4) as ex:
        list(ex.map(dl_one, sorted(to_dl)))
    return sorted(glob.glob(os.path.join(stix_dir, '*.fits')))


def analyze_single_flare_counts(t_imp, C_imp, dt, rng, bkg_cts=None, extra_var=None,
                                n_surr=199, z_thr=3.5, bw_s=None, run_fred_nulls=True):
    """Run exact SNR-gated Poisson-deconvolved SF + deterministic FRED/Norris nulls + plug-in residual SF + PSD + burst analysis."""
    if len(C_imp) < 25:
        return None
    if bkg_cts is None:
        bkg_cts = float(np.percentile(C_imp, 15))
    exc = C_imp - bkg_cts
    pk_val = float(np.max(exc))
    pk_snr = pk_val / np.sqrt(max(bkg_cts, 1.0))
    dur_imp = float(len(C_imp) * dt)

    max_lag = max(6, min(int(round(16.384 / dt)), len(C_imp) // 5))
    lag_list = []
    k = 1
    while k <= max_lag:
        lag_list.append(k)
        k = int(round(k * 1.5)) if k >= 4 else k + 1
    lags = np.array(sorted(set(lag_list)), dtype=int)
    taus = lags * dt

    S2, S3, S4, K_true, S2_z = exact_poisson_deconvolved_sf(C_imp, lags, extra_var=extra_var)

    idx_1s = int(np.argmin(np.abs(taus - max(1.024, dt))))
    valid_z = np.where((S2_z >= 4.0) & np.isfinite(K_true))[0]
    K_1s = float(K_true[idx_1s]) if (S2_z[idx_1s] >= 4.0 and np.isfinite(K_true[idx_1s])) else np.nan
    S3_norm_1s = (
        float(S3[idx_1s] / (S2[idx_1s] ** 1.5))
        if (S2_z[idx_1s] >= 4.0 and np.isfinite(S3[idx_1s]) and S2[idx_1s] > 0)
        else np.nan
    )
    idx_test = idx_1s if (S2_z[idx_1s] >= 4.0 and np.isfinite(K_true[idx_1s])) else (int(valid_z[0]) if len(valid_z) > 0 else idx_1s)
    K_test = float(K_true[idx_test]) if (S2_z[idx_test] >= 4.0 and np.isfinite(K_true[idx_test])) else np.nan
    tau_test_s = float(taus[idx_test])

    m_k = (S2_z >= 4.0) & np.isfinite(K_true) & (K_true > 0.5) & (taus >= max(0.25, dt)) & (taus <= min(8.5, dur_imp / 5.0))
    gamma_K = float(-np.polyfit(np.log(taus[m_k]), np.log(K_true[m_k]), 1)[0]) if np.sum(m_k) >= 3 else np.nan

    m_s = (S2_z >= 4.0) & np.isfinite(S2) & np.isfinite(S4) & (S2 > 0) & (S4 > 0) & (taus >= max(0.25, dt)) & (taus <= min(8.5, dur_imp / 5.0))
    if np.sum(m_s) >= 3:
        zeta2 = float(np.polyfit(np.log(taus[m_s]), np.log(S2[m_s]), 1)[0])
        zeta4 = float(np.polyfit(np.log(taus[m_s]), np.log(S4[m_s]), 1)[0])
        ess_42 = float(np.polyfit(np.log(S2[m_s]), np.log(S4[m_s]), 1)[0])
    else:
        zeta2 = zeta4 = ess_42 = np.nan

    beta_psd = compute_psd_slope(C_imp, dt)

    # Legacy phase-randomized surrogate (diagnostic comparison only)
    Cb_leg = phase_random_gaussian_surrogates_batch(C_imp, n_surr, rng)
    st_leg = eval_surrogate_batch_stats(Cb_leg, lags, taus, dur_imp, dt, idx_test, K_test, ess_42, extra_var=extra_var)

    # Deterministic smooth-pulse Poisson nulls (1-FRED, Multi-FRED tr>=1.0s, Multi-FRED tr>=0.5s)
    fred_out = {}
    if run_fred_nulls:
        n = len(C_imp)
        # 1. Single sharp-rise FRED + Poisson
        l1, d1, _ = fit_single_fred(t_imp, C_imp, dt_bin=dt, min_tr=0.25, min_td=0.5)
        k_t = int(lags[idx_test])
        dL1 = l1[k_t:] - l1[:-k_t]
        s2_1ex = float(np.mean(dL1 * dL1))
        K_1f_ex = float(np.mean(dL1 ** 4) / (s2_1ex * s2_1ex)) if s2_1ex > 0 else np.nan
        Cb_1f = rng.poisson(np.maximum(l1[None, :], 0.1), size=(n_surr, n)).astype(np.float64)
        st_1f = eval_surrogate_batch_stats(Cb_1f, lags, taus, dur_imp, dt, idx_test, K_test, ess_42, extra_var=extra_var)

        # 2. Multi-FRED (tr >= 1.0 s) + Poisson
        lM1, dM1, _, m1 = fit_multi_fred(t_imp, C_imp, dt_bin=dt, max_pulses=12, min_tr=1.0, min_td=1.5)
        Cb_M1 = rng.poisson(np.maximum(lM1[None, :], 0.1), size=(n_surr, n)).astype(np.float64)
        st_M1 = eval_surrogate_batch_stats(Cb_M1, lags, taus, dur_imp, dt, idx_test, K_test, ess_42, extra_var=extra_var)

        # 3. Multi-FRED (tr >= 0.5 s) + Poisson
        lM05, dM05, _, m05 = fit_multi_fred(t_imp, C_imp, dt_bin=dt, max_pulses=12, min_tr=0.5, min_td=0.8)
        Cb_M05 = rng.poisson(np.maximum(lM05[None, :], 0.1), size=(n_surr, n)).astype(np.float64)
        st_M05 = eval_surrogate_batch_stats(Cb_M05, lags, taus, dur_imp, dt, idx_test, K_test, ess_42, extra_var=extra_var)

        # 4. C^infty 1-Norris (2005) & Multi-Norris (2005) + Poisson + Plug-in Residual SF
        ln1, dn1, _ = fit_single_norris(t_imp, C_imp, dt_bin=dt, min_t1=0.1, min_t2=0.5)
        Cb_n1 = rng.poisson(np.maximum(ln1[None, :], 0.1), size=(n_surr, n)).astype(np.float64)
        st_n1 = eval_surrogate_batch_stats(Cb_n1, lags, taus, dur_imp, dt, idx_test, K_test, ess_42, extra_var=extra_var)

        lnM, dnM, _, mN = fit_multi_norris(t_imp, C_imp, dt_bin=dt, max_pulses=12, min_t1=0.25, min_t2=0.8)
        Cb_nM = rng.poisson(np.maximum(lnM[None, :], 0.1), size=(n_surr, n)).astype(np.float64)
        st_nM = eval_surrogate_batch_stats(Cb_nM, lags, taus, dur_imp, dt, idx_test, K_test, ess_42, extra_var=extra_var)

        # Plug-in residual SF diagnostic after subtracting in-sample Multi-Norris (exact unbiasedness holds only for fixed mu)
        s2r, _, s4r, kr, zr = exact_residual_sf(C_imp, lnM, lags)
        res_s2z = float(zr[idx_test]) if np.isfinite(zr[idx_test]) else np.nan
        res_vfrac = float(s2r[idx_test] / max(S2[idx_test], 1e-6)) if (np.isfinite(s2r[idx_test]) and np.isfinite(S2[idx_test]) and S2[idx_test] > 0) else np.nan
        res_K = float(kr[idx_test]) if (np.isfinite(zr[idx_test]) and zr[idx_test] >= 4.0 and np.isfinite(kr[idx_test])) else np.nan

        fred_out = {
            'rchi2_1fred': round(d1 / max(1, n - 5), 2),
            'K_1fred_exact': round(K_1f_ex, 3) if np.isfinite(K_1f_ex) else np.nan,
            'K_1fred_med': round(st_1f['K_med'], 3) if np.isfinite(st_1f['K_med']) else np.nan,
            'gK_1fred_med': round(st_1f['gK_med'], 4) if np.isfinite(st_1f['gK_med']) else np.nan,
            'ess_1fred_med': round(st_1f['ess_med'], 4) if np.isfinite(st_1f['ess_med']) else np.nan,
            'p_K_1fred': round(st_1f['p_K'], 4) if np.isfinite(st_1f['p_K']) else np.nan,
            'flag_1fred_p01': bool(np.isfinite(st_1f['p_K']) and st_1f['p_K'] <= 0.01 and np.isfinite(K_test) and K_test > 4.0),
            'flag_1fred_p05': bool(np.isfinite(st_1f['p_K']) and st_1f['p_K'] <= 0.05 and np.isfinite(K_test) and K_test > 3.5),
            'M_mfred1': int(m1),
            'rchi2_mfred1': round(dM1 / max(1, n - (1 + 4 * m1)), 2),
            'K_mfred1_med': round(st_M1['K_med'], 3) if np.isfinite(st_M1['K_med']) else np.nan,
            'gK_mfred1_med': round(st_M1['gK_med'], 4) if np.isfinite(st_M1['gK_med']) else np.nan,
            'ess_mfred1_med': round(st_M1['ess_med'], 4) if np.isfinite(st_M1['ess_med']) else np.nan,
            'p_K_mfred1': round(st_M1['p_K'], 4) if np.isfinite(st_M1['p_K']) else np.nan,
            'p_ess_mfred1': round(st_M1['p_ess'], 4) if np.isfinite(st_M1['p_ess']) else np.nan,
            'flag_mfred1_p01': bool(np.isfinite(st_M1['p_K']) and st_M1['p_K'] <= 0.01 and np.isfinite(K_test) and K_test > 4.0),
            'flag_mfred1_p05': bool(np.isfinite(st_M1['p_K']) and st_M1['p_K'] <= 0.05 and np.isfinite(K_test) and K_test > 3.5),
            'M_mfred05': int(m05),
            'rchi2_mfred05': round(dM05 / max(1, n - (1 + 4 * m05)), 2),
            'K_mfred05_med': round(st_M05['K_med'], 3) if np.isfinite(st_M05['K_med']) else np.nan,
            'gK_mfred05_med': round(st_M05['gK_med'], 4) if np.isfinite(st_M05['gK_med']) else np.nan,
            'ess_mfred05_med': round(st_M05['ess_med'], 4) if np.isfinite(st_M05['ess_med']) else np.nan,
            'p_K_mfred05': round(st_M05['p_K'], 4) if np.isfinite(st_M05['p_K']) else np.nan,
            'p_ess_mfred05': round(st_M05['p_ess'], 4) if np.isfinite(st_M05['p_ess']) else np.nan,
            'flag_mfred05_p01': bool(np.isfinite(st_M05['p_K']) and st_M05['p_K'] <= 0.01 and np.isfinite(K_test) and K_test > 4.0),
            'flag_mfred05_p05': bool(np.isfinite(st_M05['p_K']) and st_M05['p_K'] <= 0.05 and np.isfinite(K_test) and K_test > 3.5),
            'rchi2_1norris': round(dn1 / max(1, n - 5), 2),
            'p_K_1norris': round(st_n1['p_K'], 4) if np.isfinite(st_n1['p_K']) else np.nan,
            'flag_1norris_p01': bool(np.isfinite(st_n1['p_K']) and st_n1['p_K'] <= 0.01 and np.isfinite(K_test) and K_test > 4.0),
            'M_mnorris': int(mN),
            'rchi2_mnorris': round(dnM / max(1, n - (1 + 4 * mN)), 2),
            'K_mnorris_med': round(st_nM['K_med'], 3) if np.isfinite(st_nM['K_med']) else np.nan,
            'gK_mnorris_med': round(st_nM['gK_med'], 4) if np.isfinite(st_nM['gK_med']) else np.nan,
            'ess_mnorris_med': round(st_nM['ess_med'], 4) if np.isfinite(st_nM['ess_med']) else np.nan,
            'p_K_mnorris': round(st_nM['p_K'], 4) if np.isfinite(st_nM['p_K']) else np.nan,
            'p_ess_mnorris': round(st_nM['p_ess'], 4) if np.isfinite(st_nM['p_ess']) else np.nan,
            'flag_mnorris_p01': bool(np.isfinite(st_nM['p_K']) and st_nM['p_K'] <= 0.01 and np.isfinite(K_test) and K_test > 4.0),
            'flag_mnorris_p05': bool(np.isfinite(st_nM['p_K']) and st_nM['p_K'] <= 0.05 and np.isfinite(K_test) and K_test > 3.5),
            'res_S2_z_mnorris': round(res_s2z, 2) if np.isfinite(res_s2z) else np.nan,
            'res_var_frac_mnorris': round(res_vfrac, 4) if np.isfinite(res_vfrac) else np.nan,
            'res_K_mnorris': round(res_K, 3) if np.isfinite(res_K) else np.nan,
        }

    # Local-prominence elementary burst analysis
    sm_bins = 3 if dt < 0.35 else 1
    t_pk, A_pk, _, fwhms = detect_bursts_local_poisson(
        t_imp, C_imp, dt, z_thr=z_thr, smooth_bins=sm_bins, wlen_s=25.0, min_sep_s=max(1.2, 2.0 * dt), bkg_cts=bkg_cts
    )
    tr = time_rescale_bursts(t_pk, float(t_imp[0]), float(t_imp[-1]), bw_s=bw_s, bw_mult=3.5)
    if tr is not None and len(A_pk) >= 6:
        r_Adt = float(np.corrcoef(np.log(np.maximum(A_pk[1:], 1e-6)), np.log(np.maximum(tr['raw_dt'], 1e-6)))[0, 1])
        r_dtA = float(np.corrcoef(np.log(np.maximum(A_pk[:-1], 1e-6)), np.log(np.maximum(tr['raw_dt'], 1e-6)))[0, 1])
        amp_cv = float(np.std(A_pk, ddof=1) / np.mean(A_pk))
    else:
        r_Adt = r_dtA = amp_cv = np.nan

    return {
        'dur_imp_s': round(dur_imp, 2), 'n_bins': int(len(C_imp)),
        'bkg_cts_bin': round(bkg_cts, 2), 'peak_exc_cts_bin': round(pk_val, 1), 'peak_snr': round(pk_snr, 1),
        'K_1s': round(K_1s, 3) if np.isfinite(K_1s) else np.nan,
        'K_test': round(K_test, 3) if np.isfinite(K_test) else np.nan,
        'tau_test_s': round(tau_test_s, 3),
        'S3_norm_1s': round(S3_norm_1s, 4) if np.isfinite(S3_norm_1s) else np.nan,
        'gamma_K': round(gamma_K, 4) if np.isfinite(gamma_K) else np.nan,
        'zeta2': round(zeta2, 4) if np.isfinite(zeta2) else np.nan,
        'zeta4': round(zeta4, 4) if np.isfinite(zeta4) else np.nan,
        'ess_42': round(ess_42, 4) if np.isfinite(ess_42) else np.nan,
        'beta_psd': round(beta_psd, 4) if np.isfinite(beta_psd) else np.nan,
        'K_surr_phase_rand': round(st_leg['K_med'], 3) if np.isfinite(st_leg['K_med']) else np.nan,
        'ess_surr_phase_rand': round(st_leg['ess_med'], 4) if np.isfinite(st_leg['ess_med']) else np.nan,
        'p_K_phase_rand': round(st_leg['p_K'], 4) if np.isfinite(st_leg['p_K']) else np.nan,
        'p_ess_phase_rand': round(st_leg['p_ess'], 4) if np.isfinite(st_leg['p_ess']) else np.nan,
        'flag_phase_rand_p01': bool(np.isfinite(st_leg['p_K']) and st_leg['p_K'] <= 0.01 and np.isfinite(K_test) and K_test > 4.0),
        'flag_phase_rand_p05': bool(np.isfinite(st_leg['p_K']) and st_leg['p_K'] <= 0.05 and np.isfinite(K_test) and K_test > 3.5),
        **fred_out,
        'n_bursts': int(len(t_pk)),
        'fwhm_med_s': round(float(np.median(fwhms)), 3) if len(fwhms) else np.nan,
        'dt_med_s': round(tr['dt_med_s'], 3) if tr else np.nan,
        'L_V': round(tr['L_V'], 4) if tr else np.nan,
        'CV_tau': round(tr['CV'], 4) if tr else np.nan,
        'B_tau': round(tr['B'], 4) if tr else np.nan,
        'M_tau': round(tr['M'], 4) if (tr and np.isfinite(tr['M'])) else np.nan,
        'r_Adt': round(r_Adt, 4) if np.isfinite(r_Adt) else np.nan,
        'r_dtA': round(r_dtA, 4) if np.isfinite(r_dtA) else np.nan,
        'amp_cv': round(amp_cv, 4) if np.isfinite(amp_cv) else np.nan,
        '_tau': tr['tau'] if tr else np.array([]),
        '_raw_dt': tr['raw_dt'] if tr else np.array([]),
        '_fwhms': fwhms,
        '_t_imp': t_imp, '_C_imp': C_imp, '_bkg': bkg_cts,
    }


def extract_contiguous_impulsive_core(t_seg, C_seg, bkg, dt=0.256):
    """Extract contiguous active impulsive core using 2 s-smoothed excess >= max(0.05*pk, 4*sig), bridging <=15 s gaps."""
    exc = C_seg - bkg
    sm_n = max(1, int(round(2.0 / dt)))
    exc_sm = np.convolve(exc, np.ones(sm_n) / sm_n, mode='same')
    pk_sm = float(np.max(exc_sm))
    sig_sm = np.sqrt(max(bkg, 1.0) / sm_n)
    thr_sm = max(0.05 * pk_sm, 4.0 * sig_sm)
    act = exc_sm >= thr_sm
    if np.sum(act) < max(12, int(round(5.0 / dt))):
        return None, None
    ipk = int(np.argmax(exc_sm))
    max_gap = int(round(15.0 / dt))
    i0 = ipk
    gap = 0
    for j in range(ipk, -1, -1):
        if act[j]:
            i0 = j; gap = 0
        else:
            gap += 1
            if gap > max_gap:
                break
    i1 = ipk
    gap = 0
    for j in range(ipk, len(act)):
        if act[j]:
            i1 = j; gap = 0
        else:
            gap += 1
            if gap > max_gap:
                break
    pad = int(round(4.0 / dt))
    i0 = max(0, i0 - pad)
    i1 = min(len(C_seg), i1 + pad + 1)
    if (i1 - i0) * dt < 25.0:
        return None, None
    return t_seg[i0:i1], C_seg[i0:i1]


def main():
    os.makedirs(SCRIPT_DIR, exist_ok=True)
    os.makedirs(os.path.join(TMP_DIR, 'gbm'), exist_ok=True)
    os.makedirs(os.path.join(TMP_DIR, 'stix'), exist_ok=True)
    t0_all = time.time()
    rng = np.random.default_rng(20261227)

    print("=== 1. EXACT POISSON, SHARP-RISE DETERMINISTIC SMOOTH-PULSE, & BURST NULL VALIDATIONS ===", flush=True)
    null_val = run_null_validation()
    print(f"  Const-Poisson bias: S2/mu={null_val['const_poisson_mean_S2_norm']}, "
          f"S3/mu^1.5={null_val['const_poisson_mean_S3_norm']}, S4/mu^2={null_val['const_poisson_mean_S4_norm']}")
    print(f"  Reviewer 2s/30s FRED noiseless core: {null_val['reviewer_sharp_FRED_noiseless_core']}")
    for pname, pv in null_val['smooth_profile_null_suite'].items():
        print(f"  {pname:34s}: legacy={pv['fp_p01_legacy_phase_rand']:2d}/50, "
              f"1-FRED={pv['fp_p01_1fred_poisson']:2d}/50, MF(1s)={pv['fp_p01_mfred1_poisson']:2d}/50, "
              f"MF(0.5s)={pv['fp_p01_mfred05_poisson']:2d}/50, 1-Norris={pv['fp_p01_1norris_poisson']:2d}/50, "
              f"M-Norris={pv['fp_p01_mnorris_poisson']:2d}/50 | K={pv['K_obs_median']:.2f} (leg={pv['K_legacy_surr_median']:.2f})", flush=True)
    print(f"  Red-noise f^-2 legacy surrogate FP (n_surr=199): {null_val['rednoise_f2_legacy_phase_rand_fp_p01_50trials']}/50", flush=True)

    # Load STIX science flare catalog (download if absent)
    csv_path = os.path.join(TMP_DIR, 'stix_flarelist.csv')
    if not os.path.exists(csv_path):
        url = 'https://raw.githubusercontent.com/hayesla/stix_flarelist_science/main/STIX_flarelist_w_locations_20210214_20260228_version1_python.csv'
        req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req, timeout=30, context=CTX) as r:
            open(csv_path, 'wb').write(r.read())
    df_cat = pd.read_csv(csv_path)
    df_cat['net25'] = pd.to_numeric(df_cat['25-50 keV'], errors='coerce') - pd.to_numeric(df_cat['bkg 25-50 keV'], errors='coerce')
    df_cat['vis'] = df_cat['visible_from_earth'].astype(str).str.lower() == 'true'
    df_cat['goes'] = df_cat['GOES_class_time_of_flare'].astype(str)
    df_cat['is_MX'] = df_cat['goes'].str.startswith('M') | df_cat['goes'].str.startswith('X')
    df_cat['date'] = df_cat['start_UTC'].str[:10]
    cand = df_cat[df_cat['vis'] & df_cat['is_MX'] & (df_cat['net25'] > 250)].copy()

    # Ensure exact 41 catalog dates of Fermi/GBM CTIME n5 files are present
    gbm_files = []
    for d in CATALOG_DATES_54:
        p = download_gbm_day(d, det='n5', out_dir=os.path.join(TMP_DIR, 'gbm'))
        if p is not None:
            gbm_files.append(p)
    gbm_files = sorted(gbm_files)

    print(f"\n=== 2. RERUNNING ALL 54 PURE-SOLAR M/X FLARES ACROSS {len(gbm_files)} FERMI/GBM DATES ===", flush=True)
    flare_rows = []
    pooled_tau, pooled_raw_dt, pooled_fwhm = [], [], []
    saved_lc = []
    seen_peaks = []
    saa_rejected = 0
    gbm_day_cache = {}
    flare_lc_map = {}

    for gp in gbm_files:
        ym = os.path.basename(gp).split('_')[3]
        date_s = f"20{ym[:2]}-{ym[2:4]}-{ym[4:6]}"
        sub = cand[cand['date'] == date_s].sort_values('net25', ascending=False)
        if len(sub) == 0:
            continue
        try:
            tm, dtg, expg, ctsg, t0g, t1g, qualg = parse_gbm_ctime(gp)
        except Exception:
            continue
        gbm_day_cache[ym] = (tm, dtg, expg, ctsg, t0g, t1g, qualg)

        for _, row in sub.iterrows():
            tdel = float(row['EAR_TDEL']) if pd.notna(row['EAR_TDEL']) else 0.0
            t_s = pd.Timestamp(row['start_UTC']).tz_localize('UTC').timestamp() + tdel
            t_e = pd.Timestamp(row['end_UTC']).tz_localize('UTC').timestamp() + tdel
            w_lo, w_hi = t_s - 60.0, min(t_e + 60.0, t_s + 1800.0)
            nat = rebin_gbm_native_0256(t0g, t1g, dtg, expg, qualg, ctsg, w_lo, w_hi)
            if nat is None:
                continue
            tg, _, exp_b, cts8, valid_step, valid_exp = nat
            C23 = cts8[:, 2] + cts8[:, 3]
            C1 = cts8[:, 1]
            C56 = cts8[:, 5] + cts8[:, 6]
            if np.sum(valid_exp) < 100:
                continue
            C23_sm = np.convolve(np.where(valid_exp, C23, np.median(C23[valid_exp])), np.ones(8) / 8.0, mode='same')
            i_pk = int(np.argmax(np.where(valid_exp, C23_sm, -1.0)))
            tpk_obs = float(tg[i_pk])
            if any(abs(tpk_obs - tp) < 240.0 for tp in seen_peaks):
                continue
            v0, v1 = i_pk, i_pk
            while v0 > 0 and valid_step[v0] and valid_exp[v0 - 1]: v0 -= 1
            while v1 < len(tg) - 1 and valid_step[v1 + 1] and valid_exp[v1 + 1]: v1 += 1
            if (v1 - v0 + 1) * 0.256 < 40.0:
                continue
            t_seg, C_seg = tg[v0:v1+1], C23[v0:v1+1]
            C1_seg, C56_seg = C1[v0:v1+1], C56[v0:v1+1]
            bkg23 = float(np.percentile(C_seg, 15))
            pk23 = float(np.max(C_seg - bkg23))
            pk1 = float(np.max(C1_seg - float(np.percentile(C1_seg, 15))))
            pk56 = float(np.max(C56_seg - float(np.percentile(C56_seg, 15))))
            snr23 = pk23 / np.sqrt(max(bkg23, 1.0))
            if snr23 < 15.0:
                continue
            if bkg23 > 145.0 or pk1 < 0.35 * pk23 or pk56 > 0.25 * pk23:
                saa_rejected += 1
                continue
            t_imp, C_imp = extract_contiguous_impulsive_core(t_seg, C_seg, bkg23, dt=0.256)
            if t_imp is None:
                continue
            if float(np.min(C_imp)) < 0.35 * bkg23:
                saa_rejected += 1
                continue
            imax_imp = int(np.argmax(C_imp))
            cut_left = (v0 > 0) and (not valid_exp[v0 - 1]) and (abs(t_imp[0] - t_seg[0]) < 2.0)
            cut_right = (v1 < len(tg) - 1) and (not valid_exp[v1 + 1]) and (abs(t_imp[-1] - t_seg[-1]) < 2.0)
            if (imax_imp < 15 and cut_left) or (imax_imp > len(C_imp) - 16 and cut_right):
                saa_rejected += 1
                continue
            seen_peaks.append(tpk_obs)
            res = analyze_single_flare_counts(
                t_imp, C_imp, 0.256, rng, bkg_cts=bkg23, n_surr=199, z_thr=3.5, bw_s=None, run_fred_nulls=True
            )
            if res is None:
                continue
            fid = str(row['flare_id'])
            rec = {
                'flare_id': fid, 'date': date_s, 'goes_class': row['goes'],
                'stix_net25': round(float(row['net25']), 1), 'att_in': bool(row['att_in']),
                'EAR_TDEL_s': round(tdel, 2),
                'r_soft_12_27': round(pk1 / max(pk23, 1.0), 2),
                'r_hard_300_1000': round(pk56 / max(pk23, 1.0), 4),
                **{k: v for k, v in res.items() if not k.startswith('_')}
            }
            flare_rows.append(rec)
            if len(res['_tau']) >= 5:
                pooled_tau.append(res['_tau'])
                pooled_raw_dt.append(res['_raw_dt'])
            if len(res['_fwhms']) > 0:
                pooled_fwhm.append(res['_fwhms'])
            saved_lc.append((fid, res['_t_imp'], res['_C_imp'], res['_bkg']))
            flare_lc_map[fid] = (res['_t_imp'], res['_C_imp'], res['_bkg'], rec)

    df_out = pd.DataFrame(flare_rows)
    df_out.to_csv(os.path.join(SCRIPT_DIR, 'flare_hxr_catalog_stats.csv'), index=False)
    print(f"  Pure-solar deduplicated population: N = {len(df_out)} (X={df_out['goes_class'].str.startswith('X').sum()}, "
          f"M={df_out['goes_class'].str.startswith('M').sum()}; rejected {saa_rejected} events on the 41 catalog dates)", flush=True)
    print(f"  Excess-K counts (p<=0.01 / p<=0.05): "
          f"legacy_phase_rand={df_out['flag_phase_rand_p01'].sum()}/{df_out['flag_phase_rand_p05'].sum()} | "
          f"1-FRED={df_out['flag_1fred_p01'].sum()}/{df_out['flag_1fred_p05'].sum()} (tested={df_out['p_K_1fred'].notna().sum()}) | "
          f"MF(1s)={df_out['flag_mfred1_p01'].sum()}/{df_out['flag_mfred1_p05'].sum()} (tested={df_out['p_K_mfred1'].notna().sum()}) | "
          f"MF(0.5s)={df_out['flag_mfred05_p01'].sum()}/{df_out['flag_mfred05_p05'].sum()} (tested={df_out['p_K_mfred05'].notna().sum()}) | "
          f"M-Norris={df_out['flag_mnorris_p01'].sum()}/{df_out['flag_mnorris_p05'].sum()} (tested={df_out['p_K_mnorris'].notna().sum()})", flush=True)

    # =========================================================================
    # PART 3: STRICT IN-CATALOG (54) MATCHED-WINDOW MATCHED-LAG STIX CROSS-CHECK
    # =========================================================================
    print("\n=== 3. STRICT IN-CATALOG (54) MATCHED-WINDOW MATCHED-LAG STIX vs FERMI/GBM CROSS-CHECK ===", flush=True)
    stix_files = ensure_stix_files_for_flares(df_out, df_cat)
    stix_parsed = []
    for sf in stix_files:
        try:
            ts, dts, rcr, ear_tdel, elo, ehi, ctse, cvare = parse_stix_cpd(sf, exclude_bkg_cfl=True)
            m25 = (elo >= 24.0) & (ehi <= 85.0)
            c25 = ctse[:, m25].sum(axis=1).astype(np.float64)
            v25 = cvare[:, m25].sum(axis=1).astype(np.float64)
            stix_parsed.append((os.path.basename(sf), ts + ear_tdel, dts, rcr, ear_tdel, c25, v25))
        except Exception:
            continue

    stix_cv_rows = []
    for _, row_54 in df_out.iterrows():
        fid = str(row_54['flare_id'])
        if bool(row_54['att_in']):
            continue
        date_s = str(row_54['date'])
        ym = date_s[2:4] + date_s[5:7] + date_s[8:10]
        if ym not in gbm_day_cache:
            continue
        t_imp, C_imp, bkg_cat, rec_cat = flare_lc_map[fid]
        t_lo, t_hi = float(t_imp[0]), float(t_imp[-1])
        tm, dtg, expg, ctsg, _, _, qualg = gbm_day_cache[ym]
        c23 = (ctsg[:, 2] + ctsg[:, 3]).astype(np.float64)
        mq = (qualg == 0)

        best = None
        for fn, ts_e, dts, rcr, ear_tdel, c25, v25 in stix_parsed:
            m = (ts_e >= t_lo - 0.5 * dts - 0.5) & (ts_e <= t_hi + 0.5 * dts + 0.5)
            if np.sum(m) < 18:
                continue
            ts_m, dts_m, rcr_m, c_m, v_m = ts_e[m], dts[m], rcr[m], c25[m], v25[m]
            ipk = int(np.argmax(c_m))
            dt_pk = float(dts_m[ipk])
            rcr_pk = int(rcr_m[ipk])
            if dt_pk > 4.05 or rcr_pk != 0 or c_m[ipk] < 120.0:
                continue
            i0, i1 = ipk, ipk
            while i0 > 0 and abs(dts_m[i0-1] - dt_pk) < 0.05 and rcr_m[i0-1] == 0 and (ts_m[i0] - ts_m[i0-1]) < 1.5*dt_pk + 0.2:
                i0 -= 1
            while i1 < len(ts_m) - 1 and abs(dts_m[i1+1] - dt_pk) < 0.05 and rcr_m[i1+1] == 0 and (ts_m[i1+1] - ts_m[i1]) < 1.5*dt_pk + 0.2:
                i1 += 1
            n_seg = i1 - i0 + 1
            cov = (ts_m[i1] - ts_m[i0] + dt_pk) / max(t_hi - t_lo, 1.0)
            if n_seg < 18 or cov < 0.75:
                continue
            cand_s = (dt_pk, -cov, fn, ts_m[i0:i1+1], c_m[i0:i1+1], v_m[i0:i1+1], dt_pk, ear_tdel, cov)
            if best is None or cand_s[:2] < best[:2]:
                best = cand_s
        if best is None:
            continue

        _, _, fn, ts_use, cs_use, vs_use, dt_pk, ear_tdel, cov = best
        t_edges = np.empty(len(ts_use) + 1)
        t_edges[:-1] = ts_use - 0.5 * dt_pk
        t_edges[-1] = ts_use[-1] + 0.5 * dt_pk
        cg_use, eg_use = bin_gbm_to_edges(tm[mq], expg[mq], c23[mq], t_edges)
        if np.mean((eg_use >= 0.65 * dt_pk) & (eg_use <= 1.35 * dt_pk)) < 0.95:
            continue
        r_corr = float(np.corrcoef(cs_use, cg_use)[0, 1])
        if not np.isfinite(r_corr) or r_corr < 0.75:
            continue

        lags_c = np.array([1, 2, 3, 4, 6, 9, 14])
        lags_c = lags_c[lags_c < len(ts_use) // 4]
        taus_c = lags_c * dt_pk
        dur_u = len(ts_use) * dt_pk
        S2g, _, S4g, Kg, s2zg = exact_poisson_deconvolved_sf(cg_use, lags_c)
        S2s, _, S4s, Ks, s2zs = exact_poisson_deconvolved_sf(cs_use, lags_c, extra_var=vs_use)
        both_ok = np.where((s2zg >= 4.0) & (s2zs >= 4.0) & np.isfinite(Kg) & np.isfinite(Ks))[0]
        if len(both_ok) == 0:
            continue
        j_m = int(both_ok[int(np.argmin(np.abs(taus_c[both_ok] - max(1.024, dt_pk))))])
        tau_m = float(taus_c[j_m])
        Kg_m = float(Kg[j_m])
        Ks_m = float(Ks[j_m])

        # Native 0.256 s GBM K on the EXACT same window and lag tau_m
        m_nat = (t_imp >= t_edges[0] - 0.01) & (t_imp <= t_edges[-1] + 0.01)
        C_nat = C_imp[m_nat]
        k_nat = max(1, int(round(tau_m / 0.256)))
        _, _, _, K_nat_arr, s2z_nat = exact_poisson_deconvolved_sf(C_nat, np.array([k_nat]))
        K_nat_m = float(K_nat_arr[0]) if (s2z_nat[0] >= 4.0 and np.isfinite(K_nat_arr[0])) else np.nan

        # Paired matched-lag ESS on identical lag range valid in both instruments
        ms_both = (s2zg >= 4.0) & (s2zs >= 4.0) & (S2g > 0) & (S4g > 0) & (S2s > 0) & (S4s > 0) & (taus_c <= min(8.5, dur_u / 5.0))
        if np.sum(ms_both) >= 3:
            ess_g = float(np.polyfit(np.log(S2g[ms_both]), np.log(S4g[ms_both]), 1)[0])
            ess_s = float(np.polyfit(np.log(S2s[ms_both]), np.log(S4s[ms_both]), 1)[0])
        else:
            ess_g = ess_s = np.nan

        # Evaluate STIX Multi-FRED (tr >= 1.0 s and tr >= 0.5 s) nulls on the exact matched window & lag!
        ls_M1, _, _, _ = fit_multi_fred(ts_use, cs_use, dt_bin=dt_pk, max_pulses=10, min_tr=1.0, min_td=1.5)
        st_s_M1 = eval_surrogate_batch_stats(
            rng.poisson(np.maximum(ls_M1[None, :], 0.1), size=(199, len(cs_use))).astype(np.float64),
            lags_c, taus_c, dur_u, dt_pk, j_m, Ks_m, ess_s, extra_var=vs_use
        )
        ls_M05, _, _, _ = fit_multi_fred(ts_use, cs_use, dt_bin=dt_pk, max_pulses=10, min_tr=0.5, min_td=0.8)
        st_s_M05 = eval_surrogate_batch_stats(
            rng.poisson(np.maximum(ls_M05[None, :], 0.1), size=(199, len(cs_use))).astype(np.float64),
            lags_c, taus_c, dur_u, dt_pk, j_m, Ks_m, ess_s, extra_var=vs_use
        )
        # C^infty Multi-Norris null on STIX + cross-spacecraft residual correlations (1-Norris & Multi-Norris)!
        lg_n1, _, _ = fit_single_norris(ts_use, cg_use, dt_bin=dt_pk, min_t1=0.1, min_t2=0.5)
        ls_n1, _, _ = fit_single_norris(ts_use, cs_use, dt_bin=dt_pk, min_t1=0.1, min_t2=0.5)
        lg_nM, _, _, _ = fit_multi_norris(ts_use, cg_use, dt_bin=dt_pk, max_pulses=10, min_t1=0.25, min_t2=0.8)
        ls_nM, _, _, _ = fit_multi_norris(ts_use, cs_use, dt_bin=dt_pk, max_pulses=10, min_t1=0.25, min_t2=0.8)
        st_s_nM = eval_surrogate_batch_stats(
            rng.poisson(np.maximum(ls_nM[None, :], 0.1), size=(199, len(cs_use))).astype(np.float64),
            lags_c, taus_c, dur_u, dt_pk, j_m, Ks_m, ess_s, extra_var=vs_use
        )
        rg1 = (cg_use - lg_n1) / np.sqrt(np.maximum(lg_n1, 1.0))
        rs1 = (cs_use - ls_n1) / np.sqrt(np.maximum(ls_n1, 1.0))
        rgM = (cg_use - lg_nM) / np.sqrt(np.maximum(lg_nM, 1.0))
        rsM = (cs_use - ls_nM) / np.sqrt(np.maximum(ls_nM, 1.0))
        r_res1, p_res1 = stats.pearsonr(rg1, rs1)
        r_resM, p_resM = stats.pearsonr(rgM, rsM)

        # Diagnostic: legacy phase-randomized surrogate on the exact matched window & lag (n_bins >= 25)
        if len(ts_use) >= 25:
            st_g_leg = eval_surrogate_batch_stats(
                phase_random_gaussian_surrogates_batch(cg_use, 199, rng),
                lags_c, taus_c, dur_u, dt_pk, j_m, Kg_m, ess_g
            )
            st_s_leg = eval_surrogate_batch_stats(
                phase_random_gaussian_surrogates_batch(cs_use, 199, rng),
                lags_c, taus_c, dur_u, dt_pk, j_m, Ks_m, ess_s, extra_var=vs_use
            )
            gbm_leg_f = bool(np.isfinite(st_g_leg['p_K']) and st_g_leg['p_K'] <= 0.01 and Kg_m > 4.0)
            stix_leg_f = bool(np.isfinite(st_s_leg['p_K']) and st_s_leg['p_K'] <= 0.01 and Ks_m > 4.0)
        else:
            gbm_leg_f = None
            stix_leg_f = None

        stix_cv_rows.append({
            'flare_id': fid, 'date': date_s, 'goes_class': str(row_54['goes_class']),
            'in_main_54': True, 'att_in': False, 'rcr': 0,
            'dt_native_s': round(dt_pk, 3), 'n_bins': int(len(ts_use)),
            'window_cov': round(cov, 3), 'ear_tdel_hdr_s': round(ear_tdel, 2),
            'comp_var_frac': round(float(np.mean(vs_use) / max(np.mean(cs_use), 1.0)), 4),
            'pearson_r': round(r_corr, 4), 'tau_match_s': round(tau_m, 3),
            'gbm_0256_K_match': round(K_nat_m, 3) if np.isfinite(K_nat_m) else np.nan,
            'gbm_K_match': round(Kg_m, 3), 'stix_K_match': round(Ks_m, 3),
            'gbm_ess42_match': round(ess_g, 4) if np.isfinite(ess_g) else np.nan,
            'stix_ess42_match': round(ess_s, 4) if np.isfinite(ess_s) else np.nan,
            'resid_r_1norris': round(float(r_res1), 4), 'resid_p_1norris': float(p_res1),
            'resid_r_mnorris': round(float(r_resM), 4), 'resid_p_mnorris': float(p_resM),
            'cat_flag_mfred1_p01': bool(rec_cat['flag_mfred1_p01']),
            'stix_p_K_mfred1': round(st_s_M1['p_K'], 4) if np.isfinite(st_s_M1['p_K']) else np.nan,
            'stix_flag_mfred1_p01': bool(np.isfinite(st_s_M1['p_K']) and st_s_M1['p_K'] <= 0.01 and Ks_m > 4.0),
            'cat_flag_mfred05_p01': bool(rec_cat['flag_mfred05_p01']),
            'stix_p_K_mfred05': round(st_s_M05['p_K'], 4) if np.isfinite(st_s_M05['p_K']) else np.nan,
            'stix_flag_mfred05_p01': bool(np.isfinite(st_s_M05['p_K']) and st_s_M05['p_K'] <= 0.01 and Ks_m > 4.0),
            'cat_flag_mnorris_p01': bool(rec_cat['flag_mnorris_p01']),
            'stix_p_K_mnorris': round(st_s_nM['p_K'], 4) if np.isfinite(st_s_nM['p_K']) else np.nan,
            'stix_flag_mnorris_p01': bool(np.isfinite(st_s_nM['p_K']) and st_s_nM['p_K'] <= 0.01 and Ks_m > 4.0),
            'cat_flag_phase_rand_p01': bool(rec_cat['flag_phase_rand_p01']),
            'gbm_matched_flag_phase_rand_p01': gbm_leg_f,
            'stix_matched_flag_phase_rand_p01': stix_leg_f,
        })

    df_cv = pd.DataFrame(stix_cv_rows)
    if len(df_cv) > 0:
        df_cv = df_cv.sort_values(['dt_native_s', 'flare_id'])
        df_cv.to_csv(os.path.join(SCRIPT_DIR, 'stix_gbm_crossval.csv'), index=False)
    print(f"  Strict in-catalog co-observed STIX+GBM pairs: N_co = {len(df_cv)} (100% from the 54!)", flush=True)
    if len(df_cv) > 0:
        print(df_cv[['flare_id','date','goes_class','dt_native_s','n_bins','pearson_r','tau_match_s',
                     'gbm_K_match','stix_K_match','gbm_ess42_match','stix_ess42_match',
                     'cat_flag_mfred1_p01','stix_flag_mfred1_p01','cat_flag_mfred05_p01','stix_flag_mfred05_p01']].to_string(index=False))

    # Multi-detector Fermi/GBM check (n0 vs n3 vs n5 on 2024-03-23)
    det_check = {}
    for d in ['n0', 'n3', 'n5']:
        download_gbm_day('2024-03-23', det=d, out_dir=TMP_DIR)
    det_files = {d: sorted(glob.glob(os.path.join(TMP_DIR, f'glg_ctime_{d}_240323_v*.pha')))[-1]
                 for d in ['n0', 'n3', 'n5'] if glob.glob(os.path.join(TMP_DIR, f'glg_ctime_{d}_240323_v*.pha'))}
    if len(det_files) == 3:
        f_ref = df_cat[df_cat['flare_id'].astype(str) == '2403230702']
        if len(f_ref) > 0:
            rr = f_ref.iloc[0]
            td = float(rr['EAR_TDEL'])
            t0_r = pd.Timestamp(rr['start_UTC']).tz_localize('UTC').timestamp() + td - 60.0
            t1_r = pd.Timestamp(rr['end_UTC']).tz_localize('UTC').timestamp() + td + 60.0
            raw_d = {}
            for d, fp in det_files.items():
                tm_d, dt_d, exp_d, cts_d, t0_d, t1_d, q_d = parse_gbm_ctime(fp)
                nat_d = rebin_gbm_native_0256(t0_d, t1_d, dt_d, exp_d, q_d, cts_d, t0_r, t1_r)
                if nat_d is not None:
                    tg_d, _, exp_b, cts8_d, vs_d, _ = nat_d
                    ve_strict = (exp_b >= 0.175) & (exp_b <= 0.268)
                    raw_d[d] = (tg_d, cts8_d[:, 2] + cts8_d[:, 3], vs_d & ve_strict)
            if len(raw_d) == 3:
                t_g0 = raw_d['n5'][0]
                m_sh = raw_d['n5'][2].copy()
                c_sh = {'n5': raw_d['n5'][1]}
                for d in ['n0', 'n3']:
                    idx_m = np.searchsorted(raw_d[d][0], t_g0)
                    ok = (idx_m < len(raw_d[d][0])) & (np.abs(raw_d[d][0][np.minimum(idx_m, len(raw_d[d][0])-1)] - t_g0) < 0.05)
                    m_sh &= ok
                    v_d = np.zeros(len(t_g0), dtype=bool)
                    c_d = np.zeros(len(t_g0), dtype=np.float64)
                    v_d[ok] = raw_d[d][2][idx_m[ok]]
                    c_d[ok] = raw_d[d][1][idx_m[ok]]
                    m_sh &= v_d
                    c_sh[d] = c_d
                ipk_sh = int(np.argmax(np.where(m_sh, c_sh['n3'], -1.0)))
                a0, a1 = ipk_sh, ipk_sh
                while a0 > 0 and m_sh[a0 - 1]: a0 -= 1
                while a1 < len(m_sh) - 1 and m_sh[a1 + 1]: a1 += 1
                if a1 < len(m_sh) - 1 and (a1 - a0) > 80:
                    a1 -= 12
                t_u = t_g0[a0:a1+1]
                for d in ['n0', 'n3', 'n5']:
                    C_u = c_sh[d][a0:a1+1]
                    bkg_u = float(np.percentile(C_u, 15))
                    an_d = analyze_single_flare_counts(t_u, C_u, 0.256, rng, bkg_cts=bkg_u, n_surr=199, z_thr=3.5, run_fred_nulls=False)
                    if an_d is not None:
                        det_check[d] = {
                            'peak_snr': an_d['peak_snr'], 'K_test': an_d['K_test'],
                            'gamma_K': an_d['gamma_K'], 'ess_42': an_d['ess_42'],
                            'beta_psd': an_d['beta_psd'], 'n_bursts': an_d['n_bursts'],
                        }
                det_check['shared_unclipped_bins'] = int(len(t_u))
                det_check['corr_n5_n3'] = round(float(np.corrcoef(c_sh['n5'][a0:a1+1], c_sh['n3'][a0:a1+1])[0, 1]), 4)
                det_check['corr_n5_n0'] = round(float(np.corrcoef(c_sh['n5'][a0:a1+1], c_sh['n0'][a0:a1+1])[0, 1]), 4)

    # =========================================================================
    # PART 4: SENSITIVITY MATRICES, LEFT-TRUNCATED TEST, & STRATIFIED SUMMARY
    # =========================================================================
    tau_all = np.concatenate(pooled_tau) if pooled_tau else np.array([])
    raw_dt_all = np.concatenate(pooled_raw_dt) if pooled_raw_dt else np.array([])
    fwhm_all = np.concatenate(pooled_fwhm) if pooled_fwhm else np.array([])
    wtd_fits = fit_wtd_models(tau_all) if len(tau_all) > 20 else {}
    left_trunc = left_truncated_memorylessness_table(tau_all) if len(tau_all) > 25 else []

    print("\n=== 4. SENSITIVITY MATRIX (z_thr x bw_mode) & CADENCE COARSENING ===", flush=True)
    sens_snr_bw = []
    for zt in [3.0, 3.5, 4.0, 4.5]:
        for bw_label, bw_val in [('adapt_3.5dt', None), ('fixed_60s', 60.0), ('fixed_120s', 120.0)]:
            lvs, cvs, ms, radts, dts_m, taus_p, fwhms_p = [], [], [], [], [], [], []
            for fid, t_imp, C_imp, bkg in saved_lc:
                t_pk, A_pk, _, fw = detect_bursts_local_poisson(t_imp, C_imp, 0.256, z_thr=zt, smooth_bins=3, wlen_s=25.0, min_sep_s=1.2, bkg_cts=bkg)
                tr = time_rescale_bursts(t_pk, float(t_imp[0]), float(t_imp[-1]), bw_s=bw_val, bw_mult=3.5)
                if tr is not None:
                    lvs.append(tr['L_V']); cvs.append(tr['CV'])
                    if np.isfinite(tr['M']): ms.append(tr['M'])
                    r_a = float(np.corrcoef(np.log(np.maximum(A_pk[1:], 1e-6)), np.log(np.maximum(tr['raw_dt'], 1e-6)))[0, 1])
                    if np.isfinite(r_a): radts.append(r_a)
                    dts_m.append(tr['dt_med_s']); taus_p.append(tr['tau'])
                    if len(fw): fwhms_p.extend(fw.tolist())
            tp_cat = np.concatenate(taus_p) if taus_p else np.array([1.0])
            sub1 = tp_cat[tp_cat > 1.0] - 1.0
            row_s = {
                'z_thr': zt, 'bw_mode': bw_label, 'n_flares_ge6bursts': len(cvs), 'total_intervals': int(len(tp_cat)),
                'L_V_median': round(float(np.median(lvs)), 4) if lvs else np.nan,
                'CV_median_per_flare': round(float(np.median(cvs)), 4) if cvs else np.nan,
                'CV_pooled': round(float(np.std(tp_cat, ddof=1) / np.mean(tp_cat)), 4),
                'CV_excess_gt1': round(float(np.std(sub1, ddof=1) / np.mean(sub1)), 4) if len(sub1) >= 20 else np.nan,
                'M_median': round(float(np.median(ms)), 4) if ms else np.nan,
                'r_Adt_median': round(float(np.median(radts)), 4) if radts else np.nan,
                'dt_med_s': round(float(np.median(dts_m)), 3) if dts_m else np.nan,
                'fwhm_med_s': round(float(np.median(fwhms_p)), 3) if fwhms_p else np.nan,
            }
            sens_snr_bw.append(row_s)

    sens_cadence = []
    for factor in [1, 2, 4, 8]:
        dt_c = 0.256 * factor
        lvs, cvs, ms, ks_s, gks, esss, n_tot_c = [], [], [], [], [], [], 0
        for fid, t_imp, C_imp, bkg in saved_lc:
            nb = len(C_imp) // factor
            if nb < 30:
                continue
            C_rb = C_imp[:nb*factor].reshape((nb, factor)).sum(axis=1)
            t_rb = t_imp[:nb*factor].reshape((nb, factor)).mean(axis=1)
            lags_c = np.array([1, 2, 3, 4, 6, 9, 14])
            lags_c = lags_c[lags_c < nb // 4]
            if len(lags_c) < 3:
                continue
            S2, _, S4, Kc, s2z = exact_poisson_deconvolved_sf(C_rb, lags_c)
            taus_c = lags_c * dt_c
            ir = int(np.argmin(np.abs(taus_c - max(1.024, dt_c))))
            if s2z[ir] >= 4.0 and np.isfinite(Kc[ir]):
                ks_s.append(float(Kc[ir]))
            mk = (s2z >= 4.0) & np.isfinite(Kc) & (Kc > 0.5) & (taus_c <= 8.5)
            if np.sum(mk) >= 3:
                gks.append(float(-np.polyfit(np.log(taus_c[mk]), np.log(Kc[mk]), 1)[0]))
            ms_c = (s2z >= 4.0) & np.isfinite(S2) & np.isfinite(S4) & (S2 > 0) & (S4 > 0) & (taus_c <= 8.5)
            if np.sum(ms_c) >= 3:
                esss.append(float(np.polyfit(np.log(S2[ms_c]), np.log(S4[ms_c]), 1)[0]))
            sm_b = 3 if factor == 1 else 1
            t_pk, _, _, _ = detect_bursts_local_poisson(t_rb, C_rb, dt_c, z_thr=3.5, smooth_bins=sm_b, wlen_s=25.0, min_sep_s=max(1.2, 2.0*dt_c), bkg_cts=bkg*factor)
            tr = time_rescale_bursts(t_pk, float(t_rb[0]), float(t_rb[-1]), bw_s=None, bw_mult=3.5)
            if tr is not None:
                lvs.append(tr['L_V']); cvs.append(tr['CV'])
                if np.isfinite(tr['M']): ms.append(tr['M'])
            n_tot_c += 1
        sens_cadence.append({
            'cadence_s': round(dt_c, 3), 'n_flares': n_tot_c, 'n_flares_ge6bursts': len(cvs),
            'K_ref_median': round(float(np.median(ks_s)), 3) if ks_s else np.nan,
            'gamma_K_median': round(float(np.median(gks)), 4) if gks else np.nan,
            'ess_42_median': round(float(np.median(esss)), 4) if esss else np.nan,
            'L_V_median': round(float(np.median(lvs)), 4) if lvs else np.nan,
            'CV_median': round(float(np.median(cvs)), 4) if cvs else np.nan,
            'M_median': round(float(np.median(ms)), 4) if ms else np.nan,
        })

    def boot_ci(arr, n_b=2000):
        arr = np.asarray(arr, dtype=np.float64); arr = arr[np.isfinite(arr)]
        if len(arr) < 3: return [np.nan, np.nan]
        meds = [np.median(rng.choice(arr, size=len(arr), replace=True)) for _ in range(n_b)]
        return [round(float(np.percentile(meds, 2.5)), 4), round(float(np.percentile(meds, 97.5)), 4)]

    def summarize_subset(sub_df):
        vK = sub_df['K_1s'].dropna(); vKt = sub_df['K_test'].dropna()
        vgK = sub_df['gamma_K'].dropna(); vess = sub_df['ess_42'].dropna()
        vpsd = sub_df['beta_psd'].dropna(); vs3 = sub_df['S3_norm_1s'].dropna()
        vlv = sub_df['L_V'].dropna(); vcv = sub_df['CV_tau'].dropna()
        vM = sub_df['M_tau'].dropna(); vrA = sub_df['r_Adt'].dropna()
        vAcv = sub_df['amp_cv'].dropna(); vdt = sub_df['dt_med_s'].dropna()
        n_all = max(len(sub_df), 1)
        return {
            'N_flares': int(len(sub_df)),
            'N_flares_ge6_bursts': int(len(vcv)),
            # Deterministic smooth-pulse null results (primary!)
            'N_tested_1fred': int(sub_df['p_K_1fred'].notna().sum()),
            'flag_1fred_p01_count': int(sub_df['flag_1fred_p01'].sum()),
            'flag_1fred_p05_count': int(sub_df['flag_1fred_p05'].sum()),
            'K_1fred_median': round(float(sub_df['K_1fred_med'].dropna().median()), 3) if len(sub_df['K_1fred_med'].dropna()) else np.nan,
            'rchi2_1fred_median': round(float(sub_df['rchi2_1fred'].dropna().median()), 2) if len(sub_df['rchi2_1fred'].dropna()) else np.nan,
            'N_tested_mfred1': int(sub_df['p_K_mfred1'].notna().sum()),
            'flag_mfred1_p01_count': int(sub_df['flag_mfred1_p01'].sum()),
            'flag_mfred1_p01_frac': round(float(sub_df['flag_mfred1_p01'].sum()) / n_all, 4),
            'flag_mfred1_p05_count': int(sub_df['flag_mfred1_p05'].sum()),
            'flag_mfred1_p05_frac': round(float(sub_df['flag_mfred1_p05'].sum()) / n_all, 4),
            'K_mfred1_median': round(float(sub_df['K_mfred1_med'].dropna().median()), 3) if len(sub_df['K_mfred1_med'].dropna()) else np.nan,
            'gK_mfred1_median': round(float(sub_df['gK_mfred1_med'].dropna().median()), 4) if len(sub_df['gK_mfred1_med'].dropna()) else np.nan,
            'ess_mfred1_median': round(float(sub_df['ess_mfred1_med'].dropna().median()), 4) if len(sub_df['ess_mfred1_med'].dropna()) else np.nan,
            'rchi2_mfred1_median': round(float(sub_df['rchi2_mfred1'].dropna().median()), 2) if len(sub_df['rchi2_mfred1'].dropna()) else np.nan,
            'N_tested_mfred05': int(sub_df['p_K_mfred05'].notna().sum()),
            'flag_mfred05_p01_count': int(sub_df['flag_mfred05_p01'].sum()),
            'flag_mfred05_p01_frac': round(float(sub_df['flag_mfred05_p01'].sum()) / n_all, 4),
            'flag_mfred05_p05_count': int(sub_df['flag_mfred05_p05'].sum()),
            'flag_mfred05_p05_frac': round(float(sub_df['flag_mfred05_p05'].sum()) / n_all, 4),
            'K_mfred05_median': round(float(sub_df['K_mfred05_med'].dropna().median()), 3) if len(sub_df['K_mfred05_med'].dropna()) else np.nan,
            'gK_mfred05_median': round(float(sub_df['gK_mfred05_med'].dropna().median()), 4) if len(sub_df['gK_mfred05_med'].dropna()) else np.nan,
            'ess_mfred05_median': round(float(sub_df['ess_mfred05_med'].dropna().median()), 4) if len(sub_df['ess_mfred05_med'].dropna()) else np.nan,
            'rchi2_mfred05_median': round(float(sub_df['rchi2_mfred05'].dropna().median()), 2) if len(sub_df['rchi2_mfred05'].dropna()) else np.nan,
            # C^infty Multi-Norris (2005) deterministic null + Descriptive Plug-in Residual SF
            'N_tested_1norris': int(sub_df['p_K_1norris'].notna().sum()),
            'flag_1norris_p01_count': int(sub_df['flag_1norris_p01'].sum()),
            'N_tested_mnorris': int(sub_df['p_K_mnorris'].notna().sum()),
            'flag_mnorris_p01_count': int(sub_df['flag_mnorris_p01'].sum()),
            'flag_mnorris_p01_frac': round(float(sub_df['flag_mnorris_p01'].sum()) / n_all, 4),
            'flag_mnorris_p05_count': int(sub_df['flag_mnorris_p05'].sum()),
            'flag_mnorris_p05_frac': round(float(sub_df['flag_mnorris_p05'].sum()) / n_all, 4),
            'flag_mnorris_ess_p01_count': int((sub_df['p_ess_mnorris'] <= 0.01).sum()),
            'flag_mnorris_ess_p05_count': int((sub_df['p_ess_mnorris'] <= 0.05).sum()),
            'K_mnorris_median': round(float(sub_df['K_mnorris_med'].dropna().median()), 3) if len(sub_df['K_mnorris_med'].dropna()) else np.nan,
            'gK_mnorris_median': round(float(sub_df['gK_mnorris_med'].dropna().median()), 4) if len(sub_df['gK_mnorris_med'].dropna()) else np.nan,
            'ess_mnorris_median': round(float(sub_df['ess_mnorris_med'].dropna().median()), 4) if len(sub_df['ess_mnorris_med'].dropna()) else np.nan,
            'rchi2_mnorris_median': round(float(sub_df['rchi2_mnorris'].dropna().median()), 2) if len(sub_df['rchi2_mnorris'].dropna()) else np.nan,
            'N_res_S2_ge4SE_mnorris': int((sub_df['res_S2_z_mnorris'] >= 4.0).sum()),
            'res_var_frac_mnorris_median': round(float(sub_df['res_var_frac_mnorris'].dropna().median()), 4) if len(sub_df['res_var_frac_mnorris'].dropna()) else np.nan,
            'res_K_mnorris_median': round(float(sub_df['res_K_mnorris'].dropna().median()), 3) if len(sub_df['res_K_mnorris'].dropna()) else np.nan,
            # Legacy phase-randomized surrogate (diagnostic reference only; uncalibrated for sharp rises)
            'legacy_phase_rand_p01_count': int(sub_df['flag_phase_rand_p01'].sum()),
            'legacy_phase_rand_p05_count': int(sub_df['flag_phase_rand_p05'].sum()),
            'K_surr_phase_rand_median': round(float(sub_df['K_surr_phase_rand'].dropna().median()), 3) if len(sub_df['K_surr_phase_rand'].dropna()) else np.nan,
            'ess_surr_phase_rand_median': round(float(sub_df['ess_surr_phase_rand'].dropna().median()), 4) if len(sub_df['ess_surr_phase_rand'].dropna()) else np.nan,
            # Descriptive shot-noise-deconvolved HXR observables
            'K_1s_median': round(float(vK.median()), 3) if len(vK) else np.nan,
            'K_1s_CI95': boot_ci(vK),
            'K_test_median': round(float(vKt.median()), 3) if len(vKt) else np.nan,
            'S3_norm_1s_median': round(float(vs3.median()), 4) if len(vs3) else np.nan,
            'gamma_K_median': round(float(vgK.median()), 4) if len(vgK) else np.nan,
            'gamma_K_CI95': boot_ci(vgK),
            'ess_42_median': round(float(vess.median()), 4) if len(vess) else np.nan,
            'ess_42_CI95': boot_ci(vess),
            'p_ess_vs_2': float(stats.wilcoxon(vess - 2.0).pvalue) if len(vess) >= 5 else np.nan,
            'beta_psd_median': round(float(vpsd.median()), 4) if len(vpsd) else np.nan,
            'beta_psd_CI95': boot_ci(vpsd),
            'L_V_median': round(float(vlv.median()), 4) if len(vlv) else np.nan,
            'L_V_CI95': boot_ci(vlv),
            'frac_LV_lt_1': round(float((vlv < 1.0).mean()), 4) if len(vlv) else np.nan,
            'p_LV_vs_1': float(stats.wilcoxon(vlv - 1.0).pvalue) if len(vlv) >= 5 else np.nan,
            'CV_tau_median': round(float(vcv.median()), 4) if len(vcv) else np.nan,
            'CV_tau_CI95': boot_ci(vcv),
            'M_tau_median': round(float(vM.median()), 4) if len(vM) else np.nan,
            'M_tau_CI95': boot_ci(vM),
            'p_M_vs_0': float(stats.wilcoxon(vM).pvalue) if len(vM) >= 5 else np.nan,
            'r_Adt_median': round(float(vrA.median()), 4) if len(vrA) else np.nan,
            'r_Adt_CI95': boot_ci(vrA),
            'p_rAdt_vs_0': float(stats.wilcoxon(vrA).pvalue) if len(vrA) >= 5 else np.nan,
            'amp_cv_median': round(float(vAcv.median()), 4) if len(vAcv) else np.nan,
            'amp_cv_CI95': boot_ci(vAcv),
            'dt_med_s_median': round(float(vdt.median()), 3) if len(vdt) else np.nan,
        }

    pop_summary = summarize_subset(df_out)
    pop_summary['N_X_class'] = int(df_out['goes_class'].str.startswith('X').sum())
    pop_summary['N_M_class'] = int(df_out['goes_class'].str.startswith('M').sum())
    pop_summary['rejected_on_41_catalog_dates'] = int(saa_rejected)
    pop_summary['N_total_rescaled_intervals'] = int(len(tau_all))
    pop_summary['CV_tau_pooled'] = round(float(np.std(tau_all, ddof=1) / np.mean(tau_all)), 4) if len(tau_all) > 5 else np.nan
    pop_summary['fwhm_pooled_median_s'] = round(float(np.median(fwhm_all)), 3) if len(fwhm_all) else np.nan
    pop_summary['fwhm_pooled_IQR_s'] = [round(float(np.percentile(fwhm_all, 25)), 3), round(float(np.percentile(fwhm_all, 75)), 3)] if len(fwhm_all) else [np.nan, np.nan]
    pop_summary['raw_dt_pooled_median_s'] = round(float(np.median(raw_dt_all)), 3) if len(raw_dt_all) else np.nan
    pop_summary['raw_dt_pooled_IQR_s'] = [round(float(np.percentile(raw_dt_all, 25)), 3), round(float(np.percentile(raw_dt_all, 75)), 3)] if len(raw_dt_all) else [np.nan, np.nan]

    strat = {
        'SNR_15_35': summarize_subset(df_out[(df_out['peak_snr'] >= 15.0) & (df_out['peak_snr'] < 35.0)]),
        'SNR_ge_35': summarize_subset(df_out[df_out['peak_snr'] >= 35.0]),
        'SNR_ge_80': summarize_subset(df_out[df_out['peak_snr'] >= 80.0]),
        'X_class': summarize_subset(df_out[df_out['goes_class'].str.startswith('X')]),
        'M_class': summarize_subset(df_out[df_out['goes_class'].str.startswith('M')]),
    }

    cv_summary = {}
    if len(df_cv) > 0:
        valid_k = df_cv.dropna(subset=['gbm_K_match', 'stix_K_match'])
        hi_k = valid_k[valid_k['dt_native_s'] <= 2.05]
        valid_e = df_cv.dropna(subset=['gbm_ess42_match', 'stix_ess42_match'])
        valid_leg = df_cv.dropna(subset=['stix_matched_flag_phase_rand_p01'])
        rho_all = stats.spearmanr(valid_k['gbm_K_match'], valid_k['stix_K_match']) if len(valid_k) >= 4 else None
        rho_hi = stats.spearmanr(hi_k['gbm_K_match'], hi_k['stix_K_match']) if len(hi_k) >= 4 else None
        cv_summary = {
            'n_coobserved_in_54': int(len(df_cv)),
            'n_att_in_false': int((~df_cv['att_in']).sum()),
            'n_rcr_zero': int((df_cv['rcr'] == 0).sum()),
            'median_pearson_r': round(float(df_cv['pearson_r'].median()), 4),
            'min_pearson_r': round(float(df_cv['pearson_r'].min()), 4),
            'max_pearson_r': round(float(df_cv['pearson_r'].max()), 4),
            'median_comp_var_frac': round(float(df_cv['comp_var_frac'].median()), 4),
            'gbm_K_med_matched_all': round(float(valid_k['gbm_K_match'].median()), 3),
            'stix_K_med_matched_all': round(float(valid_k['stix_K_match'].median()), 3),
            'K_spearman_r_all': round(float(rho_all.statistic), 4) if rho_all is not None else None,
            'K_spearman_p_all': float(rho_all.pvalue) if rho_all is not None else None,
            'n_high_cadence_le2s': int(len(hi_k)),
            'gbm_K_med_matched_le2s': round(float(hi_k['gbm_K_match'].median()), 3) if len(hi_k) else None,
            'stix_K_med_matched_le2s': round(float(hi_k['stix_K_match'].median()), 3) if len(hi_k) else None,
            'K_spearman_r_le2s': round(float(rho_hi.statistic), 4) if rho_hi is not None else None,
            'K_spearman_p_le2s': float(rho_hi.pvalue) if rho_hi is not None else None,
            'n_pairs_both_ess': int(len(valid_e)),
            'gbm_ess42_med_paired': round(float(valid_e['gbm_ess42_match'].median()), 4) if len(valid_e) else None,
            'stix_ess42_med_paired': round(float(valid_e['stix_ess42_match'].median()), 4) if len(valid_e) else None,
            'cat_vs_stix_mfred05_flagged': f"{int(df_cv['cat_flag_mfred05_p01'].sum())}/{len(df_cv)} vs {int(df_cv['stix_flag_mfred05_p01'].sum())}/{len(df_cv)}",
            'cat_vs_stix_mfred1_flagged': f"{int(df_cv['cat_flag_mfred1_p01'].sum())}/{len(df_cv)} vs {int(df_cv['stix_flag_mfred1_p01'].sum())}/{len(df_cv)}",
            'cat_vs_stix_mnorris_flagged': f"{int(df_cv['cat_flag_mnorris_p01'].sum())}/{len(df_cv)} vs {int(df_cv['stix_flag_mnorris_p01'].sum())}/{len(df_cv)}",
            'median_resid_r_1norris_le2s': round(float(hi_k['resid_r_1norris'].median()), 4) if len(hi_k) else None,
            'min_resid_r_1norris_le2s': round(float(hi_k['resid_r_1norris'].min()), 4) if len(hi_k) else None,
            'max_resid_r_1norris_le2s': round(float(hi_k['resid_r_1norris'].max()), 4) if len(hi_k) else None,
            'median_resid_r_mnorris_le2s': round(float(hi_k['resid_r_mnorris'].median()), 4) if len(hi_k) else None,
            'n_sig_resid_r_mnorris_p05_le2s': int((hi_k['resid_p_mnorris'] <= 0.05).sum()) if len(hi_k) else 0,
            'legacy_phase_rand_n_ge25': int(len(valid_leg)),
            'legacy_phase_rand_stix_vs_cat_agree': int((valid_leg['stix_matched_flag_phase_rand_p01'] == valid_leg['cat_flag_phase_rand_p01']).sum()) if len(valid_leg) else 0,
            'legacy_phase_rand_stix_vs_cat_TP_FP_FN_TN': [
                int(((valid_leg['stix_matched_flag_phase_rand_p01'] == True) & (valid_leg['cat_flag_phase_rand_p01'] == True)).sum()),
                int(((valid_leg['stix_matched_flag_phase_rand_p01'] == True) & (valid_leg['cat_flag_phase_rand_p01'] == False)).sum()),
                int(((valid_leg['stix_matched_flag_phase_rand_p01'] == False) & (valid_leg['cat_flag_phase_rand_p01'] == True)).sum()),
                int(((valid_leg['stix_matched_flag_phase_rand_p01'] == False) & (valid_leg['cat_flag_phase_rand_p01'] == False)).sum()),
            ] if len(valid_leg) else [0, 0, 0, 0],
        }

    np.savez_compressed(
        os.path.join(SCRIPT_DIR, 'obs_pooled_arrays.npz'),
        tau_all=tau_all, raw_dt_all=raw_dt_all, fwhm_all=fwhm_all,
        dur_arr=df_out['dur_imp_s'].values,
        pk_exc_arr=df_out['peak_exc_cts_bin'].values,
        bkg_arr=df_out['bkg_cts_bin'].values,
        snr_arr=df_out['peak_snr'].values,
    )

    out_json = sanitize_json({
        'null_validation': null_val,
        'population_summary': pop_summary,
        'snr_and_class_stratification': strat,
        'left_truncated_memorylessness': left_trunc,
        'wtd_mle_fits': wtd_fits,
        'stix_gbm_crossval_summary': cv_summary,
        'fermi_multi_detector_check_2403230702': det_check,
        'sensitivity_zthr_bw': sens_snr_bw,
        'sensitivity_cadence': sens_cadence,
        'wall_time_s': round(time.time() - t0_all, 2),
    })
    with open(os.path.join(SCRIPT_DIR, 'pillar1_obs_results.json'), 'w') as f:
        json.dump(out_json, f, indent=2, allow_nan=False)

    print(f"\n=== 5. DONE IN {out_json['wall_time_s']}s ===", flush=True)
    print(f"  Pop medians (N=54): K_test={pop_summary['K_test_median']} | 1-FRED={pop_summary['K_1fred_median']} | "
          f"MF(1s)={pop_summary['K_mfred1_median']} | MF(0.5s)={pop_summary['K_mfred05_median']} | "
          f"M-Norris={pop_summary['K_mnorris_median']} | legacy={pop_summary['K_surr_phase_rand_median']}")
    print(f"  Pop ESS (N=54):     obs={pop_summary['ess_42_median']} | MF(1s)={pop_summary['ess_mfred1_median']} | "
          f"MF(0.5s)={pop_summary['ess_mfred05_median']} | M-Norris={pop_summary['ess_mnorris_median']}")
    print(f"  Pop gamma_K (N=54): obs={pop_summary['gamma_K_median']} | MF(1s)={pop_summary['gK_mfred1_median']} | "
          f"MF(0.5s)={pop_summary['gK_mfred05_median']} | M-Norris={pop_summary['gK_mnorris_median']}")
    print(f"  Plug-in res SF (M-Norris, descriptive): N_ge4SE={pop_summary['N_res_S2_ge4SE_mnorris']}/54, "
          f"med_var_frac={pop_summary['res_var_frac_mnorris_median']}, med_res_K={pop_summary['res_K_mnorris_median']}")
    print(f"  STIX in-54 summary: {cv_summary}", flush=True)


if __name__ == '__main__':
    main()

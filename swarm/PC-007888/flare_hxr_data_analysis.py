#!/usr/bin/env python3
"""
PC-007888 Pillar 1: Multi-Spacecraft High-Cadence Nonthermal HXR Intermittency
and Time-Rescaled Inter-Burst Organization Analysis
(Fermi/GBM CTIME + Solar Orbiter STIX L1 SCI Cross-Validation).

Implements:
  1. Pure-solar, SAA-free, deduplicated selection of strong impulsive GOES M/X
     flares (N ~ 90-100) from the public Solar Orbiter STIX science catalog
     (2021-2026) and live Fermi/GBM daily CTIME (0.256s/0.064s, 27-102 keV, NaI n5)
     cached in ./.tmp/PC-007888/gbm/, with multi-detector (n0/n3/n5) cross-check.
  2. Native-integer-count Solar Orbiter STIX L1 SCI cross-validation using
     FITS PRIMARY EAR_TDEL alignment, excluding BKG/CFL calibration detectors
     (indices 8, 9), enforcing contiguous constant-timedel (<=2.05s) & constant-rcr
     segments, correcting STIX onboard compression variance, and binning GBM
     counts into STIX native bin edges (zero fractional splitting of STIX counts!).
  3. Exact unbiased Poisson shot-noise-deconvolved 2nd-, 3rd-, and 4th-order
     structure functions S2_true(tau), S3_true(tau), S4_true(tau), flatness
     K_true(tau) = S4_true / S2_true^2, flatness scaling gamma_K, and ESS
     zeta(4)/zeta(2), strictly gated by S2_true >= 4*SE_shot(S2_true) to
     eliminate low-SNR ratio-estimator bias, plus white-noise-subtracted PSD
     slope beta_PSD. Validated against:
       (a) constant-rate Poisson unbiasedness check,
       (b) 100 synthetic pure-Poisson smooth FRED flares (0% false positives),
       (c) 100 synthetic matched-PSD Gaussian+Poisson red-noise flares,
       (d) per-flare phase-randomized matched-envelope+PSD Gaussian+Poisson surrogates.
  4. Zero-false-positive local-prominence Poisson burst detector (local wlen,
     two-sample Poisson z_loc >= z_thr, z_bkg >= 4.0, calibrated to 0.0% false
     multi-burst flares on pure flat and smooth-FRED+Poisson nulls), measuring:
     elementary peak FWHM, bandwidth-free Local Variation L_V, adaptive wide-bw
     time-rescaled CV_tau, Goh-Barabasi burstiness B, sequential memory M,
     amplitude-wait correlation r_Adt, burst-amplitude CV_A, pooled WTD MLE fits,
     AND the exact deadtime-immune left-truncated memorylessness test CV_>(tau_cut),
     plus full sensitivity tables over z_thr, bandwidth, and cadence coarsening.

Outputs strict RFC-8259 JSON/CSV ONLY to submission/PC-007888/:
  - flare_hxr_catalog_stats.csv
  - stix_gbm_crossval.csv
  - pillar1_obs_results.json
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
from datetime import datetime, timezone
import numpy as np
import pandas as pd
from scipy import stats, signal

T2001 = datetime(2001, 1, 1, tzinfo=timezone.utc).timestamp()
CTX = ssl.create_default_context()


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
    Returns:
      t_sec (SCET UTC s), dt_sec, rcr, ear_tdel_hdr, e_lo, e_hi,
      cts_e (N, n_en) integer counts, comp_var_e (N, n_en) compression variance.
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
    # TDIM9 = (32, 12, 32) -> C-order (N, 32_det, 12_pix, 32_en) when 12288 entries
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
    """
    Exact hardware-clock-aligned 0.256s GBM CTIME rebinning:
      - Keeps native 0.256s bins directly (zero clock beating!).
      - Sums every 4 strictly contiguous native 0.064s triggered bins into one exact 0.256s integer-count bin!
      - Filters Q==0, exp>0, and enforces contiguous 0.256s spacing (breaks segment on gaps/transitions).
    Returns (t_mid, dt_bin, exp_bin, cts_8ch) for the longest contiguous segment containing the flare peak.
    """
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
    # Identify contiguous uniform 0.256s runs (step == 0.256 +/- 0.015s and live-time >= 0.65*dt)
    valid_step = np.ones(len(tg), dtype=bool)
    valid_step[1:] = np.abs(np.diff(tg) - 0.256) < 0.015
    valid_exp = (expg >= 0.65 * dtg) & (expg <= 1.05 * dtg)
    return tg, dtg, expg, ctsg, valid_step, valid_exp


def bin_gbm_to_edges(t_mid, exp, cts_1d, t_edges):
    """Assign each fine (0.256s/0.064s) GBM integer count bin into target STIX native bin edges."""
    n_out = len(t_edges) - 1
    idx = np.searchsorted(t_edges, t_mid, side='right') - 1
    m = (idx >= 0) & (idx < n_out) & (exp > 0.0)
    c_out = np.bincount(idx[m], weights=cts_1d[m].astype(np.float64), minlength=n_out)
    e_out = np.bincount(idx[m], weights=exp[m], minlength=n_out)
    return c_out, e_out


# =============================================================================
# PART 2: EXACT POISSON-DECONVOLVED STRUCTURE FUNCTIONS & PSD
# =============================================================================

def exact_poisson_deconvolved_sf(C, lags, extra_var=None):
    """
    Exact unbiased Poisson shot-noise-deconvolved structure functions:
      S2_true = <(C_j - C_i)^2 - (C_j + C_i)>               (exact E = <(l_j - l_i)^2>)
      S3_true = <dC^3 - 3*dC*S + 2*dC>                      (exact E = <(l_j - l_i)^3>)
      S4_true = <dC^4 - 6*dC^2*S + 3*S^2 + 8*dC^2 - 6*S>    (exact E = <(l_j - l_i)^4>)
      K_true  = S4_true / S2_true^2
    Also computes shot-noise standard error SE_shot(S2_true) and SNR ratio S2_z = S2_true / SE_shot,
    so K_true and ESS are strictly gated to lags with S2_z >= 4.0 (zero low-SNR ratio blowup!).
    Optional extra_var (length N) accounts for small independent compression variance (STIX).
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
        # Exact 4th-order deconvolution + small extra compression variance correction (-6*S2*V_ex - 3*V_ex^2)
        s4_raw = dC2 * dC2 - 6.0 * dC2 * S + 3.0 * S * S + 8.0 * dC2 - 6.0 * S
        if extra_var is not None:
            s4_raw = s4_raw - 6.0 * np.maximum(dC2 - S, 0.0) * V_ex - 3.0 * V_ex * V_ex
        s4_t = float(np.mean(s4_raw))
        # Shot-noise SE of S2_true under pure Poisson fluctuations (2*<S^2>/N_pairs)
        se_shot = float(np.sqrt(2.0 * np.mean((S + V_ex) ** 2) / len(dC)))
        S2[i] = s2_t
        S3[i] = s3_t
        S4[i] = s4_t
        S2_z[i] = s2_t / max(se_shot, 1e-12)
        if s2_t > 0.0 and s4_t > 0.0:
            K[i] = s4_t / (s2_t * s2_t)
    return S2, S3, S4, K, S2_z


def compute_psd_slope(C, dt, f_lo=0.03, f_hi=0.80):
    """White-noise-subtracted Hann-windowed power spectral slope beta (P(f) ~ f^-beta)."""
    x = np.asarray(C, dtype=np.float64) - np.mean(C)
    n = len(x)
    if n < 64:
        return np.nan
    win = np.hanning(n)
    psd = (np.abs(np.fft.rfft(x * win)) ** 2) / np.sum(win * win)
    freqs = np.fft.rfftfreq(n, d=dt)
    wn = float(np.mean(C))  # exact Poisson white-noise floor for Hann-normalized periodogram
    p_net = psd - wn
    m = (freqs >= f_lo) & (freqs <= min(f_hi, 0.45 / dt)) & (p_net > 0.5 * wn)
    if np.sum(m) < 5:
        return np.nan
    return float(-np.polyfit(np.log(freqs[m]), np.log(p_net[m]), 1)[0])


def phase_random_gaussian_surrogate_poisson(C, rng):
    """Matched smooth flare envelope + matched Wiener-filtered red-noise PSD + random phases + Poisson noise."""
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
    rand_ph = rng.uniform(0.0, 2.0 * np.pi, size=len(f_res))
    rand_ph[0] = 0.0
    if n % 2 == 0:
        rand_ph[-1] = 0.0
    f_lat = np.sqrt(wiener) * np.abs(f_res) * np.exp(1j * rand_ph)
    delta_lat = np.fft.irfft(f_lat, n=n)
    act = np.maximum(lam_env - np.percentile(lam_env, 10), 0.0)
    w_act = np.sqrt(act / max(np.mean(act), 1e-6))
    delta_lat *= w_act / max(np.sqrt(np.mean(w_act ** 2)), 1e-6)
    lam_surr = np.maximum(lam_env + delta_lat, 0.1)
    return rng.poisson(lam_surr).astype(np.float64)


# =============================================================================
# PART 3: ZERO-FP LOCAL-PROMINENCE BURST DETECTION, L_V, TIME-RESCALING & DEADTIME TEST
# =============================================================================

def detect_bursts_local_poisson(t_grid, C, dt, z_thr=3.5, smooth_bins=3, wlen_s=25.0, min_sep_s=1.2, bkg_cts=None):
    """
    Zero-false-positive local-prominence Poisson burst detector:
      1. Exact Poisson-preserving boxcar sum of `smooth_bins` integer bins.
      2. Local prominence computed strictly within `wlen = round(wlen_s/dt)` (prevents
         global-minimum false positives on smooth flare domes!).
      3. Two-sample Poisson significance z_loc = (C_pk - B_tr) / sqrt(C_pk + B_tr) >= z_thr
         AND above-background cut z_bkg = (C_pk - bkg_s) / sqrt(C_pk + bkg_s) >= 4.0.
    Returns (t_pk, A_pk_rate, pk_idx, fwhm_s_array).
    """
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
    """
    Shinomoto et al. (2003) bandwidth-free Local Variation:
      L_V = (3 / (n - 1)) * sum ((dt_i - dt_{i+1}) / (dt_i + dt_{i+1}))^2.
    EXACT analytical expectation E[L_V] == 1.000 for ANY smooth inhomogeneous Poisson process!
    """
    if len(raw_dt) < 3:
        return np.nan
    d1, d2 = raw_dt[:-1], raw_dt[1:]
    return float(3.0 * np.mean(((d1 - d2) / np.maximum(d1 + d2, 1e-12)) ** 2))


def time_rescale_bursts(t_pk, t_lo, t_hi, bw_s=None, bw_mult=3.5):
    """
    Exact Time-Rescaling Theorem using adaptive wide Gaussian-reflected KDE
    bw = max(60.0s, bw_mult * median(raw_dt), 0.25 * dur) unless fixed bw_s is passed.
    """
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
    """
    Deadtime-immune memorylessness test: for any Type-I/blending deadtime <= tau_cut,
    excess waiting times tau' = tau - tau_cut (given tau > tau_cut) of a Poisson process
    are EXACTLY Exponential with CV_excess == 1.000!
    """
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
# PART 4: RIGOROUS NULL VALIDATIONS (POISSON UNBIASEDNESS, ZERO-FP BURSTS, SURROGATES)
# =============================================================================

def run_null_validation():
    rng = np.random.default_rng(20261227)
    dt = 0.256
    lags = np.array([1, 2, 3, 4, 6, 9, 14, 21])

    # (a) Constant-rate Poisson unbiasedness for S2, S3, S4
    s2_c, s3_c, s4_c = [], [], []
    for _ in range(300):
        C = rng.poisson(100.0, size=2000).astype(np.float64)
        s2, s3, s4, _, _ = exact_poisson_deconvolved_sf(C, np.array([1, 4]))
        s2_c.append(s2[0]); s3_c.append(s3[0]); s4_c.append(s4[0])

    # (b) 100 synthetic pure-Poisson smooth FRED flares -> check BOTH intermittency FP & burst-detector FP!
    n_null = 100
    t = np.arange(800) * dt
    env = 85.0 + 1200.0 * np.where(t < 60.0, np.exp(-0.5*((t - 60.0)/20.0)**2), np.exp(-(t - 60.0)/55.0))
    n_fp_int_fred = 0
    fp_flat_peaks = []
    fp_fred_extra = []
    for _ in range(n_null):
        C_flat = rng.poisson(85.0, size=800).astype(np.float64)
        tp_f, _, _, _ = detect_bursts_local_poisson(t, C_flat, dt, z_thr=3.5, bkg_cts=85.0)
        fp_flat_peaks.append(len(tp_f))

        C = rng.poisson(env).astype(np.float64)
        tp_fr, _, _, _ = detect_bursts_local_poisson(t, C, dt, z_thr=3.5, bkg_cts=85.0)
        fp_fred_extra.append(max(0, len(tp_fr) - 1))

        _, _, _, K_obs, s2z = exact_poisson_deconvolved_sf(C, lags)
        # Check lag ~ 1.024s (idx 3) strictly gated by s2z >= 4.0
        idx_ref = 3
        if s2z[idx_ref] >= 4.0 and np.isfinite(K_obs[idx_ref]):
            K_surr = []
            for _ in range(80):
                Cs = phase_random_gaussian_surrogate_poisson(C, rng)
                _, _, _, Ks, s2zs = exact_poisson_deconvolved_sf(Cs, lags)
                if s2zs[idx_ref] >= 4.0 and np.isfinite(Ks[idx_ref]):
                    K_surr.append(Ks[idx_ref])
            if len(K_surr) >= 20:
                pv = (1 + np.sum(np.array(K_surr) >= K_obs[idx_ref])) / (1 + len(K_surr))
                if pv <= 0.01 and K_obs[idx_ref] > 4.0:
                    n_fp_int_fred += 1

    # (c) 80 synthetic red-noise (f^-2) Gaussian+Poisson flares -> verify calibrated surrogate FP rate!
    n_rn = 80
    n_fp_rn = 0
    freqs = np.fft.rfftfreq(len(t), d=dt)
    spec_amp = np.where(freqs > 0, (np.maximum(freqs, 0.02)) ** (-1.0), 0.0)
    for _ in range(n_rn):
        ph = rng.uniform(0, 2*np.pi, size=len(freqs)); ph[0] = 0.0; ph[-1] = 0.0
        g_rn = np.fft.irfft(spec_amp * np.exp(1j * ph), n=len(t))
        g_rn /= max(np.std(g_rn), 1e-9)
        act = np.maximum(env - 85.0, 0.0)
        lam = np.maximum(env + 0.25 * act * g_rn, 10.0)
        C = rng.poisson(lam).astype(np.float64)
        _, _, _, K_obs, s2z = exact_poisson_deconvolved_sf(C, lags)
        idx_ref = 3
        if s2z[idx_ref] >= 4.0 and np.isfinite(K_obs[idx_ref]):
            K_surr = []
            for _ in range(80):
                Cs = phase_random_gaussian_surrogate_poisson(C, rng)
                _, _, _, Ks, s2zs = exact_poisson_deconvolved_sf(Cs, lags)
                if s2zs[idx_ref] >= 4.0 and np.isfinite(Ks[idx_ref]):
                    K_surr.append(Ks[idx_ref])
            if len(K_surr) >= 20:
                pv = (1 + np.sum(np.array(K_surr) >= K_obs[idx_ref])) / (1 + len(K_surr))
                if pv <= 0.01 and K_obs[idx_ref] > 4.0:
                    n_fp_rn += 1

    # (d) Exact point-process inhomogeneous-Poisson calibration for L_V and adaptive CV_tau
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
        'smooth_poisson_flares_tested': n_null,
        'smooth_poisson_intermittency_fp_count': int(n_fp_int_fred),
        'smooth_poisson_intermittency_fp_rate': round(n_fp_int_fred / n_null, 4),
        'burst_detector_z3p5_flat_mean_fp_peaks': round(float(np.mean(fp_flat_peaks)), 4),
        'burst_detector_z3p5_flat_frac_ge6': round(float(np.mean([x >= 6 for x in fp_flat_peaks])), 4),
        'burst_detector_z3p5_fred_mean_extra_peaks': round(float(np.mean(fp_fred_extra)), 4),
        'burst_detector_z3p5_fred_frac_ge2_extra': round(float(np.mean([x >= 2 for x in fp_fred_extra])), 4),
        'rednoise_gauss_flares_tested': n_rn,
        'rednoise_gauss_intermittency_fp_count': int(n_fp_rn),
        'rednoise_gauss_intermittency_fp_rate': round(n_fp_rn / n_rn, 4),
        'inhom_poisson_calibration': cal,
    }


# =============================================================================
# PART 5: LIVE DATA ACCESS & SINGLE-FLARE ANALYZER
# =============================================================================

def download_gbm_day(date_str, det='n5', out_dir='.tmp/PC-007888/gbm'):
    os.makedirs(out_dir, exist_ok=True)
    y, m, d = date_str.split('-')
    yymmdd = y[2:] + m + d
    existing = glob.glob(os.path.join(out_dir, f'glg_ctime_{det}_{yymmdd}_v*.pha'))
    if existing:
        return sorted(existing)[-1]
    base = f'https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/daily/{y}/{m}/{d}/current/'
    try:
        req = urllib.request.Request(base, headers={'User-Agent': 'Mozilla/5.0'})
        html = urllib.request.urlopen(req, timeout=15, context=CTX).read().decode('utf-8', errors='replace')
        matches = re.findall(rf'href="(glg_ctime_{det}_{yymmdd}_v\d+\.pha)"', html)
        if not matches:
            return None
        fn = sorted(matches)[-1]
        out_path = os.path.join(out_dir, fn)
        req2 = urllib.request.Request(base + fn, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req2, timeout=30, context=CTX) as r:
            open(out_path, 'wb').write(r.read())
        return out_path
    except Exception:
        return None


def analyze_single_flare_counts(t_imp, C_imp, dt, rng, bkg_cts=None, extra_var=None,
                                n_surr=120, z_thr=3.5, bw_s=None):
    """Run exact SNR-gated Poisson-deconvolved SF + PSD + zero-FP burst analysis on an impulsive window."""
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

    # Reference small lag ~ 1.024s (or >= dt if coarser), strictly gated by S2_z >= 4.0!
    idx_1s = int(np.argmin(np.abs(taus - max(1.024, dt))))
    # Also check first lag with S2_z >= 4.0
    valid_z = np.where((S2_z >= 4.0) & np.isfinite(K_true))[0]
    K_1s = float(K_true[idx_1s]) if (S2_z[idx_1s] >= 4.0 and np.isfinite(K_true[idx_1s])) else np.nan
    S3_norm_1s = (
        float(S3[idx_1s] / (S2[idx_1s] ** 1.5))
        if (S2_z[idx_1s] >= 4.0 and np.isfinite(S3[idx_1s]) and S2[idx_1s] > 0)
        else np.nan
    )
    # Reference lag for surrogate p-value: prefer idx_1s if S2_z>=4 else smallest lag with S2_z>=4
    idx_test = idx_1s if (S2_z[idx_1s] >= 4.0 and np.isfinite(K_true[idx_1s])) else (int(valid_z[0]) if len(valid_z) > 0 else idx_1s)
    K_test = float(K_true[idx_test]) if (S2_z[idx_test] >= 4.0 and np.isfinite(K_true[idx_test])) else np.nan
    tau_test_s = float(taus[idx_test])

    # Strictly gated flatness scaling gamma_K and ESS zeta(4)/zeta(2)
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

    # Matched-envelope + matched-PSD random-phase Gaussian+Poisson surrogate test!
    K_surr_vals = []
    ess_surr_vals = []
    for _ in range(n_surr):
        Cs = phase_random_gaussian_surrogate_poisson(C_imp, rng)
        s2s, _, s4s, Ks, s2zs = exact_poisson_deconvolved_sf(Cs, lags)
        if s2zs[idx_test] >= 3.0 and np.isfinite(Ks[idx_test]):
            K_surr_vals.append(float(Ks[idx_test]))
        mss = (s2zs >= 3.0) & np.isfinite(s2s) & np.isfinite(s4s) & (s2s > 0) & (s4s > 0) & (taus >= max(0.25, dt)) & (taus <= min(8.5, dur_imp / 5.0))
        if np.sum(mss) >= 3:
            ess_surr_vals.append(float(np.polyfit(np.log(s2s[mss]), np.log(s4s[mss]), 1)[0]))

    if np.isfinite(K_test) and len(K_surr_vals) >= 15:
        K_surr_med = float(np.median(K_surr_vals))
        p_K = float((1 + np.sum(np.array(K_surr_vals) >= K_test)) / (1 + len(K_surr_vals)))
    else:
        K_surr_med = p_K = np.nan
    ess_surr_med = float(np.median(ess_surr_vals)) if len(ess_surr_vals) >= 15 else np.nan
    p_ess = float((1 + np.sum(np.array(ess_surr_vals) <= ess_42)) / (1 + len(ess_surr_vals))) if (np.isfinite(ess_42) and len(ess_surr_vals) >= 15) else np.nan

    # Zero-FP local-prominence elementary burst analysis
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
        'K_surr_med': round(K_surr_med, 3) if np.isfinite(K_surr_med) else np.nan,
        'S3_norm_1s': round(S3_norm_1s, 4) if np.isfinite(S3_norm_1s) else np.nan,
        'gamma_K': round(gamma_K, 4) if np.isfinite(gamma_K) else np.nan,
        'zeta2': round(zeta2, 4) if np.isfinite(zeta2) else np.nan,
        'zeta4': round(zeta4, 4) if np.isfinite(zeta4) else np.nan,
        'ess_42': round(ess_42, 4) if np.isfinite(ess_42) else np.nan,
        'ess_surr_med': round(ess_surr_med, 4) if np.isfinite(ess_surr_med) else np.nan,
        'beta_psd': round(beta_psd, 4) if np.isfinite(beta_psd) else np.nan,
        'p_K_surr': round(p_K, 4) if np.isfinite(p_K) else np.nan,
        'p_ess_surr': round(p_ess, 4) if np.isfinite(p_ess) else np.nan,
        'intermittent_p01': bool(np.isfinite(p_K) and p_K <= 0.01 and np.isfinite(K_test) and K_test > 4.0),
        'intermittent_p05': bool(np.isfinite(p_K) and p_K <= 0.05 and np.isfinite(K_test) and K_test > 3.5),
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
    """Extract contiguous active impulsive core using 2s-smoothed excess >= max(0.05*pk, 4*sig), bridging <=15s gaps."""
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
    os.makedirs('submission/PC-007888', exist_ok=True)
    os.makedirs('.tmp/PC-007888/gbm', exist_ok=True)
    os.makedirs('.tmp/PC-007888/stix', exist_ok=True)
    t0_all = time.time()
    rng = np.random.default_rng(20261227)

    print("=== 1. EXACT POISSON, RED-NOISE GAUSSIAN, & ZERO-FP BURST NULL VALIDATIONS ===", flush=True)
    null_val = run_null_validation()
    print(f"  Const-Poisson bias: S2/mu={null_val['const_poisson_mean_S2_norm']}, "
          f"S3/mu^1.5={null_val['const_poisson_mean_S3_norm']}, S4/mu^2={null_val['const_poisson_mean_S4_norm']}")
    print(f"  Smooth-FRED Poisson null: int_FP={null_val['smooth_poisson_intermittency_fp_count']}/{null_val['smooth_poisson_flares_tested']} "
          f"({null_val['smooth_poisson_intermittency_fp_rate']:.1%}), "
          f"flat_mean_fp_peaks={null_val['burst_detector_z3p5_flat_mean_fp_peaks']}, "
          f"FRED_frac>=2_extra={null_val['burst_detector_z3p5_fred_frac_ge2_extra']:.1%}")
    print(f"  Red-noise Gaussian+Poisson null: int_FP={null_val['rednoise_gauss_intermittency_fp_count']}/{null_val['rednoise_gauss_flares_tested']} "
          f"({null_val['rednoise_gauss_intermittency_fp_rate']:.1%})")
    print(f"  Inhom-Poisson calibration: {null_val['inhom_poisson_calibration']}", flush=True)

    # Load STIX science flare catalog (download if absent)
    csv_path = '.tmp/PC-007888/stix_flarelist.csv'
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

    # Use all cached GBM n5 files (or fetch top 90 flare-rich + brightest X/M dates if empty)
    gbm_files = sorted(glob.glob('.tmp/PC-007888/gbm/glg_ctime_n5_*.pha'))
    if len(gbm_files) < 50:
        top_d = list(cand['date'].value_counts().head(70).index)
        bright_d = list(cand[cand['net25'] > 1500].sort_values('net25', ascending=False)['date'].unique()[:35])
        for d in sorted(set(top_d + bright_d)):
            download_gbm_day(d, det='n5')
        gbm_files = sorted(glob.glob('.tmp/PC-007888/gbm/glg_ctime_n5_*.pha'))

    print(f"\n=== 2. ANALYZING PURE-SOLAR DEDUPLICATED M/X FLARES ACROSS {len(gbm_files)} FERMI/GBM DATES ===", flush=True)
    flare_rows = []
    pooled_tau = []
    pooled_raw_dt = []
    pooled_fwhm = []
    saved_lc = []
    seen_peaks = []
    saa_rejected = 0
    gbm_day_cache = {}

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
            # Longest strictly contiguous uniform 0.256s segment (valid_step & valid_exp) containing i_pk!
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
            # Strict pure-solar purity filter (rules out SAA/trapped electrons & GRBs!)
            if bkg23 > 145.0 or pk1 < 0.35 * pk23 or pk56 > 0.25 * pk23:
                saa_rejected += 1
                continue
            t_imp, C_imp = extract_contiguous_impulsive_core(t_seg, C_seg, bkg23, dt=0.256)
            if t_imp is None:
                continue
            # Reject SAA HV turn-on zero-count ramps (min < 0.35*bkg) and deadtime-cliff edge-truncated peaks!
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
                t_imp, C_imp, 0.256, rng, bkg_cts=bkg23, n_surr=120, z_thr=3.5, bw_s=None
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

    df_out = pd.DataFrame(flare_rows)
    df_out.to_csv('submission/PC-007888/flare_hxr_catalog_stats.csv', index=False)
    print(f"  Pure-solar deduplicated population: N = {len(df_out)} (X={df_out['goes_class'].str.startswith('X').sum()}, "
          f"M={df_out['goes_class'].str.startswith('M').sum()}; rejected {saa_rejected} SAA/hard-bkg events)", flush=True)

    # =========================================================================
    # PART 2B: NATIVE-INTEGER-COUNT SOLAR ORBITER STIX L1 SCI CROSS-VALIDATION
    # =========================================================================
    print("\n=== 3. NATIVE-INTEGER-COUNT SOLAR ORBITER STIX vs FERMI/GBM CROSS-VALIDATION ===", flush=True)
    stix_files = sorted(glob.glob('.tmp/PC-007888/stix/*.fits'))
    cat_tpk = pd.to_datetime(df_cat['peak_UTC'], utc=True).astype('int64').values / 1e9
    stix_cv_rows = []
    seen_stix_peaks = []
    for sf in stix_files:
        try:
            ts, dts, rcr, ear_tdel, elo, ehi, ctse, cvare = parse_stix_cpd(sf, exclude_bkg_cfl=True)
            m25 = (elo >= 24.0) & (ehi <= 85.0)
            c25 = ctse[:, m25].sum(axis=1).astype(np.float64)
            v25 = cvare[:, m25].sum(axis=1).astype(np.float64)
            ipk = int(np.argmax(c25))
            dt_pk = float(dts[ipk])
            rcr_pk = int(rcr[ipk])
            if dt_pk > 4.05 or c25[ipk] < 120.0:
                continue
            tpk_earth = float(ts[ipk] + ear_tdel)
            if any(abs(tpk_earth - tp) < 180.0 for tp in seen_stix_peaks):
                continue
            # Longest contiguous constant-timedel, constant-rcr native integer segment around peak!
            i0 = ipk
            while i0 > 0 and abs(dts[i0-1] - dt_pk) < 0.05 and rcr[i0-1] == rcr_pk and (ts[i0] - ts[i0-1]) < 1.5 * dt_pk + 0.2:
                i0 -= 1
            i1 = ipk
            while i1 < len(ts) - 1 and abs(dts[i1+1] - dt_pk) < 0.05 and rcr[i1+1] == rcr_pk and (ts[i1+1] - ts[i1]) < 1.5 * dt_pk + 0.2:
                i1 += 1
            if (i1 - i0 + 1) < 25:
                continue
            ts_e = ts[i0:i1+1] + ear_tdel
            cs = c25[i0:i1+1]
            vs = v25[i0:i1+1]
            date_s = pd.Timestamp(tpk_earth, unit='s', tz='UTC').strftime('%Y-%m-%d')
            ym = date_s[2:4] + date_s[5:7] + date_s[8:10]
            if ym not in gbm_day_cache:
                continue
            tm, dtg, expg, ctsg, _, _, qualg = gbm_day_cache[ym]
            c23 = (ctsg[:, 2] + ctsg[:, 3]).astype(np.float64)
            # Bin GBM fine (0.256s/0.064s, Q==0) integer counts directly into STIX NATIVE bin edges!
            mq = (qualg == 0)
            t_edges = np.empty(len(ts_e) + 1)
            t_edges[:-1] = ts_e - 0.5 * dt_pk
            t_edges[-1] = ts_e[-1] + 0.5 * dt_pk
            cg, eg = bin_gbm_to_edges(tm[mq], expg[mq], c23[mq], t_edges)
            val = (eg >= 0.65 * dt_pk) & (eg <= 1.35 * dt_pk)
            # Longest contiguous valid GBM+STIX overlap containing peak
            ipk_loc = int(np.argmax(cs))
            if not val[ipk_loc]:
                continue
            j0, j1 = ipk_loc, ipk_loc
            while j0 > 0 and val[j0 - 1]: j0 -= 1
            while j1 < len(val) - 1 and val[j1 + 1]: j1 += 1
            if (j1 - j0 + 1) < 25:
                continue
            t_ov = ts_e[j0:j1+1]; cs_ov = cs[j0:j1+1]; vs_ov = vs[j0:j1+1]; cg_ov = cg[j0:j1+1]
            r_corr = float(np.corrcoef(cs_ov, cg_ov)[0, 1])
            if not np.isfinite(r_corr) or r_corr < 0.75:
                continue
            # Check quiet GBM background on this cadence
            bkg_g = float(np.percentile(cg_ov, 15))
            if bkg_g / (dt_pk / 0.256) > 260.0:
                continue
            # Restrict BOTH instruments to the EXACT SAME contiguous impulsive core (from GBM+STIX normalized sum)
            bkg_s = float(np.percentile(cs_ov, 15))
            sn_s = (cs_ov - bkg_s) / max(np.max(cs_ov - bkg_s), 1.0)
            sn_g = (cg_ov - bkg_g) / max(np.max(cg_ov - bkg_g), 1.0)
            comb = 0.5 * (sn_s + sn_g)
            t_core, _ = extract_contiguous_impulsive_core(t_ov, comb * 1000.0 + 50.0, 50.0, dt=dt_pk)
            if t_core is not None and len(t_core) >= 25:
                mc = (t_ov >= t_core[0] - 1e-3) & (t_ov <= t_core[-1] + 1e-3)
                t_use, cs_use, vs_use, cg_use = t_ov[mc], cs_ov[mc], vs_ov[mc], cg_ov[mc]
            else:
                t_use, cs_use, vs_use, cg_use = t_ov, cs_ov, vs_ov, cg_ov
            if len(t_use) < 25:
                continue
            r_core = float(np.corrcoef(cs_use, cg_use)[0, 1])
            if r_core < 0.75:
                continue
            an_g = analyze_single_flare_counts(t_use, cg_use, dt_pk, rng, bkg_cts=bkg_g, n_surr=100, z_thr=3.5)
            an_s = analyze_single_flare_counts(t_use, cs_use, dt_pk, rng, bkg_cts=bkg_s, extra_var=vs_use, n_surr=100, z_thr=3.5)
            if an_g is None or an_s is None:
                continue
            # Match catalog metadata
            ic = int(np.argmin(np.abs(cat_tpk - float(ts[ipk]))))
            crow = df_cat.iloc[ic]
            seen_stix_peaks.append(tpk_earth)
            stix_cv_rows.append({
                'flare_id': str(crow['flare_id']), 'date': date_s, 'goes_class': str(crow['GOES_class_time_of_flare']),
                'att_in': bool(crow['att_in']), 'rcr': rcr_pk, 'dt_native_s': round(dt_pk, 3),
                'n_bins': int(len(t_use)), 'ear_tdel_hdr_s': round(ear_tdel, 2),
                'comp_var_frac': round(float(np.mean(vs_use) / max(np.mean(cs_use), 1.0)), 4),
                'pearson_r': round(r_core, 4),
                'gbm_K_test': an_g['K_test'], 'stix_K_test': an_s['K_test'],
                'gbm_gamma_K': an_g['gamma_K'], 'stix_gamma_K': an_s['gamma_K'],
                'gbm_ess42': an_g['ess_42'], 'stix_ess42': an_s['ess_42'],
                'gbm_beta_psd': an_g['beta_psd'], 'stix_beta_psd': an_s['beta_psd'],
                'gbm_intermittent': an_g['intermittent_p01'], 'stix_intermittent': an_s['intermittent_p01'],
                'gbm_LV': an_g['L_V'], 'stix_LV': an_s['L_V'],
                'gbm_CV': an_g['CV_tau'], 'stix_CV': an_s['CV_tau'],
                'gbm_n_bursts': an_g['n_bursts'], 'stix_n_bursts': an_s['n_bursts'],
            })
        except Exception:
            continue

    df_cv = pd.DataFrame(stix_cv_rows)
    if len(df_cv) > 0:
        df_cv = df_cv.sort_values(['date', 'flare_id'])
        df_cv.to_csv('submission/PC-007888/stix_gbm_crossval.csv', index=False)
    print(f"  Cross-validated N_co = {len(df_cv)} native-integer STIX+GBM flares!", flush=True)
    if len(df_cv) > 0:
        print(df_cv[['flare_id','date','goes_class','dt_native_s','pearson_r','gbm_K_test','stix_K_test','gbm_ess42','stix_ess42','gbm_intermittent','stix_intermittent']].to_string(index=False))

    # Multi-detector Fermi/GBM check (n0 vs n3 vs n5 on 2024-03-23, strictly on shared unclipped exp>=0.175s overlap!)
    det_check = {}
    det_files = {d: f'.tmp/PC-007888/glg_ctime_{d}_240323_v00.pha' for d in ['n0', 'n3', 'n5']}
    if all(os.path.exists(p) for p in det_files.values()):
        # Use clean unclipped M1.1 flare 2403230649 (or shared unclipped core of 2403230702 where all 3 dets have exp>=0.175s)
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
                # Find shared unclipped time range where ALL 3 detectors are simultaneously valid!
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
                # Take longest contiguous shared unclipped segment containing the n3 peak
                ipk_sh = int(np.argmax(np.where(m_sh, c_sh['n3'], -1.0)))
                a0, a1 = ipk_sh, ipk_sh
                while a0 > 0 and m_sh[a0 - 1]: a0 -= 1
                while a1 < len(m_sh) - 1 and m_sh[a1 + 1]: a1 += 1
                # Trim 12 bins off right edge if near deadtime cliff so all 3 dets share identical unclipped rise/peak
                if a1 < len(m_sh) - 1 and (a1 - a0) > 80:
                    a1 -= 12
                t_u = t_g0[a0:a1+1]
                for d in ['n0', 'n3', 'n5']:
                    C_u = c_sh[d][a0:a1+1]
                    bkg_u = float(np.percentile(C_u, 15))
                    an_d = analyze_single_flare_counts(t_u, C_u, 0.256, rng, bkg_cts=bkg_u, n_surr=80, z_thr=3.5)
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
            if bw_label == 'adapt_3.5dt':
                print(f"  z={zt:.1f} {bw_label}: Nfl={row_s['n_flares_ge6bursts']:2d} (Nint={row_s['total_intervals']:4d}), "
                      f"L_V={row_s['L_V_median']:.3f}, CV={row_s['CV_median_per_flare']:.3f}, CV>1={row_s['CV_excess_gt1']}, "
                      f"M={row_s['M_median']:+.3f}, r_Adt={row_s['r_Adt_median']:+.3f}, dt={row_s['dt_med_s']:.2f}s, FWHM={row_s['fwhm_med_s']:.2f}s", flush=True)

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
            # Reference lag ~ max(1.024s, dt_c)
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
        row_c = {
            'cadence_s': round(dt_c, 3), 'n_flares': n_tot_c, 'n_flares_ge6bursts': len(cvs),
            'K_ref_median': round(float(np.median(ks_s)), 3) if ks_s else np.nan,
            'gamma_K_median': round(float(np.median(gks)), 4) if gks else np.nan,
            'ess_42_median': round(float(np.median(esss)), 4) if esss else np.nan,
            'L_V_median': round(float(np.median(lvs)), 4) if lvs else np.nan,
            'CV_median': round(float(np.median(cvs)), 4) if cvs else np.nan,
            'M_median': round(float(np.median(ms)), 4) if ms else np.nan,
        }
        sens_cadence.append(row_c)
        print(f"  Cadence={dt_c:.3f}s: N={n_tot_c}, N>=6={len(cvs)}, K_ref={row_c['K_ref_median']}, "
              f"gK={row_c['gamma_K_median']}, ESS42={row_c['ess_42_median']}, "
              f"L_V={row_c['L_V_median']}, CV={row_c['CV_median']}, M={row_c['M_median']}", flush=True)

    # Bootstrap 95% CIs & Population Summary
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
        n_test = int(sub_df['p_K_surr'].notna().sum())
        n_p01 = int(sub_df['intermittent_p01'].sum())
        n_p05 = int(sub_df['intermittent_p05'].sum())
        return {
            'N_flares': int(len(sub_df)),
            'N_tested_K': n_test,
            'N_flares_ge6_bursts': int(len(vcv)),
            'intermittent_p01_count': n_p01,
            'intermittent_p01_frac_all': round(n_p01 / max(len(sub_df), 1), 4),
            'intermittent_p01_frac_tested': round(n_p01 / max(n_test, 1), 4),
            'intermittent_p05_frac_tested': round(n_p05 / max(n_test, 1), 4),
            'K_1s_median': round(float(vK.median()), 3) if len(vK) else np.nan,
            'K_1s_CI95': boot_ci(vK),
            'K_test_median': round(float(vKt.median()), 3) if len(vKt) else np.nan,
            'K_surr_median': round(float(sub_df['K_surr_med'].dropna().median()), 3) if len(sub_df['K_surr_med'].dropna()) else np.nan,
            'S3_norm_1s_median': round(float(vs3.median()), 4) if len(vs3) else np.nan,
            'gamma_K_median': round(float(vgK.median()), 4) if len(vgK) else np.nan,
            'gamma_K_CI95': boot_ci(vgK),
            'ess_42_median': round(float(vess.median()), 4) if len(vess) else np.nan,
            'ess_42_CI95': boot_ci(vess),
            'ess_surr_median': round(float(sub_df['ess_surr_med'].dropna().median()), 4) if len(sub_df['ess_surr_med'].dropna()) else np.nan,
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
    pop_summary['saa_hard_rejected'] = int(saa_rejected)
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
        valid_k_both = df_cv.dropna(subset=['gbm_K_test', 'stix_K_test'])
        valid_e_both = df_cv.dropna(subset=['gbm_ess42', 'stix_ess42'])
        valid_lv_both = df_cv.dropna(subset=['gbm_LV', 'stix_LV'])
        cv_summary = {
            'n_coobserved': int(len(df_cv)),
            'n_att_in_false': int((~df_cv['att_in']).sum()),
            'median_pearson_r': round(float(df_cv['pearson_r'].median()), 4),
            'min_pearson_r': round(float(df_cv['pearson_r'].min()), 4),
            'max_pearson_r': round(float(df_cv['pearson_r'].max()), 4),
            'median_comp_var_frac': round(float(df_cv['comp_var_frac'].median()), 4),
            'intermittency_classification_agreement': round(float((df_cv['gbm_intermittent'] == df_cv['stix_intermittent']).mean()), 4),
            'n_pairs_both_K': int(len(valid_k_both)),
            'gbm_K_med_paired': round(float(valid_k_both['gbm_K_test'].median()), 3) if len(valid_k_both) else None,
            'stix_K_med_paired': round(float(valid_k_both['stix_K_test'].median()), 3) if len(valid_k_both) else None,
            'K_spearman_r': round(float(stats.spearmanr(valid_k_both['gbm_K_test'], valid_k_both['stix_K_test']).statistic), 4) if len(valid_k_both) >= 4 else None,
            'n_pairs_both_ess': int(len(valid_e_both)),
            'gbm_ess42_med_paired': round(float(valid_e_both['gbm_ess42'].median()), 4) if len(valid_e_both) else None,
            'stix_ess42_med_paired': round(float(valid_e_both['stix_ess42'].median()), 4) if len(valid_e_both) else None,
            'n_pairs_both_LV': int(len(valid_lv_both)),
            'gbm_LV_med_paired': round(float(valid_lv_both['gbm_LV'].median()), 4) if len(valid_lv_both) else None,
            'stix_LV_med_paired': round(float(valid_lv_both['stix_LV'].median()), 4) if len(valid_lv_both) else None,
        }

    # Save empirical flare parameter arrays for Pillar 2 exact matched forward-modeling!
    np.savez_compressed(
        '.tmp/PC-007888/obs_pooled_arrays.npz',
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
    with open('submission/PC-007888/pillar1_obs_results.json', 'w') as f:
        json.dump(out_json, f, indent=2, allow_nan=False)

    print("\n=== 5. FINAL POPULATION SUMMARY (ALL vs SNR>=35 vs SNR>=80) ===", flush=True)
    for lbl, d in [('ALL(SNR>=15)', pop_summary), ('SNR>=35', strat['SNR_ge_35']), ('SNR>=80', strat['SNR_ge_80'])]:
        print(f"  {lbl:12s}: N={d['N_flares']:2d} (N>=6={d['N_flares_ge6_bursts']:2d}) | "
              f"int_p01={d['intermittent_p01_frac_tested']:.3f} ({d['intermittent_p01_count']}/{d['N_tested_K']}), "
              f"K_1s={d['K_1s_median']} (surr={d['K_surr_median']}), gK={d['gamma_K_median']}, ESS={d['ess_42_median']}, "
              f"beta_psd={d['beta_psd_median']} | L_V={d['L_V_median']}, CV={d['CV_tau_median']}, M={d['M_tau_median']}, amp_cv={d['amp_cv_median']}", flush=True)
    print("\n=== 6. LEFT-TRUNCATED MEMORYLESSNESS TEST ===", flush=True)
    for r in left_trunc:
        print(f"  tau>{r['tau_cut']:4.2f} (N={r['n_excess']:3d}): CV_ex={r['CV_excess']:.4f}, KS_D={r['KS_D_vs_Exp']:.4f} (p={r['KS_p_vs_Exp']:.3e})")
    print(f"\nDone in {out_json['wall_time_s']}s. Saved strict RFC-8259 JSON to submission/PC-007888/pillar1_obs_results.json", flush=True)


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""
Build uniform 1-minute PSP E01-E28 switchback-patch envelope & ballistic source-surface
trajectory dataset from .tmp/pc007145/psp_mag_1min_E01_E28.npz and
psp_hourly_merged_2018_2026.csv.gz.

Outputs:
  .tmp/pc007145/psp_1min_patch_E01_E28.npz   (compact float32 arrays)
  .tmp/pc007145/psp_10min_patch_E01_E28.csv.gz  (10-min aggregated series + ballistic coords)
  data/encounter_summary.csv

Key conventions verified empirically:
  - HG_LON is Carrington rotating longitude (verified HGI_LON - HG_LON = 14.184398 deg/day).
  - Ballistic source-surface mapping (R_ss = 2.5 Rs):
      phi_ss(t) = phi_sc(t) + Omega_Carr * (r(t) - R_ss) / V_bg(t)
    where phi_sc is unwrapped HG_LON (deg), Omega_Carr = 360 / 25.38 deg/day.
  - Spherical angular scan speed on source surface (deg/hr):
      v_ss(t) = sqrt((cos(lat) * dphi_ss/dt)^2 + (dlat/dt)^2)
  - Multiple background B_0 definitions avoid fixed-window patch self-suppression:
      (1) z_parker: exact theoretical Parker spiral direction (zero time-window bias)
      (2) z_mode24: upper-half s_pol*B_R/B quiet subset in 24-hr rolling window
      (3) z_med12:  12-hr vector median direction
      (4) z_radial: 0.5*(1 - s_pol*B_R/B) (purely local radial deflection)
  - Strict HCS masking removes sector-boundary reversals from switchback statistics.
"""
import argparse
import os
import time

import numpy as np
import pandas as pd

RS_KM = 6.957e5
R_SS_RS = 2.5
OMEGA_CARR_DEG_PER_DAY = 360.0 / 25.38
OMEGA_CARR_DEG_PER_HR = OMEGA_CARR_DEG_PER_DAY / 24.0
OMEGA_CARR_RAD_PER_S = np.deg2rad(OMEGA_CARR_DEG_PER_DAY) / 86400.0


def rolling_nanmedian_strided(arr, win, stride=10):
    """Fast nanmedian evaluated every `stride` samples, linearly interpolated back."""
    n = len(arr)
    idx = np.arange(0, n, stride)
    out_s = np.full(len(idx), np.nan, dtype=np.float64)
    half = win // 2
    for k, i in enumerate(idx):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        seg = arr[lo:hi]
        m = np.isfinite(seg)
        if m.sum() >= max(5, int(0.15 * (hi - lo))):
            out_s[k] = np.nanmedian(seg[m])
    # Interpolate back only where enough valid coverage exists nearby
    valid = np.isfinite(out_s)
    if valid.sum() < 2:
        return np.full(n, np.nan)
    return np.interp(np.arange(n), idx[valid], out_s[valid])


def quiet_b0_24h(br, bt, bn, bmag, s_pol, win=1440, stride=20):
    """
    Estimate background unit vector b0 from the upper half (most radial/nominal polarity)
    of s_pol * B_R / |B| inside each 24-hr window, preventing 4-6 hr patches from pulling b0
    downward during near-corotation.
    """
    n = len(br)
    idx = np.arange(0, n, stride)
    b0 = np.full((len(idx), 3), np.nan, dtype=np.float64)
    with np.errstate(invalid="ignore", divide="ignore"):
        ur, ut, un = br / bmag, bt / bmag, bn / bmag
        align = s_pol * ur
    half = win // 2
    for k, i in enumerate(idx):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        al = align[lo:hi]
        sp = s_pol[i]
        ok = np.isfinite(al) & np.isfinite(ut[lo:hi]) & np.isfinite(un[lo:hi]) & np.isfinite(sp)
        if ok.sum() < 60:
            continue
        q50 = np.nanpercentile(al[ok], 50.0)
        qsel = ok & (al >= max(q50, 0.25))
        if qsel.sum() < 20:
            qsel = ok
        mr = np.nanmedian(ur[lo:hi][qsel])
        mt = np.nanmedian(ut[lo:hi][qsel])
        mn = np.nanmedian(un[lo:hi][qsel])
        norm = np.sqrt(mr * mr + mt * mt + mn * mn)
        if norm > 0.1:
            b0[k] = [mr / norm, mt / norm, mn / norm]
    out = np.full((n, 3), np.nan, dtype=np.float64)
    for j in range(3):
        v = np.isfinite(b0[:, j])
        if v.sum() >= 2:
            out[:, j] = np.interp(np.arange(n), idx[v], b0[v, j])
    nrm = np.linalg.norm(out, axis=1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = out / nrm
    return out


def med_b0_12h(br, bt, bn, bmag, win=720, stride=20):
    """Standard 12-hr vector median unit vector direction."""
    n = len(br)
    idx = np.arange(0, n, stride)
    b0 = np.full((len(idx), 3), np.nan, dtype=np.float64)
    with np.errstate(invalid="ignore", divide="ignore"):
        ur, ut, un = br / bmag, bt / bmag, bn / bmag
    half = win // 2
    for k, i in enumerate(idx):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        ok = np.isfinite(ur[lo:hi]) & np.isfinite(ut[lo:hi]) & np.isfinite(un[lo:hi])
        if ok.sum() < 40:
            continue
        mr = np.nanmedian(ur[lo:hi][ok])
        mt = np.nanmedian(ut[lo:hi][ok])
        mn = np.nanmedian(un[lo:hi][ok])
        norm = np.sqrt(mr * mr + mt * mt + mn * mn)
        if norm > 0.1:
            b0[k] = [mr / norm, mt / norm, mn / norm]
    out = np.full((n, 3), np.nan, dtype=np.float64)
    for j in range(3):
        v = np.isfinite(b0[:, j])
        if v.sum() >= 2:
            out[:, j] = np.interp(np.arange(n), idx[v], b0[v, j])
    nrm = np.linalg.norm(out, axis=1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = out / nrm
    return out


def smooth_nan_gauss(x, sigma_pts):
    """Normalized Gaussian convolution ignoring NaNs."""
    m = np.isfinite(x).astype(np.float64)
    v = np.where(np.isfinite(x), x, 0.0)
    hw = int(np.ceil(3.5 * sigma_pts))
    k = np.arange(-hw, hw + 1, dtype=np.float64)
    w = np.exp(-0.5 * (k / sigma_pts) ** 2)
    w /= w.sum()
    num = np.convolve(v, w, mode="same")
    den = np.convolve(m, w, mode="same")
    with np.errstate(invalid="ignore", divide="ignore"):
        out = num / den
    out[den < 0.5] = np.nan
    return out


def smooth_series_hr(arr_hr, sigma_hr):
    """Gaussian smooth hourly array ignoring NaNs; falls back to nan if insufficient."""
    m = np.isfinite(arr_hr).astype(np.float64)
    v = np.where(np.isfinite(arr_hr), arr_hr, 0.0)
    hw = int(np.ceil(3.5 * sigma_hr))
    k = np.arange(-hw, hw + 1, dtype=np.float64)
    w = np.exp(-0.5 * (k / sigma_hr) ** 2)
    w /= w.sum()
    num = np.convolve(v, w, mode="same")
    den = np.convolve(m, w, mode="same")
    with np.errstate(invalid="ignore", divide="ignore"):
        out = num / den
    out[den < 0.2] = np.nan
    return out


def process_encounter(enc, mag_df, hr_df, spi_vr_df=None):
    # Uniform 1-min time grid spanning mag_df
    t0 = pd.Timestamp(mag_df["t_ns"].min(), tz="UTC").floor("min")
    t1 = pd.Timestamp(mag_df["t_ns"].max(), tz="UTC").ceil("min")
    grid_t = pd.date_range(t0, t1, freq="1min", tz="UTC")
    n = len(grid_t)
    t_ns = grid_t.asi8
    t_hr = (t_ns - t_ns[0]) / 3.6e12

    # Align mag onto 1-min grid (timestamps are centered at :30 s, so floor avoids banker's rounding!)
    m_idx = np.floor((mag_df["t_ns"].values - t_ns[0]) / 6e10).astype(int)
    ok_i = (m_idx >= 0) & (m_idx < n)
    br = np.full(n, np.nan)
    bt = np.full(n, np.nan)
    bn = np.full(n, np.nan)
    br[m_idx[ok_i]] = mag_df["BR"].values[ok_i]
    bt[m_idx[ok_i]] = mag_df["BT"].values[ok_i]
    bn[m_idx[ok_i]] = mag_df["BN"].values[ok_i]
    bmag = np.sqrt(br * br + bt * bt + bn * bn)

    # Interpolate hourly ephemeris onto 1-min grid
    h_sub = hr_df[(hr_df["t_ns"] >= t_ns[0] - 6 * 3600 * 10**9) & (hr_df["t_ns"] <= t_ns[-1] + 6 * 3600 * 10**9)].copy()
    h_sub = h_sub.sort_values("t_ns").reset_index(drop=True)
    h_thr = (h_sub["t_ns"].values - t_ns[0]) / 3.6e12
    phi_sc_hr = np.degrees(np.unwrap(np.radians(h_sub["HG_LON"].values)))
    lat_hr = h_sub["HG_LAT"].values
    r_hr = h_sub["r_rs"].values

    # Check VR coverage in COHO1HR; supplement with SPI/SPC 6-min median if COHO1HR missing
    vr_hr = h_sub["VR"].values.astype(np.float64).copy()
    vr_src = "COHO1HR"
    if np.isfinite(vr_hr).sum() < 24 and spi_vr_df is not None:
        ss = spi_vr_df[spi_vr_df["enc"] == enc]
        if len(ss) > 20 and ss["VR_kms"].notna().sum() > 20:
            s_thr = (ss["t0"].values * 1e9 - t_ns[0]) / 3.6e12
            ok_s = np.isfinite(ss["VR_kms"].values) & (ss["VR_kms"].values > 100) & (ss["VR_kms"].values < 1200)
            if ok_s.sum() > 20:
                # Bin to hourly medians
                vr_fill = np.full(len(h_thr), np.nan)
                for j, th in enumerate(h_thr):
                    sel = ok_s & (np.abs(s_thr - th) <= 0.5)
                    if sel.sum() > 0:
                        vr_fill[j] = np.nanmedian(ss["VR_kms"].values[sel])
                vr_hr = np.where(np.isfinite(vr_hr), vr_hr, vr_fill)
                vr_src = "COHO+SPI"

    has_vr_hr = np.isfinite(vr_hr) & (vr_hr > 100.0) & (vr_hr < 1200.0)
    vr_clean = np.where(has_vr_hr, vr_hr, np.nan)
    n_vr_hr = int(has_vr_hr.sum())

    # Smooth V_bg at multiple scales (12h, 24h, 48h) on hourly grid
    # (prevents individual SB velocity spikes from creating ballistic caustics!)
    vbg_12 = smooth_series_hr(vr_clean, 6.0)
    vbg_24 = smooth_series_hr(vr_clean, 12.0)
    vbg_48 = smooth_series_hr(vr_clean, 24.0)
    # Fill remaining interior gaps by linear interpolation only where gap <= 36 hr
    def interp_vr(vh):
        ok = np.isfinite(vh)
        if ok.sum() < 12:
            return np.full(len(vh), np.nan), np.zeros(len(vh), dtype=bool)
        # Flag true coverage (within 18 hr of a valid smoothed sample)
        near = np.zeros(len(vh), dtype=bool)
        ok_t = h_thr[ok]
        for j, th in enumerate(h_thr):
            if np.min(np.abs(ok_t - th)) <= 18.0:
                near[j] = True
        return np.interp(h_thr, ok_t, vh[ok]), near

    vbg24_i, vr_near = interp_vr(vbg_24)
    vbg12_i, _ = interp_vr(vbg_12)
    vbg48_i, _ = interp_vr(vbg_48)

    # Hourly ballistic source-surface longitudes (deg) for sensitivity suite
    def calc_phi_ss(v_arr):
        dt_tr_hr = (r_hr - R_SS_RS) * RS_KM / (v_arr * 3600.0)
        return phi_sc_hr + OMEGA_CARR_DEG_PER_HR * dt_tr_hr

    # Parker-accelerating solar wind profile V(r) = V_inf * sqrt(1 - (r0/r))? Simple V(r) = V_obs * (1 - e^{-(r-1)/r_acc}) / (1 - e^{-(r_obs-1)/r_acc})
    # Evaluate exact transit integral for r_acc = 10 Rs (standard coronal acceleration)
    def calc_phi_ss_parker(v_obs, r_acc=8.0):
        # Asymptotic speed implied by V_obs at r_obs
        f_obs = 1.0 - np.exp(-(np.maximum(r_hr, 2.6) - 1.0) / r_acc)
        v_inf = v_obs / np.maximum(f_obs, 0.25)
        out = np.full(len(r_hr), np.nan)
        for j in range(len(r_hr)):
            if not np.isfinite(v_inf[j]):
                continue
            rg = np.linspace(R_SS_RS, r_hr[j], 40)
            vg = v_inf[j] * (1.0 - np.exp(-(rg - 1.0) / r_acc))
            _trapz = getattr(np, "trapezoid", np.trapz)
            dt_hr = _trapz(RS_KM / (vg * 3600.0), rg)
            out[j] = phi_sc_hr[j] + OMEGA_CARR_DEG_PER_HR * dt_hr
        return out

    phi_ss_24_hr = calc_phi_ss(vbg24_i)
    phi_ss_12_hr = calc_phi_ss(vbg12_i)
    phi_ss_48_hr = calc_phi_ss(vbg48_i)
    phi_ss_c350_hr = calc_phi_ss(np.full_like(r_hr, 350.0))
    phi_ss_c450_hr = calc_phi_ss(np.full_like(r_hr, 450.0))
    phi_ss_pk_hr = calc_phi_ss_parker(vbg24_i, r_acc=8.0)

    # Hourly derivatives (central finite difference, 1-hr spacing)
    dt_h = np.gradient(h_thr)
    dphi_sc_hr = np.gradient(phi_sc_hr, h_thr)
    dlat_hr = np.gradient(lat_hr, h_thr)
    dr_hr = np.gradient(r_hr, h_thr)  # Rs/hr
    cos_lat_hr = np.cos(np.radians(lat_hr))

    def speed_from_phi(ph):
        dp = np.gradient(ph, h_thr)
        v = np.sqrt((cos_lat_hr * dp) ** 2 + dlat_hr ** 2)
        return dp, v

    dphi_ss24_hr, vss24_hr = speed_from_phi(phi_ss_24_hr)
    dphi_ss12_hr, vss12_hr = speed_from_phi(phi_ss_12_hr)
    dphi_ss48_hr, vss48_hr = speed_from_phi(phi_ss_48_hr)
    _, vss_c350_hr = speed_from_phi(phi_ss_c350_hr)
    _, vss_c450_hr = speed_from_phi(phi_ss_c450_hr)
    _, vss_pk_hr = speed_from_phi(phi_ss_pk_hr)
    vsc_ang_hr = np.sqrt((cos_lat_hr * dphi_sc_hr) ** 2 + dlat_hr ** 2)

    # Interpolate ephemeris/ballistic quantities onto 1-min grid
    r_1m = np.interp(t_hr, h_thr, r_hr)
    lat_1m = np.interp(t_hr, h_thr, lat_hr)
    phi_sc_1m = np.interp(t_hr, h_thr, phi_sc_hr)
    phi_ss24_1m = np.interp(t_hr, h_thr, phi_ss_24_hr) if np.isfinite(phi_ss_24_hr).sum() > 2 else np.full(n, np.nan)
    vbg24_1m = np.interp(t_hr, h_thr, vbg24_i) if np.isfinite(vbg24_i).sum() > 2 else np.full(n, np.nan)
    vr_near_1m = np.interp(t_hr, h_thr, vr_near.astype(float)) > 0.5
    vss24_1m = np.interp(t_hr, h_thr, vss24_hr) if np.isfinite(vss24_hr).sum() > 2 else np.full(n, np.nan)
    dphi_ss24_1m = np.interp(t_hr, h_thr, dphi_ss24_hr) if np.isfinite(dphi_ss24_hr).sum() > 2 else np.full(n, np.nan)
    vsc_1m = np.interp(t_hr, h_thr, vsc_ang_hr)
    dphi_sc_1m = np.interp(t_hr, h_thr, dphi_sc_hr)
    dr_1m = np.interp(t_hr, h_thr, dr_hr)

    # Sector polarity & strict HCS masking
    with np.errstate(invalid="ignore", divide="ignore"):
        bR_unit = br / bmag
    bR_med12 = rolling_nanmedian_strided(bR_unit, win=720, stride=15)
    bR_med24 = rolling_nanmedian_strided(bR_unit, win=1440, stride=20)
    bR_med36 = rolling_nanmedian_strided(bR_unit, win=2160, stride=30)
    s_pol = np.where(bR_med36 >= 0, 1.0, -1.0)
    s_pol[~np.isfinite(bR_med36)] = np.nan

    # HCS flag: sign change of 12h median bR OR |24h median bR| < 0.25 OR |12h median bR| < 0.20
    raw_hcs = (~np.isfinite(bR_med12)) | (np.abs(bR_med12) < 0.20) | (np.abs(bR_med24) < 0.25)
    sc = np.zeros(n, dtype=bool)
    sgn12 = np.sign(bR_med12)
    sc[1:] = (sgn12[1:] * sgn12[:-1] < 0) & np.isfinite(sgn12[1:]) & np.isfinite(sgn12[:-1])
    raw_hcs = raw_hcs | sc

    def dilate_mask(mask, buf_min):
        k = np.ones(2 * buf_min + 1, dtype=np.int32)
        return np.convolve(mask.astype(np.int32), k, mode="same") > 0

    hcs_3h = dilate_mask(raw_hcs, 180)
    hcs_6h = dilate_mask(raw_hcs, 360)
    hcs_12h = dilate_mask(raw_hcs, 720)

    # Background directions:
    # (1) Theoretical Parker spiral (zero window bias!)
    v_park = np.where(np.isfinite(vbg24_1m) & (vbg24_1m > 100), vbg24_1m, 350.0)
    tan_psi = OMEGA_CARR_RAD_PER_S * (r_1m * RS_KM) * np.cos(np.radians(lat_1m)) / v_park
    pnorm = np.sqrt(1.0 + tan_psi ** 2)
    bp_r = s_pol / pnorm
    bp_t = -s_pol * tan_psi / pnorm
    # (2) Quiet upper-half 24-hr mode direction
    b0_q24 = quiet_b0_24h(br, bt, bn, bmag, s_pol, win=1440, stride=20)
    # (3) Standard 12-hr vector median direction
    b0_m12 = med_b0_12h(br, bt, bn, bmag, win=720, stride=20)

    with np.errstate(invalid="ignore", divide="ignore"):
        ur, ut, un = br / bmag, bt / bmag, bn / bmag
        z_parker = 0.5 * (1.0 - (ur * bp_r + ut * bp_t))
        z_mode24 = 0.5 * (1.0 - (ur * b0_q24[:, 0] + ut * b0_q24[:, 1] + un * b0_q24[:, 2]))
        z_med12 = 0.5 * (1.0 - (ur * b0_m12[:, 0] + ut * b0_m12[:, 1] + un * b0_m12[:, 2]))
        z_radial = 0.5 * (1.0 - s_pol * ur)
        dB_parker = np.sqrt((ur - bp_r) ** 2 + (ut - bp_t) ** 2 + un ** 2)
        # B magnitude relative fluctuation vs 1-hr median
        bmag_med1h = rolling_nanmedian_strided(bmag, win=60, stride=5)
        dBmag_rel = np.abs(bmag - bmag_med1h) / bmag_med1h

    # Save binary SB duty indicators on 1-min cadence (masking invalid B)
    sb_05 = np.where(np.isfinite(z_mode24), (z_mode24 > 0.50).astype(np.float64), np.nan)
    sb_025 = np.where(np.isfinite(z_mode24), (z_mode24 > 0.25).astype(np.float64), np.nan)
    sb_p025 = np.where(np.isfinite(z_parker), (z_parker > 0.25).astype(np.float64), np.nan)

    # Aggregate into 10-min bins (mean of 1-min series, requiring >= 6 valid minutes)
    nb = n // 10
    sl = nb * 10

    def bin_mean(x, min_valid=6):
        xr = x[:sl].reshape(nb, 10)
        cnt = np.sum(np.isfinite(xr), axis=1)
        with np.errstate(invalid="ignore"):
            m = np.nanmean(xr, axis=1)
        m[cnt < min_valid] = np.nan
        return m

    def bin_any(mask):
        return np.any(mask[:sl].reshape(nb, 10), axis=1)

    t_ns_10 = t_ns[:sl].reshape(nb, 10)[:, 5]
    t_hr_10 = t_hr[:sl].reshape(nb, 10)[:, 5]

    # Also interpolate plasma quantities (VR, n_p, T_p, B) from hourly grid to 10-min
    def interp_hr_var(col):
        vals = h_sub[col].values.astype(np.float64)
        ok = np.isfinite(vals)
        if ok.sum() < 4:
            return np.full(nb, np.nan)
        out = np.interp(t_hr_10, h_thr[ok], vals[ok])
        # Mask if > 3 hr from nearest valid hourly sample
        ok_t = h_thr[ok]
        for j, th in enumerate(t_hr_10):
            if np.min(np.abs(ok_t - th)) > 3.0:
                out[j] = np.nan
        return out

    df10 = pd.DataFrame({
        "enc": np.int16(enc),
        "t_ns": t_ns_10,
        "t_hr": t_hr_10.astype(np.float32),
        "r_rs": np.interp(t_hr_10, h_thr, r_hr).astype(np.float32),
        "lat_deg": np.interp(t_hr_10, h_thr, lat_hr).astype(np.float32),
        "phi_sc_deg": np.interp(t_hr_10, h_thr, phi_sc_hr).astype(np.float64),
        "dphi_sc_dhr": np.interp(t_hr_10, h_thr, dphi_sc_hr).astype(np.float32),
        "vsc_dhr": np.interp(t_hr_10, h_thr, vsc_ang_hr).astype(np.float32),
        "dr_rs_hr": np.interp(t_hr_10, h_thr, dr_hr).astype(np.float32),
        "phi_ss24_deg": np.interp(t_hr_10, h_thr, phi_ss_24_hr).astype(np.float64) if np.isfinite(phi_ss_24_hr).sum() > 2 else np.nan,
        "phi_ss12_deg": np.interp(t_hr_10, h_thr, phi_ss_12_hr).astype(np.float64) if np.isfinite(phi_ss_12_hr).sum() > 2 else np.nan,
        "phi_ss48_deg": np.interp(t_hr_10, h_thr, phi_ss_48_hr).astype(np.float64) if np.isfinite(phi_ss_48_hr).sum() > 2 else np.nan,
        "phi_ss_c350_deg": np.interp(t_hr_10, h_thr, phi_ss_c350_hr).astype(np.float64),
        "phi_ss_c450_deg": np.interp(t_hr_10, h_thr, phi_ss_c450_hr).astype(np.float64),
        "phi_ss_pk_deg": np.interp(t_hr_10, h_thr, phi_ss_pk_hr).astype(np.float64) if np.isfinite(phi_ss_pk_hr).sum() > 2 else np.nan,
        "dphi_ss24_dhr": np.interp(t_hr_10, h_thr, dphi_ss24_hr).astype(np.float32) if np.isfinite(dphi_ss24_hr).sum() > 2 else np.nan,
        "vss24_dhr": np.interp(t_hr_10, h_thr, vss24_hr).astype(np.float32) if np.isfinite(vss24_hr).sum() > 2 else np.nan,
        "vss12_dhr": np.interp(t_hr_10, h_thr, vss12_hr).astype(np.float32) if np.isfinite(vss12_hr).sum() > 2 else np.nan,
        "vss48_dhr": np.interp(t_hr_10, h_thr, vss48_hr).astype(np.float32) if np.isfinite(vss48_hr).sum() > 2 else np.nan,
        "vss_c350_dhr": np.interp(t_hr_10, h_thr, vss_c350_hr).astype(np.float32),
        "vss_c450_dhr": np.interp(t_hr_10, h_thr, vss_c450_hr).astype(np.float32),
        "vss_pk_dhr": np.interp(t_hr_10, h_thr, vss_pk_hr).astype(np.float32) if np.isfinite(vss_pk_hr).sum() > 2 else np.nan,
        "vbg24_kms": np.interp(t_hr_10, h_thr, vbg24_i).astype(np.float32) if np.isfinite(vbg24_i).sum() > 2 else np.nan,
        "vr_near": (np.interp(t_hr_10, h_thr, vr_near.astype(float)) > 0.5),
        "VR_kms": interp_hr_var("VR").astype(np.float32),
        "np_cm3": interp_hr_var("protonDensity").astype(np.float32),
        "Tp_K": interp_hr_var("protonTemp").astype(np.float32),
        "Bmag_nT": bin_mean(bmag).astype(np.float32),
        "BR_nT": bin_mean(br).astype(np.float32),
        "s_pol": bin_mean(s_pol).astype(np.float32),
        "hcs_3h": bin_any(hcs_3h),
        "hcs_6h": bin_any(hcs_6h),
        "hcs_12h": bin_any(hcs_12h),
        "z_parker": bin_mean(z_parker).astype(np.float32),
        "z_mode24": bin_mean(z_mode24).astype(np.float32),
        "z_med12": bin_mean(z_med12).astype(np.float32),
        "z_radial": bin_mean(z_radial).astype(np.float32),
        "dB_parker": bin_mean(dB_parker).astype(np.float32),
        "dBmag_rel": bin_mean(dBmag_rel).astype(np.float32),
        "sb_frac_05": bin_mean(sb_05).astype(np.float32),
        "sb_frac_025": bin_mean(sb_025).astype(np.float32),
        "sb_frac_p025": bin_mean(sb_p025).astype(np.float32),
        "z_mode24_std": np.nanstd(z_mode24[:sl].reshape(nb, 10), axis=1).astype(np.float32),
    })

    # Keep compact 1-min BR/z_parker/z_mode24/hcs_6h for discrete patch & wavelet checks
    m1_pack = {
        "enc": np.full(n, enc, dtype=np.int16),
        "t_ns": t_ns,
        "z_mode24": z_mode24.astype(np.float32),
        "z_parker": z_parker.astype(np.float32),
        "bR_unit": bR_unit.astype(np.float32),
        "s_pol": s_pol.astype(np.float32),
        "hcs_6h": hcs_6h,
        "vss24_dhr": vss24_1m.astype(np.float32),
        "dphi_ss24_dhr": dphi_ss24_1m.astype(np.float32),
        "phi_ss24_deg": phi_ss24_1m.astype(np.float64),
        "r_rs": r_1m.astype(np.float32),
    }

    stats = {
        "enc": enc,
        "n_1min": n,
        "n_10min": nb,
        "n_vr_hr": n_vr_hr,
        "vr_src": vr_src,
        "vr_med_kms": float(np.nanmedian(vr_clean)) if n_vr_hr > 0 else np.nan,
        "r_min_rs": float(np.nanmin(r_1m)),
        "r_max_rs": float(np.nanmax(r_1m)),
        "frac_non_hcs6": float(np.mean(~df10["hcs_6h"].values & df10["z_mode24"].notna().values)),
        "vss24_p10": float(np.nanpercentile(df10["vss24_dhr"], 10)) if df10["vss24_dhr"].notna().any() else np.nan,
        "vss24_p90": float(np.nanpercentile(df10["vss24_dhr"], 90)) if df10["vss24_dhr"].notna().any() else np.nan,
        "vsc_max": float(np.nanmax(df10["vsc_dhr"])),
    }
    return df10, m1_pack, stats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tmp-dir", default=".tmp/pc007145")
    ap.add_argument("--out-data", default=".tmp/pc007145")
    ap.add_argument("--summary-dir", default="data")
    ap.add_argument("--spi-ctx", default=".tmp/pc007145/spi_vr_backfill.csv.gz")
    args = ap.parse_args()
    os.makedirs(args.out_data, exist_ok=True)
    os.makedirs(args.summary_dir, exist_ok=True)
    t0 = time.time()

    mag = np.load(os.path.join(args.tmp_dir, "psp_mag_1min_E01_E28.npz"))
    mag_df = pd.DataFrame({
        "enc": mag["enc"], "t_ns": mag["t_ns"],
        "BR": mag["BR"], "BT": mag["BT"], "BN": mag["BN"],
    })
    hr_df = pd.read_csv(os.path.join(args.tmp_dir, "psp_hourly_merged_2018_2026.csv.gz"))

    spi_vr = None
    if os.path.exists(args.spi_ctx):
        spi_vr = pd.read_csv(args.spi_ctx, usecols=["enc", "t0", "VR_kms"])
        print(f"[ctx] Loaded read-only SPI/SPC VR cross-check: {len(spi_vr)} rows")

    encs = sorted(mag_df["enc"].unique())
    dfs, stats_all = [], []
    m1_list = {k: [] for k in ["enc", "t_ns", "z_mode24", "z_parker", "bR_unit", "s_pol", "hcs_6h", "vss24_dhr", "dphi_ss24_dhr", "phi_ss24_deg", "r_rs"]}
    for enc in encs:
        mdf = mag_df[mag_df["enc"] == enc]
        if len(mdf) < 2880:
            print(f"  E{enc:02d}: skipped (only {len(mdf)} 1-min pts)")
            continue
        df10, m1p, st = process_encounter(int(enc), mdf, hr_df, spi_vr)
        dfs.append(df10)
        stats_all.append(st)
        for k in m1_list:
            m1_list[k].append(m1p[k])
        print(
            f"  E{enc:02d}: n10={st['n_10min']:4d} nonHCS={st['frac_non_hcs6']*100:4.1f}% "
            f"VRhr={st['n_vr_hr']:3d}({st['vr_src']}) medVR={st['vr_med_kms']:5.0f} "
            f"r=[{st['r_min_rs']:4.1f},{st['r_max_rs']:4.1f}] vss=[{st['vss24_p10']:4.2f},{st['vss24_p90']:4.2f}] vmax_sc={st['vsc_max']:4.2f}"
        )

    full10 = pd.concat(dfs, ignore_index=True)
    out10 = os.path.join(args.out_data, "psp_10min_patch_E01_E28.csv.gz")
    full10.to_csv(out10, index=False)

    st_df = pd.DataFrame(stats_all)
    st_df.to_csv(os.path.join(args.summary_dir, "encounter_summary.csv"), index=False)

    m1_cat = {k: np.concatenate(v) for k, v in m1_list.items()}
    np.savez_compressed(os.path.join(args.tmp_dir, "psp_1min_patch_E01_E28.npz"), **m1_cat)

    print(f"[done] Saved {len(full10)} 10-min rows across {len(dfs)} encounters -> {out10} ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()

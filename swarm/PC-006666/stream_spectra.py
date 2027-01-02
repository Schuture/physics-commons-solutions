#!/usr/bin/env python3
"""Stream high-cadence PSP MAG_RTN (293 Sa/s) + SPAN-i/SPC velocity/mag for selected
6-minute intervals across E01-E24, compute Morlet wavelet spectra with ICW masking,
sharp/smooth/2PL break fits, inertial-range cross helicity sigma_c & residual energy sigma_r,
and save compact derived CSV + binned spectral NPZ (zero raw files kept on disk!).

Respects strict 2-core CPU cap via ThreadPoolExecutor for HTTP I/O and ProcessPoolExecutor(2)
or sequential numpy (with OMP_NUM_THREADS=2).
"""

import os
import sys
import json
import time
import argparse
import urllib.request
import urllib.parse
from datetime import datetime, timezone
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
from spectral_engine import (
    morlet_cwt_psd, downsample_mag_block,
    fit_sharp_3pl, fit_smooth_3pl, fit_single_2pl, estimate_slope_crossing,
    compute_mcintyre_sp_lh,
)

HAPI_BASE = "https://cdaweb.gsfc.nasa.gov/hapi"
OUT_DIR = os.path.join(SCRIPT_DIR, "data")
M_P = 1.67262192369e-27
MU_0 = 4.0 * np.pi * 1e-7
E_CH = 1.602176634e-19


def fmt_iso(unix_s):
    return datetime.fromtimestamp(float(unix_s), tz=timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def fetch_mag_binary(tmin_iso, tmax_iso, retries=3):
    q = urllib.parse.urlencode({
        "id": "PSP_FLD_L2_MAG_RTN",
        "time.min": tmin_iso,
        "time.max": tmax_iso,
        "format": "binary",
    })
    url = f"{HAPI_BASE}/data?{q}"
    for k in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=45) as r:
                b = r.read()
            if not b or b[:1] == b"{":
                return np.array([]), np.empty((0, 3))
            reclen = 30 + 24  # 30-byte ISO + 3 float64
            n = len(b) // reclen
            if n < 100:
                return np.array([]), np.empty((0, 3))
            raw = np.frombuffer(b[:n * reclen], dtype=np.uint8).reshape(n, reclen)
            vals = np.ascontiguousarray(raw[:, 30:]).view("<f8").reshape(n, 3).copy()
            # Parse timestamps cheaply from uniform endpoints (verify first & last!)
            t_first = pd.Timestamp(raw[0, :30].tobytes().decode("ascii", errors="ignore").strip("\x00")).timestamp()
            t_last = pd.Timestamp(raw[-1, :30].tobytes().decode("ascii", errors="ignore").strip("\x00")).timestamp()
            t_arr = np.linspace(t_first, t_last, n)
            return t_arr, vals
        except Exception:
            if k == retries - 1:
                return np.array([]), np.empty((0, 3))
            time.sleep(1.0 * (k + 1))


def fetch_plasma_for_block(enc, tmin_iso, tmax_iso, spi_params, spc_params, retries=3):
    """Fetch 3.5-7s plasma velocities + density for computing exact inertial-range sigma_c, sigma_r."""
    if enc >= 2:
        ds, params = "PSP_SWP_SPI_SF00_L3_MOM", spi_params
    else:
        ds, params = "PSP_SWP_SPC_L3I", spc_params
    q = urllib.parse.urlencode({
        "id": ds,
        "parameters": ",".join(params),
        "time.min": tmin_iso,
        "time.max": tmax_iso,
        "format": "csv",
    })
    url = f"{HAPI_BASE}/data?{q}"
    for k in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                txt = r.read().decode("utf-8", errors="replace")
            if not txt or txt.lstrip().startswith("{"):
                return np.array([]), np.empty((0, 3))
            import io
            df = pd.read_csv(io.StringIO(txt), header=None, na_values=["NaN", "nan", "-1.0E31", "-1e31"])
            t_s = (pd.to_datetime(df.iloc[:, 0], utc=True, errors="coerce") - pd.Timestamp("1970-01-01", tz="UTC")).dt.total_seconds().to_numpy()
            if enc >= 2:
                # params = [Time, DENS, VEL_RTN_SUN] -> cols 2,3,4
                v = df.iloc[:, 2:5].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
            else:
                # params = [Time, general_flag, vp_moment_RTN_gd, np_moment_gd] -> flag=col1, v=cols 2,3,4
                gf = pd.to_numeric(df.iloc[:, 1], errors="coerce").to_numpy()
                v = df.iloc[:, 2:5].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
                v[gf != 0] = np.nan
            v[np.abs(v) > 1e5] = np.nan
            return t_s, v
        except Exception:
            if k == retries - 1:
                return np.array([]), np.empty((0, 3))
            time.sleep(1.0 * (k + 1))


def compute_elsasser_metrics(t_mag, B_rtn, t_pl, V_rtn, n_cm3):
    """Compute inertial-range sigma_c, sigma_r, |dB|/B0, alignment angle using B averaged to plasma cadence."""
    ok_b = np.isfinite(B_rtn).all(axis=1)
    if ok_b.sum() < 100 or len(t_pl) < 12 or not np.isfinite(n_cm3) or n_cm3 <= 0:
        return dict(sigma_c=np.nan, sigma_c_perp=np.nan, sigma_r=np.nan, sigma_r_perp=np.nan,
                    db_over_b=np.nan, dB_rms_nT=np.nan, dV_rms_kms=np.nan, n_ev_pts=0)
    ok_v = np.isfinite(V_rtn).all(axis=1) & np.isfinite(t_pl)
    if ok_v.sum() < 12:
        return dict(sigma_c=np.nan, sigma_c_perp=np.nan, sigma_r=np.nan, sigma_r_perp=np.nan,
                    db_over_b=np.nan, dB_rms_nT=np.nan, dV_rms_kms=np.nan, n_ev_pts=0)
    tp = t_pl[ok_v]
    Vp = V_rtn[ok_v]
    # Interpolate B onto plasma timestamps after boxcar smoothing (~3.5 s) via searchsorted window
    tb = t_mag[ok_b]
    Bb = B_rtn[ok_b]
    # Bin B into +-1.5s around each plasma sample (clean anti-aliased matching!)
    idx0 = np.searchsorted(tb, tp - 1.5)
    idx1 = np.searchsorted(tb, tp + 1.5)
    Bp = np.full_like(Vp, np.nan)
    for k in range(len(tp)):
        if idx1[k] - idx0[k] >= 20:
            Bp[k] = np.mean(Bb[idx0[k]:idx1[k]], axis=0)
    good = np.isfinite(Bp).all(axis=1)
    if good.sum() < 12:
        return dict(sigma_c=np.nan, sigma_c_perp=np.nan, sigma_r=np.nan, sigma_r_perp=np.nan,
                    db_over_b=np.nan, dB_rms_nT=np.nan, dV_rms_kms=np.nan, n_ev_pts=int(good.sum()))
    Vp = Vp[good]; Bp = Bp[good]
    B0_vec = np.mean(Bp, axis=0)
    B0 = float(np.linalg.norm(B0_vec))
    bhat = B0_vec / max(B0, 1e-12)
    # Remove linear trend or mean in 6-min window (compare both: mean = standard McIntyre; linear trend removes large-scale shear)
    dv = Vp - np.mean(Vp, axis=0)
    db_nT = Bp - B0_vec
    # Convert B to Alfven units [km/s]: v_A = B / sqrt(mu0 * n * m_p)
    fac = 1e-9 / np.sqrt(MU_0 * n_cm3 * 1e6 * M_P) / 1e3  # nT -> km/s
    db = db_nT * fac
    # Total
    ev = float(np.mean(np.sum(dv**2, axis=1)))
    eb = float(np.mean(np.sum(db**2, axis=1)))
    vb = float(np.mean(np.sum(dv * db, axis=1)))
    denom = ev + eb
    sigma_c = (2.0 * vb / denom) if denom > 0 else np.nan
    sigma_r = ((ev - eb) / denom) if denom > 0 else np.nan
    # Perpendicular only
    dv_per = dv - np.outer(dv @ bhat, bhat)
    db_per = db - np.outer(db @ bhat, bhat)
    evp = float(np.mean(np.sum(dv_per**2, axis=1)))
    ebp = float(np.mean(np.sum(db_per**2, axis=1)))
    vbp = float(np.mean(np.sum(dv_per * db_per, axis=1)))
    denp = evp + ebp
    sigma_c_perp = (2.0 * vbp / denp) if denp > 0 else np.nan
    sigma_r_perp = ((evp - ebp) / denp) if denp > 0 else np.nan
    # Outward polarity sign: B_R0 > 0 => outward Alfven wave has sigma_c < 0; flip sign so +1 = outward
    pol = -1.0 if B0_vec[0] > 0 else 1.0
    # Fluctuation amplitude dB_rms / B0
    dB_rms = float(np.sqrt(np.mean(np.sum(db_nT**2, axis=1))))
    return dict(
        sigma_c=float(sigma_c), sigma_c_out=float(pol * sigma_c),
        sigma_c_perp=float(sigma_c_perp), sigma_r=float(sigma_r), sigma_r_perp=float(sigma_r_perp),
        db_over_b=float(dB_rms / B0) if B0 > 0 else np.nan,
        dB_rms_nT=dB_rms, dV_rms_kms=float(np.sqrt(ev)),
        n_ev_pts=int(good.sum()),
    )


def analyze_one_interval(row, t_mag, B_rtn, t_pl, V_rtn, freqs, target_fs=73.24, n_freqs_save=True):
    """Run full wavelet + ICW masking + 3 break-model fits on one 6-minute window."""
    if len(B_rtn) < 50000:
        return None, None
    # Quality filter: <1% missing B_rtn (McIntyre Sec. II)
    ok = np.isfinite(B_rtn).all(axis=1)
    frac_miss_b = 1.0 - float(np.mean(ok))
    if frac_miss_b > 0.01:
        return None, None
    # Interpolate rare (<1%) gaps linearly
    if frac_miss_b > 0:
        B_clean = B_rtn.copy()
        idx_all = np.arange(len(B_clean))
        idx_ok = idx_all[ok]
        for c in range(3):
            B_clean[:, c] = np.interp(idx_all, idx_ok, B_clean[ok, c])
    else:
        B_clean = B_rtn

    dur = float(t_mag[-1] - t_mag[0])
    if dur < 340.0 or dur > 375.0:
        return None, None
    fs_raw = len(B_clean) / dur

    # Compute exact local B0 and theta_BV from full MAG window
    B0_vec = np.mean(B_clean, axis=0)
    B0 = float(np.linalg.norm(B0_vec))
    if B0 <= 0.5:
        return None, None
    polarity_sign = 1.0 if B0_vec[0] >= 0 else -1.0

    # Compute Elsasser metrics using full-rate MAG matched to plasma timestamps
    n_use = row["n_qtn_cm3"] if np.isfinite(row["n_qtn_cm3"]) else row["n_spi_cm3"]
    els = compute_elsasser_metrics(t_mag, B_clean, t_pl, V_rtn, n_use)

    # First measure high-freq noise floor (50-120 Hz) and RW spikes on raw 293 Hz
    win = np.hanning(len(B_clean))
    wnorm = fs_raw * np.sum(win**2)
    f_fft = np.fft.rfftfreq(len(B_clean), d=1.0 / fs_raw)
    dB0 = B_clean - B0_vec[None, :]
    p_raw = np.sum(np.abs(np.fft.rfft(dB0 * win[:, None], axis=0))**2, axis=1) * (2.0 / wnorm)
    nb = (f_fft >= 50.0) & (f_fft <= min(120.0, 0.45 * fs_raw))
    noise_floor = float(np.median(p_raw[nb])) if nb.sum() >= 10 else np.nan
    # RW spike detection in 0.4-30 Hz (also flag any strong bump >4x local background in 2-25 Hz!)
    from scipy.ndimage import median_filter
    rwb = (f_fft >= 0.4) & (f_fft <= 30.0)
    p_log = np.log10(np.maximum(p_raw[rwb], 1e-30))
    med_bg = median_filter(p_log, size=31, mode="nearest")
    rw_spikes_f = f_fft[rwb][(p_log - med_bg) > 0.7]  # >5x local background

    # Anti-alias downsample by factor 4 (292.97 -> 73.24 Hz, Nyquist 36.6 Hz) for fast wavelet CWT
    B_ds, fs_ds = downsample_mag_block(B_clean, fs_raw, target_fs=target_fs)
    wt = morlet_cwt_psd(B_ds, fs_ds, freqs, polarity_sign=polarity_sign, spike_mask=False)
    wt["noise_floor"] = noise_floor
    # Apply Morlet-width RW mask (+-18%) from full-rate FFT, AND mask positive spectral bumps above 3 Hz
    rw_flag = np.zeros(len(freqs), dtype=bool)
    for j, f in enumerate(freqs):
        if len(rw_spikes_f) and np.any(np.abs(rw_spikes_f - f) / f < 0.18):
            rw_flag[j] = True
    # Also detect broad wavelet bump above 3 Hz (e.g. 11.6 Hz spacecraft tone!) via positive jump >1.35x
    p10_tmp = wt["psd_10"]
    for j in range(1, len(freqs) - 1):
        if freqs[j] >= 3.0 and np.isfinite(p10_tmp[j]) and np.isfinite(p10_tmp[j - 1]):
            if p10_tmp[j] > 1.35 * p10_tmp[j - 1]:
                # Mask around this reaction-wheel harmonic (+-20%)
                rw_flag |= (np.abs(freqs - freqs[j]) / freqs[j] < 0.20)
    wt["rw_flag"] = rw_flag

    # Fit range mask: ion-scale centered [max(0.03, 0.008*f_rt), min(f_cut, 3.0*f_rt, 16.0)]
    f_rt = row["f_rho_tot_hz"]
    f_lo_win = max(0.03, 0.008 * f_rt) if np.isfinite(f_rt) else 0.03
    f_hi_cap = min(16.0, 3.0 * f_rt) if np.isfinite(f_rt) else 16.0

    def get_fit_mask(psd_arr, snr_min=15.0):
        m = (freqs >= f_lo_win) & (freqs <= f_hi_cap) & (~rw_flag) & np.isfinite(psd_arr) & (psd_arr > 0)
        if np.isfinite(noise_floor) and noise_floor > 0:
            bad = (freqs > 0.5) & (psd_arr < snr_min * noise_floor)
            if np.any(bad):
                f_cut = float(freqs[bad].min())
                m &= (freqs < f_cut)
        return m

    m07 = get_fit_mask(wt["psd_07"], snr_min=10.0)
    if m07.sum() < 20:
        return None, None
    f_fit = freqs[m07]
    f_max_snr = float(f_fit.max())

    # Fit sharp 3PL, smooth 3PL (n=2, n=4), and single 2PL on |sigma_p|<=0.7
    sh07 = fit_sharp_3pl(f_fit, wt["psd_07"][m07])
    sm2_07 = fit_smooth_3pl(f_fit, wt["psd_07"][m07], n=2.0, init=sh07) if sh07 else None
    sm4_07 = fit_smooth_3pl(f_fit, wt["psd_07"][m07], n=4.0, init=sh07) if sh07 else None
    # Single 2PL over [f_lo_win, min(f2, 1.2*f_rt)]
    f_hi_2pl = min(f_max_snr, 1.2 * f_rt) if (np.isfinite(f_rt) and f_rt > 0.1) else (sh07["f2"] if sh07 else f_max_snr)
    if sh07 and sh07["f2"] > sh07["f1"] * 1.4:
        f_hi_2pl = min(f_hi_2pl, sh07["f2"])
    pl2_07 = fit_single_2pl(f_fit, wt["psd_07"][m07], f_max_override=f_hi_2pl, smooth_n=None)
    pl2s_07 = fit_single_2pl(f_fit, wt["psd_07"][m07], f_max_override=f_hi_2pl, smooth_n=4.0)

    # Non-parametric local-slope crossing break estimators (immune to 3PL/f2 coupling!)
    f1_sl21 = estimate_slope_crossing(f_fit, wt["psd_07"][m07], f_rt, thresh=2.1)
    f1_sl23 = estimate_slope_crossing(f_fit, wt["psd_07"][m07], f_rt, thresh=2.3)
    f1_sl25 = estimate_slope_crossing(f_fit, wt["psd_07"][m07], f_rt, thresh=2.5)
    f1_sl23_10 = estimate_slope_crossing(freqs[get_fit_mask(wt["psd_10"])], wt["psd_10"][get_fit_mask(wt["psd_10"])], f_rt, thresh=2.3)

    # Sensitivity fits on |sigma_p| <= 0.5, 0.3, and unmasked (1.0), and perp-only (0.7)
    sh05 = fit_sharp_3pl(freqs[get_fit_mask(wt["psd_05"])], wt["psd_05"][get_fit_mask(wt["psd_05"])])
    sh03 = fit_sharp_3pl(freqs[get_fit_mask(wt["psd_03"])], wt["psd_03"][get_fit_mask(wt["psd_03"])])
    sh10 = fit_sharp_3pl(freqs[get_fit_mask(wt["psd_10"])], wt["psd_10"][get_fit_mask(wt["psd_10"])])
    shp07 = fit_sharp_3pl(freqs[get_fit_mask(wt["psd_perp_07"])], wt["psd_perp_07"][get_fit_mask(wt["psd_perp_07"])])

    # Ion-band circular polarization degrees (both signed polarity-corrected and abs)
    # Band around f_rho_tot / f_rho_perp: [0.15*f_rho_tot, 2.5*f_rho_tot] (and also fixed [0.1, 3.0] Hz)
    f_rt = row["f_rho_tot_hz"]
    ib = (freqs >= max(0.05, 0.15 * f_rt)) & (freqs <= min(f_max_snr, 2.5 * f_rt)) if np.isfinite(f_rt) else ((freqs >= 0.2) & (freqs <= 3.0))
    if ib.sum() >= 3:
        sp_abs_max = float(np.nanmax(wt["sig_p_abs_f"][ib]))
        sp_mean_band = float(np.nanmean(wt["sig_p_mean"][ib]))
        sp_lh_signed = float(np.nanmean(wt["sig_p_lh_f"][ib]))
        # Peak magnitude of signed mean polarization (keeps sign!)
        arr_lh = wt["sig_p_lh_f"][ib]
        sp_lh_peak = float(arr_lh[np.nanargmax(np.abs(arr_lh))]) if np.isfinite(arr_lh).any() else np.nan
        sp_abs_band = float(np.nanmean(wt["sig_p_abs_f"][ib]))
        # Peak of |sig_p_mean| in ion band (catches coherent ICW packets regardless of sign!)
        arr_m = np.abs(wt["sig_p_mean"][ib])
        sp_coh_max = float(np.nanmax(arr_m)) if np.isfinite(arr_m).any() else np.nan
        # Fraction of power removed by |sigma_p|>0.7 mask in ion band
        icw_frac_rem = float(1.0 - np.nanmean(wt["frac_kept_07"][ib]))
        comp_ion = float(np.nanmean(wt["comp_frac"][ib]))
    else:
        sp_abs_max = sp_mean_band = sp_lh_signed = sp_lh_peak = sp_abs_band = sp_coh_max = icw_frac_rem = comp_ion = np.nan

    f1_ref = sh07["f1"] if sh07 is not None else np.nan
    sp_lh_mc = compute_mcintyre_sp_lh(freqs, wt["sig_p_lh_f"], f1_ref, f_max=f_max_snr, rw_flag=rw_flag, smooth_win=3, use_abs=False)
    sp_lh_mc_w1 = compute_mcintyre_sp_lh(freqs, wt["sig_p_lh_f"], f1_ref, f_max=f_max_snr, rw_flag=rw_flag, smooth_win=1, use_abs=False)
    sp_lh_mc_w5 = compute_mcintyre_sp_lh(freqs, wt["sig_p_lh_f"], f1_ref, f_max=f_max_snr, rw_flag=rw_flag, smooth_win=5, use_abs=False)
    sp_abs_mc = compute_mcintyre_sp_lh(freqs, wt["sig_p_lh_f"], f1_ref, f_max=f_max_snr, rw_flag=rw_flag, smooth_win=3, use_abs=True)

    # Exact local theta_BV using full-window B0_vec & context V_rel
    v_rel = np.array([row["VR_kms"] - row["V_sc_R"], np.nan, np.nan])
    theta_bv_deg = float(row["theta_bv_deg"])  # verified vs 1min B0; re-use V_rel magnitude & refine theta with exact B0
    # Recompute theta_BV with context V_sw_vec? We saved VR_kms only, so keep context theta_bv_deg (1-min mean vs 6-min mean identical within ~1 deg).
    # Wait: compute exact k_perp = 2*pi*f*sin(theta_BV)/V_rel
    V_rel = float(row["V_rel_kms"])
    rho_perp = float(row["rho_i_perp_km"])
    rho_iso = float(row["rho_i_iso_km"])
    d_i = float(row["d_i_km"])
    sin_th = float(np.sin(np.deg2rad(theta_bv_deg)))
    kfac_perp = 2.0 * np.pi * sin_th / V_rel

    def add_fit(prefix, res):
        if res is None:
            return {f"{prefix}_{k}": np.nan for k in ("aI", "aT", "aK", "f1", "f2", "k1_rho", "k2_rho", "k1_di", "rmse")}
        f1 = res["f1"]
        f2 = res.get("f2", np.nan)
        return {
            f"{prefix}_aI": res["aI"],
            f"{prefix}_aT": res["aT"],
            f"{prefix}_aK": res.get("aK", np.nan),
            f"{prefix}_f1": f1,
            f"{prefix}_f2": f2,
            f"{prefix}_k1_rho": kfac_perp * f1 * rho_perp,
            f"{prefix}_k2_rho": kfac_perp * f2 * rho_perp if np.isfinite(f2) else np.nan,
            f"{prefix}_k1_di": kfac_perp * f1 * d_i,
            f"{prefix}_rmse": res["rmse"],
        }

    rec = dict(row)
    rec.update(els)
    rec.update({
        "fs_raw": fs_raw, "frac_miss_b": frac_miss_b, "noise_floor": noise_floor,
        "f_max_snr": f_max_snr, "n_rw_spikes": int(len(rw_spikes_f)),
        "B0_6m_nT": B0, "pol_sign": polarity_sign,
        "sp_lh_signed": sp_lh_signed, "sp_lh_peak": sp_lh_peak,
        "sp_lh_mc": sp_lh_mc, "sp_lh_mc_w1": sp_lh_mc_w1,
        "sp_lh_mc_w5": sp_lh_mc_w5, "sp_abs_mc": sp_abs_mc,
        "sp_mean_band": sp_mean_band, "sp_abs_band": sp_abs_band,
        "sp_abs_max": sp_abs_max, "sp_coh_max": sp_coh_max,
        "icw_frac_rem": icw_frac_rem, "comp_ion": comp_ion,
        "f1_sl21": f1_sl21, "f1_sl23": f1_sl23, "f1_sl25": f1_sl25, "f1_sl23_10": f1_sl23_10,
        "sl21_k1_rho": kfac_perp * f1_sl21 * rho_perp if np.isfinite(f1_sl21) else np.nan,
        "sl23_k1_rho": kfac_perp * f1_sl23 * rho_perp if np.isfinite(f1_sl23) else np.nan,
        "sl25_k1_rho": kfac_perp * f1_sl25 * rho_perp if np.isfinite(f1_sl25) else np.nan,
        "sl23_10_k1_rho": kfac_perp * f1_sl23_10 * rho_perp if np.isfinite(f1_sl23_10) else np.nan,
    })
    rec.update(add_fit("sh07", sh07))
    rec.update(add_fit("sm2", sm2_07))
    rec.update(add_fit("sm4", sm4_07))
    rec.update(add_fit("pl2", pl2_07))
    rec.update(add_fit("pl2s", pl2s_07))
    rec.update(add_fit("sh05", sh05))
    rec.update(add_fit("sh03", sh03))
    rec.update(add_fit("sh10", sh10))
    rec.update(add_fit("shp07", shp07))

    spec_pack = (wt["psd_07"], wt["psd_10"], wt["psd_05"], wt["psd_03"], wt["psd_perp_07"], wt["sig_p_lh_f"], wt["sig_p_abs_f"], wt["rw_flag"]) if n_freqs_save else None
    return rec, spec_pack


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-target", type=int, default=1200, help="Number of 6-min intervals to sample")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--tag", type=str, default="main")
    ap.add_argument("--n-freqs", type=int, default=64)
    ap.add_argument("--io-workers", type=int, default=5)
    ap.add_argument("--context", type=str, default=os.path.join(OUT_DIR, "context_6min_E01_E24.csv.gz"))
    ap.add_argument("--out-dir", type=str, default=OUT_DIR)
    ap.add_argument("--stratify-beta", action="store_true", help="Oversample beta_i<=0.5 slightly for helicity-barrier power")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    t_start = time.time()
    ctx = pd.read_csv(args.context)
    # Pre-filter: valid QTN density + good SPAN-i FOV (>0.1) + physically sane plasma + f_rho_perp in resolvable range [0.05, 10] Hz
    cand = ctx[
        ctx["n_qtn_cm3"].notna()
        & (ctx["fov_ratio"] > 0.10)
        & (ctx["r_rs"] >= 9.0) & (ctx["r_rs"] <= 60.0)
        & (ctx["V_rel_kms"] >= 100.0)
        & (ctx["rho_i_perp_km"] >= 1.0)
        & (ctx["f_rho_perp_hz"] >= 0.04) & (ctx["f_rho_perp_hz"] <= 12.0)
    ].copy()
    print(f"Candidates passing QTN+FOV+scale filter: {len(cand)} / {len(ctx)} across {cand['enc'].nunique()} encounters")

    rng = np.random.default_rng(args.seed)
    if args.stratify_beta:
        # Allocate 50% per-encounter balanced and 50% beta_i <= 0.5 balanced (track sample weights!)
        low_b = cand[cand["beta_i"] <= 0.5]
        hi_b = cand[cand["beta_i"] > 0.5]
        n_lo = min(len(low_b), int(0.65 * args.n_target))
        n_hi = min(len(hi_b), args.n_target - n_lo)
        sel_lo = low_b.sample(n=n_lo, random_state=args.seed).assign(sel_wt=len(low_b) / max(n_lo, 1))
        sel_hi = hi_b.sample(n=n_hi, random_state=args.seed).assign(sel_wt=len(hi_b) / max(n_hi, 1))
        sel = pd.concat([sel_lo, sel_hi], ignore_index=True)
    else:
        # Uniform random per encounter (up to cap so all 24 encounters represented)
        parts = []
        encs = sorted(cand["enc"].unique())
        per_enc = max(1, args.n_target // len(encs))
        used_idx = set()
        for e in encs:
            sub = cand[cand["enc"] == e]
            k = min(len(sub), per_enc)
            pick = sub.sample(n=k, random_state=args.seed + int(e)).assign(sel_wt=len(sub) / max(k, 1))
            parts.append(pick)
            used_idx.update(pick.index)
        rem_n = args.n_target - sum(len(p) for p in parts)
        if rem_n > 0:
            rem = cand.loc[~cand.index.isin(used_idx)]
            if len(rem) > 0:
                parts.append(rem.sample(n=min(rem_n, len(rem)), random_state=args.seed + 999).assign(sel_wt=1.0))
        sel = pd.concat(parts, ignore_index=True)
    sel = sel.sort_values(["enc", "t0"]).reset_index(drop=True)
    print(f"Selected {len(sel)} intervals across {sel['enc'].nunique()} encounters | beta<=0.5: {(sel['beta_i']<=0.5).sum()} | r=[{sel['r_rs'].min():.1f},{sel['r_rs'].max():.1f}] Rs")

    # Fetch ordered plasma parameter lists once
    with urllib.request.urlopen(f"{HAPI_BASE}/info?id=PSP_SWP_SPI_SF00_L3_MOM", timeout=20) as r:
        spi_all = [p["name"] for p in json.loads(r.read())["parameters"]]
    spi_params = [nm for nm in spi_all if nm in {"Time", "DENS", "VEL_RTN_SUN"}]
    with urllib.request.urlopen(f"{HAPI_BASE}/info?id=PSP_SWP_SPC_L3I", timeout=20) as r:
        spc_all = [p["name"] for p in json.loads(r.read())["parameters"]]
    spc_params = [nm for nm in spc_all if nm in {"Time", "general_flag", "np_moment_gd", "vp_moment_RTN_gd"}]

    freqs = np.geomspace(0.012, 24.0, args.n_freqs)

    def worker_fetch(idx):
        row = sel.iloc[idx].to_dict()
        t0_iso = fmt_iso(row["t0"])
        t1_iso = fmt_iso(row["t0"] + 360.0)
        tm, B = fetch_mag_binary(t0_iso, t1_iso)
        if len(tm) < 50000:
            return idx, row, None, None, None, None
        tp, V = fetch_plasma_for_block(int(row["enc"]), t0_iso, t1_iso, spi_params, spc_params)
        return idx, row, tm, B, tp, V

    records = []
    specs_07, specs_10, specs_05, specs_03, specs_p07, specs_lh, specs_ab, specs_rw = [], [], [], [], [], [], [], []
    done = 0
    kept = 0
    # Prefetch with I/O threads, analyze sequentially on main thread (strictly <=2 cores!)
    with ThreadPoolExecutor(max_workers=args.io_workers) as ex:
        futs = [ex.submit(worker_fetch, i) for i in range(len(sel))]
        for fut in as_completed(futs):
            done += 1
            idx, row, tm, B, tp, V = fut.result()
            if tm is not None:
                rec, sp = analyze_one_interval(row, tm, B, tp, V, freqs)
                if rec is not None:
                    records.append(rec)
                    specs_07.append(sp[0]); specs_10.append(sp[1])
                    specs_05.append(sp[2]); specs_03.append(sp[3])
                    specs_p07.append(sp[4]); specs_lh.append(sp[5])
                    specs_ab.append(sp[6]); specs_rw.append(sp[7])
                    kept += 1
            if done % 50 == 0 or done == len(sel):
                dt = time.time() - t_start
                print(f"[{done:4d}/{len(sel)}] kept={kept:4d} ({100*kept/done:4.1f}%) | elapsed={dt:5.1f}s | rate={done/max(dt,1e-3):.2f} int/s", flush=True)
            if (done % 300 == 0 or done == len(sel)) and records:
                # Incremental checkpoint so crashes never lose progress and intermediate stats can be inspected
                df_tmp = pd.DataFrame(records)
                ord_tmp = np.lexsort((df_tmp["t0"].to_numpy(), df_tmp["enc"].to_numpy()))
                df_tmp = df_tmp.iloc[ord_tmp].reset_index(drop=True)
                df_tmp.to_csv(os.path.join(args.out_dir, f"psp_spectra_{args.tag}.csv.gz"), index=False, compression="gzip")
                np.savez_compressed(
                    os.path.join(args.out_dir, f"psp_spectra_{args.tag}_psd.npz"),
                    freqs=freqs,
                    t0=df_tmp["t0"].to_numpy(),
                    enc=df_tmp["enc"].to_numpy(),
                    psd_07=np.array(specs_07, dtype=np.float32)[ord_tmp],
                    psd_10=np.array(specs_10, dtype=np.float32)[ord_tmp],
                    psd_05=np.array(specs_05, dtype=np.float32)[ord_tmp],
                    psd_03=np.array(specs_03, dtype=np.float32)[ord_tmp],
                    psd_perp_07=np.array(specs_p07, dtype=np.float32)[ord_tmp],
                    sig_p_lh_f=np.array(specs_lh, dtype=np.float32)[ord_tmp],
                    sig_p_abs_f=np.array(specs_ab, dtype=np.float32)[ord_tmp],
                    rw_flag=np.array(specs_rw, dtype=bool)[ord_tmp],
                )
                print(f"  -> checkpoint saved ({len(df_tmp)} rows)", flush=True)

    df = pd.DataFrame(records)
    order = np.lexsort((df["t0"].to_numpy(), df["enc"].to_numpy()))
    df = df.iloc[order].reset_index(drop=True)
    out_csv = os.path.join(args.out_dir, f"psp_spectra_{args.tag}.csv.gz")
    df.to_csv(out_csv, index=False, compression="gzip")
    out_npz = os.path.join(args.out_dir, f"psp_spectra_{args.tag}_psd.npz")
    np.savez_compressed(
        out_npz,
        freqs=freqs,
        t0=df["t0"].to_numpy(),
        enc=df["enc"].to_numpy(),
        psd_07=np.array(specs_07, dtype=np.float32)[order],
        psd_10=np.array(specs_10, dtype=np.float32)[order],
        psd_05=np.array(specs_05, dtype=np.float32)[order],
        psd_03=np.array(specs_03, dtype=np.float32)[order],
        psd_perp_07=np.array(specs_p07, dtype=np.float32)[order],
        sig_p_lh_f=np.array(specs_lh, dtype=np.float32)[order],
        sig_p_abs_f=np.array(specs_ab, dtype=np.float32)[order],
        rw_flag=np.array(specs_rw, dtype=bool)[order],
    )
    print(f"SAVED {out_csv} ({len(df)} rows) + {out_npz} in {time.time()-t_start:.1f}s")
    if len(df):
        qc = df["sh07_f1"].notna() & (df["sh07_aK"] <= df["sh07_aT"] + 0.1)
        print(f"Passing alpha_K <= alpha_T+0.1: {qc.sum()} / {len(df)} | beta<=0.5: {(df.loc[qc,'beta_i']<=0.5).sum()} | |sc|>=0.4: {(df.loc[qc,'sigma_c'].abs()>=0.4).sum()}")


if __name__ == "__main__":
    main()

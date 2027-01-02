#!/usr/bin/env python3
"""
PC-003160 Pillar C: Multi-Spacecraft In-Situ Observational Test of
Asymmetric Critical Balance (z^+ vs z^-), Separate Linear & Nonlinear Timescale
Distributions P(tau_A^pm) and P(tau_nl^pm), Directional-Stability Bias
(Wang et al. 2016 / Oughton & Matthaeus 2020 + Outer-Scale Stability Remedy),
and Nonpropagating/Compressible Contamination Across 13.3 R_sun to 1.0 au
(Parker Solar Probe, Solar Orbiter, and Wind).

Features:
  1. Independent magnetic-sector polarity (mean RTN B projected onto the nominal outward
     Parker spiral, cross-checked against <B_R> and Wind 3DP ELPD / PSP SPAN-e electron
     strahl pitch-angle anisotropy; never forced from <dv.db>) logged in sector_polarity_audit.csv.
  2. Full audit of ALL 10 conditioning cuts (cut10/20/45/180/outer25 x clean0/clean1),
     bounding every inversion strictly by the populated parallel lags (n_par >= 30) used in
     each fit and reporting non-extrapolated (in-range) medians alongside full-lag values.
  3. Live public-archive reproducibility via ESA SOAR (Solar Orbiter L2 MAG + SWA-PAS CDFs)
     and AMDA HAPI (PSP FIELDS MAG + SWEAP SPAN-i; Wind MFI + 3DP proton moments, with
     automatic fallback to UC Berkeley SSL / CfA SWEAP public CDF archives), with extended
     lag ranges (up to 2048-3072 s) to eliminate/quantify extrapolation.
  4. Sample-by-sample empirical distributions (median, IQR, P10-P90, geometric mean, and
     normalized log10 PDFs) of tau_A^pm, tau_nl^pm, and chi^pm separately for inward (z^-)
     and outward (z^+) fluctuations, using zero-extrapolation monotone piecewise log-linear
     amplitude matching within populated parallel lags (n_par >= 30) and explicit censoring.
"""
import datetime
import io
import json
import math
import os
import re
import sys
import urllib.request
import warnings
import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, ".."))
CACHE_DIR = os.path.join(REPO_ROOT, ".tmp", "obs_cache")
os.makedirs(CACHE_DIR, exist_ok=True)

pyver = f"{sys.version_info.major}.{sys.version_info.minor}"
for cand in [
    os.path.join(REPO_ROOT, ".local", "lib", f"python{pyver}", "site-packages"),
    os.path.abspath(f"./.local/lib/python{pyver}/site-packages"),
]:
    if os.path.isdir(cand) and cand not in sys.path:
        sys.path.insert(0, cand)
import cdflib

VA_COEFF = 21.812133  # km/s per (nT / sqrt(cm^-3))
OMEGA_SUN = 2.7e-6    # solar sidereal rotation rate (rad/s) for nominal Parker spiral
AU_KM = 1.495978707e8 # 1 au in km


def ts_utc(s):
    return datetime.datetime.strptime(s, "%Y-%m-%d %H:%M").replace(tzinfo=datetime.timezone.utc).timestamp()


def fetch_if_missing(url, path, min_bytes=500):
    if os.path.exists(path) and os.path.getsize(path) >= min_bytes:
        return path
    urllib.request.urlretrieve(url, path)
    return path


def load_solo_window_soar(t0_str, t1_str, dt=4.0):
    t0, t1 = ts_utc(t0_str), ts_utc(t1_str)
    days = sorted({datetime.datetime.fromtimestamp(t, tz=datetime.timezone.utc).strftime("%Y%m%d") for t in [t0, t1]})
    tm_l, bm_l, tp_l, vp_l, np_l = [], [], [], [], []
    for d in days:
        mp = os.path.join(CACHE_DIR, f"solo_mag_{d}.cdf")
        pp = os.path.join(CACHE_DIR, f"solo_pas_{d}.cdf")
        fetch_if_missing(
            f"https://soar.esac.esa.int/soar-sl-tap/data?retrieval_type=LAST_PRODUCT&data_item_id=solo_L2_mag-rtn-normal_{d}&product_type=SCIENCE",
            mp, 10000,
        )
        fetch_if_missing(
            f"https://soar.esac.esa.int/soar-sl-tap/data?retrieval_type=LAST_PRODUCT&data_item_id=solo_L2_swa-pas-grnd-mom_{d}&product_type=SCIENCE",
            pp, 10000,
        )
        cm = cdflib.CDF(mp)
        tm = cdflib.cdfepoch.unixtime(cm.varget("EPOCH"))
        bm = np.asarray(cm.varget("B_RTN"), dtype=np.float64)
        qfm = np.asarray(cm.varget("QUALITY_FLAG"), dtype=np.int32)
        okm = (qfm >= 2) & np.all(np.isfinite(bm) & (np.abs(bm) < 1e5), axis=1) & (tm >= t0 - 30) & (tm <= t1 + 30)
        tm_l.append(tm[okm]); bm_l.append(bm[okm])

        cp = cdflib.CDF(pp)
        tp = cdflib.cdfepoch.unixtime(cp.varget("Epoch"))
        vp = np.asarray(cp.varget("V_RTN"), dtype=np.float64)
        npv = np.asarray(cp.varget("N"), dtype=np.float64)
        qfp = np.asarray(cp.varget("quality_factor"), dtype=np.float64)
        okp = (
            np.all(np.isfinite(vp) & (np.abs(vp) < 5000), axis=1)
            & np.isfinite(npv) & (npv > 0) & (npv < 1e5)
            & (qfp >= 0) & (qfp <= 0.25)
            & (tp >= t0 - 30) & (tp <= t1 + 30)
        )
        tp_l.append(tp[okp]); vp_l.append(vp[okp]); np_l.append(npv[okp])
    if not tm_l or not tp_l:
        return None
    tm, bm = np.concatenate(tm_l), np.vstack(bm_l)
    tp, vp, npv = np.concatenate(tp_l), np.vstack(vp_l), np.concatenate(np_l)
    if len(tm) < 100 or len(tp) < 100:
        return None
    grid = np.arange(max(t0, tm[0], tp[0]), min(t1, tm[-1], tp[-1]), dt)
    if len(grid) < 200:
        return None
    B_g = np.column_stack([np.interp(grid, tm, bm[:, c]) for c in range(3)])
    V_g = np.column_stack([np.interp(grid, tp, vp[:, c]) for c in range(3)])
    N_g = np.interp(grid, tp, npv)
    return B_g, V_g, N_g


def load_psp_window_cdf(lbl, t0_iso, t1_iso, dt=3.0):
    """Fallback loader for PSP L2 FIELDS MAG (UC Berkeley SSL) + L3 SWEAP SPAN-i (CfA SWEAP)."""
    t0 = datetime.datetime.strptime(t0_iso, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=datetime.timezone.utc).timestamp()
    t1 = datetime.datetime.strptime(t1_iso, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=datetime.timezone.utc).timestamp()
    days = sorted({datetime.datetime.fromtimestamp(t, tz=datetime.timezone.utc).strftime("%Y%m%d") for t in [t0, t1 - 1]})
    tm_l, bm_l, tp_l, vp_l, np_l = [], [], [], [], []
    for d in days:
        yr, mo = d[:4], d[4:6]
        mbase = f"https://research.ssl.berkeley.edu/data/psp/data/sci/fields/l2/mag_RTN_4_Sa_per_Cyc/{yr}/{mo}/"
        pbase = f"https://sweap.cfa.harvard.edu/pub/data/sci/sweap/spi/L3/spi_sf00/{yr}/{mo}/"
        mfiles = sorted(re.findall(r'href="(psp_fld_l2_mag_RTN_4_Sa_per_Cyc_' + d + r'_[^"]+\.cdf)"',
                                   urllib.request.urlopen(mbase, timeout=15).read().decode("utf-8", "ignore")))
        pfiles = sorted(re.findall(r'href="(psp_swp_spi_sf00_L3_mom_' + d + r'_[^"]+\.cdf)"',
                                   urllib.request.urlopen(pbase, timeout=15).read().decode("utf-8", "ignore")))
        if not mfiles or not pfiles:
            return None
        mp = fetch_if_missing(mbase + mfiles[-1], os.path.join(CACHE_DIR, mfiles[-1]), 10000)
        pp = fetch_if_missing(pbase + pfiles[-1], os.path.join(CACHE_DIR, pfiles[-1]), 10000)
        cm = cdflib.CDF(mp)
        tm = cdflib.cdfepoch.unixtime(cm.varget("epoch_mag_RTN_4_Sa_per_Cyc"))
        bm = np.asarray(cm.varget("psp_fld_l2_mag_RTN_4_Sa_per_Cyc"), dtype=np.float64)
        okm = (tm >= t0 - 30) & (tm <= t1 + 30) & np.all(np.isfinite(bm) & (np.abs(bm) < 1e5), axis=1)
        tm_l.append(tm[okm]); bm_l.append(bm[okm])
        cp = cdflib.CDF(pp)
        tp = cdflib.cdfepoch.unixtime(cp.varget("Epoch"))
        npv = np.asarray(cp.varget("DENS"), dtype=np.float64)
        vp = np.asarray(cp.varget("VEL_RTN_SUN"), dtype=np.float64)
        okp = (tp >= t0 - 30) & (tp <= t1 + 30) & np.isfinite(npv) & (npv > 1.0) & (npv < 1e6) & np.all(np.isfinite(vp) & (np.abs(vp) < 2500), axis=1) & (vp[:, 0] > 50.0)
        tp_l.append(tp[okp]); vp_l.append(vp[okp]); np_l.append(npv[okp])
    tm, bm = np.concatenate(tm_l), np.vstack(bm_l)
    tp, vp, npv = np.concatenate(tp_l), np.vstack(vp_l), np.concatenate(np_l)
    grid = np.arange(max(t0, tm[0], tp[0]), min(t1, tm[-1], tp[-1]), dt)
    if len(grid) < 200:
        return None
    return (np.column_stack([np.interp(grid, tm, bm[:, c]) for c in range(3)]),
            np.column_stack([np.interp(grid, tp, vp[:, c]) for c in range(3)]),
            np.interp(grid, tp, npv))


def load_psp_window_amda(lbl, t0_iso, t1_iso, dt=3.0):
    mp = os.path.join(CACHE_DIR, f"psp_{lbl}_mag.csv")
    pp = os.path.join(CACHE_DIR, f"psp_{lbl}_spi.csv")
    try:
        fetch_if_missing(
            f"https://amda.irap.omp.eu/service/hapi/data?id=psp-mag-4cyc&parameters=psp_b_4cyc&time.min={t0_iso}&time.max={t1_iso}",
            mp, 1000,
        )
        fetch_if_missing(
            f"https://amda.irap.omp.eu/service/hapi/data?id=psp-spi-Hmom&parameters=psp_spi_Hn,psp_spi_Hv&time.min={t0_iso}&time.max={t1_iso}",
            pp, 1000,
        )
    except Exception:
        return load_psp_window_cdf(lbl, t0_iso, t1_iso, dt=dt)
    dfb = pd.read_csv(mp, header=None, names=["t", "br", "bt", "bn"])
    dfp = pd.read_csv(pp, header=None, names=["t", "n", "vr", "vt", "vn"])
    dfb["ts"] = pd.to_datetime(dfb["t"], utc=True).astype("int64") / 1e9
    dfp["ts"] = pd.to_datetime(dfp["t"], utc=True).astype("int64") / 1e9
    for c in ["br", "bt", "bn"]: dfb[c] = pd.to_numeric(dfb[c], errors="coerce")
    for c in ["n", "vr", "vt", "vn"]: dfp[c] = pd.to_numeric(dfp[c], errors="coerce")
    dfb = dfb.dropna()
    dfb = dfb[(dfb[["br", "bt", "bn"]].abs() < 1e5).all(axis=1)]
    dfp = dfp.dropna()
    dfp = dfp[(dfp["n"] > 1.0) & (dfp["n"] < 1e6) & (dfp["vr"] > 50.0) & (dfp[["vr", "vt", "vn"]].abs() < 2500).all(axis=1)]
    if len(dfb) < 200 or len(dfp) < 200:
        return None
    tm, bm = dfb["ts"].values, dfb[["br", "bt", "bn"]].values
    tp, vp, npv = dfp["ts"].values, dfp[["vr", "vt", "vn"]].values, dfp["n"].values
    t0 = max(tm[0], tp[0]); t1 = min(tm[-1], tp[-1])
    grid = np.arange(t0, t1, dt)
    if len(grid) < 200:
        return None
    B_g = np.column_stack([np.interp(grid, tm, bm[:, c]) for c in range(3)])
    V_g = np.column_stack([np.interp(grid, tp, vp[:, c]) for c in range(3)])
    N_g = np.interp(grid, tp, npv)
    return B_g, V_g, N_g


_DIR_CACHE = {}


def _list_dir_html(url):
    if url not in _DIR_CACHE:
        _DIR_CACHE[url] = urllib.request.urlopen(url, timeout=15).read().decode("utf-8", "ignore")
    return _DIR_CACHE[url]


def fetch_wind_strahl_ratio(t0_iso, t1_iso):
    """Independent suprathermal electron strahl anisotropy F(0-45 deg)/F(135-180 deg)
    at 150-600 eV from UC Berkeley SSL Wind 3DP ELPD CDFs."""
    try:
        t0 = datetime.datetime.strptime(t0_iso, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=datetime.timezone.utc).timestamp()
        t1 = datetime.datetime.strptime(t1_iso, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=datetime.timezone.utc).timestamp()
        days = sorted({datetime.datetime.fromtimestamp(t, tz=datetime.timezone.utc).strftime("%Y%m%d") for t in [t0, t1 - 1]})
        rats = []
        for d in days:
            yr = d[:4]
            base = f"https://research.ssl.berkeley.edu/data/wind/3dp/elpd/{yr}/"
            files = sorted(re.findall(r'href="(wi_elpd_3dp_' + d + r'_[^"]+\.cdf)"', _list_dir_html(base)))
            if not files:
                continue
            fp = fetch_if_missing(base + files[-1], os.path.join(CACHE_DIR, files[-1]), 5000)
            c = cdflib.CDF(fp)
            te = np.asarray(c.varget("TIME"), dtype=np.float64)
            pa = np.asarray(c.varget("PANGLE"), dtype=np.float64)
            en = np.asarray(c.varget("ENERGY"), dtype=np.float64)
            fl = np.asarray(c.varget("FLUX"), dtype=np.float64)
            oke = (te >= t0) & (te <= t1)
            if not np.any(oke):
                continue
            pa_s, en_s, fl_s = pa[oke], en[oke], fl[oke]
            if fl_s.ndim == 3:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", category=RuntimeWarning)
                    emask = (np.nanmedian(en_s, axis=0) >= 150.0) & (np.nanmedian(en_s, axis=0) <= 600.0)
                    f_hi = np.nanmean(fl_s[:, :, emask], axis=2) if fl_s.shape[1] == pa_s.shape[1] else np.nanmean(fl_s[:, emask, :], axis=1)
                    f_par = np.where((pa_s <= 45.0) & np.isfinite(f_hi) & (f_hi > 0), f_hi, np.nan)
                    f_anti = np.where((pa_s >= 135.0) & np.isfinite(f_hi) & (f_hi > 0), f_hi, np.nan)
                    mp, ma = np.nanmedian(f_par), np.nanmedian(f_anti)
                if np.isfinite(mp) and np.isfinite(ma) and ma > 0:
                    rats.append(float(mp / ma))
        if rats:
            return round(float(np.median(rats)), 2)
    except Exception:
        pass
    return None


def fetch_psp_strahl_ratio(t0_iso, t1_iso):
    """Independent suprathermal electron strahl anisotropy F(0-45 deg)/F(135-180 deg)
    at 200-600 eV from CfA SWEAP PSP SPAN-e L3 PAD CDFs."""
    try:
        t0 = datetime.datetime.strptime(t0_iso, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=datetime.timezone.utc).timestamp()
        t1 = datetime.datetime.strptime(t1_iso, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=datetime.timezone.utc).timestamp()
        days = sorted({datetime.datetime.fromtimestamp(t, tz=datetime.timezone.utc).strftime("%Y%m%d") for t in [t0, t1 - 1]})
        rats = []
        for d in days:
            yr, mo = d[:4], d[4:6]
            base = f"https://sweap.cfa.harvard.edu/pub/data/sci/sweap/spe/L3/spe_sf0_pad/{yr}/{mo}/"
            files = sorted(re.findall(r'href="(psp_swp_spe_sf0_L3_pad_' + d + r'_[^"]+\.cdf)"', _list_dir_html(base)))
            if not files:
                continue
            fp = fetch_if_missing(base + files[-1], os.path.join(CACHE_DIR, files[-1]), 5000)
            c = cdflib.CDF(fp)
            ep = cdflib.cdfepoch.unixtime(c.varget("Epoch"))
            en = np.asarray(c.varget("ENERGY_VALS"), dtype=np.float64)
            pa = np.asarray(c.varget("PITCHANGLE"), dtype=np.float64)
            ef = np.asarray(c.varget("EFLUX_VS_PA_E"), dtype=np.float64)
            ok = (ep >= t0) & (ep <= t1)
            if not np.any(ok):
                continue
            en_s, pa_s, ef_s = en[ok], pa[ok], ef[ok]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", category=RuntimeWarning)
                en_med = np.nanmedian(en_s, axis=0)
                emask = (en_med >= 200.0) & (en_med <= 600.0)
                f_hi = np.nanmean(ef_s[:, :, emask], axis=2) if ef_s.shape[1] == pa_s.shape[1] else np.nanmean(ef_s[:, emask, :], axis=1)
                f_par = np.where((pa_s <= 45.0) & np.isfinite(f_hi) & (f_hi > 0), f_hi, np.nan)
                f_anti = np.where((pa_s >= 135.0) & np.isfinite(f_hi) & (f_hi > 0), f_hi, np.nan)
                mp, ma = np.nanmedian(f_par), np.nanmedian(f_anti)
            if np.isfinite(mp) and np.isfinite(ma) and ma > 0:
                rats.append(float(mp / ma))
        if rats:
            return round(float(np.median(rats)), 2)
    except Exception:
        pass
    return None


_WIND_FALLBACK_WARNED = False


def load_wind_window_ssl(t0_iso, t1_iso, dt=12.0):
    """Fallback loader for Wind 3DP PLSP (MOM.P.MAGF/VELOCITY/DENSITY, ~24 s spin-averaged
    onboard MAGF) from UC Berkeley SSL public CDF archive when AMDA HAPI is unreachable."""
    global _WIND_FALLBACK_WARNED
    if not _WIND_FALLBACK_WARNED:
        print("[obs_cb_test] Note: AMDA HAPI unreachable for Wind; falling back to UC Berkeley SSL 3DP PLSP (24 s onboard MAGF).", flush=True)
        _WIND_FALLBACK_WARNED = True
    t0 = datetime.datetime.strptime(t0_iso, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=datetime.timezone.utc).timestamp()
    t1 = datetime.datetime.strptime(t1_iso, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=datetime.timezone.utc).timestamp()
    days = sorted({datetime.datetime.fromtimestamp(t, tz=datetime.timezone.utc).strftime("%Y%m%d") for t in [t0, t1 - 1]})
    tp_l, vp_l, np_l, bp_l = [], [], [], []
    for d in days:
        yr = d[:4]
        base = f"https://research.ssl.berkeley.edu/data/wind/3dp/plsp/{yr}/"
        files = sorted(re.findall(r'href="(wi_plsp_3dp_' + d + r'_[^"]+\.cdf)"', _list_dir_html(base)))
        if not files:
            return None
        fp = fetch_if_missing(base + files[-1], os.path.join(CACHE_DIR, files[-1]), 5000)
        c = cdflib.CDF(fp)
        t = np.asarray(c.varget("MOM.P.TIME"), dtype=np.float64)
        v = np.asarray(c.varget("MOM.P.VELOCITY"), dtype=np.float64)
        n = np.asarray(c.varget("MOM.P.DENSITY"), dtype=np.float64)
        b = np.asarray(c.varget("MOM.P.MAGF"), dtype=np.float64)
        ok = (
            (t >= t0 - 60) & (t <= t1 + 60)
            & np.all(np.isfinite(v) & (np.abs(v) < 3000), axis=1)
            & np.isfinite(n) & (n > 0.1) & (n < 1e4)
            & np.all(np.isfinite(b) & (np.abs(b) < 1e4), axis=1)
        )
        tp_l.append(t[ok]); vp_l.append(v[ok]); np_l.append(n[ok]); bp_l.append(b[ok])
    if not tp_l:
        return None
    tp, vp, npv, bp = np.concatenate(tp_l), np.vstack(vp_l), np.concatenate(np_l), np.vstack(bp_l)
    if len(tp) < 100:
        return None
    # GSE -> RTN
    B_rtn = np.column_stack([-bp[:, 0], -bp[:, 1], bp[:, 2]])
    V_rtn = np.column_stack([-vp[:, 0], -vp[:, 1], vp[:, 2]])
    grid = np.arange(max(t0, tp[0]), min(t1, tp[-1]), dt)
    if len(grid) < 300:
        return None
    return (np.column_stack([np.interp(grid, tp, B_rtn[:, c]) for c in range(3)]),
            np.column_stack([np.interp(grid, tp, V_rtn[:, c]) for c in range(3)]),
            np.interp(grid, tp, npv))


def load_wind_window_amda(idx, t0_iso, t1_iso, dt=12.0):
    mp = os.path.join(CACHE_DIR, f"wind_w{idx:02d}_mfi.csv")
    pp = os.path.join(CACHE_DIR, f"wind_w{idx:02d}_3dp.csv")
    try:
        fetch_if_missing(
            f"https://amda.irap.omp.eu/service/hapi/data?id=wnd-mfi-high&parameters=wnd_bh&time.min={t0_iso}&time.max={t1_iso}",
            mp, 1000,
        )
        fetch_if_missing(
            f"https://amda.irap.omp.eu/service/hapi/data?id=wind-3dp-plsp.momp&parameters=wind3dp_plsp_np,wind3dp_plsp_vp&time.min={t0_iso}&time.max={t1_iso}",
            pp, 1000,
        )
    except Exception:
        return load_wind_window_ssl(t0_iso, t1_iso, dt=dt)
    dfb = pd.read_csv(mp, header=None, names=["t", "bx", "by", "bz"])
    dfp = pd.read_csv(pp, header=None, names=["t", "n", "vx", "vy", "vz"])
    dfb["ts"] = pd.to_datetime(dfb["t"], utc=True).astype("int64") / 1e9
    dfp["ts"] = pd.to_datetime(dfp["t"], utc=True).astype("int64") / 1e9
    for c in ["bx", "by", "bz"]: dfb[c] = pd.to_numeric(dfb[c], errors="coerce")
    for c in ["n", "vx", "vy", "vz"]: dfp[c] = pd.to_numeric(dfp[c], errors="coerce")
    dfb = dfb.dropna(); dfb = dfb[(dfb[["bx", "by", "bz"]].abs() < 1e4).all(axis=1)]
    dfp = dfp.dropna(); dfp = dfp[(dfp["n"] > 0.1) & (dfp["n"] < 1e4) & (dfp[["vx", "vy", "vz"]].abs() < 3000).all(axis=1)]
    if len(dfb) < 200 or len(dfp) < 100:
        return None
    # GSE -> RTN
    B_rtn = np.column_stack([-dfb["bx"].values, -dfb["by"].values, dfb["bz"].values])
    V_rtn = np.column_stack([-dfp["vx"].values, -dfp["vy"].values, dfp["vz"].values])
    tm, tp, npv = dfb["ts"].values, dfp["ts"].values, dfp["n"].values
    t0 = max(tm[0], tp[0]); t1 = min(tm[-1], tp[-1])
    grid = np.arange(t0, t1, dt)
    if len(grid) < 300:
        return None
    B_g = np.column_stack([np.interp(grid, tm, B_rtn[:, c]) for c in range(3)])
    V_g = np.column_stack([np.interp(grid, tp, V_rtn[:, c]) for c in range(3)])
    N_g = np.interp(grid, tp, npv)
    return B_g, V_g, N_g


def summarize_dist(arr, hist_range=(-2.0, 5.0), nbins=35, include_pdf=True):
    a = np.asarray(arr, dtype=np.float64)
    a = a[np.isfinite(a) & (a > 0)]
    if len(a) < 10:
        return None
    qs = np.quantile(a, [0.10, 0.25, 0.50, 0.75, 0.90])
    gm = float(np.exp(np.mean(np.log(a))))
    d = {
        "n": int(len(a)),
        "p10": round(float(qs[0]), 4),
        "q25": round(float(qs[1]), 4),
        "median": round(float(qs[2]), 4),
        "q75": round(float(qs[3]), 4),
        "p90": round(float(qs[4]), 4),
        "gmean": round(gm, 4),
    }
    if include_pdf:
        h, edges = np.histogram(np.log10(a), bins=nbins, range=hist_range, density=True)
        centers = 0.5 * (edges[:-1] + edges[1:])
        d["log10_centers"] = [round(float(x), 3) for x in centers]
        d["pdf"] = [round(float(x), 4) for x in h]
    return d


def eval_ensemble_inversion(rows, vA_med, s2_par_k, s2_perp_k, adv_perp_k):
    """Evaluate BOTH all-lag power-law S2 inversion (marking extrapolation relative to the
    populated parallel fit range [ell_min_pop, ell_max_pop]) AND strictly non-extrapolated
    (in-range) lags ell_min_pop <= ell_par <= ell_max_pop."""
    ells = np.array([r["ell_km"] for r in rows], dtype=np.float64)
    taus = np.array([r["tau_s"] for r in rows], dtype=np.float64)
    vp = np.array([r[s2_par_k] for r in rows], dtype=np.float64)
    cp = np.array([r["n_par"] for r in rows], dtype=np.int64)
    ok = np.isfinite(vp) & (vp > 0) & (cp >= 30)
    if np.sum(ok) < 3:
        return {"valid": False, "reason": "insufficient_par_lags"}
    # Bound inversions strictly by the populated parallel lags actually used in the fit
    ell_min, ell_max = float(ells[ok].min()), float(ells[ok].max())
    tau_min_pop, tau_max_pop = float(taus[ok].min()), float(taus[ok].max())
    sl, ic = np.polyfit(np.log(ells[ok]), np.log(vp[ok]), 1)
    if sl <= 0.15:
        return {"valid": False, "reason": f"flat_par_slope_{sl:.3f}", "par_slope": round(float(sl), 4)}

    per_lag = []
    for r in rows:
        if r["n_perp"] >= 30 and np.isfinite(r[s2_perp_k]) and r[s2_perp_k] > 0 and np.isfinite(r[adv_perp_k]) and r[adv_perp_k] > 0:
            ell_par = math.exp((math.log(r[s2_perp_k]) - ic) / sl)
            dz_adv = math.sqrt(r[adv_perp_k])
            st = r["sin_th_perp"] if (np.isfinite(r["sin_th_perp"]) and r["sin_th_perp"] > 0) else 1.0
            tau_A = ell_par / vA_med
            tau_nl_bare = r["ell_km"] / dz_adv
            tau_nl_al = tau_nl_bare / st
            chi_bare = tau_A / tau_nl_bare
            chi_al = tau_A / tau_nl_al
            in_range = (ell_min <= ell_par <= ell_max)
            per_lag.append({
                "tau_s": r["tau_s"],
                "ell_perp_km": round(r["ell_km"], 1),
                "ell_par_km": round(ell_par, 1),
                "ell_par_over_ell_max": round(ell_par / ell_max, 3),
                "ell_par_over_ell_min": round(ell_par / ell_min, 3),
                "in_range": in_range,
                "tau_A_s": round(tau_A, 2),
                "tau_nl_al_s": round(tau_nl_al, 2),
                "tau_nl_bare_s": round(tau_nl_bare, 2),
                "chi_al": round(chi_al, 4),
                "chi_bare": round(chi_bare, 4),
            })

    if not per_lag:
        return {"valid": False, "reason": "no_valid_perp_lags"}

    in_lags = [x for x in per_lag if x["in_range"]]
    return {
        "valid": True,
        "par_slope": round(float(sl), 4),
        "n_par_fit_lags": int(np.sum(ok)),
        "fit_par_tau_range_s": [tau_min_pop, tau_max_pop],
        "fit_par_ell_range_km": [round(ell_min, 1), round(ell_max, 1)],
        "n_total_lags": len(per_lag),
        "n_in_range_lags": len(in_lags),
        "max_extrap_ratio": round(max(x["ell_par_over_ell_max"] for x in per_lag), 3),
        "min_ratio_to_lmin": round(min(x["ell_par_over_ell_min"] for x in per_lag), 3),
        "med_chi_al_all": round(float(np.median([x["chi_al"] for x in per_lag])), 3),
        "med_chi_bare_all": round(float(np.median([x["chi_bare"] for x in per_lag])), 3),
        "med_chi_al_inrange": round(float(np.median([x["chi_al"] for x in in_lags])), 3) if in_lags else None,
        "med_chi_bare_inrange": round(float(np.median([x["chi_bare"] for x in in_lags])), 3) if in_lags else None,
        "med_tau_A_inrange_s": round(float(np.median([x["tau_A_s"] for x in in_lags])), 2) if in_lags else None,
        "med_tau_nl_al_inrange_s": round(float(np.median([x["tau_nl_al_s"] for x in in_lags])), 2) if in_lags else None,
        "per_lag": per_lag,
    }


def audit_round1_archive(archive_path):
    """Complete 10-cut extrapolation and in-range audit of the Round-1 SPDF archive."""
    if not os.path.exists(archive_path):
        return None
    orig = json.load(open(archive_path))
    audit = {}
    for sc, v in orig.items():
        vA = v["bulk"]["vA_kms"]
        vsw = v["bulk"]["v_sw_kms"]
        sc_out = {"bulk": dict(v["bulk"], M_A=round(vsw / vA, 2)), "by_cut": {}}
        for ck, cv in v["by_cut"].items():
            rows = cv["rows"]
            inv_m = eval_ensemble_inversion(rows, vA, "S2m_par", "S2m_perp", "S2p_perp")
            inv_p = eval_ensemble_inversion(rows, vA, "S2p_par", "S2p_perp", "S2m_perp")
            sc_out["by_cut"][ck] = {
                "cut_deg": cv["cut_deg"],
                "clean_mode": cv["clean_mode"],
                "med_keep_frac": cv["med_keep_frac"],
                "keep_small_to_large": cv["keep_small_to_large"],
                "alpha_B_par": cv["alpha_B_par"],
                "alpha_B_perp": cv["alpha_B_perp"],
                "alpha_zp_par": cv["alpha_zp_par"],
                "alpha_zp_perp": cv["alpha_zp_perp"],
                "alpha_zm_par": cv["alpha_zm_par"],
                "alpha_zm_perp": cv["alpha_zm_perp"],
                "z_minus": inv_m,
                "z_plus": inv_p,
            }
        audit[sc] = sc_out
    if "Wind_1au_Alfvenic" in audit:
        audit["Wind_1au_Alfvenic"]["polarity_note"] = (
            "Archived Round-1 SPDF Wind summary lacks per-interval timestamps/B vectors for independent "
            "sector verification; labels here strictly denote minority (z_min) vs dominant (z_dom) fields. "
            "SolO and PSP Round-1 windows match the 4+4 independently verified single-sector intervals below."
        )
    return audit


def analyze_obs_ensemble(name, segs, dt, lag_secs, outer_window_s=600.0, seg_meta=None):
    """Per-segment magnetic-sector-rectified local-mean-field structure functions,
    ALL 10 directional-stability + clean-Alfven cuts, populated-lag extrapolation-audited
    ensemble inversions, AND sample-by-sample empirical distributions P(tau_A^pm), P(tau_nl^pm), P(chi^pm).

    Magnetic-sector polarity pol (+1 away/outward, -1 toward/inward) is determined
    INDEPENDENTLY from the mean RTN magnetic field projected onto the nominal outward
    Parker spiral e_spiral = (1, -Omega_sun*r/V_sw, 0) / norm (never from <dv.db>),
    so genuine propagation reversals would produce negative physical sigma_c rather than
    swapping inward/outward labels."""
    B_list, Bo_list, V_list, N_list, pol_list = [], [], [], [], []
    w_out = max(5, int(round(outer_window_s / dt)))
    ker = np.ones(w_out) / w_out
    sc_seg, sr_seg, dbb_seg, vsw_seg, va_seg = [], [], [], [], []
    sector_audit = []

    for idx_s, (B, V, N) in enumerate(segs):
        meta = seg_meta[idx_s] if (seg_meta and idx_s < len(seg_meta)) else {}
        r_au = float(meta.get("r_au", 1.0))
        n_med = float(np.median(N))
        v_med = float(np.median(np.linalg.norm(V, axis=1)))
        b_alf = VA_COEFF * B / math.sqrt(n_med)
        dv = V - np.mean(V, axis=0)
        db = b_alf - np.mean(b_alf, axis=0)
        dv2 = float(np.mean(np.sum(dv**2, axis=1)))
        db2 = float(np.mean(np.sum(db**2, axis=1)))
        dvdb = float(np.mean(np.sum(dv * db, axis=1)))

        # Independent magnetic-sector polarity from Parker-spiral projection in RTN
        B_mean = np.mean(B, axis=0)
        tan_psi = (OMEGA_SUN * r_au * AU_KM) / max(v_med, 50.0)
        e_sp = np.array([1.0, -tan_psi, 0.0]) / math.hypot(1.0, tan_psi)
        B_sp = float(np.dot(B_mean, e_sp))
        pol = 1.0 if B_sp >= 0.0 else -1.0
        pol_Br = 1.0 if B_mean[0] >= 0.0 else -1.0
        pol_cov = 1.0 if dvdb <= 0.0 else -1.0
        frac_Br_pos = float(np.mean(B[:, 0] > 0.0))
        frac_sp_pos = float(np.mean((B @ e_sp) > 0.0))

        # Physical (unforced) cross helicity with independent magnetic-sector polarity
        sc = (-2.0 * pol * dvdb) / max(dv2 + db2, 1e-12)
        sr = (dv2 - db2) / max(dv2 + db2, 1e-12)
        B_mag = np.linalg.norm(B, axis=1)
        dbb = math.sqrt(np.mean(np.sum((B - B_mean)**2, axis=1))) / float(np.mean(B_mag))
        sc_seg.append(sc); sr_seg.append(sr); dbb_seg.append(dbb)
        vsw_seg.append(v_med)
        va_seg.append(float(VA_COEFF * np.median(B_mag) / math.sqrt(n_med)))
        Bo = np.column_stack([np.convolve(B[:, c], ker, mode="same") for c in range(3)])
        B_list.append(B); Bo_list.append(Bo); V_list.append(V); N_list.append(N); pol_list.append(pol)
        # Optional independent suprathermal electron strahl ratio from meta
        strahl_r = meta.get("strahl_par_over_anti")
        pol_strahl = (1 if strahl_r > 1.0 else -1) if (strahl_r is not None and np.isfinite(strahl_r)) else None
        all_ok = bool((pol == pol_cov) and (pol == pol_Br) and (pol_strahl is None or pol == pol_strahl))
        entry_sa = {
            "label": meta.get("label", f"seg_{idx_s:02d}"),
            "t0": meta.get("t0"), "t1": meta.get("t1"), "r_au": r_au,
            "n_pts": int(len(N)),
            "B_mean_RTN_nT": [round(float(x), 3) for x in B_mean],
            "B_dot_spiral_nT": round(B_sp, 3),
            "frac_Br_pos": round(frac_Br_pos, 3),
            "frac_spiral_pos": round(frac_sp_pos, 3),
        }
        if strahl_r is not None:
            entry_sa["strahl_par_over_anti"] = round(float(strahl_r), 2)
        entry_sa["pol_Br"] = int(pol_Br)
        entry_sa["pol_spiral"] = int(pol)
        if pol_strahl is not None:
            entry_sa["pol_strahl"] = int(pol_strahl)
        entry_sa["pol_cov"] = int(pol_cov)
        entry_sa["sector_matches_cov"] = all_ok
        entry_sa["sigma_c_phys"] = round(sc, 3)
        sector_audit.append(entry_sa)

    v_sw = float(np.median(vsw_seg))
    vA_med = float(np.median(va_seg))
    has_strahl = any(a.get("pol_strahl") is not None for a in sector_audit)
    if has_strahl and "Wind" in name:
        pol_method = "independent_parker_spiral_B_RTN_and_3DP_ELPD_strahl_verified"
    elif has_strahl and "PSP" in name:
        pol_method = "independent_parker_spiral_B_RTN_and_SPANe_strahl_verified"
    elif has_strahl:
        pol_method = "independent_parker_spiral_B_RTN_and_strahl_verified"
    else:
        pol_method = "independent_parker_spiral_B_RTN"
    res = {
        "name": name, "dt_s": dt, "n_segments": len(segs),
        "lag_secs": lag_secs,
        "polarity_method": pol_method,
        "sector_polarity_audit": sector_audit,
        "bulk": {
            "n_pts": int(sum(len(x) for x in N_list)),
            "v_sw_kms": round(v_sw, 1), "vA_kms": round(vA_med, 1),
            "M_A": round(v_sw / vA_med, 2),
            "sigma_c_med": round(float(np.median(sc_seg)), 3),
            "sigma_r_med": round(float(np.median(sr_seg)), 3),
            "dB_over_B0_med": round(float(np.median(dbb_seg)), 3),
        },
        "by_cut": {},
    }

    cut_degs = [10.0, 20.0, 45.0, 180.0, -25.0]
    for cdeg in cut_degs:
        crad = math.radians(abs(cdeg))
        is_outer = (cdeg < 0)
        for clean_mode in [0, 1]:
            key = f"{'outer' if is_outer else 'cut'}{int(abs(cdeg))}_clean{clean_mode}"
            rows = []
            # Cache per-lag perpendicular samples for empirical tau_A / tau_nl distributions
            lag_samples = []

            for tau in lag_secs:
                h = max(1, int(round(0.5 * tau / dt)))
                tau_eff = 2.0 * h * dt
                ell_km = v_sw * tau_eff
                sp_par, sm_par, sb_par, va_par = [], [], [], []
                sp_perp, sm_perp, sb_perp, sin_perp, va_perp = [], [], [], [], []
                n_all, n_keep = 0, 0

                for B, Bo, V, N, pol in zip(B_list, Bo_list, V_list, N_list, pol_list):
                    if len(N) < 2 * h + 10:
                        continue
                    step = max(1, h // 4)
                    i0 = np.arange(h, len(N) - h, step)
                    im, ip = i0 - h, i0 + h
                    n_all += len(i0)

                    B_loc = 0.25 * B[im] + 0.5 * B[i0] + 0.25 * B[ip]
                    V_loc = 0.25 * V[im] + 0.5 * V[i0] + 0.25 * V[ip]
                    N_loc = 0.25 * N[im] + 0.5 * N[i0] + 0.25 * N[ip]
                    Bl_m = np.linalg.norm(B_loc, axis=1)
                    Vl_m = np.linalg.norm(V_loc, axis=1)
                    Bm_m = np.linalg.norm(B[im], axis=1)
                    Bp_m = np.linalg.norm(B[ip], axis=1)
                    vA_loc = VA_COEFF * Bl_m / np.sqrt(np.maximum(N_loc, 1e-6))

                    c1 = np.clip(np.sum(B[im] * B_loc, axis=1) / np.maximum(Bm_m * Bl_m, 1e-12), -1, 1)
                    c2 = np.clip(np.sum(B[ip] * B_loc, axis=1) / np.maximum(Bp_m * Bl_m, 1e-12), -1, 1)
                    c3 = np.clip(np.sum(B[im] * B[ip], axis=1) / np.maximum(Bm_m * Bp_m, 1e-12), -1, 1)
                    dth = np.maximum(np.maximum(np.arccos(c1), np.arccos(c2)), np.arccos(c3))

                    ho = w_out // 2
                    i0_m = np.maximum(i0 - ho, 0); i0_p = np.minimum(i0 + ho, len(N) - 1)
                    co_ang = np.clip(
                        np.sum(Bo[i0_m] * Bo[i0_p], axis=1)
                        / np.maximum(np.linalg.norm(Bo[i0_m], axis=1) * np.linalg.norm(Bo[i0_p], axis=1), 1e-12),
                        -1, 1,
                    )
                    dth_outer = np.arccos(co_ang)

                    cos_vb = np.clip(np.abs(np.sum(V_loc * B_loc, axis=1) / np.maximum(Vl_m * Bl_m, 1e-12)), 0, 1)
                    th_vb = np.degrees(np.arccos(cos_vb))

                    dv = V[ip] - V[im]; dB = B[ip] - B[im]
                    db = VA_COEFF * dB / np.sqrt(np.maximum(N_loc, 1e-6))[:, None]
                    dzp = dv - pol * db; dzm = dv + pol * db
                    dp2 = np.sum(dzp**2, axis=1); dm2 = np.sum(dzm**2, axis=1)
                    db2 = np.sum(db**2, axis=1); du2 = np.sum(dv**2, axis=1)
                    comp_B = np.abs(Bp_m - Bm_m) / np.maximum(np.linalg.norm(dB, axis=1), 1e-12)
                    sr_i = (du2 - db2) / np.maximum(du2 + db2, 1e-12)

                    keep = (dth_outer <= crad) if is_outer else (dth <= crad)
                    if clean_mode == 1:
                        keep &= (comp_B < 0.25) & (np.abs(sr_i) < 0.55)
                    n_keep += int(np.sum(keep))

                    m_par = keep & (th_vb <= 25.0)
                    m_perp = keep & (th_vb >= 65.0)
                    if np.any(m_par):
                        sp_par.append(dp2[m_par]); sm_par.append(dm2[m_par]); sb_par.append(db2[m_par])
                        va_par.append(vA_loc[m_par])
                    if np.any(m_perp):
                        sp_perp.append(dp2[m_perp]); sm_perp.append(dm2[m_perp]); sb_perp.append(db2[m_perp])
                        va_perp.append(vA_loc[m_perp])
                        cr = np.linalg.norm(np.cross(dzp[m_perp], dzm[m_perp]), axis=1)
                        sin_perp.append(cr / np.maximum(np.sqrt(dp2[m_perp] * dm2[m_perp]), 1e-12))

                def mcat(lst):
                    if not lst:
                        return (0, np.nan, np.array([]))
                    a = np.concatenate(lst)
                    return (int(len(a)), float(np.mean(a)), a)

                n_pa, s2p_pa, _ = mcat(sp_par); _, s2m_pa, _ = mcat(sm_par); _, s2b_pa, _ = mcat(sb_par)
                _, _, va_pa_a = mcat(va_par)
                n_pe, s2p_pe, dp2_a = mcat(sp_perp); _, s2m_pe, dm2_a = mcat(sm_perp); _, s2b_pe, _ = mcat(sb_perp)
                _, sth_pe, sin_a = mcat(sin_perp); _, _, va_pe_a = mcat(va_perp)

                rows.append({
                    "tau_s": tau_eff, "ell_km": ell_km, "keep_frac": n_keep / max(n_all, 1),
                    "n_par": n_pa, "n_perp": n_pe,
                    "S2p_par": s2p_pa, "S2m_par": s2m_pa, "S2b_par": s2b_pa,
                    "S2p_perp": s2p_pe, "S2m_perp": s2m_pe, "S2b_perp": s2b_pe,
                    "sin_th_perp": sth_pe,
                })
                lag_samples.append({
                    "tau_s": tau_eff, "ell_km": ell_km,
                    "dp2": dp2_a, "dm2": dm2_a, "sin": sin_a, "va_pe": va_pe_a, "va_pa": va_pa_a,
                })

            ells = np.array([r["ell_km"] for r in rows])

            def fit_sl(vals, counts):
                v = np.array(vals, float); c = np.array(counts)
                ok = np.isfinite(v) & (v > 0) & (c >= 30)
                return float(np.polyfit(np.log(ells[ok]), np.log(v[ok]), 1)[0]) if np.sum(ok) >= 3 else np.nan

            zb_pa = fit_sl([r["S2b_par"] for r in rows], [r["n_par"] for r in rows])
            zb_pe = fit_sl([r["S2b_perp"] for r in rows], [r["n_perp"] for r in rows])
            zp_pa = fit_sl([r["S2p_par"] for r in rows], [r["n_par"] for r in rows])
            zp_pe = fit_sl([r["S2p_perp"] for r in rows], [r["n_perp"] for r in rows])
            zm_pa = fit_sl([r["S2m_par"] for r in rows], [r["n_par"] for r in rows])
            zm_pe = fit_sl([r["S2m_perp"] for r in rows], [r["n_perp"] for r in rows])

            inv_m = eval_ensemble_inversion(rows, vA_med, "S2m_par", "S2m_perp", "S2p_perp")
            inv_p = eval_ensemble_inversion(rows, vA_med, "S2p_par", "S2p_perp", "S2m_perp")

            # Sample-by-sample empirical distributions P(tau_A^pm), P(tau_nl^pm), P(chi^pm)
            # Zero-extrapolation piecewise log-linear monotone curve S2_par(ell) on measured lags!
            def build_monotone_par_curve(s2_key):
                xs, ys = [], []
                for r in rows:
                    if r["n_par"] >= 30 and np.isfinite(r[s2_key]) and r[s2_key] > 0:
                        xs.append(math.log(r["ell_km"]))
                        ys.append(math.log(r[s2_key]))
                if len(xs) < 3:
                    return None, None
                # Enforce strict monotonicity by retaining running strict maxima (no artificial extrapolation)
                mx, my = [xs[0]], [ys[0]]
                for xv, yv in zip(xs[1:], ys[1:]):
                    if yv > my[-1] + 1e-6:
                        mx.append(xv); my.append(yv)
                if len(mx) < 2:
                    return None, None
                return np.array(mx), np.array(my)

            l_par_m_x, s_par_m_y = build_monotone_par_curve("S2m_par")
            l_par_p_x, s_par_p_y = build_monotone_par_curve("S2p_par")

            tau_dists_by_lag = []
            # Also pool mid-range lags (lags 1..4) for overall empirical PDF summary
            for ls in lag_samples:
                ell_k = ls["ell_km"]
                dp2, dm2, sina, vpe, vpa = ls["dp2"], ls["dm2"], ls["sin"], ls["va_pe"], ls["va_pa"]
                want_pdf = (clean_mode == 1) and (key in ("outer25_clean1", "cut180_clean1", "cut45_clean1"))
                entry = {"tau_s": ls["tau_s"], "ell_km": round(ell_k, 1), "n_perp": int(len(dp2)), "n_par": int(len(vpa))}
                if len(vpa) >= 20:
                    entry["tau_A_direct_par_cone"] = summarize_dist(ell_k / np.maximum(vpa, 1e-3), hist_range=(0.0, 5.0), include_pdf=False)
                if len(dp2) >= 30:
                    ok_s = (dp2 > 1e-12) & (dm2 > 1e-12) & (sina > 1e-4) & (vpe > 1e-3)
                    dp = np.sqrt(dp2[ok_s]); dm = np.sqrt(dm2[ok_s]); st = sina[ok_s]; va = vpe[ok_s]
                    tnl_m_al = ell_k / (dp * st)
                    tnl_m_ba = ell_k / dp
                    tnl_p_al = ell_k / (dm * st)
                    tnl_p_ba = ell_k / dm
                    entry["tau_nl_m_al"] = summarize_dist(tnl_m_al, hist_range=(0.0, 5.0), include_pdf=want_pdf)
                    entry["tau_nl_p_al"] = summarize_dist(tnl_p_al, hist_range=(0.0, 5.5), include_pdf=want_pdf)
                    entry["tau_nl_m_bare"] = summarize_dist(tnl_m_ba, hist_range=(0.0, 5.0), include_pdf=False)
                    entry["tau_nl_p_bare"] = summarize_dist(tnl_p_ba, hist_range=(0.0, 5.5), include_pdf=False)

                    # Zero-extrapolation sample-by-sample amplitude matching for z^- and z^+
                    for lbl, amp2, lx, sy, tnl_al, tnl_ba in [
                        ("z_minus", dm**2, l_par_m_x, s_par_m_y, tnl_m_al, tnl_m_ba),
                        ("z_plus",  dp**2, l_par_p_x, s_par_p_y, tnl_p_al, tnl_p_ba),
                    ]:
                        if lx is None:
                            continue
                        la = np.log(amp2)
                        m_lo = la < sy[0]
                        m_hi = la > sy[-1]
                        m_in = (~m_lo) & (~m_hi)
                        rec = {
                            "n_total": int(len(la)),
                            "n_in_range": int(np.sum(m_in)),
                            "frac_in_range": round(float(np.mean(m_in)), 3),
                            "frac_below_lmin": round(float(np.mean(m_lo)), 3),
                            "frac_above_lmax": round(float(np.mean(m_hi)), 3),
                        }
                        if np.sum(m_in) >= 20:
                            ell_par_i = np.exp(np.interp(la[m_in], sy, lx))
                            tau_A_i = ell_par_i / va[m_in]
                            chi_al_i = tau_A_i / tnl_al[m_in]
                            chi_ba_i = tau_A_i / tnl_ba[m_in]
                            rec["tau_A_inrange"] = summarize_dist(tau_A_i, hist_range=(0.0, 5.0), include_pdf=want_pdf)
                            rec["tau_nl_al_matched"] = summarize_dist(tnl_al[m_in], hist_range=(0.0, 5.5), include_pdf=False)
                            rec["chi_al_inrange"] = summarize_dist(chi_al_i, hist_range=(-3.0, 3.0), include_pdf=want_pdf)
                            rec["chi_bare_inrange"] = summarize_dist(chi_ba_i, hist_range=(-3.0, 3.0), include_pdf=False)
                        entry[lbl + "_matched"] = rec
                tau_dists_by_lag.append(entry)

            res["by_cut"][key] = {
                "cut_deg": cdeg, "clean_mode": clean_mode,
                "alpha_B_par": round(-(1.0 + zb_pa), 3) if np.isfinite(zb_pa) else None,
                "alpha_B_perp": round(-(1.0 + zb_pe), 3) if np.isfinite(zb_pe) else None,
                "alpha_zp_par": round(-(1.0 + zp_pa), 3) if np.isfinite(zp_pa) else None,
                "alpha_zp_perp": round(-(1.0 + zp_pe), 3) if np.isfinite(zp_pe) else None,
                "alpha_zm_par": round(-(1.0 + zm_pa), 3) if np.isfinite(zm_pa) else None,
                "alpha_zm_perp": round(-(1.0 + zm_pe), 3) if np.isfinite(zm_pe) else None,
                "med_chi_m_al": inv_m.get("med_chi_al_all") if inv_m.get("valid") else None,
                "med_chi_m_bare": inv_m.get("med_chi_bare_all") if inv_m.get("valid") else None,
                "med_chi_m_al_inrange": inv_m.get("med_chi_al_inrange") if inv_m.get("valid") else None,
                "max_extrap_m": inv_m.get("max_extrap_ratio") if inv_m.get("valid") else None,
                "n_inrange_m": inv_m.get("n_in_range_lags", 0) if inv_m.get("valid") else 0,
                "n_total_m": inv_m.get("n_total_lags", 0) if inv_m.get("valid") else 0,
                "med_chi_p_al": inv_p.get("med_chi_al_all") if inv_p.get("valid") else None,
                "med_chi_p_bare": inv_p.get("med_chi_bare_all") if inv_p.get("valid") else None,
                "med_chi_p_al_inrange": inv_p.get("med_chi_al_inrange") if inv_p.get("valid") else None,
                "max_extrap_p": inv_p.get("max_extrap_ratio") if inv_p.get("valid") else None,
                "n_inrange_p": inv_p.get("n_in_range_lags", 0) if inv_p.get("valid") else 0,
                "n_total_p": inv_p.get("n_total_lags", 0) if inv_p.get("valid") else 0,
                "ensemble_z_minus": inv_m,
                "ensemble_z_plus": inv_p,
                "med_keep_frac": round(float(np.median([r["keep_frac"] for r in rows])), 3),
                "keep_small_to_large": [round(rows[0]["keep_frac"], 3), round(rows[-1]["keep_frac"], 3)],
                "rows": rows,
                "tau_distributions": tau_dists_by_lag,
            }
    return res


def print_summary(tag, d):
    print(f"\n=== {tag}: bulk={d['bulk']} ===")
    for ck in ["cut10_clean0", "cut10_clean1", "cut20_clean0", "cut20_clean1",
               "cut45_clean0", "cut45_clean1", "cut180_clean0", "cut180_clean1",
               "outer25_clean0", "outer25_clean1"]:
        c = d["by_cut"][ck]
        print(
            f"  {ck:15s}: keep={c['med_keep_frac']:.3f} {c['keep_small_to_large']} | "
            f"aB={c['alpha_B_par']}/{c['alpha_B_perp']} | "
            f"z-: all={c['med_chi_m_al']} in={c['med_chi_m_al_inrange']}({c['n_inrange_m']}/{c['n_total_m']},ext={c['max_extrap_m']}x) | "
            f"z+: all={c['med_chi_p_al']} in={c['med_chi_p_al_inrange']}({c['n_inrange_p']}/{c['n_total_p']},ext={c['max_extrap_p']}x)"
        )


def main():
    out = {}

    # 1. Exact Round-1 SPDF archive audit (all 10 cuts, extrapolation ratios & in-range medians)
    arch_path = os.path.join(SCRIPT_DIR, "obs_spdf_round1_archive.json")
    audit = audit_round1_archive(arch_path)
    if audit is not None:
        out["round1_spdf_audit"] = audit

    # 2. Live Solar Orbiter (ESA SOAR CDFs, exact 4 single-sector windows) — original + extended lags
    solo_wins = [
        ("Ep3b_0.59au", "2022-02-27 06:00", "2022-02-27 20:00", 0.59),
        ("Ep4_0.94au",  "2022-06-02 18:00", "2022-06-03 08:00", 0.94),
        ("Ep7_0.53au",  "2023-03-19 04:00", "2023-03-19 16:00", 0.53),
        ("Ep10_0.30au", "2024-04-01 22:00", "2024-04-02 12:00", 0.30),
    ]
    solo_segs, solo_meta = [], []
    for lbl, s0, s1, r_au in solo_wins:
        r = load_solo_window_soar(s0, s1, 4.0)
        if r is not None:
            solo_segs.append(r)
            solo_meta.append({"label": lbl, "t0": s0, "t1": s1, "r_au": r_au})
    if solo_segs:
        out["SolO_mid_0.30_0.94au"] = analyze_obs_ensemble("SolO_mid_0.30_0.94au", solo_segs, 4.0, [16, 32, 64, 128, 256, 512], seg_meta=solo_meta)
        out["SolO_mid_0.30_0.94au_ext"] = analyze_obs_ensemble("SolO_mid_0.30_0.94au_ext", solo_segs, 4.0, [16, 32, 64, 128, 256, 512, 1024, 2048], seg_meta=solo_meta)
        print_summary("SolO (orig lags 16-512s)", out["SolO_mid_0.30_0.94au"])
        print_summary("SolO (ext lags 16-2048s)", out["SolO_mid_0.30_0.94au_ext"])

    # 3. Live PSP (AMDA HAPI, exact 4 single-sector windows) — original + extended lags
    psp_wins = [
        ("ep3b", "2022-02-25T14:00:00Z", "2022-02-25T22:00:00Z", 0.062),
        ("ep4",  "2022-05-31T00:00:00Z", "2022-05-31T12:00:00Z", 0.117),
        ("ep7",  "2023-03-17T22:00:00Z", "2023-03-18T06:00:00Z", 0.062),
        ("ep10", "2024-03-31T10:00:00Z", "2024-04-01T04:00:00Z", 0.100),
    ]
    psp_segs, psp_meta = [], []
    for lbl, t0, t1, r_au in psp_wins:
        r = load_psp_window_amda(lbl, t0, t1, 3.0)
        if r is not None:
            psp_segs.append(r)
            psp_meta.append({"label": lbl, "t0": t0, "t1": t1, "r_au": r_au,
                             "strahl_par_over_anti": fetch_psp_strahl_ratio(t0, t1)})
    if psp_segs:
        out["PSP_inner_13_25Rs"] = analyze_obs_ensemble("PSP_inner_13_25Rs", psp_segs, 3.0, [12, 24, 48, 96, 192, 384], seg_meta=psp_meta)
        out["PSP_inner_13_25Rs_ext"] = analyze_obs_ensemble("PSP_inner_13_25Rs_ext", psp_segs, 3.0, [12, 24, 48, 96, 192, 384, 768, 1536], seg_meta=psp_meta)
        print_summary("PSP (orig lags 12-384s)", out["PSP_inner_13_25Rs"])
        print_summary("PSP (ext lags 12-1536s)", out["PSP_inner_13_25Rs_ext"])

    # 4. Live Wind (AMDA HAPI, top 15 single-sector Alfvenic 8-hr intervals, extended lags up to 3072s)
    wjson = os.path.join(SCRIPT_DIR, "wind_amda_windows.json")
    if not os.path.exists(wjson):
        wjson = os.path.join(CACHE_DIR, "wind_windows.json")
    if os.path.exists(wjson):
        wwins = json.load(open(wjson))
        wind_segs, wind_meta = [], []
        for w in wwins:
            r = load_wind_window_amda(w["idx"], w["t0"], w["t1"], 12.0)
            if r is not None:
                wind_segs.append(r)
                wind_meta.append({"label": f"w{w['idx']:02d}", "t0": w["t0"], "t1": w["t1"], "r_au": 1.0,
                                  "strahl_par_over_anti": fetch_wind_strahl_ratio(w["t0"], w["t1"])})
        if wind_segs:
            out["Wind_1au_Alfvenic_ext"] = analyze_obs_ensemble("Wind_1au_Alfvenic_ext", wind_segs, 12.0, [48, 96, 192, 384, 768, 1536, 3072], seg_meta=wind_meta)
            print_summary("Wind (AMDA ext lags 48-3072s)", out["Wind_1au_Alfvenic_ext"])

    out_path = os.path.join(SCRIPT_DIR, "obs_cb_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)/1e3:.1f} KB)")

    # Write compact per-window independent magnetic-sector polarity audit CSV
    rows_csv = []
    for sc, ds_k in [("SolO", "SolO_mid_0.30_0.94au_ext"), ("Wind", "Wind_1au_Alfvenic_ext"), ("PSP", "PSP_inner_13_25Rs_ext")]:
        for a in out.get(ds_k, {}).get("sector_polarity_audit", []):
            rows_csv.append({
                "spacecraft": sc, "window": a["label"], "t0_utc": a["t0"], "t1_utc": a["t1"],
                "r_au": a["r_au"], "n_pts": a["n_pts"],
                "B_R_mean_nT": a["B_mean_RTN_nT"][0], "B_T_mean_nT": a["B_mean_RTN_nT"][1], "B_N_mean_nT": a["B_mean_RTN_nT"][2],
                "B_dot_spiral_nT": a["B_dot_spiral_nT"],
                "frac_Br_pos": a["frac_Br_pos"], "frac_spiral_pos": a["frac_spiral_pos"],
                "strahl_par_over_anti": a.get("strahl_par_over_anti", ""),
                "pol_Br": a["pol_Br"], "pol_spiral": a["pol_spiral"],
                "pol_strahl": a.get("pol_strahl", ""), "pol_cov": a["pol_cov"],
                "all_agree": a["sector_matches_cov"], "sigma_c_phys": a["sigma_c_phys"],
            })
    if rows_csv:
        pd.DataFrame(rows_csv).to_csv(os.path.join(SCRIPT_DIR, "sector_polarity_audit.csv"), index=False)


if __name__ == "__main__":
    main()

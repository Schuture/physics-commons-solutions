#!/usr/bin/env python3
"""Stream-download NAHosMIP + CMIP6 piControl NetCDF4 files from CEDA,
extract compact regional/equatorial/2.5deg/AMOC arrays with h5py,
and delete each raw .nc immediately to keep disk footprint tiny.
"""
import argparse
import concurrent.futures
import io
import json
import os
import re
import sys
import time
import traceback
import urllib.request
import zipfile
import h5py
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

BASE = os.path.dirname(os.path.abspath(__file__))
RAW_DIR = os.path.join(BASE, "raw")
EXT_DIR = os.path.join(BASE, "data")
MANIFEST_PATH = os.path.join(BASE, "source_urls.json")
RHO0 = 1025.0  # kg/m^3 reference seawater density for msftyz -> Sv

# (lat_min, lat_max, lon_min, lon_max) with lon in [0, 360), wrap supported if lon_min > lon_max
BOXES = {
    "nino12":   (-10.0,   0.0, 270.0, 280.0),  # 90W-80W
    "nino3":    ( -5.0,   5.0, 210.0, 270.0),  # 150W-90W
    "nino34":   ( -5.0,   5.0, 190.0, 240.0),  # 170W-120W
    "nino4":    ( -5.0,   5.0, 160.0, 210.0),  # 160E-150W
    "ep_w":     ( -5.0,   5.0, 140.0, 170.0),  # West Pacific warm pool
    "ep_c":     ( -5.0,   5.0, 180.0, 220.0),  # Central Pacific
    "ep_e":     ( -5.0,   5.0, 220.0, 270.0),  # East Pacific cold tongue
    "eq_pac":   ( -5.0,   5.0, 120.0, 280.0),  # Full equatorial Pacific
    "darwin":   (-15.0, -10.0, 128.0, 134.0),  # SOI west pole
    "tahiti":   (-20.0, -15.0, 207.0, 213.0),  # SOI east pole
    "tna":      (  5.0,  25.0, 305.0, 345.0),  # Tropical North Atlantic
    "tsa":      (-20.0,   0.0, 330.0,  10.0),  # Tropical South Atlantic (wraps 0)
    "atl3":     ( -3.0,   3.0, 340.0, 360.0),  # Atlantic Nino
    "spna":     ( 45.0,  65.0, 310.0, 350.0),  # Subpolar North Atlantic cold blob
    "nh":       (  0.0,  90.0,   0.0, 360.0),
    "sh":       (-90.0,   0.0,   0.0, 360.0),
    "glob":     (-90.0,  90.0,   0.0, 360.0),
}
BOX_NAMES = list(BOXES.keys())

# 2.5 deg x 2.5 deg tropical Pacific grid: lat [-20, 20] (16 bins), lon [120, 290] (68 bins)
TP_LAT_EDGES = np.linspace(-20.0, 20.0, 17)
TP_LON_EDGES = np.linspace(120.0, 290.0, 69)
TP_LATS = 0.5 * (TP_LAT_EDGES[:-1] + TP_LAT_EDGES[1:])
TP_LONS = 0.5 * (TP_LON_EDGES[:-1] + TP_LON_EDGES[1:])

# 5 deg equatorial zonal profile: lat [-5, 5], lon [120, 285] (33 bins)
EQ_LON_EDGES = np.linspace(120.0, 285.0, 34)
EQ_LONS = 0.5 * (EQ_LON_EDGES[:-1] + EQ_LON_EDGES[1:])

# 5 deg global zonal mean: lat [-80, 80] (32 bins)
ZM_LAT_EDGES = np.linspace(-80.0, 80.0, 33)
ZM_LATS = 0.5 * (ZM_LAT_EDGES[:-1] + ZM_LAT_EDGES[1:])


def attr_str(obj, name, default=""):
    v = obj.attrs.get(name, default)
    if isinstance(v, bytes):
        return v.decode(errors="replace")
    if isinstance(v, np.ndarray) and v.size == 1:
        x = v.flat[0]
        return x.decode(errors="replace") if isinstance(x, bytes) else str(x)
    return str(v)


def decode_time_ym(time_vals, units, calendar, fname):
    """Return float decimal_year array from CF time or filename fallback."""
    t = np.asarray(time_vals, dtype=np.float64)
    m = re.search(r"days since (\d{4})-(\d{2})-(\d{2})", units)
    if m:
        y0, mo0, d0 = int(m.group(1)), int(m.group(2)), int(m.group(3))
        cal = calendar.lower()
        if "360" in cal:
            dy = y0 + (mo0 - 1) / 12.0 + (d0 - 1) / 360.0 + t / 360.0
            return dy
        elif "365" in cal or "noleap" in cal:
            return y0 + (mo0 - 1) / 12.0 + (d0 - 1) / 365.0 + t / 365.0
        else:
            return y0 + (mo0 - 1) / 12.0 + (d0 - 1) / 365.2425 + t / 365.2425
    # fallback from filename YYYYMM-YYYYMM
    mm = re.search(r"_(\d{4})(\d{2})-(\d{4})(\d{2})\.nc$", fname)
    if mm:
        y1, m1 = int(mm.group(1)), int(mm.group(2))
        return y1 + (m1 - 0.5 + np.arange(len(t))) / 12.0
    mm = re.search(r"_(\d{4})-(\d{4})\.nc$", fname)
    if mm:
        y1 = int(mm.group(1))
        return y1 + 0.5 + np.arange(len(t))
    return t


def download_file(url, dst, expected_size=0, retries=3):
    if os.path.exists(dst) and (expected_size == 0 or os.path.getsize(dst) == expected_size):
        return
    tmp = dst + ".part"
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=180) as r, open(tmp, "wb") as f:
                while True:
                    b = r.read(1024 * 1024)
                    if not b:
                        break
                    f.write(b)
            sz = os.path.getsize(tmp)
            if expected_size and sz != expected_size:
                raise IOError(f"size mismatch {sz} != {expected_size}")
            os.replace(tmp, dst)
            return
        except Exception as e:
            if os.path.exists(tmp):
                os.remove(tmp)
            if attempt == retries - 1:
                raise
            time.sleep(2 * (attempt + 1))


def load_2d_coords(h):
    if "latitude" in h and h["latitude"].ndim == 2:
        lat = np.array(h["latitude"][:], dtype=np.float64)
        lon = np.array(h["longitude"][:], dtype=np.float64)
    elif "lat" in h and h["lat"].ndim == 1:
        lat1 = np.array(h["lat"][:], dtype=np.float64)
        lon1 = np.array(h["lon"][:], dtype=np.float64)
        lon, lat = np.meshgrid(lon1, lat1)
    else:
        raise ValueError(f"Unknown grid keys: {list(h.keys())}")
    lat = np.where(np.abs(lat) > 91.0, np.nan, lat)
    lon = np.where(np.abs(lon) > 1e5, np.nan, lon)
    lon = np.mod(lon, 360.0)
    return lat, lon


def box_mask(lat, lon, spec):
    la0, la1, lo0, lo1 = spec
    mlat = (lat >= la0) & (lat < la1)
    if lo0 <= lo1:
        mlon = (lon >= lo0) & (lon < lo1)
    else:
        mlon = (lon >= lo0) | (lon < lo1)
    return mlat & mlon


def clean_field(arr, ds, convert_kelvin=False):
    x = np.array(arr, dtype=np.float32)
    fill = ds.attrs.get("_FillValue", None)
    miss = ds.attrs.get("missing_value", None)
    bad = ~np.isfinite(x) | (np.abs(x) > 1e15)
    if fill is not None:
        fv = float(np.asarray(fill).flat[0])
        if abs(fv) < 1e30:
            bad |= np.isclose(x, fv, rtol=1e-5, atol=1e-5)
    if miss is not None:
        mv = float(np.asarray(miss).flat[0])
        if abs(mv) < 1e30:
            bad |= np.isclose(x, mv, rtol=1e-5, atol=1e-5)
    x = np.where(bad, np.nan, x)
    if "scale_factor" in ds.attrs:
        x = x * float(np.asarray(ds.attrs["scale_factor"]).flat[0])
    if "add_offset" in ds.attrs:
        x = x + float(np.asarray(ds.attrs["add_offset"]).flat[0])
    if convert_kelvin:
        u = attr_str(ds, "units").strip().lower()
        if u in ("k", "kelvin", "degk"):
            x = x - 273.15
    return x


def precompute_weights(lat, lon, valid2d):
    """Precompute index lists & normalized cos(lat) weights for fast matrix-free reductions."""
    w = np.where(valid2d & np.isfinite(lat) & np.isfinite(lon),
                 np.cos(np.deg2rad(np.clip(lat, -90, 90))), 0.0)
    # boxes
    box_info = {}
    for bn in BOX_NAMES:
        m = box_mask(lat, lon, BOXES[bn]) & (w > 0)
        iy, ix = np.where(m)
        ww = w[iy, ix]
        box_info[bn] = (iy, ix, ww)
    # tp 2.5x2.5 grid mapping via bincount (fast!)
    tpy, tpx = np.where((lat >= TP_LAT_EDGES[0]) & (lat < TP_LAT_EDGES[-1]) &
                        (lon >= TP_LON_EDGES[0]) & (lon < TP_LON_EDGES[-1]) & (w > 0))
    tp_j = np.clip(np.searchsorted(TP_LAT_EDGES, lat[tpy, tpx], side="right") - 1, 0, len(TP_LATS) - 1)
    tp_i = np.clip(np.searchsorted(TP_LON_EDGES, lon[tpy, tpx], side="right") - 1, 0, len(TP_LONS) - 1)
    tp_flat = tp_j * len(TP_LONS) + tp_i
    tp_w = w[tpy, tpx]
    # eq 5deg lon profile
    eqy, eqx = np.where((lat >= -5.0) & (lat < 5.0) &
                        (lon >= EQ_LON_EDGES[0]) & (lon < EQ_LON_EDGES[-1]) & (w > 0))
    eq_i = np.clip(np.searchsorted(EQ_LON_EDGES, lon[eqy, eqx], side="right") - 1, 0, len(EQ_LONS) - 1)
    eq_w = w[eqy, eqx]
    # zm 5deg lat profile
    zmy, zmx = np.where((lat >= ZM_LAT_EDGES[0]) & (lat < ZM_LAT_EDGES[-1]) & (w > 0))
    zm_j = np.clip(np.searchsorted(ZM_LAT_EDGES, lat[zmy, zmx], side="right") - 1, 0, len(ZM_LATS) - 1)
    zm_w = w[zmy, zmx]
    return box_info, (tpy, tpx, tp_flat, tp_w), (eqy, eqx, eq_i, eq_w), (zmy, zmx, zm_j, zm_w)


def weighted_bincount_2d(data_t, iy, ix, bins, w, nbins):
    """data_t: (nt, ny, nx). Returns (nt, nbins) weighted mean ignoring NaNs."""
    nt = data_t.shape[0]
    vals = data_t[:, iy, ix]  # (nt, M)
    good = np.isfinite(vals)
    v0 = np.where(good, vals, 0.0)
    out = np.full((nt, nbins), np.nan, dtype=np.float32)
    # Use vectorized bincount per timestep (fast for M ~ 1e4, nt ~ 1200)
    for t in range(nt):
        wt = w * good[t]
        den = np.bincount(bins, weights=wt, minlength=nbins)
        num = np.bincount(bins, weights=wt * v0[t], minlength=nbins)
        ok = den > 0
        out[t, ok] = num[ok] / den[ok]
    return out


def extract_surface_var_file(fn, varname, land_mask_2d=None, is_temp=False):
    with h5py.File(fn, "r") as h:
        ds = h[varname]
        lat, lon = load_2d_coords(h)
        t_raw = h["time"][:]
        t_units = attr_str(h["time"], "units")
        t_cal = attr_str(h["time"], "calendar")
        tyr = decode_time_ym(t_raw, t_units, t_cal, os.path.basename(fn))
        nt = len(tyr)
        # Process in chunks of 120 timesteps to keep RAM tiny
        first = clean_field(ds[0:1], ds, convert_kelvin=is_temp)[0]
        valid2d = np.isfinite(first)
        if land_mask_2d is not None:
            valid2d = valid2d & land_mask_2d
        box_info, tp_info, eq_info, zm_info = precompute_weights(lat, lon, valid2d)

        boxes = {bn: np.full(nt, np.nan, dtype=np.float32) for bn in BOX_NAMES}
        tp = np.full((nt, len(TP_LATS), len(TP_LONS)), np.nan, dtype=np.float32)
        eq = np.full((nt, len(EQ_LONS)), np.nan, dtype=np.float32)
        zm = np.full((nt, len(ZM_LATS)), np.nan, dtype=np.float32)

        tpy, tpx, tp_flat, tp_w = tp_info
        eqy, eqx, eq_i, eq_w = eq_info
        zmy, zmx, zm_j, zm_w = zm_info

        step = 120
        for s in range(0, nt, step):
            e = min(nt, s + step)
            chunk = clean_field(ds[s:e], ds, convert_kelvin=is_temp)
            for bn in BOX_NAMES:
                iy, ix, ww = box_info[bn]
                if len(ww) == 0:
                    continue
                vals = chunk[:, iy, ix]
                good = np.isfinite(vals)
                wmat = good * ww[None, :]
                den = wmat.sum(axis=1)
                num = np.where(good, vals, 0.0) @ ww
                ok = den > 0
                boxes[bn][s:e] = np.where(ok, num / np.where(ok, den, 1.0), np.nan)
            tp_c = weighted_bincount_2d(chunk, tpy, tpx, tp_flat, tp_w, len(TP_LATS) * len(TP_LONS))
            tp[s:e] = tp_c.reshape(e - s, len(TP_LATS), len(TP_LONS))
            eq[s:e] = weighted_bincount_2d(chunk, eqy, eqx, eq_i, eq_w, len(EQ_LONS))
            zm[s:e] = weighted_bincount_2d(chunk, zmy, zmx, zm_j, zm_w, len(ZM_LATS))
        units_out = "degC" if is_temp else attr_str(ds, "units")
    return dict(time_yr=tyr, units=units_out, boxes=boxes, tp=tp, eq=eq, zm=zm)


def extract_msftyz_file(fn):
    with h5py.File(fn, "r") as h:
        ds = h["msftyz"]
        lev_key = "lev" if "lev" in h else "olevel"
        lev = np.array(h[lev_key][:], dtype=np.float64)
        rlat = np.array(h["rlat"][:], dtype=np.float64)
        sectors = []
        if "sector" in h:
            for row in h["sector"][:]:
                sectors.append(b"".join(row).decode(errors="ignore").strip("\x00 ").lower())
        atl_idx = next((i for i, s in enumerate(sectors) if "atlantic" in s), 0)
        t_raw = h["time"][:]
        tyr = decode_time_ym(t_raw, attr_str(h["time"], "units"), attr_str(h["time"], "calendar"), os.path.basename(fn))
        nt = len(tyr)
        dmask = (lev >= 500.0) & (lev <= 2500.0)
        lmask20_50 = (rlat >= 20.0) & (rlat <= 50.0)
        # latitude indices for linear interp
        def interp_indices(target):
            j1 = np.searchsorted(rlat, target)
            j1 = int(np.clip(j1, 1, len(rlat) - 1))
            j0 = j1 - 1
            f = (target - rlat[j0]) / (rlat[j1] - rlat[j0]) if rlat[j1] != rlat[j0] else 0.0
            return j0, j1, float(np.clip(f, 0.0, 1.0))

        targets = {"26p5N": 26.5, "35N": 35.0, "45N": 45.0}
        tidx = {k: interp_indices(v) for k, v in targets.items()}
        out = {k: np.full(nt, np.nan, dtype=np.float32) for k in targets}
        out["max_20_50N"] = np.full(nt, np.nan, dtype=np.float32)
        out["depth_26p5N"] = np.full(nt, np.nan, dtype=np.float32)
        # Also keep Atlantic streamfunction sum for mean
        psi_sum = np.zeros((len(lev), len(rlat)), dtype=np.float64)
        psi_cnt = np.zeros((len(lev), len(rlat)), dtype=np.int64)
        psi_first20 = np.zeros((len(lev), len(rlat)), dtype=np.float64)
        psi_last20 = np.zeros((len(lev), len(rlat)), dtype=np.float64)
        c_first = np.zeros((len(lev), len(rlat)), dtype=np.int64)
        c_last = np.zeros((len(lev), len(rlat)), dtype=np.int64)

        step = 60
        for s in range(0, nt, step):
            e = min(nt, s + step)
            arr = clean_field(ds[s:e, atl_idx, :, :], ds, convert_kelvin=False) / RHO0 / 1e6  # Sv
            for k, (j0, j1, f) in tidx.items():
                prof = (1.0 - f) * arr[:, :, j0] + f * arr[:, :, j1]
                sub = prof[:, dmask]
                valid = np.any(np.isfinite(sub), axis=1)
                if np.any(valid):
                    out[k][s:e][valid] = np.nanmax(sub[valid], axis=1)
                    if k == "26p5N":
                        # depth of maximum
                        idxmax = np.nanargmax(np.where(np.isfinite(sub[valid]), sub[valid], -1e9), axis=1)
                        out["depth_26p5N"][s:e][valid] = lev[dmask][idxmax]
            sub20 = arr[:, dmask, :][:, :, lmask20_50]
            sub20r = sub20.reshape(e - s, -1)
            v20 = np.any(np.isfinite(sub20r), axis=1)
            if np.any(v20):
                out["max_20_50N"][s:e][v20] = np.nanmax(sub20r[v20], axis=1)
            good = np.isfinite(arr)
            a0 = np.where(good, arr, 0.0)
            psi_sum += a0.sum(axis=0)
            psi_cnt += good.sum(axis=0)
            if s < 240:
                hi = min(e, 240) - s
                psi_first20 += a0[:hi].sum(axis=0)
                c_first += good[:hi].sum(axis=0)
            if e > max(0, nt - 240):
                lo = max(0, nt - 240 - s)
                psi_last20 += a0[lo:].sum(axis=0)
                c_last += good[lo:].sum(axis=0)

        out["time_yr"] = tyr
        out["lev"] = lev
        out["rlat"] = rlat
        out["psi_sum"] = psi_sum
        out["psi_cnt"] = psi_cnt
        out["psi_first20"] = psi_first20
        out["c_first"] = c_first
        out["psi_last20"] = psi_last20
        out["c_last"] = c_last
        out["sector"] = sectors[atl_idx] if sectors else "idx0"
    return out


def extract_thetao_file(fn):
    """Extract equatorial Pacific [-5, 5] meridional mean (nt, nlev<=700m, 33 lon bins) + D20."""
    with h5py.File(fn, "r") as h:
        ds = h["thetao"]
        lat, lon = load_2d_coords(h)
        lev_key = "lev" if "lev" in h else "olevel"
        lev = np.array(h[lev_key][:], dtype=np.float64)
        lmask = lev <= 700.0
        lev_sub = lev[lmask]
        tyr = decode_time_ym(h["time"][:], attr_str(h["time"], "units"), attr_str(h["time"], "calendar"), os.path.basename(fn))
        nt = len(tyr)
        w = np.where(np.isfinite(lat) & np.isfinite(lon), np.cos(np.deg2rad(np.clip(lat, -90, 90))), 0.0)
        eqy, eqx = np.where((lat >= -5.0) & (lat < 5.0) &
                            (lon >= EQ_LON_EDGES[0]) & (lon < EQ_LON_EDGES[-1]) & (w > 0))
        eq_i = np.clip(np.searchsorted(EQ_LON_EDGES, lon[eqy, eqx], side="right") - 1, 0, len(EQ_LONS) - 1)
        eq_w = w[eqy, eqx]
        sec = np.full((nt, len(lev_sub), len(EQ_LONS)), np.nan, dtype=np.float32)
        for t in range(nt):
            arr = clean_field(ds[t, lmask, :, :], ds, convert_kelvin=True)
            sec[t] = weighted_bincount_2d(arr, eqy, eqx, eq_i, eq_w, len(EQ_LONS))
        # Compute D20 (20C isotherm depth) per (t, lon_bin)
        d20 = np.full((nt, len(EQ_LONS)), np.nan, dtype=np.float32)
        for t in range(nt):
            for j in range(len(EQ_LONS)):
                prof = sec[t, :, j]
                ok = np.isfinite(prof)
                if ok.sum() < 2:
                    continue
                p, z = prof[ok], lev_sub[ok]
                # find first crossing below 20C
                for k in range(len(p) - 1):
                    if p[k] >= 20.0 and p[k + 1] < 20.0:
                        d20[t, j] = z[k] + (20.0 - p[k]) / (p[k + 1] - p[k]) * (z[k + 1] - z[k])
                        break
    return dict(time_yr=tyr, lev=lev_sub, eq_lons=EQ_LONS, sec=sec, d20=d20)


def save_npz_lzma(path, **arrs):
    """Write a standard .npz archive using ZIP_LZMA (natively readable by np.load)."""
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_LZMA) as zf:
        for k, v in arrs.items():
            buf = io.BytesIO()
            np.save(buf, np.asarray(v), allow_pickle=False)
            zf.writestr(k + ".npy", buf.getvalue())


def encode_tp_svd(tp, tp_lats, rank=40, max_q=8191.0):
    """Compact 3D tropical Pacific SST array (nt, ny, nx) via exact 12-month climatology,
    per-cell linear trend, and top `rank` sqrt(cos(lat))-weighted SVD modes (int16-quantized),
    preserving exact total weighted anomaly sum-of-squares `tp_total_ss` for EOF variance fractions.
    """
    n = (tp.shape[0] // 12) * 12
    a = np.asarray(tp[:n], dtype=np.float64)
    ny, nx = a.shape[1], a.shape[2]
    a2 = a.reshape(-1, 12, ny, nx)
    clim = np.full((12, ny, nx), np.nan, dtype=np.float64)
    for m in range(12):
        subm = a2[:, m]
        ok = np.any(np.isfinite(subm), axis=0)
        if ok.any():
            clim[m, ok] = np.nanmean(subm[:, ok], axis=0)
    anom = (a2 - clim).reshape(n, ny, nx)
    t = np.arange(n, dtype=np.float64)
    t = t - t.mean()
    denom = np.sum(t * t)
    flat = anom.reshape(n, -1)
    valid = np.all(np.isfinite(flat), axis=0)
    slope = np.zeros(ny * nx, dtype=np.float64)
    if valid.any():
        slope[valid] = (t @ flat[:, valid]) / denom
        flat[:, valid] -= np.outer(t, slope[valid])
    w = np.sqrt(np.cos(np.deg2rad(tp_lats)))[:, None] * np.ones((1, nx))
    w_flat = w.ravel()[valid]
    X = flat[:, valid] * w_flat[None, :]
    x_mean = X.mean(axis=0)
    U, S, Vt = np.linalg.svd(X - x_mean[None, :], full_matrices=False)
    total_ss = float(np.sum(S ** 2))
    r = min(rank, len(S))
    Us = U[:, :r] * S[:r]
    peak = float(np.max(np.abs(Us))) if Us.size else 0.0
    gscale = (peak / max_q) if peak > 0 else 1.0
    Us_q = np.ascontiguousarray(np.rint(Us.T / gscale).astype(np.int16))
    Vt_q = np.ascontiguousarray(np.rint(Vt[:r] * 32767.0).astype(np.int16))
    return dict(
        tp_clim=clim.astype(np.float32),
        tp_slope=slope.reshape(ny, nx).astype(np.float32),
        tp_valid=valid.reshape(ny, nx),
        tp_xmean=x_mean.astype(np.float32),
        tp_Us_q=Us_q,
        tp_Us_scale=np.float64(gscale),
        tp_Vt_q=Vt_q,
        tp_Vt_scale=np.float64(1.0 / 32767.0),
        tp_total_ss=np.float64(total_ss),
    )


def process_key(key, files, mm_ocean_mask=None):
    out_path = os.path.join(EXT_DIR, key.replace("/", "__") + ".npz")
    if os.path.exists(out_path):
        print(f"[SKIP] {key} already extracted -> {os.path.basename(out_path)}", flush=True)
        return out_path
    mod, exp, var = key.split("/")
    if var in ("sftlf", "tos_chk"):
        return None
    t0 = time.time()
    parts = []
    for fi, finfo in enumerate(files):
        raw_path = os.path.join(RAW_DIR, finfo["name"])
        download_file(finfo["url"], raw_path, finfo["size"])
        try:
            if var == "msftyz":
                parts.append(extract_msftyz_file(raw_path))
            elif var == "thetao":
                parts.append(extract_thetao_file(raw_path))
            else:
                is_temp = var in ("tos", "ts")
                lm = mm_ocean_mask if (mod == "MM" and var == "ts") else None
                parts.append(extract_surface_var_file(raw_path, var, land_mask_2d=lm, is_temp=is_temp))
        finally:
            if os.path.exists(raw_path):
                os.remove(raw_path)

    # Concatenate and sort strictly by time
    time_yr = np.concatenate([p["time_yr"] for p in parts])
    order = np.argsort(time_yr)
    # deduplicate if overlapping file endpoints exist
    keep = np.ones(len(order), dtype=bool)
    for idx in range(1, len(order)):
        if abs(time_yr[order[idx]] - time_yr[order[idx - 1]]) < 1e-4:
            keep[idx] = False
    order = order[keep]
    time_yr = time_yr[order]

    save = {"time_yr": time_yr.astype(np.float64)}
    if var == "msftyz":
        for k in ("26p5N", "35N", "45N", "max_20_50N", "depth_26p5N"):
            save[k] = np.concatenate([p[k] for p in parts])[order]
        save["lev"] = parts[0]["lev"]
        save["rlat"] = parts[0]["rlat"]
        psi_sum = sum(p["psi_sum"] for p in parts)
        psi_cnt = sum(p["psi_cnt"] for p in parts)
        save["psi_mean"] = np.where(psi_cnt > 0, psi_sum / np.where(psi_cnt > 0, psi_cnt, 1), np.nan).astype(np.float16)
        save["psi_first20"] = np.where(parts[0]["c_first"] > 0, parts[0]["psi_first20"] / np.where(parts[0]["c_first"] > 0, parts[0]["c_first"], 1), np.nan).astype(np.float16)
        save["psi_last20"] = np.where(parts[-1]["c_last"] > 0, parts[-1]["psi_last20"] / np.where(parts[-1]["c_last"] > 0, parts[-1]["c_last"], 1), np.nan).astype(np.float16)
        save["rho0"] = np.float64(RHO0)
        save["sector"] = np.array(parts[0]["sector"])
    elif var == "thetao":
        save["lev"] = parts[0]["lev"]
        save["eq_lons"] = parts[0]["eq_lons"]
        save["sec"] = np.concatenate([p["sec"] for p in parts], axis=0)[order]
        save["d20"] = np.concatenate([p["d20"] for p in parts], axis=0)[order]
    else:
        save["units"] = np.array(parts[0]["units"])
        save["tp_lats"] = TP_LATS
        save["tp_lons"] = TP_LONS
        save["eq_lons"] = EQ_LONS
        save["zm_lats"] = ZM_LATS
        save["box_names"] = np.array(BOX_NAMES)
        for bn in BOX_NAMES:
            save[f"box_{bn}"] = np.concatenate([p["boxes"][bn] for p in parts])[order]
        tp_full = np.concatenate([p["tp"] for p in parts], axis=0)[order]
        eq_full = np.concatenate([p["eq"] for p in parts], axis=0)[order]
        zm_full = np.concatenate([p["zm"] for p in parts], axis=0)[order]
        if var in ("tos", "ts"):
            # Compact 15S-15N, 120E-280E grid via rank-40 weighted SVD (exact climatology, trend,
            # and tp_total_ss) while keeping all 17 box_* and eq arrays at full float32 precision.
            lm = np.abs(TP_LATS) <= 15.0
            lonm = (TP_LONS >= 120.0) & (TP_LONS <= 280.0)
            tp_lats_sub = TP_LATS[lm]
            save["tp_lats"] = tp_lats_sub
            save["tp_lons"] = TP_LONS[lonm]
            save.update(encode_tp_svd(tp_full[:, lm, :][:, :, lonm], tp_lats_sub, rank=40, max_q=8191.0))
            save["eq"] = eq_full
        elif var == "pr":
            pm_lat = (TP_LATS >= -15.0) & (TP_LATS <= 15.0)
            pm_lon = (TP_LONS >= 140.0) & (TP_LONS <= 260.0)
            save["zm"] = zm_full
            save["pac_pr_lat"] = np.nanmean(tp_full[:, pm_lat, :][:, :, pm_lon], axis=2).astype(np.float32)
            save["pac_lats"] = TP_LATS[pm_lat]

    save_npz_lzma(out_path, **save)
    sz_mb = sum(f["size"] for f in files) / 1e6
    out_mb = os.path.getsize(out_path) / 1e6
    print(f"[DONE] {key:22s}: {len(time_yr):4d} steps ({time_yr[0]:.1f}-{time_yr[-1]:.1f}), raw={sz_mb:.0f}MB -> npz={out_mb:.2f}MB in {time.time()-t0:.1f}s", flush=True)
    return out_path


def main():
    global RAW_DIR, EXT_DIR, MANIFEST_PATH
    ap = argparse.ArgumentParser(description="Stream-download and extract CEDA NAHosMIP + piControl .npz files.")
    ap.add_argument("--manifest", default=MANIFEST_PATH)
    ap.add_argument("--out-dir", default=EXT_DIR)
    ap.add_argument("--raw-dir", default=RAW_DIR)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("keys", nargs="*", help="Optional subset of manifest keys to extract.")
    args = ap.parse_args()
    MANIFEST_PATH = args.manifest
    EXT_DIR = args.out_dir
    RAW_DIR = args.raw_dir
    os.makedirs(EXT_DIR, exist_ok=True)
    raw_dir_existed = os.path.exists(RAW_DIR)

    with open(MANIFEST_PATH) as f:
        manifest = json.load(f)
    sel = set(args.keys) if args.keys else None

    # 1. Fetch MM sftlf first for exact ocean mask (strictly sftlf <= 1.0% land)
    mm_ocean_mask = None
    if "MM/fx/sftlf" in manifest:
        sftlf_npz = os.path.join(EXT_DIR, "MM__fx__sftlf.npz")
        if os.path.exists(sftlf_npz):
            d_sf = np.load(sftlf_npz)
            mm_ocean_mask = np.asarray(d_sf["pure_ocean_mask"], dtype=bool)
            print(f"[MASK] MM sftlf loaded from cache: shape={mm_ocean_mask.shape}, pure-ocean frac={mm_ocean_mask.mean():.3f}", flush=True)
        else:
            os.makedirs(RAW_DIR, exist_ok=True)
            fi = manifest["MM/fx/sftlf"][0]
            sp = os.path.join(RAW_DIR, fi["name"])
            download_file(fi["url"], sp, fi["size"])
            try:
                with h5py.File(sp, "r") as h:
                    sftlf = np.array(h["sftlf"][:], dtype=np.float64)
                    lat, lon = load_2d_coords(h)
                    thr = 1.0 if np.nanmax(sftlf) > 1.5 else 0.01
                    mm_ocean_mask = sftlf <= thr
                save_npz_lzma(sftlf_npz, sftlf=sftlf.astype(np.float32), lat=lat.astype(np.float32),
                              lon=lon.astype(np.float32), pure_ocean_mask=mm_ocean_mask, thr=np.float64(thr))
            finally:
                if os.path.exists(sp):
                    os.remove(sp)
            print(f"[MASK] MM sftlf loaded & saved: shape={sftlf.shape}, max={np.nanmax(sftlf):.2f}, thr={thr}, pure-ocean frac={mm_ocean_mask.mean():.3f}", flush=True)

    # 2. Check MM/u03-hos/tos_chk only when requested or missing
    if "MM/u03-hos/tos_chk" in manifest and (not sel or "MM/u03-hos/tos_chk" in sel):
        fi = manifest["MM/u03-hos/tos_chk"][0]
        tp = os.path.join(RAW_DIR, fi["name"])
        chk_out = os.path.join(EXT_DIR, "MM__u03-hos__tos_chk.npz")
        if not os.path.exists(chk_out):
            os.makedirs(RAW_DIR, exist_ok=True)
            download_file(fi["url"], tp, fi["size"])
            try:
                p = extract_surface_var_file(tp, "tos", is_temp=True)
                save_npz_lzma(chk_out, time_yr=p["time_yr"], tp_lats=TP_LATS, tp_lons=TP_LONS,
                              tp=p["tp"], **{f"box_{bn}": p["boxes"][bn] for bn in BOX_NAMES})
            finally:
                if os.path.exists(tp):
                    os.remove(tp)
            print(f"[CHK] MM tos_chk extracted: {len(p['time_yr'])} months", flush=True)

    tasks = [(k, v) for k, v in manifest.items() if (not sel or k in sel) and k not in ("MM/fx/sftlf", "MM/u03-hos/tos_chk")]
    need_download = any(not os.path.exists(os.path.join(EXT_DIR, k.replace("/", "__") + ".npz")) for k, _ in tasks)
    if need_download:
        os.makedirs(RAW_DIR, exist_ok=True)
    failures = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.workers)) as ex:
        futs = {ex.submit(process_key, k, v, mm_ocean_mask): k for k, v in tasks}
        for fut in concurrent.futures.as_completed(futs):
            k = futs[fut]
            try:
                fut.result()
            except Exception as e:
                failures.append((k, str(e)))
                print(f"[FAIL] {k}: {e}", flush=True)
                traceback.print_exc()
    if not raw_dir_existed and os.path.isdir(RAW_DIR) and not os.listdir(RAW_DIR):
        os.rmdir(RAW_DIR)
    if failures:
        print(f"[ERROR] {len(failures)} key(s) failed: {[k for k, _ in failures]}", file=sys.stderr, flush=True)
        sys.exit(1)


if __name__ == "__main__":
    main()

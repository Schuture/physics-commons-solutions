#!/usr/bin/env python3
"""
Fetch and extract compact tropical-Pacific ocean-atmosphere arrays for PC-005893:
  1. NCEP GODAS (1980-2025, 46 yr):
     - 3D equatorial (7S-7N, 120E-290E) POT (0-300m), UOGRD/VOGRD/DZDT (0-140m) from IRI Data Library
     - 2D tropical Pacific (20S-20N, 120E-290E) POT(5m) from IRI + thflx, uflx, sshg, dbss_obml from NOAA PSL
  2. SODA v2.2.4 (1958-2008, 51 yr):
     - 3D equatorial (7S-7N, 120E-290E) temp (0-300m), u/v/w (0-150m) from IRI Data Library
     - 2D tropical Pacific (20S-20N, 120E-290E) temp(5m), ssh, taux from IRI Data Library
  3. NCEP/NCAR Reanalysis 1 surface heat fluxes (1948-2025): nswrs, nlwrs, shtfl, lhtfl from NOAA PSL
     (for SODA Q_net, cross-calibrated directly against GODAS thflx over 1980-2025)
  4. Reusable 4-dataset observational SST indices copied from submission/PC-005894/data/obs_monthly_indices.csv

Computes exact native-grid 3D-integrated 9-term mixed-layer heat budget components
(both fixed H=50m and variable MLD) on-the-fly, saves compact offline archives in
submission/PC-005893/data/, and removes all temporary raw downloads.
"""
import io
import json
import os
import shutil
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import h5py
import numpy as np
import requests
from scipy.io import netcdf_file

OUT_DIR = "submission/PC-005893/data"
TMP_DIR = ".tmp/PC-005893"
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(TMP_DIR, exist_ok=True)

R_EARTH = 6.371e6
RHO0_CP = 1025.0 * 3990.0  # J m^-3 K^-1 (4.08975e6)
SEC_PER_MON = 30.4375 * 86400.0  # 2.6298e6 s/month

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "PC-005893-Research/1.0"})


def fetch_bytes(url, timeout=90, retries=3):
    last_err = None
    for attempt in range(retries):
        try:
            r = SESSION.get(url, timeout=timeout)
            r.raise_for_status()
            return r.content
        except Exception as e:
            last_err = e
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed fetching {url}: {last_err}")


def read_nc3_bytes(raw_bytes, varname):
    with netcdf_file(io.BytesIO(raw_bytes), "r", mmap=False) as nc:
        arr = np.array(nc.variables[varname].data, dtype=np.float32)
        coords = {k: np.array(nc.variables[k].data, dtype=np.float64) for k in nc.variables if k != varname}
    # Mask fill values
    arr[(~np.isfinite(arr)) | (np.abs(arr) > 1e10)] = np.nan
    return arr, coords


def compute_h20(T_3d, z_arr):
    """Linearly interpolate 20 degC isotherm depth h20 (m) from T_3d (nt, nz, ny, nx) in degC."""
    nt, nz, ny, nx = T_3d.shape
    h20 = np.full((nt, ny, nx), np.nan, dtype=np.float32)
    for k in range(nz - 1):
        t0 = T_3d[:, k]
        t1 = T_3d[:, k + 1]
        cross = np.isnan(h20) & (t0 >= 20.0) & (t1 < 20.0)
        if np.any(cross):
            frac = (t0[cross] - 20.0) / np.maximum(t0[cross] - t1[cross], 1e-6)
            h20[cross] = z_arr[k] + frac * (z_arr[k + 1] - z_arr[k])
    # Surface cooler than 20C -> h20 = 0; bottom warmer than 20C -> h20 = z[-1]
    surf_cold = np.isnan(h20) & np.isfinite(T_3d[:, 0]) & (T_3d[:, 0] < 20.0)
    h20[surf_cold] = 0.0
    bot_warm = np.isnan(h20) & np.isfinite(T_3d[:, -1]) & (T_3d[:, -1] >= 20.0)
    h20[bot_warm] = z_arr[-1]
    return h20


def compute_mld_dT(T_3d, z_arr, dT=0.5):
    """Compute MLD where T(z) drops by dT below surface T(z[0])."""
    nt, nz, ny, nx = T_3d.shape
    mld = np.full((nt, ny, nx), np.nan, dtype=np.float32)
    tsurf = T_3d[:, 0]
    thresh = tsurf - dT
    for k in range(nz - 1):
        t0 = T_3d[:, k]
        t1 = T_3d[:, k + 1]
        cross = np.isnan(mld) & np.isfinite(t0) & np.isfinite(t1) & (t0 >= thresh) & (t1 < thresh)
        if np.any(cross):
            frac = (t0[cross] - thresh[cross]) / np.maximum(t0[cross] - t1[cross], 1e-6)
            mld[cross] = z_arr[k] + frac * (z_arr[k + 1] - z_arr[k])
    still = np.isnan(mld) & np.isfinite(tsurf)
    mld[still] = z_arr[-1]
    return np.clip(mld, 15.0, 140.0)


def interp_2d_to_grid(field, lat_src, lon_src, lat_dst, lon_dst):
    """Fast bilinear interpolation from regular (lat_src, lon_src) to (lat_dst, lon_dst) for (..., ny, nx)."""
    # Ensure increasing coords
    if lat_src[0] > lat_src[-1]:
        lat_src = lat_src[::-1]
        field = field[..., ::-1, :]
    # Index weights along lat
    iy = np.clip(np.searchsorted(lat_src, lat_dst) - 1, 0, len(lat_src) - 2)
    wy = np.clip((lat_dst - lat_src[iy]) / np.maximum(lat_src[iy + 1] - lat_src[iy], 1e-12), 0.0, 1.0)
    ix = np.clip(np.searchsorted(lon_src, lon_dst) - 1, 0, len(lon_src) - 2)
    wx = np.clip((lon_dst - lon_src[ix]) / np.maximum(lon_src[ix + 1] - lon_src[ix], 1e-12), 0.0, 1.0)

    # Bilinear
    f00 = field[..., iy[:, None], ix[None, :]]
    f01 = field[..., iy[:, None], (ix + 1)[None, :]]
    f10 = field[..., (iy + 1)[:, None], ix[None, :]]
    f11 = field[..., (iy + 1)[:, None], (ix + 1)[None, :]]
    w00 = (1.0 - wy)[:, None] * (1.0 - wx)[None, :]
    w01 = (1.0 - wy)[:, None] * wx[None, :]
    w10 = wy[:, None] * (1.0 - wx)[None, :]
    w11 = wy[:, None] * wx[None, :]

    # NaN-aware weighted average
    num = np.zeros_like(f00, dtype=np.float64)
    den = np.zeros_like(f00, dtype=np.float64)
    for f, w in ((f00, w00), (f01, w01), (f10, w10), (f11, w11)):
        ok = np.isfinite(f)
        num += np.where(ok, f * w, 0.0)
        den += np.where(ok, w, 0.0)
    out = np.where(den > 0.5, num / np.maximum(den, 1e-12), np.nan)
    return out.astype(np.float32)


def compute_9term_budget_native(T3, u3, v3, w3, zT, zW, lat, lon, qnet, mld_field, H_fixed=50.0):
    """
    Compute exact 3D-integrated 9-term mixed-layer temperature budget (degC / month)
    on native grid for:
      (a) Fixed H = 50 m (exact vertical layer integration across 0..50m)
      (b) Spatially-varying climatological MLD H_clim(y,x)
      (c) Time-varying MLD H(t,y,x)
    Returns monthly box averages (Nino4, Nino3, Nino3.4, CP_core, EP_core) AND
    equatorial (5S-5N) longitude-resolved Hovmoller arrays for every term!
    """
    nt, nz, ny, nx = T3.shape
    assert nt % 12 == 0
    # Cell thickness dz for T levels (positive downward)
    edges = np.zeros(nz + 1, dtype=np.float64)
    edges[0] = 0.0
    for k in range(nz - 1):
        edges[k + 1] = 0.5 * (zT[k] + zT[k + 1])
    edges[nz] = zT[-1] + 0.5 * (zT[-1] - zT[-2])
    dz_layer = np.diff(edges)  # (nz,)

    # Weights for fixed H_fixed (exact fractional overlap of each cell with [0, H_fixed])
    w_fix = np.clip(np.minimum(edges[1:], H_fixed) - edges[:-1], 0.0, None)
    w_fix = (w_fix / np.sum(w_fix)).astype(np.float32)  # sums to 1

    # Helper: horizontal gradients on sphere (d/dx, d/dy in m^-1)
    # T3 shape (nt, nz_sub, ny, nx)
    dlat_rad = np.deg2rad(np.gradient(lat))[:, None]  # (ny, 1)
    dlon_rad = np.deg2rad(np.gradient(lon))[None, :]  # (1, nx)
    coslat = np.cos(np.deg2rad(lat))[:, None]
    dy_m = (R_EARTH * dlat_rad).astype(np.float32)
    dx_m = (R_EARTH * coslat * dlon_rad).astype(np.float32)

    # Restrict vertical layers to top layers needed for H_fixed and max MLD (up to ~140m)
    k_max_fix = int(np.where(w_fix > 0)[0][-1]) + 1
    # Need one layer below k_max_fix for dT/dz at base
    k_use = min(nz, max(k_max_fix + 2, int(np.searchsorted(zT, 145.0)) + 1))

    # Build vertical temperature gradient dT/dz_up (positive when warmer at top than bottom)
    # Note: z increases downward, so dT/dz_up = -dT/dz_down = (T[k-1] - T[k+1]) / (z[k+1] - z[k-1])
    # And vertical velocity w_up > 0 is upward, so -w_up * dT/dz_up = +w_up * dT/dz_down < 0 when upwelling!
    # Interpolate w3 (defined on zW) onto zT[:k_use] AND onto base of 50m
    w_on_T = np.zeros((nt, k_use, ny, nx), dtype=np.float32)
    for k in range(k_use):
        zk = zT[k]
        if zk <= zW[0]:
            # Linear from w(0)=0 to w(zW[0])
            w_on_T[:, k] = w3[:, 0] * (zk / max(zW[0], 1e-6))
        elif zk >= zW[-1]:
            w_on_T[:, k] = w3[:, -1]
        else:
            j = int(np.searchsorted(zW, zk) - 1)
            f = (zk - zW[j]) / max(zW[j + 1] - zW[j], 1e-6)
            w_on_T[:, k] = (1.0 - f) * w3[:, j] + f * w3[:, j + 1]

    # Exact finite-volume dT/dz_up at each T-level k:
    # At k=0 (surface), w=0 at z=0 and w=w_face at edges[1], so average vertical advection in cell k
    # is accurately computed using cell-face fluxes OR centered dT/dz_up!
    # Use exact centered dT/dz_up for k=1..k_use-2 and one-sided at k=0 (surface-to-below):
    dTdz_up = np.zeros((nt, k_use, ny, nx), dtype=np.float32)
    dTdz_up[:, 0] = (T3[:, 0] - T3[:, 1]) / max(zT[1] - zT[0], 1e-6)
    for k in range(1, k_use - 1):
        dTdz_up[:, k] = (T3[:, k - 1] - T3[:, k + 1]) / max(zT[k + 1] - zT[k - 1], 1e-6)
    dTdz_up[:, k_use - 1] = (T3[:, k_use - 2] - T3[:, k_use - 1]) / max(zT[k_use - 1] - zT[k_use - 2], 1e-6)

    # Also compute horizontal gradients of T3[:, :k_use]
    dTdx = np.gradient(T3[:, :k_use], axis=3) / dx_m[None, None, :, :]
    dTdy = np.gradient(T3[:, :k_use], axis=2) / dy_m[None, None, :, :]

    # Monthly climatology & anomaly decomposition for 3D fields (nt, k_use, ny, nx)
    def clim_anom(arr):
        sh = arr.shape
        r = arr.reshape(nt // 12, 12, *sh[1:])
        clim = np.nanmean(r, axis=0)  # (12, ...)
        anom = r - clim[None, ...]
        return np.tile(clim, (nt // 12,) + (1,) * (len(sh) - 1)).astype(np.float32), anom.reshape(sh).astype(np.float32)

    u_use = u3[:, :k_use]
    v_use = v3[:, :k_use]
    T_use = T3[:, :k_use]

    u_bar, u_p = clim_anom(u_use)
    v_bar, v_p = clim_anom(v_use)
    w_bar, w_p = clim_anom(w_on_T)
    dTdx_bar, dTdx_p = clim_anom(dTdx)
    dTdy_bar, dTdy_p = clim_anom(dTdy)
    dTdz_bar, dTdz_p = clim_anom(dTdz_up)

    # Exact 3D terms at each depth level (in degC / month)
    # Subtract monthly climatology from nonlinear terms so anomaly budget has exact zero seasonal mean!
    def anom_only(arr):
        _, a = clim_anom(arr)
        return a

    def vavg_fixed(arr3d):
        # arr3d: (nt, k_max_fix, ny, nx)
        num = np.nansum(arr3d[:, :k_max_fix] * w_fix[:k_max_fix][None, :, None, None], axis=1)
        den = np.sum(np.isfinite(arr3d[:, :k_max_fix]) * w_fix[:k_max_fix][None, :, None, None], axis=1)
        return np.where(den > 0.5, num / np.maximum(den, 1e-12), np.nan).astype(np.float32)

    # Fixed H=50m exact 3D vertically integrated 9 terms (degC / month)
    T_ml_fix = vavg_fixed(T_use)
    _, T_ml_fix_p = clim_anom(T_ml_fix)
    dTdt_fix = np.full_like(T_ml_fix_p, np.nan)
    dTdt_fix[1:-1] = 0.5 * (T_ml_fix_p[2:] - T_ml_fix_p[:-2])  # degC / month

    terms_fix = {
        "dTdt": dTdt_fix,
        "T_anom": T_ml_fix_p,
        "MA_x": vavg_fixed(-u_bar * dTdx_p) * SEC_PER_MON,
        "ZA": vavg_fixed(-u_p * dTdx_bar) * SEC_PER_MON,
        "NL_x": anom_only(vavg_fixed(-u_p * dTdx_p)) * SEC_PER_MON,
        "MA_y": vavg_fixed(-v_bar * dTdy_p) * SEC_PER_MON,
        "VA": vavg_fixed(-v_p * dTdy_bar) * SEC_PER_MON,
        "NL_y": anom_only(vavg_fixed(-v_p * dTdy_p)) * SEC_PER_MON,
        "TH": vavg_fixed(-w_bar * dTdz_p) * SEC_PER_MON,
        "EK": vavg_fixed(-w_p * dTdz_bar) * SEC_PER_MON,
        "NL_z": anom_only(vavg_fixed(-w_p * dTdz_p)) * SEC_PER_MON,
    }
    if qnet is not None:
        _, q_p = clim_anom(qnet)
        terms_fix["Q_net"] = (q_p / (RHO0_CP * H_fixed)) * SEC_PER_MON
    else:
        terms_fix["Q_net"] = np.full_like(dTdt_fix, np.nan)

    # Also compute bulk vertical advection at z=50m base (-w_50 * (T_ml - T_sub)/H) as cross-check
    # Find w at z=50m and T just below 50m (50-70m)
    j50 = int(np.argmin(np.abs(zW - H_fixed)))
    w50 = w3[:, j50]
    k_below = np.where((zT >= H_fixed) & (zT <= H_fixed + 25.0))[0]
    if len(k_below) == 0:
        k_below = np.array([min(k_max_fix, nz - 1)])
    T_sub50 = np.nanmean(T3[:, k_below], axis=1)
    dT_bulk50 = (T_ml_fix - T_sub50) / H_fixed
    w50_bar, w50_p = clim_anom(w50)
    dTb_bar, dTb_p = clim_anom(dT_bulk50)
    # Upwelling (w50 > 0) cools when T_ml > T_sub50
    terms_fix["TH_bulk"] = (-w50_bar * dTb_p) * SEC_PER_MON
    terms_fix["EK_bulk"] = (-w50_p * dTb_bar) * SEC_PER_MON
    terms_fix["NL_z_bulk"] = anom_only(-w50_p * dTb_p) * SEC_PER_MON

    # Variable MLD sensitivity: both climatological H_clim(y,x) and time-varying H(t,y,x)
    def compute_var_mld_terms(H_arr):
        # H_arr: (nt, ny, nx) clipped to [15, 130] m
        H_c = np.clip(np.where(np.isfinite(H_arr), H_arr, H_fixed), 15.0, 130.0).astype(np.float32)
        # Compute cell weights per (t, k, y, x)
        e_lo = edges[:k_use][None, :, None, None]
        e_hi = edges[1:k_use + 1][None, :, None, None]
        w_k = np.clip(np.minimum(e_hi, H_c[:, None, :, :]) - e_lo, 0.0, None)
        w_sum = np.maximum(np.sum(w_k, axis=1, keepdims=True), 1e-6)
        w_norm = (w_k / w_sum).astype(np.float32)

        def vavg_v(arr3d):
            ok = np.isfinite(arr3d)
            num = np.sum(np.where(ok, arr3d * w_norm, 0.0), axis=1)
            den = np.sum(np.where(ok, w_norm, 0.0), axis=1)
            return np.where(den > 0.5, num / np.maximum(den, 1e-12), np.nan).astype(np.float32)

        Tm = vavg_v(T_use)
        _, Tm_p = clim_anom(Tm)
        dTm = np.full_like(Tm_p, np.nan)
        dTm[1:-1] = 0.5 * (Tm_p[2:] - Tm_p[:-2])
        res = {
            "dTdt": dTm,
            "T_anom": Tm_p,
            "MA_x": vavg_v(-u_bar * dTdx_p) * SEC_PER_MON,
            "ZA": vavg_v(-u_p * dTdx_bar) * SEC_PER_MON,
            "NL_x": anom_only(vavg_v(-u_p * dTdx_p)) * SEC_PER_MON,
            "MA_y": vavg_v(-v_bar * dTdy_p) * SEC_PER_MON,
            "VA": vavg_v(-v_p * dTdy_bar) * SEC_PER_MON,
            "NL_y": anom_only(vavg_v(-v_p * dTdy_p)) * SEC_PER_MON,
            "TH": vavg_v(-w_bar * dTdz_p) * SEC_PER_MON,
            "EK": vavg_v(-w_p * dTdz_bar) * SEC_PER_MON,
            "NL_z": anom_only(vavg_v(-w_p * dTdz_p)) * SEC_PER_MON,
        }
        if qnet is not None:
            q_over_H = qnet / (RHO0_CP * H_c)
            res["Q_net"] = anom_only(q_over_H) * SEC_PER_MON
        else:
            res["Q_net"] = np.full_like(dTm, np.nan)
        return res

    H_clim_bar, _ = clim_anom(mld_field)
    terms_hclim = compute_var_mld_terms(H_clim_bar)
    terms_hvar = compute_var_mld_terms(mld_field)

    # Box definitions (lat_min, lat_max, lon_min, lon_max)
    boxes = {
        "nino4": (-5.0, 5.0, 160.0, 210.0),
        "nino3": (-5.0, 5.0, 210.0, 270.0),
        "nino34": (-5.0, 5.0, 190.0, 240.0),
        "cp_core": (-5.0, 5.0, 160.0, 200.0),
        "ep_core": (-5.0, 5.0, 220.0, 270.0),
        "eq_pac": (-5.0, 5.0, 140.0, 280.0),
    }
    cos_w = np.cos(np.deg2rad(lat))[:, None]

    def box_mean(field_2d, b):
        la0, la1, lo0, lo1 = b
        m = ((lat >= la0) & (lat <= la1))[:, None] & ((lon >= lo0) & (lon <= lo1))[None, :]
        w2 = np.where(m, cos_w, 0.0)[None, :, :]
        ok = np.isfinite(field_2d) & (w2 > 0)
        num = np.sum(np.where(ok, field_2d * w2, 0.0), axis=(1, 2))
        den = np.sum(np.where(ok, w2, 0.0), axis=(1, 2))
        return np.where(den > 0, num / np.maximum(den, 1e-12), np.nan).astype(np.float32)

    out = {}
    for prefix, tdict in (("fix50", terms_fix), ("hclim", terms_hclim), ("hvar", terms_hvar)):
        for bname, bcoords in boxes.items():
            for tname, tarr in tdict.items():
                out[f"{prefix}_{bname}_{tname}"] = box_mean(tarr, bcoords)

    # Also save 5S-5N Hovmoller (nt, nx) for fixed 50m budget terms
    eq_m = (lat >= -5.0) & (lat <= 5.0)
    w_eq = np.cos(np.deg2rad(lat[eq_m]))[None, :, None]
    for tname, tarr in terms_fix.items():
        sub = tarr[:, eq_m, :]
        ok = np.isfinite(sub)
        num = np.sum(np.where(ok, sub * w_eq, 0.0), axis=1)
        den = np.sum(np.where(ok, w_eq, 0.0), axis=1)
        out[f"hov_fix50_{tname}"] = np.where(den > 0, num / np.maximum(den, 1e-12), np.nan).astype(np.float32)

    # Diagnostics for BJ index: box-averaged u_ml, w50, T_sub50, mld, T_ml_bar, dTdx_bar, dTdz_bar
    u_ml = vavg_fixed(u_use)
    v_ml = vavg_fixed(v_use)
    _, u_ml_p = clim_anom(u_ml)
    _, v_ml_p = clim_anom(v_ml)
    for bname, bcoords in boxes.items():
        out[f"diag_{bname}_u_anom"] = box_mean(u_ml_p, bcoords)
        out[f"diag_{bname}_v_anom"] = box_mean(v_ml_p, bcoords)
        out[f"diag_{bname}_w50_anom"] = box_mean(w50_p, bcoords)
        out[f"diag_{bname}_w50_mean"] = box_mean(w50_bar, bcoords)
        out[f"diag_{bname}_Tsub_anom"] = box_mean(clim_anom(T_sub50)[1], bcoords)
        out[f"diag_{bname}_mld"] = box_mean(mld_field, bcoords)
        out[f"diag_{bname}_T_mean"] = box_mean(T_ml_fix, bcoords)
        out[f"diag_{bname}_dTdx_bar"] = box_mean(vavg_fixed(dTdx_bar), bcoords)
        out[f"diag_{bname}_dTdz_bar"] = box_mean(vavg_fixed(dTdz_bar), bcoords)

    # Also return compact 2-deg lon x 1-deg lat equatorial fields for independent offline verification
    lat_c = np.arange(-6.0, 6.5, 1.0)
    lon_c = np.arange(120.0, 290.5, 2.0)
    out["eq_lat_c"] = lat_c
    out["eq_lon_c"] = lon_c
    out["eq_T_ml"] = interp_2d_to_grid(T_ml_fix, lat, lon, lat_c, lon_c)
    out["eq_u_ml"] = interp_2d_to_grid(u_ml, lat, lon, lat_c, lon_c)
    out["eq_v_ml"] = interp_2d_to_grid(v_ml, lat, lon, lat_c, lon_c)
    out["eq_w50"] = interp_2d_to_grid(w50, lat, lon, lat_c, lon_c)
    out["eq_Tsub50"] = interp_2d_to_grid(T_sub50, lat, lon, lat_c, lon_c)
    out["eq_mld"] = interp_2d_to_grid(mld_field, lat, lon, lat_c, lon_c)
    if qnet is not None:
        out["eq_qnet"] = interp_2d_to_grid(qnet, lat, lon, lat_c, lon_c)

    # Sign verification diagnostic: Nino3 climatological w50 (MUST be > 0 for upwelling!)
    n3_w_clim = float(np.nanmean(box_mean(w50, boxes["nino3"]))) * 86400.0  # m/day
    n3_dTdz_clim = float(np.nanmean(box_mean(vavg_fixed(dTdz_up), boxes["nino3"])))  # K/m (>0 warmer above)
    out["check_nino3_w50_mday"] = np.float64(n3_w_clim)
    out["check_nino3_dTdz_up_Km"] = np.float64(n3_dTdz_clim)
    return out


def fetch_godas():
    t0 = time.time()
    print("=== [1/3] FETCHING NCEP GODAS (1980-2025, 46 yr) ===")
    years = list(range(1980, 2026))
    # 2-yr chunks for IRI 3D
    chunks = [(y, min(y + 1, 2025)) for y in range(1980, 2026, 2)]

    def dl_iri_godas(var, y0, y1, z_hi, y_lim):
        url = (
            f"https://iridl.ldeo.columbia.edu/SOURCES/.NOAA/.NCEP/.EMC/.CMB/.GODAS/.monthly/.BelowSeaLevel/.{var}/"
            f"X/120/290/RANGE/Y/-{y_lim}/{y_lim}/RANGE/Z/0/{z_hi}/RANGE/"
            f"T/(Jan%20{y0})/(Dec%20{y1})/RANGE/data.nc"
        )
        raw = fetch_bytes(url, timeout=90)
        arr, coords = read_nc3_bytes(raw, var)
        return var, y0, y1, arr, coords

    # Launch 3D equatorial downloads (3 threads)
    tasks = []
    for y0, y1 in chunks:
        tasks.append(("POT", y0, y1, 300, 7))
        tasks.append(("UOGRD", y0, y1, 145, 7))
        tasks.append(("VOGRD", y0, y1, 145, 7))
        tasks.append(("DZDT", y0, y1, 145, 7))
    # Also 2D surface POT (Z=5m) over 20S-20N for LIM in 5-yr chunks
    lim_chunks = [(y, min(y + 4, 2025)) for y in range(1980, 2026, 5)]
    for y0, y1 in lim_chunks:
        tasks.append(("POT_LIM", y0, y1, 6, 21))

    res_store = {k: {} for k in ("POT", "UOGRD", "VOGRD", "DZDT", "POT_LIM")}
    coord_store = {}
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = {}
        for var, y0, y1, zhi, ylim in tasks:
            real_var = "POT" if var == "POT_LIM" else var
            futs[ex.submit(dl_iri_godas, real_var, y0, y1, zhi, ylim)] = (var, y0)
        done = 0
        for f in as_completed(futs):
            vkey, y0 = futs[f]
            _, _, _, arr, coords = f.result()
            res_store[vkey][y0] = arr
            if vkey not in coord_store:
                coord_store[vkey] = coords
            done += 1
            if done % 25 == 0 or done == len(tasks):
                print(f"  GODAS IRI progress: {done}/{len(tasks)} ({time.time()-t0:.1f}s)")

    # Concatenate along time
    POT = np.concatenate([res_store["POT"][y0] for y0, _ in chunks], axis=0) - 273.15  # degC
    U_raw = np.concatenate([res_store["UOGRD"][y0] for y0, _ in chunks], axis=0)
    V_raw = np.concatenate([res_store["VOGRD"][y0] for y0, _ in chunks], axis=0)
    W_raw = np.concatenate([res_store["DZDT"][y0] for y0, _ in chunks], axis=0)
    POT_lim = np.concatenate([res_store["POT_LIM"][y0] for y0, _ in lim_chunks], axis=0)[:, 0] - 273.15

    latT = coord_store["POT"]["Y"]
    lonT = coord_store["POT"]["X"]
    zT = coord_store["POT"]["Z"]
    zW = coord_store["DZDT"]["Z"]
    latU = coord_store["UOGRD"]["Y"]
    lonU = coord_store["UOGRD"]["X"]
    lat_lim_src = coord_store["POT_LIM"]["Y"]
    lon_lim_src = coord_store["POT_LIM"]["X"]

    # Interpolate U, V onto T-grid horizontally (GODAS MOM3 B-grid stagger!)
    print(f"  GODAS grids: T=({len(latT)},{len(lonT)}) U=({len(latU)},{len(lonU)}) zT={len(zT)} zW={len(zW)}")
    U = interp_2d_to_grid(U_raw, latU, lonU, latT, lonT)
    V = interp_2d_to_grid(V_raw, latU, lonU, latT, lonT)
    del U_raw, V_raw

    # Fetch GODAS 2D from NOAA PSL (thflx, uflx, sshg, dbss_obml) for 1980-2025
    # Crop immediately to 21S-21N, 118E-292E to save RAM!
    print("  Fetching GODAS 2D (thflx, uflx, sshg, dbss_obml) from NOAA PSL...")
    psl_store = {v: {} for v in ("thflx", "uflx", "sshg", "dbss_obml")}
    psl_coords = {}

    def dl_psl(var, yr):
        url = f"https://downloads.psl.noaa.gov/Datasets/godas/{var}.{yr}.nc"
        raw = fetch_bytes(url, timeout=60)
        with tempfile.NamedTemporaryFile(suffix=".nc") as tf:
            tf.write(raw)
            tf.flush()
            with h5py.File(tf.name, "r") as f:
                la = f["lat"][:]
                lo = f["lon"][:]
                ila = np.where((la >= -21.5) & (la <= 21.5))[0]
                ilo = np.where((lo >= 118.0) & (lo <= 292.0))[0]
                arr = f[var][:, ila[0]:ila[-1] + 1, ilo[0]:ilo[-1] + 1].astype(np.float32)
                arr[(~np.isfinite(arr)) | (np.abs(arr) > 1e10)] = np.nan
                return var, yr, arr, la[ila], lo[ilo]

    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(dl_psl, v, yr) for v in ("thflx", "uflx", "sshg", "dbss_obml") for yr in years]
        for i, f in enumerate(as_completed(futs), 1):
            v, yr, arr, la, lo = f.result()
            psl_store[v][yr] = arr
            if v not in psl_coords:
                psl_coords[v] = (la, lo)
            if i % 46 == 0 or i == len(futs):
                print(f"  GODAS PSL 2D progress: {i}/{len(futs)} ({time.time()-t0:.1f}s)")

    thflx_2d = np.concatenate([psl_store["thflx"][y] for y in years], axis=0)
    uflx_2d = np.concatenate([psl_store["uflx"][y] for y in years], axis=0)
    sshg_2d = np.concatenate([psl_store["sshg"][y] for y in years], axis=0)
    mld_2d = np.concatenate([psl_store["dbss_obml"][y] for y in years], axis=0)

    # Regrid thflx, mld, uflx onto equatorial T-grid for budget
    qnet_eq = interp_2d_to_grid(thflx_2d, psl_coords["thflx"][0], psl_coords["thflx"][1], latT, lonT)
    mld_eq = interp_2d_to_grid(mld_2d, psl_coords["dbss_obml"][0], psl_coords["dbss_obml"][1], latT, lonT)
    taux_eq = interp_2d_to_grid(uflx_2d, psl_coords["uflx"][0], psl_coords["uflx"][1], latT, lonT)
    h20_eq = compute_h20(POT, zT)

    print("  Computing exact native-grid GODAS 9-term mixed-layer heat budgets...")
    bud = compute_9term_budget_native(POT, U, V, W_raw, zT, zW, latT, lonT, qnet_eq, mld_eq, H_fixed=50.0)
    bud["years"] = np.repeat(np.array(years, dtype=np.int32), 12)
    bud["months"] = np.tile(np.arange(1, 13, dtype=np.int32), len(years))
    bud["lon_native"] = lonT
    bud["lat_native"] = latT

    # Add box h20 and taux
    boxes = {
        "nino4": (-5.0, 5.0, 160.0, 210.0),
        "nino3": (-5.0, 5.0, 210.0, 270.0),
        "nino34": (-5.0, 5.0, 190.0, 240.0),
        "cp_core": (-5.0, 5.0, 160.0, 200.0),
        "ep_core": (-5.0, 5.0, 220.0, 270.0),
        "eq_pac": (-5.0, 5.0, 140.0, 280.0),
    }
    cos_w = np.cos(np.deg2rad(latT))[:, None]
    for bname, (la0, la1, lo0, lo1) in boxes.items():
        m = ((latT >= la0) & (latT <= la1))[:, None] & ((lonT >= lo0) & (lonT <= lo1))[None, :]
        w2 = np.where(m, cos_w, 0.0)[None, :, :]
        for nm, fld in (("h20", h20_eq), ("taux", taux_eq)):
            ok = np.isfinite(fld) & (w2 > 0)
            bm = np.sum(np.where(ok, fld * w2, 0.0), axis=(1, 2)) / np.maximum(np.sum(np.where(ok, w2, 0.0), axis=(1, 2)), 1e-12)
            # Anomalies
            r = bm.reshape(len(years), 12)
            bm_p = (r - np.nanmean(r, axis=0, keepdims=True)).reshape(-1).astype(np.float32)
            bud[f"diag_{bname}_{nm}_anom"] = bm_p
            bud[f"diag_{bname}_{nm}_raw"] = bm.astype(np.float32)

    lat_c = bud["eq_lat_c"]
    lon_c = bud["eq_lon_c"]
    bud["eq_h20"] = interp_2d_to_grid(h20_eq, latT, lonT, lat_c, lon_c)
    bud["eq_taux"] = interp_2d_to_grid(taux_eq, latT, lonT, lat_c, lon_c)

    np.savez_compressed(os.path.join(OUT_DIR, "godas_eq_budget.npz"), **bud)
    print(f"  GODAS sign check: Nino3 clim w50 = {bud['check_nino3_w50_mday']:+.3f} m/day, dT/dz_up = {bud['check_nino3_dTdz_up_Km']:+.4f} K/m")

    # Build clean 2deg lat x 4deg lon tropical Pacific LIM arrays (20S-20N, 120E-290E)
    lim_lat = np.arange(-20.0, 20.5, 2.0)
    lim_lon = np.arange(120.0, 290.5, 4.0)
    godas_lim = {
        "years": bud["years"],
        "months": bud["months"],
        "lat": lim_lat,
        "lon": lim_lon,
        "sst": interp_2d_to_grid(POT_lim, lat_lim_src, lon_lim_src, lim_lat, lim_lon),
        "ssh": interp_2d_to_grid(sshg_2d, psl_coords["sshg"][0], psl_coords["sshg"][1], lim_lat, lim_lon),
        "taux": interp_2d_to_grid(uflx_2d, psl_coords["uflx"][0], psl_coords["uflx"][1], lim_lat, lim_lon),
        "qnet": interp_2d_to_grid(thflx_2d, psl_coords["thflx"][0], psl_coords["thflx"][1], lim_lat, lim_lon),
    }
    print(f"  GODAS complete in {time.time()-t0:.1f}s!")
    return godas_lim


def fetch_ncep_qnet():
    t0 = time.time()
    print("=== [2/3] FETCHING NCEP/NCAR SURFACE HEAT FLUXES (1948-2025) ===")
    vars_ncep = ("nswrs", "nlwrs", "shtfl", "lhtfl")
    store = {}

    def dl_ncep(v):
        url = f"https://downloads.psl.noaa.gov/Datasets/ncep.reanalysis.derived/surface_gauss/{v}.sfc.mon.mean.nc"
        raw = fetch_bytes(url, timeout=90)
        with tempfile.NamedTemporaryFile(suffix=".nc") as tf:
            tf.write(raw)
            tf.flush()
            with h5py.File(tf.name, "r") as f:
                la = f["lat"][:]
                lo = f["lon"][:]
                tm = f["time"][:]  # hours since 1800-01-01 or 1-1-1
                t_units = f["time"].attrs.get("units", b"")
                if isinstance(t_units, bytes):
                    t_units = t_units.decode()
                pos = f[v].attrs.get("positive", b"up")
                if isinstance(pos, bytes):
                    pos = pos.decode()
                # Crop 22S-22N, 118E-292E
                ila = np.where((la >= -22.0) & (la <= 22.0))[0]
                ilo = np.where((lo >= 118.0) & (lo <= 292.0))[0]
                arr = f[v][:, ila[0]:ila[-1] + 1, ilo[0]:ilo[-1] + 1].astype(np.float32)
                sf = float(f[v].attrs.get("scale_factor", 1.0))
                ao = float(f[v].attrs.get("add_offset", 0.0))
                arr = arr * sf + ao
                arr[np.abs(arr) > 1e5] = np.nan
                return v, arr, la[ila], lo[ilo], len(tm), t_units, pos

    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(dl_ncep, v) for v in vars_ncep]
        for f in as_completed(futs):
            v, arr, la, lo, n_t, tu, pos = f.result()
            store[v] = (arr, la, lo, n_t, tu, pos)
            print(f"  NCEP {v}: shape={arr.shape}, positive='{pos}', units='{tu}'")

    # NCEP surface_gauss starts Jan 1948! Verify length matches 1948..2025+
    n_min = min(store[v][3] for v in vars_ncep)
    la, lo = store["nswrs"][1], store["nswrs"][2]
    # Upward positive -> downward net flux = -(nswrs + nlwrs + shtfl + lhtfl)
    qnet_down = np.zeros_like(store["nswrs"][0][:n_min], dtype=np.float32)
    for v in vars_ncep:
        arr_v = store[v][0][:n_min]
        sgn = -1.0 if "up" in store[v][5].lower() else 1.0
        qnet_down += sgn * arr_v
    years_ncep = np.repeat(np.arange(1948, 1948 + n_min // 12 + 1, dtype=np.int32), 12)[:n_min]
    months_ncep = np.tile(np.arange(1, 13, dtype=np.int32), n_min // 12 + 1)[:n_min]
    print(f"  NCEP Qnet complete in {time.time()-t0:.1f}s (n_mo={n_min}, 1948-{years_ncep[-1]}).")
    return qnet_down, la, lo, years_ncep, months_ncep


def fetch_soda(ncep_qnet, ncep_lat, ncep_lon, ncep_years, godas_lim):
    t0 = time.time()
    print("=== [3/3] FETCHING SODA v2.2.4 (1958-2008, 51 yr) ===")
    years = list(range(1958, 2009))
    chunks = [(y, min(y + 2, 2008)) for y in range(1958, 2009, 3)]
    lim_chunks = [(y, min(y + 5, 2008)) for y in range(1958, 2009, 6)]

    def dl_iri_soda(var, y0, y1, z_hi, y_lim, is_2d=False):
        if is_2d:
            url = (
                f"https://iridl.ldeo.columbia.edu/SOURCES/.CARTON-GIESE/.SODA/.v2p2p4/.{var}/"
                f"lon/120/290/RANGE/lat/-{y_lim}/{y_lim}/RANGE/"
                f"time/(Jan%20{y0})/(Dec%20{y1})/RANGE/data.nc"
            )
        else:
            url = (
                f"https://iridl.ldeo.columbia.edu/SOURCES/.CARTON-GIESE/.SODA/.v2p2p4/.{var}/"
                f"lon/120/290/RANGE/lat/-{y_lim}/{y_lim}/RANGE/depth/0/{z_hi}/RANGE/"
                f"time/(Jan%20{y0})/(Dec%20{y1})/RANGE/data.nc"
            )
        raw = fetch_bytes(url, timeout=90)
        arr, coords = read_nc3_bytes(raw, var)
        return var, y0, y1, arr, coords

    tasks = []
    for y0, y1 in chunks:
        tasks.append(("temp", y0, y1, 300, 7, False))
        tasks.append(("u", y0, y1, 155, 7, False))
        tasks.append(("v", y0, y1, 155, 7, False))
        tasks.append(("w", y0, y1, 155, 7, False))
    for y0, y1 in lim_chunks:
        tasks.append(("temp_LIM", y0, y1, 10, 21, False))
        tasks.append(("ssh", y0, y1, 0, 21, True))
        tasks.append(("taux", y0, y1, 0, 21, True))

    res_store = {k: {} for k in ("temp", "u", "v", "w", "temp_LIM", "ssh", "taux")}
    coord_store = {}
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = {}
        for var, y0, y1, zhi, ylim, is2d in tasks:
            real_var = "temp" if var == "temp_LIM" else var
            futs[ex.submit(dl_iri_soda, real_var, y0, y1, zhi, ylim, is2d)] = (var, y0)
        done = 0
        for f in as_completed(futs):
            vkey, y0 = futs[f]
            _, _, _, arr, coords = f.result()
            res_store[vkey][y0] = arr
            if vkey not in coord_store:
                coord_store[vkey] = coords
            done += 1
            if done % 25 == 0 or done == len(tasks):
                print(f"  SODA IRI progress: {done}/{len(tasks)} ({time.time()-t0:.1f}s)")

    T3 = np.concatenate([res_store["temp"][y0] for y0, _ in chunks], axis=0)
    U3 = np.concatenate([res_store["u"][y0] for y0, _ in chunks], axis=0)
    V3 = np.concatenate([res_store["v"][y0] for y0, _ in chunks], axis=0)
    W3 = np.concatenate([res_store["w"][y0] for y0, _ in chunks], axis=0)
    T_lim = np.concatenate([res_store["temp_LIM"][y0] for y0, _ in lim_chunks], axis=0)[:, 0]
    SSH_lim = np.concatenate([res_store["ssh"][y0] for y0, _ in lim_chunks], axis=0)
    TAUX_lim = np.concatenate([res_store["taux"][y0] for y0, _ in lim_chunks], axis=0)

    latT = coord_store["temp"]["lat"]
    lonT = coord_store["temp"]["lon"]
    zT = coord_store["temp"]["depth"]
    zW = coord_store["w"]["depth"]
    latU = coord_store["u"]["lat"]
    lonU = coord_store["u"]["lon"]
    if (len(latU) != len(latT)) or np.max(np.abs(latU - latT)) > 1e-3 or np.max(np.abs(lonU - lonT)) > 1e-3:
        U3 = interp_2d_to_grid(U3, latU, lonU, latT, lonT)
        V3 = interp_2d_to_grid(V3, latU, lonU, latT, lonT)

    # Slice NCEP Qnet to 1958-2008 and regrid to SODA equatorial grid
    m_soda_yr = (ncep_years >= 1958) & (ncep_years <= 2008)
    qnet_soda_eq = interp_2d_to_grid(ncep_qnet[m_soda_yr], ncep_lat, ncep_lon, latT, lonT)

    # Cross-validate NCEP Qnet against GODAS thflx over 1980-2025!
    m_godas_yr = (ncep_years >= 1980) & (ncep_years <= 2025)
    nq_on_lim = interp_2d_to_grid(ncep_qnet[m_godas_yr], ncep_lat, ncep_lon, godas_lim["lat"], godas_lim["lon"])
    eq_m = (godas_lim["lat"] >= -5.0) & (godas_lim["lat"] <= 5.0)
    n4_m = eq_m[:, None] & ((godas_lim["lon"] >= 160.0) & (godas_lim["lon"] <= 210.0))[None, :]
    n3_m = eq_m[:, None] & ((godas_lim["lon"] >= 210.0) & (godas_lim["lon"] <= 270.0))[None, :]
    q_cross = {}
    for nm, msk in (("nino4", n4_m), ("nino3", n3_m)):
        g_s = np.nanmean(godas_lim["qnet"][:, msk], axis=1)
        n_s = np.nanmean(nq_on_lim[:, msk], axis=1)
        g_a = (g_s.reshape(-1, 12) - np.nanmean(g_s.reshape(-1, 12), axis=0, keepdims=True)).reshape(-1)
        n_a = (n_s.reshape(-1, 12) - np.nanmean(n_s.reshape(-1, 12), axis=0, keepdims=True)).reshape(-1)
        q_cross[nm] = {
            "corr_anom": round(float(np.corrcoef(g_a, n_a)[0, 1]), 4),
            "godas_mean_Wm2": round(float(np.nanmean(g_s)), 2),
            "ncep_mean_Wm2": round(float(np.nanmean(n_s)), 2),
        }
    print("  NCEP Qnet vs GODAS thflx cross-validation (1980-2025):", q_cross)

    mld_soda = compute_mld_dT(T3, zT, dT=0.5)
    h20_soda = compute_h20(T3, zT)
    taux_soda_eq = interp_2d_to_grid(TAUX_lim, coord_store["taux"]["lat"], coord_store["taux"]["lon"], latT, lonT)

    print("  Computing exact native-grid SODA v2.2.4 9-term mixed-layer heat budgets...")
    bud = compute_9term_budget_native(T3, U3, V3, W3, zT, zW, latT, lonT, qnet_soda_eq, mld_soda, H_fixed=50.0)
    bud["years"] = np.repeat(np.array(years, dtype=np.int32), 12)
    bud["months"] = np.tile(np.arange(1, 13, dtype=np.int32), len(years))
    bud["lon_native"] = lonT
    bud["lat_native"] = latT

    boxes = {
        "nino4": (-5.0, 5.0, 160.0, 210.0),
        "nino3": (-5.0, 5.0, 210.0, 270.0),
        "nino34": (-5.0, 5.0, 190.0, 240.0),
        "cp_core": (-5.0, 5.0, 160.0, 200.0),
        "ep_core": (-5.0, 5.0, 220.0, 270.0),
        "eq_pac": (-5.0, 5.0, 140.0, 280.0),
    }
    cos_w = np.cos(np.deg2rad(latT))[:, None]
    for bname, (la0, la1, lo0, lo1) in boxes.items():
        m = ((latT >= la0) & (latT <= la1))[:, None] & ((lonT >= lo0) & (lonT <= lo1))[None, :]
        w2 = np.where(m, cos_w, 0.0)[None, :, :]
        for nm, fld in (("h20", h20_soda), ("taux", taux_soda_eq)):
            ok = np.isfinite(fld) & (w2 > 0)
            bm = np.sum(np.where(ok, fld * w2, 0.0), axis=(1, 2)) / np.maximum(np.sum(np.where(ok, w2, 0.0), axis=(1, 2)), 1e-12)
            r = bm.reshape(len(years), 12)
            bm_p = (r - np.nanmean(r, axis=0, keepdims=True)).reshape(-1).astype(np.float32)
            bud[f"diag_{bname}_{nm}_anom"] = bm_p
            bud[f"diag_{bname}_{nm}_raw"] = bm.astype(np.float32)

    lat_c = bud["eq_lat_c"]
    lon_c = bud["eq_lon_c"]
    bud["eq_h20"] = interp_2d_to_grid(h20_soda, latT, lonT, lat_c, lon_c)
    bud["eq_taux"] = interp_2d_to_grid(taux_soda_eq, latT, lonT, lat_c, lon_c)
    np.savez_compressed(os.path.join(OUT_DIR, "soda_eq_budget.npz"), **bud)
    print(f"  SODA sign check: Nino3 clim w50 = {bud['check_nino3_w50_mday']:+.3f} m/day, dT/dz_up = {bud['check_nino3_dTdz_up_Km']:+.4f} K/m")

    # Build clean 2deg lat x 4deg lon tropical Pacific LIM arrays for SODA
    lim_lat = godas_lim["lat"]
    lim_lon = godas_lim["lon"]
    soda_lim = {
        "years": bud["years"],
        "months": bud["months"],
        "sst": interp_2d_to_grid(T_lim, coord_store["temp_LIM"]["lat"], coord_store["temp_LIM"]["lon"], lim_lat, lim_lon),
        "ssh": interp_2d_to_grid(SSH_lim, coord_store["ssh"]["lat"], coord_store["ssh"]["lon"], lim_lat, lim_lon),
        "taux": interp_2d_to_grid(TAUX_lim, coord_store["taux"]["lat"], coord_store["taux"]["lon"], lim_lat, lim_lon),
    }

    # Save combined LIM archive
    np.savez_compressed(
        os.path.join(OUT_DIR, "coupled_trop_pac_lim.npz"),
        lat=lim_lat, lon=lim_lon,
        godas_years=godas_lim["years"], godas_months=godas_lim["months"],
        godas_sst=godas_lim["sst"], godas_ssh=godas_lim["ssh"], godas_taux=godas_lim["taux"],
        soda_years=soda_lim["years"], soda_months=soda_lim["months"],
        soda_sst=soda_lim["sst"], soda_ssh=soda_lim["ssh"], soda_taux=soda_lim["taux"],
    )
    print(f"  SODA complete in {time.time()-t0:.1f}s!")
    return q_cross


def main():
    t_all = time.time()
    # Copy reusable 4-dataset obs SST indices so PC-005893 is 100% self-contained
    shutil.copy2("submission/PC-005894/data/obs_monthly_indices.csv", os.path.join(OUT_DIR, "obs_monthly_indices.csv"))

    godas_lim = fetch_godas()
    ncep_qnet, ncep_lat, ncep_lon, ncep_years, _ = fetch_ncep_qnet()
    q_cross = fetch_soda(ncep_qnet, ncep_lat, ncep_lon, ncep_years, godas_lim)

    manifest = {
        "godas_period": "1980-01 to 2025-12 (552 months)",
        "soda_period": "1958-01 to 2008-12 (612 months)",
        "overlap_period": "1980-01 to 2008-12 (348 months, 29 yr)",
        "ncep_qnet_vs_godas_thflx_1980_2025": q_cross,
        "extract_runtime_sec": round(time.time() - t_all, 1),
    }
    with open(os.path.join(OUT_DIR, "extract_manifest.json"), "w") as f:
        json.dump(manifest, f, indent=2)
    print(f"\n=== ALL DATA EXTRACTED IN {time.time()-t_all:.1f}s ===")


if __name__ == "__main__":
    main()

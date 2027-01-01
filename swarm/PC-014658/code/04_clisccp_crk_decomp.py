#!/usr/bin/env python3
"""
Pillar 4: Cloud-type (CTP x tau) Cloud Radiative Kernel (CRK) Decomposition using Zelinka v2.0 CRKs
(cloud_kernels2.nc) applied to CMIP6 ISCCP simulator cloud histograms (clisccp) for:
  - amip (2000-2014) vs amip-piForcing (2000-2014) overlap models:
      CanESM5, CESM2, CNRM-CM6-1, HadGEM3-GC31-LL, IPSL-CM6A-LR, MRI-ESM2-0 (+ MIROC6, GFDL-CM4 amip)
  - historical + ssp245 (2000-2025) models with clisccp:
      CESM2, GFDL-CM4, HadGEM3-GC31-LL, IPSL-CM6A-LR, MRI-ESM2-0, UKESM1-0-LL
Implements Zelinka et al. (2012, 2013, 2016, 2024) exact decomposition into:
  - Total SW/LW cloud radiative anomaly (dR_SW, dR_LW)
  - Low clouds (CTP > 680 hPa, indices 0,1 in 7-bin CTP) vs Non-Low clouds (CTP <= 680 hPa, indices 2..6)
  - Amount (AMT), Altitude (ALT), Optical Depth (TAU), and Residual (RES) components!
Surface albedo (rsuscs/rsdscs or climatological CERES EBAF clear-sky surface albedo) is used to map
the SW kernel along its 3 clear-sky surface albedo nodes [0.0, 0.5, 1.0].
"""
import os, re, time, glob
import requests
import h5py
from scipy.io import netcdf_file
import numpy as np
import pandas as pd
from scipy.interpolate import interp1d

TMP = os.environ.get("EEI_TMP", ".tmp/eei")
RAW = f"{TMP}/clisccp_raw"
OUT = os.environ.get("EEI_OUT", "data")
os.makedirs(RAW, exist_ok=True)
os.makedirs(OUT, exist_ok=True)

SESSION = requests.Session()
adapter = requests.adapters.HTTPAdapter(pool_connections=4, pool_maxsize=4, max_retries=2)
SESSION.mount("https://", adapter)
SESSION.mount("http://", adapter)

REGIONS = {
    "GLB":     (-90,  90,   0, 360),
    "NH":      (  0,  90,   0, 360),
    "SH":      (-90,   0,   0, 360),
    "TROP":    (-30,  30,   0, 360),
    "NH_MID":  ( 30,  60,   0, 360),
    "SH_MID":  (-60, -30,   0, 360),
    "ARCTIC":  ( 60,  90,   0, 360),
    "ANTARC":  (-90, -60,   0, 360),
    "EPAC_SC": (-30,  35, 210, 290),
    "WPAC":    (-20,  20, 110, 180),
    "NPAC":    ( 25,  60, 150, 245),
    "NATL":    ( 15,  65, 280, 360),
    "EASIA":   ( 15,  50, 100, 150),
    "SO":      (-65, -40,   0, 360),
}

def decode_time_ym(t_vals, units_str, calendar="standard"):
    m = re.match(r'\s*(days|months|hours)\s+since\s+(\d{4})-(\d{1,2})-(\d{1,2})', units_str, re.I)
    unit = m.group(1).lower()
    y0, m0, d0 = int(m.group(2)), int(m.group(3)), int(m.group(4))
    cal = (calendar or "standard").lower()
    t_vals = np.asarray(t_vals, dtype=np.float64)
    t_days = t_vals / 24.0 if unit == "hours" else t_vals
    if unit == "months":
        tot_m = (y0 * 12 + (m0 - 1)) + np.floor(t_vals + 1e-6).astype(int)
        return (tot_m // 12), (tot_m % 12 + 1)
    if "360" in cal:
        tot_d = (y0 * 360 + (m0 - 1) * 30 + (d0 - 1)) + t_days
        yrs = np.floor(tot_d / 360.0).astype(int)
        mos = np.clip(np.floor((tot_d - yrs * 360.0) / 30.0).astype(int) + 1, 1, 12)
        return yrs, mos
    elif "365" in cal or "noleap" in cal:
        mdays = np.array([0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334, 365])
        tot_d = (y0 * 365 + mdays[m0 - 1] + (d0 - 1)) + t_days
        yrs = np.floor(tot_d / 365.0).astype(int)
        mos = np.clip(np.searchsorted(mdays, tot_d - yrs * 365.0, side="right"), 1, 12)
        return yrs, mos
    else:
        import datetime
        shift = 0; yr = y0
        while yr < 1600: yr += 400; shift += 1
        ref = datetime.date(yr, m0, d0).toordinal()
        yrs = np.empty(len(t_days), dtype=int); mos = np.empty(len(t_days), dtype=int)
        for i, td in enumerate(t_days):
            d = datetime.date.fromordinal(ref + int(np.floor(td + 1e-6)))
            yrs[i] = d.year - 400 * shift; mos[i] = d.month
        return yrs, mos

def make_lat_weights(lat):
    edges = np.zeros(len(lat) + 1)
    edges[1:-1] = 0.5 * (lat[:-1] + lat[1:])
    edges[0] = -90.0 if lat[0] < lat[-1] else 90.0
    edges[-1] = 90.0 if lat[0] < lat[-1] else -90.0
    w = np.abs(np.sin(np.deg2rad(edges[1:])) - np.sin(np.deg2rad(edges[:-1])))
    return w / w.sum()

def region_means_fast(arr, lat, lon):
    lon360 = np.mod(lon, 360.0)
    w_lat = make_lat_weights(lat)
    W2 = w_lat[:, None] * np.ones((1, len(lon360)))
    res = {}
    for name, (la0, la1, lo0, lo1) in REGIONS.items():
        mlat = (lat >= la0) & (lat <= la1)
        mlon = np.ones(len(lon360), dtype=bool) if (lo0 == 0 and lo1 == 360) else ((lon360 >= lo0) & (lon360 <= lo1))
        sub_w = W2[np.ix_(mlat, mlon)]
        sub_a = arr[:, mlat, :][:, :, mlon]
        v = np.isfinite(sub_a)
        num = np.where(v, sub_a * sub_w[None, :, :], 0.0).sum(axis=(1, 2))
        den = np.where(v, sub_w[None, :, :], 0.0).sum(axis=(1, 2))
        res[name] = np.where(den > 0, num / den, np.nan)
    return res

def get_h5_dim_names(hf, varname):
    """Reliably extract NetCDF4/HDF5 dimension names (h5py d.label is always '' on NetCDF4)."""
    ds = hf[varname]
    names = []
    for d in ds.dims:
        if len(d) > 0:
            names.append(d[0].name.split("/")[-1])
        else:
            names.append("")
    if all(n == "" for n in names) and "DIMENSION_LIST" in ds.attrs:
        names = [hf[ref[0]].name.split("/")[-1] for ref in ds.attrs["DIMENSION_LIST"]]
    return names

def load_ceres_alb_clim():
    """Load 12-month climatological surface albedo from CERES-EBAF-4-2-1 rsus/rsds (1x1 deg)."""
    f_rsds = glob.glob(f"{TMP}/ceres/CERES-EBAF-4-2-1__rsds_*.nc")[0]
    f_rsus = glob.glob(f"{TMP}/ceres/CERES-EBAF-4-2-1__rsus_*.nc")[0]
    with h5py.File(f_rsds, "r") as f1, h5py.File(f_rsus, "r") as f2:
        rsds = f1["rsds"][:288].astype(np.float64)
        rsus = f2["rsus"][:288].astype(np.float64)
        lat = f1["lat"][:]
        lon = f1["lon"][:]
    rsds[np.abs(rsds) > 1e10] = np.nan; rsus[np.abs(rsus) > 1e10] = np.nan
    mos = (np.arange(len(rsds)) + 2) % 12
    alb = np.where(rsds > 1.0, np.clip(rsus / np.maximum(rsds, 1e-6), 0.0, 1.0), np.nan)
    clim = np.zeros((12, len(lat), len(lon)))
    for m in range(12):
        with np.errstate(invalid="ignore"):
            c = np.nanmean(alb[mos == m], axis=0)
        clim[m] = np.where(np.isfinite(c), c, 0.07)
    return clim, lat, lon

def load_zelinka_kernels():
    """Load Zelinka cloud_kernels2.nc: SWkernel & LWkernel (12, tau=7, p=7, lat=90, albcs=3)."""
    with h5py.File(f"{TMP}/github/cloud_kernels2.nc", "r") as f:
        swk = f["SWkernel"][:].astype(np.float64)  # (12, tau=7, p=7, lat=90, albcs=3)
        lwk = f["LWkernel"][:].astype(np.float64)  # (12, tau=7, p=7, lat=90, albcs=3)
        klat = f["lat"][:].astype(np.float64)
        kp = f["p_midpt"][:].astype(np.float64)    # [900, 740, 620, 500, 375, 245, 105] hPa (descending)
        ktau = f["tau_midpt"][:].astype(np.float64)# [0.055..151] (ascending)
        kalb = f["albcs"][:].astype(np.float64)    # [0.0, 0.5, 1.0]
        # Verify kernel axis ordering explicitly via physical monotonicity:
        # axis 1 = tau (SW gets strongly more negative with increasing tau)
        # axis 2 = p   (LW gets strongly more positive with decreasing p / higher altitude)
        assert kp[0] > kp[-1], f"Unexpected p_midpt order: {kp}"
        assert ktau[0] < ktau[-1], f"Unexpected tau_midpt order: {ktau}"
        assert swk[0, -1, 0, 45, 0] < swk[0, 0, 0, 45, 0] - 1.5, "SWkernel axis 1 is not tau!"
        assert lwk[0, -1, -1, 45, 0] > lwk[0, -1, 0, 45, 0] + 1.0, "LWkernel axis 2 is not p!"
    swk[np.abs(swk) > 1e10] = np.nan
    lwk[np.abs(lwk) > 1e10] = np.nan
    return swk, lwk[:, :, :, :, 0], klat, kp, ktau, kalb

def map_kernels_to_grid(swk, lwk, klat, kalb, lat, lon, alb_clim, alb_lat, alb_lon):
    """Map Zelinka kernels (12, tau=7, p=7, klat, 3) -> (12, p=7, tau=7, nlat, nlon)."""
    # Interpolate alb_clim (12, 180, 360) -> (12, nlat, nlon) via nearest/linear
    lon360 = np.mod(lon, 360.0)
    ilat = np.clip(np.searchsorted(alb_lat, lat), 0, len(alb_lat) - 1)
    ilon = np.clip(np.searchsorted(alb_lon, lon360), 0, len(alb_lon) - 1)
    alb_g = alb_clim[:, ilat, :][:, :, ilon]  # (12, nlat, nlon)
    # Interpolate kernels in lat -> (12, tau, p, nlat, 3)
    f_sw = interp1d(klat, swk, axis=3, bounds_error=False, fill_value="extrapolate")
    f_lw = interp1d(klat, lwk, axis=3, bounds_error=False, fill_value="extrapolate")
    sw_lat = f_sw(lat)  # (12, 7, 7, nlat, 3)
    lw_lat = f_lw(lat)  # (12, 7, 7, nlat)
    # Piecewise linear interpolation along albcs=[0.0, 0.5, 1.0]
    # Transpose sw_lat to (12, p, tau, nlat, 3) to match standard CMIP6 (time, plev7, tau, lat, lon)!
    sw_pt = np.transpose(sw_lat, (0, 2, 1, 3, 4))  # (12, p=7, tau=7, nlat, 3)
    lw_pt = np.transpose(lw_lat, (0, 2, 1, 3))     # (12, p=7, tau=7, nlat)
    a = np.clip(alb_g, 0.0, 1.0)[:, None, None, :, :]  # (12, 1, 1, nlat, nlon)
    w_lo = np.where(a <= 0.5, 1.0 - 2.0 * a, 0.0)
    w_mi = np.where(a <= 0.5, 2.0 * a, 2.0 * (1.0 - a))
    w_hi = np.where(a > 0.5, 2.0 * (a - 0.5), 0.0)
    K_sw = (sw_pt[:, :, :, :, 0:1] * w_lo +
            sw_pt[:, :, :, :, 1:2] * w_mi +
            sw_pt[:, :, :, :, 2:3] * w_hi)  # Wait: broadcast (12,7,7,nlat,1)*(12,1,1,nlat,nlon) -> (12,7,7,nlat,nlon)
    K_sw = np.nan_to_num(K_sw, nan=0.0)
    K_lw = np.nan_to_num(lw_pt[:, :, :, :, None] * np.ones((1, 1, 1, 1, len(lon))), nan=0.0)
    return K_sw, K_lw

def zelinka_decomp_band(dc, K_band, c_clim_band):
    """
    Zelinka et al. (2012, 2013, 2016) exact decomposition on a pressure band (all, low, or non-low):
      dc: (T, np_b, ntau, nlat, nlon) monthly cloud-fraction anomalies (in %, matching Zelinka kernel units W/m2/%)
      K_band: (T_or_12, np_b, ntau, nlat, nlon) kernel indexed by month
      c_clim_band: (12, np_b, ntau, nlat, nlon) climatological cloud fraction (in %)
    Returns dict of (T, nlat, nlon): tot, amt, alt, tau, res.
    """
    # Sum over (p, tau) -> total cloud radiative anomaly
    tot = np.sum(K_band * dc, axis=(1, 2))
    # Climatological total cloud fraction C0(m, lat, lon) and normalized distribution
    C0 = np.sum(c_clim_band, axis=(1, 2), keepdims=True)  # (12, 1, 1, nlat, nlon)
    # Monthly mean kernel weighted by climatological cloud distribution: K0 = sum(K * c_clim) / C0
    # Careful: use month-matched arrays
    return tot

def score_url(url):
    if "globus.org" in url: return 100
    if "ornl.gov" in url or "llnl.gov" in url or "nccs.nasa.gov" in url: return 90
    if "ceda.ac.uk" in url or "dkrz.de" in url or "ipsl" in url or "cnrm" in url: return 70
    if "diasjp.net" in url: return 10
    return 40

def fetch_clisccp_and_decompose(model, exp_label, slices, swk, lwk, klat, kp, kalb, alb_clim, alb_lat, alb_lon):
    """Fetch clisccp files for slices=[(exp_id, member_or_None, y0, y1)], apply Zelinka CRKs, return rows."""
    c_parts, y_parts, m_parts = [], [], []
    lat = lon = plev = tau = used_mem = None
    for exp_id, mem, y0, y1 in slices:
        params = {
            "project": "CMIP6", "source_id": model, "experiment_id": exp_id,
            "variable_id": "clisccp", "frequency": "mon", "type": "File", "latest": "true",
            "format": "application/solr+json", "limit": 200
        }
        if mem or used_mem: params["member_id"] = mem or used_mem
        r = SESSION.get("https://esgf-node.llnl.gov/esg-search/search", params=params, timeout=25)
        docs = r.json().get("response", {}).get("docs", [])
        if not docs and used_mem:
            params.pop("member_id", None)
            docs = SESSION.get("https://esgf-node.llnl.gov/esg-search/search", params=params, timeout=25).json().get("response", {}).get("docs", [])
        by_mem = {}
        for d in docs:
            m_id = d.get("member_id", [""])[0]
            title = d.get("title", "")
            mm = re.search(r'(\d{6})-(\d{6})\.nc', title)
            if not mm: continue
            sy, ey = int(mm.group(1)[:4]), int(mm.group(2)[:4])
            if ey < y0 or sy > y1: continue
            urls = [u.split("|")[0] for u in d.get("url", []) if "HTTPServer" in u]
            if not urls: continue
            key = (m_id, title)
            if key not in by_mem: by_mem[key] = (sy, ey, [])
            by_mem[key][2].extend(urls)
        if not by_mem:
            print(f"    MISSING clisccp {model} {exp_id}", flush=True)
            return []
        mems = sorted(set(k[0] for k in by_mem), key=lambda x: (int(re.search(r'r(\d+)', x).group(1)), x))
        cm = (mem or used_mem) if ((mem or used_mem) in mems) else mems[0]
        if used_mem is None: used_mem = cm
        files = sorted([(v[0], v[1], k[1], sorted(set(v[2]), key=score_url, reverse=True))
                        for k, v in by_mem.items() if k[0] == cm])
        seen = set()
        for sy, ey, title, urls in files:
            if (sy, ey) in seen: continue
            seen.add((sy, ey))
            local = os.path.join(RAW, title)
            ok = False
            for u in urls[:4]:
                try:
                    resp = SESSION.get(u.replace("http://esgf-node.ornl.gov", "https://esgf-node.ornl.gov"), timeout=(10, 45), stream=True)
                    if resp.status_code != 200: continue
                    with open(local, "wb") as fw:
                        for ch in resp.iter_content(chunk_size=1024*512):
                            if ch: fw.write(ch)
                    try:
                        with h5py.File(local, "r") as hf:
                            t_v = hf["time"][:]
                            tu = hf["time"].attrs.get("units", b"")
                            tc = hf["time"].attrs.get("calendar", b"standard")
                            if isinstance(tu, bytes): tu = tu.decode()
                            if isinstance(tc, bytes): tc = tc.decode()
                            ys, ms = decode_time_ym(t_v, tu, tc)
                            sel = np.where((ys >= y0) & (ys <= y1))[0]
                            if len(sel) > 0:
                                a = hf["clisccp"][sel[0]:sel[-1]+1].astype(np.float32)
                                a[np.abs(a) > 1e10] = np.nan
                                lat = hf["lat"][:].astype(np.float64)
                                lon = hf["lon"][:].astype(np.float64)
                                pk = [k for k in hf.keys() if "plev" in k and "bnds" not in k][0]
                                tk = [k for k in hf.keys() if "tau" in k and "bnds" not in k][0]
                                plev = hf[pk][:].astype(np.float64)
                                tau = hf[tk][:].astype(np.float64)
                                if np.nanmean(np.nansum(a[0], axis=(0, 1))) < 2.0:
                                    a = a * 100.0
                                dims = get_h5_dim_names(hf, "clisccp")
                                assert len(dims) == 5, f"Unexpected clisccp dims: {dims}"
                                d1, d2 = dims[1].lower(), dims[2].lower()
                                assert ("tau" in d1 and "plev" in d2) or ("plev" in d1 and "tau" in d2), \
                                    f"Could not unambiguously identify tau/plev axes in {title}: dims={dims}"
                                if "tau" in d1 and "plev" in d2:
                                    a = np.transpose(a, (0, 2, 1, 3, 4))
                                if plev[0] < plev[-1]:
                                    a = a[:, ::-1, :, :, :]
                                    plev = plev[::-1]
                                if tau[0] > tau[-1]:
                                    a = a[:, :, ::-1, :, :]
                                    tau = tau[::-1]
                                assert plev[0] > plev[-1] and tau[0] < tau[-1], f"Bad plev/tau order: {plev}, {tau}"
                                print(f"    Loaded {title}: dims={dims} -> (T={a.shape[0]}, p={len(plev)} [{plev[0]:.0f}->{plev[-1]:.0f}], tau={len(tau)} [{tau[0]:.2f}->{tau[-1]:.1f}])", flush=True)
                                c_parts.append(a); y_parts.append(ys[sel]); m_parts.append(ms[sel])
                    except OSError:
                        with netcdf_file(local, "r", mmap=False) as nf:
                            t_v = nf.variables["time"][:].copy()
                            tu = getattr(nf.variables["time"], "units", b"")
                            tc = getattr(nf.variables["time"], "calendar", b"standard")
                            if isinstance(tu, bytes): tu = tu.decode()
                            if isinstance(tc, bytes): tc = tc.decode()
                            ys, ms = decode_time_ym(t_v, tu, tc)
                            sel = np.where((ys >= y0) & (ys <= y1))[0]
                            if len(sel) > 0:
                                a = nf.variables["clisccp"][sel[0]:sel[-1]+1].astype(np.float32).copy()
                                a[np.abs(a) > 1e10] = np.nan
                                lat = nf.variables["lat"][:].astype(np.float64).copy()
                                lon = nf.variables["lon"][:].astype(np.float64).copy()
                                pk = [k for k in nf.variables if "plev" in k and "bnds" not in k][0]
                                tk = [k for k in nf.variables if "tau" in k and "bnds" not in k][0]
                                plev = nf.variables[pk][:].astype(np.float64).copy()
                                tau = nf.variables[tk][:].astype(np.float64).copy()
                                if np.nanmean(np.nansum(a[0], axis=(0, 1))) < 2.0:
                                    a = a * 100.0
                                dims = list(nf.variables["clisccp"].dimensions)
                                assert len(dims) == 5, f"Unexpected clisccp dims: {dims}"
                                d1, d2 = dims[1].lower(), dims[2].lower()
                                assert ("tau" in d1 and "plev" in d2) or ("plev" in d1 and "tau" in d2), \
                                    f"Could not unambiguously identify tau/plev axes in {title}: dims={dims}"
                                if "tau" in d1 and "plev" in d2:
                                    a = np.transpose(a, (0, 2, 1, 3, 4))
                                if plev[0] < plev[-1]:
                                    a = a[:, ::-1, :, :, :]
                                    plev = plev[::-1]
                                if tau[0] > tau[-1]:
                                    a = a[:, :, ::-1, :, :]
                                    tau = tau[::-1]
                                assert plev[0] > plev[-1] and tau[0] < tau[-1]
                                c_parts.append(a); y_parts.append(ys[sel]); m_parts.append(ms[sel])
                    ok = True; break
                except Exception as e:
                    continue
                finally:
                    if os.path.exists(local): os.remove(local)
            if not ok:
                print(f"    FAILED download {title}", flush=True)
                return []
    if not c_parts:
        return []
    C = np.concatenate(c_parts, axis=0)  # (T, p=7, tau=7, nlat, nlon) in %
    yrs = np.concatenate(y_parts); mos = np.concatenate(m_parts)
    C = np.nan_to_num(C, nan=0.0)
    # Build monthly climatology over 2001-2014 (common baseline for all experiments!)
    clim_mask = (yrs >= 2001) & (yrs <= 2014)
    C_clim = np.zeros((12, 7, 7, len(lat), len(lon)), dtype=np.float64)
    for m in range(12):
        mm = clim_mask & (mos == m + 1)
        if mm.any():
            C_clim[m] = C[mm].mean(axis=0)
    dC = C - C_clim[mos - 1]  # (T, 7, 7, nlat, nlon)

    K_sw, K_lw = map_kernels_to_grid(swk, lwk, klat, kalb, lat, lon, alb_clim, alb_lat, alb_lon)

    # Decompose for ALL (0..7), LOW (p > 680 hPa -> indices 0,1 [900, 740 hPa]), NONLOW (indices 2..7 [<=620 hPa])
    # Exact Zelinka et al. (2012/2013/2016) decomposition per month m:
    # K = K0 + Kp + Kt + Kres
    # where C0 = sum_{p,t} C_clim, K0 = sum_{p,t} K * C_clim / C0  (weighted by climatological distribution -> AMT)
    # More cleanly (Zelinka 2013 Eq. 2-6):
    #   AMT = K0 * dC_tot, where dC_tot = sum_{p,t} dC, K0 = sum_{p,t}(K * C_clim) / C0
    #   Let K' = K - K0, and dC* = dC - (C_clim / C0) * dC_tot (pure distribution shift at fixed total cloud amount!)
    #   Sum_{p,t} K' * dC* = ALT + TAU + RES where:
    #     K_p(p) = sum_t (K'(p,t) * C_clim(p,t)) / sum_t C_clim(p,t)   -> ALT = sum_p K_p(p) * sum_t dC*(p,t)
    #     K_t(t) = sum_p (K'(p,t) * C_clim(p,t)) / sum_p C_clim(p,t)   -> TAU = sum_t K_t(t) * sum_p dC*(p,t)
    #     RES = TOT - AMT - ALT - TAU
    # Verify exact closure: TOT = AMT + ALT + TAU + RES identically!
    # Note: for LOW vs NONLOW, apply Zelinka (2016) separately within the Low (2x7) and Non-Low (5x7) partitions!
    rows = []
    for rad_name, K_full in [("SW", K_sw), ("LW", K_lw)]:
        for band_name, p_idx in [("ALL", slice(0, 7)), ("LOW", slice(0, 2)), ("NONLOW", slice(2, 7))]:
            Kb = K_full[:, p_idx, :, :, :]   # (12, np_b, 7, nlat, nlon)
            Cb = C_clim[:, p_idx, :, :, :]   # (12, np_b, 7, nlat, nlon)
            dCb = dC[:, p_idx, :, :, :]      # (T, np_b, 7, nlat, nlon)

            # Climatological weights
            C0 = np.sum(Cb, axis=(1, 2), keepdims=True)  # (12, 1, 1, nlat, nlon)
            C0_safe = np.where(C0 > 1e-6, C0, 1.0)
            # K0 (12, 1, 1, nlat, nlon)
            K0 = np.where(C0 > 1e-6, np.sum(Kb * Cb, axis=(1, 2), keepdims=True) / C0_safe, np.mean(Kb, axis=(1, 2), keepdims=True))
            Kp_res = Kb - K0  # (12, np_b, 7, nlat, nlon)
            # Marginal distributions of C_clim along p and tau
            Cp_marg = np.sum(Cb, axis=2, keepdims=True)  # (12, np_b, 1, nlat, nlon)
            Ct_marg = np.sum(Cb, axis=1, keepdims=True)  # (12, 1, 7, nlat, nlon)
            # Zelinka (2013) orthogonalized 1D kernels K_p (function of p only) and K_t (function of tau only):
            # Weight by climatological tau-distribution sum_p(Cb)/C0 and p-distribution sum_t(Cb)/C0!
            # Exact Zelinka 2013 Eq. (4)-(5):
            #   K_p(p) = sum_t [ K'(p,t) * (sum_{p'} Cb(p',t) / C0) ]
            #   K_t(t) = sum_p [ K'(p,t) * (sum_{t'} Cb(p,t') / C0) ]
            w_t = np.where(C0 > 1e-6, Ct_marg / C0_safe, 1.0 / 7.0)
            w_p = np.where(C0 > 1e-6, Cp_marg / C0_safe, 1.0 / Cb.shape[1])
            K_p = np.sum(Kp_res * w_t, axis=2)  # (12, np_b, nlat, nlon)
            K_t = np.sum(Kp_res * w_p, axis=1)  # (12, 7, nlat, nlon)

            # Compute time series fields (T, nlat, nlon)
            mi = mos - 1
            tot = np.sum(Kb[mi] * dCb, axis=(1, 2))
            dC_tot = np.sum(dCb, axis=(1, 2))  # (T, nlat, nlon)
            amt = K0[mi, 0, 0] * dC_tot
            # dC* = dC - (Cb/C0) * dC_tot
            frac = np.where(C0 > 1e-6, Cb / C0_safe, 0.0)
            dC_star = dCb - frac[mi] * dC_tot[:, None, None, :, :]
            alt = np.sum(K_p[mi] * np.sum(dC_star, axis=2), axis=1)
            tau_c = np.sum(K_t[mi] * np.sum(dC_star, axis=1), axis=1)
            res = tot - amt - alt - tau_c

            comps = {"TOT": tot, "AMT": amt, "ALT": alt, "TAU": tau_c, "RES": res}
            if band_name == "LOW":
                # Also save low-cloud fraction anomaly dC_tot (%)
                comps["CF"] = dC_tot
            for cname, field in comps.items():
                rm = region_means_fast(field, lat, lon)
                vname = f"{rad_name}_{band_name}_{cname}"
                for reg, s in rm.items():
                    for i in range(len(yrs)):
                        rows.append((model, exp_label, used_mem, int(yrs[i]), int(mos[i]), vname, reg, float(s[i])))
    return rows

def pack_crk_bundle(df, out_path):
    """Pack clisccp CRK long-format DataFrame into pickle-free float32 .npz bundle."""
    key_cols = ["model", "exp", "member", "var", "region"]
    df = df.sort_values(key_cols + ["year", "month"])
    val_list, offsets, y0s, m0s, lens, keys = [], [0], [], [], [], []
    for k, sub in df.groupby(key_cols, sort=False):
        ys = sub["year"].values; ms = sub["month"].values; vs = sub["val"].values.astype(np.float32)
        ym_idx = ys * 12 + (ms - 1)
        assert len(ym_idx) <= 1 or np.all(np.diff(ym_idx) == 1), f"Non-consecutive months in {k}"
        keys.append(k); val_list.append(vs); offsets.append(offsets[-1] + len(vs))
        y0s.append(int(ys[0])); m0s.append(int(ms[0])); lens.append(len(vs))
    meta_df = pd.DataFrame(keys, columns=key_cols)
    save_dict = {"vals": np.concatenate(val_list).astype(np.float32),
                 "offset": np.array(offsets[:-1], dtype=np.int64),
                 "length": np.array(lens, dtype=np.int32),
                 "y0": np.array(y0s, dtype=np.int16), "m0": np.array(m0s, dtype=np.int8)}
    for c in key_cols:
        save_dict[f"col_{c}"] = np.array(meta_df[c].astype(str).tolist(), dtype="U32")
    np.savez_compressed(out_path, **save_dict)
    print(f"  Packed {out_path}: {len(keys):,} series -> {os.path.getsize(out_path)/1e6:.2f} MB", flush=True)

def main():
    t0 = time.time()
    alb_clim, alb_lat, alb_lon = load_ceres_alb_clim()
    swk, lwk, klat, kp, ktau, kalb = load_zelinka_kernels()
    all_rows = []

    # Exact amip vs amip-piForcing clisccp overlap (2000-2014)
    # Use matched members where available so CRK compares directly against monthly CRE!
    targets = [
        ("CanESM5", "amip", "r1i1p2f1"),
        ("CanESM5", "amip-piForcing", "r1i1p2f1"),
        ("HadGEM3-GC31-LL", "amip", "r1i1p1f3"),
        ("HadGEM3-GC31-LL", "amip-piForcing", "r1i1p1f3"),
        ("MRI-ESM2-0", "amip", "r1i1p1f1"),
        ("MRI-ESM2-0", "amip-piForcing", "r1i1p1f1"),
        ("CNRM-CM6-1", "amip", "r1i1p1f2"),
        ("IPSL-CM6A-LR", "amip", "r1i1p1f1"),
        ("IPSL-CM6A-LR", "amip-piForcing", "r1i1p1f1"),
    ]
    print("=== PILLAR 4: clisccp + ZELINKA CRK DECOMPOSITION (FIXED tau<->plev AXIS) ===", flush=True)
    for m, exp, mem in targets:
        r = fetch_clisccp_and_decompose(m, exp, [(exp, mem, 2000, 2014)], swk, lwk, klat, kp, kalb, alb_clim, alb_lat, alb_lon)
        all_rows.extend(r)
        print(f"  {m:16s} {exp:15s}: +{len(r)} rows [{time.time()-t0:.0f}s]", flush=True)

    df = pd.DataFrame(all_rows, columns=["model", "exp", "member", "year", "month", "var", "region", "val"])
    pack_crk_bundle(df, f"{OUT}/cmip6_clisccp_crk_bundle.npz")
    print(f"DONE Pillar 4! total rows={len(df)} in {time.time()-t0:.0f}s")

if __name__ == "__main__":
    main()

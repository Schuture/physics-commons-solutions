#!/usr/bin/env python3
"""Download and process SST (ERSSTv5, OISSTv2, COBE2) and atmospheric reanalyses
(NCEP-1, NCEP-DOE R2) into compact 5x5 deg monthly arrays (1982-01 to 2024-12)
aligned with the Scott/Myers 5x5 grid (lat -87.5..87.5, lon -177.5..177.5).
Raw NetCDF files are deleted after extraction to keep disk usage minimal.
"""
import os, sys, subprocess, datetime
import numpy as np
import h5py
from scipy.io import netcdf_file

OUT_DIR = ".tmp/cloud-obs/data"
RAW_DIR = ".tmp/cloud-obs/raw_reanal"
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(RAW_DIR, exist_ok=True)

TARGET_LAT = np.arange(-87.5, 90.0, 5.0)   # 36
TARGET_LON = np.arange(-177.5, 180.0, 5.0) # 72
START_YM = (1982, 1)
END_YM = (2024, 12)
N_MON = (END_YM[0] - START_YM[0]) * 12 + (END_YM[1] - START_YM[1]) + 1  # 516
YEARS = np.array([START_YM[0] + m // 12 for m in range(N_MON)], dtype=np.int32)
MONTHS = np.array([1 + m % 12 for m in range(N_MON)], dtype=np.int32)

def download(url, dest):
    import time
    if os.path.exists(dest) and os.path.getsize(dest) > 10000:
        return dest
    print(f"Downloading {url}", flush=True)
    for attempt in range(5):
        r = subprocess.run(["curl", "-sfL", "--retry", "3", "--retry-delay", "3", "--max-time", "180", "-o", dest, url])
        if r.returncode == 0 and os.path.exists(dest) and os.path.getsize(dest) > 1000:
            time.sleep(0.5)
            return dest
        print(f"  retry {attempt+1} (rc={r.returncode}) for {url}", flush=True)
        if os.path.exists(dest):
            os.remove(dest)
        time.sleep(5.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download {url}")

def read_nc(path, var, level_val=None):
    """Read variable from NetCDF3 or NetCDF4/HDF5 file, returning (data, lat, lon, time_ym)."""
    try:
        with h5py.File(path, "r") as f:
            lat = np.array(f["lat"][:], dtype=np.float64)
            lon = np.array(f["lon"][:], dtype=np.float64)
            t = np.array(f["time"][:], dtype=np.float64)
            tunits = f["time"].attrs.get("units", b"")
            if isinstance(tunits, bytes):
                tunits = tunits.decode("ascii", "ignore")
            v = f[var]
            attrs = dict(v.attrs)
            if level_val is not None:
                levs = np.array(f["level"][:], dtype=np.float64)
                idx = int(np.argmin(np.abs(levs - level_val)))
                assert abs(levs[idx] - level_val) < 1e-3, f"level {level_val} not found in {levs}"
                arr = np.array(v[:, idx, :, :], dtype=np.float64)
            else:
                arr = np.array(v[:], dtype=np.float64)
            sf = float(np.atleast_1d(attrs.get("scale_factor", 1.0))[0])
            ao = float(np.atleast_1d(attrs.get("add_offset", 0.0))[0])
            fv = attrs.get("_FillValue", attrs.get("missing_value", None))
            if fv is not None:
                fv = float(np.atleast_1d(fv)[0])
                arr = np.where(arr == fv, np.nan, arr)
            mv = attrs.get("missing_value", None)
            if mv is not None:
                mv = float(np.atleast_1d(mv)[0])
                arr = np.where(arr == mv, np.nan, arr)
            if sf != 1.0 or ao != 0.0:
                arr = arr * sf + ao
            vr = attrs.get("valid_range", None)
            if vr is not None and len(vr) == 2:
                # only mask extreme out-of-range after unpacking
                arr = np.where(np.abs(arr) > 1e8, np.nan, arr)
    except OSError:
        with netcdf_file(path, "r", mmap=False) as f:
            lat = np.array(f.variables["lat"].data, dtype=np.float64)
            lon = np.array(f.variables["lon"].data, dtype=np.float64)
            t = np.array(f.variables["time"].data, dtype=np.float64)
            tunits = f.variables["time"]._attributes.get("units", b"")
            if isinstance(tunits, bytes):
                tunits = tunits.decode("ascii", "ignore")
            v = f.variables[var]
            attrs = dict(v._attributes)
            if level_val is not None:
                levs = np.array(f.variables["level"].data, dtype=np.float64)
                idx = int(np.argmin(np.abs(levs - level_val)))
                assert abs(levs[idx] - level_val) < 1e-3, f"level {level_val} not found in {levs}"
                arr = np.array(v.data[:, idx, :, :], dtype=np.float64)
            else:
                arr = np.array(v.data[:], dtype=np.float64)
            sf = float(np.atleast_1d(attrs.get("scale_factor", 1.0))[0])
            ao = float(np.atleast_1d(attrs.get("add_offset", 0.0))[0])
            for mk in ("_FillValue", "missing_value"):
                if mk in attrs:
                    mv = float(np.atleast_1d(attrs[mk])[0])
                    arr = np.where(arr == mv, np.nan, arr)
            if sf != 1.0 or ao != 0.0:
                arr = arr * sf + ao
            arr = np.where(np.abs(arr) > 1e8, np.nan, arr)

    # Squeeze singleton level dimension (e.g., NCEP-2 air.2m, uwnd.10m have shape (T, 1, lat, lon))
    if arr.ndim == 4 and arr.shape[1] == 1:
        arr = arr[:, 0, :, :]

    # Parse time units: "days since YYYY-MM-DD ..." or "hours since YYYY-MM-DD ..."
    parts = tunits.strip().split()
    unit = parts[0].lower()
    ymd = parts[2].split("-")
    y0, m0, d0 = int(ymd[0]), int(ymd[1]), int(ymd[2].split("T")[0])
    # Handle 1800-01-01 with days/hours properly
    base = datetime.datetime(y0, m0, d0)
    ym = []
    for val in t:
        if "hour" in unit:
            dt = base + datetime.timedelta(hours=float(val))
        elif "day" in unit:
            dt = base + datetime.timedelta(days=float(val))
        else:
            raise ValueError(f"Unknown time unit: {tunits}")
        ym.append((dt.year, dt.month))

    # Ensure lat ascending (-90..90) and lon in [-180, 180) ascending
    if lat[0] > lat[-1]:
        lat = lat[::-1]
        arr = arr[:, ::-1, :]
    lon = ((lon + 180.0) % 360.0) - 180.0
    order = np.argsort(lon)
    lon = lon[order]
    arr = arr[:, :, order]
    # Mask NOAA standard missing sentinel if left over
    arr = np.where((arr < -9e30) | (arr > 9e30), np.nan, arr)
    return arr, lat, lon, ym

def subset_time(arr, ym):
    out = np.full((N_MON, arr.shape[1], arr.shape[2]), np.nan, dtype=np.float64)
    ym_to_idx = {k: i for i, k in enumerate(ym)}
    for m in range(N_MON):
        k = (int(YEARS[m]), int(MONTHS[m]))
        if k in ym_to_idx:
            out[m] = arr[ym_to_idx[k]]
    return out

def bin_to_5deg(arr, lat, lon):
    """Area-weighted (cos lat) bin average onto TARGET_LAT x TARGET_LON (5x5 deg)."""
    out = np.full((arr.shape[0], 36, 72), np.nan, dtype=np.float64)
    wlat = np.cos(np.deg2rad(lat))
    for i, lc in enumerate(TARGET_LAT):
        lmask = (lat >= lc - 2.5) & (lat < lc + 2.5) if i < 35 else (lat >= lc - 2.5) & (lat <= lc + 2.5)
        if not np.any(lmask):
            continue
        wl = wlat[lmask]
        sub_l = arr[:, lmask, :]
        for j, oc in enumerate(TARGET_LON):
            omask = (lon >= oc - 2.5) & (lon < oc + 2.5) if j < 71 else (lon >= oc - 2.5) & (lon <= oc + 2.5)
            if not np.any(omask):
                continue
            sub = sub_l[:, :, omask]  # (T, nl, no)
            w2 = np.broadcast_to(wl[:, None], (sub.shape[1], sub.shape[2]))
            valid = np.isfinite(sub)
            ws = np.where(valid, w2[None, :, :], 0.0)
            wsum = ws.sum(axis=(1, 2))
            ssum = np.where(valid, sub * w2[None, :, :], 0.0).sum(axis=(1, 2))
            out[:, i, j] = np.where(wsum > 0, ssum / np.where(wsum > 0, wsum, 1.0), np.nan)
    return out

def calc_EIS(tas_K, slp_Pa, T700_K, z700_m, rh_sfc=0.80):
    """Wood & Bretherton (2006) EIS, exact match to tamyers/qin calc_EIS.py."""
    es = 6.11 * np.exp((2.5e6 / 461.0) * (1.0 / 273.15 - 1.0 / tas_K))
    e = es * rh_sfc
    Td = 1.0 / (1.0 / 273.15 - (461.0 / 2.5e6) * np.log(np.maximum(e, 1e-6) / 6.11))
    p_LCL = slp_Pa * (((tas_K - Td) / 223.15) + 1.0) ** (-3.5)
    T_LCL = tas_K * (((tas_K - Td) / 223.15) + 1.0) ** (-1.0)
    LCL = ((287.0 * (tas_K + T_LCL) / 2.0) / 9.8) * np.log(slp_Pa / p_LCL)
    theta700 = T700_K * (1000.0 / 700.0) ** (287.0 / 1004.0)
    theta_slp = tas_K * (1000.0 / (slp_Pa * 0.01)) ** (287.0 / 1004.0)
    LTS = theta700 - theta_slp
    T_bar = 0.5 * (tas_K + T700_K)
    es_bar = 6.11 * np.exp((2.5e6 / 461.0) * (1.0 / 273.15 - 1.0 / T_bar))
    qs_bar = 0.622 * es_bar / np.maximum(850.0 - es_bar, 1.0)
    Lv = 2.5e6
    gamma_m = (9.8 / 1004.0) * (1.0 - (1.0 + Lv * qs_bar / (287.0 * T_bar)) / (1.0 + (Lv ** 2) * qs_bar / (1004.0 * 461.0 * T_bar ** 2)))
    EIS = LTS - gamma_m * (z700_m - LCL)
    return EIS, LTS

def calc_adv_K_day(u, v, S_K, lat, lon):
    """Centered-difference horizontal advection -u dS/dx - v dS/dy in K/day."""
    R = 6.37e6
    # Periodic lon (already sorted -180..180 ascending, uniform spacing)
    dlon = np.deg2rad(np.roll(lon, -1) - np.roll(lon, 1))
    dlon = np.where(dlon < 0, dlon + 2.0 * np.pi, dlon)
    dx = R * np.cos(np.deg2rad(lat))[:, None] * dlon[None, :]
    dS_lon = np.roll(S_K, -1, axis=2) - np.roll(S_K, 1, axis=2)
    zadv = -u * (dS_lon / dx[None, :, :])
    # Lat: non-periodic edges use one-sided difference
    dlat = np.empty_like(lat)
    dlat[1:-1] = np.deg2rad(lat[2:] - lat[:-2])
    dlat[0] = np.deg2rad(lat[1] - lat[0])
    dlat[-1] = np.deg2rad(lat[-1] - lat[-2])
    dy = R * dlat
    dS_lat = np.empty_like(S_K)
    dS_lat[:, 1:-1, :] = S_K[:, 2:, :] - S_K[:, :-2, :]
    dS_lat[:, 0, :] = S_K[:, 1, :] - S_K[:, 0, :]
    dS_lat[:, -1, :] = S_K[:, -1, :] - S_K[:, -2, :]
    madv = -v * (dS_lat / dy[None, :, None])
    return (zadv + madv) * 86400.0  # K/day

def interp_to_2p5(arr, lat, lon):
    """Bilinear-free block average onto regular 2.5x2.5 grid (-90..90, -177.5..180)."""
    # NCEP is already 2.5 deg (-90..90, -180..177.5)
    tlat = np.arange(-90.0, 90.1, 2.5)
    tlon = np.arange(-180.0, 180.0, 2.5)
    # Regrid SST from 2x2 or 1x1 to 2.5x2.5 via bin avg
    out = np.full((arr.shape[0], len(tlat), len(tlon)), np.nan, dtype=np.float64)
    wlat = np.cos(np.deg2rad(lat))
    for i, lc in enumerate(tlat):
        lm = (lat >= lc - 1.25) & (lat < lc + 1.25) if i < len(tlat)-1 else (lat >= lc - 1.25) & (lat <= lc + 1.25)
        if not np.any(lm): continue
        sub_l = arr[:, lm, :]
        wl = wlat[lm]
        for j, oc in enumerate(tlon):
            om = (lon >= oc - 1.25) & (lon < oc + 1.25)
            if not np.any(om): continue
            sub = sub_l[:, :, om]
            w2 = np.broadcast_to(wl[:, None], sub.shape[1:])
            v = np.isfinite(sub)
            ws = np.where(v, w2[None,:,:], 0.0).sum(axis=(1,2))
            ss = np.where(v, sub*w2[None,:,:], 0.0).sum(axis=(1,2))
            out[:, i, j] = np.where(ws > 0, ss / np.where(ws > 0, ws, 1.0), np.nan)
    return out, tlat, tlon

save = {"years": YEARS, "months": MONTHS, "lat": TARGET_LAT, "lon": TARGET_LON}

# 1. SST datasets (cached in ckpt_sst.npz)
sst_ck = f"{OUT_DIR}/ckpt_sst.npz"
if os.path.exists(sst_ck):
    z = np.load(sst_ck)
    for k in z.files:
        save[k] = z[k]
    ocean_5 = save["ocean_frac"].astype(np.float64)
    # Build 2.5-deg ERSST/OISST by simple repeat/interp from 5-deg only if needed; wait re-download sst only if no ckpt
    sst_2p5 = {"ersst": z["s25_ersst"].astype(np.float64), "oisst": z["s25_oisst"].astype(np.float64)}
    print("Loaded cached SST checkpoint", flush=True)
else:
    sst_specs = [
        ("ersst", "https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v5/sst.mnmean.nc", "sst"),
        ("oisst", "https://downloads.psl.noaa.gov/Datasets/noaa.oisst.v2/sst.mnmean.nc", "sst"),
        ("cobe2", "https://downloads.psl.noaa.gov/Datasets/COBE2/sst.mon.mean.nc", "sst"),
    ]
    lsm_p = download("https://downloads.psl.noaa.gov/Datasets/noaa.oisst.v2/lsmask.nc", f"{RAW_DIR}/oisst_lsmask.nc")
    lsm_arr, lsm_lat, lsm_lon, _ = read_nc(lsm_p, "mask")
    oisst_ocean = lsm_arr[0] > 0.5
    print("OISST lsmask unique/mean:", np.unique(lsm_arr[0])[:5], "frac==1:", np.mean(lsm_arr[0]==1), flush=True)
    if np.mean(oisst_ocean) < 0.5:
        oisst_ocean = ~oisst_ocean
    ocean_5 = bin_to_5deg(oisst_ocean[None, :, :].astype(float), lsm_lat, lsm_lon)[0]
    save["ocean_frac"] = ocean_5.astype(np.float32)

    sst_2p5 = {}
    for tag, url, var in sst_specs:
        p = download(url, f"{RAW_DIR}/{tag}.nc")
        arr, lat, lon, ym = read_nc(p, var)
        arr = subset_time(arr, ym)
        if tag == "oisst":
            arr = np.where(oisst_ocean[None, :, :], arr, np.nan)
        med = np.nanmedian(arr)
        if med < 100.0:
            arr = arr + 273.15
        print(f"SST {tag}: med={np.nanmedian(arr):.2f} K, valid frac 2005={np.mean(np.isfinite(arr[276])):.3f}", flush=True)
        save[f"sst_{tag}"] = bin_to_5deg(arr, lat, lon).astype(np.float32)
        s25, lat25, lon25 = interp_to_2p5(arr, lat, lon)
        sst_2p5[tag] = s25
        os.remove(p)
    os.remove(lsm_p)
    np.savez_compressed(sst_ck, ocean_frac=save["ocean_frac"], sst_ersst=save["sst_ersst"], sst_oisst=save["sst_oisst"], sst_cobe2=save["sst_cobe2"],
                        s25_ersst=sst_2p5["ersst"].astype(np.float32), s25_oisst=sst_2p5["oisst"].astype(np.float32))
    print("Saved SST checkpoint", flush=True)

print("ocean_frac global mean:", np.nanmean(ocean_5), "20S-20N:", np.nanmean(ocean_5[14:22, :]), flush=True)

# 2. Reanalyses: NCEP-1 and NCEP-2
def process_reanal(tag, base_p, base_s, s_vars, tas_var, u_var, v_var, w_var, slp_var, tas_from_p=False):
    print(f"=== Processing {tag} ===", flush=True)
    # Pressure-level vars
    def dl_read_p(fname, var, lev):
        p = download(f"{base_p}/{fname}", f"{RAW_DIR}/{tag}_{fname}")
        arr, lat, lon, ym = read_nc(p, var, lev)
        arr = subset_time(arr, ym)
        return p, arr, lat, lon

    p_air, T700, lat, lon = dl_read_p("air.mon.mean.nc", "air", 700.0)
    T1000_raw, _, _, ym_t1000 = read_nc(p_air, "air", 1000.0)
    T1000 = subset_time(T1000_raw, ym_t1000)
    os.remove(p_air)
    if np.nanmedian(T700) < 100.0: T700 += 273.15
    if np.nanmedian(T1000) < 100.0: T1000 += 273.15

    p_hgt, z700, _, _ = dl_read_p("hgt.mon.mean.nc", "hgt", 700.0)
    os.remove(p_hgt)

    p_omg, omg700, _, _ = dl_read_p("omega.mon.mean.nc", "omega", 700.0)
    omg500_raw, _, _, ym_o = read_nc(p_omg, "omega", 500.0)
    omg500 = subset_time(omg500_raw, ym_o)
    os.remove(p_omg)
    # Pa/s -> hPa/day (1 Pa/s = 864 hPa/day)
    omg700 *= 864.0
    omg500 *= 864.0

    p_rh, rh700, _, _ = dl_read_p("rhum.mon.mean.nc", "rhum", 700.0)
    os.remove(p_rh)

    # Surface vars (slp_var may be full URL or filename under base_s)
    slp_url = slp_var[0] if slp_var[0].startswith("http") else f"{base_s}/{slp_var[0]}"
    slp_fn = os.path.basename(slp_url)
    ps_slp = download(slp_url, f"{RAW_DIR}/{tag}_{slp_fn}")
    slp, slat, slon, sym = read_nc(ps_slp, slp_var[1])
    slp = subset_time(slp, sym)
    os.remove(ps_slp)
    if np.nanmedian(slp) < 2000.0: slp *= 100.0  # hPa -> Pa

    ps_t = download(f"{base_s}/{tas_var[0]}", f"{RAW_DIR}/{tag}_{tas_var[0]}")
    tas, tlat, tlon, tym = read_nc(ps_t, tas_var[1])
    tas = subset_time(tas, tym)
    os.remove(ps_t)
    if np.nanmedian(tas) < 100.0: tas += 273.15

    ps_u = download(f"{base_s}/{u_var[0]}", f"{RAW_DIR}/{tag}_{u_var[0]}")
    u10, ulat, ulon, uym = read_nc(ps_u, u_var[1])
    u10 = subset_time(u10, uym)
    os.remove(ps_u)

    ps_v = download(f"{base_s}/{v_var[0]}", f"{RAW_DIR}/{tag}_{v_var[0]}")
    v10, _, _, vym = read_nc(ps_v, v_var[1])
    v10 = subset_time(v10, vym)
    os.remove(ps_v)

    ps_w = download(f"{base_s}/{w_var[0]}", f"{RAW_DIR}/{tag}_{w_var[0]}")
    ws10, _, _, wym = read_nc(ps_w, w_var[1])
    ws10 = subset_time(ws10, wym)
    os.remove(ps_w)

    # Regrid gaussian surface vars to 2.5 deg NCEP grid if shapes differ
    if tas.shape[1:] != T700.shape[1:]:
        tas, _, _ = interp_to_2p5(tas, tlat, tlon)
    if u10.shape[1:] != T700.shape[1:]:
        u10, _, _ = interp_to_2p5(u10, ulat, ulon)
        v10, _, _ = interp_to_2p5(v10, ulat, ulon)
        ws10, _, _ = interp_to_2p5(ws10, ulat, ulon)
    if slp.shape[1:] != T700.shape[1:]:
        slp, _, _ = interp_to_2p5(slp, slat, slon)

    # Compute EIS and LTS on 2.5 deg grid, then bin to 5 deg
    eis, lts = calc_EIS(tas, slp, T700, z700)
    # Also compute EIS using OISST SST in place of tas (sensitivity!)
    # Use ERSST for full 1982-2024 SST advection on 2.5 deg grid (match Scott et al. 2020: -u·grad(SST))
    tadv_ersst = calc_adv_K_day(u10, v10, sst_2p5["ersst"], lat, lon)
    tadv_oisst = calc_adv_K_day(u10, v10, sst_2p5["oisst"], lat, lon)
    tadv_tas = calc_adv_K_day(u10, v10, tas, lat, lon)
    # Also compute EIS using 1000 hPa air temp as check
    eis_t1000, _ = calc_EIS(T1000, slp, T700, z700)

    # Bin all to 5x5 deg
    for k, a in [
        ("eis", eis), ("eis_t1000", eis_t1000), ("lts", lts),
        ("tadv", tadv_ersst), ("tadv_oisst", tadv_oisst), ("tadv_tas", tadv_tas),
        ("rh700", rh700), ("omega700", omg700), ("omega500", omg500),
        ("ws", ws10), ("tas", tas), ("T700", T700), ("z700", z700), ("slp", slp),
    ]:
        save[f"{tag}_{k}"] = bin_to_5deg(a, lat, lon).astype(np.float32)

    print(f"{tag} summary (2003-2018 global mean): EIS={np.nanmean(save[f'{tag}_eis'][252:444]):.2f} K, "
          f"T700={np.nanmean(save[f'{tag}_T700'][252:444]):.2f} K, "
          f"RH700={np.nanmean(save[f'{tag}_rh700'][252:444]):.1f}%, "
          f"omg700={np.nanmean(save[f'{tag}_omega700'][252:444]):.1f} hPa/d, "
          f"WS={np.nanmean(save[f'{tag}_ws'][252:444]):.2f} m/s, "
          f"Tadv_ocean={np.nanmean(save[f'{tag}_tadv'][252:444]):.3f} K/d", flush=True)

    # Save intermediate checkpoint per reanalysis
    sub = {k: v for k, v in save.items() if k.startswith(f"{tag}_")}
    np.savez_compressed(f"{OUT_DIR}/ckpt_{tag}.npz", **sub)
    print(f"{tag} checkpoint saved!", flush=True)

for rtag, args in [
    ("ncep1", ("https://downloads.psl.noaa.gov/Datasets/ncep.reanalysis.derived/pressure",
               "https://downloads.psl.noaa.gov/Datasets/ncep.reanalysis.derived/surface",
               None, ("air.sig995.mon.mean.nc","air"), ("uwnd.sig995.mon.mean.nc","uwnd"),
               ("vwnd.sig995.mon.mean.nc","vwnd"), ("wspd.sig995.mon.mean.nc","wspd"), ("slp.mon.mean.nc","slp"))),
    ("ncep2", ("https://downloads.psl.noaa.gov/Datasets/ncep.reanalysis2.derived/pressure",
               "https://downloads.psl.noaa.gov/Datasets/ncep.reanalysis2.derived/gaussian_grid",
               None, ("air.2m.mon.mean.nc","air"), ("uwnd.10m.mon.mean.nc","uwnd"),
               ("vwnd.10m.mon.mean.nc","vwnd"), ("wspd.10m.mon.mean.nc","wspd"),
               ("https://downloads.psl.noaa.gov/Datasets/ncep.reanalysis2.derived/surface/mslp.mon.mean.nc","mslp"))),
]:
    rck = f"{OUT_DIR}/ckpt_{rtag}.npz"
    if os.path.exists(rck):
        z = np.load(rck)
        for k in z.files: save[k] = z[k]
        print(f"Loaded cached {rtag} checkpoint", flush=True)
    else:
        process_reanal(rtag, *args)

# Save compact 5x5 deg dataset
out_path = f"{OUT_DIR}/reanalysis_sst_5deg.npz"
np.savez_compressed(out_path, **save)
print(f"Saved {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB), keys={len(save)}", flush=True)

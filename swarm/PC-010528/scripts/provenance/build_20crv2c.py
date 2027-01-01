#!/usr/bin/env python3
"""Download NOAA-CIRES 20th Century Reanalysis v2c (20CRv2c, 1982-01 to 2014-12,
surface-pressure-only assimilation with no upper-air radiosonde or satellite
radiance assimilation) and bin onto the Scott/Myers 5x5 deg grid (|lat| <= 65
retained), writing directly to data/reanalysis_20crv2c_5deg.npz.

Raw NetCDF-4 files are sliced to 1982-2014 on read (low RAM) and deleted
immediately after extraction.
"""
import os, subprocess, datetime, tempfile, shutil, time
import numpy as np
import h5py

_HERE = os.path.dirname(os.path.abspath(__file__))
_SUB = os.path.dirname(os.path.dirname(_HERE))
OUT_DIR = os.path.join(_SUB, "data")
os.makedirs(OUT_DIR, exist_ok=True)
RAW_DIR = tempfile.mkdtemp(prefix="pc010528_20cr_")

TARGET_LAT = np.arange(-87.5, 90.0, 5.0)
TARGET_LON = np.arange(-177.5, 180.0, 5.0)
KEEP_LAT = np.abs(TARGET_LAT) <= 65.0
START_YM = (1982, 1)
END_YM = (2014, 12)
N_MON = (END_YM[0] - START_YM[0]) * 12 + (END_YM[1] - START_YM[1]) + 1  # 396
YEARS = np.array([START_YM[0] + m // 12 for m in range(N_MON)], dtype=np.int32)
MONTHS = np.array([1 + m % 12 for m in range(N_MON)], dtype=np.int32)

PSL_MIRRORS = [
    "ftp://ftp2.psl.noaa.gov/Datasets",
    "https://downloads.psl.noaa.gov/Datasets",
]


def download_psl(rel_path, dest):
    for base in PSL_MIRRORS:
        url = f"{base}/{rel_path}"
        print(f"Downloading {url}", flush=True)
        for attempt in range(3):
            r = subprocess.run(["curl", "-sfL", "--max-time", "300", "-o", dest, url])
            if r.returncode == 0 and os.path.exists(dest) and os.path.getsize(dest) > 10000:
                return dest
            if os.path.exists(dest):
                os.remove(dest)
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download {rel_path}")


def read_h5_subset(path, var, level_val=None):
    """Read only 1982-2014 time slice from HDF5/NetCDF-4 file to keep RAM low."""
    with h5py.File(path, "r") as f:
        lat = np.array(f["lat"][:], dtype=np.float64)
        lon = np.array(f["lon"][:], dtype=np.float64)
        t = np.array(f["time"][:], dtype=np.float64)
        tunits = f["time"].attrs.get("units", b"")
        if isinstance(tunits, bytes):
            tunits = tunits.decode("ascii", "ignore")
        parts = tunits.strip().split()
        unit = parts[0].lower()
        ymd = parts[2].split("-")
        base = datetime.datetime(int(ymd[0]), int(ymd[1]), int(ymd[2].split("T")[0]))
        ym = []
        for val in t:
            dt = base + (datetime.timedelta(hours=float(val)) if "hour" in unit else datetime.timedelta(days=float(val)))
            ym.append((dt.year, dt.month))
        # Find indices matching 1982-2014
        ym_to_i = {k: i for i, k in enumerate(ym)}
        keep_idx = [ym_to_i[(int(y), int(m))] for y, m in zip(YEARS, MONTHS) if (int(y), int(m)) in ym_to_i]
        t0_i, t1_i = min(keep_idx), max(keep_idx) + 1
        sub_ym = ym[t0_i:t1_i]

        v = f[var]
        attrs = dict(v.attrs)
        if level_val is not None:
            levs = np.array(f["level"][:], dtype=np.float64)
            lidx = int(np.argmin(np.abs(levs - level_val)))
            assert abs(levs[lidx] - level_val) < 1e-3, f"level {level_val} not found"
            arr = np.array(v[t0_i:t1_i, lidx, :, :], dtype=np.float64)
        else:
            if v.ndim == 4:
                arr = np.array(v[t0_i:t1_i, 0, :, :], dtype=np.float64)
            else:
                arr = np.array(v[t0_i:t1_i, :, :], dtype=np.float64)

        for mk in ("_FillValue", "missing_value"):
            if mk in attrs:
                fv = float(np.atleast_1d(attrs[mk])[0])
                arr = np.where(arr == fv, np.nan, arr)
        sf = float(np.atleast_1d(attrs.get("scale_factor", 1.0))[0])
        ao = float(np.atleast_1d(attrs.get("add_offset", 0.0))[0])
        if sf != 1.0 or ao != 0.0:
            arr = arr * sf + ao
        arr = np.where((np.abs(arr) > 1e8), np.nan, arr)

    # Align strictly to YEARS/MONTHS
    out = np.full((N_MON, arr.shape[1], arr.shape[2]), np.nan, dtype=np.float64)
    sub_map = {k: i for i, k in enumerate(sub_ym)}
    for m in range(N_MON):
        k = (int(YEARS[m]), int(MONTHS[m]))
        if k in sub_map:
            out[m] = arr[sub_map[k]]

    if lat[0] > lat[-1]:
        lat = lat[::-1]
        out = out[:, ::-1, :]
    lon = ((lon + 180.0) % 360.0) - 180.0
    order = np.argsort(lon)
    lon = lon[order]
    out = out[:, :, order]
    return out, lat, lon


def bin_to_grid(arr, lat, lon, tlat, tlon, dlat_h, dlon_h):
    out = np.full((arr.shape[0], len(tlat), len(tlon)), np.nan, dtype=np.float64)
    wlat = np.cos(np.deg2rad(lat))
    for i, lc in enumerate(tlat):
        lm = (lat >= lc - dlat_h) & (lat < lc + dlat_h) if i < len(tlat) - 1 else (lat >= lc - dlat_h) & (lat <= lc + dlat_h)
        if not np.any(lm):
            continue
        wl = wlat[lm]
        sub_l = arr[:, lm, :]
        for j, oc in enumerate(tlon):
            om = (lon >= oc - dlon_h) & (lon < oc + dlon_h) if j < len(tlon) - 1 else (lon >= oc - dlon_h) & (lon <= oc + dlon_h)
            if not np.any(om):
                continue
            sub = sub_l[:, :, om]
            w2 = np.broadcast_to(wl[:, None], sub.shape[1:])
            v = np.isfinite(sub)
            ws = np.where(v, w2[None, :, :], 0.0).sum(axis=(1, 2))
            ss = np.where(v, np.where(v, sub, 0.0) * w2[None, :, :], 0.0).sum(axis=(1, 2))
            out[:, i, j] = np.where(ws > 0, ss / np.where(ws > 0, ws, 1.0), np.nan)
    return out


def calc_EIS(tas_K, slp_Pa, T700_K, z700_m, rh_sfc=0.80):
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
    gamma_m = (9.8 / 1004.0) * (
        1.0 - (1.0 + Lv * qs_bar / (287.0 * T_bar)) / (1.0 + (Lv ** 2) * qs_bar / (1004.0 * 461.0 * T_bar ** 2))
    )
    return LTS - gamma_m * (z700_m - LCL)


def calc_adv_K_day(u, v, S_K, lat, lon):
    R = 6.37e6
    dlon = np.deg2rad(np.roll(lon, -1) - np.roll(lon, 1))
    dlon = np.where(dlon < 0, dlon + 2.0 * np.pi, dlon)
    dx = R * np.cos(np.deg2rad(lat))[:, None] * dlon[None, :]
    dS_lon = np.roll(S_K, -1, axis=2) - np.roll(S_K, 1, axis=2)
    zadv = -u * (dS_lon / dx[None, :, :])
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
    return (zadv + madv) * 86400.0


def main():
    t0 = time.time()
    try:
        # ERSSTv5 for consistent SST advection -u.grad(SST)
        p_sst = download_psl("noaa.ersst.v5/sst.mnmean.nc", os.path.join(RAW_DIR, "ersst.nc"))
        sst, slat, slon = read_h5_subset(p_sst, "sst")
        os.remove(p_sst)
        if np.nanmedian(sst) < 100.0:
            sst += 273.15

        # Pressure-level 20CRv2c fields (2x2 deg: lat -90..90, lon -180..178)
        p_air = download_psl("20thC_ReanV2c/Monthlies/pressure/air.mon.mean.nc", os.path.join(RAW_DIR, "air.nc"))
        T700, lat, lon = read_h5_subset(p_air, "air", 700.0)
        os.remove(p_air)
        if np.nanmedian(T700) < 100.0:
            T700 += 273.15

        p_hgt = download_psl("20thC_ReanV2c/Monthlies/pressure/hgt.mon.mean.nc", os.path.join(RAW_DIR, "hgt.nc"))
        z700, _, _ = read_h5_subset(p_hgt, "hgt", 700.0)
        os.remove(p_hgt)

        p_omg = download_psl("20thC_ReanV2c/Monthlies/pressure/omega.mon.mean.nc", os.path.join(RAW_DIR, "omega.nc"))
        omg700, _, _ = read_h5_subset(p_omg, "omega", 700.0)
        os.remove(p_omg)
        omg700 *= 864.0

        p_rh = download_psl("20thC_ReanV2c/Monthlies/pressure/rhum.mon.mean.nc", os.path.join(RAW_DIR, "rhum.nc"))
        rh700, _, _ = read_h5_subset(p_rh, "rhum", 700.0)
        os.remove(p_rh)

        p_slp = download_psl("20thC_ReanV2c/Monthlies/monolevel/prmsl.mon.mean.nc", os.path.join(RAW_DIR, "prmsl.nc"))
        slp, _, _ = read_h5_subset(p_slp, "prmsl")
        os.remove(p_slp)
        if np.nanmedian(slp) < 2000.0:
            slp *= 100.0

        p_tas = download_psl("20thC_ReanV2c/Monthlies/gaussian/monolevel/air.2m.mon.mean.nc", os.path.join(RAW_DIR, "air2m.nc"))
        tas, tlat, tlon = read_h5_subset(p_tas, "air")
        os.remove(p_tas)
        if np.nanmedian(tas) < 100.0:
            tas += 273.15

        p_u = download_psl("20thC_ReanV2c/Monthlies/gaussian/monolevel/uwnd.10m.mon.mean.nc", os.path.join(RAW_DIR, "u10.nc"))
        u10, ulat, ulon = read_h5_subset(p_u, "uwnd")
        os.remove(p_u)

        p_v = download_psl("20thC_ReanV2c/Monthlies/gaussian/monolevel/vwnd.10m.mon.mean.nc", os.path.join(RAW_DIR, "v10.nc"))
        v10, _, _ = read_h5_subset(p_v, "vwnd")
        os.remove(p_v)

        p_w = download_psl("20thC_ReanV2c/Monthlies/gaussian/monolevel/wspd.10m.mon.mean.nc", os.path.join(RAW_DIR, "w10.nc"))
        ws10, _, _ = read_h5_subset(p_w, "wspd")
        os.remove(p_w)

        # Regrid gaussian surface vars and ERSST to 20CRv2c 2x2 deg pressure grid
        tas2 = bin_to_grid(tas, tlat, tlon, lat, lon, 1.0, 1.0)
        u2 = bin_to_grid(u10, ulat, ulon, lat, lon, 1.0, 1.0)
        v2 = bin_to_grid(v10, ulat, ulon, lat, lon, 1.0, 1.0)
        w2 = bin_to_grid(ws10, ulat, ulon, lat, lon, 1.0, 1.0)
        sst2 = bin_to_grid(sst, slat, slon, lat, lon, 1.0, 1.0)

        eis = calc_EIS(tas2, slp, T700, z700)
        tadv = calc_adv_K_day(u2, v2, sst2, lat, lon)

        save = {"years": YEARS, "months": MONTHS, "lat": TARGET_LAT, "lon": TARGET_LON}
        for k, a in [
            ("eis", eis), ("tadv", tadv), ("rh700", rh700),
            ("omega700", omg700), ("ws", w2), ("tas", tas2), ("T700", T700),
        ]:
            b5 = bin_to_grid(a, lat, lon, TARGET_LAT, TARGET_LON, 2.5, 2.5).astype(np.float32)
            b5[:, ~KEEP_LAT, :] = np.nan
            save[f"c20_{k}"] = b5

        out_path = os.path.join(OUT_DIR, "reanalysis_20crv2c_5deg.npz")
        np.savez_compressed(out_path, **save)
        print(f"Saved {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB) in {time.time()-t0:.1f}s", flush=True)
    finally:
        shutil.rmtree(RAW_DIR, ignore_errors=True)


if __name__ == "__main__":
    main()

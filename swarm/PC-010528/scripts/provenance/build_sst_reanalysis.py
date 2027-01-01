#!/usr/bin/env python3
"""Download and process SST (ERSSTv5, OISSTv2, COBE2) and atmospheric reanalyses
(NCEP-1, NCEP-DOE R2) into compact 5x5 deg monthly arrays (1982-01 to 2024-12)
aligned with the Scott/Myers 5x5 grid (lat -87.5..87.5, lon -177.5..177.5),
writing directly to data/reanalysis_sst_5deg.npz (|lat| <= 65 retained for
compactness, preserving exact 36x72 indexing).
Raw NetCDF files are downloaded into a temporary directory and deleted immediately.
"""
import os, sys, subprocess, datetime, tempfile, shutil, time
import numpy as np
import h5py
from scipy.io import netcdf_file

_HERE = os.path.dirname(os.path.abspath(__file__))
_SUB = os.path.dirname(os.path.dirname(_HERE))
OUT_DIR = os.path.join(_SUB, "data")
os.makedirs(OUT_DIR, exist_ok=True)
RAW_DIR = tempfile.mkdtemp(prefix="pc010528_reanal_")

TARGET_LAT = np.arange(-87.5, 90.0, 5.0)   # 36
TARGET_LON = np.arange(-177.5, 180.0, 5.0) # 72
KEEP_LAT = np.abs(TARGET_LAT) <= 65.0
START_YM = (1982, 1)
END_YM = (2024, 12)
N_MON = (END_YM[0] - START_YM[0]) * 12 + (END_YM[1] - START_YM[1]) + 1  # 516
YEARS = np.array([START_YM[0] + m // 12 for m in range(N_MON)], dtype=np.int32)
MONTHS = np.array([1 + m % 12 for m in range(N_MON)], dtype=np.int32)

PSL_MIRRORS = [
    "ftp://ftp2.psl.noaa.gov/Datasets",
    "https://downloads.psl.noaa.gov/Datasets",
]


def download_psl(rel_path, dest):
    if os.path.exists(dest) and os.path.getsize(dest) > 10000:
        return dest
    for base in PSL_MIRRORS:
        url = f"{base}/{rel_path}"
        print(f"Downloading {url}", flush=True)
        for attempt in range(3):
            r = subprocess.run(["curl", "-sfL", "--max-time", "180", "-o", dest, url])
            if r.returncode == 0 and os.path.exists(dest) and os.path.getsize(dest) > 1000:
                return dest
            print(f"  retry {attempt+1} (rc={r.returncode}) for {url}", flush=True)
            if os.path.exists(dest):
                os.remove(dest)
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download {rel_path} from all mirrors")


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

    if arr.ndim == 4 and arr.shape[1] == 1:
        arr = arr[:, 0, :, :]

    parts = tunits.strip().split()
    unit = parts[0].lower()
    ymd = parts[2].split("-")
    y0, m0, d0 = int(ymd[0]), int(ymd[1]), int(ymd[2].split("T")[0])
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

    if lat[0] > lat[-1]:
        lat = lat[::-1]
        arr = arr[:, ::-1, :]
    lon = ((lon + 180.0) % 360.0) - 180.0
    order = np.argsort(lon)
    lon = lon[order]
    arr = arr[:, :, order]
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
            sub = sub_l[:, :, omask]
            w2 = np.broadcast_to(wl[:, None], (sub.shape[1], sub.shape[2]))
            valid = np.isfinite(sub)
            ws = np.where(valid, w2[None, :, :], 0.0)
            wsum = ws.sum(axis=(1, 2))
            ssum = np.where(valid, sub * w2[None, :, :], 0.0).sum(axis=(1, 2))
            out[:, i, j] = np.where(wsum > 0, ssum / np.where(wsum > 0, wsum, 1.0), np.nan)
    return out


def mask_compact(arr3d):
    a = arr3d.astype(np.float32)
    a[:, ~KEEP_LAT, :] = np.nan
    return a


def calc_EIS(tas_K, slp_Pa, T700_K, z700_m, rh_sfc=0.80):
    """Wood & Bretherton (2006) EIS."""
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
    EIS = LTS - gamma_m * (z700_m - LCL)
    return EIS, LTS


def calc_adv_K_day(u, v, S_K, lat, lon):
    """Centered-difference horizontal advection -u dS/dx - v dS/dy in K/day."""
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


def interp_to_2p5(arr, lat, lon):
    tlat = np.arange(-90.0, 90.1, 2.5)
    tlon = np.arange(-180.0, 180.0, 2.5)
    out = np.full((arr.shape[0], len(tlat), len(tlon)), np.nan, dtype=np.float64)
    wlat = np.cos(np.deg2rad(lat))
    for i, lc in enumerate(tlat):
        lm = (lat >= lc - 1.25) & (lat < lc + 1.25) if i < len(tlat) - 1 else (lat >= lc - 1.25) & (lat <= lc + 1.25)
        if not np.any(lm):
            continue
        sub_l = arr[:, lm, :]
        wl = wlat[lm]
        for j, oc in enumerate(tlon):
            om = (lon >= oc - 1.25) & (lon < oc + 1.25)
            if not np.any(om):
                continue
            sub = sub_l[:, :, om]
            w2 = np.broadcast_to(wl[:, None], sub.shape[1:])
            v = np.isfinite(sub)
            ws = np.where(v, w2[None, :, :], 0.0).sum(axis=(1, 2))
            ss = np.where(v, sub * w2[None, :, :], 0.0).sum(axis=(1, 2))
            out[:, i, j] = np.where(ws > 0, ss / np.where(ws > 0, ws, 1.0), np.nan)
    return out, tlat, tlon


def main():
    save = {"years": YEARS, "months": MONTHS, "lat": TARGET_LAT, "lon": TARGET_LON}
    try:
        # 1. SST datasets
        sst_specs = [
            ("ersst", "noaa.ersst.v5/sst.mnmean.nc", "sst"),
            ("oisst", "noaa.oisst.v2/sst.mnmean.nc", "sst"),
            ("cobe2", "COBE2/sst.mon.mean.nc", "sst"),
        ]
        lsm_p = download_psl("noaa.oisst.v2/lsmask.nc", os.path.join(RAW_DIR, "oisst_lsmask.nc"))
        lsm_arr, lsm_lat, lsm_lon, _ = read_nc(lsm_p, "mask")
        oisst_ocean = lsm_arr[0] > 0.5
        if np.mean(oisst_ocean) < 0.5:
            oisst_ocean = ~oisst_ocean
        ocean_5 = bin_to_5deg(oisst_ocean[None, :, :].astype(float), lsm_lat, lsm_lon)[0]
        save["ocean_frac"] = ocean_5.astype(np.float32)

        sst_2p5 = {}
        for tag, rel, var in sst_specs:
            p = download_psl(rel, os.path.join(RAW_DIR, f"{tag}.nc"))
            arr, lat, lon, ym = read_nc(p, var)
            arr = subset_time(arr, ym)
            if tag == "oisst":
                arr = np.where(oisst_ocean[None, :, :], arr, np.nan)
            if np.nanmedian(arr) < 100.0:
                arr = arr + 273.15
            print(f"SST {tag}: med={np.nanmedian(arr):.2f} K", flush=True)
            save[f"sst_{tag}"] = mask_compact(bin_to_5deg(arr, lat, lon))
            s25, _, _ = interp_to_2p5(arr, lat, lon)
            sst_2p5[tag] = s25
            os.remove(p)
        os.remove(lsm_p)

        # 2. Reanalyses: NCEP-1 and NCEP-2
        def process_reanal(tag, base_p, base_s, tas_var, u_var, v_var, w_var, slp_var):
            print(f"=== Processing {tag} ===", flush=True)

            def dl_read_p(fname, var, lev):
                p = download_psl(f"{base_p}/{fname}", os.path.join(RAW_DIR, f"{tag}_{fname}"))
                arr, lat, lon, ym = read_nc(p, var, lev)
                arr = subset_time(arr, ym)
                return p, arr, lat, lon

            p_air, T700, lat, lon = dl_read_p("air.mon.mean.nc", "air", 700.0)
            T1000_raw, _, _, ym_t1000 = read_nc(p_air, "air", 1000.0)
            T1000 = subset_time(T1000_raw, ym_t1000)
            os.remove(p_air)
            if np.nanmedian(T700) < 100.0:
                T700 += 273.15
            if np.nanmedian(T1000) < 100.0:
                T1000 += 273.15

            p_hgt, z700, _, _ = dl_read_p("hgt.mon.mean.nc", "hgt", 700.0)
            os.remove(p_hgt)

            p_omg, omg700, _, _ = dl_read_p("omega.mon.mean.nc", "omega", 700.0)
            omg500_raw, _, _, ym_o = read_nc(p_omg, "omega", 500.0)
            omg500 = subset_time(omg500_raw, ym_o)
            os.remove(p_omg)
            omg700 *= 864.0
            omg500 *= 864.0

            p_rh, rh700, _, _ = dl_read_p("rhum.mon.mean.nc", "rhum", 700.0)
            os.remove(p_rh)

            slp_rel = slp_var[0] if "/" in slp_var[0] else f"{base_s}/{slp_var[0]}"
            ps_slp = download_psl(slp_rel, os.path.join(RAW_DIR, f"{tag}_{os.path.basename(slp_rel)}"))
            slp, slat, slon, sym = read_nc(ps_slp, slp_var[1])
            slp = subset_time(slp, sym)
            os.remove(ps_slp)
            if np.nanmedian(slp) < 2000.0:
                slp *= 100.0

            ps_t = download_psl(f"{base_s}/{tas_var[0]}", os.path.join(RAW_DIR, f"{tag}_{tas_var[0]}"))
            tas, tlat, tlon, tym = read_nc(ps_t, tas_var[1])
            tas = subset_time(tas, tym)
            os.remove(ps_t)
            if np.nanmedian(tas) < 100.0:
                tas += 273.15

            ps_u = download_psl(f"{base_s}/{u_var[0]}", os.path.join(RAW_DIR, f"{tag}_{u_var[0]}"))
            u10, ulat, ulon, uym = read_nc(ps_u, u_var[1])
            u10 = subset_time(u10, uym)
            os.remove(ps_u)

            ps_v = download_psl(f"{base_s}/{v_var[0]}", os.path.join(RAW_DIR, f"{tag}_{v_var[0]}"))
            v10, _, _, vym = read_nc(ps_v, v_var[1])
            v10 = subset_time(v10, vym)
            os.remove(ps_v)

            ps_w = download_psl(f"{base_s}/{w_var[0]}", os.path.join(RAW_DIR, f"{tag}_{w_var[0]}"))
            ws10, _, _, wym = read_nc(ps_w, w_var[1])
            ws10 = subset_time(ws10, wym)
            os.remove(ps_w)

            if tas.shape[1:] != T700.shape[1:]:
                tas, _, _ = interp_to_2p5(tas, tlat, tlon)
            if u10.shape[1:] != T700.shape[1:]:
                u10, _, _ = interp_to_2p5(u10, ulat, ulon)
                v10, _, _ = interp_to_2p5(v10, ulat, ulon)
                ws10, _, _ = interp_to_2p5(ws10, ulat, ulon)
            if slp.shape[1:] != T700.shape[1:]:
                slp, _, _ = interp_to_2p5(slp, slat, slon)

            eis, lts = calc_EIS(tas, slp, T700, z700)
            tadv_ersst = calc_adv_K_day(u10, v10, sst_2p5["ersst"], lat, lon)
            tadv_tas = calc_adv_K_day(u10, v10, tas, lat, lon)
            eis_t1000, _ = calc_EIS(T1000, slp, T700, z700)

            for k, a in [
                ("eis", eis), ("eis_t1000", eis_t1000), ("lts", lts),
                ("tadv", tadv_ersst), ("tadv_tas", tadv_tas),
                ("rh700", rh700), ("omega700", omg700), ("omega500", omg500),
                ("ws", ws10), ("tas", tas), ("T700", T700), ("z700", z700), ("slp", slp),
            ]:
                save[f"{tag}_{k}"] = mask_compact(bin_to_5deg(a, lat, lon))

            print(
                f"{tag} summary (2003-2018): EIS={np.nanmean(save[f'{tag}_eis'][252:444]):.2f} K, "
                f"T700={np.nanmean(save[f'{tag}_T700'][252:444]):.2f} K, "
                f"RH700={np.nanmean(save[f'{tag}_rh700'][252:444]):.1f}%",
                flush=True,
            )

        for rtag, args in [
            (
                "ncep1",
                (
                    "ncep.reanalysis.derived/pressure",
                    "ncep.reanalysis.derived/surface",
                    ("air.sig995.mon.mean.nc", "air"),
                    ("uwnd.sig995.mon.mean.nc", "uwnd"),
                    ("vwnd.sig995.mon.mean.nc", "vwnd"),
                    ("wspd.sig995.mon.mean.nc", "wspd"),
                    ("slp.mon.mean.nc", "slp"),
                ),
            ),
            (
                "ncep2",
                (
                    "ncep.reanalysis2.derived/pressure",
                    "ncep.reanalysis2.derived/gaussian_grid",
                    ("air.2m.mon.mean.nc", "air"),
                    ("uwnd.10m.mon.mean.nc", "uwnd"),
                    ("vwnd.10m.mon.mean.nc", "vwnd"),
                    ("wspd.10m.mon.mean.nc", "wspd"),
                    ("ncep.reanalysis2.derived/surface/mslp.mon.mean.nc", "mslp"),
                ),
            ),
        ]:
            process_reanal(rtag, *args)

        out_path = os.path.join(OUT_DIR, "reanalysis_sst_5deg.npz")
        np.savez_compressed(out_path, **save)
        print(f"Saved {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB), keys={len(save)}", flush=True)
    finally:
        shutil.rmtree(RAW_DIR, ignore_errors=True)


if __name__ == "__main__":
    main()

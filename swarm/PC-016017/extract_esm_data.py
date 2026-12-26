#!/usr/bin/env python3
"""
Stream and crop CESM2-WACCM6 (ARISE-SAI-1.5 vs SSP2-4.5, 10 members) and
UKESM1-0-LL (arise-sai-1p5 vs ssp245, 5 members) monthly NetCDF outputs from
public AWS S3 buckets to compact Amazon-basin .npz archives.

Requires only stdlib + numpy + h5py. Single-threaded, deletes raw .nc after crop.
"""
import argparse
import os
import re
import sys
import urllib.parse
import urllib.request
import h5py
import numpy as np

# Amazon extraction bounding box (padded beyond analysis subregions)
LAT_MIN, LAT_MAX = -22.0, 12.0
LON_MIN_W, LON_MAX_W = -85.0, -40.0  # degrees east (-180..180)

CESM_BUCKET = "https://ncar-cesm2-arise.s3.amazonaws.com"
UKESM_BUCKET = "https://met-office-ukesm1-arise.s3.eu-west-2.amazonaws.com"

CESM_MEMBERS = [f"{i:03d}" for i in range(1, 11)]
CESM_ATM_VARS = ["TREFHT", "TREFHTMX", "PRECT", "RHREFHT", "QREFHT", "PS",
                 "FSDS", "FLDS", "LHFLX", "SHFLX", "QFLX"]
CESM_LND_VARS = ["SOILWATER_10CM", "TWS", "QVEGT", "QVEGE", "QSOIL", "QRUNOFF",
                 "TLAI", "GPP", "NPP", "TOTVEGC", "TOTSOMC",
                 "COL_FIRE_CLOSS", "FAREA_BURNED", "BTRANMN"]

UKESM_MEMBERS = ["r1i1p1f2", "r2i1p1f2", "r3i1p1f2", "r4i1p1f2", "r8i1p1f2"]
UKESM_AMON_VARS = ["tas", "tasmax", "pr", "hurs", "huss", "ps",
                   "evspsbl", "hfls", "hfss", "rsds", "rlds"]
UKESM_LMON_VARS = ["mrso", "mrsos", "mrro", "tran", "evspsblsoi", "evspsblveg",
                   "gpp", "npp", "cVeg", "lai", "treeFrac", "grassFrac",
                   "shrubFrac", "baresoilFrac", "cropFrac", "pastureFrac"]


def ls_s3(bucket, prefix):
    url = f"{bucket}/?list-type=2&prefix={urllib.parse.quote(prefix)}"
    xml = urllib.request.urlopen(url, timeout=30).read().decode("utf-8", "replace")
    keys = re.findall(r"<Key>(.*?)</Key>", xml)
    return sorted(keys)


def download_file(url, dest, retries=3):
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "python-climate-analysis"})
            with urllib.request.urlopen(req, timeout=120) as resp, open(dest, "wb") as f:
                while True:
                    chunk = resp.read(1 << 20)
                    if not chunk:
                        break
                    f.write(chunk)
            if os.path.getsize(dest) > 1000:
                return
        except Exception as e:
            if attempt == retries - 1:
                raise RuntimeError(f"Failed downloading {url}: {e}")


def lon_to_180(lon):
    return ((lon + 180.0) % 360.0) - 180.0


def crop_indices(lat, lon):
    lon180 = lon_to_180(lon)
    ilat = np.where((lat >= LAT_MIN) & (lat <= LAT_MAX))[0]
    ilon = np.where((lon180 >= LON_MIN_W) & (lon180 <= LON_MAX_W))[0]
    # Sort longitudes ascending in -180..180
    order = np.argsort(lon180[ilon])
    ilon = ilon[order]
    return ilat, ilon, lat[ilat], lon180[ilon]


def read_var_h5(path, var, year_start, year_end, global_mean=False, is_cesm=True):
    with h5py.File(path, "r") as f:
        lat = np.array(f["lat"][:], dtype=np.float64)
        lon = np.array(f["lon"][:], dtype=np.float64)
        ilat, ilon, lat_sub, lon_sub = crop_indices(lat, lon)
        # Extract year-month from time_bnds / time_bounds midpoint (handles CAM, CLM2, and UKESM1)
        if is_cesm:
            tb_key = "time_bnds" if "time_bnds" in f else ("time_bounds" if "time_bounds" in f else None)
            if tb_key is not None:
                tb = np.array(f[tb_key][:], dtype=np.float64)
                tmid = 0.5 * (tb[:, 0] + tb[:, 1])
            else:
                tmid = np.array(f["time"][:], dtype=np.float64) - 15.0
            units = f["time"].attrs["units"].decode() if isinstance(f["time"].attrs["units"], bytes) else str(f["time"].attrs["units"])
            m = re.search(r"days since (\d{4})-(\d{2})-(\d{2})", units)
            y0, m0 = int(m.group(1)), int(m.group(2))
            # noleap 365-day calendar
            dpm = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
            cday = np.cumsum([0] + dpm)
            base_day = y0 * 365 + cday[m0 - 1]
            days = base_day + tmid
            years = (days // 365).astype(int)
            doy = days - years * 365
            months = np.searchsorted(cday[1:], doy, side="right") + 1
            months = np.clip(months, 1, 12)
        else:
            # UKESM1 360_day calendar
            tb = np.array(f["time_bnds"][:], dtype=np.float64)
            tmid = 0.5 * (tb[:, 0] + tb[:, 1])
            units = f["time"].attrs["units"].decode() if isinstance(f["time"].attrs["units"], bytes) else str(f["time"].attrs["units"])
            m = re.search(r"days since (\d{4})-(\d{2})-(\d{2})", units)
            y0, m0 = int(m.group(1)), int(m.group(2))
            base_day = y0 * 360 + (m0 - 1) * 30
            days = base_day + tmid
            years = (days // 360).astype(int)
            months = (((days - years * 360) // 30) + 1).astype(int)
            months = np.clip(months, 1, 12)

        idx = np.where((years >= year_start) & (years <= year_end))[0]
        if len(idx) == 0:
            return None

        dset = f[var]
        fill = dset.attrs.get("_FillValue", None)
        miss = dset.attrs.get("missing_value", None)
        arr_full = np.array(dset[idx, :, :], dtype=np.float32) if global_mean else None
        if global_mean:
            sub = arr_full[:, ilat, :][:, :, ilon]
            arr_g = arr_full.astype(np.float64)
            if fill is not None:
                arr_g[arr_g == float(np.ravel(fill)[0])] = np.nan
            if miss is not None:
                arr_g[arr_g == float(np.ravel(miss)[0])] = np.nan
            w = np.cos(np.deg2rad(lat))[:, None]
            w = np.broadcast_to(w, arr_g.shape[1:])
            valid = np.isfinite(arr_g)
            gmean = np.nansum(np.where(valid, arr_g * w, 0.0), axis=(1, 2)) / np.sum(np.where(valid, w, 0.0), axis=(1, 2))
        else:
            # Slice only Amazon lat band, then lon
            raw = np.array(dset[idx, ilat.min():ilat.max()+1, :], dtype=np.float32)
            sub = raw[:, ilat - ilat.min(), :][:, :, ilon]
            gmean = None

        sub = sub.astype(np.float32)
        if fill is not None:
            sub[sub == np.float32(np.ravel(fill)[0])] = np.nan
        if miss is not None:
            sub[sub == np.float32(np.ravel(miss)[0])] = np.nan
        # Guard against unmasked huge fill values (e.g. 1e36 or 1e20)
        sub[np.abs(sub) > 1e15] = np.nan

        co2 = np.array(f["co2vmr"][idx], dtype=np.float64) if (is_cesm and "co2vmr" in f) else None
        units_var = dset.attrs.get("units", b"")
        if isinstance(units_var, bytes):
            units_var = units_var.decode("utf-8", "replace")
        return {
            "data": sub,
            "years": years[idx],
            "months": months[idx],
            "lat": lat_sub,
            "lon": lon_sub,
            "gmean": gmean,
            "co2vmr": co2,
            "units": str(units_var),
        }


def extract_cesm(cache_dir, tmp_dir, members, dry_run=False):
    os.makedirs(cache_dir, exist_ok=True)
    os.makedirs(tmp_dir, exist_ok=True)
    for scen, base, comp_fmt, ystart, yend in [
        ("arise", "ARISE-SAI-1.5", "b.e21.BW.f09_g17.SSP245-TSMLT-GAUSS-DEFAULT.{m}", 2035, 2069),
        ("ssp245", "CESM2-WACCM-SSP245", "b.e21.BWSSP245cmip6.f09_g17.CMIP6-SSP2-4.5-WACCM.{m}", 2015, 2069),
    ]:
        for m in members:
            case = comp_fmt.format(m=m)
            out_path = os.path.join(cache_dir, f"cesm2_{scen}_{m}.npz")
            if os.path.exists(out_path):
                print(f"[skip] {out_path} exists", flush=True)
                continue
            saved = {}
            meta = {}
            all_vars = [("atm", "cam.h0", v) for v in CESM_ATM_VARS] + [("lnd", "clm2.h0", v) for v in CESM_LND_VARS]
            if scen == "arise" and m == "001":
                all_vars.insert(0, ("atm", "cam.h0", "LANDFRAC"))
            for comp, htag, v in all_vars:
                pref = f"{base}/{case}/{comp}/proc/tseries/month_1/{case}.{htag}.{v}."
                keys = ls_s3(CESM_BUCKET, pref)
                if not keys:
                    print(f"[WARN] no keys for {pref}", flush=True)
                    continue
                if dry_run:
                    print(f"DRY {scen} {m} {v}: {len(keys)} files", flush=True)
                    continue
                parts, ys, ms, gms, co2s = [], [], [], [], []
                lat_sub = lon_sub = None
                unit = ""
                for k in keys:
                    # Quick filename year check to skip 2065-2100 only if irrelevant
                    ym = re.search(r"\.(\d{4})\d{2}-(\d{4})\d{2}\.nc$", k)
                    if ym:
                        fy0, fy1 = int(ym.group(1)), int(ym.group(2))
                        if fy1 < ystart or fy0 > yend:
                            continue
                    fn = os.path.join(tmp_dir, os.path.basename(k))
                    download_file(f"{CESM_BUCKET}/{k}", fn)
                    want_gm = (v == "TREFHT")
                    res = read_var_h5(fn, v, ystart, yend, global_mean=want_gm, is_cesm=True)
                    os.remove(fn)
                    if res is None:
                        continue
                    parts.append(res["data"])
                    ys.append(res["years"])
                    ms.append(res["months"])
                    if want_gm and res["gmean"] is not None:
                        gms.append(res["gmean"])
                    if res["co2vmr"] is not None and v == "TREFHT":
                        co2s.append(res["co2vmr"])
                    lat_sub, lon_sub, unit = res["lat"], res["lon"], res["units"]
                if not parts:
                    print(f"[WARN] empty slice for {scen} {m} {v}", flush=True)
                    continue
                arr = np.concatenate(parts, axis=0)
                y_arr = np.concatenate(ys)
                m_arr = np.concatenate(ms)
                # Ensure unique sorted (year, month)
                ym_key = y_arr * 100 + m_arr
                _, uniq_idx = np.unique(ym_key, return_index=True)
                arr = arr[uniq_idx]
                y_arr = y_arr[uniq_idx]
                m_arr = m_arr[uniq_idx]
                saved[v] = arr
                if v == "TREFHT":
                    saved["lat"] = lat_sub
                    saved["lon"] = lon_sub
                    saved["years"] = y_arr
                    saved["months"] = m_arr
                    if gms:
                        saved["TREFHT_gmean"] = np.concatenate(gms)[uniq_idx]
                    if co2s:
                        saved["co2vmr"] = np.concatenate(co2s)[uniq_idx]
                meta[v] = unit
                if arr.shape[0] != (yend - ystart + 1) * 12:
                    print(f"[NOTE] {scen} {m} {v}: shape {arr.shape}, units={unit}", flush=True)
            if not dry_run and saved:
                saved["units_json"] = np.bytes_(str(meta))
                np.savez_compressed(out_path, **saved)
                print(f"[saved] {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB, {len(saved)} keys)", flush=True)


def extract_ukesm(cache_dir, tmp_dir, members, dry_run=False):
    os.makedirs(cache_dir, exist_ok=True)
    os.makedirs(tmp_dir, exist_ok=True)
    # Save fx sftlf + areacella once
    fx_path = os.path.join(cache_dir, "ukesm1_fx.npz")
    if not os.path.exists(fx_path) and not dry_run:
        fx = {}
        for v in ["sftlf", "areacella"]:
            ks = ls_s3(UKESM_BUCKET, f"ARISE/ARISE/MOHC/UKESM1-0-LL/arise-sai-1p5/r1i1p1f2/fx/{v}/gn/")
            if ks:
                fn = os.path.join(tmp_dir, os.path.basename(ks[0]))
                download_file(f"{UKESM_BUCKET}/{ks[0]}", fn)
                with h5py.File(fn, "r") as f:
                    lat = np.array(f["lat"][:], dtype=np.float64)
                    lon = np.array(f["lon"][:], dtype=np.float64)
                    ilat, ilon, lat_sub, lon_sub = crop_indices(lat, lon)
                    fx[v] = np.array(f[v][ilat, :][:, ilon], dtype=np.float32)
                    fx["lat"] = lat_sub
                    fx["lon"] = lon_sub
                os.remove(fn)
        np.savez_compressed(fx_path, **fx)
        print(f"[saved] {fx_path}", flush=True)

    for scen, base, ystart, yend in [
        ("arise", "ARISE/ARISE/MOHC/UKESM1-0-LL/arise-sai-1p5", 2035, 2070),
        ("ssp245", "CMIP6/ScenarioMIP/MOHC/UKESM1-0-LL/ssp245", 2015, 2070),
    ]:
        for m in members:
            out_path = os.path.join(cache_dir, f"ukesm1_{scen}_{m}.npz")
            if os.path.exists(out_path):
                print(f"[skip] {out_path} exists", flush=True)
                continue
            saved = {}
            meta = {}
            all_vars = [("Amon", v) for v in UKESM_AMON_VARS] + [("Lmon", v) for v in UKESM_LMON_VARS]
            for tab, v in all_vars:
                pref = f"{base}/{m}/{tab}/{v}/gn/"
                keys = ls_s3(UKESM_BUCKET, pref)
                if not keys:
                    print(f"[WARN] no keys for {pref}", flush=True)
                    continue
                if dry_run:
                    print(f"DRY {scen} {m} {v}: {len(keys)} files", flush=True)
                    continue
                parts, ys, ms, gms = [], [], [], []
                lat_sub = lon_sub = None
                unit = ""
                for k in keys:
                    ym = re.search(r"_(\d{4})\d{2}-(\d{4})\d{2}\.nc$", k)
                    if ym:
                        fy0, fy1 = int(ym.group(1)), int(ym.group(2))
                        if fy1 < ystart or fy0 > yend:
                            continue
                    fn = os.path.join(tmp_dir, os.path.basename(k))
                    download_file(f"{UKESM_BUCKET}/{k}", fn)
                    want_gm = (v == "tas")
                    res = read_var_h5(fn, v, ystart, yend, global_mean=want_gm, is_cesm=False)
                    os.remove(fn)
                    if res is None:
                        continue
                    parts.append(res["data"])
                    ys.append(res["years"])
                    ms.append(res["months"])
                    if want_gm and res["gmean"] is not None:
                        gms.append(res["gmean"])
                    lat_sub, lon_sub, unit = res["lat"], res["lon"], res["units"]
                if not parts:
                    print(f"[WARN] empty slice for {scen} {m} {v}", flush=True)
                    continue
                arr = np.concatenate(parts, axis=0)
                y_arr = np.concatenate(ys)
                m_arr = np.concatenate(ms)
                ym_key = y_arr * 100 + m_arr
                _, uniq_idx = np.unique(ym_key, return_index=True)
                arr = arr[uniq_idx]
                y_arr = y_arr[uniq_idx]
                m_arr = m_arr[uniq_idx]
                saved[v] = arr
                if v == "tas":
                    saved["lat"] = lat_sub
                    saved["lon"] = lon_sub
                    saved["years"] = y_arr
                    saved["months"] = m_arr
                    if gms:
                        saved["tas_gmean"] = np.concatenate(gms)[uniq_idx]
                meta[v] = unit
            if not dry_run and saved:
                saved["units_json"] = np.bytes_(str(meta))
                np.savez_compressed(out_path, **saved)
                print(f"[saved] {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB, {len(saved)} keys)", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--model", choices=["cesm2", "ukesm1", "both"], default="both")
    p.add_argument("--cache-dir", default="./.tmp/amazon/cache")
    p.add_argument("--tmp-dir", default="./.tmp/amazon/raw")
    p.add_argument("--cesm-members", nargs="*", default=CESM_MEMBERS)
    p.add_argument("--ukesm-members", nargs="*", default=UKESM_MEMBERS)
    p.add_argument("--dry-run", action="store_true")
    args = p.parse_args()
    if args.model in ("ukesm1", "both"):
        extract_ukesm(args.cache_dir, args.tmp_dir, args.ukesm_members, args.dry_run)
    if args.model in ("cesm2", "both"):
        extract_cesm(args.cache_dir, args.tmp_dir, args.cesm_members, args.dry_run)

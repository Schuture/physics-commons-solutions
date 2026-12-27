#!/usr/bin/env python3
"""Extract Antarctic SMB, atmospheric circulation, and Southern Ocean subsurface
temperature/salinity from Met Office UKESM1-0-LL ARISE-SAI-1.5 and paired CMIP6
SSP2-4.5 simulations (all 5 matched ensemble members: r1, r2, r3, r4, r8).

Data source (open, unauthenticated HTTPS):
  https://met-office-ukesm1-arise.s3.eu-west-2.amazonaws.com/

Saves compact regional annual time series under data/ukesm1_arise_ssp245.json.
Raw NetCDF files are deleted immediately after processing.
"""
import os, json, time, argparse
import xml.etree.ElementTree as ET
import requests
import h5py
import numpy as np

BASE = "https://met-office-ukesm1-arise.s3.eu-west-2.amazonaws.com"
NS = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
SEC_PER_YR = 365.0 * 86400.0
FILL_CUT = 1e15
MEMBERS = ["r1i1p1f2", "r2i1p1f2", "r3i1p1f2", "r4i1p1f2", "r8i1p1f2"]

SECTORS = {
    "AIS_60":      (0.0, 360.0, -60.0),
    "AIS_65":      (0.0, 360.0, -65.0),
    "AIS_70":      (0.0, 360.0, -70.0),
    "Amundsen":    (225.0, 265.0, -68.0),
    "Amundsen_66": (225.0, 265.0, -66.0),
    "AP_Bell":     (265.0, 305.0, -61.0),
    "Weddell":     (305.0, 350.0, -65.0),
    "DML":         (350.0,  50.0, -65.0),
    "Amery_EAISW": ( 50.0, 100.0, -64.0),
    "Wilkes_Aur":  (100.0, 165.0, -63.0),
    "Ross":        (165.0, 225.0, -70.0),
}

DEPTH_BANDS = {
    "0_100":   (0.0, 100.0),
    "200_500": (200.0, 500.0),
    "300_600": (300.0, 600.0),
    "400_700": (400.0, 700.0),
}

def lon_mask(lon2, lat2, lon_min, lon_max, lat_max):
    # normalize lon to [0, 360)
    l = np.mod(lon2, 360.0)
    lm = (l >= lon_min) & (l < lon_max) if lon_min <= lon_max else (l >= lon_min) | (l < lon_max)
    return lm & (lat2 < lat_max)

def list_keys(sess, prefix):
    r = sess.get(f"{BASE}/?list-type=2&prefix={prefix}&max-keys=100", timeout=20)
    r.raise_for_status()
    rt = ET.fromstring(r.text)
    return [c.find("s3:Key", NS).text for c in rt.findall(".//s3:Contents", NS)]

def latest_version_files(sess, base_var_prefix):
    # Walk grid/version dirs
    r = sess.get(f"{BASE}/?list-type=2&prefix={base_var_prefix}&delimiter=/&max-keys=20", timeout=20)
    rt = ET.fromstring(r.text)
    grids = [x.text for x in rt.findall(".//s3:CommonPrefixes/s3:Prefix", NS)]
    if not grids:
        return []
    r2 = sess.get(f"{BASE}/?list-type=2&prefix={grids[0]}&delimiter=/&max-keys=20", timeout=20)
    rt2 = ET.fromstring(r2.text)
    vers = sorted([x.text for x in rt2.findall(".//s3:CommonPrefixes/s3:Prefix", NS)])
    if not vers:
        return []
    return sorted(list_keys(sess, vers[-1]))

def dl(sess, key, dst, retries=3):
    for k in range(retries):
        try:
            with sess.get(f"{BASE}/{key}", stream=True, timeout=180) as r:
                r.raise_for_status()
                with open(dst, "wb") as f:
                    for ch in r.iter_content(chunk_size=1 << 20):
                        if ch:
                            f.write(ch)
            return
        except Exception:
            if k == retries - 1:
                raise
            time.sleep(2 ** k)

def parse_yrs(key):
    tag = key.split("_")[-1].replace(".nc", "")
    y0, y1 = int(tag.split("-")[0][:4]), int(tag.split("-")[1][:4])
    return y0, y1

def get_static(sess, tmpdir):
    pfx = "ARISE/ARISE/MOHC/UKESM1-0-LL/arise-sai-1p5/r1i1p1f2/"
    out = {}
    for tbl, var in [("fx", "areacella"), ("fx", "sftlf"), ("Ofx", "areacello"), ("Ofx", "deptho")]:
        fs = latest_version_files(sess, f"{pfx}{tbl}/{var}/")
        dst = os.path.join(tmpdir, f"uk_{var}.nc")
        dl(sess, fs[0], dst)
        with h5py.File(dst, "r") as f:
            arr = f[var][:].astype(np.float64)
            arr = np.where(np.abs(arr) > FILL_CUT, np.nan, arr)
            out[var] = arr
            if var == "areacella":
                out["alat"] = f["lat"][:].astype(np.float64)
                out["alon"] = f["lon"][:].astype(np.float64)
            if var == "areacello":
                out["olat"] = f["latitude"][:].astype(np.float64)
                out["olon"] = f["longitude"][:].astype(np.float64)
        os.remove(dst)
    # sftlf is percentage 0..100 in CMIP6
    if np.nanmax(out["sftlf"]) > 1.5:
        out["sftlf"] = out["sftlf"] / 100.0
    out["sftlf"] = np.where(np.isfinite(out["sftlf"]), out["sftlf"], 0.0)
    return out

def process_atm_land(sess, exp_pfx, mem, tbl, var, static, tmpdir, y_min=2015, y_max=2070):
    fs = latest_version_files(sess, f"{exp_pfx}{mem}/{tbl}/{var}/")
    lon2, lat2 = np.meshgrid(static["alon"], static["alat"])
    areacella = static["areacella"]
    lfrac = static["sftlf"]
    a_land = areacella * lfrac
    masks = {s: lon_mask(lon2, lat2, *cfg) for s, cfg in SECTORS.items()}
    m_40s = (lat2 >= -42.5) & (lat2 <= -37.5)
    m_65s = (lat2 >= -67.5) & (lat2 <= -62.5)
    m_west = (lat2 >= -65.0) & (lat2 <= -50.0)
    m_so40 = lat2 < -40.0

    ts_by_yr = {}
    for key in fs:
        y0, y1 = parse_yrs(key)
        if y1 < y_min or y0 > y_max:
            continue
        dst = os.path.join(tmpdir, "uk_tmp.nc")
        dl(sess, key, dst)
        try:
            with h5py.File(dst, "r") as f:
                d = f[var][:].astype(np.float64)
                d = np.where(np.abs(d) > FILL_CUT, np.nan, d)
                ny = d.shape[0] // 12
                d_yr = np.nanmean(d[:ny * 12].reshape(ny, 12, d.shape[1], d.shape[2]), axis=1)
                for iy in range(ny):
                    yr = y0 + iy
                    if yr < y_min or yr > y_max:
                        continue
                    rec = {}
                    if var == "tas":
                        rec["global"] = float(np.nansum(d_yr[iy] * areacella) / np.sum(areacella))
                        rec["SO_40S"] = float(np.nansum(d_yr[iy][m_so40] * areacella[m_so40]) / np.sum(areacella[m_so40]))
                        for s, m in masks.items():
                            w = a_land * m * np.isfinite(d_yr[iy])
                            rec[f"{s}_land"] = float(np.nansum(d_yr[iy] * w) / np.sum(w)) if np.sum(w) > 0 else np.nan
                            w2 = areacella * m * np.isfinite(d_yr[iy])
                            rec[s] = float(np.nansum(d_yr[iy] * w2) / np.sum(w2)) if np.sum(w2) > 0 else np.nan
                    elif var in ("prsn", "pr", "evspsbl", "snm", "sbl"):
                        # kg m^-2 s^-1 -> Gt/yr over land and over full sector
                        for s, m in masks.items():
                            rec[f"{s}_land"] = float(np.nansum(d_yr[iy][m] * a_land[m]) * SEC_PER_YR / 1e12)
                            rec[f"{s}_all"] = float(np.nansum(d_yr[iy][m] * areacella[m]) * SEC_PER_YR / 1e12)
                        if var == "pr":
                            rec["global_mmday"] = float(np.nansum(d_yr[iy] * areacella) / np.sum(areacella) * 86400.0)
                    elif var == "psl":
                        p40 = float(np.nansum(d_yr[iy][m_40s] * areacella[m_40s]) / np.sum(areacella[m_40s])) / 100.0
                        p65 = float(np.nansum(d_yr[iy][m_65s] * areacella[m_65s]) / np.sum(areacella[m_65s])) / 100.0
                        rec["SAM_hPa"] = p40 - p65
                    elif var == "tauu":
                        rec["westerlies_50_65S"] = float(np.nansum(d_yr[iy][m_west] * areacella[m_west]) / np.sum(areacella[m_west]))
                        m_am = (lat2 >= -75.0) & (lat2 <= -67.0) & (lon2 >= 225.0) & (lon2 <= 265.0)
                        rec["amundsen_shelf"] = float(np.nansum(d_yr[iy][m_am] * areacella[m_am]) / np.sum(areacella[m_am]))
                    ts_by_yr[yr] = {k: round(v, 5) for k, v in rec.items()}
        finally:
            if os.path.exists(dst):
                os.remove(dst)
    yrs = sorted(ts_by_yr.keys())
    if not yrs:
        return None
    sks = sorted(ts_by_yr[yrs[0]].keys())
    return {"years": yrs, "series": {sk: [ts_by_yr[y][sk] for y in yrs] for sk in sks}}

def process_thetao_so(sess, exp_pfx, mem, var, static, tmpdir, y_min=2050, y_max=2069):
    """Download 2050-2070 file once, slice Southern Ocean <60S & z=0..800m, delete."""
    fs = latest_version_files(sess, f"{exp_pfx}{mem}/Omon/{var}/")
    olat = static["olat"]
    olon = static["olon"]
    oarea = static["areacello"]
    deptho = static["deptho"]
    # Identify rows strictly containing any lat < -60
    so_rows = np.where(np.nanmin(olat, axis=1) < -60.0)[0]
    r1 = int(so_rows.max()) + 1
    ol = olat[:r1, :]
    olo = olon[:r1, :]
    oa = np.where(np.isfinite(oarea[:r1, :]), oarea[:r1, :], 0.0)
    dp = deptho[:r1, :]
    masks_2d = {}
    for s, cfg in SECTORS.items():
        m = lon_mask(olo, ol, *cfg) & np.isfinite(dp)
        masks_2d[f"{s}_all"] = m
        masks_2d[f"{s}_shelf"] = m & (dp < 2000.0)

    ts_by_yr = {}
    for key in fs:
        y0, y1 = parse_yrs(key)
        if y1 < y_min or y0 > y_max:
            continue
        dst = os.path.join(tmpdir, f"uk_{var}.nc")
        dl(sess, key, dst)
        try:
            with h5py.File(dst, "r") as f:
                lev = f["lev"][:].astype(np.float64)
                lb = f["lev_bnds"][:].astype(np.float64) if "lev_bnds" in f else None
                dz = np.abs(lb[:, 1] - lb[:, 0]) if lb is not None else np.gradient(lev)
                iz_max = int(np.where(lev <= 800.0)[0].max()) + 1
                b_idx = {b: np.where((lev[:iz_max] >= z0) & (lev[:iz_max] <= z1))[0] for b, (z0, z1) in DEPTH_BANDS.items()}
                ds = f[var]
                nm = ds.shape[0]
                ny = nm // 12
                for iy in range(ny):
                    yr = y0 + iy
                    if yr < y_min or yr > y_max:
                        continue
                    # Read one year at a time to keep RAM < 300 MB
                    arr = ds[iy * 12:(iy + 1) * 12, :iz_max, :r1, :].astype(np.float32)
                    arr = np.where(np.abs(arr) > FILL_CUT, np.nan, arr)
                    arr_yr = np.nanmean(arr, axis=0)  # (iz_max, r1, nx)
                    rec = {}
                    for b, idx in b_idx.items():
                        sub = arr_yr[idx]
                        wz = dz[idx][:, None, None]
                        fin = np.isfinite(sub)
                        num2d = np.sum(np.where(fin, sub, 0.0) * wz, axis=0)
                        den2d = np.sum(fin * wz, axis=0)
                        for sk, m2d in masks_2d.items():
                            wt = oa * m2d
                            den = float(np.sum(den2d * wt))
                            rec[f"{sk}__{b}"] = round(float(np.sum(num2d * wt) / den), 5) if den > 0 else np.nan
                    ts_by_yr[yr] = rec
        finally:
            if os.path.exists(dst):
                os.remove(dst)
    yrs = sorted(ts_by_yr.keys())
    return {str(y): ts_by_yr[y] for y in yrs}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--with-ocn3d", action="store_true")
    ap.add_argument("--members", default=",".join(MEMBERS))
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"))
    ap.add_argument("--tmpdir", default="./.tmp/antarctic-sai/dl_uk")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    os.makedirs(args.tmpdir, exist_ok=True)
    mems = [m.strip() for m in args.members.split(",") if m.strip()]
    sess = requests.Session()
    static = get_static(sess, args.tmpdir)

    out_p = os.path.join(args.outdir, "ukesm1_arise_ssp245.json")
    data = json.load(open(out_p)) if os.path.exists(out_p) else {"experiments": {"arise-sai-1p5": {}, "ssp245": {}}}

    exps = [
        ("arise-sai-1p5", "ARISE/ARISE/MOHC/UKESM1-0-LL/arise-sai-1p5/", 2035, 2070),
        ("ssp245", "CMIP6/ScenarioMIP/MOHC/UKESM1-0-LL/ssp245/", 2015, 2070),
    ]
    for ename, pfx, y0, y1 in exps:
        for mem in mems:
            rec = data["experiments"][ename].get(mem, {})
            t0 = time.time()
            for tbl, var in [("Amon", "tas"), ("Amon", "prsn"), ("Amon", "pr"), ("Amon", "evspsbl"),
                             ("Amon", "psl"), ("Amon", "tauu"), ("LImon", "snm"), ("LImon", "sbl")]:
                if var not in rec:
                    r = process_atm_land(sess, pfx, mem, tbl, var, static, args.tmpdir, y0, y1)
                    if r:
                        rec[var] = r
            if args.with_ocn3d:
                for var in ("thetao", "so"):
                    if var not in rec:
                        rec[var] = process_thetao_so(sess, pfx, mem, var, static, args.tmpdir, 2050, 2069)
            data["experiments"][ename][mem] = rec
            json.dump(data, open(out_p, "w"))
            p_m = np.mean(rec["prsn"]["series"]["AIS_60_land"][-20:]) if "prsn" in rec else np.nan
            t_m = np.mean(rec["tas"]["series"]["global"][-20:]) if "tas" in rec else np.nan
            print(f"[done UK] {ename} {mem}: prsn_60_land={p_m:.1f} Gt/yr, T_glob={t_m:.2f} K ({time.time()-t0:.1f}s)", flush=True)

if __name__ == "__main__":
    main()

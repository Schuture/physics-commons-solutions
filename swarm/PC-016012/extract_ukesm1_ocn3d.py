#!/usr/bin/env python3
"""Stream Southern Ocean subsurface thetao and so (2050-2069, 4 mo/yr) from
Met Office UKESM1-0-LL ARISE-SAI-1.5 and paired SSP2-4.5 via fsspec + h5py
HTTP Range requests (no multi-GB downloads!).

Saves compact sector-averaged depth-band means into data/ukesm1_ocn3d.json.
"""
import os, json, time, argparse
import xml.etree.ElementTree as ET
import requests
import fsspec
import h5py
import numpy as np

BASE = "https://met-office-ukesm1-arise.s3.eu-west-2.amazonaws.com"
NS = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
FILL_CUT = 1e15
MEMBERS = ["r1i1p1f2", "r2i1p1f2", "r3i1p1f2", "r4i1p1f2", "r8i1p1f2"]

SECTORS = {
    "SO_60":       (0.0, 360.0, -60.0),
    "SO_65":       (0.0, 360.0, -65.0),
    "Amundsen":    (225.0, 265.0, -68.0),
    "Amundsen_66": (225.0, 265.0, -66.0),
    "AP_Bell":     (265.0, 305.0, -63.0),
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
    l = np.mod(lon2, 360.0)
    lm = (l >= lon_min) & (l < lon_max) if lon_min <= lon_max else (l >= lon_min) | (l < lon_max)
    return lm & (lat2 < lat_max)

def find_key_matching(sess, prefix, substr="205001-"):
    r = sess.get(f"{BASE}/?list-type=2&prefix={prefix}", timeout=20)
    r.raise_for_status()
    rt = ET.fromstring(r.text)
    keys = sorted([c.find("s3:Key", NS).text for c in rt.findall(".//s3:Contents", NS)])
    for k in keys:
        if substr in k:
            return k
    return keys[-1] if keys else None

def find_2050_key(sess, prefix):
    return find_key_matching(sess, prefix, "205001-")

def load_static(sess):
    pfx = "ARISE/ARISE/MOHC/UKESM1-0-LL/arise-sai-1p5/r1i1p1f2/Ofx/"
    out = {}
    for var in ("areacello", "deptho"):
        r = sess.get(f"{BASE}/?list-type=2&prefix={pfx}{var}/", timeout=20)
        key = sorted([c.find("s3:Key", NS).text for c in ET.fromstring(r.text).findall(".//s3:Contents", NS)])[-1]
        with fsspec.open(f"{BASE}/{key}", mode="rb", cache_type="readahead", block_size=2**20) as fo:
            with h5py.File(fo, "r") as f:
                arr = f[var][:].astype(np.float64)
                out[var] = np.where(np.abs(arr) > FILL_CUT, np.nan, arr)
                if var == "areacello":
                    out["olat"] = f["latitude"][:].astype(np.float64)
                    out["olon"] = f["longitude"][:].astype(np.float64)
    return out

def stream_var(url, static, years, mos, start_yr=2050):
    olat, olon = static["olat"], static["olon"]
    r1 = int(np.where(np.nanmin(olat, axis=1) < -60.0)[0].max()) + 1
    ol, olo = olat[:r1, :], olon[:r1, :]
    oa = np.where(np.isfinite(static["areacello"][:r1, :]), static["areacello"][:r1, :], 0.0)
    dp = static["deptho"][:r1, :]
    masks = {}
    for s, cfg in SECTORS.items():
        m = lon_mask(olo, ol, *cfg) & np.isfinite(dp)
        masks[f"{s}_all"] = m
        masks[f"{s}_shelf"] = m & (dp < 2000.0)

    out = {}
    # Use blockcache (2 MB blocks) to minimize HTTP round-trips inside HDF5 chunk table
    with fsspec.open(url, mode="rb", cache_type="bytes", block_size=2**20) as fo:
        with h5py.File(fo, "r") as h:
            var = [k for k in ("thetao", "so") if k in h][0]
            ds = h[var]
            lev = h["lev"][:].astype(np.float64)
            lb = h["lev_bnds"][:].astype(np.float64) if "lev_bnds" in h else None
            dz = np.abs(lb[:, 1] - lb[:, 0]) if lb is not None else np.gradient(lev)
            iz_max = int(np.where(lev <= 800.0)[0].max()) + 1
            b_idx = {b: np.where((lev[:iz_max] >= z0) & (lev[:iz_max] <= z1))[0] for b, (z0, z1) in DEPTH_BANDS.items()}
            for yr in years:
                acc = {}
                for mo in mos:
                    ti = (yr - start_yr) * 12 + mo
                    if ti < 0 or ti >= ds.shape[0]:
                        continue
                    arr = ds[ti, :iz_max, :r1, :].astype(np.float32)
                    arr = np.where(np.abs(arr) > FILL_CUT, np.nan, arr)
                    for b, idx in b_idx.items():
                        sub = arr[idx]
                        wz = dz[idx][:, None, None]
                        fin = np.isfinite(sub)
                        num2d = np.sum(np.where(fin, sub, 0.0) * wz, axis=0)
                        den2d = np.sum(fin * wz, axis=0)
                        for sk, m2d in masks.items():
                            wt = oa * m2d
                            den = float(np.sum(den2d * wt))
                            val = float(np.sum(num2d * wt) / den) if den > 0 else np.nan
                            k = f"{sk}__{b}"
                            acc[k] = acc.get(k, 0.0) + val
                out[str(yr)] = {k: round(v / len(mos), 5) for k, v in acc.items()}
    return out

def stream_amon_2069_2099(sess, mem, static):
    """Stream annual AIS_60_land pr & evspsbl (Gt/yr) and global tas (K) for 2069-2099
    from UKESM1-0-LL ssp245 Amon 205001-210012 files via HTTP Range reads."""
    lon2, lat2 = np.meshgrid(static["alon"], static["alat"])
    areacella = static["areacella"]
    a_land = areacella * static["sftlf"]
    m60 = (lat2 < -60.0)
    sec_yr = 365.0 * 86400.0
    out = {}
    for var in ("pr", "evspsbl", "tas"):
        pfx = f"CMIP6/ScenarioMIP/MOHC/UKESM1-0-LL/ssp245/{mem}/Amon/{var}/gn/"
        key = find_key_matching(sess, pfx, "205001-")
        with fsspec.open(f"{BASE}/{key}", mode="rb", cache_type="readahead", block_size=2**20) as fo:
            with h5py.File(fo, "r") as h:
                # 2050-01 is index 0; 2069-01 is index 19*12=228; 2099-12 is index 50*12=600
                arr = h[var][19 * 12:50 * 12, :, :].astype(np.float64)
                arr = np.where(np.abs(arr) > FILL_CUT, np.nan, arr)
                arr_yr = np.nanmean(arr.reshape(31, 12, arr.shape[1], arr.shape[2]), axis=1)
                yrs = list(range(2069, 2100))
                if var == "tas":
                    vals = [round(float(np.nansum(arr_yr[i] * areacella) / np.sum(areacella)), 5) for i in range(31)]
                    out[var] = {"years": yrs, "global": vals}
                else:
                    vals = [round(float(np.nansum(arr_yr[i][m60] * a_land[m60]) * sec_yr / 1e12), 4) for i in range(31)]
                    out[var] = {"years": yrs, "AIS_60_land": vals}
    return out

def load_atm_static(sess):
    pfx = "ARISE/ARISE/MOHC/UKESM1-0-LL/arise-sai-1p5/r1i1p1f2/fx/"
    out = {}
    for var in ("areacella", "sftlf"):
        r = sess.get(f"{BASE}/?list-type=2&prefix={pfx}{var}/", timeout=20)
        key = sorted([c.find("s3:Key", NS).text for c in ET.fromstring(r.text).findall(".//s3:Contents", NS)])[-1]
        with fsspec.open(f"{BASE}/{key}", mode="rb", cache_type="readahead", block_size=2**20) as fo:
            with h5py.File(fo, "r") as f:
                arr = f[var][:].astype(np.float64)
                arr = np.where(np.abs(arr) > FILL_CUT, np.nan, arr)
                out[var] = arr
                if var == "areacella":
                    out["alat"] = f["lat"][:].astype(np.float64)
                    out["alon"] = f["lon"][:].astype(np.float64)
    if np.nanmax(out["sftlf"]) > 1.5:
        out["sftlf"] = out["sftlf"] / 100.0
    out["sftlf"] = np.where(np.isfinite(out["sftlf"]), out["sftlf"], 0.0)
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["main", "hist", "post2069"], default="main")
    ap.add_argument("--members", default=",".join(MEMBERS))
    ap.add_argument("--years", default="")
    ap.add_argument("--months", default="0,3,6,9")
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"))
    args = ap.parse_args()
    mems = [x.strip() for x in args.members.split(",") if x.strip()]
    if args.mode == "hist":
        years = [int(x) for x in args.years.split(",")] if args.years else [2015, 2018, 2021, 2024]
    elif args.mode == "post2069":
        years = [int(x) for x in args.years.split(",")] if args.years else [2072, 2075, 2080, 2085, 2090, 2095, 2099]
    else:
        years = [int(x) for x in args.years.split(",")] if args.years else [2050, 2052, 2055, 2058, 2060, 2062, 2064, 2066, 2068, 2069]
    mos = [int(x) for x in args.months.split(",")]
    sess = requests.Session()
    static = load_static(sess)
    if args.mode == "hist":
        out_p = os.path.join(args.outdir, "ukesm1_ocn3d_ssp245_hist.json")
        data = json.load(open(out_p)) if os.path.exists(out_p) else {"years": years, "months": mos, "experiments": {"ssp245": {}}}
        exps = [("ssp245", "CMIP6/ScenarioMIP/MOHC/UKESM1-0-LL/ssp245/")]
        key_sub, start_yr = "201501-", 2015
    elif args.mode == "post2069":
        atm_static = load_atm_static(sess)
        out_p = os.path.join(args.outdir, "ukesm1_ssp245_2070_2099.json")
        data = json.load(open(out_p)) if os.path.exists(out_p) else {"ocn_years": years, "months": mos, "experiments": {"ssp245": {}}}
        exps = [("ssp245", "CMIP6/ScenarioMIP/MOHC/UKESM1-0-LL/ssp245/")]
        key_sub, start_yr = "205001-", 2050
    else:
        out_p = os.path.join(args.outdir, "ukesm1_ocn3d.json")
        data = json.load(open(out_p)) if os.path.exists(out_p) else {"years": years, "months": mos, "experiments": {"arise-sai-1p5": {}, "ssp245": {}}}
        exps = [
            ("arise-sai-1p5", "ARISE/ARISE/MOHC/UKESM1-0-LL/arise-sai-1p5/"),
            ("ssp245", "CMIP6/ScenarioMIP/MOHC/UKESM1-0-LL/ssp245/"),
        ]
        key_sub, start_yr = "205001-", 2050

    for ename, pfx in exps:
        for mem in mems:
            rec = data["experiments"][ename].get(mem, {})
            done_flag = ("thetao" in rec and "so" in rec and (args.mode != "post2069" or "amon" in rec))
            if done_flag:
                print(f"[skip UK3d {args.mode}] {ename} {mem}", flush=True)
                continue
            t0 = time.time()
            for var in ("thetao", "so"):
                if var in rec:
                    continue
                key = find_key_matching(sess, f"{pfx}{mem}/Omon/{var}/gn/", key_sub)
                print(f"[start UK3d {args.mode}] {ename} {mem} {var} ...", flush=True)
                rec[var] = stream_var(f"{BASE}/{key}", static, years, mos, start_yr=start_yr)
            if args.mode == "post2069" and "amon" not in rec:
                print(f"[start UK amon 2069-2099] {ename} {mem} ...", flush=True)
                rec["amon"] = stream_amon_2069_2099(sess, mem, atm_static)
            data["experiments"][ename][mem] = rec
            json.dump(data, open(out_p, "w"))
            y_chk = str(years[-1])
            th = rec["thetao"].get(y_chk, {}).get("Amundsen_shelf__400_700", np.nan)
            print(f"[done UK3d {args.mode}] {ename} {mem}: Am_shelf 400-700m thetao({y_chk})={th:.3f} C ({time.time()-t0:.1f}s)", flush=True)

if __name__ == "__main__":
    main()

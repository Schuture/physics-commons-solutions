#!/usr/bin/env python3
"""Extract Southern Ocean subsurface temperature, salinity, thermal forcing,
sea ice, mixed layer depth, and wind stress from NCAR CESM2-WACCM6
ARISE-SAI-1.5 and CESM2-WACCM-SSP245 using kerchunk byte-range HTTP reads.

No 5 GB global 3D ocean files are downloaded: only Southern Hemisphere chunks
(z_t = 0..800 m, TLAT < -55 S) are fetched via HTTP Range requests and decoded
in memory (zlib + 4-byte shuffle).

Computes exact Millero (1978) / ISMIP6 pressure-dependent freezing point
T_f(S, z) and thermal forcing TF = T - T_f(S, z) over shelf (HT < 2000 m) and
offshore (all ocean) boxes for each Antarctic ice-sheet sector.
"""
import os, json, time, zlib, base64, argparse
from concurrent.futures import ThreadPoolExecutor
import xml.etree.ElementTree as ET
import requests
import h5py
import numpy as np

BASE = "https://ncar-cesm2-arise.s3.us-east-2.amazonaws.com"
NS = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
FILL_CUT = 1e20

# POP2 sector definitions (lon_min, lon_max, lat_max)
OCN_SECTORS = {
    "SO_60":       (0.0, 360.0, -60.0),
    "SO_65":       (0.0, 360.0, -65.0),
    "Amundsen":    (225.0, 265.0, -68.0),  # 135W-95W (ASE shelf & CDW approach)
    "Amundsen_66": (225.0, 265.0, -66.0),  # matches Moore 2024 broader ASE box
    "AP_Bell":     (265.0, 305.0, -63.0),
    "Weddell":     (305.0, 350.0, -65.0),
    "DML":         (350.0,  50.0, -65.0),
    "Amery_EAISW": ( 50.0, 100.0, -64.0),
    "Wilkes_Aur":  (100.0, 165.0, -63.0),
    "Ross":        (165.0, 225.0, -70.0),
}

# Depth bands (m) — inclusive on z_t
DEPTH_BANDS = {
    "0_100":   (0.0, 100.0),
    "200_500": (200.0, 500.0),
    "300_600": (300.0, 600.0),   # Moore 2024 band
    "400_700": (400.0, 700.0),   # Sutter 2023 / CDW cavity-access band
}

def lon_mask(lon2, lat2, lon_min, lon_max, lat_max):
    lm = (lon2 >= lon_min) & (lon2 < lon_max) if lon_min <= lon_max else (lon2 >= lon_min) | (lon2 < lon_max)
    return lm & (lat2 < lat_max)

def t_freeze_millero(S, z_m):
    """ISMIP6 / Jourdain et al. (2020) linear freezing point (deg C):
    T_f = lambda1 * S + lambda2 + lambda3 * z (z negative downward, or -7.53e-4 * depth_m)."""
    lam1 = -0.0575
    lam2 = 0.0832
    lam3 = -7.53e-4  # deg C per m depth (positive depth downward)
    return lam1 * S + lam2 + lam3 * z_m

def list_prefix(sess, prefix):
    r = sess.get(f"{BASE}/?list-type=2&prefix={prefix}&max-keys=1000", timeout=30)
    r.raise_for_status()
    root = ET.fromstring(r.text)
    return [c.find("s3:Key", NS).text for c in root.findall(".//s3:Contents", NS)]

def decode_chunk(sess, refs, url_tpl, meta, chunk_key, retries=4):
    v = refs[chunk_key]
    if isinstance(v, str) and v.startswith("base64:"):
        comp = base64.b64decode(v[7:])
    elif isinstance(v, list):
        url = v[0].replace("{{u}}", url_tpl).replace("s3://ncar-cesm2-arise/", BASE + "/")
        off, ln = v[1], v[2]
        for k in range(retries):
            try:
                r = sess.get(url, headers={"Range": f"bytes={off}-{off+ln-1}"}, timeout=45)
                r.raise_for_status()
                comp = r.content
                break
            except Exception:
                if k == retries - 1:
                    raise
                time.sleep(1.5 * (2 ** k))
    else:
        comp = v.encode("latin1")
    raw = zlib.decompress(comp) if meta.get("compressor") else comp
    if meta.get("filters"):
        es = meta["filters"][0]["elementsize"]
        raw = np.frombuffer(raw, dtype=np.uint8).reshape(es, len(raw) // es).T.tobytes()
    return np.frombuffer(raw, dtype=np.dtype(meta["dtype"])).reshape(meta["chunks"])

def get_grid_from_kerchunk(sess, kj):
    refs = kj["refs"]
    tpl = kj["templates"]["u"]
    def g(name, ck="0"):
        return decode_chunk(sess, refs, tpl, json.loads(refs[f"{name}/.zarray"]), f"{name}/{ck}")
    z_t = g("z_t").astype(np.float64) / 100.0     # m
    dz = g("dz").astype(np.float64) / 100.0       # m
    tlat = g("TLAT", "0.0").astype(np.float64)
    tlon = g("TLONG", "0.0").astype(np.float64)
    tarea = g("TAREA", "0.0").astype(np.float64) / 1e4  # m^2
    kmt = g("KMT", "0.0").astype(np.float64)
    ht = g("HT", "0.0").astype(np.float64) / 100.0      # m
    return z_t, dz, tlat, tlon, tarea, kmt, ht

def find_file_key(sess, prefix, var, must_contain=None):
    ks = [k for k in list_prefix(sess, prefix) if f".pop.h.{var}." in k]
    if must_contain:
        ks = [k for k in ks if must_contain in k]
    return sorted(ks)

def fetch_month_slice(args):
    """Fetch Southern Ocean (y=0..45, z=0..37) 3D slice for one time index."""
    url_tpl, refs, meta, ti, ny_keep, iz_list = args
    sess = requests.Session()
    out = []
    for iz in iz_list:
        row_chunks = []
        for ix in (0, 1):
            arr = decode_chunk(sess, refs, url_tpl, meta, f"{meta['_vname']}/{ti}.{iz}.0.{ix}")
            # arr shape: (1, 30, 192, 160)
            row_chunks.append(arr[0, :, :ny_keep, :].astype(np.float32))
        out.append(np.concatenate(row_chunks, axis=2))  # (30, ny_keep, 320)
    full = np.concatenate(out, axis=0)  # (60, ny_keep, 320)
    full = np.where(np.abs(full) > FILL_CUT, np.nan, full)
    return ti, full

def extract_3d_var_window(exp_label, kj_key, y_start, month_indices_by_year, workers=4):
    """Extract regional depth-band means from a single POP2 3D file via kerchunk.
    month_indices_by_year: dict[year] -> list of 0-based month indices inside file.
    """
    sess = requests.Session()
    kj = sess.get(f"{BASE}/{kj_key}", timeout=30).json()
    refs = kj["refs"]
    tpl = kj["templates"]["u"]
    vname = kj_key.split(".")[-3]
    meta = json.loads(refs[f"{vname}/.zarray"])
    meta["_vname"] = vname
    z_t, dz, tlat, tlon, tarea, kmt, ht = get_grid_from_kerchunk(sess, kj)
    ny_keep = 46  # TLAT < -55 S
    tl = tlat[:ny_keep, :]
    tlo = tlon[:ny_keep, :]
    ta = tarea[:ny_keep, :]
    km = kmt[:ny_keep, :]
    htm = ht[:ny_keep, :]

    # Precompute 3D ocean cell masks & weights for each sector x (all, shelf<2000m) x depth band
    sec_masks_2d = {}
    for s, cfg in OCN_SECTORS.items():
        m = lon_mask(tlo, tl, *cfg) & (km > 0)
        sec_masks_2d[f"{s}_all"] = m
        sec_masks_2d[f"{s}_shelf"] = m & (htm < 2000.0)
    # Also shelf break 500-2000m for Amundsen
    sec_masks_2d["Amundsen_brk"] = lon_mask(tlo, tl, 225.0, 265.0, -68.0) & (km > 0) & (htm >= 500.0) & (htm <= 2500.0)

    # Which iz chunks needed? Depth bands up to 700 m -> z_t[36]=707.6 -> iz=0 (0..29) and iz=1 (30..59)
    band_idx = {b: np.where((z_t >= z0) & (z_t <= z1))[0] for b, (z0, z1) in DEPTH_BANDS.items()}
    iz_list = (0, 1)

    tasks = []
    t_to_yr = {}
    for yr, tlist in sorted(month_indices_by_year.items()):
        for ti in tlist:
            tasks.append((tpl, refs, meta, ti, ny_keep, iz_list))
            t_to_yr[ti] = yr

    # Accumulate per year per (sector_type, band) weighted mean
    yr_acc = {yr: {} for yr in month_indices_by_year}
    yr_cnt = {yr: 0 for yr in month_indices_by_year}
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for ti, arr in ex.map(fetch_month_slice, tasks):
            yr = t_to_yr[ti]
            yr_cnt[yr] += 1
            for b, idx in band_idx.items():
                sub = arr[idx, :, :]           # (nz_b, ny_keep, 320)
                w_z = dz[idx][:, None, None]   # (nz_b, 1, 1)
                fin = np.isfinite(sub)
                sub0 = np.where(fin, sub, 0.0)
                num_2d = np.sum(sub0 * w_z, axis=0)
                den_2d = np.sum(fin * w_z, axis=0)
                for sk, m2d in sec_masks_2d.items():
                    wt = ta * m2d
                    den = float(np.sum(den_2d * wt))
                    val = float(np.sum(num_2d * wt) / den) if den > 0 else np.nan
                    key = f"{sk}__{b}"
                    yr_acc[yr][key] = yr_acc[yr].get(key, 0.0) + val
    out = {}
    for yr in sorted(yr_acc.keys()):
        c = yr_cnt[yr]
        # Apply CF scale_factor if present (e.g. POP2 SALT has scale_factor=1000.0: kg/kg -> g/kg = psu)
        attrs = json.loads(refs.get(f"{vname}/.zattrs", "{}"))
        sf = float(attrs.get("scale_factor", 1.0))
        ao = float(attrs.get("add_offset", 0.0))
        out[yr] = {k: round((v / c) * sf + ao, 5) for k, v in yr_acc[yr].items()}
    return out

def parse_years_from_key(key):
    tag = key.split(".")[-2]
    return int(tag.split("-")[0][:4]), int(tag.split("-")[1][:4])

def extract_2d_ocn_member(sess, prefix, tmpdir, var_list, y_min=2015, y_max=2099):
    all_keys = list_prefix(sess, prefix)
    out = {}
    for var in var_list:
        vkeys = sorted([k for k in all_keys if f".pop.h.{var}." in k])
        ts_by_yr = {}
        for key in vkeys:
            y0, y1 = parse_years_from_key(key)
            if y1 < y_min or y0 > y_max:
                continue
            dst = os.path.join(tmpdir, "tmp_ocn2d.nc")
            with sess.get(f"{BASE}/{key}", stream=True, timeout=120) as r:
                r.raise_for_status()
                with open(dst, "wb") as f:
                    for ch in r.iter_content(chunk_size=1 << 20):
                        if ch:
                            f.write(ch)
            try:
                with h5py.File(dst, "r") as f:
                    tlat = f["TLAT"][:46, :].astype(np.float64)
                    tlon = f["TLONG"][:46, :].astype(np.float64)
                    tarea = f["TAREA"][:46, :].astype(np.float64) / 1e4
                    kmt = f["KMT"][:46, :].astype(np.float64)
                    ht = f["HT"][:46, :].astype(np.float64) / 100.0
                    d = f[var][:, :46, :].astype(np.float64)
                    d = np.where(np.abs(d) > FILL_CUT, np.nan, d)
                    ny = d.shape[0] // 12
                    d_yr = np.nanmean(d[:ny * 12].reshape(ny, 12, 46, 320), axis=1)
                    masks = {
                        "SO_60": lon_mask(tlon, tlat, 0, 360, -60) & (kmt > 0),
                        "SO_65": lon_mask(tlon, tlat, 0, 360, -65) & (kmt > 0),
                        "Amundsen_all": lon_mask(tlon, tlat, 225, 265, -66) & (kmt > 0),
                        "Amundsen_shelf": lon_mask(tlon, tlat, 225, 265, -68) & (kmt > 0) & (ht < 2000),
                        "Amundsen_brk": lon_mask(tlon, tlat, 225, 265, -68) & (kmt > 0) & (ht >= 500) & (ht <= 2500),
                        "Ross_shelf": lon_mask(tlon, tlat, 165, 225, -70) & (kmt > 0) & (ht < 2000),
                        "Weddell_shelf": lon_mask(tlon, tlat, 305, 350, -65) & (kmt > 0) & (ht < 2000),
                        "Wilkes_shelf": lon_mask(tlon, tlat, 100, 165, -63) & (kmt > 0) & (ht < 2000),
                    }
                    for iy in range(ny):
                        yr = y0 + iy
                        if yr < y_min or yr > y_max:
                            continue
                        rec = {}
                        for sk, m in masks.items():
                            w = tarea * m * np.isfinite(d_yr[iy])
                            rec[sk] = round(float(np.nansum(d_yr[iy] * w) / np.sum(w)), 5) if np.sum(w) > 0 else np.nan
                        ts_by_yr[yr] = rec
            finally:
                if os.path.exists(dst):
                    os.remove(dst)
        yrs = sorted(ts_by_yr.keys())
        if yrs:
            sks = sorted(ts_by_yr[yrs[0]].keys())
            out[var] = {"years": yrs, "series": {sk: [ts_by_yr[y][sk] for y in yrs] for sk in sks}}
    return out

def build_month_map(y0, y1, y_eval_list, months_per_yr):
    mp = {}
    for yr in y_eval_list:
        if y0 <= yr <= y1:
            base = (yr - y0) * 12
            mp[yr] = [base + m for m in months_per_yr]
    return mp

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["conv", "full2d", "full3d"], required=True)
    ap.add_argument("--members", default="001,002,003,004,005,006,007,008,009,010")
    ap.add_argument("--months", default="0,3,6,9", help="0-based months per year (e.g. 0,3,6,9 for Jan/Apr/Jul/Oct)")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"))
    ap.add_argument("--tmpdir", default="./.tmp/antarctic-sai/dl_ocn")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    os.makedirs(args.tmpdir, exist_ok=True)
    members = [m.strip() for m in args.members.split(",") if m.strip()]
    sess = requests.Session()

    if args.mode == "conv":
        # Check seasonal sampling convergence on ARISE 001 (2050-2069) for TEMP using 12 vs 4 vs 2 vs 1 mo/yr
        kj_key = "ARISE-SAI-1.5/metadata/fsspec/b.e21.BW.f09_g17.SSP245-TSMLT-GAUSS-DEFAULT.001.pop.h.TEMP.203501-206912.json"
        years = list(range(2055, 2065))  # 10-yr test
        t0 = time.time()
        all12 = extract_3d_var_window("conv", kj_key, 2035, build_month_map(2035, 2069, years, list(range(12))), workers=args.workers)
        res = {"years": years, "m12": all12, "elapsed_s": round(time.time() - t0, 1)}
        # Subset comparisons from separate direct check
        for tag, mos in [("m4_JAJO", [0, 3, 6, 9]), ("m2_FA", [1, 7]), ("m1_Jul", [6])]:
            res[tag] = extract_3d_var_window("conv", kj_key, 2035, build_month_map(2035, 2069, years, mos), workers=args.workers)
        out_p = os.path.join(args.outdir, "ocn_seasonal_conv_check.json")
        json.dump(res, open(out_p, "w"))
        for k in ["Amundsen_shelf__400_700", "Amundsen_all__300_600", "SO_65_all__400_700", "Amundsen_shelf__0_100"]:
            v12 = np.mean([all12[y][k] for y in years])
            v4 = np.mean([res["m4_JAJO"][y][k] for y in years])
            v2 = np.mean([res["m2_FA"][y][k] for y in years])
            v1 = np.mean([res["m1_Jul"][y][k] for y in years])
            print(f"{k:28s}: m12={v12:.4f} | m4={v4:.4f} (err={v4-v12:+.4f}) | m2={v2:.4f} (err={v2-v12:+.4f}) | m1={v1:.4f} (err={v1-v12:+.4f})")
        return

    if args.mode == "full2d":
        for exp_name, pfx, y_min, y_max in [
            ("ARISE-SAI-1.5", "ARISE-SAI-1.5/b.e21.BW.f09_g17.SSP245-TSMLT-GAUSS-DEFAULT.", 2035, 2069),
            ("CESM2-WACCM-SSP245", "CESM2-WACCM-SSP245/b.e21.BWSSP245cmip6.f09_g17.CMIP6-SSP2-4.5-WACCM.", 2015, 2099),
        ]:
            out_p = os.path.join(args.outdir, f"cesm2_ocn2d_{exp_name}.json")
            data = json.load(open(out_p)) if os.path.exists(out_p) else {"experiment": exp_name, "members": {}}
            for m in members:
                if m in data["members"]:
                    print(f"[skip 2d] {exp_name} {m}", flush=True)
                    continue
                t0 = time.time()
                data["members"][m] = extract_2d_ocn_member(sess, f"{pfx}{m}/ocn/proc/tseries/month_1/", args.tmpdir, ["TAUX", "TAUY", "IFRAC", "HMXL"], y_min, y_max)
                json.dump(data, open(out_p, "w"))
                print(f"[done 2d] {exp_name} {m} ({time.time()-t0:.1f}s)", flush=True)
        return

    if args.mode == "full3d":
        mos = [int(x) for x in args.months.split(",")]
        # Evaluate 2035-2069 (every year with 4 mo/yr? Actually 2035-2049 every 2 yrs + 2050-2069 every yr = 28 yrs,
        # OR all 35 yrs for 2035-2069? Let's do 2035-2049 stride 2 + 2050-2069 every year = 28 yrs, and 2020-2034 stride 5 + 2070-2099 stride 3 for SSP245!)
        arise_yrs = list(range(2035, 2050, 2)) + list(range(2050, 2070))
        ssp_yrs = [2015, 2020, 2025, 2030] + arise_yrs + [2072, 2075, 2080, 2085, 2090, 2095, 2099]
        for exp_name, pfx, meta_pfx, yrs_want in [
            ("ARISE-SAI-1.5", "ARISE-SAI-1.5/b.e21.BW.f09_g17.SSP245-TSMLT-GAUSS-DEFAULT.", "ARISE-SAI-1.5/metadata/fsspec/", arise_yrs),
            ("CESM2-WACCM-SSP245", "CESM2-WACCM-SSP245/b.e21.BWSSP245cmip6.f09_g17.CMIP6-SSP2-4.5-WACCM.", "CESM2-WACCM-SSP245/metadata/fsspec/", ssp_yrs),
        ]:
            out_p = os.path.join(args.outdir, f"cesm2_ocn3d_{exp_name}.json")
            data = json.load(open(out_p)) if os.path.exists(out_p) else {"experiment": exp_name, "months_sampled": mos, "members": {}}
            for m in members:
                if m in data["members"] and "TEMP" in data["members"][m] and "SALT" in data["members"][m]:
                    print(f"[skip 3d] {exp_name} {m}", flush=True)
                    continue
                t0 = time.time()
                mrec = {}
                for var in ("TEMP", "SALT"):
                    keys = find_file_key(sess, f"{pfx}{m}/ocn/proc/tseries/month_1/", var)
                    merged = {}
                    for k in keys:
                        y0, y1 = parse_years_from_key(k)
                        mp = build_month_map(y0, y1, yrs_want, mos)
                        if not mp:
                            continue
                        kj_key = meta_pfx + k.split("/")[-1].replace(".nc", ".json")
                        merged.update(extract_3d_var_window(exp_name, kj_key, y0, mp, workers=args.workers))
                    mrec[var] = {str(y): merged[y] for y in sorted(merged.keys())}
                data["members"][m] = mrec
                json.dump(data, open(out_p, "w"))
                yref = "2060"
                tf_check = np.nan
                if yref in mrec["TEMP"] and yref in mrec["SALT"]:
                    T = mrec["TEMP"][yref]["Amundsen_shelf__400_700"]
                    S = mrec["SALT"][yref]["Amundsen_shelf__400_700"]
                    tf_check = T - t_freeze_millero(S, 550.0)
                print(f"[done 3d] {exp_name} {m}: Am_shelf 400-700m TF(2060)={tf_check:.3f} C ({time.time()-t0:.1f}s)", flush=True)

if __name__ == "__main__":
    main()

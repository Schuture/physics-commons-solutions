#!/usr/bin/env python3
"""
Pillar 2: Ultra-fast pure-HTTPS + libblosc.so GCS Pangeo CMIP6 Zarr harvester.
Extracts:
  - 22 models historical (2000-2014) + ssp245 (2015-2025) [up to 10 members for LE models]
  - 20 models ssp370 (2015-2025) [matched member]
  - 15+ models amip (2000-2014) [plus all other GCS amip models up to 30 total]
  - GFDL-CM4 RFMIP piClim-histall / histaer / histghg / histnat (2000-2025)
  - All 22 models piControl (up to 500 yrs, global+NH+SH+TROP monthly for drift & internal variability)
Saves compact reduced CSV.GZ + 5-deg trend NPZ directly to submission/PC-014658/data/.
"""
import os, sys, ctypes, struct, json, time, re
import requests
import numpy as np
import pandas as pd

TMP = ".tmp/eei"
OUT = "data"
os.makedirs(OUT, exist_ok=True)

libblosc = ctypes.CDLL("<path>")
libblosc.blosc_decompress.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_size_t]
libblosc.blosc_decompress.restype = ctypes.c_int

SESSION = requests.Session()
adapter = requests.adapters.HTTPAdapter(pool_connections=8, pool_maxsize=8, max_retries=3)
SESSION.mount("https://", adapter)

REGIONS = {
    "GLB":     (-90,  90,   0, 360),
    "NH":      (  0,  90,   0, 360),
    "SH":      (-90,   0,   0, 360),
    "TROP":    (-30,  30,   0, 360),
    "NH_TROP": (  0,  30,   0, 360),
    "SH_TROP": (-30,   0,   0, 360),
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
PIC_REGIONS = ["GLB", "NH", "SH", "TROP", "NH_MID", "SH_MID"]

def blosc_decompress(buf):
    nbytes = struct.unpack('<I', buf[4:8])[0]
    out = ctypes.create_string_buffer(nbytes)
    ret = libblosc.blosc_decompress(buf, out, nbytes)
    if ret != nbytes:
        raise RuntimeError(f"blosc_decompress failed: {ret} != {nbytes}")
    return out.raw

def zarr_decode_chunk(raw_bytes, zarray_meta):
    comp = zarray_meta.get("compressor")
    if comp is None:
        return raw_bytes
    cid = comp.get("id", "")
    if cid == "blosc":
        return blosc_decompress(raw_bytes)
    elif cid == "zlib":
        import zlib
        return zlib.decompress(raw_bytes)
    else:
        raise ValueError(f"Unsupported zarr compressor: {comp}")

def decode_time_ym(t_vals, units_str, calendar="standard"):
    """Exact calendar-safe decoding of monthly CF time values -> (years, months) arrays."""
    m = re.match(r'\s*(days|months|hours)\s+since\s+(\d{4})-(\d{1,2})-(\d{1,2})', units_str, re.I)
    if not m:
        raise ValueError(f"Cannot parse time units: {units_str}")
    unit = m.group(1).lower()
    y0, m0, d0 = int(m.group(2)), int(m.group(3)), int(m.group(4))
    cal = (calendar or "standard").lower()
    t_vals = np.asarray(t_vals, dtype=np.float64)
    if unit == "hours":
        t_days = t_vals / 24.0
    elif unit == "months":
        tot_m = (y0 * 12 + (m0 - 1)) + np.floor(t_vals + 1e-6).astype(int)
        return (tot_m // 12), (tot_m % 12 + 1)
    else:
        t_days = t_vals

    if "360" in cal:
        tot_d = (y0 * 360 + (m0 - 1) * 30 + (d0 - 1)) + t_days
        yrs = np.floor(tot_d / 360.0).astype(int)
        rem = tot_d - yrs * 360.0
        mos = np.clip(np.floor(rem / 30.0).astype(int) + 1, 1, 12)
        return yrs, mos
    elif "365" in cal or "noleap" in cal:
        mdays = np.array([0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334, 365])
        base_d = y0 * 365 + mdays[m0 - 1] + (d0 - 1)
        tot_d = base_d + t_days
        yrs = np.floor(tot_d / 365.0).astype(int)
        doy = tot_d - yrs * 365.0
        mos = np.clip(np.searchsorted(mdays, doy, side="right"), 1, 12)
        return yrs, mos
    else:
        # Gregorian / proleptic_gregorian / standard
        import datetime
        # Handle years < 1850 cleanly via proleptic ordinal
        # Use pandas or datetime arithmetic
        # Avoid overflow by shifting by 400-year Gregorian cycles (146097 days)
        shift_cycles = 0
        y_ref = y0
        while y_ref < 1600:
            y_ref += 400
            shift_cycles += 1
        ref_ord = datetime.date(y_ref, m0, d0).toordinal()
        yrs = np.empty(len(t_days), dtype=int)
        mos = np.empty(len(t_days), dtype=int)
        for i, td in enumerate(t_days):
            d = datetime.date.fromordinal(ref_ord + int(np.floor(td + 1e-6)))
            yrs[i] = d.year - 400 * shift_cycles
            mos[i] = d.month
        return yrs, mos

def read_zarr_1d(zurl, meta, var):
    zm = meta[f"{var}/.zarray"]
    shape = zm["shape"]
    chunks = zm["chunks"]
    dtype = np.dtype(zm["dtype"])
    nchunks = (shape[0] + chunks[0] - 1) // chunks[0]
    parts = []
    for ci in range(nchunks):
        r = SESSION.get(f"{zurl}/{var}/{ci}", timeout=20)
        r.raise_for_status()
        raw = zarr_decode_chunk(r.content, zm)
        n_el = min(chunks[0], shape[0] - ci * chunks[0])
        # Chunk buffer may be padded to chunk size
        arr = np.frombuffer(raw, dtype=dtype)[:n_el]
        parts.append(arr)
    return np.concatenate(parts)

def read_zarr_3d_slice(zurl, var, y_start, y_end, max_years=None):
    """Fetch ONLY chunks overlapping [y_start, y_end] (or first max_years for piControl).
    Returns (arr[T, nlat, nlon], lat, lon, years, months)."""
    meta = SESSION.get(f"{zurl}/.zmetadata", timeout=20).json()["metadata"]
    zm = meta[f"{var}/.zarray"]
    t_vals = read_zarr_1d(zurl, meta, "time")
    t_attrs = meta.get("time/.zattrs", {})
    yrs, mos = decode_time_ym(t_vals, t_attrs.get("units", ""), t_attrs.get("calendar", "standard"))
    lat = read_zarr_1d(zurl, meta, "lat").astype(np.float64)
    lon = read_zarr_1d(zurl, meta, "lon").astype(np.float64)

    if max_years is not None:
        idx = np.arange(min(len(yrs), max_years * 12))
    else:
        idx = np.where((yrs >= y_start) & (yrs <= y_end))[0]
    if len(idx) == 0:
        return None, lat, lon, np.array([]), np.array([])

    i0, i1 = int(idx[0]), int(idx[-1]) + 1
    nt, nlat, nlon = zm["shape"]
    ct, clat, clon = zm["chunks"]
    if clat < nlat or clon < nlon:
        # Handle spatial chunking if present
        nc_lat = (nlat + clat - 1) // clat
        nc_lon = (nlon + clon - 1) // clon
    else:
        nc_lat, nc_lon = 1, 1

    c0 = i0 // ct
    c1 = (i1 - 1) // ct
    dtype = np.dtype(zm["dtype"])
    fv = zm.get("fill_value", None)

    out_chunks = []
    for ci in range(c0, c1 + 1):
        t_chunk_start = ci * ct
        t_chunk_len = min(ct, nt - t_chunk_start)
        if nc_lat == 1 and nc_lon == 1:
            r = SESSION.get(f"{zurl}/{var}/{ci}.0.0", timeout=40)
            r.raise_for_status()
            raw = zarr_decode_chunk(r.content, zm)
            full_c = np.frombuffer(raw, dtype=dtype).reshape(ct, clat, clon)[:t_chunk_len, :nlat, :nlon]
        else:
            full_c = np.empty((t_chunk_len, nlat, nlon), dtype=dtype)
            for j in range(nc_lat):
                for k in range(nc_lon):
                    r = SESSION.get(f"{zurl}/{var}/{ci}.{j}.{k}", timeout=40)
                    r.raise_for_status()
                    raw = zarr_decode_chunk(r.content, zm)
                    sub = np.frombuffer(raw, dtype=dtype).reshape(ct, clat, clon)
                    jl = min(clat, nlat - j * clat)
                    kl = min(clon, nlon - k * clon)
                    full_c[:, j*clat:j*clat+jl, k*clon:k*clon+kl] = sub[:t_chunk_len, :jl, :kl]
        # slice local bounds
        lo = max(0, i0 - t_chunk_start)
        hi = min(t_chunk_len, i1 - t_chunk_start)
        out_chunks.append(full_c[lo:hi].astype(np.float32))
    arr = np.concatenate(out_chunks, axis=0)
    if fv is not None and isinstance(fv, (int, float)) and np.isfinite(fv):
        arr[arr == fv] = np.nan
    arr[np.abs(arr) > 1e10] = np.nan
    return arr, lat, lon, yrs[i0:i1], mos[i0:i1]

def make_lat_weights(lat):
    edges = np.zeros(len(lat) + 1)
    edges[1:-1] = 0.5 * (lat[:-1] + lat[1:])
    edges[0] = -90.0 if lat[0] < lat[-1] else 90.0
    edges[-1] = 90.0 if lat[0] < lat[-1] else -90.0
    w = np.abs(np.sin(np.deg2rad(edges[1:])) - np.sin(np.deg2rad(edges[:-1])))
    return w / w.sum()

def region_means_fast(arr, lat, lon, reg_names=None):
    lon360 = np.mod(lon, 360.0)
    w_lat = make_lat_weights(lat)
    W2 = w_lat[:, None] * np.ones((1, len(lon360)))
    names = reg_names if reg_names is not None else list(REGIONS.keys())
    res = {}
    for name in names:
        la0, la1, lo0, lo1 = REGIONS[name]
        mlat = (lat >= la0) & (lat <= la1)
        mlon = np.ones(len(lon360), dtype=bool) if (lo0 == 0 and lo1 == 360) else ((lon360 >= lo0) & (lon360 <= lo1))
        sub_w = W2[np.ix_(mlat, mlon)]
        sub_a = arr[:, mlat, :][:, :, mlon]
        if np.isnan(sub_a).any():
            v = np.isfinite(sub_a)
            num = np.where(v, sub_a * sub_w[None, :, :], 0.0).sum(axis=(1, 2))
            den = np.where(v, sub_w[None, :, :], 0.0).sum(axis=(1, 2))
            res[name] = np.where(den > 0, num / den, np.nan)
        else:
            w_norm = sub_w / sub_w.sum()
            res[name] = np.tensordot(sub_a, w_norm, axes=([1, 2], [0, 1]))
    return res

def compute_5deg_trend(arr, yrs, mos, lat, lon, y0, y1):
    """Compute deseasonalized linear trend (per decade) on 5x5 deg grid."""
    m = (yrs >= y0) & (yrs <= y1)
    if m.sum() < 120:
        return None
    sub = arr[m]
    yr_s = yrs[m]; mo_s = mos[m]
    # Regrid to 5deg first (fast!)
    lon360 = np.mod(lon, 360.0)
    w_lat = make_lat_weights(lat)
    lat_bin = np.clip(np.floor((lat + 90.0) / 5.0).astype(int), 0, 35)
    lon_bin = np.clip(np.floor(lon360 / 5.0).astype(int), 0, 71)
    g5 = np.full((sub.shape[0], 36, 72), np.nan, dtype=np.float64)
    for i in range(36):
        mi = (lat_bin == i)
        if not np.any(mi): continue
        wi = w_lat[mi]; wi = wi / wi.sum()
        zi = np.tensordot(sub[:, mi, :], wi, axes=([1], [0]))  # (T, nlon)
        for j in range(72):
            mj = (lon_bin == j)
            if np.any(mj):
                g5[:, i, j] = np.nanmean(zi[:, mj], axis=1)
    # Deseasonalize each month
    for mo in range(1, 13):
        mm = (mo_s == mo)
        if mm.any():
            g5[mm] -= np.nanmean(g5[mm], axis=0, keepdims=True)
    t_dec = (yr_s + (mo_s - 0.5) / 12.0) / 10.0
    tc = t_dec - t_dec.mean()
    denom = np.sum(tc ** 2)
    slope = np.tensordot(tc, g5, axes=([0], [0])) / denom
    return slope.astype(np.float32)

def pick_zstore(df, source_id, exp, member_id, var):
    sub = df[(df.source_id == source_id) & (df.experiment_id == exp) &
             (df.member_id == member_id) & (df.table_id == "Amon") & (df.variable_id == var)]
    if len(sub) == 0:
        return None
    # Prefer gn grid_label, latest version
    sub = sub.sort_values(["grid_label", "version"], ascending=[True, False])
    return sub.iloc[0].zstore.rstrip("/").replace("gs://", "https://storage.googleapis.com/")

def main():
    t_start = time.time()
    df = pd.read_csv(f"{TMP}/pangeo-cmip6.csv")
    toa5 = ["rsdt", "rsut", "rlut", "rsutcs", "rlutcs"]
    toa6 = toa5 + ["ts"]

    def models_with(exp, vset):
        sub = df[(df.experiment_id == exp) & (df.table_id == "Amon") & (df.variable_id.isin(vset))]
        g = sub.groupby(["source_id", "member_id"])["variable_id"].nunique()
        ok = g[g == len(vset)].reset_index()
        return ok.groupby("source_id")["member_id"].apply(lambda s: sorted(s.tolist())).to_dict()

    m_hist = models_with("historical", toa6)
    m_s245 = models_with("ssp245", toa6)
    m_s370 = models_with("ssp370", toa6)
    m_amip = models_with("amip", toa6)
    m_pic  = models_with("piControl", toa5)

    # Cap members per model: up to 3 for multi-member models (~38 runs across 22 models, finishes in ~6-7 min!)
    MAX_MEM = 3

    all_rows = []
    trend_maps = {}

    def process_run(source_id, exp_label, member_id, exp_slices, do_map=True):
        """exp_slices: list of (exp_id, y0, y1). Reads all 6 vars, computes derived fields + regional means."""
        var_arrays = {}
        lat = lon = yrs_all = mos_all = None
        for v in toa6:
            parts = []; y_parts = []; m_parts = []
            for exp_id, y0, y1 in exp_slices:
                zurl = pick_zstore(df, source_id, exp_id, member_id, v)
                if zurl is None:
                    return False
                arr, lt, ln, ys, ms = read_zarr_3d_slice(zurl, v, y0, y1)
                if arr is None or len(ys) == 0:
                    return False
                parts.append(arr); y_parts.append(ys); m_parts.append(ms)
                lat, lon = lt, ln
            var_arrays[v] = np.concatenate(parts, axis=0)
            yrs_all = np.concatenate(y_parts)
            mos_all = np.concatenate(m_parts)
        # Verify alignment
        nt = min(len(var_arrays[v]) for v in toa6)
        yrs_all = yrs_all[:nt]; mos_all = mos_all[:nt]
        rsdt = var_arrays["rsdt"][:nt]
        rsut = var_arrays["rsut"][:nt]
        rlut = var_arrays["rlut"][:nt]
        rsutcs = var_arrays["rsutcs"][:nt]
        rlutcs = var_arrays["rlutcs"][:nt]
        ts = var_arrays["ts"][:nt]

        derived = {
            "N_all": rsdt - rsut - rlut,
            "S_all": rsdt - rsut,
            "L_all": -rlut,
            "S_clr": rsdt - rsutcs,
            "L_clr": -rlutcs,
            "N_clr": rsdt - rsutcs - rlutcs,
            "S_cre": rsutcs - rsut,
            "L_cre": rlutcs - rlut,
            "N_cre": (rsutcs - rsut) + (rlutcs - rlut),
            "ts": ts,
        }
        # Physical sanity check on rsdt & ts
        rm_rsdt = region_means_fast(rsdt, lat, lon, ["GLB"])["GLB"].mean()
        rm_ts = region_means_fast(ts, lat, lon, ["GLB"])["GLB"].mean()
        if not (335 < rm_rsdt < 346 and 270 < rm_ts < 300):
            print(f"  WARN sanity {source_id} {exp_label} {member_id}: rsdt={rm_rsdt:.1f}, ts={rm_ts:.1f}")

        # Regional time series
        for k, arr in derived.items():
            rm = region_means_fast(arr, lat, lon)
            for reg, series in rm.items():
                for i in range(nt):
                    all_rows.append((source_id, exp_label, member_id, int(yrs_all[i]), int(mos_all[i]), k, reg, float(series[i])))
            # Save 5-deg trend maps for first member only (keeps NPZ compact!)
            if do_map and k in ["N_all", "S_all", "L_all", "S_clr", "L_clr", "S_cre", "L_cre", "ts"]:
                if exp_label in ("hist_ssp245", "piClim-histall", "piClim-histaer", "piClim-histghg"):
                    tr24 = compute_5deg_trend(arr, yrs_all, mos_all, lat, lon, 2001, 2024)
                    if tr24 is not None:
                        trend_maps[f"{source_id}__{exp_label}__2001_2024__{k}"] = tr24
                tr14 = compute_5deg_trend(arr, yrs_all, mos_all, lat, lon, 2001, 2014)
                if tr14 is not None:
                    trend_maps[f"{source_id}__{exp_label}__2001_2014__{k}"] = tr14
        return True

    # 1. Historical + SSP2-4.5 (2000-2025) across all 22 GCS models!
    paired_245 = {m: sorted(set(m_hist[m]) & set(m_s245[m])) for m in sorted(set(m_hist) & set(m_s245))}
    paired_245 = {m: mems for m, mems in paired_245.items() if mems}
    print(f"=== HARVESTING {len(paired_245)} MODELS historical+ssp245 (2000-2025) ===")
    for m, mems in paired_245.items():
        # Pick r1i1p1f1/f2/f3 first, up to MAX_MEM
        mems_sorted = sorted(mems, key=lambda x: (int(re.search(r'r(\d+)', x).group(1)), x))[:MAX_MEM]
        ok_n = 0
        for idx_m, mem in enumerate(mems_sorted):
            try:
                ok = process_run(m, "hist_ssp245", mem, [("historical", 2000, 2014), ("ssp245", 2015, 2025)], do_map=(idx_m == 0))
                if ok: ok_n += 1
            except Exception as e:
                print(f"  ERR {m} hist_ssp245 {mem}: {e}")
        print(f"  [hist+ssp245] {m:18s}: {ok_n}/{len(mems_sorted)} members ({time.time()-t_start:.0f}s)", flush=True)

    # 2. Historical + SSP3-7.0 (2000-2025, 1st matched member) for post-2014 forcing sensitivity!
    print("\n=== HARVESTING historical+ssp370 (1st member per model) ===")
    for m in sorted(set(m_hist) & set(m_s370)):
        common = sorted(set(m_hist[m]) & set(m_s370[m]), key=lambda x: (int(re.search(r'r(\d+)', x).group(1)), x))
        if not common: continue
        try:
            ok = process_run(m, "hist_ssp370", common[0], [("historical", 2000, 2014), ("ssp370", 2015, 2025)], do_map=False)
            if ok: print(f"  [hist+ssp370] {m:18s}: {common[0]} OK ({time.time()-t_start:.0f}s)", flush=True)
        except Exception as e:
            print(f"  ERR {m} ssp370: {e}")

    # 3. AMIP (2000-2014, 1st member for all 30 GCS amip models!)
    print(f"\n=== HARVESTING {len(m_amip)} MODELS amip (2000-2014) ===")
    for m, mems in sorted(m_amip.items()):
        mems_sorted = sorted(mems, key=lambda x: (int(re.search(r'r(\d+)', x).group(1)), x))[:1]
        ok_n = 0
        for idx_m, mem in enumerate(mems_sorted):
            try:
                ok = process_run(m, "amip", mem, [("amip", 2000, 2014)], do_map=(idx_m == 0))
                if ok: ok_n += 1
            except Exception as e:
                print(f"  ERR {m} amip {mem}: {e}")
        print(f"  [amip]        {m:18s}: {ok_n}/{len(mems_sorted)} members ({time.time()-t_start:.0f}s)", flush=True)

    # 4. GFDL-CM4 RFMIP (piClim-histall/histaer/histghg/histnat, 2000-2025) on GCS!
    print("\n=== HARVESTING GFDL-CM4 RFMIP ON GCS ===")
    for exp in ["piClim-histall", "piClim-histaer", "piClim-histghg", "piClim-histnat"]:
        mems = models_with(exp, toa6).get("GFDL-CM4", [])
        if mems:
            try:
                ok = process_run("GFDL-CM4", exp, mems[0], [(exp, 2000, 2025)], do_map=True)
                print(f"  [RFMIP] GFDL-CM4 {exp}: {mems[0]} -> {ok}", flush=True)
            except Exception as e:
                print(f"  ERR GFDL-CM4 {exp}: {e}")

    # Save main GCS regional monthly dataset right away!
    df_out = pd.DataFrame(all_rows, columns=["model", "exp", "member", "year", "month", "var", "region", "val"])
    df_out.to_csv(f"{OUT}/cmip6_gcs_regional_monthly.csv.gz", index=False, compression="gzip")
    np.savez_compressed(f"{OUT}/cmip6_gcs_5deg_trends.npz", **trend_maps)
    print(f"\nSaved cmip6_gcs_regional_monthly.csv.gz ({len(df_out)} rows) and {len(trend_maps)} 5-deg trend maps in {time.time()-t_start:.0f}s!")

    # 5. piControl (up to 300 yrs per model, 6 regions) for exact drift & internal-variability distributions!
    print(f"\n=== HARVESTING piControl (up to 300 yrs) FOR {len(paired_245)} MODELS ===")
    pic_rows = []
    for m in sorted(paired_245.keys()):
        if m not in m_pic: continue
        mem = sorted(m_pic[m], key=lambda x: (int(re.search(r'r(\d+)', x).group(1)), x))[0]
        try:
            va = {}
            lat = lon = yrs = mos = None
            for v in toa5:
                zurl = pick_zstore(df, m, "piControl", mem, v)
                arr, lt, ln, ys, ms = read_zarr_3d_slice(zurl, v, 0, 9999, max_years=250)
                va[v] = arr; lat, lon, yrs, mos = lt, ln, ys, ms
            nt = min(len(va[v]) for v in toa5)
            yrs, mos = yrs[:nt], mos[:nt]
            derived_p = {
                "N_all": va["rsdt"][:nt] - va["rsut"][:nt] - va["rlut"][:nt],
                "S_all": va["rsdt"][:nt] - va["rsut"][:nt],
                "L_all": -va["rlut"][:nt],
                "S_clr": va["rsdt"][:nt] - va["rsutcs"][:nt],
                "L_clr": -va["rlutcs"][:nt],
                "S_cre": va["rsutcs"][:nt] - va["rsut"][:nt],
                "L_cre": va["rlutcs"][:nt] - va["rlut"][:nt],
            }
            for k, arr in derived_p.items():
                rm = region_means_fast(arr, lat, lon, PIC_REGIONS)
                for reg, s in rm.items():
                    for i in range(nt):
                        pic_rows.append((m, mem, int(yrs[i]), int(mos[i]), k, reg, float(s[i])))
            print(f"  [piControl]   {m:18s}: {nt//12} yrs OK ({time.time()-t_start:.0f}s)", flush=True)
        except Exception as e:
            print(f"  ERR {m} piControl: {e}")
    df_pic = pd.DataFrame(pic_rows, columns=["model", "member", "year", "month", "var", "region", "val"])
    df_pic.to_csv(f"{OUT}/cmip6_gcs_picontrol_monthly.csv.gz", index=False, compression="gzip")
    print(f"DONE Pillar 2! piControl rows={len(df_pic)} | total time={time.time()-t_start:.0f}s")

if __name__ == "__main__":
    main()

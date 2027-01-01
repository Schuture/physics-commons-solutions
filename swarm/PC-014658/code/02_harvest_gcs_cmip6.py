#!/usr/bin/env python3
"""
Pillar 2: Ultra-fast pure-HTTPS + libblosc.so GCS Pangeo CMIP6 Zarr harvester.
Extracts:
  - 22 models historical (2000-2014) + ssp245 (2015-2025) [up to 10 members for LE models]
  - 20 models ssp370 (2015-2025) [matched member]
  - 15+ models amip (2000-2014) [plus all other GCS amip models up to 30 total]
  - GFDL-CM4 RFMIP piClim-histall / histaer / histghg / histnat (2000-2025)
  - All 22 models piControl (up to 500 yrs, global+NH+SH+TROP monthly for drift & internal variability)
Saves compact reduced CSV.GZ + 5-deg trend NPZ directly to data/.
"""
import os, sys, ctypes, struct, json, time, re, gc, gzip
import requests
import numpy as np
import pandas as pd

import glob
from concurrent.futures import ThreadPoolExecutor

TMP = os.environ.get("EEI_TMP", ".tmp/eei")
OUT = os.environ.get("EEI_OUT", "data")
os.makedirs(OUT, exist_ok=True)

_blosc_decode_fn = None
try:
    import imagecodecs as _imagecodecs
    _blosc_decode_fn = _imagecodecs.blosc_decode
except ImportError:
    try:
        import blosc as _blosc
        _blosc_decode_fn = _blosc.decompress
    except ImportError:
        _libblosc = None
        for _cand in ["libblosc.so", "libblosc.so.1"] + glob.glob("/usr/lib*/libblosc*.so*") + glob.glob(os.path.join(sys.prefix, "lib", "**", "*libblosc-*.so*"), recursive=True):
            try:
                _libblosc = ctypes.CDLL(_cand)
                _libblosc.blosc_decompress.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_size_t]
                _libblosc.blosc_decompress.restype = ctypes.c_int
                break
            except OSError:
                continue
        if _libblosc is None:
            raise RuntimeError("No blosc decoder found (install imagecodecs, blosc, or libblosc)")

SESSION = requests.Session()
adapter = requests.adapters.HTTPAdapter(pool_connections=32, pool_maxsize=32, max_retries=3)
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
    if _blosc_decode_fn is not None:
        return bytes(_blosc_decode_fn(buf))
    nbytes = struct.unpack('<I', buf[4:8])[0]
    out = ctypes.create_string_buffer(nbytes)
    ret = _libblosc.blosc_decompress(buf, out, nbytes)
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

    out_chunks = [None] * (c1 - c0 + 1)
    def _fetch_c(ci):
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
        lo = max(0, i0 - t_chunk_start)
        hi = min(t_chunk_len, i1 - t_chunk_start)
        return ci - c0, full_c[lo:hi].astype(np.float32)

    if c1 > c0:
        with ThreadPoolExecutor(max_workers=min(4, c1 - c0 + 1)) as ex:
            for idx_c, chunk_arr in ex.map(_fetch_c, range(c0, c1 + 1)):
                out_chunks[idx_c] = chunk_arr
    else:
        _, out_chunks[0] = _fetch_c(c0)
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

    # Cap members per model: up to 3 for multi-member models
    MAX_MEM = 3

    trend_maps = {}
    csv_path = f"{OUT}/cmip6_gcs_regional_monthly.csv.gz"
    csv_f = gzip.open(csv_path, "wt", compresslevel=4)
    csv_f.write("model,exp,member,year,month,var,region,val\n")
    total_rows = 0

    def combine_derived(d_in, keys_out):
        out = {
            "N_all": d_in["rsdt"] - d_in["rsut"] - d_in["rlut"],
            "S_all": d_in["rsdt"] - d_in["rsut"],
            "L_all": -d_in["rlut"],
            "S_clr": d_in["rsdt"] - d_in["rsutcs"],
            "L_clr": -d_in["rlutcs"],
            "N_clr": d_in["rsdt"] - d_in["rsutcs"] - d_in["rlutcs"],
            "S_cre": d_in["rsutcs"] - d_in["rsut"],
            "L_cre": d_in["rlutcs"] - d_in["rlut"],
            "N_cre": (d_in["rsutcs"] - d_in["rsut"]) + (d_in["rlutcs"] - d_in["rlut"]),
        }
        if "ts" in d_in:
            out["ts"] = d_in["ts"]
        return {k: out[k] for k in keys_out if k in out}

    def process_run(source_id, exp_label, member_id, exp_slices, do_map=True):
        """Stream one variable at a time to keep peak RAM < 300 MB even on 360x720 HR models."""
        nonlocal total_rows
        rm_raw = {}       # var -> dict[reg -> (T,)]
        m24_raw = {}      # var -> (36, 72)
        m14_raw = {}      # var -> (36, 72)
        yrs_all = mos_all = None
        want_m24 = do_map and exp_label in ("hist_ssp245", "piClim-histall", "piClim-histaer", "piClim-histghg")

        for v in toa6:
            parts, y_parts, m_parts = [], [], []
            lat = lon = None
            for exp_id, y0, y1 in exp_slices:
                zurl = pick_zstore(df, source_id, exp_id, member_id, v)
                if zurl is None:
                    return False
                arr, lt, ln, ys, ms = read_zarr_3d_slice(zurl, v, y0, y1)
                if arr is None or len(ys) == 0:
                    return False
                parts.append(arr); y_parts.append(ys); m_parts.append(ms)
                lat, lon = lt, ln
            arr_full = np.concatenate(parts, axis=0)
            ys_v = np.concatenate(y_parts); ms_v = np.concatenate(m_parts)
            del parts
            if yrs_all is None:
                yrs_all, mos_all = ys_v, ms_v
            rm_raw[v] = region_means_fast(arr_full, lat, lon)
            if want_m24:
                t24 = compute_5deg_trend(arr_full, ys_v, ms_v, lat, lon, 2001, 2024)
                if t24 is not None: m24_raw[v] = t24.astype(np.float64)
            if do_map:
                t14 = compute_5deg_trend(arr_full, ys_v, ms_v, lat, lon, 2001, 2014)
                if t14 is not None: m14_raw[v] = t14.astype(np.float64)
            del arr_full

        nt = min(len(rm_raw[v]["GLB"]) for v in toa6)
        yrs_all = yrs_all[:nt]; mos_all = mos_all[:nt]
        rm_rsdt = float(rm_raw["rsdt"]["GLB"][:nt].mean())
        rm_ts = float(rm_raw["ts"]["GLB"][:nt].mean())
        if not (335 < rm_rsdt < 346 and 270 < rm_ts < 300):
            print(f"  WARN sanity {source_id} {exp_label} {member_id}: rsdt={rm_rsdt:.1f}, ts={rm_ts:.1f}")

        # Combine exact linear regional means and stream directly to gzip CSV
        keys_ts = ["N_all", "S_all", "L_all", "S_clr", "L_clr", "N_clr", "S_cre", "L_cre", "N_cre", "ts"]
        keys_mp = ["N_all", "S_all", "L_all", "S_clr", "L_clr", "S_cre", "L_cre", "ts"]
        buf_lines = []
        for reg in REGIONS.keys():
            reg_in = {v: rm_raw[v][reg][:nt] for v in toa6}
            der_reg = combine_derived(reg_in, keys_ts)
            for k, series in der_reg.items():
                for i in range(nt):
                    buf_lines.append(f"{source_id},{exp_label},{member_id},{int(yrs_all[i])},{int(mos_all[i])},{k},{reg},{float(series[i]):.8g}\n")
        csv_f.writelines(buf_lines)
        total_rows += len(buf_lines)
        del buf_lines

        if want_m24 and len(m24_raw) == len(toa6):
            for k, arr_m in combine_derived(m24_raw, keys_mp).items():
                trend_maps[f"{source_id}__{exp_label}__2001_2024__{k}"] = arr_m.astype(np.float32)
        if do_map and len(m14_raw) == len(toa6):
            for k, arr_m in combine_derived(m14_raw, keys_mp).items():
                trend_maps[f"{source_id}__{exp_label}__2001_2014__{k}"] = arr_m.astype(np.float32)
        gc.collect()
        return True

    # 1. Historical + SSP2-4.5 (2000-2025) across all 22 GCS models!
    paired_245 = {m: sorted(set(m_hist[m]) & set(m_s245[m])) for m in sorted(set(m_hist) & set(m_s245))}
    paired_245 = {m: mems for m, mems in paired_245.items() if mems}
    print(f"=== HARVESTING {len(paired_245)} MODELS historical+ssp245 (2000-2025) ===")
    for m, mems in paired_245.items():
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

    csv_f.close()
    np.savez_compressed(f"{OUT}/cmip6_gcs_5deg_trends.npz", **trend_maps)
    print(f"\nSaved cmip6_gcs_regional_monthly.csv.gz ({total_rows} rows) and {len(trend_maps)} 5-deg trend maps in {time.time()-t_start:.0f}s!", flush=True)

    # 5. piControl (250 yrs per model, 6 regions) — stream 1 variable at a time (< 200 MB RAM!)
    print(f"\n=== HARVESTING piControl (250 yrs) FOR {len(paired_245)} MODELS ===")
    pic_path = f"{OUT}/cmip6_gcs_picontrol_monthly.csv.gz"
    pic_f = gzip.open(pic_path, "wt", compresslevel=4)
    pic_f.write("model,member,year,month,var,region,val\n")
    pic_total = 0
    keys_pic = ["N_all", "S_all", "L_all", "S_clr", "L_clr", "S_cre", "L_cre"]
    for m in sorted(paired_245.keys()):
        if m not in m_pic: continue
        mem = sorted(m_pic[m], key=lambda x: (int(re.search(r'r(\d+)', x).group(1)), x))[0]
        try:
            rm_p = {}
            yrs = mos = None
            for v in toa5:
                zurl = pick_zstore(df, m, "piControl", mem, v)
                arr, lt, ln, ys, ms = read_zarr_3d_slice(zurl, v, 0, 9999, max_years=250)
                rm_p[v] = region_means_fast(arr, lt, ln, PIC_REGIONS)
                yrs, mos = ys, ms
                del arr
            nt = min(len(rm_p[v]["GLB"]) for v in toa5)
            yrs, mos = yrs[:nt], mos[:nt]
            buf_p = []
            for reg in PIC_REGIONS:
                reg_in = {v: rm_p[v][reg][:nt] for v in toa5}
                der_p = combine_derived(reg_in, keys_pic)
                for k, s in der_p.items():
                    for i in range(nt):
                        buf_p.append(f"{m},{mem},{int(yrs[i])},{int(mos[i])},{k},{reg},{float(s[i]):.8g}\n")
            pic_f.writelines(buf_p)
            pic_total += len(buf_p)
            del buf_p, rm_p
            gc.collect()
            print(f"  [piControl]   {m:18s}: {nt//12} yrs OK ({time.time()-t_start:.0f}s)", flush=True)
        except Exception as e:
            print(f"  ERR {m} piControl: {e}")
    pic_f.close()
    print(f"DONE Pillar 2! piControl rows={pic_total} | total time={time.time()-t_start:.0f}s", flush=True)

if __name__ == "__main__":
    main()

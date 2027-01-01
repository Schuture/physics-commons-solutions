#!/usr/bin/env python3
"""
Pillar 3: ESGF HTTPServer harvester for the exact 4-way closure core:
  1. RFMIP transient ERF (2000-2025): piClim-histall, piClim-histaer, piClim-histghg, piClim-histnat
     for CanESM5, GISS-E2-1-G, HadGEM3-GC31-LL, IPSL-CM6A-LR, MIROC6, NorESM2-LM (6 models; + GFDL-CM4 from GCS = 7!).
  2. CFMIP prescribed-SST fixed-forcing (2000-2014): amip-piForcing
     for all 9 models: CanESM5, CESM2, CNRM-CM6-1, GISS-E2-1-G, HadGEM3-GC31-LL, IPSL-CM6A-LR, MIROC6, MRI-ESM2-0, TaiESM1.
  3. Extra coupled+amip models not in GCS matched historical+ssp245:
     GISS-E2-1-G, NorESM2-LM, CESM2, ACCESS-ESM1-5, EC-Earth3 (historical+ssp245 2000-2025 + amip 2000-2014).
Immediately reduces every downloaded NetCDF file to compact regional monthly means + 5-deg trend maps and deletes raw NCs.
"""
import os, re, time, json
import requests
import h5py
from scipy.io import netcdf_file
import numpy as np
import pandas as pd

TMP = os.environ.get("EEI_TMP", ".tmp/eei/esgf_raw")
OUT = os.environ.get("EEI_OUT", "data")
os.makedirs(TMP, exist_ok=True)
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

def decode_time_ym(t_vals, units_str, calendar="standard"):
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
        shift_cycles = 0; y_ref = y0
        while y_ref < 1600:
            y_ref += 400; shift_cycles += 1
        ref_ord = datetime.date(y_ref, m0, d0).toordinal()
        yrs = np.empty(len(t_days), dtype=int); mos = np.empty(len(t_days), dtype=int)
        for i, td in enumerate(t_days):
            d = datetime.date.fromordinal(ref_ord + int(np.floor(td + 1e-6)))
            yrs[i] = d.year - 400 * shift_cycles; mos[i] = d.month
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
    m = (yrs >= y0) & (yrs <= y1)
    if m.sum() < 120: return None
    sub = arr[m]; yr_s = yrs[m]; mo_s = mos[m]
    lon360 = np.mod(lon, 360.0)
    w_lat = make_lat_weights(lat)
    lat_bin = np.clip(np.floor((lat + 90.0) / 5.0).astype(int), 0, 35)
    lon_bin = np.clip(np.floor(lon360 / 5.0).astype(int), 0, 71)
    g5 = np.full((sub.shape[0], 36, 72), np.nan, dtype=np.float64)
    for i in range(36):
        mi = (lat_bin == i)
        if not np.any(mi): continue
        wi = w_lat[mi]; wi = wi / wi.sum()
        zi = np.tensordot(sub[:, mi, :], wi, axes=([1], [0]))
        for j in range(72):
            mj = (lon_bin == j)
            if np.any(mj): g5[:, i, j] = np.nanmean(zi[:, mj], axis=1)
    for mo in range(1, 13):
        mm = (mo_s == mo)
        if mm.any(): g5[mm] -= np.nanmean(g5[mm], axis=0, keepdims=True)
    t_dec = (yr_s + (mo_s - 0.5) / 12.0) / 10.0
    tc = t_dec - t_dec.mean()
    return (np.tensordot(tc, g5, axes=([0], [0])) / np.sum(tc ** 2)).astype(np.float32)

def score_url(url):
    # Strongly prefer fast US/EU Globus & ORNL/LLNL/DKRZ/CEDA nodes over slow/dead mirrors
    if "globus.org" in url: return 100
    if "ornl.gov" in url or "llnl.gov" in url or "nccs.nasa.gov" in url: return 90
    if "ceda.ac.uk" in url or "dkrz.de" in url or "ipsl" in url or "cnrm" in url: return 70
    if "nci.org.au" in url or "cccma" in url: return 60
    if "diasjp.net" in url: return 10
    return 40

def esgf_fetch_var_slice(source_id, exp_id, member_id, var, y_start, y_end):
    """Query ESGF for files overlapping [y_start, y_end], download, slice, and delete raw NC."""
    params = {
        "project": "CMIP6", "source_id": source_id, "experiment_id": exp_id,
        "variable_id": var, "frequency": "mon", "type": "File", "latest": "true",
        "format": "application/solr+json", "limit": 200
    }
    if member_id:
        params["member_id"] = member_id
    r = SESSION.get("https://esgf-node.llnl.gov/esg-search/search", params=params, timeout=25)
    docs = r.json().get("response", {}).get("docs", [])
    if not docs:
        return None, None, None, None, None, None

    # Group by member_id, prefer requested or first r1*
    by_mem = {}
    for d in docs:
        mem = d.get("member_id", [""])[0]
        title = d.get("title", "")
        mm = re.search(r'(\d{6})-(\d{6})\.nc', title)
        if not mm: continue
        s_yr, e_yr = int(mm.group(1)[:4]), int(mm.group(2)[:4])
        if e_yr < y_start or s_yr > y_end: continue
        urls = [u.split("|")[0] for u in d.get("url", []) if "HTTPServer" in u]
        if not urls: continue
        key = (mem, title)
        if key not in by_mem:
            by_mem[key] = (s_yr, e_yr, [])
        by_mem[key][2].extend(urls)

    if not by_mem:
        return None, None, None, None, None, None

    # Pick member_id with full coverage up to y_end (prefer highest max_end, then lowest r-number)
    mem_max_end = {}
    for (mem, title), (s_yr, e_yr, urls) in by_mem.items():
        mem_max_end[mem] = max(mem_max_end.get(mem, 0), e_yr)
    mems = sorted(mem_max_end.keys(),
                  key=lambda x: (-min(mem_max_end[x], y_end), int(re.search(r'r(\d+)', x).group(1)), x))
    chosen_mem = member_id if (member_id and member_id in mems and mem_max_end[member_id] >= min(y_end, max(mem_max_end.values()))) else mems[0]
    files = sorted([(v[0], v[1], k[1], sorted(set(v[2]), key=score_url, reverse=True))
                    for k, v in by_mem.items() if k[0] == chosen_mem])

    # Deduplicate overlapping titles (keep one per date span)
    seen_spans = set()
    uniq_files = []
    for s_yr, e_yr, title, urls in files:
        span = (s_yr, e_yr)
        if span in seen_spans: continue
        seen_spans.add(span)
        uniq_files.append((s_yr, e_yr, title, urls))

    arr_parts, y_parts, m_parts = [], [], []
    lat = lon = None
    for s_yr, e_yr, title, urls in uniq_files:
        local = os.path.join(TMP, title)
        ok = False
        for u in urls[:4]:
            try:
                resp = SESSION.get(u, timeout=60, stream=True)
                if resp.status_code != 200: continue
                with open(local, "wb") as fw:
                    for chunk in resp.iter_content(chunk_size=1024*512):
                        if chunk: fw.write(chunk)
                # Verify HDF5/NetCDF4 or NetCDF3 fallback
                try:
                    with h5py.File(local, "r") as hf:
                        t_v = hf["time"][:]
                        tu = hf["time"].attrs.get("units", b"")
                        tc = hf["time"].attrs.get("calendar", b"standard")
                        if isinstance(tu, bytes): tu = tu.decode()
                        if isinstance(tc, bytes): tc = tc.decode()
                        ys, ms = decode_time_ym(t_v, tu, tc)
                        sel = np.where((ys >= y_start) & (ys <= y_end))[0]
                        if len(sel) > 0:
                            a = hf[var][sel[0]:sel[-1]+1].astype(np.float32)
                            a[np.abs(a) > 1e10] = np.nan
                            lat = hf["lat"][:].astype(np.float64)
                            lon = hf["lon"][:].astype(np.float64)
                            arr_parts.append(a); y_parts.append(ys[sel]); m_parts.append(ms[sel])
                except OSError:
                    with netcdf_file(local, "r", mmap=False) as nf:
                        t_v = nf.variables["time"][:].copy()
                        tu = getattr(nf.variables["time"], "units", b"")
                        tc = getattr(nf.variables["time"], "calendar", b"standard")
                        if isinstance(tu, bytes): tu = tu.decode()
                        if isinstance(tc, bytes): tc = tc.decode()
                        ys, ms = decode_time_ym(t_v, tu, tc)
                        sel = np.where((ys >= y_start) & (ys <= y_end))[0]
                        if len(sel) > 0:
                            a = nf.variables[var][sel[0]:sel[-1]+1].astype(np.float32).copy()
                            a[np.abs(a) > 1e10] = np.nan
                            lat = nf.variables["lat"][:].astype(np.float64).copy()
                            lon = nf.variables["lon"][:].astype(np.float64).copy()
                            arr_parts.append(a); y_parts.append(ys[sel]); m_parts.append(ms[sel])
                ok = True
                break
            except Exception as e:
                continue
            finally:
                if os.path.exists(local):
                    os.remove(local)
        if not ok:
            return None, None, None, None, None, chosen_mem

    if not arr_parts:
        return None, None, None, None, None, chosen_mem
    return np.concatenate(arr_parts, axis=0), lat, lon, np.concatenate(y_parts), np.concatenate(m_parts), chosen_mem

def main():
    t0 = time.time()
    toa5 = ["rsdt", "rsut", "rlut", "rsutcs", "rlutcs"]
    all_rows = []
    trend_maps = {}

    def harvest_combo(model, exp_label, slices, include_ts=False, do_map=True):
        """slices: list of (exp_id, member_id_or_None, y0, y1)"""
        vars_req = toa5 + (["ts"] if include_ts else [])
        va = {}
        lat = lon = yrs = mos = None
        used_mem = None
        for v in vars_req:
            ap, yp, mp = [], [], []
            for exp_id, mem, y0, y1 in slices:
                a, lt, ln, ys, ms, cm = esgf_fetch_var_slice(model, exp_id, mem or used_mem, v, y0, y1)
                if a is None:
                    # retry without fixed member if first var failed
                    if used_mem is not None:
                        a, lt, ln, ys, ms, cm = esgf_fetch_var_slice(model, exp_id, None, v, y0, y1)
                if a is None:
                    print(f"    MISSING {model} {exp_id} {v}", flush=True)
                    return False
                if used_mem is None: used_mem = cm
                ap.append(a); yp.append(ys); mp.append(ms)
                lat, lon = lt, ln
            va[v] = np.concatenate(ap, axis=0)
            yrs = np.concatenate(yp); mos = np.concatenate(mp)
        nt = min(len(va[v]) for v in vars_req)
        yrs, mos = yrs[:nt], mos[:nt]
        rsdt, rsut, rlut, rsutcs, rlutcs = va["rsdt"][:nt], va["rsut"][:nt], va["rlut"][:nt], va["rsutcs"][:nt], va["rlutcs"][:nt]
        derived = {
            "N_all": rsdt - rsut - rlut, "S_all": rsdt - rsut, "L_all": -rlut,
            "S_clr": rsdt - rsutcs, "L_clr": -rlutcs, "N_clr": rsdt - rsutcs - rlutcs,
            "S_cre": rsutcs - rsut, "L_cre": rlutcs - rlut, "N_cre": (rsutcs - rsut) + (rlutcs - rlut),
        }
        if include_ts: derived["ts"] = va["ts"][:nt]
        for k, arr in derived.items():
            rm = region_means_fast(arr, lat, lon)
            for reg, s in rm.items():
                for i in range(nt):
                    all_rows.append((model, exp_label, used_mem, int(yrs[i]), int(mos[i]), k, reg, float(s[i])))
            if do_map and k in ["N_all", "S_all", "L_all", "S_clr", "L_clr", "S_cre", "L_cre", "ts"]:
                tr24 = compute_5deg_trend(arr, yrs, mos, lat, lon, 2001, 2024)
                if tr24 is not None: trend_maps[f"{model}__{exp_label}__2001_2024__{k}"] = tr24
                tr14 = compute_5deg_trend(arr, yrs, mos, lat, lon, 2001, 2014)
                if tr14 is not None: trend_maps[f"{model}__{exp_label}__2001_2014__{k}"] = tr14
        print(f"  OK {model:16s} {exp_label:15s} ({used_mem}, {yrs[0]}-{yrs[-1]}, {nt}m) [{time.time()-t0:.0f}s]", flush=True)
        return True

    # 1. RFMIP 6 models x 4 experiments (2000-2025)
    print("=== 1. RFMIP piClim-hist* (2000-2025) ===")
    rfmip_models = [
        ("CanESM5", None),
        ("GISS-E2-1-G", "r1i1p1f2"),
        ("HadGEM3-GC31-LL", None),
        ("IPSL-CM6A-LR", None),
        ("MIROC6", None),
        ("NorESM2-LM", None),
    ]
    for m, mem in rfmip_models:
        for exp in ["piClim-histall", "piClim-histaer", "piClim-histghg", "piClim-histnat"]:
            harvest_combo(m, exp, [(exp, mem, 2000, 2025)], include_ts=False, do_map=True)

    # 2. CFMIP amip-piForcing (all 9 models, 2000-2014)
    print("\n=== 2. CFMIP amip-piForcing (2000-2014) ===")
    apif_models = ["CanESM5", "CESM2", "CNRM-CM6-1", "GISS-E2-1-G", "HadGEM3-GC31-LL", "IPSL-CM6A-LR", "MIROC6", "MRI-ESM2-0", "TaiESM1"]
    for m in apif_models:
        harvest_combo(m, "amip-piForcing", [("amip-piForcing", None, 2000, 2014)], include_ts=True, do_map=True)

    # 3. Extra key models not in GCS paired hist+ssp245 (so RFMIP & amip-piForcing models ALL have coupled+amip!)
    print("\n=== 3. EXTRA COUPLED + AMIP MODELS (GISS-E2-1-G, NorESM2-LM, CESM2, ACCESS-ESM1-5, EC-Earth3, TaiESM1) ===")
    extra_models = [
        ("GISS-E2-1-G", "r1i1p1f2"),
        ("NorESM2-LM", "r1i1p1f1"),
        ("CESM2", "r4i1p1f1"),
        ("ACCESS-ESM1-5", "r1i1p1f1"),
        ("EC-Earth3", "r1i1p1f1"),
        ("TaiESM1", "r1i1p1f1"),
    ]
    for m, mem in extra_models:
        harvest_combo(m, "hist_ssp245", [("historical", mem, 2000, 2014), ("ssp245", mem, 2015, 2025)], include_ts=True, do_map=True)
        harvest_combo(m, "amip", [("amip", None, 2000, 2014)], include_ts=True, do_map=True)

    df_out = pd.DataFrame(all_rows, columns=["model", "exp", "member", "year", "month", "var", "region", "val"])
    df_out.to_csv(f"{OUT}/cmip6_esgf_core_regional_monthly.csv.gz", index=False, compression="gzip")
    np.savez_compressed(f"{OUT}/cmip6_esgf_core_5deg_trends.npz", **trend_maps)
    print(f"\nDONE Pillar 3! rows={len(df_out)}, maps={len(trend_maps)}, elapsed={time.time()-t0:.0f}s")

if __name__ == "__main__":
    main()

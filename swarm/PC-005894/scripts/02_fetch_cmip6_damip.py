#!/usr/bin/env python3
"""
Step 2 for PC-005894: Query ESGF ORNL Solr API, download matched CMIP6 DAMIP
(hist-nat, hist-GHG, hist-aer, historical + ssp245) + SMILEs + piControl
using fast HTTPS mirrors (ORNL Globus HTTPS g-52ba3 / CCCma / NASA / DIASJP),
apply each model's exact fx/sftlf ocean mask, extract compact monthly ENSO/background
indices + 2.5x5 deg equatorial Pacific SST strips (for exact model-native & obs-EOF
Takahashi E/C indices), and delete raw global NetCDF files immediately.

CPU & I/O hygiene: OMP_NUM_THREADS=1, max 4 concurrent HTTP download threads.
"""
import os, sys, json, time, math, warnings, traceback, argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd
import requests
import h5py
from scipy.io import netcdf_file

warnings.filterwarnings("ignore")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DATA_DIR = os.path.join(ROOT, "data")
TMP_BASE = os.environ.get("TMPDIR", os.path.join(ROOT, "..", ".tmp"))
TMP_DIR = os.path.abspath(os.path.join(TMP_BASE, "PC-005894"))
RAW_DIR = os.path.join(TMP_DIR, "raw")
STRIP_DIR = os.path.join(TMP_DIR, "eq_strips")
PARTS_DIR = os.path.join(TMP_DIR, "parts")
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(RAW_DIR, exist_ok=True)
os.makedirs(STRIP_DIR, exist_ok=True)
os.makedirs(PARTS_DIR, exist_ok=True)

HEADERS = {"User-Agent": "Mozilla/5.0 (compatible; research-pc005894/1.0)"}
ESGF_API = "https://esgf-node.ornl.gov/esgf-1-5-bridge"

# Priority host order (verified in triage: Globus ORNL 58-69 MB/s, CCCma 36 MB/s; AVOID esgf-node.ornl.gov/thredds/fileServer which stalls)
FAST_HOSTS = [
    "g-52ba3.fd635.8443.data.globus.org",
    "crd-esgf-drc.ec.gc.ca",
    "dpesgf03.nccs.nasa.gov",
    "esgf-data02.diasjp.net",
    "esgf-data03.diasjp.net",
    "esgf-data04.diasjp.net",
    "esgf3.dkrz.de",
    "esgf-data.ucar.edu",
    "aims3.llnl.gov",
    "esgf-data1.llnl.gov",
]

# Target CMIP6 models and per-experiment member caps (balanced for large-ensemble SNR + 13-model structural diversity)
MODEL_PLAN = {
    # 12 DAMIP models (matched hist-nat, hist-GHG, hist-aer, historical+ssp245, piControl)
    "CanESM5":         {"hist-nat": 35, "hist-GHG": 35, "hist-aer": 30, "historical": 40, "piControl": 1, "phys_filter": "p2f1"},
    "MIROC6":          {"hist-nat": 35, "hist-GHG": 35, "hist-aer": 10, "historical": 40, "piControl": 1, "phys_filter": "p1f1"},
    "GISS-E2-1-G":     {"hist-nat": 20, "hist-GHG": 20, "hist-aer": 20, "historical": 25, "piControl": 1, "phys_filter": "p1f2"},
    "IPSL-CM6A-LR":    {"hist-nat": 10, "hist-GHG": 10, "hist-aer": 10, "historical": 15, "piControl": 1, "phys_filter": "p1f1"},
    "CNRM-CM6-1":      {"hist-nat": 10, "hist-GHG": 10, "hist-aer": 10, "historical": 10, "piControl": 1, "phys_filter": "p1f2"},
    "HadGEM3-GC31-LL": {"hist-nat": 10, "hist-GHG": 5,  "hist-aer": 20, "historical": 5,  "piControl": 1, "phys_filter": "p1f3"},
    "MRI-ESM2-0":      {"hist-nat": 5,  "hist-GHG": 5,  "hist-aer": 5,  "historical": 10, "piControl": 1, "phys_filter": "p1f1"},
    "ACCESS-ESM1-5":   {"hist-nat": 3,  "hist-GHG": 3,  "hist-aer": 3,  "historical": 30, "piControl": 1, "phys_filter": "p1f1"},
    "BCC-CSM2-MR":     {"hist-nat": 3,  "hist-GHG": 3,  "hist-aer": 3,  "historical": 3,  "piControl": 1, "phys_filter": "p1f1"},
    "CESM2":           {"hist-nat": 3,  "hist-GHG": 3,  "hist-aer": 2,  "historical": 10, "piControl": 1, "phys_filter": "p1f1"},
    "NorESM2-LM":      {"hist-nat": 3,  "hist-GHG": 3,  "hist-aer": 3,  "historical": 3,  "piControl": 1, "phys_filter": "p1f1"},
    "FGOALS-g3":       {"hist-nat": 3,  "hist-GHG": 3,  "hist-aer": 3,  "historical": 6,  "piControl": 1, "phys_filter": "p1f1"},
    # Additional 30-member SMILE
    "MPI-ESM1-2-LR":   {"hist-nat": 0,  "hist-GHG": 0,  "hist-aer": 0,  "historical": 30, "piControl": 1, "phys_filter": "p1f1"},
}

# Standard equatorial Pacific strip for EOFs (10S-10N by 2.5 deg, 120E-280E by 5 deg -> 9 x 33)
STRIP_LAT = np.arange(-10.0, 10.1, 2.5)
STRIP_LON = np.arange(120.0, 280.1, 5.0)


def pick_best_http_url(url_list):
    """Select fastest reliable HTTPServer URL, avoiding stalling esgf-node.ornl.gov/thredds/fileServer."""
    http_urls = [u.split("|")[0] for u in url_list if "HTTPServer" in u]
    if not http_urls:
        return None
    for host in FAST_HOSTS:
        for u in http_urls:
            if host in u:
                return u
    # Rewrite ORNL thredds css03_data -> ORNL Globus HTTPS mirror if present
    for u in http_urls:
        if "esgf-node.ornl.gov/thredds/fileServer/css03_data" in u:
            return u.replace("http://esgf-node.ornl.gov/thredds/fileServer/css03_data",
                             "https://g-52ba3.fd635.8443.data.globus.org/css03_data").replace(
                             "https://esgf-node.ornl.gov/thredds/fileServer/css03_data",
                             "https://g-52ba3.fd635.8443.data.globus.org/css03_data")
    # Last resort: any non-ornl-thredds HTTPServer
    for u in http_urls:
        if "esgf-node.ornl.gov/thredds/fileServer" not in u:
            return u
    return None


def query_esgf_files(source_id, experiment_id, variable_id="ts", table_id="Amon", limit=400):
    params = {
        "type": "File",
        "limit": limit,
        "format": "application/solr+json",
        "project": "CMIP6",
        "source_id": source_id,
        "variable_id": variable_id,
        "table_id": table_id,
        "latest": "true",
    }
    if experiment_id is not None:
        params["experiment_id"] = experiment_id
    for attempt in range(3):
        try:
            r = requests.get(ESGF_API, params=params, headers=HEADERS, timeout=25)
            r.raise_for_status()
            return r.json()["response"]["docs"]
        except Exception as e:
            time.sleep(1.5 * (attempt + 1))
    return []


def parse_file_timerange(title):
    """Extract (start_ym, end_ym) ints from CMIP6 filename like ..._185001-201412.nc."""
    base = title.replace(".nc", "")
    rng = base.split("_")[-1]
    if "-" not in rng:
        return 0, 999999
    a, b = rng.split("-")[:2]
    return int(a[:6]), int(b[:6])


def group_member_files(docs, phys_filter=None, max_end_ym=202612, min_start_ym=185001, is_picontrol=False):
    """Group ESGF file docs by member_id, deduplicating versions/replicas and choosing fast URLs."""
    by_member = {}
    for d in docs:
        mids = d.get("member_id", [])
        if not mids:
            continue
        mid = mids[0] if isinstance(mids, list) else mids
        if phys_filter and phys_filter not in mid:
            continue
        title = d.get("title", "")
        url = pick_best_http_url(d.get("url", []))
        if not url:
            continue
        s_ym, e_ym = parse_file_timerange(title)
        if not is_picontrol:
            # Skip future files starting after 2026
            if s_ym > max_end_ym:
                continue
        ver = d.get("version", "0")
        if isinstance(ver, list):
            ver = ver[0]
        # Prefer fastest host rank
        host_rank = 999
        for idx, h in enumerate(FAST_HOSTS):
            if h in url:
                host_rank = idx
                break
        by_member.setdefault(mid, {})
        # Deduplicate same time chunk (title) keeping best host / latest version
        prev = by_member[mid].get(title)
        if prev is None or (host_rank < prev["host_rank"]):
            by_member[mid][title] = {
                "title": title,
                "url": url,
                "size": int(d.get("size", 0)),
                "start_ym": s_ym,
                "end_ym": e_ym,
                "host_rank": host_rank,
            }

    # Sort each member's chunks chronologically and keep only contiguous / needed chunks
    cleaned = {}
    for mid, chunk_map in by_member.items():
        chunks = sorted(chunk_map.values(), key=lambda x: (x["start_ym"], x["end_ym"]))
        # Remove exact overlapping duplicates with different start/end covering same range
        dedup = []
        last_end = -1
        for c in chunks:
            if c["end_ym"] <= last_end:
                continue
            dedup.append(c)
            last_end = c["end_ym"]
        if is_picontrol:
            # Take up to ~500 years (last 500 years of piControl to avoid spinup drift)
            tot_yr = sum((c["end_ym"] // 100 - c["start_ym"] // 100 + 1) for c in dedup)
            # Keep last chunks covering ~500 yr
            keep = []
            acc = 0
            for c in reversed(dedup):
                keep.append(c)
                acc += (c["end_ym"] // 100 - c["start_ym"] // 100 + 1)
                if acc >= 500:
                    break
            dedup = list(reversed(keep))
        if dedup:
            cleaned[mid] = dedup
    return cleaned


def sort_member_ids(mids):
    """Sort CMIP6 member_ids numerically by r-index."""
    def key(m):
        try:
            r_part = m.split("i")[0].lstrip("r")
            return (int(r_part), m)
        except Exception:
            return (99999, m)
    return sorted(mids, key=key)


def download_with_retry(url, dest, timeout=90, retries=5):
    for attempt in range(retries):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=timeout) as r:
                r.raise_for_status()
                with open(dest, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            f.write(chunk)
            if os.path.getsize(dest) > 1000:
                return True
        except Exception as e:
            if os.path.exists(dest):
                try:
                    os.remove(dest)
                except Exception:
                    pass
            time.sleep(2.0 * (attempt + 1))
    return False


def read_var_h5_or_nc3(path, varname):
    """Read (data, lat, lon, time_vals, time_units, calendar) from NetCDF4 or NetCDF3."""
    try:
        with h5py.File(path, "r") as hf:
            lat = np.array(hf["lat"][:], dtype=np.float64)
            lon = np.array(hf["lon"][:], dtype=np.float64)
            ds = hf[varname]
            data = np.array(ds[:], dtype=np.float64)
            fill = ds.attrs.get("_FillValue", ds.attrs.get("missing_value", None))
            if isinstance(fill, np.ndarray): fill = fill.flat[0]
            if fill is not None:
                data[np.isclose(data, float(fill))] = np.nan
            tvals, tunits, tcal = None, None, None
            if "time" in hf:
                tvals = np.array(hf["time"][:], dtype=np.float64)
                tunits = hf["time"].attrs.get("units", "days since 1850-01-01")
                tcal = hf["time"].attrs.get("calendar", "standard")
                if isinstance(tunits, bytes): tunits = tunits.decode()
                if isinstance(tcal, bytes): tcal = tcal.decode()
    except Exception:
        with netcdf_file(path, "r", mmap=False) as nf:
            lat = np.array(nf.variables["lat"].data, dtype=np.float64)
            lon = np.array(nf.variables["lon"].data, dtype=np.float64)
            v = nf.variables[varname]
            data = np.array(v.data, dtype=np.float64)
            fill = getattr(v, "_FillValue", getattr(v, "missing_value", None))
            if fill is not None:
                data[np.isclose(data, float(fill))] = np.nan
            tvals, tunits, tcal = None, None, None
            if "time" in nf.variables:
                tvals = np.array(nf.variables["time"].data, dtype=np.float64)
                tunits = getattr(nf.variables["time"], "units", "days since 1850-01-01")
                tcal = getattr(nf.variables["time"], "calendar", "standard")
    return data, lat, lon, tvals, tunits, tcal


def years_months_from_filename_and_len(start_ym, n_months):
    """For monthly CMIP6 files (guaranteed consecutive monthly steps), construct exact (year, month) from start_ym and length."""
    sy, sm = start_ym // 100, start_ym % 100
    m0 = sy * 12 + (sm - 1)
    idx = m0 + np.arange(n_months, dtype=int)
    return idx // 12, (idx % 12) + 1


def fetch_sftlf_mask(model, preferred_url=None):
    """Fetch fx/sftlf for model (searching historical, piControl, or any experiment) and return boolean ocean mask (True where ocean: land_frac < 5%), sorted to lat asc, lon [0,360) asc."""
    url = preferred_url
    if not url:
        for exp_q in ("historical", "piControl", None):
            docs = query_esgf_files(model, exp_q, variable_id="sftlf", table_id="fx", limit=50)
            if not docs:
                continue
            # Prefer FAST_HOSTS (especially Globus ORNL)
            best_rank = 999
            best_u = None
            for d in docs:
                u = pick_best_http_url(d.get("url", []))
                if not u:
                    continue
                rank = 998
                for idx, h in enumerate(FAST_HOSTS):
                    if h in u:
                        rank = idx
                        break
                if rank < best_rank:
                    best_rank = rank
                    best_u = u
            if best_u:
                url = best_u
                break
    if not url:
        return None, None, None, None
    dest = os.path.join(RAW_DIR, f"sftlf_{model}.nc")
    ok = download_with_retry(url, dest, timeout=30)
    if not ok:
        return None, None, None, None
    try:
        sftlf, lat, lon, _, _, _ = read_var_h5_or_nc3(dest, "sftlf")
    finally:
        if os.path.exists(dest):
            os.remove(dest)
    lon360 = np.mod(lon, 360.0)
    lon_idx = np.argsort(lon360)
    lon360 = lon360[lon_idx]
    sftlf = sftlf[:, lon_idx]
    if lat[0] > lat[-1]:
        lat = lat[::-1]
        sftlf = sftlf[::-1, :]
    mx = np.nanmax(sftlf)
    thresh = 0.05 if mx <= 1.5 else 5.0
    ocean_mask = np.isfinite(sftlf) & (sftlf < thresh)
    return ocean_mask, lat, lon360, url


def area_weighted_box(sst, ocean_mask, lat, lon, lat_min, lat_max, lon_min, lon_max):
    j = np.where((lat >= lat_min) & (lat <= lat_max))[0]
    if lon_min <= lon_max:
        i = np.where((lon >= lon_min) & (lon <= lon_max))[0]
    else:
        i = np.where((lon >= lon_min) | (lon <= lon_max))[0]
    sub = sst[:, j, :][:, :, i]
    om = ocean_mask[j, :][:, i]
    w_lat = np.cos(np.deg2rad(lat[j]))[:, None]
    w2d = w_lat * om
    # Broadcast static ocean weights (fast!)
    valid = np.isfinite(sub) & om[None, :, :]
    w = w2d[None, :, :] * valid
    num = np.sum(np.where(valid, sub, 0.0) * w, axis=(1, 2))
    den = np.sum(w, axis=(1, 2))
    return np.where(den > 0, num / den, np.nan)


def regrid_eq_strip(sst, ocean_mask, lat, lon):
    """Interpolate monthly ocean-masked SST onto standard 9x33 equatorial Pacific grid (10S-10N, 120E-280E)."""
    j = np.where((lat >= -16.0) & (lat <= 16.0))[0]
    i = np.where((lon >= 110.0) & (lon <= 290.0))[0]
    slat, slon = lat[j], lon[i]
    sub = sst[:, j, :][:, :, i]
    om = ocean_mask[j, :][:, i]
    sub = np.where(om[None, :, :], sub, np.nan)
    j0 = np.clip(np.searchsorted(slat, STRIP_LAT) - 1, 0, len(slat) - 2)
    j1 = j0 + 1
    wy = np.clip((STRIP_LAT - slat[j0]) / np.maximum(slat[j1] - slat[j0], 1e-12), 0.0, 1.0)
    i0 = np.clip(np.searchsorted(slon, STRIP_LON) - 1, 0, len(slon) - 2)
    i1 = i0 + 1
    wx = np.clip((STRIP_LON - slon[i0]) / np.maximum(slon[i1] - slon[i0], 1e-12), 0.0, 1.0)

    c00 = sub[:, j0, :][:, :, i0]
    c01 = sub[:, j0, :][:, :, i1]
    c10 = sub[:, j1, :][:, :, i0]
    c11 = sub[:, j1, :][:, :, i1]
    w00 = (1.0 - wy)[None, :, None] * (1.0 - wx)[None, None, :]
    w01 = (1.0 - wy)[None, :, None] * wx[None, None, :]
    w10 = wy[None, :, None] * (1.0 - wx)[None, None, :]
    w11 = wy[None, :, None] * wx[None, None, :]

    T = sub.shape[0]
    num = np.zeros((T, len(STRIP_LAT), len(STRIP_LON)), dtype=np.float64)
    den = np.zeros((T, len(STRIP_LAT), len(STRIP_LON)), dtype=np.float64)
    for c, w in [(c00, w00), (c01, w01), (c10, w10), (c11, w11)]:
        ok = np.isfinite(c)
        num += np.where(ok, c, 0.0) * (w * ok)
        den += w * ok
    return np.where(den > 0.25, num / den, np.nan).astype(np.float32)


BOX_SPECS = [
    ("nino12", -10, 0, 270, 280),
    ("nino3", -5, 5, 210, 270),
    ("nino4", -5, 5, 160, 210),
    ("nino34", -5, 5, 190, 240),
    ("emi_a", -10, 10, 165, 220),
    ("emi_b", -15, 5, 250, 290),
    ("emi_c", -10, 20, 125, 145),
    ("trop_sst", -20, 20, 0, 360),
    ("gmsst", -60, 60, 0, 360),
    ("wp_std", -5, 5, 120, 170),
    ("ep_std", -5, 5, 190, 280),
    ("wp_gan", -5, 5, 135, 165),
    ("cp_gan1", -5, 5, 185, 215),
    ("cp_gan2", -5, 5, 195, 215),
    ("natl_sst", 0, 60, 280, 360),
    ("ipo_r1", 25, 45, 140, 215),
    ("ipo_r2", -10, 10, 170, 270),
    ("ipo_r3", -50, -15, 150, 200),
]


def build_box_weight_matrix(ocean_mask, lat, lon):
    """Precompute normalized (nlat*nlon, 18) area-weighted ocean box projection matrix."""
    ny, nx = len(lat), len(lon)
    w_lat = np.cos(np.deg2rad(lat))[:, None] * ocean_mask.astype(np.float64)
    W = np.zeros((ny * nx, len(BOX_SPECS)), dtype=np.float64)
    for b_idx, (_, lat_min, lat_max, lon_min, lon_max) in enumerate(BOX_SPECS):
        jm = (lat >= lat_min) & (lat <= lat_max)
        if lon_min <= lon_max:
            im = (lon >= lon_min) & (lon <= lon_max)
        else:
            im = (lon >= lon_min) | (lon <= lon_max)
        w2 = np.where(jm[:, None] & im[None, :], w_lat, 0.0)
        s = float(w2.sum())
        if s > 0:
            W[:, b_idx] = (w2 / s).reshape(-1)
    return W


def extract_boxes_and_strip(ts, om, lat, lon360, model, exp, mid, years, months, W_pre=None):
    """Fast low-memory extraction of all 18 boxes + 9x33 equatorial strip on a time slice."""
    flat = ts.reshape(ts.shape[0], -1)
    om_flat = om.reshape(-1)
    if W_pre is not None and np.all(np.isfinite(flat[:, om_flat])):
        # Replace any non-ocean NaNs with 0 (their weight in W_pre is identically 0)
        if not np.all(np.isfinite(flat)):
            flat_clean = np.where(np.isfinite(flat), flat, 0.0).astype(np.float64)
        else:
            flat_clean = flat.astype(np.float64)
        res = flat_clean @ W_pre
        box_map = {name: res[:, bi] for bi, (name, *_) in enumerate(BOX_SPECS)}
    else:
        box_map = {name: area_weighted_box(ts, om, lat, lon360, a, b, c, d) for (name, a, b, c, d) in BOX_SPECS}
    tpi_ipo = box_map["ipo_r2"] - 0.5 * (box_map["ipo_r1"] + box_map["ipo_r3"])
    strip = regrid_eq_strip(ts, om, lat, lon360)
    df = pd.DataFrame({
        "model": model, "experiment": exp, "member_id": mid,
        "year": years, "month": months,
        "nino12": box_map["nino12"], "nino3": box_map["nino3"], "nino4": box_map["nino4"], "nino34": box_map["nino34"],
        "emi_a": box_map["emi_a"], "emi_b": box_map["emi_b"], "emi_c": box_map["emi_c"],
        "trop_sst": box_map["trop_sst"], "gmsst": box_map["gmsst"],
        "wp_std": box_map["wp_std"], "ep_std": box_map["ep_std"],
        "wp_gan": box_map["wp_gan"], "cp_gan1": box_map["cp_gan1"], "cp_gan2": box_map["cp_gan2"],
        "natl_sst": box_map["natl_sst"], "tpi_ipo": tpi_ipo,
    })
    return df, strip


def iter_ts_file_chunks(path, start_ym, exp, chunk_size=360):
    """Stream (ts_slice_f32_C, lat_asc, lon360_asc, years, months) in bounded memory (~30-60 MB/slice)."""
    try:
        with h5py.File(path, "r") as hf:
            lat = np.array(hf["lat"][:], dtype=np.float64)
            lon = np.array(hf["lon"][:], dtype=np.float64)
            ds = hf["ts"]
            n_tot = int(ds.shape[0])
            fill = ds.attrs.get("_FillValue", ds.attrs.get("missing_value", None))
            if isinstance(fill, np.ndarray): fill = fill.flat[0]
            lon360 = np.mod(lon, 360.0)
            lon_idx = np.argsort(lon360)
            lon360 = lon360[lon_idx]
            flip_lat = bool(lat[0] > lat[-1])
            lat_asc = lat[::-1] if flip_lat else lat
            all_y, all_m = years_months_from_filename_and_len(start_ym, n_tot)
            # Determine K->C offset from first timestep
            t0_arr = np.array(ds[0], dtype=np.float64)
            if fill is not None:
                t0_arr[np.isclose(t0_arr, float(fill))] = np.nan
            is_kelvin = bool(np.nanmean(t0_arr) > 150.0)

            for i0 in range(0, n_tot, chunk_size):
                i1 = min(i0 + chunk_size, n_tot)
                ys, ms = all_y[i0:i1], all_m[i0:i1]
                if exp != "piControl":
                    keep = (ys >= 1850) & (ys <= 2025)
                    if not np.any(keep):
                        continue
                else:
                    keep = None
                sl = np.array(ds[i0:i1], dtype=np.float32)
                if fill is not None:
                    sl[np.isclose(sl, float(fill))] = np.nan
                if is_kelvin:
                    sl -= np.float32(273.15)
                sl = sl[:, :, lon_idx]
                if flip_lat:
                    sl = sl[:, ::-1, :]
                if keep is not None:
                    sl = sl[keep]; ys = ys[keep]; ms = ms[keep]
                yield sl, lat_asc, lon360, ys, ms
        return
    except Exception:
        pass
    # Fallback to NetCDF3
    with netcdf_file(path, "r", mmap=False) as nf:
        lat = np.array(nf.variables["lat"].data, dtype=np.float64)
        lon = np.array(nf.variables["lon"].data, dtype=np.float64)
        v = nf.variables["ts"]
        n_tot = int(v.data.shape[0])
        fill = getattr(v, "_FillValue", getattr(v, "missing_value", None))
        lon360 = np.mod(lon, 360.0)
        lon_idx = np.argsort(lon360)
        lon360 = lon360[lon_idx]
        flip_lat = bool(lat[0] > lat[-1])
        lat_asc = lat[::-1] if flip_lat else lat
        all_y, all_m = years_months_from_filename_and_len(start_ym, n_tot)
        t0_arr = np.array(v.data[0], dtype=np.float64)
        if fill is not None:
            t0_arr[np.isclose(t0_arr, float(fill))] = np.nan
        is_kelvin = bool(np.nanmean(t0_arr) > 150.0)
        for i0 in range(0, n_tot, chunk_size):
            i1 = min(i0 + chunk_size, n_tot)
            ys, ms = all_y[i0:i1], all_m[i0:i1]
            if exp != "piControl":
                keep = (ys >= 1850) & (ys <= 2025)
                if not np.any(keep):
                    continue
            else:
                keep = None
            sl = np.array(v.data[i0:i1], dtype=np.float32)
            if fill is not None:
                sl[np.isclose(sl, float(fill))] = np.nan
            if is_kelvin:
                sl -= np.float32(273.15)
            sl = sl[:, :, lon_idx]
            if flip_lat:
                sl = sl[:, ::-1, :]
            if keep is not None:
                sl = sl[keep]; ys = ys[keep]; ms = ms[keep]
            yield sl, lat_asc, lon360, ys, ms


def process_one_realization(task):
    """Download chunk(s) for one (model, exp, member_id), stream-extract indices + eq_strip, checkpoint to disk, delete raw files."""
    model, exp, mid, chunks, ocean_mask, mask_lat, mask_lon, also_unmasked = task
    part_csv = os.path.join(PARTS_DIR, f"{model}__{exp}__{mid}.csv.gz")
    part_unm_csv = os.path.join(PARTS_DIR, f"UNM__{model}__{exp}__{mid}.csv.gz") if also_unmasked else None
    strip_file = os.path.join(STRIP_DIR, f"{model}__{exp}__{mid}.npz")
    strip_unm_file = os.path.join(STRIP_DIR, f"UNM__{model}__{exp}__{mid}.npz") if also_unmasked else None
    meta_file = os.path.join(PARTS_DIR, f"{model}__{exp}__{mid}.json")

    # Resume cleanly if already checkpointed on disk
    if os.path.exists(meta_file) and os.path.exists(part_csv) and os.path.exists(strip_file):
        if (not also_unmasked) or (os.path.exists(part_unm_csv) and os.path.exists(strip_unm_file)):
            return json.load(open(meta_file))

    all_dfs = []
    all_strips = []
    all_dfs_unm = []
    all_strips_unm = []
    all_years = []
    all_months = []
    used_urls = []
    W_mk = None
    W_unm = None

    for ci, ch in enumerate(chunks):
        tmp_nc = os.path.join(RAW_DIR, f"{model}_{exp}_{mid}_{ci}_{os.getpid()}.nc")
        ok = download_with_retry(ch["url"], tmp_nc, timeout=90)
        if not ok:
            return None
        used_urls.append(ch["url"])
        try:
            for ts_sl, lat, lon360, years, months in iter_ts_file_chunks(tmp_nc, ch["start_ym"], exp, chunk_size=360):
                om = ocean_mask
                if om is None or om.shape != (len(lat), len(lon360)):
                    om = np.ones((len(lat), len(lon360)), dtype=bool)
                if W_mk is None:
                    W_mk = build_box_weight_matrix(om, lat, lon360)
                df_c, strip_c = extract_boxes_and_strip(ts_sl, om, lat, lon360, model, exp, mid, years, months, W_pre=W_mk)
                all_dfs.append(df_c)
                all_strips.append(strip_c)
                all_years.append(years)
                all_months.append(months)

                if also_unmasked:
                    om_all = np.ones((len(lat), len(lon360)), dtype=bool)
                    if W_unm is None:
                        W_unm = build_box_weight_matrix(om_all, lat, lon360)
                    df_u, strip_u = extract_boxes_and_strip(ts_sl, om_all, lat, lon360, model, exp, mid, years, months, W_pre=W_unm)
                    all_dfs_unm.append(df_u)
                    all_strips_unm.append(strip_u)
        except Exception as e:
            if os.path.exists(tmp_nc):
                os.remove(tmp_nc)
            return None
        finally:
            if os.path.exists(tmp_nc):
                os.remove(tmp_nc)

    if not all_dfs:
        return None
    df = pd.concat(all_dfs, ignore_index=True)
    # Deduplicate (year, month) if historical+ssp245 overlap at boundary
    df["ym"] = df["year"] * 100 + df["month"]
    keep_idx = ~df["ym"].duplicated(keep="first")
    df = df.loc[keep_idx].drop(columns=["ym"]).reset_index(drop=True)
    strip_all = np.concatenate(all_strips, axis=0)[keep_idx.values]
    yrs_all = np.concatenate(all_years, axis=0)[keep_idx.values]
    mos_all = np.concatenate(all_months, axis=0)[keep_idx.values]

    df_unm = None
    strip_unm = None
    if also_unmasked and all_dfs_unm:
        df_unm = pd.concat(all_dfs_unm, ignore_index=True).loc[keep_idx.values].reset_index(drop=True)
        strip_unm = np.concatenate(all_strips_unm, axis=0)[keep_idx.values]

    # For piControl cap at last 500 years (6000 months) for consistent size
    if exp == "piControl" and len(df) > 6000:
        df = df.iloc[-6000:].reset_index(drop=True)
        strip_all = strip_all[-6000:]
        yrs_all = yrs_all[-6000:]
        mos_all = mos_all[-6000:]
        if df_unm is not None:
            df_unm = df_unm.iloc[-6000:].reset_index(drop=True)
            strip_unm = strip_unm[-6000:]

    # Checkpoint to disk and release memory immediately!
    df.to_csv(part_csv, index=False, compression="gzip", float_format="%.5f")
    np.savez(strip_file, sst=strip_all, year=yrs_all.astype(np.int32), month=mos_all.astype(np.int32))
    if df_unm is not None and strip_unm is not None:
        df_unm.to_csv(part_unm_csv, index=False, compression="gzip", float_format="%.5f")
        np.savez(strip_unm_file, sst=strip_unm, year=yrs_all.astype(np.int32), month=mos_all.astype(np.int32))
    rec_meta = {
        "part_csv": part_csv,
        "part_unm_csv": part_unm_csv if df_unm is not None else None,
        "model": model,
        "experiment": exp,
        "member_id": mid,
        "n_months": int(len(df)),
        "start": f"{int(df['year'].iloc[0]):04d}-{int(df['month'].iloc[0]):02d}",
        "end": f"{int(df['year'].iloc[-1]):04d}-{int(df['month'].iloc[-1]):02d}",
        "urls": used_urls,
        "strip_file": strip_file,
        "strip_unm_file": strip_unm_file if strip_unm is not None else None,
    }
    with open(meta_file, "w") as mf:
        json.dump(rec_meta, mf)
    return rec_meta


def compute_obs_eof_on_strip():
    """Compute ERSSTv5 observed EOF1/EOF2 on the exact same 9x33 strip (1950-2025, linearly detrended)."""
    obs_npz = np.load(os.path.join(DATA_DIR, "obs_trop_pac_sst.npz"))
    sst = obs_npz["ERSSTv5_sst"]  # (T, 21, 81) on lat -20..20 by 2, lon 120..280 by 2
    yr = obs_npz["ERSSTv5_year"]
    mo = obs_npz["ERSSTv5_month"]
    olat = obs_npz["lat"]
    olon = obs_npz["lon"]
    sel = (yr >= 1950) & (yr <= 2025)
    sst = sst[sel]
    yr = yr[sel]
    mo = mo[sel]
    # Interpolate to STRIP_LAT x STRIP_LON
    om = np.isfinite(np.nanmean(sst, axis=0))
    strip = regrid_eq_strip(sst, om, olat, olon)
    return fit_takahashi_eofs(strip, mo, strip_lat=STRIP_LAT, strip_lon=STRIP_LON)


def fit_takahashi_eofs(strip, months, strip_lat=STRIP_LAT, strip_lon=STRIP_LON):
    """
    Compute Takahashi et al. (2011) EOF1 and EOF2 on (T, nlat, nlon) equatorial Pacific SST.
    Removes monthly climatology and linear trend at each gridpoint, weights by sqrt(cos(lat)),
    and enforces physical sign convention:
      - EOF1 > 0 in Nino3.4 (5S-5N, 190-240E)
      - EOF2 > 0 in EP (150W-90W) minus CP (160E-150W)  [so E = (PC1 + PC2)/sqrt(2), C = (PC1 - PC2)/sqrt(2) OR wait:]
    To match Takahashi et al. (2011) exact formula E = (PC1 - PC2)/sqrt(2), C = (PC1 + PC2)/sqrt(2),
    we orient EOF2 so that EOF2(CP) - EOF2(EP) > 0 (positive in warm pool/CP, negative in cold tongue/EP)!
    """
    T, ny, nx = strip.shape
    anom = strip.astype(np.float64).copy()
    for m in range(1, 13):
        idx = (months == m)
        if np.any(idx):
            anom[idx] -= np.nanmean(anom[idx], axis=0, keepdims=True)
    # Linear detrend in time at each gridpoint
    t = np.arange(T, dtype=np.float64)
    t_c = t - t.mean()
    denom = np.sum(t_c ** 2)
    flat = anom.reshape(T, ny * nx)
    valid_cols = np.all(np.isfinite(flat), axis=0)
    X = flat[:, valid_cols]
    slopes = (t_c @ X) / denom
    X = X - np.outer(t_c, slopes)

    # Area weighting sqrt(cos(lat))
    w = np.sqrt(np.cos(np.deg2rad(strip_lat)))[:, None] * np.ones((1, nx))
    w_flat = w.reshape(-1)[valid_cols]
    Xw = X * w_flat[None, :]
    U, s, Vt = np.linalg.svd(Xw, full_matrices=False)
    # Standardize PCs to unit variance over fit period
    pc1 = U[:, 0] * np.sqrt(T - 1)
    pc2 = U[:, 1] * np.sqrt(T - 1)
    # Spatial patterns (weighted EOFs for projection: proj = (X_new * w_flat) @ v / (s / sqrt(T-1)))
    v1 = Vt[0]
    v2 = Vt[1]
    scale1 = s[0] / np.sqrt(T - 1)
    scale2 = s[1] / np.sqrt(T - 1)

    # Reconstruct unweighted patterns (degC per 1-std PC) to fix signs unambiguously
    pat1 = np.full(ny * nx, np.nan)
    pat2 = np.full(ny * nx, np.nan)
    pat1[valid_cols] = (v1 * scale1) / w_flat
    pat2[valid_cols] = (v2 * scale2) / w_flat
    pat1_2d = pat1.reshape(ny, nx)
    pat2_2d = pat2.reshape(ny, nx)

    # Sign 1: EOF1 > 0 in Nino3.4 (5S-5N, 190-240E)
    m_n34 = (np.abs(strip_lat)[:, None] <= 5.1) & ((strip_lon >= 190) & (strip_lon <= 240))[None, :]
    if np.nanmean(pat1_2d[m_n34]) < 0:
        v1 = -v1; pat1_2d = -pat1_2d

    # Sign 2: EOF2 positive in CP (160-210E) minus EP (210-270E) => C=(PC1+PC2)/sqrt(2), E=(PC1-PC2)/sqrt(2)
    m_cp = (np.abs(strip_lat)[:, None] <= 5.1) & ((strip_lon >= 160) & (strip_lon <= 210))[None, :]
    m_ep = (np.abs(strip_lat)[:, None] <= 5.1) & ((strip_lon >= 210) & (strip_lon <= 270))[None, :]
    if (np.nanmean(pat2_2d[m_cp]) - np.nanmean(pat2_2d[m_ep])) < 0:
        v2 = -v2; pat2_2d = -pat2_2d

    var_exp = (s[:2] ** 2) / np.sum(s ** 2)
    return {
        "valid_cols": valid_cols,
        "w_flat": w_flat,
        "v1": v1, "v2": v2,
        "scale1": float(scale1), "scale2": float(scale2),
        "pat1": pat1_2d, "pat2": pat2_2d,
        "var_exp": var_exp.tolist(),
    }


def project_onto_eof(strip, years, months, eof_obj, mode="linear_detrend"):
    """Project (T, ny, nx) SST strip onto EOF1/EOF2 -> (pc1, pc2, e_idx, c_idx).
    mode:
      - 'linear_detrend': remove full-series monthly climatology & linear trend at each gridpoint
      - 'relative': subtract instantaneous strip-mean SST each month, then remove monthly climatology
      - 'raw_1951_1980': remove 1951-1980 (or full if piControl) monthly climatology, NO detrending
    """
    T, ny, nx = strip.shape
    anom = strip.astype(np.float64).copy()
    if mode == "relative":
        anom -= np.nanmean(anom, axis=(1, 2), keepdims=True)
    base_mask = (years >= 1951) & (years <= 1980)
    if mode != "raw_1951_1980" or np.sum(base_mask) < 120:
        base_mask = np.ones(T, dtype=bool)
    for m in range(1, 13):
        idx = (months == m)
        bidx = idx & base_mask
        if np.any(idx) and np.any(bidx):
            anom[idx] -= np.nanmean(anom[bidx], axis=0, keepdims=True)
    flat = anom.reshape(T, ny * nx)
    vc = eof_obj["valid_cols"]
    X = flat[:, vc]
    X = np.where(np.isfinite(X), X, 0.0)
    if mode == "linear_detrend":
        t = np.arange(T, dtype=np.float64)
        t_c = t - t.mean()
        slopes = (t_c @ X) / np.sum(t_c ** 2)
        X = X - np.outer(t_c, slopes)
    Xw = X * eof_obj["w_flat"][None, :]
    pc1 = (Xw @ eof_obj["v1"]) / eof_obj["scale1"]
    pc2 = (Xw @ eof_obj["v2"]) / eof_obj["scale2"]
    e_idx = (pc1 - pc2) / np.sqrt(2.0)
    c_idx = (pc1 + pc2) / np.sqrt(2.0)
    return pc1, pc2, e_idx, c_idx


def main():
    parser = argparse.ArgumentParser(description="Fetch CMIP6 DAMIP + SMILE + piControl indices with fx/sftlf ocean masking.")
    parser.add_argument("--from-manifest", type=str, default=None, help="Replay exact realizations and URLs from an existing cmip6_manifest.json")
    parser.add_argument("--save-unmasked-3damip", action="store_true", help="Also extract unmasked indices for BCC-CSM2-MR, CNRM-CM6-1, FGOALS-g3 to separate masking vs model-removal effects")
    args = parser.parse_args()

    t_start = time.time()
    print("=== Step 2: CMIP6 DAMIP + SMILE + piControl Fetch & Extraction ===", flush=True)
    UNMASKED_COMPARE_MODELS = {"BCC-CSM2-MR", "CNRM-CM6-1", "FGOALS-g3"}

    # First compute observed ERSSTv5 EOF1/EOF2 on the 9x33 strip
    obs_eof = compute_obs_eof_on_strip()
    print(f"Observed ERSSTv5 EOF1/EOF2 variance explained: {obs_eof['var_exp'][0]*100:.1f}%, {obs_eof['var_exp'][1]*100:.1f}%", flush=True)

    all_tasks = []
    manifest = {"models": {}, "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}

    if args.from_manifest:
        print(f"Replaying exact realization manifest from: {args.from_manifest}", flush=True)
        src_man = json.load(open(args.from_manifest))
        for model, minfo in src_man["models"].items():
            print(f"\n--- Loading manifest for {model} ---", flush=True)
            ocean_mask, mlat, mlon, sftlf_url = fetch_sftlf_mask(model, preferred_url=minfo.get("sftlf_url"))
            print(f"  sftlf mask: {ocean_mask.shape if ocean_mask is not None else None} (ocean frac={ocean_mask.mean():.3f}) url={sftlf_url}" if ocean_mask is not None else "  sftlf mask: NONE", flush=True)
            manifest["models"][model] = {"sftlf_url": sftlf_url, "phys_filter": minfo.get("phys_filter"), "experiments": {}}
            also_unm = bool(args.save_unmasked_3damip and model in UNMASKED_COMPARE_MODELS)
            for exp_label, mlist in minfo["experiments"].items():
                for rec in mlist:
                    chunks = []
                    for u in rec["urls"]:
                        s_ym, e_ym = parse_file_timerange(os.path.basename(u))
                        chunks.append({"url": u, "start_ym": s_ym, "end_ym": e_ym})
                    all_tasks.append((model, exp_label, rec["member_id"], chunks, ocean_mask, mlat, mlon, also_unm))
                print(f"  {exp_label:18s}: queued {len(mlist):2d} members", flush=True)
    else:
        for model, plan in MODEL_PLAN.items():
            print(f"\n--- Discovering {model} ---", flush=True)
            ocean_mask, mlat, mlon, sftlf_url = fetch_sftlf_mask(model)
            print(f"  sftlf mask: {ocean_mask.shape if ocean_mask is not None else None} (ocean frac={ocean_mask.mean():.3f})" if ocean_mask is not None else "  sftlf mask: NONE", flush=True)
            manifest["models"][model] = {"sftlf_url": sftlf_url, "phys_filter": plan["phys_filter"], "experiments": {}}
            also_unm = bool(args.save_unmasked_3damip and model in UNMASKED_COMPARE_MODELS)

            pfilt = plan["phys_filter"]
            # Discover ssp245 files first so historical members are spliced with matching ssp245 (2015-2025) whenever available!
            ssp_docs = query_esgf_files(model, "ssp245", "ts", "Amon", limit=500)
            ssp_by_m = group_member_files(ssp_docs, phys_filter=pfilt, max_end_ym=202612)
            if not ssp_by_m:
                ssp_by_m = group_member_files(ssp_docs, phys_filter=None, max_end_ym=202612)

            for exp in ["hist-nat", "hist-GHG", "hist-aer", "historical", "piControl"]:
                cap = plan[exp]
                if cap <= 0:
                    continue
                docs = query_esgf_files(model, exp, "ts", "Amon", limit=500)
                by_m = group_member_files(docs, phys_filter=pfilt, max_end_ym=202612, is_picontrol=(exp == "piControl"))
                if not by_m:
                    by_m = group_member_files(docs, phys_filter=None, max_end_ym=202612, is_picontrol=(exp == "piControl"))

                mids = sort_member_ids(list(by_m.keys()))
                if exp == "historical":
                    with_ssp = [m for m in mids if m in ssp_by_m]
                    without_ssp = [m for m in mids if m not in ssp_by_m]
                    chosen = (with_ssp + without_ssp)[:cap]
                else:
                    chosen = mids[:cap]

                n_spliced = 0
                for mid in chosen:
                    chunks = list(by_m[mid])
                    exp_label = exp
                    if exp == "historical" and mid in ssp_by_m:
                        ssp_chunks = [c for c in ssp_by_m[mid] if c["start_ym"] <= 202512 and c["end_ym"] >= 201501]
                        if ssp_chunks:
                            chunks = chunks + ssp_chunks
                            exp_label = "historical+ssp245"
                            n_spliced += 1
                    all_tasks.append((model, exp_label, mid, chunks, ocean_mask, mlat, mlon, also_unm))
                print(f"  {exp:12s}: queued {len(chosen):2d} members" + (f" ({n_spliced} spliced with ssp245)" if exp == "historical" else ""), flush=True)

    print(f"\nTotal CMIP6 realizations queued: {len(all_tasks)}", flush=True)

    # Execute downloads with max 4 concurrent HTTP threads (respecting resource cap!)
    results = []
    done_cnt = 0
    fail_cnt = 0
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(process_one_realization, t): t for t in all_tasks}
        for fut in as_completed(futs):
            t = futs[fut]
            try:
                res = fut.result()
                if res is not None:
                    results.append(res)
                    done_cnt += 1
                else:
                    fail_cnt += 1
                    print(f"  FAILED: {t[0]} {t[1]} {t[2]}", flush=True)
            except Exception as e:
                fail_cnt += 1
                print(f"  EXCEPTION: {t[0]} {t[1]} {t[2]}: {e}", flush=True)
            if (done_cnt + fail_cnt) % 25 == 0 or (done_cnt + fail_cnt) == len(all_tasks):
                elapsed = time.time() - t_start
                print(f"  Progress: {done_cnt} ok, {fail_cnt} failed / {len(all_tasks)} total ({elapsed:.1f}s)", flush=True)

    print(f"\nFinished downloading & extracting {done_cnt} realizations ({fail_cnt} failed) in {time.time()-t_start:.1f}s", flush=True)

    # Now compute per-model native Takahashi EOF1/EOF2 (from each model's piControl or concatenated historical+ssp245 1950-2020)
    # AND project every realization onto BOTH model-native EOFs and observed ERSSTv5 EOFs!
    print("\n=== Computing Model-Native & Observed Takahashi EOF1/EOF2 Projections ===", flush=True)
    by_model_res = {}
    for r in results:
        by_model_res.setdefault(r["model"], []).append(r)

    eof_save = {"strip_lat": STRIP_LAT, "strip_lon": STRIP_LON,
                "obs_pat1": obs_eof["pat1"], "obs_pat2": obs_eof["pat2"]}
    final_dfs = []
    unm_dfs = []
    unm_eof_save = {"strip_lat": STRIP_LAT, "strip_lon": STRIP_LON}

    for model, mres in sorted(by_model_res.items()):
        # Fit model-native EOF on its piControl (if >= 200 yr) else concatenated hist-nat/historical 1950-2020
        pic_list = [r for r in mres if r["experiment"] == "piControl"]
        fit_strips, fit_months = [], []
        if pic_list and pic_list[0]["n_months"] >= 2400:
            z = np.load(pic_list[0]["strip_file"])
            fit_strips.append(z["sst"])
            fit_months.append(z["month"])
            eof_src = "piControl"
        else:
            for r in mres:
                if r["experiment"] in ("historical+ssp245", "historical", "hist-nat"):
                    z = np.load(r["strip_file"])
                    sel = (z["year"] >= 1950) & (z["year"] <= 2020)
                    if np.any(sel):
                        fit_strips.append(z["sst"][sel])
                        fit_months.append(z["month"][sel])
            eof_src = "hist_1950_2020"
        fit_s = np.concatenate(fit_strips, axis=0)
        fit_m = np.concatenate(fit_months, axis=0)
        mod_eof = fit_takahashi_eofs(fit_s, fit_m)

        # Optional unmasked EOF for the 3 comparison models
        has_unm = any(r.get("strip_unm_file") is not None for r in mres)
        mod_eof_unm = None
        if has_unm:
            fit_su, fit_mu = [], []
            if pic_list and pic_list[0].get("strip_unm_file") and pic_list[0]["n_months"] >= 2400:
                zu = np.load(pic_list[0]["strip_unm_file"])
                fit_su.append(zu["sst"]); fit_mu.append(zu["month"])
            else:
                for r in mres:
                    if r.get("strip_unm_file") and r["experiment"] in ("historical+ssp245", "historical", "hist-nat"):
                        zu = np.load(r["strip_unm_file"])
                        sel = (zu["year"] >= 1950) & (zu["year"] <= 2020)
                        if np.any(sel):
                            fit_su.append(zu["sst"][sel]); fit_mu.append(zu["month"][sel])
            mod_eof_unm = fit_takahashi_eofs(np.concatenate(fit_su, axis=0), np.concatenate(fit_mu, axis=0))
            unm_eof_save[f"{model}_pat1"] = mod_eof_unm["pat1"].astype(np.float32)
            unm_eof_save[f"{model}_pat2"] = mod_eof_unm["pat2"].astype(np.float32)

        # Pattern correlations with observed ERSSTv5 EOF1/EOF2 (key ENSO diversity realism metric!)
        valid_both = np.isfinite(mod_eof["pat1"]) & np.isfinite(obs_eof["pat1"])
        r_eof1 = float(np.corrcoef(mod_eof["pat1"][valid_both], obs_eof["pat1"][valid_both])[0, 1])
        r_eof2 = float(np.corrcoef(mod_eof["pat2"][valid_both], obs_eof["pat2"][valid_both])[0, 1])
        print(f"  {model:16s} ({eof_src:14s}, N={len(fit_m):5d} mo): var=({mod_eof['var_exp'][0]*100:.1f}%, {mod_eof['var_exp'][1]*100:.1f}%), pat_corr_obs=(EOF1:{r_eof1:.3f}, EOF2:{r_eof2:.3f})", flush=True)

        eof_save[f"{model}_pat1"] = mod_eof["pat1"].astype(np.float32)
        eof_save[f"{model}_pat2"] = mod_eof["pat2"].astype(np.float32)
        manifest["models"][model]["eof_source"] = eof_src
        manifest["models"][model]["eof_var_exp"] = mod_eof["var_exp"]
        manifest["models"][model]["eof1_pat_corr_obs"] = r_eof1
        manifest["models"][model]["eof2_pat_corr_obs"] = r_eof2

        for r in mres:
            z = np.load(r["strip_file"])
            st = z["sst"]
            yr = z["year"]
            mo = z["month"]
            pc1_m, pc2_m, e_m, c_m = project_onto_eof(st, yr, mo, mod_eof, mode="linear_detrend")
            pc1_o, pc2_o, e_o, c_o = project_onto_eof(st, yr, mo, obs_eof, mode="linear_detrend")
            _, _, e_rel, c_rel = project_onto_eof(st, yr, mo, mod_eof, mode="relative")
            _, _, e_raw, c_raw = project_onto_eof(st, yr, mo, mod_eof, mode="raw_1951_1980")

            df = pd.read_csv(r["part_csv"])
            df["pc1_mod"] = np.round(pc1_m, 4)
            df["pc2_mod"] = np.round(pc2_m, 4)
            df["e_mod"] = np.round(e_m, 4)
            df["c_mod"] = np.round(c_m, 4)
            df["e_obs_eof"] = np.round(e_o, 4)
            df["c_obs_eof"] = np.round(c_o, 4)
            df["e_rel"] = np.round(e_rel, 4)
            df["c_rel"] = np.round(c_rel, 4)
            df["e_raw"] = np.round(e_raw, 4)
            df["c_raw"] = np.round(c_raw, 4)
            final_dfs.append(df)

            if r.get("strip_unm_file") and r.get("part_unm_csv") and mod_eof_unm is not None:
                zu = np.load(r["strip_unm_file"])
                stu, yru, mou = zu["sst"], zu["year"], zu["month"]
                pc1_u, pc2_u, e_u, c_u = project_onto_eof(stu, yru, mou, mod_eof_unm, mode="linear_detrend")
                _, _, eo_u, co_u = project_onto_eof(stu, yru, mou, obs_eof, mode="linear_detrend")
                _, _, er_u, cr_u = project_onto_eof(stu, yru, mou, mod_eof_unm, mode="relative")
                _, _, ew_u, cw_u = project_onto_eof(stu, yru, mou, mod_eof_unm, mode="raw_1951_1980")
                dfu = pd.read_csv(r["part_unm_csv"])
                dfu["pc1_mod"] = np.round(pc1_u, 4); dfu["pc2_mod"] = np.round(pc2_u, 4)
                dfu["e_mod"] = np.round(e_u, 4); dfu["c_mod"] = np.round(c_u, 4)
                dfu["e_obs_eof"] = np.round(eo_u, 4); dfu["c_obs_eof"] = np.round(co_u, 4)
                dfu["e_rel"] = np.round(er_u, 4); dfu["c_rel"] = np.round(cr_u, 4)
                dfu["e_raw"] = np.round(ew_u, 4); dfu["c_raw"] = np.round(cw_u, 4)
                unm_dfs.append(dfu)
                if os.path.exists(r["strip_unm_file"]):
                    os.remove(r["strip_unm_file"])

            manifest["models"][model]["experiments"].setdefault(r["experiment"], []).append({
                "member_id": r["member_id"],
                "start": r["start"],
                "end": r["end"],
                "n_months": r["n_months"],
                "urls": r["urls"],
            })
            # Delete temporary strip file immediately
            if os.path.exists(r["strip_file"]):
                os.remove(r["strip_file"])

    full_df = pd.concat(final_dfs, ignore_index=True)
    csv_out = os.path.join(DATA_DIR, "cmip6_monthly_indices.csv.gz")
    full_df.to_csv(csv_out, index=False, compression="gzip", float_format="%.4f")
    eof_out = os.path.join(DATA_DIR, "cmip6_eofs.npz")
    np.savez_compressed(eof_out, **eof_save)
    man_out = os.path.join(DATA_DIR, "cmip6_manifest.json")
    with open(man_out, "w") as f:
        json.dump(manifest, f, indent=2)

    print(f"\nSaved {csv_out} ({os.path.getsize(csv_out)/1e6:.2f} MB, {len(full_df)} rows)", flush=True)
    print(f"Saved {eof_out} ({os.path.getsize(eof_out)/1e3:.1f} KB) and {man_out}", flush=True)

    if unm_dfs:
        unm_full = pd.concat(unm_dfs, ignore_index=True)
        unm_csv = os.path.join(DATA_DIR, "cmip6_unmasked_3damip.csv.gz")
        unm_full.to_csv(unm_csv, index=False, compression="gzip", float_format="%.4f")
        unm_eof_out = os.path.join(DATA_DIR, "cmip6_unmasked_3damip_eofs.npz")
        np.savez_compressed(unm_eof_out, **unm_eof_save)
        print(f"Saved unmasked 3-DAMIP comparison: {unm_csv} ({os.path.getsize(unm_csv)/1e6:.2f} MB, {len(unm_full)} rows)", flush=True)

    print(f"Total elapsed: {time.time()-t_start:.1f}s", flush=True)


if __name__ == "__main__":
    main()

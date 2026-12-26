#!/usr/bin/env python3
"""Stream CMIP6 Omon tos Zarr stores from AWS S3 (cmip6-pds) and extract area-weighted
annual-mean SST time series for Southern Ocean, global ocean, and tropical Pacific boxes.

Runs single-threaded with bounded RAM (<500 MB) and zero large disk cache.
Saves compact per-(model, exp, member) JSON files under --outdir for resumability.
"""
import argparse
import json
import os
import re
import sys
import time
import urllib.request
from datetime import datetime, timedelta

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

# Use local zarr/numcodecs installed in workspace ./.local
_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_WS_ROOT = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", ".."))
_PYPKG = os.path.join(_WS_ROOT, ".local", "lib", "pypkg")
if os.path.isdir(_PYPKG) and _PYPKG not in sys.path:
    sys.path.insert(0, _PYPKG)

import numcodecs
import numpy as np
import pandas as pd

# Region definitions: (lat_min, lat_max, lon_min_0_360, lon_max_0_360)
# lon_min <= lon_max (no wraparound needed in 0..360 for these boxes).
REGIONS = {
    "so_40": (-90.0, -40.0, 0.0, 360.0),
    "so_45": (-90.0, -45.0, 0.0, 360.0),
    "so_50": (-90.0, -50.0, 0.0, 360.0),
    "so_60": (-90.0, -60.0, 0.0, 360.0),
    "so_40_70": (-70.0, -40.0, 0.0, 360.0),
    "so_45_65": (-65.0, -45.0, 0.0, 360.0),
    "so_50_70": (-70.0, -50.0, 0.0, 360.0),
    "so_55_70": (-70.0, -55.0, 0.0, 360.0),
    "glob": (-90.0, 90.0, 0.0, 360.0),
    "glob_60": (-60.0, 60.0, 0.0, 360.0),
    "nh_ocn": (0.0, 90.0, 0.0, 360.0),
    "sh_ocn": (-90.0, 0.0, 0.0, 360.0),
    "nino3": (-5.0, 5.0, 210.0, 270.0),       # 150W-90W
    "nino4": (-5.0, 5.0, 160.0, 210.0),       # 160E-150W
    "nino34": (-5.0, 5.0, 190.0, 240.0),      # 170W-120W
    "epac_eq": (-5.0, 5.0, 200.0, 270.0),     # 160W-90W
    "wpac_eq": (-5.0, 5.0, 110.0, 180.0),     # 110E-180E
    "epac_150": (-5.0, 5.0, 210.0, 280.0),    # 150W-80W
    "wpac_120": (-5.0, 5.0, 120.0, 170.0),    # 120E-170E
    "sepac_kang": (-30.0, -10.0, 250.0, 290.0),  # 110W-70W (Kang 2023 Fig 1I approx)
    "sepac_25": (-25.0, -5.0, 250.0, 280.0),
}

SKIP_MODELS = {"CNRM-CM6-1-HR", "GFDL-CM4", "AWI-CM-1-1-MR"}  # 0.25 deg / unstructured


def s3_to_http(zstore: str) -> str:
    return zstore.replace("s3://cmip6-pds/", "https://cmip6-pds.s3.amazonaws.com/").rstrip("/")


def http_get(url: str, timeout: int = 45, retries: int = 3) -> bytes:
    last_err = None
    for k in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "so-pacific-analysis/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            last_err = e
            time.sleep(1.5 * (k + 1))
    raise last_err


def decode_zarr_array(url: str, name: str, meta: dict) -> np.ndarray:
    za = meta[f"{name}/.zarray"]
    shape = za["shape"]
    chunks = za["chunks"]
    dtype = np.dtype(za["dtype"])
    comp_cfg = za.get("compressor")
    comp = numcodecs.get_codec(comp_cfg) if comp_cfg else None
    filters = [numcodecs.get_codec(f) for f in (za.get("filters") or [])]

    arr = np.empty(shape, dtype=dtype)
    n_chunks = [int(np.ceil(s / c)) for s, c in zip(shape, chunks)]

    def iter_idx(dims):
        if not dims:
            yield ()
            return
        for i in range(dims[0]):
            for rest in iter_idx(dims[1:]):
                yield (i,) + rest

    for cidx in iter_idx(n_chunks):
        key = ".".join(str(i) for i in cidx)
        raw = http_get(f"{url}/{name}/{key}")
        if comp is not None:
            raw = comp.decode(raw)
        if filters:
            # decode in reverse order
            buf = raw
            for flt in reversed(filters):
                buf = flt.decode(buf)
            raw = buf
        slices = tuple(slice(i * c, min((i + 1) * c, s)) for i, c, s in zip(cidx, chunks, shape))
        cshape = tuple(c for c in chunks)
        full_chunk = np.frombuffer(raw, dtype=dtype).reshape(cshape, order=za.get("order", "C"))
        real_slices = tuple(slice(0, sl.stop - sl.start) for sl in slices)
        arr[slices] = full_chunk[real_slices]
    return arr


def decode_time_years_months(time_vals: np.ndarray, units: str, calendar: str) -> tuple[np.ndarray, np.ndarray]:
    """Decode CF time values into integer (years, months) without cftime."""
    m = re.match(r"^\s*(days|months|hours|minutes|seconds|years)\s+since\s+(\d{1,4})-(\d{1,2})-(\d{1,2})", units.lower())
    if not m:
        raise ValueError(f"Unrecognized time units: {units!r}")
    unit, y0, m0, d0 = m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4))
    cal = (calendar or "standard").lower()

    if unit == "days":
        if cal in ("noleap", "365_day"):
            days_in_month = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
            dpm_cum = np.cumsum([0] + days_in_month)
            base = y0 * 365 + dpm_cum[m0 - 1] + (d0 - 1)
            tot = base + time_vals
            yr = np.floor(tot / 365.0).astype(int)
            doy = tot - yr * 365.0
            mo = np.searchsorted(dpm_cum[1:], doy, side="right") + 1
            mo = np.clip(mo, 1, 12)
            return yr, mo
        elif cal == "360_day":
            base = y0 * 360 + (m0 - 1) * 30 + (d0 - 1)
            tot = base + time_vals
            yr = np.floor(tot / 360.0).astype(int)
            mo = np.floor((tot - yr * 360.0) / 30.0).astype(int) + 1
            mo = np.clip(mo, 1, 12)
            return yr, mo
        else:
            # standard / gregorian / proleptic_gregorian
            # Handle pre-1900 dates cleanly with datetime + offset
            # If y0 < 1, shift by 400-yr Gregorian cycle
            shift_yr = 0
            yb = y0
            while yb < 1600:
                yb += 400
                shift_yr += 400
            ref = datetime(yb, m0, d0)
            yrs = np.empty(len(time_vals), dtype=int)
            mos = np.empty(len(time_vals), dtype=int)
            for i, dv in enumerate(time_vals):
                dt = ref + timedelta(days=float(dv))
                yrs[i] = dt.year - shift_yr
                mos[i] = dt.month
            return yrs, mos
    elif unit == "months":
        tot = y0 * 12 + (m0 - 1) + np.floor(time_vals).astype(int)
        return tot // 12, (tot % 12) + 1
    elif unit == "hours":
        return decode_time_years_months(time_vals / 24.0, f"days since {y0:04d}-{m0:02d}-{d0:02d}", cal)
    elif unit == "minutes":
        return decode_time_years_months(time_vals / 1440.0, f"days since {y0:04d}-{m0:02d}-{d0:02d}", cal)
    elif unit == "seconds":
        return decode_time_years_months(time_vals / 86400.0, f"days since {y0:04d}-{m0:02d}-{d0:02d}", cal)
    raise ValueError(f"Unsupported unit: {unit}")


def find_lat_lon(url: str, meta: dict, spatial_shape: tuple[int, int]) -> tuple[np.ndarray, np.ndarray]:
    keys = {k[:-8] for k in meta if k.endswith("/.zarray")}
    lat_name = next((n for n in ("lat", "latitude", "nav_lat") if n in keys), None)
    lon_name = next((n for n in ("lon", "longitude", "nav_lon") if n in keys), None)
    if lat_name is None or lon_name is None:
        raise KeyError(f"Missing lat/lon in {sorted(keys)}")
    lat = decode_zarr_array(url, lat_name, meta).astype(np.float64)
    lon = decode_zarr_array(url, lon_name, meta).astype(np.float64)
    if lat.ndim == 1 and lon.ndim == 1:
        if (len(lat), len(lon)) == spatial_shape:
            lat2, lon2 = np.meshgrid(lat, lon, indexing="ij")
        elif (len(lon), len(lat)) == spatial_shape:
            lon2, lat2 = np.meshgrid(lon, lat, indexing="ij")
        else:
            raise ValueError(f"1D lat/lon shapes {(len(lat), len(lon))} != {spatial_shape}")
    else:
        lat2, lon2 = lat, lon
        if lat2.shape != spatial_shape:
            raise ValueError(f"2D lat shape {lat2.shape} != {spatial_shape}")
    # Wrap lon into [0, 360)
    lon2 = np.mod(lon2, 360.0)
    return lat2, lon2


def extract_store(zstore: str, area_candidates: list[str] | None = None,
                  year_min: int | None = None, year_max: int | None = None,
                  first_n_years: int | None = None) -> dict:
    url = s3_to_http(zstore)
    meta = json.loads(http_get(url + "/.zmetadata"))["metadata"]

    tz = meta["tos/.zarray"]
    ta = meta.get("tos/.zattrs", {})
    units = ta.get("units", "degC")
    dims = ta.get("_ARRAY_DIMENSIONS", [])
    if len(dims) != 3 or dims[0] != "time":
        raise ValueError(f"Unexpected tos dims: {dims}")

    fill = tz.get("fill_value", None)
    missing = ta.get("missing_value", None)
    sf = float(ta.get("scale_factor", 1.0))
    ao = float(ta.get("add_offset", 0.0))

    time_vals = decode_zarr_array(url, "time", meta).astype(np.float64)
    time_attrs = meta.get("time/.zattrs", {})
    yrs, mos = decode_time_years_months(time_vals, time_attrs["units"], time_attrs.get("calendar", "standard"))

    # Determine time range
    shape = tz["shape"]
    chunks = tz["chunks"]
    ny, nx = shape[1], shape[2]
    lat2, lon2 = find_lat_lon(url, meta, (ny, nx))

    # Area weights: try each areacello candidate matching (ny, nx), else cos(lat)
    area_source = "cos_lat"
    area_zstore = None
    w = np.clip(np.cos(np.deg2rad(lat2)), 0.0, None)
    for az in (area_candidates or []):
        try:
            aurl = s3_to_http(az)
            ameta = json.loads(http_get(aurl + "/.zmetadata"))["metadata"]
            if ameta.get("areacello/.zarray", {}).get("shape") != [ny, nx]:
                continue
            area = decode_zarr_array(aurl, "areacello", ameta).astype(np.float64)
            if area.shape == (ny, nx) and np.isfinite(area).any():
                area = np.where((np.isfinite(area)) & (area > 0) & (area < 1e15), area, 0.0)
                if area.sum() > 0:
                    w = area
                    area_source = "areacello"
                    area_zstore = az
                    break
        except Exception:
            continue

    # Also zero out invalid lat/lon cells
    w = np.where(np.isfinite(lat2) & np.isfinite(lon2) & (np.abs(lat2) <= 90.0), w, 0.0)

    # Precompute region weight masks (flattened)
    w_flat = w.ravel()
    lat_flat = lat2.ravel()
    lon_flat = lon2.ravel()
    rnames = list(REGIONS.keys())
    reg_w = {}
    for rn in rnames:
        la0, la1, lo0, lo1 = REGIONS[rn]
        if lo1 >= 360.0 and lo0 <= 0.0:
            m = (lat_flat >= la0) & (lat_flat <= la1)
        else:
            m = (lat_flat >= la0) & (lat_flat <= la1) & (lon_flat >= lo0) & (lon_flat < lo1)
        reg_w[rn] = np.where(m, w_flat, 0.0)

    # Optional subrange filter
    keep_mask = np.ones(len(yrs), dtype=bool)
    if year_min is not None:
        keep_mask &= yrs >= year_min
    if year_max is not None:
        keep_mask &= yrs <= year_max
    if first_n_years is not None:
        y_start = int(yrs[keep_mask].min()) if keep_mask.any() else int(yrs.min())
        keep_mask &= yrs < y_start + first_n_years

    # Accumulate weighted monthly sums per year (for complete 12-month years)
    # Use a dictionary yr -> (count_months, sum_dict)
    n_t = shape[0]
    ct = chunks[0]
    # Check spatial chunking (should normally be 1 chunk across y,x)
    cy, cx = chunks[1], chunks[2]
    if cy < ny or cx < nx:
        raise ValueError(f"Spatially chunked tos not supported in fast path: shape={shape} chunks={chunks}")

    comp_cfg = tz.get("compressor")
    comp = numcodecs.get_codec(comp_cfg) if comp_cfg else None
    filters = [numcodecs.get_codec(f) for f in (tz.get("filters") or [])]
    dtype = np.dtype(tz["dtype"])
    order = tz.get("order", "C")

    yr_vals = {rn: {} for rn in rnames}
    yr_djf = {rn: {} for rn in ("so_40", "so_45", "nino3", "nino4", "epac_eq", "wpac_eq", "glob")}
    yr_jja = {rn: {} for rn in ("so_40", "so_45", "nino3", "nino4", "epac_eq", "wpac_eq", "glob")}
    valid_frac_so40 = []
    valid_frac_glob = []
    n_chunks_t = int(np.ceil(n_t / ct))

    for ic in range(n_chunks_t):
        t0 = ic * ct
        t1 = min((ic + 1) * ct, n_t)
        if not keep_mask[t0:t1].any():
            continue
        raw = http_get(f"{url}/tos/{ic}.0.0")
        if comp is not None:
            raw = comp.decode(raw)
        if filters:
            for flt in reversed(filters):
                raw = flt.decode(raw)
        buf = np.frombuffer(raw, dtype=dtype).reshape((ct, ny, nx), order=order)[: t1 - t0].astype(np.float64)
        if sf != 1.0 or ao != 0.0:
            buf = buf * sf + ao

        # Valid mask
        valid = np.isfinite(buf) & (np.abs(buf) < 1e6)
        if fill is not None and np.isfinite(fill) and abs(float(fill)) < 1e6:
            valid &= buf != float(fill)
        if missing is not None and np.isfinite(missing) and abs(float(missing)) < 1e6:
            valid &= buf != float(missing)
        if "k" in units.lower() and "c" not in units.lower():
            buf = buf - 273.15
        # Physical ocean SST range
        valid &= (buf >= -5.0) & (buf <= 50.0)
        buf_zero = np.where(valid, buf, 0.0).reshape((t1 - t0, -1))
        val_f = valid.astype(np.float64).reshape((t1 - t0, -1))

        # Vectorized region means per month in this chunk!
        sub_keep = np.where(keep_mask[t0:t1])[0]
        if len(sub_keep) == 0:
            continue
        bz = buf_zero[sub_keep]
        vf = val_f[sub_keep]
        cyrs = yrs[t0:t1][sub_keep]
        cmos = mos[t0:t1][sub_keep]

        # Build matrix W (n_regions, ny*nx)
        W = np.vstack([reg_w[rn] for rn in rnames])  # (R, N)
        num = bz @ W.T        # (T_sub, R)
        den = vf @ W.T        # (T_sub, R)
        means = np.where(den > 0, num / np.where(den > 0, den, 1.0), np.nan)

        if ic == 0 or not valid_frac_glob:
            ig = rnames.index("glob")
            iso = rnames.index("so_40")
            wg_tot = reg_w["glob"].sum()
            ws_tot = reg_w["so_40"].sum()
            valid_frac_glob.append(float(np.nanmean(den[:, ig] / wg_tot)) if wg_tot > 0 else 0.0)
            valid_frac_so40.append(float(np.nanmean(den[:, iso] / ws_tot)) if ws_tot > 0 else 0.0)

        for k in range(len(sub_keep)):
            y = int(cyrs[k])
            mo = int(cmos[k])
            for ir, rn in enumerate(rnames):
                v = float(means[k, ir])
                if np.isfinite(v):
                    yr_vals[rn].setdefault(y, []).append(v)
                    if rn in yr_djf and mo in (12, 1, 2):
                        # assign Dec to next year's DJF
                        dy = y + 1 if mo == 12 else y
                        yr_djf[rn].setdefault(dy, []).append(v)
                    if rn in yr_jja and mo in (6, 7, 8):
                        yr_jja[rn].setdefault(y, []).append(v)

    # Build annual series (require >= 12 months for annual, 3 months for seasonal)
    years_all = sorted(y for y, lst in yr_vals["glob"].items() if len(lst) == 12)
    series = {}
    for rn in rnames:
        series[rn] = [float(np.mean(yr_vals[rn][y])) if len(yr_vals[rn].get(y, [])) == 12 else None for y in years_all]
    djf = {}
    jja = {}
    for rn in yr_djf:
        djf[rn] = [float(np.mean(yr_djf[rn][y])) if len(yr_djf[rn].get(y, [])) == 3 else None for y in years_all]
        jja[rn] = [float(np.mean(yr_jja[rn][y])) if len(yr_jja[rn].get(y, [])) == 3 else None for y in years_all]

    return {
        "zstore": zstore,
        "units_raw": units,
        "area_source": area_source,
        "area_zstore": area_zstore,
        "ny": int(ny),
        "nx": int(nx),
        "valid_frac_glob": float(np.mean(valid_frac_glob)) if valid_frac_glob else 0.0,
        "valid_frac_so40": float(np.mean(valid_frac_so40)) if valid_frac_so40 else 0.0,
        "years": years_all,
        "annual": series,
        "djf": djf,
        "jja": jja,
    }


def pick_member_store(df_tos: pd.DataFrame, model: str, exp: str, prefer_member: str | None = None):
    sub = df_tos[(df_tos.source_id == model) & (df_tos.experiment_id == exp)]
    if len(sub) == 0:
        return None
    if prefer_member is not None:
        m = sub[sub.member_id == prefer_member]
        if len(m):
            return m.sort_values("version", ascending=False).iloc[0]
    m1 = sub[sub.member_id == "r1i1p1f1"]
    if len(m1):
        return m1.sort_values("version", ascending=False).iloc[0]
    # prefer lowest realization number
    def sort_key(mid):
        mm = re.match(r"r(\d+)i(\d+)p(\d+)f(\d+)", str(mid))
        if mm:
            return tuple(int(x) for x in mm.groups())
        return (9999, 9999, 9999, 9999)
    sub = sub.copy()
    sub["_sk"] = sub.member_id.map(sort_key)
    return sub.sort_values(["_sk", "version"], ascending=[True, False]).iloc[0]


def pick_areacello_candidates(df_area: pd.DataFrame, model: str, grid_label: str | None = None) -> list[str]:
    sub = df_area[df_area.source_id == model]
    if len(sub) == 0:
        return []
    out = []
    # Prefer matching grid_label, then piControl/historical/ssp585
    gl_order = ([grid_label] if grid_label else []) + [g for g in ("gn", "gr", "gr1", "gr2") if g != grid_label]
    for gl in gl_order:
        s1 = sub[sub.grid_label == gl]
        for exp in ("piControl", "historical", "ssp585", "ssp245", "ssp370", "ssp126"):
            s2 = s1[s1.experiment_id == exp]
            if len(s2):
                out.append(s2.sort_values("version", ascending=False).iloc[0].zstore)
    # Deduplicate preserving order
    seen = set()
    return [z for z in out if not (z in seen or seen.add(z))]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalog", default=os.path.join(_WS_ROOT, ".tmp/so-pacific/pangeo-cmip6.csv"))
    ap.add_argument("--outdir", default=os.path.join(_WS_ROOT, ".tmp/so-pacific/cmip6_series"))
    ap.add_argument("--mode", choices=["test", "single_member", "large_ens", "extended"], default="test")
    ap.add_argument("--models", default="")
    ap.add_argument("--exps", default="historical,ssp126,ssp245,ssp370,ssp585,piControl")
    ap.add_argument("--max-members", type=int, default=15)
    ap.add_argument("--pic-years", type=int, default=500)
    ap.add_argument("--use-area", action="store_true", default=True)
    ap.add_argument("--no-area", action="store_true", default=False)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    df = pd.read_csv(args.catalog)
    df_tos = df[(df.table_id == "Omon") & (df.variable_id == "tos")]
    df_area = df[(df.table_id == "Ofx") & (df.variable_id == "areacello")]

    exps = [e.strip() for e in args.exps.split(",") if e.strip()]
    if args.models:
        models = [m.strip() for m in args.models.split(",") if m.strip()]
    elif args.mode == "test":
        models = ["CESM2", "GISS-E2-1-G"]
    elif args.mode == "single_member":
        common = sorted(set.intersection(*[set(df_tos[df_tos.experiment_id == e].source_id) for e in ["historical", "ssp126", "ssp245", "ssp370", "ssp585"]]))
        models = [m for m in common + ["HadGEM3-GC31-LL", "ACCESS-ESM1-5"] if m not in SKIP_MODELS]
    elif args.mode == "large_ens":
        models = ["CanESM5", "MIROC6", "EC-Earth3", "MPI-ESM1-2-LR", "GISS-E2-1-G", "UKESM1-0-LL", "IPSL-CM6A-LR", "CESM2"]
    elif args.mode == "extended":
        models = ["ACCESS-CM2", "ACCESS-ESM1-5", "CanESM5", "MRI-ESM2-0"]

    print(f"Mode={args.mode}, n_models={len(models)}, exps={exps}", flush=True)
    use_area = args.use_area and not args.no_area
    t_start_all = time.time()
    n_done = 0
    n_fail = 0

    for model in models:
        if args.mode == "large_ens":
            # Pick paired members that exist in BOTH historical and ssp370 (or ssp585)
            h_mems = set(df_tos[(df_tos.source_id == model) & (df_tos.experiment_id == "historical")].member_id)
            s_exps = [e for e in exps if e not in ("historical", "piControl")]
            if not s_exps:
                continue
            target_e = s_exps[0]
            s_mems = set(df_tos[(df_tos.source_id == model) & (df_tos.experiment_id == target_e)].member_id)
            # Prefer common physics f1/p1
            common_m = sorted(h_mems & s_mems, key=lambda mid: (int(re.search(r"p(\d+)", mid).group(1)), int(re.search(r"f(\d+)", mid).group(1)), int(re.search(r"r(\d+)", mid).group(1))))
            picked = common_m[: args.max_members]
            print(f"[{model}] large_ens target={target_e}, common={len(common_m)}, running={len(picked)}", flush=True)
            for mid in picked:
                for exp in ["historical"] + s_exps:
                    row = pick_member_store(df_tos, model, exp, prefer_member=mid)
                    if row is None:
                        continue
                    outp = os.path.join(args.outdir, f"{model}__{exp}__{row.member_id}.json")
                    if os.path.exists(outp):
                        continue
                    try:
                        t0 = time.time()
                        ymax = 2100 if exp != "historical" else 2014
                        ymin = 1850 if exp == "historical" else 2015
                        acands = pick_areacello_candidates(df_area, model, row.grid_label) if use_area else []
                        res = extract_store(row.zstore, area_candidates=acands, year_min=ymin, year_max=ymax)
                        res.update({"model": model, "exp": exp, "member": row.member_id, "grid_label": row.grid_label})
                        with open(outp, "w") as f:
                            json.dump(res, f)
                        n_done += 1
                        print(f"  OK {model} {exp} {row.member_id} yrs={res['years'][0]}-{res['years'][-1]} ({len(res['years'])}) area={res['area_source']} dt={time.time()-t0:.1f}s", flush=True)
                    except Exception as e:
                        n_fail += 1
                        print(f"  FAIL {model} {exp} {row.member_id}: {type(e).__name__}: {e}", flush=True)
        else:
            # Find one consistent member across historical and SSPs
            s_ref = pick_member_store(df_tos, model, "ssp585")
            pref = s_ref.member_id if s_ref is not None else None
            for exp in exps:
                row = pick_member_store(df_tos, model, exp, prefer_member=pref if exp != "piControl" else None)
                if row is None:
                    continue
                suffix = "_ext" if args.mode == "extended" else ""
                outp = os.path.join(args.outdir, f"{model}__{exp}__{row.member_id}{suffix}.json")
                if os.path.exists(outp):
                    continue
                try:
                    t0 = time.time()
                    acands = pick_areacello_candidates(df_area, model, row.grid_label) if use_area else []
                    if exp == "piControl":
                        res = extract_store(row.zstore, area_candidates=acands, first_n_years=args.pic_years)
                    elif exp == "historical":
                        res = extract_store(row.zstore, area_candidates=acands, year_min=1850, year_max=2014)
                    elif args.mode == "extended":
                        res = extract_store(row.zstore, area_candidates=acands, year_min=2015, year_max=2300)
                    else:
                        res = extract_store(row.zstore, area_candidates=acands, year_min=2015, year_max=2100)
                    res.update({"model": model, "exp": exp, "member": row.member_id, "grid_label": row.grid_label})
                    with open(outp, "w") as f:
                        json.dump(res, f)
                    n_done += 1
                    print(f"  OK {model:18s} {exp:10s} {row.member_id:10s} yrs={res['years'][0]}-{res['years'][-1]} ({len(res['years']):3d}) area={res['area_source']:10s} vfSO={res['valid_frac_so40']:.2f} dt={time.time()-t0:.1f}s", flush=True)
                except Exception as e:
                    n_fail += 1
                    print(f"  FAIL {model:18s} {exp:10s} {row.member_id:10s}: {type(e).__name__}: {e}", flush=True)

    print(f"DONE: ok={n_done}, fail={n_fail}, total_dt={time.time()-t_start_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()

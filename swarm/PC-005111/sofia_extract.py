#!/usr/bin/env python3
"""Extract area-weighted annual-mean SST (or surface air T tas) time series from:
  1. SOFIA processed/latest/monthly/ (8 standardized 1x1 deg models: antwater 0.1 Sv vs piControl)
  2. SOFIA direct scenario+meltwater runs (CanESM5-1 sofia-ssp126-ismip6-water, sofia-ssp585-ismip6-water)
     paired with ESGF CanESM5-1 CMIP6 (historical, ssp126, ssp585) no-meltwater baseline.
  3. SOFIA ACCESS-CM2 antwater vs antwater-lh (latent-heat sensitivity check) if accessible.

Reads NetCDF4/HDF5 directly via h5py (fallback scipy.io.netcdf_file for NetCDF3).
Streams/downloads one file at a time into --tmpdir, extracts compact JSON, and deletes the NetCDF file.
Respects polite rate limiting on ECCC open data (handles HTTP 429 with backoff).
"""
import argparse
import json
import os
import time
import urllib.error
import urllib.request

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import h5py
import numpy as np
from scipy.io import netcdf_file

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
    "nino3": (-5.0, 5.0, 210.0, 270.0),
    "nino4": (-5.0, 5.0, 160.0, 210.0),
    "nino34": (-5.0, 5.0, 190.0, 240.0),
    "epac_eq": (-5.0, 5.0, 200.0, 270.0),
    "wpac_eq": (-5.0, 5.0, 110.0, 180.0),
    "epac_150": (-5.0, 5.0, 210.0, 280.0),
    "wpac_120": (-5.0, 5.0, 120.0, 170.0),
    "sepac_kang": (-30.0, -10.0, 250.0, 290.0),
    "sepac_25": (-25.0, -5.0, 250.0, 280.0),
}

SOFIA_BASE = "https://eccc-opendata-01.collab.science.gc.ca/CCCMA/SOFIA/"
SOFIA_MODELS = [
    "access-esm1-5",
    "canesm5",
    "cesm2",
    "foci",
    "gfdl-cm4",
    "gfdl-esm4",
    "giss-e2-1-g",
    "hadgem3-gc31-ll",
]


def polite_head(url: str, retries: int = 5) -> int | None:
    for k in range(retries):
        try:
            req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "Mozilla/5.0 (compatible; climate-analysis/1.0)"})
            with urllib.request.urlopen(req, timeout=20) as r:
                cl = r.headers.get("Content-Length")
                return int(cl) if cl else None
        except urllib.error.HTTPError as e:
            if e.code == 429:
                wait = 4.0 * (2 ** k)
                print(f"    429 HEAD backoff {wait:.0f}s on {os.path.basename(url)}", flush=True)
                time.sleep(wait)
            else:
                return None
        except Exception:
            time.sleep(2.0 * (k + 1))
    return None


def polite_download(url: str, dest: str, max_bytes: int = 1_500_000_000, retries: int = 6) -> bool:
    for k in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (compatible; climate-analysis/1.0)"})
            with urllib.request.urlopen(req, timeout=180) as r:
                cl = r.headers.get("Content-Length")
                if cl and int(cl) > max_bytes:
                    print(f"    SKIP too large ({int(cl)/1e6:.1f} MB): {os.path.basename(url)}", flush=True)
                    return False
                total = 0
                with open(dest, "wb") as f:
                    while True:
                        chunk = r.read(1024 * 1024)
                        if not chunk:
                            break
                        f.write(chunk)
                        total += len(chunk)
                        if total > max_bytes:
                            print(f"    ABORT exceeded max_bytes: {os.path.basename(url)}", flush=True)
                            return False
            return True
        except urllib.error.HTTPError as e:
            if e.code == 429:
                wait = 6.0 * (2 ** k)
                print(f"    429 GET backoff {wait:.0f}s on {os.path.basename(url)}", flush=True)
                time.sleep(wait)
            elif e.code == 404:
                return False
            else:
                print(f"    HTTP {e.code} on {url}", flush=True)
                time.sleep(3.0 * (k + 1))
        except Exception as e:
            print(f"    ERR {type(e).__name__}: {e} (retry {k+1})", flush=True)
            time.sleep(4.0 * (k + 1))
    return False


def _extract_attr(attrs, keys, default=None):
    for k in keys:
        if k in attrs:
            v = attrs[k]
            if isinstance(v, (bytes, np.bytes_)):
                return v.decode("utf-8", "ignore")
            if isinstance(v, np.ndarray) and v.size == 1:
                return v.item()
            return v
    return default


def extract_nc_series(path: str, varname: str, surface_idx: int = 0, area_override: np.ndarray | None = None,
                      ocean_mask: np.ndarray | None = None, max_months: int | None = None) -> dict:
    """Extract annual-mean region series from NetCDF4 (HDF5) or NetCDF3 file."""
    is_hdf = False
    with open(path, "rb") as f:
        sig = f.read(8)
    is_hdf = sig[:4] == b"\x89HDF"

    if is_hdf:
        with h5py.File(path, "r") as hf:
            keys = list(hf.keys())
            if varname not in hf:
                raise KeyError(f"Variable {varname!r} not in {keys}")
            vds = hf[varname]
            shape = vds.shape
            lat_k = next((k for k in ("lat", "latitude", "nav_lat") if k in hf), None)
            lon_k = next((k for k in ("lon", "longitude", "nav_lon") if k in hf), None)
            if lat_k is None or lon_k is None:
                raise KeyError(f"Missing lat/lon in {keys}")
            lat = np.array(hf[lat_k][:], dtype=np.float64)
            lon = np.array(hf[lon_k][:], dtype=np.float64)
            units = str(_extract_attr(vds.attrs, ["units"], ""))
            fill = _extract_attr(vds.attrs, ["_FillValue"], None)
            missing = _extract_attr(vds.attrs, ["missing_value"], None)
            sf = float(_extract_attr(vds.attrs, ["scale_factor"], 1.0))
            ao = float(_extract_attr(vds.attrs, ["add_offset"], 0.0))

            t_len = shape[0] if max_months is None else min(shape[0], max_months)
            if len(shape) == 4:
                ny, nx = shape[2], shape[3]
            elif len(shape) == 3:
                ny, nx = shape[1], shape[2]
            else:
                raise ValueError(f"Unexpected shape {shape}")

            # Build lat2/lon2
            if lat.ndim == 1 and lon.ndim == 1:
                if (len(lat), len(lon)) == (ny, nx):
                    lat2, lon2 = np.meshgrid(lat, lon, indexing="ij")
                else:
                    lon2, lat2 = np.meshgrid(lon, lat, indexing="ij")
            else:
                lat2, lon2 = lat, lon
            lon2 = np.mod(lon2, 360.0)

            w = area_override.astype(np.float64) if (area_override is not None and area_override.shape == (ny, nx)) else np.clip(np.cos(np.deg2rad(lat2)), 0.0, None)
            w = np.where(np.isfinite(lat2) & np.isfinite(lon2) & (np.abs(lat2) <= 90.0), w, 0.0)
            if ocean_mask is not None and ocean_mask.shape == (ny, nx):
                w = np.where(ocean_mask, w, 0.0)

            lat_f, lon_f, w_f = lat2.ravel(), lon2.ravel(), w.ravel()
            rnames = list(REGIONS.keys())
            W = []
            for rn in rnames:
                la0, la1, lo0, lo1 = REGIONS[rn]
                if lo1 >= 360.0 and lo0 <= 0.0:
                    m = (lat_f >= la0) & (lat_f <= la1)
                else:
                    m = (lat_f >= la0) & (lat_f <= la1) & (lon_f >= lo0) & (lon_f < lo1)
                W.append(np.where(m, w_f, 0.0))
            W = np.vstack(W)  # (R, N)

            # Read time axis if present (for metadata)
            t_units = ""
            t_range = [0, t_len - 1]
            if "time" in hf:
                tv = np.array(hf["time"][:t_len], dtype=np.float64)
                t_units = str(_extract_attr(hf["time"].attrs, ["units"], ""))
                t_range = [float(tv[0]), float(tv[-1])]

            # Stream in blocks of 60 months to bound RAM
            monthly = np.full((t_len, len(rnames)), np.nan, dtype=np.float64)
            is_kelvin = ("k" in units.lower()) and ("c" not in units.lower())
            auto_kelvin = None
            blk = 60
            for t0 in range(0, t_len, blk):
                t1 = min(t0 + blk, t_len)
                if len(shape) == 4:
                    data = np.array(vds[t0:t1, surface_idx, :, :], dtype=np.float64)
                else:
                    data = np.array(vds[t0:t1, :, :], dtype=np.float64)
                if sf != 1.0 or ao != 0.0:
                    data = data * sf + ao
                valid = np.isfinite(data) & (np.abs(data) < 1e6)
                if fill is not None and np.isfinite(float(fill)) and abs(float(fill)) < 1e6:
                    valid &= data != float(fill)
                if missing is not None and np.isfinite(float(missing)) and abs(float(missing)) < 1e6:
                    valid &= data != float(missing)
                # Auto-detect Kelvin when units attr was stripped (e.g. SOFIA processed tas)
                if auto_kelvin is None:
                    if is_kelvin:
                        auto_kelvin = True
                    elif valid.any() and float(np.nanmedian(data[valid])) > 120.0:
                        auto_kelvin = True
                    else:
                        auto_kelvin = False
                if auto_kelvin:
                    data = data - 273.15
                # Valid temp range (broader for tas)
                if varname == "tas":
                    valid &= (data >= -110.0) & (data <= 70.0)
                else:
                    valid &= (data >= -5.0) & (data <= 50.0)
                dz = np.where(valid, data, 0.0).reshape((t1 - t0, -1))
                vf = valid.astype(np.float64).reshape((t1 - t0, -1))
                num = dz @ W.T
                den = vf @ W.T
                monthly[t0:t1] = np.where(den > 0, num / np.where(den > 0, den, 1.0), np.nan)

            # Annual means (groups of 12 consecutive months)
            n_yr = t_len // 12
            ann = {}
            for ir, rn in enumerate(rnames):
                vals = monthly[: n_yr * 12, ir].reshape((n_yr, 12))
                ann[rn] = [float(np.nanmean(vals[y])) if np.isfinite(vals[y]).sum() == 12 else None for y in range(n_yr)]

            return {
                "var": varname,
                "units_raw": units,
                "shape": list(shape),
                "n_months": int(t_len),
                "n_years": int(n_yr),
                "time_units": t_units,
                "time_range": t_range,
                "annual": ann,
            }
    else:
        with netcdf_file(path, "r", mmap=False) as nf:
            v = nf.variables[varname]
            data = np.array(v.data, dtype=np.float64)
            lat = np.array(nf.variables["lat"].data, dtype=np.float64)
            lon = np.array(nf.variables["lon"].data, dtype=np.float64)
            raise RuntimeError(f"NetCDF3 unexpected path for {path}, shape={data.shape}")


def load_area_and_mask(tmpdir: str):
    area_path = os.path.join(tmpdir, "sofia_area.nc")
    if not os.path.exists(area_path):
        time.sleep(2.0)
        ok = polite_download(SOFIA_BASE + "processed/latest/monthly/area.nc", area_path, max_bytes=50_000_000)
        if not ok:
            return None
    with h5py.File(area_path, "r") as hf:
        print("area.nc keys:", list(hf.keys()), flush=True)
        ak = next((k for k in hf.keys() if "area" in k.lower()), None)
        if ak is None:
            return None
        arr = np.array(hf[ak][:], dtype=np.float64)
        arr = np.where(np.isfinite(arr) & (arr > 0) & (arr < 1e15), arr, 0.0)
        return arr


def run_processed(outdir: str, tmpdir: str, vars_to_get: list[str], models: list[str]):
    area = load_area_and_mask(tmpdir)
    for var in vars_to_get:
        for m in models:
            for exp in ("piControl", "antwater"):
                outp = os.path.join(outdir, f"sofia_{var}__{m}__{exp}.json")
                if os.path.exists(outp):
                    continue
                fname = f"{var}_{m}_{exp}.nc"
                url = SOFIA_BASE + f"processed/latest/monthly/{fname}"
                time.sleep(2.5)
                sz = polite_head(url)
                if sz is None:
                    print(f"  MISSING/UNAVAILABLE {fname}", flush=True)
                    continue
                print(f"  Fetching {fname} ({sz/1e6:.1f} MB)...", flush=True)
                if sz > 2_500_000_000:
                    print(f"  SKIP {fname} > 2.5 GB", flush=True)
                    continue
                lp = os.path.join(tmpdir, fname)
                t0 = time.time()
                ok = polite_download(url, lp, max_bytes=2_600_000_000)
                if not ok:
                    if os.path.exists(lp):
                        os.remove(lp)
                    continue
                try:
                    # Use 1x1 majority-ocean mask for tas when available so regions match CMIP6 Omon tos
                    om_path = os.path.join(tmpdir, "sofia_ocean_mask_1x1.npy")
                    om = np.load(om_path) if (var == "tas" and os.path.exists(om_path)) else None
                    res = extract_nc_series(lp, var, surface_idx=0, area_override=area, ocean_mask=om, max_months=1200)
                    res.update({"model": m, "exp": exp, "source_url": url, "size_bytes": sz, "ocean_masked": om is not None})
                    with open(outp, "w") as f:
                        json.dump(res, f)
                    print(f"    OK {fname}: {res['n_years']} yr, shape={res['shape']}, dt={time.time()-t0:.1f}s", flush=True)
                except Exception as e:
                    print(f"    FAIL {fname}: {type(e).__name__}: {e}", flush=True)
                finally:
                    if os.path.exists(lp):
                        os.remove(lp)


def run_canesm51_paired(outdir: str, tmpdir: str):
    """Direct paired scenario+meltwater vs no-meltwater CMIP6 for CanESM5-1 r1i1p1f1."""
    items = [
        ("sofia-ssp126-ismip6-water",
         SOFIA_BASE + "CanESM5-1/sofia-ssp126-ismip6-water/r1i1p1f1/Omon/tos/gn/v20190429/tos_Omon_CanESM5-1_sofia-ssp126-ismip6-water_r1i1p1f1_gn_201501-210012.nc",
         True),
        ("sofia-ssp585-ismip6-water",
         SOFIA_BASE + "CanESM5-1/sofia-ssp585-ismip6-water/r1i1p1f1/Omon/tos/gn/v20190429/tos_Omon_CanESM5-1_sofia-ssp585-ismip6-water_r1i1p1f1_gn_201501-210012.nc",
         True),
        ("cmip6-ssp126",
         "http://esgf-data04.diasjp.net/thredds/fileServer/esg_dataroot/CMIP6/ScenarioMIP/CCCma/CanESM5-1/ssp126/r1i1p1f1/Omon/tos/gn/v20190429/tos_Omon_CanESM5-1_ssp126_r1i1p1f1_gn_201501-210012.nc",
         False),
        ("cmip6-ssp585",
         "https://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/ScenarioMIP/CCCma/CanESM5-1/ssp585/r1i1p1f1/Omon/tos/gn/v20190429/tos_Omon_CanESM5-1_ssp585_r1i1p1f1_gn_201501-210012.nc",
         False),
        ("cmip6-historical",
         "https://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/CMIP/CCCma/CanESM5-1/historical/r1i1p1f1/Omon/tos/gn/v20190429/tos_Omon_CanESM5-1_historical_r1i1p1f1_gn_185001-201412.nc",
         False),
    ]
    for label, url, is_eccc in items:
        outp = os.path.join(outdir, f"canesm51__{label}.json")
        if os.path.exists(outp):
            continue
        if is_eccc:
            time.sleep(3.0)
        print(f"  Fetching CanESM5-1 {label}...", flush=True)
        lp = os.path.join(tmpdir, f"canesm51_{label}.nc")
        t0 = time.time()
        ok = polite_download(url, lp, max_bytes=700_000_000)
        if not ok:
            if os.path.exists(lp):
                os.remove(lp)
            print(f"    FAILED {label}", flush=True)
            continue
        try:
            res = extract_nc_series(lp, "tos", surface_idx=0)
            y0 = 1850 if "historical" in label else 2015
            res["years"] = list(range(y0, y0 + res["n_years"]))
            res.update({"model": "CanESM5-1", "exp": label, "member": "r1i1p1f1", "source_url": url})
            with open(outp, "w") as f:
                json.dump(res, f)
            print(f"    OK {label}: {res['n_years']} yr ({y0}-{y0+res['n_years']-1}), dt={time.time()-t0:.1f}s", flush=True)
        except Exception as e:
            print(f"    FAIL parse {label}: {type(e).__name__}: {e}", flush=True)
        finally:
            if os.path.exists(lp):
                os.remove(lp)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["processed_tas", "processed_thetao", "canesm51", "probe"], default="probe")
    ap.add_argument("--outdir", default="./.tmp/so-pacific/sofia_series")
    ap.add_argument("--tmpdir", default="./.tmp/so-pacific/dl")
    ap.add_argument("--models", default=",".join(SOFIA_MODELS))
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    os.makedirs(args.tmpdir, exist_ok=True)
    models = [m.strip() for m in args.models.split(",") if m.strip()]

    if args.mode == "probe":
        print("=== Probing SOFIA processed/latest/monthly/ file sizes (polite 1.5s sleep) ===")
        for var in ("tas", "thetao"):
            for m in models:
                for exp in ("antwater", "piControl"):
                    fn = f"{var}_{m}_{exp}.nc"
                    time.sleep(1.5)
                    sz = polite_head(SOFIA_BASE + f"processed/latest/monthly/{fn}")
                    print(f"  {fn:44s}: {f'{sz/1e6:7.1f} MB' if sz else 'NA'}", flush=True)
    elif args.mode == "processed_tas":
        run_processed(args.outdir, args.tmpdir, ["tas"], models)
    elif args.mode == "processed_thetao":
        run_processed(args.outdir, args.tmpdir, ["thetao"], models)
    elif args.mode == "canesm51":
        run_canesm51_paired(args.outdir, args.tmpdir)


if __name__ == "__main__":
    main()

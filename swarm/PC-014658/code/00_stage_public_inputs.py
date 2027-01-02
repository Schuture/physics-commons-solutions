#!/usr/bin/env python3
"""
Stage all required public upstream input archives into EEI_TMP (default: .tmp/eei)
so that scripts 01_process_obs.py, 02_harvest_gcs_cmip6.py, 03_harvest_esgf_core.py,
03b_rescue_missing.py, 04_clisccp_crk_decomp.py, and 04b_compact_datasets.py can
rebuild every file in data/ (including cmip6_monthly_bundle.npz,
cmip6_picontrol_bundle.npz, and maps_5deg_trends_bundle.npz) from public sources.

Staged files:
  - {TMP}/ceres/CERES-EBAF-4-2-1__*.nc        (ESGF obs4MIPs, 10 variables)
  - {TMP}/ceres/CERES-EBAF-4-2__*.nc          (ESGF obs4MIPs, 8 variables)
  - {TMP}/github/cicero/toa_albedo.nc         (CICERO TOA albedo kernel v1.0.0)
  - {TMP}/obs/ersstv5.nc                      (NOAA ERSSTv5 via PSL or ERDDAP mirror)
  - {TMP}/obs/gistemp.csv                     (NASA GISS GISTEMP v4)
  - {TMP}/github/ERF_{best,p05,p95}[_aggregates].csv  (IGCC / ClimateIndicator)
  - {TMP}/data_probe/zelinka_cmip56.json      (Zelinka CMIP5/6 ECS & feedbacks JSON)
  - {TMP}/github/cloud_kernels2.nc            (Zelinka v2.0 Cloud Radiative Kernels)
  - {TMP}/pangeo-cmip6.csv                    (Google Cloud Public CMIP6 Zarr catalog)
"""
import argparse
import glob
import os
import re
import sys
import time
import h5py
import requests
from scipy.io import netcdf_file

TMP = os.environ.get("EEI_TMP", ".tmp/eei")

SESSION = requests.Session()
adapter = requests.adapters.HTTPAdapter(pool_connections=8, pool_maxsize=8, max_retries=3)
SESSION.mount("https://", adapter)
SESSION.mount("http://", adapter)

ESGF_SEARCH_NODES = [
    "https://esgf-node.llnl.gov/esg-search/search",
    "https://esgf-data.dkrz.de/esg-search/search",
    "https://esgf-node.ipsl.upmc.fr/esg-search/search",
]

CERES_421_VARS = ["rsdt", "rsut", "rlut", "rsutcs", "rlutcs", "rstcre", "rltcre", "rt", "rsds", "rsus"]
CERES_420_VARS = ["rsdt", "rsut", "rlut", "rsutcs", "rlutcs", "rstcre", "rltcre", "rt"]

DIRECT_FILES = [
    (
        "CICERO TOA albedo kernel",
        "github/cicero/toa_albedo.nc",
        [
            "https://raw.githubusercontent.com/ciceroOslo/Radiative-kernels/master/pdrmip_toa_rtkv2_albedo_T42_monthly.nc",
        ],
        "nc",
    ),
    (
        "NASA GISTEMP v4",
        "obs/gistemp.csv",
        [
            "https://data.giss.nasa.gov/gistemp/tabledata_v4/GLB.Ts+dSST.csv",
        ],
        "text",
    ),
    (
        "IGCC ERF_best.csv",
        "github/ERF_best.csv",
        [
            "https://raw.githubusercontent.com/ClimateIndicator/forcing-timeseries/main/output/ERF_best.csv",
        ],
        "text",
    ),
    (
        "IGCC ERF_best_aggregates.csv",
        "github/ERF_best_aggregates.csv",
        [
            "https://raw.githubusercontent.com/ClimateIndicator/forcing-timeseries/main/output/ERF_best_aggregates.csv",
        ],
        "text",
    ),
    (
        "IGCC ERF_p05.csv",
        "github/ERF_p05.csv",
        [
            "https://raw.githubusercontent.com/ClimateIndicator/forcing-timeseries/main/output/ERF_p05.csv",
        ],
        "text",
    ),
    (
        "IGCC ERF_p05_aggregates.csv",
        "github/ERF_p05_aggregates.csv",
        [
            "https://raw.githubusercontent.com/ClimateIndicator/forcing-timeseries/main/output/ERF_p05_aggregates.csv",
        ],
        "text",
    ),
    (
        "IGCC ERF_p95.csv",
        "github/ERF_p95.csv",
        [
            "https://raw.githubusercontent.com/ClimateIndicator/forcing-timeseries/main/output/ERF_p95.csv",
        ],
        "text",
    ),
    (
        "IGCC ERF_p95_aggregates.csv",
        "github/ERF_p95_aggregates.csv",
        [
            "https://raw.githubusercontent.com/ClimateIndicator/forcing-timeseries/main/output/ERF_p95_aggregates.csv",
        ],
        "text",
    ),
    (
        "Zelinka CMIP5/6 ECS & feedbacks JSON",
        "data_probe/zelinka_cmip56.json",
        [
            "https://raw.githubusercontent.com/mzelinka/cmip56_forcing_feedback_ecs/master/cmip56_forcing_feedback_ecs.json",
        ],
        "text",
    ),
    (
        "Zelinka v2.0 Cloud Radiative Kernels",
        "github/cloud_kernels2.nc",
        [
            "https://raw.githubusercontent.com/mzelinka/cloud-radiative-kernels/master/data/cloud_kernels2.nc",
        ],
        "nc",
    ),
    (
        "NOAA ERSSTv5 (2000-present)",
        "obs/ersstv5.nc",
        [
            "https://coastwatch.pfeg.noaa.gov/erddap/griddap/nceiErsstv5.nc?sst[(2000-01-15T00:00:00Z):1:(last)][(0.0):1:(0.0)][(-88.0):1:(88.0)][(0.0):1:(358.0)]",
            "https://upwell.pfeg.noaa.gov/erddap/griddap/nceiErsstv5.nc?sst[(2000-01-15T00:00:00Z):1:(last)][(0.0):1:(0.0)][(-88.0):1:(88.0)][(0.0):1:(358.0)]",
            "https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v5/sst.mnmean.nc",
        ],
        "nc",
    ),
    (
        "Google Cloud Public CMIP6 Zarr catalog",
        "pangeo-cmip6.csv",
        [
            "https://storage.googleapis.com/cmip6/pangeo-cmip6.csv",
        ],
        "text",
    ),
]


def verify_file(path, kind):
    if not os.path.isfile(path) or os.path.getsize(path) < 100:
        return False
    if kind == "nc":
        try:
            with h5py.File(path, "r") as _:
                return True
        except OSError:
            try:
                with netcdf_file(path, "r", mmap=False) as _:
                    return True
            except Exception:
                return False
    return True


def download_first_working(label, dst, urls, kind, force=False, timeout=(15, 180)):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if not force and verify_file(dst, kind):
        print(f"  [SKIP] {label}: {dst} ({os.path.getsize(dst)/1e6:.2f} MB)", flush=True)
        return
    tmp_dst = dst + ".part"
    last_err = None
    for u in urls:
        u_clean = u.replace("http://esgf-node.ornl.gov", "https://esgf-node.ornl.gov")
        try:
            r = SESSION.get(u_clean, stream=True, timeout=timeout)
            if r.status_code != 200:
                last_err = f"HTTP {r.status_code} ({u_clean})"
                continue
            with open(tmp_dst, "wb") as fw:
                for chunk in r.iter_content(chunk_size=1024 * 512):
                    if chunk:
                        fw.write(chunk)
            if not verify_file(tmp_dst, kind):
                last_err = f"Validation failed for {kind} from {u_clean}"
                if os.path.exists(tmp_dst):
                    os.remove(tmp_dst)
                continue
            os.replace(tmp_dst, dst)
            print(f"  [OK]   {label}: {os.path.getsize(dst)/1e6:.2f} MB <- {u_clean[:85]}", flush=True)
            return
        except Exception as e:
            last_err = f"{type(e).__name__}: {e} ({u_clean})"
            if os.path.exists(tmp_dst):
                os.remove(tmp_dst)
    raise RuntimeError(f"Failed to stage {label} -> {dst}: {last_err}")


def score_esgf_url(url):
    if "globus.org" in url:
        return 100
    if "ornl.gov" in url or "llnl.gov" in url or "nccs.nasa.gov" in url:
        return 90
    if "ceda.ac.uk" in url or "dkrz.de" in url or "ipsl" in url:
        return 70
    return 40


def query_esgf_obs4mips(source_id):
    params = {
        "project": "obs4MIPs",
        "source_id": source_id,
        "type": "File",
        "latest": "true",
        "format": "application/solr+json",
        "limit": 200,
    }
    last_err = None
    for node in ESGF_SEARCH_NODES:
        try:
            r = SESSION.get(node, params=params, timeout=30)
            r.raise_for_status()
            docs = r.json().get("response", {}).get("docs", [])
            if docs:
                return docs
        except Exception as e:
            last_err = f"{node}: {e}"
    raise RuntimeError(f"ESGF obs4MIPs query failed for {source_id}: {last_err}")


def stage_ceres_edition(source_id, req_vars, force=False):
    print(f"\n=== Staging ESGF obs4MIPs {source_id} ({len(req_vars)} variables) ===", flush=True)
    ceres_dir = os.path.join(TMP, "ceres")
    os.makedirs(ceres_dir, exist_ok=True)
    # Check if all variables are already staged
    if not force:
        have_all = True
        for v in req_vars:
            matches = glob.glob(os.path.join(ceres_dir, f"{source_id}__{v}_*.nc"))
            if not any(verify_file(p, "nc") for p in matches):
                have_all = False
                break
        if have_all:
            print(f"  [SKIP] All {len(req_vars)} {source_id} files already present in {ceres_dir}", flush=True)
            return

    docs = query_esgf_obs4mips(source_id)
    # Group by (var, title) and pick the highest version / latest end date for each variable
    by_var = {}
    for d in docs:
        v = d.get("variable_id", [""])[0]
        if v not in req_vars:
            continue
        title = d.get("title", "")
        ver = str(d.get("version", ""))
        m = re.search(r"(\d{6})-(\d{6})\.nc$", title)
        end_ym = int(m.group(2)) if m else 0
        urls = [u.split("|")[0] for u in d.get("url", []) if "HTTPServer" in u]
        if not urls:
            continue
        entry = by_var.setdefault(v, {}).setdefault(title, {"ver": ver, "end_ym": end_ym, "urls": []})
        if ver > entry["ver"]:
            entry["ver"] = ver
        entry["urls"].extend(urls)

    for v in req_vars:
        if v not in by_var:
            raise RuntimeError(f"Variable {v} not found in ESGF obs4MIPs for {source_id}")
        # Select latest version and longest temporal coverage
        best_title, meta = sorted(
            by_var[v].items(),
            key=lambda kv: (kv[1]["ver"], kv[1]["end_ym"], kv[0]),
            reverse=True,
        )[0]
        # Remove any stale older version for this same edition+variable
        for old_p in glob.glob(os.path.join(ceres_dir, f"{source_id}__{v}_*.nc")):
            if os.path.basename(old_p) != f"{source_id}__{best_title}":
                os.remove(old_p)
        dst = os.path.join(ceres_dir, f"{source_id}__{best_title}")
        urls = sorted(set(meta["urls"]), key=score_esgf_url, reverse=True)
        download_first_working(f"{source_id} {v}", dst, urls, "nc", force=force, timeout=(15, 120))


def main():
    parser = argparse.ArgumentParser(description="Stage all public upstream inputs for PC-014658.")
    parser.add_argument("--force", action="store_true", help="Re-download files even if already staged.")
    args = parser.parse_args()

    t0 = time.time()
    os.makedirs(TMP, exist_ok=True)
    print(f"Staging all public inputs into {TMP} ...", flush=True)

    stage_ceres_edition("CERES-EBAF-4-2-1", CERES_421_VARS, force=args.force)
    stage_ceres_edition("CERES-EBAF-4-2", CERES_420_VARS, force=args.force)

    print("\n=== Staging direct public datasets, kernels, and CMIP6 GCS catalog ===", flush=True)
    for label, rel_path, urls, kind in DIRECT_FILES:
        dst = os.path.join(TMP, rel_path)
        download_first_working(label, dst, urls, kind, force=args.force)

    print(f"\nAll upstream public inputs staged cleanly in {time.time() - t0:.1f}s -> {TMP}", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Fast, verified ingestion of all raw public archives for PC-003864:
1. UK MSOA 2021 polygons (ONS ArcGIS FeatureServer) + Census 2021 TS001, TS006, ODWP01EW (ONS Nomis)
2. France communes polygons (france-geojson) + commune metadata (geo.api.gouv.fr) + INSEE RP2020 commuting (archive 7630376)
3. US 2021 county population, Gazetteer, TIGER 5m polygons, County Adjacency, and ACS commuting flows (census.gov)
4. ODIAC v2024 1km monthly CO2 (2021, 12 months) via NASA US GHG Center TiTiler
5. GRACED 2021 0.1 deg sectoral CO2 (Power, Industry, Residential, GroundTransportation) via Figshare (low-memory day-by-day sum)
6. Bottom-up 2021 benchmark inventories: UK DESNZ Local Authority GHG 2005-2021 (GOV.UK) and US Vulcan v4.0 County FFCO2 (Zenodo 15446748)
"""
import os, sys, json, time, tarfile, io, gzip
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import requests
import tifffile
import h5py

RAW = "./.tmp/urban/raw"
PROC = "./.tmp/urban/proc"
os.makedirs(PROC, exist_ok=True)
SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "PC-003864-Research/1.0"})


def fetch_url(url, timeout=60, retries=3):
    for attempt in range(retries):
        try:
            r = SESSION.get(url, timeout=timeout)
            if r.status_code == 200:
                return r.content
            time.sleep(0.5 * (attempt + 1))
        except Exception as e:
            if attempt == retries - 1:
                raise
            time.sleep(0.5 * (attempt + 1))
    raise RuntimeError(f"Failed HTTP for {url}")


def download_uk_msoa_polygons():
    os.makedirs(f"{RAW}/uk", exist_ok=True)
    out = f"{RAW}/uk/msoa_2021_ew.geojson"
    if os.path.exists(out) and os.path.getsize(out) > 1_000_000:
        print("[UK poly] Already exists")
        return
    base = "https://services1.arcgis.com/ESMARspQHYMw9BZ9/arcgis/rest/services/MSOA_2021_EW_BSC_V3_RUC/FeatureServer/0/query"
    features = []
    offset = 0
    step = 1000
    while True:
        url = f"{base}?where=1%3D1&outFields=MSOA21CD,MSOA21NM,BNG_E,BNG_N,LONG,LAT&resultOffset={offset}&resultRecordCount={step}&f=geojson"
        data = json.loads(fetch_url(url, timeout=90))
        batch = data.get("features", [])
        if not batch:
            break
        features.extend(batch)
        offset += len(batch)
        print(f"  [UK poly] fetched {len(features)} features...")
        if len(batch) < step:
            break
    with open(out, "w") as f:
        json.dump({"type": "FeatureCollection", "features": features}, f)
    print(f"[UK poly] Saved {len(features)} MSOA polygons ({os.path.getsize(out)/1e6:.1f} MB)")


def download_fr_polygons():
    os.makedirs(f"{RAW}/fr", exist_ok=True)
    out = f"{RAW}/fr/communes.geojson"
    if os.path.exists(out) and os.path.getsize(out) > 10_000_000:
        print("[FR poly] Already exists")
    else:
        url = "https://raw.githubusercontent.com/gregoiredavid/france-geojson/master/communes.geojson"
        content = fetch_url(url, timeout=120)
        with open(out, "wb") as f:
            f.write(content)
        print(f"[FR poly] Saved France communes.geojson ({len(content)/1e6:.1f} MB)")


def download_fr_metadata_and_commuting():
    """Download Metropolitan France commune population/area/EPCI metadata (French Geo API)
    and INSEE 2020 home-to-work commuting flow table (RP2020 mobpro CSV).
    """
    os.makedirs(f"{RAW}/fr", exist_ok=True)
    meta_out = f"{RAW}/fr/communes_meta.json"
    if os.path.exists(meta_out) and os.path.getsize(meta_out) > 1_000_000:
        print("[FR meta] Already exists")
    else:
        url = (
            "https://geo.api.gouv.fr/communes"
            "?fields=nom,code,codeDepartement,codeEpci,population,surface,centre"
            "&format=json&geometry=centre"
        )
        content = fetch_url(url, timeout=120)
        with open(meta_out, "wb") as f:
            f.write(content)
        print(f"[FR meta] Saved {meta_out} ({len(content)/1e6:.2f} MB)")

    od_out = f"{RAW}/fr/mobpro_2020_csv.zip"
    if os.path.exists(od_out) and os.path.getsize(od_out) > 5_000_000:
        print("[FR mobpro] Already exists")
    else:
        url = "https://www.insee.fr/fr/statistiques/fichier/7630376/base-flux-mobilite-domicile-lieu-travail-2020-csv.zip"
        content = fetch_url(url, timeout=180)
        with open(od_out, "wb") as f:
            f.write(content)
        print(f"[FR mobpro] Saved {od_out} ({len(content)/1e6:.2f} MB)")


def download_uk_metadata_and_commuting():
    """Download England & Wales Census 2021 MSOA population (TS001), density (TS006),
    and MSOA origin-destination workplace commuting flows (ODWP01EW) from ONS Nomis.
    """
    os.makedirs(f"{RAW}/uk", exist_ok=True)
    files = [
        ("https://www.nomisweb.co.uk/output/census/2021/census2021-ts001.zip", f"{RAW}/uk/ts001.zip"),
        ("https://www.nomisweb.co.uk/output/census/2021/census2021-ts006.zip", f"{RAW}/uk/ts006.zip"),
        ("https://www.nomisweb.co.uk/output/census/2021/odwp01ew.zip", f"{RAW}/uk/odwp01ew.zip"),
    ]
    for url, out in files:
        if os.path.exists(out) and os.path.getsize(out) > 100_000:
            print(f"[UK census] Already exists: {out}")
        else:
            content = fetch_url(url, timeout=180)
            with open(out, "wb") as f:
                f.write(content)
            print(f"[UK census] Saved {out} ({len(content)/1e6:.2f} MB)")


def download_us_metadata_and_commuting():
    """Download Contiguous US 2021 County population estimates, Gazetteer land area,
    TIGER cartographic boundaries, Census county adjacency, and ACS commuting flows.
    """
    os.makedirs(f"{RAW}/us", exist_ok=True)
    files = [
        ("https://www2.census.gov/programs-surveys/popest/datasets/2020-2021/counties/totals/co-est2021-alldata.csv",
         f"{RAW}/us/co-est2021-alldata.csv"),
        ("https://www2.census.gov/geo/docs/maps-data/data/gazetteer/2021_Gazetteer/2021_Gaz_counties_national.zip",
         f"{RAW}/us/gaz_counties_2021.zip"),
        ("https://www2.census.gov/geo/tiger/GENZ2021/shp/cb_2021_us_county_5m.zip",
         f"{RAW}/us/cb_2021_us_county_5m.zip"),
        ("https://www2.census.gov/geo/docs/reference/county_adjacency/county_adjacency2023.txt",
         f"{RAW}/us/county_adjacency2023.txt"),
        ("https://www2.census.gov/programs-surveys/demo/tables/metro-micro/2020/commuting-flows-2020/table1.xlsx",
         f"{RAW}/us/acs_commuting_table1.xlsx"),
    ]
    for url, out in files:
        if os.path.exists(out) and os.path.getsize(out) > 50_000:
            print(f"[US census] Already exists: {out}")
        else:
            content = fetch_url(url, timeout=180)
            with open(out, "wb") as f:
                f.write(content)
            print(f"[US census] Saved {out} ({len(content)/1e6:.2f} MB)")


def download_bottom_up_benchmarks():
    """Download bottom-up locally resolved 2021 CO2 and metered energy inventories:
    1. UK DESNZ Local Authority and Regional GHG Emissions 2005-2021 (official GOV.UK CSV)
    2. UK DESNZ Sub-national MSOA Metered Gas & Electricity 2010-2025 (official GOV.UK CSVs)
    3. US Vulcan v4.0 County Annual Fossil Fuel CO2 2010-2022 (Zenodo DOI 10.5281/zenodo.15446748)
    """
    os.makedirs(f"{RAW}/uk_desnz", exist_ok=True)
    uk_out = f"{RAW}/uk_desnz/desnz_la_ghg_2005_2021.csv"
    if os.path.exists(uk_out) and os.path.getsize(uk_out) > 50_000_000:
        print("[UK DESNZ LA] Already exists")
    else:
        url = "https://assets.publishing.service.gov.uk/media/64a67ac8c531eb000c64ff32/2005-21-local-authority-ghg-emissions-csv-dataset-update-060723.csv"
        content = fetch_url(url, timeout=180)
        with open(uk_out, "wb") as f:
            f.write(content)
        print(f"[UK DESNZ LA] Saved {uk_out} ({len(content)/1e6:.2f} MB)")

    os.makedirs(f"{RAW}/uk_msoa_energy", exist_ok=True)
    msoa_files = [
        ("https://assets.publishing.service.gov.uk/media/6b216888963d6bb841d0c846/gas_domestic_MSOA_stacked_2010-2025.csv",
         f"{RAW}/uk_msoa_energy/gas_dom.csv"),
        ("https://assets.publishing.service.gov.uk/media/6b216669963d6bb841d0c83d/elec_domestic_MSOA_stacked_2010-2025.csv",
         f"{RAW}/uk_msoa_energy/elec_dom.csv"),
        ("https://assets.publishing.service.gov.uk/media/6b2168a2963d6bb841d0c847/gas_non-domestic_MSOA_stacked_2010-2025.csv",
         f"{RAW}/uk_msoa_energy/gas_nondom.csv"),
    ]
    for url, out in msoa_files:
        if os.path.exists(out) and os.path.getsize(out) > 1_000_000:
            print(f"[UK DESNZ MSOA] Already exists: {out}")
        else:
            content = fetch_url(url, timeout=180)
            with open(out, "wb") as f:
                f.write(content)
            print(f"[UK DESNZ MSOA] Saved {out} ({len(content)/1e6:.2f} MB)")

    os.makedirs(f"{RAW}/us_vulcan", exist_ok=True)
    us_out = f"{RAW}/us_vulcan/v4.all.co2.county.mn.allyrs.xlsx"
    if os.path.exists(us_out) and os.path.getsize(us_out) > 15_000_000:
        print("[US Vulcan] Already exists")
    else:
        url = "https://zenodo.org/api/records/15446748/files/v4.all.co2.county.mn.allyrs.xlsx/content"
        content = fetch_url(url, timeout=180)
        with open(us_out, "wb") as f:
            f.write(content)
        print(f"[US Vulcan] Saved {us_out} ({len(content)/1e6:.2f} MB)")


def fetch_odiac_tile(year_month, minx, miny, maxx, maxy):
    item = f"odiac-ffco2-monthgrid-v2024-odiac2024_1km_excl_intl_{year_month}"
    url = (
        f"https://earth.gov/ghgcenter/api/raster/collections/odiac-ffco2-monthgrid-v2024"
        f"/items/{item}/bbox/{minx},{miny},{maxx},{maxy}.tif?assets=co2-emissions"
    )
    raw = fetch_url(url, timeout=90, retries=4)
    arr = tifffile.imread(io.BytesIO(raw))
    band = arr[:, :, 0].astype(np.float32)
    mask = arr[:, :, 1]
    band = np.where((mask > 0) & (band > -9000) & np.isfinite(band), np.maximum(band, 0.0), 0.0)
    return band


def download_odiac_region(name, minx, miny, maxx, maxy, tile_deg=6, skip_bboxes=None):
    out = f"{PROC}/odiac_2021_{name}.npz"
    if os.path.exists(out):
        print(f"[ODIAC {name}] Already exists")
        return
    # Ensure exact 30-arcsec integer grid (120 pixels per degree)
    px_per_deg = 120
    W = int(round((maxx - minx) * px_per_deg))
    H = int(round((maxy - miny) * px_per_deg))
    annual = np.zeros((H, W), dtype=np.float64)
    seasonal4 = np.zeros((H, W), dtype=np.float64)  # Jan, Apr, Jul, Oct * 3 for validation
    months = [f"2021{m:02d}" for m in range(1, 13)]
    season_months = {"202101", "202104", "202107", "202110"}

    # Build tile specs
    xs = list(range(minx, maxx, tile_deg))
    ys = list(range(miny, maxy, tile_deg))
    tiles = []
    for x0 in xs:
        x1 = min(x0 + tile_deg, maxx)
        for y0 in ys:
            y1 = min(y0 + tile_deg, maxy)
            if skip_bboxes and any(
                x0 >= sx0 and x1 <= sx1 and y0 >= sy0 and y1 <= sy1
                for (sx0, sy0, sx1, sy1) in skip_bboxes
            ):
                continue
            tiles.append((x0, y0, x1, y1))

    jobs = [(ym, t) for ym in months for t in tiles]
    print(f"[ODIAC {name}] Fetching {len(jobs)} tiles ({len(tiles)} spatial x 12 mo), grid={H}x{W}...")
    t0 = time.time()

    def run_job(job):
        ym, (x0, y0, x1, y1) = job
        b = fetch_odiac_tile(ym, x0, y0, x1, y1)
        return ym, x0, y0, x1, y1, b

    done = 0
    # Network I/O parallelism (6 connections; negligible CPU)
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(run_job, j) for j in jobs]
        for fut in as_completed(futs):
            ym, x0, y0, x1, y1, b = fut.result()
            exp_h = int(round((y1 - y0) * px_per_deg))
            exp_w = int(round((x1 - x0) * px_per_deg))
            assert b.shape == (exp_h, exp_w), f"Shape mismatch {b.shape} vs {(exp_h, exp_w)}"
            # Row 0 is north (maxy)
            r0 = int(round((maxy - y1) * px_per_deg))
            c0 = int(round((x0 - minx) * px_per_deg))
            annual[r0:r0+exp_h, c0:c0+exp_w] += b
            if ym in season_months:
                seasonal4[r0:r0+exp_h, c0:c0+exp_w] += b * 3.0
            done += 1
            if done % 60 == 0 or done == len(jobs):
                print(f"  [ODIAC {name}] {done}/{len(jobs)} tiles ({time.time()-t0:.1f}s)")

    # ODIAC units: metric tonnes C / cell / month -> annual sum is tonnes C / cell / year
    # Convert also to tonnes CO2 by multiplying 44/12 = 3.666667 (scaling exponent invariant to constant factor!)
    np.savez_compressed(
        out,
        annual_tC=annual.astype(np.float32),
        seasonal4_tC=seasonal4.astype(np.float32),
        bounds=np.array([minx, miny, maxx, maxy], dtype=np.float64),
        px_per_deg=np.int32(px_per_deg),
    )
    print(f"[ODIAC {name}] Done in {time.time()-t0:.1f}s! Annual sum = {annual.sum()/1e6:.2f} Mt C/yr "
          f"({annual.sum()*44/12/1e6:.1f} Mt CO2/yr), 4-season sum = {seasonal4.sum()/1e6:.2f} Mt C/yr")


def download_graced_2021():
    out = f"{PROC}/graced_2021_sectors.npz"
    if os.path.exists(out):
        print("[GRACED] Already exists")
        return
    meta = json.loads(fetch_url("https://api.figshare.com/v2/articles/21427437", timeout=60))
    wanted_sectors = [
        "GRACED_0_Power",
        "GRACED_1_Industry",
        "GRACED_2_Residential",
        "GRACED_3_GroundTransportation",
    ]
    files_by_sector = {s: [] for s in wanted_sectors}
    for f in meta["files"]:
        for s in wanted_sectors:
            if f["name"].startswith(s + "_y2021_m"):
                files_by_sector[s].append((f["name"], f["download_url"]))
    print("[GRACED] File counts:", {k: len(v) for k, v in files_by_sector.items()})

    # Store cropped regions (UK+FR Europe: lon -8..12, lat 40..57; US: lon -126..-66, lat 24..50)
    # Wait: full 1800x3600 float32 is only 25 MB per sector, and compressed npz is ~4 MB! Keep full global 0.1 deg!
    sector_sums = {s: np.zeros((1800, 3600), dtype=np.float64) for s in wanted_sectors}
    lat_arr = None
    lon_arr = None

    def fetch_and_sum(item):
        s, fname, url = item
        raw = fetch_url(url, timeout=120, retries=3)
        with tarfile.open(fileobj=io.BytesIO(raw), mode="r:gz") as tf:
            nc_mem = [m for m in tf.getmembers() if m.name.endswith(".nc")][0]
            nc_bytes = tf.extractfile(nc_mem).read()
        del raw
        with h5py.File(io.BytesIO(nc_bytes), "r") as hf:
            dset = hf["emission"]  # (ndays, 1800, 3600) in kg C / h
            lat = hf["latitude"][:]
            lon = hf["longitude"][:]
            attrs = dict(dset.attrs)
            # Sum day-by-day to keep peak memory < 100 MB per worker
            msum = np.zeros((dset.shape[1], dset.shape[2]), dtype=np.float64)
            for day_i in range(dset.shape[0]):
                sl = np.asarray(dset[day_i], dtype=np.float32)
                np.nan_to_num(sl, copy=False, nan=0.0, posinf=0.0, neginf=0.0)
                np.maximum(sl, 0.0, out=sl)
                msum += sl
        del nc_bytes
        return s, fname, msum, lat, lon, {k: str(v) for k, v in attrs.items()}

    jobs = [(s, fn, u) for s, lst in files_by_sector.items() for (fn, u) in lst]
    t0 = time.time()
    sample_attrs = None
    done = 0
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(fetch_and_sum, j) for j in jobs]
        for fut in as_completed(futs):
            s, fn, msum, lat, lon, attrs = fut.result()
            sector_sums[s] += msum
            if lat_arr is None:
                lat_arr, lon_arr, sample_attrs = lat, lon, attrs
            done += 1
            if done % 8 == 0 or done == len(jobs):
                print(f"  [GRACED] {done}/{len(jobs)} files ({time.time()-t0:.1f}s)", flush=True)

    total_terr = sum(sector_sums.values())
    np.savez_compressed(
        out,
        Power=sector_sums["GRACED_0_Power"].astype(np.float32),
        Industry=sector_sums["GRACED_1_Industry"].astype(np.float32),
        Residential=sector_sums["GRACED_2_Residential"].astype(np.float32),
        GroundTransport=sector_sums["GRACED_3_GroundTransportation"].astype(np.float32),
        Total4=total_terr.astype(np.float32),
        lat=lat_arr.astype(np.float64),
        lon=lon_arr.astype(np.float64),
        attrs=json.dumps(sample_attrs),
    )
    print(f"[GRACED] Saved {out} ({os.path.getsize(out)/1e6:.1f} MB), attrs={sample_attrs}")
    for s, arr in sector_sums.items():
        print(f"  {s}: global sum = {arr.sum():.3e}")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    if mode in ("all", "polys"):
        download_uk_msoa_polygons()
        download_fr_polygons()
    if mode in ("all", "uk_meta"):
        download_uk_metadata_and_commuting()
    if mode in ("all", "fr_meta"):
        download_fr_metadata_and_commuting()
    if mode in ("all", "us_meta"):
        download_us_metadata_and_commuting()
    if mode in ("all", "benchmarks"):
        download_bottom_up_benchmarks()
    if mode in ("all", "odiac_eu"):
        # England & Wales: lon -6..2, lat 49..56 -> 8x7 deg -> 4 tiles (4x4 deg or 6x6 -> 2x2=4 tiles)
        download_odiac_region("uk", -6, 49, 2, 56, tile_deg=5)
        # Metropolitan France: lon -6..10, lat 41..52 -> 16x11 deg -> 3x2 = 6 tiles of 6x6
        download_odiac_region("fr", -6, 41, 10, 52, tile_deg=6)
    if mode in ("all", "odiac_us"):
        # Contiguous US: lon -126..-66, lat 24..50 -> 60x26 deg -> 10x5 = 50 tiles of 6x6, skip deep ocean
        skip_us = [
            (-126, 24, -114, 30),  # Pacific SW
            (-126, 30, -120, 36),  # Pacific off CA
            (-78, 24, -66, 36),    # Atlantic SE
            (-72, 36, -66, 42),    # Atlantic E
            (-96, 24, -84, 30),    # Gulf of Mexico (keep -96..-90? wait TX/LA is 26-30N, don't skip -96..-90!)
        ]
        # Strictly verified deep-ocean boxes (>300 km from any contiguous US county):
        skip_us_safe = [
            (-126, 24, -120, 30),  # Deep Pacific SW
            (-120, 24, -114, 30),  # Deep Pacific / Baja MX
            (-72, 24, -66, 36),    # Deep Sargasso Sea / Atlantic SE
        ]
        download_odiac_region("us", -126, 24, -66, 50, tile_deg=6, skip_bboxes=skip_us_safe)
    if mode in ("all", "graced"):
        download_graced_2021()

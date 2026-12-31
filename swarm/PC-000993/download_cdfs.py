#!/usr/bin/env python3
"""
Deterministic NASA SPDF / Primary Mission Archive downloader & manifest generator for PC-000993.

Downloads the exact fixed set of Parker Solar Probe (60 days across 2020-2024, r <= 55 R_sun:
all 16 conjunction/FRS days + 44 chronologically evenly-spaced days with complete SPAN-i proton,
SPAN-i alpha, FIELDS MAG 4 Sa/cyc & 1-min, and SQTN coverage) and Solar Orbiter (76 days across
2021-2024, r >= 60 R_sun: all 12 conjunction days + 64 chronologically evenly-spaced days with
complete SWA-PAS and MAG 1-min coverage), plus:
  - 6-year COHO1HR merged hourly ASCII ephemeris/plasma files (2020-2025, NASA SPDF),
  - 3 SolO 8-Hz MAG rtn-normal cadence-verification days,
  - SolO SWA-HIS L3 10-min heavy-ion composition on conjunction days,
  - PSP SWEAP SPAN-e L3 PAD CDFs on conjunction/FRS days.

Uses official primary mission archives (UC Berkeley SSL FIELDS, CfA Harvard SWEAP, ESA SOAR)
and NASA SPDF (with automatic fallback), and writes the complete exact file inventory to
data_manifest.json and data_manifest.csv in the script directory.

Usage:
    python3 download_cdfs.py [--data-dir data] [--workers 3]
"""
import argparse
import csv
import glob
import io
import json
import os
import re
import socket
import tarfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests

# Prefer IPv4 on HPC nodes where IPv6 routes can stall
_orig_getaddrinfo = socket.getaddrinfo
socket.getaddrinfo = lambda h, p, f=0, t=0, pr=0, fl=0: _orig_getaddrinfo(h, p, socket.AF_INET, t, pr, fl)

BASE_SPDF = "https://spdf.gsfc.nasa.gov/pub/data"
BASE_SSL = "https://research.ssl.berkeley.edu/data/psp/data/sci/fields"
BASE_SWEAP = "https://sweap.cfa.harvard.edu/pub/data/sci/sweap"
SOAR_TAP = "https://soar.esac.esa.int/soar-sl-tap/tap/sync"
SOAR_DATA = "https://soar.esac.esa.int/soar-sl-tap/data"

# Exact fixed list of 60 PSP days (16 conjunction/FRS days + 44 evenly spaced across 2020-2024)
PSP_DAYS = [
    "20200123", "20200126", "20200130", "20200203", "20200604", "20200607",
    "20200611", "20200924", "20200928", "20201002", "20210114", "20210118",
    "20210122", "20210806", "20210810", "20210811", "20210812", "20211116",
    "20211117", "20211119", "20211120", "20211121", "20211124", "20220225",
    "20220528", "20220529", "20220530", "20220531", "20220602", "20220606",
    "20220904", "20220907", "20220911", "20221209", "20221213", "20221216",
    "20230315", "20230317", "20230318", "20230319", "20230617", "20230621",
    "20230625", "20230924", "20230928", "20230929", "20231226", "20231230",
    "20240325", "20240328", "20240331", "20240402", "20240627", "20240701",
    "20240925", "20240928", "20241002", "20241220", "20241224", "20241228",
]

PSP_CONJ_FRS_DAYS = [
    "20210811", "20210812", "20211117", "20211119", "20211120", "20211121",
    "20220225", "20220528", "20220529", "20220530", "20220531", "20230315",
    "20230317", "20230318", "20230928", "20240331",
]

# Exact fixed list of 76 SolO days (12 conjunction days + 64 evenly spaced across 2021-2024)
SOLO_DAYS = [
    "20210409", "20210507", "20210525", "20210709", "20210727", "20210814",
    "20210815", "20210816", "20210922", "20211011", "20211102", "20211120",
    "20211121", "20211210", "20220101", "20220124", "20220216", "20220226",
    "20220227", "20220228", "20220310", "20220328", "20220417", "20220516",
    "20220602", "20220614", "20220703", "20220723", "20220812", "20220830",
    "20220917", "20221007", "20221025", "20221121", "20221213", "20230103",
    "20230126", "20230217", "20230307", "20230319", "20230406", "20230424",
    "20230602", "20230622", "20230710", "20230730", "20230823", "20230914",
    "20230930", "20231001", "20231005", "20231023", "20231113", "20231204",
    "20231223", "20240111", "20240208", "20240226", "20240317", "20240401",
    "20240402", "20240406", "20240425", "20240513", "20240531", "20240619",
    "20240708", "20240803", "20240822", "20240909", "20240928", "20241016",
    "20241103", "20241123", "20241212", "20241231",
]

SOLO_CONJ_DAYS = [
    "20210815", "20210816", "20211121", "20220226", "20220227", "20220228",
    "20220602", "20230319", "20230930", "20231001", "20240401", "20240402",
]

# Purely chronologically evenly-spaced unbiased statistical subsets (excluding targeted conjunction/FRS days)
PSP_STAT_DAYS = [d for d in PSP_DAYS if d not in set(PSP_CONJ_FRS_DAYS)]
SOLO_STAT_DAYS = [d for d in SOLO_DAYS if d not in set(SOLO_CONJ_DAYS)]

SOLO_MAG8HZ_DAYS = ["20220226", "20220228", "20240401"]
COHO_YEARS = [2020, 2021, 2022, 2023, 2024, 2025]

PSP_HTTP_PRODUCTS = [
    # (subdir, primary_tmpl, spdf_tmpl, days_list)
    ("psp_spi", f"{BASE_SWEAP}/spi/L3/spi_sf00_L3_mom/{{yr}}/{{mo}}/",
     f"{BASE_SPDF}/psp/sweap/spi/l3/spi_sf00_l3_mom/{{yr}}/", PSP_DAYS),
    ("psp_spia", f"{BASE_SWEAP}/spi/L3/spi_sf0a_L3_mom/{{yr}}/{{mo}}/",
     f"{BASE_SPDF}/psp/sweap/spi/l3/spi_sf0a_l3_mom/{{yr}}/", PSP_DAYS),
    ("psp_mag4", f"{BASE_SSL}/l2/mag_RTN_4_Sa_per_Cyc/{{yr}}/{{mo}}/",
     f"{BASE_SPDF}/psp/fields/l2/mag_rtn_4_per_cycle/{{yr}}/", PSP_DAYS),
    ("psp_mag1m", f"{BASE_SSL}/l2/mag_RTN_1min/{{yr}}/{{mo}}/",
     f"{BASE_SPDF}/psp/fields/l2/mag_rtn_1min/{{yr}}/", PSP_DAYS),
    ("psp_sqtn", f"{BASE_SSL}/l3/sqtn_rfs_V1V2/{{yr}}/{{mo}}/",
     f"{BASE_SPDF}/psp/fields/l3/sqtn_rfs_v1v2/{{yr}}/", PSP_DAYS),
    ("psp_spe_pad", f"{BASE_SWEAP}/spe/L3/spe_sf0_pad/{{yr}}/{{mo}}/",
     f"{BASE_SPDF}/psp/sweap/spe/l3/spe_sf0_pad/{{yr}}/", PSP_CONJ_FRS_DAYS),
]

SOLO_SOAR_PRODUCTS = [
    ("solo_pas", "swa-pas-grnd-mom", SOLO_DAYS),
    ("solo_mag1m", "mag-rtn-normal-1-minute", SOLO_DAYS),
    ("solo_his", "swa-his-comp-10min", SOLO_CONJ_DAYS),
    ("solo_mag_norm", "mag-rtn-normal", SOLO_MAG8HZ_DAYS),
]


def _make_session():
    s = requests.Session()
    ad = requests.adapters.HTTPAdapter(pool_connections=6, pool_maxsize=6)
    s.mount("https://", ad)
    s.mount("http://", ad)
    s.headers.update({"User-Agent": "PC-000993-Archive-Downloader/2.0"})
    return s


def _cached_cdf(cdf_root, subdir, ymd):
    hits = sorted(glob.glob(str(cdf_root / subdir / f"*_{ymd}_*.cdf")))
    valid = [h for h in hits if os.path.getsize(h) > 1000]
    return valid[-1] if valid else None


def _list_cdfs(url, sess, cache):
    if url in cache:
        return cache[url]
    for attempt in range(3):
        try:
            r = sess.get(url, timeout=(15, 25))
            if r.status_code == 404:
                cache[url] = []
                return []
            r.raise_for_status()
            files = sorted(set(re.findall(r'href="([^"]+\.cdf)"', r.text)))
            cache[url] = files
            return files
        except Exception:
            time.sleep(1.5 * (attempt + 1))
    cache[url] = []
    return []


def _query_soar_items(descriptor, days_list, sess):
    """Fetch mapping ymd -> (data_item_id, filename) from ESA SOAR TAP in a single query."""
    ymin, ymax = min(days_list)[:4], max(days_list)[:4]
    q = (f"SELECT data_item_id, filename FROM v_sc_data_item "
         f"WHERE descriptor='{descriptor}' AND begin_time>='{ymin}-01-01' AND begin_time<='{int(ymax)+1}-01-02' "
         f"ORDER BY begin_time")
    r = sess.get(SOAR_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": q}, timeout=(15, 45))
    r.raise_for_status()
    rows = r.json().get("data", [])
    by_day = {}
    want = set(days_list)
    for item_id, fname in rows:
        m = re.search(r"_(\d{8})_", fname)
        if not m:
            continue
        ymd = m.group(1)
        if ymd in want:
            # Prefer highest version if multiple entries
            if ymd not in by_day or fname > by_day[ymd][1]:
                by_day[ymd] = (item_id, fname)
    return by_day


def _download_http_file(url, dest_path, sess):
    os.makedirs(os.path.dirname(dest_path), exist_ok=True)
    tmp = dest_path + ".part"
    for attempt in range(4):
        try:
            with sess.get(url, timeout=(20, 90), stream=True) as r:
                r.raise_for_status()
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(chunk_size=131072):
                        if chunk:
                            f.write(chunk)
            os.replace(tmp, dest_path)
            return os.path.getsize(dest_path)
        except Exception as e:
            if os.path.exists(tmp):
                os.remove(tmp)
            if attempt == 3:
                raise RuntimeError(f"HTTP download failed {url}: {e}") from e
            time.sleep(2.5 * (attempt + 1))


def _download_soar_product(item_id, dest_dir, expected_fname, sess):
    os.makedirs(dest_dir, exist_ok=True)
    dest_path = os.path.join(dest_dir, expected_fname)
    params = {"retrieval_type": "LAST_PRODUCT", "product_type": "SCIENCE", "data_item_id": item_id}
    for attempt in range(4):
        try:
            r = sess.get(SOAR_DATA, params=params, timeout=(20, 120))
            r.raise_for_status()
            raw = r.content
            if len(raw) > 512:
                try:
                    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tf:
                        cdfs = sorted([m for m in tf.getmembers() if m.name.endswith(".cdf")], key=lambda m: m.name)
                        if cdfs:
                            chosen = cdfs[-1]
                            data = tf.extractfile(chosen).read()
                            fname = os.path.basename(chosen.name)
                            dest_path = os.path.join(dest_dir, fname)
                            with open(dest_path, "wb") as f:
                                f.write(data)
                            return dest_path, os.path.getsize(dest_path)
                except tarfile.ReadError:
                    pass
            with open(dest_path, "wb") as f:
                f.write(raw)
            return dest_path, os.path.getsize(dest_path)
        except Exception as e:
            if attempt == 3:
                raise RuntimeError(f"SOAR download failed {item_id}: {e}") from e
            time.sleep(2.5 * (attempt + 1))


def main():
    parser = argparse.ArgumentParser(description="Download exact PSP + SolO dataset for PC-000993.")
    parser.add_argument("--data-dir", default="data", help="Root directory for downloaded data")
    parser.add_argument("--workers", type=int, default=3, help="Parallel download threads (default: 3)")
    args = parser.parse_args()

    data_root = Path(args.data_dir)
    cdf_root = data_root / "cdfs"
    script_dir = Path(__file__).resolve().parent
    sess = _make_session()
    dir_cache = {}

    manifest_rows = []
    pending_http = []
    pending_soar = []

    # 1. Resolve PSP CDFs (using cached files first, then UC Berkeley SSL / CfA SWEAP primary archives)
    print("1. Resolving PSP CDFs (60 fixed days)...")
    for subdir, prim_tmpl, spdf_tmpl, days_list in PSP_HTTP_PRODUCTS:
        for ymd in days_list:
            cached = _cached_cdf(cdf_root, subdir, ymd)
            yr, mo = ymd[:4], ymd[4:6]
            if cached is not None:
                fn = os.path.basename(cached)
                spdf_url = spdf_tmpl.format(yr=yr) + fn
                manifest_rows.append({
                    "spacecraft": "PSP", "product": subdir, "date": ymd,
                    "filename": fn, "url": spdf_url, "bytes": os.path.getsize(cached),
                })
                continue
            u_prim = prim_tmpl.format(yr=yr, mo=mo)
            files = _list_cdfs(u_prim, sess, dir_cache)
            hits = sorted([f for f in files if f"_{ymd}_" in f])
            if hits:
                fn = hits[-1]
                pending_http.append({
                    "spacecraft": "PSP", "product": subdir, "date": ymd,
                    "filename": fn, "url": u_prim + fn,
                    "local_path": str(cdf_root / subdir / fn),
                })
            else:
                u_spdf = spdf_tmpl.format(yr=yr)
                files2 = _list_cdfs(u_spdf, sess, dir_cache)
                hits2 = sorted([f for f in files2 if f"_{ymd}_" in f])
                if hits2:
                    fn = hits2[-1]
                    pending_http.append({
                        "spacecraft": "PSP", "product": subdir, "date": ymd,
                        "filename": fn, "url": u_spdf + fn,
                        "local_path": str(cdf_root / subdir / fn),
                    })

    # 2. Resolve SolO CDFs via ESA SOAR TAP (always checking latest version)
    print("2. Resolving Solar Orbiter CDFs via ESA SOAR TAP (76 fixed days)...")
    for subdir, descriptor, days_list in SOLO_SOAR_PRODUCTS:
        soar_map = _query_soar_items(descriptor, days_list, sess)
        for ymd in days_list:
            cached = _cached_cdf(cdf_root, subdir, ymd)
            want_fn = soar_map[ymd][1] if ymd in soar_map else None
            if cached is not None and (want_fn is None or os.path.basename(cached) == want_fn):
                fn = os.path.basename(cached)
                item_id = soar_map[ymd][0] if ymd in soar_map else fn.rsplit("_V", 1)[0]
                manifest_rows.append({
                    "spacecraft": "SolO", "product": subdir, "date": ymd,
                    "filename": fn, "url": f"{SOAR_DATA}?retrieval_type=LAST_PRODUCT&product_type=SCIENCE&data_item_id={item_id}",
                    "bytes": os.path.getsize(cached),
                })
            elif ymd in soar_map:
                if cached is not None and os.path.exists(cached):
                    os.remove(cached)
                item_id, fname = soar_map[ymd]
                pending_soar.append({
                    "spacecraft": "SolO", "product": subdir, "date": ymd,
                    "item_id": item_id, "filename": fname,
                    "dest_dir": str(cdf_root / subdir),
                    "url": f"{SOAR_DATA}?retrieval_type=LAST_PRODUCT&product_type=SCIENCE&data_item_id={item_id}",
                })

    # 3. Resolve COHO1HR ASCII files (2020-2025)
    for sc, sc_dir in [("psp", "psp"), ("solo", "solar-orbiter")]:
        for yr in COHO_YEARS:
            fn = f"{sc}_merged_hr{yr}.txt"
            lp = data_root / fn
            url = f"{BASE_SPDF}/{sc_dir}/coho1hr_magplasma/ascii/{fn}"
            if lp.exists() and lp.stat().st_size > 1000:
                manifest_rows.append({
                    "spacecraft": "PSP" if sc == "psp" else "SolO", "product": "coho1hr",
                    "date": str(yr), "filename": fn, "url": url, "bytes": lp.stat().st_size,
                })
            else:
                pending_http.append({
                    "spacecraft": "PSP" if sc == "psp" else "SolO", "product": "coho1hr",
                    "date": str(yr), "filename": fn, "url": url, "local_path": str(lp),
                })

    print(f"Cached: {len(manifest_rows)} | To download: {len(pending_http)} HTTP (PSP/COHO) + {len(pending_soar)} ESA SOAR (SolO)")

    n_fail = 0
    if pending_http:
        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            futs = {ex.submit(_download_http_file, t["url"], t["local_path"], sess): t for t in pending_http}
            for i, fut in enumerate(as_completed(futs), 1):
                t = futs[fut]
                try:
                    sz = fut.result()
                    manifest_rows.append({
                        "spacecraft": t["spacecraft"], "product": t["product"], "date": t["date"],
                        "filename": t["filename"], "url": t["url"], "bytes": sz,
                    })
                except Exception as e:
                    n_fail += 1
                    print(f"  [WARN] {e}")
                if i % 25 == 0 or i == len(pending_http):
                    print(f"  PSP/HTTP progress: {i}/{len(pending_http)} (fail={n_fail})")

    if pending_soar:
        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            futs = {ex.submit(_download_soar_product, t["item_id"], t["dest_dir"], t["filename"], sess): t for t in pending_soar}
            for i, fut in enumerate(as_completed(futs), 1):
                t = futs[fut]
                try:
                    path_out, sz = fut.result()
                    manifest_rows.append({
                        "spacecraft": t["spacecraft"], "product": t["product"], "date": t["date"],
                        "filename": os.path.basename(path_out), "url": t["url"], "bytes": sz,
                    })
                except Exception as e:
                    n_fail += 1
                    print(f"  [WARN] {e}")
                if i % 25 == 0 or i == len(pending_soar):
                    print(f"  SolO/SOAR progress: {i}/{len(pending_soar)} (fail={n_fail})")

    manifest_rows.sort(key=lambda r: (r["spacecraft"], r["product"], r["date"], r["filename"]))
    total_bytes = sum(r["bytes"] for r in manifest_rows)

    manifest_json = {
        "selection_rule": {
            "psp": "All 16 conjunction/FRS days plus 44 chronologically evenly spaced days (2020-2024, r <= 55 R_sun) having complete spi_sf00, spi_sf0a, mag_rtn_4_per_cycle, mag_rtn_1min, and sqtn_rfs_v1v2 coverage (60 PSP days total; 59 with live SQTN, 60 with live alphas; plus SPAN-e L3 PAD on the 16 conjunction/FRS days).",
            "solo": "All 12 conjunction days plus 64 chronologically evenly spaced days (2021-2024, r >= 60 R_sun) having complete pas-grnd-mom and mag rtn-normal-1-minute coverage (76 SolO days total; plus HIS composition on conjunction days and 8-Hz rtn-normal MAG on 3 cadence-check days).",
            "coho1hr": "Full 6-year (2020-2025) PSP and SolO COHO1HR merged hourly ASCII ephemeris and plasma/mag files.",
        },
        "psp_days": PSP_DAYS,
        "psp_conj_frs_days": PSP_CONJ_FRS_DAYS,
        "psp_stat_days": PSP_STAT_DAYS,
        "solo_days": SOLO_DAYS,
        "solo_conj_days": SOLO_CONJ_DAYS,
        "solo_stat_days": SOLO_STAT_DAYS,
        "solo_mag8hz_days": SOLO_MAG8HZ_DAYS,
        "coho_years": COHO_YEARS,
        "counts_by_product": {
            p: sum(1 for r in manifest_rows if r["product"] == p)
            for p in sorted(set(r["product"] for r in manifest_rows))
        },
        "total_files": len(manifest_rows),
        "total_mb": round(total_bytes / 1e6, 2),
        "files": manifest_rows,
    }
    with open(script_dir / "data_manifest.json", "w") as f:
        json.dump(manifest_json, f, indent=2)

    with open(script_dir / "data_manifest.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["spacecraft", "product", "date", "filename", "bytes", "url"])
        w.writeheader()
        w.writerows(manifest_rows)

    print(f"DONE! Manifest: {len(manifest_rows)} files ({total_bytes/1e6:.1f} MB), counts={manifest_json['counts_by_product']}")
    if n_fail > 0:
        raise SystemExit(f"Completed with {n_fail} failures.")


if __name__ == "__main__":
    main()

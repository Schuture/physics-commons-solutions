"""Reproducible data download script for PC-005939 (downloads matched CR 2151-2158 2014 solar datasets
into ./.tmp/PC-005939/data/ from official NASA/Stanford JSOC, NASA SDO, NSO ADAPT-GONG, PSI MAS/CHD,
NASA OMNI2, and the Richardson & Cane Near-Earth ICME catalog).

Usage:
  python3 download_data.py
"""

import json
import os
import re
import time
import requests
from datetime import datetime, timedelta

DATA_DIR = "./.tmp/PC-005939/data"
CRS = list(range(2151, 2159))


def download_file(url, path, label="", max_retries=3):
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        return True
    last_err = None
    for attempt in range(1, max_retries + 1):
        try:
            r = requests.get(url, timeout=90, headers={"User-Agent": "Mozilla/5.0"})
            if r.status_code == 200 and len(r.content) > 1000:
                with open(path, "wb") as f:
                    f.write(r.content)
                print(f"  OK {label}: {len(r.content)/1e6:.2f} MB")
                return True
            last_err = RuntimeError(f"HTTP {r.status_code}")
        except Exception as e:
            last_err = e
        if attempt < max_retries:
            time.sleep(2.0 * attempt)
    raise RuntimeError(f"Failed downloading {label} from {url} after {max_retries} attempts: {last_err}")


def main():
    os.makedirs(DATA_DIR, exist_ok=True)
    # 1. JSOC metadata & segment paths for hmi.Synoptic_Mr_720s[2151-2158]
    meta_path = f"{DATA_DIR}/cr_meta.json"
    r_jsoc = requests.get(
        "http://jsoc.stanford.edu/cgi-bin/ajax/jsoc_info?op=rs_list"
        "&ds=hmi.Synoptic_Mr_720s[2151-2158]&key=CAR_ROT,T_START,T_STOP,T_OBS&seg=synopMr",
        timeout=30,
    ).json()
    cr_meta = {}
    for i, cr in enumerate(r_jsoc["keywords"][0]["values"]):
        cr_meta[int(cr)] = {
            "t_start": r_jsoc["keywords"][1]["values"][i],
            "t_stop": r_jsoc["keywords"][2]["values"][i],
            "t_obs": r_jsoc["keywords"][3]["values"][i],
            "mr_seg": r_jsoc["segments"][0]["values"][i],
        }
    with open(meta_path, "w") as f:
        json.dump(cr_meta, f, indent=2)

    # 2. NASA OMNI2 hourly IMF data for 2014 and 2015 + Richardson & Cane & HELIO4CAST ICME catalogs
    download_file("https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/omni2_2014.dat", f"{DATA_DIR}/omni2_2014.dat", "OMNI2 2014")
    download_file("https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/omni2_2015.dat", f"{DATA_DIR}/omni2_2015.dat", "OMNI2 2015")
    download_file("https://izw1.caltech.edu/ACE/ASC/DATA/level3/icmetable2.htm", f"{DATA_DIR}/icmetable2.htm", "Richardson & Cane ICME catalog")
    download_file("https://helioforecast.space/static/sync/icmecat/HELIO4CAST_ICMECAT_v23.csv", f"{DATA_DIR}/HELIO4CAST_ICMECAT_v23.csv", "HELIO4CAST ICMECAT v23")

    # 3. ADAPT-GONG 2014 directory listing
    ad_html = requests.get("https://gong.nso.edu/adapt/maps/gong/2014/", timeout=30).text
    ad_files = re.findall(r'href="(adapt40311[^"]+\.fts\.gz)"', ad_html)

    # 4. Per-CR downloads
    for cr in CRS:
        print(f"Downloading CR {cr} ...")
        mast_sub = "hmi_mast_mas_std_0101" if cr == 2154 else "hmi_mast_mas_std_0201"
        base_mast = f"https://www.predsci.com/data/runs/cr{cr}-medium/{mast_sub}/corona/"
        for fn in ["br_r0.hdf", "br002.hdf", "bt002.hdf", "bp002.hdf"]:
            download_file(base_mast + fn, f"{DATA_DIR}/cr{cr}_mast_{fn}", f"CR{cr} MAS-T {fn}")

        if cr == 2154:
            base_gmast = "https://www.predsci.com/data/runs/cr2154-medium/gong_mast_mas_std_0101/corona/"
            for fn in ["br_r0.hdf", "br002.hdf", "bt002.hdf", "bp002.hdf"]:
                download_file(base_gmast + fn, f"{DATA_DIR}/cr2154_gong_mast_{fn}", f"CR2154 GONG MAS-T {fn}")

        if cr in (2155, 2156):
            base_masp = f"https://www.predsci.com/data/runs/cr{cr}-medium/hmi_masp_mas_std_0201/corona/"
            for fn in ["br002.hdf", "bt002.hdf", "bp002.hdf"]:
                download_file(base_masp + fn, f"{DATA_DIR}/cr{cr}_masp_{fn}", f"CR{cr} MAS-P {fn}")

        download_file(f"https://sdo.gsfc.nasa.gov/assets/img/synoptic/AIA0193/CR{cr}.fits", f"{DATA_DIR}/cr{cr}_aia193.fits", f"CR{cr} AIA193")
        download_file(f"https://jsoc1.stanford.edu{cr_meta[cr]['mr_seg']}", f"{DATA_DIR}/cr{cr}_hmi_mr.fits", f"CR{cr} HMI_Mr")
        download_file(f"https://jsoc1.stanford.edu/data/hmi/synoptic/hmi.B_synoptic_Br_small.{cr}.fits", f"{DATA_DIR}/cr{cr}_hmi_vecB.fits", f"CR{cr} HMI_vecB")

        dt_mid = datetime.strptime(cr_meta[cr]["t_obs"][:10], "%Y.%m.%d")
        ymd = dt_mid.strftime("%Y%m%d")
        matches = [f for f in ad_files if f"_{ymd}0000_" in f or f"_{ymd}1200_" in f] or [f for f in ad_files if f"_{ymd}" in f]
        download_file(f"https://gong.nso.edu/adapt/maps/gong/2014/{matches[0]}", f"{DATA_DIR}/cr{cr}_adapt.fts.gz", f"CR{cr} ADAPT-GONG")

    # 5. PSI CHD official 3-spacecraft CHMAP benchmarks across all 3 rotations covered by r101 (CR 2151-2153)
    for cid, lbl in [("5772", "CR2151 mid"), ("5860", "CR2152 mid"), ("5950", "CR2153 Aug 5"), ("5961", "CR2153 mid")]:
        download_file(f"https://www.predsci.com/chd/data/maps/hdf/chm/maps_r101_chm_{cid}.hdf", f"{DATA_DIR}/chd_chm_{cid}.hdf", f"PSI CHD chm {cid} ({lbl})")
        download_file(f"https://www.predsci.com/chd/data/maps/hdf/euv/maps_r101_euv_{cid}.hdf", f"{DATA_DIR}/chd_euv_{cid}.hdf", f"PSI CHD euv {cid} ({lbl})")

    # 6. Official USAF/NOAA Solar Region Summary (SRS) daily reports for CR 2151-2158 (2014-05-30 to 2015-01-06)
    srs_path = f"{DATA_DIR}/noaa_srs_2014.json"
    if not os.path.exists(srs_path):
        print("Downloading official NOAA 2014 SRS daily active-region reports ...")
        sess = requests.Session()
        cur, end = datetime(2014, 5, 30), datetime(2015, 1, 6)
        recs = []
        while cur <= end:
            y, m, d = cur.strftime("%Y"), cur.strftime("%m"), cur.strftime("%d")
            url = f"https://www.ngdc.noaa.gov/stp/space-weather/swpc-products/daily_reports/solar_region_summaries/{y}/{m}/{y}{m}{d}SRS.txt"
            try:
                r = sess.get(url, timeout=15)
                if r.status_code == 200:
                    sec = None
                    for line in r.text.splitlines():
                        if line.startswith("I. "):
                            sec = "I"; continue
                        if line.startswith("IA."):
                            sec = "IA"; continue
                        if line.startswith("II."):
                            break
                        if sec in ("I", "IA"):
                            ml = re.match(r"^\s*(\d{4})\s+([NS])(\d{2})([EW])(\d{2})\s+(\d{3})(?:\s+(\d+))?(?:\s+\S+\s+(\d+))?", line)
                            if ml:
                                recs.append({
                                    "date": cur.strftime("%Y-%m-%d"),
                                    "sec": sec,
                                    "noaa": 10000 + int(ml.group(1)),
                                    "lat": int(ml.group(3)) * (1 if ml.group(2) == "N" else -1),
                                    "cmd": int(ml.group(5)) * (1 if ml.group(4) == "W" else -1),
                                    "lon": int(ml.group(6)) % 360,
                                    "area": int(ml.group(7)) if ml.group(7) else 0,
                                    "ll": int(ml.group(8)) if ml.group(8) else 0,
                                })
            except Exception:
                pass
            cur += timedelta(days=1)
        with open(srs_path, "w") as f:
            json.dump(recs, f)
        print(f"  OK NOAA SRS 2014: {len(recs)} region-day entries saved.")
    print("All PC-005939 datasets ready.")


if __name__ == "__main__":
    main()

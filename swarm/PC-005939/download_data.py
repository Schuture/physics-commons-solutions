"""Reproducible data download script for PC-005939 (downloads matched CR 2151-2158 2014 solar datasets
into ./.tmp/PC-005939/data/ from official NASA/Stanford JSOC, NASA SDO, NSO ADAPT-GONG, PSI MAS/CHD, and NASA OMNI2).

Usage:
  python3 submission/PC-005939/download_data.py
"""

import json
import os
import re
import requests
from datetime import datetime

DATA_DIR = "./.tmp/PC-005939/data"
CRS = list(range(2151, 2159))


def download_file(url, path, label=""):
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        return True
    r = requests.get(url, timeout=60, headers={"User-Agent": "Mozilla/5.0"})
    if r.status_code == 200 and len(r.content) > 1000:
        with open(path, "wb") as f:
            f.write(r.content)
        print(f"  OK {label}: {len(r.content)/1e6:.2f} MB")
        return True
    raise RuntimeError(f"Failed downloading {label} from {url}: HTTP {r.status_code}")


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

    # 2. NASA OMNI2 hourly IMF data for 2014 and 2015
    download_file("https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/omni2_2014.dat", f"{DATA_DIR}/omni2_2014.dat", "OMNI2 2014")
    download_file("https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/omni2_2015.dat", f"{DATA_DIR}/omni2_2015.dat", "OMNI2 2015")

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

    # 5. PSI CHD official CHMAP benchmark (CR 2153 midpoint, Aug 5, 2014)
    download_file("https://www.predsci.com/chd/data/maps/hdf/chm/maps_r101_chm_5950.hdf", f"{DATA_DIR}/chd_chm_5950.hdf", "PSI CHD chm 5950")
    download_file("https://www.predsci.com/chd/data/maps/hdf/euv/maps_r101_euv_5950.hdf", f"{DATA_DIR}/chd_euv_5950.hdf", "PSI CHD euv 5950")
    print("All PC-005939 datasets ready.")


if __name__ == "__main__":
    main()

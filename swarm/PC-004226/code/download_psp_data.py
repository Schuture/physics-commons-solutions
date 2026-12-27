"""
Exact NASA CDAWeb Download Manifest for PC-004226 (Multi-Encounter Sub-Alfvénic PSP Survey).
Downloads all FIELDS L2 293 Hz MAG RTN, FIELDS L3 RFS QTN electron density/temperature,
SWEAP SPAN-I L3 proton moments, and SWEAP SPAN-I L2 3D proton VDF CDF files used in this study.

Usage:
  python3 download_psp_data.py --dest /path/to/data_dir
"""
import argparse, os, time, urllib.request

BASE = "https://cdaweb.gsfc.nasa.gov/pub/data/psp"

MANIFEST = {
    "cdf_l3": [
        "sweap/spi/l3/spi_sf00_l3_mom/2021/psp_swp_spi_sf00_l3_mom_20210428_v04.cdf",
        "sweap/spi/l3/spi_sf00_l3_mom/2021/psp_swp_spi_sf00_l3_mom_20211121_v04.cdf",
        "fields/l3/sqtn_rfs_v1v2/2021/psp_fld_l3_sqtn_rfs_v1v2_20211121_v2.0.cdf",
        "sweap/spi/l3/spi_sf00_l3_mom/2022/psp_swp_spi_sf00_l3_mom_20220601_v04.cdf",
        "fields/l3/sqtn_rfs_v1v2/2022/psp_fld_l3_sqtn_rfs_v1v2_20220601_v2.0.cdf",
        "sweap/spi/l3/spi_sf00_l3_mom/2022/psp_swp_spi_sf00_l3_mom_20221211_v04.cdf",
        "fields/l3/sqtn_rfs_v1v2/2022/psp_fld_l3_sqtn_rfs_v1v2_20221211_v2.0.cdf",
        "sweap/spi/l3/spi_sf00_l3_mom/2023/psp_swp_spi_sf00_l3_mom_20230927_v04.cdf",
        "fields/l3/sqtn_rfs_v1v2/2023/psp_fld_l3_sqtn_rfs_v1v2_20230927_v2.1.cdf",
        "sweap/spi/l3/spi_sf00_l3_mom/2024/psp_swp_spi_sf00_l3_mom_20240930_v04.cdf",
        "fields/l3/sqtn_rfs_v1v2/2024/psp_fld_l3_sqtn_rfs_v1v2_20240930_v2.1.cdf",
        "sweap/spi/l3/spi_sf00_l3_mom/2024/psp_swp_spi_sf00_l3_mom_20241224_v04.cdf",
        "fields/l3/sqtn_rfs_v1v2/2024/psp_fld_l3_sqtn_rfs_v1v2_20241224_v2.1.cdf",
        "sweap/spi/l3/spi_sf00_l3_mom/2024/psp_swp_spi_sf00_l3_mom_20241225_v04.cdf",
        "fields/l3/sqtn_rfs_v1v2/2024/psp_fld_l3_sqtn_rfs_v1v2_20241225_v2.1.cdf",
    ],
    "cdf_mag": [
        "fields/l2/mag_rtn/2021/psp_fld_l2_mag_rtn_2021042806_v02.cdf",
        "fields/l2/mag_rtn/2021/psp_fld_l2_mag_rtn_2021042812_v02.cdf",
        "fields/l2/mag_rtn/2021/psp_fld_l2_mag_rtn_2021112118_v02.cdf",
        "fields/l2/mag_rtn/2022/psp_fld_l2_mag_rtn_2022060100_v02.cdf",
        "fields/l2/mag_rtn/2022/psp_fld_l2_mag_rtn_2022060118_v02.cdf",
        "fields/l2/mag_rtn/2022/psp_fld_l2_mag_rtn_2022121106_v02.cdf",
        "fields/l2/mag_rtn/2022/psp_fld_l2_mag_rtn_2022121112_v02.cdf",
        "fields/l2/mag_rtn/2023/psp_fld_l2_mag_rtn_2023092718_v02.cdf",
        "fields/l2/mag_rtn/2024/psp_fld_l2_mag_rtn_2024093000_v02.cdf",
        "fields/l2/mag_rtn/2024/psp_fld_l2_mag_rtn_2024093006_v02.cdf",
        "fields/l2/mag_rtn/2024/psp_fld_l2_mag_rtn_2024122406_v02.cdf",
        "fields/l2/mag_rtn/2024/psp_fld_l2_mag_rtn_2024122412_v02.cdf",
        "fields/l2/mag_rtn/2024/psp_fld_l2_mag_rtn_2024122500_v02.cdf",
    ],
    "cdf_vdf": [
        "sweap/spi/l2/spi_sf00_8dx32ex8a/2021/psp_swp_spi_sf00_l2_8dx32ex8a_20210428_v04.cdf",
        "sweap/spi/l2/spi_sf00_8dx32ex8a/2021/psp_swp_spi_sf00_l2_8dx32ex8a_20211121_v04.cdf",
        "sweap/spi/l2/spi_sf00_8dx32ex8a/2022/psp_swp_spi_sf00_l2_8dx32ex8a_20220601_v04.cdf",
        "sweap/spi/l2/spi_sf00_8dx32ex8a/2022/psp_swp_spi_sf00_l2_8dx32ex8a_20221211_v04.cdf",
        "sweap/spi/l2/spi_sf00_8dx32ex8a/2023/psp_swp_spi_sf00_l2_8dx32ex8a_20230927_v04.cdf",
        "sweap/spi/l2/spi_sf00_8dx32ex8a/2024/psp_swp_spi_sf00_l2_8dx32ex8a_20240930_v04.cdf",
        "sweap/spi/l2/spi_sf00_8dx32ex8a/2024/psp_swp_spi_sf00_l2_8dx32ex8a_20241224_v04.cdf",
        "sweap/spi/l2/spi_sf00_8dx32ex8a/2024/psp_swp_spi_sf00_l2_8dx32ex8a_20241225_v04.cdf",
    ],
}


def download_all(dest_dir):
    t0 = time.time()
    tot = 0
    for sub, rels in MANIFEST.items():
        d = os.path.join(dest_dir, sub)
        os.makedirs(d, exist_ok=True)
        for rel in rels:
            fn = os.path.basename(rel)
            dst = os.path.join(d, fn)
            if not os.path.exists(dst):
                url = f"{BASE}/{rel}"
                print(f"Downloading {url} ...", flush=True)
                urllib.request.urlretrieve(url, dst)
            sz = os.path.getsize(dst)
            tot += sz
            print(f"  OK {sub}/{fn} ({sz/1e6:.1f} MB)", flush=True)
    print(f"All files ready: {tot/1e9:.2f} GB in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dest", default=".tmp/work_PC-004226", help="Directory for CDF caches")
    args = ap.parse_args()
    download_all(args.dest)

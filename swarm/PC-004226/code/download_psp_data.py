"""
Exact NASA CDAWeb Download Manifest for PC-004226 (Multi-Encounter Sub-Alfvénic PSP Survey).
Downloads all FIELDS L2 293 Hz MAG RTN, FIELDS L3 RFS QTN electron density/temperature,
SWEAP SPAN-I L3 proton moments, and SWEAP SPAN-I L2 3D proton VDF CDF files used in this study.

Usage:
  python3 download_psp_data.py --dest /path/to/data_dir
"""
import argparse, os, time, urllib.request
from concurrent.futures import ThreadPoolExecutor

BASE = "https://cdaweb.gsfc.nasa.gov/pub/data/psp"
BASE_SSL = "https://research.ssl.berkeley.edu/data/psp/data/sci"
BASE_CFA = "https://sweap.cfa.harvard.edu/pub/data/sci/sweap/spi"

def mirror_url(rel):
    """Official instrument SOC mirror URL (Berkeley SSL FIELDS / Harvard CFA SWEAP)
    corresponding to a NASA SPDF CDAWeb relative path."""
    fn = os.path.basename(rel)
    if rel.startswith("sweap/spi/l3/spi_sf00_l3_mom/"):
        dt = fn.split("_")[-2]
        return f"{BASE_CFA}/L3/spi_sf00/{dt[:4]}/{dt[4:6]}/psp_swp_spi_sf00_L3_mom_{dt}_v04.cdf"
    if rel.startswith("sweap/spi/l2/spi_sf00_8dx32ex8a/"):
        dt = fn.split("_")[-2]
        return f"{BASE_CFA}/L2/spi_sf00/{dt[:4]}/{dt[4:6]}/psp_swp_spi_sf00_L2_8Dx32Ex8A_{dt}_v04.cdf"
    if rel.startswith("fields/l3/sqtn_rfs_v1v2/"):
        parts = fn.split("_")
        dt, ver = parts[-2], parts[-1]
        return f"{BASE_SSL}/fields/l3/sqtn_rfs_V1V2/{dt[:4]}/{dt[4:6]}/psp_fld_l3_sqtn_rfs_V1V2_{dt}_{ver}"
    if rel.startswith("fields/l2/mag_rtn/"):
        dh = fn.split("_")[-2]
        return f"{BASE_SSL}/fields/l2/mag_RTN/{dh[:4]}/{dh[4:6]}/psp_fld_l2_mag_RTN_{dh}_v02.cdf"
    return None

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
    # Probe CDAWeb once so we don't repeatedly wait for timeouts if CDAWeb is unreachable
    cdaweb_ok = True
    try:
        req = urllib.request.Request(f"{BASE}/sweap/spi/l3/spi_sf00_l3_mom/2021/psp_swp_spi_sf00_l3_mom_20210428_v04.cdf", method="HEAD")
        with urllib.request.urlopen(req, timeout=5):
            pass
    except Exception:
        cdaweb_ok = False
        print("Note: NASA SPDF CDAWeb unreachable; using official Berkeley SSL FIELDS / Harvard CFA SWEAP SOC mirrors.", flush=True)

    tasks = []
    for sub, rels in MANIFEST.items():
        d = os.path.join(dest_dir, sub)
        os.makedirs(d, exist_ok=True)
        for rel in rels:
            fn = os.path.basename(rel)
            tasks.append((sub, rel, os.path.join(d, fn)))

    def _fetch(item):
        sub, rel, dst = item
        fn = os.path.basename(rel)
        if not os.path.exists(dst):
            urls = []
            if cdaweb_ok:
                urls.append(f"{BASE}/{rel}")
            murl = mirror_url(rel)
            if murl:
                urls.append(murl)
            if not cdaweb_ok:
                urls.append(f"{BASE}/{rel}")
            last_err = None
            for url in urls:
                try:
                    print(f"Downloading {url} ...", flush=True)
                    with urllib.request.urlopen(url, timeout=30) as resp, open(dst + ".part", "wb") as out:
                        while True:
                            chunk = resp.read(1 << 20)
                            if not chunk:
                                break
                            out.write(chunk)
                    os.replace(dst + ".part", dst)
                    last_err = None
                    break
                except Exception as e:
                    last_err = e
                    if os.path.exists(dst + ".part"):
                        os.remove(dst + ".part")
            if last_err is not None:
                raise last_err
        sz = os.path.getsize(dst)
        print(f"  OK {sub}/{fn} ({sz/1e6:.1f} MB)", flush=True)
        return sz

    with ThreadPoolExecutor(max_workers=2) as ex:
        tot = sum(ex.map(_fetch, tasks))
    print(f"All files ready: {tot/1e9:.2f} GB in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dest", default="psp_cache", help="Directory for CDF caches")
    args = ap.parse_args()
    download_all(args.dest)

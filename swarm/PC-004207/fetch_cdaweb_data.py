"""
Reproducible NASA CDAWeb data fetcher for PC-004207.
Downloads Wind (WI_H2_MFI + WI_PM_3DP) intervals matching Lang et al. (2024, Table 1)
SEP proton events and Parker Solar Probe (PSP_FLD_L2_MAG_RTN_4_SA_PER_CYC + SPI/SPC)
inner-heliosphere intervals (0.08 - 0.45 AU) into a local raw cache directory.
"""

import os
import sys
import json
import urllib.request

WIND_EVENTS = [
    # (tag, start, stop, description, lang24_fig8_9_proton_mfp_AU_range)
    ("wind_20220120", "20220120T040000Z", "20220120T180000Z",
     "2022-01-20 M5.5 SEP event (Lang+24 Table 1 & Fig 8-9, Wind/SOHO dPhi=-26 deg)", [0.35, 0.56]),
    ("wind_20120517", "20120517T000000Z", "20120517T140000Z",
     "2012-05-17 M5.1 GLE-71 SEP event (Lang+24 Table 1 & Fig 8-9 SOHO-HED rising 0.08->0.30 AU, dPhi=-16 deg)", [0.08, 0.30]),
    ("wind_20220402", "20220402T110000Z", "20220403T010000Z",
     "2022-04-02 M3.9 SEP event (Lang+24 Table 1 & Fig 8-9, Wind/SOHO dPhi=-16 deg)", [0.48, 0.60]),
    ("wind_20110809", "20110809T060000Z", "20110809T200000Z",
     "2011-08-09 X6.9 SEP event (Lang+24 Table 1 & Fig 8-9, single proton point ~0.50 AU, Wind dPhi=-8 deg)", [0.50, 0.50]),
]

PSP_INTERVALS = [
    ("psp_E08_008au", "20210429T000000Z", "20210429T120000Z", "spi",
     "PSP Encounter 8 perihelion (~0.08 AU, near-Alfvénic inner heliosphere)"),
    ("psp_E10_010au", "20211121T000000Z", "20211121T120000Z", "spi",
     "PSP Encounter 10 perihelion (~0.07-0.10 AU, near-radial + switchback patches)"),
    ("psp_E05_013au", "20200607T000000Z", "20200607T120000Z", "spi",
     "PSP Encounter 5 perihelion (~0.13 AU, Chen+24 Orbit 5 range)"),
    ("psp_E10_025au", "20211125T000000Z", "20211125T120000Z", "spi",
     "PSP Encounter 10 outbound (~0.25 AU, switchback-rich stream)"),
    ("psp_E05_045au", "20200620T000000Z", "20200620T120000Z", "spc",
     "PSP Encounter 5 outbound (~0.45 AU, intermediate inner heliosphere)"),
]


def cda_download(dataset, start, stop, variables, outpath):
    if os.path.exists(outpath) and os.path.getsize(outpath) > 1000:
        return True
    vstr = ",".join(variables)
    url = (f"https://cdaweb.gsfc.nasa.gov/WS/cdasr/1/dataviews/sp_phys/"
           f"datasets/{dataset}/data/{start},{stop}/{vstr}?format=csv")
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "Mozilla/5.0"})
    resp = urllib.request.urlopen(req, timeout=60).read()
    meta = json.loads(resp)
    files = meta.get("FileDescription", [])
    if not files:
        raise RuntimeError(f"CDAWeb returned no data for {dataset} {start}-{stop}: {meta.get('Status')}")
    urllib.request.urlretrieve(files[0]["Name"], outpath)
    return True


def fetch_all(raw_dir="./.tmp/PC-004207/data"):
    os.makedirs(raw_dir, exist_ok=True)
    for tag, s, e, desc, _ in WIND_EVENTS:
        cda_download("WI_H2_MFI", s, e, ["BGSE"], os.path.join(raw_dir, f"{tag}_mfi.csv"))
        cda_download("WI_PM_3DP", s, e, ["P_VELS", "P_DENS", "P_TEMP"], os.path.join(raw_dir, f"{tag}_3dp.csv"))
        print(f"[OK] {tag}")
    for tag, s, e, inst, desc in PSP_INTERVALS:
        cda_download("PSP_FLD_L2_MAG_RTN_4_SA_PER_CYC", s, e,
                     ["psp_fld_l2_mag_RTN_4_Sa_per_Cyc"], os.path.join(raw_dir, f"{tag}_mag.csv"))
        if inst == "spi":
            cda_download("PSP_SWP_SPI_SF00_L3_MOM", s, e,
                         ["VEL_RTN_SUN", "DENS", "TEMP", "SUN_DIST"], os.path.join(raw_dir, f"{tag}_spi.csv"))
        else:
            cda_download("PSP_SWP_SPC_L3I", s, e,
                         ["np_fit", "vp_fit_RTN", "sc_pos_HCI"], os.path.join(raw_dir, f"{tag}_spc.csv"))
        print(f"[OK] {tag}")


if __name__ == "__main__":
    raw_dir = sys.argv[1] if len(sys.argv) > 1 else "./.tmp/PC-004207/data"
    fetch_all(raw_dir)

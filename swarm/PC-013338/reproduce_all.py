"""
Single-command reproducible pipeline for PC-013338.

Usage:
  OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
      python3 reproduce_all.py

Downloads NASA SPDF Ulysses SWICS/merged, HELIO4CAST ICMECAT, and NSO/KPVT, SOHO/MDI, WSO
synoptic magnetograms into .tmp/PC-013338/ (if not already cached), then runs:
  1. run_convergence.py  -> analytic multipole & CIE checks + l_max/ds/OCB/N_mc convergence tables
  2. run_ensemble.py     -> 15-member multi-observatory multi-R_ss + 3 polarity-optimal + MC ensemble
  3. run_attribution.py        -> matched-f_s stratification, consensus subsets, 1D oxygen freeze-in ODE,
                                  and two-component interchange-reconnection mixing bounds
  4. run_full_lmax_convergence.py -> full-mission l_max in {30,60,90,120} convergence
  5. run_mixing_sensitivity.py -> open-flux (Fe/O)_open sensitivity, full Case A/B tables, CMH p-values, and hypothetical matrix-inversion audit
  6. run_calibrated_ode_check.py -> deep-CH-calibrated 1D ODE test on 120 real KPVT PFSS flux tubes
"""

import os
import re
import sys
import time
import subprocess
import requests
import numpy as np
from concurrent.futures import ThreadPoolExecutor

BASE = ".tmp/PC-013338"
HERE = os.path.dirname(os.path.abspath(__file__))


def ensure_data_cached():
    """Download public NASA SPDF / NSO / SOHO-MDI / WSO / ICMECAT files if not already cached."""
    if (os.path.exists(f"{BASE}/cache/kpvt/kpvt_2000.npy") and
            os.path.exists(f"{BASE}/cache/wso/wso_2000.npy") and
            os.path.exists(f"{BASE}/cache/mdi/mdi_2000.npy") and
            os.path.exists(f"{BASE}/raw/swics/uswichst03.asc") and
            os.path.exists(f"{BASE}/raw/merged/uly_2003.asc") and
            os.path.exists(f"{BASE}/raw/HELIO4CAST_ICMECAT_v23.csv")):
        print("All raw/cached observational datasets already present in .tmp/PC-013338/.", flush=True)
        return

    os.makedirs(f"{BASE}/raw/swics", exist_ok=True)
    os.makedirs(f"{BASE}/raw/merged", exist_ok=True)
    os.makedirs(f"{BASE}/cache/kpvt", exist_ok=True)
    os.makedirs(f"{BASE}/cache/wso", exist_ok=True)
    os.makedirs(f"{BASE}/cache/mdi", exist_ok=True)
    sess = requests.Session()
    sess.headers.update({"User-Agent": "Mozilla/5.0 (Scientific Research)"})

    def dl_file(url, dest, timeout=25):
        if os.path.exists(dest) and os.path.getsize(dest) > 100:
            return True
        for attempt in range(3):
            try:
                r = sess.get(url, timeout=timeout)
                if r.status_code == 200:
                    with open(dest, "wb") as f:
                        f.write(r.content)
                    return True
                elif r.status_code == 404:
                    return False
            except Exception:
                time.sleep(0.5 * (attempt + 1))
        return False

    def parse_fits_2d(raw):
        hdr = ""; data_off = 0
        for off in range(0, len(raw), 2880):
            blk = raw[off:off + 2880].decode("ascii", errors="replace")
            hdr += blk
            if "END     " in blk:
                data_off = off + 2880
                break
        cards = {}
        for k in range(0, len(hdr), 80):
            c = hdr[k:k + 80]
            if "=" in c[:10]:
                key, val = c.split("=", 1)
                cards[key.strip()] = val.split("/")[0].strip().strip("'")
        n1, n2 = int(cards["NAXIS1"]), int(cards["NAXIS2"])
        dt = {16: ">i2", 32: ">i4", -32: ">f4", -64: ">f8"}[int(cards["BITPIX"])]
        raw_arr = np.frombuffer(raw, dtype=dt, count=n1 * n2, offset=data_off).reshape((n2, n1))
        arr = raw_arr.astype(np.float64)
        if "BLANK" in cards:
            arr[raw_arr == int(float(cards["BLANK"]))] = np.nan
        return arr * float(cards.get("BSCALE", 1.0)) + float(cards.get("BZERO", 0.0))

    print("Downloading Ulysses SWICS, merged hourly, and ICMECAT...", flush=True)
    for yr in range(1993, 2004):
        yy = f"{yr % 100:02d}"
        dl_file(f"https://spdf.gsfc.nasa.gov/pub/data/ulysses/plasma/swics/3hr_ratios/uswichst{yy}.asc",
                f"{BASE}/raw/swics/uswichst{yy}.asc")
        dl_file(f"https://spdf.gsfc.nasa.gov/pub/data/ulysses/merged/uly_{yr}.asc",
                f"{BASE}/raw/merged/uly_{yr}.asc")
    dl_file("https://helioforecast.space/static/sync/icmecat/HELIO4CAST_ICMECAT_v23.csv",
            f"{BASE}/raw/HELIO4CAST_ICMECAT_v23.csv")

    def fetch_kpvt(cr):
        dest = f"{BASE}/cache/kpvt/kpvt_{cr}.npy"
        if os.path.exists(dest):
            return
        r = sess.get(f"https://nispdata.nso.edu/ftp/kpvt/synoptic/mag/m{cr}f.fits", timeout=25)
        if r.status_code == 200:
            np.save(dest, parse_fits_2d(r.content).astype(np.float32))

    def fetch_wso(cr):
        dest = f"{BASE}/cache/wso/wso_{cr}.npy"
        if os.path.exists(dest):
            return
        for suf in [f"WSO.{cr}.F.txt", f"WSO.{cr}.txt"]:
            r = sess.get(f"http://wso.stanford.edu/synoptic/{suf}", timeout=20)
            if r.status_code == 200:
                rows = {}
                for p in re.split(r"(?=CT\d+:\d+)", r.text):
                    m = re.match(r"CT(\d+):(\d+)\s*(.*)", p, re.S)
                    if m and int(m.group(1)) == cr:
                        vals = [float(x) for x in re.findall(r"[+-]?\d+\.\d+", m.group(3))]
                        if len(vals) == 30:
                            rows[int(m.group(2))] = vals
                if 0 not in rows and 360 in rows:
                    rows[0] = rows[360]
                lons = sorted([l for l in rows if 0 <= l < 360])
                if len(lons) == 72:
                    np.save(dest, np.array([rows[l][::-1] for l in lons], dtype=np.float32).T)
                    return

    def fetch_mdi(cr):
        dest = f"{BASE}/cache/mdi/mdi_{cr}.npy"
        if os.path.exists(dest):
            return
        r = sess.get(f"http://soi.stanford.edu/magnetic/synoptic/carrot/M_Corr/synop_Mr_0.polfil.{cr}.fits", timeout=30)
        if r.status_code == 200:
            arr = parse_fits_2d(r.content)
            with np.errstate(invalid="ignore"):
                arr_ds = np.nanmean(arr.reshape(360, 3, 720, 5), axis=(1, 3))
            np.save(dest, np.nan_to_num(arr_ds, nan=0.0).astype(np.float32))

    print("Downloading magnetogram archives (KPVT, WSO, MDI)...", flush=True)
    with ThreadPoolExecutor(max_workers=4) as ex:
        list(ex.map(fetch_kpvt, range(1863, 2002)))
        list(ex.map(fetch_wso, range(1863, 2002)))
        list(ex.map(fetch_mdi, range(1911, 2002)))


def main():
    ensure_data_cached()
    for script in [
        "run_convergence.py",
        "run_ensemble.py",
        "run_attribution.py",
        "run_full_lmax_convergence.py",
        "run_mixing_sensitivity.py",
        "run_calibrated_ode_check.py",
    ]:
        path = os.path.join(HERE, script)
        print(f"\n================ Running {script} ================", flush=True)
        subprocess.run([sys.executable, path], check=True)
    print("\nAll PC-013338 verification, ensemble, and attribution outputs reproduced cleanly.")


if __name__ == "__main__":
    main()

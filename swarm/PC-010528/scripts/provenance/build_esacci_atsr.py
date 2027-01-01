#!/usr/bin/env python3
"""Download ESA Cloud_cci ATSR2-AATSR v3.0 obs4MIPs monthly 7x7 (tau x plev)
cloud histograms (1995-01 to 2012-12, 18 years) from the public CEDA archive
and area-bin from 0.5x0.5 deg onto the Scott/Myers 5x5 deg grid (|lat| <= 65
retained), writing directly to data/esacci_atsr_5deg.npz.

Provides a third independent satellite sensor family (dual-view conical-scanning
ATSR-2/AATSR on ERS-2/ENVISAT) with exact 7x7 CTP x tau histograms spanning
both pre-2002 (1995-2002) and post-2002 (2002-2012) epochs.
"""
import os, subprocess, time, tempfile, shutil
import numpy as np
import h5py

_HERE = os.path.dirname(os.path.abspath(__file__))
_SUB = os.path.dirname(os.path.dirname(_HERE))
OUT_DIR = os.path.join(_SUB, "data")
os.makedirs(OUT_DIR, exist_ok=True)
RAW_DIR = tempfile.mkdtemp(prefix="pc010528_atsr_")

BASE = "https://dap.ceda.ac.uk/neodc/esacci/cloud/data/obs4MIPs/DWD/ESACCI-CLOUD-ATSR2-AATSR-3-0/mon/clCCI/gr/v20200106"
TARGET_LAT = np.arange(-87.5, 90.0, 5.0)
TARGET_LON = np.arange(-177.5, 180.0, 5.0)
KEEP_LAT = np.abs(TARGET_LAT) <= 65.0
Y_LIST = list(range(1995, 2013))  # 18 years, 216 months


def area_bin_0p5_to_5(arr, wlat_1d):
    lead = arr.shape[:-2]
    x = arr.reshape(*lead, 36, 10, 72, 10)
    w = wlat_1d.reshape(36, 10, 1, 1)
    valid = np.isfinite(x)
    ws = np.where(valid, w, 0.0).sum(axis=(-3, -1))
    ss = np.where(valid, np.where(valid, x, 0.0) * w, 0.0).sum(axis=(-3, -1))
    return np.where(ws > 0, ss / np.where(ws > 0, ws, 1.0), np.nan)


def main():
    T = len(Y_LIST) * 12
    years = np.repeat(np.array(Y_LIST, dtype=np.int32), 12)
    months = np.tile(np.arange(1, 13, dtype=np.int32), len(Y_LIST))
    cf_low3_7 = np.full((T, 7, 3, 36, 72), np.nan, dtype=np.float32)
    cf_above680 = np.full((T, 36, 72), np.nan, dtype=np.float32)
    cf_above560 = np.full((T, 36, 72), np.nan, dtype=np.float32)
    clt = np.full((T, 36, 72), np.nan, dtype=np.float32)

    t0 = time.time()
    try:
        for yi, yr in enumerate(Y_LIST):
            fname = f"clCCI_mon_ESACCI-CLOUD-ATSR2-AATSR-3-0_BE_gr_{yr}01-{yr}12.nc"
            url = f"{BASE}/{fname}"
            tmp_p = os.path.join(RAW_DIR, "tmp.nc")
            for attempt in range(3):
                r = subprocess.run(["curl", "-sfL", "--max-time", "120", "-o", tmp_p, url])
                if r.returncode == 0 and os.path.exists(tmp_p) and os.path.getsize(tmp_p) > 500_000:
                    break
                if os.path.exists(tmp_p):
                    os.remove(tmp_p)
                time.sleep(2.0 * (attempt + 1))
            else:
                print(f"WARN: failed {yr}", flush=True)
                continue

            try:
                with h5py.File(tmp_p, "r") as f:
                    lat = np.array(f["lat"][:], dtype=np.float64)
                    wlat = np.cos(np.deg2rad(lat))
                    ds = f["clCCI"]  # (12, 7_tau, 7_plev, 360, 720)
                    fv = float(np.atleast_1d(ds.attrs.get("_FillValue", 1e20))[0])
                    for m in range(12):
                        a = np.array(ds[m], dtype=np.float32)
                        a = np.where((a == fv) | (a > 1e10) | (a < 0.0), np.nan, a)
                        a = np.roll(a, 360, axis=-1)
                        idx = yi * 12 + m
                        b_low = area_bin_0p5_to_5(a[:, :3, :, :], wlat)
                        all_nan = np.all(~np.isfinite(a), axis=(0, 1))
                        u680 = np.where(all_nan, np.nan, np.nansum(a[:, 2:, :, :], axis=(0, 1)))
                        u560 = np.where(all_nan, np.nan, np.nansum(a[:, 3:, :, :], axis=(0, 1)))
                        tot = np.where(all_nan, np.nan, np.nansum(a, axis=(0, 1)))
                        cf_low3_7[idx] = b_low.astype(np.float32)
                        cf_above680[idx] = area_bin_0p5_to_5(u680, wlat).astype(np.float32)
                        cf_above560[idx] = area_bin_0p5_to_5(u560, wlat).astype(np.float32)
                        clt[idx] = area_bin_0p5_to_5(tot, wlat).astype(np.float32)
            finally:
                if os.path.exists(tmp_p):
                    os.remove(tmp_p)

            if (yi + 1) % 3 == 0 or yi == len(Y_LIST) - 1:
                print(f"ATSR2-AATSR {yi+1}/{len(Y_LIST)} ({yr}) elapsed={time.time()-t0:.1f}s", flush=True)

        cf_low3_7[..., ~KEEP_LAT, :] = np.nan
        cf_above680[:, ~KEEP_LAT, :] = np.nan
        cf_above560[:, ~KEEP_LAT, :] = np.nan
        clt[:, ~KEEP_LAT, :] = np.nan

        scale = np.float32(0.005)
        q = np.where(np.isfinite(cf_low3_7), np.clip(np.rint(cf_low3_7 / scale), 0, 65534), 65535).astype(np.uint16)

        out_path = os.path.join(OUT_DIR, "esacci_atsr_5deg.npz")
        np.savez_compressed(
            out_path,
            years=years, months=months,
            lat=TARGET_LAT, lon=TARGET_LON,
            plev_low3=np.array([900.0, 740.0, 620.0], dtype=np.float32),
            tau=np.array([0.15, 0.8, 2.45, 6.5, 16.2, 41.5, 100.0], dtype=np.float32),
            cf_low3_7_u16=q,
            cf_low3_7_scale=scale,
            cf_above680=cf_above680,
            cf_above560=cf_above560,
            clt=clt,
        )
        print(f"Saved {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB)", flush=True)
    finally:
        shutil.rmtree(RAW_DIR, ignore_errors=True)


if __name__ == "__main__":
    main()

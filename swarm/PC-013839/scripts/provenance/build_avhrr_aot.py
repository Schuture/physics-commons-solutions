#!/usr/bin/env python3
"""Download NOAA CDR AVHRR AOT monthly files (1982-01 to 2022-12, 492 months)
from public AWS S3, bin 0.1x0.1 deg ocean clear-sky AOT (0.65 um) onto the
5x5 deg Scott/Myers grid (exact 50x50 blocks), storing mean and log-mean.
Deletes each ~25 MB raw file immediately.
"""
import os, subprocess, urllib.request, re, time, shutil, tempfile
import numpy as np
import h5py

_HERE = os.path.dirname(os.path.abspath(__file__))
_SUB = os.path.dirname(os.path.dirname(_HERE))
OUT_DIR = os.environ.get("PC013839_DATA_DIR", os.path.join(_SUB, "data"))
WORK_DIR = os.environ.get("PC013839_WORK_DIR", os.path.join(tempfile.gettempdir(), "pc013839_aot"))
RAW_DIR = os.path.join(WORK_DIR, "raw")
CKPT_DIR = os.path.join(WORK_DIR, "ckpt")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(RAW_DIR, exist_ok=True)
os.makedirs(CKPT_DIR, exist_ok=True)

S3_BASE = "https://noaa-cdr-aerosol-optical-thickness-pds.s3.amazonaws.com"
url = f"{S3_BASE}/?list-type=2&prefix=data/monthly/AOT_AVHRR_v04r00_monthly-avg_&max-keys=1000"
xml = urllib.request.urlopen(url, timeout=30).read().decode("utf-8", "ignore")
keys = sorted(set(re.findall(r"<Key>([^<]+\.nc)</Key>", xml)))
print(f"Found {len(keys)} AVHRR-AOT monthly files: {keys[0]} .. {keys[-1]}", flush=True)

T = len(keys)
years = np.zeros(T, dtype=np.int32)
months = np.zeros(T, dtype=np.int32)
aot_mean = np.full((T, 36, 72), np.nan, dtype=np.float32)
lnaot_mean = np.full((T, 36, 72), np.nan, dtype=np.float32)

t0 = time.time()
for ti, key in enumerate(keys):
    m = re.search(r"monthly-avg_(\d{4})(\d{2})_", key)
    yr, mo = int(m.group(1)), int(m.group(2))
    years[ti] = yr
    months[ti] = mo
    ck = os.path.join(CKPT_DIR, f"{yr}_{mo:02d}.npz")
    if os.path.exists(ck):
        z = np.load(ck)
        aot_mean[ti] = z["m"]; lnaot_mean[ti] = z["lm"]
        continue
    tmp_p = os.path.join(RAW_DIR, "tmp.nc")
    for attempt in range(3):
        r = subprocess.run(["curl", "-sfL", "--max-time", "60", "-o", tmp_p, f"{S3_BASE}/{key}"])
        if r.returncode == 0 and os.path.exists(tmp_p) and os.path.getsize(tmp_p) > 100000:
            break
        time.sleep(1.5)
    else:
        print(f"WARN: failed {key}", flush=True)
        continue
    try:
        with h5py.File(tmp_p, "r") as f:
            lat = np.array(f["latitude"][:], dtype=np.float64)
            wlat = np.cos(np.deg2rad(lat)).reshape(36, 50, 1, 1)
            a = np.array(f["aot1"][0], dtype=np.float64)
    finally:
        if os.path.exists(tmp_p):
            os.remove(tmp_p)

    valid = np.isfinite(a) & (a > 0.001) & (a < 5.0)
    a_r = a.reshape(36, 50, 72, 50)
    v_r = valid.reshape(36, 50, 72, 50)
    cnt = v_r.sum(axis=(1, 3))
    w_b = np.where(v_r, wlat, 0.0)
    ws = w_b.sum(axis=(1, 3))
    ss = np.where(v_r, np.where(v_r, a_r, 0.0) * w_b, 0.0).sum(axis=(1, 3))
    good = (cnt >= 50) & (ws > 0)
    aot_mean[ti] = np.where(good, ss / np.where(good, ws, 1.0), np.nan).astype(np.float32)
    la_r = np.log(np.where(v_r, a_r, 1.0))
    lss = np.where(v_r, la_r * w_b, 0.0).sum(axis=(1, 3))
    lnaot_mean[ti] = np.where(good, lss / np.where(good, ws, 1.0), np.nan).astype(np.float32)
    np.savez_compressed(ck, m=aot_mean[ti], lm=lnaot_mean[ti])

    if (ti + 1) % 60 == 0 or ti == T - 1:
        print(f"AVHRR-AOT {ti+1}/{T} ({yr}-{mo:02d}) elapsed={time.time()-t0:.1f}s", flush=True)

out_path = os.path.join(OUT_DIR, "avhrr_aot_5deg.npz")
np.savez_compressed(
    out_path,
    years=years, months=months,
    lat=np.arange(-87.5, 90.0, 5.0),
    lon=np.arange(-177.5, 180.0, 5.0),
    aot_mean=aot_mean, lnaot_mean=lnaot_mean,
)
print(f"Saved {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB)", flush=True)
shutil.rmtree(WORK_DIR, ignore_errors=True)

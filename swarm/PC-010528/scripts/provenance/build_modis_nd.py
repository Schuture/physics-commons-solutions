#!/usr/bin/env python3
"""Download and bin Gryspeerdt et al. (2022) MODIS daily Nd (CEDA archive)
for 2003-2020 (18 years) onto the 5x5 deg Scott/Myers grid, with per-year
checkpoints so restarts never lose work. Uses 4 days/month Aqua (days 4,11,19,26)
with split halves (h1=[4,19], h2=[11,26]) for direct sampling-error EIV,
plus 2 days/month Terra (days 4,19) for cross-satellite verification.
"""
import os, subprocess, time, calendar, tempfile, shutil
import numpy as np
import h5py

_HERE = os.path.dirname(os.path.abspath(__file__))
_SUB = os.path.dirname(os.path.dirname(_HERE))
OUT_DIR = os.path.join(_SUB, "data")
RAW_DIR = tempfile.mkdtemp(prefix="pc010528_nd_")
CKPT_DIR = os.path.join(RAW_DIR, "nd_ckpt")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(CKPT_DIR, exist_ok=True)

BASE = "https://dap.ceda.ac.uk/badc/deposited2022/modis_cdnc_sampling_gridded/data"
VARS = ["Nd_G18_37", "Nd_BR17_37", "Nd_Z18_37", "Nd_Q06_37", "Nd_all_37"]
SAMPLE_DAYS = [4, 11, 19, 26]

def fetch_and_bin_day(yr, doy, sat="A"):
    url = f"{BASE}/{yr}/modis_nd.{yr}.{doy:03d}.{sat}.v1.nc"
    tmp_p = f"{RAW_DIR}/tmp_{sat}.nc"
    for attempt in range(4):
        r = subprocess.run(["curl", "-sfL", "--max-time", "45", "-o", tmp_p, url])
        if r.returncode == 0 and os.path.exists(tmp_p) and os.path.getsize(tmp_p) > 500000:
            break
        time.sleep(1.5 * (attempt + 1))
    else:
        return None
    res = {}
    try:
        with h5py.File(tmp_p, "r") as f:
            lat = np.array(f["lat"][:], dtype=np.float64)
            lon = np.array(f["lon"][:], dtype=np.float64)
            flip_lat = lat[0] > lat[-1]
            if flip_lat: lat = lat[::-1]
            wlat = np.cos(np.deg2rad(lat)).reshape(36, 5, 1, 1)
            for v in VARS:
                arr = np.array(f[v][0], dtype=np.float64).T  # (lat, lon)
                # Note: Gryspeerdt et al. (2022) stores lat inverted relative to f['lat'] coord
                # (verified via Jan/Jul solar-zenith mask & r(Nd, land)=+0.778 at shift=0 after flip!)
                arr = arr[::-1, :]
                if lon[0] >= 0.0: arr = np.roll(arr, 180, axis=1)
                valid = np.isfinite(arr) & (arr > 1.0) & (arr < 2000.0)
                a_r = arr.reshape(36, 5, 72, 5)
                v_r = valid.reshape(36, 5, 72, 5)
                wb = np.where(v_r, wlat, 0.0)
                ws = wb.sum(axis=(1, 3))
                ss = np.where(v_r, np.where(v_r, a_r, 0.0) * wb, 0.0).sum(axis=(1, 3))
                ls = np.where(v_r, np.log(np.where(v_r, a_r, 1.0)) * wb, 0.0).sum(axis=(1, 3))
                res[v] = (ss, ls, ws)
    finally:
        if os.path.exists(tmp_p):
            os.remove(tmp_p)
    return res

def doy_of_month_days(yr, mo, days):
    ndays = calendar.monthrange(yr, mo)[1]
    d0 = sum(calendar.monthrange(yr, m)[1] for m in range(1, mo))
    return [d0 + d for d in days if d <= ndays]

y_list = list(range(2003, 2021))
t0 = time.time()
for yr in y_list:
    ck = f"{CKPT_DIR}/nd_{yr}.npz"
    if os.path.exists(ck):
        print(f"SKIP {yr} (cached)", flush=True)
        continue
    ysave = {}
    for v in VARS:
        ysave[f"{v}_A"] = np.full((12, 36, 72), np.nan, dtype=np.float32)
        ysave[f"ln{v}_A"] = np.full((12, 36, 72), np.nan, dtype=np.float32)
    ysave["Nd_G18_37_A_h1"] = np.full((12, 36, 72), np.nan, dtype=np.float32)
    ysave["Nd_G18_37_A_h2"] = np.full((12, 36, 72), np.nan, dtype=np.float32)
    ysave["Nd_G18_37_T"] = np.full((12, 36, 72), np.nan, dtype=np.float32)
    ysave["lnNd_G18_37_T"] = np.full((12, 36, 72), np.nan, dtype=np.float32)
    for mo in range(1, 13):
        doys = doy_of_month_days(yr, mo, SAMPLE_DAYS)
        acc = {v: [np.zeros((36, 72)), np.zeros((36, 72)), np.zeros((36, 72))] for v in VARS}
        h1 = [np.zeros((36, 72)), np.zeros((36, 72))]
        h2 = [np.zeros((36, 72)), np.zeros((36, 72))]
        for di, doy in enumerate(doys):
            res = fetch_and_bin_day(yr, doy, "A")
            if res is None: continue
            for v in VARS:
                acc[v][0] += res[v][0]; acc[v][1] += res[v][1]; acc[v][2] += res[v][2]
            if di in (0, 2):
                h1[0] += res["Nd_G18_37"][0]; h1[1] += res["Nd_G18_37"][2]
            else:
                h2[0] += res["Nd_G18_37"][0]; h2[1] += res["Nd_G18_37"][2]
        for v in VARS:
            ss, ls, ws = acc[v]
            ysave[f"{v}_A"][mo-1] = np.where(ws > 0, ss / np.where(ws > 0, ws, 1.0), np.nan).astype(np.float32)
            ysave[f"ln{v}_A"][mo-1] = np.where(ws > 0, ls / np.where(ws > 0, ws, 1.0), np.nan).astype(np.float32)
        ysave["Nd_G18_37_A_h1"][mo-1] = np.where(h1[1] > 0, h1[0] / np.where(h1[1] > 0, h1[1], 1.0), np.nan).astype(np.float32)
        ysave["Nd_G18_37_A_h2"][mo-1] = np.where(h2[1] > 0, h2[0] / np.where(h2[1] > 0, h2[1], 1.0), np.nan).astype(np.float32)
        t_acc = [np.zeros((36, 72)), np.zeros((36, 72)), np.zeros((36, 72))]
        for doy in doy_of_month_days(yr, mo, [4, 19]):
            res = fetch_and_bin_day(yr, doy, "T")
            if res is None: continue
            t_acc[0] += res["Nd_G18_37"][0]; t_acc[1] += res["Nd_G18_37"][1]; t_acc[2] += res["Nd_G18_37"][2]
        ysave["Nd_G18_37_T"][mo-1] = np.where(t_acc[2] > 0, t_acc[0] / np.where(t_acc[2] > 0, t_acc[2], 1.0), np.nan).astype(np.float32)
        ysave["lnNd_G18_37_T"][mo-1] = np.where(t_acc[2] > 0, t_acc[1] / np.where(t_acc[2] > 0, t_acc[2], 1.0), np.nan).astype(np.float32)
    np.savez_compressed(ck, **ysave)
    print(f"MODIS-Nd {yr} saved ({time.time()-t0:.1f}s)", flush=True)

# Merge all years
keys_data = list(np.load(f"{CKPT_DIR}/nd_2003.npz").keys())
merged = {k: np.concatenate([np.load(f"{CKPT_DIR}/nd_{yr}.npz")[k] for yr in y_list], axis=0) for k in keys_data}
merged["years"] = np.repeat(np.array(y_list, dtype=np.int32), 12)
merged["months"] = np.tile(np.arange(1, 13, dtype=np.int32), len(y_list))
merged["sample_days"] = np.array(SAMPLE_DAYS)
merged["lat"] = np.arange(-87.5, 90.0, 5.0)
merged["lon"] = np.arange(-177.5, 180.0, 5.0)
out_path = os.path.join(OUT_DIR, "modis_nd_5deg.npz")
keep_lat = np.abs(merged["lat"]) <= 65.0
for k in ("lnNd_G18_37_A", "Nd_G18_37_A"):
    merged[k][:, ~keep_lat, :] = np.nan
np.savez_compressed(
    out_path,
    years=merged["years"], months=merged["months"],
    lat=merged["lat"], lon=merged["lon"],
    lnNd_G18_37_A=merged["lnNd_G18_37_A"],
    Nd_G18_37_A=merged["Nd_G18_37_A"],
)
shutil.rmtree(RAW_DIR, ignore_errors=True)
print(f"Saved {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB)", flush=True)

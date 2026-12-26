#!/usr/bin/env python3
"""Download NOAA CDR ISCCP-Basic HGM monthly files (1983-07 to 2017-06) from
public AWS S3 and bin 1x1 deg cloud-type histograms (3 levels x 3 tau x 2 phase)
to the Scott/Myers 5x5 deg grid (lat -87.5..87.5, lon -177.5..177.5).
Each raw 4 MB file is deleted immediately after extraction.
Also computes 1x1 -> 2.5x2.5? No, stores exact 5x5 deg 3x3 liquid/ice fractions,
mean tau per (level, tau), cldamt, cldamt_irtypes, pc, tc, wp, n_day.
"""
import os, subprocess, urllib.request, re, time
import numpy as np
import h5py

OUT_DIR = ".tmp/cloud-obs/data"
RAW_DIR = ".tmp/cloud-obs/raw_isccp"
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(RAW_DIR, exist_ok=True)

S3_BASE = "https://noaa-cdr-cloud-properties-isccp-pds.s3.amazonaws.com"

# List all HGM keys via S3 ListObjectsV2 pagination
keys = []
token = None
while True:
    url = f"{S3_BASE}/?list-type=2&prefix=data/isccp-basic/hgm/&max-keys=1000"
    if token:
        from urllib.parse import quote
        url += "&continuation-token=" + quote(token, safe="")
    xml = urllib.request.urlopen(url, timeout=30).read().decode("utf-8", "ignore")
    keys.extend(re.findall(r"<Key>([^<]+\.nc)</Key>", xml))
    m_trunc = re.search(r"<IsTruncated>true</IsTruncated>", xml)
    m_tok = re.search(r"<NextContinuationToken>([^<]+)</NextContinuationToken>", xml)
    if m_trunc and m_tok:
        token = m_tok.group(1)
    else:
        break

keys = sorted(set(keys))
print(f"Found {len(keys)} ISCCP-HGM monthly files: {keys[0]} .. {keys[-1]}", flush=True)

def unpack(ds):
    arr = np.array(ds[0], dtype=np.float64)
    attrs = ds.attrs
    vmin = float(np.atleast_1d(attrs.get("valid_min", -1e9))[0])
    vmax = float(np.atleast_1d(attrs.get("valid_max", 1e9))[0])
    fv = attrs.get("_FillValue", None)
    bad = (arr < vmin) | (arr > vmax)
    if fv is not None:
        bad |= (arr == float(np.atleast_1d(fv)[0]))
    sf = float(np.atleast_1d(attrs.get("scale_factor", 1.0))[0])
    ao = float(np.atleast_1d(attrs.get("add_offset", 0.0))[0])
    arr = arr * sf + ao
    arr[bad] = np.nan
    return arr

# Target 5x5 grid: lat -87.5..87.5 (36), lon -177.5..177.5 (72)
# ISCCP HGM native: lat -89.5..89.5 (180), lon 0.5..359.5 (360)
# Exact 5x5 blocks! Shift lon 0..360 -> -180..180 by roll(180).
def area_bin_5deg(arr_2d, wlat_1d):
    """arr_2d: (..., 180, 360) sorted lat -89.5..89.5, lon -179.5..179.5."""
    lead = arr_2d.shape[:-2]
    x = arr_2d.reshape(*lead, 36, 5, 72, 5)
    w = wlat_1d.reshape(36, 5, 1, 1)
    # reshape w to (..., 36, 5, 72, 5)
    w_b = np.broadcast_to(w, (36, 5, 72, 5))
    valid = np.isfinite(x)
    ws = np.where(valid, w_b, 0.0).sum(axis=(-3, -1))
    ss = np.where(valid, np.where(valid, x, 0.0) * w_b, 0.0).sum(axis=(-3, -1))
    return np.where(ws > 0, ss / np.where(ws > 0, ws, 1.0), np.nan)

T = len(keys)
years = np.zeros(T, dtype=np.int32)
months = np.zeros(T, dtype=np.int32)
# Store 3 levels (low, mid, high) x 3 tau (thin, med, thick) summed over liquid+ice, plus liquid fraction!
cf_3x3 = np.full((T, 3, 3, 36, 72), np.nan, dtype=np.float32)       # % total (liq+ice)
cf_liq_3x3 = np.full((T, 3, 3, 36, 72), np.nan, dtype=np.float32)   # % liquid
tau_3x3 = np.full((T, 3, 3, 36, 72), np.nan, dtype=np.float32)      # cloud-amt-weighted tau
cldamt = np.full((T, 36, 72), np.nan, dtype=np.float32)
cldamt_ir = np.full((T, 3, 36, 72), np.nan, dtype=np.float32)       # 3 levels IR (day+night)
pc_low = np.full((T, 36, 72), np.nan, dtype=np.float32)
pc_all = np.full((T, 36, 72), np.nan, dtype=np.float32)
tau_all = np.full((T, 36, 72), np.nan, dtype=np.float32)
wp_all = np.full((T, 36, 72), np.nan, dtype=np.float32)
tc_all = np.full((T, 36, 72), np.nan, dtype=np.float32)

t0 = time.time()
for ti, key in enumerate(keys):
    m = re.search(r"\.(\d{4})\.(\d{2})\.", key)
    yr, mo = int(m.group(1)), int(m.group(2))
    years[ti] = yr
    months[ti] = mo
    tmp_p = f"{RAW_DIR}/tmp.nc"
    for attempt in range(3):
        r = subprocess.run(["curl", "-sfL", "--max-time", "40", "-o", tmp_p, f"{S3_BASE}/{key}"])
        if r.returncode == 0 and os.path.exists(tmp_p) and os.path.getsize(tmp_p) > 50000:
            break
        time.sleep(1.5)
    else:
        print(f"WARN: failed {key}", flush=True)
        continue
    try:
        with h5py.File(tmp_p, "r") as f:
            lat = np.array(f["lat"][:], dtype=np.float64)
            wlat = np.cos(np.deg2rad(lat))
            # roll lon from [0.5..359.5] to [-179.5..179.5]
            ct = np.roll(unpack(f["cldamt_types"]), 180, axis=-1)   # (18, 180, 360)
            tt = np.roll(unpack(f["tau_types"]), 180, axis=-1)      # (18, 180, 360)
            ca = np.roll(unpack(f["cldamt"]), 180, axis=-1)         # (180, 360)
            cir = np.roll(unpack(f["cldamt_irtypes"]), 180, axis=-1)# (3, 180, 360)
            pc = np.roll(unpack(f["pc"]), 180, axis=-1)
            ta = np.roll(unpack(f["tau"]), 180, axis=-1)
            wp = np.roll(unpack(f["wp"]), 180, axis=-1)
            tc = np.roll(unpack(f["tc"]), 180, axis=-1)
    finally:
        if os.path.exists(tmp_p):
            os.remove(tmp_p)

    # Reshape 18 types: [level(0=low,1=mid,2=high), phase(0=liq,1=ice), tau(0=thin,1=med,2=thick)]
    # Verified from cloud_type_label: 0..2 low liq, 3..5 low ice, 6..8 mid liq, 9..11 mid ice, 12..14 high liq, 15..17 high ice
    ct_r = ct.reshape(3, 2, 3, 180, 360)
    tt_r = tt.reshape(3, 2, 3, 180, 360)
    # Sum liq + ice where at least one is finite (if both nan -> nan)
    liq = ct_r[:, 0]
    ice = ct_r[:, 1]
    both_nan = (~np.isfinite(liq)) & (~np.isfinite(ice))
    tot = np.where(both_nan, np.nan, np.where(np.isfinite(liq), liq, 0.0) + np.where(np.isfinite(ice), ice, 0.0))
    # Weighted mean tau across liq+ice
    w_liq = np.where(np.isfinite(liq) & np.isfinite(tt_r[:, 0]) & (liq > 0), liq, 0.0)
    w_ice = np.where(np.isfinite(ice) & np.isfinite(tt_r[:, 1]) & (ice > 0), ice, 0.0)
    t_num = w_liq * np.where(w_liq > 0, tt_r[:, 0], 0.0) + w_ice * np.where(w_ice > 0, tt_r[:, 1], 0.0)
    t_den = w_liq + w_ice
    tau_comb = np.where(t_den > 0, t_num / np.where(t_den > 0, t_den, 1.0), np.nan)
    # Area-weighted 5x5 binning (tau weighted by cloud amt * cos(lat)!)
    cf_3x3[ti] = area_bin_5deg(tot, wlat).astype(np.float32)
    cf_liq_3x3[ti] = area_bin_5deg(liq, wlat).astype(np.float32)
    # Cloud-amt-weighted tau binning
    w_c = np.where(np.isfinite(tot) & np.isfinite(tau_comb) & (tot > 0), tot, 0.0)
    w_ct = w_c * np.where(w_c > 0, tau_comb, 0.0)
    num5 = area_bin_5deg(w_ct, wlat)
    den5 = area_bin_5deg(w_c, wlat)
    tau_3x3[ti] = np.where(den5 > 0, num5 / np.where(den5 > 0, den5, 1.0), np.nan).astype(np.float32)
    cldamt[ti] = area_bin_5deg(ca, wlat).astype(np.float32)
    cldamt_ir[ti] = area_bin_5deg(cir, wlat).astype(np.float32)
    pc_all[ti] = area_bin_5deg(pc, wlat).astype(np.float32)
    tau_all[ti] = area_bin_5deg(ta, wlat).astype(np.float32)
    wp_all[ti] = area_bin_5deg(wp, wlat).astype(np.float32)
    tc_all[ti] = area_bin_5deg(tc, wlat).astype(np.float32)

    if (ti + 1) % 60 == 0 or ti == T - 1:
        print(f"ISCCP {ti+1}/{T} ({yr}-{mo:02d}) elapsed={time.time()-t0:.1f}s", flush=True)

out_path = f"{OUT_DIR}/isccp_hgm_5deg.npz"
np.savez_compressed(
    out_path,
    years=years, months=months,
    lat=np.arange(-87.5, 90.0, 5.0),
    lon=np.arange(-177.5, 180.0, 5.0),
    cf_3x3=cf_3x3, cf_liq_3x3=cf_liq_3x3, tau_3x3=tau_3x3,
    cldamt=cldamt, cldamt_ir=cldamt_ir,
    pc_all=pc_all, tau_all=tau_all, wp_all=wp_all, tc_all=tc_all,
)
print(f"Saved {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB)", flush=True)

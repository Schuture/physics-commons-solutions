#!/usr/bin/env python3
"""Download NOAA CDR ISCCP-Basic HGM monthly files (1983-07 to 2017-06) from
public AWS S3 and bin 1x1 deg cloud-type histograms (3 levels x 3 tau)
to the Scott/Myers 5x5 deg grid (lat -87.5..87.5, lon -177.5..177.5),
writing directly to data/isccp_hgm_5deg.npz (|lat| <= 65 retained for
compactness, preserving exact 36x72 indexing).
Also saves IR-only low/mid/high cloud amounts (cldamt_ir), observation counts
(n_obs, n_day), and active satellite constellation codes (satcodes, satids)
for satellite-artifact diagnostics.
"""
import os, subprocess, urllib.request, re, time, tempfile, shutil
import numpy as np
import h5py

_HERE = os.path.dirname(os.path.abspath(__file__))
_SUB = os.path.dirname(os.path.dirname(_HERE))
OUT_DIR = os.path.join(_SUB, "data")
os.makedirs(OUT_DIR, exist_ok=True)
RAW_DIR = tempfile.mkdtemp(prefix="pc010528_isccp_")

S3_BASE = "https://noaa-cdr-cloud-properties-isccp-pds.s3.amazonaws.com"
TARGET_LAT = np.arange(-87.5, 90.0, 5.0)
TARGET_LON = np.arange(-177.5, 180.0, 5.0)
KEEP_LAT = np.abs(TARGET_LAT) <= 65.0


def unpack(ds):
    arr = np.array(ds[0], dtype=np.float64)
    attrs = ds.attrs
    vmin = float(np.atleast_1d(attrs.get("valid_min", -1e9))[0])
    vmax = float(np.atleast_1d(attrs.get("valid_max", 1e9))[0])
    fv = attrs.get("_FillValue", None)
    bad = (arr < vmin) | (arr > vmax)
    if fv is not None:
        bad |= arr == float(np.atleast_1d(fv)[0])
    sf = float(np.atleast_1d(attrs.get("scale_factor", 1.0))[0])
    ao = float(np.atleast_1d(attrs.get("add_offset", 0.0))[0])
    arr = arr * sf + ao
    arr[bad] = np.nan
    return arr


def area_bin_5deg(arr_2d, wlat_1d):
    """arr_2d: (..., 180, 360) sorted lat -89.5..89.5, lon -179.5..179.5."""
    lead = arr_2d.shape[:-2]
    x = arr_2d.reshape(*lead, 36, 5, 72, 5)
    w = wlat_1d.reshape(36, 5, 1, 1)
    w_b = np.broadcast_to(w, (36, 5, 72, 5))
    valid = np.isfinite(x)
    ws = np.where(valid, w_b, 0.0).sum(axis=(-3, -1))
    ss = np.where(valid, np.where(valid, x, 0.0) * w_b, 0.0).sum(axis=(-3, -1))
    return np.where(ws > 0, ss / np.where(ws > 0, ws, 1.0), np.nan)


def main():
    try:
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

        T = len(keys)
        years = np.zeros(T, dtype=np.int32)
        months = np.zeros(T, dtype=np.int32)
        cf_3x3 = np.full((T, 3, 3, 36, 72), np.nan, dtype=np.float32)
        tau_3x3 = np.full((T, 3, 3, 36, 72), np.nan, dtype=np.float32)
        cldamt = np.full((T, 36, 72), np.nan, dtype=np.float32)
        cldamt_ir = np.full((T, 3, 36, 72), np.nan, dtype=np.float32)
        n_obs = np.full((T, 36, 72), np.nan, dtype=np.float32)
        n_day = np.full((T, 36, 72), np.nan, dtype=np.float32)
        satcodes = np.zeros((T, 12), dtype=np.int16)
        satids = np.full((T, 12), "", dtype="U4")

        t0 = time.time()
        for ti, key in enumerate(keys):
            m = re.search(r"\.(\d{4})\.(\d{2})\.", key)
            yr, mo = int(m.group(1)), int(m.group(2))
            years[ti] = yr
            months[ti] = mo
            tmp_p = os.path.join(RAW_DIR, "tmp.nc")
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
                    ct = np.roll(unpack(f["cldamt_types"]), 180, axis=-1)
                    tt = np.roll(unpack(f["tau_types"]), 180, axis=-1)
                    ca = np.roll(unpack(f["cldamt"]), 180, axis=-1)
                    cir = np.roll(unpack(f["cldamt_irtypes"]), 180, axis=-1)
                    nobs = np.roll(unpack(f["n_obs"]), 180, axis=-1)
                    nday = np.roll(unpack(f["n_day"]), 180, axis=-1)
                    sc = np.array(f["satcodes"][:], dtype=np.int16)
                    satcodes[ti, : len(sc)] = sc
                    si = np.array(f["satids"][:])
                    for k_s in range(min(12, si.shape[0])):
                        satids[ti, k_s] = b"".join(si[k_s]).decode("ascii", "ignore").strip()
            finally:
                if os.path.exists(tmp_p):
                    os.remove(tmp_p)

            ct_r = ct.reshape(3, 2, 3, 180, 360)
            tt_r = tt.reshape(3, 2, 3, 180, 360)
            liq = ct_r[:, 0]
            ice = ct_r[:, 1]
            both_nan = (~np.isfinite(liq)) & (~np.isfinite(ice))
            tot = np.where(both_nan, np.nan, np.where(np.isfinite(liq), liq, 0.0) + np.where(np.isfinite(ice), ice, 0.0))
            w_liq = np.where(np.isfinite(liq) & np.isfinite(tt_r[:, 0]) & (liq > 0), liq, 0.0)
            w_ice = np.where(np.isfinite(ice) & np.isfinite(tt_r[:, 1]) & (ice > 0), ice, 0.0)
            t_num = w_liq * np.where(w_liq > 0, tt_r[:, 0], 0.0) + w_ice * np.where(w_ice > 0, tt_r[:, 1], 0.0)
            t_den = w_liq + w_ice
            tau_comb = np.where(t_den > 0, t_num / np.where(t_den > 0, t_den, 1.0), np.nan)

            cf_3x3[ti] = area_bin_5deg(tot, wlat).astype(np.float32)
            w_c = np.where(np.isfinite(tot) & np.isfinite(tau_comb) & (tot > 0), tot, 0.0)
            w_ct = w_c * np.where(w_c > 0, tau_comb, 0.0)
            num5 = area_bin_5deg(w_ct, wlat)
            den5 = area_bin_5deg(w_c, wlat)
            tau_3x3[ti] = np.where(den5 > 0, num5 / np.where(den5 > 0, den5, 1.0), np.nan).astype(np.float32)
            cldamt[ti] = area_bin_5deg(ca, wlat).astype(np.float32)
            cldamt_ir[ti] = area_bin_5deg(cir, wlat).astype(np.float32)
            n_obs[ti] = area_bin_5deg(nobs, wlat).astype(np.float32)
            n_day[ti] = area_bin_5deg(nday, wlat).astype(np.float32)

            if (ti + 1) % 60 == 0 or ti == T - 1:
                print(f"ISCCP {ti+1}/{T} ({yr}-{mo:02d}) elapsed={time.time()-t0:.1f}s", flush=True)

        # Retain |lat| <= 65 for compact distribution while preserving exact 36x72 indexing
        for arr in (cf_3x3, tau_3x3, cldamt, cldamt_ir, n_obs, n_day):
            arr[..., ~KEEP_LAT, :] = np.nan

        out_path = os.path.join(OUT_DIR, "isccp_hgm_5deg.npz")
        np.savez_compressed(
            out_path,
            years=years, months=months,
            lat=TARGET_LAT, lon=TARGET_LON,
            cf_3x3=cf_3x3, tau_3x3=tau_3x3,
            cldamt=cldamt, cldamt_ir=cldamt_ir,
            n_obs=n_obs, n_day=n_day,
            satcodes=satcodes, satids=satids,
        )
        print(f"Saved {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB)", flush=True)
    finally:
        shutil.rmtree(RAW_DIR, ignore_errors=True)


if __name__ == "__main__":
    main()

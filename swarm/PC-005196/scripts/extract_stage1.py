#!/usr/bin/env python3
"""Stage 1 streaming extractor for UKESM1.2 TerraFIRMA overshoot ensemble:
Downloads Omon/msftyz, Amon/tas, Omon/soga, Omon/thetaoga, Omon/tosga one file
at a time, extracts compact annual-mean diagnostics (+ decadal streamfunction
slices), records URL/bytes/SHA256 in manifest.json, and deletes each raw .nc file.
"""
import argparse
import hashlib
import json
import os
import re
import ssl
import time
import urllib.request
import warnings
import numpy as np
import h5py

BASE = "https://gws-access.jasmin.ac.uk/public/ukesm/TerraFIRMA/"
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_OUT_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "data", "stage1"))
CACHE_DIR = os.path.join(SCRIPT_DIR, ".cache_stage1")

EXPS = [
    ("esm-piControl", "r1i1p1f1"),
    ("esm-hist", "r1i1p1f1"),
    ("esm-up2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl3p0", "r1i1p1f1"),
    ("esm-up2p0-gwl4p0", "r1i1p1f1"),
    ("esm-up2p0-gwl5p0", "r1i1p1f1"),
    ("esm-up2p0-gwl6p0", "r1i1p1f1"),
    ("esm-up2p0-gwl2p0-50y-dn1p0", "r1i1p1f1"),
    ("esm-up2p0-gwl2p0-50y-dn2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl3p0-50y-dn2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl4p0-50y-dn1p0", "r1i1p1f1"),
    ("esm-up2p0-gwl4p0-50y-dn2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0", "r1i1p1f1"),
]

CTX = ssl.create_default_context()
RHO0_SV = 1026.0 * 1e6  # kg/s -> Sv (matches CMOR original_name SEAWATER_DENSITY=1026.)


def http_get_text(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=20, context=CTX) as r:
        return r.read().decode("utf-8", "replace")


def list_var_files(exp, ens, tbl, var):
    gurl = f"{BASE}{exp}/{ens}/{tbl}/{var}/"
    try:
        gb = http_get_text(gurl)
    except Exception:
        return []
    grids = [g for g in re.findall(r'href="(g[nmr]z?)/"', gb)]
    if not grids:
        return []
    gr = grids[0]
    vb = http_get_text(f"{gurl}{gr}/")
    vers = sorted(set(re.findall(r'href="(v\d+)/"', vb)))
    if not vers:
        return []
    furl = f"{gurl}{gr}/{vers[-1]}/"
    fb = http_get_text(furl)
    files = sorted(set(re.findall(r'href="([^"]+\.nc)"', fb)))
    return [furl + fn for fn in files]


def download_with_hash(url, dst):
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            h = hashlib.sha256()
            nbytes = 0
            with urllib.request.urlopen(req, timeout=60, context=CTX) as r, open(dst, "wb") as fp:
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk:
                        break
                    fp.write(chunk)
                    h.update(chunk)
                    nbytes += len(chunk)
            return nbytes, h.hexdigest()
        except Exception as e:
            if attempt == 2:
                raise
            print(f"    retry {attempt+1} for {url}: {e}", flush=True)
            time.sleep(2)


def time_to_years_360day(tvals, units_str):
    m = re.search(r"days since (\d{4})-(\d{2})-(\d{2})", units_str)
    y0 = int(m.group(1))
    m0 = int(m.group(2))
    d0 = int(m.group(3))
    return y0 + (m0 - 1) / 12.0 + (d0 - 1) / 360.0 + tvals / 360.0


def extract_msftyz_file(path):
    with h5py.File(path, "r") as f:
        t = np.array(f["time"], dtype=np.float64)
        u = f["time"].attrs.get("units", b"days since 1850-01-01")
        if isinstance(u, bytes):
            u = u.decode()
        tyr = time_to_years_360day(t, u)
        yrs_int = np.floor(tyr + 1e-6).astype(int)
        lev = np.array(f["lev"], dtype=np.float64)
        rlat = np.array(f["rlat"], dtype=np.float64)
        sectors = [b"".join(row).decode().strip() for row in f["sector"][:]]
        i_atl = sectors.index("atlantic_arctic_ocean")
        i_glo = sectors.index("global_ocean")
        i_ip = sectors.index("indian_pacific_ocean")

        ms = f["msftyz"]
        # Read year by year to keep RAM low
        unique_yrs = np.unique(yrs_int)
        ny = len(unique_yrs)

        # Precompute masks
        m_z1000 = lev >= 1000.0
        m_z1500 = lev >= 1500.0
        m_z2000 = lev >= 2000.0
        m_z2500 = lev >= 2500.0
        m_z3000 = lev >= 3000.0
        m_z500 = lev >= 500.0
        m_z_up = (lev >= 100.0) & (lev <= 2500.0)

        m_80_60 = (rlat >= -80.0) & (rlat <= -60.0)
        m_75_55 = (rlat >= -75.0) & (rlat <= -55.0)
        m_70_50 = (rlat >= -70.0) & (rlat <= -50.0)
        m_60_40 = (rlat >= -60.0) & (rlat <= -40.0)
        m_50_30 = (rlat >= -50.0) & (rlat <= -30.0)
        m_30_0 = (rlat >= -30.0) & (rlat <= 0.0)
        m_65_40 = (rlat >= -65.0) & (rlat <= -40.0)
        m_0_60N = (rlat >= 0.0) & (rlat <= 60.0)
        m_20_60N = (rlat >= 20.0) & (rlat <= 60.0)

        il_65S = int(np.argmin(np.abs(rlat - (-65.0))))
        il_60S = int(np.argmin(np.abs(rlat - (-60.0))))
        il_50S = int(np.argmin(np.abs(rlat - (-50.0))))
        il_40S = int(np.argmin(np.abs(rlat - (-40.0))))
        il_32S = int(np.argmin(np.abs(rlat - (-32.0))))
        il_30S = int(np.argmin(np.abs(rlat - (-30.0))))
        il_26N = int(np.argmin(np.abs(rlat - 26.5)))

        # Approximate cell area in (lev, rlat) space (m * deg -> weighted by cos(rlat))
        dlev = np.gradient(lev)
        drlat = np.gradient(rlat) * np.cos(np.deg2rad(rlat))
        darea_zl = np.outer(dlev, drlat)  # proportional to meridian-section area

        def safe_min(a):
            return float(np.nanmin(a)) if np.any(np.isfinite(a)) else np.nan

        def safe_max(a):
            return float(np.nanmax(a)) if np.any(np.isfinite(a)) else np.nan

        keys = [
            "glo_aabw_80_60_z1000", "glo_aabw_80_60_z1500", "glo_aabw_80_60_z2000",
            "glo_aabw_75_55_z2000", "glo_aabw_70_50_z2000", "glo_aabw_60_40_z2000",
            "glo_aabw_50_30_z2000", "glo_aabw_50_30_z2500", "glo_aabw_50_30_z3000",
            "glo_aabw_30_0_z2000", "glo_aabw_30_0_z2500", "glo_aabw_30_0_z3000",
            "glo_aabw_30S_z2000", "glo_aabw_32S_z2000", "glo_aabw_32S_z2500",
            "glo_aabw_40S_z2000", "glo_aabw_40S_z2500", "glo_aabw_50S_z2000",
            "glo_aabw_60S_z1500", "glo_aabw_65S_z1000",
            "glo_aabw_60_30_z2000_min_int",  # area-weighted negative cell integral
            "glo_aabw_area_lt_neg2", "glo_aabw_area_lt_neg4", "glo_aabw_area_lt_neg6",
            "glo_deacon_65_40_up",
            "atl_aabw_50_30_z2500", "atl_aabw_30_0_z2500", "atl_aabw_30S_z2500",
            "ip_aabw_50_30_z2500", "ip_aabw_30_0_z2500", "ip_aabw_30S_z2500",
            "amoc_26p5N_z500", "amoc_20_60N_z500", "amoc_0_60N_z500",
            "glo_aabw_80_60_z1500_jja", "glo_aabw_30S_z2000_jja",
        ]
        out = {k: np.full(ny, np.nan) for k in keys}
        years = np.zeros(ny, dtype=int)
        prof_30S = np.full((ny, len(lev)), np.nan, dtype=np.float32)
        prof_40S = np.full((ny, len(lev)), np.nan, dtype=np.float32)
        amoc_26N = np.full((ny, len(lev)), np.nan, dtype=np.float32)
        glo_z3000 = np.full((ny, len(rlat)), np.nan, dtype=np.float32)
        iz3000 = int(np.argmin(np.abs(lev - 3000.0)))

        # Also decadal-bin snapshots (sum & count) for full 2D global/atl/ip
        dec_dict = {}

        for idx_y, y in enumerate(unique_yrs):
            sel = np.where(yrs_int == y)[0]
            years[idx_y] = int(y)
            arr = np.array(ms[sel, :, :, :], dtype=np.float32)
            arr[np.abs(arr) > 1e18] = np.nan
            arr /= RHO0_SV  # Sv
            # Require at least 12 months for full annual mean (still average what's there, flag count)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                ann = np.nanmean(arr, axis=0)
            glo = ann[i_glo]
            atl = ann[i_atl]
            ip = ann[i_ip]

            out["glo_aabw_80_60_z1000"][idx_y] = safe_min(glo[np.ix_(m_z1000, m_80_60)])
            out["glo_aabw_80_60_z1500"][idx_y] = safe_min(glo[np.ix_(m_z1500, m_80_60)])
            out["glo_aabw_80_60_z2000"][idx_y] = safe_min(glo[np.ix_(m_z2000, m_80_60)])
            out["glo_aabw_75_55_z2000"][idx_y] = safe_min(glo[np.ix_(m_z2000, m_75_55)])
            out["glo_aabw_70_50_z2000"][idx_y] = safe_min(glo[np.ix_(m_z2000, m_70_50)])
            out["glo_aabw_60_40_z2000"][idx_y] = safe_min(glo[np.ix_(m_z2000, m_60_40)])
            out["glo_aabw_50_30_z2000"][idx_y] = safe_min(glo[np.ix_(m_z2000, m_50_30)])
            out["glo_aabw_50_30_z2500"][idx_y] = safe_min(glo[np.ix_(m_z2500, m_50_30)])
            out["glo_aabw_50_30_z3000"][idx_y] = safe_min(glo[np.ix_(m_z3000, m_50_30)])
            out["glo_aabw_30_0_z2000"][idx_y] = safe_min(glo[np.ix_(m_z2000, m_30_0)])
            out["glo_aabw_30_0_z2500"][idx_y] = safe_min(glo[np.ix_(m_z2500, m_30_0)])
            out["glo_aabw_30_0_z3000"][idx_y] = safe_min(glo[np.ix_(m_z3000, m_30_0)])
            out["glo_aabw_30S_z2000"][idx_y] = safe_min(glo[m_z2000, il_30S])
            out["glo_aabw_32S_z2000"][idx_y] = safe_min(glo[m_z2000, il_32S])
            out["glo_aabw_32S_z2500"][idx_y] = safe_min(glo[m_z2500, il_32S])
            out["glo_aabw_40S_z2000"][idx_y] = safe_min(glo[m_z2000, il_40S])
            out["glo_aabw_40S_z2500"][idx_y] = safe_min(glo[m_z2500, il_40S])
            out["glo_aabw_50S_z2000"][idx_y] = safe_min(glo[m_z2000, il_50S])
            out["glo_aabw_60S_z1500"][idx_y] = safe_min(glo[m_z1500, il_60S])
            out["glo_aabw_65S_z1000"][idx_y] = safe_min(glo[m_z1000, il_65S])

            m_cell = np.ix_(m_z2000, (rlat >= -80.0) & (rlat <= -30.0))
            sub_g = glo[m_cell]
            sub_a = darea_zl[m_cell]
            fin = np.isfinite(sub_g) & (sub_g < 0)
            out["glo_aabw_60_30_z2000_min_int"][idx_y] = float(np.sum(sub_g[fin] * sub_a[fin]) / np.sum(sub_a[np.isfinite(sub_g)])) if np.any(np.isfinite(sub_g)) else np.nan
            tot_a = float(np.sum(sub_a[np.isfinite(sub_g)])) if np.any(np.isfinite(sub_g)) else np.nan
            out["glo_aabw_area_lt_neg2"][idx_y] = float(np.sum(sub_a[np.isfinite(sub_g) & (sub_g < -2.0)]) / tot_a) if tot_a > 0 else np.nan
            out["glo_aabw_area_lt_neg4"][idx_y] = float(np.sum(sub_a[np.isfinite(sub_g) & (sub_g < -4.0)]) / tot_a) if tot_a > 0 else np.nan
            out["glo_aabw_area_lt_neg6"][idx_y] = float(np.sum(sub_a[np.isfinite(sub_g) & (sub_g < -6.0)]) / tot_a) if tot_a > 0 else np.nan

            out["glo_deacon_65_40_up"][idx_y] = safe_max(glo[np.ix_(m_z_up, m_65_40)])

            out["atl_aabw_50_30_z2500"][idx_y] = safe_min(atl[np.ix_(m_z2500, m_50_30)])
            out["atl_aabw_30_0_z2500"][idx_y] = safe_min(atl[np.ix_(m_z2500, m_30_0)])
            out["atl_aabw_30S_z2500"][idx_y] = safe_min(atl[m_z2500, il_30S])
            out["ip_aabw_50_30_z2500"][idx_y] = safe_min(ip[np.ix_(m_z2500, m_50_30)])
            out["ip_aabw_30_0_z2500"][idx_y] = safe_min(ip[np.ix_(m_z2500, m_30_0)])
            out["ip_aabw_30S_z2500"][idx_y] = safe_min(ip[m_z2500, il_30S])

            out["amoc_26p5N_z500"][idx_y] = safe_max(atl[m_z500, il_26N])
            out["amoc_20_60N_z500"][idx_y] = safe_max(atl[np.ix_(m_z500, m_20_60N)])
            out["amoc_0_60N_z500"][idx_y] = safe_max(atl[np.ix_(m_z500, m_0_60N)])

            if len(sel) == 12:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    jja = np.nanmean(arr[5:8, i_glo], axis=0)
                out["glo_aabw_80_60_z1500_jja"][idx_y] = safe_min(jja[np.ix_(m_z1500, m_80_60)])
                out["glo_aabw_30S_z2000_jja"][idx_y] = safe_min(jja[m_z2000, il_30S])

            prof_30S[idx_y] = glo[:, il_30S]
            prof_40S[idx_y] = glo[:, il_40S]
            amoc_26N[idx_y] = atl[:, il_26N]
            glo_z3000[idx_y] = glo[iz3000, :]

            # Decadal snapshot (every 50 yr bucket for compact storage, or 20 yr!)
            dec = (int(y) // 20) * 20
            if dec not in dec_dict:
                dec_dict[dec] = [np.zeros_like(glo, dtype=np.float64), np.zeros_like(glo, dtype=np.int32)]
            fin2 = np.isfinite(glo)
            dec_dict[dec][0][fin2] += glo[fin2]
            dec_dict[dec][1][fin2] += 1

        out["years"] = years
        out["n_months"] = np.array([int(np.sum(yrs_int == y)) for y in unique_yrs])
        out["prof_30S"] = prof_30S
        out["prof_40S"] = prof_40S
        out["amoc_26N"] = amoc_26N
        out["glo_z3000"] = glo_z3000
        return out, lev, rlat, dec_dict


def extract_tas_file(path):
    with h5py.File(path, "r") as f:
        t = np.array(f["time"], dtype=np.float64)
        u = f["time"].attrs.get("units", b"days since 1850-01-01")
        if isinstance(u, bytes):
            u = u.decode()
        tyr = time_to_years_360day(t, u)
        yrs_int = np.floor(tyr + 1e-6).astype(int)
        lat = np.array(f["lat"], dtype=np.float64)
        w = np.cos(np.deg2rad(lat))
        w = w[:, None] / np.sum(w) / f["tas"].shape[2]
        w_so = np.where((lat >= -90) & (lat <= -50), np.cos(np.deg2rad(lat)), 0.0)
        w_so = w_so[:, None] / np.sum(w_so) / f["tas"].shape[2]
        w_aa = np.where((lat >= -90) & (lat <= -60), np.cos(np.deg2rad(lat)), 0.0)
        w_aa = w_aa[:, None] / np.sum(w_aa) / f["tas"].shape[2]
        w_nh = np.where((lat >= 0) & (lat <= 90), np.cos(np.deg2rad(lat)), 0.0)
        w_nh = w_nh[:, None] / np.sum(w_nh) / f["tas"].shape[2]

        tas = f["tas"]
        unique_yrs = np.unique(yrs_int)
        ny = len(unique_yrs)
        out = {k: np.full(ny, np.nan) for k in ["tas_glo", "tas_so", "tas_aa", "tas_nh"]}
        years = np.zeros(ny, dtype=int)
        for iy, y in enumerate(unique_yrs):
            sel = np.where(yrs_int == y)[0]
            years[iy] = int(y)
            arr = np.mean(np.array(tas[sel], dtype=np.float64), axis=0) - 273.15
            out["tas_glo"][iy] = float(np.sum(arr * w))
            out["tas_so"][iy] = float(np.sum(arr * w_so))
            out["tas_aa"][iy] = float(np.sum(arr * w_aa))
            out["tas_nh"][iy] = float(np.sum(arr * w_nh))
        out["years"] = years
        return out


def extract_gm_file(path, var):
    with h5py.File(path, "r") as f:
        t = np.array(f["time"], dtype=np.float64)
        u = f["time"].attrs.get("units", b"days since 1850-01-01")
        if isinstance(u, bytes):
            u = u.decode()
        tyr = time_to_years_360day(t, u)
        yrs_int = np.floor(tyr + 1e-6).astype(int)
        vals = np.array(f[var], dtype=np.float64).ravel()
        unique_yrs = np.unique(yrs_int)
        ny = len(unique_yrs)
        out = np.full(ny, np.nan)
        for iy, y in enumerate(unique_yrs):
            sel = np.where(yrs_int == y)[0]
            out[iy] = float(np.nanmean(vals[sel]))
        return unique_yrs, out


def merge_dicts(parts):
    if not parts:
        return {}
    keys = parts[0].keys()
    merged = {k: np.concatenate([p[k] for p in parts], axis=0) for k in keys}
    order = np.argsort(merged["years"])
    # Deduplicate years if overlap (keep last)
    _, rev_idx = np.unique(merged["years"][::-1], return_index=True)
    keep = np.sort(len(merged["years"]) - 1 - rev_idx)
    return {k: v[keep] for k, v in merged.items()}


def stream_hash_only(url):
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            h = hashlib.sha256()
            nbytes = 0
            with urllib.request.urlopen(req, timeout=120, context=CTX) as r:
                clen = r.headers.get("Content-Length")
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk:
                        break
                    h.update(chunk)
                    nbytes += len(chunk)
            if clen is not None and nbytes != int(clen):
                raise IOError(f"Short read: {nbytes} != {clen}")
            return nbytes, h.hexdigest()
        except Exception as e:
            if attempt == 3:
                raise
            print(f"    retry {attempt+1} hash for {url}: {e}", flush=True)
            time.sleep(3)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=DEFAULT_OUT_DIR)
    ap.add_argument("--cache-dir", default=CACHE_DIR)
    ap.add_argument("--hash-existing", action="store_true",
                    help="Stream-hash upstream files for already-extracted .npz runs missing from manifest.json")
    args = ap.parse_args()
    out_dir = args.out_dir
    cache_dir = args.cache_dir
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(cache_dir, exist_ok=True)

    t0 = time.time()
    manifest_path = os.path.join(out_dir, "manifest.json")
    manifest = json.load(open(manifest_path)) if os.path.exists(manifest_path) else {}

    for exp, ens in EXPS:
        out_npz = os.path.join(out_dir, f"{exp}_{ens}.npz")
        key = f"{exp}/{ens}"
        if os.path.exists(out_npz):
            if args.hash_existing and key not in manifest:
                print(f"[HASH] {key} (npz exists, populating manifest)", flush=True)
                exp_rec = {"files": []}
                for tbl, var in [("Omon", "msftyz"), ("Amon", "tas"), ("Omon", "soga"), ("Omon", "thetaoga"), ("Omon", "tosga")]:
                    for u in list_var_files(exp, ens, tbl, var):
                        nb, sha = stream_hash_only(u)
                        exp_rec["files"].append({"var": var, "url": u, "bytes": nb, "sha256": sha})
                manifest[key] = exp_rec
                with open(manifest_path, "w") as fp:
                    json.dump(manifest, fp, indent=2)
                print(f"  -> hashed {len(exp_rec['files'])} files | elapsed {time.time()-t0:.0f}s", flush=True)
            else:
                print(f"[SKIP] {key} already extracted", flush=True)
            continue
        print(f"=== {key} ===", flush=True)
        exp_rec = {"files": []}
        save_dict = {}

        # 1. msftyz
        m_urls = list_var_files(exp, ens, "Omon", "msftyz")
        m_parts = []
        dec_all = {}
        lev_ref = rlat_ref = None
        for u in m_urls:
            fn = u.split("/")[-1]
            dst = os.path.join(cache_dir, fn)
            nb, sha = download_with_hash(u, dst)
            exp_rec["files"].append({"var": "msftyz", "url": u, "bytes": nb, "sha256": sha})
            part, lev_ref, rlat_ref, dec_dict = extract_msftyz_file(dst)
            os.remove(dst)
            m_parts.append(part)
            for dk, (s, c) in dec_dict.items():
                if dk not in dec_all:
                    dec_all[dk] = [s, c]
                else:
                    dec_all[dk][0] += s
                    dec_all[dk][1] += c
            print(f"  msftyz {fn[-16:-3]}: {nb/1e6:.1f} MB ({len(part['years'])} yr)", flush=True)

        m_merged = merge_dicts(m_parts)
        for k, v in m_merged.items():
            save_dict[f"msftyz_{k}"] = v
        if lev_ref is not None:
            save_dict["lev"] = lev_ref
            save_dict["rlat"] = rlat_ref
        # Save 20-yr mean global streamfunction snapshots
        decs = sorted(dec_all.keys())
        if decs:
            snaps = np.full((len(decs), *dec_all[decs[0]][0].shape), np.nan, dtype=np.float32)
            for idd, dk in enumerate(decs):
                s, c = dec_all[dk]
                snaps[idd] = np.where(c > 0, s / np.maximum(c, 1), np.nan)
            save_dict["snap_decades"] = np.array(decs, dtype=int)
            save_dict["snap_glo"] = snaps

        # 2. tas
        t_urls = list_var_files(exp, ens, "Amon", "tas")
        t_parts = []
        for u in t_urls:
            fn = u.split("/")[-1]
            dst = os.path.join(cache_dir, fn)
            nb, sha = download_with_hash(u, dst)
            exp_rec["files"].append({"var": "tas", "url": u, "bytes": nb, "sha256": sha})
            part = extract_tas_file(dst)
            os.remove(dst)
            t_parts.append(part)
            print(f"  tas    {fn[-16:-3]}: {nb/1e6:.1f} MB ({len(part['years'])} yr)", flush=True)
        t_merged = merge_dicts(t_parts)
        for k, v in t_merged.items():
            save_dict[f"tas_{k}"] = v

        # 3. gm scalar vars: soga, thetaoga, tosga (tiny 166KB each)
        for gvar in ["soga", "thetaoga", "tosga"]:
            g_urls = list_var_files(exp, ens, "Omon", gvar)
            g_parts = []
            for u in g_urls:
                fn = u.split("/")[-1]
                dst = os.path.join(cache_dir, fn)
                nb, sha = download_with_hash(u, dst)
                exp_rec["files"].append({"var": gvar, "url": u, "bytes": nb, "sha256": sha})
                gy, gv = extract_gm_file(dst, gvar)
                os.remove(dst)
                g_parts.append({"years": gy, "val": gv})
            if g_parts:
                gm = merge_dicts(g_parts)
                save_dict[f"{gvar}_years"] = gm["years"]
                save_dict[f"{gvar}_val"] = gm["val"]

        np.savez_compressed(out_npz, **save_dict)
        manifest[key] = exp_rec
        with open(manifest_path, "w") as fp:
            json.dump(manifest, fp, indent=2)
        dt = time.time() - t0
        print(f"  -> saved {out_npz} ({os.path.getsize(out_npz)/1e6:.2f} MB) | elapsed {dt:.0f}s", flush=True)


if __name__ == "__main__":
    main()

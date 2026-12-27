#!/usr/bin/env python3
"""Stage 2 (fixed ocean mask) streaming extractor for UKESM1.2 TerraFIRMA:
- Extracts friver (<60S, <65S, <77S, Ross/FRIS shelf & cavity, etc.), fsitherm,
  wet-masked sob & tob (using static piControl sob > 1.0 wet mask and piControl
  abyssal reference T), and msftyzmpa (including full 75-level 30S profiles)
  across all 14 public r1i1p1f1 branches.
- Saves exact URL, bytes, and SHA-256 hash in data/stage2/manifest.json and
  deletes each raw .nc file immediately after extraction.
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
DEFAULT_OUT_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "data", "stage2"))
DEFAULT_REF_DIR = os.path.join(SCRIPT_DIR, ".cache_stage2")
CACHE_DIR = os.path.join(SCRIPT_DIR, ".cache_stage2")

CTX = ssl.create_default_context()
RHO0_SV = 1026.0 * 1e6

EXPS = [
    ("esm-piControl", "r1i1p1f1"),
    ("esm-hist", "r1i1p1f1"),
    ("esm-up2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl2p0-50y-dn1p0", "r1i1p1f1"),
    ("esm-up2p0-gwl2p0-50y-dn2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl3p0", "r1i1p1f1"),
    ("esm-up2p0-gwl3p0-50y-dn2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl4p0", "r1i1p1f1"),
    ("esm-up2p0-gwl4p0-50y-dn1p0", "r1i1p1f1"),
    ("esm-up2p0-gwl4p0-50y-dn2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl5p0", "r1i1p1f1"),
    ("esm-up2p0-gwl6p0", "r1i1p1f1"),
]

BOLUS_EXPS = {e for e, _ in EXPS}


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
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            h = hashlib.sha256()
            nbytes = 0
            with urllib.request.urlopen(req, timeout=120, context=CTX) as r, open(dst, "wb") as fp:
                clen = r.headers.get("Content-Length")
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk:
                        break
                    fp.write(chunk)
                    h.update(chunk)
                    nbytes += len(chunk)
            if clen is not None and nbytes != int(clen):
                raise IOError(f"Short read: {nbytes} != {clen}")
            return nbytes, h.hexdigest()
        except Exception as e:
            if attempt == 3:
                raise
            print(f"    retry {attempt+1} for {url}: {e}", flush=True)
            time.sleep(3)


def time_to_years_360day(tvals, units_str):
    m = re.search(r"days since (\d{4})-(\d{2})-(\d{2})", units_str)
    y0, m0, d0 = int(m.group(1)), int(m.group(2)), int(m.group(3))
    return y0 + (m0 - 1) / 12.0 + (d0 - 1) / 360.0 + tvals / 360.0


def quad_area_m2(vlat, vlon):
    R = 6371000.0
    lat = np.deg2rad(vlat.astype(np.float64))
    lon = np.deg2rad(vlon.astype(np.float64))
    lat0 = np.mean(lat, axis=-1, keepdims=True)
    dlon = (lon - lon[..., :1] + np.pi) % (2.0 * np.pi) - np.pi
    x = R * np.cos(lat0) * dlon
    y = R * (lat - lat[..., :1])
    area = 0.5 * np.abs(np.sum(x * np.roll(y, -1, axis=-1) - np.roll(x, -1, axis=-1) * y, axis=-1))
    return np.where(np.isfinite(area) & (area > 0) & (area < 5e11), area, 0.0)


def region_masks(lat, lon, ref_tob=None):
    lon360 = np.mod(lon, 360.0)
    m = {
        "aa60": lat < -60.0,
        "aa65": lat < -65.0,
        "aa77": lat < -77.0,
        "ross_shelf": (lat < -71.0) & (lon360 >= 160.0) & (lon360 <= 210.0),
        "ross_cavity": (lat < -77.5) & (lon360 >= 160.0) & (lon360 <= 215.0),
        "fris_shelf": (lat < -71.0) & (lon360 >= 280.0) & (lon360 <= 340.0),
        "fris_cavity": (lat < -75.0) & (lon360 >= 275.0) & (lon360 <= 330.0),
        "eant": (lat < -64.0) & ((lon360 >= 340.0) | (lon360 <= 160.0)),
        "ase": (lat < -68.0) & (lon360 >= 220.0) & (lon360 <= 290.0),
        "weddell_open": (lat >= -72.0) & (lat < -60.0) & (lon360 >= 300.0) & (lon360 <= 360.0),
        "so_60_30": (lat >= -60.0) & (lat < -30.0),
        "eq_30_30": (lat >= -30.0) & (lat < 30.0),
        "glo": np.ones_like(lat, dtype=bool),
    }
    if ref_tob is not None:
        m["abyss_so"] = (lat >= -60.0) & (lat < -30.0) & (ref_tob < 1.5)
        m["abyss_aabw"] = (lat >= -70.0) & (lat < 0.0) & (ref_tob < 0.5)
        m["abyss_glo_cold"] = (ref_tob < 1.0)
    return m


def extract_2d_flux(path, var):
    with h5py.File(path, "r") as f:
        t = np.array(f["time"], dtype=np.float64)
        u = f["time"].attrs.get("units", b"days since 1850-01-01")
        if isinstance(u, bytes): u = u.decode()
        yrs_int = np.floor(time_to_years_360day(t, u) + 1e-6).astype(int)
        uy = np.unique(yrs_int)
        ny = len(uy)
        lat = np.array(f["latitude"], dtype=np.float64)
        lon = np.array(f["longitude"], dtype=np.float64)
        area = quad_area_m2(np.array(f["vertices_latitude"]), np.array(f["vertices_longitude"]))
        masks = region_masks(lat, lon)
        d = f[var]
        keys = ["aa60", "aa65", "aa77", "ross_shelf", "ross_cavity", "fris_shelf", "fris_cavity", "eant", "ase", "glo"]
        out = {k: np.full(ny, np.nan) for k in keys}
        if var == "fsitherm":
            for k in ["aa60_pos", "aa60_neg", "ross_neg", "fris_neg", "weddell_neg", "aa60_jja_neg"]:
                out[k] = np.full(ny, np.nan)
        for iy, y in enumerate(uy):
            sel = np.where(yrs_int == y)[0]
            arr = np.array(d[sel], dtype=np.float32)
            arr[np.abs(arr) > 1e18] = np.nan
            with np.errstate(all="ignore"):
                ann = np.nanmean(arr, axis=0)
            fin = np.isfinite(ann)
            flux_mSv = np.where(fin, ann * area / 1e6, 0.0)
            for k in keys:
                out[k][iy] = float(np.sum(flux_mSv[masks[k]]))
            if var == "fsitherm":
                fpos = np.where(np.isfinite(arr) & (arr > 0), arr * area[None] / 1e6, 0.0)
                fneg = np.where(np.isfinite(arr) & (arr < 0), arr * area[None] / 1e6, 0.0)
                out["aa60_pos"][iy] = float(np.mean(np.sum(fpos[:, masks["aa60"]], axis=1)))
                out["aa60_neg"][iy] = float(np.mean(np.sum(fneg[:, masks["aa60"]], axis=1)))
                out["ross_neg"][iy] = float(np.mean(np.sum(fneg[:, masks["ross_shelf"]], axis=1)))
                out["fris_neg"][iy] = float(np.mean(np.sum(fneg[:, masks["fris_shelf"]], axis=1)))
                out["weddell_neg"][iy] = float(np.mean(np.sum(fneg[:, masks["weddell_open"]], axis=1)))
                if len(sel) == 12:
                    out["aa60_jja_neg"][iy] = float(np.mean(np.sum(fneg[5:8][:, masks["aa60"]], axis=1)))
        out["years"] = uy
        return out


def extract_2d_bottom_masked(path, var, wet_mask, ref_tob):
    with h5py.File(path, "r") as f:
        t = np.array(f["time"], dtype=np.float64)
        u = f["time"].attrs.get("units", b"days since 1850-01-01")
        if isinstance(u, bytes): u = u.decode()
        yrs_int = np.floor(time_to_years_360day(t, u) + 1e-6).astype(int)
        uy = np.unique(yrs_int)
        ny = len(uy)
        lat = np.array(f["latitude"], dtype=np.float64)
        lon = np.array(f["longitude"], dtype=np.float64)
        area = quad_area_m2(np.array(f["vertices_latitude"]), np.array(f["vertices_longitude"]))
        masks = region_masks(lat, lon, ref_tob=ref_tob)
        d = f[var]
        keys = [k for k in ["aa60", "ross_shelf", "ross_cavity", "fris_shelf", "fris_cavity", "eant", "ase", "weddell_open", "so_60_30", "abyss_so", "abyss_aabw", "abyss_glo_cold", "glo"] if k in masks]
        out = {k: np.full(ny, np.nan) for k in keys}
        if var == "tob":
            out["ross_cav_frac_gt_m1p9"] = np.full(ny, np.nan)
            out["fris_cav_frac_gt_m1p9"] = np.full(ny, np.nan)
        bad_months = []
        for iy, y in enumerate(uy):
            sel = np.where(yrs_int == y)[0]
            try:
                arr = np.array(d[sel], dtype=np.float32)
            except OSError:
                # Fall back to month-by-month read to salvage clean months if an upstream chunk is corrupt
                good_slices = []
                for im in sel:
                    try:
                        good_slices.append(np.array(d[im:im+1], dtype=np.float32))
                    except OSError:
                        bad_months.append(int(y * 100 + (im % 12) + 1))
                if not good_slices:
                    continue
                arr = np.concatenate(good_slices, axis=0)
            arr[np.abs(arr) > 1e18] = np.nan
            with np.errstate(all="ignore"):
                ann = np.nanmean(arr, axis=0)
            # Apply strict wet mask! For sob, also require > 1.0 (protects against retreated/unwet cells).
            fin = np.isfinite(ann) & wet_mask & ((ann > 1.0) if var == "sob" else (ann != 0.0))
            for k in keys:
                mk = masks[k] & fin
                if np.any(mk):
                    w = area[mk]
                    out[k][iy] = float(np.sum(ann[mk] * w) / np.sum(w))
            if var == "tob":
                for rk, ck in [("ross_cavity", "ross_cav_frac_gt_m1p9"), ("fris_cavity", "fris_cav_frac_gt_m1p9")]:
                    mk = masks[rk] & fin
                    if np.any(mk):
                        w = area[mk]
                        out[ck][iy] = float(np.sum(w[ann[mk] > -1.9]) / np.sum(w))
        if bad_months:
            print(f"    WARNING {os.path.basename(path)}: skipped {len(bad_months)} corrupt upstream months: {bad_months[:10]}", flush=True)
        out["years"] = uy
        return out


def extract_msftyzmpa_file(path):
    with h5py.File(path, "r") as f:
        t = np.array(f["time"], dtype=np.float64)
        u = f["time"].attrs.get("units", b"days since 1850-01-01")
        if isinstance(u, bytes): u = u.decode()
        yrs_int = np.floor(time_to_years_360day(t, u) + 1e-6).astype(int)
        uy = np.unique(yrs_int)
        ny = len(uy)
        lev = np.array(f["lev"], dtype=np.float64)
        rlat = np.array(f["rlat"], dtype=np.float64)
        sectors = [b"".join(row).decode().strip() for row in f["sector"][:]]
        ig = sectors.index("global_ocean")
        ms = f["msftyzmpa"]
        m_z2000 = lev >= 2000.0
        m_z1500 = lev >= 1500.0
        m_80_60 = (rlat >= -80) & (rlat <= -60)
        m_60_40 = (rlat >= -60) & (rlat <= -40)
        m_50_30 = (rlat >= -50) & (rlat <= -30)
        m_65_40 = (rlat >= -65) & (rlat <= -40)
        il30 = int(np.argmin(np.abs(rlat + 30)))
        out = {k: np.full(ny, np.nan) for k in ["bolus_80_60_z1500", "bolus_60_40_z2000", "bolus_50_30_z2000", "bolus_30S_z2000", "bolus_deacon_65_40_up"]}
        prof_30S = np.full((ny, len(lev)), np.nan, dtype=np.float32)
        for iy, y in enumerate(uy):
            sel = np.where(yrs_int == y)[0]
            a = np.array(ms[sel, ig, :, :], dtype=np.float32)
            a[np.abs(a) > 1e18] = np.nan
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                ann = np.nanmean(a, axis=0) / RHO0_SV
            def smin(x): return float(np.nanmin(x)) if np.any(np.isfinite(x)) else np.nan
            def smax(x): return float(np.nanmax(x)) if np.any(np.isfinite(x)) else np.nan
            out["bolus_80_60_z1500"][iy] = smin(ann[np.ix_(m_z1500, m_80_60)])
            out["bolus_60_40_z2000"][iy] = smin(ann[np.ix_(m_z2000, m_60_40)])
            out["bolus_50_30_z2000"][iy] = smin(ann[np.ix_(m_z2000, m_50_30)])
            out["bolus_30S_z2000"][iy] = smin(ann[m_z2000, il30])
            out["bolus_deacon_65_40_up"][iy] = smax(ann[np.ix_((lev >= 100) & (lev <= 2500), m_65_40)])
            prof_30S[iy] = ann[:, il30]
        out["years"] = uy
        out["prof_30S"] = prof_30S
        return out


def merge_dicts(parts):
    if not parts:
        return {}
    merged = {k: np.concatenate([p[k] for p in parts], axis=0) for k in parts[0].keys()}
    _, rev_idx = np.unique(merged["years"][::-1], return_index=True)
    keep = np.sort(len(merged["years"]) - 1 - rev_idx)
    return {k: v[keep] for k, v in merged.items()}


def build_picontrol_ref(ref_dir, cache_dir):
    sob_ref = os.path.join(ref_dir, "picontrol_ref_sob.npz")
    tob_ref = os.path.join(ref_dir, "picontrol_ref_tob.npz")
    if os.path.exists(sob_ref) and os.path.exists(tob_ref):
        return sob_ref, tob_ref
    for v, out_p in [("sob", sob_ref), ("tob", tob_ref)]:
        u0 = list_var_files("esm-piControl", "r1i1p1f1", "Omon", v)[0]
        dst = os.path.join(cache_dir, f"ref_{v}.nc")
        download_with_hash(u0, dst)
        with h5py.File(dst, "r") as f:
            lat = np.array(f["latitude"], dtype=np.float64)
            lon = np.array(f["longitude"], dtype=np.float64)
            area = quad_area_m2(np.array(f["vertices_latitude"]), np.array(f["vertices_longitude"]))
            arr = np.array(f[v][:], dtype=np.float32)
            arr[np.abs(arr) > 1e18] = np.nan
            with np.errstate(all="ignore"):
                fld = np.nanmean(arr, axis=0)
        os.remove(dst)
        np.savez_compressed(out_p, field=fld, lat=lat, lon=lon, area=area)
    return sob_ref, tob_ref


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=DEFAULT_OUT_DIR)
    ap.add_argument("--ref-dir", default=DEFAULT_REF_DIR)
    ap.add_argument("--cache-dir", default=CACHE_DIR)
    ap.add_argument("--overwrite", action="store_true",
                    help="Re-extract even if target .npz already exists")
    args = ap.parse_args()
    out_dir = args.out_dir
    cache_dir = args.cache_dir
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(args.ref_dir, exist_ok=True)
    os.makedirs(cache_dir, exist_ok=True)

    t0 = time.time()
    # Load (or build from first 50-yr piControl file) static wet mask + abyssal reference T
    sob_ref, tob_ref = build_picontrol_ref(args.ref_dir, cache_dir)
    ref_sob_d = np.load(sob_ref)
    ref_tob_d = np.load(tob_ref)
    wet_mask = np.isfinite(ref_sob_d["field"]) & (ref_sob_d["field"] > 1.0)
    ref_tob = np.where(wet_mask, ref_tob_d["field"], 999.0)
    print(f"Loaded wet_mask: {np.sum(wet_mask)} wet cells, ocean_area={np.sum(ref_sob_d['area'][wet_mask])/1e14:.4f}e14 m2", flush=True)
    print(f"  abyss_so cells: {np.sum((ref_sob_d['lat']>=-60)&(ref_sob_d['lat']<-30)&(ref_tob<1.5))}, abyss_aabw (<0.5C): {np.sum((ref_sob_d['lat']>=-70)&(ref_sob_d['lat']<0)&(ref_tob<0.5))}", flush=True)

    manifest_path = os.path.join(out_dir, "manifest.json")
    manifest = json.load(open(manifest_path)) if os.path.exists(manifest_path) else {}

    for exp, ens in EXPS:
        out_npz = os.path.join(out_dir, f"{exp}_{ens}.npz")
        key = f"{exp}/{ens}"
        if os.path.exists(out_npz) and (not args.overwrite) and (key in manifest):
            print(f"[SKIP] {key}", flush=True)
            continue
        print(f"=== Stage2v2 {key} ===", flush=True)
        exp_rec = {"files": []}
        save_dict = {}

        # friver & fsitherm
        for v in ["friver", "fsitherm"]:
            urls = list_var_files(exp, ens, "Omon", v)
            if exp == "esm-piControl" and len(urls) > 5:
                urls = urls[:5]
            parts = []
            for u in urls:
                dst = os.path.join(cache_dir, u.split("/")[-1])
                nb, sha = download_with_hash(u, dst)
                exp_rec["files"].append({"var": v, "url": u, "bytes": nb, "sha256": sha})
                parts.append(extract_2d_flux(dst, v))
                os.remove(dst)
            if parts:
                m = merge_dicts(parts)
                for k, val in m.items():
                    save_dict[f"{v}_{k}"] = val
                print(f"  {v}: {len(parts)} files, {len(m['years'])} yr, aa60={np.nanmean(m['aa60']):.2f} mSv, aa77={np.nanmean(m['aa77']):.4f} mSv", flush=True)

        # sob & tob (strict wet mask)
        for v in ["sob", "tob"]:
            urls = list_var_files(exp, ens, "Omon", v)
            if exp == "esm-piControl" and len(urls) > 3:
                urls = urls[:3]
            parts = []
            for u in urls:
                dst = os.path.join(cache_dir, u.split("/")[-1])
                for rtry in range(3):
                    try:
                        nb, sha = download_with_hash(u, dst)
                        part = extract_2d_bottom_masked(dst, v, wet_mask, ref_tob)
                        break
                    except Exception as e:
                        if os.path.exists(dst): os.remove(dst)
                        if rtry == 2: raise
                        print(f"    re-downloading {u.split('/')[-1]} after read error: {e}", flush=True)
                        time.sleep(3)
                exp_rec["files"].append({"var": v, "url": u, "bytes": nb, "sha256": sha})
                parts.append(part)
                os.remove(dst)
            if parts:
                m = merge_dicts(parts)
                for k, val in m.items():
                    save_dict[f"{v}_{k}"] = val
                print(f"  {v}: {len(m['years'])} yr | ross_cav={np.nanmean(m['ross_cavity']):.3f} fris_cav={np.nanmean(m['fris_cavity']):.3f} abyss_so={np.nanmean(m['abyss_so']):.3f} abyss_aabw={np.nanmean(m['abyss_aabw']):.3f}", flush=True)

        # msftyzmpa (including full 30S depth profile)
        if exp in BOLUS_EXPS:
            urls = list_var_files(exp, ens, "Omon", "msftyzmpa")
            if exp == "esm-piControl" and len(urls) > 3:
                urls = urls[:3]
            parts = []
            for u in urls:
                dst = os.path.join(cache_dir, u.split("/")[-1])
                nb, sha = download_with_hash(u, dst)
                exp_rec["files"].append({"var": "msftyzmpa", "url": u, "bytes": nb, "sha256": sha})
                parts.append(extract_msftyzmpa_file(dst))
                os.remove(dst)
            if parts:
                m = merge_dicts(parts)
                for k, val in m.items():
                    save_dict[f"bolus_{k}"] = val
                print(f"  msftyzmpa: {len(m['years'])} yr | b_30S={np.nanmean(m['bolus_30S_z2000']):.2f} Sv", flush=True)

        np.savez_compressed(out_npz, **save_dict)
        manifest[key] = exp_rec
        with open(manifest_path, "w") as fp:
            json.dump(manifest, fp, indent=2)
        print(f"  -> saved {out_npz} ({os.path.getsize(out_npz)/1e6:.2f} MB) | elapsed {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()

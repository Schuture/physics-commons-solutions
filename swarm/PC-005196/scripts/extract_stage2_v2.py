#!/usr/bin/env python3
"""Stage 2 (fixed ocean mask) streaming extractor for UKESM1.2 TerraFIRMA:
- Reuses friver/fsitherm/msftyzmpa if already saved in stage2/<exp>_r1i1p1f1.npz
  (land zeros in friver/fsitherm contribute 0 to flux integrals; msftyzmpa uses 1e18 fill).
- Properly masks land/grounded-ice zeros (== 0.0) in sob and tob using per-year wet mask
  (sob > 1.0), and computes true abyssal (piControl_tob < 1.0 C) deep-ocean T & S plus
  Ross & Filchner-Ronne cavity T, S, and fraction(tob > -1.9 C).
- Saves exact URL, bytes, SHA256 in manifest_v2.json and deletes each raw .nc immediately.
"""
import hashlib
import json
import os
import re
import ssl
import time
import urllib.request
import numpy as np
import h5py

BASE = "https://gws-access.jasmin.ac.uk/public/ukesm/TerraFIRMA/"
OUT_DIR = ".tmp/PC-005196/stage2_v2"
OLD_DIR = ".tmp/PC-005196/stage2"
CACHE_DIR = ".tmp/PC-005196/raw_cache2"
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(CACHE_DIR, exist_ok=True)

CTX = ssl.create_default_context()
RHO0_SV = 1026.0 * 1e6

EXPS = [
    ("esm-piControl", "r1i1p1f1"),
    ("esm-up2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl2p0-50y-dn2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl3p0", "r1i1p1f1"),
    ("esm-up2p0-gwl3p0-50y-dn2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl4p0", "r1i1p1f1"),
    ("esm-up2p0-gwl4p0-50y-dn1p0", "r1i1p1f1"),
    ("esm-up2p0-gwl4p0-50y-dn2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0", "r1i1p1f1"),
    ("esm-up2p0-gwl6p0", "r1i1p1f1"),
]

BOLUS_EXPS = {
    "esm-piControl",
    "esm-up2p0",
    "esm-up2p0-gwl2p0",
    "esm-up2p0-gwl2p0-50y-dn2p0",
    "esm-up2p0-gwl4p0",
    "esm-up2p0-gwl4p0-50y-dn2p0",
    "esm-up2p0-gwl6p0",
}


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
        keys = ["aa60", "aa65", "ross_shelf", "fris_shelf", "eant", "ase", "glo"]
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
        for iy, y in enumerate(uy):
            sel = np.where(yrs_int == y)[0]
            a = np.array(ms[sel, ig, :, :], dtype=np.float32)
            a[np.abs(a) > 1e18] = np.nan
            with np.errstate(all="ignore"):
                ann = np.nanmean(a, axis=0) / RHO0_SV
            def smin(x): return float(np.nanmin(x)) if np.any(np.isfinite(x)) else np.nan
            def smax(x): return float(np.nanmax(x)) if np.any(np.isfinite(x)) else np.nan
            out["bolus_80_60_z1500"][iy] = smin(ann[np.ix_(m_z1500, m_80_60)])
            out["bolus_60_40_z2000"][iy] = smin(ann[np.ix_(m_z2000, m_60_40)])
            out["bolus_50_30_z2000"][iy] = smin(ann[np.ix_(m_z2000, m_50_30)])
            out["bolus_30S_z2000"][iy] = smin(ann[m_z2000, il30])
            out["bolus_deacon_65_40_up"][iy] = smax(ann[np.ix_((lev >= 100) & (lev <= 2500), m_65_40)])
        out["years"] = uy
        return out


def merge_dicts(parts):
    if not parts:
        return {}
    merged = {k: np.concatenate([p[k] for p in parts], axis=0) for k in parts[0].keys()}
    _, rev_idx = np.unique(merged["years"][::-1], return_index=True)
    keep = np.sort(len(merged["years"]) - 1 - rev_idx)
    return {k: v[keep] for k, v in merged.items()}


def main():
    t0 = time.time()
    # Load static wet mask + abyssal reference temperature from saved piControl first-50-yr fields!
    ref_sob_d = np.load(os.path.join(OLD_DIR, "picontrol_ref_sob.npz"))
    ref_tob_d = np.load(os.path.join(OLD_DIR, "picontrol_ref_tob.npz"))
    wet_mask = np.isfinite(ref_sob_d["field"]) & (ref_sob_d["field"] > 1.0)
    ref_tob = np.where(wet_mask, ref_tob_d["field"], 999.0)
    print(f"Loaded wet_mask: {np.sum(wet_mask)} wet cells, ocean_area={np.sum(ref_sob_d['area'][wet_mask])/1e14:.4f}e14 m2", flush=True)
    print(f"  abyss_so cells: {np.sum((ref_sob_d['lat']>=-60)&(ref_sob_d['lat']<-30)&(ref_tob<1.5))}, abyss_aabw (<0.5C): {np.sum((ref_sob_d['lat']>=-70)&(ref_sob_d['lat']<0)&(ref_tob<0.5))}", flush=True)

    manifest_path = os.path.join(OUT_DIR, "manifest.json")
    manifest = json.load(open(manifest_path)) if os.path.exists(manifest_path) else {}

    for exp, ens in EXPS:
        out_npz = os.path.join(OUT_DIR, f"{exp}_{ens}.npz")
        if os.path.exists(out_npz):
            print(f"[SKIP] {exp}/{ens}", flush=True)
            continue
        print(f"=== Stage2v2 {exp}/{ens} ===", flush=True)
        exp_rec = {"files": []}
        save_dict = {}

        old_npz = os.path.join(OLD_DIR, f"{exp}_{ens}.npz")
        old = np.load(old_npz) if os.path.exists(old_npz) else None

        # friver & fsitherm (reuse from old if present!)
        for v in ["friver", "fsitherm"]:
            if old is not None and f"{v}_years" in old:
                for k in old.files:
                    if k.startswith(f"{v}_"):
                        save_dict[k] = old[k]
                print(f"  {v}: reused from stage2 ({len(old[f'{v}_years'])} yr)", flush=True)
                continue
            urls = list_var_files(exp, ens, "Omon", v)
            if exp == "esm-piControl" and len(urls) > 5:
                urls = urls[:5]
            parts = []
            for u in urls:
                dst = os.path.join(CACHE_DIR, u.split("/")[-1])
                nb, sha = download_with_hash(u, dst)
                exp_rec["files"].append({"var": v, "url": u, "bytes": nb, "sha256": sha})
                parts.append(extract_2d_flux(dst, v))
                os.remove(dst)
            if parts:
                m = merge_dicts(parts)
                for k, val in m.items():
                    save_dict[f"{v}_{k}"] = val
                print(f"  {v}: {len(parts)} files, {len(m['years'])} yr, aa60={np.nanmean(m['aa60']):.2f} mSv", flush=True)

        # sob & tob (ALWAYS extract cleanly with strict wet mask!)
        for v in ["sob", "tob"]:
            urls = list_var_files(exp, ens, "Omon", v)
            if exp == "esm-piControl" and len(urls) > 3:
                urls = urls[:3]
            parts = []
            for u in urls:
                dst = os.path.join(CACHE_DIR, u.split("/")[-1])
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

        # msftyzmpa
        if exp in BOLUS_EXPS:
            if old is not None and "bolus_years" in old:
                for k in old.files:
                    if k.startswith("bolus_"):
                        save_dict[k] = old[k]
                print(f"  msftyzmpa: reused from stage2 ({len(old['bolus_years'])} yr)", flush=True)
            else:
                urls = list_var_files(exp, ens, "Omon", "msftyzmpa")
                if exp == "esm-piControl" and len(urls) > 3:
                    urls = urls[:3]
                parts = []
                for u in urls:
                    dst = os.path.join(CACHE_DIR, u.split("/")[-1])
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
        manifest[f"{exp}/{ens}"] = exp_rec
        with open(manifest_path, "w") as fp:
            json.dump(manifest, fp, indent=2)
        print(f"  -> saved {out_npz} | elapsed {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Fast rescue script for any missing RFMIP runs from 03_harvest_esgf_core.py (explicit error logging + longer read timeout
for 251-yr IPSL files + explicit member pinning) — appends cleanly into cmip6_esgf_core_regional_monthly.csv.gz.
"""
import os, re, time
import requests, h5py
from scipy.io import netcdf_file
import numpy as np
import pandas as pd

# Reuse helpers from 03_harvest_esgf_core.py
import sys
_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _THIS_DIR)
import importlib.util
spec = importlib.util.spec_from_file_location("esgf_core", os.path.join(_THIS_DIR, "03_harvest_esgf_core.py"))
ec = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ec)

TMP = os.environ.get("EEI_TMP", ".tmp/eei/esgf_raw")
OUT = os.environ.get("EEI_OUT", "data")
os.makedirs(TMP, exist_ok=True)
os.makedirs(OUT, exist_ok=True)

def fetch_var_verbose(model, exp_id, mem_hint, var, y0, y1):
    params = {
        "project": "CMIP6", "source_id": model, "experiment_id": exp_id,
        "variable_id": var, "frequency": "mon", "type": "File", "latest": "true",
        "format": "application/solr+json", "limit": 200
    }
    if mem_hint: params["member_id"] = mem_hint
    docs = ec.SESSION.get("https://esgf-node.llnl.gov/esg-search/search", params=params, timeout=25).json()["response"]["docs"]
    by_mem = {}
    for d in docs:
        mem = d.get("member_id", [""])[0]
        title = d.get("title", "")
        mm = re.search(r'(\d{6})-(\d{6})\.nc', title)
        if not mm: continue
        sy, ey = int(mm.group(1)[:4]), int(mm.group(2)[:4])
        if ey < y0 or sy > y1: continue
        urls = [u.split("|")[0] for u in d.get("url", []) if "HTTPServer" in u]
        if not urls: continue
        key = (mem, title)
        if key not in by_mem: by_mem[key] = (sy, ey, [])
        by_mem[key][2].extend(urls)
    if not by_mem:
        print(f"    NO FILES for {model} {exp_id} {mem_hint} {var}")
        return None
    mems = sorted(set(k[0] for k in by_mem))
    cm = mem_hint if (mem_hint in mems) else mems[0]
    files = sorted([(v[0], v[1], k[1], sorted(set(v[2]), key=ec.score_url, reverse=True))
                    for k, v in by_mem.items() if k[0] == cm])
    seen = set(); arr_p, y_p, m_p = [], [], []; lat = lon = None
    for sy, ey, title, urls in files:
        if (sy, ey) in seen: continue
        seen.add((sy, ey))
        local = os.path.join(TMP, "rescue_" + title)
        ok = False
        for u in urls[:6]:
            # Fix plain http://ornl -> https://ornl
            u2 = u.replace("http://esgf-node.ornl.gov", "https://esgf-node.ornl.gov")
            try:
                resp = ec.SESSION.get(u2, timeout=180, stream=True)
                if resp.status_code != 200:
                    print(f"      HTTP {resp.status_code} {u2[:70]}")
                    continue
                with open(local, "wb") as fw:
                    for ch in resp.iter_content(chunk_size=1024*512):
                        if ch: fw.write(ch)
                try:
                    with h5py.File(local, "r") as hf:
                        tu = hf["time"].attrs.get("units", b"")
                        tc = hf["time"].attrs.get("calendar", b"standard")
                        tu = tu.decode() if isinstance(tu, (bytes, np.bytes_)) else str(tu)
                        tc = tc.decode() if isinstance(tc, (bytes, np.bytes_)) else str(tc)
                        ys, ms = ec.decode_time_ym(hf["time"][:], tu, tc)
                        sel = np.where((ys >= y0) & (ys <= y1))[0]
                        if len(sel) > 0:
                            a = hf[var][sel[0]:sel[-1]+1].astype(np.float32)
                            a[np.abs(a) > 1e10] = np.nan
                            lat = hf["lat"][:].astype(np.float64); lon = hf["lon"][:].astype(np.float64)
                            arr_p.append(a); y_p.append(ys[sel]); m_p.append(ms[sel])
                except OSError:
                    with netcdf_file(local, "r", mmap=False) as nf:
                        tu = getattr(nf.variables["time"], "units", b"")
                        tc = getattr(nf.variables["time"], "calendar", b"standard")
                        tu = tu.decode() if isinstance(tu, (bytes, np.bytes_)) else str(tu)
                        tc = tc.decode() if isinstance(tc, (bytes, np.bytes_)) else str(tc)
                        ys, ms = ec.decode_time_ym(nf.variables["time"][:].copy(), tu, tc)
                        sel = np.where((ys >= y0) & (ys <= y1))[0]
                        if len(sel) > 0:
                            a = nf.variables[var][sel[0]:sel[-1]+1].astype(np.float32).copy()
                            a[np.abs(a) > 1e10] = np.nan
                            lat = nf.variables["lat"][:].astype(np.float64).copy()
                            lon = nf.variables["lon"][:].astype(np.float64).copy()
                            arr_p.append(a); y_p.append(ys[sel]); m_p.append(ms[sel])
                ok = True; break
            except Exception as e:
                print(f"      ERR {u2[:65]}: {type(e).__name__}: {e}")
            finally:
                if os.path.exists(local): os.remove(local)
        if not ok: return None
    return np.concatenate(arr_p, axis=0), lat, lon, np.concatenate(y_p), np.concatenate(m_p), cm

def main():
    p_csv = f"{OUT}/cmip6_esgf_core_regional_monthly.csv.gz"
    p_npz = f"{OUT}/cmip6_esgf_core_5deg_trends.npz"
    df_exist = pd.read_csv(p_csv) if os.path.exists(p_csv) else pd.DataFrame()
    maps_exist = dict(np.load(p_npz)) if os.path.exists(p_npz) else {}

    have = set(zip(df_exist["model"], df_exist["exp"])) if len(df_exist) else set()
    targets = [
        ("HadGEM3-GC31-LL", "piClim-histaer", "r1i1p1f3", 2000, 2025),
        ("HadGEM3-GC31-LL", "piClim-histghg", "r1i1p1f3", 2000, 2025),
        ("HadGEM3-GC31-LL", "piClim-histnat", "r1i1p1f3", 2000, 2025),
        ("IPSL-CM6A-LR", "piClim-histall", "r1i1p1f1", 2000, 2025),
        ("IPSL-CM6A-LR", "piClim-histaer", "r1i1p1f1", 2000, 2025),
        ("IPSL-CM6A-LR", "piClim-histghg", "r1i1p1f1", 2000, 2025),
        ("MIROC6", "piClim-histnat", "r1i1p1f1", 2000, 2025),
        ("GISS-E2-1-G", "amip-piForcing", "r1i1p1f1", 2000, 2014),
        ("CNRM-CM6-1", "amip-piForcing", "r1i1p1f2", 2000, 2014),
    ]
    new_rows = []
    toa5 = ["rsdt", "rsut", "rlut", "rsutcs", "rlutcs"]
    for m, exp, mem, y0, y1 in targets:
        if (m, exp) in have:
            print(f"  Already have {m} {exp}")
            continue
        print(f"Rescuing {m} {exp} ({mem})...", flush=True)
        va = {}; lat = lon = yrs = mos = None; cm = mem
        ok = True
        for v in toa5:
            res = fetch_var_verbose(m, exp, mem, v, y0, y1)
            if res is None:
                ok = False; break
            va[v], lat, lon, yrs, mos, cm = res
        if not ok: continue
        nt = min(len(va[v]) for v in toa5)
        yrs, mos = yrs[:nt], mos[:nt]
        rsdt, rsut, rlut, rsutcs, rlutcs = [va[v][:nt] for v in toa5]
        derived = {
            "N_all": rsdt - rsut - rlut, "S_all": rsdt - rsut, "L_all": -rlut,
            "S_clr": rsdt - rsutcs, "L_clr": -rlutcs, "N_clr": rsdt - rsutcs - rlutcs,
            "S_cre": rsutcs - rsut, "L_cre": rlutcs - rlut, "N_cre": (rsutcs - rsut) + (rlutcs - rlut),
        }
        for k, arr in derived.items():
            rm = ec.region_means_fast(arr, lat, lon)
            for reg, s in rm.items():
                for i in range(nt):
                    new_rows.append((m, exp, cm, int(yrs[i]), int(mos[i]), k, reg, float(s[i])))
            if k in ["N_all", "S_all", "L_all", "S_clr", "L_clr", "S_cre", "L_cre"]:
                tr24 = ec.compute_5deg_trend(arr, yrs, mos, lat, lon, 2001, 2024)
                if tr24 is not None: maps_exist[f"{m}__{exp}__2001_2024__{k}"] = tr24
                tr14 = ec.compute_5deg_trend(arr, yrs, mos, lat, lon, 2001, 2014)
                if tr14 is not None: maps_exist[f"{m}__{exp}__2001_2014__{k}"] = tr14
        print(f"  RESCUED {m} {exp} ({yrs[0]}-{yrs[-1]}, {nt}m)!", flush=True)

    if new_rows:
        df_new = pd.DataFrame(new_rows, columns=["model", "exp", "member", "year", "month", "var", "region", "val"])
        df_all = pd.concat([df_exist, df_new], ignore_index=True)
        df_all.to_csv(p_csv, index=False, compression="gzip")
        np.savez_compressed(p_npz, **maps_exist)
        print(f"Updated {p_csv} (+{len(df_new)} rows -> {len(df_all)}) and {p_npz} ({len(maps_exist)} maps)!")

    # Also rescue NorESM2-LM hist_ssp245 if missing!
    if ("NorESM2-LM", "hist_ssp245") not in have:
        print("Rescuing NorESM2-LM hist_ssp245...", flush=True)
        va = {}; lat = lon = yrs = mos = None; ok = True
        for v in toa5 + ["ts"]:
            r1 = fetch_var_verbose("NorESM2-LM", "historical", "r1i1p1f1", v, 2000, 2014)
            r2 = fetch_var_verbose("NorESM2-LM", "ssp245", "r1i1p1f1", v, 2015, 2025)
            if r1 is None or r2 is None: ok = False; break
            va[v] = np.concatenate([r1[0], r2[0]], axis=0)
            lat, lon = r1[1], r1[2]
            yrs = np.concatenate([r1[3], r2[3]]); mos = np.concatenate([r1[4], r2[4]])
        if ok:
            nt = min(len(va[v]) for v in toa5 + ["ts"])
            yrs, mos = yrs[:nt], mos[:nt]
            rsdt, rsut, rlut, rsutcs, rlutcs, ts = [va[v][:nt] for v in toa5 + ["ts"]]
            derived = {
                "N_all": rsdt - rsut - rlut, "S_all": rsdt - rsut, "L_all": -rlut,
                "S_clr": rsdt - rsutcs, "L_clr": -rlutcs, "N_clr": rsdt - rsutcs - rlutcs,
                "S_cre": rsutcs - rsut, "L_cre": rlutcs - rlut, "N_cre": (rsutcs - rsut) + (rlutcs - rlut),
                "ts": ts
            }
            n2 = []
            for k, arr in derived.items():
                rm = ec.region_means_fast(arr, lat, lon)
                for reg, s in rm.items():
                    for i in range(nt):
                        n2.append(("NorESM2-LM", "hist_ssp245", "r1i1p1f1", int(yrs[i]), int(mos[i]), k, reg, float(s[i])))
                if k in ["N_all", "S_all", "L_all", "S_clr", "L_clr", "S_cre", "L_cre", "ts"]:
                    tr24 = ec.compute_5deg_trend(arr, yrs, mos, lat, lon, 2001, 2024)
                    if tr24 is not None: maps_exist[f"NorESM2-LM__hist_ssp245__2001_2024__{k}"] = tr24
                    tr14 = ec.compute_5deg_trend(arr, yrs, mos, lat, lon, 2001, 2014)
                    if tr14 is not None: maps_exist[f"NorESM2-LM__hist_ssp245__2001_2014__{k}"] = tr14
            df_cur = pd.read_csv(p_csv) if os.path.exists(p_csv) else pd.DataFrame()
            df_all = pd.concat([df_cur, pd.DataFrame(n2, columns=["model","exp","member","year","month","var","region","val"])], ignore_index=True)
            df_all.to_csv(p_csv, index=False, compression="gzip")
            np.savez_compressed(p_npz, **maps_exist)
            print(f"  RESCUED NorESM2-LM hist_ssp245 ({yrs[0]}-{yrs[-1]}, {nt}m)!", flush=True)

if __name__ == "__main__":
    main()

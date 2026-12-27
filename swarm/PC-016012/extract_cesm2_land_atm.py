#!/usr/bin/env python3
"""Extract Antarctic and global land/atmosphere time series from NCAR CESM2-WACCM6
ARISE-SAI-1.5 and CESM2-WACCM-SSP245 (all 10 ensemble members) plus LOWER-0.5.

Data source (open, unauthenticated HTTPS):
  https://ncar-cesm2-arise.s3.us-east-2.amazonaws.com/

Saves compact regional/annual/seasonal JSON+NPZ summaries under data/.
Raw NetCDF4 files are deleted immediately after processing each variable/member.
"""
import os, sys, json, time, shutil, argparse
import xml.etree.ElementTree as ET
import requests
import h5py
import numpy as np

BASE = "https://ncar-cesm2-arise.s3.us-east-2.amazonaws.com"
NS = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
SEC_PER_YR = 365.0 * 86400.0
FILL_CUT = 1e20

# Antarctic sector longitude definitions [lon_min, lon_max, lat_max] (degrees E, N)
# Roughly matching Rignot/IMBIE2 regional drainage basins + coastal margins
SECTORS = {
    "AIS_60":      (0.0, 360.0, -60.0),
    "AIS_65":      (0.0, 360.0, -65.0),
    "AIS_70":      (0.0, 360.0, -70.0),
    "Amundsen":    (225.0, 265.0, -68.0),  # 135W-95W (ASE: PIG, Thwaites, Getz)
    "AP_Bell":     (265.0, 305.0, -61.0),  # Bellingshausen + Antarctic Peninsula
    "Weddell":     (305.0, 350.0, -65.0),  # Filchner-Ronne sector
    "DML":         (350.0,  50.0, -65.0),  # Dronning Maud Land (wrap)
    "Amery_EAISW": ( 50.0, 100.0, -64.0),  # Enderby / Amery
    "Wilkes_Aur":  (100.0, 165.0, -63.0),  # Totten / Aurora / Wilkes / George V
    "Ross":        (165.0, 225.0, -70.0),  # Ross Ice Shelf / Siple Coast
}

def lon_mask(lon_2d, lat_2d, lon_min, lon_max, lat_max):
    if lon_min <= lon_max:
        lm = (lon_2d >= lon_min) & (lon_2d < lon_max)
    else:
        lm = (lon_2d >= lon_min) | (lon_2d < lon_max)
    return lm & (lat_2d < lat_max)

def list_prefix(sess, prefix):
    keys, tok = [], None
    while True:
        u = f"{BASE}/?list-type=2&prefix={prefix}&max-keys=1000"
        if tok:
            u += f"&continuation-token={requests.utils.quote(tok, safe='')}"
        r = sess.get(u, timeout=30)
        r.raise_for_status()
        root = ET.fromstring(r.text)
        keys.extend(c.find("s3:Key", NS).text for c in root.findall(".//s3:Contents", NS))
        tr = root.find("s3:IsTruncated", NS)
        if tr is not None and tr.text == "true":
            tok = root.find("s3:NextContinuationToken", NS).text
        else:
            break
    return keys

def download_file(sess, key, dst, retries=3):
    url = f"{BASE}/{key}"
    for k in range(retries):
        try:
            with sess.get(url, stream=True, timeout=120) as r:
                r.raise_for_status()
                with open(dst, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1 << 20):
                        if chunk:
                            f.write(chunk)
            return
        except Exception as e:
            if k == retries - 1:
                raise
            time.sleep(2 ** k)

def cam_area_weights(lat):
    # Exact Gaussian/FV cell area on unit sphere * R_E^2 (m^2) for uniform lon grid
    re_m = 6.37122e6
    dlat = np.zeros_like(lat, dtype=np.float64)
    edges = np.empty(len(lat) + 1, dtype=np.float64)
    edges[0] = -90.0
    edges[-1] = 90.0
    edges[1:-1] = 0.5 * (lat[:-1] + lat[1:])
    sin_e = np.sin(np.deg2rad(edges))
    wlat = np.abs(np.diff(sin_e))  # sum = 2.0
    return wlat * (2.0 * np.pi / 288.0) * (re_m ** 2)  # per lon cell (nlat,)

def parse_years_from_key(key):
    # e.g. ...203501-206912.nc -> (2035, 2069)
    tag = key.split(".")[-2]
    y0, y1 = int(tag.split("-")[0][:4]), int(tag.split("-")[1][:4])
    return y0, y1

def process_clm_member(sess, exp_name, prefix_dir, tmp_dir, var_list, y_min=2015, y_max=2099):
    """Return dict: var -> {sector: annual_gt_array}, years."""
    all_keys = list_prefix(sess, prefix_dir)
    out = {}
    years_ref = None
    for var in var_list:
        vkeys = sorted([k for k in all_keys if f".clm2.h0.{var}." in k])
        if not vkeys:
            continue
        ts_by_yr = {}
        area_info = None
        for key in vkeys:
            y0, y1 = parse_years_from_key(key)
            if y1 < y_min or y0 > y_max:
                continue
            dst = os.path.join(tmp_dir, "tmp_clm.nc")
            download_file(sess, key, dst)
            try:
                with h5py.File(dst, "r") as f:
                    lat = f["lat"][:]
                    lon = f["lon"][:]
                    area = f["area"][:].astype(np.float64)
                    lf = f["landfrac"][:].astype(np.float64)
                    area = np.where(np.abs(area) > FILL_CUT, 0.0, area)
                    lf = np.where(np.abs(lf) > FILL_CUT, 0.0, lf)
                    a_m2 = area * 1e6 * lf
                    lon2, lat2 = np.meshgrid(lon, lat)
                    masks = {s: lon_mask(lon2, lat2, *cfg) for s, cfg in SECTORS.items()}
                    # Also handle 1-yr files in raw/LOWER-0.5 which have 12 or 13 months!
                    d = f[var][:].astype(np.float64)
                    d = np.where(np.abs(d) > FILL_CUT, np.nan, d)
                    tb = f["time_bounds"][:] if "time_bounds" in f else None
                    t = f["time"][:]
                    # In CESM2 raw files like 203512-203612 (13 months), skip overlapping Dec if present
                    nm = d.shape[0]
                    if nm == 13:
                        d = d[1:]  # skip preceding Dec
                        nm = 12
                    if nm % 12 != 0:
                        # fallback check filename
                        continue
                    ny = nm // 12
                    # Convert mm/s (= kg m^-2 s^-1) integrated over m^2 * sec_yr / 1e12 -> Gt/yr
                    # Monthly mean -> annual mean
                    d_yr = np.nanmean(d.reshape(ny, 12, d.shape[1], d.shape[2]), axis=1)
                    # Check if QICE is finite on a cell
                    valid = np.isfinite(d_yr[0])
                    if area_info is None:
                        area_info = {s: float(np.sum(a_m2[m & valid]) / 1e12) for s, m in masks.items()}
                    for iy in range(ny):
                        yr = y0 + iy
                        if "203512-" in key or "20" in key:
                            pass
                        # Handle raw filenames like .203512-203612.nc -> year 2036
                        tag = key.split(".")[-2]
                        m0 = int(tag.split("-")[0][4:6])
                        if m0 == 12:
                            yr = y0 + 1 + iy
                        if yr < y_min or yr > y_max:
                            continue
                        if var == "TSA":
                            vals = {}
                            for s, m in masks.items():
                                w = a_m2 * (m & valid)
                                vals[s] = float(np.nansum(d_yr[iy] * w) / np.sum(w)) if np.sum(w) > 0 else np.nan
                        else:
                            vals = {}
                            for s, m in masks.items():
                                vals[s] = float(np.nansum(d_yr[iy][m] * a_m2[m]) * SEC_PER_YR / 1e12)
                        ts_by_yr[yr] = vals
            finally:
                if os.path.exists(dst):
                    os.remove(dst)
        yrs = sorted(ts_by_yr.keys())
        if not yrs:
            continue
        if years_ref is None:
            years_ref = yrs
        out[var] = {
            "years": yrs,
            "area_Mkm2": area_info,
            "sectors": {s: [round(ts_by_yr[y][s], 4) for y in yrs] for s in SECTORS},
        }
    return out

def process_cam_member(sess, prefix_dir, tmp_dir, var_list, y_min=2015, y_max=2099):
    """Extract global mean, Antarctic sector means, snowfall (Gt/yr), SAM, ASL, westerlies, PDD."""
    all_keys = list_prefix(sess, prefix_dir)
    out = {}
    for var in var_list:
        vkeys = sorted([k for k in all_keys if f".cam.h0.{var}." in k])
        if not vkeys:
            continue
        ts_by_yr = {}
        ts_djf = {}
        for key in vkeys:
            y0, y1 = parse_years_from_key(key)
            if y1 < y_min or y0 > y_max:
                continue
            dst = os.path.join(tmp_dir, "tmp_cam.nc")
            download_file(sess, key, dst)
            try:
                with h5py.File(dst, "r") as f:
                    lat = f["lat"][:]
                    lon = f["lon"][:]
                    w_cell = cam_area_weights(lat)[:, None] * np.ones((1, len(lon)))  # m^2
                    lon2, lat2 = np.meshgrid(lon, lat)
                    masks = {s: lon_mask(lon2, lat2, *cfg) for s, cfg in SECTORS.items()}
                    # Extra ocean/wind belts
                    m_40s = (lat2 >= -42.5) & (lat2 <= -37.5)
                    m_65s = (lat2 >= -67.5) & (lat2 <= -62.5)
                    m_west = (lat2 >= -65.0) & (lat2 <= -50.0)
                    m_asl = (lat2 >= -75.0) & (lat2 <= -60.0) & (lon2 >= 190.0) & (lon2 <= 290.0)
                    m_so40 = lat2 < -40.0
                    m_am_shelf = (lat2 >= -75.0) & (lat2 <= -67.0) & (lon2 >= 230.0) & (lon2 <= 265.0)
                    m_lnd_ant = None
                    d = f[var][:].astype(np.float64)
                    d = np.where(np.abs(d) > FILL_CUT, np.nan, d)
                    nm = d.shape[0]
                    tag = key.split(".")[-2]
                    m0 = int(tag.split("-")[0][4:6])
                    if nm == 13:
                        d = d[1:]
                        nm = 12
                        m0 = 1
                    if nm % 12 != 0:
                        continue
                    ny = nm // 12
                    d_mo = d.reshape(ny, 12, d.shape[1], d.shape[2])
                    d_yr = np.nanmean(d_mo, axis=1)
                    # DJF (Jan, Feb, Dec of same year as approximation for seasonal melt/temp)
                    d_djf = np.nanmean(d_mo[:, [0, 1, 11], :, :], axis=1)
                    for iy in range(ny):
                        yr = y0 + iy + (1 if m0 == 12 else 0)
                        if yr < y_min or yr > y_max:
                            continue
                        rec = {}
                        if var in ("TREFHT", "TS"):
                            rec["global"] = float(np.nansum(d_yr[iy] * w_cell) / np.sum(w_cell))
                            rec["SO_40S"] = float(np.nansum(d_yr[iy][m_so40] * w_cell[m_so40]) / np.sum(w_cell[m_so40]))
                            rec_d = {}
                            for s, m in masks.items():
                                rec[s] = float(np.nansum(d_yr[iy][m] * w_cell[m]) / np.sum(w_cell[m]))
                                rec_d[s] = float(np.nansum(d_djf[iy][m] * w_cell[m]) / np.sum(w_cell[m]))
                            # Monthly PDD proxy (degree-days > 273.15 K) integrated over AIS_60 (area-weighted mean K-day/yr)
                            # Plus PDD with synoptic std sigma=3.5 K (Gaussian analytical integral!)
                            # For coastal margin (where T_mo > 258 K, i.e., -15 C)
                            dm = d_mo[iy] - 273.15
                            pdd_det = np.maximum(dm, 0.0) * (365.0 / 12.0)
                            sig = 3.5
                            from math import erf, sqrt
                            z = dm / sig
                            # vectorized phi and Phi via numpy approx or scipy
                            phi = np.exp(-0.5 * z * z) / np.sqrt(2.0 * np.pi)
                            from scipy.special import erf as sp_erf
                            Phi = 0.5 * (1.0 + sp_erf(z / np.sqrt(2.0)))
                            pdd_stoch = (dm * Phi + sig * phi) * (365.0 / 12.0)
                            pdd_det_yr = np.nansum(pdd_det, axis=0)
                            pdd_stoch_yr = np.nansum(pdd_stoch, axis=0)
                            for s in ("AIS_60", "AIS_65", "Amundsen", "AP_Bell", "Ross", "Weddell", "Wilkes_Aur", "DML", "Amery_EAISW"):
                                m = masks[s]
                                rec_d[f"pdd_det_{s}"] = float(np.nansum(pdd_det_yr[m] * w_cell[m]) / np.sum(w_cell[m]))
                                rec_d[f"pdd_s35_{s}"] = float(np.nansum(pdd_stoch_yr[m] * w_cell[m]) / np.sum(w_cell[m]))
                            ts_djf[yr] = rec_d
                        elif var in ("PRECSL", "PRECSC", "PRECL", "PRECC"):
                            # m/s water equiv * 1000 kg/m^3 * m^2 * sec_yr / 1e12 = Gt/yr
                            for s, m in masks.items():
                                rec[s] = float(np.nansum(d_yr[iy][m] * w_cell[m]) * 1000.0 * SEC_PER_YR / 1e12)
                            rec["global_mmday"] = float(np.nansum(d_yr[iy] * w_cell) / np.sum(w_cell) * 1000.0 * 86400.0)
                        elif var == "QFLX":
                            # kg/m^2/s upward water vapor flux
                            for s, m in masks.items():
                                rec[s] = float(np.nansum(d_yr[iy][m] * w_cell[m]) * SEC_PER_YR / 1e12)
                        elif var == "PSL":
                            p40 = float(np.nansum(d_yr[iy][m_40s] * w_cell[m_40s]) / np.sum(w_cell[m_40s])) / 100.0
                            p65 = float(np.nansum(d_yr[iy][m_65s] * w_cell[m_65s]) / np.sum(w_cell[m_65s])) / 100.0
                            rec["P40S_hPa"] = p40
                            rec["P65S_hPa"] = p65
                            rec["SAM_hPa"] = p40 - p65
                            rec["ASL_mean_hPa"] = float(np.nansum(d_yr[iy][m_asl] * w_cell[m_asl]) / np.sum(w_cell[m_asl])) / 100.0
                            rec["ASL_min_hPa"] = float(np.nanmin(d_yr[iy][m_asl])) / 100.0
                            # Seasonal DJF SAM
                            p40d = float(np.nansum(d_djf[iy][m_40s] * w_cell[m_40s]) / np.sum(w_cell[m_40s])) / 100.0
                            p65d = float(np.nansum(d_djf[iy][m_65s] * w_cell[m_65s]) / np.sum(w_cell[m_65s])) / 100.0
                            rec["SAM_DJF_hPa"] = p40d - p65d
                        elif var in ("U10", "FSDS", "FLDS", "ICEFRAC"):
                            rec["westerlies_50_65S"] = float(np.nansum(d_yr[iy][m_west] * w_cell[m_west]) / np.sum(w_cell[m_west]))
                            rec["amundsen_shelf"] = float(np.nansum(d_yr[iy][m_am_shelf] * w_cell[m_am_shelf]) / np.sum(w_cell[m_am_shelf]))
                            for s in ("AIS_60", "Amundsen", "AP_Bell", "Ross", "Weddell", "Wilkes_Aur"):
                                m = masks[s]
                                rec[s] = float(np.nansum(d_yr[iy][m] * w_cell[m]) / np.sum(w_cell[m]))
                        ts_by_yr[yr] = rec
            finally:
                if os.path.exists(dst):
                    os.remove(dst)
        yrs = sorted(ts_by_yr.keys())
        if not yrs:
            continue
        subkeys = sorted(ts_by_yr[yrs[0]].keys())
        entry = {"years": yrs, "series": {sk: [round(ts_by_yr[y][sk], 5) for y in yrs] for sk in subkeys}}
        if ts_djf:
            dkeys = sorted(ts_djf[yrs[0]].keys())
            entry["djf_and_pdd"] = {dk: [round(ts_djf[y][dk], 5) for y in yrs] for dk in dkeys}
        out[var] = entry
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exp", choices=["ARISE", "SSP245", "LOWER05", "ALL"], default="ALL")
    ap.add_argument("--members", default="001,002,003,004,005,006,007,008,009,010")
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"))
    ap.add_argument("--tmpdir", default="./.tmp/antarctic-sai/dl")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    os.makedirs(args.tmpdir, exist_ok=True)
    members = [m.strip() for m in args.members.split(",") if m.strip()]

    clm_vars = ["QICE", "QICE_FRZ", "QICE_MELT", "SNOW", "RAIN_ICE", "QRUNOFF_ICE", "QSNOMELT_ICE"]
    cam_vars = ["TREFHT", "PRECSL", "PRECSC", "PRECL", "PRECC", "QFLX", "PSL", "U10", "FSDS", "FLDS"]

    sess = requests.Session()
    exps = []
    if args.exp in ("ARISE", "ALL"):
        exps.append(("ARISE-SAI-1.5", "ARISE-SAI-1.5/b.e21.BW.f09_g17.SSP245-TSMLT-GAUSS-DEFAULT.", 2035, 2069))
    if args.exp in ("SSP245", "ALL"):
        exps.append(("CESM2-WACCM-SSP245", "CESM2-WACCM-SSP245/b.e21.BWSSP245cmip6.f09_g17.CMIP6-SSP2-4.5-WACCM.", 2015, 2099))
    if args.exp in ("LOWER05", "ALL"):
        exps.append(("LOWER-0.5", "raw/b.e21.BW.f09_g17.SSP245-TSMLT-GAUSS-LOWER-0.5.", 2035, 2069))

    for exp_name, pfx, y_min, y_max in exps:
        out_path = os.path.join(args.outdir, f"cesm2_land_atm_{exp_name}.json")
        data = json.load(open(out_path)) if os.path.exists(out_path) else {"experiment": exp_name, "members": {}}
        for m in members:
            c_vars = clm_vars if exp_name != "LOWER-0.5" else ["QICE", "QICE_MELT", "SNOW", "QRUNOFF_ICE"]
            a_vars = cam_vars if exp_name != "LOWER-0.5" else ["TREFHT", "PRECSL", "PRECSC", "PRECL", "PRECC", "PSL", "U10"]
            existing = data["members"].get(m, {"clm": {}, "cam": {}})
            miss_c = [v for v in c_vars if v not in existing.get("clm", {})]
            miss_a = [v for v in a_vars if v not in existing.get("cam", {})]
            if not miss_c and not miss_a:
                print(f"[skip] {exp_name} {m}", flush=True)
                continue
            t0 = time.time()
            print(f"[start] {exp_name} {m} miss_c={miss_c} miss_a={miss_a}", flush=True)
            if miss_c:
                existing.setdefault("clm", {}).update(process_clm_member(sess, exp_name, f"{pfx}{m}/lnd/proc/tseries/month_1/", args.tmpdir, miss_c, y_min, y_max))
            if miss_a:
                existing.setdefault("cam", {}).update(process_cam_member(sess, f"{pfx}{m}/atm/proc/tseries/month_1/", args.tmpdir, miss_a, y_min, y_max))
            data["members"][m] = existing
            with open(out_path, "w") as f:
                json.dump(data, f)
            q_mean = np.mean(existing["clm"]["QICE"]["sectors"]["AIS_60"]) if "QICE" in existing.get("clm", {}) else np.nan
            t_mean = np.mean(existing["cam"]["TREFHT"]["series"]["global"]) if "TREFHT" in existing.get("cam", {}) else np.nan
            print(f"[done] {exp_name} {m}: QICE_60={q_mean:.1f} Gt/yr, T_glob={t_mean:.2f} K ({time.time()-t0:.1f}s)", flush=True)

if __name__ == "__main__":
    main()

import os, sys, json, subprocess, time, threading
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import h5py

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

ORNL = "https://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6"
UCAR = "https://esgf-data.ucar.edu/thredds/fileServer/esg_dataroot/CMIP6"
OUT_DIR = "./.tmp/icefeedback/ts"
CLIM_DIR = "./.tmp/icefeedback/clim2d"
TMP_DIR = "./.tmp/icefeedback/dl"
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(CLIM_DIR, exist_ok=True)
os.makedirs(TMP_DIR, exist_ok=True)

HDF_LOCK = threading.Lock()
IDX_COUNTER = [0]
IDX_LOCK = threading.Lock()

def download_one(urls, dest):
    for attempt in range(3):
        for u in urls:
            if os.path.exists(dest):
                os.remove(dest)
            rc = subprocess.run(
                ["curl", "-sfL", "--retry", "1", "--max-time", "240", u, "-o", dest],
                capture_output=True
            ).returncode
            if rc == 0 and os.path.exists(dest) and os.path.getsize(dest) > 10000:
                return u
        time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed all URLs: {urls}")

def decode_attr(val):
    if isinstance(val, (bytes, np.bytes_)):
        return val.decode("utf-8", errors="replace")
    if isinstance(val, np.ndarray):
        if val.size == 1:
            return decode_attr(val.item())
        return [float(x) if np.issubdtype(val.dtype, np.number) else str(x) for x in val]
    if isinstance(val, (np.floating, np.integer)):
        return val.item()
    return str(val)

def lat_weights(lat, lat_bnds=None):
    if lat_bnds is not None:
        w = np.abs(np.sin(np.deg2rad(lat_bnds[:, 1])) - np.sin(np.deg2rad(lat_bnds[:, 0]))) / 2.0
    else:
        edges = np.zeros(len(lat) + 1)
        edges[1:-1] = 0.5 * (lat[:-1] + lat[1:])
        edges[0] = max(-90.0, lat[0] - 0.5 * (lat[1] - lat[0]))
        edges[-1] = min(90.0, lat[-1] + 0.5 * (lat[-1] - lat[-2]))
        w = np.abs(np.sin(np.deg2rad(edges[1:])) - np.sin(np.deg2rad(edges[:-1]))) / 2.0
    assert abs(w.sum() - 1.0) < 1e-4, f"lat weights sum={w.sum()}"
    return w / w.sum()

def parse_years_from_chunk(chunk):
    return int(chunk.split("-")[0][:4]), int(chunk.split("-")[1][:4])

def reduce_chunk(path, var, chunk, clim_windows):
    y0, y1 = parse_years_from_chunk(chunk)
    nyr = y1 - y0 + 1
    meta = {}
    clim_part = {}
    with HDF_LOCK:
        with h5py.File(path, "r") as f:
            for k in ["source_id", "experiment_id", "variant_label", "parent_source_id",
                      "parent_experiment_id", "parent_variant_label", "branch_time_in_parent",
                      "branch_time_in_child", "parent_time_units", "source", "source_type",
                      "further_info_url"]:
                if k in f.attrs:
                    meta[k] = decode_attr(f.attrs[k])
            meta["var_units"] = decode_attr(f[var].attrs.get("units", ""))
            meta["time_units"] = decode_attr(f["time"].attrs.get("units", ""))
            meta["calendar"] = decode_attr(f["time"].attrs.get("calendar", ""))
            lat = f["lat"][:].astype(np.float64)
            lon = f["lon"][:].astype(np.float64) % 360.0
            lat_bnds = f["lat_bnds"][:].astype(np.float64) if "lat_bnds" in f else None
            tb = f["time_bnds"][:].astype(np.float64) if "time_bnds" in f else None
            tlen = f["time"].shape[0]
            assert tlen == nyr * 12, f"{path}: expected {nyr*12}, got {tlen}"
            data = f[var][:]
            fill = f[var].attrs.get("_FillValue", [1e20])
            fill_val = float(np.asarray(fill).ravel()[0])

    # Numerical reduction outside HDF lock
    w_lat = lat_weights(lat, lat_bnds)
    mdays = np.abs(tb[:, 1] - tb[:, 0]) if tb is not None else np.ones(tlen)
    data = np.where((np.abs(data) > 1e15) | (data == fill_val), np.nan, data).astype(np.float32)

    LAT, LON = np.meshgrid(lat, lon, indexing="ij")
    masks = {
        "global": None,
        "nh": (LAT >= 0).astype(np.float64),
        "sh": (LAT < 0).astype(np.float64),
        "arctic": (LAT >= 60).astype(np.float64),
        "antarctic": (LAT <= -60).astype(np.float64),
        "tropics": ((LAT >= -30) & (LAT <= 30)).astype(np.float64),
        "gris_box": ((LAT >= 59) & (LAT <= 84) & (LON >= 286) & (LON <= 348)).astype(np.float64),
        "ais_box": (LAT <= -63).astype(np.float64),
    }

    years_c = np.arange(y0, y1 + 1)
    ann = np.empty((nyr, len(lat), len(lon)), dtype=np.float64)
    has_nan = bool(np.isnan(data).any())
    for iy in range(nyr):
        s, e = iy * 12, (iy + 1) * 12
        mw = mdays[s:e]
        mw = mw / mw.sum()
        sl = data[s:e].astype(np.float64)
        if has_nan:
            wsum = np.where(np.isnan(sl), 0.0, mw[:, None, None]).sum(axis=0)
            vsum = np.where(np.isnan(sl), 0.0, sl * mw[:, None, None]).sum(axis=0)
            ann[iy] = np.where(wsum > 0, vsum / wsum, np.nan)
        else:
            ann[iy] = np.tensordot(mw, sl, axes=([0], [0]))

    if clim_windows:
        for cname, cy0, cy1 in clim_windows:
            acc = None
            cnt = 0
            for iy, yr in enumerate(years_c):
                if cy0 <= yr <= cy1:
                    sl = data[iy*12:(iy+1)*12].astype(np.float64)
                    if acc is None:
                        acc = np.zeros_like(sl)
                    acc += sl
                    cnt += 1
            if cnt > 0:
                clim_part[cname] = (acc, cnt)

    W_base = w_lat[:, None] * np.ones((1, len(lon))) / len(lon)
    out = {"years": years_c, "lat": lat, "lon": lon, "w_lat": w_lat, "meta": meta, "clim_part": clim_part}
    for mname, m in masks.items():
        W = W_base if m is None else (W_base * m)
        if not has_nan:
            out[mname] = np.einsum("tyx,yx->t", ann, W) / W.sum()
        else:
            arr = np.empty(nyr)
            for iy in range(nyr):
                ok = ~np.isnan(ann[iy])
                denom = (W * ok).sum()
                arr[iy] = (ann[iy][ok] * W[ok]).sum() / denom if denom > 0 else np.nan
            out[mname] = arr
    if not has_nan:
        out["zonal"] = ann.mean(axis=2).astype(np.float32)
    else:
        with np.errstate(invalid="ignore"):
            out["zonal"] = np.nanmean(ann, axis=2).astype(np.float32)
    # Also return Greenland integral area if sftgif (assuming units='%' -> 0..100!)
    if var == "sftgif":
        R_E2 = 4.0 * np.pi * (6.371e6 ** 2) # m^2
        frac = np.where(np.isnan(ann), 0.0, ann) / (100.0 if meta["var_units"] == "%" else 1.0)
        out["gris_area_km2"] = np.einsum("tyx,yx->t", frac, W_base * masks["gris_box"]) * R_E2 / 1e6
        out["ais_area_km2"] = np.einsum("tyx,yx->t", frac, W_base * masks["ais_box"]) * R_E2 / 1e6
        out["glob_area_km2"] = np.einsum("tyx,yx->t", frac, W_base) * R_E2 / 1e6
    return out

def process_series_parallel(pool, specs):
    """specs: list of (tag, act, inst, model, exp, mem, table, var, version, chunks, clim_windows)"""
    # Build chunk jobs for incomplete series
    series_state = {}
    futs = {}
    for spec in specs:
        tag, act, inst, model, exp, mem, table, var, version, chunks, clim_windows = spec
        out_npz = os.path.join(OUT_DIR, f"{tag}__{var}.npz")
        clim_needed = []
        if clim_windows:
            for cname, cy0, cy1 in clim_windows:
                cp = os.path.join(CLIM_DIR, f"{tag}__{var}__{cname}.npy")
                if not os.path.exists(cp):
                    clim_needed.append((cname, cy0, cy1))
        if os.path.exists(out_npz) and not clim_needed:
            print(f"SKIP {tag} {var}", flush=True)
            continue
        series_state[(tag, var)] = {
            "spec": spec, "out_npz": out_npz, "results": {},
            "remaining": len(chunks), "clim_needed": clim_needed,
        }
        for chunk in chunks:
            fname = f"{var}_{table}_{model}_{exp}_{mem}_gn_{chunk}.nc"
            rel = f"{act}/{inst}/{model}/{exp}/{mem}/{table}/{var}/gn/{version}/{fname}"
            with IDX_LOCK:
                turn = IDX_COUNTER[0]
                IDX_COUNTER[0] += 1
            if inst == "NCAR":
                urls = [f"{ORNL}/{rel}", f"{UCAR}/{rel}"]
            else:
                urls = [f"{ORNL}/{rel}"]
            dest = os.path.join(TMP_DIR, f"{tag}__{var}__{chunk}.nc")
            def job(urls=urls, dest=dest, var=var, chunk=chunk, cw=clim_needed, fname=fname):
                t0 = time.time()
                u_used = download_one(urls, dest)
                dt = time.time() - t0
                try:
                    res = reduce_chunk(dest, var, chunk, cw)
                    res["meta"]["url_sample"] = u_used
                finally:
                    if os.path.exists(dest):
                        os.remove(dest)
                return res, dt, fname
            fut = pool.submit(job)
            futs[fut] = (tag, var, chunk)

    for fut in as_completed(futs):
        tag, var, chunk = futs[fut]
        try:
            res, dt, fname = fut.result()
        except Exception as e:
            print(f"FAIL {tag} {var} {chunk}: {e}", flush=True)
            continue
        st = series_state[(tag, var)]
        st["results"][chunk] = res
        st["remaining"] -= 1
        print(f"  OK {fname} ({dt:.1f}s) gm={res['global'].mean():.3f}", flush=True)
        if st["remaining"] == 0:
            chunks = st["spec"][9]
            parts = [st["results"][c] for c in chunks]
            save_dict = dict(
                years=np.concatenate([p["years"] for p in parts]),
                global_ann=np.concatenate([p["global"] for p in parts]),
                nh_ann=np.concatenate([p["nh"] for p in parts]),
                sh_ann=np.concatenate([p["sh"] for p in parts]),
                arctic_ann=np.concatenate([p["arctic"] for p in parts]),
                antarctic_ann=np.concatenate([p["antarctic"] for p in parts]),
                tropics_ann=np.concatenate([p["tropics"] for p in parts]),
                gris_box_ann=np.concatenate([p["gris_box"] for p in parts]),
                ais_box_ann=np.concatenate([p["ais_box"] for p in parts]),
                zonal_ann=np.concatenate([p["zonal"] for p in parts], axis=0),
                lat=parts[0]["lat"],
                lon=parts[0]["lon"],
                w_lat=parts[0]["w_lat"],
                meta=json.dumps(parts[0]["meta"]),
            )
            if var == "sftgif":
                save_dict["gris_area_km2"] = np.concatenate([p["gris_area_km2"] for p in parts])
                save_dict["ais_area_km2"] = np.concatenate([p["ais_area_km2"] for p in parts])
                save_dict["glob_area_km2"] = np.concatenate([p["glob_area_km2"] for p in parts])
            np.savez_compressed(st["out_npz"], **save_dict)
            print(f"SAVED SERIES {st['out_npz']} ({len(save_dict['years'])} yr)", flush=True)
            for cname, cy0, cy1 in st["clim_needed"]:
                acc, cnt = None, 0
                for p in parts:
                    if cname in p["clim_part"]:
                        a, c = p["clim_part"][cname]
                        acc = a if acc is None else (acc + a)
                        cnt += c
                if cnt > 0:
                    cp = os.path.join(CLIM_DIR, f"{tag}__{var}__{cname}.npy")
                    np.save(cp, (acc / cnt).astype(np.float32))
                    print(f"SAVED CLIM2D {cp} (n={cnt} yr)", flush=True)

def build_specs(batch):
    specs = []
    if batch == "cesm2_1pct":
        c_with = ["000101-005012", "005101-010012", "010101-015012", "015101-016012"]
        c_fix1 = ["000101-005012", "005101-010012", "010101-015012"]
        c_ext  = ["014101-019012"]
        c_ext_full = ["014101-019012", "019101-024012", "024101-029012", "029101-034012", "034101-035012"]
        cw_with = [("y0001_0020", 1, 20), ("y0121_0140", 121, 140), ("y0141_0160", 141, 160)]
        cw_fix1 = [("y0001_0020", 1, 20), ("y0121_0140", 121, 140), ("y0141_0150", 141, 150)]
        cw_ext  = [("y0141_0160", 141, 160)]
        aprp_vars = ["tas", "rtmt", "rlut", "rsdt", "rsut", "rlutcs", "rsutcs", "rsds", "rsus", "rsdscs", "rsuscs", "clt"]
        for v in aprp_vars:
            needs_cw = v in ("tas", "rsdt", "rsut", "rsutcs", "rsds", "rsus", "rsdscs", "rsuscs", "clt")
            specs.append(("CESM2_1pct_withism", "ISMIP6", "NCAR", "CESM2", "1pctCO2to4x-withism", "r1i1p1f1", "Amon", v, "v20191120", c_with, cw_with if needs_cw else None))
            specs.append(("CESM2_1pct_fix", "CMIP", "NCAR", "CESM2", "1pctCO2", "r1i1p1f1", "Amon", v, "v20190425", c_fix1, cw_fix1 if needs_cw else None))
            specs.append(("CESM2_1pct_4xext", "ISMIP6", "NCAR", "CESM2", "1pctCO2-4xext", "r1i1p1f1", "Amon", v, "v20191120", c_ext_full if v in ("tas", "rtmt", "rlut", "rsdt", "rsut") else c_ext, cw_ext if needs_cw else None))
        specs.append(("CESM2_1pct_withism", "ISMIP6", "NCAR", "CESM2", "1pctCO2to4x-withism", "r1i1p1f1", "LImon", "sftgif", "v20191120", c_with, cw_with))
        specs.append(("CESM2_1pct_4xext", "ISMIP6", "NCAR", "CESM2", "1pctCO2-4xext", "r1i1p1f1", "LImon", "sftgif", "v20191120", c_ext, cw_ext))
    elif batch == "cesm2_pic":
        c_pic = ["000101-005012", "005101-010012", "010101-015012", "015101-020012", "020101-025012", "025101-030012"]
        for v in ["tas", "rtmt", "rlut", "rsdt", "rsut", "rlutcs", "rsutcs"]:
            specs.append(("CESM2_piControl_withism", "ISMIP6", "NCAR", "CESM2", "piControl-withism", "r1i1p1f1", "Amon", v, "v20191120", c_pic, None))
    elif batch == "cesm2_ssp585":
        c_ssp = ["201501-206412", "206501-209912", "210001-214912", "215001-219912", "220001-224912", "225001-229912"]
        cw_ssp = [("y2015_2034", 2015, 2034), ("y2080_2099", 2080, 2099), ("y2130_2149", 2130, 2149),
                  ("y2180_2199", 2180, 2199), ("y2230_2249", 2230, 2249), ("y2280_2299", 2280, 2299)]
        for v in ["tas", "rtmt", "rlut", "rsdt", "rsut", "rlutcs", "rsutcs", "rsds", "rsus", "rsdscs", "rsuscs", "clt"]:
            specs.append(("CESM2_ssp585_withism", "ISMIP6", "NCAR", "CESM2", "ssp585-withism", "r1i1p1f1", "Amon", v, "v20210513", c_ssp, cw_ssp))
        specs.append(("CESM2_ssp585_withism", "ISMIP6", "NCAR", "CESM2", "ssp585-withism", "r1i1p1f1", "LImon", "sftgif", "v20210513", c_ssp, cw_ssp))
    elif batch == "ukesm_all":
        c_u = ["197001-204912", "205001-209912"]
        cw_u = [("y1970_1989", 1970, 1989), ("y2030_2049", 2030, 2049), ("y2080_2099", 2080, 2099)]
        c_u0 = ["185001-194912", "195001-199912"]
        cw_u0 = [("y1850_1869", 1850, 1869), ("y1910_1929", 1910, 1929), ("y1960_1979", 1960, 1979)]
        aprp_vars = ["tas", "rtmt", "rlut", "rsdt", "rsut", "rlutcs", "rsutcs", "rsds", "rsus", "rsdscs", "rsuscs", "clt"]
        for v in aprp_vars:
            needs_cw = v in ("tas", "rsdt", "rsut", "rsutcs", "rsds", "rsus", "rsdscs", "rsuscs", "clt")
            specs.append(("UKESM1ice_1pct_withism", "ISMIP6", "NERC", "UKESM1-ice-LL", "1pctCO2to4x-withism", "r1i1p1f2", "Amon", v, "v20220316", c_u, cw_u if needs_cw else None))
            specs.append(("UKESM1ice_piC_withism", "ISMIP6", "NERC", "UKESM1-ice-LL", "piControl-withism", "r1i1p1f2", "Amon", v, "v20220315", c_u, None))
            specs.append(("UKESM10_1pct_r1", "CMIP", "MOHC", "UKESM1-0-LL", "1pctCO2", "r1i1p1f2", "Amon", v, "v20190406", c_u0, cw_u0 if needs_cw else None))
        for v in ["tas", "rtmt", "rlut", "rsdt", "rsut"]:
            specs.append(("UKESM10_1pct_r2", "CMIP", "MOHC", "UKESM1-0-LL", "1pctCO2", "r2i1p1f2", "Amon", v, "v20190603", c_u0, None))
            specs.append(("UKESM10_1pct_r3", "CMIP", "MOHC", "UKESM1-0-LL", "1pctCO2", "r3i1p1f2", "Amon", v, "v20190604", c_u0, None))
            specs.append(("UKESM10_1pct_r4", "CMIP", "MOHC", "UKESM1-0-LL", "1pctCO2", "r4i1p1f2", "Amon", v, "v20190604", c_u0, None))
            specs.append(("HadGEM3_1pct_r1", "CMIP", "MOHC", "HadGEM3-GC31-LL", "1pctCO2", "r1i1p1f3", "Amon", v, "v20190620", c_u0, None))
    elif batch == "ukesm_ssp585":
        c_us = ["201501-204912", "205001-209912"]
        cw_us = [("y2015_2034", 2015, 2034), ("y2080_2099", 2080, 2099)]
        for v in ["tas", "rtmt", "rlut", "rsdt", "rsut", "rlutcs", "rsutcs", "rsds", "rsus", "rsdscs", "rsuscs", "clt"]:
            specs.append(("UKESM1ice_ssp585_withism", "ISMIP6", "NERC", "UKESM1-ice-LL", "ssp585-withism", "r1i1p1f2", "Amon", v, "v20220316", c_us, cw_us))
            specs.append(("UKESM10_ssp585_r1", "ScenarioMIP", "MOHC", "UKESM1-0-LL", "ssp585", "r1i1p1f2", "Amon", v, "v20190507", ["201501-204912", "205001-210012"], cw_us))
    if batch == "extra":
        # 1. CESM2 CMIP piControl (300 yr around branch yr 500 = 182500/365)
        c_cp = ["040001-049912", "050001-059912", "060001-069912"]
        for v in ["tas", "rtmt", "rlut", "rsdt", "rsut", "rlutcs", "rsutcs"]:
            specs.append(("CESM2_piControl_fix", "CMIP", "NCAR", "CESM2", "piControl", "r1i1p1f1", "Amon", v, "v20190320", c_cp, None))
        # 2. CESM2 1pctCO2-4xext full sftgif (141-350)
        c_ext_s = ["014101-019012", "019101-024012", "024101-029012", "029101-034012", "034101-035012"]
        specs.append(("CESM2_1pct_4xext_full", "ISMIP6", "NCAR", "CESM2", "1pctCO2-4xext", "r1i1p1f1", "LImon", "sftgif", "v20191120", c_ext_s, [("y0331_0350", 331, 350)]))
        # 3. CESM2 ssp585 fixed-ice r4/r10/r11 (v20200528, 2015-2100) for paired comparison
        c_sfix = ["201501-206412", "206501-210012"]
        cw_sfix = [("y2015_2034", 2015, 2034), ("y2080_2099", 2080, 2099)]
        for v in ["tas", "rtmt", "rlut", "rsdt", "rsut", "rsutcs", "rsds", "rsus", "rsdscs", "rsuscs", "clt"]:
            specs.append(("CESM2_ssp585_fix_r4", "ScenarioMIP", "NCAR", "CESM2", "ssp585", "r4i1p1f1", "Amon", v, "v20200528", c_sfix, cw_sfix))
        for mem, short in [("r10i1p1f1", "r10"), ("r11i1p1f1", "r11")]:
            for v in ["tas", "rtmt", "rlut", "rsdt", "rsut"]:
                specs.append((f"CESM2_ssp585_fix_{short}", "ScenarioMIP", "NCAR", "CESM2", "ssp585", mem, "Amon", v, "v20200528", c_sfix, None))
        # 4. HadGEM3-GC31-LL 1pctCO2 r1 APRP vars & r2-r4 ensemble members (for UKESM1-ice confounding audit)
        c_h = ["185001-194912", "195001-199912"]
        cw_h = [("y1850_1869", 1850, 1869), ("y1910_1929", 1910, 1929), ("y1960_1979", 1960, 1979)]
        for v in ["rsutcs", "rsds", "rsus", "rsdscs", "rsuscs", "clt", "rlutcs"]:
            specs.append(("HadGEM3_1pct_r1", "CMIP", "MOHC", "HadGEM3-GC31-LL", "1pctCO2", "r1i1p1f3", "Amon", v, "v20190620", c_h, cw_h if v != "rlutcs" else None))
        for mem, short, ver in [("r2i1p1f3", "r2", "v20190724"), ("r3i1p1f3", "r3", "v20190821"), ("r4i1p1f3", "r4", "v20190821")]:
            for v in ["tas", "rtmt"]:
                specs.append((f"HadGEM3_1pct_{short}", "CMIP", "MOHC", "HadGEM3-GC31-LL", "1pctCO2", mem, "Amon", v, ver, c_h, None))
        # 5. UKESM1-ice-LL ssp585-withism (2015-2099)
        c_us = ["201501-204912", "205001-209912"]
        cw_us = [("y2015_2034", 2015, 2034), ("y2080_2099", 2080, 2099)]
        for v in ["tas", "rtmt", "rlut", "rsdt", "rsut", "rlutcs", "rsutcs", "rsds", "rsus", "rsdscs", "rsuscs", "clt"]:
            specs.append(("UKESM1ice_ssp585_withism", "ISMIP6", "NERC", "UKESM1-ice-LL", "ssp585-withism", "r1i1p1f2", "Amon", v, "v20220316", c_us, cw_us))
        # 6. UKESM1-0-LL ssp585 r1i1p1f2 (2015-2100) for cross-check
        for v in ["tas", "rtmt", "rlut", "rsdt", "rsut"]:
            specs.append(("UKESM10_ssp585_r1", "ScenarioMIP", "MOHC", "UKESM1-0-LL", "ssp585", "r1i1p1f2", "Amon", v, "v20190507", ["201501-204912", "205001-210012"], None))
        # 7. CESM2 1pctCO2 r1i1p1f1 sftgif (confirm strictly fixed 0001-0150)
        specs.append(("CESM2_1pct_fix", "CMIP", "NCAR", "CESM2", "1pctCO2", "r1i1p1f1", "LImon", "sftgif", "v20190425", ["000101-005012", "005101-010012", "010101-015012"], None))
        # 8. HadGEM3-GC31-LL historical r1i1p1f3 (1960-1989) for 1970-1979 aerosol/GHG fingerprint audit
        for v in ["tas", "rtmt", "rsdt", "rsut", "rlut"]:
            specs.append(("HadGEM3_hist_r1_1960_89", "CMIP", "MOHC", "HadGEM3-GC31-LL", "historical", "r1i1p1f3", "Amon", v, "v20190624", ["195001-201412"], None))
        # 9. HadGEM3-GC31-LL piControl r1i1p1f1 (1850-2049, v20211103) for UKESM1-ice-LL control confounding audit
        for v in ["tas", "rtmt", "rlut", "rsdt", "rsut"]:
            specs.append(("HadGEM3_piC", "CMIP", "MOHC", "HadGEM3-GC31-LL", "piControl", "r1i1p1f1", "Amon", v, "v20211103", ["185001-194912", "195001-204912"], None))
        # Note: CESM2 AMOC (Omon/msftmz, basin 0 Atlantic+Arctic, z>=500 m, rho0=1026 kg/m^3; versions v20191120/v20190826/v20190320/v20210513/v20200528),
        # ocean surface heat uptake (Omon/hfds integrated with Ofx/areacello / A_Earth; versions v20191120/v20190425/v20190320),
        # and sftgif-weighted GrIS surface runoff/SMB (LImon/mrroIs & acabfIs, weighted by area_m2 * sftgif/100 per CMIP6
        # cell_methods="area: time: mean where ice_sheet"; versions v20191120/v20190425/v20190320/v20210513) are bundled in data/ts/.
    return specs

if __name__ == "__main__":
    # Note: to build data/aprp_clim2d.npz directly without downloading full time series,
    # run `python3 build_aprp_clim2d.py`.
    batches = sys.argv[1:] or ["cesm2_1pct"]
    all_specs = []
    for b in batches:
        all_specs.extend(build_specs(b))
    with ThreadPoolExecutor(max_workers=4) as pool:
        process_series_parallel(pool, all_specs)
    print(f"=== ALL DONE: {batches} ===", flush=True)

#!/usr/bin/env python3
"""Stream Southern Ocean subsurface TEMP and SALT (2050-2069, 4 mo/yr) from
NCAR CESM2-WACCM6 SSP245-TSMLT-GAUSS-LOWER-0.5 (raw/ single-year NetCDF4 files)
via fsspec + h5py HTTP Range requests (only Southern Ocean chunks!).

Saves compact sector-averaged depth-band means to data/cesm2_ocn3d_LOWER-0.5.json.
"""
import os, json, time, argparse
import fsspec, h5py, numpy as np

BASE = "https://ncar-cesm2-arise.s3.us-east-2.amazonaws.com"
FILL_CUT = 1e20

OCN_SECTORS = {
    "SO_60":       (0.0, 360.0, -60.0),
    "SO_65":       (0.0, 360.0, -65.0),
    "Amundsen":    (225.0, 265.0, -68.0),
    "Amundsen_66": (225.0, 265.0, -66.0),
    "AP_Bell":     (265.0, 305.0, -63.0),
    "Weddell":     (305.0, 350.0, -65.0),
    "DML":         (350.0,  50.0, -65.0),
    "Amery_EAISW": ( 50.0, 100.0, -64.0),
    "Wilkes_Aur":  (100.0, 165.0, -63.0),
    "Ross":        (165.0, 225.0, -70.0),
}
DEPTH_BANDS = {
    "0_100":   (0.0, 100.0),
    "200_500": (200.0, 500.0),
    "300_600": (300.0, 600.0),
    "400_700": (400.0, 700.0),
}

def lon_mask(lon2, lat2, lon_min, lon_max, lat_max):
    lm = (lon2 >= lon_min) & (lon2 < lon_max) if lon_min <= lon_max else (lon2 >= lon_min) | (lon2 < lon_max)
    return lm & (lat2 < lat_max)

def read_one_year(url, var, mos, grid_cache):
    ny_keep = 46
    with fsspec.open(url, mode="rb", cache_type="bytes", block_size=2**20) as fo:
        with h5py.File(fo, "r") as h:
            if not grid_cache:
                z_t = h["z_t"][:].astype(np.float64) / 100.0
                dz = h["dz"][:].astype(np.float64) / 100.0
                tlat = h["TLAT"][:ny_keep, :].astype(np.float64)
                tlon = h["TLONG"][:ny_keep, :].astype(np.float64)
                tarea = h["TAREA"][:ny_keep, :].astype(np.float64) / 1e4
                kmt = h["KMT"][:ny_keep, :].astype(np.float64)
                ht = h["HT"][:ny_keep, :].astype(np.float64) / 100.0
                masks = {}
                for s, cfg in OCN_SECTORS.items():
                    m = lon_mask(tlon, tlat, *cfg) & (kmt > 0)
                    masks[f"{s}_all"] = m
                    masks[f"{s}_shelf"] = m & (ht < 2000.0)
                b_idx = {b: np.where((z_t >= z0) & (z_t <= z1))[0] for b, (z0, z1) in DEPTH_BANDS.items()}
                grid_cache.update({"dz": dz, "tarea": tarea, "masks": masks, "b_idx": b_idx})
            dz, ta, masks, b_idx = grid_cache["dz"], grid_cache["tarea"], grid_cache["masks"], grid_cache["b_idx"]
            ds = h[var]
            sf = float(ds.attrs.get("scale_factor", 1.0))
            ao = float(ds.attrs.get("add_offset", 0.0))
            acc = {}
            for mo in mos:
                arr = ds[mo, :40, :ny_keep, :].astype(np.float32) * sf + ao
                arr = np.where(np.abs(arr) > FILL_CUT, np.nan, arr)
                for b, idx in b_idx.items():
                    sub = arr[idx]
                    wz = dz[idx][:, None, None]
                    fin = np.isfinite(sub)
                    num2d = np.sum(np.where(fin, sub, 0.0) * wz, axis=0)
                    den2d = np.sum(fin * wz, axis=0)
                    for sk, m2d in masks.items():
                        wt = ta * m2d
                        den = float(np.sum(den2d * wt))
                        val = float(np.sum(num2d * wt) / den) if den > 0 else np.nan
                        k = f"{sk}__{b}"
                        acc[k] = acc.get(k, 0.0) + val
            return {k: round(v / len(mos), 5) for k, v in acc.items()}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--members", default="001,002,003,004,005,006")
    ap.add_argument("--years", default="2050,2053,2056,2059,2062,2065,2068,2069")
    ap.add_argument("--months", default="0,3,6,9")
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"))
    args = ap.parse_args()
    mems = [x.strip() for x in args.members.split(",") if x.strip()]
    years = [int(x) for x in args.years.split(",")]
    mos = [int(x) for x in args.months.split(",")]
    out_p = os.path.join(args.outdir, "cesm2_ocn3d_LOWER-0.5.json")
    data = json.load(open(out_p)) if os.path.exists(out_p) else {"experiment": "LOWER-0.5", "years": years, "months_sampled": mos, "members": {}}
    grid_cache = {}
    for m in mems:
        if m in data["members"] and "TEMP" in data["members"][m] and "SALT" in data["members"][m]:
            print(f"[skip L05-3d] {m}", flush=True)
            continue
        t0 = time.time()
        mrec = {"TEMP": {}, "SALT": {}}
        for var in ("TEMP", "SALT"):
            for yr in years:
                url = f"{BASE}/raw/b.e21.BW.f09_g17.SSP245-TSMLT-GAUSS-LOWER-0.5.{m}/ocn/proc/tseries/month_1/b.e21.BW.f09_g17.SSP245-TSMLT-GAUSS-LOWER-0.5.{m}.pop.h.{var}.{yr}01-{yr}12.nc"
                mrec[var][str(yr)] = read_one_year(url, var, mos, grid_cache)
        data["members"][m] = mrec
        json.dump(data, open(out_p, "w"))
        print(f"[done L05-3d] {m}: Am_shelf 400-700m T(2065)={mrec['TEMP']['2065']['Amundsen_shelf__400_700']:.3f} C ({time.time()-t0:.1f}s)", flush=True)

if __name__ == "__main__":
    main()

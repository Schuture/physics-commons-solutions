#!/usr/bin/env python3
"""Download (if needed) and build South America 1.0 deg UTrack ERA5 moisture
recycling matrices from Tuinenburg, Theeuwen & Staal (2020), PANGAEA
10.1594/PANGAEA.912710, and match them to the 416-cell Wunderling (2026) grid
and the 802-cell Greater Amazon + Guiana Shield domain (-20S..+9N, -77W..-50W).

Usage:
  python3 code/00b_build_utrack_data.py

Environment variables (optional):
  UTRACK_RAW_DIR   Directory to read/cache raw monthly utrack_climatology_1.0_MM.nc
                   files (default: ./raw_data/utrack). Missing months are fetched
                   from https://hs.pangaea.de/Maps/Tuinenburg-etal_2020/.
  UTRACK_KEEP_RAW  Set to "1" to retain the ~900 MB raw monthly global NetCDF
                   files after slicing; default "0" deletes each downloaded month
                   immediately after slicing to save disk space.
  UTRACK_SA_NPZ    Path to write intermediate 1295-cell South America matrix
                   (default: ./raw_data/utrack_sa_1deg.npz).
"""
import os
import urllib.request
import h5py
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import cKDTree

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)

RAW_DIR = os.environ.get("UTRACK_RAW_DIR", "./raw_data/utrack")
KEEP_RAW = os.environ.get("UTRACK_KEEP_RAW", "0") == "1"
SA_NPZ = os.environ.get("UTRACK_SA_NPZ", "./raw_data/utrack_sa_1deg.npz")
UTRACK_URL_TMPL = "https://hs.pangaea.de/Maps/Tuinenburg-etal_2020/utrack_climatology_1.0_{m:02d}.nc"


def slice_utrack_month(nc_path):
    """Decode one monthly 1.0 deg UTrack global NetCDF and return SA (tgt, src) fraction."""
    lut = np.exp(-0.1 * np.arange(256, dtype=np.float64))
    lut[255] = 0.0
    with h5py.File(nc_path, "r") as f:
        slat = f["sourcelat"][:].astype(np.float64)
        slon = f["sourcelon"][:].astype(np.float64)
        tlat = f["targetlat"][:].astype(np.float64)
        tlon = f["targetlon"][:].astype(np.float64)
        slon_w = np.where(slon > 180.0, slon - 360.0, slon)
        tlon_w = np.where(tlon > 180.0, tlon - 360.0, tlon)

        s_la = np.where((slat >= -22.0) & (slat <= 12.0))[0]
        s_lo = np.where((slon_w >= -82.0) & (slon_w <= -46.0))[0]
        t_la = np.where((tlat >= -22.0) & (tlat <= 12.0))[0]
        t_lo = np.where((tlon_w >= -82.0) & (tlon_w <= -46.0))[0]
        assert len(s_la) == 35 and len(s_lo) == 37

        raw_sa = f["moisture_flow"][s_la[0]:s_la[-1] + 1, s_lo[0]:s_lo[-1] + 1, :, :]
        fp = lut[raw_sa]  # (35, 37, 180, 360)
        rowsum = fp.sum(axis=(2, 3), keepdims=True)
        fp_norm = np.where(rowsum > 0.0, fp / np.maximum(rowsum, 1e-15), 0.0)
        fp_sa = fp_norm[:, :, t_la[0]:t_la[-1] + 1, t_lo[0]:t_lo[-1] + 1]
        sa_ret = float(fp_sa.sum(axis=(2, 3)).mean())

        LAT_g, LON_g = np.meshgrid(slat[s_la], slon_w[s_lo], indexing="ij")
        R_tgt_src = fp_sa.reshape(len(s_la) * len(s_lo), len(t_la) * len(t_lo)).T.astype(np.float32)
        return LAT_g.ravel(), LON_g.ravel(), R_tgt_src, sa_ret


def build_utrack_sa_1deg():
    os.makedirs(RAW_DIR, exist_ok=True)
    os.makedirs(os.path.dirname(os.path.abspath(SA_NPZ)), exist_ok=True)
    R_all = None
    ulat = ulon = None
    rets = []
    for m in range(1, 13):
        fn = os.path.join(RAW_DIR, f"utrack_climatology_1.0_{m:02d}.nc")
        downloaded = False
        if not os.path.exists(fn):
            url = UTRACK_URL_TMPL.format(m=m)
            print(f"[Month {m:02d}/12] Downloading {url} ...", flush=True)
            urllib.request.urlretrieve(url, fn)
            downloaded = True
        else:
            print(f"[Month {m:02d}/12] Reading cached {fn} ...", flush=True)
        lat_m, lon_m, R_m, ret_m = slice_utrack_month(fn)
        if R_all is None:
            ulat, ulon = lat_m, lon_m
            R_all = np.zeros((12, len(ulat), len(ulat)), dtype=np.float32)
        R_all[m - 1] = R_m
        rets.append(ret_m)
        print(f"  -> Month {m:02d} sliced ({R_m.shape}), SA retention={ret_m:.4f}", flush=True)
        if downloaded and not KEEP_RAW:
            os.remove(fn)

    np.savez_compressed(SA_NPZ, lat=ulat, lon=ulon, R=R_all, sa_retention=np.array(rets))
    print(f"Wrote {SA_NPZ} ({os.path.getsize(SA_NPZ)/1e6:.2f} MB), SA retention min={min(rets):.3f} max={max(rets):.3f}", flush=True)
    return ulat, ulon, R_all


def build_utrack_matched_416(ulat, ulon, R_ut):
    bundle_path = os.path.join(DATA_DIR, "amazon_amoc_bundle.npz")
    d = np.load(bundle_path)
    lat = d["lat_w"].astype(np.float64)
    lon = d["lon_w"].astype(np.float64)
    area = np.cos(np.deg2rad(lat))
    P_20 = d["P_2020"].astype(np.float64)
    E_20 = d["E_2020"].astype(np.float64)
    M_20 = d["M_2020"].astype(np.float64)
    clat, clon = d["c_lat"].astype(np.float64), d["c_lon"].astype(np.float64)

    R_ut64 = R_ut.astype(np.float64)
    uarea = np.cos(np.deg2rad(ulat))
    tree = cKDTree(np.column_stack([ulat, ulon]))
    _, nn = tree.query(np.column_stack([lat, lon]))

    R_ut_416_raw = np.zeros((12, len(lat), len(lat)), dtype=np.float64)
    for m in range(12):
        fp_sub = R_ut64[m][np.ix_(nn, nn)]
        R_ut_416_raw[m] = fp_sub * (area[None, :] / area[:, None])

    M_ut_416 = R_ut_416_raw * E_20[:, None, :]
    for m in range(12):
        rsum = M_ut_416[m].sum(axis=1)
        lim = 0.90 * np.maximum(P_20[m], 0.0)
        M_ut_416[m] *= np.where(rsum > lim, lim / np.maximum(rsum, 1e-12), 1.0)[:, None]
        csum = M_ut_416[m].sum(axis=0)
        M_ut_416[m] *= np.where(csum > E_20[m], E_20[m] / np.maximum(csum, 1e-12), 1.0)[None, :]
    R_ut_416 = M_ut_416 / np.maximum(E_20[:, None, :], 1e-9)

    # Extended Greater Amazon + Guiana Shield domain (-20S..+9N, -77W..-50W, excluding NE Atlantic ocean)
    pts_u = np.column_stack([ulat, ulon])
    p0_u = RegularGridInterpolator((clat, clon), d["cesm_P_on"], bounds_error=False, fill_value=np.nan)(pts_u)
    p1_u = RegularGridInterpolator((clat, clon), d["cesm_P_off"], bounds_error=False, fill_value=np.nan)(pts_u)
    e0_u = RegularGridInterpolator((clat, clon), d["cesm_E_on"], bounds_error=False, fill_value=np.nan)(pts_u)
    e1_u = RegularGridInterpolator((clat, clon), d["cesm_E_off"], bounds_error=False, fill_value=np.nan)(pts_u)

    ext_mask = (ulat >= -20.0) & (ulat <= 9.0) & (ulon >= -77.0) & (ulon <= -50.0) & np.isfinite(p0_u)
    ne_ocean = ((ulat > 1.0) & (ulon > -50.5)) | ((ulat > 3.5) & (ulon > -52.5)) | \
               ((ulat > 5.5) & (ulon > -55.0)) | ((ulat > 7.0) & (ulon > -58.5)) | ((ulat > 8.5) & (ulon > -61.0))
    ext_mask = ext_mask & (~ne_ocean)
    ei = np.where(ext_mask)[0]
    elat, elon, earea = ulat[ei], ulon[ei], uarea[ei]
    p0_s, p1_s, e0_s, e1_s = p0_u[ei], p1_u[ei], e0_u[ei], e1_u[ei]

    R_ext_m = np.zeros((12, len(ei), len(ei)), dtype=np.float64)
    for m in range(12):
        R_ext_m[m] = R_ut64[m][np.ix_(ei, ei)] * (earea[None, :] / earea[:, None])

    out_path = os.path.join(DATA_DIR, "utrack_matched_416.npz")
    np.savez_compressed(
        out_path,
        R_ut_416=R_ut_416.astype(np.float32),
        ext_lat=elat, ext_lon=elon, ext_area=earea,
        ext_P0_cesm=p0_s, ext_P1_cesm=p1_s,
        ext_E0_cesm=e0_s, ext_E1_cesm=e1_s,
        ext_R_m=R_ext_m.astype(np.float32),
    )
    corr = float(np.corrcoef(M_20.sum(0).ravel(), M_ut_416.sum(0).ravel())[0, 1])
    frat = float(M_ut_416.sum() / M_20.sum())
    imp = float((M_ut_416.sum(0).sum(1) / P_20.sum(0)).mean())
    print(f"Wrote {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB), n_ext={len(ei)}")
    print(f"Cross-check vs W26: matrix_corr_ann={corr:.4f}, annual_flow_ratio={frat:.4f}, imp/P={imp:.4f}", flush=True)


def main():
    if os.path.exists(SA_NPZ):
        print(f"Loading existing {SA_NPZ} ...", flush=True)
        u = np.load(SA_NPZ)
        ulat, ulon, R_ut = u["lat"], u["lon"], u["R"]
    else:
        ulat, ulon, R_ut = build_utrack_sa_1deg()
    build_utrack_matched_416(ulat, ulon, R_ut)


if __name__ == "__main__":
    main()

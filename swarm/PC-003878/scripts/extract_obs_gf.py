#!/usr/bin/env python3
"""Extract and verify all 8 Green's function matrices and 5 observed SST + HadCRUT5 datasets."""
import argparse
import os
import h5py
import numpy as np
from datetime import datetime, timedelta
from scipy.io import netcdf_file

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(BASE_DIR, "raw_cache", "processed")


def sorted_cell_bounds(lat):
    """Build exact monotonic latitude cell bounds clipped to [-90, 90] for a 1D lat array (ascending)."""
    assert np.all(np.diff(lat) > 0), "lat must be ascending"
    n = len(lat)
    mids = 0.5 * (lat[:-1] + lat[1:])
    bnds = np.empty((n, 2), dtype=float)
    bnds[0, 0] = -90.0
    bnds[1:, 0] = mids
    bnds[:-1, 1] = mids
    bnds[-1, 1] = 90.0
    bnds = np.clip(bnds, -90.0, 90.0)
    return bnds


def cell_area_frac(lat, lon):
    """Exact fractional spherical area w_ij summing to 1.0 over the full globe."""
    lb = sorted_cell_bounds(lat)
    w_lat = 0.5 * (np.sin(np.deg2rad(lb[:, 1])) - np.sin(np.deg2rad(lb[:, 0])))
    w = np.broadcast_to(w_lat[:, None], (len(lat), len(lon))) / float(len(lon))
    assert abs(w.sum() - 1.0) < 1e-12, f"Area sum={w.sum()}"
    return w


def standardize_grid(lat, lon, arr):
    """Sort lat S->N and wrap lon to [0, 360) ascending. arr has shape (..., nlat, nlon)."""
    lat = np.asarray(lat, dtype=float)
    lon = np.asarray(lon, dtype=float)
    arr = np.asarray(arr, dtype=float)
    if lat[0] > lat[-1]:
        lat = lat[::-1]
        arr = arr[..., ::-1, :]
    lon_w = np.mod(lon, 360.0)
    order = np.argsort(lon_w)
    lon = lon_w[order]
    arr = arr[..., :, order]
    return lat, lon, arr


def conservative_regrid_2d(src_lat, src_lon, src, tgt_lat, tgt_lon, min_valid_frac=0.5):
    """
    Area-weighted conservative regridding of 2D or (T, nlat, nlon) field from regular lat-lon src to tgt.
    NaNs are excluded from numerator and denominator; output is NaN if valid area fraction < min_valid_frac.
    """
    src_b = sorted_cell_bounds(src_lat)
    tgt_b = sorted_cell_bounds(tgt_lat)
    s_sin = np.sin(np.deg2rad(src_b))
    t_sin = np.sin(np.deg2rad(tgt_b))
    # Lat overlap matrix (ntgt_lat, nsrc_lat)
    lo = np.maximum(t_sin[:, 0:1], s_sin[None, :, 0])
    hi = np.minimum(t_sin[:, 1:2], s_sin[None, :, 1])
    W_lat = np.maximum(0.0, hi - lo)
    W_lat /= (t_sin[:, 1:2] - t_sin[:, 0:1])

    # Lon bounds (periodic on [0, 360))
    def lon_bounds(lon):
        dl = np.median(np.diff(lon))
        lb = np.empty((len(lon), 2), dtype=float)
        lb[:, 0] = lon - 0.5 * dl
        lb[:, 1] = lon + 0.5 * dl
        return lb

    sl = lon_bounds(src_lon)
    tl = lon_bounds(tgt_lon)
    W_lon = np.zeros((len(tgt_lon), len(src_lon)), dtype=float)
    for shift in (-360.0, 0.0, 360.0):
        lo = np.maximum(tl[:, 0:1], (sl[:, 0] + shift)[None, :])
        hi = np.minimum(tl[:, 1:2], (sl[:, 1] + shift)[None, :])
        W_lon += np.maximum(0.0, hi - lo)
    W_lon /= (tl[:, 1:2] - tl[:, 0:1])

    orig_ndim = src.ndim
    if orig_ndim == 2:
        src3 = src[None, :, :]
    else:
        src3 = src
    valid = np.isfinite(src3).astype(float)
    val = np.where(np.isfinite(src3), src3, 0.0)
    # Apply separable weights: (T, sy, sx) -> (T, ty, tx)
    num = np.einsum("ij,tjk,lk->til", W_lat, val, W_lon, optimize=True)
    den = np.einsum("ij,tjk,lk->til", W_lat, valid, W_lon, optimize=True)
    out = np.where(den >= min_valid_frac, num / np.maximum(den, 1e-12), np.nan)
    return out[0] if orig_ndim == 2 else out


def extract_gfs(gf_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    out = {}
    gfmip_models = ["cam4", "cam5", "canesm5", "echam6", "gfdlam4", "hadcm3"]
    print("=== Extracting GFMIP Green's functions ===")
    for m in gfmip_models:
        with h5py.File(os.path.join(gf_dir, f"{m}.nc"), "r") as f:
            lat = np.array(f["latitude"][:], float)
            lon = np.array(f["longitude"][:], float)
            for v in ["spatial_feedbacks_from_both", "spatial_feedbacks_from_warming", "spatial_feedbacks_from_cooling"]:
                if v in f:
                    a = np.array(f[v][:], float)
                    a[(np.abs(a) > 1e5) | ~np.isfinite(a)] = np.nan
                    # Set exact 0 land cells to NaN
                    a[a == 0.0] = np.nan
                    la, lo, aa = standardize_grid(lat, lon, a)
                    w = cell_area_frac(la, lo)
                    f_oc = float(np.sum(w[np.isfinite(aa)]))
                    int_g = float(np.nansum(aa * w))
                    tag = v.replace("spatial_feedbacks_from_", "")
                    out[f"{m}_{tag}_lat"] = la
                    out[f"{m}_{tag}_lon"] = lo
                    out[f"{m}_{tag}_G"] = aa.astype(np.float32)
                    if tag == "both" or m == "cam4":
                        print(f"  {m:8s} ({tag:7s}): shape={aa.shape}, f_ocean={f_oc:.4f}, sum(G*w)={int_g:+.4f}, ocean_mean={int_g/f_oc:+.4f}")

    print("=== Extracting Zhou 2017 & 2020 (CAM5) ===")
    for tag, fn, vars_list in [
        ("zhou2017", "Zhou_etal_2017_GreensFunction.nc", ["PL", "LR", "WV", "CL", "TA", "TS"]),
        ("zhou2020", "Zhou_etal_2020_GreensFunction.nc", ["NET", "PL", "LR", "WV", "CLD", "SWCLD", "LWCLD", "ALB", "RH", "PL_RH", "LR_RH", "TS"]),
    ]:
        with h5py.File(os.path.join(gf_dir, fn), "r") as f:
            lat = np.array(f["lat"][:], float)
            lon = np.array(f["lon"][:], float)
            for v in vars_list:
                a = np.array(f[v][:], float)
                a[(np.abs(a) > 1e5) | ~np.isfinite(a)] = np.nan
                la, lo, aa = standardize_grid(lat, lon, a)
                w = cell_area_frac(la, lo)
                # Convert extensive (W m-2 K-1 per grid cell) to intensive by dividing by cell fraction w_ij
                aa[aa == 0.0] = np.nan
                G_int = aa / w
                out[f"{tag}_{v}_G"] = G_int.astype(np.float32)
            out[f"{tag}_lat"] = la
            out[f"{tag}_lon"] = lo
            if tag == "zhou2020":
                s_net = float(np.nansum(out[f"{tag}_NET_G"] * w))
                s_ts = float(np.nansum(out[f"{tag}_TS_G"] * w))
                print(f"  zhou2020: sum(NET*w)={s_net:+.4f}, sum(TS*w)={s_ts:+.4f}, NET/TS={s_net/s_ts:+.4f}")
            else:
                s_net = sum(float(np.nansum(out[f"{tag}_{k}_G"] * w)) for k in ["PL", "LR", "WV", "CL"])
                s_ts = float(np.nansum(out[f"{tag}_TS_G"] * w))
                print(f"  zhou2017: sum((PL+LR+WV+CL)*w)={s_net:+.4f}, sum(TS*w)={s_ts:+.4f}, ratio={s_net/s_ts:+.4f}")

    np.savez_compressed(os.path.join(out_dir, "gf_native.npz"), **out)
    print(f"Saved gf_native.npz ({os.path.getsize(os.path.join(out_dir, 'gf_native.npz'))/1e6:.2f} MB)")


def parse_time(vals, units_bytes):
    u = units_bytes.decode() if isinstance(units_bytes, bytes) else str(units_bytes)
    parts = u.split("since")[1].strip().split()[0].split("-")
    base = datetime(int(parts[0]), int(parts[1]), int(parts[2]))
    yrs = np.array([(base + timedelta(days=float(v))).year for v in vals], dtype=int)
    mos = np.array([(base + timedelta(days=float(v))).month for v in vals], dtype=int)
    return yrs, mos


def annual_mean_complete(data, yrs, mos, min_months=12):
    uy = np.unique(yrs)
    keep_y = []
    arrs = []
    for y in uy:
        idx = np.where(yrs == y)[0]
        if len(idx) >= min_months:
            sub = data[idx]
            with np.errstate(invalid="ignore"):
                am = np.nanmean(sub, axis=0)
            # require at least 10 valid months per cell
            cnt = np.sum(np.isfinite(sub), axis=0)
            am[cnt < min(10, min_months)] = np.nan
            keep_y.append(y)
            arrs.append(am.astype(np.float32))
    return np.array(keep_y, dtype=int), np.stack(arrs, axis=0)


def extract_obs(sst_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    # Common target 2.5 deg grid (72 x 144) AND also 5 deg grid for Kaplan/HadCRUT5
    tgt_lat_2p5 = np.linspace(-88.75, 88.75, 72)
    tgt_lon_2p5 = np.linspace(1.25, 358.75, 144)

    out = {"tgt_lat_2p5": tgt_lat_2p5, "tgt_lon_2p5": tgt_lon_2p5}
    specs = [
        ("ersst_v5", "ersst_v5.nc", "sst", "lat", "lon", False),
        ("cobe1", "cobe1.nc", "sst", "lat", "lon", False),
        ("cobe2", "cobe2.nc", "sst", "lat", "lon", False),
        ("hadisst", "hadisst.nc", "sst", "latitude", "longitude", True),
        ("kaplan", "kaplan.nc", "sst", "lat", "lon", False),
        ("hadcrut5", "hadcrut5.nc", "tas_mean", "latitude", "longitude", False),
    ]
    print("\n=== Extracting observed SST datasets (+ HadCRUT5) ===")
    for name, fn, vname, latn, lonn, is_hadisst in specs:
        p = os.path.join(sst_dir, fn)
        try:
            with h5py.File(p, "r") as f:
                t = f["time"][:]; tu = f["time"].attrs["units"]
                lat = f[latn][:]; lon = f[lonn][:]
                data = np.array(f[vname][:], dtype=np.float32)
        except Exception:
            with netcdf_file(p, "r", mmap=False) as f:
                t = f.variables["time"].data.copy(); tu = f.variables["time"]._attributes["units"]
                lat = f.variables[latn].data.copy(); lon = f.variables[lonn].data.copy()
                data = np.array(f.variables[vname].data.copy(), dtype=np.float32)
        yrs, mos = parse_time(t, tu)
        # Mask fill/sentinel values
        data[(np.abs(data) > 500.0) | (data < -50.0) | ~np.isfinite(data)] = np.nan
        if is_hadisst:
            # HadISST sets sea-ice covered grid cells to -1000 (already masked above).
            # Check if any residual -1.8 values behave properly; keep ocean ice-covered cells at -1.8 C
            pass
        lat, lon, data = standardize_grid(lat, lon, data)
        # Keep only complete years (12 months)
        uy, ann = annual_mean_complete(data, yrs, mos, min_months=12)
        # Save both 2.5 deg (except kaplan/hadcrut5 native 5 deg) and native for ersst (for resolution check)
        if name == "ersst_v5":
            out["ersst_v5_nat_lat"] = lat
            out["ersst_v5_nat_lon"] = lon
            out["ersst_v5_nat_years"] = uy
            out["ersst_v5_nat_ann"] = ann.astype(np.float32)
        if name in ("kaplan", "hadcrut5"):
            out[f"{name}_lat"] = lat
            out[f"{name}_lon"] = lon
            out[f"{name}_years"] = uy
            out[f"{name}_ann"] = ann.astype(np.float32)
            # Also track climatology for anomaly check
            w = cell_area_frac(lat, lon)
            ann_use = ann
        else:
            # Regrid to 2.5 deg first
            reg = conservative_regrid_2d(lat, lon, ann, tgt_lat_2p5, tgt_lon_2p5, min_valid_frac=0.5)
            out[f"{name}_lat"] = tgt_lat_2p5
            out[f"{name}_lon"] = tgt_lon_2p5
            out[f"{name}_years"] = uy
            out[f"{name}_ann"] = reg.astype(np.float32)
            # Also compute 1.25 deg for cobe2 and hadisst for resolution convergence test!
            if name in ("cobe2", "hadisst"):
                tl1 = np.linspace(-89.375, 89.375, 144)
                tn1 = np.linspace(0.625, 359.375, 288)
                # Store 1.25 deg annual 1871-2025 arrays in out_dir for grid-convergence check
                sel = (uy >= 1871) & (uy <= 2025)
                reg1 = conservative_regrid_2d(lat, lon, ann[sel], tl1, tn1, min_valid_frac=0.5)
                np.savez_compressed(
                    os.path.join(out_dir, f"{name}_1p25.npz"),
                    lat=tl1, lon=tn1, years=uy[sel], ann=reg1.astype(np.float32),
                )
            w = cell_area_frac(tgt_lat_2p5, tgt_lon_2p5)
            ann_use = reg

        # Sanity check: global mean SST trend 1900-2020 (K/century) & 1980-2020 (K/decade)
        m60 = (np.abs(out[f"{name}_lat"]) <= 60)[:, None] & np.all(np.isfinite(ann_use[(uy >= 1900) & (uy <= 2020)]), axis=0)
        gm = np.nansum(ann_use * w * m60, axis=(1, 2)) / np.sum(w * m60)
        s1 = (uy >= 1900) & (uy <= 2020)
        tr_c = np.polyfit(uy[s1], gm[s1], 1)[0] * 100
        s2 = (uy >= 1980) & (uy <= 2020)
        tr_d = np.polyfit(uy[s2], gm[s2], 1)[0] * 10
        print(f"  {name:10s}: {uy[0]}-{uy[-1]} (n={len(uy)}), 60S-60N valid_frac={np.sum(w*m60):.3f}, trend 1900-2020={tr_c:+.3f} K/cent, 1980-2020={tr_d:+.3f} K/dec")

    np.savez_compressed(os.path.join(out_dir, "obs_sst_annual.npz"), **out)
    print(f"Saved obs_sst_annual.npz ({os.path.getsize(os.path.join(out_dir, 'obs_sst_annual.npz'))/1e6:.2f} MB)")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gf-dir", default=os.path.join(BASE_DIR, "raw_cache", "gf"))
    ap.add_argument("--sst-dir", default=os.path.join(BASE_DIR, "raw_cache", "sst"))
    ap.add_argument("--out-dir", default=OUT_DIR)
    args = ap.parse_args()
    if os.path.isdir(args.gf_dir):
        extract_gfs(args.gf_dir, args.out_dir)
    if os.path.isdir(args.sst_dir):
        extract_obs(args.sst_dir, args.out_dir)


if __name__ == "__main__":
    main()

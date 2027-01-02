#!/usr/bin/env python3
"""
Pillar 1: Process CERES-EBAF Ed4.2.1 (2000-03 to 2025-09), CERES-EBAF Ed4.2 (2000-03 to 2023-10),
NOAA ERSSTv5, NASA GISTEMP, IGCC ClimateIndicator ERF (1750-2025), and CICERO TOA Albedo/SurfT kernels.
Saves compact, self-contained reduced datasets to data/.
"""
import os, glob, json
import h5py
import numpy as np
import pandas as pd
from scipy.io import netcdf_file
from scipy.interpolate import RegularGridInterpolator

TMP = os.environ.get("EEI_TMP", ".tmp/eei")
OUT = os.environ.get("EEI_OUT", "data")
STAGE = os.environ.get("EEI_STAGE", OUT)
os.makedirs(OUT, exist_ok=True)
os.makedirs(STAGE, exist_ok=True)

# 16 Standardized Physical Regions (lon in [0, 360))
REGIONS = {
    "GLB":     (-90,  90,   0, 360),
    "NH":      (  0,  90,   0, 360),
    "SH":      (-90,   0,   0, 360),
    "TROP":    (-30,  30,   0, 360),
    "NH_TROP": (  0,  30,   0, 360),
    "SH_TROP": (-30,   0,   0, 360),
    "NH_MID":  ( 30,  60,   0, 360),
    "SH_MID":  (-60, -30,   0, 360),
    "ARCTIC":  ( 60,  90,   0, 360),
    "ANTARC":  (-90, -60,   0, 360),
    "EPAC_SC": (-30,  35, 210, 290),
    "WPAC":    (-20,  20, 110, 180),
    "NPAC":    ( 25,  60, 150, 245),
    "NATL":    ( 15,  65, 280, 360),
    "EASIA":   ( 15,  50, 100, 150),
    "SO":      (-65, -40,   0, 360),
}

def make_lat_weights(lat, lat_bnds=None):
    if lat_bnds is not None:
        w = np.abs(np.sin(np.deg2rad(lat_bnds[:, 1])) - np.sin(np.deg2rad(lat_bnds[:, 0])))
    else:
        edges = np.zeros(len(lat) + 1)
        edges[1:-1] = 0.5 * (lat[:-1] + lat[1:])
        edges[0] = -90.0 if lat[0] < lat[-1] else 90.0
        edges[-1] = 90.0 if lat[0] < lat[-1] else -90.0
        w = np.abs(np.sin(np.deg2rad(edges[1:])) - np.sin(np.deg2rad(edges[:-1])))
    return w / w.sum()

def region_means_2d(arr, lat, lon, w_lat):
    """arr: (T, nlat, nlon), lon in [0,360). Returns dict[reg] -> (T,) array."""
    lon360 = np.mod(lon, 360.0)
    W2 = w_lat[:, None] * np.ones((1, len(lon360)))
    res = {}
    for name, (la0, la1, lo0, lo1) in REGIONS.items():
        mlat = (lat >= la0) & (lat <= la1)
        if lo0 == 0 and lo1 == 360:
            mlon = np.ones(len(lon360), dtype=bool)
        else:
            mlon = (lon360 >= lo0) & (lon360 <= lo1)
        sub_w = W2[np.ix_(mlat, mlon)]
        sub_a = arr[:, mlat, :][:, :, mlon]
        valid = np.isfinite(sub_a)
        num = np.where(valid, sub_a * sub_w[None, :, :], 0.0).sum(axis=(1, 2))
        den = np.where(valid, sub_w[None, :, :], 0.0).sum(axis=(1, 2))
        res[name] = np.where(den > 0, num / den, np.nan)
    return res

def regrid_to_5deg(arr, lat, lon):
    """Area-weighted conservative-like binning onto 36x72 (5-deg) grid (-87.5..87.5, 2.5..357.5)."""
    lon360 = np.mod(lon, 360.0)
    lat_t = np.arange(-87.5, 90.0, 5.0)
    lon_t = np.arange(2.5, 360.0, 5.0)
    w_lat = make_lat_weights(lat)
    out = np.full((arr.shape[0], 36, 72), np.nan, dtype=np.float32)
    lat_bin = np.clip(np.floor((lat + 90.0) / 5.0).astype(int), 0, 35)
    lon_bin = np.clip(np.floor(lon360 / 5.0).astype(int), 0, 71)
    for i in range(36):
        mi = (lat_bin == i)
        if not np.any(mi): continue
        wi = w_lat[mi]
        sub_i = arr[:, mi, :]
        # weighted average over lat in bin
        vi = np.isfinite(sub_i)
        num_i = np.where(vi, sub_i * wi[None, :, None], 0.0).sum(axis=1)
        den_i = np.where(vi, wi[None, :, None], 0.0).sum(axis=1)
        z_i = np.where(den_i > 0, num_i / den_i, np.nan)
        for j in range(72):
            mj = (lon_bin == j)
            if not np.any(mj): continue
            out[:, i, j] = np.nanmean(z_i[:, mj], axis=1)
    return out, lat_t, lon_t

def process_ceres(edition):
    base = f"{TMP}/ceres"
    files = {}
    for p in glob.glob(f"{base}/{edition}__*.nc"):
        v = os.path.basename(p).split("__")[1].split("_")[0]
        files[v] = p
    def ld(v):
        with h5py.File(files[v], "r") as f:
            a = f[v][:].astype(np.float64)
            a[np.abs(a) > 1e15] = np.nan
            return a, f["lat"][:], f["lon"][:], f["lat_bnds"][:]
    rsdt, lat, lon, lb = ld("rsdt")
    rsut, _, _, _ = ld("rsut")
    rlut, _, _, _ = ld("rlut")
    rsutcs, _, _, _ = ld("rsutcs")
    rlutcs, _, _, _ = ld("rlutcs")
    rstcre, _, _, _ = ld("rstcre")
    rltcre, _, _, _ = ld("rltcre")
    rt, _, _, _ = ld("rt")
    n = min(len(rsdt), len(rsut), len(rlut), len(rsutcs), len(rlutcs), len(rstcre), len(rltcre), len(rt))
    w_lat = make_lat_weights(lat, lb)
    dates = pd.date_range("2000-03-01", periods=n, freq="MS")

    fields = {
        "N_all": rsdt[:n] - rsut[:n] - rlut[:n],
        "S_all": rsdt[:n] - rsut[:n],
        "L_all": -rlut[:n],
        "S_clr": rsdt[:n] - rsutcs[:n],
        "L_clr": -rlutcs[:n],
        "N_clr": rsdt[:n] - rsutcs[:n] - rlutcs[:n],
        "S_cre": rsutcs[:n] - rsut[:n],          # Method II (clr_t), matches CMIP6!
        "L_cre": rlutcs[:n] - rlut[:n],          # Method II (clr_t), matches CMIP6!
        "N_cre": (rsutcs[:n] - rsut[:n]) + (rlutcs[:n] - rlut[:n]),
        "S_cre_M1": rstcre[:n],
        "L_cre_M1": rltcre[:n],
        "rsdt": rsdt[:n],
    }

    # If Ed4.2.1 has surface rsds/rsus, compute surface-albedo SW radiative change via CICERO TOA albedo kernel!
    if "rsds" in files and "rsus" in files:
        rsds, _, _, _ = ld("rsds")
        rsus, _, _, _ = ld("rsus")
        # surface albedo where rsds > 1.0 W/m2
        alb = np.where(rsds[:n] > 1.0, np.clip(rsus[:n] / np.maximum(rsds[:n], 1e-6), 0.0, 1.0), np.nan)
        # Load CICERO TOA albedo kernel (W/m2 per 1% albedo? Let's inspect units!)
        with netcdf_file(f"{TMP}/github/cicero/toa_albedo.nc", "r", mmap=False) as kf:
            klat = kf.variables["lat"][:].copy()
            klon = kf.variables["lon"][:].copy()
            kvar = kf.variables["rftoa"][:].copy()  # (12, 64, 128)
            kunits = getattr(kf.variables["rftoa"], "units", b"")
            klong = getattr(kf.variables["rftoa"], "long_name", b"")
            print(f"CICERO toa_albedo kernel: shape={kvar.shape}, min={kvar.min():.3f}, max={kvar.max():.3f}, mean={kvar.mean():.3f}, units={kunits}, long={klong}")
        # Flip klat if descending
        if klat[0] > klat[-1]:
            klat = klat[::-1]
            kvar = kvar[:, ::-1, :]
        # Interpolate kernel to CERES 1x1 grid (periodic in lon)
        klon_ext = np.concatenate([klon[-1:] - 360.0, klon, klon[:1] + 360.0])
        kvar_ext = np.concatenate([kvar[:, :, -1:], kvar, kvar[:, :, :1]], axis=2)
        k_interp = np.zeros((12, len(lat), len(lon)), dtype=np.float64)
        glat, glon = np.meshgrid(lat, lon, indexing="ij")
        pts = np.stack([np.clip(glat, klat.min(), klat.max()), glon], axis=-1)
        for m in range(12):
            f_int = RegularGridInterpolator((klat, klon_ext), kvar_ext[m], bounds_error=False, fill_value=None)
            k_interp[m] = f_int(pts)
        # Check kernel magnitude: if mean ~ -1 to -3 W/m2 per 1% (0.01) albedo, then units are per 0.01 (1%); if mean ~ -100 to -300, units are per 1.0!
        scale = 100.0 if np.abs(k_interp).max() < 20.0 else 1.0
        print(f"  Using albedo kernel scale={scale} (max|K|={np.abs(k_interp).max():.3f})")
        # Compute monthly albedo anomaly relative to 2001-2024 climatology
        yr = dates.year.values
        mo = dates.month.values - 1
        clim_mask = (yr >= 2001) & (yr <= 2024)
        alb_clim = np.zeros((12, len(lat), len(lon)))
        for m in range(12):
            alb_clim[m] = np.nanmean(alb[clim_mask & (mo == m)], axis=0)
        d_alb = alb - alb_clim[mo]
        # Replace polar night NaN with 0 radiative forcing (since rsdt = 0 -> kernel = 0)
        dS_alb_all = np.where(np.isfinite(d_alb), k_interp[mo] * d_alb * scale, 0.0)
        # Note: CICERO pdrmip_toa_rtkv2_albedo is all-sky TOA kernel; estimate clear-sky ratio (~1/0.65) later too
        fields["S_alb_k"] = dS_alb_all
        fields["sfc_alb"] = np.where(np.isfinite(alb), alb, 0.0)

    # Save regional monthly time series CSV
    rows = []
    for k, arr in fields.items():
        rm = region_means_2d(arr, lat, lon, w_lat)
        for reg, ts in rm.items():
            for i in range(n):
                rows.append((dates[i].strftime("%Y-%m"), dates[i].year, dates[i].month, k, reg, float(ts[i])))
    df = pd.DataFrame(rows, columns=["ym", "year", "month", "var", "region", "val"])
    tag = edition.lower().replace("-", "_")
    df.to_csv(f"{OUT}/{tag}_regional_monthly.csv.gz", index=False, compression="gzip")

    # Save 5-deg gridded anomalies/fields for Ed4.2.1 (only core 7 vars + S_alb_k -> tiny!)
    if edition == "CERES-EBAF-4-2-1":
        g5 = {}
        for k in ["N_all", "S_all", "L_all", "S_clr", "L_clr", "S_cre", "L_cre", "S_alb_k"]:
            if k in fields:
                g5[k], lat5, lon5 = regrid_to_5deg(fields[k], lat, lon)
        np.savez_compressed(f"{STAGE}/ceres_ebaf_4_2_1_5deg.npz",
                            year=dates.year.values, month=dates.month.values,
                            lat=lat5, lon=lon5, **g5)
    print(f"Saved {edition}: {n} months ({dates[0].strftime('%Y-%m')} to {dates[-1].strftime('%Y-%m')})")

process_ceres("CERES-EBAF-4-2-1")
process_ceres("CERES-EBAF-4-2")

# Process NOAA ERSSTv5 (2000-01 onwards) -> regional monthly + 5-deg grid
print("\n=== PROCESSING ERSSTv5 ===")
ersst_path = f"{TMP}/obs/ersstv5.nc"
try:
    with h5py.File(ersst_path, "r") as f:
        print("ERSSTv5 keys (HDF5):", list(f.keys()))
        sst = f["sst"][:].astype(np.float64)
        lat_s = f["lat"][:] if "lat" in f else f["latitude"][:]
        lon_s = f["lon"][:] if "lon" in f else f["longitude"][:]
        t_s = f["time"][:]
        tunits = f["time"].attrs.get("units", b"")
        if isinstance(tunits, (bytes, np.bytes_)): tunits = tunits.decode()
except OSError:
    with netcdf_file(ersst_path, "r", mmap=False) as f:
        print("ERSSTv5 keys (NetCDF3):", list(f.variables.keys()))
        sst = f.variables["sst"][:].astype(np.float64).copy()
        lat_s = (f.variables["lat"][:] if "lat" in f.variables else f.variables["latitude"][:]).astype(np.float64).copy()
        lon_s = (f.variables["lon"][:] if "lon" in f.variables else f.variables["longitude"][:]).astype(np.float64).copy()
        t_s = f.variables["time"][:].astype(np.float64).copy()
        tunits = getattr(f.variables["time"], "units", b"")
        if isinstance(tunits, (bytes, np.bytes_)): tunits = tunits.decode()
if sst.ndim == 4:
    sst = sst[:, 0, :, :]
sst[(sst < -10) | (sst > 50) | (np.abs(sst) > 1e10)] = np.nan
print(f"  shape={sst.shape}, units={tunits}, lat={lat_s[0]}..{lat_s[-1]}, n_t={len(t_s)}")

tunits_l = str(tunits).lower()
if "seconds since 1970" in tunits_l:
    dt_raw = pd.to_datetime(t_s, unit="s", origin="1970-01-01")
    dates_s = pd.DatetimeIndex([pd.Timestamp(year=d.year, month=d.month, day=1) for d in dt_raw])
elif "days since 1800" in tunits_l:
    dt_raw = pd.to_datetime(t_s, unit="D", origin="1800-01-01")
    dates_s = pd.DatetimeIndex([pd.Timestamp(year=d.year, month=d.month, day=1) for d in dt_raw])
else:
    # NOAA PSL sst.mnmean.nc starts 1854-01-01 monthly
    dates_s = pd.date_range("1854-01-01", periods=len(t_s), freq="MS")
m2000 = dates_s >= "2000-01-01"
sst2000 = sst[m2000]
dates2000 = dates_s[m2000]
if lat_s[0] > lat_s[-1]:
    lat_s = lat_s[::-1]
    sst2000 = sst2000[:, ::-1, :]
w_s = make_lat_weights(lat_s)
rm_s = region_means_2d(sst2000, lat_s, lon_s, w_s)
# Also compute Tropical Pacific Pattern Index: T_WP - T_EP (West Pacific [5S-5N or 20S-20N, 110-180E] minus East Pacific [20S-20N, 210-280E])
# and Tropical Warm Pool index T# (mean SST of warmest 30% of 30S-30N minus mean 30S-30N, Fueglistaler 2019 / Dong 2019!)
t_trop = (lat_s >= -30) & (lat_s <= 30)
W_trop = w_s[t_trop, None] * np.ones((1, len(lon_s)))
sst_trop = sst2000[:, t_trop, :]
# Climatological top-30% warm pool mask (2001-2024 mean)
clim_trop = np.nanmean(sst_trop[(dates2000.year >= 2001) & (dates2000.year <= 2024)], axis=0)
valid_tr = np.isfinite(clim_trop)
q70 = np.nanpercentile(clim_trop[valid_tr], 70)
wp_mask = valid_tr & (clim_trop >= q70)
T_wp30 = np.array([np.nansum(sst_trop[i][wp_mask] * W_trop[wp_mask]) / np.nansum(W_trop[wp_mask]) for i in range(len(dates2000))])
T_trmean = rm_s["TROP"]
T_sharp = T_wp30 - T_trmean
T_grad = rm_s["WPAC"] - rm_s["EPAC_SC"]

srows = []
for reg, ts in list(rm_s.items()) + [("T_WP30", T_wp30), ("T_SHARP", T_sharp), ("T_WP_MINUS_EP", T_grad)]:
    for i in range(len(dates2000)):
        srows.append((dates2000[i].strftime("%Y-%m"), dates2000[i].year, dates2000[i].month, "sst", reg, float(ts[i])))
pd.DataFrame(srows, columns=["ym", "year", "month", "var", "region", "val"]).to_csv(
    f"{OUT}/ersstv5_regional_monthly.csv.gz", index=False, compression="gzip")
sst5, lat5, lon5 = regrid_to_5deg(sst2000, lat_s, lon_s)
np.savez_compressed(f"{STAGE}/ersstv5_5deg.npz", year=dates2000.year.values, month=dates2000.month.values,
                    lat=lat5, lon=lon5, sst=sst5)
print(f"Saved ERSSTv5: {len(dates2000)} months ({dates2000[0].strftime('%Y-%m')} to {dates2000[-1].strftime('%Y-%m')})")

# Copy compact IGCC ERF (including p05/p95 aggregates), GISTEMP, and Zelinka ECS/feedbacks JSON into data/
import shutil
for src, dst in [
    (f"{TMP}/github/ERF_best.csv", f"{OUT}/igcc_ERF_best.csv"),
    (f"{TMP}/github/ERF_best_aggregates.csv", f"{OUT}/igcc_ERF_best_aggregates.csv"),
    (f"{TMP}/github/ERF_p05.csv", f"{OUT}/igcc_ERF_p05.csv"),
    (f"{TMP}/github/ERF_p05_aggregates.csv", f"{OUT}/igcc_ERF_p05_aggregates.csv"),
    (f"{TMP}/github/ERF_p95.csv", f"{OUT}/igcc_ERF_p95.csv"),
    (f"{TMP}/github/ERF_p95_aggregates.csv", f"{OUT}/igcc_ERF_p95_aggregates.csv"),
    (f"{TMP}/obs/gistemp.csv", f"{OUT}/gistemp_monthly.csv"),
    (f"{TMP}/data_probe/zelinka_cmip56.json", f"{OUT}/zelinka_cmip56_ecs_fbks.json"),
]:
    shutil.copy2(src, dst)
print("Copied IGCC ERF, GISTEMP, and Zelinka CMIP6 JSON to data/")

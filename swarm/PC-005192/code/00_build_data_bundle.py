#!/usr/bin/env python3
"""Build compact, self-contained data bundle for PC-005192 reproduction.

Inputs (downloaded into ./.tmp/amazon-amoc/):
  - Wunderling et al. (2026) Nature Figshare 10.6084/m9.figshare.28191128:
      * 416-cell hydrological_year_average_conditions (mean & std P, E)
      * 416-cell monthly moisture recycling networks (ssp245 2020s baseline
        and ssp126 2090s sensitivity check)
      * 416-cell historical 1950-2014 P, E
      * 100 probabilistic adapt_fact samples (Beta(2.53, 2.53) on [0.75, 1.25])
  - van Westen et al. (2024) SA-AMOC-Collapse CESM1.0.5 Atmosphere & Ocean:
      * AMOC_transport_depth_0-1000m.nc (yr 1-2200)
      * PREC_EVAP_year_0001-0050.nc & 2151-2200.nc (annual, 50 yr each)
      * TEMP_2m_PSL_year_0001-0050.nc & 2151-2200.nc
      * Z3_UV_850_hPa_year_0001-0050.nc & 2151-2200.nc
      * ITCZ_year_0001-0050.nc & 2151-2200.nc
      * Climatology_regions_year_0001-0050.nc & 2151-2200.nc (index 1 = region 2, Amazon [-8,2]N x [-70,-60]W)
  - Optional: Tuinenburg et al. (2020) UTrack ERA5 2008-2016 1.0 deg slice
      (./.tmp/amazon-amoc/utrack_sa_1deg.npz)

Output:
  - submission/PC-005192/data/amazon_amoc_bundle.npz (compact, self-contained)
"""
import glob
import os
import h5py
import numpy as np

OUT_DIR = "submission/PC-005192/data"
os.makedirs(OUT_DIR, exist_ok=True)
TMP = "./.tmp/amazon-amoc"

# 1. Wunderling 416-cell baseline (calendar order: month01..month12 = Jan..Dec)
wdir = os.path.join(TMP, "wunderling", "amazon_code")
hc_files = sorted(glob.glob(os.path.join(wdir, "average_network/hydrological_year_average_conditions/average_both_1deg*.nc")))
hs_files = sorted(glob.glob(os.path.join(wdir, "average_network/hydrological_year_average_conditions/average_std_both_1deg*.nc")))
s20_files = sorted(glob.glob(os.path.join(wdir, "average_network/average_network/scenario_ssp245_decade2020_month*.nc")))
s90_files = sorted(glob.glob(os.path.join(wdir, "average_network/average_network/scenario_ssp126_decade2090_month*.nc")))
assert len(hc_files) == 12 and len(hs_files) == 12 and len(s20_files) == 12

with h5py.File(hc_files[0], "r") as f:
    lat_w = f["lat"][:].astype(np.float64)
    lon_w = f["lon"][:].astype(np.float64)

P_hydro = np.stack([h5py.File(f, "r")["prec"][:] for f in hc_files], axis=0).astype(np.float64)
E_hydro = np.stack([h5py.File(f, "r")["evap"][:] for f in hc_files], axis=0).astype(np.float64)
P_std_hydro = np.stack([h5py.File(f, "r")["prec"][:] for f in hs_files], axis=0).astype(np.float64)
E_std_hydro = np.stack([h5py.File(f, "r")["evap"][:] for f in hs_files], axis=0).astype(np.float64)

P_2020 = np.stack([h5py.File(f, "r")["prec"][:] for f in s20_files], axis=0).astype(np.float64)
E_2020 = np.stack([h5py.File(f, "r")["evap"][:] for f in s20_files], axis=0).astype(np.float64)
M_2020 = np.stack([np.nan_to_num(h5py.File(f, "r")["network"][:], nan=0.0) for f in s20_files], axis=0).astype(np.float32)

# Store R_2020[m, target, source] = M_2020 / E_2020 (fraction of source cell ET raining on target cell)
R_2020 = (M_2020.astype(np.float64) / np.maximum(E_2020[:, None, :], 1e-9)).astype(np.float32)

# Also SSP126 2090s R matrix for recycling-matrix structural sensitivity check
M_126_90 = np.stack([np.nan_to_num(h5py.File(f, "r")["network"][:], nan=0.0) for f in s90_files], axis=0).astype(np.float32)
E_126_90 = np.stack([h5py.File(f, "r")["evap"][:] for f in s90_files], axis=0).astype(np.float64)
R_126_90 = (M_126_90.astype(np.float64) / np.maximum(E_126_90[:, None, :], 1e-9)).astype(np.float32)

# Historical 1950-2014 annual & monthly climatology (1985-2014)
hist_fn = os.path.join(wdir, "historic_climate_change_data/e_p_moisture_network_amazon_historical.nc")
with h5py.File(hist_fn, "r") as f:
    P_hist_ann = np.stack([f[f"annual_prec_amazon_{y}"][:] for y in range(1950, 2015)], axis=0)
    E_hist_ann = np.stack([f[f"annual_evap_amazon_{y}"][:] for y in range(1950, 2015)], axis=0)
    P_hist_mon_mean = np.stack([f[f"monthly_prec_amazon_{y}"][:] for y in range(1985, 2015)], axis=0).mean(axis=0)
    E_hist_mon_mean = np.stack([f[f"monthly_evap_amazon_{y}"][:] for y in range(1985, 2015)], axis=0).mean(axis=0)
    P_hist_mon_std = np.stack([f[f"monthly_prec_amazon_{y}"][:] for y in range(1985, 2015)], axis=0).std(axis=0, ddof=1)

# 100 probabilistic adapt_fact samples from Wunderling 2026
sample_files = sorted(glob.glob(os.path.join(wdir, "probabilistic_ensemble/drought_start_sample/*.txt")))
assert len(sample_files) == 100
adapt_samples = np.stack([np.loadtxt(sf)[:416] for sf in sample_files], axis=0).astype(np.float32)

# 2. CESM1.0.5 AMOC-on (yr 1-50) vs AMOC-off (yr 2151-2200), South America slice [-26, 16] x [-86, -42]
cdir = os.path.join(TMP, "cesm")
with h5py.File(os.path.join(cdir, "AMOC_transport.nc"), "r") as f:
    amoc_time = f["time"][:]
    amoc_sv = f["Transport"][:]
amoc_on = float(amoc_sv[:50].mean())
amoc_off = float(amoc_sv[-50:].mean())

with h5py.File(os.path.join(cdir, "PREC_EVAP_year_0001-0050.nc"), "r") as f1, \
     h5py.File(os.path.join(cdir, "PREC_EVAP_year_2151-2200.nc"), "r") as f2, \
     h5py.File(os.path.join(cdir, "TEMP_2m_PSL_year_0001-0050.nc"), "r") as t1, \
     h5py.File(os.path.join(cdir, "TEMP_2m_PSL_year_2151-2200.nc"), "r") as t2, \
     h5py.File(os.path.join(cdir, "Z3_UV_850_hPa_year_0001-0050.nc"), "r") as w1, \
     h5py.File(os.path.join(cdir, "Z3_UV_850_hPa_year_2151-2200.nc"), "r") as w2:
    clat = f1["lat"][:]
    clon = f1["lon"][:]
    ml = np.where((clat >= -26.0) & (clat <= 16.0))[0]
    mo = np.where((clon >= -86.0) & (clon <= -42.0))[0]
    c_lat = clat[ml]
    c_lon = clon[mo]
    ix = np.ix_(ml, mo)
    # Convert mm/day to mm/yr (365.25)
    p1 = f1["PREC"][:][:, ml, :][:, :, mo] * 365.25
    p2 = f2["PREC"][:][:, ml, :][:, :, mo] * 365.25
    e1 = f1["EVAP"][:][:, ml, :][:, :, mo] * 365.25
    e2 = f2["EVAP"][:][:, ml, :][:, :, mo] * 365.25
    T1 = t1["TEMP_2m"][:][:, ml, :][:, :, mo]
    T2 = t2["TEMP_2m"][:][:, ml, :][:, :, mo]
    psl1 = t1["PSL"][:][:, ml, :][:, :, mo]
    psl2 = t2["PSL"][:][:, ml, :][:, :, mo]
    u1 = np.where(np.abs(w1["U_850"][:][:, ml, :][:, :, mo]) < 100.0, w1["U_850"][:][:, ml, :][:, :, mo], np.nan)
    u2 = np.where(np.abs(w2["U_850"][:][:, ml, :][:, :, mo]) < 100.0, w2["U_850"][:][:, ml, :][:, :, mo], np.nan)
    v1 = np.where(np.abs(w1["V_850"][:][:, ml, :][:, :, mo]) < 100.0, w1["V_850"][:][:, ml, :][:, :, mo], np.nan)
    v2 = np.where(np.abs(w2["V_850"][:][:, ml, :][:, :, mo]) < 100.0, w2["V_850"][:][:, ml, :][:, :, mo], np.nan)

with h5py.File(os.path.join(cdir, "ITCZ_year_0001-0050.nc"), "r") as i1, \
     h5py.File(os.path.join(cdir, "ITCZ_year_2151-2200.nc"), "r") as i2:
    itcz_lat = i1["lat"][:]
    itcz_lon = i1["lon"][:]
    imo = np.where((itcz_lon >= -86.0) & (itcz_lon <= -42.0))[0]
    itcz_lon_s = itcz_lon[imo]
    itcz_on = i1["ITCZ"][:][:, :, imo].mean(axis=0)
    itcz_off = i2["ITCZ"][:][:, :, imo].mean(axis=0)

with h5py.File(os.path.join(cdir, "Climatology_regions_0001-0050.nc"), "r") as r1, \
     h5py.File(os.path.join(cdir, "Climatology_regions_2151-2200.nc"), "r") as r2:
    # Region index 1 (region 2 in Climatology_global_plot.py) = Amazon box [-8, 2]N x [-70, -60]W
    cesm_amz_mon_P_on = r1["PREC"][1][:]   # (12, 50) mm/month
    cesm_amz_mon_P_off = r2["PREC"][1][:]
    cesm_amz_mon_T_on = r1["TEMP"][1][:]   # (12, 50) degC
    cesm_amz_mon_T_off = r2["TEMP"][1][:]

out_path = os.path.join(OUT_DIR, "amazon_amoc_bundle.npz")
np.savez_compressed(
    out_path,
    # Wunderling 416-cell
    lat_w=lat_w, lon_w=lon_w,
    P_hydro=P_hydro, E_hydro=E_hydro, P_std_hydro=P_std_hydro, E_std_hydro=E_std_hydro,
    P_2020=P_2020, E_2020=E_2020, M_2020=M_2020, R_2020=R_2020, R_126_90=R_126_90,
    P_hist_ann_mean=P_hist_ann.mean(axis=0), P_hist_ann_std=P_hist_ann.std(axis=0, ddof=1),
    E_hist_ann_mean=E_hist_ann.mean(axis=0),
    P_hist_mon_mean=P_hist_mon_mean, E_hist_mon_mean=E_hist_mon_mean, P_hist_mon_std=P_hist_mon_std,
    adapt_samples=adapt_samples,
    # CESM1.0.5
    amoc_on=np.float64(amoc_on), amoc_off=np.float64(amoc_off),
    amoc_on_std=np.float64(amoc_sv[:50].std(ddof=1)),
    amoc_off_std=np.float64(amoc_sv[-50:].std(ddof=1)),
    c_lat=c_lat, c_lon=c_lon,
    cesm_P_on=p1.mean(0), cesm_P_off=p2.mean(0),
    cesm_P_on_std=p1.std(0, ddof=1), cesm_P_off_std=p2.std(0, ddof=1),
    cesm_E_on=e1.mean(0), cesm_E_off=e2.mean(0),
    cesm_E_on_std=e1.std(0, ddof=1), cesm_E_off_std=e2.std(0, ddof=1),
    cesm_T_on=T1.mean(0), cesm_T_off=T2.mean(0),
    cesm_PSL_on=psl1.mean(0), cesm_PSL_off=psl2.mean(0),
    cesm_U850_on=np.nanmean(u1, axis=0), cesm_U850_off=np.nanmean(u2, axis=0),
    cesm_V850_on=np.nanmean(v1, axis=0), cesm_V850_off=np.nanmean(v2, axis=0),
    itcz_lat=itcz_lat, itcz_lon=itcz_lon_s, itcz_on=itcz_on, itcz_off=itcz_off,
    cesm_amz_mon_P_on=cesm_amz_mon_P_on, cesm_amz_mon_P_off=cesm_amz_mon_P_off,
    cesm_amz_mon_T_on=cesm_amz_mon_T_on, cesm_amz_mon_T_off=cesm_amz_mon_T_off,
)
print(f"Wrote {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB)")
print(f"AMOC on={amoc_on:.2f}±{amoc_sv[:50].std(ddof=1):.2f} Sv, off={amoc_off:.2f}±{amoc_sv[-50:].std(ddof=1):.2f} Sv, dPsi={amoc_off-amoc_on:.2f} Sv")
#!/usr/bin/env python3
"""Build compact, self-contained data bundle for PC-005192 reproduction.

Inputs (set via AMOC_RAW_DIR and JD_REPO_DIR env vars, defaulting to ./raw_data and ./jd_repo;
set AUTO_DOWNLOAD=1 to fetch missing public files directly from their permanent repositories):
  - Wunderling et al. (2026) Nature Figshare 10.6084/m9.figshare.28191128:
      * 416-cell hydrological_year_average_conditions (mean & std P, E)
      * 416-cell monthly moisture recycling networks (ssp245 2020s baseline
        and ssp126 2090s sensitivity check)
      * 416-cell historical 1950-2014 P, E
      * 416-cell present-day forest cover (ssp245 2015, 2020)
      * 100 probabilistic adapt_fact samples (Beta(2.53, 2.53) on [0.75, 1.25])
  - van Westen et al. (2024) SA-AMOC-Collapse CESM1.0.5 Atmosphere & Ocean:
      * AMOC_transport_depth_0-1000m.nc (yr 1-2200)
      * PREC_EVAP_year_0001-0050.nc & 2151-2200.nc (annual, 50 yr each)
      * TEMP_2m_PSL_year_0001-0050.nc & 2151-2200.nc
      * Z3_UV_850_hPa_year_0001-0050.nc & 2151-2200.nc
      * ITCZ_year_0001-0050.nc & 2151-2200.nc
      * Climatology_regions_year_0001-0050.nc & 2151-2200.nc (index 1 = region 2)
  - Jacques-Dumas & Dijkstra (2026) ValerianJD/Codes_Amazon_AMOC (arXiv:2508.13383v2):
      * PREC_Amazon_year_0001-0100.nc & 2101-2200.nc (spatially resolved monthly
        CESM1.0.5 precipitation on 30x25 grid [-33.2, +21.8]N x [-90, -30]W)
      * Dataframe_treecover_map_no-deforestation_1pc-sample.txt &
        Dataframe_treecover_mcwd_no-deforestation_1pc-sample.txt (287,483 Flores et al.
        2024 MODIS VCF no-deforestation Amazon observations)
      * Tree_cover_region_1..4.nc (ERA5 2014-2024 high vegetation cover)
  - CRU TS v4.08 (Harris et al. 2020, UEA Climatic Research Unit):
      * 1991-2020 observed 0.5 deg monthly precipitation and Penman-Monteith PET climatology
        over South America for bias-correcting +5N to +9N and validating Fu-Budyko PET
  - MODIS-TERRA C6.1 MOD44B 0.5 deg global forest cover fraction (UHH-ICDC, DOI 10.25592/uhhfdm.16656):
      * Observed present-day tree cover over South America for validating the extended domain

Output:
  - <submission>/data/amazon_amoc_bundle.npz (compact, self-contained)

See code/00b_build_utrack_data.py for downloading and building UTrack ERA5 1.0 deg
moisture recycling matrices (Tuinenburg et al. 2020, PANGAEA 10.1594/PANGAEA.912710)
into <submission>/data/utrack_matched_416.npz.
"""
import glob
import gzip
import os
import shutil
import urllib.request
import zipfile
import h5py
import numpy as np
from scipy.io import netcdf_file
from scipy.signal import fftconvolve

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(BASE_DIR, "data")
os.makedirs(OUT_DIR, exist_ok=True)
TMP = os.environ.get("AMOC_RAW_DIR", "./raw_data")
JD_DIR = os.environ.get("JD_REPO_DIR", "./jd_repo")
AUTO_DL = os.environ.get("AUTO_DOWNLOAD", "0") == "1"


def ensure_file(path, url):
    if os.path.exists(path):
        return
    if not AUTO_DL:
        raise FileNotFoundError(f"Missing {path}. Set AUTO_DOWNLOAD=1 to download from {url}")
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    print(f"Downloading {url} -> {path}", flush=True)
    urllib.request.urlretrieve(url, path)


def maybe_download_all():
    if not AUTO_DL:
        return
    # Wunderling 2026
    wdir = os.path.join(TMP, "wunderling", "amazon_code")
    if not os.path.isdir(wdir):
        zpath = os.path.join(TMP, "wunderling", "amazon_code.zip")
        ensure_file(zpath, "https://ndownloader.figshare.com/files/51620192")
        with zipfile.ZipFile(zpath, "r") as zf:
            zf.extractall(os.path.join(TMP, "wunderling"))
        os.remove(zpath)
    # van Westen 2024 CESM1.0.5
    cbase = "https://raw.githubusercontent.com/RenevanWesten/SA-AMOC-Collapse/main/Data/CESM"
    cdir = os.path.join(TMP, "cesm")
    ensure_file(os.path.join(cdir, "AMOC_transport.nc"), f"{cbase}/Ocean/AMOC_transport_depth_0-1000m.nc")
    for fn, src in [
        ("PREC_EVAP_year_0001-0050.nc", "PREC_EVAP_year_0001-0050.nc"),
        ("PREC_EVAP_year_2151-2200.nc", "PREC_EVAP_year_2151-2200.nc"),
        ("TEMP_2m_PSL_year_0001-0050.nc", "TEMP_2m_PSL_year_0001-0050.nc"),
        ("TEMP_2m_PSL_year_2151-2200.nc", "TEMP_2m_PSL_year_2151-2200.nc"),
        ("Z3_UV_850_hPa_year_0001-0050.nc", "Z3_UV_850_hPa_year_0001-0050.nc"),
        ("Z3_UV_850_hPa_year_2151-2200.nc", "Z3_UV_850_hPa_year_2151-2200.nc"),
        ("ITCZ_year_0001-0050.nc", "ITCZ_year_0001-0050.nc"),
        ("ITCZ_year_2151-2200.nc", "ITCZ_year_2151-2200.nc"),
        ("Climatology_regions_0001-0050.nc", "Climatology_regions_year_0001-0050.nc"),
        ("Climatology_regions_2151-2200.nc", "Climatology_regions_year_2151-2200.nc"),
    ]:
        ensure_file(os.path.join(cdir, fn), f"{cbase}/Atmosphere/{src}")
    # ValerianJD monthly CESM + Flores MODIS VCF + ERA5
    jbase = "https://raw.githubusercontent.com/ValerianJD/Codes_Amazon_AMOC/main/Amazon_model"
    for fn in [
        "PREC_Amazon_year_0001-0100.nc", "PREC_Amazon_year_2101-2200.nc",
        "Dataframe_treecover_map_no-deforestation_1pc-sample.txt",
        "Dataframe_treecover_mcwd_no-deforestation_1pc-sample.txt",
        "Tree_cover_region_1.nc", "Tree_cover_region_2.nc",
        "Tree_cover_region_3.nc", "Tree_cover_region_4.nc",
    ]:
        ensure_file(os.path.join(JD_DIR, fn), f"{jbase}/{fn}")
    # CRU TS v4.08 1991-2020 precipitation and Penman-Monteith PET
    crubase_pre = "https://crudata.uea.ac.uk/cru/data/hrg/cru_ts_4.08/cruts.2406270035.v4.08/pre"
    crubase_pet = "https://crudata.uea.ac.uk/cru/data/hrg/cru_ts_4.08/cruts.2406270035.v4.08/pet"
    for dec, tag in [("1991.2000", "1991_2000"), ("2001.2010", "2001_2010"), ("2011.2020", "2011_2020")]:
        for var, base_url in [("pre", crubase_pre), ("pet", crubase_pet)]:
            nc_p = os.path.join(TMP, "cru", f"{var}_{tag}.nc")
            if not os.path.exists(nc_p):
                gz_p = nc_p + ".gz"
                ensure_file(gz_p, f"{base_url}/cru_ts4.08.{dec}.{var}.dat.nc.gz")
                with gzip.open(gz_p, "rb") as fin, open(nc_p, "wb") as fout:
                    shutil.copyfileobj(fin, fout)
    # MODIS-TERRA C6.1 MOD44B 0.5 deg forest cover (UHH-ICDC DOI 10.25592/uhhfdm.16656)
    ensure_file(
        os.path.join(TMP, "modis_vcf", "modis_vcf_0.5deg.nc"),
        "https://www.fdr.uni-hamburg.de/record/16656/files/MODIS-TERRA_C6.1__MOD44B__ForestCoverFraction__LPDAAC__GLOBAL__0.5degree__UHAM-ICDC__20230306__fv0.01.nc?download=1",
    )


def exact_cov_kde_2d(x_tc, y_clim, y_lo, y_hi, ntc=201, ny=251, h_s=3.0):
    """Full 2D-covariance Gaussian KDE via FFT convolution of fine 2D histogram.
    Matches scipy.stats.gaussian_kde(data.T, bw_method=1.06*h_s*n^(-1/5)) to r>0.997.
    """
    n = len(x_tc)
    factor = 1.06 * h_s * (n ** (-0.2))
    cov = np.cov(x_tc, y_clim) * (factor ** 2)
    tc_edges = np.linspace(0.0, 100.0, ntc + 1)
    y_edges = np.linspace(y_lo, y_hi, ny + 1)
    tc_g = 0.5 * (tc_edges[:-1] + tc_edges[1:])
    y_g = 0.5 * (y_edges[:-1] + y_edges[1:])
    dtc = tc_g[1] - tc_g[0]
    dy = y_g[1] - y_g[0]
    H, _, _ = np.histogram2d(x_tc, y_clim, bins=[tc_edges, y_edges], density=True)
    st = np.sqrt(cov[0, 0])
    sy = np.sqrt(cov[1, 1])
    kt = min(ntc - 1, int(np.ceil(4.5 * st / dtc)))
    ky = min(ny - 1, int(np.ceil(4.5 * sy / dy)))
    xt = np.arange(-kt, kt + 1) * dtc
    xy = np.arange(-ky, ky + 1) * dy
    XT, XY = np.meshgrid(xt, xy, indexing="ij")
    inv_cov = np.linalg.inv(cov)
    Q = inv_cov[0, 0] * XT ** 2 + 2.0 * inv_cov[0, 1] * XT * XY + inv_cov[1, 1] * XY ** 2
    K = np.exp(-0.5 * Q)
    K /= K.sum()
    pdf = np.maximum(fftconvolve(H, K, mode="same"), 1e-12)
    U = -0.5 * np.log(pdf)
    gU = np.gradient(U, dtc, axis=0)  # dU / d(100*T), matching JD2026 Eq. 1
    return (tc_g / 100.0).astype(np.float64), y_g.astype(np.float64), U.astype(np.float32), gU.astype(np.float32)


def main():
    maybe_download_all()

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
    R_2020 = (M_2020.astype(np.float64) / np.maximum(E_2020[:, None, :], 1e-9)).astype(np.float32)

    M_126_90 = np.stack([np.nan_to_num(h5py.File(f, "r")["network"][:], nan=0.0) for f in s90_files], axis=0).astype(np.float32)
    E_126_90 = np.stack([h5py.File(f, "r")["evap"][:] for f in s90_files], axis=0).astype(np.float64)
    R_126_90 = (M_126_90.astype(np.float64) / np.maximum(E_126_90[:, None, :], 1e-9)).astype(np.float32)

    fc_fn = os.path.join(wdir, "deforestation_data/ssp_scenarios/forest_cover_scenarios_amazon_ssp245_2015-2099.nc")
    with h5py.File(fc_fn, "r") as f:
        forest_cover_2015 = (f["forest_cover_amazon_ssp245"][0] / 100.0).astype(np.float64)
        forest_cover_2020 = (f["forest_cover_amazon_ssp245"][5] / 100.0).astype(np.float64)

    hist_fn = os.path.join(wdir, "historic_climate_change_data/e_p_moisture_network_amazon_historical.nc")
    with h5py.File(hist_fn, "r") as f:
        P_hist_ann = np.stack([f[f"annual_prec_amazon_{y}"][:] for y in range(1950, 2015)], axis=0)
        E_hist_ann = np.stack([f[f"annual_evap_amazon_{y}"][:] for y in range(1950, 2015)], axis=0)
        P_hist_mon_mean = np.stack([f[f"monthly_prec_amazon_{y}"][:] for y in range(1985, 2015)], axis=0).mean(axis=0)
        E_hist_mon_mean = np.stack([f[f"monthly_evap_amazon_{y}"][:] for y in range(1985, 2015)], axis=0).mean(axis=0)
        P_hist_mon_std = np.stack([f[f"monthly_prec_amazon_{y}"][:] for y in range(1985, 2015)], axis=0).std(axis=0, ddof=1)

    sample_files = sorted(glob.glob(os.path.join(wdir, "probabilistic_ensemble/drought_start_sample/*.txt")))
    assert len(sample_files) == 100
    adapt_samples = np.stack([np.loadtxt(sf)[:416] for sf in sample_files], axis=0).astype(np.float32)

    # 2. CESM1.0.5 AMOC-on (yr 1-50) vs AMOC-off (yr 2151-2200), South America slice [-26, 16] x [-86, -42]
    cdir = os.path.join(TMP, "cesm")
    with h5py.File(os.path.join(cdir, "AMOC_transport.nc"), "r") as f:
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
        cesm_amz_mon_P_on = r1["PREC"][1][:]
        cesm_amz_mon_P_off = r2["PREC"][1][:]
        cesm_amz_mon_T_on = r1["TEMP"][1][:]
        cesm_amz_mon_T_off = r2["TEMP"][1][:]

    # 3. Spatially resolved monthly CESM1.0.5 precipitation (ValerianJD/Codes_Amazon_AMOC)
    days = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=np.float64)
    with h5py.File(os.path.join(JD_DIR, "PREC_Amazon_year_0001-0100.nc"), "r") as m1, \
         h5py.File(os.path.join(JD_DIR, "PREC_Amazon_year_2101-2200.nc"), "r") as m2:
        cesm_mon_lat = m1["lat"][:].astype(np.float64)
        cesm_mon_lon = (m1["lon"][:] - 360.0).astype(np.float64)
        pm1 = m1["PREC"][:].astype(np.float64)
        pm2 = m2["PREC"][:].astype(np.float64)
        cesm_mon_P_on_50 = pm1[:600].reshape(50, 12, len(cesm_mon_lat), len(cesm_mon_lon)).mean(axis=0) * days[:, None, None]
        cesm_mon_P_off_50 = pm2[600:].reshape(50, 12, len(cesm_mon_lat), len(cesm_mon_lon)).mean(axis=0) * days[:, None, None]
        cesm_mon_P_on_100 = pm1.reshape(100, 12, len(cesm_mon_lat), len(cesm_mon_lon)).mean(axis=0) * days[:, None, None]
        cesm_mon_P_off_100 = pm2.reshape(100, 12, len(cesm_mon_lat), len(cesm_mon_lon)).mean(axis=0) * days[:, None, None]

    # 4. Flores et al. (2024) MODIS VCF empirical KDE potentials & ERA5 tree cover validation
    dm = np.loadtxt(os.path.join(JD_DIR, "Dataframe_treecover_map_no-deforestation_1pc-sample.txt"))
    dc = np.loadtxt(os.path.join(JD_DIR, "Dataframe_treecover_mcwd_no-deforestation_1pc-sample.txt"))
    kde_tc_grid, kde_map_grid, kde_U_map, kde_gU_map = exact_cov_kde_2d(dm[:, 0], dm[:, 1], 0.0, 5000.0, ntc=201, ny=251, h_s=3.0)
    _, kde_mcwd_grid, kde_U_mcwd, kde_gU_mcwd = exact_cov_kde_2d(dc[:, 0], dc[:, 1], -1000.0, 0.0, ntc=201, ny=251, h_s=3.0)
    _, _, _, kde_gU_map_hs2 = exact_cov_kde_2d(dm[:, 0], dm[:, 1], 0.0, 5000.0, ntc=201, ny=251, h_s=2.0)
    _, _, _, kde_gU_mcwd_hs2 = exact_cov_kde_2d(dc[:, 0], dc[:, 1], -1000.0, 0.0, ntc=201, ny=251, h_s=2.0)
    _, _, _, kde_gU_map_hs5 = exact_cov_kde_2d(dm[:, 0], dm[:, 1], 0.0, 5000.0, ntc=201, ny=251, h_s=5.0)
    _, _, _, kde_gU_mcwd_hs5 = exact_cov_kde_2d(dc[:, 0], dc[:, 1], -1000.0, 0.0, ntc=201, ny=251, h_s=5.0)

    map_bins = np.arange(400.0, 3601.0, 200.0)
    modis_map_centers = 0.5 * (map_bins[:-1] + map_bins[1:])
    modis_map_mean = np.array([dm[(dm[:, 1] >= map_bins[i]) & (dm[:, 1] < map_bins[i + 1]), 0].mean() / 100.0 for i in range(len(map_bins) - 1)])
    modis_map_f60 = np.array([(dm[(dm[:, 1] >= map_bins[i]) & (dm[:, 1] < map_bins[i + 1]), 0] < 60.0).mean() for i in range(len(map_bins) - 1)])

    era5_bounds = []
    era5_means = []
    for ri in range(1, 5):
        with h5py.File(os.path.join(JD_DIR, f"Tree_cover_region_{ri}.nc"), "r") as ef:
            la = ef["latitude"][:]
            lo = ef["longitude"][:]
            era5_bounds.append([float(la.min()), float(la.max()), float(lo.min()), float(lo.max())])
            era5_means.append(float(ef["cvh"][:].mean()))

    # 5. CRU TS v4.08 (1991-2020) observed 0.5 deg monthly precipitation & MODIS-TERRA C6.1 MOD44B 0.5 deg forest cover
    pre_dec = []
    for tag in ["pre_1991_2000", "pre_2001_2010", "pre_2011_2020"]:
        with netcdf_file(os.path.join(TMP, "cru", f"{tag}.nc"), "r", mmap=False) as f:
            cr_lat_full = f.variables["lat"].data.astype(np.float64)
            cr_lon_full = f.variables["lon"].data.astype(np.float64)
            p = f.variables["pre"].data.astype(np.float64)
            p[p > 1e10] = np.nan
            pre_dec.append(p.reshape(10, 12, len(cr_lat_full), len(cr_lon_full)))
    cru_all = np.nanmean(np.concatenate(pre_dec, axis=0), axis=0)
    if cr_lat_full[0] > cr_lat_full[-1]:
        cr_lat_full = cr_lat_full[::-1]
        cru_all = cru_all[:, ::-1, :]
    cml = np.where((cr_lat_full >= -26.0) & (cr_lat_full <= 16.0))[0]
    cmo = np.where((cr_lon_full >= -86.0) & (cr_lon_full <= -42.0))[0]
    cru_lat = cr_lat_full[cml]
    cru_lon = cr_lon_full[cmo]
    cru_P_clim = cru_all[:, cml, :][:, :, cmo].astype(np.float32)

    pet_dec = []
    for tag in ["pet_1991_2000", "pet_2001_2010", "pet_2011_2020"]:
        with netcdf_file(os.path.join(TMP, "cru", f"{tag}.nc"), "r", mmap=False) as f:
            pt_lat_full = f.variables["lat"].data.astype(np.float64)
            pt = f.variables["pet"].data.astype(np.float64)
            pt[pt > 1e10] = np.nan
            pet_dec.append(pt.reshape(10, 12, len(pt_lat_full), len(cr_lon_full)))
    cru_pet_all = np.nanmean(np.concatenate(pet_dec, axis=0), axis=0) * days[:, None, None]
    if pt_lat_full[0] > pt_lat_full[-1]:
        cru_pet_all = cru_pet_all[:, ::-1, :]
    cru_PET_clim = cru_pet_all[:, cml, :][:, :, cmo].astype(np.float32)

    with netcdf_file(os.path.join(TMP, "modis_vcf", "modis_vcf_0.5deg.nc"), "r", mmap=False) as f:
        mv_lat_full = f.variables["lat"].data.astype(np.float64)
        mv_lon_full = f.variables["lon"].data.astype(np.float64)
        fcf = f.variables["forestcoverfraction"].data[0].astype(np.float64)
        fcf[(fcf < 0) | (fcf > 100)] = np.nan
        fcf /= 100.0
    if mv_lat_full[0] > mv_lat_full[-1]:
        mv_lat_full = mv_lat_full[::-1]
        fcf = fcf[::-1, :]
    mml = np.where((mv_lat_full >= -26.0) & (mv_lat_full <= 16.0))[0]
    mmo = np.where((mv_lon_full >= -86.0) & (mv_lon_full <= -42.0))[0]
    modis_vcf_lat = mv_lat_full[mml]
    modis_vcf_lon = mv_lon_full[mmo]
    modis_vcf_2023 = fcf[np.ix_(mml, mmo)].astype(np.float32)

    out_path = os.path.join(OUT_DIR, "amazon_amoc_bundle.npz")
    np.savez_compressed(
        out_path,
        lat_w=lat_w, lon_w=lon_w,
        P_hydro=P_hydro, E_hydro=E_hydro, P_std_hydro=P_std_hydro, E_std_hydro=E_std_hydro,
        P_2020=P_2020, E_2020=E_2020, M_2020=M_2020, R_2020=R_2020, R_126_90=R_126_90,
        forest_cover_2015=forest_cover_2015, forest_cover_2020=forest_cover_2020,
        P_hist_ann_mean=P_hist_ann.mean(axis=0), P_hist_ann_std=P_hist_ann.std(axis=0, ddof=1),
        E_hist_ann_mean=E_hist_ann.mean(axis=0),
        P_hist_mon_mean=P_hist_mon_mean, E_hist_mon_mean=E_hist_mon_mean, P_hist_mon_std=P_hist_mon_std,
        adapt_samples=adapt_samples,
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
        cesm_mon_lat=cesm_mon_lat, cesm_mon_lon=cesm_mon_lon,
        cesm_mon_P_on_50=cesm_mon_P_on_50, cesm_mon_P_off_50=cesm_mon_P_off_50,
        cesm_mon_P_on_100=cesm_mon_P_on_100, cesm_mon_P_off_100=cesm_mon_P_off_100,
        kde_tc_grid=kde_tc_grid, kde_map_grid=kde_map_grid, kde_mcwd_grid=kde_mcwd_grid,
        kde_U_map=kde_U_map, kde_gU_map=kde_gU_map,
        kde_U_mcwd=kde_U_mcwd, kde_gU_mcwd=kde_gU_mcwd,
        kde_gU_map_hs2=kde_gU_map_hs2, kde_gU_mcwd_hs2=kde_gU_mcwd_hs2,
        kde_gU_map_hs5=kde_gU_map_hs5, kde_gU_mcwd_hs5=kde_gU_mcwd_hs5,
        modis_map_centers=modis_map_centers, modis_map_mean=modis_map_mean, modis_map_f60=modis_map_f60,
        modis_n_obs=np.int64(len(dm)),
        era5_reg_bounds=np.array(era5_bounds), era5_reg_cvh_mean=np.array(era5_means),
        # CRU TS v4.08 (1991-2020) observed precip & Penman-Monteith PET, plus MODIS-TERRA C6.1 MOD44B 0.5 deg forest cover
        cru_lat=cru_lat, cru_lon=cru_lon, cru_P_clim=cru_P_clim, cru_PET_clim=cru_PET_clim,
        modis_vcf_lat=modis_vcf_lat, modis_vcf_lon=modis_vcf_lon, modis_vcf_2023=modis_vcf_2023,
    )
    print(f"Wrote {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB)")
    print(f"AMOC on={amoc_on:.2f}+-{amoc_sv[:50].std(ddof=1):.2f} Sv, off={amoc_off:.2f}+-{amoc_sv[-50:].std(ddof=1):.2f} Sv, dPsi={amoc_off-amoc_on:.2f} Sv")
    print(f"CRU SA grid: {cru_P_clim.shape}, MODIS VCF SA grid: {modis_vcf_2023.shape}")


if __name__ == "__main__":
    main()

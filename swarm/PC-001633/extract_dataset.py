#!/usr/bin/env python3
"""
Compile compact, self-contained offline dataset `data/amoc_compiled_dataset.npz`
from downloaded public climate-model archives in `.tmp/PC-001633/raw/`.

Primary Data Provenance (all public, directly verified HTTP 200):
  1. CESM1.0.5 quasi-equilibrium, half-rate QE, 9 fixed-F_H branches, RCP4.5/RCP8.5:
     GitHub RenevanWesten/AMOC-Saddle-Node (Zenodo DOI: 10.5281/zenodo.17123475, van Westen et al. 2025 ESD).
  2. CESM1.0.5 Atlantic freshwater content, 60N FOV, gyre FW, subpolar SST:
     GitHub RenevanWesten/SA-AMOC-Collapse (Zenodo DOI: 10.5281/zenodo.10461549, van Westen et al. 2024 SciAdv).
  3. CESM1.0.5 full lat-depth PI control (2950 yr) & PI QE hosing (2200 yr):
     Zenodo DOI: 10.5281/zenodo.18785979 (van Westen & Baatsen, Feb 2026).
  4. HadGEM3-GC2 eddy-permitting hosing & hysteresis:
     Zenodo DOI: 10.5281/zenodo.1205509 (Jackson & Wood 2018).
  5. Bern3D hysteresis (lowTP/midTP/highTP, 24500 yr) & 2x/4xCO2 thermal runs (3000 yr):
     Zenodo DOI: 10.5281/zenodo.15599820 (Poppelmeier & Stocker 2025 ERL).
  6. NAHosMIP (5 CMIP6 coupled models + control FOV):
     Zenodo DOI: 10.5281/zenodo.7643437 (Jackson et al. 2023 GMD).
  7. CMIP6 SSP5-8.5 (6 coupled GCMs, incl. extended 2015-2300 ACCESS-ESM1-5 & 2015-2180 CanESM5):
     Pangeo CMIP6 public Google Cloud Storage (gs://cmip6/).
"""
import os, io, tarfile, pickle
import h5py
import numpy as np
from scipy.io import netcdf_file

RAW = ".tmp/PC-001633/raw"
OUT = "data/amoc_compiled_dataset.npz"


def read_nc(path):
    try:
        with h5py.File(path, "r") as f:
            return {k: np.array(f[k][:]) for k in f.keys() if isinstance(f[k], h5py.Dataset)}
    except Exception:
        with netcdf_file(path, "r", mmap=False) as f:
            return {k: np.array(v.data) for k, v in f.variables.items()}


def read_nc_bytes(raw):
    try:
        with h5py.File(io.BytesIO(raw), "r") as f:
            return {k: np.array(f[k][:]) for k in f.keys() if isinstance(f[k], h5py.Dataset)}
    except Exception:
        with netcdf_file(io.BytesIO(raw), "r", mmap=False) as f:
            return {k: np.array(v.data) for k, v in f.variables.items()}


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    D = {}

    # ------------------------------------------------------------------
    # 1. CESM1.0.5 native time series & 9 fixed-F_H branches + RCP4.5/8.5
    # ------------------------------------------------------------------
    qe_amoc = read_nc(f"{RAW}/cesm_asn/CESM_QE/Ocean/AMOC_transport_depth_0-1000m.nc")
    qe_fov  = read_nc(f"{RAW}/cesm_asn/CESM_QE/Ocean/FOV_section_34S.nc")
    qe_fw   = read_nc(f"{RAW}/cesm_asn/CESM_QE/Ocean/Freshwater_responses_Fgyre_FovN.nc")
    qeh_amoc = read_nc(f"{RAW}/cesm_asn/CESM_QE_half/Ocean/AMOC_transport_depth_0-1000m.nc")
    qeh_fov  = read_nc(f"{RAW}/cesm_asn/CESM_QE_half/Ocean/FOV_section_34S.nc")
    fwc      = read_nc(f"{RAW}/cesm_sa/Ocean/Freshwater_content_Atlantic.nc")
    sst_sub  = read_nc(f"{RAW}/cesm_sa/Ocean/SST_subpolar.nc")

    D["cesm_qe_time"]      = qe_amoc["time"].astype(np.float64)
    D["cesm_qe_psi26"]     = qe_amoc["Transport"].astype(np.float64)
    D["cesm_qe_fov34s"]    = qe_fov["F_OV"].astype(np.float64)
    D["cesm_qe_salt_limb"] = qe_fw["SALT_limb"].astype(np.float64)
    D["cesm_qe_fgyre"]     = qe_fw["Fgyre"].astype(np.float64)
    D["cesm_qe_fovn"]      = qe_fw["FovN"].astype(np.float64)
    D["cesm_qe_fw_up"]     = fwc["FW_0-1000m"].astype(np.float64)
    D["cesm_qe_fw_deep"]   = fwc["FW_1000-6000m"].astype(np.float64)
    D["cesm_qe_fw_tot"]    = fwc["FW_0-6000m"].astype(np.float64)
    D["cesm_qe_fw_surf"]   = fwc["FW_surface"].astype(np.float64)
    D["cesm_qe_sst_fp"]    = (sst_sub["SST_sub"].reshape(2200, 12).mean(axis=1)
                              - 2.0 * sst_sub["SST_global"].reshape(2200, 12).mean(axis=1)).astype(np.float64)

    D["cesm_qeh_time"]   = qeh_amoc["time"].astype(np.float64)
    D["cesm_qeh_psi26"]  = qeh_amoc["Transport"].astype(np.float64)
    D["cesm_qeh_fov34s"] = qeh_fov["F_OV"].astype(np.float64)

    branch_specs = [
        ("0600_QE",   "CESM_0600/Ocean/AMOC_transport_depth_0-1000m_branch_QE.nc",   "CESM_0600/Ocean/FOV_section_34S_branch_QE.nc"),
        ("1500_QE",   "CESM_1500/Ocean/AMOC_transport_depth_0-1000m_branch_QE.nc",   "CESM_1500/Ocean/FOV_section_34S_branch_QE.nc"),
        ("1550_QE",   "CESM_1550/Ocean/AMOC_transport_depth_0-1000m_branch_QE.nc",   "CESM_1550/Ocean/FOV_section_34S_branch_QE.nc"),
        ("1600_1550", "CESM_1600/Ocean/AMOC_transport_depth_0-1000m_branch_1550.nc", "CESM_1600/Ocean/FOV_section_34S_branch_1550.nc"),
        ("1650_1600", "CESM_1650/Ocean/AMOC_transport_depth_0-1000m_branch_1600.nc", "CESM_1650/Ocean/FOV_section_34S_branch_1600.nc"),
        ("1600_QE",   "CESM_1600/Ocean/AMOC_transport_depth_0-1000m_branch_QE.nc",   "CESM_1600/Ocean/FOV_section_34S_branch_QE.nc"),
        ("1650_QE",   "CESM_1650/Ocean/AMOC_transport_depth_0-1000m_branch_QE.nc",   "CESM_1650/Ocean/FOV_section_34S_branch_QE.nc"),
        ("1700_QE",   "CESM_1700/Ocean/AMOC_transport_depth_0-1000m_branch_QE.nc",   "CESM_1700/Ocean/FOV_section_34S_branch_QE.nc"),
        ("1700_1650", "CESM_1700/Ocean/AMOC_transport_depth_0-1000m_branch_1650.nc", "CESM_1700/Ocean/FOV_section_34S_branch_1650.nc"),
    ]
    for nm, fp, ff in branch_specs:
        dp = read_nc(f"{RAW}/cesm_asn/{fp}")
        df = read_nc(f"{RAW}/cesm_asn/{ff}")
        D[f"cesm_br_{nm}_time"] = dp["time"].astype(np.float64)
        D[f"cesm_br_{nm}_psi"]  = dp["Transport"].astype(np.float64)
        D[f"cesm_br_{nm}_fov"]  = df["F_OV"].astype(np.float64)

    for btag in ["0600", "1500"]:
        for rcp in ["RCP45", "RCP85"]:
            da = read_nc(f"{RAW}/cesm_asn/CESM_{btag}_climate_change/Ocean/AMOC_transport_depth_0-1000m_{rcp}.nc")
            dt = read_nc(f"{RAW}/cesm_asn/CESM_{btag}_climate_change/Atmosphere/TEMP_2m_{rcp}.nc")
            D[f"cesm_cc_{btag}_{rcp}_time"]  = da["time"].astype(np.float64)
            D[f"cesm_cc_{btag}_{rcp}_psi"]   = da["Transport"].astype(np.float64)
            D[f"cesm_cc_{btag}_{rcp}_tglob"] = dt["TEMP_global"].astype(np.float64)
            D[f"cesm_cc_{btag}_{rcp}_tnh"]   = dt["TEMP_NH"].astype(np.float64)

    # ------------------------------------------------------------------
    # 2. CESM1.0.5 full lat-depth PI control & QE hosing (Zenodo 18785979)
    # ------------------------------------------------------------------
    pi_f = read_nc(f"{RAW}/cesm_z18785979/AMOC_PI_control.nc")
    qe_f = read_nc(f"{RAW}/cesm_z18785979/AMOC_PI_QE_hosing.nc")
    lat, dep = qe_f["lat"], qe_f["depth"]
    amoc_pi = np.where(np.abs(pi_f["AMOC"]) > 1e10, np.nan, pi_f["AMOC"])
    amoc_qe = np.where(np.abs(qe_f["AMOC"]) > 1e10, np.nan, qe_f["AMOC"])

    iz0 = int(np.searchsorted(dep, 1000.0) - 1)
    w1000 = float((1000.0 - dep[iz0]) / (dep[iz0 + 1] - dep[iz0]))

    def at_lat_1000(arr, target_lat):
        idx = int(np.argmin(np.abs(lat - target_lat)))
        return ((1.0 - w1000) * arr[:, iz0, idx] + w1000 * arr[:, iz0 + 1, idx]).astype(np.float64)

    psi26_pi_raw = at_lat_1000(amoc_pi, 26.0)
    psi26_qe_raw = at_lat_1000(amoc_qe, 26.0)
    # Linear grid calibration between regridded 1000m streamfunction and native AMOC_transport_depth_0-1000m.nc
    sl_g, ic_g = np.polyfit(D["cesm_qe_psi26"][:1700], psi26_qe_raw[:1700], 1)
    D["cesm_pi_psi26_raw"] = psi26_pi_raw
    D["cesm_pi_psi26_cal"] = ((psi26_pi_raw - ic_g) / sl_g).astype(np.float64)
    D["cesm_pi_grid_cal"]  = np.array([sl_g, ic_g], dtype=np.float64)

    i34s = int(np.argmin(np.abs(lat - (-34.0))))
    m_z34 = (dep >= 500.0) & (dep <= 2500.0)
    D["cesm_qe_psi_34S_max"]       = np.nanmax(amoc_qe[:, m_z34, i34s], axis=1).astype(np.float64)
    D["cesm_pi_psi_34S_max"]       = np.nanmax(amoc_pi[:, m_z34, i34s], axis=1).astype(np.float64)
    D["cesm_qe_psi_0N_1000"]       = at_lat_1000(amoc_qe, 0.0)
    D["cesm_qe_psi_26N_1000_regrid"] = psi26_qe_raw
    D["cesm_qe_psi_45N_1000"]      = at_lat_1000(amoc_qe, 45.0)
    D["cesm_qe_psi_60N_1000"]      = at_lat_1000(amoc_qe, 60.0)

    # Spatial EOFs of Atlantic streamfunction (34S..65N, 200..4500m) over strong branch yrs 1..1700 (detrended per cell)
    mlat = (lat >= -34.0) & (lat <= 65.0)
    mdep = (dep >= 200.0) & (dep <= 4500.0)
    sub_qe = amoc_qe[:1700][:, mdep, :][:, :, mlat]  # (1700, nz, nlat)
    valid = np.all(np.isfinite(sub_qe), axis=0)
    X_sp = sub_qe[:, valid]  # (1700, n_valid)
    t_sp = np.arange(1700, dtype=np.float64)
    # Remove quadratic trend per grid cell so EOFs capture internal variability modes across the strong branch
    V_poly = np.column_stack([np.ones(1700), t_sp, t_sp ** 2])
    coef_sp, _, _, _ = np.linalg.lstsq(V_poly, X_sp, rcond=None)
    X_anom = X_sp - V_poly @ coef_sp
    U, s, Vt = np.linalg.svd(X_anom, full_matrices=False)
    evr = (s ** 2) / np.sum(s ** 2)
    D["cesm_qe_eof_evr"] = evr[:10].astype(np.float64)
    for k in range(5):
        D[f"cesm_qe_eof_pc{k+1}"] = (U[:, k] * s[k]).astype(np.float64)

    # ------------------------------------------------------------------
    # 3. HadGEM3-GC2 (Zenodo 1205509)
    # ------------------------------------------------------------------
    dh = read_nc(f"{RAW}/hadgem3_gc2/moc_26Nmax.nc")
    for k, v in dh.items():
        if k.startswith("moc_"):
            D[f"hadgem3_gc2_{k}"] = v.astype(np.float64)

    # ------------------------------------------------------------------
    # 4. Bern3D (Zenodo 15599820)
    # ------------------------------------------------------------------
    bh = read_nc(f"{RAW}/bern3d/AMOC_hysteresis_data.nc")
    for tag in ["lowTP", "midTP", "highTP"]:
        # Save upward hosing leg (0..argmax(fw)) for compact storage
        fw = bh[f"Freshwater_{tag}"]
        psi = bh[f"OPSIA_max_{tag}"]
        imax = int(np.argmax(fw))
        D[f"bern3d_hyst_{tag}_fw"]  = fw[:imax + 1].astype(np.float64)
        D[f"bern3d_hyst_{tag}_psi"] = psi[:imax + 1].astype(np.float64)
        bt = read_nc(f"{RAW}/bern3d/Timeseries_{tag}.nc")
        for scen in ["Fut2xCO2", "Fut4xCO2", "Fut2xCO2_nMW", "Fut4xCO2_nMW"]:
            D[f"bern3d_{tag}_{scen}_psi"]  = bt[f"{scen}_AMOC"].astype(np.float64)
            D[f"bern3d_{tag}_{scen}_gmst"] = bt[f"{scen}_GMST"].astype(np.float64)
            D[f"bern3d_{tag}_{scen}_mw"]   = bt[f"{scen}_meltflux"].astype(np.float64)

    # ------------------------------------------------------------------
    # 5. NAHosMIP 5 CMIP6 models + Control FOV (Zenodo 7643437)
    # ------------------------------------------------------------------
    nahos_tars = [
        "MPI-ESM1-2-LR_msftyz.tar",
        "MPI-ESM1-2-HR_msftyz.tar",
        "HadGEM3-GC3-1LL_msftyz.tar",
        "IPSL-CM6A-LR_msftyz.tar",
        "CanESM5_msftmz.tar",
    ]
    for tar_fn in nahos_tars:
        with tarfile.open(f"{RAW}/nahosmip/{tar_fn}") as tf:
            for m in tf.getmembers():
                if not m.name.endswith(".nc"):
                    continue
                parts = m.name.split("/")
                model, exp = parts[0], parts[1]
                d = read_nc_bytes(tf.extractfile(m).read())
                if model.startswith("MPI"):
                    lat_m = d["lat"]
                    z_m = d["depth_2"] if "depth_2" in d else d["depth"]
                    arr = d["atlantic_moc"][:, :, :, 0]
                    fact = 1e9 if np.nanmax(np.abs(np.where(np.abs(arr) > 1e18, np.nan, arr))) > 1e5 else 1.0
                elif model.startswith("HadGEM3"):
                    lat_m = d["nav_lat"][:, 0] if d["nav_lat"].ndim == 2 else d["nav_lat"]
                    z_m = d["depthw"] if "depthw" in d else (d["olevel"] if "olevel" in d else np.linspace(0, 5500, d["zomsfatl"].shape[1]))
                    arr = d["zomsfatl"][:, :, :, 0]
                    fact = 1e9 if np.nanmax(np.abs(np.where(np.abs(arr) > 1e18, np.nan, arr))) > 1e5 else 1.0
                elif model.startswith("IPSL"):
                    lat_m = d["nav_lat"].squeeze()
                    z_m = d["olevel"] if "olevel" in d else d["depthw"]
                    if "zomsfatl" in d:
                        a = d["zomsfatl"]
                        arr = a[:, 0, :, :] if a.ndim == 4 else a[:, :, :, 0]
                    else:
                        arr = d["msftyz"][:, 1, :, :, 0]
                    fact = 1e9 if np.nanmax(np.abs(np.where(np.abs(arr) > 1e18, np.nan, arr))) > 1e5 else 1.0
                elif model == "CanESM5":
                    lat_m = d["lat"]
                    z_m = d["lev"]
                    arr = d["msftmz"][:, 0, :, :]
                    fact = 1.025e9
                else:
                    continue
                arr = np.where(np.abs(arr) > 1e18, np.nan, arr) / fact
                if arr.shape[0] > 300 and arr.shape[0] % 12 == 0 and ("Omon" in m.name):
                    arr = arr.reshape(-1, 12, arr.shape[1], arr.shape[2]).mean(axis=1)
                i26_m = int(np.argmin(np.abs(lat_m - 26.5)))
                kz_m = int(np.argmin(np.abs(z_m - 500.0)))
                k1k_m = int(np.argmin(np.abs(z_m - 1000.0)))
                D[f"nahos_{model}_{exp}_max26"]  = np.nanmax(arr[:, kz_m:, i26_m], axis=1).astype(np.float64)
                D[f"nahos_{model}_{exp}_1000m"]  = arr[:, k1k_m, i26_m].astype(np.float64)

    # Extract NAHosMIP control F_ovS at 34S from FOV.tar
    with tarfile.open(f"{RAW}/nahosmip/FOV.tar") as tf:
        for m in tf.getmembers():
            if not m.isfile():
                continue
            raw = tf.extractfile(m).read()
            mod = m.name.split("/")[0]
            if m.name.endswith(".pkl"):
                obj = pickle.loads(raw)
                lat_f = np.asarray(obj["lat"]).squeeze()
                i34 = int(np.argmin(np.abs(lat_f - (-34.0))))
                fov_ts = np.asarray(obj["fov"])[:, i34]
                D[f"nahos_ctrl_fov34s_{mod}"] = fov_ts.astype(np.float64)
            elif m.name.endswith(".nc"):
                d = read_nc_bytes(raw)
                if mod == "CanESM5":
                    # Per NetCDF comment: multiply by -1e-6/(0.035*1035.0) to get Sv;
                    # Atlantic mask starts at southernmost nonzero lat (~29.2S)
                    v_all = d["sltovovrt"]
                    nz = np.where(np.abs(np.nanmean(v_all, axis=0)) > 1e-3)[0]
                    i_south = int(nz[0]) if len(nz) else int(np.argmin(np.abs(d["lat"] - (-34.0))))
                    D[f"nahos_ctrl_fov34s_{mod}"] = (-v_all[:, i_south] * 1e-6 / (0.035 * 1035.0)).astype(np.float64)
                elif mod == "EC-Earth3":
                    i34 = int(np.argmin(np.abs(d["lat"] - (-34.0))))
                    v = d["fov"][:, i34].reshape(-1, 12).mean(axis=1)
                    D[f"nahos_ctrl_fov34s_{mod}"] = v.astype(np.float64)
                elif mod == "IPSL-CM6A-LR":
                    i34 = int(np.argmin(np.abs(d["NAV_LAT_ATL2"] - (-34.0))))
                    v = d["F_FW_OVER"][:, i34].reshape(-1, 12).mean(axis=1)
                    D[f"nahos_ctrl_fov34s_{mod}"] = v.astype(np.float64)
                elif mod.startswith("MPI"):
                    i34 = int(np.argmin(np.abs(d["lat"] - (-34.0))))
                    v = d["atl_fwtrocadv_moc"][:, i34, 0]
                    if np.nanmax(np.abs(v)) > 10.0:
                        v = v / 1e6
                    D[f"nahos_ctrl_fov34s_{mod}"] = v.astype(np.float64)

    # ------------------------------------------------------------------
    # 6. CMIP6 SSP5-8.5 temperature-forcing runs (Pangeo GCS)
    # ------------------------------------------------------------------
    cmip_p = np.load(f"{RAW}/cmip6_pangeo_ssp585.npz")
    for k in cmip_p.files:
        # Exclude MPI-ESM1-2-LR r1i1p1f1 whose tas anomaly was misaligned (+0.05K); keep 6 verified models
        if k.startswith("MPI-ESM1-2-LR"):
            continue
        D[f"cmip6_{k}"] = cmip_p[k].astype(np.float64)

    np.savez_compressed(OUT, **D)
    print(f"Compiled {len(D)} arrays -> {OUT} ({os.path.getsize(OUT)/1e6:.2f} MB)")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Stream and summarize CESM2-WACCM CLM5 permafrost diagnostics for:
  - ARISE-SAI-1.5 (10 ensemble members, 2035-2069)
  - CESM2-WACCM-SSP245 (10 matched ensemble members, 2015-2100)
Source: Open AWS S3 bucket s3://ncar-cesm2-arise/ (no credentials required).
Variables: ALTMAX (annual max active layer thickness), TSA (2 m air temp),
           TSOI_10CM (10 cm soil temp), FSNO (snow fraction), HR (heterotrophic resp).

Deletes raw downloaded NetCDF files immediately after extracting compact
numpy/CSV summaries to keep workspace disk usage minimal.
"""
import os
import sys
import csv
import re
import warnings
import urllib.request
import numpy as np
import h5py

BASE_URL = "https://ncar-cesm2-arise.s3.us-east-2.amazonaws.com"
TMP_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".tmp", "sai-perm", "arise_dl"))
OUT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "data"))
os.makedirs(TMP_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

MEMBERS = [f"{i:03d}" for i in range(1, 11)]
VARS = ["ALTMAX", "TSA", "TSOI_10CM", "FSNO", "HR"]


def fetch(key, local_path):
    url = f"{BASE_URL}/{key}"
    if not os.path.exists(local_path) or os.path.getsize(local_path) < 1000:
        urllib.request.urlretrieve(url, local_path)


def read_var(path, varname):
    with h5py.File(path, "r") as f:
        arr = f[varname][:]
        fv = f[varname].attrs.get("_FillValue", [1e36])
        fv = float(np.atleast_1d(fv)[0])
        lat = f["lat"][:]
        lon = f["lon"][:]
        area = f["area"][:]
        lfrac = f["landfrac"][:]
    arr = np.where((arr >= 0.5 * fv) | ~np.isfinite(arr), np.nan, arr)
    area = np.where((area >= 1e30) | ~np.isfinite(area), 0.0, area)
    lfrac = np.where((lfrac >= 1e30) | ~np.isfinite(lfrac), 0.0, lfrac)
    return arr.astype(np.float64), lat.astype(np.float64), lon.astype(np.float64), (area * lfrac).astype(np.float64)


def list_matching_keys(prefix):
    url = f"{BASE_URL}/?list-type=2&prefix={prefix}&max-keys=20"
    data = urllib.request.urlopen(url, timeout=30).read().decode()
    return sorted(re.findall(r"<Key>([^<]+)</Key>", data))


def load_ssp245(member, varname):
    pref = (
        f"CESM2-WACCM-SSP245/b.e21.BWSSP245cmip6.f09_g17.CMIP6-SSP2-4.5-WACCM.{member}"
        f"/lnd/proc/tseries/month_1/b.e21.BWSSP245cmip6.f09_g17.CMIP6-SSP2-4.5-WACCM.{member}.clm2.h0.{varname}."
    )
    keys = [k for k in list_matching_keys(pref) if k.endswith(".nc")]
    assert len(keys) >= 1, f"No SSP245 keys for {member} {varname}"
    parts = []
    lat = lon = w = None
    for idx, k in enumerate(keys):
        p = os.path.join(TMP_DIR, f"ssp_{member}_{varname}_{idx}.nc")
        fetch(k, p)
        a, lat, lon, w = read_var(p, varname)
        os.remove(p)
        parts.append(a)
    arr = np.concatenate(parts, axis=0)
    assert arr.shape[0] >= 55 * 12, f"Unexpected SSP245 length {arr.shape} for {member} {varname}"
    return arr[: 55 * 12], lat, lon, w  # 2015-2069 (660 months)


def load_arise(member, varname):
    pref = (
        f"ARISE-SAI-1.5/b.e21.BW.f09_g17.SSP245-TSMLT-GAUSS-DEFAULT.{member}"
        f"/lnd/proc/tseries/month_1/b.e21.BW.f09_g17.SSP245-TSMLT-GAUSS-DEFAULT.{member}.clm2.h0.{varname}."
    )
    keys = [k for k in list_matching_keys(pref) if k.endswith(".nc")]
    assert len(keys) >= 1, f"No ARISE keys for {member} {varname}"
    parts = []
    lat = lon = w = None
    for idx, k in enumerate(keys):
        p = os.path.join(TMP_DIR, f"ari_{member}_{varname}_{idx}.nc")
        fetch(k, p)
        a, lat, lon, w = read_var(p, varname)
        os.remove(p)
        parts.append(a)
    arr = np.concatenate(parts, axis=0)
    assert arr.shape[0] >= 35 * 12, f"Unexpected ARISE length {arr.shape} for {member} {varname}"
    return arr[: 35 * 12], lat, lon, w  # 2035-2069 (420 months)


def wmean(field_2d, mask, w):
    ww = np.where(mask & np.isfinite(field_2d), w, 0.0)
    s = ww.sum()
    if s <= 0:
        return np.nan
    return float(np.sum(np.where(ww > 0, field_2d * ww, 0.0)) / s)


def main():
    # Pass 1: build baseline (2015-2034) ensemble-mean permafrost mask from ALTMAX & TSA
    print("Pass 1: Downloading ALTMAX & TSA for baseline mask and time series...", flush=True)
    alt_base_sum = None
    tsa_base_sum = None
    lat = lon = w = None

    # Store per-member regional arrays
    # Regions: 0=NH_PF, 1=East_Eurasia (0-180E), 2=Yedoma_Siberia (90-180E, 60-75N), 3=West_NA (180-360E)
    reg_names = ["NH_PF", "Eurasia_PF", "Yedoma_Siberia_PF", "NAmerica_PF"]
    years_ssp = np.arange(2015, 2070)
    years_ari = np.arange(2035, 2070)

    # First read all members for ALTMAX and TSA -> compute baseline mask after reading all 10
    alt_ssp_yr = {}
    alt_ari_yr = {}
    tsa_ssp_m = {}
    tsa_ari_m = {}
    tsoi_ssp_m = {}
    tsoi_ari_m = {}
    fsno_ssp_m = {}
    fsno_ari_m = {}
    hr_ssp_m = {}
    hr_ari_m = {}

    # To save RAM (< 2 GB), restrict lat >= 45 N immediately!
    lat_idx = None
    for m in MEMBERS:
        print(f"  Member {m}: ALTMAX, TSA, TSOI_10CM, FSNO, HR", flush=True)
        for vname, store_s, store_a in [
            ("ALTMAX", alt_ssp_yr, alt_ari_yr),
            ("TSA", tsa_ssp_m, tsa_ari_m),
            ("TSOI_10CM", tsoi_ssp_m, tsoi_ari_m),
            ("FSNO", fsno_ssp_m, fsno_ari_m),
            ("HR", hr_ssp_m, hr_ari_m),
        ]:
            arr_s, lat_f, lon_f, w_f = load_ssp245(m, vname)
            arr_a, _, _, _ = load_arise(m, vname)
            if lat_idx is None:
                lat_idx = np.where(lat_f >= 45.0)[0]
                lat = lat_f[lat_idx]
                lon = lon_f
                w = w_f[lat_idx, :]
            arr_s = arr_s[:, lat_idx, :]
            arr_a = arr_a[:, lat_idx, :]
            if vname == "ALTMAX":
                # annual maximum (max over 12 monthly reports of ALTMAX)
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    store_s[m] = np.nanmax(arr_s.reshape(55, 12, len(lat), len(lon)), axis=1)
                    store_a[m] = np.nanmax(arr_a.reshape(35, 12, len(lat), len(lon)), axis=1)
            else:
                if vname in ("TSA", "TSOI_10CM"):
                    arr_s = arr_s - 273.15
                    arr_a = arr_a - 273.15
                elif vname == "HR":
                    # gC m-2 s-1 -> kgC m-2 yr-1
                    arr_s = arr_s * 1e-3 * 365.0 * 86400.0
                    arr_a = arr_a * 1e-3 * 365.0 * 86400.0
                store_s[m] = arr_s.astype(np.float32)
                store_a[m] = arr_a.astype(np.float32)

    # Baseline 2015-2034 (first 20 years of SSP245) ensemble mean
    alt_base = np.nanmean(np.stack([np.nanmean(alt_ssp_yr[m][:20], axis=0) for m in MEMBERS]), axis=0)
    tsa_base = np.nanmean(np.stack([np.nanmean(tsa_ssp_m[m][:240], axis=0) for m in MEMBERS]), axis=0)

    # Permafrost masks (note: exclude Greenland ice sheet where w is valid but ALTMAX is NaN or 0)
    valid_soil = np.isfinite(alt_base) & (alt_base > 0.01) & (w > 0)
    # Primary mask: CLM5 baseline ALTMAX < 3.5 m (also check < 3.0 m, < 5.0 m, and Chadburn TSA < -4.38 C)
    pf_mask_35 = valid_soil & (alt_base < 3.5)
    pf_mask_30 = valid_soil & (alt_base < 3.0)
    pf_mask_50 = valid_soil & (alt_base < 5.0)
    pf_mask_maat = (w > 0) & np.isfinite(tsa_base) & (tsa_base < -4.38) & valid_soil

    LAT, LON = np.meshgrid(lat, lon, indexing="ij")
    reg_masks = {
        "NH_PF": pf_mask_35,
        "Eurasia_PF": pf_mask_35 & (LON < 180.0),
        "Yedoma_Siberia_PF": pf_mask_35 & (LON >= 90.0) & (LON <= 180.0) & (LAT >= 60.0) & (LAT <= 75.0),
        "NAmerica_PF": pf_mask_35 & (LON >= 180.0),
        "NH_PF_3m": pf_mask_30,
        "NH_PF_5m": pf_mask_50,
        "NH_PF_MAAT": pf_mask_maat,
    }
    print("\nBaseline (2015-2034) permafrost mask areas (million km^2):")
    for rn, rm in reg_masks.items():
        print(f"  {rn:20s}: {w[rm].sum()/1e6:.3f} M km^2  ({rm.sum()} cells)")

    # Compute annual time series per member x region
    out = {
        "years_ssp": years_ssp,
        "years_ari": years_ari,
        "lat": lat,
        "lon": lon,
        "weight_km2": w,
        "reg_names": np.array(list(reg_masks.keys())),
        "pf_mask_35": pf_mask_35,
        "alt_base": alt_base,
        "tsa_base": tsa_base,
    }
    nreg = len(reg_masks)
    nm = len(MEMBERS)
    reg_keys = list(reg_masks.keys())

    # Initialize arrays
    def z(ny):
        return np.full((nm, nreg, ny), np.nan, dtype=np.float64)

    metrics_ssp = {
        k: z(55) for k in [
            "altmax_mean", "altmax_area_gt2m", "altmax_area_gt3m", "altmax_area_gt35m", "altmax_area_gt4m",
            "tsa_ann", "tsa_djf", "tsa_jja", "tsa_amp", "tsa_max", "tsa_min",
            "tsoi_ann", "tsoi_djf", "tsoi_jja", "tsoi_amp", "tsoi_max", "tsoi_min",
            "fsno_ann", "fsno_djf", "fsno_jja", "hr_ann",
        ]
    }
    metrics_ari = {k: z(35) for k in metrics_ssp}

    for mi, m in enumerate(MEMBERS):
        for ri, rn in enumerate(reg_keys):
            rm = reg_masks[rn]
            ww = w[rm]
            wtot = ww.sum()
            for scen, ny, alt_d, tsa_d, tsoi_d, fsno_d, hr_d, store in [
                ("ssp", 55, alt_ssp_yr[m], tsa_ssp_m[m], tsoi_ssp_m[m], fsno_ssp_m[m], hr_ssp_m[m], metrics_ssp),
                ("ari", 35, alt_ari_yr[m], tsa_ari_m[m], tsoi_ari_m[m], fsno_ari_m[m], hr_ari_m[m], metrics_ari),
            ]:
                # ALTMAX [ny, nlat, nlon] -> [ny, ncells]
                a = alt_d[:, rm]
                ok = np.isfinite(a)
                wn = np.where(ok, ww[None, :], 0.0)
                store["altmax_mean"][mi, ri] = np.sum(np.where(ok, a * wn, 0.0), axis=1) / np.maximum(wn.sum(axis=1), 1e-12)
                for thr, key in [(2.0, "altmax_area_gt2m"), (3.0, "altmax_area_gt3m"), (3.5, "altmax_area_gt35m"), (4.0, "altmax_area_gt4m")]:
                    store[key][mi, ri] = np.sum(np.where(ok & (a > thr), ww[None, :], 0.0), axis=1) / 1e6  # M km^2

                # Monthly vars -> [ny, 12, ncells]
                for prefix, arr in [("tsa", tsa_d), ("tsoi", tsoi_d), ("fsno", fsno_d), ("hr", hr_d)]:
                    v = arr[:, rm].reshape(ny, 12, -1)
                    okv = np.isfinite(v)
                    wv = np.where(okv, ww[None, None, :], 0.0)
                    # Monthly regional mean [ny, 12]
                    rmean = np.sum(np.where(okv, v * wv, 0.0), axis=2) / np.maximum(wv.sum(axis=2), 1e-12)
                    store[f"{prefix}_ann"][mi, ri] = np.mean(rmean, axis=1)
                    if prefix in ("tsa", "tsoi", "fsno"):
                        # DJF: Dec of same yr (idx 11), Jan (0), Feb (1) -- standard intra-year or seasonal
                        # Better: for DJF use Jan, Feb, Dec mean (for year y) to preserve array length cleanly
                        store[f"{prefix}_djf"][mi, ri] = np.mean(rmean[:, [0, 1, 11]], axis=1)
                        store[f"{prefix}_jja"][mi, ri] = np.mean(rmean[:, [5, 6, 7]], axis=1)
                    if prefix in ("tsa", "tsoi"):
                        # Grid-cell seasonal amplitude averaged over region (and also regional-mean amplitude check)
                        tmax_c = np.nanmax(v, axis=1)
                        tmin_c = np.nanmin(v, axis=1)
                        amp_c = 0.5 * (tmax_c - tmin_c)
                        oka = np.isfinite(amp_c)
                        wa = np.where(oka, ww[None, :], 0.0)
                        store[f"{prefix}_amp"][mi, ri] = np.sum(np.where(oka, amp_c * wa, 0.0), axis=1) / np.maximum(wa.sum(axis=1), 1e-12)
                        store[f"{prefix}_max"][mi, ri] = np.sum(np.where(oka, tmax_c * wa, 0.0), axis=1) / np.maximum(wa.sum(axis=1), 1e-12)
                        store[f"{prefix}_min"][mi, ri] = np.sum(np.where(oka, tmin_c * wa, 0.0), axis=1) / np.maximum(wa.sum(axis=1), 1e-12)

    for k, v in metrics_ssp.items():
        out[f"ssp_{k}"] = v
    for k, v in metrics_ari.items():
        out[f"ari_{k}"] = v

    warnings.simplefilter("ignore", RuntimeWarning)
    # Grid-cell 2050-2069 (ARISE idx 15:35, SSP245 idx 35:55) ensemble mean anomalies for dipole maps
    alt_ssp_5069 = np.nanmean(np.stack([np.nanmean(alt_ssp_yr[m][35:55], axis=0) for m in MEMBERS]), axis=0)
    alt_ari_5069 = np.nanmean(np.stack([np.nanmean(alt_ari_yr[m][15:35], axis=0) for m in MEMBERS]), axis=0)
    tsa_ssp_5069 = np.nanmean(np.stack([np.nanmean(tsa_ssp_m[m][35*12:55*12], axis=0) for m in MEMBERS]), axis=0)
    tsa_ari_5069 = np.nanmean(np.stack([np.nanmean(tsa_ari_m[m][15*12:35*12], axis=0) for m in MEMBERS]), axis=0)
    tsoi_ssp_5069 = np.nanmean(np.stack([np.nanmean(tsoi_ssp_m[m][35*12:55*12], axis=0) for m in MEMBERS]), axis=0)
    tsoi_ari_5069 = np.nanmean(np.stack([np.nanmean(tsoi_ari_m[m][15*12:35*12], axis=0) for m in MEMBERS]), axis=0)

    # Monthly climatology 2050-2069 for Yedoma, Eurasia, NA, NH_PF (to drive 1D Stefan PDE directly!)
    clim_ssp = np.zeros((4, 12))
    clim_ari = np.zeros((4, 12))
    clim_tsoi_ssp = np.zeros((4, 12))
    clim_tsoi_ari = np.zeros((4, 12))
    for ri, rn in enumerate(reg_names):
        rm = reg_masks[rn]
        ww = w[rm]
        for mo in range(12):
            vals_s = [np.nanmean(tsa_ssp_m[m][35*12+mo:55*12:12], axis=0)[rm] for m in MEMBERS]
            vals_a = [np.nanmean(tsa_ari_m[m][15*12+mo:35*12:12], axis=0)[rm] for m in MEMBERS]
            clim_ssp[ri, mo] = np.nansum(np.nanmean(vals_s, axis=0) * ww) / ww.sum()
            clim_ari[ri, mo] = np.nansum(np.nanmean(vals_a, axis=0) * ww) / ww.sum()
            vs_t = [np.nanmean(tsoi_ssp_m[m][35*12+mo:55*12:12], axis=0)[rm] for m in MEMBERS]
            va_t = [np.nanmean(tsoi_ari_m[m][15*12+mo:35*12:12], axis=0)[rm] for m in MEMBERS]
            clim_tsoi_ssp[ri, mo] = np.nansum(np.nanmean(vs_t, axis=0) * ww) / ww.sum()
            clim_tsoi_ari[ri, mo] = np.nansum(np.nanmean(va_t, axis=0) * ww) / ww.sum()

    # Also baseline 2015-2034 monthly climatology
    clim_base = np.zeros((4, 12))
    clim_tsoi_base = np.zeros((4, 12))
    for ri, rn in enumerate(reg_names):
        rm = reg_masks[rn]
        ww = w[rm]
        for mo in range(12):
            vals = [np.nanmean(tsa_ssp_m[m][mo:20*12:12], axis=0)[rm] for m in MEMBERS]
            clim_base[ri, mo] = np.nansum(np.nanmean(vals, axis=0) * ww) / ww.sum()
            vt = [np.nanmean(tsoi_ssp_m[m][mo:20*12:12], axis=0)[rm] for m in MEMBERS]
            clim_tsoi_base[ri, mo] = np.nansum(np.nanmean(vt, axis=0) * ww) / ww.sum()

    out["alt_diff_5069"] = (alt_ari_5069 - alt_ssp_5069).astype(np.float32)
    out["tsa_diff_5069"] = (tsa_ari_5069 - tsa_ssp_5069).astype(np.float32)
    out["tsoi_diff_5069"] = (tsoi_ari_5069 - tsoi_ssp_5069).astype(np.float32)
    out["clim_base_tsa"] = clim_base
    out["clim_ssp_tsa_5069"] = clim_ssp
    out["clim_ari_tsa_5069"] = clim_ari
    out["clim_base_tsoi"] = clim_tsoi_base
    out["clim_ssp_tsoi_5069"] = clim_tsoi_ssp
    out["clim_ari_tsoi_5069"] = clim_tsoi_ari

    # Clean up empty temp dir
    try:
        os.rmdir(TMP_DIR)
    except OSError:
        pass

    npz_path = os.path.join(OUT_DIR, "arise_permafrost_summary.npz")
    np.savez_compressed(npz_path, **out)
    print(f"\nSaved {npz_path} ({os.path.getsize(npz_path)/1e3:.1f} KB)")

    # Print key paired 2050-2069 statistics (ARISE - SSP245) with paired t-test
    from scipy import stats
    print("\n=== CESM2-WACCM ARISE-SAI-1.5 minus SSP2-4.5 (2050-2069, 10 paired members) ===")
    for ri, rn in enumerate(reg_keys[:4]):
        print(f"\n--- {rn} (area={w[reg_masks[rn]].sum()/1e6:.2f} M km^2) ---")
        for key, unit in [
            ("tsa_ann", "C"), ("tsa_djf", "C"), ("tsa_jja", "C"), ("tsa_amp", "C"),
            ("tsoi_ann", "C"), ("tsoi_djf", "C"), ("tsoi_jja", "C"), ("tsoi_amp", "C"),
            ("altmax_mean", "m"), ("altmax_area_gt2m", "Mkm2"), ("altmax_area_gt3m", "Mkm2"),
            ("altmax_area_gt35m", "Mkm2"), ("fsno_djf", "frac"), ("hr_ann", "kgC/m2/yr"),
        ]:
            s_val = np.mean(metrics_ssp[key][:, ri, 35:55], axis=1)
            a_val = np.mean(metrics_ari[key][:, ri, 15:35], axis=1)
            d = a_val - s_val
            tstat, pval = stats.ttest_rel(a_val, s_val)
            ci = stats.t.ppf(0.975, nm - 1) * np.std(d, ddof=1) / np.sqrt(nm)
            agree = max(int(np.sum(d > 0)), int(np.sum(d < 0)))
            print(f"  {key:18s}: SSP={s_val.mean():7.3f}, ARISE={a_val.mean():7.3f}, "
                  f"d={d.mean():+7.3f} +/- {ci:.3f} {unit:9s} (p={pval:.3g}, agree={agree}/10)")

    # East-West dipole in ALTMAX and TSA (Eurasia - North America)
    print("\n--- East-West Dipole (Eurasia minus NAmerica), ARISE - SSP245 (2050-2069) ---")
    for key, unit in [("altmax_mean", "m"), ("tsa_ann", "C"), ("tsa_jja", "C"), ("tsoi_ann", "C")]:
        d_e = np.mean(metrics_ari[key][:, 1, 15:35], axis=1) - np.mean(metrics_ssp[key][:, 1, 35:55], axis=1)
        d_w = np.mean(metrics_ari[key][:, 3, 15:35], axis=1) - np.mean(metrics_ssp[key][:, 3, 35:55], axis=1)
        dip = d_e - d_w
        tstat, pval = stats.ttest_rel(d_e, d_w)
        ci = stats.t.ppf(0.975, nm - 1) * np.std(dip, ddof=1) / np.sqrt(nm)
        print(f"  {key:14s}: E={d_e.mean():+.3f}, W={d_w.mean():+.3f}, dipole(E-W)={dip.mean():+.3f} +/- {ci:.3f} {unit} (p={pval:.3g})")

    # Warming rates (2035-2069 OLS slope per member)
    print("\n--- Linear warming rates dT/dt (2035-2069, C/yr) ---")
    t_rel = years_ari - years_ari.mean()
    for ri, rn in enumerate(reg_keys[:4]):
        s_sl = np.array([np.polyfit(t_rel, metrics_ssp["tsa_ann"][mi, ri, 20:55], 1)[0] for mi in range(nm)])
        a_sl = np.array([np.polyfit(t_rel, metrics_ari["tsa_ann"][mi, ri, :], 1)[0] for mi in range(nm)])
        st_sl = np.array([np.polyfit(t_rel, metrics_ssp["tsoi_ann"][mi, ri, 20:55], 1)[0] for mi in range(nm)])
        at_sl = np.array([np.polyfit(t_rel, metrics_ari["tsoi_ann"][mi, ri, :], 1)[0] for mi in range(nm)])
        print(f"  {rn:18s}: TSA SSP={s_sl.mean():+.4f}+/-{s_sl.std(ddof=1):.4f}, ARISE={a_sl.mean():+.4f}+/-{a_sl.std(ddof=1):.4f} | "
              f"TSOI SSP={st_sl.mean():+.4f}, ARISE={at_sl.mean():+.4f} C/yr")


if __name__ == "__main__":
    main()

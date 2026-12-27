#!/usr/bin/env python3
"""Analyze CMIP6 piControl & SSP585 tas/pr over Greenland and global mean.
Uses h5py (NetCDF4/HDF5) directly; no netCDF4-python required.
Extracts:
  1. Greenland JJA (60-84N, 285-350E / land-weighted approximation) internal variability:
     interannual std sigma_JJA, lag-1 autocorrelation phi_1 (AR(1)), AR(2) coeffs,
     decadal/multi-decadal std ratio vs AR(1) (testing low-freq persistence),
     and global-mean annual internal variability sigma_GMT, phi_1_GMT.
  2. Regional amplification a_JJA = dT_Grl_JJA / dGMT, winter/summer ratio a_DJF/a_JJA,
     and Clausius-Clapeyron precipitation sensitivity gamma_p (% / K of Grl JJA or GMT).
"""
import glob, os, json
import numpy as np
import h5py

def read_nc(path, var):
    with h5py.File(path, 'r') as f:
        lat = np.array(f['lat'][:], dtype=float)
        lon = np.array(f['lon'][:], dtype=float)
        time = np.array(f['time'][:], dtype=float)
        data = np.array(f[var][:], dtype=float)
        # handle fill values / missing
        fill = f[var].attrs.get('_FillValue', None)
        miss = f[var].attrs.get('missing_value', None)
        for fv in (fill, miss):
            if fv is not None:
                fv = float(np.atleast_1d(fv)[0])
                data = np.where(np.isclose(data, fv, rtol=1e-5) | (np.abs(data) > 1e15), np.nan, data)
        # time units & calendar
        tunits = f['time'].attrs.get('units', b'')
        if isinstance(tunits, bytes): tunits = tunits.decode()
        cal = f['time'].attrs.get('calendar', b'')
        if isinstance(cal, bytes): cal = cal.decode()
    return lat, lon, time, data, tunits, cal

def area_mean(field, lat, lon, lat_range=None, lon_range=None):
    # field shape: (nt, nlat, nlon)
    lon_m = np.mod(lon, 360.0)
    lmask = np.ones(len(lat), dtype=bool)
    omask = np.ones(len(lon), dtype=bool)
    if lat_range is not None:
        lmask = (lat >= lat_range[0]) & (lat <= lat_range[1])
    if lon_range is not None:
        lo0, lo1 = lon_range
        if lo0 <= lo1:
            omask = (lon_m >= lo0) & (lon_m <= lo1)
        else:
            omask = (lon_m >= lo0) | (lon_m <= lo1)
    sub = field[:, lmask, :][:, :, omask]
    w = np.cos(np.deg2rad(lat[lmask]))[:, None]
    w = np.broadcast_to(w, sub.shape[1:])
    valid = np.isfinite(sub)
    num = np.nansum(sub * w[None, :, :], axis=(1, 2))
    den = np.sum(valid * w[None, :, :], axis=(1, 2))
    return num / den

def ar_stats(x):
    # linearly detrend to remove any tiny piControl drift
    t = np.arange(len(x), dtype=float)
    p = np.polyfit(t, x, 1)
    xd = x - np.polyval(p, t)
    sig = float(np.std(xd, ddof=1))
    # lag-1 autocorrelation
    r1 = float(np.corrcoef(xd[:-1], xd[1:])[0, 1])
    r2 = float(np.corrcoef(xd[:-2], xd[2:])[0, 1])
    r5 = float(np.corrcoef(xd[:-5], xd[5:])[0, 1]) if len(xd) > 20 else np.nan
    # AR(2) OLS: x_t = a1 x_{t-1} + a2 x_{t-2} + eps
    Y = xd[2:]
    X = np.column_stack([xd[1:-1], xd[:-2]])
    beta = np.linalg.lstsq(X, Y, rcond=None)[0]
    resid = Y - X @ beta
    sig_eps_ar1 = float(np.std(xd[1:] - r1 * xd[:-1], ddof=1))
    sig_eps_ar2 = float(np.std(resid, ddof=1))
    # Decadal & 20-yr block std ratio relative to theoretical AR(1)
    def block_std(arr, k):
        nb = len(arr) // k
        if nb < 4: return np.nan
        return float(np.std(arr[:nb*k].reshape(nb, k).mean(axis=1), ddof=1))
    def ar1_block_std_ratio(phi, k):
        # Var(mean of k AR(1) steps) / Var(x)
        s = k + 2.0 * sum((k - j) * (phi ** j) for j in range(1, k))
        return float(np.sqrt(s) / k)
    s10 = block_std(xd, 10)
    s20 = block_std(xd, 20)
    s10_ar1 = sig * ar1_block_std_ratio(max(r1, 0.0), 10)
    s20_ar1 = sig * ar1_block_std_ratio(max(r1, 0.0), 20)
    # Effective sample / integral timescale tau_int = 1 + 2 sum r_k
    lags = min(15, len(xd) // 6)
    acf = [float(np.corrcoef(xd[:-k], xd[k:])[0, 1]) for k in range(1, lags + 1)]
    return {
        'n_yr': int(len(xd)),
        'drift_per_century': float(p[0] * 100.0),
        'sigma': sig,
        'ar1_phi': r1,
        'ar1_sigma_eps': sig_eps_ar1,
        'r2': r2,
        'r5': r5,
        'ar2_coeffs': [float(beta[0]), float(beta[1])],
        'ar2_sigma_eps': sig_eps_ar2,
        'std_10yr': s10,
        'std_10yr_ar1_pred': s10_ar1,
        'ratio_10yr_vs_ar1': float(s10 / s10_ar1) if np.isfinite(s10) and s10_ar1 > 0 else np.nan,
        'std_20yr': s20,
        'std_20yr_ar1_pred': s20_ar1,
        'ratio_20yr_vs_ar1': float(s20 / s20_ar1) if np.isfinite(s20) and s20_ar1 > 0 else np.nan,
        'acf_1_to_10': acf[:10],
        'tau_ar1_yr': float(-1.0 / np.log(r1)) if r1 > 0 else 0.0,
    }

def main():
    out = {'piControl': {}, 'ssp585': {}}
    # Greenland interior/land box matching Bochow et al. 2023 region (approx 60-84N, 300-342E = 60W-18W; also check broader 285-350E)
    GRL_LAT = (60.0, 84.0)
    GRL_LON = (300.0, 342.0)  # 60W-18W (core Greenland)
    GRL_LON_BROAD = (285.0, 350.0)
    for p in sorted(glob.glob('.tmp/overshoot-prob/cmip6/tas_Amon_*_piControl_*.nc')):
        model = os.path.basename(p).split('_')[2]
        print('Processing piControl:', model, os.path.basename(p))
        lat, lon, time, tas, tunits, cal = read_nc(p, 'tas')
        nt = tas.shape[0]
        nyr = nt // 12
        tas = tas[:nyr * 12]
        gmt_mon = area_mean(tas, lat, lon)
        grl_mon = area_mean(tas, lat, lon, GRL_LAT, GRL_LON)
        grl_b_mon = area_mean(tas, lat, lon, GRL_LAT, GRL_LON_BROAD)
        gmt_ann = gmt_mon.reshape(nyr, 12).mean(axis=1)
        # JJA = months 5,6,7 (0-indexed: Jan=0)
        grl_jja = grl_mon.reshape(nyr, 12)[:, [5, 6, 7]].mean(axis=1)
        grl_b_jja = grl_b_mon.reshape(nyr, 12)[:, [5, 6, 7]].mean(axis=1)
        grl_ann = grl_mon.reshape(nyr, 12).mean(axis=1)
        # DJF (skip partial first/last)
        m12 = grl_mon.reshape(nyr, 12)
        grl_djf = (m12[:-1, 11] + m12[1:, 0] + m12[1:, 1]) / 3.0
        # JJA regression residual on GMT (to check coupled vs independent variability)
        slope = np.polyfit(gmt_ann, grl_jja, 1)[0]
        corr = float(np.corrcoef(gmt_ann, grl_jja)[0, 1])
        out['piControl'][model] = {
            'file': os.path.basename(p),
            'n_years': nyr,
            'gmt_ann': ar_stats(gmt_ann),
            'grl_jja': ar_stats(grl_jja),
            'grl_broad_jja': ar_stats(grl_b_jja),
            'grl_ann': ar_stats(grl_ann),
            'grl_djf': ar_stats(grl_djf),
            'corr_gmt_grljja': corr,
            'reg_grljja_on_gmt': float(slope),
            'grl_jja_mean_C': float(np.mean(grl_jja) - 273.15),
        }
        print(f"  {model}: nyr={nyr}, sig_JJA={out['piControl'][model]['grl_jja']['sigma']:.3f} K, "
              f"phi1={out['piControl'][model]['grl_jja']['ar1_phi']:.3f}, "
              f"10yr_ratio={out['piControl'][model]['grl_jja']['ratio_10yr_vs_ar1']:.2f}, "
              f"sig_GMT={out['piControl'][model]['gmt_ann']['sigma']:.3f} K, corr={corr:.2f}")

    # Process ssp585 tas & pr pairs if present
    for p in sorted(glob.glob('.tmp/overshoot-prob/cmip6/tas_Amon_*_ssp585_*.nc')):
        model = os.path.basename(p).split('_')[2]
        lat, lon, time, tas, tunits, cal = read_nc(p, 'tas')
        nt = tas.shape[0]; nyr = nt // 12; tas = tas[:nyr * 12]
        gmt_ann = area_mean(tas, lat, lon).reshape(nyr, 12).mean(axis=1)
        grl_mon = area_mean(tas, lat, lon, GRL_LAT, GRL_LON).reshape(nyr, 12)
        grl_jja = grl_mon[:, [5, 6, 7]].mean(axis=1)
        grl_djf = (grl_mon[:-1, 11] + grl_mon[1:, 0] + grl_mon[1:, 1]) / 3.0
        a_jja = float(np.polyfit(gmt_ann, grl_jja, 1)[0])
        a_djf = float(np.polyfit(gmt_ann[1:], grl_djf, 1)[0])
        rec = {'tas_file': os.path.basename(p), 'n_years': nyr, 'a_jja': a_jja, 'a_djf': a_djf, 'djf_to_jja': a_djf / a_jja, 'dGMT': float(gmt_ann[-10:].mean() - gmt_ann[:10].mean())}
        pr_matches = glob.glob(f'.tmp/overshoot-prob/cmip6/pr_Amon_{model}_ssp585_*.nc')
        if pr_matches:
            latp, lonp, timep, pr, _, _ = read_nc(pr_matches[0], 'pr')
            pr = pr[:nyr * 12]
            pr_ann = area_mean(pr, latp, lonp, GRL_LAT, GRL_LON).reshape(nyr, 12).mean(axis=1)
            # % change per K of Grl JJA temperature (matching Bochow 2023 ED Table 2!)
            pr_rel = 100.0 * (pr_ann / pr_ann[:10].mean() - 1.0)
            gamma_p_jja = float(np.polyfit(grl_jja - grl_jja[:10].mean(), pr_rel, 1)[0])
            gamma_p_gmt = float(np.polyfit(gmt_ann - gmt_ann[:10].mean(), pr_rel, 1)[0])
            rec['gamma_p_pct_per_K_jja'] = gamma_p_jja
            rec['gamma_p_pct_per_K_gmt'] = gamma_p_gmt
            rec['pr_file'] = os.path.basename(pr_matches[0])
        out['ssp585'][model] = rec
        print(f"  SSP585 {model}: a_JJA={a_jja:.3f}, a_DJF/a_JJA={a_djf/a_jja:.3f}, gamma_p={rec.get('gamma_p_pct_per_K_jja', float('nan')):.2f}%/K_JJA")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'cmip6_calibration.json')
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print('Saved', out_path)

if __name__ == '__main__':
    main()

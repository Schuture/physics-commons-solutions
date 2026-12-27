#!/usr/bin/env python3
"""
Analyze paired ARISE-SAI-1.5 vs SSP2-4.5 Amazon hydroclimate, thermodynamic VPD
decomposition, surface/root-zone soil moisture, ET partitioning, moisture
recycling proxy, interactive fire (CESM2), and dynamic vegetation (UKESM1).
"""
import argparse
import json
import os
import numpy as np
from scipy import stats

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
EPS = 0.62198  # Rd / Rv
LV = 2.501e6   # J kg-1 latent heat of vaporization
GAMMA_CONST = 0.665e-3  # kPa K-1 Pa^-1 psychrometric constant factor (cp / (eps * Lv))

# Canonical analysis regions: (lat_min, lat_max, lon_min, lon_max) in deg E (-180..180)
REGIONS = {
    "Basin": (-15.0, 5.0, -78.0, -48.0),
    "NW":    (-5.0, 5.0, -78.0, -63.0),
    "NE":    (-5.0, 5.0, -63.0, -48.0),
    "SW":    (-15.0, -5.0, -78.0, -63.0),
    "SE":    (-15.0, -5.0, -63.0, -48.0),
    "Parry": (-20.0, 14.0, -83.0, -34.0),  # cf. Parry et al. (2026) ESD box (clipped to cache -22..12,-85..-40)
}

SEASONS = {
    "ANN": list(range(1, 13)),
    "DJF": [12, 1, 2],
    "MAM": [3, 4, 5],
    "JJA": [6, 7, 8],
    "JAS": [7, 8, 9],
    "ASO": [8, 9, 10],
    "SON": [9, 10, 11],
}


def esat_kpa(T_c):
    """Bolton (1980) saturation vapor pressure over liquid water in kPa."""
    return 0.6112 * np.exp(17.67 * T_c / (T_c + 243.5))


def desat_dT_kpa(T_c):
    """Exact derivative of Bolton (1980) saturation vapor pressure (kPa K^-1)."""
    es = esat_kpa(T_c)
    return es * 17.67 * 243.5 / (T_c + 243.5) ** 2


def ea_from_q_p_kpa(q, ps_pa):
    """Actual vapor pressure (kPa) from specific humidity (kg/kg) and surface pressure (Pa)."""
    p_kpa = ps_pa * 1e-3
    return q * p_kpa / (EPS + (1.0 - EPS) * q)


def vpd_from_tqp(T_c, q, ps_pa):
    """VPD in kPa clamped >= 0."""
    return np.maximum(0.0, esat_kpa(T_c) - ea_from_q_p_kpa(q, ps_pa))


def vpd_from_trh(T_c, rh_pct):
    """VPD in kPa from T (C) and RH (%)."""
    rh = np.clip(rh_pct, 0.0, 100.0) * 0.01
    return np.maximum(0.0, esat_kpa(T_c) * (1.0 - rh))


def shapley_vpd_tqp(T0, q0, p0, T1, q1, p1):
    """
    Exact 3-factor Shapley decomposition of delta VPD = VPD(T1,q1,p1) - VPD(T0,q0,p0)
    into T, q, and ps contributions (residual identically zero up to float precision).
    Weights for 3 players: (|S|!(n-|S|-1)!)/n! -> 1/3 for |S|=0,2; 1/6 for |S|=1.
    """
    f = vpd_from_tqp
    # All 8 corners
    v000 = f(T0, q0, p0)
    v100 = f(T1, q0, p0)
    v010 = f(T0, q1, p0)
    v001 = f(T0, q0, p1)
    v110 = f(T1, q1, p0)
    v101 = f(T1, q0, p1)
    v011 = f(T0, q1, p1)
    v111 = f(T1, q1, p1)
    dT = (v100 - v000) / 3 + (v110 - v010) / 6 + (v101 - v001) / 6 + (v111 - v011) / 3
    dq = (v010 - v000) / 3 + (v110 - v100) / 6 + (v011 - v001) / 6 + (v111 - v101) / 3
    dp = (v001 - v000) / 3 + (v101 - v100) / 6 + (v011 - v010) / 6 + (v111 - v110) / 3
    return v111 - v000, dT, dq, dp


def shapley_vpd_trh(T0, rh0, T1, rh1):
    """Exact 2-factor Shapley decomposition of delta VPD into T (at const RH) and RH (at const T)."""
    f = vpd_from_trh
    dT = 0.5 * ((f(T1, rh0) - f(T0, rh0)) + (f(T1, rh1) - f(T0, rh1)))
    drh = 0.5 * ((f(T0, rh1) - f(T0, rh0)) + (f(T1, rh1) - f(T1, rh0)))
    return f(T1, rh1) - f(T0, rh0), dT, drh


def fao56_pet_mm_month(T_c, vpd_kpa, ps_pa, avail_wm2, u2=1.5, days=30.4375):
    """
    FAO-56 Penman-Monteith reference evapotranspiration (mm month^-1) using GCM
    surface available energy (Rn - G ≈ LH + SH, clamped >= 0) and aerodynamic VPD term.
    avail_wm2 * 0.0864 -> MJ m^-2 day^-1.
    """
    Rn_mj = np.maximum(0.0, avail_wm2) * 0.0864
    delta = desat_dT_kpa(T_c)
    gamma = GAMMA_CONST * (ps_pa * 1e-3)
    num = 0.408 * delta * Rn_mj + gamma * (900.0 / (T_c + 273.15)) * u2 * vpd_kpa
    den = delta + gamma * (1.0 + 0.34 * u2)
    et_day = np.maximum(0.0, num / den)
    return et_day * days


def mcwd_from_monthly(p_minus_e, months_arr, wet_start_month=None):
    """
    Compute annual Maximum Cumulative Water Deficit (mm, <= 0) for each grid cell
    and hydrological year. p_minus_e has shape (T, nlat, nlon) in mm/month.
    Uses recursive WD_t = min(0, WD_{t-1} + (P_t - E_t)) after a 12-month spin-up
    reset (starting from each cell's wettest month of the climatology to eliminate
    calendar-boundary artifacts, cf. Aragao et al. 2007).
    """
    T, ny, nx = p_minus_e.shape
    nyr = T // 12
    # Reshape to (nyr, 12, ny, nx) assuming contiguous Jan..Dec years
    arr = p_minus_e[:nyr * 12].reshape(nyr, 12, ny, nx)
    # Build climatological monthly mean to find wettest month per cell
    clim = np.nanmean(arr, axis=0)  # (12, ny, nx)
    if wet_start_month is None:
        w0 = np.nanargmax(np.where(np.isfinite(clim), clim, -1e9), axis=0)  # (ny, nx), 0..11
    else:
        w0 = np.full((ny, nx), wet_start_month - 1, dtype=int)
    # Compute rolling deficit starting at each cell's wettest month for each year
    # Use vectorized shift over full series after 1-cycle warm-up
    mcwd = np.full((nyr, ny, nx), np.nan, dtype=np.float64)
    # For simplicity & exactness, handle per-cell wettest month m0 in 0..11
    for m0 in range(12):
        mask = (w0 == m0)
        if not np.any(mask):
            continue
        sub = p_minus_e[:, mask]  # (T, K)
        # Re-index into hydrological years starting at m0: start from first occurrence of m0
        # For complete years, use indices m0 .. m0 + 12*(nyr-1) - 1 (plus wrap)
        # Actually run continuously over full series, resetting WD=0 at month m0
        wd = np.zeros(sub.shape[1], dtype=np.float64)
        yr_min = np.full((nyr - 1, sub.shape[1]), 0.0, dtype=np.float64)
        for t_idx in range(m0, m0 + 12 * (nyr - 1)):
            step = t_idx - m0
            hy = step // 12
            if step % 12 == 0:
                wd[:] = 0.0
            wd = np.minimum(0.0, wd + np.where(np.isfinite(sub[t_idx]), sub[t_idx], 0.0))
            yr_min[hy] = np.minimum(yr_min[hy], wd)
        mcwd[:nyr - 1, mask] = yr_min
    return np.nanmean(mcwd[:nyr - 1], axis=0), mcwd[:nyr - 1]


def dry_season_length(p_mm_mo, thresh=100.0):
    """Mean annual count of months with P < thresh (mm/month)."""
    T, ny, nx = p_mm_mo.shape
    nyr = T // 12
    arr = p_mm_mo[:nyr * 12].reshape(nyr, 12, ny, nx)
    valid = np.all(np.isfinite(arr), axis=1)
    cnt = np.sum(arr < thresh, axis=1).astype(np.float64)
    cnt[~valid] = np.nan
    return np.nanmean(cnt, axis=0), cnt


def local_driest_3mo_mask(p_clim_12):
    """Boolean mask (12, ny, nx) selecting each cell's climatological driest 3 consecutive months."""
    _, ny, nx = p_clim_12.shape
    s3 = np.zeros((12, ny, nx))
    for k in range(3):
        s3 += np.roll(p_clim_12, -k, axis=0)
    m0 = np.nanargmin(np.where(np.isfinite(s3), s3, 1e9), axis=0)
    mask = np.zeros((12, ny, nx), dtype=bool)
    ii, jj = np.meshgrid(np.arange(ny), np.arange(nx), indexing="ij")
    for k in range(3):
        mask[(m0 + k) % 12, ii, jj] = True
    return mask


def area_weights(lat, land_frac, region_box, lon):
    """Cosine-latitude * land_frac weights inside region_box."""
    lat0, lat1, lon0, lon1 = region_box
    lmask = (lat >= lat0) & (lat <= lat1)
    xmask = (lon >= lon0) & (lon <= lon1)
    w = np.cos(np.deg2rad(lat))[:, None] * np.where(np.isfinite(land_frac), land_frac, 0.0)
    reg = np.outer(lmask, xmask)
    w = np.where(reg, w, 0.0)
    return w


def wmean(field2d, w):
    m = np.isfinite(field2d) & (w > 0)
    if not np.any(m):
        return np.nan
    return float(np.sum(field2d[m] * w[m]) / np.sum(w[m]))


def fdr_bh(pvals, alpha=0.05):
    """Benjamini-Hochberg FDR significance mask on finite p-values."""
    flat = pvals.ravel()
    fin = np.isfinite(flat)
    sig = np.zeros_like(flat, dtype=bool)
    if not np.any(fin):
        return sig.reshape(pvals.shape)
    pv = flat[fin]
    order = np.argsort(pv)
    m = len(pv)
    thresh = (np.arange(1, m + 1) / m) * alpha
    passed = pv[order] <= thresh
    if np.any(passed):
        kmax = np.max(np.where(passed)[0])
        sfin = np.zeros(m, dtype=bool)
        sfin[order[:kmax + 1]] = True
        sig[fin] = sfin
    return sig.reshape(pvals.shape)


def load_member(path, y0, y1):
    z = np.load(path, allow_pickle=True)
    years = z["years"]
    months = z["months"]
    sel = (years >= y0) & (years <= y1)
    out = {"lat": z["lat"], "lon": z["lon"], "years": years[sel], "months": months[sel]}
    for k in z.files:
        if k in ("lat", "lon", "years", "months", "units_json"):
            continue
        arr = z[k]
        if arr.ndim == 3 and arr.shape[0] == len(years):
            out[k] = arr[sel].astype(np.float64)
        elif arr.ndim == 1 and arr.shape[0] == len(years):
            out[k] = arr[sel].astype(np.float64)
        elif arr.ndim == 3:
            out[k] = arr[0].astype(np.float64)  # e.g. LANDFRAC time-inv
        else:
            out[k] = arr.astype(np.float64)
    return out


def standardize_model_member(d, model, land_frac):
    """Convert raw model variables into uniform physical units."""
    s = {"lat": d["lat"], "lon": d["lon"], "years": d["years"], "months": d["months"]}
    dpm = 30.4375 if model == "cesm2" else 30.0
    sec_mo = dpm * 86400.0
    sec_yr = (365.0 if model == "cesm2" else 360.0) * 86400.0

    if model == "cesm2":
        s["T"] = d["TREFHT"] - 273.15
        # Detect NCAR S3 archive bug: CESM2-WACCM-SSP245 members 001-005 store monthly-mean
        # TREFHT inside TREFHTMX (avgflag=A instead of X). Mask them to NaN for Tmax/VPD_max.
        if np.nanmax(np.abs(d["TREFHTMX"] - d["TREFHT"])) < 1e-4:
            s["Tmax"] = np.full_like(s["T"], np.nan)
            s["tmax_invalid"] = True
        else:
            s["Tmax"] = d["TREFHTMX"] - 273.15
            s["tmax_invalid"] = False
        s["T_gmean"] = d["TREFHT_gmean"] - 273.15
        if "co2vmr" in d:
            s["co2_ppm"] = d["co2vmr"] * 1e6
        # PRECT in m/s -> mm/month
        s["P"] = d["PRECT"] * 1000.0 * sec_mo
        s["RH"] = d["RHREFHT"]
        s["q"] = d["QREFHT"]
        s["ps"] = d["PS"]
        # QFLX is kg m^-2 s^-1 == mm/s -> mm/month
        s["ET"] = d["QFLX"] * sec_mo
        s["tran"] = d["QVEGT"] * sec_mo
        s["evap_veg"] = d["QVEGE"] * sec_mo
        s["evap_soil"] = d["QSOIL"] * sec_mo
        s["runoff"] = d["QRUNOFF"] * sec_mo
        s["avail_wm2"] = d["LHFLX"] + d["SHFLX"]
        s["rsds"] = d["FSDS"]
        s["rlds"] = d["FLDS"]
        s["sm_surf"] = d["SOILWATER_10CM"]  # kg m^-2 (mm in top 10 cm)
        s["sm_root"] = d["TWS"]             # mm total water storage (root+gw+canopy)
        s["lai"] = d["TLAI"]
        s["gpp"] = d["GPP"] * sec_yr * 1e-3  # gC/m2/s -> kgC/m2/yr
        s["npp"] = d["NPP"] * sec_yr * 1e-3
        s["cVeg"] = d["TOTVEGC"] * 1e-3      # gC/m2 -> kgC/m2
        s["cSoil"] = d["TOTSOMC"] * 1e-3
        s["fire_c"] = d["COL_FIRE_CLOSS"] * sec_yr  # gC/m2/yr
        s["fire_area"] = d["FAREA_BURNED"] * sec_mo # fraction burned per month
        s["btran"] = d["BTRANMN"]
        s["land_frac"] = land_frac
    else:
        s["T"] = d["tas"] - 273.15
        s["Tmax"] = d["tasmax"] - 273.15
        s["T_gmean"] = d["tas_gmean"] - 273.15
        s["P"] = d["pr"] * sec_mo
        s["RH"] = d["hurs"]
        s["q"] = d["huss"]
        s["ps"] = d["ps"]
        s["ET"] = d["evspsbl"] * sec_mo
        s["tran"] = d["tran"] * sec_mo
        s["evap_veg"] = d["evspsblveg"] * sec_mo
        s["evap_soil"] = d["evspsblsoi"] * sec_mo
        s["runoff"] = d["mrro"] * sec_mo
        s["avail_wm2"] = d["hfls"] + d["hfss"]
        s["rsds"] = d["rsds"]
        s["rlds"] = d["rlds"]
        s["sm_surf"] = d["mrsos"]  # kg m^-2 (top 10 cm)
        s["sm_root"] = d["mrso"]   # kg m^-2 (total soil column)
        s["lai"] = d["lai"]
        s["gpp"] = d["gpp"] * sec_yr   # kgC/m2/s -> kgC/m2/yr
        s["npp"] = d["npp"] * sec_yr
        s["cVeg"] = d["cVeg"]          # kgC/m2
        s["treeFrac"] = d["treeFrac"]  # %
        s["grassFrac"] = d["grassFrac"]
        s["shrubFrac"] = d["shrubFrac"]
        s["bareFrac"] = d["baresoilFrac"]
        s["cropFrac"] = d["cropFrac"]
        s["pastureFrac"] = d["pastureFrac"]
        s["land_frac"] = land_frac

    s["P_minus_ET"] = s["P"] - s["ET"]
    s["VPD"] = vpd_from_tqp(s["T"], s["q"], s["ps"])
    s["VPD_rh"] = vpd_from_trh(s["T"], s["RH"])
    s["VPD_max"] = vpd_from_tqp(s["Tmax"], s["q"], s["ps"])  # assumes daily q ~ monthly q
    s["PET"] = fao56_pet_mm_month(s["T"], s["VPD"], s["ps"], s["avail_wm2"], u2=1.5, days=dpm)
    s["PET_u1"] = fao56_pet_mm_month(s["T"], s["VPD"], s["ps"], s["avail_wm2"], u2=1.0, days=dpm)
    s["PET_u25"] = fao56_pet_mm_month(s["T"], s["VPD"], s["ps"], s["avail_wm2"], u2=2.5, days=dpm)
    s["P_minus_PET"] = s["P"] - s["PET"]
    return s


def summarize_pair(vals_sai, vals_ssp):
    """Summary stats across ensemble members (paired if equal length)."""
    a = np.asarray(vals_sai, dtype=np.float64)
    s = np.asarray(vals_ssp, dtype=np.float64)
    d = a - s
    fin = np.isfinite(d)
    d = d[fin]
    n = len(d)
    if n < 2:
        return {"n": n, "mean": float(np.nanmean(d)) if n else np.nan}
    mean = float(np.mean(d))
    sd = float(np.std(d, ddof=1))
    se = sd / np.sqrt(n)
    t_p, p_p = stats.ttest_1samp(d, 0.0)
    t_w, p_w = stats.ttest_ind(a[fin], s[fin], equal_var=False)
    agree_pos = int(np.sum(d > 0))
    agree_neg = int(np.sum(d < 0))
    return {
        "n": int(n),
        "ssp_mean": float(np.mean(s[fin])),
        "sai_mean": float(np.mean(a[fin])),
        "diff_mean": mean,
        "diff_sd": sd,
        "diff_se": se,
        "ci95_lo": float(mean - stats.t.ppf(0.975, n - 1) * se),
        "ci95_hi": float(mean + stats.t.ppf(0.975, n - 1) * se),
        "p_paired": float(p_p),
        "p_welch": float(p_w),
        "agree_pos": agree_pos,
        "agree_neg": agree_neg,
        "min_diff": float(np.min(d)),
        "max_diff": float(np.max(d)),
    }


def analyze_model(model, cache_dir, members, y0=2050, y1=2069, baseline_y=(2020, 2034), save_maps=True, map_out_dir=None):
    print(f"\n================ Analyzing {model.upper()} ({len(members)} members, {y0}-{y1}) ================", flush=True)
    if model == "cesm2":
        z0 = np.load(os.path.join(cache_dir, f"cesm2_arise_{members[0]}.npz"), allow_pickle=True)
        lf = z0["LANDFRAC"].astype(np.float64)
        if lf.ndim == 3:
            lf = lf[0]
    else:
        fx = np.load(os.path.join(cache_dir, "ukesm1_fx.npz"))
        lf = fx["sftlf"].astype(np.float64) / 100.0

    sai_list, ssp_list, base_list = [], [], []
    for m in members:
        pa = os.path.join(cache_dir, f"{model}_arise_{m}.npz")
        ps = os.path.join(cache_dir, f"{model}_ssp245_{m}.npz")
        if not (os.path.exists(pa) and os.path.exists(ps)):
            print(f"  [skip] missing {m}")
            continue
        sai_list.append(standardize_model_member(load_member(pa, y0, y1), model, lf))
        ssp_list.append(standardize_model_member(load_member(ps, y0, y1), model, lf))
        if baseline_y is not None:
            base_list.append(standardize_model_member(load_member(ps, baseline_y[0], baseline_y[1]), model, lf))

    n_mem = len(sai_list)
    lat, lon = sai_list[0]["lat"], sai_list[0]["lon"]
    ny, nx = len(lat), len(lon)

    # Check global T cooling, CO2, and land-use constancy
    checks = {
        "T_gmean": summarize_pair([x["T_gmean"].mean() for x in sai_list], [x["T_gmean"].mean() for x in ssp_list]),
    }
    if base_list:
        checks["T_gmean_ssp_minus_base"] = float(np.mean([x["T_gmean"].mean() for x in ssp_list]) - np.mean([x["T_gmean"].mean() for x in base_list]))
        checks["T_gmean_sai_minus_base"] = float(np.mean([x["T_gmean"].mean() for x in sai_list]) - np.mean([x["T_gmean"].mean() for x in base_list]))
    if "co2_ppm" in sai_list[0]:
        co2_diff = [np.max(np.abs(a["co2_ppm"] - s["co2_ppm"])) for a, s in zip(sai_list, ssp_list)]
        checks["co2_max_abs_diff_ppm"] = float(np.max(co2_diff))
        checks["co2_mean_ppm"] = float(np.mean([x["co2_ppm"].mean() for x in ssp_list]))
    if "cropFrac" in sai_list[0]:
        w_bas = area_weights(lat, lf, REGIONS["Basin"], lon)
        checks["cropFrac_basin_diff"] = summarize_pair(
            [wmean(a["cropFrac"].mean(0), w_bas) for a in sai_list],
            [wmean(s["cropFrac"].mean(0), w_bas) for s in ssp_list],
        )
        checks["pastureFrac_basin_diff"] = summarize_pair(
            [wmean(a["pastureFrac"].mean(0), w_bas) for a in sai_list],
            [wmean(s["pastureFrac"].mean(0), w_bas) for s in ssp_list],
        )

    # Climatological dry-3-month mask from SSP2-4.5 ensemble mean
    p_clim_ssp = np.nanmean([np.array([np.nanmean(s["P"][s["months"] == mo], axis=0) for mo in range(1, 13)]) for s in ssp_list], axis=0)
    dry3_mask = local_driest_3mo_mask(p_clim_ssp)  # (12, ny, nx)

    def member_season_mean(mem, key, season):
        if season == "DRY3":
            # Build 12-month climatology for this member, apply shared SSP dry3_mask
            c12 = np.array([np.nanmean(mem[key][mem["months"] == mo], axis=0) for mo in range(1, 13)])
            return np.sum(np.where(dry3_mask, c12, 0.0), axis=0) / 3.0
        else:
            ms = SEASONS[season]
            sel = np.isin(mem["months"], ms)
            return np.nanmean(mem[key][sel], axis=0)

    # Record valid Tmax member count (CESM2 SSP2-4.5 001-005 duplicate TREFHT in TREFHTMX!)
    if model == "cesm2":
        bad_tmax = [members[i] for i, (a, s) in enumerate(zip(sai_list, ssp_list)) if a.get("tmax_invalid") or s.get("tmax_invalid")]
        checks["tmax_excluded_members"] = bad_tmax
        checks["tmax_valid_n"] = int(n_mem - len(bad_tmax))
    # Verify RH consistency and water-balance/ET-partitioning closure in Basin
    w_bas = area_weights(lat, lf, REGIONS["Basin"], lon)
    vpd_chk = [wmean(np.nanmean(s["VPD"] - s["VPD_rh"], axis=0), w_bas) for s in ssp_list]
    checks["vpd_tqp_minus_trh_kpa"] = float(np.mean(vpd_chk))
    et_part = [wmean(np.nanmean(s["ET"] - (s["tran"] + s["evap_veg"] + s["evap_soil"]), axis=0), w_bas) for s in ssp_list]
    wb_res = [wmean(np.nanmean(s["P"] - s["ET"] - s["runoff"], axis=0), w_bas) for s in ssp_list]
    checks["et_minus_sum_parts_mm_mo"] = float(np.mean(et_part))
    checks["water_balance_P_E_R_mm_mo"] = float(np.mean(wb_res))

    # Build variable list
    var_keys = ["T", "Tmax", "P", "ET", "P_minus_ET", "tran", "evap_veg", "evap_soil",
                "runoff", "VPD", "VPD_rh", "VPD_max", "RH", "q", "PET", "P_minus_PET",
                "sm_surf", "sm_root", "rsds", "rlds", "avail_wm2", "lai", "gpp", "npp", "cVeg"]
    if model == "cesm2":
        var_keys += ["cSoil", "fire_c", "fire_area", "btran"]
    else:
        var_keys += ["treeFrac", "grassFrac", "shrubFrac", "bareFrac"]

    # Annual/integral diagnostics per member: MCWD (3 definitions), DSL (3 thresholds)
    mcwd_defs = {}
    dsl_defs = {}
    for m_idx, (a, s) in enumerate(zip(sai_list, ssp_list)):
        for name, expr_a, expr_s in [
            ("MCWD_100", a["P"] - 100.0, s["P"] - 100.0),
            ("MCWD_ET", a["P_minus_ET"], s["P_minus_ET"]),
            ("MCWD_PET", a["P_minus_PET"], s["P_minus_PET"]),
            ("MCWD_PET_u1", a["P"] - a["PET_u1"], s["P"] - s["PET_u1"]),
            ("MCWD_PET_u25", a["P"] - a["PET_u25"], s["P"] - s["PET_u25"]),
        ]:
            ma, _ = mcwd_from_monthly(expr_a, a["months"])
            ms, _ = mcwd_from_monthly(expr_s, s["months"])
            mcwd_defs.setdefault(name, ([], []))
            mcwd_defs[name][0].append(ma)
            mcwd_defs[name][1].append(ms)
        for thr in (80, 100, 120):
            da, _ = dry_season_length(a["P"], thresh=thr)
            ds, _ = dry_season_length(s["P"], thresh=thr)
            dsl_defs.setdefault(f"DSL_{thr}", ([], []))
            dsl_defs[f"DSL_{thr}"][0].append(da)
            dsl_defs[f"DSL_{thr}"][1].append(ds)

    # Also export MCWD calendar-start sensitivity (January reset vs wettest-month reset)
    mcwd_jan_a, mcwd_jan_s = [], []
    for a, s in zip(sai_list, ssp_list):
        ma_j, _ = mcwd_from_monthly(a["P"] - 100.0, a["months"], wet_start_month=1)
        ms_j, _ = mcwd_from_monthly(s["P"] - 100.0, s["months"], wet_start_month=1)
        mcwd_jan_a.append(ma_j); mcwd_jan_s.append(ms_j)
    mcwd_defs["MCWD_100_janstart"] = (mcwd_jan_a, mcwd_jan_s)

    # Also compute exact regional Shapley VPD decompositions (ANN, JJA, JAS, ASO, SON, DJF, DRY3)
    regional = {}
    for rname, rbox in REGIONS.items():
        w = area_weights(lat, lf, rbox, lon)
        regional[rname] = {"vars": {}, "vpd_decomp": {}, "indices": {}}
        # Variables by key seasons
        for seas in ["ANN", "DRY3", "JJA", "JAS", "ASO", "SON", "DJF"]:
            regional[rname]["vars"][seas] = {}
            for k in var_keys:
                va = [wmean(member_season_mean(a, k, seas), w) for a in sai_list]
                vs = [wmean(member_season_mean(s, k, seas), w) for s in ssp_list]
                regional[rname]["vars"][seas][k] = summarize_pair(va, vs)
            # Grid-cell Shapley VPD decomposition, then area-average (avoids spatial Jensen bias!)
            dV_tqp, dT_tqp, dq_tqp, dp_tqp = [], [], [], []
            dV_trh, dT_trh, drh_trh = [], [], []
            for a, s in zip(sai_list, ssp_list):
                dv_g, dt_g, dq_g, dp_g = shapley_vpd_tqp(
                    member_season_mean(s, "T", seas), member_season_mean(s, "q", seas), member_season_mean(s, "ps", seas),
                    member_season_mean(a, "T", seas), member_season_mean(a, "q", seas), member_season_mean(a, "ps", seas),
                )
                dV_tqp.append(wmean(dv_g, w)); dT_tqp.append(wmean(dt_g, w))
                dq_tqp.append(wmean(dq_g, w)); dp_tqp.append(wmean(dp_g, w))
                dvr_g, dtr_g, drr_g = shapley_vpd_trh(
                    member_season_mean(s, "T", seas), member_season_mean(s, "RH", seas),
                    member_season_mean(a, "T", seas), member_season_mean(a, "RH", seas),
                )
                dV_trh.append(wmean(dvr_g, w)); dT_trh.append(wmean(dtr_g, w)); drh_trh.append(wmean(drr_g, w))
            # Also store actual monthly-mean VPD diff (captures temporal nonlinearity difference)
            dV_actual = [wmean(member_season_mean(a, "VPD", seas) - member_season_mean(s, "VPD", seas), w)
                         for a, s in zip(sai_list, ssp_list)]
            regional[rname]["vpd_decomp"][seas] = {
                "dVPD_actual_monthly": float(np.mean(dV_actual)),
                "dVPD_tqp": float(np.mean(dV_tqp)),
                "dVPD_T": float(np.mean(dT_tqp)),
                "dVPD_q": float(np.mean(dq_tqp)),
                "dVPD_p": float(np.mean(dp_tqp)),
                "dVPD_T_se": float(np.std(dT_tqp, ddof=1) / np.sqrt(n_mem)),
                "dVPD_q_se": float(np.std(dq_tqp, ddof=1) / np.sqrt(n_mem)),
                "dVPD_tqp_agree_neg": int(np.sum(np.array(dV_tqp) < 0)),
                "dVPD_trh": float(np.mean(dV_trh)),
                "dVPD_T_constRH": float(np.mean(dT_trh)),
                "dVPD_RH_constT": float(np.mean(drh_trh)),
                "dVPD_T_constRH_se": float(np.std(dT_trh, ddof=1) / np.sqrt(n_mem)),
                "dVPD_RH_constT_se": float(np.std(drh_trh, ddof=1) / np.sqrt(n_mem)),
            }
            # Aridity index P/PET and bounded moisture-supply ratio ET / (ET + max(P - ET, 0))
            ra = [wmean(member_season_mean(a, "ET", seas), w) / max(1e-9, wmean(member_season_mean(a, "P", seas), w)) for a in sai_list]
            rs = [wmean(member_season_mean(s, "ET", seas), w) / max(1e-9, wmean(member_season_mean(s, "P", seas), w)) for s in ssp_list]
            regional[rname]["vars"][seas]["ET_over_P"] = summarize_pair(ra, rs)
            # Bounded local recycling fraction proxy: ET / (ET + max(P - ET, 0)) in [0, 1]
            def _b_rec(mem):
                e = max(0.0, wmean(member_season_mean(mem, "ET", seas), w))
                c = max(0.0, wmean(member_season_mean(mem, "P_minus_ET", seas), w))
                return e / max(1e-9, e + c)
            regional[rname]["vars"][seas]["ET_supply_frac"] = summarize_pair([_b_rec(a) for a in sai_list], [_b_rec(s) for s in ssp_list])
            aia = [wmean(member_season_mean(a, "P", seas), w) / max(1e-9, wmean(member_season_mean(a, "PET", seas), w)) for a in sai_list]
            ais = [wmean(member_season_mean(s, "P", seas), w) / max(1e-9, wmean(member_season_mean(s, "PET", seas), w)) for s in ssp_list]
            regional[rname]["vars"][seas]["AI_P_over_PET"] = summarize_pair(aia, ais)

        # MCWD & DSL indices
        for name, (la, ls) in {**mcwd_defs, **dsl_defs}.items():
            va = [wmean(x, w) for x in la]
            vs = [wmean(x, w) for x in ls]
            regional[rname]["indices"][name] = summarize_pair(va, vs)

        # Baseline SSP2-4.5 (2020-2034) comparison for reference
        if base_list:
            regional[rname]["baseline_2020_2034"] = {
                "T_ANN": float(np.mean([wmean(member_season_mean(b, "T", "ANN"), w) for b in base_list])),
                "VPD_DRY3": float(np.mean([wmean(member_season_mean(b, "VPD", "DRY3"), w) for b in base_list])),
                "P_ANN": float(np.mean([wmean(member_season_mean(b, "P", "ANN"), w) for b in base_list])) * 12.0,
                "P_DRY3": float(np.mean([wmean(member_season_mean(b, "P", "DRY3"), w) for b in base_list])),
                "sm_surf_DRY3": float(np.mean([wmean(member_season_mean(b, "sm_surf", "DRY3"), w) for b in base_list])),
                "sm_root_DRY3": float(np.mean([wmean(member_season_mean(b, "sm_root", "DRY3"), w) for b in base_list])),
            }

    # Spatial maps & FDR area fractions inside Basin box
    w_bas = area_weights(lat, lf, REGIONS["Basin"], lon)
    basin_mask = w_bas > 0
    total_w = np.sum(w_bas)
    maps = {"lat": lat, "lon": lon, "land_frac": lf, "dry3_mask": dry3_mask}
    fdr_summary = {}

    def map_stats(arr_a, arr_s, name):
        arr_a = np.asarray(arr_a)  # (n_mem, ny, nx)
        arr_s = np.asarray(arr_s)
        diff = arr_a - arr_s
        mean_d = np.nanmean(diff, axis=0)
        mean_s = np.nanmean(arr_s, axis=0)
        mean_a = np.nanmean(arr_a, axis=0)
        tvals, pvals = stats.ttest_1samp(diff, 0.0, axis=0, nan_policy="omit")
        pvals_b = np.where(basin_mask, pvals, np.nan)
        sig = fdr_bh(pvals_b, alpha=0.05)
        area_pos_sig = float(np.sum(w_bas[sig & (mean_d > 0)]) / total_w)
        area_neg_sig = float(np.sum(w_bas[sig & (mean_d < 0)]) / total_w)
        area_pos = float(np.sum(w_bas[basin_mask & (mean_d > 0)]) / total_w)
        maps[f"{name}_ssp"] = mean_s.astype(np.float32)
        maps[f"{name}_sai"] = mean_a.astype(np.float32)
        maps[f"{name}_diff"] = mean_d.astype(np.float32)
        maps[f"{name}_sig"] = sig
        fdr_summary[name] = {
            "frac_pos_raw": area_pos,
            "frac_neg_raw": 1.0 - area_pos,
            "frac_pos_fdr05": area_pos_sig,
            "frac_neg_fdr05": area_neg_sig,
        }

    for key, seas in [("T", "ANN"), ("T", "DRY3"), ("P", "ANN"), ("P", "DRY3"),
                      ("ET", "ANN"), ("ET", "DRY3"), ("P_minus_ET", "ANN"), ("P_minus_ET", "DRY3"),
                      ("VPD", "ANN"), ("VPD", "DRY3"), ("VPD_max", "DRY3"),
                      ("sm_surf", "DRY3"), ("sm_root", "DRY3"), ("PET", "DRY3"),
                      ("npp", "ANN"), ("cVeg", "ANN"), ("lai", "ANN"), ("tran", "DRY3")]:
        aa = [member_season_mean(a, key, seas) for a in sai_list]
        ss = [member_season_mean(s, key, seas) for s in ssp_list]
        map_stats(aa, ss, f"{key}_{seas}")
    if model == "cesm2":
        for key, seas in [("fire_area", "DRY3"), ("fire_area", "ANN"), ("fire_c", "ANN"), ("btran", "DRY3")]:
            map_stats([member_season_mean(a, key, seas) for a in sai_list],
                      [member_season_mean(s, key, seas) for s in ssp_list], f"{key}_{seas}")
    else:
        for key, seas in [("treeFrac", "ANN"), ("grassFrac", "ANN"), ("bareFrac", "ANN")]:
            map_stats([member_season_mean(a, key, seas) for a in sai_list],
                      [member_season_mean(s, key, seas) for s in ssp_list], f"{key}_{seas}")
    for name in ("MCWD_100", "MCWD_ET", "MCWD_PET", "DSL_100"):
        pool = mcwd_defs if name.startswith("MCWD") else dsl_defs
        map_stats(pool[name][0], pool[name][1], name)

    # Grid-cell VPD Shapley maps for DRY3
    dT_m, dq_m = [], []
    for a, s in zip(sai_list, ssp_list):
        _, dt, dq, _ = shapley_vpd_tqp(
            member_season_mean(s, "T", "DRY3"), member_season_mean(s, "q", "DRY3"), member_season_mean(s, "ps", "DRY3"),
            member_season_mean(a, "T", "DRY3"), member_season_mean(a, "q", "DRY3"), member_season_mean(a, "ps", "DRY3"),
        )
        dT_m.append(dt); dq_m.append(dq)
    maps["dVPD_T_DRY3"] = np.nanmean(dT_m, axis=0).astype(np.float32)
    maps["dVPD_q_DRY3"] = np.nanmean(dq_m, axis=0).astype(np.float32)

    # CESM2 drought-fire regression (interannual Basin, SW, SE; excludes corrupted Tmax 001-005)
    fire_reg = None
    if model == "cesm2":
        fire_reg = {}
        for rtag, rbox in [("Basin", REGIONS["Basin"]), ("SW", REGIONS["SW"]), ("SE", REGIONS["SE"])]:
            wr = area_weights(lat, lf, rbox, lon)
            rows = []
            for scen_tag, lst in [("ssp245", ssp_list), ("arise", sai_list)]:
                for x in lst:
                    yrs = np.unique(x["years"])
                    for yr in yrs:
                        ym = (x["years"] == yr)
                        def y_dry3(k):
                            arr = x[k][ym]
                            c = np.sum(np.where(dry3_mask, arr, 0.0), axis=0) / 3.0
                            return wmean(c, wr)
                        rows.append([
                            1.0 if scen_tag == "arise" else 0.0,
                            y_dry3("VPD"), y_dry3("P"), y_dry3("sm_surf"),
                            y_dry3("sm_root"), y_dry3("btran"),
                            y_dry3("fire_area"), y_dry3("fire_c"),
                        ])
            R = np.asarray(rows)
            ssp_r = R[R[:, 0] == 0]
            sai_r = R[R[:, 0] == 1]
            pred_names = ["VPD", "P", "sm_surf"]
            X_ssp = ssp_r[:, [1, 2, 3]]
            mu, sd = X_ssp.mean(0), X_ssp.std(0)
            Xs = (X_ssp - mu) / sd
            Xa = (sai_r[:, [1, 2, 3]] - mu) / sd
            y_s = np.log1p(ssp_r[:, 6] * 1e4)
            y_a = np.log1p(sai_r[:, 6] * 1e4)
            A = np.column_stack([np.ones(len(Xs)), Xs])
            beta, *_ = np.linalg.lstsq(A, y_s, rcond=None)
            yhat_s = A @ beta
            r2_s = float(1.0 - np.sum((y_s - yhat_s) ** 2) / max(1e-12, np.sum((y_s - y_s.mean()) ** 2)))
            yhat_a = np.column_stack([np.ones(len(Xa)), Xa]) @ beta
            dX = (sai_r[:, [1, 2, 3]].mean(0) - ssp_r[:, [1, 2, 3]].mean(0)) / sd
            pos_s = (ssp_r[:, 6] > 1e-8) & (ssp_r[:, 1] > 0.05)
            gam_univ = float(np.polyfit(np.log(ssp_r[pos_s, 1]), np.log(ssp_r[pos_s, 6]), 1)[0]) if np.sum(pos_s) > 20 else np.nan
            if np.sum(pos_s) > 20:
                Z = np.column_stack([np.ones(np.sum(pos_s)), np.log(ssp_r[pos_s, 1]), (ssp_r[pos_s, 3] - ssp_r[pos_s, 3].mean()) / max(1e-9, ssp_r[pos_s, 3].std())])
                bz, *_ = np.linalg.lstsq(Z, np.log(ssp_r[pos_s, 6]), rcond=None)
                gam_ctrl_sm = float(bz[1])
            else:
                gam_ctrl_sm = np.nan
            fire_reg[rtag] = {
                "predictors": pred_names,
                "beta_standardized_log1p_bp100": [float(b) for b in beta],
                "ssp_r2": r2_s,
                "obs_mean_diff_log1p": float(y_a.mean() - y_s.mean()),
                "pred_mean_diff_log1p": float(yhat_a.mean() - yhat_s.mean()),
                "ssp_mean_farea_pct_mo": float(100.0 * ssp_r[:, 6].mean()),
                "sai_mean_farea_pct_mo": float(100.0 * sai_r[:, 6].mean()),
                "obs_rel_change_farea_pct": float(100.0 * (sai_r[:, 6].mean() - ssp_r[:, 6].mean()) / max(1e-12, ssp_r[:, 6].mean())),
                "ssp_mean_fire_c": float(ssp_r[:, 7].mean()),
                "sai_mean_fire_c": float(sai_r[:, 7].mean()),
                "obs_rel_change_fire_c_pct": float(100.0 * (sai_r[:, 7].mean() - ssp_r[:, 7].mean()) / max(1e-12, ssp_r[:, 7].mean())),
                "gamma_v_univ_lnVPD": gam_univ,
                "gamma_v_ctrl_smsurf": gam_ctrl_sm,
                "n_ssp_yr": int(len(ssp_r)),
                "n_sai_yr": int(len(sai_r)),
                "univ_r_ssp": {nm: float(stats.pearsonr(ssp_r[:, 1 + j], y_s)[0]) for j, nm in enumerate(["VPD", "P", "sm_surf", "sm_root", "btran"])},
                "pred_contrib_by_var": {nm: float(beta[1 + j] * dX[j]) for j, nm in enumerate(pred_names)},
            }

    # Note: convert maps to compact npz
    if save_maps:
        mdir = map_out_dir or os.path.join(SCRIPT_DIR, "data")
        os.makedirs(mdir, exist_ok=True)
        np.savez_compressed(os.path.join(mdir, f"{model}_maps_{y0}_{y1}.npz"), **maps)

    return {
        "model": model,
        "window": [y0, y1],
        "n_members": n_mem,
        "checks": checks,
        "regional": regional,
        "fdr_area_basin": fdr_summary,
        "fire_regression": fire_reg,
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--cache-dir", default="./.tmp/amazon/cache")
    p.add_argument("--out-json", default=os.path.join(SCRIPT_DIR, "data", "esm_aridity_summary.json"))
    p.add_argument("--models", nargs="*", default=["cesm2", "ukesm1"])
    p.add_argument("--window", nargs=2, type=int, default=[2050, 2069])
    args = p.parse_args()

    res = {"primary_window": args.window, "models": {}, "window_sensitivity": {}}
    for mod in args.models:
        if mod == "cesm2":
            mems = [f"{i:03d}" for i in range(1, 11)]
        else:
            mems = ["r1i1p1f2", "r2i1p1f2", "r3i1p1f2", "r4i1p1f2", "r8i1p1f2"]
        res["models"][mod] = analyze_model(mod, args.cache_dir, mems, args.window[0], args.window[1], save_maps=True, map_out_dir=os.path.dirname(os.path.abspath(args.out_json)))
        # Window sensitivity (compact)
        ws = {}
        for w0, w1 in [(2035, 2049), (2045, 2069), (2055, 2069), (2060, 2069)]:
            out_w = analyze_model(mod, args.cache_dir, mems, w0, w1, baseline_y=None, save_maps=False)
            ws[f"{w0}-{w1}"] = {
                "T_gmean_diff": out_w["checks"]["T_gmean"]["diff_mean"],
                "Basin_DRY3": {
                    k: out_w["regional"]["Basin"]["vars"]["DRY3"][k]["diff_mean"]
                    for k in ["T", "P", "ET", "P_minus_ET", "VPD", "sm_surf", "sm_root", "npp"]
                    + (["fire_area", "btran"] if mod == "cesm2" else ["treeFrac", "cVeg"])
                },
                "Basin_MCWD_100": out_w["regional"]["Basin"]["indices"]["MCWD_100"]["diff_mean"],
                "Basin_MCWD_PET": out_w["regional"]["Basin"]["indices"]["MCWD_PET"]["diff_mean"],
                "Basin_DSL_100": out_w["regional"]["Basin"]["indices"]["DSL_100"]["diff_mean"],
                "Basin_dVPD_decomp": out_w["regional"]["Basin"]["vpd_decomp"]["DRY3"],
            }
        res["window_sensitivity"][mod] = ws

    os.makedirs(os.path.dirname(args.out_json), exist_ok=True)
    with open(args.out_json, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\n[wrote] {args.out_json}")

    # Concise stdout highlights
    for mod, d in res["models"].items():
        print(f"\n--- {mod.upper()} SUMMARY (SAI - SSP245, {args.window[0]}-{args.window[1]}) ---")
        print(f"  Global T diff: {d['checks']['T_gmean']['diff_mean']:+.3f} K (p={d['checks']['T_gmean']['p_paired']:.2e})")
        for rn in ["Basin", "NW", "NE", "SW", "SE"]:
            b = d["regional"][rn]
            vd = b["vpd_decomp"]["DRY3"]
            print(f"  {rn:5s} DRY3: dT={b['vars']['DRY3']['T']['diff_mean']:+.2f}K, dP={b['vars']['DRY3']['P']['diff_mean']:+.1f}mm/mo, "
                  f"dET={b['vars']['DRY3']['ET']['diff_mean']:+.1f}, dVPD={vd['dVPD_tqp']:+.3f}kPa (T:{vd['dVPD_T']:+.3f}, q:{vd['dVPD_q']:+.3f}), "
                  f"dSMs={b['vars']['DRY3']['sm_surf']['diff_mean']:+.2f}, dSMr={b['vars']['DRY3']['sm_root']['diff_mean']:+.2f}, "
                  f"dMCWD100={b['indices']['MCWD_100']['diff_mean']:+.1f}, dMCWDPET={b['indices']['MCWD_PET']['diff_mean']:+.1f}, "
                  f"dDSL={b['indices']['DSL_100']['diff_mean']:+.2f}mo")


if __name__ == "__main__":
    main()

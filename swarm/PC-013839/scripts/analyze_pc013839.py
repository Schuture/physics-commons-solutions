#!/usr/bin/env python3
"""Comprehensive observational analysis for PC-013839:
Quantifying the aerosol-cloud contribution to the 2003-2022 extended-tropics
(40S-40N) cloud-feedback benchmark of Ma et al. (2026, npj Clim. Atmos. Sci.,
10.1038/s41612-026-01339-2).

Four independent observational routes:
  Route 1: Direct CCF regression of ISCCP-Basic HGM x Zelinka CRK (SW, LW, Net;
           low_unobsc, low_raw, mid, high, total) on 6 meteorological CCFs
           (NCEP-1 & NCEP-2) + Gryspeerdt et al. (2022) MODIS ln(Nd) over
           2003-2017 (4 sampling algorithms + Aqua vs Terra + split-half IV
           and Spearman-Brown 4-day EIV de-attenuation!), projected with
           observed 2003-2020 (and 2003-2017) ln(Nd) trends.
  Route 2: Drift-corrected AVHRR ln(AOT) relative NH-SH differential trend
           diagnostic (explicitly documenting the NOAA AVHRR v04r00 orbital-
           drift/sensor-switch artifact in raw AOT!) + detrended AVHRR-AOT
           sensitivity & Nd-mediation chain (Park et al. 2025 / Zelinka 2026).
  Route 3: Bottom-up Eq. (8) of Yuan et al. (2026) (Twomey + LWP/CF adjustment)
           evaluated with Gryspeerdt MODIS Nd (2003-2020, all 4 algorithms)
           and ISCCP climatological liquid low-cloud properties + empirically
           measured ISCCP d(ln WP)/d(ln Nd) and d(ln CF_low)/d(ln Nd).
  Route 4: Harmonization of published 2026 estimates onto Ma et al. (2026)'s
           exact 40S-40N domain & SST-warming normalization (W m^-2 K^-1):
           Yuan et al. (2026), Ceppi et al. (2026) (aerosol AND GHG rapid adj.),
           Park & Soden (2025, via Yuan Table 1), and RFMIP models.

Tests Ma et al. (2026) Fig. 8 / Fig. S15 benchmark overlap (90% CI & z-score),
2020-2022 La Nina SST-normalization sensitivity, and 1986-2005 vs 2003-2017/2022
period mismatch (including Pinatubo 1991-1993 masking).
"""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_SUB = _os.path.dirname(_HERE)
_DATA = _os.path.join(_SUB, "data")
_OUT = _os.path.join(_SUB, "outputs")
_FIG = _os.path.join(_SUB, "figures")
_os.makedirs(_OUT, exist_ok=True)
_os.makedirs(_FIG, exist_ok=True)
import os, json, warnings
import numpy as np
import h5py

warnings.filterwarnings("ignore", category=RuntimeWarning)

DATA_DIR = _DATA
CRK_PATH = _os.path.join(_DATA, "obs_cloud_kernels4.nc")
OUT_DIR = _OUT
os.makedirs(OUT_DIR, exist_ok=True)

# ----------------- 1. Load datasets -----------------
re = np.load(f"{DATA_DIR}/reanalysis_sst_5deg.npz")
isc = np.load(f"{DATA_DIR}/isccp_hgm_5deg.npz")
aot_d = np.load(f"{DATA_DIR}/avhrr_aot_5deg.npz")
nd_d = np.load(f"{DATA_DIR}/modis_nd_5deg.npz")

lat = re["lat"].astype(np.float64)
lon = re["lon"].astype(np.float64)
LAT2, LON2 = np.meshgrid(lat, lon, indexing="ij")
W2 = np.cos(np.deg2rad(LAT2))
ocean_frac = re["ocean_frac"].astype(np.float64)
OCEAN_MASK = ocean_frac >= 0.8

def ym_map(years, months):
    return {(int(y), int(m)): i for i, (y, m) in enumerate(zip(years, months))}

ym_nd = ym_map(nd_d["years"], nd_d["months"])

def linear_trend_dec(arr, years, months, y0, y1, deseason=True):
    tmask = (years >= y0) & (years <= y1)
    idx = np.where(tmask)[0]
    t_yr = years[idx] + (months[idx] - 0.5) / 12.0
    sub = arr[idx].astype(np.float64)
    mos = months[idx]
    if deseason:
        sa = np.full_like(sub, np.nan)
        for m in range(1, 13):
            sm = mos == m
            if np.any(sm):
                sa[sm] = sub[sm] - np.nanmean(sub[sm], axis=0, keepdims=True)
    else:
        sa = sub
    shp = sa.shape[1:]
    flat = sa.reshape(len(idx), -1)
    slope = np.full(flat.shape[1], np.nan)
    se = np.full(flat.shape[1], np.nan)
    se_n = np.full(flat.shape[1], np.nan)
    for j in range(flat.shape[1]):
        y = flat[:, j]
        ok = np.isfinite(y)
        n = int(ok.sum())
        if n < max(24, int(0.5 * len(idx))):
            continue
        x = t_yr[ok] - t_yr[ok].mean()
        yc = y[ok] - y[ok].mean()
        sxx = (x * x).sum()
        if sxx <= 0:
            continue
        b = (x * yc).sum() / sxx
        r = yc - b * x
        sb = np.sqrt((r @ r) / max(n - 2, 1) / sxx)
        r1 = float(np.clip(np.corrcoef(r[:-1], r[1:])[0, 1], 0.0, 0.95)) if n > 5 else 0.0
        slope[j] = b * 10.0
        se[j] = sb * 10.0
        se_n[j] = sb * 10.0 * np.sqrt((1.0 + r1) / (1.0 - r1))
    return slope.reshape(shp), se.reshape(shp), se_n.reshape(shp)

def reg_trend_ts(arr, years, months, y0, y1, mask, ocean_only=True, return_ts=False):
    m = mask & (OCEAN_MASK if ocean_only else True)
    tmask = (years >= y0) & (years <= y1)
    idx = np.where(tmask)[0]
    sub = arr[idx].astype(np.float64)
    mos = months[idx]
    t_yr = years[idx] + (mos - 0.5) / 12.0
    sa = np.full_like(sub, np.nan)
    for mo in range(1, 13):
        sm = mos == mo
        if np.any(sm):
            sa[sm] = sub[sm] - np.nanmean(sub[sm], axis=0, keepdims=True)
    ts = np.full(len(idx), np.nan)
    for ti in range(len(idx)):
        ok = m & np.isfinite(sa[ti])
        if ok.sum() >= max(3, int(0.3 * m.sum())):
            w = W2[ok]
            ts[ti] = (w * sa[ti][ok]).sum() / w.sum()
    ok = np.isfinite(ts)
    n = int(ok.sum())
    if n < 24:
        d = dict(trend_dec=np.nan, se_ols=np.nan, se_nw12=np.nan, se_neff=np.nan, n_mo=n)
        return (d, t_yr, ts) if return_ts else d
    x = t_yr[ok] - t_yr[ok].mean()
    y = ts[ok] - ts[ok].mean()
    sxx = (x * x).sum()
    b = (x * y).sum() / sxx
    r = y - b * x
    se_ols = np.sqrt((r @ r) / (n - 2) / sxx) * 10.0
    r1 = float(np.clip(np.corrcoef(r[:-1], r[1:])[0, 1], 0.0, 0.95))
    se_neff = se_ols * np.sqrt((1.0 + r1) / (1.0 - r1))
    s = x * r
    omega = s @ s
    L = min(12, n // 4)
    for lag in range(1, L + 1):
        omega += 2.0 * (1.0 - lag / (L + 1.0)) * (s[lag:] @ s[:-lag])
    se_nw = np.sqrt(max(omega, 0.0)) / sxx * 10.0
    d = dict(trend_dec=float(b * 10.0), se_ols=float(se_ols), se_neff=float(se_neff),
             se_nw12=float(se_nw), r1=r1, n_mo=n)
    return (d, t_yr, ts) if return_ts else d

REGIONS = {
    "Trop_40S_40N":  np.abs(LAT2) <= 40,
    "Trop_30S_30N":  np.abs(LAT2) <= 30,
    "Trop_20S_20N":  np.abs(LAT2) <= 20,
    "Ocean_60S_60N": np.abs(LAT2) <= 60,
    "Ocean_55S_55N": np.abs(LAT2) <= 55,
    "NP_10_50N":     (LAT2 >= 10) & (LAT2 <= 50) & ((LON2 >= 130) | (LON2 <= -110)),
    "NA_10_50N":     (LAT2 >= 10) & (LAT2 <= 50) & (LON2 >= -80) & (LON2 <= -10),
    "NH_0_40N":      (LAT2 >= 0)  & (LAT2 <= 40),
    "SH_40S_0":      (LAT2 >= -40) & (LAT2 <= 0),
    "NH_0_60N":      (LAT2 >= 0)  & (LAT2 <= 60),
    "SH_60S_0":      (LAT2 >= -60) & (LAT2 <= 0),
    "SEP_10_30S":    (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -110) & (LON2 <= -70),
}

results = {}

# ----------------- 2. SST warming trends (3 datasets x 5 windows) -----------------
print("=== 1. OBSERVED SST WARMING TRENDS (K / decade, ocean-only) ===", flush=True)
results["sst_trends"] = {}
for win_name, y0, y1 in [("1986_2005", 1986, 2005), ("2003_2017", 2003, 2017),
                          ("2003_2020", 2003, 2020), ("2003_2022", 2003, 2022), ("2003_2024", 2003, 2024)]:
    results["sst_trends"][win_name] = {}
    vals_40 = []
    print(f"Window {win_name}:")
    for sname in ["ersst", "oisst", "cobe2"]:
        r40 = reg_trend_ts(re[f"sst_{sname}"], re["years"], re["months"], y0, y1, REGIONS["Trop_40S_40N"])
        r60 = reg_trend_ts(re[f"sst_{sname}"], re["years"], re["months"], y0, y1, REGIONS["Ocean_60S_60N"])
        r20 = reg_trend_ts(re[f"sst_{sname}"], re["years"], re["months"], y0, y1, REGIONS["Trop_20S_20N"])
        results["sst_trends"][win_name][sname] = {"40S_40N": r40, "60S_60N": r60, "20S_20N": r20}
        vals_40.append(r40["trend_dec"])
        print(f"  {sname:6s}: 40S-40N={r40['trend_dec']:+.4f}±{r40['se_nw12']:.4f}  60S-60N={r60['trend_dec']:+.4f}  20S-20N={r20['trend_dec']:+.4f} K/dec")
    print(f"  MEAN  : 40S-40N={np.mean(vals_40):+.4f}±{np.std(vals_40,ddof=1):.4f} K/dec (20-yr dT={2*np.mean(vals_40):+.4f} K)")

area_tot = W2.sum()
area_40_all = W2[REGIONS["Trop_40S_40N"]].sum() / area_tot
area_40_ocn = (W2 * ocean_frac)[REGIONS["Trop_40S_40N"]].sum() / area_tot
area_60_ocn = (W2 * ocean_frac)[REGIONS["Ocean_60S_60N"]].sum() / area_tot
area_55_ocn = (W2 * ocean_frac)[REGIONS["Ocean_55S_55N"]].sum() / area_tot
ocn_frac_40 = area_40_ocn / area_40_all
print(f"\nArea fractions of globe: 40S-40N all={area_40_all:.3f}, 40S-40N ocn={area_40_ocn:.3f} (ocn_frac={ocn_frac_40:.3f}), "
      f"60S-60N ocn={area_60_ocn:.3f}, 55S-55N ocn={area_55_ocn:.3f}")
results["area_fractions"] = dict(
    glob_40S_40N_all=float(area_40_all), glob_40S_40N_ocn=float(area_40_ocn),
    ocn_frac_in_40S_40N=float(ocn_frac_40), glob_60S_60N_ocn=float(area_60_ocn),
    glob_55S_55N_ocn=float(area_55_ocn),
)

# ----------------- 3. Observed MODIS Nd trends (2003-2020 & 2003-2017, all 4 algs + Terra!) -----------------
print("\n=== 2. OBSERVED MODIS Nd TRENDS (Gryspeerdt et al. 2022, % / dec & cm^-3 / dec) ===", flush=True)
results["nd_trends"] = {}
results["nd_abs_trends"] = {}
for win_name, y0, y1 in [("2003_2020", 2003, 2020), ("2003_2017", 2003, 2017)]:
    results["nd_trends"][win_name] = {}
    results["nd_abs_trends"][win_name] = {}
    print(f"Window {win_name}:")
    for vkey in ["lnNd_G18_37_A", "lnNd_BR17_37_A", "lnNd_Z18_37_A", "lnNd_Q06_37_A", "lnNd_all_37_A", "lnNd_G18_37_T"]:
        results["nd_trends"][win_name][vkey] = {}
        line = f"  {vkey:16s}:"
        for rn in ["Trop_40S_40N", "Ocean_60S_60N", "NH_0_40N", "SH_40S_0", "NP_10_50N", "NA_10_50N"]:
            tr = reg_trend_ts(nd_d[vkey], nd_d["years"], nd_d["months"], y0, y1, REGIONS[rn])
            results["nd_trends"][win_name][vkey][rn] = tr
            line += f" {rn[:6]}={tr['trend_dec']*100:+.2f}%"
        print(line)
    # Absolute cm^-3/dec for direct comparison with Yuan et al. (2026) (-2.95, NP -4.83, NA -8.15 cm^-3/dec!)
    for vkey in ["Nd_G18_37_A", "Nd_BR17_37_A", "Nd_Z18_37_A", "Nd_Q06_37_A", "Nd_G18_37_T"]:
        results["nd_abs_trends"][win_name][vkey] = {}
        for rn in ["Trop_40S_40N", "Ocean_60S_60N", "NP_10_50N", "NA_10_50N", "NH_0_60N", "SH_60S_0"]:
            results["nd_abs_trends"][win_name][vkey][rn] = reg_trend_ts(nd_d[vkey], nd_d["years"], nd_d["months"], y0, y1, REGIONS[rn])
    g = results["nd_abs_trends"][win_name]["Nd_G18_37_A"]
    print(f"  Nd_G18_37_A (cm^-3/dec): 60S-60N={g['Ocean_60S_60N']['trend_dec']:+.2f}±{g['Ocean_60S_60N']['se_nw12']:.2f} "
          f"(Yuan26: -2.95±0.23), NP={g['NP_10_50N']['trend_dec']:+.2f} (-4.83), NA={g['NA_10_50N']['trend_dec']:+.2f} (-8.15), "
          f"40S-40N={g['Trop_40S_40N']['trend_dec']:+.2f}")

# Split-half convergence & reliability for 2003-2020 ln(Nd)
with np.errstate(all="ignore"):
    h1_ln = np.log(np.where(nd_d["Nd_G18_37_A_h1"] > 0, nd_d["Nd_G18_37_A_h1"], np.nan))
    h2_ln = np.log(np.where(nd_d["Nd_G18_37_A_h2"] > 0, nd_d["Nd_G18_37_A_h2"], np.nan))
tr_h1 = reg_trend_ts(h1_ln, nd_d["years"], nd_d["months"], 2003, 2020, REGIONS["Trop_40S_40N"])
tr_h2 = reg_trend_ts(h2_ln, nd_d["years"], nd_d["months"], 2003, 2020, REGIONS["Trop_40S_40N"])
tr_h1_60 = reg_trend_ts(h1_ln, nd_d["years"], nd_d["months"], 2003, 2020, REGIONS["Ocean_60S_60N"])
tr_h2_60 = reg_trend_ts(h2_ln, nd_d["years"], nd_d["months"], 2003, 2020, REGIONS["Ocean_60S_60N"])
print(f"  Split-half 2d convergence (2003-2020): 40S40N h1={tr_h1['trend_dec']*100:+.2f}% vs h2={tr_h2['trend_dec']*100:+.2f}%; "
      f"60S60N h1={tr_h1_60['trend_dec']*100:+.2f}% vs h2={tr_h2_60['trend_dec']*100:+.2f}%")
results["nd_split_half_trend"] = {"40S_40N": {"h1": tr_h1, "h2": tr_h2}, "60S_60N": {"h1": tr_h1_60, "h2": tr_h2_60}}

# ----------------- 4. AVHRR AOT artifact diagnostic & drift-canceled NH-SH differential -----------------
print("\n=== 3. AVHRR ln(AOT) TRENDS & DRIFT-CANCELED NH-SH DIFFERENTIAL (% / decade) ===", flush=True)
results["aot_trends"] = {}
for win_name, y0, y1 in [("1986_2005_nopina", 1986, 2005), ("2003_2017", 2003, 2017), ("2003_2022", 2003, 2022), ("2013_2022", 2013, 2022)]:
    arr = aot_d["lnaot_mean"].copy()
    if "nopina" in win_name:
        pina = ((aot_d["years"] == 1991) & (aot_d["months"] >= 6)) | (aot_d["years"] == 1992) | (aot_d["years"] == 1993)
        arr[pina] = np.nan
    d_nh, t_yr, ts_nh = reg_trend_ts(arr, aot_d["years"], aot_d["months"], y0, y1, REGIONS["NH_0_40N"], return_ts=True)
    d_sh, _, ts_sh    = reg_trend_ts(arr, aot_d["years"], aot_d["months"], y0, y1, REGIONS["SH_40S_0"], return_ts=True)
    diff = ts_nh - ts_sh
    ok = np.isfinite(diff)
    x = t_yr[ok] - t_yr[ok].mean(); y = diff[ok] - diff[ok].mean()
    b_diff = float((x @ y) / (x @ x) * 10.0)
    r = y - (x @ y)/(x @ x)*x
    s = x * r; L = min(12, ok.sum()//4)
    om = s@s + sum(2*(1-l/(L+1))*(s[l:]@s[:-l]) for l in range(1, L+1))
    se_diff = float(np.sqrt(om)/(x@x)*10.0)
    results["aot_trends"][win_name] = {"NH_40": d_nh, "SH_40": d_sh, "NH_minus_SH_40_trend_dec": b_diff, "NH_minus_SH_40_se_nw12": se_diff}
    print(f"  {win_name:18s}: raw NH40={d_nh['trend_dec']*100:+.2f}%, raw SH40={d_sh['trend_dec']*100:+.2f}%  "
          f"--> drift-canceled (NH-SH)={b_diff*100:+.2f}±{se_diff*100:.2f}%/dec")

# Also compute drift-canceled NH-SH differential for MODIS Nd_G18_37_A (2003-2020) for apples-to-apples check!
d_nd_nh, t_nd, ts_nd_nh = reg_trend_ts(nd_d["lnNd_G18_37_A"], nd_d["years"], nd_d["months"], 2003, 2020, REGIONS["NH_0_40N"], return_ts=True)
d_nd_sh, _, ts_nd_sh    = reg_trend_ts(nd_d["lnNd_G18_37_A"], nd_d["years"], nd_d["months"], 2003, 2020, REGIONS["SH_40S_0"], return_ts=True)
ok = np.isfinite(ts_nd_nh - ts_nd_sh)
xd = t_nd[ok] - t_nd[ok].mean(); yd = (ts_nd_nh - ts_nd_sh)[ok] - np.mean((ts_nd_nh - ts_nd_sh)[ok])
print(f"  MODIS lnNd NH40-SH40 (2003-2020): {(xd@yd)/(xd@xd)*1000:+.2f}%/dec  (compare AVHRR NH40-SH40 2003-2022: {results['aot_trends']['2003_2022']['NH_minus_SH_40_trend_dec']*100:+.2f}%/dec!)")
results["nd_nh_minus_sh_2003_2020"] = float((xd @ yd) / (xd @ xd) * 10.0)

# ----------------- 5. ISCCP-HGM x Zelinka CRK (SW, LW, Net; low/mid/high/total) -----------------
with h5py.File(CRK_PATH, "r") as f:
    k_lat = np.array(f["lat"][:], dtype=np.float64)
    SWk_raw = np.array(f["SWkernel"][:], dtype=np.float64)
    LWk_raw = np.array(f["LWkernel"][:], dtype=np.float64)
SWk_a = (1.0 - 0.06/0.5) * SWk_raw[..., 0] + (0.06/0.5) * SWk_raw[..., 1]
wk_lat = np.cos(np.deg2rad(k_lat)).reshape(36, 2)
SWk36 = (SWk_a.reshape(12, 7, 7, 36, 2) * wk_lat).sum(-1) / wk_lat.sum(-1)
LWk36 = (LWk_raw.reshape(12, 7, 7, 36, 2) * wk_lat).sum(-1) / wk_lat.sum(-1)
PG, TG = [[0,1],[2,3],[4,5,6]], [[0,1,2],[3,4],[5,6]]
K_sw = np.zeros((12, 3, 3, 36)); K_lw = np.zeros((12, 3, 3, 36))
for li, pg in enumerate(PG):
    for ti, tg in enumerate(TG):
        K_sw[:, li, ti, :] = SWk36[:, tg][:, :, pg].mean((1, 2))
        K_lw[:, li, ti, :] = LWk36[:, tg][:, :, pg].mean((1, 2))

isc_y, isc_m = isc["years"].astype(np.int32), isc["months"].astype(np.int32)
Ti = len(isc_y)
cf = isc["cf_3x3"].astype(np.float64)

def deseason(arr, mos):
    out = np.full_like(arr, np.nan)
    for m in range(1, 13):
        sm = mos == m
        if np.any(sm):
            out[sm] = arr[sm] - np.nanmean(arr[sm], axis=0, keepdims=True)
    return out

def detrend_cube(arr):
    t = np.arange(arr.shape[0], dtype=np.float64)
    shp = arr.shape; fl = arr.reshape(shp[0], -1)
    out = np.full_like(fl, np.nan)
    for j in range(fl.shape[1]):
        y = fl[:, j]; ok = np.isfinite(y)
        if ok.sum() < 12: continue
        x = t[ok] - t[ok].mean(); yc = y[ok] - y[ok].mean()
        sxx = x @ x
        b = (x @ yc) / sxx if sxx > 0 else 0.0
        out[ok, j] = yc - b * x
    return out.reshape(shp)

def build_isccp_rad(tmask):
    c = cf[tmask]; ms = isc_m[tmask]; mi = ms - 1
    out = {}
    for li, lname in enumerate(["low_raw", "mid", "high"]):
        dc = deseason(c[:, li], ms)
        rsw = np.sum(K_sw[mi, li, :, :, None] * dc, axis=1)
        rlw = np.sum(K_lw[mi, li, :, :, None] * dc, axis=1)
        bad = np.any(~np.isfinite(dc), axis=1)
        rsw[bad] = np.nan; rlw[bad] = np.nan
        out[f"{lname}_sw"] = rsw; out[f"{lname}_lw"] = rlw; out[f"{lname}_net"] = rsw + rlw
    U = np.nansum(c[:, 1:], axis=(1, 2)) / 100.0
    U[np.all(~np.isfinite(c[:, 1:]), axis=(1, 2))] = np.nan
    F = 1.0 - U
    okF = (F >= 0.10) & np.isfinite(F)
    LR = np.where(okF[:, None], c[:, 0] / np.where(okF[:, None], F[:, None], 1.0), np.nan)
    LR = np.where(np.nansum(LR, axis=1)[:, None] <= 105.0, LR, np.nan)
    dLR = deseason(LR, ms)
    F_bar = np.zeros((12, 36, 72))
    for m in range(1, 13):
        sm = ms == m
        if np.any(sm): F_bar[m - 1] = np.nanmean(np.where(okF[sm], F[sm], np.nan), axis=0)
    F_bar = np.clip(F_bar, 0.0, 1.0)
    dCu = dLR * F_bar[mi, None]
    rsw_u = np.sum(K_sw[mi, 0, :, :, None] * dCu, axis=1)
    rlw_u = np.sum(K_lw[mi, 0, :, :, None] * dCu, axis=1)
    bad = np.any(~np.isfinite(dCu), axis=1)
    rsw_u[bad] = np.nan; rlw_u[bad] = np.nan
    out["low_unobsc_sw"] = rsw_u; out["low_unobsc_lw"] = rlw_u; out["low_unobsc_net"] = rsw_u + rlw_u
    out["tot_sw"] = out["low_raw_sw"] + out["mid_sw"] + out["high_sw"]
    out["tot_lw"] = out["low_raw_lw"] + out["mid_lw"] + out["high_lw"]
    out["tot_net"] = out["tot_sw"] + out["tot_lw"]
    return out

def align_to_isc(src_d, key):
    ym = ym_map(src_d["years"], src_d["months"])
    out = np.full((Ti, 36, 72), np.nan, dtype=np.float64)
    for i, (y, m) in enumerate(zip(isc_y, isc_m)):
        if (int(y), int(m)) in ym:
            out[i] = src_d[key][ym[(int(y), int(m))]].astype(np.float64)
    return out

def get_meteo(tmask, reanal="ncep1"):
    keys = ["sst_ersst", f"{reanal}_eis", f"{reanal}_tadv", f"{reanal}_rh700", f"{reanal}_omega700", f"{reanal}_ws"]
    return np.stack([align_to_isc(re, k)[tmask] for k in keys], axis=1)

# Observed ISCCP cloud-radiative trends: 2003-2017 vs 1986-2005 (Pinatubo excluded!)
print("\n=== 4. OBSERVED ISCCP-HGM x ZELINKA CRK TRENDS (40S-40N ocean) ===", flush=True)
results["isccp_cloud_trends"] = {}
for win_name, y0, y1, excl_pina in [("2003_2017", 2003, 2017, False),
                                     ("1986_2005_nopina", 1986, 2005, True),
                                     ("1986_2005_all", 1986, 2005, False)]:
    tm = (isc_y >= y0) & (isc_y <= y1)
    if excl_pina:
        tm &= ~(((isc_y == 1991) & (isc_m >= 6)) | (isc_y == 1992) | (isc_y == 1993))
    rad = build_isccp_rad(tm)
    dT = float(np.mean([reg_trend_ts(re[f"sst_{s}"], re["years"], re["months"], y0, y1, REGIONS["Trop_40S_40N"])["trend_dec"]
                        for s in ["ersst", "oisst", "cobe2"]]))
    results["isccp_cloud_trends"][win_name] = {"dT_40S_40N_K_dec": dT, "bands": {}}
    print(f"\nWindow {win_name} (dT_40S-40N = {dT:+.4f} K/dec):")
    for lev in ["low_unobsc", "low_raw", "mid", "high", "tot"]:
        row = f"  {lev:11s}:"
        results["isccp_cloud_trends"][win_name]["bands"][lev] = {}
        for band in ["sw", "lw", "net"]:
            tr = reg_trend_ts(rad[f"{lev}_{band}"], isc_y[tm], isc_m[tm], y0, y1, REGIONS["Trop_40S_40N"])
            fbk = tr["trend_dec"] / dT if abs(dT) > 1e-4 else np.nan
            results["isccp_cloud_trends"][win_name]["bands"][lev][band] = {**tr, "W_m2_K": float(fbk)}
            row += f"  {band.upper()}={tr['trend_dec']:+.3f}({fbk:+.2f}/K)"
        print(row)

# ----------------- 6. ROUTE 1: ISCCP (SW/LW/Net, low/mid/high/tot) vs 6 Meteo + MODIS ln(Nd) (2003-2017) -----------------
print("\n=== 5. ROUTE 1: ISCCP x MODIS ln(Nd) + 6 METEO (2003-2017 fit, 2003-2020 Nd trend) ===", flush=True)
tm_0317 = (isc_y >= 2003) & (isc_y <= 2017)
rad_0317 = build_isccp_rad(tm_0317)
Xm_n1 = get_meteo(tm_0317, "ncep1")
Xm_n2 = get_meteo(tm_0317, "ncep2")
mos_0317 = isc_m[tm_0317]; yrs_0317 = isc_y[tm_0317]

def regress_project(X_meteo, aer_arr, aer_instr, y_arr, mos, tr_aer_map, mask, detrend=True):
    Xa = deseason(np.concatenate([X_meteo, aer_arr[:, None]], axis=1), mos)
    ya = deseason(y_arr, mos)
    Za = deseason(np.concatenate([X_meteo, aer_instr[:, None]], axis=1), mos) if aer_instr is not None else None
    if detrend:
        Xa = detrend_cube(Xa); ya = detrend_cube(ya)
        if Za is not None: Za = detrend_cube(Za)
    K = Xa.shape[1]
    beta = np.full((K, 36, 72), np.nan)
    se_n = np.full((K, 36, 72), np.nan)
    beta_iv = np.full((K, 36, 72), np.nan)
    rel_aer = np.full((36, 72), np.nan)
    ii, jj = np.where(mask & OCEAN_MASK)
    for i, j in zip(ii, jj):
        y = ya[:, i, j]; X = Xa[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
        if Za is not None: ok &= np.all(np.isfinite(Za[:, :, i, j]), axis=1)
        n = int(ok.sum())
        if n < 60: continue
        yo = y[ok] - y[ok].mean(); Xo = X[ok] - X[ok].mean(0, keepdims=True)
        XtX = Xo.T @ Xo
        if np.linalg.cond(XtX) > 1e10: continue
        b = np.linalg.solve(XtX, Xo.T @ yo)
        r = yo - Xo @ b
        s2 = (r @ r) / max(n - K - 1, 1)
        se = np.sqrt(np.maximum(np.diag(s2 * np.linalg.inv(XtX)), 0.0))
        r1 = float(np.clip(np.corrcoef(r[:-1], r[1:])[0, 1], 0.0, 0.95)) if n > 5 else 0.0
        beta[:, i, j] = b
        se_n[:, i, j] = se * np.sqrt((1.0 + r1) / (1.0 - r1))
        if Za is not None:
            Zo = Za[ok, :, i, j] - Za[ok, :, i, j].mean(0, keepdims=True)
            ZtX = Zo.T @ Xo
            if np.linalg.cond(ZtX) < 1e10:
                beta_iv[:, i, j] = np.linalg.solve(ZtX, Zo.T @ yo)
                Xm_o = Xo[:, :-1]
                if Xm_o.shape[1] > 0:
                    P = Xm_o @ np.linalg.solve(Xm_o.T @ Xm_o, Xm_o.T)
                    ex = Xo[:, -1] - P @ Xo[:, -1]; ez = Zo[:, -1] - P @ Zo[:, -1]
                else:
                    ex, ez = Xo[:, -1], Zo[:, -1]
                if np.var(ex) > 1e-12:
                    rel_aer[i, j] = np.cov(ex, ez)[0, 1] / np.var(ex)
    okc = mask & OCEAN_MASK & np.isfinite(beta[-1]) & np.isfinite(tr_aer_map)
    w = W2[okc]; ws = w.sum()
    b_mean = float((w * beta[-1][okc]).sum() / ws)
    se_ind = float(np.sqrt(((w * se_n[-1][okc])**2).sum()) / ws)
    se_corr = float((w * se_n[-1][okc]).sum() / ws)
    c_mean = float((w * beta[-1][okc] * tr_aer_map[okc]).sum() / ws)
    c_se_ind = float(np.sqrt(((w * se_n[-1][okc] * np.abs(tr_aer_map[okc]))**2).sum()) / ws)
    c_se_corr = float((w * se_n[-1][okc] * np.abs(tr_aer_map[okc])).sum() / ws)
    # Regional-mean meteo decomposition!
    iv_d = {}
    if Za is not None:
        okv = okc & np.isfinite(beta_iv[-1]) & np.isfinite(rel_aer) & (rel_aer > 0.20)
        if okv.sum() > 20:
            wv = W2[okv]; wvs = wv.sum()
            iv_d = dict(n_cells=int(okv.sum()), rel_med=float(np.nanmedian(rel_aer[okv])),
                        beta_iv_mean=float((wv * beta_iv[-1][okv]).sum() / wvs),
                        contrib_iv=float((wv * beta_iv[-1][okv] * tr_aer_map[okv]).sum() / wvs))
    return dict(n_cells=int(okc.sum()), beta_mean=b_mean, se_ind=se_ind, se_corr=se_corr,
                contrib_dec=c_mean, contrib_se_ind=c_se_ind, contrib_se_corr=c_se_corr,
                iv=iv_d), beta

def align_nd_0317(arr):
    out = np.full((len(yrs_0317), 36, 72), np.nan)
    for i, (y, m) in enumerate(zip(yrs_0317, mos_0317)):
        if (int(y), int(m)) in ym_nd:
            out[i] = arr[ym_nd[(int(y), int(m))]].astype(np.float64)
    return out

nd_algs = ["lnNd_G18_37_A", "lnNd_BR17_37_A", "lnNd_Z18_37_A", "lnNd_Q06_37_A", "lnNd_all_37_A", "lnNd_G18_37_T"]
results["route1_isccp_nd"] = {}
beta_maps = {}
for alg in nd_algs:
    tr_map_20, _, _ = linear_trend_dec(nd_d[alg], nd_d["years"], nd_d["months"], 2003, 2020)
    aer_0317 = align_nd_0317(nd_d[alg])
    t_key = alg[:-2] + "_T" if alg.endswith("_A") else None
    instr = align_nd_0317(nd_d[t_key]) if (t_key is not None and t_key in nd_d.files) else None
    results["route1_isccp_nd"][alg] = {}
    print(f"\nAlgorithm: {alg}")
    for rn in ["Trop_40S_40N", "Ocean_60S_60N"]:
        results["route1_isccp_nd"][alg][rn] = {}
        for lev in ["low_unobsc", "low_raw", "mid", "high", "tot"]:
            for band in ["sw", "lw"]:
                if alg != "lnNd_G18_37_A" and (lev not in ("low_unobsc", "low_raw", "tot") or (band != "sw" and lev != "low_unobsc")):
                    continue
                res, bmap = regress_project(Xm_n1, aer_0317, instr, rad_0317[f"{lev}_{band}"], mos_0317, tr_map_20, REGIONS[rn])
                results["route1_isccp_nd"][alg][rn][f"{lev}_{band}"] = res
                if alg == "lnNd_G18_37_A" and rn == "Ocean_60S_60N" and lev == "low_unobsc" and band == "sw":
                    beta_maps["b_nd_lu_sw"] = bmap[-1].astype(np.float32)
                    beta_maps["tr_nd_g18"] = tr_map_20.astype(np.float32)
                if rn == "Trop_40S_40N":
                    ivs = f" IV_T={res['iv']['contrib_iv']:+.3f}(rel={res['iv']['rel_med']:.2f})" if res["iv"] else ""
                    print(f"  40S-40N {lev:10s} {band.upper()}: beta={res['beta_mean']:+6.2f}±{res['se_corr']:.2f}  aer={res['contrib_dec']:+.3f}±{res['contrib_se_corr']:.3f} W/m2/dec{ivs}")

# Split-half h1/h2 EIV + Spearman-Brown 4-day reliability + NCEP-2 + No-meteo confounding check!
nd_h1_ln = np.log(np.where(nd_d["Nd_G18_37_A_h1"] > 0, nd_d["Nd_G18_37_A_h1"], np.nan))
nd_h2_ln = np.log(np.where(nd_d["Nd_G18_37_A_h2"] > 0, nd_d["Nd_G18_37_A_h2"], np.nan))
tr_g18, _, _ = linear_trend_dec(nd_d["lnNd_G18_37_A"], nd_d["years"], nd_d["months"], 2003, 2020)
res_h12, _ = regress_project(Xm_n1, align_nd_0317(nd_h1_ln), align_nd_0317(nd_h2_ln), rad_0317["low_unobsc_sw"], mos_0317, tr_g18, REGIONS["Trop_40S_40N"])
res_n2, _  = regress_project(Xm_n2, align_nd_0317(nd_d["lnNd_G18_37_A"]), None, rad_0317["low_unobsc_sw"], mos_0317, tr_g18, REGIONS["Trop_40S_40N"])
res_nom, _ = regress_project(np.zeros((len(yrs_0317), 0, 36, 72)), align_nd_0317(nd_d["lnNd_G18_37_A"]), None, rad_0317["low_unobsc_sw"], mos_0317, tr_g18, REGIONS["Trop_40S_40N"])
# Check same-period 2003-2017 Nd trend vs 2003-2020 Nd trend
tr_g18_17, _, _ = linear_trend_dec(nd_d["lnNd_G18_37_A"], nd_d["years"], nd_d["months"], 2003, 2017)
res_tr17, _ = regress_project(Xm_n1, align_nd_0317(nd_d["lnNd_G18_37_A"]), None, rad_0317["low_unobsc_sw"], mos_0317, tr_g18_17, REGIONS["Trop_40S_40N"])
# Non-detrended fit sensitivity
res_nodet, _ = regress_project(Xm_n1, align_nd_0317(nd_d["lnNd_G18_37_A"]), None, rad_0317["low_unobsc_sw"], mos_0317, tr_g18, REGIONS["Trop_40S_40N"], detrend=False)

r2d = res_h12["iv"]["rel_med"]
r4d = 2.0 * r2d / (1.0 + r2d)
print(f"\n  Confounding & EIV checks (40S-40N low_unobsc SW):")
print(f"    NO meteo controls    : beta={res_nom['beta_mean']:+.2f}, aer={res_nom['contrib_dec']:+.3f} W/m2/dec")
print(f"    Non-detrended fit    : beta={res_nodet['beta_mean']:+.2f}, aer={res_nodet['contrib_dec']:+.3f} W/m2/dec")
print(f"    NCEP-2 meteo         : beta={res_n2['beta_mean']:+.2f}, aer={res_n2['contrib_dec']:+.3f} W/m2/dec")
print(f"    2003-2017 Nd trend   : beta={res_tr17['beta_mean']:+.2f}, aer={res_tr17['contrib_dec']:+.3f} W/m2/dec")
print(f"    Split-half h1->h2 IV : beta_OLS={res_h12['beta_mean']:+.2f}, IV={res_h12['iv']['beta_iv_mean']:+.2f} (r2d={r2d:.3f} -> r4d={r4d:.3f}, x{1/r4d:.2f}), "
      f"aer_OLS={res_h12['contrib_dec']:+.3f} -> aer_IV={res_h12['iv']['contrib_iv']:+.3f} W/m2/dec")
results["route1_checks"] = {"no_meteo": res_nom, "non_detrended": res_nodet, "ncep2_meteo": res_n2, "trend_0317": res_tr17,
                            "split_half_iv": res_h12, "r2d": float(r2d), "r4d": float(r4d)}

# Also check **full meteorology trend vs aerosol trend** on 2003-2017 ISCCP low_unobsc SW & Net!
print("\n  Full 2003-2017 ISCCP low_unobsc SW decomposition (7-CCF, NCEP-1):")
aer_g18 = align_nd_0317(nd_d["lnNd_G18_37_A"])
_, b7_map = regress_project(Xm_n1, aer_g18, None, rad_0317["low_unobsc_sw"], mos_0317, tr_g18_17, REGIONS["Trop_40S_40N"])
ccf_keys = ["sst_ersst", "ncep1_eis", "ncep1_tadv", "ncep1_rh700", "ncep1_omega700", "ncep1_ws"]
ccf_names = ["SST", "EIS", "Tadv", "RH700", "omega700", "WS", "lnNd"]
decomp = {}
for k_i, cn in enumerate(ccf_names):
    if k_i < 6:
        tm_m, _, _ = linear_trend_dec(re[ccf_keys[k_i]], re["years"], re["months"], 2003, 2017)
    else:
        tm_m = tr_g18_17
    okc = REGIONS["Trop_40S_40N"] & OCEAN_MASK & np.isfinite(b7_map[k_i]) & np.isfinite(tm_m)
    w = W2[okc]
    decomp[cn] = float((w * b7_map[k_i][okc] * tm_m[okc]).sum() / w.sum())
    print(f"    {cn:9s}: {decomp[cn]:+.4f} W/m2/dec")
decomp["meteo_sum"] = sum(decomp[c] for c in ccf_names[:6])
decomp["total_recon"] = decomp["meteo_sum"] + decomp["lnNd"]
decomp["observed_isccp_low_unobsc_sw_0317"] = results["isccp_cloud_trends"]["2003_2017"]["bands"]["low_unobsc"]["sw"]["trend_dec"]
print(f"    METEO SUM = {decomp['meteo_sum']:+.4f}, RECON = {decomp['total_recon']:+.4f}, OBS = {decomp['observed_isccp_low_unobsc_sw_0317']:+.4f} W/m2/dec")
results["isccp_0317_7ccf_decomp"] = decomp

# ----------------- 7. ROUTE 2: Detrended AVHRR-AOT sensitivity & Nd mediation chain -----------------
print("\n=== 6. ROUTE 2: DETRENDED AVHRR ln(AOT) SENSITIVITY & Nd-MEDIATION CHAIN ===", flush=True)
aot_0317 = align_to_isc(aot_d, "lnaot_mean")[tm_0317]
tr_aot_0322, _, _ = linear_trend_dec(aot_d["lnaot_mean"], aot_d["years"], aot_d["months"], 2003, 2022)
# Use NH40-SH40 drift-canceled trend magnitude ONLY as diagnostic check (not cellwise raw AOT trend!)
res_aot_sw, b_aot_map = regress_project(Xm_n1, aot_0317, None, rad_0317["low_unobsc_sw"], mos_0317, np.ones((36,72)), REGIONS["Trop_40S_40N"])
res_aot_lw, _ = regress_project(Xm_n1, aot_0317, None, rad_0317["low_unobsc_lw"], mos_0317, np.ones((36,72)), REGIONS["Trop_40S_40N"])
med_nd_aot, b_nd_aot = regress_project(Xm_n1, aot_0317, None, aer_g18, mos_0317, np.ones((36,72)), REGIONS["Trop_40S_40N"])
print(f"  40S-40N detrended sensitivity (2003-2017): dR_low_SW/dlnAOT={res_aot_sw['beta_mean']:+.3f}±{res_aot_sw['se_corr']:.3f}, "
      f"LW={res_aot_lw['beta_mean']:+.3f}±{res_aot_lw['se_corr']:.3f} W/m2/lnAOT")
print(f"  40S-40N d(lnNd)/d(lnAOT) (6 meteo ctrl)   ={med_nd_aot['beta_mean']:+.3f}±{med_nd_aot['se_corr']:.3f}")
# Compare implied contribution for a drift-canceled -17.6%/dec NH relative decline (concentrated in NH40, i.e. ~-8.8%/dec 40S-40N mean!)
nh_frac_40 = 0.5 # symmetric area
d_aot_dc = results["aot_trends"]["2003_2022"]["NH_minus_SH_40_trend_dec"] * nh_frac_40 # approx mean forcing anomaly if SH flat
c_unmed_dc = res_aot_sw["beta_mean"] * d_aot_dc
c_med_dc = (results["route1_isccp_nd"]["lnNd_G18_37_A"]["Trop_40S_40N"]["low_unobsc_sw"]["beta_mean"] / r4d) * med_nd_aot["beta_mean"] * d_aot_dc
print(f"  Illustrative drift-canceled (assuming SH flat -> {d_aot_dc*100:+.2f}%/dec mean 40S-40N):")
print(f"    unmediated = {c_unmed_dc:+.3f} W/m2/dec; Nd-mediated (EIV-corr) = {c_med_dc:+.3f} W/m2/dec")
results["route2_detrended_aot"] = dict(
    beta_low_unobsc_sw=res_aot_sw, beta_low_unobsc_lw=res_aot_lw,
    dlnNd_dlnAOT=med_nd_aot, d_aot_drift_canceled_40=float(d_aot_dc),
    implied_unmediated_W_m2_dec=float(c_unmed_dc), implied_mediated_eiv_W_m2_dec=float(c_med_dc),
)

# Also check 1986-2005 (Pinatubo excluded) beta_low_unobsc_sw for period stability of dR/dlnAOT!
tm_8605 = (isc_y >= 1986) & (isc_y <= 2005) & (~(((isc_y == 1991) & (isc_m >= 6)) | (isc_y == 1992) | (isc_y == 1993)))
rad_8605 = build_isccp_rad(tm_8605)
aot_8605 = align_to_isc(aot_d, "lnaot_mean")[tm_8605]
res_aot_8605, _ = regress_project(get_meteo(tm_8605, "ncep1"), aot_8605, None, rad_8605["low_unobsc_sw"], isc_m[tm_8605], np.ones((36,72)), REGIONS["Trop_40S_40N"])
print(f"  40S-40N 1986-2005 (no Pinatubo) dR_low_SW/dlnAOT={res_aot_8605['beta_mean']:+.3f}±{res_aot_8605['se_corr']:.3f} W/m2/lnAOT")
results["route2_detrended_aot"]["beta_1986_2005_nopina"] = res_aot_8605

# ----------------- 8. ROUTE 3: Bottom-up Eq. (8) of Yuan et al. (2026) (Twomey + LWP/CF) -----------------
print("\n=== 7. ROUTE 3: BOTTOM-UP TWOMEY + LWP/CF (YUAN 2026 EQ. 8, MODIS Nd 2003-2020) ===", flush=True)
wp_0317 = np.log(np.where(isc["wp_all"][tm_0317] > 1.0, isc["wp_all"][tm_0317], np.nan))
cf_low_0317 = np.nansum(isc["cf_3x3"][tm_0317, 0], axis=1) / 100.0
U_0317 = np.nansum(isc["cf_3x3"][tm_0317, 1:], axis=(1, 2)) / 100.0
wp_low = np.where((U_0317 < 0.25) & (cf_low_0317 > 0.15), wp_0317, np.nan)
cfl_low = np.where((U_0317 < 0.25) & (cf_low_0317 > 0.10), np.log(cf_low_0317), np.nan)
res_lwp, _ = regress_project(Xm_n1, aer_g18, None, wp_low, mos_0317, tr_g18, REGIONS["Trop_40S_40N"])
res_cf, _  = regress_project(Xm_n1, aer_g18, None, cfl_low, mos_0317, tr_g18, REGIONS["Trop_40S_40N"])
print(f"  Empirical ISCCP (U<0.25): dln(WP)/dln(Nd)={res_lwp['beta_mean']:+.3f}±{res_lwp['se_corr']:.3f}, "
      f"dln(CF_low)/dln(Nd)={res_cf['beta_mean']:+.3f}±{res_cf['se_corr']:.3f}")

f_liq_low = np.nanmean(np.nansum(isc["cf_liq_3x3"][tm_0317, 0], axis=1), axis=0) / 100.0
liq_c = isc["cf_3x3"][tm_0317, 0]; liq_t = isc["tau_3x3"][tm_0317, 0]
num_t = np.nansum(np.where(np.isfinite(liq_c) & np.isfinite(liq_t), liq_c * liq_t, 0.0), axis=(0, 1))
den_t = np.nansum(np.where(np.isfinite(liq_c) & np.isfinite(liq_t), liq_c, 0.0), axis=(0, 1))
tau_bar = np.where(den_t > 0, num_t / np.where(den_t > 0, den_t, 1.0), 6.0)
A_c = tau_bar / (tau_bar + 7.7)
S_lat = 340.25 * (1.0 - 0.482 * 0.5 * (3.0 * np.sin(np.deg2rad(LAT2))**2 - 1.0))

results["route3_twomey"] = {"emp_lwp": res_lwp, "emp_cf": res_cf, "scenarios": {}, "by_nd_alg": {}}
for sname, blwp, bcf, Tat in [
    ("Twomey_only_Tat055",       0.00,  0.00, 0.55),
    ("Twomey_only_Tat065",       0.00,  0.00, 0.65),
    ("Twomey_only_Tat075",       0.00,  0.00, 0.75),
    ("Twomey_LWP_neg015",       -0.15,  0.00, 0.65),
    ("Twomey_LWP_neg036_G19",   -0.36,  0.00, 0.65),
    ("Twomey_emp_LWP_CF_raw",    res_lwp["beta_mean"], res_cf["beta_mean"], 0.65),
    ("Twomey_emp_LWP_CF_eiv",    res_lwp["beta_mean"]/r4d, res_cf["beta_mean"]/r4d, 0.65),
    ("Twomey_CF_015_LWP_000",    0.00,  0.15, 0.65),
    ("Twomey_CF_025_LWP_neg015", -0.15, 0.25, 0.65),
]:
    dF_m = -S_lat * Tat * f_liq_low * (A_c*(1.0-A_c)*(1.0/3.0 + (5.0/6.0)*blwp) + (A_c - 0.06)*bcf) * tr_g18
    m40 = REGIONS["Trop_40S_40N"] & OCEAN_MASK & np.isfinite(dF_m)
    m60 = REGIONS["Ocean_60S_60N"] & OCEAN_MASK & np.isfinite(dF_m)
    f40 = float((W2[m40]*dF_m[m40]).sum()/W2[m40].sum())
    f60 = float((W2[m60]*dF_m[m60]).sum()/W2[m60].sum())
    results["route3_twomey"]["scenarios"][sname] = dict(beta_lwp=float(blwp), beta_cf=float(bcf), T_atm=Tat,
                                                        dF_40S_40N_ocn=f40, dF_60S_60N_ocn=f60,
                                                        dF_60S_60N_glob_zero_land=f60*area_60_ocn)
    print(f"  {sname:28s}: 40S-40N ocn={f40:+.3f}  60S-60N ocn={f60:+.3f}  glob(0-land)={f60*area_60_ocn:+.3f} W/m2/dec")

# Pure Twomey across all 4 Gryspeerdt Nd algorithms + Terra!
print("  Pure Twomey (T_atm=0.65) across Nd algorithms:")
for alg in nd_algs:
    tr_a, _, _ = linear_trend_dec(nd_d[alg], nd_d["years"], nd_d["months"], 2003, 2020)
    dF_m = -S_lat * 0.65 * f_liq_low * (A_c*(1.0-A_c)*(1.0/3.0)) * tr_a
    m40 = REGIONS["Trop_40S_40N"] & OCEAN_MASK & np.isfinite(dF_m)
    m60 = REGIONS["Ocean_60S_60N"] & OCEAN_MASK & np.isfinite(dF_m)
    f40 = float((W2[m40]*dF_m[m40]).sum()/W2[m40].sum())
    f60 = float((W2[m60]*dF_m[m60]).sum()/W2[m60].sum())
    results["route3_twomey"]["by_nd_alg"][alg] = dict(dF_40S_40N_ocn=f40, dF_60S_60N_ocn=f60)
    print(f"    {alg:16s}: 40S-40N ocn={f40:+.3f}  60S-60N ocn={f60:+.3f} W/m2/dec")

# ----------------- 9. Ma et al. (2026) Benchmark Test & Reconciliation Table -----------------
print("\n=== 8. MA ET AL. (2026) BENCHMARK VALIDATION TEST (W m^-2 K^-1, 90% CI) ===", flush=True)
dT_0322_list = [results["sst_trends"]["2003_2022"][s]["40S_40N"]["trend_dec"] for s in ["ersst", "oisst", "cobe2"]]
dT_0322_mu = float(np.mean(dT_0322_list)); dT_0322_sd = float(np.std(dT_0322_list, ddof=1))
dT_0320_mu = float(np.mean([results["sst_trends"]["2003_2020"][s]["40S_40N"]["trend_dec"] for s in ["ersst", "oisst", "cobe2"]]))
dT_0317_mu = float(np.mean([results["sst_trends"]["2003_2017"][s]["40S_40N"]["trend_dec"] for s in ["ersst", "oisst", "cobe2"]]))
dT_0324_mu = float(np.mean([results["sst_trends"]["2003_2024"][s]["40S_40N"]["trend_dec"] for s in ["ersst", "oisst", "cobe2"]]))

ma_obs = {"tot": (0.55, 0.11), "low": (0.49, 0.10), "mid": (-0.05, 0.01), "high": (0.11, 0.02)}
ma_hc  = {"tot": (0.69, 0.53), "low": (0.56, 0.47), "mid": (0.23, 0.17), "high": (-0.10, 0.24)}

nd_40 = results["nd_trends"]["2003_2020"]["lnNd_G18_37_A"]["Trop_40S_40N"]["trend_dec"]
nd_60 = results["nd_trends"]["2003_2020"]["lnNd_G18_37_A"]["Ocean_60S_60N"]["trend_dec"]
y_ratio = float(nd_40 / nd_60) if abs(nd_60) > 1e-6 else 1.0

r1_lu_sw = results["route1_isccp_nd"]["lnNd_G18_37_A"]["Trop_40S_40N"]["low_unobsc_sw"]
r1_lu_lw = results["route1_isccp_nd"]["lnNd_G18_37_A"]["Trop_40S_40N"]["low_unobsc_lw"]
r1_mid_sw = results["route1_isccp_nd"]["lnNd_G18_37_A"]["Trop_40S_40N"]["mid_sw"]
r1_hi_sw  = results["route1_isccp_nd"]["lnNd_G18_37_A"]["Trop_40S_40N"]["high_sw"]
r1_iv_sw  = results["route1_checks"]["split_half_iv"]["iv"]["contrib_iv"]

# Harmonized aerosol trend scenarios (W m^-2 / decade, 40S-40N domain!)
# Note: Ceppi 0.03±0.03 is 60S-60N scaled to global area (area_60_ocn~0.60, or 60S-60N land+ocn=0.866!).
# Report BOTH unrescaled global 0.03 and rescaled to 40S-40N ocean!
scenarios_low = [
    ("ParkSoden2025_regr_via_YuanT1",      -0.005, 0.015),
    ("Ceppi2026_glob_0.03±0.03",            0.030, 0.030*1.645),
    ("Ceppi2026_to_40S40N_ocn",             0.030 / area_60_ocn * y_ratio, 0.030*1.645 / area_60_ocn * y_ratio),
    ("Route1_ISCCP_Nd_G18_OLS",             r1_lu_sw["contrib_dec"], r1_lu_sw["contrib_se_corr"]*1.645),
    ("Route1_ISCCP_Nd_G18_EIV_h12",         r1_iv_sw, max(abs(r1_iv_sw)*0.5, r1_lu_sw["contrib_se_corr"]*1.645/r4d)),
    ("Route2_drift_canc_AVHRR_med_EIV",     results["route2_detrended_aot"]["implied_mediated_eiv_W_m2_dec"], 0.05),
    ("Route3_Twomey_only_40S40N_ocn",       results["route3_twomey"]["scenarios"]["Twomey_only_Tat065"]["dF_40S_40N_ocn"], 0.03),
    ("Route3_Twomey_LWP_neg015_40S40N",     results["route3_twomey"]["scenarios"]["Twomey_LWP_neg015"]["dF_40S_40N_ocn"], 0.03),
    ("Route3_Twomey_emp_LWP_CF_eiv",        results["route3_twomey"]["scenarios"]["Twomey_emp_LWP_CF_eiv"]["dF_40S_40N_ocn"], 0.06),
    ("RFMIP_Hodnebrog_glob_0.15",           0.150, 0.08),
    ("Yuan2026_0.33_scaled_40S40N_ocn",     0.330 * y_ratio, 0.030*1.645 * y_ratio + 0.05),
    ("Yuan2026_0.33_scaled_40S40N_all",     0.330 * y_ratio * ocn_frac_40, (0.030*1.645 * y_ratio + 0.05) * ocn_frac_40),
    ("Ceppi2026_GHG_adj_alone_0.05",        0.050, 0.030*1.645),
    ("Ceppi2026_AER+GHG_0.08",              0.080, np.sqrt(0.03**2+0.03**2)*1.645),
]

rng = np.random.default_rng(2026)
NMC = 50000
ma_low_mc = rng.normal(ma_obs["low"][0], ma_obs["low"][1]/1.645, NMC)
# Include SST uncertainty (spread across ERSST/OISST/COBE2 + La Nina window sensitivity noted separately)
dT_mc = np.clip(rng.normal(dT_0322_mu, max(dT_0322_sd, 0.015), NMC), 0.06, None)
mh_mu, mh_ci = ma_hc["low"]; mh_sd = mh_ci / 1.645

results["ma2026_benchmark_test"] = {
    "dT_0322_mu": dT_0322_mu, "dT_0322_sd": dT_0322_sd,
    "dT_0320_mu": dT_0320_mu, "dT_0317_mu": dT_0317_mu, "dT_0324_mu": dT_0324_mu,
    "nd_40_to_60_ratio": y_ratio, "scenarios": {}, "dT_window_sens": {},
}
print(f"dT_40S-40N (K/dec): 2003-2022={dT_0322_mu:.4f}±{dT_0322_sd:.4f}, 2003-2020={dT_0320_mu:.4f}, 2003-2017={dT_0317_mu:.4f}, 2003-2024={dT_0324_mu:.4f}")
print(f"Nd trend ratio 40S40N/60S60N = {y_ratio:.3f} (40S40N={nd_40*100:+.2f}%/dec, 60S60N={nd_60*100:+.2f}%/dec)")
print(f"Ma 2026 obs low={ma_obs['low'][0]:+.2f}±{ma_obs['low'][1]:.2f} vs hist constr={mh_mu:+.2f}±{mh_ci:.2f} (90% CI)\n")
print(f"{'Scenario':34s} | {'W/m2/dec':>8s} | {'W/m2/K':>7s} | {'Corr low (90% CI)':>18s} | {'Ovrlp':>5s} {'z':>6s}")
for sname, mu_d, ci_d in scenarios_low:
    aer_mc = rng.normal(mu_d, ci_d / 1.645, NMC)
    corr_mc = ma_low_mc - aer_mc / dT_mc
    cm = float(corr_mc.mean())
    lo, hi = [float(x) for x in np.percentile(corr_mc, [5, 95])]
    cs = float(corr_mc.std(ddof=1))
    ov = (hi >= mh_mu - mh_ci) and (lo <= mh_mu + mh_ci)
    z = (cm - mh_mu) / np.sqrt(cs**2 + mh_sd**2)
    results["ma2026_benchmark_test"]["scenarios"][sname] = dict(
        aer_W_m2_dec=float(mu_d), aer_ci90_dec=float(ci_d),
        aer_W_m2_K=float(mu_d / dT_0322_mu),
        corr_low_mean=cm, corr_low_p05=lo, corr_low_p95=hi,
        overlaps_ma_hist_90=bool(ov), z_vs_ma_hist=float(z),
    )
    print(f"  {sname:32s} | {mu_d:+8.3f} | {mu_d/dT_0322_mu:+7.3f} | {cm:+5.2f} [{lo:+5.2f},{hi:+5.2f}] | {str(ov):>5s} {z:+6.2f}")

# Sensitivity to SST normalization window (2020-2022 triple-dip La Nina effect!)
print("\n  SST-normalization window sensitivity for key aerosol trends:")
for lbl, f_dec in [("Ceppi_0.03", 0.03), ("Route1_OLS", r1_lu_sw["contrib_dec"]), ("Route1_IV", r1_iv_sw),
                    ("Route3_Twomey", results["route3_twomey"]["scenarios"]["Twomey_only_Tat065"]["dF_40S_40N_ocn"]),
                    ("Yuan_scaled_40ocn", 0.33*y_ratio)]:
    d = {wn: float(f_dec / dt) for wn, dt in [("0322_0.136", dT_0322_mu), ("0324_0.167", dT_0324_mu), ("0320_0.173", dT_0320_mu), ("0317_0.189", dT_0317_mu)]}
    results["ma2026_benchmark_test"]["dT_window_sens"][lbl] = d
    print(f"    {lbl:18s} ({f_dec:+.3f} W/m2/dec): " + "  ".join(f"{k}={v:+.2f}/K" for k, v in d.items()))

# ----------------- 10. Trend confounding spatial correlations -----------------
print("\n=== 9. TREND PATTERN CORRELATIONS (40S-40N ocean, 2003-2020) ===", flush=True)
t_sst, _, _ = linear_trend_dec(re["sst_ersst"], re["years"], re["months"], 2003, 2020)
t_eis, _, _ = linear_trend_dec(re["ncep1_eis"], re["years"], re["months"], 2003, 2020)
t_nd, _, _  = linear_trend_dec(nd_d["lnNd_G18_37_A"], nd_d["years"], nd_d["months"], 2003, 2020)
t_aot, _, _ = linear_trend_dec(aot_d["lnaot_mean"], aot_d["years"], aot_d["months"], 2003, 2020)
fields = {"dSST": t_sst, "dEIS": t_eis, "dlnNd": t_nd, "dlnAOT_raw": t_aot}
results["trend_pattern_corrs"] = {}
fn = list(fields.keys())
for i in range(len(fn)):
    for j in range(i + 1, len(fn)):
        a, b = fields[fn[i]], fields[fn[j]]
        m = REGIONS["Trop_40S_40N"] & OCEAN_MASK & np.isfinite(a) & np.isfinite(b)
        w = W2[m]
        xa = a[m] - (w*a[m]).sum()/w.sum(); xb = b[m] - (w*b[m]).sum()/w.sum()
        r = float((w*xa*xb).sum()/np.sqrt((w*xa**2).sum()*(w*xb**2).sum()))
        results["trend_pattern_corrs"][f"{fn[i]}_vs_{fn[j]}"] = r
        print(f"  r({fn[i]:10s}, {fn[j]:10s}) = {r:+.3f} (N={m.sum()})")

# Check mid, high, and total cloud benchmark survival under Route 1 (ISCCP x MODIS Nd, SW+LW!)
results["ma2026_by_level"] = {}
print("\n  Ma et al. (2026) benchmark test BY CLOUD HEIGHT (Route 1 ISCCP x MODIS Nd, SW+LW):")
for lev_ma, lev_isc in [("low", "low_unobsc"), ("mid", "mid"), ("high", "high"), ("tot", "tot")]:
    d_sw = results["route1_isccp_nd"]["lnNd_G18_37_A"]["Trop_40S_40N"][f"{lev_isc}_sw"]
    d_lw = results["route1_isccp_nd"]["lnNd_G18_37_A"]["Trop_40S_40N"][f"{lev_isc}_lw"]
    aer_net = d_sw["contrib_dec"] + d_lw["contrib_dec"]
    aer_se  = np.sqrt(d_sw["contrib_se_corr"]**2 + d_lw["contrib_se_corr"]**2)
    aer_mc  = rng.normal(aer_net, aer_se, NMC)
    obs_mc  = rng.normal(ma_obs[lev_ma][0], ma_obs[lev_ma][1]/1.645, NMC)
    corr_mc = obs_mc - aer_mc / dT_mc
    cm = float(corr_mc.mean()); lo, hi = [float(x) for x in np.percentile(corr_mc, [5, 95])]
    mh_m, mh_c = ma_hc[lev_ma]
    ov = (hi >= mh_m - mh_c) and (lo <= mh_m + mh_c)
    z = (cm - mh_m) / np.sqrt(corr_mc.std(ddof=1)**2 + (mh_c/1.645)**2)
    results["ma2026_by_level"][lev_ma] = dict(
        aer_sw_dec=float(d_sw["contrib_dec"]), aer_lw_dec=float(d_lw["contrib_dec"]),
        aer_net_dec=float(aer_net), aer_net_se_corr=float(aer_se),
        aer_net_K=float(aer_net/dT_0322_mu),
        ma_obs=list(ma_obs[lev_ma]), ma_hist_constr=list(ma_hc[lev_ma]),
        corr_mean=cm, corr_p05=lo, corr_p95=hi, overlaps_90=bool(ov), z=float(z),
    )
    print(f"    {lev_ma:4s}: aer(SW={d_sw['contrib_dec']:+.3f}, LW={d_lw['contrib_dec']:+.3f}, Net={aer_net:+.3f}±{aer_se:.3f}/dec = {aer_net/dT_0322_mu:+.2f}/K) "
          f"-> corr={cm:+.2f} [{lo:+.2f},{hi:+.2f}] vs hist {mh_m:+.2f}±{mh_c:.2f} (ov={ov}, z={z:+.2f})")

# Save compact maps & annual timeseries for plotting
np.savez_compressed(f"{OUT_DIR}/pc013839_maps.npz", lat=lat, lon=lon, ocean_frac=ocean_frac,
                    t_sst=t_sst.astype(np.float32), t_eis=t_eis.astype(np.float32), **beta_maps)
with open(f"{OUT_DIR}/pc013839_results.json", "w") as f:
    json.dump(results, f, indent=2)
print(f"\nSaved {OUT_DIR}/pc013839_results.json and pc013839_maps.npz", flush=True)

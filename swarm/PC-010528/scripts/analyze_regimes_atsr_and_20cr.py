#!/usr/bin/env python3
"""Extended multi-sensor, dynamical-regime, and independent-reanalysis audit for PC-010528:
  1. Scott et al. (2020) dynamical cloud-regime stratification (Tropical Ascent,
     Trade Cumulus, Subtropical Stratocumulus, 5 Canonical Sc Decks combined,
     Midlatitude NH, Southern Ocean) across all 4 Scott/Myers kernels, ISCCP-HGM,
     ESA Cloud_cci AVHRR-PM v3.0, and ESA Cloud_cci ATSR2-AATSR v3.0.
  2. Third independent satellite sensor family: ESA Cloud_cci ATSR2-AATSR v3.0
     (1995-2012, dual-view conical-scanning radiometer, exact 7x7 Zelinka CRK
     at both CTP > 680 and CTP > 560 hPa), including matched 2002-2012 comparison
     against ISCCP-HGM and AVHRR-PM.
  3. Cross-sensor replication of aerosol/Nd confounding (AVHRR AOT & MODIS Nd)
     and NCEP-1 <-> NCEP-2 2SLS/IV on ESA Cloud_cci AVHRR-PM v3.0.
  4. Third fundamentally independent reanalysis: NOAA-CIRES 20CRv2c (1983-2014,
     surface-pressure-only assimilation with zero upper-air radiosonde/satellite
     assimilation) — direct OLS comparison, epoch stability check, and
     NCEP-1 <- 20CRv2c 2SLS/IV errors-in-variables audit with first-stage
     correlations and moving-block bootstrap SEs.

Writes outputs/pc010528_regimes_and_eiv.json.
"""
import os, json, math, warnings
import numpy as np
import h5py

warnings.filterwarnings("ignore", category=RuntimeWarning)

_HERE = os.path.dirname(os.path.abspath(__file__))
_SUB = os.path.dirname(_HERE)
_DATA = os.path.join(_SUB, "data")
_OUT = os.path.join(_SUB, "outputs")
os.makedirs(_OUT, exist_ok=True)
OUT_PATH = os.path.join(_OUT, "pc010528_regimes_and_eiv.json")

re = np.load(os.path.join(_DATA, "reanalysis_sst_5deg.npz"))
c20 = np.load(os.path.join(_DATA, "reanalysis_20crv2c_5deg.npz"))
isc = np.load(os.path.join(_DATA, "isccp_hgm_5deg.npz"))
cci = np.load(os.path.join(_DATA, "esacci_avhrr_pm_5deg.npz"))
cci_am = np.load(os.path.join(_DATA, "esacci_avhrr_am_5deg.npz"))
atsr = np.load(os.path.join(_DATA, "esacci_atsr_5deg.npz"))
aot_d = np.load(os.path.join(_DATA, "avhrr_aot_5deg.npz"))
nd_d = np.load(os.path.join(_DATA, "modis_nd_5deg.npz"))

lat = re["lat"].astype(np.float64)
lon = re["lon"].astype(np.float64)
LAT2, LON2 = np.meshgrid(lat, lon, indexing="ij")
W2 = np.cos(np.deg2rad(LAT2))
OCN = re["ocean_frac"].astype(np.float64) >= 0.8

# Load full 7x7 Zelinka kernels on 5-deg grid (albcs = 0.06)
with h5py.File(os.path.join(_DATA, "obs_cloud_kernels4.nc"), "r") as f:
    k_lat = np.array(f["lat"][:], dtype=np.float64)
    SWk_raw = np.array(f["SWkernel"][:], dtype=np.float64)
    LWk_raw = np.array(f["LWkernel"][:], dtype=np.float64)

SWk_a = (1.0 - 0.06 / 0.5) * SWk_raw[..., 0] + (0.06 / 0.5) * SWk_raw[..., 1]
wk = np.cos(np.deg2rad(k_lat)).reshape(36, 2)
SWk36 = (SWk_a.reshape(12, 7, 7, 36, 2) * wk).sum(-1) / wk.sum(-1)
LWk36 = (LWk_raw.reshape(12, 7, 7, 36, 2) * wk).sum(-1) / wk.sum(-1)
PG, TG = [[0, 1], [2, 3], [4, 5, 6]], [[0, 1, 2], [3, 4], [5, 6]]
K_sw3 = np.zeros((12, 3, 3, 36))
K_lw3 = np.zeros((12, 3, 3, 36))
for li, pg in enumerate(PG):
    for ti, tg in enumerate(TG):
        K_sw3[:, li, ti, :] = SWk36[:, tg][:, :, pg].mean((1, 2))
        K_lw3[:, li, ti, :] = LWk36[:, tg][:, :, pg].mean((1, 2))


def deseason(a, mos):
    out = np.full_like(a, np.nan, dtype=np.float64)
    for m in range(1, 13):
        sm = mos == m
        if np.any(sm):
            out[sm] = a[sm] - np.nanmean(a[sm], axis=0, keepdims=True)
    return out


def detrend(a):
    t = np.arange(a.shape[0], dtype=np.float64)[:, None]
    shp = a.shape
    fl = a.reshape(shp[0], -1)
    ok = np.isfinite(fl)
    cnt = ok.sum(axis=0)
    good = cnt >= 12
    out = np.full_like(fl, np.nan)
    if not np.any(good):
        return out.reshape(shp)
    yg, okg, cg = fl[:, good], ok[:, good], cnt[good].astype(np.float64)
    tm = np.where(okg, t, 0.0).sum(axis=0) / cg
    ym = np.where(okg, yg, 0.0).sum(axis=0) / cg
    xc = np.where(okg, t - tm, 0.0)
    yc = np.where(okg, yg - ym, 0.0)
    denom = (xc * xc).sum(axis=0)
    slope = np.where(denom > 0, (xc * yc).sum(axis=0) / np.where(denom > 0, denom, 1.0), 0.0)
    out[:, good] = np.where(okg, yc - slope * xc, np.nan)
    return out.reshape(shp)


def prep_window(X_raw, y_raw, mos_all, tmask):
    return detrend(deseason(X_raw[tmask], mos_all[tmask])), detrend(deseason(y_raw[tmask], mos_all[tmask]))


def fit_grid_map(Xa, ya, reg_mask, min_n=36):
    bmap = np.full((36, 72), np.nan)
    ii, jj = np.where(reg_mask & OCN)
    for i, j in zip(ii, jj):
        y = ya[:, i, j]; X = Xa[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
        if ok.sum() < min_n:
            continue
        yo = y[ok] - y[ok].mean(); Xo = X[ok] - X[ok].mean(0, keepdims=True)
        if np.linalg.cond(Xo.T @ Xo) > 1e10:
            continue
        bmap[i, j] = np.linalg.solve(Xo.T @ Xo, Xo.T @ yo)[1]
    return bmap


def area_mean(fld, mask):
    m = mask & OCN & np.isfinite(fld)
    if m.sum() == 0:
        return np.nan, 0
    w = W2[m]
    return float((w * fld[m]).sum() / w.sum()), int(m.sum())


def boot_block_indices(Tm, bl, B, rng):
    n_blocks = int(math.ceil(Tm / bl))
    max_start = max(1, Tm - bl + 1)
    out = np.empty((B, Tm), dtype=np.int32)
    for b in range(B):
        starts = rng.integers(0, max_start, size=n_blocks)
        out[b] = np.concatenate([np.arange(s, s + bl) for s in starts])[:Tm]
    return out


def panel_suff_stats(Xa, ya, mask, min_n=24):
    ii, jj = np.where(mask & OCN)
    Tm, K = Xa.shape[0], Xa.shape[1]
    XtX_t = np.zeros((Tm, K, K))
    Xty_t = np.zeros((Tm, K))
    for i, j in zip(ii, jj):
        y = ya[:, i, j]; X = Xa[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
        if ok.sum() < min_n:
            continue
        w = W2[i, j]
        ts = np.where(ok)[0]
        Xo = X[ok]; yo = y[ok]
        XtX_t[ts] += w * (Xo[:, :, None] * Xo[:, None, :])
        Xty_t[ts] += w * (Xo * yo[:, None])
    return XtX_t, Xty_t


def panel_epoch_diff(X_raw, y_raw, mos_all, m1, m2, reg_mask, bl=12, B=2000, seed=11000):
    X1, y1 = prep_window(X_raw, y_raw, mos_all, m1)
    X2, y2 = prep_window(X_raw, y_raw, mos_all, m2)
    A1, b1 = panel_suff_stats(X1, y1, reg_mask)
    A2, b2 = panel_suff_stats(X2, y2, reg_mask)
    pt1 = float(np.linalg.solve(A1.sum(0), b1.sum(0))[1])
    pt2 = float(np.linalg.solve(A2.sum(0), b2.sum(0))[1])
    delta = pt2 - pt1
    rng = np.random.default_rng(seed)
    idx1 = boot_block_indices(A1.shape[0], bl, B, rng)
    idx2 = boot_block_indices(A2.shape[0], bl, B, rng)
    d1 = np.empty(B); d2 = np.empty(B)
    for s0 in range(0, B, 500):
        s1 = min(s0 + 500, B)
        d1[s0:s1] = np.linalg.solve(A1[idx1[s0:s1]].sum(1), b1[idx1[s0:s1]].sum(1)[..., None])[:, 1, 0]
        d2[s0:s1] = np.linalg.solve(A2[idx2[s0:s1]].sum(1), b2[idx2[s0:s1]].sum(1)[..., None])[:, 1, 0]
    se = float((d2 - d1).std(ddof=1))
    z = float(delta / se) if se > 0 else np.nan
    return {
        "e1": pt1, "e2": pt2, "delta": delta, "se_diff": se,
        "z12": z, "p_norm": float(math.erfc(abs(z) / math.sqrt(2.0))),
    }


def build_cci_R(npz, sel_mask, p_idx):
    mos = npz["months"].astype(np.int32)[sel_mask]
    q = npz["cf_low3_7_u16"][sel_mask]
    sc = float(npz["cf_low3_7_scale"])
    cf_l3 = np.where(q == 65535, np.nan, q.astype(np.float64) * sc)
    ukey = "cf_above680" if len(p_idx) == 2 else "cf_above560"
    U = npz[ukey][sel_mask].astype(np.float64) / 100.0
    mi = mos - 1
    F = 1.0 - U
    okF = (F >= 0.10) & np.isfinite(F)
    L = cf_l3[:, :, p_idx, :, :]
    L_R = np.where(okF[:, None, None], L / np.where(okF[:, None, None], F[:, None, None], 1.0), np.nan)
    LR_sum = np.nansum(L_R, axis=(1, 2))
    L_R = np.where((LR_sum <= 105.0)[:, None, None], L_R, np.nan)
    dLR = deseason(L_R, mos)
    F_bar = np.zeros((12, 36, 72))
    LR_bar = np.zeros((12, 7, len(p_idx), 36, 72))
    for m in range(1, 13):
        sm = mos == m
        if np.any(sm):
            F_bar[m - 1] = np.nanmean(np.where(okF[sm], F[sm], np.nan), axis=0)
            LR_bar[m - 1] = np.nanmean(L_R[sm], axis=0)
    F_bar = np.clip(F_bar, 0.0, 1.0)
    dC = dLR * F_bar[mi, None, None]
    C_bar = LR_bar * F_bar[:, None, None]
    Ksw_sub = SWk36[:, :, p_idx, :]
    Klw_sub = LWk36[:, :, p_idx, :]
    Rsw = np.sum(Ksw_sub[mi, :, :, :, None] * dC, axis=(1, 2))
    Rlw = np.sum(Klw_sub[mi, :, :, :, None] * dC, axis=(1, 2))
    bad = np.any(~np.isfinite(dC), axis=(1, 2))
    Rsw[bad] = np.nan; Rlw[bad] = np.nan
    Ksw0 = np.sum(Ksw_sub[:, :, :, :, None] * C_bar, axis=(1, 2)) / np.maximum(np.sum(C_bar, axis=(1, 2)), 1e-6)
    Ramt = Ksw0[mi] * np.sum(dC, axis=(1, 2))
    Ramt[bad] = np.nan
    return Rsw, Rlw, Rsw + Rlw, Ramt, Rsw - Ramt


# Build ISCCP-HGM R_net
isc_y, isc_m = isc["years"].astype(np.int32), isc["months"].astype(np.int32)
cf_isc = isc["cf_3x3"].astype(np.float64)
U_i = np.nansum(cf_isc[:, 1:], axis=(1, 2)) / 100.0
U_i[np.all(~np.isfinite(cf_isc[:, 1:]), axis=(1, 2))] = np.nan
F_i = 1.0 - U_i
okF_i = (F_i >= 0.10) & np.isfinite(F_i)
LR_i = np.where(okF_i[:, None], cf_isc[:, 0] / np.where(okF_i[:, None], F_i[:, None], 1.0), np.nan)
LR_i = np.where(np.nansum(LR_i, axis=1)[:, None] <= 105.0, LR_i, np.nan)
Fbar_i = np.array([np.nanmean(np.where(okF_i[isc_m == m], F_i[isc_m == m], np.nan), axis=0) for m in range(1, 13)])
dC_i = deseason(LR_i, isc_m) * np.clip(Fbar_i[isc_m - 1, None], 0.0, 1.0)
Rnet_isc = np.sum((K_sw3[isc_m - 1, 0, :, :, None] + K_lw3[isc_m - 1, 0, :, :, None]) * dC_i, axis=1)
Rnet_isc[np.any(~np.isfinite(dC_i), axis=1)] = np.nan

# Build ESA Cloud_cci AVHRR-PM (1983-07..2016-12) and ATSR2-AATSR (1995-07..2012-03 valid)
sel_cci = (cci["years"] > 1983) | ((cci["years"] == 1983) & (cci["months"] >= 7))
cci_y, cci_m = cci["years"].astype(np.int32)[sel_cci], cci["months"].astype(np.int32)[sel_cci]
_, _, Rnet_cci680, _, _ = build_cci_R(cci, sel_cci, [0, 1])
_, _, Rnet_cci560, _, _ = build_cci_R(cci, sel_cci, [0, 1, 2])

# Check valid ATSR months (ATSR-2 starts mid-1995, AATSR ends Apr 2012)
atsr_clt_m = np.nanmean(atsr["clt"].astype(np.float64), axis=(1, 2))
sel_atsr = np.isfinite(atsr_clt_m) & (atsr_clt_m > 1.0)
atsr_y, atsr_m = atsr["years"].astype(np.int32)[sel_atsr], atsr["months"].astype(np.int32)[sel_atsr]
Rsw_at680, Rlw_at680, Rnet_at680, Ramt_at680, Rtau_at680 = build_cci_R(atsr, sel_atsr, [0, 1])
_, _, Rnet_at560, _, _ = build_cci_R(atsr, sel_atsr, [0, 1, 2])
print(f"ATSR2-AATSR valid months: {len(atsr_y)} ({atsr_y[0]}-{atsr_m[0]:02d} to {atsr_y[-1]}-{atsr_m[-1]:02d})", flush=True)

# Check valid AVHRR-AM months (NOAA-12 starts late 1991, runs through 2016)
am_clt_m = np.nanmean(cci_am["clt"].astype(np.float64), axis=(1, 2))
sel_am = np.isfinite(am_clt_m) & (am_clt_m > 1.0)
am_y, am_m = cci_am["years"].astype(np.int32)[sel_am], cci_am["months"].astype(np.int32)[sel_am]
_, _, Rnet_am680, _, _ = build_cci_R(cci_am, sel_am, [0, 1])
_, _, Rnet_am560, _, _ = build_cci_R(cci_am, sel_am, [0, 1, 2])
print(f"AVHRR-AM valid months: {len(am_y)} ({am_y[0]}-{am_m[0]:02d} to {am_y[-1]}-{am_m[-1]:02d})", flush=True)

ym_re = {(int(y), int(m)): i for i, (y, m) in enumerate(zip(re["years"], re["months"]))}
ym_c20 = {(int(y), int(m)): i for i, (y, m) in enumerate(zip(c20["years"], c20["months"]))}
ym_aot = {(int(y), int(m)): i for i, (y, m) in enumerate(zip(aot_d["years"], aot_d["months"]))}
ym_nd = {(int(y), int(m)): i for i, (y, m) in enumerate(zip(nd_d["years"], nd_d["months"]))}


def get_X6(yrs, mos, rtag="ncep1", sst_key="sst_ersst"):
    idx = np.array([ym_re[(int(y), int(m))] for y, m in zip(yrs, mos)])
    return np.stack([re[k][idx].astype(np.float64) for k in
                     [sst_key, f"{rtag}_eis", f"{rtag}_tadv", f"{rtag}_rh700", f"{rtag}_omega700", f"{rtag}_ws"]], axis=1)


def get_X6_c20(yrs, mos, sst_key="sst_ersst"):
    idx_r = np.array([ym_re[(int(y), int(m))] for y, m in zip(yrs, mos)])
    idx_20 = np.array([ym_c20[(int(y), int(m))] for y, m in zip(yrs, mos)])
    return np.stack([
        re[sst_key][idx_r].astype(np.float64),
        c20["c20_eis"][idx_20].astype(np.float64),
        c20["c20_tadv"][idx_20].astype(np.float64),
        c20["c20_rh700"][idx_20].astype(np.float64),
        c20["c20_omega700"][idx_20].astype(np.float64),
        c20["c20_ws"][idx_20].astype(np.float64),
    ], axis=1)


X6_isc_n1 = get_X6(isc_y, isc_m, "ncep1")
X6_cci_n1 = get_X6(cci_y, cci_m, "ncep1")
X6_cci_n2 = get_X6(cci_y, cci_m, "ncep2")
X6_cci_n2_cobe2 = get_X6(cci_y, cci_m, "ncep2", "sst_cobe2")
X6_at_n1 = get_X6(atsr_y, atsr_m, "ncep1")
X6_at_n2 = get_X6(atsr_y, atsr_m, "ncep2")
X6_am_n1 = get_X6(am_y, am_m, "ncep1")
X6_am_n2 = get_X6(am_y, am_m, "ncep2")

# ----------------- 1. Scott et al. (2020) Dynamical Cloud-Regime Stratification -----------------
print("\n=== 1. SCOTT ET AL. (2020) DYNAMICAL CLOUD REGIMES ===", flush=True)
# Define climatological dynamical regimes over 1983-2017 NCEP-1 (omega700, EIS)
tm_clim = (re["years"] >= 1983) & (re["years"] <= 2017)
clim_omg = np.nanmean(re["ncep1_omega700"][tm_clim].astype(np.float64), axis=0)
clim_eis = np.nanmean(re["ncep1_eis"][tm_clim].astype(np.float64), axis=0)

REG_BOXES = {
    "SEP_core": (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -100) & (LON2 <= -70),
    "SEP_wide": (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -110) & (LON2 <= -70),
    "NEP":      (LAT2 >= 15)  & (LAT2 <= 35)  & (LON2 >= -145) & (LON2 <= -120),
    "SEA":      (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -10)  & (LON2 <= 15),
    "Trop30":   np.abs(LAT2) <= 30,
    "Ext40":    np.abs(LAT2) <= 40,
    "Glob60":   np.abs(LAT2) <= 60,
}

# Five canonical subtropical stratocumulus decks (Klein & Hartmann 1993 / Scott et al. 2020)
SC_5DECKS = (
    ((LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -110) & (LON2 <= -70)) |  # SEP
    ((LAT2 >= 15)  & (LAT2 <= 35)  & (LON2 >= -145) & (LON2 <= -120)) | # NEP
    ((LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -10)  & (LON2 <= 15)) |   # SEA
    ((LAT2 >= 15)  & (LAT2 <= 35)  & (LON2 >= -35)  & (LON2 <= -10)) |  # NEA
    ((LAT2 >= -35) & (LAT2 <= -15) & (LON2 >= 85)   & (LON2 <= 115))    # SEIO
)

DYN_REGIMES = {
    "Tropical_Ascent":       (np.abs(LAT2) <= 30) & (clim_omg < 0.0),
    "Trade_Cumulus":         (np.abs(LAT2) <= 30) & (clim_omg >= 0.0) & (clim_eis < 3.0),
    "Subtropical_Sc_Dyn":    (np.abs(LAT2) <= 35) & (clim_omg >= 0.0) & (clim_eis >= 3.0),
    "Subtropical_Sc_5Decks": SC_5DECKS,
    "Midlatitude_NH":        (LAT2 > 30) & (LAT2 <= 60),
    "Southern_Ocean":        (LAT2 >= -60) & (LAT2 < -30),
}

# Load 4 Myers kernels on common mask
myers = {}
common_myers = np.ones((36, 72), dtype=bool)
for p in ["CERES-FBCT", "MODIS", "ISCCP-H", "PATMOS-x"]:
    with h5py.File(os.path.join(_DATA, f"Scott_Myers_meteorological_kernels_{p}_ERA5.nc"), "r") as f:
        a = np.array(f["dRdxi"][1], dtype=np.float64)
        a = np.where(np.abs(a) > 1e6, np.nan, a)
        myers[p] = a
        common_myers &= np.isfinite(a)

out = {"dynamical_regimes": {}, "atsr2_aatsr": {}, "esacci_aerosol_and_iv": {}, "reanalysis_20crv2c": {}}

t_isc_e1 = (isc_y < 2002) | ((isc_y == 2002) & (isc_m <= 6))
t_isc_e2 = ~t_isc_e1
t_cci_e1 = (cci_y < 2002) | ((cci_y == 2002) & (cci_m <= 6))
t_cci_e2 = ~t_cci_e1

# Grid maps for cell-mean regime comparison
Xa_i1, yi1 = prep_window(X6_isc_n1, Rnet_isc, isc_m, t_isc_e1)
Xa_i2, yi2 = prep_window(X6_isc_n1, Rnet_isc, isc_m, t_isc_e2)
bm_i1 = fit_grid_map(Xa_i1, yi1, REG_BOXES["Glob60"])
bm_i2 = fit_grid_map(Xa_i2, yi2, REG_BOXES["Glob60"])

Xa_c1, yc1 = prep_window(X6_cci_n1, Rnet_cci680, cci_m, t_cci_e1)
Xa_c2, yc2 = prep_window(X6_cci_n1, Rnet_cci680, cci_m, t_cci_e2)
bm_c1 = fit_grid_map(Xa_c1, yc1, REG_BOXES["Glob60"])
bm_c2 = fit_grid_map(Xa_c2, yc2, REG_BOXES["Glob60"])

Xa_at, yat = prep_window(X6_at_n1, Rnet_at680, atsr_m, np.ones(len(atsr_y), bool))
bm_at = fit_grid_map(Xa_at, yat, REG_BOXES["Glob60"], min_n=36)

for rname, rmask in DYN_REGIMES.items():
    cm = rmask & common_myers
    mvals = {p: area_mean(myers[p], cm)[0] for p in myers}
    arr_m = np.array(list(mvals.values()))
    isc_p = panel_epoch_diff(X6_isc_n1, Rnet_isc, isc_m, t_isc_e1, t_isc_e2, rmask, bl=12, B=2000, seed=11100)
    cci_p = panel_epoch_diff(X6_cci_n1, Rnet_cci680, cci_m, t_cci_e1, t_cci_e2, rmask, bl=12, B=2000, seed=11200)
    out["dynamical_regimes"][rname] = {
        "n_cells_common": int(cm.sum()),
        "myers": {**mvals, "mean": float(arr_m.mean()), "sd": float(arr_m.std(ddof=1)),
                  "modis_minus_ceres": float(mvals["MODIS"] - mvals["CERES-FBCT"]),
                  "ceres_minus_isccp": float(mvals["CERES-FBCT"] - mvals["ISCCP-H"])},
        "isccp_cell": {"e1_83_02": area_mean(bm_i1, rmask)[0], "e2_02_17": area_mean(bm_i2, rmask)[0]},
        "isccp_panel_diff": isc_p,
        "esacci680_cell": {"e1_83_02": area_mean(bm_c1, rmask)[0], "e2_02_16": area_mean(bm_c2, rmask)[0]},
        "esacci680_panel_diff": cci_p,
        "atsr680_cell_95_12": area_mean(bm_at, rmask)[0],
    }
    print(f"  {rname:22s} (N={int(cm.sum()):3d}): Myers={arr_m.mean():+.3f}±{arr_m.std(ddof=1):.3f} "
          f"(M-C={mvals['MODIS']-mvals['CERES-FBCT']:+.2f}, C-I={mvals['CERES-FBCT']-mvals['ISCCP-H']:+.2f}) | "
          f"ISCCP {isc_p['e1']:+.2f}->{isc_p['e2']:+.2f} (z={isc_p['z12']:+.2f}) | "
          f"CCI {cci_p['e1']:+.2f}->{cci_p['e2']:+.2f} (z={cci_p['z12']:+.2f}) | ATSR={area_mean(bm_at, rmask)[0]:+.2f}", flush=True)

# ----------------- 2. ESA Cloud_cci ATSR2-AATSR v3.0 (1995-2012) -----------------
print("\n=== 2. ESA CLOUD_CCI ATSR2-AATSR v3.0 (1995-2012, THIRD SENSOR FAMILY) ===", flush=True)
# Orientation QC
m55 = np.abs(LAT2) <= 55.0
q_at = atsr["cf_low3_7_u16"][sel_atsr]
at_low = np.nanmean(np.nansum(np.where(q_at == 65535, np.nan, q_at.astype(float) * float(atsr["cf_low3_7_scale"]))[:, :, :2], axis=(1, 2)), axis=0)
ofrac = re["ocean_frac"].astype(np.float64)
ok0 = m55 & np.isfinite(at_low) & np.isfinite(ofrac)
okf = m55 & np.isfinite(at_low[::-1]) & np.isfinite(ofrac)
out["atsr2_aatsr"]["orientation_qc"] = {
    "r_shift0": float(np.corrcoef(at_low[ok0], ofrac[ok0])[0, 1]),
    "r_lat_flipped": float(np.corrcoef(at_low[::-1][okf], ofrac[okf])[0, 1]),
    "valid_months": int(len(atsr_y)),
    "start_ym": f"{atsr_y[0]}-{atsr_m[0]:02d}",
    "end_ym": f"{atsr_y[-1]}-{atsr_m[-1]:02d}",
}
print("  ATSR Orientation QC:", out["atsr2_aatsr"]["orientation_qc"], flush=True)

t_at_full = np.ones(len(atsr_y), bool)
t_at_e1 = (atsr_y < 2002) | ((atsr_y == 2002) & (atsr_m <= 6))
t_at_e2 = ~t_at_e1

out["atsr2_aatsr"]["summary_cellmean"] = {}
for tag, Rnet_a in [("CTP680", Rnet_at680), ("CTP560", Rnet_at560)]:
    out["atsr2_aatsr"]["summary_cellmean"][tag] = {}
    for rtag, Xraw in [("ncep1", X6_at_n1), ("ncep2", X6_at_n2)]:
        for etag, tm in [("full_1995_2012", t_at_full), ("e1_1995_2002", t_at_e1), ("e2_2002_2012", t_at_e2)]:
            Xa, yn = prep_window(Xraw, Rnet_a, atsr_m, tm)
            bm = fit_grid_map(Xa, yn, REG_BOXES["Glob60"], min_n=36)
            d = {rn: area_mean(bm, rm)[0] for rn, rm in REG_BOXES.items()}
            out["atsr2_aatsr"]["summary_cellmean"][tag][f"{rtag}_{etag}"] = d
            if rtag == "ncep1":
                print(f"  ATSR {tag} {etag:15s}: SEP_c={d['SEP_core']:+.3f} SEP_w={d['SEP_wide']:+.3f} "
                      f"NEP={d['NEP']:+.3f} SEA={d['SEA']:+.3f} T30={d['Trop30']:+.3f} E40={d['Ext40']:+.3f} G60={d['Glob60']:+.3f}", flush=True)

# ATSR SW/LW/amt/tau for full 1995-2012 (CTP680, NCEP-1)
Xa_atf, ysw_at = prep_window(X6_at_n1, Rsw_at680, atsr_m, t_at_full)
_, ylw_at = prep_window(X6_at_n1, Rlw_at680, atsr_m, t_at_full)
_, yamt_at = prep_window(X6_at_n1, Ramt_at680, atsr_m, t_at_full)
_, ytau_at = prep_window(X6_at_n1, Rtau_at680, atsr_m, t_at_full)
out["atsr2_aatsr"]["sw_lw_amt_tau_1995_2012"] = {
    rn: {
        "net": area_mean(bm_at, rm)[0],
        "sw": area_mean(fit_grid_map(Xa_atf, ysw_at, rm), rm)[0],
        "lw": area_mean(fit_grid_map(Xa_atf, ylw_at, rm), rm)[0],
        "sw_amt": area_mean(fit_grid_map(Xa_atf, yamt_at, rm), rm)[0],
        "sw_tau": area_mean(fit_grid_map(Xa_atf, ytau_at, rm), rm)[0],
    }
    for rn, rm in [("SEP_core", REG_BOXES["SEP_core"]), ("SEP_wide", REG_BOXES["SEP_wide"]),
                   ("Ext40", REG_BOXES["Ext40"]), ("Glob60", REG_BOXES["Glob60"])]
}

# Exact matched 2002-07..2012-03 comparison across ALL FOUR raw satellite histogram records!
# (2x2 diurnal-orbit vs sensor-physics factorial: ISCCP-HGM diurnal-mean, AVHRR-PM afternoon,
#  AVHRR-AM morning [same sensor/algorithm as AVHRR-PM], ATSR2-AATSR morning [dual-view])
print("\n  Exact matched 2002-07..2012-03 across 4 satellite records (CTP>680, NCEP-1):", flush=True)
m_isc_0212 = ((isc_y > 2002) | ((isc_y == 2002) & (isc_m >= 7))) & ((isc_y < 2012) | ((isc_y == 2012) & (isc_m <= 3)))
m_cci_0212 = ((cci_y > 2002) | ((cci_y == 2002) & (cci_m >= 7))) & ((cci_y < 2012) | ((cci_y == 2012) & (cci_m <= 3)))
m_am_0212  = ((am_y > 2002)  | ((am_y == 2002)  & (am_m >= 7)))  & ((am_y < 2012)  | ((am_y == 2012)  & (am_m <= 3)))
m_at_0212  = ((atsr_y > 2002) | ((atsr_y == 2002) & (atsr_m >= 7))) & ((atsr_y < 2012) | ((atsr_y == 2012) & (atsr_m <= 3)))
out["atsr2_aatsr"]["matched_2002_2012_three_sensors"] = {}
for sname, Xr, yr, ms, tm in [
    ("ISCCP_HGM", X6_isc_n1, Rnet_isc, isc_m, m_isc_0212),
    ("ESACCI_AVHRR_PM", X6_cci_n1, Rnet_cci680, cci_m, m_cci_0212),
    ("ESACCI_AVHRR_AM", X6_am_n1, Rnet_am680, am_m, m_am_0212),
    ("ESACCI_ATSR2_AATSR", X6_at_n1, Rnet_at680, atsr_m, m_at_0212),
]:
    Xa, yn = prep_window(Xr, yr, ms, tm)
    bm = fit_grid_map(Xa, yn, REG_BOXES["Glob60"])
    d = {rn: area_mean(bm, REG_BOXES[rn])[0] for rn in ["SEP_core", "SEP_wide", "NEP", "SEA", "Trop30", "Ext40", "Glob60"]}
    out["atsr2_aatsr"]["matched_2002_2012_three_sensors"][sname] = d
    print(f"    {sname:20s}: SEP_c={d['SEP_core']:+.3f} SEP_w={d['SEP_wide']:+.3f} T30={d['Trop30']:+.3f} E40={d['Ext40']:+.3f} G60={d['Glob60']:+.3f}", flush=True)

# 2x2 factorial attribution (pure diurnal orbit vs pure sensor/retrieval on matched 2002-07..2012-03)
m4 = out["atsr2_aatsr"]["matched_2002_2012_three_sensors"]
out["atsr2_aatsr"]["diurnal_vs_sensor_factorial_2002_2012"] = {
    rn: {
        "pure_diurnal_AVHRR_AM_minus_PM": float(m4["ESACCI_AVHRR_AM"][rn] - m4["ESACCI_AVHRR_PM"][rn]),
        "pure_sensor_ATSR_minus_AVHRR_AM": float(m4["ESACCI_ATSR2_AATSR"][rn] - m4["ESACCI_AVHRR_AM"][rn]),
        "total_ATSR_minus_AVHRR_PM": float(m4["ESACCI_ATSR2_AATSR"][rn] - m4["ESACCI_AVHRR_PM"][rn]),
    }
    for rn in ["SEP_core", "SEP_wide", "Trop30", "Ext40", "Glob60"]
}
for rn in ["SEP_core", "SEP_wide", "Glob60"]:
    fd = out["atsr2_aatsr"]["diurnal_vs_sensor_factorial_2002_2012"][rn]
    print(f"  2x2 Factorial {rn:8s}: pure_diurnal(AM-PM)={fd['pure_diurnal_AVHRR_AM_minus_PM']:+.3f}, "
          f"pure_sensor(ATSR-AM)={fd['pure_sensor_ATSR_minus_AVHRR_AM']:+.3f}, total={fd['total_ATSR_minus_AVHRR_PM']:+.3f}", flush=True)

# AVHRR-AM full 1991-2016 and pre-2002 vs post-2002 stability (independent morning NOAA-12/15/17 & MetOp-A constellation)
q_am = cci_am["cf_low3_7_u16"][sel_am]
am_low = np.nanmean(np.nansum(np.where(q_am == 65535, np.nan, q_am.astype(float) * float(cci_am["cf_low3_7_scale"]))[:, :, :2], axis=(1, 2)), axis=0)
ok0_am = m55 & np.isfinite(am_low) & np.isfinite(ofrac)
okf_am = m55 & np.isfinite(am_low[::-1]) & np.isfinite(ofrac)
t_am_full = np.ones(len(am_y), bool)
t_am_e1 = (am_y < 2002) | ((am_y == 2002) & (am_m <= 6))
t_am_e2 = ~t_am_e1
out["avhrr_am"] = {
    "orientation_qc": {
        "r_shift0": float(np.corrcoef(am_low[ok0_am], ofrac[ok0_am])[0, 1]),
        "r_lat_flipped": float(np.corrcoef(am_low[::-1][okf_am], ofrac[okf_am])[0, 1]),
        "valid_months": int(len(am_y)),
        "start_ym": f"{am_y[0]}-{am_m[0]:02d}",
        "end_ym": f"{am_y[-1]}-{am_m[-1]:02d}",
    },
    "summary_cellmean": {},
    "panel_epoch_diff_91_02_vs_02_16": {},
}
for tag, Rnet_a in [("CTP680", Rnet_am680), ("CTP560", Rnet_am560)]:
    out["avhrr_am"]["summary_cellmean"][tag] = {}
    for etag, tm in [("full_1991_2016", t_am_full), ("e1_1991_2002", t_am_e1), ("e2_2002_2016", t_am_e2)]:
        Xa, yn = prep_window(X6_am_n1, Rnet_a, am_m, tm)
        bm = fit_grid_map(Xa, yn, REG_BOXES["Glob60"], min_n=36)
        out["avhrr_am"]["summary_cellmean"][tag][f"ncep1_{etag}"] = {rn: area_mean(bm, rm)[0] for rn, rm in REG_BOXES.items()}
for rn in ["SEP_core", "SEP_wide", "Ext40", "Glob60"]:
    pe = panel_epoch_diff(X6_am_n1, Rnet_am680, am_m, t_am_e1, t_am_e2, REG_BOXES[rn], bl=12, B=2000, seed=11700)
    out["avhrr_am"]["panel_epoch_diff_91_02_vs_02_16"][rn] = pe
    print(f"  AVHRR-AM panel diff {rn:8s}: {pe['e1']:+.3f}->{pe['e2']:+.3f} (z12={pe['z12']:+.2f}, p={pe['p_norm']:.2f})", flush=True)
am_f680 = out["avhrr_am"]["summary_cellmean"]["CTP680"]["ncep1_full_1991_2016"]
am_f560 = out["avhrr_am"]["summary_cellmean"]["CTP560"]["ncep1_full_1991_2016"]
print(f"  AVHRR-AM full 91-16: SEP_c={am_f680['SEP_core']:+.3f} (>560 {am_f560['SEP_core']:+.3f}), Glob60={am_f680['Glob60']:+.3f} (>560 {am_f560['Glob60']:+.3f})", flush=True)

# ATSR2-AATSR panel epoch-shift significance (1995-06..2002-06 vs 2002-07..2012-04, bl=12, B=2000)
out["atsr2_aatsr"]["panel_epoch_diff_95_02_vs_02_12"] = {}
for rn in ["SEP_core", "SEP_wide", "Ext40", "Glob60"]:
    pe = panel_epoch_diff(X6_at_n1, Rnet_at680, atsr_m, t_at_e1, t_at_e2, REG_BOXES[rn], bl=12, B=2000, seed=11500)
    out["atsr2_aatsr"]["panel_epoch_diff_95_02_vs_02_12"][rn] = pe
    print(f"  ATSR panel diff {rn:8s}: {pe['e1']:+.3f}->{pe['e2']:+.3f} (z12={pe['z12']:+.2f}, p={pe['p_norm']:.2f})", flush=True)

# Matched 2002-07..2012-03 morning (ATSR2-AATSR & AVHRR-AM) vs afternoon (AVHRR-PM) diurnal climatology & low-CF slope
def cci_low_stats(npz, sel_m, tm_sub, Xraw_sub, mos_sub):
    q = npz["cf_low3_7_u16"][sel_m][tm_sub]
    sc = float(npz["cf_low3_7_scale"])
    arr = np.where(q == 65535, np.nan, q.astype(np.float64) * sc)  # (T, 7_tau, 3_plev, 36, 72)
    low680 = np.nansum(arr[:, :, :2], axis=(1, 2))
    thick94 = np.nansum(arr[:, 4:, :2], axis=(1, 2))   # tau >= 9.4 (bins 4,5,6)
    thick23 = np.nansum(arr[:, 5:, :2], axis=(1, 2))   # tau >= 23 (bins 5,6)
    U = npz["cf_above680"][sel_m][tm_sub].astype(np.float64) / 100.0
    F = 1.0 - U
    okF = (F >= 0.10) & np.isfinite(F)
    unobsc = np.where(okF, low680 / np.where(okF, F, 1.0), np.nan)
    unobsc = np.where(unobsc <= 105.0, unobsc, np.nan)
    Xa, yu = prep_window(Xraw_sub, unobsc, mos_sub, np.ones(len(mos_sub), bool))
    bm_u = fit_grid_map(Xa, yu, REG_BOXES["Glob60"])
    res = {}
    for rn in ["SEP_core", "SEP_wide", "Glob60"]:
        rm = REG_BOXES[rn]
        res[rn] = {
            "mean_raw_low680_pct": area_mean(np.nanmean(low680, axis=0), rm)[0],
            "mean_unobsc_low680_pct": area_mean(np.nanmean(unobsc, axis=0), rm)[0],
            "mean_low680_tau_ge_9p4_pct": area_mean(np.nanmean(thick94, axis=0), rm)[0],
            "mean_low680_tau_ge_23_pct": area_mean(np.nanmean(thick23, axis=0), rm)[0],
            "d_unobsc_lowCF_dEIS_pct_per_K": area_mean(bm_u, rm)[0],
        }
    return res

out["atsr2_aatsr"]["diurnal_climatology_2002_2012"] = {
    "ESACCI_AVHRR_PM": cci_low_stats(cci, sel_cci, m_cci_0212, X6_cci_n1[m_cci_0212], cci_m[m_cci_0212]),
    "ESACCI_AVHRR_AM": cci_low_stats(cci_am, sel_am, m_am_0212, X6_am_n1[m_am_0212], am_m[m_am_0212]),
    "ESACCI_ATSR2_AATSR": cci_low_stats(atsr, sel_atsr, m_at_0212, X6_at_n1[m_at_0212], atsr_m[m_at_0212]),
}
pm_sc = out["atsr2_aatsr"]["diurnal_climatology_2002_2012"]["ESACCI_AVHRR_PM"]["SEP_core"]
am_sc = out["atsr2_aatsr"]["diurnal_climatology_2002_2012"]["ESACCI_AVHRR_AM"]["SEP_core"]
at_sc = out["atsr2_aatsr"]["diurnal_climatology_2002_2012"]["ESACCI_ATSR2_AATSR"]["SEP_core"]
print(f"  Diurnal SEP_core (02-12): AVHRR-PM low={pm_sc['mean_raw_low680_pct']:.1f}% (tau>=9.4: {pm_sc['mean_low680_tau_ge_9p4_pct']:.1f}%, dCF={pm_sc['d_unobsc_lowCF_dEIS_pct_per_K']:+.2f}) | "
      f"AVHRR-AM low={am_sc['mean_raw_low680_pct']:.1f}% (tau>=9.4: {am_sc['mean_low680_tau_ge_9p4_pct']:.1f}%, dCF={am_sc['d_unobsc_lowCF_dEIS_pct_per_K']:+.2f}) | "
      f"ATSR low={at_sc['mean_raw_low680_pct']:.1f}% (tau>=9.4: {at_sc['mean_low680_tau_ge_9p4_pct']:.1f}%, dCF={at_sc['d_unobsc_lowCF_dEIS_pct_per_K']:+.2f})", flush=True)

# ESA Cloud_cci AVHRR-PM NOAA-11->14 drift/gap exclusion check (drop 1994-01..1995-02)
t_cci_no94_e1 = t_cci_e1 & ~((cci_y == 1994) | ((cci_y == 1995) & (cci_m <= 2)))
out["esacci_aerosol_and_iv"]["noaa11_gap_exclusion_1994_1995"] = {
    rn: panel_epoch_diff(X6_cci_n1, Rnet_cci680, cci_m, t_cci_no94_e1, t_cci_e2, REG_BOXES[rn], bl=12, B=2000, seed=11600)
    for rn in ["SEP_core", "SEP_wide"]
}
n94 = out["esacci_aerosol_and_iv"]["noaa11_gap_exclusion_1994_1995"]["SEP_core"]
print(f"  CCI excluding 1994-01..1995-02 SEP_core: {n94['e1']:+.3f}->{n94['e2']:+.3f} (z12={n94['z12']:+.2f}, p={n94['p_norm']:.2f})", flush=True)

# ----------------- 3. Cross-Sensor Replication on ESA Cloud_cci: Aerosol/Nd & N1<->N2 IV -----------------
print("\n=== 3. ESA CLOUD_CCI REPLICATION OF AEROSOL/Nd CONFOUNDING & N1<->N2 2SLS/IV ===", flush=True)
# 3a. AVHRR AOT confounding on ESA Cloud_cci (1983-07..2016-12)
aot_al = np.full((len(cci_y), 36, 72), np.nan)
for ti, (y, m) in enumerate(zip(cci_y, cci_m)):
    if (int(y), int(m)) in ym_aot:
        aot_al[ti] = aot_d["lnaot_mean"][ym_aot[(int(y), int(m))]]
X7_cci_aot = np.concatenate([X6_cci_n1, aot_al[:, None]], axis=1)
Xa7_a, y7_a = prep_window(X7_cci_aot, Rnet_cci680, cci_m, np.ones(len(cci_y), bool))
miss_a = np.any(~np.isfinite(Xa7_a), axis=1)
y7_ac = np.where(miss_a, np.nan, y7_a)
bm6_a = fit_grid_map(Xa7_a[:, :6], y7_ac, REG_BOXES["Glob60"])
bm7_a = fit_grid_map(Xa7_a, y7_ac, REG_BOXES["Glob60"])
out["esacci_aerosol_and_iv"]["aot_confounding_1983_2016"] = {
    rn: {"no_aot": area_mean(bm6_a, REG_BOXES[rn])[0], "with_aot": area_mean(bm7_a, REG_BOXES[rn])[0]}
    for rn in ["SEP_core", "SEP_wide", "Trop30", "Ext40", "Glob60"]
}

# 3b. MODIS Nd confounding on ESA Cloud_cci (2003-01..2016-12)
t_cci_0316 = cci_y >= 2003
nd_al = np.full((len(cci_y), 36, 72), np.nan)
for ti, (y, m) in enumerate(zip(cci_y, cci_m)):
    if (int(y), int(m)) in ym_nd:
        nd_al[ti] = nd_d["lnNd_G18_37_A"][ym_nd[(int(y), int(m))]]
X7_cci_nd = np.concatenate([X6_cci_n1, nd_al[:, None]], axis=1)
Xa7_n, y7_n = prep_window(X7_cci_nd, Rnet_cci680, cci_m, t_cci_0316)
miss_n = np.any(~np.isfinite(Xa7_n), axis=1)
y7_nc = np.where(miss_n, np.nan, y7_n)
bm6_n = fit_grid_map(Xa7_n[:, :6], y7_nc, REG_BOXES["Glob60"])
bm7_n = fit_grid_map(Xa7_n, y7_nc, REG_BOXES["Glob60"])
out["esacci_aerosol_and_iv"]["nd_confounding_2003_2016"] = {
    rn: {"no_nd": area_mean(bm6_n, REG_BOXES[rn])[0], "with_nd": area_mean(bm7_n, REG_BOXES[rn])[0]}
    for rn in ["SEP_core", "SEP_wide", "Trop30", "Ext40", "Glob60"]
}
for rn in ["SEP_core", "SEP_wide", "Ext40", "Glob60"]:
    ea = out["esacci_aerosol_and_iv"]["aot_confounding_1983_2016"][rn]
    en = out["esacci_aerosol_and_iv"]["nd_confounding_2003_2016"][rn]
    print(f"  CCI Aerosol {rn:8s}: AOT {ea['no_aot']:+.3f}->{ea['with_aot']:+.3f} ({ea['with_aot']-ea['no_aot']:+.3f}) | "
          f"Nd {en['no_nd']:+.3f}->{en['with_nd']:+.3f} ({en['with_nd']-en['no_nd']:+.3f})", flush=True)


# 3c. Helper for 2SLS IV with block-bootstrap SE & first-stage correlations
def run_panel_iv(X_end, Z_ins, ya, reg_mask, bl=12, B=2000, seed=12000):
    ii, jj = np.where(reg_mask & OCN)
    Tm, K = X_end.shape[0], X_end.shape[1]
    XtX_t = np.zeros((Tm, K, K)); Xty_t = np.zeros((Tm, K))
    ZtX_t = np.zeros((Tm, K, K)); Zty_t = np.zeros((Tm, K))
    xs_c, zs_c = [], []
    for i, j in zip(ii, jj):
        y = ya[:, i, j]; x = X_end[:, :, i, j]; z = Z_ins[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(x), axis=1) & np.all(np.isfinite(z), axis=1)
        if ok.sum() < 24:
            continue
        w = W2[i, j]; ts = np.where(ok)[0]
        xo, zo, yo = x[ok], z[ok], y[ok]
        XtX_t[ts] += w * (xo[:, :, None] * xo[:, None, :])
        Xty_t[ts] += w * (xo * yo[:, None])
        ZtX_t[ts] += w * (zo[:, :, None] * xo[:, None, :])
        Zty_t[ts] += w * (zo * yo[:, None])
        xs_c.append(xo); zs_c.append(zo)
    Xcat, Zcat = np.vstack(xs_c), np.vstack(zs_c)
    corrs = [float(np.corrcoef(Xcat[:, k], Zcat[:, k])[0, 1]) for k in range(K)]
    b_ols = float(np.linalg.solve(XtX_t.sum(0), Xty_t.sum(0))[1])
    b_iv = float(np.linalg.solve(ZtX_t.sum(0), Zty_t.sum(0))[1])
    rng = np.random.default_rng(seed)
    idxs = boot_block_indices(Tm, bl, B, rng)
    draws = np.empty(B)
    for s0 in range(0, B, 500):
        s1 = min(s0 + 500, B)
        draws[s0:s1] = np.linalg.solve(ZtX_t[idxs[s0:s1]].sum(1), Zty_t[idxs[s0:s1]].sum(1)[..., None])[:, 1, 0]
    return {
        "ols": b_ols, "iv": b_iv, "ratio": float(b_iv / b_ols),
        "iv_se_bl12": float(draws.std(ddof=1)),
        "iv_ci90": [float(x) for x in np.percentile(draws, [5, 95])],
        "first_stage_r": dict(zip(["SST", "EIS", "Tadv", "RH700", "omega700", "WS"], corrs)),
    }


Xa_cn1, y_cn = prep_window(X6_cci_n1, Rnet_cci680, cci_m, np.ones(len(cci_y), bool))
Xa_cn2, _ = prep_window(X6_cci_n2, Rnet_cci680, cci_m, np.ones(len(cci_y), bool))
Xa_cn2c, _ = prep_window(X6_cci_n2_cobe2, Rnet_cci680, cci_m, np.ones(len(cci_y), bool))
out["esacci_aerosol_and_iv"]["iv_n1_by_n2"] = {}
for rn in ["SEP_core", "SEP_wide", "Trop30", "Ext40", "Glob60"]:
    iv1 = run_panel_iv(Xa_cn1, Xa_cn2, y_cn, REG_BOXES[rn], seed=12100)
    ivc = run_panel_iv(Xa_cn1, Xa_cn2c, y_cn, REG_BOXES[rn], seed=12200)
    out["esacci_aerosol_and_iv"]["iv_n1_by_n2"][rn] = {"ersst": iv1, "cobe2_sst": ivc}
    print(f"  CCI IV {rn:8s}: OLS={iv1['ols']:+.3f} -> IV={iv1['iv']:+.3f} ± {iv1['iv_se_bl12']:.3f} (x{iv1['ratio']:.2f}) | COBE2={ivc['iv']:+.3f}", flush=True)

# ----------------- 4. NOAA-CIRES 20CRv2c (1983-2014, Surface-Pressure-Only Assimilation) -----------------
print("\n=== 4. 20CRv2c INDEPENDENT UPPER-AIR REANALYSIS & EIV/IV AUDIT (1983-2014) ===", flush=True)
# Align 1983-07..2014-12 (378 months) for both ISCCP-HGM and ESA Cloud_cci
t_i_8314 = isc_y <= 2014
t_c_8314 = cci_y <= 2014
X6_i_n1_14 = get_X6(isc_y[t_i_8314], isc_m[t_i_8314], "ncep1")
X6_i_n2_14 = get_X6(isc_y[t_i_8314], isc_m[t_i_8314], "ncep2")
X6_i_20_14 = get_X6_c20(isc_y[t_i_8314], isc_m[t_i_8314], "sst_ersst")
X6_i_20c_14 = get_X6_c20(isc_y[t_i_8314], isc_m[t_i_8314], "sst_cobe2")
R_i_14 = Rnet_isc[t_i_8314]
m_i_14 = isc_m[t_i_8314]
y_i_14 = isc_y[t_i_8314]

R_c_14 = Rnet_cci680[t_c_8314]
m_c_14 = cci_m[t_c_8314]
y_c_14 = cci_y[t_c_8314]

# Direct OLS with 20CRv2c (full 1983-2014 + epochs 1983-2002 vs 2002-2014)
t14_e1 = (y_i_14 < 2002) | ((y_i_14 == 2002) & (m_i_14 <= 6))
t14_e2 = ~t14_e1
out["reanalysis_20crv2c"]["ols_and_epochs"] = {}
for cname, R_arr in [("ISCCP_HGM", R_i_14), ("ESACCI_AVHRR_PM_680", R_c_14)]:
    Xa_f, ya_f = prep_window(X6_i_20_14, R_arr, m_i_14, np.ones(len(y_i_14), bool))
    bm_f = fit_grid_map(Xa_f, ya_f, REG_BOXES["Glob60"])
    entry = {"cell_full_83_14": {rn: area_mean(bm_f, REG_BOXES[rn])[0] for rn in REG_BOXES}, "panel_epochs": {}}
    for rn in ["SEP_core", "SEP_wide", "Ext40", "Glob60"]:
        entry["panel_epochs"][rn] = panel_epoch_diff(X6_i_20_14, R_arr, m_i_14, t14_e1, t14_e2, REG_BOXES[rn], bl=12, B=2000, seed=13100)
    out["reanalysis_20crv2c"]["ols_and_epochs"][cname] = entry
    sc = entry["panel_epochs"]["SEP_core"]; sw = entry["panel_epochs"]["SEP_wide"]
    print(f"  20CRv2c OLS {cname:19s}: full SEP_c={entry['cell_full_83_14']['SEP_core']:+.3f} G60={entry['cell_full_83_14']['Glob60']:+.3f} | "
          f"panel SEP_c {sc['e1']:+.3f}->{sc['e2']:+.3f} (z12={sc['z12']:+.2f}), SEP_w {sw['e1']:+.3f}->{sw['e2']:+.3f} (z12={sw['z12']:+.2f})", flush=True)

# 2SLS/IV: NCEP-1 instrumented by 20CRv2c (zero shared upper-air radiosonde/satellite assimilation!)
# Test BOTH: (a) EIS-only instrumented by 20CRv2c EIS (keeping NCEP-1 other controls exogenous, avoiding weak-IV noise in 20CRv2c RH700/omega700),
#            (b) All 6 predictors instrumented by 20CRv2c + COBE2 SST.
Xa_n1_14, yi_14a = prep_window(X6_i_n1_14, R_i_14, m_i_14, np.ones(len(y_i_14), bool))
_, yc_14a = prep_window(X6_i_n1_14, R_c_14, m_c_14, np.ones(len(y_c_14), bool))
Xa_n2_14, _ = prep_window(X6_i_n2_14, R_i_14, m_i_14, np.ones(len(y_i_14), bool))
Xa_20_14, _ = prep_window(X6_i_20_14, R_i_14, m_i_14, np.ones(len(y_i_14), bool))
Xa_20c_14, _ = prep_window(X6_i_20c_14, R_i_14, m_i_14, np.ones(len(y_i_14), bool))

# Hybrid instrument: NCEP-2 for other controls + 20CRv2c specifically for EIS (tests independent upper-air EIS instrument cleanly!)
Z_eis20_rest_n1 = Xa_n1_14.copy(); Z_eis20_rest_n1[:, 1] = Xa_20_14[:, 1]
Z_eis20_rest_n2 = Xa_n2_14.copy(); Z_eis20_rest_n2[:, 1] = Xa_20_14[:, 1]

out["reanalysis_20crv2c"]["iv_n1_by_20crv2c"] = {}
for cname, ya_arr in [("ISCCP_HGM", yi_14a), ("ESACCI_AVHRR_PM_680", yc_14a)]:
    out["reanalysis_20crv2c"]["iv_n1_by_20crv2c"][cname] = {}
    for rn in ["SEP_core", "SEP_wide", "Trop30", "Ext40", "Glob60"]:
        iv_eis_only = run_panel_iv(Xa_n1_14, Z_eis20_rest_n1, ya_arr, REG_BOXES[rn], seed=13200)
        iv_eis20_n2 = run_panel_iv(Xa_n1_14, Z_eis20_rest_n2, ya_arr, REG_BOXES[rn], seed=13300)
        iv_all6 = run_panel_iv(Xa_n1_14, Xa_20c_14, ya_arr, REG_BOXES[rn], seed=13400)
        out["reanalysis_20crv2c"]["iv_n1_by_20crv2c"][cname][rn] = {
            "eis_only_20cr": iv_eis_only,
            "eis_20cr_other_n2": iv_eis20_n2,
            "all6_20cr_cobe2": iv_all6,
        }
        r_eis = iv_all6["first_stage_r"]["EIS"]
        r_rh = iv_all6["first_stage_r"]["RH700"]
        r_om = iv_all6["first_stage_r"]["omega700"]
        print(f"  20CR-IV {cname[:6]} {rn:8s} (r_EIS={r_eis:.2f}, r_RH={r_rh:.2f}, r_w={r_om:.2f}): "
              f"OLS={iv_eis_only['ols']:+.3f} | EIS-20CR={iv_eis_only['iv']:+.3f}±{iv_eis_only['iv_se_bl12']:.3f} (x{iv_eis_only['ratio']:.2f}) | "
              f"EIS-20CR+N2={iv_eis20_n2['iv']:+.3f}±{iv_eis20_n2['iv_se_bl12']:.3f} (x{iv_eis20_n2['ratio']:.2f}) | "
              f"All6-20CR={iv_all6['iv']:+.3f}±{iv_all6['iv_se_bl12']:.3f}", flush=True)

with open(OUT_PATH, "w") as f:
    json.dump(out, f, indent=2)
print(f"\nSaved {OUT_PATH}", flush=True)

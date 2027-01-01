#!/usr/bin/env python3
"""Independent second-record and satellite-artifact audit for PC-010528:
  1. ESA Cloud_cci AVHRR-PM v3.0 (1983-07 to 2016-12) 7x7 (tau x plev) cloud
     histograms convolved directly with Zelinka obs_cloud_kernels4.nc:
     - Exact CTP threshold isolation on the same record & epochs:
       CTP > 680 hPa vs CTP > 560 hPa.
     - Epoch comparison (1983-07..2002-06 vs 2002-07..2016-12) with moving-block
       bootstrap (B=4000, bl=1,6,12,24) and rolling 10-year windows.
     - Amount vs optical-depth decomposition and pattern correlations vs all
       4 Scott/Myers kernels and ISCCP-HGM.
  2. ICOADS 2-deg enhanced ship-based visual cloud cover (1983-07 to 2017-06):
     - Non-satellite in-situ test of d(CF)/d(EIS) (% K^-1) across 1983-2002 vs
       2002-2017, compared directly against ISCCP-HGM (total, unobscured low,
       IR-only low) and ESA Cloud_cci (total, low >680, low >560).
  3. ISCCP-HGM internal satellite-artifact diagnostics:
     - Active GOES satellite constellation history (satids), SEP observation
       counts (n_obs, n_day), IR-only vs VIS+IR low cloud cover, and
       artifact-controlled regressions (controlling for GOES era & n_day/n_obs
       and piecewise detrending).
  4. Quantitative audit of same-epoch retrieval spread vs cross-epoch spread
     across the four Scott/Myers kernels.

Writes outputs/pc010528_second_records.json.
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
OUT_PATH = os.path.join(_OUT, "pc010528_second_records.json")

re = np.load(os.path.join(_DATA, "reanalysis_sst_5deg.npz"))
isc = np.load(os.path.join(_DATA, "isccp_hgm_5deg.npz"))
cci = np.load(os.path.join(_DATA, "esacci_avhrr_pm_5deg.npz"))
ico = np.load(os.path.join(_DATA, "icoads_cld_5deg.npz"))

lat = re["lat"].astype(np.float64)
lon = re["lon"].astype(np.float64)
LAT2, LON2 = np.meshgrid(lat, lon, indexing="ij")
W2 = np.cos(np.deg2rad(LAT2))
OCN = re["ocean_frac"].astype(np.float64) >= 0.8

REGIONS = {
    "SEP_core": (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -100) & (LON2 <= -70),
    "SEP_wide": (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -110) & (LON2 <= -70),
    "NEP":      (LAT2 >= 15)  & (LAT2 <= 35)  & (LON2 >= -145) & (LON2 <= -120),
    "SEA":      (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -10)  & (LON2 <= 15),
    "Trop30":   np.abs(LAT2) <= 30,
    "Ext40":    np.abs(LAT2) <= 40,
    "Glob60":   np.abs(LAT2) <= 60,
}

# Load full 7x7 Zelinka kernels on 5-deg grid (albcs = 0.06)
with h5py.File(os.path.join(_DATA, "obs_cloud_kernels4.nc"), "r") as f:
    k_lat = np.array(f["lat"][:], dtype=np.float64)
    SWk_raw = np.array(f["SWkernel"][:], dtype=np.float64)  # (12, 7_tau, 7_plev, 72_lat, 3_alb)
    LWk_raw = np.array(f["LWkernel"][:], dtype=np.float64)  # (12, 7_tau, 7_plev, 72_lat)

SWk_a = (1.0 - 0.06 / 0.5) * SWk_raw[..., 0] + (0.06 / 0.5) * SWk_raw[..., 1]
wk = np.cos(np.deg2rad(k_lat)).reshape(36, 2)
SWk36 = (SWk_a.reshape(12, 7, 7, 36, 2) * wk).sum(-1) / wk.sum(-1)  # (12, 7_tau, 7_plev, 36)
LWk36 = (LWk_raw.reshape(12, 7, 7, 36, 2) * wk).sum(-1) / wk.sum(-1)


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
    yg = fl[:, good]
    okg = ok[:, good]
    cg = cnt[good].astype(np.float64)
    y0 = np.where(okg, yg, 0.0)
    t0 = np.where(okg, t, 0.0)
    tm = t0.sum(axis=0) / cg
    ym = y0.sum(axis=0) / cg
    xc = np.where(okg, t - tm, 0.0)
    yc = np.where(okg, yg - ym, 0.0)
    denom = (xc * xc).sum(axis=0)
    slope = np.where(denom > 0, (xc * yc).sum(axis=0) / np.where(denom > 0, denom, 1.0), 0.0)
    out[:, good] = np.where(okg, yc - slope * xc, np.nan)
    return out.reshape(shp)


def prep_window(X_raw, y_raw, mos_all, tmask, do_detrend=True):
    Xs = X_raw[tmask]
    ys = y_raw[tmask]
    mos = mos_all[tmask]
    Xa = deseason(Xs, mos)
    ya = deseason(ys, mos)
    if do_detrend:
        Xa = detrend(Xa)
        ya = detrend(ya)
    return Xa, ya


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


def panel_suff_stats(Xa, ya, mask, min_n=24):
    ii, jj = np.where(mask & OCN)
    Tm, K = Xa.shape[0], Xa.shape[1]
    XtX_t = np.zeros((Tm, K, K))
    Xty_t = np.zeros((Tm, K))
    n_cells, n_obs = 0, 0
    for i, j in zip(ii, jj):
        y = ya[:, i, j]; X = Xa[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
        if ok.sum() < min_n:
            continue
        n_cells += 1
        n_obs += int(ok.sum())
        w = W2[i, j]
        ts = np.where(ok)[0]
        Xo = X[ok]; yo = y[ok]
        XtX_t[ts] += w * (Xo[:, :, None] * Xo[:, None, :])
        Xty_t[ts] += w * (Xo * yo[:, None])
    return XtX_t, Xty_t, n_cells, n_obs


def boot_block_indices(Tm, bl, B, rng):
    n_blocks = int(math.ceil(Tm / bl))
    max_start = Tm - bl + 1
    out = np.empty((B, Tm), dtype=np.int32)
    for b in range(B):
        starts = rng.integers(0, max_start, size=n_blocks)
        out[b] = np.concatenate([np.arange(s, s + bl) for s in starts])[:Tm]
    return out


def panel_epoch_diff(X_raw, y_raw, mos_all, m1, m2, reg_mask, block_lens=(1, 6, 12, 24), B=4000, seed=70528, min_n=24):
    X1, y1 = prep_window(X_raw, y_raw, mos_all, m1)
    X2, y2 = prep_window(X_raw, y_raw, mos_all, m2)
    A1, b1, nc1, no1 = panel_suff_stats(X1, y1, reg_mask, min_n=min_n)
    A2, b2, nc2, no2 = panel_suff_stats(X2, y2, reg_mask, min_n=min_n)
    pt1 = float(np.linalg.solve(A1.sum(0), b1.sum(0))[1])
    pt2 = float(np.linalg.solve(A2.sum(0), b2.sum(0))[1])
    delta = pt2 - pt1
    res = {"beta_e1": pt1, "beta_e2": pt2, "delta": delta,
           "n_cells_e1": nc1, "n_cells_e2": nc2, "n_obs_e1": no1, "n_obs_e2": no2, "by_bl": {}}
    T1, T2 = A1.shape[0], A2.shape[0]
    for bl in block_lens:
        rng = np.random.default_rng(seed + bl)
        idx1 = boot_block_indices(T1, bl, B, rng)
        idx2 = boot_block_indices(T2, bl, B, rng)
        d1 = np.empty(B); d2 = np.empty(B)
        for s0 in range(0, B, 500):
            s1 = min(s0 + 500, B)
            d1[s0:s1] = np.linalg.solve(A1[idx1[s0:s1]].sum(1), b1[idx1[s0:s1]].sum(1)[..., None])[:, 1, 0]
            d2[s0:s1] = np.linalg.solve(A2[idx2[s0:s1]].sum(1), b2[idx2[s0:s1]].sum(1)[..., None])[:, 1, 0]
        diffs = d2 - d1
        se = float(diffs.std(ddof=1))
        z = float(delta / se) if se > 0 else np.nan
        p_norm = float(math.erfc(abs(z) / math.sqrt(2.0)))
        res["by_bl"][f"bl={bl}"] = {
            "se_e1": float(d1.std(ddof=1)), "se_e2": float(d2.std(ddof=1)),
            "se_diff": se, "z_score": z, "p_norm": p_norm,
            "ci95": [float(x) for x in np.percentile(diffs, [2.5, 97.5])],
        }
    return res


def cellmean_epoch_diff(X_raw, y_raw, mos_all, m1, m2, reg_mask, block_lens=(12,), B=2000, seed=80528):
    X1, y1 = prep_window(X_raw, y_raw, mos_all, m1)
    X2, y2 = prep_window(X_raw, y_raw, mos_all, m2)
    def get_cells(Xa, ya):
        ii, jj = np.where(reg_mask & OCN)
        Tm, K = Xa.shape[0], Xa.shape[1]
        ws, As, bs = [], [], []
        for i, j in zip(ii, jj):
            y = ya[:, i, j]; X = Xa[:, :, i, j]
            ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
            if ok.sum() < 36: continue
            At = np.zeros((Tm, K, K)); bt = np.zeros((Tm, K))
            ts = np.where(ok)[0]; Xo = X[ok]; yo = y[ok]
            At[ts] = Xo[:, :, None] * Xo[:, None, :]
            bt[ts] = Xo * yo[:, None]
            ws.append(W2[i, j]); As.append(At); bs.append(bt)
        return np.array(ws), np.stack(As, 0), np.stack(bs, 0)
    w1, A1, b1 = get_cells(X1, y1)
    w2, A2, b2 = get_cells(X2, y2)
    w1n, w2n = w1 / w1.sum(), w2 / w2.sum()
    pt1 = float(w1n @ np.linalg.solve(A1.sum(1), b1.sum(1)[..., None])[:, 1, 0])
    pt2 = float(w2n @ np.linalg.solve(A2.sum(1), b2.sum(1)[..., None])[:, 1, 0])
    delta = pt2 - pt1
    res = {"beta_e1": pt1, "beta_e2": pt2, "delta": delta, "by_bl": {}}
    T1, T2 = A1.shape[1], A2.shape[1]
    for bl in block_lens:
        rng = np.random.default_rng(seed + bl)
        idx1 = boot_block_indices(T1, bl, B, rng)
        idx2 = boot_block_indices(T2, bl, B, rng)
        d1 = np.empty(B); d2 = np.empty(B)
        for s0 in range(0, B, 100):
            s1 = min(s0 + 100, B)
            S1 = A1[:, idx1[s0:s1]].sum(2).transpose(1, 0, 2, 3)
            r1 = b1[:, idx1[s0:s1]].sum(2).transpose(1, 0, 2)
            d1[s0:s1] = np.linalg.solve(S1, r1[..., None])[:, :, 1, 0] @ w1n
            S2 = A2[:, idx2[s0:s1]].sum(2).transpose(1, 0, 2, 3)
            r2 = b2[:, idx2[s0:s1]].sum(2).transpose(1, 0, 2)
            d2[s0:s1] = np.linalg.solve(S2, r2[..., None])[:, :, 1, 0] @ w2n
        diffs = d2 - d1
        se = float(diffs.std(ddof=1))
        z = float(delta / se) if se > 0 else np.nan
        res["by_bl"][f"bl={bl}"] = {
            "se_e1": float(d1.std(ddof=1)), "se_e2": float(d2.std(ddof=1)),
            "se_diff": se, "z_score": z, "p_norm": float(math.erfc(abs(z) / math.sqrt(2.0))),
        }
    return res


def pattern_corr(m1, m2, mask):
    mc = mask & OCN & np.isfinite(m1) & np.isfinite(m2)
    w = W2[mc]; x = m1[mc]; y = m2[mc]
    mx = (w * x).sum() / w.sum(); my = (w * y).sum() / w.sum()
    r = float((w * (x - mx) * (y - my)).sum() / np.sqrt((w * (x - mx) ** 2).sum() * (w * (y - my) ** 2).sum()))
    rmse = float(np.sqrt((w * (x - y) ** 2).sum() / w.sum()))
    return {"r": r, "rmse": rmse, "n": int(mc.sum())}


# ----------------- 1. ESA Cloud_cci AVHRR-PM v3.0 (1983-07 to 2016-12) -----------------
print("=== 1. ESA CLOUD_CCI AVHRR-PM v3.0 (1983-07 to 2016-12) ===", flush=True)
cci_y = cci["years"].astype(np.int32)
cci_m = cci["months"].astype(np.int32)
# Restrict to 1983-07..2016-12 (402 months) for direct match to ISCCP start (1983-07)
sel_cci = (cci_y > 1983) | ((cci_y == 1983) & (cci_m >= 7))
cy = cci_y[sel_cci]
cm = cci_m[sel_cci]
q = cci["cf_low3_7_u16"][sel_cci]
scale = float(cci["cf_low3_7_scale"])
cf_low3 = np.where(q == 65535, np.nan, q.astype(np.float64) * scale)  # (T, 7_tau, 3_plev, 36, 72)
u680 = cci["cf_above680"][sel_cci].astype(np.float64) / 100.0
u560 = cci["cf_above560"][sel_cci].astype(np.float64) / 100.0
cci_clt = cci["clt"][sel_cci].astype(np.float64)

ym_re = {(int(y), int(m)): i for i, (y, m) in enumerate(zip(re["years"], re["months"]))}
ri_cci = np.array([ym_re[(int(y), int(m))] for y, m in zip(cy, cm)])
X6_cci_n1 = np.stack([re[k][ri_cci].astype(np.float64) for k in
                      ["sst_ersst", "ncep1_eis", "ncep1_tadv", "ncep1_rh700", "ncep1_omega700", "ncep1_ws"]], axis=1)
X6_cci_n2 = np.stack([re[k][ri_cci].astype(np.float64) for k in
                      ["sst_ersst", "ncep2_eis", "ncep2_tadv", "ncep2_rh700", "ncep2_omega700", "ncep2_ws"]], axis=1)


def build_cci_R(cf_l3, U_above, p_idx, mos, F_min=0.10):
    """Exact 7x(len(p_idx)) Zelinka CRK convolution with Scott et al. (2020) Eq. (4)."""
    mi = mos - 1
    F = 1.0 - U_above
    okF = (F >= F_min) & np.isfinite(F)
    L = cf_l3[:, :, p_idx, :, :]  # (T, 7_tau, np, 36, 72) in %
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
    dC = dLR * F_bar[mi, None, None]       # (T, 7, np, 36, 72)
    C_bar = LR_bar * F_bar[:, None, None]  # (12, 7, np, 36, 72)
    Ksw_sub = SWk36[:, :, p_idx, :]        # (12, 7, np, 36)
    Klw_sub = LWk36[:, :, p_idx, :]
    Rsw = np.sum(Ksw_sub[mi, :, :, :, None] * dC, axis=(1, 2))
    Rlw = np.sum(Klw_sub[mi, :, :, :, None] * dC, axis=(1, 2))
    bad = np.any(~np.isfinite(dC), axis=(1, 2))
    Rsw[bad] = np.nan; Rlw[bad] = np.nan
    Rnet = Rsw + Rlw
    # Amount vs optical-depth+altitude decomposition (SW)
    sum_Cbar = np.maximum(np.sum(C_bar, axis=(1, 2)), 1e-6)
    Ksw0 = np.sum(Ksw_sub[:, :, :, :, None] * C_bar, axis=(1, 2)) / sum_Cbar
    Rsw_amt = Ksw0[mi] * np.sum(dC, axis=(1, 2))
    Rsw_amt[bad] = np.nan
    Rsw_tau = Rsw - Rsw_amt
    # Unobscured low cloud cover anomaly (% unobscured weighted by F_bar)
    CF_low_unobsc = np.sum(L_R, axis=(1, 2)) * F_bar[mi]
    CF_low_unobsc[bad] = np.nan
    return Rsw, Rlw, Rnet, Rsw_amt, Rsw_tau, CF_low_unobsc


Rsw_680, Rlw_680, Rnet_680, Ramt_680, Rtau_680, CF_680 = build_cci_R(cf_low3, u680, [0, 1], cm)
Rsw_560, Rlw_560, Rnet_560, Ramt_560, Rtau_560, CF_560 = build_cci_R(cf_low3, u560, [0, 1, 2], cm)

out = {"esacci_avhrr_pm": {}, "icoads_vs_sat_cf": {}, "isccp_artifacts": {}, "myers_spread_audit": {}, "new_data_orientation_qc": {}}

m55 = np.abs(LAT2) <= 55.0
ofrac = re["ocean_frac"].astype(np.float64)
def _or_check(fld2d):
    ok0 = m55 & np.isfinite(fld2d) & np.isfinite(ofrac)
    fl = fld2d[::-1, :]
    okf = m55 & np.isfinite(fl) & np.isfinite(ofrac)
    return {"r_shift0": float(np.corrcoef(fld2d[ok0], ofrac[ok0])[0, 1]),
            "r_lat_flipped": float(np.corrcoef(fl[okf], ofrac[okf])[0, 1])}

out["new_data_orientation_qc"]["esacci_low680"] = _or_check(np.nanmean(np.nansum(cf_low3[:, :, :2], axis=(1, 2)), axis=0))
out["new_data_orientation_qc"]["icoads_valid_mask"] = _or_check(np.isfinite(np.nanmean(np.where(ico["nobs"] >= 5, ico["cldc_pct"], np.nan), axis=0)).astype(float))
print("  Orientation QC:", out["new_data_orientation_qc"], flush=True)

t_cci_full = np.ones(len(cy), dtype=bool)
t_cci_e1 = (cy < 2002) | ((cy == 2002) & (cm <= 6))
t_cci_e2 = (cy > 2002) | ((cy == 2002) & (cm >= 7))  # 2002-07 to 2016-12

# Full period + two epochs, both CTP>680 and CTP>560, both NCEP-1 and NCEP-2
out["esacci_avhrr_pm"]["summary_cellmean"] = {}
for tag, Rnet_c, Rsw_c, Rlw_c, Ramt_c, Rtau_c in [
    ("CTP680", Rnet_680, Rsw_680, Rlw_680, Ramt_680, Rtau_680),
    ("CTP560", Rnet_560, Rsw_560, Rlw_560, Ramt_560, Rtau_560),
]:
    out["esacci_avhrr_pm"]["summary_cellmean"][tag] = {}
    for rtag, Xraw in [("ncep1", X6_cci_n1), ("ncep2", X6_cci_n2)]:
        for etag, tm in [("full_1983_2016", t_cci_full), ("e1_1983_2002", t_cci_e1), ("e2_2002_2016", t_cci_e2)]:
            Xa, yn = prep_window(Xraw, Rnet_c, cm, tm)
            bm_net = fit_grid_map(Xa, yn, REGIONS["Glob60"])
            if rtag == "ncep1":
                _, ysw = prep_window(Xraw, Rsw_c, cm, tm)
                _, ylw = prep_window(Xraw, Rlw_c, cm, tm)
                _, yamt = prep_window(Xraw, Ramt_c, cm, tm)
                _, ytau = prep_window(Xraw, Rtau_c, cm, tm)
                bm_sw = fit_grid_map(Xa, ysw, REGIONS["Glob60"])
                bm_lw = fit_grid_map(Xa, ylw, REGIONS["Glob60"])
                bm_amt = fit_grid_map(Xa, yamt, REGIONS["Glob60"])
                bm_tau = fit_grid_map(Xa, ytau, REGIONS["Glob60"])
            entry = {}
            for rn, rm in REGIONS.items():
                d = {"net": area_mean(bm_net, rm)[0]}
                if rtag == "ncep1":
                    d.update({
                        "sw": area_mean(bm_sw, rm)[0], "lw": area_mean(bm_lw, rm)[0],
                        "sw_amt": area_mean(bm_amt, rm)[0], "sw_tau": area_mean(bm_tau, rm)[0],
                    })
                entry[rn] = d
            key = f"{rtag}_{etag}"
            out["esacci_avhrr_pm"]["summary_cellmean"][tag][key] = entry
            print(f"  CCI {tag} {key:21s}: SEP_c={entry['SEP_core']['net']:+.3f} SEP_w={entry['SEP_wide']['net']:+.3f} "
                  f"NEP={entry['NEP']['net']:+.3f} SEA={entry['SEA']['net']:+.3f} "
                  f"T30={entry['Trop30']['net']:+.3f} E40={entry['Ext40']['net']:+.3f} G60={entry['Glob60']['net']:+.3f}", flush=True)

# Formal epoch-shift bootstrap for ESA Cloud_cci (CTP>680 and CTP>560, NCEP-1 & NCEP-2)
out["esacci_avhrr_pm"]["epoch_shift_boot"] = {}
for tag, Rnet_c in [("CTP680", Rnet_680), ("CTP560", Rnet_560)]:
    out["esacci_avhrr_pm"]["epoch_shift_boot"][tag] = {}
    for rn in ["SEP_core", "SEP_wide", "NEP", "SEA", "Trop30", "Ext40", "Glob60"]:
        p_n1 = panel_epoch_diff(X6_cci_n1, Rnet_c, cm, t_cci_e1, t_cci_e2, REGIONS[rn], block_lens=(1, 6, 12, 24), B=4000, seed=71000)
        entry = {"panel_ncep1": p_n1}
        if rn in ("SEP_core", "SEP_wide", "NEP", "SEA"):
            entry["cellmean_ncep1"] = cellmean_epoch_diff(X6_cci_n1, Rnet_c, cm, t_cci_e1, t_cci_e2, REGIONS[rn], block_lens=(1, 6, 12, 24), B=2000, seed=72000)
            entry["panel_ncep2"] = panel_epoch_diff(X6_cci_n2, Rnet_c, cm, t_cci_e1, t_cci_e2, REGIONS[rn], block_lens=(12,), B=2000, seed=73000)
        out["esacci_avhrr_pm"]["epoch_shift_boot"][tag][rn] = entry
        print(f"  CCI-Boot {tag} {rn:8s}: panel {p_n1['beta_e1']:+.3f}->{p_n1['beta_e2']:+.3f} (d={p_n1['delta']:+.3f}), "
              f"z(bl=1,6,12,24)=({p_n1['by_bl']['bl=1']['z_score']:+.2f}, {p_n1['by_bl']['bl=6']['z_score']:+.2f}, "
              f"{p_n1['by_bl']['bl=12']['z_score']:+.2f}, {p_n1['by_bl']['bl=24']['z_score']:+.2f})", flush=True)

# Rolling 10-year windows for ESA Cloud_cci (CTP680 and CTP560)
out["esacci_avhrr_pm"]["rolling_10yr"] = {}
for y0 in [1984, 1988, 1992, 1996, 2000, 2004, 2007]:
    y1 = y0 + 9
    tm = (cy >= y0) & (cy <= y1)
    Xa, y680 = prep_window(X6_cci_n1, Rnet_680, cm, tm)
    _, y560 = prep_window(X6_cci_n1, Rnet_560, cm, tm)
    bm680 = fit_grid_map(Xa, y680, REGIONS["Glob60"])
    bm560 = fit_grid_map(Xa, y560, REGIONS["Glob60"])
    m_sw = REGIONS["SEP_wide"] & OCN
    cf680_m = float(np.nanmean(np.nansum(cf_low3[tm, :, :2], axis=(1, 2))[:, m_sw]))
    cf560_m = float(np.nanmean(np.nansum(cf_low3[tm, :, :3], axis=(1, 2))[:, m_sw]))
    clt_m = float(np.nanmean(cci_clt[tm][:, m_sw]))
    row = {
        "CTP680": {rn: area_mean(bm680, REGIONS[rn])[0] for rn in REGIONS},
        "CTP560": {rn: area_mean(bm560, REGIONS[rn])[0] for rn in REGIONS},
        "sep_cf_low680": cf680_m, "sep_cf_low560": cf560_m, "sep_clt": clt_m,
    }
    out["esacci_avhrr_pm"]["rolling_10yr"][f"{y0}_{y1}"] = row
    print(f"  CCI Roll {y0}-{y1}: 680 SEP_c={row['CTP680']['SEP_core']:+.3f} SEP_w={row['CTP680']['SEP_wide']:+.3f} E40={row['CTP680']['Ext40']:+.3f} | "
          f"560 SEP_c={row['CTP560']['SEP_core']:+.3f} | CF680={cf680_m:.2f}% CLT={clt_m:.2f}%", flush=True)

# Pattern correlations of ESA Cloud_cci against Scott/Myers kernels
out["esacci_avhrr_pm"]["pattern_corr_vs_myers"] = {}
myers_maps = {}
for p in ["CERES-FBCT", "MODIS", "ISCCP-H", "PATMOS-x"]:
    with h5py.File(os.path.join(_DATA, f"Scott_Myers_meteorological_kernels_{p}_ERA5.nc"), "r") as f:
        a = np.array(f["dRdxi"][1], dtype=np.float64)
        myers_maps[p] = np.where(np.abs(a) > 1e6, np.nan, a)

for label, Rnet_c, tm in [
    ("CCI680_1983_2002", Rnet_680, t_cci_e1),
    ("CCI680_2002_2016", Rnet_680, t_cci_e2),
    ("CCI560_1983_2002", Rnet_560, t_cci_e1),
    ("CCI560_2002_2016", Rnet_560, t_cci_e2),
]:
    Xa, yn = prep_window(X6_cci_n1, Rnet_c, cm, tm)
    bm = fit_grid_map(Xa, yn, REGIONS["Glob60"])
    out["esacci_avhrr_pm"]["pattern_corr_vs_myers"][label] = {
        p: pattern_corr(bm, myers_maps[p], REGIONS["Glob60"]) for p in myers_maps
    }
    print(f"  Pattern {label:16s}: " + ", ".join(f"{p}:r={out['esacci_avhrr_pm']['pattern_corr_vs_myers'][label][p]['r']:.3f}" for p in myers_maps), flush=True)

# Sub-epoch breakdown for ESA Cloud_cci (1983-1993 vs 1994-2002 vs 2002-2016)
out["esacci_avhrr_pm"]["sub_epochs_sep"] = {}
for sname, sm in [
    ("1983_07_to_1993_12", cy <= 1993),
    ("1994_01_to_2002_06", (cy >= 1994) & t_cci_e1),
    ("1983_07_to_2002_06", t_cci_e1),
    ("2002_07_to_2016_12", t_cci_e2),
]:
    Xa, yn = prep_window(X6_cci_n1, Rnet_680, cm, sm)
    bm = fit_grid_map(Xa, yn, REGIONS["SEP_wide"])
    out["esacci_avhrr_pm"]["sub_epochs_sep"][sname] = {
        "SEP_core": area_mean(bm, REGIONS["SEP_core"])[0],
        "SEP_wide": area_mean(bm, REGIONS["SEP_wide"])[0],
    }
    print(f"  CCI Sub-epoch {sname}: SEP_c={out['esacci_avhrr_pm']['sub_epochs_sep'][sname]['SEP_core']:+.3f}, "
          f"SEP_w={out['esacci_avhrr_pm']['sub_epochs_sep'][sname]['SEP_wide']:+.3f}", flush=True)

# ----------------- 2. ICOADS Ship Cloud Cover vs ISCCP & Cloud_cci (% K^-1) -----------------
print("\n=== 2. ICOADS SHIP CLOUD COVER vs ISCCP & CLOUD_CCI (% K^-1) ===", flush=True)
isc_y, isc_m = isc["years"].astype(np.int32), isc["months"].astype(np.int32)
ri_isc = np.array([ym_re[(int(y), int(m))] for y, m in zip(isc_y, isc_m)])
X6_isc_n1 = np.stack([re[k][ri_isc].astype(np.float64) for k in
                      ["sst_ersst", "ncep1_eis", "ncep1_tadv", "ncep1_rh700", "ncep1_omega700", "ncep1_ws"]], axis=1)
t_isc_e1 = (isc_y < 2002) | ((isc_y == 2002) & (isc_m <= 6))
t_isc_e2 = (isc_y > 2002) | ((isc_y == 2002) & (isc_m >= 7))

# Align ICOADS onto ISCCP timeline (1983-07 to 2017-06)
ym_ico = {(int(y), int(m)): i for i, (y, m) in enumerate(zip(ico["years"], ico["months"]))}
ii_ico = np.array([ym_ico[(int(y), int(m))] for y, m in zip(isc_y, isc_m)])
ico_cf = ico["cldc_pct"][ii_ico].astype(np.float64)
ico_nobs = ico["nobs"][ii_ico].astype(np.float64)

# ISCCP cloud fraction series
cf_isc = isc["cf_3x3"].astype(np.float64)
isc_cldamt = isc["cldamt"].astype(np.float64)
isc_ir_low = isc["cldamt_ir"][:, 0].astype(np.float64)  # IR-only low cloud (day+night)
# ISCCP unobscured low cloud cover (Scott Eq. 4)
U_isc = np.nansum(cf_isc[:, 1:], axis=(1, 2)) / 100.0
U_isc[np.all(~np.isfinite(cf_isc[:, 1:]), axis=(1, 2))] = np.nan
F_isc = 1.0 - U_isc
okF_isc = (F_isc >= 0.10) & np.isfinite(F_isc)
LR_isc = np.where(okF_isc, np.nansum(cf_isc[:, 0], axis=1) / np.where(okF_isc, F_isc, 1.0), np.nan)
LR_isc = np.where(LR_isc <= 105.0, LR_isc, np.nan)
Fbar_isc = np.zeros((12, 36, 72))
for m in range(1, 13):
    Fbar_isc[m - 1] = np.nanmean(np.where(okF_isc[isc_m == m], F_isc[isc_m == m], np.nan), axis=0)
isc_low_unobsc = LR_isc * np.clip(Fbar_isc[isc_m - 1], 0.0, 1.0)

cf_series = [
    ("ICOADS_ship_cldc_nobs>=5",  np.where(ico_nobs >= 5, ico_cf, np.nan),  X6_isc_n1, isc_m, t_isc_e1, t_isc_e2),
    ("ICOADS_ship_cldc_nobs>=10", np.where(ico_nobs >= 10, ico_cf, np.nan), X6_isc_n1, isc_m, t_isc_e1, t_isc_e2),
    ("ISCCP_total_cldamt",        isc_cldamt,                               X6_isc_n1, isc_m, t_isc_e1, t_isc_e2),
    ("ISCCP_low_unobsc_VISIR",    isc_low_unobsc,                           X6_isc_n1, isc_m, t_isc_e1, t_isc_e2),
    ("ISCCP_low_IR_only",         isc_ir_low,                               X6_isc_n1, isc_m, t_isc_e1, t_isc_e2),
    ("ESACCI_total_clt",          cci_clt,                                  X6_cci_n1, cm,    t_cci_e1, t_cci_e2),
    ("ESACCI_low_unobsc_680",     CF_680,                                   X6_cci_n1, cm,    t_cci_e1, t_cci_e2),
    ("ESACCI_low_unobsc_560",     CF_560,                                   X6_cci_n1, cm,    t_cci_e1, t_cci_e2),
]

for name, y_cf, Xraw, mos_s, m1, m2 in cf_series:
    out["icoads_vs_sat_cf"][name] = {}
    for rn in ["SEP_core", "SEP_wide", "NEP", "SEA", "Ext40", "Glob60"]:
        min_n = 18 if "ICOADS" in name else 24
        # Full-period pooled slope
        Xaf, yaf = prep_window(Xraw, y_cf, mos_s, np.ones(len(mos_s), dtype=bool))
        Af, bf, ncf, nof = panel_suff_stats(Xaf, yaf, REGIONS[rn], min_n=min_n)
        pt_full = float(np.linalg.solve(Af.sum(0), bf.sum(0))[1]) if nof > 50 else np.nan
        # Epoch diff
        pe = panel_epoch_diff(Xraw, y_cf, mos_s, m1, m2, REGIONS[rn], block_lens=(12,), B=2000, seed=90528, min_n=min_n)
        pe["beta_full"] = pt_full
        out["icoads_vs_sat_cf"][name][rn] = pe
    sc = out["icoads_vs_sat_cf"][name]["SEP_core"]
    sw = out["icoads_vs_sat_cf"][name]["SEP_wide"]
    e4 = out["icoads_vs_sat_cf"][name]["Ext40"]
    print(f"  {name:26s}: SEP_c {sc['beta_e1']:+.2f}->{sc['beta_e2']:+.2f} (z12={sc['by_bl']['bl=12']['z_score']:+.2f}) | "
          f"SEP_w {sw['beta_e1']:+.2f}->{sw['beta_e2']:+.2f} (z12={sw['by_bl']['bl=12']['z_score']:+.2f}, full={sw['beta_full']:+.2f}) | "
          f"E40 {e4['beta_e1']:+.2f}->{e4['beta_e2']:+.2f}", flush=True)

# Mean SEP_wide cloud cover rolling 10-yr comparison across ICOADS, ISCCP, ESA Cloud_cci
out["icoads_vs_sat_cf"]["sep_wide_mean_cf_rolling"] = {}
m_sw = REGIONS["SEP_wide"] & OCN
for y0 in [1984, 1988, 1992, 1996, 2000, 2004, 2007]:
    y1 = y0 + 9
    tm_i = (isc_y >= y0) & (isc_y <= y1)
    tm_c = (cy >= y0) & (cy <= y1)
    ico_ok = np.where(ico_nobs[tm_i] >= 5, ico_cf[tm_i], np.nan)
    out["icoads_vs_sat_cf"]["sep_wide_mean_cf_rolling"][f"{y0}_{y1}"] = {
        "icoads_cldc": float(np.nanmean(ico_ok[:, m_sw])),
        "icoads_mean_nobs": float(np.nanmean(ico_nobs[tm_i][:, m_sw])),
        "isccp_cldamt": float(np.nanmean(isc_cldamt[tm_i][:, m_sw])),
        "isccp_low_visir": float(np.nanmean(np.nansum(cf_isc[tm_i, 0], axis=1)[:, m_sw])),
        "isccp_low_ir": float(np.nanmean(isc_ir_low[tm_i][:, m_sw])),
        "esacci_clt": float(np.nanmean(cci_clt[tm_c][:, m_sw])),
        "esacci_low680": float(np.nanmean(np.nansum(cf_low3[tm_c, :, :2], axis=(1, 2))[:, m_sw])),
    }

# ----------------- 3. ISCCP-HGM Internal Satellite-Artifact Diagnostics -----------------
print("\n=== 3. ISCCP-HGM SATELLITE CONSTELLATION & ARTIFACT CONTROLS ===", flush=True)
satids = isc["satids"]  # (T, 12) U4
n_obs_isc = isc["n_obs"].astype(np.float64)
n_day_isc = isc["n_day"].astype(np.float64)

# Extract GOES satellites active each year
goes_by_year = {}
for yr in sorted(set(isc_y.tolist())):
    tm = isc_y == yr
    sats = sorted(set(s for s in satids[tm].ravel() if s.startswith("GOE")))
    goes_by_year[str(yr)] = {
        "goes_sats": sats,
        "sep_n_obs": float(np.nanmean(n_obs_isc[tm][:, m_sw])),
        "sep_n_day": float(np.nanmean(n_day_isc[tm][:, m_sw])),
        "sep_low_visir": float(np.nanmean(np.nansum(cf_isc[tm, 0], axis=1)[:, m_sw])),
        "sep_low_ir": float(np.nanmean(isc_ir_low[tm][:, m_sw])),
        "sep_cldamt": float(np.nanmean(isc_cldamt[tm][:, m_sw])),
    }
out["isccp_artifacts"]["goes_history_by_year"] = goes_by_year

# Identify GOES-East/West transitions and build R_net for ISCCP
PG, TG = [[0, 1], [2, 3], [4, 5, 6]], [[0, 1, 2], [3, 4], [5, 6]]
K_sw3 = np.zeros((12, 3, 3, 36)); K_lw3 = np.zeros((12, 3, 3, 36))
for li, pg in enumerate(PG):
    for ti, tg in enumerate(TG):
        K_sw3[:, li, ti, :] = SWk36[:, tg][:, :, pg].mean((1, 2))
        K_lw3[:, li, ti, :] = LWk36[:, tg][:, :, pg].mean((1, 2))

LR_3 = np.where(okF_isc[:, None], cf_isc[:, 0] / np.where(okF_isc[:, None], F_isc[:, None], 1.0), np.nan)
LR_3 = np.where(np.nansum(LR_3, axis=1)[:, None] <= 105.0, LR_3, np.nan)
dLR_3 = deseason(LR_3, isc_m)
dC_3 = dLR_3 * np.clip(Fbar_isc[isc_m - 1, None], 0.0, 1.0)
Rnet_isc = np.sum((K_sw3[isc_m - 1, 0, :, :, None] + K_lw3[isc_m - 1, 0, :, :, None]) * dC_3, axis=1)
Rnet_isc[np.any(~np.isfinite(dC_3), axis=1)] = np.nan

# Artifact-controlled regression: add n_obs, n_day, and piecewise GOES-era regimes
# GOES regimes in SEP: 1983-1988 (GOES-5/6/7), 1989-1994 (GOES-7 solo / MET3-XADC), 1995-2002 (GOES-8/9/10),
# 2003-2009 (GOES-10/11/12), 2010-2017 (GOES-11/12/13/15)
era_bounds = [(1983, 1988), (1989, 1994), (1995, 2002), (2003, 2009), (2010, 2017)]
# Piecewise-demeaned & detrended anomalies within each GOES regime
R_pw = np.full_like(Rnet_isc, np.nan)
X_pw = np.full_like(X6_isc_n1, np.nan)
for y0, y1 in era_bounds:
    em = (isc_y >= y0) & (isc_y <= y1)
    if y1 == 2002:
        em = (isc_y >= 1995) & t_isc_e1
    elif y0 == 2003:
        em = t_isc_e2 & (isc_y <= 2009)
    X_pw[em], R_pw[em] = prep_window(X6_isc_n1, Rnet_isc, isc_m, em, do_detrend=True)

# Also add n_day as explicit daytime-sampling control (n_obs is constant 8.0 after 2003 in SEP)
X7_nday = np.concatenate([X6_isc_n1, n_day_isc[:, None]], axis=1)

out["isccp_artifacts"]["artifact_controlled_epochs"] = {}
for rn in ["SEP_core", "SEP_wide", "Ext40", "Glob60"]:
    # Baseline
    b0 = panel_epoch_diff(X6_isc_n1, Rnet_isc, isc_m, t_isc_e1, t_isc_e2, REGIONS[rn], block_lens=(12,), B=2000, seed=91000)
    # Controlling for n_day
    b_nd = panel_epoch_diff(X7_nday, Rnet_isc, isc_m, t_isc_e1, t_isc_e2, REGIONS[rn], block_lens=(12,), B=2000, seed=92000)
    # Piecewise GOES-era deseason+detrend (removes any step/drift at GOES transitions!)
    A1p, b1p, _, _ = panel_suff_stats(X_pw[t_isc_e1], R_pw[t_isc_e1], REGIONS[rn])
    A2p, b2p, _, _ = panel_suff_stats(X_pw[t_isc_e2], R_pw[t_isc_e2], REGIONS[rn])
    pt1p = float(np.linalg.solve(A1p.sum(0), b1p.sum(0))[1])
    pt2p = float(np.linalg.solve(A2p.sum(0), b2p.sum(0))[1])
    # Bootstrap piecewise
    rng = np.random.default_rng(93000)
    i1 = boot_block_indices(A1p.shape[0], 12, 2000, rng)
    i2 = boot_block_indices(A2p.shape[0], 12, 2000, rng)
    d1p = np.empty(2000); d2p = np.empty(2000)
    for s0 in range(0, 2000, 500):
        s1 = min(s0 + 500, 2000)
        d1p[s0:s1] = np.linalg.solve(A1p[i1[s0:s1]].sum(1), b1p[i1[s0:s1]].sum(1)[..., None])[:, 1, 0]
        d2p[s0:s1] = np.linalg.solve(A2p[i2[s0:s1]].sum(1), b2p[i2[s0:s1]].sum(1)[..., None])[:, 1, 0]
    sep = float((d2p - d1p).std(ddof=1))
    zp = (pt2p - pt1p) / sep
    out["isccp_artifacts"]["artifact_controlled_epochs"][rn] = {
        "baseline_e1": b0["beta_e1"], "baseline_e2": b0["beta_e2"], "baseline_z12": b0["by_bl"]["bl=12"]["z_score"],
        "ctrl_nday_e1": b_nd["beta_e1"], "ctrl_nday_e2": b_nd["beta_e2"], "ctrl_nday_z12": b_nd["by_bl"]["bl=12"]["z_score"],
        "piecewise_goes_e1": pt1p, "piecewise_goes_e2": pt2p, "piecewise_goes_delta": pt2p - pt1p, "piecewise_goes_z12": float(zp),
    }
    e = out["isccp_artifacts"]["artifact_controlled_epochs"][rn]
    print(f"  ISCCP-Art {rn:8s}: base {e['baseline_e1']:+.3f}->{e['baseline_e2']:+.3f} (z={e['baseline_z12']:+.2f}) | "
          f"+n_day {e['ctrl_nday_e1']:+.3f}->{e['ctrl_nday_e2']:+.3f} (z={e['ctrl_nday_z12']:+.2f}) | "
          f"GOES-pw {e['piecewise_goes_e1']:+.3f}->{e['piecewise_goes_e2']:+.3f} (z={e['piecewise_goes_z12']:+.2f})", flush=True)

# Also compute per-GOES-era SEP slope!
out["isccp_artifacts"]["per_goes_era_sep"] = {}
for y0, y1 in era_bounds:
    em = (isc_y >= y0) & (isc_y <= y1)
    if y1 == 2002: em = (isc_y >= 1995) & t_isc_e1
    elif y0 == 2003: em = t_isc_e2 & (isc_y <= 2009)
    Xa, yn = prep_window(X6_isc_n1, Rnet_isc, isc_m, em)
    bm = fit_grid_map(Xa, yn, REGIONS["SEP_wide"], min_n=24)
    out["isccp_artifacts"]["per_goes_era_sep"][f"{y0}_{y1}"] = {
        "n_months": int(em.sum()),
        "SEP_core": area_mean(bm, REGIONS["SEP_core"])[0],
        "SEP_wide": area_mean(bm, REGIONS["SEP_wide"])[0],
    }
    print(f"  GOES era {y0}-{y1} (n={em.sum()}): SEP_c={out['isccp_artifacts']['per_goes_era_sep'][f'{y0}_{y1}']['SEP_core']:+.3f}, "
          f"SEP_w={out['isccp_artifacts']['per_goes_era_sep'][f'{y0}_{y1}']['SEP_wide']:+.3f}", flush=True)

# ISCCP 680-hPa boundary migration audit: Low (>680), Mid (440-680), Low+Mid (>440), and Total
K_net3 = K_sw3 + K_lw3
U_h = np.nansum(cf_isc[:, 2], axis=1) / 100.0
U_h[np.all(~np.isfinite(cf_isc[:, 2]), axis=1)] = np.nan
F_h = 1.0 - U_h
okFh = (F_h >= 0.10) & np.isfinite(F_h)
LR_lm = np.where(okFh[:, None, None], cf_isc[:, :2] / np.where(okFh[:, None, None], F_h[:, None, None], 1.0), np.nan)
dLR_lm = deseason(LR_lm, isc_m)
Fbar_h = np.zeros((12, 36, 72))
for m in range(1, 13):
    Fbar_h[m - 1] = np.nanmean(np.where(okFh[isc_m == m], F_h[isc_m == m], np.nan), axis=0)
Fbar_h = np.clip(Fbar_h, 0.0, 1.0)
R_mid_only = np.sum(K_net3[isc_m - 1, 1, :, :, None] * dLR_lm[:, 1] * Fbar_h[isc_m - 1, None], axis=1)
R_lowmid = np.sum(K_net3[isc_m - 1, :2, :, :, None] * dLR_lm * Fbar_h[isc_m - 1, None, None], axis=(1, 2))
R_all_isc = np.sum(K_net3[isc_m - 1, :, :, :, None] * deseason(cf_isc, isc_m), axis=(1, 2))
out["isccp_artifacts"]["ctp_boundary_migration"] = {}
for label, y_r in [("R_low_680", Rnet_isc), ("R_mid_440_680", R_mid_only), ("R_lowmid_440", R_lowmid), ("R_total_all", R_all_isc)]:
    out["isccp_artifacts"]["ctp_boundary_migration"][label] = {}
    for rn in ["SEP_core", "SEP_wide", "Ext40", "Glob60"]:
        Xa0, y0a = prep_window(X6_isc_n1, y_r, isc_m, np.ones(len(isc_y), bool))
        Xa1, y1a = prep_window(X6_isc_n1, y_r, isc_m, t_isc_e1)
        Xa2, y2a = prep_window(X6_isc_n1, y_r, isc_m, t_isc_e2)
        b0 = area_mean(fit_grid_map(Xa0, y0a, REGIONS[rn]), REGIONS[rn])[0]
        b1 = area_mean(fit_grid_map(Xa1, y1a, REGIONS[rn]), REGIONS[rn])[0]
        b2 = area_mean(fit_grid_map(Xa2, y2a, REGIONS[rn]), REGIONS[rn])[0]
        out["isccp_artifacts"]["ctp_boundary_migration"][label][rn] = {"full": b0, "e1_83_02": b1, "e2_02_17": b2, "diff": b2 - b1}

# Annual SEP_core low, mid, high fractions (diagnosing 1991-92 and 2010-15 CTP jumps)
m_sc = REGIONS["SEP_core"] & OCN
low_s = np.nansum(cf_isc[:, 0], axis=1)
mid_s = np.nansum(cf_isc[:, 1], axis=1)
hig_s = np.nansum(cf_isc[:, 2], axis=1)
out["isccp_artifacts"]["sep_core_annual_levels"] = {
    str(yr): {
        "low_gt680": float(np.nanmean(low_s[isc_y == yr][:, m_sc])),
        "mid_440_680": float(np.nanmean(mid_s[isc_y == yr][:, m_sc])),
        "high_lt440": float(np.nanmean(hig_s[isc_y == yr][:, m_sc])),
        "low_plus_mid": float(np.nanmean((low_s + mid_s)[isc_y == yr][:, m_sc])),
        "ir_low": float(np.nanmean(isc_ir_low[isc_y == yr][:, m_sc])),
        "icoads_cldc": float(np.nanmean(np.where(ico_nobs[isc_y == yr] >= 5, ico_cf[isc_y == yr], np.nan)[:, m_sc])),
    }
    for yr in sorted(set(isc_y.tolist()))
}

# ----------------- 4. Scott/Myers Same-Epoch vs Cross-Epoch Spread Audit -----------------
myr = json.load(open(os.path.join(_OUT, "myers_summary.json")))
for rn_key, rn_lbl in [
    ("SEP_core_10_30S_70_100W", "SEP_core"),
    ("SEP_wide_10_30S_70_110W", "SEP_wide"),
    ("NEP_15_35N_120_145W", "NEP"),
    ("SEA_10_30S_10W_15E", "SEA"),
    ("Tropics_30S_30N", "Trop30"),
    ("ExtTropics_40S_40N", "Ext40"),
    ("NearGlobal_60S_60N", "Glob60"),
]:
    r = myr["regions"][rn_key]
    c = r["CERES-FBCT"]["total"]["mean"]
    m = r["MODIS"]["total"]["mean"]
    i = r["ISCCP-H"]["total"]["mean"]
    p = r["PATMOS-x"]["total"]["mean"]
    out["myers_spread_audit"][rn_lbl] = {
        "CERES_FBCT": c, "MODIS": m, "ISCCP_H": i, "PATMOS_x": p,
        "same_epoch_modern_diff_MODIS_minus_CERES": m - c,
        "same_epoch_legacy_diff_ISCCP_minus_PATMOS": i - p,
        "cross_epoch_diff_CERES_minus_ISCCP": c - i,
        "cross_epoch_mean_modern_minus_legacy": 0.5 * (c + m) - 0.5 * (i + p),
    }

with open(OUT_PATH, "w") as f:
    json.dump(out, f, indent=2)
print(f"\nSaved {OUT_PATH}", flush=True)

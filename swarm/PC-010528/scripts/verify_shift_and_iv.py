#!/usr/bin/env python3
"""Formal statistical verification for PC-010528:
  1. Significance of the ISCCP-HGM 1983-2002 vs 2002-2017 epoch shift across
     regions (SEP_core, SEP_wide, NEP, SEA, Trop30, Ext40, Glob60) using:
     (a) whole-region moving-block bootstrap of the epoch difference
         (bl = 1, 3, 6, 12, 24, 36 mo; B = 4000) for both pooled panel FE
         and per-cell area-weighted OLS (both NCEP-1 and NCEP-2);
     (b) Driscoll-Kraay HAC Wald test for the epoch x EIS interaction
         (lags 0, 3, 6, 12, 24 mo);
     (c) sensitivity to removing 1997-98 El Nino, 1991-93 Pinatubo, all
         strong ENSO months (|Nino3.4| > 1.5 K), and scanning split years
         (1992..2007).
  2. Moving-block bootstrap SEs for multi-reanalysis 2SLS/IV (NCEP-1 <- NCEP-2)
     and COBE2-instrumented SST check (bl = 12, 24 mo; B = 2000).
  3. Block-bootstrap SE convergence through B = 4000 and bl = 36, 48 mo.
  4. SEP theta_700 trend (for direct comparison with Seo et al. 2026),
     Wood & Bretherton (2006) EIS identity audit, and dataset orientation QC.

Writes outputs/pc010528_shift_and_iv.json.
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
OUT_PATH = os.path.join(_OUT, "pc010528_shift_and_iv.json")

re = np.load(os.path.join(_DATA, "reanalysis_sst_5deg.npz"))
isc = np.load(os.path.join(_DATA, "isccp_hgm_5deg.npz"))
aot_d = np.load(os.path.join(_DATA, "avhrr_aot_5deg.npz"))
nd_d = np.load(os.path.join(_DATA, "modis_nd_5deg.npz"))

lat = re["lat"].astype(np.float64)
lon = re["lon"].astype(np.float64)
LAT2, LON2 = np.meshgrid(lat, lon, indexing="ij")
W2 = np.cos(np.deg2rad(LAT2))
ocean_frac = re["ocean_frac"].astype(np.float64)
OCN = ocean_frac >= 0.8

years = isc["years"].astype(np.int32)
months = isc["months"].astype(np.int32)
T = len(years)
ym_re = {(int(y), int(m)): i for i, (y, m) in enumerate(zip(re["years"], re["months"]))}
re_idx = np.array([ym_re[(int(y), int(m))] for y, m in zip(years, months)])

# Zelinka 3x3 kernels (albcs = 0.06, exact match to analyze_pc010528.py)
with h5py.File(os.path.join(_DATA, "obs_cloud_kernels4.nc"), "r") as f:
    k_lat = np.array(f["lat"][:], dtype=np.float64)
    SWk_raw = np.array(f["SWkernel"][:], dtype=np.float64)
    LWk_raw = np.array(f["LWkernel"][:], dtype=np.float64)

SWk_a = (1.0 - 0.06 / 0.5) * SWk_raw[..., 0] + (0.06 / 0.5) * SWk_raw[..., 1]
wk = np.cos(np.deg2rad(k_lat)).reshape(36, 2)
SWk36 = (SWk_a.reshape(12, 7, 7, 36, 2) * wk).sum(-1) / wk.sum(-1)
LWk36 = (LWk_raw.reshape(12, 7, 7, 36, 2) * wk).sum(-1) / wk.sum(-1)
PG, TG = [[0, 1], [2, 3], [4, 5, 6]], [[0, 1, 2], [3, 4], [5, 6]]
K_sw = np.zeros((12, 3, 3, 36))
K_lw = np.zeros((12, 3, 3, 36))
for li, pg in enumerate(PG):
    for ti, tg in enumerate(TG):
        K_sw[:, li, ti, :] = SWk36[:, tg][:, :, pg].mean((1, 2))
        K_lw[:, li, ti, :] = LWk36[:, tg][:, :, pg].mean((1, 2))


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


def build_Rnet(cf, mos):
    mi = mos - 1
    U = np.nansum(cf[:, 1:], axis=(1, 2)) / 100.0
    U[np.all(~np.isfinite(cf[:, 1:]), axis=(1, 2))] = np.nan
    F = 1.0 - U
    okF = (F >= 0.10) & np.isfinite(F)
    LR = np.where(okF[:, None], cf[:, 0] / np.where(okF[:, None], F[:, None], 1.0), np.nan)
    LR = np.where(np.nansum(LR, axis=1)[:, None] <= 105.0, LR, np.nan)
    dLR = deseason(LR, mos)
    F_bar = np.zeros((12, 36, 72))
    for m in range(1, 13):
        sm = mos == m
        if np.any(sm):
            F_bar[m - 1] = np.nanmean(np.where(okF[sm], F[sm], np.nan), axis=0)
    F_bar = np.clip(F_bar, 0.0, 1.0)
    dC = dLR * F_bar[mi, None]
    Rsw = np.sum(K_sw[mi, 0, :, :, None] * dC, axis=1)
    Rlw = np.sum(K_lw[mi, 0, :, :, None] * dC, axis=1)
    bad = np.any(~np.isfinite(dC), axis=1)
    Rnet = Rsw + Rlw
    Rnet[bad] = np.nan
    return Rnet


def prep_window(X_raw, y_raw, tmask):
    Xs = X_raw[tmask]
    ys = y_raw[tmask]
    mos = months[tmask]
    Xa = detrend(deseason(Xs, mos))
    ya = detrend(deseason(ys, mos))
    return Xa, ya


cf = isc["cf_3x3"].astype(np.float64)
R_net = build_Rnet(cf, months)

X6_n1 = np.stack([re[k][re_idx].astype(np.float64) for k in
                  ["sst_ersst", "ncep1_eis", "ncep1_tadv", "ncep1_rh700", "ncep1_omega700", "ncep1_ws"]], axis=1)
X6_n2 = np.stack([re[k][re_idx].astype(np.float64) for k in
                  ["sst_ersst", "ncep2_eis", "ncep2_tadv", "ncep2_rh700", "ncep2_omega700", "ncep2_ws"]], axis=1)
X6_n2_cobe2 = np.stack([re[k][re_idx].astype(np.float64) for k in
                        ["sst_cobe2", "ncep2_eis", "ncep2_tadv", "ncep2_rh700", "ncep2_omega700", "ncep2_ws"]], axis=1)

REGIONS = {
    "SEP_core": (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -100) & (LON2 <= -70),
    "SEP_wide": (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -110) & (LON2 <= -70),
    "NEP":      (LAT2 >= 15)  & (LAT2 <= 35)  & (LON2 >= -145) & (LON2 <= -120),
    "SEA":      (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -10)  & (LON2 <= 15),
    "Trop30":   np.abs(LAT2) <= 30,
    "Ext40":    np.abs(LAT2) <= 40,
    "Glob60":   np.abs(LAT2) <= 60,
}

t_e1 = (years < 2002) | ((years == 2002) & (months <= 6))
t_e2 = (years > 2002) | ((years == 2002) & (months >= 7))


def norm_p_two_sided(z):
    return float(math.erfc(abs(z) / math.sqrt(2.0)))


def panel_suff_stats(Xa, ya, mask):
    """Per-month sufficient statistics for pooled weighted panel FE."""
    ii, jj = np.where(mask & OCN)
    Tm, K = Xa.shape[0], Xa.shape[1]
    XtX_t = np.zeros((Tm, K, K))
    Xty_t = np.zeros((Tm, K))
    for i, j in zip(ii, jj):
        y = ya[:, i, j]
        X = Xa[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
        if ok.sum() < 24:
            continue
        w = W2[i, j]
        ts = np.where(ok)[0]
        Xo = X[ok]
        yo = y[ok]
        XtX_t[ts] += w * (Xo[:, :, None] * Xo[:, None, :])
        Xty_t[ts] += w * (Xo * yo[:, None])
    return XtX_t, Xty_t


def cell_suff_stats(Xa, ya, mask):
    """Per-cell, per-month sufficient statistics for exact area-weighted cell-mean OLS."""
    ii, jj = np.where(mask & OCN)
    Tm, K = Xa.shape[0], Xa.shape[1]
    cells = []
    for i, j in zip(ii, jj):
        y = ya[:, i, j]
        X = Xa[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
        if ok.sum() < 36:
            continue
        XtX_t = np.zeros((Tm, K, K))
        Xty_t = np.zeros((Tm, K))
        ts = np.where(ok)[0]
        Xo = X[ok]
        yo = y[ok]
        XtX_t[ts] = Xo[:, :, None] * Xo[:, None, :]
        Xty_t[ts] = Xo * yo[:, None]
        cells.append((W2[i, j], XtX_t, Xty_t))
    ws = np.array([c[0] for c in cells])
    XtX_all = np.stack([c[1] for c in cells], axis=0)  # (C, Tm, K, K)
    Xty_all = np.stack([c[2] for c in cells], axis=0)  # (C, Tm, K)
    return ws, XtX_all, Xty_all


def boot_block_indices(Tm, bl, B, rng):
    n_blocks = int(math.ceil(Tm / bl))
    max_start = Tm - bl + 1
    out = np.empty((B, Tm), dtype=np.int32)
    for b in range(B):
        starts = rng.integers(0, max_start, size=n_blocks)
        idx = np.concatenate([np.arange(s, s + bl) for s in starts])[:Tm]
        out[b] = idx
    return out


def panel_epoch_diff_boot(X_raw, y_raw, m1, m2, reg_mask, block_lens=(1, 3, 6, 12, 24, 36), B=4000, seed=10528):
    X1, y1 = prep_window(X_raw, y_raw, m1)
    X2, y2 = prep_window(X_raw, y_raw, m2)
    A1, b1 = panel_suff_stats(X1, y1, reg_mask)
    A2, b2 = panel_suff_stats(X2, y2, reg_mask)
    pt1 = float(np.linalg.solve(A1.sum(0), b1.sum(0))[1])
    pt2 = float(np.linalg.solve(A2.sum(0), b2.sum(0))[1])
    delta = pt2 - pt1
    res = {"beta_e1": pt1, "beta_e2": pt2, "delta": delta, "by_block_len": {}}
    T1, T2 = A1.shape[0], A2.shape[0]
    for bl in block_lens:
        rng = np.random.default_rng(seed + bl)
        idx1 = boot_block_indices(T1, bl, B, rng)
        idx2 = boot_block_indices(T2, bl, B, rng)
        d1 = np.empty(B)
        d2 = np.empty(B)
        for s0 in range(0, B, 500):
            s1 = min(s0 + 500, B)
            d1[s0:s1] = np.linalg.solve(A1[idx1[s0:s1]].sum(1), b1[idx1[s0:s1]].sum(1)[..., None])[:, 1, 0]
            d2[s0:s1] = np.linalg.solve(A2[idx2[s0:s1]].sum(1), b2[idx2[s0:s1]].sum(1)[..., None])[:, 1, 0]
        diffs = d2 - d1
        se = float(diffs.std(ddof=1))
        z = float(delta / se) if se > 0 else np.nan
        p_emp = float(2.0 * min(np.mean(diffs >= 0.0), np.mean(diffs <= 0.0)))
        lo, hi = [float(x) for x in np.percentile(diffs, [2.5, 97.5])]
        res["by_block_len"][f"bl={bl}"] = {
            "se_e1": float(d1.std(ddof=1)),
            "se_e2": float(d2.std(ddof=1)),
            "se_diff": se,
            "z_score": z,
            "p_norm": norm_p_two_sided(z),
            "p_emp": p_emp,
            "ci95": [lo, hi],
            "B": B,
        }
    return res


def cellmean_epoch_diff_boot(X_raw, y_raw, m1, m2, reg_mask, block_lens=(1, 6, 12, 24), B=2000, seed=20528):
    X1, y1 = prep_window(X_raw, y_raw, m1)
    X2, y2 = prep_window(X_raw, y_raw, m2)
    w1, A1, b1 = cell_suff_stats(X1, y1, reg_mask)
    w2, A2, b2 = cell_suff_stats(X2, y2, reg_mask)
    # Exact point estimate (area-weighted cell mean)
    pt1 = float(np.sum(w1 * np.linalg.solve(A1.sum(1), b1.sum(1)[..., None])[:, 1, 0]) / w1.sum())
    pt2 = float(np.sum(w2 * np.linalg.solve(A2.sum(1), b2.sum(1)[..., None])[:, 1, 0]) / w2.sum())
    delta = pt2 - pt1
    res = {"beta_e1": pt1, "beta_e2": pt2, "delta": delta, "n_cells_e1": int(len(w1)), "n_cells_e2": int(len(w2)), "by_block_len": {}}
    T1, T2 = A1.shape[1], A2.shape[1]
    w1n = w1 / w1.sum()
    w2n = w2 / w2.sum()
    for bl in block_lens:
        rng = np.random.default_rng(seed + bl)
        idx1 = boot_block_indices(T1, bl, B, rng)
        idx2 = boot_block_indices(T2, bl, B, rng)
        d1 = np.empty(B)
        d2 = np.empty(B)
        for s0 in range(0, B, 100):
            s1 = min(s0 + 100, B)
            S1 = A1[:, idx1[s0:s1]].sum(2).transpose(1, 0, 2, 3)  # (bs, C, K, K)
            r1 = b1[:, idx1[s0:s1]].sum(2).transpose(1, 0, 2)     # (bs, C, K)
            d1[s0:s1] = np.linalg.solve(S1, r1[..., None])[:, :, 1, 0] @ w1n
            S2 = A2[:, idx2[s0:s1]].sum(2).transpose(1, 0, 2, 3)
            r2 = b2[:, idx2[s0:s1]].sum(2).transpose(1, 0, 2)
            d2[s0:s1] = np.linalg.solve(S2, r2[..., None])[:, :, 1, 0] @ w2n
        diffs = d2 - d1
        se = float(diffs.std(ddof=1))
        z = float(delta / se) if se > 0 else np.nan
        p_emp = float(2.0 * min(np.mean(diffs >= 0.0), np.mean(diffs <= 0.0)))
        lo, hi = [float(x) for x in np.percentile(diffs, [2.5, 97.5])]
        res["by_block_len"][f"bl={bl}"] = {
            "se_e1": float(d1.std(ddof=1)),
            "se_e2": float(d2.std(ddof=1)),
            "se_diff": se,
            "z_score": z,
            "p_norm": norm_p_two_sided(z),
            "p_emp": p_emp,
            "ci95": [lo, hi],
            "B": B,
        }
    return res


def dk_hac_epoch_wald(X_raw, y_raw, m1, m2, reg_mask, lags=(0, 3, 6, 12, 24)):
    """Driscoll-Kraay HAC Wald test for the epoch difference (separate epoch slopes)."""
    X1, y1 = prep_window(X_raw, y_raw, m1)
    X2, y2 = prep_window(X_raw, y_raw, m2)
    def fit_epoch_dk(Xa, ya):
        ii, jj = np.where(reg_mask & OCN)
        Tm, K = Xa.shape[0], Xa.shape[1]
        Xs, ys, ts, ws = [], [], [], []
        for i, j in zip(ii, jj):
            y = ya[:, i, j]; X = Xa[:, :, i, j]
            ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
            if ok.sum() < 24: continue
            Xs.append(X[ok]); ys.append(y[ok]); ts.append(np.where(ok)[0]); ws.append(np.full(ok.sum(), W2[i, j]))
        Xa_p = np.vstack(Xs); ya_p = np.concatenate(ys); t_p = np.concatenate(ts); w_p = np.concatenate(ws)
        sw = np.sqrt(w_p)
        XtX_inv = np.linalg.inv((Xa_p * sw[:, None]).T @ (Xa_p * sw[:, None]))
        beta = XtX_inv @ ((Xa_p * sw[:, None]).T @ (ya_p * sw))
        resid = ya_p - Xa_p @ beta
        S_t = np.zeros((Tm, K))
        np.add.at(S_t, t_p, (w_p[:, None] * Xa_p) * resid[:, None])
        vars_by_L = {}
        for L in lags:
            om = S_t.T @ S_t
            for lg in range(1, L + 1):
                wt = 1.0 - lg / (L + 1.0)
                G = S_t[lg:].T @ S_t[:-lg]
                om += wt * (G + G.T)
            V = XtX_inv @ om @ XtX_inv
            vars_by_L[L] = float(max(V[1, 1], 0.0))
        return float(beta[1]), vars_by_L

    b1, v1 = fit_epoch_dk(X1, y1)
    b2, v2 = fit_epoch_dk(X2, y2)
    delta = b2 - b1
    out = {"beta_e1": b1, "beta_e2": b2, "delta": delta, "by_lag": {}}
    for L in lags:
        se = math.sqrt(v1[L] + v2[L])
        z = delta / se if se > 0 else np.nan
        out["by_lag"][f"L={L}"] = {"se_diff": se, "z_score": z, "p_norm": norm_p_two_sided(z)}
    return out


def fit_cellmean_point(X_raw, y_raw, tmask, reg_mask):
    Xa, ya = prep_window(X_raw, y_raw, tmask)
    ii, jj = np.where(reg_mask & OCN)
    vals, ws = [], []
    for i, j in zip(ii, jj):
        y = ya[:, i, j]; X = Xa[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
        if ok.sum() < 36: continue
        yo = y[ok] - y[ok].mean(); Xo = X[ok] - X[ok].mean(0, keepdims=True)
        if np.linalg.cond(Xo.T @ Xo) > 1e10: continue
        b = np.linalg.solve(Xo.T @ Xo, Xo.T @ yo)
        vals.append(b[1]); ws.append(W2[i, j])
    ws = np.array(ws)
    return float((ws * np.array(vals)).sum() / ws.sum()) if len(ws) else np.nan


out = {}

print("=== 1. EPOCH SHIFT SIGNIFICANCE (1983-07..2002-06 vs 2002-07..2017-06) ===", flush=True)
out["epoch_shift_panel_ncep1"] = {}
out["epoch_shift_panel_ncep2"] = {}
out["epoch_shift_cellmean_ncep1"] = {}
out["epoch_shift_dk_hac_ncep1"] = {}

for rn in ["SEP_core", "SEP_wide", "NEP", "SEA", "Trop30", "Ext40", "Glob60"]:
    p1 = panel_epoch_diff_boot(X6_n1, R_net, t_e1, t_e2, REGIONS[rn], block_lens=(1, 3, 6, 12, 24, 36), B=4000, seed=10528)
    out["epoch_shift_panel_ncep1"][rn] = p1
    dk = dk_hac_epoch_wald(X6_n1, R_net, t_e1, t_e2, REGIONS[rn])
    out["epoch_shift_dk_hac_ncep1"][rn] = dk
    print(f"  Panel N1 {rn:8s}: {p1['beta_e1']:+.3f} -> {p1['beta_e2']:+.3f} (d={p1['delta']:+.3f}) | "
          f"z(bl=1,6,12,24,36)=({p1['by_block_len']['bl=1']['z_score']:+.2f}, "
          f"{p1['by_block_len']['bl=6']['z_score']:+.2f}, {p1['by_block_len']['bl=12']['z_score']:+.2f}, "
          f"{p1['by_block_len']['bl=24']['z_score']:+.2f}, {p1['by_block_len']['bl=36']['z_score']:+.2f}) | "
          f"DK z(L=12)={dk['by_lag']['L=12']['z_score']:+.2f}", flush=True)

for rn in ["SEP_core", "SEP_wide", "NEP", "SEA"]:
    c1 = cellmean_epoch_diff_boot(X6_n1, R_net, t_e1, t_e2, REGIONS[rn], block_lens=(1, 6, 12, 24), B=2000, seed=20528)
    out["epoch_shift_cellmean_ncep1"][rn] = c1
    p2 = panel_epoch_diff_boot(X6_n2, R_net, t_e1, t_e2, REGIONS[rn], block_lens=(1, 6, 12, 24), B=2000, seed=30528)
    out["epoch_shift_panel_ncep2"][rn] = p2
    print(f"  Cell  N1 {rn:8s}: {c1['beta_e1']:+.3f} -> {c1['beta_e2']:+.3f} (d={c1['delta']:+.3f}) | "
          f"z(bl=1,6,12,24)=({c1['by_block_len']['bl=1']['z_score']:+.2f}, "
          f"{c1['by_block_len']['bl=6']['z_score']:+.2f}, {c1['by_block_len']['bl=12']['z_score']:+.2f}, "
          f"{c1['by_block_len']['bl=24']['z_score']:+.2f})", flush=True)
    print(f"  Panel N2 {rn:8s}: {p2['beta_e1']:+.3f} -> {p2['beta_e2']:+.3f} (d={p2['delta']:+.3f}) | "
          f"z(bl=12)={p2['by_block_len']['bl=12']['z_score']:+.2f}", flush=True)

print("\n=== 2. EVENT EXCLUSIONS & SPLIT-YEAR SCAN (SEP_core & SEP_wide) ===", flush=True)
# Compute Nino3.4 index from ERSSTv5 (5S-5N, 170W-120W)
m_n34 = (np.abs(LAT2) <= 5.0) & (LON2 >= -170.0) & (LON2 <= -120.0) & OCN
sst_full = re["sst_ersst"][re_idx].astype(np.float64)
sst_anom = deseason(sst_full, months)
nino34 = np.array([(W2[m_n34] * sst_anom[t][m_n34]).sum() / W2[m_n34].sum() for t in range(T)])

excl_masks = {
    "baseline": np.ones(T, dtype=bool),
    "no_1997_98_ElNino": ~(((years == 1997) & (months >= 5)) | ((years == 1998) & (months <= 6))),
    "no_Pinatubo_91_93": ~(((years == 1991) & (months >= 6)) | (years == 1992) | (years == 1993)),
    "no_Pinatubo_and_97_98": ~(((years == 1991) & (months >= 6)) | (years == 1992) | (years == 1993) |
                               ((years == 1997) & (months >= 5)) | ((years == 1998) & (months <= 6))),
    "no_strong_ENSO_1.5K": np.abs(nino34) <= 1.5,
    "no_mod_ENSO_1.0K": np.abs(nino34) <= 1.0,
}
out["event_exclusions"] = {}
for ename, em in excl_masks.items():
    out["event_exclusions"][ename] = {}
    for rn in ["SEP_core", "SEP_wide"]:
        b1 = fit_cellmean_point(X6_n1, R_net, t_e1 & em, REGIONS[rn])
        b2 = fit_cellmean_point(X6_n1, R_net, t_e2 & em, REGIONS[rn])
        p_res = panel_epoch_diff_boot(X6_n1, R_net, t_e1 & em, t_e2 & em, REGIONS[rn], block_lens=(12,), B=2000, seed=40528)
        out["event_exclusions"][ename][rn] = {
            "cell_e1": b1, "cell_e2": b2, "cell_delta": b2 - b1,
            "panel_e1": p_res["beta_e1"], "panel_e2": p_res["beta_e2"], "panel_delta": p_res["delta"],
            "panel_z_bl12": p_res["by_block_len"]["bl=12"]["z_score"],
            "n_months_e1": int((t_e1 & em).sum()), "n_months_e2": int((t_e2 & em).sum()),
        }
    e_c = out["event_exclusions"][ename]["SEP_core"]
    e_w = out["event_exclusions"][ename]["SEP_wide"]
    print(f"  {ename:22s}: SEP_c {e_c['cell_e1']:+.3f}->{e_c['cell_e2']:+.3f} (z12={e_c['panel_z_bl12']:+.2f}) | "
          f"SEP_w {e_w['cell_e1']:+.3f}->{e_w['cell_e2']:+.3f} (z12={e_w['panel_z_bl12']:+.2f})", flush=True)

# Split-year scan (1992..2007) + sub-epoch breakdown (1983-1993, 1994-2002, 2002-2017)
out["split_year_scan"] = {}
for sy in range(1992, 2008):
    m1 = (years < sy) | ((years == sy) & (months <= 6))
    m2 = ~m1
    out["split_year_scan"][str(sy)] = {
        rn: {"e1": fit_cellmean_point(X6_n1, R_net, m1, REGIONS[rn]),
             "e2": fit_cellmean_point(X6_n1, R_net, m2, REGIONS[rn])}
        for rn in ["SEP_core", "SEP_wide"]
    }

sub_epochs = {
    "1983_07_to_1993_12": (years <= 1993),
    "1994_01_to_2002_06": (years >= 1994) & t_e1,
    "1983_07_to_2002_06_full": t_e1,
    "1983_07_to_2002_06_no_detrend": t_e1,
    "2002_07_to_2017_06": t_e2,
    "2002_07_to_2011_12": t_e2 & (years <= 2011),
    "2010_01_to_2017_06": (years >= 2010),
}
out["sub_epochs_sep"] = {}
for sname, sm in sub_epochs.items():
    if "no_detrend" in sname:
        Xs = deseason(X6_n1[sm], months[sm])
        ys = deseason(R_net[sm], months[sm])
        vals_out = {}
        for rn in ["SEP_core", "SEP_wide"]:
            ii, jj = np.where(REGIONS[rn] & OCN)
            vs, ws = [], []
            for i, j in zip(ii, jj):
                y = ys[:, i, j]; X = Xs[:, :, i, j]
                ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
                if ok.sum() < 36: continue
                b = np.linalg.solve(X[ok].T @ X[ok], X[ok].T @ y[ok])
                vs.append(b[1]); ws.append(W2[i, j])
            ws = np.array(ws)
            vals_out[rn] = float((ws * np.array(vs)).sum() / ws.sum())
        out["sub_epochs_sep"][sname] = vals_out
    else:
        out["sub_epochs_sep"][sname] = {
            rn: fit_cellmean_point(X6_n1, R_net, sm, REGIONS[rn]) for rn in ["SEP_core", "SEP_wide"]
        }
    print(f"  Sub-epoch {sname:30s}: SEP_c={out['sub_epochs_sep'][sname]['SEP_core']:+.3f}, "
          f"SEP_w={out['sub_epochs_sep'][sname]['SEP_wide']:+.3f}", flush=True)

print("\n=== 3. 2SLS/IV BLOCK-BOOTSTRAP SEs & COBE2-SST INSTRUMENT ===", flush=True)
t_full = np.ones(T, dtype=bool)
Xa_n1, ya_f = prep_window(X6_n1, R_net, t_full)
Xa_n2, _ = prep_window(X6_n2, R_net, t_full)
Xa_n2_c2, _ = prep_window(X6_n2_cobe2, R_net, t_full)


def iv_suff_stats(X_end, Z_ins, ya, reg_mask):
    ii, jj = np.where(reg_mask & OCN)
    Tm, K = X_end.shape[0], X_end.shape[1]
    ZtX_t = np.zeros((Tm, K, K))
    Zty_t = np.zeros((Tm, K))
    for i, j in zip(ii, jj):
        y = ya[:, i, j]; x = X_end[:, :, i, j]; z = Z_ins[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(x), axis=1) & np.all(np.isfinite(z), axis=1)
        if ok.sum() < 24: continue
        w = W2[i, j]
        ts = np.where(ok)[0]
        ZtX_t[ts] += w * (z[ok, :, None] * x[ok, None, :])
        Zty_t[ts] += w * (z[ok] * y[ok, None])
    return ZtX_t, Zty_t


out["iv_block_bootstrap"] = {}
for rn in ["SEP_core", "SEP_wide", "Trop30", "Ext40", "Glob60"]:
    ZtX, Zty = iv_suff_stats(Xa_n1, Xa_n2, ya_f, REGIONS[rn])
    pt = float(np.linalg.solve(ZtX.sum(0), Zty.sum(0))[1])
    ZtX_c2, Zty_c2 = iv_suff_stats(Xa_n1, Xa_n2_c2, ya_f, REGIONS[rn])
    pt_c2 = float(np.linalg.solve(ZtX_c2.sum(0), Zty_c2.sum(0))[1])
    entry = {"n1_iv_by_n2_ersst": pt, "n1_iv_by_n2_cobe2": pt_c2, "se_by_bl": {}}
    for bl in [12, 24]:
        rng = np.random.default_rng(50528 + bl)
        idxs = boot_block_indices(T, bl, 2000, rng)
        draws = np.empty(2000); draws_c2 = np.empty(2000)
        for s0 in range(0, 2000, 500):
            s1 = min(s0 + 500, 2000)
            draws[s0:s1] = np.linalg.solve(ZtX[idxs[s0:s1]].sum(1), Zty[idxs[s0:s1]].sum(1)[..., None])[:, 1, 0]
            draws_c2[s0:s1] = np.linalg.solve(ZtX_c2[idxs[s0:s1]].sum(1), Zty_c2[idxs[s0:s1]].sum(1)[..., None])[:, 1, 0]
        entry["se_by_bl"][f"bl={bl}"] = {
            "se_ersst": float(draws.std(ddof=1)),
            "ci90_ersst": [float(x) for x in np.percentile(draws, [5, 95])],
            "se_cobe2": float(draws_c2.std(ddof=1)),
            "ci90_cobe2": [float(x) for x in np.percentile(draws_c2, [5, 95])],
        }
    out["iv_block_bootstrap"][rn] = entry
    print(f"  IV {rn:8s}: N1<-N2={pt:+.3f} ± {entry['se_by_bl']['bl=12']['se_ersst']:.3f} (bl=12), "
          f"± {entry['se_by_bl']['bl=24']['se_ersst']:.3f} (bl=24) | "
          f"COBE2-SST IV={pt_c2:+.3f} ± {entry['se_by_bl']['bl=12']['se_cobe2']:.3f}", flush=True)

print("\n=== 4. EXTENDED BLOCK-BOOTSTRAP CONVERGENCE (B=4000, bl=12,24,36,48) ===", flush=True)
out["boot_convergence_ext"] = {}
for rn in ["SEP_wide", "Ext40", "Glob60"]:
    At, bt = panel_suff_stats(Xa_n1, ya_f, REGIONS[rn])
    out["boot_convergence_ext"][rn] = {}
    for bl in [12, 24, 36, 48]:
        rng = np.random.default_rng(60528 + bl)
        idxs = boot_block_indices(T, bl, 4000, rng)
        draws = np.empty(4000)
        for s0 in range(0, 4000, 500):
            s1 = min(s0 + 500, 4000)
            draws[s0:s1] = np.linalg.solve(At[idxs[s0:s1]].sum(1), bt[idxs[s0:s1]].sum(1)[..., None])[:, 1, 0]
        out["boot_convergence_ext"][rn][f"bl={bl}"] = {
            "B=1000": float(draws[:1000].std(ddof=1)),
            "B=2000": float(draws[:2000].std(ddof=1)),
            "B=4000": float(draws.std(ddof=1)),
        }
    print(f"  {rn:8s}: " + ", ".join(f"bl={bl}:{out['boot_convergence_ext'][rn][f'bl={bl}']['B=4000']:.4f}" for bl in [12, 24, 36, 48]), flush=True)

print("\n=== 5. SEP THETA_700 TREND, EIS IDENTITY & ORIENTATION QC ===", flush=True)
re_y, re_m = re["years"].astype(int), re["months"].astype(int)
m_sw = REGIONS["SEP_wide"] & OCN


def sep_trend_k_dec(arr, y0, y1):
    tm = (re_y >= y0) & (re_y <= y1)
    a = arr[tm].astype(np.float64).copy()
    ms = re_m[tm]
    for m in range(1, 13):
        sm = ms == m
        a[sm] -= np.nanmean(a[sm], axis=0, keepdims=True)
    ts = np.array([(W2[m_sw & np.isfinite(a[t])] * a[t][m_sw & np.isfinite(a[t])]).sum() /
                   W2[m_sw & np.isfinite(a[t])].sum() for t in range(len(ms))])
    ty = re_y[tm] + (ms - 0.5) / 12.0
    x = ty - ty.mean(); y = ts - ts.mean()
    return float((x @ y) / (x @ x) * 10.0)


theta700_factor = (1000.0 / 700.0) ** (287.0 / 1004.0)
out["sep_theta700_trends"] = {}
for rtag in ["ncep1", "ncep2"]:
    th700 = re[f"{rtag}_T700"].astype(np.float64) * theta700_factor
    out["sep_theta700_trends"][rtag] = {
        "1983_2024": sep_trend_k_dec(th700, 1983, 2024),
        "1983_2017": sep_trend_k_dec(th700, 1983, 2017),
        "2003_2022": sep_trend_k_dec(th700, 2003, 2022),
    }
    print(f"  {rtag} SEP_wide theta_700 trend (1983-2024): {out['sep_theta700_trends'][rtag]['1983_2024']:+.3f} K/dec", flush=True)

# Wood & Bretherton (2006) EIS identity audit on 5-deg stored NCEP-1 fields
tas = re["ncep1_tas"].astype(np.float64)
slp = re["ncep1_slp"].astype(np.float64)
T700 = re["ncep1_T700"].astype(np.float64)
z700 = re["ncep1_z700"].astype(np.float64)
es = 6.11 * np.exp((2.5e6 / 461.0) * (1.0 / 273.15 - 1.0 / tas))
Td = 1.0 / (1.0 / 273.15 - (461.0 / 2.5e6) * np.log(np.maximum(0.80 * es, 1e-6) / 6.11))
p_LCL = slp * (((tas - Td) / 223.15) + 1.0) ** (-3.5)
T_LCL = tas * (((tas - Td) / 223.15) + 1.0) ** (-1.0)
LCL = ((287.0 * (tas + T_LCL) / 2.0) / 9.8) * np.log(slp / p_LCL)
LTS_rec = T700 * theta700_factor - tas * (1000.0 / (slp * 0.01)) ** (287.0 / 1004.0)
T_bar = 0.5 * (tas + T700)
es_bar = 6.11 * np.exp((2.5e6 / 461.0) * (1.0 / 273.15 - 1.0 / T_bar))
qs_bar = 0.622 * es_bar / np.maximum(850.0 - es_bar, 1.0)
gamma_m = (9.8 / 1004.0) * (1.0 - (1.0 + 2.5e6 * qs_bar / (287.0 * T_bar)) /
                            (1.0 + (2.5e6 ** 2) * qs_bar / (1004.0 * 461.0 * T_bar ** 2)))
EIS_rec = LTS_rec - gamma_m * (z700 - LCL)
m60 = (np.abs(LAT2) <= 60.0) & OCN
diff_eis = EIS_rec[:, m60] - re["ncep1_eis"].astype(np.float64)[:, m60]
out["eis_identity_check"] = {
    "mean_diff_K": float(np.nanmean(diff_eis)),
    "std_diff_K": float(np.nanstd(diff_eis)),
    "max_abs_diff_K": float(np.nanmax(np.abs(diff_eis))),
}
print(f"  EIS identity check (recomputed 5deg vs binned 2.5deg): mean={out['eis_identity_check']['mean_diff_K']:+.4f} K, "
      f"std={out['eis_identity_check']['std_diff_K']:.4f} K", flush=True)

# Orientation QC (55S-55N)
m55 = np.abs(LAT2) <= 55.0
def orient_r(field2d):
    ok0 = m55 & np.isfinite(field2d) & np.isfinite(ocean_frac)
    r0 = float(np.corrcoef(field2d[ok0], ocean_frac[ok0])[0, 1])
    fl = field2d[::-1, :]
    okf = m55 & np.isfinite(fl) & np.isfinite(ocean_frac)
    rf = float(np.corrcoef(fl[okf], ocean_frac[okf])[0, 1])
    return {"r_shift0": r0, "r_lat_flipped": rf}

out["orientation_qc"] = {
    "ersst_valid_mask": orient_r(np.isfinite(re["sst_ersst"][252]).astype(float)),
    "oisst_valid_mask": orient_r(np.isfinite(re["sst_oisst"][252]).astype(float)),
    "cobe2_valid_mask": orient_r(np.isfinite(re["sst_cobe2"][252]).astype(float)),
    "avhrr_aot_valid_mask": orient_r(np.isfinite(aot_d["lnaot_mean"][200]).astype(float)),
    "isccp_low_cf": orient_r(np.nanmean(np.nansum(cf[:, 0], axis=1), axis=0)),
    "modis_lnNd": orient_r(np.nanmean(nd_d["lnNd_G18_37_A"], axis=0)),
}
for k, v in out["orientation_qc"].items():
    print(f"  Orient {k:22s}: r(shift=0)={v['r_shift0']:+.3f}, r(flipped)={v['r_lat_flipped']:+.3f}", flush=True)

with open(OUT_PATH, "w") as f:
    json.dump(out, f, indent=2)
print(f"\nSaved {OUT_PATH}", flush=True)

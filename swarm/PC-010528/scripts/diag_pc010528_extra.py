#!/usr/bin/env python3
"""Extra diagnostics for PC-010528:
  1. Rolling 10-year and 4-epoch stability of dR_low/dEIS (diagnosing why SEP
     jumps from -2.62 in 1983-2002 to -4.55 in 2002-2017!).
  2. Nonlinearity check: EIS terciles & quadratic EIS^2 term.
  3. Spatial holdout CV (leave-60deg-longitude-band-out) for 40S-40N & 60S-60N.
  4. SEP EIS trend decomposition (dT700 vs dSST/dtas) in NCEP-1 & NCEP-2
     compared to JCLI-D-25-0256.1 abstract (ERA5: +0.31 = +0.24 - (-0.07) K/dec).
  5. Separate SW and LW check of the 1983-2002 vs 2002-2017 epoch shift +
     amount vs optical-depth breakdown by epoch (to compare directly with
     Scott/Myers ISCCP-H 1983-2002 vs CERES-FBCT & MODIS 2002-2018!).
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
OUT_PATH = _os.path.join(_OUT, "pc010528_extra.json")

re = np.load(f"{DATA_DIR}/reanalysis_sst_5deg.npz")
isc = np.load(f"{DATA_DIR}/isccp_hgm_5deg.npz")
lat, lon = re["lat"].astype(float), re["lon"].astype(float)
LAT2, LON2 = np.meshgrid(lat, lon, indexing="ij")
W2 = np.cos(np.deg2rad(LAT2))
OCN = re["ocean_frac"].astype(float) >= 0.8

years = isc["years"].astype(np.int32)
months = isc["months"].astype(np.int32)
ym_r = {(int(y), int(m)): i for i, (y, m) in enumerate(zip(re["years"], re["months"]))}
ri = np.array([ym_r[(int(y), int(m))] for y, m in zip(years, months)])

# Build K_sw, K_lw (ocean albcs=0.06)
with h5py.File(CRK_PATH, "r") as f:
    k_lat = np.array(f["lat"][:], dtype=float)
    SWk_raw = np.array(f["SWkernel"][:], dtype=float)
    LWk_raw = np.array(f["LWkernel"][:], dtype=float)
SWk_a = (1.0 - 0.06/0.5)*SWk_raw[...,0] + (0.06/0.5)*SWk_raw[...,1]
wk = np.cos(np.deg2rad(k_lat)).reshape(36, 2)
SWk36 = (SWk_a.reshape(12,7,7,36,2)*wk).sum(-1)/wk.sum(-1)
LWk36 = (LWk_raw.reshape(12,7,7,36,2)*wk).sum(-1)/wk.sum(-1)
PG, TG = [[0,1],[2,3],[4,5,6]], [[0,1,2],[3,4],[5,6]]
K_sw = np.zeros((12,3,3,36)); K_lw = np.zeros((12,3,3,36))
for li, pg in enumerate(PG):
    for ti, tg in enumerate(TG):
        K_sw[:,li,ti,:] = SWk36[:,tg][:,:,pg].mean((1,2))
        K_lw[:,li,ti,:] = LWk36[:,tg][:,:,pg].mean((1,2))

def deseason(a, mos):
    out = np.full_like(a, np.nan)
    for m in range(1, 13):
        sm = mos == m
        if np.any(sm): out[sm] = a[sm] - np.nanmean(a[sm], axis=0, keepdims=True)
    return out

def detrend(a):
    t = np.arange(a.shape[0], dtype=float)
    shp = a.shape; fl = a.reshape(shp[0], -1)
    out = np.full_like(fl, np.nan)
    for j in range(fl.shape[1]):
        y = fl[:, j]; ok = np.isfinite(y)
        if ok.sum() < 12: continue
        x = t[ok] - t[ok].mean(); yc = y[ok] - y[ok].mean()
        b = (x @ yc) / (x @ x) if (x @ x) > 0 else 0.0
        out[ok, j] = yc - b * x
    return out.reshape(shp)

def build_Rlow(cf, mos):
    mi = mos - 1
    U = np.nansum(cf[:,1:], axis=(1,2))/100.0
    U[np.all(~np.isfinite(cf[:,1:]), axis=(1,2))] = np.nan
    F = 1.0 - U
    okF = (F >= 0.10) & np.isfinite(F)
    LR = np.where(okF[:,None], cf[:,0]/np.where(okF[:,None], F[:,None], 1.0), np.nan)
    LR = np.where(np.nansum(LR, axis=1)[:,None] <= 105.0, LR, np.nan)
    dLR = deseason(LR, mos)
    F_bar = np.zeros((12,36,72))
    LR_bar = np.zeros((12,3,36,72))
    for m in range(1,13):
        sm = mos == m
        F_bar[m-1] = np.nanmean(np.where(okF[sm], F[sm], np.nan), axis=0)
        LR_bar[m-1] = np.nanmean(LR[sm], axis=0)
    F_bar = np.clip(F_bar, 0.0, 1.0)
    dC = dLR * F_bar[mi, None]
    Cbar = LR_bar * F_bar[:, None]
    Rsw = np.sum(K_sw[mi,0,:,:,None]*dC, axis=1)
    Rlw = np.sum(K_lw[mi,0,:,:,None]*dC, axis=1)
    bad = np.any(~np.isfinite(dC), axis=1)
    Rsw[bad] = np.nan; Rlw[bad] = np.nan
    Ksw0 = np.sum(K_sw[:,0,:,:,None]*Cbar, axis=1) / np.maximum(np.sum(Cbar, axis=1), 1e-6)
    Ramt = Ksw0[mi] * np.sum(dC, axis=1)
    Ramt[bad] = np.nan
    Rtau = Rsw - Ramt
    return Rsw, Rlw, Rsw + Rlw, Ramt, Rtau

cf = isc["cf_3x3"].astype(float)
X6_n1 = np.stack([re[k][ri].astype(float) for k in ["sst_ersst","ncep1_eis","ncep1_tadv","ncep1_rh700","ncep1_omega700","ncep1_ws"]], axis=1)
X6_n2 = np.stack([re[k][ri].astype(float) for k in ["sst_ersst","ncep2_eis","ncep2_tadv","ncep2_rh700","ncep2_omega700","ncep2_ws"]], axis=1)

REG = {
    "SEP_core": (LAT2>=-30)&(LAT2<=-10)&(LON2>=-100)&(LON2<=-70),
    "SEP_wide": (LAT2>=-30)&(LAT2<=-10)&(LON2>=-110)&(LON2<=-70),
    "NEP":      (LAT2>=15)&(LAT2<=35)&(LON2>=-145)&(LON2<=-120),
    "SEA":      (LAT2>=-30)&(LAT2<=-10)&(LON2>=-10)&(LON2<=15),
    "Trop30":   np.abs(LAT2)<=30,
    "Ext40":    np.abs(LAT2)<=40,
    "Glob60":   np.abs(LAT2)<=60,
}

def fit_eis(X, y, mask):
    ii, jj = np.where(mask & OCN)
    vals, ws = [], []
    for i, j in zip(ii, jj):
        yi = y[:,i,j]; xi = X[:,:,i,j]
        ok = np.isfinite(yi) & np.all(np.isfinite(xi), axis=1)
        if ok.sum() < 48: continue
        yo = yi[ok]-yi[ok].mean(); Xo = xi[ok]-xi[ok].mean(0, keepdims=True)
        XtX = Xo.T@Xo
        if np.linalg.cond(XtX) > 1e10: continue
        b = np.linalg.solve(XtX, Xo.T@yo)
        vals.append(b[1]); ws.append(W2[i,j])
    if not ws: return np.nan
    ws = np.array(ws)
    return float((ws*np.array(vals)).sum()/ws.sum())

out = {"rolling_10yr": {}, "epochs_amt_tau": {}, "nonlinearity": {}, "spatial_cv": {}, "eis_decomp": {}}

print("=== 1. ROLLING 10-YEAR dR_low/dEIS (ISCCP-HGM x NCEP-1, W m^-2 K^-1) ===")
print(f"{'Window':11s} | {'SEP_core':>8s} {'SEP_wide':>8s} {'NEP':>7s} {'SEA':>7s} | {'Trop30':>7s} {'Ext40':>7s} {'Glob60':>7s} | {'SEP_CF%':>7s} {'SEP_EIS':>7s}")
for y0 in [1984, 1988, 1992, 1996, 2000, 2004, 2007]:
    y1 = y0 + 9
    tm = (years >= y0) & (years <= y1)
    _, _, Rn, _, _ = build_Rlow(cf[tm], months[tm])
    Xa = detrend(deseason(X6_n1[tm], months[tm]))
    ya = detrend(deseason(Rn, months[tm]))
    row = {rn: fit_eis(Xa, ya, rm) for rn, rm in REG.items()}
    # mean SEP_wide CF_low and EIS
    m_sw = REG["SEP_wide"] & OCN
    cfl = float(np.nanmean(np.nansum(cf[tm,0], axis=1)[:,m_sw]))
    eis_m = float(np.nanmean(X6_n1[tm,1][:,m_sw]))
    out["rolling_10yr"][f"{y0}_{y1}"] = {**row, "sep_cf_low": cfl, "sep_eis": eis_m}
    print(f"{y0}-{y1}  | {row['SEP_core']:+8.3f} {row['SEP_wide']:+8.3f} {row['NEP']:+7.3f} {row['SEA']:+7.3f} | "
          f"{row['Trop30']:+7.3f} {row['Ext40']:+7.3f} {row['Glob60']:+7.3f} | {cfl:7.2f} {eis_m:7.2f}")

# 2. Epoch comparison: SW, LW, Net, Amt, Tau (1983-2002 vs 2002-2017, both N1 and N2)
print("\n=== 2. EPOCH BREAKDOWN (1983-2002 vs 2002-2017): SW/LW/Net & Amt/Tau ===")
for ename, tm in [("1983_2002", (years<2002)|((years==2002)&(months<=6))),
                  ("2002_2017", (years>2002)|((years==2002)&(months>=7)))]:
    Rsw, Rlw, Rn, Ramt, Rtau = build_Rlow(cf[tm], months[tm])
    Xa = detrend(deseason(X6_n1[tm], months[tm]))
    ys = {k: detrend(deseason(v, months[tm])) for k, v in [("net",Rn),("sw",Rsw),("lw",Rlw),("amt",Ramt),("tau",Rtau)]}
    out["epochs_amt_tau"][ename] = {}
    for rn in ["SEP_core", "SEP_wide", "Trop30", "Ext40", "Glob60"]:
        d = {k: fit_eis(Xa, yv, REG[rn]) for k, yv in ys.items()}
        out["epochs_amt_tau"][ename][rn] = d
        print(f"  {ename} {rn:8s}: Net={d['net']:+6.3f} (SW={d['sw']:+6.3f}, LW={d['lw']:+5.3f}) | amt={d['amt']:+6.3f} ({100*d['amt']/d['sw']:.0f}%), tau={d['tau']:+6.3f} ({100*d['tau']/d['sw']:.0f}%)")

# 3. Nonlinearity check (quadratic EIS^2 + EIS terciles in pooled panel)
print("\n=== 3. NONLINEARITY CHECK: EIS^2 & EIS TERCILE SLOPES (1983-2017) ===")
Rsw_f, Rlw_f, Rn_f, _, _ = build_Rlow(cf, months)
Xa_f = detrend(deseason(X6_n1, months))
ya_f = detrend(deseason(Rn_f, months))
for rn in ["SEP_wide", "Ext40", "Glob60"]:
    ii, jj = np.where(REG[rn] & OCN)
    Xs, ys, ws = [], [], []
    for i, j in zip(ii, jj):
        y = ya_f[:,i,j]; x = Xa_f[:,:,i,j]
        ok = np.isfinite(y) & np.all(np.isfinite(x), axis=1)
        if ok.sum() < 48: continue
        Xs.append(x[ok]); ys.append(y[ok]); ws.append(np.full(ok.sum(), W2[i,j]))
    Xp, yp, wp = np.vstack(Xs), np.concatenate(ys), np.concatenate(ws)
    sw = np.sqrt(wp)
    # Quadratic term on EIS anomaly
    e = Xp[:, 1]
    Xq = np.column_stack([Xp, e**2 - np.mean(e**2)])
    bq = np.linalg.solve((Xq*sw[:,None]).T@(Xq*sw[:,None]), (Xq*sw[:,None]).T@(yp*sw))
    # Terciles of EIS anomaly
    q1, q2 = np.percentile(e, [33.33, 66.67])
    t_slopes = {}
    for tname, tm in [("low_EIS", e<=q1), ("mid_EIS", (e>q1)&(e<=q2)), ("high_EIS", e>q2)]:
        bt = np.linalg.solve((Xp[tm]*sw[tm,None]).T@(Xp[tm]*sw[tm,None]), (Xp[tm]*sw[tm,None]).T@(yp[tm]*sw[tm]))
        t_slopes[tname] = float(bt[1])
    # Also check EIS anomaly <= -1 vs >= +1 K
    out["nonlinearity"][rn] = dict(beta_eis_lin=float(bq[1]), beta_eis2=float(bq[6]), terciles=t_slopes, q1=float(q1), q2=float(q2))
    print(f"  {rn:8s}: b_EIS={bq[1]:+.3f}, b_EIS^2={bq[6]:+.3f} W/m2/K^2 | terciles(low/mid/hi)=({t_slopes['low_EIS']:+.3f}, {t_slopes['mid_EIS']:+.3f}, {t_slopes['high_EIS']:+.3f})")

# 4. Spatial holdout CV (6 x 60-deg longitude sectors)
print("\n=== 4. SPATIAL HOLDOUT CV (6 x 60-deg longitude bands) ===")
for rn in ["Ext40", "Glob60"]:
    ii, jj = np.where(REG[rn] & OCN)
    Xs, ys, ws, lons = [], [], [], []
    for i, j in zip(ii, jj):
        y = ya_f[:,i,j]; x = Xa_f[:,:,i,j]
        ok = np.isfinite(y) & np.all(np.isfinite(x), axis=1)
        if ok.sum() < 48: continue
        Xs.append(x[ok]); ys.append(y[ok]); ws.append(np.full(ok.sum(), W2[i,j])); lons.append(np.full(ok.sum(), lon[j]))
    Xp, yp, wp, lp = np.vstack(Xs), np.concatenate(ys), np.concatenate(ws), np.concatenate(lons)
    sw = np.sqrt(wp)
    yhat = np.zeros_like(yp)
    bfolds = []
    for l0 in range(-180, 180, 60):
        te = (lp >= l0) & (lp < l0 + 60); tr = ~te
        b = np.linalg.solve((Xp[tr]*sw[tr,None]).T@(Xp[tr]*sw[tr,None]), (Xp[tr]*sw[tr,None]).T@(yp[tr]*sw[tr]))
        yhat[te] = Xp[te] @ b
        bfolds.append(float(b[1]))
    r2_sp = float(1.0 - (wp*(yp-yhat)**2).sum()/(wp*yp**2).sum())
    out["spatial_cv"][rn] = dict(r2_spatial_cv=r2_sp, bEIS_folds=bfolds)
    print(f"  {rn:8s}: spatial-CV R2={r2_sp:.3f}, bEIS folds=[{min(bfolds):+.3f}, {max(bfolds):+.3f}]")

# 5. SEP EIS trend decomposition (dT700 vs dSST/dtas vs dEIS) across periods and reanalyses!
print("\n=== 5. SEP_wide EIS TREND DECOMPOSITION (K/decade) ===")
re_y, re_m = re["years"].astype(int), re["months"].astype(int)
m_sw = REG["SEP_wide"] & OCN
def tr_ts(arr, y0, y1):
    tm = (re_y >= y0) & (re_y <= y1)
    a = arr[tm].astype(float).copy()
    ms = re_m[tm]
    for m in range(1, 13):
        sm = ms == m
        a[sm] -= np.nanmean(a[sm], axis=0, keepdims=True)
    ts = np.array([(W2[m_sw & np.isfinite(a[t])]*a[t][m_sw & np.isfinite(a[t])]).sum()/W2[m_sw & np.isfinite(a[t])].sum() for t in range(len(ms))])
    ty = re_y[tm] + (ms - 0.5)/12.0
    x = ty - ty.mean(); y = ts - ts.mean()
    return float((x@y)/(x@x)*10.0)

for win, y0, y1 in [("1983_2024",1983,2024),("1983_2017",1983,2017),("2000_2024",2000,2024),("2003_2022",2003,2022)]:
    for rtag in ["ncep1", "ncep2"]:
        d = {v: tr_ts(re[f"{rtag}_{v}"], y0, y1) for v in ["eis","lts","T700","tas","z700","rh700"]}
        d["ersst"] = tr_ts(re["sst_ersst"], y0, y1)
        d["oisst"] = tr_ts(re["sst_oisst"], y0, y1)
        out["eis_decomp"][f"{rtag}_{win}"] = d
        print(f"  {rtag} {win}: EIS={d['eis']:+.3f}, LTS={d['lts']:+.3f}, T700={d['T700']:+.3f}, tas={d['tas']:+.3f}, ERSST={d['ersst']:+.3f}, OISST={d['oisst']:+.3f}")

# Check exact pattern correlation of 2002-2017 ISCCP-HGM vs Scott/Myers CERES-FBCT & MODIS (2002-2018)!
print("\n=== 6. 2002-2017 ISCCP-HGM vs SCOTT/MYERS 4 PRODUCTS (SEP_core, SEP_wide, Ext40, Glob60) ===")
MYERS_DIR = _DATA
tm02 = (years > 2002) | ((years == 2002) & (months >= 7))
_, _, Rn02, _, _ = build_Rlow(cf[tm02], months[tm02])
Xa02 = detrend(deseason(X6_n1[tm02], months[tm02]))
ya02 = detrend(deseason(Rn02, months[tm02]))
# grid map
b02_map = np.full((36, 72), np.nan)
ii, jj = np.where(REG["Glob60"] & OCN)
for i, j in zip(ii, jj):
    y = ya02[:,i,j]; x = Xa02[:,:,i,j]
    ok = np.isfinite(y) & np.all(np.isfinite(x), axis=1)
    if ok.sum() < 48: continue
    yo = y[ok]-y[ok].mean(); Xo = x[ok]-x[ok].mean(0, keepdims=True)
    if np.linalg.cond(Xo.T@Xo) < 1e10:
        b02_map[i,j] = np.linalg.solve(Xo.T@Xo, Xo.T@yo)[1]
for p in ["CERES-FBCT", "MODIS", "ISCCP-H", "PATMOS-x"]:
    with h5py.File(f"{MYERS_DIR}/Scott_Myers_meteorological_kernels_{p}_ERA5.nc", "r") as f:
        mp = np.array(f["dRdxi"][1], dtype=float)
        mp = np.where(np.abs(mp)>1e6, np.nan, mp)
    mc = REG["Glob60"] & OCN & np.isfinite(b02_map) & np.isfinite(mp)
    wc = W2[mc]; x = b02_map[mc]; y = mp[mc]
    mx = (wc*x).sum()/wc.sum(); my = (wc*y).sum()/wc.sum()
    r = float((wc*(x-mx)*(y-my)).sum()/np.sqrt((wc*(x-mx)**2).sum()*(wc*(y-my)**2).sum()))
    rmse = float(np.sqrt((wc*(x-y)**2).sum()/wc.sum()))
    print(f"  ISCCP(02-17) vs Myers-{p:10s}: r={r:.3f}, RMSE={rmse:.3f}, mean60=({mx:+.3f} vs {my:+.3f})")

with open(OUT_PATH, "w") as f:
    json.dump(out, f, indent=2)
print(f"\nSaved {OUT_PATH}")

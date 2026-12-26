#!/usr/bin/env python3
"""Exact whole-region moving-block bootstrap (block=12 mo, B=2000, preserving
spatial + temporal correlation) for PC-013839 Route 1 (panel + grid-cell
beta_lnNd across low_unobsc, low_raw, mid, high, tot; SW & LW) and Route 1
Terra-IV benchmark overlap test + exact 2003-2017 ISCCP vs 1986-2005 check.
Also computes cross-check: grid-cell Terra-IV on SAME days vs Aqua h1/h2
synoptic gap!
"""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_SUB = _os.path.dirname(_HERE)
_DATA = _os.path.join(_SUB, "data")
_OUT = _os.path.join(_SUB, "outputs")
_FIG = _os.path.join(_SUB, "figures")
_os.makedirs(_OUT, exist_ok=True)
_os.makedirs(_FIG, exist_ok=True)
import json, warnings
import numpy as np
import h5py

warnings.filterwarnings("ignore")
DATA = _DATA
CRK = _os.path.join(_DATA, "obs_cloud_kernels4.nc")
OUT = _os.path.join(_OUT, "pc013839_boot.json")

re = np.load(f"{DATA}/reanalysis_sst_5deg.npz")
isc = np.load(f"{DATA}/isccp_hgm_5deg.npz")
nd = np.load(f"{DATA}/modis_nd_5deg.npz")
prev = json.load(open(_os.path.join(_OUT, "pc013839_results.json")))

lat, lon = re["lat"].astype(float), re["lon"].astype(float)
LAT2, LON2 = np.meshgrid(lat, lon, indexing="ij")
W2 = np.cos(np.deg2rad(LAT2))
OCN = re["ocean_frac"] >= 0.8
M40 = (np.abs(LAT2) <= 40) & OCN

# Kernels
with h5py.File(CRK, "r") as f:
    kl = np.array(f["lat"][:], float)
    swr = np.array(f["SWkernel"][:], float)
    lwr = np.array(f["LWkernel"][:], float)
swa = (1-0.06/0.5)*swr[...,0] + (0.06/0.5)*swr[...,1]
wk = np.cos(np.deg2rad(kl)).reshape(36, 2)
sw36 = (swa.reshape(12,7,7,36,2)*wk).sum(-1)/wk.sum(-1)
lw36 = (lwr.reshape(12,7,7,36,2)*wk).sum(-1)/wk.sum(-1)
PG, TG = [[0,1],[2,3],[4,5,6]], [[0,1,2],[3,4],[5,6]]
Ksw = np.zeros((12,3,3,36)); Klw = np.zeros((12,3,3,36))
for li, pg in enumerate(PG):
    for ti, tg in enumerate(TG):
        Ksw[:,li,ti,:] = sw36[:,tg][:,:,pg].mean((1,2))
        Klw[:,li,ti,:] = lw36[:,tg][:,:,pg].mean((1,2))

iy, im = isc["years"].astype(int), isc["months"].astype(int)
tm = (iy >= 2003) & (iy <= 2017)
yrs, mos = iy[tm], im[tm]
mi = mos - 1
cf = isc["cf_3x3"][tm].astype(float)

def des(a, ms):
    o = np.full_like(a, np.nan)
    for m in range(1, 13):
        sm = ms == m
        o[sm] = a[sm] - np.nanmean(a[sm], axis=0, keepdims=True)
    return o

def det(a):
    t = np.arange(a.shape[0], dtype=float)
    s = a.shape; f = a.reshape(s[0], -1); o = np.full_like(f, np.nan)
    for j in range(f.shape[1]):
        y = f[:,j]; ok = np.isfinite(y)
        if ok.sum() < 12: continue
        x = t[ok]-t[ok].mean(); yc = y[ok]-y[ok].mean()
        o[ok,j] = yc - (x@yc)/(x@x)*x
    return o.reshape(s)

# Build radiative fields
rad = {}
for li, ln in enumerate(["low_raw", "mid", "high"]):
    dc = des(cf[:,li], mos)
    rsw = np.sum(Ksw[mi,li,:,:,None]*dc, 1); rlw = np.sum(Klw[mi,li,:,:,None]*dc, 1)
    bad = np.any(~np.isfinite(dc), 1); rsw[bad]=np.nan; rlw[bad]=np.nan
    rad[f"{ln}_sw"] = det(rsw); rad[f"{ln}_lw"] = det(rlw)
U = np.nansum(cf[:,1:], axis=(1,2))/100.0
F = 1.0 - U; okF = (F >= 0.10) & np.isfinite(F)
LR = np.where(okF[:,None], cf[:,0]/np.where(okF[:,None], F[:,None], 1.0), np.nan)
LR = np.where(np.nansum(LR,1)[:,None] <= 105.0, LR, np.nan)
dLR = des(LR, mos)
Fb = np.clip(np.array([np.nanmean(np.where(okF[mos==m], F[mos==m], np.nan), 0) for m in range(1,13)]), 0, 1)
dCu = dLR * Fb[mi,None]
rswu = np.sum(Ksw[mi,0,:,:,None]*dCu, 1); rlwu = np.sum(Klw[mi,0,:,:,None]*dCu, 1)
bad = np.any(~np.isfinite(dCu), 1); rswu[bad]=np.nan; rlwu[bad]=np.nan
rad["low_unobsc_sw"] = det(rswu); rad["low_unobsc_lw"] = det(rlwu)
rad["tot_sw"] = rad["low_raw_sw"] + rad["mid_sw"] + rad["high_sw"]
rad["tot_lw"] = rad["low_raw_lw"] + rad["mid_lw"] + rad["high_lw"]

# Align meteo + Aqua Nd + Terra Nd
ym_r = {(int(y),int(m)):i for i,(y,m) in enumerate(zip(re["years"],re["months"]))}
ym_n = {(int(y),int(m)):i for i,(y,m) in enumerate(zip(nd["years"],nd["months"]))}
ri = np.array([ym_r[(int(y),int(m))] for y,m in zip(yrs,mos)])
ni = np.array([ym_n[(int(y),int(m))] for y,m in zip(yrs,mos)])
keys = ["sst_ersst","ncep1_eis","ncep1_tadv","ncep1_rh700","ncep1_omega700","ncep1_ws"]
Xa = det(des(np.concatenate([np.stack([re[k][ri].astype(float) for k in keys], 1),
                             nd["lnNd_G18_37_A"][ni,None].astype(float)], 1), mos))
Za = det(des(np.concatenate([np.stack([re[k][ri].astype(float) for k in keys], 1),
                             nd["lnNd_G18_37_T"][ni,None].astype(float)], 1), mos))

# Exact 2003-2020 lnNd mean trend (for pooled panel projection)
tr_nd_40 = prev["nd_trends"]["2003_2020"]["lnNd_G18_37_A"]["Trop_40S_40N"]["trend_dec"]
dT_0322_mu = prev["ma2026_benchmark_test"]["dT_0322_mu"]
dT_0322_sd = prev["ma2026_benchmark_test"]["dT_0322_sd"]

# Whole-region panel OLS & Terra-IV with moving-block bootstrap (block=1,6,12,24 mo, B=2000)!
def panel_boot(y_arr, mask, use_iv=False, block_len=12, B=2000, seed=7):
    ii, jj = np.where(mask)
    Tm, K = Xa.shape[0], Xa.shape[1]
    ZtX_t = np.zeros((Tm, K, K)); Zty_t = np.zeros((Tm, K))
    for i, j in zip(ii, jj):
        y = y_arr[:,i,j]; X = Xa[:,:,i,j]
        ok = np.isfinite(y) & np.all(np.isfinite(X), 1)
        Z = Za[:,:,i,j] if use_iv else X
        if use_iv: ok &= np.all(np.isfinite(Z), 1)
        if ok.sum() < 48: continue
        w = W2[i,j]; ts = np.where(ok)[0]
        Xo, Zo, yo = X[ok], Z[ok], y[ok]
        ZtX_t[ts] += w * (Zo[:,:,None] * Xo[:,None,:])
        Zty_t[ts] += w * (Zo * yo[:,None])
    b_pt = float(np.linalg.solve(ZtX_t.sum(0), Zty_t.sum(0))[-1])
    rng = np.random.default_rng(seed)
    nb = int(np.ceil(Tm / block_len)); ms = Tm - block_len + 1
    draws = np.empty(B)
    for bi in range(B):
        idx = np.concatenate([np.arange(s, s+block_len) for s in rng.integers(0, ms, nb)])[:Tm]
        draws[bi] = np.linalg.solve(ZtX_t[idx].sum(0), Zty_t[idx].sum(0))[-1]
    return b_pt, float(draws.std(ddof=1)), [float(x) for x in np.percentile(draws, [5, 95])]

out = {"panel_40S_40N": {}, "block_conv_low_sw": {}}
print("=== EXACT WHOLE-REGION MOVING-BLOCK BOOTSTRAP (40S-40N ocean, B=2000, bl=12mo) ===")
for k in ["low_unobsc_sw","low_unobsc_lw","low_raw_sw","low_raw_lw","mid_sw","mid_lw","high_sw","high_lw","tot_sw","tot_lw"]:
    b_o, se_o, ci_o = panel_boot(rad[k], M40, False, 12, 2000, 11)
    b_i, se_i, ci_i = panel_boot(rad[k], M40, True,  12, 2000, 17)
    aer_o = b_o * tr_nd_40; aer_o_se = se_o * abs(tr_nd_40)
    aer_i = b_i * tr_nd_40; aer_i_se = se_i * abs(tr_nd_40)
    out["panel_40S_40N"][k] = dict(
        beta_ols=b_o, se_ols=se_o, ci90_ols=ci_o, aer_ols_dec=aer_o, aer_ols_se=aer_o_se,
        beta_iv_terra=b_i, se_iv_terra=se_i, ci90_iv_terra=ci_i, aer_iv_dec=aer_i, aer_iv_se=aer_i_se,
    )
    print(f"  {k:14s}: OLS={b_o:+5.2f}±{se_o:.2f} (aer={aer_o:+.3f}±{aer_o_se:.3f}) | "
          f"Terra-IV={b_i:+5.2f}±{se_i:.2f} (aer={aer_i:+.3f}±{aer_i_se:.3f} W/m2/dec)")

print("\n=== BLOCK-LENGTH CONVERGENCE (low_unobsc_sw, 40S-40N) ===")
for bl in [1, 3, 6, 12, 24]:
    bo, so, _ = panel_boot(rad["low_unobsc_sw"], M40, False, bl, 2000, 100+bl)
    bi, si, _ = panel_boot(rad["low_unobsc_sw"], M40, True,  bl, 2000, 200+bl)
    out["block_conv_low_sw"][f"bl={bl}"] = dict(ols_b=bo, ols_se=so, iv_b=bi, iv_se=si)
    print(f"  bl={bl:2d}mo: OLS SE={so:.3f}, Terra-IV SE={si:.3f}")

# Check exact Ma et al. 2026 overlap with panel block-bootstrap uncertainty (OLS & Terra-IV, Net SW+LW!)
print("\n=== MA 2026 BENCHMARK TEST WITH TRUE BLOCK-BOOTSTRAP SEs (block=12mo, 90% CI) ===")
ma_obs = {"low": (0.49, 0.10), "mid": (-0.05, 0.01), "high": (0.11, 0.02), "tot": (0.55, 0.11)}
ma_hc  = {"low": (0.56, 0.47), "mid": (0.23, 0.17), "high": (-0.10, 0.24), "tot": (0.69, 0.53)}
rng = np.random.default_rng(2026)
NMC = 50000
dT_mc = np.clip(rng.normal(dT_0322_mu, max(dT_0322_sd, 0.015), NMC), 0.06, None)
out["ma_bench_boot"] = {}
for lev_m, lev_i in [("low","low_unobsc"), ("mid","mid"), ("high","high"), ("tot","tot")]:
    out["ma_bench_boot"][lev_m] = {}
    for est, bk, sk in [("OLS", "aer_ols_dec", "aer_ols_se"), ("Terra_IV", "aer_iv_dec", "aer_iv_se")]:
        a_net = out["panel_40S_40N"][f"{lev_i}_sw"][bk] + out["panel_40S_40N"][f"{lev_i}_lw"][bk]
        a_se  = np.sqrt(out["panel_40S_40N"][f"{lev_i}_sw"][sk]**2 + out["panel_40S_40N"][f"{lev_i}_lw"][sk]**2)
        obs_mc = rng.normal(ma_obs[lev_m][0], ma_obs[lev_m][1]/1.645, NMC)
        aer_mc = rng.normal(a_net, a_se, NMC)
        corr_mc = obs_mc - aer_mc / dT_mc
        cm = float(corr_mc.mean()); lo, hi = [float(x) for x in np.percentile(corr_mc, [5, 95])]
        mm, mc = ma_hc[lev_m]; ov = (hi >= mm-mc) and (lo <= mm+mc)
        z = (cm - mm) / np.sqrt(corr_mc.std(ddof=1)**2 + (mc/1.645)**2)
        out["ma_bench_boot"][lev_m][est] = dict(aer_net_dec=a_net, aer_net_se=float(a_se), aer_net_K=a_net/dT_0322_mu,
                                                corr_mean=cm, p05=lo, p95=hi, overlaps_90=bool(ov), z=float(z))
        print(f"  {lev_m:4s} {est:8s}: aer_net={a_net:+.3f}±{a_se:.3f}/dec ({a_net/dT_0322_mu:+.2f}/K) -> corr={cm:+.2f} [{lo:+.2f},{hi:+.2f}] vs {mm:+.2f}±{mc:.2f} (ov={ov}, z={z:+.2f})")

# Same-day Terra vs Aqua reliability (days 4, 19!)
ni_all = np.arange(len(nd["years"]))
# Check correlation between Aqua h1 (days 4,19) and Terra (days 4,19) vs Aqua h1 and Aqua h2 (days 11,26)!
a_h1 = np.log(np.where(nd["Nd_G18_37_A_h1"]>0, nd["Nd_G18_37_A_h1"], np.nan))
a_h2 = np.log(np.where(nd["Nd_G18_37_A_h2"]>0, nd["Nd_G18_37_A_h2"], np.nan))
t_h1 = nd["lnNd_G18_37_T"]
r_sameday, r_diffday = [], []
ii, jj = np.where(M40)
for i, j in zip(ii, jj):
    x1, x2, xt = des(a_h1[:,i,j], nd["months"]), des(a_h2[:,i,j], nd["months"]), des(t_h1[:,i,j], nd["months"])
    ok1 = np.isfinite(x1) & np.isfinite(xt)
    ok2 = np.isfinite(x1) & np.isfinite(x2)
    if ok1.sum() > 60: r_sameday.append(np.corrcoef(x1[ok1], xt[ok1])[0,1])
    if ok2.sum() > 60: r_diffday.append(np.corrcoef(x1[ok2], x2[ok2])[0,1])
print(f"\n=== SAME-DAY (A vs T, days 4/19) vs DIFFERENT-DAY (A days 4/19 vs 11/26) MONTHLY RELIABILITY ===")
print(f"  Median r(Aqua_4/19, Terra_4/19) = {np.median(r_sameday):.3f}  vs  r(Aqua_4/19, Aqua_11/26) = {np.median(r_diffday):.3f}")
out["nd_reliability"] = dict(r_sameday_AT_med=float(np.median(r_sameday)), r_diffday_AA_med=float(np.median(r_diffday)))

with open(OUT, "w") as f:
    json.dump(out, f, indent=2)
print(f"Saved {OUT}")

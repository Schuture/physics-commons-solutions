#!/usr/bin/env python3
"""Exact whole-region moving-block bootstrap (block=12 mo, B=2000, preserving
spatial + temporal correlation and exact SW+LW covariance) for PC-013839 Route 1:
  - G18 across all cloud heights (low_unobsc, low_raw, mid, high, tot; SW, LW, exact Net)
  - All 6 Gryspeerdt et al. (2022) Nd retrievals (BR17, G18, Z18, Q06, all_37 Aqua
    with OLS and same-day Terra-IV + first-stage partial r, plus Terra G18 OLS)
  - Separate uncertainty propagation: (a) sampling-only (fixed lnNd trend, single
    retrieval) vs (b) + lnNd trend NW-12 SE, plus domain (0-land) and Yuan daily-Nd scaling
  - Retrieval-screening bias diagnostic: regressing (lnNd_alg - lnNd_G18) on ISCCP
    unobscured low-cloud fraction and log optical depth (6 meteo controls).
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
swa = (1 - 0.06 / 0.5) * swr[..., 0] + (0.06 / 0.5) * swr[..., 1]
wk = np.cos(np.deg2rad(kl)).reshape(36, 2)
sw36 = (swa.reshape(12, 7, 7, 36, 2) * wk).sum(-1) / wk.sum(-1)
lw36 = (lwr.reshape(12, 7, 7, 36, 2) * wk).sum(-1) / wk.sum(-1)
PG, TG = [[0, 1], [2, 3], [4, 5, 6]], [[0, 1, 2], [3, 4], [5, 6]]
Ksw = np.zeros((12, 3, 3, 36)); Klw = np.zeros((12, 3, 3, 36))
for li, pg in enumerate(PG):
    for ti, tg in enumerate(TG):
        Ksw[:, li, ti, :] = sw36[:, tg][:, :, pg].mean((1, 2))
        Klw[:, li, ti, :] = lw36[:, tg][:, :, pg].mean((1, 2))

iy, im = isc["years"].astype(int), isc["months"].astype(int)
tm = (iy >= 2003) & (iy <= 2017)
yrs, mos = iy[tm], im[tm]
mi = mos - 1
cf = isc["cf_3x3"][tm].astype(float)
tau3 = isc["tau_3x3"][tm].astype(float)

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
        y = f[:, j]; ok = np.isfinite(y)
        if ok.sum() < 12: continue
        x = t[ok] - t[ok].mean(); yc = y[ok] - y[ok].mean()
        o[ok, j] = yc - (x @ yc) / (x @ x) * x
    return o.reshape(s)

# Build radiative fields (SW, LW, and exact Net = SW + LW)
rad = {}
for li, ln in enumerate(["low_raw", "mid", "high"]):
    dc = des(cf[:, li], mos)
    rsw = np.sum(Ksw[mi, li, :, :, None] * dc, 1)
    rlw = np.sum(Klw[mi, li, :, :, None] * dc, 1)
    bad = np.any(~np.isfinite(dc), 1); rsw[bad] = np.nan; rlw[bad] = np.nan
    rad[f"{ln}_sw"] = det(rsw); rad[f"{ln}_lw"] = det(rlw); rad[f"{ln}_net"] = det(rsw + rlw)
U = np.nansum(cf[:, 1:], axis=(1, 2)) / 100.0
F = 1.0 - U; okF = (F >= 0.10) & np.isfinite(F)
LR = np.where(okF[:, None], cf[:, 0] / np.where(okF[:, None], F[:, None], 1.0), np.nan)
LR = np.where(np.nansum(LR, 1)[:, None] <= 105.0, LR, np.nan)
dLR = des(LR, mos)
Fb = np.clip(np.array([np.nanmean(np.where(okF[mos == m], F[mos == m], np.nan), 0) for m in range(1, 13)]), 0, 1)
dCu = dLR * Fb[mi, None]
rswu = np.sum(Ksw[mi, 0, :, :, None] * dCu, 1)
rlwu = np.sum(Klw[mi, 0, :, :, None] * dCu, 1)
bad = np.any(~np.isfinite(dCu), 1); rswu[bad] = np.nan; rlwu[bad] = np.nan
rad["low_unobsc_sw"] = det(rswu); rad["low_unobsc_lw"] = det(rlwu); rad["low_unobsc_net"] = det(rswu + rlwu)
rad["tot_sw"] = rad["low_raw_sw"] + rad["mid_sw"] + rad["high_sw"]
rad["tot_lw"] = rad["low_raw_lw"] + rad["mid_lw"] + rad["high_lw"]
rad["tot_net"] = rad["tot_sw"] + rad["tot_lw"]

# Unobscured low-cloud fraction (0..1) and cloud-amount-weighted log optical depth for retrieval-bias check
cf_lu = np.where(np.all(np.isfinite(LR), 1), np.sum(LR, 1) / 100.0, np.nan)
w_tau = np.where(np.isfinite(cf[:, 0]) & np.isfinite(tau3[:, 0]) & (cf[:, 0] > 0), cf[:, 0], 0.0)
tau_low = np.where(w_tau.sum(1) > 0,
                   (w_tau * np.where(w_tau > 0, tau3[:, 0], 0.0)).sum(1) / np.where(w_tau.sum(1) > 0, w_tau.sum(1), 1.0),
                   np.nan)
lntau_low = np.log(np.where(tau_low > 0.1, tau_low, np.nan))

# Align meteo
ym_r = {(int(y), int(m)): i for i, (y, m) in enumerate(zip(re["years"], re["months"]))}
ym_n = {(int(y), int(m)): i for i, (y, m) in enumerate(zip(nd["years"], nd["months"]))}
ri = np.array([ym_r[(int(y), int(m))] for y, m in zip(yrs, mos)])
ni = np.array([ym_n[(int(y), int(m))] for y, m in zip(yrs, mos)])
keys = ["sst_ersst", "ncep1_eis", "ncep1_tadv", "ncep1_rh700", "ncep1_omega700", "ncep1_ws"]
Xm = np.stack([re[k][ri].astype(float) for k in keys], 1)

def panel_boot_gen(X_full, Z_full, y_arr, mask, use_iv=False, block_len=12, B=2000, seed=7, return_all=False):
    ii, jj = np.where(mask)
    Tm, K = X_full.shape[0], X_full.shape[1]
    ZtX_t = np.zeros((Tm, K, K)); Zty_t = np.zeros((Tm, K))
    N_obs = 0
    for i, j in zip(ii, jj):
        y = y_arr[:, i, j]; X = X_full[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(X), 1)
        Z = Z_full[:, :, i, j] if use_iv else X
        if use_iv: ok &= np.all(np.isfinite(Z), 1)
        if ok.sum() < 48: continue
        N_obs += int(ok.sum())
        w = W2[i, j]; ts = np.where(ok)[0]
        Xo, Zo, yo = X[ok], Z[ok], y[ok]
        ZtX_t[ts] += w * (Zo[:, :, None] * Xo[:, None, :])
        Zty_t[ts] += w * (Zo * yo[:, None])
    b_vec = np.linalg.solve(ZtX_t.sum(0), Zty_t.sum(0))
    b_pt = float(b_vec[-1])
    rng = np.random.default_rng(seed)
    nb = int(np.ceil(Tm / block_len)); ms = Tm - block_len + 1
    draws = np.empty((B, K)) if return_all else np.empty(B)
    for bi in range(B):
        idx = np.concatenate([np.arange(s, s + block_len) for s in rng.integers(0, ms, nb)])[:Tm]
        sol = np.linalg.solve(ZtX_t[idx].sum(0), Zty_t[idx].sum(0))
        if return_all:
            draws[bi] = sol
        else:
            draws[bi] = sol[-1]
    if return_all:
        return b_vec, draws.std(axis=0, ddof=1), N_obs
    part_r = None
    if use_iv:
        X_all, Z_all, W_all = [], [], []
        for i, j in zip(ii, jj):
            y = y_arr[:, i, j]; X = X_full[:, :, i, j]; Z = Z_full[:, :, i, j]
            ok = np.isfinite(y) & np.all(np.isfinite(X), 1) & np.all(np.isfinite(Z), 1)
            if ok.sum() < 48: continue
            X_all.append(X[ok]); Z_all.append(Z[ok]); W_all.append(np.full(ok.sum(), W2[i, j]))
        Xa_p = np.vstack(X_all); Za_p = np.vstack(Z_all); sw = np.sqrt(np.concatenate(W_all))
        Xm_w = Xa_p[:, :-1] * sw[:, None]; xe_w = Xa_p[:, -1] * sw; ze_w = Za_p[:, -1] * sw
        rx = xe_w - Xm_w @ np.linalg.lstsq(Xm_w, xe_w, rcond=None)[0]
        rz = ze_w - Xm_w @ np.linalg.lstsq(Xm_w, ze_w, rcond=None)[0]
        part_r = float((rx @ rz) / np.sqrt((rx @ rx) * (rz @ rz)))
    return b_pt, float(draws.std(ddof=1)), [float(x) for x in np.percentile(draws, [5, 95])], N_obs, part_r

def nd_trend_boot(vkey, block_len=12, B=2000, seed=31):
    arr = nd[vkey].astype(float); yrs_n = nd["years"]; mos_n = nd["months"]
    t_yr = yrs_n + (mos_n - 0.5) / 12.0
    sa = des(arr, mos_n)
    ts = np.array([(W2[M40 & np.isfinite(sa[ti])] * sa[ti][M40 & np.isfinite(sa[ti])]).sum() /
                   W2[M40 & np.isfinite(sa[ti])].sum() for ti in range(len(yrs_n))])
    x = t_yr - t_yr.mean(); y = ts - ts.mean()
    b_pt = float((x @ y) / (x @ x) * 10.0)
    resid = y - (x @ y) / (x @ x) * x
    rng = np.random.default_rng(seed)
    Tm = len(ts); nb = int(np.ceil(Tm / block_len)); ms = Tm - block_len + 1
    draws = np.empty(B)
    for bi in range(B):
        idx = np.concatenate([np.arange(s, s + block_len) for s in rng.integers(0, ms, nb)])[:Tm]
        rb = resid[idx] - resid[idx].mean()
        draws[bi] = b_pt + float((x @ rb) / (x @ x) * 10.0)
    return b_pt, float(draws.std(ddof=1))

def mc_overlap(rng, obs_mu, obs_ci, mh_mu, mh_ci, dT_mc, aer_mc):
    NMC = len(dT_mc)
    obs_mc = rng.normal(obs_mu, obs_ci / 1.645, NMC)
    corr_mc = obs_mc - aer_mc / dT_mc
    cm = float(corr_mc.mean())
    lo, hi = [float(x) for x in np.percentile(corr_mc, [5, 95])]
    ov = (hi >= mh_mu - mh_ci) and (lo <= mh_mu + mh_ci)
    z = (cm - mh_mu) / np.sqrt(corr_mc.std(ddof=1) ** 2 + (mh_ci / 1.645) ** 2)
    return dict(corr_mean=cm, p05=lo, p95=hi, overlaps_90=bool(ov), z=float(z))

# Default G18 matrices
Xa_g18 = det(des(np.concatenate([Xm, nd["lnNd_G18_37_A"][ni, None].astype(float)], 1), mos))
Za_g18 = det(des(np.concatenate([Xm, nd["lnNd_G18_37_T"][ni, None].astype(float)], 1), mos))
tr_g18_d = prev["nd_trends"]["2003_2020"]["lnNd_G18_37_A"]["Trop_40S_40N"]
tr_nd_40 = tr_g18_d["trend_dec"]; tr_nd_40_se = tr_g18_d["se_nw12"]
dT_0322_mu = prev["ma2026_benchmark_test"]["dT_0322_mu"]
dT_0322_sd = prev["ma2026_benchmark_test"]["dT_0322_sd"]
dT_0317_mu = prev["ma2026_benchmark_test"]["dT_0317_mu"]
ocn_frac_40 = prev["area_fractions"]["ocn_frac_in_40S_40N"]
daily_nd_scale = 2.95 / abs(prev["nd_abs_trends"]["2003_2020"]["Nd_G18_37_A"]["Ocean_60S_60N"]["trend_dec"])

out = {"panel_40S_40N": {}, "block_conv_low_sw": {}}
print("=== 1. EXACT WHOLE-REGION MOVING-BLOCK BOOTSTRAP: G18 BY CLOUD HEIGHT (40S-40N ocean, B=2000, bl=12mo) ===")
for k in ["low_unobsc_sw", "low_unobsc_lw", "low_unobsc_net",
          "low_raw_sw", "low_raw_lw", "low_raw_net",
          "mid_sw", "mid_lw", "mid_net",
          "high_sw", "high_lw", "high_net",
          "tot_sw", "tot_lw", "tot_net"]:
    b_o, se_o, ci_o, n_o, _ = panel_boot_gen(Xa_g18, Za_g18, rad[k], M40, False, 12, 2000, 11)
    b_i, se_i, ci_i, n_i, pr = panel_boot_gen(Xa_g18, Za_g18, rad[k], M40, True,  12, 2000, 17)
    aer_o = b_o * tr_nd_40; aer_o_se = se_o * abs(tr_nd_40)
    aer_i = b_i * tr_nd_40; aer_i_se = se_i * abs(tr_nd_40)
    out["panel_40S_40N"][k] = dict(
        beta_ols=b_o, se_ols=se_o, ci90_ols=ci_o, aer_ols_dec=aer_o, aer_ols_se=aer_o_se, n_ols=n_o,
        beta_iv_terra=b_i, se_iv_terra=se_i, ci90_iv_terra=ci_i, aer_iv_dec=aer_i, aer_iv_se=aer_i_se,
        n_iv=n_i, first_stage_partial_r=pr,
    )
    print(f"  {k:15s}: OLS={b_o:+5.2f}±{se_o:.2f} (aer={aer_o:+.4f}±{aer_o_se:.4f}) | "
          f"Terra-IV={b_i:+5.2f}±{se_i:.2f} (aer={aer_i:+.4f}±{aer_i_se:.4f}, r1={pr:.3f})")

print("\n=== 2. BLOCK-LENGTH CONVERGENCE (low_unobsc_sw, 40S-40N, G18) ===")
for bl in [1, 3, 6, 12, 24]:
    bo, so, _, _, _ = panel_boot_gen(Xa_g18, Za_g18, rad["low_unobsc_sw"], M40, False, bl, 2000, 100 + bl)
    bi, si, _, _, _ = panel_boot_gen(Xa_g18, Za_g18, rad["low_unobsc_sw"], M40, True,  bl, 2000, 200 + bl)
    out["block_conv_low_sw"][f"bl={bl}"] = dict(ols_b=bo, ols_se=so, iv_b=bi, iv_se=si)
    print(f"  bl={bl:2d}mo: OLS SE={so:.3f}, Terra-IV SE={si:.3f}")

# Ma 2026 benchmark test by cloud height (G18) & across all 6 retrievals using EXACT SW+LW covariance Net SEs
# Note: compute all 6 retrievals FIRST so ma_bench_boot["low"] matches by_retrieval["G18"] identically!
print("\n=== 3. ALL DROPLET-NUMBER RETRIEVALS (low_unobsc, 40S-40N ocean, EXACT NET SW+LW) ===")
ma_obs = {"low": (0.49, 0.10), "mid": (-0.05, 0.01), "high": (0.11, 0.02), "tot": (0.55, 0.11)}
ma_hc  = {"low": (0.56, 0.47), "mid": (0.23, 0.17), "high": (-0.10, 0.24), "tot": (0.69, 0.53)}
rng = np.random.default_rng(2026)
NMC = 100000
dT_mc = np.clip(rng.normal(dT_0322_mu, max(dT_0322_sd, 0.015), NMC), 0.06, None)

algs = [
    ("BR17",   "lnNd_BR17_37_A", "lnNd_BR17_37_T"),
    ("G18",    "lnNd_G18_37_A",  "lnNd_G18_37_T"),
    ("Z18",    "lnNd_Z18_37_A",  "lnNd_Z18_37_T"),
    ("Q06",    "lnNd_Q06_37_A",  "lnNd_Q06_37_T"),
    ("all_37", "lnNd_all_37_A",  "lnNd_all_37_T"),
    ("G18_T",  "lnNd_G18_37_T",  None),
]
out["by_retrieval"] = {}
for name, ak, tk in algs:
    Xa = det(des(np.concatenate([Xm, nd[ak][ni, None].astype(float)], 1), mos))
    Za = det(des(np.concatenate([Xm, nd[tk][ni, None].astype(float)], 1), mos)) if tk else None
    tr_d = prev["nd_trends"]["2003_2020"][ak]["Trop_40S_40N"]
    tr_mu, tr_se_nw = tr_d["trend_dec"], tr_d["se_nw12"]
    _, tr_se_bb = nd_trend_boot(ak)
    out["by_retrieval"][name] = dict(
        nd_key=ak, terra_instr_key=tk,
        tr_lnNd_dec=tr_mu, tr_lnNd_se_nw12=tr_se_nw, tr_lnNd_se_bb12=tr_se_bb,
        estimators={},
    )
    for est, use_iv, sd in [("OLS", False, 11)] + ([("Terra_IV", True, 17)] if tk else []):
        b_sw, se_sw, _, n_o, pr = panel_boot_gen(Xa, Za, rad["low_unobsc_sw"], M40, use_iv, 12, 2000, sd)
        b_lw, se_lw, _, _, _    = panel_boot_gen(Xa, Za, rad["low_unobsc_lw"], M40, use_iv, 12, 2000, sd)
        b_nt, se_nt, ci_nt, _, _ = panel_boot_gen(Xa, Za, rad["low_unobsc_net"], M40, use_iv, 12, 2000, sd)
        aer_sw = b_sw * tr_mu; aer_lw = b_lw * tr_mu
        aer_nt = b_nt * tr_mu; aer_se_f = se_nt * abs(tr_mu)
        r_samp = mc_overlap(rng, 0.49, 0.10, 0.56, 0.47, dT_mc, rng.normal(aer_nt, aer_se_f, NMC))
        aer_tr_mc = rng.normal(b_nt, se_nt, NMC) * rng.normal(tr_mu, tr_se_nw, NMC)
        r_tr = mc_overlap(rng, 0.49, 0.10, 0.56, 0.47, dT_mc, aer_tr_mc)
        r_tr_0l = mc_overlap(rng, 0.49, 0.10, 0.56, 0.47, dT_mc, aer_tr_mc * ocn_frac_40)
        r_tr_0l_dy = mc_overlap(rng, 0.49, 0.10, 0.56, 0.47, dT_mc, aer_tr_mc * ocn_frac_40 * daily_nd_scale)
        out["by_retrieval"][name]["estimators"][est] = dict(
            n_obs=n_o, first_stage_partial_r=pr,
            beta_sw=b_sw, se_sw=se_sw, aer_sw_dec=aer_sw,
            beta_lw=b_lw, se_lw=se_lw, aer_lw_dec=aer_lw,
            beta_net=b_nt, se_net=se_nt, ci90_beta_net=ci_nt,
            aer_net_dec=aer_nt, aer_net_se_fixed_tr=aer_se_f,
            aer_net_se_with_tr=float(aer_tr_mc.std(ddof=1)),
            aer_net_K=aer_nt / dT_0322_mu,
            corr_2003_2017_dT=0.49 - aer_nt / dT_0317_mu,
            samp_only=r_samp,
            with_nd_trend=r_tr,
            with_nd_trend_zero_land=r_tr_0l,
            with_nd_trend_zero_land_daily_nd=r_tr_0l_dy,
        )
        prs = f" r1={pr:.3f}" if use_iv else ""
        print(f"  {name:6s} {est:8s}{prs}: aer_net={aer_nt:+.4f}±{aer_se_f:.4f}(+tr {aer_tr_mc.std(ddof=1):.4f}) "
              f"-> samp: {r_samp['corr_mean']:+.2f} [{r_samp['p05']:+.2f},{r_samp['p95']:+.2f}] ov={str(r_samp['overlaps_90']):5s} z={r_samp['z']:+.2f} | "
              f"+tr: [{r_tr['p05']:+.2f},{r_tr['p95']:+.2f}] ov={str(r_tr['overlaps_90']):5s} z={r_tr['z']:+.2f} | "
              f"0-land: {r_tr_0l['corr_mean']:+.2f} ov={str(r_tr_0l['overlaps_90']):5s}")

print("\n=== 4. MA 2026 BENCHMARK TEST BY CLOUD HEIGHT (G18, EXACT SW+LW COV NET SEs, 90% CI) ===")
out["ma_bench_boot"] = {}
for lev_m, lev_i in [("low", "low_unobsc"), ("mid", "mid"), ("high", "high"), ("tot", "tot")]:
    out["ma_bench_boot"][lev_m] = {}
    for est, bk, sk, bbk, bsk in [
        ("OLS",      "aer_ols_dec", "aer_ols_se", "beta_ols",      "se_ols"),
        ("Terra_IV", "aer_iv_dec",  "aer_iv_se",  "beta_iv_terra", "se_iv_terra"),
    ]:
        pnet = out["panel_40S_40N"][f"{lev_i}_net"]
        a_net = pnet[bk]; a_se = pnet[sk]
        a_se_quad = float(np.hypot(out["panel_40S_40N"][f"{lev_i}_sw"][sk], out["panel_40S_40N"][f"{lev_i}_lw"][sk]))
        if lev_m == "low":
            g18_e = out["by_retrieval"]["G18"]["estimators"][est]
            r_samp = dict(g18_e["samp_only"])
            r_tr = dict(g18_e["with_nd_trend"])
            se_with_tr = g18_e["aer_net_se_with_tr"]
        else:
            b_pt = pnet[bbk]; b_se = pnet[bsk]
            r_samp = mc_overlap(rng, ma_obs[lev_m][0], ma_obs[lev_m][1], ma_hc[lev_m][0], ma_hc[lev_m][1],
                                dT_mc, rng.normal(a_net, a_se, NMC))
            aer_tr_mc = rng.normal(b_pt, b_se, NMC) * rng.normal(tr_nd_40, tr_nd_40_se, NMC)
            r_tr = mc_overlap(rng, ma_obs[lev_m][0], ma_obs[lev_m][1], ma_hc[lev_m][0], ma_hc[lev_m][1],
                              dT_mc, aer_tr_mc)
            se_with_tr = float(aer_tr_mc.std(ddof=1))
        out["ma_bench_boot"][lev_m][est] = dict(
            aer_net_dec=a_net, aer_net_se=float(a_se), aer_net_se_quad=a_se_quad,
            aer_net_se_with_tr=se_with_tr,
            aer_net_K=a_net / dT_0322_mu,
            **r_samp,
            with_nd_trend=r_tr,
        )
        print(f"  {lev_m:4s} {est:8s}: aer={a_net:+.4f}±{a_se:.4f} (quad {a_se_quad:.4f}, +tr {se_with_tr:.4f}) "
              f"-> samp: {r_samp['corr_mean']:+.2f} [{r_samp['p05']:+.2f},{r_samp['p95']:+.2f}] (ov={r_samp['overlaps_90']}, z={r_samp['z']:+.2f}) | "
              f"+tr: [{r_tr['p05']:+.2f},{r_tr['p95']:+.2f}] (ov={r_tr['overlaps_90']}, z={r_tr['z']:+.2f})")

# Spatially resolved grid-cell moving-block bootstrap (bl=12 mo, B=1000, exact Net OLS) across all 6 retrievals
def gridcell_boot_ols(X_full, y_arr, nd_full, yrs_n, mos_n, mask, block_len=12, B=1000, seed=55):
    t_yr = yrs_n + (mos_n - 0.5) / 12.0
    sa_nd = des(nd_full.astype(float), mos_n)
    ii, jj = np.where(mask)
    Tm, K = X_full.shape[0], X_full.shape[1]
    cells = []
    for i, j in zip(ii, jj):
        y = y_arr[:, i, j]; X = X_full[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(X), 1)
        yn = sa_nd[:, i, j]; okn = np.isfinite(yn)
        if ok.sum() < 60 or okn.sum() < 108: continue
        xn = t_yr[okn] - t_yr[okn].mean(); ync = yn[okn] - yn[okn].mean()
        tr_i = float((xn @ ync) / (xn @ xn) * 10.0)
        cells.append((i, j, W2[i, j], ok, tr_i))
    Nc = len(cells)
    XtX_t = np.zeros((Tm, Nc, K, K)); Xty_t = np.zeros((Tm, Nc, K))
    w_vec = np.zeros(Nc); tr_vec = np.zeros(Nc)
    for c, (i, j, w, ok, tr_i) in enumerate(cells):
        w_vec[c] = w; tr_vec[c] = tr_i
        ts = np.where(ok)[0]
        Xo = X_full[ok, :, i, j]; yo = y_arr[ok, i, j]
        XtX_t[ts, c] = Xo[:, :, None] * Xo[:, None, :]
        Xty_t[ts, c] = Xo * yo[:, None]
    b_pt = np.linalg.solve(XtX_t.sum(0), Xty_t.sum(0)[..., None])[:, -1, 0]
    c_pt = float((w_vec * b_pt * tr_vec).sum() / w_vec.sum())
    b_mean = float((w_vec * b_pt).sum() / w_vec.sum())
    rng_g = np.random.default_rng(seed)
    nb = int(np.ceil(Tm / block_len)); ms = Tm - block_len + 1
    draws_c = np.empty(B); draws_b = np.empty(B)
    eyeK = 1e-10 * np.eye(K)[None, :, :]
    for bi in range(B):
        idx = np.concatenate([np.arange(s, s + block_len) for s in rng_g.integers(0, ms, nb)])[:Tm]
        bb = np.linalg.solve(XtX_t[idx].sum(0) + eyeK, Xty_t[idx].sum(0)[..., None])[:, -1, 0]
        draws_b[bi] = (w_vec * bb).sum() / w_vec.sum()
        draws_c[bi] = (w_vec * bb * tr_vec).sum() / w_vec.sum()
    return Nc, b_mean, float(draws_b.std(ddof=1)), c_pt, float(draws_c.std(ddof=1))

print("\n=== 4b. SPATIALLY RESOLVED GRID-CELL BLOCK-BOOT (bl=12, B=1000, EXACT NET OLS, fixed local tr_i) ===")
out["gridcell_boot_by_retrieval"] = {}
for name, ak, _ in algs:
    Xa = det(des(np.concatenate([Xm, nd[ak][ni, None].astype(float)], 1), mos))
    Nc, bm, bse, cm, cse = gridcell_boot_ols(Xa, rad["low_unobsc_net"], nd[ak], nd["years"], nd["months"], M40)
    r_gc = mc_overlap(rng, 0.49, 0.10, 0.56, 0.47, dT_mc, rng.normal(cm, cse, NMC))
    out["gridcell_boot_by_retrieval"][name] = dict(
        n_cells=Nc, beta_grid_mean=bm, beta_grid_se=bse,
        aer_grid_net_dec=cm, aer_grid_net_se=cse, aer_grid_net_K=cm / dT_0322_mu,
        samp_only=r_gc,
    )
    print(f"  {name:6s} (Nc={Nc}): beta={bm:+.2f}±{bse:.2f} | aer={cm:+.4f}±{cse:.4f} -> "
          f"corr={r_gc['corr_mean']:+.2f} [{r_gc['p05']:+.2f},{r_gc['p95']:+.2f}] ov={str(r_gc['overlaps_90']):5s} z={r_gc['z']:+.2f}")

# High-CF/High-EIS (stratocumulus) vs Low-CF/Low-EIS (broken trade-cumulus) regime split
print("\n=== 4c. STRATOCUMULUS vs TRADE-CUMULUS REGIME SPLIT (panel OLS exact Net beta) ===")
cf_lu_bar = np.nanmean(cf_lu, axis=0)
eis_bar = np.nanmean(re["ncep1_eis"][ri].astype(float), axis=0)
med_cf = float(np.nanmedian(cf_lu_bar[M40]))
med_eis = float(np.nanmedian(eis_bar[M40]))
M_hi_cf = M40 & (cf_lu_bar >= med_cf); M_lo_cf = M40 & (cf_lu_bar < med_cf)
M_hi_eis = M40 & (eis_bar >= med_eis); M_lo_eis = M40 & (eis_bar < med_eis)
def _panel_beta_only(X_full, y_arr, mask):
    ii, jj = np.where(mask); K = X_full.shape[1]
    XtX = np.zeros((K, K)); Xty = np.zeros(K)
    for i, j in zip(ii, jj):
        y = y_arr[:, i, j]; X = X_full[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(X), 1)
        if ok.sum() < 48: continue
        w = W2[i, j]; Xo = X[ok]; yo = y[ok]
        XtX += w * (Xo.T @ Xo); Xty += w * (Xo.T @ yo)
    return float(np.linalg.solve(XtX, Xty)[-1])

out["regime_split_net"] = dict(median_cf_low=med_cf, median_eis_K=med_eis, by_alg={})
for name, ak in [("BR17", "lnNd_BR17_37_A"), ("G18", "lnNd_G18_37_A"), ("Z18", "lnNd_Z18_37_A"),
                 ("Q06", "lnNd_Q06_37_A"), ("all_37", "lnNd_all_37_A")]:
    Xa = det(des(np.concatenate([Xm, nd[ak][ni, None].astype(float)], 1), mos))
    b_hc = _panel_beta_only(Xa, rad["low_unobsc_net"], M_hi_cf)
    b_lc = _panel_beta_only(Xa, rad["low_unobsc_net"], M_lo_cf)
    b_he = _panel_beta_only(Xa, rad["low_unobsc_net"], M_hi_eis)
    b_le = _panel_beta_only(Xa, rad["low_unobsc_net"], M_lo_eis)
    out["regime_split_net"]["by_alg"][name] = dict(
        high_cf_beta_net=b_hc, low_cf_beta_net=b_lc, high_eis_beta_net=b_he, low_eis_beta_net=b_le,
    )
g_hc = out["regime_split_net"]["by_alg"]["G18"]["high_cf_beta_net"]
g_lc = out["regime_split_net"]["by_alg"]["G18"]["low_cf_beta_net"]
g_he = out["regime_split_net"]["by_alg"]["G18"]["high_eis_beta_net"]
g_le = out["regime_split_net"]["by_alg"]["G18"]["low_eis_beta_net"]
for name, d_r in out["regime_split_net"]["by_alg"].items():
    d_r["ratio_vs_G18_high_cf"] = d_r["high_cf_beta_net"] / g_hc
    d_r["ratio_vs_G18_low_cf"] = d_r["low_cf_beta_net"] / g_lc
    d_r["ratio_vs_G18_high_eis"] = d_r["high_eis_beta_net"] / g_he
    d_r["ratio_vs_G18_low_eis"] = d_r["low_eis_beta_net"] / g_le
    print(f"  {name:6s}: High-CF={d_r['high_cf_beta_net']:+.2f} ({d_r['ratio_vs_G18_high_cf']:.2f}x G18) | "
          f"Low-CF={d_r['low_cf_beta_net']:+.2f} ({d_r['ratio_vs_G18_low_cf']:.2f}x G18) | "
          f"High-EIS={d_r['high_eis_beta_net']:+.2f} | Low-EIS={d_r['low_eis_beta_net']:+.2f}")

# Domain (land+ocean, zero land ACI) and daily-Nd scaling summary (Route 1 G18 vs Route 3 Twomey)
tw_40_ocn = prev["route3_twomey"]["scenarios"]["Twomey_only_Tat065"]["dF_40S_40N_ocn"]
g18_ols_aer = out["by_retrieval"]["G18"]["estimators"]["OLS"]["aer_net_dec"]
g18_iv_aer  = out["by_retrieval"]["G18"]["estimators"]["Terra_IV"]["aer_net_dec"]
out["domain_and_daily_nd_scaling"] = dict(
    ocn_frac_40=ocn_frac_40,
    daily_nd_scale_yuan=daily_nd_scale,
    route1_g18_ols_all_dec=g18_ols_aer * ocn_frac_40,
    route1_g18_ols_all_corr=0.49 - (g18_ols_aer * ocn_frac_40) / dT_0322_mu,
    route1_g18_iv_all_dec=g18_iv_aer * ocn_frac_40,
    route1_g18_iv_all_corr=0.49 - (g18_iv_aer * ocn_frac_40) / dT_0322_mu,
    route1_g18_ols_all_daily_dec=g18_ols_aer * ocn_frac_40 * daily_nd_scale,
    route1_g18_ols_all_daily_corr=0.49 - (g18_ols_aer * ocn_frac_40 * daily_nd_scale) / dT_0322_mu,
    route3_twomey_all_daily_dec=tw_40_ocn * ocn_frac_40 * daily_nd_scale,
    route3_twomey_all_daily_K=(tw_40_ocn * ocn_frac_40 * daily_nd_scale) / dT_0322_mu,
    route3_twomey_all_daily_corr=0.49 - (tw_40_ocn * ocn_frac_40 * daily_nd_scale) / dT_0322_mu,
)

# Retrieval-screening bias diagnostic: Delta_alg = lnNd_alg - lnNd_G18 vs ISCCP CF_low & ln(tau_low)
print("\n=== 5. RETRIEVAL-SCREENING BIAS DIAGNOSTIC: Delta = lnNd_alg - lnNd_G18 (6 meteo ctrl, bl=12mo, B=2000) ===")
g18_a = nd["lnNd_G18_37_A"][ni].astype(float)
X_cf = det(des(np.concatenate([Xm, cf_lu[:, None]], 1), mos))
X_tau = det(des(np.concatenate([Xm, lntau_low[:, None]], 1), mos))
out["retrieval_bias_diagnostic"] = {}
for name, ak in [("BR17", "lnNd_BR17_37_A"), ("Z18", "lnNd_Z18_37_A"), ("Q06", "lnNd_Q06_37_A"), ("all_37", "lnNd_all_37_A")]:
    delta_raw = nd[ak][ni].astype(float) - g18_a
    delta_y = det(des(delta_raw, mos))
    b_cf, se_cf, _, n_cf, _ = panel_boot_gen(X_cf, None, delta_y, M40, False, 12, 2000, 41)
    b_tau, se_tau, _, n_tau, _ = panel_boot_gen(X_tau, None, delta_y, M40, False, 12, 2000, 42)
    X_joint = det(des(np.concatenate([Xm, g18_a[:, None], delta_raw[:, None]], 1), mos))
    b_vec, se_vec, n_j = panel_boot_gen(X_joint, None, rad["low_unobsc_sw"], M40, False, 12, 2000, 43, return_all=True)
    out["retrieval_bias_diagnostic"][name] = dict(
        dDelta_dCF_low=b_cf, se_dDelta_dCF_low=se_cf, n_cf=n_cf,
        dDelta_dlntau_low=b_tau, se_dDelta_dlntau_low=se_tau, n_tau=n_tau,
        joint_dRSW_dlnNd_G18=float(b_vec[-2]), se_joint_dRSW_dlnNd_G18=float(se_vec[-2]),
        joint_dRSW_dDelta=float(b_vec[-1]), se_joint_dRSW_dDelta=float(se_vec[-1]),
        n_joint=n_j,
    )
    print(f"  {name:6s} - G18: dDelta/dCF={b_cf:+.3f}±{se_cf:.3f} | dDelta/dln(tau)={b_tau:+.3f}±{se_tau:.3f} | "
          f"joint dR_SW/dG18={b_vec[-2]:+.2f}±{se_vec[-2]:.2f}, dR_SW/dDelta={b_vec[-1]:+.2f}±{se_vec[-1]:.2f}")

# 5b. 2.1 um vs 3.7 um wavelength-consistency test across all 5 Aqua & Terra algorithms
print("\n=== 5b. 2.1 um vs 3.7 um WAVELENGTH-CONSISTENCY TEST (40S-40N ocean, low_unobsc exact Net) ===")
def _nd_trend_nw12(vkey):
    arr = nd[vkey].astype(float); yrs_n = nd["years"]; mos_n = nd["months"]
    t_yr = yrs_n + (mos_n - 0.5) / 12.0; sa = des(arr, mos_n)
    ts = np.array([(W2[M40 & np.isfinite(sa[ti])] * sa[ti][M40 & np.isfinite(sa[ti])]).sum() /
                   W2[M40 & np.isfinite(sa[ti])].sum() for ti in range(len(yrs_n))])
    x = t_yr - t_yr.mean(); y = ts - ts.mean(); sxx = x @ x; b = (x @ y) / sxx
    r = y - b * x; s = x * r; L = 12
    om = s @ s + sum(2 * (1 - l / (L + 1)) * (s[l:] @ s[:-l]) for l in range(1, L + 1))
    return float(b * 10.0), float(np.sqrt(max(om, 0.0)) / sxx * 10.0)

out["wavelength_21_vs_37"] = {}
for alg in ["BR17", "G18", "Z18", "Q06", "all"]:
    k37, k21, t21 = f"lnNd_{alg}_37_A", f"lnNd_{alg}_21_A", f"lnNd_{alg}_21_T"
    if k21 not in nd.files: continue
    tr21, se21 = _nd_trend_nw12(k21)
    X21 = det(des(np.concatenate([Xm, nd[k21][ni, None].astype(float)], 1), mos))
    Z21 = det(des(np.concatenate([Xm, nd[t21][ni, None].astype(float)], 1), mos))
    b21_o, s21_o, _, n21_o, _ = panel_boot_gen(X21, Z21, rad["low_unobsc_net"], M40, False, 12, 2000, 11)
    b21_i, s21_i, _, n21_i, r21 = panel_boot_gen(X21, Z21, rad["low_unobsc_net"], M40, True,  12, 2000, 17)
    dw = det(des(nd[k21][ni].astype(float) - nd[k37][ni].astype(float), mos))
    bdw_cf, sdw_cf, _, _, _ = panel_boot_gen(X_cf, None, dw, M40, False, 12, 2000, 41)
    a21_o = b21_o * tr21; a21_i = b21_i * tr21
    r21_o_f = mc_overlap(rng, 0.49, 0.10, 0.56, 0.47, dT_mc, rng.normal(a21_o, s21_o * abs(tr21), NMC))
    r21_o_t = mc_overlap(rng, 0.49, 0.10, 0.56, 0.47, dT_mc, rng.normal(b21_o, s21_o, NMC) * rng.normal(tr21, se21, NMC))
    r21_i_f = mc_overlap(rng, 0.49, 0.10, 0.56, 0.47, dT_mc, rng.normal(a21_i, s21_i * abs(tr21), NMC))
    r21_i_t = mc_overlap(rng, 0.49, 0.10, 0.56, 0.47, dT_mc, rng.normal(b21_i, s21_i, NMC) * rng.normal(tr21, se21, NMC))
    out["wavelength_21_vs_37"][alg] = dict(
        tr_lnNd_21_dec=tr21, tr_lnNd_21_se_nw12=se21,
        beta_net_21_ols=b21_o, se_net_21_ols=s21_o, aer_net_21_ols_dec=a21_o,
        samp_only_ols=r21_o_f, with_nd_trend_ols=r21_o_t,
        beta_net_21_iv=b21_i, se_net_21_iv=s21_i, aer_net_21_iv_dec=a21_i, first_stage_r_21=r21,
        samp_only_iv=r21_i_f, with_nd_trend_iv=r21_i_t,
        d_21_minus_37_dCF=bdw_cf, se_d_21_minus_37_dCF=sdw_cf,
    )
    print(f"  {alg:4s} 2.1um: tr={tr21*100:+.2f}±{se21*100:.2f}% | OLS b={b21_o:+.2f}±{s21_o:.2f} aer={a21_o:+.3f} -> {r21_o_t['corr_mean']:+.2f} [{r21_o_t['p05']:+.2f},{r21_o_t['p95']:+.2f}] ov={r21_o_t['overlaps_90']} | "
          f"IV b={b21_i:+.2f}±{s21_i:.2f} aer={a21_i:+.3f} -> {r21_i_t['corr_mean']:+.2f} [{r21_i_t['p05']:+.2f},{r21_i_t['p95']:+.2f}] ov={r21_i_t['overlaps_90']} | d(21-37)/dCF={bdw_cf:+.3f}±{sdw_cf:.3f}")

# 5c. Cross-retrieval sensitivity for total/mid/high clouds, NCEP-2 meteo, and SST NW-12 SE
print("\n=== 5c. CROSS-RETRIEVAL SENSITIVITY: tot/mid/high, NCEP-2 METEO, AND SST NW-12 SE ===")
Xm2 = np.stack([re[k][ri].astype(float) for k in ["sst_ersst", "ncep2_eis", "ncep2_tadv", "ncep2_rh700", "ncep2_omega700", "ncep2_ws"]], 1)
dT_nw12 = float(np.mean([prev["sst_trends"]["2003_2022"][s]["40S_40N"]["se_nw12"] for s in ["ersst", "oisst", "cobe2"]]))
dT_mc_nw = np.clip(rng.normal(dT_0322_mu, dT_nw12, NMC), 0.05, None)
out["cross_retrieval_robustness"] = dict(dT_se_nw12_mean=dT_nw12, by_alg={})
for name, ak in [("BR17", "lnNd_BR17_37_A"), ("G18", "lnNd_G18_37_A"), ("Z18", "lnNd_Z18_37_A"),
                 ("Q06", "lnNd_Q06_37_A"), ("all_37", "lnNd_all_37_A")]:
    tr_d = prev["nd_trends"]["2003_2020"][ak]["Trop_40S_40N"]
    tr_mu, tr_se = tr_d["trend_dec"], tr_d["se_nw12"]
    Xa1 = det(des(np.concatenate([Xm, nd[ak][ni, None].astype(float)], 1), mos))
    Xa2 = det(des(np.concatenate([Xm2, nd[ak][ni, None].astype(float)], 1), mos))
    b2, s2, _, _, _ = panel_boot_gen(Xa2, None, rad["low_unobsc_net"], M40, False, 12, 2000, 11)
    a2 = b2 * tr_mu
    r_n2 = mc_overlap(rng, 0.49, 0.10, 0.56, 0.47, dT_mc, rng.normal(b2, s2, NMC) * rng.normal(tr_mu, tr_se, NMC))
    # SST NW-12 SE + Nd-trend SE for NCEP-1 low_unobsc OLS
    e1 = out["by_retrieval"][name]["estimators"]["OLS"]
    r_sst_nw = mc_overlap(rng, 0.49, 0.10, 0.56, 0.47, dT_mc_nw,
                          rng.normal(e1["beta_net"], e1["se_net"], NMC) * rng.normal(tr_mu, tr_se, NMC))
    # tot, mid, high under NCEP-1 OLS (+Nd-trend SE)
    lev_res = {}
    for lm, li in [("mid", "mid"), ("high", "high"), ("tot", "tot")]:
        bl, sl, _, _, _ = panel_boot_gen(Xa1, None, rad[f"{li}_net"], M40, False, 12, 2000, 11)
        al = bl * tr_mu
        rl = mc_overlap(rng, ma_obs[lm][0], ma_obs[lm][1], ma_hc[lm][0], ma_hc[lm][1],
                        dT_mc, rng.normal(bl, sl, NMC) * rng.normal(tr_mu, tr_se, NMC))
        lev_res[lm] = dict(beta_net=bl, se_net=sl, aer_net_dec=al, with_nd_trend=rl)
    out["cross_retrieval_robustness"]["by_alg"][name] = dict(
        ncep2_low_unobsc_ols=dict(beta_net=b2, se_net=s2, aer_net_dec=a2, with_nd_trend=r_n2),
        low_unobsc_with_nd_trend_and_sst_nw12=r_sst_nw,
        levels_ncep1_ols=lev_res,
    )
    print(f"  {name:6s}: NCEP2_low={a2:+.3f}->{r_n2['corr_mean']:+.2f} [{r_n2['p05']:+.2f},{r_n2['p95']:+.2f}] ov={r_n2['overlaps_90']} | "
          f"+SST_NW12=[{r_sst_nw['p05']:+.2f},{r_sst_nw['p95']:+.2f}] ov={r_sst_nw['overlaps_90']} | "
          f"tot={lev_res['tot']['with_nd_trend']['corr_mean']:+.2f} [{lev_res['tot']['with_nd_trend']['p05']:+.2f},{lev_res['tot']['with_nd_trend']['p95']:+.2f}] ov={lev_res['tot']['with_nd_trend']['overlaps_90']}")

# 5d. Basin-by-basin low-cloud SW aerosol trends vs Zelinka et al. (2026) (NP ~0.3, NA ~0.4 W m^-2/dec)
print("\n=== 5d. BASIN-BY-BASIN LOW-CLOUD SW AEROSOL TREND vs ZELINKA ET AL. (2026) ===")
BASINS = {
    "NP_10_50N":  (LAT2 >= 10)  & (LAT2 <= 50) & ((LON2 >= 130) | (LON2 <= -110)) & OCN,
    "NA_10_50N":  (LAT2 >= 10)  & (LAT2 <= 50) & (LON2 >= -80) & (LON2 <= -10) & OCN,
    "NH_0_40N":   (LAT2 >= 0)   & (LAT2 <= 40) & OCN,
    "SH_40S_0":   (LAT2 >= -40) & (LAT2 <= 0)  & OCN,
    "SEP_10_30S": (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -110) & (LON2 <= -70) & OCN,
}
f_liq_low = np.nanmean(np.nansum(isc["cf_liq_3x3"][tm, 0], axis=1), axis=0) / 100.0
liq_c = isc["cf_3x3"][tm, 0]; liq_t = isc["tau_3x3"][tm, 0]
num_t = np.nansum(np.where(np.isfinite(liq_c) & np.isfinite(liq_t), liq_c * liq_t, 0.0), axis=(0, 1))
den_t = np.nansum(np.where(np.isfinite(liq_c) & np.isfinite(liq_t), liq_c, 0.0), axis=(0, 1))
tau_bar = np.where(den_t > 0, num_t / np.where(den_t > 0, den_t, 1.0), 6.0)
A_c = tau_bar / (tau_bar + 7.7)
S_lat = 340.25 * (1.0 - 0.482 * 0.5 * (3.0 * np.sin(np.deg2rad(LAT2)) ** 2 - 1.0))
t_yr_n = nd["years"] + (nd["months"] - 0.5) / 12.0
sa_g18_full = des(nd["lnNd_G18_37_A"].astype(float), nd["months"])
tr_map_g18 = np.full((36, 72), np.nan)
for i in range(36):
    for j in range(72):
        y = sa_g18_full[:, i, j]; ok = np.isfinite(y)
        if ok.sum() < 108: continue
        x = t_yr_n[ok] - t_yr_n[ok].mean(); yc = y[ok] - y[ok].mean()
        tr_map_g18[i, j] = (x @ yc) / (x @ x) * 10.0
dF_tw_map = -S_lat * 0.65 * f_liq_low * (A_c * (1.0 - A_c) / 3.0) * tr_map_g18

out["basin_comparison_sw"] = {}
for bname, bmask in BASINS.items():
    m_tw = bmask & np.isfinite(dF_tw_map)
    tw_val = float((W2[m_tw] * dF_tw_map[m_tw]).sum() / W2[m_tw].sum())
    out["basin_comparison_sw"][bname] = dict(route3_twomey_g18=tw_val, route3_twomey_lwp_neg015=tw_val * 0.625, route1={})
    for alg, ak, tk in [("BR17", "lnNd_BR17_37_A", "lnNd_BR17_37_T"), ("G18", "lnNd_G18_37_A", "lnNd_G18_37_T"),
                        ("Q06", "lnNd_Q06_37_A", "lnNd_Q06_37_T"), ("all_37", "lnNd_all_37_A", "lnNd_all_37_T")]:
        sa_a = des(nd[ak].astype(float), nd["months"])
        ts_a = np.array([(W2[bmask & np.isfinite(sa_a[t])] * sa_a[t][bmask & np.isfinite(sa_a[t])]).sum() /
                         W2[bmask & np.isfinite(sa_a[t])].sum() for t in range(len(t_yr_n))])
        x = t_yr_n - t_yr_n.mean(); tr_b = float((x @ (ts_a - ts_a.mean())) / (x @ x) * 10.0)
        Xa = det(des(np.concatenate([Xm, nd[ak][ni, None].astype(float)], 1), mos))
        Za = det(des(np.concatenate([Xm, nd[tk][ni, None].astype(float)], 1), mos))
        bo, so, _, _, _ = panel_boot_gen(Xa, Za, rad["low_unobsc_sw"], bmask, False, 12, 1000, 11)
        bi, si, _, _, _ = panel_boot_gen(Xa, Za, rad["low_unobsc_sw"], bmask, True,  12, 1000, 17)
        out["basin_comparison_sw"][bname]["route1"][alg] = dict(
            tr_lnNd_dec=tr_b, beta_sw_ols=bo, se_ols=so, aer_sw_ols=bo * tr_b, aer_sw_ols_se=so * abs(tr_b),
            beta_sw_iv=bi, se_iv=si, aer_sw_iv=bi * tr_b, aer_sw_iv_se=si * abs(tr_b),
        )
    g18b = out["basin_comparison_sw"][bname]["route1"]["G18"]
    print(f"  {bname:10s}: G18 OLS={g18b['aer_sw_ols']:+.3f}±{g18b['aer_sw_ols_se']:.3f}, IV={g18b['aer_sw_iv']:+.3f}±{g18b['aer_sw_iv_se']:.3f} | "
          f"Twomey={tw_val:+.3f} (LWP=-0.15: {tw_val*0.625:+.3f}) W/m2/dec")

# Same-day Terra vs Aqua reliability (days 4, 19) vs different-day Aqua (days 4/19 vs 11/26)
a_h1 = np.log(np.where(nd["Nd_G18_37_A_h1"] > 0, nd["Nd_G18_37_A_h1"], np.nan))
a_h2 = np.log(np.where(nd["Nd_G18_37_A_h2"] > 0, nd["Nd_G18_37_A_h2"], np.nan))
t_h1 = nd["lnNd_G18_37_T"]
r_sameday, r_diffday = [], []
ii, jj = np.where(M40)
for i, j in zip(ii, jj):
    x1, x2, xt = des(a_h1[:, i, j], nd["months"]), des(a_h2[:, i, j], nd["months"]), des(t_h1[:, i, j], nd["months"])
    ok1 = np.isfinite(x1) & np.isfinite(xt)
    ok2 = np.isfinite(x1) & np.isfinite(x2)
    if ok1.sum() > 60: r_sameday.append(np.corrcoef(x1[ok1], xt[ok1])[0, 1])
    if ok2.sum() > 60: r_diffday.append(np.corrcoef(x1[ok2], x2[ok2])[0, 1])
print(f"\n=== 6. SAME-DAY (A vs T, days 4/19) vs DIFFERENT-DAY (A days 4/19 vs 11/26) RELIABILITY ===")
print(f"  Median r(Aqua_4/19, Terra_4/19) = {np.median(r_sameday):.3f}  vs  r(Aqua_4/19, Aqua_11/26) = {np.median(r_diffday):.3f}")
out["nd_reliability"] = dict(r_sameday_AT_med=float(np.median(r_sameday)), r_diffday_AA_med=float(np.median(r_diffday)))

with open(OUT, "w") as f:
    json.dump(out, f, indent=2)
print(f"Saved {OUT}")

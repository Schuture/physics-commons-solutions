#!/usr/bin/env python3
"""
Master analysis script for PC-006011:
  - Propagator analytical vs discrete FFT verification (Puosi et al. 2014)
  - Quasistatic avalanche statics (tau, d_f, theta, xmin) and dynamics
    (z_cut, z_quantiles, z/df, delta=df/z, nu_T, activity profiles, xi_excite, xi_marginal)
  - Exact L-D_T crossover collapse for compressible overdamped diffusive Eshelby EPM
  - Finite-strain-rate flow curves, FSS collapses (beta, nu, beta/nu), stress fluctuations (phi),
    quiescence scaling (x), and temporal power-spectrum collapses S_A(omega) (Clemmer 2021 I & II)
"""
import glob, os, sys
import numpy as np
from scipy.optimize import minimize

QS_DIR  = ".tmp/PC-006011/qs_data"
FSR_DIR = ".tmp/PC-006011/fsr_clean"

def load_aval(fn):
    rows = []
    with open(fn) as f:
        f.readline()
        for line in f:
            p = line.split()
            if len(p) == 11:
                rows.append([float(x) for x in p])
    a = np.array(rows)
    return dict(xmin=a[:,1], sbar=a[:,2], S=a[:,3], T=a[:,4], Tact=a[:,5],
                nev=a[:,6], nuniq=a[:,7], Rg=a[:,8], lx=a[:,9], ly=a[:,10])

def boot_stat(x, func, n_boot=300, seed=42):
    rng = np.random.default_rng(seed)
    n = len(x)
    v = func(x)
    bs = [func(x[rng.integers(0, n, size=n)]) for _ in range(n_boot)]
    return v, np.std(bs)

def binned_slope(x, y, xlo, xhi, nbins=16):
    m = (x >= xlo) & (x <= xhi) & (y > 0)
    xv, yv = x[m], y[m]
    if len(xv) < 30: return np.nan, np.nan
    edges = np.logspace(np.log10(xlo), np.log10(xhi), nbins + 1)
    bx, by, bw = [], [], []
    for i in range(nbins):
        mm = (xv >= edges[i]) & (xv < edges[i+1])
        c = np.sum(mm)
        if c >= 10:
            bx.append(np.sqrt(edges[i]*edges[i+1]))
            mu = np.mean(yv[mm])
            by.append(mu)
            se = np.std(yv[mm], ddof=1) / (np.sqrt(c) * mu)
            bw.append(1.0 / max(se, 0.02))
    if len(bx) < 3: return np.nan, np.nan
    lx, ly, w = np.log(bx), np.log(by), np.array(bw)
    if len(lx) >= 4:
        p, cov = np.polyfit(lx, ly, 1, w=w, cov=True)
        return p[0], np.sqrt(cov[0,0])
    return np.polyfit(lx, ly, 1, w=w)[0], np.nan

def compute_qs_metrics(fn, L):
    d = load_aval(fn)
    m = (d["S"] > 1e-6) & (d["T"] > 0)
    S, T, Ta, Rg, xm, sb = d["S"][m], d["T"][m], d["Tact"][m], d["Rg"][m], d["xmin"][m], d["sbar"][m]
    S21, S21e = boot_stat(S, lambda z: np.mean(z**2)/np.mean(z))
    S32, S32e = boot_stat(S, lambda z: np.mean(z**3)/np.mean(z**2))
    T21, T21e = boot_stat(T, lambda z: np.mean(z**2)/np.mean(z))
    # Finite-variance quantile/fractional-moment duration scales (robust even for P(T)~T^-3!)
    Tq90, Tq90e = boot_stat(T, lambda z: np.percentile(z, 90))
    Tq95, Tq95e = boot_stat(T, lambda z: np.percentile(z, 95))
    Thalf, Thalfe = boot_stat(T, lambda z: np.mean(np.sqrt(z))**2)
    Tmean, Tmeane = np.mean(T), np.std(T)/np.sqrt(len(T))
    Ta21, Ta21e = boot_stat(Ta, lambda z: np.mean(z**2)/np.mean(z))
    mS = (S >= 4.0) & (S <= 12.0)
    Tfix, Tfixe = (np.mean(T[mS]), np.std(T[mS])/np.sqrt(np.sum(mS))) if np.sum(mS)>=10 else (np.nan, np.nan)
    Tfix_med, Tfix_mede = boot_stat(T[mS], np.median) if np.sum(mS)>=10 else (np.nan, np.nan)
    zdf, zdfe = binned_slope(S, T, 2.0, max(10.0, 0.5*S21))
    # For <S>_T use Tq95 instead of noisy T21!
    delta, deltae = binned_slope(T, S, 4.0, max(15.0, 1.2*Tq95))
    # tau via log-binned PDF
    edges = np.logspace(np.log10(2.0), np.log10(max(8.0, 0.35*S21)), 14)
    hist, _ = np.histogram(S, bins=edges)
    mids = np.sqrt(edges[:-1]*edges[1:])
    widths = np.diff(edges)
    ok = hist >= 15
    if np.sum(ok) >= 4:
        p, cov = np.polyfit(np.log(mids[ok]), np.log(hist[ok]/widths[ok]), 1, w=np.sqrt(hist[ok]), cov=True)
        tau, taue = -p[0], np.sqrt(cov[0,0])
    elif np.sum(ok) >= 3:
        tau, taue = -np.polyfit(np.log(mids[ok]), np.log(hist[ok]/widths[ok]), 1)[0], np.nan
    else:
        tau, taue = np.nan, np.nan
    return dict(L=L, N=len(S), sc=np.mean(sb), sce=np.std(sb)/np.sqrt(len(sb)),
                xm=np.mean(xm), xme=np.std(xm)/np.sqrt(len(xm)),
                S21=S21, S21e=S21e, S32=S32, S32e=S32e,
                T21=T21, T21e=T21e, Tq90=Tq90, Tq90e=Tq90e, Tq95=Tq95, Tq95e=Tq95e,
                Thalf=Thalf, Thalfe=Thalfe, Tmean=Tmean, Tmeane=Tmeane,
                Ta21=Ta21, Ta21e=Ta21e, Tfix=Tfix, Tfixe=Tfixe,
                Tfix_med=Tfix_med, Tfix_mede=Tfix_mede,
                tau=tau, taue=taue, zdf=zdf, zdfe=zdfe, delta=delta, deltae=deltae)

print("================================================================================")
print("A. QUASISTATIC L-DT CROSSOVER MASTER COLLAPSE (COMPRESSIBLE DIFFUSIVE EPM)")
print("================================================================================")
for kin, tag_k in [("Uniform (eta=0)", "u"), ("Progressive (eta=0.5)", "p")]:
    pts = []
    for L in [32, 64, 128, 256]:
        for DT in [64, 16, 4, 1, 0.25]:
            dts = f"{DT:g}"
            fn = f"{QS_DIR}/diff_{tag_k}_{L}_DT{dts}_aval.tsv"
            if DT == 4 and L == 64 and not os.path.exists(fn):
                fn = f"{QS_DIR}/diff_{tag_k}_64_aval.tsv"
            if os.path.exists(fn):
                r = compute_qs_metrics(fn, L)
                r["DT"] = DT
                pts.append(r)
    print(f"\n--- Diffusive {kin} ---")
    print(f"{'L':>4} {'DT':>5} {'L2/DT':>7} | {'S2/S1':>11} | {'T2/T1':>13} | {'T_95':>11} | {'<T^0.5>^2':>10} | {'<T>_[4,12]':>11} | {'tau':>11} | {'z/df':>5} {'1/del':>5}")
    for r in sorted(pts, key=lambda z: (z["L"]**2/z["DT"], z["L"])):
        l2d = r["L"]**2 / r["DT"]
        invd = 1.0/r["delta"] if (r["delta"] and r["delta"]>0) else np.nan
        print(f"{r['L']:4d} {r['DT']:5g} {l2d:7.0f} | {r['S21']:5.1f}+-{r['S21e']:4.1f} | "
              f"{r['T21']:6.1f}+-{r['T21e']:5.1f} | {r['Tq95']:5.1f}+-{r['Tq95e']:4.1f} | "
              f"{r['Thalf']:5.2f}+-{r['Thalfe']:4.2f} | {r['Tfix']:5.1f}+-{r['Tfixe']:4.1f} | "
              f"{r['tau']:5.2f}+-{r['taue']:4.2f} | {r['zdf']:5.2f} {invd:5.2f}")

    # Test additive crossover model for T2/T1 (uniform) and T_95 (both):
    # T(L, DT) = T_inst(L) + c * (L^z_d / DT^a_d)
    # First fit pure diffusive regime L^2/DT >= 256: log(T) = c0 + z_d * log(L) - a_d * log(DT)
    big = [r for r in pts if r["L"]**2 / r["DT"] >= 256]
    if len(big) >= 3:
        Ls = np.array([r["L"] for r in big], float)
        DTs = np.array([r["DT"] for r in big], float)
        for name, key, ekey in [("T2/T1", "T21", "T21e"), ("T_95", "Tq95", "Tq95e"), ("T_90", "Tq90", "Tq90e")]:
            ys = np.array([r[key] for r in big], float)
            es = np.array([r[ekey] for r in big], float)
            # Fit log(y) = c0 + z_d * log(L) - a_d * log(DT)
            X = np.column_stack([np.ones_like(Ls), np.log(Ls), -np.log(DTs)])
            W = ys / np.maximum(es, 1e-6)
            Xw = X * W[:, None]; yw = np.log(ys) * W
            coef, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
            pred = X @ coef
            res = np.sqrt(np.mean((np.log(ys) - pred)**2))
            # Covariance estimate
            dof = max(1, len(big) - 3)
            chi2_r = np.sum(((np.log(ys) - pred)*W)**2) / dof
            cov = np.linalg.pinv(Xw.T @ Xw) * max(1.0, chi2_r)
            se = np.sqrt(np.diag(cov))
            print(f"  Deep-diffusive fit (L^2/DT>=256) on {name}: z_L = {coef[1]:.3f}+-{se[1]:.3f}, alpha_DT = {coef[2]:.3f}+-{se[2]:.3f} (RMS log err={res:.3f}, chi2_r={chi2_r:.2f})")

print("\n================================================================================")
print("B. QUASISTATIC CONVERGENCE CHECKS (dt=0.1 vs 0.2 on diff_u_64)")
print("================================================================================")
for lbl, fn in [("diff_u_64 dt=0.1", ".tmp/PC-006011/pilot2/diff_u_64_aval.tsv"),
                ("diff_u_64 dt=0.2", f"{QS_DIR}/diff_u_64_aval.tsv"),
                ("inst_u_64 dt=0.1", ".tmp/PC-006011/pilot/inst_u_64_aval.tsv"),
                ("inst_u_64 dt=0.2", f"{QS_DIR}/inst_u_64_aval.tsv")]:
    if os.path.exists(fn):
        r = compute_qs_metrics(fn, 64)
        invd = 1.0/r["delta"] if (r["delta"] and r["delta"]>0) else np.nan
        print(f"  {lbl:20s}: <sig>={r['sc']:.4f} S2/S1={r['S21']:.2f}+-{r['S21e']:.2f} "
              f"T2/T1={r['T21']:.2f}+-{r['T21e']:.2f} T95={r['Tq95']:.2f}+-{r['Tq95e']:.2f} "
              f"tau={r['tau']:.3f} z/df={r['zdf']:.3f} 1/del={invd:.3f}")

print("\n================================================================================")
print("C. SPATIOTEMPORAL CORRELATIONS xi_excite(dt) & xi_marginal(dt) & SHAPES")
print("================================================================================")
for lbl, pref, L in [
    ("inst_u_128", f"{QS_DIR}/inst_u_128", 128),
    ("inst_u_256", f"{QS_DIR}/inst_u_256", 256),
    ("inst_p_128", f"{QS_DIR}/inst_p_128", 128),
    ("inst_p_256", f"{QS_DIR}/inst_p_256", 256),
    ("kv_u_64",    f"{QS_DIR}/kv_u_64", 64),
    ("kv_p_64",    f"{QS_DIR}/kv_p_64", 64),
    ("ball_u_64",  f"{QS_DIR}/ball_u_64", 64),
    ("ball_p_64",  f"{QS_DIR}/ball_p_64", 64),
    ("diff_u_64",  f"{QS_DIR}/diff_u_64", 64),
    ("diff_p_64",  f"{QS_DIR}/diff_p_64", 64),
]:
    cfn = pref + "_corr.tsv"
    if not os.path.exists(cfn): continue
    cd = np.loadtxt(cfn, comments="#", skiprows=2)
    lags = np.unique(cd[:, 0])
    dts, xie, xim, ws = [], [], [], []
    for lag in lags:
        m = cd[:, 0] == lag
        dtv = cd[m, 1][0]
        r = cd[m, 2]; cax = cd[m, 3]; ct0 = cd[m, 4]; ctr = cd[m, 5]
        pos = r >= 1
        rp, cp = r[pos], cax[pos]
        if len(cp)==0 or cp[0]<=0: continue
        cn = cp / cp[0]
        idx = np.where(cn <= 0.05)[0]
        kend = idx[0] if len(idx)>0 else len(cn)
        xi_e = np.nan
        if kend >= 3:
            sl = np.polyfit(rp[:kend], np.log(cn[:kend]), 1)[0]
            if sl < 0: xi_e = -1.0 / sl
        # Zero crossing of ct0 (first negative for r >= 2)
        neg = np.where((r >= 2) & (ct0 < 0))[0]
        xi_m = r[neg[0]] if len(neg) > 0 else np.nan
        # Gaussian transverse width w from ctr(y)/ctr(0) = exp(-y^2 / (2 w^2))
        w_val = np.nan
        if ctr[0] > 0:
            cn_tr = ctr / ctr[0]
            ok_tr = (r >= 0) & (r <= L//4) & (cn_tr > 0.1)
            # contiguous from 0
            idx_t = np.where(cn_tr <= 0.1)[0]
            kt = idx_t[0] if len(idx_t)>0 else min(len(r), L//4)
            if kt >= 3:
                sl_t = np.polyfit(r[:kt]**2, np.log(cn_tr[:kt]), 1)[0]
                if sl_t < 0: w_val = np.sqrt(-0.5 / sl_t)
        if np.isfinite(xi_e) and 0.3 < xi_e < L:
            dts.append(dtv); xie.append(xi_e); xim.append(xi_m); ws.append(w_val)
    dts, xie, xim, ws = np.array(dts), np.array(xie), np.array(xim), np.array(ws)
    me = (dts >= 2) & (dts <= 16) & np.isfinite(xie)
    ae = np.polyfit(np.log(dts[me]), np.log(xie[me]), 1)[0] if np.sum(me)>=3 else np.nan
    mm = (dts >= 2) & (dts <= 20) & np.isfinite(xim) & (xim > 2)
    am = np.polyfit(np.log(dts[mm]), np.log(xim[mm]), 1)[0] if np.sum(mm)>=3 else np.nan
    mw = (dts >= 2) & (dts <= 16) & np.isfinite(ws)
    aw = np.polyfit(np.log(dts[mw]), np.log(ws[mw]), 1)[0] if np.sum(mw)>=3 else np.nan
    # Profile mid/early
    pfn = pref + "_prof.tsv"
    pstr = ""
    if os.path.exists(pfn):
        with open(pfn) as f: hdr = f.readline().strip().split("\t")
        pd = np.loadtxt(pfn, skiprows=1); u = pd[:,0]
        for w_i in [1, 2]:
            if w_i < pd.shape[1]:
                nw = int(hdr[w_i].split("_n")[1])
                if nw >= 30:
                    y = pd[:, w_i]
                    mid = np.mean(y[(u>=0.4)&(u<=0.6)])
                    ear = np.mean(y[(u>=0.05)&(u<=0.15)])
                    lat = np.mean(y[(u>=0.85)&(u<=0.95)])
                    pstr += f" w{w_i-1}(n={nw}):mid/ear={mid/ear:.2f},lat/ear={lat/ear:.2f}"
    print(f"  {lbl:12s}: xi_ex~t^({ae:.2f}), xi_mg~t^({am:.2f}), w~t^({aw:.2f}) |{pstr}")

print("\n================================================================================")
print("D. P(x) PSEUDOGAP SCALING (P(x) ~ P(0) + c x^theta)")
print("================================================================================")
for lbl, fn in [("inst_u_256", f"{QS_DIR}/inst_u_256_px.tsv"),
                ("inst_u_512", f"{QS_DIR}/inst_u_512_px.tsv"),
                ("inst_p_256", f"{QS_DIR}/inst_p_256_px.tsv"),
                ("diff_u_64",  f"{QS_DIR}/diff_u_64_px.tsv"),
                ("diff_p_64",  f"{QS_DIR}/diff_p_64_px.tsv"),
                ("kv_u_64",    f"{QS_DIR}/kv_u_64_px.tsv"),
                ("ball_u_64",  f"{QS_DIR}/ball_u_64_px.tsv")]:
    if not os.path.exists(fn): continue
    px = np.loadtxt(fn, skiprows=1)
    xm, pdf, cnt = px[:,0], px[:,1], px[:,2]
    m = (xm >= 3e-3) & (xm <= 1.5e-1) & (pdf > 0) & (cnt >= 50)
    if np.sum(m) >= 4:
        p, cov = np.polyfit(np.log(xm[m]), np.log(pdf[m]), 1, cov=True)
        print(f"  {lbl:12s}: theta(3e-3..1.5e-1) = {p[0]:.3f} +- {np.sqrt(cov[0,0]):.3f}")

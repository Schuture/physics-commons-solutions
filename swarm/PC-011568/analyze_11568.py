#!/usr/bin/env python3
"""Comprehensive analysis for PC-011568:
Quantitative relation between QLVs and transverse Rayleigh sound attenuation in 2D glasses.
All uncertainties computed by bootstrap resampling over INDEPENDENT configurations.
"""
import glob, json, os, sys
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import curve_fit

rng = np.random.default_rng(20261225)

STATES = [
    ("IPL12", "T025", 0.25,  0.24, 0.44),
    ("IPL12", "T020", 0.20,  0.24, 0.44),
    ("IPL12", "T014", 0.14,  0.28, 0.52),
    ("IPL12", "T101", 0.101, 0.30, 0.60),
    ("IPL12", "T070", 0.07,  0.34, 0.72),
    ("IPL12", "T050", 0.05,  0.38, 0.90),
    ("IPL12", "T030", 0.03,  0.40, 1.20),
    ("IPL8",  "T020", 0.20,  0.24, 0.44),
    ("IPL8",  "T012", 0.12,  0.28, 0.56),
    ("IPL8",  "T006", 0.06,  0.36, 0.80),
    ("IPL6",  "T015", 0.15,  0.22, 0.40),
    ("IPL6",  "T008", 0.08,  0.26, 0.52),
    ("IPL6",  "T004", 0.04,  0.34, 0.76),
    ("KALJ",  "T100", 1.00,  0.48, 0.96),
    ("KALJ",  "T065", 0.65,  0.56, 1.20),
    ("KALJ",  "T045", 0.45,  0.64, 1.40),
]

def boot_mean_se(x, nb=2000):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) == 0: return np.nan, np.nan
    idx = rng.integers(0, len(x), size=(nb, len(x)))
    bm = x[idx].mean(axis=1)
    return float(x.mean()), float(bm.std(ddof=1))

def boot_gamma_G(G, N, nb=2000):
    G = np.asarray(G, dtype=float)
    G = G[np.isfinite(G)]
    n = len(G)
    if n < 5: return np.nan, np.nan
    val = N * np.var(G, ddof=1) / (np.mean(G) ** 2)
    idx = rng.integers(0, n, size=(nb, n))
    Gs = G[idx]
    bs = N * np.var(Gs, axis=1, ddof=1) / (np.mean(Gs, axis=1) ** 2)
    return float(val), float(np.std(bs, ddof=1))

def boot_Ag_mle(modes_df, cids, N_total_cfgs, N, wmin, wmax, beta_fixed=4.0, nb=1000):
    """Unbinned density prefactor A_g for D_loc(w) = (1/N) dN/dw = A_g * w^beta_fixed on [wmin, wmax].
    Uses exact integral identity: E[count in [wmin, wmax]] / N_cfg = N * A_g * (wmax^(b+1) - wmin^(b+1))/(b+1).
    Zero bin-origin bias!
    Also returns free-beta MLE exponent (when >= 15 modes) and bootstrap SE over independent configs.
    """
    counts = np.zeros(N_total_cfgs)
    sub = modes_df[(modes_df.omega >= wmin) & (modes_df.omega <= wmax)]
    for c in sub.cid.values:
        if 0 <= c < N_total_cfgs:
            counts[int(c)] += 1
    denom = N * (wmax**(beta_fixed + 1) - wmin**(beta_fixed + 1)) / (beta_fixed + 1)
    Ag = counts.mean() / denom
    idx = rng.integers(0, N_total_cfgs, size=(nb, N_total_cfgs))
    bAg = counts[idx].mean(axis=1) / denom
    # Free MLE exponent: beta_hat = -1 - n / sum(ln(w/wmax)) ... wait: for power-law density w^b on [wmin, wmax]
    # maximize sum [ b ln(w_i) - ln((wmax^(b+1)-wmin^(b+1))/(b+1)) ]
    ws = sub.omega.values
    beta_mle, beta_se = np.nan, np.nan
    if len(ws) >= 10:
        from scipy.optimize import minimize_scalar
        def nll(b):
            if abs(b + 1.0) < 1e-6:
                I = np.log(wmax / wmin)
            else:
                I = (wmax**(b + 1) - wmin**(b + 1)) / (b + 1)
            return -(b * np.sum(np.log(ws)) - len(ws) * np.log(I))
        r = minimize_scalar(nll, bounds=(-0.5, 9.0), method="bounded")
        beta_mle = float(r.x)
        # quick config bootstrap
        by_cid = [sub[sub.cid == c].omega.values for c in range(N_total_cfgs)]
        bs_b = []
        for _ in range(200):
            sel = rng.integers(0, N_total_cfgs, size=N_total_cfgs)
            w_s = np.concatenate([by_cid[i] for i in sel])
            if len(w_s) >= 8:
                def nlls(b):
                    I = np.log(wmax/wmin) if abs(b+1)<1e-6 else (wmax**(b+1)-wmin**(b+1))/(b+1)
                    return -(b * np.sum(np.log(w_s)) - len(w_s) * np.log(I))
                bs_b.append(minimize_scalar(nlls, bounds=(-0.5, 9.0), method="bounded").x)
        beta_se = float(np.std(bs_b, ddof=1)) if len(bs_b) > 5 else np.nan
    return float(Ag), float(bAg.std(ddof=1)), float(counts.mean()), float(len(ws)), beta_mle, beta_se

rows = []
for model, tag, Tp, wlo, whi in STATES:
    p4 = f"work/data/b1_{model}_N4096_{tag}"
    pf = f"work/data/b1_{model}_N1024_{tag}_fet"
    pp = f"work/data/b1_{model}_N1024_{tag}_phm"
    if not (os.path.exists(p4 + "_configs.tsv") and os.path.exists(pf + "_configs.tsv")):
        continue
    c4 = pd.read_csv(p4 + "_configs.tsv", sep="\t")
    g4 = pd.read_csv(p4 + "_gamma.tsv", sep="\t")
    d4 = pd.read_csv(p4 + "_dos.tsv", sep="\t") if os.path.exists(p4 + "_dos.tsv") else None
    cf = pd.read_csv(pf + "_configs.tsv", sep="\t")
    # Filter strictly converged & shear-stable
    c4_ok = c4[(c4.min_ok == 1) & (c4.EH2_ok == 1)]
    cf_ok = cf[(cf.min_ok == 1) & (cf.EH2_ok == 1)]
    if len(c4_ok) < 2 or len(cf_ok) < 5:
        continue

    # Measure B3 = Gamma_T(w) / w^3 in Rayleigh window [wlo, whi] (averaged over configs!)
    g_ok = g4[g4.cid.isin(c4_ok.cid)]
    # Config-level B3 so bootstrap is strictly over independent configs!
    b3_cfg_e04, b3_cfg_e02, b3_cfg_e06, b3_cfg_xy, b3_cfg_pu = [], [], [], [], []
    for cid, grp in g_ok.groupby("cid"):
        sub = grp[(grp.omega >= wlo) & (grp.omega <= whi)]
        if len(sub) < 2: continue
        w = sub.omega.values
        b3_cfg_e04.append(np.mean(sub.eta04.values / w**3))
        b3_cfg_e02.append(np.mean(sub.eta02.values / w**3))
        b3_cfg_e06.append(np.mean(sub.eta06.values / w**3))
        b3_cfg_xy.append(np.mean(sub.eta04_xy.values / w**3))
        b3_cfg_pu.append(np.mean(sub.eta04_pu.values / w**3))
    B3, B3_se = boot_mean_se(b3_cfg_e04)
    B3_e02, _ = boot_mean_se(b3_cfg_e02)
    B3_e06, _ = boot_mean_se(b3_cfg_e06)
    B3_xy, B3_xy_se = boot_mean_se(b3_cfg_xy)
    B3_pu, _ = boot_mean_se(b3_cfg_pu)
    B3_pw, B3_pw_se = boot_mean_se(c4_ok.B3_pw_avg.values)
    B3_pw_xy, _ = boot_mean_se(c4_ok.B3_pw_xy.values)

    G_xy = float(c4_ok.G_xy.mean())
    G_pu = float(c4_ok.G_pure.mean())
    G_rel = float(c4_ok.G_xy_rel.mean())
    G_bh = float(c4_ok.G_bh.mean())
    vT = float(c4_ok.vT.mean())
    vL = float(c4_ok.vL.mean())
    w0 = float(c4_ok.w0.mean())
    AD = float(c4_ok.AD.mean())
    rho = 1.2 if model == "KALJ" else 1.0
    cos4_m = float(cf_ok.cos4.mean())
    psi6_m = float(cf_ok.psi6.mean())

    # FET gamma_G from large N=1024 ensemble (simple shear, pure shear, Born-Huang, G_rel)
    gam_G_xy, gam_G_xy_se = boot_gamma_G(cf_ok.G_xy.values, 1024)
    gam_G_pu, _ = boot_gamma_G(cf_ok.G_pure.values, 1024)
    gam_G_bh, _ = boot_gamma_G(cf_ok.G_bh.values, 1024)
    gam_G_rel, _ = boot_gamma_G(cf_ok.G_xy_rel.values / cf_ok.G_xy.mean(), 1024)
    gam_G_rel = 1024 * np.var(cf_ok.G_xy_rel.values, ddof=1) / (cf_ok.G_xy.mean() ** 2)
    gam_G_iso = 0.5 * (gam_G_xy + gam_G_pu)
    # Robust IQR-based shear modulus fluctuation (isolates Gaussian core from heavy -7/2 QLM tail!)
    iqr_xy = np.subtract(*np.percentile(cf_ok.G_xy.values, [75, 25])) / 1.3489795
    iqr_pu = np.subtract(*np.percentile(cf_ok.G_pure.values, [75, 25])) / 1.3489795
    gam_G_iqr = 0.5 * (1024 * (iqr_xy / np.median(cf_ok.G_xy.values))**2 + 1024 * (iqr_pu / np.median(cf_ok.G_pure.values))**2)
    g_skew = float(stats.skew(cf_ok.G_xy.values))

    # Also measure G_rel / G_xy ratio & excess DOS D_exc/w^2 in Rayleigh window
    Dexc_w2 = np.nan
    if d4 is not None:
        d_ok = d4[d4.cid.isin(c4_ok.cid)]
        ds = d_ok[(d_ok.omega >= wlo) & (d_ok.omega <= whi)].groupby("omega")["dos_eta04"].mean()
        if len(ds) >= 2:
            Dexc_w2 = float(np.mean((ds.values - AD * ds.index.values) / ds.index.values**2))

    # PHM isolated QLV metrics from N=1024 PHM ensemble
    Ag4, Ag4_se, n_win, n_modes, beta_mle, beta_se = np.nan, np.nan, np.nan, 0, np.nan, np.nan
    Ag35, Ag35_se = np.nan, np.nan
    n_qlm_all, g2_mean, g4_mean, gam_G_qlm, w_phm_med = np.nan, np.nan, np.nan, np.nan, np.nan
    Ag4_nopair = np.nan
    if os.path.exists(pp + "_configs.tsv") and os.path.exists(pp + "_modes.tsv"):
        cp = pd.read_csv(pp + "_configs.tsv", sep="\t")
        mp = pd.read_csv(pp + "_modes.tsv", sep="\t")
        cp_ok = cp[(cp.min_ok == 1) & (cp.EH2_ok == 1)]
        mp_ok = mp[(mp.method == "phm") & (mp.cid.isin(cp_ok.cid))]
        # Filter out rare 1-2 particle grazing pair artifacts (N_eff < 3) for main QLM metric, also compute unfiltered
        mp_clean = mp_ok[mp_ok.N_eff >= 3.0]
        # Dimensionless window [0.15*w0, 0.50*w0] so interactions with different w0 are compared fairly!
        w_a, w_b = 0.15 * w0, 0.50 * w0
        Ag4, Ag4_se, n_win, n_modes, beta_mle, beta_se = boot_Ag_mle(mp_clean, cp_ok.cid.values, len(cp), 1024, w_a, w_b, 4.0)
        Ag35, Ag35_se, _, _, _, _ = boot_Ag_mle(mp_clean, cp_ok.cid.values, len(cp), 1024, w_a, w_b, 3.5)
        Ag4_nopair, _, _, _, _, _ = boot_Ag_mle(mp_ok, cp_ok.cid.values, len(cp), 1024, w_a, w_b, 4.0)
        # QLM number density below 0.50 * w0
        m_low = mp_clean[mp_clean.omega <= 0.50 * w0]
        n_qlm_all = len(m_low) / (len(cp_ok) * 1024.0)
        if len(m_low) > 0:
            g2 = 0.5 * (m_low.gamma_xy.values**2 + m_low.gamma_pu.values**2)
            g4 = 0.5 * (m_low.gamma_xy.values**4 + m_low.gamma_pu.values**4)
            g2_mean = float(np.mean(g2))
            g4_mean = float(np.mean(g4))
            # Exact variance contribution: (N/V^2 / G^2) * E[ sum_a gamma_a^4 / omega_a^4 ]
            V = 1024.0 / rho
            s4_sum = np.sum(g4 / (m_low.omega.values**4)) / len(cp_ok)
            gam_G_qlm = float(1024.0 / (V * V * G_xy * G_xy) * s4_sum)
            w_phm_med = float(np.median(m_low.omega.values))

    rows.append(dict(
        model=model, tag=tag, Tp=Tp, rho=rho, n4=len(c4_ok), n1k=len(cf_ok),
        eIS=float(c4_ok.eIS.mean()), P=float(c4_ok.P.mean()),
        G_xy=G_xy, G_pu=G_pu, G_rel=G_rel, G_bh=G_bh, vT=vT, vL=vL, w0=w0, AD=AD,
        cos4=cos4_m, psi6=psi6_m, wlo=wlo, whi=whi,
        B3=B3, B3_se=B3_se, B3_e02=B3_e02, B3_e06=B3_e06, B3_xy=B3_xy, B3_xy_se=B3_xy_se, B3_pu=B3_pu,
        B3_pw=B3_pw, B3_pw_se=B3_pw_se, B3_pw_xy=B3_pw_xy,
        B3_dl=B3 * w0**2, B3_dl_se=B3_se * w0**2, B3_pw_dl=B3_pw * w0**2,
        B3_exc_dl=(B3 - B3_pw) * w0**2,
        gam_G_xy=gam_G_xy, gam_G_xy_se=gam_G_xy_se, gam_G_pu=gam_G_pu, gam_G_iso=gam_G_iso,
        gam_G_iqr=gam_G_iqr, g_skew=g_skew,
        gam_G_bh=gam_G_bh, gam_G_rel=gam_G_rel,
        Dexc_w2=Dexc_w2,
        Ag4=Ag4, Ag4_se=Ag4_se, Ag4_dl=Ag4 * w0**5, Ag4_dl_se=Ag4_se * w0**5,
        Ag4_all_dl=Ag4_nopair * w0**5,
        Ag35_dl=Ag35 * w0**4.5, Ag35_dl_se=Ag35_se * w0**4.5,
        n_qlm=n_qlm_all, n_modes=n_modes, beta_mle=beta_mle, beta_se=beta_se,
        g2_mean=g2_mean, g4_mean=g4_mean, gam_G_qlm=gam_G_qlm,
        qlm_spm_dl=(Ag4 * w0**5) * (g2_mean / (G_xy**2)) if np.isfinite(g2_mean) and np.isfinite(Ag4) else np.nan,
        qlm_fet_dl=gam_G_qlm,
        w_phm_med=w_phm_med,
    ))

df = pd.DataFrame(rows)
df.to_csv("work/data/summary_PC011568.tsv", sep="\t", index=False)
print(f"Loaded {len(df)} valid (model, Tp) state points:")
cols = ["model","Tp","n4","G_xy","vT","w0","B3","B3_se","B3_pw","B3_dl","B3_pw_dl","gam_G_iso","Ag4_dl","n_qlm","n_modes","beta_mle","qlm_fet_dl","cos4","psi6"]
print(df[cols].to_string(index=False, float_format=lambda x: f"{x:.4g}"))

# Fit quantitative candidate relations in dimensionless units y = B3 * w0^2!
def r2_log_and_lin(x, y, name):
    m = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
    if m.sum() < 3:
        print(f"  {name}: insufficient points ({m.sum()})")
        return None
    lx, ly = np.log10(x[m]), np.log10(y[m])
    sl, ic, r_log, p_log, se_sl = stats.linregress(lx, ly)
    pred_log = 10**(ic + sl * lx)
    rel_rms = np.sqrt(np.mean((np.log(y[m] / pred_log))**2))
    # Also test exact linear proportionality y = c * x
    c_opt = np.sum(x[m] * y[m]) / np.sum(x[m]**2)
    ss_res_prop = np.sum((y[m] - c_opt * x[m])**2)
    ss_tot = np.sum((y[m] - y[m].mean())**2)
    r2_prop = 1.0 - ss_res_prop / ss_tot
    r2_log = r_log**2
    ratio_cv = np.std(y[m] / x[m]) / np.mean(y[m] / x[m])
    print(f"  {name:34s} n={m.sum():2d} | log-log: slope={sl:.3f}±{se_sl:.3f} R2={r2_log:.4f} rms_dex={rel_rms/np.log(10):.3f} | prop y=cx: c={c_opt:.4g} R2={r2_prop:.4f} CV(y/x)={ratio_cv:.3f}")
    return dict(n=int(m.sum()), slope=float(sl), slope_se=float(se_sl), intercept=float(ic), r2_log=float(r2_log), rms_log=float(rel_rms), c_prop=float(c_opt), r2_prop=float(r2_prop), cv_ratio=float(ratio_cv))

print("\n=== CANDIDATE RELATIONS: ALL MODELS COMBINED (y = B3 * w0^2) ===")
y = df.B3_dl.values
res_all = {}
res_all["Ag4_dl"] = r2_log_and_lin(df.Ag4_dl.values, y, "Ag4*w0^5 (pure QLV)")
res_all["Ag35_dl"] = r2_log_and_lin(df.Ag35_dl.values, y, "Ag3.5*w0^4.5 (pure QLV b=3.5)")
res_all["n_qlm"] = r2_log_and_lin(df.n_qlm.values, y, "n_QLM (w<=0.5 w0)")
res_all["gam_G_iso"] = r2_log_and_lin(df.gam_G_iso.values, y, "gamma_G_iso (FET var)")
res_all["gam_G_iqr"] = r2_log_and_lin(df.gam_G_iqr.values, y, "gamma_G_IQR (FET core)")
res_all["gam_G_xy"] = r2_log_and_lin(df.gam_G_xy.values, y, "gamma_G_xy (FET simple)")
res_all["gam_G_bh"] = r2_log_and_lin(df.gam_G_bh.values, y, "gamma_G_BH (affine FET)")
res_all["gam_G_rel"] = r2_log_and_lin(df.gam_G_rel.values, y, "gamma_G_rel (nonaffine FET)")
res_all["B3_pw_dl"] = r2_log_and_lin(df.B3_pw_dl.values, y, "B3_pw*w0^2 (plane-wave bg)")
res_all["qlm_fet_dl"] = r2_log_and_lin(df.qlm_fet_dl.values, y, "gamma_G^QLM (sum g^4/w^4)")
res_all["Ag4_all_dl"] = r2_log_and_lin(df.Ag4_all_dl.values, y, "Ag4*w0^5 (incl N_eff<3)")
# Also test excess over plane-wave background: y_exc = (B3 - B3_pw) * w0^2!
y_exc = (df.B3 - df.B3_pw).values * df.w0.values**2
print("\n=== EXCESS OVER PLANE-WAVE BACKGROUND: y_exc = (B3 - B3_pw) * w0^2 ===")
r2_log_and_lin(df.Ag4_dl.values, y_exc, "Ag4*w0^5 -> B3_exc*w0^2")
r2_log_and_lin(df.n_qlm.values, y_exc, "n_QLM -> B3_exc*w0^2")
r2_log_and_lin(df.gam_G_iso.values, y_exc, "gamma_G_iso -> B3_exc*w0^2")
r2_log_and_lin(df.qlm_fet_dl.values, y_exc, "gamma_G^QLM -> B3_exc*w0^2")

# Test IPL12 stability-only vs cross-interaction!
print("\n=== IPL12 STABILITY-ONLY (y = B3 * w0^2) ===")
di = df[df.model == "IPL12"]
yi = di.B3_dl.values
r2_log_and_lin(di.Ag4_dl.values, yi, "IPL12: Ag4*w0^5")
r2_log_and_lin(di.n_qlm.values, yi, "IPL12: n_QLM")
r2_log_and_lin(di.gam_G_iso.values, yi, "IPL12: gamma_G_iso")
r2_log_and_lin(di.B3_pw_dl.values, yi, "IPL12: B3_pw*w0^2")
r2_log_and_lin(di.qlm_fet_dl.values, yi, "IPL12: gamma_G^QLM")

# Test two-component additive model: B3*w0^2 = c_pw * B3_pw*w0^2 + c_q * Ag4*w0^5
print("\n=== TWO-COMPONENT ADDITIVE FIT: B3*w0^2 = B3_pw*w0^2 + c_q * X ===")
for col, nm in [("Ag4_dl", "Ag4*w0^5"), ("n_qlm", "n_QLM"), ("gam_G_iso", "gamma_G_iso"), ("qlm_fet_dl", "gamma_G^QLM")]:
    m = np.isfinite(df[col].values) & np.isfinite(y_exc) & (df[col].values > 0)
    if m.sum() >= 3:
        x = df[col].values[m]
        c_q = np.sum(x * y_exc[m]) / np.sum(x**2)
        pred = df.B3_pw_dl.values[m] + c_q * x
        rms_log = np.sqrt(np.mean(np.log(y[m] / np.maximum(pred, 1e-12))**2))
        r2_log = 1.0 - np.sum((np.log(y[m]) - np.log(np.maximum(pred, 1e-12)))**2) / np.sum((np.log(y[m]) - np.log(y[m]).mean())**2)
        print(f"  B3_pw + c*{nm:12s}: c={c_q:.4g} | log-R2={r2_log:.4f} rms_dex={rms_log/np.log(10):.3f}")

# Test B3*w0^2 = c0 * B3_pw*w0^2 + c1 * (Ag4*w0^5)^p (power-law additive!)
print("\n=== RATIO TABLE: B3 / B3_pw, (B3*w0^2)/gamma_G, (B3*w0^2)/(Ag4*w0^5) ===")
for _, r in df.iterrows():
    print(f"  {r.model:5s} Tp={r.Tp:5.3f} | B3/B3pw={r.B3/r.B3_pw:6.2f} | B3dl/gamG={r.B3_dl/r.gam_G_iso:6.3f} | B3dl/Ag4dl={r.B3_dl/r.Ag4_dl if np.isfinite(r.Ag4_dl) and r.Ag4_dl>0 else np.nan:8.2f} | B3dl/nQLM={r.B3_dl/r.n_qlm if np.isfinite(r.n_qlm) and r.n_qlm>0 else np.nan:8.1f} | B3_e02/e04={r.B3_e02/r.B3:.3f} B3_e06/e04={r.B3_e06/r.B3:.3f}")

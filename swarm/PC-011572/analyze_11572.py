#!/usr/bin/env python3
"""Comprehensive analysis for PC-011572:
Do weakly (small below-band) and strongly (large hybridized) mixed localized vibrations
share a spectrum in two-dimensional glasses?
Zero bin-origin bias: unbinned MLE exponents, exact cumulative CDF I(w), two-sample KS tests,
and bootstrap CIs over INDEPENDENT configurations.
"""
import os, glob
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize_scalar

rng = np.random.default_rng(20261226)

def load_merged(prefixes):
    cs, ms = [], []
    offset = 0
    for p in prefixes:
        fc, fm = p + "_configs.tsv", p + "_modes.tsv"
        if not (os.path.exists(fc) and os.path.exists(fm)):
            continue
        c = pd.read_csv(fc, sep="\t")
        m = pd.read_csv(fm, sep="\t")
        c["gid"] = c["cid"] + offset
        m["gid"] = m["cid"] + offset
        cs.append(c); ms.append(m)
        offset += int(c["cid"].max()) + 1 if len(c) else 0
    if not cs: return None, None
    return pd.concat(cs, ignore_index=True), pd.concat(ms, ignore_index=True)

def mle_beta(ws, wmin, wmax):
    ws = ws[(ws >= wmin) & (ws <= wmax)]
    n = len(ws)
    if n < 5: return np.nan
    def nll(b):
        I = np.log(wmax / wmin) if abs(b + 1.0) < 1e-6 else (wmax**(b + 1.0) - wmin**(b + 1.0)) / (b + 1.0)
        return -(b * np.sum(np.log(ws)) - n * np.log(I))
    return float(minimize_scalar(nll, bounds=(-0.5, 9.5), method="bounded").x)

def analyze_group(label, c, m, method, wmin, wmax, filter_eh=True, min_neff=0.0, nb=1000):
    if filter_eh:
        cok = c[(c.min_ok == 1) & (c.EH2_ok == 1)]
    else:
        cok = c[c.min_ok == 1]
    n_cfg = len(cok)
    if n_cfg == 0:
        return None
    N = int(cok.N.iloc[0])
    wT1 = float(cok.wT1.mean())
    sub = m[(m.method == method) & (m.gid.isin(cok.gid)) & (m.N_eff >= min_neff)]
    subw = sub[(sub.omega >= wmin) & (sub.omega <= wmax)]
    ws = subw.omega.values
    # Per-config mode lists for proper independent-config bootstrap!
    gids = cok.gid.values
    by_g = {int(g): [] for g in gids}
    for g, wv in zip(subw.gid.values, subw.omega.values):
        by_g[int(g)].append(wv)
    cnts = np.array([len(by_g[int(g)]) for g in gids], dtype=float)
    lists = [np.array(by_g[int(g)]) for g in gids]
    dw_int = wmax - wmin
    # Integrated density per particle I_win = E[count in [wmin, wmax]] / N
    I_win = cnts.mean() / N
    # Fixed-beta=4 and beta=3.5 prefactors
    A4 = I_win / ((wmax**5 - wmin**5) / 5.0)
    A35 = I_win / ((wmax**4.5 - wmin**4.5) / 4.5)
    beta = mle_beta(ws, wmin, wmax)

    # Bootstrap over INDEPENDENT configurations
    b_I, b_A4, b_A35, b_beta = [], [], [], []
    for _ in range(nb):
        sel = rng.integers(0, n_cfg, size=n_cfg)
        ci = cnts[sel].mean() / N
        b_I.append(ci)
        b_A4.append(ci / ((wmax**5 - wmin**5) / 5.0))
        b_A35.append(ci / ((wmax**4.5 - wmin**4.5) / 4.5))
        if len(ws) >= 15 and len(b_beta) < 300:
            ww = np.concatenate([lists[i] for i in sel])
            if len(ww) >= 10:
                b_beta.append(mle_beta(ww, wmin, wmax))
    return dict(
        label=label, N=N, n_cfg=n_cfg, f_EH=float(c.EH2_ok.mean()), wT1=wT1,
        method=method, min_neff=min_neff, n_modes=len(ws),
        I_win=float(I_win), I_win_se=float(np.std(b_I, ddof=1)),
        A4=float(A4), A4_se=float(np.std(b_A4, ddof=1)),
        A35=float(A35), A35_se=float(np.std(b_A35, ddof=1)),
        beta=float(beta), beta_se=float(np.std(b_beta, ddof=1)) if len(b_beta) > 5 else np.nan,
        ws=ws, cnts=cnts, N_eff_med=float(np.median(subw.N_eff.values)) if len(ws) else np.nan,
        G_xy=float(cok.G_xy.mean()), eIS=float(cok.eIS.mean()),
    )

def print_suite(title, entries, method, wmin, wmax, filter_eh=True, min_neff=3.0):
    print(f"\n================ {title} | method={method} window=[{wmin:.2f}, {wmax:.2f}] EH={filter_eh} Neff>={min_neff} ================")
    res = []
    for lbl, prefs in entries:
        c, m = load_merged(prefs)
        if c is None: continue
        r = analyze_group(lbl, c, m, method, wmin, wmax, filter_eh=filter_eh, min_neff=min_neff)
        if r is None: continue
        res.append(r)
        print(f"  {lbl:10s} N={r['N']:5d} cfg={r['n_cfg']:3d} fEH={r['f_EH']:.3f} wT1={r['wT1']:.3f} modes={r['n_modes']:4d} | "
              f"I_win={r['I_win']:.4e}±{r['I_win_se']:.2e} | beta={r['beta']:.2f}±{r['beta_se']:.2f} | "
              f"A4={r['A4']:.3f}±{r['A4_se']:.3f} | Neff_med={r['N_eff_med']:.1f}")
    # Pairwise KS test (shape) & ratio test (prefactor) between small (N=256/512) and large (N>=4096)
    small = [r for r in res if r["N"] <= 512 and r["n_modes"] >= 10]
    large = [r for r in res if r["N"] >= 4096 and r["n_modes"] >= 10]
    if small and large:
        ws_s = np.concatenate([r["ws"] for r in small])
        ws_l = np.concatenate([r["ws"] for r in large])
        ks_stat, ks_p = stats.ks_2samp(ws_s, ws_l)
        I_s = np.mean([r["I_win"] for r in small])
        I_l = np.mean([r["I_win"] for r in large])
        print(f"  >> Pooled SMALL (N<=512, n={len(ws_s)}) vs LARGE (N>=4096, n={len(ws_l)}): "
              f"KS={ks_stat:.4f} (p={ks_p:.4f}) | I_large/I_small = {I_l/I_s:.3f} | "
              f"beta_S={mle_beta(ws_s,wmin,wmax):.2f} vs beta_L={mle_beta(ws_l,wmin,wmax):.2f}")
    return res

if __name__ == "__main__":
    T020 = [
        ("N256",   ["work/data/b2_IPL12_N256_T020"]),
        ("N512",   ["work/data/b2_IPL12_N512_T020", "work/data/b2_IPL12_N512_T020_b"]),
        ("N1024",  ["work/data/b2_IPL12_N1024_T020"]),
        ("N2048",  ["work/data/b2_IPL12_N2048_T020"]),
        ("N4096",  ["work/data/b2_IPL12_N4096_T020"]),
    ]
    # Note: wT1(N=256, Tp=0.20) ~ 0.84, wT1(N=512) ~ 0.59, wT1(N=1024) ~ 0.42
    print_suite("IPL12 Tp=0.20", T020, "phm",  0.25, 0.70, filter_eh=True, min_neff=3.0)
    print_suite("IPL12 Tp=0.20 (incl pair)", T020, "phm",  0.25, 0.70, filter_eh=True, min_neff=0.0)
    print_suite("IPL12 Tp=0.20", T020, "cqlm", 0.25, 0.70, filter_eh=True, min_neff=3.0)
    print_suite("IPL12 Tp=0.20 (strict below-wT1)", T020, "phm", 0.25, 0.55, filter_eh=True, min_neff=3.0)
    print_suite("IPL12 Tp=0.20 (harmonic control)", T020[:3], "harm", 0.25, 0.55, filter_eh=True, min_neff=0.0)
    print_suite("IPL12 Tp=0.20 (harm unfiltered)", T020[:3], "harm", 0.25, 0.55, filter_eh=False, min_neff=0.0)

    T101 = [
        ("N256",  ["work/data/b2_IPL12_N256_T101"]),
        ("N512",  ["work/data/b2_IPL12_N512_T101"]),
        ("N1024", ["work/data/b2_IPL12_N1024_T101"]),
        ("N4096", ["work/data/b2_IPL12_N4096_T101"]),
    ]
    print_suite("IPL12 Tp=0.101", T101, "phm",  0.30, 0.85, filter_eh=True, min_neff=3.0)
    print_suite("IPL12 Tp=0.101", T101, "cqlm", 0.30, 0.85, filter_eh=True, min_neff=3.0)

    T035 = [
        ("N256",  ["work/data/b2_IPL12_N256_T035"]),
        ("N4096", ["work/data/b2_IPL12_N4096_T035"]),
    ]
    print_suite("IPL12 Tp=0.35 (EH-stable)", T035, "phm", 0.20, 0.65, filter_eh=True, min_neff=3.0)
    print_suite("IPL12 Tp=0.35 (UNFILTERED)", T035, "phm", 0.20, 0.65, filter_eh=False, min_neff=3.0)
    print_suite("IPL12 Tp=0.35 (harm EH-stable)", T035[:1], "harm", 0.20, 0.65, filter_eh=True, min_neff=0.0)
    print_suite("IPL12 Tp=0.35 (harm UNFILTERED)", T035[:1], "harm", 0.20, 0.65, filter_eh=False, min_neff=0.0)

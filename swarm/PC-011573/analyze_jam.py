#!/usr/bin/env python3
"""Analysis script for PC-011573 (3D harmonic spheres near and away from jamming).

Computes:
- Packing stats: phi, p, N_nr/N, Z_nr, dZ = Z_nr - 6(1-1/N_nr), K, G, c_T, c_L, c_D, w_D, w_1 = 2*pi*c_T/L.
- Scaling laws dZ(p), G(p), K(p), c_T(p), w_1(p), w*(p) ~ dZ.
- Consistent mode-selection rule below w_1 across PR thresholds P_th in {0.01, 0.02, 0.05, 0.10, 0.15, 0.25, 1.0}.
- Unbinned MLE exponent s(p) and prefactor A_4(p) (when s=4) in matched window below w_1, with bootstrap SE over configs.
- Exact bond-space operator A = S M^{-1} S^T top-eigenvalue tail exponent P(lam_A) ~ lam_A^{-alpha_A} -> s_bond = 2*alpha_A - 3.
"""
import argparse, json, math, os
import numpy as np
import pandas as pd
from scipy import optimize


def mle_trunc(w, wmin, wmax):
    x = w[(w >= wmin) & (w <= wmax)]
    n = len(x)
    if n < 15:
        return np.nan, np.nan, n
    slx = float(np.mean(np.log(x)))
    la, lb = math.log(wmin), math.log(wmax)
    r = lb - la

    def mean_log(s):
        a = s + 1.0
        z = a * r
        if abs(z) < 1e-6: return 0.5 * (la + lb) + a * r * r / 12.0
        if z > 50: return lb - 1.0 / a
        if z < -50: return la - 1.0 / a
        return (lb * math.exp(z) - la) / math.expm1(z) - 1.0 / a

    if mean_log(-0.98) > slx or mean_log(25.0) < slx:
        return np.nan, np.nan, n
    sh = optimize.brentq(lambda s: mean_log(s) - slx, -0.98, 25.0, xtol=1e-9)

    def cdf(vals, s):
        a = s + 1.0
        if abs(a * r) < 1e-6: return (np.log(vals) - la) / r
        if a > 0:
            u = (vals / wmax) ** a
            umin = (wmin / wmax) ** a
            return (u - umin) / (1.0 - umin)
        u = (vals / wmin) ** a
        umax = (wmax / wmin) ** a
        return (u - 1.0) / (umax - 1.0)

    xs = np.sort(x)
    emp = np.arange(1, n + 1) / n
    fc = cdf(xs, sh)
    ks = float(np.max(np.abs(emp - fc)))
    return float(sh), ks, n


def boot_mle(df, cids, wmin, wmax, n_boot=300, seed=0):
    rng = np.random.default_rng(seed)
    groups = {}
    for cid, g in df.groupby("cid"):
        arr = g["omega"].to_numpy()
        arr = arr[(arr >= wmin) & (arr <= wmax)]
        if len(arr) > 0:
            groups[cid] = np.log(arr)
    nc = len(cids)
    cn = np.array([len(groups[c]) if c in groups else 0 for c in cids], dtype=np.int64)
    cs = np.array([float(groups[c].sum()) if c in groups else 0.0 for c in cids], dtype=np.float64)
    la, lb = math.log(wmin), math.log(wmax)
    r = lb - la

    def fit_stat(nn, slx):
        if nn < 15: return np.nan
        def ml(s):
            a = s + 1.0
            z = a * r
            if abs(z) < 1e-6: return 0.5 * (la + lb) + a * r * r / 12.0
            if z > 50: return lb - 1.0 / a
            if z < -50: return la - 1.0 / a
            return (lb * math.exp(z) - la) / math.expm1(z) - 1.0 / a
        if ml(-0.98) > slx or ml(25.0) < slx: return np.nan
        return optimize.brentq(lambda s: ml(s) - slx, -0.98, 25.0, xtol=1e-7)

    vals = []
    for _ in range(n_boot):
        idx = rng.integers(0, nc, size=nc)
        nn = int(cn[idx].sum())
        if nn < 15: continue
        sh = fit_stat(nn, float(cs[idx].sum()) / nn)
        if np.isfinite(sh): vals.append(sh)
    if len(vals) == 0:
        return np.nan, [np.nan, np.nan]
    a = np.array(vals)
    return float(np.std(a, ddof=1)), [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))]


def analyze_run(prefix, N, p_target, pth_list=(0.02, 0.05, 0.10, 0.15, 0.25, 1.0)):
    cfg = pd.read_csv(prefix + "_cfg.csv")
    md = pd.read_csv(prefix + "_modes.csv")
    st = cfg[cfg["stable"] == 1]
    n_cfg = len(st)
    if n_cfg == 0:
        return None
    cids = st["cid"].to_numpy()
    N_nr = float(st["N_nr"].mean())
    phi = float(st["phi"].mean())
    p = float(st["p"].mean())
    dZ = float(st["dZ"].mean())
    dZ_raw = float(st["dZ_raw"].mean())
    K = float(st["K"].mean())
    G = float(st["G"].mean())
    # Estimate volume and mass density from phi and 50:50 (1, 1.4) diameters
    vpart = (N / 2.0) * (math.pi / 6.0) * (1.0**3 + 1.4**3)
    vol = vpart / phi
    L = vol ** (1.0 / 3.0)
    rho = N / vol
    cT = math.sqrt(G / rho)
    cL = math.sqrt((K + 4.0 * G / 3.0) / rho)
    cD = (3.0 / (cL**-3 + 2.0 * cT**-3)) ** (1.0 / 3.0)
    wD = (6.0 * math.pi**2 * rho) ** (1.0 / 3.0) * cD
    w1 = 2.0 * math.pi * cT / L

    # Normalize modes
    md = md[md["cid"].isin(cids)].copy()
    kmax_per = md.groupby("cid")["omega"].max()
    w_comp = float(kmax_per.min()) if len(kmax_per) > 0 else np.nan
    total_modes = float(3.0 * (st["N_nr"] - 1).sum())

    res = {
        "prefix": os.path.basename(prefix), "N": N, "p_target": p_target,
        "n_stable": int(n_cfg), "n_total": int(len(cfg)),
        "N_nr_mean": N_nr, "f_rattler": 1.0 - N_nr / N,
        "phi": phi, "p": p, "dZ": dZ, "dZ_raw": dZ_raw, "K": K, "G": G,
        "G_over_K": G / K, "cT": cT, "cL": cL, "cD": cD, "wD": wD, "w1": w1,
        "w1_over_wD": w1 / wD, "w_comp_over_w1": w_comp / w1,
        "w_star_est": dZ, "w1_over_wstar": w1 / max(dZ, 1e-12),
    }

    # Fits for each PR threshold below w1
    fits = {}
    for pth in pth_list:
        sub = md[md["pr"] <= pth] if pth < 0.999 else md
        w = sub["omega"].to_numpy()
        tag = f"pr_le_{pth:g}" if pth < 0.999 else "all_modes"
        ef = {}
        for wtag, lo, hi in [
            ("0.05w1_0.80w1", 0.05 * w1, 0.80 * w1),
            ("0.10w1_0.80w1", 0.10 * w1, 0.80 * w1),
            ("0.15w1_0.75w1", 0.15 * w1, 0.75 * w1),
            ("0.20w1_0.85w1", 0.20 * w1, 0.85 * w1),
        ]:
            if hi > w_comp * 0.999:
                continue
            sh, ks, nm = mle_trunc(w, lo, hi)
            if not np.isfinite(sh): continue
            se, ci = boot_mle(sub, cids, lo, hi, n_boot=300, seed=11)
            # Also estimate A_4 = 5 * F_loc(hi) / (hi/wD)^5 when assuming s=4
            F_hi = float(((w > 0) & (w <= hi)).sum()) / total_modes
            F_lo = float(((w > 0) & (w <= lo)).sum()) / total_modes
            A4_eff = 5.0 * (F_hi - F_lo) / ((hi / wD)**5 - (lo / wD)**5)
            # And A_s in omega units (not wD)
            A4_raw = 5.0 * (F_hi - F_lo) / (hi**5 - lo**5)
            # And in w/w* units if dZ > 0
            A4_star = 5.0 * (F_hi - F_lo) / (((hi / dZ)**5) - ((lo / dZ)**5)) if dZ > 0 else np.nan
            ef[wtag] = {"n": nm, "s": sh, "se": se, "ci95": ci, "ks": ks,
                        "F_hi": F_hi, "A4_wD": A4_eff, "A4_raw": A4_raw, "A4_dZ": A4_star}
        fits[tag] = ef
    res["fits"] = fits

    # Bond-space operator spectrum P(lam_A) ~ lam_A^{-alpha_A}, s_bond = 2*alpha_A - 3
    bpath = prefix + "_bond.csv"
    if os.path.exists(bpath):
        bd = pd.read_csv(bpath)
        bd = bd[bd["cid"].isin(cids)]
        if len(bd) > 20:
            # Localized bond modes: pr_bond <= 0.10 (and unfiltered top modes)
            bfits = {}
            for btag, sub in [("all", bd), ("pr_le_0.10", bd[bd["pr_bond"] <= 0.10]), ("pr_le_0.05", bd[bd["pr_bond"] <= 0.05])]:
                la_arr = sub["lam_A"].to_numpy()
                la_arr = la_arr[la_arr > 0]
                if len(la_arr) < 30: continue
                qlo = float(np.percentile(la_arr, 25))
                qhi = float(np.percentile(la_arr, 99.5))
                s_neg, ks, nb = mle_trunc(la_arr, qlo, qhi)
                if np.isfinite(s_neg):
                    alpha = -s_neg
                    bfits[btag] = {"n": nb, "alpha_A": alpha, "s_equiv": 2.0 * alpha - 3.0, "lo": qlo, "hi": qhi, "ks": ks}
            res["bond_fits"] = bfits
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    items = json.load(open(args.manifest))
    out = []
    for it in items:
        r = analyze_run(it["prefix"], it["N"], it["p_target"])
        if r is not None:
            r["label"] = it.get("label", it["prefix"])
            out.append(r)
            f1 = r["fits"].get("pr_le_0.1", {}).get("0.15w1_0.75w1", {})
            fa = r["fits"].get("all_modes", {}).get("0.15w1_0.75w1", {})
            print(f"{r['label']:22s} N={r['N']:4d} cfg={r['n_stable']:3d} p={r['p']:.2e} dZ={r['dZ']:.3f} "
                  f"G/K={r['G_over_K']:.3f} w1/wD={r['w1_over_wD']:.3f} w1/dZ={r['w1_over_wstar']:.2f} | "
                  f"s(all)={fa.get('s',np.nan):.2f}+-{fa.get('se',np.nan):.2f} "
                  f"s(PR<=.1)={f1.get('s',np.nan):.2f}+-{f1.get('se',np.nan):.2f} (n={f1.get('n',0)}) "
                  f"A4_wD={f1.get('A4_wD',np.nan):.2e}")
    json.dump(out, open(args.out, "w"), indent=2)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Convergence, symmetry, and saddle-node/cubic-mode verification for PC-003905.
"""
import argparse, sys
import numpy as np
from scipy import stats
from analyze_x1 import load_file


def check_conv(ref_path, test_path, label=""):
    _, d1 = load_file(ref_path)
    _, d2 = load_file(test_path)
    assert d1 is not None and d2 is not None
    # Match on (sample, dir)
    m1 = {(int(d1["sample"][i]), int(d1["dir"][i])): i for i in range(len(d1["sample"]))}
    m2 = {(int(d2["sample"][i]), int(d2["dir"][i])): i for i in range(len(d2["sample"]))}
    keys = sorted(set(m1) & set(m2))
    diffs, rels, x1s, x2s = [], [], [], []
    for k in keys:
        i, j = m1[k], m2[k]
        if d1["found"][i] == 1 and d2["found"][j] == 1:
            a, b = d1["x1"][i], d2["x1"][j]
            x1s.append(a); x2s.append(b)
            diffs.append(b - a)
            rels.append((b - a) / max(a, 1e-30))
    diffs = np.array(diffs); rels = np.array(rels)
    x1s = np.array(x1s); x2s = np.array(x2s)
    exact_1e4 = np.mean(np.abs(rels) < 1e-3)
    exact_1e2 = np.mean(np.abs(rels) < 1e-2)
    missed = np.sum(rels > 1e-2)   # test gave LARGER x1 (missed an earlier event!)
    earlier = np.sum(rels < -1e-2) # test gave SMALLER x1 (ref missed an earlier event!)
    print(f"[CONV {label}] matched={len(diffs)} exact(<0.1%)={exact_1e4:.4f} (<1%)={exact_1e2:.4f} "
          f"test>ref={missed} test<ref={earlier} mean_bias={(np.mean(x2s)/np.mean(x1s)-1):+.4e} "
          f"med_bias={(np.median(x2s)/np.median(x1s)-1):+.4e} max|rel|={np.max(np.abs(rels)):.3e}")


def check_eig(path, label=""):
    meta, d = load_file(path)
    assert d is not None and "lam0" in d
    ok = (d["found"] == 1) & (d["lam0"] > 0) & (d["lam_90"] > 0) & (d["lam_98"] > 0) & (d["lam_995"] > 0)
    x1 = d["x1"][ok]
    lam0 = d["lam0"][ok]
    w0 = np.sqrt(lam0)
    tau0 = np.abs(d["tau0"][ok])
    kap0 = np.abs(d["kap0"][ok])
    l90 = d["lam_90"][ok]
    l98 = d["lam_98"][ok]
    l995 = d["lam_995"][ok]
    # Fold scaling: lam(gamma) / sqrt(1 - gamma/x1) should be constant as gamma -> x1
    r98_90 = l98 / l90
    r995_90 = l995 / l90
    r995_98 = l995 / l98
    exp_98_90 = np.sqrt(0.02 / 0.10)   # 0.44721
    exp_995_90 = np.sqrt(0.005 / 0.10) # 0.22361
    exp_995_98 = np.sqrt(0.005 / 0.02) # 0.50000
    print(f"\n[EIG {label}] N={int(meta['N'])} ok={np.sum(ok)}/{len(d['found'])} "
          f"frac(lam0<0)={np.mean(d['lam0']<0):.4f}")
    print(f"  Fold scaling medians (expected sqrt(1-f) ratios):")
    print(f"    lam(0.98)/lam(0.90)  = {np.median(r98_90):.4f} (IQR [{np.quantile(r98_90,0.25):.4f}, {np.quantile(r98_90,0.75):.4f}]) vs fold={exp_98_90:.4f}")
    print(f"    lam(0.995)/lam(0.90) = {np.median(r995_90):.4f} (IQR [{np.quantile(r995_90,0.25):.4f}, {np.quantile(r995_90,0.75):.4f}]) vs fold={exp_995_90:.4f}")
    print(f"    lam(0.995)/lam(0.98) = {np.median(r995_98):.4f} (IQR [{np.quantile(r995_98,0.25):.4f}, {np.quantile(r995_98,0.75):.4f}]) vs fold={exp_995_98:.4f}")
    # Fraction matching fold within 10% for lam(0.995)/lam(0.98)
    print(f"    frac(|r995_98 - 0.5| < 0.05) = {np.mean(np.abs(r995_98 - 0.5) < 0.05):.3f}")
    # Also fraction where lam_995/lam_0 < 0.5 (definitely same soft mode diving!)
    soft_dive = l995 / lam0 < 0.5
    print(f"    frac(lam_995/lam_0 < 0.5) = {np.mean(soft_dive):.3f}  "
          f"(for these, r995_98 med={np.median(r995_98[soft_dive]):.4f} if any)")
    # Cubic mode relation at gamma=0 (only informative when lowest mode at gamma=0 is localized/QLE, PR*N small!)
    prv = d["pr_v0"][ok]
    loc = prv < 0.15 * int(meta["N"])
    print(f"  Cubic mode test at gamma=0: frac(loc, PR*N < 0.15*N)={np.mean(loc):.3f} (n={np.sum(loc)})")
    if np.sum(loc) >= 10:
        xfold = (w0[loc] ** 4) / (2.0 * np.maximum(tau0[loc] * kap0[loc], 1e-30))
        rho_w = stats.spearmanr(w0[loc], x1[loc])
        rho_xf = stats.spearmanr(xfold, x1[loc])
        slope_w = stats.linregress(np.log(w0[loc]), np.log(x1[loc]))
        # Restrict to x1 close to prediction (no phonon contamination)
        print(f"    Spearman(w0, x1)={rho_w.statistic:.3f} (p={rho_w.pvalue:.2e}), OLS d(ln x1)/d(ln w0)={slope_w.slope:.2f}+/-{slope_w.stderr:.2f}")
        print(f"    Spearman(x_fold, x1)={rho_xf.statistic:.3f} (p={rho_xf.pvalue:.2e}), med(x1/x_fold)={np.median(x1[loc]/xfold):.3f}")
    # Also check correlation with tau/w0 (should be ~const for cubic QLEs!)
    if np.sum(loc) >= 10:
        ratio_tw = tau0[loc] / w0[loc]
        print(f"    med(|tau0|/w0)={np.median(ratio_tw):.3f}, Spearman(w0, |tau0|/w0)={stats.spearmanr(w0[loc], ratio_tw).statistic:.3f}")


def check_both_dirs(path, label=""):
    meta, d = load_file(path)
    p = {}
    m = {}
    for i in range(len(d["sample"])):
        if d["found"][i] != 1:
            continue
        k = int(d["sample"][i])
        if int(d["dir"][i]) == 1:
            p[k] = d["x1"][i]
        else:
            m[k] = d["x1"][i]
    ks = sorted(set(p) & set(m))
    xp = np.array([p[k] for k in ks])
    xm = np.array([m[k] for k in ks])
    ks_res = stats.ks_2samp(xp, xm)
    rho = stats.spearmanr(xp, xm)
    print(f"[BOTH-DIRS {label}] pairs={len(ks)} <x+>={np.mean(xp):.5e} <x->={np.mean(xm):.5e} "
          f"KS(+,-) p={ks_res.pvalue:.4f} Spearman(x+,x-)={rho.statistic:.4f} (p={rho.pvalue:.3g})")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--conv", nargs=3, action="append", metavar=("REF", "TEST", "LABEL"))
    ap.add_argument("--eig", nargs=2, action="append", metavar=("PATH", "LABEL"))
    ap.add_argument("--both", nargs=2, action="append", metavar=("PATH", "LABEL"))
    args = ap.parse_args()
    if args.conv:
        for r, t, l in args.conv:
            check_conv(r, t, l)
    if args.eig:
        for p, l in args.eig:
            check_eig(p, l)
    if args.both:
        for p, l in args.both:
            check_both_dirs(p, l)

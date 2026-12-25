#!/usr/bin/env python3
"""Verify that Model H active-network gaps follow a finite-density half-Gaussian
crystal peak (gamma = 0 as h -> 0+) rather than the dense MF power law (gamma = 0.41269)."""
import math
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from analyze_raw import mle_exponent, ks_stat_trunc, GAMMA_MF  # noqa: E402


def analyze_peak(label, path):
    g = np.loadtxt(path)
    print(f"=== {label} (n={len(g)}) ===")
    for lo, hi in [(3e-4, 1e-2), (1e-3, 2e-2), (1e-3, 3e-2), (3e-4, 3e-2), (1e-3, 1e-1), (3e-3, 2e-1), (1e-2, 3e-1)]:
        b, se, n = mle_exponent(g, lo, hi)
        if b is not None:
            ks0 = ks_stat_trunc(g, lo, hi, 0.0)
            ksm = ks_stat_trunc(g, lo, hi, -GAMMA_MF)
            print(f"  [{lo:.0e},{hi:.0e}] n={n:5d}: gamma={-b:+.4f}+/-{se:.4f} | KS*sqrt(n): g0={ks0:.2f} gMF={ksm:.2f}")
    bins = np.linspace(0.0, 0.12, 13)
    hist, _ = np.histogram(g, bins=bins)
    dens = hist / (len(g) * (bins[1] - bins[0]))
    print("  linear density g_actv(h) on [0, 0.12] (bin=0.01):", " ".join(f"{d:.2f}" for d in dens))
    s = np.sort(g[g <= 0.12])
    n = len(s)
    t2 = float(np.mean(s ** 2))

    def hn_e2(sig):
        xs = np.linspace(0.0, 0.12, 2001)
        w = np.exp(-0.5 * (xs / sig) ** 2)
        w /= w.sum()
        return float(np.sum(w * xs * xs))

    lo_s, hi_s = 0.01, 0.20
    for _ in range(50):
        m = 0.5 * (lo_s + hi_s)
        if hn_e2(m) < t2:
            lo_s = m
        else:
            hi_s = m
    sig = 0.5 * (lo_s + hi_s)
    F_hn = np.array([math.erf(x / (sig * math.sqrt(2.0))) for x in s]) / math.erf(0.12 / (sig * math.sqrt(2.0)))
    ks_hn = max(np.max(np.abs(np.arange(1, n + 1) / n - F_hn)), np.max(np.abs(np.arange(0, n) / n - F_hn))) * math.sqrt(n)
    ks_u = max(np.max(np.abs(np.arange(1, n + 1) / n - s / 0.12)), np.max(np.abs(np.arange(0, n) / n - s / 0.12))) * math.sqrt(n)
    F_pl = (s / 0.12) ** (1.0 - GAMMA_MF)
    ks_pl = max(np.max(np.abs(np.arange(1, n + 1) / n - F_pl)), np.max(np.abs(np.arange(0, n) / n - F_pl))) * math.sqrt(n)
    print(f"  [0, 0.12] (n={n}): Half-Normal sig={sig:.4f} KS*sqrt(n)={ks_hn:.2f} | Unif KS={ks_u:.2f} | MF PL KS={ks_pl:.2f}")
    for lo_w, hi_w in [(1e-3, 1e-1), (3e-3, 2e-1), (1e-2, 3e-1)]:
        xs = np.linspace(lo_w, hi_w, 50000)
        w = np.exp(-0.5 * (xs / sig) ** 2)
        w /= w.sum()
        ml = float(np.sum(w * np.log(xs / lo_w)))
        lr = math.log(hi_w / lo_w)

        def ex(beta):
            a = beta + 1.0
            if abs(a * lr) < 1e-6:
                return 0.5 * lr
            ea = math.exp(a * lr)
            return lr * ea / (ea - 1.0) - 1.0 / a

        lb, hb = -0.99, 2.0
        for _ in range(60):
            mm = 0.5 * (lb + hb)
            if ex(mm) < ml:
                lb = mm
            else:
                hb = mm
        print(f"    Half-Normal({sig:.4f}) apparent gamma on [{lo_w:.0e},{hi_w:.0e}]: {-0.5*(lb+hb):+.4f}")


if __name__ == "__main__":
    if len(sys.argv) >= 2:
        for arg in sys.argv[1:]:
            analyze_peak(os.path.basename(arg), arg)
    else:
        print("Usage: python3 check_modelH_peak.py <G_actv1.txt> [G_actv2.txt ...]")

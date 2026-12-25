#!/usr/bin/env python3
"""Check exact ER 2-core vs GD active network, exponential-tail bias in MLE,
exact Kesten-Stigum thresholds (continuum & discrete clock), and 1/d extrapolation."""
import math
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from analyze_raw import mle_exponent, ks_stat_trunc  # noqa: E402


def er_2core(c):
    """Exact asymptotic fraction of vertices and edges in ER(N, c/N) 2-core."""
    if c <= 1.0:
        return 0.0, 0.0, 2.0
    q = 0.99
    for _ in range(200):
        q = 1.0 - math.exp(-c * q)
    nv = 1.0 - (1.0 + c * q) * math.exp(-c * q)
    me = 0.5 * c * q * q
    z = 2.0 * me / nv
    return nv, me, z


print("=== ER(N, c/N) 2-core vs GD active network (q=4, theta=pi/2, N=32000) ===")
gd_data = [
    (1.55, 0.00011, 0.01633),
    (1.65, 0.00178, 0.01522),
    (1.75, 0.01004, 0.04607),
    (1.85, 0.02398, 0.07478),
    (2.00, 0.05247, 0.11746),
    (2.30, 0.12863, 0.20206),
    (2.80, 0.26304, 0.34349),
    (3.50, 0.43146, 0.54438),
]
for c, na, dz in gd_data:
    nv, me, z = er_2core(c)
    print(f"  c={c:.2f}: 2-core N2/N={nv:.4f} dz2={z-2:.4f} | GD Na/N={na:.5f} dz={dz:.5f} (ratio Na/N2={na/nv:.4f})")

raw_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "raw_R_q4_c3.50_F_chain.txt")
if os.path.exists(raw_path):
    print(f"\n=== Exponential p(f) ~ exp(-b*f) MLE bias check on {os.path.basename(raw_path)} ===")
    data = np.loadtxt(raw_path)
    print(f"  total={len(data)}, mean={data.mean():.4f}, median={np.median(data):.4f}")
    for qv in [1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1.0]:
        print(f"  F({qv:.0e}): emp={float(np.mean(data <= qv)):.5f}, 1-e^-f={1.0 - math.exp(-qv):.5f}")
    s = np.sort(data[(data >= 1e-3) & (data <= 0.3)])
    n = len(s)

    def exp_mean(b, lo=1e-3, hi=0.3):
        if abs(b) < 1e-9:
            return 0.5 * (lo + hi)
        return (lo + 1 / b - (hi + 1 / b) * math.exp(-b * (hi - lo))) / (1 - math.exp(-b * (hi - lo)))

    blo, bhi = -5.0, 20.0
    sm = float(s.mean())
    for _ in range(80):
        mid = 0.5 * (blo + bhi)
        if exp_mean(mid) > sm:
            blo = mid
        else:
            bhi = mid
    bfit = 0.5 * (blo + bhi)
    F_exp = (1.0 - np.exp(-bfit * (s - 1e-3))) / (1.0 - math.exp(-bfit * (0.3 - 1e-3)))
    ks_exp = max(np.max(np.abs(np.arange(1, n + 1) / n - F_exp)), np.max(np.abs(np.arange(0, n) / n - F_exp))) * math.sqrt(n)
    print(f"  Exp fit on [1e-3, 0.3] (n={n}): b={bfit:.3f}, KS*sqrt(n)={ks_exp:.2f}")
    for lo, hi in [(1e-3, 1e-1), (3e-3, 2e-1), (1e-2, 3e-1)]:
        ys = np.linspace(lo, hi, 50000)
        w = np.exp(-bfit * ys)
        w /= w.sum()
        ml = float(np.sum(w * np.log(ys / lo)))
        lr = math.log(hi / lo)

        def ex(beta):
            a = beta + 1.0
            if abs(a * lr) < 1e-6:
                return 0.5 * lr
            ea = math.exp(a * lr)
            return lr * ea / (ea - 1.0) - 1.0 / a

        lo_b, hi_b = -0.99, 2.0
        for _ in range(80):
            m = 0.5 * (lo_b + hi_b)
            if ex(m) < ml:
                lo_b = m
            else:
                hi_b = m
        print(f"  Predicted apparent power-law theta on [{lo:.0e},{hi:.0e}] from pure exp(-{bfit:.2f}f): {0.5*(lo_b+hi_b):+.4f}")

print("\n=== Exact Kesten-Stigum thresholds ===")
for q in [3, 4, 5, 6, 10, 14, 20, 40]:
    th = 2.0 * math.pi / q
    cks = ((math.pi - th) / math.sin(th)) ** 2
    print(f"  q={q:2d} th={th:.5f}: c_KS={cks:.4f}, alpha_KS={0.5*cks:.4f}")
for q, d in [(4, 10), (14, 5), (20, 5), (20, 10), (20, 20)]:
    p = q * d
    na = p - (2 * d - 1)
    lam = math.sin(math.pi * (2 * d - 1) / p) / (na * math.sin(math.pi / p))
    print(f"  discrete q={q:2d} d={d:2d} p={p:3d}: c_KS={1/(lam*lam):.4f}, alpha_KS={0.5/(lam*lam):.4f}")

print("\n=== Linear 1/d -> 0 extrapolation for q=20 ===")
for name, v5, v10 in [("c_d mid", 73.0, 69.26), ("c_c mid", 78.5, 72.5)]:
    print(f"  {name}: d=5 -> {v5:.2f}, d=10 -> {v10:.2f}, linear 1/d->0 -> {2*v10 - v5:.2f}")

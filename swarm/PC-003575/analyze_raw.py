#!/usr/bin/env python3
"""Rigorous power-law MLE, log-log fit, bootstrap SE, and hypothesis tests vs dense MF exponents."""
import sys, os, glob, math
import numpy as np

# Dense MF exponents from Sep 2026 negative-perceptron theorem / Charbonneau et al.
GAMMA_MF = 0.4126932
THETA_E_MF = 0.4231075
THETA_L_MF = 0.17462

def mle_exponent(data, xmin, xmax):
    """Exact truncated power-law MLE for pdf(x) ~ x^beta on [xmin, xmax]."""
    x = data[(data >= xmin) & (data <= xmax)]
    n = len(x)
    if n < 30:
        return None, None, n
    lx = np.log(x / xmin)
    mean_lx = float(np.mean(lx))
    r = xmax / xmin
    lr = math.log(r)
    # Solve d/d(beta) log L = 0: E[ln(x/xmin)] = mean_lx, where p(x) ~ (x/xmin)^beta
    def expected_lx(b):
        # y = ln(x/xmin) in [0, lr], density ~ exp((b+1)*y)
        a = b + 1.0
        if abs(a * lr) < 1e-6:
            return 0.5 * lr + a * lr * lr / 12.0
        ea = math.exp(a * lr)
        return lr * ea / (ea - 1.0) - 1.0 / a
    lo, hi = -0.99, 5.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if expected_lx(mid) < mean_lx:
            lo = mid
        else:
            hi = mid
    beta = 0.5 * (lo + hi)
    # Fisher information = Var(ln(x/xmin))
    a = beta + 1.0
    ys = np.linspace(0.0, lr, 2001)
    lw = a * ys
    lw -= lw.max()
    w = np.exp(lw)
    w /= w.sum()
    mu = float(np.sum(w * ys))
    var = float(np.sum(w * (ys - mu) ** 2))
    se = 1.0 / math.sqrt(n * max(var, 1e-12))
    return beta, se, n

def ks_stat_trunc(data, xmin, xmax, beta):
    """KS statistic between empirical CDF on [xmin, xmax] and truncated pdf ~ x^beta."""
    x = np.sort(data[(data >= xmin) & (data <= xmax)])
    n = len(x)
    if n < 30:
        return None
    a = beta + 1.0
    if abs(a) < 1e-8:
        F = np.log(x / xmin) / math.log(xmax / xmin)
    else:
        F = ((x / xmin) ** a - 1.0) / ((xmax / xmin) ** a - 1.0)
    ecdf = np.arange(1, n + 1) / n
    ecdf_m = np.arange(0, n) / n
    d = max(float(np.max(np.abs(ecdf - F))), float(np.max(np.abs(ecdf_m - F))))
    return d * math.sqrt(n)

def analyze_file(path, kind):
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return
    data = np.loadtxt(path, ndmin=1)
    name = os.path.basename(path)
    print(f"--- {name} (N={len(data)}, kind={kind}) ---")
    windows = [(1e-3, 1e-1), (3e-3, 2e-1), (1e-2, 3e-1), (3e-4, 1e-1)]
    for (lo, hi) in windows:
        beta, se, n = mle_exponent(data, lo, hi)
        if beta is None:
            continue
        if kind == "F":
            ks0 = ks_stat_trunc(data, lo, hi, 0.0)
            ksl = ks_stat_trunc(data, lo, hi, THETA_L_MF)
            kse = ks_stat_trunc(data, lo, hi, THETA_E_MF)
            z_e = (beta - THETA_E_MF) / se
            z_l = (beta - THETA_L_MF) / se
            print(f"  [{lo:.0e},{hi:.0e}] n={n:6d}: theta={beta:+.4f}+/-{se:.4f} | z(0.423)={z_e:+.1f} z(0.175)={z_l:+.1f} | KS*sqrt(n): th0={ks0:.2f} thl={ksl:.2f} the={kse:.2f}")
        else:
            gam = -beta
            ks0 = ks_stat_trunc(data, lo, hi, 0.0)
            ksm = ks_stat_trunc(data, lo, hi, -GAMMA_MF)
            z_m = (gam - GAMMA_MF) / se
            print(f"  [{lo:.0e},{hi:.0e}] n={n:6d}: gamma={gam:+.4f}+/-{se:.4f} | z(0.413)={z_m:+.1f} | KS*sqrt(n): g0={ks0:.2f} gMF={ksm:.2f}")

if __name__ == "__main__":
    for p in sys.argv[1:]:
        kind = "G" if "_G_" in os.path.basename(p) else "F"
        analyze_file(p, kind)

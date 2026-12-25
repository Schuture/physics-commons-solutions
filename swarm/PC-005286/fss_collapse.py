#!/usr/bin/env python3
"""Finite-size scaling collapse optimizer and bootstrap error analysis for K-Kc and dGamma."""
import sys
import numpy as np
from collections import defaultdict
from scipy.optimize import minimize

def load_vor_or_fib(kind, files):
    samples, curves = defaultdict(dict), defaultdict(lambda: defaultdict(list))
    for fn in files:
        with open(fn) as f:
            for line in f:
                if line.startswith('#') or not line.strip(): continue
                p = line.strip().split(',')
                if p[0] == 'SAMPLE':
                    if p[-1] in ('ALREADY_RIGID', 'NOT_FOUND'): continue
                    if kind == 'voronoi':
                        N = int(p[1]); s = int(p[5])
                        samples[N][s] = {'gc': float(p[6]), 'Kc': float(p[7]), 'sig_c': float(p[9]),
                                         'psi_c': float(p[18]) if len(p)>18 else np.nan, 'rho': 1.0}
                    else:
                        W = int(p[1]); N = W*W; s = int(p[3]); rho = float(p[7])
                        samples[N][s] = {'gc': float(p[4]), 'Kc': float(p[5])/rho, 'sig_c': 1e-9/rho, 'rho': rho}
                elif p[0] == 'CURVE':
                    if kind == 'voronoi':
                        N = int(p[1]); s = int(p[5])
                        curves[N][s].append((float(p[6]), float(p[8]), float(p[9]), float(p[10]), int(p[14]), int(p[15]), bool(int(p[16])) and bool(int(p[17]))))
                    else:
                        W = int(p[1]); N = W*W; s = int(p[3])
                        curves[N][s].append((float(p[4]), float(p[5]), float(p[6]), float(p[7]), 0, 0, True))
    return samples, curves

def collapse_residual(curves_by_W, f, nu, x_lo=0.0, x_hi=1e9, use_log_x=True):
    """Interpolated normalized residual of y = (K-Kc) * W^(f/nu) vs x = dg * W^(1/nu) across system sizes W."""
    Ws = sorted(curves_by_W.keys())
    scaled = {}
    xmins, xmaxs = [], []
    for W in Ws:
        dgs, ys = curves_by_W[W]
        x = dgs * (W ** (1.0 / nu))
        y = ys * (W ** (f / nu))
        m = (x >= x_lo) & (x <= x_hi) & (y > 0)
        if m.sum() < 3: return 1e9
        lx, ly = np.log(x[m]), np.log(y[m])
        scaled[W] = (lx, ly)
        xmins.append(lx[0]); xmaxs.append(lx[-1])
    lo, hi = max(xmins), min(xmaxs)
    if hi <= lo + 0.3: return 1e9
    grid = np.linspace(lo, hi, 40)
    mat = np.array([np.interp(grid, scaled[W][0], scaled[W][1]) for W in Ws])
    # Mean variance across W at each grid point (in log space)
    return float(np.mean(np.var(mat, axis=0)))

def run_collapse(kind, files, dg_lo=3e-4, dg_hi=3e-2, no_flip=True):
    samples, curves = load_vor_or_fib(kind, files)
    Ns = sorted(samples.keys())
    curves_by_W = {}
    for N in Ns:
        W = np.sqrt(N)
        by_dg = defaultdict(list)
        for s, rows in curves[N].items():
            if s not in samples[N]: continue
            rho = samples[N][s]['rho']
            sig_c = samples[N][s]['sig_c']
            rows = sorted(rows, key=lambda r: r[0])
            fl = np.inf
            for r in rows:
                if r[4] > 0 or r[5] > 0: fl = r[0]; break
            for dg, sig, K, dG, fls, flp, ok in rows:
                if not ok: continue
                if no_flip and dg >= fl * 0.99: continue
                if dg_lo <= dg <= dg_hi:
                    dl = (K / rho) - (sig / rho - sig_c) / dg
                    if dl > 0: by_dg[dg].append(dl)
        dgs = np.array(sorted(by_dg.keys()))
        ys = np.array([np.median(by_dg[d]) for d in dgs if len(by_dg[d]) >= 3])
        dgs = np.array([d for d in dgs if len(by_dg[d]) >= 3])
        if len(dgs) >= 4:
            curves_by_W[W] = (dgs, ys)
    print(f"=== COLLAPSE ({kind}, W={sorted(curves_by_W.keys())}, dg=[{dg_lo:.0e},{dg_hi:.0e}]) ===")
    if len(curves_by_W) < 2:
        print("Need >= 2 sizes")
        return
    # Scan grid of (f, nu)
    for f_test, nu_test, label in [
        (1.00, 0.50, "MF (f=1.0, nu=0.5)"),
        (1.00, 1.00, "Analytic f=1, nu=1"),
        (0.79, 1.40, "2D Fiber TL (f=0.79, nu=1.40)"),
        (0.85, 1.425, "2D Fiber PD (f=0.85, nu=1.425)"),
        (0.43, 1.215, "2D FT phi4 (f=0.43, nu=1.215)"),
    ]:
        res = collapse_residual(curves_by_W, f_test, nu_test)
        print(f"  {label:32s}: log-var residual = {res:.6e}")
    # Hyperscaling f = 2*nu - 2
    best_h = (1e9, np.nan, np.nan)
    for nu in np.linspace(1.05, 1.75, 141):
        f = 2.0 * nu - 2.0
        r = collapse_residual(curves_by_W, f, nu)
        if r < best_h[0]: best_h = (r, f, nu)
    print(f"  Best hyperscaling (f=2*nu-2): f={best_h[1]:.3f}, nu={best_h[2]:.3f}, res={best_h[0]:.6e}")
    # Free (f, nu)
    best_f = (1e9, np.nan, np.nan)
    for f in np.linspace(0.4, 1.2, 81):
        for nu in np.linspace(0.4, 2.0, 81):
            r = collapse_residual(curves_by_W, f, nu)
            if r < best_f[0]: best_f = (r, f, nu)
    print(f"  Best free (f, nu):            f={best_f[1]:.3f}, nu={best_f[2]:.3f}, res={best_f[0]:.6e}")

if __name__ == '__main__':
    kind = sys.argv[1]
    run_collapse(kind, sys.argv[2:])

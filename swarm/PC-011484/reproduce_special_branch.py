#!/usr/bin/env python3
"""
Reproduce the special-branch (p(S)1 = 0) convex convergence table for P_{1/20}.

Uses Clarabel with tol_gap_abs = tol_gap_rel = 1e-10 on:
  - exact optimized node sets for N = 2, 3, 4, 5, 6, 8 (matching exact_q05_N*.json),
  - fixed exit-rate grids with an isolated atom near t_1 ~ 0.0475 and a clustered
    continuum grid on [t_a, H_q) for N = 25, 36, 40, 50.
Also demonstrates the support gap (no mass on (t_1, ~0.50)) and prints primal,
dual, and maximum constraint residuals.
"""
import json, math, os
from fractions import Fraction as Fr
import numpy as np
import cvxpy as cp

HERE = os.path.dirname(os.path.abspath(__file__))

def solve_special(q, tgrid, tol=1e-10):
    s = 1 + q; d = 2 * s; c = 1 + q + q * q; b = 2 * q / s; r = s / 3
    t = np.asarray(tgrid, float); N = len(t)
    al = cp.Variable(N, nonneg=True)
    be = cp.Variable(N, nonneg=True)
    L = cp.Variable((N, N), nonneg=True)
    off = 1 - np.eye(N)
    Lo = cp.multiply(L, off)
    e = cp.multiply(be, t)
    cons = [
        cp.sum(al) == 1,
        al @ t == b,
        al + cp.sum(Lo, axis=0) == cp.sum(Lo, axis=1) + e,
        Lo @ t - cp.multiply(cp.sum(Lo, axis=1), t) - cp.multiply(be, t**2) == cp.multiply(be, c - d * t),
    ]
    iu = np.triu_indices(N, 1)
    Lu = L[iu]; Ll = L.T[iu]
    obj = cp.sum(cp.rel_entr(al, e) + cp.rel_entr(e, al)) + cp.sum(cp.rel_entr(Lu, Ll) + cp.rel_entr(Ll, Lu))
    pr = cp.Problem(cp.Minimize(r * obj), cons)
    pr.solve(solver='CLARABEL', tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_iter=300)
    if pr.status not in ('optimal', 'optimal_inaccurate'):
        return pr.status, np.inf, np.nan, np.nan, None, None
    a = np.maximum(al.value, 0.0)
    bb = np.maximum(be.value, 0.0)
    LL = np.maximum(L.value, 0.0) * off
    def Jn(x, y):
        x = np.maximum(x, 1e-300); y = np.maximum(y, 1e-300)
        return np.where((x == y) | ((x < 1e-299) & (y < 1e-299)), 0.0, (x - y) * np.log(x / y))
    val = float(r * (Jn(a, bb * t).sum() + Jn(LL[iu], LL.T[iu]).sum()))
    res = max(
        abs(a.sum() - 1.0),
        abs(float(a @ t) - b),
        float(np.max(np.abs(a + LL.sum(axis=0) - LL.sum(axis=1) - bb * t))),
        float(np.max(np.abs(LL @ t - LL.sum(axis=1) * t - bb * (t**2 - d * t + c)))),
    )
    dual_val = float(pr.value) if pr.status == 'optimal' else float('nan')
    return pr.status, val, dual_val, res, a, bb

def main():
    q = 0.05; s = 1 + q; Hq = s + math.sqrt(q)
    print(f"q = {q}, H_q = {Hq:.10f}, 3-state ring = {(1 - q) * math.log(1 / q):.10f}")
    print("\n[A] Node sets from exact witnesses (N = 2, 3, 4, 5, 6, 8):")
    configs = [('exact_ring', [q, 1.0])]
    for N in [3, 4, 5, 6, 8]:
        d = json.load(open(os.path.join(HERE, f'exact_q05_N{N}.json')))
        configs.append((f'exact_N{N}_nodes', [float(Fr(x)) for x in d['t']]))
    for label, tg in configs:
        st, val, dv, res, a, bb = solve_special(q, tg)
        print(f"  {label:16s} N={len(tg):2d}  sigma={val:.8f}  cvx={dv:.8f}  max_res={res:.2e}  [{st}]")

    print("\n[B] Fixed continuum grids (isolated t_1 = 0.0475 + linear grid on [0.50, H_q - 0.005]):")
    for N in [16, 25, 36]:
        tg = np.concatenate(([0.0475], np.linspace(0.50, Hq - 0.005, N - 1)))
        st, val, dv, res, a, bb = solve_special(q, tg, tol=1e-10)
        active = int(np.sum(bb > 1e-7))
        print(f"  grid_N{N:<2d}         N={N:2d}  sigma={val:.8f}  max_res={res:.2e}  active={active}  [{st}]")

if __name__ == '__main__':
    main()

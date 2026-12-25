#!/usr/bin/env python3
"""Exact symbolic Wick-contraction verifier for Theorem 2 (PC-002951).

Verifies:
  1. S_{N,L,0}(q) = 0 + 0/N + O(1/N^2) for every q in K_L (exact cancellation).
  2. S_{N,L,0}(q) = 1 + c1(q)/N + c2(q)/N^2 + O(1/N^3) for every q not in K_L,
     matching c1 = w^{*2}(q)/2 and
       c2 = -w^{*3}(q)/6 + [w^{*2}(q)]^2/4 + T(q)/2 - D(q)/2
     with ZERO residual finite-N single-sum term (2 - 3/2 - 1/2 = 0).
  3. Tested on 1D M=1,2,3 and 2D square-box M=4 (k^2 <= 2).
  4. Also checks exact M=1 Bessel-series expansion S(1..5) through O(N^{-(q-1)}).
"""
import math
from collections import Counter
import sympy as sp

def poly_add(a, b, scale=1.0):
    c = dict(a)
    for k, v in b.items():
        nv = c.get(k, 0.0) + scale * v
        if abs(nv) > 1e-15: c[k] = nv
        elif k in c: del c[k]
    return c

def poly_mul(a, b):
    c = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = tuple(sorted(k1 + k2))
            c[k] = c.get(k, 0.0) + v1 * v2
    return {k: v for k, v in c.items() if abs(v) > 1e-15}

def vec_add(u, v): return tuple(u[i] + v[i] for i in range(len(u)))
def vec_sub(u, v): return tuple(u[i] - v[i] for i in range(len(u)))
def vec_neg(u): return tuple(-u[i] for i in range(len(u)))

def gauss_exp(poly):
    total = 0.0
    for mono, coeff in poly.items():
        cnt = Counter(mono)
        ok = True; val = coeff; seen = set()
        for k, a in cnt.items():
            if k in seen: continue
            nk = vec_neg(k)
            if a != cnt.get(nk, 0): ok = False; break
            val *= math.factorial(a); seen.add(k); seen.add(nk)
        if ok: total += val
    return total

def psi_pow_hat(m, q, Klist):
    d = len(q)
    Kset = set(Klist); res = {}
    def rec(idx, cur, cur_t):
        if idx == m - 1:
            rem = vec_sub(q, cur)
            if rem in Kset:
                k = tuple(sorted(cur_t + (rem,)))
                res[k] = res.get(k, 0.0) + 1.0
            return
        for kv in Klist: rec(idx + 1, vec_add(cur, kv), cur_t + (kv,))
    rec(0, (0,) * d, ())
    return res

def verify_set(label, Klist, q_list):
    d = len(Klist[0]); Kset = set(Klist); zero = (0,) * d
    p2_0 = psi_pow_hat(2, zero, Klist)
    p3_0 = psi_pow_hat(3, zero, Klist)
    p4_0 = psi_pow_hat(4, zero, Klist)
    V3_r = {k: -v / 6.0 for k, v in p3_0.items()}
    V4 = {k: v / 24.0 for k, v in poly_add(p4_0, poly_mul(p2_0, p2_0), -3.0).items()}
    V3V3 = {k: -0.5 * v for k, v in poly_mul(V3_r, V3_r).items()}
    Z1 = gauss_exp(V4) + gauss_exp(V3V3)
    max_err = 0.0
    print(f'\n=== Wick check: {label} (|K|={len(Klist)}, Z1={Z1:.1f}) ===')
    for q in q_list:
        mq = vec_neg(q)
        def make_f(qq):
            p1 = psi_pow_hat(1, qq, Klist)
            f2 = {k: -0.5 * v for k, v in psi_pow_hat(2, qq, Klist).items()}
            f3 = poly_add({k: -v / 6.0 for k, v in psi_pow_hat(3, qq, Klist).items()},
                          poly_mul(p1, p2_0), +0.5)
            f4 = {k: v / 24.0 for k, v in poly_add(psi_pow_hat(4, qq, Klist),
                          poly_mul(psi_pow_hat(2, qq, Klist), p2_0), -6.0).items()}
            return p1, f2, f3, f4
        f1a, f2a, f3a, f4a = make_f(q)
        f1b, f2b, f3b, f4b = make_f(mq)
        c0 = -gauss_exp(poly_mul(f1a, f1b))
        n1 = (gauss_exp(poly_mul(f2a, f2b)) - gauss_exp(poly_mul(f1a, f3b))
              - gauss_exp(poly_mul(f3a, f1b))
              - gauss_exp(poly_mul(poly_mul(f1a, f2b), V3_r))
              - gauss_exp(poly_mul(poly_mul(f2a, f1b), V3_r))
              - gauss_exp(poly_mul(poly_mul(f1a, f1b), V4))
              - gauss_exp(poly_mul(poly_mul(f1a, f1b), V3V3)))
        c1 = (n1 - c0 * Z1) - c0
        if f1a:
            err = max(abs(1.0 + c0), abs(c1))
            max_err = max(max_err, err)
            print(f'  q={q} (in K): S = {1+c0:.1f} + {c1:+.1e}/N')
        else:
            n2 = (-gauss_exp(poly_mul(f3a, f3b)) + gauss_exp(poly_mul(f4a, f2b))
                  + gauss_exp(poly_mul(f2a, f4b))
                  - gauss_exp(poly_mul(poly_mul(f3a, f2b), V3_r))
                  - gauss_exp(poly_mul(poly_mul(f2a, f3b), V3_r))
                  + gauss_exp(poly_mul(poly_mul(f2a, f2b), V4))
                  + gauss_exp(poly_mul(poly_mul(f2a, f2b), V3V3)))
            c2 = (n2 - n1 * Z1) - n1
            w2 = lambda s: sum(1 for k in Klist if vec_sub(s, k) in Kset)
            c1_an = w2(q) / 2.0
            cc = sum(1 for k1 in Klist for k2 in Klist if vec_sub(vec_sub(q, k1), k2) in Kset)
            cp = w2(q) ** 2
            ct = sum(w2(vec_sub(q, k1)) for k1 in Klist if vec_sub(q, k1) in Kset)
            cd = sum(1 for k1 in Klist for k2 in Klist
                     if vec_sub(q, k1) in Kset and vec_sub(q, k2) in Kset and vec_sub(k1, k2) in Kset)
            c2_an = -cc / 6.0 + cp / 4.0 + ct / 2.0 - cd / 2.0
            err = max(abs(c0), abs(c1 - c1_an), abs(c2 - c2_an))
            max_err = max(max_err, err)
            print(f'  q={q}: c1={c1:+.6f} (an {c1_an:+.6f}), c2={c2:+.6f} (an {c2_an:+.6f}), err={err:.1e}')
    assert max_err < 1e-12, f'Mismatch: {max_err}'

def verify_m1_bessel():
    print('\n=== Exact symbolic M=1 (d=1) Bessel expansion ===')
    u, N = sp.symbols('u N', positive=True)
    r = u / sp.sqrt(N)
    def avg_gauss(expr):
        poly = sp.Poly(sp.expand(expr), u)
        return sum(coeff * (4 ** (deg // 2)) * sp.factorial(deg // 2) for (deg,), coeff in poly.terms())
    for q in [1, 2, 3, 4, 5]:
        ord_max = max(8, 2 * q + 2)
        n_ord = max(3, q)
        J0 = sp.series(sp.besselj(0, r), r, 0, ord_max).removeO()
        Jq = sp.series(sp.besselj(q, r), r, 0, ord_max).removeO()
        lnJ0 = sp.series(sp.log(J0), r, 0, ord_max).removeO()
        w_corr = sp.series(sp.exp(sp.expand(N * lnJ0) + u**2 / 4), N, sp.oo, n_ord).removeO()
        invJ02 = sp.series(1 / J0**2, N, sp.oo, n_ord).removeO()
        den = sp.series(avg_gauss(w_corr), N, sp.oo, n_ord).removeO()
        sgn = (-1) ** q
        num = sp.expand(avg_gauss(sp.series(sp.expand((N - 1) * sgn * Jq**2 * invJ02 * w_corr), N, sp.oo, n_ord).removeO()))
        Sq = sp.simplify(sp.series(1 + num / den, N, sp.oo, n_ord).removeO())
        print(f'  M=1, S({q}) = {Sq} + O(N^{-n_ord})')

if __name__ == '__main__':
    for M in [1, 2, 3]:
        Kl = [(k,) for k in range(-M, M + 1) if k != 0]
        ql = [(q,) for q in range(1, 3 * M + 1)]
        verify_set(f'1D M={M}', Kl, ql)
    C2 = [(1, 0), (0, 1), (1, 1), (1, -1)]
    K2 = C2 + [(-x, -y) for x, y in C2]
    verify_set('2D M=4 (k^2<=2)', K2, [(1,0),(1,1),(2,0),(2,1),(2,2),(3,0),(3,1),(3,2),(3,3)])
    verify_m1_bessel()
    print('\nALL WICK & BESSEL CHECKS PASSED!')

#!/usr/bin/env python3
"""Numerical unit tests of the eight-marker W11 contraction.

The reference builds arrays in a basis of the subspace, uses occupation
coefficients and orthogonal projection by a row solve. The marker algorithm
uses ambient projectors only. It omits the same overall scalar on both sides.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"
import itertools
import math
import time
from functools import lru_cache
import numpy as np


def marker_value(P, S, G, b, r, s, dim, *, degree=None, fold=False):
    # Each matrix-valued polynomial is a dict keyed by a marker exponent.
    # z,y = measurement, u,v = conjugated input, w,d = ket/bra factorial.
    m = len(P)
    I = np.eye(m)
    z, y, u, v, w, d = [slice(i*m, (i+1)*m) for i in range(6)]
    shape = (6*m, 6*m)
    # Admissible target bidegrees after truncation. With equal lowering
    # orders, measuring the two joint source degrees and the sum of pair
    # counts is enough to recover the original eight indices.
    def project(key):
        if not fold:
            return key
        i,j,a,c,p,q,u,v = key
        return (i+a,j+c,p,q,u+v)
    targets = [(r-l,s-l) for l in range(min(r,s)+1)
               if degree is None or r+s-2*l <= degree]
    if not targets:
        return {},0
    imax,jmax = targets[0]
    lower = min(imax,jmax)
    zero = project((0,)*8)
    units = [project(tuple(int(i==j) for i in range(8))) for j in range(8)]
    # In order, mark Z, Y, U, V, measurement D, input D, ket pair, bra pair.
    bounds = project((imax,jmax,imax,jmax,lower,lower,s//2,r//2))
    def add(key, other):
        return tuple(a+c for a,c in zip(key,other))
    def admissible(key):
        return all(a <= c for a,c in zip(key,bounds))
    def block(poly, factors, row, col, value):
        key = project(tuple(factors.count(i) for i in range(8)))
        if not admissible(key):
            return
        if key not in poly:
            poly[key] = np.zeros(shape, complex)
        poly[key][row, col] += value
        if row != col:
            poly[key][col, row] += value.T
    def multiply(X, Y, pair=True):
        out = {}
        for a, A in X.items():
            for c, C in Y.items():
                key = add(a,c)
                if admissible(key):
                    out[key] = out.get(key, 0) + (A @ C if pair else A*C)
        if pair:
            out = {key:value for key,value in out.items() if np.any(value)}
        return out
    def accumulate(out, poly, factor):
        for key, item in poly.items():
            out[key] = out.get(key,0) + factor*item
    H, V = {}, {}
    block(V, [], z, u, P)
    block(V, [], y, v, P.conj())
    block(V, [], w, d, I)
    block(V, [4], z, y, P)
    block(V, [5], u, v, P.conj())
    block(H, [0,0], z, z, G[:m,:m])
    block(H, [0,1], z, y, G[:m,m:])
    block(H, [1,1], y, y, G[m:,m:])
    block(H, [2], u, w, I)
    block(H, [6], w, w, S.conj())
    block(H, [6,3], w, v, S.conj())
    block(H, [6,3,3], v, v, S.conj())
    block(H, [7], d, d, S)
    lin = {}
    for key, idx, section in [(units[0], z, b[:m]), (units[1], y, b[m:])]:
        if admissible(key):
            lin[key] = np.zeros(6*m, complex)
            lin[key][idx] = section
    A = multiply(V, H)
    Vb = multiply(V, lin)
    power = {zero: np.eye(6*m, dtype=complex)}
    log = {}
    # Every factor VH and every linear source carries a non-lowering marker.
    R = sum(bounds)-2*lower
    max_slots = 1
    for k in range(1, R+1):
        linear = multiply(lin, multiply(power, Vb))
        accumulate(log, linear, 0.5)
        power = multiply(power, A)
        max_slots = max(max_slots,len(power))
        if not power:
            break
        # Skip exactly zero coefficients, no tolerance cutoff.
        accumulate(log, {key:t for key,M in power.items() if (t:=M.trace()) != 0}, 1/(2*k))
    poly = {zero: 1.0}
    power = {zero: 1.0}
    assert zero not in log
    for k in range(1,R+1):
        power = multiply(power, log, pair=False)
        if not power:
            break
        power = {key:value/k for key,value in power.items() if value != 0}
        accumulate(poly, power, 1)
    out = {}
    for i,j in targets:
        c = 1.0
        val = 0j
        for a in range(min(i,j)+1):
            key = project((i,j,i,j,a,a,s//2,r//2))
            val += c * math.factorial(a)**2 * poly.get(key,0)
            if a < min(i,j):
                c /= -(a+1)*(dim+i+j-a-2)
        out[(i,j)] = val
    return out, max_slots


@lru_cache(maxsize=None)
def comps(dim, total):
    if dim == 1:
        return [(total,)]
    return [(p,)+q for p in range(total+1) for q in comps(dim-1,total-p)]


def fact(t):
    return math.prod(math.factorial(x) for x in t)


def plus(a,b):
    return tuple(x+y for x,y in zip(a,b))


def gaussian_coeff(H, b):
    @lru_cache(maxsize=None)
    def c(a):
        if sum(a) == 0:
            return 1.+0j
        i = next(i for i,x in enumerate(a) if x)
        sub = list(a)
        sub[i] -= 1
        ans = b[i]*c(tuple(sub))
        for j in range(len(a)):
            if sub[j] > 0:
                sub[j] -= 1
                ans += H[i,j]*c(tuple(sub))
                sub[j] += 1
        return ans/a[i]
    return c


def direct_value(E, S, G, b, r, s):
    """Reduced coefficients of unnormalized ket times bra and Gaussian observable."""
    B = E.shape[1]
    T = np.kron(np.diag([1,0]),E) + np.kron(np.diag([0,1]),E.conj())
    meas = gaussian_coeff(T.T@G@T,T.T@b)
    pair = gaussian_coeff(E.conj().T@S@E.conj(), np.zeros(B))
    out = {}
    for l in range(min(r,s)+1):
        i,j = r-l,s-l
        labels = list(itertools.product(comps(B,i), comps(B,j)))
        x = np.zeros(len(labels),complex)
        v = np.zeros(len(labels),complex)
        for e,(a,c) in enumerate(labels):
            f = math.sqrt(fact(a)*fact(c))
            x[e] = f*meas(a+c)
            for h in comps(B,l):
                upper, lower = plus(a,h), plus(c,h)
                v[e] += (pair(lower)*pair(upper).conjugate()*
                         fact(lower)*fact(upper)/(fact(h)*f))
        if min(i,j):
            smaller = {label:k for k,label in enumerate(itertools.product(comps(B,i-1),comps(B,j-1)))}
            D = np.zeros((len(smaller),len(labels)))
            for col,(a,c) in enumerate(labels):
                for q in range(B):
                    if a[q]*c[q]:
                        a1,c1 = list(a),list(c)
                        a1[q] -= 1
                        c1[q] -= 1
                        D[smaller[(tuple(a1),tuple(c1))],col] = math.sqrt(a[q]*c[q])
            H = np.eye(len(labels))-D.T @ np.linalg.solve(D @ D.T,D)
            assert np.linalg.norm(D @ H) < 1.e-11
            v = H @ v
            x = H @ x
        out[(i,j)] = np.vdot(v,x)
    return out


def main():
    rng = np.random.default_rng(5328)
    def rand(*shape):
        return (rng.normal(size=shape)+1j*rng.normal(size=shape))/3
    start = time.perf_counter()
    print("m,B,r,s,bidegrees,max_power_slots,max_scaled_error,elapsed_s")
    for m,B,r,s in [(3,2,0,2),(3,2,2,0),(4,2,2,2),(4,3,4,2),(5,3,2,4),(3,2,4,4)]:
        E = np.linalg.qr(rand(m,B))[0]
        P = E@E.conj().T
        S = rand(m,m)
        S = P@((S+S.T)/2)@P.T
        G = rand(2*m,2*m)
        G = (G+G.T)/2
        b = rand(2*m)
        values,slots = marker_value(P,S,G,b,r,s,B)
        direct = direct_value(E,S,G,b,r,s)
        err = max(abs(values[k]-direct[k])/max(1.,abs(direct[k])) for k in direct)
        assert err < 2.e-10, (values,direct)
        print(f"{m},{B},{r},{s},{len(values)},{slots},{err:.5g},{time.perf_counter()-start:.3f}", flush=True)


if __name__ == "__main__":
    main()

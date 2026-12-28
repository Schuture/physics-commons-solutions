"""Exact finite-sector diagnostics for containment.md and fraction.md.

Run with python3 -B submission/split_checks.py. Only the standard library is used.
All complex arithmetic below uses Gaussian integer pairs.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, prod

if __package__:
    from .spin_checks import (compositions, dim, flat_spin, mask_spin, rise,
                              spin_from_d2, spin_from_purities)
else:
    from spin_checks import (compositions, dim, flat_spin, mask_spin, rise,
                             spin_from_d2, spin_from_purities)

ZERO = (0, 0)
ONE = (1, 0)


def mul(x, y):
    a, b = x
    c, d = y
    return (a*c-b*d, a*d+b*c)


def add(x, y):
    return (x[0]+y[0], x[1]+y[1])


def scale(x, k):
    return (k*x[0], k*x[1])


def conj(x):
    return (x[0], -x[1])


def total(seq):
    r = ZERO
    for x in seq:
        r = add(r, x)
    return r


def transpose(a):
    return [list(row) for row in zip(*a)]


def matmul(a, b):
    return [[total(mul(x, y) for x, y in zip(r, c)) for c in transpose(b)] for r in a]


def householder(v):
    h = sum(x*x for x in v)
    return [[(h*(i == j)-2*x*y, 0) for j,y in enumerate(v)]
            for i,x in enumerate(v)], h


def circuit(m):
    first, a = householder([i+1 for i in range(m)])
    second, b = householder([2*i-3 for i in range(m)])
    diag = [ONE, (0, 1), (-1, 0), (0, -1)]
    u = matmul(first, [[mul(x, diag[i%4]) for x in row] for i,row in enumerate(second)])
    den = a*b
    assert matmul(u, transpose([list(map(conj,r)) for r in u])) == [
        [(den**2*(i == j), 0) for j in range(m)] for i in range(m)]
    return u, den


def occupation_sum(g, n, h):
    # Expand the raw pair polynomial, with no matrix power or spectral formula.
    m = len(g)
    state = {(0,)*m: ONE}
    for _ in range(n//2):
        nxt = defaultdict(lambda: ZERO)
        for r, amp in state.items():
            for i in range(m):
                for j in range(m):
                    s = list(r)
                    s[i] += 1
                    s[j] += 1
                    nxt[tuple(s)] = add(nxt[tuple(s)], mul(amp, g[i][j]))
        state = nxt
    counts = [0]*(n+1)
    for r, (a,b) in state.items():
        counts[sum(r[h:])] += (a*a+b*b)*prod(map(factorial,r))
    return [Q(x, (2**(n//2)*factorial(n//2))**2) for x in counts]


def determinant(g, n, h, w):
    # Exponential power series by formal differentiation.
    x = [[scale(v, 1 if j < h else w) for j,v in enumerate(row)] for row in g]
    y = matmul([list(map(conj,row)) for row in x], x)
    z = y
    tr = [0]
    p = [Q(1)]
    for t in range(1, n//2+1):
        a, b = total(z[i][i] for i in range(len(g)))
        assert b == 0
        tr.append(a)
        p.append(sum(tr[j]*p[t-j] for j in range(1,t+1))/(2*t))
        z = matmul(z, y)
    return p[-1]


@lru_cache(None)
def coupling(j, l):
    # Coefficients in P_j(1+2u)*P_l(1+2u).
    def f(n, t):
        return comb(n, t)*comb(n+t, t)
    r = spin_from_d2([sum(f(j, s)*f(l, t-s) for s in range(t+1))
                      for t in range(j+l+1)])
    for t,x in enumerate(r):
        if t < abs(j-l) or (j+l-t) % 2:
            assert x == 0
    return r


def split_spin(h, b, nc, nb):
    # Independent calculation. Select l ordered particles from each
    # diagonal occupation probability, ignoring the unselected particles.
    xs = [tuple(i+1 for i in r)+s for r in compositions(nc-h,h)
          for s in compositions(nb,b)]
    purities = []
    for l in range(nc+nb+1):
        ss = 0
        for y in compositions(l,h+b):
            v = sum(prod(comb(i,j) for i,j in zip(x,y)) for x in xs)
            ss += v*v
        purities.append(Q(ss, (len(xs)*comb(nc+nb,l))**2))
    return spin_from_purities(purities)


def main():
    norms = polys = tests = spins = 0
    for m in (3,4,5,6):
        u, den = circuit(m)
        for k in sorted({1,m//2,m-1,m}):
            r = [row[:k] for row in u]
            g = matmul(r,transpose(r))
            for n in (2,4,6,8):
                counts = occupation_sum(g,n,1)
                assert sum(counts) == den**(2*n)*rise(Q(k,2),n//2)/factorial(n//2)
                norms += 1
                for keep, h in ((m,1),(m-1,(m-1)//2),(m,m-1)):
                    sub = [row[:keep] for row in g[:keep]]
                    p = occupation_sum(sub,n,h)
                    # Both polynomials have degree at most n.
                    for w in range(n+1):
                        assert sum(v*w**j for j,v in enumerate(p)) == determinant(sub,n,h,w)
                        tests += 1
                    polys += 1
    for n in (2,4,6,8):
        for nc in range(1,n):
            for h in range(1,min(nc,3)+1):
                for b in (1,2):
                    nb = n-nc
                    p = [Q(0)]*(n+1)
                    for j,v in enumerate(mask_spin(h,nc)):
                        for l,w in enumerate(flat_spin(b,nb)):
                            for J,x in enumerate(coupling(j,l)):
                                p[J] += v*w*x
                    assert p == split_spin(h,b,nc,nb)
                    spins += 1
    print("Exact split tests passed")
    print("Unprojected pair norms", norms)
    print("Weighted determinant polynomials",polys)
    print("Polynomial evaluations", tests)
    print("Split spin distributions", spins)


if __name__ == "__main__":
    main()

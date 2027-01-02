"""Small exact rational calculations for Appendices A, C and D.

The online algorithm only needs marker_coefficients(). The remaining spin
functions predict second moments for a finite-sector diagnostic.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial


def rise(a, t):
    v = 1
    for i in range(t):
        v *= a+i
    return v


def project(G, rhs):
    """Exact Gram solve. Set dependent coordinates to zero."""
    A = [list(map(F, row))+[F(b)] for row, b in zip(G, rhs)]
    size = len(G)
    pivots = []
    for j in range(size):
        i = len(pivots)
        k = next((k for k in range(i, size) if A[k][j]), None)
        if k is None:
            continue
        A[k], A[i] = A[i], A[k]
        A[i] = [a / A[i][j] for a in A[i]]
        for k in range(size):
            if k != i:
                A[k] = [x-A[k][j]*y for x, y in zip(A[k], A[i])]
        pivots.append(j)
    assert all(A[k][-1] == 0 for k in range(len(pivots), size))
    x = [F(0)]*size
    for i, j in enumerate(pivots):
        x[j] = A[i][-1]
    return x


@lru_cache(None)
def marker_coefficients(n, h, degree):
    """Basis 1, sum binom(n_i,2), sum binom(n_i,3)."""
    assert 1 <= h <= n and degree in [0, 2, 3]
    if degree == 0 or h == 1:
        return [F(1), F(0), F(0)]
    orders = list(range(2, min(n, degree)+1))
    weak = comb(n+h-1, n)
    w = [F(comb(n+h-1, h+j-1), weak) for j in range(7)]
    G = [[F(1)] + [h*w[j] for j in orders]]
    for i in orders:
        row = [h*w[i]]
        for j in orders:
            same = sum(comb(i+j-d, i)*comb(i, d)*w[i+j-d] for d in range(min(i, j)+1))
            row.append(h*(same+(h-1)*w[i+j]))
        G.append(row)
    rhs = [1]+[F(h*comb(n, h+i-1), comb(n-1, h-1)) for i in orders]
    return project(G, rhs) + [F(0)]*(2-len(orders))


@lru_cache(None)
def spins_flat(n, b):
    """C2, all spins in increasing order."""
    if b == 1:
        return [F(0)]*n+[F(1)]
    def D(j):
        return comb(b+j-1, j)
    p = [F(D(n+J)*D(n-J)*(2*J+1)*(b-1),
           D(n)**2*(n+J+1)*(b+n-J-1)) for J in range(n+1)]
    assert sum(p) == 1
    return p


@lru_cache(None)
def spins_input(n, k):
    """C3 including the rank-one exception."""
    if k == 1:
        return spins_flat(n, 1)
    assert n % 2 == 0
    K = F(k, 2)
    N = n//2
    p = [F(0)]*(n+1)
    for l in range(N+1):
        J, s = 2*l, N-l
        p[J] = (factorial(N)**2 * comb(2*l, l)**2
                * rise(K-F(1, 2), s)*rise(K+N, l)
                / (factorial(J)*factorial(s)*comb(2*J, J)
                   * rise(J+F(3, 2), s)*rise(K, N)))
    assert sum(p) == 1 and min(p) >= 0
    return p


@lru_cache(None)
def spins_support(n, h):
    """Transfer series, grouped by the number of sites with positive transfer."""
    den = comb(n-1, h-1)**2
    T = [den]
    for l in range(1, n+1):
        T.append(sum(comb(h, u)*comb(l-1, u-1)*comb(n+u-1, h+l-1)**2
                     for u in range(1, min(h, l)+1)))
    # Coefficients in u^j before triangular inversion.
    f = [F(sum(T[l]*comb(n-l, j-l) for l in range(j+1)), den) for j in range(n+1)]
    p = [F(0)]*(n+1)
    for j in reversed(range(n+1)):
        p[j] = f[j]/comb(2*j, j)
        for i in range(j):
            f[i] -= p[j]*comb(j, i)*comb(j+i, i)
    assert min(p) >= 0 and sum(p) == 1
    return p


def two_copy(m, k, n, h, degree):
    """Return E L^2, E L_j^2 and E(L-L_j)^2 using P0 and C7."""
    assert m >= 2 and n % 2 == 0 and 1 <= h <= min(m, n)
    pi, pm = spins_input(n, k), spins_flat(n, m)
    meas, ph = spins_support(n, h), spins_flat(n, h)
    L2 = sum(i*M/u for i, M, u in zip(pi, meas, pm))
    if h == 1:
        return L2, L2, F(0)
    # Fit B=p_M/p_h with weight p_h.
    Y = [t*(t+1) for t in range(n+1)]
    j = range(min(n, degree)+1)
    def moment(p, t):
        return sum(a*y**t for y, a in zip(Y, p))
    G = [[moment(ph, d+e) for d in j] for e in j]
    c = project(G, [moment(meas, d) for d in j])
    B = [sum(c[d]*y**d for d in j) for y in Y]
    approx = sum(i*h0*b/u for i, h0, b, u in zip(pi, ph, B, pm))
    assert L2 >= approx >= 1
    return L2, approx, L2-approx


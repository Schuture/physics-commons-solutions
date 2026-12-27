"""Integer derivative weights and elementary polynomial algorithms."""

from fractions import Fraction as Q
from math import comb, factorial, gcd, lcm, isqrt
from functools import lru_cache
import numpy as np
from radial import zeros, indices, require


def multiply(N, P, Q):
    R = {}
    for (i, j), u in P.items():
        for (k, l), v in Q.items():
            if i + j + k + l <= N:
                key = i + k, j + l
                R[key] = R.get(key, 0) + u * v
    return {k: v for k, v in R.items() if v}


def powers(N, P):
    V = [{(0, 0): Q(1)}]
    while len(V) <= N and V[-1]:
        V.append(multiply(N, P, V[-1]))
    return V


def accumulate(P, H, f):
    if f:
        for k, v in H.items():
            P[k] = P.get(k, 0) + v * f


def integral(P):
    """Represent a rational bivariate polynomial as numerator and denominator."""
    d = lcm(*(v.denominator for v in P.values()))
    return {k: v.numerator * (d // v.denominator) for k, v in P.items() if v}, d


def product(N, A, B):
    # Identical to multiply, with a common denominator kept separate.
    P, a = A
    Q, b = B
    terms = sorted((i + j, i, j, v) for (i, j), v in Q.items())
    R = {}
    for (i, j), u in P.items():
        top = N - i - j
        for h, k, t, v in terms:
            if h > top:
                break
            z = i + k, j + t
            R[z] = R.get(z, 0) + u * v
    return {k: v for k, v in R.items() if v}, a * b


@lru_cache(None)
def transform(N):
    """Return rational Taylor weights multiplied by a common positive denominator.
    Rows of F_{a,b,r} are ordered by indices(N); omit a factor sqrt(2) for odd a.
    """
    D = {}
    L = {}
    A = {}
    for k in range(1, N + 1):
        # t'(x)/sqrt(2)=(1-x)^(-1/2)/(1+x).
        t = sum(Q((-1) ** (k - 1 - i) * comb(2 * i, i), 4**i) for i in range(k)) / k
        for j in range(k + 1):
            if j % 2:
                A[k - j, j] = comb(k, j) * t
            else:
                D[k - j, j] = comb(k, j) * t
                L[k - j, j] = Q(-2 * comb(k, j), k)
    eta1 = {}
    for i, S in enumerate(powers(N, A)):
        if i % 2 == 0 and i:
            accumulate(eta1, S, Q(2 ** (i // 2), factorial(i)))
    ang = [{} for _ in range(N // 2 + 1)]
    c = [Q(1)]
    for k, S in enumerate(powers(N, eta1)[: N // 2 + 1]):
        for b, v in enumerate(c):
            accumulate(ang[b], S, v)
        d = [Q(0)] * (k + 2)
        for b, v in enumerate(c):
            f = v / (2 * (k + 1) ** 2)
            d[b + 1] += f
            d[b] -= k * (k + 1) * f
        c = d
    DD = list(map(integral, powers(N, D)))
    LL = list(map(integral, powers(N, L)))
    angular = list(map(integral, ang))
    ix = indices(N)
    m = len(ix)
    positions = {(h, 2 * k): j for j, (h, k) in enumerate(ix)}
    entries = []
    den = 1
    for i, (a, b) in enumerate(ix):
        V = product(N, DD[a], angular[b])
        for r in range(N - a - 2 * b + 1):
            S, d = product(N, V, LL[r])
            d *= factorial(a) * factorial(r)
            w = 2 ** (a // 2)
            g = gcd(d, *(v * w for v in S.values()))
            den = lcm(den, d // g)
            entries.append((i, r, d // g, {positions[k]: v * w // g for k, v in S.items()}))
    R = zeros(m, m, N + 1)
    for i, r, d, row in entries:
        scale = den // d
        for j, v in row.items():
            R[j, i, r] = v * scale
    return R, den


def action(N, alpha, single=False):
    """Certificate order A, B, Q, R; B and Q use the same index set as A."""
    F, den = transform(N)
    od = [i for i, (m, b) in enumerate(indices(N)) if m % 2]
    n = len(od)
    M = F.shape[0]
    require(len(alpha) == (n if single else 3 * n + M), "wrong number of functional weights")
    require(all(type(v) is int for v in alpha), "noninteger alpha")

    def mat(co):
        return np.asarray(co, object) @ F[od].reshape(n, -1)

    A = mat(alpha[:n]).reshape(M, -1)
    if single:
        return (A,)
    B = mat(alpha[n : 2 * n]).reshape(M, -1)
    Q1 = mat(alpha[2 * n : 3 * n]).reshape(M, -1)
    ca = np.array(alpha[3 * n :], object)
    sb = np.array([(-1) ** (1 + m) for m, b in indices(N)], object)
    R = (ca @ F.reshape(M, -1)).reshape(M, -1)
    cross = ((sb * ca) @ F.reshape(M, -1)).reshape(M, -1)
    return A, B, Q1, R, cross


def shift(T, num):
    """Substitute x <- x+num on the last axis."""
    U = T.copy()
    if num:
        for k in range(U.shape[-1] - 1, 0, -1):
            U[..., k - 1 : -1] += U[..., k:] * num
    return U


def affine(T, a, r, den):
    """Polynomial in last variable. Return den^n P((a+r*y)/den)."""
    n = T.shape[-1] - 1
    u = T * np.array([den ** (n - i) for i in range(n + 1)], dtype=object)
    v = shift(u, a)
    return v * np.array([r**i for i in range(n + 1)], dtype=object)


def compact(T):
    """Replace x by x/(1+x), times (1+x)^n for nominal degree n on last axis."""
    return shift(T[..., ::-1], 1)[..., ::-1]


def chart(T, a, b, den):
    return compact(affine(T, a, b - a, den))


# Endpoints of an interval containing sqrt(2)
ROOT_DEN = 1 << 384
ROOT = isqrt(2 * ROOT_DEN**2)
require(ROOT**2 < 2 * ROOT_DEN**2 < (ROOT + 1) ** 2)

"""Build numerical data for searching. No proof depends on this script."""

from functools import lru_cache
from math import comb, factorial
import numpy as np

ld = np.longdouble
root2 = np.sqrt(ld(2))
rho = 3 - 2 * root2


def basis(N):
    return [(k - 2 * j, j) for k in range(N + 1) for j in range(k // 2 + 1)]


def prod(A, B, N):
    C = {}
    for (i, j), u in A.items():
        for (h, k), v in B.items():
            if i + j + h + k <= N:
                C[i + h, j + k] = C.get((i + h, j + k), 0) + u * v
    return {ij: v for ij, v in C.items() if v != 0}


def series(A, N, nmax=None):
    term = {(0, 0): 1}
    ans = [term]
    for k in range(1, (N if nmax is None else nmax) + 1):
        term = prod(term, A, N)
        ans.append(term)
    return ans


def accumulate(A, B, r):
    for ij, v in B.items():
        A[ij] = A.get(ij, 0) + v * r


@lru_cache(None)
def transform(N):
    """Coeffs [p^r] [E^a J^b] [X^m Y^2n], angular expansion via derivatives at 1."""
    t = ld(0)
    D = {}
    L = {}
    A = {}
    for k in range(1, N + 1):
        t = ld(comb(2 * k - 2, k - 1)) / 4 ** (k - 1) - t
        for i in range(k + 1):
            if i % 2:
                A[k - i, i] = root2 * t * comb(k, i) / k
            else:
                D[k - i, i] = root2 * t * comb(k, i) / k
                L[k - i, i] = -ld(2) * comb(k, i) / k
    T = {}
    for i, S in enumerate(series(A, N)):
        if i > 0 and i % 2 == 0:
            accumulate(T, S, ld(1) / factorial(i))
    V = [{} for j in range(N // 2 + 1)]
    poly = np.array([1], dtype=ld)
    for j, S in enumerate(series(T, N, N // 2)):
        for b, q in enumerate(poly):
            accumulate(V[b], S, q)
        poly = np.convolve(poly, [-j * (j + 1), 1]) / (2 * (j + 1) ** 2)
    LD = series(L, N)
    DD = series(D, N)
    ix = basis(N)
    M = len(ix)
    C = np.zeros((N + 1, M, M), dtype=ld)
    for i, (a, b) in enumerate(ix):
        S = prod(DD[a], V[b], N)
        for r in range(N - a - 2 * b + 1):
            Z = prod(S, LD[r], N)
            for k, (m, n) in enumerate(ix):
                C[r, i, k] = Z.get((m, 2 * n), ld(0)) / (factorial(a) * factorial(r))
    return C


def shift_polys():
    """Cleared Casimir with source coefficients C, E, (1-eta²)d_eta, delta²."""

    def P(*args):
        p = {(0, 0): 1}
        for z in args:
            p = prod(p, z, 20)
        return p

    A = {(0, 0): 1, (1, 1): -2, (2, 0): 1}
    B = {(0, 0): 1, (1, 1): 2, (2, 0): 1}
    G = {(0, 0): 1, (2, 0): -1}
    H = P(A, A, B, G)
    V = P({(2, 0): 4, (2, 2): -8, (4, 0): 4}, G, A)
    accumulate(V, P({(2, 0): -2}, A, A, B), 1)
    W = P({(2, 1): 8}, G, A)
    U = P({(1, 1): -4, (3, 1): -4, (2, 0): 8}, G, B)
    return H, V, W, U


@lru_cache(None)
def gamma(j):
    """Coefficient G[q][k] at shift q, target k, from spin j."""

    def eta(p):
        out = {}
        for l, c in p.items():
            if l:
                out[l - 1] = out.get(l - 1, 0) + c * l / (2 * l + 1)
            out[l + 1] = out.get(l + 1, 0) + c * (l + 1) / (2 * l + 1)
        return out

    out = {}
    for i, H in enumerate(shift_polys()):
        v = (
            {j: ld(1)}
            if i != 2
            else (
                {j - 1: ld(j * (j + 1)) / (2 * j + 1), j + 1: -ld(j * (j + 1)) / (2 * j + 1)}
                if j
                else {}
            )
        )
        term = [v]
        for _ in range(max(k for _, k in H)):
            term.append(eta(term[-1]))
        for (q, k), w in H.items():
            if q:
                for h, a in term[k].items():
                    if (q, h) not in out:
                        out[q, h] = np.zeros(4, dtype=ld)
                    out[q, h][i] += a * w
    return {(q, h): a for (q, h), a in out.items() if abs(h - j) <= q and np.max(abs(a)) > 1.0e-16}


def radials(l, D, K, mixed=True, raw=False):
    """D vector -> yields n,spin, array [x power, D point] of coefficients scaled at poles.
    The mixed coefficients are polynomials in x=(e-s)^2 unless x passed as array-valued mixed.
    """
    D = np.atleast_1d(np.asarray(D, dtype=ld))
    xx = not isinstance(mixed, bool)
    P = K + 1 if not xx and mixed else 1
    G = [{} for n in range(K + 1)]
    even = not xx and not mixed
    pole = D - (l + 1) if l and not even and K > 0 else None
    if raw:
        if pole is not None and not np.min(pole) > 0:
            raise ValueError
        pole = None
    G[0][l] = np.ones((P, len(D)), dtype=ld)
    G[0][l][1:] = 0
    for n, row in enumerate(G):
        if even and n % 2:
            continue
        for j, b in row.items():
            h = 1 + n if P > 1 else 1
            C = n * (2 * D + n - 3) + j * (j + 1) - l * (l + 1)
            if n:
                if n == 1 and j == l - 1 and pole is not None:
                    b[:h] /= -2
                else:
                    b[:h] /= -C
                    if n == 1 and pole is not None:
                        b[:h] *= pole
            fac = pole if n == 0 and pole is not None else 1
            yield n, j, b[:h] * fac
            if n == K:
                continue
            for (q, k), (a, e, d, u) in gamma(j).items():
                m = q + n
                if m > K or (even and m % 2) or k < max(0, l - m) or k > l + m:
                    continue
                if k not in G[m]:
                    G[m][k] = np.zeros_like(b)
                src = b[:h] if n or pole is None or m == 1 else b[:h] * pole
                if a or e or d:
                    G[m][k][:h] += src * (a * C + e * (D + n) + d)
                if u:
                    if P > 1:
                        G[m][k][1 : h + 1] += src * u
                    elif xx:
                        G[m][k][0] += src[0] * u * mixed


def monomials(E, J, N):
    E = np.asarray(E, dtype=ld)
    return np.array([E**a * ld(J) ** b for a, b in basis(N)]).T


def moments(l, D, K, N, mixed=True, raw=False):
    D = np.atleast_1d(np.asarray(D, dtype=ld))
    P = K + 1 if mixed is True else 1
    z = np.zeros((2 if mixed is not False else 1, P, len(D), len(basis(N))), dtype=ld)
    for n, j, b in radials(l, D, K, mixed, raw):
        m = monomials(D + n, j * (j + 1), N)
        z[j % 2, : len(b)] += rho**n * b[:, :, None] * m[None]
    return z


def check():
    for l in range(7):
        D = np.array([l + 1, l + 1.134, l + 4.5, l + 12], dtype=ld)
        for n, j, b in radials(l, D, 2, False):
            if n == 0:
                assert j == l and np.all(b == 1)
                continue
            a = ld(l)
            if j == l - 2:
                u = a * (a - 1) * (D - a - 1) / (2 * (a - 0.5) * (a + 0.5) * (D - a))
            if j == l:
                u = 0.5 * (-D * 0.25 + (D - 1) * a * (a + 1)) / ((D - 0.5) * (a + 1.5) * (a - 0.5))
            if j == l + 2:
                u = (D + a) * (a + 1) * (a + 2) / (2 * (a + 0.5) * (a + 1.5) * (D + a + 1))
            assert np.max(abs(u - b)) < 1.0e-15, (n, j, b, u)
    print("HR 3.14 passed")
    for l in range(7):
        D = np.array([l + 1, l + 1.134, l + 4.5, l + 12], dtype=ld)
        M = 12
        bs = np.zeros((M + 1, len(D)), dtype=ld)
        for n, j, b in radials(l, D, 2 * M, False):
            bs[n // 2] += b[0]
        c = ld(1)
        dif = ld(1)
        for j in range(M + 1):
            assert np.max(abs(bs[j] - c)) < 1.0e-14, (l, j, bs[j], c)
            k = ld(j - 1)
            dif *= (
                (k + 1.5)
                * (k + D)
                * (k + (D - l + 1) / 2)
                * (k + (D + l + 2) / 2)
                / ((k + 2) * (k + D + 0.5) * (k + (D - l + 2) / 2) * (k + (D + l + 3) / 2))
            )
            c += dif
    print("equal-external diagonal recurrence passed")
    for l in range(7):
        D = np.array([l + 1, l + 1.134, l + 4.5, l + 12], dtype=ld)
        x = ld(0.89) ** 2
        p0 = [(n, j, np.polynomial.polynomial.polyval(x, b)) for n, j, b in radials(l, D, 20, True)]
        for n, j, b in radials(l, D, 20, x):
            m, k, u = p0.pop(0)
            assert m == n and k == j and np.max(abs(u - b[0])) < 1.0e-13 and np.min(u) > -1.0e-13, (
                l,
                n,
                j,
                u,
                b,
            )
    print("mixed positivity and reconstruction checks passed")
    for N in [5, 9, 11]:
        C = transform(N)
        a = ld(0.54)
        M = sum(C[i] * a**i for i in range(N + 1))
        for E, j in [(0, 0), (2, 1), (2.68, 1), (16, 8)]:
            w = monomials([E], j * (j + 1), N)[0] @ M
            assert np.abs(w[1] - (E * root2 - 2 * a)) < 1.0e-15
            print(N, E, j, " ".join("%.7g" % x for x in w[:6]))


if __name__ == "__main__":
    check()

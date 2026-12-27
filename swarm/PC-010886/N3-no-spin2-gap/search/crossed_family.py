"""Experimental restricted families in the identical-scalar problem.
This is separate from TANGENT.md and does not enter any positive result.
"""

import sys
from fractions import Fraction as Q
from math import comb, factorial
from functools import lru_cache
import numpy as np
from scipy.optimize import linprog
from mellin import rise, hor, R, require


def leg(r, j):
    if (r - j) % 2 or j > r:
        return Q(0)
    m = (r + j) // 2
    return Q(comb(r, (r - j) // 2), 2**r) * Q((2 * j + 1) * 4**m, (2 * m + 1) * comb(2 * m, m))


def times_b(w, k):
    # Multiply a polynomial times (b)_k by b.
    return np.array([0, *w], object) - np.array([v * (i + k) for i, v in enumerate(w)] + [0], object)


def moments(nu, T, k, degree):
    b = Q(1)
    for i in range(k + degree + 1):
        if i >= k:
            yield b
        b *= (T + i) * (T - nu + i) / (2 * T - 2 * nu + i) / (i + 1 if i < k else 1)


def symmetric(A, T):
    # In ascending b powers.
    return np.array([A * A + T * T, -2 * T, 2], object), np.array([0, A * T, -A], object)


def cols(kind, A, T):
    y, z = symmetric(A, T)
    v = np.array([Q(1)], object)
    for _ in range(kind[0]):
        v = np.convolve(v, y)
    for _ in range(kind[1]):
        v = np.convolve(v, z)
    return v


@lru_cache(None)
def radial(D, l, K):
    S, den = R.lifted(l, K, False)
    Z = hor(den, D)
    return [{j: Q(hor(v[0], D), Z) for j, v in row.items()} for row in S]


def data(nu, N, deg, other=False):
    h = Q(1, 2) + nu * int(other)
    kinds = sorted(
        [(i, j) for i in range(deg // 2 + 1) for j in range(deg // 3 + 1) if 2 * i + 3 * j <= deg],
        key=lambda z: 2 * z[0] + 3 * z[1],
    )
    U = np.full((2 * N + 1, 2 * N + 1, len(kinds)), Q(0), object)
    for m in range(N + 1):
        A, T = nu * (not other) - m, h + m
        J = (
            rise(h, m)
            * rise(h - nu, m) ** 2
            * rise(h - 2 * nu, m)
            / (rise(2 * h - 2 * nu, 2 * m) * factorial(m) * rise(1 + nu * (1 if other else -1), m))
        )
        P = [cols(z, A, T) for z in kinds]
        for k in range(2 * (N - m) + 1):
            u = list(moments(nu, T, k, deg))
            vec = []
            v = np.array([Q(1)], object)
            for i in range(deg + 1):
                vec.append(sum(x * y for x, y in zip(v, u)))
                v = times_b(v, k)
            scale = 4 ** (2 * m) * 8**k * J
            q = np.array([scale * sum(x * y for x, y in zip(w, vec)) for w in P], object)
            for i in range(k + 1):
                r = 2 * m + k + 2 * i
                for n in range(2 * N - r + 1):
                    if (r + n * 2) % 2 and n == 0:
                        continue
                    v = q * (
                        (
                            rise(2 * T + 2 * k, n) / factorial(n)
                            if other
                            else comb(2 * m + 2 * k + n, n)
                        )
                        * (-1) ** n
                        * comb(k, i)
                    )
                    for j in range(r % 2, n + 1, 2):
                        e = r + 2 * n - j
                        if e <= 2 * N:
                            U[e, j + k] += v * (2**j * comb(n, j))
    X = np.full((N + 1, N + 1, len(kinds)), Q(0), object)
    for n in range(N + 1):
        for j in range(n + 1):
            for i in range(j, n + 1):
                X[n, j] += leg(2 * i, 2 * j) * U[2 * n, 2 * i]
    for n in range(N + 1):
        for j in range(n + 1):
            table = radial(2 * h + 2 * n, 2 * j, 2 * (N - n))
            for m in range(1, N - n + 1):
                for l, u in table[2 * m].items():
                    X[n + m, l // 2] -= u * X[n, j]
    return kinds, X


def probe(nu, N, deg):
    kinds, X = data(nu, N, deg)
    Y = X[:, :, 1] - X[:, :, 0] * X[0, 0, 1]
    print("zeta", nu, "basis", kinds)
    for i in range(min(7, N + 1)):
        print(i, " ".join("%.4g" % float(v) for v in Y[i, : i + 1]), flush=True)
    P = np.stack([X[i, j] for i in range(1, N + 1) for j in range(i + 1)])
    C = P[:, 1:] - P[:, :1] * X[0, 0, 1:]
    for n in range(2, deg + 1):
        count = sum(2 * i + 3 * j <= n for i, j in kinds) - 1
        M = np.array(C[:, :count], float)
        M /= np.abs(M).max(0).clip(1.0e-8)
        M /= np.abs(M).max(1).clip(1.0e-22)[:, None]
        w = linprog(np.zeros(count), -M, np.zeros(len(M)), M[1:2], [1.0], bounds=(None, None))
        print(n, w.success)


def wick(s, n, l):
    # 4**(D-2s) times the Wick squared weight. Use C_l to change normalization.
    v = 2 * rise(s - Q(1, 2), n) ** 2 * rise(s, l + n) ** 2
    v /= factorial(l) * factorial(n) * rise(Q(3, 2) + l, n)
    v /= rise(2 * s + n - 2, n) * rise(2 * s + 2 * n + l - 1, l) * rise(2 * s + n + l - Q(3, 2), n)
    return v * 4 ** (2 * n + l) * Q(4**l, comb(2 * l, l))


def levels(nu, N):
    # Divide out the leading Barnes factor (negative for the Wick branch).
    print("Shift", nu, "maximum level", 2 * N, flush=True)
    _, X = data(nu, N, 2)
    h = X[0, 0, 1]
    print("Constant subtracted", h, flush=True)
    Y = X[:, :, 1] - X[:, :, 0] * h
    print("First branch, level 2 scalar and stress", Y[1, 0], Y[1, 1], flush=True)
    count = sum(1 for i in range(1, N + 1) for j in range(i + 1) if Y[i, j] > 0)
    print(
        "Positive normalized coefficients of the new branch",
        count,
        "of",
        N * (N + 3) // 2,
        flush=True,
    )
    _, Z = data(nu, N, 2, True)
    V = Z[:, :, 1] - Z[:, :, 0] * h
    print("i, minimum of first branch, scalar Wick loss divided by Wick weight, maximum such ratio")
    for i in range(N + 1):
        ratios = [V[i, j] / wick(Q(1, 2) + nu, i - j, 2 * j) for j in range(i + 1)]
        print("%d %.8g %.8g %.8g" % (i, min(Y[i, : i + 1]), ratios[0], max(ratios)))


if __name__ == "__main__":
    if len(sys.argv) > 1:
        probe(Q(1, 40), *map(int, sys.argv[1:]))
    else:
        probe(Q(1, 40), 7, 7)
        levels(Q(1, 40), 18)

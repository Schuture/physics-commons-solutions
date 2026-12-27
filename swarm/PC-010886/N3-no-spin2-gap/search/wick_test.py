#!/usr/bin/env python3
"""Independent normalizations from Wick contractions of O_1 and O_2.

This is a diagnostic, not an input to any enclosure. In particular the spectra
here are those of Wick powers and need not satisfy the assumptions of N3.
"""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from math import factorial, prod, sqrt
from itertools import combinations, product
import mpmath as mp
import radial as R

mp.mp.dps = 65
pairs = list(combinations(range(4), 2))


@lru_cache(None)
def contractions(k):
    # Match the k[i] legs at each vertex, never contracting within a vertex.
    rows = []
    for c in product(*(range(1 + min(k[i], k[j])) for i, j in pairs)):
        if all(sum(n for n, pair in zip(c, pairs) if i in pair) == k[i] for i in range(4)):
            norm = mp.sqrt(prod(factorial(v) for v in k))
            rows.append((c, norm / prod(factorial(v) for v in c)))
    return rows


def frame(k, s, r, eta):
    a = 1 - 2 * r * eta + r * r
    b = 1 + 2 * r * eta + r * r
    distances = (4 * r * r, b, a, a, b, 4)
    raw = sum(w * prod(mp.power(y, -s * t) for y, t in zip(distances, c)) for c, w in contractions(k))
    return (2 * r) ** (s * sum(k[:2])) * mp.power(2, s * sum(k[2:])) * raw


def wick_values(u, v, s):
    """H in the five orderings used in the proof, including the alternating one."""
    p = 3 * s / 2
    a = u**s
    b = (u / v) ** s
    return (
        1 + a + b,
        1 + 2 * (a + b),
        1 + a * a + b * b + 4 * (a + b + a * b),
        (u / v) ** p * (1 + 2 * v**s + 2 * (v / u) ** s),
        u**p * (1 + 2 * v ** (-s) + 2 * u ** (-s)),
    )


def cross():
    worst = mp.mpf(0)
    orders = [(1, 1, 1, 1), (1, 1, 2, 2), (2, 2, 2, 2), (2, 1, 1, 2), (1, 2, 1, 2)]
    for z in ["0.5001", "0.51815", "0.72", "1.11", "2.45"]:
        s = mp.mpf(z)
        for r, eta in [(mp.mpf(i) / 20, mp.mpf(j) / 7) for i in (1, 4, 11, 17) for j in range(-7, 8)]:
            a = 1 - 2 * r * eta + r * r
            b = 1 + 2 * r * eta + r * r
            u, v = (4 * r / b) ** 2, (a / b) ** 2
            Y = wick_values(u, v, s)
            W = wick_values(v, u, s)
            R1 = [frame(k, s, r, eta) for k in orders]
            R2 = [
                (u / v) ** x * W[k]
                for x, k in zip((s, 3 * s / 2, 2 * s, 3 * s / 2, 3 * s / 2), (0, 3, 2, 1, 4))
            ]
            for X in (R1, R2):
                worst = max(worst, max(abs(z / t - 1) for z, t in zip(X, Y)))
            worst = max(worst, abs(Y[3] / frame(orders[-1], s, r, -eta) - 1))
    R.require(worst < mp.mpf("1e-56"))
    print(
        "direct Wick contractions, reflection sign and four crossings, max relative error",
        mp.nstr(worst, 6),
    )


def power(a, K):
    # Coefficients of (1-2*r*eta+r*r)^(-a) in r and ordinary powers of eta.
    T = [defaultdict(F) for _ in range(K + 1)]
    T[0][0] = F(1)
    for m in range(K):
        for i, w in T[m].items():
            T[m + 1][i + 1] += w * (2 * (m + a) / (m + 1))
        if m:
            for i, w in T[m - 1].items():
                T[m + 1][i] -= w * ((m + 2 * a - 1) / (m + 1))
    return T


def exact_series(a, b, K):
    """A_-^(-a) A_+^(-b), converted to Legendre coefficients."""
    A = power(F(a), K)
    B = power(F(b), K)
    P = [{0: F(1)}]
    for k in range(K):
        L = defaultdict(F)
        for j, w in P[-1].items():
            if j:
                L[j - 1] += w * F(j, 2 * j + 1)
            L[j + 1] += w * F(j + 1, 2 * j + 1)
        P.append(L)
    T = defaultdict(F)
    for n in range(K + 1):
        for m in range(n + 1):
            for i, u in A[n - m].items():
                for j, v in B[m].items():
                    for l, w in P[i + j].items():
                        T[n, l] += (-1) ** m * u * v * w
    return T


def add(*terms):
    T = defaultdict(F)
    for w, X in terms:
        for key, value in X.items():
            T[key] += w * value
    return T


def val(coeff, t):
    out = 0
    for v in coeff[::-1]:
        out = out * t + int(v)
    return out


@lru_cache(None)
def block(l, K, mixed):
    return R.lifted(l, K, mixed)


def decompose(T, D, x, mixed, K):
    """Subtract one complete family at a time, in increasing energy."""
    residual = defaultdict(F, T)
    out = {}
    for m in range(K + 1):
        for l in range(m % 2, m + 1, 2):
            c = residual[m, l]
            R.require(c >= 0)
            if not c:
                continue
            R.require(mixed or (l % 2 == 0 and m % 2 == 0))
            out[m, l] = c / 4**m
            rows, Z = block(l, K - m, mixed)
            z = val(Z, D + m)
            R.require(z > 0)
            for n, row in enumerate(rows):
                for j, A in row.items():
                    b = sum(x**i * val(u, D + m) for i, u in enumerate(A)) / z
                    R.require(b >= 0)
                    residual[n + m, j] -= c * b
    R.require(not any(residual.values()))
    return out


def families(K):
    free = add((1, exact_series(1, 0, K)), (1, exact_series(0, 1, K)))
    tower = decompose(free, F(1), F(0), False, K)
    R.require(tower[2, 2] == F(1, 4) and all(m == j for m, j in tower))
    print("free scalar spin-two primary coefficient", tower[2, 2])
    for s in (F(501, 1000), F(13, 25), F(3, 4), F(1), F(11, 10)):
        # A single uncontracted field gives exactly one primary, to all tested levels.
        one = decompose(exact_series(s, 0, K), s, s * s, True, K)
        R.require(one == {(0, 0): 1})
        # The two-particle contributions to H_1111, H_1122 and H_2222
        # are in the ratio 1:2:4 at each energy and spin.
        two = add((1, exact_series(2 * s, 0, K)), (1, exact_series(0, 2 * s, K)))
        tw = decompose(two, 2 * s, F(0), False, K)
        R.require(tw[0, 0] == 2)
        R.require(len(tw) == (K // 2 + 1) * (K // 2 + 2) // 2)
        # The other Wick sectors in the reflection-positive mixed and even channels.
        three = add((1, exact_series(3 * s, 0, K)), (2, exact_series(s, 2 * s, K)))
        four = add(
            (1, exact_series(4 * s, 0, K)),
            (1, exact_series(0, 4 * s, K)),
            (4, exact_series(2 * s, 2 * s, K)),
        )
        th = decompose(three, 3 * s, s * s, True, K)
        fr = decompose(four, 4 * s, F(0), False, K)
        R.require(th[0, 0] == 3 and fr[0, 0] == 6)
        # Two independent Gaussian fields. Check the same odd recursion
        # with a generic difference of dimensions, and all integer spins.
        e = F(139, 100)
        independent = decompose(exact_series(s + e, 0, K), s + e, (e - s) ** 2, True, K)
        R.require(len(independent) == sum(1 + m // 2 for m in range(K + 1)))
        print(
            "exact families through level",
            K,
            "s",
            s,
            "counts",
            list(map(len, (one, tw, th, fr, independent))),
        )


def weight():
    # Supremum estimate used to remove the factor (4*r_*)^D z(2-z).
    a, b, q = F(47, 125), F(6863, 10000), F(23, 100) * F(27, 20)
    R.require((12 - b) ** 2 < 128)
    R.require(sum((4 * a / 5) ** i / factorial(i) for i in range(4)) > F(27, 20))
    disc = (2 * b**3 - q * a) ** 2 - 4 * b**3 * q * (1 - 4 * a / 5)
    R.require(disc < F(-7, 100000))
    largest = max(
        (4 * (3 - 2 * sqrt(2))) ** (3 + j / 10000) * (j / 10000) * (2 - j / 10000)
        for j in range(20001)
    )
    R.require(largest < 0.23)
    print("spin-two weight factor sampled maximum", largest, "quadratic discriminant", disc)


if __name__ == "__main__":
    cross()
    families(10)
    weight()

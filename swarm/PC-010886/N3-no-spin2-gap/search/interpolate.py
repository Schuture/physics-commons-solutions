#!/usr/bin/env python3
"""Small exact and numerical checks of INTERPOLATION.md.
The block samples in this diagnostic omit high radial terms.
"""

from fractions import Fraction as F
from math import comb, prod
from pathlib import Path
import sys
import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import radial


def rise(x, n):
    return prod(x + i for i in range(n))


def legendre_coefficients(m):
    c = [1]
    for _ in range(m):
        nxt = [0] * (len(c) + 1)
        for j, x in enumerate(c):
            nxt[j + 1] += x * F(j + 1, 2 * j + 1)
            if j:
                nxt[j - 1] += x * F(j, 2 * j + 1)
        c = nxt
    return c


def gram(s):
    for m in range(47):
        v = legendre_coefficients(m)
        assert sum(v) == 1 and min(v) >= 0
        if m >= 2 and m % 2 == 0:
            assert v[2] == F(5 * m, (m + 1) * (m + 3))
            assert v[2] >= F(1, m + 1)
        for k in range(m // 2 + 1):
            j = m - 2 * k
            c = (
                (2 * j + 1)
                * rise(s, m - k)
                * rise(s - F(1, 2), k)
                / (rise(1, k) * rise(F(3, 2), m - k))
            )
            assert c >= (s - F(1, 2)) ** m * v[j]
        assert sum(comb(m, k) ** 2 for k in range(m + 1)) <= 4**m
    print("Gram comparison and projection constants passed at", s)


def residue_test(s, shift, N):
    # Test the disk interpolation for a polynomial. The remainder is the
    # constant term after division by the Blaschke product on a unit circle.
    m = shift
    x = [2 * s + 2 + 2 * i for i in range(N)]
    w = [(d - 3) / (d + 3 + 2 * m) for d in x]
    B0 = prod(-q for q in w)
    assert abs(B0) == rise(s - F(1, 2), 3 + m) / rise(s - F(1, 2) + N, 3 + m)
    co = []
    for i, t in enumerate(w):
        inv = (1 - t * t) * prod((1 - t * q) / (t - q) for j, q in enumerate(w) if i != j)
        assert abs(inv) == (1 - t * t) * prod(
            (x[i] + y + 2 * m) / abs(x[i] - y) for j, y in enumerate(x) if i != j
        )
        co.append(-B0 * inv / t)
    # For g(t)=t^k, integrate g(t)/(B(t)t) around the disk. On a larger
    # circle, use the t^{-k} coefficient of 1/B(t) expanded at infinity.
    a = [F(1)] + [F(0)] * 5
    for t in w:
        b = [-t] + [(1 - t * t) * t**j for j in range(5)]
        a = [sum(a[j] * b[i - j] for j in range(i + 1)) for i in range(6)]
    for k in range(6):
        assert sum(c * t**k for c, t in zip(co, w)) + B0 * a[k] == int(k == 0)
    return x, co, B0


def dec(x):
    return mp.mpf(x.numerator) / x.denominator


def samples():
    mp.mp.dps = 110
    s = F(10363, 20000)
    T = radial.coefficients(2, 16, False)
    d = [list(reversed(radial.denpoly(2, n, False))) for n in range(0, 17, 2)]
    z = mp.mpf(".27")

    def G(D, x):
        r = (1 - mp.sqrt(1 - x)) / (1 + mp.sqrt(1 - x))
        return (
            (1 - x) ** (2 * dec(s))
            * r**D
            * sum(
                r ** (2 * i)
                * sum(mp.polyval(list(reversed(A[0])), D) / c for A, c in row.values())
                / mp.polyval(d[i], D)
                for i, row in enumerate(T[::2])
            )
        )

    def value(D):
        return G(D, z) - G(D, 1 - z)

    def regular(D):
        return prod((D - t) / (D + t) for t in [2, F(1, 2), F(1, 4)]) / (D + 100) ** 100

    y = value(3)
    for N in (2, 8, 24, 64, 112):
        nodes, co, B0 = residue_test(s, 0, N)
        coef = [dec(c * regular(x) / regular(F(3))) for x, c in zip(nodes, co)]
        approx = mp.fdot(coef, [value(dec(x)) for x in nodes])
        print(
            "nodes",
            N,
            "product",
            mp.nstr(dec(abs(B0)), 5),
            "jet sample error",
            mp.nstr(abs(approx - y), 7),
            "largest multiplier",
            mp.nstr(max(map(abs, coef)), 5),
        )
        R = (1 - mp.sqrt(z)) / (1 + mp.sqrt(z))
        bound = 2 * sum((k + 3) * comb(k + 100, 100) * R**k for k in range(17))
        bound /= mp.mpf(100) ** 100 * dec(regular(F(3)))
        assert abs(approx - y) <= bound * dec(abs(B0))
    for n in (1, 3, 8):
        for t in (1, 3, 10):
            residue_test(s, t, n)
    print("disk residues and shifted products passed")


if __name__ == "__main__":
    for s in (F(101, 200), F(7, 10), F(99, 100)):
        gram(s)
    samples()

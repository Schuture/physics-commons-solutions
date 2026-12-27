#!/usr/bin/env python3
"""Exact constants and small numerical examples for JETS.md.
Only the example truncates blocks and uses floating-point linear algebra.
"""

from fractions import Fraction as F
from functools import lru_cache
from math import comb, prod, log
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import radial


def constants():
    x = F(1, 16)
    v = (1 + 4 * x) / (1 - x) ** 6 - 1
    assert 1 / (1 - v) < 7
    assert sum((j + 1) * comb(j + 4, 4) * x**j for j in range(1, 30)) < v
    r = F(172, 1000)
    y = F(111, 100)
    assert (4 * r) ** 2 * F(101, 100) * y**2 < F(3, 5)
    assert y * y < F(5, 4)
    for m in range(1, 21):
        k = 40 * m
        h = 8 * (m + 1) ** 2 * 500**m * (2 * m + 2 * k + 3) * F(3, 5) ** (k + 1)
        assert h < F(1, 500)
        assert 2 * m + 2 * k + 3 <= 85 * m
    assert 8 * 500 * F(3, 5) ** 40 < F(1, 100)
    x = F(1, 25)
    assert r**2 * F(101, 100) * y * y < x
    assert y * y * (3 + 52 * x / (1 - x)) / (1 - x) ** 26 < 100
    print("Norm bound for the higher levels", v)
    print("Bound on the inverse", 1 / (1 - v))
    print("Tail and derivative estimates passed")


def gram():
    for r in range(0, 62, 2):
        # coefficients of eta^r via orthogonality and Rodrigues
        for j in range(0, r + 1, 2):
            c = F(
                (2 * j + 1) * prod(range(1, r + 1)),
                prod(range(r - j, 0, -2)) * prod(range(r + j + 1, 0, -2)),
            )
            assert c >= F(1, 2**j * (r - j + 1))
        for s in (F(101, 200), F(3, 4), F(7, 5)):
            for k in range(r // 2 + 1):
                a = prod((s + i) / (F(3, 2) + i) for i in range(r - k))
                b = prod((s - F(1, 2) + i) / (1 + i) for i in range(k))
                assert a * b >= (s - F(1, 2)) / (2 * (r + 1) ** 2)
    print("Angular and Gram comparisons passed")


def horner(coeff, x):
    z = 0
    for a in reversed(coeff):
        z = z * x + int(a)
    return z


@lru_cache(None)
def coefficients(l, k):
    T = radial.coefficients(l, 2 * k, False)
    return [(T[2 * i], radial.denpoly(l, 2 * i, False)) for i in range(k + 1)]


def column(d, l, k):
    for i, (row, den) in enumerate(coefficients(l, k)):
        u = horner(den, d)
        out = {j: horner(M[0], d) / (u * c) for j, (M, c) in row.items()}
        assert all(y >= 0 for y in out.values())
        if i >= 1:
            assert d >= 2 * l + 3
            for j in out:
                assert 2 * i * (2 * d + 2 * i - 3) + j * (j + 1) - l * (l + 1) >= 2 * i * (d + 2 * i)
        assert sum(y * y * F(2 * l + 1, 2 * j + 1) for j, y in out.items()) <= comb(i + 4, 4) ** 2
        yield out


def example(m=3, K=6, end=10):
    # Much smaller K than in the proof, for this example alone.
    s = F(10363, 20000)
    r = 3 - 2 * np.sqrt(2.0)
    B = 44 * m
    L = 2 * m + 2 * end
    # P_j(sqrt(1+Y))
    P = np.zeros((L + 1, L + 1))
    for j in range(0, L + 1, 2):
        pol = np.polynomial.Legendre.basis(j).convert(kind=np.polynomial.Polynomial)
        for i, a in enumerate(pol.coef[::2]):
            for b in range(i + 1):
                P[j, b] += a * comb(i, b)
    P[:, 0] = 1.0
    basis = [(a, b) for a in range(m + 1) for b in range(m + 1 - a)]
    W = np.zeros((end + 1, L + 1, len(basis)))
    for col, (a, b) in enumerate(basis):
        e = np.linalg.solve(P[: 2 * b + 1 : 2, : b + 1].T, np.eye(b + 1)[-1])
        for k in range(a + 1):
            W[k, : 2 * b + 1 : 2, col] = e * ((-1) ** (a - k) * comb(a, k) / r ** (2 * k))
    for k in range(K + 1):
        for l in range(0, 2 * m + 2 * k + 1, 2):
            for i, row in enumerate(column(2 * s + 2 * B + 2 * k, l, end - k)):
                if i == 0:
                    continue
                for j, t in row.items():
                    W[k + i, j] -= float(t) * W[k, l]
    J = np.eye(len(basis))
    for k in range(K + 1, end + 1):
        for a, (i, j) in enumerate(basis):
            J[a] -= (r ** (2 * k) * comb(k, i)) * (P[:, j] @ W[k])
    err = np.linalg.norm(J - np.eye(len(J)), 1)
    assert err < 0.01
    print("Numerical truncated example at order", m, "with K", K, "through level", 2 * end)
    print("Norm of the jet error %.6g" % err)
    print(
        "Norm of the corrected jet error %.6g"
        % np.linalg.norm(J @ np.linalg.inv(J) - np.eye(len(J)), 1)
    )


def stress():
    s = 0.51815
    m = 3
    B = 44 * m
    A = 2 * s + 2 * B
    r = 3 - 2 * np.sqrt(2.0)
    low = 2 * log(s - 0.5) - 82 * m * log(2) - 5 * log(4 * B + 1)
    factor = log(14) + m * log(4) + 40 * m * log(16) + 0.5 * log(164 * m + 1)
    norm = log(100 * (m + 1) ** 2) + m * log(200 * B / m) - A * log(r)
    print(
        "Example lower bound log10(p) for s = %.5f, m = %d, B = %d" % (s, m, B),
        "%.8f" % ((low - factor - norm - log(2)) / log(10)),
    )
    assert np.sqrt(2.0) * 3 - 3 > 1
    for s in (0.501, 0.54, 0.99, 1.49):
        for j in range(0, 51):
            w = 2 * 4 ** (2 * s) * prod((4 * s + i) / (1 + i) for i in range(2 * j))
            assert w <= 128 * comb(2 * j + 5, 5)
    print("Wick tail coefficient comparisons passed")


if __name__ == "__main__":
    constants()
    gram()
    example()
    stress()

#!/usr/bin/env python3
"""Checks for the finite-jet and lightcone estimates. Diagnostic only."""

from fractions import Fraction as F
from math import ceil, comb, exp, log, sqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
from numpy.polynomial.polynomial import polyval
import radial


def binomials(x, n):
    b = [F(1)]
    for j in range(1, n + 1):
        b.append(b[-1] * (x + 1 - j) / j)
    return b


def moments():
    n = 19
    count = 0
    for s in [F(51, 100), F(2, 3), F(99, 100)]:
        for a in map(F, ["0", "0.5", "1.73", "2", "6.04", "15.1", "19.2", "32"]):
            for b in map(F, ["0", "0.9", "2.5", "5", "19", "30.2"]):
                k = ceil(a - s) + ceil(b - s)
                u = binomials(a - s, n)
                v = binomials(b - s, n)
                y = a + b - 2 * s
                w = binomials(y, n)
                for i in range(n + 1):
                    sec = sum(abs(u[j] * v[i - j]) for j in range(i + 1))
                    assert sec <= sum((i - t + 1) * comb(k, t) for t in range(i + 1))
                    assert comb(k, i) <= sum(comb(2, t) * abs(w[i - t]) for t in range(min(i + 1, 3)))
                    if y < i - 1:
                        assert abs(w[i]) <= i + 1
                    if y < i + 1:
                        assert abs(w[i]) <= i + 1
                    if y >= i + 1 and i < n:
                        assert abs(w[i]) <= (i + 1) * abs(w[i + 1])
                    count += 1
    for m in [9, 17, 41, 101]:
        for k in [m - 1, m, m + 100, m * m]:
            for j in range(m // 4 + 1):
                assert comb(k, j) * 2 ** (m // 3 - m // 4) <= comb(k, m // 3)
    print("Rational binomial tests", count, "and high-energy ratios OK")
    # Generalized free expansion in a single diagonal variable
    # 4^s * ((1+t)^(-2s)+4^(-s)+(1-t)^(-2s)).
    for s in [0.505, 0.518, 0.91]:
        M = 2 + 4 ** (-s)
        vals = [0.0] * (n + 1)
        c = 4 ** (-s)
        for k in range(400):
            p = 1.0
            for j in range(n + 1):
                vals[j] += c * p
                p *= max(0, k - j) / (j + 1)
            c *= 0.5 * (2 * s + k) / (k + 1)
        lost = 0.0
        for i in range(1, n + 1, 2):
            ident = float(binomials(-2 * F(str(s)), i)[i])
            lost = max(lost, abs(ident + vals[i]))
        assert lost < 2.0e-12 and M < 1 + 1 / (sqrt(2) - 1)
        print("Wick odd diagonal identities", s, "max error %.3g" % lost)


def powers(z):
    return z / (1 + sqrt(1 - z)) ** 2


def block(D, l, L=12):
    C = radial.coefficients(l, L, False)
    terms = []
    for n in range(0, L + 1, 2):
        den = polyval(D, np.asarray(radial.denpoly(l, n, False), float))
        for j, (A, d) in C[n].items():
            s = polyval(D, np.asarray(A[0], float)) / (den * d)
            for i in range(j + 1):
                c = comb(2 * i, i) * comb(2 * (j - i), j - i) / 4**j
                terms.append(((D + n - j) / 2 + i, (D + n + j) / 2 - i, c * s))
    a, b, p = np.array(terms).T

    def value(z, w):
        y = p * (powers(z) ** a) * (powers(w) ** b)

        def jet(x, h):
            d = h / sqrt(1 - x)
            return d @ y, (d * d - d + 0.5 * x * d / (1 - x)) @ y

        return y.sum(), *jet(z, a), *jet(w, b)

    return value


def casimir():
    # Check the operator and signs on a short radial sum away from the cut.
    for D, l in [(1.03, 0), (3.0, 2), (3.047, 2), (5.5, 4)]:
        g = block(D, l)
        c = 0.5 * (D * (D - 3) + l * (l + 1))
        err = 0
        for z, w in [(0.04, 0.29), (0.09, 0.18), (0.15, 0.35)]:
            a, b, d, e, f = g(z, w)
            residual = (
                (1 - z) * d
                - z * b
                + (1 - w) * f
                - w * e
                + (w * (1 - z) * b - z * (1 - w) * e) / (z - w)
                - c * a
            )
            err = max(err, abs(residual / a))
        assert err < 1.0e-8
        # Only diagnostics on these finite partial sums.
        for z in [2**-20, 0.03, 0.25]:
            for w in [0.5, 0.65, 0.85, 0.99]:
                a, b, d, e, f = g(z, w)
                assert (1 - z) * (-d) + (z + w * (1 - z) / (w - z)) * b <= 3 * a
                assert ((1 - w) * f - w * e) / w**2 <= 4 * (D + 2) ** 2 * a
                if l == 2 and D == 3:
                    assert 4**D * a >= (3 / 8) * z**0.5 * w**2.5
        print("Casimir sample D", D, "l", l, "relative residual %.3g" % err)


def estimate():
    checks = 0
    for x in [0, 0.25, 0.5, 1, 2, 3, 4, 10, 20, 200, 1200]:
        for v in [0.001, 0.01, 0.125, 0.25]:
            for h in [1 / 2, 0.16, 1 / 18, 1 / 128, 1 / 5000]:
                w = 1 - h
                assert -(1 - v) * x * x + (1 + w * (1 - v) / (w - v)) * x <= 3
                assert h * x / w * (w / (1 - h / 2)) ** x <= 4
                for J in [2, 3, 5, 20]:
                    K = 2 * (x + J + 2) / (J + 1)
                    assert log(K + 5) + 2 * K - 0.5 * x * log(32) <= log(8) + 6
                    assert log(2 * (x + J + 2) + 1) + 4 * (x + J + 2) - 6.5 * x * log(
                        2
                    ) <= 4 * J + 8 + log(2 * J + 5)
                    checks += 1
    for m in [101, 1001, 10001, 10**6, 10**10]:
        J = int(m**0.25)
        h = 1 / (2 * (J + 1) ** 2)
        print("m", m, "J", J, "log factor from missing tail", round(4 * J - h * (m - 2) / 4, 2))
    print("Energy and ODE comparison tests", checks, "OK")


if __name__ == "__main__":
    moments()
    casimir()
    estimate()

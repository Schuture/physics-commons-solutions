#!/usr/bin/env python3
"""Diagnostics of the spin-two estimates at complex dimension in NOTES §8.
Floating point only. In particular a mesh maximum is not an upper bound.
"""

from pathlib import Path
import sys
import numpy as np
from numpy.polynomial import legendre as leg
from numpy.polynomial.polynomial import polyval

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import radial


def levels(K=12):
    seq = radial.coefficients(2, K, False)
    theta = np.linspace(0, np.pi, 4097)
    t = np.cos(theta)
    for D in (3, 3.02, 4 + 1j, 3 + 12j, 10 - 7j, 38 + 92j):
        vals = {}
        norms = {}
        bern = ratio = residual = 0.0
        for n in range(0, K + 1, 2):
            denom = polyval(D, np.asarray(radial.denpoly(2, n, False), float))
            c = np.zeros(n + 3, complex)
            for j, (A, s) in seq[n].items():
                c[j] = polyval(D, np.asarray(A[0], float)) / (s * denom)
            f = leg.legval(t, c)
            fprime = -np.sin(theta) * leg.legval(t, leg.legder(c))
            norms[n] = np.max(abs(f))
            vals[n] = (f, fprime)
            for a in (0.0, 0.17, 1.0, 2.0, 2.4):
                h = np.exp(1j * a)
                lhs = (f * h).real ** 2 + ((fprime * h).real / (n + 2)) ** 2
                bern = max(bern, np.max(lhs) / norms[n] ** 2)
            if n:
                j = np.arange(n + 3)
                dif = leg.legval(t, c * (n * (2 * D + n - 3) + j * (j + 1) - 6))
                for k in range(0, n, 2):
                    v, w = vals[k]
                    dif -= 4 * (
                        (D + k) * (0.5 + np.cos((n - k) * theta)) * v + np.sin((n - k) * theta) * w
                    )
                residual = max(residual, np.max(abs(dif)) / (1 + norms[n] * (abs(D) + n) * n))
                bound = 6 * sum((k + abs(D) + 4 / 3) * norms[k] for k in range(0, n, 2)) / n**2
                ratio = max(ratio, norms[n] / bound)
        print(
            "D",
            D,
            "Bernstein ratio %.9g maximum principle recursion ratio %.9g residual %.2g"
            % (bern, ratio, residual),
        )
        assert ratio < 1.001 and bern < 1.001 and residual < 1.0e-10


def strip():
    z = np.linspace(0, 1, 61)[:, None] + 1j * np.linspace(-1, 1, 101)
    x = np.sqrt(1 - z)
    a = (1 - x) / (1 + x)
    mask = x != 0
    y = abs(x[mask]) / (1 - abs(a[mask]))
    bound = (1 + 2**0.25) ** 2 / np.sqrt(2)
    print("M=1 maximum of |sqrt(1-z)|/(1-|rho|) on mesh %.8g vs %.8g" % (max(y), bound))
    assert max(y) <= bound


if __name__ == "__main__":
    levels()
    strip()

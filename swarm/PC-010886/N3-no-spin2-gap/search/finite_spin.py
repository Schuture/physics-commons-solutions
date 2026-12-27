"""Numerical small cases for the finite-order extension in SPIN.md."""

import math
import cmath
import numpy as np
from scipy.special import hyp2f1, gammaln
from diagonal_tests import taylor
import mpmath as m


def require(x):
    if not x:
        raise ArithmeticError("finite-spin test")


def moments():
    count = 0
    for E in map(m.mpf, ("40", "79.35", "182.1", "1001.9")):
        for s in map(m.mpf, (".505", ".59", ".999")):
            for A in (m.mpf(".25"), E / 4, E / 3, E / 2, E - 1):
                B = E - A
                P = taylor(2 * (A - s), 2 * A + 2 * s, 7)
                Q = taylor(2 * (B - s), 2 * B + 2 * s, 7)
                for n in range(8):
                    v = sum(abs(P[i] * Q[n - i]) for i in range(n + 1))
                    require(v <= m.rf(4 * E + 8 * s, n) / m.factorial(n))
                    count += 1
    for E, J in ((450, 101), (800, 101), (12800, 101), (900, 201)):
        for n in range(1, J // 100 + 1):
            require(m.power(20 * E / n, n) < m.exp(-0.9 * J) * m.power(E / J, J))
    print("Two-argument Taylor bounds passed", count)


def Z(r):
    return 4 * r / (1 + r) ** 2


def q(z):
    a = cmath.sqrt(z)
    b = cmath.sqrt(1 - z)
    return (a - b) / (a + b)


def geometry():
    worst = 10.0
    for x in (0.04, 0.0001, 1.0e-6):
        a = math.sqrt(x)
        for v in np.linspace(-math.pi / 2, math.pi / 2, 301):
            t = a + 1j * v
            z = Z(x * cmath.exp(t))
            Q = q(z)
            worst = min(worst, (1 - abs(Q)) / a)
            for u in (0.0, 0.1, 0.9, 2.2):
                V = t + u
                w = Z(cmath.exp(-V))
                W = q(w)
                require(abs(W - (1 - cmath.sinh(V / 2)) / (1 + cmath.sinh(V / 2))) < 1.0e-9)
                worst = min(worst, (1 - abs(W)) / a)
    print("Minimum disk slack divided by contour shift on sample", worst)
    require(worst > 0.1)


def inPlane():
    # Product expansion of the two nonconstant Wick terms. For a collinear
    # (s+n) module the two weights are related by the sign (-1)^n.
    s = 0.525
    n = np.arange(41)
    a = s + n
    vals = (
        2 * gammaln(a) - 2 * gammaln(s) + gammaln(2 * s + n - 1) - gammaln(2 * a - 1) - gammaln(n + 1)
    )
    h = np.exp(vals) * 4**a

    def radial(r):
        return h * r**a * hyp2f1(0.5, a, a + 0.5, r * r)

    ij = n[:, None] + n
    W = 1 + (-1.0) ** ij
    for r in (0.04, 0.2, -0.06 + 0.15j):
        z = Z(r)
        v = radial(r)
        require(abs(sum(v) - (z / (1 - z)) ** s) < 1.0e-12)
        require(abs(v @ ((-1.0) ** n) - z**s) < 1.0e-12)
    x = 0.04
    t = math.sqrt(x) + 0.57j
    z, w = Z(x * cmath.exp(t)), Z(cmath.exp(-t))
    R = radial(x * cmath.exp(t))
    S = radial(cmath.exp(-t))

    def rho(z):
        return z / (1 + cmath.sqrt(1 - z)) ** 2

    rc = radial(rho(1 - z))
    sc = radial(rho(1 - w))
    small = []
    for bound in [8, 16, 24, 32, 40]:
        P = W * (ij <= bound)
        d = (1 + R @ P @ S) / (z * w) ** s
        e = (1 + rc @ P @ sc) / ((1 - z) * (1 - w)) ** s
        small.append(float(abs(d - e)))
    print("Plane cut Wick crossing errors at five increasing cutoffs", small)
    require(small[-1] < small[0] / 200)
    # Extract an Abel frequency with a direct vertical integral.
    B = np.exp(gammaln(2 * a) - 2 * gammaln(a) + vals)
    P = W * (ij <= 20)
    for L in (2, 4, 8, 12):

        def J(V):
            T = math.sqrt(x) + 1j * V
            p = radial(x * cmath.exp(T))
            return p @ P @ (B * np.exp(-a * T)) * cmath.exp(L * T) / (4 * x) ** s

        points = np.linspace(-math.pi / 2, math.pi / 2, 161, endpoint=False)
        val = sum(map(J, points)) / len(points)
        exact = 0.0
        for i in range(21):
            coef = 1.0
            k = 0
            while 2 * i + L + 2 * k <= 20:
                exact += 2 * h[i] * x ** (i + 2 * k) * B[i + L + 2 * k] * coef / 4**s
                coef *= ((0.5 + k) * (a[i] + k)) / ((k + 1) * (a[i] + 0.5 + k))
                k += 1
        print("Frequency test", L, "absolute error", abs(val - exact))
        require(abs(val - exact) < 1.0e-10)


if __name__ == "__main__":
    moments()
    geometry()
    inPlane()

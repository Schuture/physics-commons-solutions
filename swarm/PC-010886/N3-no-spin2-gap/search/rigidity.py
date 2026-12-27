"""Small tests for RIGIDITY.md, independent of the proofs of the bounds."""

import math
from fractions import Fraction as Q
import numpy as np
from scipy.special import loggamma, gamma
from crossed_family import require, data


def kernel(nu=Q(1, 40), N=5):
    exponents = [i + j for i in range(N) for j in (Q(0), nu)]
    count = 0
    for n, h in enumerate(exponents):
        lam = exponents[: n + 1]
        c = [
            Q(1) * math.prod((x + y + 5) for y in lam[:-1]) / math.prod(x - y for y in lam if x != y)
            for x in lam
        ]
        for y in lam:
            val = sum(p / (x + y + 5) for x, p in zip(lam, c))
            if y < h:
                require(val == 0)
            else:
                require(c[-1] * val == Q(1) / (5 + 2 * h))
            count += 1
    print("Exact projection norm and orthogonality", count)


def geometry():
    tested = 0
    for u in (0.2, 0.75, -1.1, 1j, -4.9, 0.24 + 2.0j, 1.0 - 1.0e-4 + 1.0e-3j):
        for v in (1.0e-4, 0.3, 0.95):
            p = np.roots([1.0, u - v - 1.0, v])
            q = (1.0 - np.sqrt(p)) / (1.0 + np.sqrt(p))
            require(min(p.real) > 0 and min(1 - abs(q)) >= np.sqrt(v) / 80)
            tested += 1
    for t in np.linspace(0, 2 * np.pi, 2001):
        u = np.exp(1j * t)
        require(3.0 - abs(u + 2) + 1.0e-12 >= abs(1.0 - u) ** 2 / 3)
    print("Radial root and disk comparisons", tested, 2001)


def gamma_test(s):
    nu = s - 0.5
    c = s / 3
    ix = np.arange(-32.0, 33.0) * 0.17
    a, b = ix[:, None], ix[None, :]
    T = -abs(a) - abs(b) - abs(a + b)
    for y in (0.02, 0.1, 0.41):
        alpha = 2 * np.arctan(y) - 2 * np.pi
        E = np.pi * T + alpha * a - np.pi * b
        require((E <= -(abs(b) + y * abs(a)) * 0.9 + 1.0e-9).all())
    A = c + 1j * np.arange(-60, 61)
    C = s - A - c
    r = abs(gamma(A) * gamma(A - nu) * gamma(C) * gamma(C - nu)) * np.exp(2 * np.pi * abs(A.imag))
    require(min(r * (1 + abs(A)) ** (1 + 2 * c)) > 1)
    B = c + 0.47j

    def value(Y):
        A = c - 1j * Y
        C = s - A - B
        logg = loggamma(A) + loggamma(A - nu) + loggamma(C) + loggamma(C - nu)
        lim = -4 * np.pi**2 * np.exp(1j * np.pi * nu) * (-A) ** (-1 - 2 * B)
        return abs(np.exp(logg + 2j * np.pi * A) / lim - 1.0)

    errs = [value(k) for k in (20.0, 200.0, 2000.0)]
    require(errs[-1] < 0.002 and errs[0] > 50 * errs[-1])
    print("Gamma ratio errors on the Regge ray", errs)


def low():
    for nu in (Q(1, 200), Q(1, 40), Q(1, 6), Q(6, 25)):
        _, X = data(nu, 1, 0)
        require(X[0, 0, 0] == 1)
        require(X[1, 0, 0] == (4 * nu**2 - 1) / (2 * (1 - nu) ** 2) < 0)
        require(X[1, 1, 0] == 2 * nu / (1 - nu) > 0)
    print("Exact low coefficients of the constant polynomial passed")


def ray(s=0.525, M=2.5, step=0.032):
    # Polynomial A^2+B^2+C^2-1413/20800.
    nu = s - 0.5
    c = s / 3
    b = np.arange(-6, 6 + step / 2, step)
    B = c + 1j * b
    g = gamma(B) * gamma(B - nu)
    target = (
        1j
        * np.exp(1j * np.pi * nu)
        * (-1.0)
        * 2
        * np.sum(g * gamma(2 - 2 * B) * M ** (2 * B - 2))
        * step
    )
    errors = []
    for y in (0.2, 0.1, 0.05, 0.025):
        lu = np.log(1.0 - y * y + 1j * M * y) - 2j * np.pi
        lv = 2 * np.log(y) - 1j * np.pi
        val = 0.0
        im = np.arange(-12 / y, 8.0, step)
        for batch in np.array_split(im, math.ceil(len(im) / 128)):
            A = c + 1j * batch[:, None]
            C = s - A - B
            q = loggamma(A) + loggamma(A - nu) - lu * A + np.log(g) - lv * B
            q += loggamma(C) + loggamma(C - nu)
            val += np.sum(np.exp(q) * (A * A + B * B + C * C - 1413 / 20800))
        val *= (step * y / (2 * np.pi)) ** 2
        errors.append(abs(val - target) / abs(target))
    print("Quadratic polynomial Regge test, limiting value", target)
    print("Scaled relative errors", errors)
    require(errors[-1] < errors[0] / 3 and errors[-1] < 0.05)


if __name__ == "__main__":
    kernel()
    geometry()
    gamma_test(0.525)
    low()
    ray()

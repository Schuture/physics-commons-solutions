"""Small-case checks of the analytic bounds and the radial coordinate change."""

import sys, math, cmath
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from diagonal import K, UNIT, require
from crossed_family import radial

mp.mp.dps = 70


def root(z):
    return cmath.sqrt(z)


def rho(z):
    return z / (1 + root(1 - z)) ** 2


def R(z):
    return root(z) * root(1 - z)


def cut(z):
    return (2 - R(z)) / (2 + R(z))


def k(d, z):
    return sum(c * cut(z) ** j for j, c in enumerate(K[d])) / UNIT


def contact():
    for D in (6, 5):
        s = (1 + 7 / D) / 4
        margin = 1.0e100
        for t in np.geomspace(1.0e-4, 1.0e4, 800):
            x = t / (1 + t)
            v = (1 + t) ** (-0.5)
            Z = -t + 0.0j
            Y = math.sqrt(x) / (1 + v)
            rhs = v ** (7 / D) * (v * k(D, x).real + 16 * Y**4)
            margin = min(margin, (rhs - k(D, Z).real) / x)
            require(abs(rho(Z) + rho(x)) < 1.0e-13)
            require(abs((1 - v) / (1 + v) - rho(x)) < 1.0e-11)
            require(abs((4 * rho(x)) ** 3 / ((1 - rho(x) ** 2) * x) - 16 * Y**4 / v) < 1.0e-7)
        print("Damping polynomial", D, "sampled comparison margin divided by x", margin)
        require(margin > 0.0)
    table = radial(Q(3), 2, 32)
    require(all(sum(v.values()) == 1 - n % 2 for n, v in enumerate(table)))
    for x in [mp.mpf(i) / 10 for i in range(1, 10)]:
        r = x / (1 + mp.sqrt(1 - x)) ** 2
        require(abs(x**3 * mp.hyp2f1(2.5, 3, 5, x) - (4 * r) ** 3 / (1 - r**2)) < mp.mpf("1e-60"))
    print("Exact diagonal stress series through relative order 32, hypergeometric check passed")


def coordinates():
    c = math.sqrt(2) - 1
    lower = 1
    count = 0
    for radius in [0.1, 0.46, 0.94, 0.999, 0.999999]:
        for j in range(240):
            q = cmath.rect(radius, math.pi * j / 120)
            h = abs(1 + q * q)
            z = (1 + q) ** 2 / (2 * (1 + q * q))
            for u in (z, 1 - z):
                r = rho(u)
                lower = min(lower, (1 - abs(r)) * math.sqrt(h) / (1 - radius))
                require(abs(rho(1 - u) - ((1 - root(r)) / (1 + root(r))) ** 2) < 2.0e-8)
                X = (root(r) - c) / c / (1 + c * root(r))
                require(abs(root(r) - c * (1 + X) / (1 - c * c * X)) < 1.0e-11)
                count += 1
    print("Disk and reflection comparisons", count, "smallest radial ratio", lower)
    require(lower > 0.02)


def taylor(u, v, m):
    # [X^n] (1+X)^u(1-aX)^-v
    a = 3 - 2 * mp.sqrt(2)
    p = [mp.mpf(0), mp.mpf(1)]
    for n in range(m):
        p.append(((u + a * v - (1 - a) * n) * p[-1] + a * (n - 1 + v - u) * p[-2]) / (n + 1))
    return p[1:]


def signs():
    a = 3 - 2 * mp.sqrt(2)
    s = mp.mpf(21) / 40
    low = mp.mpf(0)
    for E in [2 * s, 2 * s + mp.mpf(".01"), mp.mpf("1.5"), 3, mp.mpf("7.2"), 17, 37]:
        u = 2 * (E - 2 * s)
        v = 2 * E + 4 * s
        f = taylor(u, v, 90)
        low = min(low, min(f))
        for i in [1, 5, 19, 47]:
            target = sum(
                mp.binomial(u, k) * mp.rf(v, i - k) * a ** (i - k) / mp.factorial(i - k)
                for k in range(i + 1)
            )
            require(abs(target - f[i]) / (1 + abs(target)) < mp.mpf("1e-35"))
        for n in range(91):
            require(f[n] >= -1 and f[n] <= 1 + mp.mpf(5) ** (2 * E + 4 * s) / mp.mpf(2) ** n)
    print("Taylor comparison, smallest sampled coefficient", mp.nstr(low, 10))
    for E in [mp.mpf("70.8"), 145, 450]:
        f = taylor(2 * (E - 2 * s), 2 * E + 4 * s, 20)
        require(all(f[i + 1] > 3 * f[i] for i in range(20)))
    # Gaussian crossing. At radial power 2s+2n the aligned positive coefficient is known.
    for n in (1, 3, 5, 7):
        tot = taylor(-4 * s, 4 * s, n)[n]
        for j in range(80):
            E = 2 * s + 2 * j
            v = 2 * mp.rf(4 * s, 2 * j) / mp.factorial(2 * j) * (4 * a) ** (2 * s) * a ** (2 * j)
            tot += v * taylor(2 * (E - 2 * s), 2 * E + 4 * s, n)[n]
        require(abs(tot) < mp.mpf("1e-50"))
    print("Transformed odd Wick jets passed")


def barriers():
    def B(z):
        return 6 + root(1 + z * (1 - z)).real

    def L(z):
        return 6 + (z - (z - 0.5) ** 3).real

    for t in np.geomspace(1.0e-8, 1.0e4, 200):
        x = min(t, 1) / (1 + t)
        for f in [B, L]:
            require(f(-t) - f(x) / (1 + t) > 0.4 * min(t, 1))
    for m in [20.0, 400.0, 2800.0]:
        for a in np.linspace(math.pi * 0.5, math.pi * 1.5, 200):
            z = 0.5 + cmath.rect(m, a)
            require(B(z) >= 6 + abs(z.imag) - 1.0e-7)
            require(L(z) / m**3 >= -6 * abs(math.sin(a)) - 3 / m**2)
    print("Comparison functions at the ray and the outer arc passed")


def boundary():
    def phi(z):
        return 32 + 4 * root(root(1 + z * (1 - z))) - root(1 - z)

    def stress(z):
        r = rho(z)
        return (4 * r) ** 3 / (1 - r * r) * z ** (-1.05)

    def derivative(z):
        return stress(z) * ((3 + 2 * rho(z) ** 2 / (1 - rho(z) ** 2)) / root(1 - z) - 1.05) / z

    N = 0.0
    for t in np.geomspace(1.0e-7, 1.0e6, 1500):
        z = 0.5 + 1j * t
        N = max(N, math.sqrt(1 + t) * 2 * abs(derivative(z).real))
        x = min(t, 1) / (1 + t)
        if t >= 1:
            N = max(N, abs(stress(x) - stress(1 - x)) * x**1.05)
        require((phi(-t).real - phi(x).real / (1 + t)) > 7.9 * min(t, 1))
        require((0.5 / root(1 - z)).real * math.sqrt(1 + t) > 0.35)
    print("Comparison on all tested scales, stress boundary norm sample maximum", N)
    require(N < 200)


if __name__ == "__main__":
    contact()
    coordinates()
    signs()
    barriers()
    boundary()

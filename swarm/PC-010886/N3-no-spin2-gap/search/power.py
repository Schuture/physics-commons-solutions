#!/usr/bin/env python3
"""Small independent checks of POWER.md. The numerical interpolation
examples use finite block sums only. They are not crossing certificates.
"""

from fractions import Fraction as F
from math import log
from pathlib import Path
import sys
import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import radial


def quadratic(D, j):
    return D * (D - 3) + j * (j + 1)


def quartic(D, j):
    return (D - 1) * (D - 2) * j * (j + 1)


def croot(n, j):
    return F(6 - j * (j + 1) - n * (n - 3), 2 * n)


def poles(K):
    roots = []
    raw = 0
    for n in range(2, K + 1, 2):
        for j in range(0, n + 3, 2):
            d = croot(n, j)
            raw += 1
            assert quadratic(d + n, j) == quadratic(d, 2)
            if quartic(d + n, j) == quartic(d, 2):
                assert d in (F(3 - n, 2), 4 - n, -1 - n)
                roots.append(d)
    assert len(set(roots)) == len(roots)
    print("Quadratic roots with multiplicity through level", K, raw)
    print("Joint resonances", len(roots))
    M = 18
    T = radial.coefficients(2, M, False)
    for n in range(2, M + 1, 2):
        for a, b in radial.factors(2, n, False):
            assert F(-a, b) in roots
        for j, (num, den) in T[n].items():
            assert den > 0 and num.shape[0] == 1
    print("Small polynomial denominator checks passed")


def bounds():
    for a in [8, 16, 32, 64, 128, 256]:
        close = []
        inv = 1
        for n in range(2, 8 * (a + 4) + 1, 2):
            near = [float(croot(n, j)) for j in range(0, n + 3, 2) if abs(a + croot(n, j)) <= 2]
            close.append(near)
        assert sum(map(len, close)) <= 20 * a

        def V(theta):
            return -sum(log(min([1.0] + [abs(x + a + theta) for x in row])) for row in close)

        # Half-integer barriers are avoided by the midpoints.
        scores = []
        for i in range(16):
            t = (i + 0.5) / 16
            if any(-a - t in row for row in close):
                continue
            scores.append(V(t))
        assert min(scores) < 10 * a
        print(
            "Shift",
            a,
            "close roots",
            sum(map(len, close)),
            "sampled min loss/a %.6g" % (min(scores) / a),
        )


def interpolation(N, turn, der):
    s = mp.mpf(".519")
    A = mp.mpf(5) / 4
    R = 8 * N
    q = 2 if der else 1
    tau = abs(turn)
    x = A + 3
    nodes = [A + 2 * s + 2 + 2 * j for j in range(N)]
    assert x < nodes[0] and nodes[-1] < R
    # An equal-leg block on the complex diagonal, through level 8.
    T = radial.coefficients(2, 8, False)
    P = [list(reversed(list(map(int, radial.denpoly(2, n, False))))) for n in range(0, 9, 2)]

    def F(z):
        d = z - A
        r = mp.log(mp.mpf(".8")) + 1j * turn
        return sum(
            mp.exp((d + 2 * i) * r)
            * sum(mp.polyval(list(map(int, reversed(a[0]))), d) / c for a, c in T[2 * i].values())
            / mp.polyval(P[i], d)
            for i in range(5)
        )

    def h(z):
        return mp.exp((2 * tau / mp.pi) * z * (mp.log(z / R) - 1))

    def pi(z):
        return mp.fprod((z - (u + A)) / (z + u + A) for u in (2, mp.mpf(".5"), mp.mpf("-.5")))

    def b(z, u):
        return (z - u) / (z + u) * (R**2 + z * u) / (R**2 - z * u)

    def family(z):
        return mp.fprod(b(z, u) ** q for u in nodes)

    for i in range(1, 20):
        for z in (1j * R * i / 20, R * mp.exp(1j * mp.pi * (i - 10) / 20)):
            assert abs(h(z)) * mp.exp(tau * abs(z.imag)) <= 1 + mp.mpf("1e-70")
            assert abs(abs(family(z)) - 1) < mp.mpf("1e-70")

    def Q(z):
        return h(z) * pi(z)

    approximation = 0
    for u in nodes:

        def regular(z):
            return (
                Q(z)
                / (z - x)
                * ((z + u) * (R**2 - z * u) / (R**2 + z * u)) ** q
                / mp.fprod(b(z, v) ** q for v in nodes if v != u)
            )

        if q == 1:
            term = regular(u) * F(u)
        else:
            term = mp.diff(regular, u) * F(u) + regular(u) * mp.diff(F, u)
            assert abs(term - mp.diff(lambda z: regular(z) * F(z), u)) < mp.mpf("1e-65")
        approximation -= family(x) / Q(x) * term
    delta = abs(F(x) - approximation)
    print(
        "Sample N =",
        N,
        "multiplicity",
        q,
        "angle",
        mp.nstr(turn, 4),
        "absolute error",
        mp.nstr(delta, 7),
    )
    return delta


if __name__ == "__main__":
    poles(200)
    bounds()
    mp.mp.dps = 100
    for turn, der in [(0, False), (mp.mpf(".42"), False), (mp.mpf("1.8"), True)]:
        a = interpolation(9, turn, der)
        b = interpolation(24, turn, der)
        assert b < a

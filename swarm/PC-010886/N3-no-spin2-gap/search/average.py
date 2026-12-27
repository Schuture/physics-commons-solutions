#!/usr/bin/env python3
"""Small cases for the three filters and the collinear weights, AVERAGE.md."""

import mpmath as mp
from fractions import Fraction

mp.mp.dps = 165


def polynomials(s, k):
    q = mp.mpf(2) ** (-s)
    r = [-q / (1 - q), 1 / (1 - q)]
    for i in range(1, k + 1):
        t = 2**i
        for j in range(2):
            r = [(v - t * u) / (1 - t) for u, v in zip(r + [0], [0] + r)]

    def difference(z):
        return [v - u for u, v in zip(z + [0], [0] + z)]

    p = difference(r)
    return r, p, difference(p)


def act(poly, values):
    return mp.fdot(poly, values[: len(poly)])


def collinear(z, h, s):
    return (1 - z) ** (h - s) * mp.hyp2f1(h, h, 2 * h, 1 - z)


def test(s, gamma, depth):
    b = gamma / (2 * (1 + s))
    theta = b / 8
    xi = b / 4
    k = int(mp.floor(mp.mpf(".5") / b)) + 2
    r, p, q = polynomials(s, k)
    assert b * (k + 1) > mp.mpf(".5") + 2 * xi
    assert b * s + 2 * s * theta < s - mp.mpf(".5") and b * s < mp.mpf(".125")
    print("s", s, "margin", gamma, "k", k, "xi", mp.nstr(xi, 9))

    def powers(y):
        return [mp.mpf(2) ** (j * y) for j in range(len(q))]

    for t in (-s, mp.mpf("-.3"), -mp.mpf("1e-18"), 0, mp.mpf("1e-15"), mp.mpf(".33"), mp.mpf("1.28")):
        R, P, Q = [act(f, powers(t)) for f in (r, p, q)]
        v = mp.mpf(2) ** t - 1
        assert min(R, Q) >= -mp.mpf("1e-94")
        assert abs(R * v - P) + abs(P * v - Q) < mp.mpf("1e-95")
        if abs(t) <= mp.mpf(".00001"):
            assert abs(P - mp.log(2) * t) <= 20 * t * t + mp.mpf("1e-95")
    assert abs(act(r, powers(0)) - 1) < mp.mpf("1e-95")
    z = mp.mpf(10) ** (-depth)
    y = [z * 2**j for j in range(len(q))]
    assert max(y) < mp.mpf(".001")
    vals = [collinear(x, mp.mpf("2.5"), s) for x in y]
    B = mp.gamma(5) / mp.gamma(mp.mpf("2.5")) ** 2
    assert abs(mp.mpf(3) * B / 8 - 16 / mp.pi) < mp.mpf("1e-95")
    P = act(p, vals) / B
    Q = act(q, vals) / B
    print("stress responses", mp.nstr(P, 17), mp.nstr(Q, 4))
    assert abs(P + mp.log(2)) + abs(Q) < mp.mpf("1e-16")
    # For a fixed family the two errors are small even at less extreme z.
    for h in [mp.mpf(".5"), mp.mpf("2.5"), mp.mpf("10.5")]:
        z = mp.mpf("1e-6")
        val = [collinear(z * 2**j, h, s) for j in range(min(len(q), 18))]
        T = mp.gamma(2 * h) / mp.gamma(h) ** 2
        assert abs(act(p[:18], val) / T + mp.log(2)) < mp.mpf("5e-6")
        assert abs(act(q[:18], val) / T) < mp.mpf("5e-6")


def products():
    for h in (Fraction(1, 4), Fraction(5, 2), Fraction(1, 2), Fraction(17, 2)):
        c = 1
        for n in range(1, 80):
            c *= (h + n - 1) ** 2 / (n * (2 * h + n - 1))
            if h == Fraction(5, 2):
                t = Fraction(1)
                for k in range(1, n + 3):
                    t *= Fraction(2 * k - 1, 2 * k)
                assert c == Fraction(128, 3) * t * t * Fraction((n + 1) * (n + 2), (n + 3) * (n + 4))
    print("rational stress coefficient product passed")


if __name__ == "__main__":
    products()
    test(mp.mpf(".91"), mp.mpf(".3"), 18)
    test(mp.mpf(".51815"), mp.mpf(".012"), 100)
    print("diagnostics passed")

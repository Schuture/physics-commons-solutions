#!/usr/bin/env python3
"""Numerical and small rational tests for the finite-jet twist theorem."""

import mpmath as mp
from fractions import Fraction as F
from math import log, exp

mp.mp.dps = 90


def filter_for(s, r):
    coeffs = [mp.mpf(1)]
    for x in [1, mp.power(2, -s)] + [2**i for i in range(1, r + 1) for _ in range(2)]:
        coeffs = [v - x * u for u, v in zip(coeffs + [0], [0] + coeffs)]
        if x != 1:
            coeffs = [t / abs(x - 1) for t in coeffs]
    return coeffs


def test(s, r):
    P = filter_for(s, r)

    def apply(f):
        return sum(v * f(mp.mpf(2) ** i) for i, v in enumerate(P))

    if r > 10:
        mp.mp.dps = 460
        P = filter_for(s, r)
    for h in [-s, 0] + list(range(1, r + 1)):
        assert abs(apply(lambda y: y**h)) < mp.mpf("1e-45")
    mp.mp.dps = 90
    assert abs(apply(mp.log) - mp.log(2)) < mp.mpf("1.e-50")
    for h in [-s / 2, mp.mpf("-.001"), mp.mpf(".03"), mp.mpf("1.5"), mp.mpf("2.2")]:
        val = apply(lambda y: y**h)
        assert h * val > 0
    for z in [mp.mpf("1.e-12"), mp.mpf("1.e-19")] if r < 10 else [mp.mpf("1.e-30"), mp.mpf("1.e-35")]:
        for h in [mp.mpf(".25"), mp.mpf("2.5"), mp.mpf("29.6")]:
            T = mp.gamma(2 * h) / mp.gamma(h) ** 2
            val = apply(lambda y: (1 - z * y) ** (h - s) * mp.hyp2f1(h, h, 2 * h, 1 - z * y)) / T
            print(
                "s",
                s,
                "roots",
                r,
                "z",
                mp.nstr(z, 3),
                "h",
                h,
                "normalized filtered leading family",
                mp.nstr(val, 14),
            )
            assert abs(val + mp.log(2)) < mp.mpf("1.e-5")


def coeffs():
    for h in (F(1, 4), F(1, 2), F(5, 2), F(9, 2), F(51, 5)):
        a = F(1)
        for n in range(51):
            b = (n + h) ** 2 * a / ((n + 2 * h) * (n + 1))
            assert ((n + 1 + h) * (n + h) - h * (h - 1)) * b == (n + h) ** 2 * a
            if n:
                assert (n + 1) * b / (n * a) == 1 + h * h / (n * (n + 2 * h))
            a = b
    for m in [17, 51, 201, 401]:
        for h in [1, 3.4, m / 2, m - 1]:
            c = [1.0]
            for k in range(2 * m):
                c.append(c[-1] * (k + h) ** 2 / (k + 2 * h) / (k + 1))
            for n in range(m + 1):
                assert c[n] / c[n + m] <= 2 * (m + 1) * exp(-h * h / (32 * m))
    print("rational Casimir and ratio tests and sampled shift comparisons OK")


if __name__ == "__main__":
    coeffs()
    test(mp.mpf(".65"), 5)
    test(mp.mpf(".51815"), 29)

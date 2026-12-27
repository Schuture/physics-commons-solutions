#!/usr/bin/env python3
"""Short independent third-derivative certificates for G(1/2,1/2).
See LIMIT.md §F. Uses only Python integer and rational operations.
"""

from functools import lru_cache
from fractions import Fraction as Q
from math import comb


class R:
    """a + b sqrt(2)"""

    def __init__(self, a, b=0):
        self.a = Q(a)
        self.b = Q(b)

    def __add__(self, x):
        if isinstance(x, R):
            return R(self.a + x.a, self.b + x.b)
        return R(self.a + x, self.b)

    __radd__ = __add__

    def __neg__(self):
        return R(-self.a, -self.b)

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        if isinstance(x, R):
            return R(self.a * x.a + 2 * self.b * x.b, self.a * x.b + self.b * x.a)
        return R(self.a * x, self.b * x)

    __rmul__ = __mul__

    def pos(self):
        a, b = self.a, self.b
        if a >= 0:
            return b > 0 or a * a > 2 * b * b
        return b > 0 and 2 * b * b > a * a


def mul(P, a, b):
    """P(t) times (a+bt)"""
    return [a * x + b * y for x, y in zip(P + [0], [0] + P)]


@lru_cache(None)
def interpolate(n, finite):
    """Use values at integers 0,...,n. If finite, substitute n*t/(1+t)
    and clear the denominator (1+t)^n.
    """
    columns = []
    for i in range(n + 1):
        c = [Q(1)]
        for j in range(n + 1):
            if i != j:
                c = mul(c, Q(-j, i - j), Q(n - j if finite else 1, i - j))
        columns.append(c)
    return list(zip(*columns))


def positive(P, depth):
    """Strict positivity by projective bisection."""
    if all(c.pos() for c in P):
        return True
    if depth == 0 or not (P[0].pos() and P[-1].pos()):
        return False
    n = len(P) - 1
    L = [2 ** (n - i) * sum(comb(n - k, i - k) * P[k] for k in range(i + 1)) for i in range(n + 1)]
    T = [2**i * sum(comb(k, i) * P[k] for k in range(i, n + 1)) for i in range(n + 1)]
    return positive(L, depth - 1) and positive(T, depth - 1)


def dot(U, V):
    return sum(u * v for u, v in zip(U, V))


def prove(P, n, E0, s0, s1, depth=4):
    # Express in the two polynomial bases, with one fixed corner control
    # for each external power, and an independent line test in energy.
    values = [[P(s0 + (s1 - s0) * i / 3, E0 + j) for j in range(n + 1)] for i in range(4)]
    cols = list(zip(*values))
    for L in interpolate(3, True):
        at = [dot(L, z) for z in cols]
        coeffs = [dot(M, at) for M in interpolate(n, False)]
        if not positive(coeffs, 16):
            if depth == 0:
                return False
            mid = (s0 + s1) / 2
            return prove(P, n, E0, s0, mid, depth - 1) and prove(P, n, E0, mid, s1, depth - 1)
    return True


def signs(s1, weights, minimum, bound):
    q = R(0, 1)

    def response(s, E, J):
        x = q * E
        H = x - 2 * s
        B = -s - x * Q(1, 4)
        cubic = H * H * H * Q(1, 6) + B * H - s * Q(2, 3) + x * Q(7, 24)
        angular = (B + J * Q(1, 2)) * H - 2 * s + x * Q(7, 8) - J * Q(1, 2)
        return dot(weights, [H, cubic, angular])

    def identity(s, _):
        return response(s, Q(0), Q(0)) + (bound - 1) * minimum

    def spin2(s, E):
        return response(s, E, 6) - minimum

    def high(s, E):
        return response(s, E, E * E - Q(1, 4)) - minimum

    def scalar(s, D):
        A = response(s, D, 0) - minimum
        B = response(s, D + 2, 0) - minimum
        C = response(s, D + 2, 6) - minimum
        return 3 * (2 * D - 1) * (D + 1) * A + (17 - 12 * q) * (
            D * (D + 1) * B + 4 * D * (2 * D - 1) * C
        )

    if not (Q(1, 2) <= s1 < 1 and weights[2] < 0 and minimum > 0):
        raise ArithmeticError("invalid inputs")
    return [
        prove(P, n, start, Q(1, 2), s1)
        for P, n, start in [
            (identity, 0, Q(0)),
            (spin2, 3, Q(3)),
            (high, 3, Q(9, 2)),
            (scalar, 5, Q(1, 2)),
        ]
    ]


CLAIMS = [
    (Q(1081, 2000), (19, 35, -17), 2, 7),
    (Q(3, 5), (240, 430, -197), 20, 10),
    (Q(13, 20), (190, 330, -143), 10, 18),
    (Q(7, 10), (520, 880, -360), 9, 60),
]


def run():
    for claim in CLAIMS:
        ok = signs(*claim)
        if not all(ok):
            raise ArithmeticError(claim, ok)
        print("center bound", *claim)
    print("PASS third-order mass bound")


if __name__ == "__main__":
    run()

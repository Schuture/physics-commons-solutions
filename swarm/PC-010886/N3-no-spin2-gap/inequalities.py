"""Exact optional offsets in the identity and light matrix.
For v=(lambda_sse,lambda_eee) the offset (a,A,B,C) represents
a + A v_1^2 + B v_2^2 + C v_1 v_2.  It is multiplied by (4*rho_*)^e.
"""

from fractions import Fraction as Q
from math import lcm
import numpy as np
from radial import require, zeros
from weights import transform
from light import exp_enclosure, add

DIGIT = 10**6


def target(kind, b):
    require(type(b) is int and b > 0)
    x = Q(b, DIGIT)
    t = {
        "xl": (x * x, -1, 0, 0),
        "xh": (-x * x, 1, 0, 0),
        "yl": (x * x, 0, -1, 0),
        "yh": (-x * x, 0, 1, 0),
        "rl": (0, x, 0, -1),
        "rh": (0, -x, 0, 1),
    }
    return t[kind]


def row(kind, b):
    v = target(kind, b)
    d = lcm(*(x.denominator for x in v))
    return tuple(int(d * x) for x in v), d


def offsets(kind, b, w):
    require(type(w) is int and w > 0)
    return tuple(w * v for v in row(kind, b)[0])


def factor(N):
    # Common normalization carried in id_poly, conv_even and conv_odd.
    return 2**N * transform(N)[1]


def identity(I, N, a):
    if a == 0:
        return I
    c, s, err = exp_enclosure()
    t = zeros(2, I.shape[1], max(I.shape[2], len(c)))
    add(t, I * s)
    q = factor(N) * a
    for i, v in enumerate(c):
        t[0, 0, i] -= q * (-1) ** i * v
    t[0, 0, 0] -= abs(q) * err
    return t


def subtract(Y, N, ze, zs, abc):
    # Matrix entries stored as top-left twice (two possible errors),
    # lower right, and twice the off-diagonal.
    a, b, c = abc
    k = exp_enclosure()[1] * factor(N) * np.outer(zs, ze)
    for y, z in zip(Y[0], (a, a, b, c)):
        if z:
            y[: len(zs), : len(ze)] -= k * z
    return Y


def sector(lo, hi):
    """Positive multiple of (V-lo*L)*(hi*L-V)."""
    require(type(lo) is int and type(hi) is int and 0 < lo < hi)
    l, h = Q(lo, DIGIT), Q(hi, DIGIT)
    v = (0, -l * h, -1, l + h)
    d = lcm(*(x.denominator for x in v))
    return tuple(int(x * d) for x in v), d


def sector_offsets(lo, hi, w):
    require(type(w) is int and w > 0)
    return tuple(w * x for x in sector(lo, hi)[0])

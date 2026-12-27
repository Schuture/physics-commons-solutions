"""Rational proof of the two comparison functions of DIAGONAL.md.
No optimizer, transcendental evaluations or floating point.
"""

from math import comb
import numpy as np

UNIT = 10**8
K = {
    6: [
        64870142,
        -18144334,
        -7850557,
        15754559,
        -11924975,
        12247716,
        -9744267,
        8454841,
        -6578411,
        4991834,
        -3322178,
        1700192,
        -454562,
    ],
    5: [
        51935687,
        -13343946,
        -8256832,
        12954430,
        -9010194,
        9232515,
        -7032105,
        6141864,
        -4716967,
        3632995,
        -2473554,
        1386860,
        -450753,
    ],
}


def require(condition):
    if not condition:
        raise ArithmeticError("diagonal comparison failed")


def coefficients(*a):
    return np.array(a, dtype=object)


def product(*args):
    p = coefficients(1)
    for x in args:
        p = np.convolve(p, x)
    return p


def powers(x, n):
    v = [coefficients(1)]
    for _ in range(n):
        v.append(product(v[-1], x))
    return v


def nonnegative(p):
    return all(type(i) is int and i >= 0 for i in p)


def real_segment(k):
    # xi=X/(1+X).
    n = len(k) - 1
    p = k.copy()
    p[0] -= sum(k)
    return nonnegative([sum(p[i] * comb(n - i, j - i) for i in range(j + 1)) for j in range(n + 1)])


def tangent(W, Q, d, i, c):
    # (7/d) r^(7-d) v - ((7-d)/d) r^7 for v=W/Q.
    # Choose r near the d-th root at the midpoint, using r=1 near y=0.
    b = 2 * c
    a = 2 * i + 1
    D = 2**22
    m = D
    if i:
        lo, hi = 0, D
        while hi - lo > 1:
            j = (lo + hi) // 2
            if j**d * (b * b + a * a) <= D**d * (b * b - a * a):
                lo = j
            else:
                hi = j
        m = lo
    return 7 * m ** (7 - d) * D**d * W - (7 - d) * m**7 * Q, d * D**7 * Q


def interval(k, d, i, c):
    # y=Y/Z in [i/c,(i+1)/c], X>=0
    Y = coefficients(i, i + 1)
    Z = coefficients(c, c)
    Y2 = product(Y, Y)
    Z2 = product(Z, Z)
    Q, W = Z2 + Y2, Z2 - Y2
    Q2 = product(Q, Q)
    # Real part of K on the cut via cos(j theta) = T_j(cos theta).
    a, b = product(W, W, W, W), product(Y2, Z2, Q2)
    A, E = a - b, a + b
    n = len(k) - 1
    e = powers(E, n)
    t = [coefficients(1), A]
    for j in range(2, n + 1):
        t.append(2 * product(A, t[-1]) - product(e[2], t[-2]))
    left = sum(k[j] * product(t[j], e[n - j]) for j in range(n + 1))
    if nonnegative(-left):
        return True
    # Real value of K at x. Include v*K+16 y^4.
    f = product(Y, Z, W)
    g, h = powers(Q2 - f, n), powers(Q2 + f, n)
    mid = sum(k[j] * product(g[j], h[n - j]) for j in range(n + 1))
    right = product(W, mid, Z2, Z2) + 16 * UNIT * product(Y2, Y2, Q, h[n])
    rightden = product(Q, h[n], Z2, Z2)
    tn, td = tangent(W, Q, d, i, c)
    p = product(e[n], right, tn)
    q = product(left, rightden, td)
    require(p.shape == q.shape)
    return nonnegative(p - q)


def prove(d, k):
    require(sum(k) == (UNIT // 2 if d == 6 else (UNIT * 2) // 5))
    require(sum(j * a for j, a in enumerate(k)) == 0)
    require(5 * sum(j * j * a for j, a in enumerate(k)) >= 6 * sum(k))
    require(real_segment(k))
    stack = [(0, 1)]
    leaves = 0
    maxc = 0
    while stack:
        i, c = stack.pop()
        if interval(k, d, i, c):
            leaves += 1
            maxc = max(maxc, c)
        else:
            require(c < 2**20)
            stack.extend([(2 * i, 2 * c), (2 * i + 1, 2 * c)])
    print("PASS diagonal", d, "intervals", leaves, "largest denominator", maxc)


def main():
    require(set(K) == {5, 6})
    for d, k in K.items():
        prove(d, k)


if __name__ == "__main__":
    main()

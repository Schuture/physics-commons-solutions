#!/usr/bin/env python3
"""Additional small-case tests. Numerical tests are diagnostics only.
Execute in this directory with Python 3, NumPy, mpmath.
"""

import math
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
import mpmath as mp
import inequalities as IQ
import verify as V
import domains as D
import light as L
import radial as R
import weights as W
from accelerate import gmp, Projection
from radial import indices, require
from domains import UNIT

mp.mp.dps = 85
r2 = mp.sqrt(2)
r0 = 3 - 2 * r2


def r(x):
    return mp.mpf(x.numerator) / x.denominator if isinstance(x, Q) else mp.mpf(x)


def hor(a, t):
    y = 0
    for b in a[::-1]:
        y = y * t + b
    return y


def at(A, *xyz):
    if not xyz:
        return A
    if A.ndim == len(xyz):
        return hor([at(a, *xyz[1:]) for a in A], xyz[0])
    return np.array([at(a, *xyz) for a in A], object)


def nonnegative(a, b):
    """Exact sign of a+b*sqrt(2) for rational arguments."""
    if b >= 0:
        return a >= 0 or a * a <= 2 * b * b
    return a >= 0 and a * a >= 2 * b * b


def compression_test(U, F, X, P, box, bits):
    """Independent Python calculation of the complete truncated midpoint table
    and comparison with the exact rational-quadratic evaluations.
    """
    _, _, _, count, d = U.shape
    V = U.transpose(0, 3, 4, 1, 2).reshape(2, count, d, -1)
    L = V.shape[-1]
    # Check the rescaled version including both independent dyadic roundings.
    N = X.shape[-1] - 1
    P.compress(N, 2 * W.ROOT_DEN, 2 * W.ROOT + 1, bits)
    cap, used, scale, err, _, _ = P.rounded
    mat = np.array(gmp.entries(cap), object).reshape(used, d, L)
    units = np.array([16 ** (N - u - 2 * b) for u, b in W.indices(N)] * 2, object)
    V0 = V * units
    M, R = D.midrad(V0)
    T = np.zeros(M.shape, object)
    T[:used] = mat
    for k in range(d):
        s = 1 << max(0, max(abs(M[:, k]).flat).bit_length() - bits)
        require(s == scale[k] and err[k] == max(R[:, k].flat) + s - 1)
        require((T[:, k] == np.sign(M[:, k]) * (abs(M[:, k]) // s)).all())
        require((abs(T[:, k] * scale[k] - M[:, k]) + R[:, k] <= err[k]).all())
    bounds = D.fused_odd_bounds(P, F, box, rounded=True)
    wp = box[1] - box[0] + box[3] - box[2]
    factor = 2 * W.ROOT_DEN * 16**N * (4 * UNIT) ** (N + 2 * (used - 1)) * wp
    for z, (i, j) in enumerate(D.corners):
        s, e = Q(box[int(i > 0)], UNIT), Q(box[2 + int(j > 0)], UNIT)
        for k in range(d):
            a, b = at(X[:, :, k], (e - s) ** 2, (s + e) / 2)
            require(nonnegative(a * factor - bounds[z, 0, k], b * factor))

    qbounds = D.quadratic_odd_bounds(P, F, box).reshape(3, 3, d)

    def bern(x):
        return [(1 - x) ** 2 * Q(1, 4), (1 - x * x) * Q(1, 2), (1 + x) ** 2 * Q(1, 4)]

    for i, j in [*D.corners, (0, 0), (Q(1, 3), Q(2, 7)), (Q(-4, 5), Q(1, 5))]:
        s = Q(box[0] + box[1] + (box[1] - box[0]) * i, 2 * UNIT)
        e = Q(box[2] + box[3] + (box[3] - box[2]) * j, 2 * UNIT)
        for k in range(d):
            a, b = at(X[:, :, k], (e - s) ** 2, (s + e) / 2)
            lo = sum(
                u * v * qbounds[m, n, k] for m, u in enumerate(bern(i)) for n, v in enumerate(bern(j))
            )
            require(nonnegative(a * factor * wp - lo, b * factor * wp))


def even_compression_test(P, F, X, N):
    """Compare affine and quadratic envelopes to exact arithmetic."""

    def bern(x):
        return [(1 - x) ** 2 * Q(1, 4), (1 - x * x) * Q(1, 2), (1 + x) ** 2 * Q(1, 4)]

    for bits in (5, 75, 144):
        P.compress(N, 2 * W.ROOT_DEN, 2 * W.ROOT + 1, bits=bits, sides=1)
        for box in ([51000000, 51400000, 140000000, 141100000], [53000000, 77990000, 0, 0]):
            A = F[:1] if not box[2] else F
            B = P.interval_even(A, box)
            B2 = P.interval_even(A, box, True).reshape(3, 3, *B.shape[1:])
            w = max(2 * (box[1] - box[0]), 2 * (box[3] - box[2]))
            factor = 2 * W.ROOT_DEN * 16**N * (4 * UNIT) ** N * w
            for i, j in [*D.corners, (Q(3, 8), Q(-5, 9)), (0, 0)]:
                s = Q(box[0] + box[1] + (box[1] - box[0]) * i, 2 * UNIT)
                e = Q(box[2] + box[3] + (box[3] - box[2]) * j, 2 * UNIT)
                Z = sum(row * Q((1 + i * u) * (1 + j * v), 4) for (u, v), row in zip(D.corners, B))
                Z2 = sum(
                    B2[m, n] * (u * v) for m, u in enumerate(bern(i)) for n, v in enumerate(bern(j))
                )
                for t, x in enumerate([s] if len(A) == 1 else [s, e, (s + e) / 2]):
                    for k in range(X.shape[2]):
                        a, b = at(X[:, t, k], x)
                        require(nonnegative(a * factor - Z[t, k], b * factor))
                        require(nonnegative(a * factor * w - Z2[t, k], b * factor * w))
                        if t == 2:
                            require(nonnegative(Z[3, k] - a * factor, -b * factor))
                            require(nonnegative(Z2[3, k] - a * factor * w, -b * factor * w))


def table_test():
    """Inspect all entries after building several tables from shared levels."""
    if gmp is None:
        return
    orders = [(3, 8), (5, 10), (7, 12), (9, 14)]
    V.preload([("m", n, h) for n, h in orders], retain=True, jobs=2)
    for digits in (1, 8, 127, 144, 256, 2040, 2048, 2056, 5000):
        v = 2**digits - 1
        X = np.array([[v, -v, v + 1, 0], [-v - 1, v + 2, 1, -1]], object)
        mat = gmp.prepare(X, 0, 0, 1)
        clone = gmp.unpack(*gmp.pack(mat))
        require(gmp.entries(clone) == list(X.flat))
    print("integer transfer round trips through 5001 bits passed")
    count = 0
    for n, h in orders:
        for mixed in [False, True]:
            ordinary = [(l, False) for l in range(0, h - 1, 1 if mixed else 2)]
            for l, iso in ordinary + [(0, True)]:
                P, den = V.tab(n, h, l, mixed, iso)
                U, ref = D.prep(n, h, l, mixed, iso)
                require((den == ref).all())
                T = U.transpose(0, 3, 4, 1, 2)
                L = T.shape[-1] * T.shape[-2]
                eye = np.eye(L, dtype=int).astype(object)
                Y = np.array(gmp.product(P.mat, eye), object).reshape(T.shape)
                require((T == Y).all())
                count += T.size
    print("mixed-order table entries equal to Python reference", count)


def scaled(A, *xyz):
    u, v = at(A, *xyz)
    if np.ndim(u) > 0:
        return np.array([r(a) + r2 * r(b) for a, b in zip(u, v)], object)
    return r(u) + r2 * r(v)


def perto(x, y, eps=mp.mpf("1e-61")):
    require(abs(x - y) <= eps * (1 + abs(x) + abs(y)), f"disagreement {x}, {y}")


def coeffs(l, D, x, K, mix):
    T, z = R.lifted(l, K, mix)
    den = hor(z, D)
    require(den > 0)
    return [{j: Q(at(v, x, D), den) for j, v in row.items()} for row in T]


def recurrence():
    """Use the unmultiplied operator, with Chebyshev coefficients."""
    data = [
        (0, Q(1, 2) + Q(1, 10**5), Q(1, 4), True),
        (0, Q(13, 25), Q(81, 100), True),
        (0, Q(13, 25), 0, False),
        (0, Q(7, 5), 0, False),
        (2, Q(3), 0, False),
        (1, Q(2) + Q(1, 10**4), Q(81, 100), True),
        (3, Q(43, 10), Q(2), True),
        (4, Q(27, 4), Q(1, 9), True),
        (6, Q(21, 2), 0, False),
    ]
    tests = 0
    for l, D0, x, mix in data:
        K = 10
        b = coeffs(l, D0, x, K, mix)
        require(b[0] == {l: 1})
        # Explicit level-one mixed and HR (3.14) level-two equal.
        if mix:
            require(b[1][l + 1] == 2 * x * (l + 1) / ((2 * l + 1) * (D0 + l)))
            if l:
                require(b[1][l - 1] == 2 * x * l / ((2 * l + 1) * (D0 - l - 1)))
        else:
            h = Q(1, 2)
            if l >= 2:
                require(
                    b[2][l - 2] == l * (l - 1) * (D0 - l - 1) / (2 * (l - h) * (l + h) * (D0 - l))
                )
            require(
                b[2][l] == h * (-D0 / 4 + (D0 - 1) * l * (l + 1)) / ((D0 - h) * (l + 3 * h) * (l - h))
            )
            require(
                b[2][l + 2]
                == (D0 + l) * (l + 1) * (l + 2) / (2 * (l + h) * (l + 3 * h) * (D0 + l + 1))
            )
        for n, row in enumerate(b):
            for j, u in row.items():
                require(u >= 0 and j <= D0 + n - Q(1, 2) and j * (j + 1) <= (D0 + n) ** 2)
                if n:
                    require(n * (2 * D0 + n - 3) + j * (j + 1) - l * (l + 1) > 0)
        for i in range(l + K + 1):
            t = 2 * Q(i, l + K) - 1
            P = [Q(1), t]
            T = [Q(1), t]
            U = [Q(1), 2 * t]
            for j in range(1, l + K + 1):
                P.append(((2 * j + 1) * t * P[-1] - j * P[-2]) / (j + 1))
                T.append(2 * t * T[-1] - T[-2])
                U.append(2 * t * U[-1] - U[-2])
                require(abs(T[-1]) <= 1 and (1 - t * t) * U[-1] ** 2 <= 1)
            f = [sum(v * P[j] for j, v in row.items()) for row in b]
            g = [sum(v * j * (P[j - 1] - t * P[j]) for j, v in row.items()) for row in b]
            for n, row in enumerate(b):
                err = sum(
                    (n * (2 * D0 + n - 3) + j * (j + 1) - l * (l + 1)) * u * P[j]
                    for j, u in row.items()
                )
                for k in range(n):
                    m = n - k
                    if not m % 2:
                        err += 4 * (-(D0 + k) * (T[m] + Q(1, 2)) * f[k] + U[m - 1] * g[k])
                    # z/(1-z) = 4 sum m*rho^m
                    err -= 4 * x * m * T[m] * f[k]
                require(err == 0, "uncleared residual")
                tests += 1
    print("Chebyshev vs cleared recurrence, exact zeros", tests, "through level", K)


def transverse():
    """Compare every Taylor coefficient with direct 2D Cauchy quadrature."""
    N = 7
    F, den = W.transform(N)
    ix = indices(N)
    radius = mp.mpf("0.002")
    n = 24
    phases = [mp.exp(2j * mp.pi * k / n) for k in range(n)]

    def rho(z):
        return z / (1 + mp.sqrt(1 - z)) ** 2

    errs = []
    for E, j, a in [
        (mp.mpf("0"), 0, mp.mpf("1.4")),
        (mp.mpf(".512"), 0, mp.mpf(".97")),
        (mp.mpf("4.305"), 3, mp.mpf(".97")),
        (mp.mpf("9.213"), 6, mp.mpf(".502")),
    ]:
        J = j * (j + 1)
        table = []
        for p in phases:
            for q in phases:
                z = (1 + radius * (p + q)) / 2
                w = (1 + radius * (p - q)) / 2
                u, v = rho(z), rho(w)
                t = mp.sqrt(u * v)
                value = (
                    (4 * (1 - z) * (1 - w)) ** a * (t / r0) ** E * mp.legendre(j, (u + v) / (2 * t))
                )
                table.append((p, q, value))
        for k, (m, l) in enumerate(ix):
            x = (
                sum(
                    (r2 if i % 2 else 1) * E**i * J**b * hor(F[k, h], a)
                    for h, (i, b) in enumerate(ix)
                )
                / den
            )
            y = sum(z / (p**m * q ** (2 * l)) for p, q, z in table) / (n**2 * radius ** (m + 2 * l))
            errs.append(abs(x - y))
    require(max(errs) < mp.mpf("1e-35"))
    print("direct Taylor test, errors", len(errs), "max absolute", mp.nstr(max(errs), 5))


def scalar_test():
    """Stress the interval constants and scalar pole extraction."""
    a, L0, err = L.exp_enclosure()
    require(W.ROOT**2 < 2 * W.ROOT_DEN**2 < (W.ROOT + 1) ** 2)
    errors = [
        abs(hor(a, r(Q(i, 100))) - L0 * (4 * r0) ** (-r(Q(i, 100)))) / L0 for i in range(-200, 201)
    ]
    require(max(errors) < r(err) / L0)
    print(
        "exponential max observed error", mp.nstr(max(errors), 6), "budget", mp.nstr(r(err) / L0, 6)
    )
    for K in [2, 5, 8]:
        U, z = R.moments(0, K, 4, True)
        A, q, V0 = R.split_null(U, z)
        for x in [Q(0), Q(1, 4), Q(83, 100), Q(237, 100)]:
            for d in [Q(1, 2) + Q(1, 10**8), Q(518, 1000), Q(53, 100)]:
                a = at(A, x, d)
                b = at(V0, x, d)
                require(
                    (
                        at(U, x, d) * hor(q, d)
                        == hor(z, d) * (a + b * (1 - 4 * x) ** 2 / (2 * d - 1))
                    ).all()
                )
    print("exact scalar pole reconstruction passed")


def pack_weights(n):
    return [((k * 379 + 4359) ** 5 % 9949 - 4974) * 10**17 + k**5 for k in range(n)]


def eval_action(F, N, E, j, leg):
    return sum(
        (r2 if i % 2 else 1) * r(E**i * (j * (j + 1)) ** b) * r(hor(F[t], leg))
        for t, (i, b) in enumerate(indices(N))
    )


def projection():
    N, H = 5, 9
    F = W.action(N, pack_weights(3 * sum(m % 2 for m, k in indices(N)) + len(indices(N))))
    A, B, Q0, R0, C = F
    s, e = Q(519, 1000), Q(1411, 1000)
    p = (s + e) / 2
    x = (e - s) ** 2

    def count(T, mixed, single=False):
        arg = F[:1] if single else F
        ans = D.project(T, arg, mixed)
        if gmp is not None:
            b = Projection(T[0])(arg, mixed)
            require((ans == b).all() and ans.shape == b.shape)
        return ans

    expected = []
    for l, mixed, iso in [
        (0, False, True),
        (0, True, True),
        (0, False, False),
        (2, False, False),
        (4, False, False),
        (0, True, False),
        (1, True, False),
        (2, True, False),
        (7, True, False),
    ]:
        P = D.prep(N, H, l, mixed, iso)
        X = count(P, mixed)
        if not mixed:
            require((count(P, False, True) == X[:, 0]).all())
        a = 0 if iso else l + 1 if l else 3
        D0 = (s if mixed else e) if iso else a + Q(393, 1000)
        z = D0 - a
        vals = coeffs(l, D0, x if mixed else 0, H - a - 1, mixed)
        if mixed:
            val = sum(
                r0**n
                * r(w)
                * (eval_action(C, N, D0 + n, j, p) + (-1) ** j * eval_action(Q0, N, D0 + n, j, p))
                for n, row in enumerate(vals)
                for j, w in row.items()
            )
            perto(val, scaled(X, x, z, p) / r(hor(P[1], D0)))
            if iso:
                O = L.conv_odd(X)
                zs = P[1]
                perto(scaled(O, s, e), val * 2**N * r(hor(zs, s)))
                odd = val
        else:
            for i, (Z, leg) in enumerate([(A, s), (B, e), (R0, p)]):
                val = sum(
                    r0**n * r(w) * eval_action(Z, N, D0 + n, j, leg)
                    for n, row in enumerate(vals)
                    for j, w in row.items()
                )
                perto(val, scaled(X[:, i], z, leg) / r(hor(P[1], D0)))
                if iso:
                    expected.append(val)
            if iso:
                E = L.conv_even(X)
                ze = P[1]
                for t, u in zip(expected, scaled(E, s, e)):
                    perto(u, t * 2**N * r(hor(ze, e)))
        if gmp is not None:
            tab = V.tab(N, H, l, mixed, iso)
            require((X == D.project(tab, F, mixed)).all())
            if not mixed and not iso:
                even_compression_test(tab[0], F, X, N)
            if mixed:
                for box in [
                    (51700000, 52000000, 140500000, 141900000),
                    (50000000, 50000001, 102300000, 102310000),
                    (53000000, 56500000, 145000000, 154000000),
                    (55230000, 59100000, 161300000, 184500000),
                    (50000000, 59000000, 247000000, 250000000),
                ]:
                    V1 = D.odd_bounds(X, box)
                    V2 = D.fused_odd_bounds(tab[0], F, box)
                    require((V1 == V2).all())
                    if iso:
                        for bits in [4, 31, 224]:
                            tab[0].compress(N, 2 * W.ROOT_DEN, 2 * W.ROOT + 1, bits)
                            lower = tab[0].lower_isolated(F, box)
                            require(not lower[1].any())
                            for i, j in [*D.corners, (0, 0), (Q(2, 5), Q(-1, 6))]:
                                t = Q(box[0] + box[1] + (box[1] - box[0]) * i, 2 * UNIT)
                                h = Q(box[2] + box[3] + (box[3] - box[2]) * j, 2 * UNIT)
                                pairs = ((h - t) ** 2, t, (h + t) / 2)
                                c, d = at(X, *pairs)
                                u, v = at(lower, *pairs)
                                require(nonnegative(c - u, d - v))
                    else:
                        for bits in [4, 31, 208]:
                            compression_test(P[0], F, X, tab[0], box, bits)
    total = scaled(L.matrix(E, ze, O, zs), s, e)
    val = total / r((2**N) * L.exp_enclosure()[1] * hor(zs, s) * hor(ze, e))
    t = expected[0] + odd * (4 * r0) ** r(s - e)
    require(min(val[:2]) <= t <= max(val[:2]))
    for w, q in zip(val[2:], expected[1:]):
        perto(w, q)
    ident = sum(eval_action(t, N, 0, 0, a) for t, a in [(A, s), (B, e), (R0, p)])
    perto(ident, scaled(L.id_poly(F), s, e) / 2**N)
    den = W.transform(N)[1]
    _, L0, err = L.exp_enclosure()
    for kind, h in [("xl", 1043250), ("xh", 1056600), ("rl", 1423000), ("rh", 1490500)]:
        a, x0, y0, z0 = IQ.offsets(kind, h, 10**20)
        U = IQ.identity(L.id_poly(F), N, a)
        measured = scaled(U, s, e) / (2**N * den * (L0 if a else 1))
        actual = ident / den - a * (4 * r0) ** r(e)
        if a:
            require(0 <= actual - measured <= r(2 * abs(a) * err) / L0)
        else:
            perto(measured, actual)
        Y1 = IQ.subtract(L.matrix(E, ze, O, zs), N, ze, zs, (x0, y0, z0))
        u1 = scaled(Y1, s, e) / r(2**N * L0 * hor(zs, s) * hor(ze, e))
        for v1, v0, c in zip(u1, val, (x0, x0, y0, z0)):
            perto(v1, v0 - den * c)
    print("OPE offsets and exponential error direction passed")
    if gmp is not None:
        print("interval envelopes checked on ordinary even and odd legs")
    X = L.joint_matrix(L.matrix(E, ze, O, zs), L.id_poly(F), ze, zs)
    meas = scaled(X, s, e) / r(2**N * L0 * hor(zs, s) * hor(ze, e))
    for v1, v0 in zip(meas[:4], val):
        perto(v1, v0)
    value = ident / (4 * r0) ** r(e)
    require(min(meas[-2:]) <= value <= max(meas[-2:]))
    for t in [Q(101, 100), Q(53, 50)]:
        top = t * t
        a0 = min(meas[:2]) * r(top) + min(meas[-2:])
        a1 = max(meas[:2]) * r(top) + max(meas[-2:])
        require(a0 <= r(top) * (expected[0] + odd * (4 * r0) ** r(s - e)) + value <= a1)
    H0 = R.zeros(2, 6, 5, 5)
    H0[0, :, 0, 0] = [4, 4, 1, 0, -3, -3]
    box = [51813000, 51818000, 141239000, 141297000]
    require(L.joint_test(H0, box, 4, 10**6, 2 * 10**6))
    require(not L.joint_test(H0, box, 4, 500000, 900000))
    H0[0, 4, 0, 0] = -4
    require(not L.joint_test(H0, box, 4, 10**6, 2 * 10**6))
    print("combined identity and isolated matrix scaling and strictness passed")

    Y = D.tail(N, H, F)
    E0 = Q(131, 7)
    for j in [0, 2, 9, 16]:
        u = H / E0
        v = j * (j + 1) / E0**2
        for i, (t, a) in enumerate([(A, s), (B, e), (R0, p), (C + Q0, p), (C - Q0, p)]):
            perto(scaled(Y[:, i], u, v, a), eval_action(t, N, E0, j, a) * r(u**N))
    print("identity, isolated matrix, alternating, ordinary, high-state projections passed")
    print(
        "GMP acceleration including isolated lower polynomial checked against Python arithmetic:",
        gmp is not None,
    )


def bernstein_tests():
    # Compare both matrix-product paths on bivariate coefficient arrays.
    for k in [5, 12]:
        S = L.model(43, 52000000, 52100000, k)[0]
        E = L.model(38, 140000000, 141100000, k)[0]
        M = np.array(
            [(-1) ** i * ((1 << ((531 * i) % 829)) + i) for i in range(4 * 44 * 39)], object
        ).reshape(4, 44, 39)
        require((L.sandwich(S, M, E) == (S @ M) @ E.T).all())
    """Rational samples, including the four edges of every chart."""
    box = (51810000, 51980000, 137123450, 142100010)
    # deterministic, signed coefficients
    T = np.array(pack_weights(2 * 6 * 8 * 7), object).reshape(2, 6, 8, 7)
    Y = T[:, :3]
    ev = D.even_bounds(Y, box)
    od = D.odd_bounds(T, box)
    a, b, c, d = box
    pts = [-1, Q(-2, 3), 0, Q(1, 7), 1]
    expfactor = (4 * UNIT) ** 6 * 2 * W.ROOT_DEN
    oddfactor = expfactor * (4 * UNIT) ** 10
    for i in pts:
        s = ((1 - i) * a + (1 + i) * b) * Q(1, 2 * UNIT)
        for j in pts:
            e = ((1 - j) * c + (1 + j) * d) * Q(1, 2 * UNIT)
            lc = [Q(1, 4) * (1 + i * k) * (1 + j * l) for k, l in D.corners]
            v = sum(w * z for w, z in zip(lc, ev))
            u = sum(w * z for w, z in zip(lc, od))[0]
            p = (e + s) / 2
            for l, leg in enumerate([s, e, p]):
                vals = at(Y[:, l], leg) * expfactor
                for k, (g, h) in enumerate(vals.T):
                    require(nonnegative(g - v[l, k], h))
                    if l == 2:
                        require(nonnegative(v[3, k] - g, -h))
            xv = (e - s) ** 2
            for k in range(len(u)):
                g, h = at(T[:, :, k], xv, p) * oddfactor
                require(nonnegative(g - u[k], h))
    for k in [1, 2, 4, 6, 9]:
        P = T[:, 3]
        y, z = L.external(P, box, k)
        scale = 2 * W.ROOT_DEN
        for t, u, p in [(a, b, P.shape[-2] - 1), (c, d, P.shape[-1] - 1)]:
            scale *= (2 * UNIT // math.gcd(t + u, u - t, 2 * UNIT)) ** p

        def bern(n, s):
            return np.array(
                [((1 + s) * Q(1, 2)) ** j * ((1 - s) * Q(1, 2)) ** (n - 1 - j) for j in range(n)],
                object,
            )

        for i in pts:
            s = ((1 - i) * a + (1 + i) * b) * Q(1, 2 * UNIT)
            for j in pts:
                e = ((1 - j) * c + (1 + j) * d) * Q(1, 2 * UNIT)
                u = bern(y.shape[0], i)
                v = bern(y.shape[1], j)
                g, h = at(P, s, e) * scale
                g -= u @ y @ v
                error = u @ z @ v
                require(nonnegative(error - g, -h) and nonnegative(error + g, h))
    for n in range(1, 13):
        z = np.array(pack_weights(n + 1), object)
        h, k = D.halves(z)
        for t in [0, Q(1, 13), Q(2), Q(17, 2)]:
            require(
                hor(h, t) == hor(z, Q(t, 2 + t)) * (2 + t) ** n and hor(k, t) == hor(z, 1 + 2 * t)
            )
            f = W.chart(z, -3, 7, 11)
            require(hor(f, t) == hor(z, Q(-3 + 7 * t, 11 * (1 + t))) * (11 * (1 + t)) ** n)
    for sign in [1, -1]:
        v = np.array([9 + sign, -48, 64], object)  # (8x-3)^2 +/-1
        small = np.stack([v, 2 * v, v, v])
        require(D.check_line(small[None]) == (sign == 1))
        w = np.array([10, -48, 64], object)
        Z = np.outer(v, w)
        require(D.check_tail(Z[None, None]) == (sign == 1))
        require(L.split_test(np.stack([Z, 2 * Z, Z, Z])) == (sign == 1))
    bad = np.array([1, 1, -3, 1], object)[:, None]
    require(not D.check_line(bad[None]))
    require(not L.split_test(bad[:, :, None]))
    # Differential test of the univariate shortcut including difficult near-zeros.
    if gmp is not None:
        rng = np.random.default_rng(508)
        lines = 0
        for m in (1, 4):
            for n in range(2, 11):
                for rep in range(7):
                    T = rng.integers(-100, 101, size=(4, m, n), dtype=int).astype(object)
                    if m == 1:
                        Q0 = np.array([[np.convolve(a[0], a[0])] for a in T], object)
                    else:
                        B = []
                        for u, v, t, w in T:
                            a = np.convolve(u, u) + np.convolve(v, v)
                            b = np.convolve(t, t) + np.convolve(w, w)
                            c = 2 * (np.convolve(u, t) + np.convolve(v, w))
                            B.append([a, b, c, c.copy()])
                        Q0 = np.array(B, object)
                    if rep & 1:
                        Q0[:, : min(m, 2)] += 75
                    if rep == 6:
                        Q0[1, 0, 1] -= 10**6
                    Z = Q0 * (1 << (rep * 93))
                    require(D.check_line(Z, 7) == D.check_line(Z, 7, [0]))
                    lines += 1
                    if rep >= 2:
                        U = Z * (1 << 400) + T[0, 0, 0] * Q0
                        if m == 4:
                            U[:, 3] *= -3 if rep % 2 else 3
                        Y = D.shorten_line(U)
                        q = 1 << max(0, min(int(v).bit_length() for v in U.flat if v) - 144)
                        require(Y is not None and (Y[:, : min(2, m)] * q <= U[:, : min(2, m)]).all())
                        if m == 4:
                            require((q * Y[:, 2] <= np.minimum(U[:, 2], U[:, 3])).all())
                            require((q * Y[:, 3] >= np.maximum(U[:, 2], U[:, 3])).all())
                        require(D.check_line(U, 7) == D.check_line(U, 7, [0]))
                        lines += 1
        print("univariate GMP/Python comparisons passed", lines)
    print("affine and bivariate interval checks, Bernstein charts and rejection tests passed")


def analytic():
    """Check inequalities used in the single-correlator proof, and endpoint geometry."""
    a0 = 2
    for n in range(2, 92, 2):
        for z in [3, 3 + 1j, 10 + 2j, 5 + 200j, 3 + 2e6j, 1.0e8 + 1.0e8j]:
            for j in range(0, n + 4, 2):
                c = n * (2 * z + n - 3) + j * (j + 1) - 6
                require(c.real >= n * (n + 2 * z.real - 6) >= 0.4 * n * (n + z.real) - 1.0e-12)
                require(abs(c) >= 0.2 * n * (n + abs(z)))
                a0 = min(a0, abs(c) / (n * (n + abs(z))))
            k = n - 2
            require(6 * (abs(z) + k) + 4 * math.sqrt((k + 2) * (k + 3)) <= 10 * (abs(z) + n))

    def rf(s, m):
        return math.prod(s + j for j in range(m))

    for s in [Q(501, 1000), Q(518, 1000), Q(3, 4), Q(999, 1000)]:
        a = {}
        b = {0: Q(1)}
        for m in range(18):
            for k in range(1 + m // 2):
                j = m - 2 * k
                w = (
                    (2 * j + 1)
                    * rf(s, m - k)
                    * rf(s - Q(1, 2), k)
                    / (math.factorial(k) * rf(Q(3, 2), m - k))
                )
                require(w == b[j] and w > 0)
            c = {j: -(m + 2 * s - 1) * u / (m + 1) for j, u in a.items()}
            for j, t in R.eta(b).items():
                c[j] = c.get(j, 0) + 2 * (m + s) * t / (m + 1)
            a, b = b, c
        # Partial products in the disk argument at D0=4.5
        z = Q(9, 2)
        prod = 1.0
        for k in range(1000):
            x = 2 * s + 2 + 2 * k
            v = abs((x - z) / (x + z - 6))
            require(0 < v < 1)
            prod *= float(v)
        require(prod < 0.001)
    # mean 1/|x-z| over a sphere about y off the fixed point z
    for r0 in [0.001, 0.1, 0.3]:
        a = mp.mpf("1.1")
        avg = mp.quad(lambda t: 1 / mp.sqrt(a * a + r(r0) ** 2 - 2 * a * r(r0) * t), [-1, 1]) / 2
        perto(avg, 1 / a)
    print("GFF Gram coefficients, disk products, endpoint spherical mean and complex bounds passed")
    print("min observed |Casimir difference|/[n(n+|D|)]", format(a0, ".8g"))


def gap_test():
    """Independently test the spin-2 affine shift and the exact penalty formula."""
    import extension as X

    # A known polynomial A(z)=-C I z(beta-z) Z(3+z).
    # All interior chart coefficients have ratio exactly C in this example.
    for num, den in [(1, 2), (47, 25), (5, 2)]:
        beta = Q(num, den)
        Z = np.array([1, 2, 3], object)
        P = W.shift(Z, 3)
        for c in (1, 4, 391):
            U = np.zeros((2, 8, 4), object)
            for j, a in enumerate(P):
                U[0, j + 1, 0] -= c * num * a
                U[0, j + 2, 0] += c * den * a
            I = np.zeros((2, 1, 4), object)
            I[0, 0, 0] = den
            require(X.split_penalty(U, I, Z, UNIT, 2 * UNIT, beta) == c)
            T = W.affine(U[0, :, 0], num, den, den)
            for z in (Q(0), Q(1, 9), Q(17, 5)):
                require(hor(T, z) == den**7 * hor(U[0, :, 0], z + beta))
                require(hor(T, z) >= 0)
    print("translated spin intervals and exactly saturated weight penalties passed")
    # Apply to an actual record as a cross-check on normalization.
    rows = V.load_data(Path(__file__).resolve().parent / "extension.jsonl")
    row = min(rows, key=lambda r: r[1])
    _, N, H, B, y, g = row
    cost = X.penalty(row)
    b = Q(g, UNIT) - 3
    # Python reference, no GMP. Axis order sqrt part, parity, monomial, x, D.
    U, Z = D.prep(N, H, 2, False)
    F = W.action(N, y, True)
    L = D.project((U, Z), F, False)
    for s in (Q(B[0], UNIT), Q(B[0] + B[1], 2 * UNIT), Q(B[1], UNIT)):
        I = hor(F[0][0], s)
        require(I > 0)
        for z in [j * b / 11 for j in range(12)] + [b + 1, b + 10]:
            x0, x1 = at(L, z, s)
            if z <= b:
                x0 += cost * I * z * (b - z) * hor(Z, 3 + z)
            require(nonnegative(x0, x1))
    print("spin-two lower bound checked at 42 rational inputs, order", N)


def near_test():
    """Test both signs on exact equality cases, then use unaccelerated moments."""
    import stress

    N = 3
    Z = np.array([1, 2], object)
    C = W.shift(Z, 3)
    box = [51810000, 52190000, 0, 0]
    step = UNIT // 4
    for sign in (-1, 1):
        U = np.zeros((2, 7, 4), object)
        P = np.convolve(C, np.array([-1, 4], object)) if sign < 0 else C
        U[0, : len(P), 0] = P * W.transform(N)[1] * 7
        require(stress.near_sign(U, Z, box, N, step, sign, 7))
        U[0, 0, 0] -= 1
        require(not stress.near_sign(U, Z, box, N, step, sign, 7))
    require(
        (6336, -4480) == tuple([int(a) for a in [12**3 + 6 * 12 * 8**2, -3 * 12**2 * 8 - 2 * 8**3]])
    )
    rows = V.load_data(Path(__file__).with_name("stress.jsonl"))
    total = 0
    for mode, sign in [("tl", -1), ("th", 1), ("cl", 1), ("ch", -1)]:
        if not any(r[0] == mode for r in rows):
            continue
        rec = min([r for r in rows if r[0] == mode], key=lambda r: r[1])
        _, n, h, B, y, d, b, m = rec
        U, Z = D.prep(n, h, 2, False)
        F = W.action(n, y, True)
        X = D.project((U, Z), F, False)
        denom = W.transform(n)[1]
        w = Q(d, UNIT)
        for s in (Q(B[0], UNIT), Q(B[0] + B[1], 2 * UNIT), Q(B[1], UNIT)):
            A = hor(F[0][0], s)
            q = m * (b if mode.startswith("c") else UNIT)
            target = s * s * UNIT / b if mode.startswith("c") else Q(b, UNIT)
            offset = sign * q * target * denom
            require(not nonnegative(-A - 6336 * offset, 4480 * offset))
            for z in [w * j / 10 for j in range(11)] + [w + Q(1, 3), w + 1, w + 10]:
                a0, a1 = at(X, z, s)
                if z <= w:
                    require(nonnegative(a0 - sign * q * denom * hor(Z, 3 + z), a1))
                if z >= w:
                    require(nonnegative(a0, a1))
                total += 1
    # Check monotonicity in both the comparison value and width.
    for k in ("tl", "th", "cl", "ch"):
        B = [1, 7, 1, 8]
        z = 1 if k.endswith("h") else -1
        p = 1 if k in ("tl", "ch") else -1
        test = [[k, 3, 6, B, [], 2, 10, 1]]
        for i, j in [(0, 0), (1, 0), (0, 1), (1, 1), (-1, 1), (1, -1)]:
            good = True
            try:
                stress.coverage(test, [[k, 2 + p * i, 10 + z * j]], B)
            except ArithmeticError:
                good = False
            require(good == (min(i, j) >= 0))
    print("both spin-two directions, saturation, perturbation and", total, "rational inputs passed")


def reject():
    rows = V.load_data(Path(__file__).with_name("certificates.jsonl"))
    t = min((r for r in rows if r[0] == "s"), key=lambda r: r[1])
    require(V.check_tile(t) == "OK")
    for v in ([0] * len(t[4]), [-x for x in t[4]]):
        require(V.check_tile(t[:4] + [v]) == "identity")
    require(not V.covered((1, 7, 1, 8), [(1, 3, 1, 8), (3, 5, 1, 3), (3, 5, 4, 8), (5, 7, 1, 8)]))
    require(V.covered((1, 7, 1, 8), [(1, 3, 1, 8), (3, 5, 1, 4), (3, 5, 4, 8), (5, 7, 1, 8)]))
    require(not V.covered((1, 7, 8, 8), [(1, 2, 1, 8), (3, 7, 1, 8)]))
    l, h = 1447000, 1468000
    offset = IQ.sector_offsets(l, h, 78)
    d = IQ.sector(l, h)[1] * 78
    for val in (l - 1, l, l + 1, (l + h) // 2, h - 1, h, h + 1):
        t = Q(val, 10**6)
        L0 = Q(21, 20)
        V0 = L0 * t
        a, x, y, z = offset
        ans = a + x * L0**2 + y * V0**2 + z * L0 * V0
        require(ans == d * (V0 - Q(l, 10**6) * L0) * (Q(h, 10**6) * L0 - V0))
        require((ans >= 0) == (l <= val <= h))
    B = [1, 7, 3, 5]
    c = ["c", 1, 6, B, [], l, h, 1]
    support = [["rl", 1, 6, B, [], l, 1], ["rh", 1, 6, B, [], h, 1]]
    V.check_support([c], support)
    from contextlib import redirect_stdout
    from io import StringIO

    for wrong in (support[:1], support[1:], [support[0], support[1][:5] + [h + 1, 1]]):
        with redirect_stdout(StringIO()):
            try:
                V.check_support([c], wrong)
            except ArithmeticError:
                continue
            raise ArithmeticError("incorrect ratio support accepted")
    print("sector signs and rejection of incomplete or weak support passed")
    print("bad weights and incomplete coverage rejected")


def internal_gap_test():
    import intervals

    U = 10**8
    # A=(2+3s) * 100 * (z-0.2) * (z-1.7), I=1.
    # At the right end of the external interval the exact best C is 350.
    Z = np.array([7, 12, 4], object)
    x = np.convolve(Z, np.array([34, -190, 100], object))
    X = np.zeros((2, len(x), 4), object)
    I = np.zeros((2, 1, 4), object)
    X[0, :, 0] = 2 * x
    X[0, :, 1] = 3 * x
    I[0, 0, 0] = 1
    a, b = U // 5, 17 * U // 10
    c = intervals.lower(X, I, Z, a, b, 0, U // 2)
    require(c == 350)
    # A tiny violation at the included endpoint should fail.
    for side in (0, 1):
        Y = X.copy()
        Y[0, 0, side] -= 1
        try:
            intervals.lower(Y, I, Z, a, b, 0, U // 2, depth=2)
        except ArithmeticError:
            continue
        raise ArithmeticError("negative endpoint not rejected")
    print("open interior interval, exact penalty and perturbed endpoints passed")


def spectral_test():
    """Exercise exact, endpoint, and monotonicity conditions of both moment tables."""
    import spectral

    N = 5
    den = np.array([1, 3, 2], object)
    count = 0
    for spin in (0, 2, 6):
        base = max(3, spin + 1)
        a = base * UNIT + UNIT // 4
        b = base * UNIT + 3 * UNIT
        h = base * UNIT + UNIT // 2
        m = 10**51
        for kind in spectral.KINDS:
            q = spectral.polynomial(kind, a, b, h, m, base)
            for z in [Q(0), Q(1, 4), Q(1, 2), Q(2, 3), Q(2), Q(3), Q(6)]:
                x = UNIT * (base + z)
                val = UNIT if kind[0] == "w" else x - h
                if kind[0] == "p":
                    val *= (x - a) * (b - x)
                val *= m * (1 if kind.endswith("h") else -1)
                require(hor(q, z) == val)
                count += 1
            testbox = [2, 7, 4, 11]
            one = [[kind, 5, 8, testbox, [], spin, a, b, h, m]]
            for i, j, k in [
                (0, 0, 0),
                (0, 0, 1),
                (0, 0, -1),
                (1, 0, 0),
                (0, 1, 0),
                (0, -1, 0),
                (-1, 0, 0),
            ]:
                good = k >= 0 if kind[1] == "h" else k <= 0
                good = good and (
                    (i >= 0 and j <= 0)
                    if kind == "wh"
                    else (i <= 0 and j >= 0)
                    if kind == "wl"
                    else i == j == 0
                )
                try:
                    from contextlib import redirect_stdout
                    from io import StringIO

                    with redirect_stdout(StringIO()):
                        spectral.coverage(one, [[kind, spin, a + i, b + j, h + k]], testbox)
                    passed = True
                except ArithmeticError:
                    passed = False
                require(passed == good)
    # Exact saturation on a compact window. Change one constant term.
    a, b = UNIT * 3 + UNIT // 4, UNIT * 4
    box = [51810000, 52190000, 0, 0]
    for kind in ("wh", "pl"):
        if kind == "pl":
            # (b-D)^2 (D-a) is nonnegative on both exteriors if a=3.
            a = 3 * UNIT
        q = spectral.polynomial(kind, a, b, b, 13, 3)
        X = np.zeros((2, 10, 4), object)
        prod = np.convolve(W.shift(den, 3), q) * W.transform(N)[1]
        X[0, : len(prod), 0] = prod
        require(spectral.window_sign(X, den, box, N, 3, a, b, q))
        X[0, 0, 0] -= 1
        require(not spectral.window_sign(X, den, box, N, 3, a, b, q))
    print(
        "spectral moment signs,",
        count,
        "exact evaluations, perturbations and target directions passed",
    )


def solo_test():
    """Exact sign probes from uncompressed scalar moments plus cover rejection."""
    import solo

    records = V.load_data(Path(__file__).with_name("solo.jsonl"))
    r = min((row for row in records if row[0] == "f"), key=lambda row: row[1])
    _, n, h, B, y, bound = r
    low, high = solo.pieces(r)
    require(low[4] == high[4] == y)
    F = W.action(n, y, True)
    U, Z = D.prep(n, h, 0, False, True)
    X = D.project((U, Z), F, False)
    count = 0
    a, b = [Q(v, UNIT) for v in B[2:]]
    for s in [Q(B[0], UNIT), Q(B[0] + B[1], 2 * UNIT), Q(B[1], UNIT)]:
        I = hor(F[0][0], s)
        require(I > 0)
        for d in [Q(51, 100), Q(3, 4), *(a + (b - a) * k / 10 for k in range(11)), Q(2), Q(3)]:
            u, v = at(X, d, s)
            require(hor(Z, d) > 0)
            if a < d < b:
                u += I * Q(UNIT, bound) * hor(Z, d)
            require(nonnegative(u, v))
            count += 1
    from contextlib import redirect_stdout
    from io import StringIO

    solo.coverage([r], [["f", *B, bound]])
    solo.coverage([low, high], [["s", *B, 0]])
    for bad, goal in [
        ([low, high], ["f", *B, 1]),
        ([r], ["f", *B, bound + 1]),
        ([low], ["s", *B, 0]),
    ]:
        with redirect_stdout(StringIO()):
            try:
                solo.coverage(bad, [goal])
            except ArithmeticError:
                continue
        raise ArithmeticError("bad simultaneous scalar test accepted")
    print(
        "scalar interval price at",
        count,
        "rational inputs, distinct functional and weight rejection passed",
    )


def angle_test():
    """Check the relative units in the directional test against raw moments."""
    source = Path(__file__).with_name("angle.jsonl")
    if not source.exists():
        return
    r = min(V.load_data(source), key=lambda r: r[1])
    _, n, h, B, y, lo, hi, bound, m = r
    F = W.action(n, y)
    X, Z = D.prep(n, h, 2, False)
    P = D.project((X, Z), F, False)
    checked = 0
    for s in [Q(B[0], UNIT), Q(B[1], UNIT)]:
        for e in [Q(B[2], UNIT), Q(B[3], UNIT)]:
            p = (s + e) / 2
            A = sum(hor(F[i][0], d) for i, d in zip((0, 1, 3), (s, e, p)))
            scales = W.transform(n)[1]
            off = m * bound * scales
            require(not nonnegative(-A - 6336 * off, 4480 * off))
            for j in range(4):
                z = Q(lo * (3 - j) + hi * j, 3 * UNIT)
                below = m * UNIT * scales * hor(Z, 3 + z)
                vals = [at(P[:, i], z, d) for i, d in enumerate((s, e, p))]
                for v in [Q(B[2], B[1]), e / s, Q(B[3], B[0])]:
                    (a, b), (c, d), (f, g) = vals
                    a, c, f = a - below * v * v, c - below, f + 2 * below * v
                    require(nonnegative(a, b) and nonnegative(c, d))
                    require(
                        nonnegative(
                            4 * (a * c + 2 * b * d) - f * f - 2 * g * g,
                            4 * (b * c + a * d) - 2 * f * g,
                        )
                    )
                    checked += 1
    print("mixed spin-two alignment,", checked, "rational determinant and diagonal checks passed")
    a = Q(1412570, 518154)
    require(a * V.TARGET[3] < V.TARGET[4])
    stress = V.load_data(source.with_name("stress_targets.jsonl"))
    for lo, hi, h in V.load_data(source.with_name("angle_targets.jsonl")):
        t = max(Q(c, UNIT) for k, d, c in stress if k == "tl" and d <= hi)
        b = Q(h, UNIT)
        require(lo == 0 and a * a * t > b)
        # At each displayed lower bound v the required comparison is
        # v < a*t-sqrt(b*t), (a*sqrt(t)-sqrt(b))^2, or sqrt(1-b/(a*a*t)).
        lower = []
        for test in (
            lambda v: a * t - v > 0 and (a * t - v) ** 2 > b * t,
            lambda v: a * a * t + b - v > 0 and (a * a * t + b - v) ** 2 > 4 * a * a * t * b,
            lambda v: v * v < 1 - b / (a * a * t),
        ):
            i = 0
            while test(Q(i + 1, 1000)):
                i += 1
            lower.append(i)
        print("direction consequences at", hi, "lower bounds in thousandths", lower)


def polish_test():
    """Four-variable Bernstein support and change-of-box tests in rational arithmetic."""
    import polish as P

    def interpolate(X, t):
        for a in t:
            n = len(X) - 1
            X = sum(row * (math.comb(n, i) * a**i * (1 - a) ** (n - i)) for i, row in enumerate(X))
        return X

    n, h = 3, 8
    u = indices(n)
    y = [(j * j + 1) % 11 - 6 for j in range(len(u) + 3 * sum(i % 2 for i, b in u))]
    box = [51810000, 51830000, 141140000, 141310000]
    C = box + [1050000, 1055000, 1450000, 1470000]
    B = [51815000, 51823000, 141240000, 141270000, 1050800, 1052400, 1456200, 1457400]
    data = ["m", n, h, box, y]
    _, _, _, F = V.unpack(data)
    te = D.prep(n, h, 0, False, True)
    to = D.prep(n, h, 0, True, True)
    Y = L.matrix(
        L.conv_even(D.project(te, F, False)), te[1], L.conv_odd(D.project(to, F, True)), to[1]
    )
    J = L.joint_matrix(Y, L.id_poly(F), te[1], to[1])
    m, t = J.shape[-2:]

    # Common scale of the Taylor charts in s,e and the OPE parameters.
    def chart_factor(a, b, n):
        den = 2 * UNIT // math.gcd(2 * UNIT, math.gcd(a + b, b - a))
        return den ** (n - 1)

    S = chart_factor(*box[:2], m) * chart_factor(*box[2:], t) * 2 * W.ROOT_DEN * 2 * IQ.DIGIT**4
    T = P.product_jet(P.lower_jet(data, box), C[4:])
    A = P.reduce_jet(T)
    S1 = 1 << max(0, max(abs(T).flat).bit_length() - P.PREC)
    U = P.restrict(A, C, B)
    X = P.coords(B[:4], B[4:])
    count = 0
    for i in range(17):
        z = [Q(((2 * j + 1) * i) % 17, 16) for j in range(4)]
        v = [a * (1 - q) + b * q for a, b, q in zip(B[::2], B[1::2], z)]
        z0 = [(q - a) / (b - a) for a, b, q in zip(C[::2], C[1::2], v)]
        s, e, x, rho = [q / d for q, d in zip(v, [UNIT, UNIT, IQ.DIGIT, IQ.DIGIT])]
        G = interpolate(X, z)
        require(list(G / G[0]) == [1, s, e, x, rho, rho * x])
        lower = interpolate(U, z)
        require(lower <= interpolate(A, z0))
        for m1 in (0, 1):
            for m2 in (4, 5):
                a, b = at(J, s, e) @ np.array(
                    [
                        x * x * (m1 == 0),
                        x * x * (m1 == 1),
                        x * x * rho * rho,
                        x * x * rho,
                        int(m2 == 4),
                        int(m2 == 5),
                    ],
                    object,
                )
                require(nonnegative(a * S - lower * S1, b * S))
                count += 1
    zero = np.zeros_like(U)
    require(P.implication([zero], X, [-2, 1, 0, 0, 0, 0], [0]))
    require(not P.implication([zero], X, [0] * 6, [0]))
    require(not P.implication([zero], X, [-1, 0, 0, 0, 0, 1], [0]))
    print("joint tensor restriction, affine support and", count, "exact lower tests passed")


if __name__ == "__main__":
    recurrence()
    transverse()
    scalar_test()
    table_test()
    projection()
    bernstein_tests()
    analytic()
    gap_test()
    near_test()
    internal_gap_test()
    spectral_test()
    solo_test()
    polish_test()
    angle_test()
    reject()
    print("diagnostics passed")

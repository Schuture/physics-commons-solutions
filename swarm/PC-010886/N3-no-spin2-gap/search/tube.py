#!/usr/bin/env python3
"""Numerical sample for TUBE.md. No floating-point estimate is used for a claim."""

from fractions import Fraction as Q
import numpy as np
from gff import expansion
from blocks import radials, moments, basis, rho, ld, transform


def minor_test():
    # A singular analytic family at t=0 and two divisions.
    def det(A):
        a, b, c = A
        return sum(
            a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3])
            for i in range(3)
        )

    for t in [Q(0), Q(1, 50), Q(-1, 20)]:
        a = [Q(1), 2 * t, Q(2)]
        b = [t, Q(3), Q(-1)]
        c = [Q(2), t, Q(1)]
        add = lambda x, y, u: [v + u * w for v, w in zip(x, y)]
        bad = [a, add(a, b, t), add(a, c, t * t)]
        assert det(bad) == t**3 * det([a, b, c])
        assert abs(det([a, b, c])) >= 7
        assert det([a, b, [t * x for x in c]]) == t * det([a, b, c])
    print("exact minor division and rank test passed")


def series(s):
    # Recover low Wick weights by triangular subtraction.
    k = 8
    z = 2 * expansion(2 * s, k)
    z[1::2] = 0
    answer = {}
    for i in range(0, k + 1, 2):
        for ell in range(0, i + 1, 2):
            mass = z[i, ell] / 4**i
            assert mass > 0
            answer[(ell, (i - ell) // 2)] = mass
            for n, j, w in radials(ell, [2 * s + i], k - i, False):
                z[i + n, j] -= w[0, 0] * mass * 4**i
    return answer


def test(s):
    odd = np.array([i % 2 for i, _ in basis(3)], bool)
    F = np.polynomial.polynomial.polyval(s, transform(3))[:, odd]

    def responses(l, D, n=24):
        return ((4 * rho) ** D[:, None]) * (moments(l, D, n, 3, False)[0, 0] @ F)

    identity = responses(0, np.array([0], ld))[0]
    assert np.max(abs(identity - F[0])) < 1.0e-15
    low = series(s)
    # Five separate high weights are available for the three jet conditions.
    selected = [(0, 2), (0, 3), (2, 2), (2, 3), (4, 2)]
    eta = ld("1e-13")
    exact = []
    for l, n in selected:
        d = 2 * s + l + 2 * n
        exact.append(low[l, n] * responses(l, np.array([d], ld))[0])
    A = np.array(exact, float).T
    U, S, Vt = np.linalg.svd(A, full_matrices=False)
    assert min(S) > 1.0e-24
    # Change the scalar, insert stress and lift the leading tower.
    r = responses(0, np.array([2 * s, 2 * s + eta]))
    diff = (np.sqrt(ld(2)) - eta) ** 2 * r[1] - 2 * r[0]
    diff += eta * responses(2, np.array([3], ld))[0]
    for ell in range(2, 28, 2):
        r = responses(ell, np.array([2 * s + ell, 2 * s + ell + eta]), 14)
        x = 2 * expansion(2 * s, ell)[ell, ell] / ld(4) ** ell
        diff += x * (r[1] - r[0])
        for D in [l0 := 4 + ell * (ell + 1), l0 + 0.5 + 7j]:
            for n in (2, 4, 8):
                for j in (0, ell, ell + n):
                    assert (
                        abs(n * (2 * D + n - 3) + j * (j + 1) - ell * (ell + 1))
                        >= n * (n + abs(D)) / 3
                    )
    alpha = -Vt.T @ ((U.T @ np.asarray(diff, float)) / S)
    assert max(abs(alpha)) < 0.1
    assert np.max(abs(A @ alpha + diff)) < 1.0e-18
    # Check the ratio estimate used to discard large dimensions.
    for ell in (0, 2, 6):
        D = 2 * s + ell + 2

        def val(R):
            return sum(w[0, 0] * R ** (D + n) for n, j, w in radials(ell, [D], 18, False))

        assert val(ld(".18")) <= val(ld(".28")) * (ld(".18") / ld(".28")) ** D
    print(
        "s",
        s,
        "smallest sampled singular value %.6g, correction %.6g, remaining norm %.2g"
        % (min(S), max(abs(alpha)), np.max(abs(A @ alpha + diff))),
    )


if __name__ == "__main__":
    minor_test()
    for s in map(ld, (".505", ".51815", ".5405")):
        test(s)
    print("finite-series samples only, passed")

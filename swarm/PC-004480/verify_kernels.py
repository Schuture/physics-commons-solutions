"""Small deterministic tests of the spin integrals in Section 3.2.

Run python3 verify_kernels.py with NumPy and SciPy installed. The reference
calculation retains all edge subsets, even disconnected ones. It enumerates
the spin states, then obtains the three-spin integral by polygon clipping.
It does not use the production code's box-convolution formula. This tests the
implementation for the specified graph rules, without testing the choice of
those rules or the subsequent integrations over lengths.
"""
from itertools import product
import random

import numpy as np

import mlayer_2loop_mc as mc


def clip(polygon, a, b, c):
    """Intersect an ordered convex polygon with a*x + b*y + c >= 0."""
    result = []
    for (x, y), (u, v) in zip(polygon, polygon[1:] + polygon[:1]):
        start = a*x + b*y + c
        end = a*u + b*v + c
        if start >= 0:
            result.append((x, y))
        if (start >= 0) != (end >= 0):
            f = start/(start-end)
            result.append((x + (u-x)*f, y + (v-y)*f))
    return result


def area(polygon):
    twice = sum(x*v - y*u for (x, y), (u, v) in zip(polygon, polygon[1:] + polygon[:1]))
    return abs(twice)/2


def three_spin(energies):
    """Integrate over external fields for each pair of degenerate ground states.

    For pair (s,-s), set x_i = s_i*h_i. Degeneracy fixes x_1+x_2+x_3
    to d. Every competitor t requires sum_i (1-s_i*t_i)*x_i >= E(s)-E(t).
    Eliminating x_3 gives six linear inequalities in x_1,x_2. The single-spin
    flips out of s and -s bound each |x_i| by half the energy range.
    """
    total = 0.
    bound = 1 + max(energies.values()) - min(energies.values())
    for s, energy in energies.items():
        if s[0] != 1:
            continue
        neg = tuple(-z for z in s)
        d = (energy - energies[neg])/2
        polygon = [(-bound, -bound), (bound, -bound), (bound, bound), (-bound, bound)]
        for t, other in energies.items():
            if t == s or t == neg:
                continue
            a, b, c = (1-u*v for u, v in zip(s, t))
            polygon = clip(polygon, a-c, b-c, other-energy+c*d)
        total += area(polygon)
    return total


def reference(n, edges, couplings, ha, hb):
    """Signed all-subsets sum by direct minimization at fixed internal fields."""
    total = disconnected = 0.
    volume = 4.
    for v in (n, n+1):
        volume *= 1 + sum(abs(j) for j, edge in zip(couplings, edges) if v in edge)
    for kept in product((True, False), repeat=len(edges)):
        sign = (-1)**kept.count(False)

        def energy(spins):
            bonds = sum(j*spins[u]*spins[v]
                        for (u, v), j, active in zip(edges, couplings, kept) if active)
            return -ha*spins[n] - hb*spins[n+1] - bonds

        e = {s: min(energy(s+t) for t in product((1, -1), repeat=2))
             for s in product((1, -1), repeat=n)}
        if n == 2:
            four_j = -sum(i*j*value for (i, j), value in e.items())
            total += sign*abs(four_j)/2
            disconnected += sign*(four_j == 0)
        else:
            total += sign*three_spin(e)
    if n == 2:
        return total*volume, disconnected*volume
    return total*volume


def connected(mask, edges, n):
    """Check reachability of external spins from spin zero."""
    reached = {0}
    for _ in range(n+1):
        for i, edge in enumerate(edges):
            if (mask >> i) & 1 and reached.intersection(edge):
                reached.update(edge)
    return set(range(n)) <= reached


def main():
    rng = random.Random(12344)
    kite = [(0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    for graph, n, edges, masks in (
        ("G2b", 2, kite, mc.KITE_MASKS),
        ("K23", 3, mc.K23_EDGES, mc.K23_MASKS),
        ("G3b", 3, mc.G3B_EDGES, mc.G3B_MASKS),
    ):
        found = [i for i in range(1 << len(edges)) if connected(i, edges, n)]
        if sorted(masks) != found:
            raise ValueError(f"Mismatch in connected masks for {graph}")
        # Binary fractions make the reference zero test for J_eff exact.
        rows = []
        for _ in range(16):
            bonds = [rng.randrange(-32, 33)/16 for _ in edges]
            rows.append((bonds, rng.randrange(-24, 25)/16, rng.randrange(-24, 25)/16))
        j, ha, hb = map(np.asarray, zip(*rows))
        expected = np.asarray([reference(n, edges, *row) for row in rows])
        if n == 2:
            actual = np.asarray(mc.kite_get_lc_vec(j, ha, hb)).T
        else:
            actual = mc.eval_3pt_lc_vec(edges, masks, j, ha, hb)
        np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-12, equal_nan=False)
        print(f"{graph}  {len(masks)} connected masks, {len(rows)} tests, "
              f"max absolute difference {np.max(np.abs(expected-actual)):.3g}")


if __name__ == "__main__":
    main()

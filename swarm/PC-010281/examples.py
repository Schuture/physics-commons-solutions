#!/usr/bin/env python3
"""Reproduce the two model examples in Section 5, on a single CPU thread."""

from fractions import Fraction as F
import os

if not __debug__:
    raise SystemExit("Run without -O to check the interval bounds.")

CUTOFF = F(9785611521837, 10**13)


def xy_bounds(gamma, terms=10):
    """Enclose the largest bond correlation at 0 < gamma < 1 by a binomial series."""
    assert 0 < gamma < 1
    q = (1 - gamma) / (1 + gamma)
    b = upper = F(1)
    for k in range(1, terms + 1):
        b *= q * q * F(3 - 2 * k, 2 * k) ** 2
        term = (2 * k - 1) * b
        upper -= term
    # Successive positive terms in 1-s1 have ratio < q^2.
    return upper - term * q * q / (1 - q * q), upper


def xy_example():
    print("XY: exact rational interval tests (decimals rounded for display)")
    gamma = F("0.5498")
    q = (1 - gamma) / (1 + gamma)
    low, high = xy_bounds(gamma)
    assert high < CUTOFF and q == F(2251, 7749)
    assert F("0.9785579332") < low <= high < F("0.9785579334")
    print(f"gamma={float(gamma)}, c2/c1={q}, 0.9785579332 < s1 < 0.9785579334 < cutoff")
    left, right = F("0.5498257"), F("0.5498258")
    assert xy_bounds(left)[1] < CUTOFF < xy_bounds(right)[0]
    print(f"Crossing bracket: {float(left):.7f} < gamma_* < {float(right):.7f}")
    low, high = xy_bounds(F("0.7"))
    assert low > CUTOFF
    print(f"gamma=0.7, s1 near {float(high):.9f}, above cutoff")


def xxz_example():
    # Set these before importing NumPy so the dense solves stay on one thread.
    for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[var] = "1"
    import numpy as np

    length = 12
    flips = [(1 << j) | (1 << ((j + 1) % length)) for j in range(length)]
    sectors = []
    for k in range(length + 1):
        states = [s for s in range(2**length) if s.bit_count() == k]
        index = {s: i for i, s in enumerate(states)}
        size = len(states)
        xy = np.zeros((size, size))
        zz = np.full(size, length, dtype=float)
        # Work with 4H. The Pauli XX+YY bond swaps opposite spins with coefficient 2.
        for col, s in enumerate(states):
            for mask in flips:
                if (s & mask) not in (0, mask):
                    xy[index[s ^ mask], col] = 2
                    zz[col] -= 2
        assert np.array_equal(xy, xy.T)
        sectors.append((xy, zz))

    print("XXZ: floating-point diagonalization of the periodic 12-site ring")
    print("Delta    |t_z|     |t_perp|")
    for delta in (1.0, 5.0, 6.0, 6.5, 6.7, 6.8):
        best = float("inf")
        for xy, zz in sectors:
            matrix = xy + np.diag(delta * zz)
            vals, vecs = np.linalg.eigh(matrix)
            if vals[0] < best:
                best = vals[0]
                vec = vecs[:, 0]
                assert np.linalg.norm(matrix @ vec - best * vec) < 1e-10
                tz = (zz @ (vec**2)) / length
                tp = (vec @ xy @ vec) / (2 * length)
        assert abs(best / length - 2 * tp - delta * tz) < 1e-10
        print(f"{delta:4.1f}     {abs(tz):.5f}   {abs(tp):.5f}")


if __name__ == "__main__":
    xy_example()
    xxz_example()

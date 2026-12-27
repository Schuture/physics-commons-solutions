#!/usr/bin/env python3
"""Independent checks for the six boxes and their XY chords. Python 3.10+, standard library.

This script uses neither the supplied triangulations nor the verifier's matrix
accumulation or quadrature. It does not check the separate three-qubit example.
"""

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import gzip
import json
import math

if not __debug__:
    raise SystemExit("Enable assertions to audit the certificates.")

HERE = Path(__file__).resolve().parent


def homogeneous(v):
    d = math.lcm(*(x.denominator for x in v))
    return tuple(int(x * d) for x in v) + (d,)


def cross(x, y):
    return (x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0])


def polar_test(vertices, a, b):
    """Check all vertices of {z : |v_i dot z| <= 1}, with a,b the squared semiaxes."""
    rows = [homogeneous(v) for v in vertices]
    largest = F(0)
    for x, y, z in combinations(rows, 3):
        p, q, r = cross(y, z), cross(z, x), cross(x, y)
        det = x[0] * p[0] + x[1] * p[1] + x[2] * p[2]
        if not det:
            continue
        # Every vertex has three independent active rows. Use Cramer's
        # rule and central symmetry to fix the first sign to +1.
        h = abs(det)
        for s, t in product((-1, 1), repeat=2):
            u = x[3] * p[0] + s * y[3] * q[0] + t * z[3] * r[0]
            v = x[3] * p[1] + s * y[3] * q[1] + t * z[3] * r[1]
            w = x[3] * p[2] + s * y[3] * q[2] + t * z[3] * r[2]
            if all(abs(i * u + j * v + k * w) <= d * h for i, j, k, d in rows):
                value = (a * u * u + b * (v * v + w * w)) / (h * h)
                assert value <= 1, "Polar vertex violates ellipsoid inclusion"
                largest = max(value, largest)
    # A feasible independent triple also witnesses full rank (bounded polar).
    assert largest > 0
    return largest


def columns(words, size):
    # Column i has bit l equal to bit i in the l-th input word.
    return [sum(((x >> i) & 1) << k for k, x in enumerate(words)) for i in range(size)]


def residual_sq(vertices, t1, t2, atoms, denom):
    """Reconstruct each correlator by counting weighted sign disagreements."""
    assert type(denom) is int and denom > 0
    assert atoms and all(type(w) is int and w > 0 for w, _, _ in atoms)
    weights = [w for w, _, _ in atoms]
    total = sum(weights)
    assert total <= denom
    m = len(vertices)
    alice = [int(a, 16) for _, a, _ in atoms]
    bob = [int(b, 16) for _, _, b in atoms]
    assert all(0 <= x < 2**m for x in alice + bob)
    A, B = columns(alice, m), columns(bob, m)
    masks = columns(weights, max(weights).bit_length())
    err = F(0)
    for x, ax in zip(vertices, A):
        for y, by in zip(vertices, B):
            mis = ax ^ by
            mass = sum((mask & mis).bit_count() << i for i, mask in enumerate(masks))
            model = F(total - 2 * mass, denom)
            target = -t1 * x[0] * y[0] - t2 * (x[1] * y[1] + x[2] * y[2])
            err += (target - model) ** 2
    return err


def audit_box(name):
    path = HERE / "certs" / (name + ".json.gz")
    with gzip.open(path, "rt", encoding="ascii") as fp:
        cert = json.load(fp)
    V = [tuple(map(F, v)) for v in cert["V"]]
    assert cert["name"] == name and cert["m"] == len(V)
    assert all(len(v) == 3 and sum(x * x for x in v) == 1 for v in V)
    assert len(set(V + [tuple(-x for x in v) for v in V])) == 2 * len(V)
    a, b, t1, t2, nu = (F(cert[key]) for key in ("a1_sq", "a2_sq", "t1", "t2", "nu"))
    assert min(a, b, t1, t2, nu) > 0 and nu < 1
    ratio = polar_test(V, a, b)
    err = residual_sq(V, t1, t2, cert["atoms"], cert["W_denom"])
    scaled = (nu / (1 - nu)) ** 2 * err
    assert scaled <= 1, "Residual exceeds the radius in Lemma 2.3"
    x, y = nu * a * t1, nu * b * t2
    print(
        f"{name}: x={x}, y={y}, max polar quadratic={float(ratio):.9f}, "
        f"scaled residual squared={float(scaled):.9f}"
    )
    return name, x, y


def energy_bounds(c1, c2, degree=32):
    """Bound mean |c1+c2 exp(iu)| by the binomial expansion and a geometric tail."""
    big, small = max(c1, c2), min(c1, c2)
    assert 0 < small < big
    r2 = (small / big) ** 2
    term = total = big
    # term_k = big * binom(1/2,k)^2 * (small/big)^(2k)
    for k in range(1, degree + 1):
        term *= F(3 - 2 * k, 2 * k) ** 2 * r2
        total += term
    return total, total + term * r2 / (1 - r2)


def main():
    pts = [("Q", F("0.6828"), F("0.62"))] + [audit_box(f"P{i}") for i in range(1, 7)]
    assert pts[-1][1:] == (F(9785611521837, 10**13), F(1179521539, 8 * 10**9))
    for (n, x, y), (m, u, v) in zip(pts, pts[1:]):
        c1, c2 = y - v, u - x
        b = c1 * x + c2 * y
        lower, upper = energy_bounds(c1, c2)
        assert b > upper
        # Keep the displayed margin interval rigorous by rounding outwards.
        scale = 10**12
        lo = ((b - upper) * scale) // 1
        hi = -(((lower - b) * scale) // 1)
        assert 0 < lo <= hi < scale
        print(f"{n}->{m}: {lo} <= margin * 10^12 <= {hi}")
    print("Independent box and chord checks passed.")


if __name__ == "__main__":
    main()

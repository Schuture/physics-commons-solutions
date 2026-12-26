#!/usr/bin/env python3
"""Independent, standard-library checks of the witnesses in solution.md.

This script only reads results.json. It does not import the numerical generator.
The general proofs are in Sections 2, 3.1–3.3, 4.2 and 6.3. These small finite
checks are intended to expose normalization, sign or data transcription errors.
"""

import cmath
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path


def pairings(labels):
    """All unordered perfect matchings, each represented exactly once."""
    if not labels:
        yield ()
        return
    for i in range(1, len(labels)):
        for rest in pairings(labels[1:i] + labels[i + 1 :]):
            yield ((labels[0], labels[i]),) + rest


def crossings(chords):
    # First endpoints have already been sorted by pairings().
    return sum(a < c < b < d for i, (a, b) in enumerate(chords) for c, d in chords[i + 1 :])


def check_chords(data):
    Q = Fraction(5, 2)
    assert Q == data["Q"]
    assert len(data["qinv_moments"]) == len(data["indeterminacy"]) == 5
    for k, (row_t, row_x) in enumerate(zip(data["qinv_moments"], data["indeterminacy"])):
        assert row_t["2k"] == row_x["2k"] == 2 * k
        counts = Counter(crossings(p) for p in pairings(tuple(range(2 * k))))
        assert sum(counts.values()) == math.prod(range(1, 2 * k, 2))
        # Polynomial identity in Q. Multiply the chord polynomial by (Q-1)^k
        # and compare each integer coefficient to the weight expansion.
        lhs, rhs = Counter(), Counter()
        for m, count in counts.items():
            for j in range(k + 1):
                lhs[m + j] += count * (-1) ** (k - j) * math.comb(k, j)
        for j in range(-k, k + 1):
            rhs[j * (j + 1) // 2] += (-1) ** (k - j) * math.comb(2 * k, k - j)
        assert all(lhs[d] == rhs[d] for d in lhs.keys() | rhs.keys())
        moment_t = sum(count * Q**m for m, count in counts.items())
        moment_x = (Q - 1) ** k * moment_t
        assert moment_t == Fraction(row_t["mu_2k_exact_fraction"])
        assert moment_x == Fraction(row_x["X_2k_exact_fraction"])
        # All displayed values at Q=5/2 through order eight are dyadic rationals.
        for key in ["I_2k", "I_2k_cosh_gaussian", "mu_2k_Q"]:
            assert row_t[key] == moment_t
        for key in ["X_2k_R1", "X_2k_cosh_gaussian", "X_2k_oscillator"]:
            assert row_x[key] == moment_x
        print(f"degree {2 * k}: {sum(counts.values())} pairings, T = {moment_t}, X = {moment_x}")
    controls = data["negative_controls_wrong_moment_problem"]
    for key in ("X_2_old_a", "X_2_old_b"):
        assert math.isclose(controls[key], 2 * (math.sqrt(Q) - 1), rel_tol=1e-14)
        assert controls[key] != Q - 1


def check_hopping(data):
    # Bits 0,1 are modes 1,2. A hop is allowed only if the source is
    # occupied and the destination empty. H^2 returns that state with |J|^2.
    states = range(4)
    forward = {n: n ^ 3 for n in states if (n & 2) and not (n & 1)}
    assert not (forward.keys() & set(forward.values()))
    reverse = {v: k for k, v in forward.items()}
    neighbors = {**forward, **reverse}
    assert all(neighbors[neighbors[n]] == n for n in neighbors)
    fraction = Fraction(len(neighbors), len(states))
    # |J|^2 is unit exponential, so its first two moments are 1! and 2!.
    second, fourth = (fraction * math.factorial(k) for k in (1, 2))
    assert second == data["mu2"] and fourth == data["mu4"]
    assert fourth / second**2 == data["mu4_over_mu2sq"] == 4
    print(f"hopping: mu2 = {second}, mu4 = {fourth}, ratio = {fourth / second**2}")


def product(z, q):
    """Elementary finite product with a small geometric tail on the test grid."""
    assert abs(z) * q**240 / (1 - q) < 1e-20
    return math.prod(1 - z * q**j for j in range(240))


def density_witness():
    """Evaluate the original R1 and R2 products at a reflected angle pair."""
    pi = math.pi
    hbar = 2 * math.log(2.5)
    q = math.exp(-hbar / 2)
    r = math.exp(-hbar / 8)

    def theta(z):
        return product(z, r) * product(r / z, r)

    def evaluate(a):
        z = cmath.exp(1j * a)
        chiral = abs(product(z, q)) ** 2
        R1 = 1 / abs(product(q * z, q)) ** 2
        R2 = 0j
        for sign in (1, -1):
            w = cmath.exp(0.5j * (pi + sign * a))
            R2 -= (1 / theta(-(r**1.5) * w) + 1 / theta(-(r ** (-0.5)) * w)) / math.sqrt(2)
        # Also check the signed basic anti-chiral amplitude. The minus
        # between the sinh exponentials comes from cosh on the second image.
        image_sum = 0j
        for sign in (1, -1):
            xi = (a + sign * pi) / (2j)
            image_sum += cmath.cosh(xi) * cmath.exp(-2 * xi**2 / math.log(2.5))
        image_sum *= math.exp(-(pi**2) / hbar)
        basic = -2 * math.exp(a**2 / hbar) * math.sin(a / 2) * math.sinh(2 * pi * a / hbar)
        assert abs(image_sum / basic - 1) < 1e-12
        gravity = 4 * math.sin(a / 2) ** 2 * math.sinh(2 * pi * a / hbar) ** 2
        assert math.isclose(chiral * R1, 4 * math.sin(a / 2) ** 2, rel_tol=1e-12)
        return chiral * R1, chiral * abs(R2), gravity

    low, high = evaluate(pi / 2), evaluate(3 * pi / 2)
    r1, r2, grav = (y / x for x, y in zip(low, high))
    assert max(abs(r1 - 1), abs(r2 - 1)) < 1e-12
    exact_ratio = (3 + 4 * math.sinh(pi**2 / hbar) ** 2) ** 2
    assert math.isclose(grav, exact_ratio, rel_tol=1e-12) and grav > 9
    print(f"reflected angles: R1 = {r1:.12g}, R2 = {r2:.12g}, basic gravity = {grav:.12g}")


def check_probe(data):
    x, s = 0.4, 0.6
    # cosh(a+b) cosh(a-b) = cosh(a)^2 + sinh(b)^2.
    bulk = 1 / (1 + (math.sinh(math.pi * x) / math.cosh(math.pi * s)) ** 2)
    assert math.isclose(data["bulk_ref_wt_0p4_sm_0p6"], bulk, rel_tol=1e-14)
    for row in data["pair_compare_wt_0p4_sm_0p6"]:
        assert math.isclose(row["opp_ps_abs"], 1, rel_tol=1e-13)
        assert math.isclose(row["opp_conj_abs"], 1, rel_tol=1e-13)
    assert bulk < 1
    print(f"principal-series test: R1 modulus = 1, bulk = {bulk:.8f}")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so the assertions are active.")
    data = json.loads(Path(__file__).with_name("results.json").read_text(encoding="utf-8"))
    check_chords(data["R1_qinv_hermite"])
    check_hopping(data["complex_fermion_hopping"])
    density_witness()
    check_probe(data["two_point_analysis"])
    print("Independent checks passed.")


if __name__ == "__main__":
    main()

"""An integer check of the biased POVM lemma using two extreme heights.

For definitions and the proof that one of the two tests must fail for
any counterexample, see solution.md, section 4. No interval library or
floating-point operations are required.
"""
from fractions import Fraction
from math import isqrt
import json
from pathlib import Path


def certify(p, eta, eps):
    """Return leaf counts (variance, extreme pair) and maximum depth."""
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    # Coordinates x = -min z_i, y = max z_i lie in the closed unit square.
    # A, E and heights have denominator Q, C and threshold have denominator Q².
    q = 10**8 * 2**20
    e = Fraction(eta) + Fraction(eps)
    a = (1 - e) * Fraction(p)
    assert 0 < Fraction(eta) <= e < 1 and 0 <= a < 1-e
    assert (e*q).denominator == (a*q).denominator == 1
    A, E = int(q*a), int(q*e)
    C = q*q + A*A - E*E
    threshold = 2*q*q - 3*E*E
    assert C > 2*A*q and threshold > 0

    nv = npair = depth = 0
    stack = [(0, q, 0, q, 0)]
    while stack:
        x0, x1, y0, y1, level = stack.pop()
        depth = max(depth, level)
        # Variance upper bound is largest at (x1,y1). Both square roots
        # are rounded down on the right of a strict inequality.
        lower_sum = isqrt(C - 2*A*x1) + isqrt(C + 2*A*y1)
        if 8*A*A*x1*y1 < threshold * lower_sum**2:
            nv += 1
            continue
        # Required horizontal product for the pair at the two extrema.
        # The left side is an integer lower bound in units of 1/q².
        # Strictly exceeding floor(right) suffices even for a square.
        least_product = (x0-A) * ((y0 if x0 >= A else y1) + A)
        left = isqrt((C - 2*A*x1) * (C + 2*A*y0)) + least_product - E*E
        right = isqrt((q*q - x0*x0) * (q*q - y0*y0))
        if left > right:
            npair += 1
            continue
        # Include both children on each coordinate, including all boundaries.
        assert level < 20, f"undecided box {(x0,x1,y0,y1)} / {q}"
        mx, my = (x0+x1)//2, (y0+y1)//2
        assert 2*mx == x0+x1 and 2*my == y0+y1
        for lo, hi in ((x0, mx), (mx, x1)):
            for bot, top in ((y0, my), (my, y1)):
                stack.append((lo, hi, bot, top, level+1))
    return nv, npair, depth


def used_specs(schedule):
    """Use the same positive bias margins as the original four-height check."""
    pairs = {(s["p_xi"], s["eta_p"]) for s in schedule if s["kind"] == "geom"}
    margins = {"0.998": "0.00001", "0.995": "0.00005", "0": "0"}
    return [(p, eta, margins.get(p, "0.0001"))
            for p, eta in sorted(pairs, key=lambda pair: -Fraction(pair[0]))]


def run(schedule):
    counts = {}
    for p, eta, eps in used_specs(schedule):
        nv, npair, depth = certify(p, eta, eps)
        counts[p, eta] = (nv, npair, depth)
        print(f"[OK] p={p} eta={eta} eps={eps} variance={nv} pair={npair} "
              f"leaves={nv+npair} depth={depth}")
    print("[OK] Lemma 4 integer boxes:", sum(x+y for x, y, _ in counts.values()))
    return counts


if __name__ == "__main__":
    run(json.loads((Path(__file__).resolve().parent / "certs/schedule.json").read_text()))

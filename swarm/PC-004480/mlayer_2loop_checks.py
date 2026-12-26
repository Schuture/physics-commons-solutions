"""Auxiliary checks of the Monte Carlo rules in Section 3.2, independent of the fit.

Usage from the directory with the scripts
    python3 mlayer_2loop_checks.py [--outdir DIR]

None of these samples enter the quoted two-loop coefficients. All seeds, sample
counts and the definition of each fixed-ratio integral are included below.
"""
import argparse
from itertools import combinations
import json
from math import gamma, sqrt
from pathlib import Path

import numpy as np
from mlayer_2loop_mc import (
    G3B_EDGES, G3B_MASKS, K23_EDGES, K23_MASKS, eval_3pt_lc_vec,
    kite_lnsmax_GL, run_K23,
)

BATCH = 20_000


def simplex(rng, n, k):
    """Dirichlet(1/2) on k lengths and reciprocal proposal density."""
    x = np.maximum(rng.gamma(0.5, 1.0, (n, k)), 1e-12)
    x /= x.sum(axis=1, keepdims=True)
    weight = gamma(0.5)**k / gamma(k/2) * np.prod(np.sqrt(x), axis=1)
    return x, weight


def lengths(rng, n, group, r):
    """For fixed r, split the simplex into two groups of total lengths r, 1-r."""
    if group is None:
        return simplex(rng, n, 6)
    other = [j for j in range(6) if j not in group]
    y, wy = simplex(rng, n, len(group))
    z, wz = simplex(rng, n, len(other))
    x = np.empty((n, 6))
    x[:, group] = r*y
    x[:, other] = (1-r)*z
    jac = r**(len(group)-1) * (1-r)**(len(other)-1)
    return x, wy*wz*jac


def kernel(rng, x, graph, masks):
    """Normalized three-point integrand, before the simplex weight."""
    n = len(x)
    if graph == "K23":
        edges = K23_EDGES
        a, b, c = x[:, 0]+x[:, 1], x[:, 2]+x[:, 3], x[:, 4]+x[:, 5]
        symmetry = 0.5
    else:
        assert graph == "G3b"
        edges = G3B_EDGES
        a, b, c = x[:, 0]+x[:, 1], x[:, 2], x[:, 3:].sum(axis=1)
        symmetry = 3.0
    U = a*b + b*c + a*c
    j = rng.choice([-1., 1.], size=x.shape) * rng.exponential(size=x.shape) / x
    fields = []
    for v in (3, 4):
        bound = 1.0 + sum(np.abs(j[:, i]) for i, edge in enumerate(edges) if v in edge)
        fields.append((2*rng.random(n)-1)*bound)
    lc = eval_3pt_lc_vec(edges, masks, j, *fields)
    return (64.0/1024.0)*symmetry*np.prod(x, axis=1)*lc / U**4


def estimate(graph, masks, count, seed, group=None, r=None, divisor=1):
    """Integral on the whole simplex, or r times the density at fixed r.

    For the triangle test divide by the three placements. The leading raw
    coefficient per placement is (integral of y1*y2+y2*y3+y3*y1)^2 = 1/64.
    """
    rng = np.random.default_rng(seed)
    total = total_sq = 0.0
    for i in range(0, count, BATCH):
        n = min(BATCH, count-i)
        x, weight = lengths(rng, n, group, r)
        values = weight*kernel(rng, x, graph, masks)
        if group is not None:
            values *= r/divisor
        if not np.isfinite(values).all():
            raise ArithmeticError("Nonfinite graph sample")
        total += float(values.sum())
        total_sq += float((values**2).sum())
    mean = total/count
    se = sqrt(max(0., total_sq/count - mean*mean)/(count-1))
    row = {"N": count, "seed": seed, "value": mean, "se": se}
    if group is not None:
        row.update({"r": r, "edges": list(group), "divisor": divisor})
    return row


def tree_masks():
    """K23 paths obtained by omitting two edges with disjoint endpoints."""
    masks = [63 ^ (1 << i) ^ (1 << j) for i, j in combinations(range(6), 2)
             if set(K23_EDGES[i]).isdisjoint(K23_EDGES[j])]
    assert len(masks) == 6 and set(masks) <= set(K23_MASKS)
    return sorted(masks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    checks = {"batch": BATCH}
    for n in (16, 24):
        half, log_terms = kite_lnsmax_GL(n)
        checks[f"kite_GL_{n}"] = {"poles": [2*p for p in half], "log_terms": log_terms}
    value, se = run_K23(400_000, BATCH, 0.35, 13)
    checks["K23_Dir035"] = {"N": 400_000, "seed": 13, "value": value, "se": se}

    # The reference 1/8 is derived in Section 3.2. The MC uses the original
    # spin minimization for each of the six masks, independently of the reference.
    masks = tree_masks()
    checks["K23_tree"] = {**estimate("K23", masks, 200_000, 1001),
                          "masks": masks, "reference": 1/8}
    for graph, masks, group, base in (
        ("K23", K23_MASKS, (0, 1, 2, 3), 1100),
        ("G3b", G3B_MASKS, (2, 3, 4, 5), 1200),
    ):
        checks[graph+"_4cycle"] = [
            estimate(graph, masks, 100_000, base+i, group, r)
            for i, r in enumerate((0.1, 0.03, 0.01, 0.003))
        ]
    checks["G3b_triangle_per_placement"] = [
        estimate("G3b", G3B_MASKS, 100_000, 1300+i, (0, 1, 2), s, divisor=3)
        for i, s in enumerate((0.005, 0.02, 0.1, 0.3, 0.6, 0.9))
    ]
    dest = args.outdir / "results_2loop_checks.json"
    with dest.open("w") as f:
        json.dump(checks, f, indent=2, allow_nan=False)
        f.write("\n")
    for name, rows in checks.items():
        if isinstance(rows, dict):
            rows = [rows]
        if isinstance(rows, list):
            for row in rows:
                if "value" in row:
                    print(f"{name:30s} {row.get('r', '')!s:6s} {row['value']:+.8f} +/- {row['se']:.8f}")
    print(f"Saved {dest}")


if __name__ == "__main__":
    main()

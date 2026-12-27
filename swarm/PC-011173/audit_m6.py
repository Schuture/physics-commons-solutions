#!/usr/bin/env python3
"""Second check of Case 2 in eigenvalue coordinates, without verifier imports.

For each leaf build a matrix M with lambda^T M lambda equal to one half of
the residual polynomial. A rectangular prefix sum converts M to gap
coordinates in one step. Check every monomial and compare the resulting
statistics with the certificate table in solution.md.
"""

import gzip
import json
from fractions import Fraction
from itertools import accumulate, combinations, combinations_with_replacement
from pathlib import Path

if not __debug__:
    raise RuntimeError("run without -O")


def leaves(node, d, route):
    """Record every constraint on the path. Use only the tightest at the leaf."""
    if node["type"] == "leaf":
        endpoints = []
        for i in sorted({i for i, _, _ in route}):
            lower = max([Fraction(1)] + [b for j, b, ge in route if j == i and ge])
            upper = [b for j, b, ge in route if j == i and not ge]
            endpoints.append({i: lower.denominator, d - 1: -lower.numerator})
            if upper:
                b = min(upper)
                assert lower < b
                endpoints.append({i: -b.denominator, d - 1: b.numerator})
        yield node, endpoints
        return
    assert node["type"] == "split"
    i, p, q = (node[key] for key in ("idx", "num", "den"))
    assert all(type(x) is int for x in (i, p, q)) and 0 <= i < d - 1 and q > 0
    mid = Fraction(p, q)
    assert mid > 1
    for j, bound, ge in route:
        if i == j:
            assert bound < mid if ge else bound > mid
    yield from leaves(node["left"], d, route + [(i, mid, False)])
    yield from leaves(node["right"], d, route + [(i, mid, True)])


def linear_cut(v, d):
    assert len(v) == 6 and any(v) and all(type(z) is int and z >= 0 for z in v)
    large = sorted(-x * y for x, y in combinations(v, 2))
    small = sorted(x * y for x, y in combinations_with_replacement(v, 2))
    # The largest of the positive products multiplies the smallest eigenvalue.
    assert len(large) + len(small) == 36 <= d
    return {**dict(enumerate(large)), **dict(enumerate(small, d - len(small)))}


def quadratic_cuts(d):
    """Represent 2*lambda[-1]*alpha - sum (lambda[i]-lambda[j])^2."""
    yield {d - 3: 2}, [(0, d - 2)]
    for j in (d - 4, d - 3):
        yield {d - 6: 2, 2: 1, d - 5: -1}, [(0, d - 2), (1, j)]
    for k, s in ((4, 10), (5, 15), (6, 21)):
        yield {d - s: 2, k - 1: k - 2, d - k - 1: 2 - k}, [(i, d - 2 - i) for i in range(k - 1)]


def coefficients(leaf, endpoints, d):
    lines = [linear_cut(v, d) for v in leaf["v_list"]] + endpoints
    assert leaf["n_cuts"] == len(lines)
    scale = int(leaf["scale"])
    assert str(scale) == leaf["scale"] and scale > 0
    M = [[scale * (d + 8)] * d for _ in range(d)]
    for i in range(d):
        M[i][i] -= scale * (d + 2) ** 2

    # Store a product l_i*l_j in ordered position (i,j), without symmetrizing.
    for p, k, w in leaf["az"]:
        assert all(type(x) is int and x >= 0 for x in (p, k, w)) and k < d
        for i, a in lines[p].items():
            M[i][k] -= w * a
            if k + 1 < d:
                M[i][k + 1] += w * a
    for p, q, w in leaf["aa"]:
        assert all(type(x) is int and x >= 0 for x in (p, q, w)) and p <= q
        for i, a in lines[p].items():
            for j, b in lines[q].items():
                M[i][j] -= w * a * b
    assert len(leaf["q"]) == 6
    for w, (alpha, pairs) in zip(leaf["q"], quadratic_cuts(d)):
        assert type(w) is int and w >= 0
        for j, a in alpha.items():
            M[-1][j] -= 2 * w * a
        for i, j in pairs:
            M[i][i] += w
            M[j][j] += w
            M[i][j] -= 2 * w

    rows = [list(accumulate(row)) for row in M]
    cols = [list(accumulate(col)) for col in zip(*rows)]
    for u, v in combinations_with_replacement(range(d), 2):
        r = 2 * cols[v][u]
        if u != v:
            r += 2 * cols[u][v]
        assert type(r) is int and r > 0, (d, u, v, r)
        yield r


def audit(path, n):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        data = json.load(f)
    d = 6 * n
    assert (data["m"], data["n"], data["d"]) == (6, n, d)
    assert (data["target_num"], data["target_den"]) == (d + 8, (d + 2) ** 2)
    assert data["case1_cut"] == {"lam2_le": [d + 5, d + 2]}
    cuts, mins, count = [], [], 0
    for leaf, endpoints in leaves(data["tree"], d, [(1, Fraction(d + 5, d + 2), True)]):
        vals = list(coefficients(leaf, endpoints, d))
        assert len(vals) == d * (d + 1) // 2
        count += len(vals)
        cuts.append(leaf["n_cuts"])
        mins.append(min(vals))
    return (
        n,
        d,
        Fraction(d + 8, (d + 2) ** 2),
        len(mins),
        max(cuts),
        min(mins),
        count,
        path.stat().st_size,
    )


def main():
    base = Path(__file__).resolve().parent
    table = (base / "solution.md").read_text(encoding="utf-8")
    table = table.split("<!-- table-start -->")[1].split("<!-- table-end -->")[0]
    records = [audit(base / "certs" / f"m6_n{n:02d}.json.gz", n) for n in range(6, 23)]
    table_rows = [line for line in table.splitlines() if line.startswith("| ")][1:]
    assert table_rows == ["| " + " | ".join(map(str, r)) + " |" for r in records], "Table mismatch"
    print(
        f"Eigenvalue-coordinate audit passed for {len(records)} files and {sum(r[3] for r in records)} leaves."
    )
    print(f"Checked {sum(r[6] for r in records)} coefficients, minimum {min(r[5] for r in records)}.")
    print("All certificate table rows match.")


if __name__ == "__main__":
    main()

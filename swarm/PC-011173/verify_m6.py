#!/usr/bin/env python3
"""Exact check of the m=6 APPT upper bound, n=6,...,22 (standard library).

The proof of validity of the cuts is in Lemmas A and B of solution.md.
This code constructs them from the vectors, not from claimed cut coefficients.
All indices are zero-based. Each interval [lo, hi] stands for the homogeneous
constraints lo*lambda[d-1] <= lambda[i] <= hi*lambda[d-1], omitting any
missing endpoint. The smallest eigenvalue can be zero.

The table entries are computed from the supplied files. No solver is used.
"""

import argparse
import gzip
import json
from fractions import Fraction
from pathlib import Path

if not __debug__:
    raise RuntimeError("verification requires assertions enabled (run without -O)")


def lam_to_y_coeff(c_lam):
    """Given c_lam for sum c_i * lam_i, return a_y for sum a_j * y_j (prefix sums)."""
    a = []
    s = 0
    for x in c_lam:
        s += x
        a.append(s)
    return a


def hv_y_coeff(v_int, m, d):
    """Exact integer y-space coefficients of H_v(lam) for nonnegative integer vector v_int."""
    assert len(v_int) == m and all(type(x) is int and x >= 0 for x in v_int)
    v = sorted(v_int, reverse=True)
    assert v[0] > 0
    wp = sorted([v[i] * v[j] for i in range(m) for j in range(i, m)], reverse=True)
    wm = sorted([v[i] * v[j] for i in range(m) for j in range(i + 1, m)], reverse=True)
    c = [0] * d
    for k, val in enumerate(wm):
        c[k] -= val
    for k, val in enumerate(wp):
        c[d - 1 - k] += val
    return lam_to_y_coeff(c)


def build_quads_y_coeff(m, d):
    """Return list of (name, a_y, b_y, us_y) representing (a_y.y)(b_y.y) - sum_r (u_r.y)^2 >= 0."""

    def e(idx):
        v = [0] * d
        v[idx] = 1
        return v

    def add(u, v):
        return [x + y for x, y in zip(u, v)]

    def sub(u, v):
        return [x - y for x, y in zip(u, v)]

    def scale(s, u):
        return [s * x for x in u]

    raw = []
    # k=2 minor: 4*lam_{d-1}*lam_{d-3} - (lam_0 - lam_{d-2})^2 >= 0
    raw.append(("k2", scale(2, e(d - 1)), scale(2, e(d - 3)), [sub(e(0), e(d - 2))]))
    # k=3 Schur (K): 2*lam_{d-1}*(2*lam_{d-6} + lam_2 - lam_{d-5}) - (lam_0 - lam_{d-2})^2 - (lam_1 - lam_{d-4})^2 >= 0
    raw.append(
        (
            "k3_K",
            scale(2, e(d - 1)),
            sub(add(scale(2, e(d - 6)), e(2)), e(d - 5)),
            [sub(e(0), e(d - 2)), sub(e(1), e(d - 4))],
        )
    )
    # k=3 Schur (K_tilde): swap d-3 and d-4
    raw.append(
        (
            "k3_Kt",
            scale(2, e(d - 1)),
            sub(add(scale(2, e(d - 6)), e(2)), e(d - 5)),
            [sub(e(0), e(d - 2)), sub(e(1), e(d - 3))],
        )
    )
    # k=4..m first-row Gershgorin Schur
    for k in range(4, m + 1):
        sk = k * (k + 1) // 2
        alpha = add(scale(2, e(d - sk)), scale(k - 2, sub(e(k - 1), e(d - k - 1))))
        us = [sub(e(j - 1), e(d - 1 - j)) for j in range(1, k)]
        raw.append((f"k{k}_row1", scale(2, e(d - 1)), alpha, us))

    out = []
    for name, a_lam, b_lam, us_lam in raw:
        out.append(
            (name, lam_to_y_coeff(a_lam), lam_to_y_coeff(b_lam), [lam_to_y_coeff(u) for u in us_lam])
        )
    return out


def check_tree_covers(node, bounds, d):
    """Return every leaf with its inherited bounds, checking both children."""
    if node["type"] == "leaf":
        return [(bounds, node)]
    assert node["type"] == "split"
    idx, p, q = node["idx"], node["num"], node["den"]
    assert all(type(x) is int for x in (idx, p, q))
    assert 0 <= idx < d - 1 and q > 0
    sf = Fraction(p, q)
    # For any idx < d-1 not previously bounded, ordering gives lambda[idx] >= lambda[d-1].
    cur_lo, cur_hi = bounds.get(idx, (Fraction(1, 1), None))
    if cur_lo is not None:
        assert sf > cur_lo, f"Split {sf} not > lo {cur_lo}"
    if cur_hi is not None:
        assert sf < cur_hi, f"Split {sf} not < hi {cur_hi}"
    # The left child adds p*lambda[d-1] - q*lambda[idx] >= 0.
    # The right child adds its negative. Equality belongs to both.
    b_left = dict(bounds)
    b_left[idx] = (cur_lo, sf)
    b_right = dict(bounds)
    b_right[idx] = (sf, cur_hi)
    return check_tree_covers(node["left"], b_left, d) + check_tree_covers(node["right"], b_right, d)


def verify_leaf(m, d, bounds, leaf, quads_y):
    """Check each coefficient and return the smallest with its strictness flag."""
    assert leaf["type"] == "leaf"
    assert isinstance(leaf["scale"], str) and leaf["scale"].isascii() and leaf["scale"].isdigit()
    scale = int(leaf["scale"])
    assert scale > 0 and str(scale) == leaf["scale"]
    v_list = leaf["v_list"]
    assert all(type(leaf[k]) is list for k in ("v_list", "az", "aa", "q"))
    cuts_y = [hv_y_coeff(v, m, d) for v in v_list]
    # Append bound cuts in increasing index order with each lower bound first.
    for idx in sorted(bounds.keys()):
        lo, hi = bounds[idx]
        if lo is not None:
            c = [0] * d
            c[idx] = lo.denominator
            c[d - 1] = -lo.numerator
            cuts_y.append(lam_to_y_coeff(c))
        if hi is not None:
            c = [0] * d
            c[idx] = -hi.denominator
            c[d - 1] = hi.numerator
            cuts_y.append(lam_to_y_coeff(c))

    n_cuts = len(cuts_y)
    # Check count matches certificate metadata
    assert type(leaf["n_cuts"]) is int and n_cuts == leaf["n_cuts"], (
        f"Cut count mismatch: {n_cuts} != {leaf['n_cuts']}"
    )

    # Initialize exact integer upper-triangular residual table r[u][v] for 0 <= u <= v < d
    # Representing 2 * scale * ((d+8)(w^T y)^2 - (d+2)^2 * sum lam_i^2)
    two_s = 2 * scale
    dp8 = d + 8
    dp2sq = (d + 2) * (d + 2)
    r = [[0] * d for _ in range(d)]
    for u in range(d):
        up1 = u + 1
        r[u][u] = two_s * (dp8 * up1 * up1 - dp2sq * up1)
        ru = r[u]
        for v in range(u + 1, d):
            vp1 = v + 1
            ru[v] = two_s * (2 * dp8 * up1 * vp1 - 2 * dp2sq * up1)

    # Subtract az terms: mult * 2 * (a_ci^T y) * y_k
    for ci, k, mult in leaf["az"]:
        assert all(type(x) is int for x in (ci, k, mult))
        assert 0 <= ci < n_cuts and 0 <= k < d and mult >= 0
        if mult == 0:
            continue
        a = cuts_y[ci]
        tm = 2 * mult
        for u in range(d):
            au = a[u]
            if au == 0:
                continue
            if u <= k:
                r[u][k] -= tm * au
            else:
                r[k][u] -= tm * au

    # Subtract aa terms: mult * 2 * (a_i^T y) * (a_j^T y)
    for i, j, mult in leaf["aa"]:
        assert all(type(x) is int for x in (i, j, mult))
        assert 0 <= i <= j < n_cuts and mult >= 0
        if mult == 0:
            continue
        ai = cuts_y[i]
        aj = cuts_y[j]
        tm = 2 * mult
        nz_j = [(v, aj[v]) for v in range(d) if aj[v] != 0]
        for u in range(d):
            aiu = ai[u]
            if aiu == 0:
                continue
            tma = tm * aiu
            ru = r[u]
            for v, ajv in nz_j:
                if u <= v:
                    ru[v] -= tma * ajv
                else:
                    r[v][u] -= tma * ajv

    # Subtract quad terms: mult * 2 * ((a_y.y)(b_y.y) - sum (u_y.y)^2)
    assert len(leaf["q"]) == len(quads_y)
    for qi, mult in enumerate(leaf["q"]):
        assert type(mult) is int and mult >= 0
        if mult == 0:
            continue
        _, a, b, us = quads_y[qi]
        tm = 2 * mult
        nz_b = [(v, b[v]) for v in range(d) if b[v] != 0]
        for u in range(d):
            au = a[u]
            if au == 0:
                continue
            tma = tm * au
            ru = r[u]
            for v, bv in nz_b:
                if u <= v:
                    ru[v] -= tma * bv
                else:
                    r[v][u] -= tma * bv
        for uy in us:
            nz_u = [(u, uy[u]) for u in range(d) if uy[u] != 0]
            for idx1, (u, uu) in enumerate(nz_u):
                r[u][u] += tm * uu * uu
                tmu = 2 * tm * uu
                ru = r[u]
                for v, uv in nz_u[idx1 + 1 :]:
                    ru[v] += tmu * uv

    # Each off-diagonal entry is the full coefficient of y_u*y_v.
    min_r = min(r[u][v] for u in range(d) for v in range(u, d))
    assert min_r > 0, f"nonpositive residual, minimum {min_r}"
    return min_r, min_r > 0


def verify_case1_identity():
    """Check the expansion of Lemma C by exact polynomial interpolation.

    Write z=x_0-2. The difference is a polynomial of separate degrees at
    most 3, 2, 2, 1 in d, z, tail_sum, tail_sq. Vanishing on the full product of
    4, 3, 3, 2 distinct values implies the identity, one variable at a time.
    The same expansion holds on both sides of z=0.
    """
    for d in range(23, 27):
        for z in (-1, 0, 1):
            for tail_sum in range(3):
                for tail_sq in range(2):
                    s, p = 2 + z + tail_sum, (2 + z) ** 2 + tail_sq
                    lhs = (d + 8) * (d + s) ** 2 - (d + 2) ** 2 * (d + 2 * s + p)
                    bracket = 12 * tail_sum - (d + 2) * tail_sq - z * (4 * d - 4 + (d + 2) * z)
                    rhs = (d + 2) * bracket + (d + 8) * (tail_sum + z) ** 2
                    assert lhs == rhs


def reject_number(value):
    raise ValueError(f"noninteger JSON number {value}")


def check_file(path, n):
    d = 6 * n
    with gzip.open(path, "rt", encoding="utf-8") as f:
        cert = json.load(f, parse_float=reject_number, parse_constant=reject_number)
    # Construct the goal and root domain independently of file metadata.
    assert (cert["m"], cert["n"], cert["d"]) == (6, n, d)
    assert (cert["target_num"], cert["target_den"]) == (d + 8, (d + 2) ** 2)
    assert cert["case1_cut"] == {"lam2_le": [d + 5, d + 2]}
    bounds = {1: (Fraction(d + 5, d + 2), None)}
    leaves = check_tree_covers(cert["tree"], bounds, d)
    quads = build_quads_y_coeff(6, d)
    assert len(quads) == 6
    minima, scales, counts = [], set(), []
    for branch, leaf in leaves:
        minimum, strict = verify_leaf(6, d, branch, leaf, quads)
        assert strict and minimum > 0
        minima.append(minimum)
        scales.add(int(leaf["scale"]))
        counts.append(leaf["n_cuts"])
    # Every leaf was verified on all d(d+1)/2 monomials.
    return (
        n,
        d,
        Fraction(d + 8, (d + 2) ** 2),
        len(leaves),
        max(counts),
        min(minima),
        len(leaves) * d * (d + 1) // 2,
        path.stat().st_size,
    ), scales


def crossover(n):
    """The two inner-polytope candidates at m=6. Only the two individual values are computed here."""
    d, i = 6 * n, (5 * n + 1) // 2
    one = Fraction(d + 8, (d + 2) ** 2)
    cen = Fraction(25 * d + 24 * i, (5 * d + 2 * i) ** 2)
    return one, cen, one - cen


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "cert_dir", type=Path, nargs="?", default=Path(__file__).resolve().parent / "certs"
    )
    parser.add_argument("--table", action="store_true", help="print only the checked Markdown table")
    args = parser.parse_args()
    verify_case1_identity()
    rows, scales = [], set()
    for n in range(6, 23):
        path = args.cert_dir / f"m6_n{n:02d}.json.gz"
        if not path.is_file():
            raise FileNotFoundError(f"Missing certificate: {path}")
        row, used = check_file(path, n)
        rows.append(row)
        scales.update(used)
    if args.table:
        print("| $n$ | $d$ | Maximum purity | Leaves | Max cuts | Min residual | Coefficients | Bytes |")
        print("|---:|---:|---:|---:|---:|---:|---:|---:|")
        for row in rows:
            print("| " + " | ".join(map(str, row)) + " |")
        return

    print("Lemma C polynomial identity verified by exact interpolation.")
    for n, d, purity, leaves, cuts, minimum, count, size in rows:
        print(
            f"VERIFIED m=6 n={n:2d} d={d:3d} max={purity} leaves={leaves} "
            f"max_cuts={cuts} min_r={minimum} coefficients={count} bytes={size}"
        )
    print(
        f"All {len(rows)} cases verified, total_leaves={sum(r[3] for r in rows)}, "
        f"coefficients={sum(r[6] for r in rows)}, min_r={min(r[5] for r in rows)}, "
        f"all_strict={all(r[5] > 0 for r in rows)}, scales={sorted(scales)}, "
        f"bytes={sum(r[7] for r in rows)}."
    )
    for n in (22, 23):
        one, cen, delta = crossover(n)
        assert delta > 0 if n == 22 else delta < 0
        print(f"m=6 n={n} one={one} central={cen} one-central={delta}")


if __name__ == "__main__":
    main()

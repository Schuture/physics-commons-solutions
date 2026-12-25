#!/usr/bin/env python3
"""Independent pure-integer verifier for m=6, 6 <= n <= 22 APPT purity maximum certificates.

Uses ONLY Python standard library (zero numpy/scipy/cvxpy/HiGHS imports) and ONLY exact
arbitrary-precision integer arithmetic (`int` and `fractions.Fraction`).

What this script verifies for each n in {6, ..., 22} (with d = 6*n):
1. Every H_v cut stored by integer vector v (v_1 >= ... >= v_6 >= 0) is reconstructed
   from scratch in y-coordinates (y_j = lam_j - lam_{j+1} >= 0 for j < d-1, y_{d-1} = lam_{d-1} >= 0).
   (Validity of H_v(lam) >= 0 on A_{6,n} follows from Hildebrand's criterion + rearrangement inequality.)
2. Every quadratic Schur inequality (k=2, k=3 K, k=3 K_tilde, k=4,5,6 row-1 Gershgorin)
   is reconstructed from scratch in y-coordinates.
3. The binary split tree over exact rational bounds lo <= lam_i / lam_d <= hi completely
   partitions the Case 2 region: lam_2 >= (1 + 3/(d+2)) * lam_d (i.e., (d+2)*lam_2 - (d+5)*lam_d >= 0).
4. On every leaf of the tree:
   - SCALE > 0, all dual multipliers (az, aa, q) are nonnegative integers.
   - The exact integer quadratic-form residual coefficients r_{uv} (0 <= u <= v < d) of
       2*SCALE*((d+8)*(w^T y)^2 - (d+2)^2 * sum lam_i^2)
       - sum m_az * 2*(a_ci^T y)*y_k
       - sum m_aa * 2*(a_i^T y)*(a_j^T y)
       - sum m_q  * 2*(y^T M_{r,y} y)
     satisfy r_{uv} >= 0 for ALL 0 <= u <= v < d (and strictly > 0 if strict uniqueness is claimed!).
   (Combined with the 6-line analytic Case 1 lemma for lam_2 <= (1 + 3/(d+2))*lam_d, d >= 23,
   this proves F(lam) <= (d+8)/(d+2)^2 for all lam in A_{6,n}, uniquely attained at lam^one_{6,n}!)
"""
import gzip
import json
import os
import sys
import time
from fractions import Fraction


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
    assert len(v_int) == m and all(isinstance(x, int) and x >= 0 for x in v_int)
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
    raw.append(("k3_K", scale(2, e(d - 1)), sub(add(scale(2, e(d - 6)), e(2)), e(d - 5)),
                [sub(e(0), e(d - 2)), sub(e(1), e(d - 4))]))
    # k=3 Schur (K_tilde): swap d-3 and d-4
    raw.append(("k3_Kt", scale(2, e(d - 1)), sub(add(scale(2, e(d - 6)), e(2)), e(d - 5)),
                [sub(e(0), e(d - 2)), sub(e(1), e(d - 3))]))
    # k=4..m row-1 Gershgorin Schur
    for k in range(4, m + 1):
        sk = k * (k + 1) // 2
        alpha = add(scale(2, e(d - sk)), scale(k - 2, sub(e(k - 1), e(d - k - 1))))
        us = [sub(e(j - 1), e(d - 1 - j)) for j in range(1, k)]
        raw.append((f"k{k}_row1", scale(2, e(d - 1)), alpha, us))

    out = []
    for name, a_lam, b_lam, us_lam in raw:
        out.append((name, lam_to_y_coeff(a_lam), lam_to_y_coeff(b_lam), [lam_to_y_coeff(u) for u in us_lam]))
    return out


def check_tree_covers(node, bounds, d):
    """Verify recursively that binary split tree covers the initial Case 2 domain completely.
    bounds: dict str(idx) -> [lo_num, lo_den, hi_num_or_None, hi_den_or_None].
    Returns list of leaves (each leaf dict with its exact verified bounds dict).
    """
    if node["type"] == "leaf":
        return [(bounds, node)]
    assert node["type"] == "split"
    idx = int(node["idx"])
    p = int(node["num"])
    q = int(node["den"])
    assert 0 <= idx < d - 1 and q > 0
    sf = Fraction(p, q)
    # For any idx < d-1 not previously bounded, ordering in O_d gives lam_idx >= 1 * lam_d.
    cur_lo, cur_hi = bounds.get(idx, (Fraction(1, 1), None))
    if cur_lo is not None:
        assert sf > cur_lo, f"Split {sf} not > lo {cur_lo}"
    if cur_hi is not None:
        assert sf < cur_hi, f"Split {sf} not < hi {cur_hi}"
    b_left = dict(bounds)
    b_left[idx] = (cur_lo, sf)
    b_right = dict(bounds)
    b_right[idx] = (sf, cur_hi)
    return check_tree_covers(node["left"], b_left, d) + check_tree_covers(node["right"], b_right, d)


def verify_leaf(m, d, bounds, leaf, quads_y):
    """Verify exact integer dual identity on one leaf. Returns (min_r, num_pos_strict)."""
    scale = int(leaf["scale"])
    assert scale > 0
    v_list = leaf["v_list"]
    cuts_y = [hv_y_coeff(v, m, d) for v in v_list]
    # Append exact rational bound cuts in EXACT canonical order: sorted(bounds.items())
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
    assert n_cuts == int(leaf["n_cuts"]), f"Cut count mismatch: {n_cuts} != {leaf['n_cuts']}"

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
        assert 0 <= ci < n_cuts and 0 <= k < d and isinstance(mult, int) and mult >= 0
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
        assert 0 <= i <= j < n_cuts and isinstance(mult, int) and mult >= 0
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
        assert isinstance(mult, int) and mult >= 0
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
                for v, uv in nz_u[idx1 + 1:]:
                    ru[v] += tmu * uv

    # Check ALL entries r[u][v] >= 0!
    min_r = None
    neg_count = 0
    for u in range(d):
        ru = r[u]
        for v in range(u, d):
            val = ru[v]
            if min_r is None or val < min_r:
                min_r = val
            if val < 0:
                neg_count += 1
    assert neg_count == 0, f"FAILED! {neg_count} negative residual entries, min_r = {min_r}"
    return min_r, (min_r > 0)


def verify_case1_identity():
    """Verify Case 1 algebraic identities directly using integer polynomial check (no sympy needed!)."""
    # Identity 1 (Case 1a, u=0, x1=2-t):
    #   (d+8)(d+2+s2-t)^2 - (d+2)^2*(d+8+2s2-6t+t^2+p2)
    #   == (d+2)*(t*(4d-4-(d+2)t) + 12*s2 - (d+2)*p2) + (d+8)*(s2-t)^2
    # Test over many (d, t, s2, p2) integer tuples (uniquely determines degree-3 polynomial in 4 vars!).
    for d in [5, 14, 23, 36, 42, 132]:
        for t in [0, 1, 2, 3]:
            for s2 in [0, 1, 2, 5]:
                for p2 in [0, 1, 4]:
                    lhs = (d + 8) * (d + 2 + s2 - t) ** 2 - (d + 2) ** 2 * (d + 8 + 2 * s2 - 6 * t + t * t + p2)
                    rhs = (d + 2) * (t * (4 * d - 4 - (d + 2) * t) + 12 * s2 - (d + 2) * p2) + (d + 8) * (s2 - t) ** 2
                    assert lhs == rhs
    # Identity 2 (Case 1b, t=0, x1=2+u):
    for d in [23, 36, 42, 132]:
        for u in [0, 1, 2, 3]:
            for s2 in [0, 1, 2, 5]:
                for p2 in [0, 1, 4]:
                    lhs = (d + 8) * (d + 2 + s2 + u) ** 2 - (d + 2) ** 2 * (d + 8 + 2 * s2 + 6 * u + u * u + p2)
                    rhs = (d + 2) * (12 * s2 - (d + 2) * p2 - u * (4 * d - 4 + (d + 2) * u)) + (d + 8) * (s2 + u) ** 2
                    assert lhs == rhs


def main():
    cert_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "certs")
    verify_case1_identity()
    print("Case 1 polynomial identities verified exactly (d >= 23, lam_2 <= (1 + 3/(d+2))*lam_d).")
    t0 = time.time()
    all_strict = True
    total_leaves = 0
    for n in range(6, 23):
        path = os.path.join(cert_dir, f"m6_n{n:02d}.json.gz")
        assert os.path.exists(path), f"Missing certificate: {path}"
        with gzip.open(path, "rt") as f:
            cert = json.load(f)
        assert cert["m"] == 6 and cert["n"] == n and cert["d"] == 6 * n
        d = 6 * n
        quads_y = build_quads_y_coeff(6, d)
        init_bounds = {1: (Fraction(d + 5, d + 2), None)}
        leaves = check_tree_covers(cert["tree"], init_bounds, d)
        min_r_all = None
        for li, (bounds, leaf) in enumerate(leaves):
            min_r, is_strict = verify_leaf(6, d, bounds, leaf, quads_y)
            if not is_strict:
                all_strict = False
            if min_r_all is None or min_r < min_r_all:
                min_r_all = min_r
        total_leaves += len(leaves)
        print(f"VERIFIED m=6, n={n:2d} (d={d:3d}): {len(leaves):2d} leaf/leaves, exact int min_r = {min_r_all} (strict={min_r_all > 0})")
    print(f"ALL 17 CASES (m=6, n=6..22) EXACTLY VERIFIED! total_leaves={total_leaves}, all_strict={all_strict}, elapsed={time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()

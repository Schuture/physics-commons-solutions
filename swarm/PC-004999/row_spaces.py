#!/usr/bin/env python3
"""Exact finite row-space checks for Sections 4 and 5.

Run on its own for a JSON list of the distinct-row assignments that force
a generically nonzero pure-eta determinant.  No flavor optimization is used.

For S'_4, (x,w,z) = (u^2,sqrt(2) u v,v^2) parametrizes w^2 = 2xz.
Divide the middle component of triplets by sqrt(2).  With degree 2k fixed,
record a homogeneous polynomial by setting u=1, v=t.  T sends v to iv.
For S, remove a common (-i/2)^k and substitute (u+v,u-v).  The remaining
triplet matrix is 2^(k-1) (-i)^(m+1-k) M4.  The determinant is unaffected
up to a nonzero constant by the common component change and contraction P.
For A4 use (u^2,u v,-v^2/2) and degree k.  T sends v to omega v.  S uses
(u-v,-2u-v) and the factor (-1)^(k/2) 3^(k/2-1) multiplying M3.
The output field m is a triplet character exponent for S'_4.  In the A4
case the field ell is the right-handed T charge in units of 2 pi/3.
"""
from itertools import combinations, product
from math import comb
import json

import sympy as sp


t = sp.Symbol("t")
M4 = sp.Matrix([[1, 2, 1], [1, 0, -1], [1, -2, 1]])
M3 = sp.Matrix([[-1, 2, 2], [2, -1, 2], [2, 2, -1]])


def poly(x):
    return sp.Poly(x, t, domain=sp.QQ)


def triplets(degree, order, shift, sub_u, sub_v, S):
    """Solve both generator equations by integer linear algebra.

    T is diagonal. Only t^ell with ell = j + shift mod order occurs in
    component j. The columns below are the remaining S constraints.
    """
    indices = [(j, ell) for j in range(3) for ell in range(degree + 1)
               if (ell - j - shift) % order == 0]
    size = degree + 1
    eq = sp.zeros(3 * size, len(indices))
    for col, (j, ell) in enumerate(indices):
        transformed = poly(sub_u)**(degree - ell) * poly(sub_v)**ell
        for (power,), coeff in transformed.terms():
            eq[j * size + power, col] += coeff
        for i in range(3):
            eq[i * size + ell, col] -= S[i, j]
    basis = []
    for vector in eq.nullspace():
        f = [0, 0, 0]
        for value, (j, ell) in zip(vector, indices):
            f[j] += value * t**ell
        basis.append(tuple(map(poly, f)))
    return basis


def level4_spaces():
    spaces = {}
    for k in range(1, 7):
        for m in (0, 3, 6, 9):
            if (m + 1 - k) % 2:  # central element
                continue
            factor = (-1)**(((m + 1 - k) // 2) % 2) * 2**(k - 1)
            vectors = triplets(2*k, 4, m // 3, 1 + t, 1 - t, factor * M4)
            if vectors:
                spaces[k, m] = vectors
    return spaces


def level3_spaces():
    spaces = {}
    for k in (2, 4, 6, 8):
        factor = (-1)**(k // 2) * 3**(k // 2 - 1)
        vectors = triplets(k, 3, 0, 1 - t, -2 - t, factor * M3)
        for ell in range(3):
            # Contract with Q and a singlet of T charge ell.
            spaces[k, ell] = [tuple(f[(-ell-j) % 3] for j in range(3)) for f in vectors]
    return spaces


def det(a, b, c):
    return sum(a[i] * (b[(i+1) % 3] * c[(i+2) % 3] - b[(i+2) % 3] * c[(i+1) % 3])
               for i in range(3))


def forces_eta(spaces, rows, eta_form, weight):
    K = sum(k for k, _ in rows)
    if K % weight:
        return False  # leading q^(K/12) incompatible with the cusp width
    target = (eta_form**(K // weight)).monic()
    nonzero = False
    # Each basis triple multiplies a distinct product of row coefficients.
    for triple in product(*(spaces[r] for r in rows)):
        d = det(*triple)
        if d.is_zero:
            continue
        if d.monic() != target:
            return False
        nonzero = True
    return nonzero


def enumerate_rows(spaces, form, weight, label):
    matches = []
    for rows in combinations(spaces, 3):
        if forces_eta(spaces, rows, form, weight):
            matches.append({
                "rows": rows, "K": sum(k for k, _ in rows),
                "real_coefficients": sum(len(spaces[r]) for r in rows),
            })
    return {
        "row_coordinates": ["weight", label],
        "dimensions": [[k, m, len(basis)] for (k, m), basis in spaces.items()],
        "distinct_triples": comb(len(spaces), 3),
        "matches": matches,
        "counts_by_number_of_coefficients": {
            str(j): sum(h["real_coefficients"] == j for h in matches) for j in (3, 4)
        },
    }


def check_basis(spaces, explicit):
    """Compare generators of Section 5.1 with the independent S,T nullspaces."""
    for key, forms in explicit.items():
        k, m = key
        computed = spaces[k, m]
        columns = []
        for f in forms:
            # put the given polynomials into the rational triplet basis
            vector = (f[0], f[1]/sp.sqrt(2), f[2])
            polys = [sp.Poly(v, t) for v in vector]
            if any(p.degree() > 2*k for p in polys):
                raise AssertionError(f"degree in row type {key}")
            columns.append([p.nth(i) for p in polys for i in range(2*k+1)])
        for f in computed:
            columns.append([p.nth(i) for p in f for i in range(2*k+1)])
        rank = len(computed)
        if len(forms) != rank or sp.Matrix(columns[:rank]).rank() != rank or sp.Matrix(columns).rank() != rank:
            raise AssertionError(f"row space {key} differs from the displayed basis")


def certificate(explicit=None):
    s4 = level4_spaces()
    if explicit is not None:
        check_basis(s4, explicit)
    # Dehomogenizations of h / sqrt(2) and Y3^2 + 2 Y1 Y2, respectively.
    four = enumerate_rows(s4, poly(t*(1-t**4)), 3, "m")
    three = enumerate_rows(level3_spaces(), poly(t**4/4 + 2*t), 4, "ell")
    if (four["distinct_triples"], len(four["matches"]), four["counts_by_number_of_coefficients"]) != (
            120, 12, {"3": 7, "4": 5}):
        raise AssertionError("unexpected level-4 count")
    if (three["distinct_triples"], len(three["matches"]), three["counts_by_number_of_coefficients"]) != (
            220, 6, {"3": 3, "4": 3}):
        raise AssertionError("unexpected level-3 count")
    for rows in (((1, 0), (5, 0), (6, 3)), ((2, 9), (4, 9), (6, 9))):
        if not any(h["rows"] == rows for h in four["matches"]):
            raise AssertionError("missing benchmark sector")
    return {"S4prime": four, "A4": three}


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))

"""Check the fixed-point triangle diagnostics of Section 3.2 in Q(sqrt(lambda)).

Use exact Laurent coefficients instead of numerical Cauchy sums and PSLQ.
This checks the single point in nmhv_ls_results.json, not generic pole orders.
"""
from itertools import product
import json
from pathlib import Path

import sympy as sp

from nmhv_ls_classification import make_6pt


def bracket(a, b):
    return a[0] * b[1] - a[1] * b[0]


def coefficients(las, lts, corners, helicities):
    momenta = [sp.Matrix(a) * sp.Matrix(b).T for a, b in zip(las, lts)]
    K, L, M = (momenta[i] + momenta[j] for i, j in corners)
    assert K + L + M == sp.zeros(2)
    S, T = K.det(), L.det()
    D = (M.det() - S - T) / 2
    lam = 4 * (D**2 - S*T)
    field = sp.QQ.algebraic_field(sp.sqrt(lam))
    root = field.unit
    assert root**2 == field.convert(lam)
    ring = field.poly_ring("v")
    v = ring.gens[0]  # v = 1/t
    s, t, d = map(field.convert, (S, T, D))
    external = [[ring.convert(x) for x in la] for la in las]

    def branch(sign):
        gamma = d + sign * root / 2

        # Null projections K^b and L^b of the two massive momenta.
        def flat(A, B, a2):
            scale = 1 - s*t / gamma**2
            p = [(field.convert(x) - a2 * field.convert(y) / gamma) / scale
                 for x, y in zip(A, B)]
            assert p[0] and p[0]*p[3] == p[1]*p[2]
            return (field.one, p[2] / p[0]), (p[0], p[1])

        a, at = flat(K, L, s)
        b, bt = flat(L, K, t)
        assert bracket(a, b) * bracket(at, bt) == gamma
        alpha = (s*t - gamma*(2*d + t)) / (s*t - gamma**2)
        beta = s * (2*d + t - gamma) / (s*t - gamma**2)
        alphas = (alpha, alpha - 1, alpha - 1 - t / gamma)
        betas = (beta, beta - s / gamma, beta - s / gamma - 1)
        # l_i = (a + v beta_i b)(alpha_i at + bt/v)^T.
        # The equal products give l0 - l1 = K and l1 - l2 = L.
        assert all(x*y == alpha*beta for x, y in zip(alphas, betas))
        ell = [tuple(v*(y*b[j]) + a[j] for j in (0, 1)) for y in betas]

        # Each four-point tree has a Parke-Taylor denominator with one
        # power of v from <ell_{i+1} ell_i>. The total is v^3 D(v).
        vertices = [(ell[k], external[i], external[j], ell[(k+1) % 3])
                    for k, (i, j) in enumerate(corners)]
        den = ring.one
        for vertex in vertices:
            for i in range(4):
                den *= bracket(vertex[i], vertex[(i+1) % 4])
        assert not any(den.get((i,), field.zero) for i in range(3))
        Dv = [den.get((k,), field.zero) for k in range(3, 7)]
        assert Dv[0]

        def constant(num):
            # The constant term at infinity is [v^3] num(v)/D(v).
            coeff = []
            for k in range(4):
                c = num.get((k,), field.zero)
                for j in range(1, k+1):
                    c -= Dv[j] * coeff[k-j]
                coeff.append(c / Dv[0])
            return coeff[3]

        gluon = ring.zero
        for h in product((-1, 1), repeat=3):
            term = ring.one
            for k, (i, j) in enumerate(corners):
                signs = (-h[k], helicities[i], helicities[j], h[(k+1) % 3])
                if sum(signs):
                    term = ring.zero
                    break
                minus = [leg for leg, sign in zip(vertices[k], signs) if sign < 0]
                term *= bracket(*minus)**4
            gluon += term
        if any(helicities[i] == helicities[j] for i, j in corners):
            return constant(gluon), field.zero, field.zero

        # For a mixed external pair at each corner, form the products of
        # the brackets of its negative gluon with either internal spinor.
        X = Y = ring.one
        for k, (i, j) in enumerate(corners):
            neg = external[i if helicities[i] < 0 else j]
            X *= bracket(ell[k], neg)
            Y *= bracket(ell[(k+1) % 3], neg)
        assert gluon == X**4 + Y**4
        quark = X**3 * Y + Y**3 * X
        scalar = X**2 * Y**2
        assert constant(gluon - 4*quark + 6*scalar) == field.zero
        return tuple(map(constant, (gluon, quark, scalar)))

    pairs = list(zip(branch(1), branch(-1)))
    averages = [field.to_sympy(-(x+y) / 2) for x, y in pairs]
    differences = [field.to_sympy((x-y) * root) for x, y in pairs]
    assert all(c.is_Rational for c in averages + differences)
    return lam, averages, differences


def main():
    las, lts = make_6pt(3)
    filename = Path(__file__).with_name("nmhv_ls_results.json")
    rows = json.loads(filename.read_text())["three_mass_triangles_forde"]
    triangles = {"r1": ((0, 1), (2, 3), (4, 5)), "r2": ((1, 2), (3, 4), (5, 0))}
    checked = 0
    for key, row in rows.items():
        pattern, label, _ = key.split("_")
        helicities = tuple(1 if h == "+" else -1 for h in pattern)
        lam, c3, diff = coefficients(las, lts, triangles[label], helicities)
        assert lam == row["lambda"] and any(c3) == row["nonzero"]
        prime = max(sp.factorint(lam))
        for k, species in enumerate(("gluon", "quark", "scalar")):
            measured = row["abs_" + species[0]]
            if c3[k]:
                assert float(abs(c3[k])) == measured  # JSON precision
            else:
                assert measured < 1e-130
            if row["nonzero"]:
                checked += 1
                tests = row["algebraicity"][species]
                for name, value in (("c3_rational", c3[k]), ("diff_times_r_rational", diff[k])):
                    assert tests[name]["pslq_p"] == 0
                    assert len(str(value.q)) == tests[name]["den_digits"]
                    assert sp.multiplicity(prime, value.q) == tests[name]["v_pmax_den"]
    assert len(rows) == 12 and checked == 9
    print("Exact seed-3 triangle magnitudes and all nine denominator checks passed.")


if __name__ == "__main__":
    main()

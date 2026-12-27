#!/usr/bin/env python3
"""Exact checks for PC-007460, section 4.3. Run with python3 -B verify_family_b.py.

The gradients and Hessian ideals are formed on the three-variable LG cover,
with the Liouville coupling held fixed. No numerical root finding is used.
SymPy operates over QQ(a) for generic Jacobian relations and over QQ for
the independent critical-point counts. This file has no local imports.
"""

from itertools import product
import json
import math

import sympy as sp

U = sp.symbols("u1 u2 u3")
a, mu = sp.symbols("a mu")
# N: (UV exponents of u1,u2,u3, zero-based index of the twisted variable)
MODELS = {3: ((3, 3, 3), 2), 4: ((4, 4, 2), 1), 6: ((6, 3, 2), 0)}


def gradients(W):
    return [sp.diff(W, u) for u in U]


def basis(polynomials):
    return sp.groebner(polynomials, *U, order="grevlex", domain=sp.QQ)


def length(G):
    """Dimension of a finite polynomial quotient by counting standard monomials."""
    if G.contains(sp.Integer(1)):
        return 0
    assert G.is_zero_dimensional
    lead = [p.LM(order=G.order).exponents for p in G.polys]
    # One pure power for each variable bounds every standard monomial.
    limits = [min(e[j] for e in lead if e[j] and e[j] == sum(e)) for j in range(3)]
    return sum(
        not any(all(i >= j for i, j in zip(e, m)) for m in lead)
        for e in product(*(range(b) for b in limits))
    )


def critical_scheme(W, t):
    """Count the origin with multiplicity, and certify simplicity elsewhere.

    A D-dimensional finite algebra splits into local factors over C. Imposing
    t**D=0 retains precisely the factors supported on t=0, without truncation.
    Reduction of the other D-th powers certifies this support is only 0.
    A second ideal with det(Hess W) added tests degeneracy independently.
    """
    grad = gradients(W)
    D = length(basis(grad))
    assert D and all(g.subs(dict.fromkeys(U, 0)) == 0 for g in grad)
    origin = basis(grad + [t**D])
    assert all(origin.contains(u**D) for u in U)
    local = length(origin)
    det = sp.expand(sp.hessian(W, U).det())
    degenerate = basis(grad + [det])
    # If the ideal is the unit ideal, every critical point is simple.
    all_simple = degenerate.contains(sp.Integer(1))
    assert all_simple == (local == 1)
    assert all_simple or all(degenerate.contains(u**D) for u in U)
    assert bool(det.subs(dict.fromkeys(U, 0))) == all_simple
    return {
        "total_multiplicity": D,
        "origin_multiplicity": local,
        "simple_points_away_from_origin": D - local,
        "simple_points_total": D - local + int(all_simple),
        "gradient_and_Hessian_det_generate_unit_ideal": all_simple,
    }


def leading_classes(n, ds, j, W0):
    """Enumerate monomials of degree n-1 invariant after dressing by mu.

    Weights are in integer units of 1/n. H fixes the product u1*u2*u3.
    In Family B, mu transforms like t = U[j]. Degree n-1 plus that unit
    of mu also makes the dressed monomial odd under the proposed GSO.
    """
    weights = [n // d for d in ds]
    H = [k for k in product(*(range(d) for d in ds))
         if sum(i * w for i, w in zip(k, weights)) % n == 0]
    J = sp.groebner(gradients(W0), *U, order="grevlex", domain=sp.QQ.frac_field(a))
    M = U[j]**(n-1)
    reference = J.reduce(M)[1]
    assert reference != 0 and J.reduce(U[j]**(n-2))[1] != 0
    ratios, relations = {}, []
    for e in product(*(range(d) for d in ds)):
        degree = sum(i*w for i, w in zip(e, weights))
        def has_character(divisor=None):
            # The phase of a derivative cancels that of its variable.
            for k in H:
                phase = sum(i*w*h for i, w, h in zip(e, weights, k)) + k[j]
                if divisor is not None:
                    phase -= weights[divisor]*k[divisor]
                if phase % n:
                    return False
            return True

        monomial = math.prod(u**i for u, i in zip(U, e))
        for index, weight in enumerate(weights):
            if degree == weight-1 and has_character(index):
                relations.append(sp.expand(monomial*sp.diff(W0, U[index])))
        if degree != n-1 or not has_character():
            continue
        ratio = sp.cancel(J.reduce(monomial)[1] / reference)
        assert ratio != 0 and ratio.free_symbols <= {a}
        assert J.reduce(monomial-ratio*M)[1] == 0
        ratios[monomial] = ratio
    assert ratios[M] == 1 and len(ratios) == n-1
    matrix = sp.Matrix([[sp.Poly(f, *U).coeff_monomial(b) for b in ratios] for f in relations])
    assert len(relations) == matrix.rank() == len(ratios)-1
    assert (matrix*sp.Matrix(list(ratios.values()))).applyfunc(sp.cancel).is_zero_matrix
    return {str(b): str(c) for b, c in ratios.items()}, [str(f) for f in relations]


def cubic_certificate():
    """N=3. Independent elimination for the alternative at mu=1."""
    x, y, z = U
    W = x**3 + y**3 + z**3 + a*x*y*z + z**2/2 - a*x*y/6
    gx, gy, gz = gradients(W)
    assert sp.expand(x*gx - y*gy - 3*(x**3-y**3)) == 0
    s = z - sp.Rational(1, 6)
    P = 3*z**2 + z + a**3*s**2/9
    H = sp.hessian(W, U)
    # For each cube root rho of unity, y=rho*x and x=-a*rho*s/3.
    rho = sp.Symbol("rho")
    xy = {x: -a*rho*s/3, y: -a*rho**2*s/3}
    for expr in (gx, gy, gz-P, H.det()-3*a**2*s**2*sp.diff(P, z)):
        assert sp.rem(sp.expand(expr.subs(xy)), rho**3-1, rho) == 0
    assert sp.expand(gz.subs({x: 0, y: 0}) - z*(3*z+1)) == 0
    for z0 in [0, -sp.Rational(1, 3)]:
        assert H.det().subs({x: 0, y: 0, z: z0}) != 0
    assert P.subs(z, sp.Rational(1, 6)) == sp.Rational(1, 4)
    disc = sp.factor(sp.discriminant(P, z))
    assert sp.expand(disc - (1-a**3/9)) == 0
    # Read off the two triples of points x=rho*b, y=rho**2*b for a=2.
    triples = []
    for z0 in sorted(sp.roots(P.subs(a, 2), z)):
        b = (-2*s/3).subs(z, z0)
        det = (3*a**2*s**2*sp.diff(P, z)).subs({a: 2, z: z0})
        assert b != 0 and det != 0
        triples.append({"b": str(b), "z": str(z0), "Hessian_det": str(det)})
    assert len(triples) == 2
    return {
        "off_axis_polynomial": str(P),
        "a_equals_2_off_axis_triples": triples,
        "discriminant": str(sp.expand(disc)),
        "discriminant_at_a": {str(A): str(disc.subs(a, A)) for A in (1, 2)},
    }


def reduced_certificate(n, p, q, value):
    """Independent one-variable check of all off-axis points (see report.md).

    After eliminating w, the ell nonzero solutions for v satisfy
    v**ell = K * (t-c)**q. The reduced transverse contribution is
    delta * (t-c)**n where c=1/(2*n) in the alternative, 0 when tuned.
    """
    ell = (p-1)*(q-1) - 1
    assert ell > 0 and p % ell == 0 and p*q == n*ell
    K = sp.Rational((-1)**q * value**q, q*p**(q-1))
    delta = -sp.Rational(p, n) * K**(p//ell)
    c = sp.Rational(1, 2*n)
    t, z = sp.symbols("t z")
    reduced = t**n + t**(n-1)/2 + delta*(t-c)**n
    derivative = sp.diff(reduced, t)
    assert derivative.subs(t, c) != 0
    P = z**(n-2) * (n*z - (n-1)) + delta
    assert sp.cancel(derivative/(n*(t-c)**(n-1)) - P.subs(z, t/(t-c))) == 0
    assert P.subs(z, 0) != 0 and P.subs(z, 1) != 0
    gcd = sp.gcd(P, sp.diff(P, z))
    assert gcd == 1
    return {"nonzero_pairs_per_root": ell, "delta": str(delta),
            "alternative_reduced_equation": str(P), "gcd_with_derivative": str(gcd)}


def verify():
    checks = {"N3_elimination": cubic_certificate()}
    for n, (ds, j) in MODELS.items():
        t = U[j]
        v, w = [u for u in U if u != t]
        W0 = sum(u**d for u, d in zip(U, ds)) + a*math.prod(U)
        M = t**(n-1)
        A = M/2 - a*v*w/(2*n)
        assert sp.expand(A-M+sp.diff(W0, t)/(2*n)) == 0
        Wt, Wa = W0 + mu*M, W0 + mu*A
        delta = sp.expand(Wt.subs(t, t-mu/(2*n)) - Wa)
        assert delta.coeff(mu, 0) == delta.coeff(mu, 1) == 0
        assert delta.coeff(mu, 2) == -sp.Rational(3*(n-1), 8*n)*t**(n-2)
        # Restoring all the translation terms moves the tuned singularity.
        # The alternative without them is not even stationary at that point.
        shifted = {t: mu/(2*n), v: 0, w: 0}
        assert all(sp.expand(g.subs(shifted)) == 0 for g in gradients(Wa+delta))
        assert sp.hessian(Wa+delta, U).subs(shifted).det() == 0
        assert sp.cancel(sp.diff(Wa, t).subs(shifted)/mu**(n-1)) > 0
        # Nonzero mu can be scaled to 1 by u_i -> mu**(n/d_i) u_i.
        scale = {u: u*mu**(n//d) for u, d in zip(U, ds)}
        for W in (Wt, Wa):
            assert sp.expand(W.subs(scale) - mu**n*W.subs(mu, 1)) == 0

        # The second-order term has winding -2/n. Check its undressed
        # weight and the Liouville contribution symbolically for k > 0.
        k = sp.Symbol("k", positive=True)
        h_bare = sp.Rational(n-2, 2*n) + k/n**2
        assert sp.simplify(h_bare - sp.Rational(1, 2) - (k-n)/n**2) == 0
        s = 2*sp.sqrt(k)/n
        h_dressing = s/(2*sp.sqrt(k)) - s**2/4
        assert sp.simplify(h_bare + h_dressing) == sp.Rational(1, 2)

        ir_ds = list(ds)
        ir_ds[j] -= 1
        c_hat = sum(1-sp.Rational(2, d) for d in ir_ds)
        cross_weight = sum(sp.Rational(1, d) for d in ir_ds)
        assert cross_weight > 1 and c_hat == 1-sp.Rational(2, n*(n-1))

        # The alternative has two locally massive directions for a*mu != 0.
        # The critical section v=w=0 is unique near the origin by the
        # implicit function theorem. Read off the remaining power of t.
        block = sp.hessian(Wa, (v, w)).subs(dict.fromkeys(U, 0))
        assert block.det() == -(a*mu/(2*n))**2
        axis = {v: 0, w: 0}
        assert all(sp.diff(Wa, x).subs(axis) == 0 for x in (v, w))
        effective = Wa.subs(axis)
        assert effective == t**n + mu*t**(n-1)/2
        power = min(e for (e,) in sp.Poly(effective, t).monoms())
        alt_c_hat = 1-sp.Rational(2, power)
        assert power == n-1 and alt_c_hat < c_hat

        ratios, relations = leading_classes(n, ds, j, W0)
        record = {
            "twisted_variable": str(t),
            "UV_ratios_to_leading_class": ratios,
            "UV_relations": relations,
            "translated_tuned_minus_alternative": str(delta),
            "second_order_h_undressed": str(h_bare),
            "second_order_h_dressing": str(h_dressing),
            "tuned_origin_c_hat": str(c_hat),
            "tuned_xyz_weight": str(cross_weight),
            "alternative_origin_transverse_Hessian_det": str(block.det()),
            "alternative_origin_effective_W": str(effective),
            "alternative_origin_c_hat": str(alt_c_hat),
            "mu": 1,
            "by_a": {},
        }
        for value in (1, 2):
            point = {a: value, mu: 1}
            J0 = basis(gradients(W0.subs(point)))
            D = length(J0)
            assert D == math.prod(d-1 for d in ds)
            assert not J0.contains(M) and J0.contains((A-M).subs(point))
            tuned = critical_scheme(Wt.subs(point), t)
            alt = critical_scheme(Wa.subs(point), t)
            assert tuned["total_multiplicity"] == alt["total_multiplicity"] == D
            assert tuned["origin_multiplicity"] == math.prod(d-1 for d in ir_ds)
            assert alt["origin_multiplicity"] == power-1
            p, q = [d for i, d in enumerate(ds) if i != j]
            certificate = reduced_certificate(n, p, q, value)
            ell = certificate["nonzero_pairs_per_root"]
            assert tuned["simple_points_away_from_origin"] == 1 + ell
            assert alt["simple_points_away_from_origin"] == 1 + ell*(n-1)
            record["by_a"][str(value)] = {
                "tuned": tuned, "alternative": alt, "elimination": certificate,
            }
        checks[f"N{n}"] = record
    return checks


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))

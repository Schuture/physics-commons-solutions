"""Additional checks of the normalization and contour rows.

The proof of the order-four inequality uses fixed_ratio_certificate.py.
This script tests the input moments against explicit string residues and
compares the derived polynomials to the existing numerical row generator.
The floating computations here are consistency checks only.
"""
from pathlib import Path
import json
import math

import numpy as np
import sympy as sp

import fixed_ratio_certificate as cert
from coupled_bootstrap_numerics import build_fwd, hh_moment, invert_so_n, reduced_double_trace
from verify_certificates import hh_moment_direct


def heterotic_partial_sums(cutoffs=(16, 64, 256, 1024, 4096, 16384)):
    """Sum s- and crossed-channel residues without using any SO(N) projectors.

    At s=n write R_n(u)=prod_{j<n}(1+u/j)^2/n^2. Its first two
    derivatives come directly from the harmonic sums. The factors n^(-k-1)
    include the 1/n from the heavy measure. Both traces are divided by Y=8.
    """
    end = max(cutoffs)
    n = np.arange(1, end+1, dtype=np.longdouble)
    h1 = np.r_[0, np.cumsum(1/n[:-1])]
    h2 = np.r_[0, np.cumsum(1/n[:-1]**2)]
    R = np.array([1/n**2, 2*h1/n**2, (2*h1**2-h2)/n**2])
    zero = np.zeros_like(n)
    one = np.ones_like(n)

    # Each triple represents a series through u^2.
    def mul(f, g):
        return np.array([f[0]*g[0], f[1]*g[0]+f[0]*g[1],
                         f[2]*g[0]+f[1]*g[1]+f[0]*g[2]])

    # Minus residues of M^(1) and M^(2) in the order (st, su, tu).
    single = (mul([zero, -8*one, zero], R),
              mul([8*n, 8*one, zero], R),
              mul([-8*n, zero, zero], R))
    # At n=1 the apparent u/(1+t) singularity cancels to a constant.
    d = np.maximum(n-1, 1)
    # For n>1 expand 2*n*u/(n-1+u), including the minus on u^2.
    double_su = mul([zero, 2*n/d, -2*n/d**2], R)
    double_su[:, 0] = [2, 0, 0]
    double = (mul([2*n**2, 2*n*(1-n), 2*n*(n-1)], R),
              double_su, mul([zero, 2*n/(1+n), 2/(1+n)], R))

    regular = cert.regular_parts()
    zetas = {cert.Z3: sp.zeta(3), cert.Z5: sp.zeta(5)}
    sums, targets, weights = [], [], []
    for family, k, r, single_weight, double_weight in cert.WEIGHTS:
        cross = (-1)**k * np.array([one, -(k+1)/n, (k+1)*(k+2)/(2*n**2)])
        for i, (st, su, tu) in enumerate([single, double]):
            heavy = su+mul(tu, cross) if family == "U" else st+mul(st, cross)
            sums.append(np.cumsum(heavy[r]/(8*n**(k+1))))
            # Correct heterotic input is H/Y=1/4 for the double trace.
            target = regular[family, i].coeff_monomial((k, r)).subs(zetas)
            targets.append(np.longdouble(str(sp.N(target/(1 if i == 0 else 4), 24))))
        weights.extend((single_weight, double_weight))

    target = np.array(targets)
    answer = {"normalization": "SO(32) heterotic, Y=8, H=2, both sides divided by Y",
              "moments": len(target), "combined_IR": float(target @ weights),
              "partial_sums": []}
    for cutoff in cutoffs:
        values = np.array(sums)[:, cutoff-1]
        error = values-target
        answer["partial_sums"].append({
            "levels": cutoff,
            "max_abs_moment_error": float(max(abs(error))),
            "combined_UV": float(values @ weights),
            "abs_combined_error": float(abs(error @ weights)),
        })
    if max(abs(error)) >= 1e-4 or abs(error @ weights) >= 0.01:
        raise ValueError("String moment normalization check failed")
    return answer


def match_numeric_gluon_rows():
    """Compare the exact certificate to the float kernels of the SDP suite."""
    inv = invert_so_n(32)
    polys = cert.uv_polynomials(cert.WEIGHTS)
    count = 0
    worst = 0.0
    for n in [sp.Integer(1), sp.Rational(5, 4), sp.Integer(2), sp.Integer(7), sp.Integer(50)]:
        for j in [0, 1, 2, 3, 4, 5, 6, 7, 10, 17, 64, 65]:
            fs, ft, total = build_fwd(float(n), j, 4, 4, D=10)
            for i in (range(4) if j % 2 == 0 else range(4, 6)):
                terms = []
                for family, k, r, a, b in cert.WEIGHTS:
                    for trace, weight in [("m1", a), ("m2", b)]:
                        if family == "U":
                            u = inv[trace+"_su"][i]*fs[k, r]
                            t = (-1)**j * inv[trace+"_tu"][i]*ft[k, r]
                            terms.append(weight*(u+t))
                        else:
                            terms.append(weight*inv[trace+"_st"][i]*total[k, r])
                exact = polys[i].eval(n-1).subs(cert.L, j*(j+7))/n**4
                scale = max(1.0, sum(abs(w) for w in terms))
                worst = max(worst, abs(float(exact)-math.fsum(terms))/scale)
                count += 1
    if worst >= 1e-12:
        raise ValueError("Gluon row mismatch")
    return {"evaluations": count, "max_error_scaled_by_abs_terms": float(worst)}


def check_reduced_color():
    """Compare the three-channel rows to the corresponding full inverse.

    A unit in the common even channel places a unit in each of 2,3,4.
    A unit in the common odd channel places a unit in each of 5,6.
    The odd m2_su coefficient must have the opposite sign to m2_st.
    """
    groups = {0: [0], 1: [1, 2, 3], 4: [4, 5]}
    names = ["m1_st", "m1_su", "m1_tu", "m2_st", "m2_su", "m2_tu"]
    out = {}
    for n in [4, 32]:
        inv = invert_so_n(n)
        rows = np.array([inv[name] for name in names])
        error = 0.0
        reduced = reduced_double_trace(n)
        for row, group in groups.items():
            exact_restriction = rows[:, group].sum(axis=1)
            used = np.array([0, 0, 0, *reduced[row]])
            error = max(error, max(abs(exact_restriction-used)))
        if error > 1e-14 or reduced[4] != (0.5, -0.5, 0.0):
            raise ValueError("Odd/even double-trace reduction mismatch")
        out[str(n)] = {"full_to_reduced_max_abs_error": float(error),
                       "odd_m2_st_su_tu": list(reduced[4])}
    return out


def check_gravity_rows():
    """Test the optimized and resampled hh moments against the contour.

    Form the exact normalized Gegenbauer polynomial, and take the series
    of Eq. (24) of arXiv:2606.09980v1 before substituting the sampled mass.
    """
    y = sp.Symbol("y")
    max_r = 3
    worst = count = 0
    for j in [0, 2, 4, 12]:
        p = sp.gegenbauer(j, sp.Rational(7, 2), 1+2*y)
        p = p / p.subs(y, 0)
        for k in [2, 4, 6]:
            kernel = (2+y)*p / (1+y)**(1+k//2)
            c = sp.series(kernel, y, 0, max_r+1).removeO().expand()
            for mass in [1, 2, sp.Rational(7, 3), 10]:
                z = float(mass)
                pj = build_fwd(z, j, k, max_r, D=10)[0][0]
                for r in range(max_r+1):
                    ref = float(c.coeff(y, r)/mass**(k+r))
                    for got in (hh_moment(z, k, r, pj), hh_moment_direct(z, j, 10, k, r)):
                        worst = max(worst, abs(got-ref)/max(1.0, abs(ref)))
                        count += 1
    if worst >= 1e-12:
        raise ValueError("Gravity row mismatch")
    return {"evaluations": count, "max_error_scaled_by_max_1_abs_ref": float(worst),
            "k2_r0_m2_2": hh_moment(2, 2, 0, [1.0])}


if __name__ == "__main__":
    out = {"heterotic_moments": heterotic_partial_sums(),
           "four_gluon_weights": match_numeric_gluon_rows(),
           "reduced_color": check_reduced_color(),
           "gravity_weights": check_gravity_rows()}
    path = Path(__file__).resolve().with_suffix(".json")
    path.write_text(json.dumps(out, indent=2)+"\n", encoding="utf-8")
    print(path.name)
    print(json.dumps(out, indent=2))

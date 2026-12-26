"""Rational bounds on the selected mass phases for PC-002360.

This calculation uses only the Python standard library. It is conditional
on the working vacuum and cutoff lying in the stated intervals. audit.py
checks those inputs by an independent high-precision computation.
"""

from fractions import Fraction as F
import json
from pathlib import Path


def multiply(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def inverse3(a):
    """Exact rational inverse via signed minors. Check by multiplication."""

    def cofactor(i, j):
        r, s = [k for k in range(3) if k != i]
        t, u = [k for k in range(3) if k != j]
        return (-1) ** (i + j) * (a[r][t] * a[s][u] - a[r][u] * a[s][t])

    det = sum(a[0][k] * cofactor(0, k) for k in range(3))
    assert det > 0
    inv = [[cofactor(j, i) / det for j in range(3)] for i in range(3)]
    assert multiply(a, inv) == [[int(i == j) for j in range(3)] for i in range(3)]
    return inv


def check_inputs(e1, e2, r, cutoff, vphi):
    """Check the external numerical hypotheses when called from the audit."""
    assert 414 * 10**7 < abs(e1) < 415 * 10**7
    assert 377 * 10**7 < abs(e2) < 378 * 10**7
    assert (e1.conjugate() * e2).imag > 155 * 10**17
    assert 196 * 10**6 < r < 197 * 10**6
    assert 877 * 10**14 < cutoff < 878 * 10**14
    assert 123 < vphi < 124


def rational_bounds():
    fit = json.loads(Path(__file__).with_name("fit_input.json").read_text(), parse_float=F)
    u, d = fit["m_u"], fit["m_d"]
    ud = [[x + y for x, y in zip(ui, di)] for ui, di in zip(u, d)]
    iu, idn, isum = map(inverse3, (u, d, ud))
    # A lower bound on the positive linear phase of c^{11}_{12}=1 alone.
    k11 = iu[0][0] + idn[0][0] + 4 * isum[0][0]
    assert k11 > 0
    first = F(123 * 155 * 10**17, (878 * 10**14) ** 2) * k11
    # Upper bounds on absolute perturbations in a box of half-width 5.6.
    C, ymin = F(28, 5), F(1, 10**4)
    etas = [415 * 10**7, 378 * 10**7]
    rmin, rmax, Lmin = 196 * 10**6, 197 * 10**6, 877 * 10**14
    y = C * sum(etas) ** 2 / Lmin**2
    a = C * sum(etas) * rmax / Lmin**2
    perturbation = [[y, y, y, a]] * 3 + [[0, 0, 0, y / ymin]]
    brow = [(abs(f) * etas[0] + abs(g) * etas[1]) / (ymin * rmin) for f, g in zip(fit["f1"], fit["f2"])]
    bounds = []
    maximum_norm = 0
    for real_inv, factor in ((iu, 1), (idn, 1), (isum, 2), (isum, 2)):
        # Inverse after dividing the first three rows by V_s and the
        # last by M_D. The 3x3 submatrix is bounded before multiplication.
        R = [[124 * factor * abs(t) for t in row] for row in real_inv]
        inv_abs = [row + [0] for row in R] + [multiply([brow], R)[0] + [1]]
        A = multiply(inv_abs, perturbation)
        norm = max(map(sum, A))
        assert norm < 1
        maximum_norm = max(maximum_norm, norm)
        tr2 = sum(A[i][j] * A[j][i] for i in range(4) for j in range(4))
        bounds.append(tr2 / 2 + F(4, 3) * norm**3 / (1 - norm))
    # E has four identical one-dimensional determinants, y_E = 1.
    assert y < 1
    remainder = sum(bounds) + 2 * y**2 / (1 - y)
    # The inequalities are checked on fractions, before decimal display.
    assert maximum_norm < F("3.36e-8")
    assert remainder < F("1.84e-17")
    assert first - remainder > F("3.45e-10")

    # Vary c12^11, c21^11 independently and condition on all other
    # inputs. The centered interval maximizes the mass of a triangular
    # distribution. Enlarge it by the uniform nonlinear remainder.
    def probability_bound(half_width):
        x = (F("1e-10") + remainder) / (2 * half_width * first)
        assert 0 < x < 1
        return x * (2 - x)

    assert probability_bound(C) < F("0.0511")
    assert probability_bound(1) < F("0.269")
    # Kinematic check of the five old labels, where 1e9 <= ||eta|| <= 1e10.
    # At c12=-c21=C the 11 entry of delta Y is i times a positive number.
    # Hence the determinant phase is the sum of four real arctangents.
    # Bound their linear terms below, then subtract the absolute cubic
    # remainders using 2 |Im(e1* e2)| <= ||eta||^2.
    first_old = 2 * C * first * 10**18 / sum(t * t for t in etas)
    old_factors = [iu[0][0], idn[0][0]] + [2 * isum[0][0]] * 2
    changes = [C * 10**20 * 124 * abs(t) / Lmin**2 for t in old_factors]
    assert sum(changes) < F("1e-6")  # no wrapping
    lower_old = first_old - sum(x**3 for x in changes) / 3
    assert lower_old > F("1.22e-10")
    return dict(
        max_row_sum_bound=float(maximum_norm),
        mass_log_remainder_upper=float(remainder),
        single_unit_phase_lower=float(first - remainder),
        old_labels_pair_phase_lower=float(lower_old),
        conditional_pass_upper_C_5p6=float(probability_bound(C)),
        conditional_pass_upper_C_1=float(probability_bound(1)),
    )


if __name__ == "__main__":
    print(json.dumps(rational_bounds(), indent=2))

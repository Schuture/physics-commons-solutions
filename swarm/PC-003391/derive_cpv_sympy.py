#!/usr/bin/env python3
"""Exact local checks for PC-003391. Run with Python and SymPy.

The sign convention is U star V = U V + i/2 (U_z V_p - U_p V_z
- U_t V_E + U_E V_t) + ... . The upper right mass in Q is -m exp(-i theta).
No kinematic or thermodynamic fit is involved. See solution.md.
"""

from __future__ import annotations

import argparse
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

import sympy as sp

IMAG = sp.I
ONE = sp.eye(2)
S1 = sp.Matrix([[0, 1], [1, 0]])
S2 = sp.Matrix([[0, -IMAG], [IMAG, 0]])
S3 = sp.diag(1, -1)


def zero(x):
    """Check a polynomial after clearing denominators, including both complex parts."""
    residual = sp.expand(sp.fraction(sp.together(x))[0])
    if residual != 0:
        raise AssertionError(residual)
    return 0


def zeros(M):
    for value in M:
        zero(value)
    return 0


def emt_shift():
    """HTML Eqs. (80)-(83),(112) in arXiv:2607.28321 and the reference split."""
    a, b, c, d, P, B = sp.symbols("Ap0 Ams Aps Am0 P B")
    m, mp, theta, tp = sp.symbols("m mprime theta theta_prime", real=True)
    R, J = m * sp.cos(theta), m * sp.sin(theta)
    Rp = mp * sp.cos(theta) - m * tp * sp.sin(theta)
    Jp = mp * sp.sin(theta) + m * tp * sp.cos(theta)
    result = {}
    for s in (-1, 1):
        K0, Kz, Kzp = a - s * b, s * c - d, s * P - B
        XL = (a + d) - s * (c + b)
        XR = (a - d) + s * (c - b)
        # a_1s = a_2s = 0 and d_p m_R = d_p m_I = 0
        shift112 = -sp.trigsimp(Jp * (-R * Kzp) - Rp * (-J * Kzp)) / K0
        shift = m**2 * tp * (s * P - B) / (a - s * b)
        ref = s * P / a
        even = (b * P - a * B) / (a**2 - b**2)
        odd = s * (b**2 * P / a - b * B) / (a**2 - b**2)
        block = K0 * ONE - R * S1 - J * S2 - Kz * S3
        # Moving gamma^0 to the other end conjugates a fixed-spin block by
        # sigma^1. Both J (imaginary mass) and Kz then change sign.
        converted = K0 * ONE - R * S1 + J * S2 + Kz * S3
        shift_converted = sp.trigsimp((R * (-Jp) - (-J) * Rp) * (-Kzp)) / K0
        result[str(s)] = {
            "K0_minus_Kz": zero(K0 - Kz - XL),
            "K0_plus_Kz": zero(K0 + Kz - XR),
            "determinant": zero(K0**2 - Kz**2 - XL * XR),
            "Eq112_residual": zero(shift112 - shift),
            "basis_exchange": zeros(S1 * block * S1 - converted),
            "basis_shift_residual": zero(shift_converted - shift112),
            "decomposition_residual": zero(shift112 - m**2 * tp * (ref + even + odd)),
            "equal_chiralities_residual": zero(shift.subs({b: 0, B: 0}) - m**2 * tp * ref),
        }
    return result


def inverse_polynomials():
    """General local derivatives through order two in a steady spin block.

    Set the local phase value to zero by a CONSTANT rephasing. Keep both
    phase derivatives free. The other diagonal values and derivatives need
    not be real. Scale the expressions by powers of det(Q) to avoid divisions.
    """
    ell, r, m, mz, mzz, t, tt = sp.symbols("ell r m m_z m_zz theta_z theta_zz")
    lz, rz, lp, rp, lzp, rzp = sp.symbols("lz rz lp rp lzp rzp")
    lzz, rzz, lpp, rpp = sp.symbols("lzz rzz lpp rpp")
    D = ell * r - m * m
    N = sp.Matrix([[r, m], [m, ell]])  # G_0 times D
    Q = sp.Matrix([[ell, -m], [-m, r]])
    zeros(Q * N - D * ONE)
    qz = sp.diag(lz, rz) - mz * S1 - m * t * S2
    qp = sp.diag(lp, rp)
    qzz = sp.diag(lzz, rzz) - (mzz - m * t**2) * S1 - (2 * mz * t + m * tt) * S2
    qzp, qpp = sp.diag(lzp, rzp), sp.diag(lpp, rpp)
    # First derivatives of G_0 times D^2 and second derivatives times D^3.
    gz, gp = -N * qz * N, -N * qp * N

    def d2(u, v, uv):
        return (N * (u * N * v + v * N * u - D * uv) * N).applyfunc(sp.expand)

    gzz = d2(qz, qz, qzz)
    gzp = d2(qz, qp, qzp)
    gpp = d2(qp, qp, qpp)
    C = (qz * gp - qp * gz).applyfunc(sp.expand)
    g1 = (-IMAG * N * C / 2).applyfunc(sp.expand)  # G_1 times D^3

    def d1(gu, qzu, qpu, gpu, gzu):
        return (-IMAG * (gu * C + N * (D * (qzu * gp - qpu * gz) + qz * gpu - qp * gzu)) / 2).applyfunc(
            sp.expand
        )

    g1z = d1(gz, qzz, qzp, gzp, gzz)
    g1p = d1(gp, qzp, qpp, gpp, gzp)
    # G_2 times D^5 from Eq. (4).
    g2 = (
        -N * (IMAG * (qz * g1p - qp * g1z) / 2 - D * (qzz * gpp - 2 * qzp * gzp + qpp * gzz) / 8)
    ).applyfunc(sp.expand)
    reverse = {t: -t, tt: -tt}

    def tr(matrix):
        return sp.trace(matrix) / 2

    checks = {
        "G1_identity": zero(tr(g1) + D * m**2 * t * (rp - lp) / 2),
        "G1_sigma3": zero(tr(S3 * g1) + D * m**2 * t * (rp + lp) / 2),
        "G1_transpose": zeros(g1.T + g1.xreplace(reverse)),
        "G2_transpose": zeros(g2.T - g2.xreplace(reverse)),
    }
    odd = (g2 - g2.xreplace(reverse)) / 2
    for tag, Pauli in (("identity", ONE), ("sigma1", S1), ("sigma3", S3)):
        checks["G2_odd_" + tag] = zero(tr(Pauli * odd))
    # Compact form in Sec. 2.2. Compare with the recursion before evaluating
    # any Taylor data. The powers of D cancel as a polynomial identity.
    U = D * (r * lpp + ell * rpp + 6 * lp * rp) - 2 * (r * lp + ell * rp) ** 2
    V = D * (lp * rzp + lzp * rp - lpp * rz - lz * rpp) + 2 * (r * lp - ell * rp) * (lp * rz - lz * rp)
    numerator = (m * tt + 2 * mz * t) * U + 16 * m**2 * mz * t * lp * rp + 2 * m * t * V
    checks["G2_odd_sigma2_residual"] = zero(8 * tr(S2 * odd) - D**2 * numerator)
    # Witness at z=p=0, ell=3-p, r=4+2p, m=1, theta=z^2/2.
    point = {ell: 3, r: 4, lp: -1, rp: 2, m: 1, tt: 1}
    coef = sp.expand(tr(S2 * odd)) / D**5
    point.update({v: 0 for v in coef.free_symbols if v not in point})
    witness = coef.xreplace(point)
    if witness != sp.Rational(-35, 2662):
        raise AssertionError(f"Unexpected sigma2 witness {witness}")
    checks["G2_odd_sigma2_witness"] = str(witness)
    checks["G2_odd_sigma2_expression"] = str(numerator / (8 * D**3))
    return checks


def current_identities():
    """Checks of the energy kernel and pole coefficient in Eqs. (12)-(14)."""
    L, R, G, H, m, t, ZL, ZR = sp.symbols("xL xR GammaL GammaR m theta_t ZL ZR", real=True)
    ell, r = L + 2 * IMAG * G, R + 2 * IMAG * H
    N = sp.Matrix([[r, m], [m, ell]])
    qt = -m * t * S2
    qE = sp.diag(*sp.symbols("dX_L dX_R"))
    D = ell * r - m**2
    rt = -IMAG * N * (qt * N * qE - qE * N * qt) * N / 2
    pole_slope = R * ZL + L * ZR
    pole_damping = G * R + H * L
    # The spatial expression includes a derivative of a spin projector.
    # Work in the helicity basis at a point. dX_R need not be diagonal.
    Lp, Lm, Rp, Rm, d00, d01, d10, d11 = sp.symbols("Lp Lm Rp Rm d00 d01 d10 d11")
    dXR = sp.Matrix([[d00, d01], [d10, d11]])
    dXL = sp.Matrix(2, 2, sp.symbols("w:4"))
    W = sp.diag(1 / (Lp * Rp - m**2), 1 / (Lm * Rm - m**2))
    G0 = sp.BlockMatrix([[sp.diag(Rp, Rm) * W, m * W], [m * W, sp.diag(Lp, Lm) * W]]).as_explicit()
    qz4 = sp.kronecker_product(qt, ONE)
    qp4 = sp.diag(dXL, dXR)
    X = (G0 * qz4 * G0).applyfunc(sp.cancel)
    G1 = IMAG * (X * qp4 * G0 - G0 * qp4 * X) / 2
    # Free real dispersions with small, positive, constant widths. Sum the
    # H' coefficient of (14) at E = +/-w and both h.  sgn(B) = sgn(E).
    w, k = sp.symbols("omega k", positive=True)
    free_sum = 0
    for sign, h in product((-1, 1), repeat=2):
        root = sign * w
        b = G * (root - h * k) + H * (root + h * k)
        free_sum += sign / (4 * w) * (H / b - 1 / (2 * root))
    mass_sq = w * w - k * k
    ning = (
        (H - G)
        * (2 * H * k**2 + (G + H) * mass_sq)
        / (2 * w**2 * (4 * G * H * k**2 + (G + H) ** 2 * mass_sq))
    )
    return {
        "time_projection": zero(rt[0, 0] - D * m * m * t * qE[1, 1]),
        "statistical_projection": zero((N * qt * N.H)[0, 0] + 4 * H * m * m * t),
        "spatial_spin_matrix": zeros(G1[:2, :2] + m * m * t * W * dXR * W),
        "Hprime_numerator": zero(
            H / pole_damping - ZR / pole_slope - R * (H * ZL - G * ZR) / (pole_damping * pole_slope)
        ),
        "Ning_4_14_free_slopes_Hprime": zero(free_sum - ning),
    }


# Independent truncated Wigner product. Keys are powers (epsilon, t, E, z, p)
# about a fixed point. Terms with (gradient order + Taylor degree) > 2
# cannot enter any requested coefficient, since each contraction removes
# exactly one derivative on each factor and raises the gradient order by one.
CENTER = (0, 0, 0, 0, 0)
FIRST = (1, 0, 0, 0, 0)
SECOND = (2, 0, 0, 0, 0)
T, E, Z, P = VARIABLES = sp.symbols("t E z p", real=True)
PAIRS = ((1, 2, -1), (2, 1, 1), (3, 4, 1), (4, 3, -1))


def jet(M):
    result = {}
    for i, j in product(range(2), repeat=2):
        for exps, coeff in sp.Poly(M[i, j], *VARIABLES).terms():
            if coeff and sum(exps) <= 2:
                key = (0,) + exps
                result.setdefault(key, sp.zeros(2))[i, j] = coeff
    return result


def simplify_jet(q):
    out = {}
    for k, m in q.items():
        mat = m.applyfunc(sp.expand)
        if mat != sp.zeros(2):
            out[k] = mat
    return out


def add(*terms):
    q = {}
    for sign, term in terms:
        for key, val in term.items():
            q[key] = q.get(key, sp.zeros(2)) + sign * val
    return simplify_jet(q)


@lru_cache(None)
def contractions(a, b):
    """Each derivative acts on its own monomial, with the full 1/j! factor."""
    coefficients = {}
    for j in range(3 - a[0] - b[0]):
        if sum(a) + sum(b) - j > 2:
            continue
        for edges in product(PAIRS, repeat=j):
            left, right = list(a), list(b)
            weight = (IMAG / 2) ** j / sp.factorial(j)
            for u, v, sign in edges:
                weight *= sign * left[u] * right[v]
                left[u] -= 1
                right[v] -= 1
            if weight:
                left[0] += j
                key = tuple(x + y for x, y in zip(left, right))
                coefficients[key] = coefficients.get(key, 0) + weight
    return {k: sp.QQ_I.from_sympy(v) for k, v in coefficients.items() if v}


def star(A, B):
    # In the Taylor examples all numbers are in Q(i). Doing the short
    # convolutions directly in this field avoids repeated expression expansion.
    def convert(jet):
        return {key: matrix.to_DM().convert_to(sp.QQ_I).to_dense() for key, matrix in jet.items()}

    lefts, rights = convert(A), convert(B)
    result = {}
    for a, left in lefts.items():
        for b, right in rights.items():
            terms = contractions(a, b)
            if terms:
                val = left.matmul(right)
                for key, factor in terms.items():
                    addend = val.mul(factor)
                    if key in result:
                        result[key] = result[key] + addend
                    else:
                        result[key] = addend
    return {key: val.to_Matrix() for key, val in result.items() if not val.is_zero_matrix}


def check_equal(A, B):
    residual = add((1, A), (-1, B))
    if residual:
        raise AssertionError(residual)
    return 0


def inverse(q):
    """Geometric series around the constant matrix, independent of Eq. (4)."""
    unit = {CENTER: ONE}
    q0inv = {CENTER: q[CENTER].inv()}
    delta = add((1, unit), (-1, star(q0inv, q)))
    term = unit
    total = unit
    # Each factor of delta supplies >= 1 Taylor degree before contraction.
    # Four factors suffice for two contractions at the point.
    for _ in range(4):
        term = star(delta, term)
        total = add((1, total), (1, term))
    g = star(total, q0inv)
    check_equal(star(q, g), unit)
    check_equal(star(g, q), unit)
    return g


def adjoint(A):
    return {k: v.H for k, v in A.items()}


def value(A, key):
    return A.get(key, sp.zeros(2))


def jet_case(s, sign, moving, equilibrium):
    """Smooth Taylor data. These rational test inputs are not fitted plasma parameters."""
    t, E, z, p = VARIABLES
    y = z + (t / 2 if moving else 0)
    m = 1 + y + y**2 / 2
    angle = sign * (y + y**2)
    u = m * (1 - IMAG * angle - angle**2 / 2)
    M = jet(sp.Matrix([[0, u], [sp.conjugate(u), 0]]))
    K = jet(sp.diag(6 + E - s * p, 6 + E + s * p))
    # Retarded diagonal includes dispersive slopes, curvature and varying damping.
    xL = 3 + IMAG + (1 + IMAG) * E - s * p + E * p + (2 - IMAG) * p**2
    xR = 4 + 2 * IMAG + (2 - IMAG) * E + (2 * s + IMAG) * p + E**2 - E * p
    if not equilibrium:
        xL += z + y * E
        xR += 2 * y + IMAG * z * p
    D = jet(sp.diag(xL, xR))
    Pi = add((1, K), (-1, D))
    q = add((1, D), (-1, M))
    qa = adjoint(q)
    R, A = inverse(q), inverse(qa)
    check_equal(A, adjoint(R))
    H = E / 2  # Taylor polynomial of tanh(E/2) at E=0, through degree two
    if equilibrium:
        Xi = jet(2 * H * sp.diag(sp.im(xL), sp.im(xR)))
    else:
        Xi = jet(sp.diag(1 + E + p * p + z * E, 2 - E + z + E * p))
    F = star(star(R, Xi), A)
    check_equal(F, star(R, star(Xi, A)))
    check_equal(F, adjoint(F))
    check_equal(star(q, F), star(Xi, A))
    check_equal(star(F, qa), star(R, Xi))
    # Before integration the mass star commutator includes momentum derivatives.
    mass = add((1, star(M, F)), (-1, star(F, M)))
    bath = add((1, star(Pi, F)), (-1, star(F, adjoint(Pi))), (1, star(Xi, A)), (-1, star(R, Xi)))
    rhs = add((1, mass), (1, bath))
    check_equal(add((1, star(K, F)), (-1, star(F, K))), rhs)
    for n in (1, 2):
        Ft = value(F, (n - 1, 1, 0, 0, 0))[0, 0]
        Fz = value(F, (n - 1, 0, 0, 1, 0))[0, 0]
        zero(IMAG * (Ft + s * Fz) - value(rhs, (n, 0, 0, 0, 0))[0, 0])
    if equilibrium and not moving:
        # In a static bath H depends only on E and factors out of the product.
        check_equal(F, star(jet(IMAG * H * ONE), add((1, R), (-1, A))))
    return R, A, F


def jet_checks():
    rows = {}
    for s, moving, eq in product((-1, 1), (False, True), (True, False)):
        plus = jet_case(s, 1, moving, eq)
        minus = jet_case(s, -1, moving, eq)
        for i in (0, 1):
            for key, matrix in plus[i].items():
                zeros(matrix.T - (-1) ** key[0] * value(minus[i], key))

        def odd_LL(key):
            return sp.expand((value(plus[2], key)[0, 0] - value(minus[2], key)[0, 0]) / 2)

        zero(odd_LL(CENTER))
        if eq:
            # H(0)=0, H'(0)=1/2, Im X_R=2. Only the statistical term survives.
            denom = (3 + IMAG) * (4 + 2 * IMAG) - 1
            expected = -1 / (denom * sp.conjugate(denom)) if moving else 0
            zero(odd_LL(FIRST) - expected)
            if not moving:
                zero(odd_LL(SECOND))
        label = f"s={s},moving={moving},equilibrium_kernel={eq}"
        rows[label] = {
            "checks": "pass",
            "F1_LL_odd": str(odd_LL(FIRST)),
            "F2_LL_odd": str(odd_LL(SECOND)),
        }
    return rows


def statistical_example():
    """Sec. 3.2 at zero momentum. Both diagonal entries are E+i.

    Take alpha=sign*t^2/2, m=T=1. At E=0 the Taylor series of the
    statistical kernel is Xi=2 tanh(E/2) I=E I through order two.
    """
    values = []
    for sign in (1, -1):
        q = jet((E + IMAG) * ONE - S1 - sign * T**2 * S2 / 2)
        R = inverse(q)
        A = inverse(adjoint(q))
        Xi = jet(E * ONE)
        F = star(star(R, Xi), A)
        check_equal(star(q, F), star(Xi, A))
        check_equal(star(F, adjoint(q)), star(R, Xi))
        values.append(value(F, SECOND)[0, 0])
        zero(value(R, (1, 1, 0, 0, 0))[0, 0] - sp.Rational(sign, 4))
    odd = (values[0] - values[1]) / 2
    zero(odd - sp.Rational(1, 4))
    return {"F2_LL_plus": str(values[0]), "F2_LL_minus": str(values[1]), "F2_LL_odd": str(odd)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, default=Path(__file__).with_name("sympy_verification.json")
    )
    args = parser.parse_args()
    result = {}
    for check in (emt_shift, inverse_polynomials, current_identities, statistical_example, jet_checks):
        result[check.__name__] = check()
        print(f"{check.__name__} passed", flush=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()

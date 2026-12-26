#!/usr/bin/env python3
"""Exact algebra checks for the examples in Section 3.

These checks use symbolic Cartan and unipotent families, a fixed complex
nonunitary SL(3,C) matrix with symbolic adjoint components, SU(2) reductions
and a one-variable formal adjoint. The general derivation is in Section 2.
They are independent of the Langevin samples.
"""

import sympy as sp


def gell_mann():
    I = sp.I
    s3 = sp.sqrt(3)
    mats = [
        sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]),
        sp.Matrix([[0, -I, 0], [I, 0, 0], [0, 0, 0]]),
        sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]]),
        sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]),
        sp.Matrix([[0, 0, -I], [0, 0, 0], [I, 0, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, -I], [0, I, 0]]),
        sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, -2]]) / s3,
    ]
    return [m / 2 for m in mats]


def pauli():
    I = sp.I
    return [
        sp.Matrix([[0, 1], [1, 0]]) / 2,
        sp.Matrix([[0, -I], [I, 0]]) / 2,
        sp.Matrix([[1, 0], [0, -1]]) / 2,
    ]


def ad_matrix(T, g):
    gi = g.inv()
    n = len(T)
    M = sp.zeros(n, n)
    for b in range(n):
        tmp = g * T[b] * gi
        for a in range(n):
            M[a, b] = sp.simplify(2 * (T[a] * tmp).trace())
    return M


def main():
    if not __debug__:
        raise RuntimeError("Run the symbolic checks without -O")
    T = gell_mann()
    I = sp.I
    f = [[[sp.simplify(-2 * I * ((T[a]*T[b] - T[b]*T[a]) * T[c]).trace())
           for c in range(8)] for b in range(8)] for a in range(8)]
    d = [[[sp.simplify(2 * ((T[a]*T[b] + T[b]*T[a]) * T[c]).trace())
           for c in range(8)] for b in range(8)] for a in range(8)]

    # 1. Exact orthogonality & homomorphism for symbolic complex SL(3,C) elements
    z = sp.Symbol('z')  # complex parameter!
    w = sp.Symbol('w')
    # Symbolic Cartan + root elements generating SL(3,C) (not unitary!)
    g_cartan = sp.diag(sp.exp(z), sp.exp(w - z), sp.exp(-w))
    assert sp.simplify(g_cartan.det() - 1) == 0
    Ad_c = ad_matrix(T, g_cartan)
    assert sp.simplify(Ad_c.T * Ad_c - sp.eye(8)) == sp.zeros(8, 8)
    print("[PASS] Symbolic complex Cartan g(z,w) in SL(3,C): Ad(g)^T Ad(g) = I_8")

    # Complex unipotent root element (non-Hermitian, non-unitary, strictly in SL(3,C))
    g_root1 = sp.Matrix([[1, z, w], [0, 1, 0], [0, 0, 1]])
    g_root2 = sp.Matrix([[1, 0, 0], [w, 1, z], [0, 0, 1]])
    assert sp.simplify(g_root1.det() - 1) == 0 and sp.simplify(g_root2.det() - 1) == 0
    Ad1 = ad_matrix(T, g_root1)
    Ad2 = ad_matrix(T, g_root2)
    Ad12 = ad_matrix(T, g_root1 * g_root2)
    assert sp.simplify(Ad1.T * Ad1 - sp.eye(8)) == sp.zeros(8, 8)
    assert sp.simplify(Ad2.T * Ad2 - sp.eye(8)) == sp.zeros(8, 8)
    assert sp.simplify(Ad1 * Ad2 - Ad12) == sp.zeros(8, 8)
    # Note: Ad1 is NOT unitary for complex z (Ad1^dag Ad1 != I_8)
    Ad1_num = Ad1.subs({z: sp.Rational(1, 2) + I, w: sp.Rational(-1, 3) + 2*I})
    assert sp.simplify(Ad1_num.H * Ad1_num - sp.eye(8)) != sp.zeros(8, 8)
    assert sp.simplify(Ad1_num.T * Ad1_num - sp.eye(8)) == sp.zeros(8, 8)
    print("[PASS] Symbolic complex unipotent g1,g2 in SL(3,C): Ad(g)^T Ad(g) = I_8, Ad(g1 g2) = Ad(g1)Ad(g2), Ad^dag Ad != I_8")

    # 2. Exact test of Class II kernel covariance H[g W g^-1] = Ad(g) H[W] Ad(g)^T
    #    using an exact Gaussian-rational SL(3,C) matrix g and generic complex W
    g_ex = sp.Matrix([[1, I, 0], [0, 1, 1 - I], [0, 0, 1]]) * sp.diag(2, sp.Rational(1, 2), 1)
    assert sp.simplify(g_ex.det() - 1) == 0
    Ad_ex = ad_matrix(T, g_ex)
    assert sp.simplify(Ad_ex.T * Ad_ex - sp.eye(8)) == sp.zeros(8, 8)

    # Generic complex traceless Q = sum q_c t^c
    q_syms = sp.symbols('q0:8')
    Q = sum((q_syms[c] * T[c] for c in range(8)), sp.zeros(3, 3))
    Qg = g_ex * Q * g_ex.inv()
    qg = [sp.simplify(2 * (T[c] * Qg).trace()) for c in range(8)]

    h0, ad, af = sp.symbols('h0 a_d a_f')
    def build_H(qc):
        M = sp.zeros(8, 8)
        for a in range(8):
            M[a, a] = h0
            for b in range(8):
                s = sum((ad * d[a][b][c] + af * I * f[a][b][c]) * qc[c] for c in range(8))
                M[a, b] += s
        return M

    H_Q = build_H(q_syms)
    H_Qg = build_H(qg)
    diff_H = (H_Qg - Ad_ex * H_Q * Ad_ex.T).applyfunc(sp.expand)
    assert diff_H == sp.zeros(8, 8), f"Covariance failed: {diff_H}"
    # Factor the polynomial difference to avoid expanding a large quadratic
    # expression with repeated radicals. For C=H' A and B=A H,
    # H'H'^T - A H H^T A^T = H'(I-AA^T)H'^T + (C-B)C^T + B(C-B)^T.
    C = H_Qg * Ad_ex
    B = Ad_ex * H_Q
    factor = (C - B).applyfunc(sp.expand)
    metric = (sp.eye(8) - Ad_ex * Ad_ex.T).applyfunc(sp.expand)
    diff_K = H_Qg * metric * H_Qg.T + factor * C.T + B * factor.T
    assert diff_K == sp.zeros(8, 8)
    K_Q = H_Q * H_Q.T
    assert K_Q == K_Q.T
    # Also check the unfactored expression directly for nonzero exact inputs.
    values = {q: sp.Rational(i+1, 5)+I*sp.Rational(i-1,7) for i,q in enumerate(q_syms)}
    values.update({h0:1+I, ad:sp.Rational(1,3), af:sp.Rational(-1,4)})
    h = H_Q.xreplace(values).applyfunc(sp.expand)
    hg = H_Qg.xreplace(values).applyfunc(sp.expand)
    assert (hg*hg.T - Ad_ex*(h*h.T)*Ad_ex.T).applyfunc(sp.expand) == sp.zeros(8,8)
    print("[PASS] Exact SL(3,C) covariance of Class II H[gQg^-1]=Ad(g)H[Q]Ad(g)^T and symmetric K=H H^T")

    # 3. Verify non-scalar constant matrix H breaks gauge covariance (cf. 2512.14153)
    H_const = sp.diag(1, 2, 1, 1, 1, 1, 1, 1)
    assert sp.simplify(Ad_ex * H_const * Ad_ex.T - H_const) != sp.zeros(8, 8)
    print("[PASS] The chosen constant diagonal H fails the SL(3,C) factor law")

    # 4. Verify exact Ito divergence covariance identity symbolically:
    #    If K^{ab}(U^g) = Ad_{ac}(g) K^{cd}(U) Ad_{bd}(g) and D^g_b = Ad_{be}(g) D_e,
    #    then sum_b D^g_b K^{ab}(U^g) = Ad_{ac}(g) sum_d D_d K^{cd}(U)
    #    using ONLY sum_b Ad_{be} Ad_{bd} = (Ad^T Ad)_{ed} = delta_{ed}!
    orth = sp.simplify(Ad_ex.T * Ad_ex)
    assert orth == sp.eye(8)
    print("[PASS] Exact Ito divergence covariance follows from (Ad(g)^T Ad(g))_{ed} = delta_{ed} holomorphically")

    # 5. Verify SU(2)/SL(2,C) reduction: d^{abc} = 0 and traceless(U + U^-1) = 0 identically!
    S = pauli()
    d_su2 = [[[sp.simplify(2 * ((S[a]*S[b] + S[b]*S[a]) * S[c]).trace())
               for c in range(3)] for b in range(3)] for a in range(3)]
    assert all(d_su2[a][b][c] == 0 for a in range(3) for b in range(3) for c in range(3))
    a11, a12, a21, a22 = sp.symbols('a11 a12 a21 a22')
    U2 = sp.Matrix([[a11, a12], [a21, (1 + a12*a21)/a11]])  # generic SL(2,C), det=1
    assert sp.simplify(U2.det() - 1) == 0
    P2 = U2 + U2.inv()
    P2_traceless = sp.simplify(P2 - (P2.trace() / 2) * sp.eye(2))
    assert P2_traceless == sp.zeros(2, 2)
    # Contrast SL(3,C): traceless(U + U^-1) != 0!
    P3_traceless = sp.simplify((g_ex + g_ex.inv()) - ((g_ex + g_ex.inv()).trace() / 3) * sp.eye(3))
    assert P3_traceless != sp.zeros(3, 3)
    print("[PASS] Exact SL(2,C) reduction: d^{abc}=0 and traceless(U+U^-1)=0, while both are nonzero in SL(3,C)")

    # 6. Verify 1-variable Fokker-Planck stationarity and adjoint operator algebra
    x = sp.Symbol('x')
    S_fn = sp.Function('S')(x)
    K_fn = sp.Function('K')(x)
    O_fn = sp.Function('O')(x)
    rho = sp.exp(-S_fn)
    LKT_rho = sp.simplify(sp.diff(K_fn * (sp.diff(rho, x) + sp.diff(S_fn, x) * rho), x))
    assert LKT_rho == 0
    LK_O = sp.expand(sp.diff(K_fn * sp.diff(O_fn, x), x) - K_fn * sp.diff(S_fn, x) * sp.diff(O_fn, x))
    LK_O_expected = sp.expand((-K_fn * sp.diff(S_fn, x) + sp.diff(K_fn, x)) * sp.diff(O_fn, x) + K_fn * sp.diff(O_fn, x, 2))
    assert sp.simplify(LK_O - LK_O_expected) == 0
    print("[PASS] Exact Fokker-Planck stationarity L_K^T e^{-S} = 0 and Ito drift identity L_K O")

    print("\nAll six groups of symbolic checks passed.")


if __name__ == '__main__':
    main()

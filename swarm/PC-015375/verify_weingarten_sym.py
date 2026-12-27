#!/usr/bin/env python3
"""Symbolic verification of the Weingarten annealed Petz-purity recursion
and L=2 Hamming-1 squared overlap for Haar-random step unitaries (PC-015375).
"""
import sympy as sp


def main():
    D, r, t1, t2, p, P = sp.symbols("D r t1 t2 p P", positive=True)

    # Second-moment Haar average of Q = U^dag Pi U (rank r, dim D):
    # E[Q \otimes Q] = c_I (I \otimes I) + c_S S
    c_I, c_S = sp.symbols("c_I c_S")
    sol = sp.solve([c_I * D**2 + c_S * D - r**2, c_I * D + c_S * D**2 - r], [c_I, c_S])
    c_I_val = sp.factor(sol[c_I])
    c_S_val = sp.factor(sol[c_S])
    assert sp.simplify(c_I_val - r * (D * r - 1) / (D * (D**2 - 1))) == 0
    assert sp.simplify(c_S_val - r * (D - r) / (D * (D**2 - 1))) == 0

    # Transfer matrix on (E[t1^2], E[t2]) where t1 = Tr(X), t2 = Tr(X^2), X = M M^dag:
    M = sp.Matrix([[c_I_val, c_S_val], [c_S_val, c_I_val]])
    lam_p = sp.simplify(c_I_val + c_S_val)
    lam_m = sp.simplify(c_I_val - c_S_val)
    assert sp.simplify(lam_p - r * (r + 1) / (D * (D + 1))) == 0
    assert sp.simplify(lam_m - r * (r - 1) / (D * (D - 1))) == 0
    assert sp.simplify(M * sp.Matrix([1, 1]) - lam_p * sp.Matrix([1, 1])) == sp.zeros(2, 1)
    assert sp.simplify(M * sp.Matrix([1, -1]) - lam_m * sp.Matrix([1, -1])) == sp.zeros(2, 1)

    # Initial condition X_0 = I => (t1^2, t2) = (D^2, D)
    alpha = sp.Rational(1, 2) * D * (D + 1)
    beta = sp.Rational(1, 2) * D * (D - 1)
    assert sp.simplify(alpha + beta - D**2) == 0
    assert sp.simplify(alpha - beta - D) == 0

    # Annealed purity recursion P_{k+1} = E[t2'] / E[t1'^2]
    P_next = sp.simplify((c_I_val * P + c_S_val) / (c_I_val + c_S_val * P))
    a_j = sp.simplify((D - r) / (D * r - 1))
    assert sp.simplify(P_next - (P + a_j) / (1 + a_j * P)) == 0

    # Verify tanh-addition closed form for (1 + P_{k+1})/(1 - P_{k+1})
    ratio_next = sp.factor((1 + P_next) / (1 - P_next))
    ratio_step = sp.factor(((r + 1) * (D - 1)) / ((r - 1) * (D + 1)))
    assert sp.simplify(ratio_next - ((1 + P) / (1 - P)) * ratio_step) == 0

    # Large-D expansion at fixed p = r/D (verify O(D^-2) term vanishes identically)
    eps = sp.Symbol("eps", positive=True)
    series_a = sp.series(a_j.subs({r: p * D}).subs(D, 1 / eps), eps, 0, 3)
    series_atanh_a = sp.series(sp.atanh(a_j.subs({r: p * D}).subs(D, 1 / eps)), eps, 0, 3)
    series_P = sp.series(P_next.subs({r: p * D}).subs(D, 1 / eps), eps, 0, 3)
    assert sp.simplify(series_a.removeO() - eps * (1 - p) / p) == 0
    assert sp.simplify(series_atanh_a.removeO() - eps * (1 - p) / p) == 0

    # Verify exact closed form P_ann(k) = (1/D)*(1 + sum_{j=1}^k (1-p_j)/p_j) + O(D^-3) for k=1,2,3
    p1, p2, p3 = sp.symbols("p1 p2 p3", positive=True)
    Pk = 1 / D
    for pj in [p1, p2, p3]:
        aj_sub = a_j.subs(r, pj * D)
        Pk = sp.simplify((Pk + aj_sub) / (1 + aj_sub * Pk))
    series_P3 = sp.series(Pk.subs(D, 1 / eps), eps, 0, 3)
    expected_P3 = eps * (1 + (1 - p1) / p1 + (1 - p2) / p2 + (1 - p3) / p3)
    assert sp.simplify(series_P3.removeO() - expected_P3) == 0

    # Check exact L=2 Hamming-1 annealed overlap for orthogonal |phi_0>, |phi_1>:
    # Numerator: E[|<phi_0|Q|phi_1>|^2] = Tr((|phi_0><phi_1| \otimes |phi_1><phi_0|) E[Q \otimes Q])
    #          = c_I * 0 + c_S * 1 = c_S
    # Denominator: E[<phi_0|Q|phi_0> <phi_1|Q|phi_1>]
    #          = Tr((|phi_0><phi_0| \otimes |phi_1><phi_1|) E[Q \otimes Q])
    #          = c_I * 1 + c_S * 0 = c_I
    ov2_ann = sp.simplify(c_S_val / c_I_val)
    assert sp.simplify(ov2_ann - a_j) == 0
    series_ov2 = sp.series(ov2_ann.subs({r: p * D}).subs(D, 1 / eps), eps, 0, 3)

    # Verify check: if r_1 = r and P_0 = 1/D, then P_1 = 1/r
    assert sp.simplify(P_next.subs(P, 1 / D) - 1 / r) == 0

    print("ALL SYMBOLIC IDENTITIES VERIFIED:")
    print("  c_I =", c_I_val)
    print("  c_S =", c_S_val)
    print("  lam_+ =", lam_p, ", lam_- =", lam_m)
    print("  a_j = (D - r)/(D*r - 1) =", series_a)
    print("  (1+P_{k+1})/(1-P_{k+1}) = ((1+P)/(1-P)) *", ratio_step)
    print("  P_{k+1} (large D, eps=1/D) =", series_P)
    print("  L=2 annealed |G_{0,1}|^2 = c_S/c_I = a_2 =", series_ov2)


if __name__ == "__main__":
    main()

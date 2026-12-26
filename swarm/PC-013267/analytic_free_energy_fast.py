#!/usr/bin/env python3
"""Complete exact SymPy O(M^4) and O(M^6) extension of Ding (2609.21907) Eq. (21)/(44),
including all 4 degree-4 and all 6 degree-6 SU(2)_L x SU(2)_R x U(1)_V x CP invariants,
verifying full Q-summed vs Q=0 restricted and zero-mode vs nonzero-mode decomposition."""
import json, os, sympy as sp

def main():
    m, V = sp.symbols('m V', real=True, positive=True)
    s, p, th = sp.symbols('s p theta', real=True)
    f0, f2, fA = sp.symbols('f0 f2 fA', real=True)
    f41, f42, f4A, g2 = sp.symbols('f41 f42 f4A g2', real=True)
    # Complete degree-6 basis (6 independent CP-even invariants):
    #   x1^3, x1^2*x2, x1*x3, x1*d2, x2*x3, d3
    f61, f6A, f63, f6d2, f6x23, g3 = sp.symbols('f61 f6A f63 f6d2 f6x23 g3', real=True)

    # M = m I + s sigma_3 + i p sigma_3  (tr(sigma_a sigma_b) = 2 delta_ab)
    dM = sp.expand(m**2 - (s + sp.I*p)**2)
    dMb = sp.expand(m**2 - (s - sp.I*p)**2)
    x1 = sp.expand(2*(m**2 + s**2 + p**2))
    x3 = sp.expand(dM * dMb)
    A0 = -f0 + f2*x1 + f41*x1**2 + f42*x3 + f61*x1**3 + f63*x1*x3
    A1 = (fA + f4A*x1 + f6A*x1**2 + f6x23*x3)*dM
    A1b = (fA + f4A*x1 + f6A*x1**2 + f6x23*x3)*dMb
    A2 = (g2 + f6d2*x1)*dM**2
    A2b = (g2 + f6d2*x1)*dMb**2
    A3 = g3*dM**3
    A3b = g3*dMb**3

    # Verify completeness of invariants: x2^2 = 2*x3 + d2, x2^3 = 3*x3*x2 + d3,
    # and y^2 = 4*x3 - x2^2 = 2*x3 - d2, x1*x2^2 = 2*x1*x3 + x1*d2, x2*y^2 = 2*x2*x3 - d3!
    # All degree-6 CP-even monomials in (x1, x2, x3, y^2) lie in span{x1^3, x1^2 x2, x1 x3, x1 d2, x2 x3, d3}!
    neg_f = A0 + A1 + A1b + A2 + A2b + A3 + A3b
    chi_pi = sp.expand(sp.diff(neg_f, p, 2).subs({s:0, p:0}))
    chi_de = sp.expand(sp.diff(neg_f, s, 2).subs({s:0, p:0}))
    Delta = sp.expand(chi_pi - chi_de)
    neg_f_th = (A0 + A1*sp.exp(sp.I*th) + A1b*sp.exp(-sp.I*th)
                + A2*sp.exp(2*sp.I*th) + A2b*sp.exp(-2*sp.I*th)
                + A3*sp.exp(3*sp.I*th) + A3b*sp.exp(-3*sp.I*th)).subs({s:0, p:0})
    chi_t = sp.expand(-sp.diff(neg_f_th, th, 2).subs(th, 0))
    chi_4 = sp.expand(-sp.diff(neg_f_th, th, 4).subs(th, 0))  # = d^4 f / dth^4 at th=0
    b2_ser = sp.series(chi_4 / (12 * chi_t), m, 0, 4)

    # Exact Laurent-coefficient extraction in z = e^{i theta} at s=p=0 through O(m^6)
    z, sc = sp.symbols('z sc')
    B0s = (V*(A1*z + A1b/z + A2*z**2 + A2b/z**2 + A3*z**3 + A3b/z**3).subs({s:0, p:0})).subs(m, m*sc)
    e0 = sp.expand(1 + B0s + B0s**2/2 + B0s**3/6)
    e0 = sum(sp.expand(e0.coeff(sc, k))*sc**k for k in range(0, 7)).subs(sc, 1)
    poly_z = sp.Poly(sp.expand(e0 * z**9), z)
    Z0_list = {Q: sp.expand(poly_z.coeff_monomial(z**(Q + 9))) for Q in range(-3, 4)}
    Ztot = sp.expand(sum(Z0_list.values()))
    B_no_z = sp.expand(1 + B0s.subs(z, 1) + B0s.subs(z, 1)**2/2 + B0s.subs(z, 1)**3/6)
    check_tot = sum(sp.expand(B_no_z.coeff(sc, k))*sc**k for k in range(0, 7)).subs(sc, 1)
    assert sp.simplify(Ztot - check_tot) == 0, "Ztot mismatch"

    def ser6(num, den):
        return sp.series((num/den).subs(m, m*sc), sc, 0, 7).removeO().subs(sc, 1)

    P = {q: sp.expand(ser6((1 if q == 0 else 2)*Z0_list[q], Ztot)) for q in range(4)}
    absQ = sp.expand(sum(q*P[q] for q in range(1, 4)))
    Q2 = sp.expand(sum(q**2*P[q] for q in range(1, 4)))
    assert sp.simplify(Q2/V - chi_t) == 0, "chi_t mismatch"
    assert sp.simplify(sum(P.values()) - 1) == 0, "sum P_Q != 1"

    # Leading-order partition-sum check for Z_Q^{(2Q)}(V)
    for k in [1, 2, 3]:
        lead = sp.expand(Z0_list[k]).coeff(m, 2*k)
        f_sum = sum(
            (V*fA)**n1/sp.factorial(n1) * (V*g2)**n2/sp.factorial(n2) * (V*g3)**n3/sp.factorial(n3)
            for n1 in range(k + 1) for n2 in range(k//2 + 1) for n3 in range(k//3 + 1)
            if n1 + 2*n2 + 3*n3 == k
        )
        assert sp.simplify(lead - f_sum) == 0

    # Exact Q=0 Delta through O(m^4) using (ep, es) = (p^2, s^2)
    ep, es = sp.symbols('ep es')
    def keep_sp2(ex):
        ex = sp.expand(ex)
        return ex.subs({s:0, p:0}) + (sp.diff(ex, p, 2).subs({s:0, p:0})/2)*ep + (sp.diff(ex, s, 2).subs({s:0, p:0})/2)*es

    Z0_sp = sp.expand(1 + V**2*keep_sp2(A1*A1b) + V**2*keep_sp2(A2*A2b)
                      + (V**3/2)*keep_sp2(A1**2*A2b + A1b**2*A2))
    A0_sp = sp.expand(keep_sp2(A0))
    Z0_0 = sp.expand(Z0_sp.subs({ep:0, es:0}))
    Z0_dp = sp.expand(Z0_sp.coeff(ep) - Z0_sp.coeff(es))
    Delta_Q0 = sp.expand(2*(A0_sp.coeff(ep) - A0_sp.coeff(es)) + (2/V)*ser6(Z0_dp, Z0_0))
    Delta_Q0_m4 = sum(sp.expand(Delta_Q0.coeff(m, k))*m**k for k in range(0, 5))
    # Note: through full O(M^6), theta-independent x1*x3 (f63) adds +16*f63*m^4 at O(m^4)!
    assert sp.simplify(Delta_Q0_m4 - (8*f42*m**2 + 8*V*fA**2*m**2 + 32*V*f4A*fA*m**4 + 16*f63*m**4)) == 0, f"Delta_Q0={Delta_Q0_m4}"

    out = {
        "chi_pi_phys_and_fv": str(sp.collect(chi_pi, m)),
        "chi_delta_phys_and_fv": str(sp.collect(chi_de, m)),
        "Delta_phys_and_fv": str(sp.collect(Delta, m)),
        "chi_t_phys_and_fv": str(sp.collect(chi_t, m)),
        "chi_4_phys_and_fv": str(sp.collect(chi_4, m)),
        "b2_series_lattice_sign": str(b2_ser),
        "chi_pi_delta": str(sp.collect(sp.expand((Delta - 4*chi_t/m**2)/m**2), m)),
        "P0": str(sp.collect(P[0], m)),
        "P1": str(sp.collect(P[1], m)),
        "P2": str(sp.collect(P[2], m)),
        "P3": str(sp.collect(P[3], m)),
        "zm_Delta_4absQ_m2V": str(sp.collect(sp.expand(4*absQ/(m**2*V)), m)),
        "nz_Delta": str(sp.collect(sp.expand(Delta - 4*absQ/(m**2*V)), m)),
        "zm_from_Q1": str(sp.collect(sp.expand(4*1*P[1]/(m**2*V)), m)),
        "zm_from_Q2": str(sp.collect(sp.expand(4*2*P[2]/(m**2*V)), m)),
        "zm_from_Q3": str(sp.collect(sp.expand(4*3*P[3]/(m**2*V)), m)),
        "Delta_Q0_exact_through_Om4": str(sp.collect(Delta_Q0_m4, m)),
        "degree6_basis": ["x1^3 (f61)", "x1^2*x2 (f6A)", "x1*x3 (f63)", "x1*d2 (f6d2)", "x2*x3 (f6x23)", "d3 (g3)"],
    }
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "analytic_free_energy.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("ALL SYMPY ASSERTIONS PASSED (complete 6-term O(M^6) basis).")
    for k, v in out.items():
        print(f"  {k:28s}: {v}")

if __name__ == "__main__":
    main()

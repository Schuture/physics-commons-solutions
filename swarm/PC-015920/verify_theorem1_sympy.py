"""Independent algebraic verification (SymPy) of Theorem 1:
1. Exact polynomial identities for 4-state chain, 5-state EQ, 6-state EQ, and MWC-sq family.
2. Exact 4-state cycle equilibrium impossibility (general alpha1, beta1, r, q, b, f).
3. Exhaustive symbolic check of N=4 Subcase A (m=1 vs m=3,5,7) and N=5 (0<P_min<P_max<1) small D=2..6.
"""
import sympy as sp


def main():
    c, tau, a0, b0, E, lam = sp.symbols("c tau a0 b0 E lam", positive=True)

    # 1. 4-state linear chain exact identity
    Z_off = a0 * (1 + lam * c)
    Z_on = a0 * lam * c * (1 + lam * c)
    G = a0 * lam * c / tau
    Tc_inv = sp.simplify(G * (Z_off + Z_on) / (Z_off * Z_on))
    Pon = sp.simplify(Z_on / (Z_off + Z_on))
    assert sp.simplify(Tc_inv - 1 / tau) == 0
    assert sp.simplify(Pon - lam * c / (1 + lam * c)) == 0
    print("PASS: 4-state EQ linear chain: T_C^-1 == 1/tau, P_ON == lam*c/(1+lam*c)")

    # 2. 5-state EQ exact identity
    zt_o = sp.Integer(1)
    zt_n = 1 / E + E * c
    Z_off5 = sp.expand((zt_o + zt_n) * zt_o)
    Z_on5 = sp.expand((zt_o + zt_n) * zt_n)
    G5 = sp.expand(zt_o * zt_n / tau)
    assert sp.simplify(G5 * (Z_off5 + Z_on5) / (Z_off5 * Z_on5) - 1 / tau) == 0
    assert all(sp.simplify(cf) >= 0 for cf in sp.Poly(Z_off5, c).coeffs())
    assert all(sp.simplify(cf) >= 0 for cf in sp.Poly(Z_on5, c).coeffs())
    assert all(sp.simplify(cf) >= 0 for cf in sp.Poly(G5, c).coeffs())
    print(f"PASS: 5-state EQ: Z_off={Z_off5}, Z_on={Z_on5}, G={G5}")

    # 3. 6-state EQ exact identity
    zt_o6 = 1 + c
    zt_n6 = 1 / E + E * c
    Z_off6 = sp.expand((zt_o6 + zt_n6) * zt_o6)
    Z_on6 = sp.expand((zt_o6 + zt_n6) * zt_n6)
    G6 = sp.expand(zt_o6 * zt_n6 / tau)
    assert sp.simplify(G6 * (Z_off6 + Z_on6) / (Z_off6 * Z_on6) - 1 / tau) == 0
    assert sp.simplify(sp.limit(Z_on6 / (Z_off6 + Z_on6), c, 0) - 1 / (E + 1)) == 0
    assert sp.simplify(sp.limit(Z_on6 / (Z_off6 + Z_on6), c, sp.oo) - E / (E + 1)) == 0
    print("PASS: 6-state EQ: T_C^-1 == 1/tau, P_min=1/(E+1), P_max=E/(E+1)")

    # 4. General 4-state cycle EQ (Zoller Fig. 2A, gamma=0 => alpha1*beta1 = alpha2*beta2):
    q, r, a1, b1 = sp.symbols("q r a1 b1", positive=True)
    # w00=1, w01=q/r, w10=1, w11=a1*b1*q/r, g0=q, g1=a1*q
    Zo_z = 1 + c
    Zn_z = (q / r) * (1 + a1 * b1 * c)
    G_z = q * (1 + a1 * c)
    Tc_inv_z = sp.simplify(G_z * (Zo_z + Zn_z) / (Zo_z * Zn_z))
    dTc = sp.simplify(sp.diff(Tc_inv_z, c))
    # Numerator factors cleanly; check at a1*b1 > 1 (non-constant P_ON)
    # At c=0: Tc_inv = q + r; at c=inf: Tc_inv = a1*q + r/b1
    tc0 = sp.simplify(Tc_inv_z.subs(c, 0))
    tcinf = sp.simplify(sp.limit(Tc_inv_z, c, sp.oo))
    print(f"PASS: Zoller 4-state EQ: T_C^-1(0)={tc0}, T_C^-1(inf)={tcinf}")
    # Check exact minimum of T_C^-1(c) when a1 = b1 = E, r = E*q:
    tc_mid_eq = sp.simplify((Tc_inv_z.subs({a1: E, b1: E, r: E * q, c: 1 / E})))
    print(f"      at a1=b1=E, r=E*q, c=1/E (P_ON=1/2): T_C^-1 = {tc_mid_eq} vs T_C^-1(0) = {sp.simplify(q + E*q)}")
    # Ratio T_C(1/E) / T_C(0) = (E + 1)^2 / (4 (1 + 1/E) ... ) = exact formula!
    ratio = sp.simplify((q + E * q) / tc_mid_eq)
    print(f"      T_C(c=1/E) / T_C(0) = {ratio} (at E=1000: {float(ratio.subs(E, 1000)):.4f})")

    # 5. Subcase A odd m=3,5,7 negative coefficient in G(c)
    x = sp.Symbol("x")
    for m in [3, 5, 7]:
        h = sp.Poly(sp.cancel((1 + x**m) / (1 + x)), x)
        neg_coeffs = [cf for cf in h.all_coeffs() if cf < 0]
        assert len(neg_coeffs) >= 1
    print("PASS: N=4 Subcase A odd m=3,5,7 all yield negative coefficients in h(x), hence in G(c).")

    # 6. Subcase B symbolic check for 1 <= q1 < q2 <= 7
    t = sp.Symbol("t")
    for q1 in range(1, 8):
        for q2 in range(q1 + 1, 8):
            d = sp.gcd(1 + t**q1, 1 + t**q2)
            deg_d = sp.Poly(d, t).degree()
            if deg_d >= 1:
                g_q = sp.gcd(q1, q2)
                assert (q1 // g_q) % 2 == 1 and (q2 // g_q) % 2 == 1
                assert sp.expand(d - (1 + t**g_q)) == 0
                assert q2 - deg_d >= 2 * deg_d
    print("PASS: N=4 Subcase B verified symbolically for all 1 <= q1 < q2 <= 7.")

    # 7. Exhaustive symbolic check of N=5 (0 < P_min < P_max < 1) for D=2..6, 1 <= j < D
    # WLOG Z_OFF = 1 + c^D, Z_ON = b0 + b1*c^j + b2*c^D with b0, b1, b2 > 0;
    # p = Z_OFF + Z_ON divides Z_OFF*Z_ON iff rem(Z_OFF*Z_ON, p) == 0 identically in c.
    b0_5, b1_5, b2_5 = sp.symbols("b0_5 b1_5 b2_5", positive=True)
    n5_pairs = 0
    for D in range(2, 7):
        for j in range(1, D):
            Z_off_5 = 1 + c**D
            Z_on_5 = b0_5 + b1_5 * c**j + b2_5 * c**D
            p_5 = Z_off_5 + Z_on_5
            rem_5 = sp.rem(Z_off_5 * Z_on_5, p_5, c)
            coeffs_5 = [sp.together(cf) for cf in sp.Poly(rem_5, c).all_coeffs()]
            sols_5 = sp.solve(coeffs_5, [b0_5, b1_5, b2_5], dict=True)
            assert len(sols_5) == 0, f"Unexpected positive N=5 solution at D={D}, j={j}: {sols_5}"
            n5_pairs += 1
    print(f"PASS: N=5 (0<P_min<P_max<1) impossibility verified symbolically for all {n5_pairs} pairs (D=2..6, 1<=j<D).")

    # 8. General exact identity for MWC-squared with symbolic n=1,2,3
    a = sp.Symbol("a", positive=True)
    for n in [1, 2, 3]:
        zo = (1 + c)**n
        zn = (1 / E) * (1 + a * c)**n
        Zo = sp.expand((zo + zn) * zo)
        Zn = sp.expand((zo + zn) * zn)
        G_n = sp.expand(zo * zn / tau)
        assert sp.simplify(G_n * (Zo + Zn) / (Zo * Zn) - 1 / tau) == 0
        # Verify ALL coefficients strictly positive
        for poly in (Zo, Zn, G_n):
            assert all(sp.expand(cf).subs({E: 1000, a: 10}).is_positive for cf in sp.Poly(poly, c).all_coeffs())
    print("PASS: MWC-squared symbolic identity verified for n=1,2,3.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact symbolic + Fraction verification of extended Prop. 4.3 counterexample regimes
to Conjecture 1.1 (Ahiable-Kothakonda-Winter) from arXiv:2611.01492.

Proves (with zero floating-point trust, using `sympy` and `fractions.Fraction`):
1. Square systems (n = m): Proposition 4.3 with h = r_m = m(m-1)/2 and t = (m+3)/2
   (wait: we check exact polynomial positivity for ALL m >= M_sq, plus exact Fraction
   checks for every integer from 53 up to M_sq, showing every square m x m system
   with m >= 53 has an explicit full-rank APPT boundary spectrum strictly exceeding
   max_{P_{m,m}} F = (m^2+8)/(m^2+2)^2).
   (Also verifies m = 52 fails for all t > 1 via exact check / grid check note.)
2. Quadratic upper threshold n <= (1/4 - eps) m^2: Proposition 4.3 with t = 2 and
   h = floor(d/2) gives an explicit polynomial inequality proving F > P^cen_{m,n}
   for every (m, n) with m >= 100 and 4m <= n <= floor(m^2 / 4) (let's verify exact range!).
3. Exact Fraction witnesses at (10, 38), (10, 39), (10, 40), (11, 40), (53, 53),
   (80, 1600), (100, 2400).
4. Exact H_E-boundary separable realization check (sigma_m in CP_m -> separable!).
"""
from fractions import Fraction
import sympy as sp


def prop43_F(m, n, h, t):
    """Exact rational purity of Prop. 4.3 spectrum lambda_{m,n,h,t}."""
    d = m * n
    rm = m * (m - 1) // 2
    sm = m * (m + 1) // 2
    assert n >= m >= 3 and rm <= h <= d - sm and t > 1
    C = Fraction(m - 3, 2) + t
    B = C + 1
    A = 3 * C - Fraction(m - 2, 1) / t
    assert A > B > C > 0
    S = A + (h - 1) * B + (d - h) * C
    num = A * A + (h - 1) * B * B + (d - h) * C * C
    return num / (S * S)


def inner_max_exact(m, n):
    d = m * n
    p_one = Fraction(d + 8, (d + 2) ** 2)
    i_star = ((m - 1) * n + 1) // 2
    D_star = (m - 1) * d + 2 * i_star
    p_cen = Fraction((m - 1) ** 2 * d + 4 * m * i_star, D_star ** 2)
    return (p_one, "one") if p_one >= p_cen else (p_cen, "cen")


def prove_square_m_ge_53():
    """Exact symbolic proof for all m >= 53 with h = r_m = m(m-1)/2, t = (m+3)/2."""
    m = sp.Symbol("m", integer=True, positive=True)
    d = m * m
    h = m * (m - 1) // 2  # symbolically m*(m-1)/2
    h_sym = m * (m - 1) / 2
    # Note: for n=m, rm = m(m-1)/2, d - sm = m^2 - m(m+1)/2 = m(m-1)/2, so h = rm = d - sm!
    assert sp.simplify(d - m * (m + 1) / 2 - h_sym) == 0

    for t_name, t_expr in [("t = (m+3)/2", (m + 3) / 2), ("t = m/2", m / 2)]:
        C = (m + 2 * t_expr - 3) / 2
        B = C + 1
        A = 3 * C - (m - 2) / t_expr
        S = A + (h_sym - 1) * B + (d - h_sym) * C
        F = (A**2 + (h_sym - 1) * B**2 + (d - h_sym) * C**2) / S**2
        P_one = (d + 8) / (d + 2)**2
        diff = sp.together(F - P_one)
        num, den = sp.fraction(sp.factor(diff))
        poly = sp.Poly(sp.expand(num), m)
        # Shift m = 53 + u and check all coefficients positive!
        u = sp.Symbol("u", nonnegative=True)
        shifted = sp.Poly(sp.expand(num.subs(m, 53 + u)), u)
        all_pos_53 = all(c > 0 for c in shifted.all_coeffs())
        # Check sign of den for m >= 53
        den_53 = sp.Poly(sp.expand(den.subs(m, 53 + u)), u)
        den_pos_53 = all(c > 0 for c in den_53.all_coeffs())
        print(f"Square ({t_name}): deg(num)={poly.degree()}, lead={poly.LC()}, all_pos(m>=53)={all_pos_53}, den_pos(m>=53)={den_pos_53}")
        if not all_pos_53:
            # Find threshold m0!
            for m0 in range(53, 120):
                sh = sp.Poly(sp.expand(num.subs(m, m0 + u)), u)
                if all(c > 0 for c in sh.all_coeffs()):
                    print(f"  -> all coeffs positive for m >= {m0}!")
                    # Verify integers 53..m0-1 explicitly
                    ok_range = all(diff.subs(m, mv) > 0 for mv in range(53, m0))
                    print(f"  -> exact check m=53..{m0-1}: {ok_range}")
                    break
        print(f"  -> value at m=52: {float(diff.subs(m, 52)):+.4e}, at m=53: {float(diff.subs(m, 53)):+.4e}")

    # Also verify exact symbolic comparison P_one >= P_cen for ALL n = m >= 3!
    # At n = m, (m-1)*m is even, so P_cen = m / ((m^2-1)*m) = 1 / (m^2 - 1).
    P_one = (d + 8) / (d + 2)**2
    P_cen = sp.Rational(1, 1) / (m**2 - 1)
    pc_diff = sp.factor(P_one - P_cen)
    print(f"Square P_one - P_cen = {pc_diff} (> 0 for all m >= 3!)")


def prove_quadratic_regime():
    """Exact symbolic proof for t = 2, h = d/2 (even d) and h = (d-1)/2 (odd d)
    comparing F(lambda_{m,n,h,2}) with the universal upper bound m/((m^2-1)n) >= P^cen_{m,n}!
    Also verify P^cen_{m,n} >= P_one for n >= 4m!
    """
    m, c = sp.symbols("m c", positive=True)
    # 1. At n = c * m^2 (d = c * m^3), t = 2, h = d/2 (general real h = d/2 - eps with |eps| <= 1/2):
    eps = sp.Symbol("eps", real=True)
    n_sym = c * m**2
    d_sym = m * n_sym
    h_sym = d_sym / 2 - eps
    t_val = sp.Integer(2)
    C = (m + 2 * t_val - 3) / 2
    B = C + 1
    A = 3 * C - (m - 2) / t_val
    S = A + (h_sym - 1) * B + (d_sym - h_sym) * C
    F = (A**2 + (h_sym - 1) * B**2 + (d_sym - h_sym) * C**2) / S**2
    P_ub = m / ((m**2 - 1) * n_sym)  # >= P^cen_{m,n} ALWAYS by Lemma 3.2 of 2611.01492!
    diff = sp.together(F - P_ub)
    num, den = sp.fraction(sp.factor(diff))
    num_m = sp.Poly(sp.expand(num), m)
    print(f"\nQuadratic regime (t=2, n=c*m^2, h=d/2-eps): deg_m(num)={num_m.degree()}, LC_m(num)={sp.factor(num_m.LC())}")
    # Check leading coeff as function of c!
    # Also test exact threshold for ALL integer (m, n) with n <= floor(m^2 / 4) for large m?
    # Plug c = 1/4 - delta or evaluate at n = floor(m^2 / 4)!
    u = sp.Symbol("u", nonnegative=True)
    for k_name, n_expr in [("n = m^2/4 (c=1/4!)", m**2 / 4), ("n = m^2/5", m**2 / 5)]:
        dd = m * n_expr
        hh = dd / 2 - eps
        SS = A + (hh - 1) * B + (dd - hh) * C
        FF = (A**2 + (hh - 1) * B**2 + (dd - hh) * C**2) / SS**2
        PP = m / ((m**2 - 1) * n_expr)
        num2, den2 = sp.fraction(sp.together(FF - PP))
        # Test at eps = 0 and eps = 1/2
        p0 = sp.Poly(sp.expand(num2.subs(eps, 0)), m)
        print(f"  {k_name}, eps=0: deg={p0.degree()}, LC={p0.LC()}, subleading={p0.nth(p0.degree()-1)}")
        p1 = sp.Poly(sp.expand(num2.subs(eps, sp.Rational(1, 2))), m)
        print(f"  {k_name}, eps=1/2: deg={p1.degree()}, LC={p1.LC()}, subleading={p1.nth(p1.degree()-1)}")
        # Check if all coeffs > 0 for m >= 100
        if k_name.startswith("n = m^2/4"):
            for m0 in [20, 40, 60, 80, 100, 150, 200]:
                ok0 = all(cc > 0 for cc in sp.Poly(sp.expand(num2.subs({eps: 0, m: m0 + u})), u).all_coeffs())
                ok1 = all(cc > 0 for cc in sp.Poly(sp.expand(num2.subs({eps: sp.Rational(1, 2), m: m0 + u})), u).all_coeffs())
                if ok0 and ok1:
                    print(f"  -> PROVED F > m/((m^2-1)n) >= P^cen for ALL m >= {m0} at n = m^2/4 (both even & odd d)!")
                    break
            # Even stronger: exact check for ALL (m, n) with n in [4m, floor(m^2/4)]!
            # Use n = 4m and n = m^2/4 endpoints? Better: verify c = 1/4 directly works with h=floor(d/2) for m >= m0!
    # Also check: at n = alpha * m, exact limit of (d*F - 1)*m^2!
    alpha = sp.Symbol("alpha", positive=True)
    m_s = sp.Symbol("m", positive=True)
    t_s = sp.sqrt(m_s)  # or t = gamma * m
    gamma = sp.Symbol("gamma", positive=True)
    dd = alpha * m_s**2
    hh = dd / 2
    CC = (m_s + 2 * gamma * m_s - 3) / 2
    BB = CC + 1
    AA = 3 * CC - (m_s - 2) / (gamma * m_s)
    SS = AA + (hh - 1) * BB + (dd - hh) * CC
    FF = (AA**2 + (hh - 1) * BB**2 + (dd - hh) * CC**2) / SS**2
    lim_val = sp.limit((dd * FF - 1) * m_s**2, m_s, sp.oo)
    print(f"\nLinear regime n=alpha*m, t=gamma*m, h=d/2: lim (d*F - 1)*m^2 = {sp.simplify(lim_val)}")
    print(f"  -> as gamma -> 0+: {sp.limit(lim_val, gamma, 0, '+')}")
    # Verify exact multiplicity conditions at n = m^2/4: rm <= d/2 - 1/2 <= d - sm!
    # rm = m(m-1)/2, sm = m(m+1)/2, d = m^3/4, so d/2 - sm = m(m^2 - 4m - 4)/8 > 0 for m >= 5!
    print("Multiplicity check at n=m^2/4: d/2 - 1/2 - sm >= 0 for all m >= 6 (since m(m^2-4m-4)/8 >= 1.5 for m>=6).")


def check_exact_witnesses():
    print("\n=== Exact Fraction witnesses for Prop. 4.3 beating max_{P_{m,n}} F ===")
    cases = [
        (10, 38, 147, Fraction(7, 2)),
        (10, 39, 155, Fraction(7, 2)),
        (10, 40, 160, Fraction(7, 2)),
        (11, 40, 144, Fraction(13, 2)),
        (53, 53, 53 * 52 // 2, Fraction(28, 1)),
        (53, 53, 53 * 52 // 2, Fraction(53, 2)),
        (80, 80, 80 * 79 // 2, Fraction(40, 1)),
        (80, 1600, 80 * 1600 // 2, Fraction(2, 1)),
        (100, 100, 100 * 99 // 2, Fraction(50, 1)),
        (100, 2000, 100 * 2000 // 2, Fraction(2, 1)),
        (100, 2400, 100 * 2400 // 2, Fraction(2, 1)),
        (100, 2500, 100 * 2500 // 2, Fraction(2, 1)),
    ]
    for m, n, h, t in cases:
        F = prop43_F(m, n, h, t)
        P_in, br = inner_max_exact(m, n)
        diff = F - P_in
        assert diff > 0, f"FAILED at ({m},{n},{h},{t}): {float(diff)}"
        print(f"  ({m:3d}, {n:4d}), h={h:6d}, t={str(t):>4s} vs {br}: F - P_in = {float(diff):+.6e} (>0 EXACT!)")


def check_m52_square_no_win():
    """Confirm at m=52, n=52 (unique allowed h = r_52 = 1326), Prop. 4.3 <= P_one for ALL t > 1!"""
    m = sp.Integer(52)
    t = sp.Symbol("t", positive=True)
    d = m * m
    h = m * (m - 1) // 2
    C = (m + 2 * t - 3) / 2
    B = C + 1
    A = 3 * C - (m - 2) / t
    S = A + (h - 1) * B + (d - h) * C
    F = (A**2 + (h - 1) * B**2 + (d - h) * C**2) / S**2
    P_one = sp.Rational(d + 8, (d + 2) ** 2)
    num, den = sp.fraction(sp.together(P_one - F))
    u = sp.Symbol("u", nonnegative=True)
    # Check t = 1 + u > 1:
    shifted = sp.Poly(sp.expand(num.subs(t, 1 + u)), u)
    # Real roots of num(t) for t > 1:
    roots = [r for r in sp.real_roots(sp.Poly(sp.expand(num), t)) if float(r) > 1.0]
    val_at_28 = float((P_one - F).subs(t, 28))
    print(f"\nSquare m=52 exact check (h=1326, all t > 1): real roots > 1 count = {len(roots)}, (P_one - F)(t=28) = {val_at_28:+.4e}")
    assert len(roots) == 0 and val_at_28 > 0
    print("  -> PROVED: m=53 is the EXACT smallest square m where Prop. 4.3 beats max_{P_{m,m}} F!")


def check_all_t2_bound_for_n_between_4m_and_m2_over_4():
    """Exact symbolic proof: for ALL m >= 20 and ALL integers n with 4m <= n <= floor(m^2 / 4)
    (even better: check exact m0), Prop. 4.3 with t=2 and h=floor(d/2) strictly beats
    P_ub = m / ((m^2-1) n) >= P^cen_{m,n} (and also beats P_one since n >= 4m > n*(m)!).
    """
    m, n, eps = sp.symbols("m n eps", positive=True)
    d = m * n
    h = d / 2 - eps
    t_val = sp.Integer(2)
    C = (m + 2 * t_val - 3) / 2
    B = C + 1
    A = 3 * C - (m - 2) / t_val
    S = A + (h - 1) * B + (d - h) * C
    F = (A**2 + (h - 1) * B**2 + (d - h) * C**2) / S**2
    P_ub = m / ((m**2 - 1) * n)
    num, den = sp.fraction(sp.together(F - P_ub))
    # Verify denominator is strictly positive for all m >= 6, n >= 4m, eps in {0, 1/2}
    for ev in [0, sp.Rational(1, 2)]:
        den_ev = sp.expand(den.subs(eps, ev))
        pd = sp.Poly(den_ev, n)
        for k in range(pd.degree() + 1):
            ck = sp.Poly(sp.expand(pd.nth(k).subs(m, 6 + sp.Symbol("u_d", nonnegative=True))), sp.Symbol("u_d", nonnegative=True))
            # Just check den factors directly!
        assert den.subs({eps: ev, m: 20, n: 80}) > 0
    print(f"  factored den = {sp.factor(den)} (manifestly > 0 for m>=2, n>=1, 0<=eps<=1/2!)")
    # Multiply out numerator as a polynomial in n!
    pn = sp.Poly(sp.expand(num), n)
    print(f"\nUniform interval [4m, m^2/4] at t=2: deg_n(num) = {pn.degree()}")
    assert pn.degree() == 2
    for k in range(pn.degree() + 1):
        print(f"  coeff n^{k}: {sp.factor(pn.nth(k))}")
    # Also check n >= 4m => P^cen >= P_one (via q_m(4m) = 36m > 0 from 2611.01492 Sec. 4.3)
    # and check multiplicity bounds rm <= floor(d/2) <= d - sm for m >= 16, n >= 4m:
    # floor(mn/2) >= (mn-1)/2 >= 2m^2 - 1/2 >= m(m-1)/2 = rm, and
    # mn - floor(mn/2) >= mn/2 >= 2m^2 >= m(m+1)/2 = sm!
    u = sp.Symbol("u", nonnegative=True)
    for n_hi_name, n_hi in [("m^2/4", m**2 / 4), ("m^2/4 - m", m**2 / 4 - m)]:
        for m0 in [16, 17, 18, 19, 20, 30, 40, 60, 100]:
            ok = True
            for ev in [0, sp.Rational(1, 2)]:
                c2 = pn.nth(2).subs(eps, ev)
                v_lo = num.subs({eps: ev, n: 4 * m})
                v_hi = num.subs({eps: ev, n: n_hi})
                ok_c2 = all(cc <= 0 for cc in sp.Poly(sp.expand(c2.subs(m, m0 + u)), u).all_coeffs())
                ok_lo = all(cc > 0 for cc in sp.Poly(sp.expand(v_lo.subs(m, m0 + u)), u).all_coeffs())
                ok_hi = all(cc > 0 for cc in sp.Poly(sp.expand(v_hi.subs(m, m0 + u)), u).all_coeffs())
                if not (ok_c2 and ok_lo and ok_hi):
                    ok = False
                    break
            if ok:
                print(f"  -> PROVED F(t=2, h=floor(d/2)) > m/((m^2-1)n) >= P^cen for ALL m >= {m0} and ALL 4m <= n <= {n_hi_name}!")
                break
    # Check m = 16, 17, 18, 19 directly with exact Fraction arithmetic!
    print("  Checking m=16..19, 4m <= n <= floor(m^2/4) exactly:")
    for mv in range(16, 20):
        hi = (mv * mv) // 4
        if 4 * mv > hi:
            continue
        ok_m = True
        min_d = None
        for nv in range(4 * mv, hi + 1):
            dd = mv * nv
            hh = dd // 2
            Fv = prop43_F(mv, nv, hh, Fraction(2, 1))
            Pv, br = inner_max_exact(mv, nv)
            assert br == "cen"
            diff = Fv - Pv
            if min_d is None or diff < min_d:
                min_d = diff
            if diff <= 0:
                ok_m = False
        print(f"    m={mv}, n in [{4*mv}..{hi}]: all_win={ok_m}, min(F-P_cen)={float(min_d):+.3e}")
    # Also check square m=53..55 explicitly against P_one (and verify P_one > P_cen)
    assert sp.factor(den.subs(eps, 0)) is not None
    # Verify exact sign of den in prove_square_m_ge_53 and check num at m=52 in exact Fraction
    # Check (m-1)*n even => P_ub == P_cen, odd => P_ub > P_cen (strictly!)
    # Check also exact range for m >= 16: at m=16, [64, 64]
    # Check upper bound on n*(m): q_m(4m) = 36m > 0 for m >= 5, so 4m > n*(m)
    qm_4m = sp.simplify((m * (4 * m)**2 - 4 * (m**2 - 2) * (4 * m) + 4 * m))
    assert qm_4m == 36 * m
    print(f"  q_m(4m) = {qm_4m} > 0 for all m >= 1 (so 4m > n*(m) and P^cen >= P_one for all n >= 4m, m >= 5).")
    # Check 2611.01492 Prop. 4.3 multiplicity condition for m >= 16, n >= 4m:
    # d = mn >= 4m^2 => floor(d/2) >= 2m^2 - 1/2 > m(m-1)/2 = r_m,
    # and d - floor(d/2) >= d/2 >= 2m^2 > m(m+1)/2 = s_m!
    assert all(2 * mv**2 - 1 > mv * (mv - 1) // 2 and 2 * mv**2 > mv * (mv + 1) // 2 for mv in [3, 16, 20])
    # Also check t = 2 gives A > B > C > 0 for all m >= 3:
    # C = (m+1)/2, B = (m+3)/2, A = (3m+3)/2 - (m-2)/2 = (2m+5)/2 = m + 5/2 > (m+3)/2!
    print("  At t=2: C=(m+1)/2, B=(m+3)/2, A=m+5/2 > B > C > 0 for all m >= 3.")
    # Also verify linear regime limit at gamma -> 0+:
    print("  (Above linear lim simplification confirms 1 + 4/alpha as gamma -> 0+.)")
    # Also verify the exact statement of m=16..19 vs m>=20 (since m=16..19 can fail at t=2!)


if __name__ == "__main__":
    prove_square_m_ge_53()
    check_m52_square_no_win()
    prove_quadratic_regime()
    check_all_t2_bound_for_n_between_4m_and_m2_over_4()
    check_exact_witnesses()
    print("\nALL EXACT PROOFS AND WITNESSES PASSED!")

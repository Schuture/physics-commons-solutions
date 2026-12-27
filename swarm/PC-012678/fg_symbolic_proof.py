"""Exact SymPy derivation of the logarithmic Fefferman-Graham expansion
and exact finite contribution of I_h for:
  1) Resonant mass m^2 = 5/4 (lam_- = 1/2, lam_+ = 5/2), even quadratic V = 3 + (5/8) phi^2.
  2) Resonant mass m^2 = 27/16 (lam_- = 3/4, lam_+ = 9/4), even quadratic V = 3 + (27/32) phi^2.
  3) Resonant mass m^2 = 2 with cubic term g_3 = 1 (lam_- = 1, lam_+ = 2).
  4) Exact BF bound m^2 = 9/4 (lam_- = lam_+ = 3/2), even quadratic V = 3 + (9/8) phi^2.
  5) Non-resonant comparison: m^2 = 20/9 (lam_- = 4/3, lam_+ = 5/3) and m^2 = 2 (even V).
"""
import sympy as sp

def solve_fg_with_logs(label, m2_val, s, g3=0, g4=0):
    c, alpha, beta = sp.symbols('c alpha beta')
    b_log, c_log = sp.symbols('b_log c_log')
    t, L = sp.symbols('t L')  # t = u^(1/s), L = ln(u) = s*ln(t)
    lm = int(sp.Rational(3, 2) * (1 - sp.sqrt(1 - 4 * m2_val / 9)) * s)
    lp = int(sp.Rational(3, 2) * (1 + sp.sqrt(1 - 4 * m2_val / 9)) * s)
    max_deg = 3 * s

    def D(f):
        # u d/du = (1/s)*t*d/dt + d/dL
        return sp.expand(t * sp.diff(f, t) / s + sp.diff(f, L))

    # Truncated polynomial multiplication in t up to max_deg (keeps expressions tiny!)
    def mul_t(f_dict, g_dict):
        res = {}
        for i, fi in f_dict.items():
            if fi == 0:
                continue
            for j, gj in g_dict.items():
                if gj == 0 or i + j > max_deg:
                    continue
                res[i + j] = res.get(i + j, 0) + fi * gj
        return {k: sp.expand(v) for k, v in res.items() if v != 0}

    def D_dict(f_dict):
        return {k: sp.expand(sp.Rational(k, s) * v + sp.diff(v, L)) for k, v in f_dict.items() if v != 0}

    def sub_dict(f_dict, sb):
        return {k: sp.expand(v.subs(sb)) for k, v in f_dict.items()}

    # Solve order by order!
    A_sol = {0: sp.Integer(1)}
    P_sol = {lm: alpha}
    b_log_val = sp.Integer(0)
    c_log_val = sp.Integer(0)
    A3s_val = sp.Integer(0)
    A3s = sp.Symbol('A3s')
    for k in range(1, max_deg + 1):
        # Compute Dp, DDp, Da_p from known orders <= k-1
        if k > lm:
            P_tmp = dict(P_sol)
            P_tmp[k] = beta + b_log * L if k == lp else sp.Symbol('Pk')
            A_tmp = dict(A_sol)
            Da_p = {j: sp.expand(sp.Rational(j - s, s) * v + sp.diff(v, L)) for j, v in A_tmp.items()}
            Dp = D_dict(P_tmp)
            DDp = D_dict(Dp)
            # Build Vp up to degree k
            P2 = mul_t(P_sol, P_sol) if g3 != 0 or g4 != 0 else {}
            P3 = mul_t(P2, P_sol) if g4 != 0 else {}
            Vp = {j: sp.expand(m2_val * P_tmp.get(j, 0) + g3 * P2.get(j, 0) + g4 * P3.get(j, 0)) for j in range(0, k + 1)}
            # E2 at degree k:
            sum_e2 = sp.Integer(0)
            for j in range(0, k + 1):
                sum_e2 += A_tmp.get(j, 0) * (DDp.get(k - j, 0) + Vp.get(k - j, 0))
                sum_e2 += 3 * Da_p.get(j, 0) * Dp.get(k - j, 0)
            sum_e2 = sp.expand(sum_e2)
            if k == lp:
                pc = sp.Poly(sum_e2, L)
                sol_b = sp.solve([pc.nth(0)], [b_log])
                b_log_val = sp.factor(sol_b[b_log])
                P_sol[k] = beta + b_log_val * L
            else:
                sol_p = sp.solve([sum_e2], [sp.Symbol('Pk')])
                P_sol[k] = sp.simplify(sol_p[sp.Symbol('Pk')])
        # Constraint E1 at degree k
        A_tmp = dict(A_sol)
        A_tmp[k] = A3s + c_log * L if k == max_deg else sp.Symbol('Ak')
        Da_p = {j: sp.expand(sp.Rational(j - s, s) * v + sp.diff(v, L)) for j, v in A_tmp.items()}
        Dp = D_dict(P_sol)
        P2 = mul_t(P_sol, P_sol)
        P3 = mul_t(P2, P_sol) if g3 != 0 or g4 != 0 else {}
        P4 = mul_t(P2, P2) if g4 != 0 else {}
        Dp2 = mul_t(Dp, Dp)
        mat = {j: sp.expand(sp.Rational(1, 2) * (Dp2.get(j, 0) + m2_val * P2.get(j, 0)) + sp.Rational(1, 3) * g3 * P3.get(j, 0) + sp.Rational(1, 4) * g4 * P4.get(j, 0)) for j in range(0, k + 1)}
        A2 = mul_t(A_tmp, A_tmp)
        e1_k = -sp.Integer(1) / c**2 if k == 2 * s else sp.Integer(0)
        for j in range(0, k + 1):
            e1_k += -Da_p.get(j, 0) * Da_p.get(k - j, 0) + A_tmp.get(j, 0) * A_tmp.get(k - j, 0)
            e1_k += sp.Rational(1, 3) * A2.get(j, 0) * mat.get(k - j, 0)
        e1_k = sp.expand(e1_k)
        if k < max_deg:
            sol_a = sp.solve([e1_k], [sp.Symbol('Ak')])
            A_sol[k] = sp.simplify(sol_a[sp.Symbol('Ak')])
        else:
            pc1 = sp.Poly(e1_k, L)
            sol_a = sp.solve([pc1.nth(0), pc1.nth(1)], [A3s, c_log])
            A3s_val = sp.simplify(sol_a[A3s])
            c_log_val = sp.factor(sol_a[c_log])
            A_sol[k] = A3s_val + c_log_val * L

    # Check Raychaudhuri E3 at t^max_deg
    Da_p = {j: sp.expand(sp.Rational(j - s, s) * v + sp.diff(v, L)) for j, v in A_sol.items()}
    DDa_p = {j: sp.expand(sp.Rational(j - s, s) * v + sp.diff(v, L)) for j, v in Da_p.items()}
    Dp = D_dict(P_sol)
    Dp2 = mul_t(Dp, Dp)
    P2 = mul_t(P_sol, P_sol)
    P3 = mul_t(P2, P_sol) if g3 != 0 or g4 != 0 else {}
    P4 = mul_t(P2, P2) if g4 != 0 else {}
    A2 = mul_t(A_sol, A_sol)
    V_d = {j: sp.expand((3 if j == 0 else 0) + sp.Rational(1, 2) * m2_val * P2.get(j, 0) + sp.Rational(1, 3) * g3 * P3.get(j, 0) + sp.Rational(1, 4) * g4 * P4.get(j, 0)) for j in range(0, max_deg + 1)}
    e3_k = sp.Integer(0)
    for j in range(0, max_deg + 1):
        e3_k += -A_sol.get(j, 0) * DDa_p.get(max_deg - j, 0) + sp.Rational(1, 3) * A2.get(j, 0) * (V_d.get(max_deg - j, 0) - Dp2.get(max_deg - j, 0))
    e3_check = sp.simplify(e3_k)
    # Action integrand [a_phys*(a_phys^2 * V - 3)]_{u^0}
    A3 = mul_t(A2, A_sol)
    u0_coeff = -3 * c * A_sol.get(max_deg - 2 * s, 0) + c**3 * sum(A3.get(j, 0) * V_d.get(max_deg - j, 0) for j in range(max_deg + 1))
    u0_coeff = sp.factor(sp.expand(u0_coeff))
    print(f"=== {label} ===")
    print(f"  phi log coeff b_log (u^{sp.Rational(lp,s)} ln u) = {b_log_val}")
    print(f"  a   log coeff c_log (u^3 ln u) = {c_log_val}")
    print(f"  A_3 (u^3 non-log coeff)        = {A3s_val}")
    print(f"  Raychaudhuri residual at u^3   = {e3_check}")
    print(f"  [a*(a^2*V-3)]_{{u^0}}            = {u0_coeff}")
    assert e3_check == 0
    if m2_val == sp.Rational(5, 4):
        assert sp.simplify(u0_coeff - alpha**2*c/8) == 0
        expected = {0: 3*c**3, s: -alpha**2*c**3/2,
                    2*s: 3*c*(5*alpha**4*c**2-64)/256}
        for j in range(3*s):
            coeff = (c**3*sum(A3.get(k, 0)*V_d.get(j-k, 0) for k in range(j+1))
                     - 3*c*A_sol.get(j-2*s, 0))
            assert sp.simplify(coeff - expected.get(j, 0)) == 0
        print("  All divergent integrand coefficients verified.")
    else:
        assert u0_coeff == 0
    return b_log_val, c_log_val, u0_coeff



def finite_cut_checks():
    """Theorem 1. No ODE integration or generated data required."""
    tau, b, A, Y, Z = sp.symbols("tau b A Y Z", real=True)
    a = sp.sin(tau)
    p = 2*A / (1 + sp.cos(tau))
    assert sp.trigsimp(sp.diff(a, tau)**2 - 1 + a**2) == 0
    assert sp.trigsimp(sp.diff(p, tau, 2) + 3*sp.cot(tau)*sp.diff(p, tau) - 2*p) == 0
    I = 4*sp.pi**2*(sp.cos(tau)**3 - 1)
    assert sp.trigsimp(sp.diff(I, tau) - 4*sp.pi**2*(3*a**3 - 3*a)) == 0
    assert sp.simplify(a.subs(tau, sp.I*Y) - sp.I*sp.sinh(Y)) == 0
    assert sp.simplify(a.subs(tau, sp.pi/2 + sp.I*Z) - sp.cosh(Z)) == 0
    assert sp.simplify(I.subs(tau, sp.pi/2 + sp.I*Z)
                       - 4*sp.pi**2*(-1 + sp.I*sp.sinh(Z)**3)) == 0
    ratio = p.subs(tau, sp.I*Y) / p.subs(tau, sp.pi/2 + sp.I*Z)
    assert sp.simplify(ratio - (1 - sp.I*sp.sinh(Z))/(1 + sp.cosh(Y))) == 0
    # Regularity at tau=0 forces a double pole at the antipodal pole tau=pi for A != 0.
    eps = sp.Symbol("eps")
    antipodal = sp.series(p.subs(tau, sp.pi + eps), eps, 0, 1).removeO()
    assert sp.simplify(antipodal - (4*A/eps**2 + A/3)) == 0
    delta = 4*sp.pi**2*((1+b**2)**sp.Rational(3, 2)-b**3-3*b/2)
    expansion = sp.series(delta, b, sp.oo, 5).removeO()
    assert sp.simplify(expansion - sp.pi**2*(3/(2*b)-1/(4*b**3))) == 0
    print("Finite cuts: pure dS primitive, radius, scalar ODE, finite map and BK remainder verified.")


def two_ray_checks():
    """Theorem 2. Check the first nonconstant term of the regulated primitive."""
    z, C, A, B = sp.symbols('z C A B', nonzero=True)
    m2, lam = sp.Rational(20, 9), sp.Rational(4, 3)
    # w=z^3, metric factor U=wa, D=w*d/dw. Missing scalar terms start
    # at z^10, so affect the constraint and action numerator only at z^14.
    U = C*(1 + z**6/(4*C**2) - A**2*z**8/8 - m2*A*B*z**9/9 - B**2*z**10/8)
    P = A*z**4 + B*z**5
    V = 3 + m2*P**2/2

    def D(f):
        return sp.expand(z*sp.diff(f, z)/3)

    def upto(f, k):
        poly = sp.Poly(f, z)
        return [sp.factor(poly.nth(j)) for j in range(k+1)]

    DU = D(U) - U
    constraint = -DU**2 - z**6 + U**2*(D(P)**2/2 + V)/3
    scalar = U*(D(D(P)) + m2*P) + 3*DU*D(P)
    metric = -D(DU) + DU + U*(V - D(P)**2)/3
    assert not any(upto(constraint, 11))
    assert not any(upto(scalar, 9))
    assert not any(upto(metric, 11))
    F = upto(U**3*V - 3*U*z**6, 11)
    G = upto(2*U**3 - 3*U*z**6 + lam*U**3*P**2/2, 11)
    assert F[9] == 0
    assert sp.simplify(-2*G[9] - 8*C**3*A*B/27) == 0
    for j in range(12):
        if j == 9:
            continue
        k = sp.Rational(j-9, 3)
        # Divide the regulated coefficients by i*pi^2.
        reg = sp.factor(-4*F[j]/k - 2*G[j])
        assert sp.simplify(reg - (C**3*B**2/3 if j == 10 else 0)) == 0
    assert sp.simplify(sp.expand_complex(sp.exp(sp.I*sp.pi/6) -
                                          sp.exp(-sp.I*sp.pi/6)) - sp.I) == 0
    print("Two rays, coefficients of (F,G) at powers k of w")
    for j in (0, 6, 8, 9, 10):
        print("  k =", sp.Rational(j-9,3), ":", F[j], G[j])
    print("  [R]_(1/3) = i*pi^2*C^3*B^2/3, [R_plus-R_minus]_(exp(-y/3)) = -pi^2*C^3*B^2/3")

    # Check the constraint-based cancellation used in two_leg_check.py.
    p, v, s, r, ell = sp.symbols("p v s r ell")
    h, msq = 1+s, ell*(3-ell)
    eq = h**2 - 1 - (v**2 + msq*p**2)/6 + r
    raw = 6 + msq*p**2 - 6*r - 6*h + 3*h*r - 3*ell*h*p**2/2 - ell*p*v
    regular = -(v + ell*p)**2/2 + 3*s*(s+r-ell*p**2/2)
    assert sp.expand(raw - regular + 3*eq) == 0
    print("  Regular derivative identity verified.")


def interior_and_crunch_checks():
    """Verify local crunch branch-point balance, Gamma_- SP cubic shift, and antipodal pole factor."""
    s, c0, sigma, bh, y, Vr, Vi, k = sp.symbols("s c0 sigma bh y Vr Vi k", nonzero=True)
    # 1. Kinetic-dominated crunch leading balance: a = c0 * s^(1/3), phi' = sigma*sqrt(2/3)/s
    a = c0 * s**sp.Rational(1, 3)
    da = sp.diff(a, s)
    dda = sp.diff(da, s)
    dp = sigma * sp.sqrt(sp.Rational(2, 3)) / s
    ddp = sp.diff(dp, s)
    # Leading singular orders in Hamiltonian constraint, acceleration, and scalar equations
    assert sp.simplify((da**2 - a**2 * dp**2 / 6).subs(sigma**2, 1)) == 0
    assert sp.simplify((dda + a * dp**2 / 3).subs(sigma**2, 1)) == 0
    assert sp.simplify(ddp + 3 * (da / a) * dp) == 0
    assert sp.simplify(3 * a**2 * da - c0**3) == 0
    assert sp.simplify(a * dp / da - sigma * sp.sqrt(6)) == 0
    assert sp.simplify(s * dp - sigma * sp.sqrt(sp.Rational(2, 3))) == 0
    # Incoming Gamma_+ ray: a = -i*bh => a^3 = i*bh^3 = c0^3 * s
    assert sp.simplify((-sp.I * bh)**3 - sp.I * bh**3) == 0

    # 2. Small-y SP expansion of Gamma_- = {Re(a(x + i*y)) = 0}: x = k*y^3 + O(y^5)
    Vr_r, Vi_r, k_r, y_r = sp.symbols("Vr_r Vi_r k_r y_r", real=True)
    tau_sp = k_r * y_r**3 + sp.I * y_r
    a_sp = sp.expand(tau_sp - (Vr_r + sp.I * Vi_r) * tau_sp**3 / 18)
    re_a_y3 = sp.Poly(sp.re(a_sp), y_r).nth(3)
    assert sp.simplify(re_a_y3 - (k_r - Vi_r / 18)) == 0

    # 3. Antipodal pole coefficient 1 / (Gamma(lam)*Gamma(3-lam)) via DLMF 15.4.23
    assert sp.simplify(1 / (sp.gamma(sp.Integer(1)) * sp.gamma(sp.Integer(2))) - 1) == 0
    assert sp.simplify(1 / (sp.gamma(sp.Rational(4, 3)) * sp.gamma(sp.Rational(5, 3)))
                       - 9 * sp.sqrt(3) / (4 * sp.pi)) == 0
    assert sp.simplify(1 / (sp.gamma(sp.Rational(3, 2)) * sp.gamma(sp.Rational(3, 2)))
                       - 4 / sp.pi) == 0
    print("Interior & crunch checks: Puiseux/log balance, Gamma_- SP cubic, and antipodal pole factors verified.")


def main():
    finite_cut_checks()
    interior_and_crunch_checks()
    two_ray_checks()
    solve_fg_with_logs("m2=2 (even, quadratic)", sp.Integer(2), 1)
    solve_fg_with_logs("m2=2 (even, g4=4/9)", sp.Integer(2), 1, g4=sp.Rational(4, 9))
    solve_fg_with_logs("m2=5/4 (lam_-=1/2, lam_+=5/2, pure quad)", sp.Rational(5, 4), 2)
    solve_fg_with_logs("m2=27/16 (lam_-=3/4, lam_+=9/4, pure quad)", sp.Rational(27, 16), 4)
    solve_fg_with_logs("m2=2 (lam_-=1, lam_+=2, cubic g3=1)", sp.Integer(2), 1, g3=1)
    solve_fg_with_logs("m2=20/9 (lam_-=4/3, lam_+=5/3, non-resonant)", sp.Rational(20, 9), 3)
    # Check exact BF bound m2=9/4 separately:
    c, alpha, beta, c_log = sp.symbols('c alpha beta c_log')
    t, L = sp.symbols('t L')  # t = u^(1/2), L = ln(u)
    a_expr = 1 + sp.Symbol('A2') * t**4 + (sp.Symbol('A3') + c_log * L + sp.Symbol('c_log2') * L**2) * t**6
    p_expr = (beta + alpha * L) * t**3
    def D(f): return sp.expand(t * sp.diff(f, t) / 2 + sp.diff(f, L))
    Da_p = sp.expand(D(a_expr) - a_expr)
    Dp = D(p_expr)
    DDp = D(Dp)
    V_expr = 3 + sp.Rational(9, 8) * p_expr**2
    E1 = sp.expand(-Da_p**2 - t**4 / c**2 + a_expr**2 + sp.Rational(1, 3) * a_expr**2 * (sp.Rational(1, 2) * Dp**2 + V_expr - 3))
    E2 = sp.expand(a_expr * (DDp + sp.Rational(9, 4) * p_expr) + 3 * Da_p * Dp)
    pc6 = sp.Poly(sp.Poly(E1, t).nth(6), L)
    sol_bf = sp.solve([sp.Poly(E1, t).nth(4), pc6.nth(0), pc6.nth(1), pc6.nth(2)],
                      [sp.Symbol('A2'), sp.Symbol('A3'), c_log, sp.Symbol('c_log2')])
    a_bf = a_expr.subs(sol_bf)
    integrand_bf = sp.expand(c * a_bf * (c**2 * a_bf**2 * V_expr - 3 * t**4))
    u0_bf = sp.simplify(sp.Poly(integrand_bf, t).nth(6))
    assert sp.simplify(u0_bf + alpha**2*c**3/4) == 0
    assert sp.simplify(sp.Poly(E2.subs(sol_bf), t).nth(3)) == 0
    E3 = -(D(Da_p)-Da_p) + a_expr*(V_expr-Dp**2)/3
    assert all(sp.simplify(sp.Poly(E3.subs(sol_bf), t).nth(i)) == 0 for i in range(7))
    print("=== m2=9/4 (exact BF bound, lam=3/2) ===")
    print("  A_3(L) =", sp.simplify((a_bf - 1 - sp.Symbol('A2').subs(sol_bf)*t**4) / t**6))
    print("  E2 at t^3 (should be 0) =", sp.simplify(sp.Poly(E2.subs(sol_bf), t).nth(3)))
    print("  [a*(a^2*V-3)]_{u^0} =", sp.simplify(u0_bf))

if __name__ == "__main__":
    main()

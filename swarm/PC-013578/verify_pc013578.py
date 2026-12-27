"""Symbolic and numerical checks for PC-013578.

Covers b = exp(i*theta) with 0 < |theta| < pi/2 (Q = 2*cos(theta) in (0, 2)),
plus boundary/reference checks at theta = 0 (Q = 2).

Run from this folder, alongside verify_legs.py and solution.md:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  NUMEXPR_NUM_THREADS=1 \
  python3 verify_pc013578.py
"""
import math
import mpmath as mp
import numpy as np
import sympy as sp

if __package__:
    from . import verify_legs
else:
    import verify_legs


# ==============================================================================
# Part A: Exact Symbolic Verification (SymPy)
# ==============================================================================
def kernel_identity(trace=False):
    """Reproduce the choice of Fourier variable and the phases in Lemma 3(4)."""
    s, t, u, z1, z2, z3, v = sp.symbols("s t u z1 z2 z3 v")
    e1, f1, d1, e2, f2, d2 = (sp.eye(6).col(i) for i in range(6))
    D, U = d1 + d2, f1 + e2
    ve, vf = d1 + e2, f2
    we, wf = e1 - ve, f1 + d2 - vf

    def bracket(a, b):
        return sp.expand(sum((a[j]+a[j+1])*b[j+2] - a[j+2]*(b[j]+b[j+1])
                             for j in (0, 3)))

    def product(*args):
        total = sum(args, sp.zeros(6, 1)).applyfunc(sp.expand)
        phase = sum(bracket(a, b) for i, a in enumerate(args) for b in args[i+1:])
        return total, sp.expand(phase)

    _, ph_in = product((s-t)*e1, t*d1, (u-t)*f1)
    assert sp.expand(ph_in + t*(u-s)) == 0
    assert bracket(D, we) == bracket(D, wf) == 0
    assert bracket(D, ve) == bracket(D, vf) == -1
    assert all(bracket(a, b) == 0 for a in (ve, we) for b in (vf, wf))
    # Moving the D halves outwards in the real formula cancels the input phase.
    ph_move = 2*bracket((s-t)*ve, t*D/2) + 2*bracket(t*D/2, (u-t)*vf)
    assert sp.expand(t*(u-s) + ph_move) == 0

    # v is the Fourier variable in the second use of (1.7).
    A, ph = product(t*D/2, (s-t)*ve, (s-z1)*we, -v*wf, (u-t)*vf, t*D/2)
    Sigma = z1 + z3
    shift = bracket(U, A)
    choice, = sp.solve(shift - Sigma, v)
    assert choice == t-z3 and sp.expand(t-u-choice) == z3-u
    if trace:
        print("Order of coefficients: e1, f1, d1, e2, f2, d2")
        print("First two transforms with v free:", list(A))
        print("[U,A]_0 =", shift)
        print("Trial v = z3-u gives", shift.subs(v, z3-u).expand(), "instead of", Sigma)
        print("Solving [U,A]_0 = z1+z3 gives v =", choice)
    A = A.subs(v, choice).applyfunc(sp.expand)
    assert list(A) == [s-z1, z3-t, z1, z1-t, u-z3, z3]
    ph12 = sp.expand((ph + (z1-s)*(t-s) + v*(t-u)).subs(v, choice))
    assert ph12 == 0 and bracket(U, A) == Sigma
    kappa = Sigma-z2-t
    final, extra = product(-kappa*U, A)
    ph3 = sp.expand(extra + kappa*Sigma)
    assert list(final) == [s-z1, z2-z1, z1, z2-z3, u-z3, z3]
    assert ph3 == 0

    # Log moduli in the q,lambda realization, in units of pi*delta.
    delta, X1, X2, X3, t0, s0, u0, q1, q2, l1, l2 = sp.symbols(
        "delta X1 X2 X3 t0 s u q1 q2 lambda1 lambda2", real=True)
    subst = {s:s0, u:u0, t:t0-3*sp.I*delta, z1:X1-sp.I*delta,
             z3:X3-sp.I*delta, z2:X2+2*sp.I*delta}
    P = A.dot(sp.Matrix([q1-z1/2-l1, q1-z1/2, 0, q2-z3/2-l2, q2-z3/2, 0]))
    modulus = sp.expand(-2 * sp.im(P.subs(subst).expand()) / delta)
    scalar = sp.expand(-sp.im((kappa*Sigma).subs(subst).expand()) / delta)
    assert modulus == 3*(X1+X3)-s0-u0+2*t0-6*q1-6*q2+2*l1+4*l2
    assert scalar == 3*(X1+X3)-2*X2-2*t0
    if trace:
        print("After two transforms:", list(A), "phase:", ph12)
        print("After three transforms:", list(final), "phase:", ph3)
        print("Weyl log modulus / (pi delta):", modulus)
        print("Third scalar log modulus / (pi delta):", scalar)


def part_a_symbolic():
    print("=" * 72)
    print("PART A: EXACT SYMBOLIC VERIFICATION (SYMPY)")
    print("=" * 72)

    # A1. Canonical Darboux unitaries V_1 (on L^2(R^2)) and V_2 (on L^2(R^3)).
    # Convention: [p_j, x_k] = delta_{jk} / (2 pi i), so 2 pi i [p_j, x_k] = delta_{jk}.
    def pbr(A, B, qs, ps):
        return sp.simplify(sum(
            sp.diff(A, pv) * sp.diff(B, qv) - sp.diff(A, qv) * sp.diff(B, pv)
            for qv, pv in zip(qs, ps)
        ))

    x1, x2, p1, p2 = sp.symbols("x1 x2 p1 p2")
    # V_1: (q, lam) coordinates on L^2(R^2)
    #   (V_1 psi)(q, lam) = int e^{2 pi i x1 (q - lam) + i pi x1^2} psi(x1, q) dx1
    # Differentiating the phase with respect to lam gives x1 = -plam.
    # Integration by parts in x1 then gives p1 = lam - q + plam.
    q, lam, r, pq, plam, pr = sp.symbols("q lam r pq plam pr")
    x1_v1 = -plam
    x2_v1 = q
    p1_v1 = -(q - lam) + plam
    p2_v1 = pq + plam
    qs2, ps2 = (q, lam), (pq, plam)
    xs_v1, ps_v1 = (x1_v1, x2_v1), (p1_v1, p2_v1)
    for i in range(2):
        for j in range(2):
            assert pbr(ps_v1[i], xs_v1[j], qs2, ps2) == (1 if i == j else 0)
            assert pbr(xs_v1[i], xs_v1[j], qs2, ps2) == 0
            assert pbr(ps_v1[i], ps_v1[j], qs2, ps2) == 0
    e_v1 = sp.simplify(-x1_v1 - p1_v1)
    f_v1 = sp.simplify(x2_v1)
    d_v1 = sp.simplify(-x1_v1 - p2_v1)
    lam_v1 = sp.simplify(x1_v1 + x2_v1 + p1_v1)
    # Check generator of U_{s,t,u} = e^{2pi i[(-x1-p1)s + (p1-x2-p2)t + x2 u]}
    assert e_v1 == q - lam
    assert f_v1 == q
    assert d_v1 == -pq
    assert lam_v1 == lam
    assert sp.simplify(p1_v1 - x2_v1 - p2_v1 - (d_v1 - e_v1 - f_v1)) == 0
    print("[A1] V_1 Darboux unitary: e=q-lam, f=q, d=-pq, central lam=lam  [PASS]")

    # A2. V_2 on K = L^2(R^3_{s,t,u}) -> L^2(R_q) x L^2(R_lam) x L^2(R_r)
    qs3, ps3 = (q, lam, r), (pq, plam, pr)
    alpha_v = -(pr - (pq + 2 * q - lam)) / 2
    beta_v = -(plam - q + (pq + 2 * q - lam) / 2)
    pa_v = r - q + lam / 2
    pb_v = lam
    t_v = r + q - lam / 2
    pt_v = (pr + (pq + 2 * q - lam)) / 2
    s_v, u_v = alpha_v + beta_v, alpha_v - beta_v
    ps_v, pu_v = (pa_v + pb_v) / 2, (pa_v - pb_v) / 2
    xs_v2, ps_v2 = (s_v, t_v, u_v), (ps_v, pt_v, pu_v)
    for i in range(3):
        for j in range(3):
            assert pbr(ps_v2[i], xs_v2[j], qs3, ps3) == (1 if i == j else 0)
            assert pbr(xs_v2[i], xs_v2[j], qs3, ps3) == 0
            assert pbr(ps_v2[i], ps_v2[j], qs3, ps3) == 0
    assert sp.simplify(t_v / 2 - ps_v - (q - lam)) == 0
    assert sp.simplify(t_v / 2 - pu_v - q) == 0
    assert sp.simplify(-(s_v + u_v) / 2 + t_v - ps_v - pt_v - pu_v - (-pq)) == 0
    assert sp.simplify((s_v + u_v) - (2 * q + pq - lam - pr)) == 0
    # Lemma 4(5): these GNS generators have no r or pr contribution.
    s0, t0, u0 = sp.symbols("s0 t0 u0")
    weyl_v2 = (t_v * (s0 + u0) / 2 - t0 * (s_v + u_v) / 2
               - s0 * ps_v - t0 * pt_v - u0 * pu_v)
    weyl_v1 = (s0 - t0)*e_v1 + (u0 - t0)*f_v1 + t0*d_v1
    assert sp.expand(weyl_v2 - weyl_v1) == 0
    assert not sp.expand(weyl_v2).has(r, pr)
    print("[A2] Weyl generators in V_2 and V_1 coincide, independent of r and pr  [PASS]")

    # Direct check using the integral kernels, independent of the transformed
    # generators above. Each phase below multiplies 2*pi*i. For V1 shift the
    # integration variable to y = x1 - s0 + t0 in V1 U_{s0,t0,u0}.
    y, a, c = sp.symbols("y a c")
    phase = (s0 + u0 - 2*t0)*(q - t0/2) - (s0 - t0)*lam

    def v1_phase(qval, x):
        return x*(qval - lam) + x**2/2

    x = y + s0 - t0
    u_phase = -s0*(x + (t0-s0)/2) + (u0-t0)*(q - t0/2)
    assert sp.expand(v1_phase(q, x) + u_phase - v1_phase(q-t0, y) - phase) == 0

    # V2 has integration variables alpha and beta. Substitute
    # alpha = a + (s0+u0)/2 and beta = c + (s0-u0)/2 in V2 pi(delta).
    def v2_phase(qval, alpha, beta):
        return -qval**2 + lam*qval - (r-qval+lam/2)*alpha - lam*beta

    alpha, beta = a + (s0+u0)/2, c + (s0-u0)/2
    assert sp.expand(alpha + beta - s0) == a+c
    assert sp.expand(alpha - beta - u0) == a-c
    gns_phase = (r + q - lam/2)*(s0+u0)/2 - t0*alpha
    residual = sp.expand(v2_phase(q, alpha, beta) + gns_phase - v2_phase(q-t0, a, c))
    assert residual == sp.expand(phase) and not residual.has(r)
    print("[A2] Direct V_1 and V_2 integral phases: differences 0, 0, same q-t_0 shift  [PASS]")
    # Verify KMS generator G_rho = 2q + pq - lam gives 2pi i [G_rho, (s-t)e+(u-t)f+td] = s+u
    s, t, u = sp.symbols("s t u")
    G_rho = 2 * q + pq - lam
    gen_U = (s - t) * (q - lam) + (u - t) * q + t * (-pq)
    assert sp.simplify(pbr(G_rho, gen_U, qs2, ps2) - (s + u)) == 0
    print("[A2] V_2 unitary (all 15 CCRs): e'=q-lam, f'=q, d'=-pq, V_2(s+u)V_2^*=2q+pq-lam-pr  [PASS]")

    # A3. Rank-1 unitary W_B pentagon identity and 6-leg coassociativity of Delta_D
    def adE(i, j, v, sgn=1, n=6):
        out = list(v)
        xi = v[2 * (i - 1)]
        pj = v[2 * (j - 1) + 1]
        out[2 * (j - 1)] += sgn * xi
        out[2 * (i - 1) + 1] -= sgn * pj
        return tuple(out)

    def apply_seq(seq, v, n=6):
        w = v
        for (i, j, sgn) in reversed(seq):
            w = adE(i, j, w, sgn, n)
        return w

    def comm_n(a, b, n):
        return sum(a[2 * j + 1] * b[2 * j] - a[2 * j] * b[2 * j + 1] for j in range(n))

    def basis(k, n=6):
        return tuple(1 if i == k else 0 for i in range(2 * n))

    def vec_d(d, n=4):
        out = [sp.Integer(0)] * (2 * n)
        for k, val in d.items():
            idx = 2 * (int(k[1:]) - 1) + (1 if k[0] == "p" else 0)
            out[idx] = sp.Integer(val)
        return tuple(out)

    # W_B pentagon: W_{23} W_{12} = W_{12} W_{13} W_{23}
    for k in range(6):
        v = basis(k, 3)
        assert apply_seq([(2, 3, 1), (1, 2, 1)], v, 3) == apply_seq([(1, 2, 1), (1, 3, 1), (2, 3, 1)], v, 3)
    arg12 = vec_d({"x1": 1, "p2": -1, "x2": -1}, 3)
    arg13 = vec_d({"x1": 1, "p3": -1, "x3": -1}, 3)
    arg23 = vec_d({"x2": 1, "p3": -1, "x3": -1}, 3)
    P_wb = adE(1, 2, arg23, -1, 3)
    X_wb = arg12
    assert comm_n(P_wb, X_wb, 3) == 1
    assert adE(2, 3, adE(1, 3, arg12, -1, 3), -1, 3) == X_wb
    assert adE(2, 3, arg13, -1, 3) == tuple(a + b for a, b in zip(X_wb, P_wb))
    assert arg23 == P_wb
    # Check the actual displayed W words, assuming (3.1). Checking the
    # linear shears alone would not verify the operator rearrangements.
    bad = verify_legs.verify()
    print(f"[A3] Lemma 3(2) words: L = V 31 -24, R = V  [PASS]  (old line fails on {bad}/729 mod 3 inputs)")
    # Delta_D(x) = Ad(W_{23}^* W_{31} W_{24}^*)(x_{34}) on generators (e, f, d)
    e3 = vec_d({"x3": -1, "p3": -1}, 4)
    f4 = vec_d({"x4": 1}, 4)
    d34 = vec_d({"x3": -1, "p4": -1}, 4)
    u31 = vec_d({"x3": 1, "p1": -1, "x1": -1}, 4)
    u24 = vec_d({"x2": 1, "p4": -1, "x4": -1}, 4)
    u23 = vec_d({"x2": 1, "p3": -1, "x3": -1}, 4)
    # W_{31} k3 W_{31}^* = E_{31} k3 E_{31}^* since Phi(u31) commutes with k3=-x3;
    # W_{24}^* l4 W_{24} = Phi(u24)^* (E_{24}^* l4 E_{24}) Phi(u24) = E_{24}^* l4 E_{24} since u24 commutes with l2+l4!
    assert comm_n(u31, vec_d({"x3": -1}, 4), 4) == 0
    assert comm_n(u24, adE(2, 4, vec_d({"p4": -1}, 4), -1, 4), 4) == 0
    # E_{23}^* (k1 + k3 + l2 + l4) E_{23} = k1 + l2 + k3 + l4 = d1 + d2!
    d_mid = adE(2, 4, adE(3, 1, d34, 1, 4), -1, 4)
    d_fin = adE(2, 3, d_mid, -1, 4)
    assert d_fin == vec_d({"x1": -1, "p2": -1, "x3": -1, "p4": -1}, 4)
    w_e = adE(2, 3, adE(3, 1, u31, 1, 4), -1, 4)
    v_e = adE(2, 3, adE(3, 1, e3, 1, 4), -1, 4)
    w_f = adE(2, 3, u24, -1, 4)
    v_f = adE(2, 3, adE(2, 4, f4, -1, 4), -1, 4)
    assert w_e == vec_d({"p1": -1, "p2": 1, "x3": 1, "p3": 1}, 4)  # e1 - d1 - e2
    assert v_e == vec_d({"x1": -1, "p2": -1, "x3": -1, "p3": -1}, 4)  # d1 + e2
    assert w_f == vec_d({"x2": 1, "x3": -1, "p4": -1, "x4": -1}, 4)  # f1 + d2 - f2
    assert v_f == vec_d({"x4": 1}, 4)  # f2
    assert (comm_n(w_e, v_e, 4), comm_n(w_f, v_f, 4), comm_n(u23, d_fin, 4)) == (1, -1, 2)
    assert (comm_n(u23, w_e, 4), comm_n(u23, v_e, 4), comm_n(u23, w_f, 4), comm_n(u23, v_f, 4)) == (-1, 1, 1, 0)
    # The outer generators e1 and f2 commute with u23.
    assert comm_n(u23, vec_d({"x1": -1, "p1": -1}, 4), 4) == 0
    assert comm_n(u23, vec_d({"x4": 1}, 4), 4) == 0
    print("[A3] W_B pentagon reduction and Delta_D(e, f, d) linear forms  [PASS]")

    # A4. Test the symmetric Weyl product and Fourier choices of Lemma 3(4).
    kernel_identity()
    print("[A4] Three binomial transforms: coefficients and moduli match, phases 0 and 0  [PASS]")

    # A5. Mazac (5.63), (5.64) == (5.71) via pentagon identity
    idx6 = {"s1": 0, "t1": 1, "u1": 2, "s2": 3, "t2": 4, "u2": 5,
            "ps1": 6, "pt1": 7, "pu1": 8, "ps2": 9, "pt2": 10, "pu2": 11}

    def v6(**kw):
        arr = [sp.Integer(0)] * 12
        for k, val in kw.items():
            arr[idx6[k]] = val
        return tuple(arr)

    def add6(*vs):
        return tuple(sp.expand(sum(x[i] for x in vs)) for i in range(12))

    def c6(a, b):
        return sum(a[j + 6] * b[j] - a[j] * b[j + 6] for j in range(6))

    a1 = v6(t1=sp.Rational(1, 2), ps1=-1)
    b1 = v6(s1=sp.Rational(1, 2), u1=sp.Rational(1, 2), t1=sp.Rational(-1, 2), ps1=1, pt1=1)
    c1 = v6(s1=sp.Rational(1, 2), u1=sp.Rational(1, 2), t1=-1, ps1=1, pt1=1, pu1=1)
    e1_g = v6(t1=sp.Rational(1, 2), ps1=-1)
    f1_g = v6(t1=sp.Rational(1, 2), pu1=-1)
    d1_g = v6(s1=sp.Rational(-1, 2), u1=sp.Rational(-1, 2), t1=1, ps1=-1, pt1=-1, pu1=-1)
    assert a1 == e1_g and b1 == add6(f1_g, tuple(-x for x in d1_g)) and c1 == tuple(-x for x in d1_g)
    X1 = add6(a1, v6(ps2=1, t2=sp.Rational(1, 2)))
    X2 = add6(a1, v6(ps2=1, s2=1, t2=sp.Rational(-1, 2)))
    ge = v6(t2=1, s2=-1)
    assert c6(ge, X2) == 1 and add6(X2, ge) == X1
    Y3 = add6(b1, v6(ps2=-1, t2=sp.Rational(-1, 2)))
    Y4 = add6(b1, v6(ps2=-1, pt2=-1, s2=sp.Rational(1, 2), u2=sp.Rational(1, 2), t2=sp.Rational(-1, 2)))
    Y5 = add6(b1, v6(ps2=-1, pt2=-1, s2=sp.Rational(1, 2), u2=sp.Rational(-1, 2), t2=sp.Rational(1, 2)))
    Y6 = add6(b1, v6(ps2=-1, s2=1, t2=sp.Rational(1, 2)))
    g1, g2, g3 = v6(t2=1, u2=-1), v6(s2=sp.Rational(1, 2), u2=sp.Rational(1, 2), pt2=-1), v6(s2=1, t2=1)
    assert c6(g3, Y3) == 1 and add6(Y3, g3) == Y6
    assert (c6(g2, Y3), c6(g2, Y6)) == (1, 0) and add6(Y3, g2) == Y4
    assert (c6(g1, Y3), c6(g1, Y4), c6(g1, Y6)) == (0, 1, 0) and add6(Y4, g1) == Y5
    print("[A5] Mazac (5.63) = (e', f'-d', -d') and (5.64) == (5.71) via pentagon  [PASS]")

    # A6. Exact merge of K_2(q) K_1(p) into G_T kernel KGT_true
    s1, t1, u1, s2, t2, u2, z, q_s, p_s, Q_s = sp.symbols("s1 t1 u1 s2 t2 u2 z q p Q")
    s1_a, t1_a, u1_a = s1 - s2, t1 - s2, u1 - s2
    ph_c = -s2 * (s1 + u1 - 2 * t1)
    s1_b, t1_b, u1_b = s1_a + q_s, t1_a + q_s, u1_a
    ph_b = q_s * (s1_a + u1_a - t1_a)
    s1_c, t1_c, u1_c = s1_b - p_s, t1_b, u1_b
    ph_a = p_s * t1_b
    s1d, t1d, u1d, t2d, zd = s2 - q_s + p_s, s2 - q_s, s2, t2 - sp.I * Q_s / 2, z - sp.I * Q_s / 2
    assert (sp.simplify(zd - t1d), sp.simplify(t1d - s1d)) == (z - sp.I * Q_s / 2 + q_s - s2, -p_s)
    assert (sp.simplify(zd - t2d), sp.simplify(t2d - u2)) == (z - t2, t2 - u2 - sp.I * Q_s / 2)
    assert (sp.simplify(zd + u1d), sp.simplify(t1d + t2d - u1d - zd)) == (z + s2 - sp.I * Q_s / 2, t2 - q_s - z)
    exp_Q = sp.expand((-Q_s / 2) * (s1 + u1 + s2 + u2) + (Q_s / 2) * (s1_c + u1_c)
                      + (Q_s / 2) * (s1d + u2) - (Q_s / 2) * (s1_c + u1_c) + (Q_s / 2) * (s1 + u1))
    assert sp.expand(exp_Q - Q_s * (p_s - q_s) / 2) == 0
    Om_val = (s1 + u1) * t1_c - t1 * (s1_c + u1_c)
    assert sp.expand(Om_val - (ph_c + ph_b + ph_a) - (s2 * (p_s + q_s) - p_s * q_s)) == 0

    ls_fn = sp.Function("ls")

    def lphi(w):
        return (ls_fn(w), sp.Rational(1, 24) * (Q_s ** 2 - 2) + sp.Rational(1, 2) * w ** 2)

    def lBb(x, y):
        return (ls_fn(x + sp.I * Q_s / 2) + ls_fn(y + sp.I * Q_s / 2) - ls_fn(x + y + sp.I * Q_s / 2), 0)

    def comb(terms):
        return (sp.expand(sum(sg * v[0] for sg, v in terms)), sp.expand(sum(sg * v[1] for sg, v in terms)))

    def canon_ls(expr):
        def repl(e):
            arg = sp.expand(e.args[0])
            return -ls_fn(-arg) if str(arg).startswith("-") else ls_fn(arg)
        return sp.expand(sp.expand(expr).replace(lambda x: x.func == ls_fn, repl))

    lhs_ls, lhs_ph = comb([
        (1, lphi(-q_s + sp.I * Q_s / 2)), (-1, lphi(p_s - sp.I * Q_s / 2)),
        (1, lphi(t2 - u2)), (-1, lphi(s2 - q_s + t2)),
        (1, lphi(s2 + z)), (-1, lphi(z - u2)),
        (1, lphi(z - s2 + q_s)), (-1, lphi(z - s2 + q_s - p_s)),
        (1, lBb(z - t2, t2 - q_s - z)),
        (1, (0, sp.I * Q_s * q_s - sp.I * Q_s * p_s - q_s * t2
             + 2 * p_s * (s2 - q_s + p_s / 2 - z / 2) - (z - t2) * (s2 + u2))),
    ])
    rhs_ls, rhs_ph = comb([
        (1, lBb(z - sp.I * Q_s / 2 + q_s - s2, -p_s)),
        (1, lBb(z - t2, t2 - u2 - sp.I * Q_s / 2)),
        (1, lBb(z + s2 - sp.I * Q_s / 2, t2 - q_s - z)),
        (1, (0, s2 * (p_s + q_s) - p_s * q_s - sp.I * Q_s * (p_s - q_s) / 2)),
    ])
    assert canon_ls(lhs_ls - rhs_ls) == 0 and sp.expand(lhs_ph - rhs_ph) == 0
    # Right-invariance involution P_0: (q, lam) -> (q - lam, -lam), pq -> pq
    assert sp.simplify((2 * (q - lam) + pq - (-lam)) - (2 * q + pq - lam)) == 0
    print("[A6] G_T kernel == K_2(q) K_1(p) (ls diff=0, phase diff=0), P_0 preserves rho  [PASS]")


    # A7. Real Jacobians and imaginary heights in Lemma 4(4)-(5).
    # Independent real parameters (in d ell order) before taking boundary values.
    v = (s2, u2, t2, z, q_s, p_s)
    old = sp.Matrix((s1d, zd, u2, t1d, u1d, t2d))  # (s,t,u,z1,z2,z3) of (3.4)
    pairs = sp.Matrix((zd - t1d, t1d - s1d, zd - t2d, t2d - u2,
                       zd + u1d, t1d + t2d - u1d - zd))
    jac_old = abs(old.jacobian(v).det())
    jac_pairs = abs(pairs.jacobian(v).det())
    assert (jac_old, jac_pairs) == (1, 2)
    eps, slack = sp.symbols("eps slack")
    A = (2*eps, 0, Q_s/2-eps, Q_s/2-3*eps, 3*eps, eps)
    B = (0, 0, eps, -eps, 3*eps, 4*eps)

    def heights(expressions, shift):
        subs = {x: sp.I * h for x, h in zip(v, shift)}
        return tuple(sp.expand(e.subs(subs) / sp.I) for e in expressions)

    assert heights(old, A) == (0, -3*eps, 0, -eps, 2*eps, -eps)
    # Second leg in Lemma 4(5). Put x2 = tilde x2 + (a,b,c).
    # Exponents in units of pi, including the T shift of K_2 and
    # the compensating prefactor exp(pi*Q*(s2+u2)/2).
    a, b, c = sp.symbols("a b c")
    assert sp.expand((t2 + b) - t2d - sp.I*Q_s/2) == b
    left = (sp.I*((s2 + u2)*(t2 + b) - t2d*(s2 + u2 + a + c))
            - Q_s*(a + c)/2 + Q_s*(s2 + u2)/2)
    right = sp.I*((s2 + u2)*b - t2*(a + c)) - Q_s*(a + c)
    assert sp.expand(left - right) == 0
    assert sp.expand(s1d - u1d) == p_s - q_s
    ah = heights(pairs, A)
    bh = heights(pairs, B)
    assert ah == (-2*eps, -eps, -2*eps, -eps, -eps, -eps)
    assert bh == (-Q_s/2+2*eps, -4*eps, -2*eps, -Q_s/2+eps, -Q_s/2-eps, -eps)
    # Every tube inequality is affine. Check the endpoints for Q = 40 eps + slack,
    # including slack = 0. A positive eps coefficient gives strictness there.
    for h in (ah, bh):
        for i in (0, 2, 4):
            for margin in (-h[i], -h[i+1], Q_s+h[i]+h[i+1]):
                m = sp.expand(margin.subs(Q_s, 40*eps + slack))
                a, c = m.coeff(eps), m.coeff(slack)
                assert m == a*eps + c*slack and a > 0 and c >= 0
    # Real Gaussian arguments of xi, f1 and f2 in (4.4).
    args = sp.Matrix((s1, t1, u1, s2, t2, u2, s1_c, t1_c, u1_c, s1d, z, u2))
    J = args.jacobian((s1, t1, u1) + v)
    assert J.rank() == 9
    print(f"[A7] Contours A, B: Jacobians {jac_old}, {jac_pairs}, strict tube margins, Gaussian rank {J.rank()}/9  [PASS]")


# ==============================================================================
# Part B: High-Precision Special Function Checks (mpmath, dps=35)
# ==============================================================================
def make_mp_phi(b, eps_frac=0.5, max_x=22.0, n_pts=400):
    Q = mp.re(b + 1 / b)
    eps = eps_frac * mp.pi * min(mp.re(b), mp.re(1 / b))
    # Composite trapezoidal rule on Im(x)=eps (exponentially convergent for analytic integrand)
    dt = max_x / n_pts
    nodes = [(-max_x + k * dt) + 1j * eps for k in range(2 * n_pts + 1)]
    wts = [mp.mpf("0.5") if (k == 0 or k == 2 * n_pts) else mp.mpf("1") for k in range(2 * n_pts + 1)]
    denom = [dt * w / (4 * mp.sinh(b * x) * mp.sinh(x / b) * x) for x, w in zip(nodes, wts)]

    def phi_strip(z):
        s = mp.mpc(0)
        for x, d in zip(nodes, denom):
            s += mp.exp(-2j * x * z) * d
        return mp.exp(s)

    def phi(z):
        z = mp.mpc(z)
        if mp.re(z) > 0:
            return mp.exp(1j * mp.pi / 12 * (Q ** 2 - 2) + 1j * mp.pi * z ** 2) / phi(-z)
        halfQ = Q / 2
        w = z
        fac = mp.mpc(1)
        while mp.im(w) >= 0.65 * halfQ:
            fac /= (1 + mp.exp(2 * mp.pi * b * (w - 0.5j * b)))
            w -= 1j * b
        while mp.im(w) <= -0.65 * halfQ:
            fac *= (1 + mp.exp(2 * mp.pi * b * (w + 0.5j * b)))
            w += 1j * b
        return fac * phi_strip(w)

    def s_b(z):
        return mp.exp(-1j * mp.pi / 24 * (Q ** 2 - 2) - 0.5j * mp.pi * z ** 2) * phi(z)

    def B_b(x, y):
        return s_b(x + 0.5j * Q) * s_b(y + 0.5j * Q) / s_b(x + y + 0.5j * Q)

    return phi, s_b, B_b, Q


def part_b_mpmath():
    print("\n" + "=" * 72)
    print("PART B: HIGH-PRECISION SPECIAL FUNCTION CHECKS (MPMATH, dps=35)")
    print("=" * 72)
    mp.mp.dps = 35
    print("[B1] phi_b, s_b identities (unitarity, reflection, func eqs, exact value & residue):")
    for theta in [0.3, 0.7, 1.2, -0.6]:
        b = mp.exp(1j * theta)
        Q_est = float(mp.re(b + 1 / b))
        max_x = min(140.0, 56.0 / (0.35 * Q_est)) if abs(theta) > 1.0 else 48.0 / Q_est
        n_pts = int(max_x * 16)
        phi, s_b, _, Q = make_mp_phi(b, max_x=max_x, n_pts=n_pts)
        phi_inv, _, _, _ = make_mp_phi(1 / b, max_x=max_x, n_pts=n_pts)
        x_r = mp.mpf("0.37")
        z = mp.mpc("0.23", "0.06")
        e_unit = abs(abs(phi(x_r)) - 1)
        e_sym = abs(phi(z) - phi_inv(z))
        e_refl = abs(s_b(z) * s_b(-z) - 1)
        e_conj = abs(s_b(z) * mp.conj(s_b(mp.conj(z))) - 1)
        e_feb = abs(phi(z - 0.5j * b) / phi(z + 0.5j * b) - (1 + mp.exp(2 * mp.pi * b * z)))
        e_feib = abs(phi(z - 0.5j / b) / phi(z + 0.5j / b) - (1 + mp.exp(2 * mp.pi * z / b)))
        e_val = abs(s_b(0.5j * (1 / b - b)) - b)
        w = mp.mpc("1e-12", "0")
        res_est = 2 * mp.pi * 1j * w * s_b(0.5j * Q + w)
        e_res = abs(res_est - 1)
        print(f"  theta={theta:+.2f} (Q={float(Q):.4f}): |phi|-1={float(e_unit):.2e}, sym={float(e_sym):.2e}, "
              f"refl={float(e_refl):.2e}, conj={float(e_conj):.2e}, fe_b={float(e_feb):.2e}, "
              f"fe_1/b={float(e_feib):.2e}, |s_b-b|={float(e_val):.2e}, |2pi i Res-1|={float(e_res):.2e}")


# ==============================================================================
# Part C: Fast Trapz Convergence Tables (numpy)
# ==============================================================================
def make_np_phi(b, N=1200, L=22.0):
    Q = (b + 1 / b).real
    eps = 0.35 * np.pi * min(b.real, (1 / b).real)
    ts = np.linspace(-L, L, 2 * N + 1)
    dt = ts[1] - ts[0]
    xs = ts + 1j * eps
    wt = np.ones_like(ts)
    wt[0] = wt[-1] = 0.5
    denom = dt * wt / (4.0 * np.sinh(b * xs) * np.sinh(xs / b) * xs)

    def phi_strip(z):
        return np.exp(np.dot(np.exp(-2j * xs * z), denom))

    def phi(z):
        zc = complex(z)
        if zc.real > 0:
            return np.exp(1j * np.pi / 12 * (Q ** 2 - 2) + 1j * np.pi * zc ** 2) / phi(-zc)
        halfQ = Q / 2.0
        w = zc
        fac = 1.0 + 0j
        while w.imag >= 0.65 * halfQ:
            fac /= (1.0 + np.exp(2 * np.pi * b * (w - 0.5j * b)))
            w -= 1j * b
        while w.imag <= -0.65 * halfQ:
            fac *= (1.0 + np.exp(2 * np.pi * b * (w + 0.5j * b)))
            w += 1j * b
        return fac * phi_strip(w)

    def s_b(z):
        return np.exp(-1j * np.pi / 24 * (Q ** 2 - 2) - 0.5j * np.pi * z ** 2) * phi(z)

    def B_b(x, y):
        return s_b(x + 0.5j * Q) * s_b(y + 0.5j * Q) / s_b(x + y + 0.5j * Q)

    return phi, s_b, B_b, Q


def part_c_convergence():
    print("\n" + "=" * 72)
    print("PART C: CONVERGENCE TABLES (FT, 1D QBT, DELTA LIMIT, PENTAGON, TRACE)")
    print("=" * 72)

    # C1. Exact FT of phi_b: phi_b(x)^{-1} = C_FT^{-1} int_{R+id} e^{2pi i xy - pi Q y} phi_b(-y+iQ/2) dy
    print("\n[C1] Exact FT of phi_b(x)^{-1} (x = 0.4 - 0.25*Q*i, delta = 0.1*Q):")
    for theta in [0.0, 0.3, 0.7, 1.1]:
        b = np.exp(1j * theta)
        N_p, L_p = (2200, 34.0) if theta >= 1.0 else (1400, 24.0)
        phi, _, _, Q = make_np_phi(b, N=N_p, L=L_p)
        d = 0.1 * Q
        x = 0.4 - 0.25j * Q
        exact = 1.0 / phi(x)
        C_inv = np.exp(1j * np.pi / 12 * (Q ** 2 + 1))
        errs = []
        for L in [6.0, 10.0, 14.0, 18.0, 22.0]:
            Ny = int(L * 60)
            ys = np.linspace(-L, L, 2 * Ny + 1)
            dy = ys[1] - ys[0]
            wt = np.ones_like(ys)
            wt[0] = wt[-1] = 0.5
            yc = ys + 1j * d
            vals = np.array([phi(-y + 0.5j * Q) for y in yc])
            est = C_inv * np.sum(wt * np.exp(2j * np.pi * x * yc - np.pi * Q * yc) * vals) * dy
            errs.append(f"L={int(L):2d}:{abs(est - exact)/abs(exact):.2e}")
        print(f"  theta={theta:.2f} (Q={Q:.4f}): " + "  ".join(errs))

    # C2. Exact 1D quantum binomial FT: int_{R-ie} e^{2pi i uw} B_b(u, 2t-u) du = phi_b(-w-t)/phi_b(-w+t)
    print("\n[C2] Exact 1D QBT FT (t = 0.35 - 0.12*Q*i, w = -0.2 + 0.05*Q*i):")
    for theta in [0.3, 0.7, 1.1]:
        b = np.exp(1j * theta)
        N_p, L_p = (2200, 34.0) if theta >= 1.0 else (1400, 24.0)
        phi, _, B_b, Q = make_np_phi(b, N=N_p, L=L_p)
        eps = 0.12 * Q
        t = 0.35 - 1j * eps
        w = -0.2 + 0.05j * Q
        exact = phi(-w - t) / phi(-w + t)
        errs = []
        for L in [4.0, 8.0, 12.0, 16.0]:
            Nu = int(L * 60)
            us = np.linspace(-L, L, 2 * Nu + 1)
            du = us[1] - us[0]
            wt = np.ones_like(us)
            wt[0] = wt[-1] = 0.5
            uc = us - 1j * eps
            vals = np.array([B_b(u, 2 * t - u) for u in uc])
            est = np.sum(wt * np.exp(2j * np.pi * uc * w) * vals) * du
            errs.append(f"L={int(L):2d}:{abs(est - exact)/abs(exact):.2e}")
        print(f"  theta={theta:.2f} (Q={Q:.4f}): " + "  ".join(errs))

    # C3. Quantum binomial delta limit (5.47) for independent eps1/eps2 ratios
    print("\n[C3] Quantum binomial delta limit (5.47) with f(x)=exp(-x^2)*(1 + 0.7*x + 0.3j*x^2):")
    b = np.exp(0.7j)
    _, _, B_b, Q = make_np_phi(b, N=1800, L=28.0)

    def f_d(x):
        return np.exp(-x ** 2) * (1.0 + 0.7 * x + 0.3j * x ** 2)

    for ratio in [1.0, 5.0, 0.2]:
        row = []
        for eps in [2e-2, 5e-3, 1e-3, 2e-4]:
            e1 = eps
            e2 = eps * ratio
            # Smooth sinh-graded substitution x = a*sinh(u) resolves the O(eps) peak and tail cleanly
            a = max(e1, e2)
            u_max = math.asinh(6.0 / a)
            Nu = 1600
            us = np.linspace(-u_max, u_max, 2 * Nu + 1)
            du = us[1] - us[0]
            wt = np.ones_like(us)
            wt[0] = wt[-1] = 0.5
            xg = a * np.sinh(us)
            jac = a * np.cosh(us)
            bs = np.array([B_b(x - 1j * e1, -1j * Q + 1j * (e1 + e2)) for x in xg])
            val = np.sum(wt * bs * f_d(xg) * jac) * du
            row.append(f"eps={eps:.0e}:{abs(val - 1.0):.2e}")
        print(f"  e2/e1={ratio:3.1f}: " + "  ".join(row))

    # C4. Direct FFT operator test of quantum pentagon identity on L^2(R)
    print("\n[C4] Direct FFT operator test of phi_b(p) phi_b(x) = phi_b(x) phi_b(x+p) phi_b(p) on L^2(R):")
    for theta in [0.0, 0.5, 1.0, 1.2]:
        b = np.exp(1j * theta)
        N_p, L_p = (1800, 30.0) if theta >= 1.0 else (1000, 20.0)
        phi, _, _, Q = make_np_phi(b, N=N_p, L=L_p)
        row = []
        for M, R in [(256, 8.0), (512, 10.0), (1024, 12.0)]:
            dx = 2 * R / M
            x = np.linspace(-R, R, M, endpoint=False)
            p = np.fft.fftfreq(M, d=dx)
            ph_x = np.array([phi(xx) for xx in x])
            ph_p = np.array([phi(pp) for pp in p])
            ep_p = np.exp(1j * np.pi * x ** 2)
            ep_m = np.conj(ep_p)
            psi = np.exp(-np.pi * (x - 0.3) ** 2 + 0.7j * x)
            psi /= np.linalg.norm(psi)
            lhs = np.fft.ifft(ph_p * np.fft.fft(ph_x * psi))
            t1 = np.fft.ifft(ph_p * np.fft.fft(psi))
            t2 = ep_m * np.fft.ifft(ph_p * np.fft.fft(ep_p * t1))
            rhs = ph_x * t2
            row.append(f"(M={M:4d},R={int(R):2d}):{np.linalg.norm(lhs - rhs):.2e}")
        print(f"  theta={theta:.2f} (Q={Q:.4f}): " + "  ".join(row))

    # C5. 2-line star-triangle pentagon identity and K_2(q) K_1(p) / KGT_true
    print("\n[C5] K_2(q) K_1(p) / KGT_true convergence in r-cutoff L:")
    for theta in [0.0, 0.5, 0.7, 1.2]:
        b = np.exp(1j * theta)
        N_p, L_p = (2400, 38.0) if theta >= 1.0 else (1400, 24.0)
        phi, _, B_b, Q = make_np_phi(b, N=N_p, L=L_p)
        d = 0.1 * Q
        qc = 0.4 + 3.0j * d
        pc = 0.25 + 2.0j * d
        C_ft = np.exp(-1j * np.pi * (Q ** 2 + 1) / 12)
        s2, t2, u2, z = 0.3, 0.5, 0.1, 0.2
        t2c, zc, m = t2 + 1j * d, z - 1j * d, 0.5 * (s2 + u2)
        KGT_val = (np.exp(1j * np.pi * (s2 * (pc + qc) - pc * qc) + 0.5 * np.pi * Q * (pc - qc))
                   * B_b(zc - 0.5j * Q + qc - s2, -pc)
                   * B_b(zc - t2c, t2c - u2 - 0.5j * Q)
                   * B_b(zc + s2 - 0.5j * Q, t2c - qc - zc))
        k1 = (C_ft * np.exp(np.pi * Q * pc) / phi(pc - 0.5j * Q)
              * phi(zc - (s2 - qc)) * np.exp(2j * np.pi * pc * ((s2 - qc) + 0.5 * pc - 0.5 * zc))
              / phi(zc - (s2 - qc) - pc))
        Ls = [6.0, 10.0, 14.0, 18.0, 22.0] if theta < 1.0 else [10.0, 16.0, 22.0, 28.0]
        row = []
        for L in Ls:
            Nr = int(L * 80)
            rs = np.linspace(-L, L, 2 * Nr + 1)
            dr = rs[1] - rs[0]
            wt = np.ones_like(rs)
            wt[0] = wt[-1] = 0.5
            y, yp = rs - t2c, rs - zc
            k_left = C_ft * np.exp(-2j * np.pi * (m + 0.5 * qc) * y - np.pi * Q * y) / np.array([phi(-yy - 0.5j * Q) for yy in y])
            k_right = (1 / C_ft) * np.exp(2j * np.pi * (m - 0.5 * qc) * yp - np.pi * Q * yp) * np.array([phi(-yy + 0.5j * Q) for yy in yp])
            mid = np.array([phi(s2 + r) / phi(s2 - qc + r) for r in rs])
            r_int = np.sum(wt * k_left * mid * k_right) * dr
            k2 = ((1 / C_ft) * np.exp(-np.pi * Q * qc) * phi(-qc + 0.5j * Q)
                  * phi(t2c - u2) * np.exp(-1j * np.pi * qc * t2c) * r_int / phi(zc - u2))
            row.append(f"L={int(L):2d}:{abs(k2 * k1 / KGT_val - 1):.2e}")
        print(f"  theta={theta:.2f} (Q={Q:.4f}): " + "  ".join(row))

    # C6. Direct trace formula int_R Tr(rho_lam^{1/2} pi_lam(F) rho_lam^{1/2}) dlam = F(0, -iQ, 0)
    print("\n[C6] Direct trace integral vs F(0, -iQ, 0) (non-even Gaussian F):")
    for Q_val in [0.7, 1.4, 1.9]:
        def F_test(s, t, u):
            return np.exp(-1.3 * (s - 0.2) ** 2 - 1.1 * (t + 0.3) ** 2 - 1.7 * (u - 0.15) ** 2 - 0.3 * (s * t + 0.2 * t * u))
        ex = F_test(0.0, -1j * Q_val, 0.0)
        row = []
        for R, M in [(4.0, 31), (4.0, 41), (4.0, 61), (4.0, 81)]:
            g = np.linspace(-R, R, M)
            h = g[1] - g[0]
            S, U = np.meshgrid(g, g, indexing="ij")
            Fsu = F_test(S, -1j * Q_val, U)
            # Analytically verified cancellation:
            # exp(-2pi Q lam + 2pi i((q-iQ/2)^2-(q+iQ/2)^2) - 2pi i(s+iQ)lam + 2pi i(s+u+2iQ)q)
            #   = exp(2pi i (s*(q-lam) + u*q))
            Kq = np.sum(np.exp(2j * np.pi * g[:, None, None] * (S + U)[None, :, :]), axis=0) * h
            Kl = np.sum(np.exp(-2j * np.pi * g[:, None, None] * S[None, :, :]), axis=0) * h
            tot = np.sum(Fsu * Kq * Kl) * h * h
            row.append(f"M={M:2d}:{abs(tot - ex):.2e}")
        print(f"  Q={Q_val:.1f} (|F(0,-iQ,0)|={abs(ex):.4f}): " + "  ".join(row))


if __name__ == "__main__":
    part_a_symbolic()
    part_b_mpmath()
    part_c_convergence()
    print("\nALL CHECKS COMPLETED.")

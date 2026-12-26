#!/usr/bin/env python3
"""Four-point double box, seven cut only.

The top block uses eps^4 s^2 times (t I[1], I[z8]). Compute its
intersections, dual cocycles, differential equations and insertions.
Compare the leading pole of the pairing and four ordinary residues.
There is no full eight-master or contour construction here.
"""
import json
from pathlib import Path
import sympy as sp
from baikov_intersection import (
    intersection_matrix_multivar,
    critical_point_localization,
)

HERE = Path(__file__).resolve().parent


def compute_db_baikov_and_mu():
    s, t, eps = sp.symbols("s t eps")
    z1, z2, z3, z4, z5, z6, z7, z8, z9 = sp.symbols("z1:10")
    k1sq = -z1
    k1p1 = sp.Rational(1, 2) * (-z2 + z1)
    k1p2 = sp.Rational(1, 2) * (-z3 + z2 - s)
    k1p4 = sp.Rational(1, 2) * (z8 - z1)
    k1p3 = -k1p1 - k1p2 - k1p4
    k2sq = -z4
    k2p1 = sp.Rational(1, 2) * (-z9 + z4)
    k2p4 = sp.Rational(1, 2) * (z6 - z4)
    k2p12 = sp.Rational(1, 2) * (-z5 + z4 - s)
    k2p2 = k2p12 - k2p1
    k2p3 = -k2p12 - k2p4
    k1k2 = sp.Rational(1, 2) * (z7 - z1 - z4)

    p_dots = sp.Matrix([
        [0, s / 2, (-s - t) / 2],
        [s / 2, 0, t / 2],
        [(-s - t) / 2, t / 2, 0],
    ])
    sub0 = {z1: 0, z2: 0, z3: 0, z4: 0, z5: 0, z6: 0, z7: 0}
    G5 = sp.Matrix([
        [p_dots[0, 0], p_dots[0, 1], p_dots[0, 2], k1p1, k2p1],
        [p_dots[1, 0], p_dots[1, 1], p_dots[1, 2], k1p2, k2p2],
        [p_dots[2, 0], p_dots[2, 1], p_dots[2, 2], k1p3, k2p3],
        [k1p1, k1p2, k1p3, k1sq, k1k2],
        [k2p1, k2p2, k2p3, k1k2, k2sq],
    ]).subs(sub0)
    B_db = sp.factor(G5.det())
    G3 = sp.factor(p_dots.det())
    G3_inv = p_dots.inv()
    v1 = sp.Matrix([k1p1, k1p2, k1p3]).subs(sub0)
    v2 = sp.Matrix([k2p1, k2p2, k2p3]).subs(sub0)
    mu11 = sp.factor((v1.T * G3_inv * v1)[0, 0] - k1sq.subs(sub0))
    mu22 = sp.factor((v2.T * G3_inv * v2)[0, 0] - k2sq.subs(sub0))
    mu12 = sp.factor((v1.T * G3_inv * v2)[0, 0] - k1k2.subs(sub0))
    det_mu = sp.factor(mu11 * mu22 - mu12**2)
    assert sp.simplify(det_mu - B_db / G3) == 0

    # Also verify exact Jacobian of (z1..z9) vs (k1.p1, k1.p2, k1.p3, k2.p1, k2.p2, k2.p3, k1^2, k2^2, k1.k2)
    sp_vars = [k1sq, k1p1, k1p2, k1p3, k2sq, k2p1, k2p2, k2p3, k1k2]
    z_vars = [z1, z2, z3, z4, z5, z6, z7, z8, z9]
    J_inv = sp.Matrix(sp_vars).jacobian(z_vars).det()
    assert abs(J_inv) == sp.Rational(1, 2**7)  # constant, independent of s, t, z!

    # Check reduced polynomial F = z8 * z9 * Q(z8, z9), Q = z8*z9 - s*z8 - s*z9 - s*t
    Q = z8 * z9 - s * z8 - s * z9 - s * t
    assert sp.expand(B_db - s * z8 * z9 * Q / 16) == 0
    return {
        "B_db": B_db,
        "G3": G3,
        "Q": Q,
        "mu11": mu11,
        "mu22": mu22,
        "mu12": mu12,
        "det_mu": det_mu,
        "jacobian_det": str(J_inv),
    }


def critical_points_db(s, t, z8, z9, Q):
    """
    Solve d log(z8 * z9 * Q) = 0 for generic s, t.
    Note: for ANY nonzero gamma = -1 - eps, crit points of gamma * d log(z8*z9*Q) are
    independent of gamma! Count must equal |chi(X_db)| = 2.
    """
    logB = sp.log(z8) + sp.log(z9) + sp.log(Q)
    eq1 = sp.numer(sp.cancel(sp.diff(logB, z8)))
    eq2 = sp.numer(sp.cancel(sp.diff(logB, z9)))
    # Factor out trivial z8=0, z9=0 (on boundary, excluded from X_db)
    sols = sp.solve([eq1, eq2], [z8, z9], dict=True)
    interior = []
    for sol in sols:
        z8v = sp.factor(sol[z8])
        z9v = sp.factor(sol[z9])
        if z8v != 0 and z9v != 0 and sp.simplify(Q.subs({z8: z8v, z9: z9v})) != 0:
            interior.append((z8v, z9v))
    return interior


def check_dual_pairing_and_de(info):
    s, t, eps = sp.symbols("s t eps")
    z8, z9 = sp.symbols("z8 z9")
    Q = info["Q"]
    # Shift the integer part of the Baikov power into the forms.
    crit = critical_points_db(s, t, z8, z9, Q)
    print("Critical points of log B_db (should be 2):", crit)
    assert len(crit) == 2

    psi1 = s * t / (z8 * z9 * Q)
    psi2 = s / (z9 * Q)
    psi3 = s / (z8 * Q)  # = s^2 * I_db[z9], symmetric to psi2!

    def dlog_wedge(f, g):
        return sp.cancel((f.diff(z8)*g.diff(z9)-f.diff(z9)*g.diff(z8))/(f*g))
    assert sp.cancel(dlog_wedge(Q, (z9-s)/z9) - psi2) == 0
    assert sp.cancel(dlog_wedge(z8/Q, z9/(z9+t)) + psi1) == 0
    print("Verified psi1 = -dlog(z8/Q) ^ dlog(z9/(z9+t))")
    print("Verified psi2 = dlog(Q) ^ dlog((z9-s)/z9)")

    w_red_8 = sp.cancel(-eps * sp.diff(sp.log(z8 * z9 * Q), z8))
    w_red_9 = sp.cancel(-eps * sp.diff(sp.log(z8 * z9 * Q), z9))
    e1_red = [1 / (z8 * Q)]

    # Use the same rational representatives in the two opposite twists.
    C_2x2 = intersection_matrix_multivar(
        [w_red_8, w_red_9], [z8, z9], [e1_red], [e1_red], [psi1, psi2], [psi1, psi2]
    )
    assert C_2x2 == sp.Matrix([[3,-1],[-1,0]]) / eps**2
    print("Exact 2x2 intersection matrix C = <psi_J | psi_K>_{w_red}:")
    for i in range(2):
        for j in range(2):
            print(f"  C[{i+1},{j+1}] = {sp.factor(C_2x2[i, j])}")

    # Cross-check against critical-point localization!
    # Cross-check against critical-point localization at exact rational-sqrt points
    # (s=1, t=2 => sqrt(9s^2+8st) = 5; s=1, t=5 => sqrt(49) = 7; s=2, t=9 => sqrt(180) skip -> s=3, t=27/8!)
    diff_loc = sp.zeros(2, 2)
    loc_samples = []
    for sv, tv, ev in [(sp.Integer(1), sp.Integer(2), sp.Rational(1, 5)),
                       (sp.Integer(1), sp.Integer(5), sp.Rational(3, 7)),
                       (sp.Integer(1), sp.Integer(9), sp.Rational(2, 9))]:
        sub_kin = {s: sv, t: tv, eps: ev}
        crit_pt = [(a.subs(sub_kin), b.subs(sub_kin)) for a, b in crit]
        C_l = critical_point_localization(
            [w_red_8.subs(sub_kin), w_red_9.subs(sub_kin)],
            [z8, z9],
            [psi1.subs(sub_kin), psi2.subs(sub_kin)],
            [psi1.subs(sub_kin), psi2.subs(sub_kin)],
            crit_pt,
        )
        C_ref = C_2x2.subs(sub_kin)
        for i in range(2):
            for j in range(2):
                # Fast exact check: radsimp for rational or small quadratic surd
                diff_expr = sp.expand(sp.radsimp(C_l[i, j] - C_ref[i, j]))
                if diff_expr != 0:
                    diff_expr = sp.simplify(diff_expr)
                if diff_expr != 0:
                    diff_loc[i, j] = diff_expr
        loc_samples.append({
            "s": int(sv), "t": int(tv), "eps": str(ev),
            "C_loc": [[str(sp.expand(sp.radsimp(C_l[i, j]))) for j in range(2)] for i in range(2)],
        })
    C_loc = loc_samples[0]["C_loc"]
    print("Critical-point localization C_loc at (s=1,t=2,eps=1/5):", C_loc)
    assert diff_loc == sp.zeros(2, 2), f"Localization mismatch: {diff_loc}"
    print("C_2x2 - C_loc (exact at 3 rational points) = 0!")

    # Check symmetry: psi_3 = s/(z8*Q) (i.e. z9 numerator) equals psi_2 in H^2(X_db, nabla_w)!
    # Compute <psi_3 - psi_2 | psi_K> = 0!
    M_sym_check = intersection_matrix_multivar(
        [w_red_8, w_red_9], [z8, z9], [e1_red], [e1_red], [psi3 - psi2], [psi1, psi2]
    )
    print("Check z9 == z8 on 7-cut (<psi3 - psi2 | psi1, psi2>) =", M_sym_check)
    assert M_sym_check[0, 0] == 0 and M_sym_check[0, 1] == 0

    # Check dual basis Omega_J = sum_L (C_2x2^(-1))^T_{JL} psi_L  (so <psi_K | Omega_J> = delta_KJ)
    #   <psi_K | Omega_J> = delta_{KJ}  <=>  Omega_J = sum_L psi_L * (C^{-1})_{LJ}
    C_inv = C_2x2.inv().applyfunc(sp.factor)
    Omega = [sp.factor(C_inv[0, j] * psi1 + C_inv[1, j] * psi2) for j in range(2)]
    print("Explicit dual D-dim cocycles Omega_J (so <psi_K | Omega_J> = delta_KJ):")
    for j in range(2):
        print(f"  Omega_{j+1} = {sp.factor(Omega[j])}")
    # Verify diagonal pairing explicitly!
    diag = intersection_matrix_multivar(
        [w_red_8, w_red_9], [z8, z9], [e1_red], [e1_red], [psi1, psi2], Omega
    )
    assert diag == sp.eye(2), f"Diagonal pairing failed: {diag}"
    print("Verified <psi_K | Omega_J> == I_2 for generic s, t, eps.")

    # Check exact 2x2 DE matrix wrt s and t directly from Baikov twisted cohomology!
    # Recall full prefactor in U_db: (t*(s+t))^eps * (z8*z9*Q)^(-eps) * psi_K
    # (the factor s^(-1) is already absorbed into psi_1 = s*t/(z8*z9*Q) and psi_2 = s/(z9*Q)!)
    log_U_pref = eps * sp.log(t * (s + t))
    log_B = -eps * sp.log(z8 * z9 * Q)

    def de_matrix(var):
        nab_psi = [
            sp.cancel(sp.diff(pk, var) + (sp.diff(log_U_pref + log_B, var)) * pk)
            for pk in (psi1, psi2)
        ]
        M = intersection_matrix_multivar(
            [w_red_8, w_red_9], [z8, z9], [e1_red], [e1_red], nab_psi, Omega
        )
        return M.applyfunc(sp.factor)

    As = de_matrix(s)
    At = de_matrix(t)
    print("=== 2x2 DE matrix d[f1, f2]/ds = As * [f1, f2] (computed from intersection numbers!) ===")
    print("As =", As)
    print("=== 2x2 DE matrix d[f1, f2]/dt = At * [f1, f2] ===")
    print("At =", At)

    # Check whether As, At are strictly proportional to eps!
    As_over_eps = As.applyfunc(lambda e: sp.factor(e / eps))
    At_over_eps = At.applyfunc(lambda e: sp.factor(e / eps))
    is_eps_form = all(eps not in e.free_symbols for e in As_over_eps) and all(
        eps not in e.free_symbols for e in At_over_eps
    )
    print("Is [psi1, psi2] STRICTLY canonical eps-form?", is_eps_form)

    # If not, test linear shift f2 -> f2 + c * f1 (recall Henn 1304.1806 eq. (7)!)
    # Actually compare with exact dlog(s), dlog(t), dlog(s+t) coefficients:
    # Let's extract the exact matrix A_tilde = a_s log(s) + a_t log(t) + a_u log(s+t)!
    def fit_dlog(Ms, Mt):
        # Solve Ms = a_s/s + a_u/(s+t), Mt = a_t/t + a_u/(s+t)
        a_s = sp.zeros(2, 2)
        a_t = sp.zeros(2, 2)
        a_u = sp.zeros(2, 2)
        for i in range(2):
            for j in range(2):
                # Multiply Ms by s*(s+t): a_s*(s+t) + a_u*s
                ps = sp.Poly(sp.expand(sp.cancel(Ms[i, j] * s * (s + t))), s, t)
                pt = sp.Poly(sp.expand(sp.cancel(Mt[i, j] * t * (s + t))), s, t)
                # Extract coefficients
                as_val = ps.coeff_monomial(t)
                au_val = ps.coeff_monomial(s) - as_val
                at_val = pt.coeff_monomial(s)
                au_val2 = pt.coeff_monomial(t) - at_val
                assert sp.simplify(au_val - au_val2) == 0, f"Inconsistent dlog at ({i},{j}): {Ms[i,j]}, {Mt[i,j]}"
                assert sp.simplify(Ms[i, j] - (as_val / s + au_val / (s + t))) == 0
                assert sp.simplify(Mt[i, j] - (at_val / t + au_val / (s + t))) == 0
                a_s[i, j] = as_val
                a_t[i, j] = at_val
                a_u[i, j] = au_val
        return a_s, a_t, a_u

    assert is_eps_form
    if is_eps_form:
        a_s, a_t, a_u = fit_dlog(As_over_eps, At_over_eps)
        print("EXACT dlog DE matrices (d[f1,f2] = eps*(a_s dlog s + a_t dlog t + a_u dlog(s+t)) [f1,f2]):")
        print("  a_s =", a_s.tolist())
        print("  a_t =", a_t.tolist())
        print("  a_u =", a_u.tolist())

        # Check integrability [A_s, A_t] = 0 and d_t A_s - d_s A_t = 0
        comm = (As * At - At * As).applyfunc(sp.simplify)
        curv = (As.applyfunc(lambda e: sp.diff(e, t)) - At.applyfunc(lambda e: sp.diff(e, s)) + As * At - At * As).applyfunc(sp.simplify)
        assert curv == sp.zeros(2, 2), f"Zero curvature failed: {curv}"
        print("Zero-curvature (integrability) check PASS!")
    else:
        a_s = a_t = a_u = None

    # Now compute exact decomposition of EXTRA-DIM mu_tilde insertions in terms of [f1, f2]!
    #   mu_tilde_11, mu_tilde_22, mu_tilde_12, det(mu_tilde)
    # Using exact pairing <psi(N) | Omega_J>_w!
    mu11, mu22, mu12, det_mu = info["mu11"], info["mu22"], info["mu12"], info["det_mu"]
    # Normalize to be dimensionless (same mass dim as f1 = s^2*t*I[1] and f2 = s^2*I[z8]):
    #   mu_ab has dim 2 -> multiply by s^2 (same as z8!)
    #   det(mu_tilde) has dim 4 -> multiply by s (same as s*det_mu -> dim 6? Wait: I[1] has dim -6-4eps, so s*I[det_mu] has dim -4-4eps! Wait: I[det_mu] has dim 4-6-4eps = -2-4eps, so s*I[det_mu] has dim -4eps!)
    mu_forms = {
        "s^2*I[mu_tilde_11]": s * mu11 / (z8 * z9 * Q),
        "s^2*I[mu_tilde_22]": s * mu22 / (z8 * z9 * Q),
        "s^2*I[mu_tilde_12]": s * mu12 / (z8 * z9 * Q),
        "s*I[det(mu_tilde)]": det_mu / (z8 * z9 * Q),
    }
    mu_decomp = {}
    print("=== Exact decomposition of extra-dim mu_tilde insertions on 7-cut into [f1, f2] ===")
    for label, pf in mu_forms.items():
        coeffs = intersection_matrix_multivar(
            [w_red_8, w_red_9], [z8, z9], [e1_red], [e1_red], [pf], Omega
        )
        c1 = sp.factor(coeffs[0, 0])
        c2 = sp.factor(coeffs[0, 1])
        # Note: coeffs are in units of [s^2*t*I[1], s^2*I[z8]] (since eps^4 cancels on both sides!)
        print(f"  {label} = ({c1}) * (s^2 t I[1]) + ({c2}) * (s^2 I[z8])")
        mu_decomp[label] = {"coeff_f1": str(c1), "coeff_f2": str(c2)}

    # Check exact pure UT normalization for I[det(mu_tilde)]!
    # Notice if s*I[det(mu_tilde)] = c1*(s^2*t*I[1]) + c2*(s^2*I[z8]), check what happens as eps -> 0!
    # In our twist: det(mu_tilde) = -z8*z9*Q / (4*t*(s+t)) -> multiplying (z8*z9*Q)^(-1-eps) by det(mu_tilde)
    # gives -(1/(4*t*(s+t))) * (z8*z9*Q)^(-eps), which IS a regular form at z8=0, z9=0, Q=0!
    # Therefore EVERY local 4D residue at z8=0, z9=0, Q=0 annihilates it identically!
    return {
        "crit_pts": [[str(a), str(b)] for a, b in crit],
        "C_2x2": [[str(sp.factor(C_2x2[i, j])) for j in range(2)] for i in range(2)],
        "C_loc": C_loc,
        "C_loc_samples": loc_samples,
        "C_2x2_minus_C_loc": [[str(diff_loc[i, j]) for j in range(2)] for i in range(2)],
        "Omega_1": str(Omega[0]),
        "Omega_2": str(Omega[1]),
        "is_eps_form": is_eps_form,
        "As": [[str(As[i, j]) for j in range(2)] for i in range(2)],
        "At": [[str(At[i, j]) for j in range(2)] for i in range(2)],
        "a_s": a_s.tolist() if a_s is not None else None,
        "a_t": a_t.tolist() if a_t is not None else None,
        "a_u": a_u.tolist() if a_u is not None else None,
        "mu_decomp": mu_decomp,
        "psi1_str": str(psi1),
        "psi2_str": str(psi2),
        "C_2x2_raw": C_2x2,
        "Omega_raw": Omega,
        "a_s_raw": a_s,
        "a_t_raw": a_t,
        "a_u_raw": a_u,
    }


def check_scaling_and_residues(res_2x2):
    """Test mass scaling and four ordered, untwisted residues."""
    s,t,eps = sp.symbols("s t eps")
    a_s, a_t, a_u = res_2x2["a_s_raw"], res_2x2["a_t_raw"], res_2x2["a_u_raw"]
    print("=== Scaling of the two-dimensional block (x=t/s) ===")
    # In x = t/s (setting s = 1, t = x): d/dx = a_t / x + a_u / (1 + x)
    # Scaling in s: a_s + a_t + a_u should equal -2 * I_2 (since I_db has mass dim (-s)^(-2eps)!)
    scaling = (a_s + a_t + a_u).applyfunc(sp.simplify)
    print("  a_s + a_t + a_u =", scaling.tolist())
    assert scaling == -2 * sp.eye(2), f"Scaling mismatch: {scaling}"
    print("  EXACT mass-dimension scaling (-s)^(-2eps) verified!")
    print("  A_0 (dlog x = dlog(t/s)) =", a_t.tolist())
    print("  A_1 (dlog(1+x) = dlog((s+t)/s)) =", a_u.tolist())

    z8, z9 = sp.symbols("z8 z9")
    Q = z8 * z9 - s * z8 - s * z9 - s * t
    psi1 = s * t / (z8 * z9 * Q)
    psi2 = s / (z9 * Q)

    def iterated_res(f, v1, p1, v2, p2):
        if p1 is sp.oo:
            w = sp.Dummy("w1")
            r1 = sp.residue(sp.cancel(f.subs(v1, 1 / w) * (-1 / w**2)), w, 0)
        else:
            r1 = sp.residue(f, v1, p1)
        if p2 is sp.oo:
            w = sp.Dummy("w2")
            return sp.simplify(sp.residue(sp.cancel(r1.subs(v2, 1 / w) * (-1 / w**2)), w, 0))
        return sp.simplify(sp.residue(r1, v2, p2))

    det_mu = -z8 * z9 * Q / (4 * t * (s + t))
    psi_det = sp.cancel(det_mu / (z8 * z9 * Q))  # = -1/(4t(s+t)), constant coefficient

    # LS1: (z8=0, z9=0)
    ls1 = [iterated_res(f, z8, 0, z9, 0) for f in (psi1, psi2, psi_det)]
    # LS2: (z8=oo, z9=s) (first Res_{z8=oo}, then Res_{z9=s})
    ls2 = [iterated_res(f, z8, sp.oo, z9, s) for f in (psi1, psi2, psi_det)]
    # Also check LS3: (z8=-t, z9=0) (symmetric partner of z8=0, z9=-t!)
    ls3 = [iterated_res(f, z9, 0, z8, -t) for f in (psi1, psi2, psi_det)]
    # Also check LS4: (z8=0, z9=-t)
    ls4 = [iterated_res(f, z8, 0, z9, -t) for f in (psi1, psi2, psi_det)]
    C_2x2 = res_2x2["C_2x2_raw"]
    # Recall <psi_K | Omega_J> = delta_KJ, and C_2x2 ~ O(1/eps^2)!
    # Multiply C_2x2 by eps^2 and take eps -> 0!
    eps2_C_lim = C_2x2.applyfunc(lambda e: sp.simplify((eps**2 * e).subs(eps, 0)))
    print("=== Leading 1/eps^2 limit of C_2x2 = <psi_J | psi_K>_w ===")
    print("  lim_{eps->0} eps^2 C_2x2 =", eps2_C_lim.tolist())
    # Compare with LS1 = Res_{z8=0, z9=0} and LS2 = Res_{z8=oo, z9=s}!
    print("  4D LS1 (z8=0, z9=0)  [psi1, psi2, det_mu] =", ls1)
    print("  4D LS2 (z8=oo, z9=s) [psi1, psi2, det_mu] =", ls2)
    print("  4D LS3 (z9=0, z8=-t) [psi1, psi2, det_mu] =", ls3)
    print("  4D LS4 (z8=0, z9=-t) [psi1, psi2, det_mu] =", ls4)
    assert ls1 == [-1, 0, 0]
    assert ls2 == [0, -1, 0]
    assert ls3 == [1, -1, 0]
    assert ls4 == [1, 0, 0]
    return {
        "scaling_check": "a_s + a_t + a_u = -2 * I_2 (EXACT)",
        "eps2_C_lim": [[str(eps2_C_lim[i, j]) for j in range(2)] for i in range(2)],
        "ls1_z8_0_z9_0": [str(v) for v in ls1],
        "ls2_z8_oo_z9_s": [str(v) for v in ls2],
        "ls3_z9_0_z8_mt": [str(v) for v in ls3],
        "ls4_z8_0_z9_mt": [str(v) for v in ls4],
    }


def main():
    info = compute_db_baikov_and_mu()
    print("=== 4-PT DOUBLE-BOX BAIKOV ===")
    for k in ("B_db", "G3", "mu11", "mu22", "mu12", "det_mu", "jacobian_det"):
        print(f"  {k} = {info[k]}")

    res_2x2 = check_dual_pairing_and_de(info)
    res_4d = check_scaling_and_residues(res_2x2)

    out = {
        "status": "ALL_PASS",
        "baikov": {k: str(v) for k, v in info.items()},
        "de_and_duals": {k: v for k, v in res_2x2.items() if not k.endswith("_raw")},
        "limit_4d": res_4d,
    }
    with open(HERE / "out_02_4pt_doublebox.json", "w") as f:
        json.dump(out, f, indent=2, default=str)
    print("\nSaved out_02_4pt_doublebox.json")


if __name__ == "__main__":
    main()

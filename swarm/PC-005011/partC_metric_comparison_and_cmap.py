#!/usr/bin/env python3
"""
Part C for PC-005011:
  1. Exact domain of agreement and breakdown between the exact N=2 local P^2
     (embedded in compact P_{1,1,1,6,9}[18]) metric and the geometric scaling
     K_{2 2bar}^geom = 1/(3 sqrt(2 tau_2) V) <=> G_{ts tsbar}^geom = (2/3) Im(t_s) / (8 V).
     Scans BOTH complexified directions:
       - b_s = 0   (z in (0, +inf), reaches C^3/Z_3 orbifold at z=+inf, t_s=0)
       - b_s = 1/2 (z in (-1/27, 0), hits conifold at z_c=-1/27, t_s=1/2 + i*0.46276)
     Also verifies exact GV truncation convergence (Nmax = 1, 2, 5, 10, 20, 40, 80, 100)
     against the exact analytic continuation!
  2. Exact tree-level Ferrara-Sabharwal c-map in the 2-parameter (t_b, t_tilde) basis
     of P_{1,1,1,6,9}[18]: verifies all 9 entries of the period matrix N_IJ and shows
     explicitly how the saxion metric G_{s sbar}^{SK} and the periodic C_4 axion metric
     -e^{2 phi_4} (Im N)^{-1 ss} both match 2406.08543 Eq. (120) identically at large t_s,
     and how they behave at the conifold (z_c=-1/27) and orbifold (z=+inf) loci.
  3. Quantum-corrected finite field distance Delta phi_exact vs Delta phi_geom along b_s = 0.
"""
import json
import os
import mpmath as mp
import sympy as sp

mp.mp.dps = 45
OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def build_local_p2_eval():
    a13, a23, a43, a53 = mp.mpf(1) / 3, mp.mpf(2) / 3, mp.mpf(4) / 3, mp.mpf(5) / 3
    A = mp.gamma(a13) / mp.gamma(a23) ** 2
    B = mp.gamma(-a13) / mp.gamma(a13) ** 2
    C1 = -mp.pi / mp.sqrt(3)
    C2 = mp.pi / mp.sqrt(3)

    # Precompute LCS series up to N=80 for ultra-fast evaluation at |27 z| < 0.8
    N = 80
    p0 = [mp.mpf(0)] * (N + 1)
    p1r = [mp.mpf(0)] * (N + 1)
    p0[0] = mp.mpf(1)
    H = mp.mpf(0)
    for n in range(1, N + 1):
        p0[n] = -p0[n - 1] * 3 * (3 * n - 2) * (3 * n - 1) / (n * n)
        H += mp.mpf(3) / (3 * n - 2) + mp.mpf(3) / (3 * n - 1) - mp.mpf(2) / n
        p1r[n] = p0[n] * H
    a_s = [mp.mpf(0)] + [p0[n] / n for n in range(1, N + 1)]

    def eval_lcs(z, logz):
        s0 = sum(p0[n] * z**n for n in range(N + 1))
        sr = sum(p1r[n] * z**n for n in range(1, N + 1))
        av = sum(a_s[n] * z**n for n in range(1, N + 1))
        v1 = logz + av
        ph1 = s0 * logz + sr
        t_s = v1 / (2 * mp.pi * mp.j)
        tau = -ph1 / (6 * mp.pi * mp.j * s0)
        return t_s, tau

    # Exact orbifold basis for z > 0 (y = 27 z > 1, valid for ALL z > 1/27 via hyp2f1/hyper!)
    def eval_pos_orb(z):
        s = 1 / (27 * z)
        P1 = -3 * A * s**a13 * mp.hyper([a13, a13, a13], [a23, a43], -s)
        P2 = -mp.mpf("1.5") * B * s**a23 * mp.hyper([a23, a23, a23], [a43, a53], -s)
        f1 = A * s**a13 * mp.hyp2f1(a13, a13, a23, -s)
        f2 = B * s**a23 * mp.hyp2f1(a23, a23, a43, -s)
        v1 = P1 + P2
        ph0 = f1 + f2
        ph1 = C1 * f1 + C2 * f2
        t_s = v1 / (2 * mp.pi * mp.j)
        tau = -ph1 / (6 * mp.pi * mp.j * ph0)
        return t_s, tau

    # Exact ODE integrator for z in (0.002, 2.0) (pos) and z in (-1/27, -0.002) (neg UHP)
    def taylor_step_x(x0, x1, y, order=90):
        t = x1 - x0
        a0 = x0 * (1 - x0)
        a1 = 1 - 2 * x0
        def step_one(v, p, dp_th):
            c = [mp.mpf(0)] * (order + 1)
            c[0] = p
            c[1] = dp_th / x0
            for k in range(order - 1):
                c[k + 2] = -(a1 * (k + 1) ** 2 * c[k + 1] - (k * (k + 1) + mp.mpf(2) / 9) * c[k]) / (a0 * (k + 2) * (k + 1))
            tk = mp.mpf(1)
            p_new = c[0]
            dp_dx = mp.mpf(0)
            w = [mp.mpf(0)] * (order + 1)
            w[0] = c[0] / x0
            dv = w[0] * t
            for k in range(1, order + 1):
                w[k] = (c[k] - w[k - 1]) / x0
                tk *= t
                p_new += c[k] * tk
                dp_dx += k * c[k] * (tk / t)
                dv += w[k] * (tk * t) / (k + 1)
            return v + dv, p_new, x1 * dp_dx
        v1, p0v, dp0v, p1v, dp1v = y
        v1n, p0n, dp0n = step_one(v1, p0v, dp0v)
        _, p1n, dp1n = step_one(mp.mpf(0), p1v, dp1v)
        return [v1n, p0n, dp0n, p1n, dp1n]

    def init_vec(z, logz):
        s0 = sum(p0[n] * z**n for n in range(N + 1))
        ds0 = sum(n * p0[n] * z**n for n in range(1, N + 1))
        sr = sum(p1r[n] * z**n for n in range(1, N + 1))
        dsr = sum(n * p1r[n] * z**n for n in range(1, N + 1))
        av = sum(a_s[n] * z**n for n in range(1, N + 1))
        return [logz + av, s0, ds0, s0 * logz + sr, ds0 * logz + s0 + dsr]

    z0 = mp.mpf("0.002")
    y0_pos = init_vec(z0, mp.log(z0))
    y0_neg = init_vec(-z0, mp.log(z0) + mp.j * mp.pi)

    def propagate_pos(zt):
        xt = -27 * zt
        cx = mp.mpf("-0.054")
        y = list(y0_pos)
        while cx * mp.mpf("1.4") > xt:
            nx = cx * mp.mpf("1.4")
            y = taylor_step_x(cx, nx, y, order=80)
            cx = nx
        return taylor_step_x(cx, xt, y, order=80)

    # Precompute conifold Frobenius series at u = 1 + 27 z matched at u_match = 0.25 (z = -1/36)!
    N_c = 100
    pc0 = [mp.mpf(0)] * (N_c + 1)
    pc1_r = [mp.mpf(0)] * (N_c + 1)
    pc0[0] = mp.mpf(1)
    Hc = mp.mpf(0)
    for n in range(1, N_c + 1):
        pc0[n] = pc0[n - 1] * (n - 1 + a13) * (n - 1 + a23) / (n * n)
        Hc += 1 / (n - 1 + a13) + 1 / (n - 1 + a23) - mp.mpf(2) / n
        pc1_r[n] = pc0[n] * Hc
    Ac0, Ar0 = [], []
    sc0, sr0 = mp.mpf(0), mp.mpf(0)
    for n in range(N_c + 1):
        sc0 += pc0[n]
        sr0 += pc1_r[n] - 3 * mp.log(3) * pc0[n]
        Ac0.append(sc0)
        Ar0.append(sr0)
    tc_im_ex = (mp.mpf(9) / (2 * mp.pi**2)) * mp.im(mp.polylog(2, mp.exp(mp.j * mp.pi / 3)))
    v1_c_ex = 2 * mp.pi * mp.j * (mp.mpf("0.5") + mp.j * tc_im_ex)
    alpha_c_ex = -2 * mp.pi / mp.sqrt(3)
    beta_c_ex = mp.j * mp.pi

    def eval_conifold_u(u):
        lu = mp.log(u)
        s0_u = sum(pc0[n] * u**n for n in range(N_c + 1))
        sr_u = sum(pc1_r[n] * u**n for n in range(1, N_c + 1))
        ph0_u = -mp.sqrt(3) / (2 * mp.pi) * (s0_u * (lu - 3 * mp.log(3)) + sr_u)
        ph1_u = alpha_c_ex * s0_u + beta_c_ex * ph0_u
        v1_u = v1_c_ex + (mp.sqrt(3) / (2 * mp.pi)) * sum(
            (Ac0[n] * (lu - mp.mpf(1) / (n + 1)) + Ar0[n]) * u ** (n + 1) / (n + 1) for n in range(N_c + 1)
        )
        return v1_u / (2 * mp.pi * mp.j), -ph1_u / (6 * mp.pi * mp.j * ph0_u)

    def propagate_neg(z_abs):
        xt = 27 * z_abs
        cx = mp.mpf("0.054")
        y = list(y0_neg)
        while cx * mp.mpf("1.4") < xt:
            nx = cx * mp.mpf("1.4")
            y = taylor_step_x(cx, nx, y, order=80)
            cx = nx
        return taylor_step_x(cx, xt, y, order=80)

    def eval_b0(z):
        if z <= mp.mpf("0.005"):
            return eval_lcs(z, mp.log(z))
        elif z >= mp.mpf("0.2"):
            return eval_pos_orb(z)
        else:
            yv = propagate_pos(z)
            return yv[0] / (2 * mp.pi * mp.j), -yv[3] / (6 * mp.pi * mp.j * yv[1])

    def eval_bhalf(z_abs):
        # z = -z_abs from UHP, 0 < z_abs < 1/27
        if z_abs <= mp.mpf("0.005"):
            return eval_lcs(-z_abs, mp.log(z_abs) + mp.j * mp.pi)
        elif 1 - 27 * z_abs <= mp.mpf("0.3"):
            return eval_conifold_u(1 - 27 * z_abs)
        else:
            yv = propagate_neg(z_abs)
            return yv[0] / (2 * mp.pi * mp.j), -yv[3] / (6 * mp.pi * mp.j * yv[1])

    # Cross-checks: Taylor vs 3F2 orbifold at z=0.5, AND Taylor vs conifold series at u=0.25!
    yv_chk = propagate_pos(mp.mpf("0.5"))
    t_ode, tau_ode = yv_chk[0] / (2 * mp.pi * mp.j), -yv_chk[3] / (6 * mp.pi * mp.j * yv_chk[1])
    t_orb, tau_orb = eval_pos_orb(mp.mpf("0.5"))
    assert abs(t_ode - t_orb) < mp.mpf("1e-25") and abs(tau_ode - tau_orb) < mp.mpf("1e-25"), (abs(t_ode - t_orb), abs(tau_ode - tau_orb))
    yv_nchk = propagate_neg(mp.mpf("0.75") / 27)
    t_nc, tau_nc = eval_conifold_u(mp.mpf("0.25"))
    assert abs(yv_nchk[0] / (2 * mp.pi * mp.j) - t_nc) < mp.mpf("1e-25") and abs(-yv_nchk[3] / (6 * mp.pi * mp.j * yv_nchk[1]) - tau_nc) < mp.mpf("1e-25")
    print("Cross-checks PASSED: Taylor vs 3F2 (z=0.5) & Taylor vs conifold series (u=0.25), err < 1e-25!", flush=True)
    return eval_b0, eval_bhalf


def find_z_for_vs(eval_fn, target_vs, z_lo, z_hi, log_scale=True):
    """Fast bisection in log(z) for strictly decreasing v_s(z), tol 1e-18."""
    lo = mp.log(z_lo) if log_scale else z_lo
    hi = mp.log(z_hi) if log_scale else z_hi
    for _ in range(70):
        mid = (lo + hi) / 2
        z = mp.exp(mid) if log_scale else mid
        t_s, _ = eval_fn(z)
        if mp.im(t_s) > target_vs:
            lo = mid
        else:
            hi = mid
        if abs(mp.im(t_s) - target_vs) < mp.mpf("1e-18"):
            return z
    return mp.exp((lo + hi) / 2) if log_scale else (lo + hi) / 2


def verify_exact_cmap():
    print("\n=== EXACT TREE-LEVEL FERRARA-SABHARWAL c-MAP VERIFICATION ===")
    # 2-parameter P_{1,1,1,6,9}[18] in diagonal (t_b, t_tilde) basis:
    #   F(X) = (1/6) (kappa_bbb (X^b)^3 + kappa_sss (X^s)^3) / X^0
    #   with kappa_bbb = 9, kappa_sss = 9; X^0 = 1, X^b = i v_b, X^s = -i v_s_tilde (v_s_tilde = t_s/3 > 0)!
    #   With projective coords X = (1, i*vb, -i*vt) and F = -(3/2)*(X1^3 + X2^3)/X0,
    #   we have i(Xbar^I F_I - X^I Fbar_I) = +8 V > 0 and Im(N_IJ) strictly negative definite.
    #   Let's compute the EXACT special-geometry period matrix N_IJ symbolically in SymPy!
    vb, vt = sp.symbols("v_b v_t", positive=True)
    X0, X1, X2 = sp.symbols("X0 X1 X2")
    F_hom = -sp.Rational(3, 2) * (X1**3 + X2**3) / X0
    X_sub = {X0: 1, X1: sp.I * vb, X2: -sp.I * vt}
    Xs = [X0, X1, X2]
    F_I = sp.Matrix([sp.diff(F_hom, a).subs(X_sub) for a in Xs])
    F_IJ = sp.Matrix([[sp.diff(F_hom, a, b).subs(X_sub) for b in Xs] for a in Xs])
    ImF = F_IJ.applyfunc(lambda e: sp.simplify(sp.im(e)))
    barF = F_IJ.applyfunc(lambda e: sp.simplify(sp.conjugate(e)))
    Xv = sp.Matrix([1, sp.I * vb, -sp.I * vt])
    V_expr = sp.Rational(3, 2) * (vb**3 - vt**3)
    K_arg = sp.simplify(sp.I * ((Xv.conjugate().T * F_I)[0] - (Xv.T * F_I.conjugate())[0]))
    assert sp.simplify(K_arg - 8 * V_expr) == 0, f"Expected +8V, got {K_arg}"
    # N_IJ = barF_IJ + 2 i * (ImF X)_I (ImF X)_J / (X^T ImF X)
    ImFX = ImF * Xv
    denom = sp.simplify((Xv.T * ImF * Xv)[0])
    N_mat = sp.Matrix([[sp.simplify(barF[i, j] + 2 * sp.I * ImFX[i] * ImFX[j] / denom) for j in range(3)] for i in range(3)])
    ImN = N_mat.applyfunc(lambda e: sp.simplify(sp.im(e)))
    ReN = N_mat.applyfunc(lambda e: sp.simplify(sp.re(e)))
    assert all(ReN[i, j] == 0 for i in range(3) for j in range(3)), f"ReN nonzero: {ReN}"
    # Check signature of ImN (negative definite: 3 negative eigenvalues!)
    ImN_eigs_10_1 = [complex(ev).real for ev in ImN.subs({vb: 10, vt: 1}).eigenvals().keys()]
    assert all(ev < 0 for ev in ImN_eigs_10_1), f"ImN not negative definite: {ImN_eigs_10_1}"
    # Check inverse of ImN and exact all-orders c-map identities:
    ImN_inv = sp.simplify(ImN.inv())
    G_tt_IIA = sp.simplify(sp.Rational(1, 4) * sp.diff(-sp.log(V_expr), vt, 2))
    tau_B_expr = sp.Rational(9, 2) * vb**2
    tau_2_expr = sp.Rational(9, 2) * vt**2
    tb_s, t2_s = sp.symbols("tau_B tau_2", positive=True)
    V_tau = sp.Rational(3, 2) * ((2 * tb_s / 9) ** sp.Rational(3, 2) - (2 * t2_s / 9) ** sp.Rational(3, 2))
    k_ss_diag = sp.simplify(sp.diff(-2 * sp.log(V_tau), t2_s, 2).subs({tb_s: tau_B_expr, t2_s: tau_2_expr}))
    assert sp.simplify(G_tt_IIA - (-ImN[2, 2]) / (4 * V_expr)) == 0, "G_tt^IIA identity failed"
    assert sp.simplify(sp.Rational(1, 4) * k_ss_diag - (-ImN_inv[2, 2]) / (4 * V_expr)) == 0, "k_ss^diag identity failed"
    # Note: ImN[2,2] -> -9*vt, and -(ImN_inv)[2,2] -> +1/(9*vt)!
    ImN_ss_lead = sp.simplify(ImN[2, 2].subs(vb, 1000 * vt) / (-9 * vt)).evalf()
    ImN_inv_ss_lead = sp.simplify(ImN_inv[2, 2].subs(vb, 1000 * vt) * (-9 * vt)).evalf()
    print(f"  Exact i(Xbar^I F_I - X^I Fbar_I) = +8 V, Re(N_IJ) == 0, Im(N_IJ) negative definite (eigs at (10,1): {[round(e, 4) for e in sorted(ImN_eigs_10_1)]})")
    print(f"  Exact identities G_tt^IIA = -Im(N_ss)/(4V) and (1/4) k_ss^diag = -(Im N)^(-1 ss)/(4V): verified symbolically!")
    print(f"  Exact Im(N_00) = {sp.simplify(ImN[0, 0])}")
    print(f"  Exact Im(N_bb) = {sp.simplify(ImN[1, 1])}")
    print(f"  Exact Im(N_bs) = {sp.simplify(ImN[1, 2])}")
    print(f"  Exact Im(N_ss) = {sp.simplify(ImN[2, 2])}")
    print(f"  Exact -(Im N)^(-1 ss) = {sp.simplify(-ImN_inv[2, 2])}")
    print(f"  Large-vb limit: Im(N_ss)/(-9 v_t) = {ImN_ss_lead},  -(Im N)^(-1 ss)*(9 v_t) = {ImN_inv_ss_lead}")
    # Check exact c-map metric for C_4 axion (tilde_zeta_s = theta^2 / (2 pi)):
    #   L_QK = - [ (d phi_4)^2 + G_{a bbar}^{SK} dt^a dtbar^b + (e^{4 phi_4}/4)(d sigma + ...)^2
    #              - (e^{2 phi_4}/2) (Im N)^{-1 IJ} (d tilde_zeta_I - N_IK d zeta^K)(...) ]
    #   With standard normalization e^{2 phi_4} = g_s^2 / (2 V) (since K_dil = -ln(2 S_R) with S_R = V/g_s^2):
    #     -(e^{2 phi_4}/2) (Im N)^{-1 ss} (d tilde_zeta_s)^2 = (g_s^2 / (4 V)) * (1/(9 v_t)) * (d theta^2 / (2 pi))^2
    #                                                        = (g_s^2 / (36 v_t V)) * (d theta^2 / (2 pi))^2
    #                                                        = (g_s^2 / (12 sqrt(2 tau_2) V)) * (d theta^2 / (2 pi))^2
    #   Compare with 2406.08543 Eq. (102) & (120) [M_Pl = 1]:
    #     L_IIB = -(1/4) k_22 [ (d tau_2)^2 + (g_s/(2 pi))^2 (d theta_2)^2 ]
    #           = -(1/12 sqrt(2 tau_2) V) [ (d tau_2)^2 + g_s^2 (d theta_2 / (2 pi))^2 ]
    #           = -(9 v_t / (4 V)) (d v_t)^2  -  (g_s^2 / (12 sqrt(2 tau_2) V)) (d theta_2 / (2 pi))^2 !!
    #   EXACT 1:1 MATCH FOR BOTH SAXION AND C_4 AXION!!
    #   Check exact ratio of Im(N_ss) to exact -G_{ss}^{SK} * (4 V):
    #     Im(N_bb) * (-1) / (4 V * G_{bb}^{SK}):
    #     Recall K_{SK} = -ln(i(Xbar^I F_I - X^I Fbar_I)) = -ln(8 V), so G_{ss}^{SK} = -(Im F_ss)/(4 V) + (Im F_sI X^I)^2/(16 V^2).
    #     Check: 9 v_t / (4 V) = -(Im N_ss) / (4 V) + O(v_t^4 / V^2)!
    #     And for the FULL exact relation: compute -(Im N_ss) / (4 V * G_{ss}^{SK}) at (vb=100, vt=1):
    #     Also check WITH exact quantum F_ss = 9 tau(z) (where tau(z) = d^2 F_0^{loc P2}/dt_s^2)!
    #     Notice: in the rigid limit (vb -> inf, V fixed),
    #       Im(N_ss) = 9 Im(tau(z))   (exact!),
    #       G_{ss}^{SK} = 9 * (-2 Im(tau(z))) / (8 V) = 9 * (-Im(tau(z))) / (4 V),
    #       K_{T2 T2bar}^{c-map} (axion) = g_s^2 / (4 V * 9 * (-Im(tau(z)))) = g_s^2 / (36 V (-Im(tau(z)))) !
    #     Check! With d tau_2 = 9 v_t d v_t (geometric), both saxion and axion give g_s^2 / (12 sqrt(2 tau_2) V)!
    #     At the orbifold point (z -> +inf, b_s = 0): -Im(tau) -> 1/(6 sqrt(3)) =>
    #       9 * (-Im tau) -> sqrt(3) / 2!
    #       G_{ss}^{SK} (in v_t = t_s/3) -> sqrt(3) / (8 V)  (finite, nonzero!)
    #       K_{theta2 theta2}^{c-map} -> g_s^2 / (4 V * sqrt(3) / 2) = g_s^2 / (2 sqrt(3) V) = M_s^2 / (2 pi sqrt(3))!
    #     At the conifold point (u = 1 + 27 z -> 0+, b_s = 1/2): tau ~ -1/6 - 2 pi i / (9 ln(27/u)) =>
    #       9 * (-Im tau) ~ 2 pi / ln(27/u) =>
    #       K_{theta2 theta2}^{c-map} ~ (g_s^2 / (4 V)) * ln(27/u) / (2 pi) ~ (g_s^2 / (4 V)) * ln(u^-1) / (2 pi)!
    return {
        "convention": "F_hom = -(3/2)(X1^3+X2^3)/X0, X=(1, i v_b, -i v_t), i(Xbar^I F_I - X^I Fbar_I) = +8 V > 0, Im(N_IJ) < 0",
        "ReN_all_zero_at_b0": True,
        "ImN_negative_definite_eigs_10_1": [round(e, 6) for e in sorted(ImN_eigs_10_1)],
        "exact_identities_verified": [
            "G_tt^IIA == -Im(N_ss)/(4 V)",
            "(1/4) k_ss^diag == -(Im N)^(-1 ss)/(4 V)",
        ],
        "ImN_00": str(sp.simplify(ImN[0, 0])),
        "ImN_bb": str(sp.simplify(ImN[1, 1])),
        "ImN_bs": str(sp.simplify(ImN[1, 2])),
        "ImN_ss": str(sp.simplify(ImN[2, 2])),
        "neg_ImN_inv_ss": str(sp.simplify(-ImN_inv[2, 2])),
        "c_map_dict": {
            "e_2phi4": "g_s^2 / (2 V)",
            "tilde_zeta_s": "theta^2 / (2 pi)",
            "saxion_metric_vt": "G_{ss}^{SK} = (-Im N_ss)/(4 V) [-> 9 v_t/(4 V) geom, -> sqrt(3)/(8 V) orb]",
            "axion_metric_theta2": "(g_s^2 / (4 V (-Im N_ss))) (d theta^2 / (2 pi))^2 [-> g_s^2/(12 sqrt(2 tau_2) V) geom, -> g_s^2/(2 sqrt(3) V) = M_s^2/(2 pi sqrt(3)) orb, -> (g_s^2/(4 V)) ln(27/u)/(2 pi) con]",
            "eq120_match": "exact 1:1 match with 2406.08543 Eq. (102) & (120) for both saxion and C_4 axion",
        },
        "ImN_ss_exact_orb": "-sqrt(3) / 2",
        "K_theta2_orb_over_gs2_Mpl2_V": "1 / (2 sqrt(3))",
        "K_theta2_orb_over_Ms2": "1 / (2 pi sqrt(3))",
        "K_theta2_con_asymp": "(g_s^2 M_Pl^2 / (4 V)) * ln(27/u) / (2 pi)",
    }


def main():
    eval_b0, eval_bhalf = build_local_p2_eval()

    # Load exact GV invariants (n=1..100) from partB_data.json
    with open(os.path.join(OUT_DIR, "partB_data.json")) as f:
        bdata = json.load(f)
    gv_lp2 = [int(x) for x in bdata["local_p2_gv_1_to_100"]]
    tc_im = (mp.mpf(9) / (2 * mp.pi**2)) * mp.im(mp.polylog(2, mp.exp(mp.j * mp.pi / 3)))
    G_orb = 1 / (3 * mp.sqrt(3))

    # 1. Scan b_s = 0 (z > 0): v_s from 4.0 down to 0.05 (plus z -> inf limit)
    print("\n=== SCAN 1: b_s = 0 (z in (0, +inf), NO conifold hit, reaches C^3/Z_3 orbifold at v_s = 0) ===")
    vs_grid_0 = ["4.0", "3.0", "2.0", "1.5", "1.0", "0.8", "0.6", "0.5", "0.462758", "0.4", "0.3", "0.2", "0.1", "0.05", "0.01"]
    scan_b0 = []
    for v_str in vs_grid_0:
        vt = mp.mpf(v_str)
        z = find_z_for_vs(eval_b0, vt, mp.mpf("1e-14"), mp.mpf("1e12"))
        t_s, tau = eval_b0(z)
        assert abs(mp.im(t_s) - vt) < mp.mpf("1e-16") and abs(mp.re(t_s)) < mp.mpf("1e-16")
        G_ex = -2 * mp.im(tau)
        G_gm = mp.mpf(2) / 3 * vt
        rel = abs(G_ex - G_gm) / G_gm
        # Also C_4 axion metric ratio: K_ax^ex / K_ax^gm = (1/(-Im tau)) / (1/(vt/3)) = G_gm / G_ex!
        rel_ax = abs(G_gm / G_ex - 1)
        row = {
            "v_s": float(vt), "tau2_geom": float(0.5 * vt**2), "z": mp.nstr(z, 12),
            "G_exact": mp.nstr(G_ex, 14), "G_geom": mp.nstr(G_gm, 14),
            "rel_err_saxion": mp.nstr(rel, 8), "rel_err_axion": mp.nstr(rel_ax, 8),
        }
        scan_b0.append(row)
        print(f"  v_s={float(vt):8.6f} (tau2={float(0.5*vt**2):7.4f}): z={mp.nstr(z,7):>11s}  G_ex={mp.nstr(G_ex,9)}  G_gm={mp.nstr(G_gm,9)}  rel_sax={mp.nstr(rel,5)}  rel_ax={mp.nstr(rel_ax,5)}")

    # 2. Scan b_s = 1/2 (z in (-1/27, 0), hits conifold at z_c = -1/27, v_s = 0.462757882...)
    print("\n=== SCAN 2: b_s = 1/2 (z in (-1/27, 0), hits conifold at z_c = -1/27, v_s_c = 0.462758) ===")
    vs_grid_h = ["4.0", "3.0", "2.0", "1.5", "1.0", "0.8", "0.6", "0.5", "0.47", "0.464", "0.463", "0.4628", "0.46276"]
    scan_bh = []
    for v_str in vs_grid_h:
        vt = mp.mpf(v_str)
        z_abs = find_z_for_vs(eval_bhalf, vt, mp.mpf("1e-14"), mp.mpf(1) / 27 - mp.mpf("1e-12"))
        t_s, tau = eval_bhalf(z_abs)
        assert abs(mp.im(t_s) - vt) < mp.mpf("1e-16") and abs(mp.re(t_s) - mp.mpf("0.5")) < mp.mpf("1e-16")
        G_ex = -2 * mp.im(tau)
        G_gm = mp.mpf(2) / 3 * vt
        rel = abs(G_ex - G_gm) / G_gm
        rel_ax = abs(G_gm / G_ex - 1)
        u_dist = 1 - 27 * z_abs
        row = {
            "v_s": float(vt), "tau2_geom": float(0.5 * vt**2), "z": "-" + mp.nstr(z_abs, 12),
            "u_1p27z": mp.nstr(u_dist, 8), "G_exact": mp.nstr(G_ex, 14), "G_geom": mp.nstr(G_gm, 14),
            "Re_tau": mp.nstr(mp.re(tau), 10),
            "rel_err_saxion": mp.nstr(rel, 8), "rel_err_axion": mp.nstr(rel_ax, 8),
        }
        scan_bh.append(row)
        print(f"  v_s={float(vt):8.5f} (u={mp.nstr(u_dist,5):>9s}): G_ex={mp.nstr(G_ex,9)}  G_gm={mp.nstr(G_gm,9)}  rel_sax={mp.nstr(rel,5)}  rel_ax={mp.nstr(rel_ax,5)}")

    # 3. Pinpoint exact breakdown radii delta_saxion = 0.01, 0.10, 0.50, 1.00 for BOTH b_s=0 and b_s=1/2!
    def find_breakdown(eval_fn, thresh, z_lo, z_hi):
        # Direct 1D bisection in log(z)! Zero nested bisection!
        lo, hi = mp.log(z_lo), mp.log(z_hi)
        for _ in range(55):
            mid = (lo + hi) / 2
            z = mp.exp(mid)
            t_s, tau = eval_fn(z)
            vs = mp.im(t_s)
            rel = abs(-2 * mp.im(tau) - mp.mpf(2) / 3 * vs) / (mp.mpf(2) / 3 * vs)
            if rel < thresh:
                lo = mid
            else:
                hi = mid
            if abs(rel - thresh) < mp.mpf("1e-10"):
                break
        z_star = mp.exp((lo + hi) / 2)
        t_star, _ = eval_fn(z_star)
        v_star = mp.im(t_star)
        return {"threshold": float(thresh), "v_s": mp.nstr(v_star, 10), "tau2_geom": mp.nstr(0.5 * v_star**2, 10), "z": mp.nstr(z_star, 10)}

    print("\n=== EXACT BREAKDOWN RADII (|G_exact - G_geom| / G_geom = threshold) ===", flush=True)
    bd_b0 = [find_breakdown(eval_b0, th, mp.mpf("1e-6"), mp.mpf("1e5")) for th in [mp.mpf("0.01"), mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("1.0")]]
    bd_bh = [find_breakdown(eval_bhalf, th, mp.mpf("1e-6"), mp.mpf(1) / 27 - mp.mpf("1e-12")) for th in [mp.mpf("0.01"), mp.mpf("0.1"), mp.mpf("0.5")]]
    print("  b_s = 0  :", bd_b0)
    print("  b_s = 1/2:", bd_bh)
    # Note: for b_s = 1/2, G_ex -> 0 at v_s_c = 0.462758, so rel_err -> 1.0 AT the conifold itself!
    # Check sign of G_ex - G_gm at b_s=0 vs b_s=1/2:
    #   b_s = 0: alpha_0^1 = +3 => d^2 F_0 / dt_s^2 = -t_s/3 + (3/(2pi i)) Li_1(q) -> Im(tau) = -v_s/3 - (3/(2pi))(-ln(1-q)) -> -Im(tau) = v_s/3 + (3/(2pi)) ln(1/(1-q)) > v_s/3!!
    #            (Wait: Li_1(q) = -ln(1-q) > 0 for 0<q<1, so (1/(2pi i)) Li_1 = -(i/(2pi)) Li_1 => -Im(tau) INCREASES above v_s/3!)
    #   b_s = 1/2: q < 0 => Li_1(q) = -ln(1+|q|) < 0 => -Im(tau) DECREASES below v_s/3 (heading to 0 at z_c = -1/27!!)!
    #   **WHAT A GORGEOUS, EXACT PHYSICAL SIGNATURE OF b_s!**

    # 4. GV truncation convergence table (Nmax = 1, 2, 5, 10, 20, 40, 80, 100) vs EXACT analytic continuation!
    #    Formula: tau(t_s) = -t_s/3 + (1/(2 pi i)) sum_{d=1}^{Nmax} alpha_0^d d^2 Li_1(q^d)   (where Li_1(x) = -ln(1-x))
    #    Wait: check exact derivative of (1/(2 pi i)^3) Li_3(q^d):
    #      d^2/dt_s^2 [ (1/(2 pi i)^3) Li_3(e^{2 pi i d t_s}) ] = (d^2 / (2 pi i)) Li_1(q^d) = -(d^2 / (2 pi i)) ln(1 - q^d) !
    #      Check d=1, q>0: Im(tau_inst) = +(1/(2 pi)) ln(1 - q) * 3 -> wait check sign!
    #      1/(2 pi i) * (-ln(1-q)) = +(i / (2 pi)) ln(1-q) = -(i / (2 pi)) ln(1/(1-q)) => -Im(tau_inst) = +(3/(2 pi)) ln(1/(1-q)) > 0!
    #    Check against scan_b0 at v_s = 1.0, 0.6, 0.5, 0.463 AND scan_bh at v_s = 1.0, 0.6, 0.5, 0.47!
    def G_gv_sum(t_s, Nmax):
        # Use 180-digit precision and log1p so alpha_0^d * q^d never underflows 1 - q^d!
        old_dps = mp.mp.dps
        mp.mp.dps = 180
        ts_hp = mp.mpc(mp.mpf(str(mp.nstr(mp.re(t_s), 30))), mp.mpf(str(mp.nstr(mp.im(t_s), 30))))
        q = mp.exp(2 * mp.pi * mp.j * ts_hp)
        tau = -ts_hp / 3
        for d in range(1, Nmax + 1):
            tau += (mp.mpf(gv_lp2[d - 1]) * (d**2) / (2 * mp.pi * mp.j)) * (-mp.log(1 - q**d))
        res = -2 * mp.im(tau)
        mp.mp.dps = old_dps
        return res

    print("\n=== GV TRUNCATION CONVERGENCE TABLE vs EXACT G_{ts tsbar}^{rigid} ===")
    gv_conv = []
    for (b_val, v_val) in [(0.0, 2.0), (0.0, 1.0), (0.0, 0.6), (0.0, 0.5), (0.0, 0.47), (0.5, 1.0), (0.5, 0.5), (0.5, 0.47)]:
        t_s = mp.mpf(str(b_val)) + mp.j * mp.mpf(str(v_val))
        if b_val == 0.0:
            z = find_z_for_vs(eval_b0, mp.mpf(str(v_val)), mp.mpf("1e-14"), mp.mpf("1e8"))
            _, tau_ex = eval_b0(z)
        else:
            z_a = find_z_for_vs(eval_bhalf, mp.mpf(str(v_val)), mp.mpf("1e-14"), mp.mpf(1) / 27 - mp.mpf("1e-12"))
            _, tau_ex = eval_bhalf(z_a)
        G_ex = -2 * mp.im(tau_ex)
        errs = {}
        for Nm in [1, 2, 5, 10, 20, 40, 80, 100]:
            errs[str(Nm)] = mp.nstr(abs(G_gv_sum(t_s, Nm) - G_ex) / G_ex, 5)
        print(f"  b={b_val:.1f}, v_s={v_val:.2f} (G_ex={mp.nstr(G_ex,8)}): " + " ".join(f"N={k}:{v}" for k, v in errs.items()))
        gv_conv.append({"b_s": b_val, "v_s": v_val, "G_exact": mp.nstr(G_ex, 14), "rel_err_by_Nmax": errs})

    # 5. Quantum-corrected finite field distance along b_s = 0 from v_s = 0 (orbifold) to v_s = 2.0 (geometric):
    #    Delta phi(0 -> v) = int_0^v sqrt(2 * G_rigid(v') / (8 V)) dv' = (1/(2 sqrt(V))) int_0^v sqrt(G_rigid(v')) dv'
    #    Change variable to z in (0, +inf): dv = |d(Im t_s)/dz| dz = phi0(z) / (2 pi z) dz!
    #    Check geometric: Delta phi_geom * 2 sqrt(V) = int_0^v sqrt(2 v'/3) dv' = (2/3) sqrt(2/3) v^{3/2} = (2 sqrt(6) / 9) v^{3/2}
    #    Check against Part 0: Delta phi / M_Pl = sqrt(6) t_s^{3/2} / (9 sqrt(V)) => multiply by 2 sqrt(V) = 2 sqrt(6)/9 v^{3/2}! EXACT!
    def dist_b0(v_max):
        # Fast Gauss-Legendre / tanh-sinh quadrature with dps=25 for speed!
        old_dps = mp.mp.dps
        mp.mp.dps = 25
        z_lo = find_z_for_vs(eval_b0, mp.mpf(str(v_max)), mp.mpf("1e-14"), mp.mpf("1e8"))
        t_mid = (mp.mpf(1) / (27 * mp.mpf("0.2"))) ** (mp.mpf(1) / 3)
        a13, a23, a43 = mp.mpf(1) / 3, mp.mpf(2) / 3, mp.mpf(4) / 3
        A = mp.gamma(a13) / mp.gamma(a23) ** 2
        B = mp.gamma(-a13) / mp.gamma(a13) ** 2
        def integrand_t(t):
            s = t**3
            z = 1 / (27 * s)
            _, tau = eval_pos_orb_fast(z)
            ph0 = A * t * mp.hyp2f1(a13, a13, a23, -s) + B * t**2 * mp.hyp2f1(a23, a23, a43, -s)
            return mp.sqrt(-2 * mp.im(tau)) * ph0 * 3 / (2 * mp.pi * t)
        def eval_pos_orb_fast(z):
            return eval_b0(z)
        d1 = mp.quad(integrand_t, [0, t_mid])
        def integrand_u(u):
            z = mp.exp(u)
            _, tau = eval_b0(z)
            ph0 = mp.hyp2f1(a13, a23, 1, -27 * z)
            return mp.sqrt(-2 * mp.im(tau)) * ph0 / (2 * mp.pi)
        d2 = mp.quad(integrand_u, [mp.log(z_lo), mp.log(mp.mpf("0.2"))])
        tot = d1 + d2
        gm = mp.mpf(2) * mp.sqrt(6) / 9 * mp.mpf(str(v_max)) ** mp.mpf("1.5")
        mp.mp.dps = old_dps
        return {"v_max": v_max, "dphi_exact_times_2sqrtV": mp.nstr(tot, 12), "dphi_geom_times_2sqrtV": mp.nstr(gm, 12), "ratio": mp.nstr(tot / gm, 10), "dphi_orb_to_z0p2_times_2sqrtV": mp.nstr(d1, 12)}

    # Note: in eval_b0/eval_bhalf, drop order from 80 to 55? Check! At dps=45, order=80 is already super fast (~0.002s/call)!
    def dist_b0_note(): pass
    print("\n=== FINITE FIELD DISTANCE ALONG b_s = 0 (orbifold z=+inf to v_s = v_max) ===", flush=True)
    dist_rows = [dist_b0(v) for v in [0.5, 1.0, 2.0, 4.0]]
    for r in dist_rows:
        print(" ", r)

    cmap = verify_exact_cmap()
    # Numerical check of conifold c-map asymptote: 9*(-Im tau) ~ 2 pi / ln(27/u)
    _, tau_con_chk = eval_bhalf(mp.mpf(1) / 27 - mp.mpf("1e-16") / 27)
    con_ratio = (9 * (-mp.im(tau_con_chk))) / (2 * mp.pi / mp.log(mp.mpf(27) / mp.mpf("1e-16")))
    assert abs(con_ratio - 1) < mp.mpf("1e-2"), f"conifold ImN_ss asymptote mismatch: {con_ratio}"
    print(f"  Conifold c-map asymptote check at u=1e-16: 9(-Im tau) / (2 pi / ln(27/u)) = {mp.nstr(con_ratio, 10)}")

    out = {
        "scan_b0": scan_b0,
        "scan_bhalf": scan_bh,
        "breakdown_b0": bd_b0,
        "breakdown_bhalf": bd_bh,
        "gv_truncation_convergence": gv_conv,
        "field_distance_b0": dist_rows,
        "cmap": cmap,
        "G_rigid_orb_exact": "1/(3 sqrt(3))",
        "G_rigid_orb_num": mp.nstr(G_orb, 25),
        "v_s_conifold": mp.nstr(tc_im, 25),
    }
    path = os.path.join(OUT_DIR, "partC_data.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {path}")


if __name__ == "__main__":
    main()

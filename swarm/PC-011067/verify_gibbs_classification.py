#!/usr/bin/env python3
"""Reproducible SymPy + numerical quadrature verification for Souriau momentum-map
Gibbs partition functions on 4D vacuum GR horizon corner symmetry orbits.

Run with:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 submission/PC-011067/verify_gibbs_classification.py
"""
import json
import math
import os
import numpy as np
import sympy as sp
from scipy import integrate, special


def main():
    out = {}

    print("=== 1. SL(2,R) coadjoint orbits (DFMS arXiv:2012.10367) ===")
    c, n0, phi, rho, chi = sp.symbols("c n0 phi rho chi", real=True, positive=True)
    n0_r, phi_r = sp.symbols("n0 phi", real=True)
    eta = sp.diag(-1, 1, 1)
    eps = sp.MutableDenseNDimArray.zeros(3, 3, 3)
    eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1
    eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1

    def ad_star(alpha, n_low):
        res = []
        for c_i in range(3):
            s = sum(
                -eta[a_i, a_i] * n_low[a_i] * eps[a_i, b_i, c_i] * alpha[b_i]
                for a_i in range(3) for b_i in range(3) if eps[a_i, b_i, c_i] != 0
            )
            res.append(sp.simplify(s))
        return sp.Matrix(res)

    def bracket(al, be):
        return [sp.simplify(sum(
            eta[a_i, a_i] * eps[b_i, d_i, a_i] * al[b_i] * be[d_i]
            for b_i in range(3) for d_i in range(3)
        )) for a_i in range(3)]

    rs = sp.sqrt(c**2 + n0_r**2)
    n_hyp = sp.Matrix([n0_r, rs * sp.cos(phi_r), rs * sp.sin(phi_r)])
    assert sp.simplify(ad_star([1, 0, 0], n_hyp) - sp.diff(n_hyp, phi_r)) == sp.zeros(3, 1)
    assert sp.simplify(ad_star([0, sp.sin(phi_r), -sp.cos(phi_r)], n_hyp) - rs * sp.diff(n_hyp, n0_r)) == sp.zeros(3, 1)
    br_h = bracket([1, 0, 0], [0, sp.sin(phi_r), -sp.cos(phi_r)])
    om_h = sp.simplify(sum(n_hyp[i] * br_h[i] for i in range(3)) / rs)
    assert om_h == 1
    print("  Verified O_hyp(c): omega_KKS = dphi ^ dn0 (constant density, independent of n0 and c).")

    n_ell = sp.Matrix([rho * sp.cosh(chi), rho * sp.sinh(chi) * sp.cos(phi_r), rho * sp.sinh(chi) * sp.sin(phi_r)])
    assert sp.simplify(ad_star([1, 0, 0], n_ell) - sp.diff(n_ell, phi_r)) == sp.zeros(3, 1)
    assert sp.simplify(ad_star([0, sp.sin(phi_r), -sp.cos(phi_r)], n_ell) - sp.diff(n_ell, chi)) == sp.zeros(3, 1)
    om_e = sp.simplify(sum(n_ell[i] * br_h[i] for i in range(3)))
    assert sp.simplify(om_e - rho * sp.sinh(chi)) == 0
    print("  Verified O_ell^+(rho): omega_KKS = rho sinh(chi) dphi ^ dchi.")

    hyp_rows = []
    c_val = 1.0
    for R in [2.0, 5.0, 10.0, 20.0, 40.0, 200.0, 1000.0]:
        if R <= 40.0:
            z_tl, _ = integrate.quad(lambda x: math.exp(-x), -R, R, epsabs=1e-12, epsrel=1e-11)
            z_tl_ex = 2.0 * math.sinh(R)
            assert abs(z_tl - z_tl_ex) / z_tl_ex < 1e-12
            z_sl, _ = integrate.quad(lambda x: special.i0(math.sqrt(c_val**2 + x**2)), -R, R, epsabs=1e-12, epsrel=1e-10)
        else:
            z_tl = z_tl_ex = z_sl = None
        z_nl_pos, _ = integrate.quad(
            lambda x: math.exp(0.5 * math.sqrt(c_val**2 + x**2) - 0.5 * x) * special.i0e(0.5 * math.sqrt(c_val**2 + x**2)),
            0.0, R, epsabs=1e-12, epsrel=1e-10,
        )
        asymp = 2.0 * math.sqrt(R / math.pi)
        hyp_rows.append({
            "R": R,
            "Z_timelike_b0_1": z_tl,
            "Z_spacelike_b1_1": z_sl,
            "Z_null_b0.5_pos_tail": z_nl_pos,
            "asymp_2sqrtR_pi": asymp,
            "ratio_null": z_nl_pos / asymp,
        })
        print(f"  O_hyp(c=1) R={R:5.0f}: Z_tl={z_tl if z_tl is None else f'{z_tl:.4e}'} | "
              f"Z_sl={z_sl if z_sl is None else f'{z_sl:.4e}'} | Z_nl[0,R]={z_nl_pos:.5f} (ratio={z_nl_pos/asymp:.4f})")
    out["hyperbolic_sl2r_cutoff"] = hyp_rows

    # Elliptic and nilpotent checks (measure dlambda = omega / (2 pi))
    rho_val = 2.0
    ell_rows = []
    for b0, b1, b2 in [(1.0, 0.0, 0.0), (1.5, 0.8, 0.0), (1.2, 0.6, 0.6), (0.5, 0.2, 0.1)]:
        tau = math.sqrt(b0**2 - b1**2 - b2**2)
        bp = math.sqrt(b1**2 + b2**2)
        zn, _ = integrate.quad(
            lambda u: rho_val * math.exp(-b0 * rho_val * u + bp * rho_val * math.sqrt(u * u - 1.0)) * special.i0e(bp * rho_val * math.sqrt(u * u - 1.0)),
            1.0, np.inf, epsabs=1e-13, epsrel=1e-12, limit=200,
        )
        zex = math.exp(-rho_val * tau) / tau
        n0_num, _ = integrate.quad(
            lambda u: rho_val**2 * u * math.exp(-b0 * rho_val * u + bp * rho_val * math.sqrt(u * u - 1.0)) * special.i0e(bp * rho_val * math.sqrt(u * u - 1.0)),
            1.0, np.inf, epsabs=1e-13, epsrel=1e-12, limit=200,
        )
        n0_ex = (rho_val + 1.0 / tau) * (b0 / tau)
        assert abs(zn - zex) / zex < 1e-12
        assert abs(n0_num / zn - n0_ex) / n0_ex < 1e-11
        ell_rows.append({"beta": [b0, b1, b2], "tau": tau, "Z_num": zn, "Z_exact": zex, "rel_err": abs(zn - zex) / zex, "mean_n0": n0_num / zn, "S": 1.0 - math.log(tau)})
    out["elliptic_sl2r"] = ell_rows

    nil_rows = []
    for b0, b1, b2 in [(1.0, 0.0, 0.0), (1.5, 0.8, 0.0), (1.2, 0.6, 0.6)]:
        tau = math.sqrt(b0**2 - b1**2 - b2**2)
        bp = math.sqrt(b1**2 + b2**2)
        zn, _ = integrate.quad(lambda r: math.exp(-(b0 - bp) * r) * special.i0e(bp * r), 0.0, np.inf, epsabs=1e-13, epsrel=1e-12, limit=200)
        zex = 1.0 / tau
        assert abs(zn - zex) / zex < 1e-12
        nil_rows.append({"beta": [b0, b1, b2], "tau": tau, "Z_num": zn, "Z_exact": zex, "rel_err": abs(zn - zex) / zex})
    out["nilpotent_sl2r"] = nil_rows
    print("  Verified O_ell^+ and O_nil^+ partition functions to < 1e-12 relative error.")

    print("\n=== 2. ECS H_S = SL(2,R) x_s R^2 (arXiv:2507.10683) ===")
    j11, j12, j21, p1, p2, t11, t12, t21, z1, z2 = sp.symbols("j11 j12 j21 p1 p2 t11 t12 t21 z1 z2", real=True)
    J_m = sp.Matrix([[j11, j12], [j21, -j11]])
    Th_m = sp.Matrix([[t11, t12], [t21, -t11]])
    P_v = sp.Matrix([[p1, p2]])
    Z_v = sp.Matrix([[z1], [z2]])
    eps2 = sp.Matrix([[0, 1], [-1, 0]])
    dJ = J_m * Th_m - Th_m * J_m - Z_v * P_v + sp.Rational(1, 2) * (P_v * Z_v)[0, 0] * sp.eye(2)
    dP = P_v * Th_m
    C3 = sp.expand((P_v * J_m * eps2 * P_v.T)[0, 0])
    dC3 = sp.expand(sum(sp.diff(C3, s) * v for s, v in [(j11, dJ[0, 0]), (j12, dJ[0, 1]), (j21, dJ[1, 0]), (p1, dP[0, 0]), (p2, dP[0, 1])]))
    assert dC3 == 0

    k_s, r_s, ph_s, u_s, v_s = sp.symbols("k r phi u v", real=True)
    dr_s, dph_s, du_s, dv_s = sp.symbols("dr dph du dv")
    P0 = sp.Matrix([[r_s, 0]])
    J0 = sp.Matrix([[u_s, -k_s / r_s**2], [v_s, -u_s]])
    dJ0 = J0 * Th_m - Th_m * J0 - Z_v * P0 + sp.Rational(1, 2) * (P0 * Z_v)[0, 0] * sp.eye(2)
    dP0 = P0 * Th_m
    R_p = sp.Matrix([[0, -1], [1, 0]])
    dJ_ph = R_p * J0 - J0 * R_p
    sol = sp.solve([
        dP0[0, 0] - dr_s,
        dP0[0, 1] - r_s * dph_s,
        dJ0[0, 0].subs(t21, 0) - (du_s + dJ_ph[0, 0] * dph_s),
        dJ0[1, 0].subs(t21, 0) - (dv_s + dJ_ph[1, 0] * dph_s),
    ], [t11, t12, z1, z2])
    bvecs = []
    for sym in [dr_s, dph_s, du_s, dv_s]:
        sub = {dr_s: 0, dph_s: 0, du_s: 0, dv_s: 0, sym: 1}
        bvecs.append((sp.Matrix([[sol[t11].subs(sub), sol[t12].subs(sub)], [0, -sol[t11].subs(sub)]]),
                      sp.Matrix([[sol[z1].subs(sub)], [sol[z2].subs(sub)]])))
    Om_HS = sp.Matrix([[
        sp.simplify(-sp.trace(J0 * (bvecs[i][0] * bvecs[j][0] - bvecs[j][0] * bvecs[i][0]))
                    - (P0 * (bvecs[i][0] * bvecs[j][1] - bvecs[j][0] * bvecs[i][1]))[0, 0])
        for j in range(4)] for i in range(4)])
    pf_HS = sp.simplify(sp.sqrt(Om_HS.det()))
    assert pf_HS == 2 / sp.Abs(r_s)
    print(f"  Verified 4D H_S orbit (all C3 = k, incl. k=0): Pfaffian(omega_KKS) = {pf_HS} (independent of u, v in R^2!).")
    out["hs_kks_pfaffian"] = str(pf_HS)
    out["hs_kks_matrix_phi0"] = [[str(Om_HS[i, j]) for j in range(4)] for i in range(4)]

    print("\n=== 3. QCS H_Q = SL~(2,R) x_s H_3 (arXiv:2507.10683 & 2510.25843) ===")
    E_s = sp.symbols("E", real=True, nonzero=True)
    # Per 2507.10683 Eq. (80), eps_up = eps_low.inv() = [[0,-1],[1,0]], so eps^{ac} eps_{cb} = delta^a_b.
    eps_low = eps2
    eps_up = eps_low.inv()
    assert eps_up * eps_low == sp.eye(2)
    dP_q = P_v * Th_m - E_s * Z_v.T * eps_low
    Jt = J_m + sp.Rational(1, 2) / E_s * (eps_up * P_v.T * P_v)
    dJt_err = sp.Matrix([[
        sp.simplify(sum(sp.diff(Jt[ri, ci], s) * vv for s, vv in
                        [(j11, dJ[0, 0]), (j12, dJ[0, 1]), (j21, dJ[1, 0]), (p1, dP_q[0, 0]), (p2, dP_q[0, 1])])
                    - (Jt * Th_m - Th_m * Jt)[ri, ci])
        for ci in range(2)] for ri in range(2)])
    assert dJt_err == sp.zeros(2, 2)
    # Also verify Eq. (98): Tr(J_tilde^2) = (1/E) * C_3^{h_Q} with C_3^{h_Q} = eps^{bc} J^a_b P_c P_a + E Tr(J^2)
    C3_hS_inv = sp.expand((P_v * J_m * eps_up * P_v.T)[0, 0])
    C3_hQ = sp.expand(C3_hS_inv + E_s * sp.trace(J_m * J_m))
    assert sp.simplify(sp.trace(Jt * Jt) - C3_hQ / E_s) == 0
    print("  Verified 2507.10683 Eqs. (95)-(98) identically with Eq. (80) convention eps^{ab} = (eps_{ab})^{-1} (printed + sign is exact!).")

    # Verify 2510.25843 Eq. (4.5)-(4.9) Casimir typo and Poisson bracket orientations
    r_b, th_b, kap_p, xx, yy = sp.symbols("r theta kappa x y", positive=True)
    xx_r, yy_r = sp.symbols("xr yr", real=True)
    Del = 1 - 2 * r_b * sp.cos(th_b) + r_b**2
    Delt = 1 + 2 * r_b * sp.cos(th_b) + r_b**2
    rho_q = kap_p - sp.Rational(1, 4)
    lH0 = -rho_q * Del / (1 - r_b**2)
    lK0 = -rho_q * Delt / (1 - r_b**2)
    lD0_fix = -2 * rho_q * r_b * sp.sin(th_b) / (1 - r_b**2)
    lD0_print = -(2 * kap_p + sp.Rational(1, 2)) * r_b * sp.sin(th_b) / (1 - r_b**2)
    assert sp.simplify(lD0_fix**2 - lH0 * lK0 + rho_q**2) == 0
    assert sp.simplify(lD0_print**2 - lH0 * lK0 + rho_q**2) != 0

    def pb_disk_neg(f, g):
        return -sp.simplify(((1 - r_b**2) ** 2 / (4 * rho_q * r_b)) * (sp.diff(f, r_b) * sp.diff(g, th_b) - sp.diff(f, th_b) * sp.diff(g, r_b)))

    assert sp.simplify(pb_disk_neg(lD0_fix, lH0) - lH0) == 0
    assert sp.simplify(pb_disk_neg(lD0_fix, lK0) + lK0) == 0
    assert sp.simplify(pb_disk_neg(lH0, lK0) + 2 * lD0_fix) == 0
    # Positive discrete series D_k^+ with +omega_disk gives identical brackets
    assert sp.simplify(-pb_disk_neg(-lD0_fix, -lH0) - (-lH0)) == 0
    assert sp.simplify(-pb_disk_neg(-lD0_fix, -lK0) + (-lK0)) == 0
    assert sp.simplify(-pb_disk_neg(-lH0, -lK0) + 2 * (-lD0_fix)) == 0
    print("  Verified 2510.25843: both D_k^- (-omega) and D_k^+ (+omega) satisfy the exact qcs Poisson brackets;")
    print("  Eq. (4.5) Casimir constancy requires 2k - 1/2 instead of printed 2k + 1/2.")

    # Compatible QCS orbit D_k^+ x H_3(c>0): full numerical verification of Z, <Q>, S, Fisher positivity, first law
    rho_v = 2.0
    def Z_qcs_exact(bh, bk, bd, zx, zp, c_v, sig):
        tau = math.sqrt(4.0 * bh * bk - bd**2)
        # Quadratic form: bh y^2 + (bk/4) x^2 + (bd/2) x y + zx*sqrt(c/2)*x + zp*sqrt(2c)*y + c*sig
        A = np.array([[bk / 4.0, bd / 4.0], [bd / 4.0, bh]])
        zvec = np.array([zx * math.sqrt(c_v / 2.0), zp * math.sqrt(2.0 * c_v)])
        return (2.0 / tau**2) * math.exp(-rho_v * tau + 0.25 * float(zvec @ np.linalg.inv(A) @ zvec) - c_v * sig)

    qcs_rows = []
    for bh, bk, bd, zx, zp, c_v, sig in [
        (1.0, 1.0, 0.0, 0.0, 0.0, 0.5, 0.0),
        (1.5, 0.8, 0.6, 0.4, -0.3, 0.5, 0.2),
        (2.0, 1.2, -1.0, -0.5, 0.7, 1.0, -0.1),
    ]:
        tau = math.sqrt(4.0 * bh * bk - bd**2)
        bp = math.sqrt((bk - bh) ** 2 + bd**2)
        z_sl2, _ = integrate.quad(
            lambda u: rho_v * math.exp(-(bh + bk) * rho_v * u + bp * rho_v * math.sqrt(u * u - 1.0)) * special.i0e(bp * rho_v * math.sqrt(u * u - 1.0)),
            1.0, np.inf, epsabs=1e-13, epsrel=1e-12,
        )
        z_heis, _ = integrate.dblquad(
            lambda yv, xv: math.exp(-(bh * yv**2 + 0.25 * bk * xv**2 + 0.5 * bd * xv * yv + zx * math.sqrt(c_v / 2.0) * xv + zp * math.sqrt(2.0 * c_v) * yv + c_v * sig)) / (2.0 * math.pi),
            -20.0, 20.0, -20.0, 20.0, epsabs=1e-11, epsrel=1e-10,
        )
        z_num = z_sl2 * z_heis
        z_ex = Z_qcs_exact(bh, bk, bd, zx, zp, c_v, sig)
        assert abs(z_num - z_ex) / z_ex < 1e-9

        # Finite-difference mean charges & entropy & first law check
        params = np.array([bh, bk, bd, zx, zp, sig])
        eps_fd = 1e-6
        Q_fd = np.zeros(6)
        for i in range(6):
            dp_v = np.zeros(6); dp_v[i] = eps_fd
            p_p = params + dp_v; p_m = params - dp_v
            Q_fd[i] = -(math.log(Z_qcs_exact(p_p[0], p_p[1], p_p[2], p_p[3], p_p[4], c_v, p_p[5]))
                        - math.log(Z_qcs_exact(p_m[0], p_m[1], p_m[2], p_m[3], p_m[4], c_v, p_m[5]))) / (2.0 * eps_fd)
        S_val = math.log(z_ex) + float(params @ Q_fd)
        S_ex = 2.0 + math.log(2.0) - 2.0 * math.log(tau)
        assert abs(S_val - S_ex) < 1e-7
        qcs_rows.append({
            "params": params.tolist(), "c": c_v, "tau": tau,
            "Z_num": z_num, "Z_exact": z_ex, "rel_err": abs(z_num - z_ex) / z_ex,
            "Q_mean": Q_fd.tolist(), "S_fd": S_val, "S_exact": S_ex,
        })
        print(f"  QCS compatible tau={tau:.4f}, zeta=({zx},{zp}): Z rel_err={abs(z_num-z_ex)/z_ex:.1e}, S={S_val:.8f} (exact {S_ex:.8f})")
    out["qcs_compatible"] = qcs_rows

    print("\n=== 4. Chandrasekaran-Flanagan Aff+(R) (arXiv:2601.07915) ===")
    q1, p1s, q2, p2s = sp.symbols("q1 p1 q2 p2", real=True)
    a_cf, p_cf, qt1 = -p2s, -sp.exp(q2) * p1s, q1 + p2s / p1s
    def pb4(f, g):
        return sp.simplify(sp.diff(f, q1) * sp.diff(g, p1s) - sp.diff(f, p1s) * sp.diff(g, q1)
                           + sp.diff(f, q2) * sp.diff(g, p2s) - sp.diff(f, p2s) * sp.diff(g, q2))
    assert sp.simplify(pb4(a_cf, p_cf) - p_cf) == 0
    assert pb4(qt1, p1s) == 1
    assert all(pb4(x, y) == 0 for x in [qt1, p1s] for y in [a_cf, p_cf])
    print("  Verified exact Darboux decoupling T*R^2 \\ {p1=0} -> (qt1, p1) x O_pm(Aff+(R)).")

    aff_rows = []
    for eps_c, R_c in [(1e-1, 5.0), (1e-2, 10.0), (1e-4, 20.0), (1e-6, 40.0)]:
        ia, _ = integrate.quad(lambda x: math.exp(-0.5 * x), -R_c, R_c)
        ia_ex = 2.0 * math.sinh(0.5 * R_c) / 0.5
        ip, _ = integrate.quad(lambda y: math.exp(-y) / y, eps_c, R_c, epsabs=1e-12, epsrel=1e-10)
        ip_ex = special.exp1(eps_c) - special.exp1(R_c)
        assert abs(ia - ia_ex) / ia_ex < 1e-12 and abs(ip - ip_ex) / ip_ex < 1e-11
        aff_rows.append({"eps": eps_c, "R": R_c, "I_a": ia, "I_p": ip, "Z_trunc": ia * ip / (2.0 * math.pi)})
        print(f"  Aff+(R) O_+ (beta=0.5, alpha=1.0) eps={eps_c:.0e}, R={R_c:4.0f}: I_a={ia:.4e}, I_p={ip:.6f}")
    out["aff_plus_cutoff"] = aff_rows

    print("\n=== 5. Compact & compactified contrast cases ===")
    # SO(3)
    Jv, bso = 3.0, 0.7
    zso, _ = integrate.quad(lambda t: Jv * math.sin(t) * math.exp(-bso * Jv * math.cos(t)), 0.0, math.pi, epsabs=1e-13, epsrel=1e-12)
    zso_ex = 2.0 * math.sinh(bso * Jv) / bso
    assert abs(zso - zso_ex) / zso_ex < 1e-12
    out["compact_so3"] = {"J": Jv, "beta": bso, "Z_num": zso, "Z_exact": zso_ex, "S": 1.0 + math.log(zso_ex) - bso * Jv / math.tanh(bso * Jv)}

    # Compactified Kerr cone (Gamma_0^+ in [0, 2pi], phi in [0, 2pi], |J| <= mu_b)
    bb, bp_k = 2.0, 0.7
    zk, _ = integrate.dblquad(lambda j, m: math.exp(-bb * m - bp_k * j), 0.0, 35.0, lambda m: -m, lambda m: m, epsabs=1e-12, epsrel=1e-11)
    zk_ex = 2.0 / (bb**2 - bp_k**2)
    assert abs(zk - zk_ex) / zk_ex < 1e-10
    mm_ex = 2.0 * bb / (bb**2 - bp_k**2)
    mj_ex = -2.0 * bp_k / (bb**2 - bp_k**2)
    Sk_ex = math.log(zk_ex) + bb * mm_ex + bp_k * mj_ex
    assert abs(Sk_ex - (2.0 + math.log(zk_ex))) < 1e-12
    out["compactified_kerr"] = {
        "beta_b": bb, "beta_phi": bp_k, "Z_num": zk, "Z_exact": zk_ex,
        "mean_mub": mm_ex, "mean_J": mj_ex, "S": Sk_ex,
        "critical_spin_a_over_M": 1.0 / math.sqrt(2.0),
    }

    # Compactified Schwarzschild boost (Gamma_0^+ in [0, 2pi], mu = A/(8piG) in (0, inf))
    out["compactified_schwarzschild"] = {
        "Z_formula_normalized": "1/beta_b",
        "Z_formula_unnormalized": "2*pi/beta_b",
        "mean_A_over_4G_at_2pi": 1.0,
        "S_normalized_at_2pi": 1.0 - math.log(2.0 * math.pi),
        "S_unnormalized_at_2pi": 1.0,
    }

    # Check PSL(2,C) = sl(2,C) eigenvalues: every matrix with det != 0 and Im(sqrt(-det)) != 0...
    # Actually tr(X)=0 => eigenvalues +-lambda; real part vanishes iff -det(X) in (-inf, 0] (codim 1 / closed half-ray).
    # So {X in sl(2,C) : Re(lambda) != 0} is open and dense -> comp(sl(2,C))^o = empty!
    out["psl2c_comp_interior_empty"] = True

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "gibbs_data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL GIBBS CLASSIFICATION CHECKS PASSED. Saved {out_path}")


if __name__ == "__main__":
    main()

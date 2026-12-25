#!/usr/bin/env python3
"""Reproducible SymPy + numerical verification of 4D vacuum Schwarzschild and Kerr
bifurcate Killing horizon corner geometry and DFMS (arXiv:2012.10367) moment maps.

Run with:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 submission/PC-011067/verify_horizon_geometry.py
"""
import json
import math
import os
import sympy as sp
from scipy import integrate


def main():
    out = {}
    print("=== 1. DFMS sl(2,R) basis, pairing, and Casimir ===")
    tau0 = sp.Matrix([[0, -1], [1, 0]]) / 2
    tau1 = sp.Matrix([[1, 0], [0, -1]]) / 2
    tau2 = sp.Matrix([[0, 1], [1, 0]]) / 2
    taus = [tau0, tau1, tau2]
    eta = sp.diag(-1, 1, 1)
    eps = sp.MutableDenseNDimArray.zeros(3, 3, 3)
    eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1
    eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1

    for a in range(3):
        for b in range(3):
            rhs = sp.Rational(1, 4) * eta[a, b] * sp.eye(2)
            for c in range(3):
                for d in range(3):
                    rhs += sp.Rational(1, 2) * eps[a, b, d] * eta[d, c] * taus[c]
            assert taus[a] * taus[b] == rhs
            assert 2 * sp.trace(taus[a] * taus[b]) == eta[a, b]

    N00, N01, N10 = sp.symbols("N00 N01 N10")
    N_mat = sp.Matrix([[N00, N01], [N10, -N00]])
    N_comps = [sp.simplify(2 * sp.trace(N_mat * t)) for t in taus]
    assert N_comps == [N01 - N10, 2 * N00, N01 + N10]  # N_2 = N_0^1 + N_1^0
    cas_eta = sp.simplify(sum(eta[a, a] * N_comps[a] ** 2 for a in range(3)))
    assert sp.simplify(cas_eta - 2 * sp.trace(N_mat * N_mat)) == 0
    assert sp.simplify(cas_eta + 4 * N_mat.det()) == 0
    print("  Verified tau_a tau_b identity, N_2 = N_0^1 + N_1^0, and C = eta^{ab} N_a N_b = 2 Tr(N^2) = -4 det(N).")

    alpha, beta, F, kap = sp.symbols("alpha beta F kappa", positive=True)
    eps2 = sp.Matrix([[0, 1], [-1, 0]])
    for name, h_mat, expected_cas in [
        ("lorentzian_diag", sp.diag(-alpha**2, beta**2), 1),
        ("lorentzian_null_kruskal", sp.Matrix([[0, -F], [-F, 0]]), 1),
        ("euclidean_diag", sp.diag(alpha**2, beta**2), -1),
    ]:
        sqh = sp.sqrt(sp.Abs(h_mat.det()))
        N_ij = sp.simplify(-sp.Rational(1, 2) * sqh * eps2 * h_mat.inv())
        Na = [sp.simplify(2 * sp.trace(N_ij * t)) for t in taus]
        cas = sp.simplify(sum(eta[a, a] * Na[a] ** 2 for a in range(3)))
        assert cas == expected_cas, f"{name}: {cas} != {expected_cas}"
        print(f"  {name}: N_a = {Na}, Casimir = {cas}")

    N_null = sp.Matrix([[sp.Rational(1, 2), 0], [0, -sp.Rational(1, 2)]])
    boost_density = sp.simplify(2 * sp.trace(N_null * sp.diag(kap, -kap)))
    assert boost_density == 2 * kap
    print(f"  Boost density 2 N_j^i d_i xi_K^j = {boost_density} -> int/(16 pi G) = kappa A / (8 pi G).")

    print("\n=== 2. Exact 4D Kerr horizon geometry (G=1) ===")
    M, a, th, r, rp, rm, r0 = sp.symbols("M a theta r r_p r_m r_0", real=True, positive=True)
    U, V = sp.symbols("U V", real=True)
    Sigma = r**2 + a**2 * sp.cos(th) ** 2
    Delta = r**2 - 2 * M * r + a**2
    OmH = a / (rp**2 + a**2)
    kap_k = (rp - rm) / (2 * (rp**2 + a**2))

    g_tt = -(1 - 2 * M * r / Sigma)
    g_tphi = -2 * M * a * r * sp.sin(th) ** 2 / Sigma
    g_phiphi = ((r**2 + a**2) ** 2 - a**2 * Delta * sp.sin(th) ** 2) * sp.sin(th) ** 2 / Sigma
    g_tt_co = sp.simplify(g_tt + 2 * OmH * g_tphi + OmH**2 * g_phiphi)
    g_tphit_co = sp.simplify(g_tphi + OmH * g_phiphi)

    subs_k = {M: (rp + rm) / 2, a: sp.sqrt(rp * rm)}
    kap_sub = kap_k.subs(subs_k)
    s2 = sp.symbols("s2", real=True)
    trig_sub = {sp.sin(th) ** 2: s2, sp.cos(th) ** 2: 1 - s2}
    gt_at_rp = sp.simplify(sp.limit(g_tt_co.subs(subs_k).subs(trig_sub) / Delta.subs(subs_k), r, rp)).subs(s2, sp.sin(th) ** 2)
    gtph_at_rp = sp.simplify(sp.limit(g_tphit_co.subs(subs_k).subs(trig_sub) / Delta.subs(subs_k), r, rp)).subs(s2, sp.sin(th) ** 2)
    Sigma_p = rp**2 + rp * rm * sp.cos(th) ** 2
    assert sp.simplify(gt_at_rp + Sigma_p / (rp**2 + rp * rm) ** 2) == 0

    # Near-horizon Kruskal expansion: ds^2 = -2 F(th) dU dV + 2 c_phi(th)(V dU - U dV) dphit + q_thth dth^2 + q_phiphi dphit^2
    F_th = sp.simplify(sp.Rational(1, 2) * Sigma_p * r0 * (rp - rm) / (kap_sub**2 * (rp**2 + rp * rm) ** 2))
    assert sp.simplify(F_th - 2 * r0 * Sigma_p / (rp - rm)) == 0
    c_phi = sp.factor(sp.simplify(gtph_at_rp * r0 * (rp - rm) / (2 * kap_sub)))
    q_thth = sp.simplify(Sigma_p)
    q_phiphi = sp.factor(sp.simplify(g_phiphi.subs(subs_k).subs(r, rp)))
    sqq_k = sp.simplify(sp.sqrt(q_thth * q_phiphi)).subs(sp.sqrt(sp.sin(th) ** 2), sp.sin(th))
    assert sp.simplify(sqq_k - (rp**2 + rp * rm) * sp.sin(th)) == 0

    # 4D Christoffel symbols -> normal connection M_A{}^i{}_j at U=V=0
    F_s = sp.Function("F")(th)
    c_s = sp.Function("c")(th)
    q1_s = sp.Function("q1")(th)
    q2_s = sp.Function("q2")(th)
    coords = [U, V, th, sp.Symbol("phit")]
    g4 = sp.Matrix([
        [0, -F_s, 0, c_s * V],
        [-F_s, 0, 0, -c_s * U],
        [0, 0, q1_s, 0],
        [c_s * V, -c_s * U, 0, q2_s],
    ])
    g4inv = g4.inv()

    def Gamma(mu, nu, lam):
        return sp.simplify(sum(
            sp.Rational(1, 2) * g4inv[mu, rho] * (
                sp.diff(g4[rho, nu], coords[lam]) + sp.diff(g4[rho, lam], coords[nu]) - sp.diff(g4[nu, lam], coords[rho])
            ) for rho in range(4)
        ).subs({U: 0, V: 0}))

    h0 = sp.Matrix([[0, -F_s], [-F_s, 0]])
    N0_low = -sp.Rational(1, 2) * F_s * eps2
    M_th = sp.Matrix([[Gamma(i, 2, j) for j in range(2)] for i in range(2)])
    M_ph = sp.Matrix([[Gamma(i, 3, j) for j in range(2)] for i in range(2)])
    assert sp.simplify(h0 * M_th - sp.diff(h0, th) / 2) == sp.zeros(2, 2)
    M_ph_low = sp.simplify(h0 * M_ph)
    assert M_ph_low == -M_ph_low.T
    P_ph_gen = sp.simplify(-M_ph_low[0, 1] / N0_low[0, 1])
    assert sp.simplify(P_ph_gen - 2 * c_s / F_s) == 0
    P_phi = sp.factor(sp.simplify(2 * c_phi / F_th))
    # Verify closed form in (M, a, r_+, theta) (P_phi > 0 for a > 0, matches +2 c_s / F_s)
    Sig_pa = rp**2 + a**2 * sp.cos(th) ** 2
    P_phi_clean = a * (3 * rp**4 + a**2 * rp**2 + a**2 * (rp**2 - a**2) * sp.cos(th) ** 2) * sp.sin(th) ** 2 / (rp * Sig_pa**2)
    assert sp.simplify(P_phi_clean.subs(subs_k) - P_phi) == 0

    # Dressed outer-curvature vorticity w(theta) = (d_theta P_phi) / sqrt(q) (since n^a = (0,1,0) is constant)
    w_expr = sp.simplify(sp.diff(P_phi, th) / ((rp**2 + rp * rm) * sp.sin(th)))
    w_clean = 4 * M * a * (3 * rp**2 - a**2 * sp.cos(th) ** 2) * sp.cos(th) / Sig_pa**3
    assert sp.simplify(w_clean.subs(subs_k) - w_expr) == 0

    # Reeb-graph extremum condition dw/du = 0 (u = cos(theta))
    u = sp.symbols("u", real=True)
    w_u = 4 * M * a * (3 * rp**2 - a**2 * u**2) * u / (rp**2 + a**2 * u**2) ** 3
    dw_du = sp.factor(sp.diff(w_u, u))
    print(f"  Verified P_phi = {P_phi_clean}")
    print(f"  Verified w(theta) = {w_clean}")
    print(f"  Verified dw/du = {dw_du}")
    # Check exact bifurcation spin a/M = 1/sqrt(2): a/r_+ = sqrt(2) - 1
    assert sp.simplify((a / rp).subs(rp, M + sp.sqrt(M**2 - a**2)).subs(a, M / sp.sqrt(2)) - (sp.sqrt(2) - 1)) == 0
    assert sp.simplify((a**2 * u**2 + 2 * a * rp * u - rp**2).subs(rp, M + sp.sqrt(M**2 - a**2)).subs({a: M / sp.sqrt(2), u: 1})) == 0

    # Analytic J_z = +(1/(16 pi)) int sqrt(q) P_phi dth dphi = +a M
    P_phi_u = P_phi.subs({sp.sin(th) ** 2: 1 - u**2, sp.cos(th) ** 2: u**2})
    Jz_sym = sp.simplify(sp.Rational(1, 8) * (rp**2 + rp * rm) * sp.integrate(P_phi_u, (u, -1, 1)))
    assert sp.simplify(Jz_sym - sp.sqrt(rp * rm) * (rp + rm) / 2) == 0

    # Verify bifurcation-sphere Killing gradient nabla_mu (xi_K)_nu|_{U=V=0}
    xi_vec = sp.Matrix([kap * U, -kap * V, 0, 0])
    xi_low = g4 * xi_vec
    grad_xi = sp.Matrix([[sp.diff(xi_low[nu], coords[mu]).subs({U: 0, V: 0}) for nu in range(4)] for mu in range(4)])
    assert grad_xi == -grad_xi.T
    assert grad_xi[0:2, 2:4] == sp.zeros(2, 2) and grad_xi[2:4, 0:2] == sp.zeros(2, 2) and grad_xi[2:4, 2:4] == sp.zeros(2, 2)
    print("  Verified nabla_mu (xi_K)_nu|_B is purely normal-bundle boost (zero tangential entries).")

    # Smarr and critical-spin check
    A_k = 4 * sp.pi * (rp**2 + rp * rm)
    M_k = (rp + rm) / 2
    J_k = a * M_k
    assert sp.simplify((kap_k * A_k / (8 * sp.pi) + OmH * J_k - M_k / 2).subs(a**2, rp * rm)) == 0
    assert sp.simplify((kap_k - OmH).subs({rp: M + sp.sqrt(M**2 - a**2), rm: M - sp.sqrt(M**2 - a**2)}).subs(a, M / sp.sqrt(2))) == 0

    # Independent Boyer-Lindquist Komar density cross-check for Kerr (M=1, several spins)
    tb, rb, thb, phb, Mb, ab = sp.symbols("tb rb thb phb Mb ab", real=True)
    Sigb = rb**2 + ab**2 * sp.cos(thb) ** 2
    Delb = rb**2 - 2 * Mb * rb + ab**2
    gBL = sp.Matrix([
        [-(1 - 2 * Mb * rb / Sigb), 0, 0, -2 * Mb * ab * rb * sp.sin(thb) ** 2 / Sigb],
        [0, Sigb / Delb, 0, 0],
        [0, 0, Sigb, 0],
        [-2 * Mb * ab * rb * sp.sin(thb) ** 2 / Sigb, 0, 0, ((rb**2 + ab**2) ** 2 - ab**2 * Delb * sp.sin(thb) ** 2) * sp.sin(thb) ** 2 / Sigb],
    ])
    gBLinv = gBL.inv()
    F_rt_phi = gBLinv[1, 1] * (gBLinv[0, 0] * sp.diff(gBL[0, 3], rb) + gBLinv[0, 3] * sp.diff(gBL[3, 3], rb))
    komar_dens_sym = sp.simplify(Sigb * sp.sin(thb) * F_rt_phi)

    kerr_table = []
    for chi in [0.0, 0.3, 0.6, 1.0 / math.sqrt(2.0), 0.9, 0.99]:
        Mv, av = 1.0, chi
        rpv = Mv + math.sqrt(max(0.0, Mv**2 - av**2))
        rmv = Mv - math.sqrt(max(0.0, Mv**2 - av**2))
        Av = 4.0 * math.pi * (rpv**2 + av**2)
        kapv = (rpv - rmv) / (2.0 * (rpv**2 + av**2))
        OmHv = av / (rpv**2 + av**2)
        sqq_fn = lambda t: (rpv**2 + av**2) * math.sin(t)
        P_fn = lambda t: av * (3 * rpv**4 + av**2 * rpv**2 + av**2 * (rpv**2 - av**2) * math.cos(t) ** 2) * math.sin(t) ** 2 / (rpv * (rpv**2 + av**2 * math.cos(t) ** 2) ** 2)
        w_fn = lambda t: 4.0 * Mv * av * (3 * rpv**2 - av**2 * math.cos(t) ** 2) * math.cos(t) / (rpv**2 + av**2 * math.cos(t) ** 2) ** 3

        # Pointwise match against Boyer-Lindquist Komar density -sqrt(-g)*(dpsi)^{rt}/sqrt(q) = +sqrt(-g)*(dpsi)^{tr}/sqrt(q) at r = r_+ + 1e-8
        max_komar_err = 0.0
        for tv in [0.3, 0.7, 1.2, math.pi / 2.0]:
            kd = -float(komar_dens_sym.subs({Mb: Mv, ab: av, rb: rpv + 1e-8, thb: tv})) / sqq_fn(tv)
            err = abs(kd - P_fn(tv))
            max_komar_err = max(max_komar_err, err)
        assert max_komar_err < 1e-6

        Jz_num, _ = integrate.quad(lambda t: P_fn(t) * sqq_fn(t) / 8.0, 0.0, math.pi, epsabs=1e-13, epsrel=1e-12)
        assert abs(Jz_num - av * Mv) < 1e-11
        C1, _ = integrate.quad(lambda t: w_fn(t) * sqq_fn(t) * 2.0 * math.pi, 0.0, math.pi, epsabs=1e-13, epsrel=1e-12)
        C2, _ = integrate.quad(lambda t: w_fn(t) ** 2 * sqq_fn(t) * 2.0 * math.pi, 0.0, math.pi, epsabs=1e-13, epsrel=1e-12)
        C4, _ = integrate.quad(lambda t: w_fn(t) ** 4 * sqq_fn(t) * 2.0 * math.pi, 0.0, math.pi, epsabs=1e-13, epsrel=1e-12)
        # Reeb extrema
        u_star = (math.sqrt(2.0) - 1.0) * rpv / av if av > 0 else None
        has_fold = (u_star is not None) and (u_star < 1.0 - 1e-12)
        w_pole = abs(w_fn(0.0))
        w_max = abs(w_fn(math.acos(u_star))) if has_fold else w_pole

        row = {
            "a_over_M": chi,
            "r_plus": rpv,
            "area_over_G2": Av,
            "global_sl2_casimir": (Av / (16.0 * math.pi)) ** 2,
            "kappa_M": kapv,
            "Omega_H_M": OmHv,
            "J_z_num": Jz_num,
            "max_komar_pointwise_err": max_komar_err,
            "C1": C1,
            "C2": C2,
            "C4": C4,
            "w_pole": w_pole,
            "w_max": w_max,
            "has_vorticity_fold": has_fold,
            "u_star": u_star if has_fold else None,
        }
        kerr_table.append(row)
        print(f"  a/M={chi:.6f}: A={Av:.4f}, kappa={kapv:.5f}, OmH={OmHv:.5f}, J={Jz_num:.6f}, "
              f"C2={C2:.5f}, C4={C4:.5f}, w_pole={w_pole:.5f}, w_max={w_max:.5f}, fold={has_fold}, komar_err={max_komar_err:.1e}")

    out["sl2r_conventions"] = {
        "eta": [-1, 1, 1],
        "N_a_null_kruskal": [0, 1, 0],
        "casimir_lorentzian": 1,
        "casimir_euclidean": -1,
    }
    out["kerr_closed_forms"] = {
        "P_phi": str(P_phi_clean),
        "w_vorticity": str(w_clean),
        "dw_du": str(dw_du),
        "reb_bifurcation_spin_a_over_M": 1.0 / math.sqrt(2.0),
    }
    out["kerr_table"] = kerr_table

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "horizon_data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL HORIZON GEOMETRY CHECKS PASSED. Saved {out_path}")


if __name__ == "__main__":
    main()

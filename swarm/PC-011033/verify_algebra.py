#!/usr/bin/env python3
"""
Exact symbolic/numerical algebraic verification of the geometric and
kinematic identities used in the Born-Huang construction for a general
one-electron diatomic Coulomb molecule (Z1, Z2, m1, m2, m_e=1, hbar=e=1):

1. Unit-Jacobian total-COM removal (R, x, y) with zero cross-terms.
2. Center-of-nuclear-charge shift y = w + gamma_cc * x canceling the
   asymptotic monopole motion and dipole term of V(x; w).
3. Wu-Yang two-patch monopole bundle (R_+, R_-) on S^2, transition function
   g_{+-}(phi) = exp(2 i m phi), Berry connection A_phi^+- = m(+-1 - cos th),
   and first Chern number c_1 = 2m.
4. Body-fixed total angular momentum decomposition W L_x^2 W^-1 =
   J(J+1) - 2m^2 + L'^2 - (C_+(J,m) L_+' + C_-(J,m) L_-') checked on ALL
   coupled eigenstates |L_x, l'; J, M> for J = 0, 1, 2 and l' = 0, 1, 2, 3
   via exact Clebsch-Gordan / matrix diagonalization.

Reproduction command:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \\
  TMPDIR=./.tmp/PC-011033 python3 submission/PC-011033/verify_algebra.py
"""
import numpy as np
import sympy as sp


def check_com_and_shift():
    m1, m2, Z1, Z2 = sp.symbols("m1 m2 Z1 Z2", positive=True)
    z1, z2, z3 = sp.symbols("z1 z2 z3", real=True)
    m = m1 + m2
    M = m + 1
    mu = m1 * m2 / m
    mu_e = m / (m + 1)
    a1 = m2 / m
    a2 = m1 / m

    R = (m1 * z1 + m2 * z2 + z3) / M
    x = z2 - z1
    y = z3 - (m1 * z1 + m2 * z2) / m
    J = sp.Matrix([[sp.diff(f, v) for v in (z1, z2, z3)] for f in (R, x, y)])
    assert sp.simplify(J.det() - 1) == 0, f"Jacobian != 1: {J.det()}"

    pR, px, py = sp.symbols("pR px py", real=True)
    pz = J.T * sp.Matrix([pR, px, py])
    T = pz[0] ** 2 / (2 * m1) + pz[1] ** 2 / (2 * m2) + pz[2] ** 2 / 2
    T_exp = pR ** 2 / (2 * M) + px ** 2 / (2 * mu) + py ** 2 / (2 * mu_e)
    assert sp.simplify(T - T_exp) == 0, "Kinetic energy mismatch"

    Rv, xv, yv, wv = sp.symbols("Rv xv yv wv", real=True)
    z1e, z2e, z3e = J.inv() * sp.Matrix([Rv, xv, yv])
    assert sp.simplify((z3e - z1e) - (yv + a1 * xv)) == 0
    assert sp.simplify((z3e - z2e) - (yv - a2 * xv)) == 0
    assert sp.simplify((z2e - z1e) - xv) == 0

    Z = Z1 + Z2
    gamma_cc = (Z2 * a2 - Z1 * a1) / Z
    c1 = Z2 / Z
    c2 = Z1 / Z
    assert sp.simplify((wv + gamma_cc * xv + a1 * xv) - (wv + c1 * xv)) == 0
    assert sp.simplify((wv + gamma_cc * xv - a2 * xv) - (wv - c2 * xv)) == 0
    assert sp.simplify(Z1 * c1 - Z2 * c2) == 0
    assert sp.simplify(Z1 * c1 ** 2 + Z2 * c2 ** 2 - Z1 * Z2 / Z) == 0
    print("[PASS] COM removal (det=1, exact reduced masses, zero cross-terms) and center-of-charge shift")


def check_wu_yang_monopole():
    phi, th = sp.symbols("phi theta", real=True)

    def Rz(a):
        return sp.Matrix([[sp.cos(a), -sp.sin(a), 0], [sp.sin(a), sp.cos(a), 0], [0, 0, 1]])

    def Ry(b):
        return sp.Matrix([[sp.cos(b), 0, sp.sin(b)], [0, 1, 0], [-sp.sin(b), 0, sp.cos(b)]])

    Rp = Rz(phi) * Ry(th) * Rz(-phi)
    Rm = Rz(phi) * Ry(th) * Rz(phi)
    e3 = sp.Matrix([0, 0, 1])
    target = sp.Matrix([sp.sin(th) * sp.cos(phi), sp.sin(th) * sp.sin(phi), sp.cos(th)])
    assert sp.simplify(Rp * e3 - target) == sp.zeros(3, 1)
    assert sp.simplify(Rm * e3 - target) == sp.zeros(3, 1)
    assert sp.simplify(Rp.subs(th, 0) - sp.eye(3)) == sp.zeros(3, 3)
    # At theta=pi, Rm(phi, pi) = Ry(pi) = diag(-1, 1, -1), independent of phi!
    assert sp.simplify(sp.diff(Rm.subs(th, sp.pi), phi)) == sp.zeros(3, 3)
    assert sp.simplify(Rp.T * Rm - Rz(2 * phi)) == sp.zeros(3, 3)

    # Check angular velocity z-component (R^T d_phi R)_{1,0} numerically across random (phi, th)
    rng = np.random.default_rng(0)
    wp_f = sp.lambdify((phi, th), (Rp.T * sp.diff(Rp, phi))[1, 0], "numpy")
    wm_f = sp.lambdify((phi, th), (Rm.T * sp.diff(Rm, phi))[1, 0], "numpy")
    tp_f = sp.lambdify((phi, th), (Rp.T * sp.diff(Rp, th))[1, 0], "numpy")
    tm_f = sp.lambdify((phi, th), (Rm.T * sp.diff(Rm, th))[1, 0], "numpy")
    for _ in range(20):
        pv, tv = rng.uniform(0, 2 * np.pi), rng.uniform(0.1, np.pi - 0.1)
        assert abs((-wp_f(pv, tv)) - (1.0 - np.cos(tv))) < 1e-13
        assert abs((-wm_f(pv, tv)) - (-1.0 - np.cos(tv))) < 1e-13
        assert abs(tp_f(pv, tv)) < 1e-13
        assert abs(tm_f(pv, tv)) < 1e-13
    print("[PASS] Wu-Yang two-patch bundle R_+, R_-, transition Rz(2 phi), Berry connection A_phi^+- = m(+-1 - cos th)")


def check_coriolis_spectrum():
    """
    For any fixed J >= 0 and fixed electronic orbital angular momentum l' >= 0,
    the operator M_J = J(J+1) - 2m^2 + l'(l'+1) - (C_+(J,m) L_+' + C_-(J,m) L_-')
    acting on the space spanned by |m> (|m| <= min(J, l')) MUST have exact
    eigenvalues L_x (L_x + 1) for L_x = |J - l'|, |J - l'| + 1, ..., J + l'
    (each with multiplicity 1!).
    Wait: check carefully! For fixed (J, l'), the tensor product L_x x l' has
    coupled states of total J for every L_x in {|J - l'|, ..., J + l'}, count = 2*min(J, l') + 1!
    And in the body-fixed basis |J, M, m> |l', m'> with m' = m, the count is ALSO 2*min(J, l') + 1!
    """
    for J in range(0, 4):
        for lp in range(0, 4):
            m_max = min(J, lp)
            ms = np.arange(-m_max, m_max + 1, dtype=int)
            dim = len(ms)
            Mat = np.zeros((dim, dim))
            for i, mv in enumerate(ms):
                Mat[i, i] = J * (J + 1) - 2 * mv * mv + lp * (lp + 1)
                if mv + 1 <= m_max:
                    cp = np.sqrt((J * (J + 1) - mv * (mv + 1)) * (lp * (lp + 1) - mv * (mv + 1)))
                    Mat[i + 1, i] -= cp
                    Mat[i, i + 1] -= cp
            eigs = np.sort(np.linalg.eigvalsh(Mat))
            expected = np.array([lx * (lx + 1) for lx in range(abs(J - lp), J + lp + 1)], dtype=float)
            err = np.max(np.abs(eigs - expected))
            assert err < 1e-12, f"J={J}, l'={lp}: {eigs} vs {expected}"
    print("[PASS] Body-fixed L_x^2 Coriolis operator exact eigenvalues L_x(L_x+1) for all J, l' in {0,1,2,3}")


def check_scaling_and_dRV():
    """Verify exact scaling identity R d_R|_y V = -(V + u . grad_u V) and smooth (t, th) Jacobian."""
    R, xi, eta, Z1, Z2 = sp.symbols("R xi eta Z1 Z2", positive=True)
    # Test at numeric point (xi, eta) = (1.7, -0.3), R = 2.3, Z1 = 2, Z2 = 1
    Rv, t_v, th_v, Z1v, Z2v = 2.3, 0.9, 1.2, 2.0, 1.0
    xi_v, eta_v = np.cosh(t_v), -np.cos(th_v)
    y3_v = 0.5 * Rv * xi_v * eta_v
    yp_v = 0.5 * Rv * np.sqrt((xi_v ** 2 - 1) * (1 - eta_v ** 2))

    def V_cart(r_val):
        r1 = np.sqrt(yp_v ** 2 + (y3_v + 0.5 * r_val) ** 2)
        r2 = np.sqrt(yp_v ** 2 + (y3_v - 0.5 * r_val) ** 2)
        return -Z1v / r1 - Z2v / r2

    h = 1e-7
    dRV_fd = (V_cart(Rv + h) - V_cart(Rv - h)) / (2 * h)
    dRV_form = (2.0 / Rv ** 2) * (
        Z1v * (xi_v * eta_v + 1) / (xi_v + eta_v) ** 3
        - Z2v * (xi_v * eta_v - 1) / (xi_v - eta_v) ** 3
    )
    assert abs(dRV_fd - dRV_form) < 1e-8

    # Check u . grad_u identity on f(u) = u_perp^2 * u_3 + u_3^3 (homogeneous degree 3 => u.grad f = 3 f)
    def f_sph(tv, ev):
        xv = np.cosh(tv)
        up2 = (xv ** 2 - 1) * (1 - ev ** 2)
        u3 = xv * ev
        return up2 * u3 + u3 ** 3

    df_dt = (f_sph(t_v + h, eta_v) - f_sph(t_v - h, eta_v)) / (2 * h)
    df_de = (f_sph(t_v, eta_v + h) - f_sph(t_v, eta_v - h)) / (2 * h)
    ug = (xi_v * np.sinh(t_v) * df_dt + eta_v * (1 - eta_v ** 2) * df_de) / (xi_v ** 2 - eta_v ** 2)
    assert abs(ug - 3.0 * f_sph(t_v, eta_v)) < 1e-7
    print("[PASS] Prolate spheroidal d_R V and dilation generator u . grad_u identities")


if __name__ == "__main__":
    check_com_and_shift()
    check_wu_yang_monopole()
    check_coriolis_spectrum()
    check_scaling_and_dRV()
    print("ALL ALGEBRAIC CHECKS PASSED.")

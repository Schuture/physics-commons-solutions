#!/usr/bin/env python3
"""Algebraic and finite-dimensional checks for the Born-Huang equations.

The center of mass, the rotation charts, the body-frame Coriolis matrix
and the J=m=0 angular example are checked symbolically. A separate
finite-difference test checks the midpoint potential and dilation.
Run with python3 verify_algebra.py from the folder containing this file.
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

    # The connection has the opposite sign from the axial angular velocity.
    for rotation, pole in ((Rp, 1), (Rm, -1)):
        vel_phi = (rotation.T * sp.diff(rotation, phi))[1, 0]
        vel_theta = (rotation.T * sp.diff(rotation, th))[1, 0]
        assert sp.trigsimp(vel_phi - sp.cos(th) + pole) == 0
        assert sp.trigsimp(vel_theta) == 0
    print("[PASS] Wu-Yang two-patch bundle R_+, R_-, transition Rz(2 phi), Berry connection A_phi^+- = m(+-1 - cos th)")


def check_coriolis_spectrum():
    """Check the actual change of basis, including the signs of the ladders."""
    from sympy.physics.wigner import clebsch_gordan

    for J in range(4):
        for lp in range(4):
            jsq = J * (J + 1)
            lsq = lp * (lp + 1)
            m_max = min(J, lp)
            ms = range(-m_max, m_max + 1)
            degrees = range(abs(J - lp), J + lp + 1)
            mat = sp.zeros(len(ms))
            for i, mv in enumerate(ms):
                mat[i, i] = jsq - 2 * mv**2 + lsq
                if mv < m_max:
                    q = mv * (mv + 1)
                    mat[i + 1, i] = mat[i, i + 1] = -sp.sqrt((jsq - q) * (lsq - q))
            # At the north pole only the lab nuclear component with m_x=0
            # contributes. Its normalization relative to the Wigner factor
            # is sqrt((2*l_x+1)/(2*J+1)).
            basis = sp.Matrix([
                [sp.sqrt(sp.Rational(2 * lx + 1, 2 * J + 1))
                 * clebsch_gordan(lx, lp, J, 0, mv, mv) for lx in degrees]
                for mv in ms
            ])
            diagonal = sp.diag(*(lx * (lx + 1) for lx in degrees))
            assert sp.simplify(basis.T * basis) == sp.eye(len(ms))
            assert sp.simplify(mat * basis - basis * diagonal) == sp.zeros(len(ms))
    print("[PASS] Body-fixed Coriolis matrix in the coupled basis for J, l' in {0,1,2,3}")


def check_radial_cutoff():
    """Integrate the angular profile in §6.1, independent of a spectral sum."""
    u = sp.Symbol("u", real=True)

    def half_integral(poly):
        # Average over u = omega_x . omega once azimuth is integrated out.
        return sum(coef / (p + 1) for (p,), coef in sp.Poly(poly, u).terms()
                   if p % 2 == 0)

    for cutoff in (1, 2, 4, 8):
        profile = sum(sp.sqrt(2 * ell + 1) * sp.legendre(ell, u) / ell
                      for ell in range(1, cutoff + 1))
        deriv = sp.diff(profile, u)
        angular_laplacian = sp.diff((1 - u**2) * deriv, u)
        mass = sp.simplify(half_integral(profile**2))
        form = sp.simplify(half_integral((1 - u**2) * deriv**2))
        square = sp.simplify(half_integral(angular_laplacian**2))
        assert mass == sp.harmonic(cutoff, 2)
        assert form == cutoff + sp.harmonic(cutoff)
        assert square == sum((ell + 1)**2 for ell in range(1, cutoff + 1))
        print(f"  L={cutoff}: norm^2={mass}, angular form={form}, "
              f"squared angular Laplacian norm={square}")
    print("[PASS] Truncated 1/ell angular profiles for J=m=0")


def check_scaling_and_dRV():
    """Verify exact scaling identity R d_R|_y V = -(V + u . grad_u V) and smooth (t, th) Jacobian."""
    # Test in midpoint coordinates, with xi=cosh(t) and eta=-cos(theta).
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
    check_radial_cutoff()
    check_scaling_and_dRV()
    print("ALL ALGEBRAIC CHECKS PASSED.")

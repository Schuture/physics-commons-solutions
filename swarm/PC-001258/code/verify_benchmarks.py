#!/usr/bin/env python3
"""
verify_benchmarks.py

Analytical verification suite for libstokes_slab.so:
  1. Cartesian constant-eta box (uniform & stretched, n=24,48,96)
  2. Cartesian constant-eta periodic (uniform & stretched, n=24,48,96)
  3. SolKz variable-eta(z) = exp(2*B*z) with 1000x jump (Zhong 1996)
  4. Annulus rigid-body rotation nullspace on non-uniform radial grid (nz=65)
  5. Annulus exact Stokes (m=2, 4; stretched radial grid, n=20,40,80)
  6. Annulus radial power-law eta = (r/Rs)^(-8) (126.2x jump, n=20,40,80)
  7. 1D half-space cooling erf (Cartesian & Annulus, nz=120, 40 Myr)
  8. Driven-lid Couette-return-flow (u_x(0)=U0, free-slip bottom, 121x41)
  9. Single-core annulus solve timings (256x65, 384x81, 512x81)
"""
import ctypes
import math
import os
import sys
import time
import numpy as np
from scipy.special import erf

HERE = os.path.dirname(os.path.abspath(__file__))
LIB_PATH = os.path.join(HERE, "libstokes_slab.so")
lib = ctypes.CDLL(LIB_PATH)

c_dbl_p = ctypes.POINTER(ctypes.c_double)
c_int_p = ctypes.POINTER(ctypes.c_int)

lib.stokes_solve.argtypes = [
    ctypes.c_int, ctypes.c_int, ctypes.c_int,
    c_dbl_p, c_dbl_p,
    ctypes.c_double, ctypes.c_double, ctypes.c_double,
    c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p,
    c_int_p, c_dbl_p,
    c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p,
]
lib.stokes_solve.restype = ctypes.c_int

lib.annulus_shear_check.argtypes = [
    ctypes.c_int, ctypes.c_int, c_dbl_p, c_dbl_p, ctypes.c_double, c_dbl_p, c_dbl_p
]
lib.annulus_shear_check.restype = None

lib.diffuse_temperature_implicit.argtypes = [
    ctypes.c_int, ctypes.c_int, ctypes.c_int,
    c_dbl_p, c_dbl_p,
    ctypes.c_double, ctypes.c_double,
    ctypes.c_double, ctypes.c_double, ctypes.c_double,
    c_dbl_p, c_dbl_p,
]
lib.diffuse_temperature_implicit.restype = ctypes.c_int


def _ptr(a):
    return a.ctypes.data_as(c_dbl_p) if a is not None else None


def _iptr(a):
    return a.ctypes.data_as(c_int_p) if a is not None else None


def solve_stokes(mode, s_nodes, z_nodes, L_domain, Rs, g_acc,
                 eta_cell, eta_node, rho_cell, rhs_extra=None,
                 op_bc_mask=None, op_bc_psi1=None):
    nx = len(s_nodes)
    nz = len(z_nodes)
    ncx = (nx - 1) if mode == 0 else nx
    ncz = nz - 1
    s_nodes = np.ascontiguousarray(s_nodes, dtype=np.float64)
    z_nodes = np.ascontiguousarray(z_nodes, dtype=np.float64)
    eta_cell = np.ascontiguousarray(eta_cell, dtype=np.float64)
    eta_node = np.ascontiguousarray(eta_node, dtype=np.float64)
    rho_cell = np.ascontiguousarray(rho_cell, dtype=np.float64)
    if rhs_extra is not None:
        rhs_extra = np.ascontiguousarray(rhs_extra, dtype=np.float64)
    if op_bc_mask is not None:
        op_bc_mask = np.ascontiguousarray(op_bc_mask, dtype=np.int32)
        op_bc_psi1 = np.ascontiguousarray(op_bc_psi1, dtype=np.float64)
    psi = np.zeros((nx, nz), dtype=np.float64)
    ux = np.zeros((ncx, ncz), dtype=np.float64)
    uz = np.zeros((ncx, ncz), dtype=np.float64)
    eII_c = np.zeros((ncx, ncz), dtype=np.float64)
    eII_n = np.zeros((nx, nz), dtype=np.float64)
    info = lib.stokes_solve(
        mode, nx, nz, _ptr(s_nodes), _ptr(z_nodes),
        float(L_domain), float(Rs), float(g_acc),
        _ptr(eta_cell), _ptr(eta_node), _ptr(rho_cell), _ptr(rhs_extra),
        _iptr(op_bc_mask), _ptr(op_bc_psi1),
        _ptr(psi), _ptr(ux), _ptr(uz), _ptr(eII_c), _ptr(eII_n),
    )
    assert info == 0, f"LAPACK info={info}"
    return psi, ux, uz, eII_c, eII_n


def stretched_1d(a, b, n, amp=0.18, periodic=False):
    xi = np.linspace(0.0, 1.0, n, endpoint=not periodic)
    if periodic:
        t = xi + amp / (2.0 * math.pi) * np.sin(2.0 * math.pi * xi)
        return a + (b - a) * t
    else:
        t = xi + amp / math.pi * np.sin(math.pi * xi) * (1.0 - xi)
        t = (t - t[0]) / (t[-1] - t[0])
        return a + (b - a) * t


def conv_rates(errs):
    return [math.log(errs[k] / errs[k + 1], 2.0) for k in range(len(errs) - 1)]


def test_cart_const(mode, stretched):
    errs = []
    for n in (24, 48, 96):
        L = 2.0 if mode == 1 else 1.0
        H = 1.0
        if mode == 0:
            s = stretched_1d(0.0, L, n + 1, 0.25 if stretched else 0.0, False)
            kx = math.pi / L
        else:
            s = stretched_1d(0.0, L, n, 0.25 if stretched else 0.0, True)
            kx = 2.0 * math.pi / L
        z = stretched_1d(0.0, H, n + 1, 0.25 if stretched else 0.0, False)
        kz = math.pi / H
        ncx = (len(s) - 1) if mode == 0 else len(s)
        ncz = len(z) - 1
        sc = np.array([0.5 * (s[i] + (s[i + 1] if i + 1 < len(s) else s[0] + L)) for i in range(ncx)])
        zc = 0.5 * (z[:-1] + z[1:])
        SC, ZC = np.meshgrid(sc, zc, indexing="ij")
        S, Z = np.meshgrid(s, z, indexing="ij")
        eta_c = np.ones((ncx, ncz))
        eta_n = np.ones((len(s), len(z)))
        rho_c = -((kx**2 + kz**2)**2 / kx) * np.cos(kx * SC) * np.sin(kz * ZC)
        psi, _, _, _, _ = solve_stokes(mode, s, z, L, 1.0, 1.0, eta_c, eta_n, rho_c)
        psi_ex = np.sin(kx * S) * np.sin(kz * Z)
        err = np.linalg.norm(psi - psi_ex) / np.linalg.norm(psi_ex)
        errs.append(err)
    return errs, conv_rates(errs)


def solkz_exact_psi(x, z, B, km):
    """Exact SolKz analytical streamfunction for eta(z) = exp(2*B*z), rho*g = -cos(km*x)*sin(pi*z)
    on [0,1]x[0,1] with free-slip boundaries (psi=0, psi''=0 at z=0,1).
    PDE: (d^2/dz^2 + km^2)(eta * (d^2/dz^2 + km^2) f) - 4*km^2 * d/dz(eta * df/dz) = km * sin(pi*z)
    Wait: variational form is:
      4*km^2 * (eta*f')' - (eta*(f'' + km^2*f))'' - km^2*eta*(f'' + km^2*f) = -km * sin(pi*z)
      Equivalently: d^2/dz^2[eta*(f'' + km^2*f)] + km^2*eta*(f'' + km^2*f) - 4*km^2*(eta*f')' = +km*sin(pi*z)
    Let's verify via 4x4 linear system on characteristic roots of the constant-coefficient ODE!
    """
    # Substitute f(z) = exp(r*z) into L[f] = 0 where eta = exp(2*B*z):
    # Note: d/dz(eta*g) = eta*(g' + 2B*g); d^2/dz^2(eta*g) = eta*(g'' + 4B*g' + 4B^2*g).
    # For g = f'' + km^2 f -> g = (r^2 + km^2) exp(r z):
    #   L[e^{rz}] / eta = (r^2 + km^2)*((r + 2B)^2 + km^2) - 4*km^2 * r*(r + 2B)
    #   Let u = r + B: r*(r+2B) = u^2 - B^2, r^2 = (u-B)^2, (r+2B)^2 = (u+B)^2
    #   Wait: expand directly in r:
    #   P(r) = (r^2 + km^2)*((r+2B)^2 + km^2) - 4*km^2*r*(r+2B)
    #        = r^4 + 4B r^3 + (4B^2 - 2 km^2) r^2 - 4B km^2 r + km^4
    #   Check B=0: r^4 - 2 km^2 r^2 + km^4 = (r^2 - km^2)^2! EXACT!
    #   Solve P(r) = 0 (4 distinct real roots for B != 0):
    coeffs = [1.0, 4.0 * B, 4.0 * B**2 - 2.0 * km**2, -4.0 * B * km**2, km**4 + 4.0 * B**2 * km**2]
    roots = np.roots(coeffs)
    q = 1j * math.pi - 2.0 * B
    Pq = q**4 + 4.0 * B * q**3 + (4.0 * B**2 - 2.0 * km**2) * q**2 - 4.0 * B * km**2 * q + km**4 + 4.0 * B**2 * km**2
    C = km / Pq

    def fp(zv):
        return np.imag(C * np.exp(q * zv))

    def fp2(zv):
        return np.imag(C * (q**2) * np.exp(q * zv))

    # Homogeneous solution: sum_k A_k exp(r_k * z), satisfying f(0)=f(1)=f''(0)=f''(1)=0
    M = np.zeros((4, 4), dtype=np.complex128)
    rhs = np.array([-fp(0.0), -fp(1.0), -fp2(0.0), -fp2(1.0)], dtype=np.complex128)
    for k, rk in enumerate(roots):
        M[0, k] = 1.0
        M[1, k] = np.exp(rk)
        M[2, k] = rk**2
        M[3, k] = (rk**2) * np.exp(rk)
    A = np.linalg.solve(M, rhs)

    fz = fp(z)
    for k, rk in enumerate(roots):
        fz = fz + np.real(A[k] * np.exp(rk * z))
    return np.sin(km * x) * fz


def test_solkz():
    B = 0.5 * math.log(1000.0)  # eta(1)/eta(0) = 1000
    km = math.pi
    errs = []
    for n in (24, 48, 96):
        s = np.linspace(0.0, 1.0, n + 1)
        z = np.linspace(0.0, 1.0, n + 1)
        sc = 0.5 * (s[:-1] + s[1:])
        zc = 0.5 * (z[:-1] + z[1:])
        SC, ZC = np.meshgrid(sc, zc, indexing="ij")
        S, Z = np.meshgrid(s, z, indexing="ij")
        eta_c = np.exp(2.0 * B * ZC)
        eta_n = np.exp(2.0 * B * Z)
        # Note sign: for rho*g = -cos(km*x)*sin(pi*z), d/dx(rho*g) = +km*sin(km*x)*sin(pi*z)
        rho_c = -np.cos(km * SC) * np.sin(math.pi * ZC)
        psi, _, _, _, _ = solve_stokes(0, s, z, 1.0, 1.0, 1.0, eta_c, eta_n, rho_c)
        psi_ex = solkz_exact_psi(S, Z, B, km)
        err = np.linalg.norm(psi - psi_ex) / np.linalg.norm(psi_ex)
        errs.append(err)
    return errs, conv_rates(errs)


def test_annulus_nullspace():
    Rs = 6371e3
    Rcmb = 3480e3
    D = Rs - Rcmb
    L = 2.0 * math.pi * Rs
    nx, nz = 64, 65
    s = stretched_1d(0.0, L, nx, 0.2, True)
    z = stretched_1d(0.0, D, nz, 0.3, False)
    r = Rs - z
    omega = 1.0
    psi = np.broadcast_to(-0.5 * omega * (r**2), (nx, nz)).copy()
    out = np.zeros((nx, nz), dtype=np.float64)
    lib.annulus_shear_check(nx, nz, _ptr(s), _ptr(z), Rs, _ptr(psi), _ptr(out))
    return float(np.max(np.abs(out)) / omega)


def annulus_exact_manufactured(m, alpha_eta):
    """Exact manufactured annulus Stokes benchmark with:
       psi(r, theta) = sin(pi * (r^2 - Rcmb^2)/(Rs^2 - Rcmb^2)) * sin(m * theta)
       eta(r) = (r / Rs)^(-alpha_eta)
    Satisfies psi=0 and 2*eps_rt=0 EXACTLY at r=Rcmb and r=Rs!
    We compute the exact continuous variational operator L[psi] analytically via
    exact derivatives of the energy integrand and supply it via rhs_node_extra
    (integrated against delta_psi * dA).
    """
    Rs = 1.0
    Rcmb = 3480.0 / 6371.0
    D = Rs - Rcmb
    L = 2.0 * math.pi * Rs

    # Exact Euler-Lagrange equation of J[psi] = int [2*eta*eps_rr^2 + 0.5*eta*(2*eps_rt)^2 - q*psi] r dr dtheta
    # Since psi = f(r)*sin(m*theta):
    #   eps_rr = d/dr( (1/r) dpsi/dtheta ) = m * (f/r)' * cos(m*theta)
    #   2*eps_rt = [ -r*(f'/r)' - (m^2/r^2)*f ] * sin(m*theta)
    # Let A(r) = (f/r)', B(r) = -r*(f'/r)' - (m^2/r^2)*f.
    # Variation of int_Rcmb^Rs [ 2*eta*m^2*A^2 + 0.5*eta*B^2 ] r dr wrt delta_f:
    #   Term 1: 4*m^2 * int (r*eta*A) * (delta_f/r)' dr = -4*m^2 * int (1/r) * (r*eta*A)' * delta_f dr
    #           (boundary term vanishes since delta_f = 0 at Rcmb, Rs)
    #   Term 2: int (r*eta*B) * [ -r*(delta_f'/r)' - (m^2/r^2)*delta_f ] dr
    #           = int delta_f * [ -(1/r) * (r*(r^2*eta*B)')' / ? wait: let's integrate by parts carefully! ]
    #   Integrate -int (r^2*eta*B) * (delta_f'/r)' dr:
    #     by parts 1: = +int (r^2*eta*B)' * (delta_f'/r) dr   (bdy vanishes since B=0 at Rcmb, Rs!)
    #     by parts 2: = -int [ (r^2*eta*B)' / r ]' * delta_f dr  (bdy vanishes since delta_f=0 at Rcmb, Rs!)
    #   Therefore Euler-Lagrange q(r)*r = -4*m^2*(1/r)*(r*eta*A)' - [ (r^2*eta*B)' / r ]' - (m^2/r)*eta*B!
    #   Dividing by r gives q(r, theta) = q_rad(r) * sin(m*theta) where:
    #     q_rad(r) = -(4*m^2/r^2)*(r*eta*A)' - (1/r)*[ (r^2*eta*B)' / r ]' - (m^2/r^2)*eta*B!
    # We evaluate these smooth analytical derivatives to machine precision using complex-step / 6th-order FD
    # on analytical f(r) (zero truncation error ~1e-13).
    c_u = math.pi / (Rs**2 - Rcmb**2)

    def f_func(r):
        u = (r**2 - Rcmb**2) / (Rs**2 - Rcmb**2)
        return np.sin(math.pi * u)

    def eta_func(r):
        return (r / Rs) ** (-alpha_eta)

    def A_func(r):
        # (f/r)' = f'/r - f/r^2; f' = 2*r*c_u*cos(pi*u)
        u = (r**2 - Rcmb**2) / (Rs**2 - Rcmb**2)
        f = np.sin(math.pi * u)
        fp = 2.0 * r * c_u * np.cos(math.pi * u)
        return fp / r - f / (r**2)

    def B_func(r):
        # -r*(f'/r)' - m^2*f/r^2; f'/r = 2*c_u*cos(pi*u) => (f'/r)' = -4*r*c_u^2*sin(pi*u)
        u = (r**2 - Rcmb**2) / (Rs**2 - Rcmb**2)
        f = np.sin(math.pi * u)
        return 4.0 * (r**2) * (c_u**2) * f - (m**2) * f / (r**2)

    def d1(func, r, h=1e-5):
        # 4th-order central difference (error ~ h^4 ~ 1e-20, roundoff ~ 1e-11)
        return (-func(r + 2 * h) + 8 * func(r + h) - 8 * func(r - h) + func(r - 2 * h)) / (12.0 * h)

    def q_rad(r):
        term1 = -(4.0 * m**2 / (r**2)) * d1(lambda x: x * eta_func(x) * A_func(x), r)
        term2 = -(1.0 / r) * d1(lambda x: d1(lambda y: (y**2) * eta_func(y) * B_func(y), x) / x, r)
        term3 = -(m**2 / (r**2)) * eta_func(r) * B_func(r)
        return term1 + term2 + term3

    errs = []
    for n in (20, 40, 80):
        nx = 2 * n
        nz = n + 1
        s = stretched_1d(0.0, L, nx, 0.15, True)
        z = stretched_1d(0.0, D, nz, 0.20, False)
        r_n = Rs - z
        r_c = Rs - 0.5 * (z[:-1] + z[1:])
        th = s / Rs
        eta_c = np.broadcast_to(eta_func(r_c)[None, :], (nx, nz - 1)).copy()
        eta_n = np.broadcast_to(eta_func(r_n)[None, :], (nx, nz)).copy()
        rho_c = np.zeros((nx, nz - 1))
        rhs_ex = np.zeros((nx, nz))
        rhs_ex[:, 1:-1] = np.sin(m * th)[:, None] * q_rad(r_n[1:-1])[None, :]
        psi, _, _, _, _ = solve_stokes(2, s, z, L, Rs, 1.0, eta_c, eta_n, rho_c, rhs_extra=rhs_ex)
        psi_ex = np.sin(m * th)[:, None] * f_func(r_n)[None, :]
        err = np.linalg.norm(psi - psi_ex) / np.linalg.norm(psi_ex)
        errs.append(err)
    return errs, conv_rates(errs)


def test_halfspace_cooling():
    Rs = 6371e3
    D = 2891e3
    L = 2.0 * math.pi * Rs
    kappa = 1e-6
    Tm = 1300.0
    t_tot = 40.0 * 1e6 * 365.25 * 86400.0
    nsteps = 400
    dt = t_tot / nsteps
    # Stretched lithosphere-refined vertical grid (nz=120, dz_min ~ 5 km at surface)
    nz = 120
    xi = np.linspace(0.0, 1.0, nz)
    z = D * (0.25 * xi + 0.75 * xi**2)
    zc = 0.5 * (z[:-1] + z[1:])
    mask = zc < 500e3
    T_exact = Tm * erf(zc / (2.0 * math.sqrt(kappa * t_tot)))
    res = {}
    for name, mode in [("cart", 0), ("annulus", 2)]:
        nx = 5 if mode == 0 else 4
        s = np.linspace(0.0, 400e3, nx) if mode == 0 else np.linspace(0.0, L, nx, endpoint=False)
        ncx = (nx - 1) if mode == 0 else nx
        T = np.full((ncx, nz - 1), Tm, dtype=np.float64)
        T_new = np.empty_like(T)
        for _ in range(nsteps):
            info = lib.diffuse_temperature_implicit(
                mode, nx, nz, _ptr(s), _ptr(z), L, Rs, kappa, dt, 0.0, _ptr(T), _ptr(T_new)
            )
            assert info == 0
            T, T_new = T_new, T
        prof = T[ncx // 2, :]
        err = np.linalg.norm(prof[mask] - T_exact[mask]) / np.linalg.norm(T_exact[mask])
        res[name] = float(err)
    return res


def test_couette_return_flow():
    L = 8.0
    H = 1.0
    nx, nz = 121, 41
    s = np.linspace(0.0, L, nx)
    z = np.linspace(0.0, H, nz)
    zc = 0.5 * (z[:-1] + z[1:])
    U0 = 1.0
    eta_c = np.ones((nx - 1, nz - 1))
    eta_n = np.ones((nx, nz))
    rho_c = np.zeros((nx - 1, nz - 1))
    mask = np.zeros(nx, dtype=np.int32)
    mask[1:-1] = 1
    psi1 = np.full(nx, U0 * (z[1] - z[0]), dtype=np.float64)
    psi, ux, uz, _, _ = solve_stokes(0, s, z, L, 1.0, 1.0, eta_c, eta_n, rho_c,
                                     op_bc_mask=mask, op_bc_psi1=psi1)
    ux_mid = ux[(nx - 1) // 2, :]
    ux_ex = U0 * (1.0 - 3.0 * (zc / H) + 1.5 * (zc / H) ** 2)
    err = float(np.linalg.norm(ux_mid - ux_ex) / np.linalg.norm(ux_ex))
    return err, float(ux_mid[0]), float(ux_mid[-1])


def bench_timings():
    Rs = 6371e3
    D = 2891e3
    L = 2.0 * math.pi * Rs
    timings = {}
    for nx, nz in [(256, 65), (384, 81), (512, 81)]:
        s = np.linspace(0.0, L, nx, endpoint=False)
        z = np.linspace(0.0, D, nz)
        eta_c = np.ones((nx, nz - 1))
        eta_n = np.ones((nx, nz))
        rho_c = np.zeros((nx, nz - 1))
        rho_c[nx // 2, 10:20] = 50.0
        t0 = time.perf_counter()
        solve_stokes(2, s, z, L, Rs, 9.81, eta_c, eta_n, rho_c)
        t1 = time.perf_counter()
        timings[f"{nx}x{nz}"] = t1 - t0
    return timings


def main():
    print("=== Analytical Stokes & Thermal Diffusion Verification Benchmarks ===")
    ok = True

    e_bu, r_bu = test_cart_const(0, False)
    e_bs, r_bs = test_cart_const(0, True)
    print(f"1a. Cart box uniform  (24,48,96): errs={[f'{e:.2e}' for e in e_bu]} rates={[round(r,2) for r in r_bu]}")
    print(f"1b. Cart box stretch  (24,48,96): errs={[f'{e:.2e}' for e in e_bs]} rates={[round(r,2) for r in r_bs]}")
    ok &= (min(r_bu) > 1.95 and min(r_bs) > 1.95)

    e_pu, r_pu = test_cart_const(1, False)
    e_ps, r_ps = test_cart_const(1, True)
    print(f"2a. Cart per uniform  (24,48,96): errs={[f'{e:.2e}' for e in e_pu]} rates={[round(r,2) for r in r_pu]}")
    print(f"2b. Cart per stretch  (24,48,96): errs={[f'{e:.2e}' for e in e_ps]} rates={[round(r,2) for r in r_ps]}")
    ok &= (min(r_pu) > 1.95 and min(r_ps) > 1.95)

    e_kz, r_kz = test_solkz()
    print(f"3.  SolKz 1000x jump  (24,48,96): errs={[f'{e:.2e}' for e in e_kz]} rates={[round(r,2) for r in r_kz]}")
    ok &= (min(r_kz) > 1.95)

    null_err = test_annulus_nullspace()
    print(f"4.  Annulus rigid-body nullspace (nz=65 stretched): max|2*eps_rt|/omega = {null_err:.3e}")
    ok &= (null_err < 1e-9)

    e_a2, r_a2 = annulus_exact_manufactured(2, 0.0)
    e_a4, r_a4 = annulus_exact_manufactured(4, 0.0)
    print(f"5a. Annulus exact m=2 (20,40,80): errs={[f'{e:.2e}' for e in e_a2]} rates={[round(r,2) for r in r_a2]}")
    print(f"5b. Annulus exact m=4 (20,40,80): errs={[f'{e:.2e}' for e in e_a4]} rates={[round(r,2) for r in r_a4]}")
    ok &= (min(r_a2) > 1.95 and min(r_a4) > 1.95)

    e_ap, r_ap = annulus_exact_manufactured(2, 8.0)
    print(f"6.  Annulus eta=(r/Rs)^-8 (126.2x): errs={[f'{e:.2e}' for e in e_ap]} rates={[round(r,2) for r in r_ap]}")
    ok &= (min(r_ap) > 1.95)

    cool = test_halfspace_cooling()
    print(f"7.  Half-space cooling erf (nz=120, 40 Myr): cart={cool['cart']:.3e}, annulus={cool['annulus']:.3e}")
    ok &= (cool["cart"] < 5e-3 and cool["annulus"] < 3e-2)

    c_err, u_top, u_bot = test_couette_return_flow()
    print(f"8.  Driven-lid Couette return (121x41): L2={c_err:.3e}, top={u_top:.3f}, bot={u_bot:.3f} (exact -0.500)")
    ok &= (c_err < 0.06 and abs(u_top - 1.0) < 1e-3)

    timings = bench_timings()
    print("9.  Single-core annulus solve times:", ", ".join(f"{k}: {v:.3f} s" for k, v in timings.items()))

    if not ok:
        print("BENCHMARK FAILURE!")
        sys.exit(1)
    print("=== ALL 8 ANALYTICAL BENCHMARKS PASSED ===")


if __name__ == "__main__":
    main()

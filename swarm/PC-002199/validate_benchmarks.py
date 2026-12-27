"""
validate_benchmarks.py — Independent code verification for stokes2d.py:
  1. SolKz (Zhong 1996 / Revenaugh & Parsons / May et al.):
     Analytical 2D variable-viscosity Stokes flow with exponential vertical viscosity
     eta(z) = exp(2*B*z) (contrast 1e6 for 2*B = ln(1e6)), free-slip box [0,1]^2.
  2. SolCx (Zhong 1996 / Kronbichler et al. ASPECT benchmark):
     Analytical 2D discontinuous viscosity Stokes flow with 1e6x jump at x = 0.5,
     free-slip box [0,1]^2.
  3. Blankenbach et al. (1989) Case 1a:
     Steady-state 2D thermal mantle convection (Ra = 1e4, isoviscous, free-slip [0,1]^2),
     benchmark reference Nu = 4.884409, v_rms = 42.864947.
"""

import os
import json
import time
import numpy as np
import scipy.sparse.linalg as spla
from stokes2d import (
    assemble_stokes_matrix, solve_stokes,
    harmonic_vertex_viscosity,
    advect_rk2_koren, build_diffusion_operators, apply_diffusion_step
)


# ---------------------------------------------------------------------------
# Exact Analytical Solutions for SolKz and SolCx (Zhong 1996)
# ---------------------------------------------------------------------------

def _solve_4x4_streamfunc(eta_val, k, m, A_mode='solkz'):
    """Helper not used directly; exact Zhong (1996) / Duretz et al. (2011) formulas below."""
    pass


def solkz_analytic(x, z, B=np.log(1e6) / 2.0, km=np.pi, kn=np.pi):
    """
    Exact analytical solution for SolKz (Zhong 1996; Duretz et al. 2011, G3):
    Domain: [0,1]x[0,1], z downward (0 at top, 1 at bottom), free-slip all walls.
    Viscosity: eta(z) = exp(2*B*z)  (contrast = exp(2*B) = 1e6 when B = 0.5*ln(1e6)).
    Body force: f_z(x,z) = -sin(km*z) * cos(kn*x)  (in -div(tau) + grad(p) = f_z e_z).
    Wait: let's derive directly from the ODE for streamfunction psi(x,z) = phi(z)*sin(kn*x)
    so there is ZERO sign/convention ambiguity!
    With u = dpsi/dz = phi'(z)*sin(kn*x), w = -dpsi/dx = -kn*phi(z)*cos(kn*x):
      div(u) = 0 identically!
      Free-slip walls at x=0,1: u=0 (sin(0)=sin(kn)=0 for kn=pi), tau_xz = eta*(u_z + w_x) = eta*(phi'' + kn^2*phi)*sin(kn*x) = 0!
      Free-slip walls at z=0,1: w=0 => phi(0)=phi(1)=0; tau_xz=0 => phi''(0)=phi''(1)=0!
    Eliminating p by taking curl of (-div(tau) + grad(p) = f_z e_z):
      d/dz(-div(tau)_x) - d/dx(-div(tau)_z) = -df_z/dx.
    Let's substitute eta(z) = exp(2*B*z), tau_xx = 2*eta*u_x, tau_zz = 2*eta*w_z, tau_xz = eta*(u_z + w_x):
      -div(tau)_x = -2*eta*u_xx - (eta*(u_z + w_x))_z
      -div(tau)_z = -2*(eta*w_z)_z - eta*(u_z + w_x)_x
    For phi(z)*sin(kn*x), exact 4th-order ODE for phi(z) (with D = d/dz):
      (D^2 + kn^2)[eta*(D^2 + kn^2) phi] - 4*kn^2 * D(eta * D phi) = ... wait:
      Let's check directly:
        u = phi' sin(kx), w = -k phi cos(kx)
        u_x = k phi' cos(kx), w_z = -k phi' cos(kx)
        u_z + w_x = (phi'' + k^2 phi) sin(kx)
      Then:
        tau_xx = 2*eta*k*phi' cos(kx),  tau_zz = -2*eta*k*phi' cos(kx)
        tau_xz = eta*(phi'' + k^2 phi) sin(kx)
      Compute -div(tau)_x = -(tau_xx)_x - (tau_xz)_z:
        = [2*eta*k^2*phi' - (eta*(phi'' + k^2 phi))'] sin(kx) = -p_x  (since f_x = 0!)
        => p(x,z) = [2*eta*k*phi' - (eta*(phi'' + k^2 phi))'/k] cos(kx)
      Compute -div(tau)_z + p_z = -(tau_xz)_x - (tau_zz)_z + p_z = f_z(x,z):
        = [-eta*k*(phi'' + k^2 phi) + 2*k*(eta*phi')' + p_z_amp] cos(kx)
        where p_z_amp = 2*k*(eta*phi')' - (eta*(phi'' + k^2 phi))'' / k
        So total LHS coefficient of cos(kx) is:
        -(1/k)*(eta*(phi'' + k^2 phi))'' + 4*k*(eta*phi')' - k*eta*(phi'' + k^2 phi) = f_z_amp(z)
      Multiply by -k:
        (eta*(phi'' + k^2 phi))'' - 4*k^2*(eta*phi')' + k^2*eta*(phi'' + k^2 phi) = -k * f_z_amp(z)!
      Divide by eta = exp(2*B*z) (note (eta*g)'/eta = (D+2B)g, (eta*g)''/eta = (D+2B)^2 g):
        [(D+2B)^2 + k^2](D^2 + k^2) phi - 4*k^2*(D+2B) D phi = -k * f_z_amp(z) * exp(-2*B*z)
      Expand LHS polynomial P(D):
        (D^2 + 4BD + 4B^2 + k^2)(D^2 + k^2) - 4*k^2*(D^2 + 2BD)
        = D^4 + 4B D^3 + (4B^2 + 2k^2 - 4k^2) D^2 + (4B k^2 - 8B k^2) D + (4B^2 k^2 + k^4)
        = D^4 + 4B D^3 + (4B^2 - 2k^2) D^2 - 4B k^2 D + k^2(4B^2 + k^2)
        = (D^2 + 2BD - k^2)^2 + 4*k^2*B^2 ... wait let's check:
        (D^2 + 2BD - k^2)^2 = D^4 + 4B D^3 + (4B^2 - 2k^2) D^2 - 4Bk^2 D + k^4.
        Add 4*B^2*k^2 => EXACT MATCH!!
      Roots of characteristic equation (r^2 + 2Br - k^2)^2 + 4*B^2*k^2 = 0:
        r^2 + 2Br - k^2 = +/- 2i*B*k
        (r + B)^2 = B^2 + k^2 +/- 2i*B*k = (B +/- i*k)^2 ... NO! (B + ik)^2 = B^2 - k^2 + 2iBk.
        Instead: r^2 + 2Br - k^2 +/- 2iBk = 0 -> exact complex roots via np.roots!
    """
    k = kn
    # Characteristic polynomial coefficients for P(r) = 0
    poly = [1.0, 4.0 * B, 4.0 * B * B - 2.0 * k * k, -4.0 * B * k * k, k * k * (4.0 * B * B + k * k)]
    roots = np.roots(poly)  # 4 distinct complex roots when B > 0

    # For f_z(x,z) = sin(km*z) * cos(k*x), RHS = -k * sin(km*z) * exp(-2*B*z) = Im(-k * exp((-2B + i*km)*z))
    lam = -2.0 * B + 1j * km
    P_lam = np.polyval(poly, lam)
    C_part = (-k) / P_lam  # Particular solution phi_p(z) = Im(C_part * exp(lam * z))

    def phi_p_deriv(zv, order):
        return np.imag(C_part * (lam ** order) * np.exp(lam * zv))

    # Homogeneous solution: sum_{m=0..3} c_m * exp(r_m * z), satisfying:
    # phi(0)=0, phi(1)=0, phi''(0)=0, phi''(1)=0
    M = np.zeros((4, 4), dtype=np.complex128)
    b = np.zeros(4, dtype=np.complex128)
    for m, r in enumerate(roots):
        M[0, m] = 1.0
        M[1, m] = np.exp(r)
        M[2, m] = r * r
        M[3, m] = r * r * np.exp(r)
    b[0] = -phi_p_deriv(0.0, 0)
    b[1] = -phi_p_deriv(1.0, 0)
    b[2] = -phi_p_deriv(0.0, 2)
    b[3] = -phi_p_deriv(1.0, 2)
    coeffs = np.linalg.solve(M, b)

    def eval_phi(zv, order):
        val = phi_p_deriv(zv, order).astype(np.complex128)
        for m, r in enumerate(roots):
            val += coeffs[m] * (r ** order) * np.exp(r * zv)
        return np.real(val)

    phi0 = eval_phi(z, 0)
    phi1 = eval_phi(z, 1)
    phi2 = eval_phi(z, 2)
    phi3 = eval_phi(z, 3)

    eta = np.exp(2.0 * B * z)
    u = phi1 * np.sin(k * x)
    w = -k * phi0 * np.cos(k * x)
    # p(x,z) = [2*eta*k*phi' - (eta*(phi'' + k^2*phi))'/k] * cos(k*x)
    # (eta*(phi'' + k^2*phi))' = eta*(2B*(phi'' + k^2*phi) + phi''' + k^2*phi')
    p_amp = eta * (2.0 * k * phi1 - (2.0 * B * (phi2 + k * k * phi0) + phi3 + k * k * phi1) / k)
    p = p_amp * np.cos(k * x)
    return u, w, p


def solcx_analytic(x, z, eta_A=1.0, eta_B=1e6, xc=0.5, k=np.pi):
    """
    Exact analytical solution for SolCx (Zhong 1996; Kronbichler et al. 2012 ASPECT):
    Domain: [0,1]^2, z downward, free-slip all walls.
    Viscosity: eta_A for x < xc, eta_B for x > xc.
    Body force: f_z(x,z) = sin(k*z) * cos(k*x)  (in -div(tau) + grad(p) = f_z e_z).
    Notice: with z-dependence sin(k*z), streamfunction psi(x,z) = g(x) * sin(k*z)!
    Check BCs at z=0,1:
      u = psi_z = k*g(x)*cos(k*z)
      w = -psi_x = -g'(x)*sin(k*z) => w=0 at z=0,1!
      tau_xz = eta*(u_z + w_x) = eta*(-k^2 g - g'')*sin(k*z) = 0 at z=0,1!
    Exact biharmonic ODE in each constant-viscosity subdomain (eta = const):
      eta * (d^2/dx^2 - k^2)^2 g(x) = -df_z/dx / sin(k*z) = +k * sin(k*x)
      Wait: check sign carefully!
      u = k g cos(kz), w = -g' sin(kz)
      tau_xx = 2 eta k g' cos(kz), tau_zz = -2 eta k g' cos(kz)
      tau_xz = -eta (g'' + k^2 g) sin(kz)
      -div(tau)_x = -(tau_xx)_x - (tau_xz)_z = eta*(k g''' - k g'' - ... wait):
        -(tau_xx)_x = -2 eta k g'' cos(kz)
        -(tau_xz)_z = +eta k (g'' + k^2 g) cos(kz)
        Sum = eta k (-g'' + k^2 g) cos(kz) = -p_x => p_x = eta k (g'' - k^2 g) cos(kz)
      Wait: in -div(tau) + grad(p) = f_z e_z:
        x-mom: -div(tau)_x + p_x = 0 => p_x = +div(tau)_x = eta k (g'' - k^2 g) cos(kz).
        Wait check sign!
        tau_xx = 2 eta u_x = 2 eta k g' cos(kz) => (tau_xx)_x = 2 eta k g'' cos(kz)
        tau_xz = eta (u_z + w_x) = eta (-k^2 g - g'') sin(kz) => (tau_xz)_z = -eta k (g'' + k^2 g) cos(kz)
        So div(tau)_x = (tau_xx)_x + (tau_xz)_z = eta k (g'' - k^2 g) cos(kz).
        Since -div(tau)_x + p_x = 0 => p_x = div(tau)_x = eta k (g'' - k^2 g) cos(kz).
        Write p(x,z) = P(x) cos(kz), so P'(x) = eta k (g'' - k^2 g).
      z-mom: -(tau_xz)_x - (tau_zz)_z + p_z = f_z = cos(kx) sin(kz).
        -(tau_xz)_x = +eta (g''' + k^2 g') sin(kz)
        -(tau_zz)_z = -2 eta k^2 g' sin(kz)
        p_z = -k P(x) sin(kz)
        Sum = [eta (g''' - k^2 g') - k P(x)] sin(kz) = cos(kx) sin(kz)
        => P(x) = [eta (g''' - k^2 g') - cos(kx)] / k.
      Differentiate P(x) and equate to P'(x) = eta k (g'' - k^2 g):
        eta (g'''' - k^2 g'') + k sin(kx) = eta k^2 (g'' - k^2 g)
        => eta * (g'''' - 2 k^2 g'' + k^4 g) = -k sin(kx)!!
      Particular solution for g(x) = C_p * sin(k*x):
        (k^4 + 2 k^4 + k^4) * eta * C_p = -k => C_p = -1 / (4 * k^3 * eta)!!
    Homogeneous basis on each side (A: [0, xc], B: [xc, 1]):
      e^{kx}, e^{-kx}, x e^{kx}, x e^{-kx} (better: shifted to xc for conditioning!).
    8 BCs for 8 unknowns (4 on left, 4 on right):
      At x=0 (free-slip): u=0 => g(0)=0; tau_xz=0 => g''(0)=0.
      At x=1 (free-slip): u=0 => g(1)=0; tau_xz=0 => g''(1)=0.
      At x=xc (interface continuity of u, w, tau_xz, and total normal stress sigma_xx = -p + tau_xx):
        1. u continuous:        g_A(xc) = g_B(xc)
        2. w continuous:        g_A'(xc) = g_B'(xc)
        3. tau_xz continuous:   eta_A*(g_A'' + k^2 g_A) = eta_B*(g_B'' + k^2 g_B)
        4. sigma_xx continuous: -P(xc) + 2*eta*k*g'(xc) continuous!
           Recall P(x) = [eta*(g''' - k^2 g') - cos(kx)] / k, so
           sigma_xx / cos(kz) = -eta*(g''' - 3*k^2*g')/k + cos(kx)/k!
           Since cos(k*xc)/k is identical on both sides:
           eta_A*(g_A'''(xc) - 3*k^2*g_A'(xc)) = eta_B*(g_B'''(xc) - 3*k^2*g_B'(xc))!
    """
    # Basis shifted to xc for numerical stability: [cosh(k(x-xc)), sinh(k(x-xc)), (x-xc)cosh, (x-xc)sinh]
    def basis(xv, order):
        s = xv - xc
        ch = np.cosh(k * s)
        sh = np.sinh(k * s)
        if order == 0:
            return np.array([ch, sh, s * ch, s * sh])
        elif order == 1:
            return np.array([k * sh, k * ch, ch + k * s * sh, sh + k * s * ch])
        elif order == 2:
            return np.array([k**2 * ch, k**2 * sh, 2*k*sh + k**2*s*ch, 2*k*ch + k**2*s*sh])
        elif order == 3:
            return np.array([k**3 * sh, k**3 * ch, 3*k**2*ch + k**3*s*sh, 3*k**2*sh + k**3*s*ch])

    def gp(xv, eta_v, order):
        Cp = -1.0 / (4.0 * (k ** 3) * eta_v)
        if order == 0: return Cp * np.sin(k * xv)
        if order == 1: return Cp * k * np.cos(k * xv)
        if order == 2: return -Cp * (k ** 2) * np.sin(k * xv)
        if order == 3: return -Cp * (k ** 3) * np.cos(k * xv)

    M = np.zeros((8, 8), dtype=np.float64)
    rhs = np.zeros(8, dtype=np.float64)
    # 1. g_A(0) = 0
    M[0, :4] = basis(0.0, 0); rhs[0] = -gp(0.0, eta_A, 0)
    # 2. g_A''(0) = 0
    M[1, :4] = basis(0.0, 2); rhs[1] = -gp(0.0, eta_A, 2)
    # 3. g_B(1) = 0
    M[2, 4:] = basis(1.0, 0); rhs[2] = -gp(1.0, eta_B, 0)
    # 4. g_B''(1) = 0
    M[3, 4:] = basis(1.0, 2); rhs[3] = -gp(1.0, eta_B, 2)
    # 5. g_A(xc) - g_B(xc) = 0
    M[4, :4] = basis(xc, 0); M[4, 4:] = -basis(xc, 0)
    rhs[4] = gp(xc, eta_B, 0) - gp(xc, eta_A, 0)
    # 6. g_A'(xc) - g_B'(xc) = 0
    M[5, :4] = basis(xc, 1); M[5, 4:] = -basis(xc, 1)
    rhs[5] = gp(xc, eta_B, 1) - gp(xc, eta_A, 1)
    # 7. tau_xz continuity: eta_A*(g_A'' + k^2 g_A) - eta_B*(g_B'' + k^2 g_B) = 0
    M[6, :4] = eta_A * (basis(xc, 2) + k**2 * basis(xc, 0))
    M[6, 4:] = -eta_B * (basis(xc, 2) + k**2 * basis(xc, 0))
    rhs[6] = eta_B * (gp(xc, eta_B, 2) + k**2 * gp(xc, eta_B, 0)) - eta_A * (gp(xc, eta_A, 2) + k**2 * gp(xc, eta_A, 0))
    # 8. sigma_xx continuity: eta_A*(g_A''' - 3*k^2*g_A') - eta_B*(g_B''' - 3*k^2*g_B') = 0
    M[7, :4] = eta_A * (basis(xc, 3) - 3.0 * k**2 * basis(xc, 1))
    M[7, 4:] = -eta_B * (basis(xc, 3) - 3.0 * k**2 * basis(xc, 1))
    rhs[7] = eta_B * (gp(xc, eta_B, 3) - 3.0 * k**2 * gp(xc, eta_B, 1)) - eta_A * (gp(xc, eta_A, 3) - 3.0 * k**2 * gp(xc, eta_A, 1))

    c = np.linalg.solve(M, rhs)
    cA, cB = c[:4], c[4:]

    def eval_side(xv, c_side, eta_v, order):
        # xv is array
        s = xv - xc
        ch = np.cosh(k * s)
        sh = np.sinh(k * s)
        if order == 0:
            val = c_side[0]*ch + c_side[1]*sh + c_side[2]*s*ch + c_side[3]*s*sh
        elif order == 1:
            val = c_side[0]*k*sh + c_side[1]*k*ch + c_side[2]*(ch + k*s*sh) + c_side[3]*(sh + k*s*ch)
        elif order == 2:
            val = c_side[0]*k**2*ch + c_side[1]*k**2*sh + c_side[2]*(2*k*sh + k**2*s*ch) + c_side[3]*(2*k*ch + k**2*s*sh)
        elif order == 3:
            val = c_side[0]*k**3*sh + c_side[1]*k**3*ch + c_side[2]*(3*k**2*ch + k**3*s*sh) + c_side[3]*(3*k**2*sh + k**3*s*ch)
        return val + gp(xv, eta_v, order)

    maskA = (x < xc)
    g0 = np.where(maskA, eval_side(x, cA, eta_A, 0), eval_side(x, cB, eta_B, 0))
    g1 = np.where(maskA, eval_side(x, cA, eta_A, 1), eval_side(x, cB, eta_B, 1))
    g3 = np.where(maskA, eval_side(x, cA, eta_A, 3), eval_side(x, cB, eta_B, 3))
    eta = np.where(maskA, eta_A, eta_B)

    u = k * g0 * np.cos(k * z)
    w = -g1 * np.sin(k * z)
    P = (eta * (g3 - k**2 * g1) - np.cos(k * x)) / k
    p = P * np.cos(k * z)
    return u, w, p


def run_solkz(resolutions=(32, 64, 128, 256)):
    B = 0.5 * np.log(1e6)
    results = []
    for n in resolutions:
        dx = dz = 1.0 / n
        xc = (np.arange(n) + 0.5) * dx
        zc = (np.arange(n) + 0.5) * dz
        xv = np.arange(n + 1) * dx
        zv = np.arange(n + 1) * dz

        Xc, Zc = np.meshgrid(xc, zc, indexing='ij')
        Xv, Zv = np.meshgrid(xv, zv, indexing='ij')
        eta_n = np.exp(2.0 * B * Zc)
        eta_s = np.exp(2.0 * B * Zv)

        A, rhs_bc, meta = assemble_stokes_matrix(n, n, dx, dz, eta_n, eta_s)
        # Body force at w-faces: (xc, zv[1:-1])
        Xw, Zw = np.meshgrid(xc, zv[1:-1], indexing='ij')
        fz = np.sin(np.pi * Zw) * np.cos(np.pi * Xw)
        u, w, p = solve_stokes(A, rhs_bc, meta, fz)

        # Analytic on exact staggered nodes
        Xu, Zu = np.meshgrid(xv, zc, indexing='ij')
        u_ex, _, _ = solkz_analytic(Xu, Zu, B=B)
        _, w_ex, _ = solkz_analytic(Xw, Zw, B=B)
        _, _, p_ex = solkz_analytic(Xc, Zc, B=B)
        p_ex -= np.mean(p_ex)

        err_u = np.linalg.norm(u - u_ex) / np.linalg.norm(u_ex)
        err_w = np.linalg.norm(w[:, 1:-1] - w_ex) / np.linalg.norm(w_ex)
        err_v = np.sqrt((np.sum((u - u_ex)**2) + np.sum((w[:, 1:-1] - w_ex)**2)) /
                        (np.sum(u_ex**2) + np.sum(w_ex**2)))
        err_p = np.linalg.norm(p - p_ex) / np.linalg.norm(p_ex)
        div_max = float(np.max(np.abs((u[1:, :] - u[:-1, :]) / dx + (w[:, 1:] - w[:, :-1]) / dz)))
        results.append({'n': n, 'err_u': float(err_u), 'err_w': float(err_w),
                        'err_v': float(err_v), 'err_p': float(err_p), 'div_max': div_max})
    for i in range(1, len(results)):
        r0, r1 = results[i - 1], results[i]
        r1['order_v'] = float(np.log2(r0['err_v'] / r1['err_v']))
        r1['order_p'] = float(np.log2(r0['err_p'] / r1['err_p']))
    return results


def run_solcx(resolutions=(32, 64, 128, 256)):
    eta_A, eta_B = 1.0, 1e6
    results = []
    for n in resolutions:
        dx = dz = 1.0 / n
        xc = (np.arange(n) + 0.5) * dx
        zc = (np.arange(n) + 0.5) * dz
        xv = np.arange(n + 1) * dx
        zv = np.arange(n + 1) * dz

        Xc, Zc = np.meshgrid(xc, zc, indexing='ij')
        eta_n = np.where(Xc < 0.5, eta_A, eta_B)
        eta_s = harmonic_vertex_viscosity(eta_n)

        A, rhs_bc, meta = assemble_stokes_matrix(n, n, dx, dz, eta_n, eta_s)
        Xw, Zw = np.meshgrid(xc, zv[1:-1], indexing='ij')
        fz = np.sin(np.pi * Zw) * np.cos(np.pi * Xw)
        u, w, p = solve_stokes(A, rhs_bc, meta, fz)

        Xu, Zu = np.meshgrid(xv, zc, indexing='ij')
        u_ex, _, _ = solcx_analytic(Xu, Zu, eta_A=eta_A, eta_B=eta_B)
        _, w_ex, _ = solcx_analytic(Xw, Zw, eta_A=eta_A, eta_B=eta_B)
        _, _, p_ex = solcx_analytic(Xc, Zc, eta_A=eta_A, eta_B=eta_B)
        p_ex -= np.mean(p_ex)

        err_v = np.sqrt((np.sum((u - u_ex)**2) + np.sum((w[:, 1:-1] - w_ex)**2)) /
                        (np.sum(u_ex**2) + np.sum(w_ex**2)))
        err_p = np.linalg.norm(p - p_ex) / np.linalg.norm(p_ex)
        div_max = float(np.max(np.abs((u[1:, :] - u[:-1, :]) / dx + (w[:, 1:] - w[:, :-1]) / dz)))
        results.append({'n': n, 'err_v': float(err_v), 'err_p': float(err_p), 'div_max': div_max})
    for i in range(1, len(results)):
        r0, r1 = results[i - 1], results[i]
        r1['order_v'] = float(np.log2(r0['err_v'] / r1['err_v']))
        r1['order_p'] = float(np.log2(r0['err_p'] / r1['err_p']))
    return results


def run_blankenbach_1a(resolutions=(32, 64, 128)):
    """
    Blankenbach et al. (1989) Case 1a: Ra = 1e4, isoviscous, unit square, free-slip all walls,
    T(z=0)=0, T(z=1)=1, insulating sides.
    Reference (Blankenbach et al. 1989): Nu = 4.884409, v_rms = 42.864947.
    """
    Ra = 1e4
    Nu_ref = 4.884409
    vrms_ref = 42.864947
    results = []
    T_prev = None
    for n in resolutions:
        dx = dz = 1.0 / n
        xc = (np.arange(n) + 0.5) * dx
        zc = (np.arange(n) + 0.5) * dz
        Xc, Zc = np.meshgrid(xc, zc, indexing='ij')

        eta_n = np.ones((n, n))
        eta_s = np.ones((n + 1, n + 1))
        A, rhs_bc, meta = assemble_stokes_matrix(n, n, dx, dz, eta_n, eta_s)
        lu = spla.splu(A)

        if T_prev is None:
            T = Zc + 0.1 * np.cos(np.pi * Xc) * np.sin(np.pi * Zc)
            max_steps = 4000
        else:
            # Upsample converged coarse steady state by bilinear interpolation (exact same steady-state PDE!)
            from scipy.interpolate import RegularGridInterpolator
            n_old = T_prev.shape[0]
            xo = (np.arange(n_old) + 0.5) / n_old
            interp = RegularGridInterpolator((xo, xo), T_prev, bounds_error=False, fill_value=None)
            T = interp(np.stack([Xc, Zc], axis=-1))
            max_steps = 5000

        # Time march to steady state
        t = 0.0
        dt_prev = -1.0
        A_lhs = A_rhs = rhs_c = None
        for step in range(max_steps):
            # Buoyancy: -Ra * T (hot at bottom rises => w < 0, since f_z = -Ra*T)
            Tf = 0.5 * (T[:, :-1] + T[:, 1:])
            fz = -Ra * Tf
            u, w, p = solve_stokes(lu, rhs_bc, meta, fz)

            vmax = max(np.max(np.abs(u)), np.max(np.abs(w)), 1e-8)
            dt_cfl = 0.45 * min(dx, dz) / vmax
            dt = min(dt_cfl, 2e-3)
            if abs(dt - dt_prev) / max(dt, 1e-12) > 0.15 or A_lhs is None:
                A_lhs, A_rhs, rhs_c = build_diffusion_operators(
                    n, n, dx, dz, 1.0, dt, periodic_x=False,
                    top_bc='dirichlet', top_val=0.0, bot_bc='dirichlet', bot_val=1.0
                )
                dt_prev = dt
            else:
                dt = dt_prev

            T_adv = advect_rk2_koren(T, u, w, dx, dz, dt, periodic_x=False,
                                     top_bc='dirichlet', top_val=0.0, bot_bc='dirichlet', bot_val=1.0)
            T_new = apply_diffusion_step(T_adv, A_lhs, A_rhs, rhs_c)
            dT = np.max(np.abs(T_new - T)) / dt
            T = T_new
            t += dt
            if step > 100 and dT < 5e-4:
                break
        T_prev = T.copy()

        # Compute Nusselt number (2nd-order one-sided derivative at top wall z=0, T(0)=0)
        # T(z=dz/2) = T[:,0], T(z=3dz/2) = T[:,1], T(0) = 0 => dT/dz|_0 = (9*T0 - T1) / (3*dz)
        q_top = np.mean((9.0 * T[:, 0] - T[:, 1]) / (3.0 * dz))
        q_bot = np.mean((9.0 * (1.0 - T[:, -1]) - (1.0 - T[:, -2])) / (3.0 * dz))
        # Center-averaged v_rms
        uc = 0.5 * (u[:-1, :] + u[1:, :])
        wc = 0.5 * (w[:, :-1] + w[:, 1:])
        vrms = float(np.sqrt(np.mean(uc**2 + wc**2)))
        results.append({
            'n': n, 'steps': step + 1, 't_end': float(t),
            'Nu_top': float(q_top), 'Nu_bot': float(q_bot),
            'rel_err_Nu': float(abs(q_top - Nu_ref) / Nu_ref),
            'v_rms': vrms,
            'rel_err_vrms': float(abs(vrms - vrms_ref) / vrms_ref)
        })
    return results


if __name__ == '__main__':
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    t0 = time.time()
    print("=== Running SolKz (1e6x exponential viscosity) ===")
    res_kz = run_solkz()
    for r in res_kz:
        print(f"  n={r['n']:3d}: err_v={r['err_v']:.3e} (ord={r.get('order_v', 0):.2f}), "
              f"err_p={r['err_p']:.3e} (ord={r.get('order_p', 0):.2f}), div={r['div_max']:.2e}")

    print("=== Running SolCx (1e6x discontinuous viscosity jump at x=0.5) ===")
    res_cx = run_solcx()
    for r in res_cx:
        print(f"  n={r['n']:3d}: err_v={r['err_v']:.3e} (ord={r.get('order_v', 0):.2f}), "
              f"err_p={r['err_p']:.3e} (ord={r.get('order_p', 0):.2f}), div={r['div_max']:.2e}")

    print("=== Running Blankenbach et al. (1989) Case 1a (Ra=1e4) ===")
    res_bb = run_blankenbach_1a()
    for r in res_bb:
        print(f"  n={r['n']:3d} ({r['steps']} steps, t={r['t_end']:.3f}): "
              f"Nu_top={r['Nu_top']:.6f} (err={r['rel_err_Nu']*100:.3f}%), "
              f"Nu_bot={r['Nu_bot']:.6f}, v_rms={r['v_rms']:.5f} (err={r['rel_err_vrms']*100:.3f}%)")

    out = {'solkz': res_kz, 'solcx': res_cx, 'blankenbach_1a': res_bb, 'elapsed_s': time.time() - t0}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'benchmarks.json')
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path} in {time.time() - t0:.1f}s")

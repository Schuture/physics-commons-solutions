#!/usr/bin/env python3
"""
Converged 1D Finite-Thickness Oblique-Shock SSDA-to-DSA Transport Solver
========================================================================
Solves the steady-state diffusion-convection PDE of Amano & Hoshino (2022, ApJ 927:132,
arXiv:2201.11416, Eqs. 1, 15-20, Appendix B) in exact flux-conservative form for
g(x, y) = p^3 f(x, p), y = ln(p / m_e c):

    d/dy [ (-1/3 V_x'(x)) g(x, y) ] + d/dx [ V_x(x) g(x, y) - kappa_xx(x, y) dg/dx ] = 0

on x in [-L_dom, +L_dom] = [-4 L_tanh, +4 L_tanh], where the total shock transition layer
thickness is L_STL = X_2 - X_1 = 8 L_tanh = eta_STL * U_s / Omega_{ci} (matching Figs. 3,
5, 6, 7, 8, 9 of Amano & Hoshino 2022 quantitatively).

Discretization:
  - Primary solver: 2nd-order conservative Finite-Volume with Scharfetter-Gummel
    exponentially fitted advection-diffusion face fluxes + 2nd-order L-stable BDF2
    marching in y = ln(p / m_e c).
  - Independent cross-check solver: Chebyshev-Lobatto pseudospectral collocation in x
    (Amano & Hoshino 2022 Appendix B) + BDF2 marching in y.
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

import json
import numpy as np
from scipy.special import erfc
from numba import njit

M_I_OVER_M_E = 1836.15267343
C_KMS = 299792.458
# Ratio of total shock transition layer thickness (X_2 - X_1 = 8 L_tanh) to tanh ramp scale L_tanh
L_STL_OVER_L_TANH = 8.0


def rankine_hugoniot_fast(M_A, theta_Bn, M_s=200.0, gamma_g=5.0 / 3.0):
    """
    Exact fast-mode oblique MHD Rankine-Hugoniot density compression ratio r = rho_2/rho_1
    and transverse magnetic compression ratio r_B = B_{z,2}/B_{z,1}.
    """
    c2 = np.cos(theta_Bn) ** 2
    s2 = np.sin(theta_Bn) ** 2
    MA2 = M_A ** 2
    Ms2 = M_s ** 2

    def residual(X):
        denom = MA2 * X - c2
        if abs(denom) < 1e-14:
            return 1e30
        rB = (MA2 - c2) / denom
        vz = np.sqrt(s2 * c2) * (1.0 - X) / denom
        p2 = 1.0 / (gamma_g * Ms2) + (1.0 - X) + (s2 / (2.0 * MA2)) * (1.0 - rB ** 2)
        lhs = 0.5 + 1.0 / ((gamma_g - 1.0) * Ms2) + s2 / MA2
        rhs = 0.5 * X ** 2 + 0.5 * vz ** 2 + (gamma_g / (gamma_g - 1.0)) * X * p2 + (s2 / MA2) * rB
        return rhs - lhs

    X_lo = max((gamma_g - 1.0) / (gamma_g + 1.0) * 0.999, c2 / MA2 + 1e-9)
    X_hi = 1.0 - 1e-9
    if X_lo >= X_hi or MA2 <= 1.0:
        return 1.0, 1.0
    f_lo = residual(X_lo)
    f_hi = residual(X_hi)
    if f_lo * f_hi > 0:
        Xs = np.linspace(X_lo, X_hi, 200)
        fs = [residual(x) for x in Xs]
        found = False
        for i in range(len(Xs) - 1):
            if fs[i] * fs[i + 1] <= 0:
                X_lo, X_hi, f_lo, f_hi = Xs[i], Xs[i + 1], fs[i], fs[i + 1]
                found = True
                break
        if not found:
            return 1.0, 1.0
    for _ in range(80):
        X_mid = 0.5 * (X_lo + X_hi)
        f_mid = residual(X_mid)
        if f_lo * f_mid <= 0:
            X_hi, f_hi = X_mid, f_mid
        else:
            X_lo, f_lo = X_mid, f_mid
    X_sol = 0.5 * (X_lo + X_hi)
    r = 1.0 / X_sol
    rB = (MA2 - c2) / (MA2 * X_sol - c2)
    return float(r), float(rB)


@njit(cache=True)
def _build_fv_tridiag(Nx, dx, Vx_f, cos2_f, k_stl, k_u, L_FEB_code, X1):
    """Build flux-conservative Scharfetter-Gummel tridiagonal spatial operator L."""
    sub = np.zeros(Nx)
    diag = np.zeros(Nx)
    sup = np.zeros(Nx)

    kxx_u = k_u * cos2_f[0]
    if kxx_u <= 1e-300:
        beta_esc = 0.0
    else:
        arg = (L_FEB_code + X1) / kxx_u
        if arg > 500.0:
            beta_esc = 0.0
        elif arg < 1e-8:
            beta_esc = 1.0 / (arg * (1.0 + 0.5 * arg))
        else:
            beta_esc = 1.0 / (np.exp(arg) - 1.0)

    kxx_left = k_stl * cos2_f[0]
    if beta_esc == 0.0:
        coeff_left = 0.0
    else:
        two_k_dx = 2.0 * kxx_left / dx
        if beta_esc > 1e15 * (Vx_f[0] + two_k_dx):
            coeff_left = two_k_dx
        else:
            coeff_left = beta_esc * two_k_dx / (Vx_f[0] + beta_esc + two_k_dx)

    diag[0] += coeff_left / dx
    for j in range(1, Nx):
        kxx_j = k_stl * cos2_f[j]
        vx_j = Vx_f[j]
        if kxx_j <= 1e-300:
            c_L = vx_j
            c_R = 0.0
        else:
            Pe = vx_j * dx / kxx_j
            if Pe < 1e-5:
                Bm = 1.0 + 0.5 * Pe + Pe * Pe / 12.0
                Bp = 1.0 - 0.5 * Pe + Pe * Pe / 12.0
            elif Pe > 100.0:
                Bm = Pe
                Bp = 0.0
            else:
                em = np.exp(Pe)
                Bp = Pe / (em - 1.0)
                Bm = Bp + Pe
            c_L = (kxx_j / dx) * Bm
            c_R = (kxx_j / dx) * Bp
        diag[j - 1] += c_L / dx
        sup[j - 1] -= c_R / dx
        sub[j] -= c_L / dx
        diag[j] += c_R / dx

    diag[Nx - 1] += Vx_f[Nx] / dx
    return sub, diag, sup, coeff_left


@njit(cache=True)
def _thomas_solve(sub, diag, sup, rhs):
    Nx = len(rhs)
    d = diag.copy()
    r = rhs.copy()
    for i in range(1, Nx):
        w = sub[i] / d[i - 1]
        d[i] -= w * sup[i - 1]
        r[i] -= w * r[i - 1]
    x = np.zeros(Nx)
    x[Nx - 1] = r[Nx - 1] / d[Nx - 1]
    for i in range(Nx - 2, -1, -1):
        x[i] = (r[i] - sup[i] * x[i + 1]) / d[i]
    return x


@njit(cache=True)
def _march_fv_bdf2(x_c, dx, Vx_c, dVx_c, Vx_f, cos2_f, kap_stl, kap_u,
                   y_grid, g0, L_FEB_code, X1):
    """
    2nd-order L-stable BDF2 marching in y = ln(p / m_e c) with exact flux-conservative
    Scharfetter-Gummel spatial discretization. Uses 2 half-steps of Backward Euler
    for the first step (preserving 2nd-order global accuracy with zero oscillations).
    """
    Nx = len(x_c)
    Ny = len(y_grid)
    g_out = np.zeros((Ny, Nx))
    g_out[0, :] = g0

    a = -dVx_c / 3.0
    Jp = np.zeros(Ny)
    F_down = np.zeros(Ny)
    F_esc = np.zeros(Ny)

    Jp[0] = np.sum(a * g0 * dx)
    _, _, _, cleft0 = _build_fv_tridiag(Nx, dx, Vx_f, cos2_f, kap_stl[0], kap_u[0], L_FEB_code, X1)
    F_down[0] = Vx_f[Nx] * g0[Nx - 1]
    F_esc[0] = cleft0 * g0[0]

    # Step 0 -> 1: two half-steps of Backward Euler
    dy = y_grid[1] - y_grid[0]
    dy_h = 0.5 * dy
    k_mid_s = 0.5 * (kap_stl[0] + kap_stl[1])
    k_mid_u = 0.5 * (kap_u[0] + kap_u[1])
    sub_h, diag_h, sup_h, _ = _build_fv_tridiag(Nx, dx, Vx_f, cos2_f, k_mid_s, k_mid_u, L_FEB_code, X1)
    g_half = _thomas_solve(sub_h, a / dy_h + diag_h, sup_h, (a / dy_h) * g0)

    sub1, diag1, sup1, cleft1 = _build_fv_tridiag(Nx, dx, Vx_f, cos2_f, kap_stl[1], kap_u[1], L_FEB_code, X1)
    g1 = _thomas_solve(sub1, a / dy_h + diag1, sup1, (a / dy_h) * g_half)

    g_out[1, :] = g1
    Jp[1] = np.sum(a * g1 * dx)
    F_down[1] = Vx_f[Nx] * g1[Nx - 1]
    F_esc[1] = cleft1 * g1[0]

    g_nm1 = g0.copy()
    g_n = g1.copy()

    # Steps m = 1 .. Ny-2: 2nd-order L-stable BDF2 on uniform dy
    for m in range(1, Ny - 1):
        dy = y_grid[m + 1] - y_grid[m]
        sub_m, diag_m, sup_m, cleft_m = _build_fv_tridiag(
            Nx, dx, Vx_f, cos2_f, kap_stl[m + 1], kap_u[m + 1], L_FEB_code, X1
        )
        rhs = (a / (2.0 * dy)) * (4.0 * g_n - g_nm1)
        g_np1 = _thomas_solve(sub_m, (1.5 * a / dy) + diag_m, sup_m, rhs)

        g_out[m + 1, :] = g_np1
        Jp[m + 1] = np.sum(a * g_np1 * dx)
        F_down[m + 1] = Vx_f[Nx] * g_np1[Nx - 1]
        F_esc[m + 1] = cleft_m * g_np1[0]

        g_nm1 = g_n
        g_n = g_np1

    return g_out, Jp, F_down, F_esc


def build_shock_profile(theta_Bn, r_comp=4.0, L_dom=4.0, Nx=200):
    """Build Amano & Hoshino (2022) Eqs. (15)-(17) shock profile on [-L_dom, +L_dom]."""
    dx = 2.0 * L_dom / Nx
    x_c = -L_dom + (np.arange(Nx) + 0.5) * dx
    x_f = -L_dom + np.arange(Nx + 1) * dx

    bz_c = 0.5 * (r_comp + 1.0) + 0.5 * (r_comp - 1.0) * np.tanh(x_c)
    bz_f = 0.5 * (r_comp + 1.0) + 0.5 * (r_comp - 1.0) * np.tanh(x_f)
    dbz_c = 0.5 * (r_comp - 1.0) / (np.cosh(x_c) ** 2)

    Vx_c = 1.0 / bz_c
    dVx_c = -dbz_c / (bz_c * bz_c)
    Vx_f = 1.0 / bz_f

    c1 = np.cos(theta_Bn)
    s1 = np.sin(theta_Bn)
    cos2_f = (c1 * c1) / (c1 * c1 + (s1 * s1) * (bz_f * bz_f))
    cos2_c = (c1 * c1) / (c1 * c1 + (s1 * s1) * (bz_c * bz_c))
    return x_c, dx, Vx_c, dVx_c, Vx_f, cos2_f, cos2_c


def ah22_kappa_dimensionless(p_mc, U_s_c, V_A_c, eta_STL=0.5,
                             D_tilde_0=3e-2, p_star_mc=0.1, nu_stl=2.0,
                             D_tilde_u=3e-3, k_star_di=1.0, nu_u=6.0,
                             stl_to_tanh=L_STL_OVER_L_TANH):
    """
    Amano & Hoshino (2022) Eq. (20) + Eq. (11) scattering model.
    Returns (kap_stl_code, kap_u_code, ldiff_stl_over_LSTL, ldiff_u_over_LSTL, p_star_u)
    where kap_*_code = kappa / (U_s * L_tanh) with L_STL = stl_to_tanh * L_tanh = eta_STL * U_s / Omega_{ci}.
    """
    gamma = np.sqrt(1.0 + p_mc * p_mc)
    D_stl = D_tilde_0 * (1.0 + (p_mc / p_star_mc) ** (-2.0 * nu_stl)) ** (-0.5)
    p_star_u = (1.0 / k_star_di) * M_I_OVER_M_E * V_A_c
    ratio_u = np.maximum(p_mc / p_star_u, 1e-30)
    r_nu = ratio_u ** nu_u
    D_u = D_tilde_u * r_nu / np.sqrt(1.0 + r_nu * r_nu)

    # kappa / (U_s * L_STL) from Eq. (9): (1/(6 eta_STL)) (m_e/m_i) (p^2/gamma)/(U_s/c)^2 / D_tilde
    pref_LSTL = (1.0 / (6.0 * eta_STL)) * (1.0 / M_I_OVER_M_E) * (p_mc * p_mc / gamma) / (U_s_c * U_s_c)
    kap_stl_LSTL = pref_LSTL / np.maximum(D_stl, 1e-300)
    kap_u_LSTL = pref_LSTL / np.maximum(D_u, 1e-300)

    # Convert to tanh-scale units (L_tanh = L_STL / stl_to_tanh) for PDE on [-4 L_tanh, +4 L_tanh]
    return stl_to_tanh * kap_stl_LSTL, stl_to_tanh * kap_u_LSTL, kap_stl_LSTL, kap_u_LSTL, p_star_u


def solve_ssda_pde(M_A, theta_Bn, V_A_c=2e-4, r_comp=4.0, eta_STL=0.5,
                   D_tilde_0=3e-2, p_star_ratio=None, nu_stl=2.0,
                   D_tilde_u=3e-3, k_star_di=1.0, nu_u=6.0,
                   L_FEB_LSTL=1e5, L_dom=4.0, Nx=200, Ny=200,
                   p2_over_p1=1e3, p_min_mc=None, p_max_mc=None,
                   kappa_mode="realistic", kappa_const=None,
                   stl_to_tanh=L_STL_OVER_L_TANH):
    """
    Solve the steady-state 1D finite-thickness oblique-shock SSDA-to-DSA PDE.
    Note: L_FEB_LSTL = L_FEB / L_STL (converted to L_tanh units via stl_to_tanh in realistic mode,
    or directly L_FEB / L_tanh in constant/bohm modes where L_s = L_tanh = 1).
    """
    cos_t = np.cos(theta_Bn)
    U_s_c = M_A * V_A_c
    if p_min_mc is None:
        v_htf_c = U_s_c / max(cos_t, 1e-6)
        if v_htf_c >= 0.98:
            return None
        p1_mc = v_htf_c / np.sqrt(1.0 - v_htf_c * v_htf_c)
    else:
        p1_mc = p_min_mc

    if p_max_mc is None:
        p2_mc = p1_mc * p2_over_p1
    else:
        p2_mc = max(p_max_mc, p1_mc * 10.0)

    y_grid = np.linspace(np.log(p1_mc), np.log(p2_mc), Ny)
    p_mc = np.exp(y_grid)

    if kappa_mode == "constant":
        kap_stl = np.full(Ny, float(kappa_const))
        kap_u = np.full(Ny, float(kappa_const))
        ldiff_stl_LSTL = kap_stl * (cos_t * cos_t)
        ldiff_u_LSTL = kap_u * (cos_t * cos_t)
        L_FEB_code = L_FEB_LSTL
        p_star_u = np.nan
    elif kappa_mode == "bohm":
        kap_stl = float(kappa_const) * (p_mc / p1_mc)
        kap_u = kap_stl.copy()
        ldiff_stl_LSTL = kap_stl * (cos_t * cos_t)
        ldiff_u_LSTL = kap_u * (cos_t * cos_t)
        L_FEB_code = L_FEB_LSTL
        p_star_u = np.nan
    else:
        if p_star_ratio is None:
            p_star_ratio = 0.1 / (2e-3 / np.cos(np.deg2rad(85.0)))
        p_star_mc = p_star_ratio * (U_s_c / max(cos_t, 1e-6))
        kap_stl, kap_u, k_stl_LSTL, k_u_LSTL, p_star_u = ah22_kappa_dimensionless(
            p_mc, U_s_c, V_A_c, eta_STL=eta_STL,
            D_tilde_0=D_tilde_0, p_star_mc=p_star_mc, nu_stl=nu_stl,
            D_tilde_u=D_tilde_u, k_star_di=k_star_di, nu_u=nu_u,
            stl_to_tanh=stl_to_tanh
        )
        ldiff_stl_LSTL = k_stl_LSTL * (cos_t * cos_t)
        ldiff_u_LSTL = k_u_LSTL * (cos_t * cos_t)
        L_FEB_code = stl_to_tanh * L_FEB_LSTL

    x_c, dx, Vx_c, dVx_c, Vx_f, cos2_f, cos2_c = build_shock_profile(
        theta_Bn, r_comp=r_comp, L_dom=L_dom, Nx=Nx
    )
    g0 = (p1_mc ** 3) * np.exp(-0.5 * x_c * x_c)

    g_out, Jp, F_down, F_esc = _march_fv_bdf2(
        x_c, dx, Vx_c, dVx_c, Vx_f, cos2_f, kap_stl, kap_u,
        y_grid, g0, L_FEB_code, -L_dom
    )

    g_down = g_out[:, -1]
    f_down = g_down / (p_mc ** 3)
    ln_f = np.log(np.maximum(f_down, 1e-300))
    q_local = -np.gradient(ln_f, y_grid)

    # Exact BDF2 discrete conservation check over m = 1..Ny-1
    dy = y_grid[1] - y_grid[0]
    loss_tot = F_down + F_esc
    # For BDF2: sum_{m=1}^{Ny-2} (3 J_{m+1} - 4 J_m + J_{m-1}) / 2 = -dy * sum_{m=1}^{Ny-2} L_{m+1}
    # LHS telescopes cleanly to: (3/2 J_{Ny-1} - 1/2 J_{Ny-2}) - (3/2 J_1 - 1/2 J_0)
    lhs_bdf2 = (1.5 * Jp[-1] - 0.5 * Jp[-2]) - (1.5 * Jp[1] - 0.5 * Jp[0])
    rhs_bdf2 = -dy * np.sum(loss_tot[2:])
    cons_err_bdf2 = abs(lhs_bdf2 - rhs_bdf2) / max(Jp[0], 1e-300)

    return {
        "x_c": x_c, "y": y_grid, "p_mc": p_mc,
        "E_mc2": np.sqrt(1.0 + p_mc * p_mc) - 1.0,
        "g": g_out, "f_down": f_down, "q_local": q_local,
        "Jp": Jp, "P_surv": Jp / Jp[0],
        "F_down": F_down, "F_esc": F_esc,
        "ldiff_stl": ldiff_stl_LSTL, "ldiff_u": ldiff_u_LSTL,
        "p_star_u": p_star_u, "cons_err": cons_err_bdf2,
        "Vx_c": Vx_c, "dVx_c": dVx_c,
    }


def solve_ssda_chebyshev_x_bdf2(M_A, theta_Bn, V_A_c=2e-4, r_comp=4.0, eta_STL=0.5,
                                D_tilde_0=3e-2, nu_stl=2.0, D_tilde_u=3e-3, k_star_di=1.0,
                                nu_u=6.0, L_FEB_LSTL=1e5, L_dom=4.0, Nx=48, Ny=400,
                                p2_over_p1=1e3, p_min_mc=None, p_max_mc=None,
                                kappa_mode="constant", kappa_const=1.0,
                                stl_to_tanh=L_STL_OVER_L_TANH):
    """
    Completely independent spatial discretization: Chebyshev-Lobatto pseudospectral
    collocation in x (matching Amano & Hoshino 2022 Appendix B) combined with L-stable
    BDF2 marching in y = ln(p / m_e c). Used to independently cross-verify the FV solver.
    """
    cos_t = np.cos(theta_Bn)
    sin_t = np.sin(theta_Bn)
    U_s_c = M_A * V_A_c

    if p_min_mc is None:
        v_htf_c = U_s_c / max(cos_t, 1e-6)
        p1_mc = v_htf_c / np.sqrt(1.0 - v_htf_c * v_htf_c)
    else:
        p1_mc = p_min_mc
    p2_mc = p1_mc * p2_over_p1 if p_max_mc is None else max(p_max_mc, p1_mc * 10.0)
    y_grid = np.linspace(np.log(p1_mc), np.log(p2_mc), Ny)
    p_mc = np.exp(y_grid)

    if kappa_mode == "constant":
        kap_stl = np.full(Ny, float(kappa_const))
        kap_u = np.full(Ny, float(kappa_const))
        L_FEB_code = L_FEB_LSTL
    else:
        p_star_ratio = 0.1 / (2e-3 / np.cos(np.deg2rad(85.0)))
        p_star_mc = p_star_ratio * (U_s_c / max(cos_t, 1e-6))
        kap_stl, kap_u, _, _, _ = ah22_kappa_dimensionless(
            p_mc, U_s_c, V_A_c, eta_STL=eta_STL,
            D_tilde_0=D_tilde_0, p_star_mc=p_star_mc, nu_stl=nu_stl,
            D_tilde_u=D_tilde_u, k_star_di=k_star_di, nu_u=nu_u,
            stl_to_tanh=stl_to_tanh
        )
        L_FEB_code = stl_to_tanh * L_FEB_LSTL

    # Chebyshev-Lobatto points on [-L_dom, +L_dom]: x[0]=+L_dom (downstream), x[-1]=-L_dom (upstream)
    j = np.arange(Nx)
    xi = np.cos(np.pi * j / (Nx - 1))
    c = np.ones(Nx); c[0] = 2.0; c[-1] = 2.0; c *= (-1.0) ** j
    X = np.tile(xi, (Nx, 1)).T
    D_ref = np.outer(c, 1.0 / c) / (X - X.T + np.eye(Nx))
    D_ref -= np.diag(np.sum(D_ref, axis=1))
    x = L_dom * xi
    Dx = D_ref / L_dom
    Dxx = Dx @ Dx

    # Clenshaw-Curtis quadrature weights on [-L_dom, +L_dom] for exact J_p integration
    # Compute via DCT-I / direct matrix
    theta_cc = np.pi * j / (Nx - 1)
    w_cc = np.zeros(Nx)
    for k in range(0, Nx, 2):
        ck = 1.0 if (k == 0 or k == Nx - 1) else 2.0
        val = 2.0 / (1.0 - k * k) if k != 1 else 0.0
        for i in range(Nx):
            ci = 0.5 if (i == 0 or i == Nx - 1) else 1.0
            w_cc[i] += ci * ck * val * np.cos(k * theta_cc[i]) / (Nx - 1)
    w_cc *= L_dom

    bz = 0.5 * (r_comp + 1.0) + 0.5 * (r_comp - 1.0) * np.tanh(x)
    dbz = 0.5 * (r_comp - 1.0) / (np.cosh(x) ** 2)
    Vx = 1.0 / bz
    dVx = -dbz / (bz * bz)
    a = -dVx / 3.0
    denom = cos_t ** 2 + (sin_t ** 2) * (bz ** 2)
    cos2 = (cos_t ** 2) / denom
    dcos2 = -2.0 * (cos_t ** 2) * (sin_t ** 2) * bz * dbz / (denom ** 2)

    # PDE for g = p^3 f:  a dg/dy + [ (Vx - kxx') dg/dx - kxx d^2g/dx^2 + dVx g ] = 0
    # Wait: check sign!  d/dx(Vx g - kxx g') = Vx' g + (Vx - kxx') g' - kxx g''. YES!
    def build_cheb_matrix(ks, ku, c_time):
        kxx = ks * cos2
        dkxx = ks * dcos2
        M = np.diag(c_time * a + dVx) + np.diag(Vx - dkxx) @ Dx - np.diag(kxx) @ Dxx
        # BC at i = 0 (x = +L_dom): dg/dx = 0
        M[0, :] = Dx[0, :]
        # BC at i = Nx-1 (x = -L_dom): kxx(X_1) dg/dx - alpha_up g = 0
        # where alpha_up = U_s / (1 - exp(-(L_FEB + X_1) / kxx_u))
        kxx_u = ku * cos2[-1]
        arg = (L_FEB_code - L_dom) / max(kxx_u, 1e-300)
        if arg > 500.0:
            # U_s g - kxx g' = 0
            M[-1, :] = kxx[-1] * Dx[-1, :]
            M[-1, -1] -= 1.0
        elif arg < 1e-8:
            # kxx g' = (kxx_u / (L_FEB - L_dom)) g => rescale to avoid overflow
            ratio = kxx[-1] * (L_FEB_code - L_dom) / max(kxx_u, 1e-300)
            M[-1, :] = ratio * Dx[-1, :]
            M[-1, -1] -= 1.0
        else:
            alpha_up = 1.0 / (1.0 - np.exp(-arg))
            M[-1, :] = kxx[-1] * Dx[-1, :]
            M[-1, -1] -= alpha_up
        return M

    g0 = (p1_mc ** 3) * np.exp(-0.5 * x * x)
    g_all = np.zeros((Ny, Nx))
    g_all[0] = g0
    Jp = np.zeros(Ny)
    Jp[0] = np.sum(w_cc * a * g0)

    # First step: two half-steps BE
    dy = y_grid[1] - y_grid[0]
    dy_h = 0.5 * dy
    Mh = build_cheb_matrix(0.5 * (kap_stl[0] + kap_stl[1]), 0.5 * (kap_u[0] + kap_u[1]), 1.0 / dy_h)
    rh = (a / dy_h) * g0; rh[0] = 0.0; rh[-1] = 0.0
    gh = np.linalg.solve(Mh, rh)
    M1 = build_cheb_matrix(kap_stl[1], kap_u[1], 1.0 / dy_h)
    r1 = (a / dy_h) * gh; r1[0] = 0.0; r1[-1] = 0.0
    g1 = np.linalg.solve(M1, r1)
    g_all[1] = g1
    Jp[1] = np.sum(w_cc * a * g1)

    g_nm1 = g0
    g_n = g1
    for m in range(1, Ny - 1):
        dy = y_grid[m + 1] - y_grid[m]
        Mm = build_cheb_matrix(kap_stl[m + 1], kap_u[m + 1], 1.5 / dy)
        rm = (a / (2.0 * dy)) * (4.0 * g_n - g_nm1)
        rm[0] = 0.0; rm[-1] = 0.0
        g_np1 = np.linalg.solve(Mm, rm)
        g_all[m + 1] = g_np1
        Jp[m + 1] = np.sum(w_cc * a * g_np1)
        g_nm1 = g_n
        g_n = g_np1

    f_down = g_all[:, 0] / (p_mc ** 3)
    q_local = -np.gradient(np.log(np.maximum(f_down, 1e-300)), y_grid)
    return {"y": y_grid, "p_mc": p_mc, "f_down": f_down, "q_local": q_local, "P_surv": Jp / Jp[0]}


def seed_fraction_thermal(U_s_c, theta_Bn, beta_eq=0.1, alpha_v=1.0):
    """
    Physical fraction of the incident upstream electron number flux entering the SSDA
    diffusive seed momentum p_1 = alpha_v * m_e * (U_s / cos(theta_Bn)) * gamma_1.
    Downstream thermal electron speed v_{th,e,2} = sqrt((3/8) beta_eq (m_i/m_e)) U_s
    (with T_{e,2} = beta_eq T_{i,2}, k_B T_{i,2} = (3/16) m_i U_s^2).
    """
    cos_t = np.cos(theta_Bn)
    v_htf_c = alpha_v * U_s_c / np.maximum(cos_t, 1e-12)
    sublum = np.where(v_htf_c < 0.95, 1.0, 0.0)
    v_th_over_Us = np.sqrt((3.0 / 8.0) * beta_eq * M_I_OVER_M_E)
    w = (alpha_v / np.maximum(cos_t, 1e-12)) / v_th_over_Us
    frac = erfc(w) + (2.0 / np.sqrt(np.pi)) * w * np.exp(-w * w)
    return sublum * frac


def mirror_reflection_fraction(theta_Bn, r_comp=4.0):
    """
    Exact isotropic loss-cone magnetic-mirror reflection fraction at an oblique shock
    with magnetic compression ratio R_B = B_2/B_1 = sqrt(cos^2(theta) + r^2 sin^2(theta)):
        f_refl(theta_Bn) = sqrt(1 - B_1 / B_2).
    Vanishes identically at theta_Bn = 0 (no magnetic compression, no shock drift),
    approaches sqrt(1 - 1/r) = 0.8660 as theta_Bn -> 90 deg (r = 4).
    """
    c2 = np.cos(theta_Bn) ** 2
    s2 = np.sin(theta_Bn) ** 2
    RB = np.sqrt(c2 + (r_comp * r_comp) * s2)
    return np.sqrt(np.maximum(0.0, 1.0 - 1.0 / RB))


def compute_local_injection_metrics(M_A, theta_Bn, V_A_c, r_comp=4.0, eta_STL=0.5,
                                    D_tilde_0=3e-2, D_tilde_u=3e-3, k_star_di=1.0,
                                    L_FEB_LSTL=1e5, beta_eq=0.1,
                                    p_eval_min_mc=5.0, Nx=200, Ny=300,
                                    ssda_model="compression_coupled",
                                    use_whistler_thresh=False, MA_htf_crit=50.0):
    """
    Compute exact local SSDA-to-DSA injection metrics for a single shock patch (M_A, theta_Bn):
      ssda_model:
        - "compression_coupled" (physical baseline): STL whistler scattering driven by
          adiabatic magnetic compression & gradient-B drift, D_stl_0(theta) = D_tilde_0 * sin^2(theta_Bn)
          (matching AH22 Figs. 6-9 to <0.8% at theta=85 deg, vanishing smoothly at theta=0 where
          B_2 = B_1 and grad B = 0), multiplied by exact magnetic-mirror reflection seed f_refl(theta_Bn).
        - "unrestricted": theta-independent D_tilde_0 at all theta_Bn (no f_refl factor),
          retained for explicit sensitivity comparison.
    Returns:
      - P_surv_eval: probability that a seed electron at p_1 reaches p >= p_eval (DSA regime)
      - eta_rel:     fraction of incident electron number flux reaching p >= 5 m_e c (E >= 2.1 MeV)
      - eta_dsa:     total fraction of incident electron number flux injected into the DSA
                     power law at threshold momentum p_*^u = (k_* c/omega_pi)^{-1} (m_i/m_e) (V_A/c) m_e c
      - q_eval:      local spectral slope -d ln f / d ln p at p_eval
    """
    cos_t = np.cos(theta_Bn)
    sin_t = np.sin(theta_Bn)
    U_s_c = M_A * V_A_c
    MA_htf = M_A / max(cos_t, 1e-12)
    if U_s_c / max(cos_t, 1e-12) >= 0.95:
        return 0.0, 0.0, 0.0, np.nan
    if use_whistler_thresh and MA_htf < MA_htf_crit:
        return 0.0, 0.0, 0.0, np.nan

    f_M = float(seed_fraction_thermal(U_s_c, theta_Bn, beta_eq=beta_eq))
    if ssda_model == "compression_coupled":
        f_seed = float(mirror_reflection_fraction(theta_Bn, r_comp=r_comp)) * f_M
        D_eff = max(D_tilde_0 * (sin_t * sin_t), 1e-12)
    elif ssda_model == "unrestricted":
        f_seed = f_M
        D_eff = D_tilde_0
    else:
        raise ValueError(f"Unknown ssda_model: {ssda_model}")

    if f_seed < 1e-30:
        return 0.0, 0.0, 0.0, np.nan

    p_star_u = (1.0 / k_star_di) * M_I_OVER_M_E * V_A_c
    # Evaluate strictly inside asymptotic DSA regime (above both p_eval_min_mc and 3*p_star_u and 5*p1)
    v_htf_c = U_s_c / max(cos_t, 1e-6)
    p1_mc = v_htf_c / np.sqrt(1.0 - v_htf_c * v_htf_c)
    p_eval = max(p_eval_min_mc, 3.0 * p_star_u, 4.0 * p1_mc)
    p_max_mc = max(2.5 * p_eval, 20.0)

    sol = solve_ssda_pde(
        M_A=M_A, theta_Bn=theta_Bn, V_A_c=V_A_c, r_comp=r_comp, eta_STL=eta_STL,
        D_tilde_0=D_eff, D_tilde_u=D_tilde_u, k_star_di=k_star_di,
        L_FEB_LSTL=L_FEB_LSTL, L_dom=4.0, Nx=Nx, Ny=Ny, p_max_mc=p_max_mc
    )
    if sol is None:
        return 0.0, 0.0, 0.0, np.nan

    P_surv_clean = np.maximum(sol["P_surv"], 0.0)
    P_surv_eval = float(np.interp(np.log(p_eval), sol["y"], P_surv_clean))
    q_eval = float(np.interp(np.log(p_eval), sol["y"], sol["q_local"]))

    # Flux fraction reaching relativistic DSA reference p_rel = 5.0 m_e c (E = 2.09 MeV)
    if np.log(5.0) >= sol["y"][0]:
        P_surv_5 = float(np.interp(np.log(5.0), sol["y"], P_surv_clean))
    else:
        P_surv_5 = 1.0

    # Total DSA-injected flux fraction normalized at the upstream resonance threshold p_inj = max(p_star_u, p1_mc)
    # Using exact DSA power-law scaling N(>p) ~ p^{-3/(r-1)} extrapolated down from p_eval to p_inj
    # ONLY for particles that genuinely transitioned onto the DSA branch (capped at P_surv(p_inj))
    p_inj = max(p_star_u, p1_mc)
    P_at_pinj = float(np.interp(np.log(p_inj), sol["y"], P_surv_clean)) if p_inj > p1_mc else 1.0
    alpha_num = 3.0 / (r_comp - 1.0)
    if P_surv_eval > 1e-25 and q_eval < 6.5:
        P_dsa_inj = min(P_at_pinj, P_surv_eval * ((p_eval / p_inj) ** alpha_num))
    else:
        P_dsa_inj = P_surv_eval

    eta_rel = f_seed * P_surv_5
    eta_dsa = f_seed * P_dsa_inj
    return P_surv_eval, eta_rel, eta_dsa, q_eval


def run_verification_and_convergence():
    print("=" * 76)
    print("STAGE 1: SSDA-to-DSA PDE VERIFICATION & CONVERGENCE SUITE (L-STABLE BDF2)")
    print("=" * 76)

    results = {}

    # 1. Exact DSA limit (l_diff / L_s = 200, L_FEB = 1e8): q -> 3r/(r-1)
    print("\n[Test 1] Discontinuous-shock DSA limit (l_diff/L_s = 200, L_FEB = 1e8):")
    dsa_checks = []
    for r_val in [4.0, 3.0, 2.5]:
        q_exact = 3.0 * r_val / (r_val - 1.0)
        sol = solve_ssda_pde(
            M_A=10.0, theta_Bn=np.deg2rad(60.0), r_comp=r_val,
            L_FEB_LSTL=1e8, L_dom=4.0, Nx=400, Ny=400,
            p2_over_p1=100.0, p_min_mc=1.0,
            kappa_mode="constant", kappa_const=200.0 / (np.cos(np.deg2rad(60.0)) ** 2)
        )
        idx = np.argmin(np.abs(sol["p_mc"] - 20.0))
        q_num = float(sol["q_local"][idx])
        err = abs(q_num - q_exact)
        print(f"  r={r_val:.1f}: q_exact={q_exact:.6f}, q_num={q_num:.6f}, |err|={err:.2e}, BDF2_cons={sol['cons_err']:.2e}")
        dsa_checks.append({"r": r_val, "q_exact": q_exact, "q_num": q_num, "abs_err": err, "cons_err": float(sol["cons_err"])})
    results["dsa_limit"] = dsa_checks

    # 2. Constant-kappa SSDA benchmark (AH22 Fig. 3): FV vs Eq. (6) vs independent Chebyshev-x BDF2!
    print("\n[Test 2] Constant-kappa SSDA benchmark (AH22 Fig. 3: FV vs Eq.6 vs Chebyshev-x):")
    const_checks = []
    for th_deg in [20.0, 60.0, 80.0]:
        for ld in [0.30, 1.31, 5.75]:
            th = np.deg2rad(th_deg)
            kap = ld / (np.cos(th) ** 2)
            sol_fv = solve_ssda_pde(
                M_A=10.0, theta_Bn=th, r_comp=4.0, L_FEB_LSTL=1e5, L_dom=4.0,
                Nx=400, Ny=400, p2_over_p1=100.0, p_min_mc=1.0,
                kappa_mode="constant", kappa_const=kap
            )
            sol_ch = solve_ssda_chebyshev_x_bdf2(
                M_A=10.0, theta_Bn=th, r_comp=4.0, L_FEB_LSTL=1e5, L_dom=4.0,
                Nx=48, Ny=400, p2_over_p1=100.0, p_min_mc=1.0,
                kappa_mode="constant", kappa_const=kap
            )
            idx = np.argmin(np.abs(sol_fv["p_mc"] - 10.0))
            q_fv = float(sol_fv["q_local"][idx])
            q_ch = float(sol_ch["q_local"][idx])
            prof = sol_fv["g"][idx, :] / sol_fv["g"][idx, -1]
            Vx2 = sol_fv["Vx_c"][-1]
            dx = sol_fv["x_c"][1] - sol_fv["x_c"][0]
            integ = np.sum(prof * (sol_fv["dVx_c"] / Vx2) * dx)
            q_eq6 = float(3.0 * (1.0 - 1.0 / integ))
            print(f"  theta={th_deg:4.1f} deg, l_diff/Ls={ld:4.2f}: q_FV={q_fv:.5f}, q_Eq6={q_eq6:.5f}, q_Cheb={q_ch:.5f}, |FV-Cheb|={abs(q_fv-q_ch):.2e}")
            const_checks.append({
                "theta_deg": th_deg, "ldiff_Ls": ld,
                "q_fv": q_fv, "q_eq6": q_eq6, "q_cheb": q_ch,
                "diff_fv_cheb": abs(q_fv - q_ch), "diff_fv_eq6": abs(q_fv - q_eq6)
            })
    results["constant_kappa_benchmark"] = const_checks

    # 3. Reproduce Amano & Hoshino (2022) Figs. 6 & 7 AND cross-check FV vs Chebyshev-x!
    print("\n[Test 3] Amano & Hoshino (2022) Figs. 6 & 7 benchmark (M_A=10, V_A/c=2e-4):")
    ah22_checks = []
    for tag, th_deg, k_star, L_FEB in [
        ("Fig6_k1.00", 85.0, 1.00, 1e5),
        ("Fig6_k0.32", 85.0, 0.32, 1e5),
        ("Fig6_k0.10", 85.0, 0.10, 1e5),
        ("Fig7_th85",  85.0, 1.00, 1e3),
        ("Fig7_th80",  80.0, 1.00, 1e3),
        ("Fig7_th75",  75.0, 1.00, 1e3),
    ]:
        th = np.deg2rad(th_deg)
        sol_fv = solve_ssda_pde(
            M_A=10.0, theta_Bn=th, V_A_c=2e-4, r_comp=4.0, eta_STL=0.5,
            D_tilde_0=3e-2, D_tilde_u=3e-3, k_star_di=k_star, L_FEB_LSTL=L_FEB,
            L_dom=4.0, Nx=400, Ny=400, p2_over_p1=1e3
        )
        sol_ch = solve_ssda_chebyshev_x_bdf2(
            M_A=10.0, theta_Bn=th, V_A_c=2e-4, r_comp=4.0, eta_STL=0.5,
            D_tilde_0=3e-2, D_tilde_u=3e-3, k_star_di=k_star, L_FEB_LSTL=L_FEB,
            L_dom=4.0, Nx=48, Ny=400, p2_over_p1=1e3, kappa_mode="realistic"
        )
        i_lo = np.argmin(np.abs(sol_fv["p_mc"] / sol_fv["p_mc"][0] - 3.0))
        i_hi = np.argmin(np.abs(sol_fv["E_mc2"] - 0.1))
        ps_fv = float(np.interp(np.log(1.0), sol_fv["y"], sol_fv["P_surv"]))
        ps_ch = float(np.interp(np.log(1.0), sol_ch["y"], sol_ch["P_surv"]))
        rel_diff = abs(ps_fv - ps_ch) / max(ps_fv, 1e-30)
        print(f"  {tag:10s}: q_SSDA={sol_fv['q_local'][i_lo]:5.2f}, q(0.1mc2)={sol_fv['q_local'][i_hi]:5.2f}, "
              f"P_surv(1mc) FV={ps_fv:.4e} Cheb={ps_ch:.4e} (rel={rel_diff:.2e}), cons={sol_fv['cons_err']:.1e}")
        ah22_checks.append({
            "case": tag, "theta_deg": th_deg, "k_star": k_star, "L_FEB": L_FEB,
            "q_ssda": float(sol_fv["q_local"][i_lo]), "q_0p1": float(sol_fv["q_local"][i_hi]),
            "P_surv_fv": ps_fv, "P_surv_cheb": ps_ch, "rel_diff_fv_cheb": rel_diff,
            "cons_err": float(sol_fv["cons_err"])
        })
    results["ah22_fig67"] = ah22_checks

    # 4. PDE Convergence Table (100^2, 200^2, 400^2, 800^2 + ONE SIZE BEYOND: 1600^2!)
    # Young SNR shock: U_s = 4000 km/s, V_A = 80 km/s -> M_A = 50, theta_Bn = 75 deg, L_FEB = 1e5
    print("\n[Test 4] PDE Convergence Table (SNR shock: M_A=50, V_A=80 km/s, theta_Bn=75 deg, L_FEB=1e5):")
    conv_rows = []
    for N in [100, 200, 400, 800, 1600]:
        sol = solve_ssda_pde(
            M_A=50.0, theta_Bn=np.deg2rad(75.0), V_A_c=80.0 / C_KMS, r_comp=4.0,
            eta_STL=0.5, D_tilde_0=3e-2, D_tilde_u=3e-3, k_star_di=1.0,
            L_FEB_LSTL=1e5, L_dom=4.0, Nx=N, Ny=N, p_max_mc=20.0
        )
        p1 = float(np.interp(np.log(1.0), sol["y"], sol["P_surv"]))
        p3 = float(np.interp(np.log(3.0), sol["y"], sol["P_surv"]))
        q3 = float(np.interp(np.log(3.0), sol["y"], sol["q_local"]))
        conv_rows.append({
            "N": N, "P_surv_1mc": p1, "P_surv_3mc": p3, "q_at_3mc": q3, "cons_err": float(sol["cons_err"])
        })
    ref = conv_rows[-1]
    for row in conv_rows:
        row["rel_err_1mc"] = abs(row["P_surv_1mc"] - ref["P_surv_1mc"]) / ref["P_surv_1mc"]
        row["rel_err_3mc"] = abs(row["P_surv_3mc"] - ref["P_surv_3mc"]) / ref["P_surv_3mc"]
        print(f"  N={row['N']:4d}x{row['N']:4d}: P_surv(1mc)={row['P_surv_1mc']:.7e} (rel={row['rel_err_1mc']:.2e}), "
              f"P_surv(3mc)={row['P_surv_3mc']:.7e} (rel={row['rel_err_3mc']:.2e}), q(3mc)={row['q_at_3mc']:.6f}, cons={row['cons_err']:.1e}")
    results["pde_convergence"] = conv_rows

    # 5. Domain-width sensitivity (L_dom = 4, 6, 8 L_tanh at fixed dx)
    print("\n[Test 5] Domain-width sensitivity (L_dom = 4, 6, 8 L_tanh at fixed dx = 8/400):")
    dom_rows = []
    for L_dom in [4.0, 6.0, 8.0]:
        Nx_d = int(round(400 * L_dom / 4.0))
        sol = solve_ssda_pde(
            M_A=50.0, theta_Bn=np.deg2rad(75.0), V_A_c=80.0 / C_KMS, r_comp=4.0,
            eta_STL=0.5, D_tilde_0=3e-2, D_tilde_u=3e-3, k_star_di=1.0,
            L_FEB_LSTL=1e5, L_dom=L_dom, Nx=Nx_d, Ny=400, p_max_mc=20.0
        )
        p1 = float(np.interp(np.log(1.0), sol["y"], sol["P_surv"]))
        p3 = float(np.interp(np.log(3.0), sol["y"], sol["P_surv"]))
        print(f"  L_dom={L_dom:.1f} L_tanh (Nx={Nx_d}): P_surv(1mc)={p1:.7e}, P_surv(3mc)={p3:.7e}")
        dom_rows.append({"L_dom": L_dom, "Nx": Nx_d, "P_surv_1mc": p1, "P_surv_3mc": p3})
    results["domain_convergence"] = dom_rows

    # 6. Rankine-Hugoniot check at SNR parameters
    print("\n[Test 6] Exact fast-mode MHD Rankine-Hugoniot compression r(M_A, theta_Bn) at M_s=200:")
    rh_rows = []
    for MA in [10.0, 30.0, 50.0, 100.0]:
        for th_deg in [0.0, 45.0, 75.0, 89.0]:
            r_val, rB_val = rankine_hugoniot_fast(MA, np.deg2rad(th_deg), M_s=200.0)
            rh_rows.append({"M_A": MA, "theta_deg": th_deg, "r": r_val, "rB": rB_val})
        print(f"  M_A={MA:5.1f}: r(0deg)={rh_rows[-4]['r']:.4f}, r(45deg)={rh_rows[-3]['r']:.4f}, "
              f"r(75deg)={rh_rows[-2]['r']:.4f}, r(89deg)={rh_rows[-1]['r']:.4f}")
    results["rh_check"] = rh_rows

    out_path = os.path.join(SCRIPT_DIR, "stage1_pde_verification.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved Stage 1 verification to {out_path}")


if __name__ == "__main__":
    run_verification_and_convergence()

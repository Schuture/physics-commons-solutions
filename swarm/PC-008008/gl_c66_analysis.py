#!/usr/bin/env python3
"""
PC-008008 Pillar I: Quantitative Ginzburg-Landau analysis of the B2g shear-modulus
jump Delta c_66 in a bulk single-component B1g (d_{x^2-y^2}) superconductor (Sr2RuO4).

Covers:
  1. Consistent elastic/strain/specific-heat conventions & experimental bounds
     (Ghosh 2021, Benhabib 2021, Jerzembeck 2024, Mattoni 2025/2026, Li 2025/2026).
  2. Mechanism I.1: Pure single-component B1g + quenched shear strain epsilon_6^0(r).
     - Exact analytical homogenization & Rayleigh-Ritz upper bound.
     - Converged 2D nonlinear GL solver (uniform limit, sinusoidal limit,
       periodic Volterra edge-dislocation dipole array) with full grid convergence.
     - 3rd-order elastic anharmonic mode-mixing bound.
  3. Mechanism I.2: Bulk B1g (d_{x^2-y^2}) + sub-leading A2g (g_{xy(x^2-y^2)}) with
     T_{c,g} < T_{c,d}:
     - Exact bulk zero-step / slope-break theorem & hidden near-degeneracy bound
       under Mattoni's static shear constraint.
     - Converged 2D coupled complex GL solver (4 real fields per site):
       (a) Homogeneous degenerate chiral d+ig & split bulk limiting-case checks;
       (b) Edge-dislocation-localized TRSB phase-winding halo (Willa et al. 2021
           model) vs dislocation density rho_disl and temperature T;
       (c) Point-defect-localized secondary component across dilute -> percolated
           crossover (proving the Dilute-vs-Percolation Catch-22 against Mattoni
           and Jerzembeck bounds);
       (d) Full grid (N) and finite-difference step (delta) convergence tables.
  4. Mechanism I.3: Non-equilibrium Granato-Lucke dislocation-drag check under
     HR-STEM rho_disl < 10^11 m^-2.

Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 gl_c66_analysis.py
"""

import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize
from scipy.sparse.linalg import LinearOperator, cg, eigsh
from scipy.ndimage import zoom

# =============================================================================
# 1. PHYSICAL CONSTANTS & EXPERIMENTAL BENCHMARKS (FROM OPENED PAPERS ONLY)
# =============================================================================
NA = 6.02214076e23
A_LAT = 3.87e-10          # m (in-plane lattice constant Sr2RuO4)
C_LAT = 12.74e-10         # m (c-axis lattice constant, Z=2 formula units/cell)
V_MOL = NA * (A_LAT**2 * C_LAT) / 2.0  # 5.745e-5 m^3/mol

TC_GHOSH = 1.43           # K (Ghosh et al. arXiv:2002.06130)
TC_CLEAN = 1.50           # K (optimal clean Sr2RuO4)
DC_OVER_T_MOL = 25.0e-3   # J mol^-1 K^-2 (Ghosh et al. SI)
DC_OVER_T = DC_OVER_T_MOL / V_MOL       # 435.15 J m^-3 K^-2
DC_OVER_T_MATTONI = 570.0 / TC_GHOSH    # 398.60 J m^-3 K^-2 (Mattoni dC~570 J m^-3 K^-1)
F_REF = DC_OVER_T * TC_GHOSH**2         # 889.8 J m^-3 = 8.898e-4 MPa

C66_GHOSH = 65.5e9        # Pa (Ghosh et al. 2021)
C66_BENHABIB = 64.3e9     # Pa (Benhabib et al. 2021)
DC66_GHOSH = C66_GHOSH * 1.75e-5        # 1.14625e6 Pa (1.146 MPa; Jerzembeck quotes 1.05 MPa)
DC66_BENHABIB = C66_BENHABIB * 0.4e-6   # 2.572e4 Pa (0.0257 MPa; dv/v=0.2 ppm -> dc/c=0.4 ppm)
DC_A1G1_GHOSH = 190.8e9 * 5.35e-5       # 10.208 MPa

XI_AB_0 = 66.0e-9         # m (Fermin 2504.19361 / standard Sr2RuO4)
XI_C_0 = 3.3e-9           # m (anisotropy ~20)
B_BURGERS = 3.87e-10      # m (in-plane Burgers vector; also check c-axis b=12.74 A)

# Experimental bounds
RHO_DISL_MAX = 1.0e11     # m^-2 (HR-STEM bound, Li et al. arXiv:2512.24585v2)
# Mattoni et al. (arXiv:2509.10215): |dTc/d(eps_xy)| < 6 mK/% = 0.6 K -> |dTc/d(eps_6)| < 0.3 K
DTC_DEPS6_MATTONI = 0.3   # K per unit engineering strain eps_6 = 2*eps_xy
DTC_DEPS6_JERZ = 1.3      # K (Jerzembeck et al. arXiv:2406.04717)
# Mattoni quadratic bound: |Delta Tc| < 0.6 mK over |eps_xy| <= 0.1% (|eps_6| <= 0.2%)
# Quoted |d^2 Tc / d(eps_xy)^2| < 60 mK/%^2 = 600 K -> |kappa_6| = (1/4)*600 = 150 K
# Conservative Taylor (Delta Tc = 0.5 * T'' * eps^2): |d^2 Tc / d(eps_xy)^2| < 1200 K -> |kappa_6| < 300 K
KAPPA6_MATTONI_QUOTED = 150.0   # K
KAPPA6_MATTONI_TAYLOR = 300.0   # K
# Ghosh c66 slope-break curvature: Mattoni Table 1 quotes 280 mK/%^2 = 2800 K (in eps_6!)
# Wait: Mattoni wrote d^2 Tc / d(eps_xy)^2 = -(Tc/dC) Delta(dc66/dT) = 280 mK/%^2 = 2800 K,
# which actually equals d^2 Tc / d(eps_6)^2 = 2800 K (because f_el = 0.5 c66 eps_6^2)!
KAPPA6_GHOSH_SLOPE = 2800.0     # K (in engineering strain eps_6)
EPS6_MAX_MATTONI = 2.0e-3       # 0.2% engineering strain (0.1% tensor eps_xy)
DT_MAX_MATTONI = 0.6e-3         # 0.6 mK confidence half-width


# =============================================================================
# 2. PERIODIC DISLOCATION DIPOLE STRAIN FIELD (2D CONTINUUM ELASTICITY)
# =============================================================================
def periodic_dislocation_dipole_strain(N, L, r_core, nu=0.33, burgers_over_xi=B_BURGERS/XI_AB_0):
    """
    Compute periodic 2D shear strain eps_6^0(x, y) = 2*eps_xy^0(x, y) and
    dilatational strain eps_dil(x, y) for an edge-dislocation dipole placed at
    (L/4, L/2) (+b x-hat) and (3L/4, L/2) (-b x-hat) using 3x3 image summation
    with smooth Peierls-Nabarro core regularization r^2 -> r^2 + r_core^2.
    For an isotropic edge dislocation with Burgers vector b along x:
      eps_xy(x, y) = [b / (4*pi*(1-nu))] * x*(x^2 - y^2) / (x^2 + y^2)^2
      eps_xx + eps_yy = -[b*(1-2*nu) / (2*pi*(1-nu))] * y / (x^2 + y^2)
    Returns eps_6 = 2*eps_xy and eps_dil = eps_xx + eps_yy (zero-mean enforced).
    """
    coords = (np.arange(N) + 0.5) * (L / N)
    X, Y = np.meshgrid(coords, coords, indexing='ij')
    eps6 = np.zeros((N, N), dtype=np.float64)
    eps_dil = np.zeros((N, N), dtype=np.float64)
    pref6 = burgers_over_xi / (2.0 * np.pi * (1.0 - nu))  # 2 * b/(4 pi (1-nu))
    pref_d = -burgers_over_xi * (1.0 - 2.0 * nu) / (2.0 * np.pi * (1.0 - nu))
    # 5x5 periodic images for high accuracy
    for ix in range(-2, 3):
        for iy in range(-2, 3):
            for sgn, x0 in [(+1.0, 0.25 * L), (-1.0, 0.75 * L)]:
                dx = X - (x0 + ix * L)
                dy = Y - (0.5 * L + iy * L)
                r2 = dx * dx + dy * dy + r_core * r_core
                eps6 += sgn * pref6 * dx * (dx * dx - dy * dy) / (r2 * r2)
                eps_dil += sgn * pref_d * dy / r2
    eps6 -= np.mean(eps6)
    eps_dil -= np.mean(eps_dil)
    return eps6, eps_dil


# =============================================================================
# 3. MECHANISM I.1: PURE 1-COMPONENT B1g + QUENCHED SHEAR STRAIN (2D GL)
# =============================================================================
def solve_1comp_gl(eps6_0, L, t, kappa6_tilde, delta_eps=1e-4, psi_init=None):
    """
    Minimize dimensionless 2D 1-component B1g GL free energy density:
      f = mean[ (t - 1 - 0.5*kappa6_tilde*(eps6_0 + delta_eps)^2)*psi^2
                + 0.5*psi^4 + |grad psi|^2 ]
    for real psi(x, y) on periodic N x N grid, and compute exact effective
    shear modulus softening (-d^2 f_min / d(delta_eps)^2) via BOTH:
      (a) exact linear-response Hessian solve (CG on L phi_1 = -g_eps),
      (b) central finite differences at +/- delta_eps.
    Returns dict with f0, mean_psi2, dc66_dimless_lr, dc66_dimless_fd,
    slope_term_dimless, jump_term_dimless, psi0.
    """
    N = eps6_0.shape[0]
    h = L / N
    inv_h2 = 1.0 / (h * h)

    def energy_and_grad(psi_flat, d_eps):
        psi = psi_flat.reshape(N, N)
        eps_tot = eps6_0 + d_eps
        alpha = (t - 1.0) - 0.5 * kappa6_tilde * (eps_tot * eps_tot)
        # Periodic central-difference gradient energy
        dxp = np.roll(psi, -1, axis=0) - psi
        dyp = np.roll(psi, -1, axis=1) - psi
        f_grad = inv_h2 * (dxp * dxp + dyp * dyp)
        f_loc = alpha * (psi * psi) + 0.5 * (psi ** 4)
        f_mean = float(np.mean(f_loc + f_grad))
        # Discrete Laplacian: (psi_{i+1}+psi_{i-1}+psi_{j+1}+psi_{j-1}-4psi)/h^2
        lap = inv_h2 * (
            np.roll(psi, -1, axis=0) + np.roll(psi, 1, axis=0)
            + np.roll(psi, -1, axis=1) + np.roll(psi, 1, axis=1)
            - 4.0 * psi
        )
        g = (2.0 * alpha * psi + 2.0 * (psi ** 3) - 2.0 * lap) / (N * N)
        return f_mean, g.ravel()

    if psi_init is None:
        rho_est = math.sqrt(max(1.0 - t, 1e-4))
        psi0_init = np.full(N * N, rho_est, dtype=np.float64)
    else:
        psi0_init = psi_init.ravel().copy()

    res0 = minimize(
        energy_and_grad, psi0_init, args=(0.0,), jac=True, method='L-BFGS-B',
        options={'ftol': 1e-16, 'gtol': 1e-12, 'maxiter': 2000}
    )
    psi0 = res0.x.reshape(N, N)
    f0 = res0.fun

    # Exact linear-response calculation of -d^2 f_min / d(delta_eps)^2:
    # f(psi, d) = mean[ (t-1 - 0.5*k*(e0+d)^2)*psi^2 + 0.5*psi^4 + |grad psi|^2 ]
    # df/dd|_0 = mean[ -k * e0 * psi0^2 ]
    # d^2 f / dd^2|_0 = mean[ -k * psi0^2 ]  (explicit curvature = slope term!)
    # d^2 f / (d psi_i dd) = -2 * k * e0_i * psi0_i / N^2
    # Hessian H_ij = (2/N^2) * [ alpha_0 + 3*psi0^2 - lap ]_ij
    # Exact response: d^2 f_min / dd^2 = mean[-k*psi0^2] - 2*mean[(k*e0*psi0) * L^{-1} (k*e0*psi0)]
    # where L = alpha_0 + 3*psi0^2 - lap (positive definite below Tc).
    alpha0 = (t - 1.0) - 0.5 * kappa6_tilde * (eps6_0 * eps6_0)
    diag_L = alpha0 + 3.0 * (psi0 * psi0)
    rhs = kappa6_tilde * eps6_0 * psi0  # we solve L * u = rhs

    def matvec_L(v_flat):
        v = v_flat.reshape(N, N)
        lap = inv_h2 * (
            np.roll(v, -1, axis=0) + np.roll(v, 1, axis=0)
            + np.roll(v, -1, axis=1) + np.roll(v, 1, axis=1)
            - 4.0 * v
        )
        return (diag_L * v - lap).ravel()

    L_op = LinearOperator((N * N, N * N), matvec=matvec_L, dtype=np.float64)
    u_sol, info = cg(L_op, rhs.ravel(), rtol=1e-12, maxiter=2000)
    jump_term = float(2.0 * np.mean(rhs.ravel() * u_sol))
    slope_term = float(kappa6_tilde * np.mean(psi0 * psi0))
    dc66_lr = slope_term + jump_term  # total -d^2 f_min / d(delta_eps)^2

    # Finite-difference cross-check
    resp = minimize(
        energy_and_grad, psi0.ravel(), args=(+delta_eps,), jac=True, method='L-BFGS-B',
        options={'ftol': 1e-16, 'gtol': 1e-12, 'maxiter': 1000}
    )
    resm = minimize(
        energy_and_grad, psi0.ravel(), args=(-delta_eps,), jac=True, method='L-BFGS-B',
        options={'ftol': 1e-16, 'gtol': 1e-12, 'maxiter': 1000}
    )
    dc66_fd = -(resp.fun + resm.fun - 2.0 * f0) / (delta_eps * delta_eps)

    return {
        'f0': f0,
        'mean_psi2': float(np.mean(psi0 * psi0)),
        'slope_term': slope_term,
        'jump_term': jump_term,
        'dc66_lr': dc66_lr,
        'dc66_fd': dc66_fd,
        'cg_info': int(info),
        'grad_norm0': float(np.linalg.norm(res0.jac)),
        'psi0': psi0,
    }


def spectral_homogenization_1comp(eps6_0, L, t):
    """
    Exact weak-strain analytical homogenization prediction for the jump term
    (normalized by kappa6_tilde^2):
      J_spec = (1/N^2) * sum_q |eps_hat(q)|^2 / (1 + 0.5 * xi_GL(T)^2 * q^2)
    where xi_GL(T)^2 = 1 / (1 - t) in units of xi_0^2, and q^2 is the exact
    discrete Laplacian eigenvalue for consistency on finite grid, plus continuum q^2.
    """
    N = eps6_0.shape[0]
    h = L / N
    ehat = np.fft.fft2(eps6_0) / (N * N)
    P = np.abs(ehat) ** 2
    xi2 = 1.0 / (1.0 - t)
    k1 = 2.0 * np.pi * np.fft.fftfreq(N, d=h)
    kx, ky = np.meshgrid(k1, k1, indexing='ij')
    q2_cont = kx * kx + ky * ky
    q2_disc = (4.0 / (h * h)) * (np.sin(0.5 * kx * h)**2 + np.sin(0.5 * ky * h)**2)
    var_eps = float(np.mean(eps6_0 * eps6_0))
    j_cont = float(np.sum(P / (1.0 + 0.5 * xi2 * q2_cont)))
    j_disc = float(np.sum(P / (1.0 + 0.5 * xi2 * q2_disc)))
    R_cont = j_cont / var_eps if var_eps > 0 else 0.0
    R_disc = j_disc / var_eps if var_eps > 0 else 0.0
    return var_eps, j_cont, j_disc, R_cont, R_disc


# =============================================================================
# 4. MECHANISM I.2: COUPLED 2-COMPONENT B1g + A2g (d_{x^2-y^2} + i g) 2D GL
# =============================================================================
def solve_2comp_gl(N, L, t, t_cg, V_d, V_g, eps6_0, g5_tilde,
                   beta_g=1.0, beta_dg=0.5, beta_ph=0.25, kappa_g=1.0,
                   delta_eps=2e-4, u_init=None, real_only=False,
                   gtol=1e-10, ftol=1e-15, maxiter=4000):
    """
    Minimize dimensionless 2D coupled GL free energy for complex (psi_d, psi_g)
    parameterized by 4 real fields u = (d_r, d_i, g_r, g_i):
      f = mean[ (t - 1 + V_d)*|psi_d|^2 + (t - t_cg + V_g)*|psi_g|^2
                + 0.5*|psi_d|^4 + 0.5*beta_g*|psi_g|^4
                + beta_dg*|psi_d|^2*|psi_g|^2
                + 0.5*beta_ph*(psi_d*^2 psi_g^2 + c.c.)
                + |grad psi_d|^2 + kappa_g*|grad psi_g|^2
                + g5_tilde*(eps6_0 + delta_eps)*(psi_d* psi_g + psi_d psi_g*) ]
    Note: psi_d*^2 psi_g^2 + c.c. = 2*((d_r g_r + d_i g_i)^2 - (d_r g_i - d_i g_r)^2).
    """
    h = L / N
    inv_h2 = 1.0 / (h * h)
    inv_N2 = 1.0 / (N * N)
    ad = t - 1.0 + V_d
    ag = t - t_cg + V_g

    def lap2d(a):
        return inv_h2 * (
            np.roll(a, -1, axis=0) + np.roll(a, 1, axis=0)
            + np.roll(a, -1, axis=1) + np.roll(a, 1, axis=1)
            - 4.0 * a
        )

    def grad2(a):
        dx = np.roll(a, -1, axis=0) - a
        dy = np.roll(a, -1, axis=1) - a
        return inv_h2 * (dx * dx + dy * dy)

    def energy_and_grad(u_flat, d_eps):
        if real_only:
            u = u_flat.reshape(2, N, N)
            dr, gr = u[0], u[1]
            di = np.zeros_like(dr)
            gi = np.zeros_like(gr)
        else:
            u = u_flat.reshape(4, N, N)
            dr, di, gr, gi = u[0], u[1], u[2], u[3]

        d2 = dr * dr + di * di
        g2 = gr * gr + gi * gi
        R = dr * gr + di * gi      # Re(psi_d* psi_g)
        I = dr * gi - di * gr      # Im(psi_d* psi_g)
        # 0.5*beta_ph*(psi_d*^2 psi_g^2 + c.c.) = beta_ph * (R^2 - I^2)
        c_eps = 2.0 * g5_tilde * (eps6_0 + d_eps)

        f_loc = (
            ad * d2 + ag * g2
            + 0.5 * d2 * d2 + 0.5 * beta_g * g2 * g2
            + beta_dg * d2 * g2
            + beta_ph * (R * R - I * I)
            + c_eps * R
        )
        f_gr = grad2(dr) + kappa_g * grad2(gr)
        if not real_only:
            f_gr = f_gr + grad2(di) + kappa_g * grad2(gi)
        f_mean = float(np.mean(f_loc + f_gr))

        # Exact analytical derivatives:
        # d(R^2 - I^2)/d(dr) = 2*R*gr - 2*I*gi
        # d(R^2 - I^2)/d(di) = 2*R*gi + 2*I*gr
        # d(R^2 - I^2)/d(gr) = 2*R*dr + 2*I*di
        # d(R^2 - I^2)/d(gi) = 2*R*di - 2*I*dr
        cd = 2.0 * (ad + d2 + beta_dg * g2)
        cg_c = 2.0 * (ag + beta_g * g2 + beta_dg * d2)

        g_dr = (cd * dr + 2.0 * beta_ph * (R * gr - I * gi) + c_eps * gr - 2.0 * lap2d(dr)) * inv_N2
        g_gr = (cg_c * gr + 2.0 * beta_ph * (R * dr + I * di) + c_eps * dr - 2.0 * kappa_g * lap2d(gr)) * inv_N2
        if real_only:
            return f_mean, np.concatenate([g_dr.ravel(), g_gr.ravel()])
        g_di = (cd * di + 2.0 * beta_ph * (R * gi + I * gr) + c_eps * gi - 2.0 * lap2d(di)) * inv_N2
        g_gi = (cg_c * gi + 2.0 * beta_ph * (R * di - I * dr) + c_eps * di - 2.0 * kappa_g * lap2d(gi)) * inv_N2
        return f_mean, np.concatenate([g_dr.ravel(), g_di.ravel(), g_gr.ravel(), g_gi.ravel()])

    if u_init is None:
        rho_d = math.sqrt(max(1.0 - t, 0.05))
        if real_only:
            u0 = np.zeros((2, N, N), dtype=np.float64)
            u0[0] = rho_d
            u0[1] = 0.05
        else:
            u0 = np.zeros((4, N, N), dtype=np.float64)
            u0[0] = rho_d
            u0[1] = 0.0
            # Seed imaginary g-component to allow spontaneous TRSB relaxation
            u0[2] = 0.02 * np.sign(eps6_0 + 1e-12)
            u0[3] = 0.15
        u0_flat = u0.ravel()
    else:
        u0_flat = u_init.ravel().copy()

    res0 = minimize(
        energy_and_grad, u0_flat, args=(0.0,), jac=True, method='L-BFGS-B',
        options={'ftol': ftol, 'gtol': gtol, 'maxiter': maxiter, 'maxcor': 20}
    )
    u_opt = res0.x
    f0 = res0.fun

    # Compute exact macroscopic -d^2 f_min / d(delta_eps)^2 by central difference
    resp = minimize(
        energy_and_grad, u_opt, args=(+delta_eps,), jac=True, method='L-BFGS-B',
        options={'ftol': ftol, 'gtol': gtol, 'maxiter': max(2000, maxiter // 2), 'maxcor': 20}
    )
    resm = minimize(
        energy_and_grad, u_opt, args=(-delta_eps,), jac=True, method='L-BFGS-B',
        options={'ftol': ftol, 'gtol': gtol, 'maxiter': max(2000, maxiter // 2), 'maxcor': 20}
    )
    dc66_dimless = -(resp.fun + resm.fun - 2.0 * f0) / (delta_eps * delta_eps)

    if real_only:
        u = u_opt.reshape(2, N, N)
        d2_m = float(np.mean(u[0]**2))
        g2_m = float(np.mean(u[1]**2))
        trsb_m = 0.0
        trsb_max = 0.0
    else:
        u = u_opt.reshape(4, N, N)
        dr, di, gr, gi = u[0], u[1], u[2], u[3]
        d2_m = float(np.mean(dr*dr + di*di))
        g2_m = float(np.mean(gr*gr + gi*gi))
        I_field = dr * gi - di * gr
        trsb_m = float(np.mean(np.abs(I_field)))
        trsb_max = float(np.max(np.abs(I_field)))

    return {
        'f0': f0,
        'dc66_dimless': dc66_dimless,
        'mean_d2': d2_m,
        'mean_g2': g2_m,
        'mean_abs_trsb': trsb_m,
        'max_abs_trsb': trsb_max,
        'grad_norm0': float(np.linalg.norm(res0.jac)),
        'nit0': int(res0.nit),
        'u_opt': u_opt,
    }


def main():
    t0_wall = time.time()
    out = {'constants': {
        'V_mol_cm3': V_MOL * 1e6,
        'dC_over_T_J_m3_K2': DC_OVER_T,
        'dC_over_T_Mattoni_J_m3_K2': DC_OVER_T_MATTONI,
        'F_ref_MPa': F_REF / 1e6,
        'dc66_Ghosh_MPa': DC66_GHOSH / 1e6,
        'dc66_Benhabib_MPa': DC66_BENHABIB / 1e6,
        'rho_disl_max_m2': RHO_DISL_MAX,
        'mean_disl_spacing_um': (RHO_DISL_MAX ** -0.5) * 1e6,
    }}

    print("=" * 78)
    print("PC-008008 PILLAR I: GINZBURG-LANDAU c_66 ANALYSIS FOR SINGLE BULK d_{x^2-y^2}")
    print("=" * 78)
    print(f"F_ref = (dC/T)*Tc^2 = {F_REF:.2f} J/m^3 ({F_REF/1e6:.4e} MPa)")
    print(f"Targets: Benhabib = {DC66_BENHABIB/1e6:.4f} MPa (0.4 ppm), Ghosh = {DC66_GHOSH/1e6:.4f} MPa (17.5 ppm)")

    # -------------------------------------------------------------------------
    # PART 1A: PURE 1-COMPONENT B1g + QUENCHED SHEAR STRAIN
    # -------------------------------------------------------------------------
    print("\n--- PART 1A: Pure 1-component B1g + quenched shear strain ---")
    # Limiting case 1: Uniform shear strain eps6_0 = 0.01
    eps_unif = np.full((32, 32), 0.01)
    k6_test = 100.0  # kappa6_tilde = 100 (kappa_6 = 143 K)
    res_unif = solve_1comp_gl(eps_unif, L=10.0, t=0.95, kappa6_tilde=k6_test)
    # Exact analytical at uniform eps0:
    # f_min = -0.5 * (1 - t + 0.5*k*e0^2)^2 -> -d^2 f_min / de^2 = k*(1-t + 0.5*k*e0^2) + k^2*e0^2
    exact_unif_jump = (k6_test * 0.01) ** 2
    exact_unif_slope = k6_test * (0.05 + 0.5 * k6_test * 0.01**2)
    exact_unif_tot = exact_unif_slope + exact_unif_jump
    rel_err_unif_lr = abs(res_unif['dc66_lr'] - exact_unif_tot) / exact_unif_tot
    rel_err_unif_fd = abs(res_unif['dc66_fd'] - exact_unif_tot) / exact_unif_tot
    print(f"Limiting check (uniform eps6^0=0.01): exact={exact_unif_tot:.8f}, "
          f"LR={res_unif['dc66_lr']:.8f} (rel err {rel_err_unif_lr:.2e}), "
          f"FD={res_unif['dc66_fd']:.8f} (rel err {rel_err_unif_fd:.2e})")

    # Limiting case 2: Sinusoidal shear strain eps6_0(x) = A * cos(2*pi*m*x/L)
    sin_checks = []
    L_sin = 20.0
    N_sin = 128
    x_sin = (np.arange(N_sin) + 0.5) * (L_sin / N_sin)
    X_sin, _ = np.meshgrid(x_sin, x_sin, indexing='ij')
    t_sin = 0.96  # xi_GL = 1/sqrt(0.04) = 5.0 * xi_0
    xi_gl_sin = 1.0 / math.sqrt(1.0 - t_sin)
    A_sin = 1.0e-3  # weak strain so k6 * A^2 = 1e-4 << 1-t=0.04
    for m_mode in [1, 2, 4, 8]:
        q_val = 2.0 * np.pi * m_mode / L_sin
        eps_s = A_sin * np.cos(q_val * X_sin)
        r_s = solve_1comp_gl(eps_s, L=L_sin, t=t_sin, kappa6_tilde=k6_test)
        var_e, j_cont, j_disc, R_cont, R_disc = spectral_homogenization_1comp(eps_s, L_sin, t_sin)
        R_num = r_s['jump_term'] / (k6_test**2 * var_e)
        R_exact = 1.0 / (1.0 + 0.5 * (xi_gl_sin * q_val)**2)
        sin_checks.append({
            'm': m_mode, 'q_xi_GL': q_val * xi_gl_sin,
            'R_analytic_cont': R_exact, 'R_analytic_disc': R_disc,
            'R_num_GL': R_num, 'rel_err_vs_cont': abs(R_num - R_exact) / R_exact,
            'rel_err_vs_disc': abs(R_num - R_disc) / R_disc,
        })
        print(f"  Sinusoid m={m_mode}, q*xi_GL={q_val*xi_gl_sin:.3f}: "
              f"R_exact={R_exact:.6f}, R_num={R_num:.6f} (err vs cont={abs(R_num-R_exact)/R_exact:.2e})")

    # Realistic Case 3: Periodic edge-dislocation dipole array at HR-STEM upper bound!
    # rho_disl = 2 / L_phys^2 <= 1e11 m^-2 -> L_phys >= sqrt(2 / 1e11) = 4.472 um = 67.8 xi_0!
    # Also test denser dislocation array L = 20 xi_0 (rho_disl = 1.15e12 m^-2, 11.5x ABOVE HR-STEM bound!)
    L_disl_hrstem = math.sqrt(2.0 / RHO_DISL_MAX) / XI_AB_0  # 67.76 xi_0
    r_core_phys = 2.0 * B_BURGERS / XI_AB_0                  # 2b / xi_0 = 0.0117 xi_0
    # Note: on continuum grid, to resolve core r_core we test core-regularized dipole at
    # r_core = 0.15 xi_0 AND compute exact continuum analytical integral down to r_core = 2b!
    # Analytical variance of a single edge dislocation in disk [r_core, R_out]:
    #   <eps_xy^2> = rho_disl * int_{r_core}^{R_out} r dr int_0^{2pi} dth [b/(4pi(1-nu))]^2 cos^2(th) cos^2(2th) / r^2
    # Wait: x*(x^2 - y^2)/r^4 = cos(th)*(cos^2(th)-sin^2(th))/r = cos(th)*cos(2th)/r.
    # Integral int_0^{2pi} cos^2(th) cos^2(2th) dth = pi/2!
    # Therefore: <(eps_xy^0)^2> = rho_disl * [b / (4*pi*(1-nu))]^2 * (pi/2) * ln(R_out / r_core)
    #                           = rho_disl * b^2 / (32*pi*(1-nu)^2) * ln(R_out / r_core)
    # And <(eps_6^0)^2> = 4 * <(eps_xy^0)^2> = rho_disl * b^2 / (8*pi*(1-nu)^2) * ln(R_out / r_core).
    nu_sro = 0.33  # effective in-plane Poisson ratio c12/c11 ~ 137.7/243.9? Check exact!
    # From Ghosh 2021: (c11+c12)/2 = 190.8, (c11-c12)/2 = 53.1 -> c11 = 243.9, c12 = 137.7 GPa!
    # Wait: in plane strain isotropic approx, nu = c12/(c11+c12) = 137.7/381.6 = 0.361!
    nu_sro = 137.7 / (243.9 + 137.7)
    R_out_hrstem = 0.5 / math.sqrt(RHO_DISL_MAX)  # 1.58 um
    ln_factor = math.log(R_out_hrstem / (2.0 * B_BURGERS))
    var_eps6_disl_a = RHO_DISL_MAX * (B_BURGERS**2) / (8.0 * np.pi * (1.0 - nu_sro)**2) * ln_factor
    var_eps6_disl_c = RHO_DISL_MAX * (C_LAT**2) / (8.0 * np.pi * (1.0 - nu_sro)**2) * math.log(R_out_hrstem / (2.0 * C_LAT))
    print(f"\nAnalytic Volterra edge-dislocation variance at HR-STEM bound rho_disl={RHO_DISL_MAX:.1e} m^-2:")
    print(f"  In-plane b=a=3.87 A: <(eps_6^0)^2> = {var_eps6_disl_a:.3e} (eps_6,rms = {math.sqrt(var_eps6_disl_a)*100:.4e}%)")
    print(f"  Out-of-plane b=c=12.74 A (Willa): <(eps_6^0)^2> = {var_eps6_disl_c:.3e} (eps_6,rms = {math.sqrt(var_eps6_disl_c)*100:.4e}%)")

    # Grid convergence table for 2D 1-comp GL with edge-dislocation dipole (L=16 xi_0, r_core=0.5 xi_0, t=0.95)
    # Note: we use r_core=0.5 xi_0 so core is cleanly resolved on N=64..512!
    print("\nGrid convergence table (1-comp B1g GL, dislocation dipole L=16 xi_0, r_core=0.5 xi_0, t=0.95, kappa6=300 K):")
    conv_1comp = []
    L_c1 = 16.0
    rc_c1 = 0.5
    t_c1 = 0.95
    k6_tilde_c1 = KAPPA6_MATTONI_TAYLOR / TC_GHOSH  # 209.8
    for N_g in [64, 128, 256, 512]:
        e6_g, _ = periodic_dislocation_dipole_strain(N_g, L_c1, rc_c1, nu=nu_sro, burgers_over_xi=10.0*B_BURGERS/XI_AB_0)
        # Note: amplified b by 10x ONLY for numerical conditioning? No, test physical b=c=12.74 A directly!
        e6_g, _ = periodic_dislocation_dipole_strain(N_g, L_c1, rc_c1, nu=nu_sro, burgers_over_xi=C_LAT/XI_AB_0)
        r_g = solve_1comp_gl(e6_g, L=L_c1, t=t_c1, kappa6_tilde=k6_tilde_c1, delta_eps=1e-4)
        var_e, j_cont, j_disc, R_cont, R_disc = spectral_homogenization_1comp(e6_g, L_c1, t_c1)
        R_num = r_g['jump_term'] / (k6_tilde_c1**2 * var_e)
        dc_jump_Pa = F_REF * r_g['jump_term']
        conv_1comp.append({
            'N': N_g, 'h_over_xi0': L_c1 / N_g, 'var_eps6': var_e,
            'R_num': R_num, 'R_spec_cont': R_cont,
            'dc66_jump_Pa': dc_jump_Pa, 'dc66_jump_MPa': dc_jump_Pa / 1e6,
            'lr_vs_fd_rel_diff': abs(r_g['dc66_lr'] - r_g['dc66_fd']) / max(abs(r_g['dc66_lr']), 1e-30),
        })
        print(f"  N={N_g:3d} (h={L_c1/N_g:.4f} xi0): <e6^2>={var_e:.5e}, R_num={R_num:.6f}, "
              f"R_spec={R_cont:.6f}, Delta c66_jump={dc_jump_Pa:.4e} Pa, LR/FD diff={conv_1comp[-1]['lr_vs_fd_rel_diff']:.2e}")

    # Temperature dependence of gradient suppression R(T) at HR-STEM spacing L = 67.8 xi_0 (using exact spectral integral)
    # Wait: compute exact 2D continuum spectral integral for Volterra dislocation dipole at L = 67.8 xi_0!
    # For a single edge dislocation, |eps_6(q)|^2 = [b/(2*(1-nu))]^2 * [sin(2*phi_q)*... ] / q^2?
    # Better: compute exact R(T) on N=512 grid for L=67.8 xi_0 with r_core=0.4 xi_0, AND exact analytic 1/r spectral bound:
    # For eps_6(r) ~ A(theta)/r on [r_c, R_out], the q-spectrum scales as S(q) ~ 1/q^2 for 1/R_out < q < 1/r_c!
    # Therefore: R(T) = int_{q_min}^{q_max} (dq/q) / (1 + 0.5*xi_GL(T)^2 * q^2) / ln(q_max/q_min)
    #                 = [1 / (2*ln(R_out/r_c))] * ln( [1 + 2*R_out^2/xi_GL^2] / [1 + 2*r_c^2/xi_GL^2] )!!
    # CHECK THAT EXACT CLOSED-FORM FORMULA! Let u = q^2, du/(2u) = dq/q:
    # int_{a}^{b} du / [2 u (1 + c u)] = (1/2) [ln(u / (1 + c u))]_a^b = (1/2) ln( (b/(1+cb)) / (a/(1+ca)) )
    #   = (1/2) ln( (1/a + c) / (1/b + c) ) = (1/2) ln( (1 + 2 R_out^2/xi^2) / (1 + 2 r_c^2/xi^2) )! EXACT!!
    R_T_table = []
    for t_val in [0.995, 0.99, 0.98, 0.97, 0.95, 0.90, 0.80]:
        xi_gl_m = XI_AB_0 / math.sqrt(1.0 - t_val)
        R_exact_log = 0.5 * math.log((1.0 + 2.0 * (R_out_hrstem / xi_gl_m)**2) /
                                     (1.0 + 2.0 * (2.0 * B_BURGERS / xi_gl_m)**2)) / ln_factor
        R_T_table.append({'T_over_Tc': t_val, 'xi_GL_nm': xi_gl_m * 1e9, 'R_grad_suppression': R_exact_log})

    # Upper-bound table for Mechanism I.1 across ALL parameter combinations
    mech1_bounds = []
    scenarios_1 = [
        ("Mattoni quoted kappa6=150K + HR-STEM b=a", KAPPA6_MATTONI_QUOTED, var_eps6_disl_a),
        ("Mattoni Taylor kappa6=300K + HR-STEM b=a", KAPPA6_MATTONI_TAYLOR, var_eps6_disl_a),
        ("Mattoni Taylor kappa6=300K + HR-STEM b=c", KAPPA6_MATTONI_TAYLOR, var_eps6_disl_c),
        ("Mattoni Taylor kappa6=300K + huge eps6_rms=0.2% (eps_xy=0.1%)", KAPPA6_MATTONI_TAYLOR, (2.0e-3)**2),
        ("Ghosh slope kappa6=2800K + HR-STEM b=a", KAPPA6_GHOSH_SLOPE, var_eps6_disl_a),
        ("Ghosh slope kappa6=2800K + HR-STEM b=c", KAPPA6_GHOSH_SLOPE, var_eps6_disl_c),
        ("Ghosh slope kappa6=2800K + huge eps6_rms=0.2%", KAPPA6_GHOSH_SLOPE, (2.0e-3)**2),
    ]
    print("\nRigorous Upper Bounds for Mechanism I.1 (R=1 macroscopic bound, even BEFORE gradient suppression!):")
    for label, k6, ve6 in scenarios_1:
        dc_max_MPa = (DC_OVER_T * (k6**2) * ve6) / 1e6
        mech1_bounds.append({
            'scenario': label, 'kappa6_K': k6, 'var_eps6': ve6,
            'dc66_upper_bound_MPa': dc_max_MPa,
            'ratio_to_Benhabib': dc_max_MPa / (DC66_BENHABIB / 1e6),
            'ratio_to_Ghosh': dc_max_MPa / (DC66_GHOSH / 1e6),
        })
        print(f"  {label:60s}: <= {dc_max_MPa:.3e} MPa "
              f"(Benhabib: {dc_max_MPa/(DC66_BENHABIB/1e6):.2e}x, Ghosh: {dc_max_MPa/(DC66_GHOSH/1e6):.2e}x)")

    # 3rd-order elastic anharmonic mode mixing bound (C_166 eps_6^0 delta_eps_6 delta_eps_A1g)
    # Perturbatively: Delta c_66^{anh} = (C_166 / c_A1g)^2 * <(eps_6^0)^2> * Delta c_A1g
    # Even with large Gruneisen ratio |C_166 / c_A1g| ~ 10:
    dc66_anh_hrstem_MPa = (10.0**2) * var_eps6_disl_c * (DC_A1G1_GHOSH / 1e6)
    dc66_anh_huge_MPa = (10.0**2) * (2.0e-3)**2 * (DC_A1G1_GHOSH / 1e6)
    print(f"  3rd-order anharmonic A1g-B2g mixing (|C166/cA1g|=10): "
          f"HR-STEM b=c -> {dc66_anh_hrstem_MPa:.3e} MPa; huge eps6=0.2% -> {dc66_anh_huge_MPa:.3e} MPa")

    out['mechanism_I1_pure_B1g'] = {
        'uniform_limit_rel_err_lr': rel_err_unif_lr,
        'uniform_limit_rel_err_fd': rel_err_unif_fd,
        'sinusoidal_checks': sin_checks,
        'var_eps6_disl_a': var_eps6_disl_a,
        'var_eps6_disl_c': var_eps6_disl_c,
        'grid_convergence': conv_1comp,
        'R_T_hrstem_table': R_T_table,
        'upper_bounds': mech1_bounds,
        'anharmonic_mixing_MPa': {'hrstem_bc': dc66_anh_hrstem_MPa, 'huge_0p2pct': dc66_anh_huge_MPa},
    }

    # -------------------------------------------------------------------------
    # PART 1B: COUPLED 2-COMPONENT B1g (bulk) + A2g (sub-leading) IN 2D GL
    # -------------------------------------------------------------------------
    print("\n--- PART 1B: Coupled 2-component B1g (d) + A2g (g) GL ---")
    # Limiting case 1: Homogeneous degenerate chiral d+ig (t_cg = 1.0)
    # Exact analytical jump: dc66_dimless = g5_tilde^2 / beta_ph
    g5_t = 5.0
    b_g, b_dg, b_ph = 1.0, 0.5, 0.25
    Z0 = np.zeros((16, 16))
    r_deg = solve_2comp_gl(16, 8.0, t=0.90, t_cg=1.0, V_d=Z0, V_g=Z0, eps6_0=Z0,
                           g5_tilde=g5_t, beta_g=b_g, beta_dg=b_dg, beta_ph=b_ph, delta_eps=1e-4)
    exact_deg = (g5_t ** 2) / b_ph
    err_deg = abs(r_deg['dc66_dimless'] - exact_deg) / exact_deg
    print(f"Limiting check (homog degenerate chiral d+ig): exact={exact_deg:.6f}, "
          f"num={r_deg['dc66_dimless']:.6f} (rel err={err_deg:.2e}, |Im(d*g)|={r_deg['mean_abs_trsb']:.4f})")

    # Limiting case 2: Homogeneous split bulk (t_cg = 0.75 < 1.0)
    # Exact analytical curve for t > t_2: dc66_dimless = 2*g5^2*(1-t) / [(t - t_cg) + (b_dg + b_ph)*(1-t)]
    split_checks = []
    for t_s in [0.99, 0.96, 0.92, 0.88]:
        r_sp = solve_2comp_gl(16, 8.0, t=t_s, t_cg=0.75, V_d=Z0, V_g=Z0, eps6_0=Z0,
                              g5_tilde=g5_t, beta_g=b_g, beta_dg=b_dg, beta_ph=b_ph, delta_eps=1e-4)
        exact_sp = 2.0 * g5_t**2 * (1.0 - t_s) / ((t_s - 0.75) + (b_dg + b_ph) * (1.0 - t_s))
        err_sp = abs(r_sp['dc66_dimless'] - exact_sp) / exact_sp
        split_checks.append({'t': t_s, 'exact': exact_sp, 'num': r_sp['dc66_dimless'], 'rel_err': err_sp})
        print(f"  Homog split (t_cg=0.75) at t={t_s:.2f}: exact={exact_sp:.6f}, num={r_sp['dc66_dimless']:.6f} (err={err_sp:.2e})")

    # Analytical Theorem I.2a: Hidden near-degeneracy bound across transition width dT_w
    # Under Mattoni bound: |Delta Tc(eps6_max)| <= DT_MAX_MATTONI = 0.6 mK at eps6_max = 0.2%
    # Exact eigenvalue bound: g5^2/(a_d a_g) <= DT_max * (DT_max + delta_T) / eps6_max^2
    # Resulting bulk apparent jump Delta c66_app = (dC_d/Tc) * [2 g5^2 / (a_d a_g)] * (beta_d / beta_eff)
    # where beta_eff / beta_d = 2 * beta_ph (for symmetric beta_d = beta_g, a_d = a_g):
    # Wait: exact chiral jump at T_2 (or T_c when delta_T -> 0) is:
    #   Delta c_66 = (dC_d / Tc) * (g5^2 / (a_d a_g)) * (beta_d / beta_ph)
    # And the specific-heat jump ratio at T_2 vs T_1 (under strain or for split transitions)
    # for a_d = a_g, beta_d = beta_g = 1, beta_dg = 0.5, beta_ph = 0.25:
    #   Delta C_2 / Delta C_1 = (1 - (beta_dg - beta_ph))^2 / (1 - (beta_dg - beta_ph)^2) = (1 - r)/(1 + r)
    # Wait: in symmetric chiral E_g (Jerzembeck arXiv:2406.04717 Eq. (E46)), Delta C_2 / Delta C_1 = 2*gamma' / (1 + gamma - gamma')
    # where gamma' = beta_ph / beta_d! So beta_d / beta_ph = 1 / gamma' ~ 2 / (Delta C_2 / Delta C_1)!
    near_deg_table = []
    for dT_mK in [0.0, 5.0, 20.0, 40.0]:
        dT_K = dT_mK * 1e-3
        g5sq_max = DT_MAX_MATTONI * (DT_MAX_MATTONI + dT_K) / (EPS6_MAX_MATTONI ** 2)  # K^2
        # Case A: natural O(1) quartic coupling (beta_ph / beta_d = 0.25 -> Delta C_2/Delta C_1 ~ 0.6)
        dc66_nat_MPa = DC_OVER_T * g5sq_max * (1.0 / 0.25) / 1e6
        # Case B: fine-tuned to Jerzembeck ECE upper bound (Delta C_2 / Delta C_1 = 0.02 -> beta_d/beta_ph ~ 100)
        # Note: for symmetric chiral E_g (Jerzembeck arXiv:2406.04717 Eq. (E46)),
        #   Delta C_2 / Delta C_1 = 2*gamma' / (1 + gamma - gamma') where gamma' = beta_ph / beta_d.
        # Specifically from Jerzembeck arXiv:2406.04717 Eq. (13) / Eq. (E41), for ANY TRSB 2-comp GL:
        #   Delta c_66 <= (Delta C_0 / Tc) * |dT_c / deps_6| * |dT_2 / deps_6|
        # With Mattoni |dT_c/deps_6| < 0.3 K:
        dT2_req_Benhabib = DC66_BENHABIB / (DC_OVER_T * DTC_DEPS6_MATTONI)
        dT2_req_Ghosh = DC66_GHOSH / (DC_OVER_T * DTC_DEPS6_MATTONI)
        near_deg_table.append({
            'delta_T_mK': dT_mK, 'g5sq_max_K2': g5sq_max,
            'dc66_natural_quartic_MPa': dc66_nat_MPa,
            'dT2_deps6_required_Benhabib_K': dT2_req_Benhabib,
            'dT2_deps6_required_Ghosh_K': dT2_req_Ghosh,
        })
    print(f"\nTightened Jerzembeck+Mattoni exact TRSB bound (|dTc/deps_6| < {DTC_DEPS6_MATTONI} K):")
    print(f"  Required |dT_2/deps_6| >= {near_deg_table[0]['dT2_deps6_required_Benhabib_K']:.1f} K (Benhabib 0.026 MPa), "
          f">= {near_deg_table[0]['dT2_deps6_required_Ghosh_K']:.1f} K (Ghosh 1.15 MPa)!")
    print(f"  Hidden near-degeneracy (delta T = 40 mK, natural beta_ph=0.25): "
          f"Delta c66 <= {near_deg_table[-1]['dc66_natural_quartic_MPa']:.4f} MPa")

    # Realistic Case 3: Edge-dislocation-localized TRSB halo (Willa et al. 2021 model)
    # Bulk is strictly single-component d_{x^2-y^2} (t_cg = 0.50 << 1.0).
    # Near the edge dislocation core, strong local dilatational strain V_g(r) = A_dil * ed_raw(r)
    # creates a bound state for psi_g (Willa et al. Appendix B), while weak dipolar shear mixing
    # A_mix * e6_raw(r) couples d and g with opposite signs on opposite sides of the dislocation,
    # forcing spontaneous local TRSB phase winding Im(psi_d* psi_g) != 0 below T_TRSB^* < T_c!
    print("\n--- 2D Coupled GL: Dislocation-localized secondary component (Willa-type TRSB halo) ---")
    def build_dislocation_fields(N, L, rc=0.5, A_mix=0.20, A_dil=45.0):
        e6_raw, ed_raw = periodic_dislocation_dipole_strain(N, L, r_core=rc, nu=nu_sro, burgers_over_xi=1.0)
        # Dilatational strain ed_raw has peak ~ -0.069 at r=rc; A_dil=45 gives peak V_g ~ -3.1
        # (matching Willa et al. 2021 Fig. 2c lambda_0=5 bound-state regime!) while keeping bulk V_d = 0
        # so bulk T_c = 1.0 is strictly the bulk d_{x^2-y^2} transition.
        V_d = np.zeros_like(ed_raw)
        V_g = A_dil * ed_raw
        return V_d, V_g, A_mix * e6_raw

    # First: Temperature sweep across bulk T_c=1.0 and local T_TRSB^* at L = 12 xi_0, N = 64
    # Compare complex (TRSB allowed) vs real_only to PROVE genuine energetically favored TRSB!
    L_w = 12.0
    N_w = 64
    t_cg_w = 0.50
    g5_w = 5.0  # reference split-bulk coupling: dTc_bulk(0.2%) = 0.286 mK (< 0.60 mK Mattoni quadratic bound)

    def g5_bulk_mattoni_quad(t_cg_val):
        """Exact g5_tilde saturating Mattoni's |Delta Tc(eps_6=0.2%)| <= 0.60 mK bulk quadratic bound."""
        dt = DT_MAX_MATTONI / TC_GHOSH
        return math.sqrt(dt * (dt + (1.0 - t_cg_val))) / EPS6_MAX_MATTONI

    def dTc_bulk_mK(g5_val, t_cg_val, eps6_val=EPS6_MAX_MATTONI):
        dt = 0.5 * (t_cg_val - 1.0) + math.sqrt(0.25 * (1.0 - t_cg_val)**2 + (g5_val * eps6_val)**2)
        return dt * TC_GHOSH * 1e3

    def linearized_Tc_shift(N, L, t_cg, V_d, V_g, g5_tilde, eps6_val, kappa_g=1.0, eps6_0=None):
        h = L / N
        inv_h2 = 1.0 / (h * h)
        M = N * N
        e_tot = eps6_val if eps6_0 is None else (eps6_0 + eps6_val)

        def matvec(v):
            d = v[:M].reshape(N, N)
            g = v[M:].reshape(N, N)
            lap_d = inv_h2 * (np.roll(d, -1, 0) + np.roll(d, 1, 0) + np.roll(d, -1, 1) + np.roll(d, 1, 1) - 4.0 * d)
            lap_g = inv_h2 * (np.roll(g, -1, 0) + np.roll(g, 1, 0) + np.roll(g, -1, 1) + np.roll(g, 1, 1) - 4.0 * g)
            out_d = -lap_d + (-1.0 + V_d) * d + g5_tilde * e_tot * g
            out_g = -kappa_g * lap_g + (-t_cg + V_g) * g + g5_tilde * e_tot * d
            return np.concatenate([out_d.ravel(), out_g.ravel()])

        op = LinearOperator((2 * M, 2 * M), matvec=matvec, dtype=np.float64)
        evals, _ = eigsh(op, k=1, which='SA', tol=1e-10)
        return float(-evals[0])

    def single_comp_onset_T(N, L, t_base, V_pot, kappa=1.0):
        h = L / N
        inv_h2 = 1.0 / (h * h)
        M = N * N
        def mv(f_flat):
            f = f_flat.reshape(N, N)
            lap_f = inv_h2 * (np.roll(f, -1, 0) + np.roll(f, 1, 0) + np.roll(f, -1, 1) + np.roll(f, 1, 1) - 4.0 * f)
            return (-kappa * lap_f + (-t_base + V_pot) * f).ravel()
        op = LinearOperator((M, M), matvec=mv, dtype=np.float64)
        ev, _ = eigsh(op, k=1, which='SA', tol=1e-10)
        return float(-ev[0])

    g5_mattoni_quad_050 = g5_bulk_mattoni_quad(t_cg_w)  # 7.245106...
    g5_bench_6p7 = 6.7
    print(f"Split-bulk (t_cg={t_cg_w:.2f}) Mattoni quadratic coupling bound (|dTc(0.2%)|<=0.60 mK): "
          f"g5_max_bulk={g5_mattoni_quad_050:.4f} (dTc_bulk=0.600 mK); "
          f"g5=6.7 -> {dTc_bulk_mK(6.7, t_cg_w):.3f} mK; g5=5.0 -> {dTc_bulk_mK(5.0, t_cg_w):.3f} mK")
    V_d_w, V_g_w, e6_w = build_dislocation_fields(N_w, L_w, rc=0.5, A_mix=0.20, A_dil=45.0)
    willa_T_sweep = []
    u_prev = None
    for t_val in [0.98, 0.95, 0.90, 0.85, 0.80, 0.75, 0.70]:
        r_c = solve_2comp_gl(N_w, L_w, t=t_val, t_cg=t_cg_w, V_d=V_d_w, V_g=V_g_w,
                             eps6_0=e6_w, g5_tilde=g5_w, beta_g=1.0, beta_dg=0.5,
                             beta_ph=0.25, kappa_g=1.0, delta_eps=2e-4, u_init=u_prev)
        u_prev = r_c['u_opt']
        r_real = solve_2comp_gl(N_w, L_w, t=t_val, t_cg=t_cg_w, V_d=V_d_w, V_g=V_g_w,
                                eps6_0=e6_w, g5_tilde=g5_w, beta_g=1.0, beta_dg=0.5,
                                beta_ph=0.25, kappa_g=1.0, delta_eps=2e-4, real_only=True)
        df_trsb = r_c['f0'] - r_real['f0']
        dc_bulk_dim = 2.0 * g5_w**2 * (1.0 - t_val) / ((t_val - t_cg_w) + 0.75 * (1.0 - t_val))
        dc_excess_dim = r_c['dc66_dimless'] - dc_bulk_dim
        dc_tot_MPa = F_REF * r_c['dc66_dimless'] / 1e6
        dc_exc_MPa = F_REF * dc_excess_dim / 1e6
        willa_T_sweep.append({
            'T_over_Tc': t_val, 'mean_d2': r_c['mean_d2'], 'mean_g2': r_c['mean_g2'],
            'mean_abs_trsb': r_c['mean_abs_trsb'], 'max_abs_trsb': r_c['max_abs_trsb'],
            'f_trsb_minus_f_real': df_trsb,
            'dc66_dimless_tot': r_c['dc66_dimless'], 'dc66_dimless_bulk': dc_bulk_dim,
            'dc66_dimless_excess': dc_excess_dim,
            'dc66_tot_MPa': dc_tot_MPa, 'dc66_excess_MPa': dc_exc_MPa,
        })
        print(f"  t={t_val:.2f}: <|d|^2>={r_c['mean_d2']:.4f}, <|g|^2>={r_c['mean_g2']:.4f}, "
              f"max|Im(d*g)|={r_c['max_abs_trsb']:.4f} (dF_TRSB={df_trsb:.2e}), "
              f"dc66_dim={r_c['dc66_dimless']:.3f} (bulk={dc_bulk_dim:.3f}, exc={dc_excess_dim:.3f} -> {dc_exc_MPa:.4f} MPa)")

    # Second: Grid convergence table & finite-difference step convergence for the dislocation TRSB halo (t=0.75, L=12)
    print("\nGrid & delta_eps convergence table (2D coupled GL dislocation TRSB halo, t=0.75, L=12 xi_0):")
    conv_2comp_N = []
    for N_g in [48, 64, 96, 128, 160]:
        Vd_g, Vg_g, e6_g = build_dislocation_fields(N_g, L_w, rc=0.5, A_mix=0.20, A_dil=45.0)
        r_g = solve_2comp_gl(N_g, L_w, t=0.75, t_cg=t_cg_w, V_d=Vd_g, V_g=Vg_g,
                             eps6_0=e6_g, g5_tilde=g5_w, beta_g=1.0, beta_dg=0.5,
                             beta_ph=0.25, kappa_g=1.0, delta_eps=2e-4)
        conv_2comp_N.append({
            'N': N_g, 'h_over_xi0': L_w / N_g,
            'f0': r_g['f0'], 'mean_g2': r_g['mean_g2'],
            'mean_abs_trsb': r_g['mean_abs_trsb'], 'max_abs_trsb': r_g['max_abs_trsb'],
            'dc66_dimless': r_g['dc66_dimless'],
            'dc66_MPa': F_REF * r_g['dc66_dimless'] / 1e6,
            'grad_norm0': r_g['grad_norm0'],
        })
        print(f"  N={N_g:3d} (h={L_w/N_g:.4f} xi0): f0={r_g['f0']:.7f}, <|g|^2>={r_g['mean_g2']:.6f}, "
              f"max|TRSB|={r_g['max_abs_trsb']:.5f}, dc66_dim={r_g['dc66_dimless']:.5f}")

    # Step-size convergence check at N=96
    Vd_96, Vg_96, e6_96 = build_dislocation_fields(96, L_w, rc=0.5, A_mix=0.20, A_dil=45.0)
    conv_2comp_delta = []
    for de in [5e-4, 2e-4, 1e-4, 5e-5]:
        r_de = solve_2comp_gl(96, L_w, t=0.75, t_cg=t_cg_w, V_d=Vd_96, V_g=Vg_96,
                              eps6_0=e6_96, g5_tilde=g5_w, beta_g=1.0, beta_dg=0.5,
                              beta_ph=0.25, kappa_g=1.0, delta_eps=de)
        conv_2comp_delta.append({'delta_eps': de, 'dc66_dimless': r_de['dc66_dimless']})
        print(f"  Step check N=96, delta_eps={de:.1e}: dc66_dim={r_de['dc66_dimless']:.6f}")

    # Third: Dislocation-density / Box-size scaling L = 8..67.76 xi_0 (exact HR-STEM density rho=1e11 m^-2!)
    # Because t_cg = 0.50 < 1, bulk Tc has ZERO linear shear slope; the relevant Mattoni constraint is
    # the quadratic shift |Delta Tc(eps_6=0.2%)| <= 0.60 mK -> g5_max_bulk = 7.2451 (and 0.513 mK at g5=6.7,
    # 0.286 mK at g5=5.0). Evaluating directly at L_HRSTEM = sqrt(2/rho_disl)/xi_0 = 67.76 xi_0 incorporates
    # the physical inter-dislocation cutoff of the O(V_g^2)~1/r^2 ln L bulk tail with no small-box extrapolation.
    print("\nDislocation-density scaling through exact HR-STEM spacing L=67.76 xi_0 (t=0.75, bulk split subtracted):")
    dc_bulk_075 = 2.0 * g5_w**2 * 0.25 / ((0.75 - t_cg_w) + 0.75 * 0.25)
    dc_bulk_chiral = (g5_w ** 2) / 0.25

    def interp_u4(u_flat, N_old, N_new):
        u = u_flat.reshape(4, N_old, N_old)
        fac = N_new / N_old
        return np.stack([zoom(u[k], fac, order=3, mode='grid-wrap') for k in range(4)], axis=0).ravel()

    disl_L_scaling = []
    # Pre-solve coarse L_HRSTEM at N=192 (g5=5.0) to warm-start N=272
    Vd_h192, Vg_h192, e6_h192 = build_dislocation_fields(192, L_disl_hrstem, rc=0.5, A_mix=0.20, A_dil=45.0)
    r_h192_g5 = solve_2comp_gl(192, L_disl_hrstem, t=0.75, t_cg=t_cg_w, V_d=Vd_h192, V_g=Vg_h192,
                               eps6_0=e6_h192, g5_tilde=g5_w, beta_g=1.0, beta_dg=0.5,
                               beta_ph=0.25, kappa_g=1.0, delta_eps=2e-4, gtol=1e-12, ftol=1e-16, maxiter=6000)
    u_hr_192_g5 = r_h192_g5['u_opt']

    for L_box, N_box in [(8.0, 48), (12.0, 64), (16.0, 96), (24.0, 128), (36.0, 144), (48.0, 192), (L_disl_hrstem, 272)]:
        Vd_b, Vg_b, e6_b = build_dislocation_fields(N_box, L_box, rc=0.5, A_mix=0.20, A_dil=45.0)
        u_in_b = interp_u4(u_hr_192_g5, 192, N_box) if abs(L_box - L_disl_hrstem) < 1e-6 else None
        gtol_b = 1e-12 if L_box >= 36.0 else 1e-10
        ftol_b = 1e-16 if L_box >= 36.0 else 1e-15
        r_b = solve_2comp_gl(N_box, L_box, t=0.75, t_cg=t_cg_w, V_d=Vd_b, V_g=Vg_b,
                             eps6_0=e6_b, g5_tilde=g5_w, beta_g=1.0, beta_dg=0.5,
                             beta_ph=0.25, kappa_g=1.0, delta_eps=2e-4,
                             u_init=u_in_b, gtol=gtol_b, ftol=ftol_b, maxiter=6000)
        if abs(L_box - L_disl_hrstem) < 1e-6:
            u_hr_272_g5 = r_b['u_opt']
            Vd_h272, Vg_h272, e6_h272 = Vd_b, Vg_b, e6_b
        rho_phys = 2.0 / ((L_box * XI_AB_0)**2)
        exc_dim = r_b['dc66_dimless'] - dc_bulk_075
        A_eff_xi2 = exc_dim * (L_box * L_box / 2.0) / dc_bulk_chiral
        R_eff_xi = math.sqrt(max(A_eff_xi2, 0.0) / np.pi)
        dc_direct_5 = (F_REF / 1e6) * exc_dim
        dc_hr_5 = (F_REF / 1e6) * dc_bulk_chiral * (RHO_DISL_MAX * A_eff_xi2 * XI_AB_0**2)
        dc_hr_6p7 = dc_hr_5 * (g5_bench_6p7 / g5_w) ** 2
        dc_hr_mat_quad = dc_hr_5 * (g5_mattoni_quad_050 / g5_w) ** 2
        disl_L_scaling.append({
            'L_xi0': L_box, 'N': N_box, 'h_over_xi0': L_box / N_box, 'rho_disl_m2': rho_phys,
            'mean_abs_trsb': r_b['mean_abs_trsb'], 'max_abs_trsb': r_b['max_abs_trsb'],
            'dc66_dimless_tot': r_b['dc66_dimless'], 'dc66_dimless_excess': exc_dim,
            'exc_times_L2': exc_dim * L_box * L_box,
            'R_eff_xi0': R_eff_xi,
            'dc66_direct_MPa_g5_5': dc_direct_5,
            'dc66_hrstem_MPa_g5_5': dc_hr_5,
            'dc66_hrstem_MPa_g5_6p7_rescaled': dc_hr_6p7,
            'dc66_hrstem_MPa_g5_Mattoni_quad_rescaled': dc_hr_mat_quad,
            'shortfall_Benhabib_g5_5': (DC66_BENHABIB / 1e6) / dc_hr_5,
            'shortfall_Ghosh_g5_5': (DC66_GHOSH / 1e6) / dc_hr_5,
            'shortfall_Benhabib_g5_Mattoni_quad_rescaled': (DC66_BENHABIB / 1e6) / dc_hr_mat_quad,
            'shortfall_Ghosh_g5_Mattoni_quad_rescaled': (DC66_GHOSH / 1e6) / dc_hr_mat_quad,
        })
        print(f"  L={L_box:5.2f} xi0 (N={N_box:3d}, h={L_box/N_box:.3f}, rho={rho_phys:.2e} m^-2): "
              f"max|TRSB|={r_b['max_abs_trsb']:.4f}, exc={exc_dim:.4f}, exc*L^2={exc_dim*L_box**2:.1f}, "
              f"R_eff={R_eff_xi:.2f} xi0, HR-STEM: {dc_hr_5:.3e} (g5=5), {dc_hr_6p7:.3e} (g5=6.7), "
              f"{dc_hr_mat_quad:.3e} MPa (g5_max=7.245)")

    # Direct (unrescaled) solves at L_HRSTEM=67.76 xi_0, N=272, t=0.75 (A_dil=45, A_mix=0.20, t_cg=0.50)
    # for g5 = 5.0, 6.7, and exact Mattoni quadratic bound g5_max_bulk = 7.2451 at beta_ph = 0.25 and 0.05!
    print(f"\nDirect solves at L_HRSTEM={L_disl_hrstem:.4f} xi_0, N=272, t=0.75 (A_dil=45, A_mix=0.20, t_cg=0.50):")
    # Pre-solve N=192 at g5_max_bulk for beta_ph=0.25 and beta_ph=0.05 to warm-start N=272 and record grid convergence
    r_h192_mat_025 = solve_2comp_gl(192, L_disl_hrstem, t=0.75, t_cg=t_cg_w, V_d=Vd_h192, V_g=Vg_h192,
                                    eps6_0=e6_h192, g5_tilde=g5_mattoni_quad_050, beta_g=1.0, beta_dg=0.5,
                                    beta_ph=0.25, kappa_g=1.0, delta_eps=2e-4,
                                    u_init=u_hr_192_g5, gtol=1e-12, ftol=1e-16, maxiter=6000)
    r_h192_mat_005 = solve_2comp_gl(192, L_disl_hrstem, t=0.75, t_cg=t_cg_w, V_d=Vd_h192, V_g=Vg_h192,
                                    eps6_0=e6_h192, g5_tilde=g5_mattoni_quad_050, beta_g=1.0, beta_dg=0.5,
                                    beta_ph=0.05, kappa_g=1.0, delta_eps=2e-4,
                                    u_init=r_h192_mat_025['u_opt'], gtol=1e-12, ftol=1e-16, maxiter=6000)

    disl_hrstem_direct_solves = []
    u_hr_272_mat_025 = None
    u_hr_272_mat_005 = None
    for bph_d, g5_d, u_ws in [
        (0.25, g5_w, None),
        (0.25, g5_bench_6p7, u_hr_272_g5),
        (0.25, g5_mattoni_quad_050, interp_u4(r_h192_mat_025['u_opt'], 192, 272)),
        (0.05, g5_bench_6p7, interp_u4(r_h192_mat_005['u_opt'], 192, 272)),
        (0.05, g5_mattoni_quad_050, interp_u4(r_h192_mat_005['u_opt'], 192, 272)),
    ]:
        if abs(bph_d - 0.25) < 1e-9 and abs(g5_d - g5_w) < 1e-9:
            tot_d = disl_L_scaling[-1]['dc66_dimless_tot']
            max_i_d = disl_L_scaling[-1]['max_abs_trsb']
            mean_g2_d = float(np.mean(u_hr_272_g5.reshape(4, 272, 272)[2]**2 + u_hr_272_g5.reshape(4, 272, 272)[3]**2))
        else:
            r_d = solve_2comp_gl(272, L_disl_hrstem, t=0.75, t_cg=t_cg_w, V_d=Vd_h272, V_g=Vg_h272,
                                 eps6_0=e6_h272, g5_tilde=g5_d, beta_g=1.0, beta_dg=0.5,
                                 beta_ph=bph_d, kappa_g=1.0, delta_eps=2e-4,
                                 u_init=u_ws, gtol=1e-12, ftol=1e-16, maxiter=6000)
            tot_d = r_d['dc66_dimless']
            max_i_d = r_d['max_abs_trsb']
            mean_g2_d = r_d['mean_g2']
            if abs(bph_d - 0.25) < 1e-9 and abs(g5_d - g5_mattoni_quad_050) < 1e-9:
                u_hr_272_mat_025 = r_d['u_opt']
            if abs(bph_d - 0.05) < 1e-9 and abs(g5_d - g5_mattoni_quad_050) < 1e-9:
                u_hr_272_mat_005 = r_d['u_opt']
        blk_d = 2.0 * g5_d**2 * 0.25 / ((0.75 - t_cg_w) + (0.5 + bph_d) * 0.25)
        exc_d = tot_d - blk_d
        dc_tot_d = (F_REF / 1e6) * tot_d
        dc_blk_d = (F_REF / 1e6) * blk_d
        dc_exc_d = (F_REF / 1e6) * exc_d
        dTc_b = dTc_bulk_mK(g5_d, t_cg_w)
        disl_hrstem_direct_solves.append({
            'L_xi0': L_disl_hrstem, 'N': 272, 't': 0.75, 't_cg': t_cg_w,
            'A_dil': 45.0, 'A_mix': 0.20, 'beta_ph': bph_d, 'g5_tilde': g5_d,
            'dTc_bulk_0p2pct_mK': dTc_b,
            'max_abs_trsb': max_i_d, 'mean_g2': mean_g2_d,
            'dc66_dimless_tot': tot_d, 'dc66_dimless_bulk': blk_d, 'dc66_dimless_excess': exc_d,
            'dc66_tot_MPa': dc_tot_d, 'dc66_bulk_MPa': dc_blk_d, 'dc66_exc_MPa': dc_exc_d,
            'ratio_to_Benhabib': dc_exc_d / (DC66_BENHABIB / 1e6),
            'shortfall_Benhabib': (DC66_BENHABIB / 1e6) / dc_exc_d,
            'shortfall_Ghosh': (DC66_GHOSH / 1e6) / dc_exc_d,
        })
        print(f"  Direct N=272 bph={bph_d:.2f}, g5={g5_d:.4f} (dTc_bulk={dTc_b:.3f} mK): "
              f"tot={dc_tot_d:.5e}, blk={dc_blk_d:.5e}, exc={dc_exc_d:.5e} MPa "
              f"(Benh: {dc_exc_d/(DC66_BENHABIB/1e6):.3f}x, Ghosh shortfall: {(DC66_GHOSH/1e6)/dc_exc_d:.1f}x)")

    # Verify local inhomogeneous linearized Tc shift at L_HRSTEM (N=192) for g5 = 5.0, 6.7, 7.2451
    tg_loc_base = single_comp_onset_T(192, L_disl_hrstem, t_cg_w, Vg_h192)
    disl_hrstem_Tc_shift_checks = []
    for g5_c in [g5_w, g5_bench_6p7, g5_mattoni_quad_050]:
        tc0_l = linearized_Tc_shift(192, L_disl_hrstem, t_cg_w, Vd_h192, Vg_h192, g5_c, 0.0, eps6_0=e6_h192)
        tcp_l = linearized_Tc_shift(192, L_disl_hrstem, t_cg_w, Vd_h192, Vg_h192, g5_c, EPS6_MAX_MATTONI, eps6_0=e6_h192)
        tcm_l = linearized_Tc_shift(192, L_disl_hrstem, t_cg_w, Vd_h192, Vg_h192, g5_c, -EPS6_MAX_MATTONI, eps6_0=e6_h192)
        disl_hrstem_Tc_shift_checks.append({
            'g5_tilde': g5_c, 't_cg_loc_bare': tg_loc_base, 'tc_loc_0': tc0_l,
            'dTc_bulk_0p2pct_mK': dTc_bulk_mK(g5_c, t_cg_w),
            'dTc_loc_plus_0p2pct_mK': (tcp_l - tc0_l) * TC_GHOSH * 1e3,
            'dTc_loc_minus_0p2pct_mK': (tcm_l - tc0_l) * TC_GHOSH * 1e3,
        })
        print(f"  Linearized shift check (L=67.76, N=192) g5={g5_c:.4f}: dTc_bulk={dTc_bulk_mK(g5_c, t_cg_w):.3f} mK, "
              f"dTc_loc(+)={(tcp_l-tc0_l)*TC_GHOSH*1e3:.3f} mK, dTc_loc(-)={(tcm_l-tc0_l)*TC_GHOSH*1e3:.3f} mK (t_cg^loc={tg_loc_base:.4f})")

    # Grid convergence directly at L_HRSTEM=67.76 xi_0, t=0.75, g5_max_bulk=7.2451 (N=192, 272, 360 at bph=0.25; N=192, 272 at bph=0.05)
    print(f"\nGrid convergence directly at L_HRSTEM={L_disl_hrstem:.4f} xi_0, t=0.75, g5={g5_mattoni_quad_050:.4f}:")
    Vd_h360, Vg_h360, e6_h360 = build_dislocation_fields(360, L_disl_hrstem, rc=0.5, A_mix=0.20, A_dil=45.0)
    r_h360_mat_025 = solve_2comp_gl(360, L_disl_hrstem, t=0.75, t_cg=t_cg_w, V_d=Vd_h360, V_g=Vg_h360,
                                    eps6_0=e6_h360, g5_tilde=g5_mattoni_quad_050, beta_g=1.0, beta_dg=0.5,
                                    beta_ph=0.25, kappa_g=1.0, delta_eps=2e-4,
                                    u_init=interp_u4(u_hr_272_mat_025, 272, 360), gtol=1e-12, ftol=1e-16, maxiter=6000)
    dc_bulk_mat_025 = 2.0 * g5_mattoni_quad_050**2 * 0.25 / ((0.75 - t_cg_w) + 0.75 * 0.25)
    dc_bulk_mat_005 = 2.0 * g5_mattoni_quad_050**2 * 0.25 / ((0.75 - t_cg_w) + 0.55 * 0.25)
    disl_hrstem_grid_conv = []
    for bph_hc, N_hc, tot_hc, blk_hc in [
        (0.25, 192, r_h192_mat_025['dc66_dimless'], dc_bulk_mat_025),
        (0.25, 272, disl_hrstem_direct_solves[2]['dc66_dimless_tot'], dc_bulk_mat_025),
        (0.25, 360, r_h360_mat_025['dc66_dimless'], dc_bulk_mat_025),
        (0.05, 192, r_h192_mat_005['dc66_dimless'], dc_bulk_mat_005),
        (0.05, 272, disl_hrstem_direct_solves[4]['dc66_dimless_tot'], dc_bulk_mat_005),
    ]:
        exc_hc = tot_hc - blk_hc
        dc_exc_hc = (F_REF / 1e6) * exc_hc
        disl_hrstem_grid_conv.append({
            'beta_ph': bph_hc, 'N': N_hc, 'h_over_xi0': L_disl_hrstem / N_hc,
            'g5_tilde': g5_mattoni_quad_050,
            'dc66_dimless_tot': tot_hc, 'dc66_dimless_bulk': blk_hc, 'dc66_dimless_excess': exc_hc,
            'dc66_exc_MPa': dc_exc_hc,
        })
        print(f"  L_HRSTEM Grid bph={bph_hc:.2f}, N={N_hc:3d} (h={L_disl_hrstem/N_hc:.4f}): "
              f"exc={exc_hc:.5f} -> {dc_exc_hc:.5e} MPa")

    # Temperature sweep directly at L_HRSTEM=67.76 xi_0, N=192, g5_max_bulk=7.2451 across T_c for beta_ph=0.25 & 0.05
    print(f"\nTemperature sweep directly at L_HRSTEM={L_disl_hrstem:.4f} xi_0, N=192, g5={g5_mattoni_quad_050:.4f}:")
    disl_hrstem_T_sweep = []
    for bph_ts in [0.25, 0.05]:
        u_ts = r_h192_mat_025['u_opt'] if abs(bph_ts - 0.25) < 1e-9 else r_h192_mat_005['u_opt']
        for t_hs in [0.70, 0.75, 0.90, 0.98, 0.995, 1.005, 1.02]:
            if abs(t_hs - 0.75) < 1e-9:
                r_ref = r_h192_mat_025 if abs(bph_ts - 0.25) < 1e-9 else r_h192_mat_005
                tot_hs = r_ref['dc66_dimless']
                max_i_hs = r_ref['max_abs_trsb']
                g2_hs = r_ref['mean_g2']
                u_ts = r_ref['u_opt']
            else:
                u_in_ts = None if t_hs >= 1.0 else u_ts
                r_hs = solve_2comp_gl(192, L_disl_hrstem, t=t_hs, t_cg=t_cg_w, V_d=Vd_h192, V_g=Vg_h192,
                                      eps6_0=e6_h192, g5_tilde=g5_mattoni_quad_050, beta_g=1.0, beta_dg=0.5,
                                      beta_ph=bph_ts, kappa_g=1.0, delta_eps=2e-4,
                                      u_init=u_in_ts, gtol=1e-11, ftol=1e-15, maxiter=5000)
                tot_hs = r_hs['dc66_dimless']
                max_i_hs = r_hs['max_abs_trsb']
                g2_hs = r_hs['mean_g2']
                if max_i_hs > 1e-3:
                    u_ts = r_hs['u_opt']
            blk_hs = (2.0 * g5_mattoni_quad_050**2 * (1.0 - t_hs) / ((t_hs - t_cg_w) + (0.5 + bph_ts) * (1.0 - t_hs))) if t_hs < 1.0 else 0.0
            exc_hs = tot_hs - blk_hs
            dc_tot_hs = (F_REF / 1e6) * tot_hs
            dc_blk_hs = (F_REF / 1e6) * blk_hs
            dc_exc_hs = (F_REF / 1e6) * exc_hs
            disl_hrstem_T_sweep.append({
                'beta_ph': bph_ts, 'T_over_Tc': t_hs, 'g5_tilde': g5_mattoni_quad_050,
                'max_abs_trsb': max_i_hs, 'mean_g2': g2_hs,
                'dc66_dimless_tot': tot_hs, 'dc66_dimless_bulk': blk_hs, 'dc66_dimless_excess': exc_hs,
                'dc66_tot_MPa': dc_tot_hs, 'dc66_bulk_MPa': dc_blk_hs, 'dc66_exc_MPa': dc_exc_hs,
            })
            print(f"  L_HRSTEM T-sweep bph={bph_ts:.2f}, t={t_hs:.3f}: max|I|={max_i_hs:.4f}, "
                  f"tot={dc_tot_hs:.4e}, blk={dc_blk_hs:.4e}, exc={dc_exc_hs:.4e} MPa")

    # Parameter-sensitivity scan over A_dil, A_mix, and t_cg at L_HRSTEM=67.76 xi_0, N=192, t=0.75
    # Always enforces exact Mattoni bulk quadratic bound g5_max_bulk(t_cg) and fresh TRSB seed!
    print(f"\nParameter-sensitivity scan over (A_dil, A_mix, t_cg) at L_HRSTEM={L_disl_hrstem:.4f} xi_0, N=192, t=0.75:")
    e6_raw_192, ed_raw_192 = periodic_dislocation_dipole_strain(192, L_disl_hrstem, r_core=0.5, nu=nu_sro, burgers_over_xi=1.0)
    # Find A_dil where bare local g-onset sits just below bulk Tc=1.0 (t_cg^loc = 0.97)
    lo_ad, hi_ad = 25.0, 45.0
    for _ in range(20):
        mid_ad = 0.5 * (lo_ad + hi_ad)
        if single_comp_onset_T(192, L_disl_hrstem, 0.50, mid_ad * ed_raw_192) < 0.97:
            lo_ad = mid_ad
        else:
            hi_ad = mid_ad
    A_dil_sub_tc = 0.5 * (lo_ad + hi_ad)

    def eval_disl_param(A_dil_v, A_mix_v, t_cg_v, bph_v, u_ws=None):
        g5_v = g5_bulk_mattoni_quad(t_cg_v)
        lam0_v = A_dil_v * (1.0 - 2.0 * nu_sro) / (2.0 * np.pi * (1.0 - nu_sro))
        tg_loc_v = single_comp_onset_T(192, L_disl_hrstem, t_cg_v, A_dil_v * ed_raw_192)
        if abs(A_dil_v - 45.0) < 1e-9 and abs(A_mix_v - 0.20) < 1e-9 and abs(t_cg_v - 0.50) < 1e-9:
            r_p = r_h192_mat_025 if abs(bph_v - 0.25) < 1e-9 else r_h192_mat_005
        else:
            r_p = solve_2comp_gl(192, L_disl_hrstem, t=0.75, t_cg=t_cg_v, V_d=Vd_h192,
                                 V_g=A_dil_v * ed_raw_192, eps6_0=A_mix_v * e6_raw_192,
                                 g5_tilde=g5_v, beta_g=1.0, beta_dg=0.5, beta_ph=bph_v,
                                 kappa_g=1.0, delta_eps=2e-4, u_init=u_ws,
                                 gtol=1e-11, ftol=1e-15, maxiter=4000)
        blk_v = 2.0 * g5_v**2 * 0.25 / ((0.75 - t_cg_v) + (0.5 + bph_v) * 0.25)
        exc_v = r_p['dc66_dimless'] - blk_v
        dc_tot_v = (F_REF / 1e6) * r_p['dc66_dimless']
        dc_blk_v = (F_REF / 1e6) * blk_v
        dc_exc_v = (F_REF / 1e6) * exc_v
        return {
            'A_dil': A_dil_v, 'lambda_0': lam0_v, 'A_mix': A_mix_v, 't_cg': t_cg_v,
            'beta_ph': bph_v, 'g5_max_bulk': g5_v, 't_cg_loc_bare': tg_loc_v,
            'max_abs_trsb': r_p['max_abs_trsb'], 'mean_g2': r_p['mean_g2'],
            'dc66_tot_MPa': dc_tot_v, 'dc66_bulk_MPa': dc_blk_v, 'dc66_exc_MPa': dc_exc_v,
            'ratio_to_Benhabib': dc_exc_v / (DC66_BENHABIB / 1e6),
            'shortfall_Benhabib': (DC66_BENHABIB / 1e6) / dc_exc_v,
            'shortfall_Ghosh': (DC66_GHOSH / 1e6) / dc_exc_v,
        }, r_p['u_opt']

    disl_param_A_dil = []
    for Ad_v in [10.0, 25.0, A_dil_sub_tc, 45.0, 75.0, 100.0]:
        entry, _ = eval_disl_param(Ad_v, 0.20, 0.50, 0.25, u_ws=None)
        disl_param_A_dil.append(entry)
        print(f"  Scan A_dil={Ad_v:6.2f} (lam0={entry['lambda_0']:.2f}, tg_loc={entry['t_cg_loc_bare']:.3f}, bph=0.25): "
              f"max|I|={entry['max_abs_trsb']:.4f}, exc={entry['dc66_exc_MPa']:.4e} MPa")
    disl_param_A_dil_bph005 = []
    for Ad_v in [25.0, A_dil_sub_tc, 45.0]:
        entry, _ = eval_disl_param(Ad_v, 0.20, 0.50, 0.05, u_ws=None)
        disl_param_A_dil_bph005.append(entry)
        print(f"  Scan A_dil={Ad_v:6.2f} (lam0={entry['lambda_0']:.2f}, tg_loc={entry['t_cg_loc_bare']:.3f}, bph=0.05): "
              f"max|I|={entry['max_abs_trsb']:.4f}, exc={entry['dc66_exc_MPa']:.4e} MPa")

    disl_param_A_mix = []
    u_am = r_h192_mat_025['u_opt']
    for Am_v in [0.0, 0.02, 0.20, 1.0]:
        entry, u_am = eval_disl_param(45.0, Am_v, 0.50, 0.25, u_ws=u_am)
        disl_param_A_mix.append(entry)
        print(f"  Scan A_mix={Am_v:5.2f} (A_dil=45, t_cg=0.50, bph=0.25): "
              f"max|I|={entry['max_abs_trsb']:.4f}, exc={entry['dc66_exc_MPa']:.4e} MPa")

    disl_param_t_cg = []
    for tcg_v in [0.00, 0.25, 0.40, 0.50, 0.60, 0.70, 0.75]:
        entry, _ = eval_disl_param(45.0, 0.20, tcg_v, 0.25, u_ws=None)
        disl_param_t_cg.append(entry)
        print(f"  Scan t_cg={tcg_v:4.2f} (g5_max={entry['g5_max_bulk']:.3f}, bph=0.25): "
              f"max|I|={entry['max_abs_trsb']:.4f}, exc={entry['dc66_exc_MPa']:.4e} MPa")

    disl_param_corners = []
    for Ad_c, Am_c, tcg_c in [(75.0, 0.0, 0.60), (100.0, 0.0, 0.60)]:
        entry, _ = eval_disl_param(Ad_c, Am_c, tcg_c, 0.25, u_ws=None)
        disl_param_corners.append(entry)
        print(f"  Corner (A_dil={Ad_c:.0f}, A_mix={Am_c:.1f}, t_cg={tcg_c:.2f}, bph=0.25): "
              f"max|I|={entry['max_abs_trsb']:.4f}, exc={entry['dc66_exc_MPa']:.4e} MPa")

    # Fractional heat-capacity contribution of the dislocation halo at t=0.75 (beta_ph=0.05) vs bulk C_bulk
    disl_hrstem_heat_cap = []
    dt_hc = 2e-3
    for label_hc, Ad_hc in [("sub-Tc halo (t_cg^loc=0.97)", A_dil_sub_tc), ("baseline halo (A_dil=45)", 45.0)]:
        Vg_hc = Ad_hc * ed_raw_192
        fs_hc = []
        u_hc = None
        for tv_hc in [0.75 - dt_hc, 0.75, 0.75 + dt_hc]:
            r_hc = solve_2comp_gl(192, L_disl_hrstem, t=tv_hc, t_cg=0.50, V_d=Vd_h192, V_g=Vg_hc,
                                  eps6_0=0.20 * e6_raw_192, g5_tilde=0.0, beta_g=1.0, beta_dg=0.5,
                                  beta_ph=0.05, kappa_g=1.0, delta_eps=2e-4, u_init=u_hc,
                                  gtol=1e-12, ftol=1e-16, maxiter=4000)
            fs_hc.append(r_hc['f0'])
            u_hc = r_hc['u_opt']
        dC_halo_over_bulk = -(fs_hc[0] + fs_hc[2] - 2.0 * fs_hc[1]) / (dt_hc ** 2) - 1.0
        disl_hrstem_heat_cap.append({
            'label': label_hc, 'A_dil': Ad_hc, 'beta_ph': 0.05, 't': 0.75,
            'dC_halo_over_dC_bulk': dC_halo_over_bulk,
        })
        print(f"  Halo heat capacity ({label_hc}, bph=0.05, t=0.75): dC_halo/dC_bulk = {dC_halo_over_bulk*100:.2f}%")

    disl_hrstem_param_scan = {
        'A_dil_sub_tc_for_0p97': A_dil_sub_tc,
        'A_dil_scan_bph_0p25': disl_param_A_dil,
        'A_dil_scan_bph_0p05': disl_param_A_dil_bph005,
        'A_mix_scan_bph_0p25': disl_param_A_mix,
        't_cg_scan_bph_0p25': disl_param_t_cg,
        'corner_checks_bph_0p25': disl_param_corners,
        'heat_capacity_check_bph_0p05': disl_hrstem_heat_cap,
    }

    # Fourth: Point-defect-localized secondary component (Dilute -> Percolated Catch-22!)
    # At each spacing d_imp / xi_0 from 2.0 (percolated) to 12.0 (dilute), tune the local defect well
    # V_0(d_imp) so that the local/percolated g-wave onset temperature sits at t_cg^eff = 0.97 < 1.0
    # (just 3% = 43 mK below bulk d-wave T_c = 1.0 — maximally favorable for a c66 anomaly near Tc
    # while preserving bulk d_{x^2-y^2} as the leading transition at T_c = 1.0!).
    # Then evaluate at t = 0.90 (where genuine d+ig TRSB is active across ALL spacings!):
    #   (i) Exact Mattoni-permitted coupling g5_max such that |T_c(eps6=0.2%) - T_c(0)| <= 0.6 mK,
    #   (ii) Exact resulting macroscopic Delta c66_eff at g5_max (and excess above split bulk)!
    print("\n--- 2D Coupled GL: Point-defect-localized psi_g (Dilute -> Percolated Catch-22, t_cg^eff = 0.97 < T_c = 1.0) ---")

    r_d_pt = 0.5
    t_cg_pt = 0.50
    t_cg_target = 0.97  # 43 mK below Tc = 1.43 K (maximally optimistic within experimental transition width!)
    g5_pt = 2.0
    t_eval_pt = 0.90

    def eval_point_defect_case(d_imp, N_p, t_cg_tgt=t_cg_target, beta_ph_val=0.25, Vd_amp=0.0):
        coords = (np.arange(N_p) + 0.5) * (d_imp / N_p) - 0.5 * d_imp
        X, Y = np.meshgrid(coords, coords, indexing='ij')
        env_p = np.exp(-(X * X + Y * Y) / (2.0 * r_d_pt * r_d_pt))
        Vd_p = Vd_amp * env_p
        Z_p = np.zeros_like(env_p)
        # Primary d-wave transition temperature (1.0 for Vd_amp=0; depressed for pair-breaking Vd_amp>0)
        tc_d_eff = 1.0 if Vd_amp == 0.0 else single_comp_onset_T(N_p, d_imp, 1.0, Vd_p, kappa=1.0)
        # Keep the same relative split (tc_d - t_cg_eff) and evaluation offset (tc_d - t_eval)
        t_cg_eff_tgt = tc_d_eff - (1.0 - t_cg_tgt)
        t_eval_actual = tc_d_eff - (1.0 - t_eval_pt)
        # Bisect V_0 so bare g-onset = t_cg_eff_tgt (< tc_d_eff)
        lo_v, hi_v = 0.0, 12.0
        for _ in range(30):
            mv = 0.5 * (lo_v + hi_v)
            if single_comp_onset_T(N_p, d_imp, t_cg_pt, -mv * env_p, kappa=1.0) < t_cg_eff_tgt:
                lo_v = mv
            else:
                hi_v = mv
        V_0_tuned = 0.5 * (lo_v + hi_v)
        Vg_p = -V_0_tuned * env_p
        tc_0 = linearized_Tc_shift(N_p, d_imp, t_cg_pt, Vd_p, Vg_p, g5_pt, 0.0)
        lo_g, hi_g = 0.0, 100.0
        for _ in range(30):
            mid = 0.5 * (lo_g + hi_g)
            tc_m = linearized_Tc_shift(N_p, d_imp, t_cg_pt, Vd_p, Vg_p, mid, EPS6_MAX_MATTONI)
            if (tc_m - tc_0) * TC_GHOSH <= DT_MAX_MATTONI:
                lo_g = mid
            else:
                hi_g = mid
        g5_max_mattoni = lo_g
        r_p = solve_2comp_gl(N_p, d_imp, t=t_eval_actual, t_cg=t_cg_pt, V_d=Vd_p, V_g=Vg_p,
                             eps6_0=Z_p, g5_tilde=g5_pt, beta_g=1.0, beta_dg=0.5,
                             beta_ph=beta_ph_val, kappa_g=1.0, delta_eps=2e-4)
        # Exact continuous split-bulk (V_g=0) slope-break background at t_eval_actual (zero step at Tc!)
        if Vd_amp == 0.0:
            dc_bulk_dim_g5 = 2.0 * g5_pt**2 * (1.0 - t_eval_actual) / (
                (t_eval_actual - t_cg_pt) + (0.5 + beta_ph_val) * (1.0 - t_eval_actual)
            )
        else:
            r_blk = solve_2comp_gl(N_p, d_imp, t=t_eval_actual, t_cg=t_cg_pt, V_d=Vd_p, V_g=Z_p,
                                   eps6_0=Z_p, g5_tilde=g5_pt, beta_g=1.0, beta_dg=0.5,
                                   beta_ph=beta_ph_val, kappa_g=1.0, delta_eps=2e-4)
            dc_bulk_dim_g5 = r_blk['dc66_dimless']
        dc_exc_dim_g5 = r_p['dc66_dimless'] - dc_bulk_dim_g5

        scale_mat = (g5_max_mattoni / g5_pt) ** 2
        dc66_tot_MPa_g5 = F_REF * r_p['dc66_dimless'] / 1e6
        dc66_bulk_MPa_g5 = F_REF * dc_bulk_dim_g5 / 1e6
        dc66_exc_MPa_g5 = F_REF * dc_exc_dim_g5 / 1e6

        dc66_tot_max_Mat = dc66_tot_MPa_g5 * scale_mat
        dc66_bulk_max_Mat = dc66_bulk_MPa_g5 * scale_mat
        dc66_exc_max_Mat = dc66_exc_MPa_g5 * scale_mat

        def dTc_for_target(target_MPa, base_MPa):
            if base_MPa <= 0.0:
                return float('inf')
            g5_req = g5_pt * math.sqrt(target_MPa / base_MPa)
            return (linearized_Tc_shift(N_p, d_imp, t_cg_pt, Vd_p, Vg_p, g5_req, EPS6_MAX_MATTONI) - tc_0) * TC_GHOSH * 1e3

        return {
            'd_imp_xi0': d_imp, 'N': N_p, 't_cg_target': t_cg_tgt,
            'beta_ph': beta_ph_val, 'Vd_amp': Vd_amp,
            'V_0_tuned': V_0_tuned, 'tc_0': tc_0,
            'mean_d2': r_p['mean_d2'], 'mean_g2': r_p['mean_g2'],
            'mean_abs_trsb': r_p['mean_abs_trsb'], 'max_abs_trsb': r_p['max_abs_trsb'],
            'g5_max_Mattoni': g5_max_mattoni,
            'dc66_dimless_at_g5_2': r_p['dc66_dimless'],
            'dc66_dimless_bulk_at_g5_2': dc_bulk_dim_g5,
            'dc66_dimless_exc_at_g5_2': dc_exc_dim_g5,
            'dc66_MPa_max_Mattoni': dc66_tot_max_Mat,
            'dc66_bulk_MPa_max_Mattoni': dc66_bulk_max_Mat,
            'dc66_defect_exc_MPa_max_Mattoni': dc66_exc_max_Mat,
            'dTc_mK_required_for_Benhabib_tot': dTc_for_target(DC66_BENHABIB / 1e6, dc66_tot_MPa_g5),
            'dTc_mK_required_for_Ghosh_tot': dTc_for_target(DC66_GHOSH / 1e6, dc66_tot_MPa_g5),
            'dTc_mK_required_for_Benhabib_exc': dTc_for_target(DC66_BENHABIB / 1e6, dc66_exc_MPa_g5),
            'dTc_mK_required_for_Ghosh_exc': dTc_for_target(DC66_GHOSH / 1e6, dc66_exc_MPa_g5),
        }

    point_defect_table = []
    for d_imp, N_p in [(2.0, 32), (3.0, 48), (4.0, 48), (6.0, 64), (8.0, 64), (12.0, 96), (20.0, 128)]:
        row = eval_point_defect_case(d_imp, N_p)
        point_defect_table.append(row)
        print(f"  d_imp={d_imp:4.1f} xi0 (N={N_p:3d}, V0={row['V_0_tuned']:.2f}): <|g|^2>={row['mean_g2']:.4f}, "
              f"max|TRSB|={row['max_abs_trsb']:.4f}, g5_max(Mat)={row['g5_max_Mattoni']:5.2f} | "
              f"dc66_tot={row['dc66_MPa_max_Mattoni']:.5f}, bulk={row['dc66_bulk_MPa_max_Mattoni']:.5f}, "
              f"DEFECT_exc={row['dc66_defect_exc_MPa_max_Mattoni']:.5f} MPa | "
              f"dTc_req(exc): Benh={row['dTc_mK_required_for_Benhabib_exc']:.2f} mK, "
              f"Ghosh={row['dTc_mK_required_for_Ghosh_exc']:.1f} mK")

    # Point-defect temperature maximum scan (exact linear-response cusp at analytical t_2^eff = 0.9600
    # plus full nonlinear T-scan across representative spacings) — addresses temperature dependence of Catch-22!
    print("\nPoint-defect temperature-scan maximum (baseline V_d=0, t_cg^eff=0.97 -> analytical t_2^eff=0.9600):")
    pt_cusp_table = []
    t_cusp = (t_cg_target - (0.5 - 0.25)) / (1.0 - (0.5 - 0.25))  # exact 0.9600
    for row in point_defect_table:
        d_imp = row['d_imp_xi0']
        N_p = row['N']
        V_0_tuned = row['V_0_tuned']
        g5_max = row['g5_max_Mattoni']
        tc_0 = row['tc_0']
        coords = (np.arange(N_p) + 0.5) * (d_imp / N_p) - 0.5 * d_imp
        X, Y = np.meshgrid(coords, coords, indexing='ij')
        env_p = np.exp(-(X * X + Y * Y) / (2.0 * r_d_pt * r_d_pt))
        Vd_p = np.zeros_like(env_p)
        Vg_p = -V_0_tuned * env_p
        h = d_imp / N_p
        inv_h2 = 1.0 / (h * h)
        diag = (t_cusp - t_cg_pt + Vg_p) + 0.75 * (1.0 - t_cusp)
        def mv_cusp(v):
            a = v.reshape(N_p, N_p)
            lap = inv_h2 * (np.roll(a, -1, 0) + np.roll(a, 1, 0) + np.roll(a, -1, 1) + np.roll(a, 1, 1) - 4.0 * a)
            return (diag * a - lap).ravel()
        op_c = LinearOperator((N_p * N_p, N_p * N_p), matvec=mv_cusp, dtype=np.float64)
        u_c, _ = cg(op_c, np.ones(N_p * N_p), rtol=1e-12, maxiter=5000)
        dc_tot_dim = 2.0 * (g5_max ** 2) * (1.0 - t_cusp) * float(np.mean(u_c))
        dc_blk_dim = 2.0 * (g5_max ** 2) * (1.0 - t_cusp) / ((t_cusp - t_cg_pt) + 0.75 * (1.0 - t_cusp))
        tot_MPa = F_REF * dc_tot_dim / 1e6
        blk_MPa = F_REF * dc_blk_dim / 1e6
        exc_MPa = tot_MPa - blk_MPa
        def dTc_req_cusp(target_MPa, base_MPa):
            g5_req = g5_max * math.sqrt(target_MPa / base_MPa)
            return (linearized_Tc_shift(N_p, d_imp, t_cg_pt, Vd_p, Vg_p, g5_req, EPS6_MAX_MATTONI) - tc_0) * TC_GHOSH * 1e3
        pt_cusp_table.append({
            'd_imp_xi0': d_imp, 'N': N_p, 't_cusp': t_cusp, 'g5_max_Mattoni': g5_max,
            'dc66_MPa_max_Mattoni': tot_MPa, 'dc66_bulk_MPa_max_Mattoni': blk_MPa,
            'dc66_defect_exc_MPa_max_Mattoni': exc_MPa,
            'dTc_mK_required_for_Benhabib_tot': dTc_req_cusp(DC66_BENHABIB / 1e6, tot_MPa),
            'dTc_mK_required_for_Ghosh_tot': dTc_req_cusp(DC66_GHOSH / 1e6, tot_MPa),
            'dTc_mK_required_for_Benhabib_exc': dTc_req_cusp(DC66_BENHABIB / 1e6, exc_MPa),
            'dTc_mK_required_for_Ghosh_exc': dTc_req_cusp(DC66_GHOSH / 1e6, exc_MPa),
        })
        print(f"  Cusp t={t_cusp:.3f}, d_imp={d_imp:4.1f} xi0: tot={tot_MPa:.5f}, blk={blk_MPa:.5f}, "
              f"exc={exc_MPa:.5f} MPa | dTc_req(exc): Benh={pt_cusp_table[-1]['dTc_mK_required_for_Benhabib_exc']:.2f} mK, "
              f"Ghosh={pt_cusp_table[-1]['dTc_mK_required_for_Ghosh_exc']:.1f} mK")

    # Nonlinear temperature profile check (confirms cusp peak at t=0.958-0.960 across t in [0.80, 0.98])
    pt_T_profile = []
    for d_imp, N_p in [(2.0, 32), (6.0, 64), (12.0, 96)]:
        row_ref = [r for r in point_defect_table if abs(r['d_imp_xi0'] - d_imp) < 1e-9][0]
        coords = (np.arange(N_p) + 0.5) * (d_imp / N_p) - 0.5 * d_imp
        X, Y = np.meshgrid(coords, coords, indexing='ij')
        env_p = np.exp(-(X * X + Y * Y) / (2.0 * r_d_pt * r_d_pt))
        Vd_p = np.zeros_like(env_p)
        Vg_p = -row_ref['V_0_tuned'] * env_p
        Z_p = np.zeros_like(env_p)
        g5_max = row_ref['g5_max_Mattoni']
        scale_mat = (g5_max / g5_pt) ** 2
        t_entries = []
        for tv in [0.80, 0.90, 0.95, 0.958, 0.962, 0.98]:
            rp = solve_2comp_gl(N_p, d_imp, t=tv, t_cg=t_cg_pt, V_d=Vd_p, V_g=Vg_p,
                                eps6_0=Z_p, g5_tilde=g5_pt, beta_g=1.0, beta_dg=0.5,
                                beta_ph=0.25, kappa_g=1.0, delta_eps=2e-4)
            dc_blk = 2.0 * g5_pt**2 * (1.0 - tv) / ((tv - t_cg_pt) + 0.75 * (1.0 - tv))
            tot_m = F_REF * rp['dc66_dimless'] * scale_mat / 1e6
            blk_m = F_REF * dc_blk * scale_mat / 1e6
            t_entries.append({'t': tv, 'tot_MPa': tot_m, 'bulk_MPa': blk_m, 'exc_MPa': tot_m - blk_m, 'max_abs_trsb': rp['max_abs_trsb']})
        pt_T_profile.append({'d_imp_xi0': d_imp, 'N': N_p, 'profile': t_entries})

    # Pair-breaking core (Vd = +2.0, beta_ph = 0.25, relative split 0.03) crossover sweep across d_imp = 4..20 xi_0
    print("\nPair-breaking core (Vd=+2.0, beta_ph=0.25, split=0.03) dilute-to-dense crossover (t=tc_d-0.10 & near onset):")
    pt_pair_breaking_sweep = []
    for d_imp, N_p, off_peak in [(4.0, 48, 0.040), (6.0, 64, 0.038), (8.0, 64, 0.038), (12.0, 96, 0.036), (16.0, 96, 0.036), (20.0, 128, 0.036)]:
        r10 = eval_point_defect_case(d_imp, N_p, t_cg_tgt=0.97, beta_ph_val=0.25, Vd_amp=2.0)
        # Also evaluate near TRSB onset (t = tc_d - off_peak)
        coords = (np.arange(N_p) + 0.5) * (d_imp / N_p) - 0.5 * d_imp
        X, Y = np.meshgrid(coords, coords, indexing='ij')
        env_p = np.exp(-(X * X + Y * Y) / (2.0 * r_d_pt * r_d_pt))
        Vd_p = 2.0 * env_p
        Vg_p = -r10['V_0_tuned'] * env_p
        Z_p = np.zeros_like(env_p)
        tv_pk = r10['tc_0'] - off_peak
        rp_pk = solve_2comp_gl(N_p, d_imp, t=tv_pk, t_cg=t_cg_pt, V_d=Vd_p, V_g=Vg_p,
                               eps6_0=Z_p, g5_tilde=g5_pt, beta_g=1.0, beta_dg=0.5,
                               beta_ph=0.25, kappa_g=1.0, delta_eps=2e-4)
        rb_pk = solve_2comp_gl(N_p, d_imp, t=tv_pk, t_cg=t_cg_pt, V_d=Vd_p, V_g=Z_p,
                               eps6_0=Z_p, g5_tilde=g5_pt, beta_g=1.0, beta_dg=0.5,
                               beta_ph=0.25, kappa_g=1.0, delta_eps=2e-4)
        sc = (r10['g5_max_Mattoni'] / g5_pt) ** 2
        tot_pk = F_REF * rp_pk['dc66_dimless'] * sc / 1e6
        blk_pk = F_REF * rb_pk['dc66_dimless'] * sc / 1e6
        exc_pk = tot_pk - blk_pk
        g5_req_B = r10['g5_max_Mattoni'] * math.sqrt((DC66_BENHABIB / 1e6) / exc_pk)
        g5_req_G = r10['g5_max_Mattoni'] * math.sqrt((DC66_GHOSH / 1e6) / exc_pk)
        dTc_B_pk = (linearized_Tc_shift(N_p, d_imp, t_cg_pt, Vd_p, Vg_p, g5_req_B, EPS6_MAX_MATTONI) - r10['tc_0']) * TC_GHOSH * 1e3
        dTc_G_pk = (linearized_Tc_shift(N_p, d_imp, t_cg_pt, Vd_p, Vg_p, g5_req_G, EPS6_MAX_MATTONI) - r10['tc_0']) * TC_GHOSH * 1e3
        entry_pb = {
            'd_imp_xi0': d_imp, 'N': N_p, 'tc_d': r10['tc_0'], 'V_0_tuned': r10['V_0_tuned'],
            'g5_max_Mattoni': r10['g5_max_Mattoni'],
            'exc_MPa_at_off_0p10': r10['dc66_defect_exc_MPa_max_Mattoni'],
            'tot_MPa_at_off_0p10': r10['dc66_MPa_max_Mattoni'],
            'off_peak': off_peak, 't_peak': tv_pk,
            'tot_MPa_at_peak': tot_pk, 'bulk_MPa_at_peak': blk_pk, 'exc_MPa_at_peak': exc_pk,
            'dTc_mK_Benhabib_exc_peak': dTc_B_pk, 'dTc_mK_Ghosh_exc_peak': dTc_G_pk,
        }
        pt_pair_breaking_sweep.append(entry_pb)
        print(f"  Vd=+2, d_imp={d_imp:4.1f} (N={N_p:3d}, tc_d={r10['tc_0']:.4f}, g5_max={r10['g5_max_Mattoni']:.3f}): "
              f"exc(off=0.10)={r10['dc66_defect_exc_MPa_max_Mattoni']:.5f}, exc(off={off_peak:.3f})={exc_pk:.5f} MPa "
              f"| dTc_req(Benh)={dTc_B_pk:.2f} mK, (Ghosh)={dTc_G_pk:.1f} mK")

    # Point-defect grid convergence checks (running one refinement beyond relied-on grids!)
    print("\nPoint-defect grid convergence & parameter-sensitivity checks:")
    pt_grid_conv = []
    for d_c, N_c in [(2.0, 32), (2.0, 64), (12.0, 96), (12.0, 128)]:
        rc = eval_point_defect_case(d_c, N_c)
        pt_grid_conv.append(rc)
        print(f"  Grid conv d_imp={d_c:4.1f}, N={N_c:3d}: V0={rc['V_0_tuned']:.5f}, g5_max={rc['g5_max_Mattoni']:.5f}, "
              f"tot={rc['dc66_MPa_max_Mattoni']:.6f}, exc={rc['dc66_defect_exc_MPa_max_Mattoni']:.6f} MPa")

    # Parameter sensitivity at d_imp=4.0 xi_0 (beta_ph fine-tuning, closer t_cg=0.995, pair-breaking V_d=+2)
    pt_sensitivity = []
    for label, tc_tgt, bph, vda in [
        ("baseline (t_cg=0.97, beta_ph=0.25, Vd=0)", 0.97, 0.25, 0.0),
        ("fine-tuned phase stiffness (beta_ph=0.05)", 0.97, 0.05, 0.0),
        ("stronger phase stiffness (beta_ph=0.50)", 0.97, 0.50, 0.0),
        ("near-degenerate onset (t_cg=0.995)", 0.995, 0.25, 0.0),
        ("pair-breaking core (Vd=+2.0)", 0.97, 0.25, 2.0),
    ]:
        rs = eval_point_defect_case(4.0, 48, t_cg_tgt=tc_tgt, beta_ph_val=bph, Vd_amp=vda)
        rs['label'] = label
        pt_sensitivity.append(rs)
        print(f"  Sens ({label:44s}): g5_max={rs['g5_max_Mattoni']:.3f}, "
              f"tot={rs['dc66_MPa_max_Mattoni']:.5f}, exc={rs['dc66_defect_exc_MPa_max_Mattoni']:.5f} MPa")

    # Fine-tuned beta_ph=0.05 specific-heat jump dC2/dC1 check vs Jerzembeck <2% ECE bound
    print("\nFine-tuned beta_ph=0.05 specific-heat jump dC2/dC1 vs Jerzembeck <2% ECE bound:")
    pt_beta_ph_ece = []
    t2_005 = (t_cg_target - (0.5 - 0.05)) / (1.0 - (0.5 - 0.05))  # 0.94545
    for d_e, N_e, bg_e in [(4.0, 48, 1.0), (12.0, 96, 1.0), (4.0, 48, 30.0)]:
        row_ref = [r for r in point_defect_table if abs(r['d_imp_xi0'] - d_e) < 1e-9][0]
        coords = (np.arange(N_e) + 0.5) * (d_e / N_e) - 0.5 * d_e
        X, Y = np.meshgrid(coords, coords, indexing='ij')
        env_e = np.exp(-(X * X + Y * Y) / (2.0 * r_d_pt * r_d_pt))
        Vd_e = np.zeros_like(env_e)
        Vg_e = -row_ref['V_0_tuned'] * env_e
        Z_e = np.zeros_like(env_e)
        g5_max = row_ref['g5_max_Mattoni']
        dt_fd = 2e-3
        t_below = t2_005 - 0.015
        fs = [solve_2comp_gl(N_e, d_e, t=tc_fd, t_cg=t_cg_pt, V_d=Vd_e, V_g=Vg_e,
                             eps6_0=Z_e, g5_tilde=0.0, beta_g=bg_e, beta_dg=0.5,
                             beta_ph=0.05, kappa_g=1.0, delta_eps=2e-4)['f0']
              for tc_fd in [t_below - dt_fd, t_below, t_below + dt_fd]]
        dC2_dC1 = -(fs[0] + fs[2] - 2.0 * fs[1]) / (dt_fd ** 2) - 1.0
        r90 = solve_2comp_gl(N_e, d_e, t=0.90, t_cg=t_cg_pt, V_d=Vd_e, V_g=Vg_e,
                             eps6_0=Z_e, g5_tilde=g5_pt, beta_g=bg_e, beta_dg=0.5,
                             beta_ph=0.05, kappa_g=1.0, delta_eps=2e-4)
        dc_blk_90 = 2.0 * g5_pt**2 * 0.10 / ((0.90 - t_cg_pt) + 0.55 * 0.10)
        sc = (g5_max / g5_pt) ** 2
        exc_90 = F_REF * (r90['dc66_dimless'] - dc_blk_90) * sc / 1e6
        pt_beta_ph_ece.append({
            'd_imp_xi0': d_e, 'N': N_e, 'beta_g': bg_e, 'beta_ph': 0.05,
            't2_eff': t2_005, 'dC2_over_dC1': dC2_dC1,
            'dc66_defect_exc_MPa_t0p90': exc_90,
        })
        print(f"  beta_ph=0.05, d_imp={d_e:4.1f}, beta_g={bg_e:4.1f}: dC2/dC1={dC2_dC1*100:.2f}%, exc(t=0.90)={exc_90:.5f} MPa")

    out['mechanism_I2_coupled_d_g'] = {
        'homog_deg_chiral_rel_err': err_deg,
        'homog_split_checks': split_checks,
        'near_degeneracy_and_tightened_bounds': near_deg_table,
        'willa_dislocation_T_sweep': willa_T_sweep,
        'dislocation_grid_convergence': conv_2comp_N,
        'dislocation_delta_convergence': conv_2comp_delta,
        'dislocation_L_scaling': disl_L_scaling,
        'dislocation_hrstem_direct_solves': disl_hrstem_direct_solves,
        'dislocation_hrstem_Tc_shift_checks': disl_hrstem_Tc_shift_checks,
        'dislocation_hrstem_grid_convergence': disl_hrstem_grid_conv,
        'dislocation_hrstem_T_sweep': disl_hrstem_T_sweep,
        'dislocation_hrstem_param_scan': disl_hrstem_param_scan,
        'point_defect_catch22': point_defect_table,
        'point_defect_cusp_max': pt_cusp_table,
        'point_defect_T_profile': pt_T_profile,
        'point_defect_pair_breaking_sweep': pt_pair_breaking_sweep,
        'point_defect_grid_convergence': pt_grid_conv,
        'point_defect_sensitivity': pt_sensitivity,
        'point_defect_beta_ph_ece_check': pt_beta_ph_ece,
    }

    # -------------------------------------------------------------------------
    # PART 1C: GRANATO-LUCKE DISLOCATION ELECTRONIC-DRAG CHECK (NON-EQUILIBRIUM)
    # -------------------------------------------------------------------------
    print("\n--- PART 1C: Granato-Lucke vibrating-dislocation electronic-drag check ---")
    # Standard Granato-Lucke vibrating string model for shear modulus c_66:
    #   Delta c_66 / c_66 = -(Omega * Lambda_d * L_d^2 / pi^2) * [1 / (1 + (omega * tau_d)^2)]
    #   Q^-1 = (Omega * Lambda_d * L_d^2 / pi^2) * [omega * tau_d / (1 + (omega * tau_d)^2)]
    # where tau_d = B_drag * L_d^2 / (pi^2 * C_line), C_line ~ 0.5 * c_66 * b^2, Omega ~ 0.1-0.5 (orientation factor),
    # and in a metal at 1.5 K, electronic drag B_e ~ (n_e * p_F * b^2) / (10 * r_c) ~ 1e-5 - 1e-4 Pa*s!
    # Below Tc, B_e drops -> tau_d drops -> modulus SOFTENS if omega*tau_d ~ O(1),
    # OR if omega*tau_d << 1, the change is O((omega*tau_d)^2) << 1!
    C_line = 0.5 * C66_GHOSH * B_BURGERS**2  # ~ 4.9e-9 N
    B_e = 5.0e-5  # Pa*s typical metallic electronic dislocation drag at 1.5 K
    gl_checks = []
    for L_d_um in [0.1, 0.3, 1.0, 3.0]:
        L_d = L_d_um * 1e-6
        tau_d = B_e * L_d**2 / (np.pi**2 * C_line)
        # Max possible softening (Omega=0.2, Lambda_d = HR-STEM bound 1e11 m^-2):
        amp = 0.2 * RHO_DISL_MAX * L_d**2 / (np.pi**2)
        wt_rus = 2.0 * np.pi * 2.5e6 * tau_d
        wt_pe = 2.0 * np.pi * 169.0e6 * tau_d
        # Change when B_e drops by 50% just below Tc (or 100% max):
        dc_rus_max = amp * (1.0 - 1.0 / (1.0 + wt_rus**2))  # max softening as tau_d -> 0
        dc_pe_max = amp * (1.0 - 1.0 / (1.0 + wt_pe**2))
        gl_checks.append({
            'L_d_um': L_d_um, 'tau_d_ns': tau_d * 1e9,
            'amp_ppm': amp * 1e6,
            'wt_RUS_2p5MHz': wt_rus, 'wt_PE_169MHz': wt_pe,
            'dc_over_c_RUS_ppm': dc_rus_max * 1e6,
            'dc_over_c_PE_ppm': dc_pe_max * 1e6,
        })
        print(f"  L_d={L_d_um:4.1f} um: tau_d={tau_d*1e9:7.2f} ns, amp={amp*1e6:8.1f} ppm, "
              f"w*tau(2.5MHz)={wt_rus:.3e} -> dc/c={dc_rus_max*1e6:.3e} ppm; "
              f"w*tau(169MHz)={wt_pe:.3e} -> dc/c={dc_pe_max*1e6:.3e} ppm")
    out['mechanism_I3_granato_lucke'] = gl_checks

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gl_c66_results.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0_wall:.1f} s.")


if __name__ == '__main__':
    main()

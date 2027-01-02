#!/usr/bin/env python3
"""
PC-005786: Magnetic, Ballistic, and Ambient Contributions to Astrophysical Jet Collimation
===========================================================================================
Unified analytical + numerical framework establishing:
  1. Theorem 1 (Exact Ballistic Concavity Bound, Profile-Weighted Paraxial Wall-Impulse
     Bound, and Chebyshev Minimax Straight-Cone Curve Comparison): establishes the convex-flow
     slope bound, the radial-virial profile-weighted paraxial wall-impulse bound (with moment
     zeta_M in (0, 1]; zeta_M = 1/2 for uniform top-hat profiles such as B1/B2), and the exact
     Chebyshev equioscillation minimax straight-cone residual eps_min(U, k) comparing straight
     cones against published power-law fits (incorporating VLBI core-shift r_0 corrections and
     1-sigma k_1 uncertainty propagation).
  2. Theorem 2 (Exact Flat-Space Covariant Relativistic Radial Virial Identity & Paraxial
     Curvature Reduction): from exact flat-space covariant conservation
     (1/r) d_r(r T^{rr}) - T^{phi,phi}/r + d_z T^{zr} = 0 and the tilted-boundary normal
     stress identity T^{rr}(r_*) - r_*' T^{zr}(r_*) = p_th + (B_p^2 + B_phi^2 - E_perp^2)/(8*pi),
     toroidal magnetic and radial electric stresses cancel identically in T^{rr} + T^{phi,phi}.
     Exact flux-coordinate rewriting gives the r^3-weighted curvature integral plus the
     axial momentum-flux derivative -int r r' (d_z m)_psi dpsi, which reduces to
     K_z int r^3 M dr only in the leading-order paraxial, self-similar, z-independent
     momentum-flux limit (noting T^{zr}_EM = r'(E_r^2 - B_z^2)/(4*pi) != r' T^{zz}_EM in general).
     Corollary 2A provides a relativistic radial-virial formulation of the known external-
     confinement requirement (Spruit 2010, arXiv:0804.3096, Secs. 6 & 6.1; Jannaud et al.
     2026, arXiv:2603.27829), while Corollary 2B evaluates the net radiating-spine pressure
     drop across the return-current sheath in our examples (noting pressure is not radially
     monotonic and rises slightly near R_tot where B_phi, E_perp -> 0 and K_z > 0) and
     quantifies relativistic O(1/Gamma^2) electric pinch cancellation on interior flux surfaces.
  3. Converged Relativistic & Non-Relativistic MHD Transfield + Inertial Envelope Solvers
     (fixed-grid 4th-order RK4 across N_t = 64, 128, 256, 512 + longitudinal N_z = 36 vs 72),
     audited against Lyubarsky (2009), relativistic/non-relativistic hydro nozzles, exact
     a posteriori d_z m and self-similarity checks, and Theorem 2 radial Virial closure.
  4. Matched-Width, Matched-Power Relativistic AGN Twin Models (A1 Open Poynting MHD,
     A2 Current-Closed Spine-Sheath MHD, retuned B1 Hot Relativistic Hydro Fireball matching
     A1's Gamma(z) to <= 2.7% across 3.6 decades, Taub-Mathews trans-relativistic EOS check
     B1_TM, and B2 Cold Supersonic Hydro) plus radially balanced exact finite-Alfven-Mach
     rotating isothermal MHD/hydro equilibria on HH 212 YSO scales (Y1 Open MHD, Y2 Closed
     Spine-Sheath MHD, Y3 Isothermal Hydro; retaining exact Ferraro isorotation, angular-
     momentum conservation, centrifugal rotation rho*v_phi^2/r, and curvature + axial
     acceleration terms). Local Mach-angle ratios chi = u_z * theta_j / u_w are treated as
     local diagnostics rather than derived global characteristic criteria.
  5. Curve-level straight-cone comparison for 12 AGN broken power-law fits extracted from
     Kovalev et al. (2020, 1907.01485, Tables 2 & 4: 10 AGN + M87 break + 1H 0323+342),
     Asada & Nakamura (2012, 1110.1793: M87), Nokhrina et al. (2019, 1904.05665: M87),
     Okino et al. (2022, 2112.12233: 3C 273), Park et al. (2024, 2408.09069: NGC 315),
     and Lee et al. (2022, 2203.00961: HH 212 YSO).

Reproduction command:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 jet_collimation_diagnostics.py
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import json
import time
import math
import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# =============================================================================
# 1. THEOREM 1: EXACT BALLISTIC CONCAVITY & STRAIGHT-CONE CURVE-COMPARISON HORIZON
# =============================================================================

def ballistic_k_min(z_ratio, k_obs):
    """Exact Theorem 1 lower bound on k_eff(z_1) for any unconfined flow (R'' >= 0)
    spanning z_1/z_0 = z_ratio with R(z_1)/R(z_0) = z_ratio**k_obs."""
    R_ratio = z_ratio**k_obs
    return (1.0 - 1.0 / R_ratio) / (1.0 - 1.0 / z_ratio)


def minimax_straight_cone_error(z_ratio, k_obs):
    """
    Exact minimum relative L_infinity error eps_min(z_ratio, k_obs) of approximating
    f(u) = u^k on u in [1, z_ratio] by ANY non-crossing straight cone g(u) = c0 + c1*u
    with c0 >= 0, c1 >= 0 (R'' = 0).
    """
    U = float(z_ratio)
    k = float(k_obs)
    if k >= 1.0 or U <= 1.0:
        return 0.0
    a1 = (U**k - 1.0) / (U - 1.0)
    a0 = 1.0 - a1
    u_star = (k / (1.0 - k)) * (a0 / a1)
    h_min = a0 * (u_star**(-k)) + a1 * (u_star**(1.0 - k))
    return float((1.0 - h_min) / (1.0 + h_min))


def max_cone_curve_span(k_obs, eps_tol):
    """Exact maximum dynamic range (z_1/z_0)_max over which ANY straight cone R_0 + theta_0 z
    approximates R ~ z^k within relative curve tolerance +-eps_tol."""
    if k_obs >= 1.0:
        return float("inf")
    def f(logU):
        return minimax_straight_cone_error(np.exp(logU), k_obs) - eps_tol
    hi = 1.0
    while f(hi) < 0 and hi < 30.0:
        hi *= 2.0
    if f(hi) < 0:
        return float("inf")
    return float(np.exp(brentq(f, 1e-6, hi, xtol=1e-12)))


# =============================================================================
# 2. EXACT RELATIVISTIC MHD TRANSFIELD SOLVER (COSINE-CLUSTERED 4TH-ORDER RK4)
# =============================================================================

def eval_rel_mhd_algebraic(x2, p_EM, om, mu, sigma_0, gamma_in=1.5):
    """
    Exact cancellation-free dimensionless closure of Lyubarsky (2009, 0902.3357,
    Eqs. 26, 27, 29) in units x = Omega_0 r, s = Psi/Psi_0, B_p_tilde = B_p/(Omega_0^2 Psi_0),
    p_EM_tilde = p_EM/(Omega_0^2 Psi_0)^2, with Michel magnetization sigma_0 = Omega_0^2 Psi_0 / eta_0.
    """
    if p_EM <= 0.0 or x2 < 0.0:
        return None
    D_em = (om * om) * x2 + gamma_in * gamma_in
    sig_eff = sigma_0 * (om * om * x2) * math.sqrt(2.0 * p_EM / D_em)
    g = mu / (1.0 + sig_eff)
    Bp = math.sqrt(2.0 * p_EM) * g / math.sqrt(D_em)
    bme = (D_em / (g * g) - 1.0) * (Bp * Bp)
    if x2 > 1e-8:
        bme_over_x2 = bme / x2
    else:
        bme_over_x2 = ((om * om) / (gamma_in * gamma_in)) * (Bp * Bp)
    I_curr = om * x2 * Bp
    return g, Bp, bme, bme_over_x2, I_curr


def integrate_rel_mhd_cos_rk4(log_p_axis, R_end, curv_Kz=0.0, sigma_0=150.0, gamma_in=1.5,
                              sheath_mode="open", N_t=256):
    """
    Fixed-grid 4th-order Runge-Kutta integration in cosine-clustered log-radius coordinate
      u(tau) = 0.5 * u_max * (1 - cos(pi * tau)),   tau in [0, 1],   u_max = ln(1 + R_end^2),
    solving the leading-order paraxial transfield equation with x^3-weighted curvature term.
    """
    def invs(psi_val):
        s = min(max(psi_val, 0.0), 1.0)
        if sheath_mode == "open":
            return 1.0, gamma_in + 2.0 * sigma_0 * s
        om = (1.0 - s * s)**2
        return om, gamma_in + 2.0 * sigma_0 * s * (om * om)

    u_max = math.log(1.0 + R_end * R_end)
    t_grid = np.linspace(0.0, 1.0, N_t + 1)
    dt = t_grid[1] - t_grid[0]

    psi_arr = np.empty(N_t + 1)
    lp_arr = np.empty(N_t + 1)
    psi_arr[0] = 0.0
    lp_arr[0] = log_p_axis

    def deriv(tau, psi_v, lp_v):
        if lp_v < -600.0 or lp_v > 600.0:
            return None
        u = 0.5 * u_max * (1.0 - math.cos(math.pi * tau))
        du_dt = 0.5 * math.pi * u_max * math.sin(math.pi * tau)
        eu = math.exp(u)
        x2 = max(eu - 1.0, 0.0)
        p_em = math.exp(lp_v)
        om, mu = invs(psi_v)
        st = eval_rel_mhd_algebraic(x2, p_em, om, mu, sigma_0, gamma_in)
        if st is None:
            return None
        g, Bp, _, bme_over_x2, _ = st
        beta_p = math.sqrt(max(1.0 - 1.0 / (g * g), 1e-12))
        dpsi = 0.5 * eu * Bp * du_dt
        dlp = (-0.5 * eu * (bme_over_x2 / p_em)
               + 0.5 * eu * curv_Kz * (mu / sigma_0) * beta_p * (Bp / p_em)) * du_dt
        return dpsi, dlp

    psi_v, lp_v = 0.0, log_p_axis
    for i in range(N_t):
        tau = t_grid[i]
        k1 = deriv(tau, psi_v, lp_v)
        if k1 is None: return None
        k2 = deriv(tau + 0.5 * dt, psi_v + 0.5 * dt * k1[0], lp_v + 0.5 * dt * k1[1])
        if k2 is None: return None
        k3 = deriv(tau + 0.5 * dt, psi_v + 0.5 * dt * k2[0], lp_v + 0.5 * dt * k2[1])
        if k3 is None: return None
        k4 = deriv(tau + dt, psi_v + dt * k3[0], lp_v + dt * k3[1])
        if k4 is None: return None
        psi_v = psi_v + (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
        lp_v = lp_v + (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
        if psi_v < -1e-9 or psi_v > 1e6 or lp_v < -600.0 or lp_v > 600.0:
            return None
        psi_arr[i + 1] = psi_v
        lp_arr[i + 1] = lp_v

    u_grid = 0.5 * u_max * (1.0 - np.cos(math.pi * t_grid))
    du_dt_arr = 0.5 * math.pi * u_max * np.sin(math.pi * t_grid)
    return t_grid, u_grid, du_dt_arr, psi_arr, lp_arr


def integrate_rel_mhd_sheath_s_rk4(x2_start, lp_start, s_rad, curv_Kz=0.0,
                                   sigma_0=600.0, gamma_in=1.5, N_t=256):
    """
    Fixed-grid 4th-order RK4 integration of the current-closed relativistic return sheath
    in cosine-clustered flux coordinate s(tau) = s_rad + 0.5*(1 - s_rad)*(1 - cos(pi*tau)),
    tau in [0, 1], landing directly on s = 1 (I(R_tot) = 0) with O(N_t^-4) accuracy.
    """
    def invs(s_val):
        s = min(max(s_val, 0.0), 1.0)
        om = (1.0 - s * s)**2
        return om, gamma_in + 2.0 * sigma_0 * s * (om * om)

    t_grid = np.linspace(0.0, 1.0, N_t + 1)
    dt = t_grid[1] - t_grid[0]
    x2_arr = np.empty(N_t + 1)
    lp_arr = np.empty(N_t + 1)
    x2_arr[0] = x2_start
    lp_arr[0] = lp_start

    def deriv(tau, x2_v, lp_v):
        if lp_v < -600.0 or lp_v > 600.0 or x2_v <= 0.0:
            return None
        s_v = s_rad + 0.5 * (1.0 - s_rad) * (1.0 - math.cos(math.pi * tau))
        ds_dt = 0.5 * math.pi * (1.0 - s_rad) * math.sin(math.pi * tau)
        p_em = math.exp(lp_v)
        om, mu = invs(s_v)
        st = eval_rel_mhd_algebraic(x2_v, p_em, om, mu, sigma_0, gamma_in)
        if st is None:
            return None
        g, Bp, _, bme_over_x2, _ = st
        beta_p = math.sqrt(max(1.0 - 1.0 / (g * g), 1e-12))
        dx2 = (2.0 / Bp) * ds_dt
        dlp = (1.0 / p_em) * (-bme_over_x2 / Bp + curv_Kz * (mu / sigma_0) * beta_p) * ds_dt
        return dx2, dlp

    x2_v, lp_v = x2_start, lp_start
    for i in range(N_t):
        tau = t_grid[i]
        k1 = deriv(tau, x2_v, lp_v)
        if k1 is None: return None
        k2 = deriv(tau + 0.5 * dt, x2_v + 0.5 * dt * k1[0], lp_v + 0.5 * dt * k1[1])
        if k2 is None: return None
        k3 = deriv(tau + 0.5 * dt, x2_v + 0.5 * dt * k2[0], lp_v + 0.5 * dt * k2[1])
        if k3 is None: return None
        k4 = deriv(tau + dt, x2_v + dt * k3[0], lp_v + dt * k3[1])
        if k4 is None: return None
        x2_v = x2_v + (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
        lp_v = lp_v + (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
        if x2_v <= 0.0 or lp_v < -600.0 or lp_v > 600.0:
            return None
        x2_arr[i + 1] = x2_v
        lp_arr[i + 1] = lp_v

    s_grid = s_rad + 0.5 * (1.0 - s_rad) * (1.0 - np.cos(math.pi * t_grid))
    ds_dt_arr = 0.5 * math.pi * (1.0 - s_rad) * np.sin(math.pi * t_grid)
    return t_grid, s_grid, ds_dt_arr, x2_arr, lp_arr


def solve_rel_mhd_slice(R_target, curv_Kz=0.0, sigma_0=150.0, gamma_in=1.5,
                        sheath_mode="open", s_rad=0.30, N_t=256, return_profile=False):
    """
    Shoot on log(p_axis) so psi(R_target) == 1.0 (open) or s_rad (closed).
    For current-closed sheaths, integrate the return sheath directly in cosine-clustered
    flux coordinate s in [s_rad, 1] so I(R_tot) == 0 identically with O(N_t^-4) closure.
    """
    psi_match = 1.0 if sheath_mode == "open" else s_rad

    def psi_err(log_pa):
        out = integrate_rel_mhd_cos_rk4(log_pa, R_target, curv_Kz, sigma_0, gamma_in, sheath_mode, N_t=N_t)
        if out is None:
            return None
        return out[3][-1] - psi_match

    lps = np.linspace(-50.0, 16.0, 67)
    prev_lp, prev_e = None, None
    bracket = None
    for lp in lps:
        ev = psi_err(lp)
        if ev is not None:
            if prev_e is not None and prev_e * ev <= 0.0:
                bracket = (prev_lp, lp)
                break
            prev_lp, prev_e = lp, ev
    if bracket is None:
        return None

    lp_sol = brentq(lambda lp: psi_err(lp), bracket[0], bracket[1], xtol=1e-12, rtol=1e-12)
    t1, u1, du1, psi1, lp1 = integrate_rel_mhd_cos_rk4(
        lp_sol, R_target, curv_Kz, sigma_0, gamma_in, sheath_mode, N_t=N_t)

    def invs(psi_val):
        s = min(max(psi_val, 0.0), 1.0)
        if sheath_mode == "open":
            return 1.0, gamma_in + 2.0 * sigma_0 * s
        om = (1.0 - s * s)**2
        return om, gamma_in + 2.0 * sigma_0 * s * (om * om)

    def simpson_t(tg, y):
        h = tg[1] - tg[0]
        return (h / 3.0) * (y[0] + y[-1] + 4.0 * np.sum(y[1:-1:2]) + 2.0 * np.sum(y[2:-2:2]))

    x2_1 = np.maximum(np.exp(u1) - 1.0, 0.0)
    p_1 = np.exp(lp1)
    g1 = np.empty_like(u1); Bp1 = np.empty_like(u1); bme1 = np.empty_like(u1)
    I1 = np.empty_like(u1); mu1 = np.empty_like(u1); bp1 = np.empty_like(u1)
    for k in range(len(u1)):
        om, mu = invs(psi1[k])
        g, Bp, bme, _, Ic = eval_rel_mhd_algebraic(x2_1[k], p_1[k], om, mu, sigma_0, gamma_in)
        g1[k] = g; Bp1[k] = Bp; bme1[k] = bme; I1[k] = Ic; mu1[k] = mu
        bp1[k] = math.sqrt(max(1.0 - 1.0 / (g * g), 1e-12))

    dpsi1 = 0.5 * np.exp(u1) * Bp1 * du1
    rhs_vir = simpson_t(t1, Bp1 * dpsi1) + curv_Kz * simpson_t(t1, x2_1 * (mu1 / sigma_0) * bp1 * dpsi1)
    P_jet = 2.0 * math.pi * simpson_t(t1, (mu1 / sigma_0) * dpsi1)
    P_kin = 2.0 * math.pi * simpson_t(t1, (g1 / sigma_0) * dpsi1)
    Gamma_rad = float(simpson_t(t1, g1 * dpsi1) / psi_match)

    R_rad = float(R_target)
    p_rad_edge = float(p_1[-1])
    I_rad = float(I1[-1])

    if sheath_mode == "open":
        R_tot = R_rad
        p_ext = p_rad_edge
        p_sheath_min = p_rad_edge
        s_at_p_sheath_min = 1.0
        p_sheath_max = p_rad_edge
        s_at_p_sheath_max = 1.0
        I_edge = float(I1[-1])
        Gamma_max = float(np.max(g1))
        k_peakI = int(np.argmax(I1))
        om_p, _ = invs(psi1[k_peakI])
        X2_p = (om_p**2) * x2_1[k_peakI]
        E2_p = X2_p * (Bp1[k_peakI]**2)
        Bphi2_p = E2_p + bme1[k_peakI]
        s_prof, x_prof, m_prof = psi1, np.sqrt(x2_1), (mu1 / sigma_0) * bp1
    else:
        t2, s2, ds2, x2_2, lp2 = integrate_rel_mhd_sheath_s_rk4(
            R_target * R_target, lp1[-1], s_rad, curv_Kz, sigma_0, gamma_in, N_t=N_t)
        p_2 = np.exp(lp2)
        g2 = np.empty_like(s2); Bp2 = np.empty_like(s2); bme2 = np.empty_like(s2)
        I2 = np.empty_like(s2); mu2 = np.empty_like(s2); bp2 = np.empty_like(s2)
        for k in range(len(s2)):
            om, mu = invs(s2[k])
            g, Bp, bme, _, Ic = eval_rel_mhd_algebraic(x2_2[k], p_2[k], om, mu, sigma_0, gamma_in)
            g2[k] = g; Bp2[k] = Bp; bme2[k] = bme; I2[k] = Ic; mu2[k] = mu
            bp2[k] = math.sqrt(max(1.0 - 1.0 / (g * g), 1e-12))
        rhs_vir += simpson_t(t2, Bp2 * ds2) + curv_Kz * simpson_t(t2, x2_2 * (mu2 / sigma_0) * bp2 * ds2)
        P_jet += 2.0 * math.pi * simpson_t(t2, (mu2 / sigma_0) * ds2)
        P_kin += 2.0 * math.pi * simpson_t(t2, (g2 / sigma_0) * ds2)
        R_tot = float(math.sqrt(x2_2[-1]))
        p_ext = float(p_2[-1])
        idx_min_sh = int(np.argmin(p_2))
        p_sheath_min = float(p_2[idx_min_sh])
        s_at_p_sheath_min = float(s2[idx_min_sh])
        idx_max_sh = int(np.argmax(p_2))
        p_sheath_max = float(p_2[idx_max_sh])
        s_at_p_sheath_max = float(s2[idx_max_sh])
        I_edge = float(I2[-1])
        Gamma_max = float(max(np.max(g1), np.max(g2)))
        I_all = np.concatenate([I1[:-1], I2])
        s_all = np.concatenate([psi1[:-1], s2])
        x2_all = np.concatenate([x2_1[:-1], x2_2])
        Bp_all = np.concatenate([Bp1[:-1], Bp2])
        bme_all = np.concatenate([bme1[:-1], bme2])
        k_peakI = int(np.argmax(I_all))
        om_p, _ = invs(s_all[k_peakI])
        X2_p = (om_p**2) * x2_all[k_peakI]
        E2_p = X2_p * (Bp_all[k_peakI]**2)
        Bphi2_p = E2_p + bme_all[k_peakI]
        s_prof = s_all
        x_prof = np.sqrt(x2_all)
        m_prof = np.concatenate([(mu1[:-1] / sigma_0) * bp1[:-1], (mu2 / sigma_0) * bp2])

    lhs_vir = (R_tot * R_tot) * p_ext
    vir_err = abs(lhs_vir - rhs_vir) / max(abs(rhs_vir), 1e-30)
    P_poynt = P_jet - P_kin
    sigma_avg = P_poynt / max(P_kin, 1e-30)
    Pi_ext_obs = math.pi * (R_rad**2) * p_ext / P_jet
    Pi_ext_tot = math.pi * (R_tot**2) * p_ext / P_jet
    Gamma_avg = float(sigma_0 * P_kin / (2.0 * math.pi))
    elec_cancel_frac = E2_p / max(Bphi2_p, 1e-30)

    out_dict = {
        "R_rad": R_rad, "R_tot": R_tot, "sheath_ratio": R_tot / R_rad,
        "p_ext": p_ext, "p_axis": float(p_1[0]), "p_rad_edge": p_rad_edge,
        "p_sheath_min": p_sheath_min,
        "s_at_p_sheath_min": s_at_p_sheath_min,
        "p_ext_over_p_sheath_min": float(p_ext / max(p_sheath_min, 1e-300)),
        "p_sheath_max": p_sheath_max,
        "s_at_p_sheath_max": s_at_p_sheath_max,
        "p_sheath_max_over_p_rad": float(p_sheath_max / max(p_rad_edge, 1e-300)),
        "p_core_leverage": float(p_1[0] / p_ext),
        "p_rad_leverage": float(p_rad_edge / p_ext),
        "Gamma_avg": Gamma_avg,
        "Gamma_rad": Gamma_rad,
        "Gamma_max": Gamma_max,
        "sigma_avg": float(sigma_avg),
        "P_jet": float(P_jet),
        "Pi_ext_obs": float(Pi_ext_obs),
        "Pi_ext_tot": float(Pi_ext_tot),
        "I_rad_over_sqrtP": float(I_rad / math.sqrt(P_jet)),
        "I_edge": I_edge,
        "elec_cancel_frac": float(elec_cancel_frac),
        "vir_err": float(vir_err),
    }
    if return_profile:
        return out_dict, s_prof, x_prof, m_prof
    return out_dict


# =============================================================================
# 3. RELATIVISTIC HYDRODYNAMIC TWIN SOLVERS (CONSTANT-GAMMA & TAUB-MATHEWS EOS)
# =============================================================================

def solve_rel_hydro_twin(R_arr, Kz_arr, P_jet_target, gamma_ad=4.0/3.0,
                         h0=26.204, Gamma0=4.029, R0=None):
    """
    Steady axisymmetric unmagnetized (sigma=0) relativistic adiabatic hydrodynamic
    nozzle (constant gamma_ad) with r^3-weighted leading-order paraxial curvature inertia.
    """
    mu_h = h0 * Gamma0
    Mdot = P_jet_target / mu_h
    R_ref = float(R_arr[0]) if R0 is None else float(R0)
    u0 = math.sqrt(Gamma0**2 - 1.0)
    rho0 = Mdot / (math.pi * (R_ref**2) * u0)
    g_fac = gamma_ad / (gamma_ad - 1.0)
    p0 = (h0 - 1.0) * rho0 / g_fac
    K_s = p0 / (rho0**gamma_ad)

    out_list = []
    for R_v, Kz_v in zip(R_arr, Kz_arr):
        def f_bern(log_rho):
            rho = math.exp(log_rho)
            uz = Mdot / (math.pi * (R_v**2) * rho)
            G = math.sqrt(1.0 + uz * uz)
            h = 1.0 + g_fac * K_s * (rho**(gamma_ad - 1.0))
            return h * G - mu_h

        u_max = math.sqrt(mu_h**2 - 1.0)
        rho_min = Mdot / (math.pi * (R_v**2) * u_max)
        lr_lo = math.log(rho_min) + 1e-12
        opt = minimize_scalar(f_bern, bounds=(lr_lo, lr_lo + 14.0), method="bounded")
        lr_min_pt = opt.x
        if f_bern(lr_min_pt) > 1e-10:
            lr_sol = lr_min_pt
        else:
            lr_sol = brentq(f_bern, lr_lo, lr_min_pt, xtol=1e-12, rtol=1e-12)

        rho = math.exp(lr_sol)
        uz = Mdot / (math.pi * (R_v**2) * rho)
        G = math.sqrt(1.0 + uz * uz)
        h = 1.0 + g_fac * K_s * (rho**(gamma_ad - 1.0))
        p_th = K_s * (rho**gamma_ad)
        w = h * rho
        p_curv = 0.25 * w * (uz**2) * (R_v**2) * Kz_v
        p_ext = p_th + p_curv
        cs2 = gamma_ad * p_th / max(w, 1e-30)
        cs = math.sqrt(max(cs2, 0.0))
        us = cs / math.sqrt(max(1.0 - cs2, 1e-12))
        Pi_ext = math.pi * (R_v**2) * p_ext / P_jet_target
        out_list.append({
            "R": float(R_v), "Gamma": float(G), "u_z": float(uz), "h": float(h),
            "p_th": float(p_th), "p_curv": float(p_curv), "p_ext": float(p_ext),
            "Pi_ext": float(Pi_ext), "cs": float(cs), "us": float(us),
            "curv_frac": float(p_curv / max(p_ext, 1e-30))
        })
    return out_list


def tm_eos_props(Theta):
    """Exact Taub-Mathews (Mignone & McKinney 2007) trans-relativistic ideal-gas EOS:
      h(Theta) = 2.5*Theta + sqrt(2.25*Theta^2 + 1),  Theta = p_th / rho,
      exact isentrope rho ~ (Theta * (1.5*Theta + sqrt(2.25*Theta^2 + 1)))^(3/2),
      smoothly transitioning from gamma_eff = 4/3 (Theta >> 1) to 5/3 (Theta << 1)."""
    sq = math.sqrt(2.25 * Theta * Theta + 1.0)
    h = 2.5 * Theta + sq
    dh_dT = 2.5 + 2.25 * Theta / sq
    rho_fac = (Theta * (1.5 * Theta + sq))**1.5
    cs2 = (Theta / h) * dh_dT / (dh_dT - 1.0)
    return h, rho_fac, cs2


def solve_tm_hydro_twin(R_arr, Kz_arr, P_jet_target, Theta0, Gamma0):
    """Trans-relativistic Taub-Mathews EOS sensitivity check for Hot Hydro B1."""
    h0, rf0, _ = tm_eos_props(Theta0)
    mu_h = h0 * Gamma0
    Mdot = P_jet_target / mu_h
    u0 = math.sqrt(Gamma0**2 - 1.0)
    rho0 = Mdot / (math.pi * (R_arr[0]**2) * u0)
    K_tm = rho0 / rf0
    out_list = []
    for Rv, Kzv in zip(R_arr, Kz_arr):
        def f_bern(logT):
            Th = math.exp(logT)
            h, rf, _ = tm_eos_props(Th)
            rho = K_tm * rf
            uz = Mdot / (math.pi * Rv * Rv * rho)
            return h * math.sqrt(1.0 + uz * uz) - mu_h
        opt = minimize_scalar(f_bern, bounds=(-12.0, 12.0), method="bounded")
        lT_hi = opt.x
        if f_bern(lT_hi) > 1e-9:
            lT_sol = lT_hi
        else:
            lT_lo = lT_hi - 0.5
            while f_bern(lT_lo) < 0.0 and lT_lo > -30.0:
                lT_lo -= 0.5
            lT_sol = brentq(f_bern, lT_lo, lT_hi, xtol=1e-12, rtol=1e-12)
        Th = math.exp(lT_sol)
        h, rf, cs2 = tm_eos_props(Th)
        rho = K_tm * rf
        uz = Mdot / (math.pi * Rv * Rv * rho)
        G = math.sqrt(1.0 + uz * uz)
        p_th = rho * Th
        p_curv = 0.25 * h * rho * uz * uz * Rv * Rv * Kzv
        p_ext = p_th + p_curv
        cs = math.sqrt(max(cs2, 0.0))
        us = cs / math.sqrt(max(1.0 - cs2, 1e-12))
        out_list.append({
            "R": float(Rv), "Gamma": float(G), "u_z": float(uz), "h": float(h),
            "Theta": float(Th), "p_th": float(p_th), "p_curv": float(p_curv),
            "p_ext": float(p_ext), "Pi_ext": float(math.pi * Rv * Rv * p_ext / P_jet_target),
            "cs": float(cs), "us": float(us),
        })
    return out_list


def eval_warm_mhd_algebraic(x2, p_tot, om, mu, sigma_0, k_th, gamma_in=1.5):
    """
    Exact cancellation-free dimensionless warm relativistic ideal-MHD closure (gamma_ad = 4/3)
    interpolating continuously between Cold Poynting MHD (k_th = 0) and Hot Relativistic Hydro:
      q = B_p / g,  p_EM = 0.5*D_em*q^2,  h = 1 + k_th*q^(1/3),  p_th = (k_th/(4*sigma_0))*q^(4/3),
      p_tot = p_th + p_EM,  g = mu / (h + sigma_0 * om^2 * x^2 * q).
    """
    if p_tot <= 0.0 or x2 < 0.0:
        return None
    D_em = (om * om) * x2 + gamma_in * gamma_in
    a_th = k_th / (4.0 * sigma_0)
    a_em = 0.5 * D_em
    if a_th <= 0.0:
        q = math.sqrt(p_tot / a_em)
    else:
        y_hi = min((p_tot / a_th)**0.25, (p_tot / a_em)**(1.0 / 6.0))
        y = 0.9 * y_hi
        lo, hi = 0.0, 1.0001 * y_hi
        for _ in range(25):
            y2 = y * y; y4 = y2 * y2; y6 = y4 * y2
            f = a_th * y4 + a_em * y6 - p_tot
            if abs(f) <= 1e-14 * p_tot:
                break
            if f < 0.0: lo = y
            else: hi = y
            df = 4.0 * a_th * (y2 * y) + 6.0 * a_em * (y4 * y)
            yn = y - f / df
            y = 0.5 * (lo + hi) if (yn <= lo or yn >= hi) else yn
        q = y * y * y
    h = 1.0 + k_th * (q**(1.0 / 3.0))
    g = mu / (h + sigma_0 * (om * om * x2) * q)
    Bp = q * g
    p_th = a_th * (q**(4.0 / 3.0))
    bme = (D_em / (g * g) - 1.0) * (Bp * Bp)
    bme_x2 = (bme / x2) if x2 > 1e-8 else ((om * om) / (gamma_in * gamma_in)) * (Bp * Bp)
    I_curr = om * x2 * Bp
    return g, h, Bp, p_th, bme, bme_x2, I_curr


def solve_warm_mhd_slice(R_target, curv_Kz, sigma_0, k_th, mu_in=1.5, N_t=128):
    """Open warm relativistic MHD slice with exact warm radial Virial check."""
    def invs(s):
        sc = min(max(s, 0.0), 1.0)
        return 1.0, mu_in + 2.0 * sigma_0 * sc

    u_max = math.log(1.0 + R_target * R_target)
    tg = np.linspace(0.0, 1.0, N_t + 1); dt = tg[1] - tg[0]

    def integrate(lp_ax):
        sa = np.empty(N_t + 1); lpa = np.empty(N_t + 1)
        sa[0] = 0.0; lpa[0] = lp_ax

        def deriv(tau, sv, lpv):
            if lpv < -600.0 or lpv > 600.0: return None
            u = 0.5 * u_max * (1.0 - math.cos(math.pi * tau))
            du = 0.5 * math.pi * u_max * math.sin(math.pi * tau)
            eu = math.exp(u); x2 = max(eu - 1.0, 0.0); pv = math.exp(lpv)
            om, mu = invs(sv)
            st = eval_warm_mhd_algebraic(x2, pv, om, mu, sigma_0, k_th, 1.5)
            if st is None: return None
            g, _, Bp, _, _, bme_x2, _ = st
            bp = math.sqrt(max(1.0 - 1.0 / (g * g), 1e-12))
            return 0.5 * eu * Bp * du, (-0.5 * eu * (bme_x2 / pv) + 0.5 * eu * curv_Kz * (mu / sigma_0) * bp * (Bp / pv)) * du

        sv, lpv = 0.0, lp_ax
        for i in range(N_t):
            tau = tg[i]
            k1 = deriv(tau, sv, lpv)
            if k1 is None: return None
            k2 = deriv(tau + 0.5 * dt, sv + 0.5 * dt * k1[0], lpv + 0.5 * dt * k1[1])
            if k2 is None: return None
            k3 = deriv(tau + 0.5 * dt, sv + 0.5 * dt * k2[0], lpv + 0.5 * dt * k2[1])
            if k3 is None: return None
            k4 = deriv(tau + dt, sv + dt * k3[0], lpv + dt * k3[1])
            if k4 is None: return None
            sv += (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
            lpv += (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
            if sv < -1e-9 or sv > 1e6 or lpv < -600.0 or lpv > 600.0: return None
            sa[i + 1] = sv; lpa[i + 1] = lpv
        ug = 0.5 * u_max * (1.0 - np.cos(math.pi * tg))
        dug = 0.5 * math.pi * u_max * np.sin(math.pi * tg)
        return ug, dug, sa, lpa

    def err(lp):
        out = integrate(lp)
        return None if out is None else out[2][-1] - 1.0

    lps = np.linspace(-50.0, 20.0, 71)
    prev_lp, prev_e, br = None, None, None
    for lp in lps:
        ev = err(lp)
        if ev is not None:
            if prev_e is not None and prev_e * ev <= 0.0:
                br = (prev_lp, lp); break
            prev_lp, prev_e = lp, ev
    lp_sol = brentq(err, br[0], br[1], xtol=1e-12, rtol=1e-12)
    ug, dug, sa, lpa = integrate(lp_sol)

    def simp(y):
        h_s = tg[1] - tg[0]
        return (h_s / 3.0) * (y[0] + y[-1] + 4.0 * np.sum(y[1:-1:2]) + 2.0 * np.sum(y[2:-2:2]))

    x2a = np.maximum(np.exp(ug) - 1.0, 0.0); pa = np.exp(lpa)
    gs = np.empty_like(ug); hs = np.empty_like(ug); Bps = np.empty_like(ug)
    pths = np.empty_like(ug); Is = np.empty_like(ug); mus = np.empty_like(ug); bps = np.empty_like(ug)
    for k in range(len(ug)):
        om, mu = invs(sa[k])
        g, h, Bp, pth, _, _, Ic = eval_warm_mhd_algebraic(x2a[k], pa[k], om, mu, sigma_0, k_th, 1.5)
        gs[k] = g; hs[k] = h; Bps[k] = Bp; pths[k] = pth; Is[k] = Ic; mus[k] = mu
        bps[k] = math.sqrt(max(1.0 - 1.0 / (g * g), 1e-12))

    dpsi = 0.5 * np.exp(ug) * Bps * dug
    lhs = (R_target**2) * pa[-1]
    rhs = simp((2.0 * pths / Bps + Bps) * dpsi) + curv_Kz * simp(x2a * (mus / sigma_0) * bps * dpsi)
    vir_err = abs(lhs - rhs) / max(abs(rhs), 1e-30)

    P_jet = 2.0 * math.pi * simp((mus / sigma_0) * dpsi)
    P_hd = 2.0 * math.pi * simp((hs * gs / sigma_0) * dpsi)
    P_kin = 2.0 * math.pi * simp((gs / sigma_0) * dpsi)
    P_poynt = P_jet - P_hd
    f_P = P_poynt / P_jet
    sigma_h = P_poynt / max(P_hd, 1e-30)
    h_avg = P_hd / max(P_kin, 1e-30)
    G_avg = float(simp(gs * dpsi))
    cs2_avg = (4.0 / 3.0) * max(h_avg - 1.0, 0.0) / (4.0 * h_avg)
    ufm2 = (cs2_avg + sigma_h) / max(1.0 - cs2_avg, 1e-12)
    Pi_ext = math.pi * (R_target**2) * pa[-1] / P_jet
    return {
        "p_ext": float(pa[-1]), "Pi_ext": float(Pi_ext), "Gamma": G_avg,
        "h_avg": float(h_avg), "f_P": float(f_P), "sigma_h": float(sigma_h),
        "u_fm": math.sqrt(max(ufm2, 1e-12)),
        "I_over_sqrtP": float(Is[-1] / math.sqrt(P_jet)), "vir_err": float(vir_err),
    }


# =============================================================================
# 4. BALANCED EXACT FINITE-MA^2 ROTATING IDEAL-MHD YSO SOLVER (HH 212 SCALES)
# =============================================================================

def solve_nr_yso_mhd_slice(R_cm, z_cm, ke_v, Kz_cm2, vz_cm, dvz_dz,
                           Psi0, Mdot_cgs, Omega0, rA_cm, cs_iso_cgs,
                           sheath_mode="open", s_rad=0.65, N_t=256, return_profile=False):
    """
    Radially balanced exact finite-Alfven-Mach rotating isothermal ideal-MHD transfield solver
    using hybrid 4th-order RK4 (u(tau) = u_max*sin(pi*tau/2) on spine [0, R_rad] for exact
    near-axis s/r^2, and cosine-clustered flux coordinate s on outer return sheath [s_rad, 1.0]):
      Exact Ferraro isorotation + exact angular momentum L(s) = Omega(s)*s*r_A^2:
        B_phi = -(Omega(s)*r/v_z) * B_z * (1 - s*r_A^2/r^2) / (1 - B_z/B_*),   B_* = 4*pi*eta0*v_z,
        v_phi = Omega(s)*r * ((B_*/B_z)*(s*r_A^2/r^2) - 1) / (B_*/B_z - 1),
        E_r   = -(Omega(s)*r/c) * B_z,
        p_tot = rho*c_s^2 + (B_z^2 + B_phi^2 - E_r^2)/(8*pi),   rho = eta0*B_z/v_z,
        dp_tot/dr = -(B_phi^2 - E_r^2)/(4*pi*r) + rho*v_phi^2/r
                    + r*[K_z*(rho*v_z^2 - B_z^2/(4*pi)) - (R'/R)*rho*v_z*dv_z/dz].
    Retains EVERY term of Theorem 2 Eq. (2.3) (thermal, centrifugal rotation, poloidal magnetic,
    curvature, and axial acceleration) with O(N_t^-4) radial Virial closure to ~1e-9 at N_t=512.
    """
    c_cgs = 2.99792458e10
    eta0 = Mdot_cgs / (2.0 * math.pi * Psi0)
    beta2 = (vz_cm / c_cgs)**2
    r_core = vz_cm / Omega0
    om_fac0 = Omega0 / vz_cm
    b_th = eta0 * (cs_iso_cgs**2) / vz_cm
    B_star = 4.0 * math.pi * eta0 * vz_cm
    rA2 = rA_cm * rA_cm
    B_ax_lim = min(B_star, 2.0 * Psi0 / rA2)
    s_match = 1.0 if sheath_mode == "open" else s_rad
    Rp_over_R = ke_v / z_cm

    def om_fn(s_v):
        if sheath_mode == "open":
            return 1.0
        sc = min(max(s_v, 0.0), 1.0)
        return (1.0 - sc * sc)**2

    def eval_state(r2_v, s_v, p_v, om_v):
        X2 = ((om_v * om_fac0)**2) * r2_v
        if r2_v <= 1e-12 * (r_core**2):
            a0 = 1.0 / (8.0 * math.pi)
            Bz = (2.0 * p_v) / (b_th + math.sqrt(b_th * b_th + 4.0 * a0 * p_v))
            if Bz >= 0.999999 * B_ax_lim:
                return None
            lam_r = (Bz / (2.0 * Psi0)) * rA2
            q = 1.0 - Bz / B_star
            fB = (1.0 - lam_r) / q
            pinch_r2 = ((om_v * om_fac0)**2) * (fB * fB - beta2) * (Bz * Bz) / (4.0 * math.pi)
            fv = (lam_r - Bz / B_star) / q
            vphi_over_r = (om_v * Omega0) * fv
            rho = eta0 * Bz / vz_cm
            rot_r2 = rho * (vphi_over_r * vphi_over_r)
            return Bz, b_th * Bz, 0.0, 0.0, 0.0, pinch_r2, rot_r2

        lam_r = (s_v * rA2) / r2_v
        if lam_r >= 0.999999:
            return None
        c1 = (1.0 - lam_r)**2
        a_as = (1.0 + X2 * (c1 - beta2)) / (8.0 * math.pi)
        B = min((2.0 * p_v) / (b_th + math.sqrt(b_th * b_th + 4.0 * a_as * p_v)), 0.99 * B_star)
        lo, hi = 0.0, B_star
        for _ in range(25):
            q = 1.0 - B / B_star
            q2 = q * q
            fac = 1.0 + X2 * (c1 / q2 - beta2)
            fp = b_th * B + (B * B / (8.0 * math.pi)) * fac - p_v
            if abs(fp) <= 1e-14 * p_v:
                break
            if fp < 0.0:
                lo = B
            else:
                hi = B
            dfac = X2 * 2.0 * c1 / (q2 * q * B_star)
            df = b_th + (B / (4.0 * math.pi)) * fac + (B * B / (8.0 * math.pi)) * dfac
            Bn = B - fp / df
            B = 0.5 * (lo + hi) if (Bn <= lo or Bn >= hi) else Bn
        q = 1.0 - B / B_star
        fB = (1.0 - lam_r) / q
        Bphi2 = X2 * (fB * fB) * (B * B)
        E2 = X2 * beta2 * (B * B)
        pinch_r2 = (Bphi2 - E2) / (4.0 * math.pi * r2_v)
        fv = (lam_r - B / B_star) / q
        vphi = (om_v * Omega0) * math.sqrt(r2_v) * fv
        rho = eta0 * B / vz_cm
        rot_r2 = rho * (vphi * vphi) / r2_v
        return B, b_th * B, math.sqrt(Bphi2), math.sqrt(E2), vphi, pinch_r2, rot_r2

    def integrate_u(log_pa, n_seg):
        u_max = math.log(1.0 + (R_cm / r_core)**2)
        tg = np.linspace(0.0, 1.0, n_seg + 1)
        dt = tg[1] - tg[0]
        sa = np.empty(n_seg + 1)
        lpa = np.empty(n_seg + 1)
        sa[0] = 0.0
        lpa[0] = log_pa

        def deriv(tau, sv, lpv):
            if lpv < -400.0 or lpv > 400.0:
                return None
            u = u_max * math.sin(0.5 * math.pi * tau)
            du_dt = 0.5 * math.pi * u_max * math.cos(0.5 * math.pi * tau)
            eu = math.exp(u)
            r2 = (r_core**2) * max(eu - 1.0, 0.0)
            pv = math.exp(lpv)
            omv = om_fn(sv)
            st = eval_state(r2, sv, pv, omv)
            if st is None:
                return None
            Bz, _, _, _, _, pinch_r2, rot_r2 = st
            rdr_dt = 0.5 * (r_core**2) * eu * du_dt
            ds_dt = (Bz / Psi0) * rdr_dt
            rho = eta0 * Bz / vz_cm
            long_inertia = (Kz_cm2 * (rho * (vz_cm**2) - (Bz * Bz) / (4.0 * math.pi))
                            - Rp_over_R * rho * vz_cm * dvz_dz)
            dlp_dt = ((-pinch_r2 + rot_r2 + long_inertia) / pv) * rdr_dt
            return ds_dt, dlp_dt

        sv, lpv = 0.0, log_pa
        for i in range(n_seg):
            tau = tg[i]
            k1 = deriv(tau, sv, lpv)
            if k1 is None: return None
            k2 = deriv(tau + 0.5 * dt, sv + 0.5 * dt * k1[0], lpv + 0.5 * dt * k1[1])
            if k2 is None: return None
            k3 = deriv(tau + 0.5 * dt, sv + 0.5 * dt * k2[0], lpv + 0.5 * dt * k2[1])
            if k3 is None: return None
            k4 = deriv(tau + dt, sv + dt * k3[0], lpv + dt * k3[1])
            if k4 is None: return None
            sv += (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
            lpv += (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
            if sv < -1e-9 or sv > 1e6 or lpv < -400.0 or lpv > 400.0:
                return None
            sa[i + 1] = sv
            lpa[i + 1] = lpv
        ug = u_max * np.sin(0.5 * math.pi * tg)
        du_arr = 0.5 * math.pi * u_max * np.cos(0.5 * math.pi * tg)
        return tg, ug, du_arr, sa, lpa

    def integrate_s(r2_start, lp_start, n_seg):
        tg = np.linspace(0.0, 1.0, n_seg + 1)
        dt = tg[1] - tg[0]
        r2a = np.empty(n_seg + 1)
        lpa = np.empty(n_seg + 1)
        r2a[0] = r2_start
        lpa[0] = lp_start

        def s_of_t(t):
            sv = s_rad + 0.5 * (1.0 - s_rad) * (1.0 - math.cos(math.pi * t))
            ds_dt = 0.5 * math.pi * (1.0 - s_rad) * math.sin(math.pi * t)
            return sv, ds_dt

        def deriv(tau, r2v, lpv):
            sv, ds_dt = s_of_t(tau)
            pv = math.exp(lpv)
            omv = om_fn(sv)
            st = eval_state(max(r2v, 1e-30), sv, pv, omv)
            if st is None:
                return None
            Bz, _, _, _, _, pinch_r2, rot_r2 = st
            long_inertia = Kz_cm2 * (eta0 * vz_cm - Bz / (4.0 * math.pi)) - Rp_over_R * eta0 * dvz_dz
            return (2.0 * Psi0 / Bz) * ds_dt, (Psi0 / pv) * ((-pinch_r2 + rot_r2) / Bz + long_inertia) * ds_dt

        r2v, lpv = r2_start, lp_start
        for i in range(n_seg):
            tau = tg[i]
            k1 = deriv(tau, r2v, lpv)
            k2 = deriv(tau + 0.5 * dt, r2v + 0.5 * dt * k1[0], lpv + 0.5 * dt * k1[1])
            k3 = deriv(tau + 0.5 * dt, r2v + 0.5 * dt * k2[0], lpv + 0.5 * dt * k2[1])
            k4 = deriv(tau + dt, r2v + dt * k3[0], lpv + dt * k3[1])
            r2v += (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
            lpv += (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
            r2a[i + 1] = r2v
            lpa[i + 1] = lpv
        sa = s_rad + 0.5 * (1.0 - s_rad) * (1.0 - np.cos(math.pi * tg))
        dsa = 0.5 * math.pi * (1.0 - s_rad) * np.sin(math.pi * tg)
        return tg, sa, dsa, r2a, lpa

    n_scan = max(N_t // 4, 64)
    lp_max = math.log(b_th * B_ax_lim + (B_ax_lim**2) / (8.0 * math.pi)) - 0.005
    lps = np.linspace(-25.0, lp_max, 120)
    prev_lp, prev_e, br = None, None, None
    for lp in lps:
        out = integrate_u(lp, n_scan)
        ev = None if out is None else out[3][-1] - s_match
        if ev is not None:
            if prev_e is not None and prev_e * ev <= 0.0:
                br = (prev_lp, lp)
                break
            prev_lp, prev_e = lp, ev
    lp_sol = brentq(lambda lp: integrate_u(lp, N_t)[3][-1] - s_match, br[0], br[1], xtol=1e-12, rtol=1e-12)

    tg1, ug1, du1, sa1, lpa1 = integrate_u(lp_sol, N_t)

    def simp(tg, y):
        h = tg[1] - tg[0]
        return (h / 3.0) * (y[0] + y[-1] + 4.0 * np.sum(y[1:-1:2]) + 2.0 * np.sum(y[2:-2:2]))

    r2_1 = (r_core**2) * np.maximum(np.exp(ug1) - 1.0, 0.0)
    p_1 = np.exp(lpa1)
    Bz_1 = np.empty_like(sa1); pth_1 = np.empty_like(sa1)
    Bphi_1 = np.empty_like(sa1); E_1 = np.empty_like(sa1)
    vphi_1 = np.empty_like(sa1); rot_1 = np.empty_like(sa1)
    for k in range(len(sa1)):
        Bz_1[k], pth_1[k], Bphi_1[k], E_1[k], vphi_1[k], _, rr2 = eval_state(r2_1[k], sa1[k], p_1[k], om_fn(sa1[k]))
        rot_1[k] = r2_1[k] * rr2
    rho_1 = eta0 * Bz_1 / vz_cm
    rdr1 = 0.5 * (r_core**2) * np.exp(ug1) * du1
    t_th = simp(tg1, 2.0 * pth_1 * rdr1)
    t_rot = simp(tg1, rot_1 * rdr1)
    t_B = simp(tg1, (Bz_1**2 / (4.0 * math.pi)) * rdr1)
    t_K = simp(tg1, r2_1 * (Kz_cm2 * (rho_1 * (vz_cm**2) - Bz_1**2 / (4.0 * math.pi))
                            - Rp_over_R * rho_1 * vz_cm * dvz_dz) * rdr1)
    MA2_min = float(np.min(B_star / np.maximum(Bz_1, 1e-30)))
    r_over_rA_min = float(np.min(np.where(sa1 > 1e-12, np.sqrt(r2_1) / np.sqrt(np.maximum(sa1, 1e-30) * rA2), 1e9)))

    p_rad = float(p_1[-1])
    p_ax = float(p_1[0])
    Bphi_rad = float(Bphi_1[-1])
    E_rad = float(E_1[-1])
    Bz_rad = float(Bz_1[-1])
    rho_rad = float(rho_1[-1])
    vA_rad = math.sqrt((Bz_rad**2 + Bphi_rad**2) / (4.0 * math.pi * rho_rad))
    vfm_rad = math.sqrt(vA_rad**2 + cs_iso_cgs**2)

    if sheath_mode == "open":
        r2_end = R_cm**2
        p_ext = p_rad
        p_sheath_min = p_rad
        s_at_p_sheath_min = 1.0
        I_edge_statA = 0.5 * c_cgs * R_cm * Bphi_rad
        s_prof, r_prof, Bz_prof = sa1, np.sqrt(r2_1), Bz_1
    else:
        tg2, sa2, ds2, r2_2, lpa2 = integrate_s(R_cm**2, lpa1[-1], N_t)
        p_2 = np.exp(lpa2)
        Bz_2 = np.empty_like(sa2); pth_2 = np.empty_like(sa2); rot_2 = np.empty_like(sa2)
        for k in range(len(sa2)):
            Bz_2[k], pth_2[k], _, _, _, _, rr2 = eval_state(max(r2_2[k], 1e-30), sa2[k], p_2[k], om_fn(sa2[k]))
            rot_2[k] = max(r2_2[k], 1e-30) * rr2 / Bz_2[k]
        MA2_min = min(MA2_min, float(np.min(B_star / np.maximum(Bz_2, 1e-30))))
        t_th += Psi0 * simp(tg2, (2.0 * pth_2 / Bz_2) * ds2)
        t_rot += Psi0 * simp(tg2, rot_2 * ds2)
        t_B += Psi0 * simp(tg2, (Bz_2 / (4.0 * math.pi)) * ds2)
        t_K += Psi0 * simp(tg2, r2_2 * (Kz_cm2 * (eta0 * vz_cm - Bz_2 / (4.0 * math.pi))
                                        - Rp_over_R * eta0 * dvz_dz) * ds2)
        r2_end = float(r2_2[-1])
        p_ext = float(p_2[-1])
        idx_min_sh = int(np.argmin(p_2))
        p_sheath_min = float(p_2[idx_min_sh])
        s_at_p_sheath_min = float(sa2[idx_min_sh])
        I_edge_statA = 0.0
        s_prof = np.concatenate([sa1[:-1], sa2])
        r_prof = np.sqrt(np.maximum(np.concatenate([r2_1[:-1], r2_2]), 0.0))
        Bz_prof = np.concatenate([Bz_1[:-1], Bz_2])

    lhs = r2_end * p_ext
    rhs = t_th + t_rot + t_B + t_K
    vir_err = abs(lhs - rhs) / max(abs(rhs), 1e-30)
    AU = 1.495978707e13
    I_rad_A = (0.5 * c_cgs * R_cm * Bphi_rad) / 2.99792458e9
    e2_over_bphi2_exact = (E_rad * E_rad) / max(Bphi_rad * Bphi_rad, 1e-30)

    out_dict = {
        "R_rad_au": float(R_cm / AU),
        "R_tot_au": float(math.sqrt(r2_end) / AU),
        "Rtot_over_Rrad": float(math.sqrt(r2_end) / R_cm),
        "Rtot_over_z": float(math.sqrt(r2_end) / z_cm),
        "p_axis_cgs": float(p_ax),
        "p_rad_cgs": float(p_rad),
        "p_ext_cgs": float(p_ext),
        "p_sheath_min_cgs": float(p_sheath_min),
        "s_at_p_sheath_min": float(s_at_p_sheath_min),
        "p_ext_over_p_sheath_min": float(p_ext / max(p_sheath_min, 1e-300)),
        "p_ax_over_ext": float(p_ax / p_ext),
        "p_rad_over_ext": float(p_rad / p_ext),
        "Bz_axis_G": float(Bz_1[0]),
        "Bphi_rad_mG": float(1e3 * Bphi_rad),
        "vphi_rad_kms": float(vphi_1[-1] / 1e5),
        "I_rad_A": float(I_rad_A),
        "I_edge_A": float(I_edge_statA / 2.99792458e9),
        "vfm_rad_kms": float(vfm_rad / 1e5),
        "MA2_min": float(MA2_min),
        "r_over_rA_min": float(r_over_rA_min),
        "vir_err": float(vir_err),
        "vir_th_frac": float(t_th / rhs),
        "vir_rot_frac": float(t_rot / rhs),
        "vir_B_frac": float(t_B / rhs),
        "vir_long_frac": float(t_K / rhs),
        "E2_over_Bphi2": float(e2_over_bphi2_exact),
        "vz_over_c_sq": float(beta2),
    }
    if return_profile:
        return out_dict, s_prof, r_prof, Bz_prof
    return out_dict


def solve_balanced_yso_hh212(z_au_arr, R_au_arr, ke_arr, Kz_au_arr, vz_kms_arr, dvz_dz_cgs_arr,
                             Mdot=1e-6, r0_launch=0.05, M_star=0.15, lever_arm_sq=10.0,
                             cs_iso_kms=3.0, s_rad_closed=0.65, N_t=256):
    """
    Radially balanced non-relativistic HH 212 YSO comparison (Lee et al. 2022, 2203.00961 scales)
    across three balanced models at identical R_obs(z), v_z(z), Mdot_w, and isothermal c_s = 3 km/s:
      - Y1: Balanced Open Rotating Isothermal MHD (exact finite-M_A^2 ideal MHD)
      - Y2: Balanced Current-Closed Spine-Sheath Rotating MHD (s_rad=0.65, I(R_tot)=0)
      - Y3: Balanced Isothermal Hydro (B = 0, retaining curvature + axial-acceleration term)
    """
    AU = 1.495978707e13
    Msun = 1.98847e33
    yr = 3.15576e7
    G_cgs = 6.67430e-8
    c_cgs = 2.99792458e10

    Mdot_cgs = Mdot * Msun / yr
    r0_cgs = r0_launch * AU
    Omega0 = math.sqrt(G_cgs * M_star * Msun / (r0_cgs**3))
    vK0 = Omega0 * r0_cgs
    rA_cgs = math.sqrt(lever_arm_sq) * r0_cgs
    Psi0 = rA_cgs * math.sqrt(Mdot_cgs * vK0)
    cs_iso_cgs = cs_iso_kms * 1e5

    rows_Y1, rows_Y2, rows_Y3 = [], [], []
    for z_au, R_au, ke_v, Kz_au, vz_kms, dvz_dz in zip(
            z_au_arr, R_au_arr, ke_arr, Kz_au_arr, vz_kms_arr, dvz_dz_cgs_arr):
        z_cm = z_au * AU
        R_cm = R_au * AU
        Kz_cm2 = Kz_au / (AU**2)
        vz_cm = vz_kms * 1e5
        th_rad = ke_v * R_au / z_au

        y1 = solve_nr_yso_mhd_slice(R_cm, z_cm, ke_v, Kz_cm2, vz_cm, dvz_dz,
                                    Psi0, Mdot_cgs, Omega0, rA_cgs, cs_iso_cgs,
                                    sheath_mode="open", s_rad=1.0, N_t=N_t)
        y2 = solve_nr_yso_mhd_slice(R_cm, z_cm, ke_v, Kz_cm2, vz_cm, dvz_dz,
                                    Psi0, Mdot_cgs, Omega0, rA_cgs, cs_iso_cgs,
                                    sheath_mode="closed", s_rad=s_rad_closed, N_t=N_t)
        for y in (y1, y2):
            y["z_au"] = float(z_au)
            y["k_eff"] = float(ke_v)
            y["theta_deg"] = float(math.degrees(th_rad))
            y["v_z_kms"] = float(vz_kms)
            y["chi_fm"] = float((vz_kms / y["vfm_rad_kms"]) * th_rad)

        rho_h = Mdot_cgs / (math.pi * (R_cm**2) * vz_cm)
        p_th_h = rho_h * (cs_iso_cgs**2)
        Rp_over_R = ke_v / z_cm
        p_curv_h = 0.25 * rho_h * (vz_cm**2) * (R_cm**2) * Kz_cm2
        p_acc_h = -0.25 * rho_h * Rp_over_R * (R_cm**2) * vz_cm * dvz_dz
        p_ext_h = p_th_h + p_curv_h + p_acc_h
        y3 = {
            "z_au": float(z_au), "R_rad_au": float(R_au), "k_eff": float(ke_v),
            "theta_deg": float(math.degrees(th_rad)), "v_z_kms": float(vz_kms),
            "p_th_cgs": float(p_th_h), "p_curv_cgs": float(p_curv_h),
            "p_acc_cgs": float(p_acc_h), "p_ext_cgs": float(p_ext_h),
            "M_sonic": float(vz_kms / cs_iso_kms),
            "Ms_theta": float((vz_kms / cs_iso_kms) * th_rad),
            "E2_over_Bphi2": float((vz_cm / c_cgs)**2),
        }
        rows_Y1.append(y1)
        rows_Y2.append(y2)
        rows_Y3.append(y3)

    meta = {
        "M_star_Msun": M_star, "r0_launch_au": r0_launch, "Mdot_Msun_yr": Mdot,
        "lever_arm_sq": lever_arm_sq, "rA_au": float(rA_cgs / AU),
        "vK0_kms": float(vK0 / 1e5), "Omega0_s": float(Omega0),
        "Psi0_Gcm2": float(Psi0), "cs_iso_kms": cs_iso_kms,
        "s_rad_closed": s_rad_closed, "N_t": N_t,
    }
    return meta, rows_Y1, rows_Y2, rows_Y3


# =============================================================================
# 5. MAIN PRODUCTION PIPELINE
# =============================================================================

def main():
    t0 = time.time()
    out_dir = os.path.dirname(os.path.abspath(__file__))
    results = {}

    print("=" * 78)
    print("MODULE 1: CONVERGENCE TABLES (+1 BEYOND) & LIMITING-CASE VERIFICATION")
    print("=" * 78)

    conv_nt = []
    for mode, sig_test, s_rad_t in [("open", 150.0, 1.0), ("closed", 600.0, 0.30)]:
        rows_m = []
        R_test = 100.0
        Kz_test = 0.55 * 0.45 / (4000.0**2)
        for Nt in [64, 128, 256, 512]:
            r = solve_rel_mhd_slice(R_test, curv_Kz=Kz_test, sigma_0=sig_test, gamma_in=1.5,
                                    sheath_mode=mode, s_rad=s_rad_t, N_t=Nt)
            row = {
                "N_t": Nt, "p_ext": r["p_ext"], "Gamma_rad": r["Gamma_rad"],
                "sigma_avg": r["sigma_avg"], "Pi_ext_obs": r["Pi_ext_obs"],
                "R_tot": r["R_tot"], "p_rad_leverage": r["p_rad_leverage"],
                "vir_err": r["vir_err"]
            }
            rows_m.append(row)
            print(f"  [Rel Conv {mode:6s} N_t={Nt:3d}] p_ext={r['p_ext']:.9e}, G_rad={r['Gamma_rad']:.6f}, "
                  f"sig={r['sigma_avg']:.6f}, Pi_ext={r['Pi_ext_obs']:.7e}, Rtot={r['R_tot']:.5f}, vir={r['vir_err']:.2e}")
        conv_nt.append({"mode": mode, "sigma_0": sig_test, "s_rad": s_rad_t, "rows": rows_m})

    lyub_rows = []
    Rs_lyub = [10.0, 25.0, 60.0, 200.0, 800.0, 3000.0]
    for R_t in Rs_lyub:
        r = solve_rel_mhd_slice(R_t, curv_Kz=0.0, sigma_0=1000.0, gamma_in=1.2, sheath_mode="open", N_t=256)
        lyub_rows.append({"R": R_t, "p_ext": r["p_ext"], "Gamma_max": r["Gamma_max"],
                          "Gamma_avg": r["Gamma_avg"], "sigma_avg": r["sigma_avg"],
                          "elec_cancel": r["elec_cancel_frac"], "vir_err": r["vir_err"]})
    sl_p_lyub_1k = float(np.polyfit(np.log([x["R"] for x in lyub_rows[:3]]), np.log([x["p_ext"] for x in lyub_rows[:3]]), 1)[0])
    sl_G_lyub_1k = float(np.polyfit(np.log([x["R"] for x in lyub_rows[:3]]), np.log([x["Gamma_max"] for x in lyub_rows[:3]]), 1)[0])

    lyub_10k = []
    for R_t in [20.0, 50.0, 120.0]:
        r = solve_rel_mhd_slice(R_t, curv_Kz=0.0, sigma_0=10000.0, gamma_in=1.05, sheath_mode="open", N_t=256)
        lyub_10k.append({"R": R_t, "p_ext": r["p_ext"], "Gamma_max": r["Gamma_max"], "sigma_avg": r["sigma_avg"], "vir_err": r["vir_err"]})
    sl_p_lyub_10k = float(np.polyfit(np.log([x["R"] for x in lyub_10k]), np.log([x["p_ext"] for x in lyub_10k]), 1)[0])
    sl_G_lyub_10k = float(np.polyfit(np.log([x["R"] for x in lyub_10k]), np.log([x["Gamma_max"] for x in lyub_10k]), 1)[0])
    print(f"  [Limit 1B Lyubarsky sig0=1e3] dln(p)/dln(R)={sl_p_lyub_1k:.4f} (-4.0), dln(Gmax)/dln(R)={sl_G_lyub_1k:.4f} (+1.0), max vir={max(x['vir_err'] for x in lyub_rows):.2e}")
    print(f"  [Limit 1B Lyubarsky sig0=1e4] dln(p)/dln(R)={sl_p_lyub_10k:.4f} (-4.0), dln(Gmax)/dln(R)={sl_G_lyub_10k:.4f} (+1.0), max vir={max(x['vir_err'] for x in lyub_10k):.2e}")

    R_h_test = np.array([10.0, 20.0, 40.0, 80.0])
    h_hot = solve_rel_hydro_twin(R_h_test, np.zeros_like(R_h_test), P_jet_target=100.0, gamma_ad=4.0/3.0, h0=200.0, Gamma0=3.0)
    sl_p_hot = float(np.polyfit(np.log(R_h_test[:3]), np.log([x["p_ext"] for x in h_hot[:3]]), 1)[0])
    sl_G_hot = float(np.polyfit(np.log(R_h_test[:3]), np.log([x["Gamma"] for x in h_hot[:3]]), 1)[0])
    h_cold = solve_rel_hydro_twin(R_h_test, np.zeros_like(R_h_test), P_jet_target=100.0, gamma_ad=4.0/3.0, h0=1.01, Gamma0=10.0)
    sl_p_cold = float(np.polyfit(np.log(R_h_test), np.log([x["p_ext"] for x in h_cold]), 1)[0])
    sl_G_cold = float(np.polyfit(np.log(R_h_test), np.log([x["Gamma"] for x in h_cold]), 1)[0])
    print(f"  [Limit 1C Hot Rel Hydro (h0=200)] dln(p)/dln(R)={sl_p_hot:.4f} (-4.0), dln(G)/dln(R)={sl_G_hot:.4f} (+1.0)")
    print(f"  [Limit 1C Cold Hydro (G0=10)]     dln(p)/dln(R)={sl_p_cold:.4f} (-2.6667), dln(G)/dln(R)={sl_G_cold:.4f} (0.0)")

    th1_checks = []
    for k_t in [0.45, 0.55, 0.66, 0.75]:
        for eps_t in [0.05, 0.10, 0.15]:
            U_max = max_cone_curve_span(k_t, eps_t)
            u_g = np.linspace(1.0, U_max, 2000)
            a1 = (U_max**k_t - 1.0) / (U_max - 1.0)
            a0 = 1.0 - a1
            err_num = float(np.max(np.abs(((1.0 + eps_t) * (a0 + a1 * u_g)) / (u_g**k_t) - 1.0)))
            th1_checks.append({"k": k_t, "eps": eps_t, "U_max": U_max, "num_check_err": abs(err_num - eps_t)})
    print(f"  [Limit 1D Theorem 1 Minimax Cone] k=0.55: U_max(5%)={max_cone_curve_span(0.55,0.05):.2f}, "
          f"U_max(10%)={max_cone_curve_span(0.55,0.10):.2f}, U_max(15%)={max_cone_curve_span(0.55,0.15):.2f}; "
          f"max analytic-vs-num err={max(x['num_check_err'] for x in th1_checks):.2e}")

    print("\n" + "=" * 78)
    print("MODULE 2: MATCHED-WIDTH, MATCHED-POWER AGN TWIN MODELS & DIAGNOSTIC MATRIX")
    print("=" * 78)

    k1_c, k2_c, z_b, R_b = 0.55, 1.0, 1e4, 200.0

    def R_obs_profile(z):
        u = z / z_b
        uk = u**k1_c
        R = 0.5 * R_b * (uk + u)
        theta = 0.5 * (R_b / z_b) * (k1_c * (u**(k1_c - 1.0)) + 1.0)
        k_eff = (k1_c * uk + u) / (uk + u)
        Kz = (k1_c * (1.0 - k1_c) / (z**2)) * (uk / (uk + u))
        return R, theta, k_eff, Kz

    z_grid = np.geomspace(50.0, 2e5, 36)
    R_arr, th_arr, keff_arr, Kz_arr = R_obs_profile(z_grid)
    assert np.all(Kz_arr > 0.0), "Curvature Kz must be strictly positive everywhere!"

    sigma_0_A1 = 150.0
    sigma_0_A2 = 600.0
    s_rad_A2 = 0.30

    twins_A1, twins_A2 = [], []
    A1_profs, A2_profs = [], []
    r_tmp = solve_rel_mhd_slice(float(R_arr[0]), curv_Kz=float(Kz_arr[0]),
                                sigma_0=sigma_0_A1, gamma_in=1.5, sheath_mode="open", N_t=256)
    P_jet_ref = r_tmp["P_jet"]

    for z_v, R_v, th_v, ke_v, Kz_v in zip(z_grid, R_arr, th_arr, keff_arr, Kz_arr):
        a1, s1, x1, m1 = solve_rel_mhd_slice(float(R_v), curv_Kz=float(Kz_v), sigma_0=sigma_0_A1,
                                             gamma_in=1.5, sheath_mode="open", N_t=256, return_profile=True)
        a2, s2, x2, m2 = solve_rel_mhd_slice(float(R_v), curv_Kz=float(Kz_v), sigma_0=sigma_0_A2,
                                             gamma_in=1.5, sheath_mode="closed", s_rad=s_rad_A2, N_t=256, return_profile=True)
        for tw in (a1, a2):
            tw["z"] = float(z_v)
            tw["theta"] = float(th_v)
            tw["k_eff"] = float(ke_v)
            uz_rad = math.sqrt(max(tw["Gamma_rad"]**2 - 1.0, 1e-12))
            tw["u_z"] = float(uz_rad)
            tw["Gamma_theta"] = float(tw["Gamma_rad"] * th_v)
            tw["chi_mach"] = float(uz_rad * th_v / math.sqrt(max(tw["sigma_avg"], 1e-12)))
        twins_A1.append(a1); A1_profs.append((s1, x1, m1))
        twins_A2.append(a2); A2_profs.append((s2, x2, m2))

    # Retune Hot Relativistic Hydro Twin B1 (gamma_ad=4/3) to match A1's Gamma(z)
    G_A1_vec = np.array([x["Gamma_rad"] for x in twins_A1])
    G_A2_vec = np.array([x["Gamma_rad"] for x in twins_A2])

    def b1_minimax_loss(params):
        h0_v, G0_v = params
        if h0_v <= 1.01 or G0_v <= 1.01:
            return 1e9
        bt = solve_rel_hydro_twin(R_arr, Kz_arr, P_jet_target=P_jet_ref,
                                  gamma_ad=4.0/3.0, h0=h0_v, Gamma0=G0_v)
        Gb = np.array([x["Gamma"] for x in bt])
        return float(np.max(np.abs(Gb / G_A1_vec - 1.0)))

    opt_b1 = minimize(b1_minimax_loss, [26.2, 4.03], method="Nelder-Mead",
                      options={"xatol": 1e-7, "fatol": 1e-7})
    h0_B1, Gamma0_B1 = float(opt_b1.x[0]), float(opt_b1.x[1])
    mu_h_B1 = h0_B1 * Gamma0_B1

    twins_B1 = solve_rel_hydro_twin(R_arr, Kz_arr, P_jet_target=P_jet_ref,
                                    gamma_ad=4.0/3.0, h0=h0_B1, Gamma0=Gamma0_B1)
    twins_B2 = solve_rel_hydro_twin(R_arr, Kz_arr, P_jet_target=P_jet_ref,
                                    gamma_ad=4.0/3.0, h0=1.08, Gamma0=15.0)
    for k in range(len(z_grid)):
        for tw in (twins_B1, twins_B2):
            tw[k]["z"] = float(z_grid[k])
            tw[k]["theta"] = float(th_arr[k])
            tw[k]["k_eff"] = float(keff_arr[k])
            tw[k]["Gamma_theta"] = float(tw[k]["Gamma"] * th_arr[k])
            tw[k]["chi_mach"] = float(tw[k]["u_z"] * th_arr[k] / max(tw[k]["us"], 1e-12))

    # EOS sensitivity check: Taub-Mathews trans-relativistic ideal gas (gamma_eff: 4/3 -> 5/3)
    def tm_minimax_loss(params):
        Th0_v, G0_v = params
        if Th0_v <= 0.1 or G0_v <= 1.1:
            return 1e9
        bt = solve_tm_hydro_twin(R_arr, Kz_arr, P_jet_target=P_jet_ref, Theta0=Th0_v, Gamma0=G0_v)
        Gb = np.array([x["Gamma"] for x in bt])
        return float(np.max(np.abs(Gb / G_A1_vec - 1.0)))

    opt_tm = minimize(tm_minimax_loss, [5.6, 3.45], method="Nelder-Mead",
                      options={"xatol": 1e-6, "fatol": 1e-6})
    Th0_tm, G0_tm = float(opt_tm.x[0]), float(opt_tm.x[1])
    h0_tm, _, _ = tm_eos_props(Th0_tm)
    twins_B1_TM = solve_tm_hydro_twin(R_arr, Kz_arr, P_jet_target=P_jet_ref, Theta0=Th0_tm, Gamma0=G0_tm)
    for k in range(len(z_grid)):
        twins_B1_TM[k]["z"] = float(z_grid[k])
        twins_B1_TM[k]["chi_mach"] = float(twins_B1_TM[k]["u_z"] * th_arr[k] / max(twins_B1_TM[k]["us"], 1e-12))
    G_TM_vec = np.array([x["Gamma"] for x in twins_B1_TM])
    Pi_TM_vec = np.array([x["Pi_ext"] for x in twins_B1_TM])
    Pi_A1_vec = np.array([x["Pi_ext_obs"] for x in twins_A1])
    chi_TM_vec = np.array([x["chi_mach"] for x in twins_B1_TM])
    chi_A1_vec = np.array([x["chi_mach"] for x in twins_A1])

    G_B1_vec = np.array([x["Gamma"] for x in twins_B1])
    b1_max_rel_G_err = float(np.max(np.abs(G_B1_vec / G_A1_vec - 1.0)))
    b1_rms_rel_G_err = float(np.sqrt(np.mean((G_B1_vec / G_A1_vec - 1.0)**2)))
    a2_max_rel_G_err = float(np.max(np.abs(G_A2_vec / G_A1_vec - 1.0)))
    a2_rms_rel_G_err = float(np.sqrt(np.mean((G_A2_vec / G_A1_vec - 1.0)**2)))
    tm_max_rel_G_err = float(np.max(np.abs(G_TM_vec / G_A1_vec - 1.0)))
    tm_rms_rel_G_err = float(np.sqrt(np.mean((G_TM_vec / G_A1_vec - 1.0)**2)))

    # A posteriori audit of omitted axial momentum-flux derivative and self-similarity in A1/A2/B1/B2
    paraxial_audit = {}
    for name, tw in [("B1_retuned", twins_B1), ("B2_cold", twins_B2)]:
        huz = np.array([x["h"] * x["u_z"] for x in tw])
        dhuz_dz = np.gradient(huz, z_grid)
        p_curv = np.array([x["p_curv"] for x in tw])
        p_ext = np.array([x["p_ext"] for x in tw])
        dp_acc = -p_curv * (th_arr / (R_arr * Kz_arr)) * (dhuz_dz / huz)
        paraxial_audit[name] = {
            "max_abs_dp_acc_over_p_ext": float(np.max(np.abs(dp_acc / p_ext))),
            "dp_acc_over_p_ext_at_zb": float(dp_acc[22] / p_ext[22]),
        }

    s_common = np.linspace(0.0, 1.0, 201)
    lnz = np.log(z_grid)
    dlz = lnz[1] - lnz[0]
    for label, tw_list, prof_list in [("A1", twins_A1, A1_profs),
                                      ("A2", twins_A2, A2_profs)]:
        X_mat = np.empty((len(z_grid), len(s_common)))
        M_mat = np.empty((len(z_grid), len(s_common)))
        for j in range(len(z_grid)):
            s_p, x_p, m_p = prof_list[j]
            X_mat[j] = np.interp(s_common, s_p, x_p)
            M_mat[j] = np.interp(s_common, s_p, m_p)
        dx_dlz = np.gradient(X_mat, dlz, axis=0)
        d2x_dlz2 = np.gradient(dx_dlz, dlz, axis=0)
        Xpp = (d2x_dlz2 - dx_dlz) / (z_grid[:, None]**2)
        rows_aud = []
        for idx_a in [4, 13, 22, 32]:
            dz = z_grid[idx_a + 1] - z_grid[idx_a - 1]
            dm_dz = (M_mat[idx_a + 1] - M_mat[idx_a - 1]) / dz
            xxp = 0.5 * (X_mat[idx_a + 1]**2 - X_mat[idx_a - 1]**2) / dz
            I_acc = -float(np.trapezoid(xxp * dm_dz, s_common))
            I_ex_c = float(np.trapezoid((-X_mat[idx_a] * Xpp[idx_a]) * M_mat[idx_a], s_common))
            I_ss_c = float(Kz_arr[idx_a] * np.trapezoid((X_mat[idx_a]**2) * M_mat[idx_a], s_common))
            lhs_v = tw_list[idx_a]["R_tot"]**2 * tw_list[idx_a]["p_ext"]
            rows_aud.append({
                "z": float(z_grid[idx_a]),
                "I_acc_over_lhs": float(I_acc / lhs_v),
                "I_selfsim_curv_over_lhs": float(I_ss_c / lhs_v),
                "I_exact_curv_over_lhs": float(I_ex_c / lhs_v),
                "curv_diff_over_lhs": float((I_ex_c - I_ss_c) / lhs_v),
            })
        paraxial_audit[label] = {
            "sample_slices": rows_aud,
            "max_abs_I_acc_over_lhs": float(max(abs(r["I_acc_over_lhs"]) for r in rows_aud)),
        }

    print(f"  Retuned Hot Hydro B1 (gamma=4/3): h0={h0_B1:.4f}, Gamma0={Gamma0_B1:.4f}, mu_h={mu_h_B1:.3f} "
          f"-> max|dG/G| vs A1 = {100*b1_max_rel_G_err:.2f}% (RMS {100*b1_rms_rel_G_err:.2f}%)")
    print(f"  Taub-Mathews EOS B1_TM check:     Theta0={Th0_tm:.4f} (h0={h0_tm:.2f}), Gamma0={G0_tm:.4f} "
          f"-> max|dG/G| = {100*tm_max_rel_G_err:.2f}% (RMS {100*tm_rms_rel_G_err:.2f}%), "
          f"Pi_TM/A1={np.min(Pi_TM_vec/Pi_A1_vec):.2f}..{np.max(Pi_TM_vec/Pi_A1_vec):.2f}x, "
          f"chi_TM/A1={np.min(chi_TM_vec/chi_A1_vec):.2f}..{np.max(chi_TM_vec/chi_A1_vec):.2f}x")
    print(f"  Paraxial d_z m audit (max/LHS): A1={paraxial_audit['A1']['max_abs_I_acc_over_lhs']:.2e}, "
          f"A2={paraxial_audit['A2']['max_abs_I_acc_over_lhs']:.2e}, "
          f"B1={paraxial_audit['B1_retuned']['max_abs_dp_acc_over_p_ext']:.2e}, "
          f"B2={paraxial_audit['B2_cold']['max_abs_dp_acc_over_p_ext']:.2e}")

    sample_idx = [4, 13, 22, 32]
    for idx in sample_idx:
        z_v = z_grid[idx]
        a1, a2, b1, b2 = twins_A1[idx], twins_A2[idx], twins_B1[idx], twins_B2[idx]
        print(f"  z={z_v:8.1f} (R={a1['R_rad']:6.1f}, k={a1['k_eff']:.2f}, th={a1['theta']:.3f}):")
        print(f"    A1(Open MHD):   Pi_ext={a1['Pi_ext_obs']:.3e}, G={a1['Gamma_rad']:5.2f}, sig={a1['sigma_avg']:5.2f}, chi={a1['chi_mach']:.3f}, I/sqrtP={a1['I_rad_over_sqrtP']:.3f}")
        print(f"    A2(Closed MHD): Pi_ext={a2['Pi_ext_obs']:.3e}, G={a2['Gamma_rad']:5.2f}, sig={a2['sigma_avg']:5.2f}, Rtot/R={a2['sheath_ratio']:.2f}, chi={a2['chi_mach']:.3f}, I/sqrtP={a2['I_rad_over_sqrtP']:.3f}, p_ext/p_min={a2['p_ext_over_p_sheath_min']:.4f}")
        print(f"    B1(Hot Hydro):  Pi_ext={b1['Pi_ext']:.3e}, G={b1['Gamma']:5.2f}, h={b1['h']:5.2f}, chi={b1['chi_mach']:.3f}, B1/A1_Pi={b1['Pi_ext']/a1['Pi_ext_obs']:.2f}x, B1/A2_Pi={b1['Pi_ext']/a2['Pi_ext_obs']:.2f}x")
        print(f"    B2(Cold Hydro): Pi_ext={b2['Pi_ext']:.3e}, G={b2['Gamma']:5.2f}, h={b2['h']:5.2f}, chi={b2['chi_mach']:.3f}")

    m_par = (z_grid >= 100.0) & (z_grid <= 3000.0)
    def accel_slope(g_list, R_vec, mask):
        uz = np.sqrt(np.maximum(np.array(g_list)**2 - 1.0, 1e-12))
        return float(np.polyfit(np.log(R_vec[mask]), np.log(uz[mask]), 1)[0])
    def pext_slope(p_list, z_vec, mask):
        return float(-np.polyfit(np.log(z_vec[mask]), np.log(np.array(p_list)[mask]), 1)[0])

    z_grid_fine = np.geomspace(50.0, 2e5, 72)
    R_f, th_f, ke_f, Kz_f = R_obs_profile(z_grid_fine)
    m_par_f = (z_grid_fine >= 100.0) & (z_grid_fine <= 3000.0)
    a1_f_par = [solve_rel_mhd_slice(float(R_f[i]), curv_Kz=float(Kz_f[i]), sigma_0=sigma_0_A1,
                                    gamma_in=1.5, sheath_mode="open", N_t=256)
                for i in np.where(m_par_f)[0]]
    b1_f = solve_rel_hydro_twin(R_f, Kz_f, P_jet_target=P_jet_ref,
                                gamma_ad=4.0/3.0, h0=h0_B1, Gamma0=Gamma0_B1)
    b2_f = solve_rel_hydro_twin(R_f, Kz_f, P_jet_target=P_jet_ref,
                                gamma_ad=4.0/3.0, h0=1.08, Gamma0=15.0)

    idx_par = np.where(m_par)[0]
    imp_A1_36 = float(np.trapezoid([2.0 * x["Pi_ext_obs"] / x["R_rad"] for x in np.array(twins_A1)[m_par]], z_grid[m_par]))
    imp_A1_72 = float(np.trapezoid([2.0 * x["Pi_ext_obs"] / x["R_rad"] for x in a1_f_par], z_grid_fine[m_par_f]))
    imp_A2_obs_36 = float(np.trapezoid([2.0 * x["Pi_ext_obs"] / x["R_rad"] for x in np.array(twins_A2)[m_par]], z_grid[m_par]))
    imp_A2_tot_36 = float(np.trapezoid([2.0 * x["Pi_ext_tot"] / x["R_tot"] for x in np.array(twins_A2)[m_par]], z_grid[m_par]))
    imp_B1_36 = float(np.trapezoid([2.0 * x["Pi_ext"] / x["R"] for x in np.array(twins_B1)[m_par]], z_grid[m_par]))
    imp_B1_72 = float(np.trapezoid([2.0 * x["Pi_ext"] / x["R"] for x in np.array(b1_f)[m_par_f]], z_grid_fine[m_par_f]))
    imp_B2_36 = float(np.trapezoid([2.0 * x["Pi_ext"] / x["R"] for x in np.array(twins_B2)[m_par]], z_grid[m_par]))
    imp_B2_72 = float(np.trapezoid([2.0 * x["Pi_ext"] / x["R"] for x in np.array(b2_f)[m_par_f]], z_grid_fine[m_par_f]))
    imp_B1_curv_36 = float(np.trapezoid([2.0 * x["Pi_ext"] * x["curv_frac"] / x["R"] for x in np.array(twins_B1)[m_par]], z_grid[m_par]))
    imp_B2_curv_36 = float(np.trapezoid([2.0 * x["Pi_ext"] * x["curv_frac"] / x["R"] for x in np.array(twins_B2)[m_par]], z_grid[m_par]))
    # Profile-weighted Virial curvature bounds for A1 and A2
    a1_zetas, a1_curv_terms, a2_curv_terms = [], [], []
    for i_p in idx_par:
        s1_p, x1_p, m1_p = A1_profs[i_p]
        int_m1 = float(np.trapezoid(m1_p, s1_p))
        int_x2m1 = float(np.trapezoid((x1_p**2) * m1_p, s1_p))
        a1_zetas.append(int_x2m1 / ((twins_A1[i_p]["R_tot"]**2) * int_m1))
        a1_curv_terms.append((2.0 * math.pi * Kz_arr[i_p] * int_x2m1) / (twins_A1[i_p]["R_tot"] * twins_A1[i_p]["P_jet"]))
        s2_p, x2_p, m2_p = A2_profs[i_p]
        int_x2m2 = float(np.trapezoid((x2_p**2) * m2_p, s2_p))
        a2_curv_terms.append((2.0 * math.pi * Kz_arr[i_p] * int_x2m2) / (twins_A2[i_p]["R_tot"] * twins_A2[i_p]["P_jet"]))
    imp_A1_curv_36 = float(np.trapezoid(a1_curv_terms, z_grid[m_par]))
    imp_A2_curv_tot_36 = float(np.trapezoid(a2_curv_terms, z_grid[m_par]))
    th1_impulse_min = float(th_arr[idx_par[0]] - th_arr[idx_par[-1]])

    # AGN parameter-space robustness: (sigma_0, k_1) sweep + B1 retuned directly to A2 + A2 Kz=0 bracket at z_b
    agn_param_rob = []
    for sig_r, k1_r in [(50.0, 0.55), (150.0, 0.55), (500.0, 0.55), (150.0, 0.45), (150.0, 0.66)]:
        if sig_r == sigma_0_A1 and k1_r == k1_c:
            Ga1_r = G_A1_vec
            Pia1_r = Pi_A1_vec
            chia1_r = chi_A1_vec
            Pib1_r = np.array([x["Pi_ext"] for x in twins_B1])
            chib1_r = np.array([x["chi_mach"] for x in twins_B1])
            h0_r, G0_r, max_dG_r, rms_dG_r = h0_B1, Gamma0_B1, b1_max_rel_G_err, b1_rms_rel_G_err
        else:
            u_r = z_grid / z_b; uk_r = u_r**k1_r
            R_r = 0.5 * R_b * (uk_r + u_r)
            th_r = 0.5 * (R_b / z_b) * (k1_r * (u_r**(k1_r - 1.0)) + 1.0)
            Kz_r = (k1_r * (1.0 - k1_r) / (z_grid**2)) * (uk_r / (uk_r + u_r))
            a1_r = [solve_rel_mhd_slice(float(Rv), curv_Kz=float(Kzv), sigma_0=sig_r, gamma_in=1.5, sheath_mode="open", N_t=128)
                    for Rv, Kzv in zip(R_r, Kz_r)]
            Ga1_r = np.array([x["Gamma_rad"] for x in a1_r])
            Pia1_r = np.array([x["Pi_ext_obs"] for x in a1_r])
            chia1_r = np.array([math.sqrt(max(x["Gamma_rad"]**2 - 1.0, 1e-12)) * thv / math.sqrt(max(x["sigma_avg"], 1e-12))
                                for x, thv in zip(a1_r, th_r)])
            Pref_r = a1_r[0]["P_jet"]
            def loss_r(par):
                hv, gv = par
                if hv <= 1.01 or gv <= 1.01: return 1e9
                bt = solve_rel_hydro_twin(R_r, Kz_r, Pref_r, 4.0/3.0, hv, gv)
                return float(np.max(np.abs(np.array([x["Gamma"] for x in bt]) / Ga1_r - 1.0)))
            opt_r = minimize(loss_r, [0.175 * sig_r, max(1.5, 0.7 * Ga1_r[0])],
                             method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-5})
            h0_r, G0_r = float(opt_r.x[0]), float(opt_r.x[1])
            b1_r = solve_rel_hydro_twin(R_r, Kz_r, Pref_r, 4.0/3.0, h0_r, G0_r)
            Gb1_r = np.array([x["Gamma"] for x in b1_r])
            Pib1_r = np.array([x["Pi_ext"] for x in b1_r])
            chib1_r = np.array([x["u_z"] * thv / max(x["us"], 1e-12) for x, thv in zip(b1_r, th_r)])
            max_dG_r = float(np.max(np.abs(Gb1_r / Ga1_r - 1.0)))
            rms_dG_r = float(np.sqrt(np.mean((Gb1_r / Ga1_r - 1.0)**2)))
        agn_param_rob.append({
            "sigma_0": sig_r, "k1": k1_r, "h0": h0_r, "Gamma0": G0_r,
            "max_rel_Gamma_diff": max_dG_r, "rms_rel_Gamma_diff": rms_dG_r,
            "Pi_B1_over_A1_min": float(np.min(Pib1_r / Pia1_r)),
            "Pi_B1_over_A1_max": float(np.max(Pib1_r / Pia1_r)),
            "chi_B1_over_A1_min": float(np.min(chib1_r / chia1_r)),
            "chi_B1_over_A1_max": float(np.max(chib1_r / chia1_r)),
            "chi_A1_at_zb": float(chia1_r[22]), "chi_B1_at_zb": float(chib1_r[22]),
        })

    # Retune B1 directly to A2's Gamma_rad(z)
    def loss_b1_a2(par):
        hv, gv = par
        if hv <= 1.01 or gv <= 1.01: return 1e9
        bt = solve_rel_hydro_twin(R_arr, Kz_arr, P_jet_ref, 4.0/3.0, hv, gv)
        return float(np.max(np.abs(np.array([x["Gamma"] for x in bt]) / G_A2_vec - 1.0)))
    opt_b1_a2 = minimize(loss_b1_a2, [28.3, 3.76], method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-6})
    b1_to_a2 = solve_rel_hydro_twin(R_arr, Kz_arr, P_jet_ref, 4.0/3.0, float(opt_b1_a2.x[0]), float(opt_b1_a2.x[1]))
    G_b1a2 = np.array([x["Gamma"] for x in b1_to_a2])
    b1_matched_to_A2 = {
        "h0": float(opt_b1_a2.x[0]), "Gamma0": float(opt_b1_a2.x[1]),
        "max_rel_Gamma_diff": float(np.max(np.abs(G_b1a2 / G_A2_vec - 1.0))),
        "Pi_B1_over_A2_at_zb": float(b1_to_a2[22]["Pi_ext"] / twins_A2[22]["Pi_ext_obs"]),
        "Pi_B1_over_A2_at_10zb": float(b1_to_a2[32]["Pi_ext"] / twins_A2[32]["Pi_ext_obs"]),
        "chi_B1_at_zb": float(b1_to_a2[22]["u_z"] * th_arr[22] / max(b1_to_a2[22]["us"], 1e-12)),
    }

    # Conservative curvature bracket at z_b (K_z = 0 vs self-similar K_z)
    a1_zb_k0 = solve_rel_mhd_slice(float(R_arr[22]), curv_Kz=0.0, sigma_0=sigma_0_A1, gamma_in=1.5, sheath_mode="open", N_t=256)
    a2_zb_k0 = solve_rel_mhd_slice(float(R_arr[22]), curv_Kz=0.0, sigma_0=sigma_0_A2, gamma_in=1.5, sheath_mode="closed", s_rad=s_rad_A2, N_t=256)
    a2_kz0_bracket_zb = {
        "z": float(z_grid[22]),
        "A1_Pi_Kz0": a1_zb_k0["Pi_ext_obs"], "A2_Pi_Kz0": a2_zb_k0["Pi_ext_obs"],
        "A2_Pi_ss_over_Kz0": float(twins_A2[22]["Pi_ext_obs"] / a2_zb_k0["Pi_ext_obs"]),
        "A1_over_A2_ss": float(twins_A1[22]["Pi_ext_obs"] / twins_A2[22]["Pi_ext_obs"]),
        "A1_over_A2_Kz0": float(a1_zb_k0["Pi_ext_obs"] / a2_zb_k0["Pi_ext_obs"]),
        "A2_Rtot_over_z_Kz0": float(a2_zb_k0["R_tot"] / z_grid[22]),
    }
    print(f"  AGN (sig0,k1) robustness (5 cases): max|dG/G|={100*min(r['max_rel_Gamma_diff'] for r in agn_param_rob):.2f}..{100*max(r['max_rel_Gamma_diff'] for r in agn_param_rob):.2f}%, "
          f"Pi_B1/A1={min(r['Pi_B1_over_A1_min'] for r in agn_param_rob):.2f}..{max(r['Pi_B1_over_A1_max'] for r in agn_param_rob):.2f}x, "
          f"chi_B1(zb)={min(r['chi_B1_at_zb'] for r in agn_param_rob):.2f}..{max(r['chi_B1_at_zb'] for r in agn_param_rob):.2f} vs chi_A1(zb)={min(r['chi_A1_at_zb'] for r in agn_param_rob):.2f}..{max(r['chi_A1_at_zb'] for r in agn_param_rob):.2f}")
    print(f"  A2 K_z=0 bracket at z_b: A1/A2 widens {a2_kz0_bracket_zb['A1_over_A2_ss']:.1f}x -> {a2_kz0_bracket_zb['A1_over_A2_Kz0']:.1f}x (Rtot/z={a2_kz0_bracket_zb['A2_Rtot_over_z_Kz0']:.3f})")

    # Continuous hybrid warm-MHD family (f_P in [0, 1]) connecting retuned B1 to A1 at matched R(z), P_jet, Gamma(z)
    warm_hybrid_family = []
    for sig_w, mu_w, kth_w in [(110.0, 29.8, 27.6), (75.0, 59.6, 58.0),
                               (45.0, 83.6, 82.1), (25.0, 97.8, 96.1), (10.0, 106.2, 104.5)]:
        w_list = [solve_warm_mhd_slice(float(Rv), float(Kzv), sig_w, kth_w, mu_w, N_t=128)
                  for Rv, Kzv in zip(R_arr, Kz_arr)]
        Gw = np.array([x["Gamma"] for x in w_list])
        Piw = np.array([x["Pi_ext"] for x in w_list])
        chiw = np.array([math.sqrt(max(x["Gamma"]**2 - 1.0, 1e-12)) * thv / x["u_fm"]
                         for x, thv in zip(w_list, th_arr)])
        warm_hybrid_family.append({
            "sigma_0": sig_w, "mu_in": mu_w, "k_th": kth_w,
            "f_P_z0": w_list[0]["f_P"], "f_P_zb": w_list[22]["f_P"],
            "max_rel_Gamma_diff_vs_A1": float(np.max(np.abs(Gw / G_A1_vec - 1.0))),
            "Pi_over_A1_min": float(np.min(Piw / Pi_A1_vec)),
            "Pi_over_A1_max": float(np.max(Piw / Pi_A1_vec)),
            "chi_at_zb": float(chiw[22]),
            "I_rad_over_sqrtP_zb": w_list[22]["I_over_sqrtP"],
            "max_vir_err": float(max(x["vir_err"] for x in w_list)),
        })
    # Linear interpolation between the two bracketing sampled models (sigma_0 = 75 and 45) for chi(z_b) = 1.0
    w_hi, w_lo = warm_hybrid_family[1], warm_hybrid_family[2]
    frac_c = (1.0 - w_hi["chi_at_zb"]) / (w_lo["chi_at_zb"] - w_hi["chi_at_zb"])
    fP_interp_z0 = w_hi["f_P_z0"] + frac_c * (w_lo["f_P_z0"] - w_hi["f_P_z0"])
    fP_interp_zb = w_hi["f_P_zb"] + frac_c * (w_lo["f_P_zb"] - w_hi["f_P_zb"])
    I_interp_zb = w_hi["I_rad_over_sqrtP_zb"] + frac_c * (w_lo["I_rad_over_sqrtP_zb"] - w_hi["I_rad_over_sqrtP_zb"])
    print(f"  Warm-MHD hybrid family (5 sampled points, max|dG/G|={100*max(r['max_rel_Gamma_diff_vs_A1'] for r in warm_hybrid_family):.2f}%, "
          f"max_vir={max(r['max_vir_err'] for r in warm_hybrid_family):.2e}): "
          f"linear interpolation between sig0=75 and 45 gives chi(z_b)=1 at f_P(z0)={100*fP_interp_z0:.1f}% (f_P(zb)={100*fP_interp_zb:.1f}%, I/sqrtP={I_interp_zb:.2f})")

    diag_summary = {
        "P_jet_ref": float(P_jet_ref),
        "max_vir_err_A1": float(max(x["vir_err"] for x in twins_A1)),
        "max_vir_err_A2": float(max(x["vir_err"] for x in twins_A2)),
        "A2_max_p_ext_over_p_sheath_min": float(max(x["p_ext_over_p_sheath_min"] for x in twins_A2)),
        "A2_max_p_sheath_max_over_p_rad": float(max(x["p_sheath_max_over_p_rad"] for x in twins_A2)),
        "agn_parameter_robustness": agn_param_rob,
        "B1_matched_to_A2": b1_matched_to_A2,
        "A2_Kz0_bracket_zb": a2_kz0_bracket_zb,
        "warm_mhd_hybrid_family": {
            "models": warm_hybrid_family,
            "fP_interp_z0_at_chi1_zb": float(fP_interp_z0),
            "fP_interp_zb_at_chi1_zb": float(fP_interp_zb),
            "I_interp_zb_at_chi1_zb": float(I_interp_zb),
            "note": "Linear interpolation between the sigma_0=75 and sigma_0=45 models within this five-model sampled family at the baseline profile",
        },
        "B1_retuned_params": {
            "h0": h0_B1, "Gamma0": Gamma0_B1, "mu_h": mu_h_B1,
            "max_rel_Gamma_diff_vs_A1": b1_max_rel_G_err,
            "rms_rel_Gamma_diff_vs_A1": b1_rms_rel_G_err,
        },
        "B1_Taub_Mathews_check": {
            "Theta0": Th0_tm, "h0": float(h0_tm), "Gamma0": G0_tm, "mu_h": float(h0_tm * G0_tm),
            "max_rel_Gamma_diff_vs_A1": tm_max_rel_G_err,
            "rms_rel_Gamma_diff_vs_A1": tm_rms_rel_G_err,
            "Pi_TM_over_A1_min": float(np.min(Pi_TM_vec / Pi_A1_vec)),
            "Pi_TM_over_A1_max": float(np.max(Pi_TM_vec / Pi_A1_vec)),
            "chi_TM_at_zb": float(chi_TM_vec[22]),
            "chi_TM_at_10zb": float(chi_TM_vec[32]),
            "chi_TM_over_A1_min": float(np.min(chi_TM_vec / chi_A1_vec)),
            "chi_TM_over_A1_max": float(np.max(chi_TM_vec / chi_A1_vec)),
        },
        "A2_Gamma_match_vs_A1": {
            "max_rel_Gamma_diff_vs_A1": a2_max_rel_G_err,
            "rms_rel_Gamma_diff_vs_A1": a2_rms_rel_G_err,
        },
        "paraxial_audit": paraxial_audit,
        "parabolic_alpha_Gamma": {
            "A1_open_MHD": accel_slope([x["Gamma_rad"] for x in twins_A1], R_arr, m_par),
            "A1_open_MHD_Nz72": float(np.polyfit(np.log(R_f[m_par_f]), np.log(np.sqrt(np.array([x["Gamma_rad"] for x in a1_f_par])**2 - 1.0)), 1)[0]),
            "A2_closed_MHD": accel_slope([x["Gamma_rad"] for x in twins_A2], R_arr, m_par),
            "B1_hot_hydro": accel_slope([x["Gamma"] for x in twins_B1], R_arr, m_par),
            "B1_hot_hydro_Nz72": accel_slope([x["Gamma"] for x in b1_f], R_f, m_par_f),
            "B2_cold_hydro": accel_slope([x["Gamma"] for x in twins_B2], R_arr, m_par),
        },
        "parabolic_kappa_ext": {
            "A1_open_MHD": pext_slope([x["p_ext"] for x in twins_A1], z_grid, m_par),
            "A2_closed_MHD": pext_slope([x["p_ext"] for x in twins_A2], z_grid, m_par),
            "B1_hot_hydro": pext_slope([x["p_ext"] for x in twins_B1], z_grid, m_par),
            "B2_cold_hydro": pext_slope([x["p_ext"] for x in twins_B2], z_grid, m_par),
        },
        "parabolic_wall_impulse": {
            "thin_shell_Delta_theta": th1_impulse_min,
            "uniform_tophat_bound_0p5_Delta_theta": 0.5 * th1_impulse_min,
            "A1_Nz36": imp_A1_36, "A1_Nz72": imp_A1_72,
            "A1_curv_bound_Nz36": imp_A1_curv_36,
            "A1_zeta_M_range": [float(min(a1_zetas)), float(max(a1_zetas))],
            "A2_obs_Nz36": imp_A2_obs_36, "A2_tot_Nz36": imp_A2_tot_36,
            "A2_curv_bound_tot_Nz36": imp_A2_curv_tot_36,
            "B1_Nz36": imp_B1_36, "B1_Nz72": imp_B1_72, "B1_curv_bound_Nz36": imp_B1_curv_36,
            "B2_Nz36": imp_B2_36, "B2_Nz72": imp_B2_72, "B2_curv_bound_Nz36": imp_B2_curv_36,
        },
        "break_diagnostics_z1e4": {
            "A1": twins_A1[22], "A2": twins_A2[22], "B1": twins_B1[22], "B2": twins_B2[22]
        }
    }

    results["degenerate_twins"] = {
        "profile_params": {"profile_form": "0.5*R_b*((z/z_b)^k1 + z/z_b)", "k1": k1_c, "k2": k2_c, "z_b": z_b, "R_b": R_b},
        "A1": twins_A1, "A2": twins_A2, "B1": twins_B1, "B1_TM": twins_B1_TM, "B2": twins_B2,
        "summary": diag_summary
    }

    print("\n" + "=" * 78)
    print("MODULE 3: BALANCED EXACT FINITE-MA^2 ROTATING MHD YSO EQUILIBRIA (HH 212)")
    print("=" * 78)

    AU = 1.495978707e13
    z_yso = np.array([50.0, 150.0, 500.0, 1000.0, 3000.0, 10000.0])
    z_by, R_by, k1_y = 500.0, 34.0, 0.55
    u_y = z_yso / z_by
    uk_y = u_y**k1_y
    R_yso = 0.5 * R_by * (uk_y + u_y)
    ke_y = (k1_y * uk_y + u_y) / (uk_y + u_y)
    Kz_yso = (k1_y * (1.0 - k1_y) / (z_yso**2)) * (uk_y / (uk_y + u_y))
    v_min_y, v_inf_y, z_a_y, p_v_y = 45.0, 145.0, 500.0, 0.85
    q_v = (z_yso / z_a_y)**p_v_y
    vz_yso = v_inf_y - (v_inf_y - v_min_y) / (1.0 + q_v)
    dvz_dz_cgs = ((v_inf_y - v_min_y) * 1e5) * p_v_y * q_v / (((1.0 + q_v)**2) * (z_yso * AU))

    yso_meta, yso_Y1, yso_Y2, yso_Y3 = solve_balanced_yso_hh212(
        z_yso, R_yso, ke_y, Kz_yso, vz_yso, dvz_dz_cgs,
        Mdot=1e-6, r0_launch=0.05, M_star=0.15, lever_arm_sq=10.0,
        cs_iso_kms=3.0, s_rad_closed=0.65, N_t=256
    )

    # 4-level convergence check (N_t = 64, 128, 256, 512) for exact finite-M_A^2 HH 212 MHD
    Msun = 1.98847e33
    yr = 3.15576e7
    Mdot_cgs = yso_meta["Mdot_Msun_yr"] * Msun / yr
    rA_cm = yso_meta["rA_au"] * AU
    conv_yso = []
    for mode, sr_y in [("open", 1.0), ("closed", yso_meta["s_rad_closed"])]:
        for idx_c in [2, 5]:
            rows_yc = []
            for Nt in [64, 128, 256, 512]:
                rc = solve_nr_yso_mhd_slice(
                    R_yso[idx_c] * AU, z_yso[idx_c] * AU, ke_y[idx_c], Kz_yso[idx_c] / (AU**2),
                    vz_yso[idx_c] * 1e5, dvz_dz_cgs[idx_c],
                    yso_meta["Psi0_Gcm2"], Mdot_cgs, yso_meta["Omega0_s"], rA_cm,
                    yso_meta["cs_iso_kms"] * 1e5, sheath_mode=mode, s_rad=sr_y, N_t=Nt
                )
                rows_yc.append({
                    "N_t": Nt, "p_ext_cgs": rc["p_ext_cgs"], "R_tot_au": rc["R_tot_au"],
                    "p_ax_over_ext": rc["p_ax_over_ext"], "vir_err": rc["vir_err"]
                })
            conv_yso.append({"mode": mode, "z_au": float(z_yso[idx_c]), "rows": rows_yc})
            print(f"  [YSO Conv {mode:6s} z={z_yso[idx_c]:5.0f} AU] vir(64..512) = "
                  + " -> ".join(f"{r['vir_err']:.2e}" for r in rows_yc))

    for y1, y2, y3 in zip(yso_Y1, yso_Y2, yso_Y3):
        print(f"  [HH 212 Exact-MHD] z={y1['z_au']:6.0f} AU (R={y1['R_rad_au']:5.1f}, vz={y1['v_z_kms']:5.1f}): "
              f"p_ext(Y1/Y2/Y3)={y1['p_ext_cgs']:.2e}/{y2['p_ext_cgs']:.2e}/{y3['p_ext_cgs']:.2e}, "
              f"pax/ext(Y1/Y2)={y1['p_ax_over_ext']:.2e}/{y2['p_ax_over_ext']:.2e}, "
              f"vphi(Y1)={y1['vphi_rad_kms']:.2f}, rot%(Y1/Y2)={100*y1['vir_rot_frac']:.0f}/{100*y2['vir_rot_frac']:.0f}, "
              f"chi(Y1/Y2/Y3)={y1['chi_fm']:.2f}/{y2['chi_fm']:.2f}/{y3['Ms_theta']:.2f}, "
              f"vir(Y1/Y2)={y1['vir_err']:.1e}/{y2['vir_err']:.1e}")

    results["verification_and_convergence"] = {
        "N_t_convergence": conv_nt,
        "YSO_N_t_convergence": conv_yso,
        "lyubarsky_limit": {
            "sigma0_1000": {"rows": lyub_rows, "slope_pR": sl_p_lyub_1k, "slope_GR": sl_G_lyub_1k},
            "sigma0_10000": {"rows": lyub_10k, "slope_pR": sl_p_lyub_10k, "slope_GR": sl_G_lyub_10k},
        },
        "hydro_limits": {"hot_slope_pR": sl_p_hot, "hot_slope_GR": sl_G_hot,
                         "cold_slope_pR": sl_p_cold, "cold_slope_GR": sl_G_cold},
        "theorem1_minimax_table": th1_checks
    }

    # HH 212 9-point parameter-sensitivity check (c_s in {1.5, 3.0, 5.0} km/s, lambda in {5, 10, 15}) at z = 500 AU
    yso_sens = []
    idx_500 = 2
    vK0_cgs = yso_meta["vK0_kms"] * 1e5
    r0_cgs = yso_meta["r0_launch_au"] * AU
    th_500 = ke_y[idx_500] * R_yso[idx_500] / z_yso[idx_500]
    for cs_k in [1.5, 3.0, 5.0]:
        for lam_s in [5.0, 10.0, 15.0]:
            rA_s = math.sqrt(lam_s) * r0_cgs
            Psi0_s = rA_s * math.sqrt(Mdot_cgs * vK0_cgs)
            s1 = solve_nr_yso_mhd_slice(
                R_yso[idx_500] * AU, z_yso[idx_500] * AU, ke_y[idx_500], Kz_yso[idx_500] / (AU**2),
                vz_yso[idx_500] * 1e5, dvz_dz_cgs[idx_500],
                Psi0_s, Mdot_cgs, yso_meta["Omega0_s"], rA_s, cs_k * 1e5,
                sheath_mode="open", s_rad=1.0, N_t=256)
            s2 = solve_nr_yso_mhd_slice(
                R_yso[idx_500] * AU, z_yso[idx_500] * AU, ke_y[idx_500], Kz_yso[idx_500] / (AU**2),
                vz_yso[idx_500] * 1e5, dvz_dz_cgs[idx_500],
                Psi0_s, Mdot_cgs, yso_meta["Omega0_s"], rA_s, cs_k * 1e5,
                sheath_mode="closed", s_rad=yso_meta["s_rad_closed"], N_t=256)
            rho_h = Mdot_cgs / (math.pi * ((R_yso[idx_500] * AU)**2) * (vz_yso[idx_500] * 1e5))
            p_y3_s = (rho_h * ((cs_k * 1e5)**2)
                      + 0.25 * rho_h * ((vz_yso[idx_500] * 1e5)**2) * ((R_yso[idx_500] * AU)**2) * (Kz_yso[idx_500] / (AU**2))
                      - 0.25 * rho_h * (ke_y[idx_500] / (z_yso[idx_500] * AU)) * ((R_yso[idx_500] * AU)**2) * (vz_yso[idx_500] * 1e5) * dvz_dz_cgs[idx_500])
            yso_sens.append({
                "cs_kms": cs_k, "lever_arm_sq": lam_s,
                "Y1_over_Y3": float(s1["p_ext_cgs"] / p_y3_s),
                "Y1_over_Y2": float(s1["p_ext_cgs"] / s2["p_ext_cgs"]),
                "Y2_over_Y3": float(s2["p_ext_cgs"] / p_y3_s),
                "Y1_rot_frac": s1["vir_rot_frac"], "Y2_rot_frac": s2["vir_rot_frac"],
                "Y1_chi_fm": float((vz_yso[idx_500] / s1["vfm_rad_kms"]) * th_500),
                "Y2_chi_fm": float((vz_yso[idx_500] / s2["vfm_rad_kms"]) * th_500),
                "Y3_Ms_theta": float((vz_yso[idx_500] / cs_k) * th_500),
                "Y1_MA2_min": s1["MA2_min"], "Y2_MA2_min": s2["MA2_min"],
                "Y1_vir_err": s1["vir_err"], "Y2_vir_err": s2["vir_err"],
            })

    # HH 212 a posteriori flux-coordinate audit (omitted dBz/dz and exact vs self-similar flux surfaces)
    def yso_prof_eval(z_a):
        u_a = z_a / z_by; uk_a = u_a**k1_y
        R_a = 0.5 * R_by * (uk_a + u_a)
        ke_a = (k1_y * uk_a + u_a) / (uk_a + u_a)
        Kz_a = (k1_y * (1.0 - k1_y) / (z_a**2)) * (uk_a / (uk_a + u_a))
        qv_a = (z_a / z_a_y)**p_v_y
        vz_a = v_inf_y - (v_inf_y - v_min_y) / (1.0 + qv_a)
        dvz_a = ((v_inf_y - v_min_y) * 1e5) * p_v_y * qv_a / (((1.0 + qv_a)**2) * (z_a * AU))
        return R_a, ke_a, Kz_a, vz_a, dvz_a

    s_aud_y = np.linspace(0.0, 1.0, 401)
    eta0_y = Mdot_cgs / (2.0 * math.pi * yso_meta["Psi0_Gcm2"])
    yso_paraxial_audit = {}
    for mode_a, sr_a in [("Y1_open", 1.0), ("Y2_closed", yso_meta["s_rad_closed"])]:
        m_key = "open" if mode_a == "Y1_open" else "closed"
        rows_ya = []
        for z0_a in [150.0, 500.0, 1000.0, 3000.0]:
            eps_a = 0.02
            tri = []
            for z_q in (z0_a * (1.0 - eps_a), z0_a, z0_a * (1.0 + eps_a)):
                R_q, ke_q, Kz_q, vz_q, dvz_q = yso_prof_eval(z_q)
                res_q, sp_q, rp_q, Bp_q = solve_nr_yso_mhd_slice(
                    R_q * AU, z_q * AU, ke_q, Kz_q / (AU**2), vz_q * 1e5, dvz_q,
                    yso_meta["Psi0_Gcm2"], Mdot_cgs, yso_meta["Omega0_s"], rA_cm,
                    yso_meta["cs_iso_kms"] * 1e5, sheath_mode=m_key, s_rad=sr_a, N_t=256,
                    return_profile=True)
                tri.append((res_q, np.interp(s_aud_y, sp_q, rp_q), np.interp(s_aud_y, sp_q, Bp_q)))
            dz_a = eps_a * z0_a * AU
            r_m, r_0, r_p = tri[0][1], tri[1][1], tri[2][1]
            B_m, B_0, B_p = tri[0][2], tri[1][2], tri[2][2]
            rp_z = (r_p - r_m) / (2.0 * dz_a)
            rpp_z = (r_p - 2.0 * r_0 + r_m) / (dz_a**2)
            dB_dz = (B_p - B_m) / (2.0 * dz_a)
            R_0, ke_0, Kz_0, vz_0, dvz_0 = yso_prof_eval(z0_a)
            vz_0c = vz_0 * 1e5; Kz_0c = Kz_0 / (AU**2); RpR_0 = ke_0 / (z0_a * AU)
            m_arr = eta0_y * vz_0c - B_0 / (4.0 * math.pi)
            lhs_a = ((tri[1][0]["R_tot_au"] * AU)**2) * tri[1][0]["p_ext_cgs"]
            I_ex_c = yso_meta["Psi0_Gcm2"] * float(np.trapezoid((-r_0 * rpp_z) * m_arr, s_aud_y))
            I_ss_c = yso_meta["Psi0_Gcm2"] * float(np.trapezoid((Kz_0c * (r_0**2)) * m_arr, s_aud_y))
            I_ex_av = -yso_meta["Psi0_Gcm2"] * float(np.trapezoid((r_0 * rp_z) * eta0_y * dvz_0, s_aud_y))
            I_ss_av = -yso_meta["Psi0_Gcm2"] * float(np.trapezoid((RpR_0 * (r_0**2)) * eta0_y * dvz_0, s_aud_y))
            I_dB = yso_meta["Psi0_Gcm2"] * float(np.trapezoid((r_0 * rp_z) * (dB_dz / (4.0 * math.pi)), s_aud_y))
            rows_ya.append({
                "z_au": z0_a,
                "omitted_dBz_over_lhs": float(I_dB / lhs_a),
                "total_non_selfsim_diff_over_lhs": float((I_ex_c + I_ex_av + I_dB - I_ss_c - I_ss_av) / lhs_a),
            })
        yso_paraxial_audit[mode_a] = {
            "rows": rows_ya,
            "max_abs_omitted_dBz_over_lhs": float(max(abs(r["omitted_dBz_over_lhs"]) for r in rows_ya)),
            "max_abs_total_diff_over_lhs": float(max(abs(r["total_non_selfsim_diff_over_lhs"]) for r in rows_ya)),
        }
    print(f"  [HH 212 Sensitivity z=500 AU (9 cases)] Y1/Y3={min(r['Y1_over_Y3'] for r in yso_sens):.2f}..{max(r['Y1_over_Y3'] for r in yso_sens):.2f}x, "
          f"Y1/Y2={min(r['Y1_over_Y2'] for r in yso_sens):.2f}..{max(r['Y1_over_Y2'] for r in yso_sens):.2f}x, "
          f"chi_Y1/Y2<={max(r['Y2_chi_fm'] for r in yso_sens):.2f} vs Ms_th>={min(r['Y3_Ms_theta'] for r in yso_sens):.2f}")
    print(f"  [HH 212 Paraxial Audit] max|dBz|/LHS: Y1={yso_paraxial_audit['Y1_open']['max_abs_omitted_dBz_over_lhs']:.2e}, "
          f"Y2={yso_paraxial_audit['Y2_closed']['max_abs_omitted_dBz_over_lhs']:.2e}; "
          f"max|total_diff|/LHS: Y1={100*yso_paraxial_audit['Y1_open']['max_abs_total_diff_over_lhs']:.2f}%, "
          f"Y2={100*yso_paraxial_audit['Y2_closed']['max_abs_total_diff_over_lhs']:.2f}%")

    # HH 212 s_rad sensitivity (0.50, 0.65, 0.80 at z=500 & 10000 AU) + magneto-centrifugal energy check
    v_inf_BP_kms = math.sqrt(2.0 * yso_meta["lever_arm_sq"] - 3.0) * yso_meta["vK0_kms"]
    E_BP_cgs = (yso_meta["lever_arm_sq"] - 1.5) * (vK0_cgs**2)
    yso_energy_audit = {"v_inf_BP_kms": float(v_inf_BP_kms), "Y1_rows": []}
    for y1r in yso_Y1:
        E_poynt = yso_meta["Omega0_s"] * (y1r["R_rad_au"] * AU) * (y1r["Bphi_rad_mG"] * 1e-3) / (4.0 * math.pi * eta0_y)
        E_kin = 0.5 * ((y1r["v_z_kms"] * 1e5)**2 + (y1r["vphi_rad_kms"] * 1e5)**2)
        yso_energy_audit["Y1_rows"].append({
            "z_au": y1r["z_au"], "sigma_edge": float(E_poynt / E_kin),
            "Etot_over_EBP": float((E_kin + E_poynt) / E_BP_cgs),
        })

    yso_srad_sens = []
    for idx_sr in [2, 5]:
        th_sr = ke_y[idx_sr] * R_yso[idx_sr] / z_yso[idx_sr]
        p1_sr = yso_Y1[idx_sr]["p_ext_cgs"]
        for sr_v in [0.50, 0.65, 0.80]:
            s2_sr = solve_nr_yso_mhd_slice(
                R_yso[idx_sr] * AU, z_yso[idx_sr] * AU, ke_y[idx_sr], Kz_yso[idx_sr] / (AU**2),
                vz_yso[idx_sr] * 1e5, dvz_dz_cgs[idx_sr],
                yso_meta["Psi0_Gcm2"], Mdot_cgs, yso_meta["Omega0_s"], rA_cm,
                yso_meta["cs_iso_kms"] * 1e5, sheath_mode="closed", s_rad=sr_v, N_t=256)
            yso_srad_sens.append({
                "z_au": float(z_yso[idx_sr]), "s_rad": sr_v,
                "Y1_over_Y2": float(p1_sr / s2_sr["p_ext_cgs"]),
                "Rtot_over_Rrad": s2_sr["Rtot_over_Rrad"],
                "Rtot_over_z": s2_sr["Rtot_over_z"],
                "chi_fm": float((vz_yso[idx_sr] / s2_sr["vfm_rad_kms"]) * th_sr),
                "MA2_min": s2_sr["MA2_min"], "vir_err": s2_sr["vir_err"],
            })

    results["yso_hh212"] = {
        "meta": yso_meta,
        "velocity_profile": "v_inf - (v_inf - v_min) / (1 + (z/z_a)^p), v_min=45, v_inf=145 km/s, z_a=500 AU, p=0.85",
        "Y1_open_mhd": yso_Y1,
        "Y2_closed_mhd": yso_Y2,
        "Y3_isothermal_hydro": yso_Y3,
        "sensitivity_z500": yso_sens,
        "s_rad_sensitivity": yso_srad_sens,
        "energy_audit": yso_energy_audit,
        "paraxial_audit": yso_paraxial_audit,
    }

    print("\n" + "=" * 78)
    print("MODULE 4: STRAIGHT-CONE CURVE COMPARISON FOR 12 AGN BROKEN POWER-LAW FITS")
    print("=" * 78)

    # Tuple format:
    # (name, ref, r_min, r_max, r_shift, k1, k1_err_minus, k1_err_plus,
    #  k2, k2_err_minus, k2_err_plus, db_pc, zb_pc, range_illustrative, note)
    obs_sample = [
        ("0111+021", "Kovalev+20 (1907.01485)", 0.2, 1.5, 0.157, 0.497, 0.077, 0.077, 0.934, 0.054, 0.054, 0.28, 27.31, False, "K20 T2/T4 exact range & fit"),
        ("0238-084 (NGC 1052)", "Kovalev+20 (1907.01485)", 0.3, 2.5, 0.740, 0.391, 0.048, 0.048, 1.052, 0.081, 0.081, 0.05, 0.49, False, "Large core-shift r0=0.740 mas"),
        ("0415+379 (3C 111)", "Kovalev+20 (1907.01485)", 0.2, 6.0, 0.044, 0.468, 0.026, 0.026, 1.175, 0.046, 0.046, 0.74, 29.00, False, "Longest Kovalev+20 span (24.8x apex)"),
        ("0430+052 (3C 120)", "Kovalev+20 (1907.01485)", 0.2, 2.0, 0.188, 0.556, 0.070, 0.070, 1.131, 0.027, 0.027, 0.29, 5.77, False, "Apex span 5.6x (core 10x)"),
        ("0815-094", "Kovalev+20 (1907.01485)", 0.2, 1.0, 0.163, 0.527, 0.044, 0.044, 1.032, 0.049, 0.049, None, None, False, "Apex span 3.2x"),
        ("1133+704 (Mrk 180)", "Kovalev+20 (1907.01485)", 0.3, 1.5, 0.069, 0.528, 0.040, 0.040, 0.828, 0.047, 0.047, 0.50, 14.80, False, "Apex span 4.3x; outer k2=0.828"),
        ("1514+004", "Kovalev+20 (1907.01485)", 0.2, 3.5, 0.189, 0.564, 0.048, 0.048, 0.886, 0.022, 0.022, 0.34, 13.10, False, "Apex span 9.5x"),
        ("1637+826 (NGC 6251)", "Kovalev+20 (1907.01485)", 0.2, 3.0, 0.204, 0.506, 0.041, 0.041, 0.730, 0.029, 0.029, 0.16, 3.30, False, "Apex span 7.9x; outer k2=0.730"),
        ("1807+698 (3C 371)", "Kovalev+20 (1907.01485)", 0.2, 1.4, 0.133, 0.388, 0.087, 0.087, 1.023, 0.025, 0.025, 0.25, 12.83, False, "Apex span 4.6x"),
        ("2200+420 (BL Lac)", "Kovalev+20 (1907.01485)", 0.9, 2.0, 0.067, 0.537, 0.057, 0.057, 1.124, 0.009, 0.009, 0.95, 24.57, False, "Apex span 2.1x"),
        ("M87 (1228+126)", "Asada+12 (1110.1793); break K20 T4/N19", 200.0, 2.5e5, 0.0, 1.0/1.73, 1.0/1.73 - 1.0/1.78, 1.0/1.68 - 1.0/1.73, 1.0/0.96, 1.0/0.96 - 1.0/1.06, 1.0/0.86 - 1.0/0.96, 1.20, 43.41, True, "A12 a1=1.73+-0.05, a2=0.96+-0.10; illustrative inner endpoint ~200 r_s from Fig. 2 to ~2.5e5 r_s"),
        ("3C 273", "Okino+22 (2112.12233)", 1.0e5, 4.0e6, 0.0, 0.66, 0.05, 0.04, 1.28, 0.05, 0.08, None, None, True, "O22 Sec. 3.4 upstream single-PL fit z<4e6 R_s (4e6-1e7 R_s excluded); illustrative text inner bound ~1e5 R_s (Fig. 6 innermost 86 GHz pt 1.62e5 R_s -> U=24.7, eps=12.99%)"),
    ]

    obs_classified = []
    for (name, ref, r0_min, r1_max, r_shift, k1, k1em, k1ep, k2, k2em, k2ep, db_pc, zb_pc, rng_ill, note) in obs_sample:
        U_core = r1_max / r0_min
        U_apex = (r1_max + r_shift) / (r0_min + r_shift)
        k_bal_lb_apex = ballistic_k_min(U_apex, k1)
        eps_cone_core = minimax_straight_cone_error(U_core, k1)
        eps_cone_apex = minimax_straight_cone_error(U_apex, k1)
        k1_grid_1s = np.linspace(max(k1 - k1em, 0.05), min(k1 + k1ep, 0.99), 21)
        eps_ap_1s = [minimax_straight_cone_error(U_apex, float(kv)) for kv in k1_grid_1s] + [eps_cone_apex]
        U_max_10 = max_cone_curve_span(k1, 0.10)
        U_max_05 = max_cone_curve_span(k1, 0.05)
        theta_b_rad = (0.5 * db_pc / zb_pc) if (db_pc is not None and zb_pc is not None) else None
        Gamma_1 = (zb_pc / (0.5 * db_pc)) if (db_pc is not None and zb_pc is not None) else None
        if eps_cone_apex > 0.10:
            curve_band = "Curve diff. >10%"
        elif eps_cone_apex > 0.05:
            curve_band = "Curve diff. 5-10%"
        else:
            curve_band = "Curve diff. <5%"
        obs_classified.append({
            "source": name, "ref": ref,
            "r_min_input": float(r0_min), "r_max_input": float(r1_max),
            "range_is_illustrative": bool(rng_ill),
            "U_core": float(U_core), "U_apex": float(U_apex), "r0_shift": float(r_shift),
            "k1": float(k1), "k1_err_minus": float(k1em), "k1_err_plus": float(k1ep),
            "k2": float(k2), "k2_err_minus": float(k2em), "k2_err_plus": float(k2ep),
            "k_bal_min_apex": float(k_bal_lb_apex),
            "eps_cone_core_pct": float(100.0 * eps_cone_core),
            "eps_cone_apex_pct": float(100.0 * eps_cone_apex),
            "eps_cone_apex_1sigma_pct": [float(100.0 * min(eps_ap_1s)), float(100.0 * max(eps_ap_1s))],
            "U_max_5pct": float(U_max_05), "U_max_10pct": float(U_max_10),
            "theta_break_deg": float(math.degrees(theta_b_rad)) if theta_b_rad is not None else None,
            "Gamma_1_break": float(Gamma_1) if Gamma_1 is not None else None,
            "curve_comparison_band": curve_band,
            "note": note
        })
        th_str = f"{math.degrees(theta_b_rad):4.2f} deg (1/th={Gamma_1:4.1f})" if theta_b_rad is not None else "   N/A           "
        print(f"  {name:20s}: U_ap={U_apex:6.1f} (Uc={U_core:6.1f}), k1={k1:.3f}, eps_ap={100*eps_cone_apex:5.2f}% "
              f"(1s [{100*min(eps_ap_1s):5.2f},{100*max(eps_ap_1s):5.2f}]%), th_b={th_str} | {curve_band}")

    th_0323 = 0.5 * 1.16 / 106.07
    results["extra_verified_benchmarks"] = {
        "1H_0323+342_Kovalev20_T4": {
            "d_break_pc": 1.16, "r_break_deproj_pc": 106.07,
            "theta_break_deg": float(math.degrees(th_0323)),
            "Gamma_1_break": float(1.0 / th_0323),
            "stationary_feature": True
        },
        "M87_Nokhrina19_Kovalev20_T4_variant": {
            "k1": 0.57, "k2": 0.90, "r_min_pc_illustrative": 0.1, "r_break_deproj_pc": 43.41,
            "U_illustrative": float(43.41 / 0.1),
            "eps_cone_pct": float(100.0 * minimax_straight_cone_error(43.41 / 0.1, 0.57)),
            "d_break_pc": 1.20, "theta_break_deg": float(math.degrees(0.5 * 1.20 / 43.41)),
            "Gamma_1_break": float(1.0 / (0.5 * 1.20 / 43.41)),
        },
        "M87_Asada12_Nakamura18_span_variant": {
            "k1": float(1.0 / 1.73), "z_range_rg": [400.0, 4.0e5], "U_illustrative": 1000.0,
            "eps_cone_pct": float(100.0 * minimax_straight_cone_error(1000.0, 1.0 / 1.73)),
            "eps_cone_1sigma_pct": [
                float(100.0 * minimax_straight_cone_error(1000.0, 1.0 / 1.68)),
                float(100.0 * minimax_straight_cone_error(1000.0, 1.0 / 1.78)),
            ],
        },
        "3C273_Okino22_Fig6_innermost_pt_variant": {
            "k1": 0.66, "k1_err_minus": 0.05, "k1_err_plus": 0.04,
            "z_min_Rs_fig6": 1.62e5, "z_max_Rs_upstream_cut": 4.0e6,
            "U_fig6": float(4.0e6 / 1.62e5),
            "eps_cone_pct": float(100.0 * minimax_straight_cone_error(4.0e6 / 1.62e5, 0.66)),
            "eps_cone_1sigma_pct": [
                float(100.0 * minimax_straight_cone_error(4.0e6 / 1.62e5, 0.70)),
                float(100.0 * minimax_straight_cone_error(4.0e6 / 1.62e5, 0.61)),
            ],
            "joint_broken_pl": {"a_u": 0.67, "a_u_err_minus": 0.04, "a_u_err_plus": 0.02,
                                "a_d": 1.31, "a_d_err_minus": 0.06, "a_d_err_plus": 0.10,
                                "z_b_Rs": 1.1e7, "excluded_zone_Rs": [4.0e6, 1.0e7]},
        },
        "NGC_315_Park24_2408.09069": {
            "M_BH_Msun": 2.08e9, "break_Rg_approx": 1e5,
            "sub_Bondi_break": True, "limb_brightened_parsec_scale": True,
            "note": "Direct observational evidence for spine-sheath / radiating-layer distinction (Theorem 2 / Twin A2)"
        }
    }
    results["observational_curve_comparison"] = obs_classified

    json_path = os.path.join(out_dir, "results_data.json")
    with open(json_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved complete numerical results to {json_path}")

    make_figures(results, out_dir)
    print(f"Total runtime: {time.time() - t0:.2f}s")


def make_figures(results, out_dir):
    # Figure 1: Matched-Width, Matched-Power Relativistic AGN Twin Models
    dt = results["degenerate_twins"]
    z = np.array([x["z"] for x in dt["A1"]])
    R = np.array([x["R_rad"] for x in dt["A1"]])
    b1p = dt["summary"]["B1_retuned_params"]

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.6), constrained_layout=True)

    # Panel (a): Matched observed width R_obs(z) + unseen A2 return sheath R_tot(z)
    axes[0, 0].loglog(z, R, "k-", lw=2.5, label=r"Observed $R_{\rm obs}(z)$ (all 4 models identical)")
    axes[0, 0].loglog(z, [x["R_tot"] for x in dt["A2"]], "C2--", lw=2.2, label=r"A2 unseen sheath $R_{\rm tot}(z)$ ($I(R_{\rm tot})=0$)")
    axes[0, 0].axvline(1e4, color="gray", ls=":", lw=1.3, label=r"Collimation break $z_b = 10^4\,R_L$")
    axes[0, 0].set_xlabel(r"Altitude $z / R_L$")
    axes[0, 0].set_ylabel(r"Jet Radius $R / R_L$")
    axes[0, 0].set_title(r"(a) Matched Width $R_{\rm obs}(z)$ & Unseen Return Sheath")
    axes[0, 0].legend(fontsize=8.2, loc="upper left")
    axes[0, 0].grid(True, alpha=0.3)

    # Panel (b): Diagnostic 1 — Scale-invariant external pressure-to-power ratio Pi_ext(z)
    axes[0, 1].loglog(z, [x["Pi_ext_obs"] for x in dt["A1"]], "C0-", lw=2.2, label=r"A1: Open Poynting MHD ($\sigma_0=150$)")
    axes[0, 1].loglog(z, [x["Pi_ext_obs"] for x in dt["A2"]], "C2-", lw=2.2, label=r"A2: Closed Spine-Sheath MHD ($s_{\rm rad}=0.30$)")
    axes[0, 1].loglog(z, [x["Pi_ext"] for x in dt["B1"]], "C3--", lw=2.2, label=r"B1: Retuned Hot Hydro ($h_0=%.1f,\Gamma_0=%.2f$)" % (b1p["h0"], b1p["Gamma0"]))
    axes[0, 1].loglog(z, [x["Pi_ext"] for x in dt["B2"]], "C1-.", lw=2.2, label=r"B2: Cold Supersonic Hydro ($\sigma=0, \Gamma_0=15$)")
    axes[0, 1].axvline(1e4, color="gray", ls=":", lw=1.3)
    axes[0, 1].set_xlabel(r"Altitude $z / R_L$")
    axes[0, 1].set_ylabel(r"$\Pi_{\rm ext}^{\rm obs} = \pi R_{\rm obs}^2 p_{\rm ext} c / P_{\rm jet}$")
    axes[0, 1].set_title(r"(b) External Pressure $\Pi_{\rm ext}^{\rm obs}$ (A1 $\approx$ B1; A2 $7$–$25\times$ Lower, $z \geq z_b$)")
    axes[0, 1].legend(fontsize=7.9, loc="lower left")
    axes[0, 1].grid(True, alpha=0.3)

    # Panel (c): Diagnostic 2 — Bulk Lorentz factor Gamma(z)
    axes[1, 0].loglog(z, [x["Gamma_rad"] for x in dt["A1"]], "C0-", lw=2.4, label=r"A1: Open MHD ($\alpha_\Gamma=%.2f$)" % dt["summary"]["parabolic_alpha_Gamma"]["A1_open_MHD"])
    axes[1, 0].loglog(z, [x["Gamma_rad"] for x in dt["A2"]], "C2:", lw=2.2, label=r"A2: Closed MHD spine ($\alpha_\Gamma=%.2f$)" % dt["summary"]["parabolic_alpha_Gamma"]["A2_closed_MHD"])
    axes[1, 0].loglog(z, [x["Gamma"] for x in dt["B1"]], "C3--", lw=2.2, label=r"B1: Retuned Hot Hydro ($\max|\Delta\Gamma/\Gamma|=%.1f\%%$)" % (100.0 * b1p["max_rel_Gamma_diff_vs_A1"]))
    axes[1, 0].loglog(z, [x["Gamma"] for x in dt["B2"]], "C1-.", lw=2.2, label=r"B2: Cold Hydro ($\Gamma\approx 15$–$16$, $\alpha_\Gamma=%.2f$)" % dt["summary"]["parabolic_alpha_Gamma"]["B2_cold_hydro"])
    axes[1, 0].axvline(1e4, color="gray", ls=":", lw=1.3)
    axes[1, 0].set_xlabel(r"Altitude $z / R_L$")
    axes[1, 0].set_ylabel(r"Bulk Lorentz Factor $\Gamma(z)$")
    axes[1, 0].set_title(r"(c) Bulk Acceleration $\Gamma(z)$: Retuned B1 Matches A1 to $\leq 2.7\%$")
    axes[1, 0].legend(fontsize=7.9, loc="lower right")
    axes[1, 0].grid(True, alpha=0.3)

    # Panel (d): Diagnostics 3 & 4 — Local Mach-angle diagnostic chi & current proxy I_rad/sqrt(P_jet)
    ax_d = axes[1, 1]
    ax_d.loglog(z, [x["chi_mach"] for x in dt["A1"]], "C0-", lw=2.2, label=r"A1: $\chi = u_z\theta_j/\sqrt{\sigma}$")
    ax_d.loglog(z, [x["chi_mach"] for x in dt["A2"]], "C2:", lw=2.0, label=r"A2: $\chi$ (closed MHD)")
    ax_d.loglog(z, [x["chi_mach"] for x in dt["B1"]], "C3--", lw=2.2, label=r"B1: $\chi = u_z\theta_j/u_s$ ($\chi > 1$ before $z_b$)")
    ax_d.loglog(z, [x["I_rad_over_sqrtP"] for x in dt["A1"]], "C4-.", lw=2.0, label=r"A1: $I_{\rm rad}/\sqrt{P_{\rm jet}}$ (B1/B2 $\equiv 0$)")
    ax_d.loglog(z, [x["I_rad_over_sqrtP"] for x in dt["A2"]], "C2-.", lw=2.0, label=r"A2: $I_{\rm rad}/\sqrt{P_{\rm jet}}$ (closed sheath)")
    ax_d.axhline(1.0, color="k", ls="--", lw=1.1, alpha=0.7)
    ax_d.axvline(1e4, color="gray", ls=":", lw=1.3)
    ax_d.set_ylim(0.04, 8.5)
    ax_d.set_xlabel(r"Altitude $z / R_L$")
    ax_d.set_ylabel(r"Local Mach-angle $\chi = u_z\theta_j / u_w$ and $I_{\rm rad}/\sqrt{P_{\rm jet}}$")
    ax_d.set_title(r"(d) Breaking A1 vs. B1: Local Mach-Angle $\chi$ & Current $I_{\rm rad}$")
    ax_d.legend(fontsize=7.6, loc="upper left")
    ax_d.grid(True, alpha=0.3)

    fig.savefig(os.path.join(out_dir, "fig1_degenerate_twins_diagnostics.png"), dpi=160)
    plt.close(fig)

    # Figure 2: Theorem 1 Straight-Cone vs. Power-Law Curve Comparison (12 AGN) + Balanced Rotating MHD HH 212 Equilibria
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.9), constrained_layout=True)
    ks = np.linspace(0.32, 0.85, 120)
    for eps, col, ls in [(0.05, "C0", "-"), (0.10, "C3", "--"), (0.15, "C2", "-.")]:
        Ums = [max_cone_curve_span(k, eps) for k in ks]
        axes[0].semilogy(ks, Ums, color=col, ls=ls, lw=2.0, label=f"Minimax cone diff. $\\varepsilon={int(100*eps)}\\%$")

    label_offsets = {
        "M87 (1228+126)": (7, -4),
        "3C 273": (7, 2),
        "0415+379 (3C 111)": (-36, -12),
        "2200+420 (BL Lac)": (6, -4),
        "0238-084 (NGC 1052)": (6, -4),
        "1514+004": (6, 2),
        "0815-094": (-44, -9),
    }
    for row in results["observational_curve_comparison"]:
        is_star = row["range_is_illustrative"]
        mk = "*" if is_star else "o"
        ms = 10 if is_star else 6
        col = "C1" if row["eps_cone_apex_pct"] < 5.0 else ("C4" if row["eps_cone_apex_pct"] < 10.0 else "k")
        if row["r0_shift"] > 0:
            axes[0].plot([row["k1"], row["k1"]], [row["U_core"], row["U_apex"]], color="gray", lw=0.9, alpha=0.6)
            axes[0].plot(row["k1"], row["U_core"], "o", ms=3.5, mfc="none", mec="gray", alpha=0.7)
        axes[0].plot(row["k1"], row["U_apex"], mk, ms=ms, color=col, zorder=5)
        if row["source"] in label_offsets:
            if row["source"] == "3C 273":
                short = "3C 273*"
            elif "M87" in row["source"]:
                short = "M87*"
            elif "(" in row["source"] and "1228" not in row["source"]:
                short = row["source"].split("(")[-1].rstrip(")")
            else:
                short = row["source"].split(" ")[0]
            axes[0].annotate(short, (row["k1"], row["U_apex"]), textcoords="offset points",
                             xytext=label_offsets[row["source"]], fontsize=7.6)
    axes[0].plot([], [], "o", ms=5, color="C1", label=r"$<5\%$ (orange), $5$–$10\%$ (purple), $>10\%$ (black)")
    axes[0].plot([], [], "*", ms=8, color="k", label=r"$^*$Illustrative inner end (M87, 3C 273)")
    axes[0].plot([], [], color="gray", lw=1.0, marker="o", ms=3.5, mfc="none", label=r"Core-shift stem: $U_{\rm core}\to U_{\rm apex}$")

    axes[0].set_ylim(1.5, 3000)
    axes[0].set_xlim(0.32, 0.82)
    axes[0].set_xlabel(r"Published inner power-law slope $k_1 = d\ln R / d\ln z$")
    axes[0].set_ylabel(r"Apex-corrected span $U_{\rm apex} = (r_{\max}+r_0)/(r_{\min}+r_0)$")
    axes[0].set_title("(a) Theorem 1: Straight-Cone vs. Power-Law Curves (12 AGN)")
    axes[0].legend(loc="upper left", fontsize=6.9, framealpha=0.92)
    axes[0].grid(True, alpha=0.3)

    # Panel (b): Balanced rotating exact finite-M_A^2 HH 212 equilibria
    y1 = results["yso_hh212"]["Y1_open_mhd"]
    y2 = results["yso_hh212"]["Y2_closed_mhd"]
    y3 = results["yso_hh212"]["Y3_isothermal_hydro"]
    zy = [r["z_au"] for r in y1]
    axes[1].loglog(zy, [r["p_axis_cgs"] for r in y1], "C0:", lw=2.0, marker="d", ms=4.5, label=r"Y1 balanced axis core $p_{\rm axis}$ ($4\times 10^3$–$4\times 10^6\times p_{\rm ext}$)")
    axes[1].loglog(zy, [r["p_ext_cgs"] for r in y1], "C0-o", lw=2.2, label=r"Y1 balanced Open MHD $p_{\rm ext}$ ($\chi_{\rm fm}=0.09$–$0.20$)")
    axes[1].loglog(zy, [r["p_ext_cgs"] for r in y3], "C3--s", lw=2.2, label=r"Y3 balanced Iso. Hydro $p_{\rm ext}$ ($M_s\theta_j=1.6$–$1.8$)")
    axes[1].loglog(zy, [r["p_ext_cgs"] for r in y2], "C2-^", lw=2.2, label=r"Y2 balanced Closed Sheath $p_{\rm ext}$ ($I(R_{\rm tot})=0$)")
    axes[1].set_xlabel("Distance $z$ [AU] (HH 212; Lee+22 scales, rotating MHD, $c_s=3$ km/s)")
    axes[1].set_ylabel(r"Pressure [dyne cm$^{-2}$]")
    e2_lo, e2_hi = y1[0]["E2_over_Bphi2"], y1[-1]["E2_over_Bphi2"]
    def fmt_sci(v):
        exp = int(math.floor(math.log10(v)))
        man = v / (10.0**exp)
        return rf"{man:.1f}\times 10^{{{exp}}}"
    axes[1].set_title(rf"(b) Balanced Rotating HH 212 Equilibria ($E_r^2/B_\phi^2 \in [{fmt_sci(e2_lo)},\, {fmt_sci(e2_hi)}]$)", fontsize=9.3)
    axes[1].legend(fontsize=7.4, loc="lower left")
    axes[1].grid(True, alpha=0.3)

    fig.savefig(os.path.join(out_dir, "fig2_ballistic_bound_and_yso.png"), dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()

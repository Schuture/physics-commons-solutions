#!/usr/bin/env python3
"""Covariant/EFT analysis and numerical verification for PC-007587:
'A physical local gravity transition that shifts the stellar distance ladder'.

Computes:
1. Class I.a/I.b: Exact JBD / Bergmann-Wagoner FRW + scalar ODE across a sharp
   G-step (constant omega and varying omega(phi) attractor), verifying the
   Einstein-frame geodesic bound and Cauchy-Schwarz energy bound + ODE convergence.
2. Class I.c: Explicit two-field hidden-sector-triggered Damour-Esposito-Farese
   (DEF) model (F=1, G_cosmo=G_GW=G_light=G_0), verifying transition dynamics,
   damping/dark-radiation, local gravity / GW / binary-pulsar bounds, AND
   numerical radial integration of interior self-screening across astrophysical objects.
3. Class II: Thin-shell potential hierarchy, chameleon saturation cap and
   screening dichotomy (+ exact Gauss-law n=3 polytrope WD check),
   symmetron/asymmetron matter-restoration & thin-shell bounds, and
   Bogomolny/Cauchy-Schwarz domain-wall/bubble-pocket bounds.
4. Class III: c_T=1 Type Ia DHOST in BOTH regimes:
   (III.b-1) GW-decay-safe alpha_H + 2*beta_1 = 0 (Crisostomi, Lewandowski &
   Vernizzi 2019, 1903.11591): beta_1 >= 0 stellar existence bound, universal
   G_in(t) = [8 pi M^2(t) (1 - beta_1(t))^2]^{-1}, and GW standard-siren shift;
   (III.b-2) quartic Vainshtein-breaking alpha_H + 2*beta_1 != 0 (requires UV
   breakdown below LIGO scale Lambda_3; Dima & Vernizzi 2018): exact nonlinear
   modified Lane-Emden ODE (n=3 WD Chandrasekhar mass and n=3/2 convective RD)
   finding the Y_past required at fixed G_N (and static-Y reference only),
   Koyama & Sakstein (2015) Eddington n=3 past-Sun & 7 M_sun luminosity check,
   and 1D radiative Kramers+pp collocation BVP check, with analytic Y=0 checks
   and grid/tolerance convergence; plus Galileon/K-mouflage monotonicity ratios.
5. Class IV: DM-baryon disformal/conformal model (1907.03775) GW170817 bound on
   Q/R and baryon backreaction instability ratio |2 R_X rho_b / (2 P_X)|.
6. Linear growth factor ODE (D(z), sigma_8/S_8 shift) and solar/paleoclimate/Kepler
   parametric sensitivity table across L_sun ~ G^gamma_sun (gamma_sun = 4, 5.6, 7).

Run single-threaded:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  TMPDIR=$PWD/.tmp/PC-007587 python3 verify_models.py
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path

import numpy as np
from scipy.integrate import solve_bvp, solve_ivp
from scipy.optimize import brentq

OUT_PATH = Path(__file__).resolve().parent / "model_results.json"

# Fundamental / cosmological / astrophysical constants (SI unless noted)
G_SI = 6.67430e-11
C_SI = 2.99792458e8
M_SUN = 1.98847e30
R_SUN = 6.957e8
M_EARTH = 5.9722e24
R_EARTH = 6.371e6
M_MOON = 7.342e22
R_MOON = 1.7374e6
AU = 1.495978707e11
MPC = 3.085677581e22
KPC = 1e-3 * MPC
MYR = 3.15576e13  # Julian Myr in seconds
H0_PLANCK_KMS_MPC = 67.4
H0_SHOES_KMS_MPC = 73.04
H0_SI = H0_PLANCK_KMS_MPC * 1e3 / MPC  # s^-1
OMEGA_M0 = 0.315
OMEGA_L0 = 1.0 - OMEGA_M0
RHO_C0 = 3.0 * H0_SI**2 / (8.0 * math.pi * G_SI)  # kg/m^3
H_INV_MPC = C_SI / H0_SI / MPC  # Hubble radius in Mpc
H_INV_MYR = (1.0 / H0_SI) / MYR  # Hubble time in Myr


def part1_jbd_transition() -> dict:
    """Exact Einstein-frame FRW+phi ODE for a smooth G-step in JBD/Bergmann-Wagoner.

    Action: S = int d^4x sqrt(-g) [ (M_Pl^2/2) F(phi) R - (1/2) K(phi) (d phi)^2 - V(phi) ] + S_m[g]
    where G_GW = G_cosmo = G_*/F(phi). We track delta_G = (G_past - G_0)/G_0 > 0, so
    F_past / F_0 = 1/(1 + delta_G), i.e., Delta ln F = +ln(1 + delta_G) from past to present.

    In Einstein frame g_E = F g, canonical field phi_E satisfies:
        (d phi_E / d ln F)^2 / M_Pl^2 = (2*omega + 3) / 2.
    For a sharp transition over duration tau (in units of H0^-1) with V >= 0, we impose
    a prescribed smooth tanh trajectory for ln F(t_E) (equivalently driving V_eff(t_E)
    along the trajectory) and integrate H_E^2 = (rho_m_E + V + 0.5*dot_phi_E^2)/(3 M_Pl^2).
    More strictly, we solve the exact coupled kination (V = 0) and minimal-potential
    (V = const = 3 H0^2 Omega_L0 M_Pl^2) ODEs in Einstein frame with initial velocity
    dot_phi_E chosen so ln F traverses ln(1+delta_G) over width tau, AND verify the
    exact Cauchy-Schwarz/geodesic lower bounds.
    """
    delta_G_list = [0.04, 0.11]
    omega_list = [0.0, 1.0, 10.0, 100.0, 4.0e4]  # Cassini: omega_0 > 4e4

    # 1a. Analytic geodesic & Cauchy-Schwarz bounds (exact for ANY V >= 0, omega > -3/2)
    analytic_table = []
    for dG in delta_G_list:
        dlnF = math.log(1.0 + dG)
        for om in omega_list:
            dphi_over_Mpl = math.sqrt((2.0 * om + 3.0) / 2.0) * dlnF
            dln_aE_min = dphi_over_Mpl / math.sqrt(6.0)
            # For F increasing by dlnF (G decreasing from past to present): a_J = F^{-1/2} a_E
            dln_aJ_min = dln_aE_min - 0.5 * dlnF
            # For opposite sign (delta_G < 0, e.g. MP21 -0.10): dln_aJ = dln_aE + 0.5*|dlnF|
            dln_aJ_min_opp = dln_aE_min + 0.5 * dlnF
            tau_Myr = 5.0
            H0_tau = tau_Myr / H_INV_MYR
            rho_bar_over_rhoc = (dphi_over_Mpl**2) / (6.0 * H0_tau**2)
            analytic_table.append({
                "delta_G": dG,
                "omega": om,
                "Delta_phiE_over_Mpl": dphi_over_Mpl,
                "Delta_ln_aE_min": dln_aE_min,
                "z_min_aE": math.expm1(dln_aE_min),
                "Delta_ln_aJ_min_Gdrop": dln_aJ_min,
                "z_min_aJ_Gdrop": math.expm1(dln_aJ_min),
                "Delta_ln_aJ_min_Grise": dln_aJ_min_opp,
                "rho_kin_bar_over_rhoc_tau5Myr": rho_bar_over_rhoc,
                "H_peak_over_H0_lower_tau5Myr": math.sqrt(rho_bar_over_rhoc),
            })

    # 1b. Exact coupled Einstein-frame FRW + scalar ODE with a smooth potential-driven
    # tanh roll (solving for the required V(t_E) = M_Pl^2(...) and also pure V=const kination).
    # First: pure kination burst (V = Omega_L0 * 3 H0^2 M_Pl^2) starting from ln F = 0
    # with dot(phi_E)(0) > 0, stopping when ln F reaches ln(1 + delta_G).
    # In units H0 = 1, M_Pl = 1:
    #   d(ln aE)/dt = H_E,  d(phiE)/dt = pi_E,  d(pi_E)/dt = -3 H_E pi_E
    #   H_E = sqrt( OMEGA_M0 * aE^-3 + OMEGA_L0 + 0.5 * pi_E^2 )  (exact Friedmann!)
    #   wait: 3 H_E^2 = rho_m + rho_L + 0.5 pi_E^2, so with rho_c0 = 3 H0^2 = 3:
    #   H_E = sqrt( OMEGA_M0 * aE^-3 + OMEGA_L0 + pi_E^2 / 6 ).
    def solve_kination_jbd(dG: float, om: float, pi0: float, rtol: float, atol: float):
        # Integrate using independent variable N = ln(a_E) for numerical stability even at pi0 ~ 1e15!
        # d(t)/dN = 1/H_E,  d(phi_E)/dN = pi_E/H_E,  d(pi_E)/dN = -3*pi_E  (=> exact pi_E = pi0*e^(-3N)!)
        dphi_target = math.sqrt((2.0 * om + 3.0) / 2.0) * math.log(1.0 + dG)
        def rhs(N, y):
            t_cur, phiE = y
            piE = pi0 * math.exp(-3.0 * N)
            HE = math.sqrt(OMEGA_M0 * math.exp(-3.0 * N) + OMEGA_L0 + piE * piE / 6.0)
            return [1.0 / HE, piE / HE]

        def hit_target(_N, y):
            return y[1] - dphi_target
        hit_target.terminal = True
        hit_target.direction = 1.0

        N_max = max(2.0, dphi_target / math.sqrt(6.0) * 2.0 + 1.0)
        sol = solve_ivp(rhs, (0.0, N_max), [0.0, 0.0],
                        events=hit_target, method="DOP853", rtol=rtol, atol=atol)
        assert sol.status == 1, f"Did not reach target for dG={dG}, om={om}, pi0={pi0}"
        ln_aE_end = float(sol.t_events[0][0])
        t_end = float(sol.y_events[0][0][0])
        lnF_end = math.log(1.0 + dG)
        ln_aJ_end = ln_aE_end - 0.5 * lnF_end
        return t_end, ln_aE_end, ln_aJ_end, float(pi0 * math.exp(-3.0 * ln_aE_end))

    ode_results = []
    # Exact pure-kination formula for pi0 giving duration H0*tau_5:
    #   a_E^3(t) = 1 + sqrt(3/2)*pi0*t, Delta_phiE = sqrt(2/3)*ln(a_E^3)
    #   => pi0 = sqrt(2/3) * expm1(sqrt(3/2) * dphi_target) / H0_tau_5
    H0_tau_5 = 5.0 / H_INV_MYR
    for dG in [0.04, 0.11]:
        for om in [0.0, 1.0, 10.0, 100.0, 4.0e4]:
            dphi_target = math.sqrt((2.0 * om + 3.0) / 2.0) * math.log(1.0 + dG)
            pi0_eff = math.sqrt(2.0 / 3.0) * math.expm1(math.sqrt(1.5) * dphi_target) / H0_tau_5
            t1, _, _, _ = solve_kination_jbd(dG, om, pi0_eff, 1e-10, 1e-12)
            pi0_adj = pi0_eff * (t1 / H0_tau_5)
            t_end, ln_aE, ln_aJ, pi_end = solve_kination_jbd(dG, om, pi0_adj, 1e-10, 1e-12)
            dphi_over_Mpl = dphi_target
            bound_aE = dphi_over_Mpl / math.sqrt(6.0)
            bound_aJ = bound_aE - 0.5 * math.log(1.0 + dG)
            ode_results.append({
                "delta_G": dG,
                "omega": om,
                "duration_Myr": t_end * H_INV_MYR,
                "pi0_in_H0Mpl": pi0_adj,
                "Delta_ln_aE_ode": ln_aE,
                "Delta_ln_aE_bound": bound_aE,
                "Delta_ln_aJ_ode": ln_aJ,
                "Delta_ln_aJ_bound": bound_aJ,
                "H_peak_over_H0": math.sqrt(OMEGA_M0 + OMEGA_L0 + pi0_adj**2 / 6.0),
                "excess_aE_over_bound": ln_aE - bound_aE,
            })

    # Convergence check for representative stiff case (dG=0.04, omega=4e4)
    conv_table = []
    dphi_4e4 = math.sqrt((2.0 * 4.0e4 + 3.0) / 2.0) * math.log(1.04)
    pi0_test = math.sqrt(2.0 / 3.0) * math.expm1(math.sqrt(1.5) * dphi_4e4) / H0_tau_5
    t1, _, _, _ = solve_kination_jbd(0.04, 4.0e4, pi0_test, 1e-10, 1e-12)
    pi0_test *= (t1 / H0_tau_5)
    ref = solve_kination_jbd(0.04, 4.0e4, pi0_test, 1e-13, 1e-15)
    for rtol, atol in [(1e-6, 1e-8), (1e-8, 1e-10), (1e-10, 1e-12), (1e-12, 1e-14)]:
        res = solve_kination_jbd(0.04, 4.0e4, pi0_test, rtol, atol)
        conv_table.append({
            "rtol": rtol,
            "atol": atol,
            "duration_Myr": res[0] * H_INV_MYR,
            "Delta_ln_aE": res[1],
            "Delta_ln_aJ": res[2],
            "abs_err_ln_aJ_vs_1e-13": abs(res[2] - ref[2]),
        })

    # 1c. Note on Jordan-frame exact cancellation at omega = 0 (kination V = 0):
    # Check Delta_ln_aJ at omega=0 with pure kination (rho_m, rho_L -> 0)
    dlnF = math.log(1.04)
    dphi0 = math.sqrt(1.5) * dlnF
    # With Omega_m=0, Omega_L=0, H_E = pi/sqrt(6) => d(ln aE)/dphi = 1/sqrt(6), so ln aJ = 0 exactly.
    _, ln_aE_0, ln_aJ_0, _ = solve_kination_jbd(0.04, 0.0, 1e4, 1e-12, 1e-14)

    # 1d. Varying-omega Damour-Nordtvedt check: G_IS^past / G_cosmo^past = (2*om+4)/(2*om+3)
    omega_past_table = []
    for om_p in [0.0, 1.0, 5.0, 10.0, 11.0, 20.0, 100.0]:
        ratio = (2.0 * om_p + 4.0) / (2.0 * om_p + 3.0)
        omega_past_table.append({
            "omega_past": om_p,
            "G_IS_over_G_cosmo_past": ratio,
            "delta_G_IS_from_omega_alone": ratio - 1.0,
        })

    # 1e. Heavy unscreened scalar (m_phi > 1/AU) barrier & solar-displacement bound
    hbar_c_eVm = 1.973269804e-7
    eV_to_J = 1.602176634e-19
    M_Pl_red_eV = 2.43536e27  # sqrt(hbar c / (8 pi G)) in eV
    H0_eV = H0_SI * 6.582119569e-16
    heavy_table = []
    for name, lam_m in [("1_AU", AU), ("R_Sun", R_SUN), ("R_Ceph_30Rsun", 30.0 * R_SUN), ("R_WD_5000km", 5.0e6)]:
        m_eV = hbar_c_eVm / lam_m
        # Barrier V_b ~ 0.5 * m^2 * (delta_G * M_Pl)^2 vs rho_c0 = 3 H0^2 M_Pl^2
        dG = 0.04
        Vb_over_rhoc = (m_eV**2 * dG**2) / (6.0 * H0_eV**2)
        # If instead V_b <= rho_c0, max well width w = sqrt(2 rho_c0)/m = sqrt(6) (H0/m) M_Pl
        w_over_Mpl = math.sqrt(6.0) * H0_eV / m_eV
        # Solar displacement delta_phi_sun ~ 2 * alpha_0 * Phi_sun * M_Pl (even at alpha_0 = 3e-3, Cassini)
        Phi_sun = G_SI * M_SUN / (R_SUN * C_SI**2)
        dphi_sun_over_Mpl = 2.0 * math.sqrt(0.02) * Phi_sun  # unscreened past alpha = sqrt(dG/2)
        heavy_table.append({
            "scale": name,
            "lambda_m": lam_m,
            "m_phi_eV": m_eV,
            "m_over_H0": m_eV / H0_eV,
            "Vb_over_rhoc_dG004": Vb_over_rhoc,
            "max_well_width_over_Mpl_if_Vb_le_rhoc": w_over_Mpl,
            "stellar_displacement_over_Mpl_Sun_past": dphi_sun_over_Mpl,
        })

    return {
        "H0_inv_Mpc": H_INV_MPC,
        "H0_inv_Myr": H_INV_MYR,
        "analytic_bounds": analytic_table,
        "ode_kination_results": ode_results,
        "ode_convergence_dG004_om4e4": conv_table,
        "omega0_cancellation_check_ln_aJ": ln_aJ_0,
        "omega0_cancellation_check_ln_aE": ln_aE_0,
        "omega_past_ratio": omega_past_table,
        "heavy_scalar_eft_bound": heavy_table,
    }


def part2_hidden_def_model() -> dict:
    """Explicit minimal surviving covariant escape ansatz:
    Two-field hidden-sector-triggered Damour-Esposito-Farese (DEF) model.

    Action (Einstein frame, M_Pl^2 = 1/(8 pi G_0)):
      S = int d^4x sqrt(-g) [ (M_Pl^2/2) R - (1/2)(d phi)^2 - (1/2)(d chi)^2 - V(phi, chi) ]
          + S_m[psi_SM; A^2(phi) g_munu],   A(phi) = exp(0.5 * beta_2 * phi^2 / M_Pl^2).
    Trigger potential:
      V(phi, chi) = (lambda_phi/4)(phi^2 - phi_p^2)^2 + (g^2/2) chi^2 phi^2
                    + (lambda_chi/4)(chi^2 - chi_0^2)^2,
    where chi starts near 0 (trapped by Hubble friction for m_chi ~ 3 H(t_T) or a shallow barrier)
    and rolls to chi_0 at t_T, raising the phi mass squared from -lambda_phi phi_p^2 to
    m_eff^2 = g^2 chi_0^2 - lambda_phi phi_p^2 >> tau^-2, driving phi -> 0 everywhere.
    With hidden-sector decay Gamma (phi -> dark fermions psi psi), the oscillation damps
    so |alpha_0^2| = beta_2^2 phi(t_0)^2 / M_Pl^2 satisfies Cassini and Mercury beta_PPN.

    Coupling normalization check:
      alpha(phi) = M_Pl d(ln A)/d phi = beta_2 (phi/M_Pl).
      G_IS / G_0 = 1 + 2 alpha^2 = 1 + 2 beta_2^2 (phi/M_Pl)^2.
      gamma_PPN - 1 = -4 alpha^2 / (1 + 2 alpha^2).
      beta_PPN - 1 = +2 beta_2 alpha^2 / (1 + 2 alpha^2)^2.
      (Check vs DEF 1992: S = (1/(16 pi G_*)) int sqrt(-g) [R - 2 (d varphi)^2],
       so (1/2)(d phi)^2 = M_Pl^2 (d varphi)^2 => phi/M_Pl = sqrt(2) varphi.
       Hence A = exp(0.5 * beta_2 * (phi/M_Pl)^2) = exp(beta_2 * varphi^2),
       giving alpha_DEF = sqrt(2) * alpha and beta_DEF = 2 * beta_2.
       Check gamma_PPN - 1 = -2 alpha_DEF^2 / (1 + alpha_DEF^2) = -4 alpha^2 / (1 + 2 alpha^2),
       and beta_PPN - 1 = 0.5 * beta_DEF * alpha_DEF^2 / (1 + alpha_DEF^2)^2
                        = 0.5 * (2 beta_2) * (2 alpha^2) / (1 + 2 alpha^2)^2
                        = 2 beta_2 alpha^2 / (1 + 2 alpha^2)^2.
       Check JBD constant omega: alpha_DEF^2 = 1/(2 omega + 3), beta_DEF = 0
       => gamma_PPN = (omega+1)/(omega+2), beta_PPN = 1. EXACT!)
    """
    # Exact parameter table for EGSM (dG=0.04, t_T=73 Myr) and OGSM (dG=0.11, t_T=130 Myr)
    benchmarks = [
        ("EGSM_b100", 0.04, 73.0, 100.0, 5.0),
        ("EGSM_b300", 0.04, 73.0, 300.0, 5.0),
        ("EGSM_b1000", 0.04, 73.0, 1000.0, 5.0),
        ("OGSM_b100", 0.11, 130.0, 100.0, 5.0),
        ("OGSM_b300", 0.11, 130.0, 300.0, 5.0),
        ("OGSM_b1000", 0.11, 130.0, 1000.0, 5.0),
    ]
    cassini_gamma_lim = 2.3e-5  # Bertotti et al. 2003 (1 sigma; |gamma-1| <= 2.3e-5)
    mercury_beta_lim = 3.4e-5   # Genova et al. 2018: -1.6 +/- 1.8 e-5 (2sigma |beta-1| ~ 5.2e-5)
    alpha_limit_cassini = math.sqrt(cassini_gamma_lim / 4.0)  # from 4 alpha^2 <= 2.3e-5
    # Verify: for beta_2 > 0, beta_PPN - 1 = 2 * beta_2 * alpha^2 <= 3.4e-5 (tighter!)

    # Exact radial self-screening factor for uniform-density sphere (analytic Bessel/sinh formula)
    # and numerically integrated Lane-Emden n=3 (WD) and n=3/2 (RD) profiles!
    # Interior equation: nabla^2 phi = (beta_2 rho(r) / M_Pl^2) phi, with phi(R) matched to exterior
    # phi_ext(r) = phi_inf * (1 - Q_eff / r), where nabla^2 phi = 0 outside.
    # For constant rho: let mu = sqrt(beta_2 rho / M_Pl^2), x = mu R = sqrt(6 beta_2 Phi_N).
    # Exact analytic solution: phi(r) = C * sinh(mu r)/r, matching phi and phi' at R gives
    #   phi(0)/phi_inf = x / sinh(x) * 1/cosh(x)? Let's derive carefully:
    #   phi_in(r) = C sinh(mu r) / (mu r), phi_in(R) = C sinh(x)/x, phi_in'(R) = C (x cosh x - sinh x)/(mu R^2).
    #   phi_out(r) = phi_inf (1 - D/r), phi_out(R) = phi_inf(1 - D/R), phi_out'(R) = phi_inf D/R^2.
    #   Eliminating D/R = R phi_in'/phi_in + ... wait: phi_out(R) + R phi_out'(R) = phi_inf!
    #   So C [sinh(x)/x + (x cosh x - sinh x)/x] = C cosh(x) = phi_inf!
    #   Therefore:
    #     C = phi_inf / cosh(x)
    #     phi(0)/phi_inf = 1 / cosh(x)
    #     scalar charge Q_eff / Q_bare = (3/x^3) * (x - tanh(x))!
    #   CHECK x -> 0: tanh(x) = x - x^3/3 + 2x^5/15 => Q_eff/Q_bare = 1 - (2/5) x^2! EXACT!
    #   CHECK x >> 1: Q_eff/Q_bare ~ 3/x^2, and interior average phi_avg/phi_inf = 3(x - tanh x)/(x^3)?
    #   Yes! Because Q_bare = int (beta_2 rho / M_Pl^2) phi_inf dV = (mu^2 R^3/3) 4pi phi_inf,
    #   and Q_eff = int (beta_2 rho / M_Pl^2) phi(r) dV = phi_inf * 4pi R * D = 4pi R phi_inf (1 - tanh(x)/x).
    #   Wait check: D/R = 1 - phi_in(R)/phi_inf = 1 - tanh(x)/x!
    #   And (4pi R phi_inf (1 - tanh x / x)) / (4pi/3 mu^2 R^3 phi_inf) = 3 (x - tanh x) / x^3! EXACT!
    #   And fifth-force coupling G_eff/G_0 - 1 = 2 alpha_inf^2 * (Q_eff/Q_bare)^2 (or *Q_eff/Q_bare for internal force).
    def screening_uniform(Phi_N: float, beta2: float) -> tuple[float, float, float]:
        x = math.sqrt(6.0 * beta2 * Phi_N)
        if x < 1e-3:
            q_ratio = 1.0 - 0.4 * x**2 + (17.0 / 105.0) * x**4
            phi_c = 1.0 - 0.5 * x**2
        else:
            q_ratio = 3.0 * (x - math.tanh(x)) / (x**3)
            phi_c = 1.0 / math.cosh(x)
        return x, q_ratio, phi_c

    def solve_screening_polytrope(n: float, beta2: float, Phi_N: float, n_grid: int = 2000) -> tuple[float, float]:
        """Solve Lane-Emden for density profile theta(xi)^n, then linear BVP
        u'' + (2/xi) u' = k^2 theta(xi)^n u, u'(0)=0, u(xi1) + xi1 u'(xi1) = 1.
        Returns (Q_eff/Q_bare, mass-weighted interior <phi^2/phi_p^2>).
        Here k^2 = beta_2 rho_c R^2 / (M_Pl^2 xi1^2) = 2 beta_2 Phi_N * (rho_c/rho_avg) / xi1^2 * 3.
        Check: Phi_N = G M / R = (4 pi/3) G rho_avg R^2 = (rho_avg R^2)/(6 M_Pl^2).
        So (rho_c R^2 / M_Pl^2) = 6 Phi_N (rho_c / rho_avg). Since r = R (xi/xi1),
        k^2 = 6 beta_2 Phi_N (rho_c / rho_avg) / xi1^2.
        """
        # Integrate Lane-Emden with RK4 to find xi1 and theta(xi)
        # First get rough xi1
        xi_max = 8.0 if n == 3.0 else 4.5
        def le_rhs(xi, y):
            th, dth = y
            if th <= 0.0:
                return [dth, 0.0]
            rhs2 = -(th**n) if xi == 0 else -(th**n) - 2.0 * dth / xi
            return [dth, rhs2]
        def stop_zero(_xi, y):
            return y[0]
        stop_zero.terminal = True
        stop_zero.direction = -1.0
        sol_le = solve_ivp(le_rhs, (1e-8, xi_max), [1.0 - (1e-8)**2 / 6.0, -1e-8 / 3.0],
                           events=stop_zero, method="DOP853", rtol=1e-12, atol=1e-14)
        xi1 = float(sol_le.t_events[0][0])
        mu1 = float(-xi1**2 * sol_le.y_events[0][0][1])
        rho_c_over_avg = (xi1**3) / (3.0 * mu1)
        k2 = 6.0 * beta2 * Phi_N * rho_c_over_avg / (xi1**2)

        # Solve linear ODE v'' + (2/xi) v' = k^2 theta^n v with v(0)=1, v'(0)=0
        # Normalize at surface: u(xi) = v(xi) / (v(xi1) + xi1 * v'(xi1)).
        # Need theta(xi) dense output
        sol_le_d = solve_ivp(le_rhs, (1e-8, xi1), [1.0 - (1e-8)**2 / 6.0, -1e-8 / 3.0],
                             method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
        # Tridiagonal finite difference on uniform grid xi_j = (j + 0.5) * h or RK4 shooting
        h = xi1 / n_grid
        # RK4 with midpoint theta from dense_output
        v = 1.0
        dv = 0.0
        int_v2 = 0.0
        def f_v(x, val, dval):
            if x < 1e-10:
                return dval, k2 / 3.0 * val
            th = max(float(sol_le_d.sol(min(x, xi1))[0]), 0.0)
            return dval, k2 * (th**n) * val - 2.0 * dval / x
        # Avoid blowup for huge k2 by rescaling periodically
        for j in range(n_grid):
            x0 = j * h
            xm = x0 + 0.5 * h
            thm = max(float(sol_le_d.sol(min(max(xm, 1e-8), xi1))[0]), 0.0)
            k1a, k1b = f_v(x0, v, dv)
            k2a, k2b = f_v(xm, v + 0.5 * h * k1a, dv + 0.5 * h * k1b)
            k3a, k3b = f_v(xm, v + 0.5 * h * k2a, dv + 0.5 * h * k2b)
            k4a, k4b = f_v(x0 + h, v + h * k3a, dv + h * k3b)
            vm = v + 0.5 * h * 0.5 * (k1a + k2a)
            int_v2 += h * (xm * xm) * (thm**n) * (vm * vm)
            v += (h / 6.0) * (k1a + 2 * k2a + 2 * k3a + k4a)
            dv += (h / 6.0) * (k1b + 2 * k2b + 2 * k3b + k4b)
            if abs(v) > 1e50:
                scale = abs(v)
                dv /= scale
                v /= scale
                int_v2 /= (scale * scale)
        denom = v + xi1 * dv
        q_ratio = (xi1**2 * dv) / (k2 * mu1 * denom) if k2 > 0 else 1.0
        phi2_avg = int_v2 / (mu1 * denom * denom)
        return q_ratio, phi2_avg

    objects = [
        ("Moon", 3.14e-11),
        ("Earth", 6.95e-10),
        ("RGB_envelope", 1.0e-8),
        ("Cepheid_mean_7Msun_50Rsun", 7.0 * G_SI * M_SUN / (50.0 * R_SUN * C_SI**2)),
        ("MW_halo_local", 1.0e-6),
        ("RedDwarf_0.15Msun_0.18Rsun", 0.15 * G_SI * M_SUN / (0.18 * R_SUN * C_SI**2)),
        ("Sun", G_SI * M_SUN / (R_SUN * C_SI**2)),
        ("RGB_core_0.5Msun_0.02Rsun", 0.5 * G_SI * M_SUN / (0.02 * R_SUN * C_SI**2)),
        ("Virgo_cluster", 1.0e-4),
        ("WD_1.4Msun_3000km", 1.4 * G_SI * M_SUN / (3.0e6 * C_SI**2)),
        ("NS_1.4Msun_12km", 1.4 * G_SI * M_SUN / (1.2e4 * C_SI**2)),
    ]

    model_rows = []
    for label, dG, tT_Myr, beta2, tau_Myr in benchmarks:
        alpha_p = math.sqrt(dG / 2.0)
        phi_p = alpha_p / beta2  # in M_Pl
        # Conformal mass shift between past and present: Delta ln A = 0.5 * beta_2 * phi_p^2 = dG / (4 beta_2)
        dlnA = dG / (4.0 * beta2)
        # Matter-pull trapping barrier needed to stay at phi_p back to z = 10:
        z_trap = 10.0
        rho_m_z_over_c = OMEGA_M0 * (1.0 + z_trap)**3
        # Require lambda_phi phi_p^2 > beta_2 rho_m(z) / M_Pl^2 = 3 beta_2 H0^2 rho_m_z_over_c
        # => Delta V / rho_c0 = (lambda_phi phi_p^4 / 4) / (3 H0^2 M_Pl^2) > (beta_2/4) rho_m_z_over_c phi_p^2
        dV_min_z10 = 0.25 * dG * rho_m_z_over_c / (2.0 * beta2)
        # Same for z = 1100 (recombination):
        dV_min_z1100 = 0.25 * dG * OMEGA_M0 * (1101.0**3) / (2.0 * beta2)
        # Trigger effective mass m_eff ~ 1/tau (gives fast roll in tau Myr)
        m_eff_in_H0 = H_INV_MYR / tau_Myr
        rho_roll_over_rhoc = (0.5 * m_eff_in_H0**2 * phi_p**2) / 3.0
        # Present-day limit on alpha_0^2 from BOTH Cassini and Mercury beta_PPN
        alpha0_sq_cassini = cassini_gamma_lim / 4.0
        alpha0_sq_beta = mercury_beta_lim / (2.0 * beta2)  # beta_PPN - 1 = 2 * beta_2 * alpha_0^2
        alpha0_sq_max = min(alpha0_sq_cassini, alpha0_sq_beta)
        # Damping rate Gamma required: alpha^2(t_0) = alpha_p^2 exp(-Gamma t_T) <= alpha0_sq_max
        Gamma_tT_min = math.log((dG / 2.0) / alpha0_sq_max)
        Gamma_Myr_inv = Gamma_tT_min / tT_Myr
        # Check polytrope self-screening for WD (n=3) and RD (n=3/2)
        q_wd_poly, phi2_wd_poly = solve_screening_polytrope(3.0, beta2, 1.4 * G_SI * M_SUN / (3.0e6 * C_SI**2), 2000)
        q_rd_poly, phi2_rd_poly = solve_screening_polytrope(1.5, beta2, 0.15 * G_SI * M_SUN / (0.18 * R_SUN * C_SI**2), 2000)
        _, q_ceph_u, _ = screening_uniform(7.0 * G_SI * M_SUN / (50.0 * R_SUN * C_SI**2), beta2)
        _, q_sun_u, _ = screening_uniform(G_SI * M_SUN / (R_SUN * C_SI**2), beta2)
        _, q_ns_u, _ = screening_uniform(1.4 * G_SI * M_SUN / (1.2e4 * C_SI**2), beta2)
        # Exact lambda_phi dimensionless coupling
        lambda_phi_z10 = 3.0 * beta2 * rho_m_z_over_c * (H0_SI * 6.582119569e-16 / 2.43536e27)**2 / (phi_p**2)
        model_rows.append({
            "model": label,
            "delta_G": dG,
            "t_T_Myr": tT_Myr,
            "beta_2": beta2,
            "phi_p_over_Mpl": phi_p,
            "Delta_ln_A_mass_shift": dlnA,
            "dV_min_over_rhoc_z10": dV_min_z10,
            "dV_min_over_rhoc_z1100": dV_min_z1100,
            "rho_roll_over_rhoc_tau5Myr": rho_roll_over_rhoc,
            "alpha0_sq_max_betaPPN": alpha0_sq_beta,
            "Gamma_tT_min_damping": Gamma_tT_min,
            "Gamma_Myr_inv": Gamma_Myr_inv,
            "lambda_phi_z10": lambda_phi_z10,
            "Q_ratio_WD_n3_poly": q_wd_poly,
            "phi2_avg_WD_n3_poly": phi2_wd_poly,
            "Q_ratio_RD_n32_poly": q_rd_poly,
            "phi2_avg_RD_n32_poly": phi2_rd_poly,
            "Q_ratio_Cepheid_unif": q_ceph_u,
            "Q_ratio_Sun_unif": q_sun_u,
            "Q_ratio_NS_unif": q_ns_u,
            "Delta_G_WD_over_G0": dG * q_wd_poly,
            "Delta_G_RD_over_G0": dG * q_rd_poly,
            "Delta_G_Ceph_over_G0": dG * q_ceph_u,
        })

    # Convergence check for solve_screening_polytrope (n=3 WD, beta_2=300)
    Phi_wd = 1.4 * G_SI * M_SUN / (3.0e6 * C_SI**2)
    q_ref, _ = solve_screening_polytrope(3.0, 300.0, Phi_wd, 8000)
    screen_conv = []
    for ng in [500, 1000, 2000, 4000, 8000]:
        qv, p2v = solve_screening_polytrope(3.0, 300.0, Phi_wd, ng)
        screen_conv.append({"n_grid": ng, "Q_ratio_WD_n3": qv, "phi2_avg_WD_n3": p2v, "abs_err_vs_8000": abs(qv - q_ref)})

    # Explicit damped ODE simulation of EGSM_b300 (delta_G=0.04, t_T=73 Myr, beta_2=300, tau=5 Myr)
    # showing exact phi(t), G_IS(t)/G_0, and H(t)/H_LCDM(t) across the transition!
    def simulate_def_ode(dG: float, tT_Myr: float, beta2: float, tau_Myr: float,
                         Gamma_factor: float, rtol: float, atol: float):
        alpha_p = math.sqrt(dG / 2.0)
        phi_p = alpha_p / beta2
        m_eff = H_INV_MYR / tau_Myr  # in H0 units
        tT = tT_Myr / H_INV_MYR
        alpha0_sq_max = min(cassini_gamma_lim / 4.0, mercury_beta_lim / (2.0 * beta2))
        Gamma = Gamma_factor * math.log((dG / 2.0) / alpha0_sq_max) / tT
        # Turn on m_eff^2 smoothly over width tau_trig = 1 Myr centered at t = 0 (t_T ago)
        tau_trig = 1.0 / H_INV_MYR

        def rhs(t, y):
            ln_a, phi, pi, rho_dr = y
            s = 0.5 * (1.0 + math.tanh(t / tau_trig))
            m2 = s * m_eff**2
            # Include background matter + Lambda + scalar + dark radiation
            rho_m = 3.0 * OMEGA_M0 * math.exp(-3.0 * ln_a)
            rho_L = 3.0 * OMEGA_L0
            rho_phi = 0.5 * pi**2 + 0.5 * m2 * phi**2
            H = math.sqrt((rho_m + rho_L + rho_phi + rho_dr) / 3.0)
            dpi = -(3.0 * H + Gamma) * pi - m2 * phi
            drho_dr = -4.0 * H * rho_dr + Gamma * pi**2
            return [H, pi, dpi, drho_dr]

        # Start slightly before t=0 so tanh(-5) ~ 0
        t_start = -5.0 * tau_trig
        sol = solve_ivp(rhs, (t_start, tT), [0.0, phi_p, 0.0, 0.0],
                        method="Radau", rtol=rtol, atol=atol, max_step=0.2 / H_INV_MYR)
        assert sol.success, sol.message
        ln_a, phi, pi, rho_dr = sol.y
        t = sol.t
        s = 0.5 * (1.0 + np.tanh(t / tau_trig))
        rho_phi = 0.5 * pi**2 + 0.5 * s * m_eff**2 * phi**2
        rho_m = 3.0 * OMEGA_M0 * np.exp(-3.0 * ln_a)
        rho_L = 3.0 * OMEGA_L0
        H_arr = np.sqrt((rho_m + rho_L + rho_phi + rho_dr) / 3.0)
        H_lcdm = np.sqrt((rho_m + rho_L) / 3.0)
        max_H_frac = float(np.max(H_arr / H_lcdm - 1.0))
        alpha0_sq_final = float((beta2 * phi[-1])**2)
        # Note peak alpha^2 in late cycle over last 10% of t
        mask_late = t > 0.9 * tT
        alpha0_sq_env = float(np.max((beta2 * phi[mask_late])**2 + (beta2 * pi[mask_late] / m_eff)**2))
        Omega_dr_final = float(rho_dr[-1] / (3.0 * H_arr[-1]**2))
        return {
            "max_H_frac_glitch": max_H_frac,
            "Omega_DR_today": Omega_dr_final,
            "alpha0_sq_final": alpha0_sq_final,
            "alpha0_sq_late_envelope": alpha0_sq_env,
            "gamma_PPN_minus1_env": -4.0 * alpha0_sq_env / (1.0 + 2.0 * alpha0_sq_env),
            "beta_PPN_minus1_env": 2.0 * beta2 * alpha0_sq_env / (1.0 + 2.0 * alpha0_sq_env)**2,
            "Delta_ln_a_total": float(ln_a[-1] - ln_a[0]),
            "Gamma_factor": Gamma_factor,
            "Gamma_Myr_inv": Gamma / H_INV_MYR,
            "rtol": rtol,
        }

    # Note: for underdamped m_eff, energy decays as exp(-Gamma t); if critically damped Gamma=2*m_eff,
    # decay rate of slow mode is m_eff^2 / Gamma, so we pick Gamma_factor = 1.2 (underdamped, Gamma < 2 m_eff).
    def_ode_egsm = simulate_def_ode(0.04, 73.0, 300.0, 5.0, 1.2, 1e-10, 1e-12)
    def_ode_sweep = []
    for label, dG, tT_Myr, beta2, tau_Myr, gf in [
        ("EGSM_b100_tau5", 0.04, 73.0, 100.0, 5.0, 1.2),
        ("EGSM_b300_tau5", 0.04, 73.0, 300.0, 5.0, 1.2),
        ("EGSM_b300_tau15", 0.04, 73.0, 300.0, 15.0, 1.2),
        ("EGSM_b1000_tau5", 0.04, 73.0, 1000.0, 5.0, 1.2),
        ("EGSM_b1000_tau15", 0.04, 73.0, 1000.0, 15.0, 1.2),
        ("OGSM_b300_tau15", 0.11, 130.0, 300.0, 15.0, 1.2),
        ("OGSM_b1000_tau15", 0.11, 130.0, 1000.0, 15.0, 1.2),
    ]:
        rr = simulate_def_ode(dG, tT_Myr, beta2, tau_Myr, gf, 1e-10, 1e-12)
        rr["case"] = label
        rr["beta_2"] = beta2
        rr["tau_Myr"] = tau_Myr
        def_ode_sweep.append(rr)
    def_ode_conv = []
    ref_def = simulate_def_ode(0.04, 73.0, 300.0, 5.0, 1.2, 1e-12, 1e-14)
    for rt, at in [(1e-6, 1e-8), (1e-8, 1e-10), (1e-10, 1e-12), (1e-12, 1e-14)]:
        r = simulate_def_ode(0.04, 73.0, 300.0, 5.0, 1.2, rt, at)
        r["abs_err_OmegaDR_vs_1e-12"] = abs(r["Omega_DR_today"] - ref_def["Omega_DR_today"])
        def_ode_conv.append(r)

    # Full screening profile across objects for beta_2 = 100, 300, 1000
    obj_screening = []
    for name, Phi_N in objects:
        row = {"object": name, "Phi_N": Phi_N}
        for b2 in [100.0, 300.0, 1000.0]:
            x, q_u, phi_c = screening_uniform(Phi_N, b2)
            row[f"x_b{int(b2)}"] = x
            row[f"Q_unif_b{int(b2)}"] = q_u
        obj_screening.append(row)

    # Exact coupled nonlinear n=3 WD Lane-Emden + DEF Klein-Gordon system:
    #   theta' = -mu/xi^2 - (delta_G / C_def) * u * v,   mu' = xi^2 * theta^3,
    #   u' = v,   v' = -2*v/xi + C_def * theta^3 * u,   u(xi_1) + xi_1*v(xi_1) = 1,
    # where C_def = 2 * beta_2 * (xi_1 / mu_1) * Phi_WD, giving exact M_Ch / M_Ch,GR = mu_1 / mu_1,GR.
    def solve_coupled_def_wd(beta2_v: float, dG_v: float, Phi_WD_v: float, rtol: float = 1e-11):
        xi1_gr, mu1_gr = 6.89684862, 2.01823595
        C_def = 2.0 * beta2_v * (xi1_gr / mu1_gr) * Phi_WD_v

        def _integ(uc: float, Cv: float):
            def _rhs(xi, y):
                th, mu, u, v = y
                if th <= 0.0:
                    return [-mu / (xi * xi), 0.0, v, -2.0 * v / xi]
                th3 = th ** 3
                return [-mu / (xi * xi) - (dG_v / Cv) * u * v, xi * xi * th3, v, -2.0 * v / xi + Cv * th3 * u]
            def _hit0(xi, y):
                return y[0]
            _hit0.terminal = True
            _hit0.direction = -1
            x0 = 1e-5
            y0 = [1.0 - (1.0 + dG_v * uc * uc) * x0 * x0 / 6.0, x0**3 / 3.0,
                  uc * (1.0 + Cv * x0 * x0 / 6.0), uc * Cv * x0 / 3.0]
            s = solve_ivp(_rhs, (x0, 12.0), y0, events=_hit0, method="DOP853", rtol=rtol, atol=rtol * 1e-2)
            x1 = float(s.t_events[0][0])
            _, m1, u1, v1 = [float(z) for z in s.y_events[0][0]]
            return x1, m1, u1, v1, (u1 + x1 * v1) - 1.0

        for _ in range(5):
            uc_s = float(brentq(lambda c: _integ(c, C_def)[4], 1e-4, 1.0, xtol=1e-12))
            x1, m1, u1, v1, _ = _integ(uc_s, C_def)
            C_new = 2.0 * beta2_v * (x1 / m1) * Phi_WD_v
            if abs(C_new - C_def) / C_def < 1e-11:
                break
            C_def = C_new
        m_rat = m1 / mu1_gr
        dG_ex = m_rat**(-2.0 / 3.0) - 1.0
        return {
            "beta_2": beta2_v,
            "delta_G_ext": dG_v,
            "Phi_WD": Phi_WD_v,
            "u_center": uc_s,
            "Q_ext": float((x1 * x1 * v1) / (C_def * m1)),
            "M_Ch_over_GR": m_rat,
            "frac_M_Ch_shift": m_rat - 1.0,
            "dG_WD_exact": dG_ex,
            "suppression_dG_WD_over_dG_ext": dG_ex / dG_v,
        }

    Phi_wd3000 = 1.4 * G_SI * M_SUN / (3.0e6 * C_SI**2)
    Phi_wd5000 = 1.4 * G_SI * M_SUN / (5.0e6 * C_SI**2)
    coupled_def_wd = []
    for wd_lbl, Phi_w in [("WD_3000km", Phi_wd3000), ("WD_5000km", Phi_wd5000)]:
        for b2 in [100.0, 300.0, 1000.0]:
            rw = solve_coupled_def_wd(b2, 0.04, Phi_w)
            rw["wd_model"] = wd_lbl
            coupled_def_wd.append(rw)
    _def_unsc = solve_coupled_def_wd(1e-3, 0.04, Phi_wd3000)
    _def_c9 = solve_coupled_def_wd(1000.0, 0.04, Phi_wd3000, rtol=1e-9)
    _def_c12 = solve_coupled_def_wd(1000.0, 0.04, Phi_wd3000, rtol=1e-12)
    coupled_def_wd_conv = {
        "unscreened_beta2_1e-3_dG_WD": _def_unsc["dG_WD_exact"],
        "b1000_dG_WD_rtol_1e-9": _def_c9["dG_WD_exact"],
        "b1000_dG_WD_rtol_1e-12": _def_c12["dG_WD_exact"],
        "abs_diff": abs(_def_c9["dG_WD_exact"] - _def_c12["dG_WD_exact"]),
    }
    # Universal n=3 polytrope symmetron thin-shell check: inside a dense WD (rho >> rho_*),
    # A(phi) = 1 + phi^2/(2 M^2) obeys the identical interior Klein-Gordon equation with beta_2 = (M_Pl/M)^2.
    # At the uniform-sphere threshold x = sqrt(6 Phi_WD) M_Pl / M = 1 (beta_2 = 1/(6 Phi_WD)):
    _b2_x1 = 1.0 / (6.0 * Phi_wd3000)
    _sym_x1 = solve_coupled_def_wd(_b2_x1, 0.04, Phi_wd3000)
    _b2_half = float(brentq(lambda b: solve_coupled_def_wd(b, 0.04, Phi_wd3000)["suppression_dG_WD_over_dG_ext"] - 0.5, 1.0, _b2_x1))
    _tight_fac = _b2_x1 / _b2_half
    symmetron_n3_check = {
        "suppression_at_uniform_x1": _sym_x1["suppression_dG_WD_over_dG_ext"],
        "Q_ext_at_uniform_x1": _sym_x1["Q_ext"],
        "u_center_at_uniform_x1": _sym_x1["u_center"],
        "x_max_for_50pct_unscreened_n3_WD": math.sqrt(6.0 * _b2_half * Phi_wd3000),
        "rho_star_tightening_factor_50pct": _tight_fac,
        "rho_star_max_5000km_dG004_50pct": (4.0 / (3.0 * 0.04 * Phi_wd5000)) / _tight_fac,
        "rho_star_max_3000km_dG004_50pct": (4.0 / (3.0 * 0.04 * Phi_wd3000)) / _tight_fac,
    }

    return {
        "alpha_limit_cassini_1sig": alpha_limit_cassini,
        "benchmarks": model_rows,
        "polytrope_screening_convergence": screen_conv,
        "coupled_nonlinear_def_wd": coupled_def_wd,
        "coupled_nonlinear_def_wd_convergence": coupled_def_wd_conv,
        "symmetron_n3_polytrope_check": symmetron_n3_check,
        "def_ode_egsm_b300": def_ode_egsm,
        "def_ode_sweep": def_ode_sweep,
        "def_ode_convergence": def_ode_conv,
        "object_screening_uniform": obj_screening,
    }


def part3_screened_and_walls() -> dict:
    """Class II: Chameleon, Symmetron/Asymmetron, and Domain-Wall/Bubble bounds."""
    # Newtonian potentials Phi_N = GM/(Rc^2) and mean densities rho/rho_c0
    objects = [
        ("NS_1.4Msun_12km", 1.4 * M_SUN, 1.2e4),
        ("WD_1.4Msun_3000km", 1.4 * M_SUN, 3.0e6),
        ("WD_1.4Msun_5000km", 1.4 * M_SUN, 5.0e6),
        ("RedDwarf_0.15Msun", 0.15 * M_SUN, 0.18 * R_SUN),
        ("Sun", M_SUN, R_SUN),
        ("RGB_core_0.5Msun", 0.5 * M_SUN, 0.02 * R_SUN),
        ("Cepheid_7Msun_50Rsun", 7.0 * M_SUN, 50.0 * R_SUN),
        ("RGB_env_1Msun_100Rsun", 1.0 * M_SUN, 100.0 * R_SUN),
        ("Earth", M_EARTH, R_EARTH),
        ("Moon", M_MOON, R_MOON),
    ]
    hierarchy = []
    Phi_wd_ref = 1.4 * G_SI * M_SUN / (3.0e6 * C_SI**2)
    Phi_wd_5000 = 1.4 * G_SI * M_SUN / (5.0e6 * C_SI**2)
    for name, M, R in objects:
        Phi_N = G_SI * M / (R * C_SI**2)
        rho = M / ((4.0 / 3.0) * math.pi * R**3)
        # Potential ratio Phi_WD / Phi_obj; note the actual chameleon shift in the same
        # environment is Delta G_obj / G_N = min(2*beta^2, delta_G * Phi_WD / Phi_obj),
        # so the amplification factor is capped by min(2*beta^2 / delta_G, Phi_WD / Phi_obj).
        hierarchy.append({
            "object": name,
            "Phi_N": Phi_N,
            "rho_g_cm3": rho * 1e-3,
            "rho_over_rhoc0": rho / RHO_C0,
            "phi_ratio_WD3000_over_obj": Phi_wd_ref / Phi_N,
            "phi_ratio_WD5000_over_obj": Phi_wd_5000 / Phi_N,
        })

    # Exact chameleon saturation/screening dichotomy:
    # To achieve Delta G_WD / G_N = delta_G in an unscreened outer galaxy requires
    # 2*beta^2 >= delta_G and chi_c,out = (delta_G / (2*beta^2)) * Phi_WD.
    Phi_mw = 1.0e-6
    Phi_sun = G_SI * M_SUN / (R_SUN * C_SI**2)
    Phi_ceph = 7.0 * G_SI * M_SUN / (50.0 * R_SUN * C_SI**2)
    rho_ism_over_rhoc = 1.67e-21 / RHO_C0
    cassini_lim = 2.3e-5
    chameleon_dichotomy = []
    for dG in [0.04, 0.11]:
        for wd_label, Phi_wd in [("WD_3000km", Phi_wd_ref), ("WD_5000km", Phi_wd_5000)]:
            # Regime 1: minimal coupling 2*beta^2 = delta_G (amplification = 1x, unscreened WD)
            chi_min_coupling = Phi_wd
            gamma_ppn_min_coupling = 2.0 * dG / (1.0 + dG)
            lam_ism_min_kpc = math.sqrt(2.0 * chi_min_coupling / (3.0 * rho_ism_over_rhoc)) * H_INV_MPC * 1e3
            # Regime 2: Hu-Sawicki f(R) with 2*beta^2 = 1/3 (max amplification = (1/3)/delta_G)
            two_b2_fR = 1.0 / 3.0
            chi_fR = (dG / two_b2_fR) * Phi_wd
            fR0_req = (2.0 / 3.0) * chi_fR
            amp_cap_fR = two_b2_fR / dG
            lam_ism_fR_kpc = math.sqrt(2.0 * chi_fR / (3.0 * rho_ism_over_rhoc)) * H_INV_MPC * 1e3
            # Regime 3: MW-screened (chi_c,out <= Phi_MW) or Sun-screened (chi_c,out <= Phi_sun)
            two_b2_mw_screen = dG * (Phi_wd / Phi_mw)
            two_b2_sun_screen = dG * (Phi_wd / Phi_sun)
            chameleon_dichotomy.append({
                "delta_G": dG,
                "wd_model": wd_label,
                "Phi_WD": Phi_wd,
                "min_coupling_2b2": dG,
                "min_coupling_max_amp": 1.0,
                "min_coupling_chi_c": chi_min_coupling,
                "min_coupling_chi_over_PhiMW": chi_min_coupling / Phi_mw,
                "min_coupling_chi_over_PhiSun": chi_min_coupling / Phi_sun,
                "min_coupling_lambda_ISM_kpc": lam_ism_min_kpc,
                "min_coupling_abs_gammaPPN_minus1_unscreened": gamma_ppn_min_coupling,
                "min_coupling_cassini_violation_factor": gamma_ppn_min_coupling / cassini_lim,
                "fR_2b2": two_b2_fR,
                "fR_max_amp_factor": amp_cap_fR,
                "fR_chi_c": chi_fR,
                "fR_abs_fR0_required": fR0_req,
                "fR_chi_over_PhiMW": chi_fR / Phi_mw,
                "fR_chi_over_PhiSun": chi_fR / Phi_sun,
                "fR_lambda_ISM_kpc": lam_ism_fR_kpc,
                "MW_screened_min_2b2": two_b2_mw_screen,
                "MW_screened_outer_Ceph_DeltaG_over_G": two_b2_mw_screen,
                "MW_screened_outer_Ceph_amp_factor": two_b2_mw_screen / dG,
                "Sun_screened_min_2b2": two_b2_sun_screen,
                "Sun_screened_outer_Ceph_DeltaG_over_G": two_b2_sun_screen,
                "Sun_screened_outer_Ceph_amp_factor": two_b2_sun_screen / dG,
                "Phi_Cepheid_unscreened_in_MW_regime": Phi_ceph < Phi_mw,
            })

    # Exact Gauss-law chameleon thin-shell check for an n=3 polytropic WD vs uniform sphere
    # (Davis, Lim, Sakstein & Shaw 2012, PRD 85, 123006):
    # Integrating r^2 phi' = (beta / (4 pi M_Pl)) (M(r) - M(r_s)) from r_s to infinity gives
    #   chi_c / Phi_surf = 1 + (xi_1 / mu_1) * [theta(xi_s) - mu(xi_s) / xi_s],
    # compared to 1.5 * [1 - (1 - Q)^(2/3)] for an exact uniform sphere and Q in the thin-shell approx.
    def _le_n3_rhs(xi, y):
        th, mu = y
        if th <= 0.0:
            return [-mu / (xi * xi), 0.0]
        return [-mu / (xi * xi), xi * xi * (th ** 3)]
    def _hit0(xi, y):
        return y[0]
    _hit0.terminal = True
    _hit0.direction = -1
    _sol_le3 = solve_ivp(_le_n3_rhs, (1e-6, 10.0), [1.0 - 1e-12 / 6.0, 1e-18 / 3.0],
                         events=_hit0, method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
    _xi1_3, _mu1_3 = float(_sol_le3.t_events[0][0]), float(_sol_le3.y_events[0][0][1])
    polytrope_chameleon_check = []
    for _lbl, _Q in [
        ("fR_dG004_Q012", 0.12),
        ("fR_dG011_Q033", 0.33),
        ("min_coupling_Q100", 1.00),
    ]:
        _unif_exact = 1.5 * (1.0 - (1.0 - _Q) ** (2.0 / 3.0))
        if _Q >= 1.0:
            _xi_s = 0.0
            _poly_exact = 1.0 + _xi1_3 / _mu1_3
        else:
            _xi_s = float(brentq(lambda x: _sol_le3.sol(x)[1] / _mu1_3 - (1.0 - _Q), 1e-5, _xi1_3))
            _th_s, _mu_s = _sol_le3.sol(_xi_s)
            _poly_exact = float(1.0 + (_xi1_3 / _mu1_3) * (_th_s - _mu_s / _xi_s))
        polytrope_chameleon_check.append({
            "case": _lbl,
            "Q_mass_fraction": _Q,
            "thin_shell_approx_chi_over_Phi": _Q,
            "uniform_sphere_exact_chi_over_Phi": _unif_exact,
            "n3_polytrope_exact_chi_over_Phi": _poly_exact,
            "ratio_poly_over_thinshell": _poly_exact / _Q,
            "ratio_poly_over_uniform": _poly_exact / _unif_exact,
            "xi_s_over_xi1": _xi_s / _xi1_3,
        })

    # Symmetron/asymmetron exact bounds (A = 1 + phi^2 / (2 M^2), beta_+ = M_Pl phi_+ / M^2, 2 beta_+^2 >= delta_G)
    sym_bounds = []
    for dG in [0.04, 0.11]:
        kappa = 1.0  # Delta V <= kappa * rho_c0
        for env, rho_gcc in [("Galaxy_ISM_1Hcm3", 1.67e-24), ("Cepheid_env", 1.0e-7), ("Sun_mean", 1.41), ("WD_mean", 1.0e6)]:
            rho_si = rho_gcc * 1e3
            rho_ratio = rho_si / RHO_C0
            # Case 1: unscreened interior (rho_star < rho_*): m >= sqrt(3*dG/(2*kappa)) H0 (rho/rho_c0)
            m_min_over_H0 = math.sqrt(1.5 * dG / kappa) * rho_ratio
            lam_max_m = (C_SI / H0_SI) / m_min_over_H0
            M_over_Mpl_max = math.sqrt(2.0 * kappa / (dG * rho_ratio))
            sym_bounds.append({
                "delta_G": dG,
                "medium": env,
                "rho_g_cm3": rho_gcc,
                "rho_over_rhoc0": rho_ratio,
                "M_over_Mpl_max_interior": M_over_Mpl_max,
                "lambda_C_max_m_interior": lam_max_m,
            })

    # Case 2: thin-shell interior condition m_* R_* = sqrt(6 Phi_*) M_Pl / M <= 1 => M/M_Pl >= sqrt(6 Phi_*)
    # Combined with Delta V = (1/4) m^2 phi_+^2 <= kappa rho_c0 and 2 beta_+^2 >= dG:
    # (1/4) m^2 phi_+^2 >= (dG/8) rho_* (M/M_Pl)^2 <= kappa rho_c0
    # => rho_*/rho_c0 = m^2 M^2 / (3 H0^2 M_Pl^2) <= 8 kappa / (dG * (M/M_Pl)^2) <= 4 kappa / (3 dG Phi_*)
    sym_thinshell = []
    for dG in [0.04, 0.11]:
        for name, Phi_N in [("Cepheid_7Msun_50Rsun", 7.0 * G_SI * M_SUN / (50.0 * R_SUN * C_SI**2)),
                            ("Sun", G_SI * M_SUN / (R_SUN * C_SI**2)),
                            ("WD_5000km", Phi_wd_5000),
                            ("WD_3000km", Phi_wd_ref)]:
            M_min = math.sqrt(6.0 * Phi_N)
            rho_star_max = 4.0 / (3.0 * dG * Phi_N)  # kappa = 1
            # Minimum lambda_C at rho_* = 2e5 rho_c0 (typical spiral disk ISM) if viable
            rho_ism = 2.0e5
            lam_at_ism_kpc = (M_min / math.sqrt(3.0 * rho_ism)) * H_INV_MPC * 1e3
            sym_thinshell.append({
                "delta_G": dG,
                "object": name,
                "Phi_N": Phi_N,
                "M_over_Mpl_min": M_min,
                "rho_star_max_over_rhoc0_kappa1": rho_star_max,
                "lambda_C_kpc_if_rho_star_2e5rhoc": lam_at_ism_kpc,
                "exceeds_ISM_2e5rhoc": rho_star_max >= rho_ism,
            })

    # Domain-wall / spatial-bubble Bogomolny/Cauchy-Schwarz bound for bare Planck-mass shift F(phi)
    wall_bounds = []
    for dG, rb_Mpc, w_Mpc in [(0.04, 22.4, 5.0), (0.04, 22.4, 1.0), (0.11, 44.0, 5.0), (0.11, 44.0, 10.0)]:
        dlnF = math.log(1.0 + dG)
        H0_w = w_Mpc / H_INV_MPC
        for om in [0.0, 1.0, 4.0e4]:
            dphi = math.sqrt((2.0 * om + 3.0) / 2.0) * dlnF
            Phi_w_min = (rb_Mpc / (2.0 * w_Mpc)) * dphi**2
            Vb_min_rhoc = (dphi**2) / (6.0 * H0_w**2)
            # Wall thickness if V_b <= rho_c0
            w_min_if_Vb_rhoc_Mpc = (dphi / math.sqrt(6.0)) * H_INV_MPC
            wall_bounds.append({
                "delta_G": dG,
                "r_b_Mpc": rb_Mpc,
                "w_Mpc": w_Mpc,
                "omega": om,
                "Delta_phiE_over_Mpl": dphi,
                "Phi_w_min": Phi_w_min,
                "Vb_min_over_rhoc0": Vb_min_rhoc,
                "w_min_Mpc_if_Vb_le_rhoc0": w_min_if_Vb_rhoc_Mpc,
            })

    return {
        "thin_shell_hierarchy": hierarchy,
        "chameleon_dichotomy": chameleon_dichotomy,
        "polytrope_n3_chameleon_check": polytrope_chameleon_check,
        "symmetron_interior_bounds": sym_bounds,
        "symmetron_thinshell_bounds": sym_thinshell,
        "bare_F_domain_wall_bounds": wall_bounds,
    }


def solve_dhost_lane_emden(n: float, Y: float, h: float = 1e-3, xi_max: float = 12.0) -> tuple[float, float, float]:
    """Exact RK4 integration of the DHOST Vainshtein-breaking modified Lane-Emden equation.

    From Saltas & Lopes 2019 (1909.02552) eq. (3) and Dima & Vernizzi 2018 (1712.04731) eqs. (15, 21)
    with Y = 4 * gamma_1 = -2*(alpha_H + beta_1)^2 / (alpha_H + 2*beta_1) (quartic Vainshtein-breaking
    c_T=1 Type Ia DHOST branch, alpha_H + 2*beta_1 != 0, requiring UV physics below LIGO scale Lambda_3):
        dP/dr = -G M(r) rho / r^2 - (G Y / 4) M''(r) rho.
    Using M'(r) = 4 pi r^2 rho, M''(r) = 8 pi r rho + 4 pi r^2 rho', and Lane-Emden variables
    rho = rho_c theta^n, P = K rho^(1+1/n), r = alpha xi, alpha^2 = (n+1) K rho_c^(1/n - 1) / (4 pi G):
        theta' = -mu / xi^2 - (Y / 4) * [ 2 xi theta^n + n xi^2 theta^(n-1) theta' ],
        mu'    = xi^2 theta^n,
    where mu(xi) = M(r) / (4 pi alpha^3 rho_c).
    Algebraically solving for theta' (exact, no approximation!):
        theta' = - [ mu / xi^2 + (Y / 2) xi theta^n ] / [ 1 + (n Y / 4) xi^2 theta^(n-1) ].
    Check small-xi series: mu ~ xi^3 / 3, so mu/xi^2 + (Y/2) xi = (1/3 + Y/2) xi = (1/3)(1 + 3Y/2) xi!
    Matches the exact central G_eff(0)/G_N = 1 + 3Y/2!
    Check singularity: denominator > 0 everywhere for Y > -1/6? Actually xi^2 theta^(n-1) attains a finite
    maximum (for n=3, max ~ 1.07; for n=3/2, max ~ 0.67), and note for n=3, 1 + (3Y/4) xi^2 theta^2 > 0
    for Y > -1.24; the Saito et al. 2015 hydrostatic bound is Y > -2/3 (gamma_1 > -1/6).
    Notice exact surface behavior: at theta -> 0 (for n > 1), theta^(n-1) -> 0 and theta^n -> 0, so
    theta'(xi_1) = -mu_1 / xi_1^2 smoothly!
    Returns (xi_1, mu_1, rho_c_over_avg).
    """
    def rhs(xi, th, mu):
        if th <= 0.0:
            return (-mu / (xi * xi) if xi > 0 else 0.0), 0.0
        if xi < 1e-9:
            return -(1.0 / 3.0 + 0.5 * Y) * xi, xi * xi
        th_n = th**n
        th_nm1 = th**(n - 1.0)
        num = mu / (xi * xi) + 0.5 * Y * xi * th_n
        den = 1.0 + 0.25 * n * Y * xi * xi * th_nm1
        if den <= 1e-6:
            raise ValueError(f"Hydrostatic instability (den={den}) at xi={xi}, Y={Y}")
        return -num / den, xi * xi * th_n

    # Initialize using exact O(xi^2) series at xi = h0
    xi = 0.0
    th = 1.0
    mu = 0.0
    prev = (xi, th, mu)
    steps = int(xi_max / h) + 1
    for _ in range(steps):
        prev = (xi, th, mu)
        k1t, k1m = rhs(xi, th, mu)
        k2t, k2m = rhs(xi + 0.5 * h, th + 0.5 * h * k1t, mu + 0.5 * h * k1m)
        k3t, k3m = rhs(xi + 0.5 * h, th + 0.5 * h * k2t, mu + 0.5 * h * k2m)
        k4t, k4m = rhs(xi + h, th + h * k3t, mu + h * k3m)
        th_new = th + (h / 6.0) * (k1t + 2 * k2t + 2 * k3t + k4t)
        mu_new = mu + (h / 6.0) * (k1m + 2 * k2m + 2 * k3m + k4m)
        xi_new = xi + h
        if th_new <= 0.0:
            # Linear + secant root refinement on the last step
            lo, hi = 0.0, h
            for _it in range(40):
                mid = 0.5 * (lo + hi)
                km1t, km1m = rhs(xi, th, mu)
                km2t, km2m = rhs(xi + 0.5 * mid, th + 0.5 * mid * km1t, mu + 0.5 * mid * km1m)
                km3t, km3m = rhs(xi + 0.5 * mid, th + 0.5 * mid * km2t, mu + 0.5 * mid * km2m)
                km4t, km4m = rhs(xi + mid, th + mid * km3t, mu + mid * km3m)
                thm = th + (mid / 6.0) * (km1t + 2 * km2t + 2 * km3t + km4t)
                if thm > 0.0:
                    lo = mid
                else:
                    hi = mid
            ds = 0.5 * (lo + hi)
            km1t, km1m = rhs(xi, th, mu)
            km2t, km2m = rhs(xi + 0.5 * ds, th + 0.5 * ds * km1t, mu + 0.5 * ds * km1m)
            km3t, km3m = rhs(xi + 0.5 * ds, th + 0.5 * ds * km2t, mu + 0.5 * ds * km2m)
            km4t, km4m = rhs(xi + ds, th + ds * km3t, mu + ds * km3m)
            mu_end = mu + (ds / 6.0) * (km1m + 2 * km2m + 2 * km3m + km4m)
            xi1 = xi + ds
            return xi1, mu_end, xi1**3 / (3.0 * mu_end)
        xi, th, mu = xi_new, th_new, mu_new
    raise RuntimeError(f"Did not reach surface for n={n}, Y={Y}")


def part3b_dhost_and_vainshtein() -> dict:
    """Class III: Type Ia DHOST (both GW-decay-safe alpha_H = -2*beta_1 and
    quartic Vainshtein-breaking alpha_H + 2*beta_1 != 0) and Galileon/K-mouflage ratios."""
    # Regime III.b-1: GW-decay-safe c_T = 1 Type Ia DHOST (alpha_V = -alpha_H,
    # alpha_H + 2*beta_1 = 0; Creminelli et al. 2018 fn. 4, Crisostomi, Lewandowski &
    # Vernizzi 2019 arXiv:1903.11591).
    # Inside every non-relativistic star:
    #   beta_1(t) < 0 is excluded at ALL epochs (non-1/r^2 singular potential, eq. 35 of 1903.11591).
    #   beta_1(t) >= 0 gives exact inverse-square gravity with UNIVERSAL interior coupling:
    #     G_in(t) = 1 / [8 pi M^2(t) (1 - beta_1(t))^2].
    gw_safe_dhost = []
    for label, dG in [("EGSM_dG004", 0.04), ("OGSM_dG011", 0.11), ("MP21_dG-010", -0.10)]:
        # Pure-beta_1(t) step at constant M^2 (with beta_1(t_0) = 0):
        # (1 - beta_1,past)^{-2} = 1 + delta_G => beta_1,past = 1 - (1 + delta_G)^{-1/2}
        beta1_past = 1.0 - (1.0 + dG)**(-0.5)
        # Pure-M^2(t) step at beta_1 = 0: M_past^2/M_0^2 = 1/(1+delta_G)
        # => d_L^GW / d_L^EM = M(0) / M(z > z_T) = sqrt(1 + delta_G)
        dl_gw_over_em = math.sqrt(1.0 + dG)
        gw_safe_dhost.append({
            "benchmark": label,
            "delta_G": dG,
            "pure_beta1_past_if_M_const": beta1_past,
            "pure_beta1_allowed_by_stellar_existence": beta1_past >= 0.0,
            "pure_M_dLGW_over_dLEM_beyond_dT": dl_gw_over_em,
            "pure_M_dLGW_frac_shift": dl_gw_over_em - 1.0,
        })

    # Regime III.b-2: Quartic Vainshtein-breaking DHOST (alpha_H + 2*beta_1 != 0,
    # requires UV breakdown below LIGO cutoff Lambda_3; Dima & Vernizzi 2018 1712.04731).
    # Analytic Y=0 checks:
    # n=3:   xi_1 = 6.8968486, mu_1 = 2.0182360
    # n=3/2: xi_1 = 3.6537537, mu_1 = 2.7140551
    xi1_3_0, mu1_3_0, _ = solve_dhost_lane_emden(3.0, 0.0, h=1e-3)
    xi1_15_0, mu1_15_0, _ = solve_dhost_lane_emden(1.5, 0.0, h=1e-3)

    # Scan Y across static helioseismology reference [-1.8e-3, +1.2e-3] and nonlinear past range [-0.66, +0.70]
    Y_vals = [-0.66, -0.60, -0.40, -0.22, -0.05, -0.01, -0.0018, 0.0, 0.0012, 0.01, 0.05, 0.10, 0.40, 0.65]
    wd_table = []
    rd_table = []
    for Y in Y_vals:
        x3, m3, _ = solve_dhost_lane_emden(3.0, Y, h=1e-3, xi_max=25.0)
        # For n=3 WD: M_Ch(Y) / M_Ch(0) = mu_1(Y) / mu_1(0)
        wd_table.append({
            "Y": Y,
            "gamma_1": Y / 4.0,
            "G_eff_center_over_GN": 1.0 + 1.5 * Y,
            "xi_1": x3,
            "mu_1": m3,
            "M_Ch_over_GR": m3 / mu1_3_0,
            "frac_M_Ch_shift": m3 / mu1_3_0 - 1.0,
            "implied_G_eff_frac_from_Mch": (m3 / mu1_3_0)**(-2.0 / 3.0) - 1.0,
        })
        x15, m15, _ = solve_dhost_lane_emden(1.5, Y, h=1e-3, xi_max=25.0)
        cT_ratio = (x15 / m15) / (xi1_15_0 / mu1_15_0)
        cRho_ratio = (x15**3 / m15) / (xi1_15_0**3 / mu1_15_0)
        rd_table.append({
            "Y": Y,
            "G_eff_center_over_GN": 1.0 + 1.5 * Y,
            "xi_1": x15,
            "mu_1": m15,
            "c_T_over_GR": cT_ratio,
            "c_rho_over_GR": cRho_ratio,
            "K_fixed_R_ratio_adiabatic": (x15 * m15**(1.0 / 3.0)) / (xi1_15_0 * mu1_15_0**(1.0 / 3.0)),
        })

    # Exact nonlinear Y_past roots required to match SN Ia M_Ch shifts purely via Y(t) at fixed G_N,
    # PLUS exact Eddington n=3 standard-model past-Sun & 7 M_sun Cepheid luminosity shifts
    # (Koyama & Sakstein 2015, arXiv:1502.06872, eqs. 42-44: (1-beta)/beta^4 = (mu_1(0)/mu_1(Y))^2 (M/M_Edd)^2).
    def find_Y_past_root(target_ratio: float, lo: float, hi: float, h_step: float = 3e-4) -> float:
        _, m0_h, _ = solve_dhost_lane_emden(3.0, 0.0, h=h_step, xi_max=25.0)
        return float(brentq(lambda Yv: solve_dhost_lane_emden(3.0, Yv, h=h_step, xi_max=25.0)[1] / m0_h - target_ratio, lo, hi))

    def eddington_L_ratio(M_Msun: float, m_ratio: float, mu_mol: float = 0.61) -> float:
        """L(M, Y)/L(M, 0) = (1 - beta(Y)) / (1 - beta(0)) where m_ratio = mu_1(Y)/mu_1(0)."""
        M_Edd = 18.3 / (mu_mol**2)
        def solve_beta(om_inv_sq):
            rhs = om_inv_sq * (M_Msun / M_Edd)**2
            return float(brentq(lambda b: (1.0 - b) / (b**4) - rhs, 1e-6, 1.0 - 1e-15))
        b0 = solve_beta(1.0)
        bY = solve_beta(1.0 / (m_ratio**2))
        return (1.0 - bY) / (1.0 - b0)

    # Cross-check against Koyama & Sakstein (2015) Fig. 3 (1 M_sun, mu=0.5: Y=0.1 -> >0.95, Y=0.2 -> ~0.90)
    _, m_01, _ = solve_dhost_lane_emden(3.0, 0.10, h=3e-4, xi_max=25.0)
    _, m_02, _ = solve_dhost_lane_emden(3.0, 0.20, h=3e-4, xi_max=25.0)
    _, m_00, _ = solve_dhost_lane_emden(3.0, 0.00, h=3e-4, xi_max=25.0)
    ks15_check = {
        "L_ratio_1Msun_mu05_Y0p1": eddington_L_ratio(1.0, m_01 / m_00, 0.50),
        "L_ratio_1Msun_mu05_Y0p2": eddington_L_ratio(1.0, m_02 / m_00, 0.50),
    }

    target_wl = (H0_SHOES_KMS_MPC / H0_PLANCK_KMS_MPC)**(-2.0 / 0.97)
    target_egsm = 1.04**(-1.5)
    target_ch = (H0_SHOES_KMS_MPC / H0_PLANCK_KMS_MPC)**2.0
    Y_past_requirements = []
    for label, tgt, lo, hi in [
        ("Pure_SN_WL_DeltaMB_-0.175", target_wl, -0.665, 0.0),
        ("EGSM_MCh_shift_dG004", target_egsm, -0.665, 0.0),
        ("Naive_Chandrasekhar_DeltaMB_-0.175", target_ch, 0.0, 1.0),
    ]:
        Yv = find_Y_past_root(tgt, lo, hi, h_step=3e-4)
        x15, m15, _ = solve_dhost_lane_emden(1.5, Yv, h=3e-4, xi_max=25.0)
        x15_0, m15_0, _ = solve_dhost_lane_emden(1.5, 0.0, h=3e-4, xi_max=25.0)
        L_sun_past_over_0 = eddington_L_ratio(1.0, tgt, 0.61)
        L_ceph_past_over_0 = eddington_L_ratio(7.0, tgt, 0.61)
        S_step_0_over_past = 1.0 / L_sun_past_over_0  # fixed G_N => fixed Earth orbital radius a
        dF_step = 238.0 * (S_step_0_over_past - 1.0)
        dT_bb = 255.0 * (S_step_0_over_past**0.25 - 1.0)
        Y_past_requirements.append({
            "case": label,
            "target_MCh_over_GR": tgt,
            "target_frac_MCh_shift": tgt - 1.0,
            "Y_past_required_fixed_GN": Yv,
            "G_eff_center_over_GN_at_Y_past": 1.0 + 1.5 * Yv,
            "cT_RD_over_GR_at_Y_past": (x15 / m15) / (x15_0 / m15_0),
            "Eddington_L_sun_past_over_0": L_sun_past_over_0,
            "Eddington_L0_over_Lpast_sun": S_step_0_over_past,
            "Eddington_solar_dF_Wm2_fixed_a": dF_step,
            "Eddington_solar_dT_bb_K_fixed_a": dT_bb,
            "Eddington_solar_dT_ECS3_K_fixed_a": dF_step / 1.23,
            "Eddington_L_7Msun_past_over_0": L_ceph_past_over_0,
            "Eddington_dM_bol_7Msun_mag": -2.5 * math.log10(L_ceph_past_over_0),
        })

    # Convergence check for Y = +0.01 (n=3), Y = -0.0018 (n=3/2), and nonlinear root Y_past (Pure-SN WL)
    ref_wd = solve_dhost_lane_emden(3.0, 0.01, h=1e-4)
    ref_rd = solve_dhost_lane_emden(1.5, -0.0018, h=1e-4)
    ref_Ywl = find_Y_past_root(target_wl, -0.665, 0.0, h_step=1e-4)
    conv_le = []
    for h in [1e-2, 3e-3, 1e-3, 3e-4, 1e-4]:
        wd = solve_dhost_lane_emden(3.0, 0.01, h=h)
        rd = solve_dhost_lane_emden(1.5, -0.0018, h=h)
        ywl_h = find_Y_past_root(target_wl, -0.665, 0.0, h_step=h)
        conv_le.append({
            "h": h,
            "wd_mu1": wd[1],
            "wd_abs_err_vs_1e-4": abs(wd[1] - ref_wd[1]),
            "rd_xi1": rd[0],
            "rd_abs_err_vs_1e-4": abs(rd[0] - ref_rd[0]),
            "Y_past_WL_root": ywl_h,
            "Y_past_WL_abs_err_vs_1e-4": abs(ywl_h - ref_Ywl),
        })

    # Finite-difference sensitivity d ln M_Ch / dY at Y = 0
    _, mp, _ = solve_dhost_lane_emden(3.0, 1e-4, h=3e-4)
    _, mm, _ = solve_dhost_lane_emden(3.0, -1e-4, h=3e-4)
    dlnMch_dY = (math.log(mp) - math.log(mm)) / 2e-4

    # 1D radiative Kramers-opacity (kappa ~ rho T^-3.5) + pp-chain (eps ~ rho T^4) ideal-gas star
    # in quartic Vainshtein-breaking DHOST gravity via 4th-order collocation BVP in regular variables
    # (W = ln(P / T^4.25), T, m, l), verifying solar-like radiative main-sequence luminosity shifts
    # beyond the constant-opacity Eddington n=3 standard model.
    def _solve_kramers_bvp(Y_val: float, init_sol=None, s0: float = 1e-3, s1: float = 0.995, tol: float = 1e-8, n_init: int = 220):
        def ode(s, y, p):
            W, T, m, l = y
            dc, xs, ms, ls = p
            x = xs * s
            eW = np.exp(W)
            d = eW * (T ** 3.25)
            dT_dx = -(eW * eW * l) / (x * x)
            q = 0.25 * (x * x) * eW * (T ** 2.25)
            den = 1.0 + Y_val * q
            dW_dx = (-m / (x * x) - 4.25 * dT_dx - 3.25 * Y_val * q * dT_dx - (2.0 / x) * Y_val * q * T) / (T * den)
            return xs * np.vstack([dW_dx, dT_dx, x * x * d, x * x * d * d * (T ** 4)])

        def bc(ya, yb, p):
            dc, xs, ms, ls = p
            x0, x1 = xs * s0, xs * s1
            P0 = dc - 0.5 * (1.0 / 3.0 + 0.5 * Y_val) * (dc ** 2) * (x0 ** 2)
            T0 = 1.0 - (dc ** 3 / 6.0) * (x0 ** 2)
            W0 = math.log(P0) - 4.25 * math.log(T0)
            T1 = (ms / 4.25) * (1.0 / x1 - 1.0 / xs)
            W1 = 0.5 * math.log(ms / (4.25 * ls))
            return np.array([
                ya[0] - W0, ya[1] - T0, ya[2] - (dc / 3.0) * (x0 ** 3), ya[3] - (dc ** 2 / 3.0) * (x0 ** 3),
                yb[0] - W1, yb[1] - T1, yb[2] - ms, yb[3] - ls,
            ])

        th = np.linspace(0.0, math.pi, n_init)
        s_grid = s0 + (s1 - s0) * 0.5 * (1.0 - np.cos(th))
        if init_sol is None:
            dc0, xs0, ms0, ls0 = 0.712075, 14.30553, 16.01873, 1.306425
            xm = 0.35 * xs0
            x0, x1 = s0 * xs0, s1 * xs0
            def r0_fn(x, y):
                W, T, m, l = y
                eW = math.exp(W)
                d = eW * (T ** 3.25)
                dT = -(eW * eW * l) / (x * x)
                return [(-m / (x * x) - 4.25 * dT) / T, dT, x * x * d, x * x * d * d * (T ** 4)]
            P0 = dc0 - (1.0 / 6.0) * dc0**2 * x0**2
            T0 = 1.0 - (dc0**3 / 6.0) * x0**2
            y0 = [math.log(P0) - 4.25 * math.log(T0), T0, (dc0 / 3.0) * x0**3, (dc0**2 / 3.0) * x0**3]
            T1 = (ms0 / 4.25) * (1.0 / x1 - 1.0 / xs0)
            W1 = 0.5 * math.log(ms0 / (4.25 * ls0))
            so = solve_ivp(r0_fn, (x0, xm), y0, method="DOP853", rtol=1e-10, dense_output=True)
            si = solve_ivp(r0_fn, (x1, xm), [W1, T1, ms0, ls0], method="DOP853", rtol=1e-10, dense_output=True)
            y_init = np.array([so.sol(sv * xs0) if sv * xs0 <= xm else si.sol(sv * xs0) for sv in s_grid]).T
            p_init = np.array([dc0, xs0, ms0, ls0])
        else:
            y_init = init_sol.sol(np.clip(s_grid, init_sol.x[0], init_sol.x[-1]))
            p_init = init_sol.p

        sol = solve_bvp(ode, bc, s_grid, y_init, p=p_init, tol=tol, max_nodes=6000)
        assert sol.success, f"Kramers BVP failed at Y={Y_val}: {sol.message}"
        dc, xs, ms, ls = [float(v) for v in sol.p]
        s_ev = np.linspace(s0, s1, 4000)
        W_a, T_a, m_a, l_a = sol.sol(s_ev)
        x_a = xs * s_ev
        eW_a = np.exp(W_a)
        q_a = 0.25 * (x_a ** 2) * eW_a * (T_a ** 2.25)
        den_a = 1.0 + Y_val * q_a
        dT_a = -(eW_a * eW_a * l_a) / (x_a * x_a)
        dW_a = (-m_a / (x_a * x_a) - 4.25 * dT_a - 3.25 * Y_val * q_a * dT_a - (2.0 / x_a) * Y_val * q_a * T_a) / (T_a * den_a)
        nabla_a = (dT_a / T_a) / (dW_a + 4.25 * dT_a / T_a)
        L_sc = ls * (ms ** (-71.0 / 13.0))
        R_sc = xs * (ms ** (-1.0 / 13.0))
        Teff_sc = (L_sc / (R_sc ** 2)) ** 0.25
        return {
            "sol": sol, "Y": Y_val, "dc": dc, "xs": xs, "ms": ms, "ls": ls,
            "L_sc": L_sc, "R_sc": R_sc, "Teff_sc": Teff_sc,
            "rho_c_over_avg": dc * xs**3 / (3.0 * ms),
            "min_den": float(np.min(den_a)),
            "max_q": float(np.max(q_a)),
            "max_nabla_interior": float(np.max(nabla_a[s_ev < 0.90])),
            "rms_res": float(np.max(sol.rms_residuals)),
        }

    _Y_egsm = Y_past_requirements[1]["Y_past_required_fixed_GN"]
    _Y_ch = Y_past_requirements[2]["Y_past_required_fixed_GN"]
    _kr0 = _solve_kramers_bvp(0.0)
    _kr_rows = []
    _kr_sols = {0.0: _kr0}
    # Smooth continuation on positive branch to Y_Ch and negative branch to Y_EGSM (plus -0.35)
    _cur = _kr0
    for _Yv in [0.10, 0.25, 0.45, _Y_ch]:
        _cur = _solve_kramers_bvp(_Yv, init_sol=_cur["sol"])
        _kr_sols[_Yv] = _cur
    _cur = _kr0
    for _Yv in [-0.08, -0.16, _Y_egsm, -0.35]:
        _cur = _solve_kramers_bvp(_Yv, init_sol=_cur["sol"])
        _kr_sols[_Yv] = _cur
    for _Yv in sorted(_kr_sols.keys()):
        _rk = _kr_sols[_Yv]
        _Lrat = _rk["L_sc"] / _kr0["L_sc"]
        _Rrat = _rk["R_sc"] / _kr0["R_sc"]
        _Trat = _rk["Teff_sc"] / _kr0["Teff_sc"]
        _S0_over_p = 1.0 / _Lrat
        _kr_rows.append({
            "Y": float(_Yv),
            "L_past_over_L0": float(_Lrat),
            "R_past_over_R0": float(_Rrat),
            "Teff_past_over_T0": float(_Trat),
            "solar_dF_Wm2_fixed_a": float(238.0 * (_S0_over_p - 1.0)),
            "solar_dT_bb_K_fixed_a": float(255.0 * (_S0_over_p**0.25 - 1.0)),
            "min_hydro_denom": _rk["min_den"],
            "max_q_piGr2rho2_over_P": _rk["max_q"],
            "max_nabla_rad_interior": _rk["max_nabla_interior"],
            "rms_res": _rk["rms_res"],
        })
    # Convergence check at Y_EGSM and Y_Ch varying (tol, s0, s1)
    _kr_conv = []
    for _lbl, _Yv in [("Y_EGSM", _Y_egsm), ("Y_Ch", _Y_ch)]:
        _ref_sol = _kr_sols[_Yv]["sol"]
        _ra = _solve_kramers_bvp(_Yv, init_sol=_ref_sol, s0=1e-3, s1=0.990, tol=1e-7)
        _rb = _solve_kramers_bvp(_Yv, init_sol=_ref_sol, s0=1e-3, s1=0.995, tol=1e-8)
        _rc = _solve_kramers_bvp(_Yv, init_sol=_ref_sol, s0=5e-4, s1=0.998, tol=1e-9)
        _kr_conv.append({
            "case": _lbl,
            "Y": float(_Yv),
            "L_ratio_1e-7_0990": float(_ra["L_sc"] / _kr0["L_sc"]),
            "L_ratio_1e-8_0995": float(_rb["L_sc"] / _kr0["L_sc"]),
            "L_ratio_1e-9_0998_s05e-4": float(_rc["L_sc"] / _kr0["L_sc"]),
            "abs_diff_L_ratio": float(abs(_rb["L_sc"] - _rc["L_sc"]) / _kr0["L_sc"]),
            "abs_diff_R_ratio": float(abs(_rb["R_sc"] - _rc["R_sc"]) / _kr0["R_sc"]),
        })

    # Thermal-memory red-dwarf (n=3/2 fully convective) radius-jump mapping for a rapid
    # time-varying quartic DHOST transition (G_past, Y_past) -> (G_0, 0), generalizing
    # Sakstein & Desmond (2026, arXiv:2610.04048, Sec. III & App. A):
    #   R_eq(G_N, Y) / R_eq,GR = G_N^((49*nu - 52)/D) * C_nuc(Y)^(49/D) * gamma_K(Y)^(36/D),
    #   R_jump / R_eq,GR = (G_past / G_0) * R_eq(G_past, Y_past) / (gamma_K(Y_past) * R_eq,GR),
    # where D = 49*nu + 249 (D = 445 for nu = 4), gamma_K = xi_1 mu_1^(1/3) / GR,
    # C_nuc = delta_rat * c_T^nu * [(I_{3+nu}/mu_1) / GR].
    def _solve_rd_n15_integrals(Yv: float, rtol: float = 1e-12):
        def _rhs(xi, y):
            th, mu, i7, i931 = y
            if th <= 0.0:
                return [-mu / (xi * xi), 0.0, 0.0, 0.0]
            dth = -(mu / (xi * xi) + 0.5 * Yv * xi * (th ** 1.5)) / (1.0 + 0.375 * Yv * xi * xi * (th ** 0.5))
            return [dth, xi * xi * (th ** 1.5), xi * xi * (th ** 7.0), xi * xi * (th ** 9.31)]
        def _hit0(xi, y):
            return y[0]
        _hit0.terminal = True
        _hit0.direction = -1
        x0 = 1e-5
        y0 = [1.0 - (1.0 / 6.0 + 0.25 * Yv) * x0 * x0, x0**3 / 3.0, x0**3 / 3.0, x0**3 / 3.0]
        s = solve_ivp(_rhs, (x0, 35.0), y0, events=_hit0, method="DOP853", rtol=rtol, atol=rtol * 1e-2)
        return float(s.t_events[0][0]), float(s.y_events[0][0][1]), float(s.y_events[0][0][2]), float(s.y_events[0][0][3])

    _xi0_rd, _mu0_rd, _I70_rd, _I90_rd = _solve_rd_n15_integrals(0.0)
    def _rd_jump_metrics(Yv: float, g_fac: float, rtol: float = 1e-12):
        xi1, mu1, I7, I9 = _solve_rd_n15_integrals(Yv, rtol=rtol)
        gK = (xi1 * mu1**(1.0 / 3.0)) / (_xi0_rd * _mu0_rd**(1.0 / 3.0))
        d_rat = (xi1**3 / mu1) / (_xi0_rd**3 / _mu0_rd)
        cT = (xi1 / mu1) / (_xi0_rd / _mu0_rd)
        Cnuc4 = d_rat * (cT**4.0) * ((I7 / mu1) / (_I70_rd / _mu0_rd))
        Req4 = (g_fac**(144.0 / 445.0)) * ((Cnuc4**49.0 * gK**36.0)**(1.0 / 445.0))
        Rj4 = (g_fac / gK) * Req4
        dG_eq4 = Rj4**(445.0 / 589.0) - 1.0
        D6 = 49.0 * 6.31 + 249.0
        expG6 = 1.0 + (49.0 * 6.31 - 52.0) / D6
        Cnuc6 = d_rat * (cT**6.31) * ((I9 / mu1) / (_I90_rd / _mu0_rd))
        Rj6 = (g_fac**expG6) * ((Cnuc6**49.0 * gK**(36.0 - D6))**(1.0 / D6))
        dG_eq6 = Rj6**(1.0 / expG6) - 1.0
        return {
            "Y_past": float(Yv),
            "delta_G_N": float(g_fac - 1.0),
            "gamma_K": float(gK),
            "C_nuc_nu4": float(Cnuc4),
            "R_eq_past_over_GR_nu4": float(Req4),
            "R_jump_over_GR_nu4": float(Rj4),
            "frac_R_jump_nu4": float(Rj4 - 1.0),
            "equiv_univ_deltaG_RD_nu4": float(dG_eq4),
            "R_jump_over_GR_nu631": float(Rj6),
            "frac_R_jump_nu631": float(Rj6 - 1.0),
            "equiv_univ_deltaG_RD_nu631": float(dG_eq6),
        }

    _Y_wl = Y_past_requirements[0]["Y_past_required_fixed_GN"]
    rd_tm_fixed_GN = []
    for _lbl, _Yv in [("Pure_SN_WL_fixed_GN", _Y_wl), ("EGSM_WD_fixed_GN", _Y_egsm), ("Naive_Ch_fixed_GN", _Y_ch)]:
        _row = _rd_jump_metrics(_Yv, 1.0)
        _row["case"] = _lbl
        rd_tm_fixed_GN.append(_row)
    # Full monotonic (delta_G_N, Y_past) curve for pure-SN WL (Delta M_Ch / M_Ch = -15.27%)
    rd_tm_wl_curve = []
    for _Yv in [-0.66, _Y_wl, -0.50, -0.30, 0.0, 0.30, 0.60, 1.00, 1.50]:
        _, _m3_y, _ = solve_dhost_lane_emden(3.0, _Yv, h=3e-4, xi_max=30.0)
        _gf = ((_m3_y / m_00) / target_wl)**(2.0 / 3.0)
        rd_tm_wl_curve.append(_rd_jump_metrics(_Yv, _gf))
    # Convergence check for _Y_wl varying rtol=1e-9 vs 1e-12
    _rd_c9 = _rd_jump_metrics(_Y_wl, 1.0, rtol=1e-9)
    _rd_c12 = _rd_jump_metrics(_Y_wl, 1.0, rtol=1e-12)
    rd_tm_conv = {
        "Y_past": float(_Y_wl),
        "R_jump_rtol_1e-9": _rd_c9["R_jump_over_GR_nu4"],
        "R_jump_rtol_1e-12": _rd_c12["R_jump_over_GR_nu4"],
        "abs_diff": abs(_rd_c9["R_jump_over_GR_nu4"] - _rd_c12["R_jump_over_GR_nu4"]),
    }

    # Cubic Galileon (r/r_V ~ rho_bar^(-1/3)) and K-mouflage (r/r_K ~ r M^(-1/2)) ratios vs Sun (1 AU)
    objs = [
        ("NS_1.4Msun_12km", 1.4 * M_SUN, 1.2e4),
        ("WD_1.4Msun_3000km", 1.4 * M_SUN, 3.0e6),
        ("RedDwarf_0.15Msun", 0.15 * M_SUN, 0.18 * R_SUN),
        ("Sun_surface", M_SUN, R_SUN),
        ("Earth_orbit_1AU", M_SUN, AU),
        ("Saturn_Cassini_9.6AU", M_SUN, 9.58 * AU),
        ("Cepheid_7Msun_50Rsun", 7.0 * M_SUN, 50.0 * R_SUN),
        ("RGB_env_1Msun_100Rsun", 1.0 * M_SUN, 100.0 * R_SUN),
        ("Galaxy_1e12Msun_20kpc", 1.0e12 * M_SUN, 20.0 * KPC),
    ]
    ref_v = AU * M_SUN**(-1.0 / 3.0)
    ref_k = AU * M_SUN**(-0.5)
    mono_table = []
    for name, M, R in objs:
        rv = R * M**(-1.0 / 3.0) / ref_v
        rk = R * M**(-0.5) / ref_k
        mono_table.append({
            "object": name,
            "r_over_rV_rel_1AU": rv,
            "F5_over_FN_Vainshtein_rel_1AU": rv**1.5,
            "r_over_rK_rel_1AU": rk,
        })

    return {
        "gw_safe_alphaH_eq_minus2beta1": gw_safe_dhost,
        "Y0_check_n3": {"xi_1": xi1_3_0, "mu_1": mu1_3_0, "lit_xi_1": 6.8968486, "lit_mu_1": 2.0182360},
        "Y0_check_n15": {"xi_1": xi1_15_0, "mu_1": mu1_15_0, "lit_xi_1": 3.6537537, "lit_mu_1": 2.7140551},
        "dlnMch_dY_at_0": dlnMch_dY,
        "static_Y_only_max_Mch_frac_shift_helioseis": max(abs(r["frac_M_Ch_shift"]) for r in wd_table if -0.0018 <= r["Y"] <= 0.0012),
        "static_Y_only_max_Geff_from_Mch_helioseis": max(abs(r["implied_G_eff_frac_from_Mch"]) for r in wd_table if -0.0018 <= r["Y"] <= 0.0012),
        "koyama_sakstein_2015_eddington_check": ks15_check,
        "Y_past_requirements_fixed_GN": Y_past_requirements,
        "kramers_pp_radiative_star_dhost": _kr_rows,
        "kramers_pp_convergence": _kr_conv,
        "red_dwarf_thermal_memory_dhost": {
            "fixed_GN_benchmarks": rd_tm_fixed_GN,
            "pure_SN_WL_combined_GN_Y_curve": rd_tm_wl_curve,
            "convergence_check": rd_tm_conv,
        },
        "dhost_wd_n3": wd_table,
        "dhost_rd_n15": rd_table,
        "lane_emden_convergence": conv_le,
        "vainshtein_kmouflage_monotonicity": mono_table,
    }


def part4_dm_baryon() -> dict:
    """Class IV: DM-baryon disformal/conformal model (1907.03775)."""
    # GW170817: |c_T/c_gamma - 1| <= 3e-15 (Abbott et al. 2017 PRL 119, 161101 -> -3e-15 to +7e-16)
    # In 1907.03775: c_gamma/c_T = Q/R = sqrt(gamma_PPN).
    c_lim = 3.0e-15
    # Conformal branch Q=R: G(rho_DM) = R^2 (1 - 2 X R_X/R) G.
    # For |2 X R_X / R| = 0.04 (or 0.11), baryon backreaction ratio |2 R_X rho_b / (2 P_X)| = |2 X R_X / R| * (rho_b / rho_DM).
    rho_DM_MW = 0.4 * 1.602176634e-10 / C_SI**2 * 1e6  # 0.4 GeV/cm^3 -> kg/m^3 (~7e-22 kg/m^3)
    rho_DM_cosmic = 0.265 * RHO_C0
    envs = [
        ("Galactic_disk", 1.67e-21, rho_DM_MW),
        ("Cepheid_env_1e-7gcc", 1.0e-4, rho_DM_MW),
        ("Sun_mean", 1.41e3, rho_DM_MW),
        ("RedDwarf_mean", 3.0e4, rho_DM_MW),
        ("WD_mean", 1.0e9, rho_DM_MW),
        ("Cosmic_mean_bar", 0.05 * RHO_C0, rho_DM_cosmic),
    ]
    rows = []
    for name, rho_b, rho_dm in envs:
        ratio = rho_b / rho_dm
        rows.append({
            "env": name,
            "rho_b_over_rho_DM": ratio,
            "backreaction_ratio_for_dG004": 0.04 * ratio,
            "backreaction_ratio_for_dG011": 0.11 * ratio,
        })
    return {
        "GW170817_max_abs_Q_over_R_minus1": c_lim,
        "GW170817_max_abs_gamma_PPN_minus1_IGM": 2.0 * c_lim,
        "baryon_backreaction_conformal_branch": rows,
    }


def part5_growth_and_solar() -> dict:
    """Linear growth factor D(z) and S_8 shift for temporal G-step models,
    plus parametric solar/paleoclimate/Kepler table (gamma_sun in [4, 5.6, 7]).
    """
    # Solve d^2 D / d(ln a)^2 + (2 + d ln H / d ln a) dD/d(ln a) - (3/2) Omega_m(a) mu_G(a) D = 0
    def solve_growth(delta_G: float, z_t: float, rtol: float, atol: float, z_start_G: float = 1e4):
        a_t = 1.0 / (1.0 + z_t)
        a_s = 1.0 / (1.0 + z_start_G)
        a_i = 1.0 / 1001.0
        ln_a_i = math.log(a_i)
        width = 0.05 * a_t  # smooth step in a

        def mu_G(a):
            s_t = 0.5 * (1.0 - math.tanh((a - a_t) / width))
            if z_start_G < 500.0:
                s_s = 0.5 * (1.0 + math.tanh((a - a_s) / (0.05 * a_s)))
            else:
                s_s = 1.0
            return 1.0 + delta_G * s_t * s_s

        def rhs(ln_a, y):
            D, dD = y
            a = math.exp(ln_a)
            E2 = OMEGA_M0 * a**(-3) + OMEGA_L0
            Om_a = OMEGA_M0 * a**(-3) / E2
            dlnH_dlna = -1.5 * Om_a
            ddD = -(2.0 + dlnH_dlna) * dD + 1.5 * Om_a * mu_G(a) * D
            return [dD, ddD]

        sol = solve_ivp(rhs, (ln_a_i, 0.0), [a_i, a_i], method="DOP853", rtol=rtol, atol=atol)
        assert sol.success
        return float(sol.y[0, -1])

    D_lcdm = solve_growth(0.0, 0.01, 1e-11, 1e-13)
    growth_rows = []
    for label, dG, zt, z_start in [
        ("LCDM", 0.0, 0.01, 1e4),
        ("EGSM_univ_z005", 0.04, 0.0052, 1e4),
        ("OGSM_univ_z010", 0.11, 0.010, 1e4),
        ("MP21_univ_z010", -0.10, 0.010, 1e4),
        ("DEF_EGSM_z10", 0.04, 0.0052, 10.0),
        ("DEF_OGSM_z10", 0.11, 0.010, 10.0),
    ]:
        D0 = solve_growth(dG, zt, 1e-11, 1e-13, z_start)
        growth_rows.append({
            "model": label,
            "delta_G": dG,
            "z_t": zt,
            "z_start_G": z_start,
            "D0_over_LCDM": D0 / D_lcdm,
            "Delta_S8_from_0.83": 0.83 * (D0 / D_lcdm - 1.0),
        })

    # Convergence check for OGSM_univ_z010
    ref_g = solve_growth(0.11, 0.010, 1e-13, 1e-15)
    growth_conv = []
    for rt, at in [(1e-6, 1e-8), (1e-8, 1e-10), (1e-10, 1e-12), (1e-12, 1e-14)]:
        gv = solve_growth(0.11, 0.010, rt, at)
        growth_conv.append({"rtol": rt, "D0_OGSM": gv, "abs_err_vs_1e-13": abs(gv - ref_g)})

    # Parametric solar/paleoclimate/Kepler table
    # Kepler's 3rd law + angular momentum conservation for a sudden step G_past -> G_0:
    #   L = m sqrt(G M a) = const => a ~ 1/G, P = 2 pi sqrt(a^3/(GM)) ~ G^-2.
    #   Wait: check exact ratio! P_0 / P_past = (G_past / G_0)^2 = (1 + delta_G)^2!
    #   (For delta_G = +0.04: P_0 is 8.16% LONGER than P_past -> days/year jumps UP by +8.16% if day unchanged!)
    #   (For delta_G = +0.11: P_0 is 23.2% LONGER!)
    #   (For delta_G = -0.10: P_0 is 19.0% SHORTER!)
    # Equilibrium blackbody temperature T_eq = [(1 - A) L / (16 pi sigma a^2)]^(1/4):
    #   Since L ~ G^gamma_sun and a ~ G^-1 => L/a^2 ~ G^(gamma_sun + 2)!
    #   So T_eq,0 / T_eq,past = (1 + delta_G)^(-(gamma_sun + 2)/4)!
    #   WAIT: check whether the step is adiabatic (sudden a -> a_0 = a_past (1+dG))!
    #   YES! For a step faster than orbital period, e increases; slower than orbital period (tau >> 1 yr,
    #   e.g. 1 Myr!), orbital angular momentum is adiabatically conserved so a ~ G^-1, giving
    #   insolation S_0 / S_past = (L_0 / L_past) * (a_past / a_0)^2 = (1 + delta_G)^(-(gamma_sun + 2))!
    #   Check with T_eff_bb = 255 K (modern Earth blackbody equilibrium without greenhouse):
    solar_rows = []
    for dG in [-0.10, 0.04, 0.11]:
        P_ratio = (1.0 + dG)**2
        for g_sun in [4.0, 5.6, 7.0]:
            L_ratio_eq = (1.0 + dG)**(-g_sun)  # L_0 / L_past (equilibrium!)
            S_ratio_eq = (1.0 + dG)**(-(g_sun + 2.0))
            dT_bb_K = 255.0 * (S_ratio_eq**0.25 - 1.0)
            # With typical Earth climate feedback ~2x Planck response (ECS ~3K per 3.7 W/m^2,
            # lambda_P ~ 3.2 W/m^2/K vs net lambda ~ 1.2 W/m^2/K; factor ~2.6x; use S_0 = 340 W/m^2, A=0.3 -> 238 W/m^2)
            dF_Wm2 = 238.0 * (S_ratio_eq - 1.0)
            dT_ecs3_K = dF_Wm2 / 1.23  # ~3K / 3.7 W/m^2
            solar_rows.append({
                "delta_G": dG,
                "gamma_sun": g_sun,
                "L0_over_Lpast_eq": L_ratio_eq,
                "P_orb_0_over_past": P_ratio,
                "S0_over_Spast_eq": S_ratio_eq,
                "Delta_F_Wm2_at_step": dF_Wm2,
                "Delta_T_blackbody_K": dT_bb_K,
                "Delta_T_ECS3_linear_K": dT_ecs3_K,
            })

    return {
        "linear_growth_S8": growth_rows,
        "growth_convergence_OGSM": growth_conv,
        "solar_paleoclimate_kepler": solar_rows,
    }


def main() -> None:
    results = {
        "part1_jbd": part1_jbd_transition(),
        "part2_hidden_def": part2_hidden_def_model(),
        "part3_screened_walls": part3_screened_and_walls(),
        "part3b_dhost_vainshtein": part3b_dhost_and_vainshtein(),
        "part4_dm_baryon": part4_dm_baryon(),
        "part5_growth_solar": part5_growth_and_solar(),
    }
    OUT_PATH.write_text(json.dumps(results, indent=2))
    print(f"Wrote {OUT_PATH}")

    # Concise stdout summary
    print("\n=== PART 1: JBD/Bergmann-Wagoner ===")
    for r in results["part1_jbd"]["ode_kination_results"]:
        print(f"  dG={r['delta_G']:.2f} om={r['omega']:7.1f} dur={r['duration_Myr']:.2f}Myr "
              f"dln_aE={r['Delta_ln_aE_ode']:.4f}(bnd {r['Delta_ln_aE_bound']:.4f}) "
              f"dln_aJ={r['Delta_ln_aJ_ode']:.4f}(bnd {r['Delta_ln_aJ_bound']:.4f}) "
              f"Hpk/H0={r['H_peak_over_H0']:.1f}")
    print(f"  omega=0 pure kination check: ln_aJ={results['part1_jbd']['omega0_cancellation_check_ln_aJ']:.2e}")
    print("  Heavy scalar bounds:", [(r["scale"], f"Vb/rhoc={r['Vb_over_rhoc_dG004']:.2e}", f"w/Mpl={r['max_well_width_over_Mpl_if_Vb_le_rhoc']:.2e}") for r in results["part1_jbd"]["heavy_scalar_eft_bound"]])

    print("\n=== PART 2: Hidden-Sector-Triggered DEF ===")
    for r in results["part2_hidden_def"]["benchmarks"]:
        print(f"  {r['model']:11s} phi_p={r['phi_p_over_Mpl']:.2e} dlnA={r['Delta_ln_A_mass_shift']:.2e} "
              f"dV(z10)={r['dV_min_over_rhoc_z10']:.3f} dV(z1100)={r['dV_min_over_rhoc_z1100']:.1e} "
              f"Gam*tT={r['Gamma_tT_min_damping']:.2f} Q_WD={r['Q_ratio_WD_n3_poly']:.3f} Q_RD={r['Q_ratio_RD_n32_poly']:.3f} Q_Ceph={r['Q_ratio_Cepheid_unif']:.4f}")
    print("  DEF ODE EGSM_b300:", results["part2_hidden_def"]["def_ode_egsm_b300"])
    for rr in results["part2_hidden_def"]["def_ode_sweep"]:
        print(f"    {rr['case']:18s}: Hglitch={rr['max_H_frac_glitch']:.4f} OmDR={rr['Omega_DR_today']:.4f} "
              f"a0^2_env={rr['alpha0_sq_late_envelope']:.2e} bPPN-1={rr['beta_PPN_minus1_env']:.2e} "
              f"gPPN-1={rr['gamma_PPN_minus1_env']:.2e}")

    print("\n=== PART 3: Screened / Domain Walls ===")
    for r in results["part3_screened_walls"]["chameleon_dichotomy"]:
        print(f"  Cham dG={r['delta_G']:.2f} {r['wd_model']:9s}: min2b2 chi/PhiMW={r['min_coupling_chi_over_PhiMW']:.0f} (Cassini x{r['min_coupling_cassini_violation_factor']:.0f}); "
              f"f(R) max_amp={r['fR_max_amp_factor']:.2f}x |fR0|={r['fR_abs_fR0_required']:.2e}; "
              f"MW-screened 2b2>={r['MW_screened_min_2b2']:.2f}, Sun-screened 2b2>={r['Sun_screened_min_2b2']:.2f}")
    for r in results["part3_screened_walls"]["symmetron_interior_bounds"]:
        if r["delta_G"] == 0.04:
            print(f"  Sym int dG=0.04 {r['medium']:18s}: M/Mpl<={r['M_over_Mpl_max_interior']:.2e}, lam_C<={r['lambda_C_max_m_interior']:.2e} m")
    for r in results["part3_screened_walls"]["symmetron_thinshell_bounds"]:
        print(f"  Sym TS dG={r['delta_G']:.2f} {r['object']:22s}: M_min={r['M_over_Mpl_min']:.2e}, rho*/rhoc<={r['rho_star_max_over_rhoc0_kappa1']:.2e}, lam(ISM)={r['lambda_C_kpc_if_rho_star_2e5rhoc']:.1f}kpc")
    for r in results["part3_screened_walls"]["bare_F_domain_wall_bounds"]:
        if r["w_Mpc"] == 5.0:
            print(f"  Wall dG={r['delta_G']:.2f} rb={r['r_b_Mpc']} w=5 om={r['omega']:7.1f}: Phi_w>={r['Phi_w_min']:.2e}, Vb/rhoc>={r['Vb_min_over_rhoc0']:.2e}, w(Vb<=rhoc)>={r['w_min_Mpc_if_Vb_le_rhoc0']:.1f}Mpc")

    print("\n=== PART 3b: DHOST (GW-safe alpha_H=-2*beta_1 & quartic Lane-Emden) ===")
    for r in results["part3b_dhost_vainshtein"]["gw_safe_alphaH_eq_minus2beta1"]:
        print(f"  GW-safe {r['benchmark']:12s}: pure_beta1_past={r['pure_beta1_past_if_M_const']:+.5f} (allowed={r['pure_beta1_allowed_by_stellar_existence']}), "
              f"pure_M dLGW/dLEM={r['pure_M_dLGW_over_dLEM_beyond_dT']:.4f}")
    print("  Y=0 check n=3  :", results["part3b_dhost_vainshtein"]["Y0_check_n3"])
    print("  Y=0 check n=3/2:", results["part3b_dhost_vainshtein"]["Y0_check_n15"])
    print(f"  d ln M_Ch / dY (Y=0) = {results['part3b_dhost_vainshtein']['dlnMch_dY_at_0']:.4f}")
    print(f"  [static Y only] max |dM_Ch/M_Ch| (helioseis) = {results['part3b_dhost_vainshtein']['static_Y_only_max_Mch_frac_shift_helioseis']:.5f}")
    for r in results["part3b_dhost_vainshtein"]["Y_past_requirements_fixed_GN"]:
        print(f"  Y_past ({r['case']:34s}): Y_past={r['Y_past_required_fixed_GN']:+.4f}, G_c/GN={r['G_eff_center_over_GN_at_Y_past']:.4f}, "
              f"cT_RD={r['cT_RD_over_GR_at_Y_past']:.4f}, L_sun_p/L0={r['Eddington_L_sun_past_over_0']:.4f}, "
              f"dF={r['Eddington_solar_dF_Wm2_fixed_a']:+.1f}W/m2, dM_7Msun={r['Eddington_dM_bol_7Msun_mag']:+.3f}")
    print("  1D Kramers+pp radiative star (fixed G_N):")
    for r in results["part3b_dhost_vainshtein"]["kramers_pp_radiative_star_dhost"]:
        print(f"    Y={r['Y']:+.4f}: L/L0={r['L_past_over_L0']:.5f} R/R0={r['R_past_over_R0']:.5f} dF={r['solar_dF_Wm2_fixed_a']:+6.1f}W/m2 min_den={r['min_hydro_denom']:.4f} max_nabla={r['max_nabla_rad_interior']:.3f}")
    print("  n=3 polytrope chameleon check:", [(r["case"], f"poly={r['n3_polytrope_exact_chi_over_Phi']:.4f}", f"x{r['ratio_poly_over_thinshell']:.2f}") for r in results["part3_screened_walls"]["polytrope_n3_chameleon_check"]])
    print("  Red-dwarf thermal memory in quartic DHOST (Y_past -> 0, fixed G_N):")
    for r in results["part3b_dhost_vainshtein"]["red_dwarf_thermal_memory_dhost"]["fixed_GN_benchmarks"]:
        print(f"    {r['case']:20s}: Y={r['Y_past']:+.4f} R_jump(nu=4)={r['frac_R_jump_nu4']*100:+6.2f}% (dGeq={r['equiv_univ_deltaG_RD_nu4']:+.4f}) | nu=6.31: {r['frac_R_jump_nu631']*100:+6.2f}% (dGeq={r['equiv_univ_deltaG_RD_nu631']:+.4f})")
    _wl_min = min(results["part3b_dhost_vainshtein"]["red_dwarf_thermal_memory_dhost"]["pure_SN_WL_combined_GN_Y_curve"], key=lambda x: x["frac_R_jump_nu4"])
    print(f"    Pure-SN WL min across all Y>-2/3: Y={_wl_min['Y_past']:+.3f} dG_N={_wl_min['delta_G_N']:+.4f} -> R_jump(nu=4)={_wl_min['frac_R_jump_nu4']*100:+.2f}% (dGeq={_wl_min['equiv_univ_deltaG_RD_nu4']:+.4f})")

    print("\n=== PART 4: DM-baryon (1907.03775) ===")
    print(f"  GW170817 |Q/R - 1| <= {results['part4_dm_baryon']['GW170817_max_abs_Q_over_R_minus1']:.1e}")
    for r in results["part4_dm_baryon"]["baryon_backreaction_conformal_branch"]:
        print(f"  {r['env']:22s}: backreaction(dG=0.04)={r['backreaction_ratio_for_dG004']:.2e}")

    print("\n=== PART 5: Growth/S8 and Solar/Paleoclimate ===")
    for r in results["part5_growth_solar"]["linear_growth_S8"]:
        print(f"  {r['model']:16s}: D0/LCDM={r['D0_over_LCDM']:.5f}, dS8={r['Delta_S8_from_0.83']:+.4f}")
    for r in results["part5_growth_solar"]["solar_paleoclimate_kepler"]:
        print(f"  dG={r['delta_G']:+.2f} g={r['gamma_sun']:.1f}: L0/Lp={r['L0_over_Lpast_eq']:.3f} P0/Pp={r['P_orb_0_over_past']:.3f} dF={r['Delta_F_Wm2_at_step']:+.1f}W/m2 dT_bb={r['Delta_T_blackbody_K']:+.1f}K dT_ECS3={r['Delta_T_ECS3_linear_K']:+.1f}K")


if __name__ == "__main__":
    main()

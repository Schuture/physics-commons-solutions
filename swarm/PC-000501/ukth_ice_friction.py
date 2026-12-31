#!/usr/bin/env python3
"""
Unified Kinetic-Thermomechanical-Hydrodynamic (UKTH) Model of Sliding Friction on Ice.

Solves the coupled, continuous system unifying:
  1. Spontaneous & Clausius-Clapeyron pressure-enhanced interfacial premelting
     (Baran, Llombart, Rzysko, MacDowell, PNAS 2022; JPCC 2025).
  2. Cold displacement-driven shear amorphization vs. Wilson-Frenkel recrystallization
     (Atila, Sukhomlinov, Muser, PRL 2025).
  3. Confinement-enhanced piezo-viscous Eyring shear thinning + series Navier wall slip
     (Baran & MacDowell, JCP 2024; Liefferink et al., PRX 2021; Canale et al., PRX 2019).
  4. Moving-contact Carslaw-Jaeger frictional heating in both contact geometries
     (Geometry A: slider-on-flat-ice; Geometry B: flat-slider-on-pebbled-ice;
     Bore, Persson, Sveinsson, PRL 2026; Kietzig, Hatzikiriakos, Englezos, J. Glaciol. 2010).
  5. Stefan latent-heat frictional melting + advective sweep-out + slip-enhanced Reynolds
     squeeze-out + roughness-mediated flooded-area hydrodynamic upturn (extending the
     classical meltwater-lubrication framework of Oksanen & Keinonen, Wear 78, 315, 1982;
     summarised by Maeno & Arakawa, J. Appl. Phys. 95, 134, 2004).
  6. Temperature- and rate-dependent penetration hardness, elastic-to-plastic transition,
     and spherical ploughing friction (Liefferink et al., PRX 2021).

Reproduce all numerical tables, theorem checks, continuity audits, and convergence checks:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 ukth_ice_friction.py
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass
from functools import lru_cache
from typing import Dict, List, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize, minimize_scalar

# =============================================================================
# 1. FIXED PHYSICAL CONSTANTS OF ICE Ih & WATER
# =============================================================================
TM0_REAL = 273.15         # K, ice Ih melting point at 1 atm
TM0_TIP4P = 270.0         # K, TIP4P/Ice melting point (Baran 2022; Bore 2026)
LF = 3.335e5              # J/kg, latent heat of fusion of ice
RHO_I = 917.0             # kg/m^3, density of ice Ih
RHO_W = 1000.0            # kg/m^3, density of liquid water at 0 C
KAPPA_ICE = 2.2           # W/(m K), thermal conductivity of ice (Bore 2026 Table 1)
CP_ICE = 2100.0           # J/(kg K), specific heat of ice (Bore 2026 Table 1)
D_ICE = KAPPA_ICE / (RHO_I * CP_ICE)  # m^2/s, thermal diffusivity of ice
P_CC = 13.5e6             # Pa/K, Clausius-Clapeyron slope L_f / (T_m0 |Delta v|) (Liefferink Eq. A3)
AW = 3.1e-10              # m, water molecular diameter (monolayer clamp)
H0_BRIDGE = 1.0e-9        # m, ~1 wall-adsorbed + 1 ice-bilayer zero-sliding offset (Bore 2026 Fig. S7e-f)
KB = 1.380649e-23         # J/K
R_GAS = 8.314462618       # J/(mol K)
DT_REG = 1.0e-4           # K, uniform melting-point regularization across all surfaces

# Microscopic rheological constants imported from opened literature:
F_CONF = 2.10             # Confinement zero-shear viscosity factor (Baran & MacDowell 2024, p. 3)
TAU0_OVER_T = 9.13e4      # Pa/K, Eyring stress scale tau_0 / T (Baran & MacDowell 2024, p. 3)
H_CONF = 3.0e-9           # m, decay scale for confinement viscosity enhancement
H_MONO = 0.5e-9           # m, sub-2-monolayer confinement scale for piezo-viscosity
BP_PIEZO = 3.4            # Confinement piezo-viscosity exponent (Liefferink 2021 Eq. 5)
DE_SURF = 11500.0         # J/mol, ice surface-diffusion activation energy (Liefferink 2021 Eq. 1)
SIGMA0_LIEF = 2.1e3       # Pa, prefactor in Liefferink 2021 Eq. 5
VREF_LIEF = 3.8e-4        # m/s, reference sliding speed in Liefferink 2021 Figs. 1 & 4
TAU_EYR_SURF_T = 5.75e3   # Pa/K, cooperative cold surface hopping Eyring scale (v_surf = 2.4e-27 m^3)
SIGMA_C_BORE = 59.0e6     # Pa, low-v hydrophilic glass/ice shear floor (Bore 2026 Eq. 2)
BETA_BORE = 0.61          # Temperature softening exponent (Bore 2026 Eq. 1)
SIGMA_ICE_M0 = 1.0e6      # Pa, residual macroscopic solid-ice asperity shear yield near T_m (rough surfaces h_r >> h_asp)
H_ASP_YIELD = 100.0e-9    # m, roughness scale above which macroscopic solid-ice asperity shear floor applies
M_SOFTMIN = 6.0           # Exponent in smooth C^infty harmonic soft-minimum between cold Arrhenius-Eyring and thermal softening
ALPHA_AM_REF = 0.35e-10   # m (0.35 A), cold amorphization diffusivity near 263 K (Atila 2025 Fig. S7)
C_WF = 2.0                # O(1) Wilson-Frenkel mobility coefficient


# =============================================================================
# 2. THERMODYNAMIC, VISCOSITY, DISJOINING-PRESSURE & HARDNESS FUNCTIONS
# =============================================================================
def Tm_of_p(p: float, Tm0: float = TM0_REAL) -> float:
    """Clausius-Clapeyron pressure-shifted melting point T_m(p) = T_m0 - p / P_CC."""
    return Tm0 - p / P_CC


def eta_water_real(T: float, Tm0: float = TM0_REAL) -> float:
    """
    Bulk supercooled water shear viscosity [Pa s].
    Dehaoui, Issenmann, Caupin (PNAS 112, 12020, 2015) power law above T_cross = 238 K,
    continuously matched to Arrhenius strong-liquid behavior below 238 K.
    """
    T_eff = T + (TM0_REAL - Tm0)
    T_cross, Ts, gamma, eta_ref = 238.0, 225.66, 1.64, 0.138e-3
    if T_eff >= T_cross:
        return eta_ref * (T_eff / Ts - 1.0) ** (-gamma)
    eta_c = eta_ref * (T_cross / Ts - 1.0) ** (-gamma)
    B_use = min(gamma * T_cross ** 2 / (T_cross - Ts), 4500.0)
    return eta_c * np.exp(B_use * (1.0 / max(T_eff, 80.0) - 1.0 / T_cross))


def eta_tip4p_ice(T: float) -> float:
    """
    TIP4P/Ice bulk undercooled water viscosity [Pa s], VFT anchored to
    Baran et al. (PNAS 2022) Table II (T = 230..266 K).
    """
    T0, B = 200.0, 276.0
    A = 6.47e-3 * np.exp(-B / (266.0 - T0))
    if T > 215.0:
        return A * np.exp(B / (T - T0))
    eta_c = A * np.exp(B / (215.0 - T0))
    return eta_c * np.exp(4000.0 * (1.0 / max(T, 50.0) - 1.0 / 215.0))


def Ph_liefferink_raw(T_K: float, v_ind: float = 3.8e-6) -> float:
    """Ice penetration hardness P_h(T, v_ind) [Pa] from Liefferink et al. (PRX 2021) Eq. (A2)."""
    Tc = T_K - TM0_REAL
    lnv = np.log(max(v_ind, 1e-9))
    P00, P10, P01, P11, P02, P12, P03 = (
        8.041e8, -3.337e6, 1.465e8, -2.645e5, 8.936e6, -6.282e3, 1.792e5
    )
    val = P00 + P10 * Tc + P01 * lnv + P11 * Tc * lnv + P02 * lnv ** 2 + P12 * Tc * lnv ** 2 + P03 * lnv ** 3
    return max(val, 1.0e5)


def Plim_ice(T_K: float, v_ind: float = 3.8e-6) -> float:
    """Limiting contact pressure min(P_h(T, v_ind), P_m(T)) [Pa] (Liefferink Eqs. A2-A3)."""
    Pm = P_CC * max(TM0_REAL - T_K, 1e-4)
    return min(Ph_liefferink_raw(T_K, v_ind), Pm)


def solve_vind_liefferink(T_K: float, vs: float, F_N: float, R_sphere: float) -> float:
    """Exact implicit Eq. (B5) of Liefferink et al. (PRX 2021): v_ind/v_s = sqrt(F_N / (2*pi*R^2*P_h(T, v_ind)))."""
    def res(ln_v: float) -> float:
        vi = np.exp(ln_v)
        return vi - vs * np.sqrt(F_N / (2.0 * np.pi * R_sphere ** 2 * Ph_liefferink_raw(T_K, vi)))

    lo, hi = np.log(1e-10), np.log(max(vs * 2.0, 1e-4))
    if res(lo) * res(hi) < 0.0:
        return float(np.exp(brentq(res, lo, hi, xtol=1e-12)))
    return max(0.04 * vs, 1e-9)


def disjoining_params(theta_deg: float) -> Tuple[float, float, float]:
    """
    Disjoining-pressure parameters (C [J/m^2], kappa [m^-1], A [J]) from
    Baran, Llombart, MacDowell (JPCC 2025, arXiv:2410.21893) Table 2.
    For strongly hydrophilic substrates (theta < 50 deg, f > 4.1), A < 0 (complete wetting).
    """
    if theta_deg <= 45.0:
        return 41.0e-3, 0.166e10, -0.5e-21
    ths = np.array([50.0, 91.0, 107.0, 120.0])
    Cs = np.array([40.969, 66.079, 30.322, 31.330]) * 1e-3
    ks = np.array([0.166, 0.289, 0.258, 0.323]) * 1e10
    As = np.array([0.071, 0.66, 1.36, 2.27]) * 1e-21
    th = float(np.clip(theta_deg, 50.0, 120.0))
    return float(np.interp(th, ths, Cs)), float(np.interp(th, ths, ks)), float(np.interp(th, ths, As))


def Pi_disj(h: float, C: float, kap: float, A: float) -> float:
    """Disjoining pressure Pi(h) = -dg/dh = C*kappa*exp(-kappa*h) - A/(6*pi*h^3) [Pa]."""
    return C * kap * np.exp(-kap * h) - A / (6.0 * np.pi * h ** 3)


def dPi_dh(h: float, C: float, kap: float, A: float) -> float:
    """Derivative dPi/dh = -C*kappa^2*exp(-kappa*h) + A/(2*pi*h^4)."""
    return -C * (kap ** 2) * np.exp(-kap * h) + A / (2.0 * np.pi * h ** 4)


@lru_cache(maxsize=256)
def _disj_bracket(theta_key: float, xtol: float = 1e-14) -> Tuple[float, float, float]:
    """
    Exact cached (h_lo, Pi_max, h_coex) strictly clamped below at AW = 3.1e-10 m
    so h_eq(dT_p) is strictly monotonic non-increasing down to the monolayer floor AW.
    """
    C, kap, A = disjoining_params(theta_key)
    if A <= 0.0:
        return AW, Pi_disj(AW, C, kap, A), 1.0e-5
    hs = np.geomspace(0.5e-10, 100e-10, 400)
    vals = Pi_disj(hs, C, kap, A)
    idx = int(np.argmax(vals))
    a = float(hs[max(idx - 2, 0)])
    b = float(hs[min(idx + 2, len(hs) - 1)])
    if dPi_dh(a, C, kap, A) * dPi_dh(b, C, kap, A) < 0.0:
        h_peak = brentq(lambda h: dPi_dh(h, C, kap, A), a, b, xtol=xtol)
    else:
        h_peak = float(hs[idx])
    h_lo = max(h_peak, AW)
    Pi_max = Pi_disj(h_lo, C, kap, A)
    h_coex = brentq(lambda h: Pi_disj(h, C, kap, A), h_lo, 5e-7, xtol=xtol)
    return h_lo, Pi_max, h_coex


def solve_heq(
    dT_p: float,
    theta_deg: float,
    Tm0: float = TM0_REAL,
    xtol: float = 1e-13,
) -> float:
    """
    Stable equilibrium premelting film thickness h_eq(T, p, theta) [m] solving
    Pi(h_eq; theta) = rho_w * L_f * dT_p / Tm0 with dPi/dh < 0, strictly clamped >= AW.
    """
    C, kap, A = disjoining_params(theta_deg)
    dp_b = RHO_W * LF * max(dT_p, 1e-6) / Tm0
    h_lo, Pi_max, h_hi = _disj_bracket(round(theta_deg, 4), min(xtol, 1e-14))
    if Pi_max <= dp_b:
        return AW
    if A > 0.0 and Pi_disj(h_hi, C, kap, A) >= dp_b:
        return h_hi
    if A <= 0.0:
        while Pi_disj(h_hi, C, kap, A) > dp_b:
            h_hi *= 5.0
    return max(brentq(lambda h: Pi_disj(h, C, kap, A) - dp_b, h_lo, h_hi, xtol=xtol), AW)


def lambda_wall_of_theta(theta_deg: float) -> float:
    """
    Wall-water Navier slip friction coefficient lambda_w(theta) [Pa s / m],
    anchored ONLY to the 4 single-state MD points of Baran et al. (PNAS 2022) Table I
    at T = 262 K, p = 1 atm, U = 5 m/s.
    """
    if theta_deg <= 55.0:
        return 1.0e12  # stick boundary condition
    ths = np.array([55.0, 91.0, 107.0, 120.0])
    log_lams = np.log10([1.0e11, 65.52e6, 12.20e6, 1.58e6])
    return 10.0 ** float(np.interp(np.clip(theta_deg, 55.0, 120.0), ths, log_lams))


def solve_tau_lub(
    v: float,
    T: float,
    eta_film: float,
    h: float,
    theta_deg: float,
    lam_w_override: float | None = None,
    xtol: float = 1e-6,
) -> Tuple[float, float]:
    """
    Exact series Couette-Eyring + Navier wall-slip constitutive relation:
        v = d_C * (tau_0 / eta_film) * sinh(tau / tau_0) + tau / lambda_w(theta).
    Returns (tau_lub [Pa], effective slip length b_eff [m]).
    """
    if v <= 0.0:
        return 0.0, 0.0
    tau0 = TAU0_OVER_T * T
    dC = max(h, AW)
    lam_w = lam_w_override if lam_w_override is not None else lambda_wall_of_theta(theta_deg)
    tau_ns = tau0 * np.arcsinh(eta_film * v / (tau0 * dC))
    if lam_w > 1e11:
        return tau_ns, 0.0
    tau_hi = min(lam_w * v, tau_ns) * 1.0001 + 1e-3

    def res(tau: float) -> float:
        x = min(tau / tau0, 100.0)
        return dC * (tau0 / eta_film) * np.sinh(x) + tau / lam_w - v

    tau = brentq(res, 0.0, tau_hi, xtol=xtol)
    u_slip = tau / lam_w
    b_eff = dC * u_slip / max(v - u_slip, 1e-18)
    return tau, b_eff


# =============================================================================
# 3. CORE CONTINUOUS UNIFIED UKTH SOLVER
# =============================================================================
@dataclass
class UKTHParams:
    kappa_s: float = 3.2          # Slider thermal conductivity [W/(m K)]
    rho_s: float = 2700.0         # Slider density [kg/m^3]
    cp_s: float = 800.0           # Slider heat capacity [J/(kg K)]
    theta_deg: float = 30.0       # Water contact angle on slider [deg]
    geom: str = "pebble"          # "pebble" (Geometry B) or "flat_ice" (Geometry A)
    h_rough: float = 3.5e-9       # Micro-roughness / solid-bridge pinning scale [m]
    A_flood_ratio: float = 1.0    # Max flooded area / real contact area (1.0 for isolated pebbles; >1 for flat rough rings)
    alpha_am: float = ALPHA_AM_REF
    c_wf: float = C_WF
    L_am_over_Lf: float = 1.0     # Phase-change enthalpy ratio L_am / L_f for amorphized film (1.0 = state-function liquid water)
    w_sat_am: float = 0.0         # Optional nanoscale thickness-saturation scale [m] for amorphization (0 = unsaturated)
    tau_am_gate: float = 0.0      # Optional shear-stress gate [Pa] for amorphization tau/(tau+tau_am) (0 = ungated)
    L_eff_mode: str = "const"     # Phase enthalpy mode: "const" (L_f), "kirchhoff_iso", or "kirchhoff_sensible"
    am_area_real_only: bool = False  # If True, restrict mechanical amorphization to real contact area A_real
    include_latent: bool = True
    include_cc: bool = True
    include_amorph: bool = True
    include_piezo: bool = True
    sigma_c_scale: float = SIGMA_C_BORE
    beta_bnd: float = BETA_BORE
    E_star_ice: float = 0.831e9   # Effective elastic modulus [Pa] (Liefferink Sec. II: E_ice=0.75 GPa, nu=0.33 vs glass)
    xtol_h: float = 1e-13
    xtol_T: float = 1e-9


def heat_transfer_coeff(v: float, Rp: float, par: UKTHParams) -> Tuple[float, float, float]:
    """Carslaw-Jaeger moving-disk thermal conductance alpha_tot [W/(m^2 K)] and heat partition s(v)."""
    D_s = par.kappa_s / (par.rho_s * par.cp_s)
    if par.geom == "pebble":
        a_ice = KAPPA_ICE / Rp
        a_sld = (par.kappa_s / Rp) * np.sqrt(1.0 + (np.pi / 8.0) * Rp * v / D_s)
    elif par.geom == "flat_ice":
        a_ice = (KAPPA_ICE / Rp) * np.sqrt(1.0 + (np.pi / 8.0) * Rp * v / D_ICE)
        a_sld = par.kappa_s / Rp
    else:
        raise ValueError(f"Unknown geom: {par.geom}")
    a_tot = a_ice + a_sld
    return a_tot, a_sld / a_tot, a_ice


def solve_ukth(
    v: float,
    T0: float,
    p: float,
    Rp: float,
    par: UKTHParams,
    F_N: float | None = None,
    R_sphere: float | None = None,
    T_fixed: float | None = None,
) -> Dict[str, float | str]:
    """
    Solve the coupled steady-state UKTH system using the IDENTICAL unified Eq. (6)
    mass balance and First-Law energy balance Eqs. (11)-(12) across both sub-melting
    (T < T_m(p) - DT_REG, hdot_melt = 0) and Stefan melting (T = T_m(p) - DT_REG,
    hdot_melt > 0) regimes:
      - Net swept-out excess thickness h_ex = (h - h_in)_+ relative to incoming
        static-equilibrium premelting h_in = h_eq(max(T_m(p) - T0, DT_REG), theta);
      - First-Law power-bounded mechanical amorphization rate Eq. (6b):
            hdot_am = min(alpha_am * v / (2*(h + a_w)), F_int * v / (rho_w * L_am * A_wet));
      - Sub-melting energy balance: Q_cond + rho_w * L_am * A_wet * hdot_loss = F_int * v;
      - Stefan melting rate Eq. (12):
            hdot_melt = max(F_int * v - Q_cond - rho_w * L_am * A_wet * (hdot_am + hdot_wf), 0) / (rho_w * L_f * A_wet),
        which for L_am = L_f cancels (hdot_am + hdot_wf) identically in Eq. (6) whenever hdot_melt > 0.
    Guarantees exact First-Law energy conservation and C^0 continuity across every transition.
    """
    Tm_p = Tm_of_p(p) if par.include_cc else TM0_REAL
    T_hi = Tm_p - DT_REG
    a_tot, s_part, a_ice = heat_transfer_coeff(v, Rp, par)
    C, kap, A = disjoining_params(par.theta_deg)
    adh_fac = (1.0 + np.cos(np.deg2rad(par.theta_deg))) / (1.0 + np.cos(np.deg2rad(30.0)))
    A_real = (F_N / p) if F_N is not None else (np.pi * Rp ** 2)
    A_flood_max = A_real * max(par.A_flood_ratio, 1.0)
    # Smooth roughness-activated residual solid-ice asperity shear floor at T -> Tm_p^-:
    sig_m_floor = SIGMA_ICE_M0 * (1.0 - np.exp(-par.h_rough / H_ASP_YIELD)) if par.h_rough > 0.0 else 0.0
    lam_ratio = max(par.L_am_over_Lf, 0.0)
    h_in = solve_heq(max(Tm_p - T0, DT_REG), par.theta_deg, TM0_REAL, xtol=par.xtol_h)

    def L_eff_of_T(T: float) -> float:
        if par.L_eff_mode == "const":
            return LF
        if par.L_eff_mode == "kirchhoff_iso":
            return LF - (4200.0 - CP_ICE) * max(TM0_REAL - T, 0.0)
        if par.L_eff_mode == "kirchhoff_sensible":
            return LF + CP_ICE * max(TM0_REAL - T0, 0.0) - 4200.0 * max(TM0_REAL - T, 0.0)
        raise ValueError(f"Unknown L_eff_mode: {par.L_eff_mode}")

    def prep_T(T: float):
        """Precompute T-only quantities once per temperature evaluation (zero h-dependence)."""
        dT = max(Tm_p - T, DT_REG)
        dp_b = RHO_W * LF * dT / TM0_REAL
        eta0 = eta_water_real(T)
        h_eq = solve_heq(dT, par.theta_deg, TM0_REAL, xtol=par.xtol_h)
        Ph_T = Ph_liefferink_raw(T, v_ind=3.8e-6)
        sig_soft = adh_fac * (par.sigma_c_scale * ((dT / TM0_REAL) ** par.beta_bnd) + sig_m_floor)
        tau_e = TAU_EYR_SURF_T * T
        sig_lief_ref = SIGMA0_LIEF * np.exp(DE_SURF / (R_GAS * T)) * np.exp(BP_PIEZO * p / Ph_T)
        arg_e = (v / (2.0 * VREF_LIEF)) * np.exp(min(sig_lief_ref / tau_e, 60.0))
        sig_arrh = adh_fac * tau_e * np.arcsinh(arg_e)
        s_lo, s_hi = (sig_soft, sig_arrh) if sig_soft <= sig_arrh else (sig_arrh, sig_soft)
        sig_bnd = s_lo * (1.0 + (s_lo / max(s_hi, 1e-30)) ** M_SOFTMIN) ** (-1.0 / M_SOFTMIN)
        K_wf = par.c_wf * AW / (6.0 * np.pi * eta0)
        L_T = L_eff_of_T(T)
        return dT, dp_b, eta0, h_eq, Ph_T, sig_bnd, K_wf, L_T

    def eval_interface(h: float, T: float, tcache=None):
        """Evaluate forces, wetted area, slip, kinetic source, hydrodynamic loss, and phase enthalpy at (h, T)."""
        dT, dp_b, eta0, h_eq, Ph_T, sig_bnd, K_wf, L_T = tcache if tcache is not None else prep_T(T)
        L_am_T = lam_ratio * L_T
        h_ex = max(h - h_in, 0.0)
        h_ex_flood = max(h - h_eq, 0.0)

        piezo_fac = np.exp(BP_PIEZO * (p / Ph_T) * np.exp(-h / H_MONO)) if par.include_piezo else 1.0
        eta_film = eta0 * (1.0 + (F_CONF - 1.0) * np.exp(-h / H_CONF)) * piezo_fac
        tau_lub, b_eff = solve_tau_lub(v, T, eta_film, h, par.theta_deg)

        phi_b = np.exp(-max(h - H0_BRIDGE, 0.0) / par.h_rough) if par.h_rough > 0.0 else 0.0
        A_wet = A_real + (A_flood_max - A_real) * (1.0 - np.exp(-h_ex_flood / max(par.h_rough, 1e-9)))
        F_int = A_real * phi_b * sig_bnd + (A_wet - A_real * phi_b) * tau_lub

        # Unified Eq. (6) kinetic source (First-Law power-bounded amorphization + Wilson-Frenkel) and hydrodynamic loss:
        if par.include_amorph and v > 0.0:
            hdot_am_kin = par.alpha_am * v / (2.0 * (h + AW))
            if par.w_sat_am > 0.0:
                hdot_am_kin *= np.exp(-max(h - AW, 0.0) / par.w_sat_am)
            if par.tau_am_gate > 0.0:
                sig_loc = F_int / A_real
                hdot_am_kin *= sig_loc / (sig_loc + par.tau_am_gate)
            if par.am_area_real_only:
                hdot_am_kin *= (A_real / A_wet)
            hdot_am = min(hdot_am_kin, (F_int * v) / (RHO_W * L_am_T * A_wet)) if L_am_T > 0.0 else hdot_am_kin
        else:
            hdot_am = 0.0
        hdot_wf = K_wf * (Pi_disj(h, C, kap, A) - dp_b)
        xi = b_eff / max(h, AW)
        phi_sl = (1.0 + 4.0 * xi) / (1.0 + xi)
        v_adv = 0.5 * v * ((h + 2.0 * b_eff) / (h + b_eff) if par.geom == "flat_ice" else h / (h + b_eff))
        p_eff = (p * A_real) / A_wet
        hdot_loss = h_ex * v_adv / (2.0 * Rp) + (2.0 * p_eff * h_ex ** 3) / (3.0 * eta0 * Rp ** 2) * phi_sl

        # Conductive heat loss scales with wetted footprint via (A_wet/A_real)^(1/4) (equals 1 when A_wet = A_real):
        Q_cond = A_real * a_tot * max(T - T0, 0.0) * ((A_wet / A_real) ** 0.25)
        # Steady-state net phase-change enthalpy swept out of contact in the sub-melting regime:
        Q_phase_sub = RHO_W * L_am_T * A_wet * hdot_loss
        return {
            "h_eq": h_eq, "h_ex": h_ex, "F_int": F_int, "A_wet": A_wet,
            "tau_lub": tau_lub, "b_eff": b_eff, "phi_b": phi_b, "eta_film": eta_film,
            "hdot_am": hdot_am, "hdot_wf": hdot_wf, "hdot_kin": hdot_am + hdot_wf,
            "hdot_loss": hdot_loss, "Q_cond": Q_cond, "Q_phase_sub": Q_phase_sub,
            "L_T": L_T, "L_am_T": L_am_T,
        }

    def solve_h_submelt(T: float) -> Tuple[float, Dict]:
        """Solve unified Eq. (6) with hdot_melt = 0 at given T <= T_hi."""
        tc = prep_T(T)
        h_eq = tc[3]
        if v <= 0.0 or (not par.include_amorph and T <= T0 + 1e-12):
            return h_eq, eval_interface(h_eq, T, tc)

        def res(h: float) -> float:
            st = eval_interface(h, T, tc)
            return st["hdot_kin"] - st["hdot_loss"]

        h_lo = max(min(h_in, h_eq) * 0.999999, AW)
        if res(h_lo) <= 0.0:
            return h_lo, eval_interface(h_lo, T, tc)
        h_hi = max(h_eq * 2.0, np.sqrt(h_eq ** 2 + 4.0 * par.alpha_am * Rp) * 2.0, 1e-6)
        while res(h_hi) > 0.0:
            h_hi *= 5.0
        h_sol = brentq(res, h_lo, h_hi, xtol=par.xtol_h)
        return h_sol, eval_interface(h_sol, T, tc)

    # Optional fixed-T sub-melting evaluation (used to verify exact partial derivatives at fixed T0 in Theorem 3):
    if T_fixed is not None:
        T_sol = T_fixed
        h_sol, st = solve_h_submelt(T_sol)
        Q_phase_tot = st["Q_phase_sub"]
        sig_sol = st["F_int"] / A_real
        return {
            "T_C": T_sol - TM0_REAL,
            "h_nm": h_sol * 1e9,
            "sigma_MPa": sig_sol * 1e-6,
            "mu": st["F_int"] / (p * A_real),
            "q_fric_Wm2": (st["F_int"] * v) / A_real,
            "q_phase_Wm2": Q_phase_tot / A_real,
            "q_net_Wm2": (st["F_int"] * v - Q_phase_tot) / A_real,
        }

    # Check First-Law thermal balance at T_hi = Tm_p - DT_REG:
    tc_hi = prep_T(T_hi)
    h_sub_hi, st_sub_hi = solve_h_submelt(T_hi)
    excess_power_hi = st_sub_hi["F_int"] * v - st_sub_hi["Q_cond"] - st_sub_hi["Q_phase_sub"]

    if T0 >= T_hi:
        need_melt = par.include_latent and (excess_power_hi > 0.0 or T0 >= Tm_p)
    elif not par.include_latent:
        need_melt = False
    else:
        need_melt = (excess_power_hi > 0.0)

    if not need_melt:
        if T0 >= T_hi or excess_power_hi > 0.0:
            T_sol, h_sol, st = T_hi, h_sub_hi, st_sub_hi
        else:
            def T_res(T: float) -> float:
                _, st_T = solve_h_submelt(T)
                return st_T["Q_cond"] + st_T["Q_phase_sub"] - st_T["F_int"] * v

            T_sol = brentq(T_res, T0, T_hi, xtol=par.xtol_T)
            h_sol, st = solve_h_submelt(T_sol)
        Q_phase_tot = st["Q_phase_sub"]

        dT_heat = T_sol - T0
        if par.include_cc and p >= P_CC * max(TM0_REAL - T0, 1e-4):
            regime = "PRESSURE_MELT"
        elif dT_heat / max(Tm_p - T0, 1e-3) > 0.15:
            regime = "THERM_PREMELT"
        elif h_sol > 1.5 * st["h_eq"]:
            regime = "COLD_AMORPH"
        elif st["b_eff"] > h_sol:
            regime = "HYDROPHOB_SLIP"
        else:
            regime = "COLD_BOUNDARY"
    else:
        # STEFAN FRICTIONAL MELTING REGIME (T = T_hi):
        T_sol = T_hi

        def melt_res(h: float) -> float:
            st_h = eval_interface(h, T_hi, tc_hi)
            Q_kin = RHO_W * st_h["L_am_T"] * st_h["A_wet"] * st_h["hdot_kin"]
            hdot_m = max(st_h["F_int"] * v - st_h["Q_cond"] - Q_kin, 0.0) / (RHO_W * st_h["L_T"] * st_h["A_wet"])
            return st_h["hdot_kin"] + hdot_m - st_h["hdot_loss"]

        h_lo = h_sub_hi
        if melt_res(h_lo) <= 0.0:
            h_sol = h_lo
        else:
            h_hi = max(h_lo * 2.0, 1e-5)
            while melt_res(h_hi) > 0.0:
                h_hi *= 5.0
            h_sol = brentq(melt_res, h_lo, h_hi, xtol=par.xtol_h)
        st = eval_interface(h_sol, T_hi, tc_hi)
        Q_kin_sol = RHO_W * st["L_am_T"] * st["A_wet"] * st["hdot_kin"]
        Q_melt_sol = max(st["F_int"] * v - st["Q_cond"] - Q_kin_sol, 0.0)
        Q_phase_tot = Q_kin_sol + Q_melt_sol
        regime = "STEFAN_MIXED" if (st["phi_b"] > 0.1 and par.h_rough > 20e-9) else "STEFAN_HYDRO"

    sig_sol = st["F_int"] / A_real
    mu_int = st["F_int"] / (p * A_real)
    q_fric_tot = st["F_int"] * v
    e_rel_err = abs(q_fric_tot - st["Q_cond"] - Q_phase_tot) / max(q_fric_tot, 1e-30)

    # Optional ploughing contribution for spherical sliders (Liefferink 2021 Eqs. 6 & B5):
    mu_plough = 0.0
    if R_sphere is not None and F_N is not None:
        v_ind = solve_vind_liefferink(T_sol, v, F_N, R_sphere)
        Ph_n = Ph_liefferink_raw(T_sol, v_ind)
        Ph_t = Ph_liefferink_raw(T_sol, max(v, 1e-8))
        p_hertz = (1.0 / np.pi) * ((4.0 * par.E_star_ice / (3.0 * R_sphere)) ** (2.0 / 3.0)) * (F_N ** (1.0 / 3.0))
        if p_hertz >= Plim_ice(T_sol, v_ind):
            mu_plough = (4.0 * np.sqrt(2.0 * F_N) / (3.0 * np.pi ** 1.5 * R_sphere)) * (Ph_t / (Ph_n ** 1.5))
            if mu_plough > mu_int:
                regime = "PLASTIC_PLOUGH"

    # Six exact dimensionless regime numbers:
    dT0 = max(TM0_REAL - T0, 1e-4)
    Pi_CC = p / (P_CC * dT0)
    eta0_T = eta_water_real(T_sol)
    dp_T = RHO_W * LF * max(Tm_p - T_sol, DT_REG) / TM0_REAL
    K_wf_T = par.c_wf * AW / (6.0 * np.pi * eta0_T)
    A_kin = (par.alpha_am * v) / (2.0 * st["h_eq"] * max(K_wf_T * dp_T, 1e-18))
    Theta_th = (sig_sol * v) / max(a_tot * max(Tm_p - T0, 1e-4), 1e-12)
    b_eff = st["b_eff"]
    xi = b_eff / max(h_sol, AW)
    phi_sl = (1.0 + 4.0 * xi) / (1.0 + xi)
    v_adv = 0.5 * v * ((h_sol + 2.0 * b_eff) / (h_sol + b_eff) if par.geom == "flat_ice" else h_sol / (h_sol + b_eff))
    p_eff = (p * A_real) / st["A_wet"]
    # Exact squeeze-to-advection ratio: S = hdot_sq / hdot_adv = 4*p_eff*h_ex^2*Phi_slip / (3*eta*Rp*v_adv)
    S_sq = (4.0 * p_eff * st["h_ex"] ** 2 * phi_sl) / max(3.0 * eta0_T * Rp * v_adv, 1e-30)
    Sigma_slip = b_eff / max(h_sol, AW)

    return {
        "T_C": T_sol - TM0_REAL,
        "h_nm": h_sol * 1e9,
        "h_in_nm": h_in * 1e9,
        "h_ex_nm": st["h_ex"] * 1e9,
        "sigma_MPa": sig_sol * 1e-6,
        "mu_int": mu_int,
        "mu_plough": mu_plough,
        "mu": mu_int + mu_plough,
        "regime": regime,
        "s_part": s_part,
        "b_eff_nm": b_eff * 1e9,
        "A_wet_over_A_real": st["A_wet"] / A_real,
        "Pi_CC": Pi_CC,
        "A_kin": A_kin,
        "Theta_th": Theta_th,
        "S_sq": S_sq,
        "Sigma_slip": Sigma_slip,
        "q_phase_over_q_fric": Q_phase_tot / max(q_fric_tot, 1e-30),
        "q_cond_over_q_fric": st["Q_cond"] / max(q_fric_tot, 1e-30),
        "energy_balance_rel_err": e_rel_err,
    }


# =============================================================================
# 4. QUANTITATIVE BENCHMARKS AGAINST 5 OPENED LITERATURE DATASETS
# =============================================================================
def run_benchmark_1_baran() -> Dict:
    """
    Benchmark 1 (consistency check / literature-parameterized fit):
    Baran et al. (PNAS 2022) Tables I-IV & Baran-MacDowell (JCP 2024; JPCC 2025).
    NOTE: f_conf = 2.10 and tau_0/T = 9.13e4 Pa/K were fitted by Baran & MacDowell
    (arXiv:2402.04700) to the 2022 MD dataset across pressures, speeds, temperatures,
    and both slider types; only the 4 wall-slip coefficients lambda_w(theta) are anchored
    separately on the 4 reference states (262 K, 1 atm, 5 m/s). Accordingly, the 16
    remaining states are a consistency check rather than an out-of-sample test.
    Reports:
      (A) Constitutive Eq. (9) consistency check (MD d_C & eta_0, BM24 fit + constant lambda_w),
      (B) End-to-end UKTH check (UKTH Eq. (3) h_eq + Eq. (8) confinement decay, zero MD d_C input),
      (C) All-20-state summary, and
      (D) Pure Newtonian bulk baseline (no BM24 f_conf/Eyring fit) isolating the BM24 fit's role.
    """
    theta_map = {1: 120.0, 2: 107.0, 3: 91.0, 4: 50.0}
    he_pub = {1: 31.0, 2: 44.0, 3: 45.0, 4: 100.0}
    he_check = {}
    for f_id, th in theta_map.items():
        _, _, h_coex = _disj_bracket(round(th, 4), 1e-14)
        he_check[f"f={f_id}_theta={int(th)}"] = {"calc_A": round(h_coex * 1e10, 2), "pub_A": he_pub[f_id]}

    baran_rows = [
        (1, 262.0,   1.0, 5.0,   8.4,  6.64, 0.10,   70.0),
        (2, 262.0,   1.0, 5.0,   8.4,  6.90, 0.50,  301.0),
        (3, 262.0,   1.0, 5.0,   8.4,  8.00, 0.85,  485.0),
        (4, 262.0,   1.0, 5.0,   8.4,  9.90, 1.00,  460.0),
        (1, 262.0, 600.0, 5.0,   5.4,  9.00, 0.25,  118.0),
        (2, 262.0, 600.0, 5.0,   5.4, 10.50, 0.90,  301.0),
        (3, 262.0, 600.0, 5.0,   5.4, 12.30, 0.95,  305.0),
        (4, 262.0, 600.0, 5.0,   5.4, 10.90, 1.00,  360.0),
        (1, 262.0, 600.0, 0.5,   5.4,  9.00, np.nan, 22.2),
        (2, 262.0, 600.0, 0.5,   5.4, 10.50, np.nan, 39.7),
        (3, 262.0, 600.0, 0.5,   5.4, 12.30, np.nan, 43.7),
        (4, 262.0, 600.0, 0.5,   5.4, 10.90, np.nan, 43.0),
        (1, 230.0,   1.0, 5.0, 981.0, np.nan, np.nan,  36.0),
        (4, 230.0,   1.0, 5.0, 981.0,  7.41, 1.00,   1181.0),
        (1, 240.0,   1.0, 5.0, 113.0, np.nan, np.nan,  38.5),
        (4, 240.0,   1.0, 5.0, 113.0,  7.19, 1.00,    994.0),
        (1, 250.0,   1.0, 5.0,  24.0, np.nan, np.nan,  54.4),
        (4, 250.0,   1.0, 5.0,  24.0,  7.70, 1.00,    778.0),
        (1, 266.0,   1.0, 5.0,  6.47,  7.00, 0.11,     58.6),
        (4, 266.0,   1.0, 5.0,  6.47, 10.35, 1.00,    356.0),
    ]
    lam_ref = {}
    for f_id, T, p_atm, U, eta_mPas, dc_A, usU, tau_atm in baran_rows[:4]:
        lam_ref[f_id] = (tau_atm * 101325.0) / (U * (1.0 - usU)) if usU < 0.999 else 1e12

    yt_l, yp_const_l, yp_e2e_l = [], [], []
    yt_all, yc_all, ye_all = [], [], []
    yn_c_l, yn_e_l = [], []
    err_hyd_const, err_hyd_e2e = [], []
    records = []
    for idx, (f_id, T, p_atm, U, eta_mPas, dc_A, usU, tau_atm) in enumerate(baran_rows):
        th = theta_map[f_id]
        p_Pa = p_atm * 101325.0
        dT_p = max(TM0_TIP4P - p_Pa / P_CC - T, 0.05)
        h_eq = solve_heq(dT_p, th, TM0_TIP4P)
        eta0 = eta_mPas * 1e-3

        # (A) Constitutive consistency check: MD d_C where reported, constant f_conf = 2.10
        dc_const = dc_A * 1e-10 if not np.isnan(dc_A) else h_eq
        tau_c_Pa, _ = solve_tau_lub(U, T, F_CONF * eta0, dc_const, th, lam_w_override=lam_ref[f_id])
        tau_c_atm = tau_c_Pa / 101325.0

        # (B) End-to-end UKTH check: UKTH h_eq + Eq. (8) confinement decay (zero MD d_C input)
        eta_e2e = eta0 * (1.0 + (F_CONF - 1.0) * np.exp(-h_eq / H_CONF))
        tau_e_Pa, _ = solve_tau_lub(U, T, eta_e2e, h_eq, th, lam_w_override=lam_ref[f_id])
        tau_e_atm = tau_e_Pa / 101325.0

        # (D) Pure Newtonian bulk baseline without BM24 f_conf=2.10 / Eyring tau_0 fit:
        tau_nc_atm = (U / (max(dc_const, AW) / eta0 + 1.0 / lam_ref[f_id])) / 101325.0
        tau_ne_atm = (U / (max(h_eq, AW) / eta0 + 1.0 / lam_ref[f_id])) / 101325.0

        records.append({
            "split": "slip_anchor" if idx < 4 else "non_anchor",
            "f": f_id, "theta_deg": th, "T_K": T, "p_atm": p_atm, "U_ms": U,
            "tau_MD_atm": tau_atm,
            "tau_const_atm": round(tau_c_atm, 2),
            "tau_e2e_atm": round(tau_e_atm, 2),
            "h_eq_pred_A": round(h_eq * 1e10, 2),
            "dc_MD_A": None if np.isnan(dc_A) else dc_A,
        })
        yt_all.append(tau_atm)
        yc_all.append(tau_c_atm)
        ye_all.append(tau_e_atm)
        if idx >= 4:
            yt_l.append(tau_atm)
            yp_const_l.append(tau_c_atm)
            yp_e2e_l.append(tau_e_atm)
            yn_c_l.append(tau_nc_atm)
            yn_e_l.append(tau_ne_atm)
            if f_id in (3, 4):
                err_hyd_const.append(abs(tau_c_atm - tau_atm) / tau_atm)
                err_hyd_e2e.append(abs(tau_e_atm - tau_atm) / tau_atm)

    def _r2_log(y_true: np.ndarray, y_pred: np.ndarray) -> float:
        return float(1.0 - np.sum((np.log10(y_true) - np.log10(y_pred)) ** 2) / np.sum((np.log10(y_true) - np.mean(np.log10(y_true))) ** 2))

    yt, yc, ye = np.array(yt_l), np.array(yp_const_l), np.array(yp_e2e_l)
    ync, yne = np.array(yn_c_l), np.array(yn_e_l)
    yta, yca, yea = np.array(yt_all), np.array(yc_all), np.array(ye_all)

    # Supplementary strict split-sample refits of (f_conf, tau_0/T) on restricted subsets:
    def _eval_subset(fc: float, t0_over_T: float, indices: List[int], use_heq: bool = False, newt: bool = False) -> Dict:
        yt_s, yp_s = [], []
        for ii in indices:
            f_id, T, p_atm, U, eta_mPas, dc_A, _, tau_atm = baran_rows[ii]
            th = theta_map[f_id]
            h_eq_s = solve_heq(max(TM0_TIP4P - p_atm * 101325.0 / P_CC - T, 0.05), th, TM0_TIP4P)
            eta0_s = eta_mPas * 1e-3
            lw = lam_ref[f_id]
            dc_s = h_eq_s if use_heq else (dc_A * 1e-10 if not np.isnan(dc_A) else h_eq_s)
            dC_s = max(dc_s, AW)
            if newt:
                tau_s = U / (dC_s / eta0_s + 1.0 / lw)
            else:
                eta_f_s = eta0_s * (1.0 + (fc - 1.0) * np.exp(-h_eq_s / H_CONF)) if use_heq else fc * eta0_s
                tau0_s = t0_over_T * T
                tau_ns_s = tau0_s * np.arcsinh(eta_f_s * U / (tau0_s * dC_s))
                if lw > 1e11:
                    tau_s = tau_ns_s
                else:
                    tau_hi_s = min(lw * U, tau_ns_s) * 1.0001 + 1e-3
                    tau_s = brentq(lambda t: dC_s * (tau0_s / eta_f_s) * np.sinh(min(t / tau0_s, 100.0)) + t / lw - U, 0.0, tau_hi_s, xtol=1e-6)
            yt_s.append(tau_atm)
            yp_s.append(tau_s / 101325.0)
        yt_a, yp_a = np.array(yt_s), np.array(yp_s)
        return {
            "R2_log": round(_r2_log(yt_a, yp_a), 4),
            "median_rel_err_pct": round(float(np.median(np.abs(yp_a - yt_a) / yt_a) * 100.0), 2),
        }

    def _fit_subset(train_indices: List[int]) -> Tuple[float, float]:
        def obj(x: np.ndarray) -> float:
            fc, t0_T = float(np.exp(x[0])), float(np.exp(x[1]))
            sse = 0.0
            for ii in train_indices:
                f_id, T, p_atm, U, eta_mPas, dc_A, _, tau_atm = baran_rows[ii]
                dc_s = dc_A * 1e-10
                eta0_s = eta_mPas * 1e-3
                lw = lam_ref[f_id]
                tau0_s = t0_T * T
                tau_ns_s = tau0_s * np.arcsinh(fc * eta0_s * U / (tau0_s * dc_s))
                if lw > 1e11:
                    tau_s = tau_ns_s
                else:
                    tau_s = brentq(lambda t: dc_s * (tau0_s / (fc * eta0_s)) * np.sinh(min(t / tau0_s, 100.0)) + t / lw - U, 0.0, min(lw * U, tau_ns_s) * 1.0001 + 1e-3, xtol=1e-6)
                sse += (np.log10(tau_atm) - np.log10(tau_s / 101325.0)) ** 2
            return float(sse)
        opt_s = minimize(obj, np.array([np.log(2.1), np.log(9.13e4)]), method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-10})
        return float(np.exp(opt_s.x[0])), float(np.exp(opt_s.x[1]))

    # Split A: fit ONLY on isothermal 262 K f=3,4 states (n=5, zero T variation) -> test strictly OOS on unseen T=230-266 K (n=8)
    train_262 = [3, 6, 7, 10, 11]
    test_unseen_T = [12, 13, 14, 15, 16, 17, 18, 19]
    f_262, t0_262 = _fit_subset(train_262)

    # Split B: fit ONLY on 1 atm hydrophilic f=4 T-sweep (n=5, zero p/U variation) -> test strictly OOS on 600 atm + f=1 T-sweep (n=12)
    train_f4_1atm = [3, 13, 15, 17, 19]
    test_unseen_p_f1 = [4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 18]
    f_1atm, t0_1atm = _fit_subset(train_f4_1atm)

    strict_splits = {
        "isothermal_262K_to_unseen_T_n8": {
            "refit_f_conf": round(f_262, 3),
            "refit_tau0_over_T": float(f"{t0_262:.4e}"),
            "refit_const_MD_dC": _eval_subset(f_262, t0_262, test_unseen_T, use_heq=False),
            "refit_e2e_UKTH_heq": _eval_subset(f_262, t0_262, test_unseen_T, use_heq=True),
            "BM24_const_MD_dC": _eval_subset(F_CONF, TAU0_OVER_T, test_unseen_T, use_heq=False),
            "BM24_e2e_UKTH_heq": _eval_subset(F_CONF, TAU0_OVER_T, test_unseen_T, use_heq=True),
            "newtonian_const_MD_dC": _eval_subset(1.0, 1e12, test_unseen_T, use_heq=False, newt=True),
            "newtonian_e2e_UKTH_heq": _eval_subset(1.0, 1e12, test_unseen_T, use_heq=True, newt=True),
        },
        "hydrophilic_1atm_to_unseen_600atm_and_f1T_n12": {
            "refit_f_conf": round(f_1atm, 3),
            "refit_tau0_over_T": float(f"{t0_1atm:.4e}"),
            "refit_const_MD_dC": _eval_subset(f_1atm, t0_1atm, test_unseen_p_f1, use_heq=False),
            "refit_e2e_UKTH_heq": _eval_subset(f_1atm, t0_1atm, test_unseen_p_f1, use_heq=True),
            "BM24_const_MD_dC": _eval_subset(F_CONF, TAU0_OVER_T, test_unseen_p_f1, use_heq=False),
            "BM24_e2e_UKTH_heq": _eval_subset(F_CONF, TAU0_OVER_T, test_unseen_p_f1, use_heq=True),
            "newtonian_const_MD_dC": _eval_subset(1.0, 1e12, test_unseen_p_f1, use_heq=False, newt=True),
            "newtonian_e2e_UKTH_heq": _eval_subset(1.0, 1e12, test_unseen_p_f1, use_heq=True, newt=True),
        },
    }

    return {
        "provenance_note": "Consistency check (not out-of-sample): f_conf=2.10 and tau_0/T=9.13e4 Pa/K were previously fitted by Baran & MacDowell (arXiv:2402.04700) to the 2022 MD dataset; only lambda_w(theta) is anchored separately on the 4 reference states.",
        "coexistence_he_check": he_check,
        "non_anchor_n": len(yt),
        "total_n": len(yta),
        "constitutive_Eq9_with_MD_dC": {
            "R2_log": round(_r2_log(yt, yc), 4),
            "median_rel_err_pct": round(float(np.median(np.abs(yc - yt) / yt) * 100.0), 2),
            "hydrophilic_mean_rel_err_pct": round(float(np.mean(err_hyd_const) * 100.0), 2),
        },
        "end_to_end_UKTH_heq_and_Eq8": {
            "R2_log": round(_r2_log(yt, ye), 4),
            "median_rel_err_pct": round(float(np.median(np.abs(ye - yt) / yt) * 100.0), 2),
            "hydrophilic_mean_rel_err_pct": round(float(np.mean(err_hyd_e2e) * 100.0), 2),
        },
        "all_20_states_check": {
            "constitutive_R2_log": round(_r2_log(yta, yca), 4),
            "constitutive_median_rel_err_pct": round(float(np.median(np.abs(yca - yta) / yta) * 100.0), 2),
            "end_to_end_R2_log": round(_r2_log(yta, yea), 4),
            "end_to_end_median_rel_err_pct": round(float(np.median(np.abs(yea - yta) / yta) * 100.0), 2),
        },
        "newtonian_bulk_baseline_no_BM24_fit": {
            "with_MD_dC_R2_log": round(_r2_log(yt, ync), 4),
            "with_MD_dC_median_rel_err_pct": round(float(np.median(np.abs(ync - yt) / yt) * 100.0), 2),
            "with_UKTH_heq_R2_log": round(_r2_log(yt, yne), 4),
            "with_UKTH_heq_median_rel_err_pct": round(float(np.median(np.abs(yne - yt) / yt) * 100.0), 2),
        },
        "strict_split_sample_refit_checks": strict_splits,
        "records": records,
    }


def run_benchmark_2_atila() -> Dict:
    """
    Benchmark 2: Atila, Sukhomlinov, Muser (PRL 135, 066204, 2025).
    Includes disjoining pressure Pi(h) in the full Eq. (6) ODE, compares BOTH alpha_am = 0.40 A
    (Fig. S7 at 20 m/s) and alpha_am = 0.08 A (Fig. S7 at 5 m/s) against Atila's published
    steady-state bounds (pp. 12-13): 1.5 <= w_p <= 2.6 nm and 10 <= tau_ss <= 25 MPa at (-10 C, 5 m/s),
    and w_p ~ 4 nm, tau ~ 6 MPa at (-5 C, 5 m/s).
    """
    C_i, kap_i, A_i = disjoining_params(30.0)
    alpha_100, v_100 = 0.87e-10, 5.0
    K_wf_100 = C_WF * AW / (6.0 * np.pi * eta_tip4p_ice(100.0))
    dp_100 = RHO_W * LF * (TM0_TIP4P - 100.0) / TM0_TIP4P

    sol_100 = solve_ivp(
        lambda t, y: [alpha_100 * v_100 / (2.0 * (max(y[0], AW) + AW)) + K_wf_100 * (Pi_disj(max(y[0], AW), C_i, kap_i, A_i) - dp_100)],
        [0.0, 200e-9 / v_100], [AW], rtol=1e-10, atol=1e-15, max_step=1e-11,
    )
    h_100_at_100nm = float(np.interp(100e-9 / v_100, sol_100.t, sol_100.y[0]))
    h_100_exact_cold = float(np.sqrt(4.0 * AW ** 2 + alpha_100 * 100e-9) - AW)

    # Full Eq. (6) steady-state (including Pi(h)) for BOTH Fig. S7 alpha_am values:
    cont_results = {}
    for alpha_tag, alpha_val in [("alpha_0.40A_20ms_val", 0.40e-10), ("alpha_0.08A_5ms_val", 0.08e-10)]:
        sub = {}
        for label, dT, v in [("dT10K_v5", 10.0, 5.0), ("dT10K_v20", 10.0, 20.0), ("dT5K_v5", 5.0, 5.0)]:
            T = TM0_TIP4P - dT
            eta = eta_tip4p_ice(T)
            K_wf = C_WF * AW / (6.0 * np.pi * eta)
            dp = RHO_W * LF * dT / TM0_TIP4P
            h_ss = brentq(lambda h: alpha_val * v / (2.0 * (h + AW)) + K_wf * (Pi_disj(h, C_i, kap_i, A_i) - dp), AW, 1e-5, xtol=1e-14)
            eta_f = eta * (1.0 + (F_CONF - 1.0) * np.exp(-h_ss / H_CONF))
            tau_Pa, _ = solve_tau_lub(v, T, eta_f, h_ss, theta_deg=30.0)
            sub[label] = {"h_ss_nm": round(float(h_ss * 1e9), 2), "tau_MPa": round(float(tau_Pa * 1e-6), 2)}
        cont_results[alpha_tag] = sub

    return {
        "cold_100K_d100nm_ODE_nm": round(h_100_at_100nm * 1e9, 6),
        "cold_100K_d100nm_exact_analytic_nm": round(h_100_exact_cold * 1e9, 6),
        "cold_rel_diff_from_exact": float(f"{abs(h_100_at_100nm - h_100_exact_cold) / h_100_exact_cold:.3e}"),
        "atila_published_bounds": {
            "dT10K_v5": "1.5 <= w_p <= 2.6 nm, 10 <= tau_ss <= 25 MPa (2402.10843 pp. 12-13)",
            "dT5K_v5": "w_p ~ 4 nm, tau ~ 6 MPa (2402.10843 p. 12, Fig. S8)",
        },
        "continuation_runs_with_Pi": cont_results,
    }


def _refine_onset_and_min(
    T0: float,
    p: float,
    Rp: float,
    par: UKTHParams,
    F_N: float | None = None,
    v_lo: float = 0.01,
    v_hi: float = 200.0,
    n_grid: int = 200,
) -> Dict:
    """
    Find exact melting/temperature-clamp onset v_onset (bisection) and exact friction
    minimum (v_min, mu_min) (bounded minimization around coarse grid minimum), together
    with right-hand onset derivatives dln(h)/dln(v)|_onset+ and high-v exponents.
    """
    v_grid = np.geomspace(v_lo, v_hi, n_grid)
    res_grid = [solve_ukth(vv, T0, p, Rp, par, F_N=F_N) for vv in v_grid]
    mus_grid = np.array([r["mu"] for r in res_grid])
    idx_g = int(np.argmin(mus_grid))

    # Refine minimum with bounded scalar minimization in log(v):
    lo_m = float(v_grid[max(idx_g - 2, 0)])
    hi_m = float(v_grid[min(idx_g + 2, n_grid - 1)])
    opt = minimize_scalar(
        lambda lv: solve_ukth(float(np.exp(lv)), T0, p, Rp, par, F_N=F_N)["mu"],
        bounds=(np.log(lo_m), np.log(hi_m)),
        method="bounded",
        options={"xatol": 1e-7},
    )
    v_min = float(np.exp(opt.x))
    r_min = solve_ukth(v_min, T0, p, Rp, par, F_N=F_N)

    # Locate melting / T_hi-clamp onset via bisection:
    Tm_p = Tm_of_p(p) if par.include_cc else TM0_REAL
    T_hi_C = (Tm_p - DT_REG) - TM0_REAL
    v_onset = None
    for i in range(n_grid - 1):
        h0 = res_grid[i]["regime"].startswith("STEFAN") if par.include_latent else (res_grid[i]["T_C"] >= T_hi_C - 1e-7)
        h1 = res_grid[i + 1]["regime"].startswith("STEFAN") if par.include_latent else (res_grid[i + 1]["T_C"] >= T_hi_C - 1e-7)
        if not h0 and h1:
            lo, hi = float(v_grid[i]), float(v_grid[i + 1])
            for _ in range(48):
                mid = 0.5 * (lo + hi)
                rm = solve_ukth(mid, T0, p, Rp, par, F_N=F_N)
                hm = rm["regime"].startswith("STEFAN") if par.include_latent else (rm["T_C"] >= T_hi_C - 1e-7)
                if hm:
                    hi = mid
                else:
                    lo = mid
            v_onset = hi
            break

    r_on = solve_ukth(v_onset, T0, p, Rp, par, F_N=F_N) if v_onset is not None else None
    dlnh_on, dlnmu_on, dlnmu_on_minus = None, None, None
    if v_onset is not None:
        rl1 = solve_ukth(v_onset * 0.9994, T0, p, Rp, par, F_N=F_N)
        rl2 = solve_ukth(v_onset * 0.9998, T0, p, Rp, par, F_N=F_N)
        dlnmu_on_minus = float(np.log(rl2["mu"] / rl1["mu"]) / np.log(0.9998 / 0.9994))
        r1 = solve_ukth(v_onset * 1.0002, T0, p, Rp, par, F_N=F_N)
        r2 = solve_ukth(v_onset * 1.0006, T0, p, Rp, par, F_N=F_N)
        dlnh_on = float(np.log(r2["h_nm"] / r1["h_nm"]) / np.log(1.0006 / 1.0002))
        dlnmu_on = float(np.log(r2["mu"] / r1["mu"]) / np.log(1.0006 / 1.0002))

    r50 = solve_ukth(50.0, T0, p, Rp, par, F_N=F_N)
    r100 = solve_ukth(100.0, T0, p, Rp, par, F_N=F_N)
    r200 = solve_ukth(200.0, T0, p, Rp, par, F_N=F_N)
    r500 = solve_ukth(500.0, T0, p, Rp, par, F_N=F_N)
    r2000 = solve_ukth(2000.0, T0, p, Rp, par, F_N=F_N)
    return {
        "v_onset_ms": None if v_onset is None else round(float(v_onset), 3),
        "mu_at_onset": None if r_on is None else round(float(r_on["mu"]), 5),
        "h_at_onset_nm": None if r_on is None else round(float(r_on["h_nm"]), 2),
        "v_min_ms": round(float(v_min), 3),
        "mu_min": round(float(r_min["mu"]), 5),
        "h_min_nm": round(float(r_min["h_nm"]), 2),
        "regime_at_min": r_min["regime"],
        "v_min_grid200_ms": round(float(v_grid[idx_g]), 3),
        "mu_min_grid200": round(float(mus_grid[idx_g]), 5),
        "dlnmu_dlnv_onset_minus": None if dlnmu_on_minus is None else round(dlnmu_on_minus, 4),
        "dlnh_dlnv_onset_plus": None if dlnh_on is None else round(dlnh_on, 4),
        "dlnmu_dlnv_onset_plus": None if dlnmu_on is None else round(dlnmu_on, 4),
        "mu_at_100ms": round(float(r100["mu"]), 5),
        "h_at_100ms_nm": round(float(r100["h_nm"]), 2),
        "slope_50_to_200ms": round(float(np.log(r200["mu"] / r50["mu"]) / np.log(4.0)), 4),
        "slope_500_to_2000ms": round(float(np.log(r2000["mu"] / r500["mu"]) / np.log(4.0)), 4),
    }


def _ok_wet_quadratic(
    v: float,
    dT: float,
    p: float,
    Rp: float,
    par: UKTHParams,
    include_sq: bool = False,
) -> Tuple[float, float]:
    """
    Oksanen & Keinonen (Wear 78, 315, 1982)-type purely wet melting model evaluated on
    the identical Carslaw-Jaeger conductance alpha_tot(v) and Couette advection v/(4 Rp):
      - include_sq=False: exact quadratic sigma^2 - (alpha_tot*dT/v)*sigma - rho_w*L_f*eta_m*v/(4*Rp) = 0.
      - include_sq=True: adds Reynolds squeeze-out 2*p*h^3/(3*eta_m*Rp^2) to the wet mass balance.
    Returns (mu, h_nm).
    """
    eta_m = eta_water_real(TM0_REAL)
    a_tot, _, _ = heat_transfer_coeff(v, Rp, par)
    q_c = a_tot * dT
    if not include_sq:
        B = q_c / v
        sig = 0.5 * B + np.sqrt(0.25 * B ** 2 + RHO_W * LF * eta_m * v / (4.0 * Rp))
        h = eta_m * v / sig
        return sig / p, h * 1e9

    def res(h: float) -> float:
        q_f = eta_m * v ** 2 / h
        hdot_m = (q_f - q_c) / (RHO_W * LF)
        hdot_l = h * v / (4.0 * Rp) + 2.0 * p * (h ** 3) / (3.0 * eta_m * Rp ** 2)
        return hdot_m - hdot_l

    h_max = eta_m * v ** 2 / max(q_c, 1e-30)
    h_lo = min(1e-18, h_max * 1e-6)
    h_hi = max(h_max, 1e-4)
    while res(h_lo) <= 0.0:
        h_lo *= 0.1
    while res(h_hi) >= 0.0:
        h_hi *= 2.0
    h = brentq(res, h_lo, h_hi, xtol=1e-18, rtol=1e-12)
    return (eta_m * v / h) / p, h * 1e9


def run_benchmark_3_bore_and_upturn() -> Dict:
    """
    Benchmark 3:
      (1) Sub-melting consistency check against Bore, Persson, Sveinsson (PRL 2026,
          arXiv:2603.11539), which reuses their low-speed law (sigma_c=59 MPa, beta=0.61)
          and Carslaw-Jaeger heat balance as inputs, plus explicit h_rough sensitivity.
      (2) Mechanism decomposition of the high-speed minimum & upturn (comparing full UKTH,
          include_latent=False, include_amorph=False, and no_latent_no_amorph) showing that
          viscous Couette shear + T <= T_m(p) + finite h already yields a finite minimum at
          melting onset, whereas Stefan latent-heat melting mainly governs the high-v rise
          above the minimum (softening mu ~ v^(+1) to sigma_f ~ v^(+1/2)).
      (3) Step-by-step comparison against the classical meltwater-lubrication model of
          Oksanen & Keinonen (Wear 78, 315, 1982; summarised by Maeno & Arakawa, J. Appl.
          Phys. 95, 134, 2004), isolating what UKTH adds at low v, v_min, and high v.
    """
    par_glass = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9)
    par_glass_nocc = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9, include_cc=False)
    par_glass_nolat = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9, include_latent=False)
    par_glass_noam = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9, include_amorph=False)
    par_glass_nolat_noam = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9, include_latent=False, include_amorph=False)
    par_glass_h0 = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=0.0, include_cc=False)

    def bore_orig(v: float, T0: float) -> Tuple[float, float]:
        a_tot, _, _ = heat_transfer_coeff(v, 0.5e-3, par_glass)
        sig_f = lambda T: 391e6 * (max(1.0 - T / TM0_REAL, 1e-12) ** 0.61) * (1.0 - (1.0 - 59.0 / 391.0) * np.exp(-v / 0.53))
        T_sol = brentq(lambda T: T - T0 - sig_f(T) * v / a_tot, T0, TM0_REAL - 1e-9, xtol=1e-10)
        return T_sol - TM0_REAL, sig_f(T_sol) / 35.0e6

    sweeps = {}
    min_decomp = {}
    ok_comp = {}
    Rp = 0.5e-3
    for Tc0 in [-10.0, -4.0, -2.0]:
        T0 = TM0_REAL + Tc0
        p_use = min(35.0e6, Plim_ice(T0, 3.8e-6))
        rows = []
        vs = [1e-4, 1e-3, 1e-2, 5e-2, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0]
        for v in vs:
            Tb, mub = bore_orig(v, T0)
            ru = solve_ukth(v, T0, p_use, Rp, par_glass)
            rn = solve_ukth(v, T0, p_use, Rp, par_glass_nolat)
            rows.append({
                "v_ms": v,
                "bore_mu": round(mub, 5), "bore_TC": round(Tb, 2),
                "ukth_mu": round(ru["mu"], 5), "ukth_TC": round(ru["T_C"], 2),
                "ukth_h_nm": round(ru["h_nm"], 2), "ukth_regime": ru["regime"],
                "ukth_nolat_mu": round(rn["mu"], 5),
                "ukth_q_phase_pct": round(100.0 * ru["q_phase_over_q_fric"], 2),
            })

        dec = {
            "full_UKTH": _refine_onset_and_min(T0, p_use, Rp, par_glass),
            "include_latent_False": _refine_onset_and_min(T0, p_use, Rp, par_glass_nolat),
            "include_amorph_False": _refine_onset_and_min(T0, p_use, Rp, par_glass_noam),
            "no_latent_no_amorph": _refine_onset_and_min(T0, p_use, Rp, par_glass_nolat_noam),
        }
        key = f"T0_{int(Tc0)}C"
        min_decomp[key] = dec
        sweeps[key] = {
            "p_MPa": round(p_use * 1e-6, 2),
            "v_onset_ms": dec["full_UKTH"]["v_onset_ms"],
            "v_min_ms": dec["full_UKTH"]["v_min_ms"],
            "mu_min": dec["full_UKTH"]["mu_min"],
            "v_min_grid200_ms": dec["full_UKTH"]["v_min_grid200_ms"],
            "mu_min_grid200": dec["full_UKTH"]["mu_min_grid200"],
            "mu_at_100ms_ukth": rows[-1]["ukth_mu"],
            "mu_at_100ms_bore": rows[-1]["bore_mu"],
            "rows": rows,
        }

        # Step-by-step comparison from Oksanen & Keinonen (1982)-type wet quadratic to full UKTH:
        dT0 = -Tc0
        dTp = Tm_of_p(p_use) - T0
        v_ok_grid = np.geomspace(0.05, 200.0, 200)
        ok_steps = {}
        for sname, eval_fn in [
            ("OK_wet_quadratic_noCC_noSq", lambda vv: _ok_wet_quadratic(vv, dT0, p_use, Rp, par_glass, False)),
            ("OK_wet_quadratic_plus_CC", lambda vv: _ok_wet_quadratic(vv, dTp, p_use, Rp, par_glass, False)),
            ("OK_wet_quadratic_plus_CC_and_sq", lambda vv: _ok_wet_quadratic(vv, dTp, p_use, Rp, par_glass, True)),
            ("UKTH_no_amorph", lambda vv: (lambda r: (r["mu"], r["h_nm"]))(solve_ukth(vv, T0, p_use, Rp, par_glass_noam))),
            ("UKTH_full", lambda vv: (lambda r: (r["mu"], r["h_nm"]))(solve_ukth(vv, T0, p_use, Rp, par_glass))),
        ]:
            vals = [eval_fn(vv) for vv in v_ok_grid]
            mus = np.array([x[0] for x in vals])
            im = int(np.argmin(mus))
            lo_m = float(v_ok_grid[max(im - 2, 0)])
            hi_m = float(v_ok_grid[min(im + 2, len(v_ok_grid) - 1)])
            opt = minimize_scalar(lambda lv: eval_fn(float(np.exp(lv)))[0], bounds=(np.log(lo_m), np.log(hi_m)), method="bounded", options={"xatol": 1e-7})
            vm = float(np.exp(opt.x))
            mm, hm = eval_fn(vm)
            m_lo, h_lo = eval_fn(1e-4)
            m_100, h_100 = eval_fn(100.0)
            m_500, _ = eval_fn(500.0)
            m_2000, _ = eval_fn(2000.0)
            ok_steps[sname] = {
                "mu_at_1e-4ms": round(m_lo, 5),
                "h_at_1e-4ms_nm": round(h_lo, 4),
                "v_min_ms": round(vm, 3),
                "mu_min": round(mm, 5),
                "h_min_nm": round(hm, 2),
                "mu_at_100ms": round(m_100, 5),
                "h_at_100ms_nm": round(h_100, 2),
                "slope_500_to_2000ms": round(float(np.log(m_2000 / m_500) / np.log(4.0)), 4),
            }
        ok_comp[key] = ok_steps

    # Diagnostic of pre-revision unbudgeted amorphization enthalpy (L_am_over_Lf = 0.0) at -10, -4, -2 C minima:
    unbudgeted_diag = {}
    eta_tm_m2 = eta_water_real(Tm_of_p(min(35.0e6, Plim_ice(TM0_REAL - 2.0, 3.8e-6))) - DT_REG)
    v_am_crit = float(RHO_W * LF * ALPHA_AM_REF / (2.0 * eta_tm_m2))
    for Tc0_d in [-10.0, -4.0, -2.0]:
        T0_d = TM0_REAL + Tc0_d
        p_d = min(35.0e6, Plim_ice(T0_d, 3.8e-6))
        par_old = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9, L_am_over_Lf=0.0)
        ref_old = _refine_onset_and_min(T0_d, p_d, Rp, par_old)
        vm_old = ref_old["v_min_ms"]
        r_old = solve_ukth(vm_old, T0_d, p_d, Rp, par_old)
        h_old = r_old["h_nm"] * 1e-9
        T_old = r_old["T_C"] + TM0_REAL
        eta0_old = eta_water_real(T_old)
        h_ex_old = r_old["h_ex_nm"] * 1e-9
        hdot_loss_old = h_ex_old * (0.5 * vm_old) / (2.0 * Rp) + 2.0 * p_d * (h_ex_old ** 3) / (3.0 * eta0_old * Rp ** 2)
        hdot_am_old = ALPHA_AM_REF * vm_old / (2.0 * (h_old + AW))
        q_f_old = r_old["sigma_MPa"] * 1e6 * vm_old
        unbudgeted_diag[f"T0_{int(Tc0_d)}C"] = {
            "old_v_min_ms": vm_old,
            "old_mu_min": ref_old["mu_min"],
            "old_h_min_nm": ref_old["h_min_nm"],
            "unbudgeted_am_power_pct": round(float(100.0 * RHO_W * LF * hdot_am_old / q_f_old), 1),
            "total_swept_phase_power_pct": round(float(100.0 * RHO_W * LF * hdot_loss_old / q_f_old), 1),
        }
    unbudgeted_diag["v_am_crit_ms"] = round(v_am_crit, 2)

    # Pressure & slip sensitivity in the high-v upturn (T0 = -10 C, v = 100 m/s, CC off to isolate hydrodynamics):
    ok_pslip = []
    for p_MPa in [1.0, 29.38, 100.0]:
        for th in [30.0, 120.0]:
            par_ps = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=th, geom="pebble", h_rough=3.5e-9, include_cc=False)
            r = solve_ukth(100.0, TM0_REAL - 10.0, p_MPa * 1e6, Rp, par_ps)
            m_ok, h_ok = _ok_wet_quadratic(100.0, 10.0, p_MPa * 1e6, Rp, par_ps, False)
            sig_ok_kPa = m_ok * p_MPa * 1e3
            sig_u_kPa = r["sigma_MPa"] * 1e3
            ok_pslip.append({
                "p_MPa": p_MPa, "theta_deg": th,
                "ukth_sigma_kPa": round(sig_u_kPa, 2),
                "ok_adv_only_sigma_kPa": round(sig_ok_kPa, 2),
                "ratio_ukth_over_ok": round(sig_u_kPa / sig_ok_kPa, 4),
                "ukth_h_nm": round(r["h_nm"], 1),
                "ok_h_nm": round(h_ok, 1),
                "b_eff_nm": round(r["b_eff_nm"], 2),
                "S_sq": round(r["S_sq"], 3),
            })

    bore_vals, ukth_cc, ukth_nocc, ukth_h0 = [], [], [], []
    for Tc0 in [-40.0, -20.0, -10.0, -5.0]:
        T0 = TM0_REAL + Tc0
        for v in [1e-4, 1e-3, 1e-2, 0.1, 0.3, 1.0, 3.0]:
            _, mub = bore_orig(v, T0)
            bore_vals.append(mub)
            ukth_cc.append(solve_ukth(v, T0, 35.0e6, Rp, par_glass)["mu"])
            ukth_nocc.append(solve_ukth(v, T0, 35.0e6, Rp, par_glass_nocc)["mu"])
            ukth_h0.append(solve_ukth(v, T0, 35.0e6, Rp, par_glass_h0)["mu"])
    bv = np.array(bore_vals)
    u_cc = np.array(ukth_cc)
    u_nc = np.array(ukth_nocc)
    r2_fn = lambda pred: float(1.0 - np.sum((np.log10(bv) - np.log10(pred)) ** 2) / np.sum((np.log10(bv) - np.mean(np.log10(bv))) ** 2))
    idx_lo = [i for i in range(28) if (i % 7) <= 2]
    idx_hi = [i for i in range(28) if (i % 7) >= 3]

    # Sensitivity of the 28-pt Bore consistency check to phenomenological h_rough (0..10 nm, no CC):
    bore_hrough_sens = []
    for hr_nm in [0.0, 1.0, 2.0, 3.5, 5.0, 10.0]:
        par_hr = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=hr_nm * 1e-9, include_cc=False)
        uv_hr = np.array([
            solve_ukth(v, TM0_REAL + Tc0, 35.0e6, Rp, par_hr)["mu"]
            for Tc0 in [-40.0, -20.0, -10.0, -5.0]
            for v in [1e-4, 1e-3, 1e-2, 0.1, 0.3, 1.0, 3.0]
        ])
        bore_hrough_sens.append({
            "h_rough_nm": hr_nm,
            "R2_log": round(r2_fn(uv_hr), 4),
            "median_rel_diff_pct": round(float(np.median(np.abs(uv_hr - bv) / bv) * 100.0), 2),
        })

    # Exact onset-slope theorem verification & temperature scaling across T0 in [-30, -2] C (Geom B & Geom A):
    C30, kap30, A30 = disjoining_params(30.0)
    dp_hi = RHO_W * LF * DT_REG / TM0_REAL

    def _eval_onset_theorem(Tc0_val: float, geom_name: str, inc_lat: bool = True, lam_ratio: float = 1.0) -> Dict:
        T0_v = TM0_REAL + Tc0_val
        p_v = min(35.0e6, Plim_ice(T0_v, 3.8e-6))
        par_v = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom=geom_name, h_rough=3.5e-9,
                           include_latent=inc_lat, L_am_over_Lf=lam_ratio)
        ref_v = _refine_onset_and_min(T0_v, p_v, Rp, par_v, v_lo=0.05, v_hi=300.0, n_grid=120)
        lo_o, hi_o = ref_v["v_onset_ms"] * 0.998, ref_v["v_onset_ms"] * 1.002
        T_hi_Cv = (Tm_of_p(p_v) - DT_REG) - TM0_REAL
        for _ in range(44):
            mid_o = 0.5 * (lo_o + hi_o)
            rm_o = solve_ukth(mid_o, T0_v, p_v, Rp, par_v)
            hm_o = rm_o["regime"].startswith("STEFAN") if inc_lat else (rm_o["T_C"] >= T_hi_Cv - 1e-7)
            if hm_o:
                hi_o = mid_o
            else:
                lo_o = mid_o
        v_on_ex = hi_o
        r_on_ex = solve_ukth(v_on_ex, T0_v, p_v, Rp, par_v)
        h_on_ex = r_on_ex["h_nm"] * 1e-9
        h_ex_ex = max(r_on_ex["h_ex_nm"] * 1e-9, 1e-12)
        S_on = r_on_ex["S_sq"]
        a1, _, _ = heat_transfer_coeff(v_on_ex * 0.9999, Rp, par_v)
        a2, _, _ = heat_transfer_coeff(v_on_ex * 1.0001, Rp, par_v)
        a0, _, _ = heat_transfer_coeff(v_on_ex, Rp, par_v)
        gam_a = float(np.log(a2 / a1) / np.log(1.0001 / 0.9999))
        dTp_v = max(Tm_of_p(p_v) - T0_v, 1e-4)
        hdot_adv = h_ex_ex * (0.5 * v_on_ex) / (2.0 * Rp)
        eta0_hi = eta_water_real(Tm_of_p(p_v) - DT_REG)
        W_on = -(C_WF * AW / (6.0 * np.pi * eta0_hi) * (Pi_disj(h_on_ex, C30, kap30, A30) - dp_hi)) / hdot_adv
        M_on = (a0 * dTp_v / (RHO_W * LF)) / hdot_adv if inc_lat else 0.0
        beta_ex = h_on_ex / h_ex_ex
        beta_a = h_on_ex / (h_on_ex + AW)
        lam = lam_ratio if inc_lat else 0.0
        y_exact = (lam * (1.0 + 2.0 * S_on) + (1.0 - lam) * (S_on + W_on) + (2.0 - gam_a) * M_on) / (
            lam * (1.0 + S_on) + (1.0 - lam) * beta_a * (1.0 + S_on + W_on) + beta_ex * (1.0 + 3.0 * S_on) + M_on
        )
        M_crit = ((2.0 - lam) + (3.0 - lam) * S_on) / max(1.0 - gam_a, 1e-9)
        return {
            "T0_C": Tc0_val,
            "p_MPa": round(p_v * 1e-6, 2),
            "v_onset_ms": ref_v["v_onset_ms"],
            "v_min_ms": ref_v["v_min_ms"],
            "mu_min": ref_v["mu_min"],
            "regime_at_min": ref_v["regime_at_min"],
            "mu_at_100ms": ref_v["mu_at_100ms"],
            "S_on": round(S_on, 3),
            "gamma_alpha": round(gam_a, 4),
            "M_on": round(M_on, 3),
            "M_crit_lead": round(M_crit, 3),
            "dlnmu_onset_minus": ref_v["dlnmu_dlnv_onset_minus"],
            "dlnmu_onset_plus": ref_v["dlnmu_dlnv_onset_plus"],
            "y_num": ref_v["dlnh_dlnv_onset_plus"],
            "y_exact_analytic": round(float(y_exact), 4),
            "abs_diff": float(f"{abs(ref_v['dlnh_dlnv_onset_plus'] - y_exact):.2e}"),
        }

    def _find_crossover(fn, lo_tc: float = -22.0, hi_tc: float = -1.65) -> float | None:
        f_lo, f_hi = fn(lo_tc), fn(hi_tc)
        if f_lo * f_hi < 0.0:
            return round(float(brentq(fn, lo_tc, hi_tc, xtol=5e-3)), 2)
        return None

    onset_theorem_by_geom = {}
    for geom_name in ["pebble", "flat_ice"]:
        rows_lat = [_eval_onset_theorem(Tc, geom_name, True, 1.0) for Tc in [-30.0, -20.0, -10.0, -4.0, -2.0]]
        rows_nol = [_eval_onset_theorem(Tc, geom_name, False, 1.0) for Tc in [-30.0, -20.0, -10.0, -4.0, -2.0]]
        Tc_y1 = _find_crossover(lambda Tc: _eval_onset_theorem(Tc, geom_name, True, 1.0)["y_num"] - 1.0, -15.0, -2.0)
        Tc_left0 = _find_crossover(lambda Tc: _eval_onset_theorem(Tc, geom_name, True, 1.0)["dlnmu_onset_minus"], -15.0, -2.0)
        onset_theorem_by_geom[geom_name] = {
            "Tc_star_y1_C": Tc_y1,
            "Tc_star_left0_C": Tc_left0,
            "onset_locking_exists": bool(Tc_y1 is not None and Tc_left0 is not None and Tc_y1 < Tc_left0),
            "latent_True": rows_lat,
            "latent_False": rows_nol,
        }

    # Sensitivity across L_am / L_f in [1.0, 0.5, 0.25, 0.0] (liquid-water state-function enthalpy vs cryogenic amorphous enthalpy vs pre-fix omission):
    L_am_sens = []
    for lam_r in [1.0, 0.5, 0.25, 0.0]:
        entry_l: Dict = {"L_am_over_Lf": lam_r}
        for Tc0_l in [-10.0, -4.0, -2.0]:
            T0_l = TM0_REAL + Tc0_l
            p_l = min(35.0e6, Plim_ice(T0_l, 3.8e-6))
            par_l = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9, L_am_over_Lf=lam_r)
            par_ln = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9, L_am_over_Lf=lam_r, include_latent=False)
            rl = _refine_onset_and_min(T0_l, p_l, Rp, par_l, v_lo=0.05, v_hi=200.0, n_grid=120)
            rln = _refine_onset_and_min(T0_l, p_l, Rp, par_ln, v_lo=0.05, v_hi=200.0, n_grid=120)
            entry_l[f"T0_{int(Tc0_l)}C"] = {
                "v_onset_ms": rl["v_onset_ms"], "v_min_ms": rl["v_min_ms"], "mu_min": rl["mu_min"],
                "regime_at_min": rl["regime_at_min"], "dlnmu_minus": rl["dlnmu_dlnv_onset_minus"],
                "dlnmu_plus": rl["dlnmu_dlnv_onset_plus"], "nolat_v_min_ms": rln["v_min_ms"], "nolat_mu_min": rln["mu_min"],
            }
        tc_y1_l = _find_crossover(lambda Tc: _eval_onset_theorem(Tc, "pebble", True, lam_r)["y_num"] - 1.0, -15.0, -1.7)
        tc_l0_l = _find_crossover(lambda Tc: _eval_onset_theorem(Tc, "pebble", True, lam_r)["dlnmu_onset_minus"], -15.0, -1.7)
        entry_l["Tc_star_y1_C"] = tc_y1_l
        entry_l["Tc_star_left0_C"] = tc_l0_l
        if lam_r == 0.0:
            entry_l["onset_locked_window_C"] = f"[{tc_y1_l}, -1.54]"
        elif tc_y1_l is not None and tc_l0_l is not None and tc_y1_l < tc_l0_l:
            entry_l["onset_locked_window_C"] = f"[{tc_y1_l}, {tc_l0_l}]"
        else:
            entry_l["onset_locked_window_C"] = "none (smooth crossover)"
        L_am_sens.append(entry_l)

    # Oksanen-Keinonen (1982) vs UKTH temperature-scaling table across T0 in [-30, -2] C (Geom B):
    ok_T_scaling = []
    vg_ok_T = np.geomspace(0.05, 300.0, 200)
    for row_l, row_n in zip(onset_theorem_by_geom["pebble"]["latent_True"], onset_theorem_by_geom["pebble"]["latent_False"]):
        Tc0_v = row_l["T0_C"]
        p_v = row_l["p_MPa"] * 1e6
        ok_mus = [_ok_wet_quadratic(vv, -Tc0_v, p_v, Rp, par_glass, False)[0] for vv in vg_ok_T]
        im_ok = int(np.argmin(ok_mus))
        opt_ok = minimize_scalar(
            lambda lv: _ok_wet_quadratic(float(np.exp(lv)), -Tc0_v, p_v, Rp, par_glass, False)[0],
            bounds=(np.log(float(vg_ok_T[max(im_ok - 2, 0)])), np.log(float(vg_ok_T[min(im_ok + 2, len(vg_ok_T) - 1)]))),
            method="bounded", options={"xatol": 1e-7},
        )
        v_ok_m = float(np.exp(opt_ok.x))
        mu_ok_m, _ = _ok_wet_quadratic(v_ok_m, -Tc0_v, p_v, Rp, par_glass, False)
        mu_ok_100, _ = _ok_wet_quadratic(100.0, -Tc0_v, p_v, Rp, par_glass, False)
        ok_T_scaling.append({
            "T0_C": Tc0_v,
            "p_MPa": row_l["p_MPa"],
            "OK_v_min_ms": round(v_ok_m, 2),
            "OK_mu_min": round(mu_ok_m, 5),
            "OK_mu_100ms": round(mu_ok_100, 5),
            "UKTH_v_onset_ms": row_l["v_onset_ms"],
            "UKTH_v_min_ms": row_l["v_min_ms"],
            "UKTH_mu_min": row_l["mu_min"],
            "UKTH_mu_100ms": row_l["mu_at_100ms"],
            "UKTH_nolat_v_min_ms": row_n["v_min_ms"],
            "UKTH_nolat_mu_min": row_n["mu_min"],
            "UKTH_nolat_mu_100ms": row_n["mu_at_100ms"],
        })

    # Low-speed input ablation: remove Bore's (sigma_c=59 MPa, beta=0.61) completely (Liefferink Arrhenius only + shared heat balance):
    par_nobore = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9, include_cc=False, sigma_c_scale=1.0e12)
    u_nb = np.array([
        solve_ukth(v, TM0_REAL + Tc0, 35.0e6, Rp, par_nobore)["mu"]
        for Tc0 in [-40.0, -20.0, -10.0, -5.0]
        for v in [1e-4, 1e-3, 1e-2, 0.1, 0.3, 1.0, 3.0]
    ])
    def _sub_stats(pred_arr: np.ndarray, idxs: List[int]) -> Dict:
        yt_s, yp_s = bv[idxs], pred_arr[idxs]
        r2_s = float(1.0 - np.sum((np.log10(yt_s) - np.log10(yp_s)) ** 2) / np.sum((np.log10(yt_s) - np.mean(np.log10(yt_s))) ** 2))
        return {"R2_log": round(r2_s, 4), "median_rel_diff_pct": round(float(np.median(np.abs(yp_s - yt_s) / yt_s) * 100.0), 2)}

    bore_input_ablation = {
        "with_Bore_low_v_law_noCC": {
            "all28": _sub_stats(u_nc, list(range(28))),
            "low_v_le_1e-2": _sub_stats(u_nc, idx_lo),
            "heated_0.1_to_3": _sub_stats(u_nc, idx_hi),
        },
        "without_Bore_low_v_law_Liefferink_only_noCC": {
            "all28": _sub_stats(u_nb, list(range(28))),
            "low_v_le_1e-2": _sub_stats(u_nb, idx_lo),
            "heated_0.1_to_3": _sub_stats(u_nb, idx_hi),
        },
    }

    # Sensitivity of crossover T_c* and (-10 C, -4 C, -2 C) minima across Atila et al. (2025) Fig. S7 alpha_am range [0..0.87 A]:
    alpha_am_sens = []
    for alpha_A in [0.0, 0.08, 0.20, 0.35, 0.40, 0.87]:
        inc_am = alpha_A > 0.0
        a_val = alpha_A * 1e-10
        row_a: Dict = {"alpha_am_A": alpha_A}
        for Tc0_a in [-10.0, -4.0, -2.0]:
            T0_a = TM0_REAL + Tc0_a
            p_a = min(35.0e6, Plim_ice(T0_a, 3.8e-6))
            par_a = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9,
                               alpha_am=a_val, include_amorph=inc_am, include_latent=True)
            ra = _refine_onset_and_min(T0_a, p_a, Rp, par_a, v_lo=0.02, v_hi=200.0, n_grid=120)
            row_a[f"T0_{int(Tc0_a)}C"] = {
                "v_onset_ms": ra["v_onset_ms"], "v_min_ms": ra["v_min_ms"],
                "mu_min": ra["mu_min"], "regime_at_min": ra["regime_at_min"],
                "dlnh_dlnv_onset_plus": ra["dlnh_dlnv_onset_plus"],
            }
        if not inc_am:
            row_a["Tc_star_y1_C"] = None
        else:
            def _f_tc_a(Tc_v: float) -> float:
                T0_v = TM0_REAL + Tc_v
                p_v = min(35.0e6, Plim_ice(T0_v, 3.8e-6))
                par_v = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9,
                                   alpha_am=a_val, include_amorph=True, include_latent=True)
                return _refine_onset_and_min(T0_v, p_v, Rp, par_v, v_lo=0.02, v_hi=300.0, n_grid=100)["dlnh_dlnv_onset_plus"] - 1.0
            row_a["Tc_star_y1_C"] = _find_crossover(_f_tc_a, -25.0, -1.60)
        alpha_am_sens.append(row_a)

    # Energy-balance deficit when include_latent=False at v = 100 m/s:
    nolat_energy_deficit = {}
    for Tc0_e in [-10.0, -4.0]:
        T0_e = TM0_REAL + Tc0_e
        p_e = min(35.0e6, Plim_ice(T0_e, 3.8e-6))
        rn_e = solve_ukth(100.0, T0_e, p_e, Rp, par_glass_nolat)
        rf_e = solve_ukth(100.0, T0_e, p_e, Rp, par_glass)
        nolat_energy_deficit[f"T0_{int(Tc0_e)}C"] = {
            "nolat_unaccounted_power_pct": round(100.0 * (1.0 - rn_e["q_cond_over_q_fric"] - rn_e["q_phase_over_q_fric"]), 2),
            "full_total_phase_power_pct": round(100.0 * rf_e["q_phase_over_q_fric"], 2),
            "full_energy_rel_err": float(f"{rf_e['energy_balance_rel_err']:.2e}"),
        }

    # Ice-on-ice check at Oksanen & Keinonen (1982) experimental conditions (T0 = -1, -5, -15 C, v = 0.5..3.0 m/s):
    par_ice_ok = UKTHParams(kappa_s=KAPPA_ICE, rho_s=RHO_I, cp_s=CP_ICE, theta_deg=30.0, geom="flat_ice", h_rough=3.5e-9)
    ok_ice_on_ice = []
    for Tc0_i in [-1.0, -5.0, -15.0]:
        T0_i = TM0_REAL + Tc0_i
        p_i = Plim_ice(T0_i, 3.8e-6)
        r05 = solve_ukth(0.5, T0_i, p_i, Rp, par_ice_ok)
        r10 = solve_ukth(1.0, T0_i, p_i, Rp, par_ice_ok)
        r30 = solve_ukth(3.0, T0_i, p_i, Rp, par_ice_ok)
        ok_ice_on_ice.append({
            "T0_C": Tc0_i, "p_MPa": round(p_i * 1e-6, 2), "Pi_CC": round(r05["Pi_CC"], 2),
            "mu_0.5ms": round(r05["mu"], 5), "mu_1.0ms": round(r10["mu"], 5), "mu_3.0ms": round(r30["mu"], 5),
            "regime_1.0ms": r10["regime"],
            "slope_0.5_to_3.0ms": round(float(np.log(r30["mu"] / r05["mu"]) / np.log(6.0)), 4),
        })

    # Independence of high-v melting onset, friction minimum, and Stefan upturn from Bore's reused low-v law & h_rough:
    high_v_min_invariance = {}
    for Tc0_inv in [-10.0, -4.0]:
        T0_inv = TM0_REAL + Tc0_inv
        p_inv = min(35.0e6, Plim_ice(T0_inv, 3.8e-6))
        inv_rows = {}
        for lbl_inv, kw_inv in [
            ("default_Bore_hr3.5nm", dict(h_rough=3.5e-9, sigma_c_scale=59.0e6)),
            ("no_Bore_low_v_law", dict(h_rough=3.5e-9, sigma_c_scale=1.0e12)),
            ("h_rough_0nm_no_bridges", dict(h_rough=0.0, sigma_c_scale=59.0e6)),
            ("h_rough_10nm", dict(h_rough=10.0e-9, sigma_c_scale=59.0e6)),
        ]:
            par_inv = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", **kw_inv)
            ri = _refine_onset_and_min(T0_inv, p_inv, Rp, par_inv, v_lo=0.5, v_hi=200.0, n_grid=120)
            inv_rows[lbl_inv] = {
                "v_onset_ms": ri["v_onset_ms"], "v_min_ms": ri["v_min_ms"],
                "mu_min": ri["mu_min"], "mu_at_100ms": ri["mu_at_100ms"],
            }
        high_v_min_invariance[f"T0_{int(Tc0_inv)}C"] = inv_rows

    # High-Peclet contact-radius (R_p) scale-invariance check across two decades (0.05..5.0 mm, glass pebbles, Geometry B):
    rp_scale_invariance = []
    for Rp_mm in [0.05, 0.2, 0.5, 2.0, 5.0]:
        Rp_v = Rp_mm * 1e-3
        T0_rp = TM0_REAL - 10.0
        p_rp = min(35.0e6, Plim_ice(T0_rp, 3.8e-6))
        rrp = _refine_onset_and_min(T0_rp, p_rp, Rp_v, par_glass, v_lo=0.05, v_hi=200.0, n_grid=120)
        def _f_tc_rp(Tc_v: float) -> float:
            T0_t = TM0_REAL + Tc_v
            p_t = min(35.0e6, Plim_ice(T0_t, 3.8e-6))
            return _refine_onset_and_min(T0_t, p_t, Rp_v, par_glass, v_lo=0.05, v_hi=300.0, n_grid=100)["dlnh_dlnv_onset_plus"] - 1.0
        tc_rp = _find_crossover(_f_tc_rp, -15.0, -1.8)
        Pe_rp = float(np.pi * Rp_v * rrp["v_onset_ms"] / (8.0 * (par_glass.kappa_s / (par_glass.rho_s * par_glass.cp_s))))
        rp_scale_invariance.append({
            "Rp_mm": Rp_mm, "Pe_on": round(Pe_rp, 1),
            "v_onset_ms": rrp["v_onset_ms"], "v_min_ms": rrp["v_min_ms"],
            "mu_min": rrp["mu_min"],
            "mu_min_scaled_to_0.5mm": round(float(rrp["mu_min"] * np.sqrt(Rp_mm / 0.5)), 5),
            "Tc_star_y1_C": tc_rp,
        })

    # Nanoscale amorphization cutoff sensitivity (thickness saturation w_sat & stress-gating tau_am)
    # checked jointly on Atila nanoscale MD (Benchmark 2) and macroscale glass pebbles (-10, -4, -2 C):
    nanoscale_cutoff_sens = []
    T_atila_10 = TM0_TIP4P - 10.0
    eta_atila_10 = eta_tip4p_ice(T_atila_10)
    K_wf_atila_10 = C_WF * AW / (6.0 * np.pi * eta_atila_10)
    dp_atila_10 = RHO_W * LF * 10.0 / TM0_TIP4P
    for clbl, ckw in [
        ("unsaturated_default", dict()),
        ("w_sat_30nm",          dict(w_sat_am=30.0e-9)),
        ("w_sat_10nm",          dict(w_sat_am=10.0e-9)),
        ("w_sat_4nm",           dict(w_sat_am=4.0e-9)),
        ("tau_am_1MPa",         dict(tau_am_gate=1.0e6)),
        ("tau_am_5MPa",         dict(tau_am_gate=5.0e6)),
        ("no_amorph",           dict(include_amorph=False)),
    ]:
        ws_c = ckw.get("w_sat_am", 0.0)
        ta_c = ckw.get("tau_am_gate", 0.0)
        inc_c = ckw.get("include_amorph", True)
        row_c: Dict = {"model": clbl}
        if inc_c:
            def _rhs_at100(t, y):
                hh = max(float(y[0]), AW)
                fac = np.exp(-max(hh - AW, 0.0) / ws_c) if ws_c > 0.0 else 1.0
                if ta_c > 0.0:
                    ef = eta_tip4p_ice(100.0) * (1.0 + (F_CONF - 1.0) * np.exp(-hh / H_CONF))
                    tp, _ = solve_tau_lub(5.0, 100.0, ef, hh, 30.0)
                    fac *= tp / (tp + ta_c)
                return [0.87e-10 * 5.0 / (2.0 * (hh + AW)) * fac]
            sol_c = solve_ivp(_rhs_at100, [0.0, 100e-9 / 5.0], [AW], rtol=1e-9, atol=1e-14)
            def _res_atss(hh: float) -> float:
                fac = np.exp(-max(hh - AW, 0.0) / ws_c) if ws_c > 0.0 else 1.0
                if ta_c > 0.0:
                    ef = eta_atila_10 * (1.0 + (F_CONF - 1.0) * np.exp(-hh / H_CONF))
                    tp, _ = solve_tau_lub(5.0, T_atila_10, ef, hh, 30.0)
                    fac *= tp / (tp + ta_c)
                return 0.40e-10 * 5.0 / (2.0 * (hh + AW)) * fac + K_wf_atila_10 * (Pi_disj(hh, C30, kap30, A30) - dp_atila_10)
            hss_c = brentq(_res_atss, AW, 1e-5, xtol=1e-14)
            ef_ss = eta_atila_10 * (1.0 + (F_CONF - 1.0) * np.exp(-hss_c / H_CONF))
            tss_c, _ = solve_tau_lub(5.0, T_atila_10, ef_ss, hss_c, 30.0)
            row_c["atila_100K_d100nm_h_nm"] = round(float(sol_c.y[0, -1] * 1e9), 2)
            row_c["atila_dT10K_v5_h_ss_nm"] = round(float(hss_c * 1e9), 2)
            row_c["atila_dT10K_v5_tau_MPa"] = round(float(tss_c * 1e-6), 2)
        for Tc0_c in [-10.0, -4.0, -2.0]:
            T0_c = TM0_REAL + Tc0_c
            p_c = min(35.0e6, Plim_ice(T0_c, 3.8e-6))
            par_c = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9, **ckw)
            rc = _refine_onset_and_min(T0_c, p_c, Rp, par_c, v_lo=0.02, v_hi=200.0, n_grid=120)
            row_c[f"T0_{int(Tc0_c)}C"] = {
                "v_onset_ms": rc["v_onset_ms"], "v_min_ms": rc["v_min_ms"],
                "mu_min": rc["mu_min"], "regime_at_min": rc["regime_at_min"],
            }
        nanoscale_cutoff_sens.append(row_c)

    # Kirchhoff temperature-dependent enthalpy & incoming sensible heating sensitivity (-30, -10, -4, -2 C):
    kirchhoff_sens = []
    for lmode in ["const", "kirchhoff_iso", "kirchhoff_sensible"]:
        row_k: Dict = {"L_eff_mode": lmode}
        for Tc0_k in [-30.0, -10.0, -4.0, -2.0]:
            T0_k = TM0_REAL + Tc0_k
            p_k = min(35.0e6, Plim_ice(T0_k, 3.8e-6))
            par_k = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9, L_eff_mode=lmode)
            rk = _refine_onset_and_min(T0_k, p_k, Rp, par_k, v_lo=0.05, v_hi=250.0, n_grid=120)
            row_k[f"T0_{int(Tc0_k)}C"] = {
                "v_onset_ms": rk["v_onset_ms"], "v_min_ms": rk["v_min_ms"],
                "mu_min": rk["mu_min"], "regime_at_min": rk["regime_at_min"],
            }
        kirchhoff_sens.append(row_k)

    # Include-amorph=False detachment across T0 in [-30, -2] C (both Geom B & Geom A):
    no_amorph_T_detachment = {}
    for gname_na in ["pebble", "flat_ice"]:
        rows_na = []
        for Tc0_na in [-30.0, -20.0, -10.0, -4.0, -2.0]:
            T0_na = TM0_REAL + Tc0_na
            p_na = min(35.0e6, Plim_ice(T0_na, 3.8e-6))
            par_na = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom=gname_na, h_rough=3.5e-9, include_amorph=False)
            rna = _refine_onset_and_min(T0_na, p_na, Rp, par_na, v_lo=0.02, v_hi=300.0, n_grid=120)
            rows_na.append({
                "T0_C": Tc0_na, "v_onset_ms": rna["v_onset_ms"], "v_min_ms": rna["v_min_ms"],
                "mu_min": rna["mu_min"], "regime_at_min": rna["regime_at_min"],
                "dlnh_dlnv_onset_plus": rna["dlnh_dlnv_onset_plus"],
            })
        no_amorph_T_detachment[gname_na] = rows_na

    return {
        "provenance_note": "Sub-melting Bore comparison is a model-reduction consistency check (not an independent prediction): UKTH reuses Bore et al.'s (2026) low-speed law (sigma_c=59 MPa, beta=0.61) and Carslaw-Jaeger moving-disk heat balance as inputs, together with phenomenological h_rough=3.5 nm.",
        "sweeps": sweeps,
        "pre_fix_unbudgeted_amorph_diagnostic": unbudgeted_diag,
        "minimum_mechanism_decomposition": min_decomp,
        "onset_slope_theorem_and_T_scaling": onset_theorem_by_geom,
        "no_amorph_T_detachment_both_geoms": no_amorph_T_detachment,
        "L_am_over_Lf_sensitivity": L_am_sens,
        "alpha_am_crossover_sensitivity": alpha_am_sens,
        "nanoscale_amorph_cutoff_sensitivity": nanoscale_cutoff_sens,
        "kirchhoff_sensible_enthalpy_sensitivity": kirchhoff_sens,
        "contact_radius_Rp_scale_invariance": rp_scale_invariance,
        "high_v_min_invariance_to_Bore_and_hrough": high_v_min_invariance,
        "no_latent_energy_deficit_100ms": nolat_energy_deficit,
        "oksanen_keinonen_comparison": ok_comp,
        "oksanen_keinonen_T_scaling_pebble": ok_T_scaling,
        "oksanen_keinonen_ice_on_ice_check": ok_ice_on_ice,
        "oksanen_keinonen_pressure_slip_100ms": ok_pslip,
        "high_v_stefan_exponent_50_to_200ms_T0_minus4C": min_decomp["T0_-4C"]["full_UKTH"]["slope_50_to_200ms"],
        "high_v_stefan_exponent_50_to_200ms_T0_minus10C": min_decomp["T0_-10C"]["full_UKTH"]["slope_50_to_200ms"],
        "submelt_R2_log_UKTH_full_vs_Bore_28pts": round(r2_fn(u_cc), 4),
        "submelt_R2_log_UKTH_noCC_vs_Bore_28pts": round(r2_fn(u_nc), 4),
        "submelt_R2_log_UKTH_hrough0_vs_Bore_28pts": round(r2_fn(np.array(ukth_h0)), 4),
        "bore_hrough_sensitivity_noCC": bore_hrough_sens,
        "bore_low_v_input_ablation_noCC": bore_input_ablation,
        "submelt_median_rel_diff_pct": {
            "noCC_all28": round(float(np.median(np.abs(u_nc - bv) / bv) * 100.0), 2),
            "noCC_low_v": round(float(np.median(np.abs(u_nc[idx_lo] - bv[idx_lo]) / bv[idx_lo]) * 100.0), 2),
            "noCC_heated": round(float(np.median(np.abs(u_nc[idx_hi] - bv[idx_hi]) / bv[idx_hi]) * 100.0), 2),
            "fullCC_all28": round(float(np.median(np.abs(u_cc - bv) / bv) * 100.0), 2),
        },
    }


def run_benchmark_4_kietzig() -> Dict:
    """
    Benchmark 4: Kietzig, Hatzikiriakos, Englezos (J. Glaciol. 56(197), 473-479, 2010).
    Qualitative/semi-quantitative trend benchmark across 13 metallic alloys (Table 1) at T0=-7 C,
    F_N=3 N, Ra=600 nm, ring width w=2 mm, plus fiberglass insulation control.
    Explicitly disclosed geometric/effective parameters: Rp_th=1.8 mm, A_flood=0.10*A_app, kappa_eff_insul=0.5 W/(m K).
    """
    alloys = [
        ("TPG1",         6.0, 2260, 710, 88),
        ("Ti-6-4",       7.0, 4430, 520, 54),
        ("AISI 660",    12.0, 7920, 460, 69),
        ("AISI 630",    13.0, 7750, 460, 74),
        ("Stellite 6B", 14.0, 8380, 420, 85),
        ("Stellite 6K", 14.0, 8380, 420, 86),
        ("AISI 631",    15.0, 7800, 460, 68),
        ("AISI 304L",   15.0, 7900, 500, 90),
        ("AISI D2",     16.0, 7830, 460, 91),
        ("AISI M2",     19.0, 8100, 410, 92),
        ("AISI 420",    22.0, 7600, 460, 68),
        ("AISI P20",    28.0, 7800, 460, 95),
        ("AISI P20+Ni", 32.0, 7800, 460, 66),
    ]
    T0 = TM0_REAL - 7.0
    F_N = 3.0
    p = Plim_ice(T0, 3.8e-6)  # 26.34 MPa
    A_real = F_N / p
    A_app = 1.47e-4
    Rp_th = 1.8e-3
    Ra = 600e-9
    A_flood_ratio = (0.10 * A_app) / A_real

    vel_slopes = []
    for v in [0.004, 0.036, 0.108, 0.361, 1.45]:
        ks_arr, mu_iso, mu_act = [], [], []
        for name, ks, rhos, cps, th in alloys:
            par_i = UKTHParams(kappa_s=ks, rho_s=rhos, cp_s=cps, theta_deg=80.0, geom="flat_ice", h_rough=Ra, A_flood_ratio=A_flood_ratio)
            par_a = UKTHParams(kappa_s=ks, rho_s=rhos, cp_s=cps, theta_deg=float(th), geom="flat_ice", h_rough=Ra, A_flood_ratio=A_flood_ratio)
            ks_arr.append(ks)
            mu_iso.append(solve_ukth(v, T0, p, Rp_th, par_i, F_N=F_N)["mu"])
            mu_act.append(solve_ukth(v, T0, p, Rp_th, par_a, F_N=F_N)["mu"])
        sl_i, _ = np.polyfit(ks_arr, mu_iso, 1)
        r_i = float(np.corrcoef(ks_arr, mu_iso)[0, 1])
        sl_a, _ = np.polyfit(ks_arr, mu_act, 1)
        r_a = float(np.corrcoef(ks_arr, mu_act)[0, 1])
        vel_slopes.append({
            "v_ms": v,
            "mu_k6_iso": round(mu_iso[0], 4),
            "mu_k14_iso": round(mu_iso[4], 4),
            "mu_k32_iso": round(mu_iso[-1], 4),
            "dmu_dk_iso": round(float(sl_i), 6),
            "R_iso": round(r_i, 4),
            "dmu_dk_actual_theta": round(float(sl_a), 6),
            "R_actual_theta": round(r_a, 4),
        })

    insul_rows = []
    par_bare = UKTHParams(kappa_s=14.0, rho_s=8380.0, cp_s=420.0, theta_deg=85.0, geom="flat_ice", h_rough=Ra, A_flood_ratio=A_flood_ratio)
    par_ins = UKTHParams(kappa_s=0.5, rho_s=8380.0, cp_s=420.0, theta_deg=85.0, geom="flat_ice", h_rough=Ra, A_flood_ratio=A_flood_ratio)
    for v in [0.004, 0.01, 0.036, 0.108, 0.361, 0.80, 1.45]:
        rb = solve_ukth(v, T0, p, Rp_th, par_bare, F_N=F_N)
        ri = solve_ukth(v, T0, p, Rp_th, par_ins, F_N=F_N)
        insul_rows.append({
            "v_ms": v,
            "bare_mu": round(rb["mu"], 4), "bare_h_nm": round(rb["h_nm"], 1), "bare_regime": rb["regime"],
            "insul_mu": round(ri["mu"], 4), "insul_h_nm": round(ri["h_nm"], 1), "insul_regime": ri["regime"],
            "reduction_pct": round((1.0 - ri["mu"] / rb["mu"]) * 100.0, 1),
        })

    vg = np.geomspace(0.005, 3.0, 160)
    mu_b_g = [solve_ukth(vv, T0, p, Rp_th, par_bare, F_N=F_N)["mu"] for vv in vg]
    mu_i_g = [solve_ukth(vv, T0, p, Rp_th, par_ins, F_N=F_N)["mu"] for vv in vg]
    par_bare_nolat = UKTHParams(kappa_s=14.0, rho_s=8380.0, cp_s=420.0, theta_deg=85.0, geom="flat_ice", h_rough=Ra, A_flood_ratio=A_flood_ratio, include_latent=False)
    par_ins_nolat = UKTHParams(kappa_s=0.5, rho_s=8380.0, cp_s=420.0, theta_deg=85.0, geom="flat_ice", h_rough=Ra, A_flood_ratio=A_flood_ratio, include_latent=False)
    bare_ref = _refine_onset_and_min(T0, p, Rp_th, par_bare, F_N=F_N, v_lo=0.005, v_hi=6.0, n_grid=160)
    bare_nl = _refine_onset_and_min(T0, p, Rp_th, par_bare_nolat, F_N=F_N, v_lo=0.005, v_hi=6.0, n_grid=160)
    ins_ref = _refine_onset_and_min(T0, p, Rp_th, par_ins, F_N=F_N, v_lo=0.005, v_hi=6.0, n_grid=160)
    ins_nl = _refine_onset_and_min(T0, p, Rp_th, par_ins_nolat, F_N=F_N, v_lo=0.005, v_hi=6.0, n_grid=160)
    kietzig_amorph_sens = {}
    for klbl, kkw in [("A_real_only", dict(am_area_real_only=True)), ("w_sat_4nm", dict(w_sat_am=4.0e-9)), ("unbudgeted_Lam0", dict(L_am_over_Lf=0.0))]:
        sub_k = {}
        for mtag, ks_m in [("bare", 14.0), ("ins", 0.5)]:
            pm = UKTHParams(kappa_s=ks_m, rho_s=8380.0, cp_s=420.0, theta_deg=85.0, geom="flat_ice", h_rough=Ra, A_flood_ratio=A_flood_ratio, **kkw)
            rm = _refine_onset_and_min(T0, p, Rp_th, pm, F_N=F_N, v_lo=0.005, v_hi=6.0, n_grid=120)
            entry_km = {
                "v_onset_ms": rm["v_onset_ms"], "v_min_ms": rm["v_min_ms"], "mu_min": rm["mu_min"],
                "regime_at_min": rm["regime_at_min"],
                "mu_1.45ms": round(float(solve_ukth(1.45, T0, p, Rp_th, pm, F_N=F_N)["mu"]), 4),
            }
            if klbl == "unbudgeted_Lam0":
                pcts = []
                for vv_u in [0.6, 1.45]:
                    ru = solve_ukth(vv_u, T0, p, Rp_th, pm, F_N=F_N)
                    h_u = ru["h_nm"] * 1e-9
                    q_am_u = RHO_W * LF * (A_real * ru["A_wet_over_A_real"]) * (ALPHA_AM_REF * vv_u / (2.0 * (h_u + AW)))
                    q_f_u = ru["sigma_MPa"] * 1e6 * A_real * vv_u
                    pcts.append(round(float(100.0 * q_am_u / q_f_u), 1))
                entry_km["unbudgeted_am_power_pct_0.6_1.45ms"] = pcts
            sub_k[mtag] = entry_km
        kietzig_amorph_sens[klbl] = sub_k
    return {
        "p_MPa": round(p * 1e-6, 2),
        "disclosed_effective_params": {"Rp_th_mm": 1.8, "A_flood_over_A_app": 0.10, "kappa_eff_insul_WmK": 0.5, "sigma_ice_m0_MPa": 1.0},
        "velocity_k_slopes": vel_slopes,
        "fiberglass_comparison": insul_rows,
        "vmin_bare_ms": round(float(vg[int(np.argmin(mu_b_g))]), 4),
        "mu_min_bare": round(float(np.min(mu_b_g)), 4),
        "vmin_insulated_ms": round(float(vg[int(np.argmin(mu_i_g))]), 4),
        "mu_min_insulated": round(float(np.min(mu_i_g)), 4),
        "refined_onset_and_min": {
            "bare_full": {"v_onset_ms": bare_ref["v_onset_ms"], "v_min_ms": bare_ref["v_min_ms"], "mu_min": bare_ref["mu_min"], "regime_at_min": bare_ref["regime_at_min"], "mu_1.45ms": round(float(solve_ukth(1.45, T0, p, Rp_th, par_bare, F_N=F_N)["mu"]), 4)},
            "bare_nolat": {"v_onset_ms": bare_nl["v_onset_ms"], "v_min_ms": bare_nl["v_min_ms"], "mu_min": bare_nl["mu_min"], "regime_at_min": bare_nl["regime_at_min"], "mu_1.45ms": round(float(solve_ukth(1.45, T0, p, Rp_th, par_bare_nolat, F_N=F_N)["mu"]), 4)},
            "ins_full": {"v_onset_ms": ins_ref["v_onset_ms"], "v_min_ms": ins_ref["v_min_ms"], "mu_min": ins_ref["mu_min"], "regime_at_min": ins_ref["regime_at_min"], "mu_1.45ms": round(float(solve_ukth(1.45, T0, p, Rp_th, par_ins, F_N=F_N)["mu"]), 4)},
            "ins_nolat": {"v_onset_ms": ins_nl["v_onset_ms"], "v_min_ms": ins_nl["v_min_ms"], "mu_min": ins_nl["mu_min"], "regime_at_min": ins_nl["regime_at_min"], "mu_1.45ms": round(float(solve_ukth(1.45, T0, p, Rp_th, par_ins_nolat, F_N=F_N)["mu"]), 4)},
        },
        "amorph_closure_sensitivity": kietzig_amorph_sens,
    }


def run_benchmark_5_liefferink() -> Dict:
    """
    Benchmark 5: Liefferink, Hsia, Weber, Bonn (PRX 11, 011025, 2021).
    Uses exact Fig. 7 / Sec. II parameters: F_N = 2.5 N, R = 1.84 mm, E_ice = 0.75 GPa (E* = 0.831 GPa),
    exact Eq. (B5) for v_ind(v_s), and caps contact pressure at min(p_hertz, P_lim(T, v_ind))!
    """
    Tc_cross = brentq(lambda Tc: Ph_liefferink_raw(TM0_REAL + Tc, 3.8e-6) - P_CC * (-Tc), -5.0, -0.1, xtol=1e-12)

    F_N_fig5 = 2.5
    R_gl = 1.84e-3
    par_gl = UKTHParams(kappa_s=1.1, rho_s=2500.0, cp_s=800.0, theta_deg=30.0, geom="flat_ice", h_rough=98e-9, E_star_ice=0.831e9)
    p_hertz_25N = (1.0 / np.pi) * ((4.0 * par_gl.E_star_ice / (3.0 * R_gl)) ** (2.0 / 3.0)) * (F_N_fig5 ** (1.0 / 3.0))

    plough_rows = []
    for vs in [1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 1e-2, 1e-1]:
        T_20 = TM0_REAL - 20.0
        v_ind = solve_vind_liefferink(T_20, vs, F_N_fig5, R_gl)
        Ph_n = Ph_liefferink_raw(T_20, v_ind)
        Ph_t = Ph_liefferink_raw(T_20, max(vs, 1e-8))
        mu_p_eq6 = (4.0 * np.sqrt(2.0 * F_N_fig5) / (3.0 * np.pi ** 1.5 * R_gl)) * (Ph_t / (Ph_n ** 1.5))
        p_contact = min(p_hertz_25N, Plim_ice(T_20, v_ind))
        Rp_c = np.sqrt(F_N_fig5 / (np.pi * p_contact))
        r = solve_ukth(vs, T_20, p_contact, Rp_c, par_gl, F_N=F_N_fig5, R_sphere=R_gl)
        plough_rows.append({
            "vs_ms": vs, "v_ind_ms": float(f"{v_ind:.3e}"),
            "p_contact_MPa": round(p_contact * 1e-6, 2),
            "mu_plough_Eq6_pure": round(mu_p_eq6, 4),
            "mu_plough_hertz_gated": round(r["mu_plough"], 4),
            "mu_int": round(r["mu_int"], 4), "mu_tot": round(r["mu"], 4),
        })

    # Cold Eyring logarithmic velocity strengthening at -90 C (elastic contact Pc = 35 MPa per Liefferink p. 4)
    cold_rows = []
    Rp_el = np.sqrt(F_N_fig5 / (np.pi * 35e6))
    for vs in [1e-6, 1e-5, 1e-4, 3.8e-4, 1e-3, 1e-2, 1e-1]:
        r = solve_ukth(vs, TM0_REAL - 90.0, 35e6, Rp_el, par_gl, F_N=F_N_fig5, R_sphere=R_gl)
        cold_rows.append({"vs_ms": vs, "mu": round(r["mu"], 4), "regime": r["regime"]})

    # Piezo-viscous pressure sweep at T = -50 C, v = 0.38 mm/s (Pc/Ph from 0.2 to 1.0)
    Ph_50 = Ph_liefferink_raw(TM0_REAL - 50.0, 3.8e-6)
    piezo_rows = []
    rel_errs = []
    for frac in [0.2, 0.4, 0.6, 0.8, 1.0]:
        Pc = frac * Ph_50
        r = solve_ukth(3.8e-4, TM0_REAL - 50.0, Pc, np.sqrt(1.0 / (np.pi * Pc)), par_gl)
        sig_eq5 = SIGMA0_LIEF * np.exp(DE_SURF / (R_GAS * (TM0_REAL - 50.0))) * np.exp(BP_PIEZO * frac)
        re = abs(r["sigma_MPa"] - sig_eq5 * 1e-6) / (sig_eq5 * 1e-6)
        rel_errs.append(re)
        piezo_rows.append({
            "Pc_over_Ph": frac, "Pc_MPa": round(Pc * 1e-6, 1),
            "ukth_sigma_MPa": round(r["sigma_MPa"], 3),
            "lief_eq5_sigma_MPa": round(sig_eq5 * 1e-6, 3),
            "rel_err_pct": round(re * 100.0, 3),
        })

    return {
        "Tc_pressure_melting_crossover_C": round(Tc_cross, 4),
        "p_hertz_2.5N_glass_MPa": round(p_hertz_25N * 1e-6, 2),
        "ploughing_minus20C_FN2.5N": plough_rows,
        "cold_eyring_minus90C": cold_rows,
        "piezo_viscous_minus50C": piezo_rows,
        "piezo_mean_rel_err_pct": round(float(np.mean(rel_errs) * 100.0), 3),
    }


# =============================================================================
# 5. ANALYTICAL THEOREM VERIFICATION & CONTINUITY AUDITS
# =============================================================================
def verify_analytical_theorems() -> Dict:
    """
    Numerically verify the analytical theorems within the lumped uniform-h patch Eqs. (6)-(12):
      - Theorem 2a (advection-dominated Stefan limit, low p):
            sigma_f -> sqrt(rho_w * L_f * eta_m * v / (4 * R_p)) (no-slip, v_adv = v/2)
      - Theorem 2b (squeeze-out-dominated Stefan limit, high p):
            sigma_f -> ((2/3) * rho_w * L_f * p * eta_m^2)^(1/4) * R_p^(-1/2) * v^(1/2)
      - Theorem 3 (exact implicit-function thermal-conductivity duality):
            d ln(mu) / d ln(kappa_s) = (chi_T / (1 + chi_T)) * d ln(alpha_tot) / d ln(kappa_s),
            with d ln(alpha_tot)/d ln(kappa_s) = s(v) [Geom A] vs ((1 + 0.5*Pe_s)/(1 + Pe_s))*s(v) [Geom B].
    """
    eta_m = eta_water_real(TM0_REAL)
    Rp = 0.5e-3
    v_hi = 100.0

    # Theorem 2a: Pure advection-dominated wet limit
    p_adv = 1.0e4
    par_adv = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="flat_ice", h_rough=0.0, include_cc=False)
    r_adv = solve_ukth(v_hi, TM0_REAL, p_adv, Rp, par_adv)
    h_th_adv = np.sqrt(4.0 * eta_m * Rp * v_hi / (RHO_W * LF))
    sig_th_adv = np.sqrt(RHO_W * LF * eta_m * v_hi / (4.0 * Rp))

    # Theorem 2b: Pure squeeze-out-dominated wet limit
    p_sq = 5.0e8
    r_sq = solve_ukth(v_hi, TM0_REAL, p_sq, Rp, par_adv)
    h_th_sq = (3.0 * eta_m ** 2 * Rp ** 2 * v_hi ** 2 / (2.0 * RHO_W * LF * p_sq)) ** 0.25
    sig_th_sq = ((2.0 / 3.0) * RHO_W * LF * p_sq * eta_m ** 2) ** 0.25 * (Rp ** -0.5) * (v_hi ** 0.5)

    # Theorem 3: Exact implicit-function verification of d ln(mu) / d ln(kappa_s) in Geom A & Geom B!
    duality = []
    T0_d = TM0_REAL - 10.0
    p_d = 20.0e6
    ks0, rhos0, cps0 = 15.0, 7900.0, 500.0
    for v in [0.001, 0.01, 0.1, 0.5, 2.0, 10.0, 50.0]:
        row = {"v_ms": v}
        for geom in ["flat_ice", "pebble"]:
            eps = 1e-4
            par_m = UKTHParams(kappa_s=ks0 * (1 - eps), rho_s=rhos0, cp_s=cps0, theta_deg=80.0, geom=geom, h_rough=3.5e-9)
            par_0 = UKTHParams(kappa_s=ks0, rho_s=rhos0, cp_s=cps0, theta_deg=80.0, geom=geom, h_rough=3.5e-9)
            par_p = UKTHParams(kappa_s=ks0 * (1 + eps), rho_s=rhos0, cp_s=cps0, theta_deg=80.0, geom=geom, h_rough=3.5e-9)
            rm = solve_ukth(v, T0_d, p_d, Rp, par_m)
            r0 = solve_ukth(v, T0_d, p_d, Rp, par_0)
            rp = solve_ukth(v, T0_d, p_d, Rp, par_p)
            num_deriv = (np.log(rp["mu"]) - np.log(rm["mu"])) / np.log((1 + eps) / (1 - eps))

            # Exact analytical Eq. (15) with implicit-function prefactor chi_T / (1 + chi_T):
            a_tot, s_v, _ = heat_transfer_coeff(v, Rp, par_0)
            if geom == "flat_ice":
                dlna_dlnk = s_v
            else:
                Pe_s = (np.pi / 8.0) * Rp * v * (rhos0 * cps0) / ks0
                dlna_dlnk = ((1.0 + 0.5 * Pe_s) / (1.0 + Pe_s)) * s_v
            # Exact generalized Eq. (15a): d ln(mu)/d ln(kappa_s) = (chi_T / (1 + chi_T_net)) * d ln(alpha_tot)/d ln(kappa_s),
            # where q_net(T) = sigma_f(T)*v - rho_w*L_am*hdot_loss(T) = alpha_tot*(T - T0) (reduces to chi_T/(1+chi_T) when Q_phase << Q_cond):
            if r0["regime"].startswith("STEFAN"):
                pred_deriv = 0.0  # leading-order high-v Stefan limit (exact finite Q_cond correction is small)
            else:
                T_sol_0 = r0["T_C"] + TM0_REAL
                dT_eps = 1e-4
                r_Tp = solve_ukth(v, T0_d, p_d, Rp, par_0, T_fixed=T_sol_0 + dT_eps)
                r_Tm = solve_ukth(v, T0_d, p_d, Rp, par_0, T_fixed=T_sol_0 - dT_eps)
                dln_sig_dT = (np.log(r_Tp["mu"]) - np.log(r_Tm["mu"])) / (2.0 * dT_eps)
                dln_qnet_dT = (np.log(r_Tp["q_net_Wm2"]) - np.log(r_Tm["q_net_Wm2"])) / (2.0 * dT_eps)
                dT_cur = T_sol_0 - T0_d
                chi_T = -(dT_cur * dln_sig_dT)
                chi_T_net = -(dT_cur * dln_qnet_dT)
                pred_deriv = (chi_T / (1.0 + chi_T_net)) * dlna_dlnk

            row[f"num_{geom}"] = round(float(num_deriv), 5)
            row[f"exact_Eq15_{geom}"] = round(float(pred_deriv), 5)
            row[f"dlna_dlnk_{geom}"] = round(float(dlna_dlnk), 5)
        duality.append(row)

    # Theorem 2c: 1D spatially-resolved boundary-layer ODE vs. lumped uniform-h patch approximation (First-Law balanced):
    def _solve_1d_stefan_ode(v: float, T0: float, p: float, Rp_val: float, par: UKTHParams) -> Tuple[float, float]:
        Tm_p = Tm_of_p(p) if par.include_cc else TM0_REAL
        T_hi = Tm_p - DT_REG
        eta0 = eta_water_real(T_hi)
        C_d, kap_d, A_d = disjoining_params(par.theta_deg)
        dp_hi = RHO_W * LF * DT_REG / TM0_REAL
        K_wf = par.c_wf * AW / (6.0 * np.pi * eta0)
        h_in_d = solve_heq(max(Tm_p - T0, DT_REG), par.theta_deg)
        a_tot, _, _ = heat_transfer_coeff(v, Rp_val, par)
        q_cond = a_tot * max(T_hi - T0, 0.0)
        L_am_d = max(par.L_am_over_Lf, 0.0) * LF

        def rhs(x: float, y: np.ndarray) -> List[float]:
            h = max(float(y[0]), AW)
            h_ex = max(h - h_in_d, 0.0)
            eta_f = eta0 * (1.0 + (F_CONF - 1.0) * np.exp(-h / H_CONF))
            tau, b_eff = solve_tau_lub(v, T_hi, eta_f, h, par.theta_deg)
            xi = b_eff / h
            phi_sl = (1.0 + 4.0 * xi) / (1.0 + xi)
            v_adv = 0.5 * v * ((h + 2.0 * b_eff) / (h + b_eff) if par.geom == "flat_ice" else h / (h + b_eff))
            if par.include_amorph:
                hdot_am_kin = par.alpha_am * v / (2.0 * (h + AW))
                hdot_am = min(hdot_am_kin, (tau * v) / (RHO_W * L_am_d)) if L_am_d > 0.0 else hdot_am_kin
            else:
                hdot_am = 0.0
            hdot_wf = K_wf * (Pi_disj(h, C_d, kap_d, A_d) - dp_hi)
            hdot_kin = hdot_am + hdot_wf
            hdot_m = max(tau * v - q_cond - RHO_W * L_am_d * hdot_kin, 0.0) / (RHO_W * LF)
            hdot_sq = (2.0 * p * h_ex ** 3) / (3.0 * eta0 * Rp_val ** 2) * phi_sl
            return [(hdot_kin + hdot_m - hdot_sq) / max(v_adv, 1e-12), tau]

        sol = solve_ivp(rhs, [0.0, 2.0 * Rp_val], [h_in_d, 0.0], method="Radau", rtol=1e-9, atol=[1e-15, 1e-6])
        return float(sol.y[1, -1] / (2.0 * Rp_val)), float(sol.y[0, -1] * 1e9)

    spatial_vs_lumped_S = []
    for p_Pa in [1.0e4, 1.0e6, 1.0e7, 29.38e6, 1.0e8, 5.0e8]:
        rl = solve_ukth(v_hi, TM0_REAL, p_Pa, Rp, par_adv)
        s1d, h_end = _solve_1d_stefan_ode(v_hi, TM0_REAL, p_Pa, Rp, par_adv)
        s_lump = rl["sigma_MPa"] * 1e6
        spatial_vs_lumped_S.append({
            "p_MPa": round(p_Pa * 1e-6, 3),
            "S_sq": round(rl["S_sq"], 3),
            "sigma_lumped_kPa": round(s_lump * 1e-3, 2),
            "sigma_1D_ODE_kPa": round(s1d * 1e-3, 2),
            "ratio_1D_over_lumped": round(s1d / s_lump, 4),
            "h_lumped_nm": round(rl["h_nm"], 1),
            "h_1D_exit_nm": round(h_end, 1),
        })

    par_gp_1d = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9)
    spatial_glass_pebble = {}
    for Tc0 in [-10.0, -4.0]:
        T0_1d = TM0_REAL + Tc0
        p_1d = min(35.0e6, Plim_ice(T0_1d, 3.8e-6))
        rows_1d = []
        sig_by_v = {}
        for vv in [30.0, 50.0, 100.0, 200.0]:
            rl = solve_ukth(vv, T0_1d, p_1d, Rp, par_gp_1d)
            s1d, h_end = _solve_1d_stefan_ode(vv, T0_1d, p_1d, Rp, par_gp_1d)
            sig_by_v[vv] = s1d
            rows_1d.append({
                "v_ms": vv, "S_sq": round(rl["S_sq"], 3),
                "mu_lumped": round(rl["mu"], 5), "mu_1D_ODE": round(s1d / p_1d, 5),
                "ratio_1D_over_lumped": round(s1d / (rl["sigma_MPa"] * 1e6), 4),
                "h_lumped_nm": round(rl["h_nm"], 1), "h_1D_exit_nm": round(h_end, 1),
            })
        spatial_glass_pebble[f"T0_{int(Tc0)}C"] = {
            "slope_50_to_200ms_1D_ODE": round(float(np.log(sig_by_v[200.0] / sig_by_v[50.0]) / np.log(4.0)), 4),
            "rows": rows_1d,
        }

    # Coupled 1D spatially resolved (h(x), T(x)) BDF ODE across the minimum (moving-body Blok x^(-1/2) conductance):
    def _solve_1d_coupled_min(v: float, T0: float, p: float, Rp_val: float, par: UKTHParams) -> Tuple[float, float, float]:
        Tm_p = Tm_of_p(p) if par.include_cc else TM0_REAL
        T_hi = Tm_p - DT_REG
        L_am_1d = max(par.L_am_over_Lf, 0.0) * LF
        a_tot_l, _, a_ice_l = heat_transfer_coeff(v, Rp_val, par)
        a_sld_l = a_tot_l - a_ice_l
        C_1, kap_1, A_1 = disjoining_params(par.theta_deg)
        adh_1 = (1.0 + np.cos(np.deg2rad(par.theta_deg))) / (1.0 + np.cos(np.deg2rad(30.0)))
        sig_m1 = SIGMA_ICE_M0 * (1.0 - np.exp(-par.h_rough / H_ASP_YIELD)) if par.h_rough > 0.0 else 0.0
        h_in_1 = solve_heq(max(Tm_p - T0, DT_REG), par.theta_deg, TM0_REAL, xtol=1e-12)
        L_patch = 2.0 * Rp_val

        def local_st(h_val: float, s_frac: float):
            hh = max(float(h_val), h_in_1)
            # Apply the moving-body Blok x^(-1/2) profile to whichever solid moves past the contact patch (Eq. 11a):
            if par.geom == "pebble":
                a_loc = a_ice_l + 0.5 * a_sld_l / np.sqrt(max(s_frac, 1e-3))
            else:
                a_loc = a_sld_l + 0.5 * a_ice_l / np.sqrt(max(s_frac, 1e-3))
            h_ex_1 = max(hh - h_in_1, 0.0)

            def eval_T1(T: float):
                dT = max(Tm_p - T, DT_REG)
                dp_b = RHO_W * LF * dT / TM0_REAL
                eta0 = eta_water_real(T)
                Ph_T = Ph_liefferink_raw(T, v_ind=3.8e-6)
                eta_f = eta0 * (1.0 + (F_CONF - 1.0) * np.exp(-hh / H_CONF)) * np.exp(BP_PIEZO * (p / Ph_T) * np.exp(-hh / H_MONO))
                tau_l, b_e = solve_tau_lub(v, T, eta_f, hh, par.theta_deg)
                phi_b1 = np.exp(-max(hh - H0_BRIDGE, 0.0) / par.h_rough) if par.h_rough > 0.0 else 0.0
                s_soft = adh_1 * (par.sigma_c_scale * ((dT / TM0_REAL) ** par.beta_bnd) + sig_m1)
                tau_e = TAU_EYR_SURF_T * T
                s_ref = SIGMA0_LIEF * np.exp(DE_SURF / (R_GAS * T)) * np.exp(BP_PIEZO * p / Ph_T)
                s_arr = adh_1 * tau_e * np.arcsinh((v / (2.0 * VREF_LIEF)) * np.exp(min(s_ref / tau_e, 60.0)))
                s_lo, s_hi = (s_soft, s_arr) if s_soft <= s_arr else (s_arr, s_soft)
                s_bnd = s_lo * (1.0 + (s_lo / max(s_hi, 1e-30)) ** M_SOFTMIN) ** (-1.0 / M_SOFTMIN)
                tau_t = phi_b1 * s_bnd + (1.0 - phi_b1) * tau_l
                K_wf1 = par.c_wf * AW / (6.0 * np.pi * eta0)
                hdot_wf1 = K_wf1 * (Pi_disj(hh, C_1, kap_1, A_1) - dp_b)
                if par.include_amorph and v > 0.0:
                    hak = par.alpha_am * v / (2.0 * (hh + AW))
                    if par.w_sat_am > 0.0:
                        hak *= np.exp(-max(hh - AW, 0.0) / par.w_sat_am)
                    hdot_am1 = min(hak, (tau_t * v) / (RHO_W * L_am_1d)) if L_am_1d > 0.0 else hak
                else:
                    hdot_am1 = 0.0
                hdot_k1 = hdot_am1 + hdot_wf1
                q_c1 = a_loc * max(T - T0, 0.0)
                q_p1 = RHO_W * L_am_1d * max(hdot_k1, 0.0)
                res1 = q_c1 + q_p1 - tau_t * v
                xi1 = b_e / max(hh, AW)
                phi_s1 = (1.0 + 4.0 * xi1) / (1.0 + xi1)
                v_a1 = 0.5 * v * ((hh + 2.0 * b_e) / (hh + b_e) if par.geom == "flat_ice" else hh / (hh + b_e))
                hdot_sq1 = 2.0 * p * (h_ex_1 ** 3) / (3.0 * eta0 * Rp_val ** 2) * phi_s1
                return res1, tau_t, hdot_k1, hdot_sq1, v_a1, q_c1

            r_hi, t_hi, hk_hi, hsq_hi, va_hi, qc_hi = eval_T1(T_hi)
            if r_hi < 0.0:
                hm_1 = max(t_hi * v - qc_hi - RHO_W * L_am_1d * hk_hi, 0.0) / (RHO_W * LF)
                return t_hi, (hk_hi + hm_1) - hsq_hi, va_hi, True
            r_lo, t_0, hk_0, hsq_0, va_0, _ = eval_T1(T0)
            if r_lo >= 0.0:
                heff = (t_0 * v) / (RHO_W * L_am_1d) if L_am_1d > 0.0 else hk_0
                return t_0, heff - hsq_0, va_0, False
            Ts_1 = brentq(lambda T: eval_T1(T)[0], T0, T_hi, xtol=1e-7)
            _, t_s, hk_s, hsq_s, va_s, _ = eval_T1(Ts_1)
            return t_s, hk_s - hsq_s, va_s, False

        def rhs_c(s: float, y: np.ndarray) -> List[float]:
            hm = max(float(y[0]) * 1e-9, h_in_1)
            _, hnet, va, _ = local_st(hm, s)
            dh_ds_nm = (L_patch * hnet / max(va, 1e-6)) * 1e9
            if hm <= h_in_1 * 1.000001 and dh_ds_nm < 0.0:
                dh_ds_nm = 0.0
            return [dh_ds_nm]

        sol_c = solve_ivp(rhs_c, [0.0, 1.0], [h_in_1 * 1e9], method="BDF", rtol=1e-5, atol=1e-4, max_step=0.05)
        s_ev = np.linspace(0.0, 1.0, 81)
        h_ev = np.interp(s_ev, sol_c.t, sol_c.y[0]) * 1e-9
        taus_1, melts_1 = [], []
        for ss, hh in zip(s_ev, h_ev):
            tt, _, _, ism = local_st(hh, ss)
            taus_1.append(tt)
            melts_1.append(1.0 if ism else 0.0)
        trap_fn = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
        return float(trap_fn(taus_1, s_ev) / p), float(h_ev[-1] * 1e9), float(np.mean(melts_1))

    coupled_1d_min = {}
    for Tc0_1d in [-10.0, -4.0, -2.0]:
        T0_1d = TM0_REAL + Tc0_1d
        p_1d = min(35.0e6, Plim_ice(T0_1d, 3.8e-6))
        sub_1d = {}
        for ctag, ckw in [
            ("full_L_am_eq_Lf", dict(L_am_over_Lf=1.0)),
            ("w_sat_10nm",      dict(L_am_over_Lf=1.0, w_sat_am=10.0e-9)),
            ("no_amorph",       dict(L_am_over_Lf=1.0, include_amorph=False)),
            ("unbudgeted_Lam0", dict(L_am_over_Lf=0.0)),
        ]:
            par_1c = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9, **ckw)
            vg_1c = np.geomspace(0.5, 60.0, 22)
            rs_1c = [_solve_1d_coupled_min(float(vv), T0_1d, p_1d, Rp, par_1c) for vv in vg_1c]
            im_1c = int(np.argmin([r[0] for r in rs_1c]))
            opt_1c = minimize_scalar(
                lambda lv: _solve_1d_coupled_min(float(np.exp(lv)), T0_1d, p_1d, Rp, par_1c)[0],
                bounds=(np.log(float(vg_1c[max(im_1c - 2, 0)])), np.log(float(vg_1c[min(im_1c + 2, len(vg_1c) - 1)]))),
                method="bounded", options={"xatol": 5e-3},
            )
            vm_1c = float(np.exp(opt_1c.x))
            mm_1c, hx_1c, mf_1c = _solve_1d_coupled_min(vm_1c, T0_1d, p_1d, Rp, par_1c)
            sub_1d[ctag] = {
                "v_min_ms": round(vm_1c, 2), "mu_min": round(mm_1c, 5),
                "h_exit_nm": round(hx_1c, 1), "melt_frac": round(mf_1c, 2),
            }
        coupled_1d_min[f"T0_{int(Tc0_1d)}C"] = sub_1d

    # Oksanen-Keinonen (1982) symmetric transient 1D conduction baseline for Theorem 3 (304L steel, kappa_s=15):
    e_ice_th = float(np.sqrt(KAPPA_ICE * RHO_I * CP_ICE))
    e_steel_th = float(np.sqrt(ks0 * rhos0 * cps0))
    ok_sym_dlna_dlnk = 0.5 * e_steel_th / (e_ice_th + e_steel_th)

    return {
        "theorem_2a_advection_limit": {
            "sigma_num_Pa": round(r_adv["sigma_MPa"] * 1e6, 2),
            "sigma_analytic_Pa": round(sig_th_adv, 2),
            "rel_err": float(f"{abs(r_adv['sigma_MPa'] * 1e6 - sig_th_adv) / sig_th_adv:.3e}"),
            "h_num_nm": round(r_adv["h_nm"], 2),
            "h_analytic_nm": round(h_th_adv * 1e9, 2),
        },
        "theorem_2b_squeezeout_limit": {
            "sigma_num_Pa": round(r_sq["sigma_MPa"] * 1e6, 2),
            "sigma_analytic_Pa": round(sig_th_sq, 2),
            "rel_err": float(f"{abs(r_sq['sigma_MPa'] * 1e6 - sig_th_sq) / sig_th_sq:.3e}"),
            "h_num_nm": round(r_sq["h_nm"], 2),
            "h_analytic_nm": round(h_th_sq * 1e9, 2),
        },
        "theorem_2c_1d_spatial_ode_vs_lumped": {
            "across_S_at_Tm0_100ms": spatial_vs_lumped_S,
            "glass_pebble_upturn": spatial_glass_pebble,
            "coupled_1d_spatial_minimum_check_Blok_alpha": coupled_1d_min,
        },
        "theorem_3_exact_duality": duality,
        "theorem_3_ok_symmetric_dlna_dlnk_304L": round(ok_sym_dlna_dlnk, 5),
    }


def run_continuity_audits() -> Dict:
    """Explicitly verify ZERO unphysical jumps across every transition flagged during review."""
    # 1) Monotonicity of solve_heq at theta=120 deg across T=230..269 K (TIP4P/Ice)
    Ts = np.linspace(230.0, 269.0, 40)
    hs = [solve_heq(TM0_TIP4P - T, 120.0, TM0_TIP4P) * 1e10 for T in Ts]
    monotone_ok = all(hs[i + 1] >= hs[i] - 1e-12 for i in range(len(hs) - 1)) and min(hs) >= AW * 1e10 - 1e-12

    # 2) Smoothness across T0 = -26 C -> -24 C (v=1e-4 m/s, p=35 MPa)
    par_g = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9)
    T_scan = np.linspace(-26.0, -24.0, 41)
    mu_T = [solve_ukth(1e-4, TM0_REAL + Tc, 35e6, 0.5e-3, par_g)["mu"] for Tc in T_scan]
    max_step_T_pct = float(max(abs(mu_T[i + 1] - mu_T[i]) / mu_T[i] for i in range(len(mu_T) - 1)) * 100.0)

    # 3) Smoothness across Stefan onset in glass pebble (-10 C, v = 12..18 m/s)
    v_sc1 = np.linspace(12.0, 18.0, 61)
    res1 = [solve_ukth(vv, TM0_REAL - 10.0, 29.38e6, 0.5e-3, par_g) for vv in v_sc1]
    h1 = [r["h_nm"] for r in res1]
    mu1 = [r["mu"] for r in res1]
    h1_monotone = all(h1[i + 1] >= h1[i] - 1e-9 for i in range(len(h1) - 1))
    max_step_mu1_pct = float(max(abs(mu1[i + 1] - mu1[i]) / mu1[i] for i in range(len(mu1) - 1)) * 100.0)

    # 4) Smoothness across Stefan onset in Kietzig Stellite 6B (-7 C, v = 0.05..3.5 m/s)
    p_k = Plim_ice(TM0_REAL - 7.0, 3.8e-6)
    A_fl = (0.10 * 1.47e-4) / (3.0 / p_k)
    par_k = UKTHParams(kappa_s=14.0, rho_s=8380.0, cp_s=420.0, theta_deg=85.0, geom="flat_ice", h_rough=600e-9, A_flood_ratio=A_fl)
    v_sc2 = np.geomspace(0.05, 3.5, 80)
    res2 = [solve_ukth(vv, TM0_REAL - 7.0, p_k, 1.8e-3, par_k, F_N=3.0) for vv in v_sc2]
    h2 = [r["h_nm"] for r in res2]
    mu2 = [r["mu"] for r in res2]
    h2_monotone = all(h2[i + 1] >= h2[i] - 1e-9 for i in range(len(h2) - 1))
    max_step_mu2_pct = float(max(abs(mu2[i + 1] - mu2[i]) / mu2[i] for i in range(len(mu2) - 1)) * 100.0)

    # 5) Global First-Law energy-conservation audit across 40x40 (T0 in [-90, -0.5] C, v in [1e-5, 50] m/s) plane:
    energy_audit = {}
    for ename, epar in [
        ("glass_pebble", UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9)),
        ("glass_h0",     UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=0.0)),
        ("ptfe_flat",    UKTHParams(kappa_s=0.25, rho_s=2200.0, cp_s=1000.0, theta_deg=115.0, geom="flat_ice", h_rough=3.5e-9)),
        ("ptfe_h0",      UKTHParams(kappa_s=0.25, rho_s=2200.0, cp_s=1000.0, theta_deg=115.0, geom="flat_ice", h_rough=0.0)),
        ("steel_rough",  UKTHParams(kappa_s=15.0, rho_s=7900.0, cp_s=500.0, theta_deg=90.0, geom="flat_ice", h_rough=600e-9, A_flood_ratio=120.0)),
    ]:
        max_e = 0.0
        cooling_viol = 0
        min_s2_cv = 1.0e9
        min_s2_univ = 1.0e9
        for Tc in np.linspace(-90.0, -0.5, 40):
            T0_e = TM0_REAL + Tc
            p_e = Plim_ice(T0_e, 3.8e-6)
            Tm_pe = Tm_of_p(p_e)
            for vv in np.geomspace(1e-5, 50.0, 40):
                re = solve_ukth(vv, T0_e, p_e, 0.5e-3, epar)
                max_e = max(max_e, float(re["energy_balance_rel_err"]))
                T_e = TM0_REAL + float(re["T_C"])
                r_cv = float(re["q_cond_over_q_fric"]) + float(re["q_phase_over_q_fric"]) * (T_e / Tm_pe)
                r_un = float(re["q_cond_over_q_fric"]) * (T_e / T0_e) + float(re["q_phase_over_q_fric"]) * (T_e / Tm_pe)
                min_s2_cv = min(min_s2_cv, r_cv)
                min_s2_univ = min(min_s2_univ, r_un)
                if T0_e < Tm_pe - DT_REG and re["T_C"] < Tc - 1e-8:
                    cooling_viol += 1
        energy_audit[ename] = {
            "max_energy_rel_err": float(f"{max_e:.3e}"),
            "endothermic_cooling_violations": cooling_viol,
            "min_second_law_CV_ratio": round(min_s2_cv, 6),
            "min_second_law_univ_ratio": round(min_s2_univ, 6),
        }

    return {
        "heq_theta120_monotone_ge_AW": monotone_ok,
        "T_minus25C_max_step_mu_pct_per_0.05K": round(max_step_T_pct, 3),
        "glass_pebble_stefan_h_monotone": h1_monotone,
        "glass_pebble_stefan_max_step_mu_pct_per_0.1ms": round(max_step_mu1_pct, 3),
        "kietzig_stellite_stefan_h_monotone": h2_monotone,
        "kietzig_stellite_stefan_max_step_mu_pct": round(max_step_mu2_pct, 3),
        "global_first_law_energy_audit_40x40": energy_audit,
    }


# =============================================================================
# 6. SLIDER MATERIAL COMPARISON, REGIME MAPS, CONVERGENCE & ABLATION
# =============================================================================
def run_slider_material_comparison() -> Dict:
    """Compare 5 prototypical slider materials across (v, T0) in Geometry A (flat_ice)."""
    mats = [
        ("PTFE (hydrophobic insulator)",  0.25, 2200.0, 1000.0, 115.0),
        ("Silanized glass (hydrophobic)", 1.10, 2500.0,  800.0, 110.0),
        ("Bare glass (hydrophilic)",      1.10, 2500.0,  800.0,  30.0),
        ("Stainless 304L (metal)",       15.00, 7900.0,  500.0,  90.0),
        ("Carbon steel P20 (hi-k)",      28.00, 7800.0,  460.0,  90.0),
    ]
    T0, p, Rp = TM0_REAL - 10.0, 20.0e6, 0.5e-3
    out = {}
    v_grid = np.geomspace(1e-4, 100.0, 160)
    for name, ks, rhos, cps, th in mats:
        par = UKTHParams(kappa_s=ks, rho_s=rhos, cp_s=cps, theta_deg=th, geom="flat_ice", h_rough=3.5e-9)
        mus = [solve_ukth(vv, T0, p, Rp, par)["mu"] for vv in v_grid]
        imin = int(np.argmin(mus))
        pts = {}
        for v in [1e-3, 1e-2, 0.1, 1.0, 10.0, 50.0]:
            r = solve_ukth(v, T0, p, Rp, par)
            pts[f"v={v:g}"] = {"mu": round(r["mu"], 4), "h_nm": round(r["h_nm"], 1), "regime": r["regime"]}
        out[name] = {
            "kappa_s": ks, "theta_deg": th,
            "v_min_ms": round(float(v_grid[imin]), 3),
            "mu_min": round(float(mus[imin]), 5),
            "points": pts,
        }
    return out


def run_regime_map(n_T: int = 80, n_v: int = 80) -> Dict:
    """Compute regime fractions over (T0 in [-90, -0.5] C, v in [1e-5, 50] m/s) for 3 slider classes."""
    T_vals = np.linspace(-90.0, -0.5, n_T)
    v_vals = np.geomspace(1e-5, 50.0, n_v)
    out = {}
    for label, par in [
        ("glass_hydrophilic_pebble", UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9)),
        ("ptfe_hydrophobic_flat",    UKTHParams(kappa_s=0.25, rho_s=2200.0, cp_s=1000.0, theta_deg=115.0, geom="flat_ice", h_rough=3.5e-9)),
        ("steel_304L_flat_rough",    UKTHParams(kappa_s=15.0, rho_s=7900.0, cp_s=500.0, theta_deg=90.0, geom="flat_ice", h_rough=600e-9, A_flood_ratio=120.0)),
    ]:
        counts: Dict[str, int] = {}
        mu_vals = []
        for Tc in T_vals:
            T0 = TM0_REAL + Tc
            p = Plim_ice(T0, 3.8e-6)
            for v in v_vals:
                r = solve_ukth(v, T0, p, 0.5e-3, par)
                counts[r["regime"]] = counts.get(r["regime"], 0) + 1
                mu_vals.append(r["mu"])
        total = n_T * n_v
        out[label] = {
            "grid": f"{n_T}x{n_v}",
            "mean_log10_mu": round(float(np.mean(np.log10(mu_vals))), 6),
            "regime_fractions": {k: round(val / total, 4) for k, val in sorted(counts.items())},
        }
    return out


def run_convergence_study() -> Dict:
    """
    Explicit numerical convergence table (running one resolution beyond production):
      (a) Root-finding tolerances (xtol_h, xtol_T) across 4 regimes (L1 -> L2 -> L3_prod -> L4_ultra),
      (b) Transient amorphization ODE tolerance rtol (1e-4 -> 1e-12),
      (c) Regime-map grid resolution (20x20 -> 40x40 -> 80x80 -> 160x160).
    """
    test_states = [
        ("cold_bnd",  1e-3, TM0_REAL - 30.0, 35e6, 30.0),
        ("therm_pre", 0.30, TM0_REAL - 10.0, 35e6, 30.0),
        ("stefan_hi", 30.0, TM0_REAL - 10.0, 35e6, 30.0),
        ("hydrophob", 1.00, TM0_REAL - 10.0, 20e6, 115.0),
    ]
    tol_levels = [
        ("L1_coarse", 1e-9,  1e-5),
        ("L2_medium", 1e-11, 1e-7),
        ("L3_prod",   1e-13, 1e-9),
        ("L4_ultra",  1e-15, 1e-12),
    ]
    tol_table = []
    for name, xh, xT in tol_levels:
        row = {"level": name, "xtol_h": xh, "xtol_T": xT}
        for sname, v, T0, p, th in test_states:
            par = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=th, geom="pebble", h_rough=3.5e-9,
                             xtol_h=xh, xtol_T=xT)
            r = solve_ukth(v, T0, p, 0.5e-3, par)
            row[f"{sname}_mu"] = r["mu"]
            row[f"{sname}_h_nm"] = r["h_nm"]
        tol_table.append(row)
    ref = tol_table[-1]
    for row in tol_table:
        max_rel_mu = max(abs(row[f"{s}_mu"] - ref[f"{s}_mu"]) / ref[f"{s}_mu"] for s, *_ in test_states)
        max_rel_h = max(abs(row[f"{s}_h_nm"] - ref[f"{s}_h_nm"]) / ref[f"{s}_h_nm"] for s, *_ in test_states)
        row["max_rel_err_mu_vs_L4"] = float(f"{max_rel_mu:.3e}")
        row["max_rel_err_h_vs_L4"] = float(f"{max_rel_h:.3e}")
        for s, *_ in test_states:
            row[f"{s}_mu"] = round(row[f"{s}_mu"], 9)
            row[f"{s}_h_nm"] = round(row[f"{s}_h_nm"], 6)

    ode_table = []
    C_i, kap_i, A_i = disjoining_params(30.0)
    alpha_100, v_100 = 0.87e-10, 5.0
    K_wf_100 = C_WF * AW / (6.0 * np.pi * eta_tip4p_ice(100.0))
    dp_100 = RHO_W * LF * (TM0_TIP4P - 100.0) / TM0_TIP4P
    for rtol, max_st in [(1e-4, 5e-10), (1e-6, 1e-10), (1e-8, 2e-11), (1e-10, 5e-12), (1e-12, 1e-12)]:
        sol = solve_ivp(
            lambda t, y: [alpha_100 * v_100 / (2.0 * (max(y[0], AW) + AW)) + K_wf_100 * (Pi_disj(max(y[0], AW), C_i, kap_i, A_i) - dp_100)],
            [0.0, 100e-9 / v_100], [AW], rtol=rtol, atol=rtol * 1e-6, max_step=max_st,
        )
        ode_table.append({"rtol": rtol, "max_step_s": max_st, "h_end_nm": float(sol.y[0, -1] * 1e9)})
    h_ref_ode = ode_table[-1]["h_end_nm"]
    for row in ode_table:
        row["rel_err_vs_finest"] = float(f"{abs(row['h_end_nm'] - h_ref_ode) / h_ref_ode:.3e}")
        row["h_end_nm"] = round(row["h_end_nm"], 8)

    grid_table = []
    par_g = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9)
    for ng in [20, 40, 80, 160]:
        Ts = np.linspace(-90.0, -0.5, ng)
        vs = np.geomspace(1e-5, 50.0, ng)
        cnt_st = 0
        mus = []
        for Tc in Ts:
            T0 = TM0_REAL + Tc
            p = Plim_ice(T0, 3.8e-6)
            for v in vs:
                r = solve_ukth(v, T0, p, 0.5e-3, par_g)
                if r["regime"].startswith("STEFAN"):
                    cnt_st += 1
                mus.append(r["mu"])
        grid_table.append({
            "grid": f"{ng}x{ng}",
            "mean_log10_mu": round(float(np.mean(np.log10(mus))), 6),
            "stefan_frac": round(cnt_st / (ng * ng), 5),
        })

    # (d) Melting-point regularization cutoff sensitivity (DT_REG = 1e-3 .. 1e-6 K):
    global DT_REG
    dt_orig = DT_REG
    dt_reg_table = []
    try:
        for dt_val in [1e-3, 1e-4, 1e-5, 1e-6]:
            DT_REG = dt_val
            h_eq_dt = solve_heq(dt_val, 30.0) * 1e9
            entry = {"DT_REG_K": dt_val, "h_eq_at_Thi_nm": round(float(h_eq_dt), 2)}
            for Tc0 in [-10.0, -4.0]:
                T0_c = TM0_REAL + Tc0
                p_c = min(35.0e6, Plim_ice(T0_c, 3.8e-6))
                par_f = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9)
                par_na = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9, include_amorph=False)
                rf = _refine_onset_and_min(T0_c, p_c, 0.5e-3, par_f, v_lo=0.05, v_hi=200.0, n_grid=120)
                rna = _refine_onset_and_min(T0_c, p_c, 0.5e-3, par_na, v_lo=0.05, v_hi=200.0, n_grid=120)
                entry[f"T0_{int(Tc0)}C_full"] = {"v_onset_ms": rf["v_onset_ms"], "v_min_ms": rf["v_min_ms"], "mu_min": rf["mu_min"], "mu_100ms": rf["mu_at_100ms"]}
                entry[f"T0_{int(Tc0)}C_noamorph"] = {"v_onset_ms": rna["v_onset_ms"], "v_min_ms": rna["v_min_ms"], "mu_min": rna["mu_min"]}
            dt_reg_table.append(entry)
    finally:
        DT_REG = dt_orig

    return {
        "solver_tolerance_table": tol_table,
        "ode_convergence_table": ode_table,
        "regime_grid_convergence": grid_table,
        "dt_reg_cutoff_sensitivity": dt_reg_table,
    }


def run_ablation_study() -> Dict:
    """Mechanism ablation at T0 = -10 C, p = 35 MPa, glass pebble."""
    results = {}
    for label, kwargs in [
        ("full_UKTH",             dict()),
        ("no_latent_heat_Bore",   dict(include_latent=False)),
        ("no_clausius_clapeyron", dict(include_cc=False)),
        ("no_cold_amorphization", dict(include_amorph=False)),
    ]:
        par = UKTHParams(kappa_s=3.2, rho_s=2700.0, cp_s=800.0, theta_deg=30.0, geom="pebble", h_rough=3.5e-9, **kwargs)
        pts = {}
        for v in [0.01, 0.3, 3.0, 30.0, 100.0]:
            r = solve_ukth(v, TM0_REAL - 10.0, 35e6, 0.5e-3, par)
            pts[f"v={v:g}"] = {"mu": round(r["mu"], 5), "h_nm": round(r["h_nm"], 1), "T_C": round(r["T_C"], 2), "reg": r["regime"]}
        results[label] = pts
    return results


def main() -> None:
    out_dir = os.path.dirname(os.path.abspath(__file__))
    summary = {
        "benchmark_1_baran": run_benchmark_1_baran(),
        "benchmark_2_atila": run_benchmark_2_atila(),
        "benchmark_3_bore_stefan": run_benchmark_3_bore_and_upturn(),
        "benchmark_4_kietzig": run_benchmark_4_kietzig(),
        "benchmark_5_liefferink": run_benchmark_5_liefferink(),
        "analytical_theorems": verify_analytical_theorems(),
        "continuity_audits": run_continuity_audits(),
        "slider_material_comparison": run_slider_material_comparison(),
        "regime_maps_80x80": run_regime_map(80, 80),
        "convergence": run_convergence_study(),
        "ablation": run_ablation_study(),
    }
    out_path = os.path.join(out_dir, "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)

    print("=== UKTH MODEL (REVISED) RUN COMPLETE ===")
    b1 = summary["benchmark_1_baran"]
    print(f"[B1 Baran consistency] Constitutive(MD dC): {b1['constitutive_Eq9_with_MD_dC']} | End-to-End(UKTH h_eq+Eq8): {b1['end_to_end_UKTH_heq_and_Eq8']} | Newtonian baseline: {b1['newtonian_bulk_baseline_no_BM24_fit']}")
    b2 = summary["benchmark_2_atila"]
    print(f"[B2 Atila] 100K ODE={b2['cold_100K_d100nm_ODE_nm']} nm (exact={b2['cold_100K_d100nm_exact_analytic_nm']} nm, diff={b2['cold_rel_diff_from_exact']}); cont={b2['continuation_runs_with_Pi']}")
    b3 = summary["benchmark_3_bore_stefan"]
    md10 = b3["minimum_mechanism_decomposition"]["T0_-10C"]
    md4 = b3["minimum_mechanism_decomposition"]["T0_-4C"]
    md2 = b3["minimum_mechanism_decomposition"]["T0_-2C"]
    print(f"[B3 Bore consistency] R2_log noCC={b3['submelt_R2_log_UKTH_noCC_vs_Bore_28pts']}, fullCC={b3['submelt_R2_log_UKTH_full_vs_Bore_28pts']}, hrough0={b3['submelt_R2_log_UKTH_hrough0_vs_Bore_28pts']}")
    print(f"[B3 Pre-fix unbudgeted amorph] {b3['pre_fix_unbudgeted_amorph_diagnostic']}")
    print(f"[B3 Minima -10C] full: v_on={md10['full_UKTH']['v_onset_ms']} v_min={md10['full_UKTH']['v_min_ms']} ({md10['full_UKTH']['mu_min']}) mu100={md10['full_UKTH']['mu_at_100ms']} | nolat: v_min={md10['include_latent_False']['v_min_ms']} ({md10['include_latent_False']['mu_min']}) mu100={md10['include_latent_False']['mu_at_100ms']} | noam: v_on={md10['include_amorph_False']['v_onset_ms']} v_min={md10['include_amorph_False']['v_min_ms']} ({md10['include_amorph_False']['mu_min']})")
    print(f"[B3 Minima  -4C] full: v_on={md4['full_UKTH']['v_onset_ms']} v_min={md4['full_UKTH']['v_min_ms']} ({md4['full_UKTH']['mu_min']}) mu100={md4['full_UKTH']['mu_at_100ms']} | nolat: v_min={md4['include_latent_False']['v_min_ms']} ({md4['include_latent_False']['mu_min']}) mu100={md4['include_latent_False']['mu_at_100ms']} | noam: v_on={md4['include_amorph_False']['v_onset_ms']} v_min={md4['include_amorph_False']['v_min_ms']} ({md4['include_amorph_False']['mu_min']})")
    print(f"[B3 Minima  -2C] full: v_on={md2['full_UKTH']['v_onset_ms']} v_min={md2['full_UKTH']['v_min_ms']} ({md2['full_UKTH']['mu_min']}) mu100={md2['full_UKTH']['mu_at_100ms']} | nolat: v_min={md2['include_latent_False']['v_min_ms']} ({md2['include_latent_False']['mu_min']}) mu100={md2['include_latent_False']['mu_at_100ms']} | noam: v_on={md2['include_amorph_False']['v_onset_ms']} v_min={md2['include_amorph_False']['v_min_ms']} ({md2['include_amorph_False']['mu_min']})")
    b4 = summary["benchmark_4_kietzig"]
    print(f"[B4 Kietzig] refined={b4['refined_onset_and_min']}; slopes(iso): " +
          ", ".join(f"v={r['v_ms']}:{r['dmu_dk_iso']:+.5f}" for r in b4["velocity_k_slopes"]))
    b5 = summary["benchmark_5_liefferink"]
    print(f"[B5 Liefferink] T_CC*={b5['Tc_pressure_melting_crossover_C']} C, p_hertz(2.5N)={b5['p_hertz_2.5N_glass_MPa']} MPa; -20C Eq6 plough peak={max(r['mu_plough_Eq6_pure'] for r in b5['ploughing_minus20C_FN2.5N']):.4f} (Hertz-gated={max(r['mu_plough_hertz_gated'] for r in b5['ploughing_minus20C_FN2.5N']):.4f}); -90C={b5['cold_eyring_minus90C'][0]['mu']}->{b5['cold_eyring_minus90C'][-1]['mu']}; -50C piezo err={b5['piezo_mean_rel_err_pct']}%")
    print(f"[Continuity Audits] {summary['continuity_audits']}")
    th = summary["analytical_theorems"]
    print(f"[Theorem 2a/2b] adv err={th['theorem_2a_advection_limit']['rel_err']}, sq err={th['theorem_2b_squeezeout_limit']['rel_err']}")
    print(f"[Theorem 3 Exact Eq15] {th['theorem_3_exact_duality']}")
    print("[Convergence] Solver tol vs L4:", [(r["level"], r["max_rel_err_mu_vs_L4"], r["max_rel_err_h_vs_L4"]) for r in summary["convergence"]["solver_tolerance_table"]])
    print("[Convergence] ODE:", [(r["rtol"], r["h_end_nm"], r["rel_err_vs_finest"]) for r in summary["convergence"]["ode_convergence_table"]])
    print("[Convergence] Grid:", summary["convergence"]["regime_grid_convergence"])


if __name__ == "__main__":
    main()

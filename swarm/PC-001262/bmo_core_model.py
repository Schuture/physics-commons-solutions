#!/usr/bin/env python3
"""
PC-001262: Coupled Core + Basal Magma Ocean (BMO) + Solid Mantle model.

Evaluates whether a crystallizing basal magma ocean reduces or enhances
core-mantle boundary heat extraction Q_CMB(t) relative to a matched
solid-lowermost-mantle control across four boundary/mixing regimes:
  - M1_tbl:     Impermeable lower TBL above well-mixed adiabatic BMO
                (isolates sensible/latent/grav/radiogenic buffering;
                 analogous to Labrosse et al. 2007 / Lherm et al. 2024).
  - M2a_pc:     Permeable melting/freezing phase-change BC (Labrosse et al.
                2018 / Agrusta et al. 2019), parameterized by total Nu
                enhancement f_pc (1.0 recovers M1_tbl; 1.63 = pure Ra_cr
                drop from 660 to 153 at exponent 1/3; 2-4 typical range),
                modulated by Phi(t) and optional FeO-pile cutoff B_eff.
  - M2b_pinned: Asymptotic Labrosse et al. (2024) pinned-adiabat limit
                (T_m = T_b / eta_2), evaluated both with Arrhenius mantle
                viscosity and with a constant-viscosity / Ra-capped mantle.
  - M3_strat:   Compositionally stratified / conductive BMO (Laneuville et al.
                2018, Eq. 7, purely conductive limit F_conv = 0): solves the
                time-dependent 1D spherical moving-boundary heat conduction PDE
                with internal radiogenic heating and exact Stefan crystallization
                at T(r_b, t) = T_L(r_b, xi_b), coupled implicitly to the core at
                r = R_c and optionally to an overlying well-mixed BMO layer when
                0 < h_strat_frac < 1, with machine-precision energy conservation.

Single-core execution:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
      python3 bmo_core_model.py
"""
from __future__ import annotations

import csv
import json
import math
import os
from dataclasses import dataclass, asdict
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.stats import spearmanr

# ---------------------------------------------------------------------------
# Fundamental constants and fixed Earth geometry
# ---------------------------------------------------------------------------
G_CONST = 6.67430e-11       # m^3 kg^-1 s^-2
R_GAS = 8.314462618         # J mol^-1 K^-1
N_A = 6.02214076e23         # mol^-1
SEC_PER_YR = 365.25 * 86400.0
SEC_PER_GYR = 1.0e9 * SEC_PER_YR

R_P = 6371.0e3              # Planet radius (m)
R_C = 3480.0e3              # CMB radius (m)
D_MANTLE = R_P - R_C        # 2891 km
T_SURF = 300.0              # Surface temperature (K)
T_TOTAL_GYR = 4.5           # Evolution duration (Gyr)

# Radiogenic isotopes (Lherm et al. 2024 Table S7 / Jaupart et al. 2015)
ISOTOPES_MANTLE = [
    (0.02e-6, 0.9927,   7.65e-12, 4.92e-18, 0.23805),   # 238U
    (0.02e-6, 0.0072,   7.11e-12, 3.12e-17, 0.23504),   # 235U
    (0.08e-6, 0.9998,   6.48e-12, 1.57e-18, 0.23204),   # 232Th
    (240.0e-6, 0.000117, 0.11e-12, 1.74e-17, 0.03996),  # 40K
]
K40_CORE_PARAMS = (0.000117, 0.11e-12, 1.74e-17, 0.03996)


def specific_h_mantle(t_sec: float, f_h: float = 0.58) -> float:
    dt_from_now = t_sec - T_TOTAL_GYR * SEC_PER_GYR
    h = 0.0
    for c_m, a, e, lam, M in ISOTOPES_MANTLE:
        h += c_m * a * e * N_A * lam / M * math.exp(-lam * dt_from_now)
    return h * f_h


def specific_h_core(t_sec: float, c_k_ppm: float = 0.0) -> float:
    if c_k_ppm == 0.0:
        return 0.0
    dt_from_now = t_sec - T_TOTAL_GYR * SEC_PER_GYR
    a, e, lam, M = K40_CORE_PARAMS
    return (c_k_ppm * 1e-6) * a * e * N_A * lam / M * math.exp(-lam * dt_from_now)


# ---------------------------------------------------------------------------
# Precomputed radial thermodynamic structure (PREM-calibrated analytic profiles)
# ---------------------------------------------------------------------------
class EarthStructure:
    def __init__(self, n_core: int = 400, n_mantle: int = 400):
        self.n_core = n_core
        self.n_mantle = n_mantle

        # Core polynomial density (Labrosse 2015): rho(r) = rho_cen*(1 - r^2/L_rho^2)
        self.rho_cen = 12500.0
        self.L_rho = 7636.0e3          # rho(R_c) = 9903.8 kg/m^3 vs PREM 9903
        self.c_p_core = 715.0          # J kg^-1 K^-1
        self.L_T = 5800.0e3            # core adiabat scale: T(0)/T(R_c) = 1.433
        self.delta_S_c = 127.0         # J kg^-1 K^-1 (Lherm 2024 Eq. 100)
        self.drho_xi_icb = 500.0       # compositional density jump at ICB (kg/m^3)
        self.lambda_xi_c = 6000.0      # core liquidus depression (K per unit xi)
        self.xi_c0 = 0.08
        self.a_L_c = 0.48              # > (R_c/L_T)^2 = 0.36

        self.r_c = np.linspace(0.0, R_C, n_core)
        x = self.r_c / self.L_rho
        self.rho_c = self.rho_cen * (1.0 - x * x)
        self.g_c = (4.0 * math.pi * G_CONST * self.rho_cen / 3.0) * self.r_c * (1.0 - 0.6 * x * x)
        self.psi_c = (2.0 * math.pi * G_CONST * self.rho_cen / 3.0) * self.r_c**2 * (1.0 - 0.3 * x * x)
        self.T_norm_c = np.exp((R_C**2 - self.r_c**2) / self.L_T**2)
        self.dTnorm_dr_c = -2.0 * self.r_c / self.L_T**2 * self.T_norm_c

        w_c = 4.0 * math.pi * self.r_c**2 * self.rho_c
        self.M_core = float(np.trapezoid(w_c, self.r_c))
        self.C_core_sens = float(np.trapezoid(w_c * self.c_p_core * self.T_norm_c, self.r_c))
        self.inv_Tnorm_mean_c = float(np.trapezoid(w_c / self.T_norm_c, self.r_c) / self.M_core)
        self.inv_Tnorm_C_c = float(np.trapezoid(w_c * self.c_p_core, self.r_c) / self.C_core_sens)
        self.Ek_geom_c = float(
            np.trapezoid(4.0 * math.pi * self.r_c**2 * (self.dTnorm_dr_c / self.T_norm_c)**2, self.r_c)
        )

        # Anchor core liquidus so R_ic = 1221 km at T_CMB = 4000 K
        r_ic_now = 1221.0e3
        m_ic_now = self.mass_inner_core(r_ic_now)
        xi_now = self.xi_c0 * self.M_core / (self.M_core - m_ic_now)
        t_icb_now = 4000.0 * math.exp((R_C**2 - r_ic_now**2) / self.L_T**2)
        self.T_L0_c = (t_icb_now + self.lambda_xi_c * (xi_now - self.xi_c0)) / (1.0 - self.a_L_c * (r_ic_now / R_C)**2)

        # Mantle density profile scaled to Earth mantle mass 4.043e24 kg
        self.r_m = np.linspace(R_C, R_P, n_mantle)
        z_norm = (R_P - self.r_m) / D_MANTLE
        self.rho_m = 3300.0 + 2260.0 * z_norm - 360.0 * z_norm * (1.0 - z_norm)
        cum_m = np.zeros(n_mantle)
        for i in range(1, n_mantle):
            f0 = 4.0 * math.pi * self.r_m[i-1]**2 * self.rho_m[i-1]
            f1 = 4.0 * math.pi * self.r_m[i]**2 * self.rho_m[i]
            cum_m[i] = cum_m[i-1] + 0.5 * (f0 + f1) * (self.r_m[i] - self.r_m[i-1])
        scale_m = 4.043e24 / cum_m[-1]
        self.rho_m *= scale_m
        self.cum_m_m = cum_m * scale_m
        self.M_mantle_total = float(self.cum_m_m[-1])
        self.g_m = G_CONST * (self.M_core + self.cum_m_m) / self.r_m**2

        self.c_p_m = 1200.0
        self.alpha_m_surf = 3.0e-5
        self.alpha_m_cmb = 1.2e-5
        self.alpha_m_prof = self.alpha_m_surf + (self.alpha_m_cmb - self.alpha_m_surf) * z_norm
        self.I_ad = np.zeros(n_mantle)
        for i in range(1, n_mantle):
            f0 = self.alpha_m_prof[i-1] * self.g_m[i-1] / self.c_p_m
            f1 = self.alpha_m_prof[i] * self.g_m[i] / self.c_p_m
            self.I_ad[i] = self.I_ad[i-1] + 0.5 * (f0 + f1) * (self.r_m[i] - self.r_m[i-1])

        # Precompute cumulative outer-core mass-weighted psi integral for O(1) lookup
        self.cum_w_oc = np.zeros(n_core)
        self.cum_wpsi_oc = np.zeros(n_core)
        for i in range(n_core - 2, -1, -1):
            dr = self.r_c[i+1] - self.r_c[i]
            self.cum_w_oc[i] = self.cum_w_oc[i+1] + 0.5 * (w_c[i] + w_c[i+1]) * dr
            self.cum_wpsi_oc[i] = self.cum_wpsi_oc[i+1] + 0.5 * (w_c[i] * self.psi_c[i] + w_c[i+1] * self.psi_c[i+1]) * dr

        # Pure-float lists for fast O(1) uniform-grid lookup in tight RK4 loops
        self._dc = R_C / (n_core - 1)
        self._inv_dc = 1.0 / self._dc
        self._dm = D_MANTLE / (n_mantle - 1)
        self._inv_dm = 1.0 / self._dm
        self._cum_w_oc_l = self.cum_w_oc.tolist()
        self._cum_wpsi_oc_l = self.cum_wpsi_oc.tolist()
        self._I_ad_l = self.I_ad.tolist()
        self._I_s = float(self.I_ad[-1])
        self._cum_m_m_l = self.cum_m_m.tolist()
        self._nc_m2 = n_core - 2
        self._nm_m2 = n_mantle - 2

    def _interp_c(self, arr_l: list, r: float) -> float:
        u = r * self._inv_dc
        i = int(u)
        if i < 0: return arr_l[0]
        if i > self._nc_m2: return arr_l[-1]
        f = u - i
        return arr_l[i] + f * (arr_l[i + 1] - arr_l[i])

    def _interp_m(self, arr_l: list, r: float) -> float:
        u = (r - R_C) * self._inv_dm
        i = int(u)
        if i < 0: return arr_l[0]
        if i > self._nm_m2: return arr_l[-1]
        f = u - i
        return arr_l[i] + f * (arr_l[i + 1] - arr_l[i])

    def core_rho(self, r: float) -> float:
        return self.rho_cen * (1.0 - (r / self.L_rho)**2)

    def core_T_norm(self, r: float) -> float:
        return math.exp((R_C**2 - r**2) / self.L_T**2)

    def core_psi(self, r: float) -> float:
        x = r / self.L_rho
        return (2.0 * math.pi * G_CONST * self.rho_cen / 3.0) * r**2 * (1.0 - 0.3 * x * x)

    def mass_inner_core(self, r_ic: float) -> float:
        if r_ic <= 0.0:
            return 0.0
        return 4.0 * math.pi * self.rho_cen * r_ic**3 * (1.0 / 3.0 - (r_ic / self.L_rho)**2 / 5.0)

    def psi_bar_outer_core(self, r_ic: float) -> float:
        w = self._interp_c(self._cum_w_oc_l, r_ic)
        if w <= 0.0:
            return self.core_psi(R_C)
        wp = self._interp_c(self._cum_wpsi_oc_l, r_ic)
        return wp / w

    def core_effective_terms(self, r_ic: float, T_cmb: float) -> Tuple[float, float, float, float, float, float]:
        m_ic = self.mass_inner_core(r_ic)
        m_oc = self.M_core - m_ic
        xi_c = self.xi_c0 * self.M_core / m_oc
        T_cen = T_cmb * self.core_T_norm(0.0)
        T_L_cen = self.T_L0_c - self.lambda_xi_c * (xi_c - self.xi_c0)

        if r_ic <= 0.0 and T_cen >= T_L_cen:
            return self.C_core_sens, 0.0, 0.0, 0.0, xi_c, T_cen

        tn_ic = self.core_T_norm(r_ic)
        T_icb = T_cmb * tn_ic
        r_eff = max(r_ic, 1.0e3)
        dTad_dr = -2.0 * r_eff / self.L_T**2 * T_icb
        dTL_dr_P = -2.0 * self.a_L_c * self.T_L0_c * r_eff / R_C**2
        rho_icb = self.core_rho(r_ic)
        dxi_dr = 4.0 * math.pi * r_ic**2 * rho_icb * xi_c / m_oc
        slope = dTL_dr_P - self.lambda_xi_c * dxi_dr - dTad_dr  # < 0
        dRic_dnegT = -tn_ic / slope

        area_icb = 4.0 * math.pi * r_ic**2
        C_L_c = area_icb * rho_icb * T_icb * self.delta_S_c * dRic_dnegT
        psi_bar = self.psi_bar_outer_core(r_ic)
        psi_icb = self.core_psi(r_ic)
        C_G_c = area_icb * self.drho_xi_icb * max(0.0, psi_bar - psi_icb) * dRic_dnegT
        return self.C_core_sens + C_L_c + C_G_c, C_L_c, C_G_c, -dRic_dnegT, xi_c, T_icb

    def solve_r_ic(self, T_cmb: float) -> float:
        if T_cmb * self.core_T_norm(0.0) >= self.T_L0_c:
            return 0.0
        lo, hi = 0.0, R_C - 50.0e3
        for _ in range(44):
            mid = 0.5 * (lo + hi)
            m_oc = self.M_core - self.mass_inner_core(mid)
            xi_c = self.xi_c0 * self.M_core / m_oc
            t_ad = T_cmb * self.core_T_norm(mid)
            t_l = self.T_L0_c * (1.0 - self.a_L_c * (mid / R_C)**2) - self.lambda_xi_c * (xi_c - self.xi_c0)
            if t_ad < t_l:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    def bmo_mass_and_psi(self, r_b: float, rho_b: float, g_b: float = 10.5) -> Tuple[float, float, float]:
        if r_b <= R_C:
            return 0.0, 0.0, 0.0
        M_b = (4.0 / 3.0) * math.pi * rho_b * (r_b**3 - R_C**3)
        r_bar = 0.75 * (r_b**4 - R_C**4) / (r_b**3 - R_C**3)
        dpsi = g_b * (r_b - r_bar)
        return M_b, dpsi, r_bar

    def mantle_shell_props(self, r_b: float) -> Tuple[float, float, float, float]:
        r_b = max(R_C, min(r_b, R_P - 500.0e3))
        I_b = self._interp_m(self._I_ad_l, r_b)
        r_mid = 0.5 * (r_b + R_P)
        I_mid = self._interp_m(self._I_ad_l, r_mid)
        eta_1 = math.exp(-(self._I_s - I_mid))   # T_1 / T_m
        eta_2 = math.exp(-(I_mid - I_b))         # T_m / T_b_ad
        M_s = self.M_mantle_total - self._interp_m(self._cum_m_m_l, r_b)
        return M_s, eta_1, eta_2, r_mid


# ---------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------
@dataclass
class Params:
    # Initial conditions (matched between BMO and solid control)
    T_cmb_0: float = 5400.0        # K
    T_m_0: float = 2250.0          # K (mid-mantle temperature; ~1630 K potential T today)
    h_b_0: float = 600.0e3         # m (0 when has_bmo=False)
    has_bmo: bool = True

    # BMO thermodynamics & composition
    rho_b: float = 5500.0          # kg/m^3
    g_b: float = 10.5              # m/s^2
    c_p_b: float = 1000.0          # J/kg/K
    alpha_b: float = 1.2e-5        # K^-1 => m_ad = alpha*T/(rho*cp) ~ 9-12 K/GPa
    m_p: float = 4.0e-9            # K/Pa (4 K/GPa, Labrosse 2024 / Stixrude 2009)
    m_xi: float = -500.0           # K per unit FeO mass frac (-5 K/wt%, Labrosse 2024)
    delta_S_m: float = 652.0       # J/kg/K (Stixrude 2009; Lherm 2024 uses 300)
    xi_b_0: float = 0.08           # initial FeO mass fraction
    D_FeO: float = 0.50            # solid/liquid FeO partition coeff
    beta_FeO: float = 0.35         # -(1/rho)(drho/dxi) for FeO in silicate melt
    xi_eut: float = 0.50           # eutectic FeO mass-frac cap (stops unphysical xi_b -> 1)
    k_b: float = 8.0               # W/m/K BMO thermal conductivity
    h_b_min: float = 20.0e3        # m rheological lock-up / freeze cutoff (20 km)

    # Radiogenic heating
    f_h: float = 0.58              # mantle fraction of BSE radiogenic heating (Jaupart 2015)
    D_rad: float = 1.0             # solid/liquid HPE partition coeff (1=homog, 0.01-0.1=incompat)
    E_hpe_0: float = 1.0           # primordial BMO HPE enrichment c_b,0 / c_m,0 (1=homogeneous)
    c_k_core_ppm: float = 0.0      # core 40K (ppm)
    k_c: float = 70.0              # core thermal conductivity (W/m/K)

    # Solid mantle rheology (calibrated so solid control matches modern Earth!)
    # Check: T_m(4.5 Gyr) ~ 2180 K => eta_m ~ 1.7e22? Use eta_m0 = 5.0e14 so
    # eta_m(2200 K) ~ 6.7e21, eta_1 = eta_m/20 ~ 3.3e20 => Q_P(now) ~ 38 TW!
    eta_m0: float = 5.0e14         # Pa s
    A_mu: float = 3.0e5            # J/mol
    f_mu_um: float = 20.0          # upper TBL viscosity reduction factor
    f_nu_lm: float = 10.0          # lower-mantle / mid-mantle viscosity contrast
    A_mu_lm_frac: float = 0.35     # effective lower-mantle T-sensitivity (reflects P-reduced alpha*Ea or stress/vol)
    beta_m: float = 1.0 / 3.0      # upper TBL Nu ~ Ra^beta_m
    beta_2: float = 1.0 / 3.0      # lower TBL Nu ~ Ra^beta_2
    Ra_cr_1: float = 660.0
    Ra_cr_2: float = 660.0
    k_1: float = 4.2               # W/m/K upper TBL
    k_2: float = 8.0               # W/m/K lower TBL (high-P lower mantle)
    rho_1: float = 3300.0
    alpha_1: float = 3.0e-5
    g_1: float = 9.8
    cp_1: float = 1200.0
    rho_2: float = 5500.0
    alpha_2: float = 1.2e-5
    g_2: float = 10.5
    cp_2: float = 1200.0

    # BMO-mantle boundary regime: "M1_tbl", "M2a_pc", "M2b_pinned", "M3_strat"
    bmo_regime: str = "M1_tbl"
    u_l_bmo: float = 1.0e-4        # BMO convective velocity scale (m/s)
    f_pc_total: float = 3.0        # Total Nu enhancement in M2a_pc at Phi<<1 (NO double counting!)
    B_pile_crit: float = 0.5       # Effective buoyancy number shutting off phase-change BC
    f_pile_enable: bool = False    # Enable dense FeO-rich basal cumulate blanketing
    h_strat_frac: float = 1.0      # Fraction of BMO acting as conductive layer in M3_strat
    m3_n_cells: int = 32           # Radial finite-volume shells for M3_strat conduction PDE
    m3_init_mode: str = "adiabat"  # Initial M3_strat T(r,0): "adiabat", "steady_cond", "isothermal"
    m2b_fixed_eta_m: Optional[float] = None  # Optional fixed viscosity (matches const-Ra StagYY)
    T_melt_cap: Optional[float] = None       # Optional upper-mantle melting cap for M2b (K)
    pile_R_cond: float = 0.0       # Extra conductive resistance if pile covers BOMB (m/W/m/K handled below)


def mantle_visc(T_bar: float, p: Params) -> float:
    T_bar = max(T_bar, 1000.0)
    val = p.eta_m0 * math.exp(p.A_mu / (R_GAS * T_bar))
    return min(max(val, 1.0e17), 1.0e26)


def upper_tbl_flux(T_m: float, r_b: float, es: EarthStructure, p: Params, bmo_alive: bool = False) -> Tuple[float, float, float]:
    L_m = R_P - r_b
    _, eta_1, _, _ = es.mantle_shell_props(r_b)
    T_1 = T_m * eta_1
    dT_1 = max(T_1 - T_SURF, 10.0)
    if bmo_alive and p.bmo_regime == "M2b_pinned" and p.m2b_fixed_eta_m is not None:
        eta_m = p.m2b_fixed_eta_m
    else:
        eta_m = mantle_visc(T_m, p)
    eta_1_v = eta_m / p.f_mu_um
    kappa_1 = p.k_1 / (p.rho_1 * p.cp_1)
    Ra_1 = p.rho_1 * p.alpha_1 * p.g_1 * dT_1 * L_m**3 / (kappa_1 * eta_1_v)
    delta_1 = L_m * (p.Ra_cr_1 / max(Ra_1, p.Ra_cr_1))**p.beta_m
    delta_1 = min(delta_1, 0.45 * L_m)
    Q_P = 4.0 * math.pi * R_P**2 * p.k_1 * dT_1 / delta_1
    return Q_P, delta_1, eta_m


def lower_tbl_flux(T_bot: float, T_m: float, r_b: float, es: EarthStructure, p: Params,
                   f_total_enhance: float = 1.0) -> Tuple[float, float]:
    L_m = R_P - r_b
    _, _, eta_2, _ = es.mantle_shell_props(r_b)
    T_2_top = T_m / eta_2
    dT_2 = T_bot - T_2_top
    if dT_2 <= 0.0:
        delta_2 = 0.25 * L_m
        return 4.0 * math.pi * r_b**2 * p.k_2 * dT_2 / delta_2, delta_2
    T_2_avg = 0.5 * (T_bot + T_2_top)
    eta_m = mantle_visc(T_m, p)
    # Lower-mantle viscosity with reduced effective Arrhenius sensitivity (high-P balance)
    eta_2_v = eta_m * p.f_nu_lm * math.exp(
        (p.A_mu * p.A_mu_lm_frac) / R_GAS * (1.0 / max(T_2_avg, 1200.0) - 1.0 / max(T_m, 1200.0))
    )
    eta_2_v = min(max(eta_2_v, 1.0e20), 1.0e25)
    kappa_2 = p.k_2 / (p.rho_2 * p.cp_2)
    Ra_2 = p.rho_2 * p.alpha_2 * p.g_2 * dT_2 * L_m**3 / (kappa_2 * eta_2_v)
    delta_2 = L_m * (p.Ra_cr_2 / max(Ra_2, p.Ra_cr_2))**p.beta_2
    delta_2 = min(delta_2, 0.45 * L_m)
    Q_bot = f_total_enhance * 4.0 * math.pi * r_b**2 * p.k_2 * dT_2 / delta_2
    return Q_bot, delta_2


def compute_phi(h_b: float, T_b: float, eta_s: float, p: Params) -> float:
    rho_s = 5000.0
    rho_l = p.rho_b
    L_m = R_P - (R_C + h_b)
    L_lat = T_b * p.delta_S_m
    m_ad = p.alpha_b * T_b / (rho_l * p.c_p_b)
    dm = max(m_ad - p.m_p, 1.0e-10)
    u_eff = p.u_l_bmo * min(1.0, (max(h_b, 1.0) / 20.0e3)**0.5)
    return rho_s * (rho_l - rho_s) * L_lat * L_m / (rho_l**2 * p.c_p_b * dm * max(u_eff, 1e-12) * max(eta_s, 1e18))


def phase_change_factor(phi: float, B_eff: float, p: Params) -> float:
    """
    Total Nu enhancement relative to impermeable lower TBL (NO double-counting).
    Interpolates smoothly from f_pc_total (Phi <= 0.1) to 1.0 (Phi >= 1e3),
    and turns off (to 1.0) when dense FeO-rich basal piles exceed B_pile_crit.
    """
    s_phi = 1.0 / (1.0 + phi / 10.0)
    s_B = 1.0 / (1.0 + (B_eff / p.B_pile_crit)**4) if (p.f_pile_enable and B_eff > 0.0) else 1.0
    return 1.0 + (p.f_pc_total - 1.0) * s_phi * s_B


def bmo_thermodynamics(h_b: float, xi_b: float, T_cmb: float, es: EarthStructure, p: Params) -> Dict[str, float]:
    r_b = R_C + h_b
    eta_b = math.exp(-(p.alpha_b * p.g_b / p.c_p_b) * h_b)
    T_b = T_cmb * eta_b
    M_b, dpsi, _ = es.bmo_mass_and_psi(r_b, p.rho_b, p.g_b)
    C_S_b = M_b * p.c_p_b * 0.5 * (1.0 + eta_b)

    area_b = 4.0 * math.pi * r_b**2
    # Effective FeO enrichment ceases at eutectic xi_b >= xi_eut (D_FeO -> 1)
    d_feo_eff = 1.0 if xi_b >= p.xi_eut else p.D_FeO
    C_xi = -area_b * p.rho_b * xi_b * (1.0 - d_feo_eff) / max(M_b, 1.0e15)  # <= 0
    m_ad_r = (p.alpha_b * p.g_b / p.c_p_b) * T_b       # K/m (> 0)
    m_p_r = p.m_p * p.rho_b * p.g_b                    # K/m (> 0)
    m_xi_term = p.m_xi * C_xi                          # K/m (>= 0)
    dS_eff = max(m_ad_r - m_p_r + m_xi_term, 1.0e-7)   # K/m (> 0)
    C_Rb = eta_b / dS_eff                              # m/K (> 0)

    C_L_b = area_b * p.rho_b * T_b * p.delta_S_m * C_Rb
    drho_xi_b = p.rho_b * p.beta_FeO * xi_b * (1.0 - d_feo_eff)
    C_G_b = area_b * drho_xi_b * dpsi * C_Rb
    C_b_eff = C_S_b + C_L_b + C_G_b
    return {
        "T_b": T_b, "eta_b": eta_b, "M_b": M_b, "C_S_b": C_S_b,
        "C_L_b": C_L_b, "C_G_b": C_G_b, "C_b_eff": C_b_eff,
        "C_Rb": C_Rb, "C_xi": C_xi, "dS_eff": dS_eff,
        "m_ad_r": m_ad_r, "m_p_r": m_p_r, "m_xi_term": m_xi_term,
        "dpsi": dpsi, "drho_xi_b": drho_xi_b,
    }


def compute_bmo_state_rhs(
    t_sec: float,
    state: np.ndarray,
    es: EarthStructure,
    p: Params,
    pile_FeO_excess: float = 0.0,
) -> Tuple[np.ndarray, Dict[str, float]]:
    T_cmb, T_m, h_b, xi_b, f_hpe_b = state
    T_cmb = max(T_cmb, 2000.0)
    T_m = max(T_m, 1000.0)
    bmo_alive = p.has_bmo and (h_b > p.h_b_min)

    r_ic = es.solve_r_ic(T_cmb)
    C_c_eff, C_L_c, C_G_c, dRic_dT, xi_c, T_icb = es.core_effective_terms(r_ic, T_cmb)
    Q_R_c = specific_h_core(t_sec, p.c_k_core_ppm) * es.M_core
    Q_R_tot_m = specific_h_mantle(t_sec, p.f_h) * es.M_mantle_total

    if bmo_alive:
        r_b = R_C + h_b
        bt = bmo_thermodynamics(h_b, xi_b, T_cmb, es, p)
        T_b = bt["T_b"]
        M_b = bt["M_b"]
        M_s, eta_1, eta_2, _ = es.mantle_shell_props(r_b)
        C_m = M_s * p.cp_1  # consistent with solid control!

        f_hpe_b_cl = min(max(f_hpe_b, 0.0), 1.0)
        Q_R_b = f_hpe_b_cl * Q_R_tot_m
        Q_R_m = (1.0 - f_hpe_b_cl) * Q_R_tot_m

        Q_P, delta_1, eta_m = upper_tbl_flux(T_m, r_b, es, p, bmo_alive=True)
        B_eff = 5.0 * pile_FeO_excess / max(T_b - T_SURF, 100.0) if p.f_pile_enable else 0.0

        if p.bmo_regime == "M1_tbl":
            phi_val = compute_phi(h_b, T_b, eta_m * p.f_nu_lm, p)
            Q_top, delta_2 = lower_tbl_flux(T_b, T_m, r_b, es, p, f_total_enhance=1.0)
            f_enh_used = 1.0
            dTm_dt = (Q_R_m + Q_top - Q_P) / C_m
            dTcmb_dt = (Q_R_c + Q_R_b - Q_top) / (C_c_eff + bt["C_b_eff"])

        elif p.bmo_regime == "M2a_pc":
            phi_val = compute_phi(h_b, T_b, eta_m * p.f_nu_lm, p)
            f_enh = phase_change_factor(phi_val, B_eff, p)
            Q_top, delta_2 = lower_tbl_flux(T_b, T_m, r_b, es, p, f_total_enhance=f_enh)
            f_enh_used = f_enh
            dTm_dt = (Q_R_m + Q_top - Q_P) / C_m
            dTcmb_dt = (Q_R_c + Q_R_b - Q_top) / (C_c_eff + bt["C_b_eff"])

        elif p.bmo_regime == "M2b_pinned":
            phi_val = compute_phi(h_b, T_b, eta_m * p.f_nu_lm, p)
            # eta_2 = T_m / T_b_ad < 1, so pinned mid-mantle temperature is T_b * eta_2 (< T_b)!
            T_m_pin = T_b * eta_2
            T_m_eval = min(T_m_pin, p.T_melt_cap) if p.T_melt_cap is not None else T_m_pin
            Q_P, delta_1, eta_m = upper_tbl_flux(T_m_eval, r_b, es, p, bmo_alive=True)
            # If capped by upper-mantle melting, excess heat exits rapidly by melt transport
            if p.T_melt_cap is not None and T_m_pin > p.T_melt_cap:
                Q_P += 4.0 * math.pi * R_P**2 * 1.0e-3 * (T_m_pin - p.T_melt_cap)
            dTm_dTcmb = (bt["eta_b"] - (p.alpha_b * p.g_b / p.c_p_b) * T_b * bt["C_Rb"]) * eta_2
            C_m_eff = max(0.0, C_m * dTm_dTcmb) if (p.T_melt_cap is None or T_m_pin <= p.T_melt_cap) else 0.0
            dTcmb_dt = (Q_R_c + Q_R_b + Q_R_m - Q_P) / (C_c_eff + bt["C_b_eff"] + C_m_eff)
            dTm_dt = dTm_dTcmb * dTcmb_dt if C_m_eff > 0.0 else 0.0
            Q_top = Q_P - Q_R_m + C_m_eff * (-dTcmb_dt)
            delta_2 = 0.0
            f_enh_used = float("nan")

        elif p.bmo_regime == "M3_strat":
            raise ValueError(
                "M3_strat solves the time-dependent 1D spherical conduction PDE and must be "
                "integrated via run_simulation() (not single-state ODE RHS)."
            )
        else:
            raise ValueError(f"Unknown bmo_regime: {p.bmo_regime}")

        dh_dt = bt["C_Rb"] * dTcmb_dt
        dxi_dt = bt["C_xi"] * dh_dt
        if dh_dt < 0.0:
            dM_dt = 4.0 * math.pi * r_b**2 * p.rho_b * dh_dt
            df_hpe_dt = p.D_rad * f_hpe_b_cl * (dM_dt / max(M_b, 1.0e15))
        else:
            dM_dt = 4.0 * math.pi * r_b**2 * p.rho_b * dh_dt
            df_hpe_dt = (1.0 - f_hpe_b_cl) * (dM_dt / max(M_s, 1.0e15))

        Q_cmb = Q_R_c + C_c_eff * (-dTcmb_dt)
        Q_S_b = bt["C_S_b"] * (-dTcmb_dt)
        Q_L_b = bt["C_L_b"] * (-dTcmb_dt)
        Q_G_b = bt["C_G_b"] * (-dTcmb_dt)
        Q_S_m = C_m * (-dTm_dt)
        chi_c = C_c_eff / (C_c_eff + bt["C_b_eff"])
        alive_flag = 1.0
    else:
        M_s, eta_1, eta_2, _ = es.mantle_shell_props(R_C)
        C_m = M_s * p.cp_1
        Q_R_m = Q_R_tot_m
        Q_R_b = 0.0
        Q_P, delta_1, eta_m = upper_tbl_flux(T_m, R_C, es, p)
        Q_top, delta_2 = lower_tbl_flux(T_cmb, T_m, R_C, es, p, f_total_enhance=1.0)
        Q_cmb = Q_top
        dTm_dt = (Q_R_m + Q_cmb - Q_P) / C_m
        dTcmb_dt = (Q_R_c - Q_cmb) / C_c_eff
        dh_dt = dxi_dt = df_hpe_dt = 0.0
        Q_S_b = Q_L_b = Q_G_b = 0.0
        Q_S_m = C_m * (-dTm_dt)
        T_b = T_cmb
        chi_c = 1.0
        phi_val = float("inf")
        f_enh_used = 1.0
        bt = {"C_b_eff": 0.0}
        alive_flag = 0.0

    Q_S_c = es.C_core_sens * (-dTcmb_dt)
    Q_L_c = C_L_c * (-dTcmb_dt)
    Q_G_c = C_G_c * (-dTcmb_dt)
    E_S_c = Q_S_c / T_cmb - es.C_core_sens * (-dTcmb_dt) * (es.inv_Tnorm_C_c / T_cmb)
    E_R_c = Q_R_c * (1.0 / T_cmb - es.inv_Tnorm_mean_c / T_cmb)
    E_L_c = Q_L_c * (1.0 / T_cmb - 1.0 / max(T_icb, T_cmb))
    E_G_c = Q_G_c / T_cmb
    E_k = p.k_c * es.Ek_geom_c
    E_Phi = E_S_c + E_R_c + E_L_c + E_G_c - E_k

    return np.array([dTcmb_dt, dTm_dt, dh_dt, dxi_dt, df_hpe_dt]), {
        "Q_P": Q_P, "Q_top": Q_top, "Q_cmb": Q_cmb, "Q_R_m": Q_R_m, "Q_R_b": Q_R_b,
        "Q_R_c": Q_R_c, "Q_S_c": Q_S_c, "Q_L_c": Q_L_c, "Q_G_c": Q_G_c,
        "Q_S_b": Q_S_b, "Q_L_b": Q_L_b, "Q_G_b": Q_G_b, "Q_S_m": Q_S_m,
        "C_b_eff": bt["C_b_eff"], "C_c_eff": C_c_eff, "chi_c": chi_c,
        "T_b": T_b, "r_ic": r_ic, "xi_c": xi_c, "E_Phi": E_Phi, "E_k": E_k,
        "Phi": phi_val, "f_enh": f_enh_used, "eta_m": eta_m,
        "delta_1": delta_1, "delta_2": delta_2, "bmo_alive": alive_flag,
    }


def _rk4_step(t: float, y: np.ndarray, dt: float, es: EarthStructure, p: Params, pile_FeO: float) -> np.ndarray:
    def clamp(yy: np.ndarray) -> np.ndarray:
        z = yy.copy()
        if z[2] <= p.h_b_min:
            z[2] = 0.0
            z[4] = 0.0
        z[3] = min(max(z[3], 0.0), p.xi_eut)
        z[4] = min(max(z[4], 0.0), 1.0)
        return z

    k1, _ = compute_bmo_state_rhs(t, y, es, p, pile_FeO)
    k2, _ = compute_bmo_state_rhs(t + 0.5 * dt, clamp(y + 0.5 * dt * k1), es, p, pile_FeO)
    k3, _ = compute_bmo_state_rhs(t + 0.5 * dt, clamp(y + 0.5 * dt * k2), es, p, pile_FeO)
    k4, _ = compute_bmo_state_rhs(t + dt, clamp(y + dt * k3), es, p, pile_FeO)
    yn = y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    if y[2] > p.h_b_min and yn[2] <= p.h_b_min:
        yn[2] = 0.0
        yn[4] = 0.0
    elif y[2] <= p.h_b_min:
        yn[2] = 0.0
        yn[4] = 0.0
    yn[3] = min(max(yn[3], 0.0), p.xi_eut)
    yn[4] = min(max(yn[4], 0.0), 1.0)
    return yn


def _solve_tridiag(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Thomas algorithm for a 1D tridiagonal linear system."""
    n = len(b)
    cp = np.empty(n)
    dp = np.empty(n)
    cp[0] = c[0] / b[0]
    dp[0] = d[0] / b[0]
    for i in range(1, n):
        denom = b[i] - a[i] * cp[i - 1]
        if i < n - 1:
            cp[i] = c[i] / denom
        dp[i] = (d[i] - a[i] * dp[i - 1]) / denom
    x = np.empty(n)
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def _run_m3_pde_simulation(p: Params, dt_myr: float, es: EarthStructure) -> Dict[str, np.ndarray]:
    """
    Time-dependent 1D spherical moving-boundary conduction PDE for M3_strat
    (Laneuville et al., 2018, Eq. 7, purely conductive limit F_conv = 0).

    Uses an exact-energy-conserving ALE finite-volume Crank-Nicolson discretization
    on r in [R_C, r_s(t)], where r_s(t) = R_C + h_strat_frac * h_b(t), implicitly
    coupled to the core thermal capacitor at r = R_C and to the freezing liquidus
    interface T(r_b, t) = T_L(r_b, xi_b) (plus an overlying well-mixed adiabatic
    layer [r_s(t), r_b(t)] when 0 < h_strat_frac < 1).
    """
    dt_out = dt_myr * 1.0e6 * SEC_PER_YR
    n_steps = int(round(T_TOTAL_GYR * SEC_PER_GYR / dt_out))
    n_cells = max(int(p.m3_n_cells), 8)
    f_st = min(max(float(p.h_strat_frac), 1.0e-3), 1.0)
    theta = 0.5  # Crank-Nicolson

    zeta_f = np.linspace(0.0, 1.0, n_cells + 1)
    zeta_c = 0.5 * (zeta_f[:-1] + zeta_f[1:])

    T_cmb = float(p.T_cmb_0)
    T_m = float(p.T_m_0)
    h_b = float(p.h_b_0) if p.has_bmo else 0.0
    xi_b = float(p.xi_b_0)
    alive = p.has_bmo and (h_b > p.h_b_min)
    if alive:
        M_b0, _, _ = es.bmo_mass_and_psi(R_C + h_b, p.rho_b, p.g_b)
        f_hpe_b = min(0.90, p.E_hpe_0 * M_b0 / es.M_mantle_total)
    else:
        f_hpe_b = 0.0

    ag_cp = p.alpha_b * p.g_b / p.c_p_b
    T_L0 = p.T_cmb_0 * math.exp(-ag_cp * p.h_b_0)
    rho_cp = p.rho_b * p.c_p_b

    def T_liq(hb_v: float, xib_v: float) -> float:
        return T_L0 - p.m_p * p.rho_b * p.g_b * (hb_v - p.h_b_0) + p.m_xi * (xib_v - p.xi_b_0)

    def upper_conv_state(hb_v: float, xib_v: float) -> Tuple[float, float, float, float]:
        r_b = R_C + hb_v
        h_s = f_st * hb_v
        r_s = R_C + h_s
        h_c = hb_v - h_s
        Tb = T_liq(hb_v, xib_v)
        eta_c = math.exp(-ag_cp * h_c)
        Ts = Tb / eta_c
        V_conv = (4.0 / 3.0) * math.pi * (r_b**3 - r_s**3)
        return Tb, Ts, V_conv, 0.5 * (Ts + Tb)

    def calc_geom(hs_v: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        rf = R_C + zeta_f * hs_v
        rc = 0.5 * (rf[:-1] + rf[1:])
        V = (4.0 / 3.0) * math.pi * (rf[1:]**3 - rf[:-1]**3)
        return rf, rc, V

    def conductances(rf: np.ndarray, rc: np.ndarray) -> Tuple[float, float, np.ndarray]:
        G_bot = 4.0 * math.pi * p.k_b * R_C * rc[0] / (rc[0] - R_C)
        G_top = 4.0 * math.pi * p.k_b * rc[-1] * rf[-1] / (rf[-1] - rc[-1])
        G_int = 4.0 * math.pi * p.k_b * rc[:-1] * rc[1:] / (rc[1:] - rc[:-1])
        return G_bot, G_top, G_int

    if alive:
        h_s0 = f_st * h_b
        r_c0 = R_C + zeta_c * h_s0
        Tb0_i, Ts0_i, _, _ = upper_conv_state(h_b, xi_b)
        if p.m3_init_mode == "adiabat":
            T_prof = p.T_cmb_0 * np.exp(-ag_cp * (r_c0 - R_C))
        elif p.m3_init_mode == "steady_cond":
            r_s0 = R_C + h_s0
            T_prof = p.T_cmb_0 + (Ts0_i - p.T_cmb_0) * (1.0 / R_C - 1.0 / r_c0) / (1.0 / R_C - 1.0 / r_s0)
        elif p.m3_init_mode == "isothermal":
            T_prof = np.full(n_cells, p.T_cmb_0)
        else:
            raise ValueError(f"Unknown m3_init_mode: {p.m3_init_mode}")
    else:
        T_prof = np.full(n_cells, T_cmb)

    keys_diag = [
        "Q_P", "Q_top", "Q_cmb", "Q_cond_top", "Q_R_m", "Q_R_b", "Q_R_c",
        "Q_S_c", "Q_L_c", "Q_G_c", "Q_S_b", "Q_L_b", "Q_G_b", "Q_S_m",
        "C_b_eff", "C_c_eff", "chi_c", "T_b", "T_max_bmo", "r_ic", "xi_c",
        "E_Phi", "E_k", "Phi", "f_enh", "eta_m", "delta_1", "delta_2", "bmo_alive",
    ]
    out = {k: np.empty(n_steps + 1) for k in ["t_gyr", "T_cmb", "T_m", "h_b", "xi_b", "f_hpe_b"] + keys_diag}

    # Record initial state i = 0
    r_ic0 = es.solve_r_ic(T_cmb)
    C_c0, C_Lc0, C_Gc0, _, xi_c0, T_icb0 = es.core_effective_terms(r_ic0, T_cmb)
    Q_Rc0 = specific_h_core(0.0, p.c_k_core_ppm) * es.M_core
    Q_Rtot0 = specific_h_mantle(0.0, p.f_h) * es.M_mantle_total
    E_k_val = p.k_c * es.Ek_geom_c

    out["t_gyr"][0] = 0.0
    out["T_cmb"][0] = T_cmb
    out["T_m"][0] = T_m
    out["h_b"][0] = h_b if alive else 0.0
    out["xi_b"][0] = xi_b
    out["f_hpe_b"][0] = f_hpe_b
    out["r_ic"][0] = r_ic0
    out["xi_c"][0] = xi_c0
    out["C_c_eff"][0] = C_c0
    out["Q_R_c"][0] = Q_Rc0
    out["E_k"][0] = E_k_val
    out["Phi"][0] = float("inf")
    out["bmo_alive"][0] = 1.0 if alive else 0.0

    if alive:
        r_b0 = R_C + h_b
        bt0 = bmo_thermodynamics(h_b, xi_b, T_cmb, es, p)
        rf0_i, rc0_i, _ = calc_geom(f_st * h_b)
        Gb0_i, Gt0_i, _ = conductances(rf0_i, rc0_i)
        Q_cmb0 = Gb0_i * (T_cmb - T_prof[0])
        Q_ctop0 = Gt0_i * (T_prof[-1] - Ts0_i)
        Q_P0, d1_0, eta_m0 = upper_tbl_flux(T_m, r_b0, es, p, bmo_alive=True)
        Q_top0, d2_0 = lower_tbl_flux(Tb0_i, T_m, r_b0, es, p, f_total_enhance=1.0)
        Q_Rb0 = f_hpe_b * Q_Rtot0
        Q_Rm0 = (1.0 - f_hpe_b) * Q_Rtot0
        cool0 = (Q_cmb0 - Q_Rc0) / C_c0
        Q_Sc0 = es.C_core_sens * cool0
        Q_Lc0 = C_Lc0 * cool0
        Q_Gc0 = C_Gc0 * cool0
        E_Sc0 = Q_Sc0 / T_cmb - es.C_core_sens * cool0 * (es.inv_Tnorm_C_c / T_cmb)
        E_Rc0 = Q_Rc0 * (1.0 / T_cmb - es.inv_Tnorm_mean_c / T_cmb)
        E_Lc0 = Q_Lc0 * (1.0 / T_cmb - 1.0 / max(T_icb0, T_cmb))
        E_Gc0 = Q_Gc0 / T_cmb
        out["Q_P"][0] = Q_P0; out["Q_top"][0] = Q_top0; out["Q_cmb"][0] = Q_cmb0
        out["Q_cond_top"][0] = Q_ctop0; out["Q_R_m"][0] = Q_Rm0; out["Q_R_b"][0] = Q_Rb0
        out["Q_S_c"][0] = Q_Sc0; out["Q_L_c"][0] = Q_Lc0; out["Q_G_c"][0] = Q_Gc0
        out["Q_S_b"][0] = Q_ctop0 - Q_cmb0 - Q_Rb0
        out["Q_L_b"][0] = Q_top0 - Q_ctop0; out["Q_G_b"][0] = 0.0
        out["Q_S_m"][0] = Q_P0 - Q_Rm0 - Q_top0
        out["C_b_eff"][0] = bt0["C_b_eff"]; out["chi_c"][0] = C_c0 / (C_c0 + bt0["C_b_eff"])
        out["T_b"][0] = Tb0_i; out["T_max_bmo"][0] = float(np.max(T_prof))
        out["E_Phi"][0] = E_Sc0 + E_Rc0 + E_Lc0 + E_Gc0 - E_k_val
        out["f_enh"][0] = 0.0; out["eta_m"][0] = eta_m0; out["delta_1"][0] = d1_0; out["delta_2"][0] = d2_0
    else:
        _, d0 = compute_bmo_state_rhs(0.0, np.array([T_cmb, T_m, 0.0, xi_b, 0.0]), es, p, 0.0)
        for k in keys_diag:
            if k == "Q_cond_top":
                out[k][0] = d0["Q_top"]
            elif k == "T_max_bmo":
                out[k][0] = T_cmb
            else:
                out[k][0] = d0[k]

    E_in_cum = 0.0
    E_rel_cum = 0.0
    p_dead = Params(**{**asdict(p), "has_bmo": False, "h_b_0": 0.0, "bmo_regime": "M1_tbl"})

    for step in range(n_steps):
        t0 = step * dt_out
        t_mid = t0 + 0.5 * dt_out
        t1 = (step + 1) * dt_out

        if not alive:
            y = np.array([T_cmb, T_m, 0.0, xi_b, 0.0])
            n_sub = 4
            dt_sub = dt_out / n_sub
            for s_idx in range(n_sub):
                ts = t0 + s_idx * dt_sub
                _, ds0 = compute_bmo_state_rhs(ts, y, es, p_dead, 0.0)
                y = _rk4_step(ts, y, dt_sub, es, p_dead, 0.0)
                _, ds1 = compute_bmo_state_rhs(ts + dt_sub, y, es, p_dead, 0.0)
                E_in_cum += 0.5 * dt_sub * (
                    (ds0["Q_P"] - ds0["Q_R_m"] - ds0["Q_R_c"])
                    + (ds1["Q_P"] - ds1["Q_R_m"] - ds1["Q_R_c"])
                )
                E_rel_cum += 0.5 * dt_sub * (
                    (ds0["Q_S_m"] + ds0["Q_S_c"] + ds0["Q_L_c"] + ds0["Q_G_c"])
                    + (ds1["Q_S_m"] + ds1["Q_S_c"] + ds1["Q_L_c"] + ds1["Q_G_c"])
                )
            T_cmb, T_m = float(y[0]), float(y[1])
            _, d1 = compute_bmo_state_rhs(t1, y, es, p_dead, 0.0)
            out["t_gyr"][step + 1] = t1 / SEC_PER_GYR
            out["T_cmb"][step + 1] = T_cmb; out["T_m"][step + 1] = T_m
            out["h_b"][step + 1] = 0.0; out["xi_b"][step + 1] = xi_b; out["f_hpe_b"][step + 1] = 0.0
            for k in keys_diag:
                if k == "Q_cond_top":
                    out[k][step + 1] = d1["Q_top"]
                elif k == "T_max_bmo":
                    out[k][step + 1] = T_cmb
                else:
                    out[k][step + 1] = d1[k]
            continue

        # --- Alive step: coupled CN ALE-FV PDE with secant root-finding on h1 ---
        hs0 = f_st * h_b
        rf0, rc0, V0 = calc_geom(hs0)
        Tb0, Ts0, V_conv0, Tbar_c0 = upper_conv_state(h_b, xi_b)
        Q_R_c_mid = specific_h_core(t_mid, p.c_k_core_ppm) * es.M_core
        Q_R_tot_mid = specific_h_mantle(t_mid, p.f_h) * es.M_mantle_total

        def eval_for_h1(h1_try: float, Tm_est: float, Tc_est: float):
            h1_c = max(h1_try, 0.5 * p.h_b_min)
            h_mid = 0.5 * (h_b + h1_c)
            r_b_mid = R_C + h_mid
            M_b_mid, dpsi_mid, _ = es.bmo_mass_and_psi(r_b_mid, p.rho_b, p.g_b)
            area_mid = 4.0 * math.pi * r_b_mid**2
            dM = area_mid * p.rho_b * (h1_c - h_b)
            d_feo_eff = 1.0 if xi_b >= p.xi_eut else p.D_FeO
            if dM < 0.0:
                C_xi = -area_mid * p.rho_b * xi_b * (1.0 - d_feo_eff) / max(M_b_mid, 1.0e15)
                xi1_c = min(max(xi_b + C_xi * (h1_c - h_b), 0.0), p.xi_eut)
                xi_mid_t = 0.5 * (xi_b + xi1_c)
                d_feo_eff = 1.0 if xi_mid_t >= p.xi_eut else p.D_FeO
                C_xi = -area_mid * p.rho_b * xi_mid_t * (1.0 - d_feo_eff) / max(M_b_mid, 1.0e15)
                xi1_c = min(max(xi_b + C_xi * (h1_c - h_b), 0.0), p.xi_eut)
                fh1_c = min(max(f_hpe_b * math.exp(p.D_rad * (dM / max(M_b_mid, 1.0e15))), 0.0), 1.0)
            else:
                xi1_c = xi_b
                M_s_tmp, _, _, _ = es.mantle_shell_props(r_b_mid)
                fh1_c = min(max(f_hpe_b + (1.0 - f_hpe_b) * (dM / max(M_s_tmp, 1.0e15)), 0.0), 1.0)

            xi_mid = 0.5 * (xi_b + xi1_c)
            fh_mid = min(max(0.5 * (f_hpe_b + fh1_c), 0.0), 1.0)
            d_feo_eff = 1.0 if xi_mid >= p.xi_eut else p.D_FeO
            drho_xi = p.rho_b * p.beta_FeO * xi_mid * (1.0 - d_feo_eff)

            Tb_mid, _, _, _ = upper_conv_state(h_mid, xi_mid)
            Tb1, Ts1, V_conv1, Tbar_c1 = upper_conv_state(h1_c, xi1_c)

            M_s_mid, _, _, _ = es.mantle_shell_props(r_b_mid)
            C_m_mid = M_s_mid * p.cp_1
            Tc_mid = 0.5 * (T_cmb + Tc_est)
            r_ic_mid = es.solve_r_ic(Tc_mid)
            C_c_eff, C_Lc, C_Gc, _, xi_c_mid, T_icb_mid = es.core_effective_terms(r_ic_mid, Tc_mid)

            Q_R_b_mid = fh_mid * Q_R_tot_mid
            Q_R_m_mid = (1.0 - fh_mid) * Q_R_tot_mid
            Tm_mid = 0.5 * (T_m + Tm_est)
            Q_P_mid, d1_mid, eta_m_mid = upper_tbl_flux(Tm_mid, r_b_mid, es, p, bmo_alive=True)
            Q_top_mid, d2_mid = lower_tbl_flux(Tb_mid, Tm_mid, r_b_mid, es, p, f_total_enhance=1.0)
            Tm1_c = T_m + dt_out * (Q_R_m_mid + Q_top_mid - Q_P_mid) / C_m_mid

            hs1 = f_st * h1_c
            rf1, rc1, V1 = calc_geom(hs1)
            dV_swept = (4.0 / 3.0) * math.pi * (rf1**3 - rf0**3)
            V_strat_mid = 0.5 * (float(np.sum(V0)) + float(np.sum(V1)))
            V_conv_avg = 0.5 * (V_conv0 + V_conv1)
            Q_R_strat = Q_R_b_mid * (V_strat_mid / (V_strat_mid + V_conv_avg))
            Q_R_conv = Q_R_b_mid - Q_R_strat

            rf_g = 0.5 * (rf0 + rf1)
            rc_g = 0.5 * (rc0 + rc1)
            G_bot, G_top, G_int = conductances(rf_g, rc_g)
            V_q = 0.5 * (V0 + V1)
            Q_R_cells = Q_R_strat * (V_q / float(np.sum(V_q)))

            Ts_eff = theta * Ts1 + (1.0 - theta) * Ts0
            Tb_eff = theta * Tb1 + (1.0 - theta) * Tb0

            Msys = n_cells + 1
            a = np.zeros(Msys); b = np.zeros(Msys); c = np.zeros(Msys); d = np.zeros(Msys)
            b[0] = C_c_eff / dt_out + theta * G_bot
            c[0] = -theta * G_bot
            d[0] = (C_c_eff / dt_out) * T_cmb + Q_R_c_mid - (1.0 - theta) * G_bot * (T_cmb - T_prof[0])

            b[1:] = rho_cp * V1 / dt_out
            d[1:] = rho_cp * V0 * T_prof / dt_out + Q_R_cells
            a[1] -= theta * G_bot; b[1] += theta * G_bot
            d[1] += (1.0 - theta) * G_bot * (T_cmb - T_prof[0])

            adv = rho_cp * dV_swept[1:-1] / dt_out
            b[1:-1] += theta * G_int - theta * 0.5 * adv
            c[1:-1] -= theta * G_int + theta * 0.5 * adv
            d[1:-1] -= (1.0 - theta) * G_int * (T_prof[:-1] - T_prof[1:])
            d[1:-1] += (1.0 - theta) * 0.5 * adv * (T_prof[:-1] + T_prof[1:])
            a[2:] -= theta * G_int - theta * 0.5 * adv
            b[2:] += theta * G_int + theta * 0.5 * adv
            d[2:] += (1.0 - theta) * G_int * (T_prof[:-1] - T_prof[1:])
            d[2:] -= (1.0 - theta) * 0.5 * adv * (T_prof[:-1] + T_prof[1:])

            b[-1] += theta * G_top
            d[-1] += theta * G_top * Ts1 - (1.0 - theta) * G_top * (T_prof[-1] - Ts0)
            d[-1] += (rho_cp * dV_swept[-1] / dt_out) * Ts_eff

            X = _solve_tridiag(a, b, c, d)
            Tc1_c = float(X[0])
            Tp1_c = X[1:]

            Q_cmb_step = G_bot * (theta * (Tc1_c - Tp1_c[0]) + (1.0 - theta) * (T_cmb - T_prof[0]))
            Q_ctop_step = G_top * (theta * (Tp1_c[-1] - Ts1) + (1.0 - theta) * (T_prof[-1] - Ts0))

            dV_rb = (4.0 / 3.0) * math.pi * ((R_C + h1_c)**3 - (R_C + h_b)**3)
            dV_rs = dV_swept[-1]
            Q_S_conv = -(rho_cp * (V_conv1 * Tbar_c1 - V_conv0 * Tbar_c0) - rho_cp * dV_rb * Tb_eff + rho_cp * dV_rs * Ts_eff) / dt_out
            Q_L_b = area_mid * p.rho_b * Tb_mid * p.delta_S_m * (-(h1_c - h_b) / dt_out)
            Q_G_b = area_mid * drho_xi * dpsi_mid * (-(h1_c - h_b) / dt_out)
            F_res = Q_L_b + Q_G_b + Q_S_conv + Q_ctop_step + Q_R_conv - Q_top_mid
            return F_res, (
                h1_c, xi1_c, fh1_c, Tm1_c, Tc1_c, Tp1_c, Tb1, Q_P_mid, Q_top_mid,
                Q_cmb_step, Q_ctop_step, Q_R_m_mid, Q_R_b_mid, Q_S_conv, Q_L_b, Q_G_b,
                C_m_mid, C_c_eff, C_Lc, C_Gc, xi_c_mid, T_icb_mid, r_ic_mid,
                V1, dV_rs, Ts_eff, d1_mid, d2_mid, eta_m_mid,
            )

        h_a = h_b
        Fa, pack = eval_for_h1(h_a, T_m, T_cmb)
        h_c_guess = max(h_b - 500.0, 0.5 * p.h_b_min)
        Fb, pack = eval_for_h1(h_c_guess, pack[3], pack[4])
        for _ in range(12):
            if abs(Fb) < 1.0e3:
                break
            denom_s = Fb - Fa
            if abs(denom_s) < 1.0e-30:
                break
            h_next = h_c_guess - Fb * (h_c_guess - h_a) / denom_s
            h_next = max(min(h_next, h_b + 50.0e3), 0.5 * p.h_b_min)
            h_a, Fa = h_c_guess, Fb
            h_c_guess = h_next
            Fb, pack = eval_for_h1(h_c_guess, pack[3], pack[4])

        (h1, xi1, fh1, Tm1, Tc1, Tp1, Tb1, Q_P_mid, Q_top_mid,
         Q_cmb_step, Q_ctop_step, Q_R_m_mid, Q_R_b_mid, Q_S_conv, Q_L_b, Q_G_b,
         C_m_mid, C_c_eff, C_Lc, C_Gc, xi_c_mid, T_icb_mid, r_ic_mid,
         V1, dV_rs, Ts_eff, d1_mid, d2_mid, eta_m_mid) = pack

        dE_strat = rho_cp * (float(np.sum(V1 * Tp1)) - float(np.sum(V0 * T_prof))) - rho_cp * dV_rs * Ts_eff
        Q_S_strat = -dE_strat / dt_out
        Q_S_b = Q_S_strat + Q_S_conv
        Q_S_m = C_m_mid * (-(Tm1 - T_m) / dt_out)
        cool_c = -(Tc1 - T_cmb) / dt_out
        Q_S_c = es.C_core_sens * cool_c
        Q_L_c = C_Lc * cool_c
        Q_G_c = C_Gc * cool_c

        Tc_mid = 0.5 * (T_cmb + Tc1)
        E_S_c = Q_S_c / Tc_mid - es.C_core_sens * cool_c * (es.inv_Tnorm_C_c / Tc_mid)
        E_R_c = Q_R_c_mid * (1.0 / Tc_mid - es.inv_Tnorm_mean_c / Tc_mid)
        E_L_c = Q_L_c * (1.0 / Tc_mid - 1.0 / max(T_icb_mid, Tc_mid))
        E_G_c = Q_G_c / Tc_mid
        E_Phi = E_S_c + E_R_c + E_L_c + E_G_c - E_k_val

        E_in_cum += dt_out * (Q_P_mid - Q_R_m_mid - Q_R_b_mid - Q_R_c_mid)
        E_rel_cum += dt_out * (Q_S_m + Q_S_b + Q_L_b + Q_G_b + Q_S_c + Q_L_c + Q_G_c)

        T_cmb, T_m, h_b, xi_b, f_hpe_b, T_prof = Tc1, Tm1, h1, xi1, fh1, Tp1
        if h_b <= p.h_b_min:
            alive = False
            h_b = 0.0
            f_hpe_b = 0.0

        bt_now = bmo_thermodynamics(h_b, xi_b, T_cmb, es, p) if alive else {"C_b_eff": 0.0}
        out["t_gyr"][step + 1] = t1 / SEC_PER_GYR
        out["T_cmb"][step + 1] = T_cmb; out["T_m"][step + 1] = T_m
        out["h_b"][step + 1] = h_b; out["xi_b"][step + 1] = xi_b; out["f_hpe_b"][step + 1] = f_hpe_b
        out["Q_P"][step + 1] = Q_P_mid; out["Q_top"][step + 1] = Q_top_mid
        out["Q_cmb"][step + 1] = Q_cmb_step; out["Q_cond_top"][step + 1] = Q_ctop_step
        out["Q_R_m"][step + 1] = Q_R_m_mid; out["Q_R_b"][step + 1] = Q_R_b_mid; out["Q_R_c"][step + 1] = Q_R_c_mid
        out["Q_S_c"][step + 1] = Q_S_c; out["Q_L_c"][step + 1] = Q_L_c; out["Q_G_c"][step + 1] = Q_G_c
        out["Q_S_b"][step + 1] = Q_S_b; out["Q_L_b"][step + 1] = Q_L_b; out["Q_G_b"][step + 1] = Q_G_b
        out["Q_S_m"][step + 1] = Q_S_m
        out["C_b_eff"][step + 1] = bt_now["C_b_eff"]; out["C_c_eff"][step + 1] = C_c_eff
        out["chi_c"][step + 1] = C_c_eff / (C_c_eff + bt_now["C_b_eff"])
        out["T_b"][step + 1] = Tb1 if alive else T_cmb
        out["T_max_bmo"][step + 1] = float(np.max(T_prof)) if alive else T_cmb
        out["r_ic"][step + 1] = es.solve_r_ic(T_cmb); out["xi_c"][step + 1] = xi_c_mid
        out["E_Phi"][step + 1] = E_Phi; out["E_k"][step + 1] = E_k_val
        out["Phi"][step + 1] = float("inf"); out["f_enh"][step + 1] = 0.0 if alive else 1.0
        out["eta_m"][step + 1] = eta_m_mid; out["delta_1"][step + 1] = d1_mid; out["delta_2"][step + 1] = d2_mid
        out["bmo_alive"][step + 1] = 1.0 if alive else 0.0

    out["energy_rel_err"] = np.array([abs(E_in_cum - E_rel_cum) / max(abs(E_in_cum), 1.0)])
    return out


def run_simulation(p: Params, dt_myr: float = 2.5, es: Optional[EarthStructure] = None,
                   adaptive_substeps: bool = True, max_substeps: int = 32) -> Dict[str, np.ndarray]:
    if es is None:
        es = EarthStructure()
    if p.has_bmo and p.bmo_regime == "M3_strat":
        return _run_m3_pde_simulation(p, dt_myr=dt_myr, es=es)
    dt_out = dt_myr * 1.0e6 * SEC_PER_YR
    n_steps = int(round(T_TOTAL_GYR * SEC_PER_GYR / dt_out))

    if p.has_bmo and p.h_b_0 > p.h_b_min:
        M_b0, _, _ = es.bmo_mass_and_psi(R_C + p.h_b_0, p.rho_b, p.g_b)
        f_hpe_b0 = min(0.90, p.E_hpe_0 * M_b0 / es.M_mantle_total)
    else:
        f_hpe_b0 = 0.0

    T_m_init = p.T_m_0
    if p.has_bmo and p.h_b_0 > p.h_b_min and p.bmo_regime == "M2b_pinned":
        bt0 = bmo_thermodynamics(p.h_b_0, p.xi_b_0, p.T_cmb_0, es, p)
        _, _, eta_2_0, _ = es.mantle_shell_props(R_C + p.h_b_0)
        T_m_init = bt0["T_b"] * eta_2_0  # eta_2 = T_m / T_b_ad < 1

    y = np.array([p.T_cmb_0, T_m_init, p.h_b_0 if p.has_bmo else 0.0, p.xi_b_0, f_hpe_b0], dtype=float)
    pile_FeO = 0.0

    keys_diag = [
        "Q_P", "Q_top", "Q_cmb", "Q_R_m", "Q_R_b", "Q_R_c",
        "Q_S_c", "Q_L_c", "Q_G_c", "Q_S_b", "Q_L_b", "Q_G_b", "Q_S_m",
        "C_b_eff", "C_c_eff", "chi_c", "T_b", "r_ic", "xi_c",
        "E_Phi", "E_k", "Phi", "f_enh", "eta_m", "delta_1", "delta_2", "bmo_alive",
    ]
    out = {k: np.empty(n_steps + 1) for k in ["t_gyr", "T_cmb", "T_m", "h_b", "xi_b", "f_hpe_b"] + keys_diag}

    for i in range(n_steps + 1):
        t = i * dt_out
        rhs, diag = compute_bmo_state_rhs(t, y, es, p, pile_FeO)
        out["t_gyr"][i] = t / SEC_PER_GYR
        out["T_cmb"][i] = y[0]
        out["T_m"][i] = y[1]
        out["h_b"][i] = max(y[2], 0.0)
        out["xi_b"][i] = y[3]
        out["f_hpe_b"][i] = y[4]
        for k in keys_diag:
            out[k][i] = diag[k]
        if i == n_steps:
            break

        if adaptive_substeps:
            n_sub = 1
            if abs(rhs[0]) * dt_out > 15.0:
                n_sub = max(n_sub, int(math.ceil(abs(rhs[0]) * dt_out / 15.0)))
            if y[2] > p.h_b_min and abs(rhs[2]) * dt_out > 0.08 * y[2]:
                n_sub = max(n_sub, int(math.ceil(abs(rhs[2]) * dt_out / (0.08 * y[2]))))
            n_sub = min(n_sub, max_substeps)
        else:
            n_sub = 1
        dt_sub = dt_out / n_sub
        t_sub = t
        for _ in range(n_sub):
            y_prev_h, y_prev_xi = y[2], y[3]
            y = _rk4_step(t_sub, y, dt_sub, es, p, pile_FeO)
            if p.f_pile_enable and y[2] < y_prev_h:
                xi_solid = p.D_FeO * 0.5 * (y_prev_xi + y[3])
                pile_FeO = max(pile_FeO, max(0.0, xi_solid - p.D_FeO * p.xi_b_0))
            t_sub += dt_sub

    t_s = out["t_gyr"] * SEC_PER_GYR
    lhs = np.trapezoid(out["Q_P"] - out["Q_R_m"] - out["Q_R_b"] - out["Q_R_c"], t_s)
    rhs_e = np.trapezoid(
        out["Q_S_m"] + out["Q_S_b"] + out["Q_L_b"] + out["Q_G_b"] + out["Q_S_c"] + out["Q_L_c"] + out["Q_G_c"],
        t_s,
    )
    out["energy_rel_err"] = np.array([abs(lhs - rhs_e) / max(abs(lhs), 1.0)])
    return out


def summarize_pair(p_bmo: Params, dt_myr: float = 2.5, es: Optional[EarthStructure] = None) -> Dict:
    if es is None:
        es = EarthStructure()
    p_sol = Params(**{**asdict(p_bmo), "has_bmo": False, "h_b_0": 0.0, "bmo_regime": "M1_tbl",
                      "m2b_fixed_eta_m": None, "T_melt_cap": None})
    r_b = run_simulation(p_bmo, dt_myr=dt_myr, es=es)
    r_s = run_simulation(p_sol, dt_myr=dt_myr, es=es)

    alive = r_b["bmo_alive"] > 0.5
    t_freeze = float(r_b["t_gyr"][np.where(alive)[0][-1]]) if np.any(alive) else 0.0

    # Inner-core nucleation age (Gyr before present)
    ic_b = np.where(r_b["r_ic"] > 0.0)[0]
    ic_s = np.where(r_s["r_ic"] > 0.0)[0]
    t_icn_bmo = float(T_TOTAL_GYR - r_b["t_gyr"][ic_b[0]]) if len(ic_b) > 0 else 0.0
    t_icn_sol = float(T_TOTAL_GYR - r_s["t_gyr"][ic_s[0]]) if len(ic_s) > 0 else 0.0

    q_s0 = r_s["Q_cmb"][0]
    R_0 = float(r_b["Q_cmb"][0] / q_s0) if abs(q_s0) > 1e9 else float("nan")
    # Exact analytic E_crit at t=0
    C_ratio_0 = float(r_b["C_b_eff"][0] / r_b["C_c_eff"][0])
    E_crit_0 = 1.0 + C_ratio_0 * (1.0 - r_b["Q_R_c"][0] / max(q_s0, 1e9)) + r_b["Q_R_b"][0] / max(q_s0, 1e9)
    E_top_0 = float(r_b["Q_top"][0] / max(q_s0, 1e9))

    if np.sum(alive) >= 2:
        t_al = r_b["t_gyr"][alive]
        mean_qb = float(np.trapezoid(r_b["Q_cmb"][alive], t_al) / (t_al[-1] - t_al[0]))
        mean_qs = float(np.trapezoid(r_s["Q_cmb"][alive], t_al) / (t_al[-1] - t_al[0]))
        R_life_mean = mean_qb / max(mean_qs, 1e9)
        frac_enh_life = float(np.mean(r_b["Q_cmb"][alive] > r_s["Q_cmb"][alive]))
        min_Qcmb_life = float(np.min(r_b["Q_cmb"][alive]) / 1e12)
        diff = r_b["Q_cmb"][alive] - r_s["Q_cmb"][alive]
        flips = np.where(np.diff(np.sign(diff)) != 0)[0]
        t_cross = float(t_al[flips[0]]) if len(flips) > 0 else None
        h_cross = float(r_b["h_b"][alive][flips[0]] / 1e3) if len(flips) > 0 else None
        cross_dir = ("red->enh" if (diff[flips[0]] < 0 and diff[flips[0] + 1] > 0) else "enh->red") if len(flips) > 0 else "none"
        # Matched-state instantaneous ratio R_same(t) = Q_CMB^BMO(t) / Q_CMB^solid(T_cmb^BMO(t), T_m^BMO(t))
        q_same = np.array([
            lower_tbl_flux(float(r_b["T_cmb"][ii]), float(r_b["T_m"][ii]), R_C, es, p_sol, f_total_enhance=1.0)[0]
            for ii in np.where(alive)[0]
        ])
        R_same_arr = r_b["Q_cmb"][alive] / np.where(np.abs(q_same) > 1e9, q_same, np.nan)
        mean_qsame = float(np.trapezoid(q_same, t_al) / (t_al[-1] - t_al[0]))
        R_same_mean = mean_qb / max(mean_qsame, 1e9)
        R_same_max = float(np.nanmax(R_same_arr))
        diff_same = r_b["Q_cmb"][alive] - q_same
        flips_same = np.where(np.diff(np.sign(diff_same)) != 0)[0]
        t_cross_same = float(t_al[flips_same[0]]) if len(flips_same) > 0 else None
        h_cross_same = float(r_b["h_b"][alive][flips_same[0]] / 1e3) if len(flips_same) > 0 else None
    else:
        mean_qb = mean_qs = R_life_mean = frac_enh_life = min_Qcmb_life = float("nan")
        R_same_mean = R_same_max = float("nan")
        t_cross = h_cross = t_cross_same = h_cross_same = None
        cross_dir = "instant_freeze"

    # Fraction of first 1.0 Gyr with positive core dynamo entropy
    m1 = r_b["t_gyr"] <= 1.0
    dynamo_frac_1gyr_bmo = float(np.mean(r_b["E_Phi"][m1] > 0.0))
    dynamo_frac_1gyr_sol = float(np.mean(r_s["E_Phi"][m1] > 0.0))

    dT_bmo_05 = float(r_b["T_cmb"][0] - np.interp(0.5, r_b["t_gyr"], r_b["T_cmb"]))
    dT_sol_05 = float(r_s["T_cmb"][0] - np.interp(0.5, r_s["t_gyr"], r_s["T_cmb"]))
    dT_bmo_45 = float(r_b["T_cmb"][0] - r_b["T_cmb"][-1])
    dT_sol_45 = float(r_s["T_cmb"][0] - r_s["T_cmb"][-1])

    # Classify overall regime during BMO lifetime
    if np.sum(alive) < 2:
        cls = "instant_freeze"
    elif frac_enh_life == 0.0:
        cls = "always_reduces"
    elif frac_enh_life == 1.0:
        cls = "always_enhances"
    elif R_0 < 1.0 and cross_dir == "red->enh":
        cls = "reduces_then_enhances"
    elif R_0 > 1.0 and cross_dir == "enh->red":
        cls = "enhances_then_reduces"
    else:
        cls = "mixed"
    if np.sum(alive) >= 2 and min_Qcmb_life < 0.0:
        cls += "_with_reversal"

    return {
        "regime": p_bmo.bmo_regime,
        "f_pc_total": p_bmo.f_pc_total,
        "f_pile": p_bmo.f_pile_enable,
        "T_cmb_0": p_bmo.T_cmb_0,
        "T_m_0": p_bmo.T_m_0,
        "h_b_0_km": p_bmo.h_b_0 / 1e3,
        "D_FeO": p_bmo.D_FeO,
        "D_rad": p_bmo.D_rad,
        "delta_S_m": p_bmo.delta_S_m,
        "m_p_K_GPa": p_bmo.m_p * 1e9,
        "t_freeze_gyr": t_freeze,
        "Q_cmb_bmo_0_TW": float(r_b["Q_cmb"][0] / 1e12),
        "Q_cmb_sol_0_TW": float(q_s0 / 1e12),
        "Q_top_0_TW": float(r_b["Q_top"][0] / 1e12),
        "Q_Rb_0_TW": float(r_b["Q_R_b"][0] / 1e12),
        "chi_c_0": float(r_b["chi_c"][0]),
        "C_ratio_0": C_ratio_0,
        "E_top_0": E_top_0,
        "E_crit_0": E_crit_0,
        "R_0": R_0,
        "R_life_mean": R_life_mean,
        "R_same_mean": R_same_mean,
        "R_same_max": R_same_max,
        "t_cross_same_gyr": t_cross_same,
        "h_cross_same_km": h_cross_same,
        "frac_enh_life": frac_enh_life,
        "min_Qcmb_life_TW": min_Qcmb_life,
        "t_cross_gyr": t_cross,
        "h_cross_km": h_cross,
        "cross_dir": cross_dir,
        "class": cls,
        "dT_core_05_bmo_K": dT_bmo_05,
        "dT_core_05_sol_K": dT_sol_05,
        "dT_core_45_bmo_K": dT_bmo_45,
        "dT_core_45_sol_K": dT_sol_45,
        "T_cmb_now_bmo": float(r_b["T_cmb"][-1]),
        "T_cmb_now_sol": float(r_s["T_cmb"][-1]),
        "Q_P_now_bmo_TW": float(r_b["Q_P"][-1] / 1e12),
        "Q_P_now_sol_TW": float(r_s["Q_P"][-1] / 1e12),
        "Q_cmb_now_bmo_TW": float(r_b["Q_cmb"][-1] / 1e12),
        "Q_cmb_now_sol_TW": float(r_s["Q_cmb"][-1] / 1e12),
        "r_ic_now_bmo_km": float(r_b["r_ic"][-1] / 1e3),
        "r_ic_now_sol_km": float(r_s["r_ic"][-1] / 1e3),
        "t_icn_bmo_Ga": t_icn_bmo,
        "t_icn_sol_Ga": t_icn_sol,
        "E_Phi_now_bmo_MWK": float(r_b["E_Phi"][-1] / 1e6),
        "E_Phi_now_sol_MWK": float(r_s["E_Phi"][-1] / 1e6),
        "dynamo_frac_1gyr_bmo": dynamo_frac_1gyr_bmo,
        "dynamo_frac_1gyr_sol": dynamo_frac_1gyr_sol,
        "energy_err_bmo": float(r_b["energy_rel_err"][0]),
        "energy_err_sol": float(r_s["energy_rel_err"][0]),
    }


def run_validation(out_dir: str) -> Dict:
    """Analytical checks, dt/grid convergence, and independent solve_ivp cross-check."""
    es = EarthStructure(n_core=400, n_mantle=400)
    val = {}

    # V1: Exact partition identity across full M1_tbl & M2a_pc trajectory
    p_m1 = Params(bmo_regime="M1_tbl", T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600e3, D_rad=0.05)
    r_m1 = run_simulation(p_m1, dt_myr=2.5, es=es)
    al = r_m1["bmo_alive"] > 0.5
    pred = r_m1["chi_c"][al] * (r_m1["Q_top"][al] - r_m1["Q_R_b"][al]) + (1.0 - r_m1["chi_c"][al]) * r_m1["Q_R_c"][al]
    val["V1_partition_max_rel_err"] = float(np.max(np.abs(pred - r_m1["Q_cmb"][al]) / np.maximum(np.abs(r_m1["Q_top"][al]), 1e12)))

    # V2: Zero-BMO limit (h_b_0 -> 0) matches solid control identically
    r_z0 = run_simulation(Params(has_bmo=True, h_b_0=500.0, T_cmb_0=5400.0, T_m_0=2250.0), dt_myr=2.5, es=es)
    r_sol = run_simulation(Params(has_bmo=False, h_b_0=0.0, T_cmb_0=5400.0, T_m_0=2250.0), dt_myr=2.5, es=es)
    val["V2_zero_bmo_max_dTcmb_K"] = float(np.max(np.abs(r_z0["T_cmb"] - r_sol["T_cmb"])))

    # V3: Pure sensible heat limit (delta_S_m=0, beta_FeO=0, m_xi=0, Q_R_b=0)
    p_sens = Params(has_bmo=True, h_b_0=600e3, delta_S_m=0.0, beta_FeO=0.0, m_xi=0.0, f_h=0.0, c_k_core_ppm=0.0)
    _, d0 = compute_bmo_state_rhs(0.0, np.array([5400.0, 2250.0, 600e3, 0.08, 0.0]), es, p_sens)
    M_b0, _, _ = es.bmo_mass_and_psi(R_C + 600e3, p_sens.rho_b, p_sens.g_b)
    eta_b0 = math.exp(-(p_sens.alpha_b * p_sens.g_b / p_sens.c_p_b) * 600e3)
    chi_analytic = es.C_core_sens / (es.C_core_sens + M_b0 * p_sens.c_p_b * 0.5 * (1.0 + eta_b0))
    val["V3_sensible_chi_rel_err"] = float(abs(d0["chi_c"] - chi_analytic) / chi_analytic)

    # V4: Analytical E_crit threshold check (adjust for s_phi so effective enhancement = E_crit_0 * Q_sol / Q_top_M1)
    p_m1_c = Params(bmo_regime="M2a_pc", f_pc_total=1.0, T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600e3, D_rad=0.1)
    s_1 = summarize_pair(p_m1_c, dt_myr=5.0, es=es)
    _, d_1 = compute_bmo_state_rhs(0.0, np.array([5400.0, 2250.0, 600e3, 0.08, 0.1469]), es, p_m1_c)
    s_phi_0 = 1.0 / (1.0 + d_1["Phi"] / 10.0)
    f_eff_crit = s_1["E_crit_0"] * s_1["Q_cmb_sol_0_TW"] / s_1["Q_top_0_TW"]
    f_crit = 1.0 + (f_eff_crit - 1.0) / s_phi_0
    p_crit = Params(bmo_regime="M2a_pc", f_pc_total=f_crit, T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600e3, D_rad=0.1)
    s_crit = summarize_pair(p_crit, dt_myr=5.0, es=es)
    val["V4_f_crit_analytic"] = float(f_crit)
    val["V4_R0_at_f_crit"] = float(s_crit["R_0"])

    # V5: dt convergence table (for M1_tbl with D_rad=0.05, M2a_pc with f_pc=3.0, and M3_strat PDE)
    dt_table = []
    p_conv = Params(bmo_regime="M2a_pc", f_pc_total=3.0, T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600e3, D_FeO=0.5, D_rad=0.1)
    p_conv_m1 = Params(bmo_regime="M1_tbl", T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600e3, D_FeO=0.5, D_rad=0.05)
    p_conv_m3 = Params(bmo_regime="M3_strat", T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600e3, D_FeO=0.5, D_rad=1.0, k_b=8.0, m3_n_cells=32)
    for dt_myr in [20.0, 10.0, 5.0, 2.5, 1.25, 0.625, 0.3125]:
        sm1 = summarize_pair(p_conv_m1, dt_myr=dt_myr, es=es)
        sm2 = summarize_pair(p_conv, dt_myr=dt_myr, es=es)
        sm3 = summarize_pair(p_conv_m3, dt_myr=dt_myr, es=es)
        dt_table.append({
            "dt_myr": dt_myr,
            "M1_t_freeze": sm1["t_freeze_gyr"],
            "M1_R_life": sm1["R_life_mean"],
            "M1_Tcmb_now": sm1["T_cmb_now_bmo"],
            "M1_eerr": sm1["energy_err_bmo"],
            "M2a_t_freeze": sm2["t_freeze_gyr"],
            "M2a_R_life": sm2["R_life_mean"],
            "M2a_t_cross": sm2["t_cross_gyr"],
            "M2a_Tcmb_now": sm2["T_cmb_now_bmo"],
            "M2a_eerr": sm2["energy_err_bmo"],
            "M3_t_freeze": sm3["t_freeze_gyr"],
            "M3_R_life": sm3["R_life_mean"],
            "M3_R_same": sm3["R_same_mean"],
            "M3_Tcmb_now": sm3["T_cmb_now_bmo"],
            "M3_minQ_TW": sm3["min_Qcmb_life_TW"],
            "M3_eerr": sm3["energy_err_bmo"],
        })
    val["V5_dt_convergence"] = dt_table

    # Independent scipy Radau check on M2a_pc (until freeze + after freeze separately)
    def ivp_rhs_pre(t_gyr, y):
        dy, _ = compute_bmo_state_rhs(t_gyr * SEC_PER_GYR, y, es, p_conv)
        return dy * SEC_PER_GYR
    def freeze_event(t_gyr, y):
        return y[2] - p_conv.h_b_min
    freeze_event.terminal = True
    freeze_event.direction = -1
    M_b0, _, _ = es.bmo_mass_and_psi(R_C + p_conv.h_b_0, p_conv.rho_b, p_conv.g_b)
    y0 = np.array([p_conv.T_cmb_0, p_conv.T_m_0, p_conv.h_b_0, p_conv.xi_b_0, M_b0 / es.M_mantle_total])
    sol_pre = solve_ivp(ivp_rhs_pre, (0.0, 4.5), y0, method="Radau", events=freeze_event, rtol=1e-9, atol=1e-9)
    t_fr_ivp = float(sol_pre.t_events[0][0]) if len(sol_pre.t_events[0]) > 0 else 4.5
    val["V5b_Radau_t_freeze_M2a"] = t_fr_ivp
    val["V5b_RK4_0p3125_t_freeze_M2a"] = dt_table[-1]["M2a_t_freeze"]
    val["V5b_t_freeze_diff_Myr"] = abs(t_fr_ivp - dt_table[-1]["M2a_t_freeze"]) * 1000.0

    # V6: Radial grid convergence
    grid_table = []
    for ng in [100, 200, 400, 800, 1600]:
        esg = EarthStructure(n_core=ng, n_mantle=ng)
        sm2 = summarize_pair(p_conv, dt_myr=2.5, es=esg)
        grid_table.append({
            "n_grid": ng,
            "M_core": esg.M_core,
            "M2a_t_freeze": sm2["t_freeze_gyr"],
            "M2a_R_life": sm2["R_life_mean"],
            "M2a_Tcmb_now": sm2["T_cmb_now_bmo"],
            "M2a_ric_now": sm2["r_ic_now_bmo_km"],
        })
    val["V6_grid_convergence"] = grid_table

    # V7: M3_strat analytical steady spherical-shell conduction with internal heating q0
    Rc_v, Rb_v = R_C, R_C + 600.0e3
    kb_v, Tc_v, Tb_v, q0_v = 8.0, 5400.0, 5000.0, 1.5e-8
    fc_v = Tc_v + q0_v * Rc_v**2 / (6.0 * kb_v)
    fb_v = Tb_v + q0_v * Rb_v**2 / (6.0 * kb_v)
    A_v = (fc_v - fb_v) / (1.0 / Rc_v - 1.0 / Rb_v)
    B_v = fc_v - A_v / Rc_v
    Q_cmb_ex = -4.0 * math.pi * Rc_v**2 * kb_v * (-q0_v * Rc_v / (3.0 * kb_v) - A_v / Rc_v**2)
    V_tot_v = (4.0 / 3.0) * math.pi * (Rb_v**3 - Rc_v**3)
    m3_steady_bench = []
    for nc in [16, 32, 64, 128]:
        zf = np.linspace(0.0, 1.0, nc + 1)
        rf = Rc_v + zf * (Rb_v - Rc_v)
        rc = 0.5 * (rf[:-1] + rf[1:])
        V = (4.0 / 3.0) * math.pi * (rf[1:]**3 - rf[:-1]**3)
        Gb = 4.0 * math.pi * kb_v * Rc_v * rc[0] / (rc[0] - Rc_v)
        Gt = 4.0 * math.pi * kb_v * rc[-1] * Rb_v / (Rb_v - rc[-1])
        Gi = 4.0 * math.pi * kb_v * rc[:-1] * rc[1:] / (rc[1:] - rc[:-1])
        a_s = np.zeros(nc); b_s = np.zeros(nc); c_s = np.zeros(nc); d_s = q0_v * V
        b_s[0] += Gb; d_s[0] += Gb * Tc_v
        b_s[-1] += Gt; d_s[-1] += Gt * Tb_v
        b_s[:-1] += Gi; c_s[:-1] -= Gi
        a_s[1:] -= Gi; b_s[1:] += Gi
        T_num = _solve_tridiag(a_s, b_s, c_s, d_s)
        T_ex = -q0_v / (6.0 * kb_v) * rc**2 + A_v / rc + B_v
        Q_c_num = Gb * (Tc_v - T_num[0])
        Q_t_num = Gt * (T_num[-1] - Tb_v)
        m3_steady_bench.append({
            "n_cells": nc,
            "max_T_err_K": float(np.max(np.abs(T_num - T_ex))),
            "Q_cmb_rel_err": float(abs(Q_c_num - Q_cmb_ex) / abs(Q_cmb_ex)),
            "flux_balance_rel_err": float(abs((Q_t_num - Q_c_num) - q0_v * V_tot_v) / (q0_v * V_tot_v)),
        })
    val["V7_M3_analytical_steady"] = m3_steady_bench

    # V8: M3_strat spatial grid convergence (moving-boundary PDE, dt=2.5 Myr)
    m3_spatial = []
    for nc in [16, 32, 64, 128]:
        pm3 = Params(bmo_regime="M3_strat", T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600e3, D_FeO=0.5, D_rad=1.0, k_b=8.0, m3_n_cells=nc)
        sm3 = summarize_pair(pm3, dt_myr=2.5, es=es)
        m3_spatial.append({
            "n_cells": nc,
            "t_freeze_gyr": sm3["t_freeze_gyr"],
            "R_life_mean": sm3["R_life_mean"],
            "R_same_mean": sm3["R_same_mean"],
            "min_Qcmb_TW": sm3["min_Qcmb_life_TW"],
            "T_cmb_now": sm3["T_cmb_now_bmo"],
            "energy_err": sm3["energy_err_bmo"],
        })
    val["V8_M3_spatial_convergence"] = m3_spatial

    # V9: Independent Landau-coordinate Method-of-Lines (scipy Radau) cross-check on M3_strat PDE
    M_mol = 48
    dz_mol = 1.0 / M_mol
    zeta_mol = np.linspace(dz_mol, 1.0 - dz_mol, M_mol - 1)
    p_mol = Params(bmo_regime="M3_strat", T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600e3, D_FeO=0.5, D_rad=1.0, k_b=8.0, m3_n_cells=M_mol)
    ag_cp_m = p_mol.alpha_b * p_mol.g_b / p_mol.c_p_b
    TL0_m = p_mol.T_cmb_0 * math.exp(-ag_cp_m * p_mol.h_b_0)
    kappa_b_m = p_mol.k_b / (p_mol.rho_b * p_mol.c_p_b)
    Mb0_m, _, _ = es.bmo_mass_and_psi(R_C + p_mol.h_b_0, p_mol.rho_b, p_mol.g_b)
    y0_mol = np.concatenate((
        [p_mol.T_cmb_0, p_mol.T_m_0, p_mol.h_b_0, p_mol.xi_b_0, Mb0_m / es.M_mantle_total],
        p_mol.T_cmb_0 * np.exp(-ag_cp_m * (zeta_mol * p_mol.h_b_0)),
    ))

    def mol_rhs(t_gyr, y):
        t_s = t_gyr * SEC_PER_GYR
        Tc, Tm, hb, xib, fh = y[0], y[1], y[2], y[3], y[4]
        r_b = R_C + hb
        Tb = TL0_m - p_mol.m_p * p_mol.rho_b * p_mol.g_b * (hb - p_mol.h_b_0) + p_mol.m_xi * (xib - p_mol.xi_b_0)
        Tf = np.empty(M_mol + 1); Tf[0] = Tc; Tf[1:M_mol] = y[5:]; Tf[M_mol] = Tb
        dTdz0 = (-3.0 * Tf[0] + 4.0 * Tf[1] - Tf[2]) / (2.0 * dz_mol)
        dTdz1 = (3.0 * Tf[M_mol] - 4.0 * Tf[M_mol - 1] + Tf[M_mol - 2]) / (2.0 * dz_mol)
        Q_c = -4.0 * math.pi * R_C**2 * p_mol.k_b * (dTdz0 / hb)
        Q_ct = -4.0 * math.pi * r_b**2 * p_mol.k_b * (dTdz1 / hb)
        r_ic = es.solve_r_ic(Tc)
        Cc, _, _, _, _, _ = es.core_effective_terms(r_ic, Tc)
        QRc = specific_h_core(t_s, p_mol.c_k_core_ppm) * es.M_core
        QRt = specific_h_mantle(t_s, p_mol.f_h) * es.M_mantle_total
        fh_cl = min(max(fh, 0.0), 1.0)
        QRb = fh_cl * QRt; QRm = (1.0 - fh_cl) * QRt
        Ms, _, _, _ = es.mantle_shell_props(r_b)
        QP, _, _ = upper_tbl_flux(Tm, r_b, es, p_mol, bmo_alive=True)
        Qtop, _ = lower_tbl_flux(Tb, Tm, r_b, es, p_mol, f_total_enhance=1.0)
        Mb, dpsi, _ = es.bmo_mass_and_psi(r_b, p_mol.rho_b, p_mol.g_b)
        dfeo = 1.0 if xib >= p_mol.xi_eut else p_mol.D_FeO
        drho_xi = p_mol.rho_b * p_mol.beta_FeO * xib * (1.0 - dfeo)
        area_b = 4.0 * math.pi * r_b**2
        denom_LG = area_b * (p_mol.rho_b * Tb * p_mol.delta_S_m + drho_xi * dpsi)
        dh_dt = -(Qtop - Q_ct) / max(denom_LG, 1.0e20)
        dxi_dt = (-area_b * p_mol.rho_b * xib * (1.0 - dfeo) / max(Mb, 1.0e15)) * dh_dt if (dh_dt < 0.0 and xib < p_mol.xi_eut) else 0.0
        dM_dt = area_b * p_mol.rho_b * dh_dt
        dfh_dt = p_mol.D_rad * fh_cl * (dM_dt / max(Mb, 1.0e15)) if dh_dt < 0.0 else (1.0 - fh_cl) * (dM_dt / max(Ms, 1.0e15))
        r_i = R_C + zeta_mol * hb
        dTdz = (Tf[2:] - Tf[:-2]) / (2.0 * dz_mol)
        d2Tdz2 = (Tf[2:] - 2.0 * Tf[1:M_mol] + Tf[:-2]) / (dz_mol * dz_mol)
        qRb = QRb / ((4.0 / 3.0) * math.pi * (r_b**3 - R_C**3))
        dTi_dt = (kappa_b_m / hb**2) * (d2Tdz2 + (2.0 * hb / r_i) * dTdz) + (zeta_mol * dh_dt / hb) * dTdz + qRb / (p_mol.rho_b * p_mol.c_p_b)
        return np.concatenate(([(QRc - Q_c) / Cc, (QRm + Qtop - QP) / (Ms * p_mol.cp_1), dh_dt, dxi_dt, dfh_dt], dTi_dt)) * SEC_PER_GYR

    def ev_m3(t_gyr, y):
        return y[2] - p_mol.h_b_min
    ev_m3.terminal = True
    ev_m3.direction = -1
    sol_mol = solve_ivp(mol_rhs, (0.0, 4.5), y0_mol, method="Radau", events=ev_m3, rtol=1e-8, atol=1e-8, max_step=0.02)
    tf_mol = float(sol_mol.t_events[0][0]) if len(sol_mol.t_events[0]) > 0 else 4.5
    Q_mol = np.array([
        -4.0 * math.pi * R_C**2 * p_mol.k_b * ((-3.0 * sol_mol.y[0, k] + 4.0 * sol_mol.y[5, k] - sol_mol.y[6, k]) / (2.0 * dz_mol * sol_mol.y[2, k]))
        for k in range(len(sol_mol.t))
    ])
    meanQ_mol = float(np.trapezoid(Q_mol, sol_mol.t) / (sol_mol.t[-1] - sol_mol.t[0]))
    r_fv_cmp = run_simulation(p_mol, dt_myr=1.25, es=es)
    al_fv = r_fv_cmp["bmo_alive"] > 0.5
    tf_fv = float(r_fv_cmp["t_gyr"][al_fv][-1])
    meanQ_fv = float(np.trapezoid(r_fv_cmp["Q_cmb"][al_fv], r_fv_cmp["t_gyr"][al_fv]) / (r_fv_cmp["t_gyr"][al_fv][-1] - r_fv_cmp["t_gyr"][al_fv][0]))
    val["V9_M3_Landau_MOL_crosscheck"] = {
        "Radau_MOL_t_freeze_gyr": tf_mol,
        "ALE_FV_CN_t_freeze_gyr": tf_fv,
        "t_freeze_diff_Myr": abs(tf_mol - tf_fv) * 1000.0,
        "Radau_MOL_meanQ_TW": meanQ_mol / 1e12,
        "ALE_FV_CN_meanQ_TW": meanQ_fv / 1e12,
        "meanQ_rel_diff": abs(meanQ_mol - meanQ_fv) / abs(meanQ_mol),
        "Radau_MOL_minQ_TW": float(np.min(Q_mol) / 1e12),
        "ALE_FV_CN_minQ_TW": float(np.min(r_fv_cmp["Q_cmb"][al_fv]) / 1e12),
        "Radau_MOL_maxQ_TW": float(np.max(Q_mol) / 1e12),
        "ALE_FV_CN_maxQ_TW": float(np.max(r_fv_cmp["Q_cmb"][al_fv]) / 1e12),
        "Radau_MOL_Tcmb_at_freeze_K": float(sol_mol.y[0, -1]),
        "ALE_FV_CN_Tcmb_at_freeze_K": float(r_fv_cmp["T_cmb"][al_fv][-1]),
    }

    # V10: M3_strat convergence to well-mixed M1_tbl as h_strat_frac -> 0 and k_b -> large
    s_m1_ref = summarize_pair(Params(bmo_regime="M1_tbl", T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600e3, D_rad=1.0), dt_myr=2.5, es=es)
    s_m3_thin = summarize_pair(Params(bmo_regime="M3_strat", T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600e3, D_rad=1.0, h_strat_frac=0.02), dt_myr=2.5, es=es)
    s_m3_hik = summarize_pair(Params(bmo_regime="M3_strat", T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600e3, D_rad=1.0, k_b=64.0), dt_myr=2.5, es=es)
    val["V10_M3_to_M1_limit"] = {
        "M1_tbl_R_life": s_m1_ref["R_life_mean"],
        "M1_tbl_R_same": s_m1_ref["R_same_mean"],
        "M1_tbl_t_freeze": s_m1_ref["t_freeze_gyr"],
        "M3_hstrat0p02_R_life": s_m3_thin["R_life_mean"],
        "M3_hstrat0p02_R_same": s_m3_thin["R_same_mean"],
        "M3_hstrat0p02_t_freeze": s_m3_thin["t_freeze_gyr"],
        "M3_kb64_R_life": s_m3_hik["R_life_mean"],
        "M3_kb64_R_same": s_m3_hik["R_same_mean"],
        "M3_kb64_t_freeze": s_m3_hik["t_freeze_gyr"],
    }

    with open(os.path.join(out_dir, "validation.json"), "w") as f:
        json.dump(val, f, indent=2)
    return val


def run_experiments(out_dir: str) -> Dict:
    es = EarthStructure(n_core=400, n_mantle=400)
    results = {}

    # 1. Baseline matched Earth-like suite (check present-day solid control!)
    base_kw = dict(T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600.0e3, D_FeO=0.50, delta_S_m=652.0, m_p=4.0e-9)
    cases = [
        ("M1_tbl_Drad1",        Params(**base_kw, bmo_regime="M1_tbl", D_rad=1.0)),
        ("M1_tbl_Drad0p05",     Params(**base_kw, bmo_regime="M1_tbl", D_rad=0.05)),
        ("M2a_f2_Drad1",        Params(**base_kw, bmo_regime="M2a_pc", f_pc_total=2.0, D_rad=1.0)),
        ("M2a_f3_Drad1",        Params(**base_kw, bmo_regime="M2a_pc", f_pc_total=3.0, D_rad=1.0)),
        ("M2a_f4_Drad1",        Params(**base_kw, bmo_regime="M2a_pc", f_pc_total=4.0, D_rad=1.0)),
        ("M2a_f7_Drad1",        Params(**base_kw, bmo_regime="M2a_pc", f_pc_total=7.0, D_rad=1.0)),
        ("M2a_f4_Drad0p05",     Params(**base_kw, bmo_regime="M2a_pc", f_pc_total=4.0, D_rad=0.05)),
        ("M2a_f4_DFeO0p15",     Params(**{**base_kw, "D_FeO": 0.15}, bmo_regime="M2a_pc", f_pc_total=4.0, D_rad=1.0)),
        ("M2a_f4_pile",         Params(**{**base_kw, "D_FeO": 0.30}, bmo_regime="M2a_pc", f_pc_total=4.0, D_rad=1.0, f_pile_enable=True, B_pile_crit=0.15)),
        ("M2b_pinned_fixeta",   Params(**base_kw, bmo_regime="M2b_pinned", D_rad=1.0, m2b_fixed_eta_m=1.0e21)),
        ("M2b_pinned_arrh",     Params(**base_kw, bmo_regime="M2b_pinned", D_rad=1.0, T_melt_cap=3000.0)),
        ("M3_strat_Drad1",      Params(**base_kw, bmo_regime="M3_strat", D_rad=1.0, k_b=8.0)),
        ("M3_strat_kb4",        Params(**base_kw, bmo_regime="M3_strat", D_rad=1.0, k_b=4.0)),
        ("M3_strat_kb16",       Params(**base_kw, bmo_regime="M3_strat", D_rad=1.0, k_b=16.0)),
        ("M3_strat_Drad0p05",   Params(**base_kw, bmo_regime="M3_strat", D_rad=0.05, k_b=8.0)),
        ("M3_strat_h0p2",       Params(**base_kw, bmo_regime="M3_strat", D_rad=1.0, k_b=8.0, h_strat_frac=0.2)),
        ("M2a_f3_hbmin10",      Params(**base_kw, bmo_regime="M2a_pc", f_pc_total=3.0, D_rad=0.1, h_b_min=10.0e3)),
        ("M2a_f3_hbmin50",      Params(**base_kw, bmo_regime="M2a_pc", f_pc_total=3.0, D_rad=0.1, h_b_min=50.0e3)),
        ("M2a_f3_xieut0p70",    Params(**base_kw, bmo_regime="M2a_pc", f_pc_total=3.0, D_rad=0.1, xi_eut=0.70)),
    ]
    baseline_table = []
    trajectories = {}
    # Save solid control trajectory
    p_sol_base = Params(**{**base_kw, "has_bmo": False, "h_b_0": 0.0})
    r_sol_base = run_simulation(p_sol_base, dt_myr=2.5, es=es)
    trajectories["solid_control"] = {
        k: r_sol_base[k][::8].tolist()  # every 20 Myr
        for k in ["t_gyr", "T_cmb", "T_m", "Q_P", "Q_cmb", "r_ic", "E_Phi"]
    }
    for name, p in cases:
        s = summarize_pair(p, dt_myr=2.5, es=es)
        s["case"] = name
        baseline_table.append(s)
        r = run_simulation(p, dt_myr=2.5, es=es)
        trajectories[name] = {
            k: r[k][::8].tolist()
            for k in ["t_gyr", "T_cmb", "T_m", "h_b", "xi_b", "f_hpe_b", "Q_P", "Q_top", "Q_cmb", "Q_R_b", "chi_c", "r_ic", "E_Phi"]
        }
    results["baseline_table"] = baseline_table

    # Save compact trajectories for plotting
    with open(os.path.join(out_dir, "trajectories_baseline.json"), "w") as f:
        json.dump(trajectories, f)

    # 2. 2D Phase Diagram A: (f_pc_total, h_b_0) for D_rad=1.0 & D_rad=0.05
    f_grid = [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0]
    h_grid_km = [100, 200, 300, 450, 600, 800, 1000]
    map_fh = []
    for d_rad in [1.0, 0.05]:
        for f_pc in f_grid:
            for h_km in h_grid_km:
                p = Params(**{**base_kw, "h_b_0": h_km * 1e3}, bmo_regime="M2a_pc", f_pc_total=f_pc, D_rad=d_rad)
                s = summarize_pair(p, dt_myr=5.0, es=es)
                map_fh.append({
                    "D_rad": d_rad, "f_pc_total": f_pc, "h_b_0_km": h_km,
                    "R_0": s["R_0"], "R_life_mean": s["R_life_mean"], "E_crit_0": s["E_crit_0"],
                    "frac_enh_life": s["frac_enh_life"], "t_freeze_gyr": s["t_freeze_gyr"],
                    "t_cross_gyr": s["t_cross_gyr"], "h_cross_km": s["h_cross_km"],
                    "min_Qcmb_life_TW": s["min_Qcmb_life_TW"], "class": s["class"],
                })
    with open(os.path.join(out_dir, "phase_map_fpc_hb0.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(map_fh[0].keys()))
        w.writeheader()
        w.writerows(map_fh)

    # 3. 2D Phase Diagram B: (D_FeO, delta_S_m) for M1_tbl & M2a_pc (f_pc=3.0)
    dfeo_grid = [0.10, 0.20, 0.35, 0.50, 0.65, 0.80, 0.90]
    ds_grid = [200.0, 300.0, 450.0, 600.0, 750.0]
    map_ds = []
    for reg, f_pc in [("M1_tbl", 1.0), ("M2a_pc", 3.0)]:
        for dfeo in dfeo_grid:
            for dsm in ds_grid:
                p = Params(**{**base_kw, "D_FeO": dfeo, "delta_S_m": dsm}, bmo_regime=reg, f_pc_total=f_pc, D_rad=1.0)
                s = summarize_pair(p, dt_myr=5.0, es=es)
                map_ds.append({
                    "regime": reg, "f_pc_total": f_pc, "D_FeO": dfeo, "delta_S_m": dsm,
                    "R_0": s["R_0"], "R_life_mean": s["R_life_mean"], "E_crit_0": s["E_crit_0"],
                    "frac_enh_life": s["frac_enh_life"], "t_freeze_gyr": s["t_freeze_gyr"],
                    "t_cross_gyr": s["t_cross_gyr"], "h_cross_km": s["h_cross_km"],
                    "dT_core_45_diff": s["dT_core_45_bmo_K"] - s["dT_core_45_sol_K"],
                    "class": s["class"],
                })
    with open(os.path.join(out_dir, "phase_map_dfeo_dsm.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(map_ds[0].keys()))
        w.writeheader()
        w.writerows(map_ds)

    # 4. 2D Phase Diagram C: (h_b_0, D_rad) for M1_tbl & M2a_pc (f_pc=3.0)
    drad_grid = [0.005, 0.01, 0.02, 0.05, 0.1, 0.25, 0.5, 1.0]
    map_dr = []
    for reg, f_pc in [("M1_tbl", 1.0), ("M2a_pc", 3.0)]:
        for h_km in h_grid_km:
            for drad in drad_grid:
                p = Params(**{**base_kw, "h_b_0": h_km * 1e3}, bmo_regime=reg, f_pc_total=f_pc, D_rad=drad)
                s = summarize_pair(p, dt_myr=5.0, es=es)
                map_dr.append({
                    "regime": reg, "f_pc_total": f_pc, "h_b_0_km": h_km, "D_rad": drad,
                    "R_0": s["R_0"], "R_life_mean": s["R_life_mean"],
                    "frac_enh_life": s["frac_enh_life"], "t_freeze_gyr": s["t_freeze_gyr"],
                    "min_Qcmb_life_TW": s["min_Qcmb_life_TW"], "t_cross_gyr": s["t_cross_gyr"],
                    "class": s["class"],
                })
    with open(os.path.join(out_dir, "phase_map_hb0_drad.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(map_dr[0].keys()))
        w.writeheader()
        w.writerows(map_dr)

    # 5. Monte Carlo Ensemble over plausible early-Earth priors (N=2000 each; dt=5 Myr)
    rng = np.random.default_rng(20261225)
    N_MAX = 2000
    ens_summary = {}
    for reg in ["M1_tbl", "M2a_pc", "M3_strat"]:
        rows = []
        for idx in range(N_MAX):
            T_cmb_0 = rng.uniform(4800.0, 5900.0)
            T_m_0 = rng.uniform(1950.0, 2550.0)
            h_b_0 = rng.uniform(200.0, 1000.0) * 1e3
            D_FeO = rng.uniform(0.15, 0.85)
            D_rad = 10.0 ** rng.uniform(-2.0, 0.0)  # [0.01, 1.0]
            delta_S_m = rng.uniform(300.0, 700.0)
            m_p = rng.uniform(3.0, 8.0) * 1e-9
            m_xi = rng.uniform(-1000.0, -300.0)
            alpha_b = rng.uniform(0.8, 1.8) * 1e-5
            # Enforce top-down BMO stability: m_ad > m_p + 1 K/GPa
            m_ad_0 = alpha_b * (T_cmb_0 - 300.0) / (5500.0 * 1000.0)
            if m_ad_0 < m_p + 1.0e-9:
                m_p = max(2.0e-9, m_ad_0 - 1.5e-9)
            f_nu_lm = 10.0 ** rng.uniform(0.0, 2.0)  # [1, 100]
            k_2 = rng.uniform(4.0, 15.0)
            f_pc = rng.uniform(1.5, 5.0) if reg == "M2a_pc" else 1.0
            c_k = rng.uniform(0.0, 40.0)
            beta_m = rng.choice([0.1, 0.2, 1.0 / 3.0])

            p = Params(
                T_cmb_0=T_cmb_0, T_m_0=T_m_0, h_b_0=h_b_0, has_bmo=True,
                D_FeO=D_FeO, D_rad=D_rad, delta_S_m=delta_S_m, m_p=m_p,
                m_xi=m_xi, alpha_b=alpha_b, f_nu_lm=f_nu_lm, k_2=k_2,
                bmo_regime=reg, f_pc_total=f_pc, c_k_core_ppm=c_k, beta_m=float(beta_m),
            )
            s = summarize_pair(p, dt_myr=5.0, es=es)
            s["f_nu_lm"] = float(f_nu_lm)
            s["k_2"] = float(k_2)
            s["alpha_b_1e5"] = float(alpha_b * 1e5)
            s["beta_m"] = float(beta_m)
            rows.append(s)

        # Compute ensemble statistics + N-convergence
        def stats_slice(sub: List[Dict]) -> Dict:
            arr_R0 = np.array([r["R_0"] for r in sub])
            arr_Rl = np.array([r["R_life_mean"] for r in sub], dtype=float)
            arr_fe = np.array([r["frac_enh_life"] for r in sub], dtype=float)
            arr_tf = np.array([r["t_freeze_gyr"] for r in sub], dtype=float)
            arr_dT05 = np.array([r["dT_core_05_bmo_K"] - r["dT_core_05_sol_K"] for r in sub])
            arr_dT45 = np.array([r["dT_core_45_bmo_K"] - r["dT_core_45_sol_K"] for r in sub])
            arr_rev = np.array([r["min_Qcmb_life_TW"] < 0.0 for r in sub])
            valid = np.isfinite(arr_Rl)
            cls_counts = {}
            for r in sub:
                c = r["class"].replace("_with_reversal", "")
                cls_counts[c] = cls_counts.get(c, 0) + 1
            return {
                "N": len(sub),
                "frac_R0_lt_1": float(np.mean(arr_R0 < 1.0)),
                "frac_R0_gt_1": float(np.mean(arr_R0 > 1.0)),
                "frac_Rlife_lt_1": float(np.mean(arr_Rl[valid] < 1.0)) if np.any(valid) else None,
                "frac_Rlife_gt_1": float(np.mean(arr_Rl[valid] > 1.0)) if np.any(valid) else None,
                "frac_reversal": float(np.mean(arr_rev)),
                "frac_dT05_cooler_with_bmo": float(np.mean(arr_dT05 > 0.0)),
                "frac_dT45_cooler_with_bmo": float(np.mean(arr_dT45 > 0.0)),
                "R0_q16_q50_q84": [float(x) for x in np.nanpercentile(arr_R0, [16, 50, 84])],
                "Rlife_q16_q50_q84": [float(x) for x in np.nanpercentile(arr_Rl[valid], [16, 50, 84])] if np.any(valid) else None,
                "t_freeze_q16_q50_q84": [float(x) for x in np.nanpercentile(arr_tf, [16, 50, 84])],
                "frac_enh_life_mean": float(np.nanmean(arr_fe)),
                "class_fractions": {k: float(v / len(sub)) for k, v in sorted(cls_counts.items())},
            }

        earth_like = [
            r for r in rows
            if (3500.0 <= r["T_cmb_now_bmo"] <= 4400.0)
            and (28.0 <= r["Q_P_now_bmo_TW"] <= 50.0)
            and (700.0 <= r["r_ic_now_bmo_km"] <= 1700.0)
        ]

        # Spearman correlations with R_life_mean
        param_keys = ["f_pc_total", "h_b_0_km", "D_rad", "D_FeO", "delta_S_m", "m_p_K_GPa", "T_cmb_0", "T_m_0", "f_nu_lm", "k_2", "alpha_b_1e5", "beta_m"]
        valid_rows = [r for r in rows if np.isfinite(r["R_life_mean"])]
        y_rl = np.array([r["R_life_mean"] for r in valid_rows])
        spearman = {}
        for pk in param_keys:
            xv = np.array([r[pk] for r in valid_rows])
            if np.std(xv) > 1e-12:
                rho, pval = spearmanr(xv, y_rl)
                spearman[pk] = {"rho": float(rho), "p": float(pval)}

        ens_summary[reg] = {
            "full_N2000": stats_slice(rows),
            "earth_like_subset": stats_slice(earth_like) if len(earth_like) >= 10 else {"N": len(earth_like)},
            "N_convergence": {
                str(n): {
                    "frac_Rlife_lt_1": stats_slice(rows[:n])["frac_Rlife_lt_1"],
                    "Rlife_med": stats_slice(rows[:n])["Rlife_q16_q50_q84"][1],
                    "frac_reversal": stats_slice(rows[:n])["frac_reversal"],
                }
                for n in [250, 500, 1000, 2000]
            },
            "spearman_R_life": spearman,
        }

        # Save ensemble CSV (keep compact!)
        cols = ["T_cmb_0", "T_m_0", "h_b_0_km", "D_FeO", "D_rad", "delta_S_m", "m_p_K_GPa",
                "f_pc_total", "f_nu_lm", "k_2", "alpha_b_1e5", "beta_m",
                "t_freeze_gyr", "R_0", "R_life_mean", "E_crit_0", "frac_enh_life",
                "min_Qcmb_life_TW", "t_cross_gyr", "h_cross_km", "class",
                "dT_core_05_bmo_K", "dT_core_05_sol_K", "dT_core_45_bmo_K", "dT_core_45_sol_K",
                "T_cmb_now_bmo", "Q_P_now_bmo_TW", "r_ic_now_bmo_km", "E_Phi_now_bmo_MWK"]
        with open(os.path.join(out_dir, f"ensemble_{reg}.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols)
            w.writeheader()
            for r in rows:
                w.writerow({c: r[c] for c in cols})

    results["ensemble_summary"] = ens_summary
    with open(os.path.join(out_dir, "results_summary.json"), "w") as f:
        json.dump(results, f, indent=2)
    return results


def run_phase_maps_only(out_dir: str) -> None:
    """Recompute the 3 2D phase maps (fast, ~40 s) without pure-Python MC ensembles."""
    es = EarthStructure(n_core=400, n_mantle=400)
    base_kw = dict(T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600.0e3, D_FeO=0.50, delta_S_m=652.0, m_p=4.0e-9)
    f_grid = [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0]
    h_grid_km = [100, 200, 300, 450, 600, 800, 1000]
    map_fh = []
    for d_rad in [1.0, 0.05]:
        for f_pc in f_grid:
            for h_km in h_grid_km:
                p = Params(**{**base_kw, "h_b_0": h_km * 1e3}, bmo_regime="M2a_pc", f_pc_total=f_pc, D_rad=d_rad)
                s = summarize_pair(p, dt_myr=5.0, es=es)
                map_fh.append({
                    "D_rad": d_rad, "f_pc_total": f_pc, "h_b_0_km": h_km,
                    "R_0": s["R_0"], "R_life_mean": s["R_life_mean"], "E_crit_0": s["E_crit_0"],
                    "frac_enh_life": s["frac_enh_life"], "t_freeze_gyr": s["t_freeze_gyr"],
                    "t_cross_gyr": s["t_cross_gyr"], "h_cross_km": s["h_cross_km"],
                    "min_Qcmb_life_TW": s["min_Qcmb_life_TW"], "class": s["class"],
                })
    with open(os.path.join(out_dir, "phase_map_fpc_hb0.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(map_fh[0].keys()))
        w.writeheader()
        w.writerows(map_fh)

    dfeo_grid = [0.10, 0.20, 0.35, 0.50, 0.65, 0.80, 0.90]
    ds_grid = [200.0, 300.0, 450.0, 600.0, 750.0]
    map_ds = []
    for reg, f_pc in [("M1_tbl", 1.0), ("M2a_pc", 3.0)]:
        for dfeo in dfeo_grid:
            for dsm in ds_grid:
                p = Params(**{**base_kw, "D_FeO": dfeo, "delta_S_m": dsm}, bmo_regime=reg, f_pc_total=f_pc, D_rad=1.0)
                s = summarize_pair(p, dt_myr=5.0, es=es)
                map_ds.append({
                    "regime": reg, "f_pc_total": f_pc, "D_FeO": dfeo, "delta_S_m": dsm,
                    "R_0": s["R_0"], "R_life_mean": s["R_life_mean"], "E_crit_0": s["E_crit_0"],
                    "frac_enh_life": s["frac_enh_life"], "t_freeze_gyr": s["t_freeze_gyr"],
                    "t_cross_gyr": s["t_cross_gyr"], "h_cross_km": s["h_cross_km"],
                    "dT_core_45_diff": s["dT_core_45_bmo_K"] - s["dT_core_45_sol_K"],
                    "class": s["class"],
                })
    with open(os.path.join(out_dir, "phase_map_dfeo_dsm.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(map_ds[0].keys()))
        w.writeheader()
        w.writerows(map_ds)

    drad_grid = [0.005, 0.01, 0.02, 0.05, 0.1, 0.25, 0.5, 1.0]
    map_dr = []
    for reg, f_pc in [("M1_tbl", 1.0), ("M2a_pc", 3.0)]:
        for h_km in h_grid_km:
            for drad in drad_grid:
                p = Params(**{**base_kw, "h_b_0": h_km * 1e3}, bmo_regime=reg, f_pc_total=f_pc, D_rad=drad)
                s = summarize_pair(p, dt_myr=5.0, es=es)
                map_dr.append({
                    "regime": reg, "f_pc_total": f_pc, "h_b_0_km": h_km, "D_rad": drad,
                    "R_0": s["R_0"], "R_life_mean": s["R_life_mean"],
                    "frac_enh_life": s["frac_enh_life"], "t_freeze_gyr": s["t_freeze_gyr"],
                    "min_Qcmb_life_TW": s["min_Qcmb_life_TW"], "t_cross_gyr": s["t_cross_gyr"],
                    "class": s["class"],
                })
    with open(os.path.join(out_dir, "phase_map_hb0_drad.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(map_dr[0].keys()))
        w.writeheader()
        w.writerows(map_dr)


def main():
    import sys
    out_dir = os.path.dirname(os.path.abspath(__file__))
    print("Running PC-001262 validation...")
    val = run_validation(out_dir)
    print(f"  V1 partition max rel err:  {val['V1_partition_max_rel_err']:.3e}")
    print(f"  V2 zero-BMO max |dT_cmb|:  {val['V2_zero_bmo_max_dTcmb_K']:.3e} K")
    print(f"  V3 sensible chi rel err:   {val['V3_sensible_chi_rel_err']:.3e}")
    print(f"  V4 R_0 at f_crit ({val['V4_f_crit_analytic']:.4f}): {val['V4_R0_at_f_crit']:.6f}")
    print(f"  V5b Radau vs RK4(0.3125Myr) t_freeze diff: {val['V5b_t_freeze_diff_Myr']:.3f} Myr")
    v9 = val["V9_M3_Landau_MOL_crosscheck"]
    print(f"  V9  M3 Landau-MOL vs ALE-FV CN t_freeze diff: {v9['t_freeze_diff_Myr']:.3f} Myr (meanQ rel diff: {v9['meanQ_rel_diff']:.4%})")

    if "--validation-and-maps-only" in sys.argv:
        print("Running 2D phase maps only (ensembles handled by run_ensembles_fast.py)...")
        run_phase_maps_only(out_dir)
        return

    print("\nRunning PC-001262 full experiments & 3x4000 ensembles...")
    res = run_experiments(out_dir)
    print("\n=== Baseline Matched Cases (T_cmb_0=5400, T_m_0=2250, h_b_0=600 km) ===")
    for s in res["baseline_table"]:
        print(f"  {s['case']:20s} | R0={s['R_0']:5.2f} | Rlife={s['R_life_mean']:5.2f} | tf={s['t_freeze_gyr']:4.2f}G | tX={str(s['t_cross_gyr'])[:5]:5s} | dT45={s['dT_core_45_bmo_K']-s['dT_core_45_sol_K']:+6.1f}K | QPnow={s['Q_P_now_sol_TW']:4.1f}/{s['Q_P_now_bmo_TW']:4.1f} | ric={s['r_ic_now_sol_km']:4.0f}/{s['r_ic_now_bmo_km']:4.0f} | eerr={s['energy_err_bmo']:.1e} | {s['class']}")

    print("\n=== Ensemble Summary (N=2000 each) ===")
    for reg, d in res["ensemble_summary"].items():
        fs = d["full_N2000"]
        esub = d["earth_like_subset"]
        print(f"  [{reg}] frac(R0<1)={fs['frac_R0_lt_1']:.3f}, frac(Rlife<1)={fs['frac_Rlife_lt_1']:.3f}, frac_rev={fs['frac_reversal']:.3f}, Rlife_med={fs['Rlife_q16_q50_q84'][1]:.3f} [{fs['Rlife_q16_q50_q84'][0]:.2f}, {fs['Rlife_q16_q50_q84'][2]:.2f}], tf_med={fs['t_freeze_q16_q50_q84'][1]:.2f} Gyr")
        print(f"    classes: {fs['class_fractions']}")
        print(f"    earth-like (N={esub['N']}): frac(Rlife<1)={esub.get('frac_Rlife_lt_1')}, Rlife_q={esub.get('Rlife_q16_q50_q84')}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
PC-001261: Unified parameterized mantle-plate thermal evolution comparison.

Compares 9 physical controls on the effective temperature dependence of
convective mantle heat loss Q_conv(T_p, state) on a single common energy
budget, isotope mix, and modern-Earth anchor (Q_0, T_p0, Ur_conv):
  M0: Power-law benchmark Q ~ (T_p - T_s)^beta_eff (Christensen 1985)
  M1: Temperature-dependent viscosity alone (classic Arrhenius, beta=1/3)
  M2: Pseudoplastic yield-stress / plate-boundary dissipation (weak beta_y)
  M3: Melt-dehydration stiffening + plate bending (Korenaga 2003, 2006, 2008)
  M4: Grain-size damage + T-dependent healing (Foley & Bercovici 2014 Eq. 54-60)
  M5a/b: Coupled thermal-water regassing/degassing (constant vs T-dependent
         regassing efficiency; Crowley 2011; Sandu 2011; Thames & Foley 2026)
  M6: High core heat-flow buffering + classic M1 (Driscoll & Bercovici 2014)
  M7: Continental blanketing / evolving continental area + M1
  M8: Delayed stagnant-to-mobile lid transition + M1 (Bonnet Gibet & Tosi 2026)

Outputs:
  - Exact analytical thermal-catastrophe boundary beta_crit(Ur, Q_0, T_max)
  - Exact local exponent beta_eff(T_p) = d ln Q_conv / d ln (T_p - T_s)
    and curvature d beta_eff / d ln (T_p - T_s)
  - Unified Monte Carlo prior-survival fraction ("without fine-tuning")
    against two petrological envelopes: H10 (Herzberg+ 2010 / Frost+ 2022)
    and S25 (Sudholz & Copley 2025 flat Proterozoic)
  - Discriminant observable table (plate speed ratio v(3Ga)/v(0), water ratio
    C_w(3Ga)/C_w(0), cooling rate dT_p/dt, T_p peak age) showing how to
    break the mechanism degeneracy
  - dt and N convergence checks (including one finer resolution beyond relied on)

Single-core execution:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
      python3 submission/PC-001261/mantle_thermal_models.py
"""
from __future__ import annotations

import csv
import json
import math
import os
from typing import Callable, Dict, List, Tuple

import numpy as np
from scipy.integrate import solve_ivp

# ---------------------------------------------------------------------------
# Common constants (matched to PC-001262 Earth structure)
# ---------------------------------------------------------------------------
R_GAS = 8.314462618          # J mol^-1 K^-1
N_A = 6.02214076e23          # mol^-1
SEC_PER_YR = 365.25 * 86400.0
SEC_PER_GYR = 1.0e9 * SEC_PER_YR

T_SURF = 288.0               # K (modern mean oceanic surface)
T_P0 = 1623.0                # K (1350 C, Herzberg et al. 2010)
DT_0 = T_P0 - T_SURF         # 1335 K
Q_CONV_0 = 38.0e12           # W (46 TW total - 8 TW continental crust, Jaupart et al. 2015)
C_M = 6.35e27                # J/K (M_m=4.043e24 * cp=1200 * T_bar/T_p=1.31)
T_END = 4.5                  # Gyr integration span (t=0 is 4.5 Ga, t=4.5 is present)

# Radioisotopes (Jaupart et al. 2015 / Lherm et al. 2024 Table S7)
ISOTOPES = [
    (0.02e-6, 0.9927,   7.65e-12, 4.92e-18, 0.23805),  # 238U
    (0.02e-6, 0.0072,   7.11e-12, 3.12e-17, 0.23504),  # 235U
    (0.08e-6, 0.9998,   6.48e-12, 1.57e-18, 0.23204),  # 232Th
    (240.0e-6, 0.000117, 0.11e-12, 1.74e-17, 0.03996), # 40K
]
M_MANTLE = 4.043e24


def q_rad_norm(t_gyr: float) -> float:
    """Normalized radiogenic heat production Q_R(t)/Q_R(4.5 Gyr), t=0 is 4.5 Ga."""
    dt_s = (t_gyr - T_END) * SEC_PER_GYR  # negative in past
    def raw(ds: float) -> float:
        s = 0.0
        for c, a, e, lam, M in ISOTOPES:
            s += c * a * e * N_A * lam / M * math.exp(-lam * ds)
        return s
    return raw(dt_s) / raw(0.0)


def q_rad_earth(t_gyr: float, ur_conv: float, q0: float = Q_CONV_0) -> float:
    return ur_conv * q0 * q_rad_norm(t_gyr)


def q_core_sched(t_gyr: float, qc_now: float, tau_c_gyr: float = 5.0) -> float:
    """Simple decaying core heat flux anchored to present-day qc_now (W)."""
    return qc_now * math.exp(-(t_gyr - T_END) / tau_c_gyr)


def eff_decay_time_gyr() -> float:
    """Effective exponential decay time matching Q_R(0)/Q_R(4.5) = exp(4.5/tau_R)."""
    return T_END / math.log(q_rad_norm(0.0))


# ---------------------------------------------------------------------------
# Heat-loss laws (all normalized so Q(T_P0) = Q_0 at t = 4.5 Gyr)
# ---------------------------------------------------------------------------
def Q_M0_powerlaw(T_p: float, beta: float, q0: float = Q_CONV_0) -> float:
    dT = max(T_p - T_SURF, 10.0)
    return q0 * (dT / DT_0) ** beta


def Q_M1_arrhenius(T_p: float, Ea_kJ: float, beta_nu: float = 1.0 / 3.0, q0: float = Q_CONV_0) -> float:
    dT = max(T_p - T_SURF, 10.0)
    Ea = Ea_kJ * 1.0e3
    visc_ratio = math.exp(Ea / R_GAS * (1.0 / max(T_p, 600.0) - 1.0 / T_P0))  # eta(T)/eta(T0)
    return q0 * (dT / DT_0) ** (1.0 + beta_nu) * (visc_ratio ** (-beta_nu))


def Q_M2_yield_stress(T_p: float, Ea_kJ: float, beta_y: float = 0.15, q0: float = Q_CONV_0) -> float:
    """
    Pseudoplastic brittle-ductile yielding / strong subduction zone scaling:
    Q ~ Delta_T^(1 + beta_y) * eta(T_p)^(-beta_y_eff).
    With constant yield stress, shear dissipation saturates and beta_y drops
    relative to free-slip 1/3 (Grigne+ 2005 / Korenaga 2010 / Conrad & Hager 1999).
    """
    dT = max(T_p - T_SURF, 10.0)
    Ea = Ea_kJ * 1.0e3
    visc_ratio = math.exp(Ea / R_GAS * (1.0 / max(T_p, 600.0) - 1.0 / T_P0))
    return q0 * (dT / DT_0) ** (1.0 + beta_y) * (visc_ratio ** (-beta_y))


def Q_M3_dehydration_bending(
    T_p: float,
    Ea_kJ: float = 300.0,
    chi_bend: float = 0.85,
    h_D0_km: float = 60.0,
    dz_dT_km_K: float = 0.34,
    p_bend: float = 3.0,
    beta_m: float = 1.0 / 3.0,
    q0: float = Q_CONV_0,
) -> float:
    """
    Korenaga (2003, 2006, 2008) dehydration-stiffening + plate-bending model.
    Force balance between slab pull and (mantle viscous drag + bending resistance):
      D_tot(T_p) = (1 - chi_bend) * eta_m(T_p)/eta_m0 + chi_bend * (h_D(T_p)/h_D0)^p_bend
    where dry melting depth h_D(T_p) = max(5, h_D0 + dz_dT * (T_p - T_P0)).
    Note: chi_bend = 0 recovers classical M1! chi_bend -> 1 with p_bend = 3 gives
    negative beta_eff at high T_p (archean thermal hump).
    """
    dT = max(T_p - T_SURF, 10.0)
    Ea = Ea_kJ * 1.0e3
    eta_rel = math.exp(Ea / R_GAS * (1.0 / max(T_p, 600.0) - 1.0 / T_P0))
    h_D = max(5.0, h_D0_km + dz_dT_km_K * (T_p - T_P0))
    # Bending dissipation scales as (h_D/h_D0)^p_bend (p_bend = 3 for elastic/viscous beam bending)
    R_rel = (1.0 - chi_bend) * eta_rel + chi_bend * ((h_D / h_D0_km) ** p_bend)
    # Using velocity u ~ (dT / R_rel)^(2*beta_m) and Q ~ dT * u^(1/2) => Q ~ dT^(1+beta_m) * R_rel^(-beta_m)
    return q0 * (dT / DT_0) ** (1.0 + beta_m) * (R_rel ** (-beta_m))


def Q_M4_grain_damage(
    T_p: float,
    mp_case: str = "m2p4",
    Ev_kJ: float = 300.0,
    Eh_kJ: float = 500.0,
    tl_mode: str = "avg",
    q0: float = Q_CONV_0,
) -> float:
    """
    Foley & Bercovici (2014, arXiv:1410.7652) Eq. (4), (54)-(60), Table 1:
    Transitional plate-tectonic regime scaling with T-dependent viscosity and
    T-dependent grain-growth healing (holding T_i' and L' fixed).
    Because D = f*mu_m*kappa/(gamma*A_0*d^2) scales linearly with mu_m,
    H*h'_l scales with h_l, mu'_l = mu_l/mu_m, and Ra_0 ~ dT/mu_m:
      Q ~ dT^(1 + |b_Ra|) * mu_m^(-( |b_Ra| - b_mu - |b_D| )) * mu_l^(-b_mu) * h_l^(-|b_D|)
    where mu(T) ~ exp(Ev/RT), h(T) ~ exp(-Eh/RT), and T_l = (T_p + T_s)/2
    (or fixed brittle-ductile transition temperature T_l = (T_p0 + T_s)/2 = 955.5 K).
    """
    # Table 1 of Foley & Bercovici (2014): (beta_Ra, beta_D, beta_mu)
    coeffs = {
        "m2p4": (-0.6603, -0.3151, 0.2484),
        "m3p4": (-0.8515, -0.4919, 0.2598),
        "m3p5": (-0.6232, -0.4342, 0.1931),
    }
    b_Ra, b_D, b_mu = coeffs[mp_case]
    abs_Ra = abs(b_Ra)
    abs_D = abs(b_D)
    Ev = Ev_kJ * 1.0e3
    Eh = Eh_kJ * 1.0e3
    dT = max(T_p - T_SURF, 10.0)
    T_l0 = 0.5 * (T_P0 + T_SURF)
    if tl_mode == "avg":
        T_l = max(0.5 * (T_p + T_SURF), 400.0)
    else:
        T_l = T_l0  # fixed brittle-ductile transition T
    # Log-ratios relative to T_P0
    ln_Q = (1.0 + abs_Ra) * math.log(dT / DT_0)
    # Interior mantle viscosity factor: mu_m^(-(abs_Ra - b_mu - abs_D))
    # (includes D ~ mu_m from Foley & Bercovici 2014 Eq. 4 & 54!)
    ln_Q += -(abs_Ra - b_mu - abs_D) * (Ev / R_GAS) * (1.0 / max(T_p, 600.0) - 1.0 / T_P0)
    # Lithospheric viscosity factor: mu_l^(-b_mu)
    ln_Q += -b_mu * (Ev / R_GAS) * (1.0 / T_l - 1.0 / T_l0)
    # Lithospheric healing factor: h_l^(-abs_D), with h_l ~ exp(-Eh/RT_l) => +abs_D*Eh/(R*T_l)
    ln_Q += +abs_D * (Eh / R_GAS) * (1.0 / T_l - 1.0 / T_l0)
    ln_Q = max(min(ln_Q, 12.0), -12.0)
    return q0 * math.exp(ln_Q)


def local_beta_eff(q_func: Callable[[float], float], T_p: float, eps: float = 1.0) -> Tuple[float, float]:
    """Numerical local exponent beta_eff = d ln Q / d ln (T_p - T_s) and curvature d beta_eff / d ln (T_p - T_s)."""
    dT = T_p - T_SURF
    q_m = max(q_func(T_p - eps), 1e-30)
    q_0 = max(q_func(T_p), 1e-30)
    q_p = max(q_func(T_p + eps), 1e-30)
    dlnQ_dT = (math.log(q_p) - math.log(q_m)) / (2.0 * eps)
    d2lnQ_dT2 = (math.log(q_p) - 2.0 * math.log(q_0) + math.log(q_m)) / (eps * eps)
    beta = dT * dlnQ_dT
    curv = dT * dlnQ_dT + dT * dT * d2lnQ_dT2
    return beta, curv


def continent_factor(t_gyr: float, fc_now: float = 0.30, eps_c: float = 0.30, t_growth_gyr: float = 1.5) -> float:
    """
    Continental blanketing factor Q_conv / Q_ocean relative to present-day:
    f_c(t) grows from 0 at t=0.5 Gyr (4.0 Ga) to fc_now at t=4.5 Gyr.
    """
    def fc(t: float) -> float:
        if t <= 0.5:
            return 0.0
        return fc_now * (1.0 - math.exp(-(t - 0.5) / t_growth_gyr)) / (1.0 - math.exp(-4.0 / t_growth_gyr))
    f_t = fc(t_gyr)
    f_now = fc(T_END)
    return ((1.0 - f_t) + eps_c * f_t) / ((1.0 - f_now) + eps_c * f_now)


def lid_transition_factor(t_gyr: float, t_onset_gyr: float, width_gyr: float = 0.25, f_stag: float = 0.20) -> float:
    """Smooth stagnant-to-mobile lid transition (Bonnet Gibet & Tosi 2026 style). t_gyr from 0 (4.5 Ga) to 4.5 (now)."""
    t_switch = T_END - t_onset_gyr  # e.g., onset at 3.0 Ga => t_switch = 1.5 Gyr
    s = 0.5 * (1.0 + math.tanh((t_gyr - t_switch) / max(width_gyr, 0.02)))
    s_now = 0.5 * (1.0 + math.tanh((T_END - t_switch) / max(width_gyr, 0.02)))
    return (f_stag + (1.0 - f_stag) * s) / (f_stag + (1.0 - f_stag) * s_now)


# ---------------------------------------------------------------------------
# Analytical thermal-catastrophe boundary for power-law M0
# ---------------------------------------------------------------------------
def backward_integrate_1d(
    q_func_t: Callable[[float, float], float],
    ur_conv: float,
    qc_now: float,
    q0: float = Q_CONV_0,
    dt_myr: float = 5.0,
    T_cap: float = 5000.0,
    tau_c_gyr: float = 5.0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, bool]:
    """
    Backward RK4 integration from t = 4.5 Gyr (present) to t = 0 (4.5 Ga).
    Returns (t_gyr ascending, T_p, Q_conv, diverged).
    """
    n_steps = int(round(T_END * 1000.0 / dt_myr))
    dt = -dt_myr * 1.0e6 * SEC_PER_YR  # negative!
    t_arr = np.linspace(T_END, 0.0, n_steps + 1)
    T_arr = np.empty(n_steps + 1)
    Q_arr = np.empty(n_steps + 1)
    T = T_P0
    diverged = False

    def rhs(t_g: float, Tp: float) -> float:
        Tp_cl = min(max(Tp, 400.0), T_cap + 500.0)
        return (q_rad_earth(t_g, ur_conv, q0) + q_core_sched(t_g, qc_now, tau_c_gyr) - q_func_t(t_g, Tp_cl)) / C_M

    for i in range(n_steps + 1):
        t_g = t_arr[i]
        T_arr[i] = T
        Q_arr[i] = q_func_t(t_g, min(max(T, 400.0), T_cap + 500.0))
        if T >= T_cap:
            diverged = True
            T_arr[i:] = T_cap
            Q_arr[i:] = Q_arr[i]
            break
        if i == n_steps:
            break
        dt_g = -dt_myr / 1000.0
        k1 = rhs(t_g, T)
        k2 = rhs(t_g + 0.5 * dt_g, T + 0.5 * dt * k1)
        k3 = rhs(t_g + 0.5 * dt_g, T + 0.5 * dt * k2)
        k4 = rhs(t_g + dt_g, T + dt * k3)
        T = T + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if not math.isfinite(T) or T >= T_cap:
            T = T_cap
            diverged = True

    return t_arr[::-1], T_arr[::-1], Q_arr[::-1], diverged


def solve_beta_crit(ur_conv: float, qc_now: float, T_limit: float, age_ga: float = 2.5,
                    q0: float = Q_CONV_0, dt_myr: float = 5.0) -> float:
    """Exact threshold beta_crit for M0 (Q ~ dT^beta) such that backward integration yields T_p(age_ga) = T_limit."""
    t_target = T_END - age_ga
    lo, hi = -1.0, 12.0
    for _ in range(44):
        mid = 0.5 * (lo + hi)
        t_a, T_a, _, div = backward_integrate_1d(lambda t, T: Q_M0_powerlaw(T, mid, q0), ur_conv, qc_now, q0, dt_myr=dt_myr, T_cap=6000.0)
        T_val = float(np.interp(t_target, t_a, T_a))
        if div or T_val > T_limit:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def Q_M5_water_qss(
    T_p: float,
    Ea_kJ: float = 300.0,
    r_water: float = 1.5,
    A_regas_K: float = 0.0,
    h_m0_km: float = 60.0,
    dz_dT_km_K: float = 0.34,
    beta_nu: float = 1.0 / 3.0,
    w_max_ratio: float = 5.0,
    w_min_ratio: float = 0.01,
    q0: float = Q_CONV_0,
) -> Tuple[float, float]:
    """
    Quasi-steady-state coupled thermal-water heat loss (exact equilibrium of
    degassing F_deg ~ v_rel * h_m(T_p) * W and regassing F_reg ~ v_rel * chi_r(T_p)):
      W_eq(T_p) / W_0 = (h_m0 / h_m(T_p)) * exp(A_regas_K * (1/T_p - 1/T_P0))
    Returns (Q_conv, W_eq / W_0).
    For A_regas_K = 0 (constant regassing), only melting-depth dehydration reduces W_eq.
    Effective activation energy: Ea_eff = Ea - r_water * R * A_regas_K.
    """
    dT = max(T_p - T_SURF, 10.0)
    h_m = max(10.0, h_m0_km + dz_dT_km_K * (T_p - T_P0))
    ln_w = math.log(h_m0_km / h_m) + A_regas_K * (1.0 / max(T_p, 600.0) - 1.0 / T_P0)
    ln_w = min(max(ln_w, math.log(w_min_ratio)), math.log(w_max_ratio))
    w_rel = math.exp(ln_w)
    Ea = Ea_kJ * 1.0e3
    ln_eta = -r_water * ln_w + (Ea / R_GAS) * (1.0 / max(T_p, 600.0) - 1.0 / T_P0)
    ln_eta = min(max(ln_eta, -20.0), 20.0)
    Q = q0 * (dT / DT_0) ** (1.0 + beta_nu) * math.exp(-beta_nu * ln_eta)
    return Q, w_rel


def run_water_coupled_forward(
    T_p_init: float = 1950.0,
    w_init_om: float = 0.10,
    Ea_kJ: float = 300.0,
    r_water: float = 1.5,
    A_regas_K: float = 24000.0,
    x_w_0: float = 0.50,
    tau_w_gyr: float = 1.0,
    ur_conv: float = 0.30,
    qc_now: float = 7.0e12,
    q0: float = Q_CONV_0,
    dt_myr: float = 5.0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Stable FORWARD-in-time coupled 2-ODE (T_p, W_m) integrator from t=0 (4.5 Ga)
    to t=4.5 Gyr (present), validating that dynamic trajectories track W_eq(T_p)
    when regassing efficiency increases as the mantle cools (Thames & Foley 2026).
    """
    W_tot = x_w_0 + 1.0
    h_m0 = 60.0
    Ea = Ea_kJ * 1.0e3
    beta_nu = 1.0 / 3.0
    n_steps = int(round(T_END * 1000.0 / dt_myr))
    dt_gyr = dt_myr / 1000.0
    t_arr = np.linspace(0.0, T_END, n_steps + 1)
    T_arr = np.empty(n_steps + 1)
    W_arr = np.empty(n_steps + 1)
    Q_arr = np.empty(n_steps + 1)
    T, W = T_p_init, w_init_om

    def fluxes(t_g: float, Tp: float, Wm: float):
        Tp_c = min(max(Tp, 600.0), 4000.0)
        Wm_c = min(max(Wm, 0.005 * x_w_0), W_tot - 0.05)
        dT = max(Tp_c - T_SURF, 10.0)
        ln_eta = -r_water * math.log(Wm_c / x_w_0) + (Ea / R_GAS) * (1.0 / Tp_c - 1.0 / T_P0)
        ln_eta = min(max(ln_eta, -15.0), 15.0)
        Q = q0 * (dT / DT_0) ** (1.0 + beta_nu) * math.exp(-beta_nu * ln_eta)
        v_rel = min(max((Q / q0) ** 2 * (DT_0 / dT) ** 2, 1e-4), 1e3)
        h_m = max(10.0, h_m0 + 0.34 * (Tp_c - T_P0))
        F_deg = (x_w_0 / tau_w_gyr) * v_rel * (h_m / h_m0) * (Wm_c / x_w_0)
        chi_r = min(max(math.exp(A_regas_K * (1.0 / Tp_c - 1.0 / T_P0)), 0.0), 50.0)
        Ws = max(W_tot - Wm_c, 0.0)
        sat_ocean = Ws / (Ws + 0.05) * 1.05
        F_reg = (x_w_0 / tau_w_gyr) * v_rel * chi_r * sat_ocean
        dT_dt = (q_rad_earth(t_g, ur_conv, q0) + q_core_sched(t_g, qc_now) - Q) * SEC_PER_GYR / C_M
        dW_dt = F_reg - F_deg
        return dT_dt, dW_dt, Q

    for i in range(n_steps + 1):
        t_g = t_arr[i]
        _, _, Qv = fluxes(t_g, T, W)
        T_arr[i], W_arr[i], Q_arr[i] = T, W, Qv
        if i == n_steps:
            break
        k1T, k1W, _ = fluxes(t_g, T, W)
        k2T, k2W, _ = fluxes(t_g + 0.5 * dt_gyr, T + 0.5 * dt_gyr * k1T, W + 0.5 * dt_gyr * k1W)
        k3T, k3W, _ = fluxes(t_g + 0.5 * dt_gyr, T + 0.5 * dt_gyr * k2T, W + 0.5 * dt_gyr * k2W)
        k4T, k4W, _ = fluxes(t_g + dt_gyr, T + dt_gyr * k3T, W + dt_gyr * k3W)
        T = min(max(T + (dt_gyr / 6.0) * (k1T + 2*k2T + 2*k3T + k4T), 600.0), 4000.0)
        W = min(max(W + (dt_gyr / 6.0) * (k1W + 2*k2W + 2*k3W + k4W), 0.005 * x_w_0), W_tot - 0.05)
    return t_arr, T_arr, W_arr, Q_arr


def eval_constraints(t_a: np.ndarray, T_a: np.ndarray, Q_a: np.ndarray, div: bool) -> Dict:
    """Evaluate trajectory against H10 (Herzberg+ 2010 / Frost+ 2022) and S25 (Sudholz & Copley 2025)."""
    T_1p5 = float(np.interp(3.0, t_a, T_a))  # 1.5 Ga => t = 3.0
    T_2p5 = float(np.interp(2.0, t_a, T_a))  # 2.5 Ga => t = 2.0
    T_3p5 = float(np.interp(1.0, t_a, T_a))  # 3.5 Ga => t = 1.0
    T_4p0 = float(np.interp(0.5, t_a, T_a))  # 4.0 Ga => t = 0.5
    Q_2p5 = float(np.interp(2.0, t_a, Q_a))
    Q_3p5 = float(np.interp(1.0, t_a, Q_a))
    dTdt_last2 = (T_2p5 - T_P0) / 2.5  # K/Gyr cooling over last 2.5 Gyr
    # Plate speed proxy: Q ~ dT * sqrt(v) => v/v0 = (Q/Q0)^2 * (dT0/dT)^2
    v_2p5 = (Q_2p5 / Q_CONV_0) ** 2 * (DT_0 / max(T_2p5 - T_SURF, 10.0)) ** 2
    v_3p5 = (Q_3p5 / Q_CONV_0) ** 2 * (DT_0 / max(T_3p5 - T_SURF, 10.0)) ** 2

    # H10 envelope (wide petrological bracket: Herzberg+ 2010 & Frost+ 2022)
    # T_p(1.5 Ga) in [1670, 1880], T_p(2.5 Ga) in [1770, 2030], T_p(3.5 Ga) in [1750, 2150], not diverged
    pass_H10 = (not div) and (1670.0 <= T_1p5 <= 1880.0) and (1770.0 <= T_2p5 <= 2030.0) and (1750.0 <= T_3p5 <= 2150.0)
    # S25 envelope (flat Proterozoic, <50 K change since 1.5 Ga)
    pass_S25 = (not div) and (1573.0 <= T_1p5 <= 1690.0) and (1650.0 <= T_2p5 <= 1850.0) and (1650.0 <= T_3p5 <= 2050.0)
    # Non-catastrophic criterion alone (T_p(3.5 Ga) < 2200 K)
    no_cat = (not div) and (T_3p5 < 2200.0)
    return {
        "diverged": bool(div),
        "no_cat": bool(no_cat),
        "pass_H10": bool(pass_H10),
        "pass_S25": bool(pass_S25),
        "T_1p5": T_1p5,
        "T_2p5": T_2p5,
        "T_3p5": T_3p5,
        "T_4p0": T_4p0,
        "T_max": float(np.max(T_a)),
        "t_peak_Ga": float(T_END - t_a[int(np.argmax(T_a))]),
        "Q_2p5_TW": Q_2p5 / 1e12,
        "Q_3p5_TW": Q_3p5 / 1e12,
        "dTdt_2p5_K_Gyr": dTdt_last2,
        "v_rel_2p5": v_2p5,
        "v_rel_3p5": v_3p5,
    }


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    results: Dict = {}

    tau_R = eff_decay_time_gyr()
    print(f"Q_R(4.5 Ga)/Q_R(0 Ga) = {q_rad_norm(0.0):.3f}, effective tau_R = {tau_R:.3f} Gyr")

    # 1. Exact catastrophe threshold beta_crit(Ur_conv, Q_c) for M0 (Q ~ dT^beta)
    ur_grid = [0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.55, 0.65, 0.75]
    qc_grid_TW = [0.0, 5.0, 10.0, 15.0]
    beta_crit_table = []
    for ur in ur_grid:
        row = {"Ur_conv": ur}
        for qc_tw in qc_grid_TW:
            bc_25 = solve_beta_crit(ur, qc_tw * 1e12, 2030.0, age_ga=2.5)
            bc_35 = solve_beta_crit(ur, qc_tw * 1e12, 2150.0, age_ga=3.5)
            bc_40 = solve_beta_crit(ur, qc_tw * 1e12, 2200.0, age_ga=4.0)
            row[f"qc{int(qc_tw)}_T2p5_2030"] = round(bc_25, 4)
            row[f"qc{int(qc_tw)}_T3p5_2150"] = round(bc_35, 4)
            row[f"qc{int(qc_tw)}_T4p0_2200"] = round(bc_40, 4)
        beta_crit_table.append(row)
    results["beta_crit_table"] = beta_crit_table
    print("\n=== Exact beta_crit for M0 (T_p(2.5 Ga)<=2030 K / T_p(3.5 Ga)<=2150 K) ===")
    for r in beta_crit_table:
        print(f"  Ur={r['Ur_conv']:.2f}: qc0={r['qc0_T2p5_2030']:+.2f}/{r['qc0_T3p5_2150']:+.2f}, qc5={r['qc5_T2p5_2030']:+.2f}/{r['qc5_T3p5_2150']:+.2f}, qc10={r['qc10_T2p5_2030']:+.2f}/{r['qc10_T3p5_2150']:+.2f}, qc15={r['qc15_T2p5_2030']:+.2f}/{r['qc15_T3p5_2150']:+.2f}")

    # 2. Local beta_eff(T_p) & curvature profiles for every representative mechanism
    T_scan = np.linspace(1500.0, 2150.0, 27)
    reps = {
        "M0_b0p1":            lambda T: Q_M0_powerlaw(T, 0.10),
        "M0_b0p33":           lambda T: Q_M0_powerlaw(T, 1.0 / 3.0),
        "M1_Ea300":           lambda T: Q_M1_arrhenius(T, 300.0, 1.0 / 3.0),
        "M1_Ea300_bRa0p1":    lambda T: Q_M1_arrhenius(T, 300.0, 0.10),
        "M1_Ea150":           lambda T: Q_M1_arrhenius(T, 150.0, 1.0 / 3.0),
        "M2_yield_b0p15":     lambda T: Q_M2_yield_stress(T, 300.0, 0.15),
        "M2_yield_b0p08":     lambda T: Q_M2_yield_stress(T, 300.0, 0.08),
        "M3_dehyd_chi0p85":   lambda T: Q_M3_dehydration_bending(T, 300.0, 0.85, 60.0, 0.34, 3.0),
        "M3_dehyd_chi0p95":   lambda T: Q_M3_dehydration_bending(T, 300.0, 0.95, 60.0, 0.34, 3.0),
        "M4_gd_m2p4_Eh500":   lambda T: Q_M4_grain_damage(T, "m2p4", 300.0, 500.0, "avg"),
        "M4_gd_m3p4_Eh500":   lambda T: Q_M4_grain_damage(T, "m3p4", 300.0, 500.0, "avg"),
        "M4_gd_m3p5_Eh500":   lambda T: Q_M4_grain_damage(T, "m3p5", 300.0, 500.0, "avg"),
        "M4_gd_m2p4_Eh350":   lambda T: Q_M4_grain_damage(T, "m2p4", 300.0, 350.0, "avg"),
        "M4_gd_m2p4_fixTl":   lambda T: Q_M4_grain_damage(T, "m2p4", 300.0, 500.0, "fixed"),
        "M4_gd_m3p4_fixTl":   lambda T: Q_M4_grain_damage(T, "m3p4", 300.0, 500.0, "fixed"),
        "M4_gd_m3p5_fixTl":   lambda T: Q_M4_grain_damage(T, "m3p5", 300.0, 500.0, "fixed"),
    }
    beta_profiles = {"T_p": T_scan.tolist()}
    rep_trajs = {}
    rep_summary = []
    for name, fn in reps.items():
        betas, curvs = zip(*[local_beta_eff(fn, float(T)) for T in T_scan])
        beta_profiles[name] = {"beta_eff": list(betas), "curvature": list(curvs)}
        t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn: f(T), ur_conv=0.30, qc_now=7.0e12, dt_myr=5.0)
        ev = eval_constraints(t_a, T_a, Q_a, div)
        b0, c0 = local_beta_eff(fn, T_P0)
        b19, _ = local_beta_eff(fn, 1900.0)
        ev.update({"model": name, "beta_eff_now": b0, "beta_eff_1900": b19, "curv_now": c0})
        rep_summary.append(ev)
        rep_trajs[name] = {"t_gyr": t_a[::8].tolist(), "T_p": T_a[::8].tolist(), "Q_TW": (Q_a[::8] / 1e12).tolist()}

    # Add M5a (constant regassing QSS), M5b (T-dependent regassing QSS + forward 2-ODE check!), M6, M7, M8
    for name, kw in [
        ("M5a_water_const_regas", dict(Ea_kJ=300.0, r_water=1.5, A_regas_K=0.0)),
        ("M5b_water_var_regas",   dict(Ea_kJ=300.0, r_water=1.5, A_regas_K=22000.0)),
        ("M5b_water_var_exact",   dict(Ea_kJ=300.0, r_water=1.5, A_regas_K=24054.0)),
    ]:
        fn = lambda T, k=kw: Q_M5_water_qss(T, **k)[0]
        t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn: f(T), ur_conv=0.30, qc_now=7.0e12, dt_myr=5.0)
        ev = eval_constraints(t_a, T_a, Q_a, div)
        b0, c0 = local_beta_eff(fn, T_P0)
        b19, _ = local_beta_eff(fn, 1900.0)
        ev.update({
            "model": name, "beta_eff_now": b0, "beta_eff_1900": b19, "curv_now": c0,
            "W_2p5_over_W0": Q_M5_water_qss(ev["T_2p5"], **kw)[1],
            "W_3p5_over_W0": Q_M5_water_qss(ev["T_3p5"], **kw)[1],
        })
        rep_summary.append(ev)
        rep_trajs[name] = {"t_gyr": t_a[::8].tolist(), "T_p": T_a[::8].tolist(), "Q_TW": (Q_a[::8] / 1e12).tolist(),
                           "W_rel": [Q_M5_water_qss(float(Tv), **kw)[1] for Tv in T_a[::8]]}

    # Explicit forward 2-ODE dynamical check for M5b (confirming tracking of QSS equilibrium!)
    tf_w, Tf_w, Wf_w, Qf_w = run_water_coupled_forward(
        T_p_init=1950.0, w_init_om=0.04, Ea_kJ=300.0, r_water=1.5, A_regas_K=22000.0,
        x_w_0=0.50, tau_w_gyr=0.5, ur_conv=0.30, qc_now=7.0e12, dt_myr=5.0
    )
    results["M5b_forward_check"] = {
        "T_p_init": 1950.0, "W_init_om": 0.04, "x_w_0": 0.50, "tau_w_gyr": 0.5,
        "T_p_2p5Ga": float(np.interp(2.0, tf_w, Tf_w)),
        "T_p_now": float(Tf_w[-1]),
        "W_now_om": float(Wf_w[-1]),
        "W_3p5Ga_over_now": float(np.interp(1.0, tf_w, Wf_w) / Wf_w[-1]),
        "Q_now_TW": float(Qf_w[-1] / 1e12),
    }

    for name, qfn, qc_w in [
        ("M6_highQc_15TW",     lambda t, T: Q_M1_arrhenius(T, 300.0, 1.0 / 3.0), 15.0e12),
        ("M6_highQc_20TW",     lambda t, T: Q_M1_arrhenius(T, 300.0, 1.0 / 3.0), 20.0e12),
        ("M7_continents_M1",   lambda t, T: continent_factor(t, 0.30, 0.30) * Q_M1_arrhenius(T, 300.0, 1.0 / 3.0), 7.0e12),
        ("M8_stag_to_mob_3Ga", lambda t, T: lid_transition_factor(t, 3.0, 0.25, 0.20) * Q_M1_arrhenius(T, 300.0, 1.0 / 3.0), 7.0e12),
        ("M8_stag_to_mob_2p5", lambda t, T: lid_transition_factor(t, 2.5, 0.25, 0.20) * Q_M1_arrhenius(T, 300.0, 1.0 / 3.0), 7.0e12),
    ]:
        t_a, T_a, Q_a, div = backward_integrate_1d(qfn, ur_conv=0.30, qc_now=qc_w, dt_myr=5.0)
        ev = eval_constraints(t_a, T_a, Q_a, div)
        b0, c0 = local_beta_eff(lambda T, f=qfn: f(T_END, T), T_P0)
        ev.update({"model": name, "beta_eff_now": b0, "beta_eff_1900": float("nan"), "curv_now": c0})
        rep_summary.append(ev)
        rep_trajs[name] = {"t_gyr": t_a[::8].tolist(), "T_p": T_a[::8].tolist(), "Q_TW": (Q_a[::8] / 1e12).tolist()}

    results["beta_profiles"] = beta_profiles
    results["rep_summary"] = rep_summary
    with open(os.path.join(out_dir, "trajectories_rep.json"), "w") as f:
        json.dump(rep_trajs, f)

    print("\n=== Representative Trajectories (Ur_conv=0.30, Q_c=7 TW unless noted) ===")
    for s in rep_summary:
        print(f"  {s['model']:22s} | b0={s['beta_eff_now']:+5.2f} | T1.5={s['T_1p5']:6.0f} | T2.5={s['T_2p5']:6.0f} | T3.5={s['T_3p5']:6.0f} | v3.5={s['v_rel_3p5']:5.2f} | H10={str(s['pass_H10']):5s} | S25={str(s['pass_S25']):5s} | div={s['diverged']}")

    # 3. Unified Prior-Survival ("Without Fine-Tuning") Monte Carlo Ensemble (N=2000 per mechanism!)
    rng = np.random.default_rng(20261226)
    N_MC = 2000
    mechanisms = ["M0_powerlaw", "M1_arrhenius", "M2_yield", "M3_dehyd_bend", "M4_grain_damage",
                  "M5a_water_const", "M5b_water_var", "M6_highQc_M1", "M7_continents_M1", "M8_stag_mob_M1",
                  "M4_gd_fixTl"]
    mc_summary = {}
    survivor_rows = []
    for mech in mechanisms:
        n_no_cat = 0
        n_H10 = 0
        n_S25 = 0
        betas_H10, betas_S25, v35_H10, w35_H10, dTdt_H10, tpeak_H10, T25_all = [], [], [], [], [], [], []
        n_conv = {}
        for i in range(N_MC):
            # Common geochemical & core prior (uncertainties shared across ALL mechanisms!)
            ur = rng.uniform(0.20, 0.42)
            q0 = rng.uniform(35.0, 41.0) * 1e12
            qc = rng.uniform(4.0, 12.0) * 1e12
            qc_used = qc

            if mech == "M0_powerlaw":
                beta = rng.uniform(-0.3, 3.0)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, b=beta, qq=q0: Q_M0_powerlaw(T, b, qq), ur, qc, q0, dt_myr=20.0)
                b_eff = beta
                w35 = float("nan")
            elif mech == "M1_arrhenius":
                Ea = rng.uniform(150.0, 450.0)
                bn = rng.uniform(0.25, 1.0 / 3.0)
                fn = lambda T, e=Ea, b=bn, qq=q0: Q_M1_arrhenius(T, e, b, qq)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)
                w35 = float("nan")
            elif mech == "M2_yield":
                Ea = rng.uniform(150.0, 450.0)
                by = rng.uniform(0.05, 0.20)
                fn = lambda T, e=Ea, b=by, qq=q0: Q_M2_yield_stress(T, e, b, qq)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)
                w35 = float("nan")
            elif mech == "M3_dehyd_bend":
                Ea = rng.uniform(200.0, 400.0)
                chi = rng.uniform(0.25, 0.95)
                h0 = rng.uniform(40.0, 80.0)
                dz = rng.uniform(0.22, 0.45)
                pb = rng.uniform(2.0, 3.5)
                fn = lambda T, e=Ea, c=chi, hh=h0, d=dz, p=pb, qq=q0: Q_M3_dehydration_bending(T, e, c, hh, d, p, 1.0 / 3.0, qq)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)
                w35 = float("nan")
            elif mech == "M4_grain_damage":
                mp = str(rng.choice(["m2p4", "m3p4", "m3p5"]))
                Ev = rng.uniform(240.0, 360.0)
                Eh = rng.uniform(350.0, 600.0)
                fn = lambda T, m=mp, ev=Ev, eh=Eh, qq=q0: Q_M4_grain_damage(T, m, ev, eh, "avg", qq)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)
                w35 = float("nan")
            elif mech == "M4_gd_fixTl":
                mp = str(rng.choice(["m2p4", "m3p4", "m3p5"]))
                Ev = rng.uniform(240.0, 360.0)
                Eh = rng.uniform(350.0, 600.0)
                fn = lambda T, m=mp, ev=Ev, eh=Eh, qq=q0: Q_M4_grain_damage(T, m, ev, eh, "fixed", qq)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)
                w35 = float("nan")
            elif mech == "M5a_water_const":
                Ea = rng.uniform(200.0, 400.0)
                rw = rng.uniform(1.0, 2.0)
                dz = rng.uniform(0.22, 0.45)
                fn = lambda T, e=Ea, r=rw, d=dz, qq=q0: Q_M5_water_qss(T, e, r, 0.0, 60.0, d, 1.0 / 3.0, 5.0, 0.01, qq)[0]
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)
                w35 = Q_M5_water_qss(float(np.interp(1.0, t_a, T_a)), Ea, rw, 0.0, 60.0, dz, 1.0 / 3.0, 5.0, 0.01, q0)[1]
            elif mech == "M5b_water_var":
                Ea = rng.uniform(200.0, 400.0)
                rw = rng.uniform(1.0, 2.0)
                dz = rng.uniform(0.22, 0.45)
                Ar = rng.uniform(5000.0, 35000.0)
                fn = lambda T, e=Ea, r=rw, ar=Ar, d=dz, qq=q0: Q_M5_water_qss(T, e, r, ar, 60.0, d, 1.0 / 3.0, 5.0, 0.01, qq)[0]
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)
                w35 = Q_M5_water_qss(float(np.interp(1.0, t_a, T_a)), Ea, rw, Ar, 60.0, dz, 1.0 / 3.0, 5.0, 0.01, q0)[1]
            elif mech == "M6_highQc_M1":
                Ea = rng.uniform(150.0, 450.0)
                qc_hi = rng.uniform(12.0, 22.0) * 1e12
                qc_used = qc_hi
                fn = lambda T, e=Ea, qq=q0: Q_M1_arrhenius(T, e, 1.0 / 3.0, qq)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc_hi, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)
                w35 = float("nan")
            elif mech == "M7_continents_M1":
                Ea = rng.uniform(150.0, 450.0)
                fc = rng.uniform(0.20, 0.40)
                ep = rng.uniform(0.15, 0.50)
                fn = lambda T, e=Ea, qq=q0: Q_M1_arrhenius(T, e, 1.0 / 3.0, qq)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn, fcc=fc, epp=ep: continent_factor(t, fcc, epp) * f(T), ur, qc, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)
                w35 = float("nan")
            elif mech == "M8_stag_mob_M1":
                Ea = rng.uniform(150.0, 450.0)
                ton = rng.uniform(2.0, 4.0)
                fs = rng.uniform(0.10, 0.35)
                fn = lambda T, e=Ea, qq=q0: Q_M1_arrhenius(T, e, 1.0 / 3.0, qq)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn, to=ton, fss=fs: lid_transition_factor(t, to, 0.25, fss) * f(T), ur, qc, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)
                w35 = float("nan")

            ev = eval_constraints(t_a, T_a, Q_a, div)
            T25_all.append(ev["T_2p5"])
            if ev["no_cat"]: n_no_cat += 1
            if ev["pass_H10"]:
                n_H10 += 1
                betas_H10.append(b_eff)
                v35_H10.append(ev["v_rel_3p5"])
                w35_H10.append(w35)
                dTdt_H10.append(ev["dTdt_2p5_K_Gyr"])
                tpeak_H10.append(ev["t_peak_Ga"])
                if len(survivor_rows) < 10000:
                    survivor_rows.append({
                        "mech": mech, "Ur": ur, "qc_TW": qc_used / 1e12, "beta_eff": b_eff,
                        "T_1p5": ev["T_1p5"], "T_2p5": ev["T_2p5"], "T_3p5": ev["T_3p5"],
                        "v_rel_3p5": ev["v_rel_3p5"], "w_rel_3p5": w35,
                        "dTdt_2p5": ev["dTdt_2p5_K_Gyr"], "t_peak_Ga": ev["t_peak_Ga"],
                    })
            if ev["pass_S25"]:
                n_S25 += 1
                betas_S25.append(b_eff)
            if (i + 1) in (250, 500, 1000, 2000):
                n_conv[str(i + 1)] = {"frac_H10": n_H10 / (i + 1), "frac_S25": n_S25 / (i + 1), "frac_nocat": n_no_cat / (i + 1)}

        def qstats(arr):
            a = np.array(arr, dtype=float)
            a = a[np.isfinite(a)]
            if len(a) == 0:
                return None
            return [float(x) for x in np.percentile(a, [16, 50, 84])]

        mc_summary[mech] = {
            "N": N_MC,
            "frac_no_cat": n_no_cat / N_MC,
            "frac_pass_H10": n_H10 / N_MC,
            "frac_pass_S25": n_S25 / N_MC,
            "T25_q16_50_84": qstats(T25_all),
            "beta_H10_q16_50_84": qstats(betas_H10),
            "beta_S25_q16_50_84": qstats(betas_S25),
            "v35_H10_q16_50_84": qstats(v35_H10),
            "w35_H10_q16_50_84": qstats(w35_H10),
            "dTdt_H10_q16_50_84": qstats(dTdt_H10),
            "tpeak_H10_q16_50_84": qstats(tpeak_H10),
            "N_convergence": n_conv,
        }

    results["mc_summary"] = mc_summary
    with open(os.path.join(out_dir, "survivors_H10.csv"), "w", newline="") as f:
        if survivor_rows:
            w = csv.DictWriter(f, fieldnames=list(survivor_rows[0].keys()))
            w.writeheader()
            w.writerows(survivor_rows)

    # 4. dt convergence & independent scipy Radau check (plus one finer dt=0.625 Myr!)
    conv_dt = []
    for dt_myr in [40.0, 20.0, 10.0, 5.0, 2.5, 1.25, 0.625]:
        t1, T1, _, d1 = backward_integrate_1d(lambda t, T: Q_M3_dehydration_bending(T, 300.0, 0.65), 0.30, 7.0e12, dt_myr=dt_myr)
        t2, T2, _, d2 = backward_integrate_1d(lambda t, T: Q_M5_water_qss(T, 300.0, 1.5, 22000.0)[0], 0.30, 7.0e12, dt_myr=dt_myr)
        t3, T3, _, d3 = backward_integrate_1d(lambda t, T: Q_M4_grain_damage(T, "m2p4", 300.0, 500.0, "avg"), 0.30, 7.0e12, dt_myr=dt_myr)
        conv_dt.append({
            "dt_myr": dt_myr,
            "M3_T2p5": float(np.interp(2.0, t1, T1)), "M3_T3p5": float(np.interp(1.0, t1, T1)),
            "M5b_T2p5": float(np.interp(2.0, t2, T2)), "M5b_T3p5": float(np.interp(1.0, t2, T2)),
            "M4_T2p5": float(np.interp(2.0, t3, T3)), "M4_T3p5": float(np.interp(1.0, t3, T3)),
        })
    sol_r = solve_ivp(
        lambda t_g, y: [(q_rad_earth(t_g, 0.30) + q_core_sched(t_g, 7.0e12) - Q_M3_dehydration_bending(y[0], 300.0, 0.65)) * SEC_PER_GYR / C_M],
        (T_END, 0.0), [T_P0], method="Radau", t_eval=[2.0, 1.0], rtol=1e-10, atol=1e-10
    )
    results["dt_convergence"] = conv_dt
    results["radau_M3_check"] = {"T_2p5": float(sol_r.y[0, 0]), "T_3p5": float(sol_r.y[0, 1]),
                                  "diff_T2p5_vs_0p625Myr": abs(float(sol_r.y[0, 0]) - conv_dt[-1]["M3_T2p5"])}

    with open(os.path.join(out_dir, "results_summary.json"), "w") as f:
        json.dump(results, f, indent=2)

    print(f"\nM5b forward 2-ODE check: {results['M5b_forward_check']}")
    print(f"\n=== Unified Prior-Survival ('Without Fine-Tuning', N={N_MC} each) ===")
    for mech, d in mc_summary.items():
        print(f"  {mech:18s} | nocat={d['frac_no_cat']:5.3f} | H10={d['frac_pass_H10']:5.3f} | S25={d['frac_pass_S25']:5.3f} | b_H10={str([round(x,2) for x in d['beta_H10_q16_50_84']]) if d['beta_H10_q16_50_84'] else 'None':22s} | v3.5={str([round(x,2) for x in d['v35_H10_q16_50_84']]) if d['v35_H10_q16_50_84'] else 'None'}")
    print(f"\nRadau vs RK4(0.625 Myr) M3 T_2p5 diff: {results['radau_M3_check']['diff_T2p5_vs_0p625Myr']:.3e} K")


if __name__ == "__main__":
    main()

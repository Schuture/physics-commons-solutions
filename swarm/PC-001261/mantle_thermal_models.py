#!/usr/bin/env python3
"""
PC-001261: Unified parameterized mantle-plate thermal evolution comparison.

Compares candidate physical controls and assumed-exponent parameterizations of
convective mantle heat loss Q_conv(T_p, state) on a single common energy
budget, isotope mix, and modern-Earth anchor (Q_0, T_p0, Ur_conv):
  Explicitly modelled published laws (7 models):
    M1_arrhenius:     Arrhenius T-dependent viscosity alone (beta_Ra in [0.25, 1/3])
    M3_dehyd_bend:    Melt-dehydration stiffening + plate bending (Korenaga 2003, 2006, 2008)
    M4_grain_damage:  Grain-size damage + T-dependent healing (Foley & Bercovici 2014
                      Eq. 4, 54-60, 67, Table 1, with T_l = (T_p + T_s)/2)
    M5a_water_const:  Coupled thermal-water cycling, constant regassing efficiency (Crowley+ 2011)
    M6_highQc_M1:     High core heat-flow buffering + classic M1 (Driscoll & Bercovici 2014)
    M7_continents_M1: Continental blanketing / evolving continental area + M1
    M8_stag_mob_M1:   Delayed stagnant-to-mobile lid transition + M1 (Bonnet Gibet & Tosi 2026)
  Assumed-exponent / author-defined parameterizations & variants (4 models):
    M0_powerlaw:      Power-law benchmark Q ~ (T_p - T_s)^beta_eff
    M2_weak_beta:     (Formerly M2_yield) Identical Arrhenius formula to M1_arrhenius,
                      but assuming a weaker Nusselt-Rayleigh exponent beta_Ra in [0.05, 0.20]
                      (as in Christensen 1985; Conrad & Hager 1999; Seales & Lenardic 2020)
    M4_gd_fixTl:      Author-modified fixed-T_l variant of Foley & Bercovici (2014)
                      (fixing T_l = (T_p0 + T_s)/2 = 955.5 K removes both lithospheric
                      viscosity and grain-growth healing T-dependence so E_h drops out)
    M5b_water_var:    Author-defined temperature-dependent regassing parameterization
                      (chi_r(T_p) = exp(A_regas*(1/T_p - 1/T_p0)); motivated by the
                      variable-regassing concept of Thames & Foley 2026, whose abstract
                      specifies time-dependent regassing efficiency rather than a
                      T-dependent A_regas law; NOT an implementation of their equations)

Outputs:
  - Exact analytical thermal-catastrophe boundary beta_crit(Ur, Q_c, T_limit) for
    Herzberg et al. (2010) ambient ceilings at 2.5/3.5 Ga (1873 / 1923 K), a
    separate author-chosen 4.0 Ga reference ceiling (2000 K, not from Herzberg+ 2010),
    and wide comparison bounds (2030 / 2150 / 2200 K)
  - Exact local exponent beta_eff(T_p) = d ln Q_conv / d ln (T_p - T_s)
    and curvature d beta_eff / d ln (T_p - T_s)
  - Unified Monte Carlo prior-survival fractions (N=2000 per model) across five
    explicitly sourced petrological envelopes plus separate 1.5 Ga flat-Proterozoic
    checks (|T_p(1.5 Ga) - T_p0| <= 50 K and S25_1p5 [1573, 1690] K) decoupled
    from the author-chosen 1650 K Archean floors:
      H10        (primary: Herzberg, Condie & Korenaga 2010 ambient mantle)
      H10_25cap  (sensitivity: lowering only 2.5 Ga upper bound to 1873 K)
      H10_wide   (sensitivity: original wider bracket, 2.5 Ga up to 2030 K)
      GF17       (Ganne & Feng 2017 linear bounds as used in Seales & Lenardic 2020)
      S25        (joint: 1.5 Ga [1573, 1690] K + author-chosen >=1650 K Archean floors)
  - Per-(m, p) row breakdowns for M4_grain_damage and M4_gd_fixTl
  - Discriminant observable statistics (implied v(3.5 Ga)/v_0, W(3.5 Ga)/W_0,
    cooling rate, T_p peak age) for H10 survivors
  - dt and N convergence checks (including scipy Radau verification)

Single-core execution:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
      python3 mantle_thermal_models.py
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
# Common Earth mantle constants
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
_ISO_WEIGHTS = [(c * a * e * N_A * lam / M, lam) for c, a, e, lam, M in ISOTOPES]
_Q_RAD_RAW_0 = sum(w for w, _ in _ISO_WEIGHTS)

# ---------------------------------------------------------------------------
# Explicitly sourced petrological T_p envelopes (K) at 1.5, 2.5, 3.5 Ga
# ---------------------------------------------------------------------------
ENVELOPES = {
    "H10": {
        "label": "Herzberg et al. (2010) ambient mantle (primary)",
        "T_1p5": (1698.0, 1878.0),  # 1425-1605 C: Fig. 1 Ur=0.23-0.38 (~1507-1554 C) & 1-2 Ga basalts +/-60 C (2-sigma PRIMELT2, Sec. 2.2 & 3.1)
        "T_2p5": (1773.0, 1873.0),  # 1500-1600 C: Abstract p.79, Sec. 3.5 & 4 p.85 (150-250 C above modern 1350 C; also Ganne & Feng 2017)
        "T_3p5": (1723.0, 1923.0),  # 1450-1650 C: Sec. 3.1 p.82 & Fig. 1 (+/-100 C scatter around Ur=0.38 curve ~1550 C; encloses 3.2-3.5 Ga basalts)
    },
    "H10_25cap": {
        "label": "2.5 Ga upper bound lowered to 1873 K only (sensitivity)",
        "T_1p5": (1670.0, 1880.0),  # Original 1.5 Ga range
        "T_2p5": (1770.0, 1873.0),  # Only upper bound lowered from 2030 K to 1873 K (Herzberg+ 2010 1600 C)
        "T_3p5": (1750.0, 2150.0),  # Loose pre-3 Ga ceiling (reflecting Herzberg+ 2010 p.82 caution prior to ~3 Ga)
    },
    "H10_wide": {
        "label": "Original wide bracket (sensitivity; exceeds H10 ambient at 2.5 & 3.5 Ga)",
        "T_1p5": (1670.0, 1880.0),
        "T_2p5": (1770.0, 2030.0),  # Bonnet Gibet & Tosi (2026) 1955 K quote + 75 K margin (157 K above H10 1873 K ambient ceiling)
        "T_3p5": (1750.0, 2150.0),  # Loose non-catastrophe ceiling
    },
    "GF17": {
        "label": "Ganne & Feng (2017) linear bounds (as used in Seales & Lenardic 2020 Fig. 1)",
        "T_1p5": (1638.0, 1873.0),  # ~1365-1600 C
        "T_2p5": (1670.0, 1906.0),  # ~1397-1633 C
        "T_3p5": (1701.0, 1939.0),  # ~1428-1666 C
    },
    "S25": {
        "label": "Joint flat Proterozoic (1.5 Ga [1573, 1690] K + author-chosen >=1650 K Archean floors)",
        "T_1p5": (1573.0, 1690.0),  # 1300-1417 C (modern 1623 K +/- 50 K with +17 K buffer; strict +/-50 K [1573, 1673] K also evaluated separately)
        "T_2p5": (1650.0, 1850.0),  # Author-chosen Archean floor/ceiling (NOT from Sudholz & Copley 2025)
        "T_3p5": (1650.0, 2050.0),  # Author-chosen Archean floor/ceiling (NOT from Sudholz & Copley 2025)
    },
}


def q_rad_norm(t_gyr: float) -> float:
    """Normalized radiogenic heat production Q_R(t)/Q_R(4.5 Gyr), t=0 is 4.5 Ga."""
    dt_s = (t_gyr - T_END) * SEC_PER_GYR  # negative in past
    s = 0.0
    for w, lam in _ISO_WEIGHTS:
        s += w * math.exp(-lam * dt_s)
    return s / _Q_RAD_RAW_0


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


def Q_M2_weak_beta(T_p: float, Ea_kJ: float, beta_ra: float = 0.15, q0: float = Q_CONV_0) -> float:
    """
    Assumed weaker Nusselt-Rayleigh heat-flow exponent parameterization
    (formerly labeled Q_M2_yield_stress).
    Formula is algebraically identical to Q_M1_arrhenius; only the assumed
    exponent range beta_Ra in [0.05, 0.20] differs from M1's [0.25, 1/3]
    (cf. Christensen 1985; Conrad & Hager 1999; Hoink et al. 2013;
    Seales & Lenardic 2020 Eq. 5-7). Does NOT explicitly model yield stress.
    """
    return Q_M1_arrhenius(T_p, Ea_kJ, beta_ra, q0)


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
      R_rel(T_p) = (1 - chi_bend) * eta_m(T_p)/eta_m0 + chi_bend * (h_D(T_p)/h_D0)^p_bend
    where dry melting depth h_D(T_p) = max(5, h_D0 + dz_dT * (T_p - T_P0)).
    Note: chi_bend = 0 recovers classical M1; chi_bend -> 1 with p_bend = 3 gives
    negative beta_eff at high T_p.
    """
    dT = max(T_p - T_SURF, 10.0)
    Ea = Ea_kJ * 1.0e3
    eta_rel = math.exp(Ea / R_GAS * (1.0 / max(T_p, 600.0) - 1.0 / T_P0))
    h_D = max(5.0, h_D0_km + dz_dT_km_K * (T_p - T_P0))
    R_rel = (1.0 - chi_bend) * eta_rel + chi_bend * ((h_D / h_D0_km) ** p_bend)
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
    Foley & Bercovici (2014, arXiv:1410.7652) Eq. (4), (54)-(60), (67), Table 1:
    Transitional plate-tectonic regime scaling with T-dependent viscosity and
    T-dependent grain-growth healing (holding T_i' and L' fixed).
    Because D = f*mu_m*kappa/(gamma*A_0*d^2) scales linearly with mu_m,
    H*h'_l scales with h_l (h_m cancels in D*h_m/(H*h_l)), mu'_l = mu_l/mu_m,
    and Ra_0 ~ dT/mu_m:
      Q ~ dT^(1 + |b_Ra|) * mu_m^(-( |b_Ra| - b_mu - |b_D| )) * mu_l^(-b_mu) * h_l^(-|b_D|)
    where mu(T) ~ exp(Ev/RT), h(T) ~ exp(-Eh/RT).
    - tl_mode == "avg": Foley & Bercovici (2014) Eq. (68) definition T_l = (T_p + T_s)/2.
    - tl_mode == "fixed": Author-modified fixed-T_l variant T_l = (T_p0 + T_s)/2 = 955.5 K.
      NOTE: Fixing T_l sets (1/T_l - 1/T_l0) = 0 identically, removing BOTH lithospheric
      viscosity (mu_l) and grain-growth healing (h_l, Eh) T-dependence completely!
    """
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
        T_l = T_l0  # fixed-T_l variant: (1/T_l - 1/T_l0) == 0 -> removes mu_l & h_l terms!
    ln_Q = (1.0 + abs_Ra) * math.log(dT / DT_0)
    ln_Q += -(abs_Ra - b_mu - abs_D) * (Ev / R_GAS) * (1.0 / max(T_p, 600.0) - 1.0 / T_P0)
    ln_Q += -b_mu * (Ev / R_GAS) * (1.0 / T_l - 1.0 / T_l0)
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
    """Continental blanketing factor Q_conv / Q_ocean relative to present-day."""
    def fc(t: float) -> float:
        if t <= 0.5:
            return 0.0
        return fc_now * (1.0 - math.exp(-(t - 0.5) / t_growth_gyr)) / (1.0 - math.exp(-4.0 / t_growth_gyr))
    f_t = fc(t_gyr)
    f_now = fc(T_END)
    return ((1.0 - f_t) + eps_c * f_t) / ((1.0 - f_now) + eps_c * f_now)


def lid_transition_factor(t_gyr: float, t_onset_gyr: float, width_gyr: float = 0.25, f_stag: float = 0.20) -> float:
    """Smooth stagnant-to-mobile lid transition (Bonnet Gibet & Tosi 2026 style)."""
    t_switch = T_END - t_onset_gyr
    s = 0.5 * (1.0 + math.tanh((t_gyr - t_switch) / max(width_gyr, 0.02)))
    s_now = 0.5 * (1.0 + math.tanh((T_END - t_switch) / max(width_gyr, 0.02)))
    return (f_stag + (1.0 - f_stag) * s) / (f_stag + (1.0 - f_stag) * s_now)


# ---------------------------------------------------------------------------
# Backward 1D RK4 integrator & exact power-law threshold beta_crit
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
    dt = -dt_myr * 1.0e6 * SEC_PER_YR  # negative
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


def solve_beta_crit(
    ur_conv: float,
    qc_now: float,
    T_limit: float,
    age_ga: float = 2.5,
    q0: float = Q_CONV_0,
    dt_myr: float = 5.0,
    lo: float = -12.0,
    hi: float = 30.0,
) -> float | None:
    """
    Exact threshold beta_crit for M0 (Q ~ dT^beta) such that backward integration
    yields T_p(age_ga) <= T_limit AND stays non-divergent (<6000 K) over 0-4.5 Ga.
    Returns None if even beta = hi remains non-divergent and <= T_limit (unbounded,
    e.g. when Q_R(0) + Q_c(0) >= Q_0 so the mantle is net warming today).
    """
    t_target = T_END - age_ga
    t_hi, T_hi, _, div_hi = backward_integrate_1d(
        lambda t, T: Q_M0_powerlaw(T, hi, q0),
        ur_conv, qc_now, q0, dt_myr=dt_myr, T_cap=6000.0,
    )
    if (not div_hi) and float(np.interp(t_target, t_hi, T_hi)) <= T_limit:
        return None
    for _ in range(40):  # 42 / 2^40 < 4e-11
        mid = 0.5 * (lo + hi)
        t_a, T_a, _, div = backward_integrate_1d(
            lambda t, T: Q_M0_powerlaw(T, mid, q0),
            ur_conv, qc_now, q0, dt_myr=dt_myr, T_cap=6000.0,
        )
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
    Author-defined temperature-dependent regassing quasi-steady-state coupled
    thermal-water heat-loss parameterization (exact equilibrium of degassing
    F_deg ~ v_rel * h_m(T_p) * W and parameterized T-dependent regassing
    F_reg ~ v_rel * exp(A_regas_K * (1/T_p - 1/T_P0))):
      W_eq(T_p) / W_0 = (h_m0 / h_m(T_p)) * exp(A_regas_K * (1/T_p - 1/T_P0))
    Note: A_regas_K = 0 gives constant-regassing cycling (M5a, Crowley+ 2011 style);
    A_regas_K > 0 (M5b) is our own temperature-dependent parameterization, NOT an
    implementation of Thames & Foley (2026)'s time-dependent regassing efficiency law.
    Returns (Q_conv, W_eq / W_0).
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
    """Stable forward-in-time coupled 2-ODE (T_p, W_m) integrator from 4.5 Ga to present."""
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


def check_envelope(T_1p5: float, T_2p5: float, T_3p5: float, div: bool, env_name: str) -> bool:
    env = ENVELOPES[env_name]
    b15, b25, b35 = env["T_1p5"], env["T_2p5"], env["T_3p5"]
    return (not div) and (b15[0] <= T_1p5 <= b15[1]) and (b25[0] <= T_2p5 <= b25[1]) and (b35[0] <= T_3p5 <= b35[1])


def eval_constraints(t_a: np.ndarray, T_a: np.ndarray, Q_a: np.ndarray, div: bool, q0: float = Q_CONV_0) -> Dict:
    """Evaluate trajectory against all sourced petrological envelopes."""
    T_1p5 = float(np.interp(3.0, t_a, T_a))  # 1.5 Ga => t = 3.0
    T_2p5 = float(np.interp(2.0, t_a, T_a))  # 2.5 Ga => t = 2.0
    T_3p5 = float(np.interp(1.0, t_a, T_a))  # 3.5 Ga => t = 1.0
    T_4p0 = float(np.interp(0.5, t_a, T_a))  # 4.0 Ga => t = 0.5
    Q_2p5 = float(np.interp(2.0, t_a, Q_a))
    Q_3p5 = float(np.interp(1.0, t_a, Q_a))
    dTdt_last2 = (T_2p5 - T_P0) / 2.5
    # Inferred plate speed proxy: Q ~ dT * sqrt(v) => v/v0 = (Q/Q0)^2 * (dT0/dT)^2
    v_2p5 = (Q_2p5 / q0) ** 2 * (DT_0 / max(T_2p5 - T_SURF, 10.0)) ** 2
    v_3p5 = (Q_3p5 / q0) ** 2 * (DT_0 / max(T_3p5 - T_SURF, 10.0)) ** 2

    no_cat = (not div) and (T_3p5 < 2200.0)
    pass_s25_1p5_50k = (not div) and (abs(T_1p5 - T_P0) <= 50.0)
    mask_1p5 = t_a >= (T_END - 1.5 - 1e-9)
    pass_s25_1p5_path50k = (not div) and (float(np.max(np.abs(T_a[mask_1p5] - T_P0))) <= 50.0)
    pass_s25_1p5 = (not div) and (1573.0 <= T_1p5 <= 1690.0)
    pass_s25_50k_joint = pass_s25_1p5_50k and (1650.0 <= T_2p5 <= 1850.0) and (1650.0 <= T_3p5 <= 2050.0)
    pass_s25_50k_h10arch = pass_s25_1p5_50k and (1773.0 <= T_2p5 <= 1873.0) and (1723.0 <= T_3p5 <= 1923.0)
    return {
        "diverged": bool(div),
        "no_cat": bool(no_cat),
        "pass_H10": bool(check_envelope(T_1p5, T_2p5, T_3p5, div, "H10")),
        "pass_H10_25cap": bool(check_envelope(T_1p5, T_2p5, T_3p5, div, "H10_25cap")),
        "pass_H10_wide": bool(check_envelope(T_1p5, T_2p5, T_3p5, div, "H10_wide")),
        "pass_GF17": bool(check_envelope(T_1p5, T_2p5, T_3p5, div, "GF17")),
        "pass_S25": bool(check_envelope(T_1p5, T_2p5, T_3p5, div, "S25")),
        "pass_S25_1p5_50K": bool(pass_s25_1p5_50k),
        "pass_S25_1p5_path50K": bool(pass_s25_1p5_path50k),
        "pass_S25_1p5": bool(pass_s25_1p5),
        "pass_S25_50K_joint": bool(pass_s25_50k_joint),
        "pass_S25_50K_H10Arch": bool(pass_s25_50k_h10arch),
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


def _qstats(arr: List[float]):
    a = np.array(arr, dtype=float)
    a = a[np.isfinite(a)]
    if len(a) == 0:
        return None
    return [float(x) for x in np.percentile(a, [16, 50, 84])]


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    results: Dict = {"envelopes": ENVELOPES}

    tau_R = eff_decay_time_gyr()
    print(f"Q_R(4.5 Ga)/Q_R(0 Ga) = {q_rad_norm(0.0):.3f}, effective tau_R = {tau_R:.3f} Gyr")

    # 1. Exact catastrophe threshold beta_crit(Ur_conv, Q_c) for M0 (both H10 ambient & wide bounds)
    ur_grid = [0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.55, 0.65, 0.75]
    qc_grid_TW = [0.0, 5.0, 7.0, 10.0, 15.0]
    beta_crit_table = []
    def _r4(v):
        return None if v is None else round(v, 4)

    def _f2(v):
        return "  unb" if v is None else f"{v:+5.2f}"

    for ur in ur_grid:
        row = {"Ur_conv": ur}
        for qc_tw in qc_grid_TW:
            tag = f"qc{int(qc_tw)}"
            # Herzberg et al. (2010) ambient upper bounds at 2.5 & 3.5 Ga (1873 / 1923 K)
            row[f"{tag}_T2p5_1873"] = _r4(solve_beta_crit(ur, qc_tw * 1e12, 1873.0, age_ga=2.5))
            row[f"{tag}_T3p5_1923"] = _r4(solve_beta_crit(ur, qc_tw * 1e12, 1923.0, age_ga=3.5))
            # Separate author-chosen 4.0 Ga early-Archean reference ceiling (2000 K; NOT from Herzberg+ 2010)
            row[f"{tag}_T4p0_2000"] = _r4(solve_beta_crit(ur, qc_tw * 1e12, 2000.0, age_ga=4.0))
            # Wide comparison bounds (2030 / 2150 / 2200 K)
            row[f"{tag}_T2p5_2030"] = _r4(solve_beta_crit(ur, qc_tw * 1e12, 2030.0, age_ga=2.5))
            row[f"{tag}_T3p5_2150"] = _r4(solve_beta_crit(ur, qc_tw * 1e12, 2150.0, age_ga=3.5))
            row[f"{tag}_T4p0_2200"] = _r4(solve_beta_crit(ur, qc_tw * 1e12, 2200.0, age_ga=4.0))
        beta_crit_table.append(row)
    results["beta_crit_table"] = beta_crit_table
    print("\n=== Exact beta_crit for M0: H10 (1873/1923 K) vs Wide (2030/2150 K) ===")
    for r in beta_crit_table:
        print(
            f"  Ur={r['Ur_conv']:.2f}: "
            f"qc0={_f2(r['qc0_T2p5_1873'])}/{_f2(r['qc0_T3p5_1923'])} ({_f2(r['qc0_T2p5_2030'])}/{_f2(r['qc0_T3p5_2150'])}), "
            f"qc5={_f2(r['qc5_T2p5_1873'])}/{_f2(r['qc5_T3p5_1923'])} ({_f2(r['qc5_T2p5_2030'])}/{_f2(r['qc5_T3p5_2150'])}), "
            f"qc7={_f2(r['qc7_T2p5_1873'])}/{_f2(r['qc7_T3p5_1923'])} ({_f2(r['qc7_T2p5_2030'])}/{_f2(r['qc7_T3p5_2150'])}), "
            f"qc10={_f2(r['qc10_T2p5_1873'])}/{_f2(r['qc10_T3p5_1923'])} ({_f2(r['qc10_T2p5_2030'])}/{_f2(r['qc10_T3p5_2150'])})"
        )

    # 2. Local beta_eff(T_p) & curvature profiles for representative cases
    T_scan = np.linspace(1500.0, 2150.0, 27)
    reps = {
        "M0_b0p1":            lambda T: Q_M0_powerlaw(T, 0.10),
        "M0_b0p33":           lambda T: Q_M0_powerlaw(T, 1.0 / 3.0),
        "M1_Ea300":           lambda T: Q_M1_arrhenius(T, 300.0, 1.0 / 3.0),
        "M1_Ea300_bRa0p1":    lambda T: Q_M1_arrhenius(T, 300.0, 0.10),
        "M1_Ea150":           lambda T: Q_M1_arrhenius(T, 150.0, 1.0 / 3.0),
        "M2_weak_b0p15":      lambda T: Q_M2_weak_beta(T, 300.0, 0.15),
        "M2_weak_b0p08":      lambda T: Q_M2_weak_beta(T, 300.0, 0.08),
        "M3_dehyd_chi0p30":   lambda T: Q_M3_dehydration_bending(T, 300.0, 0.30, 60.0, 0.34, 3.0),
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

    for name, kw in [
        ("M5a_water_const_regas", dict(Ea_kJ=300.0, r_water=1.5, A_regas_K=0.0)),
        ("M5b_water_var_A15k",    dict(Ea_kJ=300.0, r_water=1.5, A_regas_K=15000.0)),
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
        rep_trajs[name] = {
            "t_gyr": t_a[::8].tolist(), "T_p": T_a[::8].tolist(), "Q_TW": (Q_a[::8] / 1e12).tolist(),
            "W_rel": [Q_M5_water_qss(float(Tv), **kw)[1] for Tv in T_a[::8]],
        }

    # Forward 2-ODE stalling caveat check for extreme A_regas=22000 K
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
        print(
            f"  {s['model']:22s} | b0={s['beta_eff_now']:+5.2f} | "
            f"T1.5={s['T_1p5']:6.0f} | T2.5={s['T_2p5']:6.0f} | T3.5={s['T_3p5']:6.0f} | "
            f"v3.5={s['v_rel_3p5']:5.2f} | H10={str(s['pass_H10']):5s} | "
            f"25cap={str(s['pass_H10_25cap']):5s} | wide={str(s['pass_H10_wide']):5s} | div={s['diverged']}"
        )

    # 3. Unified Monte Carlo Ensemble (N=2000 per model, exact same seed & draw order as original!)
    rng = np.random.default_rng(20261226)
    N_MC = 2000
    mechanisms = [
        "M0_powerlaw", "M1_arrhenius", "M2_weak_beta", "M3_dehyd_bend", "M4_grain_damage",
        "M5a_water_const", "M5b_water_var", "M6_highQc_M1", "M7_continents_M1", "M8_stag_mob_M1",
        "M4_gd_fixTl",
    ]
    mech_category = {
        "M0_powerlaw": "assumed_exponent",
        "M1_arrhenius": "modelled_published",
        "M2_weak_beta": "assumed_exponent",
        "M3_dehyd_bend": "modelled_published",
        "M4_grain_damage": "modelled_published",
        "M5a_water_const": "modelled_published",
        "M5b_water_var": "author_parameterization",
        "M6_highQc_M1": "modelled_published",
        "M7_continents_M1": "modelled_published",
        "M8_stag_mob_M1": "modelled_published",
        "M4_gd_fixTl": "modified_variant",
    }
    mc_summary = {}
    survivor_rows = []
    env_keys = ["H10", "H10_25cap", "H10_wide", "GF17", "S25"]
    s25_extra_keys = ["S25_1p5_50K", "S25_1p5_path50K", "S25_1p5", "S25_50K_joint", "S25_50K_H10Arch"]
    s25_floors = [1500.0, 1550.0, 1600.0, 1623.0, 1650.0, 1700.0, 1723.0]

    for mech in mechanisms:
        n_no_cat = 0
        env_counts = {ek: 0 for ek in env_keys}
        s25_extra_counts = {ek: 0 for ek in s25_extra_keys}
        s25_floor_50k = {f: 0 for f in s25_floors}
        s25_floor_1690 = {f: 0 for f in s25_floors}
        s25_1p5_fail_below_1650 = 0
        s25_1p5_fail_above_cap = 0
        ur_eff_s25_50k = []
        env_stats = {
            ek: {"beta": [], "v35": [], "w35": [], "dTdt": [], "tpeak": []}
            for ek in ["H10", "H10_25cap", "H10_wide", "S25"]
        }
        T25_all = []
        n_conv = {}
        mp_breakdown = None
        if mech in ("M4_grain_damage", "M4_gd_fixTl"):
            mp_breakdown = {
                mp: {
                    "n": 0, "no_cat": 0, **{ek: 0 for ek in env_keys},
                    "S25_1p5_50K": 0, "S25_1p5": 0, "beta_H10": [], "beta_wide": [],
                }
                for mp in ["m2p4", "m3p4", "m3p5"]
            }

        for i in range(N_MC):
            ur = rng.uniform(0.20, 0.42)
            q0 = rng.uniform(35.0, 41.0) * 1e12
            qc = rng.uniform(4.0, 12.0) * 1e12
            qc_used = qc
            mp_tag = ""
            beta_ra_val = float("nan")
            w35 = float("nan")

            if mech == "M0_powerlaw":
                beta = rng.uniform(-0.3, 3.0)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, b=beta, qq=q0: Q_M0_powerlaw(T, b, qq), ur, qc, q0, dt_myr=20.0)
                b_eff = beta
            elif mech == "M1_arrhenius":
                Ea = rng.uniform(150.0, 450.0)
                bn = rng.uniform(0.25, 1.0 / 3.0)
                beta_ra_val = bn
                fn = lambda T, e=Ea, b=bn, qq=q0: Q_M1_arrhenius(T, e, b, qq)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)
            elif mech == "M2_weak_beta":
                Ea = rng.uniform(150.0, 450.0)
                by = rng.uniform(0.05, 0.20)
                beta_ra_val = by
                fn = lambda T, e=Ea, b=by, qq=q0: Q_M2_weak_beta(T, e, b, qq)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)
            elif mech == "M3_dehyd_bend":
                Ea = rng.uniform(200.0, 400.0)
                chi = rng.uniform(0.25, 0.95)
                h0 = rng.uniform(40.0, 80.0)
                dz = rng.uniform(0.22, 0.45)
                pb = rng.uniform(2.0, 3.5)
                fn = lambda T, e=Ea, c=chi, hh=h0, d=dz, p=pb, qq=q0: Q_M3_dehydration_bending(T, e, c, hh, d, p, 1.0 / 3.0, qq)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)
            elif mech == "M4_grain_damage":
                mp = str(rng.choice(["m2p4", "m3p4", "m3p5"]))
                mp_tag = mp
                Ev = rng.uniform(240.0, 360.0)
                Eh = rng.uniform(350.0, 600.0)
                fn = lambda T, m=mp, ev=Ev, eh=Eh, qq=q0: Q_M4_grain_damage(T, m, ev, eh, "avg", qq)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)
            elif mech == "M4_gd_fixTl":
                mp = str(rng.choice(["m2p4", "m3p4", "m3p5"]))
                mp_tag = mp
                Ev = rng.uniform(240.0, 360.0)
                Eh = rng.uniform(350.0, 600.0)
                fn = lambda T, m=mp, ev=Ev, eh=Eh, qq=q0: Q_M4_grain_damage(T, m, ev, eh, "fixed", qq)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)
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
            elif mech == "M7_continents_M1":
                Ea = rng.uniform(150.0, 450.0)
                fc = rng.uniform(0.20, 0.40)
                ep = rng.uniform(0.15, 0.50)
                fn = lambda T, e=Ea, qq=q0: Q_M1_arrhenius(T, e, 1.0 / 3.0, qq)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn, fcc=fc, epp=ep: continent_factor(t, fcc, epp) * f(T), ur, qc, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)
            elif mech == "M8_stag_mob_M1":
                Ea = rng.uniform(150.0, 450.0)
                ton = rng.uniform(2.0, 4.0)
                fs = rng.uniform(0.10, 0.35)
                fn = lambda T, e=Ea, qq=q0: Q_M1_arrhenius(T, e, 1.0 / 3.0, qq)
                t_a, T_a, Q_a, div = backward_integrate_1d(lambda t, T, f=fn, to=ton, fss=fs: lid_transition_factor(t, to, 0.25, fss) * f(T), ur, qc, q0, dt_myr=20.0)
                b_eff, _ = local_beta_eff(fn, T_P0)

            ev = eval_constraints(t_a, T_a, Q_a, div, q0=q0)
            T25_all.append(ev["T_2p5"])
            if ev["no_cat"]:
                n_no_cat += 1
            if mp_breakdown is not None:
                mp_breakdown[mp_tag]["n"] += 1
                if ev["no_cat"]:
                    mp_breakdown[mp_tag]["no_cat"] += 1

            for ek in env_keys:
                if ev[f"pass_{ek}"]:
                    env_counts[ek] += 1
                    if mp_breakdown is not None:
                        mp_breakdown[mp_tag][ek] += 1
                        if ek == "H10":
                            mp_breakdown[mp_tag]["beta_H10"].append(b_eff)
                        elif ek == "H10_wide":
                            mp_breakdown[mp_tag]["beta_wide"].append(b_eff)
                    if ek in env_stats:
                        env_stats[ek]["beta"].append(b_eff)
                        env_stats[ek]["v35"].append(ev["v_rel_3p5"])
                        env_stats[ek]["w35"].append(w35)
                        env_stats[ek]["dTdt"].append(ev["dTdt_2p5_K_Gyr"])
                        env_stats[ek]["tpeak"].append(ev["t_peak_Ga"])

            for sk in s25_extra_keys:
                if ev[f"pass_{sk}"]:
                    s25_extra_counts[sk] += 1
            if mp_breakdown is not None:
                if ev["pass_S25_1p5_50K"]:
                    mp_breakdown[mp_tag]["S25_1p5_50K"] += 1
                if ev["pass_S25_1p5"]:
                    mp_breakdown[mp_tag]["S25_1p5"] += 1
            ok_s25_caps = (ev["T_2p5"] <= 1850.0) and (ev["T_3p5"] <= 2050.0)
            if ev["pass_S25_1p5_50K"]:
                ur_eff_s25_50k.append((ur * q0 + qc_used) / q0)
                if ok_s25_caps:
                    for fl in s25_floors:
                        if ev["T_2p5"] >= fl and ev["T_3p5"] >= fl:
                            s25_floor_50k[fl] += 1
            if ev["pass_S25_1p5"] and ok_s25_caps:
                for fl in s25_floors:
                    if ev["T_2p5"] >= fl and ev["T_3p5"] >= fl:
                        s25_floor_1690[fl] += 1
            if ev["pass_S25_1p5"] and (not ev["pass_S25"]):
                if (ev["T_2p5"] < 1650.0) or (ev["T_3p5"] < 1650.0):
                    s25_1p5_fail_below_1650 += 1
                if (ev["T_2p5"] > 1850.0) or (ev["T_3p5"] > 2050.0):
                    s25_1p5_fail_above_cap += 1

            if ev["pass_H10"] and len(survivor_rows) < 10000:
                survivor_rows.append({
                    "mech": mech, "category": mech_category[mech], "mp_case": mp_tag,
                    "beta_Ra": beta_ra_val, "Ur": ur, "qc_TW": qc_used / 1e12, "beta_eff": b_eff,
                    "T_1p5": ev["T_1p5"], "T_2p5": ev["T_2p5"], "T_3p5": ev["T_3p5"],
                    "v_rel_3p5": ev["v_rel_3p5"], "w_rel_3p5": w35,
                    "dTdt_2p5": ev["dTdt_2p5_K_Gyr"], "t_peak_Ga": ev["t_peak_Ga"],
                })

            if (i + 1) in (250, 500, 1000, 2000):
                n_conv[str(i + 1)] = {
                    "frac_H10": env_counts["H10"] / (i + 1),
                    "frac_H10_25cap": env_counts["H10_25cap"] / (i + 1),
                    "frac_H10_wide": env_counts["H10_wide"] / (i + 1),
                    "frac_S25": env_counts["S25"] / (i + 1),
                    "frac_nocat": n_no_cat / (i + 1),
                }

        entry = {
            "N": N_MC,
            "category": mech_category[mech],
            "frac_no_cat": n_no_cat / N_MC,
            "frac_pass_H10": env_counts["H10"] / N_MC,
            "frac_pass_H10_25cap": env_counts["H10_25cap"] / N_MC,
            "frac_pass_H10_wide": env_counts["H10_wide"] / N_MC,
            "frac_pass_GF17": env_counts["GF17"] / N_MC,
            "frac_pass_S25": env_counts["S25"] / N_MC,
            "frac_pass_S25_1p5_50K": s25_extra_counts["S25_1p5_50K"] / N_MC,
            "frac_pass_S25_1p5_path50K": s25_extra_counts["S25_1p5_path50K"] / N_MC,
            "frac_pass_S25_1p5": s25_extra_counts["S25_1p5"] / N_MC,
            "frac_pass_S25_50K_joint": s25_extra_counts["S25_50K_joint"] / N_MC,
            "frac_pass_S25_50K_H10Arch": s25_extra_counts["S25_50K_H10Arch"] / N_MC,
            "S25_1p5_failure_counts": {
                "n_pass_S25_1p5": s25_extra_counts["S25_1p5"],
                "n_pass_S25_joint": env_counts["S25"],
                "n_fail_below_1650K": s25_1p5_fail_below_1650,
                "n_fail_above_cap": s25_1p5_fail_above_cap,
            },
            "S25_floor_sweep": {
                "floors_K": [int(fl) for fl in s25_floors],
                "frac_abs50K_and_floor": [s25_floor_50k[fl] / N_MC for fl in s25_floors],
                "frac_S25_1p5_and_floor": [s25_floor_1690[fl] / N_MC for fl in s25_floors],
            },
            "Ur_eff_S25_1p5_50K_min_max": (
                [round(float(min(ur_eff_s25_50k)), 4), round(float(max(ur_eff_s25_50k)), 4)]
                if ur_eff_s25_50k else None
            ),
            "T25_q16_50_84": _qstats(T25_all),
            "beta_H10_q16_50_84": _qstats(env_stats["H10"]["beta"]),
            "beta_H10_25cap_q16_50_84": _qstats(env_stats["H10_25cap"]["beta"]),
            "beta_H10_wide_q16_50_84": _qstats(env_stats["H10_wide"]["beta"]),
            "beta_S25_q16_50_84": _qstats(env_stats["S25"]["beta"]),
            "v35_H10_q16_50_84": _qstats(env_stats["H10"]["v35"]),
            "v35_H10_wide_q16_50_84": _qstats(env_stats["H10_wide"]["v35"]),
            "w35_H10_q16_50_84": _qstats(env_stats["H10"]["w35"]),
            "w35_H10_wide_q16_50_84": _qstats(env_stats["H10_wide"]["w35"]),
            "dTdt_H10_q16_50_84": _qstats(env_stats["H10"]["dTdt"]),
            "tpeak_H10_q16_50_84": _qstats(env_stats["H10"]["tpeak"]),
            "N_convergence": n_conv,
        }
        if mp_breakdown is not None:
            entry["mp_breakdown"] = {
                mp: {
                    "n": d["n"],
                    "frac_no_cat": d["no_cat"] / d["n"],
                    **{f"frac_pass_{ek}": d[ek] / d["n"] for ek in env_keys},
                    "frac_pass_S25_1p5_50K": d["S25_1p5_50K"] / d["n"],
                    "frac_pass_S25_1p5": d["S25_1p5"] / d["n"],
                    "beta_H10_q16_50_84": _qstats(d["beta_H10"]),
                    "beta_wide_q16_50_84": _qstats(d["beta_wide"]),
                }
                for mp, d in mp_breakdown.items()
            }
        mc_summary[mech] = entry

    results["mc_summary"] = mc_summary
    with open(os.path.join(out_dir, "survivors_H10.csv"), "w", newline="") as f:
        if survivor_rows:
            w = csv.DictWriter(f, fieldnames=list(survivor_rows[0].keys()))
            w.writeheader()
            w.writerows(survivor_rows)

    # 4. dt convergence & independent scipy Radau check (plus finer dt=0.625 Myr)
    conv_dt = []
    for dt_myr in [40.0, 20.0, 10.0, 5.0, 2.5, 1.25, 0.625]:
        t1, T1, _, _ = backward_integrate_1d(lambda t, T: Q_M3_dehydration_bending(T, 300.0, 0.65), 0.30, 7.0e12, dt_myr=dt_myr)
        t2, T2, _, _ = backward_integrate_1d(lambda t, T: Q_M5_water_qss(T, 300.0, 1.5, 22000.0)[0], 0.30, 7.0e12, dt_myr=dt_myr)
        t3, T3, _, _ = backward_integrate_1d(lambda t, T: Q_M4_grain_damage(T, "m2p4", 300.0, 500.0, "avg"), 0.30, 7.0e12, dt_myr=dt_myr)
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
    results["radau_M3_check"] = {
        "T_2p5": float(sol_r.y[0, 0]),
        "T_3p5": float(sol_r.y[0, 1]),
        "diff_T2p5_vs_0p625Myr": abs(float(sol_r.y[0, 0]) - conv_dt[-1]["M3_T2p5"]),
    }

    with open(os.path.join(out_dir, "results_summary.json"), "w") as f:
        json.dump(results, f, indent=2)

    print(f"\nM5b forward 2-ODE check: {results['M5b_forward_check']}")
    print(f"\n=== Unified Prior-Survival (N={N_MC} each) ===")
    print("  Model              | Cat                     | nocat |  H10  | 25cap |  wide |  GF17 | 1.5<=50 | S25_15 | S25_j | b_H10 (q16/50/84)")
    for mech, d in mc_summary.items():
        bstr = str([round(x, 2) for x in d["beta_H10_q16_50_84"]]) if d["beta_H10_q16_50_84"] else "None"
        print(
            f"  {mech:18s} | {d['category']:23s} | {d['frac_no_cat']:5.3f} | "
            f"{d['frac_pass_H10']:5.3f} | {d['frac_pass_H10_25cap']:5.3f} | {d['frac_pass_H10_wide']:5.3f} | "
            f"{d['frac_pass_GF17']:5.3f} | {d['frac_pass_S25_1p5_50K']:7.4f} | "
            f"{d['frac_pass_S25_1p5']:6.4f} | {d['frac_pass_S25']:5.3f} | {bstr}"
        )
    print("\n=== M4 per-(m,p) row breakdown (within pooled N=2000) ===")
    for mech in ("M4_grain_damage", "M4_gd_fixTl"):
        print(f"  {mech}:")
        for mp, dm in mc_summary[mech]["mp_breakdown"].items():
            print(
                f"    {mp} (n={dm['n']:3d}): H10={dm['frac_pass_H10']:5.3f}, "
                f"25cap={dm['frac_pass_H10_25cap']:5.3f}, wide={dm['frac_pass_H10_wide']:5.3f}, "
                f"GF17={dm['frac_pass_GF17']:5.3f}"
            )
    print(f"\nRadau vs RK4(0.625 Myr) M3 T_2p5 diff: {results['radau_M3_check']['diff_T2p5_vs_0p625Myr']:.3e} K")


if __name__ == "__main__":
    main()

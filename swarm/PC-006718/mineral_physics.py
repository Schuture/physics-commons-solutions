#!/usr/bin/env python3
"""
Module 2: Compressible PREM-based pyrolite lower-mantle reference state,
adiabat calibration (benchmarked to Katsura 2022 & Steinberger et al. 2025),
and thermochemical mineral-physics sensitivity model.
"""

import json
import os
import numpy as np
from scipy.integrate import cumulative_trapezoid

G_CONST = 6.67430e-11
R_EARTH = 6371.0e3
R_CMB = 3480.0e3
M_CORE = 1.938e24  # kg; gives PREM g(CMB) = 10.68 m/s^2


def prem_rho(r_m):
    """Exact PREM mantle density [kg/m^3] for r in [3480, 6346.6] km (Dziewonski & Anderson 1981)."""
    x = r_m / R_EARTH
    rho = np.empty_like(x, dtype=np.float64)
    # Lower mantle: 3480 - 5701 km (z = 670 - 2891 km)
    m1 = r_m < 5701e3
    rho[m1] = 7.9565 - 6.4761 * x[m1] + 5.5283 * x[m1]**2 - 3.0807 * x[m1]**3
    # Transition zone: 5701 - 5971 km (z = 400 - 670 km)
    m2 = (r_m >= 5701e3) & (r_m < 5971e3)
    rho[m2] = 5.3197 - 1.4836 * x[m2]
    # 220 - 400 km: 5971 - 6151 km
    m3 = (r_m >= 5971e3) & (r_m < 6151e3)
    rho[m3] = 11.2494 - 8.0298 * x[m3]
    # Upper mantle lid/asthenosphere: 6151 - 6371 km (use sub-Moho formula to 0 for smooth profile)
    m4 = r_m >= 6151e3
    rho[m4] = 7.1089 - 3.8045 * x[m4]
    return rho * 1000.0


def build_reference_profile(n_pts=500, T_pot=1613.0, cp=1250.0, delta_T_AG=2.7,
                            alpha_670=2.30e-5, alpha_200=3.3e-5,
                            include_phase_jumps=True):
    """
    Build depth-indexed reference profile z in [200, 2891] km (ascending r, descending z).
    Returns dict of arrays ordered from CMB (z=2891 km) UP to z=200 km.
    """
    z = np.linspace(2891.0e3, 200.0e3, n_pts)  # base -> top
    r = R_EARTH - z
    rho = prem_rho(r)

    # Mass & gravity integrated upward from CMB
    integrand_M = 4.0 * np.pi * r**2 * rho
    M_above_cmb = cumulative_trapezoid(integrand_M, r, initial=0.0)
    M_enc = M_CORE + M_above_cmb
    g = G_CONST * M_enc / r**2

    # Pressure integrated downward from surface (approx P(200 km) = 6.4 GPa from PREM)
    r_desc = r[::-1]
    rho_desc = rho[::-1]
    g_desc = g[::-1]
    P_desc = 6.4e9 + cumulative_trapezoid(rho_desc * g_desc, -r_desc, initial=0.0)
    P = P_desc[::-1]

    # Thermal expansivity alpha(z) via Anderson-Gruneisen scaling in LM & UM
    # Anchored at 670 km (2.05e-5 K^-1 -> ~1.05e-5 K^-1 near CMB, ~3.1e-5 K^-1 at 200 km)
    rho_670 = float(prem_rho(np.array([5701.0e3 - 1.0]))[0])
    rho_200 = float(prem_rho(np.array([6171.0e3]))[0])
    alpha = np.where(
        z >= 670.0e3,
        alpha_670 * (rho / rho_670) ** (-delta_T_AG),
        alpha_200 * (rho / rho_200) ** (-2.2),
    )

    # Smoothly integrate ambient adiabat upward from T_pot at z=0 (approx T(200 km) from T_pot)
    # First integrate from z=200 km downward to z=2891 km
    z_top_down = z[::-1]
    alpha_td = alpha[::-1]
    g_td = g[::-1]
    # Surface-to-200 km adiabatic rise ~ 95 K (0.47 K/km * 200 km)
    T_200 = T_pot + 95.0
    ln_T_ratio = cumulative_trapezoid(alpha_td * g_td / cp, z_top_down, initial=0.0)
    T_ad_td = T_200 * np.exp(ln_T_ratio)
    if include_phase_jumps:
        # Approximate latent heat temperature offsets across 410 km (+65 K) and 660 km (-50 K)
        # (smoothly represented with width 15 km; net ~ +15 K entering LM)
        dT_410 = 65.0 * 0.5 * (1.0 + np.tanh((z_top_down - 410.0e3) / 15.0e3))
        dT_660 = -50.0 * 0.5 * (1.0 + np.tanh((z_top_down - 660.0e3) / 15.0e3))
        # Scale with exp(int alpha g/cp dz) weakly (additive approx accurate to ~5 K)
        T_ad_td = T_ad_td + dT_410 + dT_660
    T_ad = T_ad_td[::-1]

    # Ambient mantle viscosity profile eta_m(z) [Pa s], motivated by Steinberger et al. (2025) Fig. 1a
    # ~1e20.3 Pa s at 200 km, ~1e21.0 at 660 km, ~1e22.2 at 1000 km, ~1e22.8-1e23.0 at 2000-2700 km
    z_km = z / 1e3
    log10_eta = np.interp(
        z_km,
        [200.0, 410.0, 660.0, 670.0, 1000.0, 1500.0, 2000.0, 2600.0, 2891.0],
        [20.2,  20.6,  20.9,  21.5,  22.1,   22.5,   22.75,  22.9,   22.9],
    )
    eta_m = 10.0 ** log10_eta

    # Lower-mantle activation enthalpy H(z) [J/mol] from Steinberger & Calderwood (2006) / Steinberger 2025
    H_act = np.interp(z_km, [200.0, 670.0, 2891.0], [2.4e5, 3.4e5, 5.2e5])
    # Deformation mechanism factor r: 1/3.5 in UM, 1.0 in LM (Steinberger 2025)
    r_creep = np.where(z_km >= 670.0, 1.0, 1.0 / 3.5)

    # Depth-dependent thermal conductivity k(z) [W/(m K)] (Steinberger 2025 Fig. 1b; Geballe 2020: 5.9+-3 at 124 GPa)
    k_cond = np.interp(z_km, [200.0, 670.0, 1500.0, 2700.0, 2891.0], [3.3, 4.0, 5.2, 7.0, 7.5])

    return {
        "z_m": z, "r_m": r, "rho": rho, "g": g, "P_Pa": P,
        "alpha": alpha, "cp": cp, "T_ad": T_ad,
        "eta_m": eta_m, "H_act": H_act, "r_creep": r_creep, "k_cond": k_cond,
    }


def integrate_plume_adiabat(ref, dT_cmb):
    """
    Pure adiabatic plume starting at z=2891 km with T_p = T_ad(CMB) + dT_cmb,
    integrated upward using alpha(z) and g(z) (no conduction, no entrainment).
    Tests Steinberger et al. (2025) benchmark: 1280 K -> ~835 K, 501 K -> ~300 K.
    """
    z = ref["z_m"]
    alpha = ref["alpha"]
    g = ref["g"]
    cp = ref["cp"]
    # Going upward: d(ln T)/dz = -alpha * g / cp (since z decreases going up!)
    ln_ratio_up = cumulative_trapezoid(alpha * g / cp, -z, initial=0.0)
    T_p = (ref["T_ad"][0] + dT_cmb) * np.exp(-ln_ratio_up)
    # Include matching phase-transition latent-heat jumps (assume same sign/magnitude cancels in T_p - T_ad)
    if True:
        z_km = z / 1e3
        # Offset relative to base (2891 km) already included in T_ad difference cancellation:
        dT_660 = -50.0 * 0.5 * (1.0 + np.tanh((z_km - 660.0) / 15.0))
        dT_410 = 65.0 * 0.5 * (1.0 + np.tanh((z_km - 410.0) / 15.0))
        # Relative to base (where both = 1):
        T_p = T_p + (dT_660 - dT_660[0]) + (dT_410 - dT_410[0])
    dT = T_p - ref["T_ad"]
    return T_p, dT


def thermochemical_map(dlnVs_mag, depth_km, mode, params):
    """
    Map positive shear-velocity deficit dlnVs_mag = -dlnVs > 0 (fractional, NOT %)
    at lower-mantle depth_km to:
      - excess temperature dT [K]
      - compositional buoyancy ratio B_r = drho_C / (rho * alpha * dT)
      - compositional fraction of dlnVs: f_s = dlnVs_C / dlnVs_total
      - net effective density deficit drho_eff / rho > 0
    mode in {'thermal', 'Fe_LLSVP', 'MORB'}.

    Parameter dict:
      S_T_1000, S_T_2800 : positive magnitudes of -(dlnVs/dT)_eff [K^-1]
      alpha_lm           : thermal expansivity at depth_km [K^-1]
      B_r_target         : prescribed compositional buoyancy ratio in [0, 0.85)
      dlnrho_dXFe        : (dlnrho/dX_Fe), typical 0.28..0.36
      dlnVs_dXFe         : -(dlnVs/dX_Fe), typical 0.25..0.45 (positive magnitude)
      drho_MORB_frac     : intrinsic MORB excess density frac, typical 0.015..0.025
      dlnVs_MORB         : MORB velocity anomaly (frac, positive = FAST), typical 0.0..0.015
    """
    frac_z = np.clip((depth_km - 1000.0) / 1800.0, 0.0, 1.0)
    S_T = params["S_T_1000"] * (1.0 - frac_z) + params["S_T_2800"] * frac_z
    alpha = params["alpha_lm"]

    if mode == "thermal":
        dT = dlnVs_mag / S_T
        return dT, 0.0, 0.0, alpha * dT

    Br = params["B_r_target"]
    if mode == "Fe_LLSVP":
        # dlnrho_C = Br * alpha * dT = dlnrho_dXFe * dXFe
        # dlnVs_mag = S_T * dT + dlnVs_dXFe * dXFe = (S_T + c_Fe * Br * alpha) * dT
        # where c_Fe = |dlnVs/dXFe| / (dlnrho/dXFe) ~ 0.8..1.5
        c_Fe = params["dlnVs_dXFe"] / params["dlnrho_dXFe"]
        S_eff = S_T + c_Fe * Br * alpha
        dT = dlnVs_mag / S_eff
        f_s = (c_Fe * Br * alpha) / S_eff
        drho_eff_frac = (1.0 - Br) * alpha * dT
        return dT, Br, f_s, drho_eff_frac

    if mode == "MORB":
        # dlnrho_C = Br * alpha * dT = drho_MORB_frac * chi_MORB
        # dlnVs_mag = S_T * dT - dlnVs_MORB * chi_MORB  (MORB slightly fast -> negative f_s!)
        # => S_eff = S_T - c_M * Br * alpha, where c_M = dlnVs_MORB / drho_MORB_frac >= 0
        c_M = params["dlnVs_MORB"] / params["drho_MORB_frac"]
        S_eff = S_T - c_M * Br * alpha
        if S_eff <= 0.15 * S_T:
            return np.nan, Br, np.nan, np.nan
        dT = dlnVs_mag / S_eff
        f_s = -(c_M * Br * alpha) / S_eff
        drho_eff_frac = (1.0 - Br) * alpha * dT
        return dT, Br, f_s, drho_eff_frac

    raise ValueError(f"Unknown mode: {mode}")


def self_test():
    ref = build_reference_profile(n_pts=800)
    z_km = ref["z_m"] / 1e3
    print("PREM + Adiabat Check:")
    for zt in [2891, 2500, 2000, 1500, 1000, 670, 410, 200]:
        i = int(np.argmin(np.abs(z_km - zt)))
        print(f"  z={z_km[i]:6.1f} km: rho={ref['rho'][i]:6.1f} kg/m3, g={ref['g'][i]:5.2f} m/s2, "
              f"P={ref['P_Pa'][i]/1e9:5.1f} GPa, alpha={ref['alpha'][i]*1e5:4.2f}e-5/K, "
              f"T_ad={ref['T_ad'][i]:6.1f} K, eta_m={ref['eta_m'][i]:.2e} Pa s, k={ref['k_cond'][i]:.2f}")

    # Benchmark vs Steinberger et al. (2025): 1280 K -> ~835 K, 501 K -> ~300 K
    for dT_cmb, target in [(1280.0, 835.0), (501.0, 300.0)]:
        _, dT = integrate_plume_adiabat(ref, dT_cmb)
        i200 = int(np.argmin(np.abs(z_km - 200.0)))
        print(f"  Adiabat benchmark: dT(CMB)={dT_cmb:.0f} K -> dT(200 km)={dT[i200]:.1f} K "
              f"(ratio={dT[i200]/dT_cmb:.3f}; Steinberger 2025 ref: {target:.0f} K, ratio={target/dT_cmb:.3f})")


if __name__ == "__main__":
    self_test()

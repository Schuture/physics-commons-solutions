#!/usr/bin/env python3
"""Conditional thermal-history transfer for an independently isolated GW input.

The driver prints coefficients only. No redshift map or template power is used.
H_f and k_phys are physical quantities at the chosen free-propagation epoch.
Assumes flat FLRW, free subhorizon waves, a constant-w interval up to reheating,
and entropy conservation thereafter. No additional damping or sources.
"""
import json
import math

M_PL_GEV = 2.435363e18  # reduced Planck mass
HBAR_GEV_S = 6.582119569e-25
OMEGA_R0_H2 = 4.184e-5
G0_EFF = 3.363
GS0_EFF = 3.909
GSTAR_SM = 106.75
H0_OVER_H_GEV = 2.133119e-42  # 100 km/s/Mpc


def propagate(Omega_gw_f, k_phys_over_m, H_eff_over_m, m_over_Mpl,
              g_star=GSTAR_SM, gs_star=GSTAR_SM,
              w_eff=1.0/3.0, N_reh=0.0):
    """Apply a transfer to a supplied physical fraction. N_reh = ln(a_rh/a_f)."""
    if min(k_phys_over_m, H_eff_over_m, m_over_Mpl, g_star, gs_star) <= 0:
        raise ValueError("Scales and effective degrees of freedom must be positive")
    if N_reh < 0 or Omega_gw_f < 0:
        raise ValueError("Supply nonnegative N_reh and GW fraction")
    rho_r0 = OMEGA_R0_H2 * 3.0 * H0_OVER_H_GEV**2 * M_PL_GEV**2
    m_GeV = m_over_Mpl * M_PL_GEV
    rho_f = 3.0 * (H_eff_over_m * m_GeV)**2 * M_PL_GEV**2
    rho_rh = rho_f * math.exp(-3.0 * (1.0 + w_eff) * N_reh)
    D_rh = math.exp(-(1.0 - 3.0 * w_eff) * N_reh)
    transfer_om = OMEGA_R0_H2 * (g_star / G0_EFF) * (GS0_EFF / gs_star)**(4.0/3.0)
    a_rh_over_a0 = (GS0_EFF / gs_star)**(1.0/3.0) * (g_star / G0_EFF * rho_r0 / rho_rh)**0.25
    a_f_over_a0 = a_rh_over_a0 * math.exp(-N_reh)
    return {
        "f0_Hz": k_phys_over_m * m_GeV * a_f_over_a0 / (2.0 * math.pi * HBAR_GEV_S),
        "Omega_gw0_h2": Omega_gw_f * D_rh * transfer_om,
        "transfer_om": transfer_om,
        "D_rh": D_rh,
        "a_f_over_a0": a_f_over_a0,
        "T_rh_GeV": (30.0 * rho_rh / (math.pi**2 * g_star))**0.25,
    }


def coefficients():
    # Unit response. Dividing out k_f/sqrt(H_f M_Pl) removes the example scales.
    out = {}
    for g in (GSTAR_SM, 100*G0_EFF):
        unit = propagate(1., 1., 1., 1.e-5, g_star=g, gs_star=g)
        out[f"{g:g}"] = {"h2Omega0_per_Omega_f": unit["transfer_om"],
                         "Hz_per_kphys_over_sqrt_Hf_Mpl": unit["f0_Hz"]/math.sqrt(1.e-5)}
    return out


if __name__ == "__main__":
    print("Unit transfer factors for g_* = g_s,* and immediate radiation domination")
    print(json.dumps(coefficients(), indent=2))

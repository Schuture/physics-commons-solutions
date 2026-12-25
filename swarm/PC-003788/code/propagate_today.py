#!/usr/bin/env python3
"""
Coordinate-independent propagation of the observer-extracted GW spectrum
Omega_GW^obs(k_phys; tau_f) from the late-time wave-zone epoch tau_f to today (Omega_{GW,0}(f_0) h^2).

Uses ONLY physical invariants measured by the geodesic observers at tau_f:
  - k_phys = k / a_eff  (conjugate to invariant radar/optical separation R)
  - H_eff  = (1/3) <theta_obs>  (observer-measured local expansion rate)
  - rho_eff = <T_{mu nu} u^mu u^nu>  (observer-measured energy density; = 3 H_eff^2 M_Pl^2 in FLRW)
  - w_eff  = <p_eff> / <rho_eff>  (for optional intermediate non-radiation era until reheating T_rh)

Standard thermal history check: matches Benedix et al. 2611.24581v2 Eqs. (48)-(49)
and Ning et al. 2612.13329 (h^2 Omega_{GW,0} ~ 1.62e-5 * Omega_GW for g_*=106.75).
"""
import json, math, os

# Physical constants (natural units hbar = c = k_B = 1)
M_PL_GEV   = 2.435363e18       # reduced Planck mass sqrt(hbar c / 8 pi G) in GeV
GEV_TO_HZ  = 1.519267e24 / 1.0 # wait: 1 GeV / (2*pi*hbar) in Hz! Let's compute from hbar!
HBAR_GEV_S = 6.582119569e-25   # GeV * s
OMEGA_R0_H2 = 4.184e-5         # photons + 3 massless neutrinos (T_0 = 2.7255 K)
G0_EFF     = 3.363
GS0_EFF    = 3.909
GSTAR_SM   = 106.75
H0_OVER_H_GEV = 2.133119e-42   # 100 km/s/Mpc in GeV

def propagate(Omega_gw_f, k_phys_over_m, H_eff_over_m, m_over_Mpl,
              g_star=GSTAR_SM, gs_star=GSTAR_SM,
              w_eff=1.0/3.0, N_reh=0.0):
    """
    N_reh = ln(a_rh / a_f) >= 0 is the number of e-folds of an intermediate era with
    constant equation of state w_eff between extraction tau_f and onset of radiation domination tau_rh.
    (N_reh = 0 recovers immediate radiation domination.)
    """
    rho_c0_h2 = 3.0 * H0_OVER_H_GEV**2 * M_PL_GEV**2
    rho_r0_h2 = OMEGA_R0_H2 * rho_c0_h2
    # At tau_f: rho_f = 3 H_f^2 M_Pl^2 (with H_f = H_eff_over_m * m_over_Mpl * M_Pl)
    m_GeV = m_over_Mpl * M_PL_GEV
    H_f_GeV = H_eff_over_m * m_GeV
    k_f_GeV = k_phys_over_m * m_GeV
    rho_f = 3.0 * H_f_GeV**2 * M_PL_GEV**2

    # Dilution factor from intermediate era (a_f / a_rh)^{1 - 3 w_eff} = exp(-(1-3w_eff)*N_reh):
    # Check: rho_GW ~ a^{-4}, rho_tot ~ a^{-3(1+w)} => rho_GW/rho_tot ~ a^{-(1-3w)}!
    D_rh = math.exp(-(1.0 - 3.0 * w_eff) * N_reh)
    # At reheating: rho_rh = rho_f * exp(-3*(1+w)*N_reh), k_rh = k_f * exp(-N_reh)
    # Matching entropy: (a_rh / a_0)^3 = (gs_0 / gs_*) * (T_0 / T_rh)^3
    # Using rho_rh = (g_* / g_0) * (T_rh / T_0)^4 * rho_r0_h2 / h^2 (note h cancels in a_rh/a_0!):
    #   (a_rh / a_0) = (gs_0 / gs_*)^{1/3} * (g_* / g_0)^{1/4} * (rho_r0_h2 / rho_rh)^{1/4}
    #   where h^2 cancels in Omega_GW,0 h^2 = Omega_GW(tau_f) * D_rh * (g_0/g_*)^{1/3} * (gs_*/gs_0)^{4/3}?
    # Exact check with g_s = g:
    #   rho_GW,0 / rho_r,0 = (rho_GW,rh / rho_r,rh) * (a_rh/a_0)^(-4) / [ (g_0/g_*)*(gs_*/gs_0)^{4/3} * (a_rh/a_0)^(-4) ]
    #   Wait: rho_r,0 = (g_0/g_*) * (gs_*/gs_0)^{4/3} * rho_r,rh * (a_rh/a_0)^4? NO!
    #   T_0 / T_rh = (gs_*/gs_0)^{1/3} (a_rh/a_0) => (T_0/T_rh)^4 = (gs_*/gs_0)^{4/3} (a_rh/a_0)^4
    #   rho_r,0 / rho_r,rh = (g_0/g_*) * (gs_*/gs_0)^{4/3} (a_rh/a_0)^4
    #   Therefore:
    #   Omega_GW,0 h^2 = Omega_GW,rh * Omega_r,0 h^2 * (g_* / g_0) * (gs_0 / gs_*)^{4/3}!
    #   Check when gs_* = g_* and gs_0 = g_0: (g_*/g_0)*(g_0/g_*)^{4/3} = (g_0/g_*)^{1/3}! EXACT!
    transfer_om = OMEGA_R0_H2 * (g_star / G0_EFF) * (GS0_EFF / gs_star)**(4.0/3.0)
    Omega_gw0_h2 = Omega_gw_f * D_rh * transfer_om

    # Frequency today (h drops out because T_0 = 2.7255 K is independent of h!):
    # f_0 = (k_rh / (2 pi)) * (a_rh / a_0) / hbar
    rho_rh = rho_f * math.exp(-3.0 * (1.0 + w_eff) * N_reh)
    k_rh_GeV = k_f_GeV * math.exp(-N_reh)
    # Note: rho_r0_h2 is rho_{r,0} * h^2; wait! rho_{r,0} = (pi^2/30) g_0 T_0^4 is FIXED (independent of h!),
    # because Omega_{r,0} h^2 = rho_{r,0} / (rho_{c,0}/h^2)! So rho_r0_h2 IS literally rho_{r,0} in GeV^4!
    a_rh_over_a0 = (GS0_EFF / gs_star)**(1.0/3.0) * (g_star / G0_EFF)**(0.25) * (rho_r0_h2 / rho_rh)**(0.25)
    f0_Hz = (k_rh_GeV * a_rh_over_a0) / (2.0 * math.pi * HBAR_GEV_S)

    return {
        "f0_Hz": f0_Hz,
        "Omega_gw0_h2": Omega_gw0_h2,
        "transfer_om": transfer_om,
        "D_rh": D_rh,
        "a_f_over_a0": a_rh_over_a0 * math.exp(-N_reh),
        "T_rh_GeV": (30.0 * rho_rh / (math.pi**2 * g_star))**0.25,
    }

if __name__ == "__main__":
    # Cross-check against 2611.24581v2 Eqs. (48)-(49) and 2612.13329!
    # 1) Check transfer_om for g_* = gs_* = 106.75 vs 100*g_0:
    r1 = propagate(1.0, 1.0, 1.0, 1.0e-5, g_star=GSTAR_SM, gs_star=GSTAR_SM)
    r2 = propagate(1.0, 1.0, 1.0, 1.0e-5, g_star=100.0*G0_EFF, gs_star=100.0*G0_EFF)
    print(f"Check 2612.13329 (g_*=106.75): Omega_GW,0 h^2 / Omega_GW = {r1['transfer_om']:.4e} (paper: 1.62e-5)")
    # Compare 2611.24581v2 Eq. (49): f ~ 3.2e10 Hz * (k/a)/sqrt(H M_Pl) for g_*/g_0 = 100 (g_{S,*}=g_*)
    print(f"Check 2611.24581v2 Eq. (49) (g_S*=g_*=100*g_0): f_0 / [(k/a)/sqrt(H M_Pl)] = {r2['f0_Hz'] / math.sqrt(1.0e-5):.4e} Hz (paper: 3.2e10 Hz)")
    # Apply to our 2D monodromy oscillon run (N=64, 1+log, t=7.0, k=2k0, converged nmu=nphi=20):
    #   a_eff = 1.377289, H_eff = 0.037445, k_phys = 2*(2pi/16)/1.377289 = 0.57025, Omega_obs(k=2k0) = 1.882e-5
    for label, m_Mpl, w_eff, N_reh, om in [
        ("GUT-scale m=1e-5 M_Pl, immediate RD (N=64 q=20)", 1e-5, 1/3, 0.0, 1.8823259e-5),
        ("GUT-scale m=1e-5 M_Pl, immediate RD (N=128 q=12)", 1e-5, 1/3, 0.0, 3.289466e-5),
        ("GUT-scale m=1e-5 M_Pl, 5 e-folds oscillon MD (N=64 q=20)", 1e-5, 0.0, 5.0, 1.8823259e-5),
        ("ET/LIGO-scale m=1e-18 M_Pl, immediate RD (N=64 q=20)", 1e-18, 1/3, 0.0, 1.8823259e-5),
        ("LISA-scale m=1e-27 M_Pl, immediate RD (N=64 q=20)", 1e-27, 1/3, 0.0, 1.8823259e-5),
    ]:
        out = propagate(om, 2*2*math.pi/16.0/1.377289, 0.037445, m_Mpl, w_eff=w_eff, N_reh=N_reh)
        print(f"  {label}: f0={out['f0_Hz']:.3e} Hz, Omega_GW,0 h^2={out['Omega_gw0_h2']:.3e}, T_rh={out['T_rh_GeV']:.2e} GeV")

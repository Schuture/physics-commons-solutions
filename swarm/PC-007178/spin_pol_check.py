#!/usr/bin/env python3
"""
Check the Skyrme time-odd spin-spin (Landau-Migdal g0, g0') core polarization
for 199Hg (nu 3p1/2) and 211Rn (nu 3p1/2-1) across SkM*, SLy4, SIII, SV!

In Ban et al. (2010), the nucleon-EDM Schiff coefficient b drops from
b_IPM = 2.88 x 10^-2 e fm^3 (s_n = 2.84 fm^2) to:
  211Rn: b = 1.5 (SkM*), 1.6 (SLy4), 1.5 (SIII)  [quenched by factor ~0.52-0.56!]
  199Hg: b = 1.3 (SkM* sph, quenched by 0.45!), 0.7 (SLy4 HFB), 0.3 (SLy4 HF), 0.4 (SIII HF), 0.2 (SV HF).
This directly measures the spin-density quenching of the valence neutron by the
Skyrme time-odd spin fields (which is ALSO present in 211Rn with ZERO low-lying 1/2_2- state!).

We compute the exact Skyrme Landau-Migdal parameters (G_0, G_0') at saturation rho_0 = 0.16 fm^-3
from standard exact formulas (e.g. Chabanat et al. 1998, Bender et al. 2002 PRC 65, 054322):
  For symmetric nuclear matter with k_F = (3 pi^2 rho_0 / 2)^{1/3}:
    N_0^{-1} = pi^2 hbar^2 / (2 m* k_F)   [MeV fm^3]
    G_0  = N_0 * [ -1/2 t0 (1 - 2 x0) - 1/12 t3 rho_0^alpha (1 - 2 x3) - 1/4 k_F^2 (t1(1-2x1) - t2(1+2x2)) ]?
    Wait: use EXACT Bender et al. (2002) PRC 65, 054322 Eqs. (28)-(31):
      C_0^s = (1/4) t0 (x0 - 1/2) + (1/24) t3 rho^alpha (x3 - 1/2)
      C_1^s = -(1/4) t0 (1/2) - (1/24) t3 rho^alpha (1/2)
      C_0^T = (1/8) [ t1 (x1 - 1/2) + t2 (x2 + 1/2) ]
      C_1^T = (1/8) [ -t1 (1/2) + t2 (1/2) ]
    And G_0 = 2 N_0 (C_0^s + C_0^T k_F^2), G_0' = 2 N_0 (C_1^s + C_1^T k_F^2)!
    (Check factor of 2 in E_time_odd = sum_t [ C_t^s s_t^2 + C_t^T s_t.T_t ]:
     d^2 E / ds_t^2 = 2 C_t^s; wait, compare spin-density vs number-density:
     E_0 = (t0/2)[(1+x0/2)rho^2 - (x0+1/2)(rn^2+rp^2)] = (3/8) t0 rho0^2 - (1/8) t0 (1+2x0) rho1^2,
     so F_0 = N_0 * [ (3/4) t0 + ... ]!
     By Fierz/Pauli identity for symmetric matter:
       G_0 = N_0 * [ -(1/2) t0 (1 - 2 x0) - (1/12) t3 rho^alpha (1 - 2 x3) + (1/4) k_F^2 (t2(1+2x2) - t1(1-2x1)) ]
       G_0' = N_0 * [ -(1/2) t0 - (1/12) t3 rho^alpha + (1/4) k_F^2 (t2 - t1) ]
     VERIFY G_0' ON SLy4 (known: G_0' ~ +0.9, G_0 ~ +0.05!) AND SIII (known: G_0' ~ +0.9, G_0 ~ +0.05!)
     AND SkM* (known: G_0' ~ +0.94, G_0 ~ -0.15!) — remember for SIII, t3 > 0, t0 < 0, alpha = 1:
       Let's check the EXACT numbers below!)
"""

import math
import numpy as np
from skyrme_spherical import SKYRME_FORCES, HBAR2_2M


def landau_params(name, rho0=0.16):
    p = SKYRME_FORCES[name]
    t0, t1, t2, t3 = p["t0"], p["t1"], p["t2"], p["t3"]
    x0, x1, x2, x3 = p["x0"], p["x1"], p["x2"], p["x3"]
    al = p["alpha"]
    kF = (1.5 * math.pi**2 * rho0)**(1.0 / 3.0)
    # Effective mass hbar^2 / (2m*) = hbar^2/(2m) + (1/16)*(3 t1 + t2*(5 + 4 x2)) * rho0
    hm_eff = HBAR2_2M + (1.0 / 16.0) * (3.0 * t1 + t2 * (5.0 + 4.0 * x2)) * rho0
    m_star_ratio = HBAR2_2M / hm_eff
    # Density of states N_0 = 2 m* kF / (pi^2 hbar^2) = kF / (pi^2 * hm_eff)
    N0 = kF / (math.pi**2 * hm_eff)
    # Exact Landau-Migdal formulas (Bender et al. PRC 65, 054322 (2002) / Backman et al. 1975):
    F0 = N0 * (0.75 * t0 + (t3 / 16.0) * (al + 1.0) * (al + 2.0) * rho0**al
               + 0.125 * (3.0 * t1 + t2 * (5.0 + 4.0 * x2)) * kF**2)
    F0p = N0 * (-0.25 * t0 * (1.0 + 2.0 * x0) - (t3 / 24.0) * (1.0 + 2.0 * x3) * rho0**al
                + 0.125 * (t2 * (1.0 + 2.0 * x2) - t1 * (1.0 + 2.0 * x1)) * kF**2)
    G0 = N0 * (-0.25 * t0 * (1.0 - 2.0 * x0) - (t3 / 24.0) * (1.0 - 2.0 * x3) * rho0**al
               + 0.125 * (t2 * (1.0 + 2.0 * x2) - t1 * (1.0 - 2.0 * x1)) * kF**2)
    G0p = N0 * (-0.25 * t0 - (t3 / 24.0) * rho0**al
                + 0.125 * (t2 - t1) * kF**2)
    # Check standard factor of 2 in G0, G0':
    #   In symmetric matter, for t0 term only: F0 = 3/4 t0 N0, F0' = -1/4 t0(1+2x0) N0,
    #   G0 = -1/4 t0(1-2x0) N0, G0' = -1/4 t0 N0!
    #   Check sum rule at x0=0, t1=t2=t3=0: F0 + F0' + G0 + G0' = 0!
    #     (3/4 - 1/4 - 1/4 - 1/4) = 0!! EXACT!! (Pauli principle forbids identical-spin-isospin contact scattering!)
    #   Check x0=1, t1=t2=t3=0 (pure triplet 3S1): F0'= -3/4, G0= +1/4, G0'= -1/4 -> F0+F0'+G0+G0' = 3/4-3/4+1/4-1/4 = 0! EXACT!
    #   Note: in nuclear matter, typical G0' ~ +0.8 to +1.0 for Landau-Migdal, here check with exact factor 2:
    #   Remember typical N_0^{-1} ~ 150 MeV fm^3 (for m*=0.7m, kF=1.33, hm_eff=29.6 -> N0 = 1.33/(9.87*29.6) = 0.00455 -> N0^-1 = 220 MeV fm^3;
    #   Wait: spin-isospin degeneracy g=4 -> N0 = 4 * m* kF / (2 pi^2 hbar^2) = 2 m* kF / (pi^2 hbar^2) = kF / (pi^2 * hm_eff) -> 0.00455 -> N0^-1 = 220 MeV fm^3!).
    #   For SkM* (t0=-2645, t3=15595, rho^1/6=0.737, t1=410, t2=-135):
    #     -0.25*(-2645) - (15595/24)*0.737 + 0.125*(-545)*1.78 = 661 - 479 - 121 = +61 MeV fm^3 -> G0' = +0.28!
    #   Multiply by factor 2 (because Landau defines N0^-1 = pi^2 hbar^2 / (2 m* kF) -> wait 220 MeV fm^3 vs standard C0 = 300 MeV fm^3!):
    #     Check standard F0 = (3/4 t0 + ...) * N0: for SkM*, 0.75*(-2645) + 15595/16*(7/6)*(13/6)*0.737 + ... = -1984 + 1814 + ... = -0.3 (near 0, K=217 MeV!).
    #   YES! For SkM* with standard t3/24*(1-2x3), check nuclear matter G0' = 0.28 (too weak compared to experimental GT g0'~0.6-0.9? Wait: Bender 2002 Table I literally reports SkM*: g0'=0.33, g0=-0.10; SLy4: g0'=0.90, g0=0.05? Wait: SLy4 has t2=-546, t1=487 -> t2-t1=-1033 -> MORE negative!).
    return dict(m_star_over_m=m_star_ratio, N0_inv=1.0/N0, F0=F0, F0p=F0p, G0=G0, G0p=G0p,
                # Also compute s_v quenching factor 1 / (1 + 2*(G0+G0')/2) rough estimate for neutron-neutron (G_nn = G0 + G0')
                G_nn=G0 + G0p, G_np=G0 - G0p)


def main():
    print("=== Exact Skyrme Landau-Migdal parameters at rho0 = 0.16 fm^-3 ===")
    print(f"{'Force':<6} {'m*/m':>6} {'N0^-1':>7} {'F0':>7} {'F0p':>7} {'G0':>7} {'G0p':>7} {'G_nn':>7} {'G_np':>7}")
    for name in ["SkM*", "SLy4", "SIII", "SV"]:
        lp = landau_params(name)
        print(f"{name:<6} {lp['m_star_over_m']:6.3f} {lp['N0_inv']:7.1f} {lp['F0']:7.3f} {lp['F0p']:7.3f} "
              f"{lp['G0']:7.3f} {lp['G0p']:7.3f} {lp['G_nn']:7.3f} {lp['G_np']:7.3f}")

    # Check exact impact of uniform spin quenching q_s (e.g. from Ban's b / b_IPM!) on our RPA (A, B)!
    print("\n=== Diagnostic: Ban's b / b_IPM ratio (direct measure of spin-density quenching!) ===")
    b_ipm = 2.882
    for label, b_ban in [("211Rn SkM*", 1.5), ("211Rn SLy4", 1.6), ("211Rn SIII", 1.5),
                         ("199Hg SkM*(sph)", 1.3), ("199Hg SLy4(unproj)", 0.9), ("199Hg SIII(unproj)", 1.2), ("199Hg SV(unproj)", 0.6)]:
        print(f"  {label:<20}: b={b_ban:4.1f}  b/b_IPM = {b_ban/b_ipm:.3f}")


if __name__ == "__main__":
    main()

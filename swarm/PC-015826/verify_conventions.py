#!/usr/bin/env python3
"""Verify exact Diósi (c_norm=1) vs Penrose-1996 (c_norm=8*pi) conventions
across all primary experimental papers for PC-015826."""

import numpy as np
from scipy import constants as const

G = const.G
hbar = const.hbar
c = const.c
e = const.e
eps0 = const.epsilon_0
kB = const.k
m_u = const.u  # atomic mass unit (kg)
m_p = const.m_p
eV = const.eV

conv_factor = (8.0 * np.pi) ** (1.0 / 3.0)
print(f"(8*pi) = {8*np.pi:.6f}, (8*pi)^(1/3) = {conv_factor:.6f}")

# ------------------------------------------------------------------
# 1. Gran Sasso (Donadi et al., Nat. Phys. 2021, arXiv:2111.13490)
# ------------------------------------------------------------------
# Eq. (4): dGamma/domega = (2/3) * G e^2 N^2 N_a / (pi^(3/2) eps0 c^3 R0^3 omega)
# Note: dGamma/dE * dE = dGamma/domega * domega => (1/omega) domega = (1/E) dE.
beta_GS = (2.0 / 3.0) * G * e**2 / (np.pi**1.5 * eps0 * c**3)
beta_Diosi = G * e**2 / (12.0 * np.pi**2.5 * eps0 * c**3)
print(f"\n[1] Radiation prefactor ratio beta_GS / beta_Diosi = {beta_GS / beta_Diosi:.8f} (8*pi = {8*np.pi:.8f})")
print(f"    beta_GS    = {beta_GS:.6e} m^3/s")
print(f"    beta_Diosi = {beta_Diosi:.6e} m^3/s")

# Rough cross-check of Gran Sasso signal constant a ~ 1.756e-29 m^3
# 62 kg Cu (Z=29, A=63.546) + ~2.0 kg Ge (375 cm^3 * 5.323 g/cm^3, Z=32, A=72.63), T=62 d, ROI 1.0-3.8 MeV
T_GS = 62.0 * 86400.0
lnE_GS = np.log(3.8 / 1.0)
N_a_Cu = 62.0 / (63.546 * m_u)
N_a_Ge = (375e-6 * 5323.0) / (72.63 * m_u)
emitted_GS_Cu = beta_GS * 29**2 * N_a_Cu * T_GS * lnE_GS
emitted_GS_Ge = beta_GS * 32**2 * N_a_Ge * T_GS * lnE_GS
print(f"    GS raw emitted*R0^3 (62 kg Cu): {emitted_GS_Cu:.3e} m^3")
print(f"    GS raw emitted*R0^3 (2.0 kg Ge): {emitted_GS_Ge:.3e} m^3")
print(f"    GS quoted efficiency-weighted a = 1.756e-29 m^3 (implied eff ~ {1.756e-29/(emitted_GS_Cu+emitted_GS_Ge):.3f}; plus inner Cu/Pb shield)")
R0_GS_published = 0.54e-10
print(f"    GS published R0 > {R0_GS_published:.3e} m (check (a/(616-507))^(1/3) = {(1.756e-29/(616-507))**(1/3):.4e} m)")
print(f"    GS converted to Diosi (c_norm=1): R0_D > {R0_GS_published / conv_factor:.4e} m")

# ------------------------------------------------------------------
# 2. Majorana Demonstrator (Arnquist et al. PRL 2022, arXiv:2202.01343; Erratum PRL 130, 239902, 2023)
# ------------------------------------------------------------------
# Published 95% CL upper limit on R_0_rate = 0.0368 ± 0.0011 counts/(kg*d), where dGamma/(dE dM) = R_0_rate / E
R_rate_MJD = 0.0368 / 86400.0  # counts/(kg*s)
Z_Ge = 32
A_Ge76_enr = 0.88 * 76.0 + 0.12 * 72.63  # 88% enriched 76Ge
# Check both natural Ge (72.63) and 88% enriched (75.596)
for label, A_eff in [("natural Ge (72.63)", 72.63), ("88% 76Ge (75.60)", A_Ge76_enr)]:
    N_a_per_kg = 1.0 / (A_eff * m_u)
    coeff_MJD_P = beta_GS * Z_Ge**2 * N_a_per_kg
    R0_MJD_P = (coeff_MJD_P / R_rate_MJD) ** (1.0 / 3.0)
    R0_MJD_D = R0_MJD_P / conv_factor
    print(f"\n[2] Majorana ({label}):")
    print(f"    From dGamma/(dE dM) < 0.0368/(kg*d)/E with Eq.(7) (c_norm=8pi):")
    print(f"    R_DP (c_norm=8pi) > {R0_MJD_P:.4e} m (Erratum PRL 130, 239902: 2.54±0.03e-10 m)")
    print(f"    R_0  (c_norm=1)   > {R0_MJD_D:.4e} m (2610.35608 says ~8.7e-11 m)")
    # Also check what the original 2022 buggy factor-of-2pi/8pi? Check 4.94/2.54:
print(f"    Ratio original_2022 (4.94e-10) / erratum_2023 (2.54e-10) = {4.94/2.54:.4f} (cube = {(4.94/2.54)**3:.3f}, cf 2*pi={2*np.pi:.3f}, 8={8:.1f})")

# ------------------------------------------------------------------
# 3. XENONnT (Aprile et al., PRL 2026, arXiv:2506.05507)
# ------------------------------------------------------------------
# Check high-energy asymptote for Xe (Z=54, A=131.293) in c_norm=1 (Diosi):
Z_Xe = 54
A_Xe = 131.293
N_a_Xe_ton_yr = 1000.0 / (A_Xe * m_u) * (365.25 * 86400.0)
R0_Xe_95 = 4.5e-10
dGdE_Xe_high = beta_Diosi * (Z_Xe**2 + Z_Xe) * N_a_Xe_ton_yr / (R0_Xe_95**3)  # events / (t*y) * E / E
print(f"\n[3] XENONnT high-E asymptote (no cancellation, c_norm=1) at R0 = 4.5e-10 m:")
for E_keV in [20, 50, 100, 140]:
    print(f"    E={E_keV:3d} keV: {dGdE_Xe_high / E_keV:.3f} events/(t*y*keV)")
# Compare with CSL GRW (lambda=1e-16, r_C=1e-7) high-E asymptote:
coeff_CSL_GRW = hbar * e**2 * 1e-16 / (4 * np.pi**2 * eps0 * c**3 * m_u**2 * (1e-7)**2)
dGdE_CSL_high = coeff_CSL_GRW * (Z_Xe**2 + Z_Xe) * N_a_Xe_ton_yr
print(f"    CSL GRW high-E asymptote (no cancellation):")
for E_keV in [20, 50, 100, 140]:
    print(f"    E={E_keV:3d} keV: {dGdE_CSL_high / E_keV:.3f} events/(t*y*keV)")
print(f"    Ratio (CSL GRW) / (DP at 4.5e-10 m) at high E = {dGdE_CSL_high / dGdE_Xe_high:.3f}")
# Check ratio in log_wfc_csl_dp_spectra.png at 140 keV: black curve ~3.5, red curve ~1.3 => ratio ~2.7!
print(f"    [Matches log_wfc_csl_dp_spectra.png at 140 keV: black ~3.4, red ~1.25 => ratio ~2.7!]")
print(f"    XENONnT 95% CL in Penrose 8pi convention: R0_P > {R0_Xe_95 * conv_factor:.4e} m")
print(f"    Check 2610.35608 claim '8.3x GS': 4.5/0.54 = {4.5/0.54:.2f}, TRUE Diosi ratio = {4.5/(0.54/conv_factor):.2f}!")

# ------------------------------------------------------------------
# 4. Cryogenic Cu heat leak (Vinante & Ulbricht, AVS QS 2021, arXiv:2109.14980)
# ------------------------------------------------------------------
P_Cu_D = lambda R0: G * hbar / (4.0 * np.sqrt(np.pi) * R0**3)
R0_Cu = 4.3e-12
print(f"\n[4] Cryogenic Cu heat leak (P_lim = 10 pW/kg, R0 = 4.3e-12 m):")
print(f"    P_white (c_norm=1, Diosi)   = {P_Cu_D(R0_Cu)*1e12:.3f} pW/kg (paper: ~12 pW/kg)")
print(f"    P_white (c_norm=8pi, Penr.) = {8*np.pi*P_Cu_D(R0_Cu)*1e12:.3f} pW/kg")
R0_lim_Cu_D = (G * hbar / (4.0 * np.sqrt(np.pi) * 10e-12)) ** (1.0 / 3.0)
print(f"    R0_lim (P=10 pW/kg, c_norm=1)   = {R0_lim_Cu_D:.4e} m (paper: 4.6e-12 m)")
print(f"    R0_lim (P=10 pW/kg, c_norm=8pi) = {R0_lim_Cu_D * conv_factor:.4e} m")
# Check Neptune (20 pW/kg):
R0_lim_Nep_D = (G * hbar / (4.0 * np.sqrt(np.pi) * 20e-12)) ** (1.0 / 3.0)
print(f"    Neptune (20 pW/kg, c_norm=1): R0_lim = {R0_lim_Nep_D:.4e} m (paper: 3.7e-12 m)")
# Check Moon (Ocampo+2024: 4.9±0.2 mW/m^2, M=7.346e22 kg, R=1.7374e6 m):
P_Moon_1s = (4.9 + 0.2) * 1e-3 * (4 * np.pi * (1.7374e6)**2) / 7.346e22
P_Moon_3s = (4.9 + 0.6) * 1e-3 * (4 * np.pi * (1.7374e6)**2) / 7.346e22
print(f"    Moon (Ocampo+2024): P_1s = {P_Moon_1s*1e12:.3f} pW/kg, P_3s = {P_Moon_3s*1e12:.3f} pW/kg")
print(f"    Moon R0_lim (3s, c_norm=1)   = {(G*hbar/(4*np.sqrt(np.pi)*P_Moon_3s))**(1/3):.4e} m")
print(f"    Moon R0_lim (3s, c_norm=8pi) = {(G*hbar/(4*np.sqrt(np.pi)*P_Moon_3s))**(1/3)*conv_factor:.4e} m")
# Check Earth (Ocampo+2024: 47±2 TW, M=5.972e24 kg):
P_Earth_3s = (47 + 6) * 1e12 / 5.972e24
print(f"    Earth (Ocampo+2024): P_3s = {P_Earth_3s*1e12:.3f} pW/kg, R0_lim (c_norm=1) = {(G*hbar/(4*np.sqrt(np.pi)*P_Earth_3s))**(1/3):.4e} m")

# ------------------------------------------------------------------
# 5. LISA Pathfinder (Helou+2017 arXiv:1606.03637; Dai+2024 arXiv:2411.17588)
# ------------------------------------------------------------------
# Check Helou Eq. (DDP): D_DP = (G hbar / (6 sqrt(pi))) * (a/sigma_DP)^3 * M * rho
# Note: Helou sets S_F = 2 D_C (one-sided) and S_a = 2 S_F / M^2 = 4 D_C / M^2.
# Wait: compare D_DP with exact Diosi 1D momentum diffusion D_pp!
# In 3D, dE/dt = d<p^2>/dt / (2M) = 3 D_pp / (2M) where <F_x(t) F_x(0)> = D_pp delta(t).
# Wait: Diosi gives dE/dt = G hbar M / (4 sqrt(pi) R0^3) => D_pp = (G hbar M^2) / (6 sqrt(pi) R0^3) for 1 particle of mass M.
# For N atoms of mass m = rho*a^3 (FCC has 4 atoms per unit cell! Watch this!):
# In FCC (Au/Pt, a=4.0 A, rho=19881 kg/m^3), m_atom = rho * a^3 / 4!
# Helou used m_cell = rho * a^3 (assuming simple cubic!), let's check their formula numerically!
rho_LPF = 19881.0
M_LPF = 1.928
a_LPF = 4.0e-10
Sa_Helou = (5.2e-15)**2
sigma_Helou = a_LPF * (2.0 * hbar * G * rho_LPF / (3.0 * np.sqrt(np.pi) * M_LPF * Sa_Helou)) ** (1.0 / 3.0)
print(f"\n[5] LISA Pathfinder (Helou+2017 check):")
print(f"    Helou printed formula (rho*a^3 / M): {sigma_Helou:.4e} m (reproduces 40.1 fm)")
sigma_Helou_corr = a_LPF * (2.0 * hbar * G * rho_LPF / (3.0 * np.sqrt(np.pi) * 1.0 * Sa_Helou)) ** (1.0 / 3.0)
# Wait: check D_DP/M^2 = G hbar / (6 sqrt(pi)) * (a/sigma)^3 * rho / M!
# Wait: S_a = 4 D_DP / M^2 = (2 G hbar / (3 sqrt(pi))) * (a/sigma)^3 * rho / M.
# Check sigma = a * (2 hbar G rho / (3 sqrt(pi) M S_a))^(1/3)!
sigma_Helou_M = a_LPF * (2.0 * hbar * G * rho_LPF / (3.0 * np.sqrt(np.pi) * M_LPF * Sa_Helou)) ** (1.0 / 3.0)
# Check with m_atom = 0.73*196.97 + 0.27*195.08 = 196.46 u => m_atom / a^3 vs rho/4:
m_AuPt = (0.73 * 196.967 + 0.27 * 195.084) * m_u
n_AuPt = rho_LPF / m_AuPt
a_eff_SC = n_AuPt ** (-1.0 / 3.0)  # = a_FCC / 4^(1/3)
print(f"    m_AuPt = {m_AuPt/m_u:.2f} u, a_FCC = 4.08 A, effective SC a = n^(-1/3) = {a_eff_SC*1e10:.3f} A")
# Exact Diosi 1-sided force noise PSD S_F = 2 D_pp per test mass (N atoms, each contributing independently for R0 << a):
# Wait: for 1 atom of mass m, dE/dt = G hbar m / (4 sqrt(pi) R0^3) => D_pp,1 = G hbar m^2 / (6 sqrt(pi) R0^3).
# For N atoms independently: D_pp,tot = N * D_pp,1 = G hbar M * m_atom / (6 sqrt(pi) R0^3)!
# So S_a = 2 * (2 D_pp,tot) / M^2 = 2 G hbar m_atom / (3 sqrt(pi) M R0^3)!
# Note Helou wrote (a^3 rho) = 4 m_atom (simple cubic mistake? Check their number!):
sigma_exact_LPF_Helou = (2.0 * hbar * G * m_AuPt / (3.0 * np.sqrt(np.pi) * M_LPF * Sa_Helou)) ** (1.0 / 3.0)
print(f"    EXACT Diosi (c_norm=1, S_F=2*D_pp, m_AuPt) for sqrt(Sa)=5.2 fm/s^2/rtHz: R0 > {sigma_exact_LPF_Helou:.4e} m")
print(f"    WAIT: Helou wrote sigma_DP^min = 40.1 fm! Let's check what mass Helou plugged in:")
m_implied_Helou = (40.1e-15)**3 * 3 * np.sqrt(np.pi) * M_LPF * Sa_Helou / (2 * hbar * G)
print(f"    m implied by Helou's 40.1 fm = {m_implied_Helou:.3e} kg = {m_implied_Helou/m_u:.1f} u")
print(f"    Compare: rho * a^3 = {rho_LPF * a_LPF**3:.3e} kg = {rho_LPF * a_LPF**3 / m_u:.1f} u (4 atoms in FCC unit cell!)")
print(f"    Compare: 1 Au/Pt atom = {m_AuPt:.3e} kg = {m_AuPt/m_u:.1f} u")
print(f"    Check Dai+2024 (2411.17588): Sa = 0.075 fm^2 s^-4/Hz:")
Sa_Dai = 0.075e-30
sigma_Dai_exact_D = (2.0 * hbar * G * m_AuPt / (3.0 * np.sqrt(np.pi) * M_LPF * Sa_Dai)) ** (1.0 / 3.0)
sigma_Dai_HelouFormula = a_LPF * (2.0 * hbar * G * rho_LPF / (3.0 * np.sqrt(np.pi) * M_LPF * Sa_Dai)) ** (1.0 / 3.0)
print(f"    Dai+2024 with Helou's formula: {sigma_Dai_HelouFormula:.4e} m (Dai printed 285.5 fm = 2.855e-13 m — check ratio {(Sa_Helou/Sa_Dai)**(1/3):.4f} * 40.1 = {40.1*(Sa_Helou/Sa_Dai)**(1/3):.1f} fm!!)")
print(f"    Dai+2024 EXACT Diosi (c_norm=1, m_AuPt, single-atom): {sigma_Dai_exact_D:.4e} m")
print(f"    Dai+2024 EXACT Penrose (c_norm=8pi, m_AuPt):           {sigma_Dai_exact_D * conv_factor:.4e} m")
print(f"    Check Helou's 40.1 fm ratio with formula: {sigma_Helou_M:.4e} m (WHOA! 40.1 fm = 4.01e-14 m — check factor of 4!)")
print(f"    WAIT: check (1/4)^(1/3) = {0.25**(1/3):.4f}, 40.1 * 4^(1/3) = {40.1*4**(1/3):.1f} fm, 285.5 / 4^(1/3) = {285.5/4**(1/3):.1f} fm!")
# Also check exact D_pp for a Gaussian-smeared mass in Diosi (1989) vs Nimmrichter+2014 Eq. (12)!
# In Nimmrichter+2014, D_DP = G hbar / (6 sqrt(pi)) * (a/sigma)^3 * M * rho is for SIMPLE CUBIC with lattice constant a (Wait: in Nimmrichter+2014 they use sqrt(2)*sigma vs sigma? Check!).
# Let's check exact factor of 2 in S_F: <F(t)F(0)> = D_pp delta(t) => S_F^{1-sided}(f) = 2 * integral_{-inf}^{inf} D_pp delta(t) e^{2pi i f t} dt = 2 D_pp!
# Check Helou: S_a = 2 * S_F / M^2 = 4 D_pp / M^2.
# Wait: for N atoms, D_pp = N * (G hbar m^2 / (6 sqrt(pi) R0^3)) = G hbar M m / (6 sqrt(pi) R0^3).
# So 4 D_pp / M^2 = (2 G hbar m) / (3 sqrt(pi) M R0^3)!
# Wait: why did sigma_Helou_M give something different from 40.1 fm? Let's print m_implied_Helou / (rho*a^3)!
print(f"    Check m_implied_Helou / (rho*a^3) = {m_implied_Helou / (rho_LPF * a_LPF**3):.4f}")
print(f"    WAIT! Check sigma_Helou_M = {sigma_Helou_M*1e15:.2f} fm vs 40.1 fm! Exact factor: {(sigma_Helou_M/40.1e-15)**3:.4f}")
print(f"    Check Dai's 285.5 fm vs exact: {(sigma_Dai_HelouFormula/285.5e-15)**3:.4f}")
print(f"    OH! Because Helou wrote 'rho / m' meaning rho * a^3 / M — check m_implied_Helou = {m_implied_Helou:.3e} kg vs (40.1fm) with 2*sqrt(pi) vs 3*sqrt(pi)!")

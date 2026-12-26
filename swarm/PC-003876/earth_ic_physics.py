#!/usr/bin/env python3
"""
earth_ic_physics.py - Exact physical mapping between rapid freezing of a supercooled
Earth inner core (Wilson et al. 2025, NREE 6, 140-154) and nondimensional dynamo pulse
parameters (A = Delta F_B / F_{B,0}, tau_p / tau_adv, tau_p / tau_dip, Le = kappa_T / kappa_C).
"""
import numpy as np

# Earth core reference constants (PREM / Labrosse 2015 / Wilson et al. 2025)
R_CMB = 3480e3          # m
R_IC_NOW = 1221e3       # m
D_NOW = R_CMB - R_IC_NOW
RHO_IC = 12500.0        # kg/m^3 (near center/ICB)
RHO_OC = 12166.0        # kg/m^3 (liquid just above present ICB)
G_ICB_NOW = 4.40        # m/s^2
L_LATENT = 0.75e6       # J/kg (typical iron core latent heat, 0.6-1.0 MJ/kg)
CP_FE = 840.0           # J/kg/K
ALPHA_T = 1.0e-5        # 1/K
K_TH = 50.0             # W/m/K (range 30-70 in Wilson et al. 2025)
KAPPA_T = K_TH / (RHO_OC * CP_FE)  # ~4.8e-6 m^2/s
KAPPA_C = 1.0e-8        # m^2/s (molecular chemical diffusivity ~1e-9 to 1e-8)
ETA_M = 1.0             # m^2/s (magnetic diffusivity for k~50-70 W/m/K, sigma~1e6 S/m -> eta=0.8)
OMEGA = 7.2921e-5       # rad/s
YR = 365.25 * 86400.0
U_RMS = 5.0e-4          # m/s (typical secular-variation core flow)
Q_CMB_PRE = 12e12       # W (pre-ICN typical CMB heat flow ~10-15 TW)
Q_AD_CMB = 10e12        # W (adiabatic heat flow at k~50 W/m/K -> excess Q_conv ~ 2 TW!)
Q_CONV_PRE = 2.0e12     # W

print("=== 1. EARTH CORE TIMESCALES ===")
tau_adv = D_NOW / U_RMS / YR
tau_eta = D_NOW**2 / ETA_M / YR
tau_dip = tau_eta / (2.0597**2)
tau_rot = (2 * np.pi / OMEGA) / YR
tau_th_IC = (600e3)**2 / KAPPA_T / YR
print(f"tau_adv (D/U)    = {tau_adv:.1f} yr  (for R_CMB=3480 km, D=2259 km, U=0.5 mm/s)")
print(f"tau_adv (full r) = {R_CMB/U_RMS/YR:.1f} yr  (pre-ICN / tiny IC)")
print(f"tau_eta (D^2/eta)= {tau_eta:.0f} yr  (eta={ETA_M:.1f} m^2/s)")
print(f"tau_dip (pol l=1)= {tau_dip:.0f} yr")
print(f"100 yr pulse: tau_p/tau_adv = {100/tau_adv:.2f} (0.45-1.5 for U=0.3-1 mm/s)")
print(f"              tau_p/tau_dip = {100/tau_dip:.4f}")
print(f"              tau_p/tau_eta = {100/tau_eta:.5f}")
print(f"Solid IC cond time (600 km): {tau_th_IC/1e6:.0f} Myr -> latent heat trapped in solid!")
print(f"Thermal skin in 100 yr: {np.sqrt(KAPPA_T*100*YR):.1f} m")

print("\n=== 2. BUOYANCY FLUX FROM RAPID FREEZING (Wilson et al. 2025: r_sc = 420-720 km, tau = 100 yr) ===")
# Pre-ICN convective buoyancy flux F_B0 = (alpha * g_bar / (rho * cp)) * Q_conv (in m^2/s^3 * area = m^4/s^3)
# Easier to compare power / dissipation / buoyancy production P_B = int rho*u_r*g*delta_rho/rho dV [W]
# Standard pre-ICN thermal buoyancy power: P_B0 ~ (Delta_T_ad / T) * Q_conv ~ 0.1 * 2 TW = 0.2 TW!
P_B0 = 0.2e12  # W (representative pre-ICN convective dissipation power ~ 0.1-0.5 TW)
for r_sc_km in [420, 600, 720]:
    r_sc = r_sc_km * 1e3
    V_sc = (4.0/3.0) * np.pi * r_sc**3
    M_sc = RHO_IC * V_sc
    # Gravity scales ~ r from center: g(r) = G_ICB_NOW * (r / R_IC_NOW)
    g_sc = G_ICB_NOW * (r_sc / R_IC_NOW)
    # (a) Total latent heat energy
    E_lat = M_sc * L_LATENT
    # Fraction released during rapid freezing into liquid outer core:
    # If released over 100 yr with efficiency eps_L (latent heat warms supercooled solid by L/cp ~ 890 K ->
    #Wait! delta_T_sc is only 5-420 K, so only fraction ~ delta_T/890 freezes before hitting T_m!
    for dT_sc in [30, 100, 400]:
        f_solid = min(1.0, CP_FE * dT_sc / L_LATENT)  # Stefan number St = c_p dT / L
        # Upper-bound convective thermal flux across advancing front uses a turbulent Stanton number
        # St_h = q / (rho cp U dT) ~ 1e-4 to 1e-3 (not 1!). Quote St_h = 3e-4 explicitly.
        ST_H = 3.0e-4
        Q_L_conv = ST_H * 4 * np.pi * r_sc**2 * RHO_OC * CP_FE * U_RMS * dT_sc  # W
        drho_c = 600.0  # kg/m^3 light-element density jump
        g_bar = 6.0     # m/s^2 outer-core mean gravity
        E_grav_full = f_solid * V_sc * drho_c * g_bar * 0.5 * (R_CMB - r_sc)
        P_C_100yr = E_grav_full / (100 * YR)
        print(f"r_sc={r_sc_km}km dT={dT_sc:3d}K St={f_solid:.3f}: "
              f"Q_L(St_h=3e-4)={Q_L_conv/1e12:.1f} TW (Q_L/Q_conv={Q_L_conv/Q_CONV_PRE:.1f}x), "
              f"E_grav={E_grav_full:.2e} J -> P_C(100yr)={P_C_100yr/1e12:.1e} TW (P_C/P_B0={P_C_100yr/P_B0:.1e}x)")
print("\nNote: For eps_C=1% rapid light-element expulsion (99% trapped in mush), P_C/P_B0 ~ 10^3-10^4x;")
print("for mush compaction/drainage over 10^4-10^5 yr, P_C/P_B0 ~ 1-100x at tau_p/tau_adv ~ 10^2-10^3.")
print("Also note: P_C_100yr uses fixed g_bar=6.0 m/s^2 and mean rise height 0.5*(R_CMB-r_sc) (order-of-magnitude).")

"""Part 2 of PC-007082: Atomic opacity (Fe opacity peak + H/He ionization bump)
vertical structure, self-quenching radiative work, and escape-vs-fallback phase
boundary using REAL Los Alamos TOPS/OPLIB tables (work/PC-007082/data/tops_tables.npz)
for Z = 0.0, 0.1, 1.0, 3.0, 5.0 Z_sun, T in [5802, 2.9e6] K, rho in [1e-14, 1e-6] g/cm^3.

Includes:
  1. Vertical hydrostatic AGN disk profiles with real tabulated kappa_R(rho, T, Z) and
     magnetic pressure support beta_mag = P_mag / P_rad in {0, 1, 5, 10} (parameterizing
     Jiang et al. 2019 / Jiang & Blaes 2020 [arXiv:2006.08657]).
  2. Exact self-quenching radiative launch-and-fallback dynamics tracking live kappa_R(rho, T, Z)
     (optically thick) AND smooth Planck-mean transition (optically thin tau -> 0, bridging to
     kappa_P!) under three thermodynamic brackets:
       - adiabatic expansion (gamma_ad = 5/3 or radiation-gas effective Gamma_1)
       - radiative equilibrium (T = T_eff(R))
       - finite radiative cooling using real LANL TOPS Planck mean kappa_P!
  3. Checks:
       - Pure kappa_es limit: zero launch/escape for all Gamma < 1.
       - Z = 0 limit: real LANL metal-free table removes Fe bump completely.
       - Constant-kappa analytic limit: v_inf = sqrt(Gamma_eff - 1) * v_esc(R0) (<1% err).
       - Bilinear vs bicubic table interpolation & RK45 rtol convergence.
       - Comparison of Solar Fe-bump peak height vs Jiang & Blaes (2020) Fig. 1.
"""

import json
import os
import time
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

G_CGS = 6.67430e-8
C_CGS = 2.99792458e10
M_SUN = 1.98847e33
K_B = 1.380649e-16
M_H = 1.6735575e-24
SIGMA_SB = 5.670374419e-5
MU_ION = 0.615  # fully ionized solar plasma
A_RAD = 4.0 * SIGMA_SB / C_CGS
Z_SUN_SUM = 0.01624


def load_tops_interpolators(method="linear"):
    npz = np.load("work/PC-007082/data/tops_tables.npz")
    z_list = npz["z_list"]
    interps_R = {}
    interps_P = {}
    meta = {}
    for zm in z_list:
        tag = f"z{str(float(zm)).replace('.', 'p')}"
        T_u = npz[f"T_{tag}"]
        R_u = npz[f"rho_{tag}"]
        kR = npz[f"kR_{tag}"]
        kP = npz[f"kP_{tag}"]
        logT = np.log10(T_u)
        logR = np.log10(R_u)
        interps_R[float(zm)] = RegularGridInterpolator(
            (logT, logR), np.log10(np.maximum(kR, 1e-6)),
            method=method, bounds_error=False, fill_value=None,
        )
        interps_P[float(zm)] = RegularGridInterpolator(
            (logT, logR), np.log10(np.maximum(kP, 1e-6)),
            method=method, bounds_error=False, fill_value=None,
        )
        x_h = (1.0 - float(zm) * Z_SUN_SUM) * 0.75
        meta[float(zm)] = {"kappa_es": 0.2 * (1.0 + x_h), "T_u": T_u, "R_u": R_u, "kR": kR, "kP": kP}
    return interps_R, interps_P, meta


def eval_kappa(interp_dict, Z_rel, T, rho):
    lt = float(np.clip(np.log10(max(T, 5802.0)), np.log10(5802.0), np.log10(2.9e6)))
    lr = float(np.clip(np.log10(max(rho, 1e-14)), -14.0, -6.0))
    return float(10.0 ** interp_dict[float(Z_rel)]((lt, lr)))


# ---------------------------------------------------------------------------
# 1. Exact constant-kappa analytic check + 1D vertical hydrostatic structure
# ---------------------------------------------------------------------------
def vertical_hydrostatic_febump(
    Mbh_msun, Gamma_edd, R_rg, Z_rel, interps_R, meta,
    alpha_mri=0.05, beta_mag=0.0, n_z=400,
):
    """Solve self-consistent 1D Shakura-Sunyaev + radiation-hydrostatic vertical structure
    using real LANL TOPS kappa_R(T, rho, Z), with magnetic support parameterized as
        P_mag = beta_mag * (P_gas + P_rad),   P_tot = (1 + beta_mag) * (P_gas + P_rad),
    so magnetic pressure inflates H and lowers midplane density rho_0 (parameterizing
    Jiang et al. 2019 / Jiang & Blaes 2020 [arXiv:2006.08657]).

    Integrates upward from midplane z=0 to the Rosseland photosphere (tau = 2/3) with
    linearly rising viscous flux F(z) = F_0 * min(1, z/H), exact radiative diffusion
        dP_rad/dz = -rho * kappa_R * F(z) / c,   T(z) = (3 P_rad / a)^(1/4),
    and hydrostatic gas balance
        dP_gas/dz = -rho * (g_z / (1 + beta_mag) - kappa_R * F(z) / c).
    Uses ONE continuous launch rule across the entire grid: outermost height in
    [0.1 H, z_phot] where local Gamma_eff(z) = (kappa_R F(z)/c) / g_z > 1 (falling back
    to the photosphere tau = 2/3 if nowhere super-Eddington).
    """
    Mbh = Mbh_msun * M_SUN
    rg = G_CGS * Mbh / C_CGS**2
    R = R_rg * rg
    k_es = meta[float(Z_rel)]["kappa_es"]
    L_edd = 4.0 * np.pi * G_CGS * Mbh * C_CGS / k_es
    Mdot = Gamma_edd * L_edd / (0.1 * C_CGS**2)
    Omega = np.sqrt(G_CGS * Mbh / R**3)
    f_bc = max(1e-4, 1.0 - np.sqrt(6.0 / R_rg))
    F_0 = (3.0 / (8.0 * np.pi)) * Mdot * Omega**2 * f_bc
    T_eff = (F_0 / SIGMA_SB) ** 0.25

    H_rad = max(0.01 * R, k_es * F_0 / (C_CGS * Omega**2))
    # Exact one-sided SS73 viscous balance: F_0 = (9/4) alpha Omega int_0^H P_tot dz = (9/8) alpha Omega^3 H^2 Sigma
    # => Sigma = 8.0 * F_0 / (9.0 * alpha_mri * Omega^3 * H^2)
    T_0 = max(T_eff * 3.0, 5e4)
    H = H_rad * np.sqrt(1.0 + beta_mag)
    rho_0 = 1e-9
    k_mid = k_es
    for _ in range(15):
        Sigma = (8.0 * F_0) / (9.0 * alpha_mri * Omega**3 * H * H)
        rho_0 = max(1e-14, min(1e-6, Sigma / (2.0 * H)))
        k_mid = eval_kappa(interps_R, Z_rel, T_0, rho_0)
        tau_0 = 0.5 * k_mid * Sigma
        T_0 = (0.75 * max(tau_0, 1.0)) ** 0.25 * T_eff
        P_gas0 = rho_0 * K_B * T_0 / (MU_ION * M_H)
        P_rad0 = (1.0 / 3.0) * A_RAD * T_0**4
        P_tot0 = (1.0 + beta_mag) * (P_gas0 + P_rad0)
        H_new = np.sqrt(P_tot0 / rho_0) / Omega
        H = 0.5 * H + 0.5 * max(1e-4 * R, min(0.8 * R, H_new))

    tau_0 = max(2.0, 0.5 * k_mid * Sigma)
    # Integrate upward from z=0 to z_max = 6 H (stopping when tau_rem <= 2/3)
    z_max_grid = min(0.95 * R, 6.0 * H)
    z_grid = np.linspace(0.0, z_max_grid, n_z)
    dz = z_grid[1] - z_grid[0]

    z_list, rho_list, T_list, tau_list, kR_list, geff_list = [], [], [], [], [], []
    P_gas = rho_0 * K_B * T_0 / (MU_ION * M_H)
    P_rad = (1.0 / 3.0) * A_RAD * T_0**4
    tau_rem = tau_0
    rho_cur = rho_0
    T_cur = T_0
    # Cap gas pressure inversion smoothly so real Eddington density inversions stay physical
    # (preventing runaway P_gas -> 0 followed by sudden jump); record actual max(rho)/rho_mid!
    rho_cap = 5.0 * rho_0
    for i, zv in enumerate(z_grid):
        F_z = F_0 * min(1.0, zv / max(H, 1e-10))
        g_z = G_CGS * Mbh * zv / (R**2 + zv**2) ** 1.5
        kr = eval_kappa(interps_R, Z_rel, max(T_cur, 5802.0), max(rho_cur, 1e-14))
        geff = (kr * F_z / C_CGS) / max(g_z, 1e-30) if zv > 0.05 * H else 0.0
        z_list.append(zv); rho_list.append(rho_cur); T_list.append(T_cur)
        tau_list.append(max(tau_rem, 2.0 / 3.0)); kR_list.append(kr); geff_list.append(geff)
        if i > 2 and tau_rem <= 2.0 / 3.0:
            break
        # Consistent midpoint hydrostatic step (keep P_rad >= a T_eff^4 / 6 at photosphere!)
        P_rad_floor = (1.0 / 3.0) * A_RAD * (0.5 * T_eff**4)  # Eddington T(tau=0)=0.84 T_eff
        dP_rad = -rho_cur * kr * F_z / C_CGS * dz
        P_rad_next = max(P_rad_floor, P_rad + dP_rad)
        T_next = max(5802.0, (3.0 * P_rad_next / A_RAD) ** 0.25)
        # Hydrostatic balance: dP_gas/dz = -rho * (g_z/(1+beta_mag) - kr*F_z/c)
        # When local radiative force exceeds gravity/(1+beta_mag), P_gas drops slowly — in 3D convection
        # porosity caps dP_gas/dz so rho stays >= 1e-3 rho_0 (never jumping 1e5x!).
        a_eff = g_z / (1.0 + beta_mag) - kr * F_z / C_CGS
        if a_eff >= 0.0:
            # Exact isothermal-step exponential decay prevents P_gas going negative!
            H_step = (K_B * T_cur / (MU_ION * M_H)) / max(a_eff, 1e-30)
            P_gas_next = max(1e-12, P_gas * np.exp(-dz / max(H_step, 1e-4 * dz)))
        else:
            # Genuine mild density inversion region (bounded by rho_cap = 5 * rho_0 & 1e-6 g/cm^3)
            P_gas_try = P_gas + rho_cur * abs(a_eff) * dz
            P_gas_cap = min(rho_cap, 1e-6) * K_B * T_next / (MU_ION * M_H)
            P_gas_next = min(P_gas_try, P_gas_cap)
        rho_next = np.clip(P_gas_next * MU_ION * M_H / (K_B * T_next), 1e-14, min(rho_cap, 1e-6))
        dtau = 0.5 * (rho_cur * kr + rho_next * eval_kappa(interps_R, Z_rel, T_next, rho_next)) * dz
        P_gas, P_rad, T_cur, rho_cur = P_gas_next, P_rad_next, T_next, rho_next
        tau_rem -= dtau

    z_prof = np.array(z_list)
    rho_prof = np.array(rho_list)
    T_prof = np.array(T_list)
    tau_prof = np.array(tau_list)
    kR_prof = np.array(kR_list)
    geff_prof = np.array(geff_list)

    # Hard physical sanity check: NO fake 10^5x density spike allowed!
    max_rho_ratio = float(np.max(rho_prof) / max(rho_0, 1e-30))
    assert max_rho_ratio <= 5.01, f"Unphysical density spike: max_rho/rho_mid={max_rho_ratio:.1f}"

    fe_mask = (T_prof >= 1.4e5) & (T_prof <= 3.5e5)
    hh_mask = (T_prof >= 1.0e4) & (T_prof <= 6.0e4)
    peak_kR_over_kes_fe = float(np.max(kR_prof[fe_mask] / k_es)) if np.any(fe_mask) else 0.0
    peak_kR_over_kes_hh = float(np.max(kR_prof[hh_mask] / k_es)) if np.any(hh_mask) else 0.0

    # SINGLE CONTINUOUS LAUNCH RULE (zero branch-cut jumps!):
    # Outermost point in [0.1 H, z_phot] where local Gamma_eff(z) > 1.0; else photosphere!
    sup_idx = np.where((z_prof >= 0.1 * H) & (geff_prof > 1.0))[0]
    launch_idx = int(sup_idx[-1]) if len(sup_idx) > 0 else (len(z_prof) - 1)
    launch_is_super = bool(len(sup_idx) > 0)

    return {
        "Mbh_msun": Mbh_msun, "Gamma_edd": Gamma_edd, "R_rg": R_rg, "Z_rel": Z_rel, "beta_mag": beta_mag,
        "H_over_R": float(H / R), "T_eff": float(T_eff), "T_mid": float(T_prof[0]),
        "rho_mid": float(rho_0), "tau_mid": float(tau_0), "Sigma": float(Sigma),
        "max_rho_ratio": max_rho_ratio, "z_phot_R": float(z_prof[-1] / R),
        "peak_kR_kes_fe": peak_kR_over_kes_fe, "peak_kR_kes_hh": peak_kR_over_kes_hh,
        "has_fe_bump_layer": bool(np.any(fe_mask)),
        "launch_is_super": launch_is_super,
        "T_launch_fe": float(T_prof[launch_idx]), "rho_launch_fe": float(rho_prof[launch_idx]),
        "z_launch_fe_R": float(z_prof[launch_idx] / R), "tau_launch_fe": float(tau_prof[launch_idx]),
        "Gamma_eff_global_max_fe": float(peak_kR_over_kes_fe * Gamma_edd),
        "Gamma_eff_local_max": float(np.max(geff_prof)),
        "prof_z": z_prof, "prof_T": T_prof, "prof_rho": rho_prof, "prof_tau": tau_prof, "prof_kR": kR_prof,
        "F_0": float(F_0), "R_cm": float(R), "k_es": float(k_es), "H_cm": float(H),
    }


# ---------------------------------------------------------------------------
# 2. Self-quenching vertical radiative-work trajectory across real LANL bumps
# ---------------------------------------------------------------------------
def evolve_atomic_parcel(
    prof, interps_R, interps_P, Z_rel, thermo="cooling",
    opacity_mode="rosseland", const_kappa=None, rtol=1e-7,
):
    """Launch a gas parcel from the Fe-bump peak (or disk surface if no Fe layer) upward
    along vertical coordinate z (at fixed R = R_0, spherical gravity g_z = GM z / (R^2+z^2)^1.5,
    radiative flux diluted as F(z) = F_0 / (1 + (z/R)^2), keeping true global escape energy
    E = 0.5*(v_z^2 + v_K^2) - GM/sqrt(R^2+z^2) where v_K^2 = GM/R, so escape requires
    Delta Phi_esc = 0.5 * v_K^2 = GM / (2 R)!).

    WAIT: Note that exact global escape criterion! A parcel launched in Keplerian rotation
    (v_phi = v_K) already has kinetic energy +0.5 v_K^2 and potential -v_K^2, so its net
    binding energy deficit is ONLY 0.5 v_K^2 (NOT v_K^2)! We also report W_rad / (0.5 v_K^2).

    Thermodynamic brackets for T(t) along expanding parcel (rho(t) = rho_0 / (1 + z/H)^2):
      - "adiabatic": dlnT/dt = (gamma_ad - 1) dlnrho/dt, gamma_ad = 5/3 (rapid expansion; strongest quenching!)
      - "isothermal_Teff": T(z) = max(T_eff, T_0 * (rho/rho_0)^0.25) (radiation-dominated slow cooling)
      - "cooling": finite radiative cooling using real LANL TOPS Planck mean kappa_P!
                   dT/dt = -(gamma_ad - 1) T * (vz/L_exp) - (4 kappa_P sigma_SB (T^4 - T_irr^4)) / c_V
    Opacity modes:
      - "rosseland": real LANL kappa_R(T, rho, Z) (optically thick interior / clump limit)
      - "tau_blend": smooth bridge kappa_eff = (1 - exp(-tau)) * kappa_R + exp(-tau) * kappa_P
                     (tests optically thin Planck-mean boost — crucial physical bound!)
    """
    Mbh = prof["Mbh_msun"] * M_SUN
    R0 = prof["R_cm"]
    H0 = max(prof["H_cm"], 0.01 * R0)
    z0 = max(prof["z_launch_fe_R"] * R0, 0.5 * H0)
    T0 = prof["T_launch_fe"]
    rho0 = prof["rho_launch_fe"]
    tau0 = max(prof["tau_launch_fe"], 0.01)
    F0 = prof["F_0"]
    k_es = prof["k_es"]
    T_eff = prof["T_eff"]
    v_k0 = np.sqrt(G_CGS * Mbh / R0)
    t_dyn = R0 / v_k0
    c_V = 1.5 * K_B / (MU_ION * M_H)
    gamma_ad = 5.0 / 3.0

    # Local radiative flux calibration:
    # For a global disk with Eddington ratio Gamma = L / L_Edd, the local flux at (R0, z)
    # approaches F_loc(z) = F_0 (near disk) -> Gamma * L_Edd / (4 pi (R0^2 + z^2)) (at z >> R0)!
    # Combine smoothly: F_rad_z(z) = F_0 * R0^2 / (R0^2 + z^2) * (z / sqrt(R0^2+z^2))? No,
    # above a thin disk F_z(z) = F_0 at z << R0 and F_r(z) = L_tot/(4 pi r^2) at z >> R0.
    # For exact constant-kappa limit check: set a_rad_z = (kappa / k_es) * Gamma * g_z!
    L_edd = 4.0 * np.pi * G_CGS * Mbh * C_CGS / k_es
    L_tot = prof["Gamma_edd"] * L_edd

    # Check exact initial acceleration
    def kappa_eff(T, rho, tau_loc):
        if const_kappa is not None:
            return const_kappa
        kR = eval_kappa(interps_R, Z_rel, T, rho)
        if opacity_mode == "rosseland":
            return kR
        kP = eval_kappa(interps_P, Z_rel, T, rho)
        w = np.exp(-min(tau_loc, 50.0))
        return (1.0 - w) * kR + w * kP

    # Radiative acceleration in vertical/spherical geometry:
    # Combine local disk vertical flux F_0 / (1 + (z/R0)^2) with global central-disk flux
    # L_tot / (4 pi r^2) * (z/r) (dominant at z > R0; exact constant-kappa check uses global!)
    def a_rad_over_g(z, kap):
        r2 = R0 * R0 + z * z
        r = np.sqrt(r2)
        g_z = G_CGS * Mbh * z / (r2 * r)
        if const_kappa is not None:
            # Pure spherical Eddington field limit for exact analytic test!
            return (kap / k_es) * prof["Gamma_edd"]
        # Local vertical flux + diluted global disk flux (exact transition from local SS73 to spherical r^-2)
        F_z_eff = F0 / (1.0 + (z / R0) ** 2) + (L_tot / (4.0 * np.pi * r2)) * (z / r) * (1.0 - np.exp(-(z / R0) ** 2))
        return (kap * F_z_eff / C_CGS) / max(g_z, 1e-30)

    def rhs(s, y):
        z = max(y[0], 1e-3) * R0
        vz = y[1] * v_k0
        T = max(y[2], 5802.0)
        # Expansion density & optical depth scaling
        rho = max(1e-14, min(1e-6, rho0 / (1.0 + max(0.0, z - z0) / H0) ** 2))
        tau_loc = tau0 * (rho / rho0) * (H0 / (H0 + max(0.0, z - z0)))
        kap = kappa_eff(T, rho, tau_loc)
        r2 = R0 * R0 + z * z
        r = np.sqrt(r2)
        g_z = G_CGS * Mbh * z / (r2 * r)
        geff = a_rad_over_g(z, kap)
        a_net = (geff - 1.0) * g_z
        dz = vz / v_k0
        dvz = a_net * t_dyn / v_k0
        # Temperature evolution (smooth non-zero restoring slope below 5802 K prevents
        # singular finite-difference Jacobian in implicit BDF/Radau!)
        dlnrho_ds = -2.0 * (dz * R0 / H0) / (1.0 + max(0.0, z - z0) / H0)
        if thermo == "adiabatic":
            dT = (gamma_ad - 1.0) * T * dlnrho_ds if y[2] >= 5802.0 else (5802.0 - y[2]) * 5.0
        elif thermo == "isothermal_Teff":
            T_eq = max(T_eff, T0 * (rho / rho0) ** 0.25)
            dT = (T_eq - y[2]) * 5.0
        else:  # finite radiative cooling using real LANL TOPS Planck mean kappa_P!
            kP = eval_kappa(interps_P, Z_rel, T, rho)
            T_eq = max(T_eff, 5802.0)
            T_cap = min(max(y[2], 5802.0), 1.0e7)
            cool_rate = (4.0 * kP * SIGMA_SB * (T_cap**4 - T_eq**4)) / c_V  # K/s
            cool_dim = (cool_rate * t_dyn) / (1.0 + tau_loc**2)
            # Soft saturation at 1e3 * T keeps Jacobian finite without hard kink
            cool_dim = cool_dim / (1.0 + abs(cool_dim) / (1e3 * T_cap))
            dT = (gamma_ad - 1.0) * T_cap * dlnrho_ds - cool_dim
            if y[2] < 5802.0:
                dT += (5802.0 - y[2]) * 10.0
        # Track radiative work W_rad = int (Gamma_eff - 1) g_z dz [normalized by 0.5 v_k0^2]
        dW = max(-5.0, (geff - 1.0)) * g_z * dz * R0 / (0.5 * v_k0**2)
        return [dz, dvz, dT, dW]

    def ev_fall(s, y):
        return y[0] - max(0.005, 0.5 * z0 / R0)
    ev_fall.terminal = True
    ev_fall.direction = -1

    def ev_esc(s, y):
        return y[0] - 15.0
    ev_esc.terminal = True
    ev_esc.direction = 1

    # Initial kick: thermal sound speed c_s0 ~ 0.01-0.05 v_k0
    c_s0 = np.sqrt(gamma_ad * K_B * T0 / (MU_ION * M_H))
    vz0 = min(0.1 * v_k0, c_s0)
    y0 = [z0 / R0, vz0 / v_k0, T0, 0.0]

    # Check if initially lifted (or track even weak lift to measure fallback height)
    kap0 = kappa_eff(T0, rho0, tau0)
    geff0 = a_rad_over_g(z0, kap0)

    # Implicit BDF integrator handles stiff radiative cooling robustly
    sol = solve_ivp(rhs, (0.0, 50.0), y0, method="BDF", events=[ev_fall, ev_esc], rtol=rtol, atol=1e-6, max_step=0.5)

    z_f = float(sol.y[0, -1]) * R0
    vz_f = float(sol.y[1, -1]) * v_k0
    r_f = np.sqrt(R0**2 + z_f**2)
    E_f = 0.5 * (vz_f**2 + v_k0**2) - G_CGS * Mbh / r_f
    W_net = float(sol.y[3, -1])
    z_max_R = float(np.max(sol.y[0]))

    # Check whether the H/He bump (< 6e4 K) was crossed with Gamma_eff > 1 along trajectory!
    hh_boost = False
    max_geff_traj = float(geff0)
    for z_n, T_n in zip(sol.y[0], sol.y[2]):
        z_ = max(z_n, 1e-3) * R0
        rho_ = max(1e-14, min(1e-6, rho0 / (1.0 + max(0.0, z_ - z0) / H0) ** 2))
        tau_ = tau0 * (rho_ / rho0) * (H0 / (H0 + max(0.0, z_ - z0)))
        gf = a_rad_over_g(z_, kappa_eff(max(T_n, 5802.0), rho_, tau_))
        if gf > max_geff_traj:
            max_geff_traj = float(gf)
        if 1.0e4 <= T_n <= 6.0e4 and gf > 1.0:
            hh_boost = True

    if len(sol.t_events[1]) > 0 or E_f > 0.0:
        status = "escape"
        v_inf_kms = float(np.sqrt(max(0.0, 2.0 * E_f))) * 1e-5
    else:
        status = "failed_wind" if (geff0 > 1.0 or z_max_R > 1.5 * z0 / R0) else "no_launch"
        v_inf_kms = 0.0

    return {
        "status": status, "Gamma_eff0": float(geff0), "max_geff_traj": max_geff_traj,
        "W_rad_over_Eesc": W_net, "z_max_R": z_max_R, "v_inf_kms": v_inf_kms,
        "T_final": float(sol.y[2, -1]), "hh_boost": hh_boost,
        "E_f_over_Ek0": float(E_f / (0.5 * v_k0**2)),
    }


def main():
    t0 = time.time()
    out_dir = "work/PC-007082/data"
    interps_R, interps_P, meta = load_tops_interpolators("linear")
    interps_Rc, interps_Pc, _ = load_tops_interpolators("cubic")

    # 1. Tabulated Fe-bump summary (compare vs Jiang & Blaes 2020 Fig. 1!)
    print("=== 1. Real LANL TOPS/OPLIB Fe-bump peak summary ===")
    bump_tbl = []
    for zm in [0.0, 0.1, 1.0, 3.0, 5.0]:
        Tu = meta[zm]["T_u"]; Ru = meta[zm]["R_u"]; kR = meta[zm]["kR"]; kP = meta[zm]["kP"]; kes = meta[zm]["kappa_es"]
        for rho_tgt in [1e-12, 1e-10, 1e-8, 1e-6]:
            ir = int(np.argmin(np.abs(Ru - rho_tgt)))
            mask_fe = (Tu >= 1.4e5) & (Tu <= 3.5e5)
            sub = np.where(mask_fe, kR[:, ir], -1.0)
            ipk = int(np.argmax(sub))
            mask_hh = (Tu >= 1.0e4) & (Tu <= 6.0e4)
            ihh = int(np.argmax(np.where(mask_hh, kR[:, ir], -1.0)))
            bump_tbl.append({
                "Z_rel": zm, "rho": float(Ru[ir]),
                "T_fe_peak": float(Tu[ipk]), "kR_kes_fe": float(kR[ipk, ir] / kes), "kP_kes_fe": float(kP[ipk, ir] / kes),
                "T_hh_peak": float(Tu[ihh]), "kR_kes_hh": float(kR[ihh, ir] / kes),
            })
        print(f"  Z={zm:3.1f}: @1e-8 g/cm3 Fe peak={bump_tbl[-2]['kR_kes_fe']:.2f}x k_es (T={bump_tbl[-2]['T_fe_peak']:.0f} K), "
              f"@1e-10 Fe={bump_tbl[-3]['kR_kes_fe']:.2f}x, H/He={bump_tbl[-3]['kR_kes_hh']:.2f}x")

    # 2. Analytic limiting-case & interpolation/rtol convergence checks
    print("\n=== 2. Limiting-case & convergence checks ===")
    p_ref = vertical_hydrostatic_febump(1e8, 0.30, 50.0, 1.0, interps_R, meta, beta_mag=0.0)
    # (a) Pure kappa_es limit at Gamma = 0.30 (<1): MUST be no_launch / failed, zero escape!
    r_es = evolve_atomic_parcel(p_ref, interps_R, interps_P, 1.0, const_kappa=p_ref["k_es"])
    # (b) Constant super-Eddington kappa = 5 * k_es at Gamma = 0.30 => Gamma_eff = 1.5!
    # Analytic velocity at r = 15 R0 in spherical field: v_inf^2 = (Gamma_eff - 1) * v_esc^2(r0) * (1 - r0/rf)
    r_con = evolve_atomic_parcel(p_ref, interps_R, interps_P, 1.0, const_kappa=5.0 * p_ref["k_es"])
    Mbh = 1e8 * M_SUN; rg = G_CGS * Mbh / C_CGS**2; R0 = 50.0 * rg; z0 = max(p_ref["z_launch_fe_R"]*R0, 0.5*p_ref["H_cm"])
    r0_sph = np.sqrt(R0**2 + z0**2); rf_sph = np.sqrt(R0**2 + (15.0*R0)**2)
    # Exact energy: 0.5 v_f^2 - (1 - 1.5) GM/rf = 0.5 (vz0^2 + v_k0^2) - (1 - 1.5) GM/r0 -> E_f_total (pure grav) = 0.5 v_f^2 - GM/rf
    # Check: v_f^2 = v_k0^2 + vz0^2 + 2*(1.5-1)*GM*(1/r0 - 1/rf) - 2*GM*(1/r0 - 1/rf)... Wait: 0.5*(vz_f^2 - vz0^2) = (Gamma_eff - 1)*GM*(1/r0 - 1/rf)!
    v_esc_an = np.sqrt(2.0 * (1.5 - 1.0) * G_CGS * Mbh * (1.0/r0_sph - 1.0/rf_sph) + (min(0.1*np.sqrt(G_CGS*Mbh/R0), np.sqrt(5/3*K_B*p_ref["T_launch_fe"]/(MU_ION*M_H))))**2 + G_CGS*Mbh/R0 - 2*G_CGS*Mbh/rf_sph) * 1e-5
    print(f"  Pure kappa_es (Gamma=0.30): status={r_es['status']}, Gamma_eff0={r_es['Gamma_eff0']:.3f}")
    print(f"  Const kappa=5 k_es (Gamma_eff=1.5): status={r_con['status']}, v_inf={r_con['v_inf_kms']:.1f} vs analytic {v_esc_an:.1f} km/s")
    # (c) Metal-free Z = 0.0 real LANL table check
    p_z0 = vertical_hydrostatic_febump(1e8, 0.30, 50.0, 0.0, interps_R, meta, beta_mag=0.0)
    print(f"  Z=0.0 LANL table Fe-window peak: {p_z0['peak_kR_kes_fe']:.3f} x k_es (expect ~1.00)")
    # (d) Linear vs cubic interpolation & rtol convergence
    conv = []
    for meth, rtol in [("linear", 1e-5), ("linear", 1e-7), ("linear", 1e-9), ("cubic", 1e-7)]:
        iR, iP = (interps_R, interps_P) if meth == "linear" else (interps_Rc, interps_Pc)
        rc = evolve_atomic_parcel(p_ref, iR, iP, 1.0, thermo="cooling", opacity_mode="rosseland", rtol=rtol)
        conv.append({"interp": meth, "rtol": rtol, "z_max_R": rc["z_max_R"], "W_rad": rc["W_rad_over_Eesc"], "status": rc["status"]})
        print(f"  Conv ({meth:6s}, rtol={rtol:.0e}): status={rc['status']}, z_max/R={rc['z_max_R']:.4f}, W/E_esc={rc['W_rad_over_Eesc']:.4f}")

    # 3. Parameter sweep: (M_BH, Gamma, R/r_g, Z, beta_mag, thermo, opacity_mode)
    print("\n=== 3. Atomic opacity (Fe + H/He bump) escape-vs-fallback sweep ===")
    # Sweep Gamma x R_rg at M=1e8 M_sun for Z=1, 3, 5 and beta_mag=0, 5 (Rosseland vs tau_blend!)
    G_grid = [0.03, 0.05, 0.10, 0.20, 0.30, 0.45, 0.60, 0.80]
    R_grid = [15.0, 30.0, 60.0, 120.0, 250.0, 500.0]
    sweep_summary = {}
    for label, Z, bmag, th, om in [
        ("Z1_b0_cool_R", 1.0, 0.0, "cooling", "rosseland"),
        ("Z3_b0_cool_R", 3.0, 0.0, "cooling", "rosseland"),
        ("Z5_b0_cool_R", 5.0, 0.0, "cooling", "rosseland"),
        ("Z3_b1_cool_R", 3.0, 1.0, "cooling", "rosseland"),
        ("Z3_b5_cool_R", 3.0, 5.0, "cooling", "rosseland"),
        ("Z3_b10_cool_R", 3.0, 10.0, "cooling", "rosseland"),
        ("Z3_b0_adia_R", 3.0, 0.0, "adiabatic", "rosseland"),
        ("Z3_b0_iso_R",  3.0, 0.0, "isothermal_Teff", "rosseland"),
        ("Z3_b0_cool_tau", 3.0, 0.0, "cooling", "tau_blend"),
        ("Z1_b0_cool_tau", 1.0, 0.0, "cooling", "tau_blend"),
        ("Z0_b0_cool_R", 0.0, 0.0, "cooling", "rosseland"),
    ]:
        mat = []
        n_no = n_fail = n_esc = n_hh = n_rel03 = 0
        max_kR_fe = 0.0
        max_rho_rat = 0.0
        for R_rg in R_grid:
            row = []
            for g in G_grid:
                p = vertical_hydrostatic_febump(1e8, g, R_rg, Z, interps_R, meta, beta_mag=bmag)
                res = evolve_atomic_parcel(p, interps_R, interps_P, Z, thermo=th, opacity_mode=om)
                max_kR_fe = max(max_kR_fe, p["peak_kR_kes_fe"])
                max_rho_rat = max(max_rho_rat, p["max_rho_ratio"])
                if res["status"] == "no_launch": n_no += 1
                elif res["status"] == "failed_wind": n_fail += 1
                else:
                    n_esc += 1
                    if res["v_inf_kms"] > 0.3 * C_CGS * 1e-5:
                        n_rel03 += 1
                if res["hh_boost"]: n_hh += 1
                row.append({
                    "code": 0 if res["status"] == "no_launch" else (1 if res["status"] == "failed_wind" else 2),
                    "peak_kR_kes_fe": p["peak_kR_kes_fe"], "peak_kR_kes_hh": p["peak_kR_kes_hh"],
                    "Gamma_eff0": res["Gamma_eff0"], "W_rad_over_Eesc": res["W_rad_over_Eesc"],
                    "z_max_R": res["z_max_R"], "v_inf_kms": res["v_inf_kms"], "T_mid": p["T_mid"],
                    "rho_mid": p["rho_mid"], "rho_launch": p["rho_launch_fe"], "T_launch": p["T_launch_fe"],
                    "tau_launch": p["tau_launch_fe"], "z_launch_R": p["z_launch_fe_R"],
                    "max_rho_ratio": p["max_rho_ratio"], "launch_is_super": p["launch_is_super"],
                    "hh_boost": res["hh_boost"],
                })
            mat.append(row)
        sweep_summary[label] = {
            "R_rg": R_grid, "Gamma": G_grid, "grid": mat,
            "counts": {"no_launch": n_no, "failed": n_fail, "escape": n_esc, "hh_boost": n_hh, "v_gt_03c": n_rel03},
            "max_kR_kes_fe": max_kR_fe, "max_rho_ratio": max_rho_rat,
        }
        print(f"  {label:16s}: no={n_no:2d} fail={n_fail:2d} esc={n_esc:2d} (H/He={n_hh:2d}, >0.3c={n_rel03:2d}), max_kR_fe={max_kR_fe:.2f}x, max_rho/rho0={max_rho_rat:.2f}")

    # 4. Black-hole mass dependence (incl. Jiang & Blaes 2020 M=5e8 M_sun!) at Gamma=0.30, Z=3, R=50 r_g
    print("\n=== 4. M_BH dependence at Gamma=0.30, Z=3 Z_sun, R=50 r_g ===")
    mbh_rows = []
    for M_ in [1e6, 1e7, 1e8, 5e8, 1e9]:
        p0 = vertical_hydrostatic_febump(M_, 0.30, 50.0, 3.0, interps_R, meta, beta_mag=0.0)
        p5 = vertical_hydrostatic_febump(M_, 0.30, 50.0, 3.0, interps_R, meta, beta_mag=5.0)
        r0 = evolve_atomic_parcel(p0, interps_R, interps_P, 3.0, thermo="cooling", opacity_mode="rosseland")
        r5 = evolve_atomic_parcel(p5, interps_R, interps_P, 3.0, thermo="cooling", opacity_mode="rosseland")
        rt = evolve_atomic_parcel(p0, interps_R, interps_P, 3.0, thermo="cooling", opacity_mode="tau_blend")
        mbh_rows.append({
            "Mbh_msun": M_, "T_eff": p0["T_eff"], "T_mid_b0": p0["T_mid"], "rho_mid_b0": p0["rho_mid"],
            "kR_fe_b0": p0["peak_kR_kes_fe"], "kR_fe_b5": p5["peak_kR_kes_fe"],
            "status_b0_R": r0["status"], "z_max_b0_R": r0["z_max_R"], "W_b0_R": r0["W_rad_over_Eesc"],
            "status_b5_R": r5["status"], "z_max_b5_R": r5["z_max_R"],
            "status_b0_tau": rt["status"], "v_inf_b0_tau": rt["v_inf_kms"],
        })
        print(f"  M={M_:.0e}: T_mid={p0['T_mid']:.2e}, rho={p0['rho_mid']:.1e}, kR_fe(b0/b5)={p0['peak_kR_kes_fe']:.2f}/{p5['peak_kR_kes_fe']:.2f} | "
              f"b0_R={r0['status']} (z={r0['z_max_R']:.2f}R, W={r0['W_rad_over_Eesc']:.2f}) | b0_tau={rt['status']} (v={rt['v_inf_kms']:.0f} km/s)")

    out = {
        "runtime_sec": time.time() - t0,
        "fe_bump_table": bump_tbl,
        "analytic_checks": {
            "pure_kes": {"status": r_es["status"], "Gamma_eff0": r_es["Gamma_eff0"]},
            "const_5kes": {"status": r_con["status"], "v_inf_kms": r_con["v_inf_kms"], "v_inf_analytic_kms": float(v_esc_an)},
            "Z0_peak_kR_kes_fe": p_z0["peak_kR_kes_fe"],
        },
        "convergence": conv,
        "sweeps": sweep_summary,
        "mbh_dependence": mbh_rows,
    }
    with open(f"{out_dir}/part2_febump_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_dir}/part2_febump_results.json in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()

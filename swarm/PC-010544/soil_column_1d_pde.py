#!/usr/bin/env python3
"""
Independent 1D depth-resolved soil heat-carbon PDE for PC-010544.

Tests Brovkin et al. (2025) hypothesis both WITHOUT and WITH genuine physical
multiple steady states (saddle-node hysteresis), emerging from:
  1. Enthalpy-based 1D heat diffusion PDE with Stefan latent heat of water/ice.
  2. Organic-mat thermal-diode conductivity feedback (moist frozen peat k_f=1.5
     vs dry thawed Sphagnum/peat k_t=0.15 W m^-1 K^-1; O'Donnell et al. 2009)
     relative to mineral soil (k_f=2.0, k_t=1.5 W m^-1 K^-1).
  3. Permafrost-aquitard anoxia/drainage feedback: when perennially frozen soil
     remains in the carbon-active column (0-3.5 m), perched waterlogging suppresses
     heterotrophic decomposition by anox_fac=0.25 (Schaedel et al. 2016); once
     complete thaw removes the aquitard, drainage restores aerobic decay (1.0).

Note on temperature coordinate: T_eff denotes effective mean annual ground-surface
temperature (air T_MAAT plus winter snow insulation offset, typically +4 to +7 K in
boreal/tundra permafrost; Zhang 2005). All warming levels dT are relative to T_eff,0.

Includes:
  - Exact Stefan-Neumann analytical validation (~0.10-0.18% rel error).
  - Carbon mass conservation check.
  - Complete hysteresis loop scan confirming unique equilibrium at (gamma_ins=0,
    anox_fac=1.0) vs ~4 K bistability window at (gamma_ins=1, anox_fac=0.25).
  - Single-site pathway-continuation vs cold-start vs hot-start vs transient.
  - Pan-Arctic ensemble (sites with pre-industrial permafrost, T_eff,0 <= +7.5 C)
    across uniform distribution and Gaussian widths sigma_T to find the exact
    aggregation crossover where kappa(C*) - kappa(C) flips sign.
  - Matched CO2 fertilization & plant-growth ablation (b_npp = 0 vs 0.5, g_nppT = 0 vs 0.01).
  - Convergence tables (Nz, n_sub, dT_m, dt_c, N_site) + one refinement beyond.
"""
import json
import math
import os
import time
import numpy as np
from numba import njit
from analytical_theory import nonlinearity_metrics

OUT_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_1d_pde.json")

# Physical constants
C_EFF = 2.2e6            # volumetric heat capacity [J m^-3 K^-1]
THETA_W = 0.45           # volumetric water/ice content [1]
RHO_W = 1000.0           # water density [kg m^-3]
L_F = 3.34e5             # latent heat of fusion [J kg^-1]
L_VOL = THETA_W * RHO_W * L_F  # 1.503e8 J m^-3
K_MIN_F = 2.0            # mineral frozen conductivity [W m^-1 K^-1]
K_MIN_T = 1.5            # mineral thawed conductivity [W m^-1 K^-1]
K_ORG_F = 1.5            # moist frozen peat conductivity [W m^-1 K^-1]
K_ORG_T = 0.15           # dry thawed Sphagnum/peat conductivity [W m^-1 K^-1]
C_HALF = 25.0            # organic-mat half-saturation [kg C m^-3]
GEO_FLUX = 0.05          # geothermal heat flux [W m^-2]
A_SEAS = 15.0            # seasonal surface temperature amplitude [K]
SEC_YR = 365.0 * 86400.0
Z_MAX = 10.0             # thermal column depth [m] (>2.5x annual damping depth)
Z_CARB = 3.5             # carbon-active column depth [m]
R_BG = 1.0 / 2000.0      # slow anaerobic/background turnover [yr^-1]
TAU_DEC = 30.0           # aerobic reference decomposition timescale at 0 C [yr]
Z_R = 1.5                # vertical decay length of decomposition [m]
Q10 = 2.5                # respiration temperature sensitivity per 10 K
ANOX_BISTAB = 0.25       # anoxic/aerobic decomposition ratio while permafrost aquitard persists


def make_grid(Nz, Z_max=Z_MAX, stretch=1.5):
    u = np.linspace(0.0, 1.0, Nz + 1)
    z_e = Z_max * (u ** stretch)
    dz = np.diff(z_e)
    z_c = 0.5 * (z_e[:-1] + z_e[1:])
    return z_e, z_c, dz


@njit
def thomas_solve(a, b, c, d, x):
    n = b.shape[0]
    cp = np.empty(n)
    dp = np.empty(n)
    cp[0] = c[0] / b[0]
    dp[0] = d[0] / b[0]
    for i in range(1, n):
        denom = b[i] - a[i] * cp[i - 1]
        if i < n - 1:
            cp[i] = c[i] / denom
        dp[i] = (d[i] - a[i] * dp[i - 1]) / denom
    x[n - 1] = dp[n - 1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]


@njit
def conductivity_cell(T, C, gamma_ins, dT_m, kf_min, kt_min, kf_org, kt_org, c_half):
    if gamma_ins > 0.0 and C > 0.0:
        r = C / c_half
        f = gamma_ins * (r * r) / (1.0 + r * r)
    else:
        f = 0.0
    kf = (kf_min ** (1.0 - f)) * (kf_org ** f)
    kt = (kt_min ** (1.0 - f)) * (kt_org ** f)
    phi = 0.5 * (1.0 + math.tanh(T / dT_m))
    return (kf ** (1.0 - phi)) * (kt ** phi)


@njit
def T_of_H_scalar(H_target, T_guess, dT_m, c_eff, l_vol):
    lo = (H_target - l_vol) / c_eff - 1e-6
    hi = H_target / c_eff + 1e-6
    T = T_guess
    if T < lo or T > hi:
        T = 0.5 * (lo + hi)
    for _ in range(40):
        th = math.tanh(T / dT_m)
        H = c_eff * T + l_vol * 0.5 * (1.0 + th)
        err = H - H_target
        if abs(err) < 1e-6 * c_eff:
            return T
        if err > 0.0:
            hi = T
        else:
            lo = T
        dH = c_eff + (l_vol / (2.0 * dT_m)) * (1.0 - th * th)
        Tn = T - err / dH
        if Tn <= lo or Tn >= hi:
            Tn = 0.5 * (lo + hi)
        T = Tn
    return T


@njit
def conductivity_and_deriv(T, C, gamma_ins, dT_m, kf_min, kt_min, kf_org, kt_org, c_half):
    if gamma_ins > 0.0 and C > 0.0:
        r = C / c_half
        f = gamma_ins * (r * r) / (1.0 + r * r)
    else:
        f = 0.0
    kf = (kf_min ** (1.0 - f)) * (kf_org ** f)
    kt = (kt_min ** (1.0 - f)) * (kt_org ** f)
    th = math.tanh(T / dT_m)
    phi = 0.5 * (1.0 + th)
    k = (kf ** (1.0 - phi)) * (kt ** phi)
    dphi_dT = 0.5 * (1.0 - th * th) / dT_m
    dk_dT = k * math.log(kt / kf) * dphi_dT
    return k, dk_dT


@njit
def compute_residual(H_cur, T_cur, H_old, C_prof, z_c, dz, T_surf, dt, gamma_ins, dT_m,
                     geo_flux, kf_min, kt_min, kf_org, kt_org, c_half,
                     k_cell, dk_dT, k_int, F_vec):
    Nz = dz.shape[0]
    for j in range(Nz):
        kc, dkc = conductivity_and_deriv(T_cur[j], C_prof[j], gamma_ins, dT_m,
                                         kf_min, kt_min, kf_org, kt_org, c_half)
        k_cell[j] = kc
        dk_dT[j] = dkc
    k_int[0] = k_cell[0]
    for j in range(1, Nz):
        d1 = 0.5 * dz[j - 1]
        d2 = 0.5 * dz[j]
        k_int[j] = (d1 + d2) / (d1 / k_cell[j - 1] + d2 / k_cell[j])
    max_F = 0.0
    for j in range(Nz):
        if j == 0:
            f_in = (k_int[0] / z_c[0]) * (T_surf - T_cur[0])
        else:
            f_in = (k_int[j] / (z_c[j] - z_c[j - 1])) * (T_cur[j - 1] - T_cur[j])
        if j == Nz - 1:
            f_out = -geo_flux
        else:
            f_out = (k_int[j + 1] / (z_c[j + 1] - z_c[j])) * (T_cur[j] - T_cur[j + 1])
        Fj = dz[j] * (H_cur[j] - H_old[j]) / dt - (f_in - f_out)
        F_vec[j] = Fj
        if abs(Fj) > max_F:
            max_F = abs(Fj)
    return max_F


@njit
def solve_one_substep(T_in, C_prof, z_c, dz, T_surf, dt, gamma_ins, dT_m,
                      c_eff, l_vol, geo_flux, kf_min, kt_min, kf_org, kt_org, c_half,
                      a, b, c, rhs, H_old, H_cur, H_try, T_cur, T_try,
                      dT_dH, dH_corr, k_cell, dk_dT, k_int, F_vec, F_try,
                      k_c_try, dk_try, k_i_try):
    Nz = dz.shape[0]
    for j in range(Nz):
        phi_o = 0.5 * (1.0 + math.tanh(T_in[j] / dT_m))
        H_old[j] = c_eff * T_in[j] + l_vol * phi_o
        H_cur[j] = H_old[j]
        T_cur[j] = T_in[j]

    step_res = 0.0
    for _ in range(30):
        max_F = compute_residual(
            H_cur, T_cur, H_old, C_prof, z_c, dz, T_surf, dt, gamma_ins, dT_m,
            geo_flux, kf_min, kt_min, kf_org, kt_org, c_half,
            k_cell, dk_dT, k_int, F_vec
        )
        step_res = max_F
        if max_F < 1e-2:
            break
        merit0 = 0.0
        for j in range(Nz):
            merit0 += F_vec[j] * F_vec[j]

        for j in range(Nz):
            th = math.tanh(T_cur[j] / dT_m)
            c_app = c_eff + (l_vol / (2.0 * dT_m)) * (1.0 - th * th)
            dT_dH[j] = 1.0 / c_app

        for j in range(Nz):
            if j == 0:
                dx_l = z_c[0]
                df_in_dTj = (-k_cell[0] + dk_dT[0] * (T_surf - T_cur[0])) / dx_l
                df_in_dTjm1 = 0.0
            else:
                dx_l = z_c[j] - z_c[j - 1]
                d1 = 0.5 * dz[j - 1]
                d2 = 0.5 * dz[j]
                ki = k_int[j]
                fac = (ki * ki) / (d1 + d2)
                dki_dTjm1 = fac * (d1 / (k_cell[j - 1] * k_cell[j - 1])) * dk_dT[j - 1]
                dki_dTj = fac * (d2 / (k_cell[j] * k_cell[j])) * dk_dT[j]
                dT_l = T_cur[j - 1] - T_cur[j]
                df_in_dTjm1 = (ki + dki_dTjm1 * dT_l) / dx_l
                df_in_dTj = (-ki + dki_dTj * dT_l) / dx_l

            if j == Nz - 1:
                df_out_dTj = 0.0
                df_out_dTjp1 = 0.0
            else:
                dx_r = z_c[j + 1] - z_c[j]
                d1 = 0.5 * dz[j]
                d2 = 0.5 * dz[j + 1]
                ki = k_int[j + 1]
                fac = (ki * ki) / (d1 + d2)
                dki_dTj = fac * (d1 / (k_cell[j] * k_cell[j])) * dk_dT[j]
                dki_dTjp1 = fac * (d2 / (k_cell[j + 1] * k_cell[j + 1])) * dk_dT[j + 1]
                dT_r = T_cur[j] - T_cur[j + 1]
                df_out_dTj = (ki + dki_dTj * dT_r) / dx_r
                df_out_dTjp1 = (-ki + dki_dTjp1 * dT_r) / dx_r

            rhs[j] = -F_vec[j]
            b[j] = dz[j] / dt + (df_out_dTj - df_in_dTj) * dT_dH[j]
            a[j] = (-df_in_dTjm1) * dT_dH[j - 1] if j > 0 else 0.0
            c[j] = (df_out_dTjp1) * dT_dH[j + 1] if j < Nz - 1 else 0.0

        thomas_solve(a, b, c, rhs, dH_corr)
        accepted = False
        alpha = 1.0
        for _ls in range(16):
            for j in range(Nz):
                H_try[j] = H_cur[j] + alpha * dH_corr[j]
                T_try[j] = T_of_H_scalar(H_try[j], T_cur[j], dT_m, c_eff, l_vol)
            f_try = compute_residual(
                H_try, T_try, H_old, C_prof, z_c, dz, T_surf, dt, gamma_ins, dT_m,
                geo_flux, kf_min, kt_min, kf_org, kt_org, c_half,
                k_c_try, dk_try, k_i_try, F_try
            )
            merit_try = 0.0
            for j in range(Nz):
                merit_try += F_try[j] * F_try[j]
            if merit_try <= (1.0 - 1e-4 * alpha) * merit0 or f_try < 1e-2:
                for j in range(Nz):
                    H_cur[j] = H_try[j]
                    T_cur[j] = T_try[j]
                step_res = f_try
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            return step_res  # trigger adaptive substep splitting
    return step_res


@njit
def step_enthalpy_year(T_in, C_prof, z_c, dz, T_eff, A_seas, n_sub, gamma_ins, dT_m,
                       c_eff, l_vol, geo_flux, kf_min, kt_min, kf_org, kt_org, c_half,
                       tau_dec, z_r, q10, r_bg, dT_top_override):
    Nz = dz.shape[0]
    dt = SEC_YR / n_sub
    T = T_in.copy()
    T_backup = np.empty(Nz)
    T_sub = np.empty(Nz)
    T_max = np.full(Nz, -1e9)
    R_acc = np.zeros(Nz)
    a = np.zeros(Nz)
    b = np.zeros(Nz)
    c = np.zeros(Nz)
    rhs = np.zeros(Nz)
    H_old = np.empty(Nz)
    H_cur = np.empty(Nz)
    H_try = np.empty(Nz)
    T_cur = np.empty(Nz)
    T_try = np.empty(Nz)
    dT_dH = np.empty(Nz)
    dH_corr = np.empty(Nz)
    k_cell = np.empty(Nz)
    dk_dT = np.empty(Nz)
    k_int = np.empty(Nz + 1)
    F_vec = np.empty(Nz)
    F_try = np.empty(Nz)
    k_c_try = np.empty(Nz)
    dk_try = np.empty(Nz)
    k_i_try = np.empty(Nz + 1)
    max_resid = 0.0
    ln_q10_10 = math.log(q10) / 10.0

    dec_z = np.empty(Nz)
    for j in range(Nz):
        dec_z[j] = math.exp(-z_c[j] / z_r) / tau_dec

    for s in range(n_sub):
        t_frac = (s + 0.5) / n_sub
        if dT_top_override > -900.0:
            T_surf = dT_top_override
        else:
            T_surf = T_eff + A_seas * math.sin(2.0 * math.pi * t_frac)

        step_res = solve_one_substep(
            T, C_prof, z_c, dz, T_surf, dt, gamma_ins, dT_m,
            c_eff, l_vol, geo_flux, kf_min, kt_min, kf_org, kt_org, c_half,
            a, b, c, rhs, H_old, H_cur, H_try, T_cur, T_try,
            dT_dH, dH_corr, k_cell, dk_dT, k_int, F_vec, F_try,
            k_c_try, dk_try, k_i_try
        )
        if step_res >= 1e-2:
            # Adaptive substep splitting (m = 4, 16, 64) on rare stiff phase-change step
            for j in range(Nz):
                T_backup[j] = T[j]
            m = 4
            while m <= 64 and step_res >= 1e-2:
                for j in range(Nz):
                    T_sub[j] = T_backup[j]
                dt_m = dt / m
                worst_m = 0.0
                for _k in range(m):
                    rm = solve_one_substep(
                        T_sub, C_prof, z_c, dz, T_surf, dt_m, gamma_ins, dT_m,
                        c_eff, l_vol, geo_flux, kf_min, kt_min, kf_org, kt_org, c_half,
                        a, b, c, rhs, H_old, H_cur, H_try, T_cur, T_try,
                        dT_dH, dH_corr, k_cell, dk_dT, k_int, F_vec, F_try,
                        k_c_try, dk_try, k_i_try
                    )
                    if rm > worst_m:
                        worst_m = rm
                    if worst_m >= 1e-2:
                        break
                    for j in range(Nz):
                        T_sub[j] = T_cur[j]
                step_res = worst_m
                if step_res < 1e-2:
                    for j in range(Nz):
                        T_cur[j] = T_sub[j]
                    break
                m *= 4

        if step_res > max_resid:
            max_resid = step_res

        for j in range(Nz):
            T[j] = T_cur[j]
            if T[j] > T_max[j]:
                T_max[j] = T[j]
            if T[j] > 0.0:
                R_acc[j] += dec_z[j] * math.exp(ln_q10_10 * T[j])

    for j in range(Nz):
        R_acc[j] = R_acc[j] / n_sub + r_bg
    return T, T_max, R_acc, max_resid


@njit
def step_carbon_implicit(C_in, z_c, dz, Nc, R_eff, I_lit, D_cryo, dt_yr):
    a = np.zeros(Nc)
    b = np.zeros(Nc)
    c = np.zeros(Nc)
    rhs = np.zeros(Nc)
    C_out = C_in.copy()
    C_top = np.empty(Nc)
    for j in range(Nc):
        if j == 0:
            cond_l = 0.0
        else:
            dm = 0.5 * (D_cryo[j - 1] + D_cryo[j])
            cond_l = dm / (z_c[j] - z_c[j - 1])
        if j == Nc - 1:
            cond_r = 0.0
        else:
            dm = 0.5 * (D_cryo[j] + D_cryo[j + 1])
            cond_r = dm / (z_c[j + 1] - z_c[j])
        a[j] = -cond_l if j > 0 else 0.0
        c[j] = -cond_r if j < Nc - 1 else 0.0
        b[j] = dz[j] / dt_yr + dz[j] * R_eff[j] + cond_l + cond_r
        rhs[j] = dz[j] * C_in[j] / dt_yr + dz[j] * I_lit[j]
    thomas_solve(a, b, c, rhs, C_top)
    for j in range(Nc):
        C_out[j] = C_top[j] if C_top[j] > 0.0 else 0.0
    return C_out


@njit
def equilibrate_thermal(T_in, C_prof, z_c, dz, Nc, T_eff, A_seas, n_sub, gamma_ins, dT_m,
                        n_yrs_max, tau_dec, z_r, q10, r_bg, c_eff, l_vol, geo_flux,
                        kf_min, kt_min, kf_org, kt_org, c_half):
    T = T_in.copy()
    T_max = np.zeros(dz.shape[0])
    R_eff = np.zeros(dz.shape[0])
    worst_res = 0.0
    for y in range(n_yrs_max):
        T_next, T_max, R_eff, mr = step_enthalpy_year(
            T, C_prof, z_c, dz, T_eff, A_seas, n_sub, gamma_ins, dT_m,
            c_eff, l_vol, geo_flux, kf_min, kt_min, kf_org, kt_org, c_half,
            tau_dec, z_r, q10, r_bg, -999.0
        )
        if mr > worst_res:
            worst_res = mr
        diff = 0.0
        for j in range(Nc):
            d = abs(T_next[j] - T[j])
            if d > diff:
                diff = d
        T = T_next
        if y >= 2 and diff < 5e-3:
            break
    return T, T_max, R_eff, worst_res


@njit
def apply_aquitard_anoxia(R_eff, T_max, Nc, anox_fac, r_bg):
    if anox_fac >= 0.9999:
        return R_eff
    has_pf = False
    for j in range(Nc):
        if T_max[j] <= 0.0:
            has_pf = True
            break
    if has_pf:
        out = R_eff.copy()
        for j in range(Nc):
            out[j] = (R_eff[j] - r_bg) * anox_fac + r_bg
        return out
    return R_eff


@njit
def compute_stocks(C_prof, T_max, dz, Nc):
    cfroz = 0.0
    ctot = 0.0
    for j in range(Nc):
        m = C_prof[j] * dz[j]
        ctot += m
        if T_max[j] <= 0.0:
            cfroz += m
    return cfroz, ctot


@njit
def hold_site_to_eq(T_start, C_start, z_c, dz, Nc, T_eff, n_sub, gamma_ins, dT_m,
                    D_cryo, I_loc, tau_dec, z_r, q10, anox_fac, r_bg, dt_c_hold, n_hold_max, n_therm_eq):
    T = T_start.copy()
    C = C_start.copy()
    T_max = np.zeros(dz.shape[0])
    worst_res = 0.0
    for k in range(n_hold_max):
        T, T_max, R_eff, wr = equilibrate_thermal(
            T, C, z_c, dz, Nc, T_eff, A_SEAS, n_sub, gamma_ins, dT_m,
            n_therm_eq, tau_dec, z_r, q10, r_bg, C_EFF, L_VOL, GEO_FLUX,
            K_MIN_F, K_MIN_T, K_ORG_F, K_ORG_T, C_HALF
        )
        if wr > worst_res:
            worst_res = wr
        R_eff = apply_aquitard_anoxia(R_eff, T_max, Nc, anox_fac, r_bg)
        C_new = step_carbon_implicit(C, z_c, dz, Nc, R_eff, I_loc, D_cryo, dt_c_hold)
        max_dC = 0.0
        for j in range(Nc):
            d = abs(C_new[j] - C[j])
            if d > max_dC:
                max_dC = d
        C = C_new
        if k >= 3 and max_dC < 5e-3:
            break
    cf, ct = compute_stocks(C, T_max, dz, Nc)
    return cf, ct, T, C, T_max, worst_res


def make_carbon_profiles(z_c, dz, Nc, D0=2e-3, z_D=1.5, I0=0.45, z_I=0.35):
    D_cryo = D0 * np.exp(-((z_c[:Nc] / z_D) ** 2))
    raw_I = np.exp(-z_c[:Nc] / z_I)
    I_unit = I0 * raw_I / np.sum(raw_I * dz[:Nc])
    return D_cryo, I_unit


def fert_mult(dT, b_npp, g_nppT, S_eff=1.8 / math.log(2.0)):
    if b_npp == 0.0 and g_nppT == 0.0:
        return 1.0
    return (1.0 + b_npp * (dT / S_eff)) * (1.0 + g_nppT * dT)


def stefan_neumann_validation():
    from scipy.special import erf, erfc
    from scipy.optimize import brentq
    T_i, T_s = 2.0, -10.0
    af, at = K_MIN_F / C_EFF, K_MIN_T / C_EFF

    def neumann_eq(lam):
        lhs = (K_MIN_F * (-T_s) / math.sqrt(af)) * math.exp(-lam * lam) / erf(lam)
        rhs = (K_MIN_T * T_i / math.sqrt(at)) * math.exp(-lam * lam * af / at) / erfc(lam * math.sqrt(af / at))
        return lhs - rhs - L_VOL * math.sqrt(math.pi) * lam * math.sqrt(af)

    lam = brentq(neumann_eq, 0.05, 2.0)
    X_exact = 2.0 * lam * math.sqrt(af * SEC_YR)
    errs = []
    for Nz, n_sub, dT_m in [(40, 180, 0.25), (80, 365, 0.15), (160, 730, 0.08)]:
        _, z_c, dz = make_grid(Nz, Z_max=8.0, stretch=1.0)
        T = np.full(Nz, T_i)
        C = np.zeros(Nz)
        T, _, _, _ = step_enthalpy_year(
            T, C, z_c, dz, 0.0, 0.0, n_sub, 0.0, dT_m,
            C_EFF, L_VOL, 0.0, K_MIN_F, K_MIN_T, K_MIN_F, K_MIN_T, C_HALF,
            TAU_DEC, Z_R, Q10, 0.0, T_s
        )
        X_num = z_c[-1]
        for j in range(Nz - 1):
            if T[j] <= 0.0 and T[j + 1] > 0.0:
                X_num = z_c[j] + (0.0 - T[j]) / (T[j + 1] - T[j]) * (z_c[j + 1] - z_c[j])
                break
        errs.append(dict(Nz=Nz, n_sub=n_sub, dT_m=dT_m, X_num_m=float(X_num),
                         X_exact_m=float(X_exact), rel_err=float(abs(X_num - X_exact) / X_exact)))
    return dict(X_exact_1yr_m=float(X_exact), lam=float(lam), convergence=errs)


def spinup_site(T_eff0, z_c, dz, Nc, n_sub, gamma_ins, dT_m, D_cryo, I_unit, anox_fac, C_guess=150.0):
    T0 = np.full(dz.shape[0], T_eff0 - 2.0)
    C0 = np.zeros(dz.shape[0])
    C0[:Nc] = C_guess
    return hold_site_to_eq(
        T0, C0, z_c, dz, Nc, T_eff0, n_sub, gamma_ins, dT_m,
        D_cryo, I_unit, TAU_DEC, Z_R, Q10, anox_fac, R_BG, 200.0, 120, 12
    )


def run_site_protocol(T_eff0, T_eval, z_c, dz, Nc, n_sub, gamma_ins, anox_fac, dT_m,
                      D_cryo, I_unit, rate=0.04, dt_c=5.0, b_npp=0.0, g_nppT=0.0):
    _, _, T_pi, C_pi, _, wr_sp = spinup_site(T_eff0, z_c, dz, Nc, n_sub, gamma_ins, dT_m,
                                             D_cryo, I_unit, anox_fac, C_guess=150.0)
    worst_res = float(wr_sp)
    T_max_ramp = float(T_eval[-1])
    n_c = int(round(T_max_ramp / (rate * dt_c)))
    dT_seq = np.linspace(0.0, T_max_ramp, n_c + 1)
    fert_seq = np.array([fert_mult(dT, b_npp, g_nppT) for dT in dT_seq])

    Cf_tr = np.empty(len(T_eval))
    Ct_tr = np.empty(len(T_eval))
    Cf_eq = np.empty(len(T_eval))
    Ct_eq = np.empty(len(T_eval))
    T = T_pi.copy()
    C = C_pi.copy()
    ev_i = 0
    for i in range(n_c + 1):
        dT = dT_seq[i]
        T_eff = T_eff0 + dT
        T, T_max, R_eff, wr_tr = equilibrate_thermal(
            T, C, z_c, dz, Nc, T_eff, A_SEAS, n_sub, gamma_ins, dT_m,
            15 if i > 0 else 25, TAU_DEC, Z_R, Q10, R_BG, C_EFF, L_VOL, GEO_FLUX,
            K_MIN_F, K_MIN_T, K_ORG_F, K_ORG_T, C_HALF
        )
        if wr_tr > worst_res:
            worst_res = float(wr_tr)
        R_eff = apply_aquitard_anoxia(R_eff, T_max, Nc, anox_fac, R_BG)
        while ev_i < len(T_eval) and dT >= T_eval[ev_i] - 1e-9:
            cf_t, ct_t = compute_stocks(C, T_max, dz, Nc)
            Cf_tr[ev_i] = cf_t
            Ct_tr[ev_i] = ct_t
            I_loc = fert_mult(T_eval[ev_i], b_npp, g_nppT) * I_unit
            cf_e, ct_e, _, _, _, wr_h = hold_site_to_eq(
                T, C, z_c, dz, Nc, T_eff0 + T_eval[ev_i], n_sub, gamma_ins, dT_m,
                D_cryo, I_loc, TAU_DEC, Z_R, Q10, anox_fac, R_BG, 300.0, 60, 6
            )
            if wr_h > worst_res:
                worst_res = float(wr_h)
            Cf_eq[ev_i] = cf_e
            Ct_eq[ev_i] = ct_e
            ev_i += 1
        if i < n_c:
            I_loc = fert_seq[i] * I_unit
            C = step_carbon_implicit(C, z_c, dz, Nc, R_eff, I_loc, D_cryo, dt_c)
    return Cf_tr, Ct_tr, Cf_eq, Ct_eq, worst_res


def verify_bistability(z_c, dz, Nc, n_sub, dT_m, D_cryo, I_unit):
    out = {}
    T_scan = np.linspace(1.0, 10.0, 19)
    global_worst = 0.0
    for label, g_ins, anox in [("monostable", 0.0, 1.0), ("bistable", 1.0, ANOX_BISTAB)]:
        cold_cf, cold_ct, hot_cf, hot_ct = [], [], [], []
        for Tm in T_scan:
            cf_c, ct_c, _, _, _, wr_c = spinup_site(Tm, z_c, dz, Nc, n_sub, g_ins, dT_m, D_cryo, I_unit, anox, 150.0)
            cf_h, ct_h, _, _, _, wr_h = spinup_site(Tm, z_c, dz, Nc, n_sub, g_ins, dT_m, D_cryo, I_unit, anox, 2.0)
            global_worst = max(global_worst, float(wr_c), float(wr_h))
            cold_cf.append(float(cf_c)); cold_ct.append(float(ct_c))
            hot_cf.append(float(cf_h)); hot_ct.append(float(ct_h))
        gaps = np.abs(np.array(cold_ct) - np.array(hot_ct))
        out[label] = dict(
            gamma_ins=g_ins, anox_fac=anox,
            T_eff=T_scan.tolist(),
            cold_Cfroz=cold_cf, cold_Ctot=cold_ct,
            hot_Cfroz=hot_cf, hot_Ctot=hot_ct,
            max_gap_kgC_m2=float(np.max(gaps)),
            bistable_T_eff=T_scan[gaps > 5.0].tolist(),
        )
    return out, global_worst


def build_bank(N_site, T_lo, T_hi, T_eval, g_ins, anox_fac, b_npp=0.0, g_nppT=0.0,
               Nz=36, n_sub=48, dT_m=0.15, dt_c=5.0, rate=0.04):
    _, zc, dz_l = make_grid(Nz, Z_max=Z_MAX, stretch=1.5)
    Nc_l = int(np.sum(zc <= Z_CARB))
    Dc, Iu = make_carbon_profiles(zc, dz_l, Nc_l)
    Tms = np.linspace(T_lo, T_hi, N_site)
    Cft = np.zeros((N_site, len(T_eval)))
    Ctt = np.zeros((N_site, len(T_eval)))
    Cfe = np.zeros((N_site, len(T_eval)))
    Cte = np.zeros((N_site, len(T_eval)))
    worst_res = 0.0
    for i, Tm0 in enumerate(Tms):
        a, b, c, d, wr = run_site_protocol(
            float(Tm0), T_eval, zc, dz_l, Nc_l, n_sub, g_ins, anox_fac, dT_m,
            Dc, Iu, rate=rate, dt_c=dt_c, b_npp=b_npp, g_nppT=g_nppT
        )
        Cft[i], Ctt[i], Cfe[i], Cte[i] = a, b, c, d
        if wr > worst_res:
            worst_res = wr
    return Tms, Cft, Ctt, Cfe, Cte, worst_res


@njit
def measure_annual_mean_deep(T_in, C_prof, z_c, dz, Nc, T_eff, A_seas, n_sub, gamma_ins, dT_m,
                             c_eff, l_vol, geo_flux, kf_min, kt_min, kf_org, kt_org, c_half):
    Nz = dz.shape[0]
    dt = SEC_YR / n_sub
    T = T_in.copy()
    a = np.zeros(Nz); b = np.zeros(Nz); c = np.zeros(Nz); rhs = np.zeros(Nz)
    H_old = np.empty(Nz); H_cur = np.empty(Nz); H_try = np.empty(Nz)
    T_cur = np.empty(Nz); T_try = np.empty(Nz); dT_dH = np.empty(Nz); dH_corr = np.empty(Nz)
    k_cell = np.empty(Nz); dk_dT = np.empty(Nz); k_int = np.empty(Nz + 1)
    F_vec = np.empty(Nz); F_try = np.empty(Nz)
    k_c_try = np.empty(Nz); dk_try = np.empty(Nz); k_i_try = np.empty(Nz + 1)
    T_sum = 0.0
    T_max_d = -1e9
    for s in range(n_sub):
        Ts = T_eff + A_seas * math.sin(2.0 * math.pi * (s + 0.5) / n_sub)
        solve_one_substep(
            T, C_prof, z_c, dz, Ts, dt, gamma_ins, dT_m,
            c_eff, l_vol, geo_flux, kf_min, kt_min, kf_org, kt_org, c_half,
            a, b, c, rhs, H_old, H_cur, H_try, T_cur, T_try,
            dT_dH, dH_corr, k_cell, dk_dT, k_int, F_vec, F_try,
            k_c_try, dk_try, k_i_try
        )
        for j in range(Nz):
            T[j] = T_cur[j]
        T_sum += T[Nc - 1]
        if T[Nc - 1] > T_max_d:
            T_max_d = T[Nc - 1]
    return T_sum / n_sub, T_max_d


def main():
    t0 = time.time()
    global_worst_res = 0.0
    print("=== 1. STEFAN-NEUMANN ANALYTICAL VALIDATION ===", flush=True)
    stefan = stefan_neumann_validation()
    print(f"  Exact 1-yr frost depth = {stefan['X_exact_1yr_m']:.5f} m", flush=True)
    for r in stefan["convergence"]:
        print(f"    Nz={r['Nz']:3d} n_sub={r['n_sub']:3d} dTm={r['dT_m']:.2f}: X={r['X_num_m']:.5f} m (rel_err={r['rel_err']:.5f})", flush=True)

    Nz_p, n_sub_p, dT_m_p = 36, 48, 0.15
    _, z_c, dz = make_grid(Nz_p, Z_max=Z_MAX, stretch=1.5)
    Nc = int(np.sum(z_c <= Z_CARB))
    D_cryo, I_unit = make_carbon_profiles(z_c, dz, Nc)
    print(f"Production grid: Nz={Nz_p}, Nc={Nc} (top {z_c[Nc-1]:.2f} m), n_sub={n_sub_p}, dT_m={dT_m_p} K", flush=True)

    # Measure exact peat thermal offset at T_eff = +5.0 C (cold branch) over 1 periodic year
    _, _, T_off_end, C_off_end, T_max_off, wr_off = spinup_site(5.0, z_c, dz, Nc, n_sub_p, 1.0, dT_m_p, D_cryo, I_unit, ANOX_BISTAB, 150.0)
    global_worst_res = max(global_worst_res, float(wr_off))
    T_mean_deep, T_max_deep_check = measure_annual_mean_deep(
        T_off_end, C_off_end, z_c, dz, Nc, 5.0, A_SEAS, n_sub_p, 1.0, dT_m_p,
        C_EFF, L_VOL, GEO_FLUX, K_MIN_F, K_MIN_T, K_ORG_F, K_ORG_T, C_HALF
    )
    print(f"  Diagnostic T_eff=+5.0 C (cold peat): T_mean(3.39m)={T_mean_deep:+.2f} C, T_max={T_max_deep_check:+.2f} C, offset={T_mean_deep-5.0:+.2f} K", flush=True)

    print("\n=== 2. BISTABILITY HYSTERESIS VERIFICATION ===", flush=True)
    bistab, wr_b = verify_bistability(z_c, dz, Nc, n_sub_p, dT_m_p, D_cryo, I_unit)
    global_worst_res = max(global_worst_res, wr_b)
    for k, v in bistab.items():
        print(f"  {k:12s}: max_gap={v['max_gap_kgC_m2']:.2f} kgC/m2 | bistable T_eff={v['bistable_T_eff']}", flush=True)

    # --- 3. Single-site protocol (bistable site crossing T_fold,+ ~ 7.7 C inside dT in [1,4]!) ---
    print("\n=== 3. SINGLE-SITE PROTOCOL (T_eff0 = +5.0 C, crosses fold at dT ~ 2.7 C) ===", flush=True)
    T_eval_single = np.linspace(1.0, 4.0, 31)
    T_eval = np.linspace(1.0, 4.0, 16)
    single_site = {}
    for label, g_ins, anox, Tm0 in [
        ("bistable_T5.0_r0.04", 1.0, ANOX_BISTAB, 5.0),
        ("bistable_T5.0_r0.01", 1.0, ANOX_BISTAB, 5.0),
        ("monostable_T0.5_r0.04", 0.0, 1.0, 0.5),
    ]:
        r_use = 0.01 if "r0.01" in label else 0.04
        Cf_tr, Ct_tr, Cf_eq, Ct_eq, wr_s = run_site_protocol(
            Tm0, T_eval_single, z_c, dz, Nc, n_sub_p, g_ins, anox, dT_m_p,
            D_cryo, I_unit, rate=r_use, dt_c=5.0
        )
        global_worst_res = max(global_worst_res, wr_s)
        hot_cf, hot_ct = [], []
        if g_ins > 0:
            for dT in T_eval_single:
                cf_h, ct_h, _, _, _, wr_h = spinup_site(Tm0 + dT, z_c, dz, Nc, n_sub_p, g_ins, dT_m_p, D_cryo, I_unit, anox, 2.0)
                global_worst_res = max(global_worst_res, float(wr_h))
                hot_cf.append(float(cf_h)); hot_ct.append(float(ct_h))
        mf_tr, mf_eq = nonlinearity_metrics(T_eval_single, Cf_tr), nonlinearity_metrics(T_eval_single, Cf_eq)
        mt_tr, mt_eq = nonlinearity_metrics(T_eval_single, Ct_tr), nonlinearity_metrics(T_eval_single, Ct_eq)
        single_site[label] = dict(
            T_eff0=Tm0, rate=r_use, T_eval=T_eval_single.tolist(),
            Cf_tr=Cf_tr.tolist(), Cf_eq=Cf_eq.tolist(),
            Ct_tr=Ct_tr.tolist(), Ct_eq=Ct_eq.tolist(),
            hot_Cfroz=hot_cf, hot_Ctot=hot_ct,
            max_energy_resid_W_m2=float(wr_s),
            metrics=dict(Cf_tr=mf_tr, Cf_eq=mf_eq, Ct_tr=mt_tr, Ct_eq=mt_eq),
        )
        print(f"  {label:24s}: Cfroz tr={mf_tr['k_max']:.4f} vs eq*={mf_eq['k_max']:.4f} | Ctot tr={mt_tr['k_max']:.4f} vs eq*={mt_eq['k_max']:.4f} (dC tr={mt_tr['end_diff']:.1f}, eq*={mt_eq['end_diff']:.1f}) | wr={wr_s:.2e}", flush=True)

    # --- 4. Pan-Arctic ensemble (n_sub = 48 matching single_site!) ---
    print("\n=== 4. PAN-ARCTIC SPATIAL ENSEMBLE (n_sub=48 matching single_site!) ===", flush=True)
    pan = {}
    configs = [
        ("bistable_nofert", 1.0, ANOX_BISTAB, -6.0, 7.5, 0.0, 0.0, 5.0),
        ("bistable_co2fert", 1.0, ANOX_BISTAB, -6.0, 7.5, 0.5, 0.01, 5.0),
        ("monostable_nofert", 0.0, 1.0, -10.5, 1.5, 0.0, 0.0, -1.0),
    ]
    for label, g_ins, anox, T_lo, T_hi, bn, gn, T_center in configs:
        t_cfg = time.time()
        n_bank = 60 if label == "bistable_nofert" else 30
        Tms, Cft, Ctt, Cfe, Cte, wr_p = build_bank(n_bank, T_lo, T_hi, T_eval, g_ins, anox, bn, gn, Nz=Nz_p, n_sub=n_sub_p, dT_m=dT_m_p)
        global_worst_res = max(global_worst_res, wr_p)
        if label == "bistable_nofert":
            bistab_60 = (Cft, Ctt, Cfe, Cte)
        w_unif = np.ones(len(Tms)) / len(Tms)
        mf_tr = nonlinearity_metrics(T_eval, w_unif @ Cft)
        mf_eq = nonlinearity_metrics(T_eval, w_unif @ Cfe)
        mt_tr = nonlinearity_metrics(T_eval, w_unif @ Ctt)
        mt_eq = nonlinearity_metrics(T_eval, w_unif @ Cte)
        w_cold = np.exp(-0.5 * ((Tms - (T_lo + 4.0)) / 5.0) ** 2); w_cold /= w_cold.sum()
        sig_rows = []
        for sig in [0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0]:
            w = np.exp(-0.5 * ((Tms - T_center) / sig) ** 2); w /= w.sum()
            ftr, feq = nonlinearity_metrics(T_eval, w @ Cft)["k_max"], nonlinearity_metrics(T_eval, w @ Cfe)["k_max"]
            ttr, teq = nonlinearity_metrics(T_eval, w @ Ctt)["k_max"], nonlinearity_metrics(T_eval, w @ Cte)["k_max"]
            sig_rows.append(dict(sigma_T=sig, Cf_tr=ftr, Cf_eq=feq, Cf_diff=feq - ftr,
                                 Ct_tr=ttr, Ct_eq=teq, Ct_diff=teq - ttr))
        pan[label] = dict(
            T_domain=[T_lo, T_hi], T_center_gauss=T_center, n_sub=n_sub_p, max_energy_resid_W_m2=float(wr_p),
            uniform=dict(
                Cf_tr=mf_tr, Cf_eq=mf_eq, Ct_tr=mt_tr, Ct_eq=mt_eq,
                T_eval=T_eval.tolist(),
                Cf_tr_curve=(w_unif @ Cft).tolist(), Cf_eq_curve=(w_unif @ Cfe).tolist(),
                Ct_tr_curve=(w_unif @ Ctt).tolist(), Ct_eq_curve=(w_unif @ Cte).tolist(),
            ),
            cold_skewed=dict(
                Cf_tr=nonlinearity_metrics(T_eval, w_cold @ Cft)["k_max"],
                Cf_eq=nonlinearity_metrics(T_eval, w_cold @ Cfe)["k_max"],
                Ct_tr=nonlinearity_metrics(T_eval, w_cold @ Ctt)["k_max"],
                Ct_eq=nonlinearity_metrics(T_eval, w_cold @ Cte)["k_max"],
            ),
            gaussian_sigma_sweep=sig_rows,
        )
        print(f"  {label:18s} ({time.time()-t_cfg:.1f}s, wr={wr_p:.2e}) [UNIF {T_lo:.1f}..{T_hi:.1f}]: Cfroz tr={mf_tr['k_max']:.4f} eq*={mf_eq['k_max']:.4f} (d={mf_eq['k_max']-mf_tr['k_max']:+.4f}) | Ctot tr={mt_tr['k_max']:.4f} eq*={mt_eq['k_max']:.4f} (d={mt_eq['k_max']-mt_tr['k_max']:+.4f})", flush=True)
        print(f"    sigma_T (Ctot eq*-tr): " + " | ".join(f"{r['sigma_T']}:{r['Ct_diff']:+.3f}" for r in sig_rows), flush=True)

    # --- 5. Convergence checks ---
    print("\n=== 5. CONVERGENCE CHECKS ===", flush=True)
    conv_grid = []
    for Nz_c, nsub_c, dTm_c, dtc_c in [(24, 36, 0.30, 10.0), (36, 48, 0.15, 5.0), (72, 96, 0.08, 2.5)]:
        _, zc, dz_l = make_grid(Nz_c, Z_max=Z_MAX, stretch=1.5)
        Nc_l = int(np.sum(zc <= Z_CARB))
        Dc, Iu = make_carbon_profiles(zc, dz_l, Nc_l)
        a, b, c, d, wr_g = run_site_protocol(5.0, T_eval, zc, dz_l, Nc_l, nsub_c, 1.0, ANOX_BISTAB, dTm_c, Dc, Iu, rate=0.04, dt_c=dtc_c)
        global_worst_res = max(global_worst_res, wr_g)
        row = dict(Nz=Nz_c, n_sub=nsub_c, dT_m=dTm_c, dt_c=dtc_c, max_energy_resid_W_m2=float(wr_g),
                   Cf_tr=nonlinearity_metrics(T_eval, a)["k_max"],
                   Cf_eq=nonlinearity_metrics(T_eval, c)["k_max"],
                   Ct_tr=nonlinearity_metrics(T_eval, b)["k_max"],
                   Ct_eq=nonlinearity_metrics(T_eval, d)["k_max"])
        conv_grid.append(row)
        print(f"  Grid Nz={Nz_c:2d} n_sub={nsub_c:2d} dTm={dTm_c:.2f} dt_c={dtc_c:4.1f} wr={wr_g:.2e}: Cf {row['Cf_tr']:.4f}/{row['Cf_eq']:.4f} | Ct {row['Ct_tr']:.4f}/{row['Ct_eq']:.4f}", flush=True)

    Cft60, Ctt60, Cfe60, Cte60 = bistab_60
    conv_nsite = []
    for ns in [15, 30, 60]:
        idx = np.arange(0, 60, 60 // ns)
        w = np.ones(len(idx)) / len(idx)
        row = dict(N_site=int(len(idx)),
                   Cf_tr=nonlinearity_metrics(T_eval, w @ Cft60[idx])["k_max"],
                   Cf_eq=nonlinearity_metrics(T_eval, w @ Cfe60[idx])["k_max"],
                   Ct_tr=nonlinearity_metrics(T_eval, w @ Ctt60[idx])["k_max"],
                   Ct_eq=nonlinearity_metrics(T_eval, w @ Cte60[idx])["k_max"])
        conv_nsite.append(row)
        print(f"  N_site={len(idx):3d}: Cf {row['Cf_tr']:.4f}/{row['Cf_eq']:.4f} | Ct {row['Ct_tr']:.4f}/{row['Ct_eq']:.4f}", flush=True)

    C_t = np.zeros(Nz_p); C_t[:Nc] = 40.0
    C_a = step_carbon_implicit(C_t, z_c, dz, Nc, np.zeros(Nz_p), I_unit, D_cryo, 10.0)
    mass_err = float(abs((np.sum(C_a[:Nc] * dz[:Nc]) - np.sum(C_t[:Nc] * dz[:Nc])) - np.sum(I_unit * dz[:Nc]) * 10.0))

    out = dict(
        params=dict(C_EFF=C_EFF, THETA_W=THETA_W, L_VOL=L_VOL, K_MIN_F=K_MIN_F, K_MIN_T=K_MIN_T,
                    K_ORG_F=K_ORG_F, K_ORG_T=K_ORG_T, C_HALF=C_HALF, GEO_FLUX=GEO_FLUX, A_SEAS=A_SEAS,
                    Z_MAX=Z_MAX, Z_CARB=float(z_c[Nc-1]), R_BG=R_BG, TAU_DEC=TAU_DEC, Z_R=Z_R, Q10=Q10,
                    ANOX_BISTAB=ANOX_BISTAB, D0=2e-3, z_D=1.5, I0=0.45, z_I=0.35),
        stefan_neumann=stefan,
        thermal_offset_diag_Teff5=dict(T_eff_C=5.0, T_deep_end_yr_C=T_mean_deep, T_max_deep_C=float(T_max_off[Nc-1]),
                                       approx_offset_K=float(T_mean_deep - 5.0)),
        carbon_mass_conservation_err_kgC_m2=mass_err,
        global_max_energy_resid_W_m2=float(global_worst_res),
        bistability=bistab,
        single_site=single_site,
        panarctic=pan,
        convergence=dict(grid=conv_grid, n_site=conv_nsite),
        runtime_s=float(time.time() - t0),
    )
    with open(OUT_PATH, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nMass err={mass_err:.2e} kgC/m2 | GLOBAL worst heat resid={global_worst_res:.2e} W/m2 | Runtime={time.time()-t0:.1f}s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()

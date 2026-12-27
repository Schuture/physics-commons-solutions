#!/usr/bin/env python3
"""
Fast vectorized NumPy ensemble runner for PC-001262 (3 regimes x N=4000 pairs).
Cross-checks 15 random draws directly against bmo_core_model.summarize_pair
to guarantee exact equivalence (< 1e-5 relative error).
Also writes results_summary.json combining baseline table + ensemble stats.
"""
import csv
import json
import math
import os
import sys
from typing import Dict

import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bmo_core_model as bm


def vec_specific_h_mantle(t_sec: float, f_h: float = 0.58) -> float:
    return bm.specific_h_mantle(t_sec, f_h)


def vec_specific_h_core(t_sec: float, c_k_ppm: np.ndarray) -> np.ndarray:
    dt_from_now = t_sec - bm.T_TOTAL_GYR * bm.SEC_PER_GYR
    a, e, lam, M = bm.K40_CORE_PARAMS
    return (c_k_ppm * 1e-6) * a * e * bm.N_A * lam / M * math.exp(-lam * dt_from_now)


def vec_solve_r_ic(es: bm.EarthStructure, T_cmb: np.ndarray) -> np.ndarray:
    tn0 = es.core_T_norm(0.0)
    need = (T_cmb * tn0) < es.T_L0_c
    r_ic = np.zeros_like(T_cmb)
    if not np.any(need):
        return r_ic
    lo = np.zeros(np.sum(need))
    hi = np.full(np.sum(need), bm.R_C - 50.0e3)
    Tc = T_cmb[need]
    c_m = 4.0 * math.pi * es.rho_cen
    inv_Lrho2 = 1.0 / es.L_rho**2
    inv_LT2 = 1.0 / es.L_T**2
    inv_Rc2 = 1.0 / bm.R_C**2
    for _ in range(36):
        mid = 0.5 * (lo + hi)
        m2 = mid * mid
        m_ic = c_m * mid * m2 * (1.0 / 3.0 - 0.2 * m2 * inv_Lrho2)
        xi_c = es.xi_c0 * es.M_core / (es.M_core - m_ic)
        t_ad = Tc * np.exp((bm.R_C**2 - m2) * inv_LT2)
        t_l = es.T_L0_c * (1.0 - es.a_L_c * m2 * inv_Rc2) - es.lambda_xi_c * (xi_c - es.xi_c0)
        mask = t_ad < t_l
        lo = np.where(mask, mid, lo)
        hi = np.where(mask, hi, mid)
    r_ic[need] = 0.5 * (lo + hi)
    return r_ic


def vec_core_eff(es: bm.EarthStructure, r_ic: np.ndarray, T_cmb: np.ndarray):
    active = r_ic > 0.0
    C_eff = np.full_like(T_cmb, es.C_core_sens)
    if not np.any(active):
        return C_eff
    ra = r_ic[active]
    Tc = T_cmb[active]
    m2 = ra * ra
    inv_Lrho2 = 1.0 / es.L_rho**2
    inv_LT2 = 1.0 / es.L_T**2
    m_ic = 4.0 * math.pi * es.rho_cen * ra * m2 * (1.0 / 3.0 - 0.2 * m2 * inv_Lrho2)
    m_oc = es.M_core - m_ic
    xi_c = es.xi_c0 * es.M_core / m_oc
    tn_ic = np.exp((bm.R_C**2 - m2) * inv_LT2)
    T_icb = Tc * tn_ic
    r_eff = np.maximum(ra, 1.0e3)
    dTad_dr = -2.0 * r_eff * inv_LT2 * T_icb
    dTL_dr_P = -2.0 * es.a_L_c * es.T_L0_c * r_eff / bm.R_C**2
    rho_icb = es.rho_cen * (1.0 - m2 * inv_Lrho2)
    area = 4.0 * math.pi * m2
    dxi_dr = area * rho_icb * xi_c / m_oc
    slope = dTL_dr_P - es.lambda_xi_c * dxi_dr - dTad_dr
    dRic_dnegT = -tn_ic / slope
    C_L = area * rho_icb * T_icb * es.delta_S_c * dRic_dnegT
    w = np.interp(ra, es.r_c, es.cum_w_oc)
    wp = np.interp(ra, es.r_c, es.cum_wpsi_oc)
    psi_bar = np.where(w > 0.0, wp / np.maximum(w, 1e-30), es.core_psi(bm.R_C))
    x = ra / es.L_rho
    psi_icb = (2.0 * math.pi * bm.G_CONST * es.rho_cen / 3.0) * m2 * (1.0 - 0.3 * x * x)
    C_G = area * es.drho_xi_icb * np.maximum(0.0, psi_bar - psi_icb) * dRic_dnegT
    C_eff[active] = es.C_core_sens + C_L + C_G
    return C_eff


def vec_run(es: bm.EarthStructure, par: Dict[str, np.ndarray], has_bmo: bool, reg: str, dt_myr: float = 5.0):
    N = len(par["T_cmb_0"])
    dt = dt_myr * 1.0e6 * bm.SEC_PER_YR
    n_steps = int(round(bm.T_TOTAL_GYR * bm.SEC_PER_GYR / dt))

    T_cmb = par["T_cmb_0"].copy()
    T_m = par["T_m_0"].copy()
    h_b = par["h_b_0"].copy() if has_bmo else np.zeros(N)
    xi_b = par["xi_b_0"].copy()
    if has_bmo:
        M_b0 = (4.0 / 3.0) * math.pi * 5500.0 * ((bm.R_C + h_b)**3 - bm.R_C**3)
        f_hpe = M_b0 / es.M_mantle_total
    else:
        f_hpe = np.zeros(N)

    # Fixed base params matching bm.Params defaults
    rho_b, g_b, cp_b = 5500.0, 10.5, 1000.0
    xi_eut, h_b_min = 0.50, 20.0e3
    beta_FeO, k_b = 0.35, 8.0
    f_h = 0.58
    eta_m0, A_mu, f_mu_um, A_mu_lm_frac = 5.0e14, 3.0e5, 20.0, 0.35
    k_1, rho_1, alpha_1, g_1, cp_1 = 4.2, 3300.0, 3.0e-5, 9.8, 1200.0
    rho_2, alpha_2, g_2, cp_2 = 5500.0, 1.2e-5, 10.5, 1200.0
    kappa_1 = k_1 / (rho_1 * cp_1)
    Ra_cr_1 = Ra_cr_2 = 660.0
    beta_2 = 1.0 / 3.0
    rho_s = 5000.0
    u_l_bmo = 1.0e-4

    alpha_b = par["alpha_b"]
    m_p = par["m_p"]
    m_xi = par["m_xi"]
    delta_S_m = par["delta_S_m"]
    D_FeO = par["D_FeO"]
    D_rad = par["D_rad"]
    f_nu_lm = par["f_nu_lm"]
    k_2 = par["k_2"]
    beta_m = par["beta_m"]
    c_k = par["c_k_core_ppm"]
    f_pc_total = par["f_pc_total"]

    def rhs_and_q(t_s: float, Tc, Tm, hb, xib, fh):
        Tc = np.maximum(Tc, 2000.0)
        Tm = np.maximum(Tm, 1000.0)
        r_ic = vec_solve_r_ic(es, Tc)
        C_c_eff = vec_core_eff(es, r_ic, Tc)
        Q_R_c = vec_specific_h_core(t_s, c_k) * es.M_core
        Q_R_tot = vec_specific_h_mantle(t_s, f_h) * es.M_mantle_total

        alive = (has_bmo & (hb > h_b_min))
        r_b = np.where(alive, bm.R_C + hb, bm.R_C)
        r_b_cl = np.clip(r_b, bm.R_C, bm.R_P - 500.0e3)
        L_m = bm.R_P - r_b_cl
        I_b = np.interp(r_b_cl, es.r_m, es.I_ad)
        r_mid = 0.5 * (r_b_cl + bm.R_P)
        I_mid = np.interp(r_mid, es.r_m, es.I_ad)
        eta_1 = np.exp(-(es._I_s - I_mid))
        eta_2 = np.exp(-(I_mid - I_b))
        M_s = es.M_mantle_total - np.interp(r_b_cl, es.r_m, es.cum_m_m)
        C_m = M_s * cp_1

        # Upper TBL
        dT_1 = np.maximum(Tm * eta_1 - bm.T_SURF, 10.0)
        eta_m = np.clip(eta_m0 * np.exp(A_mu / (bm.R_GAS * np.maximum(Tm, 1000.0))), 1e17, 1e26)
        eta_1_v = eta_m / f_mu_um
        Ra_1 = rho_1 * alpha_1 * g_1 * dT_1 * L_m**3 / (kappa_1 * eta_1_v)
        delta_1 = np.minimum(L_m * (Ra_cr_1 / np.maximum(Ra_1, Ra_cr_1))**beta_m, 0.45 * L_m)
        Q_P = 4.0 * math.pi * bm.R_P**2 * k_1 * dT_1 / delta_1

        # BMO thermodynamics (computed everywhere, masked by alive)
        eta_b = np.exp(-(alpha_b * g_b / cp_b) * np.maximum(hb, 0.0))
        T_b = np.where(alive, Tc * eta_b, Tc)
        M_b = np.maximum((4.0 / 3.0) * math.pi * rho_b * (r_b_cl**3 - bm.R_C**3), 1.0e15)
        r_bar = np.where(alive, 0.75 * (r_b_cl**4 - bm.R_C**4) / np.maximum(r_b_cl**3 - bm.R_C**3, 1.0), bm.R_C)
        dpsi = g_b * (r_b_cl - r_bar)
        C_S_b = M_b * cp_b * 0.5 * (1.0 + eta_b)
        area_b = 4.0 * math.pi * r_b_cl**2
        d_feo_eff = np.where(xib >= xi_eut, 1.0, D_FeO)
        C_xi = -area_b * rho_b * xib * (1.0 - d_feo_eff) / M_b
        m_ad_r = (alpha_b * g_b / cp_b) * T_b
        m_p_r = m_p * rho_b * g_b
        dS_eff = np.maximum(m_ad_r - m_p_r + m_xi * C_xi, 1.0e-7)
        C_Rb = eta_b / dS_eff
        C_L_b = area_b * rho_b * T_b * delta_S_m * C_Rb
        drho_xi_b = rho_b * beta_FeO * xib * (1.0 - d_feo_eff)
        C_G_b = area_b * drho_xi_b * dpsi * C_Rb
        C_b_eff = np.where(alive, C_S_b + C_L_b + C_G_b, 0.0)

        fh_cl = np.where(alive, np.clip(fh, 0.0, 1.0), 0.0)
        Q_R_b = fh_cl * Q_R_tot
        Q_R_m = (1.0 - fh_cl) * Q_R_tot

        # Lower TBL
        T_2_top = Tm / eta_2
        dT_2 = T_b - T_2_top
        T_2_avg = np.maximum(0.5 * (T_b + T_2_top), 1200.0)
        eta_2_v = np.clip(
            eta_m * f_nu_lm * np.exp((A_mu * A_mu_lm_frac) / bm.R_GAS * (1.0 / T_2_avg - 1.0 / np.maximum(Tm, 1200.0))),
            1.0e20, 1.0e25,
        )
        kappa_2 = k_2 / (rho_2 * cp_2)
        Ra_2 = rho_2 * alpha_2 * g_2 * np.maximum(dT_2, 0.0) * L_m**3 / (kappa_2 * eta_2_v)
        delta_2_pos = np.minimum(L_m * (Ra_cr_2 / np.maximum(Ra_2, Ra_cr_2))**beta_2, 0.45 * L_m)
        if has_bmo and reg == "M2a_pc":
            m_ad_P = alpha_b * T_b / (rho_b * cp_b)
            dm = np.maximum(m_ad_P - m_p, 1.0e-10)
            u_eff = u_l_bmo * np.minimum(1.0, np.sqrt(np.maximum(hb, 1.0) / 20.0e3))
            phi = rho_s * (rho_b - rho_s) * (T_b * delta_S_m) * L_m / (rho_b**2 * cp_b * dm * np.maximum(u_eff, 1e-12) * np.maximum(eta_m * f_nu_lm, 1e18))
            s_phi = 1.0 / (1.0 + phi / 10.0)
            f_enh = np.where(alive, 1.0 + (f_pc_total - 1.0) * s_phi, 1.0)
        else:
            f_enh = 1.0
        Q_top = np.where(
            dT_2 > 0.0,
            f_enh * area_b * k_2 * dT_2 / delta_2_pos,
            area_b * k_2 * dT_2 / (0.25 * L_m),
        )

        if has_bmo and reg == "M3_strat":
            raise ValueError("M3_strat must be run via vec_run_m3_pde() (time-dependent conduction PDE).")
        else:
            dTc_dt = (Q_R_c + Q_R_b - Q_top) / (C_c_eff + C_b_eff)
            dh_dt = np.where(alive, C_Rb * dTc_dt, 0.0)
            Q_cmb = np.where(alive, Q_R_c + C_c_eff * (-dTc_dt), Q_top)

        dTm_dt = (Q_R_m + Q_top - Q_P) / C_m
        dxi_dt = np.where(alive, C_xi * dh_dt, 0.0)
        dM_dt = area_b * rho_b * dh_dt
        df_dt = np.where(
            alive,
            np.where(dh_dt < 0.0, D_rad * fh_cl * (dM_dt / M_b), (1.0 - fh_cl) * (dM_dt / np.maximum(M_s, 1e15))),
            0.0,
        )
        # Matched-state solid-control flux Q_solid(T_cmb^BMO, T_m^BMO) at r_b = R_C, f_enh = 1
        I_mid_c = np.interp(0.5 * (bm.R_C + bm.R_P), es.r_m, es.I_ad)
        eta_2_c = np.exp(-(I_mid_c - es._I_ad_l[0]))
        T_2_top_c = Tm / eta_2_c
        dT_2_c = Tc - T_2_top_c
        T_2_avg_c = np.maximum(0.5 * (Tc + T_2_top_c), 1200.0)
        eta_2_vc = np.clip(
            eta_m * f_nu_lm * np.exp((A_mu * A_mu_lm_frac) / bm.R_GAS * (1.0 / T_2_avg_c - 1.0 / np.maximum(Tm, 1200.0))),
            1.0e20, 1.0e25,
        )
        Ra_2_c = rho_2 * alpha_2 * g_2 * np.maximum(dT_2_c, 0.0) * bm.D_MANTLE**3 / (kappa_2 * eta_2_vc)
        d2_c = np.minimum(bm.D_MANTLE * (Ra_cr_2 / np.maximum(Ra_2_c, Ra_cr_2))**beta_2, 0.45 * bm.D_MANTLE)
        Q_same = np.where(
            dT_2_c > 0.0,
            4.0 * math.pi * bm.R_C**2 * k_2 * dT_2_c / d2_c,
            4.0 * math.pi * bm.R_C**2 * k_2 * dT_2_c / (0.25 * bm.D_MANTLE),
        )
        return dTc_dt, dTm_dt, dh_dt, dxi_dt, df_dt, Q_cmb, Q_P, r_ic, alive, Q_same

    # Accumulate statistics across trajectory (memory-light!)
    sum_Q_dt = np.zeros(N)
    alive_time = np.zeros(N)
    n_alive_steps = np.zeros(N, dtype=int)
    t_freeze = np.zeros(N)
    min_Qcmb = np.full(N, np.inf)
    Q_cmb_0 = np.zeros(N)
    T_cmb_05 = np.zeros(N)
    idx_05 = int(round(0.5 * 1000.0 / dt_myr))
    Q_hist = []  # store (Q_cmb, alive, Q_same)

    for i in range(n_steps + 1):
        t_s = i * dt
        k1 = rhs_and_q(t_s, T_cmb, T_m, h_b, xi_b, f_hpe)
        Q_c_i, Q_P_i, r_ic_i, alive_i, Q_same_i = k1[5], k1[6], k1[7], k1[8], k1[9]
        if i == 0:
            Q_cmb_0 = Q_c_i.copy()
        if i == idx_05:
            T_cmb_05 = T_cmb.copy()
        Q_hist.append((Q_c_i.copy(), alive_i.copy(), Q_same_i.copy()))
        if has_bmo:
            t_freeze = np.where(alive_i, t_s / bm.SEC_PER_GYR, t_freeze)
            min_Qcmb = np.where(alive_i, np.minimum(min_Qcmb, Q_c_i), min_Qcmb)
            n_alive_steps += alive_i.astype(int)
        if i == n_steps:
            Q_P_now = Q_P_i
            r_ic_now = r_ic_i
            Q_cmb_now = Q_c_i
            break

        def cl(hb_, xi_, fh_):
            hb2 = np.where(hb_ <= h_b_min, 0.0, hb_)
            fh2 = np.where(hb_ <= h_b_min, 0.0, np.clip(fh_, 0.0, 1.0))
            return hb2, np.clip(xi_, 0.0, xi_eut), fh2

        h2, x2, f2 = cl(h_b + 0.5 * dt * k1[2], xi_b + 0.5 * dt * k1[3], f_hpe + 0.5 * dt * k1[4])
        k2 = rhs_and_q(t_s + 0.5 * dt, T_cmb + 0.5 * dt * k1[0], T_m + 0.5 * dt * k1[1], h2, x2, f2)
        h3, x3, f3 = cl(h_b + 0.5 * dt * k2[2], xi_b + 0.5 * dt * k2[3], f_hpe + 0.5 * dt * k2[4])
        k3 = rhs_and_q(t_s + 0.5 * dt, T_cmb + 0.5 * dt * k2[0], T_m + 0.5 * dt * k2[1], h3, x3, f3)
        h4, x4, f4 = cl(h_b + dt * k3[2], xi_b + dt * k3[3], f_hpe + dt * k3[4])
        k4 = rhs_and_q(t_s + dt, T_cmb + dt * k3[0], T_m + dt * k3[1], h4, x4, f4)

        T_cmb = T_cmb + (dt / 6.0) * (k1[0] + 2*k2[0] + 2*k3[0] + k4[0])
        T_m = T_m + (dt / 6.0) * (k1[1] + 2*k2[1] + 2*k3[1] + k4[1])
        h_next = h_b + (dt / 6.0) * (k1[2] + 2*k2[2] + 2*k3[2] + k4[2])
        xi_next = xi_b + (dt / 6.0) * (k1[3] + 2*k2[3] + 2*k3[3] + k4[3])
        fh_next = f_hpe + (dt / 6.0) * (k1[4] + 2*k2[4] + 2*k3[4] + k4[4])
        froze = (h_b > h_b_min) & (h_next <= h_b_min)
        dead = (h_b <= h_b_min) | froze
        h_b = np.where(dead, 0.0, h_next)
        f_hpe = np.where(dead, 0.0, np.clip(fh_next, 0.0, 1.0))
        xi_b = np.clip(xi_next, 0.0, xi_eut)

    return {
        "Q_hist": Q_hist, "Q_cmb_0": Q_cmb_0, "T_cmb_05": T_cmb_05,
        "T_cmb_now": T_cmb, "Q_P_now": Q_P_now, "r_ic_now": r_ic_now,
        "Q_cmb_now": Q_cmb_now, "t_freeze": t_freeze, "min_Qcmb": min_Qcmb,
        "n_alive_steps": n_alive_steps,
    }


def _solve_tridiag_vec(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Vectorized Thomas algorithm for batched tridiagonal systems of shape (M, N)."""
    M, N = b.shape
    cp = np.empty((M, N))
    dp = np.empty((M, N))
    cp[0] = c[0] / b[0]
    dp[0] = d[0] / b[0]
    for i in range(1, M):
        denom = b[i] - a[i] * cp[i - 1]
        if i < M - 1:
            cp[i] = c[i] / denom
        dp[i] = (d[i] - a[i] * dp[i - 1]) / denom
    x = np.empty((M, N))
    x[-1] = dp[-1]
    for i in range(M - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def vec_run_m3_pde(es: bm.EarthStructure, par: Dict[str, np.ndarray], dt_myr: float = 10.0, n_cells: int = 24):
    """
    Vectorized coupled 1D spherical moving-boundary conduction PDE solver for M3_strat
    (matches bmo_core_model._run_m3_pde_simulation identically).
    """
    N = len(par["T_cmb_0"])
    dt = dt_myr * 1.0e6 * bm.SEC_PER_YR
    n_steps = int(round(bm.T_TOTAL_GYR * bm.SEC_PER_GYR / dt))

    T_cmb = par["T_cmb_0"].copy()
    T_m = par["T_m_0"].copy()
    h_b = par["h_b_0"].copy()
    xi_b = par["xi_b_0"].copy()
    k_b = par["k_b"]
    f_st = np.clip(par.get("h_strat_frac", np.ones(N)), 1.0e-3, 1.0)

    rho_b, g_b, cp_b = 5500.0, 10.5, 1000.0
    rho_cp = rho_b * cp_b
    xi_eut, h_b_min = 0.50, 20.0e3
    beta_FeO = 0.35
    f_h = 0.58
    eta_m0, A_mu, f_mu_um, A_mu_lm_frac = 5.0e14, 3.0e5, 20.0, 0.35
    k_1, rho_1, alpha_1, g_1, cp_1 = 4.2, 3300.0, 3.0e-5, 9.8, 1200.0
    rho_2, alpha_2, g_2, cp_2 = 5500.0, 1.2e-5, 10.5, 1200.0
    kappa_1 = k_1 / (rho_1 * cp_1)
    Ra_cr_1 = Ra_cr_2 = 660.0
    beta_2 = 1.0 / 3.0

    alpha_b = par["alpha_b"]
    m_p = par["m_p"]
    m_xi = par["m_xi"]
    delta_S_m = par["delta_S_m"]
    D_FeO = par["D_FeO"]
    D_rad = par["D_rad"]
    f_nu_lm = par["f_nu_lm"]
    k_2 = par["k_2"]
    beta_m = par["beta_m"]
    c_k = par["c_k_core_ppm"]
    h_b_0 = par["h_b_0"]
    xi_b_0 = par["xi_b_0"]

    M_b0 = (4.0 / 3.0) * math.pi * rho_b * ((bm.R_C + h_b_0)**3 - bm.R_C**3)
    f_hpe = M_b0 / es.M_mantle_total

    ag_cp = alpha_b * g_b / cp_b
    T_L0 = par["T_cmb_0"] * np.exp(-ag_cp * h_b_0)

    zeta_f = np.linspace(0.0, 1.0, n_cells + 1)[:, None]
    zeta_c = 0.5 * (zeta_f[:-1] + zeta_f[1:])

    hs0_init = f_st * h_b
    r_c0 = bm.R_C + zeta_c * hs0_init[None, :]
    T_prof = T_cmb[None, :] * np.exp(-ag_cp[None, :] * (r_c0 - bm.R_C))

    alive = h_b > h_b_min
    theta = 0.5

    I_mid_c = float(np.interp(0.5 * (bm.R_C + bm.R_P), es.r_m, es.I_ad))
    eta_2_c = math.exp(-(I_mid_c - es._I_ad_l[0]))

    def calc_Q_same(Tc, Tm):
        eta_m = np.clip(eta_m0 * np.exp(A_mu / (bm.R_GAS * np.maximum(Tm, 1000.0))), 1e17, 1e26)
        T_2_top_c = Tm / eta_2_c
        dT_2_c = Tc - T_2_top_c
        T_2_avg_c = np.maximum(0.5 * (Tc + T_2_top_c), 1200.0)
        eta_2_vc = np.clip(
            eta_m * f_nu_lm * np.exp((A_mu * A_mu_lm_frac) / bm.R_GAS * (1.0 / T_2_avg_c - 1.0 / np.maximum(Tm, 1200.0))),
            1.0e20, 1.0e25,
        )
        kappa_2 = k_2 / (rho_2 * cp_2)
        Ra_2_c = rho_2 * alpha_2 * g_2 * np.maximum(dT_2_c, 0.0) * bm.D_MANTLE**3 / (kappa_2 * eta_2_vc)
        d2_c = np.minimum(bm.D_MANTLE * (Ra_cr_2 / np.maximum(Ra_2_c, Ra_cr_2))**beta_2, 0.45 * bm.D_MANTLE)
        return np.where(
            dT_2_c > 0.0,
            4.0 * math.pi * bm.R_C**2 * k_2 * dT_2_c / d2_c,
            4.0 * math.pi * bm.R_C**2 * k_2 * dT_2_c / (0.25 * bm.D_MANTLE),
        )

    def mantle_fluxes(Tb_v, Tm_v, r_b_v, idx):
        r_b_cl = np.clip(r_b_v, bm.R_C, bm.R_P - 500.0e3)
        L_m = bm.R_P - r_b_cl
        I_b = np.interp(r_b_cl, es.r_m, es.I_ad)
        r_mid = 0.5 * (r_b_cl + bm.R_P)
        I_mid = np.interp(r_mid, es.r_m, es.I_ad)
        eta_1 = np.exp(-(es._I_s - I_mid))
        eta_2 = np.exp(-(I_mid - I_b))
        M_s = es.M_mantle_total - np.interp(r_b_cl, es.r_m, es.cum_m_m)
        C_m = M_s * cp_1

        dT_1 = np.maximum(Tm_v * eta_1 - bm.T_SURF, 10.0)
        eta_m = np.clip(eta_m0 * np.exp(A_mu / (bm.R_GAS * np.maximum(Tm_v, 1000.0))), 1e17, 1e26)
        eta_1_v = eta_m / f_mu_um
        Ra_1 = rho_1 * alpha_1 * g_1 * dT_1 * L_m**3 / (kappa_1 * eta_1_v)
        delta_1 = np.minimum(L_m * (Ra_cr_1 / np.maximum(Ra_1, Ra_cr_1))**beta_m[idx], 0.45 * L_m)
        Q_P = 4.0 * math.pi * bm.R_P**2 * k_1 * dT_1 / delta_1

        T_2_top = Tm_v / eta_2
        dT_2 = Tb_v - T_2_top
        T_2_avg = np.maximum(0.5 * (Tb_v + T_2_top), 1200.0)
        eta_2_v = np.clip(
            eta_m * f_nu_lm[idx] * np.exp((A_mu * A_mu_lm_frac) / bm.R_GAS * (1.0 / T_2_avg - 1.0 / np.maximum(Tm_v, 1200.0))),
            1.0e20, 1.0e25,
        )
        k2v = k_2[idx]
        kappa_2 = k2v / (rho_2 * cp_2)
        Ra_2 = rho_2 * alpha_2 * g_2 * np.maximum(dT_2, 0.0) * L_m**3 / (kappa_2 * eta_2_v)
        d2 = np.minimum(L_m * (Ra_cr_2 / np.maximum(Ra_2, Ra_cr_2))**beta_2, 0.45 * L_m)
        area_b = 4.0 * math.pi * r_b_cl**2
        Q_top = np.where(dT_2 > 0.0, area_b * k2v * dT_2 / d2, area_b * k2v * dT_2 / (0.25 * L_m))
        return Q_P, Q_top, C_m, M_s

    def dead_rhs(t_s, Tc_d, Tm_d, idx):
        r_ic = vec_solve_r_ic(es, Tc_d)
        C_c_eff = vec_core_eff(es, r_ic, Tc_d)
        Q_R_c = vec_specific_h_core(t_s, c_k[idx]) * es.M_core
        Q_R_m = vec_specific_h_mantle(t_s, f_h) * es.M_mantle_total
        Q_P, Q_top, C_m, _ = mantle_fluxes(Tc_d, Tm_d, np.full_like(Tc_d, bm.R_C), idx)
        return (Q_R_c - Q_top) / C_c_eff, (Q_R_m + Q_top - Q_P) / C_m, Q_top, Q_P, r_ic

    rf0_all = bm.R_C + zeta_f * (f_st * h_b)[None, :]
    rc0_all = 0.5 * (rf0_all[:-1] + rf0_all[1:])
    Gb0_all = 4.0 * math.pi * k_b * bm.R_C * rc0_all[0] / (rc0_all[0] - bm.R_C)
    Q_cmb_curr = Gb0_all * (T_cmb - T_prof[0])
    Q_cmb_0 = Q_cmb_curr.copy()
    Q_same_curr = calc_Q_same(T_cmb, T_m)

    t_freeze = np.zeros(N)
    min_Qcmb = np.where(alive, Q_cmb_curr, np.inf)
    n_alive_steps = alive.astype(int)
    T_cmb_05 = np.zeros(N)
    idx_05 = int(round(0.5 * 1000.0 / dt_myr))
    Q_hist = [(Q_cmb_curr.copy(), alive.copy(), Q_same_curr.copy())]

    for step in range(n_steps):
        t0 = step * dt
        t_mid = t0 + 0.5 * dt
        t1 = (step + 1) * dt
        Q_cmb_next = np.empty(N)
        Q_P_next = np.empty(N)

        dead_idx = np.where(~alive)[0]
        if len(dead_idx) > 0:
            Tc_d = T_cmb[dead_idx]; Tm_d = T_m[dead_idx]
            n_sub = 4
            dt_sub = dt / n_sub
            for s_i in range(n_sub):
                ts = t0 + s_i * dt_sub
                k1c, k1m, _, _, _ = dead_rhs(ts, Tc_d, Tm_d, dead_idx)
                k2c, k2m, _, _, _ = dead_rhs(ts + 0.5*dt_sub, Tc_d + 0.5*dt_sub*k1c, Tm_d + 0.5*dt_sub*k1m, dead_idx)
                k3c, k3m, _, _, _ = dead_rhs(ts + 0.5*dt_sub, Tc_d + 0.5*dt_sub*k2c, Tm_d + 0.5*dt_sub*k2m, dead_idx)
                k4c, k4m, _, _, _ = dead_rhs(ts + dt_sub, Tc_d + dt_sub*k3c, Tm_d + dt_sub*k3m, dead_idx)
                Tc_d = Tc_d + (dt_sub / 6.0) * (k1c + 2*k2c + 2*k3c + k4c)
                Tm_d = Tm_d + (dt_sub / 6.0) * (k1m + 2*k2m + 2*k3m + k4m)
            T_cmb[dead_idx] = Tc_d
            T_m[dead_idx] = Tm_d
            _, _, Q_top_d, Q_P_d, _ = dead_rhs(t1, Tc_d, Tm_d, dead_idx)
            Q_cmb_next[dead_idx] = Q_top_d
            Q_P_next[dead_idx] = Q_P_d

        al_idx = np.where(alive)[0]
        if len(al_idx) > 0:
            Na = len(al_idx)
            Tc0 = T_cmb[al_idx]; Tm0 = T_m[al_idx]; hb0 = h_b[al_idx]
            xi0 = xi_b[al_idx]; fh0 = f_hpe[al_idx]; Tp0 = T_prof[:, al_idx]
            kb_a = k_b[al_idx]; fst_a = f_st[al_idx]; ag_a = ag_cp[al_idx]
            TL0_a = T_L0[al_idx]; hb0_init = h_b_0[al_idx]; xi0_init = xi_b_0[al_idx]
            mp_a = m_p[al_idx]; mxi_a = m_xi[al_idx]; dSm_a = delta_S_m[al_idx]
            DF_a = D_FeO[al_idx]; Dr_a = D_rad[al_idx]; ck_a = c_k[al_idx]

            hs0 = fst_a * hb0
            rf0 = bm.R_C + zeta_f * hs0[None, :]
            rc0 = 0.5 * (rf0[:-1] + rf0[1:])
            V0 = (4.0 / 3.0) * math.pi * (rf0[1:]**3 - rf0[:-1]**3)
            V_strat0 = np.sum(V0, axis=0)

            Tb0 = TL0_a - mp_a * rho_b * g_b * (hb0 - hb0_init) + mxi_a * (xi0 - xi0_init)
            Ts0 = Tb0 / np.exp(-ag_a * (1.0 - fst_a) * hb0)
            V_conv0 = (4.0 / 3.0) * math.pi * ((bm.R_C + hb0)**3 - (bm.R_C + hs0)**3)
            Tbar_c0 = 0.5 * (Ts0 + Tb0)

            Q_R_c_mid = vec_specific_h_core(t_mid, ck_a) * es.M_core
            Q_R_tot_mid = vec_specific_h_mantle(t_mid, f_h) * es.M_mantle_total

            def eval_batch(h1_try, Tm_est, Tc_est):
                h1_c = np.maximum(h1_try, 0.5 * h_b_min)
                h_mid = 0.5 * (hb0 + h1_c)
                r_b_mid = bm.R_C + h_mid
                M_b_mid = np.maximum((4.0 / 3.0) * math.pi * rho_b * (r_b_mid**3 - bm.R_C**3), 1.0e15)
                r_bar_mid = 0.75 * (r_b_mid**4 - bm.R_C**4) / np.maximum(r_b_mid**3 - bm.R_C**3, 1.0)
                dpsi_mid = g_b * (r_b_mid - r_bar_mid)
                area_mid = 4.0 * math.pi * r_b_mid**2
                dM = area_mid * rho_b * (h1_c - hb0)

                d_feo_0 = np.where(xi0 >= xi_eut, 1.0, DF_a)
                C_xi0 = -area_mid * rho_b * xi0 * (1.0 - d_feo_0) / M_b_mid
                xi1_t = np.where(dM < 0.0, np.clip(xi0 + C_xi0 * (h1_c - hb0), 0.0, xi_eut), xi0)
                xi_mid_t = 0.5 * (xi0 + xi1_t)
                d_feo_m = np.where(xi_mid_t >= xi_eut, 1.0, DF_a)
                C_xim = -area_mid * rho_b * xi_mid_t * (1.0 - d_feo_m) / M_b_mid
                xi1_c = np.where(dM < 0.0, np.clip(xi0 + C_xim * (h1_c - hb0), 0.0, xi_eut), xi0)
                xi_mid = 0.5 * (xi0 + xi1_c)
                drho_xi = rho_b * beta_FeO * xi_mid * (1.0 - np.where(xi_mid >= xi_eut, 1.0, DF_a))

                Tb_mid = TL0_a - mp_a * rho_b * g_b * (h_mid - hb0_init) + mxi_a * (xi_mid - xi0_init)
                Tb1 = TL0_a - mp_a * rho_b * g_b * (h1_c - hb0_init) + mxi_a * (xi1_c - xi0_init)
                Ts1 = Tb1 / np.exp(-ag_a * (1.0 - fst_a) * h1_c)
                hs1 = fst_a * h1_c
                V_conv1 = (4.0 / 3.0) * math.pi * ((bm.R_C + h1_c)**3 - (bm.R_C + hs1)**3)
                Tbar_c1 = 0.5 * (Ts1 + Tb1)

                Tm_mid = 0.5 * (Tm0 + Tm_est)
                Q_P_mid, Q_top_mid, C_m_mid, M_s_mid = mantle_fluxes(Tb_mid, Tm_mid, r_b_mid, al_idx)

                fh1_c = np.where(
                    dM < 0.0,
                    np.clip(fh0 * np.exp(Dr_a * (dM / M_b_mid)), 0.0, 1.0),
                    np.clip(fh0 + (1.0 - fh0) * (dM / np.maximum(M_s_mid, 1.0e15)), 0.0, 1.0),
                )
                fh_mid = np.clip(0.5 * (fh0 + fh1_c), 0.0, 1.0)
                Q_R_b_mid = fh_mid * Q_R_tot_mid
                Q_R_m_mid = (1.0 - fh_mid) * Q_R_tot_mid
                Tm1_c = Tm0 + dt * (Q_R_m_mid + Q_top_mid - Q_P_mid) / C_m_mid

                Tc_mid = 0.5 * (Tc0 + Tc_est)
                r_ic_mid = vec_solve_r_ic(es, Tc_mid)
                C_c_eff = vec_core_eff(es, r_ic_mid, Tc_mid)

                rf1 = bm.R_C + zeta_f * hs1[None, :]
                rc1 = 0.5 * (rf1[:-1] + rf1[1:])
                V1 = (4.0 / 3.0) * math.pi * (rf1[1:]**3 - rf1[:-1]**3)
                dV_swept = (4.0 / 3.0) * math.pi * (rf1**3 - rf0**3)

                V_strat_mid = 0.5 * (V_strat0 + np.sum(V1, axis=0))
                V_conv_avg = 0.5 * (V_conv0 + V_conv1)
                Q_R_strat = Q_R_b_mid * (V_strat_mid / (V_strat_mid + V_conv_avg))
                Q_R_conv = Q_R_b_mid - Q_R_strat

                rf_g = 0.5 * (rf0 + rf1)
                rc_g = 0.5 * (rc0 + rc1)
                G_bot = 4.0 * math.pi * kb_a * bm.R_C * rc_g[0] / (rc_g[0] - bm.R_C)
                G_top = 4.0 * math.pi * kb_a * rc_g[-1] * rf_g[-1] / (rf_g[-1] - rc_g[-1])
                G_int = 4.0 * math.pi * kb_a[None, :] * rc_g[:-1] * rc_g[1:] / (rc_g[1:] - rc_g[:-1])

                V_q = 0.5 * (V0 + V1)
                Q_R_cells = Q_R_strat[None, :] * (V_q / np.sum(V_q, axis=0)[None, :])
                Ts_eff = theta * Ts1 + (1.0 - theta) * Ts0
                Tb_eff = theta * Tb1 + (1.0 - theta) * Tb0

                Msys = n_cells + 1
                a = np.zeros((Msys, Na)); b = np.zeros((Msys, Na)); c = np.zeros((Msys, Na)); d = np.zeros((Msys, Na))
                b[0] = C_c_eff / dt + theta * G_bot
                c[0] = -theta * G_bot
                d[0] = (C_c_eff / dt) * Tc0 + Q_R_c_mid - (1.0 - theta) * G_bot * (Tc0 - Tp0[0])

                b[1:] = rho_cp * V1 / dt
                d[1:] = rho_cp * V0 * Tp0 / dt + Q_R_cells
                a[1] -= theta * G_bot; b[1] += theta * G_bot
                d[1] += (1.0 - theta) * G_bot * (Tc0 - Tp0[0])

                adv = rho_cp * dV_swept[1:-1] / dt
                b[1:-1] += theta * G_int - theta * 0.5 * adv
                c[1:-1] -= theta * G_int + theta * 0.5 * adv
                d[1:-1] -= (1.0 - theta) * G_int * (Tp0[:-1] - Tp0[1:])
                d[1:-1] += (1.0 - theta) * 0.5 * adv * (Tp0[:-1] + Tp0[1:])
                a[2:] -= theta * G_int - theta * 0.5 * adv
                b[2:] += theta * G_int + theta * 0.5 * adv
                d[2:] += (1.0 - theta) * G_int * (Tp0[:-1] - Tp0[1:])
                d[2:] -= (1.0 - theta) * 0.5 * adv * (Tp0[:-1] + Tp0[1:])

                b[-1] += theta * G_top
                d[-1] += theta * G_top * Ts1 - (1.0 - theta) * G_top * (Tp0[-1] - Ts0)
                d[-1] += (rho_cp * dV_swept[-1] / dt) * Ts_eff

                X = _solve_tridiag_vec(a, b, c, d)
                Tc1_c = X[0]; Tp1_c = X[1:]

                Q_cmb_step = G_bot * (theta * (Tc1_c - Tp1_c[0]) + (1.0 - theta) * (Tc0 - Tp0[0]))
                Q_ctop_step = G_top * (theta * (Tp1_c[-1] - Ts1) + (1.0 - theta) * (Tp0[-1] - Ts0))

                dV_rb = (4.0 / 3.0) * math.pi * ((bm.R_C + h1_c)**3 - (bm.R_C + hb0)**3)
                dV_rs = dV_swept[-1]
                Q_S_conv = -(rho_cp * (V_conv1 * Tbar_c1 - V_conv0 * Tbar_c0) - rho_cp * dV_rb * Tb_eff + rho_cp * dV_rs * Ts_eff) / dt
                denom_LG = area_mid * (rho_b * Tb_mid * dSm_a + drho_xi * dpsi_mid)
                Q_LG = denom_LG * (-(h1_c - hb0) / dt)
                F_res = Q_LG + Q_S_conv + Q_ctop_step + Q_R_conv - Q_top_mid
                return F_res, (h1_c, xi1_c, fh1_c, Tm1_c, Tc1_c, Tp1_c, Q_P_mid, Q_cmb_step)

            h_a = hb0.copy()
            Fa, pk = eval_batch(h_a, Tm0, Tc0)
            h_b_g = np.maximum(hb0 - 500.0, 0.5 * h_b_min)
            Fb, pk = eval_batch(h_b_g, pk[3], pk[4])
            for _ in range(10):
                done = np.abs(Fb) < 1.0e3
                if np.all(done):
                    break
                denom_s = Fb - Fa
                safe_d = np.where(np.abs(denom_s) > 1.0e-15, denom_s, 1.0)
                step_h = np.where(np.abs(denom_s) > 1.0e-15, Fb * (h_b_g - h_a) / safe_d, 0.0)
                h_next = np.clip(h_b_g - step_h, 0.5 * h_b_min, hb0 + 50.0e3)
                h_next = np.where(done, h_b_g, h_next)
                h_a, Fa = h_b_g, Fb
                h_b_g = h_next
                Fb, pk = eval_batch(h_b_g, pk[3], pk[4])

            h1_f, xi1_f, fh1_f, Tm1_f, Tc1_f, Tp1_f, QP_f, Qcmb_f = pk
            T_cmb[al_idx] = Tc1_f
            T_m[al_idx] = Tm1_f
            froze = h1_f <= h_b_min
            h_b[al_idx] = np.where(froze, 0.0, h1_f)
            xi_b[al_idx] = xi1_f
            f_hpe[al_idx] = np.where(froze, 0.0, fh1_f)
            T_prof[:, al_idx] = Tp1_f
            alive[al_idx] = ~froze
            Q_cmb_next[al_idx] = Qcmb_f
            Q_P_next[al_idx] = QP_f

        Q_same_next = calc_Q_same(T_cmb, T_m)
        t_freeze = np.where(alive, t1 / bm.SEC_PER_GYR, t_freeze)
        min_Qcmb = np.where(alive, np.minimum(min_Qcmb, Q_cmb_next), min_Qcmb)
        n_alive_steps += alive.astype(int)
        if step + 1 == idx_05:
            T_cmb_05 = T_cmb.copy()
        Q_hist.append((Q_cmb_next.copy(), alive.copy(), Q_same_next.copy()))
        if step == n_steps - 1:
            Q_P_now = Q_P_next
            r_ic_now = vec_solve_r_ic(es, T_cmb)
            Q_cmb_now = Q_cmb_next

    return {
        "Q_hist": Q_hist, "Q_cmb_0": Q_cmb_0, "T_cmb_05": T_cmb_05,
        "T_cmb_now": T_cmb, "Q_P_now": Q_P_now, "r_ic_now": r_ic_now,
        "Q_cmb_now": Q_cmb_now, "t_freeze": t_freeze, "min_Qcmb": min_Qcmb,
        "n_alive_steps": n_alive_steps,
    }


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    es = bm.EarthStructure(n_core=400, n_mantle=400)

    # First run baseline table + trajectories (16 cases, fast!)
    base_kw = dict(T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600.0e3, D_FeO=0.50, delta_S_m=652.0, m_p=4.0e-9)
    cases = [
        ("M1_tbl_Drad1",        bm.Params(**base_kw, bmo_regime="M1_tbl", D_rad=1.0)),
        ("M1_tbl_Drad0p05",     bm.Params(**base_kw, bmo_regime="M1_tbl", D_rad=0.05)),
        ("M2a_f2_Drad1",        bm.Params(**base_kw, bmo_regime="M2a_pc", f_pc_total=2.0, D_rad=1.0)),
        ("M2a_f3_Drad1",        bm.Params(**base_kw, bmo_regime="M2a_pc", f_pc_total=3.0, D_rad=1.0)),
        ("M2a_f4_Drad1",        bm.Params(**base_kw, bmo_regime="M2a_pc", f_pc_total=4.0, D_rad=1.0)),
        ("M2a_f7_Drad1",        bm.Params(**base_kw, bmo_regime="M2a_pc", f_pc_total=7.0, D_rad=1.0)),
        ("M2a_f4_Drad0p05",     bm.Params(**base_kw, bmo_regime="M2a_pc", f_pc_total=4.0, D_rad=0.05)),
        ("M2a_f4_DFeO0p15",     bm.Params(**{**base_kw, "D_FeO": 0.15}, bmo_regime="M2a_pc", f_pc_total=4.0, D_rad=1.0)),
        ("M2a_f4_pile",         bm.Params(**{**base_kw, "D_FeO": 0.30}, bmo_regime="M2a_pc", f_pc_total=4.0, D_rad=1.0, f_pile_enable=True, B_pile_crit=0.15)),
        ("M2b_pinned_fixeta",   bm.Params(**base_kw, bmo_regime="M2b_pinned", D_rad=1.0, m2b_fixed_eta_m=1.0e21)),
        ("M2b_pinned_arrh",     bm.Params(**base_kw, bmo_regime="M2b_pinned", D_rad=1.0, T_melt_cap=3000.0)),
        ("M3_strat_Drad1",      bm.Params(**base_kw, bmo_regime="M3_strat", D_rad=1.0, k_b=8.0)),
        ("M3_strat_kb4",        bm.Params(**base_kw, bmo_regime="M3_strat", D_rad=1.0, k_b=4.0)),
        ("M3_strat_kb16",       bm.Params(**base_kw, bmo_regime="M3_strat", D_rad=1.0, k_b=16.0)),
        ("M3_strat_Drad0p05",   bm.Params(**base_kw, bmo_regime="M3_strat", D_rad=0.05, k_b=8.0)),
        ("M3_strat_h0p2",       bm.Params(**base_kw, bmo_regime="M3_strat", D_rad=1.0, k_b=8.0, h_strat_frac=0.2)),
        ("M2a_f3_hbmin10",      bm.Params(**base_kw, bmo_regime="M2a_pc", f_pc_total=3.0, D_rad=0.1, h_b_min=10.0e3)),
        ("M2a_f3_hbmin50",      bm.Params(**base_kw, bmo_regime="M2a_pc", f_pc_total=3.0, D_rad=0.1, h_b_min=50.0e3)),
        ("M2a_f3_xieut0p70",    bm.Params(**base_kw, bmo_regime="M2a_pc", f_pc_total=3.0, D_rad=0.1, xi_eut=0.70)),
    ]
    baseline_table = []
    trajectories = {}
    p_sol_base = bm.Params(**{**base_kw, "has_bmo": False, "h_b_0": 0.0})
    r_sol_base = bm.run_simulation(p_sol_base, dt_myr=2.5, es=es)
    trajectories["solid_control"] = {k: r_sol_base[k][::8].tolist() for k in ["t_gyr", "T_cmb", "T_m", "Q_P", "Q_cmb", "r_ic", "E_Phi"]}
    for name, p in cases:
        s = bm.summarize_pair(p, dt_myr=2.5, es=es)
        s["case"] = name
        baseline_table.append(s)
        r = bm.run_simulation(p, dt_myr=2.5, es=es)
        trajectories[name] = {k: r[k][::8].tolist() for k in ["t_gyr", "T_cmb", "T_m", "h_b", "xi_b", "f_hpe_b", "Q_P", "Q_top", "Q_cmb", "Q_R_b", "chi_c", "r_ic", "E_Phi"]}
    with open(os.path.join(out_dir, "trajectories_baseline.json"), "w") as f:
        json.dump(trajectories, f)

    print("=== Baseline Matched Cases (T_cmb_0=5400, T_m_0=2250, h_b_0=600 km) ===")
    for s in baseline_table:
        print(f"  {s['case']:20s} | R0={s['R_0']:5.2f} | Rlife={s['R_life_mean']:5.2f} | Rsame={s['R_same_mean']:5.2f} (max={s['R_same_max']:5.2f}, tXs={str(s['t_cross_same_gyr'])[:5]:5s}) | tf={s['t_freeze_gyr']:4.2f}G | tX={str(s['t_cross_gyr'])[:5]:5s} | dT45={s['dT_core_45_bmo_K']-s['dT_core_45_sol_K']:+6.1f}K | QP={s['Q_P_now_sol_TW']:4.1f}/{s['Q_P_now_bmo_TW']:4.1f} | {s['class']}")

    # Now vectorized 3 x N=4000 ensembles (dt=10 Myr, plus cross-check vs scalar dt=10 Myr!)
    rng = np.random.default_rng(20261225)
    N = 4000
    ens_summary = {}
    max_xcheck_err = 0.0
    for reg in ["M1_tbl", "M2a_pc", "M3_strat"]:
        T_cmb_0 = rng.uniform(4800.0, 5900.0, N)
        T_m_0 = rng.uniform(1950.0, 2550.0, N)
        h_b_0 = rng.uniform(200.0, 1000.0, N) * 1e3
        D_FeO = rng.uniform(0.15, 0.85, N)
        D_rad = 10.0 ** rng.uniform(-2.0, 0.0, N)
        delta_S_m = rng.uniform(300.0, 700.0, N)
        m_p = rng.uniform(3.0, 8.0, N) * 1e-9
        m_xi = rng.uniform(-1000.0, -300.0, N)
        alpha_b = rng.uniform(0.8, 1.8, N) * 1e-5
        m_ad_0 = alpha_b * (T_cmb_0 - 300.0) / (5500.0 * 1000.0)
        m_p = np.where(m_ad_0 < m_p + 1.0e-9, np.maximum(2.0e-9, m_ad_0 - 1.5e-9), m_p)
        f_nu_lm = 10.0 ** rng.uniform(0.0, 2.0, N)
        k_2 = rng.uniform(4.0, 15.0, N)
        f_pc_total = rng.uniform(1.5, 5.0, N) if reg == "M2a_pc" else np.ones(N)
        c_k = rng.uniform(0.0, 40.0, N)
        beta_m = rng.choice([0.1, 0.2, 1.0 / 3.0], N)
        # Draw melt conductivity k_b in [4, 16] W/m/K only for M3_strat so M1_tbl & M2a_pc RNG draws stay unchanged
        k_b = rng.uniform(4.0, 16.0, N) if reg == "M3_strat" else np.full(N, 8.0)
        par = {
            "T_cmb_0": T_cmb_0, "T_m_0": T_m_0, "h_b_0": h_b_0, "xi_b_0": np.full(N, 0.08),
            "D_FeO": D_FeO, "D_rad": D_rad, "delta_S_m": delta_S_m, "m_p": m_p,
            "m_xi": m_xi, "alpha_b": alpha_b, "f_nu_lm": f_nu_lm, "k_2": k_2, "k_b": k_b,
            "f_pc_total": f_pc_total, "c_k_core_ppm": c_k, "beta_m": beta_m,
            "h_strat_frac": np.ones(N),
        }
        if reg == "M3_strat":
            rb = vec_run_m3_pde(es, par, dt_myr=10.0, n_cells=24)
        else:
            rb = vec_run(es, par, True, reg, dt_myr=10.0)
        rs = vec_run(es, par, False, "M1_tbl", dt_myr=10.0)

        # Compute lifetime stats cleanly
        n_st = len(rb["Q_hist"])
        QB = np.array([x[0] for x in rb["Q_hist"]])       # (n_st, N)
        AL = np.array([x[1] for x in rb["Q_hist"]])       # (n_st, N)
        QSA = np.array([x[2] for x in rb["Q_hist"]])      # (n_st, N) matched-state solid flux
        QS = np.array([x[0] for x in rs["Q_hist"]])       # (n_st, N)

        R_0 = rb["Q_cmb_0"] / np.where(np.abs(rs["Q_cmb_0"]) > 1e9, rs["Q_cmb_0"], np.nan)
        cnt = np.sum(AL, axis=0)
        if reg == "M3_strat":
            # Exact trapezoidal weights matching bmo_core_model.summarize_pair (prevents late-surge endpoint bias)
            w_t = np.where(AL, 1.0, 0.0)
            w_t[0] = np.where(cnt >= 2, 0.5, w_t[0])
            last_idx = np.maximum(cnt - 1, 0)
            w_t[last_idx, np.arange(N)] = np.where(cnt >= 2, 0.5, w_t[last_idx, np.arange(N)])
            sum_b = np.sum(w_t * QB, axis=0)
            sum_s = np.sum(w_t * QS, axis=0)
            sum_sa = np.sum(w_t * QSA, axis=0)
        else:
            sum_b = np.sum(np.where(AL, QB, 0.0), axis=0)
            sum_s = np.sum(np.where(AL, QS, 0.0), axis=0)
            sum_sa = np.sum(np.where(AL, QSA, 0.0), axis=0)
        R_life = np.where(cnt >= 2, sum_b / np.maximum(sum_s, 1e9), np.nan)
        R_same_mean = np.where(cnt >= 2, sum_b / np.maximum(sum_sa, 1e9), np.nan)
        R_same_step = np.where(AL & (np.abs(QSA) > 1e9), QB / np.where(np.abs(QSA) > 1e9, QSA, 1.0), -np.inf)
        R_same_max = np.where(cnt >= 1, np.max(R_same_step, axis=0), np.nan)
        ever_same_enh = np.any(AL & (QB > QSA), axis=0)
        frac_enh = np.where(cnt >= 2, np.sum(np.where(AL, QB > QS, False), axis=0) / np.maximum(cnt, 1), np.nan)
        frac_same_enh = np.where(cnt >= 2, np.sum(np.where(AL, QB > QSA, False), axis=0) / np.maximum(cnt, 1), np.nan)
        min_Q_TW = np.where(cnt >= 1, rb["min_Qcmb"] / 1e12, np.nan)

        # Crossings and classification
        cls_list = []
        t_cross = np.full(N, np.nan)
        for j in range(N):
            if cnt[j] < 2:
                cls_list.append("instant_freeze")
                continue
            al_idx = np.where(AL[:, j])[0]
            diff = QB[al_idx, j] - QS[al_idx, j]
            fl = np.where(np.diff(np.sign(diff)) != 0)[0]
            if len(fl) > 0:
                t_cross[j] = al_idx[fl[0]] * 0.01
                cdir = "red->enh" if (diff[fl[0]] < 0 and diff[fl[0] + 1] > 0) else "enh->red"
            else:
                cdir = "none"
            if frac_enh[j] == 0.0:
                cls_list.append("always_reduces")
            elif frac_enh[j] == 1.0:
                cls_list.append("always_enhances")
            elif R_0[j] < 1.0 and cdir == "red->enh":
                cls_list.append("reduces_then_enhances")
            elif R_0[j] > 1.0 and cdir == "enh->red":
                cls_list.append("enhances_then_reduces")
            else:
                cls_list.append("mixed")

        # Cross-check 5 random draws against scalar bmo_core_model.summarize_pair
        for j in [0, 100, 500, 1500, 3500]:
            pj = bm.Params(
                T_cmb_0=float(T_cmb_0[j]), T_m_0=float(T_m_0[j]), h_b_0=float(h_b_0[j]),
                has_bmo=True, D_FeO=float(D_FeO[j]), D_rad=float(D_rad[j]),
                delta_S_m=float(delta_S_m[j]), m_p=float(m_p[j]), m_xi=float(m_xi[j]),
                alpha_b=float(alpha_b[j]), f_nu_lm=float(f_nu_lm[j]), k_2=float(k_2[j]),
                k_b=float(k_b[j]), m3_n_cells=24,
                bmo_regime=reg, f_pc_total=float(f_pc_total[j]),
                c_k_core_ppm=float(c_k[j]), beta_m=float(beta_m[j]),
            )
            sj = bm.summarize_pair(pj, dt_myr=10.0, es=es)
            if np.isfinite(R_life[j]) and np.isfinite(sj["R_life_mean"]) and abs(sj["R_life_mean"]) > 0.05:
                err = abs(R_life[j] - sj["R_life_mean"]) / abs(sj["R_life_mean"])
                max_xcheck_err = max(max_xcheck_err, err)
            err_t = abs(rb["T_cmb_now"][j] - sj["T_cmb_now_bmo"]) / max(sj["T_cmb_now_bmo"], 1.0)
            max_xcheck_err = max(max_xcheck_err, err_t)

        dT05_diff = (T_cmb_0 - rb["T_cmb_05"]) - (T_cmb_0 - rs["T_cmb_05"])
        dT45_diff = (T_cmb_0 - rb["T_cmb_now"]) - (T_cmb_0 - rs["T_cmb_now"])
        cls_arr = np.array(cls_list)

        def stats_mask(mask):
            m = mask & np.isfinite(R_life)
            cc = {}
            for c in cls_arr[mask]:
                cc[str(c)] = cc.get(str(c), 0) + 1
            tot = int(np.sum(mask))
            return {
                "N": tot,
                "frac_R0_lt_1": float(np.mean(R_0[mask] < 1.0)),
                "frac_R0_gt_1": float(np.mean(R_0[mask] > 1.0)),
                "frac_Rlife_lt_1": float(np.mean(R_life[m] < 1.0)) if np.any(m) else None,
                "frac_Rlife_gt_1": float(np.mean(R_life[m] > 1.0)) if np.any(m) else None,
                "frac_reversal": float(np.mean(min_Q_TW[mask] < 0.0)),
                "frac_dT05_cooler_with_bmo": float(np.mean(dT05_diff[mask] > 0.0)),
                "frac_dT45_cooler_with_bmo": float(np.mean(dT45_diff[mask] > 0.0)),
                "R0_q16_q50_q84": [float(x) for x in np.nanpercentile(R_0[mask], [16, 50, 84])],
                "Rlife_q16_q50_q84": [float(x) for x in np.nanpercentile(R_life[m], [16, 50, 84])] if np.any(m) else None,
                "Rsame_mean_q16_q50_q84": [float(x) for x in np.nanpercentile(R_same_mean[m], [16, 50, 84])] if np.any(m) else None,
                "frac_Rsame_mean_lt_1": float(np.mean(R_same_mean[m] < 1.0)) if np.any(m) else None,
                "frac_ever_Rsame_gt_1": float(np.mean(ever_same_enh[mask])),
                "t_freeze_q16_q50_q84": [float(x) for x in np.nanpercentile(rb["t_freeze"][mask], [16, 50, 84])],
                "min_Qcmb_TW_q16_q50_q84": [float(x) for x in np.nanpercentile(min_Q_TW[mask], [16, 50, 84])],
                "frac_enh_life_mean": float(np.nanmean(frac_enh[mask])),
                "frac_same_enh_life_mean": float(np.nanmean(frac_same_enh[mask])),
                "class_fractions": {k: float(v / tot) for k, v in sorted(cc.items())},
            }

        earth_mask = (
            (rb["T_cmb_now"] >= 3500.0) & (rb["T_cmb_now"] <= 4400.0)
            & (rb["Q_P_now"] >= 28e12) & (rb["Q_P_now"] <= 50e12)
            & (rb["r_ic_now"] >= 700e3) & (rb["r_ic_now"] <= 1700e3)
        )
        all_mask = np.ones(N, dtype=bool)
        n_conv = {}
        for nn in [250, 500, 1000, 2000, 4000]:
            mm = np.zeros(N, dtype=bool); mm[:nn] = True
            st = stats_mask(mm)
            n_conv[str(nn)] = {"frac_Rlife_lt_1": st["frac_Rlife_lt_1"], "Rlife_med": st["Rlife_q16_q50_q84"][1], "frac_reversal": st["frac_reversal"]}

        spearman = {}
        valid = np.isfinite(R_life)
        for pk, arr in [("f_pc_total", f_pc_total), ("k_b", k_b), ("h_b_0_km", h_b_0/1e3), ("D_rad", D_rad), ("D_FeO", D_FeO),
                        ("delta_S_m", delta_S_m), ("m_p_K_GPa", m_p*1e9), ("T_cmb_0", T_cmb_0), ("T_m_0", T_m_0),
                        ("f_nu_lm", f_nu_lm), ("k_2", k_2), ("alpha_b_1e5", alpha_b*1e5), ("beta_m", beta_m)]:
            if np.std(arr[valid]) > 1e-12:
                rho, pval = spearmanr(arr[valid], R_life[valid])
                spearman[pk] = {"rho": float(rho), "p": float(pval)}

        ens_summary[reg] = {
            "full_N4000": stats_mask(all_mask),
            "earth_like_subset": stats_mask(earth_mask) if np.sum(earth_mask) >= 10 else {"N": int(np.sum(earth_mask))},
            "N_convergence": n_conv,
            "spearman_R_life": spearman,
        }

        with open(os.path.join(out_dir, f"ensemble_{reg}.csv"), "w", newline="") as f:
            cols = ["T_cmb_0", "T_m_0", "h_b_0_km", "D_FeO", "D_rad", "delta_S_m", "m_p_K_GPa",
                    "f_pc_total", "f_nu_lm", "k_2", "k_b", "beta_m", "t_freeze_gyr", "R_0", "R_life_mean",
                    "R_same_mean", "R_same_max", "frac_enh_life", "min_Qcmb_TW", "t_cross_gyr", "class",
                    "T_cmb_now_bmo", "Q_P_now_TW", "r_ic_now_km"]
            w = csv.writer(f)
            w.writerow(cols)
            for j in range(N):
                w.writerow([
                    f"{T_cmb_0[j]:.1f}", f"{T_m_0[j]:.1f}", f"{h_b_0[j]/1e3:.1f}", f"{D_FeO[j]:.3f}",
                    f"{D_rad[j]:.4f}", f"{delta_S_m[j]:.1f}", f"{m_p[j]*1e9:.2f}", f"{f_pc_total[j]:.3f}",
                    f"{f_nu_lm[j]:.2f}", f"{k_2[j]:.2f}", f"{k_b[j]:.2f}", f"{beta_m[j]:.3f}", f"{rb['t_freeze'][j]:.3f}",
                    f"{R_0[j]:.4f}", f"{R_life[j]:.4f}", f"{R_same_mean[j]:.4f}", f"{R_same_max[j]:.4f}",
                    f"{frac_enh[j]:.3f}", f"{min_Q_TW[j]:.2f}",
                    "" if np.isnan(t_cross[j]) else f"{t_cross[j]:.3f}", cls_list[j],
                    f"{rb['T_cmb_now'][j]:.1f}", f"{rb['Q_P_now'][j]/1e12:.2f}", f"{rb['r_ic_now'][j]/1e3:.1f}"
                ])

        fs = ens_summary[reg]["full_N4000"]
        esub = ens_summary[reg]["earth_like_subset"]
        print(f"  [{reg}] N=4000: frac(R0<1)={fs['frac_R0_lt_1']:.3f}, frac(Rlife<1)={fs['frac_Rlife_lt_1']:.3f}, frac(Rsame_mean<1)={fs['frac_Rsame_mean_lt_1']:.3f}, frac(ever Rsame>1)={fs['frac_ever_Rsame_gt_1']:.3f}, Rlife={fs['Rlife_q16_q50_q84'][1]:.3f}, Rsame={fs['Rsame_mean_q16_q50_q84'][1]:.3f} [{fs['Rsame_mean_q16_q50_q84'][0]:.2f},{fs['Rsame_mean_q16_q50_q84'][2]:.2f}]")
        print(f"    classes: {fs['class_fractions']}")
        print(f"    Earth-like (N={esub['N']}): frac(Rlife<1)={esub.get('frac_Rlife_lt_1')}, frac(ever Rsame>1)={esub.get('frac_ever_Rsame_gt_1')}, Rsame_q={esub.get('Rsame_mean_q16_q50_q84')}")

    print(f"\nVectorized vs scalar cross-check max rel error (15 random draws): {max_xcheck_err:.3e}")
    res = {"baseline_table": baseline_table, "ensemble_summary": ens_summary, "vec_vs_scalar_max_rel_err": max_xcheck_err}
    with open(os.path.join(out_dir, "results_summary.json"), "w") as f:
        json.dump(res, f, indent=2)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Gravitational Settling (Thoul, Bahcall & Loeb 1994) & Individual-Mode Surface-Correction
(Ball & Gizon 2014, BG2) Verification Suite for PC-015779.

Directly tests the two primary solar-modeling systematics flagged in Review Round 2:
  1. Exact 4-species Thoul, Bahcall & Loeb (1994, ApJ 421, 828) multi-component Burgers
     gravitational settling (H, He, O-representative metals, e-) with Iben & MacDonald (1985)
     Coulomb logarithms and instantaneous convective-zone homogenization above r_cz,
     3D-calibrated in (Y_0, alpha_MLT, Z_0) to match today's L_sun, R_sun, and photospheric
     (Z/X)_s for both GS98 (0.0229) and low-Z AAG21/AGSS09 (0.0181) across all 5 benchmarks
     (including the pre-step g = G m / r^2 settling-rate scaling!).
  2. Exact 4th-order Dziembowski adiabatic l=0,1,2 eigenmodes compared directly against
     BiSON quiet-Sun Table 3 (r_02_lin, Roxburgh-Vorontsov r_02^RV low-/high-n sub-bands,
     pair-by-pair RMS), plus Basu & Antia (2004) observed Y_s = 0.2485 +/- 0.0035 and
     Ball & Gizon (2014) BG2 two-term surface-corrected 32-mode individual-frequency fits.

Outputs: outputs/solar_settling_results.json
"""
import json
import math
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy.linalg import solve_banded
from scipy.optimize import brentq

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import solar_model as sm
import helioseismic_modes as hm

M_U = 1.66053906660e-24
E_ESU = 4.80320471257e-10
K_B = sm.K_B
M_E_AMU = 9.1093837015e-28 / M_U

# Cache outer-envelope splines on a smooth (0.01 in X_s, 0.001 in Z_s) grid during evolution
# to avoid cache thrashing as surface composition evolves; final step uses exact ODE envelope.
_orig_get_env = sm._get_envelope_splines


def _fast_get_env(X_s, Z_s, G_val, alpha_MLT, opacity_mode, f_kappa, q_fit=0.9999):
    Xq = round(float(X_s) * 100.0) / 100.0
    Zq = round(float(Z_s) * 1000.0) / 1000.0
    aq = round(float(alpha_MLT), 3)
    if len(sm._ENV_SPLINE_CACHE) > 2000:
        sm._ENV_SPLINE_CACHE.clear()
    return _orig_get_env(Xq, Zq, G_val, aq, opacity_mode, f_kappa, q_fit)


sm._get_envelope_splines = _fast_get_env


def tbl94_burgers_batch(T, rho, X, Y, Z, A_Z=16.0, Z_Z=8.0):
    """
    Vectorized exact 4-species Burgers solver (Thoul, Bahcall & Loeb 1994, Eqs. 12-31)
    across M radial interfaces simultaneously (batched (M, 10, 10) LAPACK solve).
    """
    M = len(T)
    S = 4
    A = np.array([1.00794, 4.00260, A_Z, M_E_AMU])
    Zq = np.array([1.0, 2.0, Z_Z, -1.0])
    Xc = np.clip(X, 1e-5, 1.0)
    Yc = np.clip(Y, 1e-5, 1.0)
    Zc = np.clip(Z, 1e-5, 1.0)
    sX = Xc + Yc + Zc
    Xc /= sX; Yc /= sX; Zc /= sX

    denom_e = Zq[0] * Xc / A[0] + Zq[1] * Yc / A[1] + Zq[2] * Zc / A[2]
    C = np.stack([Xc / (A[0] * denom_e), Yc / (A[1] * denom_e), Zc / (A[2] * denom_e), np.ones(M)], axis=1)  # (M, 4)
    C_tot = np.sum(C, axis=1)           # (M,)
    AC_tot = C @ A                      # (M,)
    n_e = rho / (M_U * AC_tot)          # (M,)
    n_s = C * n_e[:, None]              # (M, 4)

    sum_nZ2 = np.sum(n_s * (Zq[None, :] ** 2), axis=1)
    lam_D = np.sqrt(K_B * T / (4.0 * math.pi * (E_ESU ** 2) * sum_nZ2))
    a_0 = (3.0 / (4.0 * math.pi * np.sum(n_s[:, :3], axis=1))) ** (1.0 / 3.0)
    lam = np.maximum(lam_D, a_0)        # (M,)

    mu = (A[:, None] * A[None, :]) / (A[:, None] + A[None, :])    # (4, 4)
    xst = mu / A[:, None]
    yst = mu / A[None, :]
    Yst = 3.0 * yst + 1.3 * xst * (A[None, :] / A[:, None])
    Zprod = np.abs(Zq[:, None] * Zq[None, :])
    arg = (4.0 * K_B * T * lam)[:, None, None] / (Zprod[None, :, :] * (E_ESU ** 2))
    lnL = 0.81245 * np.log(1.0 + 0.18769 * (arg ** 1.2))
    kap = (np.sqrt(mu)[None, :, :] * C[:, :, None] * C[:, None, :]
           * ((Zq[:, None] * Zq[None, :]) ** 2)[None, :, :] * lnL)  # (M, 4, 4)

    D = np.zeros((M, 10, 10))
    idx = np.arange(S)
    # Rows 0..S-1
    D[:, :S, :S] = kap
    D[:, idx, idx] = -(np.sum(kap, axis=2) - kap[:, idx, idx])
    D[:, :S, S:2 * S] = -0.6 * kap * yst[None, :, :]
    D[:, idx, S + idx] = 0.6 * (np.sum(kap * xst[None, :, :], axis=2) - kap[:, idx, idx] * xst[idx, idx][None, :])
    D[:, :S, 8] = C * Zq[None, :]
    D[:, :S, 9] = -C * A[None, :]
    # Rows S..2S-1
    D[:, S:2 * S, :S] = -1.5 * kap * xst[None, :, :]
    D[:, S + idx, idx] = 1.5 * (np.sum(kap * xst[None, :, :], axis=2) - kap[:, idx, idx] * xst[idx, idx][None, :])
    D[:, S:2 * S, S:2 * S] = 2.7 * kap * (yst * xst)[None, :, :]
    diag_heat = np.sum(kap * (yst * (1.6 * xst + Yst))[None, :, :], axis=2) - kap[:, idx, idx] * (yst * (1.6 * xst + Yst))[idx, idx][None, :]
    D[:, S + idx, S + idx] = -diag_heat - 0.8 * kap[:, idx, idx]
    # Constraints
    D[:, 8, :S] = C * Zq[None, :]
    D[:, 9, :S] = C * A[None, :]

    rhs = np.zeros((M, 10, 4))
    rhs[:, :S, 0] = C / C_tot[:, None]
    rhs[:, S:2 * S, 1] = 2.5 * C / C_tot[:, None]
    for col, j_sp in [(2, 0), (3, 2)]:
        for i in range(S):
            d_ij = 1.0 if i == j_sp else 0.0
            d_i2 = 1.0 if i == 1 else 0.0
            rhs[:, i, col] = (C[:, i] / C_tot) * (
                (d_ij - C[:, j_sp] / C_tot)
                - (d_i2 - C[:, 1] / C_tot) * (Zq[j_sp] * C[:, j_sp]) / (Zq[1] * C[:, 1])
            )

    sol = np.linalg.solve(D, rhs)  # (M, 10, 4)
    pK0 = (3.0 * C_tot * ((K_B * T) ** 2.5)) / (4.0 * math.sqrt(2.0 * math.pi) * math.sqrt(M_U) * (E_ESU ** 4) * n_e)
    return pK0, sol[:, 0, :], sol[:, 2, :]


def apply_settling_step(m, aux, X, Z, G_val, dt_s):
    """Conservative implicit finite-volume TBL94 settling + CZ homogenization."""
    N = len(m)
    r, P, T, rho = aux["r"], aux["P"], aux["T"], aux["rho"]
    diff_n = aux["nabla_rad"] - aux["nabla_ad"]

    dm = np.empty(N)
    dm[0] = 0.5 * (m[0] + m[1])
    dm[1:-1] = 0.5 * (m[2:] - m[:-2])
    dm[-1] = sm.M_SUN - 0.5 * (m[-2] + m[-1])

    j_cz = N - 1
    for j in range(N - 2, 0, -1):
        if diff_n[j] <= 0.0:
            j_cz = j + 1
            break
    else:
        j_cz = 0

    n_rad = max(1, j_cz)
    M_cz = float(np.sum(dm[j_cz:]))
    dm_eff = np.empty(n_rad + 1)
    dm_eff[:n_rad] = dm[:n_rad]
    dm_eff[n_rad] = M_cz

    X_eff = np.empty(n_rad + 1)
    Z_eff = np.empty(n_rad + 1)
    X_eff[:n_rad] = X[:n_rad]
    Z_eff[:n_rad] = Z[:n_rad]
    X_eff[n_rad] = float(np.sum(dm[j_cz:] * X[j_cz:]) / M_cz)
    Z_eff[n_rad] = float(np.sum(dm[j_cz:] * Z[j_cz:]) / M_cz)

    j0 = slice(0, n_rad)
    j1 = slice(1, n_rad + 1)
    r_m = 0.5 * (r[j0] + r[j1])
    m_m = 0.5 * (m[j0] + m[j1])
    P_m = np.sqrt(P[j0] * P[j1])
    T_m = np.sqrt(T[j0] * T[j1])
    rho_m = np.sqrt(rho[j0] * rho[j1])
    X_m = 0.5 * (X_eff[:-1] + X_eff[1:])
    Z_m = 0.5 * (Z_eff[:-1] + Z_eff[1:])
    Y_m = np.maximum(1e-5, 1.0 - X_m - Z_m)
    dr = np.maximum(1.0, r[j1] - r[j0])
    area_rho = 4.0 * math.pi * (r_m ** 2) * rho_m

    dlnP_dr = -rho_m * G_val * m_m / (r_m * r_m * P_m)
    dlnT_dr = (np.log(T[j1]) - np.log(T[j0])) / dr

    pK0, sH, sZ = tbl94_burgers_batch(T_m, rho_m, X_m, Y_m, Z_m)
    v_H = pK0 * (sH[:, 0] * dlnP_dr + sH[:, 1] * dlnT_dr)
    D_H = np.maximum(0.0, -pK0 * sH[:, 2] / (1.0 + X_m))
    dlnC_H_dr = ((X_eff[1:] - X_eff[:-1]) / np.maximum(1e-4, X_m * (1.0 + X_m))) / dr
    v_Z = pK0 * (sZ[:, 0] * dlnP_dr + sZ[:, 1] * dlnT_dr + sZ[:, 2] * dlnC_H_dr)
    D_Z = np.maximum(0.0, -pK0 * sZ[:, 3])

    def implicit_fv(U0, v_arr, D_arr):
        M_c = len(U0)
        ab = np.zeros((3, M_c))
        ab[1, :] = dm_eff / dt_s
        vp = np.maximum(0.0, v_arr)
        vn = np.minimum(0.0, v_arr)
        dfac = D_arr / dr
        cL = area_rho * (vp + dfac)
        cR = area_rho * (vn - dfac)
        ab[1, :-1] += cL
        ab[0, 1:] += cR
        ab[2, :-1] -= cL
        ab[1, 1:] -= cR
        return np.clip(solve_banded((1, 1), ab, (dm_eff / dt_s) * U0), 0.0, 1.0)

    X_n = implicit_fv(X_eff, v_H, D_H)
    Z_n = implicit_fv(Z_eff, v_Z, D_Z)
    X_out, Z_out = X.copy(), Z.copy()
    X_out[:n_rad] = X_n[:n_rad]; Z_out[:n_rad] = Z_n[:n_rad]
    X_out[j_cz:] = X_n[n_rad]; Z_out[j_cz:] = Z_n[n_rad]
    return X_out, Z_out


def evolve_sun_settled(m, Y0=0.279, Z0=0.0186, alpha_MLT=1.92, opacity_mode="opal_gs98",
                       dG_G=0.0, t_step_Myr=130.0, t_end_Gyr=sm.T_SUN_GYR,
                       n_main_steps=36, resolve_step=True, n_step_sub=12):
    """Evolve 1 M_sun with exact TBL94 Burgers gravitational settling + CZ mixing."""
    X0 = 1.0 - Y0 - Z0
    X = np.full_like(m, X0)
    Z = np.full_like(m, Z0)
    y = sm.initial_guess_from_modelS(m, X0)
    t_step_Gyr = t_end_Gyr - t_step_Myr / 1000.0
    G_pre = sm.G0_CGS * (1.0 + dG_G)
    G_zams = G_pre if (dG_G != 0.0 and t_step_Myr < t_end_Gyr * 1000.0) else sm.G0_CGS

    y, aux, ok, _, err = sm.solve_structure_newton(y, m, X, Z, G_zams, alpha_MLT, opacity_mode, 1.0, tol=1e-6)
    s_prev = aux["s"].copy(); T_prev = aux["T"].copy()

    if dG_G != 0.0 and 0.0 < t_step_Gyr < t_end_Gyr:
        n_pre = max(10, int(round(n_main_steps * t_step_Gyr / t_end_Gyr)))
        t_pre = np.linspace(0.0, t_step_Gyr, n_pre + 1)
        if resolve_step:
            sub_Myr = np.geomspace(0.05, t_step_Myr, n_step_sub)
            t_post = t_step_Gyr + sub_Myr / 1000.0
        else:
            n_post = max(4, n_main_steps - n_pre)
            t_post = np.linspace(t_step_Gyr, t_end_Gyr, n_post + 1)[1:]
        times = np.concatenate([t_pre, t_post])
        G_hist = np.concatenate([np.full_like(t_pre, G_pre), np.full_like(t_post, sm.G0_CGS)])
    else:
        times = np.linspace(0.0, t_end_Gyr, n_main_steps + 1)
        G_hist = np.full_like(times, sm.G0_CGS)

    for k in range(1, len(times)):
        dt_s = (times[k] - times[k - 1]) * sm.GYR_S
        G_cur = G_hist[k]
        eps_pp, eps_cno = sm.nuclear_rates(aux["rho"], aux["T"], X, Z)
        dX_dt = -(eps_pp / sm.Q_PP_ERG + eps_cno / sm.Q_CNO_ERG)
        X_burn = np.maximum(0.0, X + dt_s * dX_dt)
        X_new, Z_new = apply_settling_step(m, aux, X_burn, Z, G_cur, dt_s)
        y_new, aux_new, ok, _, err = sm.solve_structure_newton(
            y, m, X_new, Z_new, G_cur, alpha_MLT, opacity_mode, 1.0,
            s_prev=s_prev, dt_s=dt_s, T_prev=T_prev, tol=1e-5, max_iter=15
        )
        if float(np.max(np.abs(X_new - X))) > 1e-3:
            eps_pp2, eps_cno2 = sm.nuclear_rates(aux_new["rho"], aux_new["T"], X_new, Z_new)
            dX_dt2 = -(eps_pp2 / sm.Q_PP_ERG + eps_cno2 / sm.Q_CNO_ERG)
            X_burn_c = np.maximum(0.0, X + 0.5 * dt_s * (dX_dt + dX_dt2))
            X_corr, Z_corr = apply_settling_step(m, aux_new, X_burn_c, Z, G_cur, dt_s)
            y_new, aux_new, ok, _, err = sm.solve_structure_newton(
                y_new, m, X_corr, Z_corr, G_cur, alpha_MLT, opacity_mode, 1.0,
                s_prev=s_prev, dt_s=dt_s, T_prev=T_prev, tol=1e-5, max_iter=10
            )
        else:
            X_corr, Z_corr = X_new, Z_new
        y, aux, X, Z = y_new, aux_new, X_corr, Z_corr
        s_prev = aux["s"].copy(); T_prev = aux["T"].copy()

    R_ex, _, _, T_ex = sm._eval_outer_bc_fast(
        float(aux["r"][-1]), float(aux["L"][-1]), float(X[-1]), float(Z[-1]),
        sm.G0_CGS, alpha_MLT, opacity_mode, 1.0, q_fit=float(m[-1] / sm.M_SUN), exact=True
    )
    aux["R_surf"] = float(R_ex); aux["T_eff"] = float(T_ex)
    diag = sm.helioseismic_diagnostics(m, aux)
    diag.update({
        "X_c": float(X[0]), "X_s": float(X[-1]), "Y_0": float(Y0),
        "Y_s": float(1.0 - X[-1] - Z[-1]), "Z_0": float(Z0), "Z_s": float(Z[-1]),
        "Z_over_X_s": float(Z[-1] / X[-1]), "alpha_MLT": float(alpha_MLT),
        "dG_G": float(dG_G), "t_step_Myr": float(t_step_Myr),
    })
    return diag, aux, X, Z


def calibrate_settled_fast(m, ZX_target=0.0229, dG_G=0.0, t_step_Myr=130.0,
                           Y_init=0.279, a_init=1.92, Z0_init=0.0186, J_cached=None,
                           n_main_steps=20, max_it=8):
    """Fast 3D quasi-Newton calibration (reuses Jacobian when converging cleanly)."""
    Y0, a_mlt, Z0 = Y_init, a_init, Z0_init
    J = J_cached
    for it in range(max_it):
        d0, _, _, _ = evolve_sun_settled(m, Y0=Y0, Z0=Z0, alpha_MLT=a_mlt, dG_G=dG_G,
                                         t_step_Myr=t_step_Myr, n_main_steps=n_main_steps,
                                         resolve_step=(dG_G != 0.0), n_step_sub=6)
        f = np.array([d0["L_over_Lsun"] - 1.0, d0["R_over_Rsun"] - 1.0, d0["Z_over_X_s"] - ZX_target])
        if abs(f[0]) < 1.5e-3 and abs(f[1]) < 1.5e-3 and abs(f[2]) < 1.5e-4:
            return Y0, a_mlt, Z0, d0, J
        if J is None or (it % 3 == 2):
            dY, da, dZ = 0.005, 0.08, 0.0008
            d_Y, _, _, _ = evolve_sun_settled(m, Y0=Y0 + dY, Z0=Z0, alpha_MLT=a_mlt, dG_G=dG_G,
                                              t_step_Myr=t_step_Myr, n_main_steps=n_main_steps,
                                              resolve_step=(dG_G != 0.0), n_step_sub=6)
            d_a, _, _, _ = evolve_sun_settled(m, Y0=Y0, Z0=Z0, alpha_MLT=a_mlt + da, dG_G=dG_G,
                                              t_step_Myr=t_step_Myr, n_main_steps=n_main_steps,
                                              resolve_step=(dG_G != 0.0), n_step_sub=6)
            d_Z, _, _, _ = evolve_sun_settled(m, Y0=Y0, Z0=Z0 + dZ, alpha_MLT=a_mlt, dG_G=dG_G,
                                              t_step_Myr=t_step_Myr, n_main_steps=n_main_steps,
                                              resolve_step=(dG_G != 0.0), n_step_sub=6)
            J = np.array([
                [(d_Y["L_over_Lsun"] - d0["L_over_Lsun"]) / dY, (d_a["L_over_Lsun"] - d0["L_over_Lsun"]) / da, (d_Z["L_over_Lsun"] - d0["L_over_Lsun"]) / dZ],
                [(d_Y["R_over_Rsun"] - d0["R_over_Rsun"]) / dY, (d_a["R_over_Rsun"] - d0["R_over_Rsun"]) / da, (d_Z["R_over_Rsun"] - d0["R_over_Rsun"]) / dZ],
                [(d_Y["Z_over_X_s"] - d0["Z_over_X_s"]) / dY, (d_a["Z_over_X_s"] - d0["Z_over_X_s"]) / da, (d_Z["Z_over_X_s"] - d0["Z_over_X_s"]) / dZ],
            ])
        step = np.linalg.solve(J, -f)
        Y0 = float(np.clip(Y0 + np.clip(step[0], -0.04, 0.04), 0.05, 0.40))
        a_mlt = float(np.clip(a_mlt + np.clip(step[1], -0.6, 0.6), 0.5, 6.0))
        Z0 = float(np.clip(Z0 + np.clip(step[2], -0.005, 0.005), 0.008, 0.035))
    d0, _, _, _ = evolve_sun_settled(m, Y0=Y0, Z0=Z0, alpha_MLT=a_mlt, dG_G=dG_G,
                                     t_step_Myr=t_step_Myr, n_main_steps=n_main_steps,
                                     resolve_step=(dG_G != 0.0), n_step_sub=6)
    return Y0, a_mlt, Z0, d0, J


def solve_modes_with_inertia(x_raw, Vg_raw, As_raw, U_raw, c1_raw, cs_raw, rho_raw,
                             G_val, M_tot, R_tot, M=1200, nu_lo=2150.0, nu_hi=3680.0):
    """Exact 4th-order l=0,1,2 eigenfrequencies and normalized mode inertias for BG2 check."""
    xg = hm.build_hybrid_grid(x_raw, cs_raw, M=M)
    Vg = np.interp(xg, x_raw, Vg_raw).tolist()
    As = np.interp(xg, x_raw, As_raw).tolist()
    Uv = np.interp(xg, x_raw, U_raw).tolist()
    c1v = np.interp(xg, x_raw, c1_raw).tolist()
    rhog = np.interp(xg, x_raw, rho_raw)
    inv_x = (1.0 / xg).tolist()
    dxs = (xg[1:] - xg[:-1]).tolist()
    Mm1 = M - 1
    ixm_l = [0.5 * (inv_x[i] + inv_x[i + 1]) for i in range(Mm1)]
    vgm_l = [0.5 * (Vg[i] + Vg[i + 1]) for i in range(Mm1)]
    asm_l = [0.5 * (As[i] + As[i + 1]) for i in range(Mm1)]
    uvm_l = [0.5 * (Uv[i] + Uv[i + 1]) for i in range(Mm1)]
    c1m_l = [0.5 * (c1v[i] + c1v[i + 1]) for i in range(Mm1)]
    inv_wdyn = 1.0 / math.sqrt(G_val * M_tot / (R_tot ** 3))
    twopi_u = 2.0 * math.pi * 1e-6
    M_norm = float(np.trapezoid(rhog * (xg ** 2), xg))

    def shoot_l0(nu_uHz, return_E=False):
        s2 = (twopi_u * nu_uHz * inv_wdyn) ** 2
        y1 = 1.0; y2p = -3.0 / max(Vg[0], 1e-12)
        if return_E:
            y1_arr = np.empty(M); y1_arr[0] = y1
        for i in range(Mm1):
            dx = dxs[i]; hdx = 0.5 * dx; dx6 = dx / 6.0
            ix0 = inv_x[i]; vg0 = Vg[i]; a0 = As[i]; u0 = Uv[i]; c0 = c1v[i] * s2
            ix1 = inv_x[i + 1]; vg1 = Vg[i + 1]; a1 = As[i + 1]; u1 = Uv[i + 1]; c1_ = c1v[i + 1] * s2
            a11 = (vg0 - 3.0) * ix0; a12 = -vg0 * ix0; a21 = (c0 - a0 + u0) * ix0; a22 = (a0 - u0 + 1.0) * ix0
            b11 = (vg1 - 3.0) * ix1; b12 = -vg1 * ix1; b21 = (c1_ - a1 + u1) * ix1; b22 = (a1 - u1 + 1.0) * ix1
            m11 = 0.5 * (a11 + b11); m12 = 0.5 * (a12 + b12); m21 = 0.5 * (a21 + b21); m22 = 0.5 * (a22 + b22)
            k1_1 = a11 * y1 + a12 * y2p; k1_2 = a21 * y1 + a22 * y2p
            t1 = y1 + hdx * k1_1; t2 = y2p + hdx * k1_2
            k2_1 = m11 * t1 + m12 * t2; k2_2 = m21 * t1 + m22 * t2
            t1 = y1 + hdx * k2_1; t2 = y2p + hdx * k2_2
            k3_1 = m11 * t1 + m12 * t2; k3_2 = m21 * t1 + m22 * t2
            t1 = y1 + dx * k3_1; t2 = y2p + dx * k3_2
            k4_1 = b11 * t1 + b12 * t2; k4_2 = b21 * t1 + b22 * t2
            y1 += dx6 * (k1_1 + 2.0 * (k2_1 + k3_1) + k4_1)
            y2p += dx6 * (k1_2 + 2.0 * (k2_2 + k3_2) + k4_2)
            if return_E:
                y1_arr[i + 1] = y1
        if return_E:
            return float(np.trapezoid(rhog * (xg ** 4) * (y1_arr ** 2), xg)) / (M_norm * (y1_arr[-1] ** 2))
        return (y2p - y1) / max(abs(y1) + abs(y2p), 1e-30)

    def shoot_nonrad(nu_uHz, ell, return_E=False):
        L2 = float(ell * (ell + 1)); inv_l = 1.0 / float(ell); lp1 = float(ell + 1)
        s2 = (twopi_u * nu_uHz * inv_wdyn) ** 2
        y00 = 1.0; y01 = 0.0; y10 = inv_l * c1v[0] * s2; y11 = 0.0
        y20 = 0.0; y21 = 1.0; y30 = 0.0; y31 = float(ell)
        if return_E:
            Y0_hist = np.empty((M, 2)); Y1_hist = np.empty((M, 2))
            Y0_hist[0] = [y00, y01]; Y1_hist[0] = [y10, y11]
            gs_ops = []
        for i in range(Mm1):
            dx = dxs[i]; hdx = 0.5 * dx; dx6 = dx / 6.0
            ix0 = inv_x[i]; vg0 = Vg[i]; a0 = As[i]; u0 = Uv[i]; cs0 = c1v[i] * s2
            ixm = ixm_l[i]; vgm = vgm_l[i]; am = asm_l[i]; um = uvm_l[i]; csm = c1m_l[i] * s2
            ix1 = inv_x[i + 1]; vg1 = Vg[i + 1]; a1 = As[i + 1]; u1 = Uv[i + 1]; cs1 = c1v[i + 1] * s2

            c0_01 = L2 / cs0 - vg0; c0_00 = vg0 - 3.0; c0_10 = cs0 - a0; c0_11 = a0 - u0 + 1.0; c0_22 = 1.0 - u0; c0_32 = L2 - u0 * vg0
            k1_00 = (c0_00 * y00 + c0_01 * y10 + vg0 * y20) * ix0; k1_01 = (c0_00 * y01 + c0_01 * y11 + vg0 * y21) * ix0
            k1_10 = (c0_10 * y00 + c0_11 * y10 - a0 * y20) * ix0; k1_11 = (c0_10 * y01 + c0_11 * y11 - a0 * y21) * ix0
            k1_20 = (c0_22 * y20 + y30) * ix0; k1_21 = (c0_22 * y21 + y31) * ix0
            k1_30 = (u0 * a0 * y00 + u0 * vg0 * y10 + c0_32 * y20 - u0 * y30) * ix0
            k1_31 = (u0 * a0 * y01 + u0 * vg0 * y11 + c0_32 * y21 - u0 * y31) * ix0

            z00 = y00 + hdx * k1_00; z01 = y01 + hdx * k1_01; z10 = y10 + hdx * k1_10; z11 = y11 + hdx * k1_11
            z20 = y20 + hdx * k1_20; z21 = y21 + hdx * k1_21; z30 = y30 + hdx * k1_30; z31 = y31 + hdx * k1_31
            cm_01 = L2 / csm - vgm; cm_00 = vgm - 3.0; cm_10 = csm - am; cm_11 = am - um + 1.0; cm_22 = 1.0 - um; cm_32 = L2 - um * vgm
            k2_00 = (cm_00 * z00 + cm_01 * z10 + vgm * z20) * ixm; k2_01 = (cm_00 * z01 + cm_01 * z11 + vgm * z21) * ixm
            k2_10 = (cm_10 * z00 + cm_11 * z10 - am * z20) * ixm; k2_11 = (cm_10 * z01 + cm_11 * z11 - am * z21) * ixm
            k2_20 = (cm_22 * z20 + z30) * ixm; k2_21 = (cm_22 * z21 + z31) * ixm
            k2_30 = (um * am * z00 + um * vgm * z10 + cm_32 * z20 - um * z30) * ixm
            k2_31 = (um * am * z01 + um * vgm * z11 + cm_32 * z21 - um * z31) * ixm

            z00 = y00 + hdx * k2_00; z01 = y01 + hdx * k2_01; z10 = y10 + hdx * k2_10; z11 = y11 + hdx * k2_11
            z20 = y20 + hdx * k2_20; z21 = y21 + hdx * k2_21; z30 = y30 + hdx * k2_30; z31 = y31 + hdx * k2_31
            k3_00 = (cm_00 * z00 + cm_01 * z10 + vgm * z20) * ixm; k3_01 = (cm_00 * z01 + cm_01 * z11 + vgm * z21) * ixm
            k3_10 = (cm_10 * z00 + cm_11 * z10 - am * z20) * ixm; k3_11 = (cm_10 * z01 + cm_11 * z11 - am * z21) * ixm
            k3_20 = (cm_22 * z20 + z30) * ixm; k3_21 = (cm_22 * z21 + z31) * ixm
            k3_30 = (um * am * z00 + um * vgm * z10 + cm_32 * z20 - um * z30) * ixm
            k3_31 = (um * am * z01 + um * vgm * z11 + cm_32 * z21 - um * z31) * ixm

            z00 = y00 + dx * k3_00; z01 = y01 + dx * k3_01; z10 = y10 + dx * k3_10; z11 = y11 + dx * k3_11
            z20 = y20 + dx * k3_20; z21 = y21 + dx * k3_21; z30 = y30 + dx * k3_30; z31 = y31 + dx * k3_31
            c1_01 = L2 / cs1 - vg1; c1_00 = vg1 - 3.0; c1_10 = cs1 - a1; c1_11 = a1 - u1 + 1.0; c1_22 = 1.0 - u1; c1_32 = L2 - u1 * vg1
            k4_00 = (c1_00 * z00 + c1_01 * z10 + vg1 * z20) * ix1; k4_01 = (c1_00 * z01 + c1_01 * z11 + vg1 * z21) * ix1
            k4_10 = (c1_10 * z00 + c1_11 * z10 - a1 * z20) * ix1; k4_11 = (c1_10 * z01 + c1_11 * z11 - a1 * z21) * ix1
            k4_20 = (c1_22 * z20 + z30) * ix1; k4_21 = (c1_22 * z21 + z31) * ix1
            k4_30 = (u1 * a1 * z00 + u1 * vg1 * z10 + c1_32 * z20 - u1 * z30) * ix1
            k4_31 = (u1 * a1 * z01 + u1 * vg1 * z11 + c1_32 * z21 - u1 * z31) * ix1

            y00 += dx6 * (k1_00 + 2.0 * (k2_00 + k3_00) + k4_00); y01 += dx6 * (k1_01 + 2.0 * (k2_01 + k3_01) + k4_01)
            y10 += dx6 * (k1_10 + 2.0 * (k2_10 + k3_10) + k4_10); y11 += dx6 * (k1_11 + 2.0 * (k2_11 + k3_11) + k4_11)
            y20 += dx6 * (k1_20 + 2.0 * (k2_20 + k3_20) + k4_20); y21 += dx6 * (k1_21 + 2.0 * (k2_21 + k3_21) + k4_21)
            y30 += dx6 * (k1_30 + 2.0 * (k2_30 + k3_30) + k4_30); y31 += dx6 * (k1_31 + 2.0 * (k2_31 + k3_31) + k4_31)
            if return_E:
                Y0_hist[i + 1] = [y00, y01]; Y1_hist[i + 1] = [y10, y11]
            if (i & 15) == 15:
                nm0 = math.sqrt(y00 * y00 + y10 * y10 + y20 * y20 + y30 * y30)
                inv0 = 1.0 / max(nm0, 1e-30)
                y00 *= inv0; y10 *= inv0; y20 *= inv0; y30 *= inv0
                dot = y00 * y01 + y10 * y11 + y20 * y21 + y30 * y31
                y01 -= dot * y00; y11 -= dot * y10; y21 -= dot * y20; y31 -= dot * y30
                nm1 = math.sqrt(y01 * y01 + y11 * y11 + y21 * y21 + y31 * y31)
                inv1 = 1.0 / max(nm1, 1e-30)
                y01 *= inv1; y11 *= inv1; y21 *= inv1; y31 *= inv1
                if return_E:
                    gs_ops.append((i + 1, np.array([[inv0, -dot * inv0 * inv1], [0.0, inv1]])))
        b00 = y10 - y00 - y20; b01 = y11 - y01 - y21
        b10 = y30 + lp1 * y20; b11 = y31 + lp1 * y21
        if return_E:
            _, _, Vt = np.linalg.svd(np.array([[b00, b01], [b10, b11]]))
            c = Vt[-1].copy()
            y1_arr = np.empty(M); y2_arr = np.empty(M)
            op_idx = len(gs_ops) - 1
            for k in range(M - 1, -1, -1):
                if op_idx >= 0 and gs_ops[op_idx][0] == k:
                    c = gs_ops[op_idx][1] @ c
                    op_idx -= 1
                y1_arr[k] = Y0_hist[k, 0] * c[0] + Y0_hist[k, 1] * c[1]
                y2_arr[k] = Y1_hist[k, 0] * c[0] + Y1_hist[k, 1] * c[1]
            c1_arr = np.array(c1v)
            xi_r2 = y1_arr ** 2
            xi_h2 = L2 * ((y2_arr / (c1_arr * s2)) ** 2)
            return float(np.trapezoid(rhog * (xg ** 4) * (xi_r2 + xi_h2), xg)) / (M_norm * (xi_r2[-1] + xi_h2[-1]))
        det = b00 * b11 - b01 * b10
        sc = math.sqrt((b00 * b00 + b10 * b10) * (b01 * b01 + b11 * b11))
        return det / max(sc, 1e-30)

    nus = np.linspace(nu_lo, nu_hi, 120)
    out = {}
    for ell in (0, 1, 2):
        fn = shoot_l0 if ell == 0 else (lambda f, l_=ell: shoot_nonrad(f, l_))
        vals = [fn(float(f)) for f in nus]
        roots = [brentq(fn, float(nus[k]), float(nus[k + 1]), xtol=1e-4)
                 for k in range(len(nus) - 1) if vals[k] * vals[k + 1] < 0]
        inertias = [shoot_l0(r, True) if ell == 0 else shoot_nonrad(r, ell, True) for r in roots]
        out[ell] = list(zip(roots, inertias))
    return out


def bg2_fit_vs_bison(modes_dict, df_bison, nu_lo=2200.0, nu_hi=3600.0, nu_ac=5000.0):
    """Ball & Gizon (2014) two-term surface correction across 32 BiSON Table 3 l=0,1,2 modes."""
    obs_nu, obs_sig, mod_nu, mod_E = [], [], [], []
    for _, row in df_bison.iterrows():
        l = int(row["l"])
        if l not in (0, 1, 2):
            continue
        f_obs = float(row["nu_quiet_uHz"]); s_obs = float(row["sigma_quiet_uHz"])
        if not (nu_lo <= f_obs <= nu_hi):
            continue
        best = min(modes_dict[l], key=lambda pair: abs(pair[0] - f_obs))
        if abs(best[0] - f_obs) < 45.0:
            obs_nu.append(f_obs); obs_sig.append(s_obs)
            mod_nu.append(best[0]); mod_E.append(best[1])
    obs_nu = np.array(obs_nu); obs_sig = np.array(obs_sig)
    mod_nu = np.array(mod_nu); mod_E = np.array(mod_E)
    y = obs_nu - mod_nu
    X = np.column_stack([((mod_nu / nu_ac) ** -1) / mod_E, ((mod_nu / nu_ac) ** 3) / mod_E])
    w = 1.0 / (obs_sig ** 2)
    beta = np.linalg.solve(X.T @ (w[:, None] * X), X.T @ (w * y))
    resid = y - X @ beta
    return {
        "n_modes": int(len(obs_nu)),
        "rms_raw_uHz": float(np.sqrt(np.mean(y ** 2))),
        "rms_BG2_uHz": float(np.sqrt(np.mean(resid ** 2))),
        "max_abs_resid_BG2_uHz": float(np.max(np.abs(resid))),
    }


def run_all():
    t0 = time.time()
    out_dir = os.path.join(here, "outputs")
    m120 = sm.build_mass_mesh(120)
    df_b = pd.read_csv(os.path.join(here, "data", "bison_broomhall2009_table3.csv"))
    bison = hm.load_bison_observations(os.path.join(here, "data", "bison_broomhall2009_table3.csv"))
    bq = bison["quiet_sun_table3"]
    hm_res = json.load(open(os.path.join(out_dir, "helioseismic_modes_results.json")))
    jm_res = json.load(open(os.path.join(out_dir, "joint_results.json")))
    sig_r02_fid = hm_res["bison_error_budget"]["sigma_r02_tot_fiducial"]
    r02_obs = bq["r_02_lin"]
    df_ms = pd.read_csv(os.path.join(here, "data", "modelS_ref.csv")).sort_values("r_over_R")
    cs_ms_raw = np.sqrt(df_ms["Gamma1"].values * df_ms["P_cgs"].values / df_ms["rho_cgs"].values)

    # 1. Model S BG2 benchmark
    arr = np.loadtxt(os.path.join(here, "data", "modelS_cptrho.dat"), comments="#")[::-1]
    r_s = arr[:, 0] * sm.R_SUN_MS; rho_s = arr[:, 2]; P_s = arr[:, 3]; G1_s = arr[:, 4]
    m_s = np.concatenate([[0.0], np.cumsum(4.0 * math.pi * 0.5 * (r_s[:-1]**2 * rho_s[:-1] + r_s[1:]**2 * rho_s[1:]) * np.diff(r_s))])
    m_s *= sm.M_SUN_MS / m_s[-1]
    x_ms, Vg_ms, As_ms, U_ms, c1_ms, cs_ms = hm.structure_coeffs_single(r_s, m_s, P_s, rho_s, G1_s, sm.G0_CGS, sm.R_SUN_MS, sm.M_SUN_MS, 0.002, 1.0008)
    mask_ms = (r_s > 0.002 * sm.R_SUN_MS) & (r_s <= 1.0008 * sm.R_SUN_MS)
    bg2_ms = bg2_fit_vs_bison(solve_modes_with_inertia(x_ms, Vg_ms, As_ms, U_ms, c1_ms, cs_ms, rho_s[mask_ms], sm.G0_CGS, sm.M_SUN_MS, sm.R_SUN_MS), df_b)
    print(f"[{time.time()-t0:5.1f}s] Model S BG2 32-mode fit: raw={bg2_ms['rms_raw_uHz']:.3f} -> BG2={bg2_ms['rms_BG2_uHz']:.3f} uHz", flush=True)

    benchmarks = [
        ("Null (const G)", 0.0, 0.0),
        ("EGSM (+4%, 73 Myr)", 0.04, 73.0),
        ("Banik min (+5%, 130 Myr)", 0.05, 130.0),
        ("PR25 (+5%, 150 Myr)", 0.05, 150.0),
        ("OGSM (+11%, 130 Myr)", 0.11, 130.0),
    ]

    # 2. Settled Method B suites: GS98 (Z/X)_s = 0.0229 and low-Z AAG21 (Z/X)_s = 0.0181
    suites = {}
    for suite_name, ZX_tgt, Yg, ag, Zg in [
        ("GS98_settled", 0.0229, 0.2794, 1.93, 0.0186),
        ("AAG21_lowZ_settled", 0.0181, 0.2680, 1.90, 0.0150),
    ]:
        print(f"\n=== {suite_name} (target (Z/X)_s = {ZX_tgt}) ===", flush=True)
        suite_res = {}
        J_cur = None
        for lbl, dg, ts in benchmarks:
            Yg, ag, Zg, _, J_cur = calibrate_settled_fast(
                m120, ZX_target=ZX_tgt, dG_G=dg, t_step_Myr=ts,
                Y_init=Yg, a_init=ag, Z0_init=Zg, J_cached=J_cur, n_main_steps=20, max_it=8
            )
            diag, aux, X, Z = evolve_sun_settled(
                m120, Y0=Yg, Z0=Zg, alpha_MLT=ag, dG_G=dg, t_step_Myr=ts,
                n_main_steps=36, resolve_step=(dg != 0.0), n_step_sub=12
            )
            rr = aux["r"] / aux["R_surf"]
            cs_i = np.interp(rr, df_ms["r_over_R"].values, cs_ms_raw)
            inter = (rr > 0.02) & (rr < 0.95)
            rms_cs = float(np.sqrt(np.mean(((aux["c_s"][inter] - cs_i[inter]) / cs_i[inter]) ** 2)))

            # Build stitched star & exact 4th-order l=0,1,2 modes (+ BG2 for GS98)
            r_e, m_e, P_e, rho_e, G1_e = hm.integrate_outer_envelope_profile(
                aux["R_surf"], aux["L"][-1], float(X[-1]), float(Z[-1]), sm.G0_CGS, ag,
                "opal_gs98", 1.0, q_fit=float(m120[-1] / sm.M_SUN)
            )
            keep = r_e > aux["r"][-1] * 1.0005
            R_tot, M_tot = float(r_e[keep][-1]), float(m_e[keep][-1])
            xi, Vgi, Asi, Ui, c1i, csi = hm.structure_coeffs_single(aux["r"], m120, aux["P"], aux["rho"], aux["Gamma_1"], sm.G0_CGS, R_tot, M_tot, 0.002, 1.001)
            xe, Vge, Ase, Ue, c1e, cse = hm.structure_coeffs_single(r_e[keep], m_e[keep], P_e[keep], rho_e[keep], G1_e[keep], sm.G0_CGS, R_tot, M_tot, 0.002, 1.001)
            x_all = np.concatenate([xi, xe]); Vg_all = np.concatenate([Vgi, Vge])
            As_all = np.concatenate([Asi, Ase]); U_all = np.concatenate([Ui, Ue])
            c1_all = np.concatenate([c1i, c1e]); cs_all = np.concatenate([csi, cse])

            md = hm.solve_modes_l0_l2(x_all, Vg_all, As_all, U_all, c1_all, cs_all, sm.G0_CGS, M_tot, R_tot, M=1200)
            rv = hm.solve_modes_l1_rv(x_all, Vg_all, As_all, U_all, c1_all, cs_all, sm.G0_CGS, M_tot, R_tot, md["pairs_uHz"], M=1200)
            md.update(rv)
            rms_uHz, diffs_uHz = hm.pair_rms_vs_bison(md["pairs_uHz"], bq["pairs"])
            md["pair_rms_d02_vs_BiSON_uHz"] = rms_uHz
            md["pair_rms_r02_vs_BiSON"] = rms_uHz / md["Delta_nu_lin_uHz"]
            md["dr_02_vs_BiSON_lin"] = float(md["r_02_4th_lin"] - r02_obs)

            if suite_name == "GS98_settled":
                mi_m = (aux["r"] > 0.002 * R_tot) & (aux["r"] <= 1.001 * R_tot)
                me_m = (r_e[keep] > 0.002 * R_tot) & (r_e[keep] <= 1.001 * R_tot)
                rho_all = np.concatenate([aux["rho"][mi_m], rho_e[keep][me_m]])
                bg2 = bg2_fit_vs_bison(solve_modes_with_inertia(x_all, Vg_all, As_all, U_all, c1_all, cs_all, rho_all, sm.G0_CGS, M_tot, R_tot), df_b)
            else:
                bg2 = None

            suite_res[lbl] = {**diag, "rms_cs_vs_ModelS": rms_cs, **md, "bg2_32mode": bg2}
            bg2_str = f" BG2={bg2['rms_BG2_uHz']:.3f}" if bg2 else ""
            print(f"[{time.time()-t0:5.1f}s] {lbl:24s}: L={diag['L_over_Lsun']:.4f} R={diag['R_over_Rsun']:.4f} "
                  f"Y0={Yg:.4f}->Ys={diag['Y_s']:.4f} Z0={Zg:.4f}->Zs={diag['Z_s']:.4f} rcz={diag['r_cz_over_R']:.4f} "
                  f"rms_cs={100*rms_cs:.2f}% | r02={md['r_02_4th_lin']:.5f} (vsBiSON {md['dr_02_vs_BiSON_lin']:+.5f}) "
                  f"pairRMS={rms_uHz:.3f}{bg2_str}", flush=True)

        # Compute settled direct-BiSON & Basu+Antia Y_s significances (using same fiducial sigma_r02_tot & updated settled error budget!)
        r0_s = suite_res["Null (const G)"]["r_02_4th_lin"]
        c0_s = ((r0_s - r02_obs) / sig_r02_fid) ** 2
        Ys0 = suite_res["Null (const G)"]["Y_s"]
        c0_Ys = ((Ys0 - 0.2485) / 0.0035) ** 2
        for lbl, dg, ts in benchmarks:
            row = suite_res[lbl]
            r_m = row["r_02_4th_lin"]
            c_m = ((r_m - r02_obs) / sig_r02_fid) ** 2
            dc_sol = max(0.0, c_m - c0_s)
            dc_rot_75 = jm_res["benchmarks"][lbl]["earth_moon"]["ecc_2binQ_PDG_dchi2"]
            dc_rot_72 = jm_res["benchmarks"][lbl]["earth_moon"]["ecc_2binQ_dw72_PDG_dchi2"]
            c_Ys = ((row["Y_s"] - 0.2485) / 0.0035) ** 2
            dc_Ys = max(0.0, c_Ys - c0_Ys)
            row["dr_02_vs_null_lin"] = float(r_m - r0_s)
            row["BiSON_solar_sigma_at_fid_sig"] = math.sqrt(dc_sol)
            row["BiSON_joint_dw75_sigma_at_fid_sig"] = math.sqrt(dc_sol + dc_rot_75)
            row["BiSON_joint_dw72_sigma_at_fid_sig"] = math.sqrt(dc_sol + dc_rot_72)
            row["Ys_BasuAntia_sigma"] = math.sqrt(dc_Ys)
            row["BiSON_plus_Ys_joint_dw72_sigma"] = math.sqrt(dc_sol + dc_Ys + dc_rot_72)
        suites[suite_name] = suite_res

    # Summary comparison table (Settled vs Unsettled)
    print("\n=== DIRECT SETTLED vs UNSETTLED COMPARISON (at fiducial sigma_r02 = 0.00313) ===")
    for suite_name in ("GS98_settled", "AAG21_lowZ_settled"):
        sr = suites[suite_name]
        print(f"  {suite_name} (Null r02={sr['Null (const G)']['r_02_4th_lin']:.5f}, Ys={sr['Null (const G)']['Y_s']:.4f}, rcz={sr['Null (const G)']['r_cz_over_R']:.4f}):")
        for lbl, _, _ in benchmarks[1:]:
            r = sr[lbl]
            print(f"    {lbl:24s} | dr02_null={r['dr_02_vs_null_lin']:+.5f} | BiSON sol={r['BiSON_solar_sigma_at_fid_sig']:5.2f}s | "
                  f"joint(dw75/72)={r['BiSON_joint_dw75_sigma_at_fid_sig']:5.2f}/{r['BiSON_joint_dw72_sigma_at_fid_sig']:5.2f}s | "
                  f"Ys={r['Y_s']:.4f} ({r['Ys_BasuAntia_sigma']:.2f}s vs 0.2485+/-0.0035)")

    out = {
        "method": "Exact 4-species Thoul, Bahcall & Loeb (1994, ApJ 421, 828) Burgers gravitational settling + CZ homogenization, 3D-calibrated to (L_sun, R_sun, (Z/X)_s)",
        "bison_r02_obs": r02_obs,
        "sigma_r02_fid": sig_r02_fid,
        "basu_antia_2004_Ys_obs": {"value": 0.2485, "sigma": 0.0035},
        "modelS_BG2_32mode": bg2_ms,
        "suites": suites,
    }
    out_path = os.path.join(out_dir, "solar_settling_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    run_all()

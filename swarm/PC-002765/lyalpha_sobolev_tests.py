"""
Ly-alpha Sobolev escape-rate systematic tests for PC-002765.

Tests the sensitivity of the perturbed-recombination Compton-drag magnetic field
Q(k, z) to the Ly-alpha Sobolev escape-rate perturbation delta(ln K_H) during
recombination (z = 1800 -> 700), at both k = 1000 Mpc^-1 (near the k <= 10^3 Mpc^-1
validity limit of the local ionization-perturbation equation; Venumadhav & Hirata 2015,
Lee & Ali-Haimoud 2024) and the target wavenumber k = 10 h/kpc = 6736 Mpc^-1.

Evaluates five prescriptions for both pure 2nd-order (v_bc = 0) and non-perturbative
Tseliakhovich-Hirata (2010) streaming-velocity (3D Maxwellian-averaged) evolution
across k = 300, 1000, 3000, and 6736 Mpc^-1:
  - mode 0 (baseline):        unperturbed K_H (delta ln K_H = 0, matching boltzmann_fast.py)
  - mode 1 (isotropic):       local isotropic Sobolev gradient delta ln K_H = -theta_b / (3 H)
                              (matching Lee & Ali-Haimoud 2024 Eq. 1 and Senatore+ 2009)
  - mode 2 (nonlocal):        non-local photon-averaging limit delta C_r = 0
  - mode 3 (1D_long):         1D longitudinal Sobolev gradient delta ln K_H = -theta_b / H
  - mode 4 (sobolev_smooth):  phenomenological Sobolev-length smoothing of delta C_r (with isotropic
                              -theta_b/(3H)) by W_Sob = 1 / (1 + (L_Sobolev / lambda_phys)^2),
                              interpolating smoothly from mode 1 (k << k_Sob) to mode 2 (k >> k_Sob)

Also computes:
  - Physical wavelength to Sobolev length ratio lambda_phys / L_Sobolev across z = 1300..700
  - Post-z=700 sourcing fraction Q(z < 700 only) / Q(full)
  - TH10 matching-redshift sensitivity at k = 6736 Mpc^-1 (z_match ~ 1060, 1090, 1150, 1300)
  - Exact two-time orthogonal wind covariance check vs coherent-sigma_orth(z) TH10 across k = 300..6736 Mpc^-1

Outputs:
  - lyalpha_sobolev_summary.json (in the same directory as this script)

Run with <= 2 CPU threads:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 submission/lyalpha_sobolev_tests.py
"""
from __future__ import annotations
import json
import os
import time
from pathlib import Path
import numpy as np
from numba import njit

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

from recomb import (
    CosmologyBackground, PLANCK2018,
    K_B_CGS, M_P_CGS, M_E_CGS, C_CGS,
    E_I_H, E_ALPHA_H, LAMBDA_2S1S, LAM_ALPHA_CM, H_PLANCK_CGS, MPC_CM,
)
from boltzmann_fast import solve_mode_fast, _alpha_B_jit, _interp_bg
import mag_second_order as m2


@njit
def _dxe_coeffs_lya_real(
    k, a, Hcal, xe, xH, Tb, T0, n_H0, F_fudge,
    delta_b, delta_g, delta_Tb, psi, tb, lya_mode,
):
    """
    Real-valued (rate_diag, source_non_diag) for d(delta_xe)/deta = -rate * delta_xe + source.
    lya_mode:
      0 = baseline (delta ln K_H = 0)
      1 = isotropic Sobolev (delta ln K_H = -theta_b / (3 Hcal))
      2 = nonlocal averaging (delta C_r = 0)
      3 = 1D longitudinal Sobolev (delta ln K_H = -theta_b / Hcal)
      4 = Sobolev-smoothed isotropic (delta C_r damped by W = 1 / (1 + (L_Sob / lam_phys)^2))
    """
    z = 1.0 / a - 1.0
    if z > 1800.0:
        return 0.0, 0.0
    T_g = T0 / a
    n_H = n_H0 * a ** (-3)
    t4 = Tb / 1e4
    aB = _alpha_B_jit(Tb, F_fudge)
    dln_aB = -0.6166 - 0.6703 * 0.5300 * t4 ** 0.5300 / (1.0 + 0.6703 * t4 ** 0.5300)
    fac = a * (MPC_CM / C_CGS)
    if z < 700.0:
        r = aB * n_H * xe * fac
        return r, -r * (delta_b + dln_aB * delta_Tb + psi)

    H_cgs = Hcal * C_CGS / (a * MPC_CM)
    aBg = _alpha_B_jit(T_g, F_fudge)
    saha = (2.0 * np.pi * M_E_CGS * K_B_CGS * T_g / H_PLANCK_CGS ** 2) ** 1.5
    bB = aBg * saha * np.exp(-0.25 * E_I_H / (K_B_CGS * T_g))
    K_H = LAM_ALPHA_CM ** 3 / (8.0 * np.pi * H_cgs)
    num = 1.0 + K_H * LAMBDA_2S1S * n_H * (1.0 - xH)
    den = 1.0 + K_H * (LAMBDA_2S1S + bB) * n_H * (1.0 - xH)
    C_r = num / den

    dTg = 0.25 * delta_g
    t4g = T_g / 1e4
    dln_aBg = -0.6166 - 0.6703 * 0.5300 * t4g ** 0.5300 / (1.0 + 0.6703 * t4g ** 0.5300)
    dln_bB = (dln_aBg + 1.5 + 0.25 * E_I_H / (K_B_CGS * T_g)) * dTg
    d_exp = (E_ALPHA_H / (K_B_CGS * T_g)) * dTg
    ex_a = np.exp(-E_ALPHA_H / (K_B_CGS * T_g))
    R_ion = bB * ex_a * (1.0 - xH)
    R_rec = aB * n_H * xe * xH
    frac_xH = xH / max(xe, 1e-12)

    if lya_mode == 2:
        d_Cr_0 = 0.0
        d_Cr_x = 0.0
    else:
        dln_KH = 0.0
        if lya_mode == 1 or lya_mode == 4:
            dln_KH = -tb / (3.0 * Hcal)
        elif lya_mode == 3:
            dln_KH = -tb / Hcal
        w_sob = 1.0
        if lya_mode == 4:
            v_th = np.sqrt(2.0 * K_B_CGS * Tb / M_P_CGS)
            L_sob_cm = v_th / H_cgs
            lam_phys_cm = (2.0 * np.pi * a / k) * MPC_CM
            x_sob = L_sob_cm / lam_phys_cm
            w_sob = 1.0 / (1.0 + x_sob * x_sob)
        d_term_n_0 = K_H * LAMBDA_2S1S * n_H * (1.0 - xH) * (delta_b + dln_KH)
        d_term_n_x = -K_H * LAMBDA_2S1S * n_H * xH
        d_term_b_0 = K_H * bB * n_H * (1.0 - xH) * (delta_b + dln_KH + dln_bB)
        d_term_b_x = -K_H * bB * n_H * xH
        d_Cr_0 = w_sob * C_r * (d_term_n_0 / num - (d_term_n_0 + d_term_b_0) / den)
        d_Cr_x = w_sob * C_r * (d_term_n_x / num - (d_term_n_x + d_term_b_x) / den)

    dR_ion_0 = R_ion * (dln_bB + d_exp)
    dR_ion_x = -bB * ex_a * xH
    dR_rec_0 = R_rec * (dln_aB * delta_Tb + delta_b)
    dR_rec_x = R_rec * (1.0 + frac_xH)
    dxH_0 = C_r * (R_ion - R_rec)
    coef_0 = fac / max(xH, 1e-12) * (C_r * (dR_ion_0 - dR_rec_0) + (d_Cr_0 + C_r * psi) * (R_ion - R_rec))
    coef_x = fac / max(xH, 1e-12) * (C_r * (dR_ion_x - dR_rec_x) + d_Cr_x * (R_ion - R_rec) - dxH_0)
    if coef_x < 0.0:
        return -coef_x, coef_0
    return 0.0, coef_0


@njit
def _dxe_coeffs_lya_complex(
    k, a, Hcal, xe, xH, Tb, T0, n_H0, F_fudge,
    db_re, db_im, dTb_re, dTb_im, tb_re, tb_im, lya_mode,
):
    """Complex-valued (rate_diag, src_re, src_im) for sub-horizon TH10 evolution (dg=0, psi=0)."""
    z = 1.0 / a - 1.0
    if z > 1800.0:
        return 0.0, 0.0, 0.0
    T_g = T0 / a
    n_H = n_H0 * a ** (-3)
    t4 = Tb / 1e4
    aB = _alpha_B_jit(Tb, F_fudge)
    dln_aB = -0.6166 - 0.6703 * 0.5300 * t4 ** 0.5300 / (1.0 + 0.6703 * t4 ** 0.5300)
    fac = a * (MPC_CM / C_CGS)
    if z < 700.0:
        r = aB * n_H * xe * fac
        return r, -r * (db_re + dln_aB * dTb_re), -r * (db_im + dln_aB * dTb_im)

    H_cgs = Hcal * C_CGS / (a * MPC_CM)
    aBg = _alpha_B_jit(T_g, F_fudge)
    saha = (2.0 * np.pi * M_E_CGS * K_B_CGS * T_g / H_PLANCK_CGS ** 2) ** 1.5
    bB = aBg * saha * np.exp(-0.25 * E_I_H / (K_B_CGS * T_g))
    K_H = LAM_ALPHA_CM ** 3 / (8.0 * np.pi * H_cgs)
    num = 1.0 + K_H * LAMBDA_2S1S * n_H * (1.0 - xH)
    den = 1.0 + K_H * (LAMBDA_2S1S + bB) * n_H * (1.0 - xH)
    C_r = num / den
    ex_a = np.exp(-E_ALPHA_H / (K_B_CGS * T_g))
    R_ion = bB * ex_a * (1.0 - xH)
    R_rec = aB * n_H * xe * xH
    frac_xH = xH / max(xe, 1e-12)
    dxH_0 = C_r * (R_ion - R_rec)

    if lya_mode == 2:
        dCr_b = 0.0
        dCr_x = 0.0
        c_tb = 0.0
    else:
        w_sob = 1.0
        if lya_mode == 4:
            v_th = np.sqrt(2.0 * K_B_CGS * Tb / M_P_CGS)
            L_sob_cm = v_th / H_cgs
            lam_phys_cm = (2.0 * np.pi * a / k) * MPC_CM
            x_sob = L_sob_cm / lam_phys_cm
            w_sob = 1.0 / (1.0 + x_sob * x_sob)
        dtn_b = K_H * LAMBDA_2S1S * n_H * (1.0 - xH)
        dtb_b = K_H * bB * n_H * (1.0 - xH)
        dCr_b = w_sob * C_r * (dtn_b / num - (dtn_b + dtb_b) / den)
        dtn_x = -K_H * LAMBDA_2S1S * n_H * xH
        dtb_x = -K_H * bB * n_H * xH
        dCr_x = w_sob * C_r * (dtn_x / num - (dtn_x + dtb_x) / den)
        c_tb = 0.0
        if lya_mode == 1 or lya_mode == 4:
            c_tb = -1.0 / (3.0 * Hcal)
        elif lya_mode == 3:
            c_tb = -1.0 / Hcal

    c_b = fac / max(xH, 1e-12) * (C_r * (-R_rec) + dCr_b * (R_ion - R_rec))
    c_kh = fac / max(xH, 1e-12) * (dCr_b * (R_ion - R_rec)) * c_tb
    c_T = fac / max(xH, 1e-12) * (C_r * (-R_rec * dln_aB))
    dRi_x = -bB * ex_a * xH
    dRr_x = R_rec * (1.0 + frac_xH)
    c_x = fac / max(xH, 1e-12) * (C_r * (dRi_x - dRr_x) + dCr_x * (R_ion - R_rec) - dxH_0)
    r = -c_x if c_x < 0.0 else 0.0
    src_re = c_b * db_re + c_T * dTb_re + c_kh * tb_re
    src_im = c_b * db_im + c_T * dTb_im + c_kh * tb_im
    return r, src_re, src_im


@njit
def solve_subhorizon_lya_jit(
    k, eta_out, dc0, tc0, db0, tb0, dTb0, dxe0,
    H0_Mpc, Ob, Oc, T0, n_H0, f_He, F_fudge,
    lneta_min, inv_dx, a_t, Hc_t, R_t, kp_t, xe_t, xH_t, Tb_t, gC_t, cs2_t,
    lya_mode, cfl, dt_lna_max,
):
    """Integrate sub-horizon high-k mode (radiation Silk-damped) with chosen Ly-alpha mode."""
    n_out = eta_out.shape[0]
    dc_out = np.zeros(n_out); tc_out = np.zeros(n_out)
    db_out = np.zeros(n_out); tb_out = np.zeros(n_out)
    dT_out = np.zeros(n_out); dx_out = np.zeros(n_out)

    dc, tc, db, tb, dTb, dxe = dc0, tc0, db0, tb0, dTb0, dxe0
    dc_out[0] = dc; tc_out[0] = tc; db_out[0] = db; tb_out[0] = tb; dT_out[0] = dTb; dx_out[0] = dxe
    k2 = k * k
    H02 = H0_Mpc * H0_Mpc
    eta = eta_out[0]
    for i_out in range(1, n_out):
        eta_t = eta_out[i_out]
        while eta < eta_t - 1e-14:
            a, Hc, R, kp, xe, xH, Tb, gC, cs2 = _interp_bg(
                eta, lneta_min, inv_dx, a_t, Hc_t, R_t, kp_t, xe_t, xH_t, Tb_t, gC_t, cs2_t
            )
            cs_eff = np.sqrt(max(cs2, 0.0))
            dt = min(dt_lna_max / Hc, cfl / max(k * cs_eff, Hc))
            if eta + dt > eta_t:
                dt = eta_t - eta
            if dt <= 1e-15 * eta:
                break
            eta_m = eta + 0.5 * dt
            a_m, Hc_m, R_m, kp_m, xe_m, xH_m, Tb_m, gC_m, cs2_m = _interp_bg(
                eta_m, lneta_min, inv_dx, a_t, Hc_t, R_t, kp_t, xe_t, xH_t, Tb_t, gC_t, cs2_t
            )
            dc_0, tc_0, db_0, tb_0, dTb_0, dxe_0 = dc, tc, db, tb, dTb, dxe
            drag = kp_m / R_m
            th_b = 0.5 + 0.5 * (drag * dt) / (2.0 + drag * dt)
            om_b = 1.0 - th_b
            rat = (T0 / a_m) / Tb_m
            rT = gC_m * rat
            thT = 0.5 + 0.5 * (rT * dt) / (2.0 + rT * dt)
            omT = 1.0 - thT
            dxe_fac = xe_m / (1.0 + f_He + xe_m)
            dxe_fac2 = (1.0 + f_He) / (1.0 + f_He + xe_m)
            for it in range(2):
                wt0 = 1.0 if it == 0 else 0.5
                wtn = 0.0 if it == 0 else 0.5
                dcm = wt0 * dc_0 + wtn * dc
                dbm = wt0 * db_0 + wtn * db
                tbm = wt0 * tb_0 + wtn * tb
                dTbm = wt0 * dTb_0 + wtn * dTb
                dxem = wt0 * dxe_0 + wtn * dxe
                psi_m = -1.5 * H02 * (a_m ** -1) / k2 * (Oc * dcm + Ob * dbm)
                tc = (tc_0 + dt * (k2 * psi_m - 0.5 * Hc_m * tc_0)) / (1.0 + 0.5 * dt * Hc_m)
                dc = dc_0 - 0.5 * dt * (tc_0 + tc)
                cs2_term = k2 * cs2_m * (dbm + dTbm + dxe_fac * dxem)
                tb = (tb_0 + dt * (cs2_term + k2 * psi_m - om_b * (Hc_m + drag) * tb_0)) / (
                    1.0 + th_b * dt * (Hc_m + drag)
                )
                db = db_0 - 0.5 * dt * (tb_0 + tb)
                ddb = -0.5 * (tb_0 + tb)
                sT = (2.0 / 3.0) * ddb + gC_m * (rat - 1.0) * (dxe_fac2 * dxem + psi_m)
                dTb = (dTb_0 + dt * (sT - omT * rT * dTb_0)) / (1.0 + thT * dt * rT)
                rx, sx = _dxe_coeffs_lya_real(
                    k, a_m, Hc_m, xe_m, xH_m, Tb_m, T0, n_H0, F_fudge,
                    dbm, 0.0, dTbm, psi_m, tbm, lya_mode,
                )
                thx = 0.5 + 0.5 * (rx * dt) / (2.0 + rx * dt)
                dxe = (dxe_0 + dt * (sx - (1.0 - thx) * rx * dxe_0)) / (1.0 + thx * dt * rx)
            eta += dt
        dc_out[i_out] = dc; tc_out[i_out] = tc; db_out[i_out] = db
        tb_out[i_out] = tb; dT_out[i_out] = dTb; dx_out[i_out] = dxe
    return dc_out, tc_out, db_out, tb_out, dT_out, dx_out


@njit
def solve_th10_lya_jit(
    k, vbc_rec, a_rec, mu,
    eta_out,
    dc0, tc0, db0, tb0, dTb0, dxe0,
    H0_Mpc, Ob, Oc, T0, n_H0, f_He, F_fudge,
    lneta_min, inv_dx, a_t, Hc_t, R_t, kp_t, xe_t, xH_t, Tb_t, gC_t, cs2_t,
    lya_mode, cfl_vbc, dt_lna_max,
):
    """TH10 baryon-frame complex ODE with chosen Ly-alpha escape-rate mode."""
    n_out = eta_out.shape[0]
    dx_re = np.zeros(n_out)
    dx_im = np.zeros(n_out)

    db_r, db_i = db0, 0.0
    tb_r, tb_i = tb0, 0.0
    dT_r, dT_i = dTb0, 0.0
    dx_r, dx_i = dxe0, 0.0
    dct_r, dct_i = dc0, 0.0
    tct_r, tct_i = tc0, 0.0
    phi_bc = 0.0
    dx_re[0] = dx_r

    k2 = k * k
    H02 = H0_Mpc * H0_Mpc
    eta = eta_out[0]
    for i_out in range(1, n_out):
        eta_target = eta_out[i_out]
        while eta < eta_target - 1e-14:
            a, Hc, R, kp, xe, xH, Tb, gC, cs2 = _interp_bg(
                eta, lneta_min, inv_dx, a_t, Hc_t, R_t, kp_t, xe_t, xH_t, Tb_t, gC_t, cs2_t
            )
            kv = abs(k * mu * vbc_rec * (a_rec / a))
            cs_eff = np.sqrt(max(cs2, 0.0))
            dt = min(dt_lna_max / Hc, 0.12 / max(k * cs_eff, Hc))
            if kv > 1e-12:
                dt = min(dt, cfl_vbc / kv)
            if eta + dt > eta_target:
                dt = eta_target - eta
            if dt <= 1e-15 * eta:
                break

            eta_m = eta + 0.5 * dt
            a_m, Hc_m, R_m, kp_m, xe_m, xH_m, Tb_m, gC_m, cs2_m = _interp_bg(
                eta_m, lneta_min, inv_dx, a_t, Hc_t, R_t, kp_t, xe_t, xH_t, Tb_t, gC_t, cs2_t
            )
            kv_m = k * mu * vbc_rec * (a_rec / a_m)
            dphi = kv_m * dt
            phi_m = phi_bc + 0.5 * dphi
            cp = np.cos(phi_m); sp = np.sin(phi_m)

            db0r, db0i = db_r, db_i
            tb0r, tb0i = tb_r, tb_i
            dT0r, dT0i = dT_r, dT_i
            dx0r, dx0i = dx_r, dx_i
            dc0r, dc0i = dct_r, dct_i
            tc0r, tc0i = tct_r, tct_i

            drag = kp_m / R_m
            th_b = 0.5 + 0.5 * (drag * dt) / (2.0 + drag * dt)
            om_b = 1.0 - th_b
            grav_pref = -1.5 * H02 * (a_m ** -1)
            rat = (T0 / a_m) / Tb_m
            rT = gC_m * rat
            thT = 0.5 + 0.5 * (rT * dt) / (2.0 + rT * dt)
            omT = 1.0 - thT
            dxe_fac = xe_m / (1.0 + f_He + xe_m)
            dxe_fac2 = (1.0 + f_He) / (1.0 + f_He + xe_m)

            for it in range(2):
                wt0 = 1.0 if it == 0 else 0.5
                wtn = 0.0 if it == 0 else 0.5
                dbm_r = wt0 * db0r + wtn * db_r; dbm_i = wt0 * db0i + wtn * db_i
                tbm_r = wt0 * tb0r + wtn * tb_r; tbm_i = wt0 * tb0i + wtn * tb_i
                dTm_r = wt0 * dT0r + wtn * dT_r; dTm_i = wt0 * dT0i + wtn * dT_i
                dxm_r = wt0 * dx0r + wtn * dx_r; dxm_i = wt0 * dx0i + wtn * dx_i
                dcm_r = wt0 * dc0r + wtn * dct_r; dcm_i = wt0 * dc0i + wtn * dct_i

                dbe_r = dbm_r * cp - dbm_i * sp
                dbe_i = dbm_r * sp + dbm_i * cp
                fc_r = grav_pref * (Oc * dcm_r + Ob * dbe_r)
                fc_i = grav_pref * (Oc * dcm_i + Ob * dbe_i)

                dce_r = dcm_r * cp + dcm_i * sp
                dce_i = -dcm_r * sp + dcm_i * cp
                fb_r = grav_pref * (Oc * dce_r + Ob * dbm_r)
                fb_i = grav_pref * (Oc * dce_i + Ob * dbm_i)

                p_r = k2 * cs2_m * (dbm_r + dTm_r + dxe_fac * dxm_r)
                p_i = k2 * cs2_m * (dbm_i + dTm_i + dxe_fac * dxm_i)

                denom_c = 1.0 + 0.5 * dt * Hc_m
                tct_r = (tc0r + dt * (fc_r - 0.5 * Hc_m * tc0r)) / denom_c
                tct_i = (tc0i + dt * (fc_i - 0.5 * Hc_m * tc0i)) / denom_c
                dct_r = dc0r - 0.5 * dt * (tc0r + tct_r)
                dct_i = dc0i - 0.5 * dt * (tc0i + tct_i)

                denom_b = 1.0 + th_b * dt * (Hc_m + drag)
                tb_r = (tb0r + dt * (fb_r + p_r - om_b * (Hc_m + drag) * tb0r)) / denom_b
                tb_i = (tb0i + dt * (fb_i + p_i - om_b * (Hc_m + drag) * tb0i)) / denom_b
                db_r = db0r - 0.5 * dt * (tb0r + tb_r)
                db_i = db0i - 0.5 * dt * (tb0i + tb_i)
                ddb_r = -0.5 * (tb0r + tb_r)
                ddb_i = -0.5 * (tb0i + tb_i)

                sT_r = (2.0 / 3.0) * ddb_r + gC_m * (rat - 1.0) * dxe_fac2 * dxm_r
                sT_i = (2.0 / 3.0) * ddb_i + gC_m * (rat - 1.0) * dxe_fac2 * dxm_i
                denom_T = 1.0 + thT * dt * rT
                dT_r = (dT0r + dt * (sT_r - omT * rT * dT0r)) / denom_T
                dT_i = (dT0i + dt * (sT_i - omT * rT * dT0i)) / denom_T

                rx, sx_r, sx_i = _dxe_coeffs_lya_complex(
                    k, a_m, Hc_m, xe_m, xH_m, Tb_m, T0, n_H0, F_fudge,
                    dbm_r, dbm_i, dTm_r, dTm_i, tbm_r, tbm_i, lya_mode,
                )
                thx = 0.5 + 0.5 * (rx * dt) / (2.0 + rx * dt)
                omx = 1.0 - thx
                dx_r = (dx0r + dt * (sx_r - omx * rx * dx0r)) / (1.0 + thx * dt * rx)
                dx_i = (dx0i + dt * (sx_i - omx * rx * dx0i)) / (1.0 + thx * dt * rx)

            phi_bc += dphi
            eta += dt
        dx_re[i_out] = dx_r
        dx_im[i_out] = dx_i
    return dx_re, dx_im


@njit
def _eval_B_exact_orth_jit(
    k_val, dx_r, dx_i, v_par_amp, mu_val,
    eta_th, Hc_th, R_th, kp_th, C0_th,
    alpha_z, sig_orth_z, sig_vbc_0,
    dv_gb_L, Dz2_L, dlnq_L,
):
    """
    Compare (1) coherent-sigma_orth(z) B^2 vs (2) exact two-time orthogonal covariance B^2:
      <|L[v_orth]|^2>_exact = int dln q Dz2(q) |L[dv_gb(q, .)]|^2 - sig_vbc^2 |L[alpha]|^2.
    """
    nz = eta_th.shape[0]
    vb_pr = 0.0; vb_pi = 0.0; B_pr = 0.0; B_pi = 0.0
    vb_or = 0.0; vb_oi = 0.0; B_or = 0.0; B_oi = 0.0
    for iz in range(nz - 1):
        de = eta_th[iz + 1] - eta_th[iz]
        Hm = 0.5 * (Hc_th[iz] + Hc_th[iz + 1]); Rm = 0.5 * (R_th[iz] + R_th[iz + 1])
        kpm = 0.5 * (kp_th[iz] + kp_th[iz + 1]); C0m = 0.5 * (C0_th[iz] + C0_th[iz + 1])
        drag = kpm / Rm
        dxrm = 0.5 * (dx_r[iz] + dx_r[iz + 1]); dxim = 0.5 * (dx_i[iz] + dx_i[iz + 1])
        alm = 0.5 * (alpha_z[iz] + alpha_z[iz + 1]); som = 0.5 * (sig_orth_z[iz] + sig_orth_z[iz + 1])
        th = 0.5 + 0.5 * (drag * de) / (2.0 + drag * de); om = 1.0 - th
        den = 1.0 + th * de * (Hm + drag)

        vbprn = (vb_pr + de * (drag * dxrm * alm - om * (Hm + drag) * vb_pr)) / den
        vbpin = (vb_pi + de * (drag * dxim * alm - om * (Hm + drag) * vb_pi)) / den
        B_pr += -k_val * C0m * (th * vbprn + om * vb_pr) * de
        B_pi += -k_val * C0m * (th * vbpin + om * vb_pi) * de
        vb_pr, vb_pi = vbprn, vbpin

        vborn = (vb_or + de * (drag * dxrm * som - om * (Hm + drag) * vb_or)) / den
        vboin = (vb_oi + de * (drag * dxim * som - om * (Hm + drag) * vb_oi)) / den
        B_or += -k_val * C0m * (th * vborn + om * vb_or) * de
        B_oi += -k_val * C0m * (th * vboin + om * vb_oi) * de
        vb_or, vb_oi = vborn, vboin

    B_al2 = B_pr * B_pr + B_pi * B_pi
    B2_par = (1.0 - mu_val * mu_val) * (v_par_amp * v_par_amp) * B_al2
    B2_coh = B2_par + (2.0 / 3.0) * (B_or * B_or + B_oi * B_oi)

    nq = dv_gb_L.shape[0]
    B2_qsum = 0.0
    for iq in range(nq):
        vbr = 0.0; vbi = 0.0; Br = 0.0; Bi = 0.0
        for iz in range(nz - 1):
            de = eta_th[iz + 1] - eta_th[iz]
            Hm = 0.5 * (Hc_th[iz] + Hc_th[iz + 1]); Rm = 0.5 * (R_th[iz] + R_th[iz + 1])
            kpm = 0.5 * (kp_th[iz] + kp_th[iz + 1]); C0m = 0.5 * (C0_th[iz] + C0_th[iz + 1])
            drag = kpm / Rm
            dxrm = 0.5 * (dx_r[iz] + dx_r[iz + 1]); dxim = 0.5 * (dx_i[iz] + dx_i[iz + 1])
            vm = 0.5 * (dv_gb_L[iq, iz] + dv_gb_L[iq, iz + 1])
            th = 0.5 + 0.5 * (drag * de) / (2.0 + drag * de); om = 1.0 - th
            den = 1.0 + th * de * (Hm + drag)
            vbrn = (vbr + de * (drag * dxrm * vm - om * (Hm + drag) * vbr)) / den
            vbin = (vbi + de * (drag * dxim * vm - om * (Hm + drag) * vbi)) / den
            Br += -k_val * C0m * (th * vbrn + om * vbr) * de
            Bi += -k_val * C0m * (th * vbin + om * vbi) * de
            vbr, vbi = vbrn, vbin
        w = 0.5 if (iq == 0 or iq == nq - 1) else 1.0
        B2_qsum += w * dlnq_L * Dz2_L[iq] * (Br * Br + Bi * Bi)

    B2_orth_exact = max(0.0, B2_qsum - (sig_vbc_0 * sig_vbc_0) * B_al2)
    B2_exact = B2_par + (2.0 / 3.0) * B2_orth_exact
    return B2_coh, B2_exact


def compute_sobolev_diagnostics(bg: CosmologyBackground, k_list: list[float]) -> dict:
    """Compute physical wavelength / Sobolev length ratio across z = 1300..700."""
    z_list = [1300.0, 1100.0, 1000.0, 900.0, 800.0, 700.0]
    rows = []
    for z in z_list:
        a = 1.0 / (1.0 + z)
        H_cgs = float(bg.H_cgs(a))
        Tb = float(bg.T_b(a))
        v_th = np.sqrt(2.0 * K_B_CGS * Tb / M_P_CGS)
        L_sob_cm = v_th / H_cgs
        k_sob_lam = float(2.0 * np.pi * a * MPC_CM / L_sob_cm)
        entry = dict(z=z, Tb_K=Tb, L_Sobolev_kpc=L_sob_cm / (MPC_CM * 1e-3), k_lam_eq_Lsob_Mpc=k_sob_lam)
        for k in k_list:
            lam_phys = (2.0 * np.pi * a / k) * MPC_CM
            entry[f"lam_over_Lsob_k{int(round(k))}"] = float(lam_phys / L_sob_cm)
        rows.append(entry)
    return dict(rows=rows)


def run_lyalpha_tests():
    t0 = time.time()
    bg = CosmologyBackground(PLANCK2018, recomb_model="recfast")
    k_targets = [300.0, 1000.0, 3000.0, 6736.0]  # spanning local (300), boundary (1000), and non-local (3000, 6736 Mpc^-1)

    print("=== 1. Ly-alpha Sobolev Length Diagnostics ===")
    sob = compute_sobolev_diagnostics(bg, k_targets)
    for r in sob["rows"]:
        print(
            f"  z={r['z']:6.1f}: L_sob={r['L_Sobolev_kpc']:.4f} kpc | "
            f"k(lam=L_sob)={r['k_lam_eq_Lsob_Mpc']:.0f} Mpc^-1 | "
            f"lam/L_sob(300)={r['lam_over_Lsob_k300']:.2f} | "
            f"lam/L_sob(1000)={r['lam_over_Lsob_k1000']:.3f} | "
            f"lam/L_sob(3000)={r['lam_over_Lsob_k3000']:.3f} | "
            f"lam/L_sob(6736)={r['lam_over_Lsob_k6736']:.4f}"
        )

    # Common redshift grid from z=1800 to z=10, containing exact z=1090, 1000, 700
    z_hi = np.linspace(1800.0, 1090.0, 72, endpoint=False)
    z_mid = np.linspace(1090.0, 1000.0, 19, endpoint=False)
    z_rec = np.linspace(1000.0, 700.0, 61, endpoint=False)
    z_lo = np.geomspace(700.0, 10.0, 100)
    z_g = np.concatenate([z_hi, z_mid, z_rec, z_lo])
    a_g = 1.0 / (1.0 + z_g)
    eta_g = np.array([bg.eta_of_a(x) for x in a_g])
    Hc_g = bg.H_cal_of_a(a_g)
    R_g = bg.R_b_of_a(a_g)
    kp_g = np.array([bg.kappa_prime_Mpc(x) for x in a_g])
    C0_g = bg.mass_ratio_factor * bg.E_drag_pref0_G * a_g ** (-2)

    iz1090 = int(np.argmin(np.abs(z_g - 1090.0)))
    iz1000 = int(np.argmin(np.abs(z_g - 1000.0)))
    iz700 = int(np.argmin(np.abs(z_g - 700.0)))

    # Large-scale dv_gb(q, z) table for exact squeezed integral and TH10 conditional wind
    k_L = np.geomspace(1e-4, 20.0, 110)
    tab_L = m2.build_transfer_table(bg, k_L, z_g, lmax_nu=25, cfl=0.08, dt_lna_max=0.006)
    Dz2_L = bg.A_s * (k_L / bg.k_pivot) ** (bg.n_s - 1.0)
    dlnq_L = (np.log(k_L[-1]) - np.log(k_L[0])) / (len(k_L) - 1)

    # TH10 wind decomposition starting at z_match = 1090
    z_th = z_g[iz1090:]
    a_th = a_g[iz1090:]
    eta_th = eta_g[iz1090:]
    Hc_th = Hc_g[iz1090:]
    R_th = R_g[iz1090:]
    kp_th = kp_g[iz1090:]
    C0_th = C0_g[iz1090:]
    a_rec = float(a_th[0])

    # Restrict k_L <= 10 for TH10 large-scale velocity matching higher_order_vbc.py
    mask_L10 = k_L <= 10.0
    k_L10 = k_L[mask_L10]
    Dz2_L10 = Dz2_L[mask_L10]
    vbc_0 = tab_L["v_b"][mask_L10, iz1090] - tab_L["v_c"][mask_L10, iz1090]
    sig_vbc_0 = float(np.sqrt(np.trapezoid(Dz2_L10 * vbc_0 ** 2, np.log(k_L10))))
    alpha_z = np.zeros(len(z_th))
    sig_orth_z = np.zeros(len(z_th))
    for iz in range(len(z_th)):
        vgb = tab_L["dv_gb"][mask_L10, iz1090 + iz]
        cov = float(np.trapezoid(Dz2_L10 * vgb * vbc_0, np.log(k_L10)))
        var_g = float(np.trapezoid(Dz2_L10 * vgb ** 2, np.log(k_L10)))
        alpha_z[iz] = cov / max(sig_vbc_0 ** 2, 1e-30)
        sig_orth_z[iz] = np.sqrt(max(var_g - alpha_z[iz] ** 2 * sig_vbc_0 ** 2, 0.0))

    # 3D Maxwellian quadrature (matching solve_pc002765.py: n_v=10, n_mu=40)
    n_v, n_mu, v_max_sig = 10, 40, 3.5
    u_grid = np.linspace(0.5 * v_max_sig / n_v, v_max_sig * (1.0 - 0.5 / n_v), n_v)
    du = v_max_sig / n_v
    w_u = np.sqrt(54.0 / np.pi) * u_grid ** 2 * np.exp(-1.5 * u_grid ** 2) * du
    w_u /= np.sum(w_u)
    mu_grid = np.linspace(-1.0 + 1.0 / n_mu, 1.0 - 1.0 / n_mu, n_mu)
    w_mu = np.full(n_mu, 1.0 / n_mu)

    def eval_squeezed_vbc0(k_val, dxe_arr, z_start_src=1800.0):
        Dz_k = np.sqrt(bg.A_s * (k_val / bg.k_pivot) ** (bg.n_s - 1.0))
        Q2 = 0.0
        for iq in range(len(k_L)):
            dv = tab_L["dv_gb"][iq]
            vb2 = 0.0
            B = 0.0
            for iz in range(len(z_g) - 1):
                d_eta = eta_g[iz + 1] - eta_g[iz]
                Hm = 0.5 * (Hc_g[iz] + Hc_g[iz + 1])
                Rm = 0.5 * (R_g[iz] + R_g[iz + 1])
                kpm = 0.5 * (kp_g[iz] + kp_g[iz + 1])
                C0m = 0.5 * (C0_g[iz] + C0_g[iz + 1])
                drag = kpm / Rm
                zm = 0.5 * (z_g[iz] + z_g[iz + 1])
                src = drag * 0.5 * (dxe_arr[iz] + dxe_arr[iz + 1]) * 0.5 * (dv[iz] + dv[iz + 1]) if zm <= z_start_src else 0.0
                th = 0.5 + 0.5 * (drag * d_eta) / (2.0 + drag * d_eta)
                om = 1.0 - th
                vb2_n = (vb2 + d_eta * (src - om * (Hm + drag) * vb2)) / (1.0 + th * d_eta * (Hm + drag))
                B += -k_val * C0m * (th * vb2_n + om * vb2) * d_eta
                vb2 = vb2_n
            w = 0.5 if (iq == 0 or iq == len(k_L) - 1) else 1.0
            Q2 += w * dlnq_L * (2.0 / 3.0) * Dz2_L[iq] * (Dz_k ** 2) * (B ** 2)
        return float(np.sqrt(Q2))

    def integrate_th10_B2(k_val, dx_r, dx_i, v_par_amp, mu_val):
        vb_pr = 0.0; vb_pi = 0.0; B_pr = 0.0; B_pi = 0.0
        vb_or = 0.0; vb_oi = 0.0; B_or = 0.0; B_oi = 0.0
        for iz in range(len(z_th) - 1):
            d_eta = eta_th[iz + 1] - eta_th[iz]
            Hm = 0.5 * (Hc_th[iz] + Hc_th[iz + 1])
            Rm = 0.5 * (R_th[iz] + R_th[iz + 1])
            kpm = 0.5 * (kp_th[iz] + kp_th[iz + 1])
            C0m = 0.5 * (C0_th[iz] + C0_th[iz + 1])
            drag = kpm / Rm
            dxr_m = 0.5 * (dx_r[iz] + dx_r[iz + 1])
            dxi_m = 0.5 * (dx_i[iz] + dx_i[iz + 1])
            al_m = 0.5 * (alpha_z[iz] + alpha_z[iz + 1])
            so_m = 0.5 * (sig_orth_z[iz] + sig_orth_z[iz + 1])
            th = 0.5 + 0.5 * (drag * d_eta) / (2.0 + drag * d_eta)
            om = 1.0 - th
            den = 1.0 + th * d_eta * (Hm + drag)

            vp_m = al_m * v_par_amp
            vbp_rn = (vb_pr + d_eta * (drag * dxr_m * vp_m - om * (Hm + drag) * vb_pr)) / den
            vbp_in = (vb_pi + d_eta * (drag * dxi_m * vp_m - om * (Hm + drag) * vb_pi)) / den
            B_pr += -k_val * C0m * (th * vbp_rn + om * vb_pr) * d_eta
            B_pi += -k_val * C0m * (th * vbp_in + om * vb_pi) * d_eta
            vb_pr, vb_pi = vbp_rn, vbp_in

            vbo_rn = (vb_or + d_eta * (drag * dxr_m * so_m - om * (Hm + drag) * vb_or)) / den
            vbo_in = (vb_oi + d_eta * (drag * dxi_m * so_m - om * (Hm + drag) * vb_oi)) / den
            B_or += -k_val * C0m * (th * vbo_rn + om * vb_or) * d_eta
            B_oi += -k_val * C0m * (th * vbo_in + om * vb_oi) * d_eta
            vb_or, vb_oi = vbo_rn, vbo_in
        return (1.0 - mu_val ** 2) * (B_pr ** 2 + B_pi ** 2) + (2.0 / 3.0) * (B_or ** 2 + B_oi ** 2)

    modes = [
        (0, "baseline_dlnKH_0"),
        (1, "isotropic_neg_tb_over_3H"),
        (2, "nonlocal_dCr_0"),
        (3, "longitudinal_1D_neg_tb_over_H"),
        (4, "sobolev_smoothed_iso"),
    ]

    out = dict(sobolev_diagnostics=sob["rows"], sig_vbc_1090_kms=sig_vbc_0 * C_CGS / 1e5, results={})
    base_trajs = {}

    for k_val in k_targets:
        print(f"\n=== 2. Ly-alpha Escape-Rate Tests at k = {k_val:.1f} Mpc^-1 ({k_val/bg.h:.1f} h/Mpc) ===")
        Dz_k = float(np.sqrt(bg.A_s * (k_val / bg.k_pivot) ** (bg.n_s - 1.0)))
        skip_z = float(max(2000.0, min(5e7, 1e6 * (k_val / (6.0 * 4061.0)) ** (2.0 / 3.0))))
        r0 = solve_mode_fast(
            bg, float(k_val), np.array([1800.0]),
            lmax_g=60, lmax_nu=20, with_pol=True, with_delta_xe=True,
            with_baryon_pressure=True, cfl=0.06, dt_lna_max=0.004, skip_rad_below_z=skip_z,
        )
        dc0, tc0 = float(r0["delta_c"][0]), float(r0["v_c"][0] * k_val)
        db0, tb0 = float(r0["delta_b"][0]), float(r0["v_b"][0] * k_val)
        dTb0, dxe0 = float(r0["delta_Tb"][0]), float(r0["delta_xe"][0])

        k_res = {}
        q0_ref = None
        qth_ref = None
        for mode_id, label in modes:
            dc_a, tc_a, db_a, tb_a, dT_a, dx_a = solve_subhorizon_lya_jit(
                float(k_val), eta_g, dc0, tc0, db0, tb0, dTb0, dxe0,
                bg.H0_Mpc, bg.Omega_b, bg.Omega_c, bg.T0, bg.n_H0, bg.f_He, 1.14,
                bg._lneta_min, bg._lneta_inv_dx, bg._tab_a, bg._tab_Hcal, bg._tab_R,
                bg._tab_kp, bg._tab_xe, bg._tab_xH, bg._tab_Tb, bg._tab_gC_Mpc, bg._tab_cs_iso2,
                mode_id, 0.06, 0.004,
            )
            Q_sq_full = eval_squeezed_vbc0(float(k_val), dx_a, 1800.0)
            Q_sq_lt700 = eval_squeezed_vbc0(float(k_val), dx_a, 700.0)

            # TH10 v_bc-averaged run initialized at z=1090 from the SAME Ly-alpha mode!
            dc_m, tc_m, db_m, tb_m, dT_m, dx_m = (
                float(dc_a[iz1090]), float(tc_a[iz1090]), float(db_a[iz1090]),
                float(tb_a[iz1090]), float(dT_a[iz1090]), float(dx_a[iz1090]),
            )
            B2_th_avg = 0.0
            for iu, u in enumerate(u_grid):
                vbc_u = float(u * sig_vbc_0)
                for im, mu in enumerate(mu_grid):
                    dxr, dxi = solve_th10_lya_jit(
                        float(k_val), vbc_u, a_rec, float(mu), eta_th,
                        dc_m, tc_m, db_m, tb_m, dT_m, dx_m,
                        bg.H0_Mpc, bg.Omega_b, bg.Omega_c, bg.T0, bg.n_H0, bg.f_He, 1.14,
                        bg._lneta_min, bg._lneta_inv_dx, bg._tab_a, bg._tab_Hcal, bg._tab_R,
                        bg._tab_kp, bg._tab_xe, bg._tab_xH, bg._tab_Tb, bg._tab_gC_Mpc, bg._tab_cs_iso2,
                        mode_id, 0.08, 0.008,
                    )
                    B2_th_avg += w_u[iu] * w_mu[im] * integrate_th10_B2(
                        float(k_val), dxr * Dz_k, dxi * Dz_k, float(u * sig_vbc_0), float(mu)
                    )
            Q_th_avg = float(np.sqrt(B2_th_avg))

            # TH10 v_bc=0 control (for ratio)
            dxr0, dxi0 = solve_th10_lya_jit(
                float(k_val), 0.0, a_rec, 0.0, eta_th,
                dc_m, tc_m, db_m, tb_m, dT_m, dx_m,
                bg.H0_Mpc, bg.Omega_b, bg.Omega_c, bg.T0, bg.n_H0, bg.f_He, 1.14,
                bg._lneta_min, bg._lneta_inv_dx, bg._tab_a, bg._tab_Hcal, bg._tab_R,
                bg._tab_kp, bg._tab_xe, bg._tab_xH, bg._tab_Tb, bg._tab_gC_Mpc, bg._tab_cs_iso2,
                mode_id, 0.08, 0.008,
            )
            B2_th0 = 0.0
            for iu, u in enumerate(u_grid):
                for im, mu in enumerate(mu_grid):
                    B2_th0 += w_u[iu] * w_mu[im] * integrate_th10_B2(
                        float(k_val), dxr0 * Dz_k, dxi0 * Dz_k, float(u * sig_vbc_0), float(mu)
                    )
            Q_th_vbc0 = float(np.sqrt(B2_th0))

            if q0_ref is None:
                q0_ref = Q_sq_full
                qth_ref = Q_th_avg
            pct_vbc0 = (Q_sq_full / q0_ref - 1.0) * 100.0
            pct_th = (Q_th_avg / qth_ref - 1.0) * 100.0
            frac_lt700 = Q_sq_lt700 / Q_sq_full

            print(
                f"  [{label:30s}] dxe(1000)={dx_a[iz1000]:+.4f} | "
                f"vbc=0: {Q_sq_full:.4e} G ({pct_vbc0:+5.1f}%, z<700={frac_lt700*100:4.1f}%) | "
                f"TH10 avg: {Q_th_avg:.4e} G ({pct_th:+5.1f}%, sup={Q_th_avg/Q_th_vbc0:.3f})"
            )
            k_res[label] = dict(
                dxe_z1000=float(dx_a[iz1000]),
                Q_squeezed_vbc0_z10=Q_sq_full,
                Q_squeezed_vbc0_zlt700=Q_sq_lt700,
                frac_zlt700=float(frac_lt700),
                shift_vbc0_pct=float(pct_vbc0),
                Q_th10_vbc0_z10=Q_th_vbc0,
                Q_th10_avg_z10=Q_th_avg,
                th10_suppression=float(Q_th_avg / Q_th_vbc0),
                shift_th10_pct=float(pct_th),
            )
            if mode_id == 0:
                base_trajs[k_val] = (dc_a.copy(), tc_a.copy(), db_a.copy(), tb_a.copy(), dT_a.copy(), dx_a.copy())
        out["results"][f"k_{int(round(k_val))}_Mpc"] = k_res

    # === 3. TH10 Matching-Redshift Sensitivity at k = 6736 Mpc^-1 (baseline mode 0) ===
    print("\n=== 3. TH10 z_match Sensitivity at k = 6736 Mpc^-1 (baseline dln K_H = 0) ===")
    dc_b, tc_b, db_b, tb_b, dT_b, dx_b = base_trajs[6736.0]
    Dz_6736 = float(np.sqrt(bg.A_s * (6736.0 / bg.k_pivot) ** (bg.n_s - 1.0)))
    zmatch_rows = []
    for zm_req in [1060.0, 1090.0, 1150.0, 1300.0]:
        izm = int(np.argmin(np.abs(z_g - zm_req)))
        z_act = float(z_g[izm])
        a_m0 = float(a_g[izm])
        eta_m = eta_g[izm:]
        Hc_m = Hc_g[izm:]; R_m = R_g[izm:]; kp_m = kp_g[izm:]; C0_m = C0_g[izm:]
        vbc_m = tab_L["v_b"][mask_L10, izm] - tab_L["v_c"][mask_L10, izm]
        sig_m = float(np.sqrt(np.trapezoid(Dz2_L10 * vbc_m ** 2, np.log(k_L10))))
        al_m_arr = np.zeros(len(eta_m)); so_m_arr = np.zeros(len(eta_m))
        for iz in range(len(eta_m)):
            vgb = tab_L["dv_gb"][mask_L10, izm + iz]
            cov = float(np.trapezoid(Dz2_L10 * vgb * vbc_m, np.log(k_L10)))
            varg = float(np.trapezoid(Dz2_L10 * vgb ** 2, np.log(k_L10)))
            al_m_arr[iz] = cov / max(sig_m ** 2, 1e-30)
            so_m_arr[iz] = np.sqrt(max(varg - al_m_arr[iz] ** 2 * sig_m ** 2, 0.0))

        def _int_b2(dx_r, dx_i, v_par_amp, mu_val):
            vb_pr = 0.0; vb_pi = 0.0; B_pr = 0.0; B_pi = 0.0
            vb_or = 0.0; vb_oi = 0.0; B_or = 0.0; B_oi = 0.0
            for iz in range(len(eta_m) - 1):
                de = eta_m[iz + 1] - eta_m[iz]
                Hm = 0.5 * (Hc_m[iz] + Hc_m[iz + 1]); Rm = 0.5 * (R_m[iz] + R_m[iz + 1])
                kpm = 0.5 * (kp_m[iz] + kp_m[iz + 1]); C0m = 0.5 * (C0_m[iz] + C0_m[iz + 1])
                drag = kpm / Rm
                dxrm = 0.5 * (dx_r[iz] + dx_r[iz + 1]); dxim = 0.5 * (dx_i[iz] + dx_i[iz + 1])
                alm = 0.5 * (al_m_arr[iz] + al_m_arr[iz + 1]); som = 0.5 * (so_m_arr[iz] + so_m_arr[iz + 1])
                th = 0.5 + 0.5 * (drag * de) / (2.0 + drag * de); om = 1.0 - th
                den = 1.0 + th * de * (Hm + drag)
                vpm = alm * v_par_amp
                vbprn = (vb_pr + de * (drag * dxrm * vpm - om * (Hm + drag) * vb_pr)) / den
                vbpin = (vb_pi + de * (drag * dxim * vpm - om * (Hm + drag) * vb_pi)) / den
                B_pr += -6736.0 * C0m * (th * vbprn + om * vb_pr) * de
                B_pi += -6736.0 * C0m * (th * vbpin + om * vb_pi) * de
                vb_pr, vb_pi = vbprn, vbpin
                vborn = (vb_or + de * (drag * dxrm * som - om * (Hm + drag) * vb_or)) / den
                vboin = (vb_oi + de * (drag * dxim * som - om * (Hm + drag) * vb_oi)) / den
                B_or += -6736.0 * C0m * (th * vborn + om * vb_or) * de
                B_oi += -6736.0 * C0m * (th * vboin + om * vb_oi) * de
                vb_or, vb_oi = vborn, vboin
            return (1.0 - mu_val ** 2) * (B_pr ** 2 + B_pi ** 2) + (2.0 / 3.0) * (B_or ** 2 + B_oi ** 2)

        B2_avg = 0.0
        for iu, u in enumerate(u_grid):
            for im, mu in enumerate(mu_grid):
                dxr, dxi = solve_th10_lya_jit(
                    6736.0, float(u * sig_m), a_m0, float(mu), eta_m,
                    float(dc_b[izm]), float(tc_b[izm]), float(db_b[izm]), float(tb_b[izm]), float(dT_b[izm]), float(dx_b[izm]),
                    bg.H0_Mpc, bg.Omega_b, bg.Omega_c, bg.T0, bg.n_H0, bg.f_He, 1.14,
                    bg._lneta_min, bg._lneta_inv_dx, bg._tab_a, bg._tab_Hcal, bg._tab_R,
                    bg._tab_kp, bg._tab_xe, bg._tab_xH, bg._tab_Tb, bg._tab_gC_Mpc, bg._tab_cs_iso2,
                    0, 0.08, 0.008,
                )
                B2_avg += w_u[iu] * w_mu[im] * _int_b2(dxr * Dz_6736, dxi * Dz_6736, float(u * sig_m), float(mu))
        dxr0, dxi0 = solve_th10_lya_jit(
            6736.0, 0.0, a_m0, 0.0, eta_m,
            float(dc_b[izm]), float(tc_b[izm]), float(db_b[izm]), float(tb_b[izm]), float(dT_b[izm]), float(dx_b[izm]),
            bg.H0_Mpc, bg.Omega_b, bg.Omega_c, bg.T0, bg.n_H0, bg.f_He, 1.14,
            bg._lneta_min, bg._lneta_inv_dx, bg._tab_a, bg._tab_Hcal, bg._tab_R,
            bg._tab_kp, bg._tab_xe, bg._tab_xH, bg._tab_Tb, bg._tab_gC_Mpc, bg._tab_cs_iso2,
            0, 0.08, 0.008,
        )
        B2_0 = 0.0
        for iu, u in enumerate(u_grid):
            for im, mu in enumerate(mu_grid):
                B2_0 += w_u[iu] * w_mu[im] * _int_b2(dxr0 * Dz_6736, dxi0 * Dz_6736, float(u * sig_m), float(mu))
        qm_0 = float(np.sqrt(B2_0)); qm_avg = float(np.sqrt(B2_avg))
        print(f"  z_match={z_act:6.1f} (sig_vbc={sig_m*C_CGS/1e5:5.2f} km/s): Q_vbc0={qm_0:.4e} G | Q_avg={qm_avg:.4e} G | sup={qm_avg/qm_0:.3f}")
        zmatch_rows.append(dict(z_match=z_act, sig_vbc_kms=float(sig_m * C_CGS / 1e5), Q_th10_vbc0_z10=qm_0, Q_th10_avg_z10=qm_avg, th10_suppression=float(qm_avg / qm_0)))
    out["th10_zmatch_sensitivity_k6736"] = zmatch_rows

    # === 4. Exact Two-Time Orthogonal Wind Covariance vs Coherent-sigma_orth(z) TH10 Check ===
    print("\n=== 4. Exact Two-Time Orthogonal Covariance vs Coherent-sigma_orth TH10 (z_match=1090, baseline) ===")
    dv_gb_L10_th = np.ascontiguousarray(tab_L["dv_gb"][mask_L10, iz1090:])
    dlnq_L10 = (np.log(k_L10[-1]) - np.log(k_L10[0])) / (len(k_L10) - 1)
    orth_rows = []
    for k_val in k_targets:
        dc_a, tc_a, db_a, tb_a, dT_a, dx_a = base_trajs[k_val]
        Dz_k = float(np.sqrt(bg.A_s * (k_val / bg.k_pivot) ** (bg.n_s - 1.0)))
        dc_m, tc_m, db_m, tb_m, dT_m, dx_m = (
            float(dc_a[iz1090]), float(tc_a[iz1090]), float(db_a[iz1090]),
            float(tb_a[iz1090]), float(dT_a[iz1090]), float(dx_a[iz1090]),
        )
        B2_coh_s = 0.0; B2_ex_s = 0.0
        for iu, u in enumerate(u_grid):
            for im, mu in enumerate(mu_grid):
                dxr, dxi = solve_th10_lya_jit(
                    float(k_val), float(u * sig_vbc_0), a_rec, float(mu), eta_th,
                    dc_m, tc_m, db_m, tb_m, dT_m, dx_m,
                    bg.H0_Mpc, bg.Omega_b, bg.Omega_c, bg.T0, bg.n_H0, bg.f_He, 1.14,
                    bg._lneta_min, bg._lneta_inv_dx, bg._tab_a, bg._tab_Hcal, bg._tab_R,
                    bg._tab_kp, bg._tab_xe, bg._tab_xH, bg._tab_Tb, bg._tab_gC_Mpc, bg._tab_cs_iso2,
                    0, 0.08, 0.008,
                )
                bc, be = _eval_B_exact_orth_jit(
                    float(k_val), dxr * Dz_k, dxi * Dz_k, float(u * sig_vbc_0), float(mu),
                    eta_th, Hc_th, R_th, kp_th, C0_th, alpha_z, sig_orth_z, sig_vbc_0,
                    dv_gb_L10_th, Dz2_L10, dlnq_L10,
                )
                B2_coh_s += w_u[iu] * w_mu[im] * bc
                B2_ex_s += w_u[iu] * w_mu[im] * be
        dxr0, dxi0 = solve_th10_lya_jit(
            float(k_val), 0.0, a_rec, 0.0, eta_th,
            dc_m, tc_m, db_m, tb_m, dT_m, dx_m,
            bg.H0_Mpc, bg.Omega_b, bg.Omega_c, bg.T0, bg.n_H0, bg.f_He, 1.14,
            bg._lneta_min, bg._lneta_inv_dx, bg._tab_a, bg._tab_Hcal, bg._tab_R,
            bg._tab_kp, bg._tab_xe, bg._tab_xH, bg._tab_Tb, bg._tab_gC_Mpc, bg._tab_cs_iso2,
            0, 0.08, 0.008,
        )
        B2c0 = 0.0; B2e0 = 0.0
        for iu, u in enumerate(u_grid):
            for im, mu in enumerate(mu_grid):
                bc, be = _eval_B_exact_orth_jit(
                    float(k_val), dxr0 * Dz_k, dxi0 * Dz_k, float(u * sig_vbc_0), float(mu),
                    eta_th, Hc_th, R_th, kp_th, C0_th, alpha_z, sig_orth_z, sig_vbc_0,
                    dv_gb_L10_th, Dz2_L10, dlnq_L10,
                )
                B2c0 += w_u[iu] * w_mu[im] * bc
                B2e0 += w_u[iu] * w_mu[im] * be
        qc, qe = float(np.sqrt(B2_coh_s)), float(np.sqrt(B2_ex_s))
        qc0, qe0 = float(np.sqrt(B2c0)), float(np.sqrt(B2e0))
        print(
            f"  k={k_val:6.0f} Mpc^-1: TH10 coh={qc:.4e} vs exact_orth={qe:.4e} G ({(qe/qc-1)*100:+5.2f}%) | "
            f"vbc=0 coh={qc0:.4e} vs exact={qe0:.4e} ({(qe0/qc0-1)*100:+5.2f}%) | sup={qe/qe0:.3f}"
        )
        orth_rows.append(dict(
            k_Mpc=float(k_val), Q_th10_coh_G=qc, Q_th10_exact_orth_G=qe,
            shift_th10_pct=float((qe / qc - 1.0) * 100.0),
            Q_vbc0_coh_G=qc0, Q_vbc0_exact_orth_G=qe0,
            shift_vbc0_pct=float((qe0 / qc0 - 1.0) * 100.0),
            exact_orth_suppression=float(qe / qe0),
        ))
    out["exact_orth_covariance_check"] = orth_rows

    out["runtime_s"] = float(time.time() - t0)
    out_path = Path(__file__).resolve().parent / "lyalpha_sobolev_summary.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['runtime_s']:.1f}s")


if __name__ == "__main__":
    run_lyalpha_tests()

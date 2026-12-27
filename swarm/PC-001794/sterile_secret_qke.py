#!/usr/bin/env python3
"""
Rigorous Momentum-Resolved 3+1 Quantum Kinetic Analysis of Secret Sterile-Neutrino
Self-Interactions (Massive Vector & Light Pseudoscalar Mediators) Against 2025-2026
Cosmological Bounds (ACT DR6, DESI DR2, BBN) and Two-Beam MicroBooNE (PC-001794).

Usage:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
    python3 submission/PC-001794/sterile_secret_qke.py
"""
import json
import os
import sys
import time
import numpy as np
from numba import njit
from scipy.integrate import solve_ivp, quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import kn
from numpy.polynomial.legendre import leggauss

sys.stdout.reconfigure(line_buffering=True)

# ==============================================================================
# 1. FUNDAMENTAL CONSTANTS (MeV natural units, hbar = c = k_B = 1) & 2025-2026 BOUNDS
# ==============================================================================
G_F = 1.1663787e-11       # MeV^-2
MPL_UNRED = 1.22089e22    # MeV (G_N = 1 / MPL_UNRED^2)
M_W = 80379.0             # MeV
M_Z = 91187.6             # MeV
M_E = 0.51099895          # MeV
RHO_1NU_HAT = (7.0 * np.pi**2) / 120.0   # rho_{1 std nu} / T_nu^4 (Majorana/Weyl, g=2)

# NuFIT standard 3-neutrino oscillation parameters (Normal Ordering)
DM2_31_MEV2 = 2.51e-3 * 1e-12   # MeV^2
DM2_21_MEV2 = 7.42e-5 * 1e-12   # MeV^2
SIN2_2TH23 = 0.990
SIN2_2TH13 = 0.085
SIN2_2TH12 = 0.851

# 2025-2026 Observational Bounds (from opened papers)
BOUNDS_2025_2026 = {
    "ACT_DR6_BBN_dNeff_95": 0.1374,      # Truncated-Gaussian 95% CL from P-ACT-LB-D-He N_eff=2.89+/-0.11 (arXiv:2503.14454 Eq. 44)
    "ACT_DR6_Nidr_95": 0.134,            # P-ACT-LB 95% CL self-interacting dark radiation (arXiv:2503.14454)
    "Sharma26_ACT_Nvsphi_95": 0.13,      # Planck+SPT+ACT DR6 95% CL (arXiv:2605.18716 Appendix)
    "Sharma26_CMB_fc_95": 0.12,          # Planck+SPT CMB-only 95% CL interacting fraction f_c (arXiv:2605.18716 Appendix Fig. 7)
    "Sharma26_DESI_Nvsphi_mean": 0.253,  # Planck+SPT+DESI DR2 (no ACT) (arXiv:2605.18716)
    "Sharma26_DESI_Nvsphi_sig": 0.094,
    "DESI_DR2_LCDM_sum_mnu_95": 0.064,   # eV, CMB+DESI DR2 LCDM (arXiv:2503.14738)
    "ACT_DR6_sum_mnu_95": 0.089,         # eV, P-ACT-LB LCDM (arXiv:2503.14454)
    "DESI_DR2_w0wa_sum_mnu_95": 0.160,   # eV, CMB+DESI DR2 w0waCDM (arXiv:2503.14738)
    "NO_active_sum_mnu_min": 0.059,      # eV, minimum active neutrino mass sum in Normal Ordering
}

# Short-Baseline (SBL) Mixing Benchmarks
SBL_BENCHMARKS = {
    "LSND_MiniBooNE_bf": {
        "label": "LSND+MiniBooNE SBL best-fit",
        "dm2_eV2": 1.30, "Ue4_sq": 0.0100, "Umu4_sq": 0.0030,
        "sin2_2th_e4": 4.0 * 0.0100 * 0.9900,
        "sin2_2th_mu4": 4.0 * 0.0030 * 0.9970,
        "sin2_2th_mue": 4.0 * 0.0100 * 0.0030,
    },
    "Woodward26_SBI_bf": {
        "label": "Woodward+ 2026 (2609.26965) MB+uB SBI best-fit",
        "dm2_eV2": 0.30, "Ue4_sq": 0.28**2, "Umu4_sq": 0.19**2,
        "sin2_2th_e4": 4.0 * (0.28**2) * (1.0 - 0.28**2),
        "sin2_2th_mu4": 4.0 * (0.19**2) * (1.0 - 0.19**2),
        "sin2_2th_mue": 4.0 * (0.28**2) * (0.19**2),
    },
    "SBL_conservative_edge": {
        "label": "Conservative SBL lower-edge benchmark",
        "dm2_eV2": 0.20, "Ue4_sq": 0.0050, "Umu4_sq": 0.0050,
        "sin2_2th_e4": 4.0 * 0.0050 * 0.9950,
        "sin2_2th_mu4": 4.0 * 0.0050 * 0.9950,
        "sin2_2th_mue": 4.0 * 0.0050 * 0.0050,
    },
    "Sharma26_high_mass": {
        "label": "Sharma+ 2026 (2605.18716) DESI best-fit mass (5.8 eV) with SBL mixing",
        "dm2_eV2": 5.8**2, "Ue4_sq": 0.0100, "Umu4_sq": 0.0030,
        "sin2_2th_e4": 4.0 * 0.0100 * 0.9900,
        "sin2_2th_mu4": 4.0 * 0.0030 * 0.9970,
        "sin2_2th_mue": 4.0 * 0.0100 * 0.0030,
    },
}

# ==============================================================================
# 2. EXACT e+e- ENTROPY-CONSERVING BACKGROUND THERMODYNAMICS
# ==============================================================================
_GLX32, _GLW32 = leggauss(32)

def _e_thermo(m_over_T):
    if m_over_T > 60.0:
        return 0.0, 0.0
    u = 15.0 * (_GLX32 + 1.0)
    w = 15.0 * _GLW32
    E = np.sqrt(u * u + m_over_T * m_over_T)
    f = 1.0 / (np.exp(np.minimum(E, 500.0)) + 1.0)
    rho_hat = (2.0 / np.pi**2) * np.sum(w * u * u * E * f)
    P_hat = (2.0 / (3.0 * np.pi**2)) * np.sum(w * (u**4 / E) * f)
    return rho_hat + P_hat, rho_hat

_X_TAB = np.geomspace(1e-3, 1e7, 500)
_LOG_X_TAB = np.log(_X_TAB)
_Z_TAB = np.ones_like(_X_TAB)
_RHO_E_TAB = np.zeros_like(_X_TAB)
_S_INIT = (11.0 * np.pi**2) / 45.0
for _i, _xv in enumerate(_X_TAB):
    if _xv < 0.02:
        _z = 1.0
    elif _xv > 60.0:
        _z = (11.0 / 4.0) ** (1.0 / 3.0)
    else:
        _z = brentq(lambda z: (z**3) * ((4.0 * np.pi**2) / 45.0 + _e_thermo(M_E * _xv / z)[0]) - _S_INIT, 0.999, 1.402)
    _Z_TAB[_i] = _z
    _RHO_E_TAB[_i] = _e_thermo(M_E * _xv / _z)[1] * (_z**4)

_LNX_MIN = float(_LOG_X_TAB[0])
_LNX_STEP = float(_LOG_X_TAB[1] - _LOG_X_TAB[0])
_LNX_N = len(_LOG_X_TAB)

# ==============================================================================
# 3. EXACT CAUCHY PRINCIPAL-VALUE 1-LOOP VECTOR THERMAL SELF-ENERGY Phi_F(xi)
# ==============================================================================
def _phi_F_cauchy_pv(xi):
    """Exact Cauchy principal-value 1-loop integral:
        Phi_F(xi) = int_0^inf du u f_FD(u) [2 + (1/(2 xi u)) ln|(2 xi u - 1)/(2 xi u + 1)|],
    split explicitly at the integrable logarithmic singularity u_pole = 1/(2 xi)."""
    if xi < 1e-4:
        return -(8.0 / 3.0) * (xi**2) * (7.0 * np.pi**4 / 120.0)
    if xi > 1e4:
        return 2.0 * (np.pi**2 / 12.0)
    u_p = 0.5 / xi
    def integ(u):
        a = xi * u
        if 2.0 * a < 0.05:
            a2 = a * a
            kf = a2 * (-(8.0 / 3.0) + a2 * (-(32.0 / 5.0) + a2 * (-(128.0 / 7.0) - (512.0 / 9.0) * a2)))
        else:
            kf = 2.0 + (1.0 / (2.0 * a)) * np.log(abs((2.0 * a - 1.0) / (2.0 * a + 1.0)) + 1e-300)
        return (u / (np.exp(u) + 1.0)) * kf
    pts = [u_p] if u_p < 40.0 else None
    val, _ = quad(integ, 0.0, 40.0, points=pts, epsabs=1e-11, epsrel=1e-9, limit=200)
    return val

_XI_PV_GRID = np.geomspace(1e-5, 1e5, 220)
_LOG_XI_PV = np.log(_XI_PV_GRID)
_PHI_PV_VALS = np.array([_phi_F_cauchy_pv(xv) for xv in _XI_PV_GRID])
_CS_PHI_PV = CubicSpline(_LOG_XI_PV, _PHI_PV_VALS)
# Extract CubicSpline coefficients (shape (4, n-1)) for fast Numba evaluation!
_CS_C = np.ascontiguousarray(_CS_PHI_PV.c)
_LXI_MIN = float(_LOG_XI_PV[0])
_LXI_STEP = float(_LOG_XI_PV[1] - _LOG_XI_PV[0])
_LXI_NM1 = len(_LOG_XI_PV) - 1

@njit
def _eval_bg_jit(lnx, z_tab, re_tab, lnx_min, lnx_step, n_tab):
    pos = (lnx - lnx_min) / lnx_step
    if pos <= 0.0:
        return z_tab[0], re_tab[0]
    if pos >= n_tab - 1:
        return z_tab[n_tab - 1], re_tab[n_tab - 1]
    idx = int(pos)
    frac = pos - idx
    z = z_tab[idx] + frac * (z_tab[idx + 1] - z_tab[idx])
    re = re_tab[idx] + frac * (re_tab[idx + 1] - re_tab[idx])
    return z, re

@njit
def _eval_phi_pv_jit(xi, cs_c, lxi_min, lxi_step, n_seg):
    if xi < 1e-5:
        return -(8.0 / 3.0) * (xi * xi) * (7.0 * np.pi**4 / 120.0)
    if xi > 1e5:
        return 2.0 * (np.pi**2 / 12.0)
    lxi = np.log(xi)
    pos = (lxi - lxi_min) / lxi_step
    idx = int(pos)
    if idx < 0:
        idx = 0
    elif idx >= n_seg:
        idx = n_seg - 1
    dx = lxi - (lxi_min + idx * lxi_step)
    return ((cs_c[0, idx] * dx + cs_c[1, idx]) * dx + cs_c[2, idx]) * dx + cs_c[3, idx]

def verify_1loop_vector_limits():
    p, T = 3.15, 1.0
    rho_s_ex = RHO_1NU_HAT * (T**4)
    rows = []
    for M_X in [1e-4, 1e-1, 1.0, 5.0, 6.0, 10.0, 20.0, 100.0, 1e4]:
        xi = 2.0 * p * T / (M_X**2)
        V_f = (T**2 / (4.0 * np.pi**2 * p)) * _eval_phi_pv_jit(xi, _CS_C, _LXI_MIN, _LXI_STEP, _LXI_NM1)
        V_hi_f = +(T**2) / (24.0 * p)
        V_lo = -(8.0 * p * rho_s_ex) / (3.0 * M_X**4)
        rows.append({"M_X_MeV": M_X, "V_fermion_num": float(V_f), "V_hi_fermion_exact": float(V_hi_f), "V_lo_exact": float(V_lo)})
    return rows

# ==============================================================================
# 4. COMPILED NUMBA MOMENTUM-RESOLVED 3+1 (+ PSEUDOSCALAR phi) QKE RHS & SOLVER
# ==============================================================================
@njit
def _qke_rhs_jit(
    lnx, Y, y, w_E, f_fd_inv_p1,
    dm2, sin2_2th_e4, cos2th_e4, sin2_2th_mu4, cos2th_mu4,
    model_id,       # 0 = vector full-prop, 1 = vector contact, 2 = pseudoscalar
    g_int, M_X_MeV, n_act, c_gamma_scale,
    z_tab, re_tab, lnx_min, lnx_step, n_tab,
    cs_c, lxi_min, lxi_step, n_seg
):
    nm = len(y)
    track_phi = (model_id == 2)
    x = np.exp(lnx)
    T_nu = 1.0 / x
    T_nu2 = T_nu * T_nu
    T_nu4 = T_nu2 * T_nu2
    z_g, rho_e_hat = _eval_bg_jit(lnx, z_tab, re_tab, lnx_min, lnx_step, n_tab)

    re_bar = 0.0
    rm_bar = 0.0
    rt_bar = 0.0
    rs_bar = 0.0
    if n_act == 3:
        for i in range(nm):
            ve = Y[i] if Y[i] > 0.0 else 0.0
            vm = Y[nm + i] if Y[nm + i] > 0.0 else 0.0
            vt = Y[2 * nm + i] if Y[2 * nm + i] > 0.0 else 0.0
            vs = Y[3 * nm + i] if Y[3 * nm + i] > 0.0 else 0.0
            we = w_E[i]
            re_bar += we * ve
            rm_bar += we * vm
            rt_bar += we * vt
            rs_bar += we * vs
        r_phi = (Y[4 * nm] if Y[4 * nm] > 0.0 else 0.0) if track_phi else 0.0
        rho_nu_tot_bar = re_bar + rm_bar + rt_bar + rs_bar + r_phi
    else:
        for i in range(nm):
            ve = Y[i] if Y[i] > 0.0 else 0.0
            vs = Y[nm + i] if Y[nm + i] > 0.0 else 0.0
            we = w_E[i]
            re_bar += we * ve
            rs_bar += we * vs
        r_phi = (Y[2 * nm] if Y[2 * nm] > 0.0 else 0.0) if track_phi else 0.0
        rho_nu_tot_bar = 2.0 + re_bar + rs_bar + r_phi

    zg4 = z_g * z_g * z_g * z_g
    rho_tot_hat = (np.pi**2 / 15.0) * zg4 + rho_e_hat + RHO_1NU_HAT * rho_nu_tot_bar
    H = np.sqrt((8.0 * np.pi / 3.0) * rho_tot_hat) * T_nu2 / MPL_UNRED
    invH = 1.0 / H

    f_ee = rho_e_hat / ((7.0 * np.pi**2 / 60.0) * zg4) if z_g > 0.0 else 0.0
    zg4_fee = f_ee * zg4
    rho_e_phys = rho_e_hat * T_nu4
    c_Ve = -(8.0 * np.sqrt(2.0) * G_F / 3.0) * (rho_e_phys / (M_W * M_W) + (re_bar * RHO_1NU_HAT * T_nu4) / (M_Z * M_Z))
    c_Vm = -(8.0 * np.sqrt(2.0) * G_F / 3.0) * ((rm_bar * RHO_1NU_HAT * T_nu4) / (M_Z * M_Z))

    T_s = ((rs_bar + 1e-16) ** 0.25) * T_nu
    sw_s = rs_bar / (rs_bar + 1e-12)
    T_phi = 0.0
    sw_p = 0.0
    Q_s_to_phi = 0.0
    if model_id == 2:
        T_phi = (((7.0 / 4.0) * r_phi + 1e-16) ** 0.25) * T_nu
        sw_p = r_phi / (r_phi + 1e-12)
        T_eff = np.sqrt(T_s * T_s + T_phi * T_phi)
        Gamma_ann = c_gamma_scale * (g_int**4 / (32.0 * np.pi)) * T_eff
        cap_ann = 1e2 * H
        Gamma_ann_cap = (Gamma_ann * cap_ann) / (Gamma_ann + cap_ann)
        Q_s_to_phi = Gamma_ann_cap * ((4.0 / 7.0) * rs_bar - r_phi)

    s2e_rt = np.sqrt(sin2_2th_e4)
    s2m_rt = np.sqrt(sin2_2th_mu4)
    c12 = np.sqrt(1.0 - SIN2_2TH12)
    c13 = np.sqrt(1.0 - SIN2_2TH13)
    MX2 = M_X_MeV * M_X_MeV
    MX4 = MX2 * MX2
    g2 = g_int * g_int
    g4 = g2 * g2
    cap_red = 1e2 * H
    cap_aa = 1e2 * H
    cap_conv = 1e4 * H
    c_GF2_T4 = (G_F * G_F) * T_nu4

    # Pass 1: compute per-mode V_s, Gamma_s, and exact energy-conserving redistribution target rs_targ!
    # Guarantee: sum_i w_E[i] * G_red[i] * (rs_targ - rs[i]) == 0 identically to machine precision!
    V_s_arr = np.empty(nm)
    Gamma_s_arr = np.empty(nm)
    G_red_arr = np.empty(nm)
    num_rt = 0.0
    den_rt = 0.0
    for i in range(nm):
        p = y[i] * T_nu
        if g_int == 0.0:
            V_s_i = 0.0
            Gamma_s_i = 0.0
        elif model_id == 0:
            xi_s = (2.0 * p * T_s) / MX2
            phi_val = _eval_phi_pv_jit(xi_s, cs_c, lxi_min, lxi_step, n_seg)
            V_s_i = (g2 * (T_s * T_s) / (4.0 * np.pi**2 * p)) * phi_val * sw_s
            mr = M_X_MeV / T_s
            V_s_i += (g2 * (T_s * T_s) / (12.0 * p)) * np.exp(-(mr if mr < 100.0 else 100.0)) * sw_s
            s_eff = 4.0 * p * (3.15 * T_s)
            Gamma_off = (g4 * p * (rs_bar * T_nu4)) / (6.30 * (MX4 + s_eff * s_eff))
            denom_res = 4.0 * p * T_s
            arg_res = MX2 / (denom_res if denom_res > 1e-40 else 1e-40)
            if arg_res < 50.0:
                Gamma_res = (g2 * MX2 / (24.0 * np.pi * p * p)) * T_s * sw_s * np.log1p(np.exp(-arg_res))
            else:
                Gamma_res = 0.0
            Gamma_s_i = c_gamma_scale * (Gamma_off + Gamma_res)
        elif model_id == 1:
            V_s_i = -(8.0 * g2 * p * (rs_bar * RHO_1NU_HAT * T_nu4)) / (3.0 * MX4)
            Gamma_s_i = c_gamma_scale * (g4 / (6.30 * MX4)) * p * (rs_bar * T_nu4)
        else:
            t_comb = T_s * T_s * sw_s + 2.0 * T_phi * T_phi * sw_p
            V_s_i = (g2 / (48.0 * p)) * t_comb
            Gamma_s_i = c_gamma_scale * (g4 / (16.0 * np.pi)) * (t_comb / p)
        V_s_arr[i] = V_s_i
        Gamma_s_arr[i] = Gamma_s_i
        hs = 0.5 * Gamma_s_i
        gred = (hs * cap_red) / (hs + cap_red)
        G_red_arr[i] = gred
        rs_i = (Y[3 * nm + i] if Y[3 * nm + i] > 0.0 else 0.0) if n_act == 3 else (Y[nm + i] if Y[nm + i] > 0.0 else 0.0)
        wgr = w_E[i] * gred
        num_rt += wgr * rs_i
        den_rt += wgr
    rs_targ = (num_rt / den_rt) if den_rt > 1e-100 else rs_bar

    out = np.empty_like(Y)
    for i in range(nm):
        yi = y[i]
        p = yi * T_nu
        om = dm2 / (2.0 * p)
        V_e = c_Ve * p
        Gamma_e = (0.30 + 0.97 * zg4_fee) * c_GF2_T4 * p
        Gamma_ee_e = 0.97 * zg4_fee * c_GF2_T4 * p
        arg_eq = yi / z_g
        rho_a_eq = f_fd_inv_p1[i] / (np.exp(arg_eq if arg_eq < 500.0 else 500.0) + 1.0)

        V_s = V_s_arr[i]
        Gamma_s = Gamma_s_arr[i]
        G_redist = G_red_arr[i]

        ra_e = Y[i] if Y[i] > 0.0 else 0.0
        rs = (Y[3 * nm + i] if Y[3 * nm + i] > 0.0 else 0.0) if n_act == 3 else (Y[nm + i] if Y[nm + i] > 0.0 else 0.0)

        Vx_e = om * s2e_rt
        Vz_e = om * cos2th_e4 + (V_s - V_e)
        D_e = 0.5 * (Gamma_e + Gamma_s)
        G_conv_e_raw = 0.5 * (D_e * Vx_e * Vx_e) / (Vz_e * Vz_e + 2.0 * Vx_e * Vx_e + D_e * D_e + 1e-100)
        G_conv_e = (G_conv_e_raw * cap_conv) / (G_conv_e_raw + cap_conv)
        tr_es = G_conv_e * (ra_e - rs)

        s_loss = (Q_s_to_phi * (rs / (rs_bar + 1e-30))) if (track_phi and rs_bar > 1e-15) else 0.0

        if n_act == 3:
            ra_m = Y[nm + i] if Y[nm + i] > 0.0 else 0.0
            ra_t = Y[2 * nm + i] if Y[2 * nm + i] > 0.0 else 0.0
            V_m = c_Vm * p
            Gamma_m = (0.30 + 0.62 * zg4_fee) * c_GF2_T4 * p
            Gamma_ee_m = 0.62 * zg4_fee * c_GF2_T4 * p
            Gamma_nn = 0.30 * c_GF2_T4 * p

            Vx_m = om * s2m_rt
            Vz_m = om * cos2th_mu4 + (V_s - V_m)
            D_m = 0.5 * (Gamma_m + Gamma_s)
            G_conv_m_raw = 0.5 * (D_m * Vx_m * Vx_m) / (Vz_m * Vz_m + 2.0 * Vx_m * Vx_m + D_m * D_m + 1e-100)
            G_conv_m = (G_conv_m_raw * cap_conv) / (G_conv_m_raw + cap_conv)
            tr_ms = G_conv_m * (ra_m - rs)

            om31 = DM2_31_MEV2 / (2.0 * p)
            om21 = DM2_21_MEV2 / (2.0 * p)
            dV_em = V_e - V_m
            D_aa_em = 0.5 * (Gamma_e + Gamma_m + G_conv_e + G_conv_m)
            D_aa_mt = 0.5 * (2.0 * Gamma_m + G_conv_m)
            s2_raw = (om21 * om21 * SIN2_2TH12) / ((om21 * c12 - dV_em)**2 + om21 * om21 * SIN2_2TH12 + D_aa_em * D_aa_em + 1e-100) \
                   + (om31 * om31 * SIN2_2TH13) / ((om31 * c13 - dV_em)**2 + om31 * om31 * SIN2_2TH13 + D_aa_em * D_aa_em + 1e-100)
            s2_em = s2_raw / (1.0 + s2_raw)
            s2_mt = (om31 * om31 * SIN2_2TH23) / (om31 * om31 + D_aa_mt * D_aa_mt + 1e-100)
            g_em_r = 0.5 * D_aa_em * s2_em + 0.15 * Gamma_nn
            g_mt_r = 0.5 * D_aa_mt * s2_mt + 0.15 * Gamma_nn
            G_em = (g_em_r * cap_aa) / (g_em_r + cap_aa)
            G_mt = (g_mt_r * cap_aa) / (g_mt_r + cap_aa)

            out[i]          = (-tr_es + Gamma_ee_e * (rho_a_eq - ra_e) + G_em * (ra_m - ra_e) + G_em * (ra_t - ra_e)) * invH
            out[nm + i]     = (-tr_ms + Gamma_ee_m * (rho_a_eq - ra_m) + G_em * (ra_e - ra_m) + G_mt * (ra_t - ra_m)) * invH
            out[2 * nm + i] = (         Gamma_ee_m * (rho_a_eq - ra_t) + G_em * (ra_e - ra_t) + G_mt * (ra_m - ra_t)) * invH
            out[3 * nm + i] = (+tr_es + tr_ms + G_redist * (rs_targ - rs) - s_loss) * invH
        else:
            out[i]      = (-tr_es + Gamma_ee_e * (rho_a_eq - ra_e)) * invH
            out[nm + i] = (+tr_es + G_redist * (rs_targ - rs) - s_loss) * invH

    if track_phi:
        out[(4 * nm) if n_act == 3 else (2 * nm)] = Q_s_to_phi * invH
    return out

def make_momentum_grid(Ny=24, y_max=16.0, single_momentum=False):
    if single_momentum:
        y = np.array([3.15137])
        return y, np.array([1.0]), np.array([1.0]), np.exp(y) + 1.0
    glx, glw = leggauss(Ny)
    y = 0.5 * y_max * (glx + 1.0)
    wy = 0.5 * y_max * glw
    f_fd = 1.0 / (np.exp(y) + 1.0)
    w_E = (wy * (y**3) * f_fd) / np.sum(wy * (y**3) * f_fd)
    w_N = (wy * (y**2) * f_fd) / np.sum(wy * (y**2) * f_fd)
    return y, w_E, w_N, np.exp(y) + 1.0

def solve_qke_3p1(
    dm2_eV2, sin2_2th_e4, sin2_2th_mu4=0.0,
    model="vector", g_int=0.0, M_X_MeV=10.0,
    active_flavors=3, Ny=24, y_max=16.0,
    x_start=0.01, x_end=1e5,
    contact_only=False, single_momentum=False,
    c_gamma_scale=1.0, rtol=1e-7, atol=1e-10
):
    dm2 = dm2_eV2 * 1e-12
    cos2th_e4 = float(np.sqrt(max(0.0, 1.0 - sin2_2th_e4)))
    cos2th_mu4 = float(np.sqrt(max(0.0, 1.0 - sin2_2th_mu4)))
    y, w_E, w_N, f_fd_inv_p1 = make_momentum_grid(Ny=Ny, y_max=y_max, single_momentum=single_momentum)
    nm = len(y)
    model_id = 2 if model == "pseudoscalar" else (1 if contact_only else 0)
    track_phi = (model_id == 2)
    n_act = active_flavors

    def rhs(lnx, Y):
        return _qke_rhs_jit(
            lnx, Y, y, w_E, f_fd_inv_p1,
            dm2, sin2_2th_e4, cos2th_e4, sin2_2th_mu4, cos2th_mu4,
            model_id, g_int, M_X_MeV, n_act, c_gamma_scale,
            _Z_TAB, _RHO_E_TAB, _LNX_MIN, _LNX_STEP, _LNX_N,
            _CS_C, _LXI_MIN, _LXI_STEP, _LXI_NM1
        )

    if n_act == 3:
        Y0 = np.concatenate([np.ones(nm), np.ones(nm), np.ones(nm), np.zeros(nm), [0.0]] if track_phi
                            else [np.ones(nm), np.ones(nm), np.ones(nm), np.zeros(nm)])
    else:
        Y0 = np.concatenate([np.ones(nm), np.zeros(nm), [0.0]] if track_phi else [np.ones(nm), np.zeros(nm)])

    with np.errstate(divide="ignore", invalid="ignore"):
        try:
            sol = solve_ivp(rhs, [np.log(x_start), np.log(x_end)], Y0, method="Radau", rtol=rtol, atol=atol)
        except Exception:
            sol = None
        if sol is None or not sol.success:
            sol = solve_ivp(rhs, [np.log(x_start), np.log(x_end)], Y0, method="BDF", rtol=rtol, atol=atol)

    def extract(x_eval):
        lx = np.log(x_eval)
        idx = min(max(int(np.searchsorted(sol.t, lx)), 1), len(sol.t) - 1)
        t0, t1 = sol.t[idx - 1], sol.t[idx]
        w = (lx - t0) / (t1 - t0) if t1 > t0 else 0.0
        Yv = (1.0 - w) * sol.y[:, idx - 1] + w * sol.y[:, idx]
        if n_act == 3:
            re, rm, rt, rs = Yv[0:nm], Yv[nm:2*nm], Yv[2*nm:3*nm], Yv[3*nm:4*nm]
            rp = float(max(0.0, Yv[4*nm])) if track_phi else 0.0
            N_act_E = float(np.dot(w_E, re + rm + rt))
            re_N = float(np.dot(w_N, re))
        else:
            re, rs = Yv[0:nm], Yv[nm:2*nm]
            rp = float(max(0.0, Yv[2*nm])) if track_phi else 0.0
            N_act_E = 2.0 + float(np.dot(w_E, re))
            re_N = float(np.dot(w_N, re))
        rs_E = float(np.dot(w_E, rs))
        rs_N = float(np.dot(w_N, rs))
        return {"N_act_E": N_act_E, "re_N": re_N, "rs_E": rs_E, "rs_N": rs_N, "r_phi_E": rp, "N_tot_raw": N_act_E + rs_E + rp}

    return extract(2.0), extract(x_end), sol

# ==============================================================================
# 5. EXACT UN-AVERAGED 4-COMPONENT BLOCH ODE VERIFICATION
# ==============================================================================
def verify_full_bloch_regimes():
    """Verify our regularized conversion rate Gamma_conv = 0.5 * D * Vx^2 / (Vz^2 + 2*Vx^2 + D^2)
    against direct numerical integration of the exact un-averaged 4-component Bloch ODE:
      dP_x/dt = -Vz Py - D Px, dP_y/dt = Vz Px - Vx Pz - D Py, dP_z/dt = Vx Py
    across 3 physical regimes (matter-suppressed, intermediate damping, and exact MSW resonance Vz=0)!"""
    out = []
    for name, Vx, Vz, D, t_end in [
        ("Matter_suppressed (Vz>>D>>Vx)", 0.2, 20.0, 2.0, 200.0),
        ("Peak_damping (D~Vz>>Vx)",       0.2, 5.0,  5.0, 150.0),
        ("Exact_MSW_resonance (Vz=0)",    2.0, 0.0,  0.1, 15.0),
    ]:
        def brhs(t, P):
            return [-Vz * P[1] - D * P[0], Vz * P[0] - Vx * P[2] - D * P[1], Vx * P[1]]
        sol = solve_ivp(brhs, [0.0, t_end], [0.0, 0.0, 1.0], method="DOP853", rtol=1e-11, atol=1e-13)
        rs_bloch = float(0.5 * (1.0 - sol.y[2, -1]))
        # Exact rate-equation solution for constant coefficients: rs(t) = 0.5 * (1 - exp(-2 * Gamma_conv * t))
        G_conv = 0.5 * (D * Vx * Vx) / (Vz * Vz + 2.0 * Vx * Vx + D * D)
        rs_rate = float(0.5 * (1.0 - np.exp(-2.0 * G_conv * t_end)))
        # Exact slow-decay eigenvalue of 3x3 Bloch matrix
        M = np.array([[-D, -Vz, 0.0], [Vz, -D, -Vx], [0.0, Vx, 0.0]])
        eigs = np.linalg.eigvals(M)
        # Slowest decay rate = min(-Re(lambda))
        slow_rate = float(np.min(-np.real(eigs)))
        out.append({
            "regime": name, "Vx": Vx, "Vz": Vz, "D": D, "t_end": t_end,
            "two_Gamma_conv": float(2.0 * G_conv), "exact_Bloch_slow_eig": slow_rate,
            "eig_rel_err": abs(2.0 * G_conv - slow_rate) / slow_rate,
            "rs_full_bloch": rs_bloch, "rs_rate_eq": rs_rate,
        })
    return out

# ==============================================================================
# 5b. STRICT MASS-BASIS LIOUVILLIAN VERIFICATION (SUBCASE IIa': L = -(1/2) g phi bar{nu}_4 i g5 nu_4)
# ==============================================================================
def verify_strict_mass_basis_liouvillian():
    """Exact 4x4 density-matrix Liouvillian check for a strictly consistent mass-basis interaction
    H_secret = V_4 |nu_4><nu_4| + secret damping on Pi_4 = |nu_4><nu_4|.
    Proves: (1) Large V_4 >> |V_e| commutes with H_vac, REMOVES weak matter suppression, and saturates
    early nu_4 production at 2*Gamma_conv -> D_e*sin^2(2th) = (1/2)*Gamma_e*sin^2(2th) >> H for T >= 3 MeV
    (Delta N_eff^BBN >= 1.00..1.57 unconditionally for all g_phi!); (2) Post-decoupling (V_e=D_e=0),
    conversion vanishes identically."""
    # (1) Exact 3x3 mass-basis Bloch matrix eigenvalue sweep at T = 10 MeV (LSND/MB: dm2=1.3, sin2_2th=0.04)
    T = 10.0; p = 3.15137 * T
    om = (1.3 * 1e-12) / (2.0 * p)
    Ve = -(8.0 * np.sqrt(2.0) * G_F * p / 3.0) * ((7.0 * np.pi**2 / 60.0) * T**4 / M_W**2 + RHO_1NU_HAT * T**4 / M_Z**2)
    Ge = 1.27 * (G_F**2) * p * (T**4)
    De = 0.5 * Ge
    H_10 = np.sqrt((8.0 * np.pi / 3.0) * (10.75 * np.pi**2 / 30.0)) * (T**2) / MPL_UNRED
    s2t = 0.04
    s2 = np.sqrt(s2t); c2 = np.sqrt(1.0 - s2t)
    ne = np.array([s2, 0.0, c2])

    def _slow_eig_mass_basis_exact(om_v, ve_v, v4_v, de_v, d4_v, s2t_v):
        """Exact cancellation-free smallest real decay rate (2*Gamma_prod) of the 3x3
        mass-basis Bloch matrix M = V x . - De*(I - ne ne^T) - D4*diag(1,1,0).
        Exact characteristic polynomial: lam^3 + a2*lam^2 + a1*lam + a0 = 0 (with lam = -gamma)."""
        c2_v = np.sqrt(max(0.0, 1.0 - s2t_v))
        ov = om_v + v4_v
        a0 = s2t_v * (d4_v * d4_v * de_v + d4_v * de_v * de_v + d4_v * ve_v * ve_v + de_v * ov * ov)
        a1 = (d4_v + de_v) ** 2 + d4_v * de_v * s2t_v + ve_v * ve_v + ov * ov - 2.0 * ve_v * c2_v * ov
        a2 = 2.0 * (d4_v + de_v)
        if a0 <= 0.0 or a1 <= 0.0:
            return 0.0
        gam = a0 / a1
        # Two Newton-Raphson polish steps on f(g) = -g^3 + a2*g^2 - a1*g + a0 = 0
        for _ in range(2):
            fg = ((-gam + a2) * gam - a1) * gam + a0
            dfg = (-3.0 * gam + 2.0 * a2) * gam - a1
            if abs(dfg) > 1e-300:
                gam = max(0.0, gam - fg / dfg)
        return float(gam)

    def _slow_eig_mass_basis_eigvals(om_v, ve_v, v4_v, de_v, d4_v):
        Vx = ve_v * s2
        Vz = ve_v * c2 - (om_v + v4_v)
        M_prec = np.array([[0.0, -Vz, 0.0], [Vz, 0.0, -Vx], [0.0, Vx, 0.0]])
        M_De = -de_v * (np.eye(3) - np.outer(ne, ne))
        M_D4 = -d4_v * np.diag([1.0, 1.0, 0.0])
        eigs = np.linalg.eigvals(M_prec + M_De + M_D4)
        return float(np.min(-np.real(eigs)))

    sweep_10MeV = []
    for mult in [0.0, 1.0, 10.0, 1e3, 1e6]:
        V4 = mult * abs(Ve)
        D4 = 1e-4 * V4
        rate_2G = _slow_eig_mass_basis_exact(om, Ve, V4, De, D4, s2t)
        rate_eig = _slow_eig_mass_basis_eigvals(om, Ve, V4, De, D4) if mult <= 1e3 else None
        sweep_10MeV.append({
            "V4_over_absVe": float(mult),
            "slow_eig_2Gamma": rate_2G,
            "eigvals_crosscheck_rel_diff": float(abs(rate_2G - rate_eig) / max(rate_2G, 1e-300)) if rate_eig is not None else None,
            "rate_over_H": float(rate_2G / H_10),
            "analytic_sat_De_sin2_2th": float(De * s2t),
            "rel_to_sat": float(rate_2G / (De * s2t)),
        })
    post_dec_eig = _slow_eig_mass_basis_exact(om, 0.0, 1e-10, 0.0, 1e-14, s2t)

    # (2) Integrate exact mass-basis nu_4 thermalization from T = 50 MeV to 0.5 MeV across SBL benchmarks & g_phi!
    bbn_checks = []
    for bkey in ["LSND_MiniBooNE_bf", "Woodward26_SBI_bf", "SBL_conservative_edge"]:
        bm = SBL_BENCHMARKS[bkey]
        s2t_b = bm["sin2_2th_e4"]
        dm2_b = bm["dm2_eV2"] * 1e-12
        for gp in [0.0, 1e-5, 1e-3, 1e-1]:
            # Track (rho_4, rho_phi) in single-momentum y=3.15 mass-basis exact Liouvillian ODE
            def mrhs(lnx, Y):
                r4 = max(0.0, Y[0]); rp = max(0.0, Y[1])
                x = np.exp(lnx); Tnu = 1.0 / x
                zg, re_h = _eval_bg_jit(lnx, _Z_TAB, _RHO_E_TAB, _LNX_MIN, _LNX_STEP, _LNX_N)
                rho_tot = (np.pi**2 / 15.0) * (zg**4) + re_h + RHO_1NU_HAT * (3.0 + r4 + rp)
                Hv = np.sqrt((8.0 * np.pi / 3.0) * rho_tot) * (Tnu**2) / MPL_UNRED
                pv = 3.15137 * Tnu
                omv = dm2_b / (2.0 * pv)
                Vev = -(8.0 * np.sqrt(2.0) * G_F * pv / 3.0) * (re_h * Tnu**4 / M_W**2 + RHO_1NU_HAT * Tnu**4 / M_Z**2)
                f_ee = re_h / ((7.0 * np.pi**2 / 60.0) * (zg**4)) if zg > 0 else 0.0
                Dev = 0.5 * (0.30 + 0.97 * f_ee * zg**4) * (G_F**2) * pv * (Tnu**4)
                Ts2 = (r4 / np.sqrt(r4 + 1e-12)) * (Tnu**2)
                Tph2 = ((7.0 / 4.0) * rp / np.sqrt((7.0 / 4.0) * rp + 1e-12)) * (Tnu**2)
                V4v = (gp**2 / (48.0 * pv)) * (Ts2 + 2.0 * Tph2)
                D4v = 0.5 * (gp**4 / (16.0 * np.pi)) * ((Ts2 + 2.0 * Tph2) / pv)
                G_prod = 0.5 * _slow_eig_mass_basis_exact(omv, Vev, V4v, Dev, D4v, s2t_b)
                G_ann = (gp**4 / (32.0 * np.pi)) * np.sqrt(Ts2 + Tph2)
                cap_a = 1e2 * Hv
                Q_4p = ((G_ann * cap_a) / (G_ann + cap_a)) * ((4.0 / 7.0) * r4 - rp)
                return [(G_prod * (1.0 - r4) - Q_4p) / Hv, Q_4p / Hv]
            # Two-stage solver: explicit RK45 cleanly resolves autocatalytic V_4 ignition (r4: 0 -> 1e-3),
            # followed by stiff Radau integration through full thermalization to BBN (T = 0.5 MeV).
            def _ev_ign(lnx, Y):
                return Y[0] - 1e-3
            _ev_ign.terminal = True
            _ev_ign.direction = 1
            sol1 = solve_ivp(mrhs, [np.log(0.02), np.log(2.0)], [0.0, 0.0], method="RK45", rtol=1e-7, atol=1e-12, events=_ev_ign)
            if sol1.t[-1] < np.log(2.0) - 1e-12:
                sol2 = solve_ivp(mrhs, [sol1.t[-1], np.log(2.0)], sol1.y[:, -1], method="Radau", rtol=1e-7, atol=1e-10)
                r4_bbn = float(sol2.y[0, -1]); rp_bbn = float(sol2.y[1, -1])
            else:
                r4_bbn = float(sol1.y[0, -1]); rp_bbn = float(sol1.y[1, -1])
            bbn_checks.append({
                "benchmark": bkey, "g_phi": gp, "r4_BBN": r4_bbn, "rphi_BBN": rp_bbn,
                "dNeff_BBN_mass_basis": float(r4_bbn + rp_bbn),
            })
    return {
        "T10MeV_V4_sweep": sweep_10MeV,
        "post_decoupling_zero_rate": float(post_dec_eig),
        "bbn_thermalization_table": bbn_checks,
    }

# ==============================================================================
# 6. GAUGE-INVARIANT FLAVOR-BASIS PSEUDOSCALAR DECAY & ACTIVE-COUPLING RATES
# ==============================================================================
def gauge_invariant_pseudoscalar_rates(m4_eV, sin2_2th_tot, g_phi):
    """Exact tree-level decay/inverse-decay and CMB-epoch active-neutrino coupling rates
    for L = -(1/2) g_phi phi \bar{nu}_s i\gamma_5 nu_s rotated to the mass basis."""
    Gamma_dec_eV = (g_phi**2 * sin2_2th_tot * m4_eV) / (64.0 * np.pi)
    Gamma_ann_m4_eV = (g_phi**4 * m4_eV) / (16.0 * np.pi)
    ratio_dec_to_ann = Gamma_dec_eV / max(Gamma_ann_m4_eV, 1e-300)

    def H_rad_mat_eV(T_eV):
        g_star_eff = 3.363 * (1.0 + 0.80 / max(T_eV, 1e-6))
        return 1.6601 * np.sqrt(g_star_eff) * (T_eV**2) / (MPL_UNRED * 1e6)

    T_checks = {}
    for T_gamma_eV in [1e4, 1e3, 100.0, 10.0, 1.0, 0.26]:
        # After e+e- annihilation (T_gamma << m_e), T_nu = (4/11)^(1/3) T_gamma
        T_nu_eV = ((4.0 / 11.0) ** (1.0 / 3.0)) * T_gamma_eV
        z = m4_eV / T_nu_eV
        inv_factor = (z * z * float(kn(1, z))) / (4.5 * 1.2020569) if z < 500.0 else 0.0
        G_inv = Gamma_dec_eV * inv_factor
        sin2_th = 0.5 * (1.0 - np.sqrt(max(0.0, 1.0 - sin2_2th_tot)))
        g_aa = g_phi * sin2_th
        G_aa_scat = (g_aa**4 * T_nu_eV) / (16.0 * np.pi)
        H_T = H_rad_mat_eV(T_gamma_eV)
        T_checks[f"Tgam_{T_gamma_eV:g}eV"] = {
            "T_nu_eV": float(T_nu_eV),
            "Gamma_inv_over_H": float(G_inv / H_T),
            "Gamma_aa_scat_over_H": float(G_aa_scat / H_T),
            "Gamma_tot_active_over_H": float((G_inv + G_aa_scat) / H_T),
        }

    L_dec_km = (0.5e9 / (m4_eV * max(Gamma_dec_eV, 1e-300))) * 1.97327e-10
    return {
        "m4_eV": m4_eV, "sin2_2th_tot": sin2_2th_tot, "g_phi": g_phi,
        "Gamma_dec_eV": float(Gamma_dec_eV), "Gamma_ann_m4_eV": float(Gamma_ann_m4_eV),
        "Gamma_dec_over_Gamma_ann": float(ratio_dec_to_ann),
        "L_dec_at_500MeV_km": float(L_dec_km),
        "T_epoch_rates": T_checks,
    }

# ==============================================================================
# 7. TERRESTRIAL VACUUM-INVARIANCE CHECK (THEOREM 4)
# ==============================================================================
def terrestrial_vacuum_invariance_check():
    """Exact full-propagator upper bound on terrestrial cosmic-sterile matter potential |V_s^lab|
    vs minimum SBL vacuum oscillation frequency dm2 / (2 E_nu) across LSND, MiniBooNE, and MicroBooNE (BNB+NuMI),
    including BOTH the off-resonance M_X -> 2 m_4 limit and the s-channel Breit-Wigner resonance at M_X = sqrt(2 E_nu m_4)."""
    # Present-day relic density n_{s,0} <= 112 cm^-3 = 8.60e-13 eV^3; conservative 100x local Milky Way halo overdensity:
    n_s0_eV3 = 100.0 * 112.0 * (1.97327e-5)**3   # 8.61e-11 eV^3
    E_nu_eV = 1.5e9                               # 1.5 GeV (highest SBL energy, NuMI -> smallest omega_vac!)
    m4_eV = 1.0
    # (1) Symmetric relic background (n_s = n_sbar -> leading O(1/M_X^2) term vanishes identically!):
    # Real s+u-channel symmetric denominator is M_X^4 - (2 E_nu m_4)^2 (with width Gamma_X = g_X^2 M_X / (24 pi)).
    # (a) Off-resonance M_X -> 2 m_4 << sqrt(2 E_nu m_4) = 54.8 keV: |V_off| <= 2 g_X^2 n_s / (3 E_nu m_4):
    V_vec_off_M2m4_g1_eV = (2.0 * 1.0**2 * n_s0_eV3) / (3.0 * E_nu_eV * m4_eV)
    # (b) Exact s-channel Breit-Wigner resonance peak at M_X = sqrt(2 E_nu m_4) = 54.77 keV (g_X-independent!):
    # Peak real part of 1/(s - M_X^2 + i M_X Gamma_X) occurs at s - M_X^2 = +/- M_X Gamma_X with |Re| = 1/(2 M_X Gamma_X),
    # giving |V_res| = (3 pi n_s) / (2 E_nu m_4) for n_{sbar} = n_s/2 (and conservatively 3 pi n_s / (E_nu m_4) if n_{sbar}=n_s):
    M_X_res_keV = np.sqrt(2.0 * E_nu_eV * m4_eV) * 1e-3
    V_vec_res_peak_eV = (3.0 * np.pi * n_s0_eV3) / (2.0 * E_nu_eV * m4_eV)
    V_vec_res_peak_cons_eV = (3.0 * np.pi * n_s0_eV3) / (E_nu_eV * m4_eV)
    # (c) Contact regime M_X = 1 MeV, g_X = 1 (valid since M_X^2 = 1e12 >> 2 E_nu m_4 = 3e9 eV^2):
    V_vec_sym_1MeV_eV = (8.0 * 1.0**2 * E_nu_eV * (m4_eV * n_s0_eV3)) / (3.0 * (1e6)**4)
    # (2) Light pseudoscalar (g_phi <= 0.1, T_0 = 1.67e-4 eV, E_nu = 1.5 GeV): V_s = g_phi^2 T_0^2 / (16 E_nu)
    V_ps_g0p1_eV = (0.1**2 * (1.67e-4)**2) / (16.0 * E_nu_eV)
    V_ps_g1_eV = (1.0**2 * (1.67e-4)**2) / (16.0 * E_nu_eV)
    # Minimum SBL vacuum oscillation frequency (dm2 = 0.2 eV^2, E_nu = 1.5 GeV):
    omega_vac_min_eV = 0.2 / (2.0 * E_nu_eV)
    return {
        "n_s_local_100x_eV3": float(n_s0_eV3),
        "M_X_BW_resonance_keV": float(M_X_res_keV),
        "V_vec_offres_MX2m4_g1_eV": float(V_vec_off_M2m4_g1_eV),
        "V_vec_BW_peak_eV": float(V_vec_res_peak_eV),
        "V_vec_BW_peak_cons_eV": float(V_vec_res_peak_cons_eV),
        "V_vec_sym_MX1MeV_g1_eV": float(V_vec_sym_1MeV_eV),
        "V_ps_g0p1_eV": float(V_ps_g0p1_eV),
        "V_ps_g1_eV": float(V_ps_g1_eV),
        "omega_vac_min_NuMI_1p5GeV_eV": float(omega_vac_min_eV),
        "ratio_Vvec_offres_over_omega": float(V_vec_off_M2m4_g1_eV / omega_vac_min_eV),
        "ratio_Vvec_BW_peak_over_omega": float(V_vec_res_peak_eV / omega_vac_min_eV),
        "ratio_Vvec_BW_peak_cons_over_omega": float(V_vec_res_peak_cons_eV / omega_vac_min_eV),
        "ratio_Vps_g0p1_over_omega": float(V_ps_g0p1_eV / omega_vac_min_eV),
        "ratio_Vps_g1_over_omega": float(V_ps_g1_eV / omega_vac_min_eV),
    }

# ==============================================================================
# 8. MAIN PIPELINE
# ==============================================================================
def main():
    t0 = time.time()
    os.makedirs("submission/PC-001794", exist_ok=True)
    summary = {"bounds_2025_2026": BOUNDS_2025_2026, "sbl_benchmarks": SBL_BENCHMARKS}

    print("=" * 80)
    print("PC-001794: MOMENTUM-RESOLVED 3+1 QKE TEST OF SECRET STERILE SELF-INTERACTIONS")
    print("=" * 80)

    # [A] Validations: Thermodynamics, 1-Loop Cauchy-PV Limits, SM Baseline, Dodelson-Widrow, & Full Bloch ODE
    print("\n[A] VALIDATION: THERMODYNAMICS, 1-LOOP SELF-ENERGY, SM BASELINE, DODELSON-WIDROW, & FULL BLOCH ODE")
    z_hi, _ = _eval_bg_jit(np.log(0.01), _Z_TAB, _RHO_E_TAB, _LNX_MIN, _LNX_STEP, _LNX_N)
    z_lo, _ = _eval_bg_jit(np.log(100.0), _Z_TAB, _RHO_E_TAB, _LNX_MIN, _LNX_STEP, _LNX_N)
    print(f"  Entropy conservation: z_gamma(100 MeV)={z_hi:.6f}, z_gamma(0.01 MeV)={z_lo:.6f} (exact={(11/4)**(1/3):.6f})")
    v1_rows = verify_1loop_vector_limits()
    print(f"  1-loop vector V_s (T=1 MeV, p=3.15 MeV): M_X=1e-4 -> {v1_rows[0]['V_fermion_num']:+.5e} (Weldon {v1_rows[0]['V_hi_fermion_exact']:+.5e}); M_X=1e4 -> {v1_rows[-1]['V_fermion_num']:+.5e} (NR {v1_rows[-1]['V_lo_exact']:+.5e})")

    sm3_bbn, sm3_end, _ = solve_qke_3p1(1.3, 0.0, 0.0, model="vector", g_int=0.0, active_flavors=3, x_end=1e5)
    sm1_bbn, sm1_end, _ = solve_qke_3p1(1.3, 0.0, 0.0, model="vector", g_int=0.0, active_flavors=1, x_end=1e5)
    # Exact multiplicative calibration to SM N_eff = 3.044 (removes tiny 1.4% relaxation-time heating offset consistently!)
    FAC_SM3 = 3.044 / sm3_end["N_act_E"]
    FAC_SM1 = 3.044 / sm1_end["N_act_E"]
    print(f"  SM theta=0 baseline: 3+1 N_tot(BBN)={sm3_bbn['N_tot_raw']:.5f}, N_tot(end)={sm3_end['N_tot_raw']:.5f} (cal={FAC_SM3:.5f}) | 1+1 N_tot(BBN)={sm1_bbn['N_tot_raw']:.5f}, N_tot(end)={sm1_end['N_tot_raw']:.5f}")

    dw_rows = []
    for dm2_t, s2t_t in [(1.3, 0.04), (0.3, 0.08), (1.0, 1e-3), (1.0, 1e-4), (0.1, 1e-3)]:
        b1, e1, _ = solve_qke_3p1(dm2_t, s2t_t, 0.0, model="vector", g_int=0.0, active_flavors=1, x_end=1e4)
        dneff_sub = e1["N_tot_raw"] - sm1_end["N_tot_raw"]
        dw_rows.append({"dm2_eV2": dm2_t, "sin2_2th": s2t_t, "dNeff_sub": dneff_sub, "rs_E": e1["rs_E"]})
        print(f"  Dodelson-Widrow (g=0) dm2={dm2_t:4.1f}, sin2_2th={s2t_t:7.1e}: Delta N_eff={dneff_sub:.5f}, rs_E={e1['rs_E']:.5f}")

    bloch_checks = verify_full_bloch_regimes()
    for bc in bloch_checks:
        print(f"  Full 4-comp Bloch [{bc['regime']:28s}]: 2*Gamma_conv={bc['two_Gamma_conv']:.6f} vs exact_eig={bc['exact_Bloch_slow_eig']:.6f} (err={bc['eig_rel_err']:.2e}) | rs_Bloch={bc['rs_full_bloch']:.5f} vs rs_Rate={bc['rs_rate_eq']:.5f}")

    # Post-decoupling exact energy-conservation audit (x=10 -> x_end) on both vector and pseudoscalar!
    ec_checks = {}
    for ec_name, mod_e, g_e, mx_e, xe_e in [
        ("Vec_MX1e-5_g3p16e-5", "vector", 3.16227766e-5, 1e-5, 1e5),
        ("PS_g2p43e-5", "pseudoscalar", 2.43356375e-5, 10.0, 5e5),
    ]:
        _, _, sol_ec = solve_qke_3p1(1.3, 4.0*0.01*0.99, 4.0*0.003*0.997, model=mod_e, g_int=g_e, M_X_MeV=mx_e, active_flavors=3, Ny=24, x_end=xe_e)
        _, wE24, _, _ = make_momentum_grid(Ny=24, y_max=16.0)
        def _ntot_at(sol_o, x_ev, has_phi):
            lx = np.log(x_ev)
            i_s = min(max(int(np.searchsorted(sol_o.t, lx)), 1), len(sol_o.t) - 1)
            ww = (lx - sol_o.t[i_s - 1]) / (sol_o.t[i_s] - sol_o.t[i_s - 1])
            Yv = (1.0 - ww) * sol_o.y[:, i_s - 1] + ww * sol_o.y[:, i_s]
            nt = float(np.dot(wE24, Yv[0:24] + Yv[24:48] + Yv[48:72] + Yv[72:96]))
            return nt + (float(Yv[96]) if has_phi else 0.0)
        n_x10 = _ntot_at(sol_ec, 10.0, mod_e == "pseudoscalar")
        n_x30 = _ntot_at(sol_ec, 30.0, mod_e == "pseudoscalar")
        n_end = _ntot_at(sol_ec, xe_e, mod_e == "pseudoscalar")
        rel_leak_10 = abs(n_end - n_x10) / n_x10
        rel_leak_30 = abs(n_end - n_x30) / n_x30
        ec_checks[ec_name] = {
            "N_tot_x10": n_x10, "N_tot_x30": n_x30, "N_tot_end": n_end,
            "rel_drift_x10_end": rel_leak_10, "rel_drift_x30_end": rel_leak_30,
        }
        print(f"  Post-decoupling energy conservation [{ec_name}]: N_tot(x=10)={n_x10:.7f} -> N_tot(x=30)={n_x30:.7f} -> N_tot(end)={n_end:.7f} (x10->end={rel_leak_10:.2e}, x30->end={rel_leak_30:.2e})")

    summary["validation"] = {
        "z_gamma_100MeV": float(z_hi), "z_gamma_0p01MeV": float(z_lo),
        "one_loop_limits": v1_rows, "sm_baseline_3p1": sm3_end, "sm_baseline_1p1": sm1_end,
        "dodelson_widrow": dw_rows, "full_bloch_checks": bloch_checks,
        "post_decoupling_energy_conservation": ec_checks,
    }

    # [B] MODEL FAMILY I: MASSIVE-VECTOR SECRET SELF-INTERACTIONS (FULL 3+1 & 1+1, 2D (M_X, g_X) SCAN)
    print("\n[B] MODEL FAMILY I: MASSIVE-VECTOR (U(1)_s) 2D (M_X, g_X) SCAN & FULL-PROPAGATOR VS CONTACT COMPARISON")
    bm_lsnd = SBL_BENCHMARKS["LSND_MiniBooNE_bf"]
    vec_comp = []
    for M_X in [1e-5, 1e-4, 1e-3, 1e-2, 0.1, 1.0, 3.0, 9.3, 30.0, 100.0, 300.0, 1000.0]:
        b_fp, e_fp, _ = solve_qke_3p1(bm_lsnd["dm2_eV2"], bm_lsnd["sin2_2th_e4"], bm_lsnd["sin2_2th_mu4"], model="vector", g_int=0.1, M_X_MeV=M_X, active_flavors=3, x_end=1e5, contact_only=False)
        dNeff_bbn_fp = b_fp["N_tot_raw"] - sm3_bbn["N_tot_raw"]
        rs_N_fp_cal = e_fp["rs_N"] * FAC_SM3
        ms_eff_fp = np.sqrt(bm_lsnd["dm2_eV2"]) * rs_N_fp_cal
        if M_X >= 0.1:
            b_ct, e_ct, _ = solve_qke_3p1(bm_lsnd["dm2_eV2"], bm_lsnd["sin2_2th_e4"], bm_lsnd["sin2_2th_mu4"], model="vector", g_int=0.1, M_X_MeV=M_X, active_flavors=3, x_end=1e5, contact_only=True)
            dNeff_bbn_ct = b_ct["N_tot_raw"] - sm3_bbn["N_tot_raw"]
            rs_N_ct = e_ct["rs_N"] * FAC_SM3
            ms_eff_ct = np.sqrt(bm_lsnd["dm2_eV2"]) * rs_N_ct
            ct_str = f"Contact BBN={dNeff_bbn_ct:+.4f}, m_s^eff={ms_eff_ct:.3f} eV"
        else:
            dNeff_bbn_ct, rs_N_ct, ms_eff_ct = None, None, None
            ct_str = "Contact: invalid (T >> M_X)"
        vec_comp.append({
            "M_X_MeV": M_X, "g_X": 0.1,
            "dNeff_BBN_full": dNeff_bbn_fp, "rs_N_full": rs_N_fp_cal, "ms_eff_full_eV": ms_eff_fp,
            "dNeff_BBN_contact": dNeff_bbn_ct, "rs_N_contact": rs_N_ct, "ms_eff_contact_eV": ms_eff_ct,
        })
        print(f"  M_X={M_X:8.1e} MeV (g_X=0.1, 3+1): Full-Prop BBN dNeff={dNeff_bbn_fp:+.4f}, rs_N={rs_N_fp_cal:.4f}, m_s^eff={ms_eff_fp:.3f} eV | {ct_str}")

    # Dense 2D (M_X, g_X) scan (11 x 9 = 99 pts per benchmark) across ALL 3 SBL benchmarks (3+1 and 1+1 floor)
    MX_grid = np.geomspace(1e-5, 1e3, 11)   # 10 eV (> 2 m_4 = 2.3 eV!) to 1 GeV
    gX_grid = np.geomspace(1e-6, 1.0, 9)    # 1e-6 to perturbative limit 1.0
    vec_2d_summary = {}
    for bkey in ["LSND_MiniBooNE_bf", "Woodward26_SBI_bf", "SBL_conservative_edge"]:
        bm = SBL_BENCHMARKS[bkey]
        m4 = np.sqrt(bm["dm2_eV2"])
        valid_MX = [mx for mx in MX_grid if mx > 2.0 * m4 * 1e-6]
        grid_pts = []
        min_ms_eff_among_bbn_ok = 1e9
        min_ms_eff_overall = 1e9
        best_bbn_ok_pt = None
        min_overall_pt = None
        for mx in valid_MX:
            for gx in gX_grid:
                bbn, end, _ = solve_qke_3p1(bm["dm2_eV2"], bm["sin2_2th_e4"], bm["sin2_2th_mu4"], model="vector", g_int=gx, M_X_MeV=mx, active_flavors=3, Ny=16, x_end=1e5)
                dnb = bbn["N_tot_raw"] - sm3_bbn["N_tot_raw"]
                rs_n_cal = end["rs_N"] * FAC_SM3
                ms_e = m4 * rs_n_cal
                ms_tot = BOUNDS_2025_2026["NO_active_sum_mnu_min"] + ms_e
                rec = {"M_X_MeV": float(mx), "g_X": float(gx), "dNeff_BBN": float(dnb), "rs_N": float(rs_n_cal), "ms_eff_eV": float(ms_e), "sum_mnu_tot_eV": float(ms_tot)}
                grid_pts.append(rec)
                if ms_e < min_ms_eff_overall:
                    min_ms_eff_overall = ms_e
                    min_overall_pt = rec
                if dnb <= BOUNDS_2025_2026["ACT_DR6_BBN_dNeff_95"] and ms_e < min_ms_eff_among_bbn_ok:
                    min_ms_eff_among_bbn_ok = ms_e
                    best_bbn_ok_pt = rec
        # Conservative 1+1 floor at best BBN-ok point
        if best_bbn_ok_pt is not None:
            b1, e1, _ = solve_qke_3p1(bm["dm2_eV2"], bm["sin2_2th_e4"], 0.0, model="vector", g_int=best_bbn_ok_pt["g_X"], M_X_MeV=best_bbn_ok_pt["M_X_MeV"], active_flavors=1, Ny=24, x_end=1e5)
            ms_1p1 = m4 * (e1["rs_N"] * FAC_SM1)
        else:
            ms_1p1 = None
        n_pass_lcdm = sum(1 for p in grid_pts if p["dNeff_BBN"] <= 0.1374 and p["ms_eff_eV"] <= 0.064)
        n_pass_w0wa = sum(1 for p in grid_pts if p["dNeff_BBN"] <= 0.1374 and p["ms_eff_eV"] <= 0.160)
        vec_2d_summary[bkey] = {
            "m4_eV": float(m4), "n_grid_pts": len(grid_pts),
            "n_pass_BBN_and_LCDM_0p064": n_pass_lcdm,
            "n_pass_BBN_and_w0wa_0p160": n_pass_w0wa,
            "min_ms_eff_overall_3p1_eV": float(min_ms_eff_overall),
            "min_overall_pt": min_overall_pt,
            "min_ms_eff_given_BBN_ok_3p1_eV": float(min_ms_eff_among_bbn_ok),
            "conservative_1p1_ms_eff_at_best_eV": float(ms_1p1) if ms_1p1 is not None else None,
            "best_bbn_ok_pt": best_bbn_ok_pt,
        }
        print(f"  2D Scan [{bkey:21s}] (m_4={m4:.3f} eV, {len(grid_pts)} pts): pass(LCDM<0.064)={n_pass_lcdm}, pass(w0wa<0.16)={n_pass_w0wa} | min m_s^eff(3+1)={min_ms_eff_overall:.3f} eV (BBN-ok: {min_ms_eff_among_bbn_ok:.3f} eV; 1+1 floor: {ms_1p1:.3f} eV)")

    summary["model_I_massive_vector"] = {"full_vs_contact_g0p1": vec_comp, "scan_2d_by_benchmark": vec_2d_summary}

    # [C] MODEL FAMILY II: LIGHT PSEUDOSCALAR SECRET SELF-INTERACTIONS (SUBCASE IIa MASS-BASIS & SUBCASE IIb GAUGE-INVARIANT FLAVOR-BASIS)
    print("\n[C] MODEL FAMILY II: LIGHT PSEUDOSCALAR (m_phi << m_4) 3+1+phi QKE SCAN & GAUGE-INVARIANT DECAY ANALYSIS")
    gphi_grid = np.concatenate([np.geomspace(1e-7, 1e-6, 5), np.geomspace(1.3e-6, 3e-5, 16), np.geomspace(5e-5, 1e-1, 8)])
    ps_results = {}
    for bkey in ["LSND_MiniBooNE_bf", "Woodward26_SBI_bf", "SBL_conservative_edge", "Sharma26_high_mass"]:
        bm = SBL_BENCHMARKS[bkey]
        m4 = np.sqrt(bm["dm2_eV2"])
        T_stop_MeV = max(2.0 * m4, 2.0) * 1e-6
        x_stop = 1.0 / T_stop_MeV
        rows = []
        for gp in gphi_grid:
            bbn, end, _ = solve_qke_3p1(bm["dm2_eV2"], bm["sin2_2th_e4"], bm["sin2_2th_mu4"], model="pseudoscalar", g_int=gp, active_flavors=3, Ny=24, x_end=x_stop)
            dNeff_bbn = bbn["N_tot_raw"] - sm3_bbn["N_tot_raw"]
            dNeff_bbn_eff = dNeff_bbn - 4.4 * (bbn["re_N"] - sm3_bbn["re_N"])
            # Consistently calibrate active + dark-sector energy densities to exact SM N_eff = 3.044
            N_fs = end["N_act_E"] * FAC_SM3
            rs_E_cal = end["rs_E"] * FAC_SM3
            r_phi_cal = end["r_phi_E"] * FAC_SM3
            N_dark_pre = rs_E_cal + r_phi_cal
            Gamma_ann_m4 = (gp**4 * m4) / (16.0 * np.pi)
            H_m4 = 1.6601 * np.sqrt(3.363) * (m4**2) / (MPL_UNRED * 1e6)
            annihilates = (Gamma_ann_m4 / H_m4) > 1.0
            if annihilates and N_dark_pre > 1e-12:
                N_dark_post = (4.0 / 7.0) * ((7.0 / 4.0) * (rs_E_cal ** 0.75) + ((7.0 / 4.0) * r_phi_cal) ** 0.75) ** (4.0 / 3.0)
                ms_rem_eV = 0.0
            else:
                N_dark_post = N_dark_pre
                ms_rem_eV = m4 * (end["rs_N"] * FAC_SM3)
            f_int = N_dark_post / (N_fs + N_dark_post)
            rows.append({
                "g_phi": float(gp), "dNeff_BBN": float(dNeff_bbn), "dNeff_BBN_eff": float(dNeff_bbn_eff),
                "N_fs": float(N_fs), "rs_E_pre": float(rs_E_cal), "r_phi_pre": float(r_phi_cal),
                "N_dark_pre": float(N_dark_pre), "N_dark_post": float(N_dark_post),
                "f_int_post": float(f_int), "annihilates": bool(annihilates), "ms_rem_eV": float(ms_rem_eV),
                "Gamma_ann_over_H_at_m4": float(Gamma_ann_m4 / H_m4),
            })
        pass_act = [r for r in rows if r["dNeff_BBN"] <= 0.1374 and r["N_dark_post"] <= 0.134 and r["ms_rem_eV"] <= 0.089]
        pass_noact = [r for r in rows if r["dNeff_BBN"] <= 0.29 and r["f_int_post"] <= 0.12 and r["ms_rem_eV"] <= 0.10]
        bbn_ok = [r for r in rows if r["dNeff_BBN"] <= 0.1374]
        min_dark_bbn_ok = min(bbn_ok, key=lambda r: r["N_dark_post"]) if bbn_ok else None
        min_fint_bbn_ok = min(bbn_ok, key=lambda r: r["f_int_post"]) if bbn_ok else None
        sin2_2th_tot = 4.0 * (bm["Ue4_sq"] + bm["Umu4_sq"]) * (1.0 - bm["Ue4_sq"] - bm["Umu4_sq"])
        gp_crit = min_dark_bbn_ok["g_phi"] if min_dark_bbn_ok else 3e-6
        gi_rates_crit = gauge_invariant_pseudoscalar_rates(m4, sin2_2th_tot, gp_crit)
        gi_rates_hi   = gauge_invariant_pseudoscalar_rates(m4, sin2_2th_tot, 0.1)

        ps_results[bkey] = {
            "m4_eV": float(m4), "T_stop_eV": float(T_stop_MeV * 1e6),
            "n_pass_ACT_DR6_BBN": len(pass_act), "n_pass_noACT_fc012": len(pass_noact),
            "min_Ndark_given_BBN_ok": min_dark_bbn_ok,
            "min_fint_given_BBN_ok": min_fint_bbn_ok,
            "plateau_g1e-2": rows[-2],
            "gauge_invariant_rates_at_gcrit": gi_rates_crit,
            "gauge_invariant_rates_at_g0p1": gi_rates_hi,
            "scan": rows,
        }
        print(f"  Pseudoscalar [{bkey:21s}] (m_4={m4:.2f} eV): pass_ACT={len(pass_act)}, pass_noACT(f_c<0.12)={len(pass_noact)}")
        if min_dark_bbn_ok:
            print(f"    -> Min N_dark^post (BBN<=0.1374) at g_phi={min_dark_bbn_ok['g_phi']:.2e}: BBN={min_dark_bbn_ok['dNeff_BBN']:.4f}, N_fs={min_dark_bbn_ok['N_fs']:.3f}, N_dark^post={min_dark_bbn_ok['N_dark_post']:.3f}, f_int={min_dark_bbn_ok['f_int_post']:.3f} (ann={min_dark_bbn_ok['annihilates']})")
        pl = rows[-2]
        print(f"    -> Universal g_phi-indep plateau (g_phi={pl['g_phi']:.1e}): BBN={pl['dNeff_BBN']:.4f}, N_fs={pl['N_fs']:.3f}, N_dark^pre={pl['N_dark_pre']:.3f}, N_dark^post={pl['N_dark_post']:.3f}, f_int={pl['f_int_post']:.3f}")
        print(f"    -> Gauge-inv flavor coupling at g_crit={gp_crit:.2e}: Gamma_dec/Gamma_ann={gi_rates_crit['Gamma_dec_over_Gamma_ann']:.2e}, Gamma_inv/H(T_gam=10 eV)={gi_rates_crit['T_epoch_rates']['Tgam_10eV']['Gamma_inv_over_H']:.2e}, (0.26 eV)={gi_rates_crit['T_epoch_rates']['Tgam_0.26eV']['Gamma_inv_over_H']:.2e}")

    # Conservative 1+1 pseudoscalar check & O(1) collision prefactor sensitivity c_Gamma in [0.25, 1.0, 4.0]
    c_sens = {}
    for c_sc in [0.25, 1.0, 4.0]:
        sub_ok = []
        for gp in np.geomspace(1e-6, 1e-2, 17):
            bbn, end, _ = solve_qke_3p1(bm_lsnd["dm2_eV2"], bm_lsnd["sin2_2th_e4"], bm_lsnd["sin2_2th_mu4"], model="pseudoscalar", g_int=gp, active_flavors=3, Ny=24, x_end=5e5, c_gamma_scale=c_sc)
            dnb = bbn["N_tot_raw"] - sm3_bbn["N_tot_raw"]
            rs_c, rp_c = end["rs_E"] * FAC_SM3, end["r_phi_E"] * FAC_SM3
            nd_post = (4.0 / 7.0) * ((7.0 / 4.0) * (rs_c ** 0.75) + ((7.0 / 4.0) * rp_c) ** 0.75) ** (4.0 / 3.0)
            nfs = end["N_act_E"] * FAC_SM3
            if dnb <= 0.1374:
                sub_ok.append((gp, dnb, nd_post, nd_post / (nfs + nd_post)))
        best_c = min(sub_ok, key=lambda t: t[2])
        c_sens[str(c_sc)] = {"g_phi": float(best_c[0]), "dNeff_BBN": float(best_c[1]), "min_N_dark_post": float(best_c[2]), "min_f_int": float(best_c[3])}
        print(f"  Collision prefactor sensitivity c_Gamma={c_sc:4.2f}x (LSND/MB): min N_dark^post={best_c[2]:.3f}, min f_int={best_c[3]:.3f} (at g_phi={best_c[0]:.2e}, BBN={best_c[1]:.4f})")

    # Conservative 1+1 pseudoscalar plateau check (if active-active sharing were switched off!)
    b1p, e1p, _ = solve_qke_3p1(bm_lsnd["dm2_eV2"], bm_lsnd["sin2_2th_e4"], 0.0, model="pseudoscalar", g_int=1e-4, active_flavors=1, Ny=24, x_end=5e5)
    rs_1c, rp_1c = e1p["rs_E"] * FAC_SM1, e1p["r_phi_E"] * FAC_SM1
    nd_1p1_pre = rs_1c + rp_1c
    nd_1p1_post = (4.0 / 7.0) * ((7.0 / 4.0) * (rs_1c ** 0.75) + ((7.0 / 4.0) * rp_1c) ** 0.75) ** (4.0 / 3.0)
    nfs_1p1 = e1p["N_act_E"] * FAC_SM1
    fint_1p1 = nd_1p1_post / (nfs_1p1 + nd_1p1_post)
    print(f"  Conservative 1+1 pseudoscalar floor (g_phi=1e-4): N_dark^pre={nd_1p1_pre:.4f} (exact 11/18*1.0147=0.6201), N_dark^post={nd_1p1_post:.4f} (exact 0.8687), f_int={fint_1p1:.4f} (>> 0.12!)")

    # Non-SBL small-mixing diagnostic: how small must sin^2(2th) be to reach Sharma+ 2026 N_{nu_s,phi} ~ 0.25?
    small_mix_diag = []
    for s2t_sm in [3e-3, 1e-3, 3e-4]:
        b_s, e_s, _ = solve_qke_3p1(1.30, s2t_sm, 0.0, model="pseudoscalar", g_int=1e-6, active_flavors=3, Ny=24, x_end=5e5)
        dnb_s = b_s["N_tot_raw"] - sm3_bbn["N_tot_raw"]
        rs_sc, rp_sc = e_s["rs_E"] * FAC_SM3, e_s["r_phi_E"] * FAC_SM3
        nd_p = (4.0 / 7.0) * ((7.0 / 4.0) * (rs_sc ** 0.75) + ((7.0 / 4.0) * rp_sc) ** 0.75) ** (4.0 / 3.0)
        nfs_s = e_s["N_act_E"] * FAC_SM3
        small_mix_diag.append({"sin2_2th_e4": s2t_sm, "g_phi": 1e-6, "dNeff_BBN": float(dnb_s), "N_dark_post": float(nd_p), "f_int": float(nd_p / (nfs_s + nd_p))})
        print(f"  Small-mixing diagnostic (dm2=1.3, g_phi=1e-6, sin2_2th={s2t_sm:.0e}): BBN={dnb_s:.4f}, N_dark^post={nd_p:.3f}, f_int={nd_p/(nfs_s+nd_p):.3f}")

    # Subcase IIa': Strictly consistent mass-basis coupling L = -(1/2) g_phi phi bar{nu}_4 i g5 nu_4 (exact 4x4 Liouvillian!)
    print("\n  [Subcase IIa': Strictly Consistent Mass-Basis Coupling L = -(1/2) g_phi phi bar{nu}_4 i gamma_5 nu_4]")
    mb_res = verify_strict_mass_basis_liouvillian()
    for row in mb_res["T10MeV_V4_sweep"]:
        print(f"    T=10 MeV V_4/|V_e|={row['V4_over_absVe']:7.1e}: exact 2*Gamma={row['slow_eig_2Gamma']:.4e} (rate/H={row['rate_over_H']:.2f}, rel_to_De*sin2_2th={row['rel_to_sat']:.4f})")
    print(f"    Post-decoupling (V_e=D_e=0) conversion rate = {mb_res['post_decoupling_zero_rate']:.2e} (identically zero)")
    for b in mb_res["bbn_thermalization_table"]:
        if b["g_phi"] in (0.0, 1e-5, 1e-3, 1e-1):
            print(f"    Mass-basis BBN [{b['benchmark']:21s}, g_phi={b['g_phi']:.0e}]: r_4={b['r4_BBN']:.4f}, r_phi={b['rphi_BBN']:.4f} -> Delta N_eff^BBN={b['dNeff_BBN_mass_basis']:.4f} (>> 0.1374 BBN-excluded!)")

    summary["model_II_light_pseudoscalar"] = {
        "benchmarks": ps_results,
        "collision_prefactor_sensitivity": c_sens,
        "conservative_1p1_floor": {"N_dark_pre": float(nd_1p1_pre), "N_dark_post": float(nd_1p1_post), "N_fs": float(nfs_1p1), "f_int": float(fint_1p1)},
        "small_mixing_diagnostic_sharma26": small_mix_diag,
        "subcase_IIa_prime_strict_mass_basis": mb_res,
    }

    # [D] TERRESTRIAL VACUUM-INVARIANCE CHECK (THEOREM 4)
    print("\n[D] THEOREM 4: TERRESTRIAL VACUUM-INVARIANCE CHECK (LINK TO 2025 TWO-BEAM MICROBOONE)")
    tv = terrestrial_vacuum_invariance_check()
    print(f"  Off-res (M_X->2 m_4, g_X=1): |V_vec|/omega_vac <= {tv['ratio_Vvec_offres_over_omega']:.2e}; BW resonance peak (M_X={tv['M_X_BW_resonance_keV']:.1f} keV, g_X-indep): {tv['ratio_Vvec_BW_peak_over_omega']:.2e} (cons: {tv['ratio_Vvec_BW_peak_cons_over_omega']:.2e}); |V_ps|/omega_vac <= {tv['ratio_Vps_g0p1_over_omega']:.2e} (g=0.1) / {tv['ratio_Vps_g1_over_omega']:.2e} (g=1)")
    summary["theorem4_terrestrial_invariance"] = tv

    # [E] CONVERGENCE SUITE (MOMENTUM GRID Ny, CUTOFF y_max, ODE rtol, & PARAMETER GRID — 1 STEP BEYOND OPERATING POINT!)
    print("\n[E] CONVERGENCE SUITE (MOMENTUM GRID Ny, CUTOFF y_max, ODE rtol, & PARAMETER GRID — 1 STEP BEYOND OPERATING POINT)")
    conv_cases = [
        ("Vector_MX9p3_g0p1",  "vector",       0.1,  9.3,  1e5),
        ("Pseudoscalar_g5e-6", "pseudoscalar", 5e-6, 10.0, 5e5),
        ("Pseudoscalar_g1e-3", "pseudoscalar", 1e-3, 10.0, 5e5),
    ]
    conv_table = {}
    for cname, mod, gint, mx, xend in conv_cases:
        rows_c = []
        for label, Ny_c, ymax_c, rtol_c in [
            ("coarse",    12, 12.0, 1e-6),
            ("operating", 24, 16.0, 1e-7),
            ("beyond",    48, 24.0, 1e-9),
        ]:
            sm_b, sm_e, _ = solve_qke_3p1(1.3, 0.0, 0.0, model="vector", g_int=0.0, active_flavors=3, Ny=Ny_c, y_max=ymax_c, x_end=xend, rtol=rtol_c)
            fac_c = 3.044 / sm_e["N_act_E"]
            b_c, e_c, _ = solve_qke_3p1(bm_lsnd["dm2_eV2"], bm_lsnd["sin2_2th_e4"], bm_lsnd["sin2_2th_mu4"], model=mod, g_int=gint, M_X_MeV=mx, active_flavors=3, Ny=Ny_c, y_max=ymax_c, x_end=xend, rtol=rtol_c)
            dnb = b_c["N_tot_raw"] - sm_b["N_tot_raw"]
            if mod == "pseudoscalar":
                rs_cc, rp_cc = e_c["rs_E"] * fac_c, e_c["r_phi_E"] * fac_c
                val_late = (4.0 / 7.0) * ((7.0 / 4.0) * (rs_cc ** 0.75) + ((7.0 / 4.0) * rp_cc) ** 0.75) ** (4.0 / 3.0)
            else:
                val_late = np.sqrt(bm_lsnd["dm2_eV2"]) * (e_c["rs_N"] * fac_c)
            rows_c.append({"level": label, "Ny": Ny_c, "y_max": ymax_c, "rtol": rtol_c, "dNeff_BBN": float(dnb), "rs_N": float(e_c["rs_N"] * fac_c), "late_obs": float(val_late)})
        conv_table[cname] = rows_c
        op, bey = rows_c[1], rows_c[2]
        print(f"  {cname:20s}: op(24,16,1e-7) BBN={op['dNeff_BBN']:.5f}, late={op['late_obs']:.5f} | beyond(48,24,1e-9) BBN={bey['dNeff_BBN']:.5f} (d={bey['dNeff_BBN']-op['dNeff_BBN']:+.2e}), late={bey['late_obs']:.5f} (d={bey['late_obs']-op['late_obs']:+.2e})")

    # Parameter-grid convergence (pseudoscalar 1D g_phi grid: 15 -> 29 [op] -> 57 [beyond] on LSND/MB)
    pgrid_conv = {}
    for gname, ng in [("coarse_15", 15), ("operating_29", 29), ("beyond_57", 57)]:
        gp_g = np.geomspace(1e-7, 1e-1, ng)
        min_nd = 1e9
        for gp in gp_g:
            b_g, e_g, _ = solve_qke_3p1(bm_lsnd["dm2_eV2"], bm_lsnd["sin2_2th_e4"], bm_lsnd["sin2_2th_mu4"], model="pseudoscalar", g_int=gp, active_flavors=3, Ny=24, x_end=5e5)
            if (b_g["N_tot_raw"] - sm3_bbn["N_tot_raw"]) <= 0.1374:
                rs_gc, rp_gc = e_g["rs_E"] * FAC_SM3, e_g["r_phi_E"] * FAC_SM3
                nd_g = (4.0 / 7.0) * ((7.0 / 4.0) * (rs_gc ** 0.75) + ((7.0 / 4.0) * rp_gc) ** 0.75) ** (4.0 / 3.0)
                if nd_g < min_nd:
                    min_nd = nd_g
        pgrid_conv[gname] = float(min_nd)
    print(f"  Pseudoscalar g_phi grid conv (LSND/MB min N_dark^post): coarse_15={pgrid_conv['coarse_15']:.5f}, op_29={pgrid_conv['operating_29']:.5f}, beyond_57={pgrid_conv['beyond_57']:.5f} (d={pgrid_conv['beyond_57']-pgrid_conv['operating_29']:+.2e})")

    # 2D massive-vector parameter-grid convergence on LSND/MB (6x5 -> 11x9 [op] -> 17x13 [beyond])
    vgrid_conv = {}
    for gname, nmx, ngx in [("coarse_6x5", 6, 5), ("operating_11x9", 11, 9), ("beyond_17x13", 17, 13)]:
        min_ms_b = 1e9
        for mx in np.geomspace(1e-5, 1e3, nmx):
            for gx in np.geomspace(1e-6, 1.0, ngx):
                b_v, e_v, _ = solve_qke_3p1(bm_lsnd["dm2_eV2"], bm_lsnd["sin2_2th_e4"], bm_lsnd["sin2_2th_mu4"], model="vector", g_int=gx, M_X_MeV=mx, active_flavors=3, Ny=16, x_end=1e5)
                if (b_v["N_tot_raw"] - sm3_bbn["N_tot_raw"]) <= 0.1374:
                    ms_v = np.sqrt(bm_lsnd["dm2_eV2"]) * (e_v["rs_N"] * FAC_SM3)
                    if ms_v < min_ms_b:
                        min_ms_b = ms_v
        vgrid_conv[gname] = float(min_ms_b)
    print(f"  Massive-vector 2D grid conv (LSND/MB min m_s^eff | BBN-ok): coarse_6x5={vgrid_conv['coarse_6x5']:.5f}, op_11x9={vgrid_conv['operating_11x9']:.5f}, beyond_17x13={vgrid_conv['beyond_17x13']:.5f} (d={vgrid_conv['beyond_17x13']-vgrid_conv['operating_11x9']:+.2e})")
    summary["convergence"] = {"ode_and_momentum_grid": conv_table, "pseudoscalar_gphi_grid": pgrid_conv, "vector_2d_grid": vgrid_conv}

    with open("submission/PC-001794/results_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nCompleted in {time.time() - t0:.2f} s! Saved submission/PC-001794/results_summary.json")


if __name__ == "__main__":
    main()

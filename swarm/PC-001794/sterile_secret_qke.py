#!/usr/bin/env python3
"""
Rigorous Momentum-Resolved 3+1 Quantum Kinetic Analysis of Secret Sterile-Neutrino
Self-Interactions (Massive Vector & Light Pseudoscalar Mediators) Against 2025-2026
Cosmological Bounds (ACT DR6, DESI DR2, BBN) and Two-Beam MicroBooNE (PC-001794).

Usage:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
    python3 sterile_secret_qke.py
"""
import json
import os
import sys
import time
import numpy as np
from numba import njit
from scipy.integrate import solve_ivp, quad, cumulative_trapezoid
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import kn
from numpy.polynomial.legendre import leggauss

sys.stdout.reconfigure(line_buffering=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# ==============================================================================
# 1. FUNDAMENTAL CONSTANTS (MeV natural units, hbar = c = k_B = 1) & 2025-2026 BOUNDS
# ==============================================================================
G_F = 1.1663787e-11       # MeV^-2
G_F_EV2 = G_F * 1e-12     # eV^-2
MPL_UNRED = 1.22089e22    # MeV (G_N = 1 / MPL_UNRED^2)
MPL_EV = MPL_UNRED * 1e6  # eV
M_W = 80379.0             # MeV
M_Z = 91187.6             # MeV
M_E = 0.51099895          # MeV
T_GAM0_EV = 2.34865e-4    # Present CMB temperature 2.7255 K in eV
RHO_1NU_HAT = (7.0 * np.pi**2) / 120.0   # rho_{1 std nu} / T_nu^4 (Majorana/Weyl, g=2)

# NuFIT standard 3-neutrino oscillation parameters (Normal Ordering)
DM2_31_MEV2 = 2.51e-3 * 1e-12   # MeV^2
DM2_21_MEV2 = 7.42e-5 * 1e-12   # MeV^2
SIN2_2TH23 = 0.990
SIN2_2TH13 = 0.085
SIN2_2TH12 = 0.851
NUFIT_S12_SQ = 0.307
NUFIT_S13_SQ = 0.0220
NUFIT_S23_SQ = 0.546

# 2025-2026 Observational Bounds (and dedicated collisional-Boltzmann MCMC bounds)
BOUNDS_2025_2026 = {
    "ACT_DR6_BBN_dNeff_95": 0.1374,      # Truncated-Gaussian 95% CL from P-ACT-LB-D-He N_eff=2.89+/-0.11 (arXiv:2503.14454 Eq. 44)
    "ACT_DR6_CMB_He_dNeff_95": 0.1794,   # Truncated-Gaussian (dNeff>=0) 95% CL from BBN-independent P-ACT-LB-He N_eff=2.86+/-0.14, Y_p=0.2444+/-0.0029 (arXiv:2503.14454 Eq. 47)
    "ACT_DR6_CMB_PACTLB_dNeff_95": 0.1616, # Truncated-Gaussian 95% CL from P-ACT-LB N_eff=2.86+/-0.13 (arXiv:2503.14454 Eqs. 30-31; one-tail N_eff<3.08)
    "ACT_DR6_CMB_DR2_dNeff_95": 0.1677,  # Truncated-Gaussian 95% CL from P-ACT-LB DR2 N_eff=2.92+/-0.12 (arXiv:2503.14454 Appendix)
    "Cvetko25_WZDR_NIR_95": 0.246,       # Stepped dark radiation (WZDR) 95% CL from P-ACT-LBS (Cvetko+ Dec 2025, arXiv:2512.19633; <0.266 at l<3000)
    "Cvetko25_Ntot_fs_idr_95": 0.165,    # Truncated-Gaussian 95% CL from generalized N_fs+N_idr=2.87+/-0.13 (P-ACT-LBS, arXiv:2512.19633)
    "ACT_DR6_Nidr_95": 0.134,            # P-ACT-LB 95% CL self-interacting dark radiation (arXiv:2503.14454)
    "ACT_DR6_Geff_MI_MeV2_95": 7.9e-3,   # P-ACT-LB 95% CL heavy-mediator MI_nu limit for 3 interacting species (0<=G_eff^2<=(1e-2)^2, arXiv:2503.14454 Eq. 37; SI_nu disfavored by dchi2=-7.3 to -10.6 for 3 species)
    "ACT_DR6_Geff_1f_SI_log10_peak": -1.33,   # P-ACT-LB 68% CL SI_nu posterior peak for 1 interacting family: log10(G_eff MeV^2) = -1.33^{+0.21}_{-0.14} (dchi2_SInu=-5.5, arXiv:2503.14454 Sec. VI.1.3)
    "ACT_DR6_Geff_1f_SI_95upper_MeV2": 0.123, # +2sigma upper edge (10^(-1.33+2*0.21)) of ACT DR6 1-family SI_nu posterior peak
    "ACT_DR6_Geff_1f_SI_3sig_MeV2": 0.200,    # +3sigma upper edge (10^(-1.33+3*0.21)) of ACT DR6 1-family SI_nu posterior peak
    "ACT_DR6_geff4_light_95": 1.3e-27,   # P-ACT-LB 95% CL light-mediator self-interacting active neutrinos (arXiv:2503.14454)
    "Sharma26_ACT_Nvsphi_95": 0.13,      # Planck+SPT+ACT DR6 95% CL (arXiv:2605.18716 Appendix)
    "Sharma26_CMB_fc_95": 0.12,          # Planck+SPT CMB-only 95% CL interacting fraction f_c (arXiv:2605.18716 Appendix Fig. 7)
    "Sharma26_DESI_Nvsphi_mean": 0.253,  # Planck+SPT+DESI DR2 (no ACT) (arXiv:2605.18716)
    "Sharma26_DESI_Nvsphi_sig": 0.094,
    "DESI_DR2_LCDM_sum_mnu_95": 0.064,   # eV, CMB+DESI DR2 LCDM (arXiv:2503.14738)
    "ACT_DR6_sum_mnu_95": 0.089,         # eV, P-ACT-LB LCDM (arXiv:2503.14454)
    "DESI_DR2_w0wa_sum_mnu_95": 0.160,   # eV, CMB+DESI DR2 w0waCDM (arXiv:2503.14738)
    "NO_active_sum_mnu_min": 0.059,      # eV, minimum active neutrino mass sum in Normal Ordering
    "Song18_GX_over_GF_TTBAO_95": 2.0e8, # Dedicated collisional-Boltzmann MCMC, Planck TT+BAO broad prior (arXiv:1805.08218, log10(GX/GF)<8.30)
    "Song18_GX_over_GF_TT_95": 7.9e8,    # Planck TT broad prior (arXiv:1805.08218, log10(GX/GF)<8.90)
    "Forastieri17_GX_over_GF_BAO_95": 2.0e10,  # Planck+BAO collisional-Boltzmann MCMC (arXiv:1704.00626, <1.97e10 G_F)
    "Forastieri17_GX_over_GF_CMB_95": 2.8e10,  # Planck-only collisional-Boltzmann MCMC (arXiv:1704.00626)
}

def _make_benchmark(label, source, dm2_eV2, ue4_sq, umu4_sq, split_note):
    return {
        "label": label,
        "source": source,
        "split_note": split_note,
        "dm2_eV2": float(dm2_eV2),
        "m4_eV": float(np.sqrt(dm2_eV2)),
        "Ue4_sq": float(ue4_sq),
        "Umu4_sq": float(umu4_sq),
        "sin2_th_tot": float(ue4_sq + umu4_sq),
        "sin2_2th_e4": float(4.0 * ue4_sq * (1.0 - ue4_sq)),
        "sin2_2th_mu4": float(4.0 * umu4_sq * (1.0 - umu4_sq)),
        "sin2_2th_mue": float(4.0 * ue4_sq * umu4_sq),
    }

# Cited Short-Baseline (SBL) Appearance Mixing Benchmarks (all satisfy sin^2(2th_mue) >= 0.003 > P_LSND = 0.264%!)
# For appearance-only fits constraining only sin^2(2th_mue) = 4 |Ue4|^2 |Umu4|^2, AM-GM gives
# |Ue4|^2 + |Umu4|^2 >= sqrt(sin^2 2th_mue), achieved at the conservative symmetric minimum-mixing split
# |Ue4|^2 = |Umu4|^2 = 0.5 * sqrt(sin^2 2th_mue).
_U_MB20_SYM = 0.5 * np.sqrt(0.8070)
_U_LSND_SYM = 0.5 * np.sqrt(0.0030)
_U_DENTLER_SYM = 0.5 * np.sqrt(6.31e-3)
_U_SHARMA_LSND_SYM = 0.5 * np.sqrt(2.0 * 0.00264)  # High-dm^2 averaged LSND: P = 0.5 * sin^2(2th_mue) = 0.264%

SBL_BENCHMARKS = {
    "MiniBooNE20_bf": _make_benchmark(
        label="MiniBooNE 2020 low-dm^2 two-neutrino best-fit (arXiv:2006.16883)",
        source="Aguilar-Arevalo et al., PRD 103, 052002 (2021), arXiv:2006.16883",
        dm2_eV2=0.043, ue4_sq=_U_MB20_SYM, umu4_sq=_U_MB20_SYM,
        split_note="Conservative AM-GM symmetric split |Ue4|^2=|Umu4|^2=0.5*sqrt(0.8070)=0.4492",
    ),
    "MB_uB22_low_bf": _make_benchmark(
        label="MiniBooNE+MicroBooNE CCQE 3+1 best-fit at ~0.20 eV^2 LSND lower edge (arXiv:2201.01724 Table I)",
        source="Aguilar-Arevalo et al., PRL 129, 201801 (2022), arXiv:2201.01724",
        dm2_eV2=0.209, ue4_sq=0.016, umu4_sq=0.500,
        split_note="Direct 3+1 fit parameters |Ue4|^2=0.016, |Umu4|^2=0.500 (sin^2 2th_mue=0.0320)",
    ),
    "Woodward26_SBI_bf": _make_benchmark(
        label="Joint MiniBooNE+MicroBooNE SBI best-fit (Woodward et al. 2026, arXiv:2609.26965)",
        source="Woodward et al. (2026), arXiv:2609.26965 Fig. 11",
        dm2_eV2=0.30, ue4_sq=0.28**2, umu4_sq=0.19**2,
        split_note="Direct 3+1 fit parameters Ue4=0.28, Umu4=0.19 (sin^2 2th_mue=0.01132)",
    ),
    "Dentler18_app_bf": _make_benchmark(
        label="Combined SBL appearance best-fit (Dentler et al. 2018, arXiv:1803.10661 Table VI, DaR+DiF)",
        source="Dentler et al., JHEP 08 (2018) 010, arXiv:1803.10661",
        dm2_eV2=0.559, ue4_sq=_U_DENTLER_SYM, umu4_sq=_U_DENTLER_SYM,
        split_note="Conservative AM-GM minimum-sum symmetric split |Ue4|^2=|Umu4|^2=0.5*sqrt(6.31e-3)=0.03972",
    ),
    "LSND_bf": _make_benchmark(
        label="LSND appearance best-fit (arXiv:hep-ex/0104049; MicroBooNE 2512.07159 test point)",
        source="Aguilar et al., PRD 64, 112007 (2001), arXiv:hep-ex/0104049",
        dm2_eV2=1.20, ue4_sq=_U_LSND_SYM, umu4_sq=_U_LSND_SYM,
        split_note="Conservative AM-GM minimum-sum symmetric split |Ue4|^2=|Umu4|^2=0.5*sqrt(0.0030)=0.02739",
    ),
    "LSND_upper_10eV2": _make_benchmark(
        label="LSND upper allowed-band edge (10 eV^2, high-dm^2 averaged P=0.264%, hep-ex/0104049)",
        source="Aguilar et al., PRD 64, 112007 (2001), arXiv:hep-ex/0104049",
        dm2_eV2=10.0, ue4_sq=_U_SHARMA_LSND_SYM, umu4_sq=_U_SHARMA_LSND_SYM,
        split_note="Conservative AM-GM symmetric split for sin^2 2th_mue=2*P_LSND=5.28e-3 (|Ue4|^2=|Umu4|^2=0.03633)",
    ),
    "Sharma26_LSND_hi": _make_benchmark(
        label="Sharma+ 2026 DESI best-fit mass (5.8 eV) with LSND high-dm^2 averaged appearance mixing",
        source="Sharma+ (2026) arXiv:2605.18716 mass + LSND hep-ex/0104049 high-dm^2 P=0.264%",
        dm2_eV2=5.8**2, ue4_sq=_U_SHARMA_LSND_SYM, umu4_sq=_U_SHARMA_LSND_SYM,
        split_note="Conservative AM-GM symmetric split for sin^2 2th_mue=2*P_LSND=5.28e-3 (|Ue4|^2=|Umu4|^2=0.03633)",
    ),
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

    # Pass 1: per-mode V_s, Gamma_s, and identically energy-conserving redistribution target rs_targ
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

    t_span = [np.log(x_start), np.log(x_end)]
    sol = None
    with np.errstate(divide="ignore", invalid="ignore"):
        for method, kw in [
            ("Radau", {"rtol": rtol, "atol": atol}),
            ("BDF", {"rtol": rtol, "atol": atol}),
            ("BDF", {"rtol": rtol, "atol": atol, "first_step": 1e-6}),
            ("LSODA", {"rtol": rtol, "atol": atol}),
        ]:
            try:
                cand = solve_ivp(rhs, t_span, Y0, method=method, **kw)
                if cand is not None and cand.success and abs(cand.t[-1] - t_span[1]) < 1e-6:
                    sol = cand
                    break
            except Exception:
                continue
    if sol is None or not sol.success:
        raise RuntimeError(f"QKE ODE solver failed for dm2={dm2_eV2}, model={model}, g={g_int}, MX={M_X_MeV}")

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
            N_act_N = float(np.dot(w_N, re + rm + rt))
            re_N = float(np.dot(w_N, re))
        else:
            re, rs = Yv[0:nm], Yv[nm:2*nm]
            rp = float(max(0.0, Yv[2*nm])) if track_phi else 0.0
            N_act_E = 2.0 + float(np.dot(w_E, re))
            N_act_N = 2.0 + float(np.dot(w_N, re))
            re_N = float(np.dot(w_N, re))
        rs_E = float(np.dot(w_E, rs))
        rs_N = float(np.dot(w_N, rs))
        return {"N_act_E": N_act_E, "N_act_N": N_act_N, "re_N": re_N, "rs_E": rs_E, "rs_N": rs_N, "r_phi_E": rp, "N_tot_raw": N_act_E + rs_E + rp}

    return extract(2.0), extract(x_end), sol

# ==============================================================================
# 4b. MODEL I LATE-TIME FREE-STREAMING, ACTIVE SCATTERING & 3-BODY DECAY DIAGNOSTICS
# ==============================================================================
def H_of_z_eV(z):
    T_gam = T_GAM0_EV * (1.0 + z)
    g_star = 3.363 * (1.0 + 3401.0 / (1.0 + z))
    return 1.6601 * np.sqrt(g_star) * (T_gam**2) / MPL_EV

def Gamma_s_vector_eV(z, mx_eV, gx, rs_cal=0.761):
    """Full-propagator (off-shell + on-shell s-channel X resonance) sterile self-scattering rate at redshift z."""
    T_gam = T_GAM0_EV * (1.0 + z)
    T_nu = ((4.0 / 11.0) ** (1.0 / 3.0)) * T_gam
    p = 3.15137 * T_nu
    s_eff = 4.0 * p * (3.15137 * T_nu)
    g_off = (gx**4 * p * (rs_cal * T_nu**4)) / (6.30 * (mx_eV**4 + s_eff**2))
    arg = (mx_eV**2) / max(4.0 * p * T_nu, 1e-40)
    g_res = (gx**2 * mx_eV**2 * T_nu / (24.0 * np.pi * p**2)) * np.log1p(np.exp(-arg)) if arg < 50.0 else 0.0
    return float(g_off + g_res)

# Precomputed massive Fermi-Dirac moments & LCDM sound-horizon table for exact 4->3 reheating Boltzmann ODE
_H0_MPC_BG = 67.4 / 299792.458
_H_FID_BG = 0.674
_OM_B_BG = 0.02237 / (_H_FID_BG**2)
_OM_C_BG = 0.1200 / (_H_FID_BG**2)
_OM_M_BG = _OM_B_BG + _OM_C_BG
_OM_GAM_BG = 2.469e-5 / (_H_FID_BG**2)
_N_EFF_SM_BG = 3.044
_OM_1NU_BG = _OM_GAM_BG * (7.0 / 8.0) * ((4.0 / 11.0) ** (4.0 / 3.0))
_RB_COEFF_BG = 0.75 * _OM_B_BG / _OM_GAM_BG
_T_NU0_EV_BG = ((4.0 / 11.0) ** (1.0 / 3.0)) * T_GAM0_EV
_EV_TO_MPC_INV_BG = 1.563738e29

_U_FD_TAB = np.linspace(1e-6, 40.0, 1200)
_XM_FD_TAB = np.concatenate([[0.0], np.geomspace(1e-3, 35.0, 300)])
_I2_FD_TAB = np.empty_like(_XM_FD_TAB)
_I3_FD_TAB = np.empty_like(_XM_FD_TAB)
_IP_FD_TAB = np.empty_like(_XM_FD_TAB)
_IS_FD_TAB = np.empty_like(_XM_FD_TAB)
for _k_fd, _xm_fd in enumerate(_XM_FD_TAB):
    _E_fd = np.sqrt(_U_FD_TAB**2 + _xm_fd**2)
    _f_fd = 1.0 / (np.exp(np.clip(_E_fd, -500.0, 500.0)) + 1.0)
    _I2_FD_TAB[_k_fd] = np.trapezoid(_U_FD_TAB**2 * _f_fd, _U_FD_TAB)
    _I3_FD_TAB[_k_fd] = np.trapezoid(_U_FD_TAB**2 * _E_fd * _f_fd, _U_FD_TAB)
    _IP_FD_TAB[_k_fd] = np.trapezoid((_U_FD_TAB**4 / (3.0 * _E_fd)) * _f_fd, _U_FD_TAB)
    _IS_FD_TAB[_k_fd] = _I3_FD_TAB[_k_fd] + _IP_FD_TAB[_k_fd]
_I2_0_FD = float(_I2_FD_TAB[0])
_I3_0_FD = float(_I3_FD_TAB[0])
_IP_0_FD = float(_IP_FD_TAB[0])
_IS_0_FD = float(_IS_FD_TAB[0])

_U_RS_GRID = np.linspace(np.log(1e-8), np.log(1.0 / 1101.0), 1600)
_A_RS_GRID = np.exp(_U_RS_GRID)
_CS_RS_GRID = 1.0 / np.sqrt(3.0 * (1.0 + _RB_COEFF_BG * _A_RS_GRID))

def _rs_from_N_array(N_arr):
    rho_r = (_OM_GAM_BG + _OM_1NU_BG * N_arr) / (_A_RS_GRID**4)
    rho_m = _OM_M_BG / (_A_RS_GRID**3)
    Hc = _A_RS_GRID * _H0_MPC_BG * np.sqrt(rho_r + rho_m)
    return float((1.0 / Hc[0]) / np.sqrt(3.0) + cumulative_trapezoid(_CS_RS_GRID / Hc, _U_RS_GRID, initial=0.0)[-1])

_DN_RS_TAB = np.concatenate([[0.0], np.geomspace(1e-3, 6.0, 200)])
_RS_CONST_TAB = np.array([_rs_from_N_array(np.full_like(_A_RS_GRID, _N_EFF_SM_BG + dn)) for dn in _DN_RS_TAB])
_RS_SM_REC = float(_RS_CONST_TAB[0])

def _fd_moments_interp(xm):
    if xm <= 0.0:
        return _I2_0_FD, _I3_0_FD, _IP_0_FD, _IS_0_FD
    if xm >= 35.0:
        i2 = np.sqrt(0.5 * np.pi) * (xm**1.5) * np.exp(-xm)
        i3 = (xm + 1.5) * i2
        return float(i2), float(i3), float(i2), float(i3 + i2)
    return (
        float(np.interp(xm, _XM_FD_TAB, _I2_FD_TAB)),
        float(np.interp(xm, _XM_FD_TAB, _I3_FD_TAB)),
        float(np.interp(xm, _XM_FD_TAB, _IP_FD_TAB)),
        float(np.interp(xm, _XM_FD_TAB, _IS_FD_TAB)),
    )

@njit
def _fd_moments_jit(xm, xm_tab, i2_tab, i3_tab, ip_tab, is_tab):
    if xm <= 0.0:
        return i2_tab[0], i3_tab[0], ip_tab[0], is_tab[0]
    if xm >= 35.0:
        i2 = np.sqrt(0.5 * np.pi) * (xm**1.5) * np.exp(-xm)
        i3 = (xm + 1.5) * i2
        return i2, i3, i2, i3 + i2
    # Binary search on sorted xm_tab
    lo = 0
    hi = len(xm_tab) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if xm_tab[mid] <= xm:
            lo = mid
        else:
            hi = mid
    frac = (xm - xm_tab[lo]) / (xm_tab[hi] - xm_tab[lo])
    return (
        i2_tab[lo] + frac * (i2_tab[hi] - i2_tab[lo]),
        i3_tab[lo] + frac * (i3_tab[hi] - i3_tab[lo]),
        ip_tab[lo] + frac * (ip_tab[hi] - ip_tab[lo]),
        is_tab[lo] + frac * (is_tab[hi] - is_tab[lo]),
    )

@njit
def _reheat_rhs_jit(u, N_tot, Y_4_in, m4_eV, mx_eV, gx, s2th_tot, c2th, Gamma_dec3_0,
                    r22_scale, include_2to2, xm_tab, i2_tab, i3_tab, ip_tab, is_tab):
    Y_4 = Y_4_in if Y_4_in > 0.0 else 0.0
    a = np.exp(u)
    Tnu = _T_NU0_EV_BG / a
    i2_0 = i2_tab[0]
    i3_0 = i3_tab[0]
    # Fast 40-step bisection for t_a in [0.05, t_hi] (accuracy ~1e-12)
    t_lo = 0.05
    t_hi = (N_tot / 3.0) ** 0.25 + 0.05
    if t_hi < 0.5:
        t_hi = 0.5
    for _ in range(42):
        tm = 0.5 * (t_lo + t_hi)
        i2m, i3m, _, _ = _fd_moments_jit(m4_eV / (tm * Tnu), xm_tab, i2_tab, i3_tab, ip_tab, is_tab)
        e4m = tm * (i3m / (i2m if i2m > 1e-300 else 1e-300))
        val = 3.0 * (tm**4) + Y_4 * e4m * (i2_0 / i3_0) - N_tot
        if val > 0.0:
            t_hi = tm
        else:
            t_lo = tm
    t_a = 0.5 * (t_lo + t_hi)
    T_a = t_a * Tnu
    xm = m4_eV / T_a
    i2, i3, ip, _ = _fd_moments_jit(xm, xm_tab, i2_tab, i3_tab, ip_tab, is_tab)
    i2_s = i2 if i2 > 1e-300 else 1e-300
    e4_hat = t_a * (i3 / i2_s) * (i2_0 / i3_0)
    p4_hat = t_a * (ip / i2_s) * (i2_0 / i3_0)
    Y_4_eq = (t_a**3) * (i2 / i2_0)
    rho_r = (_OM_GAM_BG + _OM_1NU_BG * N_tot) / (a**4)
    rho_m = _OM_M_BG / (a**3)
    H_eV = (_H0_MPC_BG * np.sqrt(rho_r + rho_m)) / _EV_TO_MPC_INV_BG

    dN_du = Y_4 * (e4_hat - 3.0 * p4_hat)
    e_over_T = i3 / i2_s
    m_over_E = xm / (e_over_T if e_over_T > 1e-12 else 1e-12)
    if m_over_E > 1.0:
        m_over_E = 1.0
    rate_H = (Gamma_dec3_0 * m_over_E) / H_eV
    if include_2to2 and r22_scale > 0.0:
        E4_avg = T_a * e_over_T
        p_a_avg = 3.15137 * T_a
        s44 = 4.0 * E4_avg * E4_avg
        mx4 = mx_eV**4
        R44_base = r22_scale * (gx**4 * (E4_avg**2) * (Tnu**3) / (3.15137 * 6.30 * (mx4 + s44**2)))
        den_res = 4.0 * E4_avg * T_a
        arg_res = (mx_eV**2) / (den_res if den_res > 1e-40 else 1e-40)
        if arg_res < 50.0:
            R44_base += r22_scale * (gx**2 * mx_eV**2 * T_a / (24.0 * np.pi * E4_avg**2)) * np.log1p(np.exp(-arg_res))
        s4a = (E4_avg + p_a_avg) ** 2
        R4a_base = r22_scale * (gx**4 * (E4_avg * p_a_avg) * (Tnu**3) / (3.15137 * 6.30 * (mx4 + s4a**2)))
        den_res4a = 4.0 * p_a_avg * T_a
        arg_res_4a = (mx_eV**2) / (den_res4a if den_res4a > 1e-40 else 1e-40)
        if arg_res_4a < 50.0:
            R4a_base += r22_scale * (gx**2 * mx_eV**2 * T_a / (24.0 * np.pi * p_a_avg**2)) * np.log1p(np.exp(-arg_res_4a))
        R_44_4a_H = (c2th**3 * s2th_tot) * R44_base / H_eV
        R_44_aa_H = (c2th**2 * (s2th_tot**2)) * R44_base / H_eV
        R_4a_aa_H = (c2th * (s2th_tot**3)) * R4a_base / H_eV
        Y_a = 3.0 * (t_a**3)
        rate_H += R_44_4a_H * Y_4 + 2.0 * R_44_aa_H * (Y_4 + Y_4_eq) + R_4a_aa_H * (Y_a / 3.0)

    rate_H_cap = (rate_H * 1e4) / (rate_H + 1e4)
    dY_du = -rate_H_cap * (Y_4 - Y_4_eq)
    return dN_du, dY_du

def compute_4to3_reheating_boltzmann(m4_eV, mx_eV, gx, s2th_tot, N_pre, r22_scale=1.0, include_2to2=True, Y4_init_override=None):
    """Solve the exact coupled non-equilibrium (N_tot, Y_4) Boltzmann equations from z = 2e6 to z = 1100
    for 3 massless active neutrinos + 1 massive nu_4 undergoing 2<->2 annihilation
    (nu_4 nu_4 <-> nu_4 nu_par, nu_par nu_par; nu_4 nu_par <-> nu_par nu_par) and Majorana 3-body
    decay/inverse-decay (nu_4 <-> 3 nu_par, with time dilation), enforcing exact covariant energy
    conservation dN_tot/d(ln a) = Y_4*(e4_hat - 3*p4_hat). Also returns the exact entropy-conserving
    4->3 equilibrium floor at z_rec = 1100 and the sound-horizon-matched equivalent constant dNeff(r_s)."""
    c2th = max(0.0, 1.0 - s2th_tot)
    Gamma_dec3_0 = (gx**4 * c2th * (s2th_tot**3) * (m4_eV**5)) / (384.0 * np.pi**3 * (mx_eV**4))

    # Exact entropy-conserving equilibrium 4->3 floor at z_rec = 1100
    S_targ_eq = 4.0 * ((N_pre / 4.0) ** 0.75) * _IS_0_FD
    Tnu_rec = _T_NU0_EV_BG * 1101.0
    t_eq_rec = brentq(lambda t: (3.0 * _IS_0_FD + _fd_moments_interp(m4_eV / (t * Tnu_rec))[3]) * (t**3) - S_targ_eq, 0.5, 1.5)
    _, i3_eq_rec, _, _ = _fd_moments_interp(m4_eV / (t_eq_rec * Tnu_rec))
    dNeff_4to3_eq_zrec = float((3.0 + i3_eq_rec / _I3_0_FD) * (t_eq_rec**4) - _N_EFF_SM_BG)

    def rhs(u, state):
        dN_du, dY_du = _reheat_rhs_jit(
            u, state[0], state[1], m4_eV, mx_eV, gx, s2th_tot, c2th, Gamma_dec3_0,
            r22_scale, include_2to2, _XM_FD_TAB, _I2_FD_TAB, _I3_FD_TAB, _IP_FD_TAB, _IS_FD_TAB
        )
        return [dN_du, dY_du]

    u_init = np.log(1.0 / 2e6)
    u_end = np.log(1.0 / 1101.0)
    t_init = (N_pre / 4.0) ** 0.25
    Y4_init = (t_init**3) if Y4_init_override is None else float(Y4_init_override)
    sol = solve_ivp(rhs, (u_init, u_end), [N_pre, Y4_init], method="Radau", rtol=1e-7, atol=1e-10, max_step=0.05)
    if not sol.success:
        raise RuntimeError(f"4->3 reheating Boltzmann ODE failed: {sol.message}")

    N_fine = np.where(_U_RS_GRID < u_init, N_pre, np.interp(_U_RS_GRID, sol.t, sol.y[0]))
    rs_rec = _rs_from_N_array(N_fine)
    # _RS_CONST_TAB is strictly decreasing in dN, so invert on reversed arrays
    dNeff_eq_rs = float(np.interp(rs_rec, _RS_CONST_TAB[::-1], _DN_RS_TAB[::-1]))
    N_eq = float(np.interp(np.log(1.0 / 3401.0), sol.t, sol.y[0]))
    N_rec = float(sol.y[0, -1])
    Y4_rec = float(sol.y[1, -1])
    return {
        "dNeff_4to3_eq_zrec": dNeff_4to3_eq_zrec,
        "dNeff_reheat_zeq": float(N_eq - _N_EFF_SM_BG),
        "dNeff_reheat_zrec": float(N_rec - _N_EFF_SM_BG),
        "Y4_zrec": Y4_rec,
        "delta_rs_reheat_pct": float(100.0 * (rs_rec / _RS_SM_REC - 1.0)),
        "dNeff_reheat_eq_rs": dNeff_eq_rs,
    }

def classify_vector_point(mx_MeV, gx, m4_eV, s2th_tot, dnb, rs_n_cal, rs_e_cal, act_N_ratio=0.75):
    """Classify a massive-vector (M_X, g_X) point into four mutually exclusive physical regimes:
      - Regime_I_BBN: Delta N_eff^BBN > 0.1374 (ACT DR6 + BBN).
      - Regime_II_free_streaming: BBN-ok AND Gamma_s < H at z_eq=3400, z_NR, and z_rec=1100
        (free-streaming sum m_nu limits directly apply; active NO floor rescaled by act_N_ratio).
      - Regime_IIIa_collisional_activeFS: BBN-ok, Gamma_s >= H at z_eq or z_NR, and Gamma_dec3 < H(z_rec)
        (free-streaming sum m_nu NOT used; evaluated via Song+ 1805.08218 / Forastieri+ 1704.00626 collisional
         Boltzmann G_X bounds, active-sterile free-streaming loss Gamma_a4/H at l~1000, and f_c >= 0.25 > 0.12).
      - Regime_IIIb_decaying_activeFS: BBN-ok, collisional, AND 3-body decay nu_4 -> 3 nu_a completes before
        recombination (Gamma_dec3_Maj >= H(z_rec)); ACT DR6's 3-family MI_nu bound (G_eff < 7.9e-3 MeV^-2)
        is NOT applied inside the 1-family SI_nu window (peak at log10 G_eff = -1.33^{+0.21}_{-0.14},
        +3sigma edge 0.200 MeV^-2). Instead, points are excluded ONLY by limits that apply to them:
        (a) ultra-strong active-active G_eff^(aa) > 0.200 MeV^-2 (>3sigma above 1-family SI_nu peak) with
            Gamma_aa(z=15k)/H > 1 and Gamma_aa(z_eq)/H > 1; OR
        (b) exact non-equilibrium Boltzmann 4->3 annihilation/decay reheating exceeding ACT DR6's
            BBN-independent CMB limit Delta N_eff^CMB < 0.1794 (P-ACT-LB-He, arXiv:2503.14454 Eq. 47)
            in BOTH recombination Delta N_eff(z_rec) AND sound-horizon-matched equivalent constant
            Delta N_eff^eq(r_s) (conservatively omitting dynamical X-boson reheating).
    """
    mx_eV = mx_MeV * 1e6
    z_NR = m4_eV / (3.15137 * ((4.0 / 11.0) ** (1.0 / 3.0)) * T_GAM0_EV)
    GX_over_GF = ((np.sqrt(2.0) / 8.0) * (gx**2) / (mx_eV**2)) / G_F_EV2
    r_NR = Gamma_s_vector_eV(z_NR, mx_eV, gx, rs_n_cal) / H_of_z_eV(z_NR)
    r_eq = Gamma_s_vector_eV(3400.0, mx_eV, gx, rs_n_cal) / H_of_z_eV(3400.0)
    r_rec = Gamma_s_vector_eV(1100.0, mx_eV, gx, rs_n_cal) / H_of_z_eV(1100.0)
    r_15k_s = Gamma_s_vector_eV(15000.0, mx_eV, gx, rs_n_cal) / H_of_z_eV(15000.0)
    r_15k_a4 = s2th_tot * r_15k_s
    r_15k_aa = (s2th_tot**4) * r_15k_s
    r_eq_a4_el = (s2th_tot**2) * r_eq
    r_eq_aa = (s2th_tot**4) * r_eq
    Geff_a4_MeV2 = (gx**2 * np.sqrt(s2th_tot)) / (mx_MeV**2)
    Geff_aa_MeV2 = (gx**2 * (s2th_tot**2)) / (mx_MeV**2)
    c2_tot = max(0.0, 1.0 - s2th_tot)
    Gamma_dec3_Maj_eV = (gx**4 * c2_tot * (s2th_tot**3) * (m4_eV**5)) / (384.0 * np.pi**3 * (mx_eV**4))
    Gamma_dec3_over_H_rec = Gamma_dec3_Maj_eV / H_of_z_eV(1100.0)
    z_dec = None
    if Gamma_dec3_over_H_rec >= 1.0:
        zs_d = np.geomspace(1100.0, 1e8, 400)
        Hs_d = np.array([H_of_z_eV(z) for z in zs_d])
        z_dec = float(zs_d[int(np.argmin(np.abs(Hs_d - Gamma_dec3_Maj_eV)))])
    f_c_sterile = rs_e_cal / 3.044

    if dnb > BOUNDS_2025_2026["ACT_DR6_BBN_dNeff_95"]:
        regime = "Regime_I_BBN"
    elif r_NR < 1.0 and r_eq < 1.0 and r_rec < 1.0:
        regime = "Regime_II_free_streaming"
    elif Gamma_dec3_over_H_rec >= 1.0:
        regime = "Regime_IIIb_decaying_activeFS"
    else:
        regime = "Regime_IIIa_collisional_activeFS"

    reheat_res = {
        "dNeff_4to3_eq_zrec": 0.0, "dNeff_reheat_zeq": 0.0, "dNeff_reheat_zrec": 0.0,
        "Y4_zrec": 0.0, "delta_rs_reheat_pct": 0.0, "dNeff_reheat_eq_rs": 0.0,
    }
    in_IIIb_1f_win = False
    excl_IIIb_ultra_aa = False
    excl_IIIb_reheat = False
    excl_IIIb_comb = False
    if regime == "Regime_IIIb_decaying_activeFS":
        N_pre_pt = _N_EFF_SM_BG + max(0.0, float(dnb))
        reheat_res = compute_4to3_reheating_boltzmann(m4_eV, mx_eV, gx, s2th_tot, N_pre_pt, r22_scale=1.0, include_2to2=True)
        in_IIIb_1f_win = bool(Geff_aa_MeV2 <= BOUNDS_2025_2026["ACT_DR6_Geff_1f_SI_3sig_MeV2"])
        excl_IIIb_ultra_aa = bool(
            Geff_aa_MeV2 > BOUNDS_2025_2026["ACT_DR6_Geff_1f_SI_3sig_MeV2"]
            and r_15k_aa > 1.0
            and r_eq_aa > 1.0
        )
        excl_IIIb_reheat = bool(
            reheat_res["dNeff_reheat_zrec"] > BOUNDS_2025_2026["ACT_DR6_CMB_He_dNeff_95"]
            and reheat_res["dNeff_reheat_eq_rs"] > BOUNDS_2025_2026["ACT_DR6_CMB_He_dNeff_95"]
        )
        excl_IIIb_comb = bool(excl_IIIb_ultra_aa or excl_IIIb_reheat)

    ms_e = m4_eV * rs_n_cal
    ms_tot = act_N_ratio * BOUNDS_2025_2026["NO_active_sum_mnu_min"] + ms_e
    return {
        "M_X_MeV": float(mx_MeV), "g_X": float(gx),
        "dNeff_BBN": float(dnb), "rs_N": float(rs_n_cal), "rs_E": float(rs_e_cal),
        "act_N_ratio": float(act_N_ratio),
        "ms_eff_eV": float(ms_e), "sum_mnu_tot_eV": float(ms_tot),
        "GX_over_GF": float(GX_over_GF),
        "z_NR": float(z_NR),
        "Gamma_s_over_H_zNR": float(r_NR),
        "Gamma_s_over_H_zeq": float(r_eq),
        "Gamma_s_over_H_zrec": float(r_rec),
        "Gamma_s_over_H_z15k": float(r_15k_s),
        "Gamma_a4_over_H_z15k": float(r_15k_a4),
        "Gamma_aa_over_H_z15k": float(r_15k_aa),
        "Gamma_a4_el_over_H_zeq": float(r_eq_a4_el),
        "Gamma_aa_over_H_zeq": float(r_eq_aa),
        "Geff_a4_MeV2": float(Geff_a4_MeV2),
        "Geff_aa_MeV2": float(Geff_aa_MeV2),
        "Gamma_dec3_Maj_over_H_zrec": float(Gamma_dec3_over_H_rec),
        "z_dec3": z_dec,
        "dNeff_4to3_eq_zrec": reheat_res["dNeff_4to3_eq_zrec"],
        "dNeff_reheat_zeq": reheat_res["dNeff_reheat_zeq"],
        "dNeff_reheat_zrec": reheat_res["dNeff_reheat_zrec"],
        "Y4_zrec": reheat_res["Y4_zrec"],
        "delta_rs_reheat_pct": reheat_res["delta_rs_reheat_pct"],
        "dNeff_reheat_eq_rs": reheat_res["dNeff_reheat_eq_rs"],
        "in_IIIb_1f_SInu_window": in_IIIb_1f_win,
        "excluded_IIIb_ultra_aa": excl_IIIb_ultra_aa,
        "excluded_IIIb_reheat_CMB": excl_IIIb_reheat,
        "excluded_IIIb_combined": excl_IIIb_comb,
        "f_c_sterile_rel": float(f_c_sterile),
        "regime": regime,
        "in_IIIa_transition_band_GX_lt_2e10": bool(regime == "Regime_IIIa_collisional_activeFS" and GX_over_GF < BOUNDS_2025_2026["Forastieri17_GX_over_GF_BAO_95"]),
    }

def audit_active_mass_eigenstate_projections():
    """Verify across all CP phases that U_{si} (i=1,2,3) couples at least TWO active mass eigenstates
    substantially to X_mu for every SBL appearance benchmark (since Gamma_aa << omega_21 ~ 1e-5 eV everywhere)."""
    s12 = np.sqrt(NUFIT_S12_SQ); c12 = np.sqrt(1.0 - NUFIT_S12_SQ)
    s13 = np.sqrt(NUFIT_S13_SQ); c13 = np.sqrt(1.0 - NUFIT_S13_SQ)
    s23 = np.sqrt(NUFIT_S23_SQ); c23 = np.sqrt(1.0 - NUFIT_S23_SQ)
    out = {}
    for bkey in ["MiniBooNE20_bf", "MB_uB22_low_bf", "Woodward26_SBI_bf", "Dentler18_app_bf", "LSND_bf", "LSND_upper_10eV2"]:
        bm = SBL_BENCHMARKS[bkey]
        ue4sq, umu4sq = bm["Ue4_sq"], bm["Umu4_sq"]
        s14 = np.sqrt(ue4sq); c14 = np.sqrt(1.0 - ue4sq)
        s24 = np.sqrt(umu4sq / (1.0 - ue4sq))
        min_2nd = 1.0
        min_1st = 1.0
        f_ranges = [[1.0, 0.0], [1.0, 0.0], [1.0, 0.0]]
        for dcp in np.linspace(0.0, 2.0 * np.pi, 36, endpoint=False):
            U = np.array([
                [c12 * c13, s12 * c13, s13 * np.exp(-1j * dcp)],
                [-s12 * c23 - c12 * s23 * s13 * np.exp(1j * dcp), c12 * c23 - s12 * s23 * s13 * np.exp(1j * dcp), s23 * c13],
                [s12 * s23 - c12 * c23 * s13 * np.exp(1j * dcp), -c12 * s23 - s12 * c23 * s13 * np.exp(1j * dcp), c23 * c13],
            ])
            for phi in np.linspace(0.0, 2.0 * np.pi, 36, endpoint=False):
                Us = -(s14 * U[0, :] + c14 * s24 * np.exp(1j * phi) * U[1, :])
                fs = np.abs(Us)**2 / np.sum(np.abs(Us)**2)
                for k in range(3):
                    f_ranges[k][0] = min(f_ranges[k][0], float(fs[k]))
                    f_ranges[k][1] = max(f_ranges[k][1], float(fs[k]))
                fs_s = np.sort(fs)
                min_1st = min(min_1st, float(fs_s[2]))
                min_2nd = min(min_2nd, float(fs_s[1]))
        out[bkey] = {
            "f1_range": f_ranges[0], "f2_range": f_ranges[1], "f3_range": f_ranges[2],
            "min_largest_f": min_1st, "min_second_largest_f": min_2nd,
        }
    return out

# ==============================================================================
# 5. EXACT UN-AVERAGED 4-COMPONENT BLOCH ODE VERIFICATION
# ==============================================================================
def verify_full_bloch_regimes():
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
        G_conv = 0.5 * (D * Vx * Vx) / (Vz * Vz + 2.0 * Vx * Vx + D * D)
        rs_rate = float(0.5 * (1.0 - np.exp(-2.0 * G_conv * t_end)))
        M = np.array([[-D, -Vz, 0.0], [Vz, -D, -Vx], [0.0, Vx, 0.0]])
        eigs = np.linalg.eigvals(M)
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
def _slow_eig_mass_basis_exact(om_v, ve_v, v4_v, de_v, d4_v, s2t_v):
    """Exact cancellation-free smallest real decay rate (2*Gamma_prod) of the 3x3
    mass-basis Bloch matrix M = V x . - De*(I - ne ne^T) - D4*diag(1,1,0)."""
    c2_v = np.sqrt(max(0.0, 1.0 - s2t_v))
    ov = om_v + v4_v
    a0 = s2t_v * (d4_v * d4_v * de_v + d4_v * de_v * de_v + d4_v * ve_v * ve_v + de_v * ov * ov)
    a1 = (d4_v + de_v) ** 2 + d4_v * de_v * s2t_v + ve_v * ve_v + ov * ov - 2.0 * ve_v * c2_v * ov
    a2 = 2.0 * (d4_v + de_v)
    if a0 <= 0.0 or a1 <= 0.0:
        return 0.0
    gam = a0 / a1
    for _ in range(2):
        fg = ((-gam + a2) * gam - a1) * gam + a0
        dfg = (-3.0 * gam + 2.0 * a2) * gam - a1
        if abs(dfg) > 1e-300:
            gam = max(0.0, gam - fg / dfg)
    return float(gam)

def integrate_mass_basis_bbn(dm2_eV2, s2t_e, s2t_mu, gp):
    """Integrate exact mass-basis nu_4 thermalization (nu_e + nu_mu channels) from T = 50 MeV to 0.5 MeV."""
    dm2_b = dm2_eV2 * 1e-12
    def mrhs(lnx, Y):
        r4 = max(0.0, Y[0]); rp = max(0.0, Y[1])
        x = np.exp(lnx); Tnu = 1.0 / x
        zg, re_h = _eval_bg_jit(lnx, _Z_TAB, _RHO_E_TAB, _LNX_MIN, _LNX_STEP, _LNX_N)
        rho_tot = (np.pi**2 / 15.0) * (zg**4) + re_h + RHO_1NU_HAT * (3.0 + r4 + rp)
        Hv = np.sqrt((8.0 * np.pi / 3.0) * rho_tot) * (Tnu**2) / MPL_UNRED
        pv = 3.15137 * Tnu
        omv = dm2_b / (2.0 * pv)
        Vev = -(8.0 * np.sqrt(2.0) * G_F * pv / 3.0) * (re_h * Tnu**4 / M_W**2 + RHO_1NU_HAT * Tnu**4 / M_Z**2)
        Vmv = -(8.0 * np.sqrt(2.0) * G_F * pv / 3.0) * (RHO_1NU_HAT * Tnu**4 / M_Z**2)
        f_ee = re_h / ((7.0 * np.pi**2 / 60.0) * (zg**4)) if zg > 0 else 0.0
        Dev = 0.5 * (0.30 + 0.97 * f_ee * zg**4) * (G_F**2) * pv * (Tnu**4)
        Dmv = 0.5 * (0.30 + 0.62 * f_ee * zg**4) * (G_F**2) * pv * (Tnu**4)
        Ts2 = (r4 / np.sqrt(r4 + 1e-12)) * (Tnu**2)
        Tph2 = ((7.0 / 4.0) * rp / np.sqrt((7.0 / 4.0) * rp + 1e-12)) * (Tnu**2)
        V4v = (gp**2 / (48.0 * pv)) * (Ts2 + 2.0 * Tph2)
        D4v = 0.5 * (gp**4 / (16.0 * np.pi)) * ((Ts2 + 2.0 * Tph2) / pv)
        G_prod = 0.5 * _slow_eig_mass_basis_exact(omv, Vev, V4v, Dev, D4v, s2t_e)
        if s2t_mu > 0.0:
            G_prod += 0.5 * _slow_eig_mass_basis_exact(omv, Vmv, V4v, Dmv, D4v, s2t_mu)
        G_ann = (gp**4 / (32.0 * np.pi)) * np.sqrt(Ts2 + Tph2)
        cap_a = 1e2 * Hv
        Q_4p = ((G_ann * cap_a) / (G_ann + cap_a)) * ((4.0 / 7.0) * r4 - rp)
        return [(G_prod * (1.0 - r4) - Q_4p) / Hv, Q_4p / Hv]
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
    return r4_bbn, rp_bbn

def verify_strict_mass_basis_liouvillian():
    T = 10.0; p = 3.15137 * T
    bm_lsnd = SBL_BENCHMARKS["LSND_bf"]
    om = (bm_lsnd["dm2_eV2"] * 1e-12) / (2.0 * p)
    Ve = -(8.0 * np.sqrt(2.0) * G_F * p / 3.0) * ((7.0 * np.pi**2 / 60.0) * T**4 / M_W**2 + RHO_1NU_HAT * T**4 / M_Z**2)
    Ge = 1.27 * (G_F**2) * p * (T**4)
    De = 0.5 * Ge
    H_10 = np.sqrt((8.0 * np.pi / 3.0) * (10.75 * np.pi**2 / 30.0)) * (T**2) / MPL_UNRED
    s2t = bm_lsnd["sin2_2th_e4"]
    s2 = np.sqrt(s2t); c2 = np.sqrt(1.0 - s2t)
    ne = np.array([s2, 0.0, c2])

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

    bbn_checks = []
    for bkey in ["MiniBooNE20_bf", "MB_uB22_low_bf", "Woodward26_SBI_bf", "Dentler18_app_bf", "LSND_bf", "LSND_upper_10eV2", "Sharma26_LSND_hi"]:
        bm = SBL_BENCHMARKS[bkey]
        for gp in [0.0, 1e-5, 1e-3, 1e-1]:
            r4_bbn, rp_bbn = integrate_mass_basis_bbn(bm["dm2_eV2"], bm["sin2_2th_e4"], bm["sin2_2th_mu4"], gp)
            bbn_checks.append({
                "benchmark": bkey, "g_phi": gp, "r4_BBN": r4_bbn, "rphi_BBN": rp_bbn,
                "dNeff_BBN_mass_basis": float(r4_bbn + rp_bbn),
            })
    y24, wE24, _, _ = make_momentum_grid(Ny=24, y_max=16.0)
    nm24 = len(y24)
    dm2_l = bm_lsnd["dm2_eV2"] * 1e-12
    s2e_l, s2m_l = bm_lsnd["sin2_2th_e4"], bm_lsnd["sin2_2th_mu4"]
    ny24_checks = []
    for gp in [0.0, 1e-5, 1e-3, 1e-1]:
        def mrhs_ny(lnx, Y):
            r4 = np.maximum(0.0, Y[:nm24]); rp = max(0.0, Y[nm24])
            r4_bar = float(np.dot(wE24, r4))
            x = np.exp(lnx); Tnu = 1.0 / x
            zg, re_h = _eval_bg_jit(lnx, _Z_TAB, _RHO_E_TAB, _LNX_MIN, _LNX_STEP, _LNX_N)
            rho_tot = (np.pi**2 / 15.0) * (zg**4) + re_h + RHO_1NU_HAT * (3.0 + r4_bar + rp)
            Hv = np.sqrt((8.0 * np.pi / 3.0) * rho_tot) * (Tnu**2) / MPL_UNRED
            f_ee = re_h / ((7.0 * np.pi**2 / 60.0) * (zg**4)) if zg > 0 else 0.0
            Ts2 = (r4_bar / np.sqrt(r4_bar + 1e-12)) * (Tnu**2)
            Tph2 = ((7.0 / 4.0) * rp / np.sqrt((7.0 / 4.0) * rp + 1e-12)) * (Tnu**2)
            G_ann = (gp**4 / (32.0 * np.pi)) * np.sqrt(Ts2 + Tph2)
            cap_a = 1e2 * Hv
            Q_4p = ((G_ann * cap_a) / (G_ann + cap_a)) * ((4.0 / 7.0) * r4_bar - rp)
            out = np.empty(nm24 + 1)
            for i in range(nm24):
                pv = y24[i] * Tnu; omv = dm2_l / (2.0 * pv)
                Vev = -(8.0 * np.sqrt(2.0) * G_F * pv / 3.0) * (re_h * Tnu**4 / M_W**2 + RHO_1NU_HAT * Tnu**4 / M_Z**2)
                Vmv = -(8.0 * np.sqrt(2.0) * G_F * pv / 3.0) * (RHO_1NU_HAT * Tnu**4 / M_Z**2)
                Dev = 0.5 * (0.30 + 0.97 * f_ee * zg**4) * (G_F**2) * pv * (Tnu**4)
                Dmv = 0.5 * (0.30 + 0.62 * f_ee * zg**4) * (G_F**2) * pv * (Tnu**4)
                V4v = (gp**2 / (48.0 * pv)) * (Ts2 + 2.0 * Tph2)
                D4v = 0.5 * (gp**4 / (16.0 * np.pi)) * ((Ts2 + 2.0 * Tph2) / pv)
                Gp = 0.5 * _slow_eig_mass_basis_exact(omv, Vev, V4v, Dev, D4v, s2e_l) \
                   + 0.5 * _slow_eig_mass_basis_exact(omv, Vmv, V4v, Dmv, D4v, s2m_l)
                loss_i = Q_4p * (r4[i] / (r4_bar + 1e-30)) if r4_bar > 1e-15 else 0.0
                out[i] = (Gp * (1.0 - r4[i]) - loss_i) / Hv
            out[nm24] = Q_4p / Hv
            return out
        def _ev24(lnx, Y): return float(np.dot(wE24, Y[:nm24])) - 1e-3
        _ev24.terminal = True; _ev24.direction = 1
        s1 = solve_ivp(mrhs_ny, [np.log(0.02), np.log(2.0)], np.zeros(nm24 + 1), method="RK45", rtol=1e-6, atol=1e-11, events=_ev24)
        if s1.t[-1] < np.log(2.0) - 1e-12:
            s2 = solve_ivp(mrhs_ny, [s1.t[-1], np.log(2.0)], s1.y[:, -1], method="Radau", rtol=1e-6, atol=1e-9)
            r4_n = float(np.dot(wE24, s2.y[:nm24, -1])); rp_n = float(s2.y[nm24, -1])
        else:
            r4_n = float(np.dot(wE24, s1.y[:nm24, -1])); rp_n = float(s1.y[nm24, -1])
        ny24_checks.append({"g_phi": gp, "r4_Ny24": r4_n, "rphi_Ny24": rp_n, "dNeff_BBN_Ny24": float(r4_n + rp_n)})
    return {
        "T10MeV_V4_sweep_LSND": sweep_10MeV,
        "post_decoupling_zero_rate": float(post_dec_eig),
        "bbn_thermalization_table": bbn_checks,
        "LSND_bf_momentum_resolved_Ny24_check": ny24_checks,
    }

# ==============================================================================
# 6. GAUGE-INVARIANT FLAVOR-BASIS PSEUDOSCALAR DECAY & ACTIVE-COUPLING RATES
# ==============================================================================
def gauge_invariant_pseudoscalar_rates(m4_eV, sin2_2th_tot, g_phi):
    Gamma_dec_eV = (g_phi**2 * sin2_2th_tot * m4_eV) / (64.0 * np.pi)
    Gamma_ann_m4_eV = (g_phi**4 * m4_eV) / (16.0 * np.pi)
    ratio_dec_to_ann = Gamma_dec_eV / max(Gamma_ann_m4_eV, 1e-300)

    def H_rad_mat_eV(T_eV):
        g_star_eff = 3.363 * (1.0 + 0.80 / max(T_eV, 1e-6))
        return 1.6601 * np.sqrt(g_star_eff) * (T_eV**2) / MPL_EV

    T_checks = {}
    for T_gamma_eV in [1e4, 1e3, 100.0, 10.0, 1.0, 0.26]:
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
    n_s0_eV3 = 100.0 * 112.0 * (1.97327e-5)**3   # 8.61e-11 eV^3 (100x Milky Way halo overdensity)
    E_nu_eV = 1.5e9                               # 1.5 GeV (highest SBL energy, NuMI)
    m4_eV = 1.0
    V_vec_off_M2m4_g1_eV = (2.0 * 1.0**2 * n_s0_eV3) / (3.0 * E_nu_eV * m4_eV)
    M_X_res_keV = np.sqrt(2.0 * E_nu_eV * m4_eV) * 1e-3
    V_vec_res_peak_eV = (3.0 * np.pi * n_s0_eV3) / (2.0 * E_nu_eV * m4_eV)
    V_vec_res_peak_cons_eV = (3.0 * np.pi * n_s0_eV3) / (E_nu_eV * m4_eV)
    V_vec_sym_1MeV_eV = (8.0 * 1.0**2 * E_nu_eV * (m4_eV * n_s0_eV3)) / (3.0 * (1e6)**4)
    V_ps_g0p1_eV = (0.1**2 * (1.67e-4)**2) / (16.0 * E_nu_eV)
    V_ps_g1_eV = (1.0**2 * (1.67e-4)**2) / (16.0 * E_nu_eV)
    omega_vac_0p20_eV = 0.20 / (2.0 * E_nu_eV)
    omega_vac_0p043_eV = 0.043 / (2.0 * E_nu_eV)
    return {
        "n_s_local_100x_eV3": float(n_s0_eV3),
        "M_X_BW_resonance_keV": float(M_X_res_keV),
        "V_vec_offres_MX2m4_g1_eV": float(V_vec_off_M2m4_g1_eV),
        "V_vec_BW_peak_eV": float(V_vec_res_peak_eV),
        "V_vec_BW_peak_cons_eV": float(V_vec_res_peak_cons_eV),
        "V_vec_sym_MX1MeV_g1_eV": float(V_vec_sym_1MeV_eV),
        "V_ps_g0p1_eV": float(V_ps_g0p1_eV),
        "V_ps_g1_eV": float(V_ps_g1_eV),
        "omega_vac_dm2_0p20_NuMI_1p5GeV_eV": float(omega_vac_0p20_eV),
        "omega_vac_dm2_0p043_NuMI_1p5GeV_eV": float(omega_vac_0p043_eV),
        "ratio_Vvec_offres_over_omega_0p20": float(V_vec_off_M2m4_g1_eV / omega_vac_0p20_eV),
        "ratio_Vvec_BW_peak_over_omega_0p20": float(V_vec_res_peak_eV / omega_vac_0p20_eV),
        "ratio_Vvec_BW_peak_cons_over_omega_0p20": float(V_vec_res_peak_cons_eV / omega_vac_0p20_eV),
        "ratio_Vps_g0p1_over_omega_0p20": float(V_ps_g0p1_eV / omega_vac_0p20_eV),
        "ratio_Vps_g1_over_omega_0p20": float(V_ps_g1_eV / omega_vac_0p20_eV),
        "ratio_Vvec_BW_peak_cons_over_omega_0p043": float(V_vec_res_peak_cons_eV / omega_vac_0p043_eV),
        "ratio_Vps_g1_over_omega_0p043": float(V_ps_g1_eV / omega_vac_0p043_eV),
    }

# ==============================================================================
# 8. MAIN PIPELINE
# ==============================================================================
def main():
    t0 = time.time()
    summary = {"bounds_2025_2026": BOUNDS_2025_2026, "sbl_benchmarks": SBL_BENCHMARKS}

    print("=" * 84)
    print("PC-001794 (REVISED): MOMENTUM-RESOLVED 3+1 QKE TEST OF SECRET STERILE INTERACTIONS")
    print("=" * 84)

    # [A] Validations
    print("\n[A] VALIDATION: THERMODYNAMICS, 1-LOOP SELF-ENERGY, SM BASELINE, DODELSON-WIDROW, & FULL BLOCH ODE")
    z_hi, _ = _eval_bg_jit(np.log(0.01), _Z_TAB, _RHO_E_TAB, _LNX_MIN, _LNX_STEP, _LNX_N)
    z_lo, _ = _eval_bg_jit(np.log(100.0), _Z_TAB, _RHO_E_TAB, _LNX_MIN, _LNX_STEP, _LNX_N)
    print(f"  Entropy conservation: z_gamma(100 MeV)={z_hi:.6f}, z_gamma(0.01 MeV)={z_lo:.6f} (exact={(11/4)**(1/3):.6f})")
    v1_rows = verify_1loop_vector_limits()
    print(f"  1-loop vector V_s (T=1 MeV, p=3.15 MeV): M_X=1e-4 -> {v1_rows[0]['V_fermion_num']:+.5e} (Weldon {v1_rows[0]['V_hi_fermion_exact']:+.5e}); M_X=1e4 -> {v1_rows[-1]['V_fermion_num']:+.5e} (NR {v1_rows[-1]['V_lo_exact']:+.5e})")

    sm3_bbn, sm3_end, _ = solve_qke_3p1(1.2, 0.0, 0.0, model="vector", g_int=0.0, active_flavors=3, x_end=1e5)
    sm1_bbn, sm1_end, _ = solve_qke_3p1(1.2, 0.0, 0.0, model="vector", g_int=0.0, active_flavors=1, x_end=1e5)
    FAC_SM3 = 3.044 / sm3_end["N_act_E"]
    FAC_SM1 = 3.044 / sm1_end["N_act_E"]
    print(f"  SM theta=0 baseline: 3+1 N_tot(BBN)={sm3_bbn['N_tot_raw']:.5f}, N_tot(end)={sm3_end['N_tot_raw']:.5f} (cal={FAC_SM3:.5f}) | 1+1 N_tot(BBN)={sm1_bbn['N_tot_raw']:.5f}, N_tot(end)={sm1_end['N_tot_raw']:.5f}")

    dw_rows = []
    for dm2_t, s2t_t in [(1.2, 0.1065), (0.3, 0.08), (1.0, 1e-3), (1.0, 1e-4), (0.1, 1e-3)]:
        b1, e1, _ = solve_qke_3p1(dm2_t, s2t_t, 0.0, model="vector", g_int=0.0, active_flavors=1, x_end=1e4)
        dneff_sub = e1["N_tot_raw"] - sm1_end["N_tot_raw"]
        dw_rows.append({"dm2_eV2": dm2_t, "sin2_2th": s2t_t, "dNeff_sub": dneff_sub, "rs_E": e1["rs_E"]})
        print(f"  Dodelson-Widrow (g=0) dm2={dm2_t:4.1f}, sin2_2th={s2t_t:7.1e}: Delta N_eff={dneff_sub:.5f}, rs_E={e1['rs_E']:.5f}")

    bloch_checks = verify_full_bloch_regimes()
    for bc in bloch_checks:
        print(f"  Full 4-comp Bloch [{bc['regime']:28s}]: 2*Gamma_conv={bc['two_Gamma_conv']:.6f} vs exact_eig={bc['exact_Bloch_slow_eig']:.6f} (err={bc['eig_rel_err']:.2e}) | rs_Bloch={bc['rs_full_bloch']:.5f} vs rs_Rate={bc['rs_rate_eq']:.5f}")

    bm_lsnd = SBL_BENCHMARKS["LSND_bf"]
    ec_checks = {}
    for ec_name, mod_e, g_e, mx_e, xe_e in [
        ("Vec_MX1MeV_g0p1", "vector", 0.1, 1.0, 1e5),
        ("PS_g1e-4", "pseudoscalar", 1e-4, 10.0, 5e5),
    ]:
        _, _, sol_ec = solve_qke_3p1(bm_lsnd["dm2_eV2"], bm_lsnd["sin2_2th_e4"], bm_lsnd["sin2_2th_mu4"], model=mod_e, g_int=g_e, M_X_MeV=mx_e, active_flavors=3, Ny=24, x_end=xe_e)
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
        print(f"  Post-decoupling energy conservation [{ec_name}]: N_tot(x=10)={n_x10:.7f} -> N_tot(x=30)={n_x30:.7f} -> N_tot(end)={n_end:.7f} (x30->end={rel_leak_30:.2e})")

    summary["validation"] = {
        "z_gamma_100MeV": float(z_hi), "z_gamma_0p01MeV": float(z_lo),
        "one_loop_limits": v1_rows, "sm_baseline_3p1": sm3_end, "sm_baseline_1p1": sm1_end,
        "dodelson_widrow": dw_rows, "full_bloch_checks": bloch_checks,
        "post_decoupling_energy_conservation": ec_checks,
    }

    # [B] MODEL FAMILY I: MASSIVE-VECTOR (U(1)_s) 2D SCAN WITH EXPLICIT 4-REGIME CLASSIFICATION
    print("\n[B] MODEL FAMILY I: MASSIVE-VECTOR (U(1)_s) FULL-PROP VS CONTACT & 4-REGIME 2D (M_X, g_X) ANALYSIS")
    vec_comp = []
    for M_X in [1e-5, 1e-4, 1e-3, 1e-2, 0.1, 1.0, 3.0, 9.3, 30.0, 100.0, 300.0, 1000.0]:
        b_fp, e_fp, _ = solve_qke_3p1(bm_lsnd["dm2_eV2"], bm_lsnd["sin2_2th_e4"], bm_lsnd["sin2_2th_mu4"], model="vector", g_int=0.1, M_X_MeV=M_X, active_flavors=3, x_end=1e5, contact_only=False)
        dnb_fp = b_fp["N_tot_raw"] - sm3_bbn["N_tot_raw"]
        rs_n_fp = e_fp["rs_N"] * FAC_SM3
        rs_e_fp = e_fp["rs_E"] * FAC_SM3
        cls_fp = classify_vector_point(M_X, 0.1, bm_lsnd["m4_eV"], bm_lsnd["sin2_th_tot"], dnb_fp, rs_n_fp, rs_e_fp, e_fp["N_act_N"] / sm3_end["N_act_N"])
        if M_X >= 0.1:
            b_ct, e_ct, _ = solve_qke_3p1(bm_lsnd["dm2_eV2"], bm_lsnd["sin2_2th_e4"], bm_lsnd["sin2_2th_mu4"], model="vector", g_int=0.1, M_X_MeV=M_X, active_flavors=3, x_end=1e5, contact_only=True)
            dnb_ct = b_ct["N_tot_raw"] - sm3_bbn["N_tot_raw"]
            rs_n_ct = e_ct["rs_N"] * FAC_SM3
            ms_ct = bm_lsnd["m4_eV"] * rs_n_ct
            ct_str = f"Contact BBN={dnb_ct:+.4f}, ms={ms_ct:.3f}"
        else:
            dnb_ct, rs_n_ct, ms_ct = None, None, None
            ct_str = "Contact: invalid"
        cls_fp["dNeff_BBN_contact"] = float(dnb_ct) if dnb_ct is not None else None
        cls_fp["rs_N_contact"] = float(rs_n_ct) if rs_n_ct is not None else None
        cls_fp["ms_eff_contact_eV"] = float(ms_ct) if ms_ct is not None else None
        vec_comp.append(cls_fp)
        print(f"  M_X={M_X:8.1e} MeV (g_X=0.1): BBN={dnb_fp:+.4f}, ms={cls_fp['ms_eff_eV']:.3f}, GX/GF={cls_fp['GX_over_GF']:.2e}, r_eq={cls_fp['Gamma_s_over_H_zeq']:.2e}, r15k_a4={cls_fp['Gamma_a4_over_H_z15k']:.2e}, Geff_aa={cls_fp['Geff_aa_MeV2']:.2e} [{cls_fp['regime']}] | {ct_str}")

    MX_grid = np.geomspace(1e-5, 1e3, 11)   # 10 eV (> 2 m_4 for dm^2 <= 10 eV^2) to 1 GeV
    gX_grid = np.geomspace(1e-6, 1.0, 9)    # 1e-6 to 1.0
    vec_2d_summary = {}
    for bkey in ["MiniBooNE20_bf", "MB_uB22_low_bf", "Woodward26_SBI_bf", "Dentler18_app_bf", "LSND_bf", "LSND_upper_10eV2"]:
        bm = SBL_BENCHMARKS[bkey]
        m4 = bm["m4_eV"]
        valid_MX = [mx for mx in MX_grid if mx > 2.0 * m4 * 1e-6]
        grid_pts = []
        for mx in valid_MX:
            for gx in gX_grid:
                bbn, end, _ = solve_qke_3p1(bm["dm2_eV2"], bm["sin2_2th_e4"], bm["sin2_2th_mu4"], model="vector", g_int=gx, M_X_MeV=mx, active_flavors=3, Ny=16, x_end=1e5)
                dnb = bbn["N_tot_raw"] - sm3_bbn["N_tot_raw"]
                rs_n_cal = end["rs_N"] * FAC_SM3
                rs_e_cal = end["rs_E"] * FAC_SM3
                act_ratio = end["N_act_N"] / sm3_end["N_act_N"]
                rec = classify_vector_point(mx, gx, m4, bm["sin2_th_tot"], dnb, rs_n_cal, rs_e_cal, act_ratio)
                grid_pts.append(rec)

        rI = [p for p in grid_pts if p["regime"] == "Regime_I_BBN"]
        rII = [p for p in grid_pts if p["regime"] == "Regime_II_free_streaming"]
        rIIIa = [p for p in grid_pts if p["regime"] == "Regime_IIIa_collisional_activeFS"]
        rIIIb = [p for p in grid_pts if p["regime"] == "Regime_IIIb_decaying_activeFS"]
        rIIIa_trans = [p for p in rIIIa if p["in_IIIa_transition_band_GX_lt_2e10"]]

        best_fs_pt = min(rII, key=lambda p: p["sum_mnu_tot_eV"]) if rII else None
        if best_fs_pt is not None:
            b1, e1, _ = solve_qke_3p1(bm["dm2_eV2"], bm["sin2_2th_e4"], 0.0, model="vector", g_int=best_fs_pt["g_X"], M_X_MeV=best_fs_pt["M_X_MeV"], active_flavors=1, Ny=24, x_end=1e5)
            ms_1p1_fs = m4 * (e1["rs_N"] * FAC_SM1)
        else:
            ms_1p1_fs = None

        n_pass_fs_lcdm = sum(1 for p in rII if p["sum_mnu_tot_eV"] <= BOUNDS_2025_2026["DESI_DR2_LCDM_sum_mnu_95"])
        n_pass_fs_act  = sum(1 for p in rII if p["sum_mnu_tot_eV"] <= BOUNDS_2025_2026["ACT_DR6_sum_mnu_95"])
        n_pass_fs_w0wa_tot = sum(1 for p in rII if p["sum_mnu_tot_eV"] <= BOUNDS_2025_2026["DESI_DR2_w0wa_sum_mnu_95"])
        n_pass_fs_w0wa_ms  = sum(1 for p in rII if p["ms_eff_eV"] <= BOUNDS_2025_2026["DESI_DR2_w0wa_sum_mnu_95"])
        n_pass_IIIa_song_a4_fc = sum(
            1 for p in rIIIa
            if not (p["GX_over_GF"] > BOUNDS_2025_2026["Song18_GX_over_GF_TTBAO_95"]
                    and p["Gamma_a4_over_H_z15k"] > 1.0
                    and p["f_c_sterile_rel"] > BOUNDS_2025_2026["Sharma26_CMB_fc_95"])
        )
        rIIIb_1f_win = [p for p in rIIIb if p["in_IIIb_1f_SInu_window"]]
        n_pass_IIIb_ultra_aa_only = sum(1 for p in rIIIb if not p["excluded_IIIb_ultra_aa"])
        n_pass_IIIb_reheat_on_1f_window = sum(1 for p in rIIIb_1f_win if not p["excluded_IIIb_reheat_CMB"])
        n_pass_IIIb_applicable = sum(1 for p in rIIIb if not p["excluded_IIIb_combined"])

        vec_2d_summary[bkey] = {
            "m4_eV": float(m4), "sin2_2th_mue": bm["sin2_2th_mue"], "n_grid_pts": len(grid_pts),
            "counts": {
                "Regime_I_BBN": len(rI),
                "Regime_II_free_streaming": len(rII),
                "Regime_IIIa_collisional_activeFS": len(rIIIa),
                "Regime_IIIa_transition_GX_lt_2e10": len(rIIIa_trans),
                "Regime_IIIb_decaying_activeFS": len(rIIIb),
                "Regime_IIIb_in_1f_SInu_window": len(rIIIb_1f_win),
            },
            "Regime_II_free_streaming_summary": {
                "n_pass_tot_LCDM_0p064": n_pass_fs_lcdm,
                "n_pass_tot_ACT_0p089": n_pass_fs_act,
                "n_pass_tot_w0wa_0p160": n_pass_fs_w0wa_tot,
                "n_pass_ms_only_w0wa_0p160": n_pass_fs_w0wa_ms,
                "min_ms_eff_3p1_eV": float(min(p["ms_eff_eV"] for p in rII)) if rII else None,
                "min_sum_mnu_tot_3p1_eV": float(best_fs_pt["sum_mnu_tot_eV"]) if best_fs_pt else None,
                "conservative_1p1_ms_eff_at_best_eV": float(ms_1p1_fs) if ms_1p1_fs is not None else None,
                "best_fs_pt": best_fs_pt,
            },
            "Regime_IIIa_collisional_summary": {
                "n_pass_Song18_a4_fc": n_pass_IIIa_song_a4_fc,
                "min_GX_over_GF": float(min(p["GX_over_GF"] for p in rIIIa)) if rIIIa else None,
                "min_Gamma_s_over_H_z15k": float(min(p["Gamma_s_over_H_z15k"] for p in rIIIa)) if rIIIa else None,
                "min_Gamma_a4_over_H_z15k": float(min(p["Gamma_a4_over_H_z15k"] for p in rIIIa)) if rIIIa else None,
                "min_Geff_a4_MeV2": float(min(p["Geff_a4_MeV2"] for p in rIIIa)) if rIIIa else None,
                "min_f_c_sterile_rel": float(min(p["f_c_sterile_rel"] for p in rIIIa)) if rIIIa else None,
                "transition_band_pts": rIIIa_trans,
            },
            "Regime_IIIb_decaying_summary": {
                "n_in_1f_SInu_window_Geff_le_0p20": len(rIIIb_1f_win),
                "n_pass_ultra_aa_only": n_pass_IIIb_ultra_aa_only,
                "n_pass_reheat_on_1f_window": n_pass_IIIb_reheat_on_1f_window,
                "n_pass_applicable_combined": n_pass_IIIb_applicable,
                "min_GX_over_GF": float(min(p["GX_over_GF"] for p in rIIIb)) if rIIIb else None,
                "min_Gamma_dec3_over_H_zrec": float(min(p["Gamma_dec3_Maj_over_H_zrec"] for p in rIIIb)) if rIIIb else None,
                "min_Geff_aa_MeV2": float(min(p["Geff_aa_MeV2"] for p in rIIIb)) if rIIIb else None,
                "min_Gamma_aa_over_H_z15k": float(min(p["Gamma_aa_over_H_z15k"] for p in rIIIb)) if rIIIb else None,
                "min_Gamma_aa_over_H_zeq": float(min(p["Gamma_aa_over_H_zeq"] for p in rIIIb)) if rIIIb else None,
                "min_dNeff_reheat_zrec": float(min(p["dNeff_reheat_zrec"] for p in rIIIb)) if rIIIb else None,
                "max_dNeff_reheat_zrec": float(max(p["dNeff_reheat_zrec"] for p in rIIIb)) if rIIIb else None,
                "min_dNeff_reheat_eq_rs": float(min(p["dNeff_reheat_eq_rs"] for p in rIIIb)) if rIIIb else None,
                "max_dNeff_reheat_eq_rs": float(max(p["dNeff_reheat_eq_rs"] for p in rIIIb)) if rIIIb else None,
                "pts_in_1f_SInu_window": rIIIb_1f_win,
            },
            "total_pass_all_regimes": n_pass_fs_w0wa_tot + n_pass_IIIa_song_a4_fc + n_pass_IIIb_applicable,
            "grid_points": grid_pts,
        }
        print(f"  2D Scan [{bkey:18s}] (m4={m4:.3f} eV, sin2_2th_mue={bm['sin2_2th_mue']:.4f}): I(BBN)={len(rI)}, II(FS)={len(rII)} [pass_tot w0wa={n_pass_fs_w0wa_tot}, min ms={vec_2d_summary[bkey]['Regime_II_free_streaming_summary']['min_ms_eff_3p1_eV']:.3f}, min tot={best_fs_pt['sum_mnu_tot_eV']:.3f} eV, 1+1={ms_1p1_fs:.3f}], IIIa(coll)={len(rIIIa)} [trans<2e10={len(rIIIa_trans)}, pass={n_pass_IIIa_song_a4_fc}, min GX={vec_2d_summary[bkey]['Regime_IIIa_collisional_summary']['min_GX_over_GF']:.2e}, min r15k_a4={vec_2d_summary[bkey]['Regime_IIIa_collisional_summary']['min_Gamma_a4_over_H_z15k']:.1f}], IIIb(dec3)={len(rIIIb)} [1f_win={len(rIIIb_1f_win)}, pass_comb={n_pass_IIIb_applicable}, min Geff_aa={vec_2d_summary[bkey]['Regime_IIIb_decaying_summary']['min_Geff_aa_MeV2']:.4f} MeV^-2, dNeff_rec={vec_2d_summary[bkey]['Regime_IIIb_decaying_summary']['min_dNeff_reheat_zrec']:+.3f}..{vec_2d_summary[bkey]['Regime_IIIb_decaying_summary']['max_dNeff_reheat_zrec']:+.3f}, dNeff_rs={vec_2d_summary[bkey]['Regime_IIIb_decaying_summary']['min_dNeff_reheat_eq_rs']:+.3f}..{vec_2d_summary[bkey]['Regime_IIIb_decaying_summary']['max_dNeff_reheat_eq_rs']:+.3f}]")

    rate_norm_audit = {}
    lsnd_pts = vec_2d_summary["LSND_bf"]["grid_points"]
    for rlabel, rscale in [("QKE_1p0x", 1.0), ("Exact_QFT_0p674x", 8.21 / 12.18), ("Forastieri_Song_norm_1_over_87p6", 0.139 / 12.18)]:
        cI = cII = cIIIa = cIIIa_tr = cIIIb = 0
        for p in lsnd_pts:
            if p["dNeff_BBN"] > BOUNDS_2025_2026["ACT_DR6_BBN_dNeff_95"]:
                cI += 1; continue
            if p["Gamma_s_over_H_zNR"] * rscale < 1.0 and p["Gamma_s_over_H_zeq"] * rscale < 1.0 and p["Gamma_s_over_H_zrec"] * rscale < 1.0:
                cII += 1
            elif p["Gamma_dec3_Maj_over_H_zrec"] >= 1.0:
                cIIIb += 1
            else:
                cIIIa += 1
                if p["GX_over_GF"] < BOUNDS_2025_2026["Forastieri17_GX_over_GF_BAO_95"]:
                    cIIIa_tr += 1
        rate_norm_audit[rlabel] = {"Regime_I": cI, "Regime_II_FS": cII, "Regime_IIIa_coll": cIIIa, "Regime_IIIa_trans_lt_2e10": cIIIa_tr, "Regime_IIIb_dec3": cIIIb}
        print(f"  Rate-norm audit (LSND_bf) [{rlabel:32s}]: I={cI}, II(FS)={cII}, IIIa={cIIIa} (GX<2e10: {cIIIa_tr}), IIIb={cIIIb}")

    # Asymmetric mixing-split check at LSND bf (1.20 eV^2, sin^2 2th_mue=0.003) + Reviewer's 1.30 eV^2 check
    asym_checks = []
    for tag, dm2_a, ue4_a, umu4_a in [
        ("LSND_1p20_symmetric_min_sum", 1.20, _U_LSND_SYM, _U_LSND_SYM),
        ("LSND_1p20_MicroBooNE_Fig1_asym", 1.20, 0.1667, 0.0045),
        ("LSND_1p20_moderate_asym", 1.20, 0.0150, 0.0500),
        ("Reviewer_check_1p30_sym", 1.30, _U_LSND_SYM, _U_LSND_SYM),
    ]:
        s2e_a = 4.0 * ue4_a * (1.0 - ue4_a)
        s2m_a = 4.0 * umu4_a * (1.0 - umu4_a)
        bv, ev, _ = solve_qke_3p1(dm2_a, s2e_a, s2m_a, model="vector", g_int=0.1, M_X_MeV=1.0, active_flavors=3, Ny=24, x_end=1e5)
        bp, ep, _ = solve_qke_3p1(dm2_a, s2e_a, s2m_a, model="pseudoscalar", g_int=1e-3, active_flavors=3, Ny=24, x_end=5e5)
        rs_c, rp_c = ep["rs_E"] * FAC_SM3, ep["r_phi_E"] * FAC_SM3
        nd_p = (4.0 / 7.0) * ((7.0 / 4.0) * (rs_c ** 0.75) + ((7.0 / 4.0) * rp_c) ** 0.75) ** (4.0 / 3.0)
        rec_a = {
            "case": tag, "dm2_eV2": dm2_a, "Ue4_sq": float(ue4_a), "Umu4_sq": float(umu4_a),
            "sin2_2th_mue": float(4.0 * ue4_a * umu4_a),
            "vec_MX1MeV_g0p1_dNeff_BBN": float(bv["N_tot_raw"] - sm3_bbn["N_tot_raw"]),
            "vec_MX1MeV_g0p1_ms_eff_eV": float(np.sqrt(dm2_a) * ev["rs_N"] * FAC_SM3),
            "ps_g1e-3_dNeff_BBN": float(bp["N_tot_raw"] - sm3_bbn["N_tot_raw"]),
            "ps_g1e-3_N_dark_post": float(nd_p),
        }
        asym_checks.append(rec_a)
        print(f"  Split check [{tag:30s}]: Vec(1MeV,0.1) BBN={rec_a['vec_MX1MeV_g0p1_dNeff_BBN']:.4f}, ms={rec_a['vec_MX1MeV_g0p1_ms_eff_eV']:.4f} eV | PS(1e-3) BBN={rec_a['ps_g1e-3_dNeff_BBN']:.4f}, N_post={rec_a['ps_g1e-3_N_dark_post']:.4f}")

    pmns_proj = audit_active_mass_eigenstate_projections()
    for bkey, pr in pmns_proj.items():
        print(f"  Active PMNS projection [{bkey:18s}]: min(largest f_i)={pr['min_largest_f']:.3f}, min(2nd largest f_i)={pr['min_second_largest_f']:.3f} (>=2 active mass states always coupled)")

    summary["model_I_massive_vector"] = {
        "full_vs_contact_g0p1_LSND_bf": vec_comp,
        "scan_2d_by_benchmark": vec_2d_summary,
        "rate_normalization_sensitivity_LSND_bf": rate_norm_audit,
        "asymmetric_split_and_1p30_checks": asym_checks,
        "active_mass_eigenstate_projections": pmns_proj,
    }

    # [C] MODEL FAMILY II: LIGHT PSEUDOSCALAR (SUBCASES IIa, IIa', AND IIb)
    print("\n[C] MODEL FAMILY II: LIGHT PSEUDOSCALAR (m_phi << m_4) 3+1+phi QKE SCAN & GAUGE-INVARIANT DECAY ANALYSIS")
    gphi_grid = np.concatenate([np.geomspace(1e-7, 1e-6, 5), np.geomspace(1.3e-6, 3e-5, 16), np.geomspace(5e-5, 1e-1, 8)])
    ps_results = {}
    for bkey in ["MiniBooNE20_bf", "MB_uB22_low_bf", "Woodward26_SBI_bf", "Dentler18_app_bf", "LSND_bf", "LSND_upper_10eV2", "Sharma26_LSND_hi"]:
        bm = SBL_BENCHMARKS[bkey]
        m4 = bm["m4_eV"]
        T_stop_MeV = max(2.0 * m4, 0.4) * 1e-6 if m4 < 1.0 else max(2.0 * m4, 2.0) * 1e-6
        x_stop = 1.0 / T_stop_MeV
        rows = []
        for gp in gphi_grid:
            bbn, end, _ = solve_qke_3p1(bm["dm2_eV2"], bm["sin2_2th_e4"], bm["sin2_2th_mu4"], model="pseudoscalar", g_int=gp, active_flavors=3, Ny=24, x_end=x_stop)
            dNeff_bbn = bbn["N_tot_raw"] - sm3_bbn["N_tot_raw"]
            dNeff_bbn_eff = dNeff_bbn - 4.4 * (bbn["re_N"] - sm3_bbn["re_N"])
            N_fs = end["N_act_E"] * FAC_SM3
            rs_E_cal = end["rs_E"] * FAC_SM3
            r_phi_cal = end["r_phi_E"] * FAC_SM3
            N_dark_pre = rs_E_cal + r_phi_cal
            Gamma_ann_m4 = (gp**4 * m4) / (16.0 * np.pi)
            H_m4 = 1.6601 * np.sqrt(3.363) * (m4**2) / MPL_EV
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
        # True critical coupling g_crit = SMALLEST coupling that suppresses BBN <= 0.1374 (strictly conservative for IIb!)
        gp_crit_row = min(bbn_ok, key=lambda r: r["g_phi"]) if bbn_ok else rows[-1]
        gp_crit = gp_crit_row["g_phi"]
        sin2_2th_tot = 4.0 * bm["sin2_th_tot"] * (1.0 - bm["sin2_th_tot"])
        gi_rates_crit = gauge_invariant_pseudoscalar_rates(m4, sin2_2th_tot, gp_crit)
        gi_rates_hi   = gauge_invariant_pseudoscalar_rates(m4, sin2_2th_tot, 0.1)

        ps_results[bkey] = {
            "m4_eV": float(m4), "sin2_2th_mue": bm["sin2_2th_mue"], "T_stop_eV": float(T_stop_MeV * 1e6),
            "n_pass_ACT_DR6_BBN": len(pass_act), "n_pass_noACT_fc012": len(pass_noact),
            "g_crit_BBN_min": float(gp_crit),
            "min_Ndark_given_BBN_ok": min_dark_bbn_ok,
            "min_fint_given_BBN_ok": min_fint_bbn_ok,
            "plateau_g0p034": rows[-2],
            "gauge_invariant_rates_at_gcrit": gi_rates_crit,
            "gauge_invariant_rates_at_g0p1": gi_rates_hi,
            "scan": rows,
        }
        print(f"  Pseudoscalar [{bkey:18s}] (m4={m4:.2f} eV, sin2_2th_mue={bm['sin2_2th_mue']:.4f}): pass_ACT={len(pass_act)}/29, pass_noACT(f_c<0.12)={len(pass_noact)}/29")
        if min_dark_bbn_ok:
            print(f"    -> g_crit(BBN<=0.1374)={gp_crit:.2e}; min N_dark^post={min_dark_bbn_ok['N_dark_post']:.3f}, min f_int={min_fint_bbn_ok['f_int_post']:.3f} (plateau g=0.034: N_fs={rows[-2]['N_fs']:.3f}, N_post={rows[-2]['N_dark_post']:.3f}, f_int={rows[-2]['f_int_post']:.3f})")
        print(f"    -> Subcase IIb at g_crit={gp_crit:.2e}: dec/ann={gi_rates_crit['Gamma_dec_over_Gamma_ann']:.2e}, inv/H(10eV)={gi_rates_crit['T_epoch_rates']['Tgam_10eV']['Gamma_inv_over_H']:.2e}, inv/H(0.26eV)={gi_rates_crit['T_epoch_rates']['Tgam_0.26eV']['Gamma_inv_over_H']:.2e} | g=0.1: aa/H(0.26eV)={gi_rates_hi['T_epoch_rates']['Tgam_0.26eV']['Gamma_aa_scat_over_H']:.2e}, L_dec={gi_rates_hi['L_dec_at_500MeV_km']:.1f} km")

    # Collision prefactor sensitivity c_Gamma in [0.25, 1.0, 4.0] on LSND_bf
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
        print(f"  Collision prefactor sensitivity c_Gamma={c_sc:4.2f}x (LSND_bf): min N_dark^post={best_c[2]:.3f}, min f_int={best_c[3]:.3f} (at g_phi={best_c[0]:.2e}, BBN={best_c[1]:.4f})")

    # Conservative 1+1 pseudoscalar floor on LSND_bf
    b1p, e1p, _ = solve_qke_3p1(bm_lsnd["dm2_eV2"], bm_lsnd["sin2_2th_e4"], 0.0, model="pseudoscalar", g_int=1e-4, active_flavors=1, Ny=24, x_end=5e5)
    rs_1c, rp_1c = e1p["rs_E"] * FAC_SM1, e1p["r_phi_E"] * FAC_SM1
    nd_1p1_pre = rs_1c + rp_1c
    nd_1p1_post = (4.0 / 7.0) * ((7.0 / 4.0) * (rs_1c ** 0.75) + ((7.0 / 4.0) * rp_1c) ** 0.75) ** (4.0 / 3.0)
    nfs_1p1 = e1p["N_act_E"] * FAC_SM1
    fint_1p1 = nd_1p1_post / (nfs_1p1 + nd_1p1_post)
    print(f"  Conservative 1+1 pseudoscalar floor (LSND_bf, g_phi=1e-4): N_dark^pre={nd_1p1_pre:.4f}, N_dark^post={nd_1p1_post:.4f}, f_int={fint_1p1:.4f}")

    # Non-SBL small-mixing diagnostic for Sharma+ 2026
    small_mix_diag = []
    for s2t_sm in [3e-3, 1e-3, 3e-4]:
        b_s, e_s, _ = solve_qke_3p1(1.20, s2t_sm, 0.0, model="pseudoscalar", g_int=1e-6, active_flavors=3, Ny=24, x_end=5e5)
        dnb_s = b_s["N_tot_raw"] - sm3_bbn["N_tot_raw"]
        rs_sc, rp_sc = e_s["rs_E"] * FAC_SM3, e_s["r_phi_E"] * FAC_SM3
        nd_p = (4.0 / 7.0) * ((7.0 / 4.0) * (rs_sc ** 0.75) + ((7.0 / 4.0) * rp_sc) ** 0.75) ** (4.0 / 3.0)
        nfs_s = e_s["N_act_E"] * FAC_SM3
        small_mix_diag.append({"sin2_2th_e4": s2t_sm, "g_phi": 1e-6, "dNeff_BBN": float(dnb_s), "N_dark_post": float(nd_p), "f_int": float(nd_p / (nfs_s + nd_p))})
        print(f"  Small-mixing diagnostic (dm2=1.2, g_phi=1e-6, sin2_2th={s2t_sm:.0e}): BBN={dnb_s:.4f}, N_dark^post={nd_p:.3f}, f_int={nd_p/(nfs_s+nd_p):.3f}")

    # Subcase IIa': Strictly consistent mass-basis coupling
    print("\n  [Subcase IIa': Strictly Consistent Mass-Basis Coupling L = -(1/2) g_phi phi bar{nu}_4 i gamma_5 nu_4]")
    mb_res = verify_strict_mass_basis_liouvillian()
    for row in mb_res["T10MeV_V4_sweep_LSND"]:
        print(f"    T=10 MeV V_4/|V_e|={row['V4_over_absVe']:7.1e}: exact 2*Gamma={row['slow_eig_2Gamma']:.4e} (rate/H={row['rate_over_H']:.2f}, rel_to_De*sin2_2th={row['rel_to_sat']:.4f})")
    print(f"    Post-decoupling (V_e=D_e=0) conversion rate = {mb_res['post_decoupling_zero_rate']:.2e} (identically zero)")
    for b in mb_res["bbn_thermalization_table"]:
        print(f"    Mass-basis BBN [{b['benchmark']:18s}, g_phi={b['g_phi']:.0e}]: r_4={b['r4_BBN']:.4f}, r_phi={b['rphi_BBN']:.4f} -> Delta N_eff^BBN={b['dNeff_BBN_mass_basis']:.4f}")

    summary["model_II_light_pseudoscalar"] = {
        "benchmarks": ps_results,
        "collision_prefactor_sensitivity": c_sens,
        "conservative_1p1_floor": {"N_dark_pre": float(nd_1p1_pre), "N_dark_post": float(nd_1p1_post), "N_fs": float(nfs_1p1), "f_int": float(fint_1p1)},
        "small_mixing_diagnostic_sharma26": small_mix_diag,
        "subcase_IIa_prime_strict_mass_basis": mb_res,
    }

    # [D] EXPLICIT DELTA m^2_41 COVERAGE SCAN (0.043 to 33.64 eV^2)
    print("\n[D] EXPLICIT DELTA m^2_41 COVERAGE SCAN (0.043 eV^2 MiniBooNE bf -> 0.20-10 eV^2 LSND band -> 33.64 eV^2)")
    dm2_scan = []
    for dm2_v, s2mue_v, note in [
        (0.043, 0.8070, "MiniBooNE 2020 best-fit (arXiv:2006.16883)"),
        (0.100, 0.1000, "Low-dm^2 MiniBooNE/LSND diagonal"),
        (0.200, 0.0300, "LSND 0.20 eV^2 lower edge (99% CL, hep-ex/0104049)"),
        (0.200, 0.00264, "Hypothetical absolute P_LSND=0.264% floor at 0.20 eV^2"),
        (0.300, 0.01132, "Woodward+ 2026 SBI best-fit (arXiv:2609.26965)"),
        (0.559, 0.00631, "Dentler+ 2018 appearance best-fit (arXiv:1803.10661)"),
        (1.200, 0.00300, "LSND appearance best-fit (hep-ex/0104049)"),
        (3.000, 0.00300, "LSND mid-high dm^2 band"),
        (10.00, 0.00528, "LSND 10 eV^2 upper edge (high-dm^2 averaged)"),
        (33.64, 0.00528, "Sharma+ 2026 5.8 eV mass + LSND high-dm^2 averaged"),
    ]:
        m4_v = float(np.sqrt(dm2_v))
        u_s = 0.5 * np.sqrt(s2mue_v)
        s2_s = 4.0 * u_s * (1.0 - u_s)
        s2tot_v = 2.0 * u_s
        s2_2th_tot_v = 4.0 * s2tot_v * (1.0 - s2tot_v)
        # Model I free-streaming representative point (M_X = 1 MeV, g_X = 0.1 -> G_X/G_F = 1.52e7, strictly FS!)
        bv, ev, _ = solve_qke_3p1(dm2_v, s2_s, s2_s, model="vector", g_int=0.1, M_X_MeV=1.0, active_flavors=3, Ny=16, x_end=1e5)
        dnb_v = bv["N_tot_raw"] - sm3_bbn["N_tot_raw"]
        rsn_v = ev["rs_N"] * FAC_SM3
        ms_v = m4_v * rsn_v
        act_rat_v = ev["N_act_N"] / sm3_end["N_act_N"]
        ms_tot_v = ms_v + act_rat_v * BOUNDS_2025_2026["NO_active_sum_mnu_min"]
        T_stop_v = max(2.0 * m4_v, 0.4) * 1e-6
        bp, ep, _ = solve_qke_3p1(dm2_v, s2_s, s2_s, model="pseudoscalar", g_int=1e-3, active_flavors=3, Ny=16, x_end=1.0 / T_stop_v)
        dnb_p = bp["N_tot_raw"] - sm3_bbn["N_tot_raw"]
        rs_c, rp_c = ep["rs_E"] * FAC_SM3, ep["r_phi_E"] * FAC_SM3
        nd_pre = rs_c + rp_c
        nd_post = (4.0 / 7.0) * ((7.0 / 4.0) * (rs_c ** 0.75) + ((7.0 / 4.0) * rp_c) ** 0.75) ** (4.0 / 3.0)
        nfs_p = ep["N_act_E"] * FAC_SM3
        fint_p = nd_post / (nfs_p + nd_post)
        r4_mb, rp_mb = integrate_mass_basis_bbn(dm2_v, s2_s, s2_s, 1e-3)
        gi_v = gauge_invariant_pseudoscalar_rates(m4_v, s2_2th_tot_v, 1e-4)
        rec_d = {
            "dm2_eV2": dm2_v, "m4_eV": m4_v, "sin2_2th_mue": s2mue_v, "note": note,
            "vec_FS_dNeff_BBN": float(dnb_v), "vec_FS_ms_eff_eV": float(ms_v),
            "vec_FS_act_N_ratio": float(act_rat_v),
            "vec_FS_sum_mnu_tot_eV": float(ms_tot_v),
            "ps_IIa_dNeff_BBN": float(dnb_p), "ps_IIa_N_dark_pre": float(nd_pre),
            "ps_IIa_N_dark_post": float(nd_post), "ps_IIa_f_int": float(fint_p),
            "ps_IIa_prime_dNeff_BBN_g1e-3": float(r4_mb + rp_mb),
            "ps_IIb_inv_over_H_10eV_g1e-4": gi_v["T_epoch_rates"]["Tgam_10eV"]["Gamma_inv_over_H"],
            "ps_IIb_inv_over_H_0p26eV_g1e-4": gi_v["T_epoch_rates"]["Tgam_0.26eV"]["Gamma_inv_over_H"],
        }
        dm2_scan.append(rec_d)
        print(f"  dm2={dm2_v:6.3f} (m4={m4_v:4.2f} eV): Vec_FS ms={ms_v:.3f} (tot_resc={ms_tot_v:.3f} eV) | IIa N_post={nd_post:.3f}, f_int={fint_p:.3f} | IIa' BBN={r4_mb+rp_mb:.3f} | IIb inv/H(10/0.26 eV)={rec_d['ps_IIb_inv_over_H_10eV_g1e-4']:.1e}/{rec_d['ps_IIb_inv_over_H_0p26eV_g1e-4']:.1e}")

    act_3p1 = 0.75 * BOUNDS_2025_2026["NO_active_sum_mnu_min"]
    act_1p1 = (2.5 / 3.0) * BOUNDS_2025_2026["NO_active_sum_mnu_min"]
    summary["dm2_coverage_scan"] = {
        "scan": dm2_scan,
        "analytic_thresholds_eV2": {
            "vector_3p1_LCDM_0p064_with_rescaled_NO": float(((0.064 - act_3p1) / 0.7610)**2),
            "vector_3p1_LCDM_0p064_ms_only": float((0.064 / 0.7610)**2),
            "vector_3p1_ACT_0p089_with_rescaled_NO": float(((0.089 - act_3p1) / 0.7610)**2),
            "vector_3p1_w0wa_0p160_with_rescaled_NO": float(((0.160 - act_3p1) / 0.7610)**2),
            "vector_3p1_w0wa_0p160_ms_only": float((0.160 / 0.7610)**2),
            "vector_1p1_w0wa_0p160_with_rescaled_NO": float(((0.160 - act_1p1) / 0.5073)**2),
            "vector_1p1_w0wa_0p160_ms_only": float((0.160 / 0.5073)**2),
        },
    }

    # [E] TERRESTRIAL VACUUM-INVARIANCE CHECK (THEOREM 4)
    print("\n[E] THEOREM 4: TERRESTRIAL VACUUM-INVARIANCE CHECK (LINK TO 2025 TWO-BEAM MICROBOONE)")
    tv = terrestrial_vacuum_invariance_check()
    print(f"  At dm2=0.20 eV^2: off-res |V_vec|/om <= {tv['ratio_Vvec_offres_over_omega_0p20']:.2e}, BW peak <= {tv['ratio_Vvec_BW_peak_over_omega_0p20']:.2e} (cons {tv['ratio_Vvec_BW_peak_cons_over_omega_0p20']:.2e}), |V_ps|/om <= {tv['ratio_Vps_g0p1_over_omega_0p20']:.2e} (g=0.1) / {tv['ratio_Vps_g1_over_omega_0p20']:.2e} (g=1)")
    print(f"  At dm2=0.043 eV^2: BW peak (cons) <= {tv['ratio_Vvec_BW_peak_cons_over_omega_0p043']:.2e}, |V_ps|/om (g=1) <= {tv['ratio_Vps_g1_over_omega_0p043']:.2e}")
    summary["theorem4_terrestrial_invariance"] = tv

    # [F] CONVERGENCE SUITE (ON REVISED LSND_bf BENCHMARK, 1 STEP BEYOND OPERATING POINT)
    print("\n[F] CONVERGENCE SUITE (MOMENTUM GRID Ny, CUTOFF y_max, ODE rtol, & PARAMETER GRID — ON LSND_bf)")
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
            sm_b, sm_e, _ = solve_qke_3p1(1.2, 0.0, 0.0, model="vector", g_int=0.0, active_flavors=3, Ny=Ny_c, y_max=ymax_c, x_end=xend, rtol=rtol_c)
            fac_c = 3.044 / sm_e["N_act_E"]
            b_c, e_c, _ = solve_qke_3p1(bm_lsnd["dm2_eV2"], bm_lsnd["sin2_2th_e4"], bm_lsnd["sin2_2th_mu4"], model=mod, g_int=gint, M_X_MeV=mx, active_flavors=3, Ny=Ny_c, y_max=ymax_c, x_end=xend, rtol=rtol_c)
            dnb = b_c["N_tot_raw"] - sm_b["N_tot_raw"]
            if mod == "pseudoscalar":
                rs_cc, rp_cc = e_c["rs_E"] * fac_c, e_c["r_phi_E"] * fac_c
                val_late = (4.0 / 7.0) * ((7.0 / 4.0) * (rs_cc ** 0.75) + ((7.0 / 4.0) * rp_cc) ** 0.75) ** (4.0 / 3.0)
            else:
                val_late = bm_lsnd["m4_eV"] * (e_c["rs_N"] * fac_c)
            rows_c.append({"level": label, "Ny": Ny_c, "y_max": ymax_c, "rtol": rtol_c, "dNeff_BBN": float(dnb), "rs_N": float(e_c["rs_N"] * fac_c), "late_obs": float(val_late)})
        conv_table[cname] = rows_c
        op, bey = rows_c[1], rows_c[2]
        print(f"  {cname:20s}: op(24,16,1e-7) BBN={op['dNeff_BBN']:.5f}, late={op['late_obs']:.5f} | beyond(48,24,1e-9) BBN={bey['dNeff_BBN']:.5f} (d={bey['dNeff_BBN']-op['dNeff_BBN']:+.2e}), late={bey['late_obs']:.5f} (d={bey['late_obs']-op['late_obs']:+.2e})")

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
    print(f"  Pseudoscalar g_phi grid conv (LSND_bf min N_dark^post): coarse_15={pgrid_conv['coarse_15']:.5f}, op_29={pgrid_conv['operating_29']:.5f}, beyond_57={pgrid_conv['beyond_57']:.5f} (d={pgrid_conv['beyond_57']-pgrid_conv['operating_29']:+.2e})")

    vgrid_conv = {}
    for gname, nmx, ngx in [("coarse_6x5", 6, 5), ("operating_11x9", 11, 9), ("beyond_17x13", 17, 13)]:
        min_ms_fs = 1e9
        n_surv = 0
        for mx in np.geomspace(1e-5, 1e3, nmx):
            for gx in np.geomspace(1e-6, 1.0, ngx):
                b_v, e_v, _ = solve_qke_3p1(bm_lsnd["dm2_eV2"], bm_lsnd["sin2_2th_e4"], bm_lsnd["sin2_2th_mu4"], model="vector", g_int=gx, M_X_MeV=mx, active_flavors=3, Ny=16, x_end=1e5)
                dnb_v = b_v["N_tot_raw"] - sm3_bbn["N_tot_raw"]
                cls_v = classify_vector_point(mx, gx, bm_lsnd["m4_eV"], bm_lsnd["sin2_th_tot"], dnb_v, e_v["rs_N"] * FAC_SM3, e_v["rs_E"] * FAC_SM3, e_v["N_act_N"] / sm3_end["N_act_N"])
                if cls_v["regime"] == "Regime_II_free_streaming":
                    if cls_v["ms_eff_eV"] < min_ms_fs:
                        min_ms_fs = cls_v["ms_eff_eV"]
                    if cls_v["sum_mnu_tot_eV"] <= 0.160:
                        n_surv += 1
                elif cls_v["regime"] == "Regime_IIIa_collisional_activeFS":
                    if not (cls_v["GX_over_GF"] > BOUNDS_2025_2026["Song18_GX_over_GF_TTBAO_95"] and cls_v["Gamma_a4_over_H_z15k"] > 1.0 and cls_v["f_c_sterile_rel"] > 0.12):
                        n_surv += 1
                elif cls_v["regime"] == "Regime_IIIb_decaying_activeFS":
                    if not cls_v["excluded_IIIb_combined"]:
                        n_surv += 1
        vgrid_conv[gname] = {"min_ms_eff_Regime_II_FS_eV": float(min_ms_fs), "n_survivors_all_regimes": n_surv}
    print(f"  Massive-vector 2D grid conv (LSND_bf Regime II FS min m_s^eff): coarse_6x5={vgrid_conv['coarse_6x5']['min_ms_eff_Regime_II_FS_eV']:.5f}, op_11x9={vgrid_conv['operating_11x9']['min_ms_eff_Regime_II_FS_eV']:.5f}, beyond_17x13={vgrid_conv['beyond_17x13']['min_ms_eff_Regime_II_FS_eV']:.5f} (survivors={vgrid_conv['beyond_17x13']['n_survivors_all_regimes']})")
    summary["convergence"] = {"ode_and_momentum_grid": conv_table, "pseudoscalar_gphi_grid": pgrid_conv, "vector_2d_grid": vgrid_conv}

    out_path = os.path.join(SCRIPT_DIR, "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nCompleted in {time.time() - t0:.2f} s! Saved {out_path}")


if __name__ == "__main__":
    main()

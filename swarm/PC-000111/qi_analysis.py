#!/usr/bin/env python3
"""
Rigorous Joint Early- and Late-Universe Analysis of Quintessential Inflation
(PC-000111: Testing Mishra & Sahni EPJC 2025 Plateau/Hilltop Families,
Peebles-Vilenkin, and Alpha-Attractor Benchmark against ACT DR6, Planck+BK18,
Primordial GW Delta N_eff, and DESI DR2 BAO + Compressed CMB).

Usage:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
    python3 qi_analysis.py
"""
import json
import os
import sys
import time
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize
from scipy.special import gamma
from scipy.stats import norm
from numpy.polynomial.legendre import leggauss

sys.stdout.reconfigure(line_buffering=True)

# ==============================================================================
# 1. PHYSICAL CONSTANTS, SM g_*(T) TABLE, & OBSERVATIONAL DATASETS
# ==============================================================================
MPL_GEV = 2.43536e18
HBAR_GEV_S = 6.582119569e-25
HBAR_C_GEV_M = 1.973269804e-16
MPC_M = 3.08567758149e22
MPC_KM = 3.08567758149e19
C_KMS = 299792.458

K_PIVOT_MPC = 0.05
K_PIVOT_GEV = K_PIVOT_MPC * HBAR_C_GEV_M / MPC_M
T0_K = 2.7255
T0_GEV = T0_K * 8.617333262e-14
G_S0 = 3.931
A_S_OBS = 2.100e-9
T_BBN_GEV = 5.13e-3  # 5.13 MeV 95% CL lower bound (consistent with BBN & arXiv:2612.37631)

OMEGA_GAMMA_H2 = 2.469e-5
N_EFF_SM = 3.044
OMEGA_NU_H2 = 0.06 / 93.14
GW_PREFAC_NEFF = (8.0 / 7.0) * (11.0 / 4.0) ** (4.0 / 3.0)  # 4.403486

H0_FID = 68.39
OMEGA_DE_FID = 0.6997
H0_MPL = ((H0_FID / MPC_KM) * HBAR_GEV_S) / MPL_GEV
RHO_DE_MPL4 = 3.0 * H0_MPL**2 * OMEGA_DE_FID

# Standard Model relativistic degrees of freedom g_*(T) = g_{*s}(T) for T >= 5 MeV
# (Smooth log-linear interpolation of Borsanyi et al. 2016 / Saikawa & Shirai 2018)
_SM_LOG10T = np.array([-3.0, -2.3, -1.5, -1.0, -0.82, -0.65, -0.3, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 16.0])
_SM_GSTAR  = np.array([10.75, 10.75, 11.2, 17.6, 30.0, 50.0, 61.75, 72.5, 80.5, 86.25, 92.5, 102.0, 106.75, 106.75])

def sm_gstar(T_GeV):
    """Standard Model relativistic dof g_*(T) (equals g_{*s}(T) to <1% for T >= 5 MeV)."""
    return float(np.interp(np.log10(max(T_GeV, 1e-3)), _SM_LOG10T, _SM_GSTAR))

def c_dneff_rd(g_star):
    """Exact RD GW coefficient d(Delta N_eff^GW)/d ln k / P_T(k) at temperature with dof g_star."""
    return GW_PREFAC_NEFF * (1.0 / 24.0) * (g_star / 2.0) * (G_S0 / g_star) ** (4.0 / 3.0)

def n_const_for_gstar(g_star):
    """Exact horizon-matching constant for g_{*s,reh} = g_{*,reh} = g_star."""
    return (
        np.log(T0_GEV / K_PIVOT_GEV)
        + (1.0 / 3.0) * np.log(G_S0 / g_star)
        + 0.25 * np.log(np.pi**2 * g_star / 30.0)
    )

# Exact truncated-Gaussian one-sided 95% CL upper bound on Delta N_eff >= 0
# from P-ACT-LB-D-He N_eff = 2.89 +/- 0.11 (Calabrese et al. 2025, arXiv:2503.14454 Eq. 44) and N_eff_SM = 3.044:
def truncated_gaussian_upper95(mean, sigma, sm_val=3.044):
    mu = mean - sm_val
    p0 = norm.cdf((0.0 - mu) / sigma)
    return float(mu + sigma * norm.ppf(p0 + 0.95 * (1.0 - p0)))

DNEFF_ACT_BBN_95 = truncated_gaussian_upper95(2.89, 0.11, N_EFF_SM)  # = 0.137378

# Exact O(alpha^-2) wall-curvature coefficient for Theorem 1:
# c_curv = -(1/2) int_0^inf z^2 e^-z [(1-e^-z)^(-1/2) + (1-e^-z)^(-3/2)] dz = -int_0^1 ln^2(1-t^2)*(1 + 1/t^2) dt
C_CURV_THM1, _ = quad(lambda t: -np.log(1.0 - t * t)**2 * (1.0 + 1.0 / (t * t)), 0.0, 1.0, epsabs=1e-13, epsrel=1e-12)

# Observational CMB + BBN constraints (verbatim from opened primary papers)
# P-ACT-LB: n_s = 0.9743 +/- 0.0034 (Louis et al. 2025, arXiv:2503.14452 Table 5, rounded 0.974 +/- 0.003 in text;
# Calabrese et al. 2025, arXiv:2503.14454: r < 0.038 95% P-ACT-LB-BK18, N_eff = 2.89 +/- 0.11 P-ACT-LB-D-He -> Delta N_eff < 0.1374 95% CL)
OBS_DATASETS = {
    "P_ACT_LB_BK18": {"ns_mean": 0.9743, "ns_sig": 0.0034, "r_max95": 0.038, "dneff_max95": DNEFF_ACT_BBN_95, "dneff_cons": 0.170},
    "P_ACT_BK18":    {"ns_mean": 0.9709, "ns_sig": 0.0038, "r_max95": 0.038, "dneff_max95": 0.170, "dneff_cons": 0.170},
    "Planck_BK18":   {"ns_mean": 0.9649, "ns_sig": 0.0042, "r_max95": 0.036, "dneff_max95": 0.290, "dneff_cons": 0.290},
}

# Exact DESI DR2 Table 4 BAO measurements (arXiv:2503.14738)
DESI_BGS = (0.295, 7.942, 0.075)
DESI_2D = [
    (0.510, 13.588, 0.167, 21.863, 0.425, -0.459),
    (0.706, 17.351, 0.177, 19.455, 0.330, -0.404),
    (0.934, 21.576, 0.152, 17.641, 0.193, -0.416),
    (1.321, 27.601, 0.318, 14.176, 0.221, -0.434),
    (1.484, 30.512, 0.760, 12.817, 0.516, -0.500),
    (2.330, 38.988, 0.531,  8.632, 0.101, -0.431),
]
# Exact DESI DR2 Appendix A Compressed CMB Prior (Eqs. 35-36 of arXiv:2503.14738)
CMB_MU = np.array([0.01041, 0.02223, 0.14208])
CMB_COV = 1e-9 * np.array([
    [0.006621,  0.12444, -1.1929],
    [0.12444,  21.344,  -94.001],
    [-1.1929, -94.001, 1488.4],
])
CMB_INV_COV = np.linalg.inv(CMB_COV)

# Precomputed 64-point Gauss-Legendre nodes on [0, pi/2] for exact virial quadrature
_GL_X, _GL_W = leggauss(64)
_TH_GL = 0.25 * np.pi * (_GL_X + 1.0)
_WT_GL = 0.25 * np.pi * _GL_W
_SIN_GL = np.sin(_TH_GL)
_COS_GL = np.cos(_TH_GL)

# Precomputed 32-point Gauss-Legendre nodes on [0, 1] for fast exact DESI+CMB quadrature
_GL32_X, _GL32_W = leggauss(32)
_GL32_T = 0.5 * (_GL32_X + 1.0)
_GL32_WT = 0.5 * _GL32_W


# ==============================================================================
# 1B. KNOWN D-BRANE / KKLTI POLYNOMIAL-ATTRACTOR & HILLTOP ATTRACTOR FORMULAS
# ==============================================================================
def kklti_attractor_ns(n, N_star):
    """Leading D-brane / KKLTI / polynomial-attractor spectral index for V ~ V_0 [1 - (mu/phi)^(2n)]."""
    return 1.0 - (2.0 * n + 1.0) / ((n + 1.0) * N_star)

def kklti_attractor_r(n, mu, N_star):
    """Leading D-brane / KKLTI tensor-to-scalar ratio for V ~ V_0 [1 - (mu/phi)^(2n)]."""
    pref = (2.0 ** ((n + 3.0) / (n + 1.0))) * (n ** (1.0 / (n + 1.0))) / ((n + 1.0) ** ((2.0 * n + 1.0) / (n + 1.0)))
    return pref * (mu ** (2.0 * n / (n + 1.0))) / (N_star ** ((2.0 * n + 1.0) / (n + 1.0)))

def hilltop_attractor_ns(n, N_star):
    """Leading small-field hilltop spectral index for V ~ V_0 [1 - (phi/mu)^(2n)] (n >= 2)."""
    return 1.0 - (2.0 * n - 1.0) / ((n - 1.0) * N_star)


# ==============================================================================
# 2. STIFF-ERA GW TRANSFER FUNCTION, BOGOLIUBOV CHECK, & UNIVERSAL N_* CEILING
# ==============================================================================
def A_stiff_hankel(w):
    beta = 2.0 / (1.0 + 3.0 * w)
    nu = beta - 0.5
    return (gamma(nu + 1.0)**2 * 2.0**(2.0 * nu + 1.0)) / (np.pi * beta**(2.0 * beta))

def C_stiff_transfer(w):
    alpha_w = 2.0 * (3.0 * w - 1.0) / (3.0 * w + 1.0)
    return A_stiff_hankel(w) * (2.0 ** (0.5 * alpha_w))

def bogoliubov_stiff_check(w, kr=40.0):
    """Direct ODE integration of f_k''(s) + (kappa^2 - y''/y) f_k(s) = 0 on smooth stiff(w)->RD background."""
    beta = 2.0 / (1.0 + 3.0 * w)
    alpha_w = 2.0 * (3.0 * w - 1.0) / (3.0 * w + 1.0)
    kappa = np.sqrt(2.0) * kr
    s0 = min(1e-4, 1e-3 / kappa)
    y0 = (s0 / beta)**beta
    yp0 = np.sqrt(1.0 + y0**(1.0 - 3.0 * w))
    f0 = y0
    fp0 = yp0 - y0 * (kappa**2 * s0 / (2.0 * beta + 1.0))
    s_end = max(15.0, 50.0 / kappa)
    def ode(s, Y):
        y, f, fp = Y
        return [np.sqrt(1.0 + y**(1.0 - 3.0 * w)), fp, -(kappa**2 - 0.5 * (1.0 - 3.0 * w) / (y**(1.0 + 3.0 * w))) * f]
    sol = solve_ivp(ode, [s0, s_end], [y0, f0, fp0], rtol=1e-10, atol=1e-12, max_step=0.15 / kappa)
    fe, fpe = sol.y[1, -1], sol.y[2, -1]
    T2 = kappa**2 * (fe**2 + (fpe / kappa)**2)
    return T2 / (kr**alpha_w), C_stiff_transfer(w)

def delta_neff_gw_stiff(H_star, H_end, T_reh_GeV, w_bar, use_sm_gstar=True):
    """Exact integrated primordial GW Delta N_eff from a post-inflationary stiff era (w_bar > 1/3)."""
    g_star = sm_gstar(T_reh_GeV) if use_sm_gstar else 106.75
    c_rd = c_dneff_rd(g_star)
    P_T_star = 2.0 * H_star**2 / (np.pi**2)
    if w_bar <= 1.0 / 3.0 + 1e-6:
        return c_rd * P_T_star * 55.0
    T_reh = T_reh_GeV / MPL_GEV
    rho_rad_eq = (np.pi**2 / 30.0) * g_star * T_reh**4
    H_eq = np.sqrt(2.0 * rho_rad_eq / 3.0)
    if H_end <= H_eq:
        return c_rd * P_T_star * 55.0
    ratio_a = (2.0 * (H_end / H_eq)**2) ** (1.0 / (3.0 * (1.0 + w_bar)))
    k_ratio = (H_end / H_eq) / ratio_a
    alpha_w = 2.0 * (3.0 * w_bar - 1.0) / (3.0 * w_bar + 1.0)
    P_T_end = 2.0 * H_end**2 / (np.pi**2)
    C_w = C_stiff_transfer(w_bar)
    int_stiff = (C_w / alpha_w) * (k_ratio**alpha_w - 1.0)
    return c_rd * (P_T_end * int_stiff + P_T_star * 40.0)

def N_star_from_Treh(H_star, rho_end, T_reh_GeV, w_bar, use_sm_gstar=True):
    """Exact consistent two-fluid horizon-matching equation:
    At stiff-radiation equality, rho_stiff(a_eq) = rho_rad(a_eq) = (pi^2/30) g_* T_eq^4,
    so a_end/a_eq = (rho_rad_eq / rho_end)^(1/(3(1+w_bar))) (fac_eq = 1.0 identically)."""
    g_star = sm_gstar(T_reh_GeV) if use_sm_gstar else 106.75
    T_reh = T_reh_GeV / MPL_GEV
    rho_rad_eq = (np.pi**2 / 30.0) * g_star * T_reh**4
    if rho_rad_eq > rho_end:
        rho_rad_eq = rho_end
    return (
        n_const_for_gstar(g_star)
        + np.log(H_star / (rho_end**0.25))
        + ((1.0 - 3.0 * w_bar) / (12.0 * (1.0 + w_bar))) * np.log(rho_rad_eq / rho_end)
    )

def universal_Nstar_ceiling(w, dneff_max, g_star=106.75, H_ratio_star_end=1.0):
    """Exact invariance verification of Theorem 2 at fixed g_star across 5 decades in H_end
    and exact +1*ln(H_*/H_end) scaling."""
    def eval_at_H(H_end):
        def f(logT):
            return np.log(delta_neff_gw_stiff(H_end * H_ratio_star_end, H_end, 10.0**logT, w, use_sm_gstar=False)) - np.log(dneff_max)
        logT_lo = -20.0
        while f(logT_lo) < 0.0 and logT_lo > -120.0:
            logT_lo -= 20.0
        logT = brentq(f, logT_lo, 16.0)
        N_s = N_star_from_Treh(H_end * H_ratio_star_end, 3.0 * H_end**2, 10.0**logT, w, use_sm_gstar=False)
        return N_s, 10.0**logT
    N1, T1 = eval_at_H(1e-5)
    N2, T2 = eval_at_H(1e-10)
    return N1, N2, T1, T2


# ==============================================================================
# 3. EXACT VIRIAL EOS & DIRECT TIME-DOMAIN ODE CHECK FOR EXP PLATEAU (THEOREM 1)
# ==============================================================================
def virial_w_exp_plateau_fast(X, n, c):
    fX = -c / (1.0 + X**(2 * n))
    u = _SIN_GL
    r = np.exp(-c / (1.0 + (u * X)**(2 * n)) - fX)
    omr = np.maximum(1e-30, 1.0 - r)
    I_n = np.sum(_WT_GL * np.sqrt(omr) * _COS_GL)
    I_d = np.sum(_WT_GL * _COS_GL / np.sqrt(omr))
    return 2.0 * I_n / I_d - 1.0

def effective_wbar_exp_plateau(n, c, rho_end_over_Vinf, rho_reh_over_Vinf):
    """Vectorized 32 x 64 Gauss-Legendre exact e-fold-averaged w_bar."""
    ln_hi = np.log(min(rho_end_over_Vinf, 0.99))
    ln_lo = max(np.log(rho_reh_over_Vinf), -0.98 * c)
    if ln_lo >= ln_hi:
        return 0.7
    grid = np.linspace(ln_lo, ln_hi, 32)
    X2n = c / (-grid) - 1.0
    fX = -c / (1.0 + X2n)
    u2n = _SIN_GL[None, :] ** (2 * n)
    r = np.exp(-c / (1.0 + u2n * X2n[:, None]) - fX[:, None])
    omr = np.maximum(1e-30, 1.0 - r)
    I_n = np.sum(_WT_GL[None, :] * np.sqrt(omr) * _COS_GL[None, :], axis=1)
    I_d = np.sum(_WT_GL[None, :] * _COS_GL[None, :] / np.sqrt(omr), axis=1)
    ws = 2.0 * I_n / I_d - 1.0
    N_reh = np.trapezoid(1.0 / (3.0 * (1.0 + ws)), grid)
    return (ln_hi - ln_lo) / (3.0 * N_reh) - 1.0

def direct_box_ode_check(n=1, N_par=0.1, c_par=254.0):
    """Direct non-canceling cosmic-time Klein-Gordon ODE check of Exp Plateau quasi-kination."""
    def v_hat(phi): return np.exp(-c_par / (1.0 + (phi / N_par)**(2 * n)))
    def dv_hat(phi):
        x = phi / N_par
        return v_hat(phi) * (2.0 * n * c_par / N_par) * x**(2 * n - 1) / (1.0 + x**(2 * n))**2
    x_pk = ((2 * n - 1.0) / (2 * n + 1.0)) ** (1.0 / (2 * n))
    phi_e = brentq(lambda p: 0.5 * (2*n*c_par*(p/N_par)**(2*n-1)/(N_par*(1+(p/N_par)**(2*n))**2))**2 - 1.0, x_pk * N_par, 100.0)
    def ode(t, Y):
        ph, pd, lna = Y
        V = v_hat(ph)
        H = np.sqrt((0.5 * pd*pd + V) / 3.0)
        return [pd, -3.0 * H * pd - dv_hat(ph), H]
    def ev(t, Y): return Y[2] - 4.5
    ev.terminal = True
    sol = solve_ivp(ode, [0.0, 1e8], [phi_e, -np.sqrt(2.0 * v_hat(phi_e)), 0.0], events=ev, rtol=1e-11, atol=1e-14, method="DOP853")
    lna, ph, pd = sol.y[2], sol.y[0], sol.y[1]
    rho = 0.5 * pd**2 + np.array([v_hat(p) for p in ph])
    rows = []
    for a, b in [(2.5, 3.5), (3.5, 4.5)]:
        m = (lna >= a) & (lna <= b)
        w_ode = -1.0 - np.log(rho[m][-1] / rho[m][0]) / (3.0 * (lna[m][-1] - lna[m][0]))
        rho_mid = np.sqrt(rho[m][0] * rho[m][-1])
        X_mid = (c_par / (-np.log(rho_mid)) - 1.0) ** (1.0 / (2 * n))
        X2n_m = X_mid**(2 * n)
        alpha_mid = 2 * n * c_par * X2n_m / (1.0 + X2n_m)**2
        ba_mid = 2.0 * n * (1.0 - X2n_m) / (1.0 + X2n_m) - 1.0
        w_th1 = 1.0 - 4.0 / alpha_mid + (8.0 * np.log(2.0) + C_CURV_THM1 * ba_mid) / (alpha_mid**2)
        rows.append({"dN_bin": [a, b], "log10_rho_Vinf": float(np.log10(rho_mid)),
                     "bounces": int(np.sum(np.diff(np.sign(ph[m])) != 0)),
                     "w_ODE": float(w_ode), "w_Thm1": float(w_th1), "w_virial": float(virial_w_exp_plateau_fast(X_mid, n, c_par))})
    return rows


# ==============================================================================
# 4. SINGLE-TRAJECTORY EXACT INFLATION SOLVER + MUKHANOV-SASAKI VERIFIER
# ==============================================================================
def _sr_exp_anti(x, n):
    if n == 1: return np.log(x) + x**2 + 0.25 * x**4
    return -1.0 / ((2 * n - 2) * x**(2 * n - 2)) + 2.0 * np.log(x) + (x**(2 * n + 2)) / (2 * n + 2)

def _sr_kklt_hill_anti(x, n):
    if n == 1: return np.log(x) + 0.5 * x**2
    return -1.0 / ((2 * n - 2) * x**(2 * n - 2)) + 0.5 * x**2

class InflationTrajectory:
    def __init__(self, family, n, scale, c_val=250.0, N_max=76.0, rtol=1e-9):
        self.family = family
        self.n = n
        self.scale = scale
        self.c_val = c_val
        self.valid = False
        S = scale

        if family == "kklt_plateau":
            def dv_v_phi(x): return (2.0 * n / S) / (x * (1.0 + x**(2 * n)))
            def v_norm(x): return x**(2 * n) / (1.0 + x**(2 * n))
            xe = brentq(lambda x: 0.5 * dv_v_phi(x)**2 - 1.0, 1e-8, max(100.0, 100.0 / S + 100.0))
            target = (N_max + 8.0) * (2.0 * n) / (S**2) + (0.5 * xe**2 + xe**(2 * n + 2) / (2 * n + 2))
            x_hi = max(xe * 2.0, ((2 * n + 2) * target) ** (1.0 / (2 * n + 2)) + 5.0)
            xi = brentq(lambda x: 0.5 * x**2 + x**(2 * n + 2) / (2 * n + 2) - target, xe, x_hi)
        elif family == "exp_plateau":
            def dv_v_phi(x): return (2.0 * n * c_val / S) * x**(2 * n - 1) / (1.0 + x**(2 * n))**2
            def v_norm(x): return np.exp(-c_val / (1.0 + x**(2 * n)))
            x_pk = ((2.0 * n - 1.0) / (2.0 * n + 1.0)) ** (1.0 / (2.0 * n))
            if 0.5 * dv_v_phi(x_pk)**2 <= 1.0: return
            x_hi = max(10.0, 10.0 * c_val**(1.0 / (2 * n)) / max(S, 1e-3))
            while 0.5 * dv_v_phi(x_hi)**2 >= 1.0: x_hi *= 2.0
            xe = brentq(lambda x: 0.5 * dv_v_phi(x)**2 - 1.0, x_pk, x_hi)
            F_e = _sr_exp_anti(xe, n)
            target = F_e + (N_max + 8.0) * (2.0 * n * c_val) / (S**2)
            x_hi2 = max(xe * 2.0, ((2 * n + 2) * (target + 10.0)) ** (1.0 / (2 * n + 2)) + 5.0)
            while _sr_exp_anti(x_hi2, n) < target: x_hi2 *= 1.5
            xi = brentq(lambda x: _sr_exp_anti(x, n) - target, xe, x_hi2)
        elif family == "exp_hilltop":
            def dv_v_phi(x): return -(2.0 * n * c_val / S) * x**(2 * n - 1) / (1.0 + x**(2 * n))**2
            def v_norm(x): return np.exp(-c_val * x**(2 * n) / (1.0 + x**(2 * n)))
            x_pk = ((2.0 * n - 1.0) / (2.0 * n + 1.0)) ** (1.0 / (2.0 * n))
            if 0.5 * dv_v_phi(x_pk)**2 <= 1.0: return
            x_lo_e = 1e-12
            while 0.5 * dv_v_phi(x_lo_e)**2 >= 1.0: x_lo_e *= 0.1
            xe = brentq(lambda x: 0.5 * dv_v_phi(x)**2 - 1.0, x_lo_e, x_pk)
            F_e = _sr_exp_anti(xe, n)
            target = F_e - (N_max + 8.0) * (2.0 * n * c_val) / (S**2)
            if n == 1:
                if target < -650.0: return
                x_lo = min(xe * 0.5, np.exp(target - 2.0))
            else:
                x_lo = min(xe * 0.5, 0.5 * (-(2 * n - 2) * (target - 1.0)) ** (-1.0 / (2 * n - 2))) if target < 0 else x_lo_e
            while _sr_exp_anti(x_lo, n) > target:
                x_lo *= 0.2
                if x_lo < 1e-150: return
            xi = brentq(lambda x: _sr_exp_anti(x, n) - target, x_lo, xe)
        elif family == "kklt_hilltop":
            def dv_v_phi(x): return -(2.0 * n / S) * x**(2 * n - 1) / (1.0 + x**(2 * n))
            def v_norm(x): return 1.0 / (1.0 + x**(2 * n))
            x_pk = (2.0 * n - 1.0) ** (1.0 / (2.0 * n))
            if 0.5 * dv_v_phi(x_pk)**2 <= 1.0: return
            if n == 1 and S <= 1.0 / np.sqrt(2.0): return
            x_lo_e = min(1e-12, 0.1 * (S / (np.sqrt(2.0) * n)) ** (1.0 / (2 * n - 1)))
            while 0.5 * dv_v_phi(x_lo_e)**2 >= 1.0: x_lo_e *= 0.1
            xe = brentq(lambda x: 0.5 * dv_v_phi(x)**2 - 1.0, x_lo_e, x_pk)
            F_e = _sr_kklt_hill_anti(xe, n)
            target = F_e - (N_max + 8.0) * (2.0 * n) / (S**2)
            if n == 1:
                if target < -650.0: return
                x_lo = min(xe * 0.5, np.exp(target - 2.0))
            else:
                x_lo = min(xe * 0.5, 0.5 * (-(2 * n - 2) * (target - 1.0)) ** (-1.0 / (2 * n - 2))) if target < 0 else x_lo_e
            while _sr_kklt_hill_anti(x_lo, n) > target:
                x_lo *= 0.2
                if x_lo < 1e-150: return
            xi = brentq(lambda x: _sr_kklt_hill_anti(x, n) - target, x_lo, xe)
        elif family == "alpha_attractor":
            S = np.sqrt(6.0 * scale)
            gamma_aa = c_val
            def dv_v_phi(x): return (gamma_aa / S) / (np.cosh(x)**2)
            def v_norm(x): return np.exp(gamma_aa * (np.tanh(x) - 1.0))
            if 0.5 * dv_v_phi(0.0)**2 <= 1.0: return
            xe = np.arccosh(np.sqrt(gamma_aa / (np.sqrt(2.0) * S)))
            def F_aa(x): return 0.5 * x + 0.25 * np.sinh(2.0 * x)
            target = F_aa(xe) + (N_max + 8.0) * gamma_aa / (S**2)
            x_hi = max(xe + 2.0, 0.5 * np.log(4.0 * target + 2.0) + 1.0)
            xi = brentq(lambda x: F_aa(x) - target, xe, x_hi)
        elif family == "peebles_vilenkin":
            S = 1.0
            def dv_v_phi(x): return 4.0 / x
            def v_norm(x): return x**4
            xe = np.sqrt(8.0)
            xi = np.sqrt(8.0 * (N_max + 8.0) + xe**2)
        else:
            raise ValueError(family)

        self.S = S
        self.dv_v_phi = dv_v_phi
        self.v_norm = v_norm
        pi_x0 = -dv_v_phi(xi) / S

        def bg_ode(N_ef, Y):
            x, px = Y
            pi_phi = S * px
            epsH = min(0.5 * pi_phi**2, 2.99)
            return [px, -(3.0 - epsH) * (px + dv_v_phi(x) / S)]

        def ev_end(N_ef, Y): return 0.5 * (S * Y[1])**2 - 1.0
        ev_end.terminal = True; ev_end.direction = 1

        sol = solve_ivp(
            bg_ode, [0.0, N_max + 45.0], [xi, pi_x0], events=ev_end,
            rtol=rtol, atol=rtol * 1e-2 * max(1e-18, abs(xi)), method="DOP853", dense_output=True
        )
        if len(sol.t_events[0]) == 0:
            return
        self.sol = sol
        self.N_end = float(sol.t_events[0][0])
        self.rtol = rtol
        self.valid = True

    def eval_bg(self, Nv):
        x, px = self.sol.sol(Nv)
        pi_p = self.S * px
        e1 = 0.5 * pi_p**2
        dpx = -(3.0 - e1) * (px + self.dv_v_phi(x) / self.S)
        e2 = 2.0 * dpx / px
        H_hat = np.sqrt(self.v_norm(x) / (3.0 - e1))
        return x, px, e1, e2, H_hat

    def observables_at_Nstar(self, N_star):
        N_eval = self.N_end - N_star
        if N_eval < 0.5: return None
        x_s, px_s, e1, e2, Hh_s = self.eval_bg(N_eval)
        x_e, _, _, _, Hh_e = self.eval_bg(self.N_end)
        hN = 1e-4
        e3 = (self.eval_bg(N_eval + hN)[3] - self.eval_bg(N_eval - hN)[3]) / (2.0 * hN * e2) if abs(e2) > 1e-14 else 0.0
        C_SL = np.euler_gamma + np.log(2.0) - 2.0
        ns = 1.0 - 2.0 * e1 - e2 - 2.0 * e1**2 - (2.0 * C_SL + 3.0) * e1 * e2 - C_SL * e2 * e3
        r = 16.0 * e1 * (1.0 + C_SL * e2)
        alpha_s = -2.0 * e1 * e2 - e2 * e3
        corr_PR = 1.0 - 2.0 * (C_SL + 1.0) * e1 - C_SL * e2
        H_star_sq = A_S_OBS * 8.0 * np.pi**2 * e1 / corr_PR
        V_scale = H_star_sq * (3.0 - e1) / self.v_norm(x_s)
        H_star = np.sqrt(H_star_sq)
        H_end = np.sqrt(V_scale) * Hh_e
        rho_end = 3.0 * H_end**2
        out = dict(
            ns=ns, r=r, alpha_s=alpha_s, H_star=H_star, H_end=H_end,
            V_scale=V_scale, rho_end=rho_end, phi_s=self.S * x_s, phi_e=self.S * x_e,
            eps1=e1, eps2=e2, eps3=e3, v_end=self.v_norm(x_e),
        )
        if self.family in ("exp_plateau", "exp_hilltop"):
            out["c_self"] = np.log(V_scale / RHO_DE_MPL4)
        if self.family == "kklt_hilltop":
            out["N_req"] = self.scale * (V_scale / RHO_DE_MPL4) ** (1.0 / (2.0 * self.n))
        return out

    def mukhanov_sasaki_at_Nstar(self, N_star, kappa_init=100.0, dlnk=0.05):
        N_eval = self.N_end - N_star
        _, _, _, _, Hh_s = self.eval_bg(N_eval)
        k_star = Hh_s
        def solve_mode(k):
            N_cross = brentq(lambda Nv: np.exp(Nv - N_eval) * self.eval_bg(Nv)[4] - k, 0.0, self.N_end)
            N_init = brentq(lambda Nv: k / (np.exp(Nv - N_eval) * self.eval_bg(Nv)[4]) - kappa_init, 0.0, N_cross)
            N_sup = min(self.N_end - 0.5, N_cross + 8.0)
            _, px_i, e1_i, e2_i, Hh_i = self.eval_bg(N_init)
            a_i = np.exp(N_init - N_eval)
            z_i = a_i * abs(self.S * px_i)
            zp_z_i = 1.0 + 0.5 * e2_i
            R0 = 1.0 / (z_i * np.sqrt(2.0 * k))
            g0 = 1.0 / (a_i * np.sqrt(2.0 * k))
            Rtp0 = -1j * (k / (a_i * Hh_i)) - zp_z_i
            gtp0 = -1j * (k / (a_i * Hh_i)) - 1.0
            y0 = np.array([1.0, 0.0, Rtp0.real, Rtp0.imag, 1.0, 0.0, gtp0.real, gtp0.imag])
            def m_ode(Nv, Y):
                _, _, ee1, ee2, HH = self.eval_bg(Nv)
                kap2 = (k / (np.exp(Nv - N_eval) * HH))**2
                cs = 3.0 - ee1 + ee2
                ct = 3.0 - ee1
                return [Y[2], Y[3], -cs*Y[2] - kap2*Y[0], -cs*Y[3] - kap2*Y[1],
                        Y[6], Y[7], -ct*Y[6] - kap2*Y[4], -ct*Y[7] - kap2*Y[5]]
            sm = solve_ivp(m_ode, [N_init, N_sup], y0, rtol=self.rtol, atol=self.rtol * 1e-3, method="DOP853")
            Rf = (sm.y[0, -1] + 1j * sm.y[1, -1]) * R0
            gf = (sm.y[4, -1] + 1j * sm.y[5, -1]) * g0
            return (k**3 / (2.0 * np.pi**2)) * abs(Rf)**2, (4.0 * k**3 / np.pi**2) * abs(gf)**2
        lnks = np.array([-2, -1, 0, 1, 2]) * dlnk
        PRs, PTs = [], []
        for dk in lnks:
            pr, pt = solve_mode(k_star * np.exp(dk))
            PRs.append(pr); PTs.append(pt)
        lnPR = np.log(PRs)
        ns_ms = 1.0 + (lnPR[0] - 8.0*lnPR[1] + 8.0*lnPR[3] - lnPR[4]) / (12.0 * dlnk)
        alpha_ms = (-lnPR[0] + 16.0*lnPR[1] - 30.0*lnPR[2] + 16.0*lnPR[3] - lnPR[4]) / (12.0 * dlnk**2)
        return ns_ms, PTs[2] / PRs[2], alpha_ms

def build_self_consistent_trajectory(family, n, scale, c_init=250.0, rtol=1e-9):
    traj = InflationTrajectory(family, n, scale, c_val=c_init, rtol=rtol)
    if not traj.valid: return None
    if family in ("exp_plateau", "exp_hilltop"):
        r60 = traj.observables_at_Nstar(60.0)
        if r60 is None: return None
        if abs(r60["c_self"] - traj.c_val) > 0.05:
            traj = InflationTrajectory(family, n, scale, c_val=r60["c_self"], rtol=rtol)
            if not traj.valid: return None
    return traj

def match_Treh_on_trajectory(traj, T_reh_GeV, use_sm_gstar=True):
    family, n = traj.family, traj.n
    g_star = sm_gstar(T_reh_GeV) if use_sm_gstar else 106.75
    T_reh = T_reh_GeV / MPL_GEV
    rho_rad_eq = (np.pi**2 / 30.0) * g_star * T_reh**4
    N_cur = 58.0
    for _ in range(15):
        r = traj.observables_at_Nstar(N_cur)
        if r is None: return None
        if rho_rad_eq > r["rho_end"]: return None
        if family == "kklt_plateau":
            w_bar = (n - 1.0) / (n + 1.0)
        elif family == "exp_plateau":
            w_bar = effective_wbar_exp_plateau(n, traj.c_val, r["rho_end"] / r["V_scale"], rho_rad_eq / r["V_scale"])
        else:
            w_bar = 1.0
        N_new = N_star_from_Treh(r["H_star"], r["rho_end"], T_reh_GeV, w_bar, use_sm_gstar=use_sm_gstar)
        if abs(N_new - N_cur) < 1e-6:
            N_cur = N_new
            break
        N_cur = 0.5 * N_cur + 0.5 * N_new
    r = traj.observables_at_Nstar(N_cur)
    if r is None or rho_rad_eq > r["rho_end"]: return None
    r["N_star"] = N_cur
    r["w_bar"] = w_bar
    r["T_reh_GeV"] = T_reh_GeV
    r["g_star_reh"] = g_star
    r["dneff_gw"] = delta_neff_gw_stiff(r["H_star"], r["H_end"], T_reh_GeV, w_bar, use_sm_gstar=use_sm_gstar)
    return r


# ==============================================================================
# 5. LATE-TIME EXACT ODE DARK ENERGY & DESI DR2 + COMPRESSED CMB LIKELIHOOD
# ==============================================================================
def sound_horizon_exact(omega_b, omega_bc, z_end, N_eff=3.044):
    omega_r = OMEGA_GAMMA_H2 * (1.0 + N_eff * (7.0 / 8.0) * (4.0 / 11.0) ** (4.0 / 3.0))
    def integrand(a):
        R = (3.0 * omega_b / (4.0 * OMEGA_GAMMA_H2)) * a
        return C_KMS / (np.sqrt(3.0 * (1.0 + R)) * 100.0 * np.sqrt(omega_bc * a + omega_r))
    val, _ = quad(integrand, 0.0, 1.0 / (1.0 + z_end), epsabs=1e-10, epsrel=1e-10, limit=200)
    return val

def z_star_hs(omega_b, omega_bc):
    g1 = 0.0783 * omega_b**(-0.238) / (1.0 + 39.5 * omega_b**0.763)
    g2 = 0.560 / (1.0 + 21.1 * omega_b**1.81)
    return 1048.0 * (1.0 + 0.00124 * omega_b**(-0.738)) * (1.0 + g1 * omega_bc**g2)

def z_drag_eh(omega_b, omega_bc):
    b1 = 0.313 * omega_bc**(-0.419) * (1.0 + 0.607 * omega_bc**0.674)
    b2 = 0.238 * omega_bc**0.223
    return 1291.0 * (omega_bc**0.251 / (1.0 + 0.659 * omega_bc**0.828)) * (1.0 + b1 * omega_b**b2)

RD_CAL = 147.09 / sound_horizon_exact(0.02237, 0.14237, z_drag_eh(0.02237, 0.14237))
RS_CAL = 144.43 / sound_horizon_exact(0.02237, 0.14237, z_star_hs(0.02237, 0.14237))

def chi2_desi_cmb_from_EoZ(h, omega_b, omega_bc, E_func):
    zd = z_drag_eh(omega_b, omega_bc)
    zs = z_star_hs(omega_b, omega_bc)
    rd = RD_CAL * sound_horizon_exact(omega_b, omega_bc, zd)
    rs = RS_CAL * sound_horizon_exact(omega_b, omega_bc, zs)
    z_grid = np.array([0.0, 0.295, 0.510, 0.706, 0.934, 1.321, 1.484, 2.330, zs])
    dm_vals = [0.0]
    for i in range(len(z_grid) - 1):
        seg, _ = quad(lambda z: 1.0 / E_func(z), z_grid[i], z_grid[i + 1], epsabs=1e-9, epsrel=1e-9)
        dm_vals.append(dm_vals[-1] + (C_KMS / (100.0 * h)) * seg)
    theta_s = rs / dm_vals[-1]
    d_cmb = np.array([theta_s, omega_b, omega_bc]) - CMB_MU
    chi2 = float(d_cmb @ CMB_INV_COV @ d_cmb)
    z_bgs, dv_obs, sig_dv = DESI_BGS
    dh_bgs = C_KMS / (100.0 * h * E_func(z_bgs))
    dv_th = (z_bgs * dm_vals[1]**2 * dh_bgs) ** (1.0 / 3.0)
    chi2 += ((dv_th / rd - dv_obs) / sig_dv) ** 2
    for idx, (z_i, dm_o, s_dm, dh_o, s_dh, r_mh) in enumerate(DESI_2D):
        dm_th = dm_vals[idx + 2] / rd
        dh_th = (C_KMS / (100.0 * h * E_func(z_i))) / rd
        dx = (dm_th - dm_o) / s_dm
        dy = (dh_th - dh_o) / s_dh
        chi2 += (dx*dx + dy*dy - 2.0 * r_mh * dx * dy) / (1.0 - r_mh*r_mh)
    return chi2

def sound_horizon_fast(omega_b, omega_bc, z_end, N_eff=3.044):
    """Vectorized 32-pt Gauss-Legendre sound horizon (matches scipy.quad to ~1e-13)."""
    omega_r = OMEGA_GAMMA_H2 * (1.0 + N_eff * (7.0 / 8.0) * (4.0 / 11.0) ** (4.0 / 3.0))
    u_end = np.sqrt(1.0 / (1.0 + z_end))
    u = u_end * _GL32_T
    a = u * u
    R = (3.0 * omega_b / (4.0 * OMEGA_GAMMA_H2)) * a
    integrand = (2.0 * u * C_KMS) / (np.sqrt(3.0 * (1.0 + R)) * 100.0 * np.sqrt(omega_bc * a + omega_r))
    return float(u_end * np.sum(_GL32_WT * integrand))

def chi2_desi_cmb_fast(h, omega_b, omega_bc, E_vec_func):
    """Vectorized 32-pt Gauss-Legendre DESI DR2 + compressed CMB chi^2 (matches quad to ~1e-13)."""
    zd = z_drag_eh(omega_b, omega_bc)
    zs = z_star_hs(omega_b, omega_bc)
    rd = RD_CAL * sound_horizon_fast(omega_b, omega_bc, zd)
    rs = RS_CAL * sound_horizon_fast(omega_b, omega_bc, zs)
    z_grid = np.array([0.0, 0.295, 0.510, 0.706, 0.934, 1.321, 1.484, 2.330, zs])
    u_grid = np.log1p(z_grid)
    du = np.diff(u_grid)
    u_pts = u_grid[:-1, None] + du[:, None] * _GL32_T[None, :]
    z_pts = np.expm1(u_pts)
    E_pts = E_vec_func(z_pts)
    segs = du * np.sum(_GL32_WT[None, :] * (1.0 + z_pts) / E_pts, axis=1)
    dm_vals = np.concatenate([[0.0], (C_KMS / (100.0 * h)) * np.cumsum(segs)])
    theta_s = rs / dm_vals[-1]
    d_cmb = np.array([theta_s, omega_b, omega_bc]) - CMB_MU
    chi2 = float(d_cmb @ CMB_INV_COV @ d_cmb)
    z_eval = np.array([DESI_BGS[0]] + [row[0] for row in DESI_2D])
    E_eval = E_vec_func(z_eval)
    z_bgs, dv_obs, sig_dv = DESI_BGS
    dh_bgs = C_KMS / (100.0 * h * E_eval[0])
    dv_th = (z_bgs * dm_vals[1]**2 * dh_bgs) ** (1.0 / 3.0)
    chi2 += ((dv_th / rd - dv_obs) / sig_dv) ** 2
    for idx, (z_i, dm_o, s_dm, dh_o, s_dh, r_mh) in enumerate(DESI_2D):
        dm_th = dm_vals[idx + 2] / rd
        dh_th = (C_KMS / (100.0 * h * E_eval[idx + 1])) / rd
        dx = (dm_th - dm_o) / s_dm
        dy = (dh_th - dh_o) / s_dh
        chi2 += (dx*dx + dy*dy - 2.0 * r_mh * dx * dy) / (1.0 - r_mh*r_mh)
    return chi2

def fit_chi2_fde_fast(fde_vec_func, x0=(0.68388, 0.02241, 0.13978), tol=1e-5):
    def obj(p):
        h, ob, obc = p
        if h < 0.45 or h > 0.90 or ob < 0.015 or obc < 0.08: return 1e12
        Or_low = OMEGA_GAMMA_H2 * (1.0 + (N_EFF_SM - 1.0) * (7.0/8.0) * (4.0/11.0)**(4.0/3.0)) / (h*h)
        Om = (obc + OMEGA_NU_H2) / (h*h)
        Ode = 1.0 - Om - Or_low
        if Ode <= 0.05: return 1e12
        def EoZ(z):
            f_nu = np.sqrt(1.0 + (0.00880 * (1.0 + z))**2)
            return np.sqrt(np.maximum(1e-30, (obc/h**2)*(1+z)**3 + (OMEGA_NU_H2/h**2)*f_nu*(1+z)**3 + Or_low*(1+z)**4 + Ode*fde_vec_func(z)))
        return chi2_desi_cmb_fast(h, ob, obc, EoZ)
    return float(minimize(obj, list(x0), method="Nelder-Mead", options={"xatol": tol, "fatol": tol}).fun)

def fit_chi2_detailed(fde_vec_func, include_ede_in_rs=False, x0=(0.68388, 0.02241, 0.13978), tol=1e-6):
    """Return (chi2_tot, chi2_cmb, chi2_bao, bestfit_params), optionally including exact pre-recombination
    scalar energy density Omega_phi(a) inside H(a) for the sound-horizon integrals r_s(z_*) and r_d."""
    def eval_parts(p):
        h, ob, obc = p
        if h < 0.45 or h > 0.90 or ob < 0.015 or obc < 0.08:
            return 1e12, 1e12, 1e12
        Or_low = OMEGA_GAMMA_H2 * (1.0 + (N_EFF_SM - 1.0) * (7.0/8.0) * (4.0/11.0)**(4.0/3.0)) / (h*h)
        Om = (obc + OMEGA_NU_H2) / (h*h)
        Ode = 1.0 - Om - Or_low
        if Ode <= 0.05:
            return 1e12, 1e12, 1e12
        def EoZ(z):
            f_nu = np.sqrt(1.0 + (0.00880 * (1.0 + z))**2)
            return np.sqrt(np.maximum(1e-30, (obc/h**2)*(1+z)**3 + (OMEGA_NU_H2/h**2)*f_nu*(1+z)**3 + Or_low*(1+z)**4 + Ode*fde_vec_func(z)))
        zd = z_drag_eh(ob, obc)
        zs = z_star_hs(ob, obc)
        if not include_ede_in_rs:
            rd = RD_CAL * sound_horizon_fast(ob, obc, zd)
            rs = RS_CAL * sound_horizon_fast(ob, obc, zs)
        else:
            omega_r = OMEGA_GAMMA_H2 * (1.0 + N_EFF_SM * (7.0/8.0) * (4.0/11.0)**(4.0/3.0))
            def rs_ede(z_end):
                u_end = np.sqrt(1.0 / (1.0 + z_end))
                u = u_end * _GL32_T
                a = np.maximum(u * u, 1e-12)
                z_a = np.minimum(1.0 / a - 1.0, 1e6)
                R = (3.0 * ob / (4.0 * OMEGA_GAMMA_H2)) * a
                om_de_term = (Ode * h * h) * fde_vec_func(z_a) * (a**4)
                integrand = (2.0 * u * C_KMS) / (np.sqrt(3.0 * (1.0 + R)) * 100.0 * np.sqrt(obc * a + omega_r + om_de_term))
                return float(u_end * np.sum(_GL32_WT * integrand))
            rd = RD_CAL * rs_ede(zd)
            rs = RS_CAL * rs_ede(zs)
        z_grid = np.array([0.0, 0.295, 0.510, 0.706, 0.934, 1.321, 1.484, 2.330, zs])
        u_grid = np.log1p(z_grid)
        du = np.diff(u_grid)
        u_pts = u_grid[:-1, None] + du[:, None] * _GL32_T[None, :]
        z_pts = np.expm1(u_pts)
        E_pts = EoZ(z_pts)
        segs = du * np.sum(_GL32_WT[None, :] * (1.0 + z_pts) / E_pts, axis=1)
        dm_vals = np.concatenate([[0.0], (C_KMS / (100.0 * h)) * np.cumsum(segs)])
        theta_s = rs / dm_vals[-1]
        d_cmb = np.array([theta_s, ob, obc]) - CMB_MU
        chi2_cmb = float(d_cmb @ CMB_INV_COV @ d_cmb)
        z_eval = np.array([DESI_BGS[0]] + [row[0] for row in DESI_2D])
        E_eval = EoZ(z_eval)
        z_bgs, dv_obs, sig_dv = DESI_BGS
        dh_bgs = C_KMS / (100.0 * h * E_eval[0])
        dv_th = (z_bgs * dm_vals[1]**2 * dh_bgs) ** (1.0 / 3.0)
        chi2_bao = ((dv_th / rd - dv_obs) / sig_dv) ** 2
        for idx, (z_i, dm_o, s_dm, dh_o, s_dh, r_mh) in enumerate(DESI_2D):
            dm_th = dm_vals[idx + 2] / rd
            dh_th = (C_KMS / (100.0 * h * E_eval[idx + 1])) / rd
            dx = (dm_th - dm_o) / s_dm
            dy = (dh_th - dh_o) / s_dh
            chi2_bao += (dx*dx + dy*dy - 2.0 * r_mh * dx * dy) / (1.0 - r_mh*r_mh)
        return chi2_cmb + chi2_bao, chi2_cmb, chi2_bao
    res = minimize(lambda p: eval_parts(p)[0], list(x0), method="Nelder-Mead", options={"xatol": tol, "fatol": tol})
    tot, c_cmb, c_bao = eval_parts(res.x)
    return float(tot), float(c_cmb), float(c_bao), res.x

# Precomputed O(1) uniform-grid cubic spline for exact SM g_*(T) radiation background vs zln = ln(a0/a)
def _build_sm_rhor_spline():
    T_tab = np.geomspace(T0_GEV * 0.5, 1e17, 500)
    g_r0 = 2.0 * (1.0 + N_EFF_SM * (7.0 / 8.0) * (4.0 / 11.0) ** (4.0 / 3.0))
    zln_t, lnrr_t = [], []
    for Tg in T_tab:
        if Tg >= 5e-3:
            gr = gsv = sm_gstar(Tg)
        else:
            s = 1.0 / (1.0 + np.exp(-(np.log10(Tg) + 3.5) / 0.2))
            gr = g_r0 + (10.75 - g_r0) * s
            gsv = G_S0 + (10.75 - G_S0) * s
        zln_t.append(np.log(Tg / T0_GEV) + (1.0 / 3.0) * np.log(gsv / G_S0))
        lnrr_t.append(np.log((np.pi**2 / 30.0) * gr) + 4.0 * np.log(Tg / MPL_GEV))
    cs_raw = CubicSpline(np.array(zln_t), np.array(lnrr_t))
    z0, z1, nz = -0.5, 72.0, 2901
    zg = np.linspace(z0, z1, nz)
    dz = zg[1] - zg[0]
    cs_u = CubicSpline(zg, cs_raw(zg))
    return z0, dz, 1.0 / dz, nz, cs_u.c[0].copy(), cs_u.c[1].copy(), cs_u.c[2].copy(), cs_u.c[3].copy()

_RHOR_Z0, _RHOR_DZ, _RHOR_INVDZ, _RHOR_NZ, _RHOR_C0, _RHOR_C1, _RHOR_C2, _RHOR_C3 = _build_sm_rhor_spline()

def sm_rhor_fast(zln):
    """Return (rho_rad [M_Pl^4], D_r = -d ln rho_rad / d ln a) at zln = ln(a0/a)."""
    i = int((zln - _RHOR_Z0) * _RHOR_INVDZ)
    if i < 0: i = 0
    elif i >= _RHOR_NZ - 1: i = _RHOR_NZ - 2
    dx = zln - (_RHOR_Z0 + i * _RHOR_DZ)
    lnrr = ((_RHOR_C0[i] * dx + _RHOR_C1[i]) * dx + _RHOR_C2[i]) * dx + _RHOR_C3[i]
    Dr = (3.0 * _RHOR_C0[i] * dx + 2.0 * _RHOR_C1[i]) * dx + _RHOR_C2[i]
    return np.exp(lnrr), Dr

def evolve_exp_plateau_from_xfrz(n, N_scale, x_frz, c_val=254.5, tune_vfloor=False, chi2_lcdm=15.314563, rtol=1e-10):
    """Cancellation-free evolution of Exponential Plateau field from frozen RD state phi = x_frz * N to z = 0."""
    h_fid = H0_FID / 100.0
    Om0 = 0.3002
    Or0 = OMEGA_GAMMA_H2 * (1.0 + N_EFF_SM * (7.0 / 8.0) * (4.0 / 11.0) ** (4.0 / 3.0)) / (h_fid**2)
    Ode0_fid = 1.0 - Om0 - Or0

    def run_for_lnvf(ln_vf):
        def V_and_dV_h(phi):
            ax = abs(phi) / N_scale
            if ax == 0.0: return np.exp(ln_vf), 0.0
            if ax <= 1.0:
                x2n = ax**(2 * n); denom = 1.0 + x2n
                Vh = np.exp(min(ln_vf + c_val * x2n / denom, 650.0))
                dVh = np.sign(phi) * Vh * (2.0 * n * c_val / N_scale) * (ax**(2 * n - 1)) / (denom * denom)
            else:
                inv_x = 1.0 / ax; inv_x2n = inv_x**(2 * n); denom = 1.0 + inv_x2n
                Vh = np.exp(min(ln_vf + c_val / denom, 650.0))
                dVh = np.sign(phi) * Vh * (2.0 * n * c_val / N_scale) * (inv_x**(2 * n + 1)) / (denom * denom)
            return Vh, dVh
        Vh_i, _ = V_and_dV_h(x_frz * N_scale)
        z_start = max(1e5, (1e8 * Vh_i / Or0)**0.25)
        N_i = -np.log1p(z_start)
        E2_i = Om0 * np.exp(-3.0 * N_i) + Or0 * np.exp(-4.0 * N_i) + Vh_i
        def ode(N_ef, Y):
            phi, pi, lnE = Y
            rr = Or0 * np.exp(-4.0 * N_ef)
            rm = Om0 * np.exp(-3.0 * N_ef)
            Vh, dVh = V_and_dV_h(phi)
            E2 = np.exp(2.0 * lnE)
            tp = (rr + 1.5 * rm + 3.0 * Vh) / E2
            return [pi, -tp * pi - 3.0 * dVh / E2, -3.0 + tp]
        sol = solve_ivp(ode, [N_i, 0.0], [x_frz * N_scale, 0.0, 0.5 * np.log(E2_i)],
                        rtol=rtol, atol=rtol * 1e-2, method="DOP853", dense_output=True)
        return np.exp(2.0 * sol.y[2, -1]), sol, V_and_dV_h

    ln_vf0 = np.log(Ode0_fid)
    ln_vf_sol = brentq(lambda lvf: run_for_lnvf(lvf)[0] - 1.0, ln_vf0 - 2.0, ln_vf0 + 0.5, xtol=1e-6) if tune_vfloor else ln_vf0
    E2_0, sol, V_and_dV_h = run_for_lnvf(ln_vf_sol)
    phi0, pi0, lnE0 = sol.y[0, -1], sol.y[1, -1], sol.y[2, -1]
    Vh0, _ = V_and_dV_h(phi0)
    Kh0 = (pi0**2 / 6.0) * E2_0
    w0 = (Kh0 - Vh0) / (Kh0 + Vh0)
    Ode0 = (Kh0 + Vh0) / E2_0
    phc, pic, lnEc = sol.sol(-np.log(1091.0))
    Vhc, _ = V_and_dV_h(phc)
    E2c = np.exp(2.0 * lnEc)
    Odec = ((pic**2 / 6.0) * E2c + Vhc) / E2c
    bounces = int(np.sum(np.diff(np.sign(sol.y[0])) != 0))
    z_tab = np.concatenate([[0.0], np.geomspace(1e-3, 1500.0, 120)])
    fde_tab = []
    for z in z_tab:
        ph, pi, lnE = sol.sol(-np.log1p(z))
        Vh, _ = V_and_dV_h(ph)
        fde_tab.append(((pi**2 / 6.0) * np.exp(2.0 * lnE) + Vh) / (Kh0 + Vh0))
    cs_fde = CubicSpline(np.log1p(z_tab), np.log(np.maximum(fde_tab, 1e-300)))
    dchi2 = fit_chi2_fde_fast(lambda z: np.exp(cs_fde(np.log1p(z)))) - chi2_lcdm
    return dict(
        phi0_N=float(phi0 / N_scale), w0=float(w0), Ode0=float(Ode0), Ode_cmb=float(Odec),
        dchi2=float(dchi2), bounces=bounces, vf_ratio=float(np.exp(ln_vf_sol) / Ode0_fid),
    )

def evolve_exp_plateau_end_to_end(traj, r_inf, chi2_lcdm=15.314563, rtol=1e-10, max_step=0.05,
                                  reheat_mode="two_fluid", neq_rtol=1e-8, check_constraint=False):
    """Exact cancellation-free [phi, pi, lnH] evolution of Exponential Plateau QI from exact end of
    inflation (eps_H=1) through box bounces, reheating, RD freeze-out, MD, and DE to z=0."""
    n, N_scale = traj.n, traj.scale
    T_reh_GeV = r_inf["T_reh_GeV"]
    c_val = np.log(r_inf["V_scale"] / RHO_DE_MPL4)
    V_inf, rho_end, g_s, w_bar = r_inf["V_scale"], r_inf["rho_end"], r_inf["g_star_reh"], r_inf["w_bar"]
    rho_rad_eq = (np.pi**2 / 30.0) * g_s * (T_reh_GeV / MPL_GEV)**4
    x_e, px_e, _, _, _ = traj.eval_bg(traj.N_end)
    phi_e, pi_e = N_scale * x_e, N_scale * px_e
    ms_use = min(max_step, 0.05 * N_scale)
    Om0 = 0.3002
    rho_m0 = 3.0 * H0_MPL**2 * Om0

    def V_and_dV(phi):
        ax = abs(phi) / N_scale
        if ax == 0.0: return V_inf * np.exp(-c_val), 0.0
        if ax <= 1.0:
            x2n = ax**(2 * n); denom = 1.0 + x2n
            V = V_inf * np.exp(-c_val / denom)
            dV = np.sign(phi) * V * (2.0 * n * c_val / N_scale) * (ax**(2 * n - 1)) / (denom * denom)
        else:
            inv_x = 1.0 / ax; inv_x2n = inv_x**(2 * n); denom = 1.0 + inv_x2n
            V = V_inf * np.exp(-c_val * inv_x2n / denom)
            dV = np.sign(phi) * V * (2.0 * n * c_val / N_scale) * (inv_x**(2 * n + 1)) / (denom * denom)
        return V, dV

    ln_a0_aeq = np.log(T_reh_GeV / T0_GEV) + (1.0 / 3.0) * np.log(g_s / G_S0)
    N_eq = max(0.0, np.log(rho_end / rho_rad_eq) / (3.0 * (1.0 + w_bar)))

    if reheat_mode == "const_gstar":
        h_fid = H0_FID / 100.0
        Or0_cg = OMEGA_GAMMA_H2 * (1.0 + N_EFF_SM * (7.0/8.0) * (4.0/11.0)**(4.0/3.0)) / (h_fid**2)
        rho_r0_cg = 3.0 * H0_MPL**2 * Or0_cg
        ln_a0_aeq = 0.25 * np.log(rho_rad_eq / rho_r0_cg)
        def make_ode(N_0_cur):
            def ode(N_ef, Y):
                phi, pi, lnH = Y
                zln = N_0_cur - N_ef
                rm = rho_m0 * np.exp(3.0 * zln); rr = rho_r0_cg * np.exp(4.0 * zln)
                V, dV = V_and_dV(phi)
                H2 = np.exp(2.0 * np.clip(lnH, -350.0, 100.0))
                tp = ((1.0 / 3.0) * rr + 0.5 * rm + V) / H2
                return [pi, -tp * pi - dV / H2, -3.0 + tp]
            return ode
    else:
        def make_ode(N_0_cur):
            def ode(N_ef, Y):
                phi, pi, lnH = Y
                zln = N_0_cur - N_ef
                rm = rho_m0 * np.exp(3.0 * zln)
                rr, Dr = sm_rhor_fast(zln)
                V, dV = V_and_dV(phi)
                H2 = np.exp(2.0 * np.clip(lnH, -350.0, 100.0))
                tp = ((1.0 - Dr / 6.0) * rr + 0.5 * rm + V) / H2
                return [pi, -tp * pi - dV / H2, -3.0 + tp]
            return ode

    if reheat_mode == "gradual":
        width_N = 1.0
        N_0 = N_eq + ln_a0_aeq
        def ode_grad(N_ef, Y):
            phi, pi, lnH = Y
            zln = N_0 - N_ef
            rm = rho_m0 * np.exp(3.0 * zln)
            rr_full, Dr = sm_rhor_fast(zln)
            s_arg = np.clip((N_ef - N_eq) / width_N, -30.0, 30.0)
            sw = 0.5 * (1.0 + np.tanh(s_arg))
            dsw_dN = (0.5 / width_N) / (np.cosh(s_arg)**2)
            rr = rr_full * sw
            Dr_eff = Dr - (dsw_dN / sw if sw > 1e-12 else 0.0)
            V, dV = V_and_dV(phi)
            H2 = np.exp(2.0 * np.clip(lnH, -350.0, 100.0))
            tp = ((1.0 - Dr_eff / 6.0) * rr + 0.5 * rm + V) / H2
            return [pi, -tp * pi - dV / H2, -3.0 + tp]
        V_i, _ = V_and_dV(phi_e)
        lnH_i = np.log(np.sqrt(V_i / (3.0 - 0.5 * pi_e**2)))
        N_mid = min(N_0 - 15.0, N_eq + 8.0)
        sol1 = solve_ivp(ode_grad, [0.0, N_mid], [phi_e, pi_e, lnH_i], rtol=rtol, atol=rtol * 1e-2, method="DOP853", max_step=ms_use)
        phi_frz = float(sol1.y[0, -1])
        sol2 = solve_ivp(ode_grad, [N_mid, N_0], sol1.y[:, -1], rtol=rtol, atol=rtol * 1e-2, method="DOP853", dense_output=True)
        bounces = int(np.sum(np.diff(np.sign(sol1.y[0])) != 0) + np.sum(np.diff(np.sign(sol2.y[0])) != 0))
        max_c = 0.0
    elif reheat_mode == "instantaneous":
        # Pure scalar field until rho_phi = rho_rad_eq, then instantaneous radiation turn-on with continuous phi_dot
        V_i, _ = V_and_dV(phi_e)
        lnH_i = np.log(np.sqrt(V_i / (3.0 - 0.5 * pi_e**2)))
        def ode1(N_ef, Y):
            phi, pi, lnH = Y
            V, dV = V_and_dV(phi)
            H2 = np.exp(2.0 * np.clip(lnH, -350.0, 100.0))
            tp = V / H2
            return [pi, -tp * pi - dV / H2, -3.0 + tp]
        def ev1(N_ef, Y):
            return 2.0 * Y[2] + np.log(3.0) - np.log(rho_rad_eq)
        ev1.terminal = True; ev1.direction = -1
        sol_p1 = solve_ivp(ode1, [0.0, N_eq + 6.0], [phi_e, pi_e, lnH_i], events=ev1,
                           rtol=rtol, atol=rtol * 1e-2, method="DOP853", max_step=ms_use)
        N_eq = float(sol_p1.t_events[0][0])
        phi_eq, pi_eq, lnH_eq = sol_p1.y_events[0][0]
        N_0 = N_eq + ln_a0_aeq
        ode = make_ode(N_0)
        N_mid = min(N_0 - 15.0, N_eq + 8.0)
        sol1 = solve_ivp(ode, [N_eq, N_mid], [phi_eq, pi_eq / np.sqrt(2.0), lnH_eq + 0.5 * np.log(2.0)],
                         rtol=rtol, atol=rtol * 1e-2, method="DOP853", max_step=ms_use)
        sol2 = solve_ivp(ode, [N_mid, N_0], sol1.y[:, -1], rtol=rtol, atol=rtol * 1e-2, method="DOP853", dense_output=True)
        bounces = int(np.sum(np.diff(np.sign(sol_p1.y[0])) != 0) + np.sum(np.diff(np.sign(sol1.y[0])) != 0))
        phi_frz = float(sol1.y[0, -1])
        max_c = 0.0
    else:
        if N_eq > 0.05:
            for _ in range(5):
                N_0 = N_eq + ln_a0_aeq
                ode = make_ode(N_0)
                rr_i = (rho_r0_cg * np.exp(4.0 * N_0)) if reheat_mode == "const_gstar" else sm_rhor_fast(N_0)[0]
                rm_i = rho_m0 * np.exp(3.0 * N_0); V_i, _ = V_and_dV(phi_e)
                lnH_i = np.log(np.sqrt((rr_i + rm_i + V_i) / (3.0 - 0.5 * pi_e**2)))
                def ev_eq(N_ef, Y):
                    V, _ = V_and_dV(Y[0])
                    return np.log((0.5 * np.exp(2.0 * Y[2]) * Y[1]**2 + V) / rho_rad_eq)
                ev_eq.terminal = True; ev_eq.direction = -1
                sol_eq = solve_ivp(ode, [0.0, N_eq + 6.0], [phi_e, pi_e, lnH_i], events=ev_eq,
                                   rtol=neq_rtol, atol=neq_rtol * 1e-2, method="DOP853", max_step=ms_use)
                if len(sol_eq.t_events[0]) == 0:
                    N_eq += 2.0; continue
                N_eq_new = float(sol_eq.t_events[0][0])
                if abs(N_eq_new - N_eq) < 1e-5:
                    N_eq = N_eq_new; break
                N_eq = N_eq_new
        N_0 = N_eq + ln_a0_aeq
        ode = make_ode(N_0)
        rr_i = (rho_r0_cg * np.exp(4.0 * N_0)) if reheat_mode == "const_gstar" else sm_rhor_fast(N_0)[0]
        rm_i = rho_m0 * np.exp(3.0 * N_0); V_i, _ = V_and_dV(phi_e)
        lnH_i = np.log(np.sqrt((rr_i + rm_i + V_i) / (3.0 - 0.5 * pi_e**2)))
        N_mid = min(N_0 - 15.0, N_eq + 8.0)
        sol1 = solve_ivp(ode, [0.0, N_mid], [phi_e, pi_e, lnH_i], rtol=rtol, atol=rtol * 1e-2, method="DOP853", max_step=ms_use)
        phi_frz = float(sol1.y[0, -1])
        sol2 = solve_ivp(ode, [N_mid, N_0], sol1.y[:, -1], rtol=rtol, atol=rtol * 1e-2, method="DOP853", dense_output=True)
        bounces = int(np.sum(np.diff(np.sign(sol1.y[0])) != 0) + np.sum(np.diff(np.sign(sol2.y[0])) != 0))
        max_c = 0.0
        if check_constraint:
            for ts, ys in [(sol1.t, sol1.y), (sol2.t, sol2.y)]:
                for k in range(0, len(ts), max(1, len(ts) // 100)):
                    zln = N_0 - ts[k]
                    rr, _ = sm_rhor_fast(zln); rm = rho_m0 * np.exp(3.0 * zln); V, _ = V_and_dV(ys[0, k])
                    H2 = np.exp(2.0 * ys[2, k])
                    c_err = abs((rr + rm + V + 0.5 * H2 * ys[1, k]**2) / (3.0 * H2) - 1.0)
                    if c_err > max_c: max_c = c_err

    phi0, pi0, lnH0 = sol2.y[0, -1], sol2.y[1, -1], sol2.y[2, -1]
    V0, _ = V_and_dV(phi0); H2_0 = np.exp(2.0 * lnH0); K0 = 0.5 * H2_0 * pi0**2
    w0 = (K0 - V0) / (K0 + V0); Ode0 = (K0 + V0) / (3.0 * H2_0)
    phc, pic, lnHc = sol2.sol(N_0 - np.log(1091.0))
    Vc, _ = V_and_dV(phc); H2c = np.exp(2.0 * lnHc)
    Odec = (0.5 * H2c * pic**2 + Vc) / (3.0 * H2c)
    z_tab = np.concatenate([[0.0], np.geomspace(1e-3, 1500.0, 120)])
    fde_tab = []
    for z in z_tab:
        ph, pi, lnH = sol2.sol(N_0 - np.log1p(z))
        V, _ = V_and_dV(ph)
        fde_tab.append((0.5 * np.exp(2.0 * lnH) * pi**2 + V) / (K0 + V0))
    cs_fde = CubicSpline(np.log1p(z_tab), np.log(np.maximum(fde_tab, 1e-300)))
    dchi2 = fit_chi2_fde_fast(lambda z: np.exp(cs_fde(np.log1p(z)))) - chi2_lcdm
    return dict(
        N_eq=float(N_eq), phi_frz_N=float(phi_frz / N_scale), phi0_N=float(phi0 / N_scale),
        w0=float(w0), Ode0=float(Ode0), Ode_cmb=float(Odec), dchi2=float(dchi2),
        bounces=bounces, max_constraint_err=float(max_c),
    )

def evolve_late_time_exp_hilltop(n, N_scale, c_val, phi_f, Om0=0.3002, Or0=8.95e-5, rtol=1e-10):
    """Exact late-time Klein-Gordon + Friedmann ODE from z=1e6 to z=0 for Exponential Hilltop QI,
    returning exact ODE f_DE(z) = rho_phi(z)/rho_phi(0) for exact DESI DR2 + CMB likelihood!"""
    Ode0_target = 1.0 - Om0 - Or0
    N_start = -np.log(1.0 + 1e6)

    def dv_v(phi):
        x = phi / N_scale
        return -(2.0 * n * c_val / N_scale) * x**(2 * n - 1) / (1.0 + x**(2 * n))**2

    def integrate_for_vde(ln_vde_hat):
        def ode(N_ef, Y):
            phi, pi = Y
            if abs(pi) > 2.44: pi = np.sign(pi) * 2.44
            rho_bg = Om0 * np.exp(-3.0 * N_ef) + Or0 * np.exp(-4.0 * N_ef)
            V_hat = np.exp(min(ln_vde_hat + c_val / (1.0 + (phi / N_scale)**(2 * n)), 650.0))
            E2 = (rho_bg + V_hat) / (1.0 - pi**2 / 6.0)
            Hp_H = -(1.5 * Om0 * np.exp(-3.0 * N_ef) + 2.0 * Or0 * np.exp(-4.0 * N_ef)) / E2 - 0.5 * pi**2
            dpi = -(3.0 + Hp_H) * pi - (3.0 * V_hat / E2) * dv_v(phi)
            return [pi, dpi]
        sol = solve_ivp(ode, [N_start, 0.0], [phi_f, 0.0], rtol=rtol, atol=rtol * 1e-2, method="Radau", dense_output=True)
        phi0, pi0 = sol.y[0, -1], sol.y[1, -1]
        V0_hat = np.exp(min(ln_vde_hat + c_val / (1.0 + (phi0 / N_scale)**(2 * n)), 650.0))
        E2_0 = (Om0 + Or0 + V0_hat) / (1.0 - pi0**2 / 6.0)
        return E2_0, sol

    ex_f = c_val / (1.0 + (phi_f / N_scale)**(2 * n))
    ln_guess = np.log(Ode0_target) - ex_f
    lo, hi = ln_guess - 2.0, min(ln_guess + 80.0, 2.0)
    while integrate_for_vde(lo)[0] > 1.0:
        lo -= 10.0
        if lo < -400.0: return None
    while integrate_for_vde(hi)[0] < 1.0:
        hi += 10.0
        if hi > 50.0: return None
    ln_vde_sol = brentq(lambda lv: integrate_for_vde(lv)[0] - 1.0, lo, hi, xtol=1e-7)
    _, sol = integrate_for_vde(ln_vde_sol)

    def eval_at_z(z):
        Nv = -np.log(1.0 + z)
        ph, pi = sol.sol(Nv)
        rho_bg = Om0 * (1.0 + z)**3 + Or0 * (1.0 + z)**4
        Vh = np.exp(min(ln_vde_sol + c_val / (1.0 + (ph / N_scale)**(2 * n)), 650.0))
        E2 = (rho_bg + Vh) / (1.0 - pi**2 / 6.0)
        Kh = (pi**2 / 6.0) * E2
        return (Kh - Vh) / (Kh + Vh), (Kh + Vh) / E2, (Kh + Vh) / Ode0_target

    w0, _, _ = eval_at_z(0.0)
    _, Ode_cmb, _ = eval_at_z(1090.0)
    z_fit = np.linspace(0.0, 2.0, 41)
    w_fit = np.array([eval_at_z(z)[0] for z in z_fit])
    a_fit = 1.0 / (1.0 + z_fit)
    w0_cpl, wa_cpl = np.linalg.lstsq(np.column_stack([np.ones_like(a_fit), 1.0 - a_fit]), w_fit, rcond=None)[0]
    # Precompute smooth C^2 log-log CubicSpline for f_DE(z) = rho_phi(z)/rho_phi(0) up to z=1500
    z_tab = np.concatenate([[0.0], np.geomspace(1e-3, 1500.0, 120)])
    fde_tab = np.array([eval_at_z(z)[2] for z in z_tab])
    cs_log_fde = CubicSpline(np.log1p(z_tab), np.log(np.maximum(fde_tab, 1e-300)))
    def fde_exact(z):
        return float(np.exp(cs_log_fde(np.log1p(z))))
    return dict(w0=float(w0), w0_cpl=float(w0_cpl), wa_cpl=float(wa_cpl), Ode_cmb=float(Ode_cmb), fde_exact=fde_exact)


# ==============================================================================
# 6. MAIN ANALYSIS PIPELINE
# ==============================================================================
def main():
    t0 = time.time()
    out_dir = os.path.dirname(os.path.abspath(__file__))
    summary = {"constants": {"RHO_DE_MPL4": RHO_DE_MPL4, "T_BBN_GEV": T_BBN_GEV}}

    print("=" * 78)
    print("PC-000111: JOINT EARLY- & LATE-UNIVERSE TEST OF QUINTESSENTIAL INFLATION")
    print("=" * 78)

    # [A] Theorem 2 + Direct Bogoliubov Transfer Verification
    print("\n[A] THEOREM 2: UNIVERSAL STIFF-EOS N_* CEILING & BOGOLIUBOV ODE CHECK")
    bog_checks = {}
    for w in [0.5, 0.6, 0.92, 1.0]:
        c_num, c_ana = bogoliubov_stiff_check(w, kr=40.0)
        bog_checks[str(w)] = {"C_bogoliubov_k40": c_num, "C_analytic_hankel": c_ana, "ratio": c_num / c_ana}
        print(f"  Bogoliubov ODE w={w:4.2f} (k/k_eq=40): C_num={c_num:.5f} vs C_analytic={c_ana:.5f} (ratio={c_num/c_ana:.5f})")
    ceilings = {}
    for w in [0.5, 0.6, 0.92, 0.96, 1.0]:
        ceilings[str(w)] = {}
        for dneff in [DNEFF_ACT_BBN_95, 0.17, 0.29]:
            N1, N2, T1, _ = universal_Nstar_ceiling(w, dneff, g_star=106.75, H_ratio_star_end=1.0)
            N10, _, _, _ = universal_Nstar_ceiling(w, dneff, g_star=106.75, H_ratio_star_end=10.0)
            key = f"{dneff:.4f}" if dneff < 0.15 else f"{dneff:.2f}"
            ceilings[str(w)][key] = {
                "N_H1e-5": N1, "N_H1e-10": N2, "diff_H": abs(N1 - N2),
                "N_Hratio10": N10, "diff_ln10": abs((N10 - N1) - np.log(10.0)),
                "Treh_H1e-5_GeV": T1,
            }
            if dneff < 0.20:
                print(f"  w={w:4.2f}, dNeff<{dneff:.4f}: N_*^univ={N1:.4f} (|dH|={abs(N1-N2):.2e}, |N(10)-N(1)-ln10|={abs((N10-N1)-np.log(10.0)):.2e}), T_reh^min(H=1e-5)={T1:.2e} GeV")
    summary["theorem2_universal_Nstar_ceilings"] = ceilings
    summary["bogoliubov_ode_verification"] = bog_checks

    # [B] Theorem 1: Exponential Plateau Quasi-Kination Virial EOS (incl. exact O(alpha^-2) wall curvature) + Direct Box ODE
    print(f"\n[B] THEOREM 1: EXPONENTIAL PLATEAU QUASI-KINATION VIRIAL <w> (c_curv={C_CURV_THM1:.6f}) & DIRECT BOX ODE")
    virial_table = []
    for n in [1, 2, 3, 4]:
        for log_drop in [6, 12, 24, 48]:
            X = (254.0 / (log_drop * np.log(10.0)) - 1.0) ** (1.0 / (2 * n))
            X2n = X**(2 * n)
            alpha = 2.0 * n * 254.0 * X2n / (1.0 + X2n)**2
            beta_over_alpha = 2.0 * n * (1.0 - X2n) / (1.0 + X2n) - 1.0
            w_gl = virial_w_exp_plateau_fast(X, n, 254.0)
            w_th_flat = 1.0 - 4.0 / alpha + 8.0 * np.log(2.0) / (alpha**2)
            w_th_full = 1.0 - 4.0 / alpha + (8.0 * np.log(2.0) + C_CURV_THM1 * beta_over_alpha) / (alpha**2)
            virial_table.append({
                "n": n, "log10_rho_Vinf": -log_drop, "Phi_over_N": X, "alpha": alpha,
                "beta_over_alpha": beta_over_alpha, "w_exact": w_gl,
                "w_theorem1_flat": w_th_flat, "w_theorem1_full": w_th_full,
                "err_flat": w_th_flat - w_gl, "err_full": w_th_full - w_gl,
                "w_monomial_MS25": (n - 1.0) / (n + 1.0)
            })
            if log_drop in (12, 48):
                print(f"  n={n}, rho/Vinf=1e-{log_drop:2d}: Phi/N={X:.3f}, alpha={alpha:6.1f}, beta/a={beta_over_alpha:+.3f}, w_exact={w_gl:.5f}, w_Thm1(full)={w_th_full:.5f} (err={w_th_full-w_gl:+.2e}, flat_err={w_th_flat-w_gl:+.2e})")
    box_ode = direct_box_ode_check(n=1, N_par=0.1, c_par=254.0)
    for row in box_ode:
        print(f"  Direct Klein-Gordon ODE (n=1, N=0.1, dN={row['dN_bin']}): bounces={row['bounces']}, w_ODE={row['w_ODE']:.4f} vs w_virial={row['w_virial']:.4f}, w_Thm1={row['w_Thm1']:.4f}")
    summary["theorem1_exp_plateau_virial"] = virial_table
    summary["theorem1_direct_box_ode"] = box_ode

    # [C] Benchmarks: Alpha-Attractor Exp-Model-II (2605.00735) & Peebles-Vilenkin (9810509)
    print("\n[C] BENCHMARK VALIDATION: ALPHA-ATTRACTOR (2605.00735) & PEEBLES-VILENKIN (9810509)")
    bench = {}
    logT_grid = np.linspace(np.log10(T_BBN_GEV), 15.0, 64)
    for alpha_aa in [1.0 / 3.0, 1.0, 7.0 / 3.0, 4.0]:
        traj = build_self_consistent_trajectory("alpha_attractor", 1, alpha_aa, c_init=126.6)
        best_017, best_013 = None, None
        for logT in logT_grid:
            r = match_Treh_on_trajectory(traj, 10.0**logT)
            if r is None: continue
            if r["dneff_gw"] <= 0.17 and (best_017 is None or r["ns"] > best_017["ns"]): best_017 = r
            if r["dneff_gw"] <= DNEFF_ACT_BBN_95 and (best_013 is None or r["ns"] > best_013["ns"]): best_013 = r
        bench[f"alpha_{alpha_aa:.3f}"] = {
            "ns_max_017": best_017["ns"], "r_017": best_017["r"], "Nstar_017": best_017["N_star"],
            "ln_Hstar_Hend_017": float(np.log(best_017["H_star"] / best_017["H_end"])), "Treh_min_017": best_017["T_reh_GeV"],
            "ns_max_strict95": best_013["ns"], "r_strict95": best_013["r"], "Nstar_strict95": best_013["N_star"], "Treh_min_strict95": best_013["T_reh_GeV"],
        }
        print(f"  alpha-attractor alpha={alpha_aa:.3f}: max ns(dNeff<0.17)={best_017['ns']:.5f} (strict<0.1374: {best_013['ns']:.5f}, N*={best_017['N_star']:.2f}, ln(H*/He)={np.log(best_017['H_star']/best_017['H_end']):.3f}, r={best_017['r']:.4e}, Treh_min={best_017['T_reh_GeV']:.2e} GeV)")
    traj_pv = build_self_consistent_trajectory("peebles_vilenkin", 1, 1.0)
    r_pv = match_Treh_on_trajectory(traj_pv, 1e9)
    bench["peebles_vilenkin_Treh1e9"] = {"ns": r_pv["ns"], "r": r_pv["r"], "N_star": r_pv["N_star"], "dneff_gw": r_pv["dneff_gw"]}
    print(f"  Peebles-Vilenkin (T_reh=1e9 GeV): ns={r_pv['ns']:.5f}, r={r_pv['r']:.4f} (>>0.038 excluded), N*={r_pv['N_star']:.2f}, dNeff={r_pv['dneff_gw']:.3e}")
    summary["benchmarks"] = bench

    # [D] Systematic Joint Scan of ALL 4 Mishra-Sahni (EPJC 2025) Families (with realistic SM g_*(T))
    print("\n[D] SYSTEMATIC JOINT TEST OF ALL 4 MISHRA-SAHNI (EPJC 2025) FAMILIES (WITH SM g_*(T))")
    families_summary = {}

    def evaluate_family(fam_key, n_list, scale_grid, T_grid=logT_grid):
        fam_res = {}
        for n in n_list:
            pts = []
            for sc in scale_grid:
                traj = build_self_consistent_trajectory(fam_key, n, sc)
                if traj is None: continue
                for logT in T_grid:
                    r = match_Treh_on_trajectory(traj, 10.0**logT)
                    if r is not None:
                        pts.append((sc, 10.0**logT, r))
            if not pts:
                fam_res[str(n)] = {"viable": False, "note": "no valid slow-roll inflation exit"}
                print(f"  {fam_key:12s} n={n}: NO VALID INFLATIONARY SOLUTIONS (exact analytical no-go)")
                continue
            ds_out = {}
            for dname, dcfg in OBS_DATASETS.items():
                ok_cons = [p for p in pts if p[2]["r"] <= dcfg["r_max95"] and p[2]["dneff_gw"] <= dcfg["dneff_cons"]]
                ok_str  = [p for p in pts if p[2]["r"] <= dcfg["r_max95"] and p[2]["dneff_gw"] <= dcfg["dneff_max95"]]
                if not ok_cons:
                    ds_out[dname] = {"ns_max_cons": None, "viable_2sig_cons": False}
                    continue
                bp = max(ok_cons, key=lambda p: p[2]["ns"])
                bp_s = max(ok_str, key=lambda p: p[2]["ns"]) if ok_str else bp
                v1 = [p for p in ok_cons if abs(p[2]["ns"] - dcfg["ns_mean"]) <= 1.0 * dcfg["ns_sig"]]
                v2 = [p for p in ok_cons if abs(p[2]["ns"] - dcfg["ns_mean"]) <= 2.0 * dcfg["ns_sig"]]
                v1s = [p for p in ok_str if abs(p[2]["ns"] - dcfg["ns_mean"]) <= 1.0 * dcfg["ns_sig"]]
                v2s = [p for p in ok_str if abs(p[2]["ns"] - dcfg["ns_mean"]) <= 2.0 * dcfg["ns_sig"]]
                min_z = min(abs(p[2]["ns"] - dcfg["ns_mean"]) / dcfg["ns_sig"] for p in ok_cons)
                min_zs = min(abs(p[2]["ns"] - dcfg["ns_mean"]) / dcfg["ns_sig"] for p in ok_str) if ok_str else None
                ds_out[dname] = {
                    "ns_max_cons": bp[2]["ns"], "ns_max_strict": bp_s[2]["ns"],
                    "best_scale": bp[0], "best_Treh_GeV": bp[1], "best_Nstar": bp[2]["N_star"],
                    "best_r": bp[2]["r"], "best_wbar": bp[2]["w_bar"], "best_dneff": bp[2]["dneff_gw"],
                    "min_ns_sigma_cons": min_z, "min_ns_sigma_strict": min_zs,
                    "viable_1sig_cons": len(v1) > 0, "viable_2sig_cons": len(v2) > 0,
                    "viable_1sig_strict": len(v1s) > 0, "viable_2sig_strict": len(v2s) > 0,
                    "scale_range_1sig": [min(p[0] for p in v1), max(p[0] for p in v1)] if v1 else None,
                    "Treh_range_1sig": [min(p[1] for p in v1), max(p[1] for p in v1)] if v1 else None,
                    "scale_range_2sig": [min(p[0] for p in v2), max(p[0] for p in v2)] if v2 else None,
                    "Treh_range_2sig": [min(p[1] for p in v2), max(p[1] for p in v2)] if v2 else None,
                }
            # For KKLT Hilltop, compute EXACT continuous brentq root M_crit(n) where phi_f(M, T_BBN) = N_req(M)!
            if fam_key == "kklt_hilltop" and n >= 2:
                def kklt_wing_gap(log10M):
                    M_try = 10.0**log10M
                    tr_m = build_self_consistent_trajectory("kklt_hilltop", n, M_try)
                    if tr_m is None:
                        return None
                    r_m = match_Treh_on_trajectory(tr_m, T_BBN_GEV)
                    if r_m is None:
                        return None
                    g_s = sm_gstar(T_BBN_GEV)
                    rho_rad_eq = (np.pi**2 / 30.0) * g_s * (T_BBN_GEV / MPL_GEV)**4
                    ln_a_eq = (1.0 / 6.0) * np.log(r_m["rho_end"] / rho_rad_eq)
                    phi_f = r_m["phi_e"] + np.sqrt(6.0) * np.arcsinh(np.exp(ln_a_eq))
                    return np.log(r_m["N_req"] / phi_f), r_m, phi_f
                # Scan downward from log10M = -2.0 in steps of 0.5 to bracket where N_req/phi_f crosses 1
                # while V_inf^(1/4) remains above T_BBN (i.e. kklt_wing_gap returns a valid tuple).
                hi_cand, lo_cand = None, None
                prev_lm, prev_g = None, None
                for lm in np.linspace(-2.0, -22.0, 41):
                    g_val = kklt_wing_gap(lm)
                    if g_val is None:
                        # Validity boundary between prev_lm and lm: check finely for a root just above V_inf^(1/4)=T_BBN
                        if prev_lm is not None and prev_g is not None and prev_g[0] > 0.0:
                            for lm_f in np.linspace(prev_lm, lm, 21)[1:]:
                                gf = kklt_wing_gap(lm_f)
                                if gf is None:
                                    break
                                if gf[0] <= 0.0:
                                    hi_cand, lo_cand = prev_lm, lm_f
                                    break
                                prev_lm, prev_g = lm_f, gf
                        break
                    if g_val[0] <= 0.0:
                        hi_cand = prev_lm if prev_lm is not None else -2.0
                        lo_cand = lm
                        break
                    prev_lm, prev_g = lm, g_val
                if lo_cand is not None and hi_cand is not None:
                    logM_crit = brentq(lambda lm: kklt_wing_gap(lm)[0], lo_cand, hi_cand, xtol=1e-6)
                    _, r_crit, phif_crit = kklt_wing_gap(logM_crit)
                    ds_out["de_wing_reachable"] = {
                        "reachable": True, "M_crit_Mpl": 10.0**logM_crit,
                        "N_req_at_Mcrit": float(r_crit["N_req"]), "phi_f_at_Mcrit": float(phif_crit),
                        "Nstar_max": float(r_crit["N_star"]), "ns_max": float(r_crit["ns"]),
                        "r_at_Mcrit": float(r_crit["r"]), "V_inf_14_GeV": float((r_crit["V_scale"]**0.25) * MPL_GEV),
                        "Treh_GeV": T_BBN_GEV,
                        "planck_sigma": abs(r_crit["ns"] - 0.9649) / 0.0042,
                        "pact_lb_sigma": abs(r_crit["ns"] - 0.9743) / 0.0034,
                    }
                else:
                    # Record exact lowest valid M just before V_inf^(1/4) drops below T_BBN
                    note_extra = ""
                    if prev_g is not None:
                        note_extra = f" (min valid M={10.0**prev_lm:.2e} M_Pl has N_req/phi_f={np.exp(prev_g[0]):.2f} > 1)"
                    ds_out["de_wing_reachable"] = {
                        "reachable": False,
                        "min_valid_M_Mpl": float(10.0**prev_lm) if prev_lm is not None else None,
                        "min_Nreq_over_phif": float(np.exp(prev_g[0])) if prev_g is not None else None,
                        "note": "V_inf^(1/4) drops below T_BBN before phi_f >= N_req" + note_extra,
                    }
            fam_res[str(n)] = ds_out
            ad, pd = ds_out["P_ACT_LB_BK18"], ds_out["Planck_BK18"]
            print(
                f"  {fam_key:12s} n={n}: max_ns(dNeff<0.17)={ad['ns_max_cons']:.5f} (strict<0.1374: {ad['ns_max_strict']:.5f}, N*={ad['best_Nstar']:.2f}, w_bar={ad['best_wbar']:.3f}, r={ad['best_r']:.2e}) | "
                f"P-ACT-LB min_z={ad['min_ns_sigma_cons']:.2f}sig (1s={ad['viable_1sig_cons']}, 2s={ad['viable_2sig_cons']}) | "
                f"Planck 2s={pd['viable_2sig_cons']}"
            )
            if ad["viable_1sig_cons"]:
                print(f"      -> P-ACT-LB 1sig island: scale in [{ad['scale_range_1sig'][0]:.3e}, {ad['scale_range_1sig'][1]:.3e}] M_Pl, T_reh in [{ad['Treh_range_1sig'][0]:.2e}, {ad['Treh_range_1sig'][1]:.2e}] GeV")
            if fam_key == "kklt_hilltop" and "de_wing_reachable" in ds_out:
                dw = ds_out["de_wing_reachable"]
                if dw.get("reachable"):
                    print(f"      -> KKLT-Hilltop EXACT brentq M_crit={dw['M_crit_Mpl']:.3e} M_Pl (phi_f=N_req={dw['phi_f_at_Mcrit']:.2f}, V_inf^1/4={dw['V_inf_14_GeV']:.2e} GeV): max_ns={dw['ns_max']:.5f} (N*={dw['Nstar_max']:.2f}) -> Planck {dw['planck_sigma']:.2f}sig, P-ACT-LB {dw['pact_lb_sigma']:.2f}sig!")
                else:
                    print(f"      -> KKLT-Hilltop DE wing reachable (phi_f>=N_req): NONE ({dw['note']})")
        return fam_res

    families_summary["kklt_plateau"] = evaluate_family("kklt_plateau", [1, 2, 3, 4], np.geomspace(1e-3, 12.0, 24))
    families_summary["exp_plateau"]  = evaluate_family("exp_plateau",  [1, 2, 3, 4], np.geomspace(1e-3, 8.0, 24))
    families_summary["exp_hilltop"]  = evaluate_family("exp_hilltop",  [1, 2, 3, 4], np.geomspace(0.5, 100.0, 24))
    families_summary["kklt_hilltop"] = evaluate_family(
        "kklt_hilltop", [1, 2, 3, 4], np.concatenate([np.geomspace(1e-18, 1e-2, 12), np.geomspace(0.05, 3.8, 14)])
    )
    summary["families"] = families_summary

    # [D2] Quantitative Comparison with Known D-Brane / KKLTI Polynomial-Attractor & Hilltop-Attractor Predictions
    print("\n[D2] COMPARISON WITH KNOWN D-BRANE / KKLTI POLYNOMIAL-ATTRACTOR PREDICTIONS")
    kklti_comp = []
    for fam in ["kklt_plateau", "exp_plateau"]:
        for n in [1, 2, 3, 4]:
            d = families_summary[fam][str(n)]["P_ACT_LB_BK18"]
            N_b, Ns, ns_ex, r_ex = d["best_scale"], d["best_Nstar"], d["ns_max_cons"], d["best_r"]
            if fam == "exp_plateau":
                tr_c = build_self_consistent_trajectory(fam, n, N_b)
                mu_eff = float((tr_c.c_val ** (1.0 / (2.0 * n))) * N_b)
            else:
                mu_eff = float(N_b)
            ns_k = float(kklti_attractor_ns(n, Ns))
            r_k = float(kklti_attractor_r(n, mu_eff, Ns))
            rec = {
                "family": fam, "n": n, "N_best_Mpl": float(N_b), "mu_eff_Mpl": mu_eff,
                "N_star": float(Ns), "ns_exact": float(ns_ex), "ns_KKLTI": ns_k,
                "diff_ns": float(ns_ex - ns_k), "r_exact": float(r_ex), "r_KKLTI": r_k,
                "r_ratio": float(r_ex / r_k), "p_coeff": float((2.0 * n + 1.0) / (n + 1.0)),
            }
            kklti_comp.append(rec)
            print(f"  {fam:12s} n={n}: mu_eff={mu_eff:6.3f}, N*={Ns:5.2f} | ns_exact={ns_ex:.5f} vs KKLTI={ns_k:.5f} (diff={ns_ex-ns_k:+.2e}) | r/r_KKLTI={r_ex/r_k:.4f}")
    hill_comp = []
    for fam in ["exp_hilltop", "kklt_hilltop"]:
        for n in [2, 3, 4]:
            d = families_summary[fam][str(n)]["P_ACT_LB_BK18"]
            Ns, ns_ex = d["best_Nstar"], d["ns_max_cons"]
            ns_h = float(hilltop_attractor_ns(n, Ns))
            hill_comp.append({
                "family": fam, "n": n, "N_star": float(Ns), "ns_exact": float(ns_ex),
                "ns_hilltop_attr": ns_h, "diff_ns": float(ns_ex - ns_h),
                "p_coeff": float((2.0 * n - 1.0) / (n - 1.0)),
            })
    summary["attractor_comparison"] = {"plateau_kklti": kklti_comp, "hilltop_smallfield": hill_comp}

    # [E] Late-Time Exact ODE Dark Energy & Exact-E(z) DESI DR2 + Compressed CMB Fit
    print("\n[E] LATE-TIME EXACT ODE DARK ENERGY & EXACT-E(z) DESI DR2 + COMPRESSED CMB FIT")
    def chi2_with_fde(params, fde_func):
        h, ob, obc = params
        if h < 0.45 or h > 0.90 or ob < 0.015 or obc < 0.08: return 1e12
        Or_low = OMEGA_GAMMA_H2 * (1.0 + (N_EFF_SM - 1.0) * (7.0/8.0) * (4.0/11.0)**(4.0/3.0)) / (h*h)
        Om = (obc + OMEGA_NU_H2) / (h*h)
        Ode = 1.0 - Om - Or_low
        if Ode <= 0.05: return 1e12
        def EoZ(z):
            f_nu = np.sqrt(1.0 + (0.00880 * (1.0 + z))**2)
            return np.sqrt(max(1e-30, (obc/h**2)*(1+z)**3 + (OMEGA_NU_H2/h**2)*f_nu*(1+z)**3 + Or_low*(1+z)**4 + Ode*fde_func(z)))
        return chi2_desi_cmb_from_EoZ(h, ob, obc, EoZ)

    def fde_cpl(w0, wa):
        return lambda z: (1.0 / (1.0 + z))**(-3.0 * (1.0 + w0 + wa)) * np.exp(-3.0 * wa * (z / (1.0 + z)))

    fit_lcdm = minimize(lambda p: chi2_with_fde(p, lambda z: 1.0), [0.684, 0.0223, 0.142], method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-6})
    fit_w0wa = minimize(lambda p: chi2_with_fde(p[:3], fde_cpl(p[3], p[4])), [0.64, 0.0222, 0.142, -0.45, -1.65], method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-6, "maxiter": 4000})
    chi2_lcdm, chi2_w0wa = float(fit_lcdm.fun), float(fit_w0wa.fun)
    print(f"  LCDM (w = -1 benchmark): chi2 = {chi2_lcdm:.3f} (h={fit_lcdm.x[0]:.4f}, Om={(fit_lcdm.x[2]+OMEGA_NU_H2)/fit_lcdm.x[0]**2:.4f})")
    print(f"  w0waCDM: chi2 = {chi2_w0wa:.3f}, Delta_chi2 = {chi2_w0wa - chi2_lcdm:.3f} (DESI DR2 Table 6 = -8.0), w0={fit_w0wa.x[3]:.3f}, wa={fit_w0wa.x[4]:.3f}")

    late_exp_hill = []
    for n, N_s in [(3, 10.0), (3, 15.0), (3, 20.0), (3, 25.0), (4, 15.0), (4, 20.0), (4, 25.0), (4, 30.0)]:
        traj = build_self_consistent_trajectory("exp_hilltop", n, N_s)
        for Treh in [1e7, 1e9, 1e11]:
            r_inf = match_Treh_on_trajectory(traj, Treh)
            if r_inf is None: continue
            g_s = sm_gstar(Treh)
            rho_rad_eq = (np.pi**2 / 30.0) * g_s * (Treh / MPL_GEV)**4
            ln_a_eq = (1.0 / 6.0) * np.log(r_inf["rho_end"] / rho_rad_eq)
            phi_f = r_inf["phi_e"] + np.sqrt(6.0) * np.arcsinh(np.exp(ln_a_eq))
            lt = evolve_late_time_exp_hilltop(n, N_s, traj.c_val, phi_f)
            if lt is None: continue
            # Exact ODE E(z) DESI DR2 + CMB fit!
            fit_ex = minimize(lambda p: chi2_with_fde(p, lt["fde_exact"]), fit_lcdm.x, method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-5})
            dchi2 = float(fit_ex.fun) - chi2_lcdm
            rec = {
                "n": n, "N": N_s, "Treh_GeV": Treh, "phi_f": float(phi_f), "dneff_gw": float(r_inf["dneff_gw"]),
                "ns": float(r_inf["ns"]), "w0": lt["w0"], "w0_cpl": lt["w0_cpl"], "wa_cpl": lt["wa_cpl"],
                "Ode_cmb": lt["Ode_cmb"], "dchi2_exactODE_vs_LCDM": dchi2
            }
            late_exp_hill.append(rec)
            print(f"  Exp-Hilltop n={n} N={N_s:4.1f} Treh=1e{int(np.log10(Treh)):2d}: phi_f={phi_f:5.2f}, w0={lt['w0']:.4f}, CPL=({lt['w0_cpl']:.3f},{lt['wa_cpl']:.3f}), Ode(CMB)={lt['Ode_cmb']:.2e}, dchi2_exact={dchi2:+.3f}")

    kklt_hill_de = []
    for n, M_s, Treh in [(2, 0.5, 1e7), (3, 0.5, 1e7), (4, 0.5, 1e7), (4, 1e-10, 1e4), (4, 1e-10, 5.13e-3)]:
        traj = build_self_consistent_trajectory("kklt_hilltop", n, M_s)
        if traj is None: continue
        r_kh = match_Treh_on_trajectory(traj, Treh)
        if r_kh is None: continue
        g_s = sm_gstar(Treh)
        rho_rad_eq = (np.pi**2 / 30.0) * g_s * (Treh / MPL_GEV)**4
        ln_a_eq = (1.0 / 6.0) * np.log(r_kh["rho_end"] / rho_rad_eq)
        phi_f = r_kh["phi_e"] + np.sqrt(6.0) * np.arcsinh(np.exp(ln_a_eq))
        V_at_phif = r_kh["V_scale"] / (1.0 + (phi_f / M_s)**(2 * n)) + RHO_DE_MPL4
        kklt_hill_de.append({
            "n": n, "M": M_s, "Treh_GeV": Treh, "N_req": float(r_kh["N_req"]), "phi_f": float(phi_f),
            "log10_Vphif_over_rhoDE": float(np.log10(V_at_phif / RHO_DE_MPL4)),
            "w_tracker_MD": -1.0 / (n + 1.0), "ns": float(r_kh["ns"]), "N_star": float(r_kh["N_star"])
        })
        print(f"  KKLT-Hilltop n={n} M={M_s:.1e} Treh={Treh:.1e}: N_req={r_kh['N_req']:.2e} vs phi_f={phi_f:.2f}, log10(V(phi_f)/rho_DE)={np.log10(V_at_phif/RHO_DE_MPL4):.2f}, w_tracker=-{1/(n+1):.3f}, ns={r_kh['ns']:.5f} (N*={r_kh['N_star']:.2f})")

    summary["late_time"] = {
        "chi2_lcdm": chi2_lcdm, "chi2_w0wa": chi2_w0wa, "dchi2_w0wa_vs_lcdm": chi2_w0wa - chi2_lcdm,
        "lcdm_bestfit": {"h": float(fit_lcdm.x[0]), "omega_b": float(fit_lcdm.x[1]), "omega_bc": float(fit_lcdm.x[2])},
        "w0wa_bestfit": {"h": float(fit_w0wa.x[0]), "w0": float(fit_w0wa.x[3]), "wa": float(fit_w0wa.x[4])},
        "exp_hilltop_trajectories": late_exp_hill,
        "kklt_hilltop_de_diagnostics": kklt_hill_de,
    }

    # [E2] EXACT LATE-TIME EVOLUTION OF PLATEAU MODELS (EXPONENTIAL PLATEAU & KKLT PLATEAU)
    print("\n[E2] EXACT LATE-TIME EVOLUTION OF PLATEAU MODELS TO z=0 (DESI DR2 + COMPRESSED CMB)")

    # 1. Universal inner-wall freezing-tracker attractor & exact phase-independent safe bounds N_safe(n)
    tracker_table = {}
    n_safe_summary = {}
    for n in [1, 2, 3, 4]:
        x_tr = (40.0 / (254.5 - 40.0)) ** (1.0 / (2 * n))
        rows_tr = []
        for N_s in [0.1, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.41]:
            rt = evolve_exp_plateau_from_xfrz(n, N_s, x_tr, tune_vfloor=False, chi2_lcdm=chi2_lcdm)
            rt["N_Mpl"] = N_s
            if N_s in (3.0, 4.0, 5.41):
                rt_t = evolve_exp_plateau_from_xfrz(n, N_s, x_tr, tune_vfloor=True, chi2_lcdm=chi2_lcdm)
                rt["dchi2_tuned_floor"] = rt_t["dchi2"]
                rt["w0_tuned_floor"] = rt_t["w0"]
            rows_tr.append(rt)
        tracker_table[str(n)] = rows_tr
        N_1  = float(brentq(lambda Ns: evolve_exp_plateau_from_xfrz(n, Ns, x_tr, tune_vfloor=False, chi2_lcdm=chi2_lcdm)["dchi2"] - 1.0, 0.2, 3.0, xtol=1e-3))
        N_4  = float(brentq(lambda Ns: evolve_exp_plateau_from_xfrz(n, Ns, x_tr, tune_vfloor=False, chi2_lcdm=chi2_lcdm)["dchi2"] - 4.0, 0.5, 4.0, xtol=1e-3))
        N_9  = float(brentq(lambda Ns: evolve_exp_plateau_from_xfrz(n, Ns, x_tr, tune_vfloor=False, chi2_lcdm=chi2_lcdm)["dchi2"] - 9.0, 0.8, 5.0, xtol=1e-3))
        N_4t = float(brentq(lambda Ns: evolve_exp_plateau_from_xfrz(n, Ns, x_tr, tune_vfloor=True,  chi2_lcdm=chi2_lcdm)["dchi2"] - 4.0, 0.5, 4.0, xtol=1e-3))
        n_safe_summary[str(n)] = {
            "N_safe_dchi2_1": N_1, "N_safe_dchi2_4": N_4, "N_safe_dchi2_9": N_9,
            "N_safe_dchi2_4_tuned_floor": N_4t,
        }
        print(f"  Tracker N_safe (Exp Plateau n={n}): dchi2<=1: N<={N_1:.3f}, dchi2<=4: N<={N_4:.3f} (tuned {N_4t:.3f}), dchi2<=9: N<={N_9:.3f} M_Pl")

    # 2. Critical freeze-out position x_crit(n, N) for dchi2 = 1 and 4
    xcrit_table = []
    for n, N_s in [(2, 1.5), (2, 2.0), (2, 3.0), (2, 3.66), (3, 1.5), (3, 3.0), (3, 4.0), (3, 5.41), (4, 1.5), (4, 3.0), (4, 5.41)]:
        x_edge = 254.5 ** (-1.0 / (2 * n))
        xc1 = float(brentq(lambda x: evolve_exp_plateau_from_xfrz(n, N_s, x, chi2_lcdm=chi2_lcdm)["dchi2"] - 1.0, 0.1 * x_edge, 1.5 * x_edge, xtol=1e-3))
        xc4 = float(brentq(lambda x: evolve_exp_plateau_from_xfrz(n, N_s, x, chi2_lcdm=chi2_lcdm)["dchi2"] - 4.0, 0.1 * x_edge, 1.5 * x_edge, xtol=1e-3))
        xcrit_table.append({"n": n, "N_Mpl": N_s, "x_edge": float(x_edge), "x_crit_1": xc1, "x_crit_4": xc4})

    # 3. Direct end-to-end ODE on the 5 benchmark points + T_reh phase sweep
    review_benchmarks = []
    for n_b, N_b, T_b in [(3, 4.0, 2.07e7), (3, 3.0, 2.07e7), (2, 3.0, 3.89e7), (3, 5.41, 1.65e6), (3, 4.0, 3.11e6)]:
        tr_b = build_self_consistent_trajectory("exp_plateau", n_b, N_b, rtol=1e-11)
        r_b = match_Treh_on_trajectory(tr_b, T_b)
        lt_tf = evolve_exp_plateau_end_to_end(tr_b, r_b, chi2_lcdm=chi2_lcdm, reheat_mode="two_fluid", neq_rtol=1e-10, check_constraint=True)
        lt_in = evolve_exp_plateau_end_to_end(tr_b, r_b, chi2_lcdm=chi2_lcdm, reheat_mode="instantaneous", neq_rtol=1e-10)
        lt_cg = evolve_exp_plateau_end_to_end(tr_b, r_b, chi2_lcdm=chi2_lcdm, reheat_mode="const_gstar", neq_rtol=1e-10)
        lt_gr = evolve_exp_plateau_end_to_end(tr_b, r_b, chi2_lcdm=chi2_lcdm, reheat_mode="gradual", neq_rtol=1e-10)
        x_tr_b = (40.0 / (254.5 - 40.0)) ** (1.0 / (2 * n_b))
        lt_tr = evolve_exp_plateau_from_xfrz(n_b, N_b, x_tr_b, tune_vfloor=False, chi2_lcdm=chi2_lcdm)
        lt_tr_t = evolve_exp_plateau_from_xfrz(n_b, N_b, x_tr_b, tune_vfloor=True, chi2_lcdm=chi2_lcdm)
        rec_b = {
            "n": n_b, "N_Mpl": N_b, "Treh_GeV": T_b, "ns": float(r_b["ns"]), "dneff_gw": float(r_b["dneff_gw"]),
            "two_fluid": lt_tf, "instantaneous": lt_in, "const_gstar": lt_cg, "gradual_dN1": lt_gr,
            "tracker_fixed_floor": {"w0": lt_tr["w0"], "dchi2": lt_tr["dchi2"]},
            "tracker_tuned_floor": {"w0": lt_tr_t["w0"], "dchi2": lt_tr_t["dchi2"]},
        }
        review_benchmarks.append(rec_b)
        print(
            f"  Benchmark ({n_b}, N={N_b:4.2f}, T={T_b:.2e}): two-fluid phi_frz/N={lt_tf['phi_frz_N']:+.4f}, w0={lt_tf['w0']:.4f}, dchi2={lt_tf['dchi2']:+.2f} "
            f"| instant={lt_in['dchi2']:+.2f} | const-g*={lt_cg['dchi2']:+.2f} | gradual={lt_gr['dchi2']:+.2f} | tracker={lt_tr['dchi2']:+.2f} (tuned {lt_tr_t['dchi2']:+.2f})"
        )

    # Fine T_reh phase sweep at (n=3, N=4.0) and (n=3, N=5.41) demonstrating alternating floor & tracker bands
    phase_sweeps = {}
    for label_sw, n_sw, N_sw, T_lo, T_hi in [("n3_N4p0", 3, 4.0, 1.0e6, 3.0e7), ("n3_N5p41", 3, 5.41, 6.0e5, 8.0e6)]:
        tr_sw = build_self_consistent_trajectory("exp_plateau", n_sw, N_sw, rtol=1e-10)
        sw_rows = []
        for T_sw in np.geomspace(T_lo, T_hi, 12):
            r_sw = match_Treh_on_trajectory(tr_sw, T_sw)
            lt_sw = evolve_exp_plateau_end_to_end(tr_sw, r_sw, chi2_lcdm=chi2_lcdm)
            sw_rows.append({
                "Treh_GeV": float(T_sw), "N_eq": lt_sw["N_eq"], "phi_frz_N": lt_sw["phi_frz_N"],
                "w0": lt_sw["w0"], "dchi2": lt_sw["dchi2"],
            })
        phase_sweeps[label_sw] = sw_rows
        dchi2_vals = [x["dchi2"] for x in sw_rows]
        print(f"  Phase sweep {label_sw} (T in [{T_lo:.1e}, {T_hi:.1e}]): dchi2 spans [{min(dchi2_vals):+.2f}, {max(dchi2_vals):+.2f}], pass<=4: {sum(v<=4.0 for v in dchi2_vals)}/{len(dchi2_vals)}")

    # 4. Direct end-to-end ODE spot checks at small N (0.2, 0.3 M_Pl + n=1 top 1sig edge) verifying the tracker ceiling
    smallN_checks = []
    for n_s, N_s in [(1, 0.2), (1, 0.3), (1, 0.7671717445163522), (2, 0.2), (2, 0.3), (3, 0.2), (3, 0.3), (4, 0.2), (4, 0.3)]:
        tr_s = build_self_consistent_trajectory("exp_plateau", n_s, N_s)
        r_s = match_Treh_on_trajectory(tr_s, 1e8)
        if r_s is None: continue
        lt_s = evolve_exp_plateau_end_to_end(tr_s, r_s, chi2_lcdm=chi2_lcdm)
        smallN_checks.append({"n": n_s, "N_Mpl": N_s, "Treh_GeV": 1e8, **lt_s})

    # Exact continuous r=0.038 upper edge for Exp Plateau n=1 and worst-case tracker penalty there
    logT_fine = np.linspace(np.log10(T_BBN_GEV), 15.0, 96)
    def _n1_min_r(N_try):
        tr_1 = build_self_consistent_trajectory("exp_plateau", 1, N_try)
        r_min = 1.0
        for lT in logT_fine:
            r1 = match_Treh_on_trajectory(tr_1, 10.0**lT)
            if r1 is not None and r1["dneff_gw"] <= 0.17 and r1["r"] < r_min:
                r_min = r1["r"]
        return r_min
    N_n1_r038 = float(brentq(lambda Nt: _n1_min_r(Nt) - 0.038, 0.80, 0.95, xtol=1e-4))
    tr_n1_edge = evolve_exp_plateau_from_xfrz(1, N_n1_r038, (40.0 / (254.5 - 40.0))**0.5, chi2_lcdm=chi2_lcdm)
    n1_r038_edge = {"N_r038_edge_Mpl": N_n1_r038, "tracker_w0": tr_n1_edge["w0"], "tracker_dchi2": tr_n1_edge["dchi2"]}
    print(f"  Exp Plateau n=1 exact r=0.038 edge: N={N_n1_r038:.4f} M_Pl, worst-case tracker dchi2={tr_n1_edge['dchi2']:+.4f} (w0={tr_n1_edge['w0']:.6f})")

    # 5. Recomputed Joint Early + Late-Time Viable Ranges for Exponential Plateau (n=1..4)
    # (a) Unconditional (phase-independent, N <= N_safe(n)) ranges on a fine 24x96 grid up to N_safe(n)
    # (b) Direct 2D end-to-end ODE test of ALL 1-sigma points with N > N_safe(n) on the 24x64 operating grid
    # (c) Dedicated dense 21x21 scan of n=4's 1-sigma island
    ns_lo1, ns_hi1 = 0.9743 - 0.0034, 0.9743 + 0.0034
    ns_lo2, ns_hi2 = 0.9743 - 2.0 * 0.0034, 0.9743 + 2.0 * 0.0034
    exp_plateau_joint = {}
    scale_grid_24 = np.geomspace(1e-3, 8.0, 24)

    for n in [1, 2, 3, 4]:
        N_s4 = n_safe_summary[str(n)]["N_safe_dchi2_4"]
        N_s1 = n_safe_summary[str(n)]["N_safe_dchi2_1"]
        # (a) Unconditional safe region (N <= N_safe_4 and N <= N_safe_1)
        uncond_out = {}
        for tag, N_cap in [("dchi2_le_4", N_s4), ("dchi2_le_1", N_s1)]:
            best_c, best_s = None, None
            v1_c, v1_s, v2_c = [], [], []
            for sc in np.geomspace(1e-3, N_cap, 24):
                tr_u = build_self_consistent_trajectory("exp_plateau", n, sc)
                if tr_u is None: continue
                for logT in logT_fine:
                    T_u = 10.0**logT
                    r_u = match_Treh_on_trajectory(tr_u, T_u)
                    if r_u is None or r_u["r"] > 0.038: continue
                    if r_u["dneff_gw"] <= 0.17:
                        if best_c is None or r_u["ns"] > best_c[2]["ns"]: best_c = (sc, T_u, r_u)
                        if ns_lo1 <= r_u["ns"] <= ns_hi1: v1_c.append((sc, T_u, r_u))
                        if ns_lo2 <= r_u["ns"] <= ns_hi2: v2_c.append((sc, T_u, r_u))
                    if r_u["dneff_gw"] <= DNEFF_ACT_BBN_95:
                        if best_s is None or r_u["ns"] > best_s[2]["ns"]: best_s = (sc, T_u, r_u)
                        if ns_lo1 <= r_u["ns"] <= ns_hi1: v1_s.append((sc, T_u, r_u))
            min_zc = min(abs(p[2]["ns"] - 0.9743) / 0.0034 for p in v1_c) if v1_c else abs(best_c[2]["ns"] - 0.9743) / 0.0034
            min_zs = min(abs(p[2]["ns"] - 0.9743) / 0.0034 for p in v1_s) if v1_s else abs(best_s[2]["ns"] - 0.9743) / 0.0034
            uncond_out[tag] = {
                "N_cap_Mpl": N_cap, "ns_max_cons": float(best_c[2]["ns"]), "ns_max_strict": float(best_s[2]["ns"]),
                "min_sigma_cons": float(min_zc), "min_sigma_strict": float(min_zs),
                "viable_1sig_cons": len(v1_c) > 0, "viable_1sig_strict": len(v1_s) > 0,
                "scale_range_1sig_cons": [float(min(p[0] for p in v1_c)), float(max(p[0] for p in v1_c))] if v1_c else None,
                "Treh_range_1sig_cons":  [float(min(p[1] for p in v1_c)), float(max(p[1] for p in v1_c))] if v1_c else None,
                "scale_range_1sig_strict": [float(min(p[0] for p in v1_s)), float(max(p[0] for p in v1_s))] if v1_s else None,
                "Treh_range_1sig_strict":  [float(min(p[1] for p in v1_s)), float(max(p[1] for p in v1_s))] if v1_s else None,
                "scale_range_2sig_cons": [float(min(p[0] for p in v2_c)), float(max(p[0] for p in v2_c))] if v2_c else None,
                "Treh_range_2sig_cons":  [float(min(p[1] for p in v2_c)), float(max(p[1] for p in v2_c))] if v2_c else None,
            }

        # (b) Direct 2D ODE scan on 24x64 grid for all early 1-sigma points with N > N_safe_4
        pts_early_1s, pts_safe_1s, pts_above_1s, pts_above_ok4, pts_above_ok1 = [], [], [], [], []
        worst_above = None
        for sc in scale_grid_24:
            tr_g = build_self_consistent_trajectory("exp_plateau", n, sc)
            if tr_g is None: continue
            for logT in logT_grid:
                T_g = 10.0**logT
                r_g = match_Treh_on_trajectory(tr_g, T_g)
                if r_g is None: continue
                if r_g["r"] <= 0.038 and r_g["dneff_gw"] <= 0.17 and (ns_lo1 <= r_g["ns"] <= ns_hi1):
                    pts_early_1s.append((sc, T_g, r_g))
                    if sc <= N_s4:
                        pts_safe_1s.append((sc, T_g, r_g))
                    else:
                        lt_g = evolve_exp_plateau_end_to_end(tr_g, r_g, chi2_lcdm=chi2_lcdm)
                        pts_above_1s.append((sc, T_g, r_g, lt_g))
                        if worst_above is None or lt_g["dchi2"] > worst_above["dchi2"]:
                            worst_above = {"N_Mpl": float(sc), "Treh_GeV": float(T_g), "w0": lt_g["w0"], "dchi2": lt_g["dchi2"]}
                        if lt_g["dchi2"] <= 4.0: pts_above_ok4.append((sc, T_g, r_g, lt_g))
                        if lt_g["dchi2"] <= 1.0: pts_above_ok1.append((sc, T_g, r_g, lt_g))
        all_ok4 = [(p[0], p[1], p[2]) for p in pts_safe_1s] + [(p[0], p[1], p[2]) for p in pts_above_ok4]
        grid2d_out = {
            "total_early_1sig_pts": len(pts_early_1s),
            "unconditional_safe_pts": len(pts_safe_1s),
            "above_Nsafe_pts": len(pts_above_1s),
            "above_Nsafe_pass_dchi2_4": len(pts_above_ok4),
            "above_Nsafe_pass_dchi2_1": len(pts_above_ok1),
            "above_Nsafe_frac_pass_4": float(len(pts_above_ok4) / len(pts_above_1s)) if pts_above_1s else 1.0,
            "worst_above_Nsafe": worst_above,
            "combined_scale_range_dchi2_4": [float(min(p[0] for p in all_ok4)), float(max(p[0] for p in all_ok4))] if all_ok4 else None,
            "combined_Treh_range_dchi2_4":  [float(min(p[1] for p in all_ok4)), float(max(p[1] for p in all_ok4))] if all_ok4 else None,
        }
        exp_plateau_joint[str(n)] = {"unconditional": uncond_out, "grid_24x64_end_to_end": grid2d_out}
        u4 = uncond_out["dchi2_le_4"]
        print(
            f"  Exp Plateau n={n} JOINT 1sig: uncond(N<={N_s4:.3f}) viable={u4['viable_1sig_cons']} (ns_max={u4['ns_max_cons']:.5f}) | "
            f"above N_safe pass(<=4): {len(pts_above_ok4)}/{len(pts_above_1s)}"
            + (f" ({100*len(pts_above_ok4)/len(pts_above_1s):.1f}%, worst dchi2={worst_above['dchi2']:+.1f})" if pts_above_1s else " (all 1sig pts unconditionally safe)")
        )

    # (c) Dedicated dense 21x21 scan of Exp Plateau n=4's 1-sigma island
    n4_all, n4_ok4, n4_ok1, n4_str_all, n4_str_ok4 = [], [], [], [], []
    for sc in np.geomspace(0.9, 6.0, 21):
        tr4 = build_self_consistent_trajectory("exp_plateau", 4, sc)
        if tr4 is None: continue
        for T4 in np.geomspace(2e5, 4e6, 21):
            r4 = match_Treh_on_trajectory(tr4, T4)
            if r4 is None: continue
            if r4["r"] <= 0.038 and r4["dneff_gw"] <= 0.17 and (ns_lo1 <= r4["ns"] <= ns_hi1):
                lt4 = evolve_exp_plateau_end_to_end(tr4, r4, chi2_lcdm=chi2_lcdm)
                n4_all.append((sc, T4, r4, lt4))
                if lt4["dchi2"] <= 4.0: n4_ok4.append((sc, T4, r4, lt4))
                if lt4["dchi2"] <= 1.0: n4_ok1.append((sc, T4, r4, lt4))
                if r4["dneff_gw"] <= DNEFF_ACT_BBN_95:
                    n4_str_all.append((sc, T4, r4, lt4))
                    if lt4["dchi2"] <= 4.0: n4_str_ok4.append((sc, T4, r4, lt4))
    w_n4 = max(n4_all, key=lambda p: p[3]["dchi2"]) if n4_all else None
    b_n4s = max(n4_str_ok4, key=lambda p: p[2]["ns"]) if n4_str_ok4 else None
    n4_dense_out = {
        "total_early_1sig_017": len(n4_all), "pass_dchi2_4_017": len(n4_ok4), "pass_dchi2_1_017": len(n4_ok1),
        "frac_pass_4_017": float(len(n4_ok4) / len(n4_all)) if n4_all else 0.0,
        "early_scale_range": [float(min(p[0] for p in n4_all)), float(max(p[0] for p in n4_all))] if n4_all else None,
        "pass4_scale_range": [float(min(p[0] for p in n4_ok4)), float(max(p[0] for p in n4_ok4))] if n4_ok4 else None,
        "pass4_Treh_range":  [float(min(p[1] for p in n4_ok4)), float(max(p[1] for p in n4_ok4))] if n4_ok4 else None,
        "worst_point": {"N_Mpl": float(w_n4[0]), "Treh_GeV": float(w_n4[1]), "w0": w_n4[3]["w0"], "dchi2": w_n4[3]["dchi2"]} if w_n4 else None,
        "total_early_1sig_strict": len(n4_str_all), "pass_dchi2_4_strict": len(n4_str_ok4),
        "best_strict_pass4": {"N_Mpl": float(b_n4s[0]), "Treh_GeV": float(b_n4s[1]), "ns": float(b_n4s[2]["ns"]), "w0": b_n4s[3]["w0"], "dchi2": b_n4s[3]["dchi2"]} if b_n4s else None,
    }
    print(
        f"  Exp Plateau n=4 DENSE (21x21) 1sig: pass dchi2<=4: {len(n4_ok4)}/{len(n4_all)} ({100*n4_dense_out['frac_pass_4_017']:.1f}%), "
        f"strict(<0.1374): {len(n4_str_ok4)}/{len(n4_str_all)}, worst dchi2={w_n4[3]['dchi2']:+.2f}"
    )

    # 6. KKLT Plateau late-time audit (floor width M, mass m(M)/H0, undecayed rho_osc(0)/rho_DE)
    kklt_pl_audit = []
    for n_k, N_k, T_k in [(1, 1.0, 1e12), (2, 1.0, 1e9), (3, 1.0, 1e6), (4, 1.0, 1e6)]:
        tr_k = build_self_consistent_trajectory("kklt_plateau", n_k, N_k)
        r_k = match_Treh_on_trajectory(tr_k, T_k)
        V0 = r_k["V_scale"]
        M_k = N_k * (RHO_DE_MPL4 / V0) ** (1.0 / (2 * n_k))
        m_over_H0 = np.sqrt(3.0 * OMEGA_DE_FID * 2 * n_k * (2 * n_k - 1)) / M_k
        w_r = (n_k - 1.0) / (n_k + 1.0)
        g_k = r_k["g_star_reh"]
        ln_a0 = np.log(T_k / T0_GEV) + (1.0 / 3.0) * np.log(g_k / G_S0)
        rho_eq_k = (np.pi**2 / 30.0) * g_k * (T_k / MPL_GEV)**4
        rho_osc0 = rho_eq_k * np.exp(-3.0 * (1.0 + w_r) * ln_a0)
        rec_k = {
            "n": n_k, "N_Mpl": N_k, "Treh_GeV": T_k, "w_reh": w_r, "M_floor_Mpl": float(M_k),
            "m_eff_over_H0": float(m_over_H0), "log10_undecayed_rho_osc0_over_rhoDE": float(np.log10(rho_osc0 / RHO_DE_MPL4)),
        }
        kklt_pl_audit.append(rec_k)
        print(f"  KKLT Plateau audit n={n_k} (N={N_k}, T={T_k:.0e}): M={M_k:.2e} M_Pl, m(M)/H0={m_over_H0:.2e}, log10(rho_osc0/rho_DE)={rec_k['log10_undecayed_rho_osc0_over_rhoDE']:+.2f}")

    # Direct numerical ODE check of KKLT Plateau monomial-plus-floor scaling (undecayed vs damped)
    kklt_ode_checks = []
    h_fid_k = H0_FID / 100.0; Om0_k = 0.3002
    Or0_k = OMEGA_GAMMA_H2 * (1.0 + N_EFF_SM * (7.0/8.0) * (4.0/11.0)**(4.0/3.0)) / (h_fid_k**2)
    Ode0_k = 1.0 - Om0_k - Or0_k
    for n_k in [1, 2, 3, 4]:
        M_test = 1e-2; w_rk = (n_k - 1.0) / (n_k + 1.0); N_ik = -np.log(11.0)
        def _run_kklt_ode(gamma_H0):
            def _odek(N_ef, Y):
                phi, pi = Y
                rr = Or0_k * np.exp(-4.0 * N_ef); rm = Om0_k * np.exp(-3.0 * N_ef)
                Vh = Ode0_k * (1.0 + (phi / M_test)**(2 * n_k))
                dVh = Ode0_k * (2 * n_k / M_test) * ((phi / M_test)**(2 * n_k - 1))
                E2 = (rr + rm + Vh) / max(1.0 - pi**2 / 6.0, 1e-12)
                Hp_H = -(2.0 * rr + 1.5 * rm) / E2 - 0.5 * pi**2
                return [pi, -(3.0 + Hp_H + gamma_H0 / np.sqrt(E2)) * pi - 3.0 * dVh / E2]
            sk = solve_ivp(_odek, [N_ik, 0.0], [M_test, 0.0], rtol=1e-9, atol=1e-12, method="DOP853")
            p0, pi0 = sk.y[0, -1], sk.y[1, -1]
            Vh0 = Ode0_k * (1.0 + (p0 / M_test)**(2 * n_k))
            E2_0 = (Or0_k + Om0_k + Vh0) / (1.0 - pi0**2 / 6.0); Kh0 = (pi0**2 / 6.0) * E2_0
            return float((Kh0 + Ode0_k * (p0 / M_test)**(2 * n_k)) / Ode0_k), float((Kh0 - Vh0) / (Kh0 + Vh0))
        r_und, w_und = _run_kklt_ode(0.0)
        r_dec, w_dec = _run_kklt_ode(50.0)
        r_th = float(11.0 ** (-3.0 * (1.0 + w_rk)))
        kklt_ode_checks.append({
            "n": n_k, "M_test_Mpl": M_test, "undecayed_rho_osc_over_Ode0": r_und,
            "theory_a_minus3_1pw": r_th, "ratio_num_over_theory": float(r_und / r_th),
            "undecayed_w0": w_und, "damped_rho_osc_over_Ode0": r_dec, "damped_w0": w_dec,
        })
        print(f"  KKLT ODE check n={n_k} (z=10->0, M_test=1e-2): undecayed/theory={r_und/r_th:.2f}, damped w0={w_dec:.8f}")

    # 7. Exact single-period continuous phase-averaged survival fraction f_surv(n, N) (eliminating 2D grid aliasing)
    single_period_duty = []
    for n_d, N_d, T_dc in [(2, 3.0, 2e7), (3, 4.0, 1e7), (4, 3.5, 1.5e6)]:
        tr_d = build_self_consistent_trajectory("exp_plateau", n_d, N_d, rtol=1e-10)
        dlnT = 1.25 * N_d
        dchi2_d, phi_d = [], []
        for lnT in np.linspace(np.log(T_dc) - dlnT, np.log(T_dc) + dlnT, 37):
            r_d = match_Treh_on_trajectory(tr_d, float(np.exp(lnT)))
            if r_d is None: continue
            lt_d = evolve_exp_plateau_end_to_end(tr_d, r_d, chi2_lcdm=chi2_lcdm)
            dchi2_d.append(lt_d["dchi2"]); phi_d.append(lt_d["phi_frz_N"])
        dchi2_d = np.array(dchi2_d); phi_d = np.array(phi_d)
        rec_d = {
            "n": n_d, "N_Mpl": N_d, "T_center_GeV": T_dc, "dlnT_span": float(2.0 * dlnT), "n_pts": int(len(dchi2_d)),
            "frac_pass_dchi2_4": float(np.mean(dchi2_d <= 4.0)), "frac_pass_dchi2_1": float(np.mean(dchi2_d <= 1.0)),
            "max_abs_phi_frz_N": float(np.max(np.abs(phi_d))), "min_dchi2": float(dchi2_d.min()), "max_dchi2": float(dchi2_d.max()),
        }
        single_period_duty.append(rec_d)
        print(f"  Single-period duty cycle (n={n_d}, N={N_d:.1f}): pass<=4={100*rec_d['frac_pass_dchi2_4']:.1f}%, pass<=1={100*rec_d['frac_pass_dchi2_1']:.1f}% (max|phi_frz/N|={rec_d['max_abs_phi_frz_N']:.3f})")

    # 8. Pre-recombination Omega_phi(z) in sound horizon (r_s, r_d) & CMB vs DESI DR2 BAO chi^2 decomposition
    tot_l0, cmb_l0, bao_l0, _ = fit_chi2_detailed(lambda z: np.ones_like(z), include_ede_in_rs=False)
    tot_le, cmb_le, bao_le, _ = fit_chi2_detailed(lambda z: np.ones_like(z), include_ede_in_rs=True)
    def _tracker_fde_1e6(n_e, N_e, c_e=254.5):
        x_tr_e = (40.0 / (c_e - 40.0)) ** (1.0 / (2 * n_e))
        ln_vf0 = np.log(Ode0_k)
        def _VdV(phi):
            ax = abs(phi) / N_e
            if ax == 0.0: return np.exp(ln_vf0), 0.0
            if ax <= 1.0:
                x2n = ax**(2 * n_e); den = 1.0 + x2n
                Vh = np.exp(min(ln_vf0 + c_e * x2n / den, 650.0))
                dVh = np.sign(phi) * Vh * (2.0 * n_e * c_e / N_e) * (ax**(2 * n_e - 1)) / (den * den)
            else:
                ix = 1.0 / ax; ix2n = ix**(2 * n_e); den = 1.0 + ix2n
                Vh = np.exp(min(ln_vf0 + c_e / den, 650.0))
                dVh = np.sign(phi) * Vh * (2.0 * n_e * c_e / N_e) * (ix**(2 * n_e + 1)) / (den * den)
            return Vh, dVh
        Vh_i, _ = _VdV(x_tr_e * N_e)
        z_st = max(1e6, (1e8 * Vh_i / Or0_k)**0.25); N_st = -np.log1p(z_st)
        E2_i = Om0_k * np.exp(-3.0 * N_st) + Or0_k * np.exp(-4.0 * N_st) + Vh_i
        def _ode_e(N_ef, Y):
            phi, pi, lnE = Y
            rr = Or0_k * np.exp(-4.0 * N_ef); rm = Om0_k * np.exp(-3.0 * N_ef)
            Vh, dVh = _VdV(phi); E2 = np.exp(2.0 * lnE)
            tp = (rr + 1.5 * rm + 3.0 * Vh) / E2
            return [pi, -tp * pi - 3.0 * dVh / E2, -3.0 + tp]
        se = solve_ivp(_ode_e, [N_st, 0.0], [x_tr_e * N_e, 0.0, 0.5 * np.log(E2_i)], rtol=1e-10, atol=1e-12, method="DOP853", dense_output=True)
        p0, pi0, lnE0 = se.y[0, -1], se.y[1, -1], se.y[2, -1]
        Vh0, _ = _VdV(p0); Kh0 = (pi0**2 / 6.0) * np.exp(2.0 * lnE0)
        z_tb = np.concatenate([[0.0], np.geomspace(1e-3, 1e6, 200)])
        f_tb = []
        for z in z_tb:
            ph, pi, lnE = se.sol(-np.log1p(z))
            Vh, _ = _VdV(ph)
            f_tb.append(((pi**2 / 6.0) * np.exp(2.0 * lnE) + Vh) / (Kh0 + Vh0))
        cs_e = CubicSpline(np.log1p(z_tb), np.log(np.maximum(f_tb, 1e-300)))
        return lambda z: np.exp(cs_e(np.log1p(np.minimum(z, 1e6))))
    ede_split_rows = []
    for n_e, N_e in [(2, n_safe_summary["2"]["N_safe_dchi2_4"]), (3, n_safe_summary["3"]["N_safe_dchi2_4"]), (3, 3.0), (3, 4.0), (3, 5.41), (4, n_safe_summary["4"]["N_safe_dchi2_4"])]:
        fde_e = _tracker_fde_1e6(n_e, N_e)
        t0_e, c0_e, b0_e, x0_e = fit_chi2_detailed(fde_e, include_ede_in_rs=False)
        t1_e, c1_e, b1_e, x1_e = fit_chi2_detailed(fde_e, include_ede_in_rs=True)
        ede_split_rows.append({
            "n": n_e, "N_Mpl": float(N_e),
            "dchi2_no_EDE_rs": float(t0_e - tot_l0), "dCMB_no_EDE_rs": float(c0_e - cmb_l0), "dBAO_no_EDE_rs": float(b0_e - bao_l0), "h_no_EDE_rs": float(x0_e[0]),
            "dchi2_with_EDE_rs": float(t1_e - tot_le), "dCMB_with_EDE_rs": float(c1_e - cmb_le), "dBAO_with_EDE_rs": float(b1_e - bao_le), "h_with_EDE_rs": float(x1_e[0]),
        })
        print(f"  CMB/BAO split (n={n_e}, N={N_e:.3f}): dchi2={t0_e-tot_l0:+.2f} (CMB {c0_e-cmb_l0:+.2f} + BAO {b0_e-bao_l0:+.2f}) | with EDE in r_s,r_d: {t1_e-tot_le:+.2f}")
    N_safe_ede_rs = {}
    for n_e in [1, 2, 3, 4]:
        N_s4_e = float(brentq(lambda Ns: fit_chi2_detailed(_tracker_fde_1e6(n_e, Ns), include_ede_in_rs=True)[0] - tot_le - 4.0, 0.4, 4.0, xtol=2e-3))
        N_safe_ede_rs[str(n_e)] = N_s4_e
    tr4_ede = build_self_consistent_trajectory("exp_plateau", 4, N_safe_ede_rs["4"])
    n4_ns_max_ede = float(max(r["ns"] for logT in logT_fine for r in [match_Treh_on_trajectory(tr4_ede, 10.0**logT)] if r is not None and r["r"] <= 0.038 and r["dneff_gw"] <= 0.17))
    print(f"  N_safe(dchi2<=4) with EDE in r_s,r_d: n=1..4 = {[round(N_safe_ede_rs[str(k)], 3) for k in [1,2,3,4]]} M_Pl | n=4 max ns at N_safe_EDE = {n4_ns_max_ede:.5f} (<0.9709)")

    summary["late_time_plateau"] = {
        "tracker_attractor": tracker_table,
        "N_safe_bounds": n_safe_summary,
        "x_crit_thresholds": xcrit_table,
        "review_benchmarks": review_benchmarks,
        "phase_sweeps": phase_sweeps,
        "smallN_direct_checks": smallN_checks,
        "n1_r038_edge": n1_r038_edge,
        "exp_plateau_joint_viability": exp_plateau_joint,
        "exp_plateau_n4_dense": n4_dense_out,
        "kklt_plateau_audit": kklt_pl_audit,
        "kklt_plateau_ode_checks": kklt_ode_checks,
        "single_period_duty_cycle": single_period_duty,
        "ede_sound_horizon_and_chi2_split": {
            "lcdm_cmb": cmb_l0, "lcdm_bao": bao_l0, "rows": ede_split_rows,
            "N_safe_dchi2_4_with_EDE_rs": N_safe_ede_rs,
            "exp_plateau_n4_ns_max_at_Nsafe_EDE": n4_ns_max_ede,
        },
    }

    # [F] Convergence Table (ODE tolerance, MS kappa_init/dlnk, virial GL, and Parameter Grid — 1 step BEYOND operating point!)
    print("\n[F] CONVERGENCE & MUKHANOV-SASAKI VERIFICATION TABLE (1 STEP BEYOND OPERATING POINT)")
    conv_ms = []
    for label, fam, n, sc, Ns, cv in [
        ("KKLT_Plateau_n1_N1",   "kklt_plateau", 1, 1.0,  55.0, 250.0),
        ("Exp_Plateau_n1_N0p3",  "exp_plateau",  1, 0.3,  61.5, 255.6),
        ("Exp_Hilltop_n3_N20",   "exp_hilltop",  3, 20.0, 61.5, 253.0),
        ("KKLT_Hilltop_n4_M0p5", "kklt_hilltop", 4, 0.5,  61.5, 250.0),
    ]:
        rows = []
        for rtol, kap, dlnk in [
            (1e-8,  30.0,  0.10),
            (1e-9,  50.0,  0.05),
            (1e-11, 100.0, 0.05),   # OPERATING POINT (MS)
            (1e-13, 200.0, 0.025),  # ONE STEP BEYOND OPERATING POINT
        ]:
            traj = InflationTrajectory(fam, n, sc, c_val=cv, rtol=rtol)
            obs = traj.observables_at_Nstar(Ns)
            ns_m, r_m, a_m = traj.mukhanov_sasaki_at_Nstar(Ns, kappa_init=kap, dlnk=dlnk)
            rows.append({
                "rtol": rtol, "kappa_init": kap, "dlnk": dlnk,
                "ns_ms": ns_m, "r_ms": r_m, "alpha_ms": a_m,
                "ns_sl2": obs["ns"], "r_sl2": obs["r"], "diff_ns_ms_sl2": ns_m - obs["ns"],
            })
        conv_ms.append({"benchmark": label, "rows": rows})
        op, bey = rows[2], rows[3]
        print(f"  {label:22s}: op(1e-11,k=100) ns_MS={op['ns_ms']:.7f}, r_MS={op['r_ms']:.6e} | beyond(1e-13,k=200) ns_MS={bey['ns_ms']:.7f} (delta={bey['ns_ms']-op['ns_ms']:+.2e}), r_MS={bey['r_ms']:.6e} (rel={(bey['r_ms']-op['r_ms'])/op['r_ms']:+.2e}) | MS-SL2={op['diff_ns_ms_sl2']:+.2e}")

    # Parameter-grid convergence (coarse 12x32 -> operating 24x64 -> beyond 48x128!)
    grid_conv = {}
    for fam, n, sc_lo, sc_hi in [("exp_hilltop", 4, 0.5, 100.0), ("exp_plateau", 1, 1e-3, 8.0), ("kklt_plateau", 1, 1e-3, 12.0)]:
        grid_conv[f"{fam}_n{n}"] = {}
        for gname, n_sc, n_T in [("coarse_12x32", 12, 32), ("operating_24x64", 24, 64), ("beyond_48x128", 48, 128)]:
            best_ns = -1.0
            tgrid = np.linspace(np.log10(T_BBN_GEV), 15.0, n_T)
            for sc in np.geomspace(sc_lo, sc_hi, n_sc):
                traj = build_self_consistent_trajectory(fam, n, sc)
                if traj is None: continue
                for logT in tgrid:
                    r = match_Treh_on_trajectory(traj, 10.0**logT)
                    if r is not None and r["r"] <= 0.038 and r["dneff_gw"] <= 0.17 and r["ns"] > best_ns:
                        best_ns = r["ns"]
            grid_conv[f"{fam}_n{n}"][gname] = best_ns
        gc = grid_conv[f"{fam}_n{n}"]
        print(f"  Grid conv {fam}_n{n}: coarse={gc['coarse_12x32']:.6f}, op={gc['operating_24x64']:.6f}, beyond={gc['beyond_48x128']:.6f} (delta={gc['beyond_48x128']-gc['operating_24x64']:+.2e})")

    # Virial quadrature convergence (GL64 vs scipy.quad 1e-12)
    w_gl64 = virial_w_exp_plateau_fast(2.862, 1, 254.0)
    def _vquad(X, n, c):
        fX = -c / (1.0 + X**(2 * n))
        In, _ = quad(lambda th: np.sqrt(max(0.0, 1.0 - np.exp(-c/(1.0+(np.sin(th)*X)**(2*n))-fX)))*np.cos(th), 0, 0.5*np.pi, epsabs=1e-13, epsrel=1e-12, limit=300)
        Id, _ = quad(lambda th: np.cos(th)/np.sqrt(max(1e-30, 1.0 - np.exp(-c/(1.0+(np.sin(th)*X)**(2*n))-fX))), 0, 0.5*np.pi, epsabs=1e-13, epsrel=1e-12, limit=300)
        return 2.0 * In / Id - 1.0
    w_ref = _vquad(2.862, 1, 254.0)
    print(f"  Virial GL64 vs quad(1e-12): w_GL64={w_gl64:.10f}, w_quad={w_ref:.10f}, |diff|={abs(w_gl64-w_ref):.2e}")

    # Late-time post-inflationary-to-today Exponential Plateau ODE convergence (op vs 1-step beyond)
    late_ode_conv = []
    for lbl, n_c, N_c, T_c in [("Tracker_n3_N4_2e7", 3, 4.0, 2.07e7), ("Floor_n3_N5p41_1p65e6", 3, 5.41, 1.65e6), ("SmallN_n2_N0p3_1e8", 2, 0.3, 1e8)]:
        tr_op = build_self_consistent_trajectory("exp_plateau", n_c, N_c, rtol=1e-10)
        r_op_inf = match_Treh_on_trajectory(tr_op, T_c)
        lt_op = evolve_exp_plateau_end_to_end(tr_op, r_op_inf, chi2_lcdm=chi2_lcdm, rtol=1e-10, max_step=0.05, neq_rtol=1e-10, check_constraint=True)
        tr_by = build_self_consistent_trajectory("exp_plateau", n_c, N_c, rtol=1e-12)
        r_by_inf = match_Treh_on_trajectory(tr_by, T_c)
        lt_by = evolve_exp_plateau_end_to_end(tr_by, r_by_inf, chi2_lcdm=chi2_lcdm, rtol=1e-12, max_step=0.005, neq_rtol=1e-12, check_constraint=True)
        rec_c = {
            "benchmark": lbl, "op": lt_op, "beyond": lt_by,
            "abs_diff_phi_frz_N": float(abs(lt_op["phi_frz_N"] - lt_by["phi_frz_N"])),
            "abs_diff_w0": float(abs(lt_op["w0"] - lt_by["w0"])),
            "abs_diff_dchi2": float(abs(lt_op["dchi2"] - lt_by["dchi2"])),
        }
        late_ode_conv.append(rec_c)
        print(f"  Late-time Plateau ODE conv {lbl:22s}: |d(phi_frz/N)|={rec_c['abs_diff_phi_frz_N']:.2e}, |dw0|={rec_c['abs_diff_w0']:.2e}, |d(dchi2)|={rec_c['abs_diff_dchi2']:.2e}, maxC_op={lt_op['max_constraint_err']:.2e}")

    # Fast GL32 vs scipy.quad DESI DR2 + CMB convergence check (fixed best-fit params AND independent Nelder-Mead opt)
    h_bf, ob_bf, obc_bf = fit_lcdm.x
    Or_bf = OMEGA_GAMMA_H2 * (1.0 + (N_EFF_SM - 1.0) * (7.0/8.0) * (4.0/11.0)**(4.0/3.0)) / (h_bf**2)
    Ode_bf = 1.0 - (obc_bf + OMEGA_NU_H2) / (h_bf**2) - Or_bf
    def _EoZ_bf(z):
        f_nu = np.sqrt(1.0 + (0.00880 * (1.0 + z))**2)
        return np.sqrt(np.maximum(1e-30, (obc_bf/h_bf**2)*(1+z)**3 + (OMEGA_NU_H2/h_bf**2)*f_nu*(1+z)**3 + Or_bf*(1+z)**4 + Ode_bf))
    chi2_gl32_at_bf = chi2_desi_cmb_fast(h_bf, ob_bf, obc_bf, _EoZ_bf)
    gl32_quad_fixed_diff = float(abs(chi2_gl32_at_bf - chi2_lcdm))
    chi2_lcdm_fast = fit_chi2_fde_fast(lambda z: np.ones_like(z), x0=fit_lcdm.x, tol=1e-8)
    gl32_quad_opt_diff = float(abs(chi2_lcdm_fast - chi2_lcdm))
    print(f"  DESI+CMB GL32 vs quad(1e-9): fixed-param |diff|={gl32_quad_fixed_diff:.2e}, opt |diff|={gl32_quad_opt_diff:.2e} (chi2={chi2_gl32_at_bf:.10f})")

    summary["convergence"] = {
        "mukhanov_sasaki_and_ode": conv_ms,
        "parameter_grid": grid_conv,
        "virial_GL64_vs_quad_diff": float(abs(w_gl64 - w_ref)),
        "late_time_plateau_ode": late_ode_conv,
        "desi_cmb_GL32_vs_quad_fixed_diff": gl32_quad_fixed_diff,
        "desi_cmb_GL32_vs_quad_opt_diff": gl32_quad_opt_diff,
    }

    out_path = os.path.join(out_dir, "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nCompleted in {time.time() - t0:.2f} s! Saved {out_path}")


if __name__ == "__main__":
    main()

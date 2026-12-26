#!/usr/bin/env python3
"""Core physics and zero-allocation scalar Numba effective LQC integrators for PC-001787.

Units: Reduced Planck units M_Pl = (8*pi*G)^(-1/2) = 1, kappa = 8*pi*G = 1.
Standard Planck mass: m_Pl = sqrt(8*pi) * M_Pl.
Barbero-Immirzi parameter: gamma = 0.2375 (standard LQC value).
"""
import math
import numpy as np
from numba import njit
from scipy.integrate import quad
from scipy.optimize import brentq

# ---------------------------------------------------------------------
# Physical constants (reduced Planck units M_Pl = 1)
# ---------------------------------------------------------------------
M_PL_GEV = 2.435363e18
m_PL = math.sqrt(8.0 * math.pi)
T0_GEV = 2.7255 * 8.617333262e-14
MPC_INV_IN_M_PL = 6.394899e-39 / M_PL_GEV
G_STAR_S0 = 3.909
GAMMA_BI = 0.2375
LAM = math.sqrt(math.sqrt(3.0) * GAMMA_BI / 2.0)  # sqrt(4*sqrt(3)*pi*gamma*G)
GL = GAMMA_BI * LAM
RHO_C = 3.0 / (GL * GL)  # 2*sqrt(3)/gamma^3 = 258.582888 M_Pl^4
A_S_TARGET = math.exp(3.047) * 1e-10  # Planck 2018 TT,TE,EE+lowE+lensing+BAO
K_STAR_MPC = 0.05
B_BOUNCE = 0.5 * math.pi / LAM
PI_OVER_LAM = math.pi / LAM

MODEL_NAMES = {0: 'quad', 1: 'T', 2: 'E', 3: 'n2'}

def g_star_SM(T_GeV):
    if T_GeV >= 200.0:
        return 106.75
    elif T_GeV >= 10.0:
        return 86.25
    elif T_GeV >= 1.0:
        return 75.75
    elif T_GeV >= 0.2:
        return 61.75
    elif T_GeV >= 0.05:
        return 14.25
    return 10.75

@njit
def pot_V(phi, model, alpha, V0):
    if model == 0:
        return 0.5 * V0 * phi * phi
    s = 1.0 / math.sqrt(6.0 * alpha)
    x = phi * s
    if model == 1:
        if abs(x) > 300.0:
            return V0
        t = math.tanh(x)
        return V0 * t * t
    elif model == 2:
        arg = -2.0 * x
        if arg > 300.0:
            return 0.25 * V0 * math.exp(2.0 * arg) if arg < 350.0 else 1e300
        if arg < -300.0:
            return 0.25 * V0
        u = 1.0 - math.exp(arg)
        return 0.25 * V0 * u * u
    else:
        arg = -4.0 * x
        if arg > 300.0:
            return (V0 / 16.0) * math.exp(2.0 * arg) if arg < 350.0 else 1e300
        if arg < -300.0:
            return V0 / 16.0
        u = 1.0 - math.exp(arg)
        return (V0 / 16.0) * u * u

@njit
def pot_dV(phi, model, alpha, V0):
    if model == 0:
        return V0 * phi
    s = 1.0 / math.sqrt(6.0 * alpha)
    x = phi * s
    if model == 1:
        if abs(x) > 300.0:
            return 0.0
        ch = math.cosh(x)
        return 2.0 * V0 * s * math.tanh(x) / (ch * ch)
    elif model == 2:
        arg = -2.0 * x
        if arg > 300.0:
            return -V0 * s * math.exp(2.0 * arg) if arg < 350.0 else -1e300
        if arg < -300.0:
            return 0.0
        e = math.exp(arg)
        return V0 * s * (1.0 - e) * e
    else:
        arg = -4.0 * x
        if arg > 300.0:
            return -0.5 * V0 * s * math.exp(2.0 * arg) if arg < 350.0 else -1e300
        if arg < -300.0:
            return 0.0
        e = math.exp(arg)
        return 0.5 * V0 * s * (1.0 - e) * e

@njit
def invert_V_exact(V_target, sign_phi, model, alpha, V0):
    """Exact analytic inversion of V(phi) = V_target near minimum (handles E-model asymmetry!)."""
    if V_target <= 0.0:
        return 0.0
    if model == 0:
        return sign_phi * math.sqrt(2.0 * V_target / V0)
    sq = math.sqrt(6.0 * alpha)
    if model == 1:
        r = math.sqrt(min(1.0 - 1e-15, V_target / V0))
        return sign_phi * sq * math.atanh(r)
    elif model == 2:
        r = math.sqrt(4.0 * V_target / V0)
        if sign_phi >= 0.0:
            return -0.5 * sq * math.log(max(1e-15, 1.0 - r))
        return -0.5 * sq * math.log(1.0 + r)
    else:
        r = math.sqrt(16.0 * V_target / V0)
        if sign_phi >= 0.0:
            return -0.25 * sq * math.log(max(1e-15, 1.0 - r))
        return -0.25 * sq * math.log(1.0 + r)

def pot_d2V_unit(phi, model, alpha):
    if model == 0:
        return 1.0
    eps = 1e-6 * max(1.0, abs(phi))
    return float(pot_dV(phi + eps, model, alpha, 1.0) - pot_dV(phi - eps, model, alpha, 1.0)) / (2.0 * eps)

@njit
def sr_N_remaining(phi, phi_end, model, alpha):
    if phi <= phi_end:
        return 0.0
    if model == 0:
        return 0.25 * (phi * phi - phi_end * phi_end)
    elif model == 1:
        c = 2.0 / math.sqrt(6.0 * alpha)
        return 0.75 * alpha * (math.cosh(c * phi) - math.cosh(c * phi_end))
    elif model == 2:
        c = 2.0 / math.sqrt(6.0 * alpha)
        return 0.75 * alpha * ((math.exp(c * phi) - c * phi) - (math.exp(c * phi_end) - c * phi_end))
    else:
        c = 4.0 / math.sqrt(6.0 * alpha)
        return (3.0 * alpha / 16.0) * ((math.exp(c * phi) - c * phi) - (math.exp(c * phi_end) - c * phi_end))

def calibrate_model(model, alpha, N_star, A_s=A_S_TARGET):
    if model == 0:
        phi_end = math.sqrt(2.0)
        phi_s = math.sqrt(4.0 * N_star + 2.0)
    else:
        def eps_m1(p):
            v = float(pot_V(p, model, alpha, 1.0))
            dv = float(pot_dV(p, model, alpha, 1.0))
            return 0.5 * (dv / v) ** 2 - 1.0
        phi_end = brentq(eps_m1, 1e-4, 20.0 * math.sqrt(alpha))
        phi_s = brentq(lambda p: float(sr_N_remaining(p, phi_end, model, alpha)) - N_star,
                       phi_end + 1e-4, phi_end + 30.0 * math.sqrt(alpha))
    v = float(pot_V(phi_s, model, alpha, 1.0))
    dv = float(pot_dV(phi_s, model, alpha, 1.0))
    d2v = pot_d2V_unit(phi_s, model, alpha)
    V0 = A_s * 12.0 * math.pi ** 2 * dv ** 2 / v ** 3
    eps = 0.5 * (dv / v) ** 2
    eta = d2v / v
    ns = 1.0 - 6.0 * eps + 2.0 * eta
    r = 16.0 * eps
    V_end = float(pot_V(phi_end, model, alpha, V0))
    V_plat = V0 if model == 1 else (0.25 * V0 if model == 2 else (V0 / 16.0 if model == 3 else float('nan')))
    m_eff = math.sqrt(V0) if model == 0 else math.sqrt(V0 / (3.0 * alpha))
    return dict(model=model, name=MODEL_NAMES[model], alpha=alpha, N_star=N_star,
                V0=V0, V_plat=V_plat, m_eff=m_eff, phi_end=phi_end, phi_star=phi_s,
                rho_end=1.5 * V_end, H_star=math.sqrt(V0 * v / 3.0), ns=ns, r=r)

def solve_reheating_point(model, alpha, w_reh, T_reh_GeV=None, instant=False,
                          kB_aB_mode='DM', kB_mpc_lo=1e-4, kB_mpc_hi=1e-2, fixed_g=None, om_RB=0.0):
    Ns = 55.0
    for _ in range(30):
        c = calibrate_model(model, alpha, Ns)
        rho_end = c['rho_end']
        if instant:
            g_reh = 106.75 if fixed_g is None else fixed_g
            T_use = (30.0 * rho_end / (math.pi ** 2 * g_reh)) ** 0.25 * M_PL_GEV
            rho_reh = rho_end
        else:
            T_use = T_reh_GeV
            g_reh = g_star_SM(T_use) if fixed_g is None else fixed_g
            rho_reh = (math.pi ** 2 / 30.0) * g_reh * (T_use / M_PL_GEV) ** 4
        N_reh = (1.0 / (3.0 * (1.0 + w_reh))) * math.log(max(1.0, rho_end / rho_reh))
        a_reh_a0 = (G_STAR_S0 / g_reh) ** (1.0 / 3.0) * (T0_GEV / T_use)
        Ns_new = math.log(c['H_star'] / (K_STAR_MPC * MPC_INV_IN_M_PL)) + math.log(a_reh_a0) - N_reh
        if abs(Ns_new - Ns) < 1e-11:
            Ns = Ns_new
            break
        Ns = Ns_new
    if kB_aB_mode == 'DM':
        kB_aB = math.sqrt(RHO_C * (1.0 - om_RB / 3.0))
    elif kB_aB_mode == 'third':
        kB_aB = math.sqrt(RHO_C / 3.0)
    else:
        raise ValueError(kB_aB_mode)
    shift = math.log(kB_aB / c['H_star'])
    return dict(model=MODEL_NAMES[model], alpha=alpha, w_reh=w_reh, T_reh_GeV=T_use,
                g_reh=g_reh, N_reh=N_reh, N_star=Ns, V0=c['V0'], V_plat=c['V_plat'],
                m_eff=c['m_eff'], H_star=c['H_star'], phi_end=c['phi_end'],
                phi_star=c['phi_star'], ns=c['ns'], r=c['r'],
                N_tot_lo=Ns + shift + math.log(K_STAR_MPC / kB_mpc_hi),
                N_tot_hi=Ns + shift + math.log(K_STAR_MPC / kB_mpc_lo))

def analytic_dphi_post(om_R, om_S, V_plat):
    om_k = 1.0 - om_R - om_S
    if om_k <= 0.0:
        return 0.0
    N_max = max(0.1, (1.0 / 6.0) * math.log(max(1.0, (om_k + om_S) * RHO_C / V_plat)) + 4.0)
    def integrand(u):
        N = u * u
        e2 = math.exp(2.0 * N)
        e4 = e2 * e2
        e6 = e4 * e2
        rho_ratio = (om_k + om_S) / e6 + om_R / e4
        if rho_ratio <= V_plat / RHO_C:
            return 0.0
        fac_lqc = 1.0 - rho_ratio
        if fac_lqc <= 0.0:
            c1 = 6.0 * (om_k + om_S) + 4.0 * om_R
            return 2.0 * math.sqrt(6.0 * om_k) / math.sqrt((om_k + om_S + om_R * e2) * c1)
        return 2.0 * u * math.sqrt(6.0 * om_k) / math.sqrt((om_k + om_S + om_R * e2) * fac_lqc)
    val, _ = quad(integrand, 0.0, math.sqrt(N_max), epsabs=1e-11, epsrel=1e-11, limit=300)
    return val

# ---------------------------------------------------------------------
# Zero-allocation scalar DP54 steppers (isotropic algebraic & angle)
# ---------------------------------------------------------------------
@njit
def rhs_iso_alg(y0, y1, y2, y3, sgn_H, model, alpha, V0, g_diss, rR_const, rS_const):
    if g_diss == 0.0:
        rR_eff = rR_const * math.exp(-4.0 * y0) if rR_const > 0.0 else 0.0
    else:
        rR_eff = y3 if y3 > 0.0 else 0.0
    rS_eff = rS_const * math.exp(-6.0 * y0) if rS_const > 0.0 else 0.0
    V = pot_V(y1, model, alpha, V0)
    rho = 0.5 * y2 * y2 + V + rR_eff + rS_eff
    fac = 1.0 - rho / RHO_C
    if fac < 0.0:
        fac = 0.0
    H = sgn_H * math.sqrt((rho / 3.0) * fac)
    dV = pot_dV(y1, model, alpha, V0)
    ddphi = -(3.0 * H + g_diss) * y2 - dV
    drR = -4.0 * H * rR_eff + g_diss * y2 * y2 if g_diss > 0.0 else 0.0
    return H, y2, ddphi, drR

@njit
def dp54_iso_alg(y0, y1, y2, y3, h, sgn_H, model, alpha, V0, g_diss, rR_const, rS_const):
    k10, k11, k12, k13 = rhs_iso_alg(y0, y1, y2, y3, sgn_H, model, alpha, V0, g_diss, rR_const, rS_const)
    k20, k21, k22, k23 = rhs_iso_alg(y0+h*0.2*k10, y1+h*0.2*k11, y2+h*0.2*k12, y3+h*0.2*k13, sgn_H, model, alpha, V0, g_diss, rR_const, rS_const)
    c1, c2 = 3.0/40.0, 9.0/40.0
    k30, k31, k32, k33 = rhs_iso_alg(y0+h*(c1*k10+c2*k20), y1+h*(c1*k11+c2*k21), y2+h*(c1*k12+c2*k22), y3+h*(c1*k13+c2*k23), sgn_H, model, alpha, V0, g_diss, rR_const, rS_const)
    c1, c2, c3 = 44.0/45.0, -56.0/15.0, 32.0/9.0
    k40, k41, k42, k43 = rhs_iso_alg(y0+h*(c1*k10+c2*k20+c3*k30), y1+h*(c1*k11+c2*k21+c3*k31), y2+h*(c1*k12+c2*k22+c3*k32), y3+h*(c1*k13+c2*k23+c3*k33), sgn_H, model, alpha, V0, g_diss, rR_const, rS_const)
    c1, c2, c3, c4 = 19372.0/6561.0, -25360.0/2187.0, 64448.0/6561.0, -212.0/729.0
    k50, k51, k52, k53 = rhs_iso_alg(y0+h*(c1*k10+c2*k20+c3*k30+c4*k40), y1+h*(c1*k11+c2*k21+c3*k31+c4*k41), y2+h*(c1*k12+c2*k22+c3*k32+c4*k42), y3+h*(c1*k13+c2*k23+c3*k33+c4*k43), sgn_H, model, alpha, V0, g_diss, rR_const, rS_const)
    c1, c2, c3, c4, c5 = 9017.0/3168.0, -355.0/33.0, 46732.0/5247.0, 49.0/176.0, -5103.0/18656.0
    k60, k61, k62, k63 = rhs_iso_alg(y0+h*(c1*k10+c2*k20+c3*k30+c4*k40+c5*k50), y1+h*(c1*k11+c2*k21+c3*k31+c4*k41+c5*k51), y2+h*(c1*k12+c2*k22+c3*k32+c4*k42+c5*k52), y3+h*(c1*k13+c2*k23+c3*k33+c4*k43+c5*k53), sgn_H, model, alpha, V0, g_diss, rR_const, rS_const)
    b1, b3, b4, b5, b6 = 35.0/384.0, 500.0/1113.0, 125.0/192.0, -2187.0/6784.0, 11.0/84.0
    n0 = y0 + h*(b1*k10 + b3*k30 + b4*k40 + b5*k50 + b6*k60)
    n1 = y1 + h*(b1*k11 + b3*k31 + b4*k41 + b5*k51 + b6*k61)
    n2 = y2 + h*(b1*k12 + b3*k32 + b4*k42 + b5*k52 + b6*k62)
    n3 = y3 + h*(b1*k13 + b3*k33 + b4*k43 + b5*k53 + b6*k63)
    k70, k71, k72, k73 = rhs_iso_alg(n0, n1, n2, n3, sgn_H, model, alpha, V0, g_diss, rR_const, rS_const)
    d1, d3, d4, d5, d6, d7 = 71.0/57600.0, -71.0/16695.0, 71.0/1920.0, -17253.0/339200.0, 22.0/525.0, -1.0/40.0
    e0 = h*(d1*k10 + d3*k30 + d4*k40 + d5*k50 + d6*k60 + d7*k70)
    e1 = h*(d1*k11 + d3*k31 + d4*k41 + d5*k51 + d6*k61 + d7*k71)
    e2 = h*(d1*k12 + d3*k32 + d4*k42 + d5*k52 + d6*k62 + d7*k72)
    e3 = h*(d1*k13 + d3*k33 + d4*k43 + d5*k53 + d6*k63 + d7*k73)
    return n0, n1, n2, n3, e0, e1, e2, e3

@njit
def rhs_iso_ang(y0, y1, y2, y3, y4, model, alpha, V0, g_diss, rR_const, rS_const):
    if g_diss == 0.0:
        rR_eff = rR_const * math.exp(-4.0 * y0) if rR_const > 0.0 else 0.0
    else:
        rR_eff = y3 if y3 > 0.0 else 0.0
    rS_eff = rS_const * math.exp(-6.0 * y0) if rS_const > 0.0 else 0.0
    H = math.sin(2.0 * LAM * y4) / (2.0 * GL)
    dV = pot_dV(y1, model, alpha, V0)
    ddphi = -(3.0 * H + g_diss) * y2 - dV
    drR = -4.0 * H * rR_eff + g_diss * y2 * y2 if g_diss > 0.0 else 0.0
    db = -0.5 * GAMMA_BI * (y2 * y2 + (4.0 / 3.0) * rR_eff + 2.0 * rS_eff)
    return H, y2, ddphi, drR, db

@njit
def dp54_iso_ang(y0, y1, y2, y3, y4, h, model, alpha, V0, g_diss, rR_const, rS_const):
    k10, k11, k12, k13, k14 = rhs_iso_ang(y0, y1, y2, y3, y4, model, alpha, V0, g_diss, rR_const, rS_const)
    k20, k21, k22, k23, k24 = rhs_iso_ang(y0+h*0.2*k10, y1+h*0.2*k11, y2+h*0.2*k12, y3+h*0.2*k13, y4+h*0.2*k14, model, alpha, V0, g_diss, rR_const, rS_const)
    c1, c2 = 3.0/40.0, 9.0/40.0
    k30, k31, k32, k33, k34 = rhs_iso_ang(y0+h*(c1*k10+c2*k20), y1+h*(c1*k11+c2*k21), y2+h*(c1*k12+c2*k22), y3+h*(c1*k13+c2*k23), y4+h*(c1*k14+c2*k24), model, alpha, V0, g_diss, rR_const, rS_const)
    c1, c2, c3 = 44.0/45.0, -56.0/15.0, 32.0/9.0
    k40, k41, k42, k43, k44 = rhs_iso_ang(y0+h*(c1*k10+c2*k20+c3*k30), y1+h*(c1*k11+c2*k21+c3*k31), y2+h*(c1*k12+c2*k22+c3*k32), y3+h*(c1*k13+c2*k23+c3*k33), y4+h*(c1*k14+c2*k24+c3*k34), model, alpha, V0, g_diss, rR_const, rS_const)
    c1, c2, c3, c4 = 19372.0/6561.0, -25360.0/2187.0, 64448.0/6561.0, -212.0/729.0
    k50, k51, k52, k53, k54 = rhs_iso_ang(y0+h*(c1*k10+c2*k20+c3*k30+c4*k40), y1+h*(c1*k11+c2*k21+c3*k31+c4*k41), y2+h*(c1*k12+c2*k22+c3*k32+c4*k42), y3+h*(c1*k13+c2*k23+c3*k33+c4*k43), y4+h*(c1*k14+c2*k24+c3*k34+c4*k44), model, alpha, V0, g_diss, rR_const, rS_const)
    c1, c2, c3, c4, c5 = 9017.0/3168.0, -355.0/33.0, 46732.0/5247.0, 49.0/176.0, -5103.0/18656.0
    k60, k61, k62, k63, k64 = rhs_iso_ang(y0+h*(c1*k10+c2*k20+c3*k30+c4*k40+c5*k50), y1+h*(c1*k11+c2*k21+c3*k31+c4*k41+c5*k51), y2+h*(c1*k12+c2*k22+c3*k32+c4*k42+c5*k52), y3+h*(c1*k13+c2*k23+c3*k33+c4*k43+c5*k53), y4+h*(c1*k14+c2*k24+c3*k34+c4*k44+c5*k54), model, alpha, V0, g_diss, rR_const, rS_const)
    b1, b3, b4, b5, b6 = 35.0/384.0, 500.0/1113.0, 125.0/192.0, -2187.0/6784.0, 11.0/84.0
    n0 = y0 + h*(b1*k10 + b3*k30 + b4*k40 + b5*k50 + b6*k60)
    n1 = y1 + h*(b1*k11 + b3*k31 + b4*k41 + b5*k51 + b6*k61)
    n2 = y2 + h*(b1*k12 + b3*k32 + b4*k42 + b5*k52 + b6*k62)
    n3 = y3 + h*(b1*k13 + b3*k33 + b4*k43 + b5*k53 + b6*k63)
    n4 = y4 + h*(b1*k14 + b3*k34 + b4*k44 + b5*k54 + b6*k64)
    k70, k71, k72, k73, k74 = rhs_iso_ang(n0, n1, n2, n3, n4, model, alpha, V0, g_diss, rR_const, rS_const)
    d1, d3, d4, d5, d6, d7 = 71.0/57600.0, -71.0/16695.0, 71.0/1920.0, -17253.0/339200.0, 22.0/525.0, -1.0/40.0
    e0 = h*(d1*k10 + d3*k30 + d4*k40 + d5*k50 + d6*k60 + d7*k70)
    e1 = h*(d1*k11 + d3*k31 + d4*k41 + d5*k51 + d6*k61 + d7*k71)
    e2 = h*(d1*k12 + d3*k32 + d4*k42 + d5*k52 + d6*k62 + d7*k72)
    e3 = h*(d1*k13 + d3*k33 + d4*k43 + d5*k53 + d6*k63 + d7*k73)
    e4 = h*(d1*k14 + d3*k34 + d4*k44 + d5*k54 + d6*k64 + d7*k74)
    return n0, n1, n2, n3, n4, e0, e1, e2, e3, e4

@njit
def integrate_iso(phi0, dphi0, rR0, rS0, start_at_bounce,
                  model, alpha, V0, phi_end, g_diss,
                  rtol=1e-11, max_steps=200000, diss_off_at_bounce=True, use_sr_tail=True):
    m_eff = math.sqrt(V0) if model == 0 else math.sqrt(V0 / (3.0 * alpha))
    rR_const = rR0 if g_diss == 0.0 else 0.0
    rS_const = rS0
    rho_sw = 1e-2 * RHO_C

    rho0 = 0.5 * dphi0 * dphi0 + pot_V(phi0, model, alpha, V0) + rR0 + rS0
    N_B = 0.0; phi_B = phi0; dphi_B = dphi0; rR_B = rR0; rS_B = rS0; rho_B = rho0; t_B = 0.0
    max_C = 0.0; t = 0.0; steps = 0

    if start_at_bounce:
        chart = 1
        y0, y1, y2, y3, y4 = 0.0, phi0, dphi0, rR0, B_BOUNCE
        bounced = True; g_cur = 0.0; h = 0.002
    elif rho0 >= rho_sw:
        chart = 1
        ang = math.asin(math.sqrt(max(0.0, min(1.0, rho0 / RHO_C))))
        y0, y1, y2, y3, y4 = 0.0, phi0, dphi0, rR0, PI_OVER_LAM - ang / LAM
        bounced = False; g_cur = g_diss; h = 0.002
    else:
        chart = 0
        y0, y1, y2, y3, y4 = 0.0, phi0, dphi0, rR0, 0.0
        bounced = False; g_cur = g_diss
        H0 = math.sqrt(rho0 / 3.0)
        h = min(0.08 / max(m_eff, 1e-12), 0.05 / max(H0, 1e-12))

    in_inf = False; ever_inf = False
    N_pre = 0.0; N_inf = 0.0; phi_i = 0.0
    prev_eps = 100.0; prev_N = 0.0; prev_phi = phi0
    t_since_B = 0.0

    for _ in range(max_steps):
        if chart == 1:
            n0, n1, n2, n3, n4, e0, e1, e2, e3, e4 = dp54_iso_ang(y0, y1, y2, y3, y4, h, model, alpha, V0, g_cur, rR_const, rS_const)
            en = abs(e0) / (rtol * max(abs(y0), abs(n0), 1e-8))
            r = abs(e1) / (rtol * max(abs(y1), abs(n1), 1e-8))
            if r > en: en = r
            r = abs(e2) / (rtol * max(abs(y2), abs(n2), 1e-8))
            if r > en: en = r
            if g_cur > 0.0:
                r = abs(e3) / (rtol * max(abs(y3), abs(n3), 1e-30))
                if r > en: en = r
            r = abs(e4) / (rtol * max(1.0, abs(y4), abs(n4)))
            if r > en: en = r

            if en <= 1.0 or h <= 1e-14:
                o0, o1, o2, o3, o4 = y0, y1, y2, y3, y4
                to = t
                y0, y1, y2, y3, y4 = n0, n1, n2, n3, n4
                if y3 < 0.0: y3 = 0.0
                t += h; steps += 1
                if (not bounced) and o4 > B_BOUNCE and y4 <= B_BOUNCE:
                    hb = h * (o4 - B_BOUNCE) / max(o4 - y4, 1e-30)
                    for _it in range(4):
                        b0, b1, b2, b3, b4, _, _, _, _, _ = dp54_iso_ang(o0, o1, o2, o3, o4, hb, model, alpha, V0, g_cur, rR_const, rS_const)
                        rRe = rR_const * math.exp(-4.0 * b0) if g_cur == 0.0 else max(0.0, b3)
                        rSe = rS_const * math.exp(-6.0 * b0)
                        dbb = -0.5 * GAMMA_BI * (b2*b2 + (4.0/3.0)*rRe + 2.0*rSe)
                        if abs(dbb) < 1e-30: break
                        hb = max(0.0, min(h, hb - (b4 - B_BOUNCE) / dbb))
                    b0, b1, b2, b3, b4, _, _, _, _, _ = dp54_iso_ang(o0, o1, o2, o3, o4, hb, model, alpha, V0, g_cur, rR_const, rS_const)
                    N_B = b0; phi_B = b1; dphi_B = b2
                    rR_B = rR_const * math.exp(-4.0 * N_B) if g_cur == 0.0 else max(0.0, b3)
                    rS_B = rS_const * math.exp(-6.0 * N_B)
                    rho_B = 0.5 * dphi_B * dphi_B + pot_V(phi_B, model, alpha, V0) + rR_B + rS_B
                    t_B = to + hb
                    bounced = True
                    if diss_off_at_bounce and g_cur > 0.0:
                        rR_const = rR_B * math.exp(4.0 * N_B)
                        g_cur = 0.0
                        y3 = rR_const * math.exp(-4.0 * y0)
                if bounced:
                    t_since_B = t - t_B
                rRe = rR_const * math.exp(-4.0 * y0) if g_cur == 0.0 else y3
                rSe = rS_const * math.exp(-6.0 * y0)
                rg = 3.0 * (math.sin(LAM * y4) ** 2) / (GL * GL)
                rm = 0.5 * y2 * y2 + pot_V(y1, model, alpha, V0) + rRe + rSe
                cr = abs(rg - rm) / max(rg, rm, 1e-300)
                if cr > max_C: max_C = cr
                if bounced and y4 < B_BOUNCE and rm < 0.5 * rho_sw:
                    y3 = rRe
                    chart = 2
                    prev_eps = 100.0; prev_N = y0; prev_phi = y1
                fac = min(3.0, max(0.2, 0.9 * (max(en, 1e-12) ** -0.2)))
                h = min(h * fac, 0.05)
            else:
                h = h * max(0.1, 0.9 * (en ** -0.25))
        else:
            sgn_H = -1.0 if chart == 0 else 1.0
            n0, n1, n2, n3, e0, e1, e2, e3 = dp54_iso_alg(y0, y1, y2, y3, h, sgn_H, model, alpha, V0, g_cur, rR_const, rS_const)
            if g_cur > 0.0 and n3 < 0.0: n3 = 0.0
            en = abs(e0) / (rtol * max(1.0, abs(y0), abs(n0)))
            r = abs(e1) / (rtol * max(abs(y1), abs(n1), 1e-7))
            if r > en: en = r
            r = abs(e2) / (rtol * max(abs(y2), abs(n2), 1e-13))
            if r > en: en = r
            if g_cur > 0.0:
                rho_est = 0.5*n2*n2 + pot_V(n1, model, alpha, V0) + n3 + (rS_const*math.exp(-6.0*n0) if rS_const>0.0 else 0.0)
                r = abs(e3) / (rtol * max(abs(y3), abs(n3), 1e-6 * rho_est, 1e-30))
                if r > en: en = r

            if en <= 1.0 or h <= 1e-14:
                y0, y1, y2, y3 = n0, n1, n2, n3
                t += h; steps += 1
                rRe = rR_const * math.exp(-4.0 * y0) if g_cur == 0.0 else max(0.0, y3)
                rSe = rS_const * math.exp(-6.0 * y0) if rS_const > 0.0 else 0.0
                rm = 0.5 * y2 * y2 + pot_V(y1, model, alpha, V0) + rRe + rSe

                if chart == 0:
                    if rm >= rho_sw:
                        ang = math.asin(math.sqrt(max(0.0, min(1.0, rm / RHO_C))))
                        y3 = rRe; y4 = PI_OVER_LAM - ang / LAM
                        chart = 1; h = min(h, 0.01)
                else:
                    t_since_B = t - t_B
                    fac_l = 1.0 - rm / RHO_C
                    H2 = (rm / 3.0) * fac_l
                    dH = -0.5 * (y2*y2 + (4.0/3.0)*rRe + 2.0*rSe) * (1.0 - 2.0 * rm / RHO_C)
                    cur_eps = -dH / max(H2, 1e-300)

                    if (not ever_inf) and prev_eps >= 1.0 and cur_eps < 1.0:
                        frac_e = (1.0 - prev_eps) / (cur_eps - prev_eps)
                        phi_st = prev_phi + frac_e * (y1 - prev_phi)
                        if not (model >= 2 and phi_st < 0.0):
                            N_st = prev_N + frac_e * (y0 - prev_N)
                            N_pre = N_st - N_B
                            phi_i = phi_st
                            in_inf = True; ever_inf = True
                    elif in_inf and prev_eps < 1.0 and cur_eps >= 1.0:
                        frac_e = (1.0 - prev_eps) / (cur_eps - prev_eps)
                        N_end = prev_N + frac_e * (y0 - prev_N)
                        N_inf = N_end - (N_B + N_pre)
                        return 0, N_pre, N_inf, N_pre + N_inf, phi_B, dphi_B, rR_B/max(rho_B,1e-300), rS_B/max(rho_B,1e-300), max_C, phi_i, t_B, steps

                    if use_sr_tail and in_inf and (y0 - N_B - N_pre) > 2.0 and cur_eps < 5e-3:
                        if (rRe + rSe) / max(rm, 1e-300) < 1e-6:
                            if (model == 0 and y1*y2 < 0.0 and abs(y1) > phi_end + 1.0) or \
                               (model == 1 and y1*y2 < 0.0 and abs(y1) > phi_end + 0.5) or \
                               (model >= 2 and y1 > phi_end + 0.5 and y2 < 0.0):
                                N_rem = sr_N_remaining(abs(y1), phi_end, model, alpha)
                                if N_rem > 300.0:
                                    N_inf = (y0 - N_B - N_pre) + N_rem
                                    return 3, N_pre, N_inf, N_pre + N_inf, phi_B, dphi_B, rR_B/max(rho_B,1e-300), rS_B/max(rho_B,1e-300), max_C, phi_i, t_B, steps

                    if (not ever_inf) and t_since_B > 5.0 / max(m_eff, 1e-12):
                        rho_phi = 0.5 * y2 * y2 + pot_V(y1, model, alpha, V0)
                        if rho_phi < pot_V(phi_end, model, alpha, V0) and abs(y1) < phi_end:
                            return 2, 0.0, 0.0, 0.0, phi_B, dphi_B, rR_B/max(rho_B,1e-300), rS_B/max(rho_B,1e-300), max_C, 0.0, t_B, steps

                    prev_eps = cur_eps; prev_N = y0; prev_phi = y1

                fac = min(4.0, max(0.2, 0.9 * (max(en, 1e-12) ** -0.2)))
                h = h * fac
                H_now = math.sqrt(max(0.0, (rm / 3.0) * (1.0 - rm / RHO_C)))
                if chart == 0:
                    h_cap = min(0.35 / max(m_eff, 1e-12), 0.12 / max(H_now, 1e-12))
                    if h > h_cap: h = h_cap
                elif not ever_inf:
                    h_cap = min(0.35 / max(m_eff, 1e-12), 0.2 / max(H_now, 1e-12)) if t_since_B < 20.0 / max(m_eff, 1e-12) else 0.3 / max(H_now, 1e-12)
                    if h > h_cap: h = h_cap
            else:
                h = h * max(0.1, 0.9 * (en ** -0.25))

    return 1, N_pre, N_inf, N_pre + N_inf, phi_B, dphi_B, rR_B/max(rho_B,1e-300), rS_B/max(rho_B,1e-300), max_C, phi_i, t_B, steps

# ---------------------------------------------------------------------
# Zero-allocation scalar DP54 steppers (exact Ashtekar-Wilson-Ewing Bianchi-I)
# ---------------------------------------------------------------------
@njit
def sigQ2_from_d(d12, d13):
    d23 = d13 - d12
    s12 = math.sin(0.5 * d12)
    s13 = math.sin(0.5 * d13)
    s23 = math.sin(0.5 * d23)
    return (2.0 / (9.0 * GL * GL)) * (s12 * s12 + s13 * s13 + s23 * s23)

@njit
def rhs_BI_alg(y0, y1, y2, y3, sgn_H, model, alpha, V0, g_diss, rR_const, d12_0, d13_0):
    rR_eff = rR_const * math.exp(-4.0 * y0) if (g_diss == 0.0 and rR_const > 0.0) else (y3 if y3 > 0.0 else 0.0)
    e3 = math.exp(-3.0 * y0)
    sigQ2 = sigQ2_from_d(d12_0 * e3, d13_0 * e3)
    rho = 0.5 * y2 * y2 + pot_V(y1, model, alpha, V0) + rR_eff
    t_sum = 1.5 * sigQ2 + rho / 3.0
    H2 = sigQ2 + rho / 3.0 - GL * GL * t_sum * t_sum
    if H2 < 0.0: H2 = 0.0
    H = sgn_H * math.sqrt(H2)
    dV = pot_dV(y1, model, alpha, V0)
    ddphi = -(3.0 * H + g_diss) * y2 - dV
    drR = -4.0 * H * rR_eff + g_diss * y2 * y2 if g_diss > 0.0 else 0.0
    return H, y2, ddphi, drR

@njit
def dp54_BI_alg(y0, y1, y2, y3, h, sgn_H, model, alpha, V0, g_diss, rR_const, d12_0, d13_0):
    k10, k11, k12, k13 = rhs_BI_alg(y0, y1, y2, y3, sgn_H, model, alpha, V0, g_diss, rR_const, d12_0, d13_0)
    k20, k21, k22, k23 = rhs_BI_alg(y0+h*0.2*k10, y1+h*0.2*k11, y2+h*0.2*k12, y3+h*0.2*k13, sgn_H, model, alpha, V0, g_diss, rR_const, d12_0, d13_0)
    c1, c2 = 3.0/40.0, 9.0/40.0
    k30, k31, k32, k33 = rhs_BI_alg(y0+h*(c1*k10+c2*k20), y1+h*(c1*k11+c2*k21), y2+h*(c1*k12+c2*k22), y3+h*(c1*k13+c2*k23), sgn_H, model, alpha, V0, g_diss, rR_const, d12_0, d13_0)
    c1, c2, c3 = 44.0/45.0, -56.0/15.0, 32.0/9.0
    k40, k41, k42, k43 = rhs_BI_alg(y0+h*(c1*k10+c2*k20+c3*k30), y1+h*(c1*k11+c2*k21+c3*k31), y2+h*(c1*k12+c2*k22+c3*k32), y3+h*(c1*k13+c2*k23+c3*k33), sgn_H, model, alpha, V0, g_diss, rR_const, d12_0, d13_0)
    c1, c2, c3, c4 = 19372.0/6561.0, -25360.0/2187.0, 64448.0/6561.0, -212.0/729.0
    k50, k51, k52, k53 = rhs_BI_alg(y0+h*(c1*k10+c2*k20+c3*k30+c4*k40), y1+h*(c1*k11+c2*k21+c3*k31+c4*k41), y2+h*(c1*k12+c2*k22+c3*k32+c4*k42), y3+h*(c1*k13+c2*k23+c3*k33+c4*k43), sgn_H, model, alpha, V0, g_diss, rR_const, d12_0, d13_0)
    c1, c2, c3, c4, c5 = 9017.0/3168.0, -355.0/33.0, 46732.0/5247.0, 49.0/176.0, -5103.0/18656.0
    k60, k61, k62, k63 = rhs_BI_alg(y0+h*(c1*k10+c2*k20+c3*k30+c4*k40+c5*k50), y1+h*(c1*k11+c2*k21+c3*k31+c4*k41+c5*k51), y2+h*(c1*k12+c2*k22+c3*k32+c4*k42+c5*k52), y3+h*(c1*k13+c2*k23+c3*k33+c4*k43+c5*k53), sgn_H, model, alpha, V0, g_diss, rR_const, d12_0, d13_0)
    b1, b3, b4, b5, b6 = 35.0/384.0, 500.0/1113.0, 125.0/192.0, -2187.0/6784.0, 11.0/84.0
    n0 = y0 + h*(b1*k10 + b3*k30 + b4*k40 + b5*k50 + b6*k60)
    n1 = y1 + h*(b1*k11 + b3*k31 + b4*k41 + b5*k51 + b6*k61)
    n2 = y2 + h*(b1*k12 + b3*k32 + b4*k42 + b5*k52 + b6*k62)
    n3 = y3 + h*(b1*k13 + b3*k33 + b4*k43 + b5*k53 + b6*k63)
    k70, k71, k72, k73 = rhs_BI_alg(n0, n1, n2, n3, sgn_H, model, alpha, V0, g_diss, rR_const, d12_0, d13_0)
    d1, d3, d4, d5, d6, d7 = 71.0/57600.0, -71.0/16695.0, 71.0/1920.0, -17253.0/339200.0, 22.0/525.0, -1.0/40.0
    e0 = h*(d1*k10 + d3*k30 + d4*k40 + d5*k50 + d6*k60 + d7*k70)
    e1 = h*(d1*k11 + d3*k31 + d4*k41 + d5*k51 + d6*k61 + d7*k71)
    e2 = h*(d1*k12 + d3*k32 + d4*k42 + d5*k52 + d6*k62 + d7*k72)
    e3 = h*(d1*k13 + d3*k33 + d4*k43 + d5*k53 + d6*k63 + d7*k73)
    return n0, n1, n2, n3, e0, e1, e2, e3

@njit
def rhs_BI_ang(y0, y1, y2, y3, h1, h2, h3, model, alpha, V0, g_diss, rR_const):
    rR_eff = rR_const * math.exp(-4.0 * y0) if (g_diss == 0.0 and rR_const > 0.0) else (y3 if y3 > 0.0 else 0.0)
    s1 = math.sin(h1); s2 = math.sin(h2); s3 = math.sin(h3)
    c1 = math.cos(h1); c2 = math.cos(h2); c3 = math.cos(h3)
    H = (math.sin(h1+h2) + math.sin(h2+h3) + math.sin(h3+h1)) / (6.0 * GL)
    d12 = h2 - h1; d13 = h3 - h1; d23 = h3 - h2
    mat = -0.5 * GL * (y2 * y2 + (4.0 / 3.0) * rR_eff)
    inv2gl = 0.5 / GL
    dh1 = inv2gl * (d12 * (s1 + s3) * c2 + d13 * (s1 + s2) * c3) + mat
    dh2 = inv2gl * (d23 * (s2 + s1) * c3 - d12 * (s2 + s3) * c1) + mat
    dh3 = inv2gl * (-d13 * (s3 + s2) * c1 - d23 * (s3 + s1) * c2) + mat
    dV = pot_dV(y1, model, alpha, V0)
    ddphi = -(3.0 * H + g_diss) * y2 - dV
    drR = -4.0 * H * rR_eff + g_diss * y2 * y2 if g_diss > 0.0 else 0.0
    return H, y2, ddphi, drR, dh1, dh2, dh3

@njit
def dp54_BI_ang(y0, y1, y2, y3, y4, y5, y6, h, model, alpha, V0, g_diss, rR_const):
    k10,k11,k12,k13,k14,k15,k16 = rhs_BI_ang(y0,y1,y2,y3,y4,y5,y6,model,alpha,V0,g_diss,rR_const)
    k20,k21,k22,k23,k24,k25,k26 = rhs_BI_ang(y0+h*0.2*k10,y1+h*0.2*k11,y2+h*0.2*k12,y3+h*0.2*k13,y4+h*0.2*k14,y5+h*0.2*k15,y6+h*0.2*k16,model,alpha,V0,g_diss,rR_const)
    c1,c2=3.0/40.0,9.0/40.0
    k30,k31,k32,k33,k34,k35,k36 = rhs_BI_ang(y0+h*(c1*k10+c2*k20),y1+h*(c1*k11+c2*k21),y2+h*(c1*k12+c2*k22),y3+h*(c1*k13+c2*k23),y4+h*(c1*k14+c2*k24),y5+h*(c1*k15+c2*k25),y6+h*(c1*k16+c2*k26),model,alpha,V0,g_diss,rR_const)
    c1,c2,c3=44.0/45.0,-56.0/15.0,32.0/9.0
    k40,k41,k42,k43,k44,k45,k46 = rhs_BI_ang(y0+h*(c1*k10+c2*k20+c3*k30),y1+h*(c1*k11+c2*k21+c3*k31),y2+h*(c1*k12+c2*k22+c3*k32),y3+h*(c1*k13+c2*k23+c3*k33),y4+h*(c1*k14+c2*k24+c3*k34),y5+h*(c1*k15+c2*k25+c3*k35),y6+h*(c1*k16+c2*k26+c3*k36),model,alpha,V0,g_diss,rR_const)
    c1,c2,c3,c4=19372.0/6561.0,-25360.0/2187.0,64448.0/6561.0,-212.0/729.0
    k50,k51,k52,k53,k54,k55,k56 = rhs_BI_ang(y0+h*(c1*k10+c2*k20+c3*k30+c4*k40),y1+h*(c1*k11+c2*k21+c3*k31+c4*k41),y2+h*(c1*k12+c2*k22+c3*k32+c4*k42),y3+h*(c1*k13+c2*k23+c3*k33+c4*k43),y4+h*(c1*k14+c2*k24+c3*k34+c4*k44),y5+h*(c1*k15+c2*k25+c3*k35+c4*k45),y6+h*(c1*k16+c2*k26+c3*k36+c4*k46),model,alpha,V0,g_diss,rR_const)
    c1,c2,c3,c4,c5=9017.0/3168.0,-355.0/33.0,46732.0/5247.0,49.0/176.0,-5103.0/18656.0
    k60,k61,k62,k63,k64,k65,k66 = rhs_BI_ang(y0+h*(c1*k10+c2*k20+c3*k30+c4*k40+c5*k50),y1+h*(c1*k11+c2*k21+c3*k31+c4*k41+c5*k51),y2+h*(c1*k12+c2*k22+c3*k32+c4*k42+c5*k52),y3+h*(c1*k13+c2*k23+c3*k33+c4*k43+c5*k53),y4+h*(c1*k14+c2*k24+c3*k34+c4*k44+c5*k54),y5+h*(c1*k15+c2*k25+c3*k35+c4*k45+c5*k55),y6+h*(c1*k16+c2*k26+c3*k36+c4*k46+c5*k56),model,alpha,V0,g_diss,rR_const)
    b1,b3,b4,b5,b6=35.0/384.0,500.0/1113.0,125.0/192.0,-2187.0/6784.0,11.0/84.0
    n0=y0+h*(b1*k10+b3*k30+b4*k40+b5*k50+b6*k60)
    n1=y1+h*(b1*k11+b3*k31+b4*k41+b5*k51+b6*k61)
    n2=y2+h*(b1*k12+b3*k32+b4*k42+b5*k52+b6*k62)
    n3=y3+h*(b1*k13+b3*k33+b4*k43+b5*k53+b6*k63)
    n4=y4+h*(b1*k14+b3*k34+b4*k44+b5*k54+b6*k64)
    n5=y5+h*(b1*k15+b3*k35+b4*k45+b5*k55+b6*k65)
    n6=y6+h*(b1*k16+b3*k36+b4*k46+b5*k56+b6*k66)
    k70,k71,k72,k73,k74,k75,k76 = rhs_BI_ang(n0,n1,n2,n3,n4,n5,n6,model,alpha,V0,g_diss,rR_const)
    d1,d3,d4,d5,d6,d7=71.0/57600.0,-71.0/16695.0,71.0/1920.0,-17253.0/339200.0,22.0/525.0,-1.0/40.0
    e0=h*(d1*k10+d3*k30+d4*k40+d5*k50+d6*k60+d7*k70)
    e1=h*(d1*k11+d3*k31+d4*k41+d5*k51+d6*k61+d7*k71)
    e2=h*(d1*k12+d3*k32+d4*k42+d5*k52+d6*k62+d7*k72)
    e3=h*(d1*k13+d3*k33+d4*k43+d5*k53+d6*k63+d7*k73)
    e4=h*(d1*k14+d3*k34+d4*k44+d5*k54+d6*k64+d7*k74)
    e5=h*(d1*k15+d3*k35+d4*k45+d5*k55+d6*k65+d7*k75)
    e6=h*(d1*k16+d3*k36+d4*k46+d5*k56+d6*k66+d7*k76)
    return n0,n1,n2,n3,n4,n5,n6, e0,e1,e2,e3,e4,e5,e6

@njit
def solve_hbar_contracting(rho, d12, d13):
    d1 = -(d12 + d13) / 3.0
    d2 = d1 + d12
    d3 = d1 + d13
    A = math.cos(d1) + math.cos(d2) + math.cos(d3)
    B = -(math.sin(d1) + math.sin(d2) + math.sin(d3))
    C = (math.cos(d1 - d2) + math.cos(d1 - d3) + math.cos(d2 - d3)) - 2.0 * GL * GL * rho
    R = math.hypot(A, B)
    phi_AB = math.atan2(B, A)
    val = min(1.0, max(-1.0, C / R))
    ang = math.acos(val)
    wb = 0.5 * (phi_AB + ang)
    if wb <= 0.0 or wb > 0.5 * math.pi:
        wb = 0.5 * (phi_AB - ang)
    for _ in range(6):
        w1, w2, w3 = wb - d1, wb - d2, wb - d3
        f = (math.sin(w1)*math.sin(w2) + math.sin(w2)*math.sin(w3) + math.sin(w3)*math.sin(w1)) - GL*GL*rho
        df = math.sin(w1+w2) + math.sin(w2+w3) + math.sin(w3+w1)
        if abs(df) < 1e-30: break
        wb = wb - f / df
    return math.pi - (wb - d1), math.pi - (wb - d2), math.pi - (wb - d3)

@njit
def solve_hbar_bounce(d12, d13):
    d1 = -(d12 + d13) / 3.0
    d2 = d1 + d12
    d3 = d1 + d13
    A = math.cos(d1) + math.cos(d2) + math.cos(d3)
    B = math.sin(d1) + math.sin(d2) + math.sin(d3)
    hb = 0.5 * (math.pi + math.atan2(B, A))
    return hb + d1, hb + d2, hb + d3

@njit
def integrate_BI(d12_0, d13_0, phi0, dphi0, rR0,
                 model, alpha, V0, phi_end, g_diss,
                 rtol=1e-11, max_steps=200000, diss_off_at_bounce=True, start_at_bounce=False):
    m_eff = math.sqrt(V0) if model == 0 else math.sqrt(V0 / (3.0 * alpha))
    rR_const = rR0 if g_diss == 0.0 else 0.0
    sw = 1e-2

    rho0 = 0.5 * dphi0 * dphi0 + pot_V(phi0, model, alpha, V0) + rR0
    sig0 = sigQ2_from_d(d12_0, d13_0)
    x0 = GL * GL * sig0
    y0_d = rho0 / RHO_C

    N_B = 0.0; phi_B = phi0; dphi_B = dphi0
    x_B = x0; y_B = y0_d
    om_sigB = x0 / max(x0 + y0_d, 1e-300)
    om_RB = (rR0 / RHO_C) / max(x0 + y0_d, 1e-300)
    max_C = 0.0; max_cas_d = 0.0; t_B = 0.0; t = 0.0; steps = 0

    if start_at_bounce:
        chart = 1
        h1, h2, h3 = solve_hbar_bounce(d12_0, d13_0)
        y0, y1, y2, y3, y4, y5, y6 = 0.0, phi0, dphi0, rR0, h1, h2, h3
        bounced = True; g_cur = 0.0; h = 0.002
    elif x0 + y0_d >= sw:
        chart = 1
        h1, h2, h3 = solve_hbar_contracting(rho0, d12_0, d13_0)
        y0, y1, y2, y3, y4, y5, y6 = 0.0, phi0, dphi0, rR0, h1, h2, h3
        bounced = False; g_cur = g_diss; h = 0.002
    else:
        chart = 0
        y0, y1, y2, y3, y4, y5, y6 = 0.0, phi0, dphi0, rR0, 0.0, 0.0, 0.0
        bounced = False; g_cur = g_diss
        H0 = math.sqrt(max(1e-300, sig0 + rho0 / 3.0))
        h = min(0.08 / max(m_eff, 1e-12), 0.05 / max(H0, 1e-12))

    in_inf = False; ever_inf = False
    N_pre = 0.0; N_inf = 0.0; phi_i = 0.0
    prev_H = -1.0; prev_eps = 100.0; prev_N = 0.0; prev_phi = phi0
    t_since_B = 0.0

    for _ in range(max_steps):
        if chart == 1:
            n0,n1,n2,n3,n4,n5,n6,e0,e1,e2,e3,e4,e5,e6 = dp54_BI_ang(y0,y1,y2,y3,y4,y5,y6,h,model,alpha,V0,g_cur,rR_const)
            en = abs(e0)/(rtol*max(abs(y0),abs(n0),1e-8))
            r = abs(e1)/(rtol*max(abs(y1),abs(n1),1e-8))
            if r>en: en=r
            r = abs(e2)/(rtol*max(abs(y2),abs(n2),1e-8))
            if r>en: en=r
            if g_cur > 0.0:
                r = abs(e3)/(rtol*max(abs(y3),abs(n3),1e-30))
                if r>en: en=r
            r = abs(e4)/(rtol*max(1.0,abs(y4),abs(n4)))
            if r>en: en=r
            r = abs(e5)/(rtol*max(1.0,abs(y5),abs(n5)))
            if r>en: en=r
            r = abs(e6)/(rtol*max(1.0,abs(y6),abs(n6)))
            if r>en: en=r

            if en <= 1.0 or h <= 1e-14:
                o0,o1,o2,o3,o4,o5,o6 = y0,y1,y2,y3,y4,y5,y6
                to = t
                y0,y1,y2,y3,y4,y5,y6 = n0,n1,n2,n3,n4,n5,n6
                if y3 < 0.0: y3 = 0.0
                t += h; steps += 1
                Hn = (math.sin(y4+y5) + math.sin(y5+y6) + math.sin(y6+y4)) / (6.0 * GL)
                if (not bounced) and prev_H < 0.0 and Hn >= 0.0:
                    hb = h * (-prev_H) / max(Hn - prev_H, 1e-30)
                    for _it in range(4):
                        b0,b1,b2,b3,b4,b5,b6,_,_,_,_,_,_,_ = dp54_BI_ang(o0,o1,o2,o3,o4,o5,o6,hb,model,alpha,V0,g_cur,rR_const)
                        Hb = (math.sin(b4+b5) + math.sin(b5+b6) + math.sin(b6+b4)) / (6.0 * GL)
                        if abs(Hb) < 1e-14: break
                        eps_t = 1e-6 * max(h, 1e-6)
                        _,_,_,_,p4,p5,p6,_,_,_,_,_,_,_ = dp54_BI_ang(o0,o1,o2,o3,o4,o5,o6,hb+eps_t,model,alpha,V0,g_cur,rR_const)
                        Hp = (math.sin(p4+p5) + math.sin(p5+p6) + math.sin(p6+p4)) / (6.0 * GL)
                        dHdt = (Hp - Hb) / eps_t
                        if abs(dHdt) < 1e-30: break
                        hb = max(0.0, min(h, hb - Hb / dHdt))
                    b0,b1,b2,b3,b4,b5,b6,_,_,_,_,_,_,_ = dp54_BI_ang(o0,o1,o2,o3,o4,o5,o6,hb,model,alpha,V0,g_cur,rR_const)
                    N_B = b0; phi_B = b1; dphi_B = b2
                    rR_B = rR_const * math.exp(-4.0 * N_B) if g_cur == 0.0 else max(0.0, b3)
                    rm_B = 0.5 * dphi_B * dphi_B + pot_V(phi_B, model, alpha, V0) + rR_B
                    sig_B = sigQ2_from_d(b5 - b4, b6 - b4)
                    x_B = GL * GL * sig_B
                    y_B = rm_B / RHO_C
                    y_RB = rR_B / RHO_C
                    om_sigB = x_B / max(x_B + y_B, 1e-300)
                    om_RB = y_RB / max(x_B + y_B, 1e-300)
                    t_B = to + hb
                    bounced = True
                    if diss_off_at_bounce and g_cur > 0.0:
                        rR_const = rR_B * math.exp(4.0 * N_B)
                        g_cur = 0.0
                        y3 = rR_const * math.exp(-4.0 * y0)
                if bounced: t_since_B = t - t_B
                rRe = rR_const * math.exp(-4.0 * y0) if g_cur == 0.0 else y3
                rg = (math.sin(y4)*math.sin(y5) + math.sin(y5)*math.sin(y6) + math.sin(y6)*math.sin(y4)) / (GL * GL)
                rm = 0.5 * y2 * y2 + pot_V(y1, model, alpha, V0) + rRe
                sig_n = sigQ2_from_d(y5 - y4, y6 - y4)
                cr = abs(rg - rm) / max(rg, rm, 3.0 * sig_n, 1e-300)
                if cr > max_C: max_C = cr
                if d13_0 > 0.0:
                    cd = abs((y6 - y4) * math.exp(3.0 * y0) - d13_0) / d13_0
                    if cd > max_cas_d: max_cas_d = cd
                prev_H = Hn
                if bounced and (GL * GL * sig_n + rm / RHO_C) < 0.5 * sw:
                    y3 = rRe; chart = 2
                    prev_eps = 100.0; prev_N = y0; prev_phi = y1
                fac = min(3.0, max(0.2, 0.9 * (max(en, 1e-12) ** -0.2)))
                h = min(h * fac, 0.04)
            else:
                h = h * max(0.1, 0.9 * (en ** -0.25))
        else:
            sgn_H = -1.0 if chart == 0 else 1.0
            n0,n1,n2,n3,e0,e1,e2,e3 = dp54_BI_alg(y0,y1,y2,y3,h,sgn_H,model,alpha,V0,g_cur,rR_const,d12_0,d13_0)
            if g_cur > 0.0 and n3 < 0.0: n3 = 0.0
            en = abs(e0)/(rtol*max(1.0,abs(y0),abs(n0)))
            r = abs(e1)/(rtol*max(abs(y1),abs(n1),1e-7))
            if r>en: en=r
            r = abs(e2)/(rtol*max(abs(y2),abs(n2),1e-13))
            if r>en: en=r
            if g_cur > 0.0:
                rho_est = 0.5*n2*n2 + pot_V(n1, model, alpha, V0) + n3
                r = abs(e3)/(rtol*max(abs(y3),abs(n3),1e-6*rho_est,1e-30))
                if r>en: en=r

            if en <= 1.0 or h <= 1e-14:
                y0,y1,y2,y3 = n0,n1,n2,n3
                t += h; steps += 1
                rRe = rR_const * math.exp(-4.0 * y0) if g_cur == 0.0 else max(0.0, y3)
                rm = 0.5 * y2 * y2 + pot_V(y1, model, alpha, V0) + rRe
                e3_s = math.exp(-3.0 * y0)
                sig_n = sigQ2_from_d(d12_0 * e3_s, d13_0 * e3_s)
                xn = GL * GL * sig_n
                yn_d = rm / RHO_C
                if chart == 0:
                    if xn + yn_d >= sw:
                        h1, h2, h3 = solve_hbar_contracting(rm, d12_0 * e3_s, d13_0 * e3_s)
                        y3 = rRe; y4, y5, y6 = h1, h2, h3
                        prev_H = (math.sin(h1+h2) + math.sin(h2+h3) + math.sin(h3+h1)) / (6.0 * GL)
                        chart = 1; h = min(h, 0.01)
                else:
                    t_since_B = t - t_B
                    t_sum = 1.5 * sig_n + rm / 3.0
                    H2 = max(1e-300, sig_n + rm / 3.0 - GL * GL * t_sum * t_sum)
                    rho_plus_P = y2*y2 + (4.0/3.0)*rRe
                    dH = (-3.0 * sig_n - 0.5 * rho_plus_P) * (1.0 - 2.0 * GL * GL * t_sum)
                    cur_eps = -dH / H2

                    if (not ever_inf) and prev_eps >= 1.0 and cur_eps < 1.0:
                        frac_e = (1.0 - prev_eps) / (cur_eps - prev_eps)
                        phi_st = prev_phi + frac_e * (y1 - prev_phi)
                        if not (model >= 2 and phi_st < 0.0):
                            N_st = prev_N + frac_e * (y0 - prev_N)
                            N_pre = N_st - N_B
                            phi_i = phi_st
                            in_inf = True; ever_inf = True
                    elif in_inf and prev_eps < 1.0 and cur_eps >= 1.0:
                        frac_e = (1.0 - prev_eps) / (cur_eps - prev_eps)
                        N_end = prev_N + frac_e * (y0 - prev_N)
                        N_inf = N_end - (N_B + N_pre)
                        return 0, N_pre, N_inf, N_pre + N_inf, phi_B, dphi_B, om_RB, om_sigB, x_B, y_B, max_C, max_cas_d, phi_i, t_B, steps

                    if in_inf and (y0 - N_B - N_pre) > 2.0 and cur_eps < 5e-3:
                        if sig_n / H2 < 1e-6 and rRe / max(rm, 1e-300) < 1e-6:
                            if (model == 0 and y1*y2 < 0.0 and abs(y1) > phi_end + 1.0) or \
                               (model == 1 and y1*y2 < 0.0 and abs(y1) > phi_end + 0.5) or \
                               (model >= 2 and y1 > phi_end + 0.5 and y2 < 0.0):
                                N_rem = sr_N_remaining(abs(y1), phi_end, model, alpha)
                                if N_rem > 300.0:
                                    N_inf = (y0 - N_B - N_pre) + N_rem
                                    return 3, N_pre, N_inf, N_pre + N_inf, phi_B, dphi_B, om_RB, om_sigB, x_B, y_B, max_C, max_cas_d, phi_i, t_B, steps

                    if (not ever_inf) and t_since_B > 5.0 / max(m_eff, 1e-12):
                        rho_phi = 0.5 * y2 * y2 + pot_V(y1, model, alpha, V0)
                        if rho_phi < pot_V(phi_end, model, alpha, V0) and abs(y1) < phi_end:
                            return 2, 0.0, 0.0, 0.0, phi_B, dphi_B, om_RB, om_sigB, x_B, y_B, max_C, max_cas_d, 0.0, t_B, steps

                    prev_eps = cur_eps; prev_N = y0; prev_phi = y1

                fac = min(4.0, max(0.2, 0.9 * (max(en, 1e-12) ** -0.2)))
                h = h * fac
                H_now = math.sqrt(max(0.0, sig_n + rm / 3.0))
                if chart == 0:
                    h_cap = min(0.35 / max(m_eff, 1e-12), 0.12 / max(H_now, 1e-12))
                    if h > h_cap: h = h_cap
                elif not ever_inf:
                    h_cap = min(0.35 / max(m_eff, 1e-12), 0.2 / max(H_now, 1e-12)) if t_since_B < 20.0 / max(m_eff, 1e-12) else 0.3 / max(H_now, 1e-12)
                    if h > h_cap: h = h_cap
            else:
                h = h * max(0.1, 0.9 * (en ** -0.25))

    return 1, N_pre, N_inf, N_pre + N_inf, phi_B, dphi_B, om_RB, om_sigB, x_B, y_B, max_C, max_cas_d, phi_i, t_B, steps

def d_from_sigQ2(sigQ2_0, S_param):
    if sigQ2_0 <= 0.0:
        return 0.0, 0.0
    def f(d):
        return float(sigQ2_from_d(0.5 * (1.0 + S_param) * d, d)) - sigQ2_0
    # Upper bracket: at d=pi, sigQ2 reaches at least 4/(9*GL^2) (exact bounce max for S=+-1),
    # and for S=0 it reaches 1/(3*GL^2) < 4/(9*GL^2); for small S, d_max is 2*pi/(1+|S|) or pi.
    hi = math.pi
    if f(hi) < 0.0:
        hi = 2.0 * math.pi / (1.0 + abs(S_param))
    d = brentq(f, 0.0, hi, xtol=1e-15, rtol=1e-15)
    return 0.5 * (1.0 + S_param) * d, d

def bounce_xy_from_ratio(x_frac, y_R_frac_of_y):
    if x_frac <= 0.0:
        y_B = 1.0; x_B = 0.0
    else:
        r = x_frac / (1.0 - x_frac)
        y_B = (1.0 + r) / (1.0 + 1.5 * r) ** 2
        x_B = r * y_B
    y_RB = y_R_frac_of_y * y_B
    return x_B, y_B, y_RB, y_B - y_RB

@njit
def sample_iso_batch(deltas, rho0, omR0, omS0, model, alpha, V0, phi_end, g_diss, rtol=1e-11, diss_off=True):
    M = len(deltas)
    N_pre = np.empty(M); N_inf = np.empty(M); N_tot = np.empty(M)
    om_RB = np.empty(M); om_SB = np.empty(M); dphi_B = np.empty(M)
    st = np.empty(M, dtype=np.int64); max_C = np.empty(M); phi_B = np.empty(M)
    rR0 = omR0 * rho0
    rS0 = omS0 * rho0
    rhop0 = max(0.0, (1.0 - omR0 - omS0) * rho0)
    amp_dp = math.sqrt(2.0 * rhop0)
    for i in range(M):
        d = deltas[i]
        sd = math.sin(d)
        sgn = 1.0 if sd >= 0.0 else -1.0
        phi0 = invert_V_exact(rhop0 * sd * sd, sgn, model, alpha, V0)
        res = integrate_iso(phi0, amp_dp * math.cos(d), rR0, rS0, False,
                            model, alpha, V0, phi_end, g_diss, rtol, 200000, diss_off, True)
        st[i] = res[0]; N_pre[i] = res[1]; N_inf[i] = res[2]; N_tot[i] = res[3]
        phi_B[i] = res[4]; dphi_B[i] = res[5]; om_RB[i] = res[6]; om_SB[i] = res[7]; max_C[i] = res[8]
    return N_pre, N_inf, N_tot, om_RB, om_SB, dphi_B, st, max_C, phi_B

@njit
def sample_BI_batch(deltas, rho0, d12_0, d13_0, omR0, model, alpha, V0, phi_end, g_diss, rtol=1e-11):
    M = len(deltas)
    N_pre = np.empty(M); N_inf = np.empty(M); N_tot = np.empty(M)
    om_RB = np.empty(M); om_SB = np.empty(M); dphi_B = np.empty(M)
    st = np.empty(M, dtype=np.int64); max_C = np.empty(M); max_cas = np.empty(M); phi_B = np.empty(M)
    rR0 = omR0 * rho0
    rhop0 = max(0.0, (1.0 - omR0) * rho0)
    amp_dp = math.sqrt(2.0 * rhop0)
    for i in range(M):
        d = deltas[i]
        sd = math.sin(d)
        sgn = 1.0 if sd >= 0.0 else -1.0
        phi0 = invert_V_exact(rhop0 * sd * sd, sgn, model, alpha, V0)
        res = integrate_BI(d12_0, d13_0, phi0, amp_dp * math.cos(d), rR0,
                           model, alpha, V0, phi_end, g_diss, rtol, 200000, True, False)
        st[i] = res[0]; N_pre[i] = res[1]; N_inf[i] = res[2]; N_tot[i] = res[3]
        phi_B[i] = res[4]; dphi_B[i] = res[5]; om_RB[i] = res[6]; om_SB[i] = res[7]
        max_C[i] = res[10]; max_cas[i] = res[11]
    return N_pre, N_inf, N_tot, om_RB, om_SB, dphi_B, st, max_C, max_cas, phi_B

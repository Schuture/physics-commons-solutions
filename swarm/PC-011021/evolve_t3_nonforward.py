#!/usr/bin/env python3
"""Vectorized one-loop BMP09 non-forward twist-3 evolution solver for OAM moments.

Implements the complete flavor-singlet and flavor-nonsinglet one-loop renormalization
Hamiltonian H^+ = [[H_QQ^+, H_QF^+], [H_FQ^+, H_FF^+]] from Braun, Manashov, Pirnay
(PRD 80, 114002 (2009); Erratum PRD 86, 119902 (2012)) on the shifted hyperplane:
    u_1 + u_2 + u_3 = 2*xi,   -(1 - xi) <= u_k <= 1 + xi,
with u_1 = xi - x_2, u_2 = x_2 - x_1, u_3 = x_1 + xi.

Fixes relative to BMP09 Eq. (52) and Pirnay's C++ code (arXiv:1307.1272):
  1. Matrix Eq. (52) coefficient alpha_s/(4*pi) -> alpha_s/(2*pi), matching d/dt_P = -H^+
     with t_P = (1/b_0) ln(alpha_s(mu_0)/alpha_s(mu)) = (1/b_0) ln(ln(mu^2/Lam^2)/ln(mu_0^2/Lam^2)).
     (Note HY19 Eq. (t) defines t_HY = 2*t_P, so d/dt_HY = -(1/2) H^+.)
  2. b_0 = (11/3)*N_c - (2/3)*n_f with NO extra factor of N_c multiplying b_0 (fffkernels.h).
  3. Proper update of F^+ between outer evolution steps (t3evol.cpp:394 omission).

Outputs JSON summary to evolution_results.json in the script directory.
"""
import json
import os
import time
import numpy as np
from scipy.integrate import quad

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def Theta_arr(a, b, c=None):
    """BMP09 Theta(a,b,c) with exact trapezoidal half-weight at interior jump c == 0."""
    if c is None:
        return ((a > 0) & (b > 0)).astype(float) - ((a < 0) & (b < 0)).astype(float)
    pos = (a > 0) & (b > 0)
    neg = (a < 0) & (b < 0)
    s = np.where(c > 1e-12, 1.0, np.where(c < -1e-12, 0.0, 0.5))
    sn = np.where(c < -1e-12, 1.0, np.where(c > 1e-12, 0.0, 0.5))
    return pos.astype(float) * s - neg.astype(float) * sn


def safe_div(num, den):
    num_a, den_a = np.broadcast_arrays(num, den)
    out = np.zeros_like(num_a, dtype=float)
    m = np.abs(den_a) > 1e-14
    out[m] = num_a[m] / den_a[m]
    return out


# ---------------- Two-particle kernel evaluators on fixed s = u1 + u2 = v1 + v2 slice ----------------

def K_Hplus(u1, u2, v1, v2, j1, j2):
    if (j1, j2) == (1.0, 1.5):
        return K_Hplus(u2, u1, v2, v1, 1.5, 1.0)
    s = u1 + u2
    nz = ((np.abs(u1) >= 1e-12) & (np.abs(u2) >= 1e-12)).astype(float)
    tA = Theta_arr(-u1, u2, u1 - v1) * nz
    tB = Theta_arr(u1, u2, v2 - u2) * nz
    tC = Theta_arr(u1, u2, v1 - u1) * nz
    if (j1, j2) == (1.0, 1.0):
        A = safe_div(v1 - u1, v1 * v2)
        B = safe_div(u2, v2 * s)
        C = safe_div(u1, v1 * s)
        t0_1 = ((np.abs(u1) < 1e-12) & (u2 > 1e-12) & (v1 < 0)).astype(float)
        t0_2 = ((np.abs(u2) < 1e-12) & (u1 > 1e-12) & (v2 < 0)).astype(float)
        t0_1n = ((np.abs(u1) < 1e-12) & (u2 < -1e-12) & (v1 > 0)).astype(float)
        t0_2n = ((np.abs(u2) < 1e-12) & (u1 < -1e-12) & (v2 > 0)).astype(float)
        return (tA * A + tB * B + tC * C
                + (t0_1 - t0_1n) * safe_div(1.0, v2)
                + (t0_2 - t0_2n) * safe_div(1.0, v1))
    elif (j1, j2) == (1.5, 1.0):
        A = 0.5 * safe_div(v1**2 - u1**2, v1**2 * v2)
        B = 0.5 * safe_div(u2 * (u2 + 2.0 * u1), v2 * s**2)
        C = 0.5 * safe_div(u1**2 * (v2 + 2.0 * v1), v1**2 * s**2)
        # Exact continuous limits at u1 = 0 (lim = 0.5/v2) and u2 = 0 (lim = 0.5*Theta(u1,v1-u1)*(v2+2*v1)/v1^2)
        t0_1 = ((np.abs(u1) < 1e-12) & (u2 > 1e-12) & (v1 < 0)).astype(float)
        t0_1n = ((np.abs(u1) < 1e-12) & (u2 < -1e-12) & (v1 > 0)).astype(float)
        t0_2 = ((np.abs(u2) < 1e-12) & (u1 > 1e-12) & (v1 > u1)).astype(float)
        t0_2n = ((np.abs(u2) < 1e-12) & (u1 < -1e-12) & (v1 < u1)).astype(float)
        lim_u2_0 = 0.5 * safe_div(v2 + 2.0 * v1, v1**2)
        return (tA * A + tB * B + tC * C
                + (t0_1 - t0_1n) * safe_div(0.5, v2)
                + (t0_2 - t0_2n) * lim_u2_0)
    elif (j1, j2) == (1.5, 1.5):
        A = 0.5 * safe_div((v1 - u1) * (v1 * u2 + u1 * v2 - (v1 - u1)**2 / 3.0), v1**2 * v2**2)
        B = 0.5 * safe_div(u2**2, v2**2 * s) * (1.0 + safe_div(u1 * v2 - u2 * v1 / 3.0, s**2))
        C = 0.5 * safe_div(u1**2, v1**2 * s) * (1.0 + safe_div(u2 * v1 - u1 * v2 / 3.0, s**2))
        t0_1 = ((np.abs(u1) < 1e-12) & (u2 > 1e-12) & (v1 < 0)).astype(float)
        t0_1n = ((np.abs(u1) < 1e-12) & (u2 < -1e-12) & (v1 > 0)).astype(float)
        t0_2 = ((np.abs(u2) < 1e-12) & (u1 > 1e-12) & (v2 < 0)).astype(float)
        t0_2n = ((np.abs(u2) < 1e-12) & (u1 < -1e-12) & (v2 > 0)).astype(float)
        lim1 = 0.5 * safe_div(u2 - v1 / 3.0, v2**2)
        lim2 = 0.5 * safe_div(u1 - v2 / 3.0, v1**2)
        return tA * A + tB * B + tC * C + (t0_1 - t0_1n) * lim1 + (t0_2 - t0_2n) * lim2
    raise ValueError((j1, j2))


def K_tildeHplus(u1, u2, v1, v2):
    s = u1 + u2
    nz = ((np.abs(u1) >= 1e-12) & (np.abs(u2) >= 1e-12)).astype(float)
    tA = Theta_arr(-u1, u2, u1 - v1) * nz
    tB = Theta_arr(u1, u2, v2 - u2) * nz
    tC = Theta_arr(u1, u2, v1 - u1) * nz
    A = safe_div((u1 - v1)**3, 6.0 * v1**2 * v2**2)
    B = 0.5 * safe_div(u2**2, v2**2) * safe_div(u1 * v2 - v1 * u2 / 3.0, s**3)
    C = 0.5 * safe_div(u1**2, v1**2) * safe_div(u2 * v1 - v2 * u1 / 3.0, s**3)
    t0_1 = ((np.abs(u1) < 1e-12) & (u2 > 1e-12) & (v1 < 0)).astype(float)
    t0_1n = ((np.abs(u1) < 1e-12) & (u2 < -1e-12) & (v1 > 0)).astype(float)
    t0_2 = ((np.abs(u2) < 1e-12) & (u1 > 1e-12) & (v2 < 0)).astype(float)
    t0_2n = ((np.abs(u2) < 1e-12) & (u1 < -1e-12) & (v2 > 0)).astype(float)
    return (tA * A + tB * B + tC * C
            + (t0_1 - t0_1n) * safe_div(-v1, 6.0 * v2**2)
            + (t0_2 - t0_2n) * safe_div(-v2, 6.0 * v1**2))


def K_Hminus(u1, u2, v1, v2, j1, j2):
    if (j1, j2) == (1.0, 1.5):
        return K_Hminus(u2, u1, v2, v1, 1.5, 1.0)
    s = u1 + u2
    nz = ((np.abs(u1) >= 1e-12) & (np.abs(u2) >= 1e-12)).astype(float)
    tD = Theta_arr(u1, -u2, u2 - v1) * nz
    tE = Theta_arr(u1, u2, v2 - u1) * nz
    tF = Theta_arr(u1, u2, u1 - v2) * nz
    if (j1, j2) == (1.5, 1.0):
        D = 0.5 * safe_div((u2 - v1)**2, v2 * v1**2)
        E = 0.5 * safe_div(u1**2, v2 * s**2)
        F = 0.5 * safe_div(u2 * (2.0 * u1 * v1 - u2 * v2), v1**2 * s**2)
        # Exact continuous limits at u2 = 0 (lim = 0.5/v2 for v1<0) and u1 = 0 (lim = -0.5*v2/v1^2 for v2<0)
        t0_2 = ((np.abs(u2) < 1e-12) & (u1 > 1e-12) & (v1 < 0)).astype(float)
        t0_2n = ((np.abs(u2) < 1e-12) & (u1 < -1e-12) & (v1 > 0)).astype(float)
        t0_1 = ((np.abs(u1) < 1e-12) & (u2 > 1e-12) & (v2 < 0)).astype(float)
        t0_1n = ((np.abs(u1) < 1e-12) & (u2 < -1e-12) & (v2 > 0)).astype(float)
        return (tD * D + tE * E + tF * F
                + (t0_2 - t0_2n) * safe_div(0.5, v2)
                + (t0_1 - t0_1n) * safe_div(-0.5 * v2, v1**2))
    elif (j1, j2) == (1.5, 1.5):
        D = safe_div((u2 - v1)**3, 6.0 * v1**2 * v2**2)
        E = 0.5 * safe_div(u1**2, v2**2) * safe_div(u2 * v2 - v1 * u1 / 3.0, s**3)
        F = 0.5 * safe_div(u2**2, v1**2) * safe_div(u1 * v1 - v2 * u2 / 3.0, s**3)
        t0_1 = ((np.abs(u1) < 1e-12) & (u2 > 1e-12) & (v2 < 0)).astype(float)
        t0_1n = ((np.abs(u1) < 1e-12) & (u2 < -1e-12) & (v2 > 0)).astype(float)
        t0_2 = ((np.abs(u2) < 1e-12) & (u1 > 1e-12) & (v1 < 0)).astype(float)
        t0_2n = ((np.abs(u2) < 1e-12) & (u1 < -1e-12) & (v1 > 0)).astype(float)
        return (tD * D + tE * E + tF * F
                + (t0_1 - t0_1n) * safe_div(-v2, 6.0 * v1**2)
                + (t0_2 - t0_2n) * safe_div(-v1, 6.0 * v2**2))
    raise ValueError((j1, j2))


def K_Hd(u1, u2, v1, v2, j1=1.0, j2=1.0):
    s = u1 + u2
    return Theta_arr(u1, u2) * safe_div(1.0, s) * safe_div(u1, s)**(2 * j1 - 1) * safe_div(u2, s)**(2 * j2 - 1)


def K_He1(u1, u2, v1, v2, j1=1.5):
    d = v1 - u1
    s = np.where(d > 1e-12, 1.0, np.where(d < -1e-12, 0.0, 0.5))
    sn = np.where(d < -1e-12, 1.0, np.where(d > 1e-12, 0.0, 0.5))
    t = (u1 > 0).astype(float) * s - (u1 < 0).astype(float) * sn
    return t * safe_div(u1, v1**2)


def K_V13plus(u1, u3, v1, v3):
    s = u1 + u3
    tA = Theta_arr(-u1, u3, u1 - v1)
    tB = Theta_arr(u1, u3, v3 - u3)
    tC = Theta_arr(u1, u3, v1 - u1)
    A = safe_div(u1 * u3, v1**2 * v3**2)
    B = safe_div(u1 * u3 * (v1 + 3.0 * v3), v3**2 * s**3)
    C = -safe_div(u1 * u3 * (v3 + 3.0 * v1), v1**2 * s**3)
    return tA * A + tB * B + tC * C


def K_V13minus(u1, u3, v1, v3):
    s = u1 + u3
    nz = ((np.abs(u1) >= 1e-12) & (np.abs(u3) >= 1e-12)).astype(float)
    tD = Theta_arr(u1, -u3, u3 - v1) * nz
    tE = Theta_arr(u1, u3, v3 - u1) * nz
    tF = Theta_arr(u1, u3, u1 - v3) * nz
    D = safe_div((u3 - v1)**2, v1**2 * v3**2)
    E = -safe_div(u1**2, v3**2 * s**2) * (safe_div(2.0 * u3 * v3, u1 * s) - 1.0)
    F = safe_div(u3**2, v1**2 * s**2) * (safe_div(2.0 * u1 * v1, u3 * s) - 1.0)
    t0_1 = ((np.abs(u1) < 1e-12) & (u3 > 1e-12) & (v3 < 0)).astype(float)
    t0_1n = ((np.abs(u1) < 1e-12) & (u3 < -1e-12) & (v3 > 0)).astype(float)
    t0_3 = ((np.abs(u3) < 1e-12) & (u1 > 1e-12) & (v1 < 0)).astype(float)
    t0_3n = ((np.abs(u3) < 1e-12) & (u1 < -1e-12) & (v1 > 0)).astype(float)
    return (tD * D + tE * E + tF * F
            + (t0_1 - t0_1n) * safe_div(-1.0, v1**2)
            + (t0_3 - t0_3n) * safe_div(1.0, v3**2))


def K_Wplus(u1, u3, v1, v3):
    # Symmetric average across u1=0 / u3=0 Heaviside jumps (zero measure, trapezoidally exact!)
    nz = ((np.abs(u1) >= 1e-12) & (np.abs(u3) >= 1e-12)).astype(float)
    tA = Theta_arr(-u1, u3, u1 - v1) * nz
    tB = Theta_arr(u1, u3, v3 - u3) * nz
    tC = Theta_arr(u1, u3, v1 - u1) * nz
    # Limit at u1=0, u3>0: v1<0 -> (1 + 0.5)/2 = 0.75, v1>0 -> (0 - 0.5)/2 = -0.25
    t0_1 = ((np.abs(u1) < 1e-12) & (u3 > 1e-12)).astype(float)
    t0_1n = ((np.abs(u1) < 1e-12) & (u3 < -1e-12)).astype(float)
    t0_3 = ((np.abs(u3) < 1e-12) & (u1 > 1e-12)).astype(float)
    t0_3n = ((np.abs(u3) < 1e-12) & (u1 < -1e-12)).astype(float)
    l1 = np.where(v1 < 0, 0.75, np.where(v1 > 0, -0.25, 0.25))
    l1n = np.where(v1 > 0, -0.75, np.where(v1 < 0, 0.25, -0.25))
    l3 = np.where(v3 < 0, -0.75, np.where(v3 > 0, 0.25, -0.25))
    l3n = np.where(v3 > 0, 0.75, np.where(v3 < 0, -0.25, 0.25))
    return tA * 1.0 + tB * 0.5 - tC * 0.5 + t0_1 * l1 + t0_1n * l1n + t0_3 * l3 + t0_3n * l3n


def K_Wminus(u1, u3, v1, v3):
    s = u1 + u3
    nz = ((np.abs(u1) >= 1e-12) & (np.abs(u3) >= 1e-12)).astype(float)
    tD = Theta_arr(u1, -u3, u3 - v1) * nz
    tE = Theta_arr(u1, u3, v3 - u1) * nz
    tF = Theta_arr(u1, u3, u1 - v3) * nz
    D = -safe_div((v1 - u3)**2, v1 * v3)
    E = 0.5 - safe_div(u1**2, v3 * s)
    F = -0.5 + safe_div(u3**2, v1 * s)
    t0_1 = ((np.abs(u1) < 1e-12) & (u3 > 1e-12)).astype(float)
    t0_1n = ((np.abs(u1) < 1e-12) & (u3 < -1e-12)).astype(float)
    t0_3 = ((np.abs(u3) < 1e-12) & (u1 > 1e-12)).astype(float)
    t0_3n = ((np.abs(u3) < 1e-12) & (u1 < -1e-12)).astype(float)
    # Exact symmetric average 0.5*(lim_{u1->0+} + lim_{u1->0-}):
    #   at u1=0, u3>0: lim+ = Theta(v3)*0.5 - Theta(-v3)*(0.5 - u3/v1); lim- = -Theta(-v3)*(-v3/v1)
    l1_p = np.where(v3 > 0, 0.5, 0.0) - np.where(v3 < 0, 0.5 - safe_div(u3, v1), 0.0)
    l1_m = np.where(v3 < 0, safe_div(v3, v1), 0.0)
    l1_np = np.where(v3 < 0, -0.5, 0.0) + np.where(v3 > 0, 0.5 - safe_div(u3, v1), 0.0)
    l1_nm = np.where(v3 > 0, -safe_div(v3, v1), 0.0)
    # Exact antisymmetry K_Wminus(u3, u1, v3, v1) = -K_Wminus(u1, u3, v1, v3)!
    l3_p = -np.where(v1 > 0, 0.5, 0.0) + np.where(v1 < 0, 0.5 - safe_div(u1, v3), 0.0)
    l3_m = -np.where(v1 < 0, safe_div(v1, v3), 0.0)
    l3_np = -np.where(v1 < 0, -0.5, 0.0) - np.where(v1 > 0, 0.5 - safe_div(u1, v3), 0.0)
    l3_nm = -np.where(v1 > 0, -safe_div(v1, v3), 0.0)
    return (tD * D + tE * E + tF * F
            + t0_1 * 0.5 * (l1_p + l1_m) + t0_1n * 0.5 * (l1_np + l1_nm)
            + t0_3 * 0.5 * (l3_p + l3_m) + t0_3n * 0.5 * (l3_np + l3_nm))


def K_DeltaW(u1, u3, v1, v3):
    s = u1 + u3
    t2 = Theta_arr(u1, u3) * safe_div(u1**2 * (3.0 * u3 + u1), s**3)
    # Continuous limit at u3=0: u1^3 / u1^3 = 1 * sgn(u1) (Wait: Theta(u1, 0+) = sgn(u1), Theta(u1, 0-) = 0!)
    t0_3 = ((np.abs(u3) < 1e-12) & (u1 > 1e-12) & (v3 < 0)).astype(float) * (-1.0)
    t0_3n = ((np.abs(u3) < 1e-12) & (u1 < -1e-12) & (v3 > 0)).astype(float) * (+1.0)
    return Theta_arr(u3, v3 - u3) - t2 + t0_3 + t0_3n


def make_trapz_weights(L, dx):
    if L <= 1:
        return np.zeros(L)
    w = np.full(L, dx)
    w[0] = 0.5 * dx
    w[-1] = 0.5 * dx
    return w


def make_Hhat_matrix(u_vec, j1, j2, dx):
    """Build exact L x L matrix for BMP09 Eq. (A:Hhat) with analytic boundary tails."""
    L = len(u_vec)
    if L <= 1:
        return np.zeros((L, L))
    s = u_vec[0] + u_vec[-1]
    u2_vec = s - u_vec
    M = np.zeros((L, L))
    for ua, p in [(u_vec, int(round(2 * j1 - 2))), (u2_vec, int(round(2 * j2 - 2)))]:
        du_sign = 1.0 if (ua[-1] > ua[0]) else -1.0
        u_min = min(ua[0], ua[-1])
        u_max = max(ua[0], ua[-1])
        for i in range(L):
            ui = ua[i]
            if abs(ui) < 1e-12:
                continue
            step = 1 if (ui * du_sign > 0) else -1
            j_end = (L - 1) if step == 1 else 0
            if i != j_end:
                js = np.arange(i + step, j_end + step, step)
                ws = np.full(len(js), dx)
                ws[-1] = 0.5 * dx
                vj = ua[js]
                fac = ws * (ui / vj) / np.abs(vj - ui)
                if p == 0:
                    M[i, i] += fac.sum()
                    M[i, js] -= fac
                else:
                    M[i, i] += fac.sum()
                    M[i, js] -= fac * (ui / vj) ** p
                ni = i + step
                if p != 0:
                    M[i, i] += 0.5 * dx * (p / abs(ui))
                M[i, i] += 0.5
                M[i, ni] -= 0.5
            # Analytic tail from int_{u_bnd}^{+-inf} (u/v)/(v-u) dv = -ln(1 - u/u_bnd)
            if ui > 1e-12 and u_max > ui + 1e-12:
                M[i, i] += -np.log(1.0 - ui / u_max)
            elif ui < -1e-12 and u_min < ui - 1e-12:
                M[i, i] += -np.log(1.0 - ui / u_min)
    return M


class ShiftedHexOperator:
    """Precomputed slice-matrix BMP09 H^+ operator on u1 + u2 + u3 = 2*xi."""

    def __init__(self, Nx=81, xi=0.0, Nc=3.0, nf=3.0):
        assert (Nx - 1) % 2 == 0
        self.Nx = Nx
        self.xi = xi
        self.Nc = Nc
        self.nf = nf
        self.Cf = (Nc * Nc - 1.0) / (2.0 * Nc)
        self.b0 = 11.0 / 3.0 * Nc - 2.0 / 3.0 * nf
        self.dx = 2.0 / (Nx - 1)
        self.u = -(1.0 - xi) + np.arange(Nx) * self.dx
        k_sum_f = (3.0 - xi) / self.dx
        self.K_SUM = int(round(k_sum_f))
        assert abs(k_sum_f - self.K_SUM) < 1e-9, f"xi={xi} not commensurate with Nx={Nx}"
        z_f = (1.0 - xi) / self.dx
        self.Z = int(round(z_f))
        assert abs(z_f - self.Z) < 1e-9, f"0 not on grid for xi={xi}, Nx={Nx}"
        ii, jj = np.meshgrid(np.arange(Nx), np.arange(Nx), indexing='ij')
        kk = self.K_SUM - ii - jj
        self.mask = (kk >= 0) & (kk < Nx)
        self.n_pts = int(self.mask.sum())

        self.Hhat_12_qF, self.Hhat_23_qF, self.Hhat_13_qq = {}, {}, {}
        self.Hhat_12_ff, self.Hhat_23_ff, self.Hhat_13_ff = {}, {}, {}
        self.H_12p_qF, self.H_12m_qF, self.H_13p_qq, self.Hd_13, self.He1_23 = {}, {}, {}, {}, {}
        self.H_12p_ff, self.H_12m_ff, self.H_13p_ff, self.H_13m_ff = {}, {}, {}, {}
        self.tH_12p_ff, self.tH_13p_ff = {}, {}
        self.V13_pm, self.W_13_tot = {}, {}
        self.idx_12, self.idx_23, self.idx_13 = [], [], []

        for c in range(Nx):
            lo = max(0, self.K_SUM - c - (Nx - 1))
            hi = min(Nx - 1, self.K_SUM - c)
            if lo > hi:
                continue
            L = hi - lo + 1
            vec = np.arange(lo, hi + 1)
            comp = self.K_SUM - c - vec
            ua = self.u[vec]
            ub = self.u[comp]
            w = make_trapz_weights(L, self.dx)
            U1 = ua[:, None] * np.ones((1, L))
            U2 = ub[:, None] * np.ones((1, L))
            V1 = ua[None, :] * np.ones((L, 1))
            V2 = ub[None, :] * np.ones((L, 1))
            W = w[None, :]

            self.idx_12.append((c, vec, comp))   # fixed k=c, i=vec, j=comp
            self.idx_23.append((c, comp, vec))   # fixed i=c, j=vec, k=comp
            self.idx_13.append((c, vec, comp))   # fixed j=c, i=vec, k=comp

            self.Hhat_12_qF[c] = make_Hhat_matrix(ua, 1.0, 1.5, self.dx)
            self.H_12p_qF[c] = K_Hplus(U1, U2, V1, V2, 1.0, 1.5) * W
            self.H_12m_qF[c] = K_Hminus(U1, U2, V1, V2, 1.0, 1.5) * W
            self.Hhat_12_ff[c] = make_Hhat_matrix(ua, 1.5, 1.5, self.dx)
            self.H_12p_ff[c] = K_Hplus(U1, U2, V1, V2, 1.5, 1.5) * W
            self.tH_12p_ff[c] = K_tildeHplus(U1, U2, V1, V2) * W
            self.H_12m_ff[c] = K_Hminus(U1, U2, V1, V2, 1.5, 1.5) * W

            self.Hhat_23_qF[c] = make_Hhat_matrix(ua, 1.5, 1.0, self.dx)
            self.He1_23[c] = K_He1(U1, U2, V1, V2, 1.5) * W
            self.Hhat_23_ff[c] = self.Hhat_12_ff[c]

            self.Hhat_13_qq[c] = make_Hhat_matrix(ua, 1.0, 1.0, self.dx)
            self.H_13p_qq[c] = K_Hplus(U1, U2, V1, V2, 1.0, 1.0) * W
            self.Hd_13[c] = K_Hd(U1, U2, V1, V2, 1.0, 1.0) * W
            self.Hhat_13_ff[c] = self.Hhat_12_ff[c]
            self.H_13p_ff[c] = self.H_12p_ff[c]
            self.tH_13p_ff[c] = self.tH_12p_ff[c]
            self.H_13m_ff[c] = self.H_12m_ff[c]
            self.V13_pm[c] = (K_V13plus(U1, U2, V1, V2) - K_V13minus(U1, U2, V1, V2)) * W
            self.W_13_tot[c] = (K_Wplus(U1, U2, V1, V2) + K_Wminus(U1, U2, V1, V2) - 2.0 * K_DeltaW(U1, U2, V1, V2)) * W

    def P23(self, A):
        out = np.zeros_like(A)
        for i, k_arr, j_arr in self.idx_23:
            out[i, k_arr] = A[i, j_arr]
        return out

    def apply_pair12(self, A, mats):
        out = np.zeros_like(A)
        for k, i_arr, j_arr in self.idx_12:
            out[i_arr, j_arr] = mats[k] @ A[i_arr, j_arr]
        return out

    def apply_pair23(self, A, mats):
        out = np.zeros_like(A)
        for i, k_arr, j_arr in self.idx_23:
            out[i, j_arr] = mats[i] @ A[i, j_arr]
        return out

    def apply_pair13(self, A, mats):
        out = np.zeros_like(A)
        for j, i_arr, k_arr in self.idx_13:
            out[i_arr, j] = mats[j] @ A[i_arr, j]
        return out

    def apply_H(self, S, F, singlet=True):
        """Return (H_QQ S + H_QF F, H_FQ S + H_FF F), so d/dt_P (S, F) = -(HS, HF)."""
        Nc, nf, Cf, b0 = self.Nc, self.nf, self.Cf, self.b0
        H0S = (self.apply_pair12(S, self.Hhat_12_qF)
               + self.apply_pair23(S, self.Hhat_23_qF)
               - 2.0 * self.apply_pair12(S, self.H_12p_qF))
        H1S = (self.apply_pair13(S, self.Hhat_13_qq)
               - self.apply_pair13(S, self.H_13p_qq)
               - self.P23(self.apply_pair23(S, self.He1_23))
               + 2.0 * self.apply_pair12(S, self.H_12m_qF))
        HS = Nc * H0S - (1.0 / Nc) * H1S - 3.0 * Cf * S
        if not singlet:
            return HS * self.mask, np.zeros_like(F)
        HS += 4.0 * nf * self.apply_pair13(S, self.Hd_13)
        HS += nf * self.apply_pair13(F, self.V13_pm)

        W_S = self.apply_pair13(S, self.W_13_tot)
        HF_from_Q = Nc * (W_S - self.P23(W_S))
        HF_from_F = Nc * (
            self.apply_pair12(F, self.Hhat_12_ff)
            + self.apply_pair23(F, self.Hhat_23_ff)
            + self.apply_pair13(F, self.Hhat_13_ff)
            - 4.0 * (self.apply_pair12(F, self.H_12p_ff) + self.apply_pair13(F, self.H_13p_ff))
            - 2.0 * (self.apply_pair12(F, self.tH_12p_ff) + self.apply_pair13(F, self.tH_13p_ff))
            + 6.0 * (self.apply_pair12(F, self.H_12m_ff) + self.apply_pair13(F, self.H_13m_ff))
        ) - b0 * F
        return HS * self.mask, (HF_from_Q + HF_from_F) * self.mask


def make_ic_hy19(op, ic, xi_odd_amp=0.0):
    """Exact BMP09-symmetric generalization of HY19 IC 1, 2, 3 onto u1+u2+u3=2*xi.

    Matches HY19 Eqs. (eqn:init_phiF)-(eqn:init_MF) identically at xi = 0, and preserves
    the exact Jacobi/Bose symmetry P23(F^+) = -F^+ to machine precision for all xi.
    Optional xi_odd_amp adds a nonzero gluon-pole term 2*xi_odd_amp*xi*0.1*fac to S^+.
    """
    xi = op.xi
    U1, U2 = np.meshgrid(op.u, op.u, indexing='ij')
    U3 = 2.0 * xi - U1 - U2
    lo, hi = -(1.0 - xi), (1.0 + xi)

    def fac_fn(a, b, c):
        m = (a > lo) & (a < hi) & (b > lo) & (b < hi) & (c > lo) & (c < hi)
        return np.where(m, (a - lo) * (hi - a) * (b - lo) * (hi - b) * (c - lo) * (hi - c), 0.0)

    def f_u(a, b, c):
        base = fac_fn(a, b, c)
        if ic == 1:
            return 0.1 * base
        if ic == 2:
            return (-a * c) * base
        if ic == 3:
            return (a**2 * c**2) * base
        raise ValueError(ic)

    def M_u(a, b, c):
        return (c**2 - a**2) * f_u(a, b, c)

    S = -2.0 * U2 * f_u(U1, U2, U3)
    if xi_odd_amp != 0.0:
        S = S + 2.0 * xi_odd_amp * xi * 0.1 * fac_fn(U1, U2, U3)
    F = M_u(U1, U2, U3) - M_u(U1, U3, U2) + M_u(U2, U1, U3)
    return S * op.mask, F * op.mask


def evolve_rk4(op, S0, F0, t_end, dt=0.002, singlet=True):
    S, F = S0.copy(), F0.copy()
    n_steps = max(1, int(round(t_end / dt)))
    h = t_end / n_steps
    for _ in range(n_steps):
        k1S, k1F = op.apply_H(S, F, singlet=singlet)
        k2S, k2F = op.apply_H(S - 0.5 * h * k1S, F - 0.5 * h * k1F, singlet=singlet)
        k3S, k3F = op.apply_H(S - 0.5 * h * k2S, F - 0.5 * h * k2F, singlet=singlet)
        k4S, k4F = op.apply_H(S - h * k3S, F - h * k3F, singlet=singlet)
        S = S - (h / 6.0) * (k1S + 2 * k2S + 2 * k3S + k4S)
        F = F - (h / 6.0) * (k1F + 2 * k2F + 2 * k3F + k4F)
    return S, F


def evolve_pirnay_bug(op, S0, F0, t_end, n_outer=6, dt_inner=0.001):
    """Reproduce Pirnay's t3evol.cpp:394 omission (Fplus_initial not updated across outer steps)."""
    S = S0.copy()
    t_step = t_end / n_outer
    F = F0.copy()
    for _ in range(n_outer):
        S, F = evolve_rk4(op, S, F0, t_step, dt=dt_inner, singlet=True)
    return S, F


def compute_Lpot_and_sumrules(op, S, F):
    """Compute exact L_pot(xi), L3q^1(xi), L3gS^1(xi), L3gF^1(xi) (with shifted leg u3 = x1+xi)."""
    Nx, dx = op.Nx, op.dx
    # Exact L_pot = -int du1 du2 S(u1, u2) / u2
    L_pot = 0.0
    s_ints = np.zeros(Nx)
    for j in range(Nx):
        lo = max(0, op.K_SUM - j - (Nx - 1))
        hi = min(Nx - 1, op.K_SUM - j)
        if lo < hi:
            s_ints[j] = np.dot(make_trapz_weights(hi - lo + 1, dx), S[lo:hi + 1, j])
    for j in range(Nx):
        w2 = dx if (0 < j < Nx - 1) else 0.5 * dx
        u2 = op.u[j]
        if abs(u2) > 1e-12:
            L_pot += -w2 * s_ints[j] / u2
        elif 0 < j < Nx - 1:
            L_pot += -w2 * (s_ints[j + 1] - s_ints[j - 1]) / (2.0 * dx)

    # Map onto (x1, x2) grid in [-1, 1]^2: x1 = u3 - xi, x2 = xi - u1 => u1 = xi-x2, u2 = x2-x1
    xgrid = np.linspace(-1.0, 1.0, Nx)
    Sx = np.zeros((Nx, Nx))
    Fx = np.zeros((Nx, Nx))
    for i1 in range(Nx):
        for i2 in range(Nx):
            ju1 = (Nx - 1) - i2
            ju2 = i2 - i1 + op.Z
            if 0 <= ju2 < Nx:
                Sx[i1, i2] = S[ju1, ju2]
                Fx[i1, i2] = F[ju1, ju2]
    w = make_trapz_weights(Nx, dx)

    def pv_int_x2(M):
        out = np.zeros(Nx)
        for i1 in range(Nx):
            d = xgrid[i1] - xgrid
            off = np.abs(d) > 1e-12
            v = np.zeros(Nx)
            v[off] = M[i1, off] / d[off]
            if 0 < i1 < Nx - 1:
                v[i1] = -(M[i1, i1 + 1] - M[i1, i1 - 1]) / (2.0 * dx)
            out[i1] = np.dot(w, v)
        return out

    def pv_d2_int(M_diff):
        out = np.zeros(Nx)
        for i1 in range(Nx):
            d = xgrid[i1] - xgrid
            off = np.abs(d) > 1e-12
            v = np.zeros(Nx)
            pv = 0.0
            if 0 < i1 < Nx - 1:
                A = -(M_diff[i1, i1 + 1] - M_diff[i1, i1 - 1]) / (2.0 * dx)
                B = (M_diff[i1, i1 + 1] - 2.0 * M_diff[i1, i1] + M_diff[i1, i1 - 1]) / (2.0 * dx * dx)
                v[off] = (M_diff[i1, off] - A * d[off]) / (d[off] ** 2)
                v[i1] = B
                pv = A * np.log((1.0 + xgrid[i1]) / (1.0 - xgrid[i1]))
            out[i1] = np.dot(w, v) + pv
        return out

    IS = pv_int_x2(Sx)
    IdS = pv_d2_int(Sx - Sx.T)
    L3q_1 = -0.5 * np.dot(w, IS + (xgrid - op.xi) * IdS)

    IF = pv_int_x2(Fx)
    IdF = pv_d2_int(Fx - Fx.T)
    c = -op.xi  # shifted gluon leg momentum u3 = x1 + xi = x1 - (-xi)
    ic_idx = int(round((c + 1.0) / dx))
    IFc = IF[ic_idx]
    val_reg = np.zeros(Nx)
    for i1 in range(Nx):
        dc = xgrid[i1] - c
        if abs(dc) > 1e-12:
            val_reg[i1] = (IF[i1] - IFc) / dc
        elif 0 < i1 < Nx - 1:
            val_reg[i1] = (IF[i1 + 1] - IF[i1 - 1]) / (2.0 * dx)
    pv_c = np.dot(w, val_reg) + IFc * np.log((1.0 - c) / (1.0 + c))
    L3gF_1 = -0.5 * (np.dot(w, IdF) + 2.0 * pv_c)

    # Gluon-pole slice S^+(x, x, xi) = S(u2 = 0)
    gp_slice = S[:, op.Z].copy()
    gp_w = make_trapz_weights(Nx, dx)
    gp_int = float(np.dot(gp_w, gp_slice))
    gp_max = float(np.max(np.abs(gp_slice)))
    return {
        "L_pot": float(L_pot),
        "L3q_1": float(L3q_1),
        "L3gS_1": float(L_pot),
        "sum_q_gS": float(L3q_1 + L_pot),
        "L3gF_1": float(L3gF_1),
        "gp_int": gp_int,
        "gp_max": gp_max,
    }


def compute_moments_xi0(op, S, F, n_list):
    """Compute HY19 Eq. (final4) moments L3q^n and L3g^n at xi = 0."""
    assert abs(op.xi) < 1e-12
    Nx, dx, Z = op.Nx, op.dx, op.Z
    xgrid = op.u
    Sx = np.zeros((Nx, Nx))
    Fx = np.zeros((Nx, Nx))
    for i1 in range(Nx):
        for i2 in range(Nx):
            ju1 = (Nx - 1) - i2
            ju2 = i2 - i1 + Z
            if 0 <= ju2 < Nx:
                Sx[i1, i2] = S[ju1, ju2]
                Fx[i1, i2] = F[ju1, ju2]
    w2 = make_trapz_weights(Nx, dx)
    w1 = make_trapz_weights(Nx - Z, dx)
    # Precompute inner integrals over x2 for each x1 >= 0
    IS = np.zeros(Nx)
    IdS = np.zeros(Nx)
    IF = np.zeros(Nx)
    IdF = np.zeros(Nx)
    for i1 in range(Nx):
        d = xgrid[i1] - xgrid
        off = np.abs(d) > 1e-12
        v = np.zeros(Nx); v[off] = Sx[i1, off] / d[off]
        if 0 < i1 < Nx - 1: v[i1] = -(Sx[i1, i1 + 1] - Sx[i1, i1 - 1]) / (2.0 * dx)
        IS[i1] = np.dot(w2, v)
        vf = np.zeros(Nx); vf[off] = Fx[i1, off] / d[off]
        if 0 < i1 < Nx - 1: vf[i1] = -(Fx[i1, i1 + 1] - Fx[i1, i1 - 1]) / (2.0 * dx)
        IF[i1] = np.dot(w2, vf)
        if 0 < i1 < Nx - 1:
            dS = Sx[i1, :] - Sx[:, i1]
            As = -(dS[i1 + 1] - dS[i1 - 1]) / (2.0 * dx)
            Bs = (dS[i1 + 1] - 2.0 * dS[i1] + dS[i1 - 1]) / (2.0 * dx * dx)
            vs = np.zeros(Nx); vs[off] = (dS[off] - As * d[off]) / d[off]**2; vs[i1] = Bs
            IdS[i1] = np.dot(w2, vs) + As * np.log((1.0 + xgrid[i1]) / (1.0 - xgrid[i1]))
            dF = Fx[i1, :] - Fx[:, i1]
            Af = -(dF[i1 + 1] - dF[i1 - 1]) / (2.0 * dx)
            Bf = (dF[i1 + 1] - 2.0 * dF[i1] + dF[i1 - 1]) / (2.0 * dx * dx)
            vdf = np.zeros(Nx); vdf[off] = (dF[off] - Af * d[off]) / d[off]**2; vdf[i1] = Bf
            IdF[i1] = np.dot(w2, vdf) + Af * np.log((1.0 + xgrid[i1]) / (1.0 - xgrid[i1]))
    # Slice integral for L3gS^n = (2/(n+1)) int_0^1 dx' (x')^{n-2} int dX S(X+x'/2, X-x'/2)
    s_ints = np.zeros(Nx)
    for j in range(Z, Nx):
        lo = max(0, op.K_SUM - j - (Nx - 1))
        hi = min(Nx - 1, op.K_SUM - j)
        if lo < hi:
            s_ints[j] = np.dot(make_trapz_weights(hi - lo + 1, dx), S[lo:hi + 1, j])

    xp = xgrid[Z:]
    out_q, out_g = {}, {}
    for n in n_list:
        Lq = -(1.0 / (n + 1.0)) * np.dot(w1, xp**(n - 1) * IS[Z:] + xp**n * IdS[Z:])
        # Note s_ints[j] = int dtx1 S(u1, u2=xp) = -int dX S(X+xp/2, X-xp/2) (since u2 = -x')
        ig = np.zeros(len(xp))
        ig[1:] = xp[1:]**(n - 2) * (-s_ints[Z + 1:])
        if n == 1:
            ig[0] = -(s_ints[Z + 1] - s_ints[Z - 1]) / (2.0 * dx)
        LgS = (2.0 / (n + 1.0)) * np.dot(w1, ig)
        igf = np.zeros(len(xp))
        igf[1:] = xp[1:]**(n - 1) * IdF[Z + 1:] + 2.0 * xp[1:]**(n - 2) * IF[Z + 1:]
        if n == 1:
            igf[0] = IdF[Z] + 2.0 * (IF[Z + 1] - IF[Z - 1]) / (2.0 * dx)
        LgF = -(1.0 / (n + 1.0)) * np.dot(w1, igf)
        out_q[n] = float(Lq)
        out_g[n] = float(LgS + LgF)
    return out_q, out_g


def verify_bmp09_kernels():
    """Verify BMP09 2-particle dual/moment eigenvalues at xi=0.0 and xi=0.3 plus off-diagonal quad checks."""
    checks = {}
    for xi in [0.0, 0.3]:
        op = ShiftedHexOperator(Nx=81, xi=xi, Nc=3.0, nf=2.0)
        # All-positive slice s = u1 + u2 = 0.6 (fixed u3 = 2*xi - 0.6), compactly supported test fn phi0 in (0.05, 0.55)
        c = op.Z + int(round((2.0 * xi - 0.6) / op.dx))
        lo = max(0, op.K_SUM - c - (op.Nx - 1))
        hi = min(op.Nx - 1, op.K_SUM - c)
        vec = np.arange(lo, hi + 1)
        comp = op.K_SUM - c - vec
        ua, ub = op.u[vec], op.u[comp]
        w = make_trapz_weights(len(ua), op.dx)
        m_pos = (ua > 0.05) & (ub > 0.05)
        phi0 = np.where(m_pos, (ua - 0.05)**2 * (ub - 0.05)**2, 0.0)
        norm0 = float(np.dot(w, phi0))

        def mom(M):
            return float(np.dot(w, M @ phi0) / norm0)

        res = {
            "Hhat_12_qF": (mom(op.Hhat_12_qF[c]), 2.5),
            "Hhat_13_qq": (mom(op.Hhat_13_qq[c]), 2.0),
            "H_12p_qF": (mom(op.H_12p_qF[c]), 1.0 / 3.0),
            "H_13p_qq": (mom(op.H_13p_qq[c]), 0.5),
            "H_12m_qF": (mom(op.H_12m_qF[c]), 1.0 / 6.0),
            "Hd_13": (mom(op.Hd_13[c]), 1.0 / 6.0),
            "Hhat_12_ff": (mom(op.Hhat_12_ff[c]), 3.0),
            "H_12p_ff": (mom(op.H_12p_ff[c]), 5.0 / 24.0),
            "tH_12p_ff": (mom(op.tH_12p_ff[c]), 1.0 / 24.0),
            "H_12m_ff": (mom(op.H_12m_ff[c]), 1.0 / 24.0),
        }
        # Exact 2D local-operator moments of H_QQ^+ (SG: 89/9) and H_FF^+ (1: 40/3) for Nc=3, nf=2
        # (Use smooth bump supported strictly in the positive octant u1, u2, u3 > 0; check P23He1 on 2D bump)
        # Note: for xi=0.3, u1+u2+u3 = 0.6 > 0 has a genuine all-positive triangle!
        # Check P23He1 directly on 1D slice u2+u3=0.6:
        U2, U3 = np.meshgrid(ua, ub, indexing='ij')
        m23 = (ua > 0.05) & (ub > 0.05)
        res["He1_23"] = (float(np.dot(w, op.He1_23[c] @ phi0) / norm0), 0.5)
        # Full 2D check on H_FF^+(1) = 40/3 (when xi=0.3, positive triangle exists: u1,u2,u3 > 0.04)
        if xi > 0:
            U1_2d, U2_2d = np.meshgrid(op.u, op.u, indexing='ij')
            U3_2d = 2.0 * xi - U1_2d - U2_2d
            m_tri = (U1_2d > 0.03) & (U2_2d > 0.03) & (U3_2d > 0.03)
            Phi_tri = np.where(m_tri, (U1_2d - 0.03)**2 * (U2_2d - 0.03)**2 * (U3_2d - 0.03)**2, 0.0)
            n_tri = float(np.sum(Phi_tri))
            HS_t, _ = op.apply_H(Phi_tri, np.zeros_like(Phi_tri), singlet=True)
            _, HF_t = op.apply_H(np.zeros_like(Phi_tri), Phi_tri, singlet=True)
            # Note: H_QQ^+(SG) = Nc*(2.5+2.5-2/3) - (1/Nc)*(2-0.5-0.5+1/3) - 3*Cf + 4*nf*(1/6) = 89/9!
            res["H_QQ_SG_moment"] = (float(np.sum(HS_t) / n_tri), 89.0 / 9.0)
            res["H_FF_1_moment"] = (float(np.sum(HF_t) / n_tri), 40.0 / 3.0)
        checks[f"xi_{xi:.1f}"] = {
            k: {"num": v[0], "exact": v[1], "rel_err": abs(v[0] - v[1]) / abs(v[1])}
            for k, v in res.items()
        }
    # Off-diagonal V13^+, V13^- moments via scipy.integrate.quad
    v1, v3 = 0.3, 0.2
    s = v1 + v3
    ivp0 = quad(lambda u1: K_V13plus(np.array([u1]), np.array([s - u1]), np.array([v1]), np.array([v3]))[0], -1.0, 1.0, points=[0.0, v1, v3], limit=200)[0]
    ivp1 = quad(lambda u1: u1 * K_V13plus(np.array([u1]), np.array([s - u1]), np.array([v1]), np.array([v3]))[0], -1.0, 1.0, points=[0.0, v1, v3], limit=200)[0]
    ivm0 = quad(lambda u1: K_V13minus(np.array([u1]), np.array([s - u1]), np.array([v1]), np.array([v3]))[0], -1.0, 1.0, points=[0.0, v1, v3], limit=200)[0]
    ivm1 = quad(lambda u1: u1 * K_V13minus(np.array([u1]), np.array([s - u1]), np.array([v1]), np.array([v3]))[0], -1.0, 1.0, points=[0.0, v1, v3], limit=200)[0]
    wp_asym = float(K_Wplus(np.array([0.2]), np.array([0.3]), np.array([0.1]), np.array([0.4]))[0]
                    + K_Wplus(np.array([0.3]), np.array([0.2]), np.array([0.4]), np.array([0.1]))[0])
    wm_asym = float(K_Wminus(np.array([0.2]), np.array([0.3]), np.array([0.1]), np.array([0.4]))[0]
                    + K_Wminus(np.array([0.3]), np.array([0.2]), np.array([0.4]), np.array([0.1]))[0])
    checks["off_diagonal_quad"] = {
        "int_V13p": {"num": float(ivp0), "exact": 0.0},
        "int_u1_V13p": {"num": float(ivp1), "exact": 0.25},
        "int_V13m": {"num": float(ivm0), "exact": 0.0},
        "int_u1_V13m": {"num": float(ivm1), "exact": 1.0 / 12.0},
        "Wplus_antisym": wp_asym,
        "Wminus_antisym": wm_asym,
    }
    return checks


def main():
    t_start = time.time()
    results = {"meta": {"Nc": 3, "Lambda_LO_GRV98_nf3": 0.204, "Lambda_LO_GRV98_nf4": 0.175}}

    print("[1/5] Verifying BMP09 kernel identities at xi=0.0 and xi=0.3...")
    results["kernel_checks"] = verify_bmp09_kernels()
    print("  off-diag:", {k: (v["num"] if isinstance(v, dict) else v) for k, v in results["kernel_checks"]["off_diagonal_quad"].items()})

    print("[2/5] HY19 Table 1 benchmark at xi=0.0 (1 -> 10 GeV^2, nf=3, Lam=0.204, n'_f=2)...")
    t_P_1_10 = (1.0 / 9.0) * np.log(np.log(10.0 / 0.204**2) / np.log(1.0 / 0.204**2))
    hy19_ref = {
        1: {"exact_init": 47.0 / 200.0, "hy_init": 0.234, "hy_final": 0.162},
        2: {"exact_init": 781.0 / 4200.0, "hy_init": 0.185, "hy_final": 0.077},
        3: {"exact_init": 1313.0 / 18900.0, "hy_init": 0.069, "hy_final": 0.032},
    }
    hy_bench = {"t_P": float(t_P_1_10), "Nx_121": {}, "Nx_81_pirnay_bug": {}}
    op121_nf2 = ShiftedHexOperator(Nx=121, xi=0.0, Nc=3.0, nf=2.0)
    for ic in [1, 2, 3]:
        S0, F0 = make_ic_hy19(op121_nf2, ic)
        m0 = compute_Lpot_and_sumrules(op121_nf2, S0, F0)
        Sf, Ff = evolve_rk4(op121_nf2, S0, F0, t_P_1_10, dt=0.002, singlet=True)
        mf = compute_Lpot_and_sumrules(op121_nf2, Sf, Ff)
        symS = float(np.max(np.abs(Sf + Sf[::-1, ::-1])) / np.max(np.abs(Sf)))
        symF = float(np.max(np.abs(Ff + op121_nf2.P23(Ff))) / np.max(np.abs(Ff)))
        hy_bench["Nx_121"][f"IC{ic}"] = {"ref": hy19_ref[ic], "mu0_1": m0, "mu_10": mf, "symS": symS, "symF": symF}
        print(f"  IC{ic}: {m0['L_pot']:.5f}->{mf['L_pot']:.5f} (HY19: {hy19_ref[ic]['hy_init']}->{hy19_ref[ic]['hy_final']}), sum={mf['sum_q_gS']:+.2e}, L3gF={mf['L3gF_1']:+.2e}")
    # Pirnay t3evol.cpp:394 bug check at Nx=81
    op81_nf2 = ShiftedHexOperator(Nx=81, xi=0.0, Nc=3.0, nf=2.0)
    for ic in [1, 2, 3]:
        S0, F0 = make_ic_hy19(op81_nf2, ic)
        Sf, Ff = evolve_rk4(op81_nf2, S0, F0, t_P_1_10, dt=0.001, singlet=True)
        Sb, Fb = evolve_pirnay_bug(op81_nf2, S0, F0, t_P_1_10, n_outer=6, dt_inner=0.001)
        hy_bench["Nx_81_pirnay_bug"][f"IC{ic}"] = {
            "fixed": compute_Lpot_and_sumrules(op81_nf2, Sf, Ff)["L_pot"],
            "pirnay_bug": compute_Lpot_and_sumrules(op81_nf2, Sb, Fb)["L_pot"],
        }
    results["hy19_benchmark"] = hy_bench

    print("[3/5] Cusp anomalous dimensions at xi=0.0 (1.0 -> 1.01 GeV^2, n'_f=2)...")
    n_list = [2, 3, 4, 5, 6, 8, 10]
    S1_0, F1_0 = make_ic_hy19(op121_nf2, 1)
    S2_0, F2_0 = make_ic_hy19(op121_nf2, 2)
    # Single Euler step gives exact derivative d/dt_P = -H^+ (avoiding roundoff at tiny t_inf)
    dS1, dF1 = op121_nf2.apply_H(S1_0, F1_0, singlet=True)
    dS2, dF2 = op121_nf2.apply_H(S2_0, F2_0, singlet=True)
    q1_0, g1_0 = compute_moments_xi0(op121_nf2, S1_0, F1_0, n_list)
    q2_0, g2_0 = compute_moments_xi0(op121_nf2, S2_0, F2_0, n_list)
    # HY19 uses d/dt_HY = (1/2) d/dt_P -> multiply -dS by 0.5
    dq1, dg1 = compute_moments_xi0(op121_nf2, -0.5 * dS1, -0.5 * dF1, n_list)
    dq2, dg2 = compute_moments_xi0(op121_nf2, -0.5 * dS2, -0.5 * dF2, n_list)
    cusp = {}
    for n in n_list:
        M = np.array([[q1_0[n], g1_0[n]], [q2_0[n], g2_0[n]]])
        AB = np.linalg.solve(M, np.array([dq1[n], dq2[n]]))
        CD = np.linalg.solve(M, np.array([dg1[n], dg2[n]]))
        g_qq = (4.0 / 3.0) * (-0.5 + 1.0 / ((n + 1) * (n + 2)) - 2.0 * sum(1.0 / k for k in range(2, n + 2)))
        g_gg = 6.0 * (-1.0 / 12.0 + 1.0 / (n * (n + 1)) + 1.0 / ((n + 2) * (n + 3)) - sum(1.0 / k for k in range(2, n + 2))) - 2.0 / 3.0
        cusp[str(n)] = {
            "A_n": float(AB[0]), "B_n": float(AB[1]), "C_n": float(CD[0]), "D_n": float(CD[1]),
            "gamma_qq_np1": float(g_qq), "gamma_gg_np1": float(g_gg),
            "A_minus_gqq": float(AB[0] - g_qq), "D_minus_ggg": float(CD[1] - g_gg),
            "cond_M": float(np.linalg.cond(M)),
        }
        print(f"  n={n:2d}: A_n={AB[0]:+7.3f} (gqq={g_qq:+7.3f}, diff={AB[0]-g_qq:+6.3f}) | D_n={CD[1]:+7.3f} (ggg={g_gg:+7.3f}, diff={CD[1]-g_gg:+6.3f}) | cond={np.linalg.cond(M):.1f}")
    results["cusp_anomalous_dimensions"] = cusp

    print("[4/5] Grid and time-step convergence tables (xi=0.0 and xi=0.3)...")
    conv = {"grid": {"xi_0.0": {}, "xi_0.3": {}}, "dt": {}}
    for xi_c, key in [(0.0, "xi_0.0"), (0.3, "xi_0.3")]:
        for Nx in [41, 81, 121, 161]:
            op_c = ShiftedHexOperator(Nx=Nx, xi=xi_c, Nc=3.0, nf=2.0)
            entry = {}
            for ic in [1, 2, 3]:
                S0, F0 = make_ic_hy19(op_c, ic)
                Sf, Ff = evolve_rk4(op_c, S0, F0, t_P_1_10, dt=0.002, singlet=True)
                mf = compute_Lpot_and_sumrules(op_c, Sf, Ff)
                entry[f"IC{ic}"] = {
                    "L_pot_10": mf["L_pot"], "sum_q_gS": mf["sum_q_gS"], "L3gF_1": mf["L3gF_1"]
                }
            conv["grid"][key][str(Nx)] = entry
            print(f"  conv {key} Nx={Nx:3d}: IC1={entry['IC1']['L_pot_10']:.5f}, IC2={entry['IC2']['L_pot_10']:.5f}, IC3={entry['IC3']['L_pot_10']:.5f}, sum2={entry['IC2']['sum_q_gS']:+.2e}")
    # dt convergence at Nx=81, xi=0.0, IC2
    S0_dt, F0_dt = make_ic_hy19(op81_nf2, 2)
    for dt in [0.004, 0.002, 0.001, 0.0005]:
        Sf_dt, Ff_dt = evolve_rk4(op81_nf2, S0_dt, F0_dt, t_P_1_10, dt=dt, singlet=True)
        conv["dt"][str(dt)] = compute_Lpot_and_sumrules(op81_nf2, Sf_dt, Ff_dt)["L_pot"]
    results["convergence"] = conv

    print("[5/5] Production non-forward evolution suite (Nx=121, xi=0.0, 0.1, 0.3, 0.5)...")
    mu2_list = [2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 12.0]
    b0_4 = 11.0 - 2.0 * 4.0 / 3.0  # 25/3
    nf_suite = {"1_to_10_nf3_phys": {}, "2_to_12_nf4_phys": {}, "gluon_pole_evolution": {}}

    for xi in [0.0, 0.1, 0.3, 0.5]:
        xk = f"{xi:.1f}"
        # (a) 1 -> 10 GeV^2 with physical n'_f = n_f = 3
        op3 = ShiftedHexOperator(Nx=121, xi=xi, Nc=3.0, nf=3.0)
        e3 = {}
        for ic in [1, 2, 3]:
            S0, F0 = make_ic_hy19(op3, ic)
            m0 = compute_Lpot_and_sumrules(op3, S0, F0)
            Sf, Ff = evolve_rk4(op3, S0, F0, t_P_1_10, dt=0.002, singlet=True)
            mf = compute_Lpot_and_sumrules(op3, Sf, Ff)
            symF = float(np.max(np.abs(Ff + op3.P23(Ff))) / max(np.max(np.abs(Ff)), 1e-15))
            e3[f"IC{ic}"] = {
                "L_pot_1": m0["L_pot"], "L_pot_10": mf["L_pot"],
                "ratio": mf["L_pot"] / m0["L_pot"],
                "sum_q_gS_1": m0["sum_q_gS"], "sum_q_gS_10": mf["sum_q_gS"],
                "L3gF_1": m0["L3gF_1"], "L3gF_10": mf["L3gF_1"],
                "P23F_err": symF,
                "gp_int_1": m0["gp_int"], "gp_int_10": mf["gp_int"],
                "gp_max_1": m0["gp_max"], "gp_max_10": mf["gp_max"],
            }
        nf_suite["1_to_10_nf3_phys"][xk] = e3
        print(f"  1->10 (n'_f=3) xi={xk}: IC1 {e3['IC1']['L_pot_1']:.4f}->{e3['IC1']['L_pot_10']:.4f} ({e3['IC1']['ratio']:.3f}) | IC2 {e3['IC2']['L_pot_1']:.4f}->{e3['IC2']['L_pot_10']:.4f} | IC3 {e3['IC3']['L_pot_1']:.4f}->{e3['IC3']['L_pot_10']:.4f} | gp_int1={e3['IC1']['gp_int_10']:+.4e}")

        # (b) xi-odd nonzero initial gluon pole S^+(x,x,xi) != 0 (1 -> 10 GeV^2, n'_f = 3)
        Sgp0, Fgp0 = make_ic_hy19(op3, 1, xi_odd_amp=1.0)
        mgp0 = compute_Lpot_and_sumrules(op3, Sgp0, Fgp0)
        Sgpf, Fgpf = evolve_rk4(op3, Sgp0, Fgp0, t_P_1_10, dt=0.002, singlet=True)
        mgpf = compute_Lpot_and_sumrules(op3, Sgpf, Fgpf)
        nf_suite["gluon_pole_evolution"][xk] = {
            "IC1_pure_PhiF": {
                "gp_int_1": e3["IC1"]["gp_int_1"], "gp_int_10": e3["IC1"]["gp_int_10"],
                "gp_max_1": e3["IC1"]["gp_max_1"], "gp_max_10": e3["IC1"]["gp_max_10"],
            },
            "IC1_plus_xi_odd": {
                "gp_int_1": mgp0["gp_int"], "gp_int_10": mgpf["gp_int"],
                "gp_max_1": mgp0["gp_max"], "gp_max_10": mgpf["gp_max"],
                "L_pot_1": mgp0["L_pot"], "L_pot_10": mgpf["L_pot"],
            },
        }

        # (c) 2 -> 12 GeV^2 (nf = n'_f = 4, Lam = 0.175 GeV), singlet AND nonsinglet, IC 2 & 3!
        op4 = ShiftedHexOperator(Nx=121, xi=xi, Nc=3.0, nf=4.0)
        e4 = {}
        for ic in [2, 3]:
            S0, F0 = make_ic_hy19(op4, ic)
            Lp0 = compute_Lpot_and_sumrules(op4, S0, F0)["L_pot"]
            for mode, is_sing in [("singlet", True), ("nonsinglet", False)]:
                S_cur, F_cur = S0.copy(), F0.copy()
                t_prev = 0.0
                series = []
                for mu2 in mu2_list:
                    t_cur = (1.0 / b0_4) * np.log(np.log(mu2 / 0.175**2) / np.log(2.0 / 0.175**2))
                    if t_cur > t_prev:
                        S_cur, F_cur = evolve_rk4(op4, S_cur, F_cur, t_cur - t_prev, dt=0.002, singlet=is_sing)
                        t_prev = t_cur
                    Lp = compute_Lpot_and_sumrules(op4, S_cur, F_cur)["L_pot"]
                    if mu2 == 2.0:
                        gamma = None
                    else:
                        ln_ratio = np.log(np.log(2.0 / 0.175**2) / np.log(mu2 / 0.175**2))
                        gamma = float(np.log(Lp / Lp0) / ln_ratio) if (Lp * Lp0 > 0) else None
                    series.append({"mu2": mu2, "L_pot": float(Lp), "ratio": float(Lp / Lp0), "gamma_eff": gamma})
                e4[f"IC{ic}_{mode}"] = series
        nf_suite["2_to_12_nf4_phys"][xk] = e4
        print(f"  2->12 (n'_f=4) xi={xk}: IC2_S ratio={e4['IC2_singlet'][-1]['ratio']:.4f} (gam={e4['IC2_singlet'][-1]['gamma_eff']:.3f}) | IC2_NS ratio={e4['IC2_nonsinglet'][-1]['ratio']:.4f} (gam={e4['IC2_nonsinglet'][-1]['gamma_eff']:.3f})")

    results["nonforward_evolution"] = nf_suite
    results["meta"]["elapsed_seconds"] = round(time.time() - t_start, 2)

    out_path = os.path.join(OUT_DIR, "evolution_results.json")
    with open(out_path, "w") as fp:
        json.dump(results, fp, indent=2)
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)} bytes) in {results['meta']['elapsed_seconds']}s.")


if __name__ == "__main__":
    main()

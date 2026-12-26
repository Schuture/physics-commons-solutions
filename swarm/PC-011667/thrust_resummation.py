#!/usr/bin/env python3
"""
Self-contained perturbative QCD thrust resummation & matching library (CTTW formalism,
LL through N^4LL + fixed-order LO/NLO/NNLO).

Implements exact equations from:
  - Aglietti, Ferrera, Ju, Miao, PRL 134, 251904 (2025) [arXiv:2502.01570]
  - Aglietti, Ferrera, Ju [arXiv:2506.18707] (interacting saddle-point inversion)
  - Buonocore, Nason, Rottoli, Torrielli [arXiv:2603.06091] (direct variants A-D,
    Borel prescription App. B, scale variations Sec. 5, theta-function test Sec. 6)
  - van Beekveld, Buonocore et al. [arXiv:2511.16723] (dynamical mu_M modified logs App. B)
  - Weinzierl, JHEP 06 (2009) 041 [arXiv:0904.1077] (Table 0 NNLO thrust coefficients)
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import math
import cmath
import json
from pathlib import Path
import numpy as np
import scipy.special as sp_spec
from scipy import integrate
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
import mpmath as mp

# ==============================================================================
# 1. Exact SU(3) QCD constants (nf = 5)
# ==============================================================================
CF = 4.0 / 3.0
CA = 3.0
NF = 5
GAMMA_E = float(mp.euler)
ZETA2 = math.pi**2 / 6.0
ZETA3 = float(mp.zeta(3))
ZETA5 = float(mp.zeta(5))

# Beta-function coefficients for d(a_s)/d(ln mu^2) = -sum_{k>=0} beta_k a_s^{k+2}, a_s = alpha_s/pi
# (2502.01570 Eqs. 27-30)
BETA0 = (11.0 * CA - 2.0 * NF) / 12.0
BETA1 = (17.0 * CA**2 - 5.0 * CA * NF - 3.0 * CF * NF) / 24.0
BETA2 = (
    2857.0 / 54.0 * CA**3
    - (1415.0 / 54.0 * CA**2 + 205.0 / 18.0 * CA * CF - CF**2) * NF
    + (79.0 / 54.0 * CA + 11.0 / 9.0 * CF) * NF**2
) / 64.0
BETA3 = (
    1093.0 / 186624.0 * NF**3
    + NF**2 * (809.0 * ZETA3 / 2592.0 + 50065.0 / 41472.0)
    + NF * (-1627.0 * ZETA3 / 1728.0 - 1078361.0 / 41472.0)
    + 891.0 / 64.0 * ZETA3 + 149753.0 / 1536.0
)
BETA4 = -0.00179929 * NF**4 - 0.225857 * NF**3 + 17.156 * NF**2 - 181.799 * NF + 524.558

# Cusp & collinear/soft anomalous dimensions A_1..A_5, B_1..B_4 (2502.01570 Eqs. 31-37)
A1 = CF
A2 = 0.5 * CF * ((67.0 / 18.0 - math.pi**2 / 6.0) * CA - 5.0 / 9.0 * NF)
A3 = (
    (25.0 + 3.0 * math.pi**2) / 243.0 * NF**2
    + (288.0 * ZETA3 - 72.0 * math.pi**2 - 2381.0) / 324.0 * NF
    + (77515.0 - 390.0 * math.pi**2 - 35640.0 * ZETA3 + 198.0 * math.pi**4) / 1080.0
)
A4 = (
    (4.0 * ZETA3 / 81.0 - math.pi**2 / 27.0 + 91.0 / 4374.0) * NF**3
    + (-407.0 * ZETA3 / 108.0 - 31.0 * math.pi**4 / 1080.0 + 23.0 * math.pi**2 / 12.0 + 147199.0 / 46656.0) * NF**2
    + (-125.0 * ZETA5 / 18.0 - 7.0 * math.pi**2 * ZETA3 / 36.0 + 71057.0 * ZETA3 / 648.0
       + 143.0 * math.pi**4 / 180.0 - 266.0 * math.pi**2 / 9.0 - 1820789.0 / 15552.0) * NF
    + 3025.0 * ZETA5 / 12.0 - 6.0 * ZETA3**2 + 99.0 * math.pi**2 * ZETA3 / 8.0 - 24451.0 * ZETA3 / 24.0
    - 2033.0 * math.pi**6 / 15120.0 - 759.0 * math.pi**4 / 160.0 + 20483.0 * math.pi**2 / 144.0 + 4311229.0 / 5184.0
)
GAMMA_CUSP_4 = 49873.5  # nf = 5 estimate cited in 2502.01570 Eq. 34
A5 = 0.001302 * GAMMA_CUSP_4 + 16445.4 - 5225.93 * NF + 567.497 * NF**2 - 24.5952 * NF**3 + 0.356813 * NF**4

B1 = -1.5 * CF
B2 = (
    CA * CF * (1.5 * ZETA3 - 57.0 / 16.0 + 11.0 * math.pi**2 / 24.0)
    + CF**2 * (-3.0 * ZETA3 + math.pi**2 / 4.0 - 3.0 / 16.0)
    + CF * NF * (5.0 / 8.0 - math.pi**2 / 12.0)
)
B3 = (
    (-20.0 * ZETA3 / 81.0 + 173.0 * math.pi**2 / 972.0 - 191.0 / 324.0) * NF**2
    + (62.0 * ZETA3 / 9.0 + 52.0 * math.pi**4 / 405.0 - 1109.0 * math.pi**2 / 162.0 + 2467.0 / 108.0) * NF
    - 155.0 * ZETA5 / 9.0 - 4.0 * math.pi**2 * ZETA3 / 81.0 - 481.0 * ZETA3 / 27.0
    - 2539.0 * math.pi**4 / 1080.0 + 26189.0 * math.pi**2 / 432.0 - 18797.0 / 108.0
)
B4 = 2592.79 - 620.792 * NF + 44.0707 * NF**2 - 0.949394 * NF**3

# Hard-virtual constants C_1..C_3 normalized to sigma_tot (2502.01570 Eqs. 38-40; gamma_E fixed in Eq. 39)
def _C_coeffs(gE=GAMMA_E):
    c1 = CF * (-5.0 / 4.0 + 1.5 * gE - gE**2)
    c2 = (
        CA * CF * (41.0 * ZETA3 / 6.0 - 1.5 * gE * ZETA3 - 491.0 / 96.0 + 57.0 * gE / 16.0
                   - 169.0 * gE**2 / 144.0 - 11.0 * gE**3 / 12.0 - 275.0 * math.pi**2 / 864.0
                   - 11.0 * gE * math.pi**2 / 24.0 + gE**2 * math.pi**2 / 12.0 + 31.0 * math.pi**4 / 1440.0)
        + CF**2 * (-9.0 * ZETA3 / 2.0 + 3.0 * gE * ZETA3 + 41.0 / 32.0 - 27.0 * gE / 16.0
                   + 19.0 * gE**2 / 8.0 - 1.5 * gE**3 + 0.5 * gE**4
                   + 17.0 * math.pi**2 / 96.0 - gE * math.pi**2 / 4.0 + 19.0 * math.pi**4 / 720.0)
        + CF * NF * (-5.0 * ZETA3 / 6.0 + 35.0 / 48.0 - 5.0 * gE / 8.0 + 11.0 * gE**2 / 72.0
                     + gE**3 / 6.0 + 25.0 * math.pi**2 / 432.0 + gE * math.pi**2 / 12.0)
    )
    return c1, c2

C1, C2 = _C_coeffs(GAMMA_E)
C3 = -0.573462 * NF**2 + 4.90384 * NF + 13.4156
C1_NBAR, C2_NBAR = _C_coeffs(0.0)

# Total hadronic cross-section ratio sigma_tot / sigma_0 = 1 + r1*a_s + r2*a_s^2 + r3*a_s^3 (nf=5)
A_TOT_2PI = 3.0 * (CA**2 - 1.0) / (4.0 * CA)  # = 2.0
B_TOT_2PI = (CA**2 - 1.0) / (8.0 * CA) * (
    (243.0 / 4.0 - 44.0 * ZETA3) * CA + 3.0 / (4.0 * CA) + (8.0 * ZETA3 - 11.0) * NF
)
R_TOT_1 = A_TOT_2PI / 2.0        # = 1.0
R_TOT_2 = B_TOT_2PI / 4.0        # = 1.409230...
R_TOT_3 = -6.63694 - 1.20013 * NF - 0.00518 * NF**2  # = -12.76709 (Baikov et al. 2008 / PDG, nf=5)

# Hard constants normalized to sigma_0 (Born): C_born = (sigma_tot/sigma_0) * C_tot
C1_BORN = C1 + R_TOT_1
C2_BORN = C2 + R_TOT_1 * C1 + R_TOT_2
C3_BORN = C3 + R_TOT_1 * C2 + R_TOT_2 * C1 + R_TOT_3

def run_as(mu_ratio, alpha_s_Q=0.118, loops=5):
    """Exact RK4 solution of d(a_s)/d(ln mu^2) = -sum_{k=0}^{loops-1} beta_k a_s^{k+2} from Q to mu = mu_ratio*Q."""
    a0 = alpha_s_Q / math.pi
    if abs(mu_ratio - 1.0) < 1e-15:
        return a0
    betas = [BETA0, BETA1, BETA2, BETA3, BETA4][:loops]
    def rhs(a):
        s = 0.0
        ap = a * a
        for b in betas:
            s -= b * ap
            ap *= a
        return s
    t_end = 2.0 * math.log(mu_ratio)
    n_steps = 200
    dt = t_end / n_steps
    a = a0
    for _ in range(n_steps):
        k1 = rhs(a)
        k2 = rhs(a + 0.5 * dt * k1)
        k3 = rhs(a + 0.5 * dt * k2)
        k4 = rhs(a + dt * k3)
        a += (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return a

# ==============================================================================
# 2. Exact Sudakov Functions g1, f2, f3, f4, f5 (at mu_R = mu_L = Q)
# ==============================================================================
def g1_func(lam):
    lbar = 1.0 - lam
    ltil = 1.0 - 2.0 * lam
    return -(A1 / BETA0) * (ltil * np.log(ltil) - 2.0 * lbar * np.log(lbar))

def f2_func(lam, gE=GAMMA_E):
    lbar = 1.0 - lam
    ltil = 1.0 - 2.0 * lam
    ln_b = np.log(lbar)
    ln_t = np.log(ltil)
    return (
        A2 / BETA0**2 * (ln_t - 2.0 * ln_b)
        + 2.0 * gE * A1 / BETA0 * (ln_t - ln_b)
        + A1 * BETA1 / BETA0**3 * (ln_b**2 - 0.5 * ln_t**2 - (ln_t - 2.0 * ln_b))
        + B1 / BETA0 * ln_b
    )

def f3_func(lam, gE=GAMMA_E):
    lbar = 1.0 - lam
    ltil = 1.0 - 2.0 * lam
    ln_b = np.log(lbar)
    ln_t = np.log(ltil)
    return (
        -A3 * lam**2 / (BETA0**2 * lbar * ltil)
        + BETA1 * A2 / (BETA0**3 * lbar * ltil) * (3.0 * lam**2 + lbar * ln_t - 2.0 * ltil * ln_b)
        - 2.0 * gE * A2 * lam / (BETA0 * lbar * ltil)
        + gE**2 * A1 * lam * (2.0 * lam - 3.0) / (lbar * ltil)
        - 2.0 * BETA1 * gE * A1 / (BETA0**2 * lbar * ltil) * (ltil * ln_b - lbar * ln_t - lam)
        - BETA1**2 * A1 / BETA0**4 * (lam**2 / (lbar * ltil) - ln_b / lbar * (2.0 * lam + ln_b) + 0.5 * ln_t**2 / ltil + 2.0 * lam / ltil * ln_t)
        - BETA2 * A1 / (BETA0**3 * lbar * ltil) * (lam**2 + lbar * ltil * (ln_t - 2.0 * ln_b))
        - B2 * lam / (BETA0 * lbar)
        + B1 * BETA1 / (BETA0**2 * lbar) * (lam + ln_b)
        - gE * B1 * lam / lbar
    )

def f4_func(lam, gE=GAMMA_E):
    lbar = 1.0 - lam
    ltil = 1.0 - 2.0 * lam
    ln_b = np.log(lbar)
    ln_t = np.log(ltil)
    d2 = lbar**2 * ltil**2
    return (
        -A4 * lam**2 * (2.0 * lam**2 - 6.0 * lam + 3.0) / (3.0 * BETA0**2 * d2)
        + BETA1 * A3 / (6.0 * BETA0**3 * d2) * (15.0 * lam**2 + 10.0 * (lam - 3.0) * lam**3 + 3.0 * lbar**2 * ln_t - 6.0 * ltil**2 * ln_b)
        + gE * A3 * lam * (3.0 * lam - 2.0) / (BETA0 * d2)
        + gE**2 * A2 * lam * (4.0 * lam**3 - 12.0 * lam**2 + 15.0 * lam - 6.0) / d2
        + BETA1 * gE * A2 / (BETA0**2 * d2) * (lam * (2.0 - 3.0 * lam) + 2.0 * lbar**2 * ln_t - 2.0 * ltil**2 * ln_b)
        + 2.0 * BETA2 * A2 * lam**3 * (4.0 * lam - 3.0) / (3.0 * BETA0**3 * d2)
        - BETA1**2 * A2 / (6.0 * BETA0**4 * d2) * (lam**2 * (22.0 * lam**2 - 30.0 * lam + 9.0) + 3.0 * lbar**2 * ln_t**2 + 3.0 * lbar**2 * ln_t - 6.0 * ltil**2 * ln_b * (ln_b + 1.0))
        + BETA1 * gE**2 * A1 / (BETA0 * d2) * (2.0 * lbar**2 * ln_t - ltil**2 * ln_b)
        + BETA0 * gE**3 * A1 * lam * (12.0 * lam**3 - 36.0 * lam**2 + 39.0 * lam - 14.0) / (3.0 * d2)
        - BETA1**2 * gE * A1 / (BETA0**3 * d2) * ((4.0 * lam - 3.0) * lam**2 - ltil**2 * ln_b**2 + lbar**2 * ln_t**2)
        - BETA1**3 * A1 / (6.0 * BETA0**5 * d2) * (4.0 * (3.0 - 4.0 * lam) * lam**3 + 2.0 * ltil**2 * ln_b * (ln_b**2 - 3.0 * lam**2) + 12.0 * lbar**2 * lam**2 * ln_t - lbar**2 * ln_t**3)
        + BETA2 * gE * A1 * lam**2 * (4.0 * lam - 3.0) / (BETA0**2 * d2)
        + BETA1 * BETA2 * A1 / (6.0 * BETA0**4 * d2) * (lam**2 * (2.0 * lam * (3.0 - 7.0 * lam) + 3.0) + 3.0 * (8.0 * lam**2 - 4.0 * lam + 1.0) * lbar**2 * ln_t - 6.0 * ltil**2 * (-2.0 * lbar * lam + 1.0) * ln_b)
        - BETA3 * A1 / (6.0 * BETA0**3 * d2) * ((2.0 * (lam - 3.0) * lam + 3.0) * lam**2 - 6.0 * (2.0 * lam**2 - 3.0 * lam + 1.0)**2 * ln_b + 3.0 * (2.0 * lam**2 - 3.0 * lam + 1.0)**2 * ln_t)
        - B3 * (2.0 - lam) * lam / (2.0 * BETA0 * lbar**2)
        - gE * B2 * (2.0 - lam) * lam / lbar**2
        - BETA1 * B2 * (lam**2 - 2.0 * lam - 2.0 * ln_b) / (2.0 * BETA0**2 * lbar**2)
        - BETA0 * gE**2 * B1 * (2.0 - lam) * lam / (2.0 * lbar**2)
        + BETA1 * gE * B1 * ln_b / (BETA0 * lbar**2)
        - BETA2 * B1 * lam**2 / (2.0 * BETA0**2 * lbar**2)
        + BETA1**2 * B1 * (lam - ln_b) * (lam + ln_b) / (2.0 * BETA0**3 * lbar**2)
    )

def f5_func(lam, gE=GAMMA_E, appA_typo=False):
    lbar = 1.0 - lam
    ltil = 1.0 - 2.0 * lam
    ln_b = np.log(lbar)
    ln_t = np.log(ltil)
    d3 = lbar**3 * ltil**3
    P1 = 4.0 * lam**4 - 18.0 * lam**3 + 33.0 * lam**2 - 24.0 * lam + 6.0
    P2 = 12.0 * lam**3 - 36.0 * lam**2 + 32.0 * lam - 9.0
    P3 = -24.0 * lam**5 + 108.0 * lam**4 - 198.0 * lam**3 + 193.0 * lam**2 - 99.0 * lam + 21.0
    P4 = 28.0 * lam**4 - 84.0 * lam**3 + 105.0 * lam**2 - 63.0 * lam + 15.0
    P5 = 7.0 * lam**2 - 9.0 * lam + 3.0
    P6 = lam**2 - 3.0 * lam + 3.0
    # In 2502.01570 Eq. (25), the A2 term prints -12*gamma_E^3*beta_0^6*lam*P3 inside outer lam*(...);
    # removing the spurious inner factor of lam restores exact 22-digit RGE agreement!
    gE3_term = (-12.0 * gE**3 * BETA0**6 * lam * P3) if appA_typo else (-12.0 * gE**3 * BETA0**6 * P3)
    return (
        -A5 * lam**2 / (6.0 * BETA0**2 * d3) * P1
        - A4 / (18.0 * BETA0**3 * d3) * (12.0 * lam * P5 * BETA0**2 * gE - BETA1 * (6.0 * lbar**3 * ln_t - 12.0 * ltil**3 * ln_b + 7.0 * lam**2 * P1))
        + A3 / (18.0 * BETA0**4 * d3) * (
            -9.0 * BETA1**2 * lbar**3 * ln_t**2 + 18.0 * BETA1**2 * ltil**3 * ln_b**2
            + 6.0 * (6.0 * gE * BETA0**2 - BETA1) * BETA1 * lbar**3 * ln_t
            - 12.0 * (3.0 * gE * BETA0**2 - BETA1) * BETA1 * ltil**3 * ln_b
            + lam * (lam * (9.0 * BETA0 * BETA2 * lam * (4.0 * lam**3 - 18.0 * lam**2 + 19.0 * lam - 6.0)
                            + BETA1**2 * (-52.0 * lam**4 + 234.0 * lam**3 - 303.0 * lam**2 + 150.0 * lam - 24.0))
                     + 12.0 * gE * BETA1 * BETA0**2 * P5
                     - 18.0 * gE**2 * BETA0**4 * (3.0 * P5 - 2.0 * lam * P1))
        )
        + A2 / (18.0 * BETA0**5 * d3) * (
            lam * (-12.0 * gE * (BETA0 * BETA2 - BETA1**2) * BETA0**2 * lam * (18.0 * lam**2 - 25.0 * lam + 9.0)
                   + lam * (3.0 * BETA0**2 * BETA3 * lam * (20.0 * lam**3 - 54.0 * lam**2 + 45.0 * lam - 12.0)
                            + BETA1**3 * (100.0 * lam**4 - 342.0 * lam**3 + 339.0 * lam**2 - 114.0 * lam + 6.0)
                            - 2.0 * BETA0 * BETA2 * BETA1 * (80.0 * lam**4 - 252.0 * lam**3 + 237.0 * lam**2 - 75.0 * lam + 3.0))
                   + gE3_term)
            + 6.0 * BETA1**3 * lbar**3 * ln_t**3 - 12.0 * BETA1**3 * ltil**3 * ln_b**3
            - 36.0 * gE * BETA0**2 * BETA1**2 * (lbar**3 * ln_t**2 - ltil**3 * ln_b**2)
            + 6.0 * BETA1 * (12.0 * gE**2 * BETA0**4 - (BETA1**2 - BETA0 * BETA2) * (6.0 * lam - 1.0)) * lbar**3 * ln_t
            - 12.0 * BETA1 * (3.0 * gE**2 * BETA0**4 - (BETA1**2 - BETA0 * BETA2) * (3.0 * lam - 1.0)) * ltil**3 * ln_b
        )
        + 2.0 * A1 / d3 * (
            BETA1**4 / (24.0 * BETA0**6) * (-56.0 * lam**6 + 108.0 * lam**5 - 66.0 * lam**4 + 12.0 * lam**3
                                            - 8.0 * (4.0 * lam - 3.0) * lbar**3 * lam**2 * ln_t + 4.0 * (2.0 * lam - 3.0) * ltil**3 * lam**2 * ln_b
                                            + 12.0 * lbar**3 * lam * ln_t**2 - 12.0 * ltil**3 * lam * ln_b**2
                                            - lbar**3 * ln_t**4 + 2.0 * lbar**3 * ln_t**3 + 2.0 * ltil**3 * ln_b**4 - 4.0 * ltil**3 * ln_b**3)
            + gE * BETA1**3 / (6.0 * BETA0**4) * (2.0 * lbar**3 * ln_t**3 - 3.0 * lbar**3 * ln_t**2 - 12.0 * lam * lbar**3 * ln_t
                                                  - 2.0 * ltil**3 * ln_b**3 + 3.0 * ltil**3 * ln_b**2 + 6.0 * lam * ltil**3 * ln_b + lam**2 * P2)
            + BETA1**2 * gE**2 / (2.0 * BETA0**2) * (4.0 * lam**4 - 6.0 * lam**2 + 3.0 * lam - 2.0 * lbar**3 * ln_t**2 + 2.0 * lbar**3 * ln_t + ltil**3 * ln_b**2 - ltil**3 * ln_b)
            - BETA1**2 * BETA2 / (36.0 * BETA0**5) * (-164.0 * lam**6 + 306.0 * lam**5 - 165.0 * lam**4 + 12.0 * lam**3 + 6.0 * lam**2
                                                      + 18.0 * lbar**3 * lam * ln_t**2 - 18.0 * ltil**3 * lam * ln_b**2
                                                      + 12.0 * ln_b * (3.0 * lam * lbar**2 - 1.0) * ltil**3
                                                      + (144.0 * lam**6 - 576.0 * lam**5 + 900.0 * lam**4 - 690.0 * lam**3 + 270.0 * lam**2 - 54.0 * lam + 6.0) * ln_t)
            + BETA1 * gE**3 / 6.0 * (-lam * P3 + 8.0 * lbar**3 * ln_t - 2.0 * ltil**3 * ln_b)
            - gE * BETA1 * BETA2 * lam / (3.0 * BETA0**3) * (-6.0 * lbar**3 * ln_t + 3.0 * ltil**3 * ln_b + lam * P2)
            + BETA1 * BETA3 / (18.0 * BETA0**4) * (-28.0 * lam**6 + 72.0 * lam**5 - 51.0 * lam**4 + 6.0 * lam**3 + 3.0 * lam**2
                                                   - 3.0 * (2.0 * lam * (lam * (8.0 * lam - 9.0) + 3.0) - 1.0) * lbar**3 * ln_t
                                                   + 3.0 * (lam * (lam * (4.0 * lam - 9.0) + 6.0) - 2.0) * ltil**3 * ln_b)
            + BETA0**2 * gE**4 / 12.0 * lam * (2.0 * lam - 3.0) * P4
            + gE * lam**2 * BETA3 / (6.0 * BETA0**2) * P2
            + BETA2**2 / (36.0 * BETA0**4) * (-20.0 * lam**6 - 18.0 * lam**5 + 69.0 * lam**4 - 42.0 * lam**3 + 6.0 * lam**2 - 12.0 * d3 * ln_b + 6.0 * d3 * ln_t)
            - BETA4 / (36.0 * BETA0**3) * (lam**2 * P1 - 12.0 * d3 * ln_b + 6.0 * d3 * ln_t)
            - gE**2 * BETA2 / (2.0 * BETA0) * lam * (4.0 * lam**3 - 6.0 * lam + 3.0)
        )
        - B4 * lam / (3.0 * BETA0 * lbar**3) * P6
        + B3 / (3.0 * BETA0**2 * lbar**3) * ((lam * P6 + 3.0 * ln_b) * BETA1 - 3.0 * lam * P6 * BETA0**2 * gE)
        - B2 / (3.0 * BETA0**3 * lbar**3) * (3.0 * lam * P6 * gE**2 * BETA0**4 - 6.0 * ln_b * BETA1 * gE * BETA0**2 - (lam - 3.0) * lam**2 * BETA2 * BETA0 + ((lam - 3.0) * lam**2 + 3.0 * ln_b**2) * BETA1**2)
        - B1 / (6.0 * BETA0**4 * lbar**3) * (2.0 * lam * P6 * gE**3 * BETA0**6 + 3.0 * (lam * P6 - 2.0 * ln_b) * BETA1 * gE**2 * BETA0**4 + 6.0 * lam * BETA2 * gE * BETA0**3
                                             + ((3.0 - 2.0 * lam) * lam**2 * BETA3 - 6.0 * (-ln_b**2 + ln_b + lam) * BETA1**2 * gE) * BETA0**2
                                             + 2.0 * lam * (lam * (2.0 * lam - 3.0) - 3.0 * ln_b) * BETA1 * BETA2 * BETA0
                                             + (-2.0 * ln_b**3 + 3.0 * ln_b**2 + 6.0 * lam * ln_b + (3.0 - 2.0 * lam) * lam**2) * BETA1**3)
    )

# ==============================================================================
# 3. Exact Scale-Dependent Sudakov Functions & Hard Factor (mu_R, mu_L)
# ==============================================================================
# Using exact RG transformation:
#   a_s(Q) = a_s * (1 + d1*a_s + d2*a_s^2 + d3*a_s^3 + d4*a_s^4)   [a_s = a_s(mu_R), l_R = ln(mu_R^2/Q^2)]
#   L = L_{mu_L} + l_L                                             [l_L = ln(Q/mu_L)]
#   lam(Q) = beta0*a_s(Q)*L = lam_L + eps * [d1*lam_L + b0*l_L] + eps^2 * [d2*lam_L + d1*b0*l_L] + ...
# Truncated analytically in powers of eps = a_s(mu_R) at FIXED lam_L = beta0*a_s(mu_R)*L_{mu_L}!
# Notice: F_res(lam_L; mu_R, mu_L) satisfies F_res(0; mu_R, mu_L) == 0 identically,
# and C(a_s; mu_R, mu_L) absorbs the lam_L=0 piece exp(F(a_s(Q), l_L)) truncated at matching order!

def _asQ_poly_coeffs(mu_R_ratio):
    lR = 2.0 * math.log(mu_R_ratio)
    d1 = BETA0 * lR
    d2 = BETA0**2 * lR**2 + BETA1 * lR
    d3 = BETA0**3 * lR**3 + 2.5 * BETA0 * BETA1 * lR**2 + BETA2 * lR
    d4 = BETA0**4 * lR**4 + (13.0 / 3.0) * BETA0**2 * BETA1 * lR**3 + (3.0 * BETA0 * BETA2 + 1.5 * BETA1**2) * lR**2 + BETA3 * lR
    return d1, d2, d3, d4

def _poly_mul(p, q, deg):
    res = [0.0] * (deg + 1)
    for i in range(min(len(p), deg + 1)):
        pi = p[i]
        if isinstance(pi, (int, float)) and pi == 0.0:
            continue
        for j in range(min(len(q), deg + 1 - i)):
            res[i + j] = res[i + j] + pi * q[j]
    return res

def _poly_inv(p, deg):
    """Inverse of polynomial p(eps) with p[0] = 1, truncated to degree deg."""
    inv = [0.0] * (deg + 1)
    inv[0] = 1.0 / p[0]
    for k in range(1, deg + 1):
        s = 0.0
        for j in range(1, min(len(p), k + 1)):
            s = s + p[j] * inv[k - j]
        inv[k] = -s / p[0]
    return inv

def _poly_compose_taylor(f_taylor, delta_poly, deg):
    """Given Taylor coeffs f_taylor[m] = f^{(m)}(x0)/m! and delta_poly = sum_{j>=1} c_j eps^j,
    compute f(x0 + delta_poly(eps)) truncated to eps^deg."""
    res = [f_taylor[0]] + [0.0] * deg
    dpow = [1.0] + [0.0] * deg
    for m in range(1, min(len(f_taylor), deg + 1)):
        dpow = _poly_mul(dpow, delta_poly, deg)
        fm = f_taylor[m]
        for k in range(m, deg + 1):
            res[k] = res[k] + fm * dpow[k]
    return res

def _g1_taylor_exact(lam, max_m):
    """Exact closed-form Taylor coeffs g1^{(m)}(lam)/m! for any real/complex array or scalar lam."""
    lbar = 1.0 - lam
    ltil = 1.0 - 2.0 * lam
    res = [g1_func(lam)]
    if max_m >= 1:
        res.append((2.0 * A1 / BETA0) * (np.log(ltil) - np.log(lbar)))
    for m in range(2, max_m + 1):
        # g1^{(m)} / m! = -(2*A1/BETA0) * (1/(m*(m-1))) * (2^{m-1}/ltil^{m-1} - 1/lbar^{m-1})
        res.append(-(2.0 * A1 / BETA0) / (m * (m - 1)) * ((2.0 ** (m - 1)) / (ltil ** (m - 1)) - 1.0 / (lbar ** (m - 1))))
    return res

def _func_taylor_at(func, lam, max_m, N=None):
    """Vectorized Cauchy-FFT Taylor coefficients f^{(m)}(lam)/m! using minimal exact node count N."""
    if max_m == 0:
        return [func(lam)]
    lam_arr = np.asarray(lam)
    dist = np.minimum(np.abs(0.5 - lam_arr), np.abs(1.0 - lam_arr))
    if max_m == 1:
        # 2-point central complex-step/finite difference (exact to O(h^2) ~ 1e-12 with h = 1e-6!)
        h = np.minimum(1e-6, 1e-4 * dist)
        fp = func(lam_arr + h)
        fm = func(lam_arr - h)
        c0 = 0.5 * (fp + fm)
        c1 = (fp - fm) / (2.0 * h)
        if np.isscalar(lam):
            c0, c1 = c0.item(), c1.item()
            if not isinstance(lam, complex): c0, c1 = c0.real, c1.real
        elif not np.iscomplexobj(lam_arr):
            c0, c1 = c0.real, c1.real
        return [c0, c1]
    if N is None:
        N = max(16, 4 * max_m + 4)
    R = np.minimum(0.02, 0.08 * dist)
    angles = np.exp(2j * np.pi * np.arange(N) / N)
    z_nodes = np.expand_dims(lam_arr, -1) + np.expand_dims(R, -1) * angles
    vals = func(z_nodes)
    coeffs = []
    for m in range(max_m + 1):
        cm = np.mean(vals * (angles ** (-m)), axis=-1) / (R ** m)
        if np.isscalar(lam):
            cm = cm.item()
            if not isinstance(lam, complex):
                cm = cm.real
        elif not np.iscomplexobj(lam_arr):
            cm = cm.real
        coeffs.append(cm)
    return coeffs

def sudakov_components_scaled(lam, order_k, mu_R_ratio=1.0, mu_L_ratio=1.0, gE=GAMMA_E, appA_typo=False):
    """
    Return [g1_s(lam), f2_s(lam), f3_s(lam), f4_s(lam), f5_s(lam)] truncated to order_k+1 terms,
    such that:
      F_res(a_s(mu_R), lam) = g1_s(lam)/(a_s*BETA0) + f2_s(lam) + a_s*f3_s(lam) + a_s^2*f4_s(lam) + a_s^3*f5_s(lam)
    with F_res(a_s, 0) == 0 identically (constant piece moved into hard_C_scaled!).
    """
    # Fast path: mu_R = mu_L = Q
    if abs(mu_R_ratio - 1.0) < 1e-14 and abs(mu_L_ratio - 1.0) < 1e-14:
        out = [g1_func(lam)]
        if order_k >= 1: out.append(f2_func(lam, gE=gE))
        if order_k >= 2: out.append(f3_func(lam, gE=gE))
        if order_k >= 3: out.append(f4_func(lam, gE=gE))
        if order_k >= 4: out.append(f5_func(lam, gE=gE, appA_typo=appA_typo))
        return out

    # General (mu_R, mu_L) exact polynomial expansion in eps = a_s(mu_R) at fixed lam:
    # a_s(Q) = eps * R(eps), where R(eps) = 1 + d1*eps + d2*eps^2 + d3*eps^3 + d4*eps^4
    # lam_Q = lam + delta(eps), where delta(eps) = [d1*lam + b0*lL]*eps + [d2*lam + d1*b0*lL]*eps^2 + ...
    d1, d2, d3, d4 = _asQ_poly_coeffs(mu_R_ratio)
    lL = math.log(1.0 / mu_L_ratio)  # ln(Q / mu_L)
    b0_lL = BETA0 * lL
    deg = order_k  # need up to eps^order_k in eps * F = g1/b0 + eps*f2 + eps^2*f3 + ...

    R_poly = [1.0, d1, d2, d3, d4][:deg + 1]
    R_inv = _poly_inv(R_poly, deg)
    delta_lam = [0.0, d1 * lam + b0_lL, d2 * lam + d1 * b0_lL, d3 * lam + d2 * b0_lL, d4 * lam + d3 * b0_lL][:deg + 1]
    delta_zero = [0.0, b0_lL, d1 * b0_lL, d2 * b0_lL, d3 * b0_lL][:deg + 1]

    # Helper to compute eps*F(a_s(Q), lam_Q) up to eps^deg at a point (lam0, delta)
    def eval_epsF_poly(lam0, dpoly):
        # 1. (1/b0) * R_inv(eps) * g1(lam0 + dpoly)  [exact closed-form analytic derivatives!]
        tg1 = _g1_taylor_exact(lam0, deg)
        g1_p = _poly_compose_taylor(tg1, dpoly, deg)
        tot = [x / BETA0 for x in _poly_mul(R_inv, g1_p, deg)]
        # 2. eps * f2(lam0 + dpoly)
        if order_k >= 1:
            tf2 = _func_taylor_at(lambda x: f2_func(x, gE=gE), lam0, deg - 1)
            f2_p = _poly_compose_taylor(tf2, dpoly, deg - 1)
            for k in range(1, deg + 1):
                tot[k] = tot[k] + f2_p[k - 1]
        # 3. eps^2 * R(eps) * f3(lam0 + dpoly)
        if order_k >= 2:
            tf3 = _func_taylor_at(lambda x: f3_func(x, gE=gE), lam0, deg - 2)
            f3_p = _poly_compose_taylor(tf3, dpoly, deg - 2)
            rf3 = _poly_mul(R_poly[:deg - 1], f3_p, deg - 2)
            for k in range(2, deg + 1):
                tot[k] = tot[k] + rf3[k - 2]
        # 4. eps^3 * R(eps)^2 * f4(lam0 + dpoly)
        if order_k >= 3:
            tf4 = _func_taylor_at(lambda x: f4_func(x, gE=gE), lam0, deg - 3)
            f4_p = _poly_compose_taylor(tf4, dpoly, deg - 3)
            R2 = _poly_mul(R_poly[:deg - 2], R_poly[:deg - 2], deg - 3)
            r2f4 = _poly_mul(R2, f4_p, deg - 3)
            for k in range(3, deg + 1):
                tot[k] = tot[k] + r2f4[k - 3]
        # 5. eps^4 * R(eps)^3 * f5(lam0 + dpoly)
        if order_k >= 4:
            f5_0 = f5_func(lam0, gE=gE, appA_typo=appA_typo)
            tot[4] = tot[4] + f5_0
        return tot

    tot_lam = eval_epsF_poly(lam, delta_lam)
    # Subtract the lam=0 constant piece (moved into hard factor C so F_res(0) == 0!)
    if abs(lL) > 1e-14:
        tot_0 = eval_epsF_poly(0.0, delta_zero)
        for k in range(deg + 1):
            tot_lam[k] = tot_lam[k] - tot_0[k]
    # Convert tot_lam[0] back to g1_s = BETA0 * tot_lam[0], and [f2_s, f3_s, f4_s, f5_s] = tot_lam[1:]
    out = [BETA0 * tot_lam[0]] + tot_lam[1:]
    return out

def sudakov_g(lam, a_s, order_k, mu_R_ratio=1.0, mu_L_ratio=1.0, gE=GAMMA_E, appA_typo=False):
    comps = sudakov_components_scaled(lam, order_k, mu_R_ratio, mu_L_ratio, gE=gE, appA_typo=appA_typo)
    val = comps[0] / (a_s * BETA0)
    if order_k >= 1: val = val + comps[1]
    if order_k >= 2: val = val + a_s * comps[2]
    if order_k >= 3: val = val + (a_s**2) * comps[3]
    if order_k >= 4: val = val + (a_s**3) * comps[4]
    return val

def hard_C_coeffs_scaled(mu_R_ratio=1.0, mu_L_ratio=1.0, C_mode='tot', gE=GAMMA_E):
    """
    Exact perturbative coefficients [1, C1_s, C2_s, C3_s] of C(a_s(mu_R); mu_R, mu_L) = C(a_s(Q)) * exp(F(a_s(Q), l_L)),
    where F(a_s(Q), l_L) is the lam=0 piece removed from sudakov_components_scaled!
    """
    if C_mode == 'none':
        return [1.0, 0.0, 0.0, 0.0]
    if C_mode in ('tot', 'tot_p1'):
        c1, c2, c3 = (C1, C2, C3) if abs(gE - GAMMA_E) < 1e-12 else (C1_NBAR, C2_NBAR, C3)
    elif C_mode == 'born':
        c1, c2, c3 = C1_BORN, C2_BORN, C3_BORN
    elif C_mode == 'buon_table1':
        # Reproduces 2603.06091 Table 1 exactly: C_k scaled by 1/pi^k
        c1, c2, c3 = C1 / math.pi, C2 / (math.pi**2), C3 / (math.pi**3)
    else:
        raise ValueError(f"Unknown C_mode: {C_mode}")

    if abs(mu_R_ratio - 1.0) < 1e-14 and abs(mu_L_ratio - 1.0) < 1e-14:
        return [1.0, c1, c2, c3]

    # Expand C(a_s(Q)) in powers of eps = a_s(mu_R) up to eps^3
    d1, d2, d3, _ = _asQ_poly_coeffs(mu_R_ratio)
    R_poly = [1.0, d1, d2, d3]
    # a_s(Q) = eps*R, a_s(Q)^2 = eps^2*R^2, a_s(Q)^3 = eps^3*R^3
    C_poly = [1.0, c1, c1 * d1 + c2, c1 * d2 + c2 * (2.0 * d1) + c3]

    # Multiply by exp(F(a_s(Q), l_L)) truncated to eps^3!
    lL = math.log(1.0 / mu_L_ratio)
    if abs(lL) > 1e-14:
        b0_lL = BETA0 * lL
        delta_zero = [0.0, b0_lL, d1 * b0_lL, d2 * b0_lL, d3 * b0_lL]
        R_inv = _poly_inv([1.0, d1, d2, d3, 0.0], 4)
        # Compute eps*F(a_s(Q), l_L) up to eps^4 -> F(a_s(Q), l_L) up to eps^3!
        tg1 = _func_taylor_at(g1_func, 0.0, 4)
        g1_p = _poly_compose_taylor(tg1, delta_zero, 4)
        tot = [x / BETA0 for x in _poly_mul(R_inv, g1_p, 4)]
        tf2 = _func_taylor_at(lambda x: f2_func(x, gE=gE), 0.0, 3)
        f2_p = _poly_compose_taylor(tf2, delta_zero[:4], 3)
        for k in range(1, 5): tot[k] += f2_p[k - 1]
        tf3 = _func_taylor_at(lambda x: f3_func(x, gE=gE), 0.0, 2)
        f3_p = _poly_compose_taylor(tf3, delta_zero[:3], 2)
        rf3 = _poly_mul(R_poly[:3], f3_p, 2)
        for k in range(2, 5): tot[k] += rf3[k - 2]
        tf4 = _func_taylor_at(lambda x: f4_func(x, gE=gE), 0.0, 1)
        f4_p = _poly_compose_taylor(tf4, delta_zero[:2], 1)
        R2 = _poly_mul(R_poly[:2], R_poly[:2], 1)
        r2f4 = _poly_mul(R2, f4_p, 1)
        for k in range(3, 5): tot[k] += r2f4[k - 3]
        # Notice tot[0] == 0 since g1(0)=0, tot[1] == 0 since g1'(0)=f2(0)=0!
        # So F(a_s(Q), l_L) = tot[2]*eps + tot[3]*eps^2 + tot[4]*eps^3!
        F0 = [0.0, tot[2], tot[3], tot[4]]
        # exp(F0) truncated to eps^3:
        expF0 = [1.0, 0.0, 0.0, 0.0]
        Fp = [1.0, 0.0, 0.0, 0.0]
        fact = 1.0
        for r in range(1, 4):
            Fp = _poly_mul(Fp, F0, 3)
            fact *= r
            for m in range(4):
                expF0[m] += Fp[m] / fact
        C_poly = _poly_mul(C_poly, expF0, 3)
    return C_poly

def hard_C(a_s, order_k, mu_R_ratio=1.0, mu_L_ratio=1.0, C_mode='tot', gE=GAMMA_E):
    """Evaluate hard factor C(a_s(mu_R); mu_R, mu_L) truncated to N^k LL order."""
    if C_mode == 'none':
        return 1.0
    coeffs = hard_C_coeffs_scaled(mu_R_ratio, mu_L_ratio, C_mode=C_mode, gE=gE)
    # Standard CTTW/Buonocore counting: NLL (k=1)->1, NNLL (k=2)->1+C1*a, N3LL (k=3)->+C2*a^2, N4LL (k=4)->+C3*a^3
    # Aglietti matched counting ('tot_p1'): NLL+LO->C1, NNLL+NLO->C2, N3LL/N4LL+NNLO->C3
    max_deg = min(3, order_k) if C_mode == 'tot_p1' else min(3, max(0, order_k - 1))
    val = 1.0
    for m in range(1, max_deg + 1):
        val = val + coeffs[m] * (a_s ** m)
    return val

# ==============================================================================
# 4. Laplace-Space Evaluators: Minimal Prescription, Borel, Interacting Saddle
# ==============================================================================
def laplace_mp(tau, a_s, order_k, diff=True, N_shift=0.0, p_shift=1, C_mode='tot',
               mu_R_ratio=1.0, mu_L_ratio=1.0, gE=GAMMA_E, use_Nbar=False, appA_typo=False,
               c=None, phi=0.75 * math.pi, u_max=80.0, n_pts=400):
    """
    Minimal Prescription Hankel contour integral (supports real OR complex a_s!):
      diff=False: C * (1/(2pi i)) int_C (dN/N) exp(N*tau + F(a_s, L_N))
      diff=True:  C * (1/(2pi i)) int_C  dN    exp(N*tau + F(a_s, L_N))
    Modified N-space log (2502.01570 Eq. 16 / 2603.06091 Eq. 44):
      L_{N; mu_L} = (1/p) * ln( (mu_L * N / Q)^p - N_shift )  [with optional e^{gamma_E} if use_Nbar=True]
    """
    if c is None:
        # Must lie strictly right of 0 and outside all branch points |n_fac * N| > |N_shift|^{1/p}
        min_re = 0.0
        if p_shift == 1:
            if N_shift > 0:
                min_re = N_shift / mu_L_ratio
            c = max(1.5, min_re + 1.0)
        else:
            rad = (abs(N_shift) ** (1.0 / p_shift)) / mu_L_ratio
            c = max(1.5, 1.6 * rad + 1.5)
    e_iphi = cmath.exp(1j * phi)
    edges = [0.0, 0.2, 1.0, 4.0, 15.0, u_max]
    n_seg = max(16, n_pts // (len(edges) - 1))
    xs, ws = np.polynomial.legendre.leggauss(n_seg)
    is_cplx_as = isinstance(a_s, complex) and abs(a_s.imag) > 1e-15
    e_miphi = cmath.exp(-1j * phi)
    tot = 0.0j if is_cplx_as else 0.0

    gE_eff = 0.0 if use_Nbar else gE
    n_fac = (math.exp(GAMMA_E) if use_Nbar else 1.0) * mu_L_ratio

    # Build all contour points across all 5 segments in ONE vectorized array (3-5x faster!)
    s_list, w_list = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        s_list.append(0.5 * (b - a) * xs + 0.5 * (b + a))
        w_list.append(0.5 * (b - a) * ws)
    s_all = np.concatenate(s_list)
    w_all = np.concatenate(w_list)
    t_all = s_all / tau
    Np = c + t_all * e_iphi
    if p_shift == 1:
        Lp = np.log(n_fac * Np - N_shift)
    else:
        # Analytic continuation keeping principal branch of ln(N) across entire Hankel contour (no arg(N^p) jump!)
        Lp = np.log(n_fac * Np) + (1.0 / p_shift) * np.log(1.0 - N_shift / ((n_fac * Np) ** p_shift))
    lamp = a_s * BETA0 * Lp
    gp = sudakov_g(lamp, a_s, order_k, mu_R_ratio, mu_L_ratio, gE=gE_eff, appA_typo=appA_typo)
    fp = (e_iphi / tau) * np.exp(Np * tau + gp) if diff else (e_iphi / tau) * (1.0 / Np) * np.exp(Np * tau + gp)
    if is_cplx_as:
        Nm = c + t_all * e_miphi
        if p_shift == 1:
            Lm = np.log(n_fac * Nm - N_shift)
        else:
            Lm = np.log(n_fac * Nm) + (1.0 / p_shift) * np.log(1.0 - N_shift / ((n_fac * Nm) ** p_shift))
        lamm = a_s * BETA0 * Lm
        gm = sudakov_g(lamm, a_s, order_k, mu_R_ratio, mu_L_ratio, gE=gE_eff, appA_typo=appA_typo)
        fm = (e_miphi / tau) * np.exp(Nm * tau + gm) if diff else (e_miphi / tau) * (1.0 / Nm) * np.exp(Nm * tau + gm)
        tot = np.sum(w_all * (fp - fm))
    else:
        tot = np.sum(w_all * np.imag(fp))

    val = (tot / (2j * math.pi)) if is_cplx_as else (tot / math.pi)
    Cf = hard_C(a_s, order_k, mu_R_ratio, mu_L_ratio, C_mode=C_mode, gE=gE_eff)
    return Cf * val

def laplace_borel_diff(tau, a_s, order_k, W=2.0, C_mode='tot', n_w=64, n_th=96):
    """
    Borel Prescription (2603.06091 Appendix B, Eq. 93):
      dR/dtau = C * (1/(2pi i)) oint (dxi/xi) (tau^{xi-1}/Gamma(xi)) int_0^W (dw/abar) exp(-w/abar) exp(F(-w/(2xi)))
    with abar = 2*a_s*BETA0 and circular contour xi = r*exp(i*theta), r = 1.3 + 2*(w/abar)*ln(exp(1/abar) - 1).
    """
    abar = 2.0 * a_s * BETA0
    # Wait: check 1/abar ~ 1/(2*0.03756*1.9167) = 6.945 -> ln(exp(1/abar)-1) ~ 6.944
    log_term = math.log(math.exp(1.0 / abar) - 1.0) if (1.0 / abar) < 500 else (1.0 / abar)
    # Gauss-Legendre in w on [0, W] (split [0, 0.2, 0.8, W] for sharp weight exp(-w/abar))
    w_edges = [0.0, 0.15, 0.6, W]
    xw, ww = np.polynomial.legendre.leggauss(max(16, n_w // (len(w_edges) - 1)))
    thetas = 2.0 * math.pi * np.arange(n_th) / n_th
    e_ith = np.exp(1j * thetas)

    total = 0.0
    for a, b in zip(w_edges[:-1], w_edges[1:]):
        ws_val = 0.5 * (b - a) * xw + 0.5 * (b + a)
        ws_wt = 0.5 * (b - a) * ww
        for w_val, wt in zip(ws_val, ws_wt):
            # By Cauchy's theorem, any circle |xi| = r > w strictly enclosing [-w, 0] gives the exact same value;
            # choosing r = 1.3 + 1.5*w avoids float64 overflow in 1/Gamma(-r) while staying well outside [-w, 0].
            r = 1.3 + 1.5 * w_val
            xi = r * e_ith
            lam = -w_val / (2.0 * xi)
            # (1/(2pi i)) oint (dxi/xi) f(xi) = (1/(2pi)) int_0^{2pi} dtheta f(r e^{i theta})
            pref = np.exp((xi - 1.0) * math.log(tau)) * sp_spec.rgamma(xi)
            g_val = sudakov_g(lam, a_s, order_k)
            integrand = pref * np.exp(g_val)
            contour_val = np.mean(integrand).real
            total += wt * (math.exp(-w_val / abar) / abar) * contour_val
    Cf = hard_C(a_s, order_k, C_mode=C_mode)
    return Cf * total

def interacting_saddle_cumulant(tau, a_s, order_k, C_mode='tot'):
    """
    Interacting saddle-point inversion of Aglietti, Ferrera, Ju (2506.18707 Eqs. 18-20; 2502.01570 Eq. 11):
      g_tau(N) = N*tau - ln(N) + F(a_s, ln N), solve g_tau'(N_*) = 0,
      Sigma(tau) ~ exp(g_tau(N_*)) / sqrt(2*pi * |g_tau''(N_*)|).
    """
    N_L = math.exp(1.0 / (2.0 * a_s * BETA0))
    def dF_dlnN(N):
        lam = a_s * BETA0 * math.log(N)
        t = _func_taylor_at(lambda l: sudakov_g(l, a_s, order_k), lam, 2)
        return a_s * BETA0 * t[1], (a_s * BETA0)**2 * (2.0 * t[2])
    def eq(lnN):
        N = math.exp(lnN)
        fp, _ = dF_dlnN(N)
        return N * tau - 1.0 + fp
    # Scan smoothly to bracket the physical saddle root (avoids N_L Landau pole sign flip at high orders)
    grid = np.linspace(0.01, math.log(0.70 * N_L), 80)
    fvals = [eq(x) for x in grid]
    idx = next((i for i in range(len(grid) - 1) if fvals[i] <= 0.0 and fvals[i + 1] >= 0.0), None)
    if idx is None:
        return float('nan')
    lnN_star = brentq(eq, grid[idx], grid[idx + 1], xtol=1e-12)
    N_star = math.exp(lnN_star)
    lam_star = a_s * BETA0 * lnN_star
    F_star = float(np.real(sudakov_g(lam_star, a_s, order_k)))
    fp, fpp = dF_dlnN(N_star)
    g_pp = (1.0 - fp + fpp) / (N_star**2)
    val = math.exp(N_star * tau - lnN_star + F_star) / math.sqrt(2.0 * math.pi * g_pp)
    return hard_C(a_s, order_k, C_mode=C_mode) * val

def interacting_saddle_diff(tau, a_s, order_k, C_mode='tot'):
    """Differential spectrum dSigma/dtau from interacting saddle-point (2506.18707)."""
    eps = tau * 1e-4
    return (interacting_saddle_cumulant(tau + eps, a_s, order_k, C_mode)
            - interacting_saddle_cumulant(tau - eps, a_s, order_k, C_mode)) / (2.0 * eps)

# ==============================================================================
# 5. Fast Exact Direct-Space Engine (Buonocore et al. 2603.06091 Eqs. 30-38)
# ==============================================================================
def _biv_mul(A, B, max_n, max_D):
    C = [[0.0] * (max_D + 1) for _ in range(max_n + 1)]
    for j1 in range(max_n + 1):
        for j2 in range(max_n + 1 - j1):
            for m1 in range(max_D + 1):
                av = A[j1][m1]
                if av == 0.0:
                    continue
                for m2 in range(max_D + 1 - m1):
                    bv = B[j2][m2]
                    if bv != 0.0:
                        C[j1 + j2][m1 + m2] = C[j1 + j2][m1 + m2] + av * bv
    return C

def _poly_log_general(q, deg):
    q0 = q[0]
    u = [0.0] + [q[i] / q0 for i in range(1, deg + 1)]
    res = [cmath.log(q0) if isinstance(q0, complex) else math.log(q0)] + [0.0] * deg
    up = [1.0] + [0.0] * deg
    for k in range(1, deg + 1):
        up = _poly_mul(up, u, deg)
        sgn = 1.0 if (k % 2 == 1) else -1.0
        for i in range(1, deg + 1):
            res[i] = res[i] + sgn * up[i] / k
    return res

def direct_space_coeffs(lam_tau, order_k, max_n=None, mu_R_ratio=1.0, mu_L_ratio=1.0, gE=GAMMA_E, appA_typo=False):
    """
    Fast 13-digit exact coefficients (d_list, d_prime, c_list, c_prime) for Buonocore et al.
    (2603.06091) Eqs. (35)-(38) at ANY real or complex lam_tau and ANY (mu_R, mu_L)!
    Evaluates all needed scaled components [g1_s, f2_s, f3_s, f4_s] in ONE vectorized pass!
    """
    if max_n is None:
        max_n = max(0, order_k - 1)
    max_D = 2 * max_n
    b0 = BETA0

    # Single vectorized Cauchy-FFT around lam_tau for all components [g1_s, f2_s, f3_s, f4_s] at once!
    # Tightened radius and node count eliminate (R/dist)^N aliasing completely.
    dist = min(abs(0.5 - lam_tau), abs(1.0 - lam_tau))
    R = min(0.02, 0.08 * dist)
    N_c = 16
    angles = np.exp(2j * np.pi * np.arange(N_c) / N_c)
    z_nodes = lam_tau + R * angles
    k_need = min(3, order_k)
    comps_nodes = sudakov_components_scaled(z_nodes, k_need, mu_R_ratio, mu_L_ratio, gE, appA_typo)
    is_cplx = isinstance(lam_tau, complex) and abs(lam_tau.imag) > 1e-15

    def _extract_taylor(arr, deg_m):
        res = []
        for m in range(deg_m + 1):
            cm = (np.mean(arr * (angles ** (-m))) / (R ** m)).item()
            res.append(cm if is_cplx else cm.real)
        return res

    c_g1 = _extract_taylor(comps_nodes[0], max_n + 2)
    g1_p = c_g1[1]
    c_f2 = _extract_taylor(comps_nodes[1], max_n + 1) if order_k >= 1 else [0.0] * (max_n + 2)
    c_f3 = _extract_taylor(comps_nodes[2], max_n) if (order_k >= 2 and max_n >= 1) else [0.0] * (max_n + 1)
    c_f4 = _extract_taylor(comps_nodes[3], max(0, max_n - 1)) if (order_k >= 3 and max_n >= 2) else [0.0] * (max_n + 1)

    H = [[0.0] * (max_D + 1) for _ in range(max_n + 1)]
    for j in range(1, max_n + 1):
        H[j][j + 1] = H[j][j + 1] + c_g1[j + 1] * (b0**j)
        if order_k >= 1:
            H[j][j] = H[j][j] + c_f2[j] * (b0**j)
        if order_k >= 2 and j >= 2:
            H[j][j - 1] = H[j][j - 1] + c_f3[j - 1] * (b0**(j - 1))
        if order_k >= 3 and j >= 3:
            H[j][j - 2] = H[j][j - 2] + c_f4[j - 2] * (b0**(j - 2))

    E = [[0.0] * (max_D + 1) for _ in range(max_n + 1)]
    E[0][0] = 1.0
    Hp = [[0.0] * (max_D + 1) for _ in range(max_n + 1)]
    Hp[0][0] = 1.0
    fact = 1.0
    for r in range(1, max_n + 1):
        Hp = _biv_mul(Hp, H, max_n, max_D)
        fact *= r
        for j in range(r, max_n + 1):
            for m in range(max_D + 1):
                E[j][m] = E[j][m] + Hp[j][m] / fact

    # Exact derivatives D^m [1/Gamma(1-z)]|_{z=g1_p} and D^m [-z/Gamma(1-z)]|_{z=g1_p}
    # Since 1/Gamma(1-z) is an ENTIRE function, Cauchy-FFT on circle R=0.25 with N=24 gives 14-digit accuracy!
    R_g = 0.25
    N_g = 24
    ang = np.exp(2j * np.pi * np.arange(N_g) / N_g)
    zn = g1_p + R_g * ang
    vals_cum = sp_spec.rgamma(1.0 - zn)
    vals_dif = (-zn) * vals_cum
    is_cplx = isinstance(lam_tau, complex) and abs(lam_tau.imag) > 1e-15
    deriv_cum, deriv_dif = [], []
    for m in range(max_D + 1):
        fac = math.factorial(m) / (R_g ** m)
        vc = (fac * np.mean(vals_cum * (ang ** (-m)))).item()
        vd = (fac * np.mean(vals_dif * (ang ** (-m)))).item()
        deriv_cum.append(vc if is_cplx else vc.real)
        deriv_dif.append(vd if is_cplx else vd.real)

    d_list = [sum(E[j][m] * deriv_cum[m] for m in range(max_D + 1)) for j in range(max_n + 1)]
    c_list = [sum(E[j][m] * deriv_dif[m] for m in range(max_D + 1)) for j in range(max_n + 1)]

    d_prime = _poly_log_general(d_list, max_n) if (is_cplx or d_list[0] > 0) else [float('nan')] * (max_n + 1)
    c_prime = _poly_log_general(c_list, max_n) if (is_cplx or c_list[0] > 0) else [float('nan')] * (max_n + 1)
    return d_list, d_prime, c_list, c_prime

# ==============================================================================
# 6. Modified Logarithms (Standard p=1,2 AND Dynamical mu_M of 2511.16723 App. B)
# ==============================================================================
def muM_bar_muL(v, mu_L_ratio=1.0, mu_M_ratio=0.4, p=2, q=2):
    """
    Dynamical resummation scale bar_mu_L(v)/Q from van Beekveld, Buonocore et al. (2511.16723 Eqs. 78, 127-130).
    Uses n=2 for r(v) and s=1 for m(v). Smoothly satisfies:
      r(0) = mu_L/Q, r(v_M) = v_M, m(v_M) = v_M, m(1) = 1, and C^1/C^2 continuity of ln(bar_mu_L(v)/v)!
    """
    vM = mu_M_ratio
    if v >= 1.0:
        return 1.0
    if v < vM:
        r0 = mu_L_ratio
        r1 = 0.5 * (1.0 + p) * (vM ** (-p)) * (p * vM - (2.0 + p) * mu_L_ratio)
        r2 = (vM ** (-1.0 - p)) * ((1.0 - p**2) * vM + p * (2.0 + p) * mu_L_ratio)
        r3 = -0.5 * p * (vM ** (-2.0 - p)) * ((1.0 - p) * vM + (1.0 + p) * mu_L_ratio)
        return r0 + r1 * (v**p) + r2 * (v**(p + 1)) + r3 * (v**(p + 2))
    else:
        vq = vM ** q
        denom = (1.0 - vM) * (2.0 * vM * (1.0 - vq) - q * (1.0 - vM) * (vM * vq + 1.0))
        denom0 = 2.0 * vM * (1.0 - vq) - q * (1.0 - vM) * (vM * vq + 1.0)
        m0 = vM * (-(vM + 1.0) * vq - q * (1.0 - vM) * (vq + 1.0) + vM + 1.0) / denom0
        m1 = -vM * (vM**(-q) + vM**(q + 2) - (q + 1)**2 * vM**2 + 2 * q * (q + 2) * vM - (q + 1)**2) / denom
        m2 = -(vM**(-q)) * (-2.0 * vM**(2*q + 2) + (vM + 1.0) * (q * (q + 1) * (1.0 - vM)**2 + 2.0 * vM) * vq - 2.0 * vM) / denom
        m3 = -(vM**(-q)) * (-((q**2 * (1.0 - vM)**2 + 2.0 * vM) * vq) + vM**(2*q + 1) + vM) / denom
        return m0 + m1 * (v**q) + m2 * (v**(q + 1)) + m3 * (v**(q + 2))

def direct_eval(tau, a_s, order_k, variant='D', mod_log=None, C_mode='tot',
                mu_R_ratio=1.0, mu_L_ratio=1.0, gE=GAMMA_E, use_Nbar_tau=False, appA_typo=False):
    """
    Evaluate direct-space cumulant (variants 'C','D','naive') or differential (variants 'A','B') at tau.
    mod_log options:
      None                        -> unmodified L = ln(mu_L / (Q*tau))
      ('p', p, tmax)              -> 2603.06091 Eq. (43): (1/p) ln((mu_L/(Q*tau))^p + 1 - 1/tmax^p) * Theta(tmax - Q*tau/mu_L)
      ('muM', mu_M_ratio, p, q)   -> 2511.16723 Eqs. (78-79): dynamical bar_mu_L(tau) with L = ln(bar_mu_L/(Q*tau)) * Theta(mu_M/Q - tau)
    """
    gE_eff = 0.0 if use_Nbar_tau else gE
    muL_eff = mu_L_ratio
    if mod_log is None:
        L = math.log(mu_L_ratio / tau) + (GAMMA_E if use_Nbar_tau else 0.0)
    elif mod_log[0] == 'p':
        p, tmax = mod_log[1], mod_log[2]
        if tau / mu_L_ratio >= tmax:
            L = 0.0
        else:
            arg = (mu_L_ratio / tau) ** p + 1.0 - (1.0 / tmax) ** p
            L = (1.0 / p) * math.log(max(1.0, arg)) + (GAMMA_E if use_Nbar_tau else 0.0)
    elif mod_log[0] == 'muM':
        mu_M_ratio = mod_log[1]
        p_m = mod_log[2] if len(mod_log) > 2 else 2
        q_m = mod_log[3] if len(mod_log) > 3 else 2
        muL_eff = muM_bar_muL(tau, mu_L_ratio, mu_M_ratio, p=p_m, q=q_m)
        if tau >= mu_M_ratio:
            L = 0.0
        else:
            L = math.log(muL_eff / tau)
    else:
        raise ValueError(f"Unknown mod_log: {mod_log}")

    lam = a_s * BETA0 * L
    g_val = sudakov_g(lam, a_s, order_k, mu_R_ratio, muL_eff, gE=gE_eff, appA_typo=appA_typo)
    Cf = hard_C(a_s, order_k, mu_R_ratio, muL_eff, C_mode=C_mode, gE=gE_eff)
    max_n = max(0, order_k - 1)

    if variant == 'naive':
        # Naive tau-space truncation of 2502.01570 Eq. (9): expands 1/Gamma(1-g1') perturbatively in a_s!
        # Since g1'(lam) = O(lam) = O(a_s L), strictly speaking 1/Gamma(1-g1') IS resummed at NLL in CTTW;
        # naive truncation drops 1/Gamma(1-g1') at NLL (replacing by 1) or keeps only Taylor expansion in g1' to degree k-1!
        c_g1 = _func_taylor_at(lambda l: sudakov_components_scaled(l, 0, mu_R_ratio, muL_eff, gE_eff, appA_typo)[0], lam, 2)
        g1_p = c_g1[1]
        # Taylor expansion of 1/Gamma(1-z) around z=0 truncated to z^{order_k-1}:
        # 1/Gamma(1-z) = 1 - gE*z + (gE^2/2 - pi^2/12)*z^2 + ...
        R_g = 0.25; N_g = 24
        ang = np.exp(2j * np.pi * np.arange(N_g) / N_g)
        vals0 = sp_spec.rgamma(1.0 - R_g * ang)
        poly_gam = 0.0
        for m in range(order_k):  # degree 0..order_k-1
            cm = (np.mean(vals0 * (ang ** (-m))) / (R_g ** m)).real
            poly_gam += cm * (g1_p ** m)
        return Cf * (cmath.exp(g_val) if isinstance(g_val, complex) else math.exp(g_val)) * poly_gam

    d_l, dp_l, c_l, cp_l = direct_space_coeffs(lam, order_k, max_n=max_n, mu_R_ratio=mu_R_ratio, mu_L_ratio=muL_eff, gE=gE_eff, appA_typo=appA_typo)
    exp_g = cmath.exp(g_val) if isinstance(g_val, complex) else math.exp(g_val)
    if variant == 'C':
        return Cf * exp_g * sum(d_l[i] * (a_s ** i) for i in range(max_n + 1))
    elif variant == 'D':
        ex = g_val + sum(dp_l[i] * (a_s ** i) for i in range(max_n + 1))
        return Cf * (cmath.exp(ex) if isinstance(ex, complex) else math.exp(ex))
    elif variant == 'A':
        return Cf * (1.0 / tau) * exp_g * sum(c_l[i] * (a_s ** i) for i in range(max_n + 1))
    elif variant == 'B':
        ex = g_val + sum(cp_l[i] * (a_s ** i) for i in range(max_n + 1))
        return Cf * (1.0 / tau) * (cmath.exp(ex) if isinstance(ex, complex) else math.exp(ex))
    else:
        raise ValueError(f"Unknown variant: {variant}")

def direct_diff(tau, a_s, order_k, variant='D', mod_log=None, C_mode='tot',
                mu_R_ratio=1.0, mu_L_ratio=1.0, gE=GAMMA_E, use_Nbar_tau=False, appA_typo=False, fd_rel=1e-4):
    """Differential direct-space spectrum (direct evaluation for A/B; centered FD of cumulant for C/D/naive)."""
    if variant in ('A', 'B'):
        return direct_eval(tau, a_s, order_k, variant, mod_log, C_mode, mu_R_ratio, mu_L_ratio, gE, use_Nbar_tau, appA_typo)
    eps = tau * fd_rel
    vp = direct_eval(tau + eps, a_s, order_k, variant, mod_log, C_mode, mu_R_ratio, mu_L_ratio, gE, use_Nbar_tau, appA_typo)
    vm = direct_eval(tau - eps, a_s, order_k, variant, mod_log, C_mode, mu_R_ratio, mu_L_ratio, gE, use_Nbar_tau, appA_typo)
    return (vp - vm) / (2.0 * eps)

# ==============================================================================
# 7. Exact Fixed-Order Expansion via Cauchy-FFT (for Consistent Matching!)
# ==============================================================================
def cauchy_fo_expansion(eval_fn, a_s, max_fo_order, R=0.004, N_fft=16):
    """Extract exact sum_{m=0}^{max_fo_order} c_m a_s^m of eval_fn(z_as) via Cauchy-FFT on |z_as|=R."""
    nodes = [R * cmath.exp(2j * math.pi * j / N_fft) for j in range(N_fft)]
    vals = [eval_fn(z) for z in nodes]
    total = 0.0
    coeffs = []
    for m in range(max_fo_order + 1):
        cm = (sum(vals[j] * (nodes[j] ** (-m)) for j in range(N_fft)) / N_fft).real
        coeffs.append(cm)
        total += cm * (a_s ** m)
    return total, coeffs

# ==============================================================================
# 8. Fixed-Order Thrust (Exact Analytic LO + Weinzierl 0904.1077 Table 0 NNLO)
# ==============================================================================
def dA_dtau_exact(tau):
    """Exact analytic LO (1/sigma_0) dsigma/dtau coefficient A'(tau) in alpha_s/(2pi)."""
    if tau <= 0.0 or tau >= 1.0 / 3.0:
        return 0.0
    T = 1.0 - tau
    return CF * (2.0 * (3.0 * T**2 - 3.0 * T + 2.0) / (T * tau) * math.log((2.0 * T - 1.0) / tau) - 3.0 * (3.0 * T - 2.0) * (2.0 - T) / tau)

class WeinzierlFixedOrder:
    """Fixed-order LO/NLO/NNLO thrust provider with exact mu_R running and Weinzierl MC error propagation."""
    def __init__(self, json_path=None):
        if json_path is None:
            json_path = Path(__file__).parent / "data" / "weinzierl_thrust.json"
        rows = json.load(open(json_path))
        self.tau = np.array([r['tau'] for r in rows])
        self.tA = np.array([r['tau_dA'] for r in rows])
        self.tB = np.array([r['tau_dB'] for r in rows])
        self.tC = np.array([r['tau_dC'] for r in rows])
        self.etB = np.array([r['err_tau_dB'] for r in rows])
        self.etC = np.array([r['err_tau_dC'] for r in rows])

        # Normalization to sigma_tot: bar_A = A, bar_B = B - A_tot*A, bar_C = C - A_tot*B - (B_tot - A_tot^2)*A
        self.tAbar = self.tA.copy()
        self.tBbar = self.tB - A_TOT_2PI * self.tA
        self.tCbar = self.tC - A_TOT_2PI * self.tB - (B_TOT_2PI - A_TOT_2PI**2) * self.tA
        # Propagate independent MC errors on B and C into bar_B and bar_C (A is exact / negligible MC error)
        self.etBbar = self.etB.copy()
        self.etCbar = np.sqrt(self.etC**2 + (A_TOT_2PI * self.etB)**2)

        self.spl_tB = CubicSpline(self.tau, self.tB)
        self.spl_tC = CubicSpline(self.tau, self.tC)
        self.spl_tBbar = CubicSpline(self.tau, self.tBbar)
        self.spl_tCbar = CubicSpline(self.tau, self.tCbar)
        self.spl_etB = CubicSpline(self.tau, self.etB)
        self.spl_etC = CubicSpline(self.tau, self.etC)
        self.spl_etCbar = CubicSpline(self.tau, self.etCbar)

    def diff(self, tau, order_fo, norm='tot', alpha_s_Q=0.118, mu_R_ratio=1.0):
        """
        Fixed-order differential distribution (1/sigma) dsigma/dtau at LO (1), NLO (2), NNLO (3)
        with exact renormalization-scale mu_R dependence!
        """
        a_R = run_as(mu_R_ratio, alpha_s_Q)
        x = a_R / 2.0  # alpha_s(mu_R) / (2*pi)
        lR = 2.0 * math.log(mu_R_ratio)  # ln(mu_R^2 / Q^2)
        A1_v = dA_dtau_exact(tau) if tau < 1.0 / 3.0 else 0.0
        B_v = float((self.spl_tBbar(tau) if norm == 'tot' else self.spl_tB(tau)) / tau)
        C_v = float((self.spl_tCbar(tau) if norm == 'tot' else self.spl_tC(tau)) / tau)

        # Since x(Q) = x_R * [1 + 2*BETA0*lR*x_R + (4*BETA0^2*lR^2 + 4*BETA1*lR)*x_R^2]
        # (dx/dln mu^2 = -2*BETA0*x^2 - 4*BETA1*x^3 for x = a_s/2):
        val = x * A1_v
        if order_fo >= 2:
            B_mu = B_v + 2.0 * BETA0 * lR * A1_v
            val += (x**2) * B_mu
        if order_fo >= 3:
            C_mu = C_v + 4.0 * BETA0 * lR * B_v + (4.0 * BETA0**2 * lR**2 + 4.0 * BETA1 * lR) * A1_v
            val += (x**3) * C_mu
        return val

    def diff_mc_err(self, tau, order_fo, norm='tot', alpha_s_Q=0.118, mu_R_ratio=1.0):
        """1-sigma Weinzierl Monte Carlo uncertainty on (1/sigma) dsigma_FO/dtau."""
        a_R = run_as(mu_R_ratio, alpha_s_Q)
        x = a_R / 2.0
        lR = 2.0 * math.log(mu_R_ratio)
        eB = max(0.0, float(self.spl_etB(tau)) / tau)
        eC = max(0.0, float((self.spl_etCbar(tau) if norm == 'tot' else self.spl_etC(tau)) / tau))
        var = 0.0
        if order_fo == 2:
            var = (x**2 * eB)**2
        elif order_fo >= 3:
            # B error enters both x^2*B and x^3*(4*BETA0*lR*B) (and -A_tot*B in Cbar already included conservatively)
            var = ((x**2 + 4.0 * BETA0 * lR * x**3) * eB)**2 + (x**3 * eC)**2
        return math.sqrt(var)

    def cumulant(self, tau, order_fo, norm='tot', alpha_s_Q=0.118, mu_R_ratio=1.0):
        """Cumulative FO distribution R_FO(tau) obtained by integrating diff from tau to 0.445."""
        pts = [p for p in [1.0 / 3.0, 0.42265] if tau < p < 0.445]
        tail, _ = integrate.quad(lambda t: self.diff(t, order_fo, norm, alpha_s_Q, mu_R_ratio),
                                 tau, 0.445, points=pts, epsrel=1e-7)
        if norm == 'tot':
            return 1.0 - tail
        else:
            a_R = run_as(mu_R_ratio, alpha_s_Q)
            lR = 2.0 * math.log(mu_R_ratio)
            r_tot = 1.0
            if order_fo >= 1: r_tot += a_R * R_TOT_1
            if order_fo >= 2: r_tot += (a_R**2) * (R_TOT_2 + BETA0 * lR * R_TOT_1)
            if order_fo >= 3: r_tot += (a_R**3) * (R_TOT_3 + 2.0 * BETA0 * lR * R_TOT_2 + (BETA0**2 * lR**2 + BETA1 * lR) * R_TOT_1)
            return r_tot - tail

# ==============================================================================
# 9. Theta-Function Approximation Test (2603.06091 Section 6, Eqs. 52-55)
# ==============================================================================
def ll_full_vs_trunc_diff(taus, alpha_s=0.118, tauL_mult=1.0, n_t=400, x_max=300.0):
    """
    Compute 2603.06091 Sec. 6 exact LL full exponential dR^{LL,full}/dtau (Eq. 52),
    saddle-point approximation (Eq. 56), and theta-function truncated dR^{LL,trunc}/dtau (Eq. 54).
    Uses exact saddle-line deformation Re N = N_* (valid because R_tilde(N; tau_L) is entire!)
    with Euler-accelerated half-period quadrature (converged to 6-7 significant digits!).
    """
    a_s = alpha_s / math.pi
    tau_L = tauL_mult * math.exp(-1.0 / (2.0 * a_s * BETA0))
    u_max_t = math.log(1.0 / tau_L)
    xs_t, ws_t = np.polynomial.legendre.leggauss(n_t)
    s_nodes = 0.5 * (xs_t + 1.0)
    s_wts = 0.5 * ws_t
    u_nodes = u_max_t * (1.0 - s_nodes**2)
    u_wts = 2.0 * u_max_t * s_nodes * s_wts
    t_nodes = np.exp(-u_nodes)
    lam_nodes = a_s * BETA0 * u_nodes
    R_prime = -(2.0 * A1 / BETA0) * (np.log(np.maximum(1e-15, 1.0 - 2.0 * lam_nodes)) - np.log(1.0 - lam_nodes))
    w_Rp = u_wts * R_prime

    def R_tilde_derivs(N_val):
        e = np.exp(-N_val * t_nodes)
        return -np.sum(w_Rp * (e - 1.0)), np.sum(w_Rp * t_nodes * e), -np.sum(w_Rp * (t_nodes**2) * e)

    gx, gw = np.polynomial.legendre.leggauss(16)
    full_vals, sp_vals, trunc_vals = [], [], []
    for tau in taus:
        N_star = brentq(lambda N: R_tilde_derivs(N)[1] - tau, -40.0, 600.0, xtol=1e-11)
        R0, _, R2 = R_tilde_derivs(N_star)
        sp_vals.append(float(math.exp(N_star * tau - R0) / math.sqrt(2.0 * math.pi * (-R2))))

        period = 2.0 * math.pi / tau
        M = max(12, int(x_max / period))
        half_p = 0.5 * period
        vals_hp = []
        for m in range(2 * M):
            ax, bx = m * half_p, (m + 1) * half_p
            x_seg = 0.5 * (bx - ax) * gx + 0.5 * (bx + ax)
            w_seg = 0.5 * (bx - ax) * gw
            N_seg = N_star + 1j * x_seg
            Rt = -np.sum(w_Rp[None, :] * (np.exp(-N_seg[:, None] * t_nodes[None, :]) - 1.0), axis=1)
            v_seg = (math.exp(N_star * tau) / math.pi) * np.sum(w_seg * np.real(np.exp(1j * x_seg * tau - Rt)))
            vals_hp.append(float(v_seg))
        # Euler acceleration of alternating half-period tail (last 10 half-periods)
        s_main = sum(vals_hp[:-10])
        tail = vals_hp[-10:]
        cur = [sum(tail[:i + 1]) for i in range(len(tail))]
        for _ in range(len(cur) - 1):
            cur = [0.5 * (cur[i] + cur[i + 1]) for i in range(len(cur) - 1)]
        full_vals.append(float(s_main + cur[0]))
        trunc_vals.append(float(laplace_mp(tau, a_s, 0, diff=True, C_mode='none')))
    return full_vals, sp_vals, trunc_vals

# ==============================================================================
# 10. High-Precision (35-digit mpmath) RGE Verification of f_1..f_5
# ==============================================================================
def verify_f1_to_f5_rge():
    """
    Verify f_1..f_5 against the exact CTTW RGE second-derivative identity:
      d^2 F / dL^2 = -2 [ 2*A(a_s(2X)) - A(a_s(X)) ] - BETA0*a_s * d/dX [ B(a_s(X)) ],
      where X = lam + BETA0*a_s*GAMMA_E and a_s(X) solves exact 5-loop RGE!
    Tests BOTH corrected f_5 (appA_typo=False) and printed 2502.01570 Eq. (25) (appA_typo=True).
    """
    mp.mp.dps = 40
    cf, ca, nf = mp.mpf(4) / 3, mp.mpf(3), mp.mpf(5)
    pi = mp.pi
    gE = mp.euler
    z3, z5 = mp.zeta(3), mp.zeta(5)

    b0 = (11 * ca - 2 * nf) / 12
    b1 = (17 * ca**2 - 5 * ca * nf - 3 * cf * nf) / 24
    b2 = (mp.mpf(2857)/54*ca**3 - (mp.mpf(1415)/54*ca**2 + mp.mpf(205)/18*ca*cf - cf**2)*nf + (mp.mpf(79)/54*ca + mp.mpf(11)/9*cf)*nf**2) / 64
    b3 = (mp.mpf(1093)/186624*nf**3 + nf**2*(809*z3/2592 + mp.mpf(50065)/41472) + nf*(-1627*z3/1728 - mp.mpf(1078361)/41472) + 891*z3/64 + mp.mpf(149753)/1536)
    b4 = mp.mpf(BETA4)
    A = [mp.mpf(A1), mp.mpf(A2), mp.mpf(A3), mp.mpf(A4), mp.mpf(A5)]
    B = [mp.mpf(B1), mp.mpf(B2), mp.mpf(B3), mp.mpf(B4)]

    # Exact 5-loop running coupling a(X) satisfying da/dX = (1/eps) * a^2 * (1 + r1*a + r2*a^2 + r3*a^3 + r4*a^4),
    # with r_k = b_k / b0 and a(0) = eps (since X = b0 * eps * ln(Q^2/mu^2), so da/d(ln Q^2/mu^2) = +b0*a^2*(1 + sum r_k a^k)).
    r1, r2, r3, r4 = b1 / b0, b2 / b0, b3 / b0, b4 / b0
    k0 = r1**2 - r2
    k1 = -r1**3 + 2 * r1 * r2 - r3
    k2 = r1**4 - 3 * r1**2 * r2 + 2 * r1 * r3 + r2**2 - r4

    def F_antideriv(a):
        return -1 / a - r1 * mp.log(a) + k0 * a + k1 * a**2 / 2 + k2 * a**3 / 3

    def solve_a(X, eps_z):
        target = F_antideriv(eps_z) + X / eps_z
        a = eps_z / (1 - X)
        for _ in range(10):
            fa = F_antideriv(a) - target
            fpa = 1 / (a**2 * (1 + r1 * a + r2 * a**2 + r3 * a**3 + r4 * a**4))
            a = a - fa / fpa
        return a

    # Exact CTTW RGE second-derivative identity at lam0 = 0.21:
    #   d^2 F / dL^2 = -2 * [2*A(a(2X)) - A(a(X))] - b0*eps * d/dX [B(a(X))],  X = lam0 + b0*eps*gE
    lam0 = mp.mpf('0.21')
    def rhs_exact(eps_z):
        X = lam0 + b0 * eps_z * gE
        aX = solve_a(X, eps_z)
        a2X = solve_a(2 * X, eps_z)
        daX_dX = (aX**2 / eps_z) * (1 + r1 * aX + r2 * aX**2 + r3 * aX**3 + r4 * aX**4)
        A_aX = sum(A[k] * aX**(k + 1) for k in range(5))
        A_a2X = sum(A[k] * a2X**(k + 1) for k in range(5))
        dB_da = sum((k + 1) * B[k] * aX**k for k in range(4))
        return -2 * (2 * A_a2X - A_aX) - b0 * eps_z * dB_da * daX_dX

    # Extract coefficients of eps^1..eps^5 of rhs_exact(eps) via 24-pt 40-digit Cauchy-FFT on |eps| = 1e-4
    R_e = mp.mpf('1e-4')
    N_e = 24
    nodes = [R_e * mp.exp(2j * pi * j / N_e) for j in range(N_e)]
    vals = [rhs_exact(z) for z in nodes]
    rhs_coeffs = {}
    for m in range(1, 6):
        cm = sum(vals[j] * (nodes[j]**(-m)) for j in range(N_e)) / N_e
        rhs_coeffs[m] = cm.real

    # Compare with b0^2 * d^2/dlam^2 [g1/b0, f2, f3, f4, f5] at lam0 = 0.21!
    # Wait: d^2 F / dL^2 = (b0*eps)^2 * d^2/dlam^2 [ g1/(b0*eps) + f2 + eps*f3 + eps^2*f4 + eps^3*f5 ]
    #                   = eps * b0*g1'' + eps^2 * b0^2*f2'' + eps^3 * b0^2*f3'' + eps^4 * b0^2*f4'' + eps^5 * b0^2*f5''
    def mp_wrap(fn_np, appA_typo=False):
        # Compute f''(lam0) at 40 digits using mpmath versions? Even better: compute f'' in float64? No, use exact mpmath for f1..f5!
        pass

    # Build 40-digit mpmath evaluators for g1, f2, f3, f4, f5 cleanly by reusing exact formulas with mp.log!
    def eval_fn_mp(idx, lam, appA_typo=False):
        lbar = 1 - lam; ltil = 1 - 2*lam; ln_b = mp.log(lbar); ln_t = mp.log(ltil)
        if idx == 1:
            return -(A[0]/b0)*(ltil*ln_t - 2*lbar*ln_b)
        if idx == 2:
            return (A[1]/b0**2*(ln_t - 2*ln_b) + 2*gE*A[0]/b0*(ln_t - ln_b)
                    + A[0]*b1/b0**3*(ln_b**2 - mp.mpf('0.5')*ln_t**2 - (ln_t - 2*ln_b)) + B[0]/b0*ln_b)
        if idx == 3:
            return (-A[2]*lam**2/(b0**2*lbar*ltil)
                    + b1*A[1]/(b0**3*lbar*ltil)*(3*lam**2 + lbar*ln_t - 2*ltil*ln_b)
                    - 2*gE*A[1]*lam/(b0*lbar*ltil)
                    + gE**2*A[0]*lam*(2*lam - 3)/(lbar*ltil)
                    - 2*b1*gE*A[0]/(b0**2*lbar*ltil)*(ltil*ln_b - lbar*ln_t - lam)
                    - b1**2*A[0]/b0**4*(lam**2/(lbar*ltil) - ln_b/lbar*(2*lam + ln_b) + mp.mpf('0.5')*ln_t**2/ltil + 2*lam/ltil*ln_t)
                    - b2*A[0]/(b0**3*lbar*ltil)*(lam**2 + lbar*ltil*(ln_t - 2*ln_b))
                    - B[1]*lam/(b0*lbar) + B[0]*b1/(b0**2*lbar)*(lam + ln_b) - gE*B[0]*lam/lbar)
        if idx == 4:
            d2 = lbar**2 * ltil**2
            return (-A[3]*lam**2*(2*lam**2 - 6*lam + 3)/(3*b0**2*d2)
                    + b1*A[2]/(6*b0**3*d2)*(15*lam**2 + 10*(lam - 3)*lam**3 + 3*lbar**2*ln_t - 6*ltil**2*ln_b)
                    + gE*A[2]*lam*(3*lam - 2)/(b0*d2)
                    + gE**2*A[1]*lam*(4*lam**3 - 12*lam**2 + 15*lam - 6)/d2
                    + b1*gE*A[1]/(b0**2*d2)*(lam*(2 - 3*lam) + 2*lbar**2*ln_t - 2*ltil**2*ln_b)
                    + 2*b2*A[1]*lam**3*(4*lam - 3)/(3*b0**3*d2)
                    - b1**2*A[1]/(6*b0**4*d2)*(lam**2*(22*lam**2 - 30*lam + 9) + 3*lbar**2*ln_t**2 + 3*lbar**2*ln_t - 6*ltil**2*ln_b*(ln_b + 1))
                    + b1*gE**2*A[0]/(b0*d2)*(2*lbar**2*ln_t - ltil**2*ln_b)
                    + b0*gE**3*A[0]*lam*(12*lam**3 - 36*lam**2 + 39*lam - 14)/(3*d2)
                    - b1**2*gE*A[0]/(b0**3*d2)*((4*lam - 3)*lam**2 - ltil**2*ln_b**2 + lbar**2*ln_t**2)
                    - b1**3*A[0]/(6*b0**5*d2)*(4*(3 - 4*lam)*lam**3 + 2*ltil**2*ln_b*(ln_b**2 - 3*lam**2) + 12*lbar**2*lam**2*ln_t - lbar**2*ln_t**3)
                    + b2*gE*A[0]*lam**2*(4*lam - 3)/(b0**2*d2)
                    + b1*b2*A[0]/(6*b0**4*d2)*(lam**2*(2*lam*(3 - 7*lam) + 3) + 3*(8*lam**2 - 4*lam + 1)*lbar**2*ln_t - 6*ltil**2*(-2*lbar*lam + 1)*ln_b)
                    - b3*A[0]/(6*b0**3*d2)*((2*(lam - 3)*lam + 3)*lam**2 - 6*(2*lam**2 - 3*lam + 1)**2*ln_b + 3*(2*lam**2 - 3*lam + 1)**2*ln_t)
                    - B[2]*(2 - lam)*lam/(2*b0*lbar**2) - gE*B[1]*(2 - lam)*lam/lbar**2
                    - b1*B[1]*(lam**2 - 2*lam - 2*ln_b)/(2*b0**2*lbar**2) - b0*gE**2*B[0]*(2 - lam)*lam/(2*lbar**2)
                    + b1*gE*B[0]*ln_b/(b0*lbar**2) - b2*B[0]*lam**2/(2*b0**2*lbar**2) + b1**2*B[0]*(lam - ln_b)*(lam + ln_b)/(2*b0**3*lbar**2))
        if idx == 5:
            d3 = lbar**3 * ltil**3
            P1 = 4*lam**4 - 18*lam**3 + 33*lam**2 - 24*lam + 6
            P2 = 12*lam**3 - 36*lam**2 + 32*lam - 9
            P3 = -24*lam**5 + 108*lam**4 - 198*lam**3 + 193*lam**2 - 99*lam + 21
            P4 = 28*lam**4 - 84*lam**3 + 105*lam**2 - 63*lam + 15
            P5 = 7*lam**2 - 9*lam + 3
            P6 = lam**2 - 3*lam + 3
            gE3_t = (-12*gE**3*b0**6*lam*P3) if appA_typo else (-12*gE**3*b0**6*P3)
            return (
                -A[4]*lam**2/(6*b0**2*d3)*P1
                - A[3]/(18*b0**3*d3)*(12*lam*P5*b0**2*gE - b1*(6*lbar**3*ln_t - 12*ltil**3*ln_b + 7*lam**2*P1))
                + A[2]/(18*b0**4*d3)*(
                    -9*b1**2*lbar**3*ln_t**2 + 18*b1**2*ltil**3*ln_b**2
                    + 6*(6*gE*b0**2 - b1)*b1*lbar**3*ln_t - 12*(3*gE*b0**2 - b1)*b1*ltil**3*ln_b
                    + lam*(lam*(9*b0*b2*lam*(4*lam**3 - 18*lam**2 + 19*lam - 6)
                                + b1**2*(-52*lam**4 + 234*lam**3 - 303*lam**2 + 150*lam - 24))
                           + 12*gE*b1*b0**2*P5 - 18*gE**2*b0**4*(3*P5 - 2*lam*P1)))
                + A[1]/(18*b0**5*d3)*(
                    lam*(-12*gE*(b0*b2 - b1**2)*b0**2*lam*(18*lam**2 - 25*lam + 9)
                         + lam*(3*b0**2*b3*lam*(20*lam**3 - 54*lam**2 + 45*lam - 12)
                                + b1**3*(100*lam**4 - 342*lam**3 + 339*lam**2 - 114*lam + 6)
                                - 2*b0*b2*b1*(80*lam**4 - 252*lam**3 + 237*lam**2 - 75*lam + 3))
                         + gE3_t)
                    + 6*b1**3*lbar**3*ln_t**3 - 12*b1**3*ltil**3*ln_b**3
                    - 36*gE*b0**2*b1**2*(lbar**3*ln_t**2 - ltil**3*ln_b**2)
                    + 6*b1*(12*gE**2*b0**4 - (b1**2 - b0*b2)*(6*lam - 1))*lbar**3*ln_t
                    - 12*b1*(3*gE**2*b0**4 - (b1**2 - b0*b2)*(3*lam - 1))*ltil**3*ln_b)
                + 2*A[0]/d3*(
                    b1**4/(24*b0**6)*(-56*lam**6 + 108*lam**5 - 66*lam**4 + 12*lam**3
                                      - 8*(4*lam - 3)*lbar**3*lam**2*ln_t + 4*(2*lam - 3)*ltil**3*lam**2*ln_b
                                      + 12*lbar**3*lam*ln_t**2 - 12*ltil**3*lam*ln_b**2
                                      - lbar**3*ln_t**4 + 2*lbar**3*ln_t**3 + 2*ltil**3*ln_b**4 - 4*ltil**3*ln_b**3)
                    + gE*b1**3/(6*b0**4)*(2*lbar**3*ln_t**3 - 3*lbar**3*ln_t**2 - 12*lam*lbar**3*ln_t
                                          - 2*ltil**3*ln_b**3 + 3*ltil**3*ln_b**2 + 6*lam*ltil**3*ln_b + lam**2*P2)
                    + b1**2*gE**2/(2*b0**2)*(4*lam**4 - 6*lam**2 + 3*lam - 2*lbar**3*ln_t**2 + 2*lbar**3*ln_t + ltil**3*ln_b**2 - ltil**3*ln_b)
                    - b1**2*b2/(36*b0**5)*(-164*lam**6 + 306*lam**5 - 165*lam**4 + 12*lam**3 + 6*lam**2
                                           + 18*lbar**3*lam*ln_t**2 - 18*ltil**3*lam*ln_b**2
                                           + 12*ln_b*(3*lam*lbar**2 - 1)*ltil**3
                                           + (144*lam**6 - 576*lam**5 + 900*lam**4 - 690*lam**3 + 270*lam**2 - 54*lam + 6)*ln_t)
                    + b1*gE**3/6*(-lam*P3 + 8*lbar**3*ln_t - 2*ltil**3*ln_b)
                    - gE*b1*b2*lam/(3*b0**3)*(-6*lbar**3*ln_t + 3*ltil**3*ln_b + lam*P2)
                    + b1*b3/(18*b0**4)*(-28*lam**6 + 72*lam**5 - 51*lam**4 + 6*lam**3 + 3*lam**2
                                        - 3*(2*lam*(lam*(8*lam - 9) + 3) - 1)*lbar**3*ln_t
                                        + 3*(lam*(lam*(4*lam - 9) + 6) - 2)*ltil**3*ln_b)
                    + b0**2*gE**4/12*lam*(2*lam - 3)*P4 + gE*lam**2*b3/(6*b0**2)*P2
                    + b2**2/(36*b0**4)*(-20*lam**6 - 18*lam**5 + 69*lam**4 - 42*lam**3 + 6*lam**2 - 12*d3*ln_b + 6*d3*ln_t)
                    - b4/(36*b0**3)*(lam**2*P1 - 12*d3*ln_b + 6*d3*ln_t)
                    - gE**2*b2/(2*b0)*lam*(4*lam**3 - 6*lam + 3))
                - B[3]*lam/(3*b0*lbar**3)*P6
                + B[2]/(3*b0**2*lbar**3)*((lam*P6 + 3*ln_b)*b1 - 3*lam*P6*b0**2*gE)
                - B[1]/(3*b0**3*lbar**3)*(3*lam*P6*gE**2*b0**4 - 6*ln_b*b1*gE*b0**2 - (lam - 3)*lam**2*b2*b0 + ((lam - 3)*lam**2 + 3*ln_b**2)*b1**2)
                - B[0]/(6*b0**4*lbar**3)*(2*lam*P6*gE**3*b0**6 + 3*(lam*P6 - 2*ln_b)*b1*gE**2*b0**4 + 6*lam*b2*gE*b0**3
                                          + ((3 - 2*lam)*lam**2*b3 - 6*(-ln_b**2 + ln_b + lam)*b1**2*gE)*b0**2
                                          + 2*lam*(lam*(2*lam - 3) - 3*ln_b)*b1*b2*b0
                                          + (-2*ln_b**3 + 3*ln_b**2 + 6*lam*ln_b + (3 - 2*lam)*lam**2)*b1**3)
            )

    results = {}
    for idx, label, typo in [(1, 'g1', False), (2, 'f2', False), (3, 'f3', False),
                             (4, 'f4', False), (5, 'f5_fixed', False), (5, 'f5_printed_Eq25', True)]:
        f0 = float(eval_fn_mp(idx, mp.mpf(0), typo))
        d2 = mp.diff(lambda l: eval_fn_mp(idx, l, typo), lam0, 2)
        lhs = (b0 * d2) if idx == 1 else (b0**2 * d2)
        rhs = rhs_coeffs[idx]
        rel = float(abs(lhs - rhs) / abs(rhs))
        results[label] = {'f_at_0': f0, 'lhs': float(lhs), 'rhs': float(rhs), 'rel_err': rel}
    return results

if __name__ == '__main__':
    print("=== QUICK SELF-TEST OF thrust_resummation.py ===")
    rge = verify_f1_to_f5_rge()
    for k, v in rge.items():
        print(f"  RGE {k:16s}: f(0)={v['f_at_0']:+.1e}, rel_err={v['rel_err']:.3e}")
    # Check exact RG invariance under mu_R and mu_L at tau=0.10, N3LL/N4LL
    a_Q = 0.118 / math.pi
    for k in [1, 2, 3, 4]:
        v_Q = laplace_mp(0.10, a_Q, k, diff=True, mu_R_ratio=1.0, mu_L_ratio=1.0)
        a_2Q = run_as(2.0, 0.118)
        v_2R = laplace_mp(0.10, a_2Q, k, diff=True, mu_R_ratio=2.0, mu_L_ratio=1.0)
        v_2L = laplace_mp(0.10, a_Q, k, diff=True, mu_R_ratio=1.0, mu_L_ratio=2.0)
        print(f"  RG test N^{k}LL (tau=0.10): Q={v_Q:.5f}, muR=2Q={v_2R:.5f} ({(v_2R/v_Q-1)*100:+.2f}%), muL=2Q={v_2L:.5f} ({(v_2L/v_Q-1)*100:+.2f}%)")
    # Check Borel vs MP at NLL, tau=0.06, 0.10, 0.15
    for t in [0.06, 0.10, 0.15]:
        v_mp = laplace_mp(t, a_Q, 1, diff=True)
        v_bo = laplace_borel_diff(t, a_Q, 1)
        print(f"  Borel vs MP (NLL, tau={t:.2f}): MP={v_mp:.6f}, Borel={v_bo:.6f}, diff={(v_bo/v_mp-1)*100:+.4f}%")
    # Check fast direct_space vs mpmath at tau=0.10, N4LL
    d_fast = direct_diff(0.10, a_Q, 4, variant='D')
    print(f"  Fast Direct D (N4LL, tau=0.10): {d_fast:.8f}")
    # Check theta-approx at tau=0.06, 0.10, 0.15
    f_ll, sp_ll, tr_ll = ll_full_vs_trunc_diff([0.06, 0.10, 0.15])
    for t, vf, vs, vt in zip([0.06, 0.10, 0.15], f_ll, sp_ll, tr_ll):
        print(f"  Theta-approx LL (tau={t:.2f}): full={vf:.5f}, SP={vs:.5f}, trunc={vt:.5f}, full/trunc={vf/vt:.4f}")

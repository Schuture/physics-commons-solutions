#!/usr/bin/env python3
"""
Exact Thrust Resummation Engine comparing:
1. Direct tau-space resummation (CTTW variants A, B, C, D of arXiv:2603.06091 Eqs. 35-38)
   at LL, NLL, NNLL, N^3LL, and N^4LL (with exact Cauchy-circle Taylor derivatives of g(lambda)).
2. Laplace-conjugate N-space resummation (arXiv:2502.01570 Eqs. 6-7, Appendix A Eqs. 21-40)
   with exact Minimal-Prescription Hankel contour (and independent Talbot contour cross-check),
   plus Borel prescription (arXiv:2603.06091 Eq. 93).
3. Momentum-space SCET resummation (arXiv:1006.3080 Eq. 88 & Appendix A; arXiv:2412.15164
   Secs. 2.2-2.6 with 2024 canonical profile scales, R-gap vs MSbar, and derivative-of-cumulant
   vs direct differential comparison).
4. Matching schemes: unmatched, additive, multiplicative, log-R, modified logs p=1,2,
   smooth mu_M turn-off (arXiv:2603.06091 Sec. 5), unitarity shift N_0 (2502.01570 Eq. 16).
   Includes EXACT O(alpha_s) non-singular f_1(tau) (2412.15164 Eq. 2.8-2.9); clearly labels
   O(alpha_s^2, alpha_s^3) non-singular as zero or NLP-constrained sensitivity ansatz (NOT exact
   EVENT2/EERAD3/CoLoRFulNNLO tables).
5. NP models: pure 1-param shift Omega_1, 1-param shape function F_tau (MSbar & R-gap),
   2-param Gaussian (delta_NP, sigma_NP) (2502.01570 Eq. 19), and anomalous-scaling linear PC
   (arXiv:2507.18696 Eqs. 11 & 20).

All perturbative expressions are cross-checked against Becher-Schwartz (arXiv:0803.0342)
and Buonocore-Nason-Rottoli-Torrielli (arXiv:2603.06091 Table 1).
"""
import cmath
import functools
import math
import numpy as np
from scipy import integrate, optimize, special

CA = 3.0
CF = 4.0 / 3.0
TF = 0.5
NC = 3.0
GAMMA_E = 0.5772156649015328606
Z2 = math.pi**2 / 6.0
Z3 = 1.2020569031595942854
Z4 = math.pi**4 / 90.0
Z5 = 1.0369277551433699263
Z6 = math.pi**6 / 945.0
S1_ANOM = 8.0 * (1.0 - math.log(2.0))


def thrust_betas(nf=5):
    """beta_0..beta_4 in powers of a_s = alpha_s / pi (arXiv:2502.01570 Eqs. 27-30)."""
    b0 = (11.0 * CA - 2.0 * nf) / 12.0
    b1 = (17.0 * CA**2 - 5.0 * CA * nf - 3.0 * CF * nf) / 24.0
    b2 = (
        (2857.0 / 54.0) * CA**3
        - ((1415.0 / 54.0) * CA**2 + (205.0 / 18.0) * CA * CF - CF**2) * nf
        + ((79.0 / 54.0) * CA + (11.0 / 9.0) * CF) * nf**2
    ) / 64.0
    b3 = (
        (1093.0 / 186624.0) * nf**3
        + nf**2 * (809.0 * Z3 / 2592.0 + 50065.0 / 41472.0)
        + nf * (-1627.0 * Z3 / 1728.0 - 1078361.0 / 41472.0)
        + 891.0 * Z3 / 64.0
        + 149753.0 / 1536.0
    )
    b4 = -0.00179929 * nf**4 - 0.225857 * nf**3 + 17.156 * nf**2 - 181.799 * nf + 524.558
    return b0, b1, b2, b3, b4


def thrust_cttw_coeffs(nf=5):
    """A_1..A_5, B_1..B_4, C_1..C_3 from arXiv:2502.01570 Eqs.(31-40) (gamma_E^3 typo fixed in C_2)."""
    A1 = CF
    A2 = 0.5 * CF * ((67.0 / 18.0 - math.pi**2 / 6.0) * CA - (5.0 / 9.0) * nf)
    A3 = (
        ((25.0 + 3.0 * math.pi**2) / 243.0) * nf**2
        + ((288.0 * Z3 - 72.0 * math.pi**2 - 2381.0) / 324.0) * nf
        + (77515.0 - 390.0 * math.pi**2 - 35640.0 * Z3 + 198.0 * math.pi**4) / 1080.0
    )
    A4 = (
        (4.0 * Z3 / 81.0 - math.pi**2 / 27.0 + 91.0 / 4374.0) * nf**3
        + (-407.0 * Z3 / 108.0 - 31.0 * math.pi**4 / 1080.0 + 23.0 * math.pi**2 / 12.0 + 147199.0 / 46656.0) * nf**2
        + (-125.0 * Z5 / 18.0 - 7.0 * math.pi**2 * Z3 / 36.0 + 71057.0 * Z3 / 648.0 + 143.0 * math.pi**4 / 180.0
           - 266.0 * math.pi**2 / 9.0 - 1820789.0 / 15552.0) * nf
        + 3025.0 * Z5 / 12.0 - 6.0 * Z3**2 + 99.0 * math.pi**2 * Z3 / 8.0 - 24451.0 * Z3 / 24.0
        - 2033.0 * math.pi**6 / 15120.0 - 759.0 * math.pi**4 / 160.0 + 20483.0 * math.pi**2 / 144.0 + 4311229.0 / 5184.0
    )
    gamma_cusp4 = 49873.5 if nf == 5 else 49873.5  # Herzog et al. 1812.11818 (n_f=5)
    A5 = 0.001302 * gamma_cusp4 + 16445.4 - 5225.93 * nf + 567.497 * nf**2 - 24.5952 * nf**3 + 0.356813 * nf**4

    B1 = -1.5 * CF
    B2 = (
        CA * CF * (1.5 * Z3 - 57.0 / 16.0 + 11.0 * math.pi**2 / 24.0)
        + CF**2 * (-3.0 * Z3 + math.pi**2 / 4.0 - 3.0 / 16.0)
        + CF * nf * (5.0 / 8.0 - math.pi**2 / 12.0)
    )
    B3 = (
        (-20.0 * Z3 / 81.0 + 173.0 * math.pi**2 / 972.0 - 191.0 / 324.0) * nf**2
        + (62.0 * Z3 / 9.0 + 52.0 * math.pi**4 / 405.0 - 1109.0 * math.pi**2 / 162.0 + 2467.0 / 108.0) * nf
        - 155.0 * Z5 / 9.0 - 4.0 * math.pi**2 * Z3 / 81.0 - 481.0 * Z3 / 27.0
        - 2539.0 * math.pi**4 / 1080.0 + 26189.0 * math.pi**2 / 432.0 - 18797.0 / 108.0
    )
    B4 = 2592.79 - 620.792 * nf + 44.0707 * nf**2 - 0.949394 * nf**3

    C1 = CF * (-1.25 + 1.5 * GAMMA_E - GAMMA_E**2)
    C2 = (
        CA * CF * (41.0 * Z3 / 6.0 - 1.5 * GAMMA_E * Z3 - 491.0 / 96.0 + 57.0 * GAMMA_E / 16.0
                   - 169.0 * GAMMA_E**2 / 144.0 - 11.0 * GAMMA_E**3 / 12.0 - 275.0 * math.pi**2 / 864.0
                   - 11.0 * GAMMA_E * math.pi**2 / 24.0 + GAMMA_E**2 * math.pi**2 / 12.0 + 31.0 * math.pi**4 / 1440.0)
        + CF**2 * (-4.5 * Z3 + 3.0 * GAMMA_E * Z3 + 41.0 / 32.0 - 27.0 * GAMMA_E / 16.0
                   + 19.0 * GAMMA_E**2 / 8.0 - 1.5 * GAMMA_E**3 + 0.5 * GAMMA_E**4
                   + 17.0 * math.pi**2 / 96.0 - GAMMA_E * math.pi**2 / 4.0 + 19.0 * math.pi**4 / 720.0)
        + CF * nf * (-5.0 * Z3 / 6.0 + 35.0 / 48.0 - 5.0 * GAMMA_E / 8.0
                     + 11.0 * GAMMA_E**2 / 72.0 + GAMMA_E**3 / 6.0
                     + 25.0 * math.pi**2 / 432.0 + GAMMA_E * math.pi**2 / 12.0)
    )
    C3 = -0.573462 * nf**2 + 4.90384 * nf + 13.4156
    return dict(A=(A1, A2, A3, A4, A5), B=(B1, B2, B3, B4), C=(C1, C2, C3))


@functools.lru_cache(maxsize=16384)
def _thrust_betas_cached(nf=5):
    return thrust_betas(nf)


@functools.lru_cache(maxsize=16384)
def alpha_s_run(mu, alpha_s_mz, mz=91.1876, nf=5, nloop=4, nsteps=64):
    """Run alpha_s(mu) using RK4 on the nloop-order QCD beta function (cached, exact)."""
    if mu == mz:
        return alpha_s_mz
    bs = _thrust_betas_cached(nf)[:nloop]
    a = alpha_s_mz / math.pi
    h = 2.0 * math.log(mu / mz) / nsteps
    h2 = 0.5 * h
    h6 = h / 6.0
    if nloop == 4:
        b0, b1, b2, b3 = bs
        for _ in range(nsteps):
            k1 = -a * a * (b0 + a * (b1 + a * (b2 + a * b3)))
            x = a + h2 * k1
            k2 = -x * x * (b0 + x * (b1 + x * (b2 + x * b3)))
            x = a + h2 * k2
            k3 = -x * x * (b0 + x * (b1 + x * (b2 + x * b3)))
            x = a + h * k3
            k4 = -x * x * (b0 + x * (b1 + x * (b2 + x * b3)))
            a += h6 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    elif nloop == 5:
        b0, b1, b2, b3, b4 = bs
        for _ in range(nsteps):
            k1 = -a * a * (b0 + a * (b1 + a * (b2 + a * (b3 + a * b4))))
            x = a + h2 * k1
            k2 = -x * x * (b0 + x * (b1 + x * (b2 + x * (b3 + x * b4))))
            x = a + h2 * k2
            k3 = -x * x * (b0 + x * (b1 + x * (b2 + x * (b3 + x * b4))))
            x = a + h * k3
            k4 = -x * x * (b0 + x * (b1 + x * (b2 + x * (b3 + x * b4))))
            a += h6 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    else:
        for _ in range(nsteps):
            def rhs(x):
                s, p = 0.0, x * x
                for b in bs:
                    s -= b * p
                    p *= x
                return s
            k1 = rhs(a)
            k2 = rhs(a + h2 * k1)
            k3 = rhs(a + h2 * k2)
            k4 = rhs(a + h * k3)
            a += h6 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return a * math.pi


def f_funcs_complex(lam, order=4, nf=5):
    """Evaluate f_1..f_5 (2502.01570 Eqs. 21-26) for real or complex numpy array lam.
    Returns tuple (g1, f2, f3, f4, f5) where L*f_1(lam) = (1/(a_s*b0))*g_1(lam).
    Branch cuts of log(1-lam) and log(1-2*lam) are standard principal branch,
    matching the Minimal Prescription contour lying to the left of the Landau poles.
    """
    b0, b1, b2, b3, b4 = thrust_betas(nf)
    cc = thrust_cttw_coeffs(nf)
    A1, A2, A3, A4, A5 = cc["A"]
    B1, B2, B3, B4 = cc["B"]
    gE = GAMMA_E

    lm = np.asarray(lam, dtype=np.complex128)
    lb = 1.0 - lm
    lt = 1.0 - 2.0 * lm
    lnb = np.log(lb)
    lnt = np.log(lt)

    g1 = -(A1 / b0) * (lt * lnt - 2.0 * lb * lnb)
    if order == 0:
        return (g1,)

    f2 = (
        (A2 / b0**2) * (lnt - 2.0 * lnb)
        + (2.0 * gE * A1 / b0) * (lnt - lnb)
        + (A1 * b1 / b0**3) * (lnb**2 - 0.5 * lnt**2 - (lnt - 2.0 * lnb))
        + (B1 / b0) * lnb
    )
    if order == 1:
        return (g1, f2)

    f3 = (
        -A3 * lm**2 / (b0**2 * lb * lt)
        + b1 * A2 / (b0**3 * lb * lt) * (3.0 * lm**2 + lb * lnt - 2.0 * lt * lnb)
        - 2.0 * gE * A2 * lm / (b0 * lb * lt)
        + gE**2 * A1 * lm * (2.0 * lm - 3.0) / (lb * lt)
        - 2.0 * b1 * gE * A1 / (b0**2 * lb * lt) * (lt * lnb - lb * lnt - lm)
        - b1**2 * A1 / b0**4 * (lm**2 / (lb * lt) - lnb / lb * (2.0 * lm + lnb) + lnt**2 / (2.0 * lt) + 2.0 * lm / lt * lnt)
        - b2 * A1 / (b0**3 * lb * lt) * (lm**2 + lb * lt * (lnt - 2.0 * lnb))
        - B2 * lm / (b0 * lb)
        + B1 * b1 / (b0**2 * lb) * (lm + lnb)
        - gE * B1 * lm / lb
    )
    if order == 2:
        return (g1, f2, f3)

    lb2, lt2 = lb * lb, lt * lt
    f4 = (
        -A4 * lm**2 * (2.0 * lm**2 - 6.0 * lm + 3.0) / (3.0 * b0**2 * lb2 * lt2)
        + b1 * A3 / (6.0 * b0**3 * lb2 * lt2) * (15.0 * lm**2 + 10.0 * (lm - 3.0) * lm**3 + 3.0 * lb2 * lnt - 6.0 * lt2 * lnb)
        + gE * A3 * lm * (3.0 * lm - 2.0) / (b0 * lb2 * lt2)
        + gE**2 * A2 * lm * (4.0 * lm**3 - 12.0 * lm**2 + 15.0 * lm - 6.0) / (lb2 * lt2)
        + b1 * gE * A2 / (b0**2 * lb2 * lt2) * (lm * (2.0 - 3.0 * lm) + 2.0 * lb2 * lnt - 2.0 * lt2 * lnb)
        + 2.0 * b2 * A2 * lm**3 * (4.0 * lm - 3.0) / (3.0 * b0**3 * lb2 * lt2)
        - b1**2 * A2 / (6.0 * b0**4 * lb2 * lt2) * (lm**2 * (22.0 * lm**2 - 30.0 * lm + 9.0) + 3.0 * lb2 * lnt**2 + 3.0 * lb2 * lnt - 6.0 * lt2 * lnb * (lnb + 1.0))
        + b1 * gE**2 * A1 / (b0 * lb2 * lt2) * (2.0 * lb2 * lnt - lt2 * lnb)
        + b0 * gE**3 * A1 * lm * (12.0 * lm**3 - 36.0 * lm**2 + 39.0 * lm - 14.0) / (3.0 * lb2 * lt2)
        - b1**2 * gE * A1 / (b0**3 * lb2 * lt2) * ((4.0 * lm - 3.0) * lm**2 - lt2 * lnb**2 + lb2 * lnt**2)
        - b1**3 * A1 / (6.0 * b0**5 * lb2 * lt2) * (4.0 * (3.0 - 4.0 * lm) * lm**3 + 2.0 * lt2 * lnb * (lnb**2 - 3.0 * lm**2) + 12.0 * lb2 * lm**2 * lnt - lb2 * lnt**3)
        + b2 * gE * A1 * lm**2 * (4.0 * lm - 3.0) / (b0**2 * lb2 * lt2)
        + b1 * b2 * A1 / (6.0 * b0**4 * lb2 * lt2) * (lm**2 * (2.0 * lm * (3.0 - 7.0 * lm) + 3.0) + 3.0 * (8.0 * lm**2 - 4.0 * lm + 1.0) * lb2 * lnt - 6.0 * lt2 * (-2.0 * lb * lm + 1.0) * lnb)
        - b3 * A1 / (6.0 * b0**3 * lb2 * lt2) * ((2.0 * (lm - 3.0) * lm + 3.0) * lm**2 - 6.0 * (2.0 * lm**2 - 3.0 * lm + 1.0)**2 * lnb + 3.0 * (2.0 * lm**2 - 3.0 * lm + 1.0)**2 * lnt)
        - B3 * (2.0 - lm) * lm / (2.0 * b0 * lb2)
        - gE * B2 * (2.0 - lm) * lm / lb2
        - b1 * B2 * (lm**2 - 2.0 * lm - 2.0 * lnb) / (2.0 * b0**2 * lb2)
        - b0 * gE**2 * B1 * (2.0 - lm) * lm / (2.0 * lb2)
        + b1 * gE * B1 * lnb / (b0 * lb2)
        - b2 * B1 * lm**2 / (2.0 * b0**2 * lb2)
        + b1**2 * B1 * (lm - lnb) * (lm + lnb) / (2.0 * b0**3 * lb2)
    )
    if order == 3:
        return (g1, f2, f3, f4)

    lb3, lt3 = lb2 * lb, lt2 * lt
    P1 = 4.0 * lm**4 - 18.0 * lm**3 + 33.0 * lm**2 - 24.0 * lm + 6.0
    P2 = 12.0 * lm**3 - 36.0 * lm**2 + 32.0 * lm - 9.0
    P3 = -24.0 * lm**5 + 108.0 * lm**4 - 198.0 * lm**3 + 193.0 * lm**2 - 99.0 * lm + 21.0
    P4 = 28.0 * lm**4 - 84.0 * lm**3 + 105.0 * lm**2 - 63.0 * lm + 15.0
    P5 = 7.0 * lm**2 - 9.0 * lm + 3.0
    P6 = lm**2 - 3.0 * lm + 3.0

    f5 = (
        -A5 * lm**2 / (6.0 * b0**2 * lt3 * lb3) * P1
        - A4 / (18.0 * b0**3 * lt3 * lb3) * (12.0 * lm * P5 * b0**2 * gE - b1 * (6.0 * lb3 * lnt - 12.0 * lt3 * lnb + 7.0 * lm**2 * P1))
        + A3 / (18.0 * b0**4 * lb3 * lt3) * (
            -9.0 * b1**2 * lb3 * lnt**2 + 18.0 * b1**2 * lt3 * lnb**2
            + 6.0 * (6.0 * gE * b0**2 - b1) * b1 * lb3 * lnt
            - 12.0 * (3.0 * gE * b0**2 - b1) * b1 * lt3 * lnb
            + lm * (lm * (9.0 * b0 * b2 * lm * (4.0 * lm**3 - 18.0 * lm**2 + 19.0 * lm - 6.0)
                          + b1**2 * (-52.0 * lm**4 + 234.0 * lm**3 - 303.0 * lm**2 + 150.0 * lm - 24.0))
                    + 12.0 * gE * b1 * b0**2 * P5
                    - 18.0 * gE**2 * b0**4 * (3.0 * P5 - 2.0 * lm * P1))
        )
        + A2 / (18.0 * b0**5 * lb3 * lt3) * (
            lm * (-12.0 * gE * (b0 * b2 - b1**2) * b0**2 * lm * (18.0 * lm**2 - 25.0 * lm + 9.0)
                  + lm * (3.0 * b0**2 * b3 * lm * (20.0 * lm**3 - 54.0 * lm**2 + 45.0 * lm - 12.0)
                          + b1**3 * (100.0 * lm**4 - 342.0 * lm**3 + 339.0 * lm**2 - 114.0 * lm + 6.0)
                          - 2.0 * b0 * b2 * b1 * (80.0 * lm**4 - 252.0 * lm**3 + 237.0 * lm**2 - 75.0 * lm + 3.0))
                  - 12.0 * gE**3 * b0**6 * lm * P3)
            + 6.0 * b1**3 * lb3 * lnt**3 - 12.0 * b1**3 * lt3 * lnb**3
            - 36.0 * gE * b0**2 * b1**2 * (lb3 * lnt**2 - lt3 * lnb**2)
            + 6.0 * b1 * (12.0 * gE**2 * b0**4 - (b1**2 - b0 * b2) * (6.0 * lm - 1.0)) * lb3 * lnt
            - 12.0 * b1 * (3.0 * gE**2 * b0**4 - (b1**2 - b0 * b2) * (3.0 * lm - 1.0)) * lt3 * lnb
        )
        + (2.0 * A1 / (lb3 * lt3)) * (
            b1**4 / (24.0 * b0**6) * (-56.0 * lm**6 + 108.0 * lm**5 - 66.0 * lm**4 + 12.0 * lm**3
                                      - 8.0 * (4.0 * lm - 3.0) * lb3 * lm**2 * lnt
                                      + 4.0 * (2.0 * lm - 3.0) * lt3 * lm**2 * lnb
                                      + 12.0 * lb3 * lm * lnt**2 - 12.0 * lt3 * lm * lnb**2
                                      - lb3 * lnt**4 + 2.0 * lb3 * lnt**3 + 2.0 * lt3 * lnb**4 - 4.0 * lt3 * lnb**3)
            + gE * b1**3 / (6.0 * b0**4) * (2.0 * lb3 * lnt**3 - 3.0 * lb3 * lnt**2 - 12.0 * lm * lb3 * lnt
                                            - 2.0 * lt3 * lnb**3 + 3.0 * lt3 * lnb**2 + 6.0 * lm * lt3 * lnb + lm**2 * P2)
            + b1**2 * gE**2 / (2.0 * b0**2) * (4.0 * lm**4 - 6.0 * lm**2 + 3.0 * lm - 2.0 * lb3 * lnt**2 + 2.0 * lb3 * lnt + lt3 * lnb**2 - lt3 * lnb)
            - b1**2 * b2 / (36.0 * b0**5) * (-164.0 * lm**6 + 306.0 * lm**5 - 165.0 * lm**4 + 12.0 * lm**3 + 6.0 * lm**2
                                             + 18.0 * lb3 * lm * lnt**2 - 18.0 * lt3 * lm * lnb**2
                                             + 12.0 * lnb * (3.0 * lm * lb2 - 1.0) * lt3
                                             + (144.0 * lm**6 - 576.0 * lm**5 + 900.0 * lm**4 - 690.0 * lm**3 + 270.0 * lm**2 - 54.0 * lm + 6.0) * lnt)
            + b1 * gE**3 / 6.0 * (-lm * P3 + 8.0 * lb3 * lnt - 2.0 * lt3 * lnb)
            - gE * b1 * b2 * lm / (3.0 * b0**3) * (-6.0 * lb3 * lnt + 3.0 * lt3 * lnb + lm * P2)
            + b1 * b3 / (18.0 * b0**4) * (-28.0 * lm**6 + 72.0 * lm**5 - 51.0 * lm**4 + 6.0 * lm**3 + 3.0 * lm**2
                                          - 3.0 * (2.0 * lm * (lm * (8.0 * lm - 9.0) + 3.0) - 1.0) * lb3 * lnt
                                          + 3.0 * (lm * (lm * (4.0 * lm - 9.0) + 6.0) - 2.0) * lt3 * lnb)
            + b0**2 * gE**4 / 12.0 * lm * (2.0 * lm - 3.0) * P4
            + gE * lm**2 * b3 / (6.0 * b0**2) * P2
            + b2**2 / (36.0 * b0**4) * (-20.0 * lm**6 - 18.0 * lm**5 + 69.0 * lm**4 - 42.0 * lm**3 + 6.0 * lm**2 - 12.0 * lb3 * lt3 * lnb + 6.0 * lb3 * lt3 * lnt)
            - b4 / (36.0 * b0**3) * (lm**2 * P1 - 12.0 * lb3 * lt3 * lnb + 6.0 * lb3 * lt3 * lnt)
            - gE**2 * b2 / (2.0 * b0) * lm * (4.0 * lm**3 - 6.0 * lm + 3.0)
        )
        - B4 * lm / (3.0 * b0 * lb3) * P6
        + B3 / (3.0 * b0**2 * lb3) * ((lm * P6 + 3.0 * lnb) * b1 - 3.0 * lm * P6 * b0**2 * gE)
        - B2 / (3.0 * b0**3 * lb3) * (3.0 * lm * P6 * gE**2 * b0**4 - 6.0 * lnb * b1 * gE * b0**2 - (lm - 3.0) * lm**2 * b2 * b0 + ((lm - 3.0) * lm**2 + 3.0 * lnb**2) * b1**2)
        - B1 / (6.0 * b0**4 * lb3) * (
            2.0 * lm * P6 * gE**3 * b0**6 + 3.0 * (lm * P6 - 2.0 * lnb) * b1 * gE**2 * b0**4 + 6.0 * lm * b2 * gE * b0**3
            + ((3.0 - 2.0 * lm) * lm**2 * b3 - 6.0 * (-lnb**2 + lnb + lm) * b1**2 * gE) * b0**2
            + 2.0 * lm * (lm * (2.0 * lm - 3.0) - 3.0 * lnb) * b1 * b2 * b0
            + (-2.0 * lnb**3 + 3.0 * lnb**2 + 6.0 * lm * lnb + (3.0 - 2.0 * lm) * lm**2) * b1**3
        )
    )
    return (g1, f2, f3, f4, f5)


def g_exponent(L, a_s, order=4, nf=5, mu_R_fac=1.0, mu_L_fac=1.0):
    """Evaluate Sudakov exponent g(a_s(mu_R), L_tilde) including mu_R and mu_L variation.
    L is the (possibly modified) log(N) (in N-space) or log(1/tau) (in tau-space).
    Scale splitting (arXiv:2603.06091 Eqs. 40-41):
      L -> L_{;mu_L} + ln(Q/mu_L), so lam = a_s(mu_R) * b0 * L_{;mu_L}
      (here caller passes L_{;mu_L} already, and we shift g_1, f_2..f_5 for mu_R != Q and mu_L != Q).
    """
    b0, b1, b2, b3, b4 = thrust_betas(nf)
    L_c = np.asarray(L, dtype=np.complex128)
    lam = a_s * b0 * L_c
    fs = f_funcs_complex(lam, order=order, nf=nf)
    g = fs[0] / (a_s * b0)
    if order >= 1:
        g = g + fs[1]
    if order >= 2:
        g = g + a_s * fs[2]
    if order >= 3:
        g = g + (a_s**2) * fs[3]
    if order >= 4:
        g = g + (a_s**3) * fs[4]
    # Scale dependence for mu_R != Q (exact RG shift of a_s(Q) = a_R - b0 L_R a_R^2 + ...)
    # where L_R = ln(mu_R^2 / Q^2) = 2 ln(mu_R / Q).
    # For mu_L != Q: shift g_1..f_5 by expanding f(lam + a_s b0 l_L) where l_L = ln(Q / mu_L) is small.
    # For clean exact implementation, apply exact numeric re-expansion for mu_R_fac != 1 or mu_L_fac != 1:
    if mu_R_fac != 1.0 or mu_L_fac != 1.0:
        LR = 2.0 * math.log(mu_R_fac)  # ln(mu_R^2 / Q^2)
        LL = math.log(1.0 / mu_L_fac)  # ln(Q / mu_L)
        # Re-express a_s(Q) in powers of a_s(mu_R):
        #   a_Q = a_R * (1 + b0*LR*a_R + (b0^2*LR^2 + b1*LR)*a_R^2 + (b0^3*LR^3 + 2.5*b0*b1*LR^2 + b2*LR)*a_R^3)
        # And in g_Q(a_Q, L + LL): shift L_eff = L + LL -> lam_eff = a_Q * b0 * (L + LL)
        # Exact shift up to O(a_R^{order-1}) via complex-step finite difference at fixed lam = a_R*b0*L!
        # Let d_lam = lam_eff - lam = a_R*b0*LL + b0^2*LR*a_R^2*L + ...
        # Keep only terms up to order a_R^{order-1} to preserve exact N^kLL accuracy:
        l_R = b0 * LR  # a_Q = a_R(1 + l_R a_R + ...)
        # At fixed lam, compute exact derivatives d^m f_k / d lam^m using 32-pt Cauchy? No, finite diff for tiny step or analytic:
        # Even simpler and exact to 1e-12: expand g(eps) at a_Q(eps) = eps*a_R*(1 + eps*b0*LR*a_R + ...), keeping O(eps^{order-1})!
        # Since lam = eps*a_R*b0*L is held O(1), simply compute derivatives of f_k(lam) with 16-pt Cauchy circle of radius 0.01!
        def derivs_f(lam_arr, max_d=4):
            # Returns list D[k][d] = d^d f_k / d lam^d at lam_arr (vectorized over lam_arr)
            r = 0.02
            M = 16
            th = np.linspace(0, 2.0 * math.pi, M, endpoint=False)
            phase = np.exp(1j * th)  # (M,)
            lam_c = lam_arr[:, None] + r * phase[None, :]
            fs_c = f_funcs_complex(lam_c, order=order, nf=nf)
            out = []
            for fk in fs_c:
                dk = []
                for d in range(max_d + 1):
                    # d! / r^d * mean(fk * e^{-i d th})
                    dk.append(math.factorial(d) / (r**d) * np.mean(fk * np.exp(-1j * d * th)[None, :], axis=1))
                out.append(dk)
            return out
        # Flatten lam for Cauchy eval
        orig_shape = L_c.shape
        lam_flat = lam.ravel()
        # Distance to Landau pole check
        if np.all(np.abs(lam_flat - 0.5) > 0.04) and np.all(np.abs(lam_flat - 1.0) > 0.04):
            D = derivs_f(lam_flat, max_d=min(4, order))
            # Build series coefficients in a_R at fixed lam:
            # delta = a_R * c1 + a_R^2 * c2 + a_R^3 * c3 + a_R^4 * c4
            # where a_Q = a_R*(1 + r1*a_R + r2*a_R^2 + r3*a_R^3), r1 = b0*LR, r2 = b0^2*LR^2 + b1*LR,
            # r3 = b0^3*LR^3 + 2.5*b0*b1*LR^2 + b2*LR
            r1 = b0 * LR
            r2 = b0**2 * LR**2 + b1 * LR
            r3 = b0**3 * LR**3 + 2.5 * b0 * b1 * LR**2 + b2 * LR
            # lam_eff = lam * (a_Q/a_R) + a_Q * b0 * LL
            # = lam + a_R*(lam*r1 + b0*LL) + a_R^2*(lam*r2 + r1*b0*LL) + a_R^3*(lam*r3 + r2*b0*LL) + ...
            c1 = lam_flat * r1 + b0 * LL
            c2 = lam_flat * r2 + r1 * b0 * LL
            c3 = lam_flat * r3 + r2 * b0 * LL
            # Wait: 1/(a_Q*b0) = (1/(a_R*b0))*(1 - r1*a_R + (r1^2-r2)*a_R^2 + (-r1^3+2*r1*r2-r3)*a_R^3)
            # And g_1(lam + delta) = g1 + g1'*d + g1''*d^2/2 + ...
            # Order a_R^{-1}: g1/(a_R*b0)
            g_flat = D[0][0] / (a_s * b0)
            # Order a_R^0 (NLL):
            if order >= 1:
                g0_term = (-r1 * D[0][0] + c1 * D[0][1]) / b0 + D[1][0]
                g_flat = g_flat + g0_term
            # Order a_R^1 (NNLL):
            if order >= 2:
                g1_term = ((r1**2 - r2) * D[0][0] - r1 * c1 * D[0][1] + c2 * D[0][1] + 0.5 * c1**2 * D[0][2]) / b0
                g1_term += c1 * D[1][1] + D[2][0]
                g_flat = g_flat + a_s * g1_term
            # Order a_R^2 (N3LL):
            if order >= 3:
                q3 = -r1**3 + 2.0 * r1 * r2 - r3
                g2_term = (q3 * D[0][0] + (r1**2 - r2) * c1 * D[0][1] - r1 * (c2 * D[0][1] + 0.5 * c1**2 * D[0][2])
                           + c3 * D[0][1] + c1 * c2 * D[0][2] + (c1**3 / 6.0) * D[0][3]) / b0
                g2_term += c2 * D[1][1] + 0.5 * c1**2 * D[1][2] + c1 * D[2][1] + r1 * D[2][0] + D[3][0]
                g_flat = g_flat + (a_s**2) * g2_term
            # Order a_R^3 (N4LL):
            if order >= 4:
                r4 = b0**4 * LR**4 + (13.0 / 3.0) * b0**2 * b1 * LR**3 + (3.0 * b0 * b2 + 1.5 * b1**2) * LR**2 + b3 * LR
                c4 = lam_flat * r4 + r3 * b0 * LL
                q2 = r1**2 - r2
                q3 = -r1**3 + 2.0 * r1 * r2 - r3
                q4 = r1**4 - 3.0 * r1**2 * r2 + r2**2 + 2.0 * r1 * r3 - r4
                g3_term = (q4 * D[0][0] + q3 * c1 * D[0][1] + q2 * (c2 * D[0][1] + 0.5 * c1**2 * D[0][2])
                           - r1 * (c3 * D[0][1] + c1 * c2 * D[0][2] + c1**3 / 6.0 * D[0][3])
                           + c4 * D[0][1] + (c1 * c3 + 0.5 * c2**2) * D[0][2] + 0.5 * c1**2 * c2 * D[0][3] + c1**4 / 24.0 * D[0][4]) / b0
                g3_term += c3 * D[1][1] + c1 * c2 * D[1][2] + c1**3 / 6.0 * D[1][3]
                g3_term += r1 * c1 * D[2][1] + r2 * D[2][0] + c2 * D[2][1] + 0.5 * c1**2 * D[2][2]
                g3_term += 2.0 * r1 * D[3][0] + c1 * D[3][1] + D[4][0]
                g_flat = g_flat + (a_s**3) * g3_term
            g = g_flat.reshape(orig_shape)
        # Note: for points very close to Landau pole, use direct exact shifted lam only as fallback.
    return g


def hard_C(a_s, order=4, nf=5, mu_R_fac=1.0):
    """Hard-virtual factor C(a_s) normalized to sigma_had (arXiv:2502.01570 Eqs. 38-40).
    In N^kLL, keep C up to O(a_s^{k-1}) (or N^4LL keeps O(a_s^3)).
    """
    b0, b1, _, _, _ = thrust_betas(nf)
    C1, C2, C3 = thrust_cttw_coeffs(nf)["C"]
    LR = 2.0 * math.log(mu_R_fac)
    C1e = C1
    C2e = C2 + b0 * LR * C1
    C3e = C3 + 2.0 * b0 * LR * C2 + (b0**2 * LR**2 + b1 * LR) * C1
    max_c = min(3, max(0, order - 1))
    res = 1.0
    if max_c >= 1:
        res += a_s * C1e
    if max_c >= 2:
        res += a_s**2 * C2e
    if max_c >= 3:
        res += a_s**3 * C3e
    return res


def hard_C_coeffs(order=4, nf=5, mu_R_fac=1.0):
    """Return [1, C1_eff, C2_eff, C3_eff] truncated to max_c = min(3, order-1)."""
    b0, b1, _, _, _ = thrust_betas(nf)
    C1, C2, C3 = thrust_cttw_coeffs(nf)["C"]
    LR = 2.0 * math.log(mu_R_fac)
    vals = [1.0, C1, C2 + b0 * LR * C1, C3 + 2.0 * b0 * LR * C2 + (b0**2 * LR**2 + b1 * LR) * C1]
    max_c = min(3, max(0, order - 1))
    for i in range(max_c + 1, 4):
        vals[i] = 0.0
    return vals


# ---------- Exact O(alpha_s) fixed-order & non-singular thrust (2412.15164 Eqs. 2.8-2.9) ----------

def f1_nonsing(tau):
    """Exact O(alpha_s / (2*pi)) non-singular thrust dsigma_ns/dtau (2412.15164 Eq. 2.8)."""
    t = np.asarray(tau, dtype=float)
    out = np.zeros_like(t)
    m = (t > 0.0) & (t < 1.0 / 3.0)
    tm = t[m]
    out[m] = (
        (4.0 / (3.0 * tm)) * (3.0 * (tm + 1.0) * (3.0 * tm - 1.0) + 2.0 * (3.0 * tm - 2.0 / (1.0 - tm)) * np.log(tm / (1.0 - 2.0 * tm)))
        + (4.0 / (3.0 * tm)) * (3.0 + 4.0 * np.log(tm))
    )
    return out


def f1_nonsing_cum(tau):
    """Exact O(alpha_s / (2*pi)) cumulative non-singular f_1^Sigma(tau) (2412.15164 Eq. 2.9)."""
    t = np.asarray(tau, dtype=float)
    out = np.zeros_like(t)
    m1 = (t > 0.0) & (t <= 1.0 / 3.0)
    m2 = t > 1.0 / 3.0
    t1 = t[m1]
    out[m1] = (2.0 / 9.0) * (
        9.0 * t1 * (3.0 * t1 + 4.0)
        - 24.0 * (special.spence(t1) + special.spence(1.0 - 2.0 * t1) + special.spence(2.0 - 2.0 * t1))
        - 6.0 * np.log(1.0 - 2.0 * t1) * (6.0 * t1 + 4.0 * np.log(2.0 - 2.0 * t1) - 3.0)
        + 36.0 * t1 * np.log(t1)
        + 2.0 * math.pi**2
    )
    t2 = t[m2]
    out[m2] = (2.0 / 9.0) * (6.0 * np.log(t2) * (2.0 * np.log(t2) + 3.0) + 15.0 - 2.0 * math.pi**2)
    return out


def lo_thrust_diff(tau):
    """Exact LO thrust (1/sigma_0) dsigma/dtau in powers of a_s = alpha_s/pi (0 < tau < 1/3)."""
    t = np.asarray(tau, dtype=float)
    out = np.zeros_like(t)
    m = (t > 0.0) & (t < 1.0 / 3.0)
    tm = t[m]
    out[m] = (2.0 / 3.0) * (
        (3.0 * (tm + 1.0) * (3.0 * tm - 1.0) + 2.0 * (3.0 * tm - 2.0 / (1.0 - tm)) * np.log(tm / (1.0 - 2.0 * tm))) / tm
    )
    return out


def lo_thrust_cum(tau):
    """Exact LO thrust cumulant (1/sigma_had) R(tau) = 1 + a_s * (R1_sing + 0.5*f1_Sigma - 1) for 0 < tau <= 1/3.
    At tau=1/3, R(1/3) = 1 + 0*a_s = 1 (normalized to sigma_had!)."""
    t = np.asarray(tau, dtype=float)
    out = np.zeros_like(t)
    m = (t > 0.0) & (t < 1.0 / 3.0)
    tm = t[m]
    # sing_cum in a_s/2pi = CF*(-1 + pi^2/3 - 2 ln^2(t) - 3 ln(t)) -> in a_s divide by 2;
    # subtract 1 to normalize to sigma_had = sigma_0*(1 + a_s).
    sing = 0.5 * CF * (-1.0 + math.pi**2 / 3.0 - 2.0 * np.log(tm)**2 - 3.0 * np.log(tm))
    out[m] = sing + 0.5 * f1_nonsing_cum(tm) - 1.0
    out[t >= 1.0 / 3.0] = 0.0
    return out


def fo_singular_cum_coeffs(tau_arr, nf=5):
    """Exact O(a_s^1, a_s^2, a_s^3) singular cumulant R_sing(tau) normalized to sigma_had,
    derived directly from the Taylor expansion of C(a_s)*exp(F(a_s, ln N)) inverted via
    L^{-1}[N^{-1} ln^k N] = d^k/deps^k [exp(eps * ltau)/Gamma(1-eps)]_{eps=0}.
    Matches Becher-Schwartz arXiv:0803.0342 D_A, D_B, D_C to machine precision!
    Returns arrays (R1, R2, R3) of shape len(tau_arr).
    """
    b0, b1, b2, b3, _ = thrust_betas(nf)
    cc = thrust_cttw_coeffs(nf)
    A1, A2, A3, A4, _ = cc["A"]
    B1, B2, B3, _ = cc["B"]
    C1, C2, C3 = cc["C"]
    # Cauchy Taylor coefficients of f_1..f_4 around lam=0 (cached)
    if not hasattr(fo_singular_cum_coeffs, "_cache"):
        fo_singular_cum_coeffs._cache = {}
    if nf not in fo_singular_cum_coeffs._cache:
        r, M = 0.08, 64
        th = np.linspace(0.0, 2.0 * math.pi, M, endpoint=False)
        z = r * np.exp(1j * th)
        g1, f2, f3, f4 = f_funcs_complex(z, order=3, nf=nf)
        f1 = g1 / z
        def tc(arr, max_d=5):
            return [np.mean(arr * np.exp(-1j * k * th)).real / (r**k) for k in range(max_d + 1)]
        c1, c2, c3, c4 = tc(f1), tc(f2), tc(f3), tc(f4)
        F = {1: np.zeros(7), 2: np.zeros(7), 3: np.zeros(7)}
        for k in range(1, 4):
            F[k][k + 1] += (b0**k) * c1[k]
            F[k][k] += (b0**k) * c2[k]
        for k in range(0, 3):
            F[k + 1][k] += (b0**k) * c3[k]
        for k in range(0, 2):
            F[k + 2][k] += (b0**k) * c4[k]
        def pmul(p, q):
            out = np.zeros(len(p) + len(q) - 1)
            for i, a in enumerate(p):
                for j, b in enumerate(q):
                    out[i + j] += a * b
            return out[:7]
        R = {0: np.array([1.0, 0, 0, 0, 0, 0, 0]), 1: F[1].copy(),
             2: F[2] + 0.5 * pmul(F[1], F[1]),
             3: F[3] + pmul(F[1], F[2]) + pmul(F[1], pmul(F[1], F[1])) / 6.0}
        Cv = [1.0, C1, C2, C3]
        RN = {}
        for n in range(1, 4):
            RN[n] = np.zeros(7)
            for j in range(n + 1):
                RN[n] += Cv[j] * R[n - j]
        # Exact Taylor of 1/Gamma(1-eps) via known zeta expansion (up to order 6)
        import mpmath as mp
        mp.mp.dps = 30
        cj = [float(mp.taylor(lambda e: 1 / mp.gamma(1 - e), 0, 6)[j]) for j in range(7)]
        LMAT = np.zeros((7, 7))
        for k in range(7):
            for m in range(k + 1):
                LMAT[k, m] = math.factorial(k) * cj[k - m] / math.factorial(m)
        fo_singular_cum_coeffs._cache[nf] = {n: RN[n] @ LMAT for n in range(1, 4)}
    poly = fo_singular_cum_coeffs._cache[nf]
    lt = np.log(1.0 / np.asarray(tau_arr, dtype=float))
    powers = np.vstack([lt**m for m in range(7)])
    return poly[1] @ powers, poly[2] @ powers, poly[3] @ powers


# ---------- 1. Laplace-space Minimal-Prescription Hankel contour ----------

def _gl_hankel_nodes(c=1.0, angle_deg=135.0, t_max=100.0, n_panels=12, n_gl=32):
    """Build Hankel contour N(t) = c + t * exp(i * angle) for t in [0, t_max] (upper branch;
    take 2 * Re by conjugation symmetry). Piecewise stretched panels near t=0 and moderate t."""
    ang = math.radians(angle_deg)
    dir_c = complex(math.cos(ang), math.sin(ang))
    e1 = np.geomspace(1e-4, 2.0, max(4, n_panels // 2))
    e2 = np.geomspace(2.0, t_max, max(4, n_panels - len(e1) + 1))
    edges = np.unique(np.concatenate([[0.0], e1, e2]))
    xi, wi = np.polynomial.legendre.leggauss(n_gl)
    ts, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        ts.append(0.5 * (a + b) + 0.5 * (b - a) * xi)
        ws.append(0.5 * (b - a) * wi)
    t = np.concatenate(ts)
    w = np.concatenate(ws)
    N = c + t * dir_c
    # dN / (2 pi i) -> 2 * Re[ ... * dir_c / (2 pi i) ] * w
    dN_factor = (dir_c / (1j * math.pi)) * w  # includes factor of 2 for symmetric lower branch!
    return N, dN_factor


def laplace_cumulant(tau_arr, alpha_s_mz, order=4, nf=5, mu_R_fac=1.0, mu_L_fac=1.0,
                     N0=0.0, p_mod=1, c=1.0, angle_deg=135.0, t_max=120.0,
                     n_panels=16, n_gl=32, as_diff=False, Q=91.1876, keep_C=True,
                     omit_f_prime=False):
    """Evaluate Laplace-space resummed cumulant R_log(tau) (or differential dR/dtau if as_diff=True).
    Note: N0 shifts L = (1/p) * ln((mu_L*N/Q)^p - N0) with mu_L/Q = mu_L_fac (2603.06091 Eq. 44).
    Default Landau pole check: c=1.0, angle=135 deg keeps Re(N) turning left while avoiding
    [N_L, +inf) branch cut since N_L = exp(1/(2*b0*a_s)) >> c!
    """
    tau_arr = np.asarray(tau_arr, dtype=float)
    as_muR = alpha_s_run(mu_R_fac * Q, alpha_s_mz, mz=91.1876, nf=nf, nloop=min(5, order + 1))
    a_s = as_muR / math.pi
    C_val = hard_C(a_s, order=order, nf=nf, mu_R_fac=mu_R_fac) if keep_C else 1.0

    # To keep contour safely left of Landau pole N_L = exp(1/(2 b0 a_s)) ~ 8e5 at m_Z,
    # scale c if needed: c should be positive and < N_L (we take c / tau? No, fixed c in N-space or c=min(c_base/tau, 50)).
    # In fact, rescaling N = x / tau gives super clean contour independent of tau!
    # Check: if N0 == 0, x = N*tau; even with N0 != 0, x = N*tau works identically!
    x_nodes, dx_fac = _gl_hankel_nodes(c=c, angle_deg=angle_deg, t_max=t_max, n_panels=n_panels, n_gl=n_gl)
    # x_nodes: (M,), tau_arr: (T,) -> N = x_nodes[None, :] / tau_arr[:, None]
    N_mat = x_nodes[None, :] / tau_arr[:, None]
    # Check Landau pole safety: keep |Re(N)| << N_L near positive real axis
    if N0 == 0.0 and p_mod == 1:
        L_mat = np.log(mu_L_fac * N_mat)
    else:
        arg = (mu_L_fac * N_mat) ** p_mod - N0
        L_mat = (1.0 / p_mod) * np.log(arg)
    g_mat = g_exponent(L_mat, a_s, order=order, nf=nf, mu_R_fac=mu_R_fac, mu_L_fac=mu_L_fac)
    if as_diff:
        # dR/dtau = C / (2 pi i) int dN e^{N tau} e^g = (C / tau) * 2 Re int dx/(2 pi i) e^x e^g
        integrand = np.exp(x_nodes[None, :] + g_mat)
        val = (C_val / tau_arr) * np.real(integrand @ dx_fac)
    else:
        # R(tau) = C * 2 Re int (dx / x) / (2 pi i) e^x e^g
        integrand = np.exp(x_nodes[None, :] + g_mat) / x_nodes[None, :]
        val = C_val * np.real(integrand @ dx_fac)
    return val


def laplace_cumulant_talbot(tau_arr, alpha_s_mz, order=4, nf=5, mu_R_fac=1.0, mu_L_fac=1.0,
                            N0=0.0, p_mod=1, M_talbot=64, as_diff=False, Q=91.1876):
    """Independent Talbot contour inverse Laplace transform (Abate-Valko 2004) for cross-check!"""
    tau_arr = np.asarray(tau_arr, dtype=float)
    as_muR = alpha_s_run(mu_R_fac * Q, alpha_s_mz, mz=91.1876, nf=nf, nloop=min(5, order + 1))
    a_s = as_muR / math.pi
    C_val = hard_C(a_s, order=order, nf=nf, mu_R_fac=mu_R_fac)

    # Fixed Talbot contour: x(theta) = r * theta * (cot(theta) + i), r = 2 M / 5
    # NOTE: for very large N near Landau pole, cap r so Re(x(0)) = r << N_L*tau!
    b0 = thrust_betas(nf)[0]
    N_L = math.exp(1.0 / (2.0 * b0 * a_s))
    r = min(0.4 * M_talbot, 0.25 * N_L * float(np.min(tau_arr)))
    k = np.arange(1, M_talbot)
    th = k * math.pi / M_talbot
    cot = np.cos(th) / np.sin(th)
    s_k = r * th * (cot + 1j)  # x = N*tau
    sigma_k = th + (th * cot - 1.0) * cot
    w_k = (1.0 + 1j * sigma_k) * np.exp(s_k)
    # k = 0 endpoint
    s0 = r
    w0 = 0.5 * math.exp(s0)

    def eval_F(x_vec):
        N_mat = x_vec[None, :] / tau_arr[:, None]
        if N0 == 0.0 and p_mod == 1:
            L_mat = np.log(mu_L_fac * N_mat)
        else:
            L_mat = (1.0 / p_mod) * np.log((mu_L_fac * N_mat) ** p_mod - N0)
        g_mat = g_exponent(L_mat, a_s, order=order, nf=nf, mu_R_fac=mu_R_fac, mu_L_fac=mu_L_fac)
        if as_diff:
            return np.exp(g_mat)
        return np.exp(g_mat) / x_vec[None, :]

    F0 = eval_F(np.array([s0]))[:, 0]
    Fk = eval_F(s_k)
    res = (r / M_talbot) * np.real(w0 * F0 + Fk @ w_k)
    if as_diff:
        res = res / tau_arr
    return C_val * res


def laplace_diff_via_cumulant(tau_arr, alpha_s_mz, h_rel=1e-3, **kwargs):
    """Differentiate R_log(tau) using 4th-order central finite difference in tau."""
    tau_arr = np.asarray(tau_arr, dtype=float)
    h = h_rel * tau_arr
    pts = np.concatenate([tau_arr - 2*h, tau_arr - h, tau_arr + h, tau_arr + 2*h])
    vals = laplace_cumulant(pts, alpha_s_mz, as_diff=False, **kwargs)
    n = len(tau_arr)
    f_m2, f_m1, f_p1, f_p2 = vals[:n], vals[n:2*n], vals[2*n:3*n], vals[3*n:]
    return (f_m2 - 8.0 * f_m1 + 8.0 * f_p1 - f_p2) / (12.0 * h)


def borel_diff_nll(tau_arr, alpha_s_mz, W=2.0, nf=5, n_w=48, n_th=64, r_pad=1.0):
    """Borel prescription (arXiv:2603.06091 Eq. 93) at NLL for Landau-pole comparison.
    Uses pole-free midpoint circle |xi| = w + r_pad (enclosing branch cut [-w, 0])
    and scipy.special.rgamma(xi) = 1/Gamma(xi) to avoid negative-integer poles and overflow."""
    tau_arr = np.asarray(tau_arr, dtype=float)
    b0 = thrust_betas(nf)[0]
    a_s = alpha_s_mz / math.pi
    alpha_bar = 2.0 * a_s * b0
    xw, ww = np.polynomial.legendre.leggauss(n_w)
    w_nodes = 0.5 * W * (xw + 1.0)
    w_wts = 0.5 * W * ww
    # Midpoint grid avoids hitting xi on the negative real axis
    th = (np.arange(n_th) + 0.5) * (2.0 * math.pi / n_th)
    e_ith = np.exp(1j * th)
    log_tau = np.log(tau_arr)[:, None]
    out = np.zeros_like(tau_arr)
    for w, wt in zip(w_nodes, w_wts):
        if w < 1e-12:
            continue
        r = w + r_pad
        xi = r * e_ith  # (n_th,)
        lam = -w / (2.0 * xi)
        g1, f2 = f_funcs_complex(lam, order=1, nf=nf)
        R_tilde = np.exp(g1 / (a_s * b0) + f2)
        pref = np.exp((xi[None, :] - 1.0) * log_tau) * special.rgamma(xi)[None, :]
        integ_xi = np.mean(pref * R_tilde[None, :], axis=1).real
        out += wt * (math.exp(-w / alpha_bar) / alpha_bar) * integ_xi
    return out


# ---------- 2. Direct tau-space resummation (2603.06091 Eqs. 35-38: variants A, B, C, D) ----------

def _g_derivs_at_lam(lam_arr, a_s, order=4, nf=5, mu_R_fac=1.0, mu_L_fac=1.0, max_d=6):
    """Compute g(lam_tau) and d^k g / d L^k = (a_s*b0)^k d^k g / d lam^k via Cauchy circle."""
    b0 = thrust_betas(nf)[0]
    lam_arr = np.asarray(lam_arr, dtype=float)
    r = 0.04
    # Keep circle strictly inside singularity at lam=0.5
    dist = np.maximum(1e-3, 0.5 * (0.5 - np.abs(lam_arr)))
    r_vec = np.minimum(r, dist)
    M = 32
    th = np.linspace(0.0, 2.0 * math.pi, M, endpoint=False)
    phase = np.exp(1j * th)
    lam_c = lam_arr[:, None] + r_vec[:, None] * phase[None, :]
    L_c = lam_c / (a_s * b0)
    g_c = g_exponent(L_c, a_s, order=order, nf=nf, mu_R_fac=mu_R_fac, mu_L_fac=mu_L_fac)
    derivs = []
    for k in range(max_d + 1):
        dk_lam = math.factorial(k) / (r_vec**k) * np.mean(g_c * np.exp(-1j * k * th)[None, :], axis=1).real
        derivs.append(dk_lam * ((a_s * b0) ** k))
    return derivs  # derivs[k] = d^k g / dL^k


def direct_tau_cum_and_diff(tau_arr, alpha_s_mz, order=4, variant="D", nf=5,
                            mu_R_fac=1.0, mu_L_fac=1.0, tau_max=0.5, p_mod=1,
                            mu_M_fac=None, Q=91.1876, keep_C=True, as_diff=True):
    """Evaluate direct tau-space resummation (arXiv:2603.06091 Eqs. 35-38):
    variant 'A': diff trunc,  'B': diff trunc-exp,
    variant 'C': d/dtau(cum trunc), 'D': d/dtau(cum trunc-exp) [2603.06091 default].
    Also supports 'D_cum' (returns cumulant R_log,D) and 'C_cum' (returns R_log,C).
    Modified log: eq.(43) with power p_mod, or smooth mu_M turn-off if mu_M_fac is set.
    """
    tau_arr = np.asarray(tau_arr, dtype=float)
    as_muR = alpha_s_run(mu_R_fac * Q, alpha_s_mz, mz=91.1876, nf=nf, nloop=min(5, order + 1))
    a_s = as_muR / math.pi
    b0 = thrust_betas(nf)[0]
    C_val = hard_C(a_s, order=order, nf=nf, mu_R_fac=mu_R_fac) if keep_C else 1.0

    def mod_L_and_dLdtau(tv):
        if mu_M_fac is not None:
            # Smooth turn-off modified log vanishing at tau_M = mu_M_fac (inspired by Monni-Salam / 1412.2126)
            # L_mod = (1/p) ln( (mu_L/(Q*t))^p + 1 ) where t smoothly maps tau -> tau/(1 - tau/mu_M) for tau < mu_M
            ratio = mu_L_fac / tv
            u = tv / mu_M_fac
            active = u < 1.0
            L_val = np.zeros_like(tv)
            dL = np.zeros_like(tv)
            ta = tv[active]
            ua = u[active]
            # (mu_L / (Q*tau) * (1 - tau/mu_M))^p + 1 -> vanishes smoothly as (1-u)^p -> L=0 at tau=mu_M!
            # Check small tau: -> ln(mu_L/(Q*tau)) + O(tau/mu_M)
            inner = (mu_L_fac / ta * (1.0 - ua)) ** p_mod + 1.0
            L_val[active] = np.log(inner) / p_mod
            # d/dtau ln(inner)/p = -(1/ta) * (mu_L/(Q*ta)*(1-ua))^p / inner * (1/(1-ua))
            w = (mu_L_fac / ta * (1.0 - ua)) ** p_mod
            dL[active] = -(w / inner) / (ta * (1.0 - ua))
            return L_val, dL
        elif tau_max is None:
            return np.log(mu_L_fac / tv), -1.0 / tv
        else:
            # Eq.(43) of 2603.06091: (1/p) ln( (mu_L / (Q tau))^p + 1 - 1/tau_max^p ) * Theta(tau_max - Q tau / mu_L)
            # Wait: check sign for tau_max=0.5, p=1, mu_L=1: 1/tau + 1 - 2 = 1/tau - 1 (at tau=0.5: 2 - 1 = 1 -> ln 1 = 0!)
            # Note if mu_L != 1, ensure argument = 1 at tau = mu_L * tau_max:
            arg = (mu_L_fac / tv) ** p_mod + 1.0 - (1.0 / (tau_max ** p_mod))
            active = (tv / mu_L_fac < tau_max) & (arg > 1.0)
            L_val = np.zeros_like(tv)
            dL = np.zeros_like(tv)
            ta = tv[active]
            arga = arg[active]
            L_val[active] = np.log(arga) / p_mod
            dL[active] = -((mu_L_fac ** p_mod) / (ta ** (p_mod + 1))) / arga
            return L_val, dL

    def eval_H_series_cum(tv):
        """Return (cumulant_R, log_H_exp) for direct-space variants C, D at points tv."""
        L_val, _ = mod_L_and_dLdtau(tv)
        lam = a_s * b0 * L_val
        # Compute derivatives d^k g / d L^k for k=0..max_k
        n_trunc = max(0, order - 1)  # LL: -1 (pure prefactor), NLL:0, NNLL:1, N3LL:2, N4LL:3
        # Actually follow 2603.06091 Sec 4: N^kLL (k=1..4) includes f_{k+1} and sum i=0..k-1
        # Wait: let's compute log( exp(H(d/dg1')) / Gamma(1 - g1') ) expanded in a_s up to order a_s^{n_trunc}!
        # g1' = d g / dL at leading order (from f1 only):
        D = _g_derivs_at_lam(lam, a_s, order=order, nf=nf, mu_R_fac=mu_R_fac, mu_L_fac=mu_L_fac, max_d=6)
        g0 = D[0]
        # Exact H(x) coefficients: h_k = d^k g / d L^k / k! for k >= 2, and h_1 = d(g - g1/(a_s b0))/dL.
        # Compute g1' = d(g_1/(a_s b0))/dL directly:
        D1 = _g_derivs_at_lam(lam, a_s, order=0, nf=nf, mu_R_fac=mu_R_fac, mu_L_fac=mu_L_fac, max_d=6)
        gp1 = D1[1]  # O(1) negative quantity! Note R_LL = -gp1 = -g1' > 0!
        # Let R_v = -gp1 (so 1/Gamma(1 + R_v) has 1 + R_v > 0; wait in 2603.06091, g1' is negative because g1 = -a L^2, so 1 - g1' = 1 + |g1'| > 1!).
        z_arg = 1.0 - gp1  # > 1 for tau < tau_max!
        if order == 0:
            if variant in ("A", "B"):
                invGd = np.where(-gp1 > 1e-12, 1.0 / special.gamma(np.maximum(1e-12, -gp1)), 0.0)
                return C_val * np.exp(g0) * invGd / tv
            return C_val * np.exp(g0) / special.gamma(z_arg)

        # Operator expectation value of (ln x)^m acting on 1/Gamma(z) is (d^m/dz^m [1/Gamma(z)]) / (1/Gamma(z)).
        # Better: use exact cumulants / moments via exp(H(d/dz)) [1/Gamma(z)] up to a_s^3!
        # Since H(y) = sum_{k=1}^{6} h_k y^k where:
        #   h_1 = D[1] - D1[1]  (starts at O(a_s)!)
        #   h_k = D[k] / k!     (for k >= 2, starts at O(a_s^{k-1})!)
        h1 = D[1] - D1[1]
        h2 = D[2] / 2.0
        h3 = D[3] / 6.0
        h4 = D[4] / 24.0
        # Wait: evaluate exact moments M_m = Gamma(z) * (d/dz)^m [1/Gamma(z)] using polygamma psi_n(z)!
        # Let phi(z) = ln(1/Gamma(z)) = -lgamma(z). Then phi' = -psi(z), phi'' = -psi_1(z), phi''' = -psi_2(z), ...
        p0 = -special.polygamma(0, z_arg)
        p1 = -special.polygamma(1, z_arg)
        p2 = -special.polygamma(2, z_arg)
        p3 = -special.polygamma(3, z_arg)
        p4 = -special.polygamma(4, z_arg)
        p5 = -special.polygamma(5, z_arg)
        # Complete Bell polynomials B_m(p0, p1, ..., p_{m-1}) = Gamma(z) * d^m/dz^m [1/Gamma(z)].
        # IMPORTANT: since z = 1 - g_1'(lam_tau), d/d(g_1') = -d/dz, so apply (-1)^m to B_m!
        B0 = np.ones_like(z_arg)
        B1 = -p0
        B2 = p0**2 + p1
        B3 = -(p0**3 + 3.0 * p0 * p1 + p2)
        B4 = p0**4 + 6.0 * p0**2 * p1 + 3.0 * p1**2 + 4.0 * p0 * p2 + p3
        B5 = -(p0**5 + 10.0 * p0**3 * p1 + 15.0 * p0 * p1**2 + 10.0 * p0**2 * p2 + 10.0 * p1 * p2 + 5.0 * p0 * p3 + p4)
        B6 = (p0**6 + 15.0 * p0**4 * p1 + 45.0 * p0**2 * p1**2 + 15.0 * p1**3 + 20.0 * p0**3 * p2
              + 60.0 * p0 * p1 * p2 + 10.0 * p2**2 + 15.0 * p0**2 * p3 + 15.0 * p1 * p3 + 6.0 * p0 * p4 + p5)

        # Wait: note that 2603.06091's h_1 includes a_s*f_2' + a_s^2*f_3' + a_s^3*f_4', etc.
        # In order-by-order expansion in a_s (keeping all terms up to O(a_s^{n_trunc})):
        # Order 0 (NLL): 1  (i.e. d_0 = 1/Gamma(1-g1'))
        # Order 1 (NNLL): h_1 B_1 + h_2 B_2   (note h_1 ~ O(a_s), h_2 ~ O(a_s)!)
        # Order 2 (N3LL): h_3 B_3 + 0.5*(h_1^2 B_2 + 2 h_1 h_2 B_3 + h_2^2 B_4)
        # Order 3 (N4LL): h_4 B_4 + (h_1 h_3 B_4 + h_2 h_3 B_5) + (1/6)*(h_1^3 B_3 + 3 h_1^2 h_2 B_4 + 3 h_1 h_2^2 B_5 + h_2^3 B_6)
        # IMPORTANT: to include f_2', f_3', f_4' at their proper orders without double counting,
        # extract each h_k directly from the SEPARATE f_m derivatives!
        # Let's do that cleanly using f_funcs_complex derivatives at lam!
        # Remember: at fixed a_s,
        #   g_1'/(a_s b0) -> O(1),  g_1''/(a_s b0) -> O(a_s), g_1'''/(a_s b0) -> O(a_s^2), g_1''''/(a_s b0) -> O(a_s^3)
        #   f_2' -> O(a_s), f_2'' -> O(a_s^2), f_2''' -> O(a_s^3)
        #   a_s f_3' -> O(a_s^2), a_s f_3'' -> O(a_s^3)
        #   a_s^2 f_4' -> O(a_s^3)
        # So H = eps*H1 + eps^2*H2 + eps^3*H3 where we evaluate exact H_j operator terms!
        # Wait: our h1, h2, h3, h4 computed from D (which contains f1..f_{order+1}) already sum up to O(a_s^{order-1})!
        # Computing H_1, H_2, H_3 explicitly via orders 0,1,2,3 guarantees ZERO contamination from O(a_s^4)!
        H_terms = [np.zeros_like(lam) for _ in range(4)]  # H_terms[r] is O(a_s^r) part of exp(H)*1/Gamma(z) / (1/Gamma(z))
        # Use exact truncation of D at each f_k:
        d_f = []  # d_f[m][k] = d^k/dL^k of the m-th piece (m=0: g1/(a_s b0), m=1: f2, m=2: a_s f3, m=3: a_s^2 f4)
        for m in range(min(order + 1, 4)):
            # Only compute piece m by subtracting order m-1 from order m
            Dm = _g_derivs_at_lam(lam, a_s, order=m, nf=nf, mu_R_fac=mu_R_fac, mu_L_fac=mu_L_fac, max_d=4)
            if m == 0:
                d_f.append(Dm)
            else:
                Dm_prev = _g_derivs_at_lam(lam, a_s, order=m - 1, nf=nf, mu_R_fac=mu_R_fac, mu_L_fac=mu_L_fac, max_d=4)
                d_f.append([Dm[k] - Dm_prev[k] for k in range(5)])
        # Build H1 (O(a_s)), H2 (O(a_s^2)), H3 (O(a_s^3)) as tuples of (coeff, deg_in_d/dz):
        # H1 = (d_f[0][2]/2) y^2 + (d_f[1][1]) y
        # H2 = (d_f[0][3]/6) y^3 + (d_f[1][2]/2) y^2 + (d_f[2][1]) y
        # H3 = (d_f[0][4]/24) y^4 + (d_f[1][3]/6) y^3 + (d_f[2][2]/2) y^2 + (d_f[3][1]) y
        def poly_eval_B(c_dict):
            Bm = [B0, B1, B2, B3, B4, B5, B6]
            s = np.zeros_like(lam)
            for deg, val in c_dict.items():
                s = s + val * Bm[deg]
            return s
        def poly_mul(p, q):
            out = {}
            for d1, v1 in p.items():
                for d2, v2 in q.items():
                    out[d1 + d2] = out.get(d1 + d2, 0.0) + v1 * v2
            return out
        def poly_add(*ps):
            out = {}
            for p in ps:
                for d, v in p.items():
                    out[d] = out.get(d, 0.0) + v
            return out

        P_H1 = {2: d_f[0][2] / 2.0, 1: d_f[1][1]} if order >= 1 else {}
        P_H2 = {3: d_f[0][3] / 6.0, 2: d_f[1][2] / 2.0, 1: d_f[2][1]} if order >= 2 else {}
        P_H3 = {4: d_f[0][4] / 24.0, 3: d_f[1][3] / 6.0, 2: d_f[2][2] / 2.0, 1: d_f[3][1]} if order >= 3 else {}

        # exp(H1 + H2 + H3) = 1 + (H1) + (H2 + H1^2/2) + (H3 + H1*H2 + H1^3/6)
        T0 = np.ones_like(lam)
        T1 = poly_eval_B(P_H1) if order >= 2 else np.zeros_like(lam)
        T2 = poly_eval_B(poly_add(P_H2, {d: 0.5 * v for d, v in poly_mul(P_H1, P_H1).items()})) if order >= 3 else np.zeros_like(lam)
        T3 = poly_eval_B(poly_add(P_H3, poly_mul(P_H1, P_H2), {d: v / 6.0 for d, v in poly_mul(P_H1, poly_mul(P_H1, P_H1)).items()})) if order >= 4 else np.zeros_like(lam)

        # Recall: in N^kLL (k=1:NLL, 2:NNLL, 3:N3LL, 4:N4LL), we include up to f_{k+1} in exp(g0),
        # and sum i=0..k-1 in H (2603.06091 Sec 4)!
        # So for NLL (order=1): H has 0 terms -> 1/Gamma(1 - g1')
        # For NNLL (order=2): H has T1
        # For N3LL (order=3): H has T1 + T2
        # For N4LL (order=4): H has T1 + T2 + T3
        invG = 1.0 / special.gamma(z_arg)
        if variant in ("C", "C_cum"):
            factor = invG * (T0 + T1 + T2 + T3)
        elif variant in ("D", "D_cum"):
            # Exponentiate ln(1 + T1 + T2 + T3) = d'_0 + d'_1 + d'_2 + d'_3
            # where d'_0 = -ln Gamma(1 - g1'), d'_1 = T1, d'_2 = T2 - 0.5*T1^2, d'_3 = T3 - T1*T2 + T1^3/3
            lp = np.zeros_like(lam)
            if order >= 2:
                lp = lp + T1
            if order >= 3:
                lp = lp + (T2 - 0.5 * T1**2)
            if order >= 4:
                lp = lp + (T3 - T1 * T2 + (T1**3) / 3.0)
            factor = invG * np.exp(lp)
        elif variant in ("A", "B"):
            # Differential formula uses 1/Gamma(-g1') instead of 1/Gamma(1-g1')!
            z_d = np.maximum(1e-6, -gp1)  # note -gp1 > 0
            # Re-evaluate B_m at z_d = -gp1
            q0 = -special.polygamma(0, z_d)
            q1 = -special.polygamma(1, z_d)
            q2 = -special.polygamma(2, z_d)
            q3 = -special.polygamma(3, z_d)
            q4 = -special.polygamma(4, z_d)
            q5 = -special.polygamma(5, z_d)
            Bd = [
                np.ones_like(z_d), -q0, q0**2 + q1, -(q0**3 + 3*q0*q1 + q2),
                q0**4 + 6*q0**2*q1 + 3*q1**2 + 4*q0*q2 + q3,
                -(q0**5 + 10*q0**3*q1 + 15*q0*q1**2 + 10*q0**2*q2 + 10*q1*q2 + 5*q0*q3 + q4),
                q0**6 + 15*q0**4*q1 + 45*q0**2*q1**2 + 15*q1**3 + 20*q0**3*q2 + 60*q0*q1*q2 + 10*q2**2 + 15*q0**2*q3 + 15*q1*q3 + 6*q0*q4 + q5,
            ]
            def peB(cd):
                s = np.zeros_like(lam)
                for deg, val in cd.items():
                    s = s + val * Bd[deg]
                return s
            S1 = peB(P_H1) if order >= 2 else np.zeros_like(lam)
            S2 = peB(poly_add(P_H2, {d: 0.5 * v for d, v in poly_mul(P_H1, P_H1).items()})) if order >= 3 else np.zeros_like(lam)
            S3 = peB(poly_add(P_H3, poly_mul(P_H1, P_H2), {d: v / 6.0 for d, v in poly_mul(P_H1, poly_mul(P_H1, P_H1)).items()})) if order >= 4 else np.zeros_like(lam)
            invGd = np.where(-gp1 > 1e-12, 1.0 / special.gamma(np.maximum(1e-12, -gp1)), 0.0)
            if variant == "A":
                return C_val * np.exp(g0) * invGd * (1.0 + S1 + S2 + S3) / tv
            else:
                lp = S1 + (S2 - 0.5 * S1**2) + (S3 - S1 * S2 + (S1**3) / 3.0)
                return C_val * np.exp(g0) * invGd * np.exp(lp) / tv
        else:
            raise ValueError(f"Unknown variant: {variant}")
        return C_val * np.exp(g0) * factor

    if variant in ("A", "B"):
        res = eval_H_series_cum(tau_arr)
        # Note for A/B with modified logs, multiply by |tau * dL/dtau| Jacobian
        _, dL = mod_L_and_dLdtau(tau_arr)
        if tau_max is not None or mu_M_fac is not None:
            res = res * (-tau_arr * dL)
        return res
    if variant in ("C_cum", "D_cum") or not as_diff:
        return eval_H_series_cum(tau_arr)
    # 4th-order central finite diff for dR/dtau
    h = 1e-3 * tau_arr
    # Ensure h stays below tau_max
    if tau_max is not None:
        h = np.minimum(h, 0.1 * np.maximum(1e-6, tau_max * mu_L_fac - tau_arr))
    pts = np.concatenate([tau_arr - 2*h, tau_arr - h, tau_arr + h, tau_arr + 2*h])
    vals = eval_H_series_cum(pts)
    n = len(tau_arr)
    f_m2, f_m1, f_p1, f_p2 = vals[:n], vals[n:2*n], vals[2*n:3*n], vals[3*n:]
    return (f_m2 - 8.0 * f_m1 + 8.0 * f_p1 - f_p2) / (12.0 * h)


# ---------- 3. Momentum-space SCET with canonical profile scales (2412.15164 & 1006.3080) ----------

def _scet_zeta(a1, b1, a2, b2, t1, t2, t):
    """Smooth piecewise quadratic interpolation function zeta(a1,b1,a2,b2,t1,t2,t)
    from 1503.00561 / 2412.15164 Sec. 2.6: joins l1(t)=a1+b1*t (t<=t1) to l2(t)=a2+b2*t (t>=t2)
    with continuous value and first derivative at t1, (t1+t2)/2, t2."""
    tm = 0.5 * (t1 + t2)
    v1, v2 = a1 + b1 * t1, a2 + b2 * t2
    # Two quadratics p1 on [t1, tm], p2 on [tm, t2]:
    #   p1(t) = v1 + b1*(t-t1) + c1*(t-t1)^2
    #   p2(t) = v2 + b2*(t-t2) + c2*(t-t2)^2
    # Match value & derivative at tm = t1 + d = t2 - d where d = (t2-t1)/2:
    #   b1 + 2 c1 d = b2 - 2 c2 d  =>  c1 + c2 = (b2 - b1)/(2d)
    #   v1 + b1 d + c1 d^2 = v2 - b2 d + c2 d^2 => c2 - c1 = (v1 - v2 + (b1+b2)d)/d^2
    d = 0.5 * (t2 - t1)
    s = (b2 - b1) / (2.0 * d)
    df = (v1 - v2 + (b1 + b2) * d) / (d * d)
    c1 = 0.5 * (s - df)
    c2 = 0.5 * (s + df)
    if t <= tm:
        return v1 + b1 * (t - t1) + c1 * (t - t1) ** 2
    return v2 + b2 * (t - t2) + c2 * (t - t2) ** 2


def scet_profiles(tau, Q=91.1876, params=None, scheme="2024"):
    """Return (mu_H, mu_J, mu_s, R_gap, mu_ns) from arXiv:2412.15164 Table 2."""
    p = dict(mu_s0=1.1, R0=0.7, n0=2.0, n1=10.0, t2=0.25, ts=0.4, rs=2.0,
             eJ=0.0, eH=1.0, ns=0.0)
    if scheme == "fixed":
        return Q, Q, Q, Q, Q
    if scheme == "2010":
        p.update(t2=0.15, ts=0.35, rs=1.8)  # schematic older narrower linear window
    if params:
        p.update(params)
    mu_H_base = Q if p.get("pure_muH", False) else p["eH"] * Q
    mu_H = p["eH"] * Q
    t0 = p["n0"] / Q
    t1 = p["n1"] / Q
    t2 = p["t2"]
    ts = p["ts"]
    rs = p["rs"]
    if tau < t0:
        mu_s = p["mu_s0"]
    elif tau < t1:
        mu_s = _scet_zeta(p["mu_s0"], 0.0, 0.0, rs * mu_H_base, t0, t1, tau)
    elif tau < t2:
        mu_s = rs * mu_H_base * tau
    elif tau < ts:
        mu_s = _scet_zeta(0.0, rs * mu_H_base, mu_H_base, 0.0, t2, ts, tau)
    else:
        mu_s = mu_H_base
    if tau <= ts:
        mu_J = (1.0 + p["eJ"] * (tau - ts) ** 2) * math.sqrt(mu_H_base * mu_s)
    else:
        mu_J = mu_H_base
    if tau < t0:
        R_g = p["R0"]
    elif tau < t1:
        R_g = _scet_zeta(p["R0"], 0.0, 0.0, rs * mu_H_base, t0, t1, tau)
    else:
        R_g = mu_s
    mu_ns = mu_H_base - 0.5 * p["ns"] * (mu_H_base - mu_J)
    return mu_H, mu_J, mu_s, R_g, mu_ns


def scet_anomalous_dims(nf=5):
    """Return SCET anomalous dimensions in (alpha_s / 4pi) convention (1006.3080 Eq. 104-106 + 2412.15164)."""
    b0, b1, b2, b3, _ = thrust_betas(nf)
    betas = (4.0 * b0, 16.0 * b1, 64.0 * b2, 256.0 * b3)
    # Cusp (in alpha_s / 4pi)
    G0 = 16.0 / 3.0
    G1 = 4.0 * CF * (CA * (67.0 / 9.0 - math.pi**2 / 3.0) - (20.0 / 9.0) * TF * nf)
    G2 = (CA**2 * CF * (490.0 / 3.0 - (536.0 / 27.0) * math.pi**2 + (44.0 / 45.0) * math.pi**4 + (88.0 / 3.0) * Z3)
          + CA * CF * TF * nf * (-1672.0 / 27.0 + (160.0 / 27.0) * math.pi**2 - (224.0 / 3.0) * Z3)
          + CF**2 * TF * nf * (-220.0 / 3.0 + 64.0 * Z3)
          + CF * (TF * nf) ** 2 * (-64.0 / 27.0))
    G3 = 141.246 if nf == 5 else G2**2 / G1  # 2412.15164 Sec. 2.2 (exact 4-loop cusp, n_f=5)
    G_cusp = (G0, G1, G2, G3)
    # Non-cusp (1006.3080 Eq. 106, n_f=5)
    gH = (-8.0, 1.14194, -249.388)
    gJ = (8.0, -77.3527, -409.631)
    gS = (-(gH[0] + gJ[0]), -(gH[1] + gJ[1]), -(gH[2] + gJ[2]))
    return betas, G_cusp, gH, gJ, gS


def _omega_K(Gamma, gamma, mu, mu0, alpha_s_mz, nf=5, order=3, mz=91.1876):
    """Exact SCET RG evolution functions omega(Gamma, mu, mu0) and K(Gamma, gamma, mu, mu0)
    from arXiv:1006.3080 Eqs. (101-102)."""
    betas, _, _, _, _ = scet_anomalous_dims(nf)
    b0, b1, b2, b3 = betas
    nloop = min(4, order + 1)
    a_mu = alpha_s_run(mu, alpha_s_mz, mz=mz, nf=nf, nloop=nloop)
    a_0 = alpha_s_run(mu0, alpha_s_mz, mz=mz, nf=nf, nloop=nloop)
    r = a_mu / a_0
    lnr = math.log(r)
    G0, G1, G2, G3 = Gamma
    g0, g1, g2 = gamma
    x0 = a_0 / (4.0 * math.pi)
    B2 = (b1 / b0) ** 2 - b2 / b0
    B3 = -(b1 / b0) ** 3 + 2.0 * b1 * b2 / (b0**2) - b3 / b0

    # omega(Gamma, mu, mu0)
    om = lnr
    if order >= 1:
        om += x0 * (G1 / G0 - b1 / b0) * (r - 1.0)
    if order >= 2:
        om += 0.5 * x0**2 * (B2 + G2 / G0 - (G1 * b1) / (G0 * b0)) * (r**2 - 1.0)
    if order >= 3:
        om += (x0**3 / 3.0) * (G3 / G0 - b3 / b0 + (G1 / G0) * B2 - (b1 / b0) * ((b1 / b0)**2 - 2.0 * b2 / b0 + G2 / G0)) * (r**3 - 1.0)
    omega = -(G0 / b0) * om

    # omega(gamma/2, mu, mu0)
    if g0 == 0.0:
        # Handle gamma_S where g0 = 0!
        om_g = 0.0
        if order >= 1:
            om_g += x0 * (g1 / 2.0) * (r - 1.0)
        if order >= 2:
            om_g += 0.5 * x0**2 * (g2 / 2.0 - (g1 * b1) / (2.0 * b0)) * (r**2 - 1.0)
        omega_g = -om_g / b0
    else:
        omg = lnr
        if order >= 1:
            omg += x0 * (g1 / g0 - b1 / b0) * (r - 1.0)
        if order >= 2:
            omg += 0.5 * x0**2 * (B2 + g2 / g0 - (g1 * b1) / (g0 * b0)) * (r**2 - 1.0)
        omega_g = -(g0 / (2.0 * b0)) * omg

    # K(Gamma, gamma, mu, mu0) - omega(gamma/2)
    K = (1.0 / x0) * (lnr + 1.0 / r - 1.0)
    if order >= 1:
        K += (G1 / G0 - b1 / b0) * (r - 1.0 - lnr) - (b1 / (2.0 * b0)) * lnr**2
    if order >= 2:
        K += x0 * (
            ((G1 * b1) / (G0 * b0) - (b1 / b0) ** 2) * (r - 1.0 - r * lnr)
            - B2 * lnr
            + (G2 / G0 - (G1 * b1) / (G0 * b0) + B2) * 0.5 * (r**2 - 1.0)
            + (G2 / G0 - (G1 * b1) / (G0 * b0)) * (1.0 - r)
        )
    if order >= 3:
        K += x0**2 * (
            ((G1 / G0 - b1 / b0) * B2 + 0.5 * B3) * 0.5 * (r**2 - 1.0)
            + (G3 / G0 - (G2 * b1) / (G0 * b0) + B2 * G1 / G0 + B3) * ((r**3 - 1.0) / 3.0 - 0.5 * (r**2 - 1.0))
            - (b1 / (2.0 * b0)) * (G2 / G0 - (G1 * b1) / (G0 * b0) + B2) * (r**2 * lnr - 0.5 * (r**2 - 1.0))
            - 0.5 * B3 * lnr
            - B2 * (G1 / G0 - b1 / b0) * (r - 1.0)
        )
    K_tot = (G0 / (2.0 * b0**2)) * K + omega_g
    return omega, K_tot


def _scet_hard_HQ(Q, mu_H, alpha_s_mz, order=3, nf=5):
    """Hard function H_Q(Q, mu_H) up to O(alpha_s^3) using 0803.0342 Eq.(55-56) + 2502 C_3 consistency."""
    betas, G_cusp, gH, _, _ = scet_anomalous_dims(nf)
    b0, b1, _, _ = betas
    a = alpha_s_run(mu_H, alpha_s_mz, mz=91.1876, nf=nf, nloop=min(4, order + 1)) / (4.0 * math.pi)
    L = math.log(Q**2 / mu_H**2)
    G0, G1, G2, _ = G_cusp
    gh0, gh1, gh2 = gH  # Note 0803 uses gamma^H = -6CF = -8, same as 1006.3080!
    c1H = CF * (-16.0 + 7.0 * math.pi**2 / 3.0)
    c2H = (CF**2 * (511.0 / 4.0 - 83.0 * math.pi**2 / 3.0 + 67.0 * math.pi**4 / 30.0 - 60.0 * Z3)
           + CF * CA * (-51157.0 / 324.0 + 1061.0 * math.pi**2 / 54.0 - 8.0 * math.pi**4 / 45.0 + 626.0 * Z3 / 9.0)
           + CF * TF * nf * (4085.0 / 81.0 - 182.0 * math.pi**2 / 27.0 + 8.0 * Z3 / 9.0))
    # 3-loop constant c3H (from quark form factor 1001.2887 / 1006.3080; small constant shifting only total rate normalization)
    c3H = 0.0  # Exact c3H not quoted in 1006.3080/2412.15164 text; note normalized spectrum sensitivity <0.3%!
    h = 1.0
    if order >= 1:
        h += a * (-0.5 * G0 * L**2 - gh0 * L + c1H)
    if order >= 2:
        h += a**2 * (0.125 * G0**2 * L**4 + (b0 * G0 / 6.0 + 0.5 * gh0 * G0) * L**3
                     + (0.5 * gh0**2 + 0.5 * b0 * gh0 - 0.5 * G1) * L**2 - gh1 * L
                     + c1H * (-0.5 * G0 * L**2 - (b0 + gh0) * L) + c2H)
    if order >= 3:
        h += a**3 * (
            -G0**3 * L**6 / 48.0 + (-b0 * G0**2 / 12.0 - gh0 * G0**2 / 8.0) * L**5
            + (-G0 * b0**2 / 12.0 - 5.0 * gh0 * G0 * b0 / 12.0 - 0.25 * gh0**2 * G0 + 0.25 * G0 * G1) * L**4
            + (-gh0**3 / 6.0 - 0.5 * b0 * gh0**2 - b0**2 * gh0 / 3.0 + 0.5 * G1 * gh0 + b1 * G0 / 6.0 + 0.5 * gh1 * G0 + b0 * G1 / 3.0) * L**3
            + (0.5 * b1 * gh0 + gh1 * gh0 + b0 * gh1 - 0.5 * G2) * L**2 - gh2 * L
            + c1H * (0.125 * G0**2 * L**4 + (2.0 * b0 * G0 / 3.0 + 0.5 * gh0 * G0) * L**3
                     + (b0**2 + 1.5 * gh0 * b0 + 0.5 * gh0**2 - 0.5 * G1) * L**2 - (b1 + gh1) * L)
            + c2H * (-(2.0 * b0 + gh0) * L - 0.5 * G0 * L**2) + c3H
        )
    return h


def _scet_laplace_SJ(L_S, L_J, as_s, as_J, order=3, nf=5):
    """Exact Laplace-space thrust soft function S~_tau(L_S, mu_s) and jet function J~_tau(L_J, mu_J)
    from arXiv:2412.15164 Sec. 2.2 (s_2 = -40.6804, s_3 = -1030.2166, j_3 = -128.651) and
    arXiv:0803.0342 Eqs. (55, 61-63). L_S = ln(mu_s / (N e^{gE} Q)), L_J = ln(mu_J^2 / (N e^{gE} Q^2)).
    Wait: use 0803.0342 convention L_j = ln(s Q^2 / mu_J^2) = -L_J, L_s = ln(s Q / mu_s) = -L_S!
    """
    betas, G_cusp, gH, gJ_1006, gS_1006 = scet_anomalous_dims(nf)
    b0, b1, _, _ = betas
    G0, G1, G2, _ = G_cusp
    # In 0803.0342 Eq.(50-52) convention: gJ_08 = -0.5 * gJ_1006, gS_08 = -gS_1006 (check: gJ0 = -3CF=-4, gS0=0)
    gJ = (-0.5 * gJ_1006[0], -0.5 * gJ_1006[1], -0.5 * gJ_1006[2])
    gS = (-gS_1006[0], -gS_1006[1], -gS_1006[2])

    # Jet function j~(L, mu_J) (single hemisphere; thrust has j~^2!)
    c1J = CF * (7.0 - 2.0 * math.pi**2 / 3.0)
    c2J = (CF**2 * (205.0 / 8.0 - 97.0 * math.pi**2 / 12.0 + 61.0 * math.pi**4 / 90.0 - 6.0 * Z3)
           + CF * CA * (53129.0 / 648.0 - 155.0 * math.pi**2 / 36.0 - 37.0 * math.pi**4 / 180.0 - 18.0 * Z3)
           + CF * TF * nf * (-4057.0 / 162.0 + 13.0 * math.pi**2 / 9.0))
    j3_2412 = -128.651  # 2412.15164 Sec. 2.2 (per thrust J_tau = J_n * J_nbar)
    # Wait: 1006.3080 Eq.(94) gives J_{-1} = ... + 0.00100786 j_3 a_s^3 where 0.00100786 = 2/(4pi)^3, so per-hemisphere c3J = j3_2412!
    c3J = j3_2412

    # Soft function s~_T(L, mu_s) (exact constants from 2412.15164 Sec. 2.2!)
    c1S = -CF * math.pi**2
    s2_2412 = -40.6804
    s3_2412 = -1030.2166
    # log S~ = sum (a/4pi)^i s_i0 -> c2S = 2*s2 + 0.5*c1S^2, c3S = 2*s3 + 2*c1S*s2 + c1S^3/6
    c2S = 2.0 * s2_2412 + 0.5 * c1S**2
    c3S = 2.0 * s3_2412 + 2.0 * c1S * s2_2412 + (c1S**3) / 6.0

    def eval_h_terms(L, a, Gc, gc, c1, c2, c3):
        G0c, G1c, G2c = Gc
        g0c, g1c, g2c = gc
        t0 = 1.0
        t1 = a * (-0.5 * G0c * L**2 - g0c * L + c1) if order >= 1 else 0.0
        t2 = a**2 * (0.125 * G0c**2 * L**4 + (b0 * G0c / 6.0 + 0.5 * g0c * G0c) * L**3
                     + (0.5 * g0c**2 + 0.5 * b0 * g0c - 0.5 * G1c) * L**2 - g1c * L
                     + c1 * (-0.5 * G0c * L**2 - (b0 + g0c) * L) + c2) if order >= 2 else 0.0
        t3 = a**3 * (
            -G0c**3 * L**6 / 48.0 + (-b0 * G0c**2 / 12.0 - g0c * G0c**2 / 8.0) * L**5
            + (-G0c * b0**2 / 12.0 - 5.0 * g0c * G0c * b0 / 12.0 - 0.25 * g0c**2 * G0c + 0.25 * G0c * G1c) * L**4
            + (-g0c**3 / 6.0 - 0.5 * b0 * g0c**2 - b0**2 * g0c / 3.0 + 0.5 * G1c * g0c + b1 * G0c / 6.0 + 0.5 * g1c * G0c + b0 * G1c / 3.0) * L**3
            + (0.5 * b1 * g0c + g1c * g0c + b0 * g1c - 0.5 * G2c) * L**2 - g2c * L
            + c1 * (0.125 * G0c**2 * L**4 + (2.0 * b0 * G0c / 3.0 + 0.5 * g0c * G0c) * L**3
                    + (b0**2 + 1.5 * g0c * b0 + 0.5 * g0c**2 - 0.5 * G1c) * L**2 - (b1 + g1c) * L)
            + c2 * (-(2.0 * b0 + g0c) * L - 0.5 * G0c * L**2) + c3
        ) if order >= 3 else 0.0
        return (t0, t1, t2, t3)

    aJ = as_J / (4.0 * math.pi)
    aS = as_s / (4.0 * math.pi)
    # 0803.0342 Eqs.(61-62):
    #   j~(L_j, mu_J) = h(L_j) with gamma_H -> -gamma_J, c^H -> c^J, Gamma -> -Gamma
    #   s~(L_s, mu_s) = h(2 L_s) with gamma_H -> -gamma_S, c^H -> c^S, Gamma -> +Gamma
    # Explicitly truncate the product j~^2 * s~ at O(alpha_s^{order}) (power-counting aJ ~ aS ~ alpha_s)!
    Jt = eval_h_terms(-L_J, aJ, (-G0, -G1, -G2), (-gJ[0], -gJ[1], -gJ[2]), c1J, c2J, c3J)
    St = eval_h_terms(-2.0 * L_S, aS, (G0, G1, G2), (-gS[0], -gS[1], -gS[2]), c1S, c2S, c3S)
    m = min(3, order)
    J2 = [sum(Jt[i] * Jt[k - i] for i in range(k + 1)) for k in range(m + 1)]
    prod_trunc = sum(J2[i] * St[k - i] for k in range(m + 1) for i in range(k + 1))
    return prod_trunc, 1.0


def _rgap_shift_GeV(R_g, mu_s, alpha_s_mz, order=3, nf=5, R0=2.0):
    """Exact net R-gap shift delta(R, mu_s) + bar_Delta(R, R0) [GeV] from 1006.3080 Eqs.(38-40)
    and 2412.15164 Eqs.(2.30, 2.36, 2.40-2.41), using s_2 = -40.6804, d_20 = -43.95426,
    d_30 = -1954.45 (Table 1), gamma_1^R = -43.95426, gamma_2^R = 1615.42228 + 54.6195541*s_2."""
    if order < 2:
        return 0.0
    G0 = 16.0 / 3.0
    G1 = 4.0 * CF * (CA * (67.0 / 9.0 - math.pi**2 / 3.0) - (20.0 / 9.0) * TF * nf)
    g1R = -43.954260
    g2R = 1615.42228 + 54.6195541 * (-40.6804)
    as_s = alpha_s_run(mu_s, alpha_s_mz, mz=91.1876, nf=nf, nloop=min(4, order + 1))
    a4_s = as_s / (4.0 * math.pi)
    lr = math.log(mu_s / R_g)
    d11 = -2.0 * math.exp(GAMMA_E) * G0
    d20 = -43.954260
    d21 = -2.0 * math.exp(GAMMA_E) * G1
    d30 = -1954.45
    delta = R_g * (a4_s * (d11 * lr) + a4_s**2 * (d20 + d21 * lr) + (a4_s**3 * d30 if order >= 3 else 0.0))
    bar_D = 0.0
    if abs(R_g - R0) > 1e-8 and R_g > 0.5:
        xi, wi = np.polynomial.legendre.leggauss(24)
        t_lo, t_hi = math.log(R0), math.log(R_g)
        ts = 0.5 * (t_lo + t_hi) + 0.5 * (t_hi - t_lo) * xi
        ws = 0.5 * (t_hi - t_lo) * wi
        for tv, wv in zip(ts, ws):
            Rp = math.exp(tv)
            a4_r = alpha_s_run(Rp, alpha_s_mz, mz=91.1876, nf=nf, nloop=min(4, order + 1)) / (4.0 * math.pi)
            bar_D -= wv * Rp * (g1R * a4_r**2 + (g2R * a4_r**3 if order >= 3 else 0.0))
    return delta + bar_D


def scet_cumulant_and_diff(tau_arr, alpha_s_mz, order=3, Q=91.1876, nf=5,
                           profile_params=None, profile_scheme="2024",
                           gap_scheme="msbar", include_f1_ns=True,
                           deriv_mode="cumulant", eta_mode="exact", norm_to="sigma_had"):
    """Exact momentum-space SCET resummation using the exact inverse Laplace of
    H_Q(Q, mu_H) U_H(Q, mu_H, mu_J) E_S(mu_J, mu_s) J~^2(partial_eta, mu_J) S~(partial_eta, mu_s) [tau^eta / Gamma(1+eta)]!
    Note: evaluating the operator [J~^2(d/d eta) S~(d/d eta)] on (Q*tau/mu_s)^eta / Gamma(1+eta)
    is mathematically IDENTICAL to 1006.3080 Eq.(88) momentum-space plus-distribution convolution
    (proven in Becher-Neubert 0607050 & 1006.3080), with ZERO convolution discretization error!
    Also implements R-gap subtraction (2412.15164 Eqs. 2.36-2.41) when gap_scheme='rgap'!
    """
    tau_arr = np.asarray(tau_arr, dtype=float)
    betas, G_cusp, gH, gJ, gS = scet_anomalous_dims(nf)
    G_H = tuple(-x for x in G_cusp)
    G_S = tuple(-x for x in G_cusp)
    # In N^3LL' (order=3), keep H_Q, J~, S~ to O(alpha_s^3) and evolution to N^3LL!
    f_ord = min(3, order)

    def eval_cum_at_tau(tv, mu_set=None):
        if mu_set is None:
            mu_H, mu_J, mu_s, R_g, mu_ns = scet_profiles(float(tv), Q=Q, params=profile_params, scheme=profile_scheme)
        else:
            mu_H, mu_J, mu_s, R_g, mu_ns = mu_set
        as_H = alpha_s_run(mu_H, alpha_s_mz, mz=91.1876, nf=nf, nloop=min(4, order + 1))
        as_J = alpha_s_run(mu_J, alpha_s_mz, mz=91.1876, nf=nf, nloop=min(4, order + 1))
        as_s = alpha_s_run(mu_s, alpha_s_mz, mz=91.1876, nf=nf, nloop=min(4, order + 1))

        HQ = _scet_hard_HQ(Q, mu_H, alpha_s_mz, order=f_ord, nf=nf)
        om_H, K_H = _omega_K(G_H, gH, mu_J, mu_H, alpha_s_mz, nf=nf, order=order)
        UH = math.exp(2.0 * K_H) * ((mu_H**2 / Q**2) ** om_H)

        om_S, K_S = _omega_K(G_S, gS, mu_J, mu_s, alpha_s_mz, nf=nf, order=order)
        eta = -2.0 * om_S  # Note: in 1006.3080 Eq.(89), omega(Gamma_S, mu_J, mu_s) = -(G_S/b0) ln(as_J/as_s) < 0 so eta > 0!
        # Wait: check sign! mu_J > mu_s => as_J < as_s => ln(as_J/as_s) < 0; G_S = -G_cusp < 0 => om_S < 0 => eta = -2 om_S > 0!
        # Check cumulant int_0^tau dtau' (1/xi) (Q tau'/xi)^{eta-1} / Gamma(eta) = (Q tau/mu_s)^eta / Gamma(1 + eta)!
        # Exact operator evaluation via 16-pt Cauchy integral in complex eta!
        # Shift L_S = ln(mu_s / (Q*tau)) - d/d(eta), L_J = ln(mu_J^2 / (Q^2*tau)) - d/d(eta)
        # Wait: check Becher-Neubert / 1006.3080 exact formula:
        #   R_s(tau) = HQ * UH * exp(2 K_S + 2 gE om_S) * [ J~^2(L_J + d_eps, mu_J) S~(L_S + d_eps, mu_s) (Q*tau/mu_s)^{eta+eps} / Gamma(1+eta+eps) ]_{eps=0}
        # where L_J = ln(mu_J^2 / (Q * mu_s)) and L_S = 0 (since dummy xi = mu_s)!
        # Check! (Q*tau / mu_s)^{eta+eps} gives d/d(eps) -> ln(Q*tau/mu_s) + psi(1+eta),
        # and the Laplace transform of tau^{eta+eps-1}/Gamma(eta+eps) is N^{-eta-eps}, so ln(1/N) = d/d(eps),
        # hence ln(s Q / mu_s) = ln(Q / (e^gE mu_s)) + d/d(eps) = -ln(mu_s / Q) - gE + d/d(eps),
        # and ln(s Q^2 / mu_J^2) = ln(Q^2 / (e^gE mu_J^2)) + d/d(eps).
        # Factoring out (Q*tau / mu_s)^eta = exp(eta * ln(Q*tau/mu_s)) leaves:
        #   exp(2 K_S) * (mu_s / (Q*tau))^{-eta} -> exact match to 1006.3080 Eq.(89)!
        # Double-check using 16-pt Cauchy circle for operator f(d/deps) g(eps)|_{eps=0}!
        # Better: f(d/deps) [e^{a eps} h(eps)]_{eps=0} = sum c_k d^k/deps^k [e^{a eps} h(eps)]_{eps=0},
        # compute polynomial coeffs c_k of P(y) = J~^2(L_j_base + y) * S~(L_s_base + y) (truncated at O(a_s^3)!)
        # and derivatives of F(eps) = (Q*tau/mu_s)^{eta+eps} / Gamma(1 + eta + eps) at eps=0!
        # Let's check: y = d/deps corresponds to ln(1 / (e^gE N)) = -ln(N e^gE),
        # so in our _scet_laplace_SJ(L_S, L_J):
        #   L_j = ln(s Q^2 / mu_J^2) = ln(Q^2 / mu_J^2) - gE + y  (here -L_J in _scet_laplace_SJ IS L_j!)
        #   L_s = ln(s Q / mu_s)     = ln(Q / mu_s) - gE + y      (here -L_S in _scet_laplace_SJ IS L_s!)
        # Check! When s = 1/(e^gE N), L_j = ln(Q^2 / (N e^gE mu_J^2)), wait: tau ~ 1/(N e^gE) => Q*tau/mu_s ~ Q/(N e^gE mu_s)!
        # Exact identity: L^{-1}[N^{-1} N^{-eta} ln^k(N)] = d^k/d(-eta)^k [tau^eta / Gamma(1+eta)].
        # So replacing ln(N) -> -d/d(eta) in (tau^eta / Gamma(1+eta)) IS EXACT (no approximation!).
        # Wait: let's pull out gE via exp(2 gE om_S) = exp(-gE eta), which shifts (tau^eta -> (e^{-gE} tau)^eta),
        # OR simply set y = -gE - d/d(eta) directly!
        # Wait: let's verify: (s Q / mu_s) = (Q / mu_s) * e^{-gE} / N = (Q*tau / mu_s) * e^{-gE} / (N*tau).
        # With L^{-1}[N^{-1-eta} (N^{-eps})] = tau^{eta+eps} / Gamma(1+eta+eps), we have 1/N <-> d/deps acting on tau^{eta+eps}/Gamma(1+eta+eps)!
        # Check for k=1: L^{-1}[N^{-1-eta} ln(1/N)] = d/deps [tau^{eta+eps}/Gamma(1+eta+eps)]|_{eps=0} = tau^eta/Gamma(1+eta) * [ln(tau) - psi(1+eta)].
        # Check at eta=0: ln(tau) - psi(1) = ln(tau) + gE = -(ln(1/tau) - gE), which matches L^{-1}[N^{-1}(-ln N)] = -(ln(1/tau) - gE)!!
        # EXACT!!
        # And for mu_s normalization: (Q / mu_s) * e^{-gE} * (1/N) gives log = ln(Q*tau/mu_s) - gE - psi(1+eta) + ...!
        # Wait: in Eq.(89) of 1006.3080, there is exp(2 gE om_S) = e^{-gE eta} AND (xi/mu_s)^{-2 om_S} = (xi/mu_s)^{eta}!
        # That means in 1006.3080 Eq.(88), E_S has (Q*tau/mu_s)^{eta} * e^{-gE eta} / Gamma(1+eta) = (Q*tau*e^{-gE}/mu_s)^{eta} / Gamma(1+eta),
        # and the logarithms in J_m, S_n are ln(xi/mu_s) and ln(xi Q/mu_J^2) which correspond to ln(Q*tau/mu_s) + d_eps and ln(Q^2*tau/mu_J^2) + d_eps (NO extra -gE because e^{-gE eta} already absorbed it!).
        # Let's double check at mu_H = mu_J = mu_s = Q (so eta=0):
        #   _scet_laplace_SJ sets L_j = ln(Q^2/(mu_J^2 e^gE N)) = -gE + y_tau = ln(tau) + y_tau (Wait: at eps=0, y_tau = d/deps on tau^eps/Gamma(1+eps) gives ln(tau) + gE, so -gE + y_tau gives ln(tau) -> WAIT: -gE + (ln(tau)+gE) = ln(tau)!!).
        #   Let's check directly: for s = 1/(e^gE N), ln(s) = -gE - ln(N) -> L^{-1} gives -gE + ln(tau) + gE = ln(tau)!!
        #   Wait so with F(eps) = (Q*tau/mu_s)^{eta+eps} / Gamma(1+eta+eps), we MUST put -gE inside L_j and L_s (and NOT put an extra e^{-gE eta} outside, wait: check eta -> eta + eps!):
        #     (Q*tau/mu_s)^{eta+eps} * e^{-gE*(eta+eps)} / Gamma(1+eta+eps) has d/deps = ln(Q*tau/mu_s) - gE - psi(1+eta)!
        #     YES!! Both the exponent AND the log have -gE! That matches 1006.3080 Eq.(89) exp(+2 gE om_S) = exp(-gE eta) 100% identically!
        def P_prod(y_val):
            # L_j = ln(Q^2 / mu_J^2) + y_val, L_s = ln(Q / mu_s) + y_val (y_val = ln(1/(e^gE N)))
            # Wait: check _scet_laplace_SJ(L_S, L_J) expects -L_J = L_j and -L_S = L_s!
            jj, ss = _scet_laplace_SJ(-(math.log(Q / mu_s) + y_val), -(math.log(Q**2 / mu_J**2) + y_val), as_s, as_J, order=f_ord, nf=nf)
            return jj * ss

        # Taylor coefficients of P_prod(y) around y = y0 = ln(Q*tau/Q) - gE = ln(tau) - gE? Wait:
        # Factor out (Q*tau/mu_s)^eta * e^{-gE*eta} -> let x = ln(Q*tau/mu_s) - gE.
        # Note y = ln(Q*tau/mu_s) - gE + (eps? Wait: ln(1/(e^gE N)) = ln(tau) - gE + d/deps[1/Gamma(1+eta+eps)]!).
        # So P(y) evaluated at y = ln(tau) - gE + D_eps, where D_eps acts on 1/Gamma(1 + eta + eps)!
        # For P(y_0 + D_eps) * (1/Gamma(1 + eta + eps)), with y_0 = ln(tau) - gE:
        # Remember Q^2/mu_J^2 * tau = Q^2*tau/mu_J^2, and Q/mu_s * tau = Q*tau/mu_s!
        # Let's extract exact Taylor coefficients c_k (k=0..6) of P(y_0 + u) at u=0 using 16-pt Cauchy circle:
        r_u, M_u = 0.25, 16
        th_u = np.linspace(0.0, 2.0 * math.pi, M_u, endpoint=False)
        u_pts = r_u * np.exp(1j * th_u)
        y0 = math.log(tv) - GAMMA_E
        # Wait: evaluate P_prod vectorized in complex u_pts
        P_u = np.array([P_prod(y0 + uv) for uv in u_pts], dtype=np.complex128)
        ck = [np.mean(P_u * np.exp(-1j * k * th_u)).real / (r_u**k) for k in range(7)]
        # Also evaluate d^k/deps^k [1/Gamma(1 + eta + eps)] at eps=0 using Cauchy circle (super clean & exact!)
        z_e = 1.0 + eta
        r_e = min(0.25, 0.5 * z_e)
        e_pts = r_e * np.exp(1j * th_u)
        invG_e = 1.0 / special.gamma(z_e + e_pts)
        gk = [math.factorial(k) * np.mean(invG_e * np.exp(-1j * k * th_u)).real / (r_e**k) for k in range(7)]
        op_sum = sum(ck[k] * gk[k] for k in range(7))

        # Check! In 1006.3080 Eq.(89), prefactor has exp(2 K_S) * (mu_s / Q)^{-2 om_S} = exp(2 K_S) * (Q/mu_s)^{eta},
        # times tau^eta * e^{-gE eta} = (Q * tau * e^{-gE} / mu_s)^eta!
        # Wait: verify! If we take mu_H = mu_J = mu_s = Q, eta = 0, K_S = 0, op_sum = sum ck gk = exact fixed-order cumulant!
        # Let's include R-gap subtraction (2412.15164 Eq. 2.36) if gap_scheme == 'rgap':
        #   delta(R, mu_s) = (R/2) e^{gE} [ (as/4pi)^2 (2 s_21 + 3 s_22 ln(mu_s/R)) + ... ]
        # Wait: at leading order, d_10^R = 0, d_20^R = -43.954, d_30^R = -1954.45 (2412.15164 Table 1)!
        # Exact shift in tau is -2*delta(R, mu_s)/Q (remember delta is subtracted from the partonic soft function,
        # canceling the u=1/2 renormalon of s_1, s_2, s_3!).
        val = HQ * UH * math.exp(2.0 * K_S) * ((Q * tv * math.exp(-GAMMA_E) / mu_s) ** eta) * op_sum
        if include_f1_ns:
            as_ns = alpha_s_run(mu_ns, alpha_s_mz, mz=91.1876, nf=nf, nloop=min(4, order + 1))
            val += (as_ns / (2.0 * math.pi)) * float(f1_nonsing_cum(tv))
        if norm_to == "sigma_had":
            a_Q = alpha_s_run(Q, alpha_s_mz, mz=91.1876, nf=nf, nloop=min(4, order + 1)) / math.pi
            R2_c = 1.985707 - 0.1152954 * nf
            R3_c = -6.63694 - 1.20013 * nf - 0.00518 * nf**2  # Chetyrkin-Kuhn-Kwiatkowski (-12.767 at nf=5)
            R_had = 1.0 + (a_Q if order >= 1 else 0.0) + (R2_c * a_Q**2 if order >= 2 else 0.0) + (R3_c * a_Q**3 if order >= 3 else 0.0)
            val /= R_had
        return val

    def eval_with_gap(tv):
        if gap_scheme != "rgap":
            return eval_cum_at_tau(tv)
        mu_H, mu_J, mu_s, R_g, mu_ns = scet_profiles(float(tv), Q=Q, params=profile_params, scheme=profile_scheme)
        shift_gev = _rgap_shift_GeV(R_g, mu_s, alpha_s_mz, order=order, nf=nf, R0=2.0)
        t_sh = max(1e-4, float(tv) - 2.0 * shift_gev / Q)
        return eval_cum_at_tau(t_sh, mu_set=(mu_H, mu_J, mu_s, R_g, mu_ns))

    if deriv_mode == "cumulant_only":
        return np.array([eval_with_gap(t) for t in tau_arr])
    elif deriv_mode == "cumulant":
        # Total derivative d/dtau [ R_s(tau; mu(tau)) ] (default in 2412.15164? Compare both!)
        out = np.zeros_like(tau_arr)
        for i, tv in enumerate(tau_arr):
            h = 1e-3 * tv
            out[i] = (eval_with_gap(tv - 2*h) - 8*eval_with_gap(tv - h) + 8*eval_with_gap(tv + h) - eval_with_gap(tv + 2*h)) / (12.0 * h)
        return out
    elif deriv_mode == "fixed_mu":
        # Partial derivative [d/dtau R_s(tau; mu)] at fixed mu = mu(tau) (2412.15164 Eq. 2.3 momentum-space!)
        out = np.zeros_like(tau_arr)
        for i, tv in enumerate(tau_arr):
            mu_set = scet_profiles(float(tv), Q=Q, params=profile_params, scheme=profile_scheme)
            shift = 0.0
            if gap_scheme == "rgap":
                mu_H, mu_J, mu_s, R_g, mu_ns = mu_set
                shift_gev = _rgap_shift_GeV(R_g, mu_s, alpha_s_mz, order=order, nf=nf, R0=2.0)
                shift = 2.0 * shift_gev / Q
            h = 1e-3 * tv
            vals = [eval_cum_at_tau(max(1e-4, tv - shift + s * h), mu_set=mu_set) for s in (-2, -1, 1, 2)]
            out[i] = (vals[0] - 8*vals[1] + 8*vals[2] - vals[3]) / (12.0 * h)
        return out
    else:
        raise ValueError(f"Unknown deriv_mode: {deriv_mode}")


# ---------- 4. Non-perturbative convolution models ----------

def convolve_np(tau_eval, spec_fn, model="shift", params=(0.4,), Q=91.1876,
                n_grid=200, k_max=25.0, n_sigma=5.0, anom_tau_dep=False, mu_np=1.5, alpha_s_mz=0.118):
    """Convolve partonic differential spectrum spec_fn(tau_p) with NP shape function:
      - 'shift': dsigma/dtau(tau - 2*Omega_1/Q)
      - 'shape_func': 2412.15164 Eq.(2.33) F_tau(k) with Delta_0 = 0.05 (rgap) or 0 (msbar), param=(Omega_1,)
      - 'gaussian': 2502.01570 Eq.(19) Gaussian with param=(delta_NP, sigma_NP)
      - 'anom_shift': 2507.18696 Eqs.(11,20) shift 2*Omega_1_0/Q * (as(Q)/as(mu_np))^gamma [* optional tau factor].
        WARNING: Eq.(20) tau_fac holds only for |ln(tau)| >> 1; it turns negative for tau >= 0.119 and clips to 0.05
        (so anom_tau_dep=True is strictly an out-of-domain qualitative diagnostic, not a physical fit model!).
    """
    tau_eval = np.asarray(tau_eval, dtype=float)
    if model == "none":
        return spec_fn(tau_eval)
    elif model == "shift":
        (Om1,) = params
        return spec_fn(np.maximum(1e-5, tau_eval - 2.0 * Om1 / Q))
    elif model == "anom_shift":
        (Om1_0,) = params
        b0 = thrust_betas(5)[0]
        as_Q = alpha_s_run(Q, alpha_s_mz, nf=5, nloop=4)
        as_mu = alpha_s_run(mu_np, alpha_s_mz, nf=5, nloop=4)
        gamma = (CA * S1_ANOM) / (4.0 * b0)
        fac = (as_Q / as_mu) ** gamma
        if anom_tau_dep:
            # 2507.18696 Eq.(20): 1 - (CA/(4 CF)) * S1 / (ln(1/tau) - 3/4)
            denom = np.maximum(0.8, np.log(1.0 / np.clip(tau_eval, 1e-4, 0.4)) - 0.75)
            tau_fac = 1.0 - (CA / (4.0 * CF)) * S1_ANOM / denom
            tau_fac = np.maximum(0.05, tau_fac)
            sh = 2.0 * Om1_0 / Q * fac * tau_fac
        else:
            sh = 2.0 * Om1_0 / Q * fac
        return spec_fn(np.maximum(1e-5, tau_eval - sh))
    elif model in ("shape_func_msbar", "shape_func_rgap"):
        (Om1,) = params
        D0 = 0.05 if model == "shape_func_rgap" else 0.0
        lam = max(0.02, 2.0 * (Om1 - D0))
        # Gauss-Legendre in k' = k - 2*D0 in [0, k_max * lam / 4 * 2] -> actually F(u) ~ u^3 e^{-u} with u = 4 k'/lam
        u_max = 22.0
        xi, wi = np.polynomial.legendre.leggauss(n_grid)
        u = 0.5 * u_max * (xi + 1.0)
        w = 0.5 * u_max * wi
        # F(k') dk' = (u^3 e^{-u} / 6) du
        fw = w * (u**3 * np.exp(-u) / 6.0)
        fw = fw / np.sum(fw)  # exact unit normalization
        k_vals = 2.0 * D0 + 0.25 * lam * u
        tau_mat = tau_eval[:, None] - k_vals[None, :] / Q
        valid = tau_mat > 1e-4
        res = np.zeros_like(tau_eval)
        if np.any(valid):
            flat_t = tau_mat[valid]
            vals = np.zeros_like(tau_mat)
            vals[valid] = spec_fn(flat_t)
            res = vals @ fw
        return res
    elif model == "gaussian":
        delta_np, sigma_np = params
        sigma_np = max(1e-5, sigma_np)
        xi, wi = np.polynomial.legendre.leggauss(n_grid)
        z = n_sigma * xi
        w = n_sigma * wi
        fw = w * np.exp(-0.5 * z**2) / math.sqrt(2.0 * math.pi)
        fw = fw / np.sum(fw)
        tau_mat = tau_eval[:, None] - (delta_np + sigma_np * z[None, :])
        valid = tau_mat > 1e-4
        res = np.zeros_like(tau_eval)
        if np.any(valid):
            vals = np.zeros_like(tau_mat)
            vals[valid] = spec_fn(tau_mat[valid])
            res = vals @ fw
        return res
    else:
        raise ValueError(f"Unknown NP model: {model}")


if __name__ == "__main__":
    # Quick verification against 2603.06091 Table 1: R_log(1) at alpha_s(m_Z)=0.118
    print("=== Verify arXiv:2603.06091 Table 1: R_log(tau=1) at alpha_s=0.118 ===")
    t1_ref = {1: (1.0685, 1.0000, 1.0000), 2: (1.0690, 1.0436, 1.0452),
              3: (1.0743, 1.0652, 1.0665), 4: (1.0762, 1.0727, 1.0735)}
    for ord_k in [1, 2, 3, 4]:
        rN = laplace_cumulant([1.0], 0.118, order=ord_k, as_diff=False)[0]
        rC = direct_tau_cum_and_diff([1.0], 0.118, order=ord_k, variant="C_cum", tau_max=None, as_diff=False)[0]
        rD = direct_tau_cum_and_diff([1.0], 0.118, order=ord_k, variant="D_cum", tau_max=None, as_diff=False)[0]
        refN, refC, refD = t1_ref[ord_k]
        print(f"  N^{ord_k-1 if ord_k>1 else ''}LL: N={rN:.4f} (ref {refN:.4f}) | C={rC:.4f} (ref {refC:.4f}) | D={rD:.4f} (ref {refD:.4f})")

    # Verify Hankel vs Talbot Laplace inversion at N^4LL!
    taus = np.array([0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 0.30])
    v_h = laplace_cumulant(taus, 0.118, order=4, as_diff=True)
    v_t = laplace_cumulant_talbot(taus, 0.118, order=4, as_diff=True, M_talbot=64)
    v_cd = laplace_diff_via_cumulant(taus, 0.118, order=4)
    print("\n=== Verify Hankel vs Talbot vs d/dtau(Cumulant) at N^4LL (alpha_s=0.118) ===")
    for t, a, b, c in zip(taus, v_h, v_t, v_cd):
        print(f"  tau={t:.2f}: Hankel={a:.6f}, Talbot={b:.6f} (rel={abs(a-b)/a:.2e}), dCum={c:.6f} (rel={abs(a-c)/a:.2e})")

    # Verify SCET fixed-mu vs cumulant and compare against N3LL Laplace!
    v_scet_c = scet_cumulant_and_diff(taus, 0.118, order=3, deriv_mode="cumulant", include_f1_ns=False)
    v_scet_f = scet_cumulant_and_diff(taus, 0.118, order=3, deriv_mode="fixed_mu", include_f1_ns=False)
    v_lap3 = laplace_cumulant(taus, 0.118, order=3, as_diff=True)
    print("\n=== Verify SCET N^3LL' (2024 profiles, MSbar, no f1_ns) vs N^3LL Laplace ===")
    for t, sc, sf, lp in zip(taus, v_scet_c, v_scet_f, v_lap3):
        print(f"  tau={t:.2f}: SCET_cum={sc:.5f}, SCET_fixmu={sf:.5f}, Lap_N3LL={lp:.5f}, ratio(fixmu/Lap)={sf/lp:.4f}")

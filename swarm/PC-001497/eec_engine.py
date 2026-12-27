#!/usr/bin/env python3
"""
Exact N^3LL + NNLO back-to-back EEC resummation engine in impact-parameter b-space.

Implements:
- arXiv:2403.04077 (Aglietti & Ferrera 2024): Eqs. (25-28) g_1..g_4, Eqs. (42-51)
  A_1..A_4, B_1..B_3, H_1..H_3, Eqs. (75-77) unitarized finite remainders A_fin, B_fin, C_fin.
- arXiv:2603.19162 (Aglietti, Ferrera, Rossi 2026): Eqs. (4-17) b_* prescription
  (b_max = b_0 = 2 exp(-gamma_E) GeV^-1), dispersive f(b) = f_1 b + f_2 b^2,
  and Collins-Soper evolution kernel g_K(b; g_0).
- Alternative NP models for controlled single-energy degeneracy study:
  * Single linear 1/Q shift in b-space: f(b) = f_1 b (f_2 = 0, g_0 = 0).
  * 2-parameter DMW dispersive model: f(b) = f_1 b + f_2 b^2 (g_0 = 0).
  * Anomalous-scaling linear PC (arXiv:2507.18696 Eqs. 11, 20; arXiv:2604.11967):
    f_1(Q) = f_1_ref * (alpha_s(Q)/alpha_s(mu_np))^{C_A S_1 / beta_0^{4}}
    and optional z-dependent 3-parton logarithmic modulation
    (1 - (C_A / (4 C_F)) * S_1 / (ln(1/(1-z)) - 3/4)) [clamped/regularized away from pole].
- Exact 1-4 loop QCD running coupling alpha_s(mu) via RK4 integration of the beta function.
- Exact Hankel/Bessel J_0 inversion via vectorized adaptive Gauss-Legendre panels
  (with configurable cutoff and panel density for convergence testing), plus
  scipy.integrate.quad cross-check.
"""
import math
import numpy as np
from scipy import special, integrate

# QCD constants (SU(3))
CA = 3.0
CF = 4.0 / 3.0
NC = 3.0
TF = 0.5
GAMMA_E = 0.5772156649015328606
B0_CONST = 2.0 * math.exp(-GAMMA_E)  # ~1.1229189671337703
Z2 = math.pi**2 / 6.0
Z3 = 1.2020569031595942854
Z4 = math.pi**4 / 90.0
Z5 = 1.0369277551433699263
Z6 = math.pi**6 / 945.0
S1_ANOM = 8.0 * (1.0 - math.log(2.0))  # ~2.4548225555204376 from arXiv:2507.18696


def qcd_betas(nf=5):
    """beta_0..beta_3 in powers of a_s = alpha_s / pi:
       d a_s / d ln(mu^2) = -beta_0 a_s^2 - beta_1 a_s^3 - ..."""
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
    return b0, b1, b2, b3


def alpha_s_run(mu, alpha_s_mz, mz=91.1876, nf=5, nloop=4, nsteps=64):
    """Run alpha_s(mu) from mz using RK4 in t = ln(mu^2 / mz^2)."""
    betas = qcd_betas(nf)[:nloop]
    a = alpha_s_mz / math.pi
    t_tot = 2.0 * math.log(mu / mz)
    if t_tot == 0.0:
        return alpha_s_mz
    h = t_tot / nsteps

    def rhs(x):
        s = 0.0
        p = x * x
        for b in betas:
            s -= b * p
            p *= x
        return s

    for _ in range(nsteps):
        k1 = rhs(a)
        k2 = rhs(a + 0.5 * h * k1)
        k3 = rhs(a + 0.5 * h * k2)
        k4 = rhs(a + h * k3)
        a += (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if a <= 0 or a > 2.0:
            return float("nan")
    return a * math.pi


def alpha_s_vec(mu_arr, alpha_s_mz, mz=91.1876, nf=5, nloop=4, nsteps=64):
    """Vectorized running alpha_s(mu) for array of scales mu_arr (same nf)."""
    betas = qcd_betas(nf)[:nloop]
    mu_arr = np.asarray(mu_arr, dtype=float)
    a = np.full_like(mu_arr, alpha_s_mz / math.pi, dtype=float)
    t_tot = 2.0 * np.log(mu_arr / mz)
    h = t_tot / nsteps

    def rhs(x):
        s = np.zeros_like(x)
        p = x * x
        for b in betas:
            s -= b * p
            p = p * x
        return s

    for _ in range(nsteps):
        k1 = rhs(a)
        k2 = rhs(a + 0.5 * h * k1)
        k3 = rhs(a + 0.5 * h * k2)
        k4 = rhs(a + h * k3)
        a = a + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return a * math.pi


def eec_coeffs(nf=5):
    """Exact coefficients A_1..A_4, B_1..B_3, H_1..H_3 from arXiv:2403.04077 Eqs.(42-51)."""
    dFF3 = (NC**2 - 4.0) * (NC**2 - 1.0) / NC
    dFF4_Nc = (NC**4 - 6.0 * NC**2 + 18.0) * (NC**2 - 1.0) / (96.0 * NC**3)
    dFA4_Nc = (NC**2 + 6.0) * (NC**2 - 1.0) / 48.0
    # Z-pole vector-axial charge factor: NFV is small singlet axial-vector;
    # for pure photon exchange at nf=5, sum e_f / e_q ~ 1/3 / e_q; for Z pole it vanishes
    # in pure vector average if omitted (standard small ~0.1% correction). Set 0 by default
    # and document; note H_3 has d_FF^(3)*N_FV/N_c * (0.044).
    NFV = 0.0

    A1 = CF
    A2 = CF * (CA * (67.0 / 36.0 - Z2 / 2.0) - (5.0 / 18.0) * nf)
    A3 = CF * (
        CA**2 * (15503.0 / 2592.0 - (67.0 / 36.0) * Z2 + (11.0 / 8.0) * Z4 - (11.0 / 4.0) * Z3)
        + CA * nf * (-2051.0 / 1296.0 + (5.0 / 18.0) * Z2)
        + CF * nf * (-55.0 / 96.0 + Z3 / 2.0)
        + (25.0 / 324.0) * nf**2
    )
    A4 = (
        CF * (
            CA**3 * (-Z3**2 / 16.0 + (33.0 / 16.0) * Z2 * Z3 - (16475.0 / 864.0) * Z3
                     - (6613.0 / 864.0) * Z2 + (1859.0 / 384.0) * Z4 + (1925.0 / 288.0) * Z5
                     - (313.0 / 96.0) * Z6 + 4520317.0 / 186624.0)
            + CA**2 * nf * (Z2 * Z3 / 8.0 + (1757.0 / 864.0) * Z2 + (689.0 / 288.0) * Z3
                            - (11.0 / 96.0) * Z4 - (85.0 / 144.0) * Z5 - 571387.0 / 62208.0)
            + CA * CF * nf * (-Z2 * Z3 / 2.0 + (55.0 / 96.0) * Z2 + 3.5 * Z3
                              + (5.0 / 8.0) * Z5 - 100225.0 / 20736.0)
            + CA * nf**2 * (-(47.0 / 432.0) * Z2 + (31.0 / 144.0) * Z3
                            - (3.0 / 32.0) * Z4 + 58045.0 / 62208.0)
            + CF**2 * nf * ((37.0 / 48.0) * Z3 - 1.25 * Z5 + 143.0 / 576.0)
            + CF * nf**2 * (7001.0 / 10368.0 - (13.0 / 24.0) * Z3)
            - (Z3 / 54.0 + 125.0 / 5832.0) * nf**3
        )
        + (Z2 - Z3 / 3.0 - (5.0 / 3.0) * Z5) * nf * dFF4_Nc
        + (-1.5 * Z3**2 + Z3 / 6.0 - Z2 / 2.0 + (55.0 / 12.0) * Z5 - (31.0 / 8.0) * Z6) * dFA4_Nc
    )

    B1 = -1.5 * CF
    B2 = CF * (
        CA * (-35.0 / 16.0 + (11.0 / 4.0) * Z2 + 1.5 * Z3)
        + CF * (-3.0 / 16.0 + 1.5 * Z2 - 3.0 * Z3)
        + nf * (3.0 / 8.0 - Z2 / 2.0)
    )
    B3 = CF * (
        CA * nf * (-(377.0 / 72.0) * Z2 - (7.0 / 12.0) * Z3 + (7.0 / 12.0) * Z4 + 707.0 / 432.0)
        + CA * CF * (-0.5 * Z2 * Z3 + (161.0 / 48.0) * Z2 + (49.0 / 6.0) * Z3
                     - (413.0 / 48.0) * Z4 - 3.75 * Z5 - 97.0 / 144.0)
        + CA**2 * ((1105.0 / 72.0) * Z2 + (17.0 / 12.0) * Z3 - (163.0 / 48.0) * Z4
                   - 1.25 * Z5 - 4241.0 / 864.0)
        + CF * nf * (-(2.0 / 3.0) * Z2 - (5.0 / 3.0) * Z3 + (31.0 / 24.0) * Z4 + 505.0 / 576.0)
        + nf**2 * ((7.0 / 18.0) * Z2 + Z3 / 6.0 - 49.0 / 432.0)
        + CF**2 * (Z2 * Z3 - (9.0 / 16.0) * Z2 - (17.0 / 8.0) * Z3
                   - 4.5 * Z4 + 7.5 * Z5 - 29.0 / 64.0)
    )

    H1 = -CF * (11.0 / 4.0 + Z2)
    H2 = CF * (
        CA * (-2635.0 / 288.0 - (13.0 / 9.0) * Z2 - Z4 + (82.0 / 9.0) * Z3)
        + CF * (371.0 / 96.0 + (55.0 / 8.0) * Z2 + 6.0 * Z4 - 13.0 * Z3)
        + nf * (215.0 / 144.0 + Z2 / 9.0 - Z3 / 9.0)
    )
    H3 = CF * (
        CA**2 * (-(437.0 / 72.0) * Z2 * Z3 - (701.0 / 2592.0) * Z2 - 1.75 * Z3**2
                 + (157393.0 / 2592.0) * Z3 + (3815.0 / 576.0) * Z4 - (625.0 / 24.0) * Z5
                 + (59.0 / 32.0) * Z6 - 493351.0 / 10368.0)
        + CA * nf * ((73.0 / 36.0) * Z2 * Z3 - (2257.0 / 1296.0) * Z2 - (6113.0 / 648.0) * Z3
                     - (145.0 / 144.0) * Z4 + (25.0 / 12.0) * Z5 + 19453.0 / 1296.0)
        + CA * CF * (-(127.0 / 36.0) * Z2 * Z3 + (1601.0 / 48.0) * Z2 + 5.0 * Z3**2
                     - (4103.0 / 48.0) * Z3 + (299.0 / 36.0) * Z4 + (121.0 / 12.0) * Z5
                     + (11.0 / 16.0) * Z6 + 26945.0 / 864.0)
        + CF**2 * (22.0 * Z2 * Z3 - (1553.0 / 96.0) * Z2 - (14.0 / 3.0) * Z3**2
                   + (1111.0 / 48.0) * Z3 - (385.0 / 8.0) * Z4 + (125.0 / 3.0) * Z5
                   - 21.0 * Z6 - 2353.0 / 384.0)
        + CF * nf * (-(55.0 / 18.0) * Z2 * Z3 - (1207.0 / 288.0) * Z2 + (809.0 / 72.0) * Z3
                     + (29.0 / 144.0) * Z4 - (8.0 / 3.0) * Z5 - 10213.0 / 3456.0)
        + nf**2 * ((181.0 / 648.0) * Z2 - (25.0 / 324.0) * Z3 - Z4 / 18.0 - 715.0 / 648.0)
    ) + (dFF3 * NFV / NC) * ((19.0 / 96.0) * Z3 - (5.0 / 12.0) * Z5 + 1.0 / 192.0 + (5.0 / 32.0) * Z2 - Z4 / 64.0)

    return dict(A1=A1, A2=A2, A3=A3, A4=A4, B1=B1, B2=B2, B3=B3, H1=H1, H2=H2, H3=H3)


def eec_g_funcs(lam, Lq, order=3, nf=5, Lq_res=0.0):
    """Return exponent Ltilde*g1 + g2 + a_s*g3 + a_s^2*g4 from arXiv:2403.04077 Eqs.(25-28).
    Here lam = (alpha_s(mu_R)/pi)*beta_0*Ltilde, Lq = ln(mu_Q^2 / mu_R^2),
    and Lq_res = ln(Q^2 / mu_Q^2) shifts B_k -> B_k + A_k * Lq_res (Eq. 15).
    """
    b0, b1, b2, b3 = qcd_betas(nf)
    c = eec_coeffs(nf)
    A1, A2, A3, A4 = c["A1"], c["A2"], c["A3"], c["A4"]
    B1 = c["B1"] + A1 * Lq_res
    B2 = c["B2"] + A2 * Lq_res
    B3 = c["B3"] + A3 * Lq_res

    lm = np.asarray(lam, dtype=float)
    om = 1.0 - lm
    ln_om = np.log(om)
    # Safe small-lam limit for g1
    g1 = np.where(
        np.abs(lm) < 1e-8,
        (A1 / b0) * (-0.5 * lm - lm**2 / 3.0 - lm**3 / 4.0 - lm**4 / 5.0),
        (A1 / b0) * (lm + ln_om) / lm,
    )
    if order == 0:
        return g1, 0.0, 0.0, 0.0

    g2 = (
        -(A2 / b0**2) * (lm / om + ln_om)
        + (B1 / b0) * ln_om
        + (A1 * b1 / b0**3) * (lm / om + 0.5 * ln_om**2 + ln_om / om)
        + (A1 / b0) * (lm / om + ln_om) * Lq
    )
    if order == 1:
        return g1, g2, 0.0, 0.0

    g3 = (
        -(A3 / (2.0 * b0**2)) * (lm / om) ** 2
        - (B2 / b0) * (lm / om)
        - (A2 * b1 / (2.0 * b0**3)) * (lm * (2.0 - 3.0 * lm) + 2.0 * (1.0 - 2.0 * lm) * ln_om) / om**2
        + (A1 * b2 / (2.0 * b0**3)) * (lm * (2.0 - 3.0 * lm) / om**2 + 2.0 * ln_om)
        + (B1 * b1 / b0**2) * (lm + ln_om) / om
        + (A1 * b1**2 / (2.0 * b0**4)) * (lm**2 + (1.0 - 2.0 * lm) * ln_om**2 + 2.0 * lm * om * ln_om) / om**2
        - 0.5 * A1 * (lm / om) ** 2 * Lq**2
        + ((A2 / b0) * (lm / om) ** 2 + B1 * (lm / om) + (A1 * b1 / b0**2) * ((1.0 - 2.0 * lm) * ln_om + lm * om) / om**2) * Lq
    )
    if order == 2:
        return g1, g2, g3, 0.0

    g4 = (
        -(A4 / (6.0 * b0**2)) * lm**2 * (3.0 - lm) / om**3
        - (B3 / (2.0 * b0)) * lm * (2.0 - lm) / om**2
        + (B2 * b1 / (2.0 * b0**2)) * (2.0 * ln_om + lm * (2.0 - lm)) / om**2
        - (A3 * b1 / (12.0 * b0**3)) * (lm * (5.0 * lm**2 - 15.0 * lm + 6.0) + 6.0 * (1.0 - 3.0 * lm) * ln_om) / om**3
        - (2.0 * A2 * b2 / (3.0 * b0**3)) * (lm / om) ** 3
        + (A2 * b1**2 / (12.0 * b0**4)) * (lm * (11.0 * lm**2 - 9.0 * lm + 6.0) + 6.0 * (1.0 - 3.0 * lm) * ln_om**2 + 6.0 * om * ln_om) / om**3
        + (A1 * b3 / (12.0 * b0**3)) * (lm * (7.0 * lm**2 - 15.0 * lm + 6.0) / om**3 + 6.0 * ln_om)
        - (A1 * b1**3 / (6.0 * b0**5)) * (lm**3 + 3.0 * lm**2 * (1.0 + lm) * ln_om + 3.0 * lm * ln_om**2 + (1.0 - 3.0 * lm) * ln_om**3) / om**3
        - (A1 * b1 * b2 / (12.0 * b0**4)) * (lm * (5.0 * lm**2 - 15.0 * lm + 6.0) - 6.0 * (2.0 * lm**3 - 2.0 * lm**2 + 3.0 * lm - 1.0) * ln_om) / om**3
        - (B1 * b2 / (2.0 * b0**2)) * (lm / om) ** 2
        + (B1 * b1**2 / (2.0 * b0**3)) * (lm**2 - ln_om**2) / om**2
        + (A1 * b0 / 6.0) * lm**2 * (3.0 - lm) / om**3 * Lq**3
        - (0.5 * A2 * lm**2 * (3.0 - lm) / om**3 + (A1 * b1 / (2.0 * b0)) * (lm + (1.0 - 3.0 * lm) * ln_om) / om**3 + 0.5 * B1 * b0 * lm * (2.0 - lm) / om**2) * Lq**2
        + ((A3 / (2.0 * b0)) * lm**2 * (3.0 - lm) / om**3 + B2 * lm * (2.0 - lm) / om**2
           + (A2 * b1 / (2.0 * b0**2)) * (2.0 * (1.0 - 3.0 * lm) * ln_om + lm * (lm**2 - 3.0 * lm + 2.0)) / om**3
           + (A1 * b2 / (2.0 * b0**2)) * lm**2 * (1.0 + lm) / om**3
           - (A1 * b1**2 / (2.0 * b0**3)) * (lm**2 * (1.0 + lm) + (1.0 - 3.0 * lm) * ln_om**2 + 2.0 * lm * ln_om) / om**3
           - (B1 * b1 / b0) * ln_om / om**2) * Lq
    )
    return g1, g2, g3, g4


def eec_hard_factor(a_s, mu_R, mu_Q, Q, order=3, nf=5):
    """Hard factor H(a_s(mu_R)) up to O(a_s^order) with mu_R, mu_Q dependence."""
    c = eec_coeffs(nf)
    b0, b1, _, _ = qcd_betas(nf)
    H1, H2, H3 = c["H1"], c["H2"], c["H3"]
    A1, A2, A3, B1, B2, B3 = c["A1"], c["A2"], c["A3"], c["B1"], c["B2"], c["B3"]
    Lr = math.log(Q**2 / mu_R**2)
    Lq = math.log(Q**2 / mu_Q**2)
    # Using exact RG evolution of H(Q, mu_Q) from Q to mu_Q (note 2403.04077 Eq.14, at mu_Q=Q it's just H(a_s(Q)))
    # Shift H(a_s(mu_Q)) to a_s(mu_R): a_Q = a_R (1 - b0 Lrq a_R + (b0^2 Lrq^2 - b1 Lrq) a_R^2)
    # Plus shift from mu_Q != Q in exponent: -0.5 A1 Lq^2 - B1 Lq etc.
    Lrq = math.log(mu_Q**2 / mu_R**2)
    H1_eff = H1 - 0.5 * A1 * Lq**2 - B1 * Lq
    # For order >= 2, include beta running of H1 and Q/mu_Q terms (exact from expanding S(mu_Q)*H(mu_Q) = const)
    # At central mu_R = mu_Q = Q, Lq = Lrq = 0 exactly.
    if Lq == 0.0:
        H2_eff = H2 - b0 * H1 * Lrq
        H3_eff = H3 - 2.0 * b0 * H2 * Lrq + (b0**2 * Lrq**2 - b1 * Lrq) * H1
    else:
        # Exact shift: H_tilde(mu_Q) = H(Q) * exp[ int_{mu_Q}^Q dq^2/q^2 (A(a_s(q)) ln(Q^2/q^2) + B(a_s(q))) ]
        # Expand to O(a_s^3) in a_s(mu_Q)
        # Let a = a_s(mu_Q); a_s(q^2) with t=ln(Q^2/q^2) from 0 to Lq:
        #   a_s(q^2) = a (1 + b0 (Lq-t) a + (b0^2 (Lq-t)^2 + b1 (Lq-t)) a^2)
        # Exact integral of (A1 a_s + A2 a_s^2 + A3 a_s^3) * t + (B1 a_s + B2 a_s^2 + B3 a_s^3) dt from 0 to Lq,
        # with u = Lq - t and a_s(q^2) = a * (1 - b0*u*a + (b0^2*u^2 - b1*u)*a^2):
        I1 = 0.5 * A1 * Lq**2 + B1 * Lq
        I2 = (-A1 * b0 * Lq**3 / 6.0 + 0.5 * (A2 - B1 * b0) * Lq**2 + B2 * Lq)
        I3 = (A1 * b0**2 * Lq**4 / 12.0
              + (-A1 * b1 - 2.0 * A2 * b0 + 2.0 * B1 * b0**2) * Lq**3 / 6.0
              + 0.5 * (A3 - 2.0 * B2 * b0 - B1 * b1) * Lq**2 + B3 * Lq)
        # Remember S(b, Q) has -int_{b0^2/b^2}^{mu_Q^2}, so full -int_{b0^2/b^2}^{Q^2} = -int^{mu_Q^2} - int_{mu_Q^2}^{Q^2}!
        # So H_eff multiplies exp(-I)!
        # a_s(Q) in terms of a = a_s(mu_Q):
        #   a_Q = a (1 - b0 Lq a + (b0^2 Lq^2 - b1 Lq) a^2)
        h1_q = H1 - I1
        h2_q = H2 - b0 * H1 * Lq - H1 * I1 + 0.5 * I1**2 - I2
        h3_q = (H3 - 2.0 * b0 * H2 * Lq + (b0**2 * Lq**2 - b1 * Lq) * H1
                - (H2 - b0 * H1 * Lq) * I1 + H1 * (0.5 * I1**2 - I2)
                - I1**3 / 6.0 + I1 * I2 - I3)
        # Now expand a_s(mu_Q) in terms of a_s(mu_R) using Lrq = ln(mu_Q^2/mu_R^2)
        H1_eff = h1_q
        H2_eff = h2_q - b0 * h1_q * Lrq
        H3_eff = h3_q - 2.0 * b0 * h2_q * Lrq + (b0**2 * Lrq**2 - b1 * Lrq) * h1_q

    res = 1.0
    if order >= 1:
        res += a_s * H1_eff
    if order >= 2:
        res += a_s**2 * H2_eff
    if order >= 3:
        res += a_s**3 * H3_eff
    return res


def _eec_fin_abc(z):
    """Unitarized finite remainder basis functions A_t(z), B_t(z), C_t(z) from arXiv:2403.04077 Eqs.(75-77)."""
    z = np.asarray(z, dtype=float)
    ln1z = np.log(1.0 - z)
    lnz = np.log(z)
    A_t = (8.33 - 12.43 / z) * ln1z - 11.48 + 2.97 * z + 1.05 * z**2 - 0.36 * z**3 + 0.80 * z**4 + 0.5 / z
    B_t = (
        2.08 * ln1z**3 + 13.42 * ln1z**2 + 38.28 * ln1z + 1.66
        + 40.02 * z + 6.19 * z**2 + 1.35 * z**3 + 2.11 * z**4
        - 0.57 * lnz + 4.59256 / z - 0.720833 * lnz / z
    )
    C_t = (
        15.0 * ln1z**5 + 130.0 * ln1z**4 + 408.0 * ln1z**3 + 548.0 * ln1z**2
        + 304.0 * ln1z + 138.0
        + 0.70545 * lnz**2 / z - 15.494 * lnz / z + 39.568 / z
    )
    return A_t, B_t, C_t


def _combine_fin_abc(A_t, B_t, C_t, a_s, order=3, nf=5, mu_R=None, Q=None):
    """Combine A_t, B_t, C_t with running alpha_s(mu_R) -> alpha_s(Q) up to O(a_s^order)."""
    if mu_R is not None and Q is not None and mu_R != Q:
        b0, b1, _, _ = qcd_betas(nf)
        L = math.log(Q**2 / mu_R**2)
        res = np.zeros_like(A_t, dtype=float)
        if order >= 1:
            res = res + a_s * A_t
        if order >= 2:
            res = res + a_s**2 * (B_t - b0 * L * A_t)
        if order >= 3:
            res = res + a_s**3 * (C_t - 2.0 * b0 * L * B_t + (b0**2 * L**2 - b1 * L) * A_t)
        return res
    res = np.zeros_like(A_t, dtype=float)
    if order >= 1:
        res = res + a_s * A_t
    if order >= 2:
        res = res + a_s**2 * B_t
    if order >= 3:
        res = res + a_s**3 * C_t
    return res


def eec_fin_tilde(z, a_s, order=3, nf=5, mu_R=None, Q=None):
    """Unitarized finite remainder dSigma_fin/dz from arXiv:2403.04077 Eqs.(75-77)
    (fitted for mu_R = mu_Q = Q, n_f = 5; valid for 0.01 <= z <= 0.99).
    If mu_R != Q, apply LO/NLO/NNLO running of alpha_s(mu_R) -> alpha_s(Q) in the remainder.
    """
    A_t, B_t, C_t = _eec_fin_abc(z)
    return _combine_fin_abc(A_t, B_t, C_t, a_s, order=order, nf=nf, mu_R=mu_R, Q=Q)


def eec_A_fin_exact(z):
    """Exact LO finite remainder A_fin(z) from arXiv:2403.04077 Eq.(68) (C_F=4/3)."""
    z = np.asarray(z, dtype=float)
    return (-(2.0 / (3.0 * z**5)) * (z**4 + z**3 - 3.0 * z**2 + 15.0 * z - 9.0) * np.log(1.0 - z)
            - (z**3 + z**2 + 7.0 * z - 6.0) / z**4)


def _gl_panels(b_edges, n_gl=32):
    """Composite Gauss-Legendre nodes and weights over intervals defined by b_edges."""
    xi, wi = np.polynomial.legendre.leggauss(n_gl)
    nodes = []
    weights = []
    for a, b in zip(b_edges[:-1], b_edges[1:]):
        mid = 0.5 * (a + b)
        half = 0.5 * (b - a)
        nodes.append(mid + half * xi)
        weights.append(half * wi)
    return np.concatenate(nodes), np.concatenate(weights)


def build_b_quad_grid(b_upper=20.0, n_panels=24, n_gl=32):
    """Log-spaced + linear panel grid in b [GeV^-1] for accurate J_0 Hankel integration."""
    e1 = np.geomspace(1e-5, 0.5, max(4, n_panels // 3))
    e2 = np.linspace(0.5, 4.0, max(6, n_panels // 3))
    e3 = np.linspace(4.0, b_upper, max(6, n_panels - len(e1) - len(e2) + 2))
    edges = np.unique(np.concatenate([[0.0], e1, e2, e3]))
    b, w = _gl_panels(edges, n_gl=n_gl)
    return b, w


def _j0_interval_avg(z_lo, z_hi, x):
    """Exact analytical average of J_0(sqrt(1-z)*x) over [z_lo, z_hi]:
    (1/(z_hi-z_lo)) int_{z_lo}^{z_hi} J_0(sqrt(1-z) x) dz
      = 2 [u_lo J_1(u_lo) - u_hi J_1(u_hi)] / ((z_hi - z_lo) x^2),
    with exact Taylor series for u_lo < 1e-2 (relative error < 1e-16).
    """
    z_lo = np.asarray(z_lo, dtype=float)
    z_hi = np.asarray(z_hi, dtype=float)
    u_lo = np.sqrt(np.maximum(0.0, 1.0 - z_lo))[:, None] * x[None, :]
    u_hi = np.sqrt(np.maximum(0.0, 1.0 - z_hi))[:, None] * x[None, :]
    dz = (z_hi - z_lo)[:, None]
    x2 = (x * x)[None, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        exact = 2.0 * (u_lo * special.j1(u_lo) - u_hi * special.j1(u_hi)) / np.maximum(1e-300, dz * x2)
    a = (1.0 - z_lo)[:, None]
    b = (1.0 - z_hi)[:, None]
    series = (
        1.0
        - (a + b) * x2 / 8.0
        + (a * a + a * b + b * b) * (x2 * x2) / 192.0
        - (a * a + b * b) * (a + b) * (x2 * x2 * x2) / 9216.0
    )
    return np.where(u_lo < 1e-2, series, exact)


_GL_CACHE = {}


def _get_leggauss(n_gl):
    if n_gl not in _GL_CACHE:
        _GL_CACHE[n_gl] = np.polynomial.legendre.leggauss(n_gl)
    return _GL_CACHE[n_gl]


def _fin_abc_interval_avg(z_lo, z_hi, fin_cap, n_gl=16):
    """Average of (A_t, B_t, C_t) at min(z, fin_cap) over [z_lo, z_hi],
    splitting at fin_cap whenever z_lo < fin_cap < z_hi for machine-precision accuracy."""
    z_lo = np.asarray(z_lo, dtype=float)
    z_hi = np.asarray(z_hi, dtype=float)
    xi, wi = _get_leggauss(n_gl)
    n = len(z_lo)
    fc = fin_cap
    if fc is None:
        pts = 0.5 * (z_lo + z_hi)[:, None] + 0.5 * (z_hi - z_lo)[:, None] * xi[None, :]
        At, Bt, Ct = _eec_fin_abc(pts)
        return 0.5 * (At @ wi), 0.5 * (Bt @ wi), 0.5 * (Ct @ wi)
    A_avg = np.zeros(n)
    B_avg = np.zeros(n)
    C_avg = np.zeros(n)
    A_fc, B_fc, C_fc = _eec_fin_abc(np.array([fc]))
    A_fc, B_fc, C_fc = float(A_fc[0]), float(B_fc[0]), float(C_fc[0])
    m_lo = z_hi <= fc
    m_hi = z_lo >= fc
    m_sp = (~m_lo) & (~m_hi)
    if np.any(m_lo):
        pts = 0.5 * (z_lo[m_lo] + z_hi[m_lo])[:, None] + 0.5 * (z_hi[m_lo] - z_lo[m_lo])[:, None] * xi[None, :]
        At, Bt, Ct = _eec_fin_abc(pts)
        A_avg[m_lo] = 0.5 * (At @ wi)
        B_avg[m_lo] = 0.5 * (Bt @ wi)
        C_avg[m_lo] = 0.5 * (Ct @ wi)
    if np.any(m_hi):
        A_avg[m_hi] = A_fc
        B_avg[m_hi] = B_fc
        C_avg[m_hi] = C_fc
    if np.any(m_sp):
        zl_s, zh_s = z_lo[m_sp], z_hi[m_sp]
        pts1 = 0.5 * (zl_s + fc)[:, None] + 0.5 * (fc - zl_s)[:, None] * xi[None, :]
        At1, Bt1, Ct1 = _eec_fin_abc(pts1)
        w1 = 0.5 * (fc - zl_s)
        w2 = zh_s - fc
        dz = zh_s - zl_s
        A_avg[m_sp] = (w1 * (At1 @ wi) + w2 * A_fc) / dz
        B_avg[m_sp] = (w1 * (Bt1 @ wi) + w2 * B_fc) / dz
        C_avg[m_sp] = (w1 * (Ct1 @ wi) + w2 * C_fc) / dz
    return A_avg, B_avg, C_avg


class EECModel:
    """Evaluates normalized back-to-back EEC (1/sigma_tot) dSigma/dz at N^kLL + N^{k-1}LO."""

    def __init__(self, Q=91.1876, nf=5, order=3, mu_R_fac=1.0, mu_Q_fac=1.0,
                 b_max=B0_CONST, b_upper=20.0, n_panels=24, n_gl=32, include_fin=True,
                 fin_cap=0.98, Q0=1.0, mu_np=1.5):
        self.Q = Q
        self.nf = nf
        self.order = order  # 1:NLL, 2:NNLL, 3:N3LL
        self.mu_R = mu_R_fac * Q
        self.mu_Q = mu_Q_fac * Q
        self.b_max = b_max
        self.b, self.w = build_b_quad_grid(b_upper=b_upper, n_panels=n_panels, n_gl=n_gl)
        self.include_fin = include_fin
        self.fin_cap = fin_cap
        self.Q0 = Q0
        self.mu_np = mu_np
        self.b0, self.b1, self.b2, self.b3 = qcd_betas(nf)
        # Precompute b_* and static logs
        self.b_star = self.b / np.sqrt(1.0 + (self.b / self.b_max) ** 2)
        self.L_tilde = np.log((self.mu_Q * self.b_star / B0_CONST) ** 2 + 1.0)
        self.Lq = math.log((self.mu_Q / self.mu_R) ** 2)
        self.Lq_res = math.log((self.Q / self.mu_Q) ** 2)
        self.x = self.Q * self.b
        self.pref = 0.25 * self.Q * self.x * self.w  # (1/2) * (Qb/2) * d(Qb) = (1/4)*Q*x*db
        # Precompute mu_b* = b0 / b_star (for g_K(b) running alpha_s)
        self.mu_bstar = B0_CONST / self.b_star
        # Cache J_0 matrix per z array, bin-averaged kernels, and last alpha_s_mz evaluations
        self._z_cache = None
        self._J0_cache = None
        self._bin_cache_key = None
        self._J0_bin_cache = None
        self._fin_bin_cache = {}
        self._fin_cache = {}
        self._sud_cache = (None, None)
        self._as_b2_cache = (None, None)
        self._as_b4_cache = (None, None)
        self._as_q_cache = (None, None)

    def _get_J0(self, z_arr):
        z_arr = np.asarray(z_arr, dtype=float)
        if self._z_cache is None or len(z_arr) != len(self._z_cache) or not np.allclose(z_arr, self._z_cache, rtol=0, atol=1e-15):
            arg = np.sqrt(np.maximum(0.0, 1.0 - z_arr))[:, None] * self.x[None, :]
            self._J0_cache = special.j0(arg)
            self._z_cache = z_arr.copy()
        return self._J0_cache

    def _get_J0_bin_avg(self, z_lo, z_hi):
        """Exact analytical bin average of J_0(sqrt(1-z)*Q*b) over [z_lo, z_hi]."""
        z_lo = np.asarray(z_lo, dtype=float)
        z_hi = np.asarray(z_hi, dtype=float)
        key = (len(z_lo), z_lo.tobytes(), z_hi.tobytes())
        if self._bin_cache_key != key:
            self._J0_bin_cache = _j0_interval_avg(z_lo, z_hi, self.x)
            self._bin_cache_key = key
        return self._J0_bin_cache

    def _get_fin_abc_bin_avg(self, z_lo, z_hi, n_gl=16):
        """Bin-averaged finite-remainder basis (A_t, B_t, C_t) over [z_lo, z_hi],
        splitting at fin_cap whenever z_lo < fin_cap < z_hi for machine-precision quadrature.
        """
        z_lo = np.asarray(z_lo, dtype=float)
        z_hi = np.asarray(z_hi, dtype=float)
        key = (len(z_lo), z_lo.tobytes(), z_hi.tobytes(), n_gl, self.fin_cap)
        if key not in self._fin_bin_cache:
            self._fin_bin_cache[key] = _fin_abc_interval_avg(z_lo, z_hi, self.fin_cap, n_gl=n_gl)
        return self._fin_bin_cache[key]

    def _sudakov_pert(self, alpha_s_mz):
        al_key = float(alpha_s_mz)
        if self._sud_cache[0] == al_key:
            return self._sud_cache[1]
        as_muR = alpha_s_run(self.mu_R, alpha_s_mz, mz=91.1876, nf=self.nf, nloop=min(4, self.order + 1))
        if not math.isfinite(as_muR):
            res = (np.full_like(self.b, np.nan), float("nan"), float("nan"), as_muR)
            self._sud_cache = (al_key, res)
            return res
        a_s = as_muR / math.pi
        lam = a_s * self.b0 * self.L_tilde
        if np.any(lam >= 1.0):
            res = (np.full_like(self.b, np.nan), float("nan"), a_s, as_muR)
            self._sud_cache = (al_key, res)
            return res
        g1, g2, g3, g4 = eec_g_funcs(lam, self.Lq, order=self.order, nf=self.nf, Lq_res=self.Lq_res)
        expo = self.L_tilde * g1
        if self.order >= 1:
            expo = expo + g2
        if self.order >= 2:
            expo = expo + a_s * g3
        if self.order >= 3:
            expo = expo + a_s**2 * g4
        if np.any(~np.isfinite(expo)) or np.any(expo > 700.0):
            res = (np.full_like(self.b, np.nan), float("nan"), a_s, as_muR)
            self._sud_cache = (al_key, res)
            return res
        H = eec_hard_factor(a_s, self.mu_R, self.mu_Q, self.Q, order=self.order, nf=self.nf)
        res = (np.exp(expo), H, a_s, as_muR)
        self._sud_cache = (al_key, res)
        return res

    def _get_as_b2(self, alpha_s_mz):
        al_key = float(alpha_s_mz)
        if self._as_b2_cache[0] != al_key:
            self._as_b2_cache = (al_key, alpha_s_vec(self.mu_bstar, alpha_s_mz, mz=91.1876, nf=self.nf, nloop=2, nsteps=32))
        return self._as_b2_cache[1]

    def _get_as_b4(self, alpha_s_mz):
        al_key = float(alpha_s_mz)
        if self._as_b4_cache[0] != al_key:
            as_Q = alpha_s_run(self.Q, alpha_s_mz, mz=91.1876, nf=self.nf, nloop=4)
            as_b = alpha_s_vec(np.maximum(self.mu_np, self.mu_bstar), alpha_s_mz, mz=91.1876, nf=self.nf, nloop=4, nsteps=32)
            self._as_b4_cache = (al_key, (as_Q, as_b))
        return self._as_b4_cache[1]

    def _np_factor(self, alpha_s_mz, model, params):
        b = self.b
        if model == "none":
            return np.ones_like(b)
        elif model == "linear":
            (f1,) = params
            return np.exp(-f1 * b)
        elif model == "dmw":
            f1, f2 = params
            return np.exp(-(f1 * b + f2 * b**2))
        elif model == "dmw_cs":
            f1, f2, g0 = params
            as_b = self._get_as_b2(alpha_s_mz)
            # Guard tiny g0
            if abs(g0) < 1e-8:
                gK = np.zeros_like(b)
            else:
                gK = g0 * (1.0 - np.exp(-(CF * as_b / (math.pi * g0)) * (b / self.b_max) ** 2))
            return np.exp(-(f1 * b + f2 * b**2) - gK * math.log((self.Q / self.Q0) ** 2))
        elif model == "anom_q":
            # Anomalous-scaling linear PC (arXiv:2507.18696 Eq. 11):
            # f1_eff(Q) = f1_0 * (alpha_s(Q) / alpha_s(mu_np))^{C_A S_1 / beta_0^{(4)}}
            # At single energy Q, this renormalizes f1_0, while varying alpha_s(Q) gives
            # an extra alpha_s-dependence through (alpha_s(Q)/alpha_s(mu_np))^gamma!
            (f1_0,) = params
            as_Q = alpha_s_run(self.Q, alpha_s_mz, mz=91.1876, nf=self.nf, nloop=4)
            as_mu = alpha_s_run(self.mu_np, alpha_s_mz, mz=91.1876, nf=self.nf, nloop=4)
            gamma = (CA * S1_ANOM) / (4.0 * self.b0)  # beta_0^{(4)} = (11 CA - 2 nf)/3 = 4 b0
            if not (math.isfinite(as_mu) and as_mu > 0):
                return np.exp(-1e6 * b)
            scale = (as_Q / as_mu) ** gamma
            return np.exp(-(f1_0 * scale) * b)
        elif model == "anom_b":
            # Scale-dependent (b-dependent) anomalous scaling: multiply f_1 * b by
            # (alpha_s(Q) / alpha_s(max(mu_np, b0/b_star)))^{gamma} -> suppresses NP
            # growth at smaller b (larger 1-z) according to arXiv:2507.18696 / 2604.11967!
            (f1_0,) = params
            as_Q, as_b = self._get_as_b4(alpha_s_mz)
            gamma = (CA * S1_ANOM) / (4.0 * self.b0)
            scale = (as_Q / as_b) ** gamma
            return np.exp(-(f1_0 * scale) * b)
        elif model == "anom_b_f2":
            f1_0, f2 = params
            as_Q, as_b = self._get_as_b4(alpha_s_mz)
            gamma = (CA * S1_ANOM) / (4.0 * self.b0)
            scale = (as_Q / as_b) ** gamma
            return np.exp(-(f1_0 * scale * b + f2 * b**2))
        else:
            raise ValueError(f"Unknown NP model: {model}")

    def eval_eec(self, z_arr, alpha_s_mz, model="dmw_cs", params=(1.0, 0.5, 0.9)):
        z_arr = np.asarray(z_arr, dtype=float)
        S_pert, H, a_s, _ = self._sudakov_pert(alpha_s_mz)
        if not math.isfinite(H):
            return np.full_like(z_arr, np.nan)
        S_np = self._np_factor(alpha_s_mz, model, params)
        J0 = self._get_J0(z_arr)
        res = H * (J0 @ (self.pref * S_pert * S_np))
        if self.include_fin:
            zf = np.minimum(z_arr, self.fin_cap) if self.fin_cap is not None else z_arr
            res = res + eec_fin_tilde(zf, a_s, order=self.order, nf=self.nf, mu_R=self.mu_R, Q=self.Q)
        return res

    def eval_eec_bin_avg(self, z_lo, z_hi, alpha_s_mz, model="dmw_cs", params=(1.0, 0.5, 0.9), n_gl_fin=16):
        """Exact bin-averaged EEC over [z_lo, z_hi]: analytical J_1 integral for the resummed
        b-space term plus split-interval Gauss-Legendre average for the finite remainder.
        """
        z_lo = np.asarray(z_lo, dtype=float)
        z_hi = np.asarray(z_hi, dtype=float)
        S_pert, H, a_s, _ = self._sudakov_pert(alpha_s_mz)
        if not math.isfinite(H):
            return np.full_like(z_lo, np.nan)
        S_np = self._np_factor(alpha_s_mz, model, params)
        J0_avg = self._get_J0_bin_avg(z_lo, z_hi)
        res = H * (J0_avg @ (self.pref * S_pert * S_np))
        if self.include_fin:
            A_avg, B_avg, C_avg = self._get_fin_abc_bin_avg(z_lo, z_hi, n_gl=n_gl_fin)
            res = res + _combine_fin_abc(A_avg, B_avg, C_avg, a_s, order=self.order, nf=self.nf, mu_R=self.mu_R, Q=self.Q)
        return res

    def eval_eec_bin_avg_gl(self, z_lo, z_hi, alpha_s_mz, model="dmw_cs", params=(1.0, 0.5, 0.9), n_gl=16):
        """Independent direct n_gl-point Gauss-Legendre bin average of eval_eec over [z_lo, z_hi]
        (splitting at fin_cap when inside a bin) for numerical verification."""
        z_lo = np.asarray(z_lo, dtype=float)
        z_hi = np.asarray(z_hi, dtype=float)
        xi, wi = np.polynomial.legendre.leggauss(n_gl)
        S_pert, H, a_s, _ = self._sudakov_pert(alpha_s_mz)
        if not math.isfinite(H):
            return np.full_like(z_lo, np.nan)
        S_np = self._np_factor(alpha_s_mz, model, params)
        wt_b = self.pref * S_pert * S_np
        fc = self.fin_cap if self.include_fin else None
        out = np.zeros(len(z_lo))
        for i, (zl, zh) in enumerate(zip(z_lo, z_hi)):
            segs = [(zl, fc), (fc, zh)] if (fc is not None and zl < fc < zh) else [(zl, zh)]
            acc = 0.0
            for a, b_end in segs:
                pts = 0.5 * (a + b_end) + 0.5 * (b_end - a) * xi
                arg = np.sqrt(np.maximum(0.0, 1.0 - pts))[:, None] * self.x[None, :]
                vals = H * (special.j0(arg) @ wt_b)
                if self.include_fin:
                    zf = np.minimum(pts, self.fin_cap) if self.fin_cap is not None else pts
                    vals = vals + eec_fin_tilde(zf, a_s, order=self.order, nf=self.nf, mu_R=self.mu_R, Q=self.Q)
                acc += 0.5 * (b_end - a) * float(np.dot(wi, vals))
            out[i] = acc / (zh - zl)
        return out

    def eval_eec_z_shift(self, z_arr, alpha_s_mz, omega1_eec):
        """Additive 1/Q shift model in (1-z): EEC_h(z) = EEC_p(z + delta_z) with delta_z = omega1_eec/Q."""
        dz = omega1_eec / self.Q
        z_shifted = np.clip(np.asarray(z_arr, dtype=float) + dz, 1e-6, 1.0 - 1e-8)
        S_pert, H, a_s, _ = self._sudakov_pert(alpha_s_mz)
        if not math.isfinite(H):
            return np.full_like(z_shifted, np.nan)
        arg = np.sqrt(1.0 - z_shifted)[:, None] * self.x[None, :]
        J0 = special.j0(arg)
        res = H * (J0 @ (self.pref * S_pert))
        if self.include_fin:
            zf = np.minimum(z_shifted, self.fin_cap) if self.fin_cap is not None else z_shifted
            res = res + eec_fin_tilde(zf, a_s, order=self.order, nf=self.nf, mu_R=self.mu_R, Q=self.Q)
        return res

    def eval_eec_z_shift_bin_avg(self, z_lo, z_hi, alpha_s_mz, omega1_eec, n_gl=12):
        """Exact bin-averaged additive 1/Q shift model over [z_lo, z_hi],
        splitting at the clip boundaries [1e-6, 1-1e-8] and fin_cap."""
        z_lo = np.asarray(z_lo, dtype=float)
        z_hi = np.asarray(z_hi, dtype=float)
        S_pert, H, a_s, _ = self._sudakov_pert(alpha_s_mz)
        if not math.isfinite(H):
            return np.full_like(z_lo, np.nan)
        wt_b = self.pref * S_pert
        dz_shift = omega1_eec / self.Q
        c_lo, c_hi = 1e-6, 1.0 - 1e-8
        a = z_lo + dz_shift
        b = z_hi + dz_shift
        dz = z_hi - z_lo

        w_lo = np.maximum(0.0, np.minimum(b, c_lo) - a)
        w_hi = np.maximum(0.0, b - np.maximum(a, c_hi))
        a0 = np.maximum(a, c_lo)
        b0 = np.minimum(b, c_hi)
        w_int = np.maximum(0.0, b0 - a0)

        out = np.zeros_like(z_lo)
        if np.any(w_lo > 0.0):
            val_lo = H * float(special.j0(math.sqrt(1.0 - c_lo) * self.x) @ wt_b)
            if self.include_fin:
                zf = min(c_lo, self.fin_cap) if self.fin_cap is not None else c_lo
                val_lo += float(eec_fin_tilde(zf, a_s, order=self.order, nf=self.nf, mu_R=self.mu_R, Q=self.Q))
            out = out + (w_lo / dz) * val_lo
        if np.any(w_hi > 0.0):
            val_hi = H * float(special.j0(math.sqrt(1.0 - c_hi) * self.x) @ wt_b)
            if self.include_fin:
                zf = min(c_hi, self.fin_cap) if self.fin_cap is not None else c_hi
                val_hi += float(eec_fin_tilde(zf, a_s, order=self.order, nf=self.nf, mu_R=self.mu_R, Q=self.Q))
            out = out + (w_hi / dz) * val_hi
        m_int = w_int > 0.0
        if np.any(m_int):
            J0_int = _j0_interval_avg(a0[m_int], b0[m_int], self.x)
            val_int = H * (J0_int @ wt_b)
            if self.include_fin:
                A_a, B_a, C_a = _fin_abc_interval_avg(a0[m_int], b0[m_int], self.fin_cap, n_gl=n_gl)
                val_int = val_int + _combine_fin_abc(A_a, B_a, C_a, a_s, order=self.order, nf=self.nf, mu_R=self.mu_R, Q=self.Q)
            out[m_int] = out[m_int] + (w_int[m_int] / dz[m_int]) * val_int
        return out

    def eval_eec_quad(self, z, alpha_s_mz, model="dmw_cs", params=(1.0, 0.5, 0.9), b_upper=25.0):
        """Independent scipy.integrate.quad cross-check at a single z."""
        as_muR = alpha_s_run(self.mu_R, alpha_s_mz, mz=91.1876, nf=self.nf, nloop=min(4, self.order + 1))
        a_s = as_muR / math.pi
        H = eec_hard_factor(a_s, self.mu_R, self.mu_Q, self.Q, order=self.order, nf=self.nf)
        rt = math.sqrt(max(0.0, 1.0 - z))

        def integrand(b):
            if b <= 0.0:
                return 0.0
            bs = b / math.sqrt(1.0 + (b / self.b_max) ** 2)
            Lt = math.log((self.mu_Q * bs / B0_CONST) ** 2 + 1.0)
            lam = a_s * self.b0 * Lt
            g1, g2, g3, g4 = eec_g_funcs(lam, self.Lq, order=self.order, nf=self.nf, Lq_res=self.Lq_res)
            expo = Lt * g1
            if self.order >= 1:
                expo += g2
            if self.order >= 2:
                expo += a_s * g3
            if self.order >= 3:
                expo += a_s**2 * g4
            if model == "none":
                snp = 1.0
            elif model == "linear":
                snp = math.exp(-params[0] * b)
            elif model == "dmw":
                snp = math.exp(-(params[0] * b + params[1] * b**2))
            elif model == "dmw_cs":
                f1, f2, g0 = params
                as_b = alpha_s_run(B0_CONST / bs, alpha_s_mz, mz=91.1876, nf=self.nf, nloop=2, nsteps=32)
                gK = 0.0 if abs(g0) < 1e-8 else g0 * (1.0 - math.exp(-(CF * as_b / (math.pi * g0)) * (b / self.b_max) ** 2))
                snp = math.exp(-(f1 * b + f2 * b**2) - gK * math.log((self.Q / self.Q0) ** 2))
            else:
                raise ValueError(model)
            return 0.25 * self.Q**2 * b * float(special.j0(rt * self.Q * b)) * math.exp(float(expo)) * snp

        val, err = integrate.quad(integrand, 0.0, b_upper, limit=400, epsabs=1e-9, epsrel=1e-8)
        res = H * val
        if self.include_fin:
            zf = min(z, self.fin_cap) if self.fin_cap is not None else z
            res += float(eec_fin_tilde(zf, a_s, order=self.order, nf=self.nf, mu_R=self.mu_R, Q=self.Q))
        return res, H * err


if __name__ == "__main__":
    m = EECModel(Q=91.1876, order=3)
    zs = np.array([0.85, 0.95, 0.99, 0.998, 0.9995, 0.9999])
    vals = m.eval_eec(zs, 0.1192, "dmw_cs", (1.0, 0.5, 0.9))
    print("Self-test EEC N3LL+NNLO (2603.19162 params: a_s=0.1192, f1=1.0, f2=0.5, g0=0.9):")
    for z, v in zip(zs, vals):
        vq, eq = m.eval_eec_quad(z, 0.1192, "dmw_cs", (1.0, 0.5, 0.9))
        print(f"  z={z:.4f}: grid={v:.6f}, quad={vq:.6f} (+/-{eq:.1e}), rel={abs(v-vq)/max(abs(vq),1e-12):.2e}")

#!/usr/bin/env python3
"""
Exact perturbative running, decoupling, massive-quark Debye mass (1-loop & 2-loop EQCD
from arXiv:1911.09123), Arnold-Yaffe NLL color conductivity (hep-ph/9912306), and
weak-coupling strong sphaleron rate (Moore-Tassler arXiv:1011.1167) for:
  - Pure-gauge SU(3) (N_f = 0)
  - Physical N_f = 2+1 QCD (u, d massless; s with running MSbar mass)
  - Physical SM QCD N_f = 2+1+1(+b+t) (with smooth s, c, b, t thresholds)

Outputs JSON/CSV tables to submission/PC-013896/pert_tables.csv and pert_summary.json.
"""
import csv
import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

ZETA3 = 1.2020569031595942
NC = 3
CF = (NC * NC - 1.0) / (2.0 * NC)  # 4/3
EULER_GAMMA = 0.5772156649015329
C_AY = 3.0410  # Arnold & Yaffe, hep-ph/9912306, eq. (final2): 0.5*ln(pi/4)+a_1+I(1)

# PDG 2024 inputs & FLAG 2021/2024 Lambda_QCD^(3)
ALPHA_S_MZ = 0.1180
M_Z = 91.1876  # GeV
# MSbar quark masses [GeV] at their own scale (except s at 2 GeV; u,d ~ 0 compared to T>=0.2 GeV)
MASS_REF = {
    "u": (0.00216, 2.0),
    "d": (0.00467, 2.0),
    "s": (0.0934, 2.0),
    "c": (1.27, 1.27),
    "b": (4.18, 4.18),
    "t": (162.5, 162.5),
}
THRESHOLDS = [("c", 1.27), ("b", 4.18), ("t", 162.5)]
# Pure-gauge Lambda_MSbar^(0): T_c = 287.4 MeV (2210.05507), T_c/Lambda_0 ~ 1.24 => ~0.232 GeV
LAMBDA_0_DEFAULT = 0.232  # GeV


def beta_coeffs(nf: int):
    """MSbar QCD beta-function coefficients for a_s = alpha_s / (4 pi):
       d a_s / d ln(mu^2) = -(beta_0 a_s^2 + beta_1 a_s^3 + beta_2 a_s^4 + beta_3 a_s^5).
       (van Ritbergen, Vermaseren, Larin 1997, hep-ph/9701390)
    """
    b0 = 11.0 - (2.0 / 3.0) * nf
    b1 = 102.0 - (38.0 / 3.0) * nf
    b2 = 2857.0 / 2.0 - (5033.0 / 18.0) * nf + (325.0 / 54.0) * nf**2
    b3 = (
        (149753.0 / 6.0 + 3564.0 * ZETA3)
        - (1078361.0 / 162.0 + 6508.0 / 27.0 * ZETA3) * nf
        + (50065.0 / 162.0 + 6472.0 / 81.0 * ZETA3) * nf**2
        + (1093.0 / 729.0) * nf**3
    )
    return b0, b1, b2, b3


def gamma_m_coeffs(nf: int):
    """MSbar quark mass anomalous dimension for a_s = alpha_s / (4 pi):
       d ln(m) / d ln(mu^2) = -(g0 a_s + g1 a_s^2 + g2 a_s^3).
       (Vermaseren, Larin, van Ritbergen 1997, hep-ph/9703284)
    """
    g0 = 4.0
    g1 = 202.0 / 3.0 - (20.0 / 9.0) * nf
    g2 = 1249.0 - (2216.0 / 27.0 + 160.0 / 3.0 * ZETA3) * nf - (140.0 / 81.0) * nf**2
    return g0, g1, g2


def rk4_alpha_s(alpha0: float, mu0: float, mu1: float, nf: int, nloops: int = 4, nsteps: int = 200) -> float:
    """Integrate MSbar alpha_s from mu0 to mu1 at fixed nf using RK4 in t = ln(mu^2)."""
    if mu0 == mu1:
        return alpha0
    b = beta_coeffs(nf)[:nloops]

    def rhs(a):
        val = 0.0
        ap = a * a
        for bk in b:
            val -= bk * ap
            ap *= a
        return val

    a = alpha0 / (4.0 * math.pi)
    t0 = 2.0 * math.log(mu0)
    t1 = 2.0 * math.log(mu1)
    n = max(40, int(8 * abs(t1 - t0)) + 16)
    h = (t1 - t0) / n
    for _ in range(n):
        k1 = rhs(a)
        k2 = rhs(a + 0.5 * h * k1)
        k3 = rhs(a + 0.5 * h * k2)
        k4 = rhs(a + h * k3)
        a = a + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if a <= 0.0 or a > 1.0:
            raise ValueError(f"Landau pole / unphysical alpha_s at mu={math.exp(0.5*t1):.4g} GeV, nf={nf}")
    return a * 4.0 * math.pi


def decouple_down(alpha_nf: float, nf_above: int, nloops: int = 4) -> float:
    """3-loop decoupling at mu = m_Q(m_Q) from nf_above to nf_above - 1 (CKS 1997)."""
    if nloops < 3:
        return alpha_nf
    x = alpha_nf / math.pi
    nf_below = nf_above - 1
    c2 = 11.0 / 72.0
    c3 = -82043.0 / 27648.0 * ZETA3 + 564731.0 / 124416.0 - 2633.0 / 31104.0 * nf_below
    factor = 1.0 + c2 * x * x + (c3 * x**3 if nloops >= 4 else 0.0)
    return alpha_nf * factor


def decouple_up(alpha_nf_below: float, nf_above: int, nloops: int = 4) -> float:
    """Invert decouple_down at mu = m_Q(m_Q)."""
    if nloops < 3:
        return alpha_nf_below
    return brentq(lambda a: decouple_down(a, nf_above, nloops) - alpha_nf_below, 1e-6, 1.5, xtol=1e-14)


_ALPHA_LAM_CACHE = {}

def alpha_s_lambda(mu: float, lam: float, nf: int, nloops: int = 4) -> float:
    """Exact MSbar alpha_s(mu) defined by standard PDG Lambda_MSbar^(nf) convention."""
    key = (round(mu, 11), round(lam, 11), nf, nloops)
    if key in _ALPHA_LAM_CACHE:
        return _ALPHA_LAM_CACHE[key]
    b0, b1, b2, b3 = beta_coeffs(nf)
    L = 2.0 * math.log(mu / lam)
    if L <= 0.3:
        return float("nan")
    # Standard asymptotic expansion to nloops to seed at large mu, then integrate down exactly
    B1 = b1 / b0**2
    B2 = b2 / b0**3
    B3 = b3 / b0**4
    # Seed at very high scale mu_hi = max(mu, 1e6 * lam)
    mu_hi = max(mu, 1e6 * lam)
    Lhi = 2.0 * math.log(mu_hi / lam)
    lnL = math.log(Lhi)
    inv_a = 1.0 / (b0 * Lhi)
    corr = 1.0
    if nloops >= 2:
        corr -= B1 * lnL / Lhi
    if nloops >= 3:
        corr += (B1**2 * (lnL**2 - lnL - 1.0) + B2) / Lhi**2
    if nloops >= 4:
        corr += (
            B1**3 * (-lnL**3 + 2.5 * lnL**2 + 2.0 * lnL - 0.5)
            - 3.0 * B1 * B2 * lnL
            + 0.5 * B3
        ) / Lhi**3
    a_hi = 4.0 * math.pi * inv_a * corr
    res = rk4_alpha_s(a_hi, mu_hi, mu, nf, nloops=nloops)
    _ALPHA_LAM_CACHE[key] = res
    return res


_ALPHA_SM_CACHE = {}

def alpha_s_sm(mu: float, alpha_mz: float = ALPHA_S_MZ, nloops: int = 4) -> tuple[float, int]:
    """Full SM MSbar alpha_s(mu) with decoupling at m_c=1.27, m_b=4.18, m_t=162.5 GeV."""
    key = (round(mu, 11), alpha_mz, nloops)
    if key in _ALPHA_SM_CACHE:
        return _ALPHA_SM_CACHE[key]
    mc, mb, mt = 1.27, 4.18, 162.5
    if mu >= mt:
        a_mt5 = rk4_alpha_s(alpha_mz, M_Z, mt, 5, nloops=nloops)
        a_mt6 = decouple_up(a_mt5, 6, nloops=nloops)
        res = (rk4_alpha_s(a_mt6, mt, mu, 6, nloops=nloops), 6)
    elif mu >= mb:
        res = (rk4_alpha_s(alpha_mz, M_Z, mu, 5, nloops=nloops), 5)
    elif mu >= mc:
        a_mb5 = rk4_alpha_s(alpha_mz, M_Z, mb, 5, nloops=nloops)
        a_mb4 = decouple_down(a_mb5, 5, nloops=nloops)
        res = (rk4_alpha_s(a_mb4, mb, mu, 4, nloops=nloops), 4)
    else:
        a_mb5 = rk4_alpha_s(alpha_mz, M_Z, mb, 5, nloops=nloops)
        a_mb4 = decouple_down(a_mb5, 5, nloops=nloops)
        a_mc4 = rk4_alpha_s(a_mb4, mb, mc, 4, nloops=nloops)
        a_mc3 = decouple_down(a_mc4, 4, nloops=nloops)
        res = (rk4_alpha_s(a_mc3, mc, mu, 3, nloops=nloops), 3)
    _ALPHA_SM_CACHE[key] = res
    return res


def alpha_s_nf3(mu: float, lam3: float = 0.338, nloops: int = 4) -> float:
    """Fixed N_f=3 MSbar alpha_s(mu) anchored to FLAG Lambda_MSbar^(3) = 338(12) MeV."""
    return alpha_s_lambda(mu, lam3, 3, nloops=nloops)


def alpha_s_nf0(mu: float, lam0: float = LAMBDA_0_DEFAULT, nloops: int = 4) -> float:
    """Pure-gauge N_f=0 MSbar alpha_s(mu) anchored to Lambda_MSbar^(0)."""
    return alpha_s_lambda(mu, lam0, 0, nloops=nloops)


def extract_lambda3_from_mz(alpha_mz: float = ALPHA_S_MZ, nloops: int = 4) -> float:
    """Invert 4-loop + 3-loop decoupling alpha_s_sm(mu=1.0 GeV) to find implied Lambda_MSbar^(3)."""
    a_1gev, nf = alpha_s_sm(1.0, alpha_mz=alpha_mz, nloops=nloops)
    assert nf == 3
    return brentq(lambda lam: alpha_s_lambda(1.0, lam, 3, nloops=nloops) - a_1gev, 0.15, 0.50, xtol=1e-12)


def running_mass(flavor: str, mu: float, mode: str = "SM", lam3: float = 0.338, nloops: int = 3) -> float:
    """Running MSbar quark mass m_q(mu) using 3-loop anomalous dimension."""
    m0, mu0 = MASS_REF[flavor]
    if mu == mu0:
        return m0

    def get_a_nf(m_scale):
        if mode == "SM":
            return alpha_s_sm(m_scale, nloops=4)
        else:
            return alpha_s_nf3(m_scale, lam3=lam3, nloops=4), 3

    # Integrate d ln m / d ln mu^2 = -sum g_k a_s^{k+1} using coarse RK2 on cached alpha_s (skip if m0/mu < 1e-4 since massless limit applies)
    def step_seg(m_val, mu_a, mu_b, nf):
        g = gamma_m_coeffs(nf)[:nloops]
        t0, t1 = 2.0 * math.log(mu_a), 2.0 * math.log(mu_b)
        n = min(120, max(16, int(6 * abs(t1 - t0)) + 8))
        h = (t1 - t0) / n
        lnm = math.log(m_val)
        for i in range(n):
            tm = t0 + (i + 0.5) * h
            mum = math.exp(0.5 * tm)
            if mode == "SM":
                a_s, _ = alpha_s_sm(mum, nloops=4)
            else:
                a_s = alpha_s_nf3(mum, lam3=lam3, nloops=4)
            a_s /= 4.0 * math.pi
            gam = sum(g[k] * a_s ** (k + 1) for k in range(len(g)))
            lnm -= gam * h
        return math.exp(lnm)

    if mode != "SM":
        if m0 / mu < 1e-4:
            return 0.0
        return step_seg(m0, mu0, mu, 3)

    if m0 / mu < 1e-4:
        return 0.0

    # Piecewise across thresholds
    pts = [1.27, 4.18, 162.5]
    if mu > mu0:
        knots = [mu0] + [p for p in pts if mu0 < p < mu] + [mu]
    else:
        knots = [mu0] + [p for p in reversed(pts) if mu < p < mu0] + [mu]
    m_cur = m0
    for k0, k1 in zip(knots[:-1], knots[1:]):
        mid = math.sqrt(k0 * k1)
        if mid >= 162.5:
            nf = 6
        elif mid >= 4.18:
            nf = 5
        elif mid >= 1.27:
            nf = 4
        else:
            nf = 3
        m_cur = step_seg(m_cur, k0, k1, nf)
    return m_cur


# ---------- Thermal integrals for massive quarks (arXiv:1911.09123, Eqs. Phi1_res - Phi7_res) ----------

def _nF(w: float) -> float:
    if w > 500.0:
        return 0.0
    if w < -500.0:
        return 1.0
    return 1.0 / (math.exp(w) + 1.0)


def h_F(x: float) -> float:
    """Exact 1-loop massive-quark Debye mass suppression factor h_F(m/T), h_F(0) = 1.
       Phi^(2)(m/T) = (T^2 / 6) * h_F(m/T).
    """
    if x <= 1e-8:
        return 1.0
    if x > 40.0:
        return 0.0
    def integrand(y):
        w = math.hypot(y, x)
        if w > 300.0:
            return 0.0
        ew = math.exp(-w)
        return y * y * ew / (1.0 + ew) ** 2
    val, _ = quad(integrand, 0.0, max(35.0, x + 30.0), epsabs=1e-13, epsrel=1e-11, limit=200)
    return (6.0 / (math.pi**2)) * val


def phi2_direct(x: float) -> float:
    """Direct check of Eq. (Phi2_res) of 1911.09123 divided by T^2 (should equal h_F(x)/6)."""
    if x <= 1e-8:
        return 1.0 / 6.0
    if x > 40.0:
        return 0.0
    def integrand(y):
        w = math.hypot(y, x)
        return (1.0 / (math.pi**2)) * (_nF(w) / w) * (2.0 * y * y + x * x)
    val, _ = quad(integrand, 0.0, max(35.0, x + 30.0), epsabs=1e-13, epsrel=1e-11, limit=200)
    return val


def _I_A(x: float) -> float:
    """int_p nF(w) / (p^2 w) = 1/(2 pi^2) int_0^inf dy nF(sqrt(y^2+x^2)) / sqrt(y^2+x^2). (dimensionless)"""
    if x > 40.0:
        return 0.0
    def f(y):
        w = math.hypot(y, x)
        return _nF(w) / w
    val, _ = quad(f, 0.0, max(35.0, x + 30.0), epsabs=1e-13, epsrel=1e-11, limit=200)
    return val / (2.0 * math.pi**2)


def _I_B(x: float) -> float:
    """int_p nF(w) / w = 1/(2 pi^2) int_0^inf dy y^2 nF(w) / w. (in units of T^2)"""
    if x > 40.0:
        return 0.0
    def f(y):
        w = math.hypot(y, x)
        return y * y * _nF(w) / w
    val, _ = quad(f, 0.0, max(35.0, x + 30.0), epsabs=1e-13, epsrel=1e-11, limit=200)
    return val / (2.0 * math.pi**2)


def _I_C(x: float) -> float:
    """m^2 [int_p nF(w)/(p^2 w^3) + (1/T) int_p nF(w)(1-nF(w))/(p^2 w^2)]. (dimensionless)"""
    if x <= 1e-8:
        return 0.0
    if x > 40.0:
        return 0.0
    def f(y):
        w = math.hypot(y, x)
        nf = _nF(w)
        return (nf / (w**3) + nf * (1.0 - nf) / (w**2))
    val, _ = quad(f, 0.0, max(35.0, x + 30.0), epsabs=1e-13, epsrel=1e-11, limit=200)
    return (x * x) * val / (2.0 * math.pi**2)


def _I_D(x: float) -> float:
    """Double integral in Eq. (Phi4_res) of 1911.09123 (in units of T^2):
       int_{p,q} m^2/(8 w_p w_q) (1/p^2 + 1/q^2) { [(nF_p+nF_q)/(w_p+w_q)]^2 - [(nF_p-nF_q)/(w_p-w_q)]^2 }.
       Uses Gauss-Legendre in y = p/T, z = q/T with smooth limit at y == z.
    """
    if x <= 1e-5 or x > 30.0:
        return 0.0
    # Split [0, ymax] into a log-like grid near y ~ x and a smooth grid up to ymax
    ymax = max(25.0, x + 22.0)
    nodes, weights = np.polynomial.legendre.leggauss(48)
    u = 0.5 * (nodes + 1.0)
    # Cluster near 0 with exponential stretch to resolve y ~ x even for tiny x
    # y(u) = x * sinh(c * u) where x * sinh(c) = ymax => c = asinh(ymax / x)
    c = math.asinh(ymax / x)
    y = x * np.sinh(c * u)
    dy = x * c * np.cosh(c * u) * 0.5 * weights
    w = np.sqrt(y * y + x * x)
    nf = 1.0 / (np.exp(np.minimum(w, 500.0)) + 1.0)
    nf_p = -nf * (1.0 - nf)  # dnF/dw

    Y1, Y2 = np.meshgrid(y, y, indexing="ij")
    W1, W2 = np.meshgrid(w, w, indexing="ij")
    N1, N2 = np.meshgrid(nf, nf, indexing="ij")
    NP1, _ = np.meshgrid(nf_p, nf_p, indexing="ij")

    term_plus = ((N1 + N2) / (W1 + W2)) ** 2
    dw = W1 - W2
    # Smooth diagonal limit (dnF/dw)^2
    small = np.abs(dw) < 1e-5 * np.maximum(W1, W2)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio_minus = np.where(small, NP1, (N1 - N2) / dw)
    term_minus = ratio_minus ** 2

    # Measure: d^3p/(2pi)^3 d^3q/(2pi)^3 = (1/(2pi^2))^2 y^2 z^2 dy dz
    # Multiply by (1/y^2 + 1/z^2) => (y^2 + z^2) dy dz
    kernel = (x * x) / (8.0 * W1 * W2) * (Y1 * Y1 + Y2 * Y2) * (term_plus - term_minus)
    val = np.sum(kernel * np.outer(dy, dy)) / (2.0 * math.pi**2) ** 2
    return float(val)


def phi_quark_terms(x: float, ln_mu_over_T: float, include_2d: bool = True):
    """Return (Phi2/T^2, Phi4/T^2, Phi5/T^2, Phi6) for a single quark flavor with x = m_i(mu)/T
       and ln_mu_over_T = ln(mu / T), matching arXiv:1911.09123 Eqs. (Phi2_res)-(Phi6_res).
    """
    fp2 = (1.0 / 16.0) / (math.pi**2)  # 1/(4pi)^2
    if x <= 1e-5:
        L = ln_mu_over_T + EULER_GAMMA - math.log(4.0 * math.pi)
        L6 = ln_mu_over_T + EULER_GAMMA - math.log(math.pi)
        p2 = 1.0 / 6.0
        p4 = (7.0 / 9.0) * fp2 * (L - 8.0 * math.log(2.0) / 7.0 + 9.0 / 14.0)
        p5 = -fp2
        p6 = -(4.0 / 3.0) * fp2 * (L6 - 0.5)
        return p2, p4, p5, p6

    if x > 40.0:
        # Exponentially suppressed thermal parts; keep only vacuum log(mu^2/m^2) in p4, p6
        ln_mu2_m2 = 2.0 * (ln_mu_over_T - math.log(x))
        p2 = 0.0
        p4 = -(2.0 / 9.0) * fp2 * ln_mu2_m2
        p5 = 0.0
        p6 = -(2.0 / 3.0) * fp2 * ln_mu2_m2
        return p2, p4, p5, p6

    ln_mu2_m2 = 2.0 * (ln_mu_over_T - math.log(x))
    L = ln_mu_over_T + EULER_GAMMA - math.log(4.0 * math.pi)
    IA = _I_A(x)
    IB = _I_B(x)
    IC = _I_C(x)
    ID = _I_D(x) if include_2d else 0.0
    p2 = h_F(x) / 6.0  # == phi2_direct(x)

    # Note: int_q nF/w * (1 - m^2/q^2) = IB - x^2 * IA
    # And int_p nF/(p^2 w) = IA (dimensionless)
    p4 = (
        (1.0 / 9.0) * (IA - 2.0 * fp2 * ln_mu2_m2)
        + (44.0 / 3.0) * fp2 * (L + 0.5) * (0.5 * p2)
        - 8.0 * fp2 * IB
        + (1.0 / 18.0) * IC
        - 0.5 * (x * x) * (IA * IA)
        + ID
    )
    p5 = -0.5 * IC * (
        1.0 / 3.0
        + 12.0 * x * x * fp2 * (ln_mu2_m2 + 4.0 / 3.0)
        + 4.0 * (IB - x * x * IA)
    )
    p6 = (1.0 / 3.0) * (IA - 2.0 * fp2 * ln_mu2_m2 + 0.5 * IC)
    return p2, p4, p5, p6


def debye_mass_sq(T: float, mu: float, g2: float, flavors: list[str], mode: str = "SM", lam3: float = 0.338, order: int = 2):
    """Compute m_D^2 / T^2 at LO (order=1) and 2-loop EQCD (order=2, arXiv:1911.09123).
       Returns (mD2_LO/T^2, mD2_NLO/T^2, nf_eff_LO, masses_dict).
    """
    fp2 = 1.0 / (16.0 * math.pi**2)
    ln_mu_T = math.log(mu / T)
    L = ln_mu_T + EULER_GAMMA - math.log(4.0 * math.pi)
    phi1 = 1.0 / 3.0
    phi3 = (22.0 / 9.0) * fp2 * (L + 5.0 / 22.0)

    sum_p2 = 0.0
    sum_p4 = 0.0
    sum_p5 = 0.0
    sum_p6 = 0.0
    masses = {}
    for fl in flavors:
        if fl in ("u", "d"):
            x = 0.0
            masses[fl] = 0.0
        else:
            mq = running_mass(fl, mu, mode=mode, lam3=lam3)
            masses[fl] = mq
            x = mq / T
        p2, p4, p5, p6 = phi_quark_terms(x, ln_mu_T, include_2d=(order >= 2))
        sum_p2 += p2
        sum_p4 += p4
        sum_p5 += p5
        sum_p6 += p6

    nf_eff = 6.0 * sum_p2
    mD2_lo = g2 * (NC * phi1 + sum_p2)
    # Note: for heavy quark decoupled from alpha_s (e.g. m_i > mu in SM mode), the vacuum
    # log in phi4 cancels against alpha_s matching, which uses the active flavors ONLY!
    # In 1911.09123 Eq. (Phi_def), g is in the FULL Nf theory (with all flavors in 'flavors'),
    # so for consistency when evaluating 2-loop m_E^2 we run alpha_s in the SAME active scheme.
    mD2_nlo = mD2_lo + g2 * g2 * (NC * NC * phi3 + NC * sum_p4 + CF * sum_p5 + sum_p2 * sum_p6)
    return mD2_lo, mD2_nlo, nf_eff, masses


def solve_gamma_and_sigma(T: float, g2: float, mD_over_T: float, scheme: str = "NLL_sc"):
    """Solve for damping rate gamma/T and color conductivity sigma/T.
       Schemes:
         - 'NLL_sc': gamma = (Nc g^2 T / 4pi) [ln(mD/gamma) + 3.0410], sigma = mD^2/(3 gamma)  [1011.1167 & 2604.07256]
         - 'NLL_AY': gamma_LL = (Nc g^2 T / 4pi) ln(mD/gamma_LL), sigma^-1 = (3 Nc g^2 T / 4pi mD^2)[ln(mD/gamma_LL)+3.0410] [hep-ph/9912306]
         - 'LL'    : gamma_LL = (Nc g^2 T / 4pi) ln(mD/gamma_LL), sigma = mD^2/(3 gamma_LL)
    """
    a_fac = NC * g2 / (4.0 * math.pi)  # Nc * alpha_s
    m = mD_over_T
    if m <= 0 or a_fac <= 0:
        return float("nan"), float("nan"), float("nan"), float("nan")

    if scheme == "NLL_sc":
        # f(r) = r - a_fac * (ln(m/r) + C_AY) = 0, always has a unique positive root!
        r_lo = 1e-12
        r_hi = max(10.0 * m, 100.0 * a_fac)
        while r_hi - a_fac * (math.log(m / r_hi) + C_AY) < 0:
            r_hi *= 2.0
        gam = brentq(lambda r: r - a_fac * (math.log(m / r) + C_AY), r_lo, r_hi, xtol=1e-14)
        log_term = math.log(m / gam)
        eff_log = log_term + C_AY
        sig = m * m / (3.0 * gam)
        return gam, sig, log_term, eff_log

    # Pure LL self-consistent equation r = a_fac * ln(m / r)
    # Has real positive solution iff m / a_fac >= e!
    if m / a_fac <= math.e:
        return float("nan"), float("nan"), float("nan"), float("nan")
    # Two roots around r = a_fac; physical root has ln(m/r) > 1, i.e. r < m/e
    r_max = m / math.e
    r_lo = 1e-15
    # Verify f(r_max) > 0
    gam_ll = brentq(lambda r: r - a_fac * math.log(m / r), r_lo, r_max, xtol=1e-14)
    log_term = math.log(m / gam_ll)
    if scheme == "LL":
        eff_log = log_term
        sig = m * m / (3.0 * gam_ll)
    else:  # NLL_AY
        eff_log = log_term + C_AY
        sig = m * m / (3.0 * a_fac * eff_log)
    return gam_ll, sig, log_term, eff_log


def weak_coupling_gamma_sph(g2: float, mD_over_T: float, eff_log: float, coeff: float = 132.0) -> float:
    """Moore-Tassler 1011.1167 Eq. (mainresult):
       Gamma_sph / T^4 = (132 +/- 4) * (g^2 T^2 / m_D^2) * eff_log * alpha_s^5.
       Check: with Nc=3, 0.21 * (8/3) * 3^5 = 136.08 vs SU(3) fit 132 +/- 4.
    """
    if math.isnan(eff_log) or eff_log <= 0 or mD_over_T <= 0:
        return float("nan")
    alpha_s = g2 / (4.0 * math.pi)
    return coeff * (g2 / (mD_over_T**2)) * eff_log * (alpha_s**5)


def compute_row(T: float, mu_mult: float, model: str, scheme: str = "NLL_sc", order_mD: int = 1, lam0: float = LAMBDA_0_DEFAULT):
    mu = mu_mult * math.pi * T
    if model == "Nf0":
        alphas = alpha_s_nf0(mu, lam0=lam0, nloops=4)
        nf_run = 0
        flavors = []
        mode = "Nf0"
    elif model == "Nf2p1":
        alphas = alpha_s_nf3(mu, lam3=0.338, nloops=4)
        nf_run = 3
        flavors = ["u", "d", "s"]
        mode = "Nf3"
    elif model == "Nf3_massless":
        alphas = alpha_s_nf3(mu, lam3=0.338, nloops=4)
        nf_run = 3
        flavors = ["u", "d", "u"]  # 3 massless
        mode = "Nf3"
    elif model == "SM":
        alphas, nf_run = alpha_s_sm(mu, nloops=4)
        flavors = ["u", "d", "s", "c", "b", "t"]
        mode = "SM"
    else:
        raise ValueError(model)

    g2 = 4.0 * math.pi * alphas
    mD2_lo, mD2_nlo, nf_eff_lo, masses = debye_mass_sq(
        T, mu, g2, flavors, mode=mode, order=order_mD
    )
    mD_lo = math.sqrt(mD2_lo)
    mD_nlo = math.sqrt(mD2_nlo) if mD2_nlo > 0 else float("nan")
    mD_use = mD_lo if order_mD == 1 else mD_nlo

    gam, sig, log_term, eff_log = solve_gamma_and_sigma(T, g2, mD_use, scheme=scheme)
    gamma_sph_mt = weak_coupling_gamma_sph(g2, mD_use, eff_log, coeff=132.0)
    sigma_tilde = sig / (NC * g2) if not math.isnan(sig) else float("nan")  # sigma / (Nc g^2 T)
    sigma_over_g2T = sig / g2 if not math.isnan(sig) else float("nan")
    return {
        "T_GeV": T,
        "mu_mult_piT": mu_mult,
        "mu_GeV": mu,
        "model": model,
        "scheme": scheme,
        "order_mD": order_mD,
        "nf_run": nf_run,
        "nf_eff_LO": nf_eff_lo,
        "alpha_s": alphas,
        "g": math.sqrt(g2),
        "g2": g2,
        "mD_LO_over_T": mD_lo,
        "mD_NLO_over_T": mD_nlo,
        "mD_used_over_T": mD_use,
        "gamma_over_T": gam,
        "sigma_over_T": sig,
        "sigma_over_Ncg2T": sigma_tilde,
        "sigma_over_g2T": sigma_over_g2T,
        "ln_mD_over_gamma": log_term,
        "eff_log": eff_log,
        "mD_over_piT": mD_use / math.pi,
        "gamma_over_mD": gam / mD_use if not math.isnan(gam) else float("nan"),
        "Gamma_sph_MT_over_T4": gamma_sph_mt,
    }


def main():
    out_dir = Path(__file__).resolve().parent
    # 1. Cross-check 4-loop + 3-loop decoupling Lambda_QCD^(3) vs FLAG 338(12) MeV
    lam3_from_mz = extract_lambda3_from_mz(ALPHA_S_MZ, nloops=4)
    lam3_lo = extract_lambda3_from_mz(0.1180 - 0.0009, nloops=4)
    lam3_hi = extract_lambda3_from_mz(0.1180 + 0.0009, nloops=4)
    print(f"[CHECK] Implied Lambda_MSbar^(3) from PDG alpha_s(M_Z)=0.1180(9): "
          f"{lam3_from_mz*1000:.1f} (+{(lam3_hi-lam3_from_mz)*1000:.1f}/-{(lam3_from_mz-lam3_lo)*1000:.1f}) MeV "
          f"(FLAG 2021: 338 +/- 12 MeV)")

    # 2. Cross-check Phi2_direct vs h_F/6 and massless limits
    print("[CHECK] h_F/6 vs direct Phi2:")
    for x in [0.001, 0.5, 1.0, 2.0, 5.0]:
        diff = abs(h_F(x) / 6.0 - phi2_direct(x))
        assert diff < 1e-10, f"Mismatch at x={x}: {diff}"
    print("  OK (max diff < 1e-10)")

    # Check massless limits of Phi4, Phi5, Phi6 at x = 1e-4 vs 1e-6
    p2a, p4a, p5a, p6a = phi_quark_terms(1e-4, 0.5, include_2d=True)
    p2b, p4b, p5b, p6b = phi_quark_terms(0.0, 0.5, include_2d=True)
    print(f"[CHECK] Massless limit x=1e-4 vs exact analytic: "
          f"dp2={abs(p2a-p2b):.2e}, dp4={abs(p4a-p4b):.2e}, dp5={abs(p5a-p5b):.2e}, dp6={abs(p6a-p6b):.2e}")

    # 3. Cross-check 2-loop m_E/T vs 2601.08221 Table I (from 1911.09123, mu ~ 2 pi T)
    # Table I of 2601.08221:
    #   T=0.230: alpha_s=0.359, m_E/T=2.79
    #   T=0.300: alpha_s=0.311, m_E/T=2.55
    #   T=0.365: alpha_s=0.284, m_E/T=2.41
    #   T=0.430: alpha_s=0.265, m_E/T=2.32
    #   T=0.570: alpha_s=0.237, m_E/T=2.20
    print("\n[CHECK] Compare our SM (2+1+1+b+t) alpha_s & 2-loop m_E/T at mu = 2*pi*T vs 2601.08221 Table I (1911.09123):")
    ref_tbl = [(0.230, 0.359, 2.79), (0.300, 0.311, 2.55), (0.365, 0.284, 2.41), (0.430, 0.265, 2.32), (0.570, 0.237, 2.20)]
    for T, a_ref, m_ref in ref_tbl:
        r = compute_row(T, 2.0, "SM", "NLL_sc", order_mD=2)
        r1 = compute_row(T, 2.0, "SM", "NLL_sc", order_mD=1)
        print(f"  T={T:.3f} GeV: alpha_s={r['alpha_s']:.3f} (ref {a_ref:.3f}), "
              f"mD_LO/T={r1['mD_LO_over_T']:.2f}, mE_NLO/T={r['mD_NLO_over_T']:.2f} (ref {m_ref:.2f}), "
              f"nf_eff={r['nf_eff_LO']:.2f}")

    # Also cache running_mass and alpha_s_lambda
    _mass_cache = {}
    orig_rm = running_mass
    # Keep T_grid fast: use global cache inside alpha_s_lambda? Let's skip slow loops by caching alpha_s_nf3 & nf0!

    # 4. Generate full grid for CSV (compute m_D once per (T, model, mu_mult, order_mD)!)
    T_grid = [
        0.23, 0.30, 0.365, 0.43, 0.50, 0.57, 0.60, 0.80, 1.0, 1.15,
        1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0, 1e3, 1e5, 1e8, 1e10, 1e12, 1e15
    ]
    rows = []
    for T in T_grid:
        for model in ["Nf0", "Nf2p1", "Nf3_massless", "SM"]:
            for mu_mult in [1.0, 2.0, 4.0]:
                orders = [1, 2] if mu_mult == 2.0 else [1]
                for ord_mD in orders:
                    base = compute_row(T, mu_mult, model, scheme="NLL_sc", order_mD=ord_mD)
                    rows.append(base)
                    if ord_mD == 1:
                        for sc in ["NLL_AY", "LL"]:
                            r2 = dict(base)
                            r2["scheme"] = sc
                            gam, sig, lt, el = solve_gamma_and_sigma(T, base["g2"], base["mD_used_over_T"], scheme=sc)
                            r2["gamma_over_T"] = gam
                            r2["sigma_over_T"] = sig
                            r2["sigma_over_Ncg2T"] = sig / (NC * base["g2"]) if not math.isnan(sig) else float("nan")
                            r2["sigma_over_g2T"] = sig / base["g2"] if not math.isnan(sig) else float("nan")
                            r2["ln_mD_over_gamma"] = lt
                            r2["eff_log"] = el
                            r2["gamma_over_mD"] = gam / base["mD_used_over_T"] if not math.isnan(gam) else float("nan")
                            r2["Gamma_sph_MT_over_T4"] = weak_coupling_gamma_sph(base["g2"], base["mD_used_over_T"], el, coeff=132.0)
                            rows.append(r2)

    csv_path = out_dir / "pert_tables.csv"
    fieldnames = list(rows[0].keys())
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)

    # 5. Print key summary table at mu = 2 pi T (and mu = pi T, 4 pi T band)
    print("\n=== SUMMARY: mu = 2*pi*T (band [pi*T, 4*pi*T]), 1-loop massive m_D, NLL_sc (1011.1167 / 2604.07256) ===")
    key_T = [0.5, 0.57, 0.6, 1.0, 2.0, 5.0, 10.0, 100.0, 1e5, 1e10, 1e12]
    print(f"{'T[GeV]':>8s} | {'g(2p1)':>6s} {'g(SM)':>6s} {'g(0)':>6s} | {'nf_SM':>5s} | "
          f"{'sig~0':>6s} {'sig~2p1':>7s} {'sig~SM':>6s} | {'G_0':>10s} {'G_2p1':>10s} {'G_SM':>10s} | "
          f"{'2p1/0':>6s} {'SM/0':>6s} {'SM/0(fg)':>8s}")
    summary = {"lambda3_from_mz_GeV": lam3_from_mz, "lambda0_GeV": LAMBDA_0_DEFAULT, "key_points": []}
    for T in key_T:
        r0 = compute_row(T, 2.0, "Nf0", "NLL_sc", 1)
        r3 = compute_row(T, 2.0, "Nf2p1", "NLL_sc", 1)
        rs = compute_row(T, 2.0, "SM", "NLL_sc", 1)
        # Fixed-g ratio (using g of SM at same T, isolating pure m_D^2 + ln(m_D/gamma) effect!)
        g2_s = rs["g2"]
        mD_0_fg = math.sqrt(g2_s * 1.0)
        mD_s_fg = rs["mD_LO_over_T"]
        _, _, _, el_0_fg = solve_gamma_and_sigma(T, g2_s, mD_0_fg, "NLL_sc")
        _, _, _, el_s_fg = solve_gamma_and_sigma(T, g2_s, mD_s_fg, "NLL_sc")
        ratio_fg = (mD_0_fg**2 / mD_s_fg**2) * (el_s_fg / el_0_fg)
        # Scale band for SM
        rs_lo = compute_row(T, 4.0, "SM", "NLL_sc", 1)
        rs_hi = compute_row(T, 1.0, "SM", "NLL_sc", 1)
        r3_lo = compute_row(T, 4.0, "Nf2p1", "NLL_sc", 1)
        r3_hi = compute_row(T, 1.0, "Nf2p1", "NLL_sc", 1)
        r0_lo = compute_row(T, 4.0, "Nf0", "NLL_sc", 1)
        r0_hi = compute_row(T, 1.0, "Nf0", "NLL_sc", 1)
        # Pure-gauge sensitivity to Lambda_0 = 0.250 GeV
        r0_250 = compute_row(T, 2.0, "Nf0", "NLL_sc", 1, lam0=0.250)
        rat30 = r3["Gamma_sph_MT_over_T4"] / r0["Gamma_sph_MT_over_T4"]
        rats0 = rs["Gamma_sph_MT_over_T4"] / r0["Gamma_sph_MT_over_T4"]
        print(f"{T:8.2g} | {r3['g']:6.3f} {rs['g']:6.3f} {r0['g']:6.3f} | {rs['nf_eff_LO']:5.2f} | "
              f"{r0['sigma_over_Ncg2T']:6.3f} {r3['sigma_over_Ncg2T']:7.3f} {rs['sigma_over_Ncg2T']:6.3f} | "
              f"{r0['Gamma_sph_MT_over_T4']:10.3e} {r3['Gamma_sph_MT_over_T4']:10.3e} {rs['Gamma_sph_MT_over_T4']:10.3e} | "
              f"{rat30:6.3f} {rats0:6.3f} {ratio_fg:8.3f}")
        summary["key_points"].append({
            "T_GeV": T,
            "Nf0": {"mu2piT": r0, "mu1piT": r0_hi, "mu4piT": r0_lo, "lam0_250_mu2piT": r0_250},
            "Nf2p1": {"mu2piT": r3, "mu1piT": r3_hi, "mu4piT": r3_lo},
            "SM": {"mu2piT": rs, "mu1piT": rs_hi, "mu4piT": rs_lo},
            "ratio_Nf2p1_to_Nf0_physT": rat30,
            "ratio_SM_to_Nf0_physT": rats0,
            "ratio_SM_to_Nf0_fixed_g": ratio_fg,
        })

    # 6. Find breakdown point of strict LL ln(m_D/gamma) > 0 for Nf=0, 2+1, SM
    print("\n=== STRICT LL (hep-ph/9912306) BREAKDOWN (m_D / (Nc alpha_s T) = e) ===")
    for model in ["Nf0", "Nf2p1", "SM"]:
        for mu_mult in [1.0, 2.0, 4.0]:
            T_vals = np.geomspace(0.5, 1e6, 200)
            T_crit = None
            for Tv in T_vals:
                mu = mu_mult * math.pi * float(Tv)
                if model == "Nf0":
                    alphas = alpha_s_nf0(mu, lam0=LAMBDA_0_DEFAULT, nloops=4)
                    nf_e = 0.0
                elif model == "Nf2p1":
                    alphas = alpha_s_nf3(mu, lam3=0.338, nloops=4)
                    nf_e = 3.0
                else:
                    alphas, nf_i = alpha_s_sm(mu, nloops=4)
                    nf_e = float(nf_i)
                g2 = 4.0 * math.pi * alphas
                mD_approx = math.sqrt(g2 * (1.0 + nf_e / 6.0))
                if mD_approx / (NC * alphas) > math.e:
                    r = compute_row(float(Tv), mu_mult, model, "NLL_AY", 1)
                    if not math.isnan(r["ln_mD_over_gamma"]):
                        T_crit = (float(Tv), r["g"], r["alpha_s"], r["mD_LO_over_T"])
                        break
            if T_crit:
                print(f"  {model:6s} mu={mu_mult:.0f}piT: T_min(LL real) = {T_crit[0]:.2f} GeV, g={T_crit[1]:.3f}, alpha_s={T_crit[2]:.3f}, mD/T={T_crit[3]:.3f}")
            else:
                print(f"  {model:6s} mu={mu_mult:.0f}piT: no real root below 1e6 GeV")

    # 7. Compare fixed-g N_f suppression factor across N_f = 0, 3, 4, 5, 6 at representative g
    print("\n=== FIXED-g PURE DEBYE-MASS + LOG SHIFT FACTOR vs N_f=0 (NLL_sc) ===")
    for g in [0.4, 0.6, 0.8, 1.0, 1.2]:
        g2 = g * g
        m0 = g * math.sqrt(1.0)
        _, _, lt0, el0 = solve_gamma_and_sigma(1.0, g2, m0, "NLL_sc")
        line = f"  g={g:.1f}: "
        for nf in [3, 4, 5, 6]:
            mf = g * math.sqrt(1.0 + nf / 6.0)
            _, _, ltf, elf = solve_gamma_and_sigma(1.0, g2, mf, "NLL_sc")
            rat = (m0**2 / mf**2) * (elf / el0)
            line += f"Nf={nf}: {rat:.3f} (mD^-2={m0**2/mf**2:.3f}, log={elf/el0:.3f}) | "
        print(line)

    # 8. Also check 2604.07256's T vs 1/g mapping!
    print("\n=== CHECK 2604.07256 T vs 1/g MAPPING (Fig. SphRate_vs_coupling_SU3.pdf shows 1/g=0.70 at T~1.15 GeV, 1/g=1.72 at T~1e4 GeV?) ===")
    for T in [0.57, 1.15, 14.0, 1e4, 8e7, 7e12]:
        r0 = compute_row(T, 1.0, "Nf0", "NLL_sc", 1, lam0=0.232)
        r0_2 = compute_row(T, 1.0, "Nf0", "NLL_sc", 1, lam0=0.250)
        rs = compute_row(T, 1.0, "SM", "NLL_sc", 1)
        rs2 = compute_row(T, 2.0, "SM", "NLL_sc", 1)
        print(f"  T={T:8.2g} GeV: 1/g(Nf0,piT,L=232)={1/r0['g']:.3f}, 1/g(SM,piT)={1/rs['g']:.3f}, 1/g(SM,2piT)={1/rs2['g']:.3f}")

    # 9. Quick check of 2308.01287 ancillary fits vs running alpha_s(mu)
    print("\n=== CHECK 2308.01287 B_0 = T_c / Lambda vs mu = c*pi*T ===")
    Tc = 0.155
    lam3 = 0.338
    for label, mult in [("mu = T (2308.01287)", 1.0 / math.pi), ("mu = pi*T", 1.0), ("mu = 2*pi*T", 2.0), ("mu = 4*pi*T", 4.0)]:
        print(f"  {label:22s}: B_eff = mu_Tc / Lambda^(3) = {mult*math.pi*Tc/lam3:.2f}  (fit B = 4.3 +/- 1.7)")

    with open(out_dir / "pert_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nWrote {csv_path} ({len(rows)} rows) and pert_summary.json")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Numerical perturbative + non-perturbative thrust theory module for PC-011665.

Implements:
  1. 4-loop QCD running coupling alpha_s(mu) (n_f = 5).
  2. SCET N3LL' + NNLO (and NNLL' + NLO, NLL' + LO) factorized thrust
     distribution in the R-gap scheme and MS-bar scheme, using the
     momentum-space plus-function formula of Abbate et al. (1006.3080)
     Appendix A, with numerical constants from 2412.15164:
       Gamma_3^cusp = 141.246, j_3 = -128.651,
       s_2 = -40.6804, s_3 = -1030.2166.
  3. 2024 profile functions (2412.15164 Table 2, Hoang et al. 1411.6633)
     with OPE-compatible profiles (2412.15164 Eq. eq:hadronleveldistrv1)
     and numerical R-evolution.
  4. Analytic O(alpha_s) non-singular f_1(tau) (2412.15164 eq:OasNonSing) and
     O(alpha_s^2, alpha_s^3) non-singular f_2(tau), f_3(tau) extracted from
     Weinzierl 2009 Table 1 (0904.1077) by subtracting the exact fixed-order
     singular series at mu = Q (with smooth log-polynomial continuation below
     tau = 0.015 and 0.025, respectively).
  5. Pure fixed-order NNLO (O(alpha_s^3)) thrust distribution normalized to
     sigma_NNLO (matching 2301.03607 / 2501.18173).
  6. Non-perturbative models:
       - 'rgap_sf'  : R-gap shape function convolution (2412.15164 eq:shapeFun)
       - 'msbar_sf' : MS-bar shape function convolution (delta=0, Delta_0=0)
       - 'shift'    : Pure 2-jet shift tau -> tau - 2*Omega_1/Q (and optional
                      3-jet CFRMNO zeta(tau) shift from 2301.03607 Fig. 2)
       - 'cfrmno_fo': Fixed-order NNLO + dispersive CMW alpha_0(2 GeV) shift
                      (2301.03607 eq:npshift, eq:schemeA), for Table 7 check!

A separate fixed-scale Laplace diagnostic uses the first three exponent
functions of 2502.01570. It is not used in the fits.
"""

import json
import math
from pathlib import Path
from functools import lru_cache
import numpy as np

# Optional serial acceleration of scalar loops. No fast-math or parallelism.
try:
    from numba import njit
except ImportError:
    def njit(f):
        return f

from scipy.interpolate import CubicSpline
from scipy.special import polygamma, gamma as sp_gamma

# ---------------------------------------------------------------------------
# Fundamental QCD constants (SU(3), n_f = 5)
# ---------------------------------------------------------------------------
CF = 4.0 / 3.0
CA = 3.0
TR = 0.5
NF = 5
GE = 0.5772156649015329
PI = math.pi
Z3 = 1.2020569031595942
Z5 = 1.0369277551433699
MZ = 91.1876

# beta(alpha_s) = -2 alpha_s sum_{n=0} beta_n (alpha_s / (4*pi))^{n+1}
BETA0 = (11.0 * CA - 2.0 * NF) / 3.0  # 23/3
BETA1 = (34.0 * CA**2 - 10.0 * CA * NF - 6.0 * CF * NF) / 3.0  # 116/3
BETA2 = (
    2857.0 * CA**3 / 54.0
    - (1415.0 * CA**2 / 54.0 + 205.0 * CA * CF / 18.0 - CF**2) * NF
    + (79.0 * CA / 54.0 + 11.0 * CF / 9.0) * NF**2
)  # 180.9074074
BETA3 = (
    149753.0 / 6.0 + 3564.0 * Z3
    - (1078361.0 / 162.0 + 6508.0 / 27.0 * Z3) * NF
    + (50065.0 / 162.0 + 6472.0 / 81.0 * Z3) * NF**2
    + 1093.0 / 729.0 * NF**3
)  # 4826.156...

# Cusp anomalous dimension Gamma^{cusp} = sum_{n=0} G_n (alpha_s/(4pi))^{n+1}
GCUSP_0 = 4.0 * CF  # 16/3
GCUSP_1 = 4.0 * CF * ((67.0 / 9.0 - PI**2 / 3.0) * CA / 2.0 - 5.0 * NF / 9.0) * 2.0  # 36.84359...
# Three-loop quark cusp in the convention of 1006.3080 Appendix A.
GCUSP_2_MVV = (
    4.0 * CF * (
        CA**2 * (245.0 / 6.0 - 134.0 * PI**2 / 27.0 + 11.0 * PI**4 / 45.0 + 22.0 / 3.0 * Z3)
        + CA * TR * NF * (-418.0 / 27.0 + 40.0 * PI**2 / 27.0 - 56.0 / 3.0 * Z3)
        + CF * TR * NF * (-55.0 / 3.0 + 16.0 * Z3)
        - 16.0 / 27.0 * (TR * NF)**2
    )
)
GCUSP_2 = GCUSP_2_MVV  # = 239.208046... (matches 1006.3080 eq:betaCusp!)
GCUSP_3 = 141.246  # exact 4-loop cusp for n_f=5 in 1006.3080/2412.15164 convention!

# Hard, jet, soft anomalous dimensions (1006.3080 Appendix A)
GAMMA_H = (-8.0, 1.14194, -249.388)
GAMMA_J = (8.0, -77.3527, -409.631)
GAMMA_S = (0.0, -(GAMMA_H[1] + GAMMA_J[1]), -(GAMMA_H[2] + GAMMA_J[2]))
# Note: gamma_S = (0.0, +76.21076, +659.019)

# Exact 2024 constants (2412.15164 Sec. 2)
S2_EXACT = -40.6804
S3_EXACT = -1030.2166
J3_EXACT = -128.651
H3_EXACT = 8998.080

# R-gap anomalous dimension (1006.3080 eq:gammaR)
GAMMA_R = (
    0.0,
    -43.954260,
    1615.42228 + 54.6195541 * S2_EXACT,  # -606.523
)

# Total cross section sigma_NNLO / sigma_0 = 1 + sig1 * a2 + sig2 * a2^2, a2 = alpha_s/(2pi)
SIG1 = 1.5 * CF  # 2.0
SIG2 = CF * (
    (123.0 / 8.0 - 11.0 * Z3) * CA
    - 3.0 / 8.0 * CF
    + (4.0 * Z3 - 11.0 / 2.0) * NF * TR
)  # 1.4092... * 4 = 5.637...

# Default reference scales for R-gap Omega_1^R
R0_REF = 2.0
MU0_REF = 2.0
DELTA0_REF = 0.05  # GeV (2412.15164 Eq. after eq:shapeFun)


# ---------------------------------------------------------------------------
# 4-loop QCD running coupling alpha_s(mu)
# ---------------------------------------------------------------------------
@njit
def _beta_func(a: float, nloop: int = 4) -> float:
    x = a / (4.0 * PI)
    s = BETA0
    if nloop >= 2:
        s += BETA1 * x
    if nloop >= 3:
        s += BETA2 * x * x
    if nloop >= 4:
        s += BETA3 * x * x * x
    return -2.0 * a * x * s


@lru_cache(maxsize=200000)
def alpha_s_run(mu: float, as_mz: float, mu_ref: float = MZ, nloop: int = 4) -> float:
    """RK4 integration of the QCD beta function, cached at full precision."""
    return _run_rk4(mu, as_mz, mu_ref, nloop)


@njit
def _run_rk4(mu, as_mz, mu_ref, nloop):
    if abs(mu - mu_ref) < 1e-12:
        return as_mz
    mu_eff = max(mu, 0.35)
    t_end = math.log(mu_eff / mu_ref)
    n_steps = max(16, int(abs(t_end) * 20))
    dt = t_end / n_steps
    a = as_mz
    for _ in range(n_steps):
        k1 = _beta_func(a, nloop)
        k2 = _beta_func(a + 0.5 * dt * k1, nloop)
        k3 = _beta_func(a + 0.5 * dt * k2, nloop)
        k4 = _beta_func(a + dt * k3, nloop)
        a += (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if a > 3.0:
            a = 3.0
            break
    return a


# ---------------------------------------------------------------------------
# Evolution kernels omega, K (1006.3080 eq:w, eq:K) and R-evolution D^{(k)}
# ---------------------------------------------------------------------------
def _cusp_tuple(order: int):
    # order = 1 (NLL'), 2 (NNLL'), 3 (N3LL')
    # Note: NLL' needs G0,G1; NNLL' needs G0,G1,G2; N3LL' needs G0,G1,G2,G3
    return (GCUSP_0, GCUSP_1, GCUSP_2, GCUSP_3)


def omega_kernel(g_mult: float, mu: float, mu0: float, as_mz: float, order: int = 3) -> float:
    """omega(g_mult * Gamma^cusp, mu, mu0) at N^order LL accuracy (order=1,2,3)."""
    a0 = alpha_s_run(mu0, as_mz, nloop=min(4, order + 1))
    a1 = alpha_s_run(mu, as_mz, nloop=min(4, order + 1))
    r = a1 / a0
    x0 = a0 / (4.0 * PI)
    G0 = g_mult * GCUSP_0
    G1 = g_mult * GCUSP_1
    G2 = g_mult * GCUSP_2
    G3 = g_mult * GCUSP_3
    val = math.log(r)
    if order >= 1:
        val += x0 * (G1 / G0 - BETA1 / BETA0) * (r - 1.0)
    if order >= 2:
        val += 0.5 * x0**2 * (
            BETA1**2 / BETA0**2 - BETA2 / BETA0 + G2 / G0 - G1 * BETA1 / (G0 * BETA0)
        ) * (r**2 - 1.0)
    if order >= 3:
        val += (1.0 / 3.0) * x0**3 * (
            G3 / G0 - BETA3 / BETA0
            + (G1 / G0) * (BETA1**2 / BETA0**2 - BETA2 / BETA0)
            - (BETA1 / BETA0) * (BETA1**2 / BETA0**2 - 2.0 * BETA2 / BETA0 + G2 / G0)
        ) * (r**3 - 1.0)
    return -(G0 / BETA0) * val


def omega_gamma(gamma_coeffs: tuple, mu: float, mu0: float, as_mz: float, order: int = 3) -> float:
    """omega(gamma/2, mu, mu0) for non-cusp anomalous dimension."""
    a0 = alpha_s_run(mu0, as_mz, nloop=min(4, order + 1))
    a1 = alpha_s_run(mu, as_mz, nloop=min(4, order + 1))
    r = a1 / a0
    x0 = a0 / (4.0 * PI)
    # 2 int da / beta(a) * (gamma(a)/2) = int da / (-2 a (a/4pi) sum b_n x^n) * sum g_n x^{n+1}
    # = -(1/2) int (dr/r) (g0 + g1 x0 r + g2 x0^2 r^2) / (b0 + b1 x0 r + b2 x0^2 r^2)
    g0, g1, g2 = 0.5 * gamma_coeffs[0], 0.5 * gamma_coeffs[1], 0.5 * gamma_coeffs[2]
    b0, b1, b2 = BETA0, BETA1, BETA2
    res = (g0 / b0) * math.log(r)
    if order >= 2:
        res += x0 * (g1 / b0 - g0 * b1 / b0**2) * (r - 1.0)
    if order >= 3:
        res += 0.5 * x0**2 * (
            g2 / b0 - g1 * b1 / b0**2 + g0 * (b1**2 / b0**3 - b2 / b0**2)
        ) * (r**2 - 1.0)
    return -res


def K_kernel(g_mult: float, gamma_coeffs: tuple, mu: float, mu0: float, as_mz: float, order: int = 3) -> float:
    """K(g_mult * Gamma^cusp, gamma, mu, mu0) from 1006.3080 eq:K."""
    a0 = alpha_s_run(mu0, as_mz, nloop=min(4, order + 1))
    a1 = alpha_s_run(mu, as_mz, nloop=min(4, order + 1))
    r = a1 / a0
    lr = math.log(r)
    x0 = a0 / (4.0 * PI)
    G0 = g_mult * GCUSP_0
    G1 = g_mult * GCUSP_1
    G2 = g_mult * GCUSP_2
    G3 = g_mult * GCUSP_3
    B2 = BETA1**2 / BETA0**2 - BETA2 / BETA0
    B3 = -BETA1**3 / BETA0**3 + 2.0 * BETA1 * BETA2 / BETA0**2 - BETA3 / BETA0

    val = (1.0 / x0) * (lr + 1.0 / r - 1.0)
    if order >= 1:
        val += (G1 / G0 - BETA1 / BETA0) * (r - 1.0 - lr) - 0.5 * (BETA1 / BETA0) * lr**2
    if order >= 2:
        val += x0 * (
            (G1 * BETA1 / (G0 * BETA0) - BETA1**2 / BETA0**2) * (r - 1.0 - r * lr)
            - B2 * lr
            + (G2 / G0 - G1 * BETA1 / (G0 * BETA0) + B2) * 0.5 * (r**2 - 1.0)
            + (G2 / G0 - G1 * BETA1 / (G0 * BETA0)) * (1.0 - r)
        )
    if order >= 3:
        val += x0**2 * (
            ((G1 / G0 - BETA1 / BETA0) * B2 + 0.5 * B3) * 0.5 * (r**2 - 1.0)
            + (G3 / G0 - G2 * BETA1 / (G0 * BETA0) + B2 * G1 / G0 + B3)
            * ((r**3 - 1.0) / 3.0 - 0.5 * (r**2 - 1.0))
            - 0.5 * (BETA1 / BETA0) * (G2 / G0 - G1 * BETA1 / (G0 * BETA0) + B2)
            * (r**2 * lr - 0.5 * (r**2 - 1.0))
            - 0.5 * B3 * lr
            - B2 * (G1 / G0 - BETA1 / BETA0) * (r - 1.0)
        )
    return (G0 / (2.0 * BETA0**2)) * val + omega_gamma(gamma_coeffs, mu, mu0, as_mz, order=order)


@lru_cache(maxsize=None)
def legendre(n):
    return np.polynomial.legendre.leggauss(n)


def delta_bar_diff(R: float, mu_s: float, as_mz: float, order: int = 3,
                   R0: float = R0_REF, mu0: float = MU0_REF) -> float:
    """
    Evaluate bar_Delta(R, mu_s) - bar_Delta(R0, mu0) using the evolution
    equations of 1006.3080. Integrate along the diagonal in log R and
    add the two fixed-R scale changes. The omega kernel includes the
    factor of two in the cusp term.
    """
    if order <= 1:
        # gamma_0^R = 0, only mu-evolution term
        r_term = 0.0
    else:
        # int_{R0}^R dR' (- sum_{n=1}^{order-1} gamma_n^R (alpha_s(R')/(4pi))^{n+1})
        # Use 32-point Gauss-Legendre in log(R')
        if abs(R - R0) < 1e-12:
            r_term = 0.0
        else:
            x, w = legendre(32)
            a, b = math.log(R0), math.log(R)
            lr = 0.5 * (b - a) * x + 0.5 * (b + a)
            s = 0.0
            for i in range(32):
                Rp = math.exp(lr[i])
                asR = alpha_s_run(Rp, as_mz, nloop=min(4, order + 1))
                xr = asR / (4.0 * PI)
                gr = GAMMA_R[1] * xr * xr
                if order >= 3:
                    gr += GAMMA_R[2] * xr * xr * xr
                s += w[i] * (-Rp * gr)
            r_term = 0.5 * (b - a) * s

    mu_term = (
        R * math.exp(GE) * omega_kernel(1.0, mu_s, R, as_mz, order=order)
        + R0 * math.exp(GE) * omega_kernel(1.0, R0, mu0, as_mz, order=order)
    )
    return r_term + mu_term


def delta_coeffs(R: float, mu_s: float, order: int = 3):
    """
    Returns (d1, d2, d3) such that
      delta(R, mu_s) = e^{gamma_E} R (d1 alpha_s + d2 alpha_s^2 + d3 alpha_s^3)
    Exact 5-flavor coefficients from 1006.3080 eq:d123 with S2_EXACT.
    """
    LR = math.log(mu_s / R)
    d1 = -0.8488263631567751 * LR if order >= 1 else 0.0
    d2 = (-0.156279 - 0.466630 * LR - 0.517864 * LR**2) if order >= 2 else 0.0
    d3 = (
        0.0756831 + 0.01545386 * S2_EXACT
        - 0.622467 * LR - 0.777219 * LR**2 - 0.421261 * LR**3
    ) if order >= 3 else 0.0
    return d1, d2, d3


# ---------------------------------------------------------------------------
# Hard, Jet, Soft fixed-order coefficients (1006.3080 eq:Hardnumeric, Sncoeff, Jncoeff)
# ---------------------------------------------------------------------------
def hard_coeffs(LQ: float, order: int = 3):
    """H_Q^v = 1 + h1 a + h2 a^2 + h3 a^3 in powers of alpha_s(mu_H)."""
    h1 = (0.745808 - 1.27324 * LQ - 0.848826 * LQ**2) if order >= 1 else 0.0
    h2 = (
        2.27587 - 0.0251035 * LQ - 1.06592 * LQ**2
        + 0.735517 * LQ**3 + 0.360253 * LQ**4
    ) if order >= 2 else 0.0
    h3 = (
        0.00050393 * H3_EXACT + 2.78092 * LQ - 2.85654 * LQ**2
        - 0.147051 * LQ**3 + 0.865045 * LQ**4 - 0.165638 * LQ**5 - 0.101931 * LQ**6
    ) if order >= 3 else 0.0
    return (1.0, h1, h2, h3)


def soft_raw_coeffs(order: int = 3):
    """Returns S_n^{(p)} for n=-1..5, p=0..3 (powers of alpha_s(mu_S))."""
    S = np.zeros((7, 4), dtype=np.float64)  # index n+1 -> 0..6
    S[0, 0] = 1.0
    if order >= 1:
        S[0, 1] = 0.349066
        S[2, 1] = -1.69765
    if order >= 2:
        S[0, 2] = 1.26859 + 0.0126651 * S2_EXACT
        S[1, 2] = 2.07321
        S[2, 2] = -6.26659
        S[3, 2] = 1.03573
        S[4, 2] = 1.44101
    if order >= 3:
        S[0, 3] = 1.54284 + 0.00442097 * S2_EXACT + 0.00100786 * S3_EXACT
        S[1, 3] = 4.80020 - 0.0309077 * S2_EXACT
        S[2, 3] = -(16.4676 + 0.021501 * S2_EXACT)
        S[3, 3] = -0.567799
        S[4, 3] = 9.29297
        S[5, 3] = -1.46525
        S[6, 3] = -0.611585
    return S


def jet_raw_coeffs(order: int = 3):
    """Returns J_m^{(p)} for m=-1..5, p=0..3 (powers of alpha_s(mu_J))."""
    J = np.zeros((7, 4), dtype=np.float64)
    J[0, 0] = 1.0
    if order >= 1:
        J[0, 1] = -0.608949
        J[1, 1] = -0.63662
        J[2, 1] = 0.848826
    if order >= 2:
        J[0, 2] = -2.26795
        J[1, 2] = 3.00401
        J[2, 2] = -0.441765
        J[3, 2] = -1.0695
        J[4, 2] = 0.360253
    if order >= 3:
        J[0, 3] = 2.21087 + 0.00100786 * J3_EXACT
        J[1, 3] = 4.45566
        J[2, 3] = -11.905
        J[3, 3] = 5.36297
        J[4, 3] = 0.169497
        J[5, 3] = -0.469837
        J[6, 3] = 0.0764481
    return J


_BINOM = np.array([[math.comb(n+k, k) for k in range(6)] for n in range(6)], dtype=float)


@njit
def _shift_plus_coeffs(raw: np.ndarray, lx: float) -> np.ndarray:
    """Shift S_n(alpha_s) -> S_n[alpha_s, x] with lx = log(x)."""
    out = np.zeros_like(raw)
    out[0] = raw[0].copy()
    for n in range(0, 6):
        factor = lx**(n + 1) / (n + 1)
        for j in range(raw.shape[1]):
            out[0, j] += raw[n + 1, j] * factor
    for n in range(0, 6):
        for k in range(0, 6 - n):
            for j in range(raw.shape[1]):
                out[n + 1, j] += _BINOM[n, k] * raw[n + k + 1, j] * (lx**k)
    return out


# ---------------------------------------------------------------------------
# Precompute V_k^{mn} (1006.3080 eq:Vkmn_def) exactly via Taylor series of V(a,b)
# ---------------------------------------------------------------------------
def _taylor_V_ab(max_ord: int = 12):
    """
    Exact Taylor coefficients c_{p,q} = (1/(p!q!)) d^p_a d^q_b V(a,b)|_{0,0}
    where V(a,b) = Gamma(a)Gamma(b)/Gamma(a+b) - 1/a - 1/b
                 = (1/a + 1/b) * (exp(sum_{r=2} (-1)^r zeta(r)/r (a^r + b^r - (a+b)^r)) - 1).
    """
    from math import factorial
    # Compute the polynomial expansion of log Gamma(1+z) at high precision.
    import mpmath as mp
    mp.mp.dps = 40
    # g(a,b) = Gamma(1+a)Gamma(1+b)/Gamma(1+a+b) - 1 = sum_{p>=1, q>=1} g_{p,q} a^p b^q
    # Note V(a,b) = (1/a + 1/b) g(a,b) = g(a,b)/a + g(a,b)/b!
    N = max_ord + 3
    zetas = [mp.zeta(r) for r in range(2, N + 2)]
    # P(a,b) = sum_{r=2}^{N} ((-1)^r zeta(r)/r) (a^r + b^r - (a+b)^r)
    P = [[mp.mpf(0)] * (N + 1) for _ in range(N + 1)]
    for r in range(2, N + 1):
        coef = ((-1)**r * zetas[r - 2]) / r
        for j in range(1, r):
            # - C(r, j) a^j b^{r-j}
            P[j][r - j] -= coef * mp.binomial(r, j)
    # exp(P) - 1 up to total degree N
    def pmul(A, B):
        C = [[mp.mpf(0)] * (N + 1) for _ in range(N + 1)]
        for i in range(N + 1):
            for j in range(N + 1 - i):
                if A[i][j] == 0:
                    continue
                for u in range(N + 1 - i):
                    for v in range(N + 1 - i - j - u):
                        if B[u][v] != 0:
                            C[i + u][j + v] += A[i][j] * B[u][v]
        return C

    G = [[mp.mpf(0)] * (N + 1) for _ in range(N + 1)]
    term = [[mp.mpf(0)] * (N + 1) for _ in range(N + 1)]
    term[0][0] = mp.mpf(1)
    for k in range(1, N // 2 + 2):
        term = pmul(term, P)
        fk = mp.factorial(k)
        for i in range(N + 1):
            for j in range(N + 1 - i):
                G[i][j] += term[i][j] / fk

    # V(a,b) = sum_{i>=1, j>=1} G[i][j] (a^{i-1} b^j + a^i b^{j-1})
    V = np.zeros((max_ord + 2, max_ord + 2), dtype=np.float64)
    W = np.zeros((max_ord + 2, max_ord + 2), dtype=np.float64)  # V(a,b)/(a+b) = G(a,b)/(a*b)
    for i in range(1, N + 1):
        for j in range(1, N + 1 - i):
            if i - 1 <= max_ord + 1 and j <= max_ord + 1:
                V[i - 1, j] += float(G[i][j])
            if i <= max_ord + 1 and j - 1 <= max_ord + 1:
                V[i, j - 1] += float(G[i][j])
            if i - 1 <= max_ord + 1 and j - 1 <= max_ord + 1:
                W[i - 1, j - 1] = float(G[i][j])
    return V, W


def _build_Vkmn():
    """V_k^{mn} for m,n in -1..5, k in -1..11 (indices shifted by +1)."""
    from math import factorial
    V_t, W_t = _taylor_V_ab(12)
    Vkmn = np.zeros((7, 7, 13), dtype=np.float64)
    for m in range(-1, 6):
        for n in range(-1, 6):
            if m == -1:
                Vkmn[m + 1, n + 1, n + 1] = 1.0
                continue
            if n == -1:
                Vkmn[m + 1, n + 1, m + 1] = 1.0
                continue
            # k = -1
            Vkmn[m + 1, n + 1, 0] = factorial(m) * factorial(n) * W_t[m, n]
            # 0 <= k <= m + n
            for k in range(0, m + n + 1):
                s = 0.0
                for p in range(0, m + 1):
                    q = k - p
                    if 0 <= q <= n:
                        # (m!/(p!(m-p)!)) * (n!/(q!(n-q)!)) * (m-p)! (n-q)! V_t[m-p, n-q]
                        s += (factorial(m) / factorial(p)) * (factorial(n) / factorial(q)) * V_t[m - p, n - q]
                Vkmn[m + 1, n + 1, k + 1] = s
            # k = m + n + 1
            Vkmn[m + 1, n + 1, m + n + 2] = 1.0 / (m + 1) + 1.0 / (n + 1)
    return Vkmn


VKMN = _build_Vkmn()
S_RAW = soft_raw_coeffs(3)
J_RAW = jet_raw_coeffs(3)


_POLYGAMMA_1 = polygamma(np.arange(16), 1.0)
_FACTORIAL = np.array([math.factorial(r) for r in range(16)], dtype=float)


@njit
def _V_table(a, psi):
    """V_l^k(a) from 1006.3080, sharing the Taylor coefficients for all k."""
    # k=-1,...,11. Arrays indexed by k+1 and l+1.
    out = np.zeros((13, 14))
    out[0, 0] = 1.0
    out[0, 1] = a
    c = np.zeros(13)
    g = np.zeros(13)
    g[0] = 1.0
    for r in range(1, 13):
        if abs(a) < 1e-6:
            c[r] = (-a * _POLYGAMMA_1[r] - 0.5 * a * a * _POLYGAMMA_1[r + 1]) / _FACTORIAL[r]
        else:
            c[r] = (_POLYGAMMA_1[r - 1] - psi[r - 1]) / _FACTORIAL[r]
        # Exponentiate the series through this order.
        t = 0.0
        for j in range(1, r + 1):
            t += j * c[j] * g[r - j]
        g[r] = t / r
    # W[k] is g[k+1]/a, using the small-a expansion near a=0.
    W = np.zeros(12)
    V = np.zeros(12)
    for k in range(12):
        if a == 0.0:
            W[k] = -_POLYGAMMA_1[k+1] / _FACTORIAL[k+1]
        elif abs(a) < 1e-6:
            W[k] = c[k+1] / a
        else:
            W[k] = g[k+1] / a
        V[k] = g[k+1] + (W[k-1] if k >= 1 else 0.0)
        out[k+1, 0] = a * _FACTORIAL[k] * W[k]
        for l in range(k+1):
            out[k+1, l+1] = a * (_FACTORIAL[k] / _FACTORIAL[l]) * V[k-l] + (1.0 if l == k else 0.0)
        out[k+1, k+2] = a / (k + 1)
    return out


# ---------------------------------------------------------------------------
# 2024 profile functions (2412.15164 Table 2, Hoang et al. 1411.6633)
# ---------------------------------------------------------------------------
def _zeta_join(a1, b1, a2, b2, t1, t2, t):
    """Smooth piecewise-quadratic join of two lines l1(t)=a1+b1*t, l2(t)=a2+b2*t on [t1, t2]."""
    if t <= t1:
        return a1 + b1 * t
    if t >= t2:
        return a2 + b2 * t
    tm = 0.5 * (t1 + t2)
    # Exact C^1 two-quadratic spline: solve for value at tm so derivatives match
    dt = t2 - t1
    y1 = a1 + b1 * t1
    y2 = a2 + b2 * t2
    # p1(t) = y1 + b1*(t-t1) + c1*(t-t1)^2 on [t1, tm]
    # p2(t) = y2 + b2*(t-t2) + c2*(t-t2)^2 on [tm, t2]
    # Matching p1(tm)=p2(tm) and p1'(tm)=p2'(tm) gives closed form:
    h = 0.5 * dt
    # b1 + 2 c1 h = b2 - 2 c2 h  => c1 + c2 = (b2 - b1)/(2h)
    # y1 + b1 h + c1 h^2 = y2 - b2 h + c2 h^2 => c2 - c1 = (y1 - y2 + (b1 + b2)*h) / h^2
    s_plus = (b2 - b1) / (2.0 * h)
    s_minus = (y1 - y2 + (b1 + b2) * h) / (h * h)
    c1 = 0.5 * (s_plus - s_minus)
    c2 = 0.5 * (s_plus + s_minus)
    if t <= tm:
        d = t - t1
        return y1 + b1 * d + c1 * d * d
    else:
        d = t - t2
        return y2 + b2 * d + c2 * d * d


def profiles_2024(tau: float, Q: float, params: dict = None):
    """Returns (mu_H, mu_J, mu_s, R, mu_ns) for 2024 profile functions."""
    p = {
        "mus0": 1.1, "R0": 0.7,
        "n0": 2.0, "n1": 10.0,
        "t2": 0.25, "ts": 0.40,
        "rs": 2.0, "eJ": 0.0, "eH": 1.0, "ns": 0.0,
    }
    if params:
        p.update(params)
    t = max(0.0, min(0.5, tau))
    mu_H = p["eH"] * Q
    t0 = p["n0"] / Q
    t1 = p["n1"] / Q
    t2 = p["t2"]
    ts = p["ts"]
    rs = p["rs"]
    if t < t0:
        mu_s = p["mus0"]
        R = p["R0"]
    elif t < t1:
        mu_s = _zeta_join(p["mus0"], 0.0, 0.0, rs * mu_H, t0, t1, t)
        R = _zeta_join(p["R0"], 0.0, 0.0, rs * mu_H, t0, t1, t)
    elif t < t2:
        mu_s = rs * mu_H * t
        R = mu_s
    elif t < ts:
        mu_s = _zeta_join(0.0, rs * mu_H, mu_H, 0.0, t2, ts, t)
        R = mu_s
    else:
        mu_s = mu_H
        R = mu_s
    if t <= ts:
        mu_J = (1.0 + p["eJ"] * (t - ts)**2) * math.sqrt(mu_H * mu_s)
    else:
        mu_J = mu_H
    mu_ns = mu_H - 0.5 * p["ns"] * (mu_H - mu_J)
    return mu_H, mu_J, mu_s, R, mu_ns


# ---------------------------------------------------------------------------
# Analytic O(alpha_s) non-singular f_1(tau) and Weinzierl NNLO f_2, f_3
# ---------------------------------------------------------------------------
def f1_nonsing(tau: float) -> float:
    """Exact analytic O(alpha_s) non-singular d(sigma_ns)/dtau / sigma_0 in units alpha_s/(2pi)."""
    if tau <= 0.0:
        return 0.0
    sing = (4.0 / (3.0 * tau)) * (3.0 + 4.0 * math.log(tau))
    if tau >= 1.0 / 3.0:
        return sing
    full = (4.0 / (3.0 * tau)) * (
        3.0 * (tau + 1.0) * (3.0 * tau - 1.0)
        + 2.0 * (3.0 * tau - 2.0 / (1.0 - tau)) * math.log(tau / (1.0 - 2.0 * tau))
    )
    return full + sing


def _singular_fo_at_muQ(tau: float, order: int = 3):
    """
    Exact fixed-order singular distribution (1/sigma_0) d(sigma_s)/dtau at mu=Q,
    returning (c1, c2, c3) in powers of alpha_s/(2pi)!
    Evaluated directly from H * J * S convolution with mu_H=mu_J=mu_S=Q (omega=0).
    """
    if tau <= 0.0:
        return (0.0, 0.0, 0.0)
    # Using xi = 1.0 so x = tau, and evaluating L_n(tau) = ln^n(tau)/tau for tau > 0
    h = hard_coeffs(0.0, 3)  # powers of alpha_s
    J = _shift_plus_coeffs(J_RAW, math.log(tau))
    S = _shift_plus_coeffs(S_RAW, math.log(tau))
    # Multiply J_m * S_n * V_k^{mn} keeping exact powers of alpha_s up to 3, for l >= 0
    # Note for a = 0: V_l^k(0) = delta_{l,k} for 0 <= l <= k, and 0 for l=-1 or k+1!
    c_as = np.zeros(4, dtype=np.float64)  # powers of alpha_s
    inv_tau = 1.0 / tau
    # At xi = Q*tau, mu_J = mu_S = Q: xJ = xS = tau and u = k/xi = 1.0, so ln(u) = 0 (only k = 0 survives!)
    for pJ in range(4):
        for pS in range(4 - pJ):
            for pH in range(4 - pJ - pS):
                ptot = pJ + pS + pH
                if ptot == 0 or ptot > order:
                    continue
                hp = h[pH]
                if hp == 0.0:
                    continue
                val = 0.0
                for m in range(-1, 6):
                    jm = J[m + 1, pJ]
                    if jm == 0.0:
                        continue
                    for n in range(-1, 6):
                        sn = S[n + 1, pS]
                        if sn == 0.0:
                            continue
                        val += jm * sn * VKMN[m + 1, n + 1, 1]  # index 1 == k=0
                c_as[ptot] += hp * val * inv_tau
    # Convert from powers of alpha_s to powers of alpha_s/(2pi)
    return (c_as[1] * (2.0 * PI), c_as[2] * (2.0 * PI)**2, c_as[3] * (2.0 * PI)**3)


class NonSingularModel:
    """
    Constructs exact f_1(tau) (analytic) and f_2(tau), f_3(tau) (Weinzierl 2009
    Table 1 minus exact fixed-order singular series at mu = Q), in units of
    alpha_s/(2pi), normalized to sigma_0.
    """
    def __init__(self, weinzierl_path: str):
        with open(weinzierl_path) as f:
            rows = json.load(f)["rows"]
        taus = np.array([r["tau"] for r in rows], dtype=np.float64)
        A = np.array([r["A"] for r in rows], dtype=np.float64)
        B = np.array([r["B"] for r in rows], dtype=np.float64)
        C = np.array([r["C"] for r in rows], dtype=np.float64)
        dA = np.array([r["dA"] for r in rows], dtype=np.float64)
        dB = np.array([r["dB"] for r in rows], dtype=np.float64)
        dC = np.array([r["dC"] for r in rows], dtype=np.float64)
        self.taus = taus
        self.A = A; self.B = B; self.C = C
        self.dA = dA; self.dB = dB; self.dC = dC

        # Exact tau-weighted bin-averaged singular subtraction matching Weinzierl 0904.1077 Table 1:
        # Table 1 reports (1/dtau) int tau (dsigma/dtau) dtau; thrust_json divides by tau_c!
        glx, glw = np.polynomial.legendre.leggauss(12)
        s1 = np.zeros_like(taus)
        s2 = np.zeros_like(taus)
        s3 = np.zeros_like(taus)
        f1_ex = np.zeros_like(taus)
        for i, t in enumerate(taus):
            if i == 0:
                c1, c2, c3 = _singular_fo_at_muQ(t, 3)
                s1[i] = c1; s2[i] = c2; s3[i] = c3
                f1_ex[i] = f1_nonsing(t)
            else:
                ts_b = t + 0.005 * glx
                acc = np.zeros(3, dtype=np.float64)
                f1a = 0.0
                for tb, wb in zip(ts_b, glw):
                    c1, c2, c3 = _singular_fo_at_muQ(float(tb), 3)
                    acc[0] += wb * tb * c1
                    acc[1] += wb * tb * c2
                    acc[2] += wb * tb * c3
                    f1a += wb * tb * f1_nonsing(float(tb))
                s1[i] = 0.5 * acc[0] / t
                s2[i] = 0.5 * acc[1] / t
                s3[i] = 0.5 * acc[2] / t
                f1_ex[i] = 0.5 * f1a / t
        self.s1 = s1; self.s2 = s2; self.s3 = s3
        self.f1_diff_max = float(np.max(np.abs((A[1:35] - s1[1:35]) - f1_ex[1:35]) / np.maximum(1.0, np.abs(A[1:35]))))
        self.f2_pts = B - s2
        self.f3_pts = C - s3

        # Smooth splines for full FO A, B, C (used for pure FO NNLO fits!)
        # For FO in tau in [0.04, 0.35], restrict to tau <= 0.40 where Table 1 is smooth
        self.sp_A = CubicSpline(taus, A, extrapolate=True)
        self.sp_B = CubicSpline(taus, B, extrapolate=True)
        self.sp_C = CubicSpline(taus, C, extrapolate=True)

        # For non-singular f2, f3: fit smooth log-poly for small tau (<= 0.095)
        # avoiding Weinzierl tau=0.005 bin noise, and spline above 0.095!
        mask_f2 = (taus >= 0.015) & (taus <= 0.355)
        lt2 = np.log(taus[mask_f2])
        # Weighted polyfit in log(tau) for f2 (deg 4) and f3 (deg 4)
        w2 = 1.0 / np.maximum(dB[mask_f2], 1e-6)
        w3 = 1.0 / np.maximum(dC[mask_f2], 1e-6)
        mask_sm2 = (taus >= 0.015) & (taus <= 0.14)
        mask_sm3 = (taus >= 0.025) & (taus <= 0.16)
        self.p_f2_sm = np.polyfit(np.log(taus[mask_sm2]), self.f2_pts[mask_sm2], deg=3, w=1.0 / dB[mask_sm2])
        self.p_f3_sm = np.polyfit(np.log(taus[mask_sm3]), self.f3_pts[mask_sm3], deg=3, w=1.0 / dC[mask_sm3])

        # Smooth cubic spline on tau >= 0.015 for f2, tau >= 0.025 for f3
        m2 = taus >= 0.015
        m3 = taus >= 0.025
        # Light smoothing via weighted fit on [0.025, 0.39] for noisy f3
        # Keep Weinzierl C accurate within dC!
        self.sp_f2 = CubicSpline(taus[m2], self.f2_pts[m2], extrapolate=True)
        # Use weighted smoothing spline for f3 so Monte Carlo noise in C doesn't wiggle fits
        from scipy.interpolate import UnivariateSpline
        m3s = (taus >= 0.025) & (taus <= 0.385)
        self.sp_f3 = UnivariateSpline(taus[m3s], self.f3_pts[m3s], w=1.0 / dC[m3s], s=len(taus[m3s]) * 1.2)
        self.f3_chi2_dof = float(
            np.mean(((self.sp_f3(taus[m3s]) - self.f3_pts[m3s]) / dC[m3s])**2)
        )
        # Also raw spline for FO sensitivity check
        m_fo = (taus >= 0.025) & (taus <= 0.385)
        self.sp_C_smooth = UnivariateSpline(taus[m_fo], C[m_fo], w=1.0 / dC[m_fo], s=len(taus[m_fo]) * 1.2)

    def f_ns(self, tau: float, mu_ns: float, Q: float, as_mz: float, order: int = 3, a2_pre: float = None) -> float:
        """Non-singular (1/sigma_0) d(sigma_ns)/dtau at order=1,2,3."""
        if tau <= 1e-6 or tau > 0.42:
            return 0.0
        a2 = a2_pre if a2_pre is not None else alpha_s_run(mu_ns, as_mz, nloop=min(4, order + 1)) / (2.0 * PI)
        L = math.log(mu_ns / Q)
        f10 = f1_nonsing(tau)
        val = a2 * f10
        if order >= 2:
            if tau < 0.015:
                t_eff = max(tau, 0.005)
                f20 = float(np.polyval(self.p_f2_sm, math.log(t_eff)))
            elif tau <= 0.385:
                f20 = float(self.sp_f2(tau))
            else:
                f20 = 0.0
            # With a2 = alpha_s/(2*pi) the log coefficient is beta_0 * f10.
            f21 = BETA0 * f10
            val += a2**2 * (f20 + f21 * L)
        if order >= 3:
            if tau < 0.025:
                t_eff = max(tau, 0.008)
                f30 = float(np.polyval(self.p_f3_sm, math.log(t_eff)))
            elif tau <= 0.385:
                f30 = float(self.sp_f3(tau))
            else:
                f30 = 0.0
            # f_{31} = (beta_1/2) f_{10} + 2 beta_0 f_{20}; f_{32} = beta_0^2 f_{10}
            f31 = 0.5 * BETA1 * f10 + 2.0 * BETA0 * f20
            f32 = BETA0**2 * f10
            val += a2**3 * (f30 + f31 * L + f32 * L * L)
        return val

    def f_ns_orders(self, tau, mu_ns, Q, a2, order):
        """Batch form of f_ns, returning all partial sums for the convolution."""
        out = np.zeros((4, len(tau)))
        active = (tau > 1e-4) & (tau <= 0.42)
        t = tau[active]
        L = math.log(mu_ns / Q)
        f10 = np.array([f1_nonsing(ti) for ti in t])
        out[1, active] = a2 * f10
        if order >= 2:
            f20 = np.zeros_like(t)
            lo = t < 0.015
            mid = (~lo) & (t <= 0.385)
            if np.any(lo):
                f20[lo] = np.polyval(self.p_f2_sm, np.log(np.maximum(t[lo], 0.005)))
            f20[mid] = self.sp_f2(t[mid])
            out[2, active] = out[1, active] + a2**2 * (f20 + BETA0 * f10 * L)
        if order >= 3:
            f30 = np.zeros_like(t)
            lo = t < 0.025
            mid = (~lo) & (t <= 0.385)
            if np.any(lo):
                f30[lo] = np.polyval(self.p_f3_sm, np.log(np.maximum(t[lo], 0.008)))
            f30[mid] = self.sp_f3(t[mid])
            f31 = 0.5 * BETA1 * f10 + 2.0 * BETA0 * f20
            f32 = BETA0**2 * f10
            out[3, active] = out[2, active] + a2**3 * (f30 + f31 * L + f32 * L * L)
        return out

    def fo_dsigma_dtau(self, tau: float, Q: float, as_mz: float, x_mu: float = 1.0,
                       order: int = 3, norm_to_tot: bool = True, smooth_C: bool = True) -> float:
        """Pure fixed-order (1/sigma_tot or 1/sigma_0) d(sigma)/dtau at mu_R = x_mu * Q."""
        if tau < 0.015 or tau > 0.39:
            return 0.0
        muR = x_mu * Q
        a2 = alpha_s_run(muR, as_mz, nloop=min(4, order + 1)) / (2.0 * PI)
        lR = math.log(x_mu)
        A = float(self.sp_A(tau))
        B = float(self.sp_B(tau))
        C = float(self.sp_C_smooth(tau) if smooth_C else self.sp_C(tau))
        # Normalized to sigma_0:
        B_mu = B + A * BETA0 * lR
        C_mu = C + 2.0 * B * BETA0 * lR + A * (0.5 * BETA1 * lR + BETA0**2 * lR * lR)
        if not norm_to_tot:
            val = a2 * A
            if order >= 2: val += a2**2 * B_mu
            if order >= 3: val += a2**3 * C_mu
            return val
        # Normalize to sigma_tot including the running of its order-a2 term.
        Bn = B + A * (BETA0 * lR - SIG1)
        Cn = C + B * (2.0 * BETA0 * lR - SIG1) + A * (0.5 * BETA1 * lR + BETA0**2 * lR * lR - 2.0 * BETA0 * SIG1 * lR + SIG1**2 - SIG2)
        val = a2 * A
        if order >= 2: val += a2**2 * Bn
        if order >= 3: val += a2**3 * Cn
        return val


# ---------------------------------------------------------------------------
# Gauss-Legendre rule on [0, 1]
# ---------------------------------------------------------------------------
@lru_cache(maxsize=None)
def _unit_legendre(n):
    """Gauss-Legendre nodes and weights on [0,1] of the requested order."""
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


def _sf_and_derivs(k: np.ndarray, lam: float):
    """Returns (F, F', F'', F''') evaluated at array k >= 0."""
    # F(k) = C * k^3 * exp(-b k), b = 4/lam, C = b^4 / 6
    b = 4.0 / lam
    z = b * k
    pref = b * (z**3) * np.exp(-z) / 6.0
    # Using d/dz [z^3 e^{-z}]:
    #   f   = z^3 e^{-z}
    #   f'  = (3 z^2 - z^3) e^{-z}
    #   f'' = (6 z - 6 z^2 + z^3) e^{-z}
    #   f'''= (6 - 18 z + 9 z^2 - z^3) e^{-z}
    ez = np.exp(-z) / 6.0
    F0 = b * (z**3) * ez
    F1 = (b**2) * (3.0 * z**2 - z**3) * ez
    F2 = (b**3) * (6.0 * z - 6.0 * z**2 + z**3) * ez
    F3 = (b**4) * (6.0 - 18.0 * z + 9.0 * z**2 - z**3) * ez
    return F0, F1, F2, F3


# ---------------------------------------------------------------------------
# Order-by-order hard, jet and soft convolution
# ---------------------------------------------------------------------------
@njit
def _convolution_coeffs(order, max_r, as_H, as_J, as_S, a_exp, psi, h, e_del, Jsh, Ssh):
    # Compute P(Q, xi*u, mu_J) coefficient c_l^{(p)} of L_l^a(u) at total order p=0..order
    # for l = -1 .. 10 (max m+n+2)
    c_l = np.zeros((13, 4), dtype=np.float64)  # [l+1][deriv r] ALREADY multiplied by as_H^pH as_J^pJ as_S^pS e_del[r, pD]
    # Precompute V_l^k(a_exp) for k = -1..11
    Vlk_list = _V_table(a_exp, psi)

    # Order-by-order expansion of H * J * S * exp(-2 delta d/dk) up to total perturbative power p <= order
    # Note: pH + pJ + pS + pD <= order
    asH_p = (1.0, as_H, as_H**2, as_H**3)
    asJ_p = (1.0, as_J, as_J**2, as_J**3)
    asS_p = (1.0, as_S, as_S**2, as_S**3)

    # Combine (H, e_del) weights per (p_rest, r) first for speed:
    # We need sum_{pH + pD <= order - pJ - pS} h[pH]*asH^pH * e_del[r, pD]*asS^pD
    w_hd = np.zeros((4, max_r + 1), dtype=np.float64)  # [p_max][r] = cumulative sum up to p_max
    for r in range(max_r + 1):
        for p_max in range(order + 1):
            s = 0.0
            for pH in range(p_max + 1):
                for pD in range(p_max - pH + 1):
                    s += h[pH] * asH_p[pH] * e_del[r, pD] * asS_p[pD]
            w_hd[p_max, r] = s

    # Sum over m, n, pJ, pS
    for pJ in range(order + 1):
        for pS in range(order - pJ + 1):
            rem = order - pJ - pS
            # Skip if no J or S contribution
            w_r = w_hd[rem]  # length max_r+1
            fac_as = asJ_p[pJ] * asS_p[pS]
            for m in range(-1, 6):
                jm = Jsh[m + 1, pJ]
                if jm == 0.0:
                    continue
                for n in range(-1, 6):
                    sn = Ssh[n + 1, pS]
                    if sn == 0.0:
                        continue
                    js = jm * sn * fac_as
                    kmax = m + n + 1
                    for k in range(-1, kmax + 1):
                        vk = VKMN[m + 1, n + 1, k + 1]
                        if vk == 0.0:
                            continue
                        coeff_k = js * vk
                        vlk = Vlk_list[k + 1]
                        for l in range(-1, k + 2):
                            val = coeff_k * vlk[l + 1]
                            for r in range(max_r + 1):
                                c_l[l + 1, r] += val * w_r[r]

    return c_l


# ---------------------------------------------------------------------------
# Main SCET resummed differential cross section evaluator
# ---------------------------------------------------------------------------
def eval_scet_thrust(
    tau: float,
    Q: float,
    as_mz: float,
    Omega1: float,
    ns_model: NonSingularModel,
    order: int = 3,           # 1=NLL'+LO, 2=NNLL'+NLO, 3=N3LL'+NNLO
    np_mode: str = "rgap_sf", # 'rgap_sf', 'msbar_sf', 'shift', 'partonic'
    profile_params: dict = None,
    sigma_np: float = 0.006,
    n_quad: int = 32,
    ope_profiles: bool = True,
    use_delta0: bool = True,
    omega2_scale: float = 1.0,  # optional shape-function width tweak (1.0 = default eq:shapeFun)
    return_parts: bool = False,
) -> float:
    """
    Evaluates (1/sigma_0) d(sigma)/d(tau) at hadron level with exact
    order-by-order renormalon subtraction in the R-gap scheme.
    """
    if tau <= 1e-5 or tau >= 0.42:
        return 0.0

    # OPE-compatible profile shift (2412.15164 eq:hadronleveldistrv1)
    if np_mode == "rgap_sf" and ope_profiles:
        d10, d20, d30 = delta_coeffs(R0_REF, MU0_REF, order)
        as0 = alpha_s_run(MU0_REF, as_mz, nloop=min(4, order + 1))
        del0 = math.exp(GE) * R0_REF * (d10 * as0 + d20 * as0**2 + d30 * as0**3)
        tau_prof = max(1e-4, tau - 2.0 * (Omega1 + del0) / Q)
    elif np_mode in ("msbar_sf", "shift") and ope_profiles:
        tau_prof = max(1e-4, tau - 2.0 * Omega1 / Q)
    else:
        tau_prof = tau

    mu_H, mu_J, mu_s, R, mu_ns = profiles_2024(tau_prof, Q, profile_params)
    # Guard against unphysical scales at very low Q
    mu_s = max(mu_s, 0.9)
    R = max(R, 0.65)
    mu_J = max(mu_J, mu_s)
    mu_H = max(mu_H, mu_J)

    as_H = alpha_s_run(mu_H, as_mz, nloop=min(4, order + 1))
    as_J = alpha_s_run(mu_J, as_mz, nloop=min(4, order + 1))
    as_S = alpha_s_run(mu_s, as_mz, nloop=min(4, order + 1))

    # Evolution factors U_H and E_S prefactor (without xi)
    KH = K_kernel(-1.0, GAMMA_H, mu_J, mu_H, as_mz, order=order)
    wH = omega_kernel(-1.0, mu_J, mu_H, as_mz, order=order)
    UH = math.exp(2.0 * KH) * ((mu_H / Q)**2)**wH

    KS = K_kernel(-1.0, GAMMA_S, mu_J, mu_s, as_mz, order=order)
    wS = omega_kernel(-1.0, mu_J, mu_s, as_mz, order=order)
    a_exp = -2.0 * wS  # > 0 when mu_J > mu_s!

    # R-gap shift delta_bar(R, mu_s) - delta_bar(R0, mu0) and subtraction coeffs delta_i
    if np_mode == "rgap_sf":
        d0 = DELTA0_REF if use_delta0 else 0.0
        lam_sf = max(0.05, 2.0 * (Omega1 - d0))
        dbar = d0 + delta_bar_diff(R, mu_s, as_mz, order=order, R0=R0_REF, mu0=MU0_REF)
        d1, d2, d3 = delta_coeffs(R, mu_s, order=order)
        dc = math.exp(GE) * R * np.array([0.0, d1, d2, d3], dtype=np.float64)
        # Note exp(-2 delta d/dk) = sum_{r=0}^3 (-2 delta)^r / r! d^r/dk^r
        # Expanded in powers of as_S:
        #   r=0: p=0 -> 1
        #   r=1: (-2 dc[1]) as_S + (-2 dc[2]) as_S^2 + (-2 dc[3]) as_S^3
        #   r=2: (2 dc[1]^2) as_S^2 + (4 dc[1] dc[2]) as_S^3
        #   r=3: (-(4/3) dc[1]^3) as_S^3
        e_del = np.zeros((4, 4), dtype=np.float64)  # [deriv r][power of as_S p]
        e_del[0, 0] = 1.0
        if order >= 1:
            e_del[1, 1] = -2.0 * dc[1]
        if order >= 2:
            e_del[1, 2] = -2.0 * dc[2]
            e_del[2, 2] = 2.0 * dc[1]**2
        if order >= 3:
            e_del[1, 3] = -2.0 * dc[3]
            e_del[2, 3] = 4.0 * dc[1] * dc[2]
            e_del[3, 3] = -(4.0 / 3.0) * dc[1]**3
    elif np_mode == "msbar_sf":
        lam_sf = max(0.05, 2.0 * Omega1)
        dbar = 0.0
        e_del = np.zeros((4, 4), dtype=np.float64)
        e_del[0, 0] = 1.0
    elif np_mode == "shift":
        lam_sf = 0.0
        dbar = Omega1
        e_del = np.zeros((4, 4), dtype=np.float64)
        e_del[0, 0] = 1.0
    elif np_mode == "partonic":
        lam_sf = 0.0
        dbar = 0.0
        e_del = np.zeros((4, 4), dtype=np.float64)
        e_del[0, 0] = 1.0
    else:
        raise ValueError(f"Unknown np_mode={np_mode}")

    # Effective upper scale xi = Q*tau - 2*dbar
    xi = Q * tau - 2.0 * dbar
    if xi <= 1e-4:
        return 0.0

    # Shifted J and S coefficients at xJ = xi*Q/mu_J^2, xS = xi/mu_S
    Jsh = _shift_plus_coeffs(J_RAW, math.log(xi * Q / (mu_J * mu_J)))
    Ssh = _shift_plus_coeffs(S_RAW, math.log(xi / mu_s))
    h = hard_coeffs(math.log(mu_H / Q), order=order)

    # E_S prefactor including Q / xi (so result is d(sigma)/d(tau), dimensionless!)
    ES = (Q / xi) * math.exp(2.0 * KS) * ((xi / mu_s)**a_exp) * math.exp(-GE * a_exp) / sp_gamma(1.0 + a_exp)

    max_r = 3 if np_mode == "rgap_sf" else 0
    psi = polygamma(np.arange(12), 1.0 + a_exp)
    c_l = _convolution_coeffs(order, max_r, as_H, as_J, as_S, a_exp, psi, h, e_del, Jsh, Ssh)

    # Now evaluate integral over u in [0, 1] of L_l^a(u) * [xi * F^{(r)}(xi*(1-u))]
    if np_mode in ("shift", "partonic"):
        # Pure delta function at k = 2*dbar => u = 1 (since xi = Q*tau - 2*dbar)!
        # L_{-1}^a(1) = 0; L_l^a(1) = (d^l/da^l)[1^{a-1}] = delta_{l,0}!
        sig_val = UH * ES * c_l[1, 0]
        ns_val = ns_model.f_ns(tau - 2.0 * dbar / Q, mu_ns, Q, as_mz, order=order)
    else:
        # R-gap or MS-bar shape function convolution (exact derivatives F0..F3!)
        # Note optional omega2_scale changes shape function width/exponent:
        #   if omega2_scale == 1.0: standard cubic gamma F ~ k^3 e^{-4k/lam} (Omega2/Omega1^2 = 1.25)
        #   for general shape alpha > 0: F ~ k^alpha e^{-(alpha+1) k / lam} (Omega2/Omega1^2 = (alpha+2)/(alpha+1))
        u_arr, wu_arr = _unit_legendre(n_quad)
        # Note k' = xi * (1 - u); as u -> 0, k' -> xi where F^{(r)}(xi) = g_0^{(r)}.
        # Also as u -> 0, u^{a-1} ln^l(u) needs accurate integration if xi/lam_sf is large
        # (because F^{(r)}(xi*(1-u)) varies on scale du ~ lam_sf/xi!).
        # Use a split rule to resolve the endpoints when lam_sf/xi is small.
        if omega2_scale == 1.0:
            F_0_at_0 = _sf_and_derivs(np.array([xi]), lam_sf)
            g0_vec = np.array([xi * f[0] for f in F_0_at_0])
            # Also for u=1 (k'=0), F=F'=F''=0, F'''=b^4.
            u_sp = min(0.8, max(0.05, 8.0 * lam_sf / xi))
            if u_sp < 0.8:
                u_all = np.concatenate([u_sp * u_arr, u_sp + (1.0 - u_sp) * u_arr])
                wu_all = np.concatenate([u_sp * wu_arr, (1.0 - u_sp) * wu_arr])
            else:
                u_all = u_arr
                wu_all = wu_arr
            # Also split near u = 1 (k' ~ lam_sf) for the F''' peak at k' = 0!
            u_hi_sp = max(u_sp, 1.0 - min(0.4, max(0.02, 8.0 * lam_sf / xi)))
            if u_hi_sp < 0.99 and u_hi_sp > u_sp + 0.02:
                u_all = np.concatenate([
                    u_sp * u_arr,
                    u_sp + (u_hi_sp - u_sp) * u_arr,
                    u_hi_sp + (1.0 - u_hi_sp) * u_arr,
                ])
                wu_all = np.concatenate([
                    u_sp * wu_arr,
                    (u_hi_sp - u_sp) * wu_arr,
                    (1.0 - u_hi_sp) * wu_arr,
                ])
            kp = xi * (1.0 - u_all)
            F0, F1, F2, F3 = _sf_and_derivs(kp, lam_sf)
            G_mat = [xi * F0, xi * F1, xi * F2, xi * F3]
        else:
            # For k^alpha exp(-b k), the raw moment ratio is
            # (alpha+2)/(alpha+1) = 1.25 * omega2_scale before clipping.
            rat = max(1.08, min(1.80, 1.25 * omega2_scale))
            alpha_sh = (2.0 - rat) / (rat - 1.0)
            b_sh = (alpha_sh + 1.0) / lam_sf
            def eval_F_gen(karr):
                z = b_sh * karr
                norm = b_sh / math.gamma(alpha_sh + 1.0)
                ez = norm * np.exp(-z)
                f0 = (z**alpha_sh) * ez
                # Analytic derivatives
                f1 = b_sh * (alpha_sh * z**(alpha_sh - 1.0) - z**alpha_sh) * ez
                f2 = b_sh**2 * (alpha_sh*(alpha_sh-1.0)*z**(alpha_sh-2.0) - 2.0*alpha_sh*z**(alpha_sh-1.0) + z**alpha_sh) * ez
                f3 = b_sh**3 * (alpha_sh*(alpha_sh-1.0)*(alpha_sh-2.0)*z**(alpha_sh-3.0)
                                - 3.0*alpha_sh*(alpha_sh-1.0)*z**(alpha_sh-2.0)
                                + 3.0*alpha_sh*z**(alpha_sh-1.0) - z**alpha_sh) * ez
                return f0, f1, f2, f3
            g0_vec = np.array([xi * f[0] for f in eval_F_gen(np.array([xi]))])
            u_hi_sp = 1.0 - min(0.5, max(0.05, 8.0 * lam_sf / xi))
            u_all = np.concatenate([u_hi_sp * u_arr, u_hi_sp + (1.0 - u_hi_sp) * u_arr])
            wu_all = np.concatenate([u_hi_sp * wu_arr, (1.0 - u_hi_sp) * wu_arr])
            kp = xi * (1.0 - u_all)
            F0, F1, F2, F3 = eval_F_gen(kp)
            G_mat = [xi * F0, xi * F1, xi * F2, xi * F3]

        # l = -1 term
        sig_sum = 0.0
        for r in range(max_r + 1):
            sig_sum += c_l[0, r] * g0_vec[r]

        # l = 0..11 terms using exact plus-function identity
        # Note: since G_mat[r](u) - g0_vec[r] ~ u near u=0, if u is tiny we avoid roundoff (well above 1e-8)
        ua = u_all**(a_exp - 1.0)
        ln_u = np.log(u_all)
        for r in range(max_r + 1):
            dg = G_mat[r] - g0_vec[r]
            w_dg = wu_all * ua * dg
            for l in range(0, 12):
                clr = c_l[l + 1, r]
                if abs(clr) < 1e-16:
                    continue
                sig_sum += clr * float(np.sum(w_dg * (ln_u**l)))
        sig_val = UH * ES * sig_sum

        # Global non-singular convolution with exp(-2 delta d/dk) F_tau(k - 2*dbar) (2412.15164 eq:nonSing, eq:Om1nonSing)
        # Integrate over k' = k - 2*dbar in [0, min(Q*tau - 2*dbar, 7*lam_sf)]
        k_max = min(xi, 7.0 * lam_sf)
        k_ns = k_max * u_arr
        wk_ns = k_max * wu_arr
        if omega2_scale == 1.0:
            Fn0, Fn1, Fn2, Fn3 = _sf_and_derivs(k_ns, lam_sf)
            Fn_list = [Fn0, Fn1, Fn2, Fn3]
        else:
            Fn_list = list(eval_F_gen(k_ns))
        # Effective F_ns(k') = sum_{r=0}^{max_r} (sum_{pD=0}^{order} e_del[r, pD] as_S^pD) Fn_list[r]
        # Note order-by-order expansion against f_ns at order (order - pD)!
        ns_val = 0.0
        t_shift = tau - (2.0 * dbar + k_ns) / Q
        # Evaluate f_ns at each order 1..order (compute a2 once!)
        a2_ns = alpha_s_run(mu_ns, as_mz, nloop=min(4, order + 1)) / (2.0 * PI)
        f_ns_ord = ns_model.f_ns_orders(t_shift, mu_ns, Q, a2_ns, order)
        asS_p = (1.0, as_S, as_S**2, as_S**3)
        for r in range(max_r + 1):
            for pD in range(order):
                wt = e_del[r, pD] * asS_p[pD]
                if wt == 0.0:
                    continue
                rem_o = order - pD
                if rem_o >= 1:
                    ns_val += wt * float(np.sum(wk_ns * Fn_list[r] * f_ns_ord[rem_o]))

    tot = sig_val + ns_val
    if return_parts:
        return tot, sig_val, ns_val
    return tot


# ---------------------------------------------------------------------------
# CFRMNO 3-jet dispersive power correction (2301.03607 eq:npshift, Fig. 2)
# ---------------------------------------------------------------------------
# Digitized thrust zeta(tau) from 2301.03607 Figures/plotzeta.pdf page 2
# (exact 2-jet limit zeta(0) = 2.0)
_ZETA_TAU_PTS = np.array([
    0.000, 0.002, 0.005, 0.010, 0.020, 0.035, 0.050, 0.075,
    0.100, 0.125, 0.150, 0.175, 0.200, 0.225, 0.250, 0.275, 0.300, 0.325, 0.333
], dtype=np.float64)
_ZETA_VAL_PTS = np.array([
    2.000, 1.480, 1.400, 1.350, 1.300, 1.270, 1.260, 1.280,
    1.315, 1.355, 1.400, 1.455, 1.520, 1.585, 1.645, 1.700, 1.738, 1.752, 1.750
], dtype=np.float64)
_ZETA_SPLINE = CubicSpline(_ZETA_TAU_PTS, _ZETA_VAL_PTS, extrapolate=True)


def zeta_thrust(tau: float, mode: str = "3j") -> float:
    if mode == "2j":
        return 2.0
    t = max(0.0, min(0.333, tau))
    return float(_ZETA_SPLINE(t))


def cfrmno_shift(tau: float, Q: float, as_mz: float, alpha0: float,
                 x_mu: float = 0.5, mu_I: float = 2.0, zeta_mode: str = "3j") -> float:
    """
    Linear dispersive shift for the fixed-order comparison. The implementation
    uses M = 1.490 (the n_f = 3 Milan factor) and five-flavour running.
    """
    M = 1.490
    muR = x_mu * Q
    aR = alpha_s_run(muR, as_mz, nloop=4)
    z2 = PI**2 / 6.0
    K1 = CA * (67.0 / 18.0 - PI**2 / 6.0) - 5.0 / 9.0 * NF
    K2 = (
        CA**2 * (245.0 / 24.0 - 67.0 / 9.0 * z2 + 11.0 / 6.0 * Z3 + 11.0 / 5.0 * z2**2)
        + CF * NF * (-55.0 / 24.0 + 2.0 * Z3)
        + CA * NF * (-209.0 / 108.0 + 10.0 / 9.0 * z2 - 7.0 / 3.0 * Z3)
        - NF**2 / 27.0
        + 0.5 * BETA0 * (CA * (808.0 / 27.0 - 28.0 * Z3) - 224.0 / 54.0 * NF)
    )
    # Exact Dokshitzer-Marchesini-Webber expansion of (1/mu_I) int_0^{mu_I} dmu alpha_s^{CMW}(mu)
    # in terms of alpha_s(mu_R), using mu da/dmu = -2 a [BETA0*(a/4pi) + BETA1*(a/4pi)^2]
    # and <ln^k(mu_R/mu)> = L+1 (k=1), L^2+2L+2 (k=2) (note 2301.03607 eq:npshift uses beta_0 = BETA0/4):
    L = math.log(muR / mu_I)
    t2 = (aR**2 / (2.0 * PI)) * (BETA0 * (L + 1.0) + K1)
    t3 = (aR**3 / (4.0 * PI**2)) * (
        BETA0**2 * (L**2 + 2.0 * L + 2.0)
        + 0.5 * BETA1 * (L + 1.0)
        + 2.0 * BETA0 * K1 * (L + 1.0)
        + K2
    )
    bracket = alpha0 - aR - t2 - t3
    # Note: 2301.03607 also adds quadratic term; here we include the pure linear shift
    return zeta_thrust(tau, zeta_mode) * M * (mu_I / Q) * (4.0 * CF / PI**2) * bracket


def eval_cfrmno_fo_bin(
    tau_lo: float, tau_hi: float, Q: float, as_mz: float, alpha0: float,
    ns_model: NonSingularModel, x_mu: float = 0.5, zeta_mode: str = "3j", order: int = 3
) -> float:
    """
    Scheme (a) of 2301.03607: Sigma(tau - delta_tau(tau)), averaged over bin [tau_lo, tau_hi]
    via d/dtau Sigma(tau - delta_tau(tau)) = (1 - d(delta_tau)/dtau) dsigma/dtau(tau - delta_tau).
    """
    # Estimate the shift derivative by a centred finite difference.
    def _d_shifted(t):
        eps = 1e-4
        d0 = cfrmno_shift(t, Q, as_mz, alpha0, x_mu=x_mu, zeta_mode=zeta_mode)
        dp = cfrmno_shift(t + eps, Q, as_mz, alpha0, x_mu=x_mu, zeta_mode=zeta_mode)
        dm = cfrmno_shift(max(0.0, t - eps), Q, as_mz, alpha0, x_mu=x_mu, zeta_mode=zeta_mode)
        deriv = (dp - dm) / (t + eps - max(0.0, t - eps))
        t_eff = t - d0
        if t_eff < 0.02 or t_eff > 0.38:
            return 0.0
        return (1.0 - deriv) * ns_model.fo_dsigma_dtau(t_eff, Q, as_mz, x_mu=x_mu, order=order, norm_to_tot=True)

    # 4-pt GL inside bin
    x, w = legendre(4)
    ts = 0.5 * (tau_hi - tau_lo) * x + 0.5 * (tau_hi + tau_lo)
    vals = [_d_shifted(float(t)) for t in ts]
    return float(0.5 * np.sum(w * vals))


# ---------------------------------------------------------------------------
# Fixed-scale Laplace diagnostic with f1, f2 and f3 (2502.01570 Appendix)
# ---------------------------------------------------------------------------
def _laplace_fn_1to3(lam: complex, n_order: int = 3):
    """Exact f_1, f_2, f_3 from 2502.01570 Appendix (beta_0 here = BETA0/4)."""
    b0 = (11.0 * CA - 2.0 * NF) / 12.0
    b1 = (17.0 * CA**2 - 5.0 * CA * NF - 3.0 * CF * NF) / 24.0
    b2 = BETA2 / 64.0
    A1 = CF
    A2 = 0.5 * CF * ((67.0 / 18.0 - PI**2 / 6.0) * CA - 5.0 * NF / 9.0)
    A3 = (
        (25.0 + 3.0 * PI**2) / 243.0 * NF**2
        + (288.0 * Z3 - 72.0 * PI**2 - 2381.0) / 324.0 * NF
        + (77515.0 - 390.0 * PI**2 - 35640.0 * Z3 + 198.0 * PI**4) / 1080.0
    )
    B1 = -1.5 * CF
    B2 = (
        CA * CF * (1.5 * Z3 - 57.0 / 16.0 + 11.0 * PI**2 / 24.0)
        + CF**2 * (-3.0 * Z3 + PI**2 / 4.0 - 3.0 / 16.0)
        + CF * NF * (5.0 / 8.0 - PI**2 / 12.0)
    )
    lb = 1.0 - lam
    lt = 1.0 - 2.0 * lam
    llb = np.log(lb)
    llt = np.log(lt)
    f1 = np.where(np.abs(lam) > 1e-10, -(A1 / (b0 * lam)) * (lt * llt - 2.0 * lb * llb), 0.0)
    if n_order == 1:
        return f1, 0.0, 0.0
    f2 = (
        (A2 / b0**2) * np.log(lt / lb**2)
        + (2.0 * GE * A1 / b0) * np.log(lt / lb)
        + (A1 * b1 / b0**3) * (llb**2 - 0.5 * llt**2 - np.log(lt / lb**2))
        + (B1 / b0) * llb
    )
    if n_order == 2:
        return f1, f2, 0.0
    f3 = (
        -A3 * lam**2 / (b0**2 * lb * lt)
        + (b1 * A2 / (b0**3 * lb * lt)) * (3.0 * lam**2 + lb * llt - 2.0 * lt * llb)
        - 2.0 * GE * A2 * lam / (b0 * lb * lt)
        + GE**2 * A1 * lam * (2.0 * lam - 3.0) / (lb * lt)
        - (2.0 * b1 * GE * A1 / (b0**2 * lb * lt)) * (lt * llb - lb * llt - lam)
        - (b1**2 * A1 / b0**4) * (
            lam**2 / (lb * lt) - (llb / lb) * (2.0 * lam + llb)
            + 0.5 * llt**2 / lt + 2.0 * lam * llt / lt
        )
        - (b2 * A1 / (b0**3 * lb * lt)) * (lam**2 + lb * lt * (llt - 2.0 * llb))
        - B2 * lam / (b0 * lb)
        + (B1 * b1 / (b0**2 * lb)) * (lam + llb)
        - GE * B1 * lam / lb
    )
    return f1, f2, f3


def eval_laplace_cumulant(tau: float, Q: float, as_mz: float, n_order: int = 3) -> float:
    """
    Minimal-Prescription inverse Laplace transform of Sigma(tau, alpha_s(Q))
    from 2502.01570 eq:sigma, eq:ffun (pure partonic, C=1 factor excluded or included).
    """
    a = alpha_s_run(Q, as_mz, nloop=4)
    ap = a / PI
    b0 = (11.0 * CA - 2.0 * NF) / 12.0
    # Contour: N = c + t * exp(i * phi), c = 2.0, phi = 0.72*pi (Minimal Prescription)
    c = 2.0
    phi = 0.72 * PI
    ep = np.exp(1j * phi)
    # Gauss-Legendre on the contour parameter with a quadratic map
    # For tau >= 0.01, exp(N*tau) decays fast as exp(t*cos(phi)*tau)
    t_max = 60.0 / max(tau, 0.01)
    x, w = legendre(96)
    # Map s in [0,1] -> t = t_max * s^2 (clusters near t=0)
    s = 0.5 * (x + 1.0)
    ws = 0.5 * w
    t = t_max * s * s
    dt = 2.0 * t_max * s * ws
    N = c + t * ep
    L = np.log(N)
    lam = b0 * ap * L
    f1, f2, f3 = _laplace_fn_1to3(lam, n_order=n_order)
    F = L * f1 + f2 + ap * f3
    integrand = (ep / N) * np.exp(N * tau + F)
    return float(np.imag(np.sum(dt * integrand)) / PI)


# ---------------------------------------------------------------------------
# Self-test / validation against Weinzierl 2009 & 2412.15164 & 1006.3080
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    import time
    ns = NonSingularModel(Path(__file__).resolve().parent / "data" / "weinzierl_thrust.json")
    print("=== VALIDATION OF thrust_theory.py ===")
    print(f"1. O(alpha_s) A - s1 vs weighted f1, maximum discrepancy / max(1, |A|): {ns.f1_diff_max:.3e}, "
          f"(pointwise f1, tau>=0.025): {float(np.max(np.abs((ns.A[2:35] - ns.s1[2:35]) - np.array([f1_nonsing(t) for t in ns.taus[2:35]])) / np.maximum(1.0, np.abs(ns.A[2:35])))):.3e}")
    print(f"2. f3 weighted residual sum of squares per point vs Weinzierl Table 1: {ns.f3_chi2_dof:.3f}")
    # Check 4-loop alpha_s vs 1006.3080 eq:alphas
    for mu in (2.0, 10.0, 44.0, 91.1876, 189.0, 206.0):
        a = alpha_s_run(mu, 0.1180)
        print(f"   alpha_s({mu:7.2f} GeV) = {a:.6f}")

    # Check delta_2(R, R) and delta_3(R, R) vs 2412.15164 Table 1
    d1, d2, d3 = delta_coeffs(2.0, 2.0, 3)
    d20_R = d2 * math.exp(GE) * (4.0 * PI)**2
    d30_R = d3 * math.exp(GE) * (4.0 * PI)**3
    print(f"3. R-gap coeffs: d20^R = {d20_R:.3f} (2412.15164: -43.954), d30^R = {d30_R:.2f} (2412.15164: -1954.45)")

    # Check delta_bar_diff(2->10 GeV)
    print(f"4. delta_bar(10,10) - delta_bar(2,2) = {delta_bar_diff(10.0, 10.0, 0.114, 3):+.4f} GeV")

    # Check fixed-order singular subtraction consistency for f2, f3
    print("5. Sample non-singular (alpha_s/2pi)^n vs Weinzierl full:")
    for t in (0.025, 0.055, 0.105, 0.155, 0.255, 0.325):
        i = int(np.argmin(np.abs(ns.taus - t)))
        print(f"   tau={t:.3f}: f1={f1_nonsing(t):+8.2f} (A={ns.A[i]:+8.2f}), "
              f"f2={ns.f2_pts[i]:+9.1f} (B={ns.B[i]:+9.1f}), f3={ns.f3_pts[i]:+10.0f} (C={ns.C[i]:+10.0f})")

    # Check SCET partonic (omega=0) vs Weinzierl FO at mu=Q=91.2, alpha_s=0.114
    t0 = time.time()
    print("6. SCET R-gap N3LL'+NNLO (alpha_s=0.1140, Omega1=0.31 GeV, Q=91.2) vs n_quad=64:")
    for t in (0.065, 0.095, 0.125, 0.155, 0.205, 0.275, 0.325):
        v32, s32, n32 = eval_scet_thrust(t, 91.2, 0.1140, 0.31, ns, 3, "rgap_sf", n_quad=32, return_parts=True)
        v64 = eval_scet_thrust(t, 91.2, 0.1140, 0.31, ns, 3, "rgap_sf", n_quad=64)
        vf = ns.fo_dsigma_dtau(t, 91.2, 0.1140, x_mu=1.0, order=3, norm_to_tot=True)
        print(f"   tau={t:.3f}: R-gap={v32:.5f} (sig={s32:.5f}, ns={n32:+.5f}), "
              f"q64-q32={v64-v32:+.2e}, FO_NNLO={vf:.5f}")
    print(f"   eval loop time: {time.time()-t0:.2f}s")

    # Check ALEPH 91.2 experimental values at tau=0.065, 0.095, 0.125, 0.155
    with open(Path(__file__).resolve().parent / "data" / "thrust_hepdata.json") as f:
        hd = json.load(f)["datasets"]
    aleph = [d for d in hd if d["exp"] == "ALEPH" and abs(d["Q"] - 91.2) < 0.1][0]
    print("7. Quick comparison vs ALEPH 91.2 GeV (alpha_s=0.1140, Omega1=0.31):")
    for t in (0.065, 0.085, 0.105, 0.125, 0.145, 0.195, 0.255):
        b = [x for x in aleph["bins"] if abs(x["tau_c"] - t) < 0.002][0]
        v = eval_scet_thrust(t, 91.2, 0.1140, 0.31, ns, 3, "rgap_sf") / 1.038
        v2 = eval_scet_thrust(t, 91.2, 0.1140, 0.31, ns, 2, "rgap_sf") / 1.038
        print(f"   tau={t:.3f}: ALEPH={b['val']:.4f}+-{math.hypot(b['stat'],b['sys']):.4f}  "
              f"N3LL'={v:.4f} (ratio={v/b['val']:.4f})  NNLL'={v2:.4f}")

    # Check Laplace-space N3LL vs SCET partonic (pure resummation sanity check)
    print("8. Laplace f1..f3 cumulant derivative vs SCET partonic (Q=91.2, alpha_s=0.114):")
    for t in (0.065, 0.105, 0.145, 0.205):
        dt = 0.002
        # Hard factor C(alpha_s) = 1 + (as/pi)*CF*(-5/4 + 3gE/2 - gE^2)
        ap = alpha_s_run(91.2, 0.114) / PI
        C1 = CF * (-1.25 + 1.5 * GE - GE**2)
        C_fac = 1.0 + ap * C1
        dL = C_fac * (eval_laplace_cumulant(t + dt, 91.2, 0.114, 3) - eval_laplace_cumulant(t - dt, 91.2, 0.114, 3)) / (2.0 * dt)
        dL_ns = dL + ns.f_ns(t, 91.2, 91.2, 0.114, 3)
        v_p = eval_scet_thrust(t, 91.2, 0.114, 0.0, ns, 3, "partonic")
        print(f"   tau={t:.3f}: Laplace_f1..3+NS={dL_ns:.5f}, SCET_partonic={v_p:.5f}, ratio={dL_ns/v_p:.4f}")
